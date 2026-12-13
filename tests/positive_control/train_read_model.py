#!/usr/bin/env python3
"""Train the Badread read model of a positive-control host (-> sim_model/).

This scripts the recipe that built the sample-3559 model (docs/POSITIVE_CONTROL.md,
"How it is built", step 4), so a new host gets exactly the same treatment:

  1. Length sample. --n-length (200,000) reads are drawn uniformly at random from all
     primary records of the host (unmapped reads included; secondary and supplementary
     records excluded): `samtools view -F 0x900 --subsample F --subsample-seed S`,
     then exactly --n-length of them by a seeded random choice. Reverse-strand records
     are turned back into read orientation (sequence reverse-complemented, qualities
     reversed). Read-length mean, SD, N50 and percentiles come from these reads.
  2. Model reads. --n-model (20,000) of the length sample (seeded random choice)
     -> reads20k.fq, aligned with `minimap2 -c -x map-ont --secondary=no` against the
     hs1 k17 index -> reads20k.paf.
  3. `badread error_model` and `badread qscore_model` on reads20k.fq + reads20k.paf.
  4. Identity. Every primary PAF line (tp:A:P) with MAPQ >= 20 and query coverage
     >= 0.9 gives 100 * matches / alignment block length (PAF columns 10 and 11);
     mean, population SD and 99.5th percentile. On the 3559 PAF this reproduces the
     documented 17,236 reads, mean 98.09 %, SD 2.96 exactly.
     identity_max_sim = min(p99.5, 99.8) caps the badread beta maximum (a host
     p99.5 of 100 % would make badread emit perfect reads).

With --check, badread simulates reads from --check-region with the new model
(the same switches as simulate_and_splice.py: no chimeras, junk, random reads,
glitches or adapters); they are aligned and measured in the same way and compared
with the host in check_summary.tsv (length, identity, mean read Q).

Outputs in --out:
  host_error_model, host_qscore_model     badread models
  host_read_stats.tsv                     key/value table read by simulate_and_splice.py
  host_lengths.tsv.gz                     length of every read in the length sample
  sampling.tsv                            sampling parameters
  reads20k.fq, reads20k.paf               model reads and their alignments
  model_read_metrics.tsv.gz               per model read: length, mean Q, identity (if used)
  check_reads.fq.gz, check_reads.paf,
  check_read_metrics.tsv.gz, check_summary.tsv   (--check)
  em.log, qm.log, mm.log, check_*.log     tool logs

Usage:
  train_read_model.py --host HOST.bam|cram --ref hs1.fa --index hs1.map-ont.k17.mmi \\
      --out sim_model --primary-count N [--seed 318] [--threads 16] [--check]
Env: badread 0.4.2, minimap2 2.24, samtools (cxsv-posctrl on freya).
"""
import argparse
import gzip
import os
import random
import statistics
import subprocess
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
IDENTITY_CAP = 99.8          # beta maximum cap used for the 3559 model
MIN_MAPQ, MIN_QCOV = 20, 0.9  # identity filter that reproduces the 3559 figures


def sh(cmd):
    print("+", cmd, file=sys.stderr, flush=True)
    subprocess.run(cmd, shell=True, check=True, executable="/bin/bash")


# ─── pure helpers (unit-tested) ─────────────────────────────────────────────
def n50(lengths):
    s = sorted(lengths, reverse=True)
    half, acc = sum(s) / 2, 0
    for x in s:
        acc += x
        if acc >= half:
            return x
    return 0


def percentile(sorted_vals, q):
    """Nearest-rank on index int(q * (n - 1)), as the 3559 statistics used."""
    return sorted_vals[int(q * (len(sorted_vals) - 1))]


def paf_tag(fields, key):
    for f in fields[12:]:
        if f.startswith(key):
            return f[len(key):]
    return None


def paf_identities(lines, min_mapq=MIN_MAPQ, min_qcov=MIN_QCOV):
    """{read: identity %} from primary PAF lines with MAPQ >= min_mapq and query coverage
    >= min_qcov; identity = 100 * matches / block length. One primary per read."""
    out = {}
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or paf_tag(f, "tp:A:") != "P":
            continue
        qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
        if int(f[11]) < min_mapq or qlen == 0 or (qe - qs) / qlen < min_qcov:
            continue
        out[f[0]] = 100.0 * int(f[9]) / int(f[10])
    return out


def mean_q(qual):
    """Per-read mean Phred score (arithmetic mean of the base qualities)."""
    return sum(ord(c) - 33 for c in qual) / len(qual) if qual else float("nan")


def length_stats(lengths):
    s = sorted(lengths)
    return dict(reads=len(s), mean_len=round(statistics.mean(s)), sd_len=round(statistics.pstdev(s)),
                n50=n50(s), len_p5_25_50_75_95=[percentile(s, q) for q in (0.05, 0.25, 0.5, 0.75, 0.95)])


def identity_stats(ids):
    s = sorted(ids)
    p995 = percentile(s, 0.995)
    return {"identity_reads": len(s), "identity_mean": round(statistics.mean(s), 2),
            "identity_sd": round(statistics.pstdev(s), 2), "identity_p99.5": round(p995, 2),
            "identity_max_sim": round(min(p995, IDENTITY_CAP), 2)}


def to_read_orientation(flag, seq, qual):
    if flag & 16:
        return seq.translate(COMP)[::-1], qual[::-1]
    return seq, qual


# ─── stages ─────────────────────────────────────────────────────────────────
def sample_reads(a, tmp_fq):
    frac = min(1.0, 1.1 * a.n_length / a.primary_count)
    cmd = (f"samtools view -@ {min(a.threads, 8)} -F 0x900 --reference {a.ref} "
           f"--subsample {frac:.6f} --subsample-seed {a.seed} {a.host}")
    print("+", cmd, file=sys.stderr, flush=True)
    names = []
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, executable="/bin/bash")
    with open(tmp_fq, "w") as out:
        for line in p.stdout:
            f = line.split("\t", 11)
            seq, qual = f[9], f[10].rstrip("\n")
            if seq == "*" or qual == "*":
                continue
            seq, qual = to_read_orientation(int(f[1]), seq, qual)
            names.append((f[0], len(seq)))
            out.write(f"@{f[0]}\n{seq}\n+\n{qual}\n")
    if p.wait() != 0:
        sys.exit("samtools view failed")
    return names, frac


def write_selected_fastq(tmp_fq, keep, out_fq):
    with open(tmp_fq) as fh, open(out_fq, "w") as out:
        while True:
            h = fh.readline()
            if not h:
                break
            rest = fh.readline() + fh.readline() + fh.readline()
            if h[1:].rstrip("\n") in keep:
                out.write(h + rest)


def fastq_metrics(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq, _, qual = fh.readline().rstrip("\n"), fh.readline(), fh.readline().rstrip("\n")
            yield h[1:].split()[0], len(seq), mean_q(qual)


def summarise(metrics_path, fq, paf):
    ids = paf_identities(open(paf))
    rows = list(fastq_metrics(fq))
    with gzip.open(metrics_path, "wt") as out:
        out.write("read\tlength\tmean_q\tidentity\n")
        for name, ln, q in rows:
            idt = ids.get(name)
            out.write(f"{name}\t{ln}\t{q:.3f}\t{'' if idt is None else f'{idt:.3f}'}\n")
    return rows, ids


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--host", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--index", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--primary-count", type=int, required=True,
                    help="primary records of the host (samtools view -c -F 0x900)")
    ap.add_argument("--n-length", type=int, default=200_000)
    ap.add_argument("--n-model", type=int, default=20_000)
    ap.add_argument("--seed", type=int, default=318)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--check-region", default="chr1:20000000-60000000")
    ap.add_argument("--check-reads", type=int, default=20_000)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    o = a.out

    # 1. length sample
    tmp_fq = f"{o}/sample.tmp.fq"
    names, frac = sample_reads(a, tmp_fq)
    rng = random.Random(a.seed)
    if len(names) < a.n_length:
        sys.exit(f"only {len(names)} reads sampled (< {a.n_length}); raise the subsample fraction")
    chosen = rng.sample(range(len(names)), a.n_length)
    length_sample = [names[i] for i in sorted(chosen)]
    model_idx = set(rng.sample(range(a.n_length), a.n_model))
    model_names = {length_sample[i][0] for i in model_idx}
    with gzip.open(f"{o}/host_lengths.tsv.gz", "wt") as out:
        out.write("read\tlength\tmodel_read\n")
        for i, (n, ln) in enumerate(length_sample):
            out.write(f"{n}\t{ln}\t{int(i in model_idx)}\n")
    lstats = length_stats([ln for _, ln in length_sample])

    # 2-3. model reads, alignment, badread models
    fq, paf = f"{o}/reads20k.fq", f"{o}/reads20k.paf"
    write_selected_fastq(tmp_fq, model_names, fq)
    os.remove(tmp_fq)
    sh(f"minimap2 -t {a.threads} -c -x map-ont --secondary=no {a.index} {fq} > {paf} 2> {o}/mm.log")
    sh(f"badread error_model --reference {a.ref} --reads {fq} --alignment {paf} "
       f"> {o}/host_error_model 2> {o}/em.log")
    sh(f"badread qscore_model --reference {a.ref} --reads {fq} --alignment {paf} "
       f"> {o}/host_qscore_model 2> {o}/qm.log")

    # 4. identity and read statistics
    rows, ids = summarise(f"{o}/model_read_metrics.tsv.gz", fq, paf)
    istats = identity_stats(list(ids.values()))
    stats = {**lstats, **istats}
    with open(f"{o}/host_read_stats.tsv", "w") as fh:
        for k, v in stats.items():
            fh.write(f"{k}\t{v}\n")
    with open(f"{o}/sampling.tsv", "w") as fh:
        fh.write(f"host\t{a.host}\nprimary_records\t{a.primary_count}\nsubsample_fraction\t{frac:.6f}\n"
                 f"subsample_seed\t{a.seed}\nreads_after_subsample\t{len(names)}\n"
                 f"length_sample\t{a.n_length}\nmodel_reads\t{a.n_model}\n"
                 f"identity_filter\tprimary, MAPQ>={MIN_MAPQ}, query coverage>={MIN_QCOV}\n")
    host_q = statistics.mean(q for _, _, q in rows)
    print(stats, f"host mean read Q {host_q:.2f}", file=sys.stderr)

    if not a.check:
        return
    # check simulation with the new model
    sh(f"samtools faidx {a.ref} {a.check_region} > {o}/check_region.fa")
    bases = a.check_reads * stats["mean_len"]
    sh(f"badread simulate --reference {o}/check_region.fa --quantity {bases} "
       f"--error_model {o}/host_error_model --qscore_model {o}/host_qscore_model "
       f"--length {stats['mean_len']},{stats['sd_len']} "
       f"--identity {stats['identity_mean']},{stats['identity_max_sim']},{stats['identity_sd']} "
       f"--junk_reads 0 --random_reads 0 --chimeras 0 --glitches 0,0,0 "
       f"--start_adapter 0,0 --end_adapter 0,0 --seed {a.seed} 2> {o}/check_badread.log "
       f"| awk 'NR%4==1{{print \"@check_\"(NR+3)/4; next}} {{print}}' > {o}/check_reads.fq")
    sh(f"minimap2 -t {a.threads} -c -x map-ont --secondary=no {a.index} {o}/check_reads.fq "
       f"> {o}/check_reads.paf 2> {o}/check_mm.log")
    crow, cids = summarise(f"{o}/check_read_metrics.tsv.gz", f"{o}/check_reads.fq", f"{o}/check_reads.paf")
    sh(f"gzip -f {o}/check_reads.fq && rm -f {o}/check_region.fa {o}/check_region.fa.fai")
    cl = length_stats([ln for _, ln, _ in crow])
    ci = identity_stats(list(cids.values()))
    sim_q = statistics.mean(q for _, _, q in crow)
    table = [("reads", lstats["reads"], cl["reads"]), ("mean_len", lstats["mean_len"], cl["mean_len"]),
             ("sd_len", lstats["sd_len"], cl["sd_len"]), ("n50", lstats["n50"], cl["n50"]),
             ("identity_reads", istats["identity_reads"], ci["identity_reads"]),
             ("identity_mean", istats["identity_mean"], ci["identity_mean"]),
             ("identity_sd", istats["identity_sd"], ci["identity_sd"]),
             ("mean_read_q", round(host_q, 2), round(sim_q, 2))]
    with open(f"{o}/check_summary.tsv", "w") as fh:
        fh.write("metric\thost\tsimulated\n")
        for k, h, v in table:
            fh.write(f"{k}\t{h}\t{v}\n")
    print(open(f"{o}/check_summary.tsv").read(), file=sys.stderr)


if __name__ == "__main__":
    main()
