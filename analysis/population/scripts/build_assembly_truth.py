#!/usr/bin/env python
"""Phase 1: per-individual assembly truth junctions for the panel individuals
that have HGSVC3 (HGSVC2024v1.0) or HPRC release-2 (MC, CHM13) assemblies.

Uses the item-4 catalogue adapters (acquisition/catalogues/adapters.py) so
records become junctions exactly as in the catalogue track, but keeps the
per-sample genotypes (a record is truth for an individual when either
haplotype carries the ALT).

Outputs (<out>/):
  truth_junctions.parquet   individual, source, chrom1,pos1,chrom2,pos2,svtype,svlen
  hgsvc3_cpx.parquet        individual, PAV complex-SV records (outer span + STRUCT_REF)
  truth_summary.tsv         records per individual and source
"""
from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "acquisition" / "catalogues"))
import adapters  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402


def ind_of(name):
    """'NA19347-h2' -> 'NA19347' (haplotype-labelled samples)."""
    return name.split("-h")[0]


def carriers(gts, samples):
    out = []
    for s, g in zip(samples, gts):
        s = ind_of(s)
        a = g.replace("|", "/").split("/")
        if any(x not in ("0", ".", "") for x in a):
            out.append(s)
    return out


def query(cmd):
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        yield line.rstrip("\n").split("\t")
    if p.wait() != 0:
        raise RuntimeError(f"command failed: {cmd}")


def vcf_samples(bcftools, vcf):
    return subprocess.run(f"{bcftools} query -l {vcf}", shell=True, check=True, capture_output=True,
                          text=True).stdout.split()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--individuals", required=True, help="inventory/individuals.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--bcftools", default="bcftools")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    ind = pd.read_csv(a.individuals, sep="\t")
    want = set(ind.loc[ind["in_hgsvc3"] | ind["in_hprc_r2"], "individual_id"])
    comp = cfg["comparators"]
    bt, th = a.bcftools, a.threads
    rows, stats = [], Counter()

    # HGSVC3 symbolic SV + INV VCFs (sample columns are individuals, phased GT)
    hg_dir = Path(comp["hgsvc3_vcf"]).parent
    for name in ("variants_T2T-CHM13_sv_insdel_sym_HGSVC2024v1.0.vcf.gz",
                 "variants_T2T-CHM13_sv_inv_sym_HGSVC2024v1.0.vcf.gz"):
        vcf = hg_dir / name
        samples = [s for s in vcf_samples(bt, vcf) if ind_of(s) in want]
        q = (f"{bt} view --threads {th} -s {','.join(samples)} {vcf} -Ou | "
             f"{bt} query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/SVTYPE\\t%INFO/SVLEN[\\t%GT]\\n'")
        for f in query(q):
            cs = carriers(f[6:], samples)
            if not cs:
                continue
            sites, why = adapters.vcf_sv_sites(f[0], f[1], f[2], f[3], f[4] if f[4] != "." else None, None,
                                               f[5] if f[5] != "." else None)
            stats[f"hgsvc3_{why or 'ok'}"] += 1
            for st in sites:
                for s in cs:
                    rows.append((s, "HGSVC3", st["chrom1"], st["pos1"], st["chrom2"], st["pos2"], st["svtype"], st["svlen"]))

    # HGSVC3 PAV complex SVs (haplotype-level sample list)
    cpx = []
    with gzip.open(comp["hgsvc3_complex_bed"], "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            haps = [h.split("-h")[0] for h in r["MERGE_SAMPLES"].split(",")]
            sites, why, tiled = adapters.hgsvc3_cpx_sites(r["#CHROM"], r["POS"], r["END"], r["SVLEN"],
                                                          r["STRUCT_REF"], 1, None, None)
            for s in sorted(set(haps) & want):
                cpx.append({"individual_id": s, "chrom": r["#CHROM"], "start": int(r["POS"]), "end": int(r["END"]),
                            "svlen": int(r["SVLEN"]), "struct_ref": r["STRUCT_REF"], "tiled": tiled,
                            "n_haplotypes": haps.count(s), "id": r["ID"]})
                for st in sites:
                    rows.append((s, "HGSVC3_CPX", st["chrom1"], st["pos1"], st["chrom2"], st["pos2"], st["svtype"], st["svlen"]))

    # HPRC release 2 Minigraph-Cactus (CHM13), sequence-resolved graph alleles
    vcf = comp["hprc_vcf"]
    samples = [s for s in vcf_samples(bt, vcf) if ind_of(s) in want]
    q = (f"{bt} view --threads {th} -s {','.join(samples)} {vcf} -Ou | "
         f"{bt} norm --threads {th} -m -any -Ou | "
         f"{bt} view -i 'abs(strlen(REF)-strlen(ALT))>=50 || INFO/INV=1' -Ou | "
         f"{bt} query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/INV[\\t%GT]\\n'")
    for f in query(q):
        cs = carriers(f[5:], samples)
        if not cs:
            continue
        sites, why = adapters.vcf_sv_sites(f[0], f[1], f[2], f[3], None, None, None, inv_flag=(f[4] == "1"))
        stats[f"hprc_{why or 'ok'}"] += 1
        for st in sites:
            for s in set(cs):
                rows.append((s, "HPRC", st["chrom1"], st["pos1"], st["chrom2"], st["pos2"], st["svtype"], st["svlen"]))

    tj = pd.DataFrame(rows, columns=["individual_id", "source", "chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen"])
    tj["svlen"] = tj["svlen"].astype(str)
    tj.to_parquet(out / "truth_junctions.parquet", index=False)
    pd.DataFrame(cpx).to_parquet(out / "hgsvc3_cpx.parquet", index=False)
    summ = tj.groupby(["individual_id", "source"]).size().unstack(fill_value=0)
    summ.to_csv(out / "truth_summary.tsv", sep="\t")
    pd.Series(stats).to_csv(out / "truth_record_stats.tsv", sep="\t", header=["n"])
    print(summ.describe().round(0).to_string())
    print(dict(stats))


if __name__ == "__main__":
    main()
