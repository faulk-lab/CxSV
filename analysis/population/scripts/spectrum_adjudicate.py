#!/usr/bin/env python
"""Adjudicate sampled headline calls against haplotype contig alignments.

Inputs:  <sample_dir>/sample_calls.tsv, sample_junctions.tsv,
         alignment_files.tsv (per individual x haplotype BAM, from
         spectrum_fetch_assemblies.py), <out_dir>/validation/call_support.parquet
         (VCF-based representation-aware support, compared at 1 kb)
Outputs (<sample_dir>/):
  call_adjudication.tsv   per call: status SUPPORTED | CONTRADICTED | UNRESOLVED
                          (+ substatus; 'no_core_junctions' = CN-supported call
                          with no linked-core junction, not junction-testable), per-haplotype matched/spanned, shifted-
                          null status, VCF-based support
  junction_matches.tsv    per call x haplotype x core junction: matched kind,
                          adjacency coordinates, contig gap, mechanism class
  contig_blocks.tsv       blocks of the contigs that support each SUPPORTED call
                          (for reconstruction figures)
  class_precision.tsv     per class: counts, adjudicated precision with Wilson
                          95% CI (primary: tol_bp with local realignment; also
                          2 x tol and without realignment), shifted-null support
                          rate, VCF-based support
  vcf_vs_assembly.tsv     per class: 2x2 of VCF support x adjudication status
Method: lib/spectrum_assembly.py (module docstring). Parameters:
config/spectrum.yaml adjudication.*.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib import spectrum as sp  # noqa: E402
from analysis.population.lib import spectrum_assembly as sa  # noqa: E402

KEY = ["cohort", "sample_id", "locus_id"]
JCOLS = ["k", "chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen"]


def adjudicate_individual(args):
    """All sampled calls of one individual: blocks per haplotype (published
    alignment + local realignment of unaligned contig gaps), then the primary
    status (tol_bp), a 2 x tol sensitivity status, a no-realignment status
    and the shifted-junction null."""
    ind, calls, junc, files, p = args
    haps = {}
    for h, f in files.items():
        bh = sa.BamHaplotype(f["bam"], p["min_indel_bp"])
        gr = sa.GapRealigner(f["fasta"], p["_ref_fasta"]) if isinstance(f.get("fasta"), str) and Path(f["fasta"]).exists() else None
        haps[h] = (bh, gr)
    p2 = {**p, "tol_bp": 2 * p["tol_bp"]}
    rows, jrows, brows = [], [], []
    for c in calls:
        js = junc.get((c["cohort"], c["sample_id"], c["locus_id"]), [])
        if not js:     # CN-supported call without linked-core junctions: needs a CN test
            rows.append({**c, "status": "UNRESOLVED", "substatus": "no_core_junctions", "status_2tol": "UNRESOLVED",
                         "status_no_realign": "UNRESOLVED", "expected_haplotypes": None, "null_supported": False,
                         "haplotypes_found": len(haps)})
            continue
        win = sa.call_windows(js, p["window_bp"])
        exp = sa.expected_haplotypes(c["sex"], {j["chrom1"] for j in js} | {j["chrom2"] for j in js})
        res, res2, res0, null, nre = {}, {}, {}, {}, 0
        for h, (bh, gr) in haps.items():
            base = bh.blocks(win)
            extra = gr.extra_blocks(base, win) if gr else []
            nre += len(extra)
            hv = sa.HaplotypeView(base + extra)
            res[h] = sa.haplotype_result(hv, js, p)
            res2[h] = sa.haplotype_result(hv, js, p2)
            res0[h] = sa.haplotype_result(sa.HaplotypeView(base), js, p)
            null[h] = sa.haplotype_result(hv, js, p, shift=p["null_shift_bp"])
            for j, m in zip(js, res[h]["matches"]):
                jr = {**{k: c[k] for k in KEY}, "Cmplx_Class": c["Cmplx_Class"], "haplotype": h,
                      **{k: j[k] for k in JCOLS}, "matched": m is not None}
                if m is not None:
                    a = m[0]
                    jr.update(kind=m[2], qname=a.qname, adj_c1=a.c1, adj_p1=a.p1, adj_c2=a.c2, adj_p2=a.p2,
                              gap=a.gap, same_record=bool(a.a.rec) and a.a.rec == a.b.rec,
                              mechanism=sa.junction_mechanism(a.gap, m[2], bool(a.a.rec) and a.a.rec == a.b.rec),
                              realigned=(a.a in extra) or (a.b in extra))
                jrows.append(jr)
            if res[h]["frac"] >= p["support_fraction"]:
                qn = {m[0].qname for m in res[h]["matches"] if m is not None}
                ex = set(extra)
                for b in base + extra:
                    if b.qname in qn:
                        brows.append({**{k: c[k] for k in KEY}, "Cmplx_Class": c["Cmplx_Class"], "haplotype": h,
                                      "qname": b.qname, "qs": b.qs, "qe": b.qe, "chrom": b.chrom, "rs": b.rs,
                                      "re": b.re, "strand": b.strand, "realigned": b in ex})
        status, sub = sa.classify_call(list(res.values()), exp, p["support_fraction"])
        row = {**c, "status": status, "substatus": sub, "expected_haplotypes": exp,
               "status_2tol": sa.classify_call(list(res2.values()), exp, p["support_fraction"])[0],
               "status_no_realign": sa.classify_call(list(res0.values()), exp, p["support_fraction"])[0],
               "null_supported": sa.classify_call(list(null.values()), exp, p["support_fraction"])[0] == "SUPPORTED",
               "haplotypes_found": len(haps), "realigned_blocks": nre,
               "max_breakend_frac": max(r["breakend_frac"] for r in res.values())}
        for h, r in res.items():
            row.update({f"{h}_matched": r["n_matched"], f"{h}_frac": round(r["frac"], 3),
                        f"{h}_breakend_frac": round(r["breakend_frac"], 3),
                        f"{h}_spanned": r["all_spanned"], f"{h}_covered": r["covered"]})
        rows.append(row)
    return rows, jrows, brows


def _alt(g, col, tag):
    s, x = int((g[col] == "SUPPORTED").sum()), int((g[col] == "CONTRADICTED").sum())
    lo, hi = sp.wilson(s, s + x)
    return {f"supported_{tag}": s, f"contradicted_{tag}": x,
            f"precision_{tag}": s / (s + x) if s + x else float("nan"), f"ci_lo_{tag}": lo, f"ci_hi_{tag}": hi}


def precision_table(adj: pd.DataFrame, order) -> pd.DataFrame:
    out = []
    groups = [(c, adj[adj["Cmplx_Class"] == c]) for c in order] + [("ALL_ADJUDICATED", adj)]
    for cls, g in groups:
        s, x = int((g["status"] == "SUPPORTED").sum()), int((g["status"] == "CONTRADICTED").sum())
        u = g[g["status"] == "UNRESOLVED"]
        lo, hi = sp.wilson(s, s + x)
        vg = g[g["vcf_supported"].notna()]
        out.append({"Cmplx_Class": cls, "drawn": len(g), "supported": s, "contradicted": x,
                    "unresolved": len(u), "unresolved_no_span": int((u["substatus"] == "no_span").sum()),
                    "unresolved_one_haplotype": int((u["substatus"] == "one_haplotype_only").sum()),
                    "unresolved_partial": int((u["substatus"] == "partial").sum()),
                    "unassessable_no_junctions": int((u["substatus"] == "no_core_junctions").sum()),
                    "precision": s / (s + x) if s + x else float("nan"), "ci_lo": lo, "ci_hi": hi,
                    **_alt(g, "status_2tol", "2tol"), **_alt(g, "status_no_realign", "no_realign"),
                    "breakend_supported_unresolved": int(((g["status"] == "UNRESOLVED") & (g["max_breakend_frac"] >= 0.5)).sum())
                    if "max_breakend_frac" in g else 0,
                    "resolved_fraction": (s + x) / len(g) if len(g) else float("nan"),
                    "null_support_rate": g["null_supported"].mean() if len(g) else float("nan"),
                    "vcf_support_rate": vg["vcf_supported"].astype(bool).mean() if len(vg) else float("nan"),
                    "vcf_support_rate_resolved": vg[vg["status"] != "UNRESOLVED"]["vcf_supported"].astype(bool).mean()
                    if (vg["status"] != "UNRESOLVED").any() else float("nan")})
    return pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--spectrum-config", required=True)
    ap.add_argument("--sample-dir", required=True)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    p = sp.load_track_config(a.spectrum_config)["adjudication"]
    p["_ref_fasta"] = str(cfg["paths"]["reference_fai"]).removesuffix(".fai")
    d = Path(a.sample_dir)
    calls = pd.read_csv(d / "sample_calls.tsv", sep="\t")
    junc = pd.read_csv(d / "sample_junctions.tsv", sep="\t", dtype={"supp_vec": str})
    files = pd.read_csv(d / "alignment_files.tsv", sep="\t")
    files = files[files["status"].isin(["downloaded", "present"])]
    jd = {k: g.sort_values("k")[JCOLS].to_dict("records") for k, g in junc.groupby(KEY)}
    tasks, missing = [], []
    for ind, g in calls.groupby("individual_id"):
        f = files[files["individual_id"] == ind]
        if f.empty:
            missing.append(ind)
            continue
        fd = {r.haplotype: {"bam": r.bam, "fasta": getattr(r, "fasta", None)} for r in f.itertuples()}
        tasks.append((ind, g.to_dict("records"), {k: jd[k] for k in map(tuple, g[KEY].to_numpy()) if k in jd}, fd, p))
    print(f"individuals with alignments {len(tasks)}; missing {missing}", flush=True)
    rows, jrows, brows = [], [], []
    with cf.ProcessPoolExecutor(a.workers) as ex:
        for r, j, b in ex.map(adjudicate_individual, tasks):
            rows += r; jrows += j; brows += b
    adj = pd.DataFrame(rows)
    cs = pd.read_parquet(Path(cfg["paths"]["out_dir"]) / "validation" / "call_support.parquet")
    cs = cs[cs["tol"] == 1000][KEY + ["supported", "obs_frac", "n_assessable"]].rename(
        columns={"supported": "vcf_supported", "obs_frac": "vcf_obs_frac", "n_assessable": "vcf_n_assessable"})
    adj = adj.merge(cs, on=KEY, how="left")
    adj.to_csv(d / "call_adjudication.tsv", sep="\t", index=False)
    pd.DataFrame(jrows).to_csv(d / "junction_matches.tsv", sep="\t", index=False)
    pd.DataFrame(brows).to_csv(d / "contig_blocks.tsv", sep="\t", index=False)
    prec = precision_table(adj, [c for c in cfg["classes"]["headline"] if c in set(adj["Cmplx_Class"])])
    prec.to_csv(d / "class_precision.tsv", sep="\t", index=False)
    vv = adj.assign(vcf=adj["vcf_supported"].map({True: "VCF supported", False: "VCF not supported"}).fillna("VCF n/a"))
    pd.crosstab([vv["Cmplx_Class"], vv["vcf"]], vv["status"]).reset_index().to_csv(d / "vcf_vs_assembly.tsv", sep="\t", index=False)
    print(prec.to_string(index=False))


if __name__ == "__main__":
    main()
