#!/usr/bin/env python
"""Phase 0 profile: what makes up the per-genome CxSV calls?

For every selected library (inventory/libraries.tsv, selected == True), joins
cxsv/cxsv_master_table.tsv with junctions/junctions.tsv (by locus_id) and
computes the linked-core features in lib/structure.py. Writes
<out>/locus_features.tsv.gz (one row per library x locus) and
<out>/filter_cascade.tsv (calls per genome surviving candidate
high-confidence filters, by class).
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg, popio, structure  # noqa: E402

KEEP = ["Chr", "Start", "End", "Size", "SV_Types", "Cmplx_Class", "CxSV_Criteria", "Has_Inter_Chromosomal",
        "Genomic_Context", "Gene_Overlap", "Exon_Overlap", "Repeat_Annotation", "SegDup_Overlap",
        "N_Junctions", "N_Breakends", "Max_Interleaved", "Complexity_Tier"]


def one(args):
    cohort, sample, sdir, link_bp, large_bp = args
    mt = popio.read_master_table(Path(sdir))[KEEP]
    jn = popio.read_sample_junctions(Path(sdir))
    jn = jn[jn["locus_id"] != "."]
    groups = {k: g.to_dict("records") for k, g in jn.groupby("locus_id")}
    feats = []
    for r in mt.itertuples(index=False):
        lid = f"{r.Chr}:{r.Start}-{r.End}"
        feats.append({"locus_id": lid, **structure.core_summary(groups.get(lid, []), link_bp, large_bp)})
    out = pd.concat([mt.reset_index(drop=True), pd.DataFrame(feats)], axis=1)
    out.insert(0, "sample_id", sample)
    out.insert(0, "cohort", cohort)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--libraries", required=True, help="inventory/libraries.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--link-bp", type=int, default=1000)
    ap.add_argument("--large-bp", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    libs = pd.read_csv(a.libraries, sep="\t")
    sel = libs[libs["selected"]]
    root = Path(cfg["paths"]["samples_dir"])
    jobs = [(r.cohort, r.sample_id, str(root / r.cohort / r.sample_id), a.link_bp, a.large_bp) for r in sel.itertuples()]
    with ProcessPoolExecutor(a.workers) as ex:
        parts = list(ex.map(one, jobs, chunksize=8))
    df = pd.concat(parts, ignore_index=True)
    df = df.merge(sel[["cohort", "sample_id", "individual_id", "stratum", "library_qc_flag", "coverage_x"]],
                  on=["cohort", "sample_id"], how="left")
    df.to_csv(out / "locus_features.tsv.gz", sep="\t", index=False, compression="gzip")

    sat = df["Repeat_Annotation"].fillna("").str.contains("Satellite")
    mc_frac = df["core_multicaller"] / df["core_size"].where(df["core_size"] > 0)
    cn = df["Cmplx_Class"].str.startswith("CN_") | df["Cmplx_Class"].eq("DUP-TRP_INV-DUP")
    steps = [
        ("0_all", pd.Series(True, index=df.index)),
        ("1_library_qc_pass", ~df["library_qc_flag"]),
    ]
    steps.append(("2_linked_core_ge2", steps[-1][1] & ((df["core_size"] >= 2) | cn)))
    steps.append(("3_core_has_large_or_orient", steps[-1][1] & ((df["core_large"] >= 1) | cn)))
    steps.append(("4_core_multicaller_ge50pct", steps[-1][1] & ((mc_frac >= 0.5) | cn)))
    steps.append(("5_segdup_overlap_lt50pct", steps[-1][1] & (df["SegDup_Overlap"].fillna(0) < 0.5)))
    steps.append(("6_not_satellite", steps[-1][1] & ~sat))
    n_gen = sel.shape[0]
    rows = []
    for name, m in steps:
        sub = df[m]
        per = sub.groupby("sample_id").size().reindex(sel["sample_id"], fill_value=0)
        row = {"step": name, "calls": int(m.sum()), "per_genome_median": float(per.median()),
               "per_genome_mean": round(float(per.mean()), 2), "genomes": n_gen}
        for cls, n in sub["Cmplx_Class"].value_counts().items():
            row[f"class:{cls}"] = round(n / n_gen, 3)
        for s, g in sub.groupby("stratum"):
            row[f"stratum_mean:{s}"] = round(len(g) / (sel["stratum"] == s).sum(), 2)
        rows.append(row)
    cas = pd.DataFrame(rows).fillna(0)
    cas.to_csv(out / "filter_cascade.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(cas[["step", "calls", "per_genome_median", "per_genome_mean"] + [c for c in cas if c.startswith("stratum_mean")]].to_string(index=False))
    # distributions useful for choosing link_bp / large_bp
    print("core_size quantiles", df["core_size"].quantile([.5, .75, .9, .99]).to_dict())
    print("frac loci with core_size==1:", round(float((df["core_size"] <= 1).mean()), 3))


if __name__ == "__main__":
    main()
