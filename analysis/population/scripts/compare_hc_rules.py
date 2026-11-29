#!/usr/bin/env python
"""Phase 1 HC iteration: compare candidate HC rules.

For each rule: calls per genome (selected libraries), assembly support
(representation-aware, --tol) overall and split by truth source (HGSVC3
individuals vs HPRC-only individuals), and replicate reproducibility
(junctions in the other library's full junction table; CxSV call overlap).
Inputs: catalog/calls.parquet, catalog/core_junctions.parquet,
diag/diag_calls.parquet (diagnose_hc.py), inventory/individuals.tsv.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def rule_masks(d, headline):
    sat = d["stratum_satellite"].astype(bool)
    all3 = d["core_all3_frac"].fillna(0) > 0
    hc = d["tier"] == "hc"
    head = d["Cmplx_Class"].isin(headline)
    return {
        "R0_hc_v1": hc,
        "R1_hc_no_satellite": hc & ~sat,
        "R2_hc_no_sat_any_all3": hc & ~sat & all3,
        "R0h_hc_v1_headline": hc & head,
        "R1h_no_satellite_headline": hc & ~sat & head,
        "R2h_no_sat_all3_headline": hc & ~sat & all3 & head,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part-a", required=True, help="<out_dir> (part_a)")
    ap.add_argument("--headline", required=True, help="comma-separated headline classes")
    a = ap.parse_args(argv)
    P = Path(a.part_a)
    headline = a.headline.split(",")
    calls = pd.read_parquet(P / "catalog" / "calls.parquet")
    cj = pd.read_parquet(P / "catalog" / "core_junctions.parquet", columns=["cohort", "sample_id", "locus_id", "supp_vec"])
    cj["all3"] = cj["supp_vec"].astype(str).str.count("1") == 3
    a3 = cj.groupby(["cohort", "sample_id", "locus_id"])["all3"].mean().rename("core_all3_frac").reset_index()
    calls = calls.merge(a3, on=["cohort", "sample_id", "locus_id"], how="left")
    diag = pd.read_parquet(P / "diag" / "diag_calls.parquet",
                           columns=["cohort", "sample_id", "locus_id", "supported", "rep_junctions", "rep_cxsv_overlap"])
    ind = pd.read_csv(P / "inventory" / "individuals.tsv", sep="\t")
    hg = set(ind.loc[ind["in_hgsvc3"], "individual_id"])
    sel = calls[calls["selected"]]
    n_gen = sel["sample_id"].size and calls.loc[calls["selected"], ["cohort", "sample_id"]].drop_duplicates().shape[0]
    d = calls.merge(diag, on=["cohort", "sample_id", "locus_id"], how="left")
    rows = []
    for name, m in rule_masks(d, headline).items():
        s = d[m]
        ss = s[s["selected"]]
        row = {"rule": name, "calls_per_genome": round(len(ss) / n_gen, 2)}
        for lab, sub in (("asm_all", s), ("asm_hgsvc3", s[s["individual_id"].isin(hg)]),
                         ("asm_hprc_only", s[~s["individual_id"].isin(hg)])):
            v = sub["supported"].dropna()
            row[f"{lab}_n"] = len(v)
            row[f"{lab}_support"] = round(float(v.mean()), 4) if len(v) else np.nan
        for lab in ("rep_junctions", "rep_cxsv_overlap"):
            v = s[lab].dropna()
            row[f"{lab}_n"] = len(v)
            row[lab] = round(float(v.mean()), 4) if len(v) else np.nan
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(P / "diag" / "hc_rule_comparison.tsv", sep="\t", index=False)
    # headline classes under R2, by class and truth source
    m = rule_masks(d, headline)["R1_hc_no_satellite"]
    s = d[m & d["Cmplx_Class"].isin(headline)].copy()
    s["truth"] = np.where(s["individual_id"].isin(hg), "hgsvc3", "hprc_only")
    bc = s.groupby(["Cmplx_Class", "truth"])["supported"].agg(["count", "mean"]).round(3).unstack()
    bc["rep_junctions"] = s.groupby("Cmplx_Class")["rep_junctions"].mean().round(3)
    bc["per_genome_R1"] = (s[s["selected"]].groupby("Cmplx_Class").size() / n_gen).round(2)
    bc.to_csv(P / "diag" / "headline_by_class_R1.tsv", sep="\t")
    pd.set_option("display.width", 250)
    print(out.to_string(index=False))
    print(bc.to_string())


if __name__ == "__main__":
    main()
