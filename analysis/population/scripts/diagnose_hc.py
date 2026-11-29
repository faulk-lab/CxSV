#!/usr/bin/env python
"""Phase 1 HC iteration: which call features predict support by two
independent truths?

Truth A (assemblies): call_support.parquet from validate_tiers.py
(representation-aware, tolerance --tol).
Truth B (replicates): for individuals with >= 2 libraries, a call in library
A is reproduced when (i) >= 50% of its intra-chromosomal core junctions have
both breakends within --tol of breakends in library B's FULL junction table
(junctions/junctions.tsv, all SV records, type-agnostic), and, separately,
(ii) library B has any CxSV call (any tier) whose core span overlaps it.

Writes per-call features with both outcomes (diag_calls.parquet) and
univariate support tables (diag_univariate.tsv) for every candidate
feature, over qc_pass + hc calls.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg, popio, sites  # noqa: E402


def features(calls, cj):
    cj = cj.copy()
    cj["n_callers"] = cj["supp_vec"].astype(str).str.count("1")
    cj["L"] = np.where(cj["chrom1"] == cj["chrom2"], (cj["pos2"] - cj["pos1"]).abs(), np.nan)
    g = cj.groupby(["cohort", "sample_id", "locus_id"])
    f = pd.DataFrame({
        "core_all3_frac": g["n_callers"].apply(lambda s: (s == 3).mean()),
        "core_min_callers": g["n_callers"].min(),
        "core_max_L": g["L"].max(),
        "core_n_inv": g["svtype"].apply(lambda s: (s == "INV").sum()),
        "core_n_dup": g["svtype"].apply(lambda s: (s == "DUP").sum()),
        "core_n_bnd": g["svtype"].apply(lambda s: (s == "BND").sum()),
    }).reset_index()
    return calls.merge(f, on=["cohort", "sample_id", "locus_id"], how="left")


def replicate_support(calls, cj, cfg, tol):
    calls = calls.copy()
    calls["library_id"] = calls["cohort"] + "__" + calls["sample_id"]
    nl = calls.groupby("individual_id")["library_id"].transform("nunique")
    multi = calls[nl > 1]
    root = Path(cfg["paths"]["samples_dir"])
    full = {}
    for lib in multi["library_id"].unique():
        co, sa = lib.split("__", 1)
        jn = popio.read_sample_junctions(root / co / sa)
        full[lib] = sites.BreakendIndex(jn.to_dict("records"))
    cjm = cj.merge(multi[["cohort", "sample_id", "locus_id", "individual_id", "library_id"]],
                   on=["cohort", "sample_id", "locus_id"])
    spans = {lib: g[["Chr", "core_start", "core_end"]] for lib, g in multi.groupby("library_id")}
    rowmap = {(r.library_id, r.locus_id): (r.Chr, r.core_start, r.core_end, r.individual_id)
              for r in multi[["library_id", "locus_id", "Chr", "core_start", "core_end", "individual_id"]].itertuples()}
    libs_of = multi.groupby("individual_id")["library_id"].unique().to_dict()
    out = []
    for (lib, lid), h in cjm.groupby(["library_id", "locus_id"]):
        chrom, cs, ce, ind = rowmap[(lib, lid)]
        others = [l for l in libs_of[ind] if l != lib]
        js = [j for j in h.to_dict("records") if j["chrom1"] == j["chrom2"]]
        for ob in others:
            jf = np.mean([sites.junction_supported(j, full[ob], tol) for j in js]) if js else np.nan
            sp = spans[ob]
            ov = ((sp["Chr"] == chrom) & (sp["core_start"] <= ce + tol) & (sp["core_end"] >= cs - tol)).any()
            out.append({"library_id": lib, "locus_id": lid, "other_library": ob, "rep_junction_frac": jf,
                        "rep_junctions": bool(jf >= 0.5) if js else np.nan, "rep_cxsv_overlap": bool(ov)})
    return pd.DataFrame(out)


def univariate(df, outcome, feats):
    rows = []
    for name, col in feats.items():
        for k, g in df.groupby(col, observed=True, dropna=False):
            rows.append({"outcome": outcome, "feature": name, "level": str(k), "n": int(g[outcome].notna().sum()),
                         "rate": round(float(g[outcome].mean()), 4)})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--validation", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tol", type=int, default=1000)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    calls = pd.read_parquet(Path(a.catalog) / "calls.parquet")
    cj = pd.read_parquet(Path(a.catalog) / "core_junctions.parquet")
    calls = calls[calls["tier"].isin(["qc_pass", "hc"])]
    sup = pd.read_parquet(Path(a.validation) / "call_support.parquet")
    sup = sup[(sup["tol"] == a.tol) & (sup["n_assessable"] > 0)][["cohort", "sample_id", "locus_id", "supported"]]

    calls = features(calls, cj)
    rep = replicate_support(calls, cj, cfg, a.tol)
    calls["library_id"] = calls["cohort"] + "__" + calls["sample_id"]
    repc = rep.groupby(["library_id", "locus_id"]).agg(rep_junctions=("rep_junctions", "max"),
                                                       rep_cxsv_overlap=("rep_cxsv_overlap", "max")).reset_index()
    d = calls.merge(sup, on=["cohort", "sample_id", "locus_id"], how="left").merge(repc, on=["library_id", "locus_id"], how="left")
    for c in ("supported", "rep_junctions", "rep_cxsv_overlap"):
        d[c] = d[c].astype(float)
    d = d[d["supported"].notna() | d["rep_junctions"].notna()]
    d.to_parquet(out / "diag_calls.parquet", index=False)

    mc = d["core_multicaller"] / d["core_size"].where(d["core_size"] > 0)
    d["f_tier"] = d["tier"]
    d["f_core_size"] = pd.cut(d["core_size"], [-1, 1, 2, 3, 5, 1e9], labels=["<=1", "2", "3", "4-5", ">=6"])
    d["f_multicaller"] = pd.cut(mc, [-0.01, 0.25, 0.5, 0.75, 0.999, 1.0], labels=["<25%", "25-50%", "50-75%", "75-<100%", "100%"])
    d["f_all3"] = pd.cut(d["core_all3_frac"], [-0.01, 0, 0.5, 0.999, 1.0], labels=["0", "(0,0.5]", "(0.5,1)", "1"])
    d["f_min_callers"] = d["core_min_callers"]
    d["f_max_L"] = pd.cut(d["core_max_L"], [-1, 1e3, 1e4, 1e5, 1e6, 1e10], labels=["<1kb", "1-10kb", "10-100kb", "0.1-1Mb", ">=1Mb"])
    d["f_orient"] = np.where(d["core_orient"] > 0, "has_INV/BND", "no_orient")
    d["f_dup"] = np.where(d["core_n_dup"] > 0, "has_DUP", "no_DUP")
    d["f_satellite"] = d["stratum_satellite"]
    d["f_sd"] = d["stratum_sd"]
    d["f_tr"] = d["stratum_tr"]
    d["f_platform"] = d["stratum"]
    d["f_class"] = d["Cmplx_Class"]
    feats = {c[2:]: c for c in d.columns if c.startswith("f_")}
    rows = []
    for o in ("supported", "rep_junctions", "rep_cxsv_overlap"):
        rows += univariate(d, o, feats)
    u = pd.DataFrame(rows)
    u.to_csv(out / "diag_univariate.tsv", sep="\t", index=False)
    w = u.pivot_table(index=["feature", "level"], columns="outcome", values=["rate", "n"]).round(3)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(w.to_string())


if __name__ == "__main__":
    main()
