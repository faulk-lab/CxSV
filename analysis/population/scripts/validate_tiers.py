#!/usr/bin/env python
"""Phase 1: validate confidence tiers against assemblies and replicates.

Assembly precision (per call): a call is *supported* when >= support_fraction
of its assessable core junctions have both breakends within ``tol`` bp of a
truth breakend (any source, any type) of the same individual. Inter-
chromosomal junctions are not assessable (the assembly VCFs carry no
translocations) and are excluded from the denominator. A *shifted null*
(every junction moved by +/- null_shift bp) estimates chance support in
breakpoint-dense regions; the reported precision is null-corrected:
(obs - null) / (1 - null).

Assembly recall: fraction of HGSVC3 PAV complex SVs in an individual hit by
a call of the tier (a core breakend within ``tol`` of the CPX outer span, or
core span overlapping it).

Replicates: for individuals with >= 2 libraries, fraction of HC calls in one
library whose core junctions are >= min_junction_fraction matched (panel_match
rules) by any call (any tier) of the other library.

Outputs (<out>/): precision.tsv, recall_hgsvc3_cpx.tsv, replicates.tsv,
call_support.parquet.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg, sites  # noqa: E402


def wilson(k, n, z=1.96):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (round(c - h, 4), round(c + h, 4))


def support_table(calls, cj, truth, tol, shift, frac, len_ratio=0.5, jrows=None):
    out = []
    cj = cj.merge(calls[["cohort", "sample_id", "locus_id", "individual_id"]], on=["cohort", "sample_id", "locus_id"])
    for ind, g in cj.groupby("individual_id"):
        t = truth[truth["individual_id"] == ind]
        if t.empty:
            continue
        ti = sites.TruthIndex(t.to_dict("records"), len_ratio)
        for (co, sa, lid), h in g.groupby(["cohort", "sample_id", "locus_id"]):
            js = [j for j in h.to_dict("records") if j["chrom1"] == j["chrom2"]]
            if not js:
                out.append((co, sa, lid, ind, 0, np.nan, np.nan, np.nan))
                continue
            sv = [ti.supported(j, tol) for j in js]
            sb = [ti.supported(j, tol, how="breakend") for j in js]
            nl = [np.mean([ti.supported(j, tol, s) for s in (-shift, shift)]) for j in js]
            if jrows is not None:
                for j, x, y, z in zip(js, sv, sb, nl):
                    jrows.append((co, sa, lid, ind, tol, j["svtype"], x, y, z))
            out.append((co, sa, lid, ind, len(js), float(np.mean(sv)), float(np.mean(nl)), float(np.mean(sb))))
    sup = pd.DataFrame(out, columns=["cohort", "sample_id", "locus_id", "individual_id", "n_assessable", "obs_frac",
                                     "null_frac", "breakend_only_frac"])
    sup["supported"] = sup["obs_frac"] >= frac
    sup["null_supported"] = sup["null_frac"] >= frac
    sup["supported_breakend_only"] = sup["breakend_only_frac"] >= frac
    return sup


def summarise_precision(df, keys):
    rows = []
    for k, g in df.groupby(keys, dropna=False) if keys else [("all", df)]:
        a = g[g["n_assessable"] > 0]
        n, ks, kn = len(a), int(a["supported"].sum()), float(a["null_supported"].mean()) if len(a) else np.nan
        p_obs = ks / n if n else np.nan
        p_cor = (p_obs - kn) / (1 - kn) if n and kn < 1 else np.nan
        lo, hi = wilson(ks, n)
        row = dict(zip(keys, k if isinstance(k, tuple) else (k,))) if keys else {"subset": "all"}
        row.update({"calls": len(g), "assessable": n, "supported": ks, "precision_obs": round(p_obs, 4) if n else np.nan,
                    "precision_breakend_only": round(float(a["supported_breakend_only"].mean()), 4) if n else np.nan,
                    "ci_lo": lo, "ci_hi": hi, "null_rate": round(kn, 4) if n else np.nan,
                    "precision_null_corrected": round(p_cor, 4) if n else np.nan})
        rows.append(row)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    v = cfg["validation"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    calls = pd.read_parquet(Path(a.catalog) / "calls.parquet")
    cj = pd.read_parquet(Path(a.catalog) / "core_junctions.parquet")
    truth = pd.read_parquet(Path(a.truth) / "truth_junctions.parquet")
    cpx = pd.read_parquet(Path(a.truth) / "hgsvc3_cpx.parquet")
    assembly_inds = set(truth["individual_id"])

    # ---- precision (all libraries of assembly individuals) ----
    sub = calls[calls["individual_id"].isin(assembly_inds)].copy()
    frames, jrows = [], []
    for tol in v["tolerances_bp"]:
        sup = support_table(sub, cj, truth, tol, v["null_shift_bp"], v["support_fraction"], v["ins_len_ratio"], jrows)
        sup["tol"] = tol
        frames.append(sup)
    sup = pd.concat(frames, ignore_index=True)
    sup = sup.merge(sub[["cohort", "sample_id", "locus_id", "tier", "Cmplx_Class", "headline_class", "stratum",
                         "stratum_sd", "stratum_satellite", "stratum_tr", "subtelomeric", "core_size"]],
                    on=["cohort", "sample_id", "locus_id"], how="left")
    sup.to_parquet(out / "call_support.parquet", index=False)
    jr = pd.DataFrame(jrows, columns=["cohort", "sample_id", "locus_id", "individual_id", "tol", "svtype",
                                      "supported", "supported_breakend_only", "null"])
    jr = jr.merge(sub[["cohort", "sample_id", "locus_id", "tier"]], on=["cohort", "sample_id", "locus_id"], how="left")
    jt = jr.groupby(["tier", "tol", "svtype"]).agg(junctions=("supported", "size"), supported=("supported", "mean"),
                                                    supported_breakend_only=("supported_breakend_only", "mean"),
                                                    null=("null", "mean")).round(4).reset_index()
    jt.to_csv(out / "junction_type_support.tsv", sep="\t", index=False)
    tiers = {"raw": sup, "qc_pass": sup[sup["tier"].isin(["qc_pass", "hc"])], "hc": sup[sup["tier"] == "hc"]}
    prec = []
    for tname, t in tiers.items():
        for keys in ([], ["headline_class"], ["Cmplx_Class"], ["stratum_sd"], ["stratum_satellite"], ["stratum_tr"],
                     ["subtelomeric"], ["stratum"]):
            for tol, g in t.groupby("tol"):
                p = summarise_precision(g, keys)
                p.insert(0, "tol", tol)
                p.insert(0, "by", "+".join(keys) or "all")
                p.insert(0, "tier", tname)
                prec.append(p)
    prec = pd.concat(prec, ignore_index=True)
    prec.to_csv(out / "precision.tsv", sep="\t", index=False)

    # ---- recall of HGSVC3 PAV complex SVs (selected library per individual) ----
    rec, rec_rows = [], []
    cpx = cpx.copy()
    cpx["size_bin"] = pd.cut(cpx["end"] - cpx["start"], [0, 5e3, 2e4, 1e5, 1e9], labels=["<5kb", "5-20kb", "20-100kb", ">=100kb"])
    cpx["has_inv"] = cpx["struct_ref"].str.contains("INV")
    cpx["has_dup"] = cpx["struct_ref"].str.contains("DUP|TRP|QUAD")
    selc = calls[calls["selected"] & calls["individual_id"].isin(set(cpx["individual_id"]))]
    for tname, tiers_in in (("raw", None), ("qc_pass", ["qc_pass", "hc"]), ("hc", ["hc"])):
        tc = selc if tiers_in is None else selc[selc["tier"].isin(tiers_in)]
        for tol in v["tolerances_bp"]:
            hit = 0
            for r in cpx.itertuples():
                g = tc[(tc["individual_id"] == r.individual_id) & (tc["Chr"] == r.chrom)]
                ov = (g["core_start"] <= r.end + tol) & (g["core_end"] >= r.start - tol)
                h = bool(ov.any())
                hit += h
                rec_rows.append({"tier": tname, "tol": tol, "id": r.id, "individual_id": r.individual_id,
                                 "size_bin": r.size_bin, "has_inv": r.has_inv, "has_dup": r.has_dup, "hit": h,
                                 "hit_class": ",".join(sorted(set(g.loc[ov, "Cmplx_Class"]))) if h else ""})
            rec.append({"tier": tname, "tol": tol, "hgsvc3_cpx": len(cpx), "hit": hit,
                        "recall": round(hit / len(cpx), 4) if len(cpx) else np.nan,
                        "ci": wilson(hit, len(cpx))})
    pd.DataFrame(rec).to_csv(out / "recall_hgsvc3_cpx.tsv", sep="\t", index=False)
    rr = pd.DataFrame(rec_rows)
    rr.to_csv(out / "recall_hgsvc3_cpx_records.tsv", sep="\t", index=False)
    rb = rr.groupby(["tier", "tol", "size_bin"], observed=True)["hit"].agg(["size", "mean"]).round(4).reset_index()
    rb.to_csv(out / "recall_hgsvc3_cpx_by_size.tsv", sep="\t", index=False)

    # ---- replicate concordance ----
    calls["library_id"] = calls["cohort"] + "__" + calls["sample_id"]
    multi = calls.groupby("individual_id")["library_id"].transform("nunique") > 1
    mc = calls[multi]
    cjm = cj.merge(mc[["cohort", "sample_id", "locus_id", "individual_id", "tier", "Cmplx_Class", "headline_class"]],
                   on=["cohort", "sample_id", "locus_id"])
    rep = []
    for ind, g in cjm.groupby("individual_id"):
        libs = sorted(set(zip(g["cohort"], g["sample_id"])))
        for la in libs:
            for lb in libs:
                if la == lb:
                    continue
                idx = sites.JunctionIndex(g[(g["cohort"] == lb[0]) & (g["sample_id"] == lb[1])].to_dict("records"))
                a_hc = g[(g["cohort"] == la[0]) & (g["sample_id"] == la[1]) & (g["tier"] == "hc")]
                for lid, h in a_hc.groupby("locus_id"):
                    f = sites.call_match_fraction(h.to_dict("records"), idx, v["replicate_tol_bp"])
                    rep.append({"individual_id": ind, "lib_a": f"{la[0]}__{la[1]}", "lib_b": f"{lb[0]}__{lb[1]}",
                                "locus_id": lid, "Cmplx_Class": h["Cmplx_Class"].iat[0],
                                "headline_class": bool(h["headline_class"].iat[0]), "match_fraction": f,
                                "reproduced": f >= v["replicate_min_junction_fraction"]})
    rep = pd.DataFrame(rep)
    rep.to_csv(out / "replicates.tsv", sep="\t", index=False)

    pd.set_option("display.width", 220)
    show = prec[(prec["by"].isin(["all", "headline_class", "stratum_sd", "stratum_satellite"])) & (prec["tol"] == v["tolerances_bp"][0])]
    print(show.to_string(index=False))
    print(pd.read_csv(out / "recall_hgsvc3_cpx.tsv", sep="\t").to_string(index=False))
    print(rb[rb["tol"] == v["tolerances_bp"][0]].to_string(index=False))
    print(jt[jt["tol"] == v["tolerances_bp"][0]].to_string(index=False))
    if len(rep):
        print("replicates: HC calls", len(rep), "reproduced", round(rep["reproduced"].mean(), 4),
              "headline", round(rep.loc[rep["headline_class"], "reproduced"].mean(), 4))


if __name__ == "__main__":
    main()
