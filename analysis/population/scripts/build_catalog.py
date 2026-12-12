#!/usr/bin/env python
"""Phase 1: analysis-ready population CxSV tables for all panel libraries.

For every library (all 1,619; the population statistics later use the
selected library per individual, the replicate analysis uses the rest):
joins cxsv/cxsv_master_table.tsv with junctions/junctions.tsv, computes the
linked core (lib/structure.py), annotates core breakends and the core span
with SD / satellite / tandem-repeat / subtelomere / gene / exon context, and
assigns the confidence tier (config ``tiers``) and the headline-class flag.

Outputs (<out_dir>/catalog/):
  calls.parquet            library x locus, one row per per-sample CxSV call
  core_junctions.parquet   library x locus x core junction
  tier_summary.tsv         calls per genome by tier x class x stratum (selected libraries)
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import annotate, popcfg, popio, structure  # noqa: E402

KEEP = ["Chr", "Start", "End", "Size", "SV_Types", "Cmplx_Class", "CxSV_Criteria", "Has_Inter_Chromosomal",
        "Genomic_Context", "SegDup_Overlap", "N_Junctions", "N_Breakends", "Max_Interleaved", "Complexity_Tier"]
CTX = {}


def _init(cfg):
    r = Path(cfg["paths"]["resources_dir"])
    CTX["sd"] = annotate.IntervalSet.from_bed(r / "segdup.final.bed", name_col=99)
    CTX["sat"] = annotate.IntervalSet.from_bed(r / "repeats.final.bed", {"Satellite"})
    CTX["tr"] = annotate.IntervalSet.from_bed(r / "repeats.final.bed", {"Simple_repeat", "Low_complexity"})
    CTX["subtel"] = annotate.subtelomere_set(cfg["paths"]["reference_fai"], cfg["context"]["subtelomere_bp"])
    CTX["genes"] = annotate.NamedIntervals(r / "genes.final.bed")
    CTX["exons"] = annotate.IntervalSet.from_bed(r / "exons.filtered.bed")
    CTX["flank"] = cfg["context"]["breakend_flank_bp"]
    CTX["s"] = cfg["structure"]


def _ends(j):
    return ((j["chrom1"], int(j["pos1"])), (j["chrom2"], int(j["pos2"])))


def one(args):
    cohort, sample, sdir = args
    s = CTX["s"]
    mt = popio.read_master_table(Path(sdir))[KEEP]
    jn = popio.read_sample_junctions(Path(sdir))
    jn = jn[jn["locus_id"] != "."]
    groups = {k: g.to_dict("records") for k, g in jn.groupby("locus_id")}
    rows, cj_rows = [], []
    fl = CTX["flank"]
    for r in mt.itertuples(index=False):
        lid = f"{r.Chr}:{r.Start}-{r.End}"
        js = groups.get(lid, [])
        core_idx = structure.linked_core(js, s["link_bp"])
        f = structure.core_summary(js, s["link_bp"], s["large_bp"])
        core = [js[i] for i in core_idx]
        ends = [e for j in core for e in _ends(j)]
        on_chr = [p for c, p in ends if c == r.Chr]
        cs, ce = (min(on_chr), max(on_chr)) if on_chr else (int(r.Start), int(r.End))
        n_e = max(len(ends), 1)
        f.update({
            "locus_id": lid, "core_start": cs, "core_end": ce, "core_span_bp": ce - cs,
            "core_be_sd": sum(CTX["sd"].contains(c, p, fl) for c, p in ends) / n_e if ends else np.nan,
            "core_be_satellite": sum(CTX["sat"].contains(c, p, fl) for c, p in ends) / n_e if ends else np.nan,
            "core_be_tr": sum(CTX["tr"].contains(c, p, fl) for c, p in ends) / n_e if ends else np.nan,
            "subtelomeric": CTX["subtel"].contains(r.Chr, cs) or CTX["subtel"].contains(r.Chr, ce),
            "core_genes": ",".join(CTX["genes"].overlapping(r.Chr, cs, ce + 1)),
            "core_exonic": CTX["exons"].overlap_bp(r.Chr, cs, ce + 1) > 0,
        })
        rows.append(f)
        for i, j in enumerate(core):
            cj_rows.append({"locus_id": lid, "k": i, "chrom1": j["chrom1"], "pos1": int(j["pos1"]),
                            "chrom2": j["chrom2"], "pos2": int(j["pos2"]), "svtype": j["svtype"],
                            "svlen": str(j["svlen"]), "supp_vec": str(j["supp_vec"])})
    out = pd.concat([mt.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    cj = pd.DataFrame(cj_rows)
    for d in (out, cj):
        d.insert(0, "sample_id", sample)
        d.insert(0, "cohort", cohort)
    return out, cj


def assign_tiers(df: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    t = cfg["tiers"]
    cn = df["Cmplx_Class"].isin(t["cn_supported_classes"])
    mc = df["core_multicaller"] / df["core_size"].where(df["core_size"] > 0)
    hc_struct = ((df["core_size"] >= t["min_core_junctions"]) & (df["core_large"] >= t["min_core_large"])
                 & (mc >= t["min_core_multicaller_fraction"]))
    qc = ~df["library_qc_flag"].astype(bool)
    df["headline_class"] = df["Cmplx_Class"].isin(cfg["classes"]["headline"])
    df["stratum_sd"] = df["core_be_sd"].fillna(0) > 0
    df["stratum_satellite"] = df["core_be_satellite"].fillna(0) > 0
    df["stratum_tr"] = df["core_be_tr"].fillna(0) >= 0.5
    hc = qc & (hc_struct | cn)
    tier = np.where(hc, "hc", np.where(qc, "qc_pass", "raw")).astype(object)
    if t.get("exclude_satellite_anchored", False):
        # HC v1.1 (PI 2026-11-29): satellite-anchored calls fail both truths
        tier = np.where(hc & df["stratum_satellite"], "hc_satellite_lowconf", tier)
    df["tier"] = tier
    return df


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--libraries", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=12)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    libs = pd.read_csv(a.libraries, sep="\t")
    root = Path(cfg["paths"]["samples_dir"])
    jobs = [(r.cohort, r.sample_id, str(root / r.cohort / r.sample_id)) for r in libs.itertuples()]
    with ProcessPoolExecutor(a.workers, initializer=_init, initargs=(cfg,)) as ex:
        parts = list(ex.map(one, jobs, chunksize=4))
    calls = pd.concat([p[0] for p in parts], ignore_index=True)
    cj = pd.concat([p[1] for p in parts], ignore_index=True)
    calls = calls.merge(libs[["cohort", "sample_id", "individual_id", "stratum", "library_qc_flag", "coverage_x", "selected"]],
                        on=["cohort", "sample_id"], how="left", validate="many_to_one")
    calls = assign_tiers(calls, cfg)
    calls.to_parquet(out / "calls.parquet", index=False)
    cj.to_parquet(out / "core_junctions.parquet", index=False)

    sel = calls[calls["selected"]]
    n = libs["selected"].sum()
    rows = []
    for tier in ("raw", "qc_pass", "hc"):
        sub = sel if tier == "raw" else sel[sel["tier"].isin(["qc_pass", "hc"] if tier == "qc_pass" else ["hc"])]
        for key, g in [("all", sub)] + [(f"class:{c}", x) for c, x in sub.groupby("Cmplx_Class")] + \
                [("headline", sub[sub["headline_class"]]), ("stratum:sd", sub[sub["stratum_sd"]]),
                 ("stratum:satellite", sub[sub["stratum_satellite"]]), ("stratum:tr", sub[sub["stratum_tr"]]),
                 ("subtelomeric", sub[sub["subtelomeric"]])]:
            per = g.groupby("sample_id").size().reindex(libs.loc[libs["selected"], "sample_id"], fill_value=0)
            rows.append({"tier": tier, "subset": key, "calls": len(g), "per_genome_mean": round(len(g) / n, 3),
                         "per_genome_median": float(per.median())})
    ts = pd.DataFrame(rows)
    ts.to_csv(out / "tier_summary.tsv", sep="\t", index=False)
    print(ts[ts["subset"].isin(["all", "headline", "stratum:sd", "stratum:satellite", "stratum:tr", "subtelomeric"])].to_string(index=False))
    print("calls", len(calls), "core junctions", len(cj))


if __name__ == "__main__":
    main()
