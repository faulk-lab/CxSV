#!/usr/bin/env python
"""Per-genome HC CxSV counts, rarity proxy and gene / dosage-gene annotation.

Inputs
  <out_dir>/hc/hc_calls.parquet, hc_core_junctions.parquet  (frozen hc-v1.1;
      sha256 verified against hc_freeze.json before use)
  <out_dir>/inventory/libraries.tsv, individuals.tsv
  <release_dir>/panel_junction_carriers.tsv  (junction sites + carrier lists)
  <resources_dir>/exons.filtered.bed, scoring/clingen_dosage.tsv
Outputs (--out, default <out_dir>/burden)
  calls_annotated.parquet  one row per HC call in the analysis set: key,
      individual, stratum, class, chromosome group, core span, exonic genes,
      ClinGen HI3 / TS3 genes hit, median / min core-junction carrier
      fraction, rare flags (main threshold and sensitivity thresholds)
  junction_carriers.parquet  per core junction: matched carrier count and how
      it matched (own / other / unmatched)
  per_genome_counts.tsv    one row per analysis genome: covariates and counts
      (columns lib.burden.COUNT_COLUMNS + dosage-gene counts)
  analysis_set.tsv         selected libraries and why any were left out
  rarity_match_summary.tsv how core junctions matched release sites
  rarity_sensitivity.tsv   per-genome rare counts at other thresholds
  rarity_no_core_junctions.tsv  calls whose rarity cannot be measured (by class)
  exonic_check.tsv         recomputed exon overlap vs catalog core_exonic
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import annotate, burden, popcfg  # noqa: E402

KEY = ["cohort", "sample_id", "locus_id"]


def verify_freeze(hc_dir: Path) -> dict:
    meta = json.loads((hc_dir / "hc_freeze.json").read_text())
    for name in ("hc_calls.parquet", "hc_core_junctions.parquet"):
        got = popcfg.sha256_file(hc_dir / name)
        if got != meta["files"][name]:
            raise SystemExit(f"{name}: sha256 {got} != frozen {meta['files'][name]}")
    return meta


def load_genomes(inv: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    libs = pd.read_csv(inv / "libraries.tsv", sep="\t")
    ind = pd.read_csv(inv / "individuals.tsv", sep="\t")
    sel = libs[libs["selected"]].copy()
    sel["in_analysis"] = ~sel["library_qc_flag"].astype(bool)
    sel["exclusion_reason"] = np.where(sel["in_analysis"], "", "library_qc_flag (no HC calls by construction)")
    genomes = burden.analysis_libraries(libs)
    cols = ["individual_id", "superpopulation", "sex", "unrelated", "in_hgsvc3", "in_hprc_r2", "n_libraries"]
    genomes = genomes.merge(ind[cols], on="individual_id", how="left", validate="one_to_one")
    audit = sel[["cohort", "sample_id", "individual_id", "stratum", "coverage_x", "library_qc_flag",
                 "in_analysis", "exclusion_reason"]]
    return genomes, audit


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, help="config/population.yaml")
    ap.add_argument("--burden-config", required=True, help="config/burden.yaml")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    bcfg = yaml.safe_load(open(a.burden_config))["burden"]
    rc = bcfg["rarity"]
    root = Path(cfg["paths"]["out_dir"])
    out = Path(a.out or root / bcfg["out_subdir"])
    out.mkdir(parents=True, exist_ok=True)
    meta = verify_freeze(root / "hc")
    print(f"hc freeze {meta['hc_version']} verified")

    genomes, audit = load_genomes(root / "inventory")
    audit.to_csv(out / "analysis_set.tsv", sep="\t", index=False)
    n_ind = int(pd.read_csv(root / "inventory" / "individuals.tsv", sep="\t").shape[0])
    print(f"analysis genomes {len(genomes)} of {len(audit)} selected; carrier denominator {n_ind}")

    hc = pd.read_parquet(root / "hc" / "hc_calls.parquet")
    calls = hc[hc["selected"]].merge(genomes[["cohort", "sample_id"]], on=["cohort", "sample_id"])
    assert len(calls) == int(hc["selected"].sum()), "selected HC calls outside the analysis set"
    cj = pd.read_parquet(root / "hc" / "hc_core_junctions.parquet")
    cj = cj.merge(calls[KEY + ["individual_id"]], on=KEY)

    # ---- rarity proxy
    car = pd.read_csv(Path(cfg["paths"]["release_dir"]) / "panel_junction_carriers.tsv", sep="\t",
                      usecols=["chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen", "n_carriers", "carriers"],
                      dtype={"svlen": str, "carriers": str})
    sites = burden.CarrierSites(car)
    del car
    jt, rt = burden.call_rarity(cj, sites, n_ind, KEY, rc["tol_bp"], rc["ins_len_ratio"])
    jt.to_parquet(out / "junction_carriers.parquet", index=False)
    ms = jt["match"].value_counts().rename_axis("match").reset_index(name="n_junctions")
    ms["fraction"] = ms["n_junctions"] / ms["n_junctions"].sum()
    ms.to_csv(out / "rarity_match_summary.tsv", sep="\t", index=False)
    calls = calls.merge(rt, on=KEY, how="left", validate="one_to_one")
    # CN-supported classes can enter HC without linked junctions; their rarity
    # cannot be measured from junction sites, so they are never called rare.
    calls["n_core"] = calls["n_core"].fillna(0).astype(int)
    calls["rarity_status"] = np.where(calls["n_core"] > 0, "junction_matched", "no_core_junctions")
    nores = calls[calls["rarity_status"] == "no_core_junctions"]
    nores.groupby("Cmplx_Class").size().rename("n_calls").reset_index().to_csv(
        out / "rarity_no_core_junctions.tsv", sep="\t", index=False)
    print(f"calls without core junctions (rarity undetermined, not rare): {len(nores)}")
    thr = float(rc["rare_carrier_fraction"])
    calls["rare"] = calls["median_carrier_fraction"].lt(thr).fillna(False)
    for f in rc["sensitivity_fractions"]:
        calls[f"rare_lt_{f:g}"] = calls["median_carrier_fraction"].lt(f).fillna(False)

    # ---- genes and dosage genes
    exons = annotate.NamedIntervals(Path(cfg["paths"]["resources_dir"]) / "exons.filtered.bed")
    calls["exonic_genes"] = burden.exonic_gene_lists(calls, exons)
    recomputed = calls["exonic_genes"].ne("")
    pd.crosstab(calls["core_exonic"], recomputed).rename_axis(index="catalog_core_exonic",
                                                              columns="recomputed").reset_index().to_csv(
        out / "exonic_check.tsv", sep="\t", index=False)
    cg = pd.read_csv(Path(cfg["paths"]["resources_dir"]) / "scoring" / "clingen_dosage.tsv", sep="\t")
    bg = bcfg["background"]
    hi = cg.loc[pd.to_numeric(cg["hi_score"], errors="coerce") == bg["hi_score"], "gene_symbol"]
    ts = cg.loc[pd.to_numeric(cg["ts_score"], errors="coerce") == bg["ts_score"], "gene_symbol"]
    print(f"ClinGen HI{bg['hi_score']} genes {len(hi)}, TS{bg['ts_score']} genes {len(ts)}")
    # Gene-disrupting = catalog core_exonic (the frozen definition); dosage
    # hits use the recomputed exonic gene list of those calls.
    gl = calls["exonic_genes"].where(calls["core_exonic"], "")
    calls["hi3_genes"] = burden.dosage_hits(gl, hi)
    calls["ts3_genes"] = burden.dosage_hits(gl, ts)

    headline = cfg["classes"]["headline"]
    calls["class_group"] = np.where(calls["Cmplx_Class"].isin(headline), "headline", "supplement")
    calls["chrom_group"] = calls["Chr"].map(burden.chrom_group)
    keep = KEY + ["individual_id", "stratum", "Chr", "chrom_group", "core_start", "core_end", "core_span_bp",
                  "core_size", "core_inter", "Cmplx_Class", "class_group", "core_exonic", "exonic_genes",
                  "hi3_genes", "ts3_genes", "stratum_sd", "subtelomeric", "median_carrier_fraction",
                  "min_carrier_fraction", "n_core", "n_unmatched", "rarity_status", "rare"] + \
        [f"rare_lt_{f:g}" for f in rc["sensitivity_fractions"]]
    calls[keep].to_parquet(out / "calls_annotated.parquet", index=False)

    # ---- per-genome counts
    flags = burden.call_flags(calls, headline, calls["rare"])
    reh = flags["rare_exonic_headline"]
    flags["rare_exonic_headline_hi3"] = reh & calls["hi3_genes"].ne("")
    flags["rare_exonic_headline_ts3"] = reh & calls["ts3_genes"].ne("")
    flags["rare_exonic_headline_dosage"] = flags["rare_exonic_headline_hi3"] | flags["rare_exonic_headline_ts3"]
    flags["rare_exonic_dosage"] = flags["rare_exonic"] & (calls["hi3_genes"].ne("") | calls["ts3_genes"].ne(""))
    pg = burden.per_genome_counts(calls, flags, genomes)
    pg.to_csv(out / "per_genome_counts.tsv", sep="\t", index=False)

    # ---- rarity sensitivity (per-genome counts at each threshold)
    rows = []
    hl = calls["Cmplx_Class"].isin(headline)
    for f in rc["sensitivity_fractions"]:
        col = f"rare_lt_{f:g}"
        for lab, m in (("rare_all", calls[col]), ("rare_exonic_headline", calls[col] & calls["core_exonic"] & hl)):
            per = m.groupby([calls["cohort"], calls["sample_id"]]).sum()
            per = genomes.set_index(["cohort", "sample_id"]).join(per.rename("n"))["n"].fillna(0)
            st = genomes.set_index(["cohort", "sample_id"])["stratum"]
            for g, v in [("all", per)] + list(per.groupby(st)):
                rows.append({"threshold": f, "definition": lab, "group": g, "n_genomes": len(v),
                             "mean_per_genome": v.mean(), "median_per_genome": v.median(),
                             "frac_genomes_ge1": (v >= 1).mean()})
    pd.DataFrame(rows).to_csv(out / "rarity_sensitivity.tsv", sep="\t", index=False)
    print(pg[list(burden.COUNT_COLUMNS)].describe().T[["mean", "50%", "min", "max"]].round(2).to_string())


if __name__ == "__main__":
    main()
