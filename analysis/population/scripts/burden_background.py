#!/usr/bin/env python
"""Background rate of rare gene-disrupting CxSVs in 1kGP genomes.

"What should a clinician expect to see in a genome from someone with no
known disease?" Measured per platform stratum, because detection differs by
platform. Every number here is a *call-level* background: it includes true
variants, calling artefacts (headline-class assembly support ~46%) and
possible LCL culture artefacts. It is an upper-bound-style expectation for a
long-read CxSV caller run like ours, not a germline prevalence.

Definitions (per genome; rare = median core-junction panel carrier fraction
< 1%, see burden_counts.py)
  rare_exonic_headline          >= 1 rare headline-class call whose core
                                span overlaps an exon
  rare_exonic_headline_hi3/ts3  ... hitting a ClinGen HI score 3 / TS score 3 gene
  rare_exonic_headline_dosage   ... hitting either
  rare_exonic_headline_hi3_concordant  ... HI3 gene with a core breakend inside
                                the gene body or a loss-type class (TS3: gain-type)
  rare_exonic, rare_exonic_dosage  same, any HC class (sensitivity)
  exonic_headline               any frequency (sensitivity)

Inputs (--in, default <out_dir>/burden): per_genome_counts.tsv, calls_annotated.parquet
Outputs (--in directory)
  background_carrier_fraction.tsv  fraction of genomes with >= 1, Wilson 95% CI,
                                   per stratum, all genomes and unrelated only
  background_count_distribution.tsv genomes by number of rare exonic headline calls
  background_by_class.tsv          rare exonic headline calls by class and stratum
  dosage_gene_hits.tsv             ClinGen HI3/TS3 genes hit by rare exonic headline calls
  per_genome_summary.tsv           distribution (mean, median, IQR, range) of every
                                   per-genome count, all genomes and per stratum
  dosage_call_details.tsv          every rare exonic headline call hitting an HI3/TS3
                                   gene: individual, sex, coordinates, genes,
                                   breakend-in-gene and dosage concordance
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import burden, popcfg  # noqa: E402

DEFINITIONS = ["rare_exonic_headline", "rare_exonic_headline_hi3", "rare_exonic_headline_ts3",
               "rare_exonic_headline_dosage", "rare_exonic_headline_dosage_concordant", "rare_exonic",
               "rare_exonic_dosage", "exonic_headline"]
KEY = ["cohort", "sample_id", "locus_id"]


def gene_bodies(path) -> dict:
    """gene -> list of (chrom, start, end) from genes.final.bed (col 4 may list several genes)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            for g in f[3].split(","):
                out.setdefault(g, []).append((f[0], int(f[1]), int(f[2])))
    return out


def dosage_details(calls, core_junctions, bodies, bcfg) -> pd.DataFrame:
    """One row per (call, dosage gene) for rare exonic headline calls."""
    loss, gain = set(bcfg["loss_classes"]), set(bcfg["gain_classes"])
    be = {}
    for r in core_junctions.itertuples(index=False):
        k = (r.cohort, r.sample_id, r.locus_id)
        be.setdefault(k, []).extend([(r.chrom1, int(r.pos1)), (r.chrom2, int(r.pos2))])
    rows = []
    for c in calls.itertuples(index=False):
        for kind, col in (("HI3", "hi3_genes"), ("TS3", "ts3_genes")):
            for g in [x for x in str(getattr(c, col) or "").split(",") if x]:
                ends = be.get((c.cohort, c.sample_id, c.locus_id), [])
                inside = any(ch == gc and gs <= p < ge for ch, p in ends for gc, gs, ge in bodies.get(g, []))
                cls_ok = c.Cmplx_Class in (loss if kind == "HI3" else gain)
                rows.append({"individual_id": c.individual_id, "stratum": c.stratum, "Cmplx_Class": c.Cmplx_Class,
                             "chrom": c.Chr, "core_start": c.core_start, "core_end": c.core_end,
                             "core_span_bp": c.core_span_bp, "dosage": kind, "gene": g,
                             "breakend_in_gene": inside, "class_dosage_direction_matches": cls_ok,
                             "dosage_concordant": (inside or cls_ok) if kind == "HI3" else cls_ok,
                             "n_core_junctions": c.n_core, "median_carrier_fraction": c.median_carrier_fraction,
                             "exonic_genes_n": len([x for x in str(c.exonic_genes).split(",") if x])})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--burden-config", required=True)
    ap.add_argument("--in", dest="din", default=None)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    bcfg = yaml.safe_load(open(a.burden_config))["burden"]
    level = float(bcfg["background"]["ci_level"])
    din = Path(a.din or Path(cfg["paths"]["out_dir"]) / bcfg["out_subdir"])
    pg = pd.read_csv(din / "per_genome_counts.tsv", sep="\t")
    calls = pd.read_parquet(din / "calls_annotated.parquet")
    bgc = bcfg["background"]

    # dosage concordance for rare exonic headline calls in HI3/TS3 genes
    reh = calls[calls["rare"] & calls["core_exonic"] & (calls["class_group"] == "headline")]
    hits = reh[(reh["hi3_genes"].fillna("") != "") | (reh["ts3_genes"].fillna("") != "")]
    cj = pd.read_parquet(Path(cfg["paths"]["out_dir"]) / "hc" / "hc_core_junctions.parquet").merge(hits[KEY], on=KEY)
    det = dosage_details(hits, cj, gene_bodies(Path(cfg["paths"]["resources_dir"]) / "genes.final.bed"), bgc)
    det = det.merge(pg[["individual_id", "sex_call", "superpopulation"]], on="individual_id", how="left")
    det.to_csv(din / "dosage_call_details.tsv", sep="\t", index=False)
    conc = (det[det["dosage_concordant"]].drop_duplicates(["individual_id", "chrom", "core_start", "core_end"])
            .groupby("individual_id").size())   # calls, not gene rows
    pg["rare_exonic_headline_dosage_concordant"] = pg["individual_id"].map(conc).fillna(0).astype(int)

    summ = []
    count_cols = [c for c in burden.COUNT_COLUMNS] + ["rare_exonic_headline_dosage",
                                                       "rare_exonic_headline_dosage_concordant"]
    for g, sub in [("all", pg)] + list(pg.groupby("stratum")):
        for col in count_cols:
            v = sub[col]
            summ.append({"group": g, "outcome": col, "n_genomes": len(v), "mean": v.mean(), "median": v.median(),
                         "q1": v.quantile(0.25), "q3": v.quantile(0.75), "min": int(v.min()), "max": int(v.max())})
    pd.DataFrame(summ).to_csv(din / "per_genome_summary.tsv", sep="\t", index=False)

    ind = pd.DataFrame({f"ge1_{d}": pg[d] >= 1 for d in DEFINITIONS})
    ind["stratum"] = pg["stratum"].values
    cols = [f"ge1_{d}" for d in DEFINITIONS]
    t_all = burden.carrier_fraction_table(ind, cols, "stratum", level)
    t_all.insert(0, "genome_set", "all_analysis")
    t_unr = burden.carrier_fraction_table(ind[pg["unrelated"].astype(bool).values], cols, "stratum", level)
    t_unr.insert(0, "genome_set", "unrelated")
    frac = pd.concat([t_all, t_unr])
    frac["definition"] = frac["definition"].str.replace("ge1_", "", regex=False)
    # mean count per genome next to each fraction
    means = []
    for gs, sub in (("all_analysis", pg), ("unrelated", pg[pg["unrelated"].astype(bool)])):
        for g, s2 in [("all", sub)] + list(sub.groupby("stratum")):
            for d in DEFINITIONS:
                means.append({"genome_set": gs, "group": g, "definition": d, "mean_per_genome": s2[d].mean(),
                              "median_per_genome": s2[d].median()})
    frac = frac.merge(pd.DataFrame(means), on=["genome_set", "group", "definition"])
    frac.to_csv(din / "background_carrier_fraction.tsv", sep="\t", index=False)

    # distribution of rare exonic headline calls per genome
    bins = pg["rare_exonic_headline"].clip(upper=5)
    dist = (pd.crosstab(pg["stratum"], bins).stack().rename("n_genomes").reset_index()
            .rename(columns={"rare_exonic_headline": "n_calls_capped5"}))
    dist["fraction"] = dist["n_genomes"] / dist.groupby("stratum")["n_genomes"].transform("sum")
    dist.to_csv(din / "background_count_distribution.tsv", sep="\t", index=False)

    bc = reh.groupby(["stratum", "Cmplx_Class"]).agg(n_calls=("locus_id", "size"),
                                                     n_genomes=("individual_id", "nunique")).reset_index()
    nst = pg.groupby("stratum").size().rename("stratum_genomes")
    bc = bc.merge(nst, on="stratum")
    bc["calls_per_genome"] = bc["n_calls"] / bc["stratum_genomes"]
    bc.to_csv(din / "background_by_class.tsv", sep="\t", index=False)

    rows = []
    for kind, col in (("HI3", "hi3_genes"), ("TS3", "ts3_genes")):
        sub = reh[reh[col].fillna("") != ""]
        ex = sub.assign(gene=sub[col].str.split(",")).explode("gene")
        for gene, g in ex.groupby("gene"):
            rows.append({"gene": gene, "dosage": kind, "n_genomes": g["individual_id"].nunique(),
                         "n_calls": len(g), "classes": ",".join(sorted(g["Cmplx_Class"].unique())),
                         "strata": ",".join(sorted(g["stratum"].unique())),
                         "median_core_span_bp": int(g["core_span_bp"].median()),
                         "max_carrier_fraction": g["median_carrier_fraction"].max()})
    dg = pd.DataFrame(rows, columns=["gene", "dosage", "n_genomes", "n_calls", "classes", "strata",
                                     "median_core_span_bp", "max_carrier_fraction"])
    dg.sort_values(["n_genomes", "gene"], ascending=[False, True]).to_csv(din / "dosage_gene_hits.tsv", sep="\t",
                                                                          index=False)
    show = frac[(frac.genome_set == "all_analysis") & frac.definition.isin(DEFINITIONS[:5])]
    print(show.round(4).to_string())
    print(f"dosage genes hit: {dg.gene.nunique()} ({(dg.dosage == 'HI3').sum()} HI3 rows, {(dg.dosage == 'TS3').sum()} TS3 rows)")


if __name__ == "__main__":
    main()
