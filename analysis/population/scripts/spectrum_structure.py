#!/usr/bin/env python
"""Class, size and structure spectrum of the HC catalog (spectrum track, step 1).

Inputs:  <out_dir>/hc/hc_calls.parquet + hc_core_junctions.parquet (hc-v1.1,
         sha256-verified), <out_dir>/inventory/libraries.tsv (selected libraries)
Outputs (<out>/, from SELECTED libraries = one per individual; per-genome
denominator = QC-pass selected libraries, lib.spectrum.selected_genomes):
  class_rates.tsv         per stratum (+ 'all') x class: genomes, mean, median,
                          IQR of calls/genome (zero-filled), carriers
  class_summary.tsv       per class: calls, group (headline/supplement), fraction
                          of calls, calls/genome, platform min/max rate ratio
  class_share_by_platform.tsv  class share of each stratum's calls
  group_rates.tsv         headline / supplement calls per genome per stratum
  per_genome_counts.tsv   per selected genome: stratum, coverage, headline and
                          supplement HC calls (zero-filled)
  size_quantiles.tsv      per class: core_span_bp quantiles (intra-chromosomal cores)
  size_hist.tsv           per class x log10(core_span_bp) bin (0.1 dex) counts
  size_bins.tsv           per class x size bin counts
  core_size.tsv           per class x linked-core junction count (10 = >= 10)
  composition.tsv         per class x component composition (core svtype set)
  orientation.tsv         per class: orientation-changing junctions, inter-
                          chromosomal fraction, INV/BND junction share
  flank_patterns.tsv      per class x arrangement of DEL/DUP around the inversion
  call_structure.parquet  per selected call: composition, size bin, flank pattern
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib import spectrum as sp  # noqa: E402

KEY = ["cohort", "sample_id", "locus_id"]


def class_tables(sel, genomes, headline):
    rates = sp.per_genome_rates(sel, genomes, ["Cmplx_Class"])
    cr = sp.summarise_rates(rates, ["Cmplx_Class"])
    cr["group"] = cr["Cmplx_Class"].map(lambda c: sp.class_group(c, headline))
    tot = sel.groupby("Cmplx_Class").size().rename("calls").reset_index()
    tot["group"] = tot["Cmplx_Class"].map(lambda c: sp.class_group(c, headline))
    tot["fraction_of_calls"] = tot["calls"] / tot["calls"].sum()
    tot["calls_per_genome"] = tot["calls"] / len(genomes)
    per = cr[cr["stratum"] != "all"].pivot(index="Cmplx_Class", columns="stratum", values="mean")
    tot = tot.merge(per.add_prefix("mean_").reset_index(), on="Cmplx_Class")
    m = per.to_numpy()
    tot["platform_rate_ratio_max_min"] = (m.max(1) / np.where(m.min(1) > 0, m.min(1), np.nan))
    share = sel.groupby(["stratum", "Cmplx_Class"]).size().rename("calls").reset_index()
    share["share"] = share["calls"] / share.groupby("stratum")["calls"].transform("sum")
    grp = sp.summarise_rates(sp.per_genome_rates(sel.assign(group=sel["Cmplx_Class"].map(
        lambda c: sp.class_group(c, headline))), genomes, ["group"]), ["group"])
    return cr, tot.sort_values("calls", ascending=False), share, grp


def size_tables(sel, edges):
    intra = sel[~sel["core_inter"]]
    q = intra.groupby("Cmplx_Class")["core_span_bp"].quantile([0.1, 0.25, 0.5, 0.75, 0.9]).unstack()
    q.columns = [f"q{int(c * 100)}" for c in q.columns]
    q.insert(0, "calls", intra.groupby("Cmplx_Class").size())
    allq = intra["core_span_bp"].quantile([0.1, 0.25, 0.5, 0.75, 0.9]).to_numpy()
    q.loc["ALL"] = [len(intra), *allq]
    lg = np.log10(intra["core_span_bp"].clip(lower=1))
    hist = (intra.assign(log10_bin=(np.floor(lg * 10) / 10).round(1))
            .groupby(["Cmplx_Class", "log10_bin"]).size().rename("calls").reset_index())
    bins = intra.assign(size_bin=intra["core_span_bp"].map(lambda x: sp.size_bin(x, edges)))
    bins = bins.groupby(["Cmplx_Class", "size_bin"]).size().rename("calls").reset_index()
    return q.reset_index().rename(columns={"index": "Cmplx_Class"}), hist, bins


def junction_tables(sel, cj):
    cs = sel[KEY + ["Cmplx_Class", "core_size", "core_orient", "core_inter", "core_types"]].copy()
    cs["core_size_capped"] = cs["core_size"].clip(upper=10)
    core = cs.groupby(["Cmplx_Class", "core_size_capped"]).size().rename("calls").reset_index()
    cs["composition"] = cs["core_types"].map(sp.composition)
    comp = cs.groupby(["Cmplx_Class", "composition"]).size().rename("calls").reset_index()
    comp["share"] = comp["calls"] / comp.groupby("Cmplx_Class")["calls"].transform("sum")
    jt = cj.merge(sel[KEY + ["Cmplx_Class"]], on=KEY)
    jshare = (jt.groupby(["Cmplx_Class", "svtype"]).size().unstack(fill_value=0))
    jshare = jshare.div(jshare.sum(1), axis=0).add_prefix("junction_share_")
    ori = cs.groupby("Cmplx_Class").agg(calls=("core_size", "size"),
                                        mean_core_junctions=("core_size", "mean"),
                                        mean_orient_junctions=("core_orient", "mean"),
                                        frac_with_orientation_change=("core_orient", lambda x: (x > 0).mean()),
                                        frac_inter_chromosomal=("core_inter", "mean"))
    ori = ori.join(jshare).reset_index()
    # flank patterns need the junction lists
    pats = {}
    sub = jt[jt["Cmplx_Class"].notna()]
    for k, g in sub.groupby(KEY, sort=False):
        if not (g["svtype"] == "INV").any():
            continue
        pats[k] = sp.flank_pattern(g[["chrom1", "pos1", "chrom2", "pos2", "svtype"]].to_dict("records"))
    cs["flank_pattern"] = [pats.get(tuple(r), "no INV") for r in cs[KEY].itertuples(index=False)]
    fp = cs.groupby(["Cmplx_Class", "flank_pattern"]).size().rename("calls").reset_index()
    fp["share"] = fp["calls"] / fp.groupby("Cmplx_Class")["calls"].transform("sum")
    return core, comp, ori, fp, cs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--spectrum-config", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    scfg = sp.load_track_config(a.spectrum_config)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    hc, cj = sp.read_hc(cfg)
    genomes = sp.selected_genomes(cfg)
    sel = hc[hc["selected"]].copy()
    headline = cfg["classes"]["headline"]
    print(f"selected genomes {len(genomes)}; genomes with >=1 HC call {sel[['cohort','sample_id']].drop_duplicates().shape[0]};"
          f" selected HC calls {len(sel)}", flush=True)

    cr, tot, share, grp = class_tables(sel, genomes, headline)
    cr.to_csv(out / "class_rates.tsv", sep="\t", index=False)
    tot.to_csv(out / "class_summary.tsv", sep="\t", index=False)
    share.to_csv(out / "class_share_by_platform.tsv", sep="\t", index=False)
    grp.to_csv(out / "group_rates.tsv", sep="\t", index=False)
    pg = sp.per_genome_rates(sel.assign(group=sel["Cmplx_Class"].map(lambda c: sp.class_group(c, headline))),
                             genomes, ["group"]).pivot(index=["sample_key", "stratum"], columns="group", values="n")
    cov = genomes.assign(sample_key=genomes["cohort"] + "__" + genomes["sample_id"]).set_index("sample_key")["coverage_x"]
    pg = pg.reset_index().assign(coverage_x=lambda d: d["sample_key"].map(cov))
    pg.to_csv(out / "per_genome_counts.tsv", sep="\t", index=False)
    q, hist, bins = size_tables(sel, scfg["spectrum"]["size_bins_bp"])
    q.to_csv(out / "size_quantiles.tsv", sep="\t", index=False)
    hist.to_csv(out / "size_hist.tsv", sep="\t", index=False)
    bins.to_csv(out / "size_bins.tsv", sep="\t", index=False)
    core, comp, ori, fp, cs = junction_tables(sel, cj)
    core.to_csv(out / "core_size.tsv", sep="\t", index=False)
    comp.to_csv(out / "composition.tsv", sep="\t", index=False)
    ori.to_csv(out / "orientation.tsv", sep="\t", index=False)
    fp.to_csv(out / "flank_patterns.tsv", sep="\t", index=False)
    cs["size_bin"] = sel["core_span_bp"].map(lambda x: sp.size_bin(x, scfg["spectrum"]["size_bins_bp"])).to_numpy()
    cs.to_parquet(out / "call_structure.parquet", index=False)
    print(tot[["Cmplx_Class", "group", "calls", "calls_per_genome", "platform_rate_ratio_max_min"]].to_string(index=False))
    print(grp.to_string(index=False))
    print(q.to_string(index=False))


if __name__ == "__main__":
    main()
