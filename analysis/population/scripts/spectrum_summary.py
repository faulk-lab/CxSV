#!/usr/bin/env python
"""Key numbers of the spectrum track in one table (every reported value).

Inputs:  <spectrum_dir>/{structure,distribution,adjudication,mechanism}/*.tsv
Output:  <spectrum_dir>/key_numbers.tsv  name, value, n, unit, source_table
Adds two derived adjudication figures: the class-frequency-weighted headline
precision (weights = selected HC calls per adjudicated class) and the
conservative lower bound supported / drawn (every unresolved call counted as
false).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import spectrum as sp  # noqa: E402


def rd(d: Path, rel: str) -> pd.DataFrame:
    return pd.read_csv(d / rel, sep="\t")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--spectrum-dir", required=True)
    a = ap.parse_args(argv)
    d = Path(a.spectrum_dir)
    rows = []

    def add(name, value, n, unit, src):
        rows.append({"name": name, "value": value, "n": n, "unit": unit, "source_table": src})

    gr = rd(d, "structure/group_rates.tsv")
    for g in ("headline", "supplement"):
        r = gr[(gr["stratum"] == "all") & (gr["group"] == g)].iloc[0]
        add(f"{g} HC calls per genome, mean (median, IQR)",
            f"{r['mean']:.2f} ({r['median']:g}, {r['q25']:g}-{r['q75']:g})", int(r["genomes"]), "QC-pass genomes",
            "structure/group_rates.tsv")
        for st in sp.PLATFORMS:
            x = gr[(gr["stratum"] == st) & (gr["group"] == g)].iloc[0]
            add(f"{g} HC calls per genome, mean, {st}", f"{x['mean']:.2f}", int(x["genomes"]), "QC-pass genomes",
                "structure/group_rates.tsv")
    cs = rd(d, "structure/class_summary.tsv")
    for r in cs.itertuples():
        add(f"class {r.Cmplx_Class}: calls (share; per genome; platform max/min rate)",
            f"{r.calls} ({r.fraction_of_calls:.4f}; {r.calls_per_genome:.3f}; {r.platform_rate_ratio_max_min:.2f})",
            int(cs["calls"].sum()), "selected HC calls", "structure/class_summary.tsv")
    q = rd(d, "structure/size_quantiles.tsv").set_index("Cmplx_Class")
    add("linked-core span, median (IQR), intra-chromosomal calls",
        f"{q.at['ALL', 'q50']:.0f} ({q.at['ALL', 'q25']:.0f}-{q.at['ALL', 'q75']:.0f}) bp", int(q.at["ALL", "calls"]),
        "calls", "structure/size_quantiles.tsv")
    ori = rd(d, "structure/orientation.tsv")
    add("inter-chromosomal calls (fraction)", f"{(ori['frac_inter_chromosomal'] * ori['calls']).sum() / ori['calls'].sum():.4f}",
        int(ori["calls"].sum()), "calls", "structure/orientation.tsv")
    fp = rd(d, "structure/flank_patterns.tsv")
    for c in ("DEL+INV", "DUP+INV", "DEL+DUP+INV"):
        f = fp[fp["Cmplx_Class"] == c].sort_values("calls", ascending=False)
        add(f"{c}: arrangement around the inversion (top 3 shares)",
            "; ".join(f"{r.flank_pattern} {r.share:.3f}" for r in f.head(3).itertuples()), int(f["calls"].sum()),
            "calls", "structure/flank_patterns.tsv")
    cal = rd(d, "distribution/callable_summary.tsv").set_index("chrom")
    add("callable mask (>= 90% of libraries; chrX female, chrY male)", f"{cal.at['ALL', 'callable_fraction']:.4f} of hs1",
        int(cal.at["ALL", "libraries_used"]), "QC-pass selected libraries", "distribution/callable_summary.tsv")
    pm = rd(d, "distribution/permutation_meta.tsv").iloc[0]
    add("population sites in the null (chrY excluded)", int(pm["sites"]), int(pm["n_permutations"]), "permutations",
        "distribution/permutation_meta.tsv")
    add("sites with both core ends callable", f"{pm['observed_sites_both_ends_in_mask']:.4f}", int(pm["sites"]), "sites",
        "distribution/permutation_meta.tsv")
    e = rd(d, "distribution/enrichment.tsv")
    for r in e[(e["unit"] == "sites") & (e["group"] == "all")].itertuples():
        add(f"enrichment {r.feature} ({r.site_set})", f"{r.fold:.2f} (95% CI {r.ci_lo:.2f}-{r.ci_hi:.2f}; obs {r.observed_fraction:.3f} vs exp {r.expected_fraction:.3f})",
            int(r.n), "sites", "distribution/enrichment.tsv")
    h = rd(d, "distribution/hotspots.tsv")
    add("hotspot bins (1 Mb, > FWER 1% permutation max)", f"{len(h)} (threshold {h['threshold'].iloc[0]:g} sites/bin)",
        int(rd(d, 'distribution/bins.tsv').shape[0]), "bins", "distribution/hotspots.tsv")
    add("hotspot bins flagged possible mapping artefact", int(h["assessment"].str.startswith("possible").sum()), len(h),
        "hotspot bins", "distribution/hotspots.tsv")
    for k, v in h.groupby(["context_class", "assessment"]).size().items():
        add(f"hotspot bins: {k[0]} / {k[1]}", int(v), len(h), "hotspot bins", "distribution/hotspots.tsv")
    pr = rd(d, "adjudication/class_precision.tsv").set_index("Cmplx_Class")
    al = pr.loc["ALL_ADJUDICATED"]
    add("adjudicated precision, all sampled headline calls", f"{al['precision']:.3f} (Wilson {al['ci_lo']:.3f}-{al['ci_hi']:.3f}; "
        f"{int(al['supported'])} supported / {int(al['contradicted'])} contradicted / {int(al['unresolved'])} unresolved)",
        int(al["drawn"]), "sampled calls", "adjudication/class_precision.tsv")
    add("adjudication lower bound (supported / drawn)", f"{al['supported'] / al['drawn']:.3f}", int(al["drawn"]),
        "sampled calls", "adjudication/class_precision.tsv")
    add("shifted-junction null support rate", f"{al['null_support_rate']:.3f}", int(al["drawn"]), "sampled calls",
        "adjudication/class_precision.tsv")
    add("VCF-based support rate on the same calls (1 kb)", f"{al['vcf_support_rate']:.3f}", int(al["drawn"]),
        "sampled calls", "adjudication/class_precision.tsv")
    add("adjudicated precision, 2 kb tolerance / without local realignment",
        f"{al['precision_2tol']:.3f} / {al['precision_no_realign']:.3f}", int(al["drawn"]), "sampled calls",
        "adjudication/class_precision.tsv")
    cls = [c for c in pr.index if c != "ALL_ADJUDICATED" and (pr.at[c, "supported"] + pr.at[c, "contradicted"]) > 0]
    w = cs.set_index("Cmplx_Class")["calls"].reindex(cls)
    wp = (w * pr.loc[cls, "precision"]).sum() / w.sum()
    hl_total = cs.loc[cs["group"] == "headline", "calls"].sum()
    add("class-frequency-weighted headline precision", f"{wp:.3f} (classes cover {w.sum() / hl_total:.4f} of headline calls)",
        len(cls), "adjudicated classes", "adjudication/class_precision.tsv + structure/class_summary.tsv")
    for c in cls:
        r = pr.loc[c]
        add(f"precision {c}", f"{r['precision']:.3f} (Wilson {r['ci_lo']:.3f}-{r['ci_hi']:.3f}); VCF support {r['vcf_support_rate']:.3f}",
            int(r["drawn"]), f"sampled calls ({int(r['supported'])} S / {int(r['contradicted'])} C)", "adjudication/class_precision.tsv")
    mt = d / "mechanism" / "mechanism_test.tsv"
    if mt.exists():
        for r in pd.read_csv(mt, sep="\t").itertuples():
            add(f"mechanism: {r.test}", f"statistic {r.statistic:.3g}, p = {r.p:.2g}", int(r.n_junctions), "junctions",
                "mechanism/mechanism_test.tsv")
    out = pd.DataFrame(rows)
    out.to_csv(d / "key_numbers.tsv", sep="\t", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
