#!/usr/bin/env python
"""Manuscript Figure 7 (population landscape of CxSVs) and Supplementary
Figure S-HC (definition and validation of the high-confidence catalog).

Reads only summary tables written by the module (paths relative to
--part-a, i.e. <out_dir>):
  spectrum/structure/class_rates.tsv        headline-class calls per genome by platform
  burden/adjusted_burden.tsv                per-genome adjusted burden (1,560 QC-pass genomes)
  frequency/spectrum/sfs_by_class.tsv       site frequency bins (1,498 unrelated)
  spectrum/adjudication/class_precision.tsv contig-level adjudication vs VCF support
  spectrum/distribution/enrichment.tsv      callability-matched enrichment
  frequency/constraint/constraint_obs_exp.tsv  exon overlap O/E by frequency bin
  profile/filter_cascade.tsv, diag/hc_rule_comparison.tsv, diag/diag_univariate.tsv  (S-HC)
Writes <out>/fig7_population_landscape.{png,pdf}, <out>/figS_hc_definition.{png,pdf}
and <out>/figure_checks.tsv (text-overlap report; empty = clean).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import figstyle as fs  # noqa: E402

HEADLINE_ORDER = ["DEL+INV", "Chromothripsis_like", "Complex_inversion", "CN_plus_orientation_change", "DEL+DUP+INV",
                  "BND_cluster", "DUP+INV", "CN_linked_gain", "DUP-TRP_INV-DUP", "CN_linked_loss", "CN_nested_gain",
                  "CN_linked_gain_loss"]
PLAT_ORDER = ["ONT_1kGP_1019", "ONT_LRSC_R9", "ONT_LRSC_R10", "PacBio_HiFi"]
SP_ORDER = ["AFR", "AMR", "EAS", "EUR", "SAS"]


def read(pa, rel):
    return pd.read_csv(Path(pa) / rel, sep="\t")


def panel_class_rates(ax, cr):
    allp = cr[(cr["stratum"] == "all") & cr["Cmplx_Class"].isin(HEADLINE_ORDER)].set_index("Cmplx_Class").reindex(HEADLINE_ORDER)
    y = np.arange(len(HEADLINE_ORDER))[::-1]
    ax.barh(y, allp["mean"], color=[fs.CLASS[c] for c in HEADLINE_ORDER], height=0.7, zorder=1)
    for p in PLAT_ORDER:
        sp = cr[(cr["stratum"] == p)].set_index("Cmplx_Class").reindex(HEADLINE_ORDER)
        ax.scatter(sp["mean"], y, s=9, facecolor="white", edgecolor=fs.PLATFORM[p], linewidth=0.9, zorder=3,
                   label=fs.PLATFORM_LABEL[p])
    ax.set_yticks(y, [fs.CLASS_LABEL[c] for c in HEADLINE_ORDER])
    ax.set_xscale("symlog", linthresh=0.1)
    ax.set_xlim(0, 12)
    ax.set_xticks([0, 0.1, 1, 10], ["0", "0.1", "1", "10"])
    ax.set_xlabel("calls per genome (bar: all; circles: platform)")
    n = int(cr.loc[cr["stratum"] == "all", "genomes"].iloc[0])
    ax.set_title(f"About 13 canonical CxSVs per genome (n = {n:,})")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.2), ncol=2, handletextpad=0.2, columnspacing=0.8)


def panel_superpop(ax, ab):
    d = ab[ab["superpopulation"].isin(SP_ORDER)]
    data = [d.loc[d["superpopulation"] == s, "all_hc_adjusted"].values for s in SP_ORDER]
    bp = ax.boxplot(data, widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color="black", lw=1))
    for patch, s in zip(bp["boxes"], SP_ORDER):
        patch.set_facecolor("white"); patch.set_edgecolor(fs.SUPERPOP[s])
    rng = np.random.default_rng(7)
    for i, (s, v) in enumerate(zip(SP_ORDER, data), start=1):
        ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=2, color=fs.SUPERPOP[s], alpha=0.35, lw=0, zorder=0)
    ax.set_xticks(range(1, 6), [f"{s}\n{len(v)}" for s, v in zip(SP_ORDER, data)])
    lo, hi = np.percentile(np.concatenate(data), [0.5, 99.5])
    ax.set_ylim(lo - 5, hi + 5)
    ax.set_ylabel("HC CxSVs per genome (adjusted)")
    ax.set_xlabel("superpopulation (genomes)")
    ax.set_title("African-ancestry genomes carry the most")


def panel_sfs(ax, sfs):
    g = sfs[sfs["level"] == "group"].set_index("name")
    bins = ["frac_singleton", "frac_rare", "frac_low", "frac_common"]
    labels = ["singleton", "rare\n<1%", "low\n1\u20135%", "common\n\u22655%"]
    x = np.arange(4)
    for off, name, col in ((-0.18, "headline", fs.CLASS["DEL+INV"]), (0.18, "supplement", fs.GREY)):
        v = g.loc[name, bins].astype(float).values * 100
        ax.bar(x + off, v, width=0.34, color=col, label=f"{name} ({int(g.loc[name, 'n_sites']):,} sites)")
    hv = float(g.loc["headline", "frac_singleton"]) * 100
    ax.text(x[0] - 0.18, hv + 1.5, f"{hv:.0f}%", ha="center", va="bottom", fontsize=matplotlib.rcParams["legend.fontsize"])
    ax.set_xticks(x, labels)
    ax.set_ylabel("share of population sites (%)")
    ax.set_ylim(0, 88)
    n = 1498
    ax.set_title(f"Most sites are singletons ({n:,} unrelated)")
    ax.legend(loc="center right")


def panel_precision(ax, cp):
    c = cp[cp["Cmplx_Class"] != "ALL_ADJUDICATED"].copy()
    c = c[c["supported"] + c["contradicted"] > 0]
    order = [k for k in HEADLINE_ORDER if k in set(c["Cmplx_Class"])]
    c = c.set_index("Cmplx_Class").reindex(order)
    y = np.arange(len(order))[::-1]
    ax.hlines(y, c["ci_lo"], c["ci_hi"], color=fs.CLASS["DEL+INV"], lw=1.2)
    ax.scatter(c["precision"], y, color=fs.CLASS["DEL+INV"], s=16, zorder=3, label="assembly-adjudicated precision")
    ax.scatter(c["vcf_support_rate"], y, marker="D", facecolor="white", edgecolor="#E69F00", s=14, zorder=3,
               label="VCF-based support (same calls)")
    for yy, (_, r) in zip(y, c.iterrows()):
        ax.text(1.03, yy, f"{int(r['supported'])}/{int(r['supported'] + r['contradicted'])}", va="center",
                fontsize=matplotlib.rcParams["xtick.labelsize"], transform=ax.get_yaxis_transform())
    ax.set_yticks(y, [fs.CLASS_LABEL[k] for k in order])
    ax.set_xlim(-0.03, 1.02)
    ax.set_xlabel("fraction of resolved calls")
    a = cp.set_index("Cmplx_Class").loc["ALL_ADJUDICATED"]
    ax.set_title(f"Assemblies confirm {int(a['supported'])}/{int(a['supported'] + a['contradicted'])} resolved calls")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.05, -0.2), ncol=1)


def panel_enrichment(ax, en):
    e = en[(en["site_set"] == "callable_matched") & (en["unit"] == "sites") & (en["group"].isin(["all", "headline"]))]
    feats = [("subtelomeric", "subtelomere (500 kb)"), ("breakend_SD", "segmental duplication"),
             ("breakend_TR", "tandem repeat"), ("span_gene", "gene body"), ("span_exon", "exon")]
    y = np.arange(len(feats))[::-1]
    for off, grp, col in ((0.13, "all", fs.GREY), (-0.13, "headline", fs.CLASS["DEL+INV"])):
        s = e[e["group"] == grp].set_index("feature").reindex([f for f, _ in feats])
        ax.hlines(y + off, s["ci_lo"], s["ci_hi"], color=col, lw=1.2)
        ax.scatter(s["fold"], y + off, color=col, s=14, zorder=3, label=f"{grp} HC sites" if grp == "all" else "headline-class sites")
    ax.axvline(1, color="black", lw=0.6, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(0.3, 12)
    ax.set_xticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set_yticks(y, [l for _, l in feats])
    ax.set_xlabel("fold enrichment (callability-matched null)")
    ax.set_title("SDs and subtelomeres enriched, exons depleted")
    ax.legend(loc="lower right")


def panel_constraint(ax, co):
    c = co[(co["subset"] == "all") & (co["scheme"] == "callable") & (co["feature"] == "exon")]
    bins = ["singleton", "rare", "low", "common"]
    x = np.arange(4)
    for off, grp, col, lab in ((-0.12, "all", fs.GREY, "all sites"), (0.12, "headline", fs.CLASS["DEL+INV"], "headline-class sites")):
        s = c[c["group"] == grp].set_index("freq_bin").reindex(bins)
        ok = s["obs_exp"] > 0
        ax.errorbar(x[ok.values] + off, s.loc[ok, "obs_exp"], yerr=[s.loc[ok, "obs_exp"] - s.loc[ok, "obs_exp_lo"],
                    s.loc[ok, "obs_exp_hi"] - s.loc[ok, "obs_exp"]], fmt="o", ms=3.5, color=col, lw=1, capsize=0, label=lab)
    ax.axhline(1, color="black", lw=0.6, ls="--")
    ax.set_yscale("log")
    ax.set_yticks([0.1, 0.25, 0.5, 1, 2], ["0.1", "0.25", "0.5", "1", "2"])
    ax.minorticks_off()
    ax.set_ylim(0.08, 2.2)
    ns = c[c["group"] == "all"].set_index("freq_bin").reindex(bins)["n_sites"].astype(int)
    ax.set_xticks(x, [f"{b}\n{n:,}" for b, n in zip(bins, ns)])
    ax.set_xlabel("frequency bin (sites)")
    ax.set_ylabel("exon overlap (obs / exp)")
    ax.set_title("All-site exon overlap depleted in every bin")
    ax.legend(loc="lower left")


def fig7(pa, out):
    fs.apply_style()
    fig, axs = plt.subplots(3, 2, figsize=(7.2, 8.6), gridspec_kw=dict(wspace=0.75, hspace=0.95))
    panel_class_rates(axs[0, 0], read(pa, "spectrum/structure/class_rates.tsv"))
    panel_superpop(axs[0, 1], read(pa, "burden/adjusted_burden.tsv"))
    panel_precision(axs[1, 0], read(pa, "spectrum/adjudication/class_precision.tsv"))
    panel_sfs(axs[1, 1], read(pa, "frequency/spectrum/sfs_by_class.tsv"))
    panel_enrichment(axs[2, 0], read(pa, "spectrum/distribution/enrichment.tsv"))
    panel_constraint(axs[2, 1], read(pa, "frequency/constraint/constraint_obs_exp.tsv"))
    for ax, L in zip(axs.flat, "abcdef"):
        fs.panel_letter(ax, L, dx=-0.62 if L in "ace" else -0.3)
    bad = fs.save(fig, str(Path(out) / "fig7_population_landscape"))
    plt.close(fig)
    return bad


def figS_hc(pa, out):
    fs.apply_style()
    cas = read(pa, "profile/filter_cascade.tsv")
    rules = read(pa, "diag/hc_rule_comparison.tsv")
    uni = read(pa, "diag/diag_univariate.tsv")
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.75, width_ratios=[1.1, 1, 1]))
    ax = axs[0]
    lab = ["all calls", "library QC pass", "linked core \u2265 2 junctions", "large / orientation junction",
           "\u2265 50% multi-caller (HC v1)", "not satellite-anchored (HC v1.1)"]
    vals = list(cas["per_genome_mean"].iloc[:5]) + [float(rules.set_index("rule").loc["R1_hc_no_satellite", "calls_per_genome"])]
    yy = np.arange(len(vals))[::-1]
    ax.barh(yy, vals, color=[fs.GREY] * 4 + ["#9CC3E4", fs.CLASS["DEL+INV"]])
    for y_, v in zip(yy, vals):
        ax.text(v * 1.05, y_, f"{v:.0f}", va="center", fontsize=matplotlib.rcParams["xtick.labelsize"])
    ax.set_yticks(yy, lab)
    ax.set_xscale("log"); ax.set_xlim(80, 2000); ax.set_xticks([100, 300, 1000], ["100", "300", "1k"]); ax.minorticks_off()
    ax.set_xlabel("calls per genome (mean)")
    ax.set_title("Filters remove unlinked clusters")
    ax = axs[1]
    sat = uni[uni["feature"] == "satellite"].set_index(["outcome", "level"])["rate"]
    groups = [("supported", "assembly support"), ("rep_junctions", "replicate junctions"), ("rep_cxsv_overlap", "replicate CxSV call")]
    x = np.arange(3)
    for off, lvl, col, nm in ((-0.18, "False", fs.CLASS["DEL+INV"], "not satellite"), (0.18, "True", fs.ALARM, "satellite-anchored")):
        ax.bar(x + off, [sat.get((o, lvl), np.nan) * 100 for o, _ in groups], width=0.34, color=col, label=nm)
    ax.set_xticks(x, [l.replace(" ", "\n", 1) for _, l in groups])
    ax.set_ylabel("calls confirmed (%)"); ax.set_ylim(0, 125); ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_title("Satellite calls fail both checks")
    ax.legend(loc="upper left", ncol=1)
    ax = axs[2]
    r = rules[rules["rule"].isin(["R0_hc_v1", "R1_hc_no_satellite", "R2_hc_no_sat_any_all3"])]
    xx = np.arange(len(r))
    for off, col, key, nm in ((-0.2, fs.CLASS["DEL+INV"], "asm_all_support", "assembly support"),
                              (0.0, fs.GREY, "rep_junctions", "replicate junctions"),
                              (0.2, "#BDBDBD", "rep_cxsv_overlap", "replicate CxSV call")):
        ax.bar(xx + off, r[key] * 100, width=0.2, color=col, label=nm)
    names = {"R0_hc_v1": "HC v1", "R1_hc_no_satellite": "HC v1.1", "R2_hc_no_sat_any_all3": "+all-caller"}
    ax.set_xticks(xx, [f"{names[k]}\n{v:.0f}" for k, v in zip(r["rule"], r["calls_per_genome"])])
    ax.set_xlabel("rule (calls per genome)")
    ax.set_ylim(0, 125); ax.set_yticks([0, 25, 50, 75, 100]); ax.set_ylabel("calls confirmed (%)")
    ax.set_title("HC v1.1 (frozen) balances size and support")
    ax.legend(loc="upper left", ncol=1)
    for ax, L in zip(axs, "abc"):
        fs.panel_letter(ax, L, dx=-0.95 if L == "a" else -0.3)
    bad = fs.save(fig, str(Path(out) / "figS_hc_definition"))
    plt.close(fig)
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part-a", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    rows = [("fig7", *b) for b in fig7(a.part_a, a.out)] + [("figS_hc", *b) for b in figS_hc(a.part_a, a.out)]
    pd.DataFrame(rows, columns=["figure", "text_a", "text_b"]).to_csv(Path(a.out) / "figure_checks.tsv", sep="\t", index=False)
    print("overlaps:", rows)


if __name__ == "__main__":
    main()
