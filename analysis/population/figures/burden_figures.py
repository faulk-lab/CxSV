#!/usr/bin/env python
"""Burden figures (analysis/population, Part A), drawn from the summary tables
written by scripts/burden_{counts,model,background}.py.

Figures (--out, PNG + PDF)
  burden_raw_vs_adjusted   per-genome HC and headline counts by platform and
                           superpopulation, raw vs technical-adjusted
  burden_coverage_response standardised coverage-response curves per platform
  burden_irr_forest        pooled IRRs, within-platform superpopulation IRRs,
                           deviance explained by technical terms
  burden_rare_gene         rare gene-disrupting headline CxSVs per genome and
                           the fraction of genomes carrying >= 1
Each save prints the figstyle overlap report; it must be [] for every figure.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import figstyle as fs  # noqa: E402

STRATA = ["ONT_1kGP_1019", "ONT_LRSC_R9", "ONT_LRSC_R10", "PacBio_HiFi"]
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
OUTCOME_LABEL = {"all_hc": "all high-confidence CxSVs", "headline": "headline-class CxSVs"}
RNG = np.random.default_rng(20261129)


def _strip_box(ax, data, pos, colour, width=0.16, ymax=None):
    """Box (no fliers) with jittered raw points behind it. Points above
    ``ymax`` are drawn as open triangles at ``ymax`` (box statistics use all
    points)."""
    x = pos + RNG.uniform(-width / 2.2, width / 2.2, len(data))
    hi = np.zeros(len(data), bool) if ymax is None else data > ymax
    ax.scatter(x[~hi], data[~hi], s=2, color=colour, alpha=0.35, linewidths=0, zorder=1, rasterized=True)
    if hi.any():
        ax.scatter(x[hi], np.full(hi.sum(), ymax), s=9, marker="^", facecolors="none", edgecolors=colour,
                   linewidths=0.6, zorder=3)
    bp = ax.boxplot([data], positions=[pos], widths=width, showfliers=False, patch_artist=True, zorder=2,
                    medianprops={"color": "black", "linewidth": 1.0},
                    boxprops={"facecolor": "none", "edgecolor": colour, "linewidth": 0.9},
                    whiskerprops={"color": colour, "linewidth": 0.8}, capprops={"color": colour, "linewidth": 0.8})
    return bp


def fig_raw_vs_adjusted(adj: pd.DataFrame, comp: pd.DataFrame, out: Path, titles: dict):
    d = adj[adj["superpopulation"].isin(SUPERPOPS)]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.0), sharey="row")
    for r, outcome in enumerate(["all_hc", "headline"]):
        ymax = float(d[outcome].max()) * 1.08   # adjusted panels share the raw range
        for c, (col, kind) in enumerate([(outcome, "raw"), (f"{outcome}_adjusted", "adjusted")]):
            ax = axes[r, c]
            for i, s in enumerate(STRATA):
                for k, sp in enumerate(SUPERPOPS):
                    v = d.loc[(d.stratum == s) & (d.superpopulation == sp), col].dropna().values
                    if len(v):
                        _strip_box(ax, v, i + (k - 2) * 0.17, fs.SUPERPOP[sp], ymax=ymax)
            n_clip = int((d[col] > ymax).sum())
            if n_clip:
                ax.text(0.99, 0.985, f"\u25b3 {n_clip} genomes above axis", transform=ax.transAxes, ha="right",
                        va="top", fontsize=matplotlib.rcParams["legend.fontsize"], color=fs.GREY)
            ax.set_xticks(range(len(STRATA)))
            n = d.groupby("stratum").size()
            ax.set_xticklabels([f"{fs.PLATFORM_LABEL[s]}\nn={n.get(s, 0)}" for s in STRATA])
            ax.set_xlim(-0.6, len(STRATA) - 0.4)
            ax.set_ylim(-0.04 * ymax, ymax * 1.03)
            if c == 0:
                ax.set_ylabel(f"{OUTCOME_LABEL[outcome]}\nper genome")
            ax.set_title(titles[(outcome, kind)])
            fs.panel_letter(ax, "abcd"[r * 2 + c], dx=-0.16 if c == 0 else -0.06)
    handles = [plt.Line2D([], [], marker="s", ls="", color=fs.SUPERPOP[sp], markersize=5, label=sp) for sp in SUPERPOPS]
    fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.03), handletextpad=0.2,
               columnspacing=1.2, title=None)
    fig.tight_layout(rect=(0, 0.03, 1, 1), h_pad=1.6, w_pad=0.6)
    return fs.save(fig, out / "burden_raw_vs_adjusted")


def _log2_axis(ax, ticks):
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def fig_coverage(curves: pd.DataFrame, mi: pd.DataFrame, out: Path, titles: dict):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    for i, outcome in enumerate(["all_hc", "headline"]):
        ax = axes[i]
        for s in STRATA:
            pts = mi[mi.stratum == s]
            ax.scatter(pts["coverage_x"], pts[outcome], s=2, color=fs.PLATFORM[s], alpha=0.25, linewidths=0,
                       zorder=1, rasterized=True)
        for s in STRATA:
            cu = curves[(curves.outcome == outcome) & (curves.stratum == s)]
            ax.fill_between(cu["coverage_x"], cu["ci_lo"], cu["ci_hi"], color=fs.PLATFORM[s], alpha=0.25,
                            linewidth=0, zorder=2)
            ax.plot(cu["coverage_x"], cu["mean"], color=fs.PLATFORM[s], lw=1.6, zorder=3,
                    label=f"{fs.PLATFORM_LABEL[s]} (n={len(mi[mi.stratum == s])})")
        _log2_axis(ax, [2, 4, 8, 16, 32, 64])
        ax.set_xlabel("sequencing coverage (x, log scale)")
        ax.set_ylabel(f"{OUTCOME_LABEL[outcome]} per genome")
        ax.set_title(titles[outcome])
        ax.margins(0.04)
        fs.panel_letter(ax, "ab"[i], dx=-0.17)
    axes[0].legend(loc="lower right", handlelength=1.2)
    fig.tight_layout(w_pad=1.5)
    return fs.save(fig, out / "burden_coverage_response")


TERM_ORDER = [
    ("stratum: ONT_LRSC_R9", "platform: ONT LRSC R9 vs ONT 1kGP-1019", fs.PLATFORM["ONT_LRSC_R9"]),
    ("stratum: ONT_LRSC_R10", "platform: ONT LRSC R10 vs ONT 1kGP-1019", fs.PLATFORM["ONT_LRSC_R10"]),
    ("stratum: PacBio_HiFi", "platform: PacBio HiFi vs ONT 1kGP-1019", fs.PLATFORM["PacBio_HiFi"]),
    ("lcov", "coverage, per doubling", fs.GREY),
    ("ln50", "read N50, per doubling", fs.GREY),
    ("sigma", "excess depth noise, per +10%", fs.GREY),
    ("sex_call: male", "sex: male vs female", fs.GREY),
    ("superpopulation: AFR", "AFR vs EUR", fs.SUPERPOP["AFR"]),
    ("superpopulation: AMR", "AMR vs EUR", fs.SUPERPOP["AMR"]),
    ("superpopulation: EAS", "EAS vs EUR", fs.SUPERPOP["EAS"]),
    ("superpopulation: SAS", "SAS vs EUR", fs.SUPERPOP["SAS"]),
]


def _irr_axis(ax, lo, hi):
    ax.set_xscale("log")
    ticks = [t for t in (0.25, 0.5, 0.67, 0.8, 1, 1.25, 1.5, 2, 3, 4) if lo <= t <= hi]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.axvline(1, color=fs.GREY, lw=0.6, ls=(0, (3, 2)), zorder=0)


def fig_forest(irr: pd.DataFrame, sirr: pd.DataFrame, dev: pd.DataFrame, out: Path, titles: dict):
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.55, wspace=0.08)
    ax_a, ax_b = fig.add_subplot(gs[0, 0]), None
    ax_b = fig.add_subplot(gs[0, 1], sharey=ax_a)
    full = irr[irr.model == "full"]
    sel = [t for t in TERM_ORDER if t[0] in set(full["label"])]
    y = np.arange(len(sel))[::-1]
    vals = full[full.label.isin([t[0] for t in sel])]
    lo, hi = vals["irr_lo"].min() * 0.9, vals["irr_hi"].max() * 1.1
    for ax, outcome, letter in ((ax_a, "all_hc", "a"), (ax_b, "headline", "b")):
        f = full[full.outcome == outcome].set_index("label")
        for yy, (key, lab, col) in zip(y, sel):
            r = f.loc[key]
            ax.plot([r.irr_lo, r.irr_hi], [yy, yy], color=col, lw=1.2)
            ax.plot(r.irr, yy, "o", color=col, markersize=3.5)
        _irr_axis(ax, lo, hi)
        ax.set_xlim(lo, hi)
        ax.set_title(titles[outcome])
        ax.set_xlabel("incidence-rate ratio (95% CI)")
        fs.panel_letter(ax, letter, dx=-0.08 if letter == "b" else -0.62)
    ax_a.set_yticks(y)
    ax_a.set_yticklabels([t[1] for t in sel])
    plt.setp(ax_b.get_yticklabels(), visible=False)
    ax_a.set_ylim(-0.7, len(sel) - 0.3)

    # c: within-platform superpopulation IRRs (all HC)
    ax_c = fig.add_subplot(gs[1, 0])
    s = sirr[(sirr.outcome == "all_hc") & sirr.label.str.startswith("superpopulation") &
             (sirr.superpop_reference == "EUR") & ~sirr.cell_too_small]
    s = s[s.label.str.split(": ").str[1].isin(SUPERPOPS)]
    off = {st: (i - 1.5) * 0.17 for i, st in enumerate(STRATA)}
    sps = [sp for sp in SUPERPOPS if sp != "EUR"]
    for j, sp in enumerate(sps):
        for st in STRATA:
            r = s[(s.stratum == st) & (s.label == f"superpopulation: {sp}")]
            if len(r):
                r = r.iloc[0]
                yy = len(sps) - 1 - j + off[st]
                ax_c.plot([r.irr_lo, r.irr_hi], [yy, yy], color=fs.PLATFORM[st], lw=1.0)
                ax_c.plot(r.irr, yy, "o", color=fs.PLATFORM[st], markersize=3)
    ax_c.set_yticks(range(len(sps))[::-1])
    ax_c.set_yticklabels([f"{sp} vs EUR" for sp in sps])
    lo_c, hi_c = s["irr_lo"].min() * 0.92, s["irr_hi"].max() * 1.08
    _irr_axis(ax_c, lo_c, hi_c)
    ax_c.set_xlim(lo_c, hi_c)
    ax_c.set_ylim(-0.6, len(sps) - 0.4)
    ax_c.set_xlabel("incidence-rate ratio, all HC (95% CI)")
    ax_c.set_title(titles["within"])
    handles = [plt.Line2D([], [], marker="o", color=fs.PLATFORM[st], lw=1.0, markersize=3,
                          label=fs.PLATFORM_LABEL[st]) for st in STRATA]
    ax_c.legend(handles=handles, loc="lower right", handlelength=1.2)
    fs.panel_letter(ax_c, "c", dx=-0.62)

    # d: deviance explained
    ax_d = fig.add_subplot(gs[1, 1])
    models = [("platform_only", "platform only"), ("technical", "technical, one coverage slope"),
              ("technical_flex", "technical, per-platform coverage curve"),
              ("technical_sex_flex", "... + sex"), ("full_flex", "... + sex + superpopulation")]
    w = 0.38
    for k, (outcome, shade) in enumerate((("all_hc", "#4D4D4D"), ("headline", "#A6A6A6"))):
        dv = dev[dev.outcome == outcome].set_index("model")
        vals_d = [100 * dv.loc[m, "deviance_explained"] for m, _ in models]
        ax_d.barh(np.arange(len(models))[::-1] + (0.2 if k == 0 else -0.2), vals_d, height=w, color=shade,
                  label=OUTCOME_LABEL[outcome])
    ax_d.set_yticks(np.arange(len(models))[::-1])
    ax_d.set_yticklabels([m[1] for m in models])
    ax_d.yaxis.tick_right()
    ax_d.set_xlabel("deviance explained (%)")
    ax_d.set_xlim(0, 100)
    ax_d.set_title(titles["deviance"])
    ax_d.legend(loc="upper right", handlelength=1.0)
    fs.panel_letter(ax_d, "d", dx=-0.06)
    return fs.save(fig, out / "burden_irr_forest")


def _frac_points(ax, f, defs, ylabel):
    for j, (dname, _) in enumerate(defs):
        for i, s in enumerate(STRATA):
            r = f[(f.definition == dname) & (f.group == s)].iloc[0]
            x = j + (i - 1.5) * 0.18
            ax.plot([x, x], [100 * r.ci_lo, 100 * r.ci_hi], color=fs.PLATFORM[s], lw=1.2)
            ax.plot(x, 100 * r.fraction, "o", color=fs.PLATFORM[s], markersize=3.5,
                    label=fs.PLATFORM_LABEL[s] if j == 0 else None)
    ax.set_xticks(range(len(defs)))
    ax.set_xticklabels([d[1] for d in defs])
    ax.set_xlim(-0.5, len(defs) - 0.5)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0, None)
    ax.margins(y=0.06)


def fig_rare_gene(dist: pd.DataFrame, frac: pd.DataFrame, out: Path, titles: dict):
    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.25, 0.9, 0.9]})
    cats = sorted(dist["n_calls_capped5"].unique())
    shades = ["#F0F0F0", "#BDBDBD", "#737373", "#252525", "#000000", "#000000"]
    for i, s in enumerate(STRATA):
        left = 0.0
        sub = dist[dist.stratum == s].set_index("n_calls_capped5")
        for k, cnum in enumerate(cats):
            v = float(sub["fraction"].get(cnum, 0.0))
            ax_a.barh(i, 100 * v, left=100 * left, color=shades[k], edgecolor="black", linewidth=0.4, height=0.6,
                      label=(f"{int(cnum)}" if cnum < 5 else "5+") if i == 0 else None)
            left += v
    n = dist.groupby("stratum")["n_genomes"].sum()
    ax_a.set_yticks(range(len(STRATA)))
    ax_a.set_yticklabels([f"{fs.PLATFORM_LABEL[s]}\n(n={n.get(s, 0)})" for s in STRATA])
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 100)
    ax_a.set_xlabel("genomes (%)")
    ax_a.set_title(titles["dist"])
    ax_a.legend(title="calls per genome", loc="upper left", bbox_to_anchor=(0.0, -0.22), ncol=len(cats),
                handlelength=1.0, columnspacing=0.8, alignment="left")
    fs.panel_letter(ax_a, "a", dx=-0.42)

    f = frac[(frac.genome_set == "all_analysis") & frac.group.isin(STRATA)]
    _frac_points(ax_b, f, [("rare_exonic_headline", "headline\nclasses"), ("rare_exonic", "any HC\nclass")],
                 "genomes with \u2265 1 (%)")
    ax_b.set_title(titles["frac"])
    fs.panel_letter(ax_b, "b", dx=-0.30)
    _frac_points(ax_c, f, [("rare_exonic_headline_dosage", "any\noverlap"),
                           ("rare_exonic_headline_dosage_concordant", "dosage-\nconcordant")],
                 "genomes with \u2265 1 (%)")
    ax_c.set_title(titles["dosage"])
    ax_c.legend(loc="upper left", handlelength=1.0, bbox_to_anchor=(1.0, 1.0))
    fs.panel_letter(ax_c, "c", dx=-0.30)
    fig.tight_layout(w_pad=1.2)
    return fs.save(fig, out / "burden_rare_gene")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="din", required=True, help="burden output directory (summary tables)")
    ap.add_argument("--out", required=True, help="figure output directory")
    a = ap.parse_args(argv)
    din, out = Path(a.din), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    fs.apply_style()
    rd = lambda n: pd.read_csv(din / n, sep="\t")  # noqa: E731
    adj, mi = rd("adjusted_burden.tsv"), rd("model_inputs.tsv")
    reports = {
        "burden_raw_vs_adjusted": fig_raw_vs_adjusted(adj, rd("superpop_composition.tsv"), out, TITLES["raw_adj"]),
        "burden_coverage_response": fig_coverage(rd("coverage_response.tsv"), mi, out, TITLES["coverage"]),
        "burden_irr_forest": fig_forest(rd("model_irr.tsv"), rd("model_irr_by_stratum.tsv"), rd("model_deviance.tsv"),
                                        out, TITLES["forest"]),
        "burden_rare_gene": fig_rare_gene(rd("background_count_distribution.tsv"),
                                          rd("background_carrier_fraction.tsv"), out, TITLES["rare"]),
    }
    for k, v in reports.items():
        print(k, "overlaps:", v)


# Takeaway titles, each checked against the tables (docs/population/BURDEN.md):
#   AFR highest median on every platform raw and adjusted (superpop_burden.tsv);
#   adjusted platform medians 155-157 (all HC), 11.1-11.3 (headline) (adjusted_burden.tsv);
#   ONT local IRR/doubling 1.85 at 10x -> 1.08 at 27x; LRSC 0.92-1.03 (coverage_saturation.tsv);
#   headline still rising at 30-50x on R10 and PacBio, R9 CI includes 1 (coverage_saturation.tsv);
#   12-27% carry >= 1 rare exonic headline call, 51-66% any class; <= 0.8% an HI3 gene (background_carrier_fraction.tsv).
TITLES = {
    "raw_adj": {("all_hc", "raw"): "Raw counts differ by platform",
                ("all_hc", "adjusted"): "Adjusted: platforms align, AFR highest",
                ("headline", "raw"): "Raw headline counts are highest on HiFi",
                ("headline", "adjusted"): "Adjusted: AFR highest on every platform"},
    "coverage": {"all_hc": "All-HC counts level off above ~25x on ONT",
                 "headline": "Headline counts still rise at 30-50x on R10 and HiFi"},
    "forest": {"all_hc": "All HC: AFR excess after technical adjustment",
               "headline": "Headline classes: AFR excess persists",
               "within": "AFR excess replicates within every platform",
               "deviance": "Coverage curves carry most technical variance"},
    "rare": {"dist": "Most genomes carry none", "frac": "Frequently present",
             "dosage": "Under 1% hit a haploinsufficient gene"},
}

if __name__ == "__main__":
    main()
