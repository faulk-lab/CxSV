#!/usr/bin/env python
"""Spectrum-track figures (render from the summary tables the scripts write).

Inputs (<spectrum_dir> = <out_dir>/spectrum):
  structure/{class_rates,class_share_by_platform,per_genome_counts,size_hist,
             size_quantiles,core_size,flank_patterns,class_summary}.tsv
  distribution/{bins,hotspots,enrichment,callable_summary}.tsv
  adjudication/{class_precision,call_adjudication,contig_blocks,junction_matches}.tsv
  mechanism/mechanism_by_frequency.tsv (optional)
Outputs (<out>/, PNG + PDF each): spectrum_classes, spectrum_size_structure,
  spectrum_ideogram, spectrum_enrichment, spectrum_adjudication,
  spectrum_gallery, spectrum_mechanism (when its table exists); plus
  figure_checks.tsv (text-overlap report per figure; must be empty).
Style: lib/figstyle.py (apply_style, PLATFORM / CLASS palettes, panel_letter).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                       # noqa: E402
import pandas as pd                      # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "workflow" / "lib"))
from analysis.population.lib import figstyle as fs  # noqa: E402

PLATS = ["ONT_1kGP_1019", "ONT_LRSC_R9", "ONT_LRSC_R10", "PacBio_HiFi"]
HEADLINE = ["DEL+INV", "DUP+INV", "DEL+DUP+INV", "Complex_inversion", "DUP-TRP_INV-DUP", "CN_linked_gain",
            "CN_linked_loss", "CN_linked_gain_loss", "CN_nested_gain", "Chromothripsis_like",
            "CN_plus_orientation_change", "BND_cluster"]
SUPPLEMENT = ["Nested_SV", "Multi_breakpoint_cluster", "Complex_other", "Overlapping_types", "INS+DEL"]


def kfmt(x, _=None):
    """Human-readable count / length ticks (k / M suffixes)."""
    if x == 0:
        return "0"
    a = abs(x)
    for d, s in ((1e9, "B"), (1e6, "M"), (1e3, "k")):
        if a >= d:
            v = x / d
            return f"{v:.0f}{s}" if v == int(v) else f"{v:.1f}{s}"
    if a < 1:
        return f"{x:g}"
    return f"{x:.0f}"


def bpfmt(x, _=None):
    for d, s in ((1e6, " Mb"), (1e3, " kb")):
        if x >= d:
            v = x / d
            return f"{v:g}{s}"
    return f"{x:g} bp"


def lab(c):
    return fs.CLASS_LABEL.get(c, c)


# ------------------------------------------------------------------ figure 1
def fig_classes(sd: Path, out: Path):
    cr = pd.read_csv(sd / "structure" / "class_rates.tsv", sep="\t")
    pg = pd.read_csv(sd / "structure" / "per_genome_counts.tsv", sep="\t")
    share = pd.read_csv(sd / "structure" / "class_share_by_platform.tsv", sep="\t")
    ng = pg.groupby("stratum").size()
    order = HEADLINE + SUPPLEMENT
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1], height_ratios=[1, 1], wspace=0.55, hspace=0.75)
    ax = fig.add_subplot(gs[:, 0])
    y = np.arange(len(order))[::-1]
    off = dict(zip(PLATS, np.linspace(-0.27, 0.27, 4)))
    for st in PLATS:
        d = cr[cr["stratum"] == st].set_index("Cmplx_Class").reindex(order)
        ax.scatter(d["mean"].clip(lower=1e-3), y + off[st], s=11, color=fs.PLATFORM[st], zorder=3,
                   label=f"{fs.PLATFORM_LABEL[st]} (n = {ng.get(st, 0)})", edgecolor="none")
    allm = cr[cr["stratum"] == "all"].set_index("Cmplx_Class").reindex(order)["mean"]
    ax.scatter(allm, y, marker="|", s=90, color="black", zorder=4, label="all genomes (n = %d)" % len(pg))
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels([lab(c) for c in order])
    ax.axhline(y[len(HEADLINE) - 1] - 0.5, color=fs.GREY, lw=0.5, ls=":")
    ax.text(0.01, y[len(HEADLINE) - 1] - 0.15, "headline classes \u2191", transform=ax.get_yaxis_transform(), ha="left", va="top", color="#444444", fontsize=6)
    ax.text(0.01, y[len(HEADLINE)] - 0.35, "supplement classes \u2193", transform=ax.get_yaxis_transform(), ha="left", va="top", color="#444444", fontsize=6)
    ax.set_xlabel("HC calls per genome (mean)")
    ax.xaxis.set_major_formatter(FuncFormatter(kfmt))
    ax.set_xlim(2e-3, 200)
    ax.set_ylim(-0.8, len(order) + 0.6)
    ax.set_title("Class rates agree across platforms within 5-fold")
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.1), ncol=2, fontsize=6, handletextpad=0.2, columnspacing=0.8)
    fs.panel_letter(ax, "a", dx=-0.62)
    # b: per-genome distributions
    bx = fig.add_subplot(gs[0, 1])
    data_h = [pg.loc[pg["stratum"] == st, "headline"].to_numpy() for st in PLATS]
    data_s = [pg.loc[pg["stratum"] == st, "supplement"].to_numpy() for st in PLATS]
    pos = np.arange(len(PLATS))
    for vals, x0, alpha in ((data_h, -0.18, 1.0), (data_s, 0.18, 0.45)):
        vp = bx.violinplot(vals, positions=pos + x0, widths=0.32, showextrema=False)
        for b, st in zip(vp["bodies"], PLATS):
            b.set_facecolor(fs.PLATFORM[st]); b.set_alpha(alpha); b.set_edgecolor("none")
        bx.scatter(pos + x0, [np.median(v) for v in vals], marker="_", s=60, color="black", zorder=3)
    bx.set_yscale("symlog", linthresh=10)
    bx.yaxis.set_major_formatter(FuncFormatter(kfmt))
    bx.set_xticks(pos)
    bx.set_xticklabels([fs.PLATFORM_LABEL[s].replace(" ", "\n", 1) for s in PLATS])
    bx.set_ylabel("HC calls per genome")
    bx.set_title("Per-genome burden: headline (solid), supplement (pale)")
    fs.panel_letter(bx, "b", dx=-0.3)
    # c: headline class composition per platform
    cx = fig.add_subplot(gs[1, 1])
    sh = share[share["Cmplx_Class"].isin(HEADLINE)].copy()
    sh["share_h"] = sh["calls"] / sh.groupby("stratum")["calls"].transform("sum")
    left = np.zeros(len(PLATS))
    for c in HEADLINE:
        v = sh[sh["Cmplx_Class"] == c].set_index("stratum").reindex(PLATS)["share_h"].fillna(0).to_numpy()
        cx.barh(pos, v, left=left, color=fs.CLASS[c], height=0.7, edgecolor="white", linewidth=0.3)
        left += v
    cx.set_yticks(pos)
    cx.set_yticklabels([fs.PLATFORM_LABEL[s] for s in PLATS])
    cx.invert_yaxis()
    cx.set_xlim(0, 1)
    cx.set_xlabel("share of headline calls")
    cx.set_title("Headline class mix by platform")
    fs.panel_letter(cx, "c", dx=-0.42)
    top = [c for c in HEADLINE if sh.loc[sh["Cmplx_Class"] == c, "share_h"].max() >= 0.04]
    handles = [plt.Rectangle((0, 0), 1, 1, color=fs.CLASS[c]) for c in top]
    cx.legend(handles, [lab(c) for c in top], loc="upper center", bbox_to_anchor=(0.45, -0.38), ncol=3, fontsize=6,
              handlelength=0.8, columnspacing=0.6, handletextpad=0.3)
    return save(fig, out / "spectrum_classes")


# ------------------------------------------------------------------ figure 2
def fig_size_structure(sd: Path, out: Path):
    hist = pd.read_csv(sd / "structure" / "size_hist.tsv", sep="\t")
    q = pd.read_csv(sd / "structure" / "size_quantiles.tsv", sep="\t").set_index("Cmplx_Class")
    core = pd.read_csv(sd / "structure" / "core_size.tsv", sep="\t")
    fp = pd.read_csv(sd / "structure" / "flank_patterns.tsv", sep="\t")
    order = [c for c in HEADLINE + SUPPLEMENT if c in q.index]
    fig = plt.figure(figsize=(7.2, 6.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1], height_ratios=[1.5, 1], wspace=1.15, hspace=0.45)
    ax = fig.add_subplot(gs[:, 0])
    for i, c in enumerate(order):
        h = hist[hist["Cmplx_Class"] == c].sort_values("log10_bin")
        yb = len(order) - 1 - i
        if h.empty:
            continue
        d = h["calls"].to_numpy() / h["calls"].max() * 0.85
        x = 10 ** (h["log10_bin"].to_numpy() + 0.05)
        ax.fill_between(x, yb, yb + d, color=fs.CLASS[c], alpha=0.9, lw=0, step="mid")
        ax.plot([q.at[c, "q50"]] * 2, [yb, yb + 0.85], color="black", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlim(300, 2.5e7)
    ax.xaxis.set_major_formatter(FuncFormatter(bpfmt))
    ax.set_yticks(np.arange(len(order)) + 0.3)
    ax.set_yticklabels([f"{lab(c)} ({kfmt(q.at[c, 'calls'])})" for c in order[::-1]])
    ax.set_ylim(-0.2, len(order))
    ax.set_xlabel("linked-core span (intra-chromosomal calls); bar = median")
    ax.set_title("CN classes span hundreds of kb")
    fs.panel_letter(ax, "a", dx=-0.95)
    # b: junction count heatmap
    bx = fig.add_subplot(gs[0, 1])
    jorder = [c for c in order if c in set(core["Cmplx_Class"])]
    m = core.pivot(index="Cmplx_Class", columns="core_size_capped", values="calls").reindex(jorder).fillna(0)
    m = m.reindex(columns=range(0, 11), fill_value=0)
    frac = m.div(m.sum(1), axis=0)
    im = bx.imshow(frac.to_numpy(), aspect="auto", cmap="Blues", vmin=0, vmax=1)
    bx.set_yticks(range(len(jorder)))
    bx.set_yticklabels([lab(c) for c in jorder], fontsize=6)
    bx.set_xticks(range(11))
    bx.set_xticklabels([str(i) if i < 10 else "10+" for i in range(11)])
    bx.set_xlabel("junctions in linked core (0 = CN-only call)")
    bx.set_title("Most calls have 2-4 linked junctions")
    cb = fig.colorbar(im, ax=bx, fraction=0.05, pad=0.02)
    cb.set_label("share of class calls", fontsize=6)
    cb.ax.tick_params(labelsize=6)
    fs.panel_letter(bx, "b", dx=-0.95)
    # c: arrangement around the inversion
    cx = fig.add_subplot(gs[1, 1])
    inv_classes = ["DEL+INV", "DUP+INV", "DEL+DUP+INV", "Chromothripsis_like", "CN_linked_gain", "CN_linked_loss"]
    pats = ["DEL-INV-DEL", "DEL-INV", "DUP-INV-DUP", "DUP-INV", "INV+internal CN", "INV+distal CN", "no CN junction"]
    pcol = {"DEL-INV-DEL": "#0072B2", "DEL-INV": "#56B4E9", "DUP-INV-DUP": "#E69F00", "DUP-INV": "#F0C26B",
            "INV+internal CN": "#009E73", "INV+distal CN": "#9E9E9E", "no CN junction": "#D9D9D9"}
    sub = fp[fp["Cmplx_Class"].isin(inv_classes) & (fp["flank_pattern"] != "no INV")]
    tot = sub.groupby("Cmplx_Class")["calls"].sum()
    left = np.zeros(len(inv_classes))
    for pt in pats:
        v = np.array([sub[(sub["Cmplx_Class"] == c) & (sub["flank_pattern"] == pt)]["calls"].sum() / tot.get(c, np.nan)
                      for c in inv_classes])
        v = np.nan_to_num(v)
        cx.barh(range(len(inv_classes)), v, left=left, color=pcol[pt], height=0.7, label=pt, edgecolor="white", lw=0.3)
        left += v
    cx.set_yticks(range(len(inv_classes)))
    cx.set_yticklabels([f"{lab(c)} ({kfmt(tot.get(c, 0))})" for c in inv_classes], fontsize=6)
    cx.invert_yaxis()
    cx.set_xlim(0, 1)
    cx.set_xlabel("share of calls with an inversion junction")
    cx.set_title("Deletions and duplications flank inversions")
    cx.legend(loc="upper center", bbox_to_anchor=(0.3, -0.3), ncol=3, fontsize=6, handlelength=0.8,
              columnspacing=0.6, handletextpad=0.3)
    fs.panel_letter(cx, "c", dx=-0.95)
    return save(fig, out / "spectrum_size_structure")


CHECKS = []


def save(fig, stem):
    bad = fs.save(fig, str(stem))
    CHECKS.append({"figure": Path(stem).name, "overlaps": len(bad), "detail": "; ".join(f"{a}|{b}" for a, b in bad)[:500]})
    plt.close(fig)
    return bad


# ------------------------------------------------------------------ figure 3
CTX_COL = {"SD/NAHR substrate": "#0072B2", "subtelomeric": "#CC79A7", "TR-driven": "#E69F00", "other": "#555555"}


def fig_ideogram(sd: Path, out: Path):
    from matplotlib.colors import LogNorm
    bins = pd.read_csv(sd / "distribution" / "bins.tsv", sep="\t")
    hot = pd.read_csv(sd / "distribution" / "hotspots.tsv", sep="\t")
    chroms = list(dict.fromkeys(bins["chrom"]))
    order = sorted(chroms, key=lambda c: (c in ("chrX", "chrY"), int(c[3:]) if c[3:].isdigit() else ord(c[3])))
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    norm = LogNorm(vmin=1, vmax=max(10, bins["sites"].max()))
    cmap = plt.get_cmap("viridis")
    h = 0.62
    for i, c in enumerate(order):
        b = bins[bins["chrom"] == c]
        y = len(order) - 1 - i
        L = b["end"].max() / 1e6
        ax.add_patch(plt.Rectangle((0, y), L, h, facecolor="#F2F2F2", edgecolor="#777777", lw=0.4))
        for r in b.itertuples():
            if r.sites > 0:
                ax.add_patch(plt.Rectangle((r.start / 1e6, y), (r.end - r.start) / 1e6, h, color=cmap(norm(r.sites)), lw=0))
            if r.callable_fraction < 0.5:
                ax.add_patch(plt.Rectangle((r.start / 1e6, y - 0.12), (r.end - r.start) / 1e6, 0.08, color="#BBBBBB", lw=0))
        hs = hot[hot["chrom"] == c]
        for r in hs.itertuples():
            art = r.assessment.startswith("possible")
            ax.scatter((r.start + r.end) / 2e6, y + h + 0.17, marker="v", s=14, zorder=4,
                       facecolor="white" if art else CTX_COL[r.context_class], edgecolor=CTX_COL[r.context_class], lw=0.7)
        if c == "chrY":
            ax.text(L + 3, y + h / 2, "not in null (<0.1% callable)", fontsize=6, va="center", color="#555555")
    ax.set_yticks(np.arange(len(order)) + h / 2)
    ax.set_yticklabels([c.replace("chr", "") for c in order[::-1]])
    ax.set_xlim(-2, 252)
    ax.set_ylim(-0.4, len(order) + 0.2)
    ax.set_xlabel("position on T2T-CHM13 (Mb)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    nh = len(hot)
    nart = int(hot["assessment"].str.startswith("possible").sum()) if nh else 0
    ax.set_title(f"{nh} hotspot bins, {nart} of them flagged as possible mapping artefacts (n = {kfmt(bins['sites'].sum())} sites)")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cax = fig.add_axes([0.40, 0.255, 0.18, 0.016])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("distinct CxSV sites per 1 Mb bin", fontsize=6)
    cb.ax.tick_params(labelsize=6)
    cb.ax.xaxis.set_major_formatter(FuncFormatter(kfmt))
    from matplotlib.lines import Line2D
    hl = [Line2D([], [], marker="v", ls="", color=CTX_COL[k], markerfacecolor=CTX_COL[k], markersize=4, label=f"hotspot: {k}")
          for k in CTX_COL]
    hl += [Line2D([], [], marker="v", ls="", color="#555555", markerfacecolor="white", markersize=4,
                  label="open = possible mapping artefact"),
           plt.Rectangle((0, 0), 1, 1, color="#BBBBBB", label="bar under bin: <50% callable")]
    ax.legend(handles=hl, loc="lower right", bbox_to_anchor=(1.0, 0.02), fontsize=6, ncol=1, handletextpad=0.3)
    ax.margins(y=0.02)
    return save(fig, out / "spectrum_ideogram")


# ------------------------------------------------------------------ figure 4
FEAT_LABEL = {"breakend_SD": "breakend in segmental duplication", "breakend_TR": "breakend in tandem repeat",
              "subtelomeric": "breakend within 500 kb of telomere", "breakend_satellite": "breakend in satellite*",
              "span_gene": "span overlaps a gene", "span_exon": "span overlaps an exon"}


def fig_enrichment(sd: Path, out: Path):
    e = pd.read_csv(sd / "distribution" / "enrichment.tsv", sep="\t")
    e = e[e["unit"] == "sites"]
    feats = ["breakend_SD", "breakend_TR", "subtelomeric", "breakend_satellite", "span_gene", "span_exon"]
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    style = {("callable_matched", "headline"): (fs.CLASS["DEL+INV"], "o", "filled", -0.21),
             ("callable_matched", "supplement"): (fs.GREY, "o", "filled", -0.07),
             ("all_sites", "headline"): (fs.CLASS["DEL+INV"], "o", "open", 0.07),
             ("all_sites", "supplement"): (fs.GREY, "o", "open", 0.21)}
    for (ss, g), (col, mk, fill, off) in style.items():
        d = e[(e["site_set"] == ss) & (e["group"] == g)].set_index("feature").reindex(feats)
        y = np.arange(len(feats))[::-1] + off
        f = d["fold"].clip(lower=0.01).to_numpy()
        lo, hi = d["ci_lo"].clip(lower=0.01).to_numpy(), d["ci_hi"].clip(lower=0.01, upper=100).to_numpy()
        ax.hlines(y, lo, hi, color=col, lw=0.9)
        n = int(d["n"].iloc[0])
        lbl = f"{'headline' if g == 'headline' else 'supplement'}, {'both ends callable' if ss == 'callable_matched' else 'all sites'} (n = {kfmt(n)})"
        ax.scatter(f, y, s=16, marker=mk, facecolor=col if fill == "filled" else "white", edgecolor=col, lw=0.9,
                   zorder=3, label=lbl)
    ax.axvline(1, color="black", lw=0.5, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(0.01, 30)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    ax.set_yticks(np.arange(len(feats))[::-1])
    ax.set_yticklabels([FEAT_LABEL[f] for f in feats])
    ax.set_xlabel("fold enrichment vs callability-matched permutation (95% CI)")
    ax.set_title("SDs, tandem repeats and subtelomeres attract CxSV breakends; genes are depleted")
    ax.legend(loc="lower left", fontsize=6, handletextpad=0.2, borderaxespad=0.2)
    ax.text(1.0, -0.2, "* HC excludes satellite-anchored calls by construction", transform=ax.transAxes,
            ha="right", va="top", fontsize=6, color="#555555")
    return save(fig, out / "spectrum_enrichment")


# ------------------------------------------------------------------ figure 5
STATUS_COL = {"supported": "#0072B2", "contradicted": "#E69F00", "unresolved_partial": "#9ECAE1",
              "unresolved_one_haplotype": "#BDBDBD", "unresolved_no_span": "#E0E0E0",
              "unassessable_no_junctions": "#FFFFFF"}
STATUS_LABEL = {"supported": "supported", "contradicted": "contradicted", "unresolved_partial": "unresolved: partial match",
                "unresolved_one_haplotype": "unresolved: one haplotype only", "unresolved_no_span": "unresolved: no spanning contig",
                "unassessable_no_junctions": "no linked junction (CN-only)"}


def fig_adjudication(sd: Path, out: Path):
    pr = pd.read_csv(sd / "adjudication" / "class_precision.tsv", sep="\t")
    cls = [c for c in HEADLINE if c in set(pr["Cmplx_Class"])]
    pr = pr.set_index("Cmplx_Class")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw={"width_ratios": [1, 1.1], "wspace": 0.08}, sharey=True)
    y = np.arange(len(cls))[::-1]
    left = np.zeros(len(cls))
    for k, col in STATUS_COL.items():
        v = pr.reindex(cls)[k].fillna(0).to_numpy()
        if v.sum() == 0:
            continue
        ax.barh(y, v, left=left, color=col, height=0.7, edgecolor="#777777", lw=0.3, label=STATUS_LABEL[k])
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels([f"{lab(c)}" for c in cls])
    ax.set_xlabel("sampled calls (assembly individuals)")
    ax.set_title("Adjudication outcome per class")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), fontsize=6, ncol=2, handlelength=0.8, columnspacing=0.6)
    fs.panel_letter(ax, "a", dx=-0.55)
    d = pr.reindex(cls)
    ok = (d["supported"] + d["contradicted"]) > 0
    bx.hlines(y[ok], d["ci_lo"][ok], d["ci_hi"][ok], color=fs.CLASS["DEL+INV"], lw=1.0)
    bx.scatter(d["precision"][ok], y[ok], s=22, color=fs.CLASS["DEL+INV"], zorder=3, label="assembly-adjudicated precision (Wilson 95% CI)")
    bx.scatter(d["vcf_support_rate"], y, s=22, marker="D", facecolor="white", edgecolor="#E69F00", lw=0.9, zorder=3,
               label="VCF-based support rate (same calls)")
    bx.scatter(d["null_support_rate"], y, s=18, marker="x", color=fs.GREY, zorder=3, label="shifted-junction null")
    for yy, c in zip(y, cls):
        n = int(d.at[c, "supported"] + d.at[c, "contradicted"])
        bx.text(1.03, yy, f"{int(d.at[c, 'supported'])}/{n}", fontsize=6, va="center", ha="left", color="#444444",
                transform=bx.get_yaxis_transform())
    bx.set_xlim(-0.03, 1.03)
    bx.set_xlabel("fraction of calls")
    bx.set_title("Assembly precision vs VCF support")
    bx.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), fontsize=6, ncol=1)
    fs.panel_letter(bx, "b", dx=-0.06)
    return save(fig, out / "spectrum_adjudication")


# ------------------------------------------------------------------ figure 6
def contig_event(blocks: pd.DataFrame, call: pd.Series, pad: int = 20000, merge_bp: int = 300):
    """events.yaml-shaped reconstruction from one contig's alignment blocks:
    reference segments are the intervals between block ends inside the
    region; the derivative is the contig's block order with orientation."""
    chrom = call["Chr"]
    lo, hi = int(call["core_start"]) - pad, int(call["core_end"]) + pad
    b = blocks[(blocks["chrom"] == chrom) & (blocks["re"] > lo) & (blocks["rs"] < hi)].sort_values("qs")
    if b.empty:
        return None
    cuts = sorted({max(lo, min(hi, int(v))) for v in pd.concat([b["rs"], b["re"]])} | {lo, hi})
    merged = [cuts[0]]
    for v in cuts[1:]:
        if v - merged[-1] >= merge_bp:
            merged.append(v)
    merged[-1] = hi
    names = ["p"] + [chr(65 + i) for i in range(len(merged) - 3)] + ["q"]
    if len(names) > 12:
        return None
    segs = {n: [chrom, merged[i], merged[i + 1]] for i, n in enumerate(names)}
    path = []
    for r in b.itertuples():
        s0, e0 = max(r.rs, lo), min(r.re, hi)
        cover = [n for n in names if segs[n][1] < e0 - merge_bp / 2 and segs[n][2] > s0 + merge_bp / 2]
        if r.strand == "-":
            cover = cover[::-1]
        for n in cover:
            el = n + r.strand
            if not path or path[-1] != el:
                path.append(el)
    if not path:
        return None
    return {"id": "", "name": "", "segments": segs, "paths": {"contig": path}}


def drawable(ev, max_segments: int = 6, max_path: int = 10) -> bool:
    """Gallery filter: the contig runs flank to flank (p ... q in either
    orientation), shows at least one novel adjacency, and has few segments
    and a short path (excludes tandem-repeat-like ladders)."""
    path = ev["paths"]["contig"]
    if len(ev["segments"]) - 2 > max_segments or len(path) < 3 or len(path) > max_path:
        return False
    spans = (path[0] == "p+" and path[-1] == "q+") or (path[0] == "q-" and path[-1] == "p-")
    names = list(ev["segments"])
    fwd = [n + "+" for n in names]
    return spans and path != fwd and path != [n[:-1] + "-" for n in fwd][::-1]


def fig_gallery(sd: Path, out: Path, picks: int = 6):
    from cxsv_recon_figure import STYLE, draw_event, draw_legend
    adj = pd.read_csv(sd / "adjudication" / "call_adjudication.tsv", sep="\t")
    bl = pd.read_csv(sd / "adjudication" / "contig_blocks.tsv", sep="\t")
    sup = adj[(adj["status"] == "SUPPORTED") & (~adj["core_inter"].astype(bool))].copy()
    sup["best"] = sup[[c for c in sup.columns if c.endswith("_frac") and c.startswith("hap") and "breakend" not in c]].max(1)
    chosen = []
    for c in HEADLINE:
        cand = sup[sup["Cmplx_Class"] == c].sort_values(["best", "core_size", "core_span_bp"], ascending=[False, False, True])
        for r in cand.itertuples():
            key = (r.cohort, r.sample_id, r.locus_id)
            b = bl[(bl["cohort"] == key[0]) & (bl["sample_id"] == key[1]) & (bl["locus_id"] == key[2])]
            if b.empty:
                continue
            hap = b["haplotype"].value_counts().index[0]
            bb = b[b["haplotype"] == hap]
            q = bb["qname"].value_counts().index[0]
            ev = contig_event(bb[bb["qname"] == q], pd.Series(r._asdict()))
            if ev is None or not drawable(ev):
                continue
            gene = str(r.core_genes) if isinstance(r.core_genes, str) and r.core_genes else None
            ev.update(title=f"{lab(c)}: {r.individual_id} {hap}", gene=(gene.split(',')[0] if gene else None))
            chosen.append(ev)
            break
        if len(chosen) >= picks:
            break
    if not chosen:
        return ["no gallery candidates"]
    with matplotlib.rc_context(STYLE):
        ncol = 2
        nrow = int(np.ceil(len(chosen) / ncol))
        fig = plt.figure(figsize=(7.2, 1.75 * nrow + 0.4))
        for i, ev in enumerate(chosen):
            r, cidx = divmod(i, ncol)
            ax = fig.add_axes((0.08 + cidx * 0.5, 1 - (r + 1) * (0.92 / nrow) + 0.08 / nrow, 0.40, 0.92 / nrow * 0.5))
            draw_event(ax, dict(ev, ax_width_in=7.2 * 0.40))
            lo, hi = ax.get_xlim()
            ax.set_xticks([t for t in ax.get_xticks() if lo <= t <= hi])
        draw_legend(fig, rect=(0.02, 0.0, 0.96, 0.035))
        return save(fig, out / "spectrum_gallery")


# ------------------------------------------------------------------ figure 7
def fig_mechanism(sd: Path, out: Path):
    p = sd / "mechanism" / "mechanism_by_frequency.tsv"
    if not p.exists():
        return []
    t = pd.read_csv(p, sep="\t")
    order = ["blunt", "microhomology 1-20 bp", "homology 21-200 bp", "long homology (>200 bp)",
             "small insertion 1-20 bp", "insertion >20 bp", "insertion (dup as INS)", "within-alignment indel"]
    cols = ["#56B4E9", "#0072B2", "#003F63", "#009E73", "#F0C26B", "#E69F00", "#CC79A7", "#D9D9D9"]
    present = set(t.loc[t["junctions"] > 0, "mechanism"])
    cols = [c for k, c in zip(order, cols) if k in present]
    order = [k for k in order if k in present]
    groups = sorted(t["frequency_group"].unique())
    fig, ax = plt.subplots(figsize=(5.0, 1.9))
    for gi, g in enumerate(groups):
        d = t[t["frequency_group"] == g].set_index("mechanism").reindex(order)["junctions"].fillna(0)
        frac = d / d.sum()
        left = 0
        for k, c in zip(order, cols):
            ax.barh(gi, frac[k], left=left, color=c, height=0.6, edgecolor="white", lw=0.3, label=k if gi == 0 else None)
            left += frac[k]
        ax.text(1.01, gi, f"n = {int(d.sum())} junctions", va="center", fontsize=6, transform=ax.get_yaxis_transform())
    ax.set_yticks(range(len(groups)))
    ax.set_yticklabels(groups)
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of assembly-matched core junctions")
    ax.set_title("Junction signatures of assembly-supported calls by site frequency")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.45), ncol=3, fontsize=6, handlelength=0.8, columnspacing=0.6)
    return save(fig, out / "spectrum_mechanism")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--spectrum-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only", nargs="*", default=None)
    a = ap.parse_args(argv)
    sd, out = Path(a.spectrum_dir), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    figs = {"classes": fig_classes, "size_structure": fig_size_structure, "ideogram": fig_ideogram,
            "enrichment": fig_enrichment, "adjudication": fig_adjudication, "gallery": fig_gallery,
            "mechanism": fig_mechanism}
    for name, f in figs.items():
        if a.only and name not in a.only:
            continue
        fs.apply_style()
        bad = f(sd, out)
        print(name, "overlaps:", bad)
    pd.DataFrame(CHECKS).to_csv(out / "figure_checks.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
