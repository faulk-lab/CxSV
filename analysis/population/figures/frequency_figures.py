#!/usr/bin/env python
"""Frequency-track figures, rendered from the summary tables only.

Inputs  part_a/frequency/{spectrum,differentiation,novelty,constraint}/*.tsv,
        part_a/frequency/{site_sensitivity,frequency_denominators}.tsv
Outputs part_a/frequency/figures/ (PNG + PDF):
  frequency_sfs              carrier-count spectrum, bins by class, projected
                             per-platform spectra, single-platform excess
  frequency_superpop         carrier-profile PCA (superpopulation, platform,
                             single platform), equal-n sharing, top
                             differentiated sites
  frequency_novelty          catalogue representation by frequency bin and class
  frequency_constraint       observed / expected overlap by frequency and the
                             frequency trend
  frequency_site_sensitivity site-rule sensitivity, singleton fragments and
                             per-individual singleton burden by platform
Each save prints the figstyle overlap report; it must be [].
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
from matplotlib.ticker import FuncFormatter  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import figstyle as fs  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402

BINS = ["singleton", "rare", "low", "common"]
BIN_LABEL = {"singleton": "singleton", "rare": "rare (<1%)", "low": "low (1-5%)", "common": "common (≥5%)"}
BIN_COLOR = {"singleton": "#08306B", "rare": "#2171B5", "low": "#6BAED6", "common": "#C6DBEF"}
CAT_COLOR = {"HGSVC3": "#0072B2", "HPRC_r2": "#E69F00", "CoLoRSdb": "#009E73", "gnomAD_SV": "#CC79A7",
             "any": "#4D4D4D"}
CAT_LABEL = {"HGSVC3": "HGSVC3", "HPRC_r2": "HPRC r2", "CoLoRSdb": "CoLoRSdb", "gnomAD_SV": "gnomAD-SV v4.1",
             "any": "any catalogue"}
FEAT = ["exon", "gene", "loeuf_d1", "clingen_ds", "omim"]
FEAT_LABEL = {"exon": "exon", "gene": "gene body", "loeuf_d1": "LOEUF\nfirst decile", "clingen_ds": "ClinGen\nHI/TS 3",
              "omim": "OMIM\ndisease gene"}
HEAD_COLOR, SUPP_COLOR = "#0072B2", fs.GREY


def kfmt(x, _=None):
    x = float(x)
    if abs(x) >= 1e6:
        return f"{x / 1e6:.1f}M".replace(".0M", "M")
    if abs(x) >= 1e3:
        return f"{x / 1e3:.1f}k".replace(".0k", "k")
    return f"{x:g}"


def pct(x, _=None):
    return f"{100 * x:.0f}%"


def read(d, name):
    return pd.read_csv(Path(d) / name, sep="\t")


# ─── figure 1: spectrum ──────────────────────────────────────────────────────
K_EDGES = [(1, 1), (2, 2), (3, 4), (5, 9), (10, 14), (15, 74), (75, 10 ** 9)]


def k_lab(lo, hi):
    return f"≥{lo}" if hi >= 10 ** 9 else (str(lo) if lo == hi else f"{lo}–{hi}")


def fig_sfs(F, out):
    sfs = read(F / "spectrum", "sfs_counts.tsv")
    bins = read(F / "spectrum", "sfs_by_class.tsv")
    proj = read(F / "spectrum", "platform_projected_sfs.tsv")
    psum = read(F / "spectrum", "platform_bin_summary.tsv")
    sp = read(F / "spectrum", "single_platform.tsv")
    n_pop = int(read(F, "frequency_denominators.tsv").set_index("group").loc["all", "n"])
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.4), gridspec_kw={"hspace": 0.75, "wspace": 0.62})

    ax = axes[0, 0]
    x = np.arange(len(K_EDGES))
    for grp, col, lab in (("headline", HEAD_COLOR, "headline classes"), ("supplement", SUPP_COLOR, "supplement classes")):
        g = sfs[sfs["group"] == grp]
        tot = g["n_sites"].sum()
        y = [g.loc[(g["n_carriers"] >= lo) & (g["n_carriers"] <= hi), "n_sites"].sum() / tot for lo, hi in K_EDGES]
        ax.plot(x, y, "-o", color=col, ms=3.5, label=f"{lab} (n = {kfmt(tot)} sites)")
    ax.set_xticks(x, [k_lab(*e) for e in K_EDGES], rotation=45, ha="right")
    ax.set_xlabel(f"unrelated carriers (of {kfmt(n_pop)})")
    ax.set_ylabel("share of sites")
    ax.yaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_ylim(0, 0.82)
    ax.legend(loc="upper right", handlelength=1.2)
    ax.set_title("Most sites have a single carrier")
    fs.panel_letter(ax, "a")

    ax = axes[0, 1]
    cl = bins[(bins["level"] == "class") & (bins["n_sites"] >= 20)].copy()
    cl = cl.sort_values(["headline", "frac_singleton"], ascending=[False, True])
    y = np.arange(len(cl))
    left = np.zeros(len(cl))
    for b in BINS:
        v = cl[f"frac_{b}"].to_numpy()
        ax.barh(y, v, left=left, color=BIN_COLOR[b], height=0.75, label=BIN_LABEL[b], edgecolor="white", lw=0.3)
        left += v
    ax.set_yticks(y, [fs.CLASS_LABEL.get(c, c) for c in cl["name"]])
    for tl, h in zip(ax.get_yticklabels(), cl["headline"]):
        tl.set_color("black" if h else fs.GREY)
    for yy, n in zip(y, cl["n_sites"]):
        ax.text(1.02, yy, kfmt(n), va="center", fontsize=6)
    nh = int(cl["headline"].sum())
    ax.axhline(nh - 0.5, color="black", lw=0.5)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, len(cl) - 0.4)
    ax.xaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_xlabel("share of sites in frequency bin (right: n sites)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.2), ncol=4, handlelength=0.9, columnspacing=0.8)
    ax.set_title("Singletons are the majority in every class\n(grey labels: supplement classes)")
    fs.panel_letter(ax, "b", dx=-0.62)

    ax = axes[1, 0]
    g = proj[proj["group"] == "all"]
    m = int(g["m"].iloc[0])
    for st in fs.PLATFORM:
        gs = g[g["stratum"] == st]
        tot = gs["expected_sites"].sum()
        js = gs[gs["carriers"] <= 10]
        n = int(gs["n_stratum"].iloc[0])
        ax.plot(js["carriers"], js["expected_sites"] / tot, "-o", ms=2.5, color=fs.PLATFORM[st],
                label=f"{fs.PLATFORM_LABEL[st]} (n = {n})")
    ax.set_yscale("log")
    ax.set_xticks(range(1, 11))
    ax.set_xlabel(f"carriers in a random {m}-individual subsample")
    ax.set_ylabel("share of segregating sites")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100 * v:g}%"))
    ax.legend(loc="upper right", handlelength=1.2)
    ax.set_title(f"Platform spectra are similar after\nprojection to n = {m}")
    fs.panel_letter(ax, "c")

    ax = axes[1, 1]
    kb = ["3-4", "5-9", "10-14", "15-74", ">=75"]
    any_ = sp[sp["platform"] == "any"].set_index("carrier_bin").reindex(kb)
    x = np.arange(len(kb))
    bottom = np.zeros(len(kb))
    for st in fs.PLATFORM:
        v = sp[sp["platform"] == st].set_index("carrier_bin").reindex(kb)
        frac = (v["observed"] / v["n_sites"]).fillna(0).to_numpy()
        ax.bar(x, frac, bottom=bottom, color=fs.PLATFORM[st], width=0.65, label=fs.PLATFORM_LABEL[st])
        bottom += frac
    exp = (any_["expected"] / any_["n_sites"]).to_numpy()
    ax.scatter(x, exp, marker="_", s=160, color="black", lw=1.2, zorder=3, label="expected by chance")
    for xx, o, e, n in zip(x, any_["observed"], any_["expected"], any_["n_sites"]):
        ax.text(xx, max(o / n, e / n) + 0.02, f"{o / e:.0f}×" if e > 0.5e-3 and o > 0 else "0", ha="center",
                fontsize=6)
    ax.set_xticks(x, [k.replace(">=", "≥").replace("-", "–") for k in kb])
    ax.set_xlabel("unrelated carriers")
    ax.set_ylabel("one-platform sites")
    ax.yaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_ylim(0, 0.5)
    ax.legend(loc="upper right", handlelength=1.0)
    ax.set_title("Recurrent sites seen on one platform\nexceed chance (all carriers on one platform)")
    fs.panel_letter(ax, "d")
    return fs.save(fig, str(out / "frequency_sfs"))


# ─── figure 2: superpopulations ──────────────────────────────────────────────
def scatter_pca(ax, pcs, var, col, palette, labels, scope):
    p = pcs[pcs["scope"] == scope]
    v = var[var["scope"] == scope].set_index("pc")["var_explained"]
    for k in palette:
        q = p[p[col] == k]
        ax.scatter(q["PC1"], q["PC2"], s=3, color=palette[k], alpha=0.7, lw=0, label=labels.get(k, k), rasterized=True)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(f"PC1 ({100 * v[1]:.1f}%)")
    ax.set_ylabel(f"PC2 ({100 * v[2]:.1f}%)")
    ax.margins(0.05)


def fig_superpop(F, out):
    D = F / "differentiation"
    pcs, var, eta = read(D, "pca_individuals.tsv"), read(D, "pca_variance.tsv"), read(D, "pca_eta2.tsv")
    share, tests, top = read(D, "sharing_downsampled.tsv"), read(D, "test_summary.tsv"), read(D, "top_differentiated.tsv")
    fig = plt.figure(figsize=(7.2, 8.4))
    gs = fig.add_gridspec(2, 12, height_ratios=[1, 1.5], hspace=0.62, wspace=1.0)
    e = eta.set_index(["scope", "pc"])
    sp_lab = {k: k for k in fs.SUPERPOP}
    leg = dict(loc="upper left", bbox_to_anchor=(0.0, -0.1), handletextpad=0.1, columnspacing=0.6, markerscale=2.5)
    ax = fig.add_subplot(gs[0, 0:4])
    scatter_pca(ax, pcs, var, "superpopulation", fs.SUPERPOP, sp_lab, "all_platforms")
    n_all = int((pcs["scope"] == "all_platforms").sum())
    ax.set_title(f"All platforms, by ancestry\n(n = {kfmt(n_all)} individuals)")
    ax.legend(ncol=3, **leg)
    fs.panel_letter(ax, "a", dx=-0.14, dy=1.12)
    ax = fig.add_subplot(gs[0, 4:8])
    scatter_pca(ax, pcs, var, "stratum", fs.PLATFORM, fs.PLATFORM_LABEL, "all_platforms")
    ax.set_title(f"Same PCA, by platform\n(PC2 platform η² = {e.loc[('all_platforms', 2), 'eta2_platform']:.2f})")
    ax.legend(ncol=2, **leg)
    fs.panel_letter(ax, "b", dx=-0.14, dy=1.12)
    ax = fig.add_subplot(gs[0, 8:12])
    scatter_pca(ax, pcs, var, "superpopulation", fs.SUPERPOP, sp_lab, "ONT_1kGP_1019")
    n1 = int((pcs["scope"] == "ONT_1kGP_1019").sum())
    ax.set_title(f"ONT 1kGP-1019 only (n = {n1})\n(PC1 ancestry η² = {e.loc[('ONT_1kGP_1019', 1), 'eta2_superpop']:.2f})")
    fs.panel_letter(ax, "c", dx=-0.14, dy=1.12)

    ax = fig.add_subplot(gs[1, 0:3])
    order = ["rare", "low", "common"]
    sh = share[share["group"] == "all"].set_index(["freq_bin", "sharing"])
    x = np.arange(len(order))
    bottom = np.zeros(len(order))
    cols = {"private": "#7F4F9E", "shared": "#BDBDBD", "cosmopolitan": "#4D4D4D"}
    for sname in ("private", "shared", "cosmopolitan"):
        v = np.array([sh.loc[(b_, sname), "frac_mean"] for b_ in order])
        ax.bar(x, v, bottom=bottom, color=cols[sname], width=0.7, label=sname)
        bottom += v
    for xx, b_ in zip(x, order):
        n = sum(sh.loc[(b_, sname), "n_mean"] for sname in ("private", "shared", "cosmopolitan"))
        ax.text(xx, 1.02, kfmt(round(n)), ha="center", fontsize=6)
    n_eq = int(share["n_per_superpop"].iloc[0])
    ax.set_xticks(x, [BIN_LABEL[b_].replace(" (", "\n(") for b_ in order])
    ax.set_ylim(0, 1.1)
    ax.yaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_ylabel(f"share of sites seen at n = {n_eq} per ancestry")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.17), ncol=1, handlelength=1)
    ax.set_title("Common sites are\ncosmopolitan")
    fs.panel_letter(ax, "d", dx=-0.45, dy=1.06)

    ax = fig.add_subplot(gs[1, 7:12])
    sps = list(fs.SUPERPOP)
    t = top.head(20)
    mat = t[[f"freq_{p}" for p in sps]].to_numpy()
    im = ax.imshow(mat, aspect="auto", cmap="cividis", vmin=0, vmax=max(0.5, float(np.nanmax(mat))))
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            ax.text(j, i, f"{100 * v:.0f}", ha="center", va="center", fontsize=6,
                    color="black" if v > 0.55 * im.get_clim()[1] else "white")
    lab = []
    for r in t.itertuples():
        g = str(r.core_genes) if isinstance(r.core_genes, str) and r.core_genes else ""
        g = g.split(",")[0] + ("+" if "," in g else "") if g else f"{r.chrom}:{r.start / 1e6:.1f}M"
        lab.append(f"{g} ({fs.CLASS_LABEL.get(r.cmplx_class, r.cmplx_class)})")
    ax.set_yticks(range(len(t)), lab, fontsize=6)
    ax.set_xticks(range(len(sps)), sps)
    cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.04, ticks=[0, 0.2, 0.4, 0.6, 0.8])
    cb.set_label("carrier frequency (cell value, %)")
    cb.ax.yaxis.set_major_formatter(FuncFormatter(pct))
    ts = tests.set_index("freq_bin").loc["all_tested"]
    ax.set_title(f"{int(ts['n_superpop_adj'])} of {kfmt(ts['n_tested'])} sites ≥1% differ by ancestry\n"
                 f"after platform adjustment; top {len(t)} by G_ST")
    fs.panel_letter(ax, "e", dx=-0.85, dy=1.06)
    return fs.save(fig, str(out / "frequency_superpop"))


# ─── figure 3: novelty ───────────────────────────────────────────────────────
def fig_novelty(F, out):
    nv = read(F / "novelty", "novelty_summary.tsv")
    nv = nv[nv["carried_by_catalogue_individual"].astype(str) == "any"]
    cats = ["HGSVC3", "HPRC_r2", "CoLoRSdb", "gnomAD_SV", "any"]
    fig = plt.figure(figsize=(7.2, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1], hspace=0.65, wspace=0.35)
    w = 0.16
    for k, grp in enumerate(("headline", "supplement")):
        ax = fig.add_subplot(gs[0, k])
        g = nv[(nv["level"] == "group") & (nv["name"] == grp)]
        x = np.arange(len(BINS))
        for i, cat in enumerate(cats):
            v = g[g["catalogue"] == cat].set_index("freq_bin").reindex(BINS)
            xx = x + (i - 2) * w
            ax.bar(xx, v["frac_known"], width=w, color=CAT_COLOR[cat], label=CAT_LABEL[cat])
            ax.bar(xx, v["frac_partial"], bottom=v["frac_known"], width=w, color=CAT_COLOR[cat], alpha=0.35)
        ns = g[g["catalogue"] == "any"].set_index("freq_bin").reindex(BINS)["n_sites"]
        ax.set_xticks(x, [f"{BIN_LABEL[b]}\nn = {kfmt(n)}" for b, n in zip(BINS, ns)])
        ax.set_ylim(0, 1.0)
        ax.yaxis.set_major_formatter(FuncFormatter(pct))
        ax.set_ylabel("share of sites")
        ax.set_title(f"{grp.capitalize()} classes: solid = ≥75% of junctions\nin catalogue, light = some junctions")
        fs.panel_letter(ax, "ab"[k])
        if k == 1:
            ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1)
    ax = fig.add_subplot(gs[1, :])
    cl = nv[(nv["level"] == "class") & (nv["catalogue"] == "any") & (nv["freq_bin"] == "all") & (nv["n_sites"] >= 20)]
    cl = cl.sort_values("frac_novel")
    x = np.arange(len(cl))
    cols = {"known": "#4D4D4D", "partial": "#BDBDBD", "novel": "#D55E00"}
    bottom = np.zeros(len(cl))
    for s in ("known", "partial", "novel"):
        v = cl[f"frac_{s}"].to_numpy()
        ax.bar(x, v, bottom=bottom, color=cols[s], width=0.7,
               label={"known": "≥75% of junctions in a catalogue", "partial": "some junctions",
                      "novel": "no junction in any catalogue"}[s])
        bottom += v
    for xx, n in zip(x, cl["n_sites"]):
        ax.text(xx, 1.02, kfmt(n), ha="center", fontsize=6)
    ax.set_xticks(x, [fs.CLASS_LABEL.get(c, c) for c in cl["name"]], rotation=90)
    ax.set_ylim(0, 1.12)
    ax.yaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_ylabel("share of sites")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1)
    ax.set_title("Most sites share junctions with a catalogue, except copy-number-defined classes "
                 "(any catalogue; n sites above bars)")
    fs.panel_letter(ax, "c", dx=-0.08)
    return fs.save(fig, str(out / "frequency_novelty"))


# ─── figure 4: constraint ────────────────────────────────────────────────────
def oe_panel(ax, oe, scheme, group, title, subset="all"):
    g = oe[(oe["scheme"] == scheme) & (oe["group"] == group) & (oe["subset"] == subset)]
    x = np.arange(len(FEAT))
    for i, b in enumerate(BINS):
        v = g[g["freq_bin"] == b].set_index("feature").reindex(FEAT)
        xx = x + (i - 1.5) * 0.17
        ax.errorbar(xx, v["obs_exp"], yerr=[v["obs_exp"] - v["obs_exp_lo"], v["obs_exp_hi"] - v["obs_exp"]],
                    fmt="o", ms=3.5, color=BIN_COLOR[b] if b != "common" else "#4292C6", mec="black", mew=0.3,
                    elinewidth=0.8, capsize=0, label=f"{BIN_LABEL[b]} (n = {kfmt(v['n_sites'].iloc[0])})")
    ax.axhline(1, color="black", lw=0.6, ls="--")
    ax.set_yscale("log")
    ax.set_yticks([0.2, 0.5, 1, 2], ["0.2", "0.5", "1", "2"])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_ylim(0.12, 2.6)
    ax.set_xticks(x, [FEAT_LABEL[f] for f in FEAT])
    ax.set_ylabel("observed / expected overlap")
    ax.set_title(title)


def fig_constraint(F, out):
    C = F / "constraint"
    oe, glm = read(C, "constraint_obs_exp.tsv"), read(C, "constraint_trend_glm.tsv")
    fig = plt.figure(figsize=(7.2, 6.6))
    gs = fig.add_gridspec(2, 2, hspace=0.75, wspace=0.38)
    ax = fig.add_subplot(gs[0, :])
    oe_panel(ax, oe, "callable", "all", "Exon overlap is 2-4-fold below the callability-matched null at every "
                                        "frequency (all classes)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1)
    ax.text(1.01, 0.02, "below 1 = depleted", transform=ax.transAxes, fontsize=6, va="bottom")
    fs.panel_letter(ax, "a", dx=-0.08)
    ax = fig.add_subplot(gs[1, 0])
    oe_panel(ax, oe, "callable", "headline", "Headline classes: depletion weakens\nat higher frequency")
    fs.panel_letter(ax, "b", dx=-0.2)
    ax = fig.add_subplot(gs[1, 1])
    x = np.arange(len(FEAT))
    series = [("all", "all", "all classes", "#08306B", "o"),
              ("all", "assembly_supported", "all classes, assembly-supported", "#08306B", "D"),
              ("headline", "all", "headline classes", "#E69F00", "o"),
              ("supplement", "all", "supplement classes", fs.GREY, "o")]
    for k, (grp, sub, lab, col, m) in enumerate(series):
        g = glm[(glm["scheme"] == "callable") & (glm["group"] == grp) & (glm["subset"] == sub)]
        g = g.set_index("feature").reindex(FEAT)
        xx = x + (k - 1.5) * 0.17
        ax.errorbar(xx, g["beta_per_log10_freq"], yerr=1.96 * g["se"], fmt=m, ms=3.5, color=col,
                    mfc="white" if sub != "all" else col, elinewidth=0.8, capsize=0,
                    label=f"{lab} (n = {kfmt(g['n_sites'].iloc[0])})")
    ax.axhline(0, color="black", lw=0.6, ls="--")
    ax.set_xticks(x, [FEAT_LABEL[f] for f in FEAT])
    ax.set_ylabel("log-odds per 10× more carriers")
    ax.text(0.01, 0.02, "below 0 = rarer sites more disruptive", transform=ax.transAxes, fontsize=6)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.32), ncol=2, handlelength=1)
    ax.set_title("Exon overlap falls with frequency,\nexcept in headline classes")
    fs.panel_letter(ax, "c", dx=-0.25)
    return fs.save(fig, str(out / "frequency_constraint"))


# ─── supplementary: site-rule sensitivity ────────────────────────────────────
def fig_sensitivity(F, out):
    sens = read(F, "site_sensitivity.tsv")
    frag = read(F / "spectrum", "singleton_fragments.tsv")
    per = read(F / "spectrum", "per_individual_bins.tsv")
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.6), gridspec_kw={"wspace": 1.05})
    for ax, col, ylab, title in ((axes[0], "n_sites_unrelated", "sites with unrelated carriers",
                                  "Site count falls\nwith tolerance"),
                                 (axes[1], "singleton_fraction", "singleton share", "Singleton share\nstays above 50%")):
        for f, mk in ((0.75, "o"), (0.5, "s")):
            g = sens[sens["min_fraction"] == f]
            ax.plot(g["tol_bp"], g[col], "-" + mk, ms=3.5, color="#08306B" if f == 0.75 else fs.GREY,
                    label=f"≥{int(f * 100)}%" + (" (used)" if f == 0.75 else ""))
        ax.set_xscale("log")
        ax.set_xticks([250, 500, 1000], ["250", "500", "1k"])
        ax.minorticks_off()
        ax.set_xlabel("junction tolerance (bp)")
        ax.set_ylabel(ylab)
        ax.set_title(title)
        ax.margins(0.12)
        lo, hi = ax.get_ylim()
        ax.set_yticks([t for t in ax.get_yticks() if lo <= t <= hi])
    axes[0].yaxis.set_major_formatter(FuncFormatter(kfmt))
    axes[1].yaxis.set_major_formatter(FuncFormatter(pct))
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper left", bbox_to_anchor=(0.06, -0.02), ncol=2, handlelength=1.2,
               title="site rule: junctions matched", title_fontsize=6)
    fs.panel_letter(axes[0], "a", dx=-0.55, dy=1.12)
    fs.panel_letter(axes[1], "b", dx=-0.55, dy=1.12)
    ax = axes[2]
    fr = frag[frag["group"].isin(["headline", "supplement"])]
    x = np.arange(len(fr))
    ax.bar(x - 0.18, fr["frac_any_junction_shared"], 0.34, color="#6BAED6", label="≥1")
    ax.bar(x + 0.18, fr["frac_ge50pct_shared"], 0.34, color="#08306B", label="≥50%")
    ax.set_xticks(x, [f"{g[:4]}.\n{kfmt(n)}" for g, n in zip(fr["group"], fr["n_singleton_sites"])])
    ax.set_xlabel("class group, n singleton sites")
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.yaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_ylabel("singletons sharing junctions\nwith a recurrent site")
    ax.legend(loc="upper right", handlelength=1, title="junctions", title_fontsize=6)
    ax.set_title("Many singletons\nshare junctions")
    fs.panel_letter(ax, "c", dx=-0.62, dy=1.12)
    ax = axes[3]
    order = list(fs.PLATFORM)
    data = [per.loc[per["stratum"] == st, "singleton"].to_numpy() for st in order]
    bp = ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=False, medianprops={"color": "black", "lw": 0.8})
    for patch, st in zip(bp["boxes"], order):
        patch.set_facecolor(fs.PLATFORM[st])
        patch.set_alpha(0.8)
    short = {"ONT_1kGP_1019": "1kGP", "ONT_LRSC_R10": "R10", "ONT_LRSC_R9": "R9", "PacBio_HiFi": "HiFi"}
    ax.set_xticks(range(1, 5), [short[st] for st in order], rotation=90)
    ax.set_ylabel("singleton sites per individual")
    ax.set_title("Deeper libraries carry\nmore singletons")
    ns = ", ".join(str(len(d)) for d in data)
    ax.text(0.0, -0.3, f"n = {ns}", transform=ax.transAxes, fontsize=6)
    fs.panel_letter(ax, "d", dx=-0.55, dy=1.12)
    return fs.save(fig, str(out / "frequency_site_sensitivity"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--frequency-dir", default=None, help="override part_a/frequency (e.g. a local copy)")
    ap.add_argument("--only", nargs="*", default=None, help="subset of: sfs superpop novelty constraint sensitivity")
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    F = Path(a.frequency_dir) if a.frequency_dir else Path(cfg["paths"]["out_dir"]) / "frequency"
    out = F / "figures"
    out.mkdir(parents=True, exist_ok=True)
    fs.apply_style()
    figs = {"sfs": fig_sfs, "superpop": fig_superpop, "novelty": fig_novelty, "constraint": fig_constraint,
            "sensitivity": fig_sensitivity}
    for name, fn in figs.items():
        if a.only and name not in a.only:
            continue
        bad = fn(F, out)
        print(f"{name}: overlaps {bad}", flush=True)
        plt.close("all")


if __name__ == "__main__":
    main()
