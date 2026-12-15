#!/usr/bin/env python3
"""Compare two full-genome positive-control runs event by event and genome-wide:
the published BOC_3559-hosted control on panel-v1.3 (bundle 718df79, manuscript draft 0.5)
and the HG00318-hosted control on panel-v1.4 (bundle 39988f3, HG00318 excluded from matching).

Usage:
  compare_pos_control_hosts.py --old DIR --old-label L --new DIR --new-label L \
      --replace-bed BED [--replace-bed BED ...] --runtime-old S --runtime-new S \
      [--host-old 'k=v;...'] [--host-new 'k=v;...'] --out PREFIX

Each DIR holds the scorer outputs of one run: score.events.tsv (score_pos_control.py) and
cxsv_scores.tsv (patient scorer; reported tier = `Tier`, Tier 1 = 'Tier1_high_priority').
--replace-bed: the planted-event replace windows (event span +/- 50 kb) of the release and
of every add-on. A Tier 1 locus that overlaps no replace window is off-target.

Writes PREFIX.per_event.tsv/.md, PREFIX.genome_wide.tsv/.md, PREFIX.offtarget_tier1.tsv and
PREFIX.png/.pdf (a: best-locus points per event, both hosts; b: per-event checks).
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

T1 = "Tier1_high_priority"
SHORT = {T1: "Tier 1", "Tier2": "Tier 2", "Tier3": "Tier 3", "Benign_likely": "Benign"}
ORDER = ["E01", "E02", "E03", "E04", "E05", "E06", "E07", "E08", "E09", "E10", "E11", "E12", "E13",
         "L01", "L02", "L03", "L04"]


def read_beds(paths):
    rows = []
    for p in paths:
        for line in open(p):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and not line.startswith(("#", "track")):
                rows.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else p.split("/")[-1].split(".")[0]))
    return rows


def events_hit(bed, chrom, s, e):
    return sorted({r[3] for r in bed if r[0] == chrom and r[1] < e and r[2] > s})


def tier_short(t):
    return SHORT.get(t, "not scored") if isinstance(t, str) and t not in (".", "") else "not scored"


def checks(r):
    """Per-event pass/fail of four checks, from score_pos_control.py columns."""
    exp_cx = str(r["expect_cxsv"]) == "True"
    det = (int(r["cxsv_loci"]) > 0) if exp_cx else (str(r["cxsv_loci"]) in ("0", "."))
    cls = None if str(r["ideal_class"]) in (".", "", "nan") else {"yes": True, "no": False}.get(str(r["class_match"]), None)
    st = str(r["panel_status"]); es = str(r["expect_status"])
    if es == "not_cxsv":
        priv = None
    else:
        priv = all(x == es for x in st.split(";")) if st != "." else False
    et = str(r["expect_score"]); t = str(r["tier"]).split(";")[0]
    if et == "top":
        tier_ok = t == T1
    elif et == "below_top":
        tier_ok = t != T1
    else:
        tier_ok = t in (".", "")
    return {"called as expected": det, "class as expected": cls, "panel status as expected": priv,
            "tier as expected": tier_ok}


def best_locus(sc, bed, event):
    """Highest-scoring locus overlapping the replace windows of one event (or None)."""
    wins = [r for r in bed if r[3] == event]
    m = sc[[any(w[0] == c and w[1] < e and w[2] > s0 for w in wins)
            for c, s0, e in zip(sc.Chr, sc.Start.astype(int), sc.End.astype(int))]]
    return None if m.empty else m.sort_values("Total_Score", ascending=False).iloc[0]


def point_changes(ro, rn):
    """Feature points that differ between two loci (old -> new), largest first."""
    if ro is None or rn is None:
        return "."
    out = []
    for c in ro.index:
        if c.endswith("_points") and c in rn.index:
            try:
                a, b = float(ro[c]), float(rn[c])
            except (TypeError, ValueError):
                continue
            if abs(a - b) > 1e-9:
                out.append((abs(a - b), f"{c[:-7]} {a:+.2f}->{b:+.2f}"))
    return "; ".join(x for _, x in sorted(out, reverse=True)) or "none"


def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out) + "\n"


def summarise(d, label, bed, runtime, host):
    ev = pd.read_csv(f"{d}/score.events.tsv", sep="\t", dtype=str).set_index("event")
    sc = pd.read_csv(f"{d}/cxsv_scores.tsv", sep="\t", dtype={"Chr": str})
    summarise.scores[label] = sc
    t1 = sc[sc.Tier == T1]
    off = []
    for _, r in t1.iterrows():
        hit = events_hit(bed, r.Chr, int(r.Start), int(r.End))
        if not hit:
            off.append({"run": label, "Locus_ID": r.Locus_ID, "class": r.Cmplx_Class, "status": r.Panel_Status,
                        "score": r.Total_Score, "genes": str(r.Genes_Affected)[:80]})
    gw = {"run": label}
    gw.update({k: v for k, v in host.items()})
    gw["loci"] = len(sc)
    for t in (T1, "Tier2", "Tier3", "Benign_likely"):
        gw[SHORT[t]] = int((sc.Tier == t).sum())
    gw["Tier 1 loci in planted events"] = len(t1) - len(off)
    gw["off-target Tier 1"] = len(off)
    top = ev[ev.expect_score == "top"]
    gw["designed-top events at Tier 1"] = f"{int((top.tier.str.split(';').str[0] == T1).sum())}/{len(top)}"
    cx = ev[ev.expect_cxsv == "True"]
    gw["complex events called"] = f"{int((cx.cxsv_loci.astype(int) > 0).sum())}/{len(cx)}"
    gw["verdict PASS"] = f"{int((ev.verdict == 'PASS').sum())}/{len(ev)}"
    gw["junctions exact/partial/missed"] = (f"{ev.exact.astype(int).sum()}/{ev.partial.astype(int).sum()}/"
                                            f"{ev.missed.astype(int).sum()} of {ev.junctions.astype(int).sum()}")
    ic = ev[ev.ideal_class.notna() & (ev.ideal_class != ".") & (ev.expect_cxsv == "True")]
    gw["class concordance (E events)"] = f"{int((ic.class_match == 'yes').sum())}/{len(ic)}"
    gw["patient run time (s)"] = runtime
    return ev, gw, off


summarise.scores = {}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True); ap.add_argument("--old-label", required=True)
    ap.add_argument("--new", required=True); ap.add_argument("--new-label", required=True)
    ap.add_argument("--replace-bed", action="append", required=True)
    ap.add_argument("--runtime-old", required=True); ap.add_argument("--runtime-new", required=True)
    ap.add_argument("--host-old", default=""); ap.add_argument("--host-new", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="Best-locus points per planted event on both hosts")
    a = ap.parse_args()
    bed = read_beds(a.replace_bed)
    parse = lambda s: dict(kv.split("=", 1) for kv in s.split(";") if kv)
    eo, go, oo = summarise(a.old, a.old_label, bed, a.runtime_old, parse(a.host_old))
    en, gn, on = summarise(a.new, a.new_label, bed, a.runtime_new, parse(a.host_new))
    evs = [e for e in ORDER if e in eo.index or e in en.index]

    rows = []
    for e in evs:
        o, n = eo.loc[e], en.loc[e]
        fmt_j = lambda r: f"{r.exact}/{r.partial}/{r.missed}"
        fmt_s = lambda r: f"{r.panel_status} ({r.carriers})" if r.panel_status != "." else "."
        rows.append({
            "event": e, "gene": n.gene,
            "expected class": ("not a CxSV" if n.expect_status == "not_cxsv" else
                               n.ideal_class if str(n.ideal_class) not in (".", "nan") else "(none set)"),
            "expected status": n.expect_status,
            f"junctions e/p/m {a.old_label}": fmt_j(o), f"junctions e/p/m {a.new_label}": fmt_j(n),
            f"loci {a.old_label}": o.cxsv_loci, f"loci {a.new_label}": n.cxsv_loci,
            f"class {a.old_label}": o.classes, f"class {a.new_label}": n.classes,
            f"status {a.old_label}": fmt_s(o), f"status {a.new_label}": fmt_s(n),
            f"points {a.old_label}": o.score, f"points {a.new_label}": n.score,
            f"tier {a.old_label}": tier_short(str(o.tier).split(";")[0]),
            f"tier {a.new_label}": tier_short(str(n.tier).split(";")[0]),
            f"verdict {a.old_label}": o.verdict, f"verdict {a.new_label}": n.verdict,
            "best-locus point changes (old -> new)": point_changes(
                best_locus(summarise.scores[a.old_label], bed, e), best_locus(summarise.scores[a.new_label], bed, e))})
    pe = pd.DataFrame(rows)
    pe.to_csv(a.out + ".per_event.tsv", sep="\t", index=False)
    open(a.out + ".per_event.md", "w").write(md_table(pe))
    gw = pd.DataFrame([go, gn]).set_index("run").T.reset_index().rename(columns={"index": "measure"})
    gw.to_csv(a.out + ".genome_wide.tsv", sep="\t", index=False)
    open(a.out + ".genome_wide.md", "w").write(md_table(gw))
    pd.DataFrame(oo + on, columns=["run", "Locus_ID", "class", "status", "score", "genes"]).to_csv(
        a.out + ".offtarget_tier1.tsv", sep="\t", index=False)

    # ---------------- figure ----------------
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "font.family": "DejaVu Sans"})
    c_old, c_new = "#9a9a9a", "#1f5fa8"
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.08)
    ax = fig.add_subplot(gs[0]); bx = fig.add_subplot(gs[1], sharey=ax)
    y = np.arange(len(evs))[::-1]
    def glab(g):
        if g in ("intergenic", "", "nan"):
            return g
        return "/".join("$\\it{" + x + "}$" for x in g.split("/"))
    ylab = [f"{e}  {glab(str(en.loc[e].gene))}" for e in evs]

    def pts(df, e):
        s = str(df.loc[e].score).split(";")[0]
        return float(s) if s not in (".", "", "nan") else np.nan

    xo = np.array([pts(eo, e) for e in evs]); xn = np.array([pts(en, e) for e in evs])
    lo = np.nanmin(np.r_[xo, xn]) - 0.3; hi = np.nanmax(np.r_[xo, xn]) + 0.3
    for thr, lab in ((0.5, "Tier 2"), (0.99, "Tier 1")):
        ax.axvline(thr, color="0.6", lw=0.7, ls="--", zorder=0)
        ax.text(thr + 0.03, y.max() + 0.75, lab, fontsize=7, color="0.35", va="bottom")
    for yi, a1, b1 in zip(y, xo, xn):
        if np.isfinite(a1) and np.isfinite(b1):
            ax.plot([a1, b1], [yi, yi], color="0.8", lw=1.2, zorder=1)
    ax.scatter(xo, y, s=30, facecolor="white", edgecolor=c_old, lw=1.3, zorder=2)
    ax.scatter(xn, y, s=26, color=c_new, zorder=3)
    for yi, a1, b1 in zip(y, xo, xn):
        if not (np.isfinite(a1) or np.isfinite(b1)):
            ax.text(1.05, yi, "not scored (by design)", va="center", fontsize=7, color="0.35")
    ax.set_yticks(y); ax.set_yticklabels(ylab)
    ax.set_xlim(lo, hi); ax.set_ylim(-0.7, y.max() + 1.5)
    ax.set_xlabel("points of the best-scoring locus")
    ax.set_title(a.title, loc="left")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="white", mec=c_old, mew=1.3, label=a.old_label),
                       Line2D([], [], marker="o", ls="", color=c_new, label=a.new_label)],
              loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False)

    names = ["called as expected", "class as expected", "panel status as expected", "tier as expected"]
    short = ["called", "class", "status", "tier"]
    for i, (df, lab) in enumerate(((eo, a.old_label), (en, a.new_label))):
        for j, nm in enumerate(names):
            x = j * 2 + i * 0.75
            for yi, e in zip(y, evs):
                v = checks(df.loc[e])[nm]
                if v is None:
                    bx.text(x, yi, "–", ha="center", va="center", fontsize=7, color="0.5")
                else:
                    bx.scatter([x], [yi], marker="s", s=34, color=(c_new if i else c_old) if v else "white",
                               edgecolor=(c_new if i else c_old), lw=1.0)
                    if not v:
                        bx.text(x, yi, "×", ha="center", va="center", fontsize=7, color="#b2182b")
    bx.set_xticks([j * 2 + 0.375 for j in range(4)]); bx.set_xticklabels(short)
    bx.tick_params(axis="y", labelleft=False)
    bx.set_xlim(-0.6, 7.4)
    bx.set_title("Per-event checks (left square: old host)", loc="left")
    bx.legend(handles=[Patch(facecolor=c_old, label=f"pass, {a.old_label}"),
                       Patch(facecolor=c_new, label=f"pass, {a.new_label}"),
                       Patch(facecolor="white", edgecolor="0.3", label="fail (×)")],
              loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=1, frameon=False)
    for axx, letter in ((ax, "a"), (bx, "b")):
        axx.text(-0.02 if axx is bx else -0.2, 1.04, letter, transform=axx.transAxes, fontsize=10,
                 fontweight="bold", va="bottom", ha="right")
    fig.savefig(a.out + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(a.out + ".pdf", bbox_inches="tight")
    print(pe.to_string(index=False)); print(); print(gw.to_string(index=False))
    print("\noff-target Tier 1:", len(oo), "old;", len(on), "new")


if __name__ == "__main__":
    main()
