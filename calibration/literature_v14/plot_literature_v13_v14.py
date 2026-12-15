#!/usr/bin/env python3
"""Figure: literature test A on panel-v1.3 vs panel-v1.4 (standalone matplotlib; no lab style helpers needed).

  a  events called / at Tier 1 per test and group, v1.3 vs v1.4 (counts_v13_v14.tsv)
  b  best CN-track score per event (released copy-number rule), v1.3 vs v1.4, colored by the cause of the change
     (literature_v13_v14_changes.tsv); not-called events are drawn at -0.4
Usage: plot_literature_v13_v14.py COUNTS_TSV CHANGES_TSV OUT_PREFIX   (writes OUT_PREFIX.png and .pdf)
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

counts, changes, out = sys.argv[1:4]
plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "font.family": "DejaVu Sans"})
c = pd.read_csv(counts, sep="\t")
ch = pd.read_csv(changes, sep="\t", dtype=str, keep_default_na=False)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.45))
rows = [("junction-level (main)", "all", "junction track, all 63"),
        ("CN-level (v13)", "all", "both tracks, all 63"),
        ("CN-level (v13)", "dup_trp", "both tracks, DUP-TRP/INV-DUP 26"),
        ("CN-level (v13)", "other", "both tracks, other 37"),
        ("CN-level (v12rule)", "dup_trp", "v1.2 chrX/Y public rule, DUP-TRP 26")]
y = range(len(rows))
for i, (t, g, lab) in enumerate(rows):
    r = c[(c.test == t) & (c.group == g)].iloc[0]
    for dy, run, col in ((-0.18, "v1.3", "#9aa9b8"), (0.18, "v1.4", "#2f5d8a")):
        ax1.barh(i + dy, r[f"called_{run}"], height=0.34, color=col, alpha=0.35, lw=0)
        ax1.barh(i + dy, r[f"tier1_{run}"], height=0.34, color=col, lw=0)
        ax1.text(r[f"called_{run}"] + 0.6, i + dy, f"{r[f'tier1_{run}']}/{r[f'called_{run}']}", va="center", fontsize=6)
ax1.set_yticks(list(y)); ax1.set_yticklabels([r[2] for r in rows]); ax1.invert_yaxis()
ax1.set_xlabel("events (label: Tier 1 / called)"); ax1.set_xlim(0, 48)
ax1.set_title("Counts move by at most 3 events", loc="left")
from matplotlib.patches import Patch
ax1.legend(handles=[Patch(color="#9aa9b8", label="panel-v1.3 (1,619 libraries)"), Patch(color="#2f5d8a", label="panel-v1.4 (1,560 genomes)")],
           loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=2, frameon=False, fontsize=6)
ax1.text(-0.02, 1.04, "a", transform=ax1.transAxes, fontweight="bold", fontsize=10, ha="right")


def cat(r):
    if not r.changed == "True":
        return "unchanged"
    e = r.explanation
    if e.startswith("code"):
        return "gene-dosage run fix"
    if "segmentation" in e:
        return "segmentation (panel of normals)"
    return "panel carriers / callability"


COL = {"unchanged": "#c8c8c8", "panel carriers / callability": "#7fa7cf", "segmentation (panel of normals)": "#c46b1c",
       "gene-dosage run fix": "#5b8c3a"}
ch["cat"] = ch.apply(cat, axis=1)
f = lambda s: -0.4 if s in ("NA", "") else float(s)
for k in COL:
    d = ch[ch.cat == k]
    ax2.scatter(d["cn_score_v1.3"].map(f), d["cn_score_v1.4"].map(f), s=14 if k != "unchanged" else 8, color=COL[k],
                label=f"{k} ({len(d)})", zorder=3 if k != "unchanged" else 2, edgecolor="white", lw=0.3)
for t in (0.99,):
    ax2.axhline(t, ls="--", color="#888888", lw=0.6); ax2.axvline(t, ls="--", color="#888888", lw=0.6)
ax2.plot([-0.5, 3], [-0.5, 3], color="#888888", lw=0.5, zorder=1)
for _, r in ch[ch.tier_changed == "True"].iterrows():
    if r["cn_tier_v1.3"] != r["cn_tier_v1.4"]:
        x0, y0 = f(r["cn_score_v1.3"]), f(r["cn_score_v1.4"])
        ax2.annotate(r.event_id, (x0, y0), xytext=(7, 4 if y0 < 0 else -2), textcoords="offset points", fontsize=6, va="center")
ax2.set_xlim(-0.55, 2.9); ax2.set_ylim(-0.55, 2.9)
ax2.set_xlabel("best score, panel-v1.3 (-0.4 = not called)"); ax2.set_ylabel("best score, panel-v1.4")
ax2.set_title("Released rule: two tier changes, both segmentation", loc="left")
ax2.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=2, frameon=False, fontsize=6, handletextpad=0.2)
ax2.text(-0.02, 1.04, "b", transform=ax2.transAxes, fontweight="bold", fontsize=10, ha="right")
fig.savefig(out + ".png", dpi=300, bbox_inches="tight"); fig.savefig(out + ".pdf", bbox_inches="tight")
print("wrote", out)
