"""Shared figure style for analysis/population (publication figures).

Mirrors the lab's figure rules: role-mapped 3-size font ladder (8/7/6 pt),
open frame, outward ticks, frameless legends, 300 dpi, embedded Type-42
fonts, left-aligned sentence titles, bold panel letters. Palettes are fixed
here so every figure threads the same colour to the same entity.
"""
from __future__ import annotations

import matplotlib as mpl

SIZES = (8, 7, 6)

# Okabe-Ito based, CVD-safe
PLATFORM = {"ONT_1kGP_1019": "#0072B2", "ONT_LRSC_R10": "#009E73", "ONT_LRSC_R9": "#56B4E9", "PacBio_HiFi": "#E69F00"}
PLATFORM_LABEL = {"ONT_1kGP_1019": "ONT 1kGP-1019", "ONT_LRSC_R10": "ONT LRSC R10", "ONT_LRSC_R9": "ONT LRSC R9",
                  "PacBio_HiFi": "PacBio HiFi"}
# 1kGP convention hues, adjusted for CVD separation
SUPERPOP = {"AFR": "#D55E00", "AMR": "#CC79A7", "EAS": "#009E73", "EUR": "#0072B2", "SAS": "#E69F00"}
CLASS = {
    "DEL+INV": "#0072B2", "DUP+INV": "#56B4E9", "DEL+DUP+INV": "#003F63", "Complex_inversion": "#009E73",
    "DUP-TRP_INV-DUP": "#E69F00", "CN_linked_gain": "#F0C26B", "CN_linked_loss": "#B8860B",
    "CN_linked_gain_loss": "#8C6D1F", "CN_nested_gain": "#FADFA3", "Chromothripsis_like": "#D55E00",
    "CN_plus_orientation_change": "#CC79A7", "BND_cluster": "#7F4F9E",
    "Nested_SV": "#9E9E9E", "Multi_breakpoint_cluster": "#BDBDBD", "Complex_other": "#D9D9D9",
    "Overlapping_types": "#7A7A7A", "INS+DEL": "#5E5E5E",
}
CLASS_LABEL = {
    "DEL+INV": "deletion-inversion", "DUP+INV": "duplication-inversion", "DEL+DUP+INV": "deletion-duplication-inversion",
    "Complex_inversion": "complex inversion", "DUP-TRP_INV-DUP": "DUP-TRP/INV-DUP", "CN_linked_gain": "CN-linked gain",
    "CN_linked_loss": "CN-linked loss", "CN_linked_gain_loss": "CN-linked gain+loss", "CN_nested_gain": "CN nested gain",
    "Chromothripsis_like": "chromothripsis-like", "CN_plus_orientation_change": "CN change + orientation",
    "BND_cluster": "breakend cluster", "Nested_SV": "nested SV", "Multi_breakpoint_cluster": "multi-breakpoint cluster",
    "Complex_other": "other complex", "Overlapping_types": "overlapping types", "INS+DEL": "insertion-deletion",
}
GREY = "#8C8C8C"
ALARM = "#B2182B"   # reserved for flags / low-confidence marks only


def apply_style(sizes=SIZES, frame="open"):
    base, secondary, tick = sizes
    boxed = frame == "boxed"
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.size": base, "axes.labelsize": base, "axes.titlesize": base,
        "legend.fontsize": secondary, "xtick.labelsize": tick, "ytick.labelsize": tick,
        "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed, "axes.grid": False, "legend.frameon": False,
        "figure.dpi": 200, "savefig.dpi": 300, "savefig.bbox": "tight", "axes.titleweight": "normal",
        "axes.titlelocation": "left", "lines.linewidth": 1.2, "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter.lower(), transform=ax.transAxes, fontweight="bold",
            fontsize=mpl.rcParams.get("font.size", 8) + 1, va="bottom", ha="left")


def text_overlaps(fig):
    """Rule 9.1 geometric check: overlapping visible text boxes, and text over
    spines other than its own tick labels. Returns a list of offending pairs."""
    r = fig.canvas.get_renderer()
    texts = [(t, t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text)
             if t.get_text().strip() and t.get_visible()]
    spines = [(s, s.get_window_extent(r)) for ax in fig.axes for s in ax.spines.values() if s.get_visible()]
    ticks = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both")) for ax in fig.axes}
    bad = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(texts) for b, bb in texts[i + 1:] if ba.overlaps(bb)]
    bad += [(t.get_text(), "spine") for t, bt in texts for s, bs in spines
            if bt.overlaps(bs) and t not in ticks[s.axes]]
    return bad


def save(fig, path_stem, formats=("png", "pdf")):
    """Save and return the overlap report (empty list = clean)."""
    fig.canvas.draw()
    bad = text_overlaps(fig)
    for f in formats:
        fig.savefig(f"{path_stem}.{f}")
    return bad
