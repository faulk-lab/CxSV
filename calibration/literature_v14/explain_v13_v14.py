#!/usr/bin/env python3
"""Per-item v1.3 vs v1.4 table of literature test A with a written explanation for every change.

Reads attribution_per_event.tsv (attribute_v13_v14.py: arms A = v1.3 run, B = bundle 1d7222b code on the
panel-v1.3 release, C = v1.4 run) and joins the curated explanations below, which were written after
inspecting the per-event outputs (cn/cn_candidates.tsv, scoring/locus_segments.bed, scoring/cxsv_scores.tsv
of arms B and C). Every changed (event, track) row must have an explanation; the script stops otherwise.

Usage: explain_v13_v14.py ATTRIBUTION_TSV OUT_PREFIX
Writes OUT_PREFIX.tsv (all 63 events: junction track, CN track with the released rule v13, CN track with the
v1.2 chrX/chrY public rule; tier/score in v1.3 and v1.4) and OUT_PREFIX.md (changed rows with explanations).
"""
import sys

import pandas as pd

TRP = ("the ~46 kb triplicated segment chrX:152,538,000-152,584,000 (3 copies on the male X) lies near the "
       "nested-segment detection limit; ")
PRIV = ("privacy points scale with the fraction of panel individuals callable at the junctions, which changed "
        "with the 1,560-genome panel (-0.01)")
EXPLAIN = {
    "GRO24_BAB15705": ("panel (PoN segmentation): on the v1.4 R10 panel of normals the gain's left boundary is called at "
                       "chrX:151,290,000 (v1.3: 151,309,000), within linkage tolerance of published junction J2 "
                       "(151,289,277), so the 1.22 Mb inversion junction links to the CN locus; the locus then carries "
                       "both junctions and its 39 Xq28 genes (incl. MECP2, FLNA, L1CAM) are scored as gained "
                       "(region dosage +1.00, gene count +0.90). On v1.3 the locus held only J1 and listed no affected "
                       "genes (0.37, Tier 3)."),
    "NP18_P2109_150": ("panel (PoN segmentation): on v1.4 the inner copy-number step of the nested gain is not segmented, "
                       "so the event is a single gained segment with one long record, a simple CNV, which is not a CxSV "
                       "(v1.3: 3-segment CN_nested_gain, 0.81 Tier 2)."),
    "GRO24_BAB2727": ("panel (PoN segmentation): " + TRP + "on v1.4 it is resolved (2/1, 3/1, 2/1), so the class becomes "
                      "DUP-TRP_INV-DUP instead of CN_linked_gain, which changes the class-dependent points (the "
                      "CN-oscillation criterion no longer fires; 1.73 -> 1.52); still Tier 1. "
                      "Under the v1.2 chrX/chrY rule the v1.3 single segment had one sex-matched panel carrier and the "
                      "whole candidate was public (not called); on v1.4 only the first of three segments has a carrier, "
                      "so it is called (Tier 1)."),
    "GRO24_BAB3274": ("panel (PoN segmentation): as GRO24_BAB2727 (locus start 289 bp apart): triplicated segment "
                      "resolved on v1.4, class CN_linked_gain -> DUP-TRP_INV-DUP, still Tier 1; under the v1.2 rule no "
                      "longer all-public, so called (Tier 1)."),
    "GRO24_BAB15418": ("panel (PoN segmentation): " + TRP + "resolved on v1.4, class CN_linked_gain -> DUP-TRP_INV-DUP "
                       "(CN-oscillation criterion no longer fires; 1.90 -> 1.70); still Tier 1."),
    "GRO24_BAB14547": ("panel (PoN segmentation): " + TRP + "resolved on v1.3 but not on v1.4, class DUP-TRP_INV-DUP -> "
                       "CN_linked_gain (CN-oscillation criterion fires; 1.52 -> 1.72); still Tier 1."),
    "NP18_P2109_176": ("panel (PoN segmentation): the 40 Mb nested gain is segmented into 16 instead of 18 segments and "
                       "links 2 long records instead of 1, so the chromothripsis CN-oscillation criterion fires "
                       "(+0.30; privacy -0.01); still Tier 1."),
    "GRO24_BAB15428": ("code (gene-dosage run fix, merged 1d7222b): adjacent gained segments are merged into runs, so more "
                       "genes count as gained and the gene-count points rise (+0.45; 0.45 -> 0.90); still Tier 1. "
                       "Identical on both panels."),
    "GRO24_BAB15789": ("code (gene-dosage run fix): more genes count as gained over the merged run (gene count +0.45); "
                       "still Tier 1. Identical on both panels."),
    "GRO24_BAB2801": ("code (gene-dosage run fix): more genes count as gained over the merged run (gene count +0.45); "
                      "still Tier 1. Identical on both panels."),
    "EIS24_P4a": ("panel (CN carriers): one of the 8 locus segments gained a panel copy-number carrier on v1.4 "
                  "(public counts per segment), not enough to make the locus public; privacy -0.01; still Tier 2."),
    "GRO24_BAB15420": ("panel (CN carriers): the middle segment lost its single panel copy-number carrier on v1.4; "
                       "privacy -0.01; still Tier 1."),
    "GRO24_BAB2772": ("panel (CN carriers): the first segment lost its single panel copy-number carrier on v1.4; "
                      "privacy -0.01; still Tier 1."),
    "BAH19_BAB8959": "panel (callability): " + PRIV + "; still Tier 1.",
    "BAH19_BAB8964": "panel (callability): " + PRIV + "; still Tier 1.",
    "COL17_TL010": ("panel (callability): " + PRIV + "; three of its junctions also have fewer panel carriers "
                    "(J46 714 -> 705, J47 628 -> 618, J51 1,121 -> 1,105), all still public; still Tier 1."),
    "GRO24_BAB15740": "panel (callability): " + PRIV + "; still Tier 1.",
    "GRO24_BAB2805": "panel (callability): " + PRIV + "; still Tier 1.",
}


def main():
    att, out = sys.argv[1:3]
    a = pd.read_csv(att, sep="\t", dtype=str, keep_default_na=False)
    rows = []
    for e, g in a.groupby("event_id", sort=True):
        r = dict(event_id=e, dup_trp=g.dup_trp.iloc[0])
        for tr, lab in (("junction (main)", "junction"), ("CN (v13)", "cn"), ("CN (v12rule)", "cn_v12rule")):
            x = g[g.track == tr].iloc[0]
            r[f"{lab}_tier_v1.3"], r[f"{lab}_score_v1.3"] = x.tier_A, x.score_A
            r[f"{lab}_tier_v1.4"], r[f"{lab}_score_v1.4"] = x.tier_C, x.score_C
            if tr != "junction (main)":
                r[f"{lab}_class_v1.3"], r[f"{lab}_class_v1.4"] = x.class_A, x.class_C
        r["changed"] = bool((g.changed == "True").any())
        r["tier_changed"] = bool((g.tier_changed == "True").any())
        r["cause"] = "; ".join(sorted({s for s in list(g.code_step) + list(g.panel_step) if s}))
        if r["changed"] and e not in EXPLAIN:
            sys.exit(f"no explanation for changed event {e}")
        if not r["changed"] and e in EXPLAIN:
            sys.exit(f"explanation for unchanged event {e}")
        r["explanation"] = EXPLAIN.get(e, "")
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(out + ".tsv", sep="\t", index=False)
    ch = df[df.changed]
    L = [f"# Literature test A, v1.3 vs v1.4: {len(ch)} of {len(df)} events changed "
         f"({int(df.tier_changed.sum())} with a tier change in any track)\n"]
    for _, r in ch.iterrows():
        L.append(f"- **{r.event_id}** (DUP-TRP/INV-DUP: {r.dup_trp}). CN track {r['cn_tier_v1.3']} {r['cn_score_v1.3']} "
                 f"-> {r['cn_tier_v1.4']} {r['cn_score_v1.4']}; v1.2-rule {r['cn_v12rule_tier_v1.3']} -> "
                 f"{r['cn_v12rule_tier_v1.4']}; junction track {r['junction_tier_v1.3']} {r['junction_score_v1.3']} -> "
                 f"{r['junction_tier_v1.4']} {r['junction_score_v1.4']}. {r.explanation}")
    open(out + ".md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
