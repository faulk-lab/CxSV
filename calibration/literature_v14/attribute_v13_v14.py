#!/usr/bin/env python3
"""Attribute every v1.3 -> v1.4 change in literature test A to code or to panel membership (three arms).

  A  --arm-a  v1.3 run: code 1c9c80d + panel-v1.3 release   (calibration/panel_v13)
  B  --arm-b  counterfactual: bundle 1d7222b code + panel-v1.3 release
              (run_literature_decomposition.sh)
  C  --arm-c  v1.4 run: bundle 1d7222b code + panel-v1.4 release (run_literature_v14.sh)

A -> B isolates the code changes (gene-dosage run fix and two changes inert here); B -> C isolates panel
membership (1,619 libraries -> 1,560 genomes: PoN strata and sex references, public filter, callability).

Per event and track (junction track = mode main; CN track = variants v13 and v12rule) the best tier and score
of A, B and C are listed with the step that changed them and the reason:
  code step   'gene-dosage run fix' when gene labels (Genes_Affected) of the best locus differ, else 'code'
  panel step  'segmentation (PoN)' when the CN segments differ, 'public filter' when the candidate decisions or
              public counts differ, 'privacy (callable fraction)' when only the privacy points / callable
              fraction differ
Outputs (--out): attribution_per_event.tsv, attribution_counts.tsv, attribution.md
"""
import argparse
import os
import re

import pandas as pd

TIER1 = "Tier1_high_priority"


def rd(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def load(d):
    J, K = os.path.join(d, "testA_literature"), os.path.join(d, "testA_cn_release")
    return dict(ev=rd(f"{J}/literature_event_summary.tsv").set_index("event_id"),
                sc=rd(f"{J}/literature_scores.tsv"),
                cs=rd(f"{K}/literature_cn_release_summary.tsv").set_index(["event_id", "variant"]),
                cl=rd(f"{K}/literature_cn_release_scores.tsv"))


def called(t):
    return t not in ("not_called", "NA", "")


def best_cn_locus(R, e, var):
    """Highest-scoring locus of the event in the CN run (junction-derived or copy-number locus)."""
    d = R["cl"][(R["cl"].event_id == e) & (R["cl"].variant == var)]
    if not len(d):
        return {}
    return d.assign(s=d.Total_Score.astype(float)).sort_values("s").iloc[-1].to_dict()


def best_j_locus(R, e):
    d = R["sc"][(R["sc"].event_id == e) & (R["sc"]["mode"] == "main") & (R["sc"].Locus_ID != "NA")]
    if not len(d):
        return {}
    return d.assign(s=d.Total_Score.astype(float)).sort_values("s").iloc[-1].to_dict()


def event_cands(summary_row):
    """Candidates of the event itself (background cn_only candidates of the donor genome dropped)."""
    return ";".join(x for x in summary_row.candidates.split(";") if x and not x.startswith("cn_only"))


def panel_step(r, lb, lc, sb, sc_):
    """Reason for a B -> C change of the CN-run best locus."""
    if (r["tier_B"], r["score_B"], r["class_B"]) == (r["tier_C"], r["score_C"], r["class_C"]):
        return ""
    if not lb or not lc:
        # called in one arm only: the candidate set decides (segmentation or public filter)
        return "segmentation (PoN)" if sb.segments != sc_.segments else "public filter"
    if (lb.get("Locus_ID"), lb.get("Cmplx_Class")) != (lc.get("Locus_ID"), lc.get("Cmplx_Class")):
        return "segmentation (PoN): locus bounds/class"
    if lb.get("Panel_Status") != lc.get("Panel_Status"):
        return "public filter"
    if lb.get("Genes_Affected") != lc.get("Genes_Affected"):
        return "segmentation (PoN): segment copy numbers / gene labels"
    if event_cands(sb) != event_cands(sc_):
        strip = lambda x: re.sub(r"pub=[0-9,]*", "pub=", x)
        if strip(event_cands(sb)) == strip(event_cands(sc_)):
            return "panel CN carriers (segment public counts; privacy points)"
        return "segmentation (PoN): segments or records within the locus"
    return "privacy (callable fraction)"


def md(df):
    cols = [str(c) for c in df.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm-a", required=True)
    ap.add_argument("--arm-b", required=True)
    ap.add_argument("--arm-c", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    A, B, C = load(a.arm_a), load(a.arm_b), load(a.arm_c)
    rows = []
    for e in sorted(A["ev"].index):
        dup = A["cs"].loc[(e, "v13")].dup_trp
        # junction track
        r = dict(event_id=e, dup_trp=dup, track="junction (main)")
        for k, R in (("A", A), ("B", B), ("C", C)):
            r[f"tier_{k}"] = R["ev"].loc[e, "main_best_tier"]
            r[f"score_{k}"] = R["ev"].loc[e, "main_best_score"]
        la, lb, lc = best_j_locus(A, e), best_j_locus(B, e), best_j_locus(C, e)
        r["code_step"] = ("" if (r["tier_A"], r["score_A"]) == (r["tier_B"], r["score_B"]) else
                          ("gene-dosage run fix" if la.get("Genes_Affected") != lb.get("Genes_Affected") else "code"))
        if (r["tier_B"], r["score_B"]) == (r["tier_C"], r["score_C"]):
            r["panel_step"] = ""
        elif lb.get("Panel_Status") != lc.get("Panel_Status") or lb.get("Panel_Carriers") != lc.get("Panel_Carriers"):
            r["panel_step"] = "public filter (junction carriers)"
        else:
            r["panel_step"] = "privacy (callable fraction)"
        rows.append(r)
        for var in ("v13", "v12rule"):
            r = dict(event_id=e, dup_trp=dup, track=f"CN ({var})")
            for k, R in (("A", A), ("B", B), ("C", C)):
                s = R["cs"].loc[(e, var)]
                r[f"tier_{k}"], r[f"score_{k}"], r[f"class_{k}"] = s.cn_best_tier, s.cn_best_score, s.cn_locus_classes
            sa, sb, sc_ = A["cs"].loc[(e, var)], B["cs"].loc[(e, var)], C["cs"].loc[(e, var)]
            la, lb, lc = best_cn_locus(A, e, var), best_cn_locus(B, e, var), best_cn_locus(C, e, var)
            r["locus_A"], r["locus_B"], r["locus_C"] = la.get("Locus_ID", ""), lb.get("Locus_ID", ""), lc.get("Locus_ID", "")
            if (r["tier_A"], r["score_A"], r["class_A"]) == (r["tier_B"], r["score_B"], r["class_B"]):
                r["code_step"] = ""
            elif sa.segments != sb.segments:
                r["code_step"] = "code (segmentation differs: unexpected)"
            else:
                r["code_step"] = "gene-dosage run fix" if la.get("Genes_Affected") != lb.get("Genes_Affected") else "code"
            r["panel_step"] = panel_step(r, lb, lc, sb, sc_)
            r["event_candidates_B"], r["event_candidates_C"] = event_cands(sb), event_cands(sc_)
            r["top_features_B"], r["top_features_C"] = lb.get("Top_Features", ""), lc.get("Top_Features", "")
            r["segments_A_eq_B"] = sa.segments == sb.segments
            r["segments_B_eq_C"] = sb.segments == sc_.segments
            rows.append(r)
    df = pd.DataFrame(rows)
    df["changed"] = (df.code_step != "") | (df.panel_step != "")
    df["tier_changed"] = (df.tier_A != df.tier_C)
    df.to_csv(f"{a.out}/attribution_per_event.tsv", sep="\t", index=False)
    cnt = []
    for (tr, ), g in df.groupby(["track"]):
        for grp, gg in (("all", g), ("dup_trp", g[g.dup_trp == "True"]), ("other", g[g.dup_trp != "True"])):
            d = dict(track=tr, group=grp, events=len(gg))
            for k in "ABC":
                d[f"called_{k}"] = int(gg[f"tier_{k}"].map(called).sum())
                d[f"tier1_{k}"] = int((gg[f"tier_{k}"] == TIER1).sum())
            cnt.append(d)
    cnt = pd.DataFrame(cnt)
    cnt.to_csv(f"{a.out}/attribution_counts.tsv", sep="\t", index=False)
    ch = df[df.changed]
    L = ["# Literature test A: attribution of v1.3 -> v1.4 changes\n",
         "Arms: A = v1.3 run (code 1c9c80d, panel-v1.3); B = bundle 1d7222b code on panel-v1.3; C = v1.4 run (bundle 1d7222b code, panel-v1.4).\n",
         "## Counts\n", md(cnt), "\n## Changed event x track rows\n",
         f"{len(ch)} of {len(df)} rows changed; tier changes A->C: {int(df.tier_changed.sum())}.\n",
         md(ch.drop(columns=["changed"])),
         "\n## Steps\n",
         md(ch.groupby(["track", "code_step", "panel_step"]).size().rename("rows").reset_index()),
         f"\nSegments A == B for every CN row: {bool(df[df.track.str.startswith('CN')].segments_A_eq_B.all())}; "
         f"segments B != C in {int((~df[df.track.str.startswith('CN')].segments_B_eq_C.astype(bool)).sum())} CN rows.\n"]
    open(f"{a.out}/attribution.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
