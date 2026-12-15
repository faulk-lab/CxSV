#!/usr/bin/env python3
"""Compare literature test A (lit-v1.0, 63 junction-level events) between two runs, per item and in total.

Inputs: the work directories of the two runs (each with testA_literature/ from
tests/literature/score_literature_set.py and testA_cn_release/ from
calibration/cn_linkage/literature_cn_release.py), e.g.
  OLD = calibration/panel_v13            (panel-v1.3 release, 1,619 libraries)
  NEW = patient_test_runs/literature_test_v14_<date>   (panel-v1.4 bundle 1d7222b, 1,560 genomes)

Outputs (--out):
  counts_v13_v14.tsv        called / Tier 1 per test, group and variant, old vs new
  per_event_v13_v14.tsv     one row per event: junction track (mode main) and CN track (v13, v12rule)
                            best tier/score/class/status, old vs new, change flag, cause
  per_locus_v13_v14.tsv     every scored locus (junction modes v1.0/breakends/main/filter_off and CN
                            variants): tier, total, point groups, panel status/carriers/callable, genes,
                            old vs new, with the fields that differ
  junction_privacy_v13_v14.tsv   per lifted junction: panel sites / carriers old vs new (changed rows only)
  segments_v13_v14.tsv      per event and variant: whether the CN segmentation changed
  summary.md                the totals and the list of changes with their causes
No randomness; deterministic given the two run directories.
"""
import argparse
import os

import pandas as pd

TIER1 = "Tier1_high_priority"
MODES = ("v1.0", "breakends", "main", "filter_off")
PTS = ["pts_privacy", "pts_genes", "pts_event", "pts_evidence", "pts_chromothripsis", "pts_phenotype", "pts_inheritance"]


def rd(p):
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, comment=None)


def load(run):
    J, K = os.path.join(run, "testA_literature"), os.path.join(run, "testA_cn_release")
    return dict(ev=rd(f"{J}/literature_event_summary.tsv"), sc=rd(f"{J}/literature_scores.tsv"),
                jp=rd(f"{J}/junction_privacy.tsv"), cs=rd(f"{K}/literature_cn_release_summary.tsv"),
                cl=rd(f"{K}/literature_cn_release_scores.tsv"), cc=rd(f"{K}/literature_cn_release_counts.tsv"))


def md(df):
    """Markdown pipe table without the optional tabulate dependency."""
    cols = [str(c) for c in df.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out)


def called(t):
    return t not in ("not_called", "NA", "")


def gene_labels(s):
    """Genes_Affected 'A:gained,B:broken' -> {gene: label}."""
    out = {}
    for x in (s or "").split(","):
        if ":" in x:
            g, l = x.rsplit(":", 1)
            out[g] = l
    return out


def classify_locus_change(o, n):
    """Cause of a per-locus difference, from the fields that differ."""
    causes = []
    if o.get("Panel_Status") != n.get("Panel_Status") or o.get("Panel_Carriers") != n.get("Panel_Carriers"):
        causes.append("panel membership (carriers/status)")
    elif o.get("Panel_Callable") != n.get("Panel_Callable") or o.get("Panel_Individuals") != n.get("Panel_Individuals"):
        causes.append("panel membership (callable fraction / panel size)")
    go, gn = gene_labels(o.get("Genes_Affected")), gene_labels(n.get("Genes_Affected"))
    if go != gn:
        causes.append("gene-dosage run fix (gene labels)")
    if o.get("Cmplx_Class") != n.get("Cmplx_Class"):
        causes.append("class change")
    if not causes and o.get("Total_Score") != n.get("Total_Score"):
        causes.append("score change without label change (see attribute_v13_v14.py)")
    return "; ".join(causes)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--old-label", default="v1.3")
    ap.add_argument("--new-label", default="v1.4")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    O, N = load(a.old), load(a.new)
    lo, ln = a.old_label, a.new_label

    # ---------------------------------------------------------------- counts
    rows = []
    for tag, R in ((lo, O), (ln, N)):
        ev = R["ev"]
        dup = set(R["cs"][R["cs"].dup_trp == "True"].event_id)
        for mode in MODES:
            for grp, sel in (("all", ev), ("dup_trp", ev[ev.event_id.isin(dup)]), ("other", ev[~ev.event_id.isin(dup)])):
                t = sel[f"{mode}_best_tier"]
                rows.append(dict(run=tag, test=f"junction-level ({mode})", group=grp, events=len(sel),
                                 called=int(t.map(called).sum()), tier1=int((t == TIER1).sum())))
        for var in sorted(R["cs"].variant.unique()):
            cs = R["cs"][R["cs"].variant == var]
            for grp, sel in (("all", cs), ("dup_trp", cs[cs.dup_trp == "True"]), ("other", cs[cs.dup_trp != "True"])):
                rows.append(dict(run=tag, test=f"CN-level ({var})", group=grp, events=len(sel),
                                 called=int(sel.cn_best_tier.map(called).sum()), tier1=int((sel.cn_best_tier == TIER1).sum()),
                                 cn_class_dup_trp=int(sel.cn_locus_classes.str.contains("DUP-TRP").sum())))
    cnt = pd.DataFrame(rows)
    w = cnt.pivot_table(index=["test", "group", "events"], columns="run", values=["called", "tier1"], aggfunc="first")
    w.columns = [f"{v}_{r}" for v, r in w.columns]
    w = w.reset_index()
    w["changed"] = (w[f"called_{lo}"] != w[f"called_{ln}"]) | (w[f"tier1_{lo}"] != w[f"tier1_{ln}"])
    order = {t: i for i, t in enumerate([f"junction-level ({m})" for m in MODES] + ["CN-level (v13)", "CN-level (v12rule)"])}
    w = w.sort_values(["test", "group"], key=lambda s: s.map(order) if s.name == "test" else s.map({"all": 0, "dup_trp": 1, "other": 2}))
    w.to_csv(f"{a.out}/counts_v13_v14.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- per locus
    key_j = ["event_id", "mode", "Locus_ID"]
    fields = ["Cmplx_Class", "Panel_Status", "Panel_Carriers", "Panel_Callable", "Panel_Individuals", "Genes_Affected",
              "Total_Score", "Tier"] + PTS
    sj_o = O["sc"][O["sc"].Locus_ID != "NA"].set_index(key_j)
    sj_n = N["sc"][N["sc"].Locus_ID != "NA"].set_index(key_j)
    key_c = ["event_id", "variant", "Locus_ID"]
    fc = ["Cmplx_Class", "Panel_Status", "Genes_Affected", "Total_Score", "Tier", "cn_locus"]
    sc_o = O["cl"].set_index(key_c)
    sc_n = N["cl"].set_index(key_c)
    loc = []
    for track, so, sn, ff in (("junction", sj_o, sj_n, fields), ("CN", sc_o, sc_n, fc)):
        for k in sorted(set(so.index) | set(sn.index)):
            o = so.loc[k].to_dict() if k in so.index else {}
            n = sn.loc[k].to_dict() if k in sn.index else {}
            if isinstance(o, dict) and o and isinstance(next(iter(o.values())), pd.Series):
                raise SystemExit(f"duplicate locus key {k}")
            diff = [f for f in ff if o.get(f) != n.get(f)]
            r = dict(track=track, event_id=k[0], mode_or_variant=k[1], Locus_ID=k[2],
                     present=("both" if o and n else (lo + " only" if o else ln + " only")))
            for f in ff:
                r[f"{f}_{lo}"] = o.get(f, "")
                r[f"{f}_{ln}"] = n.get(f, "")
            r["fields_changed"] = ",".join(diff)
            r["cause"] = classify_locus_change(o, n) if (o and n and diff) else ("locus set changed" if not (o and n) else "")
            loc.append(r)
    loc = pd.DataFrame(loc)
    loc.to_csv(f"{a.out}/per_locus_v13_v14.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- per event
    ev_o, ev_n = O["ev"].set_index("event_id"), N["ev"].set_index("event_id")
    cs_o = O["cs"].set_index(["event_id", "variant"])
    cs_n = N["cs"].set_index(["event_id", "variant"])
    per = []
    for e in sorted(ev_o.index):
        r = dict(event_id=e, author_event_type=cs_o.loc[(e, "v13")].author_event_type,
                 carrier_sex=cs_o.loc[(e, "v13")].carrier_sex, dup_trp=cs_o.loc[(e, "v13")].dup_trp)
        for f in ("best_tier", "best_score", "best_class", "best_status"):
            r[f"junction_{f}_{lo}"] = ev_o.loc[e, f"main_{f}"]
            r[f"junction_{f}_{ln}"] = ev_n.loc[e, f"main_{f}"]
        for var in ("v13", "v12rule"):
            for f in ("cn_best_tier", "cn_best_score", "cn_locus_classes"):
                r[f"{var}_{f}_{lo}"] = cs_o.loc[(e, var), f]
                r[f"{var}_{f}_{ln}"] = cs_n.loc[(e, var), f]
            r[f"{var}_segments_changed"] = cs_o.loc[(e, var), "segments"] != cs_n.loc[(e, var), "segments"]
            r[f"{var}_candidates_changed"] = cs_o.loc[(e, var), "candidates"] != cs_n.loc[(e, var), "candidates"]
        tier_chg = any(r[f"{p}_{lo}"] != r[f"{p}_{ln}"] for p in ("junction_best_tier", "v13_cn_best_tier", "v12rule_cn_best_tier"))
        score_chg = any(r[f"{p}_{lo}"] != r[f"{p}_{ln}"] for p in ("junction_best_score", "v13_cn_best_score", "v12rule_cn_best_score"))
        r["tier_changed"], r["score_changed"] = tier_chg, score_chg
        lc = loc[(loc.event_id == e) & (loc.fields_changed != "") & (loc.present == "both")]
        r["loci_changed"] = len(lc)
        r["loci_set_changed"] = int(((loc.event_id == e) & (loc.present != "both")).sum())
        r["causes"] = "; ".join(sorted({c for x in lc.cause for c in x.split("; ")} - {""}))
        per.append(r)
    per = pd.DataFrame(per)
    per.to_csv(f"{a.out}/per_event_v13_v14.tsv", sep="\t", index=False)

    # ---------------------------------------------------------------- junction privacy
    jk = ["event_id", "junction_id"]
    jo, jn = O["jp"].set_index(jk), N["jp"].set_index(jk)
    assert set(jo.index) == set(jn.index), "junction sets differ"
    jj = jo[["panel_sites", "panel_carriers"]].join(jn[["panel_sites", "panel_carriers"]], lsuffix=f"_{lo}", rsuffix=f"_{ln}")
    jj["changed"] = (jj[f"panel_sites_{lo}"] != jj[f"panel_sites_{ln}"]) | (jj[f"panel_carriers_{lo}"] != jj[f"panel_carriers_{ln}"])
    jj.reset_index().to_csv(f"{a.out}/junction_privacy_v13_v14.tsv", sep="\t", index=False)
    cat_cols = [c for c in jo.columns if c.endswith(("_sites", "_max_af")) and not c.startswith("panel")]
    cat_same = jo[cat_cols].equals(jn.loc[jo.index, cat_cols])

    # ---------------------------------------------------------------- summary
    L = [f"# Literature test A: {lo} vs {ln}\n", f"old: `{a.old}`  \nnew: `{a.new}`\n", "## Totals\n",
         md(w), "\n## Per-event changes\n"]
    ch = per[per.tier_changed | per.score_changed]
    L.append(f"Events with a tier change: {int(per.tier_changed.sum())}; with a best-score change: {int(per.score_changed.sum())} (of {len(per)}).\n")
    if len(ch):
        cols = ["event_id", "dup_trp", f"junction_best_tier_{lo}", f"junction_best_tier_{ln}", f"junction_best_score_{lo}",
                f"junction_best_score_{ln}", f"v13_cn_best_tier_{lo}", f"v13_cn_best_tier_{ln}", f"v13_cn_best_score_{lo}",
                f"v13_cn_best_score_{ln}", "causes"]
        L.append(md(ch[cols]))
    L.append("\n## Per-locus field changes (all modes and variants)\n")
    both = loc[loc.present == "both"]
    L.append(f"Loci compared: {len(both)} present in both, {int((loc.present != 'both').sum())} in one run only; "
             f"{int((both.fields_changed != '').sum())} with any field change.\n")
    if (both.fields_changed != "").any():
        L.append(both[both.fields_changed != ""].groupby(["track", "fields_changed", "cause"]).size().rename("loci").reset_index().pipe(md))
    L.append(f"\n## Junction privacy\n\nLifted junctions: {len(jj)}; panel sites or carriers changed: {int(jj.changed.sum())}. "
             f"Catalog columns identical: {cat_same}.\n")
    seg = per[["event_id", "v13_segments_changed", "v12rule_segments_changed"]]
    L.append(f"\n## CN segmentation\n\nEvents whose CN segments changed: v13 {int(seg.v13_segments_changed.sum())}, "
             f"v12rule {int(seg.v12rule_segments_changed.sum())} (of {len(seg)}).\n")
    open(f"{a.out}/summary.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
