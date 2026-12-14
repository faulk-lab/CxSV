#!/usr/bin/env python3
"""Compare the nine test genomes' patient scores on panel-v1.3 (bundle 718df79) and
panel-v1.4 (bundle 39988f3, downstream-only re-score).

Usage: compare_patient_tiers.py V13_DIR V14_DIR OUT_PREFIX [--locus SAMPLE:CHR:START-END:LABEL ...]

V13_DIR/<sample>/cxsv_scores.tsv and V14_DIR/<sample>/cxsv_scores.tsv (patient scorer output;
the reported tier is the `Tier` column, Tier 1 = 'Tier1_high_priority').

Writes
  OUT_PREFIX.tier_counts.tsv     per genome Tier 1/2/3/Benign_likely and loci, v1.3 vs v1.4
  OUT_PREFIX.tier_changes.tsv    every locus whose reported tier differs (or that exists in one
                                 version only), with the features that changed and a reason
  OUT_PREFIX.key_loci.tsv        the named loci (--locus), both versions side by side
  OUT_PREFIX.tier_counts.md / .tier_changes.md   markdown copies
Loci are matched on Locus_ID; a locus present in one version only is matched to the
overlapping locus of the other version (same chromosome, any overlap) when there is one.
"""
import argparse
import os
import sys

import pandas as pd

TIERS = ["Tier1_high_priority", "Tier2", "Tier3", "Benign_likely"]
SHORT = {"Tier1_high_priority": "Tier1", "Tier2": "Tier2", "Tier3": "Tier3", "Benign_likely": "Benign"}
KEEP = ["Locus_ID", "Chr", "Start", "End", "Cmplx_Class", "Panel_Status", "Panel_Carriers", "Panel_Callable",
        "Panel_Individuals", "Genes_Affected", "Total_Score", "Score_Tier", "Tier", "Tier_Ceiling",
        "Depth_Noise_Gate", "Library_QC_Gate", "CN_Derived", "caller_agreement_value"]


def load(d, s):
    t = pd.read_csv(os.path.join(d, s, "cxsv_scores.tsv"), sep="\t", dtype={"Chr": str})
    return t


def point_cols(t):
    return [c for c in t.columns if c.endswith("_points")]


def reason(o, n, pcols):
    """Human-readable reason for a tier change between row o (v1.3) and n (v1.4)."""
    parts = []
    if o is None:
        return "locus only in v1.4"
    if n is None:
        return "locus only in v1.3"
    if (o["Panel_Status"], o["Panel_Carriers"]) != (n["Panel_Status"], n["Panel_Carriers"]):
        parts.append(f"panel status {o['Panel_Status']} ({o['Panel_Carriers']}/{o['Panel_Individuals']}) -> "
                     f"{n['Panel_Status']} ({n['Panel_Carriers']}/{n['Panel_Individuals']})")
    for c in ("Tier_Ceiling", "Depth_Noise_Gate", "Library_QC_Gate", "Score_Tier"):
        if str(o.get(c)) != str(n.get(c)):
            parts.append(f"{c} {o.get(c)} -> {n.get(c)}")
    ch = []
    for c in pcols:
        a, b = o.get(c), n.get(c)
        try:
            if abs(float(a) - float(b)) > 1e-9:
                ch.append(f"{c.replace('_points', '')} {float(a):+.2f}->{float(b):+.2f}")
        except (TypeError, ValueError):
            if str(a) != str(b):
                ch.append(f"{c.replace('_points', '')} {a}->{b}")
    if ch:
        parts.append("points: " + "; ".join(ch))
    if o["Locus_ID"] != n["Locus_ID"]:
        parts.insert(0, f"locus redefined {o['Locus_ID']} -> {n['Locus_ID']}")
    return " | ".join(parts) if parts else "no feature change recorded"


def overlap(row, t):
    m = t[(t.Chr == row.Chr) & (t.Start < row.End) & (t.End > row.Start)]
    return m


def md_table(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("v13"); ap.add_argument("v14"); ap.add_argument("out")
    ap.add_argument("--locus", action="append", default=[], help="SAMPLE:CHR:START-END:LABEL")
    a = ap.parse_args()
    samples = sorted(x for x in os.listdir(a.v14) if os.path.isfile(os.path.join(a.v14, x, "cxsv_scores.tsv")))
    missing = [x for x in sorted(os.listdir(a.v13)) if x not in samples]
    if missing:
        print("v1.3 samples without a v1.4 table:", missing, file=sys.stderr)
    counts, changes = [], []
    for s in samples:
        o, n = load(a.v13, s), load(a.v14, s)
        rec = {"sample": s}
        for t in TIERS:
            rec[f"{SHORT[t]}_v13"] = int((o.Tier == t).sum()); rec[f"{SHORT[t]}_v14"] = int((n.Tier == t).sum())
        rec["loci_v13"] = len(o); rec["loci_v14"] = len(n)
        rec["loci_same_id"] = len(set(o.Locus_ID) & set(n.Locus_ID))
        counts.append(rec)
        pcols = sorted(set(point_cols(o)) & set(point_cols(n)))
        oi, ni = o.set_index("Locus_ID", drop=False), n.set_index("Locus_ID", drop=False)
        for lid in sorted(set(o.Locus_ID) | set(n.Locus_ID)):
            ro = oi.loc[lid] if lid in oi.index else None
            rn = ni.loc[lid] if lid in ni.index else None
            if ro is not None and rn is not None:
                if ro["Tier"] == rn["Tier"]:
                    continue
                pairs = [(ro, rn)]
            elif ro is not None:
                m = overlap(ro, n)
                pairs = [(ro, None)] if m.empty else [(ro, r) for _, r in m.iterrows() if r["Locus_ID"] not in oi.index]
                if not pairs:
                    pairs = [(ro, None)]
            else:
                m = overlap(rn, o)
                if (not m.empty) and any(r["Locus_ID"] not in ni.index for _, r in m.iterrows()):
                    continue  # reported from the v1.3 side
                pairs = [(None, rn)]
            for po, pn in pairs:
                if po is not None and pn is not None and po["Tier"] == pn["Tier"] and po["Locus_ID"] != pn["Locus_ID"]:
                    tier_change = "same tier (locus id changed)"
                else:
                    tier_change = (f"{SHORT.get(po['Tier'], po['Tier']) if po is not None else 'absent'} -> "
                                   f"{SHORT.get(pn['Tier'], pn['Tier']) if pn is not None else 'absent'}")
                base = pn if pn is not None else po
                changes.append({
                    "sample": s, "locus_v13": po["Locus_ID"] if po is not None else ".",
                    "locus_v14": pn["Locus_ID"] if pn is not None else ".", "class": base["Cmplx_Class"],
                    "genes": str(base["Genes_Affected"])[:80], "tier_change": tier_change,
                    "score_v13": po["Total_Score"] if po is not None else ".",
                    "score_v14": pn["Total_Score"] if pn is not None else ".",
                    "reason": reason(po, pn, pcols)})
    # loci kept under the same id: panel-status, score and carrier changes (any tier)
    stat_rows, summ = [], []
    for s in samples:
        o = load(a.v13, s).set_index("Locus_ID"); n = load(a.v14, s).set_index("Locus_ID")
        common = o.index.intersection(n.index)
        st = o.loc[common, "Panel_Status"] != n.loc[common, "Panel_Status"]
        summ.append({"sample": s, "loci_same_id": len(common), "panel_status_changed": int(st.sum()),
                     "total_score_changed": int((abs(o.loc[common, "Total_Score"] - n.loc[common, "Total_Score"]) > 1e-9).sum()),
                     "panel_carriers_changed": int((o.loc[common, "Panel_Carriers"] != n.loc[common, "Panel_Carriers"]).sum()),
                     "tier_changed": int((o.loc[common, "Tier"] != n.loc[common, "Tier"]).sum())})
        for lid in common[st.values]:
            stat_rows.append({"sample": s, "Locus_ID": lid, "status_v13": o.loc[lid, "Panel_Status"],
                              "status_v14": n.loc[lid, "Panel_Status"], "carriers_v13": o.loc[lid, "Panel_Carriers"],
                              "carriers_v14": n.loc[lid, "Panel_Carriers"], "tier_v13": o.loc[lid, "Tier"],
                              "tier_v14": n.loc[lid, "Tier"], "score_v13": o.loc[lid, "Total_Score"],
                              "score_v14": n.loc[lid, "Total_Score"]})
    sm = pd.DataFrame(summ)
    sm = pd.concat([sm, pd.DataFrame([{"sample": "total", **{c: int(sm[c].sum()) for c in sm.columns[1:]}}])],
                   ignore_index=True)
    sm.to_csv(a.out + ".locus_changes_summary.tsv", sep="\t", index=False)
    pd.DataFrame(stat_rows).to_csv(a.out + ".status_changes.tsv", sep="\t", index=False)
    print(sm.to_string(index=False))
    ct = pd.DataFrame(counts)
    tot = {"sample": "total"}
    for c in ct.columns[1:]:
        tot[c] = int(ct[c].sum())
    ct = pd.concat([ct, pd.DataFrame([tot])], ignore_index=True)
    ct.to_csv(a.out + ".tier_counts.tsv", sep="\t", index=False)
    chg = pd.DataFrame(changes, columns=["sample", "locus_v13", "locus_v14", "class", "genes", "tier_change",
                                         "score_v13", "score_v14", "reason"])
    chg.to_csv(a.out + ".tier_changes.tsv", sep="\t", index=False)
    open(a.out + ".tier_counts.md", "w").write(md_table(ct))
    open(a.out + ".tier_changes.md", "w").write(md_table(chg) if len(chg) else "No tier changes.\n")
    keys = []
    for spec in a.locus:
        s, chrom, span, label = spec.split(":", 3)
        st, en = (int(x) for x in span.split("-"))
        for ver, d in (("v1.3", a.v13), ("v1.4", a.v14)):
            t = load(d, s)
            m = t[(t.Chr == chrom) & (t.Start < en) & (t.End > st)]
            for _, r in m.iterrows():
                keys.append({"label": label, "sample": s, "version": ver, **{k: r.get(k) for k in KEEP}})
    pd.DataFrame(keys).to_csv(a.out + ".key_loci.tsv", sep="\t", index=False)
    print(ct.to_string(index=False))
    print(f"\n{len(chg)} tier-change rows")
    if len(chg):
        print(chg.to_string(index=False))


if __name__ == "__main__":
    main()
