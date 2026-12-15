#!/usr/bin/env python3
"""Healthy LOFO on panel-v1.4, unfixed vs fixed gene-dosage scorer, per locus.

  lofo_dosage_fix_compare.py --unfixed CAL14/persample --fixed CALFIX/persample \
      --calib-unfixed collect14/calibration_v13_v14.tsv --calib-fixed collectfix/calibration_v13_v14.tsv \
      --out OUTDIR

Reads scores_LOFO.tsv of every genome in both trees (the same genomes must be present) and
writes OUTDIR/lofo_fix_changed_loci.tsv (every locus whose Tier, Total_Score, any *_points
column or Genes_Affected differs), lofo_fix_tier_changes.tsv (the subset whose Tier differs),
lofo_fix_summary.tsv and lofo_fix_calibration.{tsv,md}: the 'v1.4 (1,560)' column of the two
lofo_collect_v14.py tables side by side (unfixed vs fixed) with a 'changed' flag.
"""
import argparse
import csv
import glob
import os
import sys
from collections import Counter

csv.field_size_limit(10 ** 9)
T1 = "Tier1_high_priority"


def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows):
    cols = list(dict.fromkeys(k for r in rows for k in r)) if rows else ["none"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("--unfixed", "--fixed", "--calib-unfixed", "--calib-fixed", "--out"):
        ap.add_argument(k, required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    keys = sorted(os.path.relpath(os.path.dirname(p), a.unfixed)
                  for p in glob.glob(f"{a.unfixed}/*/*/scores_LOFO.tsv"))
    keys_f = sorted(os.path.relpath(os.path.dirname(p), a.fixed) for p in glob.glob(f"{a.fixed}/*/*/scores_LOFO.tsv"))
    if keys != keys_f:
        sys.exit(f"genome sets differ: unfixed {len(keys)}, fixed {len(keys_f)}")
    changed, kinds, nloci = [], Counter(), 0
    byte_same = 0
    for k in keys:
        fo, fn = f"{a.unfixed}/{k}/scores_LOFO.tsv", f"{a.fixed}/{k}/scores_LOFO.tsv"
        if open(fo, "rb").read() == open(fn, "rb").read():
            byte_same += 1
            nloci += sum(1 for _ in open(fo)) - 1
            continue
        old = {r["Locus_ID"]: r for r in read(fo)}
        new = {r["Locus_ID"]: r for r in read(fn)}
        nloci += len(old)
        if set(old) != set(new):
            sys.exit(f"{k}: locus sets differ")
        cohort, sample = k.split("/", 1)
        for lid, o in old.items():
            n = new[lid]
            pc = [c for c in o if c.endswith("_points") and o[c] != n.get(c)]
            other = [c for c in ("Total_Score", "Tier", "Genes_Affected") if o.get(c) != n.get(c)]
            if not (pc or other):
                continue
            go = dict(x.split(":", 1) for x in o.get("Genes_Affected", "").split(",") if ":" in x)
            gn = dict(x.split(":", 1) for x in n.get("Genes_Affected", "").split(",") if ":" in x)
            kind = "tier" if o["Tier"] != n["Tier"] else "points" if (pc or o["Total_Score"] != n["Total_Score"]) else "gene labels only"
            kinds[kind] += 1
            changed.append({"cohort": cohort, "sample_id": sample, "Locus_ID": lid, "change": kind,
                            "class": n.get("Cmplx_Class", ""), "panel_status": n.get("Panel_Status", ""),
                            "total_unfixed": o["Total_Score"], "total_fixed": n["Total_Score"],
                            "tier_unfixed": o["Tier"], "tier_fixed": n["Tier"],
                            "points_changed": "; ".join(f"{c[:-7]} {o[c]}->{n[c]}" for c in pc),
                            "genes_changed": ", ".join(f"{g} {go.get(g, '-')}->{gn.get(g, '-')}"
                                                       for g in sorted(set(go) | set(gn)) if go.get(g) != gn.get(g))})
    write(f"{a.out}/lofo_fix_changed_loci.tsv", changed)
    tier = [r for r in changed if r["change"] == "tier"]
    write(f"{a.out}/lofo_fix_tier_changes.tsv", tier)
    t1_gain = sum(r["tier_fixed"] == T1 and r["tier_unfixed"] != T1 for r in tier)
    t1_loss = sum(r["tier_unfixed"] == T1 and r["tier_fixed"] != T1 for r in tier)
    summ = [{"genomes": len(keys), "genomes_byte_identical": byte_same, "loci": nloci,
             "loci_changed": len(changed), "tier_changes": kinds["tier"], "points_only_changes": kinds["points"],
             "gene_label_only_changes": kinds["gene labels only"], "new_Tier1": t1_gain, "lost_Tier1": t1_loss}]
    write(f"{a.out}/lofo_fix_summary.tsv", summ)
    cu = {r["quantity"]: r for r in read(a.calib_unfixed)}
    cf = {r["quantity"]: r for r in read(a.calib_fixed)}
    col = "v1.4 (1,560)"
    rows = [{"quantity": q, "v1.4 unfixed": cu[q][col], "v1.4 fixed": cf[q][col],
             "changed": "yes" if cu[q][col] != cf[q][col] else ""} for q in cu]
    write(f"{a.out}/lofo_fix_calibration.tsv", rows)
    with open(f"{a.out}/lofo_fix_calibration.md", "w") as fh:
        fh.write("| quantity | v1.4 unfixed | v1.4 fixed | changed |\n|---|---|---|---|\n")
        for r in rows:
            fh.write(f"| {r['quantity']} | {r['v1.4 unfixed']} | {r['v1.4 fixed']} | {r['changed']} |\n")
    print(summ[0])
    for r in tier:
        print("TIER", r["cohort"], r["sample_id"], r["Locus_ID"], r["tier_unfixed"], "->", r["tier_fixed"], r["points_changed"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
