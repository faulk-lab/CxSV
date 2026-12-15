#!/usr/bin/env python3
"""Unfixed vs fixed gene-dosage scorer: per-run tier counts and every changed locus.

  compare_fix_runs.py --out PREFIX RUN=UNFIXED_SCORES:FIXED_SCORES [...]
      [--events RUN=UNFIXED_EVENTS:FIXED_EVENTS]

*_SCORES are cxsv_scores.tsv tables (patient scorer output); *_EVENTS are positive-control
score.events.tsv tables (score_pos_control.py). Tier = the reported `Tier` column.
Writes PREFIX.tier_counts.tsv, PREFIX.changed_loci.tsv (a locus is listed when its tier,
total, any *_points column or Genes_Affected differs, or it exists in one table only) and,
with --events, PREFIX.events.tsv (per planted event, unfixed vs fixed score / tier / rank /
verdict). Markdown versions (.md) of the three tables are written next to them.
"""
import argparse
import csv
import sys

csv.field_size_limit(10 ** 9)
TIERS = ("Tier1_high_priority", "Tier2", "Tier3", "Benign_likely")


def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows, cols=None):
    cols = cols or (list(dict.fromkeys(k for r in rows for k in r)) if rows else ["none"])
    with open(path + ".tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(path + ".md", "w") as fh:
        fh.write("| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n")
        for r in rows:
            fh.write("| " + " | ".join(str(r.get(c, "")).replace("|", "/") for c in cols) + " |\n")


def pairs(specs):
    out = []
    for s in specs:
        name, rest = s.split("=", 1)
        a, b = rest.split(":", 1)
        out.append((name, a, b))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--events", action="append", default=[])
    ap.add_argument("runs", nargs="+")
    a = ap.parse_args(argv)
    counts, changed = [], []
    for name, fa, fb in pairs(a.runs):
        old = {r["Locus_ID"]: r for r in read(fa)}
        new = {r["Locus_ID"]: r for r in read(fb)}
        row = {"run": name, "loci_unfixed": len(old), "loci_fixed": len(new)}
        for t in TIERS:
            row[f"{t}_unfixed"] = sum(r["Tier"] == t for r in old.values())
            row[f"{t}_fixed"] = sum(r["Tier"] == t for r in new.values())
        n_ch = 0
        for lid in sorted(set(old) | set(new)):
            o, n = old.get(lid), new.get(lid)
            if o is None or n is None:
                n_ch += 1
                changed.append({"run": name, "Locus_ID": lid, "change": "only in " + ("fixed" if o is None else "unfixed"),
                                "tier_unfixed": o["Tier"] if o else "absent", "tier_fixed": n["Tier"] if n else "absent"})
                continue
            pc = [c for c in o if c.endswith("_points") and o.get(c) != n.get(c)]
            fields = pc + [c for c in ("Total_Score", "Tier", "Genes_Affected") if o.get(c) != n.get(c)]
            if not fields:
                continue
            n_ch += 1
            go = dict(x.split(":", 1) for x in o.get("Genes_Affected", "").split(",") if ":" in x)
            gn = dict(x.split(":", 1) for x in n.get("Genes_Affected", "").split(",") if ":" in x)
            gd = [f"{g} {go.get(g, '-')}->{gn.get(g, '-')}" for g in sorted(set(go) | set(gn)) if go.get(g) != gn.get(g)]
            kind = ("tier" if o["Tier"] != n["Tier"] else "points" if (pc or o["Total_Score"] != n["Total_Score"])
                    else "gene labels only")
            changed.append({"run": name, "Locus_ID": lid, "change": kind, "class": n.get("Cmplx_Class", ""),
                            "panel_status": n.get("Panel_Status", ""),
                            "total_unfixed": o["Total_Score"], "total_fixed": n["Total_Score"],
                            "tier_unfixed": o["Tier"], "tier_fixed": n["Tier"],
                            "points_changed": "; ".join(f"{c[:-7]} {o[c]}->{n[c]}" for c in pc),
                            "genes_changed": ", ".join(gd)})
        row["loci_changed"] = n_ch
        row["tier_changes"] = sum(1 for x in changed if x["run"] == name and x["tier_unfixed"] != x["tier_fixed"])
        row["points_changes"] = sum(1 for x in changed if x["run"] == name and x.get("change") in ("tier", "points"))
        counts.append(row)
        print(f"{name}: loci {len(old)}->{len(new)}, changed {n_ch}, tier changes {row['tier_changes']}, "
              f"T1 {row['Tier1_high_priority_unfixed']}->{row['Tier1_high_priority_fixed']}")
    write(a.out + ".tier_counts", counts)
    write(a.out + ".changed_loci", changed, ["run", "Locus_ID", "change", "class", "panel_status", "total_unfixed",
                                              "total_fixed", "tier_unfixed", "tier_fixed", "points_changed", "genes_changed"])
    ev = []
    for name, fa, fb in pairs(a.events):
        old = {r["event"]: r for r in read(fa)}
        new = {r["event"]: r for r in read(fb)}
        for e in sorted(set(old) | set(new)):
            o, n = old.get(e, {}), new.get(e, {})
            ev.append({"run": name, "event": e, "name": n.get("name", o.get("name", "")), "gene": n.get("gene", o.get("gene", "")),
                       "expect_score": n.get("expect_score", ""), "class_fixed": n.get("classes", ""),
                       "score_unfixed": o.get("score", ""), "score_fixed": n.get("score", ""),
                       "tier_unfixed": o.get("tier", ""), "tier_fixed": n.get("tier", ""),
                       "rank_unfixed": o.get("rank", ""), "rank_fixed": n.get("rank", ""),
                       "verdict_unfixed": o.get("verdict", ""), "verdict_fixed": n.get("verdict", ""),
                       "top_features_fixed": n.get("top_features", ""),
                       "changed": "yes" if any(o.get(k) != n.get(k) for k in ("score", "tier", "rank", "verdict", "classes",
                                                                                   "junctions", "exact")) else "no"})
    if a.events:
        write(a.out + ".events", ev)
    return 0


if __name__ == "__main__":
    sys.exit(main())
