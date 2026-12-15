#!/usr/bin/env python3
"""Post-tag check: compare a run through the tagged panel-v1.4 bundle with the same run through the
validated untagged bundle (cxsv-bundle-20261214-1d7222b69ccd). Standard library only.

    compare_post_tag.py --label HG01868 --old OLD_DIR --new NEW_DIR --out PREFIX

Every file present under both directories is compared byte for byte (md5). Writes
PREFIX.files.tsv (one row per relative path: identical / differs / only_old / only_new) and
PREFIX.summary.tsv. For every cxsv_scores.tsv in both trees it also reports the tier counts and
whether each locus keeps its Total_Score and Tier (key Locus_ID), so a run whose report header
changed (Skein, PR #71) can still be shown to be identical in scores.
Exit 0 always; read the summary.
"""
import argparse
import csv
import hashlib
import os
import sys
from collections import Counter

TIERS = ["Tier1_high_priority", "Tier2", "Tier3", "Benign_likely"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def files_under(root):
    out = {}
    for dirpath, _, names in os.walk(root):
        for n in names:
            p = os.path.join(dirpath, n)
            if os.path.isfile(p) and not os.path.islink(p):
                out[os.path.relpath(p, root)] = p
    return out


def read_scores(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return {r["Locus_ID"]: r for r in rows}


def tier_counts(scores):
    c = Counter(r["Tier"] for r in scores.values())
    known = sum(c.get(t, 0) for t in TIERS)
    other = sum(c.values()) - known
    return "/".join(str(c.get(t, 0)) for t in TIERS) + (f" (+{other} other)" if other else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--old", required=True, help="run through the untagged bundle 1d7222b69ccd")
    ap.add_argument("--new", required=True, help="the same run through the tagged bundle")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    old, new = files_under(a.old), files_under(a.new)
    rows, status = [], Counter()
    for rel in sorted(set(old) | set(new)):
        if rel in old and rel in new:
            s = "identical" if md5(old[rel]) == md5(new[rel]) else "differs"
        else:
            s = "only_old" if rel in old else "only_new"
        status[s] += 1
        rows.append((rel, s))
    with open(a.out + ".files.tsv", "w") as fh:
        fh.write("path\tstatus\n")
        fh.writelines(f"{r}\t{s}\n" for r, s in rows)

    summary = [("label", a.label), ("old", os.path.abspath(a.old)), ("new", os.path.abspath(a.new))]
    summary += [(f"files_{k}", str(status.get(k, 0))) for k in ("identical", "differs", "only_old", "only_new")]
    summary += [("differing_files", ";".join(r for r, s in rows if s == "differs") or "-")]
    for rel, s in rows:
        if os.path.basename(rel) != "cxsv_scores.tsv" or s in ("only_old", "only_new"):
            continue
        so, sn = read_scores(old[rel]), read_scores(new[rel])
        changed = [k for k in so if k in sn and
                   (so[k]["Total_Score"], so[k]["Tier"]) != (sn[k]["Total_Score"], sn[k]["Tier"])]
        summary += [(f"{rel}: bytes", s), (f"{rel}: loci old/new", f"{len(so)}/{len(sn)}"),
                    (f"{rel}: same locus set", str(set(so) == set(sn))),
                    (f"{rel}: tiers old (T1/T2/T3/benign)", tier_counts(so)),
                    (f"{rel}: tiers new (T1/T2/T3/benign)", tier_counts(sn)),
                    (f"{rel}: loci with changed score or tier", str(len(changed)))]
    with open(a.out + ".summary.tsv", "w") as fh:
        fh.writelines(f"{k}\t{v}\n" for k, v in summary)
    for k, v in summary:
        print(f"{k}\t{v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
