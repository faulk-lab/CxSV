#!/usr/bin/env python3
"""Digest of the scoring / classification code that literature test A executes.

The calling fingerprint (workflow/lib/cxsv_fingerprint.py) does not cover scoring, and the repository has no
scorer version string. This script gives such code a reproducible identity, so a literature-test run can be tied
to a bundle and compared with another tree (for example the commit a tagged patient bundle is built from).

Covered files (the ones tests/literature/score_literature_set.py and
calibration/cn_linkage/literature_cn_release.py run or import):
  workflow/scripts/{vcf_to_bed,classify_cxsv,extract_cxsv_vcf,annotate_cxsv,extract_junctions,
                    classify_patient_cxsv,match_catalogues,locus_segments,score_cxsv,cn_segment,cn_linkage}.py
  workflow/lib/*.py (imported helpers; includes cxsv_scoring.affected_genes, the gene-dosage run fix)
  config/scoring.yaml, config/calling.yaml
  tests/literature/score_literature_set.py, calibration/cn_linkage/literature_cn_release.py (the drivers)

digest = sha256 over "<relative path>\\t<sha256 of file>\\n" lines, sorted by path; printed as the first
12 hex digits plus the full value. With --compare TREE2, lists files that differ and the digest of TREE2.

Usage: scoring_code_digest.py TREE [--compare TREE2] [--out TSV]
"""
import argparse
import glob
import hashlib
import os
import sys

SCRIPTS = ["vcf_to_bed", "classify_cxsv", "extract_cxsv_vcf", "annotate_cxsv", "extract_junctions", "classify_patient_cxsv",
           "match_catalogues", "locus_segments", "score_cxsv", "cn_segment", "cn_linkage"]
DRIVERS = ["tests/literature/score_literature_set.py", "calibration/cn_linkage/literature_cn_release.py"]


def files(tree):
    rel = [f"workflow/scripts/{s}.py" for s in SCRIPTS]
    rel += sorted(os.path.relpath(p, tree) for p in glob.glob(os.path.join(tree, "workflow/lib/*.py")))
    rel += ["config/scoring.yaml", "config/calling.yaml"] + DRIVERS
    return sorted(rel)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def digest(tree):
    per = {}
    for r in files(tree):
        p = os.path.join(tree, r)
        if not os.path.exists(p):
            sys.exit(f"missing {p}")
        per[r] = sha(p)
    d = hashlib.sha256("".join(f"{r}\t{per[r]}\n" for r in sorted(per)).encode()).hexdigest()
    return d, per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tree")
    ap.add_argument("--compare")
    ap.add_argument("--out")
    a = ap.parse_args()
    d, per = digest(a.tree)
    print(f"tree\t{a.tree}\nfiles\t{len(per)}\ndigest\t{d[:12]}\t{d}")
    rows = [f"{r}\t{per[r]}" for r in sorted(per)]
    if a.compare:
        d2, per2 = digest(a.compare)
        print(f"compare_tree\t{a.compare}\ncompare_digest\t{d2[:12]}\t{d2}\nidentical\t{d == d2}")
        for r in sorted(set(per) | set(per2)):
            if per.get(r) != per2.get(r):
                print(f"differs\t{r}")
    if a.out:
        with open(a.out, "w") as fh:
            fh.write("path\tsha256\n" + "\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
