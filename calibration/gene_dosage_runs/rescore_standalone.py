#!/usr/bin/env python3
"""Standalone re-score of saved patient runs with two scorers (gene-dosage run fix).

For each run, the exact score_cxsv.py command is read from the run's Snakemake log.
Its /work inputs are copied to a scratch directory (the NAS record is never written),
then the bundle's scorer (OLD) and a code tree's scorer (NEW) are run on identical
inputs inside the bundle SIF. OLD is checked against the saved cxsv_scores.tsv, and
every locus whose points, total or tier differ between OLD and NEW is listed.

  rescore_standalone.py --bundle B --new-tree T --scratch S --out changes.tsv NAME=ROOT:LOG ...

ROOT is the directory mounted as /work in the original run (it contains results/);
LOG is the log file holding the 'Shell command: python /bundle/repo/.../score_cxsv.py' line.
"""
import argparse
import csv
import filecmp
import os
import shlex
import shutil
import subprocess
import sys

OUT_FLAGS = ("--out-tsv", "--out-features", "--out-report", "--out-quarantine")


def score_command(log):
    last = None
    with open(log) as fh:
        for line in fh:
            if line.startswith("Shell command: python /bundle/repo/workflow/scripts/score_cxsv.py"):
                last = line
    if last is None:
        sys.exit(f"no score_cxsv.py command in {log}")
    return shlex.split(last.split("Shell command: ", 1)[1].split(" 2> ")[0])


def read_scores(path):
    with open(path, newline="") as fh:
        return {r["Locus_ID"]: r for r in csv.DictReader(fh, delimiter="\t")}


def run(name, root, log, a):
    argv = score_command(log)
    work = os.path.join(a.scratch, name, "work")
    args, saved_tsv, i = [], None, 2                          # argv[0:2] = python, script
    while i < len(argv):
        k, v = argv[i], argv[i + 1] if i + 1 < len(argv) else None
        if k in OUT_FLAGS:
            if k == "--out-tsv":
                saved_tsv = os.path.join(root, os.path.relpath(v, "/work"))
            args += [k, "/scratch_out/" + os.path.basename(v)]
            i += 2
            continue
        vals = v.split("=", 1) if (v and "=" in v and k in ("--caller-vcf", "--parent")) else [None, v]
        if vals[1] and vals[1].startswith("/work/"):
            src = os.path.join(root, os.path.relpath(vals[1], "/work"))
            dst = os.path.join(work, os.path.relpath(vals[1], "/work"))
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(src, dst)
        args.append(k)
        if v is not None and not v.startswith("--"):
            args.append(v)
            i += 2
        else:
            i += 1
    res = {}
    for tag, script in (("old", "/bundle/repo/workflow/scripts/score_cxsv.py"),
                        ("new", "/new/workflow/scripts/score_cxsv.py")):
        out = os.path.join(a.scratch, name, tag)
        os.makedirs(out, exist_ok=True)
        cmd = ["singularity", "exec", "--cleanenv", "-B", f"{a.bundle}:/bundle:ro", "-B", f"{work}:/work:ro",
               "-B", f"{a.new_tree}:/new:ro", "-B", f"{out}:/scratch_out",
               os.path.join(a.bundle, "container/cxsv-pipeline.sif"), "python", script] + args
        with open(os.path.join(out, "score_cxsv.log"), "w") as err:
            subprocess.run(cmd, check=True, stderr=err)
        res[tag] = os.path.join(out, "cxsv_scores.tsv")
    same = filecmp.cmp(res["old"], saved_tsv, shallow=False)
    old, new = read_scores(res["old"]), read_scores(res["new"])
    assert set(old) == set(new), name
    pcols = [c for c in next(iter(old.values())) if c.endswith("_points")] if old else []
    rows = []
    for L in sorted(old, key=lambda L: -float(old[L]["Total_Score"])):
        o, n = old[L], new[L]
        ch = [c for c in pcols + ["Total_Score", "Tier", "Score_Tier", "Genes_Affected"] if o.get(c) != n.get(c)]
        if ch:
            rows.append({"run": name, "Locus_ID": L, "old_total": o["Total_Score"], "new_total": n["Total_Score"],
                         "old_tier": o["Tier"], "new_tier": n["Tier"],
                         "changed_points": "; ".join(f"{c[:-7]} {o[c]}->{n[c]}" for c in pcols if o[c] != n[c]),
                         "old_genes": o.get("Genes_Affected", ""), "new_genes": n.get("Genes_Affected", "")})
    byte_same = filecmp.cmp(res["old"], res["new"], shallow=False)
    print(f"{name}\tloci {len(old)}\told==saved {same}\tchanged {len(rows)}\tnew==old bytes {byte_same}", flush=True)
    return rows, same


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bundle", required=True)
    ap.add_argument("--new-tree", required=True)
    ap.add_argument("--scratch", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("runs", nargs="+", help="NAME=ROOT:LOG")
    a = ap.parse_args()
    allrows, ok = [], True
    for spec in a.runs:
        name, rest = spec.split("=", 1)
        root, log = rest.split(":", 1)
        rows, same = run(name, root, log, a)
        allrows += rows
        ok &= same
    cols = ["run", "Locus_ID", "old_total", "new_total", "old_tier", "new_tier", "changed_points",
            "old_genes", "new_genes"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(allrows)
    print("all OLD outputs reproduce the saved scores:", ok)


if __name__ == "__main__":
    main()
