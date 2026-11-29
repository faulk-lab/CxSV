#!/usr/bin/env python
"""Panel callable mask for the constraint permutations (frequency track, step 5).

Counts, at every base, how many selected QC-pass libraries are callable
(release callability/<library_id>.callable.bed.gz) and keeps bases callable in
>= ``constraint.min_callable_fraction`` of them. Event sweep in numpy; no
external tools.

Inputs  release callability BEDs, part_a/inventory/libraries.tsv, .fai
Outputs part_a/frequency/constraint/callable_mask.bed (merged, BED3) and
        callable_mask_summary.tsv (callable bp per contig at the threshold and
        genome-wide bp at 10/50/90 % of libraries)
"""
from __future__ import annotations

import argparse
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis.population.lib import popcfg  # noqa: E402
from frequency_sites import _yaml, contig_order  # noqa: E402


def read_bed(path):
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            yield f[0], int(f[1]), int(f[2])


def depth_runs(starts, ends):
    """(positions, depth after each position) from interval starts/ends."""
    pos = np.concatenate([starts, ends])
    delta = np.concatenate([np.ones(len(starts), np.int32), -np.ones(len(ends), np.int32)])
    o = np.argsort(pos, kind="stable")
    pos, delta = pos[o], delta[o]
    u, idx = np.unique(pos, return_index=True)
    d = np.add.reduceat(delta, idx)
    return u, np.cumsum(d)


def runs_at_least(u, depth, k):
    """Merged [start, end) runs where depth >= k."""
    ok = depth[:-1] >= k
    s, e = u[:-1][ok], u[1:][ok]
    if len(s) == 0:
        return []
    out = []
    cs, ce = int(s[0]), int(e[0])
    for a, b in zip(s[1:].tolist(), e[1:].tolist()):
        if a <= ce:
            ce = max(ce, b)
        else:
            out.append((cs, ce))
            cs, ce = a, b
    out.append((cs, ce))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--track-config", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    frac = float(_yaml(a.track_config)["constraint"]["min_callable_fraction"])
    out_dir = Path(cfg["paths"]["out_dir"])
    dest = out_dir / "frequency" / "constraint"
    dest.mkdir(parents=True, exist_ok=True)
    lib = pd.read_csv(out_dir / "inventory" / "libraries.tsv", sep="\t")
    lib = lib[lib["selected"] & ~lib["library_qc_flag"].astype(bool)]
    cdir = Path(cfg["paths"]["release_dir"]) / "callability"
    files = [cdir / f"{lid}.callable.bed.gz" for lid in lib["library_id"]]
    missing = [f for f in files if not f.exists()]
    if missing:
        raise SystemExit(f"{len(missing)} callability BEDs missing, e.g. {missing[0]}")
    st, en = defaultdict(list), defaultdict(list)
    for f in files:
        for c, s, e in read_bed(f):
            st[c].append(s)
            en[c].append(e)
    n = len(files)
    k = int(np.ceil(frac * n))
    order = contig_order(cfg["paths"]["reference_fai"])
    rows, summ = [], []
    tot = {0.1: 0, 0.5: 0, 0.9: 0}
    for c in sorted(st, key=lambda x: order.get(x, 1 << 30)):
        u, d = depth_runs(np.asarray(st[c], np.int64), np.asarray(en[c], np.int64))
        runs = runs_at_least(u, d, k)
        rows += [(c, s, e) for s, e in runs]
        bp = sum(e - s for s, e in runs)
        summ.append({"contig": c, "callable_bp": bp, "n_intervals": len(runs)})
        widths = np.diff(u)
        for f in tot:
            tot[f] += int(widths[d[:-1] >= np.ceil(f * n)].sum())
    with open(dest / "callable_mask.bed", "w") as fh:
        for c, s, e in rows:
            fh.write(f"{c}\t{s}\t{e}\n")
    summ = pd.DataFrame(summ)
    for f, v in tot.items():
        summ = pd.concat([summ, pd.DataFrame([{"contig": f"genome_ge_{int(f * 100)}pct", "callable_bp": v,
                                               "n_intervals": np.nan}])])
    summ["n_libraries"] = n
    summ["threshold_libraries"] = k
    summ.to_csv(dest / "callable_mask_summary.tsv", sep="\t", index=False)
    print(summ.tail(4).to_string(index=False))


if __name__ == "__main__":
    main()
