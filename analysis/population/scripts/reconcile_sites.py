#!/usr/bin/env python
"""Phase 3: reconcile the two CxSV population-site tables.

The Frequency track's sites (frequency/sites.parquet, site_members.parquet)
are canonical. The Spectrum track clustered sites independently with the
same rule for its density/enrichment null (spectrum/distribution/
sites.parquet, call_sites.parquet). This script measures their agreement on
the shared call key (cohort, sample_id, locus_id):
  - calls assigned in each table and in both
  - exact partition agreement: fraction of canonical sites whose member-call
    set equals one Spectrum site's member set
  - pair-counting agreement (Rand index over calls sharing a chromosome-level
    block is too large; we report the fraction of canonical sites mapped
    1:1, split, or merged)
Writes <out>/site_reconciliation.tsv.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

KEY = ["cohort", "sample_id", "locus_id"]


def load(path, site_col_candidates):
    d = pd.read_parquet(path)
    if "call_key" in d.columns and not set(KEY) <= set(d.columns):
        # Frequency track key: "<cohort>|<sample_id>|<locus_id>"
        parts = d["call_key"].str.split("|", n=2, expand=True)
        d = d.assign(cohort=parts[0], sample_id=parts[1], locus_id=parts[2])
    sc = next(c for c in site_col_candidates if c in d.columns)
    miss = [k for k in KEY if k not in d.columns]
    if miss:
        raise SystemExit(f"{path}: missing key columns {miss}; columns are {list(d.columns)}")
    return d[KEY + [sc]].rename(columns={sc: "site"}).drop_duplicates()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part-a", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    P = Path(a.part_a)
    f = load(P / "frequency" / "site_members.parquet", ["site_id", "site"])
    s = load(P / "spectrum" / "distribution" / "call_sites.parquet", ["site_id", "site"])
    m = f.merge(s, on=KEY, how="outer", suffixes=("_freq", "_spec"), indicator=True)
    both = m[m["_merge"] == "both"]
    # mapping between site ids over shared calls
    fs = both.groupby("site_freq")["site_spec"].nunique()
    sf = both.groupby("site_spec")["site_freq"].nunique()
    sizes_f = f.groupby("site").size()
    sizes_s = s.groupby("site").size()
    pairs = both.groupby(["site_freq", "site_spec"]).size().rename("n").reset_index()
    pairs["size_f"] = pairs["site_freq"].map(sizes_f)
    pairs["size_s"] = pairs["site_spec"].map(sizes_s)
    exact = pairs[(pairs["n"] == pairs["size_f"]) & (pairs["n"] == pairs["size_s"])]
    rows = {
        "canonical_sites (frequency)": int(f["site"].nunique()),
        "spectrum_sites": int(s["site"].nunique()),
        "calls_frequency": int(len(f)), "calls_spectrum": int(len(s)),
        "calls_in_both": int(len(both)),
        "calls_frequency_only": int((m["_merge"] == "left_only").sum()),
        "calls_spectrum_only": int((m["_merge"] == "right_only").sum()),
        "canonical_sites_identical_membership": int(exact["site_freq"].nunique()),
        "canonical_sites_identical_fraction": round(exact["site_freq"].nunique() / f["site"].nunique(), 4),
        "canonical_sites_split_in_spectrum": int((fs > 1).sum()),
        "spectrum_sites_merging_canonical": int((sf > 1).sum()),
        "calls_in_identical_sites_fraction": round(float(exact["n"].sum()) / len(both), 4) if len(both) else float("nan"),
    }
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    pd.Series(rows, name="value").rename_axis("statistic").to_csv(out / "site_reconciliation.tsv", sep="\t")
    print(pd.Series(rows).to_string())


if __name__ == "__main__":
    main()
