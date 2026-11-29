#!/usr/bin/env python
"""Freeze the high-confidence (HC) catalog used by every Phase 2 analysis.

Re-applies the tier rule in config ``tiers`` (build_catalog.assign_tiers) to
catalog/calls.parquet, then writes <out>/:
  hc_calls.parquet          HC calls, all libraries (``selected`` marks the
                            one library per individual used for population
                            statistics)
  hc_core_junctions.parquet core junctions of the HC calls
  lowconf_satellite_calls.parquet  calls that pass the HC structure rule but
                            are satellite-anchored (supplement only)
  hc_freeze.json            rule, counts, release pin, git commit, sha256 of
                            every file written
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis.population.lib import popcfg  # noqa: E402
from build_catalog import assign_tiers  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--catalog", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    pin = popcfg.check_release_pin(cfg)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    calls = assign_tiers(pd.read_parquet(Path(a.catalog) / "calls.parquet"), cfg)
    cj = pd.read_parquet(Path(a.catalog) / "core_junctions.parquet")
    key = ["cohort", "sample_id", "locus_id"]
    hc = calls[calls["tier"] == "hc"]
    low = calls[calls["tier"] == "hc_satellite_lowconf"]
    hcj = cj.merge(hc[key], on=key)
    hc.to_parquet(out / "hc_calls.parquet", index=False)
    hcj.to_parquet(out / "hc_core_junctions.parquet", index=False)
    low.to_parquet(out / "lowconf_satellite_calls.parquet", index=False)
    n_gen = int(calls.loc[calls["selected"], ["cohort", "sample_id"]].drop_duplicates().shape[0])
    sel = hc[hc["selected"]]
    repo = Path(__file__).resolve().parents[3]
    commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    meta = {
        "hc_version": cfg["tiers"].get("version"),
        "rule": {k: cfg["tiers"][k] for k in cfg["tiers"]},
        "release": pin, "git_commit": commit,
        "selected_genomes": n_gen,
        "hc_calls_all_libraries": int(len(hc)), "hc_calls_selected": int(len(sel)),
        "hc_per_genome_mean": round(len(sel) / n_gen, 3),
        "hc_per_genome_median": float(sel.groupby("sample_id").size().reindex(
            calls.loc[calls["selected"], "sample_id"].unique(), fill_value=0).median()),
        "hc_headline_per_genome_mean": round(int(sel["headline_class"].sum()) / n_gen, 3),
        "lowconf_satellite_calls_selected": int(low["selected"].sum()),
        "files": {f.name: popcfg.sha256_file(f) for f in sorted(out.glob("*.parquet"))},
    }
    (out / "hc_freeze.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps({k: v for k, v in meta.items() if k not in ("files", "rule", "release")}, indent=2))


if __name__ == "__main__":
    main()
