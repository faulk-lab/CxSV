#!/usr/bin/env python
"""Draw the seeded adjudication sample of headline HC calls (spectrum track).

Inputs:  <out_dir>/hc/hc_calls.parquet, hc_core_junctions.parquet (sha256
         verified against hc_freeze.json), <out_dir>/inventory/individuals.tsv
Outputs: <out>/sample_calls.tsv       one row per sampled call (selected
                                       library, individual, assembly source)
         <out>/sample_junctions.tsv   core junctions of the sampled calls
         <out>/sample_pool.tsv        per class: pool size by source, n drawn

Rule: per headline class draw up to adjudication.per_class calls (selected
libraries, individuals with an HGSVC3 or HPRC r2 assembly, no satellite core
breakend). Classes in adjudication.prefer_hgsvc3 draw from HGSVC3
individuals first and top up from HPRC; other classes draw from the pooled
set. numpy Generator seeded with spectrum.seed + class index.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib import spectrum as sp  # noqa: E402


def draw(pool: pd.DataFrame, n: int, prefer_hgsvc3: bool, rng) -> pd.DataFrame:
    """Seeded draw of up to n rows; HGSVC3 rows first when prefer_hgsvc3."""
    pool = pool.sort_values(["individual_id", "locus_id"]).reset_index(drop=True)
    if not prefer_hgsvc3:
        idx = rng.permutation(len(pool))[:n]
        return pool.iloc[np.sort(idx)]
    h = pool[pool["asm_source"] == "HGSVC3"]
    o = pool[pool["asm_source"] != "HGSVC3"]
    take_h = h.iloc[np.sort(rng.permutation(len(h))[:n])]
    k = n - len(take_h)
    take_o = o.iloc[np.sort(rng.permutation(len(o))[:max(k, 0)])]
    return pd.concat([take_h, take_o])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--spectrum-config", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    scfg = sp.load_track_config(a.spectrum_config)
    acfg = scfg["adjudication"]
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    hc, cj = sp.read_hc(cfg)
    ind = pd.read_csv(Path(cfg["paths"]["out_dir"]) / "inventory" / "individuals.tsv", sep="\t")
    ind["asm_source"] = np.where(ind["in_hgsvc3"], "HGSVC3", np.where(ind["in_hprc_r2"], "HPRC_r2", ""))
    sel = hc[hc["selected"] & hc["headline_class"] & (hc["core_be_satellite"] == 0)]
    sel = sel.merge(ind[["individual_id", "asm_source", "sex", "superpopulation"]], on="individual_id")
    sel = sel[sel["asm_source"] != ""]

    rows, pool_rows = [], []
    headline = cfg["classes"]["headline"]
    for ci, cls in enumerate(headline):
        pool = sel[sel["Cmplx_Class"] == cls]
        rng = np.random.default_rng(scfg["spectrum"]["seed"] + ci)
        pick = draw(pool, acfg["per_class"], cls in acfg["prefer_hgsvc3"], rng)
        rows.append(pick)
        pool_rows.append({"Cmplx_Class": cls, "pool_HGSVC3": int((pool["asm_source"] == "HGSVC3").sum()),
                          "pool_HPRC_r2": int((pool["asm_source"] == "HPRC_r2").sum()),
                          "drawn": len(pick), "drawn_HGSVC3": int((pick["asm_source"] == "HGSVC3").sum()),
                          "prefer_hgsvc3": cls in acfg["prefer_hgsvc3"]})
    samp = pd.concat(rows, ignore_index=True)
    keep = ["cohort", "sample_id", "locus_id", "individual_id", "asm_source", "sex", "superpopulation", "stratum",
            "Cmplx_Class", "Chr", "core_start", "core_end", "core_span_bp", "core_size", "core_types", "core_inter",
            "core_be_sd", "core_be_tr", "core_genes"]
    samp[keep].to_csv(out / "sample_calls.tsv", sep="\t", index=False)
    key = ["cohort", "sample_id", "locus_id"]
    cj.merge(samp[key], on=key).to_csv(out / "sample_junctions.tsv", sep="\t", index=False)
    pd.DataFrame(pool_rows).to_csv(out / "sample_pool.tsv", sep="\t", index=False)
    print(pd.DataFrame(pool_rows).to_string(index=False))
    print("individuals:", samp["individual_id"].nunique(), "calls:", len(samp))


if __name__ == "__main__":
    main()
