#!/usr/bin/env python
"""Breakpoint-junction signatures of assembly-supported calls (optional step).

Inputs:  <adjudication>/junction_matches.tsv, call_adjudication.tsv,
         <distribution>/call_sites.parquet, sites.parquet (carrier frequency
         among unrelated individuals with a QC-pass selected library)
Outputs (<out>/):
  mechanism_junctions.tsv     one row per matched core junction of a SUPPORTED
                              call (first haplotype that matches it), with the
                              contig gap/overlap and its class, site frequency
  mechanism_by_frequency.tsv  junction class counts / shares, rare vs common
  mechanism_test.tsv          chi-square (and Fisher on microhomology-vs-blunt)
                              rare vs common
Classes come from lib/spectrum_assembly.junction_mechanism: overlap between
consecutive contig blocks = microhomology (1-20 bp) / homology (21-200) /
long homology (>200, NAHR-compatible); 0 = blunt; positive = inserted
sequence; CIGAR-internal deletions are 'within-alignment indel' (homology not
resolvable). Rare = carrier frequency < mechanism.rare_max_freq.
Alignment-end placement makes bp-level overlaps approximate.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib import spectrum as sp  # noqa: E402

KEY = ["cohort", "sample_id", "locus_id"]
RESOLVED = ["blunt", "microhomology 1-20 bp", "homology 21-200 bp", "long homology (>200 bp)",
            "small insertion 1-20 bp", "insertion >20 bp"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--spectrum-config", required=True)
    ap.add_argument("--adjudication", required=True)
    ap.add_argument("--distribution", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    mcfg = sp.load_track_config(a.spectrum_config).get("mechanism", {})
    rare_max = mcfg.get("rare_max_freq", 0.01)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    adj = pd.read_csv(Path(a.adjudication) / "call_adjudication.tsv", sep="\t")
    jm = pd.read_csv(Path(a.adjudication) / "junction_matches.tsv", sep="\t")
    sup = adj.loc[adj["status"] == "SUPPORTED", KEY]
    jm = jm[jm["matched"]].merge(sup, on=KEY)
    jm = jm.sort_values(KEY + ["k", "haplotype"]).drop_duplicates(KEY + ["k"])
    cs = pd.read_parquet(Path(a.distribution) / "call_sites.parquet")
    sites = pd.read_parquet(Path(a.distribution) / "sites.parquet")[["site", "carriers_unrelated", "carrier_freq_unrelated",
                                                                    "n_frequency_individuals"]]
    jm = jm.merge(cs[KEY + ["site"]], on=KEY, how="left").merge(sites, on="site", how="left")
    jm["frequency_group"] = (jm["carrier_freq_unrelated"] < rare_max).map({True: f"rare (<{rare_max:g})", False: f"common (>={rare_max:g})"})
    jm.to_csv(out / "mechanism_junctions.tsv", sep="\t", index=False)
    t = jm.groupby(["frequency_group", "mechanism"]).size().rename("junctions").reset_index()
    t["share"] = t["junctions"] / t.groupby("frequency_group")["junctions"].transform("sum")
    r = jm[jm["mechanism"].isin(RESOLVED)]
    t["share_of_resolved"] = t.apply(lambda x: x["junctions"] / (r["frequency_group"] == x["frequency_group"]).sum()
                                     if x["mechanism"] in RESOLVED else float("nan"), axis=1)
    t["calls"] = t["frequency_group"].map(jm.drop_duplicates(KEY).groupby("frequency_group").size())
    t.to_csv(out / "mechanism_by_frequency.tsv", sep="\t", index=False)
    tests = []
    ct = pd.crosstab(r["frequency_group"], r["mechanism"])
    if ct.shape[0] == 2 and ct.shape[1] >= 2:
        chi2, pv, dof, _ = stats.chi2_contingency(ct)
        tests.append({"test": "chi2 rare vs common, resolved classes", "statistic": chi2, "dof": dof, "p": pv,
                      "n_junctions": int(ct.to_numpy().sum())})
        mb = ct.reindex(columns=["microhomology 1-20 bp", "blunt"], fill_value=0)
        if mb.to_numpy().sum() > 0:
            orr, pf = stats.fisher_exact(mb.to_numpy())
            tests.append({"test": "Fisher microhomology vs blunt, rare vs common", "statistic": orr, "dof": None,
                          "p": pf, "n_junctions": int(mb.to_numpy().sum())})
    pd.DataFrame(tests).to_csv(out / "mechanism_test.tsv", sep="\t", index=False)
    print(t.to_string(index=False)); print(pd.DataFrame(tests).to_string(index=False))


if __name__ == "__main__":
    main()
