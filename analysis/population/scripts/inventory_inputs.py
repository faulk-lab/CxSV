#!/usr/bin/env python
"""Phase 0 inventory of inputs and comparators for the population module.

Writes, under <out_dir>/inventory/:
  release_pin.json      observed release id / tag / fingerprint / manifest sha256
  libraries.tsv         one row per panel library (cohort, sample, individual,
                        stratum, coverage, sex call, CN sigma, library-QC flag,
                        CxSV call count, selected-for-population flag)
  individuals.tsv       one row per individual (libraries, selected library,
                        pedigree relations, unrelated flag, assembly comparators)
  class_counts.tsv      CxSV calls by Cmplx_Class (all libraries / selected libraries)
  criteria_counts.tsv   CxSV calls by criterion
  loci_carriers.tsv     panel CxSV loci by carrier-count bin
  summary.tsv           headline counts
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1].parent.parent))
from analysis.population.lib import ids, popcfg, popio  # noqa: E402


def hap_sample(name: str) -> str:
    """'NA19347-h2' -> 'NA19347'; plain names unchanged."""
    return name.split("-h")[0] if "-h" in name else name


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", help="override <out_dir>/inventory")
    a = ap.parse_args(argv)

    cfg = popcfg.load_config(a.config)
    pin = popcfg.check_release_pin(cfg)
    out = Path(a.out or Path(cfg["paths"]["out_dir"]) / "inventory")
    out.mkdir(parents=True, exist_ok=True)
    (out / "release_pin.json").write_text(json.dumps(pin, indent=2) + "\n")

    # --- libraries -----------------------------------------------------------
    reg = Path(cfg["paths"]["registry_dir"])
    sheets = pd.concat([pd.read_csv(f, sep="\t").assign(cohort=f.stem)
                        for f in sorted((reg / "sample_sheets").glob("*.tsv"))], ignore_index=True)
    flags = pd.read_csv(cfg["paths"]["library_qc_flags"], sep="\t")
    flagged = set(zip(flags["cohort"], flags["sample_id"]))

    calls = popio.read_release_table(cfg, "panel_cxsv_calls.tsv",
                                     usecols=["Cohort", "Sample_ID", "Individual_ID", "Cmplx_Class",
                                              "CxSV_Criteria", "Size", "Has_Inter_Chromosomal"])
    n_calls = calls.groupby(["Cohort", "Sample_ID"]).size()

    rows = []
    for cohort, sample, sdir in popio.iter_sample_dirs(cfg):
        st = popio.read_cn_stats(sdir)
        rows.append({"cohort": cohort, "sample_id": sample, "library_id": f"{cohort}__{sample}",
                     "stratum": st.get("stratum"), "sex_call": st.get("sex_call"),
                     "cn_sigma": st.get("sigma"), "genome_median_depth": st.get("genome_median"),
                     "has_master_table": (sdir / "cxsv" / "cxsv_master_table.tsv").exists(),
                     "library_qc_flag": (cohort, sample) in flagged,
                     "n_cxsv_calls": int(n_calls.get((cohort, sample), 0))})
    libs = pd.DataFrame(rows).merge(
        sheets[["cohort", "sample_id", "individual_id", "platform", "coverage_x", "coverage_source"]],
        on=["cohort", "sample_id"], how="left", validate="one_to_one")
    libs["individual_id"] = libs["individual_id"].map(ids.normalise_individual_id)

    chosen = ids.select_libraries(libs.to_dict("records"), cfg["individuals"]["library_rule"],
                                  cfg["individuals"]["platform_priority"])
    libs["selected"] = libs["library_id"].isin(set(chosen.values()))
    libs.to_csv(out / "libraries.tsv", sep="\t", index=False)

    # --- individuals ---------------------------------------------------------
    ped = pd.read_csv(cfg["individuals"]["pedigree"], sep=r"\s+", dtype=str)
    pind = popio.read_release_table(cfg, "panel_individuals.tsv")
    inds = set(libs["individual_id"])
    unrel, dropped = ids.unrelated_set(inds, ped.to_dict("records"))

    comp = cfg["comparators"]
    hgsvc_samples = {hap_sample(s) for s in popio.vcf_samples(comp["hgsvc3_vcf"])}
    hprc_samples = {hap_sample(s) for s in popio.vcf_samples(comp["hprc_vcf"])}
    cx = pd.read_csv(comp["hgsvc3_complex_bed"], sep="\t", usecols=["MERGE_SAMPLES"])
    hgsvc_cpx = Counter(hap_sample(s) for v in cx["MERGE_SAMPLES"] for s in str(v).split(","))

    g = libs.groupby("individual_id")
    ind = pd.DataFrame({
        "n_libraries": g.size(),
        "strata": g["stratum"].apply(lambda s: ",".join(sorted(set(map(str, s))))),
        "cohorts": g["cohort"].apply(lambda s: ",".join(sorted(set(s)))),
        "max_coverage_x": g["coverage_x"].max(),
        "any_library_qc_flag": g["library_qc_flag"].any(),
    })
    ind["selected_library"] = ind.index.map(chosen)
    pedx = ped.set_index("SampleID")
    ind["in_3202_ped"] = ind.index.isin(pedx.index)
    ind["father"] = ind.index.map(lambda i: pedx["FatherID"].get(i, "NA"))
    ind["mother"] = ind.index.map(lambda i: pedx["MotherID"].get(i, "NA"))
    ind["unrelated"] = ind.index.isin(unrel)
    ind["dropped_reason"] = ind.index.map(lambda i: dropped.get(i, ""))
    ind["in_hgsvc3"] = ind.index.isin(hgsvc_samples)
    ind["hgsvc3_cpx_haplotype_calls"] = ind.index.map(lambda i: hgsvc_cpx.get(i, 0))
    ind["in_hprc_r2"] = ind.index.isin(hprc_samples)
    ind = ind.join(pind.set_index("individual_id")[["sex", "superpopulation"]], how="left")
    ind.index.name = "individual_id"
    ind.to_csv(out / "individuals.tsv", sep="\t")

    # --- catalog profile -----------------------------------------------------
    sel = libs.loc[libs["selected"], ["cohort", "sample_id"]]
    calls_sel = calls.merge(sel, left_on=["Cohort", "Sample_ID"], right_on=["cohort", "sample_id"])
    cc = pd.DataFrame({"all_libraries": calls["Cmplx_Class"].value_counts(),
                       "selected_libraries": calls_sel["Cmplx_Class"].value_counts()}).fillna(0).astype(int)
    cc.index.name = "Cmplx_Class"
    cc.sort_values("all_libraries", ascending=False).to_csv(out / "class_counts.tsv", sep="\t")
    crit = Counter(c for v in calls_sel["CxSV_Criteria"] for c in str(v).split(","))
    pd.Series(crit, name="selected_library_calls").sort_values(ascending=False).rename_axis(
        "criterion").to_csv(out / "criteria_counts.tsv", sep="\t")

    loci = popio.read_release_table(cfg, "panel_cxsv_loci.tsv")
    bins = [0, 1, 2, 5, 16, 79, 159, 791, 10 ** 6]
    labels = ["1", "2", "3-5", "6-16", "17-79 (<5%)", "80-159 (5-10%)", "160-791 (10-50%)", ">=792 (>=50%)"]
    loci["carrier_bin"] = pd.cut(loci["N_Individuals"], bins=bins, labels=labels)
    lc = loci.groupby("carrier_bin", observed=False).agg(
        n_loci=("N_Individuals", "size"), total_bp=("End", lambda e: 0))
    lc["total_bp"] = loci.assign(bp=loci["End"] - loci["Start"]).groupby("carrier_bin", observed=False)["bp"].sum()
    lc.to_csv(out / "loci_carriers.tsv", sep="\t")

    per_lib = libs.loc[libs["selected"], "n_cxsv_calls"]
    summary = {
        "release_id": pin["release_id"],
        "libraries": len(libs), "individuals": len(inds),
        "multi_library_individuals": int((ind["n_libraries"] > 1).sum()),
        "library_qc_flagged_libraries": int(libs["library_qc_flag"].sum()),
        "libraries_missing_master_table": int((~libs["has_master_table"]).sum()),
        "in_3202_pedigree": int(ind["in_3202_ped"].sum()),
        "unrelated_individuals": len(unrel),
        "dropped_child_of_panel_parent": sum(v == "child_of_panel_parent" for v in dropped.values()),
        "dropped_full_sibling": sum(v == "full_sibling" for v in dropped.values()),
        "with_hgsvc3_assembly": int(ind["in_hgsvc3"].sum()),
        "with_hprc_r2_assembly": int(ind["in_hprc_r2"].sum()),
        "with_any_assembly": int((ind["in_hgsvc3"] | ind["in_hprc_r2"]).sum()),
        "hgsvc3_cpx_records": len(cx),
        "cxsv_calls_all_libraries": len(calls),
        "cxsv_calls_selected_libraries": len(calls_sel),
        "cxsv_calls_per_genome_median": float(np.median(per_lib)),
        "cxsv_calls_per_genome_p05": float(np.percentile(per_lib, 5)),
        "cxsv_calls_per_genome_p95": float(np.percentile(per_lib, 95)),
        "panel_cxsv_loci": len(loci),
        "panel_cxsv_loci_singleton": int((loci["N_Individuals"] == 1).sum()),
        "panel_cxsv_loci_ge50pct": int((loci["N_Individuals"] >= 792).sum()),
    }
    for s, n in libs.loc[libs["selected"], "stratum"].value_counts().items():
        summary[f"selected_libraries_{s}"] = int(n)
    pd.Series(summary, name="value").rename_axis("statistic").to_csv(out / "summary.tsv", sep="\t")
    print(pd.Series(summary).to_string())


if __name__ == "__main__":
    main()
