#!/usr/bin/env python
"""Build CxSV population sites from the frozen HC catalog (frequency track, step 1).

Clusters the HC calls of the SELECTED library of every individual into
population sites with the PI site rule (lib.frequency.cluster_cxsv_sites:
>= 75 % of linked-core junctions matched within 500 bp, type-aware, symmetric
on leader and member; CN-supported classes without core junctions by 50 %
reciprocal span overlap and the same class), then counts carriers among the
unrelated individuals whose selected library passed library QC.

Inputs  (config paths.out_dir = part_a/):
  hc/hc_calls.parquet, hc/hc_core_junctions.parquet (sha256-checked against
  hc/hc_freeze.json), inventory/individuals.tsv, reference .fai.
Outputs (part_a/frequency/):
  sites.parquet          one row per site: representative coordinates/class,
                         carrier counts (all selected, unrelated, per stratum,
                         per superpopulation), carrier frequency, members list
  site_members.parquet   one row per member call (site_id, call key, individual,
                         stratum, superpopulation, unrelated, match fraction)
  site_junctions.parquet the representative (leader) linked-core junctions
  site_carriers.tsv      site_id, coordinates, class, carrier individuals
  frequency_denominators.tsv  n individuals per group used as denominators
  site_sensitivity.tsv   n sites / singleton fraction for the tolerance x
                         fraction grid (with --sensitivity)
"""
from __future__ import annotations

import argparse
import json
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import frequency as fq  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402

STRATA = ("ONT_1kGP_1019", "ONT_LRSC_R10", "ONT_LRSC_R9", "PacBio_HiFi")
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
JCOLS = ["chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen"]


def contig_order(fai):
    with open(fai) as fh:
        return {line.split("\t")[0]: i for i, line in enumerate(fh)}


def verify_freeze(hc_dir: Path):
    freeze = json.loads((hc_dir / "hc_freeze.json").read_text())
    for name in ("hc_calls.parquet", "hc_core_junctions.parquet"):
        got = popcfg.sha256_file(hc_dir / name)
        if got != freeze["files"][name]:
            raise SystemExit(f"{name}: sha256 {got} != frozen {freeze['files'][name]}")
    return freeze


def load_calls(out_dir: Path):
    """Selected HC calls as clustering records, plus the call table."""
    hc = pd.read_parquet(out_dir / "hc" / "hc_calls.parquet")
    hc = hc[hc["selected"]].copy()
    hc["call_key"] = hc["cohort"] + "|" + hc["sample_id"] + "|" + hc["locus_id"]
    jn = pd.read_parquet(out_dir / "hc" / "hc_core_junctions.parquet")
    jn["call_key"] = jn["cohort"] + "|" + jn["sample_id"] + "|" + jn["locus_id"]
    jn = jn[jn["call_key"].isin(set(hc["call_key"]))].sort_values(["call_key", "k"])
    jn["svlen"] = pd.to_numeric(jn["svlen"], errors="coerce").fillna(0).astype(int)
    by_call = {k: g[JCOLS].to_dict("records") for k, g in jn.groupby("call_key", sort=False)}
    nojunc = hc["core_size"].eq(0)
    hc["site_start"] = hc["core_start"].where(~nojunc, hc["Start"])
    hc["site_end"] = hc["core_end"].where(~nojunc, hc["End"])
    calls = [{"call_key": r.call_key, "individual_id": r.individual_id, "chrom": r.Chr,
              "start": int(r.site_start), "end": int(r.site_end), "cls": r.Cmplx_Class,
              "junctions": by_call.get(r.call_key, [])}
             for r in hc[["call_key", "individual_id", "Chr", "site_start", "site_end", "Cmplx_Class"]].itertuples()]
    return calls, hc.set_index("call_key")


def population(out_dir: Path):
    """Individuals table with the frequency population flag (unrelated and selected library QC-pass)."""
    ind = pd.read_csv(out_dir / "inventory" / "individuals.tsv", sep="\t")
    lib = pd.read_csv(out_dir / "inventory" / "libraries.tsv", sep="\t")
    sel = lib[lib["selected"]][["individual_id", "stratum", "library_qc_flag", "coverage_x"]]
    ind = ind.merge(sel, on="individual_id", how="left")
    ind["freq_pop"] = ind["unrelated"].astype(bool) & ~ind["library_qc_flag"].fillna(True).astype(bool)
    return ind


def run_clustering(calls, params, order):
    return fq.cluster_cxsv_sites(calls, tol=params["tol"], min_fraction=params["min_fraction"],
                                 ins_len_ratio=params["ins_len_ratio"], span_overlap=params["span_overlap"],
                                 span_classes=frozenset(params["span_classes"]), order=order)


def summarise_sites(raw_sites, hc, ind, headline, order):
    """Site table, member table and representative junctions from clustering output."""
    ind_i = ind.set_index("individual_id")
    pop = set(ind_i.index[ind_i["freq_pop"]])
    n_pop = len(pop)
    recs, mem_rows, jrows = [], [], []
    for s in raw_sites:
        keys = [c["call_key"] for c, _ in s["members"]]
        sub = hc.loc[keys]
        L = s["leader"]
        cls = fq.modal(sub["Cmplx_Class"].tolist(), prefer=L["cls"])
        inds = sorted(set(sub["individual_id"]))
        u = [i for i in inds if i in pop]
        rec = {"chrom": L["chrom"], "start": fq.lower_median(sub["site_start"].tolist()),
               "end": fq.lower_median(sub["site_end"].tolist()),
               "leader_call": L["call_key"], "leader_individual": L["individual_id"], "mode": s["mode"],
               "cmplx_class": cls, "class_consistency": float((sub["Cmplx_Class"] == cls).mean()),
               "headline": cls in headline, "n_calls": len(keys), "n_carriers_all": len(inds),
               "n_carriers": len(u), "carrier_freq": len(u) / n_pop,
               "freq_bin": fq.freq_bin(len(u), n_pop),
               "n_core_junctions": len(L["junctions"]), "core_types": hc.at[L["call_key"], "core_types"],
               "core_inter": bool(hc.at[L["call_key"], "core_inter"]),
               "sd_fraction": float(sub["stratum_sd"].mean()), "tr_fraction": float(sub["stratum_tr"].mean()),
               "subtelomeric": bool(hc.at[L["call_key"], "subtelomeric"]),
               "core_genes": hc.at[L["call_key"], "core_genes"],
               "core_exonic": bool(hc.at[L["call_key"], "core_exonic"]),
               "min_member_fraction": float(min(f for _, f in s["members"])),
               "carriers_unrelated": ",".join(u), "carriers_all": ",".join(inds), "members": keys}
        st = ind_i.loc[u, "stratum"].value_counts() if u else pd.Series(dtype=int)
        sp = ind_i.loc[u, "superpopulation"].value_counts() if u else pd.Series(dtype=int)
        for x in STRATA:
            rec[f"carriers_{x}"] = int(st.get(x, 0))
        for x in SUPERPOPS:
            rec[f"carriers_{x}"] = int(sp.get(x, 0))
        recs.append((rec, s))
    recs.sort(key=lambda t: (order.get(t[0]["chrom"], 1 << 30), t[0]["start"], t[0]["end"], t[0]["leader_call"]))
    rows = []
    for i, (rec, s) in enumerate(recs, 1):
        sid = f"cxs{i:06d}"
        rec = {"site_id": sid, **rec}
        rec["span_bp"] = rec["end"] - rec["start"]
        rows.append(rec)
        for c, f in s["members"]:
            ii = ind_i.loc[c["individual_id"]]
            mem_rows.append({"site_id": sid, "call_key": c["call_key"], "individual_id": c["individual_id"],
                             "stratum": hc.at[c["call_key"], "stratum"], "superpopulation": ii["superpopulation"],
                             "freq_pop": c["individual_id"] in pop, "match_fraction": f,
                             "cmplx_class": c["cls"]})
        for k, j in enumerate(s["leader"]["junctions"]):
            jrows.append({"site_id": sid, "k": k, **j})
    return pd.DataFrame(rows), pd.DataFrame(mem_rows), pd.DataFrame(jrows)


_SHARED = {}   # set before the (fork) worker pool starts; avoids pickling 256k calls per job


def sensitivity_row(params):
    calls, order, hc_cls, pop, n_pop, headline = (_SHARED[k] for k in
                                                   ("calls", "order", "hc_cls", "pop", "n_pop", "headline"))
    sites = run_clustering(calls, params, order)
    n_unrel, n_single, n_common, h_unrel, h_single = 0, 0, 0, 0, 0
    for s in sites:
        inds = {c["individual_id"] for c, _ in s["members"]} & pop
        if not inds:
            continue
        cls = fq.modal([hc_cls[c["call_key"]] for c, _ in s["members"]], prefer=s["leader"]["cls"])
        b = fq.freq_bin(len(inds), n_pop)
        n_unrel += 1
        n_single += b == "singleton"
        n_common += b == "common"
        if cls in headline:
            h_unrel += 1
            h_single += b == "singleton"
    return {"tol_bp": params["tol"], "min_fraction": params["min_fraction"], "n_sites": len(sites),
            "n_sites_unrelated": n_unrel, "singleton_fraction": n_single / n_unrel,
            "common_fraction": n_common / n_unrel, "n_headline_sites_unrelated": h_unrel,
            "headline_singleton_fraction": h_single / h_unrel if h_unrel else float("nan")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--track-config", required=True, help="analysis/population/config/frequency.yaml")
    ap.add_argument("--sensitivity", action="store_true", help="also run the tolerance x fraction grid")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    tcfg = _yaml(a.track_config)
    out_dir = Path(cfg["paths"]["out_dir"])
    dest = out_dir / "frequency"
    dest.mkdir(parents=True, exist_ok=True)
    freeze = verify_freeze(out_dir / "hc")
    print(f"hc freeze {freeze['hc_version']} verified", flush=True)
    order = contig_order(cfg["paths"]["reference_fai"])
    headline = set(cfg["classes"]["headline"])
    sp = tcfg["sites"]
    params = {"tol": sp["tol_bp"], "min_fraction": sp["min_fraction"], "ins_len_ratio": sp["ins_len_ratio"],
              "span_overlap": sp["span_overlap"], "span_classes": cfg["tiers"]["cn_supported_classes"]}
    calls, hc = load_calls(out_dir)
    ind = population(out_dir)
    print(f"{len(calls)} selected HC calls; frequency population {int(ind['freq_pop'].sum())}", flush=True)

    raw = run_clustering(calls, params, order)
    sites, members, junctions = summarise_sites(raw, hc, ind, headline, order)
    sites.to_parquet(dest / "sites.parquet", index=False)
    members.to_parquet(dest / "site_members.parquet", index=False)
    junctions.to_parquet(dest / "site_junctions.parquet", index=False)
    sites[["site_id", "chrom", "start", "end", "cmplx_class", "headline", "n_carriers_all", "n_carriers",
           "carrier_freq", "freq_bin", "carriers_all"]].to_csv(dest / "site_carriers.tsv", sep="\t", index=False)
    popn = ind[ind["freq_pop"]]
    den = [{"group": "all", "n": len(popn)}]
    den += [{"group": f"stratum:{k}", "n": int(v)} for k, v in popn["stratum"].value_counts().sort_index().items()]
    den += [{"group": f"superpopulation:{k}", "n": int(v)}
            for k, v in popn["superpopulation"].value_counts().sort_index().items()]
    den += [{"group": "excluded:unrelated_library_qc_flag",
             "n": int((ind["unrelated"].astype(bool) & ind["library_qc_flag"].fillna(True).astype(bool)).sum())}]
    pd.DataFrame(den).to_csv(dest / "frequency_denominators.tsv", sep="\t", index=False)
    print(f"{len(sites)} sites; {int((sites['n_carriers'] > 0).sum())} with unrelated carriers", flush=True)

    if a.sensitivity:
        pop = set(popn["individual_id"])
        hc_cls = hc["Cmplx_Class"].to_dict()
        grid = [dict(params, tol=t, min_fraction=f) for t in sp["sensitivity_tol_bp"]
                for f in sp["sensitivity_fraction"]]
        _SHARED.update(calls=calls, order=order, hc_cls=hc_cls, pop=pop, n_pop=len(pop), headline=headline)
        ctx = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=a.workers, mp_context=ctx) as ex:
            rows = list(ex.map(sensitivity_row, grid))
        pd.DataFrame(rows).to_csv(dest / "site_sensitivity.tsv", sep="\t", index=False)
        print(pd.DataFrame(rows).to_string(index=False), flush=True)


def _yaml(path):
    import yaml
    with open(path) as fh:
        return yaml.safe_load(fh)


if __name__ == "__main__":
    main()
