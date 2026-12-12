#!/usr/bin/env python
"""CxSV site-frequency spectrum in the unrelated set (frequency track, step 2).

Carrier frequencies are carriers / n among the frequency population
(unrelated individuals whose selected library passed library QC; see
frequency_denominators.tsv). CxSV calls carry no genotype dosage, so these
are carrier frequencies, not allele frequencies.

Inputs  (part_a/frequency/): sites.parquet, site_members.parquet,
        frequency_denominators.tsv; part_a/inventory/{individuals,libraries}.tsv
Outputs (part_a/frequency/spectrum/):
  sfs_counts.tsv             n sites per carrier count, headline vs supplement
  sfs_by_class.tsv           n and fraction of sites per frequency bin, per class
                             and for the headline / supplement / all groups
  platform_projected_sfs.tsv per stratum: expected carrier-count spectrum when
                             the stratum's carriers are projected to m individuals
  platform_bin_summary.tsv   per stratum: projected singleton / rare fractions
  single_platform.tsv        sites whose carriers all come from one platform:
                             observed vs expected under random platform labels,
                             by carrier-count bin and platform
  single_platform_sites.tsv  the single-platform sites with >= 5 carriers
  per_individual_bins.tsv    per individual: sites carried by frequency bin
  per_individual_by_stratum.tsv  mean / median of the above by stratum
  site_platform_flags.tsv    per site with >= 3 carriers: n platforms, the only
                             platform, and p_single = P(all carriers on that
                             platform | random platform labels); flag when
                             p_single < platform_flag_p
  singleton_fragments.tsv    singleton sites sharing >= 1 (or >= 50 %) of their
                             core junctions with a recurrent site's
                             representative junctions (site-rule fragmentation)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis.population.lib import frequency as fq  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib.sites import JunctionIndex  # noqa: E402
from frequency_sites import STRATA, _yaml, population  # noqa: E402

K_BINS = [(3, 4), (5, 9), (10, 14), (15, 74), (75, 10 ** 9)]


def k_label(lo, hi):
    return f">={lo}" if hi >= 10 ** 9 else f"{lo}-{hi}"


def bin_table(sites: pd.DataFrame) -> pd.DataFrame:
    rows = []
    groups = [("class", c, g) for c, g in sites.groupby("cmplx_class")]
    groups += [("group", "headline", sites[sites["headline"]]), ("group", "supplement", sites[~sites["headline"]]),
               ("group", "all", sites)]
    for level, name, g in groups:
        vc = g["freq_bin"].value_counts()
        n = len(g)
        row = {"level": level, "name": name, "headline": bool(g["headline"].iloc[0]) if level == "class" else
               name == "headline", "n_sites": n, "median_carriers": float(g["n_carriers"].median())}
        for b in fq.FREQ_BINS:
            row[f"n_{b}"] = int(vc.get(b, 0))
            row[f"frac_{b}"] = vc.get(b, 0) / n if n else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def single_platform(sites, sizes, min_k):
    """Observed vs expected single-platform sites by carrier-count bin."""
    cols = [f"carriers_{s}" for s in STRATA]
    ss = sites[sites["n_carriers"] >= min_k].copy()
    mat = ss[cols].to_numpy()
    ss["n_platforms"] = (mat > 0).sum(1)
    ss["single_platform"] = ss["n_platforms"] == 1
    ss["only_platform"] = np.where(ss["single_platform"], np.array(STRATA)[mat.argmax(1)], "")
    group_sizes = [sizes[s] for s in STRATA]
    N = sum(group_sizes)
    rows = []
    for lo, hi in K_BINS:
        g = ss[(ss["n_carriers"] >= lo) & (ss["n_carriers"] <= hi)]
        if g.empty:
            continue
        for plat in ("any",) + STRATA:
            if plat == "any":
                exp = sum(fq.prob_single_group(int(k), group_sizes) for k in g["n_carriers"])
                obs = int(g["single_platform"].sum())
            else:
                lc = lambda k: fq.log_choose(N, k)
                exp = sum(np.exp(fq.log_choose(sizes[plat], int(k)) - lc(int(k))) for k in g["n_carriers"])
                obs = int((g["only_platform"] == plat).sum())
            rows.append({"carrier_bin": k_label(lo, hi), "platform": plat, "n_sites": len(g), "observed": obs,
                         "expected": float(exp), "obs_over_exp": obs / exp if exp > 0 else np.nan,
                         "observed_fraction": obs / len(g)})
    lcN = np.array([fq.log_choose(N, int(k)) for k in ss["n_carriers"]])
    ss["p_single"] = [np.exp(fq.log_choose(sizes[p], int(k)) - l) if p else np.nan
                      for p, k, l in zip(ss["only_platform"], ss["n_carriers"], lcN)]
    flagged = ss[ss["single_platform"] & (ss["n_carriers"] >= 5)]
    return pd.DataFrame(rows), flagged, ss


def per_individual(members, sites, ind):
    m = members[members["freq_pop"]].merge(sites[["site_id", "freq_bin", "headline"]], on="site_id")
    m = m.drop_duplicates(["site_id", "individual_id"])
    tab = m.pivot_table(index="individual_id", columns="freq_bin", values="site_id", aggfunc="count", fill_value=0)
    tab = tab.reindex(columns=list(fq.FREQ_BINS), fill_value=0)
    pop = ind[ind["freq_pop"]].set_index("individual_id")
    tab = tab.reindex(pop.index, fill_value=0)
    tab["total"] = tab[list(fq.FREQ_BINS)].sum(1)
    tab["stratum"] = pop["stratum"]
    tab["superpopulation"] = pop["superpopulation"]
    tab["coverage_x"] = pop["coverage_x"]
    rows = []
    for st, g in tab.groupby("stratum"):
        row = {"stratum": st, "n_individuals": len(g), "median_coverage_x": float(g["coverage_x"].median())}
        for b in list(fq.FREQ_BINS) + ["total"]:
            row[f"mean_{b}"] = float(g[b].mean())
            row[f"median_{b}"] = float(g[b].median())
        rows.append(row)
    return tab.reset_index(), pd.DataFrame(rows)


def singleton_fragments(sites, junctions, tol, ins_len_ratio):
    """Do singleton sites share junctions with recurrent (>= 2 carrier) sites?"""
    rec_ids = set(sites.loc[sites["n_carriers"] >= 2, "site_id"])
    jn = junctions.copy()
    jn["svlen"] = jn["svlen"].astype(int)
    index = JunctionIndex(jn[jn["site_id"].isin(rec_ids)].to_dict("records"))
    single = sites[sites["freq_bin"] == "singleton"]
    sj = jn[jn["site_id"].isin(set(single["site_id"]))]
    hit = np.array([index.any_match(j, tol, ins_len_ratio) for j in sj.to_dict("records")])
    frac = pd.Series(hit, index=sj["site_id"].to_numpy()).groupby(level=0).mean()
    single = single.assign(shared_fraction=single["site_id"].map(frac))
    rows = []
    for name, g in (("all", single), ("headline", single[single["headline"]]),
                    ("supplement", single[~single["headline"]])):
        g = g.dropna(subset=["shared_fraction"])
        rows.append({"group": name, "n_singleton_sites": len(g),
                     "frac_any_junction_shared": float((g["shared_fraction"] > 0).mean()),
                     "frac_ge50pct_shared": float((g["shared_fraction"] >= 0.5).mean())})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--track-config", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    tcfg = _yaml(a.track_config)["spectrum"]
    out_dir = Path(cfg["paths"]["out_dir"])
    fdir = out_dir / "frequency"
    dest = fdir / "spectrum"
    dest.mkdir(parents=True, exist_ok=True)
    sites = pd.read_parquet(fdir / "sites.parquet")
    members = pd.read_parquet(fdir / "site_members.parquet")
    den = pd.read_csv(fdir / "frequency_denominators.tsv", sep="\t").set_index("group")["n"]
    ind = population(out_dir)
    n_pop = int(den["all"])
    assert n_pop == int(ind["freq_pop"].sum())
    s = sites[sites["n_carriers"] > 0].copy()
    print(f"{len(s)} sites with carriers among {n_pop} unrelated individuals "
          f"({len(sites) - len(s)} sites carried only by related or QC-flagged individuals)", flush=True)

    # SFS counts
    sfs = (s.assign(group=np.where(s["headline"], "headline", "supplement"))
           .groupby(["group", "n_carriers"]).size().rename("n_sites").reset_index())
    sfs["carrier_freq"] = sfs["n_carriers"] / n_pop
    sfs.to_csv(dest / "sfs_counts.tsv", sep="\t", index=False)
    bins = bin_table(s)
    bins.to_csv(dest / "sfs_by_class.tsv", sep="\t", index=False)
    print(bins[bins["level"] == "group"].to_string(index=False), flush=True)

    # per-platform projected SFS
    m = int(tcfg["projection_n"])
    proj_rows, summ = [], []
    for st in STRATA:
        n_st = int(den[f"stratum:{st}"])
        for grp, g in (("all", s), ("headline", s[s["headline"]]), ("supplement", s[~s["headline"]])):
            k = g[f"carriers_{st}"]
            k = k[k > 0]
            p = fq.project_sfs(k.tolist(), n_st, m)
            for j in range(1, m + 1):
                proj_rows.append({"stratum": st, "group": grp, "n_stratum": n_st, "m": m, "carriers": j,
                                  "expected_sites": p[j]})
            seg = p[1:].sum()
            j = np.arange(m + 1)
            summ.append({"stratum": st, "group": grp, "n_stratum": n_st, "m": m,
                         "sites_in_stratum": int(len(k)), "expected_segregating": seg,
                         "proj_singleton_fraction": p[1] / seg,
                         "proj_lt5pct_fraction": p[(j >= 1) & (j < 0.05 * m)].sum() / seg,
                         "proj_common_fraction": p[j >= 0.05 * m].sum() / seg})
    pd.DataFrame(proj_rows).to_csv(dest / "platform_projected_sfs.tsv", sep="\t", index=False)
    summ = pd.DataFrame(summ)
    summ.to_csv(dest / "platform_bin_summary.tsv", sep="\t", index=False)
    print(summ.to_string(index=False), flush=True)

    # single-platform red flag
    sizes = {st: int(den[f"stratum:{st}"]) for st in STRATA}
    sp, flagged, ss = single_platform(s, sizes, int(tcfg["single_platform_min_carriers"]))
    ss["platform_flag"] = ss["p_single"] < float(tcfg["platform_flag_p"])
    ss[["site_id", "n_carriers", "freq_bin", "headline", "n_platforms", "only_platform", "p_single",
        "platform_flag"]].to_csv(dest / "site_platform_flags.tsv", sep="\t", index=False)
    pf = ss.groupby(["freq_bin", "headline"])["platform_flag"].agg(["size", "sum"]).reset_index()
    pf.columns = ["freq_bin", "headline", "n_sites_ge3_carriers", "n_platform_flagged"]
    pf.to_csv(dest / "platform_flag_summary.tsv", sep="\t", index=False)
    print(pf.to_string(index=False), "\nflagged by platform:",
          ss[ss["platform_flag"]]["only_platform"].value_counts().to_dict(), flush=True)
    sp.to_csv(dest / "single_platform.tsv", sep="\t", index=False)
    flagged[["site_id", "chrom", "start", "end", "cmplx_class", "headline", "n_carriers", "only_platform",
             "sd_fraction", "core_genes", "p_single"]].to_csv(dest / "single_platform_sites.tsv", sep="\t", index=False)
    print(sp[sp["platform"] == "any"].to_string(index=False), flush=True)

    # singleton fragmentation diagnostic
    sc = _yaml(a.track_config)["sites"]
    frag = singleton_fragments(s, pd.read_parquet(fdir / "site_junctions.parquet"), int(sc["tol_bp"]),
                               float(sc["ins_len_ratio"]))
    frag.to_csv(dest / "singleton_fragments.tsv", sep="\t", index=False)
    print(frag.to_string(index=False), flush=True)

    # per individual
    tab, by_st = per_individual(members, sites, ind)
    tab.to_csv(dest / "per_individual_bins.tsv", sep="\t", index=False)
    by_st.to_csv(dest / "per_individual_by_stratum.tsv", sep="\t", index=False)
    print(by_st.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
