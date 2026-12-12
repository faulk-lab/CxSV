#!/usr/bin/env python
"""Superpopulation differentiation of CxSV sites (frequency track, step 3).

Population = unrelated individuals with a QC-pass selected library and a
superpopulation label (the 13 'unknown' individuals are dropped here).

1. Carrier frequency per superpopulation for every site.
2. Private / shared / cosmopolitan counts at EQUAL n: each superpopulation is
   downsampled (without replacement, seeded) to the smallest superpopulation
   size, ``downsample_reps`` times; sites with >= 2 carriers in the downsample
   are classified by how many superpopulations carry them.
3. Per site with carrier frequency >= ``min_freq_test``: binomial GLM
   carrier ~ superpopulation + platform stratum + log(coverage). Likelihood-
   ratio tests for superpopulation (given platform and coverage) and for
   platform (given superpopulation and coverage), plus the unadjusted
   superpopulation chi-square; Benjamini-Hochberg FDR. Superpopulation
   composition differs between ONT 1kGP-1019 and LRSC, so the adjusted test
   is the one reported.
4. G_ST on superpopulation carrier frequencies (equal weights).
5. PCA of carrier profiles (sites >= ``pca_min_freq``) for all platforms and
   within ONT 1kGP-1019 only (one platform: no platform confounding), with the
   share of PC variance explained by superpopulation and by platform (eta^2).

Inputs  part_a/frequency/{sites,site_members}.parquet, inventory tables.
Outputs part_a/frequency/differentiation/: superpop_freq.tsv,
  sharing_downsampled.tsv, private_by_superpop.tsv, site_tests.tsv,
  test_summary.tsv, top_differentiated.tsv, composition.tsv,
  pca_individuals.tsv, pca_variance.tsv, pca_eta2.tsv
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis.population.lib import frequency as fq  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402
from frequency_sites import STRATA, _yaml, population  # noqa: E402


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        from statsmodels.stats.multitest import multipletests
        q[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return q


def carrier_matrix(members, sites, inds):
    """Sparse individuals x sites binary carrier matrix (rows follow ``inds``)."""
    r = {i: k for k, i in enumerate(inds)}
    c = {s: k for k, s in enumerate(sites["site_id"])}
    m = members[members["individual_id"].isin(r) & members["site_id"].isin(c)].drop_duplicates(
        ["site_id", "individual_id"])
    X = sparse.csr_matrix((np.ones(len(m), np.int8), (m["individual_id"].map(r), m["site_id"].map(c))),
                          shape=(len(inds), len(c)))
    return X


def downsample_sharing(X, pops, sp_list, sites, reps, rng):
    n_min = min(int((pops == p).sum()) for p in sp_list)
    idx = {p: np.flatnonzero(pops == p) for p in sp_list}
    bins = sites["freq_bin"].to_numpy()
    grp = np.where(sites["headline"].to_numpy(), "headline", "supplement")
    rows, priv_rows = [], []
    for r in range(reps):
        counts = np.column_stack([np.asarray(X[rng.choice(idx[p], n_min, replace=False)].sum(0)).ravel()
                                  for p in sp_list])
        tot = counts.sum(1)
        npop = (counts > 0).sum(1)
        cls = np.where(npop == 1, "private", np.where(npop == len(sp_list), "cosmopolitan", "shared"))
        ok = tot >= 2
        df = pd.DataFrame({"freq_bin": bins[ok], "group": grp[ok], "sharing": cls[ok]})
        for keys, g in [(("all", "all"), df)] + [((b, "all"), g) for b, g in df.groupby("freq_bin")] + \
                       [(("all", gg), g) for gg, g in df.groupby("group")]:
            vc = g["sharing"].value_counts()
            for s in ("private", "shared", "cosmopolitan"):
                rows.append({"rep": r, "freq_bin": keys[0], "group": keys[1], "sharing": s,
                             "n": int(vc.get(s, 0)), "frac": vc.get(s, 0) / len(g)})
        pv = ok & (npop == 1)
        owner = np.array(sp_list)[counts.argmax(1)]
        for p in sp_list:
            priv_rows.append({"rep": r, "superpopulation": p, "n_private": int((pv & (owner == p)).sum())})
    out = pd.DataFrame(rows).groupby(["freq_bin", "group", "sharing"]).agg(
        n_mean=("n", "mean"), frac_mean=("frac", "mean"), frac_lo=("frac", lambda x: x.quantile(0.025)),
        frac_hi=("frac", lambda x: x.quantile(0.975))).reset_index()
    out["n_per_superpop"] = n_min
    priv = pd.DataFrame(priv_rows).groupby("superpopulation").agg(
        mean=("n_private", "mean"), lo=("n_private", lambda x: x.quantile(0.025)),
        hi=("n_private", lambda x: x.quantile(0.975))).reset_index()
    priv["n_per_superpop"] = n_min
    return out, priv


def glm_tests(y, D_sp, D_pl, cov):
    """LRT p-values (superpop | platform+cov, platform | superpop+cov) for one binary vector."""
    import statsmodels.api as sm
    one = np.ones((len(y), 1))

    def dev(*blocks):
        Xm = np.hstack((one,) + blocks)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return sm.GLM(y, Xm, family=sm.families.Binomial()).fit(method="newton", maxiter=50).deviance

    try:
        full = dev(D_sp, D_pl, cov)
        no_sp = dev(D_pl, cov)
        no_pl = dev(D_sp, cov)
    except Exception:          # perfect separation / non-convergence
        return np.nan, np.nan
    return (stats.chi2.sf(max(no_sp - full, 0), D_sp.shape[1]),
            stats.chi2.sf(max(no_pl - full, 0), D_pl.shape[1]))


def eta2(values, labels):
    df = pd.DataFrame({"v": values, "g": labels})
    tot = ((df["v"] - df["v"].mean()) ** 2).sum()
    between = df.groupby("g")["v"].apply(lambda x: len(x) * (x.mean() - df["v"].mean()) ** 2).sum()
    return between / tot if tot > 0 else np.nan


def pca(X, n_pc=10):
    A = X.toarray().astype(float)
    A -= A.mean(0)
    sd = A.std(0)
    A = A[:, sd > 0] / sd[sd > 0]
    U, S, _ = np.linalg.svd(A, full_matrices=False)
    var = S ** 2 / (S ** 2).sum()
    return U[:, :n_pc] * S[:n_pc], var[:n_pc], A.shape[1]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--track-config", required=True)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    t = _yaml(a.track_config)
    dc, spc = t["differentiation"], t["spectrum"]
    out_dir = Path(cfg["paths"]["out_dir"])
    fdir = out_dir / "frequency"
    dest = fdir / "differentiation"
    dest.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(int(dc["seed"]))
    sp_list = list(dc["superpops"])

    sites = pd.read_parquet(fdir / "sites.parquet")
    members = pd.read_parquet(fdir / "site_members.parquet")
    ind = population(out_dir)
    popn = ind[ind["freq_pop"] & ind["superpopulation"].isin(sp_list)].sort_values("individual_id")
    inds = popn["individual_id"].tolist()
    pops = popn["superpopulation"].to_numpy()
    plat = popn["stratum"].to_numpy()
    pd.crosstab(popn["superpopulation"], popn["stratum"]).reset_index().to_csv(dest / "composition.tsv", sep="\t",
                                                                               index=False)
    s = sites[sites["n_carriers"] > 0].reset_index(drop=True)
    X = carrier_matrix(members, s, inds)
    n_sp = {p: int((pops == p).sum()) for p in sp_list}
    print(f"{len(inds)} individuals with superpopulation labels; {n_sp}; {X.shape[1]} sites", flush=True)

    # 1. superpopulation carrier frequencies + G_ST
    cnt = np.column_stack([np.asarray(X[pops == p].sum(0)).ravel() for p in sp_list])
    freq = cnt / np.array([n_sp[p] for p in sp_list])
    sf = s[["site_id", "chrom", "start", "end", "cmplx_class", "headline", "n_carriers", "carrier_freq",
            "freq_bin", "core_genes", "sd_fraction"]].copy()
    for k, p in enumerate(sp_list):
        sf[f"n_{p}"] = cnt[:, k]
        sf[f"freq_{p}"] = freq[:, k]
    sf["gst"] = [fq.carrier_gst(r) for r in freq]
    sf["n_superpops"] = (cnt > 0).sum(1)
    sf.to_csv(dest / "superpop_freq.tsv", sep="\t", index=False)

    # 2. equal-n sharing
    share, priv = downsample_sharing(X, pops, sp_list, s, int(dc["downsample_reps"]), rng)
    share.to_csv(dest / "sharing_downsampled.tsv", sep="\t", index=False)
    priv.to_csv(dest / "private_by_superpop.tsv", sep="\t", index=False)
    print(share[(share["group"] == "all")].to_string(index=False), flush=True)

    # 3. per-site tests (platform-adjusted)
    D_sp = pd.get_dummies(pd.Categorical(pops, categories=sp_list), drop_first=True).to_numpy(float)
    D_pl = pd.get_dummies(pd.Categorical(plat, categories=list(STRATA)), drop_first=True).to_numpy(float)
    D_pl = D_pl[:, D_pl.sum(0) > 0]
    cov = np.log(popn["coverage_x"].to_numpy(float))[:, None]
    cov = (cov - cov.mean()) / cov.std()
    test_idx = np.flatnonzero(s["carrier_freq"].to_numpy() >= float(dc["min_freq_test"]))
    Xc = X.tocsc()
    rows = []
    for k in test_idx:
        y = Xc[:, k].toarray().ravel().astype(float)
        p_sp, p_pl = glm_tests(y, D_sp, D_pl, cov)
        tab = np.array([[cnt[k, j], n_sp[p] - cnt[k, j]] for j, p in enumerate(sp_list)])
        chi_p = stats.chi2_contingency(tab)[1] if tab[:, 0].sum() > 0 else np.nan
        rows.append({"site_id": s.at[k, "site_id"], "p_superpop_adj": p_sp, "p_platform_adj": p_pl,
                     "p_superpop_unadj": chi_p})
    tests = pd.DataFrame(rows)
    for col in ("p_superpop_adj", "p_platform_adj", "p_superpop_unadj"):
        tests["q_" + col[2:]] = bh(tests[col])
    tests = tests.merge(sf, on="site_id")
    tests.to_csv(dest / "site_tests.tsv", sep="\t", index=False)
    fdr = float(dc["fdr"])
    summ = []
    for b, g in [("all_tested", tests)] + list(tests.groupby("freq_bin")):
        summ.append({"freq_bin": b, "n_tested": len(g), "n_fit_failed": int(g["p_superpop_adj"].isna().sum()),
                     "n_superpop_unadj": int((g["q_superpop_unadj"] < fdr).sum()),
                     "n_superpop_adj": int((g["q_superpop_adj"] < fdr).sum()),
                     "n_platform_adj": int((g["q_platform_adj"] < fdr).sum()),
                     "frac_superpop_adj": float((g["q_superpop_adj"] < fdr).mean()),
                     "frac_platform_adj": float((g["q_platform_adj"] < fdr).mean()),
                     "median_gst": float(g["gst"].median())})
    summ = pd.DataFrame(summ)
    summ.to_csv(dest / "test_summary.tsv", sep="\t", index=False)
    print(summ.to_string(index=False), flush=True)
    top = (tests[(tests["q_superpop_adj"] < fdr) & (tests["carrier_freq"] >= spc["low_max"])]
           .sort_values(["gst", "site_id"], ascending=[False, True]).head(int(dc["top_n"])))
    top.to_csv(dest / "top_differentiated.tsv", sep="\t", index=False)

    # 5. PCA of carrier profiles
    keep = np.flatnonzero(s["carrier_freq"].to_numpy() >= float(dc["pca_min_freq"]))
    pcs_rows, var_rows, eta_rows = [], [], []
    for scope, mask in (("all_platforms", np.ones(len(inds), bool)), ("ONT_1kGP_1019", plat == "ONT_1kGP_1019")):
        pcs, var, n_used = pca(X[mask][:, keep])
        for i, (iid, p, pl) in enumerate(zip(np.array(inds)[mask], pops[mask], plat[mask])):
            pcs_rows.append({"scope": scope, "individual_id": iid, "superpopulation": p, "stratum": pl,
                             **{f"PC{j + 1}": pcs[i, j] for j in range(pcs.shape[1])}})
        for j, v in enumerate(var):
            var_rows.append({"scope": scope, "pc": j + 1, "var_explained": v, "n_sites": n_used,
                             "n_individuals": int(mask.sum())})
            eta_rows.append({"scope": scope, "pc": j + 1, "eta2_superpop": eta2(pcs[:, j], pops[mask]),
                             "eta2_platform": eta2(pcs[:, j], plat[mask]) if scope == "all_platforms" else np.nan})
    pd.DataFrame(pcs_rows).to_csv(dest / "pca_individuals.tsv", sep="\t", index=False)
    pd.DataFrame(var_rows).to_csv(dest / "pca_variance.tsv", sep="\t", index=False)
    eta = pd.DataFrame(eta_rows)
    eta.to_csv(dest / "pca_eta2.tsv", sep="\t", index=False)
    print(eta[eta["pc"] <= 4].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
