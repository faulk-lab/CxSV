#!/usr/bin/env python
"""Functional constraint of CxSV sites by frequency (frequency track, step 5).

For each site with >= 1 unrelated carrier, does the representative core span
[start, end) overlap (a) any exon, (b) any gene, (c) a gene in the first LOEUF
decile, (d) a ClinGen haploinsufficiency or triplosensitivity score-3 gene,
(e) an OMIM-disease gene (HPO gene-to-phenotype rows with an OMIM disease id)?

Null: each site's span is placed at random on the same chromosome (length
preserved) with both ends inside the callable mask (bases callable in >= 50 %
of selected QC-pass libraries, minus satellites), ``n_permutations`` times.
Two schemes: 'callable' (whole mask) and 'callable_sd' (sites whose members
are mostly SD-anchored are placed in SD-masked sequence, the rest outside
SDs). Only sites whose own two ends lie in the mask enter (counted).

Per frequency bin x group (all / headline / supplement) and feature:
observed fraction, mean permuted fraction, O/E with the permutation 95 %
interval (O / 97.5th and 2.5th percentiles of the permuted count), and an
empirical two-sided p. Purifying-selection tests: (i) per-site logistic
trend on log10 carrier frequency with the permutation probability as offset
(constraint_trend_glm.tsv); (ii) O/E(rare: singleton+rare)
over O/E(common) with a site Poisson bootstrap (per-site expected probabilities from
the permutations), and the same for singleton vs common.

Sensitivity subset 'assembly_supported': sites with >= 1 member call
supported by its individual's assembly (validation/call_support.parquet),
to check that frequency-dependent precision does not drive the trend; the
support rate by frequency bin is written to assembly_support_by_bin.tsv.

Inputs  part_a/frequency/sites.parquet, frequency/constraint/callable_mask.bed,
        part_a/validation/call_support.parquet,
        resources (exons, genes, repeats, segdup, scoring/*), .fai
Outputs part_a/frequency/constraint/: constraint_obs_exp.tsv,
        constraint_trend.tsv, constraint_trend_glm.tsv, assembly_support_by_bin.tsv,
        site_features.tsv.gz, feature_sets.tsv,
        permutation_log.tsv
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from analysis.population.lib import frequency as fq  # noqa: E402
from analysis.population.lib import popcfg  # noqa: E402
from frequency_sites import _yaml  # noqa: E402

FEATURES = ("exon", "gene", "loeuf_d1", "clingen_ds", "omim")
FEATURE_LABEL = {"exon": "exon", "gene": "gene body", "loeuf_d1": "LOEUF first decile gene",
                 "clingen_ds": "ClinGen HI/TS score 3 gene", "omim": "OMIM disease gene"}
BIN_GROUPS = {"singleton": ["singleton"], "rare": ["rare"], "low": ["low"], "common": ["common"],
              "singleton+rare": ["singleton", "rare"]}


def gene_extents(exon_bed):
    """{symbol: [(chrom, start, end)]}: per symbol and contig, first exon start to last exon end."""
    ext = {}
    with open(exon_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            for name in f[3].split(","):
                k = (name, f[0])
                s, e = int(f[1]), int(f[2])
                ext[k] = (min(ext[k][0], s), max(ext[k][1], e)) if k in ext else (s, e)
    out = defaultdict(list)
    for (name, c), (s, e) in ext.items():
        out[name].append((c, s, e))
    return out


def feature_sets(res: Path, cc: dict):
    """MergedIntervals per feature and a table of how many genes each set holds."""
    ext = gene_extents(res / "exons.filtered.bed")
    con = pd.read_csv(res / "scoring" / "gnomad_constraint.tsv", sep="\t").dropna(subset=["loeuf"])
    con = con.drop_duplicates("gene_symbol")
    con["decile"] = np.ceil(con["loeuf"].rank(method="first") / len(con) * 10).astype(int)
    loeuf = set(con.loc[con["decile"] == int(cc["loeuf_decile"]), "gene_symbol"])
    cg = pd.read_csv(res / "scoring" / "clingen_dosage.tsv", sep="\t")
    scores = set(int(x) for x in cc["clingen_scores"])
    hi = pd.to_numeric(cg["hi_score"], errors="coerce")
    ts = pd.to_numeric(cg["ts_score"], errors="coerce")
    clingen = set(cg.loc[hi.isin(scores) | ts.isin(scores), "gene_symbol"])
    hpo = pd.read_csv(res / "scoring" / "hpo_genes_to_phenotype.txt", sep="\t", usecols=["gene_symbol", "disease_id"])
    omim = set(hpo.loc[hpo["disease_id"].astype(str).str.startswith("OMIM:"), "gene_symbol"])
    sets = {"exon": fq.MergedIntervals.from_bed(res / "exons.filtered.bed"),
            "gene": fq.MergedIntervals.from_bed(res / "genes.final.bed")}
    info = []
    for name, genes in (("loeuf_d1", loeuf), ("clingen_ds", clingen), ("omim", omim)):
        rows = [r for g in genes for r in ext.get(g, [])]
        sets[name] = fq.MergedIntervals(rows)
        info.append({"feature": name, "n_genes_in_set": len(genes), "n_genes_with_coordinates":
                     sum(g in ext for g in genes), "bp": sets[name].total_bp()})
    for name in ("exon", "gene"):
        info.append({"feature": name, "n_genes_in_set": np.nan, "n_genes_with_coordinates": np.nan,
                     "bp": sets[name].total_bp()})
    return sets, pd.DataFrame(info)


def read_bed3(path, name_filter=None):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if name_filter is None or (len(f) > 3 and f[3] in name_filter):
                rows.append((f[0], int(f[1]), int(f[2])))
    return fq.MergedIntervals(rows)


def observed(sites, sets):
    out = {}
    for f, iv in sets.items():
        v = np.zeros(len(sites), bool)
        for c, idx in sites.groupby("chrom").indices.items():
            v[idx] = iv.overlaps(c, sites["start"].to_numpy()[idx], sites["end"].to_numpy()[idx])
        out[f] = v
    return out


def permute(sites, sets, masks_for, contig_len, n_perm, max_tries, rng, batch=50):
    """Per-site overlap probability and per-permutation overlap indicators summed by
    caller-defined site groups. Returns (p_site {feature: array}, perm {feature: (n_perm, n_sites) bool
    packed per batch} as counts per site group via callback)."""
    n = len(sites)
    hits = {f: np.zeros(n, np.int32) for f in sets}
    perm_mat = {f: np.zeros((n_perm, n), bool) for f in sets}
    placers = {}
    n_fallback = 0
    for (c, mkey), idx in sites.groupby(["chrom", "_mask"]).indices.items():
        mask = masks_for[mkey]
        if c not in mask.s:                           # no masked sequence of this kind on this contig
            mask = masks_for["callable"]
        pl = placers.setdefault((c, mkey), fq.SpanPlacer(mask, contig_len, max_tries))
        spans = np.maximum(sites["span_bp"].to_numpy()[idx], 0)
        for b0 in range(0, n_perm, batch):
            B = min(batch, n_perm - b0)
            starts = pl.place(c, np.tile(spans, B), rng)
            ends = starts + np.tile(spans, B)
            for f, iv in sets.items():
                ov = iv.overlaps(c, starts, ends).reshape(B, len(idx))
                perm_mat[f][b0:b0 + B, idx] = ov
                hits[f][idx] += ov.sum(0)
    n_fallback = sum(p.n_fallback for p in placers.values())
    return {f: hits[f] / n_perm for f in sets}, perm_mat, n_fallback


def poisson_boot_oe(O, P, n_boot, rng, chunk=100):
    """Poisson-bootstrap replicates of sum(O)/sum(P) per column (sites x features)."""
    out = []
    for b0 in range(0, n_boot, chunk):
        W = rng.poisson(1.0, size=(min(chunk, n_boot - b0), len(O))).astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            out.append((W @ O) / (W @ P))
    return np.vstack(out)


def summarise(sites, obs, p_site, perm_mat, scheme, n_boot, rng, subset="all"):
    rows, trend = [], []
    groups = {"all": np.ones(len(sites), bool), "headline": sites["headline"].to_numpy(),
              "supplement": ~sites["headline"].to_numpy()}
    fb = sites["freq_bin"].to_numpy()
    for gname, gmask in groups.items():
        for bname, bins in BIN_GROUPS.items():
            m = gmask & np.isin(fb, bins)
            if m.sum() == 0:
                continue
            for f in obs:
                o = int(obs[f][m].sum())
                pc = perm_mat[f][:, m].sum(1)
                e = float(pc.mean())
                lo, hi = np.percentile(pc, [2.5, 97.5])
                p_emp = (min((pc >= o).sum(), (pc <= o).sum()) * 2 + 1) / (len(pc) + 1)
                rows.append({"subset": subset, "scheme": scheme, "group": gname, "freq_bin": bname, "feature": f,
                             "n_sites": int(m.sum()), "observed": o, "observed_frac": o / m.sum(),
                             "expected_frac": e / m.sum(), "obs_exp": o / e if e > 0 else np.nan,
                             "obs_exp_lo": o / hi if hi > 0 else np.nan, "obs_exp_hi": o / lo if lo > 0 else np.nan,
                             "p_perm": min(p_emp, 1.0)})
        # purifying-selection contrasts with a site bootstrap
        for low_name in ("singleton+rare", "singleton"):
            a = gmask & np.isin(fb, BIN_GROUPS[low_name])
            b = gmask & (fb == "common")
            if a.sum() < 10 or b.sum() < 10:
                continue
            feats = list(obs)
            O = np.column_stack([obs[f] for f in feats]).astype(float)
            P = np.column_stack([p_site[f] for f in feats])
            bs_a, bs_b = poisson_boot_oe(O[a], P[a], n_boot, rng), poisson_boot_oe(O[b], P[b], n_boot, rng)
            for k, f in enumerate(feats):
                oe_a = O[a, k].sum() / P[a, k].sum() if P[a, k].sum() > 0 else np.nan
                oe_b = O[b, k].sum() / P[b, k].sum() if P[b, k].sum() > 0 else np.nan
                bs = bs_a[:, k] / bs_b[:, k]
                bs = bs[np.isfinite(bs)]
                trend.append({"subset": subset, "scheme": scheme, "group": gname, "contrast": f"{low_name}_vs_common", "feature": f,
                              "n_low": int(a.sum()), "n_common": int(b.sum()), "oe_low": oe_a, "oe_common": oe_b,
                              "ratio_of_oe": oe_a / oe_b if oe_b else np.nan,
                              "ci_lo": np.percentile(bs, 2.5) if len(bs) else np.nan,
                              "ci_hi": np.percentile(bs, 97.5) if len(bs) else np.nan,
                              "p_boot": min(1.0, 2 * min((bs <= 1).mean(), (bs >= 1).mean()) + 1 / (len(bs) + 1))
                              if len(bs) else np.nan})
    return pd.DataFrame(rows), pd.DataFrame(trend)


def glm_trend(sites, obs, p_site, scheme, n_perm, subset="all"):
    """Per-site logistic trend: logit P(overlap_i) = logit(p_i) + a + b * log10(n carriers_i).

    p_i (the site's permutation overlap probability, clipped to [0.5/n_perm,
    1 - 0.5/n_perm]) is an offset, so span and callability are absorbed;
    exp(a) is the odds ratio vs the null for a singleton (log10 1 = 0) and b
    the change per 10-fold carrier frequency; b < 0 means rarer sites
    overlap the feature more than expected relative to commoner ones
    (purifying selection)."""
    import statsmodels.api as sm
    rows = []
    x = np.log10(sites["n_carriers"].to_numpy())
    groups = {"all": np.ones(len(sites), bool), "headline": sites["headline"].to_numpy(),
              "supplement": ~sites["headline"].to_numpy()}
    for gname, m in groups.items():
        for f in obs:
            p = np.clip(p_site[f][m], 0.5 / n_perm, 1 - 0.5 / n_perm)
            y = obs[f][m].astype(float)
            X = sm.add_constant(x[m])
            try:
                fit = sm.GLM(y, X, family=sm.families.Binomial(), offset=np.log(p / (1 - p))).fit()
                b, se, pv = fit.params[1], fit.bse[1], fit.pvalues[1]
                a = fit.params[0]
            except Exception:
                a = b = se = pv = np.nan
            rows.append({"subset": subset, "scheme": scheme, "group": gname, "feature": f, "n_sites": int(m.sum()),
                         "odds_ratio_singleton_vs_null": float(np.exp(a)), "beta_per_log10_freq": b, "se": se,
                         "ci_lo": b - 1.96 * se, "ci_hi": b + 1.96 * se, "p": pv})
    return pd.DataFrame(rows)


def assembly_support(out_dir: Path, fdir: Path, sites: pd.DataFrame, tol: int):
    """Assembly-supported site ids and the support rate by frequency bin.

    A member call is assessable when its individual has assembly truth
    (validation/call_support.parquet, tolerance ``tol``); a site is
    assembly-supported when >= 1 assessable member call is supported."""
    cs = pd.read_parquet(out_dir / "validation" / "call_support.parquet")
    cs = cs[cs["tol"] == tol]
    cs["call_key"] = cs["cohort"] + "|" + cs["sample_id"] + "|" + cs["locus_id"]
    mem = pd.read_parquet(fdir / "site_members.parquet", columns=["site_id", "call_key"])
    m = mem.merge(cs[["call_key", "supported"]], on="call_key")
    m = m.merge(sites[["site_id", "freq_bin", "headline"]], on="site_id")
    per_site = m.groupby("site_id")["supported"].any()
    rows = []
    for (b, h), g in m.groupby(["freq_bin", "headline"]):
        ps = g.groupby("site_id")["supported"].any()
        rows.append({"freq_bin": b, "headline": h, "assessable_calls": len(g),
                     "call_support_rate": float(g["supported"].mean()), "assessable_sites": len(ps),
                     "site_support_rate": float(ps.mean())})
    for b, g in m.groupby("freq_bin"):
        ps = g.groupby("site_id")["supported"].any()
        rows.append({"freq_bin": b, "headline": "all", "assessable_calls": len(g),
                     "call_support_rate": float(g["supported"].mean()), "assessable_sites": len(ps),
                     "site_support_rate": float(ps.mean())})
    return set(per_site.index[per_site]), pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--track-config", required=True)
    ap.add_argument("--n-permutations", type=int, default=None, help="override (testing)")
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    cc = _yaml(a.track_config)["constraint"]
    n_perm = a.n_permutations or int(cc["n_permutations"])
    rng = np.random.default_rng(int(cc["seed"]))
    out_dir = Path(cfg["paths"]["out_dir"])
    fdir = out_dir / "frequency"
    dest = fdir / "constraint"
    res = Path(cfg["paths"]["resources_dir"])
    contig_len = {}
    with open(cfg["paths"]["reference_fai"]) as fh:
        for line in fh:
            f = line.split("\t")
            contig_len[f[0]] = int(f[1])

    sets, info = feature_sets(res, cc)
    info.to_csv(dest / "feature_sets.tsv", sep="\t", index=False)
    callable_ = read_bed3(dest / "callable_mask.bed")
    sat = read_bed3(res / "repeats.final.bed", {"Satellite"})
    sd = read_bed3(res / "segdup.final.bed")
    mask = callable_.subtract(sat)
    masks = {"callable": mask, "sd": mask.intersect(sd), "nonsd": mask.subtract(sd)}

    sites = pd.read_parquet(fdir / "sites.parquet")
    sites = sites[sites["n_carriers"] > 0].reset_index(drop=True)
    sites["end"] = np.maximum(sites["end"], sites["start"] + 1)
    sites["span_bp"] = sites["end"] - sites["start"]
    n0 = len(sites)
    ok = np.zeros(n0, bool)
    for c, idx in sites.groupby("chrom").indices.items():
        ok[idx] = (mask.contains(c, sites["start"].to_numpy()[idx])
                   & mask.contains(c, sites["end"].to_numpy()[idx] - 1))
    in_call = np.zeros(n0, bool)
    in_sat = np.zeros(n0, bool)
    for c, idx in sites.groupby("chrom").indices.items():
        st_, en_ = sites["start"].to_numpy()[idx], sites["end"].to_numpy()[idx] - 1
        in_call[idx] = callable_.contains(c, st_) & callable_.contains(c, en_)
        in_sat[idx] = sat.contains(c, st_) | sat.contains(c, en_)
    log = [{"item": "sites_with_unrelated_carriers", "value": n0},
           {"item": "excluded_end_not_callable", "value": int((~in_call).sum())},
           {"item": "excluded_end_in_satellite_only", "value": int((in_call & in_sat).sum())},
           {"item": "sites_ends_in_mask", "value": int(ok.sum())},
           {"item": "mask_bp", "value": mask.total_bp()}, {"item": "mask_sd_bp", "value": masks["sd"].total_bp()},
           {"item": "n_permutations", "value": n_perm}]
    sites = sites[ok].reset_index(drop=True)
    obs = observed(sites, sets)
    feat = sites[["site_id", "chrom", "start", "end", "span_bp", "cmplx_class", "headline", "freq_bin",
                  "sd_fraction"]].copy()
    for f in FEATURES:
        feat[f"obs_{f}"] = obs[f]

    supported, sup_tab = assembly_support(out_dir, fdir, sites, int(cc["assembly_tol_bp"]))
    sup_tab.to_csv(dest / "assembly_support_by_bin.tsv", sep="\t", index=False)
    print(sup_tab.to_string(index=False), flush=True)
    subsets = {"all": np.ones(len(sites), bool), "assembly_supported": sites["site_id"].isin(supported).to_numpy()}
    log.append({"item": "assembly_supported_sites_in_mask", "value": int(subsets["assembly_supported"].sum())})
    all_rows, all_trend, all_glm = [], [], []
    for scheme in ("callable", "callable_sd"):
        if scheme == "callable":
            sites["_mask"] = "callable"
        else:
            sites["_mask"] = np.where(sites["sd_fraction"] >= 0.5, "sd", "nonsd")
        p_site, perm_mat, n_fb = permute(sites, sets, masks, contig_len, n_perm, int(cc["max_tries"]), rng)
        log.append({"item": f"{scheme}_start_only_fallback_placements", "value": n_fb})
        log.append({"item": f"{scheme}_placements", "value": len(sites) * n_perm})
        for f in FEATURES:
            feat[f"p_{scheme}_{f}"] = p_site[f]
        for sub, m in subsets.items():
            o_s = {f: v[m] for f, v in obs.items()}
            p_s = {f: v[m] for f, v in p_site.items()}
            pm_s = {f: v[:, m] for f, v in perm_mat.items()}
            ss = sites[m].reset_index(drop=True)
            rows, trend = summarise(ss, o_s, p_s, pm_s, scheme, int(cc["bootstrap_reps"]), rng, subset=sub)
            all_rows.append(rows)
            all_trend.append(trend)
            all_glm.append(glm_trend(ss, o_s, p_s, scheme, n_perm, subset=sub))
        print(f"{scheme}: done ({n_fb} fallback placements)", flush=True)
    oe = pd.concat(all_rows, ignore_index=True)
    oe["feature_label"] = oe["feature"].map(FEATURE_LABEL)
    oe.to_csv(dest / "constraint_obs_exp.tsv", sep="\t", index=False)
    tr = pd.concat(all_trend, ignore_index=True)
    tr.to_csv(dest / "constraint_trend.tsv", sep="\t", index=False)
    glm = pd.concat(all_glm, ignore_index=True)
    glm.to_csv(dest / "constraint_trend_glm.tsv", sep="\t", index=False)
    feat.to_csv(dest / "site_features.tsv.gz", sep="\t", index=False)
    pd.DataFrame(log).to_csv(dest / "permutation_log.tsv", sep="\t", index=False)
    print(pd.DataFrame(log).to_string(index=False))
    feat["assembly_supported"] = subsets["assembly_supported"]
    show = oe[(oe["group"] == "all") & (oe["scheme"] == "callable") & (oe["subset"] == "all")]
    print(show[["freq_bin", "feature", "n_sites", "observed_frac", "expected_frac", "obs_exp", "obs_exp_lo",
                "obs_exp_hi"]].to_string(index=False))
    print(tr[tr["group"] == "all"].to_string(index=False))
    print(glm.to_string(index=False))


if __name__ == "__main__":
    main()
