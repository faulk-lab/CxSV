#!/usr/bin/env python
"""Technical-confounder models of per-genome HC CxSV burden.

Negative-binomial (NB2) GLMs of per-genome counts on platform stratum,
log2 coverage, log2 read N50, excess depth noise (cn_sigma beyond what the
genome's coverage predicts; lib.burden.model_frame), sex and
superpopulation. NB dispersion alpha is fitted by profile maximum likelihood
on the full model of each outcome and held fixed across its nested models so their
deviances compare directly.

Models (pooled over platforms; lib.burden.terms)
  technical      stratum + lcov + ln50 + sigma
  technical_sex  technical + sex_call
  full           technical_sex + superpopulation
  *_flex         the same with per-platform B-splines in lcov instead of one
                 log-linear slope (coverage response saturates differently
                 per platform). Deviance accounting, drop-one and the
                 adjusted burden use the *_flex models; IRRs for the forest
                 plot use the log-linear models (one interpretable slope).
Within-platform models drop the stratum term and are fitted per stratum;
superpopulation contrasts are only interpreted from these (or from the
pooled model, which also conditions on stratum).

Inputs (--in, default <out_dir>/burden)
  per_genome_counts.tsv (burden_counts.py), read_stats/read_stats.tsv
Outputs (--in directory)
  model_inputs.tsv          per-genome covariates actually used
  model_deviance.tsv        deviance explained per outcome x model
  model_drop1.tsv           deviance lost when each term is dropped from full_flex
  model_irr.tsv             pooled IRRs (full and technical_sex models)
  model_irr_by_stratum.tsv  within-platform IRRs
  coverage_response.tsv     standardised coverage-response curves per stratum
                            (spline in lcov, 5th-95th coverage percentile;
                            95% CI by parametric bootstrap, 500 draws)
  coverage_bins.tsv         observed counts in coverage deciles per stratum
  coverage_saturation.tsv   per-stratum coverage slopes (low vs high coverage)
  adjusted_burden.tsv       per genome: observed, expected, O/E and adjusted
                            count (re-expressed at the reference profile)
  superpop_burden.tsv       raw and adjusted burden by stratum x superpopulation
  superpop_composition.tsv  genomes per stratum x superpopulation
  sex_chrom_burden.tsv      male vs female IRRs for autosomes and chrX
"""
from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import burden, popcfg  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
TERM_GROUPS = {"platform stratum": "_stratum", "coverage": "lcov", "read N50": "ln50",
               "excess depth noise": "sigma", "sex": "_sex", "superpopulation": "_superpop"}


def load_inputs(din: Path, mcfg: dict) -> tuple[pd.DataFrame, dict]:
    pg = pd.read_csv(din / "per_genome_counts.tsv", sep="\t")
    rs = pd.read_csv(din / "read_stats" / "read_stats.tsv", sep="\t")
    d = pg.merge(rs[["cohort", "sample_id", "n_reads", "read_n50", "read_mean", "frac_long"]],
                 on=["cohort", "sample_id"], how="left", validate="one_to_one")
    n_missing = int(d["read_n50"].isna().sum())
    if n_missing:   # impute the stratum median and record it
        d["read_n50_imputed"] = d["read_n50"].isna()
        d["read_n50"] = d.groupby("stratum")["read_n50"].transform(lambda s: s.fillna(s.median()))
    else:
        d["read_n50_imputed"] = False
    d = burden.model_frame(d, mcfg)
    d["lcov_depth"] = np.log2(d["genome_median_depth"] / float(mcfg["coverage_centre_x"]))
    d["sigma_raw"] = d["cn_sigma"] / float(mcfg["excess_noise_unit"])   # sensitivity: raw depth noise
    info = {"n_genomes": len(d), "n50_imputed": n_missing,
            "sex_call_vs_reported_discordant": int((d["sex_call"] != d["sex"]).sum())}
    return d, info


MODELS = ("technical", "technical_sex", "full", "technical_flex", "technical_sex_flex", "full_flex")


def nested_fits(d: pd.DataFrame, outcome: str, T: dict):
    """alpha from the fullest (flexible) model; every model refitted at that alpha."""
    alpha = burden.estimate_alpha(f"{outcome} ~ {T['full_flex']}", d)
    fits = {m: burden.fit_glm(f"{outcome} ~ {T[m]}", d, alpha) for m in MODELS}
    fits["superpop_only"] = burden.fit_glm(f"{outcome} ~ {T['_superpop']}", d, alpha)
    fits["platform_only"] = burden.fit_glm(f"{outcome} ~ {T['_stratum']}", d, alpha)
    fits["technical_mediandepth"] = burden.fit_glm(
        f"{outcome} ~ {T['technical'].replace('lcov', 'lcov_depth')}", d, alpha)
    fits["technical_raw_cn_sigma"] = burden.fit_glm(
        f"{outcome} ~ {T['technical'].replace('sigma', 'sigma_raw')}", d, alpha)
    return alpha, fits


def drop1(d, outcome, T, alpha, full):
    """Deviance lost when each term group is dropped from full_flex (coverage
    = all per-platform spline columns)."""
    rows = []
    rhs_full = T["full_flex"]
    for label, key in TERM_GROUPS.items():
        key = "_coverage_flex" if key == "lcov" else key
        token = set(T[key].split(" + ")) if key.startswith("_") else {key}
        rhs = " + ".join(t.strip() for t in rhs_full.split(" + ") if t.strip() not in token)
        r = burden.fit_glm(f"{outcome} ~ {rhs}", d, alpha)
        rows.append({"outcome": outcome, "term": label, "deviance_increase": r.deviance - full.deviance,
                     "fraction_of_null_deviance": (r.deviance - full.deviance) / full.null_deviance,
                     "df": int(full.df_model - r.df_model)})
    return rows


def within_stratum_formula(mcfg, sub=None):
    """lcov + ln50 + sigma + sex + superpopulation, for one stratum. If the
    configured reference superpopulation is absent from ``sub``, the most
    common one in ``sub`` is the reference (recorded in the IRR labels)."""
    ref = mcfg["reference_superpop"]
    if sub is not None and ref not in set(sub["superpopulation"]):
        ref = sub["superpopulation"].value_counts().idxmax()
    sx = f"C(sex_call, Treatment('{mcfg['reference_sex']}'))"
    sp = f"C(superpopulation, Treatment('{ref}'))"
    return f"lcov + ln50 + sigma + {sx} + {sp}"


def curve_fit(sub: pd.DataFrame, outcome: str, mcfg: dict, rng):
    """Spline coverage response within one stratum, standardised over its genomes."""
    import patsy
    # boundary knots 0.5 log2 units beyond the data so local slopes can be
    # evaluated at the coverage extremes
    lo, hi = float(sub["lcov"].min()) - 0.5, float(sub["lcov"].max()) + 0.5
    rhs = within_stratum_formula(mcfg, sub).replace(
        "lcov", f"bs(lcov, df={mcfg['spline_df']}, lower_bound={lo!r}, upper_bound={hi!r})", 1)
    f = f"{outcome} ~ {rhs}"
    alpha = burden.estimate_alpha(f, sub)
    res, di = burden.fit_design(f, sub, alpha)
    grid = np.linspace(np.quantile(sub["lcov"], 0.05), np.quantile(sub["lcov"], 0.95), mcfg["curve_points"])
    draws = rng.multivariate_normal(res.params.values, res.cov_params().values, size=500)
    rows = []
    for x in grid:
        nd = sub.copy()
        nd["lcov"] = x
        X = np.asarray(patsy.build_design_matrices([di], nd)[0])
        mu = np.exp(X @ res.params.values).mean()
        mud = np.exp(X @ draws.T).mean(axis=0)
        rows.append({"lcov": x, "coverage_x": float(mcfg["coverage_centre_x"]) * 2 ** x, "mean": mu,
                     "ci_lo": np.quantile(mud, 0.025), "ci_hi": np.quantile(mud, 0.975)})
    return pd.DataFrame(rows), (res, di)


def standardised_mean(fit, sub, lcov_value):
    """Mean predicted count over ``sub`` with every genome's lcov set to a value."""
    import patsy
    nd = sub.copy()
    nd["lcov"] = lcov_value
    res, di = fit
    X = np.asarray(patsy.build_design_matrices([di], nd)[0])
    return float(np.exp(X @ res.params.values).mean())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--burden-config", required=True)
    ap.add_argument("--in", dest="din", default=None)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    bcfg = yaml.safe_load(open(a.burden_config))["burden"]
    mcfg = bcfg["model"]
    rng = np.random.default_rng(bcfg["seed"])
    din = Path(a.din or Path(cfg["paths"]["out_dir"]) / bcfg["out_subdir"])
    d, info = load_inputs(din, mcfg)
    print(info)
    cbasis = burden.CoverageBasis(d, df=int(mcfg["spline_df"]))
    d = pd.concat([d, cbasis.transform(d)], axis=1)
    d.to_csv(din / "model_inputs.tsv", sep="\t", index=False)
    T = burden.terms(mcfg, cbasis.columns)
    strata = sorted(d["stratum"].unique())

    dev_rows, irr_rows, drop_rows, strat_rows, adj = [], [], [], [], {}
    for outcome in mcfg["outcomes"]:
        alpha, fits = nested_fits(d, outcome, T)
        for m, r in fits.items():
            dev_rows.append({"outcome": outcome, "model": m, "n_genomes": int(r.nobs), "alpha": alpha,
                             "deviance": r.deviance, "null_deviance": r.null_deviance,
                             "deviance_explained": burden.deviance_explained(r), "aic": r.aic,
                             "df_model": int(r.df_model)})
        hi_cov = d[d["coverage_x"] >= mcfg["sensitivity_min_coverage_x"]]
        fits["full_cov_ge10"] = burden.fit_glm(f"{outcome} ~ {T['full']}", hi_cov,
                                               burden.estimate_alpha(f"{outcome} ~ {T['full']}", hi_cov))
        dev_rows.append({"outcome": outcome, "model": "full_cov_ge10", "n_genomes": int(fits["full_cov_ge10"].nobs),
                         "alpha": np.nan,  # refitted; see model_irr
                         "deviance": fits["full_cov_ge10"].deviance,
                         "null_deviance": fits["full_cov_ge10"].null_deviance,
                         "deviance_explained": burden.deviance_explained(fits["full_cov_ge10"]),
                         "aic": fits["full_cov_ge10"].aic, "df_model": int(fits["full_cov_ge10"].df_model)})
        for m in ("full", "technical_sex", "full_cov_ge10"):
            t = burden.irr_table(fits[m])
            t.insert(0, "model", m)
            t.insert(0, "outcome", outcome)
            t["label"] = t["term"].map(burden.pretty_term)
            irr_rows.append(t)
        drop_rows += drop1(d, outcome, T, alpha, fits["full_flex"])

        # adjusted burden: O/E under the flexible technical+sex model,
        # re-expressed at the reference profile (reference stratum medians)
        ts = fits["technical_sex_flex"]
        ref = d[d["stratum"] == mcfg["reference_stratum"]]
        prof = pd.DataFrame({"stratum": [mcfg["reference_stratum"]], "lcov": [ref["lcov"].median()],
                             "ln50": [ref["ln50"].median()], "sigma": [ref["sigma"].median()],
                             "sex_call": [mcfg["reference_sex"]]})
        prof = pd.concat([prof, cbasis.transform(prof)], axis=1)
        mu_ref = float(ts.predict(prof).iloc[0])
        exp_i = ts.predict(d)
        adj[f"{outcome}_expected"] = exp_i.values
        adj[f"{outcome}_oe"] = (d[outcome] / exp_i).values
        adj[f"{outcome}_adjusted"] = (d[outcome] * mu_ref / exp_i).values
        adj[f"{outcome}_ref_mean"] = mu_ref

        # within-platform models
        for s in strata:
            sub = d[d["stratum"] == s]
            f = f"{outcome} ~ {within_stratum_formula(mcfg, sub)}"
            try:
                al = burden.estimate_alpha(f, sub)
                r = burden.fit_glm(f, sub, al)
            except Exception as exc:  # noqa: BLE001
                print(f"within-stratum fit failed {outcome} {s}: {exc}")
                continue
            t = burden.irr_table(r)
            t.insert(0, "stratum", s)
            t.insert(0, "outcome", outcome)
            t["label"] = t["term"].map(burden.pretty_term)
            t["alpha"] = al
            t["n_genomes"] = len(sub)
            t["superpop_reference"] = f.split("superpopulation, Treatment('")[1].split("'")[0]
            strat_rows.append(t)

    pd.DataFrame(dev_rows).to_csv(din / "model_deviance.tsv", sep="\t", index=False)
    pd.DataFrame(drop_rows).to_csv(din / "model_drop1.tsv", sep="\t", index=False)
    irr = pd.concat(irr_rows)
    irr.to_csv(din / "model_irr.tsv", sep="\t", index=False)
    sirr = pd.concat(strat_rows)
    # flag superpopulation cells too small to interpret
    comp = d.groupby(["stratum", "superpopulation"]).size().rename("n_genomes").reset_index()
    comp.to_csv(din / "superpop_composition.tsv", sep="\t", index=False)
    small = {(r.stratum, r.superpopulation) for r in comp.itertuples() if r.n_genomes < mcfg["min_genomes_per_cell"]}
    sirr["cell_too_small"] = [
        (r.stratum, r.label.split(": ")[1]) in small if r.label.startswith("superpopulation") else False
        for r in sirr.itertuples()]
    sirr.to_csv(din / "model_irr_by_stratum.tsv", sep="\t", index=False)

    keep = ["cohort", "sample_id", "individual_id", "stratum", "superpopulation", "sex_call", "unrelated",
            "coverage_x", "read_n50", "cn_sigma"] + list(mcfg["outcomes"])
    ad = pd.concat([d[keep].reset_index(drop=True), pd.DataFrame(adj)], axis=1)
    ad.to_csv(din / "adjusted_burden.tsv", sep="\t", index=False)

    # superpopulation summary (raw and adjusted, within stratum)
    rows = []
    for outcome in mcfg["outcomes"]:
        for (s, sp), sub in ad.groupby(["stratum", "superpopulation"]):
            rows.append({"outcome": outcome, "stratum": s, "superpopulation": sp, "n_genomes": len(sub),
                         "raw_median": sub[outcome].median(), "raw_q1": sub[outcome].quantile(0.25),
                         "raw_q3": sub[outcome].quantile(0.75), "adjusted_median": sub[f"{outcome}_adjusted"].median(),
                         "oe_mean": sub[f"{outcome}_oe"].mean()})
    sp_tab = pd.DataFrame(rows)
    st_irr = sirr[sirr["label"].str.startswith("superpopulation")][
        ["outcome", "stratum", "label", "irr", "irr_lo", "irr_hi", "p", "cell_too_small"]].copy()
    st_irr["superpopulation"] = st_irr["label"].str.split(": ").str[1]
    sp_tab = sp_tab.merge(st_irr.drop(columns="label"), on=["outcome", "stratum", "superpopulation"], how="left")
    sp_tab.to_csv(din / "superpop_burden.tsv", sep="\t", index=False)

    # sex: autosomes vs chrX (technical + superpopulation + sex)
    sx = f"C(sex_call, Treatment('{mcfg['reference_sex']}'))"
    rows = []
    for outcome in ("autosome_hc", "chrX_hc", "autosome_headline", "chrX_headline"):
        f = f"{outcome} ~ {T['technical']} + {T['_superpop']} + {sx}"
        dmf = d[d["sex_call"].isin(["female", "male"])]
        groups = [("all", dmf, f)] + [(s, dmf[dmf.stratum == s],
                                       f"{outcome} ~ {within_stratum_formula(mcfg, dmf[dmf.stratum == s])}")
                                      for s in strata]
        for g, sub, form in groups:
            try:
                al = burden.estimate_alpha(form, sub)
                r = burden.fit_glm(form, sub, al)
            except Exception as exc:  # noqa: BLE001
                print(f"sex model failed {outcome} {g}: {exc}")
                continue
            t = burden.irr_table(r)
            t = t[t["term"].str.contains("sex_call") & t["term"].str.endswith("[T.male]")].iloc[0]
            rows.append({"outcome": outcome, "group": g, "n_female": int((sub.sex_call == "female").sum()),
                         "n_male": int((sub.sex_call == "male").sum()),
                         "median_female": sub.loc[sub.sex_call == "female", outcome].median(),
                         "median_male": sub.loc[sub.sex_call == "male", outcome].median(),
                         "irr_male_vs_female": t["irr"], "irr_lo": t["irr_lo"], "irr_hi": t["irr_hi"], "p": t["p"]})
    pd.DataFrame(rows).to_csv(din / "sex_chrom_burden.tsv", sep="\t", index=False)

    # coverage response per stratum
    curves, bins, sat = [], [], []
    for outcome in mcfg["primary_outcomes"]:
        for s in strata:
            sub = d[d["stratum"] == s].copy()
            cur, res = curve_fit(sub, outcome, mcfg, rng)
            cur.insert(0, "stratum", s)
            cur.insert(0, "outcome", outcome)
            curves.append(cur)
            sub["bin"] = pd.qcut(sub["coverage_x"], 10, labels=False, duplicates="drop")
            b = sub.groupby("bin").agg(coverage_median=("coverage_x", "median"), count_median=(outcome, "median"),
                                       count_q1=(outcome, lambda v: v.quantile(0.25)),
                                       count_q3=(outcome, lambda v: v.quantile(0.75)), n_genomes=(outcome, "size"))
            b = b.reset_index()
            b.insert(0, "stratum", s)
            b.insert(0, "outcome", outcome)
            bins.append(b)
            fl = f"{outcome} ~ {within_stratum_formula(mcfg, sub)}"
            lin = burden.fit_glm(fl, sub, burden.estimate_alpha(fl, sub))
            lt = burden.irr_table(lin).set_index("term").loc["lcov"]
            q10, q50, q90 = np.quantile(sub["lcov"], [0.1, 0.5, 0.9])
            local = {}
            for name, q in (("p10", q10), ("p90", q90)):
                local[name] = standardised_mean(res, sub, q + 0.25) / standardised_mean(res, sub, q - 0.25)
            sat.append({"outcome": outcome, "stratum": s, "n_genomes": len(sub),
                        "coverage_p10": 30 * 2 ** q10, "coverage_p50": 30 * 2 ** q50, "coverage_p90": 30 * 2 ** q90,
                        "irr_per_doubling_linear": lt["irr"], "irr_lo": lt["irr_lo"], "irr_hi": lt["irr_hi"],
                        "local_irr_per_doubling_p10": local["p10"] ** 2,
                        "local_irr_per_doubling_p90": local["p90"] ** 2,
                        "mean_at_p10_over_p90": standardised_mean(res, sub, q10) / standardised_mean(res, sub, q90)})
    pd.concat(curves).to_csv(din / "coverage_response.tsv", sep="\t", index=False)
    pd.concat(bins).to_csv(din / "coverage_bins.tsv", sep="\t", index=False)
    pd.DataFrame(sat).to_csv(din / "coverage_saturation.tsv", sep="\t", index=False)

    dv = pd.DataFrame(dev_rows)
    print(dv.pivot(index="outcome", columns="model", values="deviance_explained").round(3).to_string())
    print(irr[irr.model == "full"][["outcome", "label", "irr", "irr_lo", "irr_hi"]].round(3).to_string())
    print(pd.DataFrame(sat).round(3).to_string())


if __name__ == "__main__":
    main()
