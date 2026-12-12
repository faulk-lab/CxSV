"""Per-genome CxSV burden: call categories, a junction-level rarity proxy,
negative-binomial confounder models and carrier fractions with CIs.

Used by scripts/burden_*.py. Everything here is deterministic and works on
plain pandas/numpy objects so it can be unit-tested on synthetic data.

Conventions
-----------
* One genome = one selected, library-QC-pass library (``analysis_libraries``).
* Size and location use the linked core (``core_start``/``core_end``), never
  the 50 kb cluster interval.
* "Gene-disrupting" = the core span overlaps >= 1 exon (``core_exonic``);
  ``exonic_genes`` lists which genes.
* Rarity is a *proxy* (median panel carrier fraction of the core junctions);
  the Frequency track's CxSV-site frequencies are canonical.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np
import pandas as pd

AUTOSOMES = frozenset(f"chr{i}" for i in range(1, 23))
COUNT_COLUMNS = ("all_hc", "headline", "supplement", "exonic", "exonic_headline", "rare", "rare_headline",
                 "rare_exonic", "rare_exonic_headline", "autosome_hc", "chrX_hc", "autosome_headline",
                 "chrX_headline")


# --------------------------------------------------------------------------- sets

def analysis_libraries(libs: pd.DataFrame) -> pd.DataFrame:
    """Selected libraries that pass library QC (HC calls exist only for these)."""
    keep = libs["selected"].astype(bool) & ~libs["library_qc_flag"].astype(bool)
    return libs[keep].copy()


def chrom_group(chrom: str) -> str:
    if chrom in AUTOSOMES:
        return "autosome"
    if chrom in ("chrX", "chrY", "chrM"):
        return chrom
    return "other"


def call_flags(calls: pd.DataFrame, headline: list[str], rare: pd.Series | None = None) -> pd.DataFrame:
    """Boolean category columns per call (one row per call, same index).

    ``rare`` is a boolean Series aligned to ``calls``; when None the rare
    columns are False.
    """
    hl = calls["Cmplx_Class"].isin(set(headline))
    ex = calls["core_exonic"].astype(bool)
    rr = pd.Series(False, index=calls.index) if rare is None else rare.reindex(calls.index).fillna(False).astype(bool)
    grp = calls["Chr"].map(chrom_group)
    return pd.DataFrame({
        "all_hc": True, "headline": hl, "supplement": ~hl, "exonic": ex, "exonic_headline": ex & hl,
        "rare": rr, "rare_headline": rr & hl, "rare_exonic": rr & ex, "rare_exonic_headline": rr & ex & hl,
        "autosome_hc": grp.eq("autosome"), "chrX_hc": grp.eq("chrX"),
        "autosome_headline": grp.eq("autosome") & hl, "chrX_headline": grp.eq("chrX") & hl,
    }, index=calls.index)


def per_genome_counts(calls: pd.DataFrame, flags: pd.DataFrame, genomes: pd.DataFrame,
                      key=("cohort", "sample_id")) -> pd.DataFrame:
    """Count flagged calls per genome; genomes without calls get 0 (not NaN)."""
    key = list(key)
    f = flags.astype(int)
    for k in key:
        f[k] = calls[k].values
    counts = f.groupby(key).sum().reset_index()
    out = genomes.merge(counts, on=key, how="left")
    for col in flags.columns:
        out[col] = out[col].fillna(0).astype(int)
    return out


# --------------------------------------------------------------------------- rarity

def _ilen(x) -> int:
    try:
        return abs(int(float(x)))
    except (TypeError, ValueError):
        return 0


class CarrierSites:
    """Release junction sites with carrier lists, indexed for panel_match
    lookups (type-aware: svtype and both contigs agree; both ends within
    ``tol``; INS length ratio >= ``ins_len_ratio``). Equivalent to
    lib.sites.junction_match, vectorised per (chrom1, chrom2, svtype)."""

    def __init__(self, sites: pd.DataFrame):
        self.by = {}
        for k, g in sites.groupby(["chrom1", "chrom2", "svtype"], sort=False):
            g = g.sort_values("pos1", kind="mergesort")
            self.by[k] = (g["pos1"].to_numpy(np.int64), g["pos2"].to_numpy(np.int64),
                          np.array([_ilen(x) for x in g["svlen"]], dtype=np.int64),
                          g["n_carriers"].to_numpy(np.int64), g["carriers"].to_numpy(object))

    def lookup(self, chrom1, pos1, chrom2, pos2, svtype, svlen, individual, tol=500, ins_len_ratio=0.5):
        """Return (n_carriers, how) with how in {'own', 'other', 'unmatched'}."""
        rec = self.by.get((chrom1, chrom2, svtype))
        if rec is None:
            return 1, "unmatched"
        p1, p2, ln, nc, car = rec
        lo, hi = np.searchsorted(p1, pos1 - tol, "left"), np.searchsorted(p1, pos1 + tol, "right")
        if lo >= hi:
            return 1, "unmatched"
        idx = np.arange(lo, hi)
        idx = idx[np.abs(p2[idx] - pos2) <= tol]
        if svtype == "INS" and len(idx):
            L = _ilen(svlen)
            if L:
                l2 = ln[idx]
                ok = (l2 == 0) | (np.minimum(l2, L) / np.maximum(np.maximum(l2, L), 1) >= ins_len_ratio)
                idx = idx[ok]
        if not len(idx):
            return 1, "unmatched"
        own = [i for i in idx if individual in str(car[i]).split(",")]
        if own:
            return int(max(nc[i] for i in own)), "own"
        return int(nc[idx].max()), "other"


def call_rarity(core_junctions: pd.DataFrame, sites: CarrierSites, n_individuals: int,
                key=("cohort", "sample_id", "locus_id"), tol=500, ins_len_ratio=0.5) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-junction carrier fractions and per-call median carrier fraction.

    ``core_junctions`` needs ``individual_id`` plus the junction columns.
    Returns (junction_table, call_table); call_table has
    ``median_carrier_fraction``, ``min_carrier_fraction``, ``n_core`` and
    ``n_unmatched``.
    """
    key = list(key)
    n_car, how = [], []
    for r in core_junctions.itertuples(index=False):
        n, h = sites.lookup(r.chrom1, int(r.pos1), r.chrom2, int(r.pos2), r.svtype, r.svlen, r.individual_id,
                            tol, ins_len_ratio)
        n_car.append(n)
        how.append(h)
    j = core_junctions[key].copy()
    j["n_carriers"] = n_car
    j["match"] = how
    j["carrier_fraction"] = j["n_carriers"] / float(n_individuals)
    g = j.groupby(key, sort=False)
    calls = pd.DataFrame({
        "median_carrier_fraction": g["carrier_fraction"].median(),
        "min_carrier_fraction": g["carrier_fraction"].min(),
        "n_core": g.size(),
        "n_unmatched": g["match"].apply(lambda s: int((s == "unmatched").sum())),
    }).reset_index()
    return j, calls


# --------------------------------------------------------------------------- genes

def exonic_gene_lists(calls: pd.DataFrame, exons) -> list[str]:
    """Comma-joined genes whose exons overlap each call's core span.
    ``exons`` is a lib.annotate.NamedIntervals over exons.filtered.bed."""
    out = []
    for c, s, e in zip(calls["Chr"], calls["core_start"], calls["core_end"]):
        out.append(",".join(exons.overlapping(c, int(s), max(int(e), int(s) + 1))))
    return out


def dosage_hits(gene_lists, gene_set) -> list[str]:
    gs = set(gene_set)
    return [",".join(sorted(g for g in str(x).split(",") if g and g in gs)) for x in gene_lists]


# --------------------------------------------------------------------------- models

def model_frame(genomes: pd.DataFrame, mcfg: dict) -> pd.DataFrame:
    """Add centred / scaled covariates used by every formula.

    lcov  = log2(coverage_x / coverage_centre_x)  -> IRR per doubling of coverage
    ln50  = log2(read_n50 / n50_centre_bp)        -> IRR per doubling of read N50
    sigma = excess depth noise: the within-stratum OLS residual of
            log(cn_sigma) on lcov, divided by excess_noise_unit (0.1 = +10%
            more depth noise than expected at that coverage).

    Raw cn_sigma is almost a function of coverage (Poisson: log sigma falls
    ~0.35 per doubling; within-stratum Spearman rho -0.86 to -0.95), so using
    it next to coverage splits one effect between two collinear terms. The
    residual keeps only library noise not explained by depth.
    """
    d = genomes.copy()
    d["lcov"] = np.log2(d["coverage_x"] / float(mcfg["coverage_centre_x"]))
    d["ln50"] = np.log2(d["read_n50"] / float(mcfg["n50_centre_bp"]))
    d["sigma"] = excess_noise(d, float(mcfg["excess_noise_unit"]))
    return d


def excess_noise(d: pd.DataFrame, unit: float) -> pd.Series:
    """Residual of log(cn_sigma) on lcov, fitted separately per stratum."""
    out = pd.Series(np.nan, index=d.index)
    ls = np.log(d["cn_sigma"].astype(float))
    for _, idx in d.groupby("stratum").groups.items():
        x, y = d.loc[idx, "lcov"].to_numpy(float), ls.loc[idx].to_numpy(float)
        b = np.polyfit(x, y, 1) if len(idx) > 2 else np.array([0.0, y.mean()])
        out.loc[idx] = (y - np.polyval(b, x)) / unit
    return out


class CoverageBasis:
    """Per-stratum B-spline basis in lcov (the flexible coverage term).

    Each stratum gets its own ``df`` columns with knots at that stratum's own
    lcov quantiles and boundary knots ``pad`` log2 units beyond its data;
    columns are 0 for genomes of other strata. With a stratum main effect
    this lets every platform have its own saturating coverage response.
    """

    def __init__(self, d: pd.DataFrame, df: int = 3, pad: float = 0.5):
        import patsy
        self.df = df
        self.info = {}
        for s, g in d.groupby("stratum"):
            lo, hi = float(g["lcov"].min()) - pad, float(g["lcov"].max()) + pad
            X = patsy.dmatrix(f"bs(lcov, df={df}, lower_bound={lo!r}, upper_bound={hi!r}) - 1", g,
                              return_type="dataframe")
            self.info[s] = X.design_info
        self.strata = sorted(self.info)
        self.columns = [f"cb{i}_{k}" for i in range(len(self.strata)) for k in range(df)]

    def transform(self, d: pd.DataFrame) -> pd.DataFrame:
        import patsy
        out = pd.DataFrame(0.0, index=d.index, columns=self.columns)
        for i, s in enumerate(self.strata):
            m = (d["stratum"] == s).to_numpy()
            if m.any():
                X = np.asarray(patsy.build_design_matrices([self.info[s]], d.loc[m])[0])
                out.loc[m, [f"cb{i}_{k}" for k in range(self.df)]] = X
        return out


def terms(mcfg: dict, coverage_columns=None) -> dict:
    """Formula right-hand sides, nested: technical < technical+sex < full.

    ``*_flex`` variants (when ``coverage_columns`` from CoverageBasis are
    given) replace the single log-linear coverage slope by per-platform
    splines."""
    st = f"C(stratum, Treatment('{mcfg['reference_stratum']}'))"
    sx = f"C(sex_call, Treatment('{mcfg['reference_sex']}'))"
    sp = f"C(superpopulation, Treatment('{mcfg['reference_superpop']}'))"
    tech = f"{st} + lcov + ln50 + sigma"
    T = {"null": "1", "technical": tech, "technical_sex": f"{tech} + {sx}",
         "full": f"{tech} + {sx} + {sp}", "_stratum": st, "_sex": sx, "_superpop": sp}
    if coverage_columns:
        cb = " + ".join(coverage_columns)
        flex = f"{st} + {cb} + ln50 + sigma"
        T.update({"technical_flex": flex, "technical_sex_flex": f"{flex} + {sx}",
                  "full_flex": f"{flex} + {sx} + {sp}", "_coverage_flex": cb})
    return T


def estimate_alpha(formula: str, data: pd.DataFrame, bounds=(-12.0, 2.0)) -> float:
    """NB2 dispersion alpha by profile maximum likelihood.

    For each candidate alpha the NB GLM is fitted by IRLS (always converges
    for these designs) and its log-likelihood profiled; a bounded scalar
    search over log(alpha) finds the maximum. This replaces the joint MLE of
    statsmodels' discrete NegativeBinomial, which often fails to converge
    when alpha is small (near-Poisson counts).
    """
    import patsy
    import statsmodels.api as sm
    from scipy.optimize import minimize_scalar
    y, X = patsy.dmatrices(formula, data, return_type="dataframe")

    def nll(la):
        return -sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=float(np.exp(la)))).fit().llf

    r = minimize_scalar(nll, bounds=bounds, method="bounded", options={"xatol": 1e-4})
    return float(np.exp(r.x))


def fit_glm(formula: str, data: pd.DataFrame, alpha: float):
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    return smf.glm(formula, data, family=sm.families.NegativeBinomial(alpha=alpha)).fit()


def fit_design(formula: str, data: pd.DataFrame, alpha: float):
    """NB GLM on an explicit patsy design; returns (result, design_info) so
    predictions on new data can rebuild the same (stateful) basis."""
    import patsy
    import statsmodels.api as sm
    y, X = patsy.dmatrices(formula, data, return_type="dataframe")
    res = sm.GLM(y, X, family=sm.families.NegativeBinomial(alpha=alpha)).fit()
    return res, X.design_info


def deviance_explained(res) -> float:
    return float(1.0 - res.deviance / res.null_deviance) if res.null_deviance > 0 else float("nan")


def irr_table(res) -> pd.DataFrame:
    ci = res.conf_int()
    t = pd.DataFrame({"term": res.params.index, "coef": res.params.values,
                      "irr": np.exp(res.params.values), "irr_lo": np.exp(ci[0].values),
                      "irr_hi": np.exp(ci[1].values), "p": res.pvalues.values})
    return t[t["term"] != "Intercept"].reset_index(drop=True)


def pretty_term(term: str) -> str:
    """'C(stratum, Treatment('X'))[T.Y]' -> 'stratum: Y'."""
    if term.startswith("C(") and "[T." in term:
        var = term[2:].split(",")[0].split(")")[0]
        return f"{var}: {term.split('[T.')[1].rstrip(']')}"
    return term


# --------------------------------------------------------------------------- CIs

def wilson_ci(k, n, level=0.95):
    """Wilson score interval for a binomial proportion (vectorised)."""
    from scipy.stats import norm
    k, n = np.asarray(k, float), np.asarray(n, float)
    z = norm.ppf(0.5 + level / 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n
        den = 1 + z ** 2 / n
        c = (p + z ** 2 / (2 * n)) / den
        h = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / den
    return c - h, c + h


def carrier_fraction_table(df: pd.DataFrame, indicator_cols: list[str], group_col: str | None,
                           level=0.95) -> pd.DataFrame:
    """Fraction of genomes with indicator True, per group (plus 'all')."""
    rows = []
    groups = [("all", df)] + (list(df.groupby(group_col)) if group_col else [])
    for g, sub in groups:
        for col in indicator_cols:
            k, n = int(sub[col].sum()), len(sub)
            lo, hi = wilson_ci(k, n, level)
            rows.append({"group": g, "definition": col, "k_genomes": k, "n_genomes": n,
                         "fraction": k / n if n else np.nan, "ci_lo": float(lo), "ci_hi": float(hi)})
    return pd.DataFrame(rows)


def read_n50(lengths) -> int:
    L = np.sort(np.asarray(lengths, dtype=np.int64))[::-1]
    if not len(L):
        return 0
    c = np.cumsum(L)
    return int(L[np.searchsorted(c, c[-1] / 2.0)])
