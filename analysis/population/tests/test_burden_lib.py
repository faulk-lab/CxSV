"""Unit tests for lib/burden.py (synthetic data only)."""
import numpy as np
import pandas as pd
import pytest

from analysis.population.lib import burden, sites


def _sites():
    return pd.DataFrame([
        # chrom1, pos1, chrom2, pos2, svtype, svlen, n_carriers, carriers
        ("chr1", 1000, "chr1", 5000, "DEL", "4000", 3, "A,B,C"),
        ("chr1", 1200, "chr1", 5100, "DEL", "3900", 40, "D,E"),
        ("chr1", 9000, "chr1", 9001, "INS", "300", 5, "A"),
        ("chr2", 100, "chr3", 900, "BND", ".", 2, "B,C"),
    ], columns=["chrom1", "pos1", "chrom2", "pos2", "svtype", "svlen", "n_carriers", "carriers"])


def test_lookup_prefers_the_site_listing_the_individual():
    cs = burden.CarrierSites(_sites())
    assert cs.lookup("chr1", 1100, "chr1", 5050, "DEL", 3950, "A") == (3, "own")
    # D is a carrier only of the 40-carrier site
    assert cs.lookup("chr1", 1100, "chr1", 5050, "DEL", 3950, "D") == (40, "own")
    # nobody listed: the max over matched sites
    assert cs.lookup("chr1", 1100, "chr1", 5050, "DEL", 3950, "Z") == (40, "other")


def test_lookup_is_type_aware_and_unmatched_counts_self():
    cs = burden.CarrierSites(_sites())
    assert cs.lookup("chr1", 1100, "chr1", 5050, "DUP", 3950, "A") == (1, "unmatched")
    assert cs.lookup("chr1", 3000, "chr1", 5050, "DEL", 2050, "A") == (1, "unmatched")
    assert cs.lookup("chr2", 300, "chr3", 700, "BND", ".", "C") == (2, "own")


def test_lookup_ins_length_ratio():
    cs = burden.CarrierSites(_sites())
    assert cs.lookup("chr1", 9100, "chr1", 9100, "INS", 280, "A") == (5, "own")
    assert cs.lookup("chr1", 9100, "chr1", 9100, "INS", 100, "A") == (1, "unmatched")


def test_lookup_agrees_with_sites_junction_match():
    rng = np.random.default_rng(1)
    s = _sites()
    cs = burden.CarrierSites(s)
    recs = s.to_dict("records")
    for _ in range(300):
        r = recs[rng.integers(len(recs))]
        q = {"chrom1": r["chrom1"], "chrom2": r["chrom2"], "svtype": r["svtype"],
             "pos1": int(r["pos1"] + rng.integers(-800, 800)), "pos2": int(r["pos2"] + rng.integers(-800, 800)),
             "svlen": r["svlen"] if r["svtype"] != "INS" else str(int(rng.integers(50, 600)))}
        expect = any(sites.junction_match(q, x) for x in recs)
        got = cs.lookup(q["chrom1"], q["pos1"], q["chrom2"], q["pos2"], q["svtype"], q["svlen"], "Z")[1]
        assert (got != "unmatched") == expect


def test_call_rarity_takes_the_median_over_core_junctions():
    cs = burden.CarrierSites(_sites())
    cj = pd.DataFrame([
        ("c", "s1", "L1", "A", "chr1", 1000, "chr1", 5000, "DEL", "4000"),
        ("c", "s1", "L1", "A", "chr1", 9000, "chr1", 9000, "INS", "300"),
        ("c", "s1", "L1", "A", "chr4", 1, "chr4", 2, "DEL", "1"),
    ], columns=["cohort", "sample_id", "locus_id", "individual_id", "chrom1", "pos1", "chrom2", "pos2", "svtype",
                "svlen"])
    j, c = burden.call_rarity(cj, cs, n_individuals=100)
    assert list(j["n_carriers"]) == [3, 5, 1]
    assert c.loc[0, "median_carrier_fraction"] == pytest.approx(0.03)
    assert c.loc[0, "n_unmatched"] == 1 and c.loc[0, "n_core"] == 3


def test_analysis_set_and_zero_filled_counts():
    libs = pd.DataFrame({"cohort": ["c"] * 3, "sample_id": ["a", "b", "q"], "selected": [True, True, True],
                         "library_qc_flag": [False, False, True]})
    g = burden.analysis_libraries(libs)
    assert list(g["sample_id"]) == ["a", "b"]
    calls = pd.DataFrame({"cohort": ["c", "c"], "sample_id": ["a", "a"], "Cmplx_Class": ["DEL+INV", "Nested_SV"],
                          "core_exonic": [True, False], "Chr": ["chr1", "chrX"]})
    fl = burden.call_flags(calls, ["DEL+INV"], pd.Series([True, False]))
    pg = burden.per_genome_counts(calls, fl, g).set_index("sample_id")
    assert pg.loc["a", "all_hc"] == 2 and pg.loc["a", "rare_exonic_headline"] == 1 and pg.loc["a", "chrX_hc"] == 1
    assert pg.loc["b", "all_hc"] == 0 and pg.loc["b", "headline"] == 0


def test_wilson_and_n50():
    lo, hi = burden.wilson_ci(0, 10)
    assert lo == pytest.approx(0.0, abs=1e-12) and 0.25 < hi < 0.32
    lo, hi = burden.wilson_ci(50, 100)
    assert lo == pytest.approx(0.4038, abs=1e-3) and hi == pytest.approx(0.5962, abs=1e-3)
    assert burden.read_n50([10, 10, 10, 70]) == 70
    assert burden.read_n50([1, 2, 3, 4, 5]) == 4


def test_nb_model_recovers_known_irrs():
    rng = np.random.default_rng(7)
    n = 1500
    d = pd.DataFrame({"stratum": rng.choice(["ONT_1kGP_1019", "PacBio_HiFi"], n),
                      "coverage_x": rng.uniform(15, 60, n), "read_n50": rng.uniform(10000, 40000, n),
                      "cn_sigma": rng.uniform(0.1, 0.2, n), "sex_call": rng.choice(["female", "male"], n),
                      "superpopulation": rng.choice(["EUR", "AFR"], n)})
    mcfg = {"coverage_centre_x": 30, "n50_centre_bp": 20000, "excess_noise_unit": 0.1,
            "reference_stratum": "ONT_1kGP_1019", "reference_superpop": "EUR", "reference_sex": "female"}
    d = burden.model_frame(d, mcfg)
    mu = np.exp(np.log(150) + np.log(1.3) * (d.stratum == "PacBio_HiFi") + np.log(1.2) * d.lcov
                + np.log(1.1) * (d.superpopulation == "AFR"))
    alpha = 0.02
    d["y"] = rng.negative_binomial(1 / alpha, 1 / (1 + alpha * mu))
    T = burden.terms(mcfg)
    a = burden.estimate_alpha(f"y ~ {T['full']}", d)
    res = burden.fit_glm(f"y ~ {T['full']}", d, a)
    t = burden.irr_table(res).set_index("term")["irr"]
    assert t["lcov"] == pytest.approx(1.2, abs=0.03)
    assert t[[k for k in t.index if "PacBio" in k][0]] == pytest.approx(1.3, abs=0.04)
    assert t[[k for k in t.index if "AFR" in k][0]] == pytest.approx(1.1, abs=0.03)
    assert 0 < burden.deviance_explained(res) < 1
    assert burden.pretty_term("C(superpopulation, Treatment('EUR'))[T.AFR]") == "superpopulation: AFR"


def test_excess_noise_removes_the_coverage_trend():
    rng = np.random.default_rng(3)
    d = pd.DataFrame({"stratum": ["a"] * 200 + ["b"] * 200, "lcov": rng.uniform(-2, 1, 400)})
    d["cn_sigma"] = np.exp(-1.7 - 0.35 * d["lcov"] + rng.normal(0, 0.05, 400) + (d["stratum"] == "b") * 0.3)
    e = burden.excess_noise(d, 0.1)
    for _, g in d.assign(e=e).groupby("stratum"):
        assert abs(np.corrcoef(g["lcov"], g["e"])[0, 1]) < 1e-6
        assert abs(g["e"].mean()) < 1e-6


def test_coverage_basis_is_per_stratum():
    rng = np.random.default_rng(5)
    d = pd.DataFrame({"stratum": ["a"] * 50 + ["b"] * 50,
                      "lcov": np.r_[rng.uniform(-2, 0, 50), rng.uniform(0, 1, 50)]})
    cb = burden.CoverageBasis(d, df=3)
    X = cb.transform(d)
    assert list(X.columns) == ["cb0_0", "cb0_1", "cb0_2", "cb1_0", "cb1_1", "cb1_2"]
    assert (X.loc[d.stratum == "a", ["cb1_0", "cb1_1", "cb1_2"]] == 0).all().all()
    assert (X.loc[d.stratum == "b", ["cb0_0", "cb0_1", "cb0_2"]] == 0).all().all()
    # new data in one stratum only, within the padded bounds
    nd = pd.DataFrame({"stratum": ["b"], "lcov": [1.2]})
    assert cb.transform(nd).loc[0, ["cb0_0", "cb0_1", "cb0_2"]].sum() == 0
