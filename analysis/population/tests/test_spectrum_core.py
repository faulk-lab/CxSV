"""Synthetic tests for lib/spectrum.py (structure, masking, permutation helpers)."""
import gzip

import numpy as np
import pandas as pd

from analysis.population.lib import spectrum as sp


def test_wilson_and_composition():
    lo, hi = sp.wilson(27, 30)
    assert 0.73 < lo < 0.75 and 0.96 < hi < 0.97
    assert np.isnan(sp.wilson(0, 0)[0])
    assert sp.composition("INV,DEL,DUP") == "DEL+DUP+INV" and sp.composition("") == "none"


def test_size_bin_labels():
    e = [1000, 10000, 100000]
    assert sp.size_bin(999, e) == "<1 kb" and sp.size_bin(1000, e) == "1 kb-10 kb" and sp.size_bin(2e5, e) == ">=100 kb"


def test_flank_patterns():
    J = lambda t, a, b: {"chrom1": "c", "chrom2": "c", "pos1": a, "pos2": b, "svtype": t}
    assert sp.flank_pattern([J("INV", 1000, 5000), J("DEL", 200, 1000), J("DEL", 5000, 7000)]) == "DEL-INV-DEL"
    assert sp.flank_pattern([J("INV", 1000, 5000), J("DUP", 5000, 9000)]) == "DUP-INV"
    assert sp.flank_pattern([J("INV", 1000, 50000), J("DEL", 20000, 30000)]) == "INV+internal CN"
    assert sp.flank_pattern([J("DEL", 1, 2)]) == "no INV"


def test_per_genome_rates_zero_fill():
    g = pd.DataFrame({"cohort": ["a", "a", "a"], "sample_id": ["s1", "s2", "s3"], "stratum": ["X", "X", "Y"]})
    c = pd.DataFrame({"cohort": ["a"] * 3, "sample_id": ["s1", "s1", "s2"], "Cmplx_Class": ["K", "K", "L"]})
    r = sp.per_genome_rates(c, g, ["Cmplx_Class"])
    assert len(r) == 6 and r["n"].sum() == 3
    s = sp.summarise_rates(r, ["Cmplx_Class"])
    k = s[(s.stratum == "all") & (s.Cmplx_Class == "K")].iloc[0]
    assert k.genomes == 3 and abs(k["mean"] - 2 / 3) < 1e-9 and k.carriers == 1


def test_coverage_fraction_mask(tmp_path):
    beds = []
    for i, rows in enumerate([[(0, 100)], [(50, 150)], [(60, 80), (90, 200)]]):
        p = tmp_path / f"b{i}.bed.gz"
        with gzip.open(p, "wt") as fh:
            fh.writelines(f"chr1\t{s}\t{e}\n" for s, e in rows)
        beds.append(p)
    m, n, need = sp.coverage_fraction_mask(beds, {"chr1": 300}, 0.9)
    assert n == 3 and need == 3
    assert list(zip(*m["chr1"])) == [(60, 80), (90, 100)]
    m2, _, _ = sp.coverage_fraction_mask(beds, {"chr1": 300}, 0.6)
    assert list(zip(*m2["chr1"])) == [(50, 150)]


def test_mask_sampler_stays_inside():
    mask = {"chr1": (np.array([0, 1000]), np.array([100, 5000]))}
    rng = np.random.default_rng(1)
    pos = sp.MaskSampler(mask).place("chr1", 500, rng, k=200)
    assert ((pos >= 1000) & (pos + 500 <= 5000)).all()
    assert sp.MaskSampler(mask).place("chr1", 10000, rng) is None


def test_fold_ci_and_threshold():
    perm = np.arange(1, 101, dtype=float)
    f, lo, hi, p = sp.fold_ci(101.0, perm)
    assert abs(f - 101 / 50.5) < 1e-9 and lo < f < hi and p < 0.05
    assert sp.hotspot_threshold(np.arange(100), 0.01) >= 98
    assert sp.classify_hotspot(0.6, 0.0, True, 0.5) == "subtelomeric"
    assert sp.classify_hotspot(0.6, 0.0, False, 0.5) == "SD/NAHR substrate"
    assert sp.classify_hotspot(0.1, 0.7, False, 0.5) == "TR-driven"


def test_bins_and_index():
    b = sp.make_bins({"chr1": 2500, "chr2": 1000}, 1000)
    assert len(b) == 4
    idx = sp.bin_index(np.array(["chr1", "chr2", "chrZ"]), np.array([2400, 10, 5]), b, 1000)
    assert list(idx) == [2, 3, -1]


def test_cluster_sites_panel_match_rule():
    J = lambda t, a, b: {"chrom1": "chr1", "chrom2": "chr1", "pos1": a, "pos2": b, "svtype": t, "svlen": b - a}
    calls = [
        {"uid": 1, "junctions": [J("INV", 1000, 9000), J("DEL", 9000, 12000)]},
        {"uid": 2, "junctions": [J("INV", 1200, 9100), J("DEL", 9050, 12300)]},          # same site
        {"uid": 3, "junctions": [J("INV", 1200, 9100), J("DEL", 20000, 30000)]},         # 50% -> new
        {"uid": 4, "junctions": [J("DUP", 1000, 9000), J("DEL", 9000, 12000)]},          # type differs
    ]
    a, leaders = sp.cluster_sites(calls)
    assert a[1] == a[2] and a[3] != a[1] and a[4] not in (a[1], a[3]) and leaders[0] == 1


def test_vectorised_interval_helpers():
    arr = {"chr1": (np.array([10, 100]), np.array([20, 200]))}
    assert list(sp.points_in(arr, "chr1", np.array([5, 15, 50, 150]))) == [False, True, False, True]
    assert list(sp.points_in(arr, "chr1", np.array([5]), flank=5)) == [True]
    assert list(sp.spans_overlap(arr, "chr1", np.array([0, 25, 150]), np.array([12, 90, 160]))) == [True, False, True]
    rng = np.random.default_rng(0)
    s, ok = sp.place_in_mask(arr, "chr1", np.array([50] * 100), 1000, rng)
    assert ok.all() and ((s >= 100) & (s + 50 <= 200)).all()
