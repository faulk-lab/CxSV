"""Synthetic tests for the constraint-permutation helpers and the callable-mask sweep."""
import numpy as np

from analysis.population.lib import frequency as fq
from analysis.population.scripts.frequency_callable_mask import depth_runs, runs_at_least


def test_merged_intervals_overlap_and_contains():
    iv = fq.MergedIntervals([("c", 10, 20), ("c", 15, 30), ("c", 50, 60)])
    assert iv.s["c"].tolist() == [10, 50] and iv.e["c"].tolist() == [30, 60]
    got = iv.overlaps("c", [0, 0, 29, 30, 45, 55], [10, 11, 31, 50, 70, 56])
    assert got.tolist() == [False, True, True, False, True, True]
    assert iv.contains("c", [9, 10, 29, 30]).tolist() == [False, True, True, False]
    assert not iv.overlaps("other", [0], [100]).any()


def test_subtract_and_intersect():
    a = fq.MergedIntervals([("c", 0, 100)])
    b = fq.MergedIntervals([("c", 10, 20), ("c", 50, 60)])
    assert list(zip(a.subtract(b).s["c"], a.subtract(b).e["c"])) == [(0, 10), (20, 50), (60, 100)]
    assert a.intersect(b).total_bp() == 20
    assert a.subtract(b).total_bp() + a.intersect(b).total_bp() == 100


def test_span_placer_keeps_both_ends_in_mask():
    mask = fq.MergedIntervals([("c", 0, 1000), ("c", 5000, 6000)])
    pl = fq.SpanPlacer(mask, {"c": 10_000}, max_tries=200)
    rng = np.random.default_rng(0)
    spans = np.full(2000, 4500)
    st = pl.place("c", spans, rng)
    assert mask.contains("c", st).all()
    assert mask.contains("c", st + spans - 1).all()
    assert pl.n_fallback == 0


def test_span_placer_fallback_counted():
    mask = fq.MergedIntervals([("c", 0, 100)])
    pl = fq.SpanPlacer(mask, {"c": 1000}, max_tries=3)
    pl.place("c", np.array([5000]), np.random.default_rng(0))
    assert pl.n_fallback == 1


def test_callable_depth_sweep():
    starts = np.array([0, 5, 8])
    ends = np.array([10, 12, 9])
    u, d = depth_runs(starts, ends)
    assert runs_at_least(u, d, 2) == [(5, 10)]
    assert runs_at_least(u, d, 1) == [(0, 12)]
    assert runs_at_least(u, d, 3) == [(8, 9)]
