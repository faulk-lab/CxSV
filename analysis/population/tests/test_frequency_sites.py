"""Synthetic tests for CxSV site clustering and frequency helpers (lib/frequency.py)."""
import math

import numpy as np

from analysis.population.lib import frequency as fq


def J(svtype, p1, p2, chrom="chr1", chrom2=None, svlen=None):
    return {"svtype": svtype, "chrom1": chrom, "pos1": p1, "chrom2": chrom2 or chrom, "pos2": p2,
            "svlen": abs(p2 - p1) if svlen is None else svlen}


def call(key, ind, js, cls="DEL+INV", start=None, end=None, chrom="chr1"):
    starts = [j["pos1"] for j in js] or [start]
    ends = [j["pos2"] for j in js] or [end]
    return {"call_key": key, "individual_id": ind, "chrom": chrom, "start": min(starts) if start is None else start,
            "end": max(ends) if end is None else end, "cls": cls, "junctions": js}


def test_same_rearrangement_clusters_and_shifted_does_not():
    a = call("a", "I1", [J("DEL", 1000, 5000), J("INV", 5000, 9000)])
    b = call("b", "I2", [J("DEL", 1200, 5300), J("INV", 5300, 8800)])      # within 500 bp
    c = call("c", "I3", [J("DEL", 2000, 5000), J("INV", 5000, 9000)])      # DEL start 1 kb off
    sites = fq.cluster_cxsv_sites([a, b, c], tol=500, min_fraction=0.75)
    sizes = sorted(len(s["members"]) for s in sites)
    assert sizes == [1, 2]


def test_symmetry_member_with_extra_junctions_rejected():
    a = call("a", "I1", [J("DEL", 1000, 5000), J("INV", 5000, 9000)])
    # contains both of a's junctions plus two extra -> a->b = 1.0 but b->a = 0.5
    b = call("b", "I2", [J("DEL", 1000, 5000), J("INV", 5000, 9000), J("DUP", 20000, 30000), J("DEL", 40000, 41000)])
    assert len(fq.cluster_cxsv_sites([a, b], tol=500, min_fraction=0.75)) == 2
    assert len(fq.cluster_cxsv_sites([a, b], tol=500, min_fraction=0.5)) == 1


def test_type_aware():
    a = call("a", "I1", [J("DEL", 1000, 5000), J("INV", 5000, 9000)])
    b = call("b", "I2", [J("DUP", 1000, 5000), J("INV", 5000, 9000)])
    assert len(fq.cluster_cxsv_sites([a, b], tol=500, min_fraction=0.75)) == 2


def test_leader_based_no_chaining():
    # each consecutive call is 400 bp from the previous; the third is 800 bp from the leader
    calls = [call(k, f"I{i}", [J("DEL", 1000 + 400 * i, 9000 + 400 * i), J("INV", 20000 + 400 * i, 30000 + 400 * i)])
             for i, k in enumerate("abc")]
    sites = fq.cluster_cxsv_sites(calls, tol=500, min_fraction=0.75)
    assert sorted(len(s["members"]) for s in sites) == [1, 2]


def test_span_mode_for_cn_classes():
    cls = "CN_linked_gain"
    a = call("a", "I1", [], cls=cls, start=10_000, end=20_000)
    b = call("b", "I2", [], cls=cls, start=12_000, end=21_000)
    c = call("c", "I3", [], cls=cls, start=18_000, end=40_000)     # < 50 % reciprocal
    d = call("d", "I4", [], cls="CN_linked_loss", start=10_000, end=20_000)
    sites = fq.cluster_cxsv_sites([a, b, c, d], span_classes={cls, "CN_linked_loss"})
    assert sorted(len(s["members"]) for s in sites) == [1, 1, 2]
    assert all(s["mode"] == "span" for s in sites)


def test_deterministic_under_input_order():
    rng = np.random.default_rng(1)
    calls = []
    for i in range(60):
        base = int(rng.integers(0, 5)) * 50_000
        jit = int(rng.integers(-300, 300))
        calls.append(call(f"k{i}", f"I{i}", [J("DEL", base + 1000 + jit, base + 5000 + jit),
                                              J("INV", base + 5000 + jit, base + 9000)]))
    s1 = fq.cluster_cxsv_sites(calls)
    s2 = fq.cluster_cxsv_sites(list(reversed(calls)))
    norm = lambda ss: sorted(tuple(sorted(c["call_key"] for c, _ in s["members"])) for s in ss)
    assert norm(s1) == norm(s2)


def test_freq_bins():
    assert fq.freq_bin(1, 1498) == "singleton"
    assert fq.freq_bin(14, 1498) == "rare"
    assert fq.freq_bin(15, 1498) == "low"
    assert fq.freq_bin(75, 1498) == "common"
    assert fq.freq_bin(0, 1498) is None


def test_projection_preserves_site_count():
    counts = [1, 2, 5, 50, 100]
    p = fq.project_sfs(counts, n=200, m=20)
    assert math.isclose(p.sum(), len(counts))
    # a singleton out of 200 is seen in a 20-subsample with probability 0.1
    assert math.isclose(fq.project_sfs([1], 200, 20)[1], 0.1)


def test_prob_single_group():
    assert math.isclose(fq.prob_single_group(1, [3, 7]), 1.0)
    # 2 from {3,7}: (C(3,2)+C(7,2))/C(10,2) = (3+21)/45
    assert math.isclose(fq.prob_single_group(2, [3, 7]), 24 / 45)


def test_gst_and_sharing():
    assert math.isclose(fq.carrier_gst([0.2, 0.2, 0.2]), 0.0, abs_tol=1e-12)
    assert fq.carrier_gst([0.0, 1.0]) == 1.0
    assert fq.sharing_class({"A": 2, "B": 0, "C": 0}) == "private"
    assert fq.sharing_class({"A": 2, "B": 1, "C": 0}) == "shared"
    assert fq.sharing_class({"A": 2, "B": 1, "C": 4}) == "cosmopolitan"
