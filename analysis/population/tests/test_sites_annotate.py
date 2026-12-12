"""Unit tests for lib/sites.py and lib/annotate.py (synthetic data)."""
from analysis.population.lib import annotate, sites


def J(c1, p1, c2, p2, t, l="."):
    return {"chrom1": c1, "pos1": p1, "chrom2": c2, "pos2": p2, "svtype": t, "svlen": l}


def test_junction_match_type_aware_and_tolerance():
    a = J("chr1", 1000, "chr1", 5000, "DEL", 4000)
    assert sites.junction_match(a, J("chr1", 1400, "chr1", 5300, "DEL", 3900))
    assert not sites.junction_match(a, J("chr1", 1600, "chr1", 5000, "DEL", 3400))
    assert not sites.junction_match(a, J("chr1", 1000, "chr1", 5000, "INV", 4000))


def test_ins_length_ratio():
    a = J("chr2", 100, "chr2", 100, "INS", 100)
    assert sites.junction_match(a, J("chr2", 120, "chr2", 120, "INS", 150))
    assert not sites.junction_match(a, J("chr2", 120, "chr2", 120, "INS", 400))


def test_call_match_fraction():
    idx = sites.JunctionIndex([J("chr1", 1000, "chr1", 5000, "DEL", 4000), J("chr1", 5100, "chr1", 9000, "INV", 3900)])
    core = [J("chr1", 1010, "chr1", 5010, "DEL", 4000), J("chr1", 5090, "chr1", 9020, "INV"), J("chr1", 20000, "chr1", 30000, "DUP")]
    assert abs(sites.call_match_fraction(core, idx) - 2 / 3) < 1e-9


def test_breakend_support_and_shift_null():
    bi = sites.BreakendIndex([J("chr3", 10000, "chr3", 20000, "INV")])
    j = J("chr3", 10200, "chr3", 19900, "DEL")
    assert sites.junction_supported(j, bi, 500)
    assert not sites.junction_supported(j, bi, 500, shift=50000)
    assert not sites.junction_supported(J("chr3", 10200, "chr4", 19900, "BND"), bi, 500)


def test_interval_set_merge_contains_overlap():
    s = annotate.IntervalSet([("chr1", 100, 200), ("chr1", 150, 300), ("chr1", 1000, 1100)])
    assert s.contains("chr1", 250) and not s.contains("chr1", 500)
    assert s.contains("chr1", 990, flank=20)
    assert s.overlap_bp("chr1", 0, 1050) == 250
    assert not s.contains("chr2", 150)


def test_named_intervals(tmp_path):
    p = tmp_path / "g.bed"
    p.write_text("chr1\t100\t500\tA,B\nchr1\t1000\t2000\tC\n")
    n = annotate.NamedIntervals(p)
    assert n.overlapping("chr1", 450, 1200) == ["A", "B", "C"]
    assert n.overlapping("chr1", 600, 900) == []


def test_subtelomere(tmp_path):
    fai = tmp_path / "r.fai"
    fai.write_text("chr1\t10000000\t0\t60\t61\n")
    s = annotate.subtelomere_set(fai, 500000)
    assert s.contains("chr1", 100) and s.contains("chr1", 9900000) and not s.contains("chr1", 5000000)


def test_truth_index_dup_as_ins():
    ti = sites.TruthIndex([J("chr5", 10000, "chr5", 10000, "INS", 5000)])
    dup = J("chr5", 10100, "chr5", 15100, "DUP", 5000)
    assert ti.supported(dup, 500)                      # length-aware
    assert not ti.supported(dup, 500, how="breakend")  # second end far from any breakend
    assert not ti.supported(J("chr5", 10100, "chr5", 40100, "DUP", 30000), 500)  # length mismatch
    assert not ti.supported(J("chr5", 10100, "chr5", 15100, "DEL", 5000), 500)   # DEL never via INS
    assert not ti.supported(dup, 500, shift=50000)


def test_truth_index_bnd_intra_and_inter():
    ti = sites.TruthIndex([J("chr6", 1000, "chr6", 1000, "INS", 3000), J("chr6", 50000, "chr6", 90000, "INV", 40000)])
    assert ti.supported(J("chr6", 1100, "chr6", 4100, "BND"), 500)
    assert ti.supported(J("chr6", 50200, "chr6", 89800, "BND"), 500)
    assert not ti.supported(J("chr6", 1100, "chr9", 4100, "BND"), 500)
