"""Unit tests for lib/structure.py (synthetic junctions)."""
from analysis.population.lib import structure


def J(c1, p1, c2, p2, t, l=".", sv="110"):
    return {"chrom1": c1, "pos1": p1, "chrom2": c2, "pos2": p2, "svtype": t, "svlen": l, "supp_vec": sv}


def test_isolated_small_indels_have_core_of_one():
    js = [J("chr1", 1000, "chr1", 1070, "DEL", 70), J("chr1", 20000, "chr1", 20300, "DEL", 300),
          J("chr1", 45000, "chr1", 45120, "DEL", 120)]
    s = structure.core_summary(js)
    assert s["core_size"] == 1 and s["n_junctions"] == 3


def test_del_inv_with_shared_breakends_is_linked():
    js = [J("chr1", 10000, "chr1", 15000, "DEL", 5000),
          J("chr1", 15200, "chr1", 40000, "INV", 24800, "011"),
          J("chr1", 90000, "chr1", 90050, "DEL", 50, "001")]
    s = structure.core_summary(js)
    assert s["core_size"] == 2 and s["core_orient"] == 1 and s["core_large"] == 2
    assert s["core_multicaller"] == 2 and s["core_types"] == "DEL,INV"


def test_nested_spans_link_without_close_breakends():
    js = [J("chr2", 100000, "chr2", 300000, "INV", 200000), J("chr2", 150000, "chr2", 160000, "DEL", 10000)]
    assert structure.core_summary(js)["core_size"] == 2


def test_inter_chromosomal_breakends_link_on_either_side():
    js = [J("chr3", 5000, "chr7", 80000, "BND"), J("chr7", 80400, "chr7", 95000, "DEL", 14600)]
    s = structure.core_summary(js)
    assert s["core_size"] == 2 and s["core_inter"] is True


def test_empty_locus():
    s = structure.core_summary([])
    assert s["core_size"] == 0 and s["n_junctions"] == 0


def test_n_callers():
    assert structure.n_callers("101") == 2 and structure.n_callers("001") == 1
