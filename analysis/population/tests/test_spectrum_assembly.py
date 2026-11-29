"""Synthetic tests for lib/spectrum_assembly.py (contig-alignment adjudication)."""
from analysis.population.lib import spectrum_assembly as sa

P = {"tol_bp": 1000, "ins_len_ratio": 0.5, "min_indel_bp": 50, "span_flank_bp": 2000}


def J(t, c1, p1, c2, p2, svlen=None):
    return {"svtype": t, "chrom1": c1, "pos1": p1, "chrom2": c2, "pos2": p2, "svlen": svlen}


def del_inv_contig():
    """Contig = A(+) [0,10k) | B(-) [10k,15k) | D(+) [17k,30k); [15k,17k) deleted."""
    q = "ctg1"
    a, _ = sa.split_alignment(q, "chr1", 0, "+", sa.cigar_tuples("10000M18000S"))
    b, _ = sa.split_alignment(q, "chr1", 10000, "-", sa.cigar_tuples("13000S5000M10000S"))
    d, _ = sa.split_alignment(q, "chr1", 17000, "+", sa.cigar_tuples("15000S13000M"))
    return a + b + d


def test_reverse_strand_forward_coordinates():
    b, qlen = sa.split_alignment("q", "chr1", 10000, "-", sa.cigar_tuples("13000S5000M10000S"))
    assert qlen == 28000 and (b[0].qs, b[0].qe) == (10000, 15000)
    assert b[0].entry == ("chr1", 15000) and b[0].exit == ("chr1", 10000)


def test_cigar_deletion_splits_block():
    bl, _ = sa.split_alignment("q", "chr1", 0, "+", sa.cigar_tuples("1000M30D1000M2000D1000M"))
    assert len(bl) == 2 and bl[0].re == 2030 and bl[1].rs == 4030
    v = sa.HaplotypeView(bl)
    assert v.match(J("DEL", "chr1", 2030, "chr1", 4030), 1000, 0.5, 50) is not None


def test_del_inv_supported_and_null_not():
    v = sa.HaplotypeView(del_inv_contig())
    calls = [J("INV", "chr1", 10000, "chr1", 15000), J("DEL", "chr1", 10000, "chr1", 17000)]
    r = sa.haplotype_result(v, calls, P)
    assert r["n_matched"] == 2 and not r["all_spanned"]
    n = sa.haplotype_result(v, calls, P, shift=20000)
    assert n["n_matched"] == 0


def test_collinear_haplotypes_contradict():
    ref, _ = sa.split_alignment("ctg", "chr1", 0, "+", sa.cigar_tuples("40000M"))
    v = sa.HaplotypeView(ref)
    calls = [J("INV", "chr1", 10000, "chr1", 15000)]
    h = sa.haplotype_result(v, calls, P)
    assert h["all_spanned"] and h["n_matched"] == 0
    assert sa.classify_call([h, h], 2, 0.5) == ("CONTRADICTED", "")
    assert sa.classify_call([h], 2, 0.5) == ("UNRESOLVED", "one_haplotype_only")
    assert sa.classify_call([h], sa.expected_haplotypes("male", {"chrX"}), 0.5)[0] == "CONTRADICTED"


def test_supported_beats_collinear_other_haplotype():
    alt = sa.haplotype_result(sa.HaplotypeView(del_inv_contig()), [J("INV", "chr1", 10000, "chr1", 15000)], P)
    ref = sa.haplotype_result(sa.HaplotypeView(sa.split_alignment("c", "chr1", 0, "+", sa.cigar_tuples("40000M"))[0]),
                              [J("INV", "chr1", 10000, "chr1", 15000)], P)
    assert sa.classify_call([alt, ref], 2, 0.5) == ("SUPPORTED", "")


def test_tandem_dup_as_insertion():
    bl, _ = sa.split_alignment("q", "chr2", 0, "+", sa.cigar_tuples("20000M6000I20000M"))
    v = sa.HaplotypeView(bl)
    m = v.match(J("DUP", "chr2", 14000, "chr2", 20000), 1000, 0.5, 50)
    assert m is not None and m[2] == "insertion"
    assert v.match(J("DUP", "chr2", 19000, "chr2", 20000), 1000, 0.5, 50) is None   # length mismatch


def test_translocation_and_sa_parsing():
    q = "t"
    a, _ = sa.split_alignment(q, "chr3", 5000, "+", sa.cigar_tuples("5000M5000S"))
    b, _ = sa.split_alignment(q, "chr7", 100000, "+", sa.cigar_tuples("5000S5000M"))
    v = sa.HaplotypeView(a + b)
    assert v.match(J("BND", "chr7", 100000, "chr3", 10000), 1000, 0.5, 50) is not None
    assert sa.parse_sa("chr1,101,-,50S100M,60,0;") == [("chr1", 100, "-", "50S100M")]
    assert sa.ref_len("10S5M3D2I4M") == 12


def test_contained_redundant_block_dropped_and_mechanism():
    big = sa.Block("q", 0, 10000, "chr1", 0, 10000, "+")
    small = sa.Block("q", 2000, 3000, "chr5", 0, 1000, "+")
    nxt = sa.Block("q", 9995, 20000, "chr1", 50000, 60005, "+")
    adj = sa.contig_adjacencies([big, small, nxt])
    assert len(adj) == 1 and adj[0].gap == -5
    assert sa.junction_mechanism(-5, "adjacency") == "microhomology 1-20 bp"
    assert sa.junction_mechanism(0, "adjacency") == "blunt"
    bl, _ = sa.split_alignment("q", "chr1", 0, "+", sa.cigar_tuples("1000M2000D1000M"))
    a = sa.HaplotypeView(bl).adj[0]
    assert a.a.rec == a.b.rec and sa.junction_mechanism(a.gap, "adjacency", True) == "within-alignment indel"


def test_windows_merge():
    w = sa.call_windows([J("DEL", "chr1", 100000, "chr1", 130000), J("BND", "chr1", 400000, "chr2", 5)], 50000)
    assert ("chr1", 50000, 180000) in w and ("chr2", 0, 50005) in w and len(w) == 3
