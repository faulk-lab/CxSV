"""Gene-dosage segment rule (workflow/lib/cxsv_scoring.affected_genes).

Adjacent same-direction copy-number segments are merged into one run before a gene is
tested for being wholly lost / gained, with the region-dosage rule (merge_runs, max gap
2 x margin_bp). Found by the HG00318 positive control on panel-v1.4: event L01 (PLP1
duplication-triplication) split into adjacent 3- and 4-copy segments whose boundary
fell inside PLP1, so PLP1 lost its TS 3 points.
"""
import random

import yaml

import cxsv_scoring as sc
from conftest import REPO

W = yaml.safe_load((REPO / "config/scoring.yaml").read_text())["weights"]
M = 200                                    # copy_number.margin_bp (config/scoring.yaml)
DOSAGE = {"TSG": {"hi": "0", "ts": "3"}, "HIG": {"hi": "3", "ts": "0"}}


def idx(*genes):
    return sc.IntervalIndex([(c, s, e, g) for c, s, e, g in genes])


def seg(c, left_bk, right_bk):
    """A depth segment between two breakends, trimmed by margin_bp at both ends."""
    return (c, left_bk + M, right_bk - M)


def old_rule(genes, losses, gains, bk, margin):
    """The rule before the fix: a gene must lie wholly inside ONE segment."""
    out = {}
    for mode, ivs in (("lost", losses), ("gained", gains)):
        for c, s, e in ivs:
            for gs, ge, g in genes.overlapping(c, s, e):
                if gs >= s - margin and ge <= e + margin:
                    out.setdefault(g, mode)
    for c, p in bk:
        for gs, ge, g in genes.overlapping(c, p - 1, p):
            out.setdefault(g, "broken")
    return out


def test_gene_across_3_4_copy_step_inside_one_gain_is_gained():
    genes = idx(("chrX", 105_000, 115_000, "TSG"))
    gains = [seg("chrX", 100_000, 110_000), seg("chrX", 110_000, 120_000)]   # CN 3 | CN 4
    assert old_rule(genes, [], gains, [], M) == {}                           # the defect
    aff = sc.affected_genes(genes, [], gains, [], M)
    assert aff == {"TSG": "gained"}
    f = sc.f_gene_dosage(aff, DOSAGE, {}, W["gene_dosage"])
    assert f.points == 1.0 and "TS 3" in f.rule


def test_unsplit_bins_with_zero_gap_also_merge():
    # 10 kb CN-track bins: the step can fall between untrimmed, touching segments
    genes = idx(("chrX", 102_223_462, 102_239_585, "TSG"))
    gains = [("chrX", 102_150_000, 102_226_000), ("chrX", 102_226_000, 102_300_000)]
    assert sc.affected_genes(genes, [], gains, [], M) == {"TSG": "gained"}


def test_gene_across_gain_neutral_boundary_unchanged():
    genes = idx(("chr7", 105_000, 115_000, "TSG"))
    gains = [seg("chr7", 100_000, 110_000)]               # 110-120 kb is copy-neutral
    assert sc.affected_genes(genes, [], gains, [], M) == {}
    bk = [("chr7", 110_000)]
    assert sc.affected_genes(genes, [], gains, bk, M) == {"TSG": "broken"} == old_rule(genes, [], gains, bk, M)


def test_gene_across_cn1_cn0_step_inside_one_loss_is_lost():
    genes = idx(("chr15", 105_000, 115_000, "HIG"))
    losses = [seg("chr15", 100_000, 110_000), seg("chr15", 110_000, 120_000)]   # CN 1 | CN 0
    bk = [("chr15", 110_000)]                           # a breakend at the step, inside the gene
    assert old_rule(genes, losses, [], bk, M) == {"HIG": "broken"}
    aff = sc.affected_genes(genes, losses, [], bk, M)
    assert aff == {"HIG": "lost"}
    assert sc.f_gene_dosage(aff, DOSAGE, {}, W["gene_dosage"]).points == 1.0


def test_gains_separated_by_neutral_are_not_merged():
    genes = idx(("chr2", 105_000, 125_000, "TSG"), ("chr2", 101_000, 109_000, "IN1"))
    gains = [seg("chr2", 100_000, 110_000), seg("chr2", 120_000, 130_000)]   # neutral 110-120 kb
    assert sc.affected_genes(genes, [], gains, [], M) == {"IN1": "gained"}


def test_gain_next_to_loss_is_not_merged():
    genes = idx(("chr3", 105_000, 115_000, "TSG"))
    gains, losses = [seg("chr3", 100_000, 110_000)], [seg("chr3", 110_000, 120_000)]
    assert sc.affected_genes(genes, losses, gains, [], M) == {}
    assert sc.affected_genes(genes, losses, gains, [("chr3", 110_000)], M) == {"TSG": "broken"}


def test_merge_gap_tolerance_is_two_margins_and_per_chromosome():
    genes = idx(("chr4", 105_000, 115_000, "TSG"))
    touching = [("chr4", 100_000, 109_800), ("chr4", 110_200, 120_000)]      # gap 400 = 2 x margin
    apart = [("chr4", 100_000, 109_800), ("chr4", 110_201, 120_000)]         # gap 401
    assert sc.affected_genes(genes, [], touching, [], M) == {"TSG": "gained"}
    assert sc.affected_genes(genes, [], apart, [], M) == {}
    other = [("chr4", 100_000, 110_000), ("chr5", 110_000, 120_000)]
    assert sc.affected_genes(genes, [], other, [], M) == {}


def test_single_segment_cases_unchanged():
    genes = idx(("chr1", 1_000, 5_000, "A"), ("chr1", 20_000, 30_000, "B"), ("chr1", 50_000, 60_000, "C"),
                ("chr1", 9_900, 12_000, "D"))
    gains = [("chr1", 800, 10_000)]
    losses = [("chr1", 19_900, 30_100)]
    bk = [("chr1", 55_000), ("chr1", 2_000)]
    exp = {"A": "gained", "B": "lost", "C": "broken"}   # D overhangs the gain by 2 kb: not affected
    assert sc.affected_genes(genes, losses, gains, bk, M) == exp == old_rule(genes, losses, gains, bk, M)


def test_identical_to_old_rule_when_no_segments_are_adjacent():
    rng = random.Random(7)
    for _ in range(300):
        pos, ivs = 0, []
        for _ in range(rng.randint(0, 6)):
            pos += rng.randint(2 * M + 1, 30_000)           # never within 2 x margin of the last one
            end = pos + rng.randint(1_000, 40_000)
            ivs.append(("chr9", pos, end))
            pos = end
        rng.shuffle(ivs)
        cut = rng.randint(0, len(ivs))
        losses, gains = ivs[:cut], ivs[cut:]
        genes = idx(*[("chr9", s, s + rng.randint(100, 30_000), f"G{i}")
                      for i, s in enumerate(rng.randint(0, pos + 10_000) for _ in range(40))])
        bk = [("chr9", rng.randint(0, pos + 10_000)) for _ in range(rng.randint(0, 5))]
        assert sc.affected_genes(genes, losses, gains, bk, M) == old_rule(genes, losses, gains, bk, M)


DOSAGE2 = {"TSG": {"hi": "1", "ts": "3"}, "HIG": {"hi": "3", "ts": "0"}, "LOW": {"hi": "1", "ts": "0"}}


def pts(dosage):
    return lambda g, m: sc.gene_points(m, dosage.get(g, {}).get("hi"), dosage.get(g, {}).get("ts"),
                                       None, W["gene_dosage"])[0]


def test_broken_gene_inside_a_gain_run_keeps_the_larger_of_hi_and_ts():
    # a breakend at the 3 -> 4 step lies inside each gene; both genes are wholly inside the run
    genes = idx(("chr19", 105_000, 115_000, "HIG"), ("chr19", 108_000, 112_000, "TSG"),
                ("chr19", 109_000, 111_000, "LOW"))
    gains = [seg("chr19", 100_000, 110_000), seg("chr19", 110_000, 120_000)]
    bk = [("chr19", 110_000)]
    old = old_rule(genes, [], gains, bk, M)
    assert old == {"HIG": "broken", "TSG": "broken", "LOW": "broken"}
    new = sc.affected_genes(genes, [], gains, bk, M, pts(DOSAGE2))
    assert new == {"HIG": "broken", "TSG": "gained", "LOW": "broken"}   # HI 3 0.90 > TS 0; TS 3 1.00 > HI 1; tie
    assert sc.affected_genes(genes, [], gains, bk, M) == old           # without points: broken wins


def test_gene_points_never_drop_and_genes_are_never_lost():
    rng = random.Random(11)
    hs = ["0", "1", "2", "3", "30", "40", None]
    for _ in range(300):
        pos, segs = 0, []
        for _ in range(rng.randint(1, 7)):
            pos += rng.choice([0, 2 * M, rng.randint(2 * M + 1, 20_000)])  # adjacent or apart
            end = pos + rng.randint(1_000, 30_000)
            segs.append((("chr8", pos, end), rng.choice(["lost", "gained"])))
            pos = end
        losses = [iv for iv, m in segs if m == "lost"]
        gains = [iv for iv, m in segs if m == "gained"]
        gl = [("chr8", s, s + rng.randint(100, 40_000), f"G{i}")
              for i, s in enumerate(rng.randint(0, pos) for _ in range(30))]
        dos = {g: {"hi": rng.choice(hs), "ts": rng.choice(hs)} for *_, g in gl}
        genes = idx(*gl)
        bk = [("chr8", rng.randint(0, pos)) for _ in range(rng.randint(0, 6))]
        old = old_rule(genes, losses, gains, bk, M)
        new = sc.affected_genes(genes, losses, gains, bk, M, pts(dos))
        assert set(old) <= set(new)
        p = pts(dos)
        for g, m in old.items():
            assert p(g, new[g]) >= p(g, m)
        for g in set(new) - set(old):
            assert new[g] in ("lost", "gained")

