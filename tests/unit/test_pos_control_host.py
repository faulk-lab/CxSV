"""Positive-control host generators (tests/positive_control): read-model statistics
(train_read_model.py) and the host @SQ-order handling of simulate_and_splice.py.
Pure Python (no samtools, badread or pysam needed)."""
import sys

import pytest

from conftest import REPO

sys.path.insert(0, str(REPO / "tests" / "positive_control"))

import simulate_and_splice as ss   # noqa: E402
import train_read_model as tr      # noqa: E402


def paf(name, qlen, qs, qe, matches, blen, mapq, tp="P"):
    return "\t".join(map(str, [name, qlen, qs, qe, "+", "chr1", 1000, 0, blen, matches, blen, mapq,
                               f"tp:A:{tp}", "cg:Z:1M"])) + "\n"


def test_paf_identities_filters_primary_mapq_and_coverage():
    lines = [paf("a", 1000, 0, 1000, 980, 1000, 60),          # kept: 98 %
             paf("a", 1000, 0, 300, 300, 300, 60, tp="S"),    # secondary/supplementary: ignored
             paf("b", 1000, 0, 1000, 990, 1000, 19),          # MAPQ < 20
             paf("c", 1000, 0, 850, 850, 850, 60),            # query coverage 0.85 < 0.9
             paf("d", 1000, 50, 950, 891, 900, 20)]           # coverage 0.9, MAPQ 20: kept, 99 %
    ids = tr.paf_identities(lines)
    assert ids == {"a": pytest.approx(98.0), "d": pytest.approx(99.0)}


def test_length_and_identity_stats():
    assert tr.n50([10, 20, 30, 40]) == 30
    st = tr.length_stats([100, 200, 300, 400])
    assert st["mean_len"] == 250 and st["n50"] == 300 and st["reads"] == 4
    ist = tr.identity_stats([90.0] * 10 + [100.0] * 990)
    assert ist["identity_p99.5"] == 100.0 and ist["identity_max_sim"] == tr.IDENTITY_CAP
    assert tr.identity_stats([95.0, 97.0, 99.0])["identity_max_sim"] == 97.0   # p99.5 = index int(0.995 * 2)


def test_read_orientation_and_mean_q():
    assert tr.to_read_orientation(0, "AACG", "!#%'") == ("AACG", "!#%'")
    assert tr.to_read_orientation(16, "AACG", "!#%'") == ("CGTT", "'%#!")
    assert tr.mean_q("!+") == pytest.approx(5.0)


HS1 = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chrX\tLN:50\n@SQ\tSN:chr2\tLN:80\n" \
      "@RG\tID:sim\tSM:pc\n@PG\tID:minimap2\tPN:minimap2\n"
HOST = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:80\n@SQ\tSN:chrX\tLN:50\n" \
       "@PG\tID:minimap2\tPN:minimap2\tVN:2.24-r1122\n"


def test_host_order_header():
    assert ss.host_order_header(HS1, HS1) is None
    hdr = ss.host_order_header(HOST, HS1)
    lines = hdr.splitlines()
    assert lines[0].startswith("@HD")
    assert [ln.split("\t")[1] for ln in lines if ln.startswith("@SQ")] == ["SN:chr1", "SN:chr2", "SN:chrX"]
    assert "@RG\tID:sim\tSM:pc" in lines              # simulated read group kept
    assert not any("VN:2.24" in ln for ln in lines)   # host @PG not copied


def test_host_order_header_rejects_other_contigs():
    with pytest.raises(ValueError):
        ss.host_order_header(HOST.replace("LN:50", "LN:51"), HS1)
