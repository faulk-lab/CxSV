"""Patient option panel_exclude_individuals (docs/SCORING.md "Panel exclusion").

Listed panel individuals are left out of panel matching as in the item-10
leave-one-out calibration: their junction carriers no longer count and they
leave the Panel_Individuals / Panel_Callable denominators. With the option
empty every output must be byte-identical to a run without it, and nothing in
the calling fingerprint may change.
"""
import json
import re
import subprocess
import sys

import yaml

import cxsv_fingerprint as fpm
import cxsv_matching as cm
from conftest import REPO
from test_panel_scripts import SCRIPTS, classify, panel_release, read
from test_release import write_masks

sys.path.insert(0, str(REPO / "workflow" / "scripts"))
import clinician_report as crep  # noqa: E402
import score_cxsv as scx  # noqa: E402

COMMON = [(10_000, 20_000, "INV"), (12_000, 25_000, "DEL"), (21_000, 30_000, "INV")]
RARE = [(100_000, 110_000, "INV"), (104_000, 118_000, "DUP")]
LOCI = [("chr1", 10_000, 30_000), ("chr1", 100_000, 120_000)]
JROWS = [(*j, "chr1:10000-30000") for j in COMMON] + [(*j, "chr1:100000-120000") for j in RARE]


def _panel(tmp_path):
    """A and B carry COMMON; C alone carries RARE (C is the 'host' to leave out)."""
    return panel_release(tmp_path, [
        ("A", "A", "ONT", [("chr1", 10_000, 30_000)], [(*j, "chr1:10000-30000") for j in COMMON]),
        ("B", "B", "ONT", [("chr1", 10_000, 30_000)], [(*j, "chr1:10000-30000") for j in COMMON]),
        ("C", "C", "PACBIO", [("chr1", 100_000, 120_000)], [(*j, "chr1:100000-120000") for j in RARE]),
    ])


def _status(rows):
    return [(r["Panel_Status"], r["Panel_Carriers"], r["Panel_Individuals"], r["Panel_Region_Carriers"])
            for r in rows]


def test_excluding_index_drops_carriers_and_keeps_sites():
    site = {"svtype": "DEL", "chrom1": "chr1", "chrom2": "chr1", "pos1": 1000, "pos2": 5000, "svlen": 4000,
            "min_pos1": 1000, "max_pos1": 1000, "min_pos2": 5000, "max_pos2": 5000, "min_svlen": 4000,
            "max_svlen": 4000, "carrier_set": {"A", "C"}}
    idx = cm.SiteIndex([site])
    j = {"svtype": "DEL", "chrom1": "chr1", "pos1": 1010, "chrom2": "chr1", "pos2": 5010, "svlen": 4000}
    assert cm.ExcludingIndex(idx, set()).query(j, 500, 0.5) == idx.query(j, 500, 0.5)
    hits = cm.ExcludingIndex(idx, {"C"}).query(j, 500, 0.5)
    assert len(hits) == 1 and hits[0]["carrier_set"] == {"A"} and hits[0]["n_excluded_carriers"] == 1
    assert site["carrier_set"] == {"A", "C"}                       # the release's site is not modified
    gone = cm.ExcludingIndex(idx, {"A", "C"}).query(j, 500, 0.5)
    assert len(gone) == 1 and gone[0]["carrier_set"] == set()      # still matches, carries nobody
    assert cm.junction_carriers(j, cm.ExcludingIndex(idx, {"A", "C"}), 500, 0.5)[0] == set()


def test_calibration_uses_the_same_excluding_index():
    sys.path.insert(0, str(REPO / "calibration" / "graded_privacy"))
    import gp_common
    assert gp_common.ExcludingIndex is cm.ExcludingIndex


def test_locus_whose_only_carrier_is_excluded_becomes_private(tmp_path):
    out = _panel(tmp_path)
    rows, res = classify(tmp_path, out, LOCI, JROWS)
    assert _status(rows) == [("public", "2", "3", "2"), ("public", "1", "3", "1")]
    rows, res = classify(tmp_path, out, LOCI, JROWS, exclude_individuals="C")
    assert _status(rows) == [("public", "2", "2", "2"), ("private", "0", "2", "0")]
    assert rows[1]["Panel_Junctions_Seen"] == "0" and rows[1]["Panel_Carriers_By_Platform"] == "none"
    assert rows[0]["Panel_Carrier_Freq"] == f"{2 / 2:.6f}"
    # the private table and BED now hold RARE
    assert res["bed"].read_text() == "chr1\t100000\t120000\n"
    js = read(res["junctions"])
    rare = [j for j in js if j["locus_id"] == "chr1:100000-120000"]
    assert [(j["panel_sites"], j["panel_carriers"], j["panel_status"], j["panel_af"]) for j in rare] == \
        [("1", "0", "private", "."), ("1", "0", "private", ".")]   # site kept, no carrier, AF counted C: '.'
    common = [j for j in js if j["locus_id"] == "chr1:10000-30000"]
    assert all(j["panel_af"] != "." for j in common)                # AF untouched where C does not carry


def test_excluding_one_of_two_carriers_keeps_the_locus_public_with_one(tmp_path):
    out = _panel(tmp_path)
    rows, _ = classify(tmp_path, out, LOCI, JROWS, exclude_individuals="A")
    assert _status(rows) == [("public", "1", "2", "1"), ("public", "1", "2", "1")]
    assert rows[0]["Panel_Carrier_Freq"] == f"{1 / 2:.6f}"
    rows, _ = classify(tmp_path, out, LOCI, JROWS, exclude_individuals="A,B")
    assert _status(rows)[0] == ("private", "0", "1", "0")


def test_callability_denominators_drop(tmp_path):
    out = _panel(tmp_path)
    whole = [("chr1", 0, 1_000_000)]
    masks = write_masks(tmp_path / "callability", {
        ("c", "A", "A", "ONT"): whole, ("c", "B", "B", "ONT"): whole, ("c", "C", "C", "PACBIO"): whole})
    rows, res = classify(tmp_path, out, LOCI, JROWS, callability_dir=masks, flank=100)
    assert [(r["Panel_Callable"], r["Panel_Individuals"]) for r in rows] == [("3", "3"), ("3", "3")]
    rows, res = classify(tmp_path, out, LOCI, JROWS, callability_dir=masks, flank=100, exclude_individuals="C")
    assert [(r["Panel_Callable"], r["Panel_Individuals"]) for r in rows] == [("2", "2"), ("2", "2")]
    assert {j["panel_callable"] for j in read(res["junctions"])} == {"2"}


def test_default_and_empty_option_are_byte_identical(tmp_path):
    out = _panel(tmp_path)
    whole = [("chr1", 0, 1_000_000)]
    masks = write_masks(tmp_path / "callability", {
        ("c", "A", "A", "ONT"): whole, ("c", "B", "B", "ONT"): whole, ("c", "C", "C", "PACBIO"): whole})
    _, res = classify(tmp_path, out, LOCI, JROWS, callability_dir=masks, flank=100)
    before = {k: p.read_bytes() for k, p in res.items()}
    _, res = classify(tmp_path, out, LOCI, JROWS, callability_dir=masks, flank=100, exclude_individuals="")
    assert {k: p.read_bytes() for k, p in res.items()} == before


def test_unknown_individual_stops_the_run(tmp_path):
    out = _panel(tmp_path)
    mt = tmp_path / "mt.tsv"
    mt.write_text("Chr\tStart\tEnd\nchr1\t10000\t30000\n")
    jt = tmp_path / "j.tsv"
    jt.write_text("chrom1\tpos1\tchrom2\tpos2\tsvtype\tsvlen\tlocus_id\tsupp_vec\tdosage\tn_reads\tread_names\n")
    r = subprocess.run([sys.executable, SCRIPTS / "classify_patient_cxsv.py", "--master-table", mt,
                        "--junctions", jt, "--panel-carriers", out["carriers"], "--panel-individuals", out["inds"],
                        "--panel-calls", out["calls"], "--exclude-individuals", "C,NOT_A_MEMBER",
                        "--out-all", tmp_path / "a", "--out-private", tmp_path / "p", "--out-bed", tmp_path / "b",
                        "--out-junctions", tmp_path / "j"], capture_output=True, text=True)
    assert r.returncode != 0 and "NOT_A_MEMBER" in r.stderr


# ─── reports ─────────────────────────────────────────────────────────────────
EXCL = {"individuals": ["HG00318"], "n_excluded": 1, "panel_individuals_release": 1583,
        "panel_individuals_used": 1582, "sample_individual_id": "HG00318",
        "cn_public_left_out": ["HG00318"], "cn_public_still_counted": []}


def test_score_report_states_the_exclusion_only_when_set():
    assert scx.panel_exclusion_lines({}) == []
    lines = scx.panel_exclusion_lines({"panel_exclusion": EXCL})
    assert "1 panel individual(s) left out of panel matching (HG00318" in lines[0]
    assert "1582 of 1583 individuals" in lines[0]
    assert "leaves out the same individual" in lines[1]
    other = dict(EXCL, sample_individual_id="PC1", cn_public_left_out=[], cn_public_still_counted=["HG00318"])
    assert "still counts HG00318" in scx.panel_exclusion_lines({"panel_exclusion": other})[1]


def test_clinician_report_row_only_when_set():
    from test_clinician_report import data, row
    D = data([row("chr1:1000-50000", "Tier2", 0.6)])
    labels = [r[0] for r in crep.qc_rows(D)]
    assert "Panel exclusion" not in labels
    blocks = crep.sample_blocks(D)
    assert "left out" not in json.dumps(blocks)
    D["P"]["panel_exclusion"] = EXCL
    rows = dict((r[0], r[1]) for r in crep.qc_rows(D))
    assert rows["Panel exclusion"].startswith("HG00318 left out of panel matching")
    assert "1,582 of 1,583" in rows["Panel exclusion"]
    assert "(1 left out)" in json.dumps(crep.sample_blocks(D))


# ─── workflow wiring and the fingerprint ────────────────────────────────────
def test_default_is_empty_and_option_is_not_fingerprinted():
    cfg = yaml.safe_load((REPO / "config" / "patient.yaml").read_text())
    assert cfg["panel_exclude_individuals"] == []
    assert "panel_exclude_individuals" not in fpm.CALLING_PARAM_KEYS
    touched = {"scripts/classify_patient_cxsv.py", "rules/patient_private.smk", "rules/patient_scoring.smk",
               "scripts/score_cxsv.py", "scripts/clinician_report.py", "lib/cxsv_matching.py"}
    assert not touched & set(fpm.CALLING_CODE)


def test_rule_passes_the_option_only_when_set():
    smk = (REPO / "workflow" / "rules" / "patient_private.smk").read_text()
    assert re.search(r'exclude\s*=\s*\(f"--exclude-individuals .*" if PANEL_EXCLUDE else ""\)', smk)
    assert "{params.exclude}" in smk
    sc = (REPO / "workflow" / "rules" / "patient_scoring.smk").read_text()
    assert 'if excl:' in sc and 'body["panel_exclusion"] = excl' in sc
