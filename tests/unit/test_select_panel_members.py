"""scripts/select_panel_members.py: panel-v1.4 membership (one genome per individual,
selected first, then library-QC-flagged selections dropped)."""
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import select_panel_members as spm  # noqa: E402

HEAD = ["sample_id", "alignment", "index", "individual_id", "platform", "coverage_x", "coverage_source", "passes_17x"]


def _sheet(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(HEAD)
        for sid, ind, cov in rows:
            w.writerow([sid, f"/d/{sid}.bam", f"/d/{sid}.bam.bai", ind, "ONT", cov, "x", "yes"])


def _fixture(tmp_path):
    sh = tmp_path / "sheets"; sh.mkdir()
    # LRSC: A1 (flagged, highest coverage of individual A), B1, GM00003 (= NA00003), D1 tie
    _sheet(sh / "LRSC.tsv", [("A1", "HG00001", 40), ("B1", "HG00002", 20), ("GM00003", "GM00003", 30), ("D1", "HG00004", 25)])
    # 1019: A2 (unflagged, lower coverage), B2 (higher than B1), NA00003 (lower), D2 tie
    _sheet(sh / "ONT1019.tsv", [("A2", "HG00001", 18), ("B2", "HG00002", 30), ("NA00003", "NA00003", 10), ("D2", "HG00004", 25)])
    flags = tmp_path / "flags.tsv"
    flags.write_text("cohort\tsample_id\tgroup\nLRSC\tA1\tR10\nONT1019\tNA00003\t1019\n")
    strata = tmp_path / "strata.tsv"
    strata.write_text("cohort\tsample_id\tcn_stratum\n" + "".join(
        f"LRSC\t{s}\tONT_LRSC_R10\n" for s in ("A1", "B1", "GM00003", "D1")) + "".join(
        f"ONT1019\t{s}\tONT_1kGP_1019\n" for s in ("A2", "B2", "NA00003", "D2")))
    return sh, flags, strata


def test_select_first_then_drop_flagged(tmp_path):
    sh, flags, strata = _fixture(tmp_path)
    out = tmp_path / "out"
    rc = spm.main(["--sheets-dir", str(sh), "--flags", str(flags), "--strata", str(strata),
                   "--members-out", str(out / "m.tsv"), "--status-out", str(out / "s.tsv"),
                   "--sheets-out", str(out / "sheets")])
    assert rc == 0
    members = {(r["cohort"], r["sample_id"]) for r in spm.read_tsv(out / "m.tsv")}
    # HG00001: A1 selected (40x) and flagged -> individual dropped, A2 NOT promoted
    # HG00002: B2 (30x); NA00003: GM00003 (30x, normalised id), its flagged 10x library irrelevant
    # HG00004: tie at 25x -> platform priority ONT_LRSC_R10 before ONT_1kGP_1019 -> D1
    assert members == {("ONT1019", "B2"), ("LRSC", "GM00003"), ("LRSC", "D1")}
    st = {r["sample_id"]: r["status"] for r in spm.read_tsv(out / "s.tsv")}
    assert st["A1"] == "selected_flagged" and st["A2"] == "not_selected" and st["NA00003"] == "not_selected"
    ind = {r["sample_id"]: r["individual_id"] for r in spm.read_tsv(out / "m.tsv")}
    assert ind["GM00003"] == "NA00003"
    kept = [r["sample_id"] for r in spm.read_tsv(out / "sheets" / "LRSC.tsv")]
    assert kept == ["GM00003", "D1"]                                  # registry row order kept
    assert list(spm.read_tsv(out / "sheets" / "LRSC.tsv")[0]) == HEAD  # every column kept


def test_population_cross_check(tmp_path):
    sh, flags, strata = _fixture(tmp_path)
    pop = tmp_path / "libraries.tsv"
    rows = [("ONT1019", "B2", "True", "False"), ("LRSC", "GM00003", "True", "False"),
            ("LRSC", "D1", "True", "False"), ("LRSC", "A1", "True", "True")]
    pop.write_text("cohort\tsample_id\tselected\tlibrary_qc_flag\n" + "".join("\t".join(r) + "\n" for r in rows))
    args = ["--sheets-dir", str(sh), "--flags", str(flags), "--strata", str(strata),
            "--members-out", str(tmp_path / "m.tsv"), "--status-out", str(tmp_path / "s.tsv"),
            "--population-libraries", str(pop)]
    assert spm.main(args) == 0
    pop.write_text(pop.read_text().replace("LRSC\tD1\tTrue", "LRSC\tD1\tFalse"))
    assert spm.main(args) == 1
