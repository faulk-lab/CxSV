"""calibration/literature_v14/scoring_code_digest.py: stable digest, sensitive to content, lists differing files."""
import importlib.util
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "..", "calibration", "literature_v14", "scoring_code_digest.py")


def _load():
    spec = importlib.util.spec_from_file_location("scoring_code_digest", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _tree(root, extra=""):
    m = _load()
    rels = [f"workflow/scripts/{s}.py" for s in m.SCRIPTS] + ["workflow/lib/cxsv_scoring.py", "config/scoring.yaml",
                                                            "config/calling.yaml"] + m.DRIVERS
    for rel in rels:
        p = os.path.join(root, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as fh:
            fh.write(f"# {rel}\n" + (extra if rel.endswith("score_cxsv.py") else ""))


def test_digest_stable_and_content_sensitive(tmp_path):
    m = _load()
    a, b = tmp_path / "a", tmp_path / "b"
    _tree(str(a)); _tree(str(b))
    da, pa = m.digest(str(a))
    db, _ = m.digest(str(b))
    assert da == db and len(pa) == len(m.SCRIPTS) + 1 + 2 + len(m.DRIVERS)
    with open(b / "workflow/scripts/score_cxsv.py", "a") as fh:
        fh.write("x = 1\n")
    db2, pb2 = m.digest(str(b))
    assert db2 != da
    assert [r for r in pa if pa[r] != pb2[r]] == ["workflow/scripts/score_cxsv.py"]


def test_cli_compare_lists_differing_file(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    _tree(str(a)); _tree(str(b), extra="title = 'Skein'\n")
    out = subprocess.run([sys.executable, SCRIPT, str(a), "--compare", str(b), "--out", str(tmp_path / "f.tsv")],
                         capture_output=True, text=True, check=True).stdout
    assert "identical\tFalse" in out and "differs\tworkflow/scripts/score_cxsv.py" in out
    assert (tmp_path / "f.tsv").read_text().startswith("path\tsha256\n")
