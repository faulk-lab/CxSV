"""Unit tests for the release-pin check (synthetic release directory)."""
import json

import pytest
import yaml

from analysis.population.lib import popcfg


def _release(tmp_path, rid="cxsv-panel-x", fp="f" * 64, tag="panel-vX"):
    rdir = tmp_path / "release"
    rdir.mkdir()
    (rdir / "release.json").write_text(json.dumps(
        {"release_id": rid, "source": {"git_tag": tag}, "calling_fingerprint": {"sha256": fp}}))
    (rdir / "release_manifest.tsv").write_text("file\tbytes\tsha256\n")
    return rdir


def _cfg(tmp_path, rdir, **pin):
    cfg = {"release": {"release_id": "cxsv-panel-x", "git_tag": "panel-vX",
                       "calling_fingerprint": "f" * 64, "release_manifest_sha256": None, **pin},
           "paths": {"release_dir": str(rdir), "registry_dir": str(tmp_path),
                     "external_catalogues": str(tmp_path), "library_qc_flags": "x.tsv"},
           "individuals": {"pedigree": "ped.txt"}, "comparators": {"a": "A/a.vcf.gz"}}
    p = tmp_path / "c.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return popcfg.load_config(p)


def test_pin_passes_and_reports_manifest_sha(tmp_path):
    rdir = _release(tmp_path)
    obs = popcfg.check_release_pin(_cfg(tmp_path, rdir))
    assert obs["release_id"] == "cxsv-panel-x"
    assert len(obs["release_manifest_sha256"]) == 64


def test_pin_rejects_other_release(tmp_path):
    rdir = _release(tmp_path, rid="cxsv-panel-y")
    with pytest.raises(popcfg.ReleasePinError, match="release_id"):
        popcfg.check_release_pin(_cfg(tmp_path, rdir))


def test_pin_rejects_changed_manifest(tmp_path):
    rdir = _release(tmp_path)
    with pytest.raises(popcfg.ReleasePinError, match="manifest"):
        popcfg.check_release_pin(_cfg(tmp_path, rdir, release_manifest_sha256="0" * 64))


def test_relative_paths_resolved(tmp_path):
    cfg = _cfg(tmp_path, _release(tmp_path))
    assert cfg["individuals"]["pedigree"] == str(tmp_path / "ped.txt")
    assert cfg["comparators"]["a"] == str(tmp_path / "A/a.vcf.gz")
    assert cfg["paths"]["library_qc_flags"].endswith("x.tsv")
