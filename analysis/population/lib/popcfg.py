"""Configuration loading and the release-pin check for analysis/population.

Every analysis stage starts with ``load_config`` and ``check_release_pin`` so
that results can never silently mix two panel releases.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[3]


def load_config(path) -> dict:
    """Read the YAML config and resolve repo-relative paths to absolute ones."""
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    p = cfg["paths"]
    for key in ("library_qc_flags",):
        if p.get(key) and not Path(p[key]).is_absolute():
            p[key] = str(REPO_ROOT / p[key])
    ped = cfg.get("individuals", {}).get("pedigree")
    if ped and not Path(ped).is_absolute():
        cfg["individuals"]["pedigree"] = str(Path(p["registry_dir"]) / ped)
    for key, rel in (cfg.get("comparators") or {}).items():
        if rel and not Path(rel).is_absolute():
            cfg["comparators"][key] = str(Path(p["external_catalogues"]) / rel)
    return cfg


def sha256_file(path, block: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(block), b""):
            h.update(chunk)
    return h.hexdigest()


class ReleasePinError(RuntimeError):
    """The release on disk is not the release the config is pinned to."""


def check_release_pin(cfg: dict) -> dict:
    """Verify the release directory against ``cfg['release']``.

    Checks release_id, calling-fingerprint sha256 and (when pinned) the sha256
    of release_manifest.tsv. Returns the observed values; raises
    ReleasePinError on any mismatch.
    """
    rdir = Path(cfg["paths"]["release_dir"])
    meta = json.loads((rdir / "release.json").read_text())
    observed = {
        "release_id": meta.get("release_id"),
        "git_tag": (meta.get("source") or {}).get("git_tag"),
        "calling_fingerprint": (meta.get("calling_fingerprint") or {}).get("sha256"),
        "release_manifest_sha256": sha256_file(rdir / "release_manifest.tsv"),
    }
    pin = cfg["release"]
    problems = []
    for key in ("release_id", "git_tag", "calling_fingerprint", "release_manifest_sha256"):
        want = pin.get(key)
        if want is not None and want != observed[key]:
            problems.append(f"{key}: config {want!r} != release {observed[key]!r}")
    if problems:
        raise ReleasePinError("; ".join(problems))
    return observed
