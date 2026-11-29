"""Readers for the pinned panel release and per-sample build outputs."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

RELEASE_TABLES = (
    "panel_cxsv_calls.tsv", "panel_cxsv_loci.tsv", "panel_individuals.tsv",
    "panel_junction_sites.tsv", "panel_junction_carriers.tsv",
    "panel_junction_callability.tsv", "panel_callability_summary.tsv",
    "panel_summary.tsv",
)


def read_release_table(cfg: dict, name: str, **kw) -> pd.DataFrame:
    return pd.read_csv(Path(cfg["paths"]["release_dir"]) / name, sep="\t", **kw)


def iter_sample_dirs(cfg: dict):
    """Yield (cohort, sample_id, Path) for every per-sample build directory."""
    root = Path(cfg["paths"]["samples_dir"])
    for cohort_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        for sdir in sorted(p for p in cohort_dir.iterdir() if p.is_dir()):
            yield cohort_dir.name, sdir.name, sdir


def read_cn_stats(sample_dir: Path) -> dict:
    p = Path(sample_dir) / "cn" / "stats.json"
    return json.loads(p.read_text()) if p.exists() else {}


def read_master_table(sample_dir: Path) -> pd.DataFrame:
    return pd.read_csv(Path(sample_dir) / "cxsv" / "cxsv_master_table.tsv", sep="\t")


def read_sample_junctions(sample_dir: Path) -> pd.DataFrame:
    return pd.read_csv(Path(sample_dir) / "junctions" / "junctions.tsv", sep="\t",
                       dtype={"supp_vec": str})


def vcf_samples(path) -> list[str]:
    """Sample names from a bgzipped VCF header (header only, no records read)."""
    import pysam
    with pysam.VariantFile(str(path)) as vf:
        return list(vf.header.samples)
