#!/usr/bin/env python
"""Read-length summary (read N50) per selected library, for the burden model.

The panel registry records coverage for every library but read N50 only for
the ONT LRSC cohort (cramino). This script measures read length uniformly on
the aligned files actually used for calling: primary alignments
(flag & 0x904 == 0) that START inside fixed windows of unique CHM13 sequence
(config burden.read_stats.windows, 8 Mb). Read length = inferred query length
including hard clips.

Inputs
  --libraries   part_a/inventory/libraries.tsv (``selected`` libraries are read)
  registry sample sheets  <registry_dir>/sample_sheets/<cohort>.tsv (alignment paths)
  reference     <reference_fai minus .fai> (CRAM decoding)
Outputs (--out)
  read_stats.tsv        cohort, sample_id, n_reads, read_n50, read_mean,
                        read_median, frac_long (>= long_read_bp), windows
  read_stats_check.tsv  agreement with the registry cramino N50 (LRSC only)
"""
from __future__ import annotations

import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import burden, popcfg  # noqa: E402

_REF = None
_WIN = None
_FLAGS = None
_LONG = None


def _init(ref, windows, flags, long_bp):
    global _REF, _WIN, _FLAGS, _LONG
    _REF, _WIN, _FLAGS, _LONG = ref, windows, flags, long_bp


def _parse_window(w):
    c, rng = w.split(":")
    s, e = rng.replace(",", "").split("-")
    return c, int(s), int(e)


def measure(task):
    """Read lengths of primary alignments starting in each window."""
    import pysam
    cohort, sample_id, path = task
    lengths = []
    try:
        with pysam.AlignmentFile(path, reference_filename=_REF) as aln:
            for c, s, e in _WIN:
                for r in aln.fetch(c, s, e):
                    if r.flag & _FLAGS or r.reference_start < s or r.reference_start >= e:
                        continue
                    lengths.append(r.infer_read_length() or r.query_length or 0)
        err = ""
    except Exception as exc:  # noqa: BLE001 - recorded per library, never silent
        err = f"{type(exc).__name__}: {exc}"
    L = np.asarray(lengths, dtype=np.int64)
    return {"cohort": cohort, "sample_id": sample_id, "n_reads": int(len(L)),
            "read_n50": burden.read_n50(L) if len(L) else np.nan,
            "read_mean": float(L.mean()) if len(L) else np.nan,
            "read_median": float(np.median(L)) if len(L) else np.nan,
            "frac_long": float((L >= _LONG).mean()) if len(L) else np.nan, "error": err}


def alignment_paths(registry_dir: Path, libs: pd.DataFrame) -> pd.DataFrame:
    sheets = []
    for cohort in sorted(libs["cohort"].unique()):
        s = pd.read_csv(registry_dir / "sample_sheets" / f"{cohort}.tsv", sep="\t")
        s["cohort"] = cohort
        sheets.append(s[["cohort", "sample_id", "alignment"]])
    return libs.merge(pd.concat(sheets), on=["cohort", "sample_id"], how="left")


def cramino_check(stats: pd.DataFrame, libs: pd.DataFrame, registry_dir: Path) -> pd.DataFrame:
    """Spearman agreement of the regional N50 with registry cramino N50 (LRSC)."""
    from scipy.stats import spearmanr
    cr = pd.read_csv(registry_dir / "sources" / "ont500_cramino_coverage.tsv", sep="\t")
    cr["individual_id"] = cr["sample"].str.replace(r"^GM", "NA", regex=True)
    m = stats.merge(libs[["cohort", "sample_id", "individual_id", "stratum"]], on=["cohort", "sample_id"])
    # cramino measured the LRSC libraries; other libraries of the same person are not comparable
    m = m[m["stratum"].str.startswith("ONT_LRSC")]
    m = m.merge(cr[["individual_id", "n50"]], on="individual_id").dropna(subset=["read_n50", "n50"])
    rows = []
    for g, sub in [("all_LRSC", m)] + list(m.groupby("stratum")):
        rho = spearmanr(sub["read_n50"], sub["n50"]).statistic if len(sub) > 2 else np.nan
        rows.append({"group": g, "n_libraries": len(sub), "spearman_rho": rho,
                     "median_regional_n50": sub["read_n50"].median(), "median_cramino_n50": sub["n50"].median()})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True, help="config/population.yaml")
    ap.add_argument("--burden-config", required=True, help="config/burden.yaml")
    ap.add_argument("--libraries", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--check-only", action="store_true",
                    help="re-use <out>/read_stats.tsv and only rewrite read_stats_check.tsv")
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    rcfg = yaml.safe_load(open(a.burden_config))["burden"]["read_stats"]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    registry = Path(cfg["paths"]["registry_dir"])
    ref = cfg["paths"]["reference_fai"][:-len(".fai")]

    libs = pd.read_csv(a.libraries, sep="\t")
    libs = libs[libs["selected"]]
    libs = alignment_paths(registry, libs)
    missing = libs["alignment"].isna().sum()
    if missing:
        raise SystemExit(f"{missing} selected libraries have no alignment path in the registry sample sheets")
    if a.check_only:
        stats = pd.read_csv(out / "read_stats.tsv", sep="\t")
        cramino_check(stats, libs, registry).to_csv(out / "read_stats_check.tsv", sep="\t", index=False)
        return
    windows = [_parse_window(w) for w in rcfg["windows"]]
    tasks = list(zip(libs["cohort"], libs["sample_id"], libs["alignment"]))
    with Pool(a.workers or rcfg["workers"], initializer=_init,
              initargs=(ref, windows, int(rcfg["exclude_flags"]), int(rcfg["long_read_bp"]))) as pool:
        rows = pool.map(measure, tasks, chunksize=4)
    stats = pd.DataFrame(rows)
    stats["windows"] = ";".join(rcfg["windows"])
    stats.to_csv(out / "read_stats.tsv", sep="\t", index=False)
    cramino_check(stats, libs, registry).to_csv(out / "read_stats_check.tsv", sep="\t", index=False)
    bad = stats[(stats["error"] != "") | (stats["n_reads"] == 0)]
    print(f"read stats for {len(stats)} libraries; {len(bad)} failed or empty")
    print(stats.merge(libs[["cohort", "sample_id", "stratum"]]).groupby("stratum")[["n_reads", "read_n50"]].median())


if __name__ == "__main__":
    main()
