"""Spectrum track helpers: HC catalog access, class/size/structure summaries,
genome binning, callability-matched permutation and hotspot calling.

Assembly adjudication (contig-alignment parsing) lives in
``lib/spectrum_assembly.py``. Everything here is pure pandas/numpy and is
exercised by tests/test_spectrum_*.py on synthetic data.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from analysis.population.lib import popcfg

PLATFORMS = ("ONT_1kGP_1019", "ONT_LRSC_R10", "ONT_LRSC_R9", "PacBio_HiFi")
MAIN_CONTIGS = tuple([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])


# ---------------------------------------------------------------- config / IO
def load_track_config(path) -> dict:
    with open(path) as fh:
        return yaml.safe_load(fh)


class FreezeMismatch(RuntimeError):
    """An HC file on disk does not match the sha256 recorded at freeze time."""


def read_hc(cfg: dict, verify: bool = True):
    """Return (hc_calls, hc_core_junctions) after verifying hc_freeze.json."""
    hdir = Path(cfg["paths"]["out_dir"]) / "hc"
    meta = json.loads((hdir / "hc_freeze.json").read_text())
    if verify:
        for name in ("hc_calls.parquet", "hc_core_junctions.parquet"):
            got = popcfg.sha256_file(hdir / name)
            if got != meta["files"][name]:
                raise FreezeMismatch(f"{name}: {got} != frozen {meta['files'][name]}")
    if meta.get("hc_version") != cfg["tiers"].get("version"):
        raise FreezeMismatch(f"hc_version {meta.get('hc_version')} != config {cfg['tiers'].get('version')}")
    return pd.read_parquet(hdir / "hc_calls.parquet"), pd.read_parquet(hdir / "hc_core_junctions.parquet")


def selected_genomes(cfg: dict) -> pd.DataFrame:
    """Population denominator: selected libraries (one per individual) that
    pass library QC. QC-flagged selected libraries cannot carry HC calls by
    construction (HC requires library-QC pass), so they are excluded from
    every per-genome rate (lead decision 2026-11-29: n = 1,560)."""
    lib = pd.read_csv(Path(cfg["paths"]["out_dir"]) / "inventory" / "libraries.tsv", sep="\t")
    return lib[lib["selected"] & ~lib["library_qc_flag"].astype(bool)].copy()


def frequency_individuals(cfg: dict) -> set:
    """Unrelated individuals whose selected library is QC-pass (frequency denominator)."""
    ind = pd.read_csv(Path(cfg["paths"]["out_dir"]) / "inventory" / "individuals.tsv", sep="\t")
    ok = set(selected_genomes(cfg)["individual_id"])
    return set(ind.loc[ind["unrelated"].astype(bool) & ind["individual_id"].isin(ok), "individual_id"])


# ------------------------------------------------------------ class / structure
def class_group(cls: str, headline) -> str:
    return "headline" if cls in set(headline) else "supplement"


def composition(core_types: str) -> str:
    """Canonical component label from the linked-core svtype set, e.g. 'DEL+INV'."""
    order = ["DEL", "DUP", "INV", "INS", "BND"]
    parts = [t for t in str(core_types).split(",") if t]
    return "+".join(sorted(set(parts), key=lambda t: order.index(t) if t in order else 99)) or "none"


def size_bin(span_bp, edges) -> str:
    """Label of the half-open size bin containing span_bp (edges in bp)."""
    labs = [f"<{_kfmt(edges[0])}"] + [f"{_kfmt(a)}-{_kfmt(b)}" for a, b in zip(edges[:-1], edges[1:])] + [f">={_kfmt(edges[-1])}"]
    i = int(np.searchsorted(np.asarray(edges), span_bp, side="right"))
    return labs[i]


def _kfmt(bp: int) -> str:
    for div, suf in ((1_000_000, " Mb"), (1_000, " kb")):
        if bp >= div:
            v = bp / div
            return f"{v:g}{suf}"
    return f"{bp} bp"


def per_genome_rates(calls: pd.DataFrame, genomes: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Calls per genome for every (stratum x by) cell, zero-filled over all
    selected genomes. Returns columns stratum, *by, sample_key, n."""
    g = genomes.assign(sample_key=genomes["cohort"] + "__" + genomes["sample_id"])[["sample_key", "stratum"]]
    c = calls.assign(sample_key=calls["cohort"] + "__" + calls["sample_id"])
    cnt = c.groupby(["sample_key"] + by).size().rename("n").reset_index()
    levels = c[by].drop_duplicates()
    grid = g.merge(levels, how="cross")
    out = grid.merge(cnt, on=["sample_key"] + by, how="left").fillna({"n": 0})
    out["n"] = out["n"].astype(int)
    return out


def summarise_rates(rates: pd.DataFrame, by: list[str]) -> pd.DataFrame:
    """Mean, median, IQR of per-genome counts per stratum (and 'all')."""
    allr = rates.assign(stratum="all")
    r = pd.concat([rates, allr])
    f = r.groupby(["stratum"] + by)["n"]
    out = f.agg(genomes="size", mean="mean", median="median",
                q25=lambda x: x.quantile(0.25), q75=lambda x: x.quantile(0.75),
                carriers=lambda x: int((x > 0).sum())).reset_index()
    out["carrier_fraction"] = out["carriers"] / out["genomes"]
    return out


def wilson(k: int, n: int, z: float = 1.96):
    """Wilson score interval for k successes of n; (nan, nan) when n == 0."""
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


# -------------------------------------------------------------- genome binning
def read_fai(path, contigs=MAIN_CONTIGS) -> dict:
    out = {}
    with open(path) as fh:
        for line in fh:
            c, n = line.split("\t")[:2]
            if c in contigs:
                out[c] = int(n)
    return out


def make_bins(chrom_len: dict, bin_bp: int) -> pd.DataFrame:
    rows = []
    for c, n in chrom_len.items():
        for s in range(0, n, bin_bp):
            rows.append((c, s, min(s + bin_bp, n)))
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def bin_index(chrom: np.ndarray, pos: np.ndarray, bins: pd.DataFrame, bin_bp: int) -> np.ndarray:
    """Row index into ``bins`` for each (chrom, pos); -1 if the contig is absent."""
    first = bins.reset_index().groupby("chrom")["index"].min().to_dict()
    nb = bins.groupby("chrom").size().to_dict()
    out = np.full(len(pos), -1, dtype=np.int64)
    for c in np.unique(chrom):
        if c not in first:
            continue
        m = chrom == c
        out[m] = first[c] + np.minimum(pos[m] // bin_bp, nb[c] - 1)
    return out


# ----------------------------------------------------------- callable masking
def coverage_fraction_mask(bed_paths, chrom_len: dict, min_fraction: float):
    """Intervals callable in >= min_fraction of the given per-library beds.

    Sweep-line over +1/-1 events per contig; returns {chrom: (starts, ends)}
    numpy arrays of merged intervals. Beds are read with pandas (gzip ok)."""
    events = {c: [] for c in chrom_len}
    n = 0
    for p in bed_paths:
        b = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"],
                        dtype={"c": str, "s": np.int64, "e": np.int64})
        n += 1
        for c, g in b.groupby("c"):
            if c in events:
                events[c].append((g["s"].to_numpy(), g["e"].to_numpy()))
    need = math.ceil(min_fraction * n)
    mask = {}
    for c, parts in events.items():
        if not parts:
            mask[c] = (np.array([], dtype=np.int64), np.array([], dtype=np.int64))
            continue
        s = np.concatenate([p[0] for p in parts]); e = np.concatenate([p[1] for p in parts])
        pos = np.concatenate([s, e]); dlt = np.concatenate([np.ones_like(s), -np.ones_like(e)])
        o = np.lexsort((dlt, pos))   # at equal pos apply -1 before +1 (half-open)
        pos, dlt = pos[o], dlt[o]
        depth = np.cumsum(dlt)
        ok = depth >= need
        # interval [pos[i], pos[i+1]) has depth depth[i]
        st, en = pos[:-1][ok[:-1]], pos[1:][ok[:-1]]
        keep = en > st
        st, en = st[keep], en[keep]
        mask[c] = merge_intervals(st, en)
    return mask, n, need


def merge_intervals(st: np.ndarray, en: np.ndarray):
    if len(st) == 0:
        return st, en
    o = np.argsort(st, kind="stable"); st, en = st[o], en[o]
    ms, me = [st[0]], [en[0]]
    for s, e in zip(st[1:], en[1:]):
        if s <= me[-1]:
            me[-1] = max(me[-1], e)
        else:
            ms.append(s); me.append(e)
    return np.asarray(ms, dtype=np.int64), np.asarray(me, dtype=np.int64)


def interval_contains(mask: dict, chrom: str, start: int, end: int) -> bool:
    st, en = mask.get(chrom, (np.array([]), np.array([])))
    i = np.searchsorted(st, start, side="right") - 1
    return bool(i >= 0 and en[i] >= end)


class MaskSampler:
    """Draw random placements [s, s+L) lying wholly inside one callable
    interval of the same chromosome (span size and chromosome preserved)."""

    def __init__(self, mask: dict):
        self.mask = mask

    def place(self, chrom: str, L: int, rng, k: int = 1):
        st, en = self.mask.get(chrom, (np.array([]), np.array([])))
        room = (en - st) - L
        ok = room >= 0
        if not ok.any():
            return None
        st, room = st[ok], room[ok]
        w = (room + 1).astype(float)
        pick = rng.choice(len(st), size=k, p=w / w.sum())
        return st[pick] + (rng.random(k) * (room[pick] + 1)).astype(np.int64)


# ------------------------------------------------------------- enrichment
def fold_ci(obs: float, perm: np.ndarray, level: float = 0.95):
    """Fold enrichment obs/mean(perm) with a permutation CI (obs / perm quantiles)
    and a two-sided empirical p-value (+1 corrected)."""
    perm = np.asarray(perm, dtype=float)
    mu = perm.mean()
    lo_q, hi_q = np.quantile(perm, [(1 - level) / 2, 1 - (1 - level) / 2])
    fold = obs / mu if mu > 0 else float("nan")
    ci_lo = obs / hi_q if hi_q > 0 else float("nan")
    ci_hi = obs / lo_q if lo_q > 0 else float("inf")
    n = len(perm)
    p_hi = (1 + (perm >= obs).sum()) / (n + 1)
    p_lo = (1 + (perm <= obs).sum()) / (n + 1)
    return fold, ci_lo, ci_hi, min(1.0, 2 * min(p_hi, p_lo))


def hotspot_threshold(perm_max: np.ndarray, fwer: float) -> float:
    """Count threshold: the (1 - fwer) quantile of the per-permutation maximum bin count."""
    return float(np.quantile(np.asarray(perm_max, dtype=float), 1 - fwer))


def classify_hotspot(sd_frac: float, tr_frac: float, subtelomeric: bool, cut: float) -> str:
    """subtelomeric > SD/NAHR substrate > TR-driven > other (first rule that
    fires; subtelomeres are SD-rich, so they are named before the SD rule)."""
    if subtelomeric:
        return "subtelomeric"
    if sd_frac >= cut:
        return "SD/NAHR substrate"
    if tr_frac >= cut:
        return "TR-driven"
    return "other"


# ------------------------------------------------------- junction geometry
def flank_pattern(junctions: list[dict], tol: int = 1000) -> str:
    """Arrangement of copy-number junctions around the largest inversion of a
    linked core (intra-chromosomal). Labels:
      'DEL-INV-DEL' / 'DEL-INV' (deletion abutting one or both inversion ends),
      'DUP-INV-DUP' / 'DUP-INV' (duplication abutting the inversion),
      'INV+internal CN' (CN junction inside the inversion only),
      'INV+distal CN' (CN junctions not abutting it), 'no INV', 'no CN junction'.
    A DEL/DUP abuts an inversion end when one of its breakends is within tol
    of that end."""
    inv = [j for j in junctions if j["svtype"] == "INV" and j["chrom1"] == j["chrom2"]]
    if not inv:
        return "no INV"
    a, b = max(((min(j["pos1"], j["pos2"]), max(j["pos1"], j["pos2"])) for j in inv), key=lambda x: x[1] - x[0])
    cn = [j for j in junctions if j["svtype"] in ("DEL", "DUP") and j["chrom1"] == j["chrom2"]]
    if not cn:
        return "no CN junction"
    for typ in ("DEL", "DUP"):
        left = right = False
        for j in cn:
            if j["svtype"] != typ:
                continue
            ends = (j["pos1"], j["pos2"])
            left |= any(abs(p - a) <= tol for p in ends)
            right |= any(abs(p - b) <= tol for p in ends)
        if left and right:
            return f"{typ}-INV-{typ}"
        if left or right:
            return f"{typ}-INV"
    inside = all(a - tol <= min(j["pos1"], j["pos2"]) and max(j["pos1"], j["pos2"]) <= b + tol for j in cn)
    return "INV+internal CN" if inside else "INV+distal CN"


# ------------------------------------------------------------ population sites
def _jmatch(a, b, tol, ins_len_ratio):
    from analysis.population.lib.sites import junction_match
    return junction_match(a, b, tol, ins_len_ratio)


def match_fraction(core_a: list[dict], core_b: list[dict], tol: int, ins_len_ratio: float) -> float:
    """Fraction of core_a's junctions with a type-aware match in core_b."""
    if not core_a:
        return 0.0
    return sum(any(_jmatch(j, k, tol, ins_len_ratio) for k in core_b) for j in core_a) / len(core_a)


def cluster_sites(calls: list[dict], tol: int = 500, min_fraction: float = 0.75, ins_len_ratio: float = 0.5):
    """Greedy population-site clustering with the panel_match rule.

    ``calls``: dicts with 'uid' and 'junctions' (list of junction dicts),
    processed in the given order (caller sorts by position). A call joins the
    first existing site whose leader shares >= min_fraction of junctions in
    BOTH directions (min of the two match fractions); otherwise it founds a
    new site. Candidate leaders come from a bucket index on (chrom1, svtype,
    pos1 // tol). Returns {uid: site_index} and the leader uid per site."""
    from collections import defaultdict
    buckets = defaultdict(set)
    leaders, assign = [], {}
    for c in calls:
        js = c["junctions"]
        cand = set()
        for j in js:
            b = int(j["pos1"]) // tol
            for d in (-1, 0, 1):
                cand |= buckets.get((j["chrom1"], j["svtype"], b + d), set())
        hit = None
        for si in sorted(cand):
            lj = leaders[si][1]
            if min(match_fraction(js, lj, tol, ins_len_ratio), match_fraction(lj, js, tol, ins_len_ratio)) >= min_fraction:
                hit = si
                break
        if hit is None:
            hit = len(leaders)
            leaders.append((c["uid"], js))
            for j in js:
                buckets[(j["chrom1"], j["svtype"], int(j["pos1"]) // tol)].add(hit)
        assign[c["uid"]] = hit
    return assign, [u for u, _ in leaders]


# --------------------------------------------------- vectorised interval tests
def interval_arrays(iset) -> dict:
    """annotate.IntervalSet -> {chrom: (starts ndarray, ends ndarray)} (merged)."""
    return {c: (np.asarray(iset.starts[c], dtype=np.int64), np.asarray(iset.ends[c], dtype=np.int64))
            for c in iset.starts}


def points_in(arr: dict, chrom: str, pos: np.ndarray, flank: int = 0) -> np.ndarray:
    st, en = arr.get(chrom, (np.array([], dtype=np.int64), np.array([], dtype=np.int64)))
    if len(st) == 0:
        return np.zeros(len(pos), dtype=bool)
    i = np.searchsorted(st, pos + flank, side="right") - 1
    ok = i >= 0
    out = np.zeros(len(pos), dtype=bool)
    out[ok] = en[i[ok]] > pos[ok] - flank
    return out


def spans_overlap(arr: dict, chrom: str, s: np.ndarray, e: np.ndarray) -> np.ndarray:
    """Span [s, e) overlaps any merged interval (last interval starting before e ends after s)."""
    st, en = arr.get(chrom, (np.array([], dtype=np.int64), np.array([], dtype=np.int64)))
    if len(st) == 0:
        return np.zeros(len(s), dtype=bool)
    i = np.searchsorted(st, e, side="left") - 1
    ok = i >= 0
    out = np.zeros(len(s), dtype=bool)
    out[ok] = en[i[ok]] > s[ok]
    return out


def place_in_mask(mask: dict, chrom: str, L: np.ndarray, chrom_len: int, rng, rounds: int = 25):
    """Random starts for spans of length L on one chromosome: the start is
    uniform over the callable mask; the end must also be callable (rejection,
    up to ``rounds``); spans still failing keep a callable start only.
    Returns (starts, both_ends_callable bool array)."""
    st, en = mask[chrom]
    lens = en - st
    cum = np.concatenate([[0], np.cumsum(lens)])
    n = len(L)
    starts = np.zeros(n, dtype=np.int64)
    ok = np.zeros(n, dtype=bool)
    todo = np.arange(n)
    for _ in range(rounds):
        if len(todo) == 0:
            break
        u = (rng.random(len(todo)) * cum[-1]).astype(np.int64)
        k = np.searchsorted(cum, u, side="right") - 1
        s = st[k] + (u - cum[k])
        e = s + L[todo]
        good = (e <= chrom_len) & points_in(mask, chrom, np.maximum(e - 1, s))
        starts[todo] = s
        ok[todo[good]] = True
        todo = todo[~good]
    return starts, ok
