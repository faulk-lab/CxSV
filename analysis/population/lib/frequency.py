"""CxSV population sites, frequency spectra, differentiation, catalogue
novelty and constraint permutations (Part A frequency track).

Sections
--------
1. Site identity: leader-based clustering of CxSV calls across individuals
   (``cluster_cxsv_sites``). Two calls are the same CxSV site when at least
   ``min_fraction`` of the leader's linked-core junctions match a junction of
   the member AND at least ``min_fraction`` of the member's junctions match a
   junction of the leader (symmetric), with the type-aware panel_match junction
   rule (lib.sites.junction_match: svtype and both contigs agree, both ends
   within ``tol`` bp, INS length ratio >= ``ins_len_ratio``). CN-supported
   classes whose linked core has no junctions are matched on >= ``span_overlap``
   reciprocal span overlap and the same class. Calls are visited in genome
   order; a call joins the best-matching existing site (highest symmetric
   fraction, then smallest summed breakend distance, then earliest site) or
   founds a new one, exactly as workflow/lib/cxsv_matching.cluster_sites does
   for single junctions.
2. Frequency summaries: frequency bins, hypergeometric SFS projection, the
   single-platform expectation, carrier-frequency differentiation (G_ST).
3. Catalogue novelty: fraction of a site's representative junctions present in
   a shared-schema junction-site table.
4. Constraint: vectorised interval overlap and callability-matched placement
   of spans for permutation nulls.

Pure Python + numpy; no I/O except where a function says so.
"""
from __future__ import annotations

import math
from collections import defaultdict

import numpy as np

from .sites import junction_match

# ─── 1. site identity ────────────────────────────────────────────────────────


def match_fractions(a: list[dict], b: list[dict], tol: int, ins_len_ratio: float):
    """(fraction of a's junctions matched in b, fraction of b's matched in a,
    summed |pos| distance of a's matched junctions to their nearest b match)."""
    if not a or not b:
        return 0.0, 0.0, 0
    hit_a, dist = 0, 0
    hit_b = [False] * len(b)
    for ja in a:
        best = None
        for i, jb in enumerate(b):
            if junction_match(ja, jb, tol, ins_len_ratio):
                hit_b[i] = True
                d = abs(int(ja["pos1"]) - int(jb["pos1"])) + abs(int(ja["pos2"]) - int(jb["pos2"]))
                best = d if best is None or d < best else best
        if best is not None:
            hit_a += 1
            dist += best
    return hit_a / len(a), sum(hit_b) / len(b), dist


def reciprocal_overlap(s1: int, e1: int, s2: int, e2: int) -> float:
    """min(overlap / len1, overlap / len2); 0 for empty spans."""
    ov = min(e1, e2) - max(s1, s2)
    l1, l2 = e1 - s1, e2 - s2
    if ov <= 0 or l1 <= 0 or l2 <= 0:
        return 0.0
    return min(ov / l1, ov / l2)


class _LeaderJunctionIndex:
    """Dynamic index of site-leader junctions, binned by pos1 // tol."""

    def __init__(self, tol: int):
        self.tol = max(int(tol), 1)
        self.bins = defaultdict(list)          # (svtype, c1, c2, bin) -> [(site_idx, junction)]

    def add(self, site_idx: int, junctions: list[dict]):
        for j in junctions:
            self.bins[(j["svtype"], j["chrom1"], j["chrom2"], int(j["pos1"]) // self.tol)].append((site_idx, j))

    def candidates(self, junctions: list[dict], ins_len_ratio: float) -> set[int]:
        out = set()
        for j in junctions:
            b = int(j["pos1"]) // self.tol
            for bb in (b - 1, b, b + 1):
                for site_idx, lj in self.bins.get((j["svtype"], j["chrom1"], j["chrom2"], bb), ()):
                    if site_idx not in out and junction_match(j, lj, self.tol, ins_len_ratio):
                        out.add(site_idx)
        return out


def cluster_cxsv_sites(calls: list[dict], tol: int = 500, min_fraction: float = 0.75,
                       ins_len_ratio: float = 0.5, span_overlap: float = 0.5,
                       span_classes=frozenset(), order: dict | None = None) -> list[dict]:
    """Cluster CxSV calls into population sites.

    ``calls``: dicts with call_key, individual_id, chrom, start, end, cls and
    junctions (list of junction dicts: svtype chrom1 pos1 chrom2 pos2 svlen).
    A call is matched on spans (``mode='span'``) when it has no junctions and
    its class is in ``span_classes``; a call with no junctions outside those
    classes founds its own site. Returns sites as dicts with leader (the
    founding call), members (list of (call, fraction)) and mode. Deterministic
    for a given input set: calls are sorted by (contig order, start, end,
    individual, call_key) first.
    """
    order = order or {}
    key = lambda c: (order.get(c["chrom"], 1 << 30), c["chrom"], int(c["start"]), int(c["end"]),
                     c["individual_id"], c["call_key"])
    index = _LeaderJunctionIndex(tol)
    span_leaders = defaultdict(list)            # (chrom, cls) -> [site_idx]
    sites: list[dict] = []
    for call in sorted(calls, key=key):
        js = call["junctions"]
        if not js:
            if call["cls"] in span_classes:
                best, best_ro = None, 0.0
                for si in span_leaders[(call["chrom"], call["cls"])]:
                    L = sites[si]["leader"]
                    ro = reciprocal_overlap(int(L["start"]), int(L["end"]), int(call["start"]), int(call["end"]))
                    if ro >= span_overlap - 1e-12 and ro > best_ro:
                        best, best_ro = si, ro
                if best is None:
                    sites.append({"leader": call, "members": [(call, 1.0)], "mode": "span"})
                    span_leaders[(call["chrom"], call["cls"])].append(len(sites) - 1)
                else:
                    sites[best]["members"].append((call, best_ro))
            else:
                sites.append({"leader": call, "members": [(call, 1.0)], "mode": "none"})
            continue
        best, best_score = None, None
        for si in sorted(index.candidates(js, ins_len_ratio)):
            f_lm, f_ml, dist = match_fractions(sites[si]["leader"]["junctions"], js, tol, ins_len_ratio)
            f = min(f_lm, f_ml)
            if f < min_fraction - 1e-12:
                continue
            score = (-f, dist, si)
            if best_score is None or score < best_score:
                best, best_score = si, score
        if best is None:
            sites.append({"leader": call, "members": [(call, 1.0)], "mode": "junction"})
            index.add(len(sites) - 1, js)
        else:
            sites[best]["members"].append((call, -best_score[0]))
    return sites


def lower_median(vals):
    s = sorted(vals)
    return s[(len(s) - 1) // 2]


def modal(values, prefer=None):
    """Most frequent value; ties go to ``prefer`` when tied, else the smallest."""
    cnt = defaultdict(int)
    for v in values:
        cnt[v] += 1
    top = max(cnt.values())
    tied = sorted(v for v, n in cnt.items() if n == top)
    return prefer if prefer in tied else tied[0]


# ─── 2. frequency summaries ──────────────────────────────────────────────────
FREQ_BINS = ("singleton", "rare", "low", "common")
FREQ_BIN_LABEL = {"singleton": "singleton", "rare": "rare (<1%)", "low": "low (1-5%)", "common": "common (>=5%)"}


def freq_bin(n_carriers: int, n: int, rare_max: float = 0.01, low_max: float = 0.05) -> str | None:
    """singleton (1 carrier), rare (2 carriers .. < rare_max), low (< low_max), common."""
    if n_carriers <= 0 or n <= 0:
        return None
    if n_carriers == 1:
        return "singleton"
    f = n_carriers / n
    if f < rare_max:
        return "rare"
    if f < low_max:
        return "low"
    return "common"


def log_choose(n, k):
    if k < 0 or k > n:
        return -math.inf
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def project_sfs(counts, n: int, m: int) -> np.ndarray:
    """Expected carrier-count spectrum (index 0..m) when each site's carriers
    (``counts``, out of ``n`` individuals) are subsampled without replacement
    to ``m`` individuals (hypergeometric projection)."""
    out = np.zeros(m + 1)
    lc_nm = log_choose(n, m)
    cache = {}
    for k in counts:
        k = int(k)
        if k not in cache:
            row = np.zeros(m + 1)
            for j in range(max(0, m - (n - k)), min(k, m) + 1):
                row[j] = math.exp(log_choose(k, j) + log_choose(n - k, m - j) - lc_nm)
            cache[k] = row
        out += cache[k]
    return out


def prob_single_group(k: int, group_sizes) -> float:
    """P(all k carriers fall in one group) when k individuals are drawn at
    random without replacement from groups of the given sizes."""
    N = sum(group_sizes)
    if k <= 0 or k > N:
        return float("nan")
    lc = log_choose(N, k)
    return sum(math.exp(log_choose(g, k) - lc) for g in group_sizes if g >= k)


def carrier_gst(p, w=None) -> float:
    """Nei's G_ST on carrier frequencies p_i of populations (weights w, default
    equal): (H_T - H_S) / H_T with H = 2p(1-p). NaN when H_T = 0."""
    p = np.asarray(p, float)
    w = np.ones_like(p) / len(p) if w is None else np.asarray(w, float) / np.sum(w)
    pbar = float(np.sum(w * p))
    ht = 2 * pbar * (1 - pbar)
    hs = float(np.sum(w * 2 * p * (1 - p)))
    return (ht - hs) / ht if ht > 0 else float("nan")


def sharing_class(pop_counts: dict) -> str | None:
    """private (one population), shared (2..n-1), cosmopolitan (all), None if no carrier."""
    k = sum(1 for v in pop_counts.values() if v > 0)
    if k == 0:
        return None
    if k == 1:
        return "private"
    return "cosmopolitan" if k == len(pop_counts) else "shared"


# ─── 3. catalogue novelty ────────────────────────────────────────────────────
def novelty_status(frac: float, known_fraction: float = 0.75) -> str:
    if frac >= known_fraction - 1e-12:
        return "known"
    return "partial" if frac > 0 else "novel"


# ─── 4. constraint permutations ──────────────────────────────────────────────
class MergedIntervals:
    """Merged half-open intervals per contig as numpy arrays (vectorised overlap)."""

    def __init__(self, rows):
        by = defaultdict(list)
        for c, s, e in rows:
            if int(e) > int(s):
                by[c].append((int(s), int(e)))
        self.s, self.e = {}, {}
        for c, iv in by.items():
            iv.sort()
            ms, me = [], []
            for s, e in iv:
                if ms and s <= me[-1]:
                    me[-1] = max(me[-1], e)
                else:
                    ms.append(s)
                    me.append(e)
            self.s[c] = np.asarray(ms, np.int64)
            self.e[c] = np.asarray(me, np.int64)

    @classmethod
    def from_bed(cls, path, names=None):
        """Rows of a BED; with ``names`` keep rows whose col-4 (comma list) hits the set."""
        rows = []
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track")):
                    continue
                f = line.rstrip("\n").split("\t")
                if names is not None and not (len(f) > 3 and set(f[3].split(",")) & names):
                    continue
                rows.append((f[0], f[1], f[2]))
        return cls(rows)

    def overlaps(self, chrom, starts, ends) -> np.ndarray:
        """Boolean array: does [start, end) overlap any interval (arrays, same chrom)?
        Zero-length spans test the single base at start."""
        starts = np.asarray(starts, np.int64)
        ends = np.maximum(np.asarray(ends, np.int64), starts + 1)
        if chrom not in self.s:
            return np.zeros(starts.shape, bool)
        s, e = self.s[chrom], self.e[chrom]
        i = np.searchsorted(e, starts, side="right")      # first interval ending after start
        ok = i < len(s)
        out = np.zeros(starts.shape, bool)
        out[ok] = s[i[ok]] < ends[ok]
        return out

    def contains(self, chrom, pos) -> np.ndarray:
        pos = np.asarray(pos, np.int64)
        return self.overlaps(chrom, pos, pos + 1)

    def subtract(self, other: "MergedIntervals") -> "MergedIntervals":
        rows = []
        for c in self.s:
            os_, oe = other.s.get(c, np.zeros(0, np.int64)), other.e.get(c, np.zeros(0, np.int64))
            j = 0
            for s, e in zip(self.s[c].tolist(), self.e[c].tolist()):
                cur = s
                while j < len(os_) and oe[j] <= cur:
                    j += 1
                k = j
                while k < len(os_) and os_[k] < e:
                    if os_[k] > cur:
                        rows.append((c, cur, int(os_[k])))
                    cur = max(cur, int(oe[k]))
                    k += 1
                if cur < e:
                    rows.append((c, cur, e))
        return MergedIntervals(rows)

    def intersect(self, other: "MergedIntervals") -> "MergedIntervals":
        rows = []
        for c in self.s:
            if c not in other.s:
                continue
            a_s, a_e, b_s, b_e = self.s[c], self.e[c], other.s[c], other.e[c]
            i = j = 0
            while i < len(a_s) and j < len(b_s):
                lo, hi = max(a_s[i], b_s[j]), min(a_e[i], b_e[j])
                if lo < hi:
                    rows.append((c, int(lo), int(hi)))
                if a_e[i] < b_e[j]:
                    i += 1
                else:
                    j += 1
        return MergedIntervals(rows)

    def total_bp(self, chrom=None) -> int:
        cs = [chrom] if chrom else list(self.s)
        return int(sum((self.e[c] - self.s[c]).sum() for c in cs if c in self.s))


class SpanPlacer:
    """Random placement of spans inside a mask on a fixed contig.

    A placement draws the start uniformly over masked bases of the contig and
    accepts it when the last base (start + span - 1) is also masked and inside the
    contig; up to ``max_tries`` rejection rounds, after which the last
    start-only placement is kept (counted in ``n_fallback``).
    """

    def __init__(self, mask: MergedIntervals, contig_len: dict, max_tries: int = 50):
        self.mask, self.contig_len, self.max_tries = mask, contig_len, max_tries
        self.n_fallback = 0

    def place(self, chrom, spans, rng) -> np.ndarray:
        spans = np.asarray(spans, np.int64)
        s, e = self.mask.s.get(chrom), self.mask.e.get(chrom)
        if s is None or len(s) == 0:
            raise ValueError(f"empty mask on {chrom}")
        lens = e - s
        cum = np.concatenate([[0], np.cumsum(lens)])
        L = self.contig_len[chrom]

        def draw(n):
            u = rng.integers(0, cum[-1], size=n)
            k = np.searchsorted(cum, u, side="right") - 1
            return s[k] + (u - cum[k])

        starts = draw(len(spans))
        todo = np.arange(len(spans))
        for _ in range(self.max_tries):
            last = starts[todo] + np.maximum(spans[todo] - 1, 0)      # last base of the span
            ok = (last < L) & self.mask.contains(chrom, np.minimum(last, L - 1))
            todo = todo[~ok]
            if len(todo) == 0:
                break
            starts[todo] = draw(len(todo))
        self.n_fallback += len(todo)
        return starts
