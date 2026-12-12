"""Interval context for CxSV breakends and spans (SDs, satellites, tandem
repeats, subtelomeres, genes). Pure Python, sorted-array lookups."""
from __future__ import annotations

import bisect
from collections import defaultdict


class IntervalSet:
    """Merged half-open intervals per contig, queried by point or span."""

    def __init__(self, intervals):
        by = defaultdict(list)
        for c, s, e in intervals:
            by[c].append((int(s), int(e)))
        self.starts, self.ends = {}, {}
        for c, iv in by.items():
            iv.sort()
            merged = []
            for s, e in iv:
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.starts[c] = [m[0] for m in merged]
            self.ends[c] = [m[1] for m in merged]

    @classmethod
    def from_bed(cls, path, name_filter=None, name_col=3):
        rows = []
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track")):
                    continue
                f = line.rstrip("\n").split("\t")
                if name_filter is not None and (len(f) <= name_col or f[name_col] not in name_filter):
                    continue
                rows.append((f[0], f[1], f[2]))
        return cls(rows)

    def contains(self, chrom, pos, flank=0) -> bool:
        st = self.starts.get(chrom)
        if not st:
            return False
        i = bisect.bisect_right(st, pos + flank) - 1
        return i >= 0 and self.ends[chrom][i] > pos - flank

    def overlap_bp(self, chrom, start, end) -> int:
        st = self.starts.get(chrom)
        if not st or end <= start:
            return 0
        en = self.ends[chrom]
        i = max(bisect.bisect_right(st, start) - 1, 0)
        tot = 0
        while i < len(st) and st[i] < end:
            tot += max(0, min(en[i], end) - max(st[i], start))
            i += 1
        return tot


def subtelomere_set(fai_path, flank_bp=500_000) -> IntervalSet:
    rows = []
    with open(fai_path) as fh:
        for line in fh:
            c, n = line.split("\t")[:2]
            n = int(n)
            rows += [(c, 0, min(flank_bp, n)), (c, max(0, n - flank_bp), n)]
    return IntervalSet(rows)


class NamedIntervals:
    """Intervals carrying names (genes): names overlapping a span."""

    def __init__(self, path):
        self.by = defaultdict(list)
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                for name in f[3].split(","):
                    self.by[f[0]].append((int(f[1]), int(f[2]), name))
        self.starts = {}
        for c in self.by:
            self.by[c].sort()
            self.starts[c] = [r[0] for r in self.by[c]]
        self.maxlen = max((e - s for c in self.by for s, e, _ in self.by[c]), default=0)

    def overlapping(self, chrom, start, end) -> list[str]:
        rows, st = self.by.get(chrom), self.starts.get(chrom)
        if not rows:
            return []
        i = bisect.bisect_left(st, start - self.maxlen)
        out = []
        while i < len(rows) and rows[i][0] < end:
            if rows[i][1] > start:
                out.append(rows[i][2])
            i += 1
        return sorted(set(out))
