"""Junction and CxSV-call matching used for replicate concordance, assembly
validation and population site identity.

Type-aware matching follows the patient-side panel_match convention
(workflow/lib/cxsv_matching.py): svtype and both contigs agree and each end
lies within ``tol`` bp; INS additionally need comparable lengths. The
assembly comparison uses *breakend* matching instead (type-agnostic), because
assemblies represent the same rearrangement with different record types (a
DEL+INV can appear as INV + DEL records, a PAV CPX, or graph alleles).
"""
from __future__ import annotations

import bisect
from collections import defaultdict


def _len(x):
    try:
        return abs(int(float(x)))
    except (TypeError, ValueError):
        return 0


def junction_match(a: dict, b: dict, tol: int = 500, ins_len_ratio: float = 0.5) -> bool:
    if a["svtype"] != b["svtype"] or a["chrom1"] != b["chrom1"] or a["chrom2"] != b["chrom2"]:
        return False
    if abs(int(a["pos1"]) - int(b["pos1"])) > tol or abs(int(a["pos2"]) - int(b["pos2"])) > tol:
        return False
    if a["svtype"] == "INS":
        la, lb = _len(a.get("svlen")), _len(b.get("svlen"))
        if la and lb and min(la, lb) / max(la, lb) < ins_len_ratio:
            return False
    return True


class JunctionIndex:
    """Index of junctions by (chrom1, chrom2, svtype), sorted by pos1."""

    def __init__(self, junctions):
        self.by = defaultdict(list)
        for j in junctions:
            self.by[(j["chrom1"], j["chrom2"], j["svtype"])].append(j)
        self.keys = {}
        for k, v in self.by.items():
            v.sort(key=lambda j: int(j["pos1"]))
            self.keys[k] = [int(j["pos1"]) for j in v]

    def any_match(self, j, tol=500, ins_len_ratio=0.5) -> bool:
        k = (j["chrom1"], j["chrom2"], j["svtype"])
        rows, ks = self.by.get(k), self.keys.get(k)
        if not rows:
            return False
        p = int(j["pos1"])
        i = bisect.bisect_left(ks, p - tol)
        while i < len(rows) and ks[i] <= p + tol:
            if junction_match(j, rows[i], tol, ins_len_ratio):
                return True
            i += 1
        return False


def call_match_fraction(core: list[dict], index: JunctionIndex, tol=500, ins_len_ratio=0.5) -> float:
    """Fraction of a call's core junctions present in another junction set."""
    if not core:
        return 0.0
    return sum(index.any_match(j, tol, ins_len_ratio) for j in core) / len(core)


class BreakendIndex:
    """Sorted breakend positions per contig (type-agnostic)."""

    def __init__(self, junctions):
        by = defaultdict(list)
        for j in junctions:
            by[j["chrom1"]].append(int(j["pos1"]))
            by[j["chrom2"]].append(int(j["pos2"]))
        self.pos = {c: sorted(v) for c, v in by.items()}

    def near(self, chrom, p, tol) -> bool:
        v = self.pos.get(chrom)
        if not v:
            return False
        i = bisect.bisect_left(v, p - tol)
        return i < len(v) and v[i] <= p + tol


def junction_supported(j: dict, index: BreakendIndex, tol: int, shift: int = 0) -> bool:
    """Both ends of ``j`` (optionally shifted by ``shift`` bp, for the null)
    lie within ``tol`` of a truth breakend on the same contig."""
    return (index.near(j["chrom1"], int(j["pos1"]) + shift, tol)
            and index.near(j["chrom2"], int(j["pos2"]) + shift, tol))


class TruthIndex:
    """Per-individual truth for representation-aware support.

    Assemblies write the same rearrangement in different record types: a
    tandem or dispersed duplication is usually an INS of the duplicated
    length, and an inversion may be an INV record or two breakend-level
    records. A call junction is supported when

      * both ends lie within ``tol`` of truth breakends (any type), or
      * it is length-bearing (DUP, INS, or an intra-chromosomal BND/INV) and a
        truth INS (or DUP) lies within ``tol`` of either end with
        min(len)/max(len) >= ``len_ratio``, where the call length is SVLEN for
        INS and |pos2 - pos1| otherwise.
    """

    def __init__(self, junctions, len_ratio: float = 0.5):
        self.be = BreakendIndex(junctions)
        self.len_ratio = len_ratio
        by = defaultdict(list)
        for j in junctions:
            if j["svtype"] in ("INS", "DUP") and j["chrom1"] == j["chrom2"]:
                L = _len(j.get("svlen")) or abs(int(j["pos2"]) - int(j["pos1"]))
                if L:
                    for p in {int(j["pos1"]), int(j["pos2"])}:
                        by[j["chrom1"]].append((p, L))
        self.ins = {c: sorted(v) for c, v in by.items()}
        self.ins_pos = {c: [x[0] for x in v] for c, v in self.ins.items()}

    def _len_match(self, chrom, p, L, tol):
        v, ks = self.ins.get(chrom), self.ins_pos.get(chrom)
        if not v or not L:
            return False
        i = bisect.bisect_left(ks, p - tol)
        while i < len(v) and ks[i] <= p + tol:
            if min(L, v[i][1]) / max(L, v[i][1]) >= self.len_ratio:
                return True
            i += 1
        return False

    def supported(self, j, tol, shift=0, how="aware"):
        p1, p2 = int(j["pos1"]) + shift, int(j["pos2"]) + shift
        if self.be.near(j["chrom1"], p1, tol) and self.be.near(j["chrom2"], p2, tol):
            return True
        if how != "aware" or j["chrom1"] != j["chrom2"]:
            return False
        if j["svtype"] == "DEL":
            return False
        L = _len(j.get("svlen")) if j["svtype"] == "INS" else abs(p2 - p1)
        return self._len_match(j["chrom1"], p1, L, tol) or self._len_match(j["chrom1"], p2, L, tol)
