"""Junction-level structure of a per-sample CxSV locus.

The calling module groups SV records into CxSV loci by distance clustering
(50 kb), so a "locus" can be a set of unrelated small indels that happen to
lie near each other (typically in tandem repeats). A rearrangement whose
junctions are physically linked has breakends close to each other or spans
that nest or overlap. ``linked_core`` measures this: junctions are nodes,
and two junctions are linked when any breakend of one lies within
``link_bp`` of any breakend of the other, or when their reference spans
overlap (nested / overlapping / interleaved intra-chromosomal records). The
largest connected component is the locus's *linked core*.
"""
from __future__ import annotations

ORIENT = frozenset({"INV", "BND", "TRA"})


def n_callers(supp_vec: str) -> int:
    return sum(ch == "1" for ch in str(supp_vec))


def _span(j):
    if j["chrom1"] == j["chrom2"] and j["svtype"] not in ("BND", "TRA", "INS"):
        a, b = sorted((int(j["pos1"]), int(j["pos2"])))
        return j["chrom1"], a, b
    return None


def _breakends(j):
    return ((j["chrom1"], int(j["pos1"])), (j["chrom2"], int(j["pos2"])))


def _linked(a, b, link_bp):
    for ca, pa in _breakends(a):
        for cb, pb in _breakends(b):
            if ca == cb and abs(pa - pb) <= link_bp:
                return True
    sa, sb = _span(a), _span(b)
    if sa and sb and sa[0] == sb[0] and sa[1] < sb[2] and sb[1] < sa[2]:
        return True
    return False


def linked_core(junctions: list[dict], link_bp: int = 1000) -> list[int]:
    """Indices of the largest linked component (ties: the one with the most
    multi-caller junctions, then the lowest first index)."""
    n = len(junctions)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i in range(n):
        for k in range(i + 1, n):
            if _linked(junctions[i], junctions[k], link_bp):
                parent[find(i)] = find(k)
    comps = {}
    for i in range(n):
        comps.setdefault(find(i), []).append(i)
    if not comps:
        return []
    return max(comps.values(), key=lambda c: (len(c), sum(n_callers(junctions[i]["supp_vec"]) >= 2 for i in c), -c[0]))


def core_summary(junctions: list[dict], link_bp: int = 1000, large_bp: int = 1000) -> dict:
    """Summary features of a locus's junctions and linked core."""
    core = linked_core(junctions, link_bp)
    cj = [junctions[i] for i in core]

    def is_large(j):
        if j["svtype"] in ORIENT:
            return True
        try:
            return abs(int(float(j["svlen"]))) >= large_bp
        except (TypeError, ValueError):
            return False

    return {
        "n_junctions": len(junctions),
        "n_multicaller": sum(n_callers(j["supp_vec"]) >= 2 for j in junctions),
        "core_size": len(cj),
        "core_multicaller": sum(n_callers(j["supp_vec"]) >= 2 for j in cj),
        "core_large": sum(is_large(j) for j in cj),
        "core_orient": sum(j["svtype"] in ORIENT for j in cj),
        "core_types": ",".join(sorted({j["svtype"] for j in cj})),
        "core_inter": any(j["chrom1"] != j["chrom2"] for j in cj),
    }
