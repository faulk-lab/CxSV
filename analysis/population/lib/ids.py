"""Individual identifiers, the one-library-per-individual rule and the
unrelated set used for population statistics.
"""
from __future__ import annotations

import sys
from collections import defaultdict

from .popcfg import REPO_ROOT

if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
from acquisition.registry_schema import normalise_individual_id  # noqa: E402,F401  (single source of truth)


def select_libraries(libraries: list[dict], rule: str = "max_coverage",
                     platform_priority: list[str] | None = None) -> dict[str, str]:
    """Pick one library per individual.

    ``libraries`` rows need ``library_id``, ``individual_id``, ``coverage_x``
    and ``stratum``. Returns {individual_id: library_id}. Deterministic:
    ties after coverage and platform priority fall back to library_id order.
    """
    if rule != "max_coverage":
        raise ValueError(f"unknown library rule {rule!r}")
    prio = {s: i for i, s in enumerate(platform_priority or [])}
    by_ind = defaultdict(list)
    for row in libraries:
        by_ind[row["individual_id"]].append(row)
    chosen = {}
    for ind, rows in by_ind.items():
        rows = sorted(rows, key=lambda r: (-float(r.get("coverage_x") or 0.0),
                                           prio.get(r.get("stratum"), len(prio)),
                                           r["library_id"]))
        chosen[ind] = rows[0]["library_id"]
    return chosen


def unrelated_set(individuals: set[str], pedigree: list[dict]) -> tuple[set[str], dict[str, str]]:
    """Return (unrelated individuals, {dropped individual: reason}).

    ``pedigree`` rows: SampleID, FatherID, MotherID ('0' = unknown), as in
    the 1kGP 3,202 ped file. Rule: (1) drop every child with a parent in
    ``individuals`` (parents are kept: founders carry the population
    frequencies); (2) among remaining children that share both parents,
    keep the lexicographically first and drop the others.
    """
    parents = {r["SampleID"]: (r.get("FatherID", "0"), r.get("MotherID", "0")) for r in pedigree}
    dropped = {}
    for ind in individuals:
        f, m = parents.get(ind, ("0", "0"))
        if f in individuals or m in individuals:
            dropped[ind] = "child_of_panel_parent"
    sibs = defaultdict(list)
    for ind in individuals - set(dropped):
        f, m = parents.get(ind, ("0", "0"))
        if f != "0" and m != "0":
            sibs[(f, m)].append(ind)
    for group in sibs.values():
        for ind in sorted(group)[1:]:
            dropped[ind] = "full_sibling"
    return individuals - set(dropped), dropped
