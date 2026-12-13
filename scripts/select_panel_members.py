#!/usr/bin/env python3
"""Panel membership for panel-v1.4: one genome per individual, library-QC-flagged
genomes removed (PI decision 2026-12-13; docs/panel_v1.4/README.md).

    select_panel_members.py --sheets-dir REGISTRY/sample_sheets \
        --flags calibration/library_qc/flagged_v1.1.tsv \
        --strata calibration/cn_linkage/panel_strata_v1.tsv \
        --members-out config/panel_v1.4_members.tsv \
        --status-out docs/panel_v1.4/library_status.tsv \
        [--sheets-out BUILD/config/sample_sheets] \
        [--registry REGISTRY/sample_registry.tsv] \
        [--population-libraries POP/inventory/libraries.tsv]

Rule, in this order (the order matters, see below):
  1. Select ONE library per individual: the highest registry coverage_x; ties go to
     the platform priority PacBio_HiFi > ONT_LRSC_R10 > ONT_LRSC_R9 > ONT_1kGP_1019,
     then library id. This is the population module's rule and the same code
     (analysis/population/lib/ids.select_libraries, config/population.yaml
     individuals.platform_priority); individual ids are normalised with
     acquisition/registry_schema.normalise_individual_id (GM##### -> NA#####).
  2. Drop every selected library that is library-QC flagged (flagged_v1.1.tsv,
     matched on cohort + sample-sheet sample_id; docs/LIBRARY_QC.md). The individual
     leaves the panel; its other libraries are NOT promoted. On the panel-v1.3
     libraries this drops NA20847 entirely, although its second (lower-coverage)
     library is not flagged, and gives the population module's 1,560-genome set.

Inputs: the registry cohort sample sheets (one per cohort: sample_id, alignment,
index, individual_id, platform, coverage_x, ...), the flag list and the copy-number
stratum table (cohort, sample_id, cn_stratum; the PoN stratum = library-QC group).

Outputs:
  --members-out   one row per member genome (cohort, sample_id, individual_id,
                  platform, stratum, coverage_x, n_libraries_of_individual)
  --status-out    one row per input library with its fate: member /
                  not_selected (another library of the individual has higher
                  coverage) / selected_flagged (the selected library is QC-flagged)
  --sheets-out    the cohort sample sheets restricted to the members, every column
                  and row order of the registry sheet kept (the panel workflow's
                  panel_cohorts.<cohort>.samples; this is how the build takes its
                  member list)
  --registry      cross-check: every sheet row is a verified registry row with the
                  same coverage_x (matched on cohort + alignment file name)
  --population-libraries  cross-check: the member set equals the population
                  module's analysis set (selected and not library_qc_flag)
Exit status 1 when a cross-check fails.
"""
import argparse
import csv
import os
import sys
from collections import Counter, defaultdict

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
from acquisition.registry_schema import normalise_individual_id  # noqa: E402
from analysis.population.lib.ids import select_libraries         # noqa: E402

# config/population.yaml individuals.platform_priority (population module Phase 0)
PLATFORM_PRIORITY = ["PacBio_HiFi", "ONT_LRSC_R10", "ONT_LRSC_R9", "ONT_1kGP_1019"]
MEMBER_COLUMNS = ["cohort", "sample_id", "individual_id", "platform", "stratum", "coverage_x",
                  "n_libraries_of_individual"]
STATUS_COLUMNS = ["cohort", "sample_id", "library_id", "individual_id", "platform", "stratum",
                  "coverage_x", "library_qc_flag", "selected", "status"]


def read_tsv(path):
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")]
    return rows


def load_sheets(sheets_dir):
    """{cohort: (fieldnames, rows)} for every <cohort>.tsv in the directory."""
    out = {}
    for name in sorted(os.listdir(sheets_dir)):
        if not name.endswith(".tsv"):
            continue
        with open(os.path.join(sheets_dir, name), newline="") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            out[name[:-4]] = (rd.fieldnames, list(rd))
    if not out:
        raise SystemExit(f"no sample sheets in {sheets_dir}")
    return out


def libraries(sheets, strata):
    rows = []
    for cohort, (_, srows) in sheets.items():
        for r in srows:
            key = (cohort, r["sample_id"])
            if key not in strata:
                raise SystemExit(f"no cn_stratum for {cohort}/{r['sample_id']} in the strata table")
            rows.append({"cohort": cohort, "sample_id": r["sample_id"],
                         "library_id": f"{cohort}__{r['sample_id']}",
                         "individual_id": normalise_individual_id(r["individual_id"]),
                         "platform": r["platform"], "stratum": strata[key],
                         "coverage_x": float(r["coverage_x"])})
    return rows


def select_members(libs, flagged):
    """Select first (highest coverage per individual), then drop flagged selections.
    Returns (members, status rows)."""
    chosen = set(select_libraries(libs, "max_coverage", PLATFORM_PRIORITY).values())
    n_lib = Counter(r["individual_id"] for r in libs)
    status, members = [], []
    for r in sorted(libs, key=lambda r: (r["cohort"], r["sample_id"])):
        flag = (r["cohort"], r["sample_id"]) in flagged
        sel = r["library_id"] in chosen
        st = "member" if sel and not flag else ("selected_flagged" if sel else "not_selected")
        status.append({**r, "library_qc_flag": flag, "selected": sel, "status": st})
        if st == "member":
            members.append({**r, "n_libraries_of_individual": n_lib[r["individual_id"]]})
    return members, status


def write_tsv(path, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:g}" if isinstance(v, float) else v) for k, v in r.items()})


def check_registry(registry, sheets):
    """Every sheet row is a verified registry row (cohort + alignment basename), same coverage."""
    reg = {}
    for r in read_tsv(registry):
        reg[(r["cohort"], os.path.basename(r["rel_path"]))] = r
    problems = []
    for cohort, (_, srows) in sheets.items():
        for r in srows:
            g = reg.get((cohort, os.path.basename(r["alignment"])))
            if g is None:
                problems.append(f"{cohort}/{r['sample_id']}: not in the registry")
            elif g["status"] != "verified":
                problems.append(f"{cohort}/{r['sample_id']}: registry status {g['status']}")
            elif abs(float(g["coverage_x"]) - float(r["coverage_x"])) > 1e-6:
                problems.append(f"{cohort}/{r['sample_id']}: coverage {r['coverage_x']} vs registry {g['coverage_x']}")
    return problems


def check_population(path, members):
    pop = {(r["cohort"], r["sample_id"]) for r in read_tsv(path)
           if r["selected"] == "True" and r["library_qc_flag"] != "True"}
    ours = {(m["cohort"], m["sample_id"]) for m in members}
    return sorted(ours - pop), sorted(pop - ours), len(pop)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sheets-dir", required=True)
    ap.add_argument("--flags", required=True)
    ap.add_argument("--strata", required=True)
    ap.add_argument("--members-out", required=True)
    ap.add_argument("--status-out", required=True)
    ap.add_argument("--sheets-out", default=None)
    ap.add_argument("--registry", default=None)
    ap.add_argument("--population-libraries", default=None)
    a = ap.parse_args(argv)

    sheets = load_sheets(a.sheets_dir)
    strata = {(r["cohort"], r["sample_id"]): r["cn_stratum"].strip() for r in read_tsv(a.strata)}
    flagged = {(r["cohort"], r["sample_id"]) for r in read_tsv(a.flags)}
    libs = libraries(sheets, strata)
    unmatched = flagged - {(r["cohort"], r["sample_id"]) for r in libs}
    if unmatched:
        raise SystemExit(f"flagged libraries not in the sample sheets: {sorted(unmatched)}")
    members, status = select_members(libs, flagged)
    write_tsv(a.members_out, MEMBER_COLUMNS, members)
    write_tsv(a.status_out, STATUS_COLUMNS, status)

    n_ind = len({r["individual_id"] for r in libs})
    fate = Counter(s["status"] for s in status)
    print(f"libraries {len(libs)}; individuals {n_ind}; multi-library individuals "
          f"{sum(1 for v in Counter(r['individual_id'] for r in libs).values() if v > 1)}")
    print(f"flagged libraries {len(flagged)} (selected {sum(1 for s in status if s['library_qc_flag'] and s['selected'])})")
    print("status: " + ", ".join(f"{k} {v}" for k, v in sorted(fate.items())))
    lost = sorted({s["individual_id"] for s in status if s["status"] == "selected_flagged"})
    print(f"members {len(members)} genomes = {len({m['individual_id'] for m in members})} individuals; "
          f"individuals removed {len(lost)}")
    print("members by stratum: " + ", ".join(f"{k} {v}" for k, v in sorted(Counter(m['stratum'] for m in members).items())))

    if a.sheets_out:
        keep = defaultdict(set)
        for m in members:
            keep[m["cohort"]].add(m["sample_id"])
        os.makedirs(a.sheets_out, exist_ok=True)
        for cohort, (fields, srows) in sheets.items():
            out = [r for r in srows if r["sample_id"] in keep[cohort]]
            with open(os.path.join(a.sheets_out, f"{cohort}.tsv"), "w", newline="") as fh:
                w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(out)
            print(f"sheet {cohort}: {len(out)} of {len(srows)} rows")

    rc = 0
    if a.registry:
        problems = check_registry(a.registry, sheets)
        print(f"registry check: {'OK' if not problems else f'{len(problems)} problems'}")
        for p in problems[:20]:
            print("  " + p)
        rc |= bool(problems)
    if a.population_libraries:
        only_ours, only_pop, n_pop = check_population(a.population_libraries, members)
        equal = not only_ours and not only_pop
        print(f"population module set: {n_pop} genomes; equal to members: {equal}")
        for k in only_ours[:10]:
            print(f"  only in members: {k}")
        for k in only_pop[:10]:
            print(f"  only in population set: {k}")
        rc |= not equal
    return rc


if __name__ == "__main__":
    sys.exit(main())
