#!/usr/bin/env bash
# =============================================================================
# Patient option panel_exclude_individuals on the synthetic dataset
# (docs/SCORING.md "Panel exclusion"). Run after run_synthetic.sh on the same
# WORKDIR (it reuses its data, site.yaml and finished default patient run).
#
#   bash tests/synthetic/check_panel_exclude.sh [WORKDIR]
#
# 1. A second patient run (own results root) with panel_exclude_individuals:
#    [panel2]. panel2 is RARE's only panel carrier, so RARE must become private
#    (0 carriers), COMMON stays public with 2 carriers, every locus has
#    Panel_Individuals = 2, and Panel_Callable is 2 (NA only for a locus
#    without junctions, as without the option).
# 2. Calling is untouched: the CxSV master table and the junction table are
#    byte-identical to the default run; the calling fingerprint is the same.
# 3. The exclusion is stated: scoring_params.json 'panel_exclusion', a line in
#    the score report, a 'Panel exclusion' row in the clinician report; the
#    default run has none of these.
# 4. Negative: an id that is not a panel individual stops the run when the
#    workflow is parsed (dry run), before any job.
# Needs the cxsv-pipeline env. Exit status 0 = all checks passed.
# =============================================================================
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
W="$(cd "${1:-$REPO/.synthetic_test}" && pwd)"
CORES="${CORES:-4}"
cd "$REPO"
[ -f "$W/site.yaml" ] && [ -d "$W/results/patient/samples" ] \
    || { echo "run tests/synthetic/run_synthetic.sh $W first"; exit 1; }

cat > "$W/exclude.yaml" <<YAML
patient_results_root: "$W/results/patient_exclude"
panel_exclude_individuals: [panel2]
YAML
cat > "$W/exclude_bad.yaml" <<YAML
patient_results_root: "$W/results/patient_exclude_bad"
panel_exclude_individuals: [panel2, NOT_A_PANEL_MEMBER]
YAML

SM=(snakemake --cores "$CORES" --keep-going --printshellcmds)
echo "== patient run with panel_exclude_individuals: [panel2]"
"${SM[@]}" -s workflow/patient/Snakefile --configfile "$W/site.yaml" "$W/exclude.yaml" > "$W/exclude.log" 2>&1 \
    || { tail -40 "$W/exclude.log"; echo "patient workflow with exclusion FAILED (log: $W/exclude.log)"; exit 1; }

RC=0
python - "$W" <<'PY' || RC=1
import csv, json, sys, zipfile
from pathlib import Path
W = Path(sys.argv[1])
exp = json.loads((W / "data" / "expected.json").read_text())
base = W / "results" / "patient" / "samples" / "synthetic_patient" / "patient"
excl = W / "results" / "patient_exclude" / "samples" / "synthetic_patient" / "patient"
fails = []
def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        fails.append(msg)
def rows(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
st = rows(excl / "private" / "cxsv_panel_status.tsv")
contig = exp["contig"]
def loci(name):
    ev = exp["events"][name]
    return [r for r in st if r["Chr"] == contig and int(r["Start"]) <= ev["end"] and int(r["End"]) >= ev["start"]]
want = {"RARE": ("private", "0"), "COMMON": ("public", "2"), "PRIVATE": ("private", "0")}
for name, (status, carriers) in want.items():
    hits = loci(name)
    check(len(hits) > 0, f"{name}: locus found ({len(hits)})")
    for r in hits:
        check((r["Panel_Status"], r["Panel_Carriers"]) == (status, carriers),
              f"{name}: {r['Chr']}:{r['Start']}-{r['End']} status={r['Panel_Status']} "
              f"carriers={r['Panel_Carriers']} with panel2 excluded (want {status}/{carriers})")
check(all(r["Panel_Individuals"] == "2" for r in st), "Panel_Individuals = 2 for every locus (3 - panel2)")
check(all(r["Panel_Callable"] in ("2", "NA") for r in st) and any(r["Panel_Callable"] == "2" for r in st),
      "Panel_Callable drops to 2 (panel2 left out of the callable count)")
for rel in ("cxsv/cxsv_master_table.tsv", "junctions/junctions.tsv"):
    check((base / rel).read_bytes() == (excl / rel).read_bytes(), f"{rel} byte-identical to the default run")
fp = [json.loads((W / "results" / d / "calling_fingerprint.json").read_text())["sha256"]
      for d in ("patient", "patient_exclude")]
check(fp[0] == fp[1], f"calling fingerprint unchanged by the option ({fp[0][:12]})")
p0 = json.loads((base / "scoring" / "scoring_params.json").read_text())
p1 = json.loads((excl / "scoring" / "scoring_params.json").read_text())
check("panel_exclusion" not in p0, "default run: no panel_exclusion in scoring_params.json")
X = p1.get("panel_exclusion") or {}
check(X.get("individuals") == ["panel2"] and X.get("panel_individuals_used") == 2
      and X.get("cn_public_still_counted") == ["panel2"],
      f"scoring_params.json panel_exclusion recorded: {X}")
r0 = (base / "scoring" / "cxsv_score_report.md").read_text()
r1 = (excl / "scoring" / "cxsv_score_report.md").read_text()
check("panel exclusion" not in r0, "default score report has no panel-exclusion line")
check("panel exclusion: 1 panel individual(s) left out of panel matching (panel2" in r1,
      "score report states the exclusion")
def docx_text(p):
    with zipfile.ZipFile(p) as z:
        return z.read("word/document.xml").decode()
d0 = docx_text(base / "report" / "patient.clinician_report.docx")
d1 = docx_text(excl / "report" / "patient.clinician_report.docx")
check("Panel exclusion" not in d0, "default clinician report has no 'Panel exclusion' row")
check("Panel exclusion" in d1 and "panel2 left out of panel matching" in d1,
      "clinician report has a 'Panel exclusion' row")
sys.exit(1 if fails else 0)
PY

echo "== negative test: an id that is not a panel individual must stop the run"
if "${SM[@]}" -n -s workflow/patient/Snakefile --configfile "$W/site.yaml" "$W/exclude_bad.yaml" \
        > "$W/exclude_bad.log" 2>&1; then
    echo "FAIL panel_exclude_individuals with an unknown id was NOT refused"; RC=1
elif grep -q "panel_exclude_individuals: not individual(s) of the panel release" "$W/exclude_bad.log" \
        && grep -q "NOT_A_PANEL_MEMBER" "$W/exclude_bad.log"; then
    echo "PASS unknown id refused when the workflow is parsed"
else
    echo "FAIL dry run failed, but not with the panel_exclude_individuals message (log: $W/exclude_bad.log)"; RC=1
fi
exit $RC
