#!/usr/bin/env bash
# =============================================================================
# Real-data check of the patient option panel_exclude_individuals against the
# item-10 leave-one-out calibration (docs/SCORING.md, section 6g).
#
#   bash calibration/graded_privacy/check_panel_exclusion.sh RELEASE SAMPLES_ROOT COHORT SAMPLE INDIVIDUAL OUT \
#       [REF_REPO]
#
# Takes one panel genome's own CxSV loci (SAMPLES_ROOT/COHORT/SAMPLE/{cxsv,junctions})
# and classifies them as a patient against the panel release:
#   default/   classify_patient_cxsv.py without the option
#   excluded/  classify_patient_cxsv.py --exclude-individuals INDIVIDUAL
#   leaveout/  leaveout_status.py, modes LOIO and NONE (callability stubbed: NA)
#   ref/       (with REF_REPO, e.g. a checkout of the previous main) its classifier without the
#              option; default/ must be byte-identical to it
# then prints status counts and the cell-by-cell comparison excluded vs LOIO and default vs
# NONE (every column but Panel_Callable / panel_callable / panel_af, which the calibration
# does not recompute), and the Panel_Callable drop. Needs the cxsv-pipeline env; the
# classifier loads every callability mask of the release (panel-v1.3: ~10 min, ~11 GB).
# 2026-12-13, panel-v1.3, HG00318: 1,207 loci public -> 1,013 public / 191 shared_junctions /
# 3 private, 0 differing cells vs LOIO, Panel_Callable -1 at 966 loci.
# =============================================================================
set -uo pipefail
R=$1; P=$2; COH=$3; SMP=$4; IND=$5; OUT=$6; REF_REPO=${7:-}
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
S=$P/$COH/$SMP
mkdir -p "$OUT"/{default,excluded,leaveout,ref}
common=(--master-table "$S/cxsv/cxsv_master_table.tsv" --junctions "$S/junctions/junctions.tsv"
        --panel-carriers "$R/panel_junction_carriers.tsv" --panel-sites "$R/panel_junction_sites.tsv"
        --panel-individuals "$R/panel_individuals.tsv" --panel-calls "$R/panel_cxsv_calls.tsv"
        --tolerance 500 --ins-len-ratio 0.5 --min-junction-fraction 0.75 --min-carriers 1 --window 1000
        --release-dir "$R")
outs() { echo "--out-all $1/cxsv_panel_status.tsv --out-private $1/private_cxsv_master_table.tsv" \
              "--out-bed $1/private_cxsv_loci.bed --out-junctions $1/junction_panel_status.tsv"; }
python "$REPO/workflow/scripts/classify_patient_cxsv.py" "${common[@]}" $(outs "$OUT/default") 2> "$OUT/default.log" &
python "$REPO/workflow/scripts/classify_patient_cxsv.py" "${common[@]}" --exclude-individuals "$IND" \
    $(outs "$OUT/excluded") 2> "$OUT/excluded.log" &
if [ -n "$REF_REPO" ]; then
    python "$REF_REPO/workflow/scripts/classify_patient_cxsv.py" "${common[@]}" $(outs "$OUT/ref") 2> "$OUT/ref.log" &
fi
printf 'cohort\tsample_id\tindividual_id\n%s\t%s\t%s\n' "$COH" "$SMP" "$IND" > "$OUT/manifest.tsv"
printf 'individual_id\tfamily_id\tpanel_family_members\n' > "$OUT/families.tsv"      # LOIO needs no families
printf 'cohort\tsample_id\tindividual_id\tlocus_id\tn_junctions\tcallable_NONE\tcallable_LOIO\tcallable_LOFO\n' \
    | gzip > "$OUT/locus_callable.tsv.gz"
python "$REPO/calibration/graded_privacy/leaveout_status.py" --release-dir "$R" --sample-manifest "$OUT/manifest.tsv" \
    --samples-root "$P" --families "$OUT/families.tsv" --locus-callable "$OUT/locus_callable.tsv.gz" \
    --modes LOIO,NONE --threads 1 --out "$OUT/leaveout" > "$OUT/leaveout.log" 2>&1 &
wait
if [ -n "$REF_REPO" ]; then
    for f in cxsv_panel_status.tsv private_cxsv_master_table.tsv private_cxsv_loci.bed junction_panel_status.tsv; do
        cmp -s "$OUT/ref/$f" "$OUT/default/$f" && echo "IDENTICAL to reference: $f" || echo "DIFFERS from reference: $f"
    done
fi
python - "$OUT" "$COH" "$SMP" <<'PY'
import csv, sys
from collections import Counter
out, coh, smp = sys.argv[1:4]
def rows(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))
lo = f"{out}/leaveout/{coh}/{smp}"
b0, b1 = rows(f"{out}/default/cxsv_panel_status.tsv"), rows(f"{out}/excluded/cxsv_panel_status.tsv")
l1, l0 = rows(f"{lo}/status_LOIO.tsv"), rows(f"{lo}/status_NONE.tsv")
print("loci:", len(b0))
print("status default: ", dict(Counter(r["Panel_Status"] for r in b0)))
print("status excluded:", dict(Counter(r["Panel_Status"] for r in b1)))
print("Panel_Individuals default/excluded:", sorted({r["Panel_Individuals"] for r in b0}),
      sorted({r["Panel_Individuals"] for r in b1}))
cols = [c for c in b1[0] if c != "Panel_Callable"]
print("differing cells excluded vs LOIO:", sum(a[c] != b[c] for a, b in zip(b1, l1) for c in cols))
print("differing cells default vs NONE: ", sum(a[c] != b[c] for a, b in zip(b0, l0) for c in cols))
drop = Counter("NA" if "NA" in (a["Panel_Callable"], b["Panel_Callable"])
               else int(a["Panel_Callable"]) - int(b["Panel_Callable"]) for a, b in zip(b0, b1))
print("Panel_Callable drop (default - excluded):", dict(drop))
j0, j1 = rows(f"{out}/default/junction_panel_status.tsv"), rows(f"{out}/excluded/junction_panel_status.tsv")
jl = rows(f"{lo}/jstatus_LOIO.tsv")
jc = [c for c in j1[0] if c not in ("panel_callable", "panel_af")]
print("junctions:", len(j0), "differing cells excluded vs LOIO:", sum(a[c] != b[c] for a, b in zip(j1, jl) for c in jc))
print("junction status default/excluded:", dict(Counter(r["panel_status"] for r in j0)),
      dict(Counter(r["panel_status"] for r in j1)))
PY
