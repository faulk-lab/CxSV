#!/usr/bin/env bash
# =============================================================================
# lofo_v14_dosagefix.sh - healthy leave-one-family-out (LOFO) calibration on panel-v1.4 with the
# gene-dosage run fix (docs/SCORING.md section 6h), compared with the unfixed v1.4 LOFO.
#
#   bash calibration/gene_dosage_runs/lofo_v14_dosagefix.sh WORK [PAR] [N_CONTROL]
#
# Same procedure as calibration/panel_v14/lofo_v14.sh (panel_rates.sh over the 1,560 members of
# build/panel-v1.4, LOCUS_CALLABILITY_EXTRA=--skip-individuals-without-mask, the same image), with:
# - CODE = the fixed bundle's repo/ (git archive of main 1d7222b; FIXED_CODE to override);
# - WORK/lofo seeded from the v1.4 LOFO (V14_CAL): families, pairs, locus_callable.tsv.gz,
#   leaveout/ + leaveout.ok and, per genome, the depth / catalogue files + depth_catalogues.ok.
#   These do not depend on the scorer (score_cxsv.py and cxsv_scoring.py are the only files
#   that differ between 39988f3 and 1d7222b under workflow/, config/ and the calibration
#   scripts used), so panel_rates.sh skips steps 1-3 by its own markers and re-runs only
#   step 4 (sample_score.sh LOFO). The library-QC tables are copied to WORK/libqc, because
#   panel_rates.sh writes library_qc_params.json into LIBQC_ROOT.
# - Control: the first N_CONTROL genomes (default 60) are also scored with the UNFIXED code
#   (OLD_CODE, bundle 39988f3 repo/) under SCORE_TAG=_ctl; each scores_ctl_LOFO.tsv must
#   equal the v1.4 scores_LOFO.tsv byte for byte (the seeded inputs reproduce the v1.4 run).
# The v1.4 directories are only read.
# =============================================================================
set -euo pipefail
WORK=$(mkdir -p "$1" && cd "$1" && pwd); PAR=${2:-12}; NCTL=${3:-60}
NEWB=/mnt/sargasso1/CxSV/build/panel-v1.4
V14_CAL=${V14_CAL:-/mnt/sargasso1/CxSV/calibration/panel_v14/lofo}
V14_LIBQC=${V14_LIBQC:-/mnt/sargasso1/CxSV/calibration/panel_v14/libqc}
export CODE=${FIXED_CODE:-/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-1d7222b69ccd/repo}
# The old bundle was deleted on 2026-12-15 (provenance /mnt/sargasso1/CxSV/build/panel-v1.4/provenance/deleted_bundle_20261214-39988f364cd3/);
# to repeat the control run, set OLD_CODE to a git archive of 39988f3.
OLD_CODE=${OLD_CODE:-/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-39988f364cd3/repo}
export SIF=${SIF:-/mnt/sargasso1/CxSV/bundles/_images/img-ba820f7b2bd3/cxsv-pipeline.sif}
export REUSE_CAL=$V14_CAL
export LOCUS_CALLABILITY_EXTRA=--skip-individuals-without-mask
CAL=$WORK/lofo; export LIBQC_ROOT=$WORK/libqc
mkdir -p "$CAL" "$LIBQC_ROOT"
t0=$(date +%s)
rsync -a "$V14_LIBQC/" "$LIBQC_ROOT/"
rsync -a "$V14_CAL/families.tsv" "$V14_CAL/pairs.tsv" "$V14_CAL/locus_callable.tsv.gz" "$V14_CAL/leaveout.ok" "$CAL/"
rsync -a "$V14_CAL/leaveout/" "$CAL/leaveout/"
rsync -a --exclude 'score*.ok' --exclude 'score*.log' --exclude 'scores*' --exclude 'params*.json' \
    "$V14_CAL/persample/" "$CAL/persample/"
echo "seeded from $V14_CAL: $(ls "$CAL"/persample/*/*/depth_catalogues.ok | wc -l) genomes, wall_s $(( $(date +%s) - t0 ))"
{ echo "CODE=$CODE SIF=$SIF REUSE_CAL=$REUSE_CAL LIBQC_ROOT=$LIBQC_ROOT LOCUS_CALLABILITY_EXTRA=$LOCUS_CALLABILITY_EXTRA"
  echo "bash $CODE/calibration/oversized_clusters/panel_rates.sh $NEWB $CAL $PAR"; } > "$CAL/command.txt"
t0=$(date +%s)
bash "$CODE/calibration/oversized_clusters/panel_rates.sh" "$NEWB" "$CAL" "$PAR" 2>&1 | tee "$CAL/panel_rates.log"
echo "total wall_s $(( $(date +%s) - t0 ))" | tee -a "$CAL/panel_rates.log"
echo "scored: $(ls "$CAL"/persample/*/*/score.ok | wc -l)"
# control: unfixed code on the seeded inputs reproduces the v1.4 scores
head -n "$NCTL" "$CAL/score_tasks.txt" > "$CAL/control_tasks.txt"
export CAL_ROOT=$CAL BUILD=$NEWB RELEASE=$NEWB/results/panel/release SAMPLES_ROOT=$NEWB/results/panel/samples
export SAMPLE_MANIFEST=$NEWB/results/panel/panel/sample_manifest.tsv SCORE_TAG=_ctl
CODE=$OLD_CODE xargs -P "$PAR" -L 1 bash -c 'bash '"$OLD_CODE"'/calibration/graded_privacy/sample_score.sh "$0" "$1" "$2" LOFO' \
    < "$CAL/control_tasks.txt"
same=0; diff=0
while read -r c s _; do
  if cmp -s "$CAL/persample/$c/$s/scores_ctl_LOFO.tsv" "$V14_CAL/persample/$c/$s/scores_LOFO.tsv"; then same=$((same+1)); else diff=$((diff+1)); echo "CONTROL DIFF $c/$s"; fi
done < "$CAL/control_tasks.txt"
echo "control (unfixed code, seeded inputs vs v1.4): $same identical, $diff different" | tee "$CAL/control.txt"
