#!/usr/bin/env bash
# =============================================================================
# run_literature_decomposition.sh — counterfactual arm for the v1.3 -> v1.4 literature comparison.
# Runs literature test A exactly as run_literature_v14.sh (same bundle code, SIF, resources, fai,
# donors, settings), but against the panel-v1.3 release (cxsv-panel-20261111-aa64baf08272,
# 1,619 libraries) instead of the panel-v1.4 release. Three arms then separate the two causes:
#   A  v1.3 run        code 1c9c80d (build/panel-v1.3/code) + panel-v1.3 release
#   B  this run        code 1d7222b (bundle)               + panel-v1.3 release
#   C  v1.4 run        code 1d7222b (bundle)               + panel-v1.4 release
# A -> B = code changes since 1c9c80d (gene-dosage run fix d53b466; non-reference-contig quarantine
# 899337b and panel_exclude_individuals cef48e3, both inert here); B -> C = panel membership
# (PoN strata, chrX/chrY sex references, public filter, callability, junction carriers).
# Usage: bash run_literature_decomposition.sh OUTDIR
# =============================================================================
set -uo pipefail
OUT=${1:?usage: run_literature_decomposition.sh OUTDIR}
B=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-1d7222b69ccd
CODE=$B/repo; SIF=$B/container/cxsv-pipeline.sif
REL=/mnt/sargasso1/CxSV/build/panel-v1.3/results/panel/release
RES=$B/resources; FAI=$B/reference/hs1.fa.fai
LIT=$B/resources/literature/lit-v1.0
PROTO=/mnt/sargasso1/CxSV/calibration/panel_v12_r2/testA_cn/literature_cn_summary.tsv
J=$OUT/testA_literature; K=$OUT/testA_cn_release
mkdir -p "$J" "$K"
echo "host $(hostname) start $(date -u +%FT%TZ) release $REL code $CODE" > "$OUT/run_env.txt"
cmd1="singularity exec -B /mnt/sargasso1 $SIF python3 $CODE/tests/literature/score_literature_set.py --literature $LIT --repo $CODE --release $REL --resources $RES --fai $FAI --work $J --jobs 3"
echo "$cmd1" > "$J/command.txt"
t0=$(date +%s); $cmd1 > "$J/score.log" 2>&1; rc1=$?
echo "junction-level rc $rc1 wall_s $(( $(date +%s) - t0 ))" | tee -a "$OUT/run_env.txt"
cmd2="singularity exec -B /mnt/sargasso1 $SIF python3 $CODE/calibration/cn_linkage/literature_cn_release.py --literature $LIT --repo $CODE --release $REL --resources $RES --fai $FAI --prototype-summary $PROTO --work $K --jobs 6"
echo "$cmd2" > "$K/command.txt"
t0=$(date +%s); $cmd2 > "$K/testA_cn_release.log" 2>&1; rc2=$?
echo "CN-level rc $rc2 wall_s $(( $(date +%s) - t0 ))" | tee -a "$OUT/run_env.txt"
echo "end $(date -u +%FT%TZ)" >> "$OUT/run_env.txt"
exit $(( rc1 + rc2 ))
