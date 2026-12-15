#!/usr/bin/env bash
# =============================================================================
# run_literature_v14.sh — literature test A (lit-v1.0) against panel-v1.4, through the
# validated bundle cxsv-bundle-20261214-1d7222b69ccd. Same two drivers, settings and
# donors as the panel-v1.3 run (calibration/panel_v13/deliverables/literature_v13.sh):
#   1. junction level  tests/literature/score_literature_set.py   --jobs 3
#   2. CN level        calibration/cn_linkage/literature_cn_release.py --jobs 6
#                      (variants v13,v12rule; donors HG02026 male / HG02181 female,
#                      cn_depth_v1 tracks; same --prototype-summary)
# Neither driver uses random numbers (no seeds); --jobs only sets parallelism.
# Differences from the v1.3 run (inputs only):
#   code       bundle repo/ (git archive 1d7222b) instead of build/panel-v1.3/code (1c9c80d);
#              both drivers are byte-identical between the two trees
#   container  bundle SIF (cxsv-pipeline:ddfe0617e229); the v1.3 SIF (bundle 169503679a60)
#              was deleted 2026-11-13
#   release    bundle panel_release cxsv-panel-20261213-aa64baf08272 (panel-v1.4, 1,560 genomes)
#   resources  bundle resources/ and reference/hs1.fa.fai (byte-identical to the NAS defaults
#              /mnt/sargasso1/CxSV/resources and refs/hs1.fa.fai that v1.3 used)
# Usage: bash run_literature_v14.sh OUTDIR
# =============================================================================
set -uo pipefail
OUT=${1:?usage: run_literature_v14.sh OUTDIR}
B=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-1d7222b69ccd
CODE=$B/repo; SIF=$B/container/cxsv-pipeline.sif
REL=$B/panel_release/cxsv-panel-20261213-aa64baf08272
RES=$B/resources; FAI=$B/reference/hs1.fa.fai
LIT=$B/resources/literature/lit-v1.0
PROTO=/mnt/sargasso1/CxSV/calibration/panel_v12_r2/testA_cn/literature_cn_summary.tsv
J=$OUT/testA_literature; K=$OUT/testA_cn_release
mkdir -p "$J" "$K"
{
  echo "host $(hostname) start $(date -u +%FT%TZ)"
  echo "bundle $B"; echo "sif_sha256_bundle_json $(python3 -c "import json;print(json.load(open('$B/bundle.json'))['container']['sif_sha256'])")"
  echo "singularity $(singularity --version)"
} > "$OUT/run_env.txt"
cmd1="singularity exec -B /mnt/sargasso1 $SIF python3 $CODE/tests/literature/score_literature_set.py --literature $LIT --repo $CODE --release $REL --resources $RES --fai $FAI --work $J --jobs 3"
echo "$cmd1" > "$J/command.txt"
t0=$(date +%s); $cmd1 > "$J/score.log" 2>&1; rc1=$?
echo "junction-level rc $rc1 wall_s $(( $(date +%s) - t0 ))" | tee -a "$OUT/run_env.txt"
cmd2="singularity exec -B /mnt/sargasso1 $SIF python3 $CODE/calibration/cn_linkage/literature_cn_release.py --literature $LIT --repo $CODE --release $REL --resources $RES --fai $FAI --prototype-summary $PROTO --work $K --jobs 6"
echo "$cmd2" > "$K/command.txt"
t0=$(date +%s); $cmd2 > "$K/testA_cn_release.log" 2>&1; rc2=$?
echo "CN-level rc $rc2 wall_s $(( $(date +%s) - t0 ))" | tee -a "$OUT/run_env.txt"
echo "end $(date -u +%FT%TZ)" >> "$OUT/run_env.txt"
cat "$K/literature_cn_release_counts.tsv"
exit $(( rc1 + rc2 ))
