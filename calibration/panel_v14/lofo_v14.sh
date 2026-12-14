#!/usr/bin/env bash
# =============================================================================
# lofo_v14.sh — panel-v1.4 full-panel healthy calibration (1,560 genomes, each scored
# with its own family left out), the same procedure as panel-v1.3
# (calibration/oversized_clusters/panel_rates.sh; panel-v1.3 driver lofo_v13.sh in
# /mnt/sargasso1/CxSV/calibration/panel_v13/deliverables).
#
#   bash calibration/panel_v14/lofo_v14.sh [PAR]
#
# - CODE = the release's code (build/panel-v1.4/code, git archive of main).
# - REUSE_CAL = the panel-v1.3 LOFO: depth rows of loci whose id is unchanged are
#   reused (eval_depth.sh), only new loci are measured.
# - LIBQC_ROOT = calibration/panel_v14/libqc: library_qc.py output of every member,
#   copied from the panel-v1.2 pass (calibration/panel_v12/libqc; it depends only on
#   the alignment, merged_sv.vcf and config/library_qc.yaml, all unchanged) and
#   checked with cmp, so the panel-v1.2 directory is never written.
# Image: cxsv-pipeline:ba820f7b2bd3 (the panel-v1.3 LOFO image; the SIF of bundle
# 169503679a60 that the v1.3 run named was the same image and has since been deleted).
# =============================================================================
set -euo pipefail
PAR=${1:-12}
NEWB=/mnt/sargasso1/CxSV/build/panel-v1.4
ROOT=/mnt/sargasso1/CxSV/calibration/panel_v14
CAL=$ROOT/lofo
export CODE=$NEWB/code
export SIF=${SIF:-/mnt/sargasso1/CxSV/bundles/_images/img-ba820f7b2bd3/cxsv-pipeline.sif}
export REUSE_CAL=/mnt/sargasso1/CxSV/calibration/panel_v13/lofo
export LIBQC_ROOT=$ROOT/libqc
# the item-10 families table (calibration/item10/families.tsv) lists all 1,582 individuals; the 22
# removed individuals have no mask in the panel-v1.4 release and are not panel individuals here
export LOCUS_CALLABILITY_EXTRA=--skip-individuals-without-mask
mkdir -p "$CAL" "$LIBQC_ROOT"
# member library-QC results (read-only source)
tail -n +2 "$NEWB/results/panel/panel/sample_manifest.tsv" | cut -f1,2 | while read -r c s; do
    src=/mnt/sargasso1/CxSV/calibration/panel_v12/libqc/$c/$s/library_qc.tsv
    dst=$LIBQC_ROOT/$c/$s/library_qc.tsv
    [ -s "$dst" ] && continue
    mkdir -p "$(dirname "$dst")"; cp "$src" "$dst"; cmp "$src" "$dst"
done
echo "library QC copied: $(ls "$LIBQC_ROOT"/*/*/library_qc.tsv | wc -l)"
echo "CODE=$CODE ($(cat "$CODE/COMMIT")) SIF=$SIF REUSE_CAL=$REUSE_CAL LIBQC_ROOT=$LIBQC_ROOT bash $CODE/calibration/oversized_clusters/panel_rates.sh $NEWB $CAL $PAR" > "$CAL/command.txt"
t0=$(date +%s)
bash "$CODE/calibration/oversized_clusters/panel_rates.sh" "$NEWB" "$CAL" "$PAR" 2>&1 | tee "$CAL/panel_rates.log"
echo "total wall_s $(( $(date +%s) - t0 ))" | tee -a "$CAL/panel_rates.log"
echo "scored: $(ls "$CAL"/persample/*/*/score.ok | wc -l)"
