#!/usr/bin/env bash
# =============================================================================
# pc_full_v14tag.sh - HG00318 positive control, whole genome, through the TAGGED panel-v1.4 bundle
# (post-tag check, 2026-12-15). Same driver, options and cores as the untagged 1d7222b bundle's run
# (patient_test_runs/dosage_fix_v14_20261215/code/freya_chain.sh step 1): re-splice E13 + L01-L04
# into the release CRAM (pos_control_HG00318_v14 recipe), run the patient workflow in full with
# PC_INDIVIDUAL=HG00318 (sheet individual_id) and PANEL_EXCLUDE=HG00318 (panel_exclude_individuals),
# then recon_vs_truth. Results are copied to the NAS record without CRAMs/BAMs.
#   bash pc_full_v14tag.sh REPO_CLONE BUNDLE WORKDIR REC_DIR
# =============================================================================
set -uo pipefail
R=$1; B=$2; W=$3; REC=$4
P=/mnt/sargasso1/CxSV/datasets/pos_control_HG00318; A=$P/addons
mkdir -p "$REC"; cd "$R"; git rev-parse HEAD > "$REC/driver_commit.txt"
echo "== full genome $(date -Is) bundle $B"
t0=$(date +%s)
PC=$P POS_CRAM=$P/release/pos_control_HG00318.hs1.minimap2.cram PC_INDIVIDUAL=HG00318 PANEL_EXCLUDE=HG00318 \
ADDONS="$A/E13 $A/L01 $A/L02 $A/L03 $A/L04" EVENTS=$A/events_E01-E13+L01-L04.yaml \
  bash tests/lab/pos_control_full_genome.sh "$B" "$W" 12 > "$W.driver.out" 2>&1
rc1=$?; echo "full genome rc=$rc1 wall_s $(( $(date +%s)-t0 ))"
S=$W/run/results/patient/samples/pos_control/pos_control
mkdir -p "$W/recon_vs_truth"
( cd "$W/recon_vs_truth" && singularity exec --containall --net --network none --bind "$B:/bundle:ro" --bind "$W" \
  --bind "$P:$P:ro" "$B/container/cxsv-pipeline.sif" python /bundle/repo/tests/positive_control/recon_vs_truth.py \
  --run "$S" --truth "$P/release/truth/events.yaml" --truth "$A/L01/addon.yaml" --truth "$A/L02/addon.yaml" \
  --truth "$A/L03/addon.yaml" --truth "$A/L04/addon.yaml" --genes /bundle/resources/genes.final.bed \
  --out-tsv "$W/recon_vs_truth/recon_vs_truth.tsv" --out-json "$W/recon_vs_truth/recon_vs_truth.json" \
  --out-figure "$W/recon_vs_truth/recon_vs_truth.png" > recon_vs_truth.log 2>&1 )
echo "recon_vs_truth rc=$?"
cp tests/lab/pos_control_full_genome.sh "$REC/driver_pos_control_full_genome.sh"
echo "$rc1" > "$REC/driver_exit.txt"; cp "$W.driver.out" "$REC/driver.out"
rsync -rt --no-perms --exclude '*.cram' --exclude '*.crai' --exclude '*.bam' --exclude '*.bai' --exclude '.snakemake' \
  --exclude '.tmp' --exclude 'ref/' "$W/" "$REC/"
echo "done $(date -Is) rc=$rc1"
