#!/usr/bin/env bash
# =============================================================================
# freya_chain.sh - the freya part of the gene-dosage fix re-scores (2026-12-15), one memory-heavy
# step at a time, each with its own exit code (a failed step does not stop the next):
#   1. HG00318 positive control, whole genome, through the FIXED bundle: re-splice E13 + L01-L04
#      into the release CRAM and run the patient workflow in full (the spliced CRAM of the v1.4
#      run had been deleted, so its caller outputs cannot be reused); then recon_vs_truth.
#      Same driver, options and cores as pos_control_HG00318_v14_20261214 (12 cores).
#   2. Ten-slice regression on HG00318 (conda env cxsv-pipeline, repository code = main 1d7222b),
#      CORES=8 RERUN=1, as in the v1.4 record.
#   3. BOC_3559: re-intake (its node-local workdir is gone; test_genomes_v14_20261214/code/
#      reintake_boc3559.sh) then rescore_downstream.sh with the fixed bundle (16 cores).
# Results are copied to the NAS record without CRAMs/BAMs.
#   bash freya_chain.sh REPO_CLONE SCRATCH REC
# =============================================================================
set -uo pipefail
R=$1; D=$2; REC=$3
B=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-1d7222b69ccd
P=/mnt/sargasso1/CxSV/datasets/pos_control_HG00318; A=$P/addons
TG14=/mnt/sargasso1/CxSV/patient_test_runs/test_genomes_v14_20261214
mkdir -p "$REC/control/full_genome" "$REC/control/regression" "$REC/test_genomes" "$REC/logs"
cd "$R"; git rev-parse HEAD > "$REC/control/driver_commit.txt"

echo "== 1. full genome $(date -Is)"
W=$D/pc_full; t0=$(date +%s)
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
  --out-figure "$W/recon_vs_truth/recon_vs_truth.png" > recon_vs_truth.log 2>&1 )   # absolute: --containall drops the cwd
echo "recon_vs_truth rc=$?"
cp tests/lab/pos_control_full_genome.sh "$REC/control/full_genome/driver_pos_control_full_genome.sh"
echo "$rc1" > "$REC/control/full_genome/driver_exit.txt"; cp "$W.driver.out" "$REC/control/full_genome/driver.out"
rsync -rt --no-perms --exclude '*.cram' --exclude '*.crai' --exclude '*.bam' --exclude '*.bai' --exclude '.snakemake' \
  --exclude '.tmp' --exclude 'ref/' "$W/" "$REC/control/full_genome/"

echo "== 2. regression $(date -Is)"
source ~/miniforge3/etc/profile.d/conda.sh && conda activate cxsv-pipeline
t0=$(date +%s)
CORES=8 RERUN=1 PC=$P POS_CRAM=$P/release/pos_control_HG00318.hs1.minimap2.cram PC_INDIVIDUAL=HG00318 \
  bash tests/lab/pos_control_regression.sh "$D/regression" 10 > "$D/regression.driver.out" 2>&1
rc2=$?; echo "regression rc=$rc2 wall_s $(( $(date +%s)-t0 ))"
conda deactivate
cp tests/lab/pos_control_regression.sh "$REC/control/regression/driver_pos_control_regression.sh"
echo "$rc2" > "$REC/control/regression/driver_exit.txt"; cp "$D/regression.driver.out" "$REC/control/regression/driver.out"
rsync -rt --no-perms --exclude '*.cram' --exclude '*.crai' --exclude '*.bam' --exclude '*.bai' --exclude '.snakemake' \
  --exclude '.tmp' --exclude 'slices/' --exclude 'ref/' "$D/regression/" "$REC/control/regression/"

echo "== 3. BOC_3559 $(date -Is)"
t0=$(date +%s)
BUNDLE=$B bash "$TG14/code/reintake_boc3559.sh" 18 > "$REC/logs/reintake_boc3559.log" 2>&1
rc3=$?; echo "reintake rc=$rc3 wall_s $(( $(date +%s)-t0 ))"
if [ $rc3 -eq 0 ]; then
  BUNDLE=$B SRC=/home/minknow/scratch/monkeymeth_v13 DST=/home/minknow/scratch/monkeymeth_v14fix OUTROOT=$REC/test_genomes \
    bash "$REC/code/rescore_downstream.sh" 16 BOC_3559 > "$REC/logs/rescore_freya.log" 2>&1
  rc4=$?; echo "BOC_3559 rescore rc=$rc4"; tail -3 "$REC/logs/rescore_freya.log"
fi
echo "chain done $(date -Is) rc full=$rc1 regression=$rc2 reintake=$rc3"
