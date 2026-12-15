#!/usr/bin/env bash
# Commands run for pos_control_HG00318_v14_20261214 (freya, 2026-12-14). Record, not a pipeline:
# each block was run as a separate job; working copies lived in /home/minknow/scratch/pcv14 (since removed).
# NOTE: this bundle was deleted on 2026-12-15 (superseded by cxsv-bundle-20261214-1d7222b69ccd);
# provenance in /mnt/sargasso1/CxSV/build/panel-v1.4/provenance/deleted_bundle_20261214-39988f364cd3/. Re-run with B set to the current bundle.
B=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-39988f364cd3
P=/mnt/sargasso1/CxSV/datasets/pos_control_HG00318
R=/home/minknow/scratch/repos/CxSV-pcrun          # clone of faulk-lab/CxSV, branch pc-hg00318-v14-runs
A=$P/addons

# 1. full genome (12 cores): bundle code for all pipeline steps; driver from the branch
cd $R
PC=$P POS_CRAM=$P/release/pos_control_HG00318.hs1.minimap2.cram PC_INDIVIDUAL=HG00318 PANEL_EXCLUDE=HG00318 \
ADDONS="$A/E13 $A/L01 $A/L02 $A/L03 $A/L04" EVENTS=$A/events_E01-E13+L01-L04.yaml \
  bash tests/lab/pos_control_full_genome.sh $B /home/minknow/scratch/pcv14/pc_full 12

# 2. reconstruction vs truth, in the bundle SIF
S=/home/minknow/scratch/pcv14/pc_full/run/results/patient/samples/pos_control/pos_control
singularity exec --containall --net --network none --bind $B:/bundle:ro --bind /home/minknow/scratch/pcv14/pc_full \
  --bind $P:$P:ro $B/container/cxsv-pipeline.sif python /bundle/repo/tests/positive_control/recon_vs_truth.py \
  --run $S --truth $P/release/truth/events.yaml --truth $A/L01/addon.yaml --truth $A/L02/addon.yaml \
  --truth $A/L03/addon.yaml --truth $A/L04/addon.yaml --genes /bundle/resources/genes.final.bed \
  --out-tsv recon_vs_truth.tsv --out-json recon_vs_truth.json --out-figure recon_vs_truth.png

# 3. ten-slice regression (conda env cxsv-pipeline, repository code at the branch commit)
source ~/miniforge3/etc/profile.d/conda.sh && conda activate cxsv-pipeline
CORES=8 RERUN=1 PC=$P POS_CRAM=$P/release/pos_control_HG00318.hs1.minimap2.cram PC_INDIVIDUAL=HG00318 \
  bash tests/lab/pos_control_regression.sh /home/minknow/scratch/pcv14/regression 10

# 4. comparison with the BOC_3559 control (local; inputs: this run's score.events.tsv + cxsv_scores.tsv,
#    the 3559 v1.3 source data of manuscript draft 0.5 (Drive CxSV-v2/manuscript/MANUSCRIPT_DRAFT.0.5_files/
#    source_data/positive_control), replace BEDs of the release and add-ons)
python code/compare_pos_control_hosts.py --old <0.5 source_data/positive_control> --old-label "BOC_3559, v1.3" \
  --new <full_genome score + scoring tables> --new-label "HG00318, v1.4" \
  --replace-bed $P/release/truth/replace_all.bed $(for a in E13 L01 L02 L03 L04; do echo --replace-bed $A/$a/reads/$a.replace.bed; done) \
  --runtime-old 6122 --runtime-new 5978 \
  --host-old "host depth, autosomes (x)=~39;read N50 (bp)=12,836;mean read identity (%)=98.09;panel=v1.3, 1,582 individuals" \
  --host-new "host depth, autosomes (x)=52.4;read N50 (bp)=28,450;mean read identity (%)=98.48;panel=v1.4, 1,559 of 1,560 used" \
  --title "11 of 13 designed Tier 1 events stay Tier 1 on HG00318" --out comparison/pc_hosts_v13_v14
python code/compare_regression_hosts.py docs/POSITIVE_CONTROL.md regression/score.events.tsv HG00318 \
  comparison/regression_10slice_3559_vs_HG00318

# 5. comparison with the BOC_3559 control after the gene-dosage fix (2026-12-15; local; new = full-genome
#    score.events.tsv + cxsv_scores.tsv of patient_test_runs/dosage_fix_v14_20261215/control/full_genome;
#    replace BEDs as in step 4). Figure in docs/figures/pc_hg00318_v14/, tables in docs/pc_hg00318_v14/.
python tests/positive_control/compare_pos_control_hosts.py --old <0.5 source_data/positive_control> --old-label "BOC_3559, v1.3" \
  --new <fixed full_genome score + scoring tables> --new-label "HG00318, v1.4 (fixed bundle)" \
  --replace-bed $P/release/truth/replace_all.bed $(for a in E13 L01 L02 L03 L04; do echo --replace-bed $A/$a/reads/$a.replace.bed; done) \
  --runtime-old 6122 --runtime-new 6200 \
  --host-old "host depth, autosomes (x)=~39;read N50 (bp)=12,836;mean read identity (%)=98.09;panel=v1.3, 1,582 individuals" \
  --host-new "host depth, autosomes (x)=52.4;read N50 (bp)=28,450;mean read identity (%)=98.48;panel=v1.4, 1,559 of 1,560 used" \
  --title "12 of 13 designed Tier 1 events reach Tier 1 on HG00318" --out docs/figures/pc_hg00318_v14/pc_hosts_3559v13_hg00318v14fix
