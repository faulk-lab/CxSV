#!/usr/bin/env bash
# Commands run for test_genomes_v14_20261214 (2026-12-14). Record, not a pipeline.
# NOTE: this bundle was deleted on 2026-12-15 (superseded by cxsv-bundle-20261214-1d7222b69ccd);
# provenance in /mnt/sargasso1/CxSV/build/panel-v1.4/provenance/deleted_bundle_20261214-39988f364cd3/. Re-run with B set to the current bundle.
B=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-39988f364cd3
TG=/mnt/sargasso1/CxSV/patient_test_runs/test_genomes_v14_20261214

# 1. dry run then run, in place on the node holding each v1.3 workdir (~/scratch/monkeymeth_v13_r3 = 718df79 runs)
for nodespec in "shadowfax:BOC_1882 BOC_2057" "keurig:BOC_3537 BOC_7308" "betsy:BOC_2865 BOC_4433" "athena:BOC_5002 BOC_5883"; do
  n=${nodespec%%:*}; s=${nodespec#*:}
  ssh $n "BUNDLE=$B SRC=\$HOME/scratch/monkeymeth_v13_r3 DST=\$HOME/scratch/monkeymeth_v14 OUTROOT=$TG DRY=1 bash $TG/code/rescore_downstream.sh 8 $s" \
    > $TG/logs/rescore_dry_$n.log 2>&1 &
done; wait
# (same loop without DRY=1 -> logs/rescore_<node>.log)

# 2. BOC_3559 (freya): rebuild the v1.3 workdir (re-intake + NAS copy of results/patient), then re-score
BUNDLE=$B bash $TG/code/reintake_boc3559.sh 18 > $TG/logs/reintake_boc3559.log 2>&1
BUNDLE=$B SRC=/home/minknow/scratch/monkeymeth_v13 DST=/home/minknow/scratch/monkeymeth_v14 OUTROOT=$TG \
  bash $TG/code/rescore_downstream.sh 16 BOC_3559 > $TG/logs/rescore_freya.log 2>&1

# 3. v1.3 vs v1.4 tables (local; v1.3 = monkeymeth_v13_20261112/final_bundle_718df799a826/<s>/results/.../scoring/cxsv_scores.tsv,
#    v1.4 = $TG/<s>/results/.../scoring/cxsv_scores.tsv, copied as <dir>/<sample>/cxsv_scores.tsv)
python code/compare_patient_tiers.py v13 v14 comparison/test_genomes_v13_v14 \
  --locus BOC_2057:chr11:1440000-1530000:BRSK2 --locus BOC_4433:chr17:31902782-32067453:NF1
