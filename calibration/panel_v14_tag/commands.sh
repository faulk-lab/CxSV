#!/usr/bin/env bash
# Commands run for the panel-v1.4 tag, finalization, tagged bundle and patient switch (2026-12-15, freya,
# US Central). Record, not a pipeline.
R=/home/minknow/scratch/repos/CxSV-v14tag        # clone of faulk-lab/CxSV; detached at tag panel-v1.4 for steps 3-6
REL=/mnt/sargasso1/CxSV/build/panel-v1.4/results/panel/release
B=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261215-cbe4ac1ec748
OLD=/mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261214-1d7222b69ccd
REC=/mnt/sargasso1/CxSV/patient_test_runs/panel_v14_tag_20261215
# 0. the tag commit descends from the release source and has the same calling code (18 paths)
git -C $R merge-base --is-ancestor 39988f3 cbe4ac1
git -C $R diff --name-only 39988f3 cbe4ac1 -- $(cd $R/workflow/lib && python3 -c "import cxsv_fingerprint as f; print(' '.join('workflow/'+p for p in f.CALLING_CODE))") config/calling.yaml   # empty
# 1. annotated tag (Chris Faulk) on main cbe4ac1, pushed
git -C $R tag -a panel-v1.4 -F tag_message.txt cbe4ac1ec7484b3d560533d27f1632d913c3d8af && git -C $R push push refs/tags/panel-v1.4
# 2. finalize the release
bash finalize_v14.sh $R
# 3. bundle from the tag
cd $R && git checkout --detach panel-v1.4
bash scripts/make_bundle.sh bundle --commit panel-v1.4 --release $REL
$B/run_cxsv.sh verify-bundle; $B/run_cxsv.sh verify-release; sha256sum $B/MANIFEST.sha256
# 4. validation (stand-in HG01868 copied to freya scratch, sha256 checked) and, in parallel,
#    the HG00318 whole-genome positive control (12 cores)
bash validate_v14tag.sh
bash pc_full_v14tag.sh $R $B ~/scratch/v14tag/pc_full $REC/control/full_genome
# 5. post-tag comparison with the untagged bundle 1d7222b69ccd
python3 compare_post_tag.py --label HG01868 \
  --old /mnt/sargasso1/CxSV/build/panel-v1.4/validation_cxsv-bundle-20261214-1d7222b69ccd/HG01868_offline_singularity \
  --new $REC/validation/HG01868_offline_singularity --out $REC/comparison/HG01868
python3 compare_post_tag.py --label HG00318_full \
  --old /mnt/sargasso1/CxSV/patient_test_runs/dosage_fix_v14_20261215/control/full_genome \
  --new $REC/control/full_genome --out $REC/comparison/control_full_genome
# 6. deposit copy refreshed with the finalized release
bash refresh_deposit_v14.sh
