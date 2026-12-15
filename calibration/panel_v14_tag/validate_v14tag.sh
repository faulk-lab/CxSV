#!/usr/bin/env bash
# validate_v14tag.sh - validate_bundle.sh on the tagged panel-v1.4 bundle (freya, 2026-12-15)
set -uo pipefail
cd ~/scratch/repos/CxSV-v14tag
echo "clone HEAD $(git rev-parse HEAD) $(git describe --exact-match HEAD)"
t0=$(date +%s)
CORES=16 STANDIN_RUN=standin_HG01868 bash tests/lab/validate_bundle.sh /mnt/sargasso1/CxSV/bundles/cxsv-bundle-20261215-cbe4ac1ec748 ~/scratch/v14tag/validate ~/scratch/v14tag/standin_HG01868
rc=$?; echo "validate_bundle rc=$rc wall_s $(( $(date +%s)-t0 ))"
