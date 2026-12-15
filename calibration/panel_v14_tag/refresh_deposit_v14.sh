#!/usr/bin/env bash
# refresh_deposit_v14.sh - bring the NAS deposit copy of panel-v1.4 in line with the FINALIZED release
# (tag panel-v1.4, 2026-12-15). Only release.json and release_manifest.tsv changed at finalization.
#   bash refresh_deposit_v14.sh
set -euo pipefail
REL=/mnt/sargasso1/CxSV/build/panel-v1.4/results/panel/release
PRE=/mnt/sargasso1/CxSV/build/panel-v1.4/provenance/pre_finalise
D=/mnt/sargasso1/CxSV/deposits/CxSV_background-panel-v1.4_cxsv-panel-20261213-aa64baf08272
T=$(mktemp -d ~/scratch/v14tag/deposit_refresh.XXXX)
# 0. the deposit holds the pre-finalize files (otherwise stop: something else changed it)
cmp "$D/data/release.json" "$PRE/release.json"; cmp "$D/data/release_manifest.tsv" "$PRE/release_manifest.tsv"
cp -p "$D/MD5SUMS" "$T/MD5SUMS.before"; cp -p "$D/README.md" "$T/README.md.before"
# 1. copy the two finalized files
cp "$REL/release.json" "$D/data/release.json"; cp "$REL/release_manifest.tsv" "$D/data/release_manifest.tsv"
# 2. MD5SUMS = md5 of every file of the finalized SOURCE release, same order/format as before
( cd "$REL" && cut -c35- "$T/MD5SUMS.before" | while IFS= read -r f; do md5sum "$f"; done ) > "$T/MD5SUMS.new"
test "$(wc -l < "$T/MD5SUMS.new")" = "$(wc -l < "$T/MD5SUMS.before")"
echo "MD5SUMS lines changed:"; diff "$T/MD5SUMS.before" "$T/MD5SUMS.new" | grep -E '^[<>]' || true
# file sets equal: source release, deposit data/, MD5SUMS
( cd "$REL" && find . -type f | sort ) > "$T/src.files"; ( cd "$D/data" && find . -type f | sort ) > "$T/dep.files"
cut -c35- "$T/MD5SUMS.new" | sort > "$T/md5.files"
cmp "$T/src.files" "$T/dep.files" && cmp "$T/src.files" "$T/md5.files" && echo "file sets equal: $(wc -l < "$T/src.files") files"
cp "$T/MD5SUMS.new" "$D/MD5SUMS"
# 3. verify the deposit copy against MD5SUMS and the release against its own manifest
( cd "$D/data" && md5sum -c --quiet "$D/MD5SUMS" ) && echo "deposit md5sum -c: all OK"
source ~/miniforge3/etc/profile.d/conda.sh && conda activate cxsv-pipeline
python ~/scratch/repos/CxSV-v14tag/workflow/scripts/verify_panel_release.py "$D/data" | grep -E 'manifest sha256|files verified|status'
cmp "$D/data/release.json" "$REL/release.json" && cmp "$D/data/release_manifest.tsv" "$REL/release_manifest.tsv" && echo "finalized files identical"
sha256sum "$D/MD5SUMS" "$D/data/release_manifest.tsv" "$D/data/release.json"
echo "backup of previous MD5SUMS/README: $T"
