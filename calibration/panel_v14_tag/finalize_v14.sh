#!/usr/bin/env bash
# finalize_v14.sh - record tag panel-v1.4 in release.json of cxsv-panel-20261213-aa64baf08272
# (same procedure as panel-v1.3: docs/panel_v1.3/README.md section 6, "Finalise").
#   bash finalize_v14.sh CLONE      (CLONE = checkout of faulk-lab/CxSV that has tag panel-v1.4)
set -euo pipefail
CLONE=$1
REL=/mnt/sargasso1/CxSV/build/panel-v1.4/results/panel/release
PROV=/mnt/sargasso1/CxSV/build/panel-v1.4/provenance
test "$(git -C "$CLONE" rev-parse 'panel-v1.4^{commit}')" = cbe4ac1ec7484b3d560533d27f1632d913c3d8af
# 1. pre-finalize copies (refuse to overwrite an earlier copy)
test ! -e "$PROV/pre_finalise"
mkdir -p "$PROV/pre_finalise"
cp -p "$REL/release.json" "$REL/release_manifest.tsv" "$PROV/pre_finalise/"
( cd "$PROV/pre_finalise" && sha256sum release.json release_manifest.tsv > SHA256SUMS && cat SHA256SUMS )
# 2. finalize (tag on a descendant of the release source with identical calling code)
source ~/miniforge3/etc/profile.d/conda.sh && conda activate cxsv-pipeline
cd "$CLONE"
python workflow/scripts/write_release_metadata.py --finalise "$REL" --git-tag panel-v1.4 \
  --project-dir "$CLONE" --allow-descendant-tag
# 3. verify and record
python workflow/scripts/verify_panel_release.py "$REL" --out "$PROV/verify_panel_release_final.txt"
echo "manifest rows changed (expect only release.json):"
diff "$PROV/pre_finalise/release_manifest.tsv" "$REL/release_manifest.tsv" | grep -E '^[<>]' | cut -f1 | sort | uniq -c || true
sha256sum "$REL/release_manifest.tsv" "$REL/release.json"
python -c "import json,sys;d=json.load(open(sys.argv[1]));print(json.dumps(d['source'],indent=1));print('finalised_utc',d['finalised_utc'])" "$REL/release.json"
