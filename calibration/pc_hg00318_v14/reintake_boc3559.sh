#!/usr/bin/env bash
# =============================================================================
# reintake_boc3559.sh - rebuild the node-local panel-v1.3 workdir of BOC_3559 so it can
# be re-scored downstream-only (rescore_downstream.sh) like the other eight test genomes.
#
# The v1.3 run of BOC_3559 (freya:~/scratch/monkeymeth_v13/BOC_3559) was cleared from
# freya, and the NAS copy (monkeymeth_v13_20261112/final_bundle_718df799a826/BOC_3559)
# holds every result EXCEPT the intake CRAM (excluded for size). locus_depth reads that
# CRAM, so it is regenerated here by re-running the bundle intake on the same raw modBAM,
# with the same intake settings (sheet/intake.yaml of the v1.3 run: minibatch 4g,
# 18 align threads) and the same workdir path. The intake code (workflow/intake,
# intake_align.sh) and the image are identical between the v1.3 run (1c9c80d) and the
# v1.4 bundle (39988f3). The script then compares the new intake_summary.tsv (read
# counts, CRAM md5), flagstat and idxstats with the v1.3 record, and copies the v1.3
# results/patient tree (rsync -a, not hard links) next to the new intake output.
#   BUNDLE=... bash reintake_boc3559.sh CORES
# =============================================================================
set -euo pipefail
CORES="${1:-18}"; BUNDLE="${BUNDLE:?set BUNDLE}"
NAS=/mnt/sargasso1/CxSV/patient_test_runs/monkeymeth_v13_20261112/final_bundle_718df799a826/BOC_3559
W=/home/minknow/scratch/monkeymeth_v13/BOC_3559          # same path as the v1.3 run
RAW=/mnt/pacific/monkey_meth/Human_raw_data/modbams
[ -s "$RAW/BloodofChildren_3559.allC.m6A.mod.bam" ] || { echo "raw modBAM not visible (is /mnt/pacific mounted?)"; exit 1; }
mkdir -p "$W/sheet"
cp "$NAS/sheet/intake_sheet.tsv" "$NAS/sheet/intake.yaml" "$NAS/sheet/run.yaml" "$W/sheet/"
grep -q "sheet: \"$W/sheet/intake_sheet.tsv\"" "$W/sheet/intake.yaml" || { echo "intake.yaml sheet path differs"; exit 1; }
t0=$(date +%s)
"$BUNDLE/run_cxsv.sh" intake --workdir "$W" --config "$W/sheet/intake.yaml" \
   --bind "$W/sheet" --bind "$RAW" --bind /mnt/sargasso1/CxSV/refs --cores "$CORES" > "$W/run_cxsv.intake.log" 2>&1
echo "intake exit 0, wall $(( $(date +%s)-t0 )) s"
N="$W/results/intake"; O="$NAS/results/intake"
echo "== intake_summary.tsv (v1.3 vs re-intake; columns 4-11: reads_in .. verdict)"
cut -f4-11 "$O/intake_summary.tsv" | tail -1 > "$W/intake_compare.v13.txt"
cut -f4-11 "$N/intake_summary.tsv" | tail -1 > "$W/intake_compare.new.txt"
paste <(head -1 "$O/intake_summary.tsv" | cut -f4-11 | tr '\t' '\n') <(tr '\t' '\n' < "$W/intake_compare.v13.txt") \
      <(tr '\t' '\n' < "$W/intake_compare.new.txt") | tee "$W/intake_compare.tsv"
for f in BOC_3559.flagstat.txt BOC_3559.idxstats.tsv; do
  cmp -s "$O/BOC_3559/$f" "$N/BOC_3559/$f" && echo "$f identical" || echo "$f DIFFERS"
done
cmp -s "$W/intake_compare.v13.txt" "$W/intake_compare.new.txt" && echo "INTAKE IDENTICAL (counts and CRAM md5)" \
  || echo "INTAKE DIFFERS from v1.3 record (see intake_compare.tsv)"
# v1.3 patient results next to the new intake output (copies; cn_linkage rewrites in place)
rsync -a "$NAS/results/patient/" "$W/results/patient/"
echo "v1.3 results/patient copied from the NAS ($(find "$W/results/patient" -type f | wc -l) files)"
