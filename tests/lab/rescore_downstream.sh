#!/usr/bin/env bash
# =============================================================================
# rescore_downstream.sh - re-score finished patient runs DOWNSTREAM of the callers
# with a newer bundle (e.g. a new panel release), reusing each run's caller,
# filter, merge, copy-number depth and library-QC outputs unchanged.
#
#   BUNDLE=... SRC=... DST=... OUTROOT=... bash rescore_downstream.sh CORES SAMPLE [SAMPLE ...]
#
#   SRC/<SAMPLE>   finished patient workdir (results/intake/<S>/<S>.hs1.cram + results/patient/...,
#                  sheet/run.yaml as written by the intake + patient runs)
#   DST/<SAMPLE>   new node-local workdir: the intake CRAM and index are HARD-LINKED (read-only
#                  inputs); everything else in results/ is COPIED (rsync -a, mtimes kept),
#                  because cn_linkage.py rewrites some files in place.
#   OUTROOT        NAS destination; results are rsynced there without CRAMs.
#   DRY=1          dry run only.
#
# run_cxsv.sh patient ... -- --rerun-triggers mtime --allowed-rules $ALLOW
# The dry run must plan NO caller/filter/merge/cn_depth/library_qc/reference-check rule
# (checked with FORBID below; the script stops otherwise). Bundle scripts are git-archived
# with the commit time, so every allowed rule that lists a script as input re-runs.
# =============================================================================
set -uo pipefail
CORES="${1:?usage: rescore_downstream.sh CORES SAMPLE...}"; shift
BUNDLE="${BUNDLE:?set BUNDLE}"; SRC="${SRC:?set SRC}"; DST="${DST:?set DST}"; OUTROOT="${OUTROOT:?set OUTROOT}"
ALLOW="all sample_vcf_to_bed sample_cluster_sv sample_classify_cxsv sample_extract_cxsv_vcf cn_params_json cn_segment
  sample_cn_linkage sample_annotate_cxsv sample_junctions calling_fingerprint verify_panel_release check_panel_compatibility
  classify_patient_cxsv catalogue_hits locus_depth scoring_params score_cxsv clinician_report_text clinician_report
  patient_private_vcf sample_sv_summary patient_plot_complexity_class patient_plot_genomic_context tool_versions"
FORBID='^(localrule|rule) (check_cram_reference|run_sniffles|run_cutesv|run_svim|check_svim_output|filter_|merge_sv_callers|cn_depth|library_qc|index_cram|index_bam|build_ref_cache)'
# shellcheck disable=SC1091
source "$BUNDLE/bundle.env"
rc_all=0
for SAMPLE in "$@"; do
  S="$SRC/$SAMPLE"; W="$DST/$SAMPLE"; OUT="$OUTROOT/$SAMPLE"
  [ -f "$S/results/intake/$SAMPLE/$SAMPLE.hs1.cram" ] || { echo "SKIP $SAMPLE: no intake CRAM under $S on $(hostname)"; rc_all=1; continue; }
  if [ ! -d "$W/results" ]; then
    mkdir -p "$W/results/intake/$SAMPLE"
    ln "$S/results/intake/$SAMPLE/$SAMPLE.hs1.cram" "$S/results/intake/$SAMPLE/$SAMPLE.hs1.cram.crai" "$W/results/intake/$SAMPLE/"
    rsync -a --exclude '*.cram' --exclude '*.crai' "$S/results/" "$W/results/"
    cp -a "$S/sheet" "$W/"
  fi
  mkdir -p "$W/.tmp"
  RUN=("$BUNDLE/run_cxsv.sh" patient --workdir "$W" --config "$W/sheet/run.yaml" --bind "$W/sheet" --cores "$CORES")
  "${RUN[@]}" --dry-run -- --rerun-triggers mtime --allowed-rules $ALLOW > "$W/dryrun.rescore.txt" 2>&1
  drc=$?
  echo "== $SAMPLE dry run rc=$drc"; grep -E '^(localrule|rule) ' "$W/dryrun.rescore.txt" | sort | uniq -c
  if [ $drc -ne 0 ] || grep -Eq "$FORBID" "$W/dryrun.rescore.txt"; then
    echo "STOP $SAMPLE: dry run failed or plans an upstream rule"; grep -E "$FORBID" "$W/dryrun.rescore.txt"; rc_all=1; continue
  fi
  [ "${DRY:-0}" = 1 ] && continue
  T0=$(date +%s); START=$(date -Is)
  "${RUN[@]}" -- --rerun-triggers mtime --allowed-rules $ALLOW > "$W/run_cxsv.rescore.log" 2>&1
  RC=$?
  "$BUNDLE/run_cxsv.sh" netcheck > "$W/netcheck.rescore.txt" 2>&1 || true
  {
    echo -e "sample\t$SAMPLE"
    echo -e "mode\tdownstream re-score (callers, filters, merge, cn_depth, library_qc reused; --rerun-triggers mtime --allowed-rules)"
    echo -e "earlier_run\t$(hostname):$S"; echo -e "node\t$(hostname)"; echo -e "bundle_id\t$CXSV_BUNDLE_ID"
    echo -e "bundle_commit\t$CXSV_COMMIT"; echo -e "panel_release\t$CXSV_RELEASE_ID"; echo -e "allowed_rules\t$(echo $ALLOW)"
    echo -e "start\t$START"; echo -e "end\t$(date -Is)"; echo -e "wall_s\t$(( $(date +%s)-T0 ))"
    echo -e "netcheck\t$(tr '\n' ' ' < "$W/netcheck.rescore.txt" | cut -c1-300)"
    echo -e "panel_compatibility\t$(grep '^status' "$W/results/patient/panel_compatibility.txt" 2>/dev/null | cut -d' ' -f2-)"
    echo -e "planned_jobs\t$(awk '/^total/{print $2; exit}' "$W/dryrun.rescore.txt")"
    echo -e "exit_code\t$RC"
  } > "$W/rescore_record.tsv"
  mkdir -p "$OUT"
  rsync -rtL --no-perms --exclude '.snakemake' --exclude '.tmp' --exclude '*.cram' --exclude '*.crai' --exclude 'ref/' \
    "$W/results" "$W/config" "$W/sheet" "$W/run_cxsv.rescore.log" "$W/dryrun.rescore.txt" "$W/netcheck.rescore.txt" \
    "$W/rescore_record.tsv" "$OUT/" 2>/dev/null
  echo "$SAMPLE rescore rc=$RC wall=$(( $(date +%s)-T0 ))s node=$(hostname)"
  [ $RC -eq 0 ] || rc_all=1
done
exit $rc_all
