#!/usr/bin/env bash
# =============================================================================
# build_v14.sh — panel-v1.4 membership rebuild (docs/panel_v1.4/README.md).
#
#   bash calibration/panel_v14/build_v14.sh COMMIT STAGE [CORES]
#
# OLD = build/panel-v1.3 (never written), NEW = build/panel-v1.4. Downstream-only
# rebuild (docs/PANEL_BUILD.md) restricted to the 1,560 members:
#   prep    git archive COMMIT -> NEW/code; release description; aggregate.yaml with
#           the member-restricted sample sheets (NEW/config/sample_sheets, written by
#           scripts/select_panel_members.py --sheets-out)
#   plan    rebuild_downstream.sh --plan-old (dry run of the new config on OLD's tree)
#   link    link_upstream.py --apply, non-member sample directories excluded
#   dry     rebuild_downstream.sh --dry-run (held-rule and hard-link checks)
#   run     rebuild_downstream.sh (the rebuild; verifies the inventory and the release)
#   resume  rebuild_downstream.sh --resume
#   plots   the cohort QC plots of rules plot_size_distribution / plot_chromosome_density /
#           plot_breakpoint_resolution, one at a time (--cores 1) in the build's Snakemake
#           work directory: on the two large ONT cohorts each R process holds 30-45 GB, and
#           three at once exhausted freya's 123 GB (no swap) in the first run
#   sniffles  panel_sniffles_population alone (SNIFFLES_CORES, default 6 threads = what the
#           panel-v1.0 build used; the rule asks for threads.sv_callers = 16, Snakemake caps it at
#           --cores; at 10 threads alone it was OOM-killed): its workers reach ~11-13 GB each,
#           and next to the per-sample jobs MemAvailable fell to 2 GB in the second run
# Every command is appended to NEW/provenance/rebuild_commands.log (set -x).
# Environment: freya; image cxsv-pipeline:ba820f7b2bd3 (the panel-v1.3 build image).
# =============================================================================
set -euo pipefail
COMMIT=$1 STAGE=$2 CORES=${3:-28}
OLD=/mnt/sargasso1/CxSV/build/panel-v1.3
NEW=/mnt/sargasso1/CxSV/build/panel-v1.4
REPO=${REPO:-/home/minknow/scratch/repos/CxSV-v14}
export CXSV_SIF=${CXSV_SIF:-/mnt/sargasso1/CxSV/bundles/_images/img-ba820f7b2bd3/cxsv-pipeline.sif}
export CXSV_REBUILD_WORKDIR=${CXSV_REBUILD_WORKDIR:-/home/minknow/scratch/v14/panel_v14_wd}
export CXSV_REBUILD_FORCERUN="panel_callability_masks panel_sniffles_population cohort_population_vcf cohort_consensus_vcf plot_breakpoint_resolution"
T=$NEW/code/scripts/panel_build
mkdir -p "$NEW/provenance"
exec > >(tee -a "$NEW/provenance/rebuild_commands.log") 2>&1
echo "== $(date -u +%FT%TZ) stage $STAGE commit $COMMIT cores $CORES"
set -x
case "$STAGE" in
prep)
    [ ! -e "$NEW/code" ] || { echo "NEW/code exists; stop"; exit 1; }
    mkdir -p "$NEW/code"
    git -C "$REPO" archive "$COMMIT" | tar -x -C "$NEW/code"
    git -C "$REPO" rev-parse "$COMMIT" > "$NEW/code/COMMIT"
    # the members the build uses must equal the committed membership table
    cmp "$NEW/config/panel_v1.4_members.tsv" "$NEW/code/config/panel_v1.4_members.tsv"
    cat > "$NEW/provenance/release_description.txt" <<EOF
panel-v1.4: membership rebuild of panel-v1.3 (cxsv-panel-20261111-aa64baf08272, tag panel-v1.3)
with $(cat "$NEW/code/COMMIT") (PI decision 2026-12-13): one genome per individual (the highest
registry coverage_x) and library-QC-flagged genomes removed (flagged_v1.1.tsv), 1,560 genomes of
1,560 individuals (config/panel_v1.4_members.tsv; docs/panel_v1.4/README.md). Calling code and
parameters unchanged. Callers, filters, merged calls, per-sample callability masks and tool versions
are panel-v1.3's, hard-linked (provenance/reused_upstream.tsv); 1 kb depth copied from
build/cn_depth_v1. Recomputed on the members: copy-number PoN, segments and linkage, per-sample CxSV
discovery, junction sites and carriers, callability tables, Sniffles2 population genotyping, cohort
merges and the release.
EOF
    python3 "$T/make_aggregate_yaml.py" "$OLD" "$NEW" "$NEW/provenance/release_description.txt" \
        --cn-depth-precomputed /mnt/sargasso1/CxSV/build/cn_depth_v1 \
        --cn-strata-table "$NEW/code/calibration/cn_linkage/panel_strata_v1.tsv" \
        --sample-sheets-dir "$NEW/config/sample_sheets"
    # held rules: their code must be unchanged since the panel-v1.3 build commit
    git -C "$REPO" diff --stat 1c9c80d0e2c608c6709eb8aaea19b2c61fa34298 "$COMMIT" -- \
        workflow/rules/calling.smk workflow/rules/per_sample.smk workflow/rules/caller_checks.smk \
        workflow/rules/panel_callability.smk workflow/scripts/callable_mask.sh \
        workflow/scripts/check_svim_output.py envs/cxsv-pipeline.explicit.txt envs/cxsv-pipeline.lock.yaml > "$NEW/provenance/held_code_diff.txt"
    ;;
plan)
    bash "$T/rebuild_downstream.sh" "$OLD" "$NEW" "$CORES" --plan-old ;;
link)
    EXC=(); while read -r rx; do EXC+=(--exclude "$rx"); done < "$NEW/config/nonmember_exclude_regex.txt"
    python3 "$T/link_upstream.py" --old "$OLD/results/panel" --new "$NEW/results/panel" \
        --dryrun "$NEW/provenance/dryrun_oldtree.txt" --inventory "$NEW/provenance/reused_upstream.tsv" \
        --include-log svim.log "${EXC[@]}" --apply ;;
dry)
    bash "$T/rebuild_downstream.sh" "$OLD" "$NEW" "$CORES" --dry-run
    cp "$CXSV_REBUILD_WORKDIR/dryrun.txt" "$NEW/provenance/dryrun_new.txt" ;;
run)
    t0=$SECONDS
    bash "$T/rebuild_downstream.sh" "$OLD" "$NEW" "$CORES"
    echo "rebuild wall_s $((SECONDS - t0))" | tee -a "$NEW/provenance/rebuild_timing.txt" ;;
resume)
    t0=$SECONDS
    bash "$T/rebuild_downstream.sh" "$OLD" "$NEW" "$CORES" --resume
    echo "resume wall_s $((SECONDS - t0))" | tee -a "$NEW/provenance/rebuild_timing.txt" ;;
plots)
    source "$T/lib.sh"
    WD=$CXSV_REBUILD_WORKDIR TMP="$HOME/scratch/cxsv_panel_build/tmp/aggregate-$(basename "$NEW")"
    mkdir -p "$TMP"; export CXSV_EXTRA_BINDS="${CXSV_EXTRA_BINDS:-} $WD"
    ulimit -Sn "$(ulimit -Hn)"
    ALLOW=(plot_size_distribution plot_chromosome_density plot_breakpoint_resolution cohort_population_vcf)
    # a killed run leaves its lock behind
    cxsv_container "$WD" "$TMP" snakemake -s "$NEW/code/workflow/panel/Snakefile" --directory "$WD" \
        --configfile "$NEW/aggregate.yaml" --unlock
    for c in 1kGP_PacBio_CHM13 1kGP_LRSC_ONT_CHM13 1kGP_ONT_1019_CHM13; do
        for f in sv_size_distribution chromosome_density breakpoint_resolution; do
            tgt="$NEW/results/panel/cohorts/$c/plots/$f.pdf"
            # the target goes first: --allowed-rules takes every following word
            sm1() { cxsv_container "$WD" "$TMP" snakemake "$tgt" -s "$NEW/code/workflow/panel/Snakefile" --directory "$WD" \
                    --configfile "$NEW/aggregate.yaml" --cores 1 --rerun-incomplete "$@" --allowed-rules "${ALLOW[@]}"; }
            sm1 -n > "$WD/plots_dry.txt" 2>&1 || { tail -20 "$WD/plots_dry.txt"; exit 1; }
            awk '/^Job stats/{f=1} f' "$WD/plots_dry.txt" | head -8 || true     # SIGPIPE under pipefail
            sm1 >> "$WD/plots.log" 2>&1 || { tail -30 "$WD/plots.log"; exit 1; }
            ls -la "$tgt"
        done
    done ;;
sniffles)
    source "$T/lib.sh"
    WD=$CXSV_REBUILD_WORKDIR TMP="$HOME/scratch/cxsv_panel_build/tmp/aggregate-$(basename "$NEW")"
    mkdir -p "$TMP"; export CXSV_EXTRA_BINDS="${CXSV_EXTRA_BINDS:-} $WD"
    ulimit -Sn "$(ulimit -Hn)"
    tgt="$NEW/results/panel/panel/sniffles_population/sniffles_population.vcf"
    smS() { cxsv_container "$WD" "$TMP" snakemake "$tgt" -s "$NEW/code/workflow/panel/Snakefile" --directory "$WD" \
            --configfile "$NEW/aggregate.yaml" --cores "${SNIFFLES_CORES:-6}" --rerun-incomplete "$@" --allowed-rules panel_sniffles_population; }
    smS --unlock
    smS -n > "$WD/sniffles_dry.txt" 2>&1 || { tail -20 "$WD/sniffles_dry.txt"; exit 1; }
    t0=$SECONDS
    smS > "$WD/sniffles.log" 2>&1 || { tail -30 "$WD/sniffles.log"; exit 1; }
    echo "sniffles population wall_s $((SECONDS - t0))" | tee -a "$NEW/provenance/rebuild_timing.txt"
    ls -la "$tgt" ;;
*) echo "unknown stage $STAGE"; exit 2 ;;
esac
