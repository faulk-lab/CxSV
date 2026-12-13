#!/usr/bin/env bash
# build_pc_host.sh STAGE... — rebuild the lab positive control on a new host genome
# (docs/POSITIVE_CONTROL.md, "New host build: HG00318"). The event catalogue, the
# haplotypes and the truth are REUSED unchanged from the original build ($OLD); only the
# host, the read model and the simulated reads are new.
#
# Stages (run in this order; each one is restartable):
#   stage    copy the host alignment to $WORK/host with md5 (source stream = copy), fresh
#            index, header, idxstats, flagstat, primary count, samtools coverage
#   verify   rebuild the haplotypes from $OLD/release/truth/events.yaml and require
#            byte-identical E01-E12 build files; checksum the truth to be reused
#   model    train_read_model.py (badread error + qscore model, length/identity fit, check run)
#   splice   simulate_and_splice.py (E01-E12, local depth / 2 per allele) -> $WORK/release
#   check    check_splice.py (host vs spliced depth, 2 kb bins, windows +/- 25 kb)
#   addons   make_spikein_reads.py for the control only: E13 and L01-L04 at the host's
#            local depth; E13 background-carrier reads copied unchanged from $OLD
#   figures  plot_pc_host_build.py: read-model and splice-depth figures, fit summary and
#            splice QC tables (with the original host for comparison) -> $WORK/splice_qc
#   publish  copy release, truth, host provenance, sim_model and add-ons to $OUT, MD5SUMS
#
# Environment (defaults are the HG00318 build of 2026-12-13):
#   HOST_ID   HG00318              host individual
#   HOST_ALN  1kGP LRSC PMDV BAM   host alignment (hs1 contigs, any @SQ order)
#   SM        pos_control_$HOST_ID SM of the whole spliced file
#   SEED      318                  seed for sampling and badread (per event: SEED*100+i)
#   WORK      ~/scratch/pc_hg00318 node-local work directory
#   OLD       /mnt/sargasso1/CxSV/datasets/pos_control   original build (read only)
#   OUT       /mnt/sargasso1/CxSV/datasets/pos_control_$HOST_ID
#   THREADS   16
# Env: conda activate cxsv-posctrl (badread 0.4.2, minimap2 2.24-r1122, samtools 1.21, pysam).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
HOST_ID=${HOST_ID:-HG00318}
HOST_ALN=${HOST_ALN:-/mnt/sargasso1/CxSV/datasets/1kGP_LRSC_ONT_CHM13/HG00318_PMDV_FINAL.haplotagged.bam}
SM=${SM:-pos_control_$HOST_ID}
SEED=${SEED:-318}
WORK=${WORK:-$HOME/scratch/pc_$(echo "$HOST_ID" | tr 'A-Z' 'a-z')}
OLD=${OLD:-/mnt/sargasso1/CxSV/datasets/pos_control}
OUT=${OUT:-/mnt/sargasso1/CxSV/datasets/pos_control_$HOST_ID}
THREADS=${THREADS:-16}
REF=${REF:-/mnt/sargasso1/CxSV/refs/hs1.fa}
INDEX=${INDEX:-/mnt/sargasso1/CxSV/refs/hs1.map-ont.k17.mmi}
export REF_PATH=/nonexistent     # never fetch CRAM references over the network
HB=$WORK/host/$(basename "$HOST_ALN")
STEM=$SM.hs1.minimap2
ADDONS="E13 L01 L02 L03 L04"
log() { echo "[$(date '+%F %T')] $*" >&2; }

stage_stage() {
    mkdir -p "$WORK/host"; cd "$WORK/host"
    ls -la --time-style=full-iso "$HOST_ALN" "$HOST_ALN.bai" > source_ls.txt
    cat "$HOST_ALN" | tee "$(basename "$HOST_ALN")" | md5sum | awk -v f="$(basename "$HOST_ALN")" '{print $1"  "f}' > source.md5
    md5sum "$(basename "$HOST_ALN")" > copy.md5
    cmp <(cut -d' ' -f1 source.md5) <(cut -d' ' -f1 copy.md5)
    samtools index -@ 8 "$HB"
    samtools view -H "$HB" > header.sam
    samtools idxstats "$HB" > idxstats.tsv
    samtools flagstat -@ 6 "$HB" > flagstat.txt
    samtools view -c -@ 4 -F 0x900 "$HB" > primary_count.txt
    samtools coverage "$HB" > coverage.tsv          # read by simulate_and_splice.py (host sex)
}

stage_verify() {
    mkdir -p "$WORK/verify_build"; cd "$WORK/verify_build"
    rm -rf rebuild
    python "$HERE/build_haplotypes.py" "$OLD/release/truth/events.yaml" "$REF" rebuild --check > rebuild.log 2>&1
    (cd rebuild && find . -type f | sort | xargs md5sum) > rebuild.md5
    (cd "$OLD/build" && find . -type f -not -path '*/__pycache__/*' | sort | xargs md5sum) > old_build.md5
    diff rebuild.md5 old_build.md5 > build_diff.txt && log "build/ identical to a fresh rebuild"
}

stage_model() {
    mkdir -p "$WORK/sim_model"
    python "$HERE/train_read_model.py" --host "$HB" --ref "$REF" --index "$INDEX" --out "$WORK/sim_model" \
        --primary-count "$(cat "$WORK/host/primary_count.txt")" --seed "$SEED" --threads "$THREADS" --check \
        2> "$WORK/sim_model/train.log"
}

stage_splice() {
    mkdir -p "$WORK/release"
    python "$HERE/simulate_and_splice.py" --events "$OLD/release/truth/events.yaml" --build "$OLD/build" \
        --host "$HB" --ref "$REF" --index "$INDEX" --model "$WORK/sim_model" --out "$WORK/release" \
        --threads "$THREADS" --seed "$SEED" --sm "$SM" --host-rg-id "$HOST_ID" \
        --host-primary "$(cat "$WORK/host/primary_count.txt")" > "$WORK/release/simulate_and_splice.log" 2>&1
}

stage_check() {
    cd "$WORK/release"
    python "$HERE/check_splice.py" replace_all.bed "$HB" "$STEM.cram" "$REF" splice_depth_bins.tsv > check_splice.txt
}

stage_addons() {
    local A=$WORK/addons; mkdir -p "$A"
    printf 'pos_control\t%s\tfemale\n' "$WORK/release/$STEM.cram" > "$A/hosts.control.tsv"
    for id in $ADDONS; do
        local src=$OLD/addons/$id dst=$A/$id build
        rm -rf "$dst"; mkdir -p "$dst"
        cp -a "$src/." "$dst/"            # build/, truth/, yaml, hosts.tsv and the background reads
        rm -f "$dst/MD5SUMS" "$dst"/reads/pos_control.* "$dst/reads/sim_read_origins.pos_control.tsv" \
              "$dst/reads/simulation_plan.tsv" "$dst"/reads/*.replace.bed
        if [ "$id" = E13 ]; then build=$dst/build/E13; else build=$dst/build; fi
        python "$HERE/make_spikein_reads.py" --build "$build" --event "$id" --hosts "$A/hosts.control.tsv" \
            --ref "$REF" --index "$INDEX" --model "$WORK/sim_model" --out "$dst/reads.new" \
            --threads "$THREADS" --seed "$SEED" > "$dst/make_spikein_reads.log" 2>&1
        rm -f "$dst/reads.new/MD5SUMS"; mv "$dst/reads.new/simulation_plan.tsv" "$dst/reads/simulation_plan.new.tsv"
        mv "$dst"/reads.new/* "$dst/reads/"; rmdir "$dst/reads.new"
        # hosts.tsv: the control now points at the new release; other hosts unchanged
        awk -F'\t' -v OFS='\t' -v p="$OUT/release/$STEM.cram" '$1=="pos_control"{$2=p}1' "$src/hosts.tsv" > "$dst/hosts.tsv"
        # simulation plan: new control row + unchanged rows of the background carriers
        awk -F'\t' -v OFS='\t' -v p="$OUT/release/$STEM.cram" 'NR==1{print $0,"reads_source"; next} {$2=p; print $0,"new: '"$HOST_ID"' read model"}' \
            "$dst/reads/simulation_plan.new.tsv" > "$dst/reads/simulation_plan.tmp"
        awk -F'\t' -v OFS='\t' 'NR>1 && $1!="pos_control"{print $0,"reused: pos_control (3559) build, copied unchanged"}' \
            "$src/reads/simulation_plan.tsv" >> "$dst/reads/simulation_plan.tmp"
        mv "$dst/reads/simulation_plan.tmp" "$dst/reads/simulation_plan.tsv"; rm "$dst/reads/simulation_plan.new.tsv"
        (cd "$dst" && find . -type f -not -name MD5SUMS | sort | xargs md5sum > MD5SUMS)
    done
    { printf 'addon\t'; head -1 "$A/E13/reads/simulation_plan.tsv"
      for id in $ADDONS; do tail -n +2 "$A/$id/reads/simulation_plan.tsv" | sed "s/^/$id\t/"; done; } > "$A/simulation_plan_addons.tsv"
}

stage_figures() {
    mkdir -p "$WORK/splice_qc"
    python "$HERE/plot_pc_host_build.py" --model "$WORK/sim_model" --bins "$WORK/release/splice_depth_bins.tsv" \
        --plan "$WORK/release/simulation_plan.tsv" --host "$HOST_ID" --out-prefix "$WORK/splice_qc/pos_control_$HOST_ID" \
        --old-model "$OLD/sim_model" --old-bins "$OLD/release/splice_depth_bins.tsv" --old-host 3559
}

stage_publish() {
    mkdir -p "$OUT"/{release/truth,host,sim_model,addons,splice_qc}
    (cd "$WORK/release" && md5sum "$STEM.cram" "$STEM.cram.crai" > cram.md5)
    for f in "$STEM.cram" "$STEM.cram.crai"; do cp "$WORK/release/$f" "$OUT/release/$f"; done
    (cd "$OUT/release" && md5sum -c "$WORK/release/cram.md5")          # the NAS copy is verified once
    gzip -c "$WORK/release/sim_reads.fq" > "$OUT/release/sim_reads.fq.gz"
    for f in replace_all.bed host_reads_dropped.txt sim_reads_kept.txt sim_read_origins.tsv simulation_plan.tsv \
             splice_counts.tsv primary_count.txt sim_minimap2.stderr simulate_and_splice.log \
             sim_reads.hs1.minimap2.bam sim_reads.hs1.minimap2.bam.bai sim_reads_kept.bam sim_reads_kept.bam.bai; do
        cp "$WORK/release/$f" "$OUT/release/$f"; done
    cp "$WORK/release/splice_depth_bins.tsv" "$WORK/release/check_splice.txt" "$WORK"/splice_qc/* "$OUT/splice_qc/"
    cp "$WORK/release/final_flagstat.txt" "$WORK/release/final_idxstats.tsv" "$OUT/splice_qc/"
    for f in events.yaml replace_all.bed truth.vcf truth_events.bed truth_junctions.tsv copy_number.tsv; do
        cp "$OLD/release/truth/$f" "$OUT/release/truth/$f"; done
    cp "$WORK/release/simulation_plan.tsv" "$OUT/release/truth/simulation_plan.tsv"
    for f in source_ls.txt source.md5 copy.md5 header.sam idxstats.tsv flagstat.txt primary_count.txt coverage.tsv; do
        cp "$WORK/host/$f" "$OUT/host/$f"; done
    for f in host_error_model host_qscore_model host_read_stats.tsv sampling.tsv host_lengths.tsv.gz \
             model_read_metrics.tsv.gz check_read_metrics.tsv.gz check_summary.tsv reads20k.paf check_reads.paf \
             mm.log em.log qm.log check_mm.log check_badread.log train.log; do
        cp "$WORK/sim_model/$f" "$OUT/sim_model/$f"; done
    gzip -c "$WORK/sim_model/reads20k.fq" > "$OUT/sim_model/reads20k.fq.gz"
    cp "$WORK/sim_model/check_reads.fq.gz" "$OUT/sim_model/"
    for id in $ADDONS; do mkdir -p "$OUT/addons/$id"; cp -a "$WORK/addons/$id/." "$OUT/addons/$id/"; done
    cp "$OLD/addons/events_E01-E13+L01-L04.yaml" "$WORK/addons/simulation_plan_addons.tsv" "$OUT/addons/"
    (cd "$OUT/addons" && for id in $ADDONS; do (cd "$id" && md5sum -c --quiet MD5SUMS); done)
    # release/MD5SUMS in the format of the original release (CRAM, index, truth/)
    (cd "$OUT/release" && { cat "$WORK/release/cram.md5"; md5sum truth/*; } > MD5SUMS)
    # MD5SUMS at the top: every file (the CRAM lines reuse the verified checksums)
    (cd "$OUT" && find . -type f -not -name MD5SUMS -not -path "./release/$STEM.cram*" -not -name README.md | sort \
        | xargs md5sum > MD5SUMS.tmp && sed 's#  #  ./release/#' "$WORK/release/cram.md5" >> MD5SUMS.tmp && mv MD5SUMS.tmp MD5SUMS)
}

[ $# -ge 1 ] || { sed -n '2,30p' "$0"; exit 1; }
for s in "$@"; do log "stage $s ($HOST_ID)"; "stage_$s"; log "stage $s done"; done
