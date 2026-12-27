#!/bin/bash
# CPU pipeline: DRAGMAP -> MarkDuplicatesSpark -> DRAGEN-mode HaplotypeCaller (gVCF),
# plus Mutect2 calls for chrM.
# Run in the directory that holds <sample>_R1.fastq.gz and <sample>_R2.fastq.gz:
#   <path>/dragen.sh [threads]        e.g.  ./dragen.sh 128
# Results go to cpu/<sample>/ (change with OUT_DIR).
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

THREADS=${1:-$(nproc)}
OUT_DIR=${OUT_DIR:-$PWD/cpu}
MEM=$(mem_gb)

# Sized from the machine. With 128 threads and 512 GB: 32 sort threads x up to 4 GB,
# 128 GB for MarkDuplicatesSpark, up to 60 HaplotypeCaller jobs x 6 GB.
SORT_THREADS=${SORT_THREADS:-$(min "$THREADS" 32)}
SORT_MEM_GB=${SORT_MEM_GB:-$(min 4 $((MEM / 4 / SORT_THREADS)))}
SPARK_MEM_GB=${SPARK_MEM_GB:-$(min 128 $((MEM / 2)))}
HC_MEM_GB=${HC_MEM_GB:-6}
HC_JOBS=${HC_JOBS:-$(min 60 $((THREADS / 2)) $((MEM * 4 / 5 / (HC_MEM_GB + 1))))}

# Optional: BED/interval file of regions for which a -bamout BAM is wanted.
BAMOUT_REGIONS=${BAMOUT_REGIONS:-}

# igvtools 2.17.3 from conda crashes on hg38, so a separate IGV install is preferred.
IGVTOOLS=${IGVTOOLS:-~/src/IGV_2.19.4/igvtools}
[[ -x $IGVTOOLS ]] || IGVTOOLS=igvtools

# dragen-os can set only ID and SM and fills in LB0, PL0 and PU0. Replace its @RG line in the
# SAM header and pass everything after the header through unchanged.
fix_read_group() {
    local line
    while IFS= read -r line; do
        if [[ $line == @RG* ]]; then
            printf '@RG\tID:%s\tLB:%s\tPL:ILLUMINA\tSM:%s\tPU:%s\n' "$1" "$1" "$1" "$1"
        else
            printf '%s\n' "$line"
        fi
        [[ $line == @* ]] || break
    done
    cat
}

call_shard() {
    local shard=$1 id
    id=$(basename "$shard" -scattered.interval_list)
    gatk --java-options "-Xmx${HC_MEM_GB}g -XX:ParallelGCThreads=2" HaplotypeCaller \
        -R "$REF" -L "$shard" -I "$BAM" -O "$SHARD_OUT/$id.g.vcf.gz" \
        --dragen-mode true --dragstr-params-path "$DRAGSTR" -ERC GVCF \
        --native-pair-hmm-threads 2 --tmp-dir "$TMP" >"$SHARD_OUT/$id.log" 2>&1 ||
        { echo "HaplotypeCaller failed on $shard, see $SHARD_OUT/$id.log" >&2; return 1; }
}

process_sample() {
    local n=$1 d=$2 p=$2/$1 f gather=()
    export REF HC_MEM_GB TMP=$d/tmp BAM=$p.dedup.bam DRAGSTR=$p.dragstr_model.txt SHARD_OUT=$d/tmp/shards
    mkdir -p "$SHARD_OUT"

    log "$n: mapping"
    dragen-os -r "$REF_DIR" --num-threads "$THREADS" --RGID "$n" --RGSM "$n" \
        -1 "${n}_R1.fastq.gz" -2 "${n}_R2.fastq.gz" 2>"$p.dragmap.log" |
        fix_read_group "$n" |
        samtools sort -n -l 1 -@ "$SORT_THREADS" -m "${SORT_MEM_GB}G" -T "$TMP/sort" -o "$TMP/mapped.bam" -

    log "$n: marking duplicates"
    # 2500 is the optical duplicate distance for patterned flow cells
    gatk --java-options "-Xmx${SPARK_MEM_GB}g" MarkDuplicatesSpark \
        -I "$TMP/mapped.bam" -O "$BAM" -M "$p.mark_dup_metrics.txt" \
        --spark-master "local[$THREADS]" --optical-duplicate-pixel-distance 2500 \
        --tmp-dir "$TMP" --verbosity ERROR
    samtools quickcheck "$BAM"
    rm "${TMP:?}/mapped.bam"

    log "$n: DRAGstr model"
    gatk --java-options "-Xmx${SPARK_MEM_GB}g" CalibrateDragstrModel \
        -I "$BAM" -O "$DRAGSTR" -R "$REF" -str "$STR_TABLE" --threads "$THREADS" --tmp-dir "$TMP"

    log "$n: HaplotypeCaller, $HC_JOBS jobs"
    export -f call_shard
    printf '%s\0' "$SHARD_DIR"/*-scattered.interval_list |
        xargs -0 -n 1 -P "$HC_JOBS" bash -c 'call_shard "$1"' _
    for f in "$SHARD_DIR"/*-scattered.interval_list; do
        gather+=(-I "$SHARD_OUT/$(basename "$f" -scattered.interval_list).g.vcf.gz")
    done
    gatk GatherVcfs "${gather[@]}" -O "$p.g.vcf.gz"
    gatk IndexFeatureFile -I "$p.g.vcf.gz" --tmp-dir "$TMP"

    log "$n: chrM"
    call_mito "$BAM" "$p" "$TMP"

    if [[ -n $BAMOUT_REGIONS ]]; then
        log "$n: bamout"
        gatk --java-options "-Xmx16g" HaplotypeCaller -R "$REF" -L "$BAMOUT_REGIONS" -I "$BAM" \
            -O "$TMP/bamout.g.vcf.gz" -bamout "$p.bamout.bam" -ERC GVCF \
            --dragen-mode true --dragstr-params-path "$DRAGSTR" --tmp-dir "$TMP"
    fi

    # Only for viewing in IGV, so a failure here does not fail the sample
    log "$n: TDF"
    # IGV 2.19 needs Java 21; the conda environment has 17 for GATK, so look in /usr/bin first
    PATH="/usr/bin:$PATH" "$IGVTOOLS" count "$BAM" "$BAM.tdf" hg38 >"$p.tdf.log" 2>&1 && [[ -s $BAM.tdf ]] ||
        log "$n: WARNING: no TDF file, see $p.tdf.log"
}

need_cmd dragen-os samtools gatk
need_file "$REF" "$REF.fai" "$REF_DIR/hash_table.cmp" "$REF_DIR/reference.bin" "$STR_TABLE"
[[ -e $SHARD_DIR/.done ]] || die "$SHARD_DIR is incomplete, run setup_reference.sh"
run_all "$OUT_DIR"
