#!/bin/bash
# GPU pipeline: Parabricks fq2bam (BWA-MEM) -> DeepVariant (gVCF), plus Mutect2 calls for chrM.
# Run in the directory that holds <sample>_R1.fastq.gz and <sample>_R2.fastq.gz:
#   <path>/parabricks.sh
# Results go to gpu/<sample>/ (change with OUT_DIR).
# This is a different aligner and caller from dragen.sh: do not joint-call the two outputs together.
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

OUT_DIR=${OUT_DIR:-$PWD/gpu}
PB_IMAGE=${PB_IMAGE:-nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1}
NUM_GPUS=${NUM_GPUS:-1}

# Input, reference and output are mounted at their own paths, so paths are the same inside.
pb() {
    docker run --rm --gpus all -v "$FQ_DIR:$FQ_DIR:ro" -v "$REF_DIR:$REF_DIR:ro" -v "$OUT_DIR:$OUT_DIR" \
        --workdir "$OUT_DIR" "$PB_IMAGE" pbrun "$@" --num-gpus "$NUM_GPUS"
}

process_sample() {
    local n=$1 d=$2 p=$2/$1 r1 r2 FQ_DIR
    # FASTQ files may be links; the container needs the directory they really are in
    r1=$(readlink -f "${n}_R1.fastq.gz")
    r2=$(readlink -f "${n}_R2.fastq.gz")
    FQ_DIR=$(dirname "$r1")
    [[ $(dirname "$r2") == "$FQ_DIR" ]] || die "$n: R1 and R2 are in different directories"
    log "$n: fq2bam"
    pb fq2bam --ref "$REF" \
        --in-fq "$r1" "$r2" "@RG\tID:$n\tLB:$n\tPL:ILLUMINA\tSM:$n\tPU:$n" \
        --bwa-options="-K 10000000" --gpusort --gpuwrite \
        --out-duplicate-metrics "$p.mark_dup_metrics.txt" --optical-duplicate-pixel-distance 2500 \
        --out-bam "$p.dedup.bam" --tmp-dir "$d/tmp"

    log "$n: DeepVariant"
    pb deepvariant --ref "$REF" --in-bam "$p.dedup.bam" --gvcf \
        --out-variants "$p.g.vcf.gz" --tmp-dir "$d/tmp"

    log "$n: chrM"
    call_mito "$p.dedup.bam" "$p" "$d/tmp"
}

need_cmd docker gatk
REF_DIR=$(readlink -f "$REF_DIR")
REF=$REF_DIR/$REF_NAME
need_file "$REF" "$REF.fai" "$REF.bwt" "$REF.sa"
mkdir -p "$OUT_DIR"
OUT_DIR=$(readlink -f "$OUT_DIR")
run_all "$OUT_DIR"
