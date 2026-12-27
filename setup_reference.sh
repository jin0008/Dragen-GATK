#!/bin/bash
# Download the reference and build every index the pipelines need. Run once.
#   ./setup_reference.sh [threads]
# Reference: GIAB GRCh38 no-alt analysis set (chr1-22, X, Y, M, unplaced, EBV) with the
# falsely duplicated regions masked. Coordinates are the same as hg38.
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

THREADS=${1:-$(nproc)}
# Number of HaplotypeCaller intervals. On a 1x sample 96 took 5:53 and 288 took 7:41, because
# every interval starts a new Java process. Not yet measured at full depth.
SHARDS=${SHARDS:-96}
URL=https://giab.s3.amazonaws.com/release/references/GRCh38/$REF_NAME.gz
MD5=${REF_MD5:-7ceedaf03eaefd7d63a68c452dd8b1a7}

need_cmd curl gzip samtools gatk dragen-os bwa
mkdir -p "$REF_DIR"

if [[ ! -s $REF ]]; then
    md5_ok() { echo "$MD5  $REF.gz" | md5sum -c --status -; }
    if [[ ! -s $REF.gz ]] || ! md5_ok; then
        log "downloading reference"
        curl -fL --retry 4 -C - -o "$REF.gz" "$URL"
        md5_ok || die "checksum mismatch: delete $REF.gz and retry"
    fi
    log "unpacking reference"
    gzip -dc "$REF.gz" >"$REF.part"
    mv "$REF.part" "$REF"
fi

[[ -s $REF.fai ]] || samtools faidx "$REF"
grep -q $'^chrM\t16569\t' "$REF.fai" || die "chrM (16,569 bp) is not in $REF"
if grep -q '_alt' "$REF.fai"; then die "$REF contains ALT contigs"; fi

[[ -s ${REF%.*}.dict ]] || gatk CreateSequenceDictionary -R "$REF"

if [[ ! -e $REF_DIR/.hash_done ]]; then
    log "building DRAGMAP hash table"
    dragen-os --build-hash-table true --ht-reference "$REF" \
        --output-directory "$REF_DIR" --ht-num-threads "$(min "$THREADS" 32)"
    touch "$REF_DIR/.hash_done"
fi

if [[ ! -s $STR_TABLE ]]; then
    log "building STR table"
    gatk ComposeSTRTableFile -R "$REF" -O "$REF_DIR/tmp.str_table.zip"
    mv "$REF_DIR/tmp.str_table.zip" "$STR_TABLE"
fi

if [[ ! -e $REF_DIR/.bwa_done ]]; then
    log "building BWA index (for Parabricks)"
    bwa index "$REF"
    touch "$REF_DIR/.bwa_done"
fi

if [[ $(cat "$SHARD_DIR/.done" 2>/dev/null) != "$SHARDS" ]]; then
    log "splitting chr1-22, X, Y, M into $SHARDS intervals"
    awk '$1 ~ /^chr([0-9]+|X|Y|M)$/ {print $1 "\t0\t" $2}' "$REF.fai" >"$REF_DIR/primary.bed"
    rm -f "${SHARD_DIR:?}/.done" "${SHARD_DIR:?}"/*-scattered.interval_list
    gatk SplitIntervals -R "$REF" -L "$REF_DIR/primary.bed" \
        --scatter-count "$SHARDS" -O "$SHARD_DIR"
    echo "$SHARDS" >"$SHARD_DIR/.done"
fi
log "reference ready: $REF"
