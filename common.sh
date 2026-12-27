# shellcheck shell=bash
# Shared settings and helpers. Sourced by the other scripts; every value can be overridden
# from the environment, e.g.  REF_DIR=/data/ref ./dragen.sh 128

REF_DIR=${REF_DIR:-/media/hanjinu/PM883/db/refs/hg38_giab_noalt_masked_v2}
REF_NAME=${REF_NAME:-GCA_000001405.15_GRCh38_no_alt_analysis_set_maskedGRC_exclusions_v2.fasta}
REF=$REF_DIR/$REF_NAME
STR_TABLE=$REF_DIR/str_table.zip
SHARD_DIR=$REF_DIR/shards

# Lowest allele fraction kept in the mitochondrial calls.
MT_MIN_AF=${MT_MIN_AF:-0.03}

# The tools live in this conda environment. It is activated here if it is not active already;
# set CONDA_ENV= (empty) to use whatever is on PATH.
CONDA_ENV=${CONDA_ENV-dragmap}

log() { echo "[$(date '+%F %T')] $*" >&2; }
die() { log "ERROR: $*"; exit 1; }

need_cmd() { local c; for c in "$@"; do command -v "$c" >/dev/null || die "$c is not on PATH (conda environment: ${CONDA_DEFAULT_ENV:-none})"; done; }
need_file() { local f; for f in "$@"; do [[ -s $f ]] || die "$f is missing (run setup_reference.sh first?)"; done; }

activate_env() {
    [[ -z $CONDA_ENV || ${CONDA_DEFAULT_ENV:-} == "$CONDA_ENV" ]] && return 0
    local exe=${CONDA_EXE:-$(type -P conda || true)} base
    for base in "${exe:+$(dirname "$(dirname "$exe")")}" ~/miniconda3 ~/anaconda3 ~/miniforge3 ~/mambaforge /opt/conda; do
        [[ -n $base && -f $base/etc/profile.d/conda.sh ]] || continue
        # conda's own scripts do not run under set -u
        set +u
        # shellcheck disable=SC1091
        source "$base/etc/profile.d/conda.sh"
        conda activate "$CONDA_ENV" || die "cannot activate conda environment $CONDA_ENV"
        set -u
        return 0
    done
    die "conda not found: run 'conda activate $CONDA_ENV' first"
}
activate_env

mem_gb() { awk '/^MemTotal/{print int($2/1048576)}' /proc/meminfo; }
# Smallest argument, but at least 1
min() {
    local m=$1 x
    for x in "$@"; do if ((x < m)); then m=$x; fi; done
    echo $((m < 1 ? 1 : m))
}

# Sample names in the current directory, from <sample>_R1.fastq.gz
list_samples() {
    local f
    for f in *_R1.fastq.gz; do
        [[ -e $f ]] || die "no *_R1.fastq.gz in $PWD"
        [[ -e ${f%_R1.fastq.gz}_R2.fastq.gz ]] || die "no R2 file for $f"
        echo "${f%_R1.fastq.gz}"
    done
}

# Run process_sample for every sample. A failed sample keeps its intermediate files and
# does not stop the others; a finished sample (.done) is skipped on the next run.
run_all() {
    local out=$1 s rc samples failed=()
    samples=$(list_samples)
    while read -r s; do
        if [[ -e $out/$s/.done ]]; then log "$s: already finished, skipping"; continue; fi
        mkdir -p "$out/$s/tmp"
        log "$s: start"
        set +e
        (set -euo pipefail; process_sample "$s" "$out/$s" </dev/null)
        rc=$?
        set -e
        if ((rc == 0)); then
            # Parabricks runs as root in its container and can leave files we may not delete
            rm -rf "${out:?}/${s:?}/tmp" || log "$s: could not remove $out/$s/tmp"
            touch "$out/$s/.done"
            log "$s: finished"
        else
            failed+=("$s"); log "$s: FAILED, files kept in $out/$s"
        fi
    done <<<"$samples"
    ((${#failed[@]} == 0)) || die "failed samples: ${failed[*]}"
}

# call_mito <bam> <output prefix> <tmp dir>
# HaplotypeCaller assumes a diploid genotype and misses low heteroplasmy, so chrM is
# also called with Mutect2 in mitochondria mode.
# Part of chrM is nearly identical to nuclear copies (NUMTs), which lowers MAPQ there and made
# the default median MAPQ filter (30) remove a homoplasmic variant (8860 A>G). Mutect2 already
# ignores reads below MAPQ 20, so 20 turns that filter off.
call_mito() {
    gatk --java-options "-Xmx8g" Mutect2 -R "$REF" -L chrM --mitochondria-mode \
        --max-reads-per-alignment-start 75 --max-mnp-distance 0 \
        -I "$1" -O "$3/chrM.unfiltered.vcf.gz" --tmp-dir "$3"
    gatk --java-options "-Xmx8g" FilterMutectCalls -R "$REF" --mitochondria-mode \
        --min-allele-fraction "$MT_MIN_AF" --min-median-mapping-quality 20 \
        -V "$3/chrM.unfiltered.vcf.gz" -O "$2.chrM.vcf.gz" --tmp-dir "$3"
}
