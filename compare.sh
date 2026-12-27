#!/bin/bash
# Compare the CPU and GPU calls of one sample on chr1-22, X, Y.
#   <path>/compare.sh <sample>        (run where cpu/ and gpu/ are)
# Shows how far the two agree, not which one is right: for accuracy, run a GIAB sample
# such as HG002 through both and score each against the GIAB truth set with hap.py.
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/common.sh"

n=${1:?usage: compare.sh <sample>}
CPU=${CPU_GVCF:-cpu/$n/$n.g.vcf.gz}
GPU=${GPU_GVCF:-gpu/$n/$n.g.vcf.gz}
OUT=compare/$n
need_cmd gatk bcftools
need_file "$CPU" "$GPU" "$REF"
mkdir -p "$OUT"

gatk GenotypeGVCFs -R "$REF" -V "$CPU" -O "$OUT/cpu.raw.vcf.gz"
# 10.4139 is the hard filter used with DRAGEN-GATK
gatk VariantFiltration -V "$OUT/cpu.raw.vcf.gz" --filter-expression "QUAL < 10.4139" \
    --filter-name DRAGENHardQual -O "$OUT/cpu.vcf.gz"

# Called, passing, normalised, ALT-carrying records on the nuclear chromosomes
clean() {
    bcftools view -f PASS,. "$1" |
        bcftools norm -f "$REF" -m -any |
        bcftools view -i 'GT="alt" && ALT!="<NON_REF>" && ALT!="<*>" && ALT!="*"' |
        awk '/^#/ || $1 ~ /^chr([0-9]+|X|Y)$/' |
        bcftools sort -Oz -o "$2"
    bcftools index -tf "$2"
}
clean "$OUT/cpu.vcf.gz" "$OUT/cpu.clean.vcf.gz"
clean "$GPU" "$OUT/gpu.clean.vcf.gz"

bcftools isec -p "$OUT/isec" "$OUT/cpu.clean.vcf.gz" "$OUT/gpu.clean.vcf.gz"
{
    printf 'type\tcpu_only\tgpu_only\tshared\n'
    for t in snps indels; do
        printf '%s' "$t"
        for i in 0000 0001 0002; do printf '\t%s' "$(bcftools view -H -v "$t" "$OUT/isec/$i.vcf" | wc -l)"; done
        echo
    done
} | tee "$OUT/summary.tsv"
