# Dragen-GATK

FASTQ to gVCF on hg38, with one CPU and one GPU pipeline. File names must be
`<sample>_R1.fastq.gz` and `<sample>_R2.fastq.gz`.

| Script | What it does |
|---|---|
| `setup_reference.sh [threads]` | Downloads the reference and builds all indexes. Run once. |
| `dragen.sh [threads]` | CPU: DRAGMAP, MarkDuplicatesSpark, DRAGEN-mode HaplotypeCaller. Output in `cpu/<sample>/`. |
| `parabricks.sh` | GPU: Parabricks `fq2bam` and DeepVariant. Output in `gpu/<sample>/`. |
| `compare.sh <sample>` | Counts shared and pipeline-specific variants of one sample. |

Both pipelines also write `<sample>.chrM.vcf.gz`, called with Mutect2 in mitochondria mode.

## Requirements

- `dragen-os` ([DRAGMAP](https://github.com/Illumina/DRAGMAP)), `gatk` 4, `samtools`, `bwa`; `igvtools` is optional; `bcftools` for `compare.sh`
- These are expected in a conda environment named `dragmap`, which the scripts activate
  themselves. Use `CONDA_ENV=name` for another environment, or `CONDA_ENV=` for none.
- GPU pipeline: Docker with the NVIDIA container toolkit, and a driver that meets the
  [Parabricks requirements](https://docs.nvidia.com/clara/parabricks/get-started/installation-requirements)

## Reference

GIAB `GCA_000001405.15_GRCh38_no_alt_analysis_set_maskedGRC_exclusions_v2`: no ALT, HLA or decoy
contigs, chrM included, falsely duplicated regions masked. It is installed in `REF_DIR`
(default `/media/hanjinu/PM883/db/refs/hg38_giab_noalt_masked_v2`).

## Usage

```bash
export REF_DIR=/path/to/reference     # only if the default does not fit
./setup_reference.sh 64

cd /path/to/fastq                     # preferably on NVMe
/path/to/dragen.sh 128
/path/to/parabricks.sh
/path/to/compare.sh SAMPLE
```

To try everything quickly first, make a small input of 10 million read pairs from one sample
(enough to check that every step runs, too little to judge the variant calls):

```bash
mkdir -p test
for r in 1 2; do zcat SAMPLE_R$r.fastq.gz | head -n 40000000 | gzip -1 >test/SAMPLE_R$r.fastq.gz; done
cd test
```

`setup_reference.sh` can be run again at any time: it does only what is missing and ends with
`reference ready`.

A finished sample is skipped when a script is run again. A failed sample keeps its files, is
listed at the end, and starts over on the next run.

| Variable | Default | Meaning |
|---|---|---|
| `HC_JOBS`, `HC_MEM_GB` | from the machine, 6 | Parallel HaplotypeCaller jobs and memory for each |
| `SORT_THREADS`, `SORT_MEM_GB` | up to 32, up to 4 | `samtools sort` |
| `BAMOUT_REGIONS` | none | BED file of regions to write to `<sample>.bamout.bam` |
| `IGVTOOLS` | `~/src/IGV_2.19.4/igvtools`, else the one on `PATH` | `igvtools` for the TDF file; if it fails the sample still finishes |
| `MT_MIN_AF` | 0.03 | Lowest allele fraction kept on chrM |

## Notes

- Do not joint-call samples made with different references, or CPU with GPU output.
- Output of the earlier `dragen.sh` has the sample name `none` in every BAM and gVCF. Combining
  such files merges the samples silently.
- chrM is aligned as a linear sequence, so coverage drops at its two ends (around position 1 and 16,569).
