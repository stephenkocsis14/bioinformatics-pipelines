# Whole Exome Sequencing (WES) Pipeline

## Overview

This pipeline processes whole exome sequencing (WES) data from raw FASTQ files through variant calling, structural variant detection, annotation, and exome-specific quality control. It is architecturally identical to the WGS pipeline with the following key differences:

- **Exome interval restriction**: All GATK commands receive `-L ${INTERVALS_BED}` to restrict analysis to targeted exome regions, dramatically reducing compute time and improving specificity.
- **WES-specific model**: DeepVariant uses `--model_type=WES` and `--regions` for exome-optimized variant calling.
- **Exome QC**: An additional step (14\_exome\_qc.sh) runs Picard CollectHsMetrics to assess on-target rate, coverage uniformity, and per-base depth across exome targets.
- **Lower resource allocations**: Since exome data covers only ~1-2% of the genome, CPU, memory, and wall-time allocations are significantly reduced compared to WGS.
- **Strelka2/Manta exome mode**: Both callers use `--exome` flag and `--callRegions` for proper exome analysis.

## Pipeline Steps

| Step | Script | Description |
|------|--------|-------------|
| 01 | `01_fastqc.sh` | Raw read quality assessment with FastQC |
| 02 | `02_trim.sh` | Adapter and quality trimming with Trimmomatic |
| 03 | `03_align_bwa.sh` | Alignment to reference genome with BWA-MEM |
| 04 | `04_dedup_picard.sh` | Duplicate marking with Picard MarkDuplicates |
| 05 | `05_bqsr.sh` | Base quality score recalibration (GATK BQSR) with exome intervals |
| 06 | `06_haplotypecaller.sh` | Germline SNV/indel calling (GATK HaplotypeCaller) with exome intervals |
| 07 | `07_deepvariant.sh` | Deep learning variant calling (DeepVariant WES mode) |
| 08 | `08_mutect2.sh` | Somatic SNV/indel calling (GATK Mutect2) with exome intervals |
| 09 | `09_strelka2.sh` | Somatic/germline SNV/indel calling (Strelka2 exome mode) |
| 10 | `10_sv_manta.sh` | Structural variant calling (Manta exome mode) |
| 11 | `11_sv_delly.sh` | Structural variant calling (DELLY, post-hoc exome filtering) |
| 12 | `12_annotate_vep.sh` | Variant annotation with Ensembl VEP |
| 13 | `13_annotate_annovar.sh` | Variant annotation with ANNOVAR |
| 14 | `14_exome_qc.sh` | Exome-specific QC (Picard CollectHsMetrics) |
| 15 | `15_multiqc.sh` | Aggregate QC report with MultiQC |

## Prerequisites

### Software Modules

The following software must be available via `module load`:

- FastQC 0.12.1
- Trimmomatic 0.39
- BWA 0.7.18
- SAMtools 1.19
- Picard 3.1.1
- GATK 4.5.0.0
- DeepVariant 1.6.0
- Strelka2 2.9.10
- Manta 1.6.0
- DELLY 1.2.6
- Ensembl VEP 111
- ANNOVAR 2024Apr03
- bcftools 1.19
- MultiQC 1.14

### Reference Data

- Reference genome FASTA (indexed with BWA, samtools faidx, and Picard CreateSequenceDictionary)
- Known variant sites (dbSNP, Mills and 1000G indels) for BQSR
- VEP cache directory
- ANNOVAR database directory
- Exome target BED file (see below)

### Exome Interval Files

You must provide exome capture kit interval files:

| File | Description |
|------|-------------|
| `INTERVALS_BED` | Target regions BED file from your capture kit vendor (Agilent SureSelect, IDT xGen, Twist, Roche NimbleGen, etc.) |
| `INTERVALS_PADDED_BED` | Same targets with padding added (typically 100-150 bp flanks) |
| `EXOME_BAIT_INTERVALS` | Bait/probe regions BED for CollectHsMetrics (often same as targets) |
| `EXOME_TARGET_INTERVALS` | Target regions BED for CollectHsMetrics |

These files are typically provided by the exome capture kit manufacturer. Ensure the BED coordinates match your reference genome build (e.g., GRCh38/hg38).

## Input Format

### FASTQ Directory Structure

```
fastq/
  WES_sample1/
    WES_sample1_R1.fastq.gz
    WES_sample1_R2.fastq.gz
  WES_sample2/
    WES_sample2_R1.fastq.gz
    WES_sample2_R2.fastq.gz
```

### Sample Sheet

Tab-separated file (`sample_sheet.tsv`) with read group information:

```
sample_id    group    RGID             RGSM          RGPL      RGLB    RGPU
WES_sample1  tumor    sample1.L001     WES_sample1   ILLUMINA  lib1    HXXXXXX.1
WES_sample2  normal   sample2.L001     WES_sample2   ILLUMINA  lib1    HXXXXXX.2
```

| Column | Description |
|--------|-------------|
| `sample_id` | Unique sample identifier (must match FASTQ directory name) |
| `group` | Sample group: "tumor" or "normal" (used for somatic calling pairing) |
| `RGID` | Read group ID |
| `RGSM` | Read group sample name |
| `RGPL` | Platform (typically ILLUMINA) |
| `RGLB` | Library identifier |
| `RGPU` | Platform unit (flowcell.lane) |

## Configuration Reference

### General Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `PROJECT_NAME` | `wes` | Project identifier used in output filenames |
| `PROJECT_DIR` | `/path/to/project` | Root project directory |
| `GENOME` | `human` | Genome build (`human` for GRCh38, `mouse` for GRCm39) |
| `SEQ_MODE` | `PE` | Sequencing mode (`PE` for paired-end, `SE` for single-end) |

### WES-Specific Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `INTERVALS_BED` | (required) | Exome target regions BED file |
| `INTERVALS_PADDED_BED` | (required) | Padded exome target regions BED file |
| `INTERVAL_PADDING` | `100` | Base pairs of padding around intervals for GATK commands |
| `EXOME_BAIT_INTERVALS` | `${INTERVALS_BED}` | Bait intervals for CollectHsMetrics |
| `EXOME_TARGET_INTERVALS` | `${INTERVALS_BED}` | Target intervals for CollectHsMetrics |
| `EXOME_COVERAGE_CAP` | `500` | Maximum coverage value for HsMetrics histogram |
| `DEEPVARIANT_MODEL_TYPE` | `WES` | DeepVariant model type (must be `WES` for exome data) |

### Variant Calling Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `HAPLOTYPECALLER_ERC` | `GVCF` | HaplotypeCaller emit mode |
| `VQSR_OR_HARD_FILTER` | `hard` | Filtering strategy (`hard` recommended for WES) |
| `HARD_FILTER_SNP` | `QD < 2.0 \|\| FS > 60.0 \|\| ...` | Hard filter expression for SNPs |
| `HARD_FILTER_INDEL` | `QD < 2.0 \|\| FS > 200.0 \|\| ...` | Hard filter expression for indels |
| `MUTECT2_PON` | (empty) | Panel of normals VCF for Mutect2 |
| `MUTECT2_GNOMAD` | (empty) | gnomAD allele frequencies for contamination estimation |

### Resource Allocations

Resources are lower than WGS defaults since exome data is ~1-2% of the genome:

| Step | CPUs | Memory | Wall Time |
|------|------|--------|-----------|
| FastQC | 4 | 8G | 2h |
| Trimmomatic | 8 | 16G | 4h |
| BWA-MEM | 12 | 32G | 6h |
| MarkDuplicates | 4 | 16G | 3h |
| BQSR | 4 | 16G | 4h |
| HaplotypeCaller | 4 | 16G | 6h |
| DeepVariant | 8 | 32G | 6h |
| Mutect2 | 4 | 16G | 6h |
| Strelka2 | 8 | 16G | 4h |
| Manta | 8 | 16G | 4h |
| DELLY | 4 | 16G | 4h |
| VEP | 4 | 16G | 2h |
| ANNOVAR | 4 | 16G | 2h |
| Exome QC | 4 | 16G | 2h |
| MultiQC | 2 | 8G | 1h |

## Usage

### 1. Configure the Pipeline

Edit `config.sh` to set:
- `PROJECT_DIR` to your project root
- `INTERVALS_BED` to your exome capture kit BED file
- `INTERVALS_PADDED_BED` to your padded intervals file
- `GENOME` to match your reference (`human` or `mouse`)
- SLURM partition and account settings

### 2. Prepare Input Files

- Place FASTQ files in the expected directory structure under `${FASTQ_DIR}`
- Edit `sample_sheet.tsv` with your sample metadata and read group information

### 3. Run the Full Pipeline

```bash
bash scripts/run_all.sh
```

### 4. Resume from a Specific Step

```bash
bash scripts/run_all.sh --from 05   # Resume from BQSR
```

### 5. Dry Run (Preview Jobs)

```bash
bash scripts/run_all.sh --dry-run
```

### 6. Monitor Jobs

```bash
squeue -u $USER
```

## Output Directory Structure

```
output/
  sample_list.txt
  logs/
    wes_fastqc_12345_1.out
    wes_fastqc_12345_1.err
    ...
  01_fastqc/
    <sample_id>/
      <sample_id>_R1_fastqc.html
      <sample_id>_R2_fastqc.html
  02_trimmed/
    <sample_id>/
      <sample_id>_R1_trimmed.fastq.gz
      <sample_id>_R2_trimmed.fastq.gz
      <sample_id>_trimmomatic.log
  03_aligned/
    <sample_id>/
      <sample_id>_sorted.bam
      <sample_id>_sorted.bam.bai
      <sample_id>_flagstat.txt
  04_dedup/
    <sample_id>/
      <sample_id>_dedup.bam
      <sample_id>_dedup_metrics.txt
  05_bqsr/
    <sample_id>/
      <sample_id>_recal.bam
      <sample_id>_recal_data.table
      <sample_id>_recalibration_plots.pdf
  06_haplotypecaller/
    <sample_id>/
      <sample_id>.g.vcf.gz
      <sample_id>_genotyped.vcf.gz
      <sample_id>_filtered.vcf.gz
  07_deepvariant/
    <sample_id>/
      <sample_id>_deepvariant.vcf.gz
      <sample_id>_deepvariant.g.vcf.gz
  08_mutect2/
    <sample_id>/
      <sample_id>_mutect2_filtered.vcf.gz
      <sample_id>_mutect2_pass.vcf.gz
  09_strelka2/
    <sample_id>/
      <sample_id>_strelka2_snvs.vcf.gz
      <sample_id>_strelka2_indels.vcf.gz
  10_manta/
    <sample_id>/
      manta_run/results/variants/
  11_delly/
    <sample_id>/
      <sample_id>_delly_all_svs.vcf.gz
      <sample_id>_delly_exome_svs.vcf.gz
  12_vep/
    <sample_id>/
      <sample_id>_<caller>_vep.vcf.gz
      <sample_id>_<caller>_vep_stats.html
  13_annovar/
    <sample_id>/
      <sample_id>_<caller>.hg38_multianno.csv
  14_exome_qc/
    <sample_id>/
      <sample_id>_hs_metrics.txt
      <sample_id>_per_target_coverage.txt
      <sample_id>_per_base_coverage.txt
      <sample_id>_depth_summary.txt
      <sample_id>_coverage_thresholds.txt
      <sample_id>_insert_size_metrics.txt
      <sample_id>_alignment_summary_metrics.txt
  15_multiqc/
    wes_multiqc_report.html
```

## Interpreting Exome QC Results

### CollectHsMetrics Key Metrics

The `14_exome_qc` step generates Picard HsMetrics, which are critical for assessing exome capture performance.

| Metric | Good Value | Description |
|--------|------------|-------------|
| `PCT_SELECTED_BASES` | > 60% | Percentage of bases mapping to target or near-target regions |
| `ON_BAIT_VS_SELECTED` | > 0.9 | Ratio of on-bait to selected bases (capture specificity) |
| `MEAN_TARGET_COVERAGE` | > 50x | Mean depth across target regions |
| `FOLD_ENRICHMENT` | > 50 | Enrichment of target vs. genome-wide coverage |
| `PCT_TARGET_BASES_20X` | > 90% | Percentage of target bases at 20x or greater coverage |
| `PCT_TARGET_BASES_30X` | > 80% | Percentage of target bases at 30x or greater coverage |
| `ZERO_CVG_TARGETS_PCT` | < 5% | Percentage of targets with zero coverage |
| `FOLD_80_BASE_PENALTY` | < 2.5 | Coverage uniformity measure (lower is more uniform) |

### Common Issues

- **Low on-target rate (< 40%)**: May indicate incorrect interval file, wrong capture kit, or sample swap. Verify the BED file matches your capture kit and reference genome build.
- **Low mean target coverage**: Insufficient sequencing depth. Consider resequencing or adjusting library preparation.
- **High FOLD\_80\_BASE\_PENALTY (> 3.0)**: Poor coverage uniformity. May indicate GC bias, capture inefficiency, or library complexity issues.
- **High ZERO\_CVG\_TARGETS\_PCT**: Some exome regions have no coverage. May indicate capture dropout or regions difficult to enrich.

### Coverage Thresholds

The `_coverage_thresholds.txt` file reports the fraction of target bases at key depth cutoffs:

- **1x**: Any coverage at all
- **10x**: Minimum for reliable heterozygous SNV detection
- **20x**: Recommended minimum for clinical exome analysis
- **30x**: Standard target for research exome sequencing
- **50x**: High-confidence variant calling
- **100x**: Useful for somatic variant detection at low allele fractions

## WES vs WGS: Key Differences

| Aspect | WES | WGS |
|--------|-----|-----|
| Genome coverage | ~1-2% (exome targets) | ~100% (whole genome) |
| Interval restriction | `-L ${INTERVALS_BED}` on all GATK commands | None |
| DeepVariant model | `--model_type=WES` | `--model_type=WGS` |
| Strelka2/Manta | `--exome` flag + `--callRegions` | No exome flag |
| Exome QC | CollectHsMetrics (on-target rate, fold enrichment) | Not applicable |
| Variant filtering | Hard filtering recommended (small target space) | VQSR possible with large cohorts |
| SV detection | Limited (mostly indels, some CNVs near targets) | Comprehensive (all SV types) |
| Typical depth | 50-200x on target | 30-60x genome-wide |
| Compute resources | Lower (reduced data volume) | Higher |
| Cost per sample | Lower | Higher |
