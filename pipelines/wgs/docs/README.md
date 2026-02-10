# Whole Genome Sequencing (WGS) Pipeline

## Overview

This pipeline performs end-to-end whole genome sequencing analysis, from raw FASTQ files through variant calling and annotation. It supports both germline and somatic variant calling with multiple callers, structural variant detection, and comprehensive variant annotation.

### Pipeline Steps

| Step | Script | Description |
|------|--------|-------------|
| 1 | `01_fastqc.sh` | Quality control on raw FASTQ files |
| 2 | `02_trim.sh` | Adapter and quality trimming with Trimmomatic |
| 3 | `03_align_bwa.sh` | Alignment to reference genome with BWA-MEM |
| 4 | `04_dedup_picard.sh` | PCR duplicate marking with Picard MarkDuplicates |
| 5 | `05_bqsr.sh` | Base quality score recalibration with GATK |
| 6 | `06_haplotypecaller.sh` | Germline variant calling with GATK HaplotypeCaller (GVCF mode + joint genotyping) |
| 7 | `07_deepvariant.sh` | Germline variant calling with DeepVariant |
| 8 | `08_mutect2.sh` | Somatic variant calling with GATK Mutect2 |
| 9 | `09_strelka2.sh` | Somatic/germline variant calling with Strelka2 |
| 10 | `10_sv_manta.sh` | Structural variant calling with Manta |
| 11 | `11_sv_delly.sh` | Structural variant calling with DELLY (DEL, DUP, INV, TRA, INS) |
| 12 | `12_annotate_vep.sh` | Variant annotation with Ensembl VEP |
| 13 | `13_annotate_annovar.sh` | Variant annotation with ANNOVAR |
| 14 | `14_multiqc.sh` | Aggregate QC reports with MultiQC |

### Execution Order

```
FastQC -> Trim -> BWA -> Dedup -> BQSR -+-> HaplotypeCaller (per-sample -> joint) --+
                                        +-> DeepVariant                              |
                                        +-> Mutect2                                  +--> VEP    --+
                                        +-> Strelka2                                 |    ANNOVAR --+--> MultiQC
                                        +-> Manta                                    |
                                        +-> DELLY -----------------------------------+
```

Steps 6-11 (variant callers) run in parallel after BQSR completes. Annotation steps (12-13) begin after all callers finish. MultiQC runs last.

## Prerequisites

### Software Modules

The following modules must be available on your HPC system:

| Module | Version | Purpose |
|--------|---------|---------|
| FastQC | 0.12.1 | Read quality assessment |
| Trimmomatic | 0.39 | Adapter/quality trimming |
| BWA | 0.7.18 | Read alignment |
| SAMtools | 1.19 | BAM manipulation and statistics |
| Picard | 3.1.1 | Duplicate marking |
| GATK | 4.5.0.0 | BQSR, HaplotypeCaller, Mutect2, variant filtering |
| DeepVariant | 1.6.0 | Deep learning variant caller |
| Strelka2 | 2.9.10 | Somatic/germline variant caller |
| Manta | 1.6.0 | Structural variant caller |
| DELLY | 1.2.6 | Structural variant caller |
| Ensembl VEP | 111 | Variant effect prediction |
| ANNOVAR | 2024Apr03 | Variant annotation |
| BCFtools | 1.19 | VCF/BCF manipulation |
| MultiQC | 1.14 | Report aggregation |

### Reference Files

Reference files are configured via `lib/genome_refs.sh`. Required resources:

- **Genome FASTA** with `.fai` index and `.dict` dictionary
- **BWA index** (`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`)
- **dbSNP VCF** (indexed with `.tbi`)
- **Known indels VCF** (Mills and 1000G gold standard, indexed)
- **Blacklist BED** (ENCODE blacklist regions)
- **VEP cache** (offline cache for the target species/assembly)
- **ANNOVAR databases** (refGene, cytoBand, ExAC, avSNP, dbNSFP, ClinVar, gnomAD)

For VQSR mode (optional, for large cohorts):
- HapMap VCF
- OMNI VCF
- 1000G Phase 1 SNPs VCF

## Input Format

### FASTQ Directory Structure

Organize input FASTQ files in per-sample directories:

```
fastq/
  WGS_sample1/
    WGS_sample1_R1.fastq.gz
    WGS_sample1_R2.fastq.gz
  WGS_sample2/
    WGS_sample2_R1.fastq.gz
    WGS_sample2_R2.fastq.gz
```

Both paired-end (PE) and single-end (SE) modes are supported. Set `SEQ_MODE` in `config.sh` accordingly.

### Sample Sheet

The sample sheet (`sample_sheet.tsv`) is a tab-delimited file with read group information:

| Column | Description |
|--------|-------------|
| `sample_id` | Unique sample identifier (must match FASTQ directory name) |
| `group` | Sample group: `tumor` or `normal` (used by somatic callers) |
| `RGID` | Read group ID (e.g., `sample1.L001`) |
| `RGSM` | Read group sample name |
| `RGPL` | Platform (typically `ILLUMINA`) |
| `RGLB` | Library identifier |
| `RGPU` | Platform unit (e.g., flowcell barcode + lane) |

Example:

```
sample_id	group	RGID	RGSM	RGPL	RGLB	RGPU
WGS_sample1	tumor	sample1.L001	WGS_sample1	ILLUMINA	lib1	HXXXXXX.1
WGS_sample2	normal	sample2.L001	WGS_sample2	ILLUMINA	lib1	HXXXXXX.2
```

Read group fields are used by `03_align_bwa.sh` to construct the `@RG` header line. Proper read groups are critical for downstream tools (BQSR, variant callers).

## Configuration

### config.sh Parameter Reference

#### Project Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `PROJECT_NAME` | `wgs` | Project identifier |
| `PROJECT_DIR` | `/path/to/project` | Root project directory (edit this) |
| `GENOME` | `human` | Genome identifier: `human` or `mouse` |
| `FASTQ_DIR` | `${PROJECT_DIR}/fastq` | Directory containing per-sample FASTQ subdirectories |
| `SAMPLE_SHEET` | `${PIPELINE_DIR}/sample_sheet.tsv` | Sample sheet with read group info |
| `SEQ_MODE` | `PE` | Sequencing mode: `PE` (paired-end) or `SE` (single-end) |

#### SLURM Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `SLURM_PARTITION` | `compute` | SLURM partition name |
| `SLURM_ACCOUNT` | `default` | SLURM account name |
| `SLURM_MAIL_USER` | (empty) | Email for job failure notifications |

#### Resource Allocation

Each pipeline step has three resource parameters (`*_CPUS`, `*_MEM`, `*_TIME`):

| Step | CPUs | Memory | Wall Time |
|------|------|--------|-----------|
| FastQC | 4 | 8G | 2h |
| Trimmomatic | 8 | 16G | 4h |
| BWA-MEM | 16 | 48G | 12h |
| Dedup | 4 | 32G | 6h |
| BQSR | 4 | 32G | 8h |
| HaplotypeCaller | 4 | 32G | 24h |
| DeepVariant | 16 | 64G | 24h |
| Mutect2 | 4 | 32G | 24h |
| Strelka2 | 8 | 32G | 12h |
| Manta | 8 | 32G | 12h |
| DELLY | 4 | 32G | 12h |
| VEP | 4 | 16G | 4h |
| ANNOVAR | 4 | 16G | 4h |
| MultiQC | 2 | 8G | 1h |

Adjust these based on your genome size, read depth, and cluster capacity.

#### Trimmomatic Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `TRIM_ADAPTERS` | `TruSeq3-PE-2.fa` | Adapter file for ILLUMINACLIP |
| `TRIM_LEADING` | `3` | Remove leading bases below this quality |
| `TRIM_TRAILING` | `3` | Remove trailing bases below this quality |
| `TRIM_SLIDINGWINDOW` | `4:20` | Window size:quality threshold |
| `TRIM_MINLEN` | `36` | Minimum read length after trimming |

#### BWA Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `BWA_SORT_MEM` | `4G` | Memory per thread for samtools sort |

#### Variant Calling Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `HAPLOTYPECALLER_ERC` | `GVCF` | HaplotypeCaller emit-ref-confidence mode |
| `VQSR_OR_HARD_FILTER` | `hard` | Filtering strategy: `hard` or `vqsr` |
| `HARD_FILTER_SNP` | See config.sh | JEXL expression for SNP hard filtering |
| `HARD_FILTER_INDEL` | See config.sh | JEXL expression for INDEL hard filtering |
| `DEEPVARIANT_MODE` | `cpu` | DeepVariant execution mode: `cpu` or `gpu` |
| `DEEPVARIANT_MODEL_TYPE` | `WGS` | DeepVariant model type |
| `MUTECT2_PON` | (empty) | Panel of normals VCF (optional) |
| `MUTECT2_GNOMAD` | (empty) | gnomAD allele frequencies VCF (optional) |
| `STRELKA2_CALL_REGIONS` | (empty) | BED file to restrict calling regions (optional) |

#### Annotation Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `VEP_SPECIES` | (auto) | Species name, auto-set by `resolve_genome` |
| `VEP_ASSEMBLY` | `GRCh38` | Genome assembly for VEP |
| `VEP_EXTRA_FLAGS` | `--everything --vcf --offline --cache` | Additional VEP flags |
| `ANNOVAR_PROTOCOL` | See config.sh | ANNOVAR annotation databases |
| `ANNOVAR_OPERATION` | `g,r,f,f,f,f,f` | ANNOVAR operation types per protocol |
| `ANNOVAR_BUILDVER` | (auto) | Build version, auto-set by `resolve_genome` |

## Usage

### 1. Configure the Pipeline

Edit `config.sh` to set:

```bash
PROJECT_DIR="/path/to/your/project"
GENOME="human"       # or "mouse"
SEQ_MODE="PE"        # or "SE"
SLURM_PARTITION="your_partition"
SLURM_ACCOUNT="your_account"
```

### 2. Prepare the Sample Sheet

Edit `sample_sheet.tsv` with your sample information and read group details. Ensure `sample_id` values match the subdirectory names under `FASTQ_DIR`.

### 3. Run the Full Pipeline

```bash
bash pipelines/wgs/scripts/run_all.sh
```

This submits all jobs with SLURM dependencies, ensuring correct execution order.

### 4. Run Individual Steps

Each script can be submitted independently:

```bash
# Submit a single step (example: alignment)
sbatch --array=1-4 --cpus-per-task=16 --mem=48G --time=12:00:00 \
    pipelines/wgs/scripts/03_align_bwa.sh output/sample_list.txt

# Joint genotyping (single job, not array)
sbatch --cpus-per-task=4 --mem=32G --time=24:00:00 \
    pipelines/wgs/scripts/06_haplotypecaller.sh output/sample_list.txt joint
```

### 5. Monitor Jobs

```bash
squeue -u $USER
sacct -j <job_id> --format=JobID,State,Elapsed,MaxRSS
```

## Output Directory Structure

```
output/
  sample_list.txt
  logs/
    wgs_fastqc_*.out / .err
    wgs_trim_*.out / .err
    wgs_bwa_*.out / .err
    ...
  01_fastqc/
    <sample_id>/
      *_fastqc.html
      *_fastqc.zip
  02_trimmed/
    <sample_id>/
      *_R1_trimmed.fastq.gz
      *_R2_trimmed.fastq.gz
      *_trimmomatic.log
  03_aligned/
    <sample_id>/
      *_sorted.bam
      *_sorted.bam.bai
      *_flagstat.txt
      *_idxstats.txt
  04_dedup/
    <sample_id>/
      *_dedup.bam
      *_dedup.bam.bai
      *_dedup_metrics.txt
      *_dedup_flagstat.txt
  05_bqsr/
    <sample_id>/
      *_recal_data.table
      *_recal.bam
      *_recal.bam.bai
  06_haplotypecaller/
    gvcfs/
      <sample_id>.g.vcf.gz
    joint/
      cohort.g.vcf.gz
      cohort_genotyped.vcf.gz
    filtered/
      cohort_snps_filtered.vcf.gz
      cohort_indels_filtered.vcf.gz
      cohort_filtered.vcf.gz
      cohort_pass.vcf.gz           # Final PASS variants
  07_deepvariant/
    <sample_id>/
      *_deepvariant.vcf.gz
      *_deepvariant.g.vcf.gz
      *_deepvariant_stats.txt
  08_mutect2/
    <sample_id>/
      *_mutect2_unfiltered.vcf.gz
      *_mutect2_filtered.vcf.gz
      *_mutect2_pass.vcf.gz        # Final PASS variants
      *_contamination.table
      *_mutect2_stats.txt
  09_strelka2/
    <sample_id>/
      somatic.snvs.vcf.gz          # Somatic mode
      somatic.indels.vcf.gz        # Somatic mode
      variants.vcf.gz              # Germline mode
  10_manta/
    <sample_id>/
      somaticSV.vcf.gz             # Somatic mode
      diploidSV.vcf.gz             # Germline mode
      candidateSV.vcf.gz
      candidateSmallIndels.vcf.gz
  11_delly/
    <sample_id>/
      *_DEL_*.vcf.gz
      *_DUP_*.vcf.gz
      *_INV_*.vcf.gz
      *_TRA_*.vcf.gz
      *_INS_*.vcf.gz
      *_delly_*_all.vcf.gz         # Merged all SV types
  12_vep/
    haplotypecaller/
      *_vep.vcf.gz
    deepvariant/
      *_deepvariant_vep.vcf.gz
    mutect2/
      *_mutect2_vep.vcf.gz
    strelka2/
      *_vep.vcf.gz
  13_annovar/
    haplotypecaller/
      *_multianno.vcf
      *_multianno.txt
    deepvariant/
      *_multianno.vcf
      *_multianno.txt
    mutect2/
      *_multianno.vcf
      *_multianno.txt
    strelka2/
      *_multianno.vcf
      *_multianno.txt
  14_multiqc/
    multiqc_report.html
```

## Interpreting Results

### VCF Files

Variant Call Format (VCF) files contain variant calls with quality metrics:

- **PASS variants** (`*_pass.vcf.gz`, `*_filtered.vcf.gz` with FILTER=PASS): High-confidence calls that passed all filters.
- **FILTER column**: Indicates which filters a variant failed. PASS means all filters were satisfied.
- **QUAL column**: Phred-scaled quality score. Higher values indicate higher confidence.

### Key VCF INFO Fields

| Field | Description |
|-------|-------------|
| `QD` | Quality by Depth: variant quality normalized by depth |
| `FS` | Fisher Strand: strand bias (lower is better, >60 for SNPs is suspect) |
| `MQ` | Mapping Quality: RMS mapping quality |
| `MQRankSum` | Mapping Quality Rank Sum Test |
| `ReadPosRankSum` | Read Position Rank Sum Test |
| `SOR` | Strand Odds Ratio (alternative to FS) |
| `DP` | Total depth at the site |
| `AF` | Allele frequency |

### Hard Filtering vs VQSR

- **Hard filtering** (default): Applies fixed threshold cutoffs to variant quality metrics. Suitable for small cohorts (<30 samples) or when VQSR training data is insufficient.
- **VQSR** (Variant Quality Score Recalibration): Uses machine learning with known variant sites as training data. Recommended for large cohorts (>30 whole genomes).

Set `VQSR_OR_HARD_FILTER` in `config.sh` to choose.

### Variant Annotation

#### VEP Output

VEP annotates variants with:
- Gene and transcript consequences (missense, synonymous, frameshift, etc.)
- Impact severity (HIGH, MODERATE, LOW, MODIFIER)
- Population allele frequencies (gnomAD, 1000 Genomes)
- Protein domains and motifs
- Pathogenicity predictions (SIFT, PolyPhen)
- Regulatory features
- Clinical significance

#### ANNOVAR Output

ANNOVAR produces tab-delimited annotation tables (`*_multianno.txt`) with:
- `refGene`: Gene-based annotation (exonic, intronic, intergenic, etc.)
- `cytoBand`: Cytogenetic band location
- `exac03`: ExAC allele frequencies
- `avsnp150`: dbSNP identifiers
- `dbnsfp42a`: Functional predictions (SIFT, PolyPhen, CADD, etc.)
- `clinvar_20221231`: ClinVar clinical significance
- `gnomad30_genome`: gnomAD v3.0 genome frequencies

### Somatic Variant Calling

For tumor-normal analysis:
1. Label samples as `tumor` or `normal` in the `group` column of `sample_sheet.tsv`.
2. Mutect2, Strelka2, and Manta will automatically detect tumor-normal pairs.
3. DELLY performs somatic SV filtering when a matched normal is available.
4. Provide `MUTECT2_PON` (panel of normals) and `MUTECT2_GNOMAD` for improved Mutect2 filtering.

### Structural Variant Interpretation

- **Manta**: Detects large insertions, deletions, inversions, tandem duplications, and translocations. Particularly strong for large SVs.
- **DELLY**: Calls deletions (DEL), duplications (DUP), inversions (INV), translocations (TRA), and insertions (INS). Results are merged into a single VCF per sample.

SV calls should be validated by examining:
- Number of supporting read pairs
- Split-read evidence
- Overlap between callers (consensus calls have higher confidence)

### MultiQC Report

The final MultiQC report (`14_multiqc/multiqc_report.html`) aggregates metrics from:
- FastQC (read quality, adapter content, GC distribution)
- Trimmomatic (trimming statistics)
- SAMtools flagstat/idxstats (alignment rates, mapped reads)
- Picard MarkDuplicates (duplication rates)
- BCFtools stats (variant counts per caller)
- GATK BQSR (base quality recalibration plots)

## Troubleshooting

### Common Issues

1. **Job fails with "module not found"**: Verify module names match your HPC system. Run `module avail <tool>` to list available versions.

2. **BWA index not found**: Ensure the BWA index exists at the path specified in `lib/genome_refs.sh`. Build with `bwa index <genome.fa>`.

3. **BQSR fails on known sites**: Confirm that dbSNP and known indels VCFs are indexed (`.tbi` files present). Index with `gatk IndexFeatureFile -I <vcf>`.

4. **HaplotypeCaller joint genotyping fails**: Verify all per-sample GVCF files exist in `06_haplotypecaller/gvcfs/` before running joint mode.

5. **DeepVariant out of memory**: Increase `DV_MEM` in config or reduce `DV_CPUS` (each shard uses memory).

6. **Strelka2/Manta workflow errors**: These tools create run directories. If re-running, the scripts automatically clean up previous run directories.

### Checking Logs

```bash
# View SLURM job output
cat output/logs/wgs_bwa_<jobid>_<arrayid>.out

# Check for errors
grep -l "ERROR" output/logs/*.err
```
