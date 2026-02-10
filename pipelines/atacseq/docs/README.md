# ATAC-seq Analysis Pipeline

## Overview

This pipeline performs end-to-end analysis of Assay for Transposase-Accessible Chromatin using sequencing (ATAC-seq) data. ATAC-seq uses the Tn5 transposase to probe open chromatin regions, providing a genome-wide map of chromatin accessibility. The pipeline processes raw FASTQ files through quality control, alignment, peak calling, nucleosome positioning, transcription factor footprinting, and differential accessibility analysis.

### Pipeline Steps

| Step | Script | Job Type | Description |
|------|--------|----------|-------------|
| 01 | `01_fastqc.sh` | Array | Raw read quality assessment |
| 02 | `02_trim.sh` | Array | Nextera adapter trimming (Trimmomatic) |
| 03 | `03_align_bowtie2.sh` | Array | Bowtie2 alignment with ATAC-seq parameters |
| 04 | `04_dedup_picard.sh` | Array | PCR duplicate removal (Picard) |
| 05 | `05_peaks_macs2.sh` | Array | ATAC-seq peak calling (MACS2) |
| 06 | `06_nucleosome_positioning.sh` | Array | Fragment size-based nucleosome classification |
| 07 | `07_tss_enrichment.sh` | Array | TSS enrichment scoring |
| 08 | `08_fragment_size.sh` | Array | Insert size distribution (Picard) |
| 09 | `09_footprinting_hint.sh` | Single | TF footprinting (HINT-ATAC) |
| 10 | `10_deeptools.sh` | Single | Signal visualization (deepTools) |
| 11 | `11_diffbind.R` | Single | Differential accessibility (DiffBind) |
| 12 | `12_homer_annotation.sh` | Single | Genomic feature annotation (HOMER) |
| 13 | `13_multiqc.sh` | Single | Aggregated QC report |

### Dependency Chain

```
FastQC -> Trim -> Bowtie2 -> Dedup -> MACS2 -+-> Nucleosome Positioning --+
                                    |         +-> TSS Enrichment ----------+-> deepTools -> DiffBind -> HOMER -> MultiQC
                                    |         +-> Fragment Size -----------+
                                    +-------> Footprinting (HINT-ATAC) -+----->---->---->---->---->---->--------^
```

Steps 06, 07, and 08 run in parallel after deduplication. All remaining downstream steps run sequentially.

---

## Prerequisites

### HPC Modules

The following environment modules must be available on your HPC system:

| Module | Version | Purpose |
|--------|---------|---------|
| `fastqc` | 0.12.1 | Read quality control |
| `trimmomatic` | 0.39 | Adapter and quality trimming |
| `bowtie2` | 2.5.3 | Short read alignment |
| `samtools` | 1.19 | BAM manipulation and statistics |
| `picard` | 3.1.1 | Duplicate marking, insert size metrics |
| `macs2` | 2.2.9.1 | Peak calling |
| `deeptools` | 3.5.4 | Signal normalization, visualization |
| `bedtools` | 2.31.0 | Genomic interval operations |
| `homer` | 4.11 | Peak annotation, motif analysis |
| `multiqc` | 1.14 | QC report aggregation |
| `R` | 4.3.2 | DiffBind differential analysis |
| `rgt` | 0.13.2 | HINT-ATAC footprinting |

### R Packages (for DiffBind step)

```r
install.packages("ggrepel")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DiffBind"))
```

### Python Packages (for HINT-ATAC)

The `rgt` module should provide the Regulatory Genomics Toolbox. If installing manually:

```bash
pip install rgt
```

### Reference Data

Reference genomes, indexes, and annotation files are configured via `lib/genome_refs.sh`. Required files:

- Bowtie2 genome index
- Genome FASTA file
- GTF gene annotation
- Blacklist BED file (ENCODE)
- Chromosome sizes file

---

## Input Format

### FASTQ Directory Structure

FASTQ files must be organized in per-sample subdirectories under `FASTQ_DIR`:

```
fastq/
  ATAC_ctrl_rep1/
    ATAC_ctrl_rep1_R1.fastq.gz
    ATAC_ctrl_rep1_R2.fastq.gz
  ATAC_ctrl_rep2/
    ATAC_ctrl_rep2_R1.fastq.gz
    ATAC_ctrl_rep2_R2.fastq.gz
  ...
```

Supported naming patterns: `*_R1*.fastq.gz` / `*_R2*.fastq.gz` or `*_1.fastq.gz` / `*_2.fastq.gz`.

### Sample Sheet

A tab-separated file (`sample_sheet.tsv`) with at minimum three columns:

| Column | Type | Description |
|--------|------|-------------|
| `sample_id` | string | Must match FASTQ subdirectory name |
| `group` | string | Experimental condition (e.g., "control", "treatment") |
| `replicate` | integer | Biological replicate number |

Example:

```
sample_id	group	replicate
ATAC_ctrl_rep1	control	1
ATAC_ctrl_rep2	control	2
ATAC_ctrl_rep3	control	3
ATAC_treat_rep1	treatment	1
ATAC_treat_rep2	treatment	2
ATAC_treat_rep3	treatment	3
```

---

## Configuration Reference

All parameters are set in `config.sh`. The table below documents every configurable parameter.

### Project Settings

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `PROJECT_NAME` | string | `"atacseq"` | Project identifier used in output naming |
| `PROJECT_DIR` | path | `/path/to/project` | Root directory of the project |
| `PIPELINE_DIR` | path | `${PROJECT_DIR}/pipelines/atacseq` | Pipeline installation directory |
| `LIB_DIR` | path | `${PROJECT_DIR}/lib` | Shared library directory |
| `GENOME` | string | `"human"` | Genome build: `human` (hg38) or `mouse` (mm39) |

### Input/Output

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `FASTQ_DIR` | path | `${PROJECT_DIR}/fastq` | Directory containing per-sample FASTQ subdirectories |
| `SAMPLE_SHEET` | path | `${PIPELINE_DIR}/sample_sheet.tsv` | Tab-separated sample metadata file |
| `SEQ_MODE` | string | `"PE"` | Sequencing mode: `PE` (paired-end) or `SE` (single-end) |
| `OUTPUT_DIR` | path | `${PIPELINE_DIR}/output` | Root output directory for all pipeline steps |
| `LOG_DIR` | path | `${OUTPUT_DIR}/logs` | SLURM job log files |

### SLURM Settings

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `SLURM_PARTITION` | string | `"compute"` | SLURM partition for job submission |
| `SLURM_ACCOUNT` | string | `"default"` | SLURM billing account |
| `SLURM_MAIL_USER` | string | `""` | Email for SLURM failure notifications (empty = disabled) |

### Resource Allocation (per step)

| Step | CPUs | Memory | Wall Time |
|------|------|--------|-----------|
| FastQC | `FASTQC_CPUS=4` | `FASTQC_MEM="8G"` | `FASTQC_TIME="02:00:00"` |
| Trim | `TRIM_CPUS=8` | `TRIM_MEM="16G"` | `TRIM_TIME="04:00:00"` |
| Align | `ALIGN_CPUS=12` | `ALIGN_MEM="32G"` | `ALIGN_TIME="08:00:00"` |
| Dedup | `DEDUP_CPUS=4` | `DEDUP_MEM="32G"` | `DEDUP_TIME="04:00:00"` |
| Peaks | `PEAKS_CPUS=4` | `PEAKS_MEM="16G"` | `PEAKS_TIME="04:00:00"` |
| Nucleosome | `NUC_CPUS=4` | `NUC_MEM="16G"` | `NUC_TIME="02:00:00"` |
| TSS | `TSS_CPUS=4` | `TSS_MEM="16G"` | `TSS_TIME="02:00:00"` |
| Fragment Size | `FRAG_CPUS=4` | `FRAG_MEM="16G"` | `FRAG_TIME="02:00:00"` |
| Footprinting | `FOOTPRINT_CPUS=8` | `FOOTPRINT_MEM="32G"` | `FOOTPRINT_TIME="12:00:00"` |
| deepTools | `DEEPTOOLS_CPUS=8` | `DEEPTOOLS_MEM="32G"` | `DEEPTOOLS_TIME="06:00:00"` |
| DiffBind | `DIFFBIND_CPUS=8` | `DIFFBIND_MEM="32G"` | `DIFFBIND_TIME="04:00:00"` |
| Annotation | `ANNOTATION_CPUS=4` | `ANNOTATION_MEM="16G"` | `ANNOTATION_TIME="02:00:00"` |
| MultiQC | `MULTIQC_CPUS=2` | `MULTIQC_MEM="8G"` | `MULTIQC_TIME="01:00:00"` |

### Trimmomatic Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `TRIM_ADAPTERS` | string | `"NexteraPE-PE.fa"` | Adapter file; Nextera adapters are standard for ATAC-seq |
| `TRIM_LEADING` | int | `3` | Remove leading bases below this quality |
| `TRIM_TRAILING` | int | `3` | Remove trailing bases below this quality |
| `TRIM_SLIDINGWINDOW` | string | `"4:20"` | Window size:quality threshold for sliding window trim |
| `TRIM_MINLEN` | int | `36` | Minimum read length after trimming |

### Bowtie2 Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `BOWTIE2_MAPQ_FILTER` | int | `30` | Minimum mapping quality to retain alignments |
| `BOWTIE2_MAX_INSERT` | int | `2000` | Maximum insert size for PE alignment (`-X` flag) |
| `REMOVE_MITO` | string | `"TRUE"` | Remove mitochondrial reads (chrM/MT) after alignment |

### MACS2 Peak Calling

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `MACS2_GENOME_SIZE` | string | `"hs"` | Effective genome size: `hs` (human) or `mm` (mouse) |
| `MACS2_QVALUE` | float | `0.05` | Q-value threshold for peak significance |
| `MACS2_SHIFT` | int | `-100` | Read shift for Tn5 transposase correction |
| `MACS2_EXTSIZE` | int | `200` | Extension size for shifted reads |

### Nucleosome Positioning

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `NFR_MAX_SIZE` | int | `150` | Maximum fragment size for nucleosome-free regions |
| `MONO_NUC_MIN` | int | `150` | Minimum fragment size for mono-nucleosomes |
| `MONO_NUC_MAX` | int | `300` | Maximum fragment size for mono-nucleosomes |
| `DI_NUC_MIN` | int | `300` | Minimum fragment size for di-nucleosomes |
| `DI_NUC_MAX` | int | `500` | Maximum fragment size for di-nucleosomes |
| `TRI_NUC_MIN` | int | `500` | Minimum fragment size for tri-nucleosomes |
| `TRI_NUC_MAX` | int | `700` | Maximum fragment size for tri-nucleosomes |

### TSS Enrichment

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `TSS_FLANK` | int | `2000` | Flanking distance (bp) around TSS for enrichment calculation |

### Footprinting (HINT-ATAC)

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `HINT_MOTIF_DB` | path | `""` | Path to motif database for motif matching (empty = skip) |
| `HINT_ORGANISM` | string | `"hg38"` | Organism identifier for HINT-ATAC |

### deepTools

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `DEEPTOOLS_BIN_SIZE` | int | `10` | Bin size (bp) for bigWig generation |
| `DEEPTOOLS_NORMALIZE` | string | `"RPKM"` | Normalization method: RPKM, CPM, BPM, RPGC, None |
| `DEEPTOOLS_REGION_SIZE` | int | `3000` | Region body length for scale-regions mode |
| `DEEPTOOLS_BEFORE_START` | int | `3000` | Upstream distance from reference point |
| `DEEPTOOLS_AFTER_END` | int | `3000` | Downstream distance from reference point |

### DiffBind

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `DIFFBIND_MINOVERLAP` | int | `2` | Minimum samples a peak must appear in to be included |
| `DIFFBIND_ANALYSIS_METHOD` | string | `"DBA_DESEQ2"` | Statistical method: `DBA_DESEQ2` or `DBA_EDGER` |

---

## Usage

### Run the Full Pipeline

```bash
cd pipelines/atacseq/scripts
bash run_all.sh
```

### Dry Run (Preview Jobs)

```bash
bash run_all.sh --dry-run
```

This prints the planned jobs, sample count, and resource allocation without submitting anything.

### Run Individual Steps

Each script can be submitted independently. Array jobs require a sample list file:

```bash
# Generate sample list first
source ../config.sh
source "${LIB_DIR}/utils.sh"
generate_sample_list "${FASTQ_DIR}" "${OUTPUT_DIR}/sample_list.txt"

# Submit a single step
sbatch --array=1-6 --cpus-per-task=4 --mem=8G --time=02:00:00 01_fastqc.sh "${OUTPUT_DIR}/sample_list.txt"

# Single jobs
sbatch --cpus-per-task=8 --mem=32G --time=06:00:00 10_deeptools.sh "${OUTPUT_DIR}/sample_list.txt"
```

### Debug Mode

To test a single sample interactively:

```bash
source ../config.sh
export SLURM_ARRAY_TASK_ID=1
bash 01_fastqc.sh "${OUTPUT_DIR}/sample_list.txt"
```

---

## Output Directory Structure

```
output/
  sample_list.txt                          # Auto-generated sample IDs
  logs/                                    # SLURM job stdout/stderr
    atac_fastqc_12345_1.out
    atac_fastqc_12345_1.err
    ...
  01_fastqc/
    {sample_id}/
      {sample_id}_R1_fastqc.html           # FastQC HTML report
      {sample_id}_R1_fastqc.zip            # FastQC data archive
      {sample_id}_R2_fastqc.html
      {sample_id}_R2_fastqc.zip
  02_trimmed/
    {sample_id}/
      {sample_id}_R1_trimmed.fastq.gz      # Trimmed paired reads
      {sample_id}_R2_trimmed.fastq.gz
      {sample_id}_R1_unpaired.fastq.gz     # Unpaired reads after trimming
      {sample_id}_R2_unpaired.fastq.gz
      {sample_id}_trimmomatic.log           # Trimmomatic statistics
  03_aligned/
    {sample_id}/
      {sample_id}_sorted.bam               # Filtered, sorted BAM
      {sample_id}_sorted.bam.bai           # BAM index
      {sample_id}_bowtie2.log              # Alignment rate statistics
      {sample_id}_flagstat.txt             # samtools flagstat output
      {sample_id}_idxstats.txt             # Per-chromosome read counts
  04_dedup/
    {sample_id}/
      {sample_id}_dedup.bam                # Deduplicated BAM
      {sample_id}_dedup.bam.bai            # BAM index
      {sample_id}_dup_metrics.txt          # Picard duplication metrics
      {sample_id}_dedup_flagstat.txt       # Post-dedup flagstat
      {sample_id}_dedup_idxstats.txt       # Post-dedup idxstats
  05_peaks_macs2/
    {sample_id}/
      {sample_id}_peaks.narrowPeak         # Called peaks in narrowPeak format
      {sample_id}_peaks.xls                # Peak statistics spreadsheet
      {sample_id}_summits.bed              # Peak summit positions
      {sample_id}_treat_pileup.bdg         # Signal track (treatment)
      {sample_id}_control_lambda.bdg       # Local lambda background
  06_nucleosome/
    {sample_id}/
      {sample_id}_nfr.bam                  # Nucleosome-free fragments (< 150 bp)
      {sample_id}_mono_nuc.bam             # Mono-nucleosomal (150-300 bp)
      {sample_id}_di_nuc.bam               # Di-nucleosomal (300-500 bp)
      {sample_id}_tri_nuc.bam              # Tri-nucleosomal (500-700 bp)
      {sample_id}_nucleosome_stats.tsv     # Fragment count per class
  07_tss_enrichment/
    {sample_id}/
      {sample_id}_tss.bed                  # TSS positions from GTF
      {sample_id}_tss.bw                   # Normalized signal bigWig
      {sample_id}_tss_matrix.gz            # deepTools computeMatrix output
      {sample_id}_tss_profile.pdf          # TSS enrichment profile plot
      {sample_id}_tss_heatmap.pdf          # TSS heatmap
      {sample_id}_tss_score.tsv            # TSS enrichment score
  08_fragment_size/
    {sample_id}/
      {sample_id}_insert_size_metrics.txt  # Picard insert size metrics
      {sample_id}_insert_size_histogram.pdf # Insert size histogram
      {sample_id}_fragment_summary.tsv     # Summary statistics
      {sample_id}_insert_size_histogram_data.tsv # Raw histogram data
  09_footprinting/
    {sample_id}/
      {sample_id}.bed                      # Predicted footprint locations
      {sample_id}_tracks.*                 # Footprint depth tracks
      motif_matching/                      # Motif matching results (if configured)
    footprint_summary.tsv                  # Cross-sample footprint counts
  10_deeptools/
    bigwig/
      {sample_id}.bw                       # Normalized bigWig signal tracks
    heatmaps/
      peaks_matrix.gz                      # Signal matrix at peaks
      peaks_heatmap.pdf                    # Signal heatmap at peak centers
      peaks_profile.pdf                    # Average signal profile at peaks
    fingerprint/
      fingerprint.pdf                      # Library complexity plot
      fingerprint_metrics.tab              # Fingerprint quality metrics
    correlation/
      spearman_heatmap.pdf                 # Sample correlation heatmap
      spearman_matrix.tab                  # Correlation matrix values
      pca_plot.pdf                         # PCA of samples
    merged_peaks_union.bed                 # Union peak set across all samples
  11_diffbind/
    diffbind_sample_sheet.csv              # Auto-generated DiffBind sample sheet
    dba_count_object.rds                   # DBA object with read counts
    dba_analyzed_object.rds                # DBA object after analysis
    diffbind_results.tsv                   # All differential regions
    diffbind_results_significant.tsv       # FDR < 0.05 regions only
    ma_plot.pdf                            # MA plot
    pca_plot.pdf                           # PCA of samples by accessibility
    volcano_plot.pdf                       # Volcano plot of differential regions
    correlation_heatmap.pdf                # Sample correlation heatmap
    venn_overlap.pdf                       # Peak overlap Venn diagram
    heatmap_diff_regions.pdf               # Heatmap of differential regions
  12_homer_annotation/
    per_sample/
      {sample_id}_annotated.txt            # Full HOMER annotation output
      {sample_id}_ann_stats.txt            # Feature distribution statistics
    summary/
      merged_peaks_annotated.txt           # Annotation of union peak set
      diffbind_significant_annotated.txt   # Annotation of differential regions
      annotation_summary.tsv               # Cross-sample annotation table
  13_multiqc/
    multiqc_report.html                    # Aggregated QC report
```

---

## Interpreting Results

### TSS Enrichment (Step 07)

The TSS enrichment score measures the ratio of ATAC-seq signal at transcription start sites compared to flanking regions. This is a primary quality metric for ATAC-seq:

- **Score > 7**: High-quality library (ENCODE standard)
- **Score 5-7**: Acceptable quality
- **Score < 5**: Low signal-to-noise; consider repeating

The profile plot should show a clear peak centered at the TSS with low background signal in flanking regions.

### Nucleosome Positioning (Step 06)

Fragment size classification reveals chromatin structure:

- **NFR (< 150 bp)**: Nucleosome-free regions represent open, accessible chromatin where transcription factors bind. These are the primary signal in ATAC-seq.
- **Mono-nucleosomal (150-300 bp)**: Fragments spanning one nucleosome. The ~200 bp periodicity is characteristic of well-performed ATAC-seq.
- **Di-nucleosomal (300-500 bp)**: Two nucleosomes. Lower abundance expected.
- **Tri-nucleosomal (500-700 bp)**: Three nucleosomes. Should be rare.

A high-quality ATAC-seq library typically shows a dominant NFR peak with clear nucleosomal periodicity.

### Fragment Size Distribution (Step 08)

The insert size histogram should display:

1. A sub-nucleosomal peak at ~100-150 bp (NFR)
2. A mono-nucleosomal peak at ~200 bp
3. Smaller peaks at ~400 bp and ~600 bp (di- and tri-nucleosomal)

The characteristic "nucleosome ladder" pattern confirms successful ATAC-seq transposition.

### Peak Calling (Step 05)

MACS2 parameters are tuned for ATAC-seq:

- `--nomodel --shift -100 --extsize 200`: Corrects for Tn5 transposase insertion offset (Tn5 inserts adapters 9 bp apart; the shift/extend parameters center the signal on the actual accessible site)
- `--keep-dup all`: Duplicates are already removed by Picard
- `-B --SPMR`: Generates signal-per-million-reads normalized bedGraph tracks
- No control/input is needed for ATAC-seq (unlike ChIP-seq)

Typical ATAC-seq experiments yield 20,000-100,000+ peaks depending on cell type and depth.

### Footprinting (Step 09)

HINT-ATAC identifies transcription factor footprints within accessible chromatin:

- Footprints appear as localized dips in the ATAC-seq signal within peaks, where a bound TF protects DNA from Tn5 transposition
- The footprint depth (ratio of signal at the footprint center to flanking regions) indicates binding strength
- Motif matching (if configured) identifies which TFs occupy each footprint

### Differential Accessibility (Step 11)

DiffBind compares chromatin accessibility between experimental conditions:

- **MA plot**: Shows fold change vs. mean signal; differentially accessible regions highlighted in color
- **PCA plot**: Samples should cluster by experimental condition
- **Volcano plot**: Fold change vs. significance; regions in upper corners are most biologically relevant
- **FDR < 0.05**: Standard threshold for significance; regions with gained or lost accessibility indicate condition-specific regulatory changes

### Genomic Feature Annotation (Step 12)

HOMER annotation classifies peaks by genomic context:

- **Promoter-TSS**: Peaks overlapping gene promoters (typically the largest fraction in ATAC-seq)
- **Intergenic**: Distal regulatory elements, potential enhancers
- **Intronic**: Intronic regulatory elements
- **Exonic**: Less common in ATAC-seq; may indicate actively transcribed regions

A typical ATAC-seq experiment shows enrichment at promoters with a significant fraction at intergenic regions (putative enhancers).
