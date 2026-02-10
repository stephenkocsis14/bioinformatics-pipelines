# ChIP-seq Pipeline

## Overview

This pipeline performs end-to-end analysis of Chromatin Immunoprecipitation followed by sequencing (ChIP-seq) data. It covers quality control, alignment, peak calling, motif discovery, signal visualization, differential binding analysis, and genomic feature annotation.

The pipeline is designed for SLURM-based HPC environments and supports both single-end (SE) and paired-end (PE) sequencing data for human (GRCh38/hg38) and mouse (GRCm39/mm39) genomes.

### Pipeline Steps

| Step | Script | Description | Job Type |
|------|--------|-------------|----------|
| 1 | `01_fastqc.sh` | Raw read quality control with FastQC | Array |
| 2 | `02_trim.sh` | Adapter and quality trimming with Trimmomatic | Array |
| 3 | `03_align_bowtie2.sh` | Alignment with Bowtie2, MAPQ filtering, blacklist removal | Array |
| 4 | `04_dedup_picard.sh` | PCR duplicate removal with Picard MarkDuplicates | Array |
| 5 | `05_peaks_macs2.sh` | Peak calling with MACS2 (narrow or broad) | Array (IP only) |
| 6 | `06_peaks_homer.sh` | Peak calling with HOMER findPeaks | Array (IP only) |
| 7 | `07_motif_homer.sh` | Motif discovery with HOMER findMotifsGenome | Single |
| 8 | `08_motif_meme.sh` | Motif discovery with MEME-ChIP | Single |
| 9 | `09_deeptools.sh` | Signal tracks (bigWig), TSS heatmaps, fingerprint QC | Single |
| 10 | `10_diffbind.R` | Differential binding analysis with DiffBind | Single |
| 11 | `11_homer_annotation.sh` | Genomic feature annotation with HOMER annotatePeaks | Single |
| 12 | `12_multiqc.sh` | Aggregate QC report with MultiQC | Single |

## Prerequisites

### Software Modules

The following software must be available as environment modules on your HPC system:

- FastQC 0.12.1
- Trimmomatic 0.39
- Bowtie2 2.5.3
- SAMtools 1.19
- Picard 3.1.1
- MACS2 2.2.9.1
- HOMER 4.11
- MEME Suite 5.5.5
- deepTools 3.5.4
- BEDTools 2.31.0
- MultiQC 1.14
- R 4.3.2 (with DiffBind, ggplot2, ggrepel packages)

### Reference Data

Reference genome files are configured in `lib/genome_refs.sh`. Required files:

- Genome FASTA (indexed with `samtools faidx`)
- Gene annotation GTF (GENCODE)
- Bowtie2 index
- Blacklist BED file (ENCODE)
- Chromosome sizes file

## Input Format

### FASTQ Directory Structure

Place FASTQ files in per-sample subdirectories under the configured `FASTQ_DIR`:

```
fastq/
  H3K4me3_rep1/
    H3K4me3_rep1_R1.fastq.gz
    H3K4me3_rep1_R2.fastq.gz
  H3K4me3_rep2/
    H3K4me3_rep2_R1.fastq.gz
    H3K4me3_rep2_R2.fastq.gz
  Input_rep1/
    Input_rep1_R1.fastq.gz
    Input_rep1_R2.fastq.gz
  ...
```

### Sample Sheet

The sample sheet (`sample_sheet.tsv`) is a tab-delimited file with the following columns:

| Column | Description |
|--------|-------------|
| `sample_id` | Unique sample identifier matching the FASTQ subdirectory name |
| `group` | Experimental group for differential binding analysis (e.g., `treatment`, `control`) |
| `ip_or_input` | Whether this sample is an immunoprecipitation (`IP`) or `Input` control |
| `control_sample_id` | The `sample_id` of the matched input control (required for IP samples, blank for Input samples) |
| `mark` | Histone mark or transcription factor name (e.g., `H3K4me3`, `CTCF`; blank for Input samples) |

Example:

```
sample_id	group	ip_or_input	control_sample_id	mark
H3K4me3_rep1	treatment	IP	Input_rep1	H3K4me3
H3K4me3_rep2	treatment	IP	Input_rep2	H3K4me3
H3K4me3_rep3	control	IP	Input_rep3	H3K4me3
Input_rep1	treatment	Input
Input_rep2	treatment	Input
Input_rep3	control	Input
```

Key rules:
- Every IP sample must have a `control_sample_id` pointing to a valid Input sample.
- Input samples leave `control_sample_id` and `mark` columns blank.
- The `group` column is used by DiffBind for differential binding contrasts.
- All sample IDs must match exactly with the FASTQ directory names.

## Configuration Reference

Edit `config.sh` to customize the pipeline. All parameters are documented below.

### Project Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `PROJECT_DIR` | `/path/to/project` | Root project directory |
| `GENOME` | `human` | Genome build (`human` or `mouse`) |
| `FASTQ_DIR` | `${PROJECT_DIR}/fastq` | Directory containing per-sample FASTQ subdirectories |
| `SEQ_MODE` | `PE` | Sequencing mode (`PE` for paired-end, `SE` for single-end) |

### SLURM Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `SLURM_PARTITION` | `compute` | SLURM partition name |
| `SLURM_ACCOUNT` | `default` | SLURM account/allocation |
| `SLURM_MAIL_USER` | (empty) | Email for SLURM failure notifications |

### Resource Allocations

Each pipeline step has configurable CPU, memory, and wall-time limits:

| Step | CPUs | Memory | Time |
|------|------|--------|------|
| FastQC | 4 | 8G | 2h |
| Trimmomatic | 8 | 16G | 4h |
| Bowtie2 Alignment | 12 | 32G | 8h |
| Picard Dedup | 4 | 32G | 4h |
| Peak Calling | 4 | 16G | 4h |
| Motif Analysis | 8 | 32G | 12h |
| deepTools | 8 | 32G | 6h |
| DiffBind | 8 | 32G | 4h |
| Annotation | 4 | 16G | 2h |
| MultiQC | 2 | 8G | 1h |

### Trimmomatic Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `TRIM_ADAPTERS` | `TruSeq3-PE-2.fa` | Adapter sequence file |
| `TRIM_LEADING` | `3` | Minimum quality for leading bases |
| `TRIM_TRAILING` | `3` | Minimum quality for trailing bases |
| `TRIM_SLIDINGWINDOW` | `4:20` | Sliding window size:quality threshold |
| `TRIM_MINLEN` | `36` | Minimum read length after trimming |

### Alignment Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `BOWTIE2_MAPQ_FILTER` | `30` | Minimum MAPQ score to retain aligned reads |

### Peak Calling Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `PEAK_TYPE` | `narrow` | Peak type: `narrow` (TFs, H3K4me3) or `broad` (H3K27me3, H3K36me3) |
| `MACS2_QVALUE` | `0.05` | MACS2 q-value threshold |
| `MACS2_GENOME_SIZE` | `hs` | MACS2 genome size (`hs` for human, `mm` for mouse) |
| `HOMER_STYLE` | `factor` | HOMER findPeaks style (`factor` or `histone`) |

### Motif Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `MEME_NMOTIFS` | `10` | Number of motifs to find |
| `MEME_MINW` | `6` | Minimum motif width |
| `MEME_MAXW` | `30` | Maximum motif width |

### deepTools Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `DEEPTOOLS_BIN_SIZE` | `10` | Bin size for signal tracks (bp) |
| `DEEPTOOLS_NORMALIZE` | `RPKM` | Normalization method for bamCoverage |
| `DEEPTOOLS_BEFORE_START` | `3000` | Region upstream of reference point (bp) |
| `DEEPTOOLS_AFTER_END` | `3000` | Region downstream of reference point (bp) |

### DiffBind Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `DIFFBIND_MINOVERLAP` | `2` | Minimum number of samples a peak must overlap |
| `DIFFBIND_ANALYSIS_METHOD` | `DBA_DESEQ2` | Statistical method (`DBA_DESEQ2` or `DBA_EDGER`) |

## Usage

### 1. Configure the pipeline

```bash
# Edit config.sh with your project paths and parameters
vim pipelines/chipseq/config.sh

# Edit the sample sheet
vim pipelines/chipseq/sample_sheet.tsv
```

At minimum, update:
- `PROJECT_DIR` to your project root
- `GENOME` to match your organism
- `MACS2_GENOME_SIZE` to match (`hs` or `mm`)
- `PEAK_TYPE` based on your histone mark or TF
- `SEQ_MODE` if using single-end data

### 2. Prepare FASTQ files

Organize FASTQ files into per-sample subdirectories under `FASTQ_DIR` as shown above.

### 3. Run the pipeline

```bash
bash pipelines/chipseq/scripts/run_all.sh
```

This submits all steps as SLURM jobs with proper dependency chains. The orchestrator will print a summary of all submitted job IDs.

### 4. Monitor progress

```bash
squeue -u $USER
```

Check logs in `output/logs/` for any failures.

## Output Structure

```
output/
  sample_list.txt
  ip_sample_list.txt
  logs/
    chip_fastqc_*.out / .err
    chip_trim_*.out / .err
    chip_bowtie2_*.out / .err
    chip_dedup_*.out / .err
    chip_macs2_*.out / .err
    chip_homer_peaks_*.out / .err
    chip_motif_homer_*.out / .err
    chip_motif_meme_*.out / .err
    chip_deeptools_*.out / .err
    chip_diffbind_*.out / .err
    chip_annotation_*.out / .err
    chip_multiqc_*.out / .err
  01_fastqc/
    <sample_id>/                   # FastQC HTML reports and ZIP archives
  02_trimmed/
    <sample_id>/                   # Trimmed FASTQ files and Trimmomatic logs
  03_aligned/
    <sample_id>/
      <sample_id>_sorted.bam      # Filtered, sorted, blacklist-removed BAM
      <sample_id>_sorted.bam.bai  # BAM index
      <sample_id>_bowtie2.log     # Alignment statistics
      <sample_id>_flagstat.txt    # SAMtools flagstat
      <sample_id>_idxstats.txt    # SAMtools idxstats
  04_dedup/
    <sample_id>/
      <sample_id>_dedup.bam       # Deduplicated BAM
      <sample_id>_dedup.bam.bai   # BAM index
      <sample_id>_dedup_metrics.txt  # Picard duplication metrics
      <sample_id>_dedup_flagstat.txt # Post-dedup flagstat
  05_peaks_macs2/
    <sample_id>/
      <sample_id>_peaks.narrowPeak   # or .broadPeak
      <sample_id>_summits.bed        # Peak summits (narrow only)
      <sample_id>_treat_pileup.bdg   # Signal track (bedGraph)
      <sample_id>_control_lambda.bdg # Control signal track
  06_peaks_homer/
    <sample_id>/
      tag_<sample_id>/              # HOMER tag directory
      tag_<control_id>/             # Control tag directory
      <sample_id>_homer_peaks.txt   # HOMER peak file
      <sample_id>_homer_peaks.bed   # Peaks in BED format
  07_motif_homer/
    <sample_id>/
      homerResults.html             # HOMER motif results
      knownResults.html             # Known motif enrichment
  08_motif_meme/
    <sample_id>/
      meme_chip_output/             # MEME-ChIP full output
      <sample_id>_peak_sequences.fa # Extracted peak sequences
  09_deeptools/
    bigwig/
      <sample_id>.bw                # Normalized signal tracks
    heatmaps/
      tss_matrix.gz                 # Signal matrix at TSS
      tss_heatmap.pdf               # TSS enrichment heatmap
      tss_profile.pdf               # TSS signal profile plot
    fingerprint/
      <sample_id>_fingerprint.pdf   # IP vs Input fingerprint
      <sample_id>_fingerprint_metrics.txt
  10_diffbind/
    diffbind_sample_sheet.csv       # DiffBind input sample sheet
    diffbind_results.tsv            # Full differential binding results
    diffbind_significant_FDR05.tsv  # Significant sites (FDR < 0.05)
    diffbind_dba_object.RData       # Saved DBA object
    diffbind_MA_plot.pdf            # MA plot
    diffbind_PCA_plot.pdf           # PCA of binding profiles
    diffbind_correlation_heatmap.pdf
    diffbind_volcano_plot.pdf       # Volcano plot
    diffbind_binding_heatmap.pdf    # Binding affinity heatmap
  11_annotation/
    <sample_id>/
      <sample_id>_annotated_peaks.txt  # Annotated peaks with gene info
      <sample_id>_annotation_stats.txt # Feature distribution summary
      <sample_id>_tss_distance_hist.txt
      gene_ontology/                    # GO analysis results
    merged/
      merged_annotated_peaks.txt        # Combined peak annotation
      merged_annotation_stats.txt
  12_multiqc/
    chipseq_multiqc_report.html         # Aggregated QC report
```

## Interpreting Results

### Peak Calling

- **MACS2 narrow peaks**: Best for transcription factors and sharp histone marks (H3K4me3, H3K27ac). The `_summits.bed` file contains the single-bp summit of each peak, useful for motif analysis.
- **MACS2 broad peaks**: Best for broad histone marks (H3K27me3, H3K36me3, H3K9me3). Set `PEAK_TYPE="broad"` in config.
- **HOMER peaks**: Provides an independent set of peaks. Compare overlap with MACS2 peaks for higher confidence.
- A good ChIP-seq experiment typically yields thousands to tens of thousands of peaks for transcription factors, and more for histone marks.

### Motif Discovery

- **HOMER motifs**: Reports both known motif enrichment and de novo motifs. Check `knownResults.html` for expected binding motifs (e.g., the target TF motif should rank highly).
- **MEME-ChIP motifs**: Provides complementary motif analysis. Compare results between HOMER and MEME-ChIP for robust motif identification.

### Signal Visualization (deepTools)

- **Fingerprint plot**: Shows cumulative read coverage. IP samples should show a steeper curve than Input, indicating enrichment. Flat curves suggest poor enrichment.
- **TSS heatmap/profile**: Shows signal distribution around transcription start sites. H3K4me3 should show a clear bimodal peak flanking the TSS. H3K27me3 should show broad domains.
- **bigWig files**: Load into IGV or UCSC Genome Browser for visual inspection of individual loci.

### Differential Binding (DiffBind)

- **MA plot**: Shows log fold change vs. mean concentration. Differentially bound sites are highlighted.
- **PCA plot**: Samples should cluster by experimental group if differential binding is present.
- **Volcano plot**: Shows statistical significance vs. fold change. Points in the upper corners represent the most significant differentially bound sites.
- **Results table**: Sites with FDR < 0.05 are considered significantly differentially bound. Positive fold change indicates gained binding in the treatment group.

### Peak Annotation

- **Genomic features**: The annotation stats file shows the distribution of peaks across genomic features (promoter-TSS, exon, intron, intergenic, etc.). Transcription factor peaks are typically enriched at promoters and enhancers. Histone marks vary by type.
- **Distance to TSS**: The histogram shows the distribution of peak-to-TSS distances. Active marks cluster near the TSS; repressive marks are more broadly distributed.

### Quality Control Indicators

| Metric | Good | Concern |
|--------|------|---------|
| Mapping rate | > 80% | < 60% |
| MAPQ >= 30 fraction | > 70% | < 50% |
| Duplication rate | < 20% | > 40% |
| Peak count (TF) | > 5,000 | < 1,000 |
| FRiP (fraction of reads in peaks) | > 1% | < 1% |
| Fingerprint enrichment | Clear IP/Input separation | Overlapping curves |
