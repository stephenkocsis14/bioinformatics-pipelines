# Bulk RNA-seq Pipeline

## Overview

This pipeline performs end-to-end bulk RNA-seq analysis, from raw FASTQ files through differential expression, pathway enrichment, and publication-ready visualizations. It is designed to run on HPC clusters via SLURM and uses a dependency chain to orchestrate all steps automatically.

### Pipeline Steps

| Step | Script | Tool | Description |
|------|--------|------|-------------|
| 1 | `01_fastqc.sh` | FastQC | Raw read quality control |
| 2 | `02_trim.sh` | Trimmomatic | Adapter trimming and quality filtering |
| 3 | `03_align_star.sh` | STAR | Splice-aware alignment to reference genome |
| 4 | `04_featurecounts.sh` | featureCounts (Subread) | Gene-level read quantification |
| 5 | `05_multiqc.sh` | MultiQC | Aggregate QC report across all samples |
| 6 | `06_de_analysis.R` | DESeq2, edgeR, limma-voom | Differential expression analysis (3 methods) |
| 7 | `07_enrichment.R` | clusterProfiler, fgsea | GO, KEGG, Reactome, and GSEA enrichment |
| 8 | `08_visualization.R` | EnhancedVolcano, pheatmap | Volcano, heatmap, PCA, MA, and distance plots |

### Job Dependency Graph

```
FastQC (array) --> Trim (array) --> STAR (array) --> featureCounts (single) --> MultiQC (single)
                                                           |
                                                           +--> DE Analysis (single) --> Enrichment (single)
                                                                      |
                                                                      +--> Visualization (single)
```

## Prerequisites

### HPC Modules

The following modules must be available on your cluster:

| Module | Version | Purpose |
|--------|---------|---------|
| `fastqc` | 0.12.1 | Read quality assessment |
| `trimmomatic` | 0.39 | Adapter/quality trimming |
| `STAR` | 2.7.11b | Splice-aware aligner |
| `samtools` | 1.19 | BAM indexing and stats |
| `subread` | 2.0.6 | featureCounts quantification |
| `multiqc` | 1.14 | QC report aggregation |
| `R` | 4.3.2 | Statistical analysis and visualization |

### R Packages

Install the following R/Bioconductor packages before running steps 6-8:

```r
# CRAN
install.packages(c("ggplot2", "ggrepel", "pheatmap", "RColorBrewer", "VennDiagram"))

# Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
    "DESeq2",
    "edgeR",
    "limma",
    "clusterProfiler",
    "fgsea",
    "msigdbr",
    "org.Hs.eg.db",
    "org.Mm.eg.db",
    "ReactomePA",
    "EnhancedVolcano"
))
```

### Genome References

The pipeline expects pre-built STAR genome indices and GTF annotation files. These are resolved via the shared `lib/genome_refs.sh` library based on the `GENOME` setting in `config.sh`. Supported genomes include `human` (hg38) and `mouse` (mm10/mm39). See the top-level `lib/` documentation for adding custom genomes.

## Input Format

### FASTQ Directory Structure

Organize FASTQ files in per-sample subdirectories:

```
fastq/
  sample_A/
    sample_A_R1.fastq.gz
    sample_A_R2.fastq.gz
  sample_B/
    sample_B_R1.fastq.gz
    sample_B_R2.fastq.gz
  ...
```

The pipeline auto-detects R1/R2 files via the `detect_fastq_files` utility. Common naming patterns are supported (e.g., `_R1_001.fastq.gz`, `_1.fq.gz`).

### Sample Sheet

The `sample_sheet.tsv` file is a tab-delimited file with the following required columns:

| Column | Description |
|--------|-------------|
| `sample_id` | Must match the FASTQ subdirectory name exactly |
| `group` | Experimental group (e.g., `control`, `treatment`) |
| `replicate` | Biological replicate number |

Example:

```
sample_id	group	replicate
sample_A	control	1
sample_B	control	2
sample_C	control	3
sample_D	treatment	1
sample_E	treatment	2
sample_F	treatment	3
```

## Configuration Reference

Edit `config.sh` before running the pipeline. All parameters are documented below.

### Project Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `PROJECT_NAME` | `bulk_rnaseq` | Name used in plot titles and log messages |
| `PROJECT_DIR` | `/path/to/project` | Root project directory (must be set) |
| `GENOME` | `human` | Genome identifier (`human`, `mouse`) |
| `SEQ_MODE` | `PE` | Sequencing mode: `PE` (paired-end) or `SE` (single-end) |

### SLURM Settings

| Parameter | Default | Description |
|-----------|---------|-------------|
| `SLURM_PARTITION` | `compute` | SLURM partition name |
| `SLURM_ACCOUNT` | `default` | SLURM account/allocation |
| `SLURM_MAIL_USER` | (empty) | Email for job notifications |

### Resource Allocation

Each step has configurable CPU, memory, and wall-time settings:

| Step | CPUs | Memory | Time |
|------|------|--------|------|
| FastQC | 4 | 8G | 2h |
| Trimmomatic | 8 | 16G | 4h |
| STAR Alignment | 16 | 48G | 8h |
| featureCounts | 8 | 16G | 2h |
| MultiQC | 2 | 8G | 1h |
| DE Analysis | 4 | 16G | 2h |
| Enrichment | 4 | 16G | 2h |
| Visualization | 4 | 16G | 2h |

### Trimmomatic Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `TRIM_ADAPTERS` | `TruSeq3-PE-2.fa` | Adapter file for Illumina TruSeq |
| `TRIM_LEADING` | `3` | Minimum quality for leading bases |
| `TRIM_TRAILING` | `3` | Minimum quality for trailing bases |
| `TRIM_SLIDINGWINDOW` | `4:20` | Window size:quality threshold |
| `TRIM_MINLEN` | `36` | Minimum read length after trimming |

### STAR Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `STAR_OUTSAMTYPE` | `BAM SortedByCoordinate` | Output format |
| `STAR_QUANT_MODE` | `GeneCounts` | Built-in gene counting |
| `STAR_TWO_PASS` | `Basic` | Two-pass alignment mode |

### featureCounts Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `FC_STRAND` | `2` | Strandedness: 0=unstranded, 1=stranded, 2=reverse-stranded |
| `FC_FEATURE` | `exon` | GTF feature type to count |
| `FC_ATTRIBUTE` | `gene_id` | GTF attribute for grouping |

### Differential Expression Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `DE_DESIGN_FORMULA` | `~ group` | DESeq2 design formula |
| `DE_CONTRAST_NAME` | `treatment_vs_control` | Label for the contrast |
| `DE_CONTRAST_NUMERATOR` | `treatment` | Group in the numerator |
| `DE_CONTRAST_DENOMINATOR` | `control` | Group in the denominator |
| `DE_PADJ_CUTOFF` | `0.05` | Adjusted p-value threshold |
| `DE_LFC_CUTOFF` | `1.0` | Log2 fold-change threshold |

### Enrichment Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `ENRICH_PADJ_CUTOFF` | `0.05` | Adjusted p-value for enrichment significance |
| `ENRICH_ONT` | `BP,MF,CC` | GO ontologies to test |
| `GSEA_NPERM` | `10000` | Number of permutations for fgsea |

### Visualization Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `VOLCANO_TOP_N_GENES` | `20` | Number of top genes to label on volcano plot |
| `VOLCANO_PVAL_LINE` | `0.05` | P-value threshold line |
| `HEATMAP_TOP_N_GENES` | `50` | Number of top DE genes in heatmap |
| `PCA_NTOP` | `500` | Number of most-variable genes for PCA |
| `GROUP_COLORS` | blue/red | Named color vector for groups |

## Usage

### Full Pipeline

Edit `config.sh` to set `PROJECT_DIR` and other project-specific parameters, then run:

```bash
bash scripts/run_all.sh
```

This submits all steps as SLURM jobs with automatic dependency management. The pipeline will proceed through each step only after its upstream dependencies complete successfully.

### Individual Steps

Run any step independently (useful for re-running or debugging):

```bash
# QC on a single sample (SLURM array index 0)
sbatch --cpus-per-task=4 --mem=8G --time=02:00:00 \
    scripts/01_fastqc.sh output/sample_list.txt

# Trimming
sbatch --cpus-per-task=8 --mem=16G --time=04:00:00 \
    scripts/02_trim.sh output/sample_list.txt

# Alignment
sbatch --cpus-per-task=16 --mem=48G --time=08:00:00 \
    scripts/03_align_star.sh output/sample_list.txt

# Quantification (all samples at once)
sbatch --cpus-per-task=8 --mem=16G --time=02:00:00 \
    scripts/04_featurecounts.sh

# MultiQC
sbatch --cpus-per-task=2 --mem=8G --time=01:00:00 \
    scripts/05_multiqc.sh

# DE Analysis
Rscript scripts/06_de_analysis.R config.sh

# Enrichment
Rscript scripts/07_enrichment.R config.sh

# Visualization
Rscript scripts/08_visualization.R config.sh
```

### Debug Mode

To run interactively on a compute node (without SLURM job submission):

```bash
# Request an interactive session
srun --cpus-per-task=8 --mem=16G --time=04:00:00 --pty bash

# Source config and run a step manually
source config.sh
export SLURM_ARRAY_TASK_ID=0  # Simulate array index for sample selection
bash scripts/02_trim.sh output/sample_list.txt
```

## Output Directory Structure

After a successful run, the output directory will contain:

```
output/
  sample_list.txt                          # Auto-generated list of sample IDs
  logs/                                    # SLURM job logs
  01_fastqc/
    <sample_id>/
      <sample_id>_R1_fastqc.html
      <sample_id>_R1_fastqc.zip
      <sample_id>_R2_fastqc.html
      <sample_id>_R2_fastqc.zip
  02_trimmed/
    <sample_id>/
      <sample_id>_R1_trimmed.fastq.gz
      <sample_id>_R1_unpaired.fastq.gz
      <sample_id>_R2_trimmed.fastq.gz
      <sample_id>_R2_unpaired.fastq.gz
      <sample_id>_trimmomatic.log
  03_aligned/
    <sample_id>/
      <sample_id>_Aligned.sortedByCoord.out.bam
      <sample_id>_Aligned.sortedByCoord.out.bam.bai
      <sample_id>_Log.final.out
      <sample_id>_ReadsPerGene.out.tab
      <sample_id>_flagstat.txt
      <sample_id>_idxstats.txt
  04_featurecounts/
    counts_raw.txt                         # Raw featureCounts output
    counts_raw.txt.summary                 # Assignment statistics
    counts_matrix.txt                      # Gene-by-sample count matrix
    counts_matrix_clean.txt                # Cleaned headers for downstream use
  05_multiqc/
    multiqc_report.html                    # Aggregated QC report
  06_de_analysis/
    deseq2_results.tsv                     # DESeq2 full results table
    deseq2_normalized_counts.tsv           # DESeq2 normalized count matrix
    edger_results.tsv                      # edgeR full results table
    limma_voom_results.tsv                 # limma-voom full results table
    consensus_de_genes.tsv                 # Genes significant in all 3 methods
    venn_de_methods.pdf                    # Venn diagram of method overlap
    dds.rds                                # Serialized DESeqDataSet object
    vsd.rds                                # Serialized VST-transformed object
  07_enrichment/
    go_bp_ora.tsv                          # GO Biological Process results
    go_mf_ora.tsv                          # GO Molecular Function results
    go_cc_ora.tsv                          # GO Cellular Component results
    go_bp_dotplot.pdf                      # GO BP dot plot
    go_mf_dotplot.pdf                      # GO MF dot plot
    go_cc_dotplot.pdf                      # GO CC dot plot
    kegg_ora.tsv                           # KEGG pathway results
    kegg_dotplot.pdf                       # KEGG dot plot
    reactome_ora.tsv                       # Reactome pathway results
    reactome_dotplot.pdf                   # Reactome dot plot
    fgsea_hallmark.tsv                     # fgsea Hallmark GSEA results
    fgsea_hallmark_table.pdf               # Top enriched/depleted Hallmark pathways
    fgsea_kegg.tsv                         # fgsea KEGG GSEA results
  08_visualization/
    volcano_plot.pdf                       # Enhanced volcano plot
    heatmap_top_de.pdf                     # Heatmap of top DE genes
    pca_plot.pdf                           # PCA plot colored by group
    ma_plot.pdf                            # MA plot (log2FC vs mean expression)
    sample_distance_heatmap.pdf            # Sample-to-sample Euclidean distance
```

## Interpreting Results

### Quality Control (Steps 1, 5)

- **FastQC reports**: Check per-base quality scores, adapter content, and duplication levels for each sample. Flags in the MultiQC report highlight samples that may need attention.
- **MultiQC report**: Provides a single HTML dashboard summarizing FastQC, Trimmomatic, STAR, and featureCounts metrics across all samples. Look for outlier samples with low alignment rates or high duplication.

### Trimming (Step 2)

- Review `*_trimmomatic.log` files for the percentage of reads surviving trimming. Expect >85% survival for good-quality libraries. If survival is low, consider adjusting `TRIM_SLIDINGWINDOW` or `TRIM_MINLEN`.

### Alignment (Step 3)

- **STAR Log.final.out**: Check uniquely mapped read percentage (typically >75% for RNA-seq). High multi-mapping or unmapped rates may indicate contamination, rRNA, or genome mismatch.
- **flagstat.txt**: Provides total reads, mapped reads, and paired-in-sequencing counts.

### Quantification (Step 4)

- **counts_raw.txt.summary**: Shows how many reads were assigned, unassigned (ambiguity, multimapping, no features). High "No features" counts may indicate strandedness mismatch -- adjust `FC_STRAND`.
- **counts_matrix_clean.txt**: The primary input for downstream DE analysis. Rows are genes, columns are samples.

### Differential Expression (Step 6)

- **deseq2_results.tsv**: Contains baseMean, log2FoldChange, lfcSE, stat, pvalue, and padj for every gene. Filter by `padj < 0.05` and `|log2FoldChange| > 1` for significant DE genes.
- **Three-method comparison**: The Venn diagram (`venn_de_methods.pdf`) shows overlap between DESeq2, edgeR, and limma-voom. Genes found by all three methods (`consensus_de_genes.tsv`) are the most robust candidates.
- **Normalized counts**: Use `deseq2_normalized_counts.tsv` for downstream analyses or custom visualizations.

### Enrichment (Step 7)

- **GO ORA**: Over-representation analysis for Biological Process, Molecular Function, and Cellular Component. The dot plots show the top 20 enriched terms ranked by adjusted p-value.
- **KEGG/Reactome**: Pathway-level enrichment. Useful for identifying specific signaling or metabolic pathways.
- **fgsea GSEA**: Gene Set Enrichment Analysis uses the full ranked gene list (not just significant genes), capturing subtle coordinated changes. Positive NES indicates enrichment in the treatment group; negative NES indicates enrichment in the control group.

### Visualization (Step 8)

- **Volcano plot**: X-axis is log2 fold change, Y-axis is -log10(adjusted p-value). Top significant genes are labeled. Points in the upper corners are the most biologically interesting candidates.
- **Heatmap**: Shows expression patterns of the top 50 DE genes. Samples should cluster by group. Row-wise Z-score scaling highlights relative differences.
- **PCA plot**: Samples should separate by experimental group along PC1 or PC2. Outlier samples may indicate batch effects or sample quality issues.
- **MA plot**: Plots log2 fold change against mean expression. Significant genes are highlighted in blue. A symmetric distribution around zero indicates good normalization.
- **Sample distance heatmap**: Euclidean distance between all sample pairs. Replicates within a group should cluster together (darker blue = more similar).
