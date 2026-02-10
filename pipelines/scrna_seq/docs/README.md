# Single-Cell RNA-seq Pipeline

A comprehensive single-cell RNA-seq analysis pipeline for 10x Chromium data, built on SLURM job scheduling with automatic dependency management.

## Overview

This pipeline provides a dual-track analysis approach using both **Seurat** (R) and **Scanpy** (Python), covering the full workflow from raw FASTQ processing through downstream biological interpretation.

```
FASTQ files
    |
    v
01  Cell Ranger count (per sample, array job)
    |
    +---> 02  velocyto (RNA velocity loom files, per sample)
    |
    +---> 03  Seurat QC                04  Scanpy QC
    |         |                             |
    |         v                             v
    |    05  Seurat integration        06  Scanpy integration
    |         |                             |
    |         v                             v
    |    07  Seurat clustering         08  Scanpy clustering
    |         |                             |     |
    |         v                             |     +---> 17  Scanpy visualization
    |    09  Cell type annotation       |     |
    |         |                         |     +---> 13  scVelo (+ velocyto)
    |         +---> 10  Pseudobulk DE --+--+
    |         +---> 11  FindMarkers ----+  |
    |         |                         |  v
    |         |                   16  Enrichment analysis
    |         +---> 12  Monocle3 trajectory
    |         +---> 14  CellChat communication
    |         +---> 15  LIANA communication
```

## Prerequisites

### Software

| Tool | Version | Purpose |
|------|---------|---------|
| Cell Ranger | 8.0+ | FASTQ to count matrix |
| velocyto | 0.17+ | Spliced/unspliced counting |
| samtools | 1.19+ | BAM manipulation |
| R | 4.3+ | Statistical analysis |
| Python | 3.11+ | Scanpy/scVelo analysis |

### R Packages

| Package | Purpose |
|---------|---------|
| Seurat (v5) | Core scRNA-seq analysis |
| DoubletFinder | Doublet detection |
| SeuratWrappers | Monocle3 conversion |
| monocle3 | Trajectory / pseudotime |
| CellChat | Cell-cell communication |
| liana | Multi-method communication |
| DESeq2 | Pseudobulk differential expression |
| edgeR | Pseudobulk differential expression |
| limma | Pseudobulk differential expression |
| clusterProfiler | GO/KEGG/Reactome enrichment |
| fgsea | GSEA |
| msigdbr | MSigDB gene sets |
| ReactomePA | Reactome pathway analysis |
| org.Hs.eg.db / org.Mm.eg.db | Gene annotation |
| ggplot2, patchwork, ggrepel | Visualization |
| pheatmap, ComplexHeatmap | Heatmaps |

### Python Packages

| Package | Purpose |
|---------|---------|
| scanpy | Core scRNA-seq analysis |
| scvelo | RNA velocity |
| anndata | Data structures |
| leidenalg | Leiden clustering |
| numpy, pandas | Data manipulation |
| matplotlib | Visualization |

## Input Format

### FASTQ Directory Structure

The pipeline expects 10x Chromium FASTQ files organized by sample:

```
fastq/
  sample1/
    sample1_S1_L001_R1_001.fastq.gz
    sample1_S1_L001_R2_001.fastq.gz
    sample1_S1_L001_I1_001.fastq.gz
  sample2/
    sample2_S2_L001_R1_001.fastq.gz
    sample2_S2_L001_R2_001.fastq.gz
    sample2_S2_L001_I1_001.fastq.gz
```

### Sample Sheet

A tab-separated file (`sample_sheet.tsv`) mapping samples to experimental groups:

```
sample_id	group
sample1	control
sample2	control
sample3	treatment
sample4	treatment
```

The `group` column is used for differential expression contrasts and cell-cell communication comparisons.

## Configuration Reference

All parameters are set in `config.sh`. Below is a complete reference.

### Project and Paths

| Parameter | Default | Description |
|-----------|---------|-------------|
| `PROJECT_NAME` | `scrna_seq` | Project identifier |
| `PROJECT_DIR` | `/path/to/project` | Root project directory |
| `PIPELINE_DIR` | `${PROJECT_DIR}/pipelines/scrna_seq` | Pipeline directory |
| `LIB_DIR` | `${PROJECT_DIR}/lib` | Shared library directory |
| `GENOME` | `human` | Genome (`human` or `mouse`) |
| `FASTQ_DIR` | `${PROJECT_DIR}/fastq` | FASTQ input directory |
| `SAMPLE_SHEET` | `${PIPELINE_DIR}/sample_sheet.tsv` | Sample metadata |
| `OUTPUT_DIR` | `${PIPELINE_DIR}/output` | Output directory |
| `LOG_DIR` | `${OUTPUT_DIR}/logs` | SLURM log directory |

### Environment Modules

| Parameter | Default | Description |
|-----------|---------|-------------|
| `MOD_CELLRANGER` | `cellranger/8.0.0` | Cell Ranger module |
| `MOD_VELOCYTO` | `velocyto/0.17.17` | velocyto module |
| `MOD_SAMTOOLS` | `samtools/1.19` | samtools module |
| `MOD_R` | `R/4.3.2` | R module |
| `MOD_PYTHON` | `python/3.11` | Python module |

### SLURM

| Parameter | Default | Description |
|-----------|---------|-------------|
| `SLURM_PARTITION` | `compute` | SLURM partition |
| `SLURM_ACCOUNT` | `default` | SLURM account |
| `SLURM_MAIL_USER` | (empty) | Email for job failure notifications |

### Resource Allocation

| Step | CPUs | Memory | Wall Time |
|------|------|--------|-----------|
| Cell Ranger | 16 | 64G | 24:00:00 |
| velocyto | 8 | 32G | 12:00:00 |
| Seurat QC | 8 | 32G | 04:00:00 |
| Scanpy QC | 8 | 32G | 04:00:00 |
| Integration | 8 | 64G | 08:00:00 |
| Clustering | 8 | 32G | 04:00:00 |
| Annotation | 4 | 16G | 02:00:00 |
| DE (pseudobulk/FindMarkers) | 8 | 32G | 08:00:00 |
| Trajectory | 8 | 32G | 08:00:00 |
| Communication | 8 | 32G | 08:00:00 |
| Enrichment | 4 | 16G | 04:00:00 |
| Visualization | 8 | 32G | 04:00:00 |

### Cell Ranger

| Parameter | Default | Description |
|-----------|---------|-------------|
| `CELLRANGER_CHEMISTRY` | `auto` | 10x chemistry auto-detection |
| `CELLRANGER_EXPECT_CELLS` | `5000` | Expected number of cells |
| `CELLRANGER_INCLUDE_INTRONS` | `true` | Include intronic reads |

### Seurat QC

| Parameter | Default | Description |
|-----------|---------|-------------|
| `SEURAT_MIN_FEATURES` | `200` | Minimum genes per cell |
| `SEURAT_MAX_FEATURES` | `5000` | Maximum genes per cell |
| `SEURAT_MAX_MITO` | `10` | Maximum mitochondrial % |
| `SEURAT_MIN_COUNTS` | `500` | Minimum UMI counts |

### Normalization and Integration

| Parameter | Default | Description |
|-----------|---------|-------------|
| `NORMALIZATION_METHOD` | `LogNormalize` | Normalization method |
| `NORMALIZATION_SCALE_FACTOR` | `10000` | Scale factor |
| `N_VARIABLE_FEATURES` | `2000` | Number of highly variable genes |
| `INTEGRATION_METHOD` | `CCA` | Integration method (`CCA` or `RPCA`) |
| `INTEGRATION_DIMS` | `30` | PCA dimensions for integration |
| `INTEGRATION_K_ANCHOR` | `5` | Number of anchor neighbors |

### Clustering

| Parameter | Default | Description |
|-----------|---------|-------------|
| `CLUSTER_RESOLUTIONS` | `0.2,0.4,0.6,0.8,1.0` | Resolutions to test |
| `CLUSTERING_DIMS` | `30` | PCA dimensions for clustering |

### Cell Type Annotation

| Parameter | Default | Description |
|-----------|---------|-------------|
| `SCTYPE_TISSUE` | `Immune system` | scType tissue type |
| `SCTYPE_DB` | (empty) | Custom scType database path |

### Pseudobulk Differential Expression

| Parameter | Default | Description |
|-----------|---------|-------------|
| `DE_DESIGN_FORMULA` | `~ group` | DESeq2 design formula |
| `DE_CONTRAST_NAME` | `treatment_vs_control` | Contrast label |
| `DE_CONTRAST_NUMERATOR` | `treatment` | Treatment group name |
| `DE_CONTRAST_DENOMINATOR` | `control` | Reference group name |
| `DE_PADJ_CUTOFF` | `0.05` | Adjusted p-value threshold |
| `DE_LFC_CUTOFF` | `0.5` | Log2 fold-change threshold |
| `DE_CELL_TYPE_COLUMN` | `cell_type` | Metadata column for cell types |

### FindMarkers

| Parameter | Default | Description |
|-----------|---------|-------------|
| `FM_MIN_PCT` | `0.25` | Minimum fraction of cells expressing gene |
| `FM_LOGFC_THRESHOLD` | `0.25` | Minimum log2 fold-change to test |
| `FM_TEST` | `wilcox` | Statistical test (`wilcox`, `bimod`, `t`, `MAST`) |

### Trajectory Analysis

| Parameter | Default | Description |
|-----------|---------|-------------|
| `MONOCLE3_REDUCTION` | `UMAP` | Reduction for Monocle3 graph |

### Cell-Cell Communication

| Parameter | Default | Description |
|-----------|---------|-------------|
| `CELLCHAT_DB_TYPE` | `Secreted Signaling` | CellChatDB category |

### Enrichment

| Parameter | Default | Description |
|-----------|---------|-------------|
| `ENRICH_PADJ_CUTOFF` | `0.05` | Enrichment significance threshold |
| `ENRICH_ONT` | `BP,MF,CC` | GO ontologies to test |
| `GSEA_NPERM` | `10000` | Number of GSEA permutations |

### Visualization

| Parameter | Default | Description |
|-----------|---------|-------------|
| `GROUP_COLORS` | `c("control"="#377EB8", "treatment"="#E41A1C")` | Group color mapping |
| `UMAP_POINT_SIZE` | `0.5` | Point size for UMAP plots |

## Usage

### Run the full pipeline

```bash
cd pipelines/scrna_seq/scripts
bash run_all.sh
```

This submits all steps to SLURM with the correct dependency chain. Steps that can run in parallel (e.g., Seurat QC and Scanpy QC) are submitted simultaneously.

### Run individual steps

Each script can be run independently by providing the config path:

```bash
# R scripts
Rscript scripts/10_de_pseudobulk.R config.sh
Rscript scripts/11_de_findmarkers.R config.sh
Rscript scripts/12_trajectory_monocle3.R config.sh
Rscript scripts/14_cellchat.R config.sh
Rscript scripts/15_liana.R config.sh
Rscript scripts/16_enrichment.R config.sh

# Python scripts
python scripts/13_trajectory_scvelo.py config.sh
python scripts/17_scanpy_visualization.py config.sh
```

Without a config path argument, scripts default to `../config.sh` relative to the script location.

### Monitor jobs

```bash
# View all your jobs
squeue -u $USER

# View specific job details
scontrol show job <job_id>

# Cancel a job
scancel <job_id>

# View job logs
tail -f output/logs/<script_name>_<job_id>.out
```

## Output Directory Structure

```
output/
  sample_list.txt
  logs/
  01_cellranger/
    <sample_id>/outs/filtered_feature_bc_matrix/
  02_velocyto/
    <sample_id>/*.loom
  03_seurat_qc/
    seurat_qc.rds
    qc_violin_prefilter.pdf, qc_violin_postfilter.pdf
    cell_counts_per_sample.tsv
  04_scanpy_qc/
    scanpy_qc.h5ad
    cell_counts_per_sample.tsv
  05_seurat_integration/
    seurat_integrated.rds
    doublet_summary.tsv
    pca_elbow.pdf
  06_scanpy_integration/
    scanpy_integrated.h5ad
  07_seurat_clustering/
    seurat_clustered.rds
    umap_*.pdf, clustering_tree.pdf
  08_scanpy_clustering/
    scanpy_clustered.h5ad
    umap_*.pdf
  09_celltype_annotation/
    seurat_annotated.rds
    celltype_assignments.tsv
    umap_celltypes.pdf
  10_de_pseudobulk/
    pseudobulk_de_summary.tsv
    <cell_type>/
      deseq2_results.tsv, edger_results.tsv, limma_voom_results.tsv
      volcano_deseq2.pdf, volcano_edger.pdf, volcano_limma_voom.pdf
      consensus_de_genes.tsv
  11_de_findmarkers/
    all_markers.tsv
    top10_markers_per_cluster.tsv
    heatmap_top_markers.pdf, dotplot_top_markers.pdf
    group_comparisons/
      de_<cell_type>.tsv, volcano_<cell_type>.pdf
    group_comparison_summary.tsv
  12_trajectory_monocle3/
    monocle3_cds.rds
    seurat_with_pseudotime.rds
    pseudotime_values.tsv
    trajectory_celltype.pdf, trajectory_pseudotime.pdf
    trajectory_group.pdf, trajectory_combined.pdf
    pseudotime_density.pdf, pseudotime_boxplot.pdf
  13_trajectory_scvelo/
    scvelo_velocity.h5ad
    velocity_pseudotime_values.tsv
    velocity_stream_celltype.pdf, velocity_stream_group.pdf
    velocity_arrows_celltype.pdf
    velocity_pseudotime.pdf, velocity_confidence.pdf
  14_cellchat/
    cellchat_combined.rds
    combined/
      interactions_all.tsv, interactions_pathway.tsv
      network_count.pdf, network_weight.pdf
      heatmap_count.pdf, heatmap_weight.pdf
      bubble_plot.pdf, pathway_rankings.pdf
      signaling_roles.pdf
    <group>/
      cellchat_<group>.rds, interactions_all.tsv
    comparison/
      cellchat_merged.rds
      comparison_count.pdf, comparison_weight.pdf
      pathway_ranking_comparison.pdf
  15_liana/
    liana_combined.rds
    combined/
      liana_aggregate.tsv, top50_interactions.tsv
      dotplot_aggregate.pdf
      heatmap_interaction_frequency.pdf
      liana_<method>.tsv (per method)
    <group>/
      liana_aggregate.tsv, dotplot_aggregate.pdf
    comparison/
      interactions_unique_<group>.tsv
      barplot_interaction_counts.pdf
  16_enrichment/
    ora_cluster_markers/
      cluster_<id>/
        go_bp_ora.tsv, go_bp_dotplot.pdf
        kegg_ora.tsv, reactome_ora.tsv
    gsea_pseudobulk/
      <cell_type>/
        fgsea_hallmark.tsv, fgsea_hallmark_table.pdf
        fgsea_kegg.tsv, fgsea_gobp.tsv
        ora/ (ORA on significant pseudobulk DE genes)
    ora_group_comparisons/
      <cell_type>/
        up/, down/ (ORA on up/down-regulated genes)
        gsea/ (GSEA on FindMarkers results)
  17_scanpy_visualization/
    umap_*.pdf, tsne_*.pdf
    umap_combined.pdf
    umap_split_by_group.pdf, umap_split_by_sample.pdf
    feature_plots_canonical_markers.pdf
    violin_markers_*.pdf
    dotplot_canonical_markers.pdf, dotplot_markers_grouped.pdf
    heatmap_top_markers.pdf
    barplot_celltype_proportions_sample.pdf
    barplot_celltype_proportions_group.pdf
    celltype_proportions_per_sample.tsv
    scanpy_rank_genes_groups.tsv
```

## Interpreting Results

### QC Metrics (Steps 03-04)

- **nFeature_RNA / n_genes_by_counts**: Number of genes detected per cell. Low values indicate empty droplets or debris; high values may indicate doublets.
- **nCount_RNA / total_counts**: Total UMI counts per cell. Correlates with sequencing depth.
- **percent.mt / pct_counts_mt**: Mitochondrial gene percentage. High values (>10-20%) indicate dying or stressed cells.
- Review pre- and post-filter violin plots to confirm appropriate thresholds.

### Integration (Steps 05-06)

- The pipeline uses DoubletFinder to remove predicted doublets before integration.
- CCA (canonical correlation analysis) works well for datasets with shared biological variation; RPCA is faster and better for datasets with distinct populations.
- The PCA elbow plot helps assess the optimal number of dimensions.

### Clustering (Steps 07-08)

- Multiple resolutions are tested (default: 0.2-1.0). Lower resolutions yield fewer, broader clusters; higher resolutions yield more, finer clusters.
- UMAP plots at each resolution help identify the most biologically meaningful granularity.
- The Seurat and Scanpy tracks should produce broadly concordant clusters.

### Cell Type Annotation (Step 09)

- scType performs automated annotation based on curated marker databases.
- Always validate automated annotations against known marker genes using the dotplot and heatmap outputs.
- Manual curation may be needed for ambiguous or novel cell types.

### Differential Expression (Steps 10-11)

**Pseudobulk DE (Step 10):**
- Aggregates single-cell counts to pseudobulk per sample and cell type, then applies DESeq2, edgeR, and limma-voom.
- Pseudobulk methods are the gold standard for controlling false positives since they account for biological replicates.
- Consensus genes (significant in all 3 methods) are the highest-confidence DE genes.
- Cell types with fewer than 2 samples per group are automatically skipped.

**FindMarkers (Step 11):**
- Seurat FindAllMarkers identifies marker genes distinguishing each cell type from all others.
- FindMarkers per cell type compares groups (e.g., treatment vs. control) within each cell type.
- The Wilcoxon rank-sum test is the default; MAST is an alternative that models cellular detection rate.
- Note: single-cell-level tests do not account for sample-level variability and may have inflated false positive rates. Use pseudobulk results for formal statistical inference.

### Trajectory Analysis (Steps 12-13)

**Monocle3 (Step 12):**
- Learns a principal graph through the data to model developmental trajectories.
- Pseudotime orders cells along the trajectory from a root state.
- The root is automatically chosen as the most abundant cell type; adjust manually if this is incorrect.
- Pseudotime density plots per cell type reveal differentiation order.

**scVelo (Step 13):**
- RNA velocity infers the future state of cells based on the ratio of unspliced to spliced mRNA.
- Requires velocyto loom files with spliced/unspliced counts.
- Stochastic velocity estimation is the default (more robust than deterministic).
- Stream plots show the inferred direction of cell state transitions.
- Velocity pseudotime provides an independent ordering complementary to Monocle3.

### Cell-Cell Communication (Steps 14-15)

**CellChat (Step 14):**
- Infers intercellular communication networks from ligand-receptor expression.
- Computes communication probability based on the law of mass action.
- Runs independently per group and combined, with comparative analysis between groups.
- Network plots show the number and strength of interactions between cell types.
- Signaling role heatmaps identify cell types acting as senders, receivers, or mediators.

**LIANA (Step 15):**
- Aggregates results from multiple communication inference methods (NATMI, Connectome, logFC, SingleCellSignalR, CellPhoneDB).
- The aggregate rank provides a consensus score across methods.
- Interactions with aggregate rank < 0.05 are considered significant.
- Comparative analysis identifies condition-specific communication patterns.

### Enrichment Analysis (Step 16)

- **ORA (Over-Representation Analysis)**: Tests whether specific Gene Ontology terms, KEGG pathways, or Reactome pathways are enriched among significant genes compared to a background set.
- **GSEA (Gene Set Enrichment Analysis)**: Ranks all genes by the DE statistic and tests for enrichment of predefined gene sets (MSigDB Hallmark, KEGG, GO:BP).
- ORA is run on cluster markers (from FindAllMarkers), pseudobulk DE significant genes, and group comparison results.
- GSEA is run on pseudobulk DESeq2 results (using the test statistic) and FindMarkers results (using avg_log2FC).
- Dotplots and GSEA table plots show the top enriched terms.

### Scanpy Visualization (Step 17)

- Provides a comprehensive set of standard single-cell plots from the Scanpy ecosystem.
- UMAP and tSNE embeddings colored by cluster, sample, group, and cell type.
- Feature plots show expression of canonical marker genes on the UMAP embedding.
- Dotplots and heatmaps summarize marker gene expression patterns across cell types.
- Cell type proportion bar plots reveal compositional differences between samples and groups.

## Troubleshooting

### Common Issues

1. **Cell Ranger fails with memory error**: Increase `CELLRANGER_MEM` in config.sh. Cell Ranger typically needs 64-128G for large datasets.

2. **DoubletFinder paramSweep is slow**: This is expected for large datasets. The parameter sweep tests multiple pK values; it scales with cell count.

3. **Integration fails with "No anchors found"**: Try switching from CCA to RPCA (`INTEGRATION_METHOD="RPCA"`), increasing `INTEGRATION_K_ANCHOR`, or reducing `N_VARIABLE_FEATURES`.

4. **scVelo has few common cells**: Barcode matching between velocyto loom files and scanpy h5ad can be tricky. The script attempts multiple matching strategies automatically.

5. **CellChat/LIANA produces empty results**: Cell types with very few cells (<50) are automatically skipped. Ensure sufficient cells per cell type.

6. **Enrichment finds no significant terms**: Try relaxing `ENRICH_PADJ_CUTOFF` or `DE_LFC_CUTOFF` to include more genes in the input set.

### Rerunning Individual Steps

Each step reads its input from the previous step's output directory and writes to its own output directory. To rerun a step:

1. Delete or rename its output directory (e.g., `output/10_de_pseudobulk/`)
2. Run the script directly: `Rscript scripts/10_de_pseudobulk.R config.sh`
3. Downstream steps that depend on the rerun step should also be rerun.

## References

- Stuart et al. (2019). Comprehensive Integration of Single-Cell Data. Cell.
- Wolf et al. (2018). SCANPY: large-scale single-cell gene expression data analysis. Genome Biology.
- Bergen et al. (2020). Generalizing RNA velocity to transient cell states through dynamical modeling. Nature Biotechnology.
- Trapnell et al. (2014). The dynamics and regulators of cell fate decisions are revealed by pseudotemporal ordering of single cells. Nature Biotechnology.
- Jin et al. (2021). Inference and analysis of cell-cell communication using CellChat. Nature Communications.
- Dimitrov et al. (2022). Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. Nature Communications.
- Love et al. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology.
- Korotkevich et al. (2021). Fast gene set enrichment analysis. bioRxiv.
