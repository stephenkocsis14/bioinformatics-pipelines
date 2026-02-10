#!/usr/bin/env Rscript
# 08_visualization.R — Volcano, Heatmap, PCA, MA plots, sample distance

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")

script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(DESeq2)
    library(EnhancedVolcano)
    library(pheatmap)
    library(ggplot2)
    library(RColorBrewer)
    library(ggrepel)
})

cat("=== Visualization ===\n")

outdir <- file.path(cfg$OUTPUT_DIR, "08_visualization")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Load data
vsd <- readRDS(file.path(cfg$OUTPUT_DIR, "06_de_analysis", "vsd.rds"))
dds <- readRDS(file.path(cfg$OUTPUT_DIR, "06_de_analysis", "dds.rds"))
de_results <- read.delim(file.path(cfg$OUTPUT_DIR, "06_de_analysis", "deseq2_results.tsv"))
metadata <- read.delim(cfg$SAMPLE_SHEET, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$sample_id

group_colors <- eval(parse(text = cfg$GROUP_COLORS))

# --- Volcano Plot ---
cat("Generating volcano plot...\n")
pdf(file.path(outdir, "volcano_plot.pdf"), width = 12, height = 10)
EnhancedVolcano(de_results,
    lab = de_results$gene,
    x = "log2FoldChange",
    y = "padj",
    title = paste("DE:", cfg$DE_CONTRAST_NAME),
    subtitle = paste("DESeq2 |", cfg$PROJECT_NAME),
    pCutoff = cfg$VOLCANO_PVAL_LINE,
    FCcutoff = cfg$DE_LFC_CUTOFF,
    pointSize = 2.0,
    labSize = 3.5,
    selectLab = head(de_results$gene[order(de_results$padj)], cfg$VOLCANO_TOP_N_GENES),
    drawConnectors = TRUE,
    widthConnectors = 0.5,
    colConnectors = "grey30",
    col = c("grey80", "#377EB8", "#4DAF4A", "#E41A1C"),
    legendPosition = "right")
dev.off()

# --- Heatmap of top DE genes ---
cat("Generating heatmap...\n")
top_genes <- head(de_results$gene[order(de_results$padj)], cfg$HEATMAP_TOP_N_GENES)
mat <- assay(vsd)[rownames(assay(vsd)) %in% top_genes, ]
mat <- mat - rowMeans(mat)  # center

annotation_cols <- eval(parse(text = cfg$HEATMAP_ANNOTATION_COLS))
annotation_df <- metadata[colnames(mat), annotation_cols, drop = FALSE]
annotation_colors <- eval(parse(text = cfg$HEATMAP_ANNOTATION_COLORS))

pdf(file.path(outdir, "heatmap_top_de.pdf"), width = 10, height = 12)
pheatmap(mat,
         annotation_col = annotation_df,
         annotation_colors = annotation_colors,
         scale = "row",
         clustering_method = "ward.D2",
         show_rownames = TRUE,
         show_colnames = TRUE,
         fontsize_row = 8,
         main = paste("Top", cfg$HEATMAP_TOP_N_GENES, "DE Genes"))
dev.off()

# --- PCA Plot ---
cat("Generating PCA plot...\n")
pca_data <- plotPCA(vsd, intgroup = "group", ntop = cfg$PCA_NTOP, returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

pdf(file.path(outdir, "pca_plot.pdf"), width = 8, height = 6)
ggplot(pca_data, aes(x = PC1, y = PC2, color = group, label = name)) +
    geom_point(size = 4) +
    geom_text_repel(size = 3, max.overlaps = 20) +
    scale_color_manual(values = group_colors) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    ggtitle(paste("PCA —", cfg$PROJECT_NAME)) +
    theme_bw(base_size = 14) +
    theme(legend.position = "right")
dev.off()

# --- MA Plot ---
cat("Generating MA plot...\n")
pdf(file.path(outdir, "ma_plot.pdf"), width = 10, height = 8)
plotMA(results(dds, contrast = c("group", cfg$DE_CONTRAST_NUMERATOR, cfg$DE_CONTRAST_DENOMINATOR)),
       ylim = c(-5, 5), main = paste("MA Plot —", cfg$DE_CONTRAST_NAME))
dev.off()

# --- Sample Distance Heatmap ---
cat("Generating sample distance heatmap...\n")
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)
rownames(sample_dist_matrix) <- colnames(vsd)
colnames(sample_dist_matrix) <- colnames(vsd)

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

pdf(file.path(outdir, "sample_distance_heatmap.pdf"), width = 8, height = 8)
pheatmap(sample_dist_matrix,
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists,
         col = colors,
         annotation_col = annotation_df,
         annotation_colors = annotation_colors,
         main = "Sample-to-Sample Distance")
dev.off()

cat("\n=== Visualization Complete ===\n")
