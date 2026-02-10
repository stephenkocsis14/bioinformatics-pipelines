#!/usr/bin/env Rscript
# 03_seurat_qc.R — Seurat QC and filtering

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(patchwork)
})

cat("=== Seurat QC ===\n")
outdir <- file.path(cfg$OUTPUT_DIR, "03_seurat_qc")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read sample list
samples <- readLines(file.path(cfg$OUTPUT_DIR, "sample_list.txt"))
metadata <- read.delim(cfg$SAMPLE_SHEET, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$sample_id

# Load all samples
seurat_list <- list()
for (sid in samples) {
    cat(sprintf("Loading %s...\n", sid))
    data_dir <- file.path(cfg$OUTPUT_DIR, "01_cellranger", sid, "outs", "filtered_feature_bc_matrix")
    counts <- Read10X(data.dir = data_dir)
    obj <- CreateSeuratObject(counts = counts, project = sid, min.cells = 3, min.features = 200)
    obj$sample <- sid
    obj$group <- metadata[sid, "group"]
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-|^mt-")
    seurat_list[[sid]] <- obj
}

# Merge
merged <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = samples)
cat(sprintf("Before QC: %d cells, %d genes\n", ncol(merged), nrow(merged)))

# QC Plots (pre-filter)
pdf(file.path(outdir, "qc_violin_prefilter.pdf"), width = 16, height = 6)
p1 <- VlnPlot(merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
               group.by = "sample", pt.size = 0, ncol = 3)
print(p1)
dev.off()

pdf(file.path(outdir, "qc_scatter_prefilter.pdf"), width = 12, height = 5)
p2 <- FeatureScatter(merged, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "sample")
p3 <- FeatureScatter(merged, feature1 = "nCount_RNA", feature2 = "percent.mt", group.by = "sample")
print(p2 + p3)
dev.off()

# Filter
merged <- subset(merged,
    subset = nFeature_RNA >= cfg$SEURAT_MIN_FEATURES &
             nFeature_RNA <= cfg$SEURAT_MAX_FEATURES &
             percent.mt < cfg$SEURAT_MAX_MITO &
             nCount_RNA >= cfg$SEURAT_MIN_COUNTS)

cat(sprintf("After QC: %d cells, %d genes\n", ncol(merged), nrow(merged)))

# QC Plots (post-filter)
pdf(file.path(outdir, "qc_violin_postfilter.pdf"), width = 16, height = 6)
p4 <- VlnPlot(merged, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
               group.by = "sample", pt.size = 0, ncol = 3)
print(p4)
dev.off()

# Save
saveRDS(merged, file.path(outdir, "seurat_qc.rds"))

# Per-sample cell counts
cell_counts <- table(merged$sample)
write.table(as.data.frame(cell_counts), file.path(outdir, "cell_counts_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("sample", "n_cells"))

cat("=== Seurat QC Complete ===\n")
