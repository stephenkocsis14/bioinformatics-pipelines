#!/usr/bin/env Rscript
# 07_seurat_clustering.R — UMAP, tSNE, and multi-resolution clustering
#
# Workflow:
#   1. Load integrated Seurat object
#   2. Run UMAP and tSNE on integrated PCA
#   3. FindNeighbors
#   4. FindClusters at multiple resolutions
#   5. Generate DimPlots for each resolution
#   6. Clustree visualization for resolution selection
#   7. Save clustered Seurat object

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(patchwork)
    library(clustree)
})

cat("=== Seurat Clustering ===\n")
outdir <- file.path(cfg$OUTPUT_DIR, "07_seurat_clustering")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ──────────────────────────────────────────────────────────────
clustering_dims <- as.integer(cfg$CLUSTERING_DIMS %||% 30)
resolutions_str <- cfg$CLUSTER_RESOLUTIONS %||% "0.2,0.4,0.6,0.8,1.0"
resolutions <- as.numeric(unlist(strsplit(resolutions_str, ",")))
umap_point_size <- as.numeric(cfg$UMAP_POINT_SIZE %||% 0.5)

cat(sprintf("Clustering dims: 1:%d\n", clustering_dims))
cat(sprintf("Resolutions: %s\n", paste(resolutions, collapse = ", ")))

# ── Load integrated Seurat object ──────────────────────────────────────────
int_rds <- file.path(cfg$OUTPUT_DIR, "05_seurat_integration", "seurat_integrated.rds")
if (!file.exists(int_rds)) stop("Integrated Seurat object not found: ", int_rds)
sobj <- readRDS(int_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

DefaultAssay(sobj) <- "integrated"

# ── UMAP ────────────────────────────────────────────────────────────────────
cat("Running UMAP...\n")
sobj <- RunUMAP(sobj, dims = 1:clustering_dims, reduction = "pca",
                reduction.name = "umap", verbose = FALSE)

# ── tSNE ────────────────────────────────────────────────────────────────────
cat("Running tSNE...\n")
sobj <- RunTSNE(sobj, dims = 1:clustering_dims, reduction = "pca",
                reduction.name = "tsne", verbose = FALSE)

# ── DimPlots by sample and group ────────────────────────────────────────────
cat("Generating sample/group DimPlots...\n")

pdf(file.path(outdir, "umap_sample_group.pdf"), width = 14, height = 6)
p1 <- DimPlot(sobj, reduction = "umap", group.by = "sample", pt.size = umap_point_size) +
    ggtitle("UMAP — Sample")
p2 <- DimPlot(sobj, reduction = "umap", group.by = "group", pt.size = umap_point_size) +
    ggtitle("UMAP — Group")
print(p1 + p2)
dev.off()

pdf(file.path(outdir, "tsne_sample_group.pdf"), width = 14, height = 6)
p3 <- DimPlot(sobj, reduction = "tsne", group.by = "sample", pt.size = umap_point_size) +
    ggtitle("tSNE — Sample")
p4 <- DimPlot(sobj, reduction = "tsne", group.by = "group", pt.size = umap_point_size) +
    ggtitle("tSNE — Group")
print(p3 + p4)
dev.off()

# ── FindNeighbors ───────────────────────────────────────────────────────────
cat("Finding neighbors...\n")
sobj <- FindNeighbors(sobj, dims = 1:clustering_dims, reduction = "pca", verbose = FALSE)

# ── FindClusters at multiple resolutions ────────────────────────────────────
cat("Clustering at multiple resolutions...\n")
for (res in resolutions) {
    cat(sprintf("  Resolution: %g\n", res))
    sobj <- FindClusters(sobj, resolution = res, verbose = FALSE)
    # Seurat stores result as "integrated_snn_res.{res}"
}

# ── Cluster summary table ──────────────────────────────────────────────────
cluster_summary <- data.frame(resolution = numeric(), n_clusters = integer(),
                               stringsAsFactors = FALSE)
for (res in resolutions) {
    col_name <- paste0("integrated_snn_res.", res)
    if (col_name %in% colnames(sobj@meta.data)) {
        n_clust <- length(unique(sobj@meta.data[[col_name]]))
        cluster_summary <- rbind(cluster_summary, data.frame(resolution = res, n_clusters = n_clust))
    }
}
write.table(cluster_summary, file.path(outdir, "cluster_resolution_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nCluster resolution summary:\n")
print(cluster_summary)

# ── UMAP plots per resolution ──────────────────────────────────────────────
cat("\nGenerating per-resolution DimPlots...\n")
for (res in resolutions) {
    col_name <- paste0("integrated_snn_res.", res)
    if (!col_name %in% colnames(sobj@meta.data)) next

    res_label <- gsub("\\.", "_", as.character(res))
    n_clust <- length(unique(sobj@meta.data[[col_name]]))

    # UMAP
    pdf(file.path(outdir, paste0("umap_res_", res_label, ".pdf")), width = 8, height = 7)
    p <- DimPlot(sobj, reduction = "umap", group.by = col_name,
                 pt.size = umap_point_size, label = TRUE, label.size = 4) +
        ggtitle(sprintf("UMAP — Resolution %g (%d clusters)", res, n_clust)) +
        theme(legend.position = "right")
    print(p)
    dev.off()

    # tSNE
    pdf(file.path(outdir, paste0("tsne_res_", res_label, ".pdf")), width = 8, height = 7)
    p <- DimPlot(sobj, reduction = "tsne", group.by = col_name,
                 pt.size = umap_point_size, label = TRUE, label.size = 4) +
        ggtitle(sprintf("tSNE — Resolution %g (%d clusters)", res, n_clust)) +
        theme(legend.position = "right")
    print(p)
    dev.off()
}

# ── UMAP split by sample at middle resolution ──────────────────────────────
mid_res <- resolutions[ceiling(length(resolutions) / 2)]
mid_col <- paste0("integrated_snn_res.", mid_res)
if (mid_col %in% colnames(sobj@meta.data)) {
    Idents(sobj) <- mid_col
    n_samples <- length(unique(sobj$sample))
    pdf(file.path(outdir, "umap_split_by_sample.pdf"), width = 7 * n_samples, height = 6)
    p <- DimPlot(sobj, reduction = "umap", split.by = "sample",
                 pt.size = umap_point_size, label = TRUE, label.size = 3) +
        ggtitle(sprintf("UMAP — Resolution %g, split by sample", mid_res))
    print(p)
    dev.off()
}

# ── Clustree ────────────────────────────────────────────────────────────────
cat("Generating clustree plot...\n")
pdf(file.path(outdir, "clustree.pdf"), width = 12, height = 10)
tryCatch({
    p <- clustree(sobj, prefix = "integrated_snn_res.") +
        ggtitle("Cluster Resolution Tree")
    print(p)
}, error = function(e) {
    cat(sprintf("  Warning: clustree failed: %s\n", e$message))
})
dev.off()

# ── Set default identity to middle resolution ──────────────────────────────
if (mid_col %in% colnames(sobj@meta.data)) {
    sobj$seurat_clusters <- sobj@meta.data[[mid_col]]
    Idents(sobj) <- "seurat_clusters"
    cat(sprintf("Default identity set to resolution %g (%d clusters)\n",
                mid_res, length(unique(Idents(sobj)))))
}

# ── Save ────────────────────────────────────────────────────────────────────
saveRDS(sobj, file.path(outdir, "seurat_clustered.rds"))
cat("=== Seurat Clustering Complete ===\n")
