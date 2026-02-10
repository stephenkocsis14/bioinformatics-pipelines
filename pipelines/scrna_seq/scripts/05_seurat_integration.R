#!/usr/bin/env Rscript
# 05_seurat_integration.R — DoubletFinder, normalization, and integration
#
# Workflow:
#   1. Load QC-filtered merged Seurat object
#   2. Split by sample
#   3. Per-sample: normalize, find variable features, scale, PCA, DoubletFinder
#   4. Remove predicted doublets
#   5. Re-merge filtered objects
#   6. Integration via CCA or RPCA (configurable)
#   7. Scale, PCA on integrated assay
#   8. Save integrated Seurat object

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(DoubletFinder)
    library(ggplot2)
    library(patchwork)
})

cat("=== Seurat Integration ===\n")
outdir <- file.path(cfg$OUTPUT_DIR, "05_seurat_integration")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ──────────────────────────────────────────────────────────────
norm_method     <- cfg$NORMALIZATION_METHOD %||% "LogNormalize"
scale_factor    <- as.numeric(cfg$NORMALIZATION_SCALE_FACTOR %||% 10000)
n_var_features  <- as.integer(cfg$N_VARIABLE_FEATURES %||% 2000)
int_method      <- cfg$INTEGRATION_METHOD %||% "CCA"
int_dims        <- as.integer(cfg$INTEGRATION_DIMS %||% 30)
int_k_anchor    <- as.integer(cfg$INTEGRATION_K_ANCHOR %||% 5)

cat(sprintf("Normalization: %s (scale factor=%g)\n", norm_method, scale_factor))
cat(sprintf("Variable features: %d\n", n_var_features))
cat(sprintf("Integration method: %s, dims=1:%d, k.anchor=%d\n", int_method, int_dims, int_k_anchor))

# ── Load QC-filtered Seurat object ──────────────────────────────────────────
qc_rds <- file.path(cfg$OUTPUT_DIR, "03_seurat_qc", "seurat_qc.rds")
if (!file.exists(qc_rds)) stop("QC Seurat object not found: ", qc_rds)
merged <- readRDS(qc_rds)
cat(sprintf("Loaded %d cells, %d genes from QC object\n", ncol(merged), nrow(merged)))

# ── Split by sample ────────────────────────────────────────────────────────
sample_list <- SplitObject(merged, split.by = "sample")
cat(sprintf("Split into %d samples\n", length(sample_list)))

# ── Per-sample: normalize, variable features, scale, PCA, DoubletFinder ───
doublet_stats <- data.frame(sample = character(), n_before = integer(),
                            n_doublets = integer(), n_after = integer(),
                            stringsAsFactors = FALSE)

for (sid in names(sample_list)) {
    cat(sprintf("\n--- Processing sample: %s ---\n", sid))
    obj <- sample_list[[sid]]
    n_before <- ncol(obj)

    # Normalize
    obj <- NormalizeData(obj, normalization.method = norm_method,
                         scale.factor = scale_factor, verbose = FALSE)
    obj <- FindVariableFeatures(obj, selection.method = "vst",
                                 nfeatures = n_var_features, verbose = FALSE)
    obj <- ScaleData(obj, verbose = FALSE)
    obj <- RunPCA(obj, npcs = int_dims, verbose = FALSE)

    # ── DoubletFinder ───────────────────────────────────────────────────────
    # Step 1: Parameter sweep to find optimal pK
    cat("  Running DoubletFinder parameter sweep...\n")
    sweep_res <- paramSweep(obj, PCs = 1:int_dims, sct = FALSE)
    sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
    pk_bc <- find.pK(sweep_stats)

    # Select pK with maximum BCmetric
    optimal_pK <- as.numeric(as.character(
        pk_bc$pK[which.max(pk_bc$BCmetric)]
    ))
    cat(sprintf("  Optimal pK: %g\n", optimal_pK))

    # Step 2: Estimate homotypic doublet proportion
    # Use preliminary clusters for homotypic adjustment
    obj <- FindNeighbors(obj, dims = 1:int_dims, verbose = FALSE)
    obj <- FindClusters(obj, resolution = 0.5, verbose = FALSE)

    annotations <- obj@meta.data$seurat_clusters
    homotypic_prop <- modelHomotypic(annotations)

    # Expected doublet rate based on 10x guidelines (~0.8% per 1000 cells)
    n_cells <- ncol(obj)
    expected_doublet_rate <- n_cells * 0.008 / 1000
    expected_doublet_rate <- min(expected_doublet_rate, 0.10)  # cap at 10%
    nExp_poi <- round(expected_doublet_rate * n_cells)
    nExp_poi_adj <- round(nExp_poi * (1 - homotypic_prop))

    cat(sprintf("  Expected doublet rate: %.3f, nExp_poi_adj: %d\n",
                expected_doublet_rate, nExp_poi_adj))

    # Step 3: Run DoubletFinder
    obj <- doubletFinder(obj, PCs = 1:int_dims, pN = 0.25, pK = optimal_pK,
                          nExp = nExp_poi_adj, reuse.pANN = FALSE, sct = FALSE)

    # Find the DoubletFinder classification column
    df_col <- grep("^DF\\.classifications", colnames(obj@meta.data), value = TRUE)
    if (length(df_col) == 0) stop("DoubletFinder classification column not found")
    df_col <- df_col[length(df_col)]  # use most recent

    n_doublets <- sum(obj@meta.data[[df_col]] == "Doublet")
    cat(sprintf("  Identified %d doublets out of %d cells\n", n_doublets, n_cells))

    # Plot doublets on UMAP
    obj <- RunUMAP(obj, dims = 1:int_dims, verbose = FALSE)
    pdf(file.path(outdir, paste0("doublets_", sid, ".pdf")), width = 10, height = 5)
    p <- DimPlot(obj, group.by = df_col, cols = c("Singlet" = "grey80", "Doublet" = "red"),
                 pt.size = 0.3) + ggtitle(paste0(sid, " — DoubletFinder"))
    print(p)
    dev.off()

    # Remove doublets
    obj <- subset(obj, cells = colnames(obj)[obj@meta.data[[df_col]] == "Singlet"])
    n_after <- ncol(obj)

    # Clean up DoubletFinder metadata columns
    pann_col <- grep("^pANN", colnames(obj@meta.data), value = TRUE)
    obj@meta.data <- obj@meta.data[, !colnames(obj@meta.data) %in% c(df_col, pann_col)]

    # Remove preliminary clusters and UMAP (will redo after integration)
    obj@meta.data$seurat_clusters <- NULL

    doublet_stats <- rbind(doublet_stats, data.frame(
        sample = sid, n_before = n_before,
        n_doublets = n_doublets, n_after = n_after
    ))

    sample_list[[sid]] <- obj
}

# Save doublet summary
write.table(doublet_stats, file.path(outdir, "doublet_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nDoublet removal summary:\n")
print(doublet_stats)

# ── Re-normalize after doublet removal ─────────────────────────────────────
cat("\nRe-normalizing after doublet removal...\n")
for (sid in names(sample_list)) {
    sample_list[[sid]] <- NormalizeData(sample_list[[sid]],
                                        normalization.method = norm_method,
                                        scale.factor = scale_factor, verbose = FALSE)
    sample_list[[sid]] <- FindVariableFeatures(sample_list[[sid]],
                                                selection.method = "vst",
                                                nfeatures = n_var_features, verbose = FALSE)
}

# ── Integration ─────────────────────────────────────────────────────────────
cat(sprintf("Finding integration anchors (%s)...\n", int_method))
reduction_method <- if (int_method == "RPCA") "rpca" else "cca"

# For RPCA, need to run PCA on each sample first
if (int_method == "RPCA") {
    for (sid in names(sample_list)) {
        sample_list[[sid]] <- ScaleData(sample_list[[sid]], verbose = FALSE)
        sample_list[[sid]] <- RunPCA(sample_list[[sid]], npcs = int_dims, verbose = FALSE)
    }
}

anchors <- FindIntegrationAnchors(
    object.list = sample_list,
    anchor.features = n_var_features,
    reduction = reduction_method,
    dims = 1:int_dims,
    k.anchor = int_k_anchor,
    verbose = TRUE
)

cat("Integrating data...\n")
integrated <- IntegrateData(anchorset = anchors, dims = 1:int_dims, verbose = TRUE)

# ── Post-integration scaling and PCA ───────────────────────────────────────
DefaultAssay(integrated) <- "integrated"
integrated <- ScaleData(integrated, verbose = FALSE)
integrated <- RunPCA(integrated, npcs = int_dims, verbose = FALSE)

# PCA elbow plot
pdf(file.path(outdir, "pca_elbow.pdf"), width = 8, height = 5)
print(ElbowPlot(integrated, ndims = int_dims) + ggtitle("PCA Elbow Plot (Integrated)"))
dev.off()

# Summary
total_before <- sum(doublet_stats$n_before)
total_after <- sum(doublet_stats$n_after)
cat(sprintf("\nIntegrated object: %d cells, %d genes\n", ncol(integrated), nrow(integrated)))
cat(sprintf("Total doublets removed: %d (%.1f%%)\n",
            total_before - total_after,
            100 * (total_before - total_after) / total_before))

# Save
saveRDS(integrated, file.path(outdir, "seurat_integrated.rds"))
cat("=== Seurat Integration Complete ===\n")
