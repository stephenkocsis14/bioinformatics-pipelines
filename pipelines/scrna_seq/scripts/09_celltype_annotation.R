#!/usr/bin/env Rscript
# 09_celltype_annotation.R — Cell type annotation using scType
#
# Workflow:
#   1. Load clustered Seurat object
#   2. Load scType database (built-in or custom)
#   3. Score each cluster for cell type signatures
#   4. Assign cell types to clusters
#   5. Generate annotated UMAP plots
#   6. Save cell type assignments and updated Seurat object

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(patchwork)
    library(HGNChelper)
    library(dplyr)
})

cat("=== Cell Type Annotation (scType) ===\n")
outdir <- file.path(cfg$OUTPUT_DIR, "09_celltype_annotation")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ──────────────────────────────────────────────────────────────
tissue_type <- cfg$SCTYPE_TISSUE %||% "Immune system"
custom_db_path <- cfg$SCTYPE_DB %||% ""
umap_point_size <- as.numeric(cfg$UMAP_POINT_SIZE %||% 0.5)

cat(sprintf("Tissue type: %s\n", tissue_type))
if (nchar(custom_db_path) > 0) {
    cat(sprintf("Custom scType DB: %s\n", custom_db_path))
}

# ── Load scType functions ──────────────────────────────────────────────────
# Source scType functions from GitHub
sctype_gene_sets_url <- "https://raw.githubusercontent.com/IasOTECh/scType/master/R/gene_sets_prepare.R"
sctype_score_url <- "https://raw.githubusercontent.com/IasTOTECh/scType/master/R/sctype_score_.R"

tryCatch({
    source(sctype_gene_sets_url)
    source(sctype_score_url)
    cat("Loaded scType functions from GitHub\n")
}, error = function(e) {
    cat(sprintf("Warning: Could not load scType from GitHub: %s\n", e$message))
    cat("Attempting to load local scType functions...\n")
    # Fall back to local copies if available
    local_gs <- file.path(script_dir, "..", "..", "..", "lib", "sctype_gene_sets_prepare.R")
    local_sc <- file.path(script_dir, "..", "..", "..", "lib", "sctype_score.R")
    if (file.exists(local_gs) && file.exists(local_sc)) {
        source(local_gs)
        source(local_sc)
        cat("Loaded local scType functions\n")
    } else {
        stop("scType functions not available locally or from GitHub")
    }
})

# ── Load clustered Seurat object ───────────────────────────────────────────
clust_rds <- file.path(cfg$OUTPUT_DIR, "07_seurat_clustering", "seurat_clustered.rds")
if (!file.exists(clust_rds)) stop("Clustered Seurat object not found: ", clust_rds)
sobj <- readRDS(clust_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

# Ensure we have cluster identities
if (!"seurat_clusters" %in% colnames(sobj@meta.data)) {
    stop("seurat_clusters not found in metadata. Run clustering first.")
}
Idents(sobj) <- "seurat_clusters"
n_clusters <- length(unique(Idents(sobj)))
cat(sprintf("Number of clusters: %d\n", n_clusters))

# ── Prepare gene sets ──────────────────────────────────────────────────────
cat("Preparing gene sets...\n")
if (nchar(custom_db_path) > 0 && file.exists(custom_db_path)) {
    db_path <- custom_db_path
    cat("Using custom scType database\n")
} else {
    db_path <- "https://raw.githubusercontent.com/IasTOTECh/scType/master/data/ScTypeDB_full.xlsx"
    cat("Using default scType database\n")
}

gs_list <- gene_sets_prepare(db_path, tissue_type)

if (length(gs_list$gs_positive) == 0) {
    cat(sprintf("Warning: No gene sets found for tissue type '%s'\n", tissue_type))
    cat("Available tissue types in the database should be checked.\n")
    cat("Proceeding with empty annotations.\n")
}

# ── Switch to RNA assay for scoring ─────────────────────────────────────────
DefaultAssay(sobj) <- "RNA"

# Ensure data is scaled for scoring
# Use variable features from the integrated assay if available
if ("integrated" %in% Assays(sobj)) {
    var_features <- VariableFeatures(sobj, assay = "integrated")
    if (length(var_features) > 0) {
        sobj <- ScaleData(sobj, features = var_features, verbose = FALSE)
    } else {
        sobj <- NormalizeData(sobj, verbose = FALSE)
        sobj <- FindVariableFeatures(sobj, verbose = FALSE)
        sobj <- ScaleData(sobj, verbose = FALSE)
    }
} else {
    sobj <- NormalizeData(sobj, verbose = FALSE)
    sobj <- FindVariableFeatures(sobj, verbose = FALSE)
    sobj <- ScaleData(sobj, verbose = FALSE)
}

# ── Run scType scoring ─────────────────────────────────────────────────────
cat("Scoring cell types...\n")
es_max <- sctype_score(
    scRNAseqData = GetAssayData(sobj, layer = "scale.data"),
    scaled = TRUE,
    gs = gs_list$gs_positive,
    gs2 = gs_list$gs_negative
)

# ── Assign cell types per cluster ───────────────────────────────────────────
cat("Assigning cell types to clusters...\n")
cluster_ids <- Idents(sobj)
cluster_levels <- sort(unique(as.character(cluster_ids)))

# Aggregate scores per cluster
cl_results <- do.call("rbind", lapply(cluster_levels, function(cl) {
    cells_in_cl <- names(cluster_ids[cluster_ids == cl])
    es_cl <- sort(rowSums(es_max[, cells_in_cl, drop = FALSE]), decreasing = TRUE)

    data.frame(
        cluster = cl,
        cell_type = names(es_cl)[1],
        score = es_cl[1],
        n_cells = length(cells_in_cl),
        stringsAsFactors = FALSE
    )
}))

# Handle low-confidence assignments
# If the top score is negative, label as "Unknown"
cl_results$cell_type[cl_results$score < 0] <- "Unknown"

cat("\nCell type assignments:\n")
print(cl_results)

# ── Add cell type labels to Seurat object ───────────────────────────────────
cell_type_map <- setNames(cl_results$cell_type, cl_results$cluster)
sobj$cell_type <- as.character(cell_type_map[as.character(Idents(sobj))])

# Also store the scType score per cell for reference
sobj$cell_type_score <- NA_real_
for (cl in cluster_levels) {
    cells_in_cl <- names(cluster_ids[cluster_ids == cl])
    sobj$cell_type_score[cells_in_cl] <- cl_results$score[cl_results$cluster == cl]
}

# ── Save cell type assignments ──────────────────────────────────────────────
write.table(cl_results, file.path(outdir, "cluster_celltype_assignments.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Per-cell assignments
cell_annot <- data.frame(
    cell_barcode = colnames(sobj),
    sample = sobj$sample,
    cluster = as.character(Idents(sobj)),
    cell_type = sobj$cell_type,
    cell_type_score = sobj$cell_type_score,
    stringsAsFactors = FALSE
)
write.table(cell_annot, file.path(outdir, "cell_type_assignments.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ── Cell type composition summary ──────────────────────────────────────────
comp_table <- as.data.frame(table(sobj$cell_type, sobj$sample))
colnames(comp_table) <- c("cell_type", "sample", "n_cells")
write.table(comp_table, file.path(outdir, "celltype_composition.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ── Visualization ──────────────────────────────────────────────────────────

# UMAP colored by cell type
pdf(file.path(outdir, "umap_celltype.pdf"), width = 10, height = 8)
p1 <- DimPlot(sobj, reduction = "umap", group.by = "cell_type",
              pt.size = umap_point_size, label = TRUE, label.size = 3.5,
              repel = TRUE) +
    ggtitle("UMAP — Cell Type (scType)") +
    theme(legend.position = "right")
print(p1)
dev.off()

# UMAP: clusters with cell type labels
pdf(file.path(outdir, "umap_clusters_labeled.pdf"), width = 10, height = 8)
p2 <- DimPlot(sobj, reduction = "umap", group.by = "seurat_clusters",
              pt.size = umap_point_size, label = TRUE, label.size = 4) +
    ggtitle("UMAP — Clusters") +
    theme(legend.position = "right")
print(p2)
dev.off()

# Side-by-side: clusters vs cell types
pdf(file.path(outdir, "umap_clusters_vs_celltype.pdf"), width = 18, height = 7)
p3 <- DimPlot(sobj, reduction = "umap", group.by = "seurat_clusters",
              pt.size = umap_point_size, label = TRUE) +
    ggtitle("Clusters") + NoLegend()
p4 <- DimPlot(sobj, reduction = "umap", group.by = "cell_type",
              pt.size = umap_point_size, label = TRUE, repel = TRUE) +
    ggtitle("Cell Types (scType)") + NoLegend()
print(p3 + p4)
dev.off()

# UMAP split by group
pdf(file.path(outdir, "umap_celltype_by_group.pdf"), width = 16, height = 7)
p5 <- DimPlot(sobj, reduction = "umap", group.by = "cell_type",
              split.by = "group", pt.size = umap_point_size,
              label = TRUE, label.size = 3, repel = TRUE) +
    ggtitle("Cell Types by Group")
print(p5)
dev.off()

# Cell type proportion bar plot
pdf(file.path(outdir, "celltype_proportions.pdf"), width = 10, height = 6)
prop_data <- sobj@meta.data %>%
    group_by(sample, cell_type) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(sample) %>%
    mutate(proportion = n / sum(n))

p6 <- ggplot(prop_data, aes(x = sample, y = proportion, fill = cell_type)) +
    geom_bar(stat = "identity", position = "stack") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Sample", y = "Proportion", fill = "Cell Type",
         title = "Cell Type Proportions per Sample") +
    scale_y_continuous(labels = scales::percent_format())
print(p6)
dev.off()

# Heatmap of scType scores per cluster
pdf(file.path(outdir, "sctype_score_heatmap.pdf"), width = 12, height = 8)
tryCatch({
    # Build score matrix: cell types x clusters
    score_matrix <- matrix(0, nrow = nrow(es_max), ncol = length(cluster_levels))
    rownames(score_matrix) <- rownames(es_max)
    colnames(score_matrix) <- cluster_levels

    for (cl in cluster_levels) {
        cells_in_cl <- names(cluster_ids[cluster_ids == cl])
        if (length(cells_in_cl) > 0) {
            score_matrix[, cl] <- rowMeans(es_max[, cells_in_cl, drop = FALSE])
        }
    }

    # Simple heatmap using base R
    heatmap(score_matrix, scale = "none",
            col = colorRampPalette(c("navy", "white", "firebrick"))(100),
            margins = c(8, 20),
            main = "scType Scores per Cluster",
            xlab = "Cluster", ylab = "Cell Type")
}, error = function(e) {
    cat(sprintf("Warning: Score heatmap failed: %s\n", e$message))
})
dev.off()

# ── Summary ─────────────────────────────────────────────────────────────────
cat("\n--- Annotation Summary ---\n")
cat(sprintf("Total cells: %d\n", ncol(sobj)))
cat(sprintf("Total clusters: %d\n", n_clusters))
cat(sprintf("Unique cell types: %d\n", length(unique(sobj$cell_type))))
cat("\nCell type counts:\n")
print(sort(table(sobj$cell_type), decreasing = TRUE))

# ── Save ────────────────────────────────────────────────────────────────────
saveRDS(sobj, file.path(outdir, "seurat_annotated.rds"))
cat("\n=== Cell Type Annotation Complete ===\n")
