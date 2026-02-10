#!/usr/bin/env Rscript
# 12_trajectory_monocle3.R — Monocle3 trajectory / pseudotime analysis
#
# Workflow:
#   1. Load annotated Seurat object
#   2. Convert to Monocle3 cell_data_set (CDS)
#   3. Preprocess, reduce dimensions, cluster cells
#   4. Learn graph and order cells in pseudotime
#   5. Generate trajectory plots colored by cell type, pseudotime, group
#   6. Save pseudotime values and CDS object
#
# Usage: Rscript 12_trajectory_monocle3.R [config_path]

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(SeuratWrappers)
    library(monocle3)
    library(ggplot2)
    library(patchwork)
    library(dplyr)
})

cat("=== Monocle3 Trajectory Analysis ===\n")

# ── Setup ─────────────────────────────────────────────────────────────────────
outdir <- file.path(cfg$OUTPUT_DIR, "12_trajectory_monocle3")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
cell_type_col   <- cfg$DE_CELL_TYPE_COLUMN %||% "cell_type"
reduction       <- cfg$MONOCLE3_REDUCTION %||% "UMAP"
point_size      <- as.numeric(cfg$UMAP_POINT_SIZE %||% 0.5)

cat(sprintf("Reduction method: %s\n", reduction))
cat(sprintf("Cell type column: %s\n", cell_type_col))

# ── Load annotated Seurat object ─────────────────────────────────────────────
input_rds <- file.path(cfg$OUTPUT_DIR, "09_celltype_annotation", "seurat_annotated.rds")
if (!file.exists(input_rds)) stop("Annotated Seurat object not found: ", input_rds)
sobj <- readRDS(input_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

# ── Convert Seurat to Monocle3 CDS ──────────────────────────────────────────
cat("Converting Seurat object to Monocle3 CDS...\n")
cds <- as.cell_data_set(sobj)

# Transfer Seurat UMAP embeddings to CDS for consistent visualization
if ("umap" %in% names(sobj@reductions)) {
    umap_coords <- Embeddings(sobj, "umap")
    reducedDims(cds)[["UMAP"]] <- umap_coords
    cat("Transferred Seurat UMAP embeddings to CDS\n")
}

# Transfer PCA embeddings
if ("pca" %in% names(sobj@reductions)) {
    pca_coords <- Embeddings(sobj, "pca")
    reducedDims(cds)[["PCA"]] <- pca_coords
    cat("Transferred Seurat PCA embeddings to CDS\n")
}

# ── Cluster cells in Monocle3 ───────────────────────────────────────────────
cat("Clustering cells...\n")
cds <- cluster_cells(cds, reduction_method = reduction)

# ── Learn trajectory graph ───────────────────────────────────────────────────
cat("Learning trajectory graph...\n")
cds <- learn_graph(cds, use_partition = TRUE, verbose = TRUE)

# ── Order cells in pseudotime ────────────────────────────────────────────────
# Automatically select root: use the partition node closest to the most
# primitive/stem-like cell type, or let the user pick interactively.
# Here we select the node in the principal graph closest to the
# earliest/most abundant cell type as root.
cat("Ordering cells in pseudotime...\n")

# Strategy: select root as the node closest to cells in the largest cluster
# (or the first cell type alphabetically as a heuristic).
# Users can re-run with a specific root node if needed.
get_earliest_principal_node <- function(cds, cell_type_col) {
    cell_ids <- colnames(cds)
    # Get cell type info
    ct_table <- table(colData(cds)[[cell_type_col]])
    # Use the most abundant cell type as proxy for root
    root_ct <- names(which.max(ct_table))
    cat(sprintf("  Selecting root from most abundant cell type: %s (%d cells)\n",
                root_ct, max(ct_table)))

    root_cells <- cell_ids[colData(cds)[[cell_type_col]] == root_ct]
    closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
    root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
        as.numeric(names(which.max(table(closest_vertex[root_cells, ]))))
    ]
    return(root_pr_nodes)
}

root_node <- tryCatch(
    get_earliest_principal_node(cds, cell_type_col),
    error = function(e) {
        cat(sprintf("  Auto-root selection failed: %s\n", conditionMessage(e)))
        cat("  Falling back to first principal node\n")
        igraph::V(principal_graph(cds)[["UMAP"]])$name[1]
    }
)

cds <- order_cells(cds, root_pr_nodes = root_node)

# ── Extract pseudotime values ────────────────────────────────────────────────
pseudotime_vals <- pseudotime(cds)
pt_df <- data.frame(
    cell = names(pseudotime_vals),
    pseudotime = pseudotime_vals,
    stringsAsFactors = FALSE
)
# Merge with cell metadata
pt_df <- merge(pt_df, as.data.frame(colData(cds)), by.x = "cell", by.y = 0)
write.table(pt_df, file.path(outdir, "pseudotime_values.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Pseudotime range: %.3f to %.3f\n", min(pt_df$pseudotime, na.rm = TRUE),
            max(pt_df$pseudotime[is.finite(pt_df$pseudotime)], na.rm = TRUE)))

# ── Trajectory plots ────────────────────────────────────────────────────────
cat("Generating trajectory plots...\n")

# Plot 1: Colored by cell type
pdf(file.path(outdir, "trajectory_celltype.pdf"), width = 10, height = 8)
p1 <- plot_cells(cds,
                  color_cells_by = cell_type_col,
                  label_groups_by_cluster = TRUE,
                  label_leaves = FALSE,
                  label_branch_points = TRUE,
                  cell_size = point_size,
                  group_label_size = 3) +
    ggtitle("Trajectory — Cell Type") +
    theme(legend.position = "right")
print(p1)
dev.off()

# Plot 2: Colored by pseudotime
pdf(file.path(outdir, "trajectory_pseudotime.pdf"), width = 10, height = 8)
p2 <- plot_cells(cds,
                  color_cells_by = "pseudotime",
                  label_groups_by_cluster = FALSE,
                  label_leaves = FALSE,
                  label_branch_points = FALSE,
                  cell_size = point_size) +
    scale_color_viridis_c() +
    ggtitle("Trajectory — Pseudotime")
print(p2)
dev.off()

# Plot 3: Colored by group
pdf(file.path(outdir, "trajectory_group.pdf"), width = 10, height = 8)
p3 <- plot_cells(cds,
                  color_cells_by = "group",
                  label_groups_by_cluster = FALSE,
                  label_leaves = FALSE,
                  label_branch_points = FALSE,
                  cell_size = point_size) +
    ggtitle("Trajectory — Group")
print(p3)
dev.off()

# Plot 4: Colored by sample
pdf(file.path(outdir, "trajectory_sample.pdf"), width = 10, height = 8)
p4 <- plot_cells(cds,
                  color_cells_by = "sample",
                  label_groups_by_cluster = FALSE,
                  label_leaves = FALSE,
                  label_branch_points = FALSE,
                  cell_size = point_size) +
    ggtitle("Trajectory — Sample")
print(p4)
dev.off()

# Plot 5: Combined panel
pdf(file.path(outdir, "trajectory_combined.pdf"), width = 18, height = 8)
print(p1 + p2 + p3 + plot_layout(ncol = 3))
dev.off()

# ── Pseudotime density per cell type ────────────────────────────────────────
pdf(file.path(outdir, "pseudotime_density.pdf"), width = 10, height = 6)
pt_plot_df <- pt_df[is.finite(pt_df$pseudotime), ]
p5 <- ggplot(pt_plot_df, aes(x = pseudotime, fill = .data[[cell_type_col]])) +
    geom_density(alpha = 0.5) +
    labs(title = "Pseudotime Density by Cell Type",
         x = "Pseudotime", y = "Density") +
    theme_classic() +
    theme(legend.position = "right")
print(p5)
dev.off()

# ── Pseudotime density per group ────────────────────────────────────────────
pdf(file.path(outdir, "pseudotime_density_group.pdf"), width = 10, height = 6)
p6 <- ggplot(pt_plot_df, aes(x = pseudotime, fill = group)) +
    geom_density(alpha = 0.5) +
    labs(title = "Pseudotime Density by Group",
         x = "Pseudotime", y = "Density") +
    theme_classic() +
    theme(legend.position = "right")
print(p6)
dev.off()

# ── Pseudotime boxplot per cell type ────────────────────────────────────────
pdf(file.path(outdir, "pseudotime_boxplot.pdf"), width = 12, height = 6)
p7 <- ggplot(pt_plot_df, aes(x = reorder(.data[[cell_type_col]], pseudotime, FUN = median),
                               y = pseudotime, fill = .data[[cell_type_col]])) +
    geom_boxplot(outlier.size = 0.3) +
    labs(title = "Pseudotime by Cell Type", x = "Cell Type", y = "Pseudotime") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
print(p7)
dev.off()

# ── Save CDS object ─────────────────────────────────────────────────────────
saveRDS(cds, file.path(outdir, "monocle3_cds.rds"))
cat(sprintf("CDS object saved: %d cells\n", ncol(cds)))

# ── Also add pseudotime to Seurat object and save ────────────────────────────
sobj$pseudotime <- pseudotime_vals[colnames(sobj)]
saveRDS(sobj, file.path(outdir, "seurat_with_pseudotime.rds"))

cat("\n=== Monocle3 Trajectory Analysis Complete ===\n")
