#!/usr/bin/env Rscript
# 11_de_findmarkers.R — Seurat FindAllMarkers + FindMarkers per cell type
#
# Workflow:
#   1. Load annotated Seurat object
#   2. FindAllMarkers for cluster-level markers
#   3. FindMarkers for each cell type comparing groups (treatment vs control)
#   4. Generate heatmap of top markers per cluster
#   5. Save marker tables
#
# Usage: Rscript 11_de_findmarkers.R [config_path]

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(dplyr)
    library(pheatmap)
})

cat("=== FindMarkers Differential Expression ===\n")

# ── Setup ─────────────────────────────────────────────────────────────────────
outdir <- file.path(cfg$OUTPUT_DIR, "11_de_findmarkers")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
min_pct         <- as.numeric(cfg$FM_MIN_PCT %||% 0.25)
logfc_threshold <- as.numeric(cfg$FM_LOGFC_THRESHOLD %||% 0.25)
test_use        <- cfg$FM_TEST %||% "wilcox"
cell_type_col   <- cfg$DE_CELL_TYPE_COLUMN %||% "cell_type"
numerator       <- cfg$DE_CONTRAST_NUMERATOR %||% "treatment"
denominator     <- cfg$DE_CONTRAST_DENOMINATOR %||% "control"
padj_cutoff     <- as.numeric(cfg$DE_PADJ_CUTOFF %||% 0.05)

cat(sprintf("Test: %s, min.pct=%g, logfc.threshold=%g\n", test_use, min_pct, logfc_threshold))
cat(sprintf("Cell type column: %s\n", cell_type_col))
cat(sprintf("Group contrast: %s vs %s\n", numerator, denominator))

# ── Load annotated Seurat object ─────────────────────────────────────────────
input_rds <- file.path(cfg$OUTPUT_DIR, "09_celltype_annotation", "seurat_annotated.rds")
if (!file.exists(input_rds)) stop("Annotated Seurat object not found: ", input_rds)
sobj <- readRDS(input_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

# Ensure RNA assay is active for marker detection
DefaultAssay(sobj) <- "RNA"

# ═══════════════════════════════════════════════════════════════════════════════
# Part 1: FindAllMarkers — Cluster-level markers
# ═══════════════════════════════════════════════════════════════════════════════
cat("\n--- FindAllMarkers (cluster markers) ---\n")

# Set cell type as identity for FindAllMarkers
Idents(sobj) <- cell_type_col

all_markers <- FindAllMarkers(sobj,
                               only.pos = FALSE,
                               min.pct = min_pct,
                               logfc.threshold = logfc_threshold,
                               test.use = test_use,
                               verbose = TRUE)

cat(sprintf("Total markers found: %d\n", nrow(all_markers)))
cat(sprintf("Significant markers (p_val_adj < %g): %d\n", padj_cutoff,
            sum(all_markers$p_val_adj < padj_cutoff, na.rm = TRUE)))

# Save full marker table
write.table(all_markers, file.path(outdir, "all_markers.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ── Top markers per cluster ──────────────────────────────────────────────────
top_markers <- all_markers %>%
    filter(p_val_adj < padj_cutoff) %>%
    group_by(cluster) %>%
    arrange(p_val_adj) %>%
    slice_head(n = 10) %>%
    ungroup()

write.table(top_markers, file.path(outdir, "top10_markers_per_cluster.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("Top 10 markers saved for %d clusters\n", length(unique(top_markers$cluster))))

# ── Heatmap of top markers ───────────────────────────────────────────────────
cat("Generating marker heatmap...\n")
top5_per_cluster <- all_markers %>%
    filter(p_val_adj < padj_cutoff) %>%
    group_by(cluster) %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = 5) %>%
    ungroup()

if (nrow(top5_per_cluster) > 0) {
    # Scale data for heatmap genes if not already scaled
    genes_to_plot <- unique(top5_per_cluster$gene)
    genes_to_plot <- genes_to_plot[genes_to_plot %in% rownames(sobj)]

    if (length(genes_to_plot) > 0) {
        # Downsample cells for heatmap (max 100 per cluster)
        cells_ds <- c()
        for (ct in unique(Idents(sobj))) {
            ct_cells <- WhichCells(sobj, idents = ct)
            n_sample <- min(100, length(ct_cells))
            cells_ds <- c(cells_ds, sample(ct_cells, n_sample))
        }

        sobj_ds <- subset(sobj, cells = cells_ds)
        sobj_ds <- ScaleData(sobj_ds, features = genes_to_plot, verbose = FALSE)

        pdf(file.path(outdir, "heatmap_top_markers.pdf"), width = 14, height = max(8, length(genes_to_plot) * 0.25))
        print(DoHeatmap(sobj_ds, features = genes_to_plot, group.by = cell_type_col,
                         size = 3, angle = 45) +
                  theme(axis.text.y = element_text(size = 6)) +
                  ggtitle("Top 5 Markers per Cell Type"))
        dev.off()
    }
}

# ── Dot plot of top markers ──────────────────────────────────────────────────
top3_per_cluster <- all_markers %>%
    filter(p_val_adj < padj_cutoff) %>%
    group_by(cluster) %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = 3) %>%
    ungroup()

if (nrow(top3_per_cluster) > 0) {
    genes_dot <- unique(top3_per_cluster$gene)
    genes_dot <- genes_dot[genes_dot %in% rownames(sobj)]

    if (length(genes_dot) > 0) {
        pdf(file.path(outdir, "dotplot_top_markers.pdf"),
            width = max(8, length(genes_dot) * 0.4), height = max(6, length(unique(Idents(sobj))) * 0.5))
        print(DotPlot(sobj, features = genes_dot, group.by = cell_type_col) +
                  RotatedAxis() +
                  ggtitle("Top 3 Markers per Cell Type"))
        dev.off()
    }
}

# ═══════════════════════════════════════════════════════════════════════════════
# Part 2: FindMarkers — Group comparisons within each cell type
# ═══════════════════════════════════════════════════════════════════════════════
cat("\n--- FindMarkers (group comparisons per cell type) ---\n")

cell_types <- sort(unique(sobj@meta.data[[cell_type_col]]))
group_markers_dir <- file.path(outdir, "group_comparisons")
dir.create(group_markers_dir, recursive = TRUE, showWarnings = FALSE)

group_summary <- data.frame(cell_type = character(), n_cells_num = integer(),
                             n_cells_den = integer(), n_de_genes = integer(),
                             n_up = integer(), n_down = integer(),
                             stringsAsFactors = FALSE)

for (ct in cell_types) {
    cat(sprintf("\n  Cell type: %s\n", ct))

    # Subset to this cell type
    cells_ct <- colnames(sobj)[sobj@meta.data[[cell_type_col]] == ct]
    sobj_ct <- subset(sobj, cells = cells_ct)

    # Check that both groups are present
    group_counts <- table(sobj_ct$group)
    n_num <- ifelse(numerator %in% names(group_counts), group_counts[[numerator]], 0)
    n_den <- ifelse(denominator %in% names(group_counts), group_counts[[denominator]], 0)

    if (n_num < 3 || n_den < 3) {
        cat(sprintf("    SKIPPING: too few cells (%s=%d, %s=%d)\n",
                    numerator, n_num, denominator, n_den))
        next
    }

    # Set group as identity
    Idents(sobj_ct) <- "group"

    tryCatch({
        de_result <- FindMarkers(sobj_ct,
                                  ident.1 = numerator,
                                  ident.2 = denominator,
                                  min.pct = min_pct,
                                  logfc.threshold = logfc_threshold,
                                  test.use = test_use,
                                  verbose = FALSE)

        de_result$gene <- rownames(de_result)
        de_result$cell_type <- ct

        # Count significant
        sig <- de_result[de_result$p_val_adj < padj_cutoff, ]
        n_up <- sum(sig$avg_log2FC > 0)
        n_down <- sum(sig$avg_log2FC < 0)

        cat(sprintf("    DE genes: %d (up=%d, down=%d)\n", nrow(sig), n_up, n_down))

        # Save per cell type
        ct_safe <- gsub("[^A-Za-z0-9_.-]", "_", ct)
        write.table(de_result, file.path(group_markers_dir, paste0("de_", ct_safe, ".tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE)

        # Volcano plot
        de_result$significance <- "NS"
        de_result$significance[de_result$p_val_adj < padj_cutoff & de_result$avg_log2FC > 0] <- "Up"
        de_result$significance[de_result$p_val_adj < padj_cutoff & de_result$avg_log2FC < 0] <- "Down"

        top_label <- de_result %>%
            filter(significance != "NS") %>%
            arrange(p_val_adj) %>%
            head(15)

        p <- ggplot(de_result, aes(x = avg_log2FC, y = -log10(p_val_adj), color = significance)) +
            geom_point(alpha = 0.5, size = 0.8) +
            scale_color_manual(values = c("Down" = "#377EB8", "NS" = "grey70", "Up" = "#E41A1C")) +
            geom_text_repel(data = top_label, aes(label = gene), size = 2.5, max.overlaps = 15) +
            labs(title = sprintf("%s: %s vs %s", ct, numerator, denominator),
                 x = "avg log2 Fold Change", y = "-log10(adjusted p-value)") +
            theme_classic() + theme(legend.position = "bottom")
        ggsave(file.path(group_markers_dir, paste0("volcano_", ct_safe, ".pdf")), p, width = 8, height = 7)

        group_summary <- rbind(group_summary, data.frame(
            cell_type = ct, n_cells_num = n_num, n_cells_den = n_den,
            n_de_genes = nrow(sig), n_up = n_up, n_down = n_down
        ))
    }, error = function(e) {
        cat(sprintf("    FindMarkers failed: %s\n", conditionMessage(e)))
    })
}

# Save group comparison summary
write.table(group_summary, file.path(outdir, "group_comparison_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nGroup comparison summary:\n")
print(group_summary)

cat("\n=== FindMarkers DE Complete ===\n")
