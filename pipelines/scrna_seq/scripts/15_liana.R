#!/usr/bin/env Rscript
# 15_liana.R — LIANA multi-method cell-cell communication analysis
#
# Workflow:
#   1. Load annotated Seurat object
#   2. Run liana_wrap with multiple communication inference methods
#   3. Aggregate scores across methods
#   4. Generate dotplots, heatmaps of communication scores
#   5. Optionally compare groups
#   6. Save results tables and LIANA objects
#
# Usage: Rscript 15_liana.R [config_path]

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(liana)
    library(ggplot2)
    library(dplyr)
    library(tidyr)
    library(tibble)
})

cat("=== LIANA Cell-Cell Communication Analysis ===\n")

# ── Setup ─────────────────────────────────────────────────────────────────────
outdir <- file.path(cfg$OUTPUT_DIR, "15_liana")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
cell_type_col <- cfg$DE_CELL_TYPE_COLUMN %||% "cell_type"
numerator     <- cfg$DE_CONTRAST_NUMERATOR %||% "treatment"
denominator   <- cfg$DE_CONTRAST_DENOMINATOR %||% "control"
genome        <- cfg$GENOME %||% "human"

cat(sprintf("Cell type column: %s\n", cell_type_col))
cat(sprintf("Genome: %s\n", genome))

# Select organism for LIANA resource
organism <- if (genome %in% c("human", "Human", "hg38", "GRCh38")) "human" else "mouse"

# ── Load annotated Seurat object ─────────────────────────────────────────────
input_rds <- file.path(cfg$OUTPUT_DIR, "09_celltype_annotation", "seurat_annotated.rds")
if (!file.exists(input_rds)) stop("Annotated Seurat object not found: ", input_rds)
sobj <- readRDS(input_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

# Ensure RNA assay is active
DefaultAssay(sobj) <- "RNA"

# Set cell type as Idents
Idents(sobj) <- cell_type_col

# ── Define LIANA methods to run ──────────────────────────────────────────────
# Available: natmi, connectome, logfc, sca, cellphonedb, cytotalk, call_squidpy, call_cellchat
# Use a robust subset of methods
methods_to_run <- c("natmi", "connectome", "logfc", "sca", "cellphonedb")
cat(sprintf("Methods: %s\n", paste(methods_to_run, collapse = ", ")))

# ── Helper: run LIANA on a subset ────────────────────────────────────────────
run_liana <- function(sobj_input, label, out_path) {
    cat(sprintf("\n--- Running LIANA: %s (%d cells) ---\n", label, ncol(sobj_input)))
    dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

    # Ensure proper Idents
    Idents(sobj_input) <- cell_type_col

    # Run LIANA
    liana_res <- liana_wrap(sobj_input,
                             method = methods_to_run,
                             resource = "Consensus",
                             idents_col = cell_type_col)

    # Aggregate ranks across methods
    liana_agg <- liana_aggregate(liana_res)
    cat(sprintf("  Total interactions scored: %d\n", nrow(liana_agg)))

    # Save full results
    write.table(as.data.frame(liana_agg), file.path(out_path, "liana_aggregate.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)

    # Save per-method results
    for (method_name in names(liana_res)) {
        if (is.data.frame(liana_res[[method_name]]) || is_tibble(liana_res[[method_name]])) {
            write.table(as.data.frame(liana_res[[method_name]]),
                        file.path(out_path, paste0("liana_", method_name, ".tsv")),
                        sep = "\t", quote = FALSE, row.names = FALSE)
        }
    }

    # ── Plots ────────────────────────────────────────────────────────────────

    # LIANA aggregate dotplot (top interactions)
    pdf(file.path(out_path, "dotplot_aggregate.pdf"), width = 14, height = 10)
    tryCatch({
        p <- liana_dotplot(liana_agg,
                            source_groups = NULL,
                            target_groups = NULL,
                            ntop = 30) +
            ggtitle(paste0("LIANA — ", label, " (Top 30)")) +
            theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
                  axis.text.y = element_text(size = 7))
        print(p)
    }, error = function(e) cat(sprintf("  Dotplot failed: %s\n", conditionMessage(e))))
    dev.off()

    # Dotplot per source cell type
    cell_types_present <- unique(Idents(sobj_input))
    for (ct_source in cell_types_present) {
        ct_safe <- gsub("[^A-Za-z0-9_.-]", "_", as.character(ct_source))

        # Filter to interactions from this source
        ct_interactions <- liana_agg %>%
            filter(source == ct_source) %>%
            arrange(aggregate_rank) %>%
            head(20)

        if (nrow(ct_interactions) > 0) {
            pdf(file.path(out_path, paste0("dotplot_from_", ct_safe, ".pdf")), width = 12, height = 8)
            tryCatch({
                p <- liana_dotplot(liana_agg,
                                    source_groups = as.character(ct_source),
                                    ntop = 20) +
                    ggtitle(paste0("LIANA from ", ct_source, " — ", label)) +
                    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
                print(p)
            }, error = function(e) cat(sprintf("  Dotplot for %s failed: %s\n", ct_source, conditionMessage(e))))
            dev.off()
        }
    }

    # ── Heatmap of aggregate interaction frequency ───────────────────────────
    # Build a cell_type x cell_type matrix of significant interaction counts
    sig_interactions <- liana_agg %>%
        filter(aggregate_rank < 0.05)

    if (nrow(sig_interactions) > 0) {
        freq_mat <- sig_interactions %>%
            group_by(source, target) %>%
            summarise(n_interactions = n(), .groups = "drop") %>%
            pivot_wider(names_from = target, values_from = n_interactions, values_fill = 0) %>%
            column_to_rownames("source") %>%
            as.matrix()

        pdf(file.path(out_path, "heatmap_interaction_frequency.pdf"), width = 10, height = 8)
        tryCatch({
            pheatmap::pheatmap(freq_mat,
                                display_numbers = TRUE,
                                number_format = "%d",
                                color = colorRampPalette(c("white", "#E41A1C"))(50),
                                cluster_rows = TRUE, cluster_cols = TRUE,
                                main = paste0("Significant Interactions — ", label),
                                fontsize = 10)
        }, error = function(e) cat(sprintf("  Heatmap failed: %s\n", conditionMessage(e))))
        dev.off()
    }

    # ── Top ligand-receptor pairs ────────────────────────────────────────────
    top_lr <- liana_agg %>%
        arrange(aggregate_rank) %>%
        head(50) %>%
        select(source, target, ligand.complex, receptor.complex, aggregate_rank)

    write.table(as.data.frame(top_lr), file.path(out_path, "top50_interactions.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)

    return(list(res = liana_res, agg = liana_agg))
}

# ── Run on full dataset ──────────────────────────────────────────────────────
liana_combined <- run_liana(sobj, "combined", file.path(outdir, "combined"))

# ── Run per group ────────────────────────────────────────────────────────────
groups <- unique(sobj$group)
liana_per_group <- list()

for (grp in groups) {
    cells_grp <- colnames(sobj)[sobj$group == grp]
    if (length(cells_grp) < 50) {
        cat(sprintf("Skipping group %s: only %d cells\n", grp, length(cells_grp)))
        next
    }
    sobj_grp <- subset(sobj, cells = cells_grp)
    liana_per_group[[grp]] <- run_liana(sobj_grp, grp, file.path(outdir, grp))
}

# ── Comparative analysis ─────────────────────────────────────────────────────
if (length(liana_per_group) >= 2 && all(c(numerator, denominator) %in% names(liana_per_group))) {
    cat("\n--- Comparative LIANA Analysis ---\n")
    comp_dir <- file.path(outdir, "comparison")
    dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

    agg_num <- liana_per_group[[numerator]]$agg %>% mutate(condition = numerator)
    agg_den <- liana_per_group[[denominator]]$agg %>% mutate(condition = denominator)

    # Merge and compare
    comparison_df <- bind_rows(agg_num, agg_den)

    # Identify interactions unique to or differential between conditions
    interaction_key <- function(df) {
        paste(df$source, df$target, df$ligand.complex, df$receptor.complex, sep = "||")
    }

    sig_num <- agg_num %>% filter(aggregate_rank < 0.05)
    sig_den <- agg_den %>% filter(aggregate_rank < 0.05)

    keys_num <- interaction_key(sig_num)
    keys_den <- interaction_key(sig_den)

    unique_to_num <- sig_num[!keys_num %in% keys_den, ]
    unique_to_den <- sig_den[!keys_den %in% keys_num, ]

    write.table(as.data.frame(unique_to_num),
                file.path(comp_dir, paste0("interactions_unique_", numerator, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(as.data.frame(unique_to_den),
                file.path(comp_dir, paste0("interactions_unique_", denominator, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)

    cat(sprintf("  Significant interactions in %s: %d\n", numerator, nrow(sig_num)))
    cat(sprintf("  Significant interactions in %s: %d\n", denominator, nrow(sig_den)))
    cat(sprintf("  Unique to %s: %d\n", numerator, nrow(unique_to_num)))
    cat(sprintf("  Unique to %s: %d\n", denominator, nrow(unique_to_den)))

    # Summary barplot comparing interaction counts per cell type pair
    ct_pair_counts <- comparison_df %>%
        filter(aggregate_rank < 0.05) %>%
        group_by(source, target, condition) %>%
        summarise(n = n(), .groups = "drop")

    if (nrow(ct_pair_counts) > 0) {
        pdf(file.path(comp_dir, "barplot_interaction_counts.pdf"), width = 14, height = 8)
        ct_pair_counts$pair <- paste(ct_pair_counts$source, "->", ct_pair_counts$target)
        p <- ggplot(ct_pair_counts, aes(x = reorder(pair, n), y = n, fill = condition)) +
            geom_bar(stat = "identity", position = "dodge") +
            coord_flip() +
            labs(title = "Significant Interactions per Cell Type Pair",
                 x = "Cell Type Pair", y = "Number of Interactions") +
            theme_classic() +
            theme(axis.text.y = element_text(size = 7))
        print(p)
        dev.off()
    }
}

# ── Save LIANA objects ───────────────────────────────────────────────────────
saveRDS(liana_combined, file.path(outdir, "liana_combined.rds"))

cat("\n=== LIANA Analysis Complete ===\n")
