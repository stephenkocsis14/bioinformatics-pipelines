#!/usr/bin/env Rscript
# 14_cellchat.R — CellChat cell-cell communication analysis
#
# Workflow:
#   1. Load annotated Seurat object
#   2. Create CellChat object per group (or combined)
#   3. Identify overexpressed ligands and receptors
#   4. Compute communication probability
#   5. Infer signaling pathway-level communication
#   6. Aggregate cell-cell communication network
#   7. Generate network plots, heatmaps, bubble plots
#   8. Compare groups if applicable
#   9. Save CellChat object and results
#
# Usage: Rscript 14_cellchat.R [config_path]

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(CellChat)
    library(patchwork)
    library(ggplot2)
    library(ComplexHeatmap)
})

cat("=== CellChat Cell-Cell Communication Analysis ===\n")

# ── Setup ─────────────────────────────────────────────────────────────────────
outdir <- file.path(cfg$OUTPUT_DIR, "14_cellchat")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
cell_type_col <- cfg$DE_CELL_TYPE_COLUMN %||% "cell_type"
db_type       <- cfg$CELLCHAT_DB_TYPE %||% "Secreted Signaling"
numerator     <- cfg$DE_CONTRAST_NUMERATOR %||% "treatment"
denominator   <- cfg$DE_CONTRAST_DENOMINATOR %||% "control"
genome        <- cfg$GENOME %||% "human"

cat(sprintf("Cell type column: %s\n", cell_type_col))
cat(sprintf("CellChat DB type: %s\n", db_type))
cat(sprintf("Genome: %s\n", genome))

# ── Load annotated Seurat object ─────────────────────────────────────────────
input_rds <- file.path(cfg$OUTPUT_DIR, "09_celltype_annotation", "seurat_annotated.rds")
if (!file.exists(input_rds)) stop("Annotated Seurat object not found: ", input_rds)
sobj <- readRDS(input_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

# ── Set up CellChatDB ────────────────────────────────────────────────────────
if (genome %in% c("human", "Human", "hg38", "GRCh38")) {
    CellChatDB <- CellChatDB.human
} else {
    CellChatDB <- CellChatDB.mouse
}

# Filter database by signaling type
CellChatDB.use <- subsetDB(CellChatDB, search = db_type)
cat(sprintf("CellChatDB: %d interactions (%s)\n", nrow(CellChatDB.use@interaction), db_type))

# ── Helper function to run CellChat on a Seurat subset ───────────────────────
run_cellchat <- function(sobj_subset, label, out_path) {
    cat(sprintf("\n--- Running CellChat: %s (%d cells) ---\n", label, ncol(sobj_subset)))
    dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

    # Extract data
    data.input <- GetAssayData(sobj_subset, assay = "RNA", slot = "data")
    meta <- sobj_subset@meta.data
    meta$cellchat_labels <- meta[[cell_type_col]]

    # Create CellChat object
    cellchat <- createCellChat(object = data.input, meta = meta,
                                group.by = "cellchat_labels")
    cellchat@DB <- CellChatDB.use

    # Preprocessing
    cat("  Identifying overexpressed genes...\n")
    cellchat <- subsetData(cellchat)
    cellchat <- identifyOverExpressedGenes(cellchat)
    cellchat <- identifyOverExpressedInteractions(cellchat)

    # Compute communication probability
    cat("  Computing communication probability...\n")
    cellchat <- computeCommunProb(cellchat, type = "triMean")
    cellchat <- filterCommunication(cellchat, min.cells = 10)

    # Infer signaling pathway-level communication
    cat("  Inferring cell-cell communication at signaling pathway level...\n")
    cellchat <- computeCommunProbPathway(cellchat)

    # Aggregate network
    cat("  Aggregating cell-cell communication network...\n")
    cellchat <- aggregateNet(cellchat)

    # ── Plots ────────────────────────────────────────────────────────────────

    # Network visualization: number of interactions
    pdf(file.path(out_path, "network_count.pdf"), width = 10, height = 10)
    par(mfrow = c(1, 1))
    netVisual_circle(cellchat@net$count,
                     vertex.weight = rowSums(cellchat@net$count),
                     weight.scale = TRUE, label.edge = FALSE,
                     title.name = paste0(label, " — Number of interactions"))
    dev.off()

    # Network visualization: interaction weight/strength
    pdf(file.path(out_path, "network_weight.pdf"), width = 10, height = 10)
    par(mfrow = c(1, 1))
    netVisual_circle(cellchat@net$weight,
                     vertex.weight = rowSums(cellchat@net$weight),
                     weight.scale = TRUE, label.edge = FALSE,
                     title.name = paste0(label, " — Interaction weights"))
    dev.off()

    # Heatmap of interactions
    pdf(file.path(out_path, "heatmap_count.pdf"), width = 10, height = 8)
    print(netVisual_heatmap(cellchat, measure = "count",
                             title = paste0(label, " — Interaction counts")))
    dev.off()

    pdf(file.path(out_path, "heatmap_weight.pdf"), width = 10, height = 8)
    print(netVisual_heatmap(cellchat, measure = "weight",
                             title = paste0(label, " — Interaction weights")))
    dev.off()

    # Bubble plot of all significant interactions
    pdf(file.path(out_path, "bubble_plot.pdf"), width = 14, height = max(8, 0.3 * length(levels(cellchat@idents))))
    tryCatch({
        print(netVisual_bubble(cellchat, remove.isolate = TRUE))
    }, error = function(e) cat(sprintf("  Bubble plot failed: %s\n", conditionMessage(e))))
    dev.off()

    # Signaling pathways ranked by total interaction strength
    pathways_all <- cellchat@netP$pathways
    if (length(pathways_all) > 0) {
        # Aggregate pathway strength
        pathway_strength <- data.frame(
            pathway = pathways_all,
            stringsAsFactors = FALSE
        )

        pdf(file.path(out_path, "pathway_rankings.pdf"), width = 10, height = max(6, 0.3 * length(pathways_all)))
        tryCatch({
            print(rankNet(cellchat, mode = "single"))
        }, error = function(e) cat(sprintf("  Pathway ranking plot failed: %s\n", conditionMessage(e))))
        dev.off()

        # Individual pathway network plots (top 5)
        top_pathways <- pathways_all[1:min(5, length(pathways_all))]
        for (pw in top_pathways) {
            pw_safe <- gsub("[^A-Za-z0-9_.-]", "_", pw)
            pdf(file.path(out_path, paste0("pathway_", pw_safe, ".pdf")), width = 10, height = 8)
            tryCatch({
                netVisual_aggregate(cellchat, signaling = pw, layout = "circle")
            }, error = function(e) cat(sprintf("  Pathway plot for %s failed: %s\n", pw, conditionMessage(e))))
            dev.off()
        }
    }

    # Signaling role analysis
    pdf(file.path(out_path, "signaling_roles.pdf"), width = 12, height = 8)
    tryCatch({
        print(netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing"))
    }, error = function(e) cat(sprintf("  Outgoing role heatmap failed: %s\n", conditionMessage(e))))
    dev.off()

    pdf(file.path(out_path, "signaling_roles_incoming.pdf"), width = 12, height = 8)
    tryCatch({
        print(netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming"))
    }, error = function(e) cat(sprintf("  Incoming role heatmap failed: %s\n", conditionMessage(e))))
    dev.off()

    # Save interaction tables
    df_net <- subsetCommunication(cellchat)
    write.table(df_net, file.path(out_path, "interactions_all.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("  Total interactions: %d\n", nrow(df_net)))

    df_pathway <- subsetCommunication(cellchat, slot.name = "netP")
    write.table(df_pathway, file.path(out_path, "interactions_pathway.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)

    return(cellchat)
}

# ── Run CellChat per group ───────────────────────────────────────────────────
groups <- unique(sobj$group)
cellchat_list <- list()

for (grp in groups) {
    cells_grp <- colnames(sobj)[sobj$group == grp]
    if (length(cells_grp) < 50) {
        cat(sprintf("Skipping group %s: only %d cells\n", grp, length(cells_grp)))
        next
    }
    sobj_grp <- subset(sobj, cells = cells_grp)
    cellchat_list[[grp]] <- run_cellchat(sobj_grp, grp, file.path(outdir, grp))
}

# ── Also run on the full dataset (combined) ──────────────────────────────────
cellchat_combined <- run_cellchat(sobj, "combined", file.path(outdir, "combined"))

# ── Comparative analysis between groups ──────────────────────────────────────
if (length(cellchat_list) >= 2 && all(c(numerator, denominator) %in% names(cellchat_list))) {
    cat("\n--- Comparative CellChat Analysis ---\n")
    comp_dir <- file.path(outdir, "comparison")
    dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)

    # Lift cell types to be the same between conditions
    cc_num <- cellchat_list[[numerator]]
    cc_den <- cellchat_list[[denominator]]

    # Merge for comparison
    cellchat_merge <- mergeCellChat(list(cc_den, cc_num),
                                     add.names = c(denominator, numerator))

    # Differential number of interactions
    pdf(file.path(comp_dir, "comparison_count.pdf"), width = 12, height = 6)
    tryCatch({
        print(compareInteractions(cellchat_merge, show.legend = TRUE, group = c(1, 2),
                                   measure = "count"))
    }, error = function(e) cat(sprintf("  Count comparison failed: %s\n", conditionMessage(e))))
    dev.off()

    # Differential interaction strength
    pdf(file.path(comp_dir, "comparison_weight.pdf"), width = 12, height = 6)
    tryCatch({
        print(compareInteractions(cellchat_merge, show.legend = TRUE, group = c(1, 2),
                                   measure = "weight"))
    }, error = function(e) cat(sprintf("  Weight comparison failed: %s\n", conditionMessage(e))))
    dev.off()

    # Differential network heatmap
    pdf(file.path(comp_dir, "comparison_heatmap.pdf"), width = 10, height = 8)
    tryCatch({
        print(netVisual_heatmap(cellchat_merge))
    }, error = function(e) cat(sprintf("  Comparison heatmap failed: %s\n", conditionMessage(e))))
    dev.off()

    # Rank signaling pathways by differences
    pdf(file.path(comp_dir, "pathway_ranking_comparison.pdf"), width = 12, height = 8)
    tryCatch({
        print(rankNet(cellchat_merge, mode = "comparison", stacked = TRUE,
                       do.stat = TRUE))
    }, error = function(e) cat(sprintf("  Pathway ranking comparison failed: %s\n", conditionMessage(e))))
    dev.off()

    # Save merged object
    saveRDS(cellchat_merge, file.path(comp_dir, "cellchat_merged.rds"))
}

# ── Save individual CellChat objects ─────────────────────────────────────────
saveRDS(cellchat_combined, file.path(outdir, "cellchat_combined.rds"))
for (grp in names(cellchat_list)) {
    saveRDS(cellchat_list[[grp]], file.path(outdir, grp, paste0("cellchat_", grp, ".rds")))
}

cat("\n=== CellChat Analysis Complete ===\n")
