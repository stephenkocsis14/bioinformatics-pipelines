#!/usr/bin/env Rscript
# 10_de_pseudobulk.R — Pseudobulk DE with DESeq2, edgeR, limma-voom per cell type
#
# Workflow:
#   1. Load annotated Seurat object
#   2. Group cells by sample and cell type
#   3. Aggregate counts to pseudobulk via AggregateExpression
#   4. For each cell type: run DESeq2, edgeR, limma-voom
#   5. Save result tables and volcano plots per cell type
#
# Usage: Rscript 10_de_pseudobulk.R [config_path]

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(Seurat)
    library(DESeq2)
    library(edgeR)
    library(limma)
    library(ggplot2)
    library(ggrepel)
    library(dplyr)
})

cat("=== Pseudobulk Differential Expression ===\n")

# ── Setup ─────────────────────────────────────────────────────────────────────
outdir <- file.path(cfg$OUTPUT_DIR, "10_de_pseudobulk")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
design_formula  <- as.formula(cfg$DE_DESIGN_FORMULA)
contrast_name   <- cfg$DE_CONTRAST_NAME %||% "treatment_vs_control"
numerator       <- cfg$DE_CONTRAST_NUMERATOR %||% "treatment"
denominator     <- cfg$DE_CONTRAST_DENOMINATOR %||% "control"
padj_cutoff     <- as.numeric(cfg$DE_PADJ_CUTOFF %||% 0.05)
lfc_cutoff      <- as.numeric(cfg$DE_LFC_CUTOFF %||% 0.5)
cell_type_col   <- cfg$DE_CELL_TYPE_COLUMN %||% "cell_type"

cat(sprintf("Design: %s\n", deparse(design_formula)))
cat(sprintf("Contrast: %s — %s vs %s\n", contrast_name, numerator, denominator))
cat(sprintf("Cutoffs: padj < %g, |LFC| > %g\n", padj_cutoff, lfc_cutoff))
cat(sprintf("Cell type column: %s\n", cell_type_col))

# ── Load annotated Seurat object ─────────────────────────────────────────────
input_rds <- file.path(cfg$OUTPUT_DIR, "09_celltype_annotation", "seurat_annotated.rds")
if (!file.exists(input_rds)) stop("Annotated Seurat object not found: ", input_rds)
sobj <- readRDS(input_rds)
cat(sprintf("Loaded %d cells, %d genes\n", ncol(sobj), nrow(sobj)))

# Validate required metadata
if (!cell_type_col %in% colnames(sobj@meta.data)) {
    stop("Cell type column '", cell_type_col, "' not found in Seurat metadata")
}
if (!"sample" %in% colnames(sobj@meta.data)) {
    stop("'sample' column not found in Seurat metadata")
}
if (!"group" %in% colnames(sobj@meta.data)) {
    stop("'group' column not found in Seurat metadata")
}

# Read sample metadata for full design information
sample_meta <- read.delim(cfg$SAMPLE_SHEET, stringsAsFactors = FALSE)
rownames(sample_meta) <- sample_meta$sample_id

# ── Identify cell types ──────────────────────────────────────────────────────
cell_types <- sort(unique(sobj@meta.data[[cell_type_col]]))
cat(sprintf("Found %d cell types: %s\n", length(cell_types), paste(cell_types, collapse = ", ")))

# ── Helper: volcano plot ─────────────────────────────────────────────────────
make_volcano <- function(res_df, method_name, ct_name, out_path) {
    res_df$significance <- "NS"
    res_df$significance[res_df$padj < padj_cutoff & res_df$log2FoldChange > lfc_cutoff] <- "Up"
    res_df$significance[res_df$padj < padj_cutoff & res_df$log2FoldChange < -lfc_cutoff] <- "Down"
    res_df$significance <- factor(res_df$significance, levels = c("Down", "NS", "Up"))

    # Label top genes
    top_genes <- res_df %>%
        filter(significance != "NS") %>%
        arrange(padj) %>%
        head(20)

    p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
        geom_point(alpha = 0.5, size = 0.8) +
        scale_color_manual(values = c("Down" = "#377EB8", "NS" = "grey70", "Up" = "#E41A1C")) +
        geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "grey40") +
        geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey40") +
        geom_text_repel(data = top_genes, aes(label = gene), size = 2.5, max.overlaps = 15) +
        labs(title = sprintf("%s — %s\n%s", ct_name, method_name, contrast_name),
             x = "log2 Fold Change", y = "-log10(adjusted p-value)") +
        theme_classic() +
        theme(legend.position = "bottom")

    ggsave(out_path, p, width = 8, height = 7)
}

# ── Process each cell type ───────────────────────────────────────────────────
summary_list <- list()

for (ct in cell_types) {
    cat(sprintf("\n--- Cell type: %s ---\n", ct))
    ct_dir <- file.path(outdir, gsub("[^A-Za-z0-9_.-]", "_", ct))
    dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)

    # Subset to this cell type
    cells_ct <- colnames(sobj)[sobj@meta.data[[cell_type_col]] == ct]
    sobj_ct <- subset(sobj, cells = cells_ct)

    # Check minimum cells per sample-group combination
    sample_group <- table(sobj_ct$sample, sobj_ct$group)
    cat("  Cell counts per sample:\n")
    print(sample_group)

    # Need at least 2 samples per group with cells
    group_sample_counts <- colSums(sample_group > 0)
    if (any(group_sample_counts[c(numerator, denominator)] < 2)) {
        cat(sprintf("  SKIPPING: fewer than 2 samples in one or both groups for %s\n", ct))
        next
    }

    # ── Aggregate to pseudobulk ──────────────────────────────────────────────
    # Ensure RNA assay is default
    DefaultAssay(sobj_ct) <- "RNA"
    pseudo_counts <- AggregateExpression(sobj_ct, group.by = "sample",
                                          assays = "RNA", slot = "counts",
                                          return.seurat = FALSE)$RNA
    pseudo_counts <- as.matrix(pseudo_counts)

    # Build colData from sample metadata
    pb_samples <- colnames(pseudo_counts)
    pb_meta <- sample_meta[pb_samples, , drop = FALSE]
    pb_meta$group <- factor(pb_meta$group, levels = c(denominator, numerator))

    cat(sprintf("  Pseudobulk: %d genes x %d samples\n", nrow(pseudo_counts), ncol(pseudo_counts)))

    # Filter low-count genes (require >= 10 counts in at least half the samples)
    min_samples <- max(2, floor(ncol(pseudo_counts) / 2))
    keep <- rowSums(pseudo_counts >= 10) >= min_samples
    pseudo_filtered <- pseudo_counts[keep, , drop = FALSE]
    cat(sprintf("  Genes after filtering: %d / %d\n", nrow(pseudo_filtered), nrow(pseudo_counts)))

    if (nrow(pseudo_filtered) < 10) {
        cat(sprintf("  SKIPPING: too few genes after filtering for %s\n", ct))
        next
    }

    ct_summary <- data.frame(cell_type = ct, n_cells = length(cells_ct),
                              n_genes_tested = nrow(pseudo_filtered),
                              stringsAsFactors = FALSE)

    # ── DESeq2 ───────────────────────────────────────────────────────────────
    cat("  Running DESeq2...\n")
    tryCatch({
        dds <- DESeqDataSetFromMatrix(countData = pseudo_filtered,
                                       colData = pb_meta,
                                       design = design_formula)
        dds <- DESeq(dds)
        res_deseq2 <- results(dds, contrast = c("group", numerator, denominator))
        res_deseq2_df <- as.data.frame(res_deseq2)
        res_deseq2_df$gene <- rownames(res_deseq2_df)
        # Rename for consistency
        colnames(res_deseq2_df)[colnames(res_deseq2_df) == "padj"] <- "padj"
        write.table(res_deseq2_df, file.path(ct_dir, "deseq2_results.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)

        n_sig <- sum(res_deseq2_df$padj < padj_cutoff & abs(res_deseq2_df$log2FoldChange) > lfc_cutoff, na.rm = TRUE)
        cat(sprintf("  DESeq2 significant: %d\n", n_sig))
        ct_summary$deseq2_sig <- n_sig

        make_volcano(res_deseq2_df, "DESeq2", ct,
                     file.path(ct_dir, "volcano_deseq2.pdf"))
    }, error = function(e) {
        cat(sprintf("  DESeq2 failed: %s\n", conditionMessage(e)))
        ct_summary$deseq2_sig <<- NA
    })

    # ── edgeR ────────────────────────────────────────────────────────────────
    cat("  Running edgeR...\n")
    tryCatch({
        group_factor <- factor(pb_meta$group, levels = c(denominator, numerator))
        dge <- DGEList(counts = pseudo_filtered, group = group_factor)
        dge <- calcNormFactors(dge)
        design_mat <- model.matrix(~ group_factor)
        dge <- estimateDisp(dge, design_mat)
        fit_edger <- glmQLFit(dge, design_mat)
        qlf <- glmQLFTest(fit_edger, coef = 2)
        res_edger <- topTags(qlf, n = Inf)$table
        res_edger$gene <- rownames(res_edger)
        # Harmonize column names for volcano
        res_edger$padj <- res_edger$FDR
        res_edger$log2FoldChange <- res_edger$logFC
        write.table(res_edger, file.path(ct_dir, "edger_results.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)

        n_sig <- sum(res_edger$FDR < padj_cutoff & abs(res_edger$logFC) > lfc_cutoff, na.rm = TRUE)
        cat(sprintf("  edgeR significant: %d\n", n_sig))
        ct_summary$edger_sig <- n_sig

        make_volcano(res_edger, "edgeR", ct,
                     file.path(ct_dir, "volcano_edger.pdf"))
    }, error = function(e) {
        cat(sprintf("  edgeR failed: %s\n", conditionMessage(e)))
        ct_summary$edger_sig <<- NA
    })

    # ── limma-voom ───────────────────────────────────────────────────────────
    cat("  Running limma-voom...\n")
    tryCatch({
        group_factor <- factor(pb_meta$group, levels = c(denominator, numerator))
        dge_lv <- DGEList(counts = pseudo_filtered, group = group_factor)
        dge_lv <- calcNormFactors(dge_lv)
        design_mat <- model.matrix(~ group_factor)
        v <- voom(dge_lv, design_mat, plot = FALSE)
        fit_limma <- lmFit(v, design_mat)
        fit_limma <- eBayes(fit_limma)
        res_limma <- topTable(fit_limma, coef = 2, number = Inf, sort.by = "P")
        res_limma$gene <- rownames(res_limma)
        # Harmonize column names
        res_limma$padj <- res_limma$adj.P.Val
        res_limma$log2FoldChange <- res_limma$logFC
        write.table(res_limma, file.path(ct_dir, "limma_voom_results.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)

        n_sig <- sum(res_limma$adj.P.Val < padj_cutoff & abs(res_limma$logFC) > lfc_cutoff, na.rm = TRUE)
        cat(sprintf("  limma-voom significant: %d\n", n_sig))
        ct_summary$limma_sig <- n_sig

        make_volcano(res_limma, "limma-voom", ct,
                     file.path(ct_dir, "volcano_limma_voom.pdf"))
    }, error = function(e) {
        cat(sprintf("  limma-voom failed: %s\n", conditionMessage(e)))
        ct_summary$limma_sig <<- NA
    })

    # ── Consensus DE genes ───────────────────────────────────────────────────
    tryCatch({
        sig_deseq2 <- if (exists("res_deseq2_df")) {
            res_deseq2_df$gene[!is.na(res_deseq2_df$padj) & res_deseq2_df$padj < padj_cutoff &
                               abs(res_deseq2_df$log2FoldChange) > lfc_cutoff]
        } else character(0)

        sig_edger <- if (exists("res_edger")) {
            res_edger$gene[!is.na(res_edger$FDR) & res_edger$FDR < padj_cutoff &
                           abs(res_edger$logFC) > lfc_cutoff]
        } else character(0)

        sig_limma <- if (exists("res_limma")) {
            res_limma$gene[!is.na(res_limma$adj.P.Val) & res_limma$adj.P.Val < padj_cutoff &
                           abs(res_limma$logFC) > lfc_cutoff]
        } else character(0)

        consensus <- Reduce(intersect, list(sig_deseq2, sig_edger, sig_limma))
        write.table(data.frame(gene = consensus),
                    file.path(ct_dir, "consensus_de_genes.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        cat(sprintf("  Consensus DE genes (all 3 methods): %d\n", length(consensus)))
        ct_summary$consensus_sig <- length(consensus)
    }, error = function(e) {
        cat(sprintf("  Consensus computation failed: %s\n", conditionMessage(e)))
        ct_summary$consensus_sig <<- NA
    })

    summary_list[[ct]] <- ct_summary

    # Clean up per-iteration objects
    rm(res_deseq2_df, res_edger, res_limma, envir = environment())
}

# ── Save summary ─────────────────────────────────────────────────────────────
if (length(summary_list) > 0) {
    summary_df <- do.call(rbind, summary_list)
    write.table(summary_df, file.path(outdir, "pseudobulk_de_summary.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    cat("\nPseudobulk DE summary:\n")
    print(summary_df)
}

cat("\n=== Pseudobulk DE Complete ===\n")
