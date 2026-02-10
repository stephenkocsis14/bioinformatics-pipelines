#!/usr/bin/env Rscript
# =============================================================================
# 11_diffbind.R — Differential Accessibility Analysis with DiffBind
# Usage: Rscript 11_diffbind.R [config_path]
#
# Reads ATAC-seq peak calls and BAM files to perform differential accessibility
# analysis between experimental groups using DiffBind (DESeq2 or edgeR).
# Produces MA, PCA, volcano plots and results tables.
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")

# Resolve script directory for sourcing
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()

# Source config parser
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

# Libraries
suppressPackageStartupMessages({
    library(DiffBind)
    library(ggplot2)
    library(ggrepel)
})

cat("=== DiffBind Differential Accessibility Analysis ===\n")

# Setup output
outdir <- file.path(cfg$OUTPUT_DIR, "11_diffbind")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Build DiffBind sample sheet from pipeline outputs
# ---------------------------------------------------------------------------
sample_sheet <- read.delim(cfg$SAMPLE_SHEET, stringsAsFactors = FALSE)
cat(sprintf("Samples in sample sheet: %d\n", nrow(sample_sheet)))

# Construct paths for DiffBind
db_samples <- data.frame(
    SampleID  = sample_sheet$sample_id,
    Tissue    = "ATAC",
    Factor    = sample_sheet$group,
    Condition = sample_sheet$group,
    Replicate = sample_sheet$replicate,
    bamReads  = file.path(cfg$OUTPUT_DIR, "04_dedup", sample_sheet$sample_id,
                          paste0(sample_sheet$sample_id, "_dedup.bam")),
    Peaks     = file.path(cfg$OUTPUT_DIR, "05_peaks_macs2", sample_sheet$sample_id,
                          paste0(sample_sheet$sample_id, "_peaks.narrowPeak")),
    PeakCaller = "narrow",
    stringsAsFactors = FALSE
)

# Verify files exist
missing_bams <- !file.exists(db_samples$bamReads)
missing_peaks <- !file.exists(db_samples$Peaks)

if (any(missing_bams)) {
    cat("WARNING: Missing BAM files:\n")
    cat(paste("  ", db_samples$bamReads[missing_bams], collapse = "\n"), "\n")
}
if (any(missing_peaks)) {
    cat("WARNING: Missing peak files:\n")
    cat(paste("  ", db_samples$Peaks[missing_peaks], collapse = "\n"), "\n")
}

# Filter to only samples with both files
valid <- !missing_bams & !missing_peaks
if (sum(valid) < 2) {
    stop("Fewer than 2 valid samples found. Cannot proceed with DiffBind.")
}
db_samples <- db_samples[valid, ]
cat(sprintf("Valid samples for DiffBind: %d\n", nrow(db_samples)))

# Save constructed sample sheet
db_sheet_path <- file.path(outdir, "diffbind_sample_sheet.csv")
write.csv(db_samples, db_sheet_path, row.names = FALSE)

# ---------------------------------------------------------------------------
# Create DBA object and count reads
# ---------------------------------------------------------------------------
cat("\nCreating DBA object...\n")
dba_obj <- dba(sampleSheet = db_samples)

cat("Counting reads in peaks...\n")
dba_obj <- dba.count(dba_obj, bUseSummarizeOverlaps = TRUE,
                      minOverlap = cfg$DIFFBIND_MINOVERLAP)

# Save count object
saveRDS(dba_obj, file.path(outdir, "dba_count_object.rds"))

# ---------------------------------------------------------------------------
# Normalization and Differential Analysis
# ---------------------------------------------------------------------------
cat("\nPerforming differential analysis...\n")

# Set contrast
dba_obj <- dba.contrast(dba_obj, categories = DBA_CONDITION,
                         minMembers = 2)

# Run analysis
analysis_method <- if (cfg$DIFFBIND_ANALYSIS_METHOD == "DBA_EDGER") DBA_EDGER else DBA_DESEQ2
dba_obj <- dba.analyze(dba_obj, method = analysis_method)

# Save analyzed object
saveRDS(dba_obj, file.path(outdir, "dba_analyzed_object.rds"))

# ---------------------------------------------------------------------------
# Extract results
# ---------------------------------------------------------------------------
cat("\nExtracting results...\n")
db_results <- dba.report(dba_obj, method = analysis_method, th = 1)
results_df <- as.data.frame(db_results)

# Sort by adjusted p-value
results_df <- results_df[order(results_df$FDR), ]

# Save full results
write.table(results_df, file.path(outdir, "diffbind_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

n_sig <- sum(results_df$FDR < 0.05, na.rm = TRUE)
n_up <- sum(results_df$FDR < 0.05 & results_df$Fold > 0, na.rm = TRUE)
n_down <- sum(results_df$FDR < 0.05 & results_df$Fold < 0, na.rm = TRUE)

cat(sprintf("Total differentially accessible regions (FDR < 0.05): %d\n", n_sig))
cat(sprintf("  More accessible (gained): %d\n", n_up))
cat(sprintf("  Less accessible (lost):   %d\n", n_down))

# Save significant results separately
sig_results <- results_df[results_df$FDR < 0.05, ]
write.table(sig_results, file.path(outdir, "diffbind_results_significant.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
cat("\nGenerating plots...\n")

# --- MA Plot ---
pdf(file.path(outdir, "ma_plot.pdf"), width = 8, height = 6)
dba.plotMA(dba_obj, method = analysis_method)
dev.off()

# --- PCA Plot ---
pdf(file.path(outdir, "pca_plot.pdf"), width = 8, height = 8)
dba.plotPCA(dba_obj, attributes = DBA_CONDITION, label = DBA_ID)
dev.off()

# --- Heatmap ---
pdf(file.path(outdir, "correlation_heatmap.pdf"), width = 8, height = 8)
dba.plotHeatmap(dba_obj, correlations = TRUE)
dev.off()

# --- Volcano Plot (custom ggplot2) ---
if (nrow(results_df) > 0) {
    results_df$significance <- "NS"
    results_df$significance[results_df$FDR < 0.05 & results_df$Fold > 0] <- "Up"
    results_df$significance[results_df$FDR < 0.05 & results_df$Fold < 0] <- "Down"
    results_df$significance <- factor(results_df$significance, levels = c("Down", "NS", "Up"))

    # Label top regions by significance
    results_df$label <- ""
    top_idx <- head(which(results_df$FDR < 0.05), 20)
    if (length(top_idx) > 0) {
        results_df$label[top_idx] <- paste0(results_df$seqnames[top_idx], ":",
                                             results_df$start[top_idx], "-",
                                             results_df$end[top_idx])
    }

    volcano <- ggplot(results_df, aes(x = Fold, y = -log10(FDR), color = significance)) +
        geom_point(alpha = 0.6, size = 1.2) +
        scale_color_manual(values = c("Down" = "#377EB8", "NS" = "grey60", "Up" = "#E41A1C")) +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
        geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
        geom_text_repel(aes(label = label), size = 2.5, max.overlaps = 15, show.legend = FALSE) +
        labs(title = "Differential Accessibility",
             x = "log2 Fold Change",
             y = "-log10(FDR)",
             color = "Status") +
        theme_bw() +
        theme(plot.title = element_text(hjust = 0.5))

    ggsave(file.path(outdir, "volcano_plot.pdf"), volcano, width = 8, height = 6)
}

# --- Venn diagram of overlapping peaks ---
pdf(file.path(outdir, "venn_overlap.pdf"), width = 8, height = 8)
tryCatch(
    dba.plotVenn(dba_obj, dba_obj$masks$All),
    error = function(e) {
        cat(sprintf("Venn plot skipped: %s\n", e$message))
        plot.new()
        text(0.5, 0.5, "Venn diagram not available", cex = 1.2)
    }
)
dev.off()

# --- Binding affinity heatmap (top diff. regions) ---
if (n_sig > 0) {
    pdf(file.path(outdir, "heatmap_diff_regions.pdf"), width = 10, height = 12)
    tryCatch(
        dba.plotHeatmap(dba_obj, contrast = 1, correlations = FALSE, method = analysis_method),
        error = function(e) cat(sprintf("Binding heatmap skipped: %s\n", e$message))
    )
    dev.off()
}

cat("\n=== DiffBind Analysis Complete ===\n")
cat(sprintf("Results saved to: %s\n", outdir))
