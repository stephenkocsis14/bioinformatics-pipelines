#!/usr/bin/env Rscript
# =============================================================================
# 10_diffbind.R — Differential binding analysis using DiffBind
# =============================================================================

suppressPackageStartupMessages({
  library(DiffBind)
  library(ggplot2)
  library(ggrepel)
})

# ---------------------------------------------------------------------------
# Parse pipeline config
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(
  dirname(dirname(sys.frame(1)$ofile %||% ".")), "config.sh"
)

# Resolve script directory for finding config
script_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),
  error = function(e) getwd()
)

# Try to find config relative to script
if (!file.exists(config_path)) {
  config_path <- file.path(script_dir, "..", "config.sh")
}

lib_dir <- file.path(script_dir, "..", "..", "..", "lib")
source(file.path(lib_dir, "parse_config.R"))
cfg <- parse_config(config_path)

cat("=== DiffBind Differential Binding Analysis ===\n")

# ---------------------------------------------------------------------------
# Setup paths
# ---------------------------------------------------------------------------
output_dir  <- file.path(cfg$OUTPUT_DIR, "10_diffbind")
peaks_dir   <- file.path(cfg$OUTPUT_DIR, "05_peaks_macs2")
dedup_dir   <- file.path(cfg$OUTPUT_DIR, "04_dedup")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

sample_sheet_path <- cfg$SAMPLE_SHEET
peak_type         <- cfg$PEAK_TYPE %||% "narrow"
min_overlap       <- cfg$DIFFBIND_MINOVERLAP %||% 2
analysis_method   <- cfg$DIFFBIND_ANALYSIS_METHOD %||% "DBA_DESEQ2"

# Null-coalescing operator
`%||%` <- function(a, b) if (is.null(a) || is.na(a) || a == "") b else a

# ---------------------------------------------------------------------------
# Read and build DiffBind sample sheet
# ---------------------------------------------------------------------------
cat("Reading sample sheet:", sample_sheet_path, "\n")
samples <- read.delim(sample_sheet_path, stringsAsFactors = FALSE)

# Filter to IP samples only
ip_samples <- samples[samples$ip_or_input == "IP", ]

if (nrow(ip_samples) == 0) {
  stop("No IP samples found in sample sheet")
}

cat("Found", nrow(ip_samples), "IP samples for differential binding\n")

# Determine peak file extension
peak_ext <- if (peak_type == "broad") "broadPeak" else "narrowPeak"
peak_caller <- if (peak_type == "broad") "bed" else "narrow"

# Build DiffBind-format sample sheet
diffbind_sheet <- data.frame(
  SampleID    = ip_samples$sample_id,
  Condition   = ip_samples$group,
  Factor      = ip_samples$mark,
  Replicate   = ave(ip_samples$sample_id, ip_samples$group, FUN = seq_along),
  bamReads    = file.path(dedup_dir, ip_samples$sample_id,
                          paste0(ip_samples$sample_id, "_dedup.bam")),
  ControlID   = ip_samples$control_sample_id,
  bamControl  = file.path(dedup_dir, ip_samples$control_sample_id,
                          paste0(ip_samples$control_sample_id, "_dedup.bam")),
  Peaks       = file.path(peaks_dir, ip_samples$sample_id,
                          paste0(ip_samples$sample_id, "_peaks.", peak_ext)),
  PeakCaller  = peak_caller,
  stringsAsFactors = FALSE
)

# Verify files exist
for (i in seq_len(nrow(diffbind_sheet))) {
  if (!file.exists(diffbind_sheet$bamReads[i])) {
    warning("BAM not found: ", diffbind_sheet$bamReads[i])
  }
  if (!file.exists(diffbind_sheet$bamControl[i])) {
    warning("Control BAM not found: ", diffbind_sheet$bamControl[i])
  }
  if (!file.exists(diffbind_sheet$Peaks[i])) {
    warning("Peaks not found: ", diffbind_sheet$Peaks[i])
  }
}

# Save DiffBind sample sheet for reference
diffbind_sheet_path <- file.path(output_dir, "diffbind_sample_sheet.csv")
write.csv(diffbind_sheet, diffbind_sheet_path, row.names = FALSE)
cat("DiffBind sample sheet written to:", diffbind_sheet_path, "\n")

# ---------------------------------------------------------------------------
# Create DBA object and perform analysis
# ---------------------------------------------------------------------------
cat("Creating DBA object...\n")
dba_obj <- dba(sampleSheet = diffbind_sheet)

cat("Counting reads in peaks...\n")
dba_obj <- dba.count(dba_obj, minOverlap = min_overlap)

cat("Setting up contrast...\n")
dba_obj <- dba.contrast(dba_obj, categories = DBA_CONDITION)

cat("Running differential analysis with", analysis_method, "...\n")
method <- switch(analysis_method,
  "DBA_DESEQ2"  = DBA_DESEQ2,
  "DBA_EDGER"   = DBA_EDGER,
  DBA_DESEQ2
)
dba_obj <- dba.analyze(dba_obj, method = method)

# ---------------------------------------------------------------------------
# Extract results
# ---------------------------------------------------------------------------
cat("Extracting results...\n")
db_results <- dba.report(dba_obj, method = method, th = 1)

results_df <- as.data.frame(db_results)
results_df <- results_df[order(results_df$FDR), ]

# Save full results table
results_path <- file.path(output_dir, "diffbind_results.tsv")
write.table(results_df, results_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat("Results written to:", results_path, "\n")

# Save significant results
sig_results <- results_df[results_df$FDR < 0.05, ]
sig_path <- file.path(output_dir, "diffbind_significant_FDR05.tsv")
write.table(sig_results, sig_path, sep = "\t", row.names = FALSE, quote = FALSE)
cat("Significant sites (FDR < 0.05):", nrow(sig_results), "\n")

# Save DBA object
save(dba_obj, file = file.path(output_dir, "diffbind_dba_object.RData"))

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------
cat("Generating plots...\n")

# --- MA plot ---
pdf(file.path(output_dir, "diffbind_MA_plot.pdf"), width = 8, height = 6)
dba.plotMA(dba_obj, method = method)
dev.off()

# --- PCA plot ---
pdf(file.path(output_dir, "diffbind_PCA_plot.pdf"), width = 8, height = 6)
dba.plotPCA(dba_obj, DBA_CONDITION, label = DBA_ID)
dev.off()

# --- Correlation heatmap ---
pdf(file.path(output_dir, "diffbind_correlation_heatmap.pdf"), width = 8, height = 8)
dba.plotHeatmap(dba_obj)
dev.off()

# --- Volcano plot (custom ggplot2) ---
if (nrow(results_df) > 0) {
  results_df$neg_log10_FDR <- -log10(results_df$FDR)
  results_df$significant <- ifelse(results_df$FDR < 0.05,
    ifelse(results_df$Fold > 0, "Up", "Down"), "NS")

  # Label top sites
  top_n <- 20
  top_sites <- head(results_df[order(results_df$FDR), ], top_n)

  volcano <- ggplot(results_df, aes(x = Fold, y = neg_log10_FDR, color = significant)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey60")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
    labs(
      title = "Differential Binding — Volcano Plot",
      x = "log2 Fold Change",
      y = "-log10(FDR)",
      color = "Significance"
    ) +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom")

  ggsave(file.path(output_dir, "diffbind_volcano_plot.pdf"),
         volcano, width = 8, height = 6)
}

# --- Binding affinity heatmap for significant sites ---
if (nrow(sig_results) > 0) {
  pdf(file.path(output_dir, "diffbind_binding_heatmap.pdf"), width = 8, height = 10)
  tryCatch(
    dba.plotHeatmap(dba_obj, report = db_results, correlations = FALSE),
    error = function(e) {
      cat("Warning: Could not generate binding heatmap:", conditionMessage(e), "\n")
    }
  )
  dev.off()
}

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
cat("\n=== DiffBind Analysis Summary ===\n")
cat("Total sites analyzed:", nrow(results_df), "\n")
cat("Significant sites (FDR < 0.05):", nrow(sig_results), "\n")
if (nrow(sig_results) > 0) {
  cat("  Gained binding:", sum(sig_results$Fold > 0), "\n")
  cat("  Lost binding:  ", sum(sig_results$Fold < 0), "\n")
}
cat("Output directory:", output_dir, "\n")
cat("=== DiffBind analysis complete ===\n")
