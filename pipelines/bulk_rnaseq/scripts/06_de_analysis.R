#!/usr/bin/env Rscript
# 06_de_analysis.R — Differential Expression with DESeq2, edgeR, limma-voom
# Usage: Rscript 06_de_analysis.R [config_path]

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")

# Resolve script directory for sourcing
script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()

# Source config parser
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

# Libraries
suppressPackageStartupMessages({
    library(DESeq2)
    library(edgeR)
    library(limma)
    library(VennDiagram)
})

cat("=== Differential Expression Analysis ===\n")

# Setup output
outdir <- file.path(cfg$OUTPUT_DIR, "06_de_analysis")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read data
counts <- read.delim(file.path(cfg$OUTPUT_DIR, "04_featurecounts", "counts_matrix_clean.txt"),
                     row.names = 1, check.names = FALSE)
metadata <- read.delim(cfg$SAMPLE_SHEET, stringsAsFactors = FALSE)
rownames(metadata) <- metadata$sample_id

# Ensure sample order matches
common_samples <- intersect(colnames(counts), metadata$sample_id)
counts <- counts[, common_samples]
metadata <- metadata[common_samples, ]

# Filter low-count genes
keep <- rowSums(counts >= 10) >= ncol(counts) / 2
counts_filtered <- counts[keep, ]
cat(sprintf("Genes after filtering: %d / %d\n", nrow(counts_filtered), nrow(counts)))

# --- DESeq2 ---
cat("\n--- DESeq2 ---\n")
dds <- DESeqDataSetFromMatrix(countData = counts_filtered,
                               colData = metadata,
                               design = as.formula(cfg$DE_DESIGN_FORMULA))
dds <- DESeq(dds)
res_deseq2 <- results(dds, contrast = c("group", cfg$DE_CONTRAST_NUMERATOR, cfg$DE_CONTRAST_DENOMINATOR))
res_deseq2_df <- as.data.frame(res_deseq2)
res_deseq2_df$gene <- rownames(res_deseq2_df)
write.table(res_deseq2_df, file.path(outdir, "deseq2_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("DESeq2 significant (padj < %s): %d\n", cfg$DE_PADJ_CUTOFF,
            sum(res_deseq2_df$padj < cfg$DE_PADJ_CUTOFF, na.rm = TRUE)))

# Save normalized counts
norm_counts <- counts(dds, normalized = TRUE)
write.table(as.data.frame(norm_counts), file.path(outdir, "deseq2_normalized_counts.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

# Save VST-transformed data for visualization
vsd <- vst(dds, blind = FALSE)
saveRDS(vsd, file.path(outdir, "vsd.rds"))
saveRDS(dds, file.path(outdir, "dds.rds"))

# --- edgeR ---
cat("\n--- edgeR ---\n")
group <- factor(metadata$group)
dge <- DGEList(counts = counts_filtered, group = group)
dge <- calcNormFactors(dge)
design <- model.matrix(~ group)
dge <- estimateDisp(dge, design)
fit_edger <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit_edger, coef = 2)
res_edger <- topTags(qlf, n = Inf)$table
res_edger$gene <- rownames(res_edger)
write.table(res_edger, file.path(outdir, "edger_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("edgeR significant (FDR < %s): %d\n", cfg$DE_PADJ_CUTOFF,
            sum(res_edger$FDR < cfg$DE_PADJ_CUTOFF, na.rm = TRUE)))

# --- limma-voom ---
cat("\n--- limma-voom ---\n")
v <- voom(dge, design, plot = FALSE)
fit_limma <- lmFit(v, design)
fit_limma <- eBayes(fit_limma)
res_limma <- topTable(fit_limma, coef = 2, number = Inf, sort.by = "P")
res_limma$gene <- rownames(res_limma)
write.table(res_limma, file.path(outdir, "limma_voom_results.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("limma-voom significant (adj.P.Val < %s): %d\n", cfg$DE_PADJ_CUTOFF,
            sum(res_limma$adj.P.Val < cfg$DE_PADJ_CUTOFF, na.rm = TRUE)))

# --- Venn Diagram ---
sig_deseq2 <- rownames(res_deseq2)[!is.na(res_deseq2$padj) & res_deseq2$padj < cfg$DE_PADJ_CUTOFF]
sig_edger <- res_edger$gene[res_edger$FDR < cfg$DE_PADJ_CUTOFF]
sig_limma <- res_limma$gene[res_limma$adj.P.Val < cfg$DE_PADJ_CUTOFF]

pdf(file.path(outdir, "venn_de_methods.pdf"), width = 8, height = 8)
venn.plot <- venn.diagram(
    x = list(DESeq2 = sig_deseq2, edgeR = sig_edger, `limma-voom` = sig_limma),
    filename = NULL,
    fill = c("#E41A1C", "#377EB8", "#4DAF4A"),
    alpha = 0.5,
    main = "DE Genes Overlap (3 Methods)"
)
grid::grid.draw(venn.plot)
dev.off()

# Consensus DE genes (found by all 3 methods)
consensus <- Reduce(intersect, list(sig_deseq2, sig_edger, sig_limma))
write.table(data.frame(gene = consensus), file.path(outdir, "consensus_de_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("\nConsensus DE genes (all 3 methods): %d\n", length(consensus)))

cat("\n=== DE Analysis Complete ===\n")
