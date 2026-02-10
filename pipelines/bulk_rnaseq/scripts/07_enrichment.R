#!/usr/bin/env Rscript
# 07_enrichment.R — GO/KEGG/Reactome enrichment + fgsea GSEA

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(dirname(sys.frame(1)$ofile %||% "."), "..", "config.sh")

script_dir <- if (!is.null(sys.frame(1)$ofile)) dirname(sys.frame(1)$ofile) else getwd()
source(file.path(script_dir, "..", "..", "..", "lib", "parse_config.R"))
cfg <- parse_config(config_path)

suppressPackageStartupMessages({
    library(clusterProfiler)
    library(fgsea)
    library(msigdbr)
    library(ggplot2)
})

# Load org DB dynamically
org_db <- cfg$ORG_DB
if (is.null(org_db) || org_db == "") {
    org_db <- if (cfg$GENOME %in% c("human", "Human", "hg38")) "org.Hs.eg.db" else "org.Mm.eg.db"
}
library(org_db, character.only = TRUE)

kegg_org <- cfg$KEGG_ORG
if (is.null(kegg_org) || kegg_org == "") {
    kegg_org <- if (cfg$GENOME %in% c("human", "Human", "hg38")) "hsa" else "mmu"
}

cat("=== Enrichment Analysis ===\n")

outdir <- file.path(cfg$OUTPUT_DIR, "07_enrichment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read DESeq2 results (primary)
de_results <- read.delim(file.path(cfg$OUTPUT_DIR, "06_de_analysis", "deseq2_results.tsv"))

# Significant genes for ORA
sig_genes <- de_results$gene[!is.na(de_results$padj) & de_results$padj < cfg$ENRICH_PADJ_CUTOFF &
                              abs(de_results$log2FoldChange) > cfg$DE_LFC_CUTOFF]
bg_genes <- de_results$gene

# Convert gene symbols to Entrez IDs
sig_entrez <- bitr(sig_genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org_db)
bg_entrez <- bitr(bg_genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org_db)

cat(sprintf("Significant genes: %d (converted to Entrez: %d)\n", length(sig_genes), nrow(sig_entrez)))

# --- GO Over-Representation ---
cat("\n--- GO ORA ---\n")
for (ont in strsplit(cfg$ENRICH_ONT, ",")[[1]]) {
    ego <- enrichGO(gene = sig_entrez$ENTREZID,
                    universe = bg_entrez$ENTREZID,
                    OrgDb = org_db,
                    ont = trimws(ont),
                    pAdjustMethod = "BH",
                    pvalueCutoff = cfg$ENRICH_PADJ_CUTOFF)
    if (!is.null(ego) && nrow(ego@result) > 0) {
        write.table(ego@result, file.path(outdir, paste0("go_", tolower(ont), "_ora.tsv")),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        pdf(file.path(outdir, paste0("go_", tolower(ont), "_dotplot.pdf")), width = 10, height = 8)
        print(dotplot(ego, showCategory = 20, title = paste("GO", ont, "ORA")))
        dev.off()
        cat(sprintf("  GO %s: %d significant terms\n", ont, sum(ego@result$p.adjust < cfg$ENRICH_PADJ_CUTOFF)))
    }
}

# --- KEGG ORA ---
cat("\n--- KEGG ORA ---\n")
ekegg <- enrichKEGG(gene = sig_entrez$ENTREZID,
                    universe = bg_entrez$ENTREZID,
                    organism = kegg_org,
                    pvalueCutoff = cfg$ENRICH_PADJ_CUTOFF)
if (!is.null(ekegg) && nrow(ekegg@result) > 0) {
    write.table(ekegg@result, file.path(outdir, "kegg_ora.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    pdf(file.path(outdir, "kegg_dotplot.pdf"), width = 10, height = 8)
    print(dotplot(ekegg, showCategory = 20, title = "KEGG ORA"))
    dev.off()
}

# --- Reactome ORA ---
cat("\n--- Reactome ORA ---\n")
if (requireNamespace("ReactomePA", quietly = TRUE)) {
    library(ReactomePA)
    ereact <- enrichPathway(gene = sig_entrez$ENTREZID,
                            universe = bg_entrez$ENTREZID,
                            organism = if (kegg_org == "hsa") "human" else "mouse",
                            pvalueCutoff = cfg$ENRICH_PADJ_CUTOFF)
    if (!is.null(ereact) && nrow(ereact@result) > 0) {
        write.table(ereact@result, file.path(outdir, "reactome_ora.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        pdf(file.path(outdir, "reactome_dotplot.pdf"), width = 10, height = 8)
        print(dotplot(ereact, showCategory = 20, title = "Reactome ORA"))
        dev.off()
    }
}

# --- fgsea GSEA ---
cat("\n--- fgsea GSEA ---\n")
# Create ranked gene list (by stat or log2FC * -log10(pvalue))
de_ranked <- de_results[!is.na(de_results$stat), ]
de_ranked_entrez <- merge(de_ranked, bitr(de_ranked$gene, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org_db),
                          by.x = "gene", by.y = "ENSEMBL")
ranks <- setNames(de_ranked_entrez$stat, de_ranked_entrez$ENTREZID)
ranks <- sort(ranks, decreasing = TRUE)
# Remove duplicates
ranks <- ranks[!duplicated(names(ranks))]

# Get MSigDB gene sets (Hallmark)
species <- if (kegg_org == "hsa") "Homo sapiens" else "Mus musculus"
msigdb_h <- msigdbr(species = species, category = "H")
pathways <- split(msigdb_h$entrez_gene, msigdb_h$gs_name)
pathways <- lapply(pathways, function(x) as.character(unique(x)))

fgsea_res <- fgsea(pathways = pathways, stats = ranks, nperm = cfg$GSEA_NPERM)
fgsea_res <- fgsea_res[order(fgsea_res$pval), ]
# Convert leadingEdge list to character for writing
fgsea_out <- fgsea_res
fgsea_out$leadingEdge <- sapply(fgsea_out$leadingEdge, function(x) paste(x, collapse = ","))
write.table(fgsea_out, file.path(outdir, "fgsea_hallmark.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# GSEA enrichment plot for top pathways
pdf(file.path(outdir, "fgsea_hallmark_table.pdf"), width = 12, height = 8)
topPathwaysUp <- fgsea_res[ES > 0][head(order(pval), n = 10), pathway]
topPathwaysDown <- fgsea_res[ES < 0][head(order(pval), n = 10), pathway]
topPathways <- c(topPathwaysUp, rev(topPathwaysDown))
if (length(topPathways) > 0) {
    print(plotGseaTable(pathways[topPathways], ranks, fgsea_res, gseaParam = 0.5))
}
dev.off()

# C2 (curated gene sets)
msigdb_c2 <- msigdbr(species = species, category = "C2", subcategory = "CP:KEGG")
pathways_c2 <- split(msigdb_c2$entrez_gene, msigdb_c2$gs_name)
pathways_c2 <- lapply(pathways_c2, function(x) as.character(unique(x)))

fgsea_c2 <- fgsea(pathways = pathways_c2, stats = ranks, nperm = cfg$GSEA_NPERM)
fgsea_c2 <- fgsea_c2[order(fgsea_c2$pval), ]
fgsea_c2_out <- fgsea_c2
fgsea_c2_out$leadingEdge <- sapply(fgsea_c2_out$leadingEdge, function(x) paste(x, collapse = ","))
write.table(fgsea_c2_out, file.path(outdir, "fgsea_kegg.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== Enrichment Analysis Complete ===\n")
