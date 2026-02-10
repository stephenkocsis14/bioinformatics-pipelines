#!/usr/bin/env Rscript
# 16_enrichment.R — clusterProfiler ORA + fgsea GSEA on scRNA-seq results
#
# Workflow:
#   1. Load FindAllMarkers cluster markers (from step 11)
#   2. Load pseudobulk DE results per cell type (from step 10)
#   3. GO/KEGG/Reactome ORA on cluster markers
#   4. fgsea GSEA on pseudobulk DE results (per cell type)
#   5. Save dotplots, enrichment tables per cell type/cluster
#
# Usage: Rscript 16_enrichment.R [config_path]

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
    library(dplyr)
})

# Load org DB dynamically
org_db_name <- cfg$ORG_DB
if (is.null(org_db_name) || org_db_name == "") {
    org_db_name <- if (cfg$GENOME %in% c("human", "Human", "hg38", "GRCh38")) "org.Hs.eg.db" else "org.Mm.eg.db"
}
library(org_db_name, character.only = TRUE)

kegg_org <- cfg$KEGG_ORG
if (is.null(kegg_org) || kegg_org == "") {
    kegg_org <- if (cfg$GENOME %in% c("human", "Human", "hg38", "GRCh38")) "hsa" else "mmu"
}

cat("=== Enrichment Analysis (scRNA-seq) ===\n")

# ── Setup ─────────────────────────────────────────────────────────────────────
outdir <- file.path(cfg$OUTPUT_DIR, "16_enrichment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ────────────────────────────────────────────────────────────────
padj_cutoff <- as.numeric(cfg$ENRICH_PADJ_CUTOFF %||% 0.05)
enrich_ont  <- strsplit(cfg$ENRICH_ONT %||% "BP,MF,CC", ",")[[1]]
gsea_nperm  <- as.integer(cfg$GSEA_NPERM %||% 10000)
lfc_cutoff  <- as.numeric(cfg$DE_LFC_CUTOFF %||% 0.5)
species     <- if (kegg_org == "hsa") "Homo sapiens" else "Mus musculus"

cat(sprintf("padj cutoff: %g\n", padj_cutoff))
cat(sprintf("GO ontologies: %s\n", paste(enrich_ont, collapse = ", ")))
cat(sprintf("GSEA nperm: %d\n", gsea_nperm))
cat(sprintf("Organism: %s (%s)\n", species, kegg_org))

# ── Helper: convert gene symbols to Entrez ───────────────────────────────────
symbols_to_entrez <- function(gene_symbols) {
    # Try SYMBOL first, then ENSEMBL
    mapped <- tryCatch(
        bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db_name),
        error = function(e) {
            tryCatch(
                bitr(gene_symbols, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org_db_name),
                error = function(e2) data.frame(FROM = character(0), ENTREZID = character(0))
            )
        }
    )
    return(mapped)
}

# ── Helper: run ORA for a gene list ──────────────────────────────────────────
run_ora <- function(sig_genes, bg_genes, label, out_path) {
    cat(sprintf("  ORA for %s: %d sig genes, %d background\n", label, length(sig_genes), length(bg_genes)))
    dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

    # Convert to Entrez
    sig_entrez <- symbols_to_entrez(sig_genes)
    bg_entrez <- symbols_to_entrez(bg_genes)

    if (nrow(sig_entrez) < 5) {
        cat(sprintf("    Fewer than 5 genes mapped to Entrez, skipping ORA for %s\n", label))
        return()
    }

    cat(sprintf("    Mapped to Entrez: %d / %d\n", nrow(sig_entrez), length(sig_genes)))

    # GO ORA
    for (ont in enrich_ont) {
        ont_clean <- trimws(ont)
        tryCatch({
            ego <- enrichGO(gene = sig_entrez$ENTREZID,
                             universe = bg_entrez$ENTREZID,
                             OrgDb = org_db_name,
                             ont = ont_clean,
                             pAdjustMethod = "BH",
                             pvalueCutoff = padj_cutoff)
            if (!is.null(ego) && nrow(ego@result) > 0) {
                write.table(ego@result, file.path(out_path, paste0("go_", tolower(ont_clean), "_ora.tsv")),
                            sep = "\t", quote = FALSE, row.names = FALSE)
                n_sig_terms <- sum(ego@result$p.adjust < padj_cutoff)
                cat(sprintf("    GO %s: %d significant terms\n", ont_clean, n_sig_terms))

                if (n_sig_terms > 0) {
                    pdf(file.path(out_path, paste0("go_", tolower(ont_clean), "_dotplot.pdf")), width = 10, height = 8)
                    print(dotplot(ego, showCategory = 20, title = paste("GO", ont_clean, "—", label)))
                    dev.off()
                }
            }
        }, error = function(e) cat(sprintf("    GO %s failed: %s\n", ont_clean, conditionMessage(e))))
    }

    # KEGG ORA
    tryCatch({
        ekegg <- enrichKEGG(gene = sig_entrez$ENTREZID,
                             universe = bg_entrez$ENTREZID,
                             organism = kegg_org,
                             pvalueCutoff = padj_cutoff)
        if (!is.null(ekegg) && nrow(ekegg@result) > 0) {
            write.table(ekegg@result, file.path(out_path, "kegg_ora.tsv"),
                        sep = "\t", quote = FALSE, row.names = FALSE)
            n_sig <- sum(ekegg@result$p.adjust < padj_cutoff)
            cat(sprintf("    KEGG: %d significant pathways\n", n_sig))

            if (n_sig > 0) {
                pdf(file.path(out_path, "kegg_dotplot.pdf"), width = 10, height = 8)
                print(dotplot(ekegg, showCategory = 20, title = paste("KEGG —", label)))
                dev.off()
            }
        }
    }, error = function(e) cat(sprintf("    KEGG failed: %s\n", conditionMessage(e))))

    # Reactome ORA
    if (requireNamespace("ReactomePA", quietly = TRUE)) {
        tryCatch({
            library(ReactomePA)
            ereact <- enrichPathway(gene = sig_entrez$ENTREZID,
                                    universe = bg_entrez$ENTREZID,
                                    organism = if (kegg_org == "hsa") "human" else "mouse",
                                    pvalueCutoff = padj_cutoff)
            if (!is.null(ereact) && nrow(ereact@result) > 0) {
                write.table(ereact@result, file.path(out_path, "reactome_ora.tsv"),
                            sep = "\t", quote = FALSE, row.names = FALSE)
                n_sig <- sum(ereact@result$p.adjust < padj_cutoff)
                cat(sprintf("    Reactome: %d significant pathways\n", n_sig))

                if (n_sig > 0) {
                    pdf(file.path(out_path, "reactome_dotplot.pdf"), width = 10, height = 8)
                    print(dotplot(ereact, showCategory = 20, title = paste("Reactome —", label)))
                    dev.off()
                }
            }
        }, error = function(e) cat(sprintf("    Reactome failed: %s\n", conditionMessage(e))))
    }
}

# ── Helper: run fgsea GSEA on ranked gene list ───────────────────────────────
run_gsea <- function(de_df, stat_col, gene_col, label, out_path) {
    cat(sprintf("  GSEA for %s (stat=%s)\n", label, stat_col))
    dir.create(out_path, recursive = TRUE, showWarnings = FALSE)

    if (!stat_col %in% colnames(de_df)) {
        cat(sprintf("    Column '%s' not found, trying alternatives...\n", stat_col))
        # Try common alternatives
        alt_cols <- c("stat", "log2FoldChange", "logFC", "avg_log2FC", "t")
        stat_col <- alt_cols[alt_cols %in% colnames(de_df)][1]
        if (is.na(stat_col)) {
            cat("    No suitable statistic column found, skipping GSEA\n")
            return()
        }
        cat(sprintf("    Using column: %s\n", stat_col))
    }

    # Build ranked list
    de_ranked <- de_df[!is.na(de_df[[stat_col]]), ]
    gene_entrez <- symbols_to_entrez(de_ranked[[gene_col]])

    if (nrow(gene_entrez) < 20) {
        cat(sprintf("    Too few genes mapped for GSEA (%d), skipping\n", nrow(gene_entrez)))
        return()
    }

    # Merge stats with Entrez IDs
    gene_entrez$stat_val <- de_ranked[[stat_col]][match(gene_entrez[[1]], de_ranked[[gene_col]])]
    ranks <- setNames(gene_entrez$stat_val, gene_entrez$ENTREZID)
    ranks <- sort(ranks, decreasing = TRUE)
    ranks <- ranks[!duplicated(names(ranks))]

    # MSigDB Hallmark gene sets
    msigdb_h <- msigdbr(species = species, category = "H")
    pathways_h <- split(as.character(msigdb_h$entrez_gene), msigdb_h$gs_name)
    pathways_h <- lapply(pathways_h, unique)

    tryCatch({
        fgsea_h <- fgsea(pathways = pathways_h, stats = ranks, nperm = gsea_nperm)
        fgsea_h <- fgsea_h[order(fgsea_h$pval), ]

        # Convert leadingEdge to character for writing
        fgsea_out <- fgsea_h
        fgsea_out$leadingEdge <- sapply(fgsea_out$leadingEdge, function(x) paste(x, collapse = ","))
        write.table(fgsea_out, file.path(out_path, "fgsea_hallmark.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)

        n_sig <- sum(fgsea_h$padj < padj_cutoff, na.rm = TRUE)
        cat(sprintf("    Hallmark GSEA: %d significant pathways\n", n_sig))

        # GSEA table plot
        if (n_sig > 0) {
            topUp <- fgsea_h[ES > 0][head(order(pval), n = 10), pathway]
            topDown <- fgsea_h[ES < 0][head(order(pval), n = 10), pathway]
            topPathways <- c(topUp, rev(topDown))

            if (length(topPathways) > 0) {
                pdf(file.path(out_path, "fgsea_hallmark_table.pdf"), width = 14, height = max(4, 0.4 * length(topPathways)))
                plotGseaTable(pathways_h[topPathways], ranks, fgsea_h, gseaParam = 0.5)
                dev.off()
            }
        }
    }, error = function(e) cat(sprintf("    Hallmark GSEA failed: %s\n", conditionMessage(e))))

    # MSigDB C2 KEGG gene sets
    tryCatch({
        msigdb_c2 <- msigdbr(species = species, category = "C2", subcategory = "CP:KEGG")
        pathways_c2 <- split(as.character(msigdb_c2$entrez_gene), msigdb_c2$gs_name)
        pathways_c2 <- lapply(pathways_c2, unique)

        fgsea_c2 <- fgsea(pathways = pathways_c2, stats = ranks, nperm = gsea_nperm)
        fgsea_c2 <- fgsea_c2[order(fgsea_c2$pval), ]
        fgsea_c2_out <- fgsea_c2
        fgsea_c2_out$leadingEdge <- sapply(fgsea_c2_out$leadingEdge, function(x) paste(x, collapse = ","))
        write.table(fgsea_c2_out, file.path(out_path, "fgsea_kegg.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        cat(sprintf("    KEGG GSEA: %d significant pathways\n", sum(fgsea_c2$padj < padj_cutoff, na.rm = TRUE)))
    }, error = function(e) cat(sprintf("    KEGG GSEA failed: %s\n", conditionMessage(e))))

    # MSigDB C5 GO gene sets (BP)
    tryCatch({
        msigdb_c5 <- msigdbr(species = species, category = "C5", subcategory = "GO:BP")
        pathways_c5 <- split(as.character(msigdb_c5$entrez_gene), msigdb_c5$gs_name)
        pathways_c5 <- lapply(pathways_c5, unique)

        fgsea_c5 <- fgsea(pathways = pathways_c5, stats = ranks, nperm = gsea_nperm)
        fgsea_c5 <- fgsea_c5[order(fgsea_c5$pval), ]
        fgsea_c5_out <- fgsea_c5
        fgsea_c5_out$leadingEdge <- sapply(fgsea_c5_out$leadingEdge, function(x) paste(x, collapse = ","))
        write.table(fgsea_c5_out, file.path(out_path, "fgsea_gobp.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        cat(sprintf("    GO:BP GSEA: %d significant pathways\n", sum(fgsea_c5$padj < padj_cutoff, na.rm = TRUE)))
    }, error = function(e) cat(sprintf("    GO:BP GSEA failed: %s\n", conditionMessage(e))))
}

# ═══════════════════════════════════════════════════════════════════════════════
# Part 1: ORA on FindAllMarkers cluster markers
# ═══════════════════════════════════════════════════════════════════════════════
cat("\n=== Part 1: ORA on Cluster Markers (FindAllMarkers) ===\n")

markers_file <- file.path(cfg$OUTPUT_DIR, "11_de_findmarkers", "all_markers.tsv")
if (file.exists(markers_file)) {
    all_markers <- read.delim(markers_file, stringsAsFactors = FALSE)
    cat(sprintf("Loaded %d markers from FindAllMarkers\n", nrow(all_markers)))

    # Background: all tested genes
    bg_genes <- unique(all_markers$gene)

    # ORA per cluster
    clusters <- unique(all_markers$cluster)
    ora_dir <- file.path(outdir, "ora_cluster_markers")
    dir.create(ora_dir, recursive = TRUE, showWarnings = FALSE)

    for (cl in clusters) {
        cl_safe <- gsub("[^A-Za-z0-9_.-]", "_", as.character(cl))
        cat(sprintf("\n  Cluster: %s\n", cl))

        sig_genes <- all_markers %>%
            filter(cluster == cl, p_val_adj < padj_cutoff, avg_log2FC > 0) %>%
            pull(gene) %>%
            unique()

        if (length(sig_genes) < 5) {
            cat(sprintf("    Too few significant markers (%d), skipping\n", length(sig_genes)))
            next
        }

        run_ora(sig_genes, bg_genes, paste0("Cluster_", cl),
                file.path(ora_dir, paste0("cluster_", cl_safe)))
    }
} else {
    cat("WARNING: FindAllMarkers output not found, skipping cluster marker ORA\n")
}

# ═══════════════════════════════════════════════════════════════════════════════
# Part 2: GSEA on Pseudobulk DE results
# ═══════════════════════════════════════════════════════════════════════════════
cat("\n=== Part 2: GSEA on Pseudobulk DE Results ===\n")

pb_dir <- file.path(cfg$OUTPUT_DIR, "10_de_pseudobulk")
if (dir.exists(pb_dir)) {
    # Find all DESeq2 result files per cell type
    ct_dirs <- list.dirs(pb_dir, full.names = TRUE, recursive = FALSE)
    gsea_dir <- file.path(outdir, "gsea_pseudobulk")
    dir.create(gsea_dir, recursive = TRUE, showWarnings = FALSE)

    for (ct_path in ct_dirs) {
        ct_name <- basename(ct_path)
        deseq2_file <- file.path(ct_path, "deseq2_results.tsv")

        if (!file.exists(deseq2_file)) next

        cat(sprintf("\n  Cell type: %s\n", ct_name))
        de_df <- read.delim(deseq2_file, stringsAsFactors = FALSE)

        if (nrow(de_df) < 50) {
            cat(sprintf("    Too few genes (%d), skipping GSEA\n", nrow(de_df)))
            next
        }

        # GSEA using DESeq2 stat column
        run_gsea(de_df, "stat", "gene", ct_name,
                 file.path(gsea_dir, ct_name))

        # Also run ORA on significant genes from pseudobulk DE
        sig_genes <- de_df %>%
            filter(!is.na(padj), padj < padj_cutoff, abs(log2FoldChange) > lfc_cutoff) %>%
            pull(gene) %>%
            unique()

        if (length(sig_genes) >= 5) {
            run_ora(sig_genes, de_df$gene,
                    paste0("PB_DE_", ct_name),
                    file.path(gsea_dir, ct_name, "ora"))
        }
    }
} else {
    cat("WARNING: Pseudobulk DE output not found, skipping GSEA\n")
}

# ═══════════════════════════════════════════════════════════════════════════════
# Part 3: ORA on FindMarkers group comparisons (within cell types)
# ═══════════════════════════════════════════════════════════════════════════════
cat("\n=== Part 3: ORA on FindMarkers Group Comparisons ===\n")

fm_group_dir <- file.path(cfg$OUTPUT_DIR, "11_de_findmarkers", "group_comparisons")
if (dir.exists(fm_group_dir)) {
    de_files <- list.files(fm_group_dir, pattern = "^de_.*\\.tsv$", full.names = TRUE)
    ora_group_dir <- file.path(outdir, "ora_group_comparisons")

    for (de_file in de_files) {
        ct_name <- sub("^de_", "", sub("\\.tsv$", "", basename(de_file)))
        cat(sprintf("\n  Group comparison: %s\n", ct_name))

        de_df <- read.delim(de_file, stringsAsFactors = FALSE)

        # Upregulated genes
        up_genes <- de_df %>%
            filter(p_val_adj < padj_cutoff, avg_log2FC > 0) %>%
            pull(gene) %>%
            unique()

        if (length(up_genes) >= 5) {
            run_ora(up_genes, de_df$gene,
                    paste0(ct_name, "_up"),
                    file.path(ora_group_dir, ct_name, "up"))
        }

        # Downregulated genes
        down_genes <- de_df %>%
            filter(p_val_adj < padj_cutoff, avg_log2FC < 0) %>%
            pull(gene) %>%
            unique()

        if (length(down_genes) >= 5) {
            run_ora(down_genes, de_df$gene,
                    paste0(ct_name, "_down"),
                    file.path(ora_group_dir, ct_name, "down"))
        }

        # GSEA on FindMarkers results
        if (nrow(de_df) >= 50) {
            run_gsea(de_df, "avg_log2FC", "gene", ct_name,
                     file.path(ora_group_dir, ct_name, "gsea"))
        }
    }
} else {
    cat("WARNING: FindMarkers group comparison output not found, skipping\n")
}

cat("\n=== Enrichment Analysis Complete ===\n")
