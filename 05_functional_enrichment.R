# ============================================================
# STEP 5: Functional Enrichment Analysis
# GO Biological Process + KEGG Pathway enrichment
# Input:  DE_significant.csv from Step 3
# Output: Enrichment tables + plots
# ============================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)   # Change for other organisms (see notes below)
  library(enrichplot)
  library(ggplot2)
  library(dplyr)
})

# ============================================================
# USER CONFIG
# ============================================================
DE_DIR    <- "results/DE"
PLOT_DIR  <- "results/plots"
OUT_DIR   <- "results/enrichment"

# Organism DB:
#  Human:  org.Hs.eg.db   (Homo sapiens)
#  Mouse:  org.Mm.eg.db   (Mus musculus)
#  Rat:    org.Rn.eg.db   (Rattus norvegicus)
#  Zebra:  org.Dr.eg.db   (Danio rerio)
ORG_DB    <- org.Hs.eg.db
KEGG_ORG  <- "hsa"   # hsa=human, mmu=mouse, rno=rat, dre=zebrafish

PADJ_CUTOFF <- 0.05
LFC_CUTOFF  <- 1.0
ENRICH_PADJ <- 0.05
MIN_GENESET <- 10
MAX_GENESET <- 500
# ============================================================

dir.create(OUT_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("==============================================\n")
cat(" RNA-seq Pipeline | Step 5: Enrichment\n")
cat("==============================================\n\n")

# ---- Load DE results ----
cat("[1/6] Loading DE results...\n")
res_df <- read.csv(file.path(DE_DIR, "DE_all_genes.csv"))
sig_df <- read.csv(file.path(DE_DIR, "DE_significant.csv"))

cat(sprintf("  Significant genes: %d\n", nrow(sig_df)))

# ---- Convert Gene Symbols to Entrez IDs ----
cat("[2/6] Converting gene IDs...\n")

gene_convert <- function(genes, from = "SYMBOL") {
  bitr(genes,
       fromType = from,
       toType   = "ENTREZID",
       OrgDb    = ORG_DB)
}

# Background (universe) = all tested genes
universe_map <- tryCatch(
  gene_convert(res_df$gene),
  error = function(e) {
    cat("  Warning: could not convert all universe genes.\n")
    data.frame(SYMBOL = character(), ENTREZID = character())
  }
)

# Significant genes (UP + DOWN)
sig_map <- tryCatch(
  gene_convert(sig_df$gene),
  error = function(e) {
    cat("  Warning: could not convert significant genes.\n")
    data.frame(SYMBOL = character(), ENTREZID = character())
  }
)

# For GSEA: ranked list (all genes by LFC)
ranked_df <- res_df %>%
  filter(!is.na(log2FoldChange)) %>%
  left_join(universe_map, by = c("gene" = "SYMBOL")) %>%
  filter(!is.na(ENTREZID)) %>%
  arrange(desc(log2FoldChange))

gene_list <- setNames(ranked_df$log2FoldChange, ranked_df$ENTREZID)
gene_list <- sort(gene_list, decreasing = TRUE)

cat(sprintf("  Significant mapped: %d / %d\n", nrow(sig_map), nrow(sig_df)))
cat(sprintf("  Universe mapped:    %d / %d\n", nrow(universe_map), nrow(res_df)))

if (nrow(sig_map) < 5) {
  cat("  Too few genes mapped. Check gene ID format (SYMBOL vs ENSEMBL vs ENTREZ).\n")
  quit(save = "no")
}

# ============================================================
# GO Enrichment (Over-representation Analysis — ORA)
# ============================================================
cat("[3/6] GO enrichment (ORA)...\n")

ego <- enrichGO(
  gene          = sig_map$ENTREZID,
  universe      = universe_map$ENTREZID,
  OrgDb         = ORG_DB,
  ont           = "BP",            # BP, MF, CC, or "ALL"
  pAdjustMethod = "BH",
  pvalueCutoff  = ENRICH_PADJ,
  qvalueCutoff  = 0.2,
  readable      = TRUE,
  minGSSize     = MIN_GENESET,
  maxGSSize     = MAX_GENESET
)

if (!is.null(ego) && nrow(ego) > 0) {
  write.csv(as.data.frame(ego), file.path(OUT_DIR, "GO_BP_enrichment.csv"), row.names = FALSE)
  cat(sprintf("  GO BP terms found: %d\n", nrow(ego)))

  # Dot plot
  p_go_dot <- dotplot(ego, showCategory = 20, title = "GO Biological Process") +
    theme(axis.text.y = element_text(size = 9))
  ggsave(file.path(PLOT_DIR, "06_GO_dotplot.pdf"), p_go_dot, width = 9, height = 8)
  ggsave(file.path(PLOT_DIR, "06_GO_dotplot.png"), p_go_dot, width = 9, height = 8, dpi = 300)

  # Bar plot
  p_go_bar <- barplot(ego, showCategory = 20, title = "GO Biological Process") +
    theme(axis.text.y = element_text(size = 9))
  ggsave(file.path(PLOT_DIR, "07_GO_barplot.pdf"), p_go_bar, width = 10, height = 8)
  ggsave(file.path(PLOT_DIR, "07_GO_barplot.png"), p_go_bar, width = 10, height = 8, dpi = 300)

  # Gene-Concept Network
  tryCatch({
    p_cnet <- cnetplot(ego, showCategory = 5, colorEdge = TRUE,
                       foldChange = setNames(sig_df$log2FoldChange, sig_df$gene))
    ggsave(file.path(PLOT_DIR, "08_GO_cnetplot.pdf"), p_cnet, width = 10, height = 9)
    ggsave(file.path(PLOT_DIR, "08_GO_cnetplot.png"), p_cnet, width = 10, height = 9, dpi = 300)
    cat("  Saved: GO cnet plot\n")
  }, error = function(e) cat("  Note: cnetplot skipped.\n"))

  cat("  GO plots saved.\n")
} else {
  cat("  No significant GO terms found.\n")
}

# ============================================================
# KEGG Pathway Enrichment (ORA)
# ============================================================
cat("[4/6] KEGG enrichment (ORA)...\n")

ekegg <- tryCatch(
  enrichKEGG(
    gene          = sig_map$ENTREZID,
    universe      = universe_map$ENTREZID,
    organism      = KEGG_ORG,
    pAdjustMethod = "BH",
    pvalueCutoff  = ENRICH_PADJ,
    minGSSize     = MIN_GENESET,
    maxGSSize     = MAX_GENESET
  ),
  error = function(e) { cat("  KEGG failed (check internet connection).\n"); NULL }
)

if (!is.null(ekegg) && nrow(ekegg) > 0) {
  write.csv(as.data.frame(ekegg), file.path(OUT_DIR, "KEGG_enrichment.csv"), row.names = FALSE)
  cat(sprintf("  KEGG pathways found: %d\n", nrow(ekegg)))

  p_kegg <- dotplot(ekegg, showCategory = 20, title = "KEGG Pathway Enrichment")
  ggsave(file.path(PLOT_DIR, "09_KEGG_dotplot.pdf"), p_kegg, width = 9, height = 8)
  ggsave(file.path(PLOT_DIR, "09_KEGG_dotplot.png"), p_kegg, width = 9, height = 8, dpi = 300)
  cat("  KEGG plots saved.\n")
} else {
  cat("  No significant KEGG pathways found.\n")
}

# ============================================================
# Gene Set Enrichment Analysis (GSEA) — uses all ranked genes
# ============================================================
cat("[5/6] GSEA (GO)...\n")

gsea_go <- tryCatch(
  gseGO(
    geneList      = gene_list,
    OrgDb         = ORG_DB,
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = ENRICH_PADJ,
    verbose       = FALSE,
    minGSSize     = MIN_GENESET,
    maxGSSize     = MAX_GENESET
  ),
  error = function(e) { cat("  GSEA GO failed.\n"); NULL }
)

if (!is.null(gsea_go) && nrow(gsea_go) > 0) {
  write.csv(as.data.frame(gsea_go), file.path(OUT_DIR, "GSEA_GO_results.csv"), row.names = FALSE)
  cat(sprintf("  GSEA GO terms: %d\n", nrow(gsea_go)))

  p_gsea <- dotplot(gsea_go, showCategory = 20, split = ".sign",
                    title = "GSEA GO Biological Process") +
    facet_grid(. ~ .sign)
  ggsave(file.path(PLOT_DIR, "10_GSEA_GO_dotplot.pdf"), p_gsea, width = 12, height = 9)
  ggsave(file.path(PLOT_DIR, "10_GSEA_GO_dotplot.png"), p_gsea, width = 12, height = 9, dpi = 300)
  cat("  GSEA plots saved.\n")
} else {
  cat("  No significant GSEA GO terms found.\n")
}

# ============================================================
# Summary Report
# ============================================================
cat("[6/6] Writing summary...\n")

summary_lines <- c(
  "=== Functional Enrichment Summary ===",
  paste("Date:", Sys.time()),
  paste("Significant genes input:", nrow(sig_df)),
  paste("Genes successfully mapped:", nrow(sig_map)),
  "",
  paste("GO BP terms (ORA):", if (!is.null(ego)) nrow(ego) else 0),
  paste("KEGG pathways (ORA):", if (!is.null(ekegg)) nrow(ekegg) else 0),
  paste("GSEA GO terms:", if (!is.null(gsea_go)) nrow(gsea_go) else 0)
)

writeLines(summary_lines, file.path(OUT_DIR, "enrichment_summary.txt"))
cat(paste(summary_lines, collapse="\n"), "\n")
cat("\nAll enrichment results saved to:", OUT_DIR, "\n")
cat("All plots saved to:", PLOT_DIR, "\n")
