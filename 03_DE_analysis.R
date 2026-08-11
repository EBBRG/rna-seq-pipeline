# ============================================================
# STEP 3: Differential Expression Analysis with DESeq2
# Input:  dds_raw.rds from Step 2
# Output: DE results tables (all genes + significant)
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tibble)
})

# ============================================================
# USER CONFIG
# ============================================================
INDIR         <- "data/processed"
OUTDIR        <- "results/DE"
CONTROL_GROUP <- "control"
TREAT_GROUP   <- "treatment"
PADJ_CUTOFF   <- 0.05
LFC_CUTOFF    <- 1.0    # |log2FoldChange| threshold
# ============================================================

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

cat("==============================================\n")
cat(" RNA-seq Pipeline | Step 3: DE Analysis\n")
cat("==============================================\n\n")

# ---- Load DESeqDataSet ----
cat("[1/5] Loading data...\n")
dds <- readRDS(file.path(INDIR, "dds_raw.rds"))
cat(sprintf("  Genes: %d | Samples: %d\n", nrow(dds), ncol(dds)))

# ---- Run DESeq2 ----
cat("[2/5] Running DESeq2 (this may take a few minutes)...\n")
dds <- DESeq(dds)

# ---- Extract Results ----
cat("[3/5] Extracting results...\n")
res <- results(
  dds,
  contrast  = c("condition", TREAT_GROUP, CONTROL_GROUP),
  alpha     = PADJ_CUTOFF
)

# Shrink LFC for better visualization (apeglm method)
res_shrunk <- tryCatch(
  lfcShrink(dds,
            coef = paste0("condition_", TREAT_GROUP, "_vs_", CONTROL_GROUP),
            type = "apeglm"),
  error = function(e) {
    cat("  Note: apeglm shrinkage failed, using ashr instead.\n")
    lfcShrink(dds,
              contrast = c("condition", TREAT_GROUP, CONTROL_GROUP),
              type = "ashr")
  }
)

# ---- Summary ----
cat("[4/5] Summary of results:\n")
summary(res)

# ---- Save Results ----
cat("[5/5] Saving results...\n")

# All genes with stats
res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(
    significant = padj < PADJ_CUTOFF & abs(log2FoldChange) >= LFC_CUTOFF,
    direction   = case_when(
      significant & log2FoldChange > 0 ~ "UP",
      significant & log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "NS"
    )
  )

# Significant genes only
sig_df <- res_df %>% filter(significant)

# Up/Down separately
up_genes   <- sig_df %>% filter(direction == "UP")
down_genes <- sig_df %>% filter(direction == "DOWN")

# Write to files
write.csv(res_df,     file.path(OUTDIR, "DE_all_genes.csv"),     row.names = FALSE)
write.csv(sig_df,     file.path(OUTDIR, "DE_significant.csv"),   row.names = FALSE)
write.csv(up_genes,   file.path(OUTDIR, "DE_upregulated.csv"),   row.names = FALSE)
write.csv(down_genes, file.path(OUTDIR, "DE_downregulated.csv"), row.names = FALSE)

# Normalized counts (VST) for visualization
vst_counts <- assay(vst(dds, blind = FALSE))
write.csv(vst_counts, file.path(INDIR, "counts_vst.csv"))

# Save objects
saveRDS(dds,      file.path(INDIR, "dds_final.rds"))
saveRDS(res_df,   file.path(OUTDIR, "res_df.rds"))

cat(sprintf("\n Results Summary:\n"))
cat(sprintf("  Total genes tested:  %d\n", nrow(res_df)))
cat(sprintf("  Significant (total): %d\n", nrow(sig_df)))
cat(sprintf("  Upregulated:         %d\n", nrow(up_genes)))
cat(sprintf("  Downregulated:       %d\n", nrow(down_genes)))
cat(sprintf("\n  Criteria: padj < %s & |LFC| >= %s\n", PADJ_CUTOFF, LFC_CUTOFF))
cat("\nNext step: Run 04_visualization.R\n")
