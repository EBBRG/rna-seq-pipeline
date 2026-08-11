# ============================================================
# STEP 2: Load & Prepare Raw Count Matrix from GEO
# ============================================================

library(tidyverse)
library(GEOquery)

# ---- USER CONFIG ----
GEO_ID      <- "GSE123456"          # <-- Change this
COUNT_FILE  <- "data/raw/counts.txt" # <-- Path to your count matrix file
# Columns: genes as rows, samples as columns
# If GEO gave you a series matrix, set USE_SERIES_MATRIX=TRUE
USE_SERIES_MATRIX <- FALSE
# ---------------------

dir.create("data/processed", recursive=TRUE, showWarnings=FALSE)

cat("=== Step 2: Loading Count Data ===\n")

if (USE_SERIES_MATRIX) {
  # Load from GEO series matrix
  gse <- readRDS(paste0("data/raw/", GEO_ID, "_gse.rds"))
  eset <- gse[[1]]
  counts <- exprs(eset)
  meta   <- pData(eset)
  cat("Loaded from series matrix.\n")
  
} else {
  # Load from supplementary count file
  counts <- read.delim(COUNT_FILE, row.names=1, check.names=FALSE)
  cat("Loaded count matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")
  
  # ---- Build metadata manually ----
  # IMPORTANT: Edit this to match your sample names and conditions
  meta <- data.frame(
    sample    = colnames(counts),
    condition = c(rep("Control", 3), rep("Treatment", 3)), # <-- EDIT
    row.names = colnames(counts)
  )
}

# ---- QC: Remove low-count genes ----
cat("Before filtering:", nrow(counts), "genes\n")
keep <- rowSums(counts >= 10) >= 3   # keep genes with >=10 counts in >=3 samples
counts_filtered <- counts[keep, ]
cat("After filtering:", nrow(counts_filtered), "genes\n")

# ---- Ensure metadata matches count matrix ----
meta <- meta[colnames(counts_filtered), , drop=FALSE]
stopifnot(all(colnames(counts_filtered) == rownames(meta)))

# ---- Save ----
saveRDS(counts_filtered, "data/processed/counts_filtered.rds")
saveRDS(meta,            "data/processed/metadata.rds")
write.csv(counts_filtered, "data/processed/counts_filtered.csv")
write.csv(meta,            "data/processed/metadata.csv")

cat("\n✅ Count matrix and metadata saved to data/processed/\n")
cat("Next: Run 03_deseq2_DE.R\n")
