#!/bin/bash
# ============================================================
# MASTER PIPELINE RUNNER
# RNA-seq Analysis: GEO Raw Counts → DE → Visualization
# ============================================================
# Usage:
#   bash run_pipeline.sh GSE123456
#
# Requirements:
#   R packages: DESeq2, GEOquery, clusterProfiler, org.Hs.eg.db,
#               ggplot2, ggrepel, pheatmap, enrichplot, dplyr,
#               tibble, RColorBrewer
#   Python:     requests
# ============================================================

set -e

GSE_ID=${1:-"GSE123456"}
LOG_DIR="logs"
mkdir -p $LOG_DIR

echo ""
echo "=============================================="
echo "   RNA-seq Pipeline | GEO Raw Counts"
echo "   Accession: $GSE_ID"
echo "   Start: $(date)"
echo "=============================================="
echo ""

run_step() {
  local step=$1
  local label=$2
  local cmd=$3
  local log="$LOG_DIR/step${step}.log"

  echo "▶ Step $step: $label"
  eval "$cmd" 2>&1 | tee "$log"

  if [ ${PIPESTATUS[0]} -ne 0 ]; then
    echo "✗ Step $step FAILED. See $log"
    exit 1
  fi
  echo "✓ Step $step complete"
  echo ""
}

# ---- Run Steps ----
run_step 1 "Download GEO data"          "bash 01_download_geo.sh $GSE_ID"
run_step 2 "Prepare count matrix"       "Rscript 02_prepare_counts.R"
run_step 3 "Differential expression"    "Rscript 03_DE_analysis.R"
run_step 4 "Visualization"              "Rscript 04_visualization.R"
run_step 5 "Functional enrichment"      "Rscript 05_functional_enrichment.R"

echo "=============================================="
echo " PIPELINE COMPLETE!"
echo " End: $(date)"
echo ""
echo " Output structure:"
echo "   data/raw/           ← raw downloaded files"
echo "   data/processed/     ← DESeq2 objects, VST counts"
echo "   results/DE/         ← DE gene tables (CSV)"
echo "   results/plots/      ← all plots (PDF + PNG)"
echo "   results/enrichment/ ← GO/KEGG/GSEA results"
echo "   logs/               ← step logs"
echo "=============================================="
