#!/bin/bash
# ============================================================
# STEP 1: Download Raw Counts from GEO
# Usage: bash 01_download_geo.sh GSE123456
# ============================================================

set -e

GEO_ID=${1:-"GSE123456"}
OUTDIR="data/raw"

echo "============================================"
echo " RNA-seq Pipeline | GEO Download"
echo " Accession: $GEO_ID"
echo "============================================"

mkdir -p $OUTDIR

echo "[1/3] Downloading GSE object via GEOquery..."
Rscript -e "
library(GEOquery)
gse <- getGEO('$GEO_ID', GSEMatrix=TRUE, getGPL=FALSE)
saveRDS(gse, file='$OUTDIR/${GEO_ID}_gse.rds')
cat('Done.\n')
"

echo "[2/3] Downloading supplementary count files..."
Rscript -e "
library(GEOquery)
getGEOSuppFiles('$GEO_ID', baseDir='$OUTDIR')
cat('Done.\n')
"

echo "[3/3] Decompressing files..."
find $OUTDIR/$GEO_ID -name "*.gz" -exec gunzip -f {} \;
find $OUTDIR/$GEO_ID -name "*.tar" -exec tar -xf {} -C $OUTDIR/$GEO_ID \;

echo "✅ Done! Files saved in: $OUTDIR/$GEO_ID/"
echo "Next: Run 02_prepare_counts.R"
