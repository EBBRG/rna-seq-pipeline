# RNA-seq Pipeline

### From GEO Raw Counts to Differential Expression, Visualization, and Functional Enrichment
<div align="justify">
A complete, step-by-step RNA-seq analysis pipeline that takes a **raw counts matrix from GEO** and produces differential expression (DESeq2), high-quality visualizations (PCA, volcano, MA, heatmaps), and functional enrichment (GO, KEGG, GSEA)  with a single-command master runner.

Developed and maintained by the **Evo Biology and Bioinformatics Research Group (EBBRG)**, University of Agriculture Faisalabad.

---

![Pipeline overview](docs/figure.jpg)





## Table of Contents

- [Features](#features)
- [Pipeline Overview](#pipeline-overview)
- [Installation](#installation)
- [Usage](#usage)
- [Configuration](#configuration)
- [Required R Packages](#required-r-packages)
- [Output Files](#output-files)
- [Supported Organisms](#supported-organisms)
- [Tips & Troubleshooting](#tips--troubleshooting)
- [Repository Structure](#repository-structure)
- [Citation](#citation)
- [License](#license)
- [Contact](#contact)

---

## Features

- **One-command execution** — `bash run_pipeline.sh GSE123456` runs the whole analysis
- **GEO-native** — downloads raw counts directly from GEO
- **DESeq2 differential expression** — robust normalization, filtering, and DE testing
- **High-quality figures** — PCA, volcano, MA, heatmap, sample-distance
- **Functional enrichment** — GO and KEGG over-representation analysis plus GSEA
- **Modular** — each step is an independent, re-runnable script
- **Configurable** — organism, groups, thresholds all editable at the top of each script

---

## Pipeline Overview

```
GEO (raw counts)
      │
      ▼
[Step 1] 01_download_geo.sh      ← Download counts from GEO/SRA
      │
      ▼
[Step 2] 02_prepare_counts.R     ← Load, clean, filter, build DESeqDataSet
      │
      ▼
[Step 3] 03_DE_analysis.R        ← DESeq2 differential expression
      │
      ▼
[Step 4] 04_visualization.R      ← PCA, Volcano, MA, Heatmap, Sample Distance
      │
      ▼
[Step 5] 05_functional_enrichment.R  ← GO, KEGG (ORA) + GSEA
```

---

## Installation

### Requirements

- R ≥ 4.0
- Bioconductor packages (DESeq2, GEOquery, clusterProfiler, org.*.eg.db)
- R packages: ggplot2, ggrepel, pheatmap, enrichplot, dplyr, tibble, RColorBrewer
- Python 3 with `requests` (GEO download)

### Clone

```bash
git clone https://github.com/EBBRG/rna-seq-pipeline.git
cd rna-seq-pipeline
```

---

## Usage

```bash
# Run the entire pipeline with your GEO accession
bash run_pipeline.sh GSE123456
```

Or run each step individually:

```bash
bash 01_download_geo.sh GSE123456
Rscript 02_prepare_counts.R
Rscript 03_DE_analysis.R
Rscript 04_visualization.R
Rscript 05_functional_enrichment.R
```

---

## Configuration

Edit the **USER CONFIG** block at the top of each R script:

| Parameter | Description | Default |
|---|---|---|
| `GSE_ID` | GEO accession number | `"GSE123456"` |
| `COUNT_FILE` | Path to your raw counts file | `"data/raw/counts.txt"` |
| `CONTROL_GROUP` | Name of control condition | `"control"` |
| `TREAT_GROUP` | Name of treatment condition | `"treatment"` |
| `PADJ_CUTOFF` | Adjusted p-value threshold | `0.05` |

---

## Required R Packages

```r
# Bioconductor
DESeq2, GEOquery, clusterProfiler, org.Hs.eg.db

# CRAN
ggplot2, ggrepel, pheatmap, enrichplot, dplyr, tibble, RColorBrewer

# Python
requests
```

---

## Output Files

| Step | Output |
|---|---|
| 1 | Raw counts downloaded from GEO |
| 2 | Cleaned/filtered count matrix |
| 3 | DESeq2 results table (log2FC, padj) |
| 4 | PCA, volcano, MA, heatmap, sample-distance figures |
| 5 | GO/KEGG enrichment tables and GSEA results |

---

## Supported Organisms

- Human (default, `org.Hs.eg.db`)
- Change the organism database in `05_functional_enrichment.R` for other species (e.g. `org.Mm.eg.db` for mouse)

---

## Tips & Troubleshooting

- **GEO download fails** — ensure internet access and `requests` is installed; the script accepts the accession as an argument
- **No DE genes** — lower `PADJ_CUTOFF` or verify `CONTROL_GROUP`/`TREAT_GROUP` names match your sample annotation
- **Slow heatmaps** — restrict to top variable genes in `04_visualization.R`

---

## Repository Structure

```
rna-seq-pipeline/
│
├── run_pipeline.sh            # Master runner (one command)
├── 01_download_geo.sh         # GEO raw counts download
├── 02_prepare_counts.R        # Load, clean, filter, DESeqDataSet
├── 03_DE_analysis.R           # DESeq2 differential expression
├── 04_visualization.R         # PCA, volcano, MA, heatmap
├── 05_functional_enrichment.R # GO, KEGG, GSEA
├── LICENSE
└── README.md
```

---

## Citation

If you use this pipeline in your research, please cite the EBBRG group and link to this repository:

> Evo Biology and Bioinformatics Research Group (EBBRG). *RNA-seq Pipeline: GEO Raw Counts to Differential Expression, Visualization, and Functional Enrichment.* University of Agriculture Faisalabad. https://github.com/EBBRG/rna-seq-pipeline

---

## License

Released under the **MIT License**. See `LICENSE`.

---

## Contact

**Evo Biology and Bioinformatics Research Group (EBBRG)**
University of Agriculture Faisalabad, Pakistan

For questions, bug reports, or feature requests, please use the GitHub issue tracker.

</div>
