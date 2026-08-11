# ============================================================
# STEP 4: Visualization
# Volcano Plot | MA Plot | PCA | Heatmap | Expression Boxplots
# ============================================================

library(DESeq2)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)

# ---- CONFIG ----
PVAL_CUTOFF <- 0.05
LFC_CUTOFF  <- 1.5
TOP_N_GENES <- 50     # number of top DE genes for heatmap
TOP_LABEL   <- 20     # number of genes to label on volcano
# ----------------

dir.create("results/plots", recursive=TRUE, showWarnings=FALSE)

cat("=== Step 4: Visualization ===\n")

# ---- Load ----
dds    <- readRDS("results/DE/dds.rds")
vsd    <- readRDS("results/DE/vsd.rds")
res_df <- readRDS("results/DE/res_df.rds")
meta   <- readRDS("data/processed/metadata.rds")

# ==============================================================
# PLOT 1: Volcano Plot
# ==============================================================
cat("Generating Volcano Plot...\n")

# Label top genes
top_genes <- res_df %>%
  filter(significance != "NS") %>%
  arrange(padj) %>%
  head(TOP_LABEL)

p_volcano <- ggplot(res_df, aes(x=log2FoldChange, y=-log10(pvalue), color=significance)) +
  geom_point(alpha=0.5, size=1.5) +
  scale_color_manual(values=c("UP"="firebrick", "DOWN"="steelblue", "NS"="grey70")) +
  geom_vline(xintercept=c(-LFC_CUTOFF, LFC_CUTOFF), linetype="dashed", color="black", alpha=0.5) +
  geom_hline(yintercept=-log10(PVAL_CUTOFF), linetype="dashed", color="black", alpha=0.5) +
  geom_label_repel(
    data=top_genes,
    aes(label=gene),
    size=3, max.overlaps=20, box.padding=0.3,
    segment.color="grey50", show.legend=FALSE
  ) +
  labs(
    title    = "Volcano Plot",
    subtitle = paste0("Cutoffs: padj<", PVAL_CUTOFF, ", |LFC|>", LFC_CUTOFF),
    x        = "log2 Fold Change",
    y        = "-log10(p-value)",
    color    = "Regulation"
  ) +
  theme_bw(base_size=13) +
  theme(legend.position="right")

ggsave("results/plots/01_volcano_plot.png", p_volcano, width=9, height=7, dpi=300)
cat("  Saved: 01_volcano_plot.png\n")

# ==============================================================
# PLOT 2: MA Plot
# ==============================================================
cat("Generating MA Plot...\n")

p_ma <- ggplot(res_df, aes(x=log10(baseMean+1), y=log2FoldChange, color=significance)) +
  geom_point(alpha=0.4, size=1.2) +
  scale_color_manual(values=c("UP"="firebrick", "DOWN"="steelblue", "NS"="grey70")) +
  geom_hline(yintercept=0, color="black") +
  geom_hline(yintercept=c(-LFC_CUTOFF, LFC_CUTOFF), linetype="dashed", color="black", alpha=0.5) +
  labs(
    title = "MA Plot",
    x     = "log10(Mean Expression + 1)",
    y     = "log2 Fold Change",
    color = "Regulation"
  ) +
  theme_bw(base_size=13)

ggsave("results/plots/02_MA_plot.png", p_ma, width=9, height=6, dpi=300)
cat("  Saved: 02_MA_plot.png\n")

# ==============================================================
# PLOT 3: PCA Plot
# ==============================================================
cat("Generating PCA Plot...\n")

pca_data <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x=PC1, y=PC2, color=condition, label=name)) +
  geom_point(size=5, alpha=0.8) +
  geom_label_repel(size=3, show.legend=FALSE) +
  scale_color_brewer(palette="Set1") +
  labs(
    title = "PCA of Samples (VST-normalized)",
    x     = paste0("PC1: ", percentVar[1], "% variance"),
    y     = paste0("PC2: ", percentVar[2], "% variance"),
    color = "Condition"
  ) +
  theme_bw(base_size=13)

ggsave("results/plots/03_PCA_plot.png", p_pca, width=8, height=6, dpi=300)
cat("  Saved: 03_PCA_plot.png\n")

# ==============================================================
# PLOT 4: Sample Distance Heatmap
# ==============================================================
cat("Generating Sample Distance Heatmap...\n")

sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

ann_col <- data.frame(condition = meta$condition, row.names = rownames(meta))

png("results/plots/04_sample_distance_heatmap.png", width=800, height=700, res=120)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colors,
         annotation_col = ann_col,
         main = "Sample-to-Sample Distance")
dev.off()
cat("  Saved: 04_sample_distance_heatmap.png\n")

# ==============================================================
# PLOT 5: Top DE Genes Heatmap
# ==============================================================
cat("Generating Top DE Genes Heatmap...\n")

top_de_genes <- res_df %>%
  filter(significance != "NS") %>%
  arrange(padj) %>%
  head(TOP_N_GENES) %>%
  pull(gene)

if (length(top_de_genes) >= 2) {
  mat <- assay(vsd)[top_de_genes, ]
  mat_scaled <- t(scale(t(mat)))  # Z-score across samples
  
  ann_col2 <- data.frame(condition = meta$condition, row.names = colnames(mat_scaled))
  
  png("results/plots/05_top_DE_heatmap.png", width=900, height=1100, res=120)
  pheatmap(mat_scaled,
           annotation_col  = ann_col2,
           cluster_rows    = TRUE,
           cluster_cols    = TRUE,
           show_rownames   = TRUE,
           show_colnames   = TRUE,
           color           = colorRampPalette(c("steelblue","white","firebrick"))(100),
           main            = paste0("Top ", TOP_N_GENES, " DE Genes (Z-score)"),
           fontsize_row    = 7)
  dev.off()
  cat("  Saved: 05_top_DE_heatmap.png\n")
} else {
  cat("  Skipping heatmap (too few significant genes)\n")
}

# ==============================================================
# PLOT 6: Expression Boxplots for Top 9 Genes
# ==============================================================
cat("Generating Expression Boxplots...\n")

top9 <- res_df %>%
  filter(significance != "NS") %>%
  arrange(padj) %>%
  head(9) %>%
  pull(gene)

if (length(top9) > 0) {
  vst_df <- as.data.frame(assay(vsd)[top9, , drop=FALSE]) %>%
    rownames_to_column("gene") %>%
    pivot_longer(-gene, names_to="sample", values_to="expression") %>%
    left_join(meta %>% rownames_to_column("sample"), by="sample")
  
  p_box <- ggplot(vst_df, aes(x=condition, y=expression, fill=condition)) +
    geom_boxplot(outlier.shape=NA, alpha=0.7) +
    geom_jitter(width=0.15, size=1.5, alpha=0.8) +
    scale_fill_brewer(palette="Set1") +
    facet_wrap(~gene, scales="free_y", ncol=3) +
    labs(title="Top DE Genes Expression", y="VST Expression", x="Condition") +
    theme_bw(base_size=11) +
    theme(legend.position="none", strip.text=element_text(face="bold"))
  
  ggsave("results/plots/06_top_genes_boxplots.png", p_box, width=12, height=10, dpi=300)
  cat("  Saved: 06_top_genes_boxplots.png\n")
}

cat("\n✅ All plots saved to results/plots/\n")
cat("Next: Run 05_pathway_analysis.py  OR  05_pathway_analysis.R\n")
