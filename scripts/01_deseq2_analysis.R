# ============================================================
# 01_deseq2_analysis.R
# Differential expression analysis: osteoblasts under hyperglycaemia
#
# Input:  counts.csv  (gene x sample raw counts, genes as rownames)
#         metadata.csv (sample sheet with 'condition' column)
# Output: volcano_plot.png
# ============================================================

library(DESeq2)
library(ggplot2)
library(ggrepel)

# --- Load data ----------------------------------------------------------------
counts   <- read.csv("counts.csv",   row.names = 1)
metadata <- read.csv("metadata.csv", row.names = 1)

# Sanity check: count matrix columns must match metadata rows, in order.
# DESeq2 will not error if these are misaligned — it will silently
# compute the wrong comparison. Always verify.
stopifnot(all(colnames(counts) == rownames(metadata)))

# --- Build DESeq2 object ------------------------------------------------------
# design = ~ condition tells DESeq2 to model expression as a function of
# the 'condition' variable. Reference level defaults to alphabetical
# ('control' before 'high_glucose'), which is what we want here.
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = metadata,
  design    = ~ condition
)

# --- Pre-filter low-count genes -----------------------------------------------
# Drop genes with fewer than 10 reads across all samples. Improves statistical
# power and reduces multiple-testing burden.
keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]

# --- Run differential expression ---------------------------------------------
# Single call performs: size-factor normalisation, dispersion estimation,
# negative-binomial model fitting, and Wald testing.
dds <- DESeq(dds)

# --- Extract and order results -----------------------------------------------
res        <- results(dds)
res_df     <- as.data.frame(res)
res_df     <- res_df[order(res_df$padj), ]
res_df$gene        <- rownames(res_df)
res_df$significant <- res_df$padj < 0.1 & !is.na(res_df$padj)

cat("\n--- Top 10 differentially expressed genes ---\n")
print(head(res_df, 10))

# --- Volcano plot ------------------------------------------------------------
p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue), color = significant)) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = c("grey70", "#E24B4A")) +
  geom_text_repel(
    data = subset(res_df, significant),
    aes(label = gene),
    size = 3, max.overlaps = 20
  ) +
  geom_vline(xintercept = c(-1, 1),         linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05),     linetype = "dashed", color = "grey40") +
  theme_minimal() +
  labs(
    title = "Osteoblast high glucose vs control",
    x     = "log2 fold change",
    y     = "-log10(p-value)"
  )

ggsave("volcano_plot.png", plot = p, width = 8, height = 6, dpi = 300)

cat("\nVolcano plot saved to volcano_plot.png\n")
