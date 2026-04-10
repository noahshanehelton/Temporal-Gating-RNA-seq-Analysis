# ------------------------------
# 1. Setup and Libraries
# ------------------------------
rm(list = ls())

library(DESeq2)
library(apeglm)
library(ggplot2)
library(ggrepel)
library(EnhancedVolcano)

# ------------------------------
# 2. Load and Prepare Data
# ------------------------------
# Load counts 
Total_counts <- read.csv("all_counts.csv", row.names = 1)

# Select specific samples
selected_cols <- c("As_Total_3_20", "As_Total_2_14", "As_Total_1_23",
                   "Un_Total_1_12", "Un_Total_2_11", "Un_Total_3_22")
Total_counts_clean <- Total_counts[, selected_cols]

# Filter: keep genes with >=10 reads in all samples
keep <- rowSums(Total_counts_clean >= 10) >= 3
Total_counts_clean <- Total_counts_clean[keep, ]

# Create Metadata (Conditions)
Total_conditions <- data.frame(
  row.names = colnames(Total_counts_clean),
  condition = factor(c(rep("As", 3), rep("Un", 3)))
)

# Set Reference Level
Total_conditions$condition <- relevel(Total_conditions$condition, ref = "Un")

# ------------------------------
# 3. Run DESeq2
# ------------------------------
# Create DESeq object
dds_Total <- DESeqDataSetFromMatrix(
  countData = Total_counts_clean,
  colData = Total_conditions,
  design = ~ condition
)

# Run Analysis
dds_Total <- DESeq(dds_Total)

# ------------------------------
# 4. Results Processing & Shrinkage
# ------------------------------
# Apply LFC shrinkage (apeglm)
res_Total_shrunk <- lfcShrink(dds_Total, coef = "condition_As_vs_Un", type = "apeglm")

# Convert to data frame and clean
res_Total_df <- as.data.frame(res_Total_shrunk)
res_Total_df <- subset(res_Total_df, !is.na(padj)) # Remove NA padj

# Add Gene IDs and Names for annotation
res_Total_df$gene_id <- rownames(res_Total_df)

# Prepare annotation map (ensure Total_counts has gene_name)
Total_counts$gene_id <- rownames(Total_counts)
res_Total_annot <- merge(
  res_Total_df, 
  Total_counts[, c("gene_id", "gene_name", "gene_type")], 
  by = "gene_id", 
  all.x = TRUE
)

# Save Results
#write.csv(res_Total_annot, "DESeq2_Total_As_vs_Un_results.csv", row.names = FALSE)

# ------------------------------
# 5. Plotting Volcano plot 
# ------------------------------

# 1. Update GOI and rename PPP1R15A to GADD34
GOI <- c('HSPA1A', 'HSPA1B','JUN', 'HMOX1', 'DNAJB1', 'NEAT1', 'GAPDH',
         'GADD34', 'FOS', 'ZFP36','DNAJA4', 'DNAJB6', 'PNLDC1', 'CHRNA2')

res_Total_annot$gene_name[res_Total_annot$gene_name == 'PPP1R15A'] <- 'GADD34'

keyvals <- ifelse(
  res_Total_annot$log2FoldChange > 0.585 & res_Total_annot$padj < 0.05, '#009E73', # Upregulated
  'grey' # Everything else (Downregulated or Not Significant)
)
names(keyvals)[keyvals == '#009E73'] <- 'Upregulated'
names(keyvals)[keyvals == 'grey'] <- 'NS / Downregulated'

# 2. Update the Plot Call
p_base <- EnhancedVolcano(
  res_Total_annot,
  lab = "", 
  x = 'log2FoldChange',
  y = 'padj',
  selectLab = GOI,               
  colCustom = keyvals,           
  colAlpha = 0.6,
  pCutoff = 0.05,
  #FCcutoff = 1,
  FCcutoff = 0.585,
  drawConnectors = FALSE,
  boxedLabels = FALSE,
  axisLabSize = 28,
  gridlines.major = FALSE,
  gridlines.minor = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL
) +
  labs(
    x = expression(Log[2]("As/Un")),
    y = expression(-Log[10]("padj"))
  ) +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.caption = element_blank(), 
    axis.text = element_text(size = 60, color = "black"), 
    axis.title = element_text(size = 32, color = "black"),
    legend.text.align = 0
  )
df_goi <- res_Total_annot[res_Total_annot$gene_name %in% GOI, ]

p <- p_base +
  geom_label_repel(
    data = df_goi,
    aes(x = log2FoldChange, y = -log10(padj), label = gene_name),
    box.padding = 1.0,
    point.padding = 0.3,
    label.size = 0.3,
    size = 6.5,
    fill = "white",
    segment.size = 0.7,
    segment.color = "black",
    max.overlaps = Inf,
    force = 3
  )

print(p)

# ------------------------------
# 6. Save Final Plot
# ------------------------------
# ggsave(
#   filename = "Volcano_plot_total_Un_vs_As_apelgm_shrunk.png", 
#   plot = p, 
#   width = 10, 
#   height =7, 
#   dpi = 600
# )
sum(res_Total_annot$log2FoldChange >= 0.585 & res_Total_annot$padj < 0.05 & res_Total_annot$gene_type == 'protein_coding', na.rm = TRUE)
sum(res_Total_annot$log2FoldChange <= -0.585 & res_Total_annot$padj <= 0.05 & res_Total_annot$gene_type == 'protein_coding', na.rm = TRUE)

sessionInfo()
