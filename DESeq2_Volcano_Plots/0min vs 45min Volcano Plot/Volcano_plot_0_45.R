# ==============================================================================
# 1. Setup & Libraries
# ==============================================================================
rm(list = ls()) 
library(tidyverse)
library(DESeq2)
library(EnhancedVolcano)
library(ggrepel) 

# ==============================================================================
# 2. Data Loading & Preprocessing
# ==============================================================================
counts_raw <- read.csv("counts_matrix_counts_columns_renamed.csv", check.names = FALSE)

# Clean and set row names immediately to prevent index mismatching later
counts_raw <- counts_raw %>% dplyr::select(where(~ !all(is.na(.))))
rownames(counts_raw) <- counts_raw$gene_id

# Select only the specific timepoint columns
count_matrix <- counts_raw %>%
  dplyr::select(starts_with(c("0min", "15min", "30min", "45min", "75min", "105min"))) %>%
  as.matrix()

# Basic pre-filtering of the matrix
keep <- rowSums(count_matrix >= 10) >= 3
count_matrix <- count_matrix[keep, ]
storage.mode(count_matrix) <- "integer"

# Construct Metadata
colData <- data.frame(
  row.names = colnames(count_matrix),
  Time = factor(rep(c("0", "15", "30", "45", "75", "105"), each = 3),
                levels = c("0", "15", "30", "45", "75", "105")),
  Rep = factor(rep(1:3, 6))
)
# ==============================================================================
# 3. DESeq2 Analysis
# ==============================================================================
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = colData,
                              design = ~ Time)

# Run Differential Expression
dds <- DESeq(dds)

# Apply apeglm shrinkage for the 45 vs 0 contrast
res_shrunk <- lfcShrink(dds, 
                        coef = "Time_45_vs_0", 
                        type = "apeglm")

# Merge with gene metadata (filtering for protein coding)
res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("gene_id") %>%
  left_join(counts_raw[, c("gene_id", "gene_name", "gene_biotype")], by = "gene_id") %>%
  filter(gene_biotype == 'protein_coding')%>% 
  filter(!is.na(padj))

rownames(res_df) <- res_df$gene_id

# ==============================================================================
# 4. Export Source Data (45min vs 0min)
# ==============================================================================

source_data <- res_df %>%
  dplyr::select(gene_id, gene_name, gene_biotype, baseMean, log2FoldChange, lfcSE, pvalue, padj) %>%
  arrange(padj)

# write.csv(source_data, "SourceData_DESeq2_45min_vs_0min_apeglm_shrunk.csv", row.names = FALSE)

# ==============================================================================
# 5. Visualization (Volcano Plot)
# ==============================================================================
GOI <- c('DNAJB1', 'JUN', 'HMOX1', 'FOS', 'HSPA1A', 'CLC', 'MT1X', 'MAP3K7CL')

# Define Custom Colors
keyvals <- rep('grey80', nrow(res_df))
names(keyvals) <- rownames(res_df)
# Highlight significant upregulated genes
is_significant <- which(res_df$log2FoldChange > 0.585 & res_df$padj < 0.05)
keyvals[is_significant] <- '#6BAED6'

p_base <- EnhancedVolcano(
  res_df,
  lab = "", 
  x = 'log2FoldChange',
  y = 'padj',
  colCustom = keyvals,
  drawConnectors = FALSE,
  gridlines.major = FALSE,
  gridlines.minor = FALSE,
  legendPosition = 'none',
  pCutoff = 0.05,
  FCcutoff = 0.585,
  title = NULL, subtitle = NULL, caption = NULL
) +
  labs(
    x = expression(Log[2]("45/0")),
    y = expression(-Log[10]("padj"))
  ) +
  theme(
    axis.text = element_text(color = "black", size = 24),
    axis.title = element_text(color = "black", size = 30)
  )

# Add Labels
df_goi <- res_df %>% filter(gene_name %in% GOI)

p_final <- p_base +
  geom_label_repel(
    data = df_goi,
    aes(x = log2FoldChange, y = -log10(padj), label = gene_name),
    box.padding = 1.0, point.padding = 0.3,
    size = 7.5, fill = "white", segment.color = "black",
    max.overlaps = Inf
  )

print(p_final)



#count Upregulated 
sum(res_df$log2FoldChange > 0.585 & res_df$padj < 0.05, na.rm = TRUE)


# ==============================================================================
# 5. Export Source Data
# ==============================================================================
source_data <- res_df %>%
  dplyr::select(gene_id, gene_name, gene_biotype, baseMean, log2FoldChange, lfcSE, pvalue, padj) %>%
  arrange(padj)

write.csv(source_data, "SourceData_DESeq2_Early.csv", row.names = FALSE)

ggsave("Volcano_plot_45_0_apeglm.png", 
       plot = p_final, 
       width = 5, height = 8, dpi = 600)