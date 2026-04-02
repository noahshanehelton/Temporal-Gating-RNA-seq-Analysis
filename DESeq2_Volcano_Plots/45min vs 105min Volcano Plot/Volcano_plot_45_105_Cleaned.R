# ==============================================================================
# 1. Setup & Libraries
# ==============================================================================
rm(list = ls()) 
library(tidyverse)
library(DESeq2)
library(EnhancedVolcano)
library(ggrepel) 

# ==============================================================================
# 2. Data Loading & Preprocessing (FULL EXPERIMENT)
# ==============================================================================
counts_raw <- read.csv("counts_matrix_counts_columns_renamed.csv", check.names = FALSE)
counts_raw <- counts_raw %>% dplyr::select(where(~ !all(is.na(.))))
rownames(counts_raw) <- counts_raw$gene_id

# Select all timepoints (0-105)
count_matrix <- counts_raw %>%
  dplyr::select(starts_with(c("0min", "15min", "30min", "45min", "75min", "105min"))) %>%
  as.matrix()

# Basic pre-filtering
keep <- rowSums(count_matrix >= 10) >= 3
count_matrix <- count_matrix[keep, ]
storage.mode(count_matrix) <- "integer"

# Construct Metadata: SETTING 45 AS THE REFERENCE LEVEL
colData <- data.frame(
  row.names = colnames(count_matrix),
  Time = factor(rep(c("0", "15", "30", "45", "75", "105"), each = 3),
                levels = c("45", "0", "15", "30", "75", "105")), # 45 is first = Reference
  Rep = factor(rep(1:3, 6))
)

# ==============================================================================
# 3. DESeq2 Analysis (apeglm compatible)
# ==============================================================================
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = colData,
                              design = ~ Time)

dds <- DESeq(dds)

# resultsNames(dds) will now show "Time_105_vs_45"
res_shrunk <- lfcShrink(dds, 
                        coef = "Time_105_vs_45", 
                        type = "apeglm")

# Merge results, filter for protein coding, and REMOVE NAs
res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("gene_id") %>%
  left_join(counts_raw[, c("gene_id", "gene_name", "gene_biotype")], by = "gene_id") %>%
  filter(gene_biotype == 'protein_coding') %>%
  filter(!is.na(padj)) 

rownames(res_df) <- res_df$gene_id

# ==============================================================================
# 4. Visualization (Volcano Plot: 105 vs 45)
# ==============================================================================

GOI <- c('DNAJB6', 'DNAJA4', 'BAG3', 'HSPH1', 'IL1B', 'CCL4L2', 'TFF1')

keyvals <- rep('grey80', nrow(res_df))
names(keyvals) <- rownames(res_df)
is_significant <- which(res_df$log2FoldChange > 0.585 & res_df$padj < 0.05)
keyvals[is_significant] <- '#FC9272'

p_base <- EnhancedVolcano(
  res_df,
  lab = "", x = 'log2FoldChange', y = 'padj',
  colCustom = keyvals,
  drawConnectors = FALSE, gridlines.major = FALSE, gridlines.minor = FALSE,
  legendPosition = 'none', pCutoff = 0.05, FCcutoff = 0.585,
  title = NULL, subtitle = NULL, caption = NULL
) +
  labs(x = expression(Log[2]("105/45")), y = expression(-Log[10]("padj"))) +
  theme(
    axis.text = element_text(color = "black", size = 24),
    axis.title = element_text(color = "black", size = 30),
    panel.background = element_blank(),
    axis.line = element_line(colour = "black")
  )

# Add Labels with nudges
df_goi <- res_df %>% 
  filter(gene_name %in% GOI) %>%
  mutate(
    nudge_x = case_when(gene_name == "DNAJB6" ~ -5.0, gene_name == "CCL4L2" ~ 1.5, TRUE ~ 0),
    nudge_y = case_when(gene_name == "DNAJB6" ~ 3.5, gene_name == "IL1B" ~ 0.7, TRUE ~ 0)
  )

p_final <- p_base +
  geom_label_repel(
    data = df_goi,
    aes(x = log2FoldChange, y = -log10(padj), label = gene_name),
    nudge_x = df_goi$nudge_x, nudge_y = df_goi$nudge_y,
    box.padding = 1.0, point.padding = 0.3, size = 7.5, 
    fill = "white", segment.color = "black", max.overlaps = Inf, force = 2
  )

print(p_final)

#Count Upregulate: 
sum(res_df$log2FoldChange > 0.585 & res_df$padj < 0.05, na.rm = TRUE)

# ==============================================================================
# 5. Save
# ==============================================================================
source_data <- res_df %>%
  dplyr::select(gene_id, gene_name, gene_biotype, baseMean, log2FoldChange, lfcSE, pvalue, padj) %>%
  arrange(padj)

write.csv(source_data, "SourceData_DESeq2_Late.csv", row.names = FALSE)


ggsave("Volcano_plot_105_45apeglm.png", 
       plot = p_final, 
       width = 5, height = 8, dpi = 600)
