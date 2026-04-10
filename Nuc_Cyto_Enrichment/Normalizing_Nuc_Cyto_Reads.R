# ------------------------------
# 1. Setup and Libraries
# ------------------------------
rm(list = ls())
library(DESeq2)
library(apeglm)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(scales)
library(tidyr)


# ------------------------------
#Stressed
# ------------------------------

# Load counts and subset As Nuc/Cyto Ones for normalziation via DEseq2
Total_counts <- read.csv("all_counts.csv", row.names = 1)
colnames(Total_counts)
Counts <- Total_counts[, c("As_Nuc_1_15", "As_Nuc_2_8", "As_Nuc_3_7",
                           "As_Cyto_1_26", "As_Cyto_2_30", "As_Cyto_3_28")]
keep <- rowSums(Counts > 10) >= 3   
Counts <- Counts[keep, ]

Total_conditions <- data.frame(
  row.names = colnames(Counts),
  condition = factor(c(rep("As_Nuc", 3), rep("As_Cyto", 3)))
)

Total_conditions$condition <- relevel(Total_conditions$condition, ref = "As_Nuc")
# ------------------------------
# 3. Get normalized counts for DESeq 
# ------------------------------
# Create DESeq object
dds_Total <- DESeqDataSetFromMatrix(countData = Counts,
                                    colData = Total_conditions,
                                    design = ~ condition)

# 2. Estimate size factors for normalization
dds_Total <- estimateSizeFactors(dds_Total)


norm_counts <- counts(dds_Total, normalized = TRUE)

# Calculate means and enrichment
df_nuc_vs_cyto <- data.frame(
  gene_id = rownames(norm_counts), # Store rownames as a column for joining
  NucReads = rowMeans(norm_counts[, grep("Nuc", colnames(norm_counts))]),
  CytoReads = rowMeans(norm_counts[, grep("Cyto", colnames(norm_counts))])
) %>%
  mutate(
    log2_Nuc_over_Cyto = log2((NucReads + 1) / (CytoReads + 1)),
  )

#Add back gene names for readability 
gene_metadata <- Total_counts %>%
  mutate(gene_id = rownames(.)) %>%
  select(gene_id, gene_name, gene_type)

df_nuc_vs_cyto <- df_nuc_vs_cyto %>%
  left_join(gene_metadata, by = "gene_id")



# ------------------------------
#Unstressed
# ------------------------------

# Load counts and subset Un Nuc/Cyto Ones for normalziation via DEseq2
Un_Total_counts <- read.csv("all_counts.csv", row.names = 1)
colnames(Un_Total_counts)
Un_Counts <- Un_Total_counts[, c("Un_Nuc_1_18", "Un_Nuc_3_10",
                           "Un_Cyto_1_19",  "Un_Cyto_3_24")]
Un_keep <- rowSums(Counts > 10) >= 2   
Un_Counts <- Un_Counts[Un_keep, ]

Un_Total_conditions <- data.frame(
  row.names = colnames(Un_Counts),
  condition = factor(c(rep("Un_Nuc", 2), rep("Un_Cyto", 2)))
)

Un_Total_conditions$condition <- relevel(Un_Total_conditions$condition, ref = "Un_Nuc")

# ------------------------------
# 3. Get normalized counts for DESeq 
# ------------------------------
# Create DESeq object
Un_dds_Total <- DESeqDataSetFromMatrix(countData = Un_Counts,
                                    colData = Un_Total_conditions,
                                    design = ~ condition)

# 2. Estimate size factors for normalization
Un_dds_Total <- estimateSizeFactors(Un_dds_Total)


Un_norm_counts <- counts(Un_dds_Total, normalized = TRUE)

# Calculate means and enrichment
Un_df_nuc_vs_cyto <- data.frame(
  gene_id = rownames(Un_norm_counts), 
  NucReads = rowMeans(Un_norm_counts[, grep("Nuc", colnames(Un_norm_counts))]),
  CytoReads = rowMeans(Un_norm_counts[, grep("Cyto", colnames(Un_norm_counts))])
) %>%
  mutate(
    log2_Nuc_over_Cyto = log2((NucReads + 1) / (CytoReads + 1)),
  )

# ------------------------------
# Merging and saving data
# ------------------------------

# 1. Prefix the Stressed (As) data
df_as_prepped <- df_nuc_vs_cyto %>%
  rename_with(~paste0("As_", .), -gene_id)

# 2. Prefix the Unstressed (Un) data
df_un_prepped <- Un_df_nuc_vs_cyto %>%
  rename_with(~paste0("Un_", .), -gene_id)

# 3. Merge together
Merged_Data <- inner_join(df_as_prepped, df_un_prepped, by = "gene_id")

Final_Subset <- Merged_Data %>%
  select(
    GeneID = gene_id,
    gene_name = As_gene_name,
    As_NucReads = As_NucReads,
    As_CytoReads = As_CytoReads,
    As_log2_nuc_cyto = As_log2_Nuc_over_Cyto,
    Un_NucReads = Un_NucReads,
    Un_CytoReads = Un_CytoReads,
    Un_log2_nuc_cyto = Un_log2_Nuc_over_Cyto
  )

View(Final_Subset)
#write.csv(Final_Subset, file = "As_Un_Nuc_Cyto_Counts.csv", row.names = FALSE)
