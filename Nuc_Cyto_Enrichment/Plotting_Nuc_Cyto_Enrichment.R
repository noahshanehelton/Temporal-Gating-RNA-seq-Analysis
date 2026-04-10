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
library(stringr)

# ------------------------------
# 2. Load and Prepare Data
# ------------------------------
# Upregulated Genes only: 
DESeq_Total_As_vs_Un <- read.csv("DESeq2_Total_As_vs_Un_results.csv", row.names = 1)
Upregulated <- DESeq_Total_As_vs_Un %>% 
  filter(
    gene_name %in% c('NEAT1', 'GAPDH', 'MALAT1') | 
      (gene_type == "protein_coding" & log2FoldChange > 0.585 & padj < 0.05)
  ) %>%
  arrange(desc(log2FoldChange))

# Load Nuc Cyto and get rid of low abundance reads
counts <- read.csv('all_counts.csv')
colnames(counts)
Nuc_Cyto_counts <- read.csv('As_Un_Nuc_Cyto_Counts.csv') %>%
  filter(As_NucReads > 10, As_CytoReads > 10, Un_NucReads > 10, Un_CytoReads > 10)

Nuc_Cyto_counts <- Nuc_Cyto_counts %>%
  left_join(counts %>% select(Geneid, gene_type), 
            by = c("GeneID" = "Geneid")) %>%
  filter(gene_name %in% c('NEAT1', 'GAPDH', 'MALAT1') |
           gene_type == 'protein_coding' & !str_detect(gene_name, "^MT-"))
# Verify the column was added
colnames(Nuc_Cyto_counts)

# Filter only upregulated and protein coding (Also Keeping MALAT1/NEAT1 & GAPDH as fiduciary references)
Upregulated <- DESeq_Total_As_vs_Un %>% 
  filter(
    gene_name %in% c('NEAT1', 'GAPDH', 'MALAT1') | 
      (gene_type == "protein_coding" & log2FoldChange > 0.585 & padj < 0.05)
  ) %>%
  arrange(desc(log2FoldChange))


# ------------------------------
# 3. Define Nuc Cyto Enrichment for stressed 
# ------------------------------
#Define Nuclear and Cytoplasmic enriched genes 
Stressed_enrichment <- Nuc_Cyto_counts %>%
  mutate( 
    Localization = case_when( 
      As_log2_nuc_cyto > 0.585 ~ "Nuclear Enriched",
      As_log2_nuc_cyto < -0.585 ~ "Cyto Enriched",
      TRUE ~ "Intermediate/Balanced"
    )
  ) %>%
  select(
    GeneID, gene_name, As_NucReads, As_CytoReads, As_log2_nuc_cyto, Localization
  )
# ------------------------------
#  Merge with Upregulated Genes
# ------------------------------
df_plot <- Stressed_enrichment %>%
  inner_join(Upregulated %>% select(gene_name, padj, log2FoldChange), by = "gene_name") %>%
  drop_na()

# Save Source Data: Note that it contains MALAT1, GAPDH, and NEAT1
write.csv(df_plot, 'Source_data_upregulated_nuclear_cytoplasmic_enrichment.csv')



# ------------------------------
#  Plot
# ------------------------------
# Genes to highlight/label in plots
FORCED_LABELS <- c(
  'HSPA1A', 'HSPA1B', 'JUN', 'HMOX1', 'DNAJB1', 'NEAT1', 
  'GAPDH', 'FOS',   'DNAJA4', 'DNAJB6','HSPH1', 'HSP90AB1'
)

# 1. Define every gene's specific coordinates for labeling
label_data <- df_plot %>% 
  filter(gene_name %in% FORCED_LABELS) %>%
  mutate(
    my_nudge_x = case_when(
      gene_name == "HSPH1"    ~ 0.3,   # Positive = Right
      gene_name == "NEAT1"    ~ -0.6,  # Negative = Left
      gene_name == "DNAJB6"    ~ -0.3,
      gene_name == "HSP90AB1" ~ 0.1,
      gene_name == "DNAJA4"   ~ -0.2,
      gene_name == "ZFP36"    ~ -0.8,
      gene_name == "GAPDH"    ~ -0.3,
      gene_name == "MALAT1"   ~ -0.2,
      gene_name == "HMOX1"      ~ 0.1,
      gene_name == "FOS"      ~ -0.5,
      gene_name == "JUN"      ~ -0.3,
      gene_name == "HSPA1A"      ~ 0.4,
      gene_name == "HSPA1B"      ~ -0.3,
      TRUE ~ 0
    ),
    my_nudge_y = case_when(
      gene_name == "HSPH1"    ~ 0.3,   # Positive = Up
      gene_name == "NEAT1"    ~ -0.4,  # Negative = down
      gene_name == "DNAJB6"    ~ 0.3,
      gene_name == "HSP90AB1" ~ 0,
      gene_name == "DNAJA4"   ~ 0.2,
      gene_name == "ZFP36"    ~ 0.2,
      gene_name == "GAPDH"    ~ -0.3,
      gene_name == "MALAT1"   ~ -0.2,
      gene_name == "HMOX1"      ~ 0.1,
      gene_name == "FOS"      ~ 0.1,
      gene_name == "JUN"      ~ 0.1,
      gene_name == "HSPA1A"      ~ 0.1,
      gene_name == "HSPA1B"      ~ 0.1,
      TRUE ~ 0
    )
  )

# Build the Scatter Plot
p_main <- ggplot(df_plot, aes(x = As_CytoReads, y = As_NucReads, color = As_log2_nuc_cyto)) +
  geom_point(alpha = 0.7, size = 4) +
  
  # Log scales for visualization of wide read ranges
  scale_x_log10(labels = trans_format("log10", math_format(10^.x))) +
  scale_y_log10(labels = trans_format("log10", math_format(10^.x))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
  
  # Diverging Gradient Scale: Blue (Cyto) to Red (Nuc)
  scale_color_gradient2(
    low = "blue",        
    high = "red",        
    midpoint = 0,        
    limits = c(-4, 4),   
    oob = squish         
  ) +
  
  labs(
    x = "Normalized Cytoplasmic Reads", 
    y = "Normalized Nuclear Reads", 
    color = expression(Log[2]~(Nuc/Cyto))
  ) +
  
  # Labeling using the manually defined nudge coordinates
  geom_label_repel(
    data = label_data, aes(label = gene_name),
    nudge_x = label_data$my_nudge_x,
    nudge_y = label_data$my_nudge_y,
    size = 6.5, color = "black", fill = "white",
    box.padding = 0.5, point.padding = 0.5, 
    min.segment.length = 0.1
  ) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 34, color = "black"),
    axis.text = element_text(size = 34, color = "black"),
    legend.position = "right", 
    legend.text = element_text(size = 22, color = 'black'),
    legend.title = element_text(size = 28, color = 'black'),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black")
  )+
  coord_cartesian(clip = "off")

p_main

# Save final plot
#ggsave("Nuc_Cyto_Upregulated_Genes_Enrichment_Stressed.png", plot = p_main, width = 14, height = 10, dpi = 600)






# ------------------------------
# 3. Define Nuc Cyto Enrichment for unstressed 
# ------------------------------
#Define Nuclear and Cytoplasmic enriched genes 
Unstressed_enrichment <- Nuc_Cyto_counts %>%
  mutate( 
    Localization_unstressed = case_when( 
      Un_log2_nuc_cyto > 0.585 ~ "Nuclear Enriched",
      Un_log2_nuc_cyto < -0.585 ~ "Cyto Enriched",
      TRUE ~ "Intermediate/Balanced"
    )
  ) %>%
  select(
    gene_name, Un_NucReads, Un_CytoReads, Un_log2_nuc_cyto, Localization_unstressed
  )
# ------------------------------
#  Merge with Upregulated Genes
# ------------------------------
# df_plot <- Unstressed_enrichment %>%
#   full_join(Upregulated %>% select(gene_name, padj, log2FoldChange), by = "gene_name") %>%
#   drop_na()
df_plot <- Unstressed_enrichment
# Save Source Data: Note that it contains MALAT1, GAPDH, and NEAT1
#write.csv(df_plot, 'Source_data_nuclear_cytoplasmic_enrichment_unstressed.csv')



# ------------------------------
#  Plot
# ------------------------------
# Genes to highlight/label in plots
FORCED_LABELS <- c(
  'ANKRD1', 'AZIN1', 'HSP90AB1', 'HSPD1', 'UBC', 'NEAT1', 'MALAT1',
  'GAPDH', 'SOCS3'
)

# 1. Define every gene's specific coordinates for labeling
label_data <- df_plot %>%
  filter(gene_name %in% FORCED_LABELS) %>%
  mutate(
    my_nudge_x = case_when(
      gene_name == "HSPH1"    ~ 0.3,   # Positive = Right
      gene_name == "NEAT1"    ~ -0.6,  # Negative = Left
      gene_name == "DNAJB6"    ~ -0.3,
      gene_name == "HSP90AB1" ~ 0.1,
      gene_name == "DNAJA4"   ~ -0.2,
      gene_name == "ZFP36"    ~ -0.8,
      gene_name == "GAPDH"    ~ -0.3,
      gene_name == "MALAT1"   ~ -0.2,
      gene_name == "HMOX1"      ~ 0.1,
      gene_name == "FOS"      ~ -0.5,
      gene_name == "JUN"      ~ -0.3,
      gene_name == "HSPA1A"      ~ 0.4,
      gene_name == "HSPA1B"      ~ -0.3,
      TRUE ~ 0
    ),
    my_nudge_y = case_when(
      gene_name == "HSPH1"    ~ 0.3,   # Positive = Up
      gene_name == "NEAT1"    ~ -0.4,  # Negative = down
      gene_name == "DNAJB6"    ~ 0.3,
      gene_name == "HSP90AB1" ~ 0,
      gene_name == "DNAJA4"   ~ 0.2,
      gene_name == "ZFP36"    ~ 0.2,
      gene_name == "GAPDH"    ~ -0.3,
      gene_name == "MALAT1"   ~ -0.2,
      gene_name == "HMOX1"      ~ 0.1,
      gene_name == "FOS"      ~ 0.1,
      gene_name == "JUN"      ~ 0.1,
      gene_name == "HSPA1A"      ~ 0.1,
      gene_name == "HSPA1B"      ~ 0.1,
      TRUE ~ 0
    )
  )

# Build the Scatter Plot
p_main <- ggplot(df_plot, aes(x = Un_CytoReads, y = Un_NucReads, color = Un_log2_nuc_cyto)) +
  geom_point(alpha = 0.7, size = 2) +
  
  # Log scales for visualization of wide read ranges
  scale_x_log10(labels = trans_format("log10", math_format(10^.x))) +
  scale_y_log10(labels = trans_format("log10", math_format(10^.x))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
  
  # Diverging Gradient Scale: Blue (Cyto) to Red (Nuc)
  scale_color_gradient2(
    low = "blue",        
    high = "red",        
    midpoint = 0,        
    limits = c(-4, 4),   
    oob = squish         
  ) +
  
  labs(
    x = "Normalized Cytoplasmic Reads", 
    y = "Normalized Nuclear Reads", 
    color = expression(Log[2]~(Nuc/Cyto))
  ) +
  
  # Labeling using the manually defined nudge coordinates
  geom_label_repel(
    data = label_data, aes(label = gene_name),
    nudge_x = label_data$my_nudge_x,
    nudge_y = label_data$my_nudge_y,
    size = 6.5, color = "black", fill = "white",
    box.padding = 0.5, point.padding = 0.5, 
    min.segment.length = 0.1
  ) +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 34, color = "black"),
    axis.text = element_text(size = 34, color = "black"),
    legend.position = "right", 
    legend.text = element_text(size = 22, color = 'black'),
    legend.title = element_text(size = 28, color = 'black'),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black")
  )+
  coord_cartesian(clip = "off")

p_main

# Save final plot
ggsave("Nuc_Cyto_Upregulated_Genes_Enrichment_Unstressed.png", plot = p_main, width = 14, height = 10, dpi = 600)
