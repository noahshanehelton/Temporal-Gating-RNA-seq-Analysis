
# ------------------------------
#Clear workspace and load libraries 
# ------------------------------
# Clear workspace 
rm(list = ls()) 
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(scales)
  library(tidyr)
})

# Load Data 
Nuc_over_cyto <- read.csv("Source_data_upregulated_nuclear_cytoplasmic_enrichment.csv")
early <- read.csv("SourceData_DESeq2_Early.csv")
late <- read.csv("SourceData_DESeq2_Late.csv")

# 1. Filter Early: Up + Sig + Protein Coding
early_up <- early %>%
  filter(
    padj < 0.05, 
    log2FoldChange >= 0.585,
    gene_biotype == "protein_coding",
    !is.na(gene_name),        # Drop formal NA
    gene_name != ""           # Drop empty strings  
  ) %>%
  select(gene_name, log2FC_early = log2FoldChange, padj_early = padj)

# 2. Filter Late: Up + Sig + Protein Coding
late_up <- late %>%
  filter(
    padj < 0.05, 
    log2FoldChange >= 0.585,
    gene_biotype == "protein_coding",
    !is.na(gene_name),        # Drop formal NA
    gene_name != ""           # Drop empty strings   
  ) %>%
  select(gene_name, log2FC_late = log2FoldChange, padj_late = padj)


# 1. Full Join the two UP-regulated, protein-coding lists
# This keeps genes that are in Early-only, Late-only, OR both.
merged_timing <- full_join(early_up, late_up, by = "gene_name")

# 2. Apply Greedy Timing Logic
# If it has an Early value, it's "Early". 
# If it ONLY has a Late value, it's "Late".
merged_timing <- merged_timing %>%
  mutate(Timing = case_when(
    !is.na(log2FC_early) ~ "Early",  # Greedy: Catches 'Early-only' AND 'Both'
    !is.na(log2FC_late)  ~ "Late"   # Only catches what's left (Late-only)
  ))

# 3. Final Merge with your Localization data
final_df <- Nuc_over_cyto %>%
  inner_join(merged_timing, by = "gene_name")

# Check the distribution
table(final_df$Timing)
write.csv(final_df, file = 'Source_Data_Localization_Timing_merged_df.csv', row.names = FALSE)

theme_pub <- theme_classic(base_size = 20) +
  theme(
    text = element_text(family = "sans"),
    axis.text = element_text(color = "black", size = 30),
    axis.title = element_text(size = 32, color = "black"),
    axis.line = element_line(linewidth = 1, color = "black"),
    axis.ticks = element_line(linewidth = 1, color = "black"),
    legend.position = "none",
    plot.title = element_blank()
  )

final_df$Timing <- factor(final_df$Timing, levels = c("Early", "Late"))
p_polished <- ggplot(final_df, aes(x = Timing, y = As_log2_nuc_cyto)) +
  # Reference line at 0
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_boxplot(aes(fill = Timing), 
               outlier.shape = NA, 
               alpha = 0.4, 
               width = 0.6, 
               color = "black", 
               linewidth = 0.8) +
  geom_point(aes(fill = Localization, alpha = Localization), 
             position = position_jitter(width = 0.15, seed = 42), 
             size = 3, 
             shape = 21, 
             color = "black", 
             stroke = 0.3) +
  
  scale_fill_manual(values = c(
    "Early" = "#6BAED6",           
    "Late"  = "#FC9272",           
    "Nuclear Enriched" = "#CB181D", 
    "Cyto Enriched"    = "#2171B5", 
    "Balanced/Intermediate" = "grey70" 
  )) +
  
  scale_alpha_manual(values = c(
    "Nuclear Enriched" = 1, 
    "Cyto Enriched" = 1, 
    "Balanced/Intermediate" = 0.3
  )) +
  
  # Labels and Theme
  labs(y = expression(Log[2] * "(Nuc / Cyto)"), x = NULL) +
  theme_pub +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1) 
  )

print(p_polished)


ggsave('Early_Late_vs_nuc_cyto_low_threshold.png', plot = p_polished, dpi = 600, height = 8, width = 4)


# ------------------------------
# 4. Statistical Analysis
# ------------------------------

# Display summary stats
print("Summary Statistics by Timing Group:")
summary_stats <- final_df %>%
  group_by(Timing) %>%
  summarize(
    count = n(),
    mean_enrich = mean(As_log2_nuc_cyto, na.rm = TRUE),
    median_enrich = median(As_log2_nuc_cyto, na.rm = TRUE),
    sd_enrich = sd(As_log2_nuc_cyto, na.rm = TRUE),
    .groups = 'drop'
  )
print(summary_stats)

# Perform t-test 
t_test_result <- t.test(As_log2_nuc_cyto ~ Timing, data = final_df)
print(t_test_result)


sessionInfo()








