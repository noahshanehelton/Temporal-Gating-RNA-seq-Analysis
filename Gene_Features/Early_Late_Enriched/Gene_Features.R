
# ------------------------------
# 1. Setup and Environment
# ------------------------------
rm(list = ls()) 

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)   # Statistics
  library(ggbreak)  # Axis breaks
  library(biomaRt)  # Ensembl annotations
  library(stringr)  # String manipulation
  library(scales)   # Formatting
})

# ------------------------------
# 2. Load and Preprocess Input Data
# ------------------------------
# Load enrichment data generated from DESeq2 pipeline
RNA_Seq_Data <- read.csv("Source_data_upregulated_nuclear_cytoplasmic_enrichment.csv")

# Clean Gene IDs for Ensembl mapping (remove version suffix)
RNA_Seq_Data <- RNA_Seq_Data %>%
  mutate(gene_base = sub("\\..*$", "", GeneID))

# ------------------------------
# 3. BioMart Annotation 
# ------------------------------
options(timeout = 10000)

 
# Connect to Ensembl 
ensembl <- useEnsembl(biomart = "ensembl", 
                      dataset = "hsapiens_gene_ensembl", mirror= 'uswest')

listMarts(ensembl)
#Version: 
# 3a. Identify Principal Transcripts
# Fetch candidates to determine the representative isoform per gene
transcript_candidates <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "ensembl_transcript_id",
    "transcript_length",
    "transcript_is_canonical",
    "transcript_mane_select",
    "external_gene_name"
  ),
  filters = "ensembl_gene_id",
  values = unique(RNA_Seq_Data$gene_base),
  mart = ensembl
)

principal_transcripts <- transcript_candidates %>%
  group_by(ensembl_gene_id) %>%
  mutate(
    is_mane = ifelse(!is.na(transcript_mane_select) & transcript_mane_select != "", 1, 0),
    is_canonical = ifelse(!is.na(transcript_is_canonical) & (transcript_is_canonical == 1), 1, 0)
  ) %>%
  # Selection Hierarchy: MANE Select > Ensembl Canonical > Longest Spliced Transcript
  arrange(desc(is_mane), desc(is_canonical), desc(transcript_length)) %>%
  slice(1) %>%
  ungroup()

# 3b. Fetch Structural Metadata
# Retrieve genomic coordinates and exon structure for principal isoforms
structure_raw <- getBM(
  attributes = c(
    "ensembl_transcript_id",
    "start_position",    # Genomic Start
    "end_position",      # Genomic End
    "transcript_length", # Spliced mRNA Length
    "ensembl_exon_id"    # Used for intron count calculation
  ),
  filters = "ensembl_transcript_id",
  values = principal_transcripts$ensembl_transcript_id,
  mart = ensembl
)

# ------------------------------
# 4. Structural Metric Calculations
# ------------------------------
gene_analysis_df <- structure_raw %>%
  inner_join(principal_transcripts, by = "ensembl_transcript_id") %>%
  group_by(ensembl_gene_id, ensembl_transcript_id, external_gene_name) %>%
  summarise(
    # Total DNA footprint (Genomic Span)
    full_gene_length = first(end_position) - first(start_position),
    # Spliced mRNA length
    mRNA_length = first(transcript_length.x),
    # Intron count = total exons minus 1
    intron_count = n() - 1,
    .groups = "drop"
  )

# ------------------------------
# 5. Data Integration and Formatting
# ------------------------------
# Merge structural metrics back to original enrichment data
final_df <- RNA_Seq_Data %>%
  inner_join(principal_transcripts, by = c("gene_base" = "ensembl_gene_id")) %>%
  inner_join(gene_analysis_df, by = c("gene_base" = "ensembl_gene_id"))

# Standardize Localization Factors for Plotting
final_df$Localization <- factor(
  final_df$Localization,
  levels = c("Cyto Enriched", "Intermediate/Balanced", "Nuclear Enriched"), 
  labels = c("Cytoplasmic", "Intermediate", "Nuclear")
)

# Export processed source data
#write.csv(final_df, "Source_Data_Intron_Analysis.csv", row.names = FALSE)

# ------------------------------
# 6. Publication-Quality Plotting
# ------------------------------
plot_publication_boxplot <- function(data, y_col, y_label, filename_suffix, 
                                     break_point = NULL, 
                                     custom_ticks = NULL, 
                                     compression = 0.25,
                                     fontsize = 24) { 
  
  my_colors <- c("Cytoplasmic" = "blue", "Intermediate" = "grey", "Nuclear" = "red")
  
  p <- ggplot(data, aes(x = Localization, y = .data[[y_col]], color = Localization)) +
    geom_boxplot(width = 0.6, size = 0.8, fill = "white", 
                 outlier.shape = 19, outlier.size = 1.5, outlier.alpha = 0.7) +
    scale_color_manual(values = my_colors) +
    labs(y = y_label, x = NULL) +
    theme_classic(base_size = fontsize) +
    theme(
      text = element_text(family = "sans"),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      legend.position = "none",
      axis.line = element_line(color = "black"),
      # Remove secondary axis artifacts
      axis.line.y.right = element_blank(),
      axis.ticks.y.right = element_blank(),
      axis.text.y.right = element_blank()
    )
  
  if (!is.null(custom_ticks)) {
    p <- p + scale_y_continuous(breaks = custom_ticks)
  }
  
  if (!is.null(break_point)) {
    p <- p + ggbreak::scale_y_break(break_point, scales = compression, space = 0.5) 
  }
  
  ggsave(filename = paste0("Plot_", filename_suffix, ".png"), 
         plot = p, width = 4, height = 7, dpi = 600)
  
  return(p)
}

# Generate Analysis Plots
plot_data <- final_df %>% filter(!is.na(intron_count), !is.na(transcript_length))

# A. Intron Count
p1 <- plot_publication_boxplot(plot_data, "intron_count", "Number of Introns", "Intron_Count",
                               break_point = c(35, 100), custom_ticks = c(seq(0, 30, 10), seq(100, 150, 50)))

# B. Transcript Length
p2 <- plot_publication_boxplot(plot_data, "transcript_length", "Transcript Length (bp)", "Transcript_Length",
                               break_point = c(12500, 30000), custom_ticks = c(seq(0, 15000, 2500), seq(30000, 37500, 2500)))

# C. Gene Length (Genomic Span)
options(scipen = 999) # Disable scientific notation
p3 <- plot_publication_boxplot(plot_data, "full_gene_length", "Gene Length (bp)", "Gene_Length",
                               break_point = c(200000, 1000000), custom_ticks = c(seq(0, 200000, 50000), seq(1000000, 2000000, 1000000)))

# ------------------------------
# 7. Statistics and Summary
# ------------------------------

# Summary Table Calculation
summary_table <- final_df %>%
  group_by(Localization) %>%
  summarise(
    Count          = n(),
    Mean_Introns   = mean(intron_count, na.rm = TRUE),
    Median_Introns = median(intron_count, na.rm = TRUE),
    Mean_Length    = mean(transcript_length, na.rm = TRUE),
    Median_Length  = median(transcript_length, na.rm = TRUE),
    .groups = "drop"
  )

print(summary_table)
#write.csv(summary_table, "Summary_Statistics_Introns.csv", row.names = FALSE)

# Statistical Testing (ANOVA/Tukey)
tukey_intron   <- TukeyHSD(aov(intron_count ~ Localization, data = plot_data))
tukey_tx_len   <- TukeyHSD(aov(transcript_length ~ Localization, data = plot_data))
tukey_gene_len <- TukeyHSD(aov(full_gene_length ~ Localization, data = plot_data))

# Non-parametric Testing (Wilcoxon)
wilcox_intron   <- pairwise.wilcox.test(plot_data$intron_count, plot_data$Localization, p.adjust.method = "holm")
wilcox_tx_len   <- pairwise.wilcox.test(plot_data$transcript_length, plot_data$Localization, p.adjust.method = "holm")
wilcox_gene_len <- pairwise.wilcox.test(plot_data$full_gene_length, plot_data$Localization, p.adjust.method = "holm")

# Record Session Metadata
sessionInfo()
