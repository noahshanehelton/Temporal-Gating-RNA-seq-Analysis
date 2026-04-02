# ==============================================================================
# 1. SETUP & LIBRARIES
# ==============================================================================
rm(list = ls())

library(tidyverse)
library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(viridis)

# ==============================================================================
# 2. LOAD DATA & INITIAL CLEANING
# ==============================================================================

counts_df <- read.csv("counts_matrix_counts_columns_renamed.csv", check.names = FALSE)
subset_df <- read.csv("Source_Data_Localization_Timing_merged_df.csv", stringsAsFactors = FALSE)

colnames(counts_df)
colnames(subset_df)

counts_df <- counts_df %>% select(where(~ !all(is.na(.))))
gene_lookup <- counts_df %>% 
  select(gene_id, gene_name, gene_biotype) %>% 
  distinct(gene_id, .keep_all = TRUE)

# ==============================================================================
# 3. DESeq2 NORMALIZATION & AVERAGING
# ==============================================================================

count_matrix <- counts_df %>%
  select(starts_with(c("0min","15min","30min","45min","75min","105min"))) %>%
  as.matrix()
rownames(count_matrix) <- counts_df$gene_id
storage.mode(count_matrix) <- "integer"

colData <- data.frame(
  row.names = colnames(count_matrix),
  Time = factor(rep(c("0","15","30","45","75","105"), each = 3),
                levels = c("0","15","30","45","75","105")),
  Rep = factor(rep(1:3, 6))
)

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData, design = ~ Time)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

avg_counts <- norm_counts %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  mutate(gene_id = gsub("\\..*", "", gene_id)) %>% 
  pivot_longer(cols = -gene_id, names_to = "Sample", values_to = "Count") %>%
  mutate(Time = gsub("_rep.*", "", Sample)) %>%
  group_by(gene_id, Time) %>%
  summarize(MeanCount = mean(Count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = "Time", values_from = "MeanCount") %>%
  column_to_rownames("gene_id")

time_order <- c("0min", "15min", "30min", "45min", "75min", "105min")
avg_counts <- avg_counts[, intersect(time_order, colnames(avg_counts))]

# ==============================================================================
# 4. FILTERING & SUBSETTING (STRICT REMOVAL OF INTERMEDIATES)
# ==============================================================================

# 1. Clean subset_df and strictly remove Intermediates/NAs
subset_clean <- subset_df %>%
  mutate(gene_id_match = gsub("\\..*", "", GeneID)) %>%
  filter(!is.na(Localization)) %>%
  filter(Localization == "Nuclear Enriched" | Localization == "Cyto Enriched") %>%
  # Ensure we only keep genes that actually exist in our expression matrix
  filter(gene_id_match %in% rownames(avg_counts))

# 2. Extract only the IDs we are keeping
final_ids <- subset_clean$gene_id_match

# 3. Build Matrices using the clean ID list (This forces perfect alignment)
avg_mat_filtered <- as.matrix(avg_counts[final_ids, ])
meta_filtered    <- subset_clean # Already aligned because we built final_ids from it
labels_filtered  <- gene_lookup$gene_name[match(final_ids, gene_lookup$gene_id)]

# 4. Set Factor Levels (Nuclear top, Cyto bottom)
meta_filtered$Localization <- factor(
  meta_filtered$Localization, 
  levels = c("Nuclear Enriched", "Cyto Enriched")
)

# 5. Calculate Linear Fold Change (avg + 1) / (0min_avg + 1)
fc_mat_filtered <- (avg_mat_filtered + 1) / (avg_mat_filtered[, "0min"] + 1)

# Select only the time-points for plotting (Excluding 0min)
fc_cols <- c("15min", "30min", "45min", "75min", "105min")
fc_mat_plot <- fc_mat_filtered[, fc_cols]

# ==============================================================================
# 5. FINAL VISUALIZATION
# ==============================================================================

col_fc = colorRamp2(c(0.75, 1, 1.5, 2, 3, 4, 5, 6), rev(viridis(8, option = "plasma")))

# Annotation for the side bar
common_anno = rowAnnotation(
  Localization = meta_filtered$Localization, 
  col = list(Localization = c("Nuclear Enriched" = "red", "Cyto Enriched" = "blue")),
  show_annotation_name = FALSE, 
  show_legend = FALSE
)

p_final <- Heatmap(fc_mat_plot, 
                   name = "Fold Change", 
                   col = col_fc,
                   column_labels = c("15", "30", "45", "75", "105"), 
                   column_names_rot = 0,
                   column_names_centered = TRUE, 
                   column_names_gp = gpar(fontsize = 20),
                   row_labels = labels_filtered, 
                   show_row_names = TRUE, 
                   row_names_gp = gpar(fontsize = 4.5),
                   row_split = meta_filtered$Localization, 
                   cluster_row_slices = FALSE, 
                   cluster_rows = TRUE, 
                   cluster_columns = FALSE,
                   left_annotation = common_anno, 
                   border = TRUE,
                   heatmap_legend_param = list(
                     title = "Fold Change", 
                     direction = "horizontal",
                     at = c(1, 3, 5),
                     labels = c("1", "3", "5+")
                   ))

p_final

# common_anno = rowAnnotation(
#   Localization = meta_filtered$Localization, 
#   col = list(Localization = c("Nuclear Enriched" = "red", "Cyto Enriched" = "blue")),
#   show_annotation_name = FALSE, 
#   show_legend = FALSE
# )

# p_final <- Heatmap(fc_mat_plot, 
#                    col = col_fc,
#                    show_column_names = FALSE,
#                    row_labels = labels_filtered, 
#                    show_row_names = TRUE, 
#                    row_names_gp = gpar(fontsize = 4.5),
#                    row_split = meta_filtered$Localization, 
#                    cluster_row_slices = FALSE, 
#                    cluster_rows = TRUE, 
#                    cluster_columns = FALSE,
#                    left_annotation = common_anno, 
#                    show_heatmap_legend = FALSE,
#                    row_title = NULL,
#                    border = TRUE)
# # Save
# png('filtered_fold_change.png', width=6, height=12, units="in", res=600)
# draw(p_final)
