# ==============================================================================
# 1. SETUP & LIBRARIES
# ==============================================================================
rm(list = ls()) 

library(tidyverse)
library(DESeq2)

# Set global theme for all plots
theme_set(theme_classic() +
            theme(
              text = element_text(family = "sans", size = 24),
              axis.text = element_text(color = "black", size = 24),
              axis.line = element_line(linewidth = 1.2, color = "black"),
              axis.ticks = element_line(linewidth = 1.2, color = "black")
            ))

# ==============================================================================
# 2. LOAD & PROCESS DATA
# ==============================================================================
nuc_df <- read.csv("Source_Data_Localization_Timing_merged_df.csv", check.names = FALSE)
head(nuc_df)
normalized_counts <- read.csv("timing_normalized_counts.csv", check.names = FALSE)
head(normalized_counts)


# ==============================================================================
# 4. CALCULATE RELATIVE INDUCTION
# ==============================================================================
# 1. Strip version numbers
nuc_df$GeneID_clean <- sub("\\..*", "", nuc_df$GeneID)

# 2. Merge
merged_data <- nuc_df %>%
  inner_join(normalized_counts, by = c("GeneID_clean" = "gene_id"))

# 3. Pivot using a regex that looks for a digit followed by "min" 
rel_counts_reps <- merged_data %>%
  pivot_longer(
    cols = matches("\\d+min"), 
    names_to = "Sample",
    values_to = "Count"
  ) %>%
  mutate(Time = as.numeric(str_extract(Sample, "\\d+"))) %>%
  group_by(GeneID) %>%
  mutate(Mean_T0 = mean(Count[Time == 0], na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Relative_Induction = (Count + 1) / (Mean_T0 + 1))

# 4. Aggregate 
plot_data_agg <- rel_counts_reps %>%
  filter(Localization %in% c("Nuclear Enriched", "Cyto Enriched", "Intermediate/Balanced")) %>%
  group_by(Time, Localization, GeneID) %>%
  summarise(gene_mean = mean(Relative_Induction, na.rm = TRUE), .groups = "drop") %>%
  group_by(Time, Localization) %>%
  summarise(
    n_genes = n(),
    mean_val = mean(gene_mean, na.rm = TRUE),
    se = sd(gene_mean, na.rm = TRUE) / sqrt(n_genes),
    .groups = "drop"
  )

print(head(plot_data_agg))
write.csv(plot_data_agg, "plot_data_agg_data.csv", row.names = FALSE)

my_colors <- c("Nuclear Enriched" = "#CB181D", 
               "Cyto Enriched" = "#2171B5", 
               "Balanced/Intermediate" = "grey60")

p_aggregate <- ggplot(plot_data_agg, aes(x = Time, y = mean_val, color = Localization, group = Localization)) +
  geom_errorbar(aes(ymin = mean_val - se, ymax = mean_val + se), width = 5, linewidth = 1) +
  geom_line(linewidth = 1.7) +
  geom_point(size = 3) +
  scale_color_manual(values = my_colors) +
  geom_hline(yintercept = 1.5, linetype = "dotted", color = "grey50", linewidth = 1) +
  scale_y_continuous(breaks = c(-0.5, 0, 2, 4, 6, 8, 10)) +
  scale_x_continuous(breaks = c(0, 15, 30, 45, 75, 105)) +
  labs(x = "Time (min)", y = "Relative Counts") +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5), 
        axis.text.x  = element_text(size = 28,  color = 'black'),
        axis.text.y  = element_text(size = 28,  color = 'black'),
        axis.title.y = element_text(size = 32,  color = 'black'),
        axis.title.x = element_text(size = 32,  color = 'black'))

p_aggregate
#ggsave("Final_Trajectory_Aggregate_long.png", p_aggregate, width = 6, height = 8, dpi = 600)

# ==============================================================================
# 6. Plot single genes
# ==============================================================================
plot_single_gene <- function(target_gene, color_hex) {
  
  # Filter data for specific gene
  gene_data <- rel_counts_reps %>%
    filter(gene_name == target_gene) %>%
    group_by(Time) %>%
    summarise(
      mean_val = mean(Relative_Induction, na.rm = TRUE),
      se = sd(Relative_Induction, na.rm = TRUE) / sqrt(3),
      .groups = "drop"
    )
  
  if(nrow(gene_data) == 0) {
    message(paste("Skipping:", target_gene, "- Not found."))
    return(NULL)
  }
  
  # Plot
  p <- ggplot(gene_data, aes(x = Time, y = mean_val)) +
    geom_errorbar(aes(ymin = mean_val - se, ymax = mean_val + se), 
                  width = 5, linewidth = 1, color = color_hex) +
    geom_line(linewidth = 2, color = color_hex) +
    geom_hline(yintercept = 1.5, linetype = "dotted", color = "grey50", linewidth = 1) +
    geom_point(size = 4, color = color_hex, fill = "white", shape = 21, stroke = 2) +
    scale_x_continuous(breaks = c(0, 15, 30, 45, 75, 105)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(
      title = bquote(italic(.(target_gene))),
      x = "Time (min)",
      y = "Relative Counts"
    ) +
    theme(plot.title = element_text(hjust = 0.5), 
          axis.text.x  = element_text(size = 28,  color = 'black'),
          axis.text.y  = element_text(size = 28,  color = 'black'),
          axis.title.y = element_text(size = 30,  color = 'black'),
          axis.title.x = element_text(size = 30,  color = 'black'))
  
  # Save
  filename <- paste0("Trajectory_", target_gene, ".png")
  ggsave(filename, p, width = 6, height = 8, dpi = 600)
  print(p)
}

# ==============================================================================
# 7. EXECUTE INDIVIDUAL PLOTS
# ==============================================================================
plot_single_gene("HSPA1A",   "grey80")
plot_single_gene("FOS",      "#6BAED6")




library(ggplot2)
library(patchwork)
library(ggbreak)

plot_single_gene <- function(target_gene, color_hex) {
  
  # 1. Filter and summarize data
  gene_data <- rel_counts_reps %>%
    filter(gene_name == target_gene) %>%
    group_by(Time) %>%
    summarise(
      mean_val = mean(Relative_Induction, na.rm = TRUE),
      se = sd(Relative_Induction, na.rm = TRUE) / sqrt(3),
      .groups = "drop"
    )
  
  if(nrow(gene_data) == 0) {
    message(paste("Skipping:", target_gene, "- Not found."))
    return(NULL)
  }
  
  # 2. Create the MAIN Plot (The ZOOMED view)
  p_main <- ggplot(gene_data, aes(x = Time, y = mean_val)) +
    geom_errorbar(aes(ymin = mean_val - se, ymax = mean_val + se), 
                  width = 5, linewidth = 1, color = color_hex) +
    geom_line(linewidth = 2, color = color_hex) +
    geom_hline(yintercept = 1.5, linetype = "dotted", color = "grey50", linewidth = 1) +
    geom_point(size = 4, color = color_hex, fill = "white", shape = 21, stroke = 2) +
    scale_x_continuous(breaks = c(0, 15, 30, 45, 75, 105)) +
    coord_cartesian(ylim = c(0, 5)) + # Focuses main view on the 0-5 range
    labs(title = bquote(italic(.(target_gene))), x = "Time (min)", y = "Relative Counts") +
    theme_classic() + 
    theme(plot.title = element_text(hjust = 0.5), 
          axis.text = element_text(size = 28, color = 'black'),
          axis.title = element_text(size = 28, color = 'black'))
  
  # 3. Create the INSET Plot (The FULL SCALE view)
  p_inset <- ggplot(gene_data, aes(x = Time, y = mean_val)) +
    geom_errorbar(aes(ymin = mean_val - se, ymax = mean_val + se), 
                  width = 2, linewidth = 0.5, color = color_hex) +
    geom_line(linewidth = 0.8, color = color_hex) +
    geom_point(size = 1.2, color = color_hex, fill = "white", shape = 21, stroke = 0.6) +
    scale_x_continuous(breaks = c(0, 15, 30, 45, 75, 105)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
    theme_bw() + 
    theme(
      panel.grid = element_blank(),
      plot.background = element_rect(color = "black", fill = "white"),
      axis.title = element_blank(),
      axis.text = element_text(size = 10, color = "black")
    )
  
  # 4. Combine: Full plot goes inside the Zoomed plot
  p_final <- p_main +
    inset_element(
      p_inset,
      left = 0.65,  
      bottom = 0.05, 
      right = 0.98,  
      top = 0.4      
    )
  
  # 5. Save and Print
  filename <- paste0("Trajectory_", target_gene, "_zoomed_main.png")
  ggsave(filename, p_final, width = 6, height = 6, dpi = 600)
  
  return(p_final)
}

plot_single_gene("HSPA1A",   "grey80")

plot_single_gene("FOS",      "#6BAED6")
plot_single_gene("HMOX1",      "#6BAED6")
plot_single_gene("EGR1",      "#6BAED6")

plot_single_gene("DNAJA4",      "#FC9272")
plot_single_gene("BAG3",      "#FC9272")
plot_single_gene("HSPA1L",      "#FC9272")







library(ggplot2)
library(ggbreak)
library(patchwork)

library(ggplot2)
library(ggbreak)
library(patchwork)

library(ggplot2)
library(ggbreak)
library(patchwork)

plot_single_gene <- function(target_gene, color_hex, break_range = NULL) {
  
  gene_data <- rel_counts_reps %>%
    filter(gene_name == target_gene) %>%
    group_by(Time) %>%
    summarise(
      mean_val = mean(Relative_Induction, na.rm = TRUE),
      se = sd(Relative_Induction, na.rm = TRUE) / sqrt(3),
      .groups = "drop"
    )
  
  if(nrow(gene_data) == 0) return(NULL)
  
  # 1. Standard Plot
  p <- ggplot(gene_data, aes(x = Time, y = mean_val)) +
    geom_hline(yintercept = 1.5, linetype = "dotted", color = "grey50") +
    geom_errorbar(aes(ymin = mean_val - se, ymax = mean_val + se), width = 4, color = color_hex) +
    geom_line(linewidth = 1.2, color = color_hex) +
    geom_point(size = 3.5, color = color_hex, fill = "white", shape = 21, stroke = 1.2) +
    scale_x_continuous(breaks = c(0, 15, 30, 45, 75, 105)) +
    labs(title = target_gene, x = "Time (min)", y = "Relative Counts")
  
  # 2. Add Break - scales=1 keeps the geometry identical across the split
  if (!is.null(break_range)) {
    p <- p + scale_y_break(break_range, scales = 1, ticklabels = c(0, 1, 2, 3, 10, 12, 14))
  }
  
  # 3. Targeted Theme - This kills the 'box' look
  p_final <- p & 
    theme_classic(base_size = 24) &
    theme(
      plot.title = element_text(hjust = 0.5, face = "italic"),
      axis.line.y.right = element_blank(),
      axis.ticks.y.right = element_blank(),
      axis.text.y.right = element_blank(),
      # The "Box Killers"
      axis.line.x.top = element_blank(),
      panel.border = element_blank(),
      axis.line.x = element_line(color = "black") 
    )
  
  #ggsave(paste0("Trajectory_", target_gene, ".png"), p_final, width = 7, height = 8, bg = "white")
  
  return(p_final)
}
plot_single_gene("HSPA1A", "grey80", break_range = c(5, 10))

