
# ------------------------------
# 1. Setup and Libraries
# ------------------------------
rm(list = ls())
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)

# ------------------------------
# 2. Load and Prepare Data
# ------------------------------
RNA_Seq <- read.csv("As_Un_Nuc_Cyto_Counts.csv") %>%
  mutate(pct_nuc = (As_NucReads / (As_NucReads + As_CytoReads)) * 100)

smFISH <- read.csv("smFISH.csv") 

# Global calculation for Poly(A)
total_nuc  <- sum(RNA_Seq$As_NucReads,  na.rm = TRUE)
total_cyto <- sum(RNA_Seq$As_CytoReads, na.rm = TRUE)
global_pct_nuc <- 100 * (total_nuc / (total_nuc + total_cyto))

genes_of_interest <- c("HSPA1A", "HSPA1B", "DNAJB1", "GAPDH", "NEAT1", 
                       "HMOX1", "JUN", "PPP1R15A", "FOS", "ZFP36", "DNAJB6", "DNAJA4")

# Filter and Merge
plot_data <- RNA_Seq %>%
  filter(gene_name %in% genes_of_interest) %>%
  select(gene_name, pct_nuc) %>%
  left_join(smFISH %>% filter(gene_name %in% genes_of_interest), 
            by = "gene_name")

# ------------------------------
# 3. Add Global "Poly(A)" Row
# ------------------------------
# Using 'smFISH_Percent' to match your dataframe output
poly_smfish_val <- smFISH$smFISH_Percent[trimws(smFISH$gene_name) == "Poly(A)"]
poly_smfish_sem <- smFISH$SEM[trimws(smFISH$gene_name) == "Poly(A)"]

global_row <- tibble(
  gene_name      = "Poly(A)",
  pct_nuc        = global_pct_nuc,  
  smFISH_Percent = poly_smfish_val,  
  SEM            = poly_smfish_sem   
)

plot_data <- bind_rows(plot_data, global_row) %>%
  mutate(gene_name = ifelse(gene_name == "PPP1R15A", "GADD34", gene_name))

# ------------------------------
# 4. Linear Regression Stats
# ------------------------------
fit <- lm(pct_nuc ~ smFISH_Percent, data = plot_data)
slope <- coef(fit)[2]
intercept <- coef(fit)[1]
r_squared <- summary(fit)$r.squared

print(paste("R-squared:", round(r_squared, 4)))

# ------------------------------
# 5. Plot Preparation
# ------------------------------
plot_data2 <- plot_data %>%
  filter(!is.na(smFISH_Percent)) %>% 
  mutate(
    predicted = intercept + slope * smFISH_Percent,
    above_line = pct_nuc > predicted,
    nudge_x = ifelse(above_line, -8.5, 8.5),
    nudge_y = ifelse(above_line, 8.5, -8.5),
    color_group = case_when(
      smFISH_Percent < 34 ~ "low",
      smFISH_Percent <= 67 ~ "mid",
      TRUE ~ "high"
    )
  )

# ------------------------------
# 6. Generate Plot
# ------------------------------
p <- ggplot(plot_data2, aes(x = smFISH_Percent, y = pct_nuc)) +
  geom_point(aes(fill = color_group), size = 9, shape = 21, color = "black", stroke = 1.2) +
  scale_fill_manual(values = c("low" = "steelblue", "mid" = "grey60", "high" = "red3")) +
  geom_abline(intercept = intercept, slope = slope, color = "black", linewidth = 0.8) +
  geom_label_repel(
    aes(label = gene_name),
    nudge_x = plot_data2$nudge_x,
    nudge_y = plot_data2$nudge_y,
    size = 7, fontface = "bold", fill = "white", label.size = 0.2, max.overlaps = Inf
  ) +
  xlim(-5, 105) +
  ylim(-5, 105) +
  labs(x = "% RNA in the nucleus (smFISH)", y = "% RNA in the nucleus (RNA-seq)") +
  theme_minimal() +
  theme(
    axis.title = element_text(size = 36),
    axis.text = element_text(size = 32, color = "black"),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    legend.position = "none"
  )

print(p)