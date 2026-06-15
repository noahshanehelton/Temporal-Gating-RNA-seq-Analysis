
# ------------------------------
#Clear workspace and load libraries 
# ------------------------------
rm(list = ls()) 
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(scales)
  library(tidyr)
})

# Load Data 
APA_Results <- read.csv("LABRAT_AsNuc_vs_AsCyto.psis.csv")
Unstressed_APA_Results <- read.csv("LABRAT_UnNuc_vs_UnCyto.psis.pval.csv")
#remove NAs for clarity 
APA_Results<- na.omit(APA_Results)
Unstressed_APA_Results <- na.omit(Unstressed_APA_Results)

#Clean Gene IDs
APA_Results$gene_id_clean <- sub("\\..*", "", APA_Results$Gene)
Unstressed_APA_Results$gene_id_clean <- sub("\\..*", "", Unstressed_APA_Results$Gene)

# Significant APA in each condition (deltapsi values)
stressed_sig   <- APA_Results[APA_Results$FDR < 0.05, ]
unstressed_sig <- Unstressed_APA_Results[Unstressed_APA_Results$FDR < 0.05, ]
ks.test(stressed_sig$deltapsi, unstressed_sig$deltapsi)

# Combine into one long df with a condition label
ecdf_df <- rbind(
  data.frame(deltapsi = stressed_sig$deltapsi,   Condition = "Stressed"),
  data.frame(deltapsi = unstressed_sig$deltapsi, Condition = "Unstressed")
)

p1<- ggplot(ecdf_df, aes(x = deltapsi, color = Condition)) +
  stat_ecdf(geom = "step", linewidth = 1) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  scale_x_continuous(limits = c(-1.0, 1.0), breaks = seq(-1.0, 1.0, 0.5)) +
  scale_color_manual(values = c("Unstressed" = "grey80", "Stressed" = "green4")) +
  labs(
    x = expression(Delta*psi~"(Cyto − Nuc)"),
    y = "Cumulative proportion"
  ) +
  theme_minimal(base_size = 32) +
  theme(
    text             = element_text(family = "Arial"),
    panel.grid       = element_blank(),
    axis.line        = element_line(color = "black"),
    axis.ticks       = element_line(color = "black"),
    axis.text        = element_text(color = "black"),
    legend.position  = "none",
    plot.title       = element_blank()
  )
p1


#ggsave('ECDF_UnvsAS.png', p1, dpi = 600, height = 6, width = 6)

ecdf_df %>%
  group_by(Condition) %>%
  summarise(
    n            = n(),
    mean_dpsi    = mean(deltapsi),
    median_dpsi  = median(deltapsi),
    mean_abs     = mean(abs(deltapsi)),
    median_abs   = median(abs(deltapsi)),
    pct_neg      = round(100 * mean(deltapsi < 0)),
    .groups = "drop"
  )

#Check distributions 
tapply(ecdf_df$deltapsi, ecdf_df$Condition, summary)



#Plot stressed histogram 
df <- ecdf_df[ecdf_df$Condition == "Stressed", ]

# Sign group for coloring
df$direction <- ifelse(df$deltapsi < 0, "neg", "pos")

# Counts and percentages for the annotations
n_neg <- sum(df$deltapsi < 0)
n_pos <- sum(df$deltapsi >= 0)
pct_neg <- round(100 * n_neg / nrow(df))
pct_pos <- round(100 * n_pos / nrow(df))
cat(
  pct_neg, "% of genes (n = ", n_neg, ") — shorter isoform enriched in cytoplasm\n",
  pct_pos, "% of genes (n = ", n_pos, ") — longer isoform enriched in cytoplasm\n",
  sep = ""
)

p2 <- ggplot(df, aes(x = deltapsi, fill = direction)) +
  geom_histogram(bins = 100, show.legend = FALSE,
                 color = "black", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c(neg = "#3BBCD0", pos = "#E8453C")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(limits = c(-1.0, 1.0), breaks = seq(-1.0, 1.0, 0.5)) +
  labs(x = expression(Delta*psi~"(Cyto − Nuc)"), y = "Gene count") +
  theme_minimal(base_size = 16) +
  theme(
    text        = element_text(family = "Arial"),
    panel.grid  = element_blank(),
    axis.line   = element_line(color = "black"),
    axis.ticks  = element_line(color = "black"),
    axis.text   = element_text(color = "black", size = 32),
    axis.title  = element_text(size = 36)
  )

p2
#ggsave('Stressed_Distribution.png', p2, dpi = 600, height = 6, width = 6)


# Plot unstressed histogram
df <- ecdf_df[ecdf_df$Condition == "Unstressed", ]

# Sign group for coloring
df$direction <- ifelse(df$deltapsi < 0, "neg", "pos")

# Counts and percentages for the annotations
n_neg <- sum(df$deltapsi < 0)
n_pos <- sum(df$deltapsi >= 0)
pct_neg <- round(100 * n_neg / nrow(df))
pct_pos <- round(100 * n_pos / nrow(df))
cat(
  pct_neg, "% of genes (n = ", n_neg, ") — shorter isoform enriched in cytoplasm\n",
  pct_pos, "% of genes (n = ", n_pos, ") — longer isoform enriched in cytoplasm\n",
  sep = ""
)
p3<- ggplot(df, aes(x = deltapsi, fill = direction)) +
  geom_histogram(bins = 100, show.legend = FALSE,
                 color = "black", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c(neg = "#3BBCD0", pos = "#E8453C")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(limits = c(-1.0, 1.0), breaks = seq(-1.0, 1.0, 0.5)) +
  labs(x = expression(Delta*psi~"(Cyto − Nuc)"), y = "Gene count") +
  theme_minimal(base_size = 16) +
  theme(
    text        = element_text(family = "Arial"),
    panel.grid  = element_blank(),
    axis.line   = element_line(color = "black"),
    axis.ticks  = element_line(color = "black"),
    axis.text   = element_text(color = "black", size = 32),
    axis.title  = element_text(size = 36)
  )

p3
#ggsave('Unstressed_Distribution.png', p3, dpi = 600, height = 6, width = 6)




### Plot individual Psi values for nuc/cyto of stressed candidate mRNAs 

gene_id     <- "ENSG00000113441"   # one gene at a time (gene_id_clean, no version)
gene_label  <- "LNPEP"   # replace with gene name; goes in y-axis label
y_limits    <- c(0, 1.2)
y_breaks    <- seq(0, 1, 0.25)
dot_palette <- c("rep1" = "#1B9E77", "rep2" = "#D95F02", "rep3" = "#7570B3")

fs_axis_text  <- 28
fs_axis_title <- 32

psi_raw <- read.csv("LABRAT_AsNuc_vs_AsCyto.psis.csv")
psi_raw$gene_id_clean <- sub("\\..*", "", psi_raw$Gene)

long <- psi_raw %>%
  filter(gene_id_clean == gene_id) %>%
  select(gene_id_clean,
         As_Nuc_rep1, As_Nuc_rep2, As_Nuc_rep3,
         As_Cyto_rep1, As_Cyto_rep2, As_Cyto_rep3) %>%
  pivot_longer(-gene_id_clean, names_to = "sample", values_to = "psi") %>%
  mutate(Compartment = factor(ifelse(grepl("Nuc", sample), "Nuc", "Cyto"),
                              levels = c("Cyto", "Nuc")),
         Replicate   = sub(".*_(rep[0-9]+)$", "\\1", sample)) %>%
  filter(!is.na(psi))

summ <- long %>%
  group_by(Compartment) %>%
  summarise(mean_psi = mean(psi),
            se = sd(psi) / sqrt(n()), .groups = "drop")

individual_gene <- ggplot(summ, aes(Compartment, mean_psi, fill = Compartment)) +
  geom_col(color = "black", linewidth = 0.8, width = 0.7) +
  geom_errorbar(aes(ymin = mean_psi - se, ymax = mean_psi + se),
                width = 0.3, linewidth = 0.8) +
  geom_point(data = long, aes(Compartment, psi, color = Replicate),
             inherit.aes = FALSE, size = 2,
             position = position_jitter(width = 0.08, seed = 1)) +
  scale_fill_manual(values = c("Nuc" = 'red', "Cyto" = "lightblue")) +
  scale_color_manual(values = dot_palette) +
  scale_y_continuous(limits = y_limits, breaks = y_breaks,
                     expand = expansion(mult = c(0, 0.02))) +
  labs(y = bquote(psi~"(relative poly(A)-site usage)"), x = NULL) +
  theme_minimal(base_size = 32) +
  theme(text       = element_text(family = "Arial"),
        panel.grid = element_blank(),
        axis.line  = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        axis.text  = element_text(color = "black", size = fs_axis_text),
        axis.title = element_text(size = fs_axis_title),
        legend.position = "none")
individual_gene

#ggsave('LNPEP.png', individual_gene, dpi = 600, height = 8, width = 4)