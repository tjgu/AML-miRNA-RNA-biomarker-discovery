############################################################
# PCA of GAML miRNA Expression Data
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Perform PCA on all miRNAs
#   - Perform PCA on significant miRNAs (Wilcoxon p_adj < 0.05)
#   - Generate side-by-side PCA plots (All vs Significant)
#   - Save plots for manuscript/figures
############################################################

# ---- Load packages ----
library(dplyr)
library(tidyr)
library(ggplot2)
library(gridExtra)

# ---- Paths ----
setwd("~/Documents/miRNA/GAML/Results/Summary_tables")
out_dir <- "~/Documents/miRNA/GAML/Results/Pairwise_Comparison"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load data ----
pairwise_df <- read.csv("wilcoxon_results.csv")
microRNA <- read.table("miRNA_cleaned.txt", sep = "\t", header = TRUE,
                       stringsAsFactors = FALSE, row.names = 1)

# -----------------------------------------------------------
# PCA Function
# -----------------------------------------------------------
run_pca_plot <- function(expr_matrix, group_labels, title, colors) {
  # Transpose so rows = samples, columns = miRNAs
  expr_t <- t(expr_matrix)
  
  # PCA
  pca_res <- prcomp(expr_t, center = TRUE, scale. = TRUE)
  
  # Variance explained
  pc_var <- summary(pca_res)$importance[2, 1:2] * 100
  x_label <- paste0("PC1 (Variance ", round(pc_var[1], 1), "%)")
  y_label <- paste0("PC2 (Variance ", round(pc_var[2], 1), "%)")
  
  # Data frame for plotting
  pca_df <- as.data.frame(pca_res$x[, 1:2])
  pca_df$Group <- factor(group_labels, levels = names(colors))
  
  # Plot
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 3) +
    labs(title = title, x = x_label, y = y_label) +
    scale_color_manual(values = colors) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, size = 16))
  
  return(p)
}

# -----------------------------------------------------------
# PCA: All miRNAs
# -----------------------------------------------------------
group_labels <- c(rep("Tumor", 26), rep("Normal", 17))
colors <- c("Tumor" = "red", "Normal" = "blue")

p_all <- run_pca_plot(microRNA, group_labels,
                      "PCA of All miRNA - GAML", colors)

# -----------------------------------------------------------
# PCA: Significant miRNAs (Wilcoxon p_adj < 0.05)
# -----------------------------------------------------------
sig_miRNA <- pairwise_df %>%
  filter(!is.na(p_adj) & p_adj < 0.05) %>%
  pull(miRNA)

sig_miRNA_data <- microRNA[rownames(microRNA) %in% sig_miRNA, ]

p_sig <- run_pca_plot(sig_miRNA_data, group_labels,
                      "PCA of Significant miRNA - GAML", colors)

# -----------------------------------------------------------
# Save plots
# -----------------------------------------------------------
ggsave(file.path(out_dir, "PCA_All_miRNA.tiff"),
       plot = p_all, width = 5, height = 3, units = "in", dpi = 300)

ggsave(file.path(out_dir, "PCA_Significant_miRNA.tiff"),
       plot = p_sig, width = 5, height = 3, units = "in", dpi = 300)

# Side-by-side comparison
combined <- grid.arrange(p_all, p_sig, ncol = 2)
ggsave(file.path(out_dir, "PCA_All_vs_Significant_miRNA.tiff"),
       plot = combined, width = 10, height = 4, units = "in", dpi = 300)
