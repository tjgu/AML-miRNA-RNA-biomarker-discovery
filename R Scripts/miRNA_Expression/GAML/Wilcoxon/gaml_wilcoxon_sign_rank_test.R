############################################################
# Wilcoxon Rank-Sum Test for GAML miRNA Data
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Compare miRNA expression between histological groups
#   - Run Wilcoxon rank-sum test
#   - Adjust p-values with FDR
#   - Save results + significant miRNAs
#   - Visualize raw and adjusted p-value distributions
############################################################

# ---- Load packages ----
library(dplyr)
library(ggplot2)
library(gridExtra)

# ---- Paths ----
setwd("~/Documents/miRNA/GAML/Results/Summary_tables")
miRNA <- read.table("miRNA_cleaned.txt", header = TRUE, row.names = 1, sep = "\t")
clinical_data_ordered <- read.table("clinical_GAML.txt", header = TRUE, row.names = 1, sep = "\t")

# ---- Function: Wilcoxon test ----
run_wilcoxon_test <- function(values, groups) {
  df <- data.frame(value = values, group = groups)
  df <- df[!is.na(df$value), ]
  
  if (length(unique(df$group)) != 2) return(rep(NA, 5))
  
  test_raw <- try(wilcox.test(value ~ group, data = df), silent = TRUE)
  if (inherits(test_raw, "try-error")) return(rep(NA, 5))
  
  p_raw <- test_raw$p.value
  levels_present <- unique(df$group)
  m1 <- mean(df$value[df$group == levels_present[1]], na.rm = TRUE)
  m2 <- mean(df$value[df$group == levels_present[2]], na.rm = TRUE)
  direction <- ifelse(m1 > m2, paste(levels_present[1], ">", levels_present[2]),
                      ifelse(m1 < m2, paste(levels_present[2], ">", levels_present[1]), "Equal"))
  
  return(c(p_raw, NA, direction, m1, m2))
}

# ---- Run Wilcoxon across all miRNAs ----
group_labels <- clinical_data_ordered$HISTOLOGICAL_GROUP
wilcoxon_results <- t(apply(miRNA, 1, run_wilcoxon_test, groups = group_labels))

wilcoxon_results_df <- data.frame(
  miRNA = rownames(miRNA),
  p_raw = as.numeric(wilcoxon_results[, 1]),
  p_adj = p.adjust(as.numeric(wilcoxon_results[, 1]), method = "fdr"),
  Average_1 = as.numeric(wilcoxon_results[, 4]),
  Average_2 = as.numeric(wilcoxon_results[, 5]),
  direction = wilcoxon_results[, 3]
)

wilcoxon_results_df <- na.omit(wilcoxon_results_df)
write.csv(wilcoxon_results_df, "wilcoxon_results.csv", row.names = FALSE)

# ---- Summary table ----
wilcoxon_summary_0.05 <- data.frame(
  Comparison = "Tumor vs Normal",
  Raw_p = sum(wilcoxon_results_df$p_raw < 0.05, na.rm = TRUE),
  Adjusted_p = sum(wilcoxon_results_df$p_adj < 0.05, na.rm = TRUE)
)
print(wilcoxon_summary_0.05)

# ---- Significant miRNAs ----
sig_miRNA <- wilcoxon_results_df %>%
  filter(p_adj < 0.05) %>%
  select(miRNA, p_raw, p_adj, direction)

writeLines(sig_miRNA$miRNA, "Sig_miRNA_GAML.txt")

# ---- Visualization ----
plot_adj <- ggplot(wilcoxon_results_df, aes(x = p_adj)) +
  geom_histogram(binwidth = 0.05, fill = "#78B1DC", color = "black") +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed", linewidth = 1) +
  labs(title = "Distribution of Adjusted p-values", x = "Adjusted p-value", y = "Frequency") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

plot_raw <- ggplot(wilcoxon_results_df, aes(x = p_raw)) +
  geom_histogram(binwidth = 0.05, fill = "#F7A94B", color = "black") +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed", linewidth = 1) +
  labs(title = "Distribution of Raw p-values", x = "Raw p-value", y = "Frequency") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

ggsave("../Pairwise_Comparison/adjusted_pval_histogram.tiff", plot = plot_adj, width = 10, height = 6, dpi = 300)
ggsave("../Pairwise_Comparison/raw_pval_histogram.tiff", plot = plot_raw, width = 10, height = 6, dpi = 300)
ggsave("../Pairwise_Comparison/raw_and_adj_pval_histogram.tiff",
       plot = grid.arrange(plot_adj, plot_raw), width = 12, height = 6, dpi = 300)
