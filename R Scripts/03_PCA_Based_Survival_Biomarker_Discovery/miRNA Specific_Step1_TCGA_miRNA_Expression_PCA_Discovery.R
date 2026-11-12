# ==========================================================================
# TCGA-LAML MIRNA DISCOVERY | PCA AND COX REGRESSION
# ==========================================================================
# Description:
# Identify survival-associated miRNAs in TCGA-LAML using PCA and Cox regression,
# adjusting for age category and sex. Select up to 300 miRNAs per significant PC
# (FDR < 0.05) in the overall cohort and up to 50 per significant PC
# (FDR < 0.20) within each ELN-2022 risk group. Combine unique candidates.

# 01 | LOAD PACKAGES AND SET PATHS -------------------------------------------
library(survival)
library(dplyr)
library(ggplot2)
library(gridExtra)

base_dir <- "~/"
data_dir <- file.path(base_dir, "Data")
out_dir <- file.path(base_dir, "Output", "miRNA Specific_Step1_TCGA_miRNA_Expression_PCA_Discovery")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 02 | LOAD DATA AND MATCH PATIENT IDS ---------------------------------------
mirna_raw <- read.table(
  file.path(data_dir, "miRNA_cpm_gt1_TCGA.txt"),
  header = TRUE, row.names = 1
)
clinical <- read.csv(file.path(data_dir, "TCGA_clinical_updated_ELN2022.csv"))

id_mapping <- clinical %>%
  mutate(short_id = sub("^TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(mirna_raw))
colnames(mirna_raw) <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]

mirna <- as.data.frame(t(mirna_raw))
mirna$PATIENT_ID <- rownames(mirna)

# 03 | PREPARE SURVIVAL AND MIRNA MATRICES -----------------------------------
clinical_subset <- clinical %>%
  filter(ELN_2022_risk != "N.D.") %>%
  select(PATIENT_ID, OS_MONTHS, OS_STATUS, AGE_CATEGORY, ELN_2022_risk, FAB, SEX) %>%
  mutate(OS_Status = as.numeric(sub(":.*", "", OS_STATUS)))

survival_data <- merge(clinical_subset, mirna, by = "PATIENT_ID")
rownames(survival_data) <- survival_data$PATIENT_ID
survival_data$PATIENT_ID <- NULL
survival_data <- survival_data[survival_data$OS_MONTHS > 0, , drop = FALSE]

clinical_columns <- c(
  "OS_MONTHS", "OS_Status", "AGE_CATEGORY", "ELN_2022_risk",
  "FAB", "OS_STATUS", "SEX"
)
mirna_columns <- setdiff(colnames(survival_data), clinical_columns)
X <- as.matrix(survival_data[, mirna_columns, drop = FALSE])

# 04 | OVERALL PCA AND SCREE PLOT --------------------------------------------
pca_overall <- prcomp(X, scale. = TRUE)
explained_var <- summary(pca_overall)$importance[2, ]
pc_df <- data.frame(
  PC_Index = seq_along(explained_var),
  Variance_Explained = explained_var,
  Cumulative_Variance = cumsum(explained_var)
)
pc_df_30 <- head(pc_df, 30)
cum_var_20 <- pc_df$Cumulative_Variance[20]

scree_plot <- ggplot(pc_df_30, aes(PC_Index, Variance_Explained)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(color = "black", size = 3) +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red", linewidth = 1) +
  annotate(
    "label", x = 20, y = cum_var_20 - 0.47,
    label = paste0("Cumulative Variance: ", round(cum_var_20, 2)),
    fill = "white", color = "red", label.size = 0.5, size = 4.5
  ) +
  labs(
    title = "Scree Plot (TCGA-LAML)",
    x = "Principal Component", y = "Proportion of Variance Explained"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16)
  )

tiff(file.path(out_dir, "Supp Fig12A. Scree_plot.tiff"),
     width = 6, height = 5, units = "in", res = 300)
print(scree_plot)
dev.off()

# 05 | OVERALL COX REGRESSION AND MIRNA SELECTION ----------------------------
pc_data <- as.data.frame(pca_overall$x[, 1:15, drop = FALSE])
pc_data <- pc_data[, vapply(pc_data, function(x) sd(x, na.rm = TRUE) > 1e-5, logical(1)),
                   drop = FALSE]
pc_data$OS_MONTHS <- survival_data$OS_MONTHS
pc_data$OS_Status <- survival_data$OS_Status
pc_data$AGE_CATEGORY <- survival_data$AGE_CATEGORY
pc_data$SEX <- survival_data$SEX

cox_model <- coxph(
  Surv(OS_MONTHS, OS_Status) ~ ., data = pc_data,
  control = coxph.control(iter.max = 100)
)
summary_df <- summary(cox_model)$coefficients
adj_pvals <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
summary_df <- as.data.frame(cbind(summary_df, adj_pval = adj_pvals))
significant_pcs <- rownames(summary_df)[
  summary_df$adj_pval < 0.05 & grepl("^PC[0-9]+$", rownames(summary_df))
]

cat("Overall cohort | Significant PCs:", length(significant_pcs), "\n")
print(significant_pcs)

pc_indices <- as.integer(sub("^PC", "", significant_pcs))
top_miRNA_union_all_risks <- character(0)
for (pc in pc_indices) {
  loadings <- pca_overall$rotation[, pc]
  sorted_mirnas <- sort(abs(loadings), decreasing = TRUE)
  top_mirnas <- head(names(sorted_mirnas), 300)
  top_miRNA_union_all_risks <- union(top_miRNA_union_all_risks, top_mirnas)
}
cat("Overall cohort | Unique selected miRNAs:", length(top_miRNA_union_all_risks), "\n")

# 06 | CUMULATIVE LOADING CURVE ----------------------------------------------
if (length(pc_indices) > 0) {
  loading_matrix <- abs(pca_overall$rotation[, pc_indices, drop = FALSE])
  cumulative_loadings <- rowSums(loading_matrix)
  cum_load_df <- data.frame(
    miRNA = names(cumulative_loadings),
    Cumulative_Loading = cumulative_loadings
  ) %>%
    arrange(desc(Cumulative_Loading)) %>%
    mutate(
      Rank = row_number(),
      Cumulative_Sum = cumsum(Cumulative_Loading),
      Cumulative_Prop = Cumulative_Sum / sum(Cumulative_Loading)
    )
  
  cum_curve <- ggplot(cum_load_df, aes(Rank, Cumulative_Prop)) +
    geom_line(color = "blue", linewidth = 0.8) +
    geom_point(color = "black", size = 0.5, alpha = 0.6) +
    labs(
      title = "Cumulative Loading Curve",
      x = "miRNA Rank (Highest to Lowest Cumulative Loading)",
      y = "Cumulative Proportion of Total Loading"
    ) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  ggsave(file.path(out_dir, "Cumulative_Loading_Curve.tiff"),
         plot = cum_curve, width = 9, height = 6, dpi = 300)
} else {
  message("No significant overall PCs; cumulative loading curve skipped.")
}

# 07 | PCA COMPARISON PLOTS --------------------------------------------------
plot_pca <- function(pc_x, pc_y, title, show_variance = TRUE) {
  plot_data <- as.data.frame(pca_overall$x[, c(pc_x, pc_y), drop = FALSE])
  plot_data$Group <- factor(survival_data$ELN_2022_risk)
  variance_pct <- summary(pca_overall)$importance[2, c(pc_x, pc_y)] * 100
  x_label <- if (show_variance) sprintf("%s (Variance %.1f%%)", pc_x, variance_pct[1]) else pc_x
  y_label <- if (show_variance) sprintf("%s (Variance %.1f%%)", pc_y, variance_pct[2]) else pc_y
  
  ggplot(plot_data, aes(x = .data[[pc_x]], y = .data[[pc_y]], color = Group)) +
    geom_point(size = 1.8) +
    labs(title = title, x = x_label, y = y_label) +
    scale_color_manual(values = c(
      Intermediate = "grey", Favorable = "blue", Adverse = "red"
    )) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 16),
      legend.title = element_text(size = 16),
      legend.text = element_text(size = 16)
    )
}

p_all <- plot_pca("PC1", "PC2", "1st 2 PCs (TCGA-LAML)")
p_sig <- plot_pca("PC1", "PC5", "Top 2 Significant PCs (TCGA-LAML)", show_variance = FALSE)
tiff(file.path(out_dir, "Supp Fig12B. PCA_compare_plots.tiff"),
     width = 6, height = 5, units = "in", res = 300)
grid.arrange(p_all, p_sig, nrow = 2)
dev.off()

# 08 | ELN-2022 RISK-GROUP PCA AND COX REGRESSION ----------------------------
risk_groups <- unique(survival_data$ELN_2022_risk)
top_miRNA_union_risks <- character(0)

for (risk in risk_groups) {
  cat("Processing risk group:", risk, "\n")
  df_sub <- survival_data[
    !is.na(survival_data$ELN_2022_risk) & survival_data$ELN_2022_risk == risk,
    , drop = FALSE
  ]
  gene_matrix <- as.matrix(df_sub[, mirna_columns, drop = FALSE])
  gene_matrix <- gene_matrix[, apply(gene_matrix, 2, function(x) var(x, na.rm = TRUE) > 0),
                             drop = FALSE]
  
  pca_risk <- prcomp(gene_matrix, scale. = TRUE)
  risk_pc_data <- as.data.frame(pca_risk$x[, 1:20, drop = FALSE])
  risk_pc_data$OS_MONTHS <- df_sub$OS_MONTHS
  risk_pc_data$OS_STATUS <- as.numeric(sub(":.*", "", df_sub$OS_STATUS))
  risk_pc_data$AGE_CATEGORY <- df_sub$AGE_CATEGORY
  risk_pc_data$SEX <- df_sub$SEX
  
  risk_cox <- coxph(
    Surv(OS_MONTHS, OS_STATUS) ~ ., data = risk_pc_data,
    control = coxph.control(iter.max = 100)
  )
  risk_summary <- summary(risk_cox)$coefficients
  risk_adj_pvals <- p.adjust(risk_summary[, "Pr(>|z|)"], method = "fdr")
  risk_significant_pcs <- rownames(risk_summary)[
    risk_adj_pvals < 0.20 & grepl("^PC[0-9]+$", rownames(risk_summary))
  ]
  
  if (!length(risk_significant_pcs)) {
    cat("Risk group:", risk, "| Significant PCs: 0 | Selected miRNAs: 0\n")
    next
  }
  
  top_miRNA_union <- character(0)
  for (pc in as.integer(sub("^PC", "", risk_significant_pcs))) {
    sorted_mirnas <- sort(abs(pca_risk$rotation[, pc]), decreasing = TRUE)
    top_miRNA_union <- union(top_miRNA_union, head(names(sorted_mirnas), 50))
  }
  
  top_miRNA_union_risks <- union(top_miRNA_union_risks, top_miRNA_union)
  cat("Risk group:", risk,
      "| Significant PCs:", length(risk_significant_pcs),
      "| Selected miRNAs:", length(top_miRNA_union), "\n")
}

# 09 | REPORT FINAL MIRNA COUNTS ---------------------------------------------
top_miRNA_combined <- union(top_miRNA_union_all_risks, top_miRNA_union_risks)
cat("\nUnique miRNAs from overall cohort:", length(top_miRNA_union_all_risks),
    "\nUnique miRNAs across risk groups:", length(top_miRNA_union_risks),
    "\nTotal unique combined miRNAs:", length(top_miRNA_combined), "\n")
