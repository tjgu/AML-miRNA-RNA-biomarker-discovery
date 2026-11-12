# ============================================================================
# BEATAML2.0 | PCA-Based Survival-Associated Gene Discovery
# ============================================================================
# Description:
# Identify candidate survival-associated genes using PCA and Cox regression,
# adjusting for age category and inferred sex. Select up to 300 genes per
# significant PC (FDR < 0.05) in the overall cohort, then up to 100 genes
# per significant PC (FDR < 0.05) within each ELN2017 risk group.
# Risk-group PCA uses genes selected from the overall-cohort analysis.
# The resulting gene sets can be compared with TCGA-LAML in a later step.
# ============================================================================

# 01 | Setup and packages -----------------------------------------------------
setwd("/Data")

library(survival)
library(dplyr)
library(ggplot2)

# 02 | Load and align expression and clinical data -----------------------------
gene_expression <- read.table("renormalized_separate_cpm_gt1_BEATAML_UQ.txt", row.names = 1)
gene_expression <- gene_expression[, -1, drop = FALSE]
clinical_data <- read.csv("data_clinical_patient_ordered_BEATAML.csv")

id_mapping <- clinical_data %>%
  mutate(short_id = gsub("BA", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- gsub("BA\\.", "", colnames(gene_expression))
colnames(gene_expression) <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
gene_expression <- gene_expression[, !is.na(colnames(gene_expression)), drop = FALSE]

expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- rownames(expression)

# 03 | Prepare survival data --------------------------------------------------
clinical_subset <- clinical_data %>%
  select(PATIENT_ID, OS_MONTHS, OS_STATUS, AGE_CATEGORY, ELN2017, inferred_sex) %>%
  mutate(OS_STATUS = case_when(
    OS_STATUS == "Dead" ~ 1,
    OS_STATUS == "Alive" ~ 0,
    TRUE ~ NA_real_
  ))

survival_data <- merge(clinical_subset, expression, by = "PATIENT_ID")
rownames(survival_data) <- survival_data$PATIENT_ID
survival_data$PATIENT_ID <- NULL
survival_data_clean <- survival_data[survival_data$OS_MONTHS > 0, , drop = FALSE]

gene_columns <- setdiff(
  colnames(survival_data_clean),
  c("OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN2017", "inferred_sex")
)
X <- as.matrix(survival_data_clean[, gene_columns, drop = FALSE])

# 04 | Overall-cohort PCA and scree plot --------------------------------------
pca_res <- prcomp(X, scale. = TRUE)
explained_var <- summary(pca_res)$importance[2, ]

pc_df <- data.frame(
  PC_Index = seq_along(explained_var),
  Variance_Explained = explained_var,
  Cumulative_Variance = cumsum(explained_var)
)

scree_plot <- ggplot(head(pc_df, 30), aes(x = PC_Index, y = Variance_Explained)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(color = "black", size = 3) +
  labs(
    title = "Scree Plot of Principal Components",
    x = "Principal Component",
    y = "Proportion of Variance Explained"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
print(scree_plot)

# 05 | Overall-cohort Cox regression ------------------------------------------
pc_data <- as.data.frame(pca_res$x[, 1:30, drop = FALSE])
pc_data <- pc_data[, vapply(pc_data, function(x) sd(x, na.rm = TRUE) > 1e-5, logical(1)), drop = FALSE]
pc_data$OS_MONTHS <- survival_data_clean$OS_MONTHS
pc_data$OS_STATUS <- survival_data_clean$OS_STATUS
pc_data$AGE_CATEGORY <- survival_data_clean$AGE_CATEGORY
pc_data$SEX <- survival_data_clean$inferred_sex

cox_model <- coxph(
  Surv(OS_MONTHS, OS_STATUS) ~ .,
  data = pc_data,
  control = coxph.control(iter.max = 100)
)

summary_df <- as.data.frame(summary(cox_model)$coefficients)
summary_df$adj_pval <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
significant_pcs <- rownames(summary_df)[
  summary_df$adj_pval < 0.05 & grepl("^PC", rownames(summary_df))
]

# 06 | Select overall-cohort candidate genes ---------------------------------
top_gene_union_all_risks <- character(0)

for (pc in as.integer(sub("PC", "", significant_pcs))) {
  sorted_genes <- sort(abs(pca_res$rotation[, pc]), decreasing = TRUE)
  top_genes <- head(names(sorted_genes), 300)
  top_gene_union_all_risks <- union(top_gene_union_all_risks, top_genes)
}

cat("Overall cohort | Significant PCs:", length(significant_pcs),
    "| Selected genes:", length(top_gene_union_all_risks), "\n")

# 07 | Risk-group PCA and Cox regression --------------------------------------
survival_risk <- survival_data_clean[, c(
  "OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN2017", "inferred_sex",
  top_gene_union_all_risks
), drop = FALSE]

risk_groups <- unique(survival_risk$ELN2017)
top_gene_union_risks <- character(0)

for (risk in risk_groups) {
  cat("Processing risk group:", risk, "\n")
  
  df_sub <- subset(survival_risk, ELN2017 == risk & OS_MONTHS > 0)
  gene_cols <- setdiff(
    colnames(df_sub),
    c("OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN2017", "inferred_sex")
  )
  
  X <- as.matrix(df_sub[, gene_cols, drop = FALSE])
  X <- X[, apply(X, 2, function(col) var(col, na.rm = TRUE) > 0), drop = FALSE]
  
  pca_res <- prcomp(X, scale. = TRUE)
  pc_data <- as.data.frame(pca_res$x[, 1:20, drop = FALSE])
  pc_data$OS_MONTHS <- df_sub$OS_MONTHS
  pc_data$OS_STATUS <- df_sub$OS_STATUS
  pc_data$AGE_CATEGORY <- df_sub$AGE_CATEGORY
  pc_data$SEX <- df_sub$inferred_sex
  
  cox_model <- coxph(
    Surv(OS_MONTHS, OS_STATUS) ~ .,
    data = pc_data,
    control = coxph.control(iter.max = 100)
  )
  
  summary_df <- as.data.frame(summary(cox_model)$coefficients)
  summary_df$adj_pval <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
  significant_pcs <- rownames(summary_df)[
    summary_df$adj_pval < 0.05 & grepl("^PC", rownames(summary_df))
  ]
  
  if (length(significant_pcs) == 0) {
    cat("Risk group:", risk, "| Significant PCs: 0 | Selected genes: 0\n")
    next
  }
  
  top_gene_union <- character(0)
  for (pc in as.integer(sub("PC", "", significant_pcs))) {
    sorted_genes <- sort(abs(pca_res$rotation[, pc]), decreasing = TRUE)
    top_genes <- head(names(sorted_genes), 100)
    top_gene_union <- union(top_gene_union, top_genes)
  }
  
  cat("Risk group:", risk,
      "| Significant PCs:", length(significant_pcs),
      "| Selected genes:", length(top_gene_union), "\n")
  
  top_gene_union_risks <- union(top_gene_union_risks, top_gene_union)
}

# 08 | Summarize selected genes -----------------------------------------------
top_gene_union_combined <- union(top_gene_union_all_risks, top_gene_union_risks)

cat("\nTotal unique genes across risk groups:", length(top_gene_union_risks), "\n")
cat("Total unique genes from overall cohort:", length(top_gene_union_all_risks), "\n")
cat("Total unique genes combined:", length(top_gene_union_combined), "\n")
