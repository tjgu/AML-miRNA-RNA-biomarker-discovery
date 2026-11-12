# =============================================================================
# TCGA-LAML | PCA-Based Discovery of Survival-Associated Genes
# =============================================================================
# Identify candidate genes using PCA and Cox regression adjusted for age
# category and sex. Select up to 300 genes per significant PC (FDR < 0.05)
# in the full cohort, then up to 100 per significant PC
# within each cytogenetic risk group.

# 01 | Setup ------------------------------------------------------------------

library(survival)
library(dplyr)
library(ggplot2)

# 02 | Load Data --------------------------------------------------------------
data_dir <- "/Data"

gene_expression <- read.table(file.path(data_dir, "renormalized_separate_cpm_gt1_TCGA_UQ.txt"))
patient_ordered <- read.csv(file.path(data_dir, "data_clinical_patient_ordered.csv"))

# 03 | Match Patient IDs and Prepare Survival Data ----------------------------
id_mapping <- patient_ordered %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- gsub("TCGA\\.", "", colnames(gene_expression))
colnames(gene_expression) <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]

expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- rownames(expression)

patient_ordered_sub <- patient_ordered %>%
  filter(RISK_CYTO_updated != "N.D.") %>%
  select(PATIENT_ID, OS_MONTHS, OS_STATUS, AGE_CATEGORY, RISK_CYTO_updated, SEX) %>%
  mutate(OS_Status = as.numeric(sub(":.*", "", OS_STATUS)))

survival_data <- merge(patient_ordered_sub, expression, by = "PATIENT_ID")
rownames(survival_data) <- survival_data$PATIENT_ID
survival_data$PATIENT_ID <- NULL
survival_data_clean <- survival_data[survival_data$OS_MONTHS > 0, ]

gene_columns <- setdiff(
  colnames(survival_data_clean),
  c("OS_MONTHS", "OS_Status", "AGE_CATEGORY", "RISK_CYTO_updated", "OS_STATUS", "SEX")
)

# 04 | PCA: Overall Cohort ----------------------------------------------------
X <- as.matrix(survival_data_clean[, gene_columns])
pca_res <- prcomp(X, scale. = TRUE)

explained_var <- summary(pca_res)$importance[2, ]
pc_df <- data.frame(
  PC = paste0("PC", seq_along(explained_var)),
  Variance_Explained = explained_var,
  Cumulative_Variance = cumsum(explained_var),
  PC_Index = seq_along(explained_var)
)

# Scree plot (displayed interactively; not saved).
ggplot(pc_df[1:30, ], aes(x = PC_Index, y = Variance_Explained)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(color = "black", size = 3) +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red", linewidth = 1) +
  labs(
    title = "Scree Plot of Principal Components (TCGA-LAML)",
    x = "Principal Component",
    y = "Proportion of Variance Explained"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

# 05 | Cox Regression: Overall Cohort -----------------------------------------
pc_data <- as.data.frame(pca_res$x[, 1:30])
pc_data <- pc_data[, sapply(pc_data, function(x) sd(x, na.rm = TRUE) > 1e-5)]
pc_data$OS_MONTHS <- survival_data_clean$OS_MONTHS
pc_data$OS_Status <- survival_data_clean$OS_Status
pc_data$AGE_CATEGORY <- survival_data_clean$AGE_CATEGORY
pc_data$SEX <- survival_data_clean$SEX

cox_model <- coxph(
  Surv(OS_MONTHS, OS_Status) ~ .,
  data = pc_data,
  control = coxph.control(iter.max = 100)
)

summary_df <- as.data.frame(summary(cox_model)$coefficients)
summary_df$adj_pval <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
significant_pcs <- rownames(summary_df)[
  summary_df$adj_pval < 0.05 & grepl("^PC", rownames(summary_df))
]
print(significant_pcs)

# 06 | Select Top Genes: Overall Cohort ---------------------------------------
top_gene_union_all_risks <- character(0)

for (pc in as.integer(sub("PC", "", significant_pcs))) {
  loadings <- pca_res$rotation[, pc]
  sorted_genes <- sort(abs(loadings), decreasing = TRUE)
  top_genes <- names(sorted_genes)[1:300]
  top_gene_union_all_risks <- union(top_gene_union_all_risks, top_genes)
}

# 07 | Prepare Cytogenetic Risk Groups ----------------------------------------
survival_risk <- survival_data_clean[, c(
  "OS_MONTHS", "OS_Status", "AGE_CATEGORY", "RISK_CYTO_updated",
  "SEX", top_gene_union_all_risks
)]
risk_groups <- unique(survival_risk$RISK_CYTO_updated)
top_gene_union_risks <- character(0)

# 08 | PCA, Cox Regression, and Gene Selection by Risk Group ------------------
for (risk in risk_groups) {
  cat("Processing risk group:", risk, "\n")
  
  df_sub <- survival_risk[survival_risk$RISK_CYTO_updated == risk, ]
  df_sub <- df_sub[df_sub$OS_MONTHS > 0, ]
  
  gene_cols <- setdiff(
    colnames(df_sub),
    c("OS_MONTHS", "OS_Status", "RISK_CYTO_updated", "AGE_CATEGORY", "SEX")
  )
  X <- as.matrix(df_sub[, gene_cols])
  X <- X[, apply(X, 2, function(col) var(col, na.rm = TRUE) > 0)]
  
  pca_res <- prcomp(X, scale. = TRUE)
  pc_data <- as.data.frame(pca_res$x[, 1:20])
  pc_data$OS_MONTHS <- df_sub$OS_MONTHS
  pc_data$OS_STATUS <- as.numeric(gsub(":.*", "", df_sub$OS_Status))
  pc_data$AGE_CATEGORY <- df_sub$AGE_CATEGORY
  pc_data$SEX <- df_sub$SEX
  
  cox_model <- coxph(
    Surv(OS_MONTHS, OS_STATUS) ~ .,
    data = pc_data,
    control = coxph.control(iter.max = 100)
  )
  
  summary_df <- as.data.frame(summary(cox_model)$coefficients)
  summary_df$adj_pval <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
  significant_pcs <- rownames(summary_df)[
    summary_df$adj_pval < 0.20 & grepl("^PC", rownames(summary_df))
  ]
  
  if (length(significant_pcs) == 0) next
  
  top_gene_union <- character(0)
  for (pc in as.integer(sub("PC", "", significant_pcs))) {
    loadings <- pca_res$rotation[, pc]
    sorted_genes <- sort(abs(loadings), decreasing = TRUE)
    top_genes <- names(sorted_genes)[1:100]
    top_gene_union <- union(top_gene_union, top_genes)
  }
  
  cat("Risk group:", risk,
      "| Significant PCs:", length(significant_pcs),
      "| Selected genes:", length(top_gene_union), "\n")
  
  top_gene_union_risks <- union(top_gene_union_risks, top_gene_union)
}
