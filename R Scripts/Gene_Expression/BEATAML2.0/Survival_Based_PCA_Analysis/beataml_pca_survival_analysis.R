# ======================================================================
# Title: BEATAML Gene Expression Survival PCA Analysis
# Author: Hasini Gammune, Ph.D.
# Description: This script performs PCA-based dimensionality reduction,
#              survival-informed PC selection, and subgroup analysis for 
#              BEATAML cohort.
# ======================================================================

# ---------------------------- SETUP ----------------------------------

setwd("~/Documents/AML_Analysis/BEATAML/Data")

# Load libraries
library(survival)
library(readxl)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyr)
library(glmnet)
library(survminer)
library(ggpubr)
library(pheatmap)
library(paletteer)
library(eulerr)
library(VennDiagram)

# ---------------------------- LOAD & CLEAN DATA ----------------------

# Load data
gene_expression <- read.table("renormalized_separate_cpm(>1)_BEATAML_UQ.txt", row.names = 1)
filtered_data <- read.csv("BEATAML_clinical_updated_ELN2022.csv")

# Clean column names
gene_expression <- gene_expression[, -1]
short_ids <- gsub("BA\\.", "", colnames(gene_expression))
id_mapping <- filtered_data %>% mutate(short_id = gsub("BA", "", PATIENT_ID)) %>% select(short_id, PATIENT_ID)
colnames(gene_expression) <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
gene_expression_cleaned <- gene_expression[, !is.na(colnames(gene_expression))]

# Transpose
expression <- as.data.frame(t(gene_expression_cleaned))
expression$PATIENT_ID <- row.names(expression)

# Prepare clinical data
patient_orderd_sub <- filtered_data[, c("PATIENT_ID", "OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN2017", "inferred_sex")]
patient_orderd_sub <- patient_orderd_sub %>%
  mutate(OS_STATUS = case_when(OS_STATUS == "Dead" ~ 1, OS_STATUS == "Alive" ~ 0, TRUE ~ NA_real_))

# Merge expression + clinical
survival_data <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
row.names(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[, -1]
survival_data_clean <- survival_data[survival_data$OS_MONTHS > 0, ]

# ---------------------------- PCA ----------------------------------

gene_columns <- setdiff(colnames(survival_data_clean), c("OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN2017", "inferred_sex"))
X <- as.matrix(survival_data_clean[, gene_columns])
y <- Surv(survival_data_clean$OS_MONTHS, survival_data_clean$OS_STATUS)

pca_res <- prcomp(X, scale. = TRUE)
explained_var <- summary(pca_res)$importance[2, ]
cum_var <- cumsum(explained_var)
pc_df <- data.frame(PC = paste0("PC", 1:length(explained_var)),
                    Variance_Explained = explained_var,
                    Cumulative_Variance = cum_var,
                    PC_Index = 1:length(explained_var))
pc_df_30 <- pc_df[1:30, ]
cum_var_20 <- cum_var[20]

# ---------------------------- Scree Plot ----------------------------
scree_plot <- ggplot(pc_df_30, aes(x = PC_Index, y = Variance_Explained)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(color = "black", size = 3) +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red", linewidth = 1) +
  annotate("label", x = 20, y = cum_var_20 - 0.45,
           label = paste0("Cumulative Variance: ", round(cum_var_20, 2)),
           fill = "white", color = "red", label.size = 0.5, size = 4.5) +
  labs(title = "Scree Plot of Principal Components (BEATAML2.0)",
       x = "Principal Component", y = "Proportion of Variance Explained") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5, size = 20))

# ---------------------------- Cox Model ----------------------------
pc_data <- as.data.frame(pca_res$x[, 1:20])
pc_data <- pc_data[, sapply(pc_data, function(x) sd(x, na.rm = TRUE) > 1e-5)]
pc_data$OS_MONTHS <- survival_data_clean$OS_MONTHS
pc_data$OS_STATUS <- survival_data_clean$OS_STATUS
pc_data$AGE_CATEGORY <- survival_data_clean$AGE_CATEGORY
pc_data$SEX <- survival_data_clean$inferred_sex

cox_model <- coxph(Surv(OS_MONTHS, OS_STATUS) ~ ., data = pc_data)
summary_df <- summary(cox_model)$coefficients
adj_pvals <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
summary_df <- data.frame(cbind(summary_df, adj_pval = adj_pvals))
significant_pcs <- rownames(summary_df)[summary_df$adj_pval < 0.05 & grepl("^PC", rownames(summary_df))]

# ---------------------------- Extract Top Genes ----------------------------
pc_indices <- as.integer(sub("PC", "", significant_pcs))
top_gene_union_all_risks <- c()
for (pc in pc_indices) {
  loadings <- pca_res$rotation[, pc]
  sorted_genes <- sort(abs(loadings), decreasing = TRUE)
  top_genes <- names(sorted_genes)[1:300]
  top_gene_union_all_risks <- union(top_gene_union_all_risks, top_genes)
}


# ---------------------------- PCA Visualization ----------------------------

pca_df_all <- as.data.frame(pca_res$x[, 1:2])
pca_df_all$Group <- factor(survival_data_clean$ELN2017)
pc_var_all <- summary(pca_res)$importance[2, 1:2] * 100

p_all <- ggplot(pca_df_all, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "1st 2 PCs (BEATAML2.0)",
       x = paste0("PC1 (Variance ", round(pc_var_all[1], 1), "%)"),
       y = paste0("PC2 (Variance ", round(pc_var_all[2], 1), "%)")) +
  scale_color_manual(values = c("Favorable" = "red", "Adverse" = "blue", "Intermediate" = "green")) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# ---------------------------- PCA Plot - Top Significant PCs ----------------------------
pca_df_sig <- as.data.frame(pca_res$x[, c(5, 7)])
pca_df_sig$Group <- factor(survival_data_clean$ELN2017)

p_sig <- ggplot(pca_df_sig, aes(x = PC5, y = PC7, color = Group)) +
  geom_point(size = 3) +
  labs(title = "Top 2 Significant PCs (BEATAML2.0)", x = "PC5", y = "PC7") +
  scale_color_manual(values = c("Favorable" = "red", "Adverse" = "blue", "Intermediate" = "green")) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

grid.arrange(p_all, p_sig, nrow = 2)

# ---------------------------- Risk Group-wise PCA ----------------------------
risk_groups <- unique(survival_data_clean$ELN2017)
top_gene_union_risks <- c()

for (risk in risk_groups) {
  cat("Processing risk group:", risk, "\n")
  df_sub <- survival_data_clean[survival_data_clean$ELN2017 == risk & survival_data_clean$OS_MONTHS > 0, ]
  X <- as.matrix(df_sub[, top_gene_union_all_risks])
  X <- X[, apply(X, 2, function(col) var(col, na.rm = TRUE) > 0)]
  
  pca_res <- prcomp(X, scale. = TRUE)
  pc_data <- as.data.frame(pca_res$x[, 1:20])
  pc_data$OS_MONTHS <- df_sub$OS_MONTHS
  pc_data$OS_STATUS <- df_sub$OS_STATUS
  pc_data$AGE_CATEGORY <- df_sub$AGE_CATEGORY
  pc_data$SEX <- df_sub$inferred_sex
  
  cox_model <- coxph(Surv(OS_MONTHS, OS_STATUS) ~ ., data = pc_data)
  summary_df <- summary(cox_model)$coefficients
  adj_pvals <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
  summary_df <- data.frame(cbind(summary_df, adj_pval = adj_pvals))
  
  significant_pcs <- rownames(summary_df)[summary_df$adj_pval < 0.05 & grepl("^PC", rownames(summary_df))]
  if (length(significant_pcs) == 0) next
  
  pc_indices <- as.numeric(gsub("PC", "", significant_pcs))
  top_gene_union <- c()
  for (pc in pc_indices) {
    loadings <- pca_res$rotation[, pc]
    sorted_genes <- sort(abs(loadings), decreasing = TRUE)
    top_genes <- names(sorted_genes)[1:100]
    top_gene_union <- union(top_gene_union, top_genes)
  }
  
  #writeLines(top_gene_union, paste0("~/Documents/AML_Analysis/BEATAML/Results/PCA/top_gene_", risk, "_BEATAML.txt"))
  top_gene_union_risks <- union(top_gene_union_risks, top_gene_union)
}
