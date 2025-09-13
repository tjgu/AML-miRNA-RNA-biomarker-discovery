# ======================================================================
# TCGA-LAML Gene Expression Survival PCA Analysis
# Author: Hasini Gammune, Ph.D.
# Description: his script processes PCA-based dimensionality reduction and survival-informed PC selection on TCGA-LAML cohort
# ======================================================================

# ---------------------------- SETUP ----------------------------------

setwd("~/Documents/AML_Analysis/TCGA/Data")

# Load required libraries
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


# Load expression and clinical data
gene_expression <- read.table("renormalized_separate_cpm(>1)_TCGA_UQ.txt")
patient_orderd <- read.csv("data_clinical_patient_orderd.csv")

# Create mapping for TCGA sample IDs
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)
short_ids <- gsub("TCGA\.", "", colnames(gene_expression))
colnames(gene_expression) <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]

# Transpose and prepare expression matrix
expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- row.names(expression)

# Filter and clean clinical data
filtered_data <- patient_orderd %>% filter(RISK_CYTO_updated != "N.D.")
patient_orderd_sub <- filtered_data[, c("PATIENT_ID", "OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "RISK_CYTO_updated", "SEX")]
patient_orderd_sub$OS_Status <- as.numeric(sub(":.*", "", patient_orderd_sub$OS_STATUS))

# Merge with expression data
survival_data <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
row.names(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[, -1]
survival_data_clean <- survival_data[survival_data$OS_MONTHS > 0, ]

# Define matrix and response
gene_columns <- setdiff(colnames(survival_data_clean), c("OS_MONTHS", "OS_Status", "AGE_CATEGORY", "RISK_CYTO_updated", "SEX", "OS_STATUS"))
X <- as.matrix(survival_data_clean[, gene_columns])
y <- Surv(survival_data_clean$OS_MONTHS, survival_data_clean$OS_Status)

# ---------------------------- PCA ----------------------------------
pca_res <- prcomp(X, scale. = TRUE)
explained_var <- summary(pca_res)$importance[2, ]
cum_var <- cumsum(explained_var)
pc_df <- data.frame(PC = paste0("PC", 1:length(explained_var)),
                    Variance_Explained = explained_var,
                    Cumulative_Variance = cum_var,
                    PC_Index = 1:length(explained_var))
pc_df_30 <- pc_df[1:30, ]

# ---------------------------- Scree Plot ----------------------------------
scree_plot <- ggplot(pc_df_30, aes(x = PC_Index, y = Variance_Explained)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(color = "black", size = 3) +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red", linewidth = 1) +
  annotate("label", x = 20, y = cum_var_20 -0.45,  # move label higher
           label = paste0("Cummulative Variance: ", round(cum_var_20, 2)),
           fill = "white", color = "red", label.size = 0.5, size = 4.5) +
  labs(title = "Scree Plot of Principal Components (TCGA-LAML)", 
       x = "Principal Component", 
       y = "Proportion of Variance Explained") +
  theme_minimal()+
  theme(
    plot.title = element_text(hjust = 0.5, size = 20),   # Center & increase title size
    axis.title = element_text(size = 16),                # Axis titles
    axis.text = element_text(size = 16),                 # Optional: axis tick labels
    legend.title = element_text(size = 16),              # Legend title
    legend.text = element_text(size = 16)                # Legend labels
  )

# ---------------------------- Cox Survival on PCs ----------------------------------
pc_data <- as.data.frame(pca_res$x[, 1:20])
pc_data <- pc_data[, sapply(pc_data, function(x) sd(x, na.rm = TRUE) > 1e-5)]
pc_data$OS_MONTHS <- survival_data_clean$OS_MONTHS
pc_data$OS_Status <- survival_data_clean$OS_Status
pc_data$AGE_CATEGORY <- survival_data_clean$AGE_CATEGORY
pc_data$SEX <- survival_data_clean$SEX

cox_model <- coxph(Surv(OS_MONTHS, OS_Status) ~ ., data = pc_data, control = coxph.control(iter.max = 100))
summary_df <- summary(cox_model)$coefficients
adj_pvals <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
summary_df <- cbind(summary_df, adj_pval = adj_pvals)
significant_pcs <- rownames(summary_df)[summary_df$adj_pval < 0.05 & grepl("^PC", rownames(summary_df))]

# ---------------------------- Top Genes from Significant PCs ----------------------------------
pc_indices <- as.integer(sub("PC", "", significant_pcs))
top_gene_union_all_risks <- c()
for (pc in pc_indices) {
  loadings <- pca_res$rotation[, pc]
  sorted_genes <- sort(abs(loadings), decreasing = TRUE)
  top_genes <- names(sorted_genes)[1:300]
  top_gene_union_all_risks <- union(top_gene_union_all_risks, top_genes)
}


# ---------------------------- PCA Plot: PC1 vs PC2 ----------------------------------
pca_df_all <- as.data.frame(pca_res$x[, 1:2])
pca_df_all$Group <- factor(survival_data_clean$RISK_CYTO_updated)

pc_var_all <- summary(pca_res)$importance[2, 1:2] * 100
x_label <- paste0("PC1 (Variance ", round(pc_var_all[1], 1), "%)")
y_label <- paste0("PC2 (Variance ", round(pc_var_all[2], 1), "%)")

p_all <- ggplot(pca_df_all, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(
    title = expression("1st 2 PCs (TCGA-LAML)"),
    x = x_label,
    y = y_label
  ) +
  scale_color_manual(values = c("Good" = "red", "Poor" = "blue", "Intermediate" = "green")) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16)
  )

# ---------------------------- PCA Plot: PC4 vs PC5 (Top 2 Significant PCs) ----------------------------------
pca_df_sig <- as.data.frame(pca_res$x[, c(4, 5)])
pca_df_sig$Group <- factor(survival_data_clean$RISK_CYTO_updated)

x_label <- "PC4"
y_label <- "PC5"

p_sig <- ggplot(pca_df_sig, aes(x = PC4, y = PC5, color = Group)) +
  geom_point(size = 3) +
  labs(
    title = "Top 2 Significant PCs (TCGA-LAML)",
    x = x_label,
    y = y_label
  ) +
  scale_color_manual(values = c("Good" = "red", "Poor" = "blue", "Intermediate" = "green")) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 16)
  )

# ---------------------------- Display PCA Plots ----------------------------------
gridExtra::grid.arrange(p_all, p_sig, nrow = 2)



# ---------------------------- Survival Analysis - Stratified by Risk Group ----------------------------------
risk_groups <- unique(survival_data_clean$RISK_CYTO_updated)
top_gene_union_risks <- c()

for (risk in risk_groups) {
  cat("Processing risk group:", risk, "\n")
  df_sub <- survival_data_clean[survival_data_clean$RISK_CYTO_updated == risk, ]
  df_sub <- df_sub[df_sub$OS_MONTHS > 0, ]
  
  X <- as.matrix(df_sub[, top_gene_union_all_risks])
  X <- X[, apply(X, 2, function(col) var(col, na.rm = TRUE) > 0)]
  
  pca_res <- prcomp(X, scale. = TRUE)
  pc_data <- as.data.frame(pca_res$x[, 1:20])
  pc_data$OS_MONTHS <- df_sub$OS_MONTHS
  pc_data$OS_Status <- as.numeric(gsub(":.*", "", df_sub$OS_Status))
  pc_data$AGE_CATEGORY <- df_sub$AGE_CATEGORY
  pc_data$SEX <- df_sub$SEX
  
  cox_model <- coxph(Surv(OS_MONTHS, OS_Status) ~ ., data = pc_data, control = coxph.control(iter.max = 100))
  summary_df <- summary(cox_model)$coefficients
  adj_pvals <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
  summary_df <- cbind(summary_df, adj_pval = adj_pvals)
  
  significant_pcs <- rownames(summary_df)[summary_df$adj_pval < 0.2 & grepl("^PC", rownames(summary_df))]
  if (length(significant_pcs) == 0) next
  
  pc_indices <- as.numeric(gsub("PC", "", significant_pcs))
  top_gene_union <- c()
  for (pc in pc_indices) {
    loadings <- pca_res$rotation[, pc]
    sorted_genes <- sort(abs(loadings), decreasing = TRUE)
    top_genes <- names(sorted_genes)[1:100]
    top_gene_union <- union(top_gene_union, top_genes)
  }
  
 # writeLines(top_gene_union, paste0("~/Documents/AML_Analysis/TCGA/Results/PCA/top_gene_", risk, "_TCGA.txt"))
  top_gene_union_risks <- union(top_gene_union_risks, top_gene_union)
}
