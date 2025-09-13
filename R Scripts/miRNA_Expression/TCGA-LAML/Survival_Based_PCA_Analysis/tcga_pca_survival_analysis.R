############################################################
# TCGA-LAML miRNA PCA + Cox Analysis
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Load and preprocess TCGA miRNA expression & clinical data
#   - Perform PCA on filtered miRNA expression
#   - Run Cox proportional hazards models on PCs
#   - Identify significant PCs (BH-FDR)
#   - Extract top miRNAs by loadings (global + risk-specific)
#   - Save union/intersection lists, scree plots, PCA plots,
#     cumulative loading curve, and Venn diagrams
############################################################

# ---- Load libraries ----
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
library(plotly)

# ---- Paths ----
setwd("~/Documents/miRNA/TCGA/Data")

out_dir <- "~/Documents/miRNA/TCGA/Results"
dir.create(file.path(out_dir, "PCA/PCA_plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "Summary_tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "PCA/PCA_miRNA"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "Venn"), recursive = TRUE, showWarnings = FALSE)

# ---- Load data ----
microRNA <- read.table("miRNA_cpm(>1)_TCGA.txt", header = TRUE, row.names = 1)
patient_orderd <- read.csv("data_clinical_patient_orderd.csv")

# Map TCGA IDs
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(microRNA))
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(microRNA) <- new_colnames

# Transpose
miRNA <- as.data.frame(t(microRNA))
miRNA$PATIENT_ID <- row.names(miRNA)

# ---- Clinical filtering ----
filtered_data <- patient_orderd %>%
  filter(RISK_CYTO_updated != "N.D.")

patient_orderd_sub <- filtered_data[, c("PATIENT_ID", "OS_MONTHS", "OS_STATUS",
                                        "AGE_CATEGORY", "RISK_CYTO_updated",
                                        "FAB", "SEX")]
patient_orderd_sub$OS_Status <- as.numeric(sub(":.*", "", patient_orderd_sub$OS_STATUS))

# Merge
survival_data <- merge(patient_orderd_sub, miRNA, by = "PATIENT_ID")
row.names(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[, -1]

# Keep valid times
survival_data_clean <- survival_data[survival_data$OS_MONTHS > 0, ]

# ---- PCA ----
miRNA_columns <- setdiff(colnames(survival_data_clean),
                         c("OS_MONTHS","OS_Status","AGE_CATEGORY","RISK_CYTO_updated",
                           "FAB","OS_STATUS","SEX"))

X <- as.matrix(survival_data_clean[, miRNA_columns])
y <- Surv(survival_data_clean$OS_MONTHS, survival_data_clean$OS_Status)

pca_res <- prcomp(X, scale. = TRUE)

# Explained variance
explained_var <- summary(pca_res)$importance[2, ]
cum_var <- cumsum(explained_var)

pc_df <- data.frame(
  PC = paste0("PC", 1:length(explained_var)),
  Variance_Explained = explained_var,
  Cumulative_Variance = cum_var,
  PC_Index = 1:length(explained_var)
)

# Scree plot (top 30 PCs)
pc_df_30 <- pc_df[1:30, ]
cum_var_20 <- pc_df_30$Cumulative_Variance[20]

scree_plot <- ggplot(pc_df_30, aes(x = PC_Index, y = Variance_Explained)) +
  geom_line(color = "black", linewidth = 1) +
  geom_point(color = "black", size = 3) +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red") +
  annotate("label", x = 20, y = cum_var_20 - 0.47,
           label = paste0("Cumulative Variance: ", round(cum_var_20, 2)),
           fill = "white", color = "red", size = 4.5) +
  labs(title = "Scree Plot of Principal Components (TCGA-LAML)",
       x = "Principal Component", y = "Proportion of Variance Explained") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5, size = 20))

ggsave(file.path(out_dir, "PCA/PCA_plots/Scree_plot.tiff"),
       scree_plot, width = 6, height = 4, dpi = 300)

# ---- Cox model on PCs ----
num_pcs <- 15
pc_data <- as.data.frame(pca_res$x[, 1:num_pcs])
pc_data <- pc_data[, sapply(pc_data, function(x) sd(x, na.rm = TRUE) > 1e-5)]
pc_data$OS_MONTHS <- survival_data_clean$OS_MONTHS
pc_data$OS_Status <- survival_data_clean$OS_Status
pc_data$AGE_CATEGORY <- survival_data_clean$AGE_CATEGORY
pc_data$SEX <- survival_data_clean$SEX

cox_model <- coxph(Surv(OS_MONTHS, OS_Status) ~ ., data = pc_data,
                   control = coxph.control(iter.max = 100))
summary_df <- summary(cox_model)$coefficients

raw_pvals <- summary_df[, "Pr(>|z|)"]
adj_pvals <- p.adjust(raw_pvals, method = "fdr")
summary_df <- cbind(summary_df, adj_pval = round(adj_pvals, 3))

write.csv(summary_df,
          file.path(out_dir, "Summary_tables/summary_df_with_adj_pval_TCGA.csv"),
          row.names = TRUE)

# ---- Identify significant PCs ----
significant_pcs <- rownames(summary_df)[summary_df[, "adj_pval"] < 0.05 &
                                          grepl("^PC", rownames(summary_df))]
print(significant_pcs)

# Extract top miRNAs from significant PCs
pc_indices <- as.integer(sub("PC", "", significant_pcs))
top_miRNA_union_all_risks <- c()

for (pc in pc_indices) {
  loadings <- pca_res$rotation[, pc]
  sorted_miRNA <- sort(abs(loadings), decreasing = TRUE)
  top_miRNA <- names(sorted_miRNA)[1:300]
  top_miRNA_union_all_risks <- union(top_miRNA_union_all_risks, top_miRNA)
}

writeLines(top_miRNA_union_all_risks,
           file.path(out_dir, "Summary_tables/top_miRNA_union_all_risks.txt"))

# ---- Cumulative Loading Curve ----
loading_matrix <- abs(pca_res$rotation[, pc_indices, drop = FALSE])
cumulative_loadings <- rowSums(loading_matrix)

cum_load_df_sorted <- data.frame(
  miRNA = names(cumulative_loadings),
  Cumulative_Loading = cumulative_loadings
) %>%
  arrange(desc(Cumulative_Loading)) %>%
  mutate(Rank = row_number(),
         Cumulative_Sum = cumsum(Cumulative_Loading),
         Cumulative_Prop = Cumulative_Sum / sum(Cumulative_Loading))

cum_curve <- ggplot(cum_load_df_sorted, aes(x = Rank, y = Cumulative_Prop)) +
  geom_line(color = "blue") +
  labs(title = "Cumulative Loading Curve",
       x = "miRNA Rank", y = "Cumulative Proportion of Total Loading") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(file.path(out_dir, "PCA/PCA_plots/Cumulative_Loading_Curve.tiff"),
       cum_curve, width = 9, height = 6, dpi = 300)

# ---- Risk-specific PCA ----
risk_groups <- unique(survival_data_clean$RISK_CYTO_updated)
top_miRNA_union_risks <- c()

for (risk in risk_groups) {
  df_sub <- survival_data_clean[survival_data_clean$RISK_CYTO_updated == risk, ]
  df_sub <- df_sub[df_sub$OS_MONTHS > 0, ]
  
  miRNA_cols <- setdiff(colnames(df_sub),
                        c("OS_MONTHS","OS_Status","AGE_CATEGORY","RISK_CYTO_updated",
                          "FAB","OS_STATUS","SEX"))
  X <- as.matrix(df_sub[, miRNA_cols])
  X <- X[, apply(X, 2, function(col) var(col, na.rm = TRUE) > 0)]
  
  pca_res <- prcomp(X, scale. = TRUE)
  pc_data <- as.data.frame(pca_res$x[, 1:20])
  pc_data$OS_MONTHS <- df_sub$OS_MONTHS
  pc_data$OS_STATUS <- as.numeric(gsub(":.*", "", df_sub$OS_STATUS))
  pc_data$AGE_CATEGORY <- df_sub$AGE_CATEGORY
  pc_data$SEX <- df_sub$SEX
  
  cox_model <- coxph(Surv(OS_MONTHS, OS_STATUS) ~ ., data = pc_data,
                     control = coxph.control(iter.max = 100))
  summary_df <- summary(cox_model)$coefficients
  adj_pvals <- p.adjust(summary_df[, "Pr(>|z|)"], method = "fdr")
  summary_df <- cbind(summary_df, adj_pval = adj_pvals)
  
  significant_pcs <- rownames(summary_df)[summary_df[, "adj_pval"] < 0.2 &
                                            grepl("^PC", rownames(summary_df))]
  if (length(significant_pcs) == 0) next
  
  pc_indices <- as.numeric(gsub("PC", "", significant_pcs))
  top_miRNA_union <- character(0)
  
  for (pc in pc_indices) {
    loadings <- pca_res$rotation[, pc]
    sorted_miRNAs <- sort(abs(loadings), decreasing = TRUE)
    top_miRNAs <- names(sorted_miRNAs)[1:50]
    top_miRNA_union <- union(top_miRNA_union, top_miRNAs)
  }
  
  writeLines(top_miRNA_union,
             file.path(out_dir, "PCA/PCA_miRNA", paste0("top_miRNA_", risk, "_TCGA.txt")))
  top_miRNA_union_risks <- union(top_miRNA_union_risks, top_miRNA_union)
}

writeLines(sort(top_miRNA_union_risks),
           file.path(out_dir, "PCA/PCA_miRNA/top_miRNA_union_all_TCGArisk.txt"))

# ---- Intersection Global vs Risk-specific ----
miRNAs_all <- readLines(file.path(out_dir, "Summary_tables/top_miRNA_union_all_risks.txt"))
miRNAs_by_risk <- readLines(file.path(out_dir, "PCA/PCA_miRNA/top_miRNA_union_all_TCGArisk.txt"))

common_miRNAs <- intersect(miRNAs_all, miRNAs_by_risk)
writeLines(common_miRNAs,
           file.path(out_dir, "Summary_tables/intersect_top_miRNA_all_vs_risk_specific.txt"))

venn.diagram(
  x = list(Global_PCA = miRNAs_all, Risk_Specific_PCA = miRNAs_by_risk),
  filename = file.path(out_dir, "Venn/Venn_Top_miRNA_Global_vs_Risk.tiff"),
  imagetype = "tiff", height = 6, width = 6, units = "in", resolution = 300,
  col = "black", fill = c("skyblue", "lightgreen"), alpha = 0.5,
  cex = 3, cat.cex = 1.5, cat.pos = c(0, 180), cat.dist = c(0.01, 0.01),
  main = "Overlap of Top miRNAs: Global vs Risk-Specific PCA",
  main.cex = 1.5
)
