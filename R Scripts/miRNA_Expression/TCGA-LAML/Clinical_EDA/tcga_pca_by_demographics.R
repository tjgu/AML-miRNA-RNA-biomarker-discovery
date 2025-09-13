############################################################
# PCA of TCGA-LAML miRNA Expression by Demographics
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Load and preprocess TCGA miRNA expression & clinical data
#   - Perform PCA on miRNA expression data
#   - Visualize first 2 PCs colored by Age Category, Sex, and Race
#   - Save demographic PCA plots as TIFF files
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
out_dir <- "~/Documents/miRNA/TCGA/Results/Demographic"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load data ----
microRNA <- read.table("miRNA_cpm(>1)_TCGA.txt", header = TRUE, row.names = 1)
patient_orderd <- read.csv("data_clinical_patient_orderd.csv")

# ---- Map TCGA IDs ----
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(microRNA))
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(microRNA) <- new_colnames

# ---- Transpose & merge ----
miRNA <- as.data.frame(t(microRNA))
miRNA$PATIENT_ID <- row.names(miRNA)

filtered_data <- patient_orderd %>%
  filter(RISK_CYTO_updated != "N.D.")

patient_orderd_sub <- filtered_data[, c("PATIENT_ID","AGE_CATEGORY",
                                        "RISK_CYTO_updated","SEX","RACE")]

survival_data <- merge(patient_orderd_sub, miRNA, by = "PATIENT_ID")

# ---- PCA ----
gene_columns <- setdiff(colnames(survival_data),
                        c("PATIENT_ID","AGE_CATEGORY","RISK_CYTO_updated","SEX","RACE"))

gene_data <- survival_data[, gene_columns]
pca_result <- prcomp(gene_data, center = TRUE, scale. = TRUE)

pc_df <- data.frame(PC1 = pca_result$x[, 1],
                    PC2 = pca_result$x[, 2],
                    AGE_CATEGORY = survival_data$AGE_CATEGORY,
                    SEX = survival_data$SEX,
                    RACE = survival_data$RACE)

# ---- Plot function ----
plot_pca <- function(df, color_col, title) {
  ggplot(df, aes(x = PC1, y = PC2, color = .data[[color_col]])) +
    geom_point(alpha = 0.8, size = 3) +
    labs(title = title, x = "PC1", y = "PC2", color = color_col) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 12),
      axis.title  = element_text(size = 14),
      legend.title = element_text(size = 14),
      legend.text  = element_text(size = 12)
    )
}

# ---- Generate plots ----
p_age  <- plot_pca(pc_df, "AGE_CATEGORY", "PCA of miRNA Expression by Age Category")
p_sex  <- plot_pca(pc_df, "SEX", "PCA of miRNA Expression by Sex")
p_race <- plot_pca(pc_df, "RACE", "PCA of miRNA Expression by Race")

# ---- Save ----
ggsave(file.path(out_dir, "PCA_By_AgeCategory.tiff"), plot = p_age,
       width = 6, height = 6, dpi = 300)
ggsave(file.path(out_dir, "PCA_By_Sex.tiff"), plot = p_sex,
       width = 6, height = 6, dpi = 300)
ggsave(file.path(out_dir, "PCA_By_Race.tiff"), plot = p_race,
       width = 6, height = 6, dpi = 300)
