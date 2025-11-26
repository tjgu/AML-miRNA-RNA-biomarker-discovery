# ======================================================================
# Title: BEATAML Gene Expression PCA: Demographic Visualization
# Author: Hasini Gammune, Ph.D.
# Description: 
#   - Merges gene expression data with BEATAML clinical metadata
#   - Performs PCA on gene expression data
#   - Visualizes PC1 vs PC2 stratified by Age Category, Sex, and Ethnicity
#   - Saves high-resolution TIFF plots for publication use
# ======================================================================

# ---------------------------- SETUP ----------------------------------

setwd("~/Documents/AML_Analysis/BEATAML/Data")

# Load required packages
suppressPackageStartupMessages({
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
})

# ---------------------- LOAD CLINICAL DATA ----------------------------

filtered_data <- read.csv("BEATAML_clinical_updated_ELN2022.csv")

# Create unified ethnicity field
filtered_data$MERGED_ETHNICITY <- ifelse(
  !is.na(filtered_data$inferred_ethnicity) & filtered_data$inferred_ethnicity != "",
  filtered_data$inferred_ethnicity,
  ifelse(
    !is.na(filtered_data$reportedRace) & filtered_data$reportedRace != "",
    filtered_data$reportedRace,
    filtered_data$reportedEthnicity
  )
)

# -------------------- LOAD GENE EXPRESSION DATA -----------------------

gene_expression <- read.table("renormalized_separate_cpm(>1)_BEATAML_UQ.txt", row.names = 1)
gene_expression <- gene_expression[, -1]  # Drop redundant first column if needed

# Map sample IDs to PATIENT_ID
id_mapping <- filtered_data %>%
  mutate(short_id = gsub("BA", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

old_colnames <- colnames(gene_expression)
short_ids <- gsub("BA\\.", "", old_colnames)
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_colnames

# Remove any columns with unmatched patient IDs
gene_expression_cleaned <- gene_expression[, !is.na(colnames(gene_expression))]

# ------------------------ MERGE & CLEAN DATA ---------------------------

# Transpose expression data
expression <- as.data.frame(t(gene_expression_cleaned))
expression$PATIENT_ID <- row.names(expression)

# Subset relevant clinical columns
clinical_sub <- filtered_data[, c("PATIENT_ID", "AGE_CATEGORY", "ELN_2022_risk", "inferred_sex", "MERGED_ETHNICITY")]

# Merge expression + clinical
merged_data <- inner_join(clinical_sub, expression, by = "PATIENT_ID")

# Identify gene columns
gene_cols <- setdiff(colnames(merged_data), c("PATIENT_ID", "AGE_CATEGORY", "ELN_2022_risk", "inferred_sex", "MERGED_ETHNICITY"))

# Drop zero-variance genes
gene_matrix <- merged_data[, gene_cols]
gene_matrix <- gene_matrix[, sapply(gene_matrix, function(x) sd(as.numeric(x), na.rm = TRUE) > 0)]

# Impute NA with column means
gene_matrix <- gene_matrix %>%
  mutate(across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))

# ----------------------------- PCA ------------------------------------

pca <- prcomp(gene_matrix, center = TRUE, scale. = TRUE)

# % variance explained for PC1 and PC2
pc_var <- (pca$sdev^2) / sum(pca$sdev^2) * 100
x_label <- paste0("PC1 (", round(pc_var[1], 1), "%)")
y_label <- paste0("PC2 (", round(pc_var[2], 1), "%)")

# PCA dataframe
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  AGE_CATEGORY = merged_data$AGE_CATEGORY,
  SEX = merged_data$inferred_sex,
  RACE = merged_data$MERGED_ETHNICITY
)

# ---------------------------- PLOTTING --------------------------------

# Base plot theme
plot_theme <- theme_minimal() +
  theme(
    plot.title   = element_text(hjust = 0.5, size = 20),
    axis.title   = element_text(size = 16),
    axis.text    = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16)
  )

# Plot by Age Category
p_age <- ggplot(pca_df, aes(x = PC1, y = PC2, color = AGE_CATEGORY)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Gene Expression (by Age Group)",
       x = x_label, y = y_label) +
  plot_theme

# Plot by Sex
p_sex <- ggplot(pca_df, aes(x = PC1, y = PC2, color = SEX)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Gene Expression (by Sex)",
       x = x_label, y = y_label) +
  plot_theme

# Plot by Ethnicity
p_race <- ggplot(pca_df, aes(x = PC1, y = PC2, color = RACE)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Gene Expression (by Ethnicity)",
       x = x_label, y = y_label) +
  plot_theme

# ------------------------- DISPLAY ----------------------------

print(p_age)
print(p_sex)
print(p_race)

