# ======================================================================
# Title: TCGA-LAML Gene Expression PCA: Demographic Visualization
# Author: Hasini Gammune, Ph.D.
# Description: 
#   - Merges gene expression data with updated TCGA clinical metadata
#   - Performs PCA on gene expression data
#   - Visualizes PC1 vs PC2 stratified by Age Category, Sex, and Race
#   - Displays results as ggplot objects (no file saving)
# ======================================================================

# ---------------------------- SETUP ----------------------------------

# Load required packages
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(stringr)
})

# Set working directory
setwd("~/Documents/AML_Analysis/TCGA/Data")

# ------------------------- LOAD CLINICAL DATA -------------------------

# Read updated clinical metadata
clinical <- read_excel("data_clinical_patient_update_06-11-2024.xlsx") %>%
  mutate(
    AGE_CATEGORY = case_when(
      AGE > 60 ~ "Elder",
      AGE < 18 ~ "Child",
      TRUE ~ "Young"
    ),
    SEX = as.factor(SEX),
    FAB = as.factor(FAB),
    RISK_CYTO_updated = as.factor(RISK_CYTO_updated),
    OS_STATUS = as.factor(OS_STATUS),
    AGE_CATEGORY = factor(AGE_CATEGORY, levels = c("Child", "Young", "Elder")),
    RACE = as.factor(RACE)
  )

# Filter to defined cytogenetic risk
clinical_filtered <- clinical %>%
  filter(!is.na(RISK_CYTO_updated), RISK_CYTO_updated != "N.D.") %>%
  select(PATIENT_ID, AGE_CATEGORY, RISK_CYTO_updated, SEX, RACE)

# ---------------------- LOAD GENE EXPRESSION --------------------------

# Read gene expression (genes x samples)
gene_expression <- read.table("renormalized_separate_cpm(>1)_TCGA_UQ.txt", 
                              header = TRUE, check.names = FALSE)

# Rename columns from short ID to full TCGA ID
old_colnames <- colnames(gene_expression)
short_ids <- gsub("^TCGA\\.", "", old_colnames)

# Map short ID to full TCGA ID
id_map <- clinical %>%
  mutate(short_id = gsub("TCGA-..-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

mapped_ids <- id_map$PATIENT_ID[match(short_ids, id_map$short_id)]
new_colnames <- ifelse(is.na(mapped_ids), old_colnames, mapped_ids)
colnames(gene_expression) <- new_colnames

# --------------------------- PREPARE DATA -----------------------------

# Transpose: now rows = patients, columns = genes
expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- rownames(expression)

# Merge clinical with expression
merged_data <- inner_join(clinical_filtered, expression, by = "PATIENT_ID")

# Extract gene expression matrix
gene_cols <- setdiff(colnames(merged_data), 
                     c("PATIENT_ID", "AGE_CATEGORY", "RISK_CYTO_updated", "SEX", "RACE"))
gene_matrix <- merged_data[, gene_cols]

# Remove genes with zero variance
gene_matrix <- gene_matrix[, sapply(gene_matrix, function(x) sd(as.numeric(x), na.rm = TRUE) > 0)]

# Replace NAs with column means
gene_matrix <- gene_matrix %>%
  mutate(across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))

# ----------------------------- PCA ------------------------------------

# Perform PCA
pca <- prcomp(gene_matrix, center = TRUE, scale. = TRUE)

# % variance explained
pc_var <- (pca$sdev)^2 / sum(pca$sdev^2) * 100
x_label <- paste0("PC1 (", round(pc_var[1], 1), "%)")
y_label <- paste0("PC2 (", round(pc_var[2], 1), "%)")

# PCA dataframe
pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  AGE_CATEGORY = merged_data$AGE_CATEGORY,
  SEX = merged_data$SEX,
  RACE = merged_data$RACE
)

# ---------------------------- PLOTTING --------------------------------

# Theme settings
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

# Plot by Race
p_race <- ggplot(pca_df, aes(x = PC1, y = PC2, color = RACE)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(title = "PCA of Gene Expression (by Race)",
       x = x_label, y = y_label) +
  plot_theme

# ------------------------- DISPLAY PLOTS ------------------------------

print(p_age)
print(p_sex)
print(p_race)

