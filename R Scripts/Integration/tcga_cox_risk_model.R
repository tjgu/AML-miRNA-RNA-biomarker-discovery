############################################################
# TCGA-LAML miRNA:Gene Cox Risk Modeling
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Perform 5-fold cross-validated Cox proportional hazards
#     modeling to derive patient-level risk scores
#   - Fit full Cox model on all samples to obtain coefficients
#   - Visualize cross-validated and full risk score distributions
#     across ELN risk categories (violin plots)
############################################################

# ---- Packages ----
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
  library(tidyr)
  library(survminer)
})

set.seed(1)

# ---- Load Gene Expression + Clinical ----
gene_expression <- read.csv(
  "~/Documents/AML_Analysis/TCGA/Results/Cox_Regression/expression_merged_clinical.csv",
  row.names = 1, check.names = FALSE
)

# Clinical keepers
clin_cols <- c("OS_MONTHS", "OS_STATUS", "RISK_CYTO_updated")

# Genes of interest
significant_genes <- c("MLEC","FHL2","HMGA2","MDH2","APOE","DEPDC7","IRF8","CCDC57")
gene_columns <- setdiff(colnames(gene_expression), c("OS_MONTHS","OS_STATUS","AGE_CATEGORY","RISK_CYTO_updated","OS_Status"))
available_genes <- intersect(significant_genes, gene_columns)

GE_TCGA <- gene_expression[, c(clin_cols, available_genes)]
GE_TCGA$sample <- row.names(GE_TCGA)

# ---- Load miRNA CPM ----
microRNA <- read.table("~/Documents/miRNA/TCGA/Data/miRNA_cpm(>1)_TCGA.txt",
                       header = TRUE, row.names = 1, check.names = FALSE)

patient_orderd <- read.csv("~/Documents/miRNA/TCGA/Data/data_clinical_patient_orderd.csv")
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("^TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

old_colnames <- colnames(microRNA)

# Extract AB short IDs (robust to varying trailing tokens)
short_ids <- sub("^TCGA\\.AB\\.(\\d+).*", "\\1", old_colnames)

# Map to full barcodes; keep only mapped columns
mapped <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
keep <- !is.na(mapped)
microRNA <- microRNA[, keep, drop = FALSE]
colnames(microRNA) <- mapped[keep]

# Select miRNAs and transpose
significant_miRNA <- c(
  "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-942-5p|hsa-mir-942",
  "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-1260a|hsa-mir-1260a",
  "hsa-miR-181a-3p|hsa-mir-181a-1"
)

miRNA_TCGA_sel <- microRNA[row.names(microRNA) %in% significant_miRNA, , drop = FALSE]
miRNA_TCGA <- t(miRNA_TCGA_sel)
miRNA_TCGA <- as.data.frame(miRNA_TCGA, check.names = FALSE)
miRNA_TCGA$sample <- row.names(miRNA_TCGA)

# Clean miRNA names
name_map <- c(
  "hsa-miR-26a-5p|hsa-mir-26a-1" = "hsa-miR-26a-5p",
  "hsa-miR-32-5p|hsa-mir-32"     = "hsa-miR-32-5p",
  "hsa-miR-3613-5p|hsa-mir-3613" = "hsa-miR-3613-5p",
  "hsa-miR-181a-3p|hsa-mir-181a-1" = "hsa-miR-181a-3p",
  "hsa-miR-942-5p|hsa-mir-942"   = "hsa-miR-942-5p",
  "hsa-miR-1260a|hsa-mir-1260a"  = "hsa-miR-1260a"
)
colnames(miRNA_TCGA) <- dplyr::recode(colnames(miRNA_TCGA), !!!name_map)

# ---- Merge ----
df <- merge(GE_TCGA, miRNA_TCGA, by = "sample")

# Make OS_STATUS numeric (expects like "1:Dead" / "0:Alive")
df$OS_STATUS <- as.numeric(sub(":.*", "", df$OS_STATUS))

# Expression columns = everything except clinical + sample
expr_vars <- setdiff(colnames(df), c("sample","OS_MONTHS","OS_STATUS","RISK_CYTO_updated"))
df_expression <- df[, c("OS_MONTHS","OS_STATUS", expr_vars)]

# ---- K-fold CV of Cox risk (linear predictor) ----
k <- 5
folds <- sample(rep(1:k, length.out = nrow(df_expression)))
cv_risk <- rep(NA_real_, nrow(df_expression))

beta_list <- vector("list", k)

for (i in seq_len(k)) {
  train_idx <- which(folds != i)
  test_idx  <- which(folds == i)
  
  # Build model frame for coxph
  train_dat <- df_expression[train_idx, , drop = FALSE]
  test_dat  <- df_expression[test_idx, , drop = FALSE]
  
  cox_fit <- coxph(Surv(OS_MONTHS, OS_STATUS) ~ ., data = train_dat[, c("OS_MONTHS","OS_STATUS", expr_vars)], ties = "efron")
  cv_risk[test_idx] <- predict(cox_fit, newdata = test_dat[, expr_vars, drop = FALSE], type = "lp")
  
  s <- summary(cox_fit)
  beta_list[[i]] <- s$coefficients[, "coef"]
}

df$cv_risk <- cv_risk

# ---- Violin: CV risk by ELN ----
p_cv <- ggplot(df, aes(x = RISK_CYTO_updated, y = cv_risk, fill = RISK_CYTO_updated)) +
  geom_violin(trim = FALSE, width = 0.4) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black", fatten = 1) +
  scale_fill_manual(values = c("Good" = "grey80", "Intermediate" = "grey60", "Poor" = "red3")) +
  labs(title = "Distribution of Cross-Validated Cox Risk Scores",
       x = "ELN Risk Category", y = "Cross-validated risk score") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

# ---- Full-fit Cox for coefficients + full risk ----
cox_full <- coxph(Surv(OS_MONTHS, OS_STATUS) ~ ., data = df_expression[, c("OS_MONTHS","OS_STATUS", expr_vars)], ties = "efron")
df$risk_score_full <- predict(cox_full, newdata = df_expression[, expr_vars, drop = FALSE], type = "lp")

coef_tab <- as.data.frame(summary(cox_full)$coefficients)
coef_df <- tibble::tibble(
  Feature = rownames(coef_tab),
  Beta = coef_tab$coef,
  SE   = coef_tab[,"se(coef)"]
)

p_full <- ggplot(df, aes(x = RISK_CYTO_updated, y = risk_score_full, fill = RISK_CYTO_updated)) +
  geom_violin(trim = FALSE, width = 0.4) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, color = "black", fatten = 1) +
  scale_fill_manual(values = c("Good" = "grey80", "Intermediate" = "grey60", "Poor" = "red3")) +
  labs(title = "Distribution of Predicted Cox Risk Scores (Full Fit)",
       x = "ELN Risk Category", y = "Risk score") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5))

gridExtra::grid.arrange(p_cv, p_full, ncol = 2)

# Full-fit median & IQR
med_full <- median(df$risk_score_full, na.rm = TRUE)
q1_full  <- quantile(df$risk_score_full, 0.25, na.rm = TRUE)
q3_full  <- quantile(df$risk_score_full, 0.75, na.rm = TRUE)
cat(sprintf("Full-fit risk — median: %.3f, IQR: %.3f–%.3f\n", med_full, q1_full, q3_full))
