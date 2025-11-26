############################################################
# Assessment of added prognostic value beyond ELN-2022
# TCGA-LAML: Cox PH models 1–5B with AIC comparison
# Author: Hasini Gammune, Ph.D.
#
# Model 1 : AGE_CATEGORY + SEX + ELN_2022_risk
# Model 2 : Model 1 + continuous molecular risk_score_full
# Model 3A: AGE_CATEGORY + SEX + ELN_2022_risk
# Model 3B: AGE_CATEGORY + SEX + molecular RISK_GROUP (High/Low)
# Model 4A: AGE_CATEGORY + SEX + ELN_2022_risk + all miRNA+gene pair markers
# Model 4B: AGE_CATEGORY + SEX + all miRNA+gene pair markers (no ELN)
# Model 5A: AGE_CATEGORY + SEX + ELN_2022_risk + gene-only panel
# Model 5B: AGE_CATEGORY + SEX + gene-only panel (no ELN)
#
############################################################

## ----------------------------
## 1. Libraries
## ----------------------------
library(survival)
library(dplyr)
library(readr)
library(ggplot2)

## ----------------------------
## 2. Input data
## ----------------------------

# Expression + risk score file (already contains risk_score_full)
expr_file <- "~/Cox_Regression/expression_merged_risk.csv"

# Clinical file with ELN-2022 risk
clin_file <- "TCGA_clinical_updated_ELN2022.csv"

# ---- 2.1 Load base expression/risk data ----
gene_expression <- read.csv(expr_file, row.names = 1, check.names = FALSE)
gene_expression$sample <- rownames(gene_expression)

# ---- 2.2 Merge ELN-2022 risk ----
clin <- read.csv(clin_file, check.names = FALSE)
eln_df <- clin %>%
  dplyr::select(PATIENT_ID, ELN_2022_risk) %>%
  dplyr::rename(sample = PATIENT_ID)

gene_expression <- dplyr::left_join(gene_expression, eln_df, by = "sample")

# ---- 2.3 Basic cleaning ----

# Make sure OS_STATUS is numeric (0/1) if stored as "1:DECEASED" style
if (!is.numeric(gene_expression$OS_STATUS)) {
  gene_expression$OS_STATUS <- as.numeric(sub(":.*", "", gene_expression$OS_STATUS))
}

# Drop samples without OS or ELN information
gene_expression <- gene_expression %>%
  dplyr::filter(!is.na(OS_MONTHS),
                !is.na(OS_STATUS),
                !is.na(AGE_CATEGORY),
                !is.na(SEX),
                !is.na(ELN_2022_risk))

# Set factor levels explicitly
gene_expression$AGE_CATEGORY   <- factor(gene_expression$AGE_CATEGORY)
gene_expression$SEX           <- factor(gene_expression$SEX)
gene_expression$ELN_2022_risk <- factor(gene_expression$ELN_2022_risk,
                                        levels = c("Favorable", "Intermediate", "Adverse"))

## ----------------------------
## 3. Molecular risk group (High / Low)
## ----------------------------

# If risk_score_full not present, stop
stopifnot("risk_score_full" %in% colnames(gene_expression))

# Choose threshold for defining High vs Low risk
# - Here we use median; replace with ROC-derived threshold if available.
risk_thresh <- median(gene_expression$risk_score_full, na.rm = TRUE)
cat("Using risk score threshold =", round(risk_thresh, 3), "\n")

gene_expression$risk_group <- ifelse(gene_expression$risk_score_full >= risk_thresh,
                                     "High", "Low")
gene_expression$risk_group <- factor(gene_expression$risk_group,
                                     levels = c("Low", "High"))

## ----------------------------
## 4. Marker panels
## ----------------------------

# 4.1 miRNA+gene pair panel (10 pairs → genes + miRNAs)
#     Replace with the final set used in your manuscript.
pair_genes <- c("MLEC", "FHL2", "HMGA2", "MDH2",
                "APOE", "DEPDC7", "IRF8", "CCDC57")

pair_miRs <- c("hsa-miR-26a-5p", "hsa-miR-3613-5p",
               "hsa-miR-942-5p", "hsa-miR-32-5p",
               "hsa-miR-1260a", "hsa-miR-181a-3p")
# (If you have more miRNAs in the 10 pairs, add them here.)

marker_pairs <- c(pair_genes, pair_miRs)
marker_pairs <- intersect(marker_pairs, colnames(gene_expression))  # keep only existing columns

# 4.2 Gene-only panel (e.g., 8-gene signature)
gene_panel <- c("MLEC", "FHL2", "HMGA2", "MDH2",
                "APOE", "DEPDC7", "IRF8", "CCDC57")
gene_panel <- intersect(gene_panel, colnames(gene_expression))

cat("Pair panel size   =", length(marker_pairs), "markers\n")
cat("Gene-only panel   =", length(gene_panel),  "genes\n")

## ----------------------------
## 5. Helper: fit Cox & summarize
## ----------------------------

fit_cox_model <- function(formula, data, model_name = "") {
  # Keep only rows with complete data for variables in formula
  vars_in_formula <- all.vars(formula)
  data_model <- data[, vars_in_formula, drop = FALSE]
  data_model <- na.omit(data_model)
  
  fit <- coxph(formula, data = data_model)
  sm  <- summary(fit)$coefficients
  
  raw_p <- sm[, "Pr(>|z|)"]
  adj_p <- p.adjust(raw_p, method = "fdr")
  
  sm_df <- cbind(sm, adj_pval = adj_p)
  sm_df <- as.data.frame(sm_df)
  
  list(
    name   = model_name,
    fit    = fit,
    aic    = AIC(fit),
    coef   = sm_df,
    n      = nrow(data_model)
  )
}

## ----------------------------
## 6. Define and fit Models 1–5B
## ----------------------------

# Surv object: OS_MONTHS & OS_STATUS
# (Assumes OS_STATUS is 1 = event, 0 = censored)
# ---------------------------------------------------

# Model 1: AGE_CATEGORY + SEX + ELN_2022_risk
form_m1 <- Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY + SEX + ELN_2022_risk
m1 <- fit_cox_model(form_m1, gene_expression, "Model 1: Clinical (ELN)")

# Model 2: Model 1 + continuous risk_score_full
form_m2 <- Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY + SEX + ELN_2022_risk + risk_score_full
m2 <- fit_cox_model(form_m2, gene_expression, "Model 2: Clinical + RiskScore")

# For categorical comparison, we keep same data but use risk_group instead of ELN
# Model 3A: AGE_CATEGORY + SEX + ELN_2022_risk (same structure as Model 1)
form_m3a <- Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY + SEX + ELN_2022_risk
m3a <- fit_cox_model(form_m3a, gene_expression, "Model 3A: Clinical (ELN)")

# Model 3B: AGE_CATEGORY + SEX + risk_group
form_m3b <- Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY + SEX + risk_group
m3b <- fit_cox_model(form_m3b, gene_expression, "Model 3B: Clinical + Molecular Group")

# Model 4A: Clinical + all miRNA+gene pair markers
if (length(marker_pairs) == 0) {
  warning("No pair panel markers found in data; Model 4A/4B will be skipped.")
  m4a <- m4b <- NULL
} else {
  rhs_4a <- reformulate(
    c("AGE_CATEGORY", "SEX", "ELN_2022_risk", marker_pairs),
    response = "Surv(OS_MONTHS, OS_STATUS)"
  )
  form_m4a <- rhs_4a
  m4a <- fit_cox_model(form_m4a, gene_expression,
                       "Model 4A: Clinical + miRNA+gene pairs")
  
  # Model 4B: miRNA+gene pair markers only (no ELN)
  rhs_4b <- reformulate(
    c("AGE_CATEGORY", "SEX", marker_pairs),
    response = "Surv(OS_MONTHS, OS_STATUS)"
  )
  form_m4b <- rhs_4b
  m4b <- fit_cox_model(form_m4b, gene_expression,
                       "Model 4B: miRNA+gene pairs (no ELN)")
}

# Model 5A: Clinical + gene-only panel
if (length(gene_panel) == 0) {
  warning("No gene panel markers found in data; Model 5A/5B will be skipped.")
  m5a <- m5b <- NULL
} else {
  rhs_5a <- reformulate(
    c("AGE_CATEGORY", "SEX", "ELN_2022_risk", gene_panel),
    response = "Surv(OS_MONTHS, OS_STATUS)"
  )
  form_m5a <- rhs_5a
  m5a <- fit_cox_model(form_m5a, gene_expression,
                       "Model 5A: Clinical + Gene panel")
  
  # Model 5B: gene-only panel (no ELN)
  rhs_5b <- reformulate(
    c("AGE_CATEGORY", "SEX", gene_panel),
    response = "Surv(OS_MONTHS, OS_STATUS)"
  )
  form_m5b <- rhs_5b
  m5b <- fit_cox_model(form_m5b, gene_expression,
                       "Model 5B: Gene panel (no ELN)")
}

## ----------------------------
## 7. Collect AICs and export
## ----------------------------

# Gather model objects that exist
models_list <- list(m1, m2, m3a, m3b, m4a, m4b, m5a, m5b)
models_list <- models_list[!vapply(models_list, is.null, logical(1))]

aic_table <- dplyr::bind_rows(lapply(models_list, function(m) {
  data.frame(
    Model = m$name,
    N     = m$n,
    AIC   = m$aic
  )
}))

print(aic_table)

# Optional: save AIC table & coefficient tables for each model
out_dir <- "~/Cox_Regression/Model_Comparison"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(aic_table,
          file.path(out_dir, "AIC_comparison_models1_5B.csv"),
          row.names = FALSE)

# Save coefficient tables
for (m in models_list) {
  safe_name <- gsub("[ :]+", "_", m$name)
  write.csv(m$coef,
            file.path(out_dir, paste0("coefficients_", safe_name, ".csv")),
            row.names = TRUE)
}

cat("\nModel comparison complete.\n",
    "AIC table written to:\n  ", file.path(out_dir, "AIC_comparison_models1_5B.csv"), "\n")
