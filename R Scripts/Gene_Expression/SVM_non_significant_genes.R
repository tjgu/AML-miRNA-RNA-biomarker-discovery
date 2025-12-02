############################################################
# Mixed & Random Non-Significant Gene Panels (TCGA-LAML)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Preprocess TCGA-LAML gene expression + ELN 2022 clinical data
#   - Train SVM (RBF) classifier on a fixed "Mixed" gene panel
#   - Generate ROC, AUC, confusion matrix, and metrics for Mixed panel
#   - Build 100 random non-significant gene panels (same size as Top panel)
#   - Train SVM for each random panel, compute ROC + metrics
#   - Construct an average ROC curve with 95% CI band for random panels
#   - Save all tables and plots for reproducible comparison
############################################################

rm(list = ls())
set.seed(1)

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
  library(e1071)
  library(pROC)
  library(caret)
  library(plotROC)
  library(reshape2)
  library(readr)
})

# -------------------------------
# Directories (adjust as needed)
# -------------------------------
DIR_TCGA   <- "~/Documents/AML_Analysis/TCGA/Data"
DIR_OUT    <- "~/Documents/AML_Analysis/Validation/Results"
DIR_TAB    <- file.path(DIR_OUT, "SVM_tables_Mixed_Random")
DIR_PLOTS  <- file.path(DIR_OUT, "Plots", "Mixed_Random_TCGA")
DIR_RANDOM <- file.path(DIR_OUT, "Random_non_sig_TCGA")

dir.create(DIR_OUT,    recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TAB,    recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PLOTS,  recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_RANDOM, recursive = TRUE, showWarnings = FALSE)

# -------------------------------
# 1. Load TCGA gene expression + clinical
# -------------------------------
setwd(DIR_TCGA)

# Gene expression (genes x samples, CPM-filtered)
gene_expression <- read.table("renormalized_separate_cpm(>1)_TCGA_UQ.txt")

# Clinical data with ELN_2022_risk
patient_orderd <- read.csv("TCGA_clinical_updated_ELN2022.csv")

# --- Harmonize IDs: "TCGA.AB.2803" -> "TCGA-AB-2803" ---
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

old_colnames <- colnames(gene_expression)
short_ids    <- gsub("TCGA\\.", "", old_colnames)
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_colnames

# Drop samples without mapped clinical IDs
gene_expression <- gene_expression[, !is.na(colnames(gene_expression)), drop = FALSE]

# Transpose to samples x genes
expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- rownames(expression)

# Keep patients with non-missing ELN_2022_risk
filtered_data <- patient_orderd %>%
  filter(ELN_2022_risk != "NA")

# Select relevant clinical columns
patient_orderd_sub <- filtered_data[, c("PATIENT_ID", "OS_MONTHS", "OS_STATUS",
                                        "AGE_CATEGORY", "ELN_2022_risk")]

# Convert OS_STATUS to numeric event indicator (1 = event, 0 = censored)
patient_orderd_sub$OS_Status <- as.numeric(sub(":.*", "", patient_orderd_sub$OS_STATUS))

# Merge clinical + expression
survival_data <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
rownames(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[, -1]  # drop PATIENT_ID column

# Remove patients with OS_MONTHS <= 0 and exclude Intermediate ELN risk
survival_data_clean <- survival_data[
  survival_data$OS_MONTHS > 0 &
    !(survival_data$ELN_2022_risk == "Intermediate"),
]

# Identify gene expression columns (everything except clinical variables)
gene_columns <- setdiff(
  colnames(survival_data_clean),
  c("OS_MONTHS", "OS_Status", "AGE_CATEGORY", "ELN_2022_risk", "OS_STATUS")
)

# -------------------------------
# 2. Define gene panels
# -------------------------------

# (i) Known genes (from earlier TCGA gene script)
genes_Adverse_k <- c("CALCOCO2", "CTGF", "CXCL3", "ABCC4", "ETFB", "TAL1", "HMGA2", "GATA1")
genes_Favorable_k <- c("FHL2", "GDF15", "C1QBP", "MDH2", "OTUB1", "RNF182", "NAGLU")
genes_known <- c(genes_Adverse_k, genes_Favorable_k)

# (ii) Novel genes
genes_Adverse_u <- c("CCDC57", "DSN1", "FAM89A", "MRPL16", "FKBP5", "ZNF793",
                     "GNL3", "APOE", "NCKAP5L", "DOCK6")
genes_Favorable_u <- c("AFAP1L1", "CDC37", "FUT1", "IQCE", "ITGB4", "DEPDC7",
                       "IRF8", "IRF7", "MLEC", "GDF11")
genes_novel <- c(genes_Adverse_u, genes_Favorable_u)

# Union of all "signal" genes to exclude when sampling random panels
signal_genes <- unique(c(genes_known, genes_novel, genes_used))

top_genes <- c("HMGA2", "FHL2", "DEPDC7", "MLEC", "ZNF793", "CTGF", "NAGLU", "TAL1",
               "CCDC57", "MDH2", "MRPL16", "C1QBP", "IRF8", "GNL3", "APOE", "GATA1",
               "RNF182", "CXCL3", "NCKAP5L")

# -------------------------------
# Helper: build BinaryRisk (Adverse vs Favorable)
# -------------------------------
survival_data_clean$BinaryRisk <- factor(
  ifelse(survival_data_clean$ELN_2022_risk == "Adverse", "Adverse", "Favorable"),
  levels = c("Adverse", "Favorable")
)



############################################################
# 3. Random Non-Significant Genes: 100 panels, Avg ROC + CI
############################################################

set.seed(100)
target_n <- 100   # number of successful random panels
max_runs <- 5000  # safety cap

results_list <- list()
roc_curves   <- list()

# Candidate pool: all genes except the "signal" genes
candidate_genes <- intersect(gene_columns, colnames(survival_data_clean))
non_sig_genes   <- setdiff(candidate_genes, signal_genes)

# Random panel size = length of "known+novel" panel
random_panel_size <- length(top_genes)
cat("Sampling", target_n, "random panels of size", random_panel_size,
    "from", length(non_sig_genes), "non-significant genes.\n")

for (i in seq_len(max_runs)) {
  res <- try({
    # Sample random gene panel
    genes_random <- sample(non_sig_genes, random_panel_size, replace = FALSE)
    
    df <- survival_data_clean[, c("BinaryRisk", genes_random)]
    df <- na.omit(df)
    
    if (length(unique(df$BinaryRisk)) < 2) {
      stop("Only one class present in this random sample.")
    }
    
    X <- scale(df[, genes_random, drop = FALSE])
    y <- df$BinaryRisk
    
    ctrl <- trainControl(
      method = "cv", number = 5,
      classProbs = TRUE,
      summaryFunction = twoClassSummary,
      savePredictions = TRUE
    )
    
    svm_fit <- train(
      x = X, y = y,
      method = "svmRadial",
      metric = "ROC",
      trControl = ctrl,
      preProcess = c("center", "scale"),
      tuneLength = 5
    )
    
    best <- svm_fit$bestTune
    preds <- svm_fit$pred %>%
      dplyr::filter(sigma == best$sigma, C == best$C)
    
    roc_obj <- roc(preds$obs, preds$Adverse,
                   levels = c("Adverse", "Favorable"))
    auc_val <- as.numeric(auc(roc_obj))
    
    opt_thresh <- coords(roc_obj, "best", ret = "threshold")
    # → gives the probability cutoff that maximizes (sensitivity + specificity − 1)
    
    # --- 3️⃣ Generate class predictions using optimal threshold ---
    preds$pred_opt = factor(
      ifelse(preds$Adverse > opt_thresh$threshold, "Adverse", "Favorable"),
      levels = c("Adverse", "Favorable")
    )

    cm_r <- confusionMatrix(preds$pred_opt, preds$obs)
    
    results_list[[length(results_list) + 1]] <- data.frame(
      Run      = i,
      AUC      = auc_val,
      Accuracy = as.numeric(cm_r$overall["Accuracy"]),
      Precision= as.numeric(cm_r$byClass["Pos Pred Value"]),
      Recall   = as.numeric(cm_r$byClass["Sensitivity"]),
      F1       = 2 * cm_r$byClass["Pos Pred Value"] * cm_r$byClass["Sensitivity"] /
        (cm_r$byClass["Pos Pred Value"] + cm_r$byClass["Sensitivity"])
    )
    roc_curves[[length(roc_curves) + 1]] <- roc_obj
    
    if (length(results_list) >= target_n) break
  }, silent = TRUE)
  
  if (length(results_list) >= target_n) break
}

cat("Successfully fitted", length(results_list), "random panels.\n")

# Save random-panel ROC objects + metrics
saveRDS(roc_curves, file = file.path(DIR_RANDOM, "ROC_100_randomGenes_TCGA.rds"))
write_csv(dplyr::bind_rows(results_list),
          file.path(DIR_RANDOM, "Metrics_100_randomGenes_TCGA.csv"))

# -------------------------------
# 6. Average ROC + 95% CI for Random Panels
# -------------------------------
roc_curves <- readRDS(file.path(DIR_RANDOM, "ROC_100_randomGenes_TCGA.rds"))

fpr_grid  <- seq(0, 1, by = 0.001)
spec_grid <- 1 - fpr_grid

# Interpolate TPR at a common specificity grid
get_tpr <- function(rc, spec_grid) {
  approx(
    x    = rc$specificities,
    y    = rc$sensitivities,
    xout = spec_grid,
    rule = 2, ties = "ordered"
  )$y
}

tpr_mat <- sapply(roc_curves, function(rc) get_tpr(rc, spec_grid))
tpr_lower <- apply(tpr_mat, 1, quantile, probs = 0.025, na.rm = TRUE)
tpr_upper <- apply(tpr_mat, 1, quantile, probs = 0.975, na.rm = TRUE)
tpr_mean  <- rowMeans(tpr_mat, na.rm = TRUE)

auc_vals <- as.numeric(sapply(roc_curves, auc))
auc_mean <- mean(auc_vals)
auc_ci   <- 1.96 * sd(auc_vals) / sqrt(length(auc_vals))

# Plot average ROC for random non-significant genes
tiff(file.path(DIR_PLOTS, "ROC_Non_sig_GE_TCGA_genes.tiff"),
     width = 6, height = 6, units = "in", res = 300)

plot(NA, NA, xlim = c(0, 1), ylim = c(0, 1),
     xlab = "False Positive Rate",
     ylab = "True Positive Rate",
     main = "Average ROC Curve for Random Non-Significant Genes\n(TCGA-LAML)")

polygon(
  c(fpr_grid, rev(fpr_grid)),
  c(tpr_lower, rev(tpr_upper)),
  col = adjustcolor("#1f7a1f", alpha.f = 0.18),
  border = NA
)
lines(fpr_grid, tpr_mean, col = "#1f7a1f", lwd = 2.5)
abline(a = 0, b = 1, lty = 2, col = "grey60")

legend(
  "bottomright",
  legend = sprintf(
    "Mean AUC = %.3f (95%% CI: %.3f - %.3f, n = %d)",
    auc_mean, auc_mean - auc_ci, auc_mean + auc_ci, length(auc_vals)
  ),
  col = "#1f7a1f", lwd = 2, bty = "n"
)

dev.off()

message("Done. Mixed + random-panel results in:\n  Tables: ", DIR_TAB,
        "\n  Random metrics/ROCs: ", DIR_RANDOM,
        "\n  Plots: ", DIR_PLOTS)
