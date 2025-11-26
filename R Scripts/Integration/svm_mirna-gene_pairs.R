############################################################
# SVM (RBF) for miRNA–Gene Pairs, TCGA -> GAML (external)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Train SVM classifiers on TCGA-LAML:
#       1) Pair genes only
#       2) Pair miRNAs only
#       3) Combined miRNA+gene pairs
#   - Outcome: ELN_2022_risk (Adverse vs Favorable)
#   - 5-fold CV, out-of-fold ROC/AUC and metrics
#   - Apply TCGA-trained models to GAML:
#       Tumor -> Adverse, Normal -> Favorable
#   - Use the SAME TCGA-derived thresholds in GAML
#   - Generate ROC curves for TCGA & GAML for all three panels
############################################################

rm(list = ls())
set.seed(1)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(ggplot2)
  library(e1071)
  library(caret)
  library(pROC)
})

# -------------------------------
# Directories (adjust as needed)
# -------------------------------
DIR_TCGA   <- "~/Documents/AML_Analysis/TCGA/Data"
DIR_TCGA_miR <- "~/Documents/miRNA/TCGA/Data"
DIR_GAML   <- "~/Documents/AML_Analysis/GAML/Data"
DIR_OUT    <- "~/Documents/Integration/Results"
DIR_TAB    <- file.path(DIR_OUT, "SVM_pairs_TCGA_GAML")
DIR_PLOTS  <- file.path(DIR_OUT, "ROC_pairs_TCGA_GAML")

dir.create(DIR_OUT,   recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TAB,   recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PLOTS, recursive = TRUE, showWarnings = FALSE)

# ===============================
# 1. Helper functions
# ===============================

# Map ELN_2022_risk to Adverse / Favorable (TCGA)
tcga_make_binary <- function(x) {
  out <- ifelse(x == "Adverse", "Adverse",
                ifelse(x == "Favorable", "Favorable", NA_character_))
  factor(out, levels = c("Adverse", "Favorable"))
}

# Map GAML tumor/normal to Adverse/Favorable
gaml_make_binary <- function(x) {
  out <- ifelse(x == "Tumor", "Adverse",
                ifelse(x == "Normal", "Favorable", NA_character_))
  factor(out, levels = c("Adverse", "Favorable"))
}

# Generic SVM fit for a panel on TCGA
fit_svm_panel <- function(df, outcome_col, feature_list, panel_name) {
  have <- intersect(feature_list, colnames(df))
  miss <- setdiff(feature_list, have)
  if (length(miss) > 0) {
    message(sprintf("[%s] WARNING: dropped %d missing features: %s",
                    panel_name, length(miss), paste(miss, collapse = ", ")))
  }
  stopifnot(outcome_col %in% colnames(df))
  dat <- df[, c(outcome_col, have), drop = FALSE]
  
  dat <- na.omit(dat)
  y <- dat[[outcome_col]]
  x <- dat[, have, drop = FALSE]
  
  ctrl <- trainControl(
    method = "cv",
    number = 5,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = TRUE
  )
  
  svm_fit <- train(
    x = x, y = y,
    method = "svmRadial",
    metric = "ROC",
    trControl = ctrl,
    preProcess = c("center", "scale"),
    tuneLength = 5
  )
  
  best  <- svm_fit$bestTune
  preds <- svm_fit$pred %>%
    dplyr::filter(sigma == best$sigma, C == best$C)
  
  roc_obj <- roc(preds$obs, preds$Adverse,
                 levels = c("Adverse", "Favorable"), quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  # Use 0.5 for reporting, but we'll also compute optimal threshold
  preds$pred_0.5 <- factor(
    ifelse(preds$Adverse > 0.5, "Adverse", "Favorable"),
    levels = c("Adverse", "Favorable")
  )
  cm <- confusionMatrix(preds$pred_0.5, preds$obs, positive = "Adverse")
  
  # Optimal threshold from ROC
  thr_obj <- coords(roc_obj, "best", ret = "threshold")
  opt_thr <- as.numeric(thr_obj["threshold"])
  
  list(
    model    = svm_fit,
    preds    = preds,
    roc      = roc_obj,
    auc      = auc_val,
    cm       = cm,
    opt_thr  = opt_thr,
    features = have
  )
}

# Build external feature matrix so column names match training features
align_external_features <- function(external_df, train_features) {
  X <- data.frame(row.names = rownames(external_df))
  for (f in train_features) {
    # direct match
    if (f %in% colnames(external_df)) {
      X[[f]] <- external_df[[f]]
    } else if (paste0("miR__", f) %in% colnames(external_df)) {
      X[[f]] <- external_df[[paste0("miR__", f)]]
    } else if (paste0("GE__", f) %in% colnames(external_df)) {
      X[[f]] <- external_df[[paste0("GE__", f)]]
    } else {
      warning("Feature ", f, " not found in external data; filling with NA.")
      X[[f]] <- NA_real_
    }
  }
  X
}

# Predict on external data using trained model and a fixed threshold
predict_external_panel <- function(
    caret_model,
    external_df,
    outcome_col,
    train_features,
    panel_name,
    thr
) {
  stopifnot(outcome_col %in% colnames(external_df))
  
  dat <- external_df[, c(outcome_col, colnames(external_df)), drop = FALSE]
  dat <- dat[!is.na(dat[[outcome_col]]), , drop = FALSE]
  rownames(dat) <- make.unique(as.character(seq_len(nrow(dat))))
  
  # build aligned X
  X_ext <- align_external_features(dat, train_features)
  y_ext <- dat[[outcome_col]]
  
  prob <- predict(caret_model, newdata = X_ext, type = "prob")
  if (!all(c("Adverse", "Favorable") %in% colnames(prob))) {
    stop("Expected probability columns named 'Adverse' and 'Favorable'.")
  }
  
  cls <- ifelse(prob[["Adverse"]] > thr, "Adverse", "Favorable")
  cls <- factor(cls, levels = c("Adverse", "Favorable"))
  
  roc_obj <- roc(y_ext, prob[["Adverse"]],
                 levels = c("Adverse", "Favorable"), quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  cm <- confusionMatrix(cls, y_ext, positive = "Adverse")
  
  out <- data.frame(
    SampleID   = rownames(dat),
    True       = y_ext,
    Prob_Adverse    = prob[["Adverse"]],
    Prob_Favorable  = prob[["Favorable"]],
    Pred_thr   = cls
  )
  
  write.csv(
    out,
    file = file.path(DIR_TAB, paste0("SVM_pairs_", panel_name, "_GAML_external.csv")),
    row.names = FALSE
  )
  
  list(
    preds = out,
    roc   = roc_obj,
    auc   = auc_val,
    cm    = cm
  )
}

plot_rocs <- function(roc_list, name_list, title, outfile, auc_list = NULL) {
  stopifnot(length(roc_list) == length(name_list))
  cols <- c("purple", "green4", "orange")
  
  tiff(outfile, width = 6, height = 6, units = "in", res = 300)
  on.exit(dev.off(), add = TRUE)
  
  plot.roc(
    roc_list[[1]],
    col = cols[1], lwd = 2, legacy.axes = TRUE,
    main = title,
    xlab = "False Positive Rate",
    ylab = "True Positive Rate"
  )
  if (length(roc_list) > 1) {
    for (i in 2:length(roc_list)) {
      plot.roc(
        roc_list[[i]],
        col = cols[i], lwd = 2, add = TRUE
      )
    }
  }
  
  if (is.null(auc_list)) {
    auc_text <- vapply(roc_list, function(r) sprintf("%.3f", as.numeric(auc(r))), character(1))
  } else {
    stopifnot(length(auc_list) == length(roc_list))
    auc_text <- sprintf("%.3f", auc_list)
  }
  
  legend(
    "bottomright",
    legend = paste0(name_list, " (AUC = ", auc_text, ")"),
    col = cols[seq_along(roc_list)],
    lwd = 2, lty = 1
  )
}

# ===============================
# 2. TCGA: Load expression + clinical
# ===============================
message("Loading TCGA gene & miRNA data...")

## Clinical
clin_tcga <- read.csv(file.path(DIR_TCGA, "TCGA_clinical_updated_ELN2022.csv"))

## ID mapping (2803 -> TCGA-AB-2803)
id_mapping <- clin_tcga %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

## Gene expression
gene_expression <- read.table(
  file.path(DIR_TCGA, "renormalized_separate_cpm(>1)_TCGA_UQ.txt"),
  header = TRUE, check.names = FALSE
)
old_col <- colnames(gene_expression)
short_ids <- gsub("TCGA\\.", "", old_col)
new_col  <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_col
gene_expression <- gene_expression[, !is.na(colnames(gene_expression)), drop = FALSE]

gene_tcga <- as.data.frame(t(gene_expression))
gene_tcga$PATIENT_ID <- rownames(gene_tcga)

## miRNA expression
miR_raw <- read.table(
  file.path(DIR_TCGA_miR, "miRNA_cpm(>1)_TCGA.txt"),
  header = TRUE, row.names = 1, check.names = FALSE
)
miR_cols <- colnames(miR_raw)
short_ids_miR <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", miR_cols)
new_cols_miR  <- id_mapping$PATIENT_ID[match(short_ids_miR, id_mapping$short_id)]
colnames(miR_raw) <- new_cols_miR
miR_raw <- miR_raw[, !is.na(colnames(miR_raw)), drop = FALSE]

miR_tcga <- as.data.frame(t(miR_raw))
miR_tcga$PATIENT_ID <- rownames(miR_tcga)

## Merge clinical + expression
clin_tcga_sub <- clin_tcga %>%
  filter(ELN_2022_risk != "N.D.") %>%
  select(PATIENT_ID, ELN_2022_risk)

tcga_merged <- clin_tcga_sub %>%
  left_join(miR_tcga,  by = "PATIENT_ID") %>%
  left_join(gene_tcga, by = "PATIENT_ID")

rownames(tcga_merged) <- tcga_merged$PATIENT_ID
tcga_merged <- tcga_merged[, -1, drop = FALSE]

tcga_pairs <- tcga_merged %>%
  filter(ELN_2022_risk %in% c("Adverse", "Favorable")) %>%
  mutate(BinaryRisk = tcga_make_binary(ELN_2022_risk))

# ===============================
# 3. Define pair panels
# ===============================
# Pair miRNAs (as given)
miR_pairs <- c(
  "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-942-5p|hsa-mir-942",
  "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-26a-5p|hsa-mir-26a-2",
  "hsa-miR-181a-3p|hsa-mir-181a-1",
  "hsa-miR-1260a|hsa-mir-1260a"
)

# Pair genes (as given)
genes_pairs <- c("FHL2", "HMGA2", "APOE", "MDH2", "MLEC", "CCDC57", "DEPDC7", "IRF8")

# Combined panel
pairs_all <- unique(c(miR_pairs, genes_pairs))

# ===============================
# 4. Train on TCGA for all 3 panels
# ===============================
message("Training SVMs on TCGA for pair panels...")

fit_gene_tcga  <- fit_svm_panel(tcga_pairs, "BinaryRisk", genes_pairs, "pairs_genes")
fit_miR_tcga   <- fit_svm_panel(tcga_pairs, "BinaryRisk", miR_pairs,   "pairs_miRNA")
fit_pairs_tcga <- fit_svm_panel(tcga_pairs, "BinaryRisk", pairs_all,   "pairs_combined")

# Save predictions / metrics (optional, simple version)
saveRDS(fit_gene_tcga$model,  file.path(DIR_TAB, "svm_pairs_genes_TCGA.rds"))
saveRDS(fit_miR_tcga$model,   file.path(DIR_TAB, "svm_pairs_miRNA_TCGA.rds"))
saveRDS(fit_pairs_tcga$model, file.path(DIR_TAB, "svm_pairs_combined_TCGA.rds"))

# TCGA ROC plots
plot_rocs(
  roc_list  = list(fit_gene_tcga$roc, fit_miR_tcga$roc, fit_pairs_tcga$roc),
  name_list = c("Genes", "miRNAs", "miRNA:Target"),
  title     = "Training on TCGA-LAML (Pairs Panels)",
  outfile   = file.path(DIR_PLOTS, "ROC_TCGA_pairs_panels.tiff")
)

# ===============================
# 5. Load GAML combined expression
# ===============================
message("Loading GAML combined expression...")

gaml_combined <- file.path(DIR_GAML, "combined_expression_miRNA_GE.txt")
gaml_raw <- read.delim(gaml_combined, check.names = FALSE)

# Clean column names
colnames(gaml_raw) <- gsub("\\.", "-", colnames(gaml_raw))
colnames(gaml_raw) <- gsub("(hsa-miR-[^-]+-[^-]+)-hsa-mir", "\\1|hsa-mir", colnames(gaml_raw))
colnames(gaml_raw)[colnames(gaml_raw) == "hsa-miR-1260a|hsa-mir-1260a"] <- "hsa-miR-1260a|hsa-mir-1260a"

# Assume 'Type' column exists: Tumor / Normal
stopifnot("Type" %in% colnames(gaml_raw))
gaml_raw$BinaryRisk <- gaml_make_binary(gaml_raw$Type)

# Use everything except obvious non-expression ID columns
id_cols  <- intersect(colnames(gaml_raw), c("Index", "bioid", "SRR", "GAML", "Type", "BinaryRisk"))
gaml_x   <- gaml_raw[, setdiff(colnames(gaml_raw), id_cols), drop = FALSE]

gaml_pairs <- cbind(
  BinaryRisk = gaml_raw$BinaryRisk,
  gaml_x
)
rownames(gaml_pairs) <- make.unique(as.character(seq_len(nrow(gaml_pairs))))

# ===============================
# 6. External validation: GAML
#    using same TCGA thresholds
# ===============================
message("External validation on GAML (pairs panels)...")

res_gene_ext <- predict_external_panel(
  caret_model   = fit_gene_tcga$model,
  external_df   = gaml_pairs,
  outcome_col   = "BinaryRisk",
  train_features= fit_gene_tcga$features,
  panel_name    = "genes",
  thr           = fit_gene_tcga$opt_thr
)

res_miR_ext <- predict_external_panel(
  caret_model   = fit_miR_tcga$model,
  external_df   = gaml_pairs,
  outcome_col   = "BinaryRisk",
  train_features= fit_miR_tcga$features,
  panel_name    = "miRNA",
  thr           = fit_miR_tcga$opt_thr
)

res_pairs_ext <- predict_external_panel(
  caret_model   = fit_pairs_tcga$model,
  external_df   = gaml_pairs,
  outcome_col   = "BinaryRisk",
  train_features= fit_pairs_tcga$features,
  panel_name    = "miRNA_gene_pairs",
  thr           = fit_pairs_tcga$opt_thr
)

# GAML ROC plot
plot_rocs(
  roc_list  = list(res_gene_ext$roc, res_miR_ext$roc, res_pairs_ext$roc),
  name_list = c("Genes", "miRNAs", "miRNA:Target"),
  title     = "Validation on GAML (Pairs Panels)",
  outfile   = file.path(DIR_PLOTS, "ROC_GAML_pairs_panels.tiff")
)

# ===============================
# 7. Print quick summary
# ===============================
cat("\n--- TCGA AUCs ---\n")
cat("Genes:        ", round(fit_gene_tcga$auc, 3), "\n")
cat("miRNAs:       ", round(fit_miR_tcga$auc, 3), "\n")
cat("miRNA:Target: ", round(fit_pairs_tcga$auc, 3), "\n")

cat("\n--- GAML AUCs (external, TCGA models) ---\n")
cat("Genes:        ", round(res_gene_ext$auc, 3), "\n")
cat("miRNAs:       ", round(res_miR_ext$auc, 3), "\n")
cat("miRNA:Target: ", round(res_pairs_ext$auc, 3), "\n")

message("Done. Tables in: ", DIR_TAB, " | Plots in: ", DIR_PLOTS)
