# =============================================================================
# TCGA-LAML TRAINING AND GAML VALIDATION | MIRNA-BASED SVM CLASSIFIERS
# =============================================================================
# Description:
# Train radial SVM classifiers on TCGA-LAML using known, novel, and selected
# miRNA panels with 5-fold cross-validation. Validate in GAML using histology:
# Tumor = Adverse and Normal = Favorable (not actual ELN-2022 risk groups).
# Compare ROC curves and AUC values for both cohorts.
# Note: External samples are scaled independently, as in the original script.
# =============================================================================

# 01 | LOAD PACKAGES AND SET PATHS -------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(pROC)
  library(caret)
  library(kernlab)
})

data_dir <- "/Data"
plot_dir <- "/Output/miRNA Specific_Step2_TCGA_Discovery_and_GAML_Validation"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# 02 | DEFINE MIRNA PANELS ---------------------------------------------------
sig_novel <- c(
  "hsa-miR-1260a|hsa-mir-1260a", "hsa-miR-1260b|hsa-mir-1260b", "hsa-miR-2355-3p|hsa-mir-2355",
  "hsa-miR-3613-5p|hsa-mir-3613", "hsa-miR-628-5p|hsa-mir-628", "hsa-miR-651-5p|hsa-mir-651",
  "hsa-miR-942-5p|hsa-mir-942", "hsa-miR-140-5p|hsa-mir-140", "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-197-3p|hsa-mir-197", "hsa-miR-582-5p|hsa-mir-582", "hsa-miR-548d-5p|hsa-mir-548d-1"
)

sig_known <- c(
  "hsa-let-7b-3p|hsa-let-7b", "hsa-let-7b-5p|hsa-let-7b", "hsa-let-7d-3p|hsa-let-7d",
  "hsa-miR-101-3p|hsa-mir-101-1", "hsa-miR-101-3p|hsa-mir-101-2", "hsa-miR-106a-5p|hsa-mir-106a",
  "hsa-miR-450a-5p|hsa-mir-450a-1", "hsa-miR-450a-5p|hsa-mir-450a-2", "hsa-miR-107|hsa-mir-107",
  "hsa-miR-10a-5p|hsa-mir-10a", "hsa-miR-142-3p|hsa-mir-142", "hsa-miR-17-3p|hsa-mir-17",
  "hsa-miR-181a-3p|hsa-mir-181a-1", "hsa-miR-186-5p|hsa-mir-186", "hsa-miR-197-3p|hsa-mir-197",
  "hsa-miR-203a-3p|hsa-mir-203a", "hsa-miR-222-3p|hsa-mir-222", "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-26a-5p|hsa-mir-26a-2", "hsa-miR-335-5p|hsa-mir-335", "hsa-miR-374a-3p|hsa-mir-374a",
  "hsa-miR-374a-5p|hsa-mir-374a", "hsa-miR-423-5p|hsa-mir-423", "hsa-miR-424-5p|hsa-mir-424",
  "hsa-miR-542-3p|hsa-mir-542", "hsa-miR-582-5p|hsa-mir-582", "hsa-miR-7-5p|hsa-mir-7-1",
  "hsa-miR-7-5p|hsa-mir-7-2"
)

sig_top <- c(
  "hsa-miR-106a-5p|hsa-mir-106a", "hsa-miR-450a-5p|hsa-mir-450a-1", "hsa-miR-181a-3p|hsa-mir-181a-1",
  "hsa-miR-186-5p|hsa-mir-186", "hsa-miR-197-3p|hsa-mir-197", "hsa-miR-203a-3p|hsa-mir-203a",
  "hsa-miR-26a-5p|hsa-mir-26a-1", "hsa-miR-942-5p|hsa-mir-942", "hsa-let-7b-3p|hsa-let-7b",
  "hsa-miR-1260a|hsa-mir-1260a", "hsa-miR-1260b|hsa-mir-1260b", "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-32-5p|hsa-mir-32", "hsa-miR-335-5p|hsa-mir-335", "hsa-miR-628-5p|hsa-mir-628",
  "hsa-miR-7-5p|hsa-mir-7-2"
)

# 03 | LOAD TCGA-LAML TRAINING DATA ------------------------------------------
tcga <- read.table(
  file.path(data_dir, "TCGA_miRNA_data.txt"), header = TRUE, row.names = 1,
  sep = "\t", quote = "", check.names = FALSE
)
tcga <- na.omit(tcga)
tcga <- tcga[tcga$ELN_2022_risk %in% c("Adverse", "Favorable"), , drop = FALSE]
if (nrow(tcga) == 0) stop("0 TCGA samples after matching expression to clinical data.")
y_train <- factor(tcga$ELN_2022_risk, levels = c("Adverse", "Favorable"))
cat("TCGA samples used:", nrow(tcga), "\n")

# 04 | LOAD GAML VALIDATION DATA ---------------------------------------------
gaml <- read.table(
  file.path(data_dir, "GAML_miRNA_data.txt"), header = TRUE, row.names = 1,
  sep = "\t", quote = "", check.names = FALSE
)
y_gaml <- factor(
  ifelse(gaml$Group == "Tumor", "Adverse", "Favorable"),
  levels = c("Adverse", "Favorable")
)
cat("GAML samples:", nrow(gaml), "(", sum(gaml$Group == "Tumor"),
    "Tumor /", sum(gaml$Group == "Normal"), "Normal)\n")

# 05 | DEFINE TRAINING AND SCORING FUNCTIONS ---------------------------------
fit_svm <- function(mirnas) {
  mirnas <- intersect(mirnas, colnames(tcga))
  set.seed(100)
  control <- trainControl(
    method = "cv", number = 5, classProbs = TRUE,
    summaryFunction = twoClassSummary, savePredictions = TRUE
  )
  train(
    x = scale(tcga[, mirnas, drop = FALSE]), y = y_train,
    method = "svmRadial", metric = "ROC", trControl = control,
    preProcess = c("center", "scale"), tuneLength = 5
  )
}

# Pooled out-of-fold ROC at the selected hyperparameters.
cv_roc <- function(fit) {
  best <- fit$bestTune
  predictions <- fit$pred %>% filter(sigma == best$sigma & C == best$C)
  roc(predictions$obs, predictions$Adverse,
      levels = c("Adverse", "Favorable"), quiet = TRUE)
}

# Return Adverse probabilities; fall back to oriented SVM decision values.
adverse_score <- function(fit, X_test) {
  required_mirnas <- setdiff(colnames(fit$trainingData), ".outcome")
  X_test <- as.data.frame(
    matrix(as.numeric(X_test), nrow = nrow(X_test),
           dimnames = list(NULL, colnames(X_test))), check.names = FALSE
  )
  missing_mirnas <- setdiff(required_mirnas, colnames(X_test))
  if (length(missing_mirnas)) {
    stop("External cohort is missing model miRNAs: ", paste(missing_mirnas, collapse = ", "))
  }
  X_test <- X_test[, required_mirnas, drop = FALSE]
  invalid_mirnas <- colnames(X_test)[colSums(!is.finite(as.matrix(X_test))) > 0]
  if (length(invalid_mirnas)) {
    stop("NA/NaN/Inf after scaling in: ", paste(invalid_mirnas, collapse = ", "))
  }
  
  probabilities <- tryCatch(
    suppressWarnings(predict(fit, newdata = X_test, type = "prob")$Adverse),
    error = function(e) NULL
  )
  if (!is.null(probabilities) && !anyNA(probabilities)) return(probabilities)
  
  warning("caret/kernlab class probabilities failed; using SVM decision values instead")
  X_scaled <- as.matrix(predict(fit$preProcess, X_test))
  train_scaled <- as.matrix(predict(
    fit$preProcess, fit$trainingData[, required_mirnas, drop = FALSE]
  ))
  scores <- as.numeric(kernlab::predict(fit$finalModel, X_scaled, type = "decision"))
  train_scores <- as.numeric(kernlab::predict(
    fit$finalModel, train_scaled, type = "decision"
  ))
  train_labels <- fit$trainingData$.outcome
  if (mean(train_scores[train_labels == "Adverse"]) <
      mean(train_scores[train_labels == "Favorable"])) {
    scores <- -scores
  }
  scores
}

# Score GAML using the final TCGA-trained model.
ext_roc <- function(fit, mirnas, external_data, external_labels) {
  mirnas <- intersect(mirnas, intersect(colnames(tcga), colnames(external_data)))
  X_test <- scale(external_data[, mirnas, drop = FALSE])
  scores <- adverse_score(fit, X_test)
  roc(external_labels, scores, levels = c("Adverse", "Favorable"), quiet = TRUE)
}

# 06 | TRAIN MODELS AND CALCULATE ROC CURVES ---------------------------------
fit_known <- fit_svm(sig_known)
fit_novel <- fit_svm(sig_novel)
fit_top <- fit_svm(sig_top)

roc_known <- cv_roc(fit_known)
roc_novel <- cv_roc(fit_novel)
roc_top <- cv_roc(fit_top)

roc_known_gaml <- ext_roc(fit_known, sig_known, gaml, y_gaml)
roc_novel_gaml <- ext_roc(fit_novel, sig_novel, gaml, y_gaml)
roc_top_gaml <- ext_roc(fit_top, sig_top, gaml, y_gaml)

auc_known <- as.numeric(auc(roc_known))
auc_novel <- as.numeric(auc(roc_novel))
auc_top <- as.numeric(auc(roc_top))
auc_known_gaml <- as.numeric(auc(roc_known_gaml))
auc_novel_gaml <- as.numeric(auc(roc_novel_gaml))
auc_top_gaml <- as.numeric(auc(roc_top_gaml))

auc_summary <- rbind(
  TCGA_cv = c(Known = auc_known, Novel = auc_novel, `Top miRNAs` = auc_top),
  GAML = c(Known = auc_known_gaml, Novel = auc_novel_gaml,
           `Top miRNAs` = auc_top_gaml)
)
print(auc_summary)

# 07 | PLOT TCGA-LAML TRAINING ROC -------------------------------------------
tiff(
  file.path(plot_dir, "Fig4A. ROC_miRNAs_TCGA_all_methods.tiff"),
  width = 6, height = 6, units = "in", res = 300
)
plot.roc(
  roc_novel, col = "blue", lwd = 2, legacy.axes = TRUE,
  main = "Training on TCGA-LAML", xlab = "False Positive Rate",
  ylab = "True Positive Rate", cex.main = 1.5, cex.lab = 1.8,
  cex.axis = 1.4, text.font = 2
)
plot.roc(roc_known, col = "red", lwd = 2, add = TRUE)
plot.roc(roc_top, col = "orange", lwd = 2, add = TRUE)
legend(
  "bottomright",
  legend = c(
    "AUC:", sprintf("Known = %.3f", auc_known),
    sprintf("Novel = %.3f", auc_novel),
    sprintf("Top miRNAs = %.3f", auc_top)
  ),
  col = c(NA, "red", "blue", "orange"),
  lwd = c(NA, 2, 2, 2), lty = c(NA, 1, 1, 1),
  cex = 1.4, bty = "n", text.font = 2
)
dev.off()

# 08 | PLOT GAML EXTERNAL VALIDATION ROC -------------------------------------
tiff(
  file.path(plot_dir, "Fig4A. ROC_miRNA_GAML_external_from_TCGA.tiff"),
  width = 6, height = 6, units = "in", res = 300
)
plot.roc(
  roc_novel_gaml, col = "blue", lwd = 2, legacy.axes = TRUE,
  main = "Validation on GAML", xlab = "False Positive Rate",
  ylab = "True Positive Rate", cex.main = 1.5, cex.lab = 1.8,
  cex.axis = 1.4, text.font = 2
)
plot.roc(roc_known_gaml, col = "red", lwd = 2, add = TRUE)
plot.roc(roc_top_gaml, col = "orange", lwd = 2, add = TRUE)
legend(
  "bottomright",
  legend = c(
    "AUC:", sprintf("Known = %.3f", auc_known_gaml),
    sprintf("Novel = %.3f", auc_novel_gaml),
    sprintf("Top miRNAs = %.3f", auc_top_gaml)
  ),
  col = c(NA, "red", "blue", "orange"),
  lwd = c(NA, 2, 2, 2), lty = c(NA, 1, 1, 1),
  cex = 1.4, bty = "n", text.font = 2
)
dev.off()
