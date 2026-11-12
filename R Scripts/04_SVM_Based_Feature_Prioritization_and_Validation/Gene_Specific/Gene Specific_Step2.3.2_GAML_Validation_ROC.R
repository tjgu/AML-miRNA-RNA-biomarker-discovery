# =============================================================================
# GAML EXTERNAL VALIDATION | GENE-BASED SVM CLASSIFIERS
# =============================================================================
# Description:
# Train radial SVM classifiers on TCGA-LAML using known, novel, and selected
# gene sets with 5-fold cross-validation. Evaluate performance on GAML using
# ROC curves and AUC values. GAML histology is mapped as Normal = Favorable
# and non-Normal = Adverse; these are not ELN-2022 risk labels.
#
# Note: Cohorts are scaled independently, as in the original script.
# =============================================================================

# 01 | LOAD PACKAGES AND SET PATHS --------------------------------------------
suppressPackageStartupMessages({
  library(pROC)
  library(caret)
  library(kernlab)
})

data_dir <- "/Data"
plot_title <- "Validation on GAML cohort"
out_file <- "/Output/Gene Specific_Step2.3.2_GAML_Validation_ROC/Fig3A. ROC_GAML.tiff"

# 02 | LOAD TRAINING AND VALIDATION DATA --------------------------------------
tcga <- read.table(file.path(data_dir, "TCGA_GE_data.txt"))
tcga <- tcga[tcga$OS_MONTHS > 0 & tcga$ELN_2022_risk != "Intermediate", ]

gaml <- read.table(file.path(data_dir, "GAML_GE_data.txt"))
gaml$BinaryRisk <- factor(
  ifelse(gaml$histological_type == "Normal", "Favorable", "Adverse"),
  levels = c("Adverse", "Favorable")
)

# 03 | DEFINE GENE SETS -------------------------------------------------------
genes_known <- c(
  "CALCOCO2", "CTGF", "CXCL3", "ABCC4", "ETFB", "TAL1", "HMGA2", "GATA1",
  "FHL2", "GDF15", "C1QBP", "MDH2", "OTUB1", "RNF182", "NAGLU"
)

genes_novel <- c(
  "CCDC57", "DSN1", "FAM89A", "MRPL16", "FKBP5", "ZNF793", "GNL3", "APOE",
  "NCKAP5L", "DOCK6", "AFAP1L1", "CDC37", "FUT1", "IQCE", "ITGB4", "DEPDC7",
  "IRF8", "IRF7", "MLEC", "GDF11"
)

genes_top <- c(
  "HMGA2", "FHL2", "DEPDC7", "MLEC", "ZNF793", "CTGF", "NAGLU", "TAL1",
  "CCDC57", "MDH2", "MRPL16", "C1QBP", "IRF8", "GNL3", "APOE", "GATA1",
  "RNF182", "CXCL3", "NCKAP5L", "OTUB1"
)

# 04 | PREPARE CLASS LABELS ---------------------------------------------------
y_train <- factor(
  ifelse(tcga$ELN_2022_risk == "Adverse", "Adverse", "Favorable"),
  levels = c("Adverse", "Favorable")
)
y_test <- gaml$BinaryRisk

# 05 | DEFINE PREDICTION AND VALIDATION FUNCTIONS -----------------------------
# Return Adverse probabilities, or oriented SVM decision values if unavailable.
adverse_score <- function(fit, X_test) {
  required_genes <- setdiff(colnames(fit$trainingData), ".outcome")
  X_test <- as.data.frame(matrix(
    as.numeric(X_test), nrow = nrow(X_test),
    dimnames = list(NULL, colnames(X_test))
  ))
  
  missing_genes <- setdiff(required_genes, colnames(X_test))
  if (length(missing_genes)) {
    stop("External cohort is missing model genes: ", paste(missing_genes, collapse = ", "))
  }
  
  X_test <- X_test[, required_genes, drop = FALSE]
  invalid_genes <- colnames(X_test)[colSums(!is.finite(as.matrix(X_test))) > 0]
  if (length(invalid_genes)) {
    stop("NA/NaN/Inf after scaling (zero-variance gene?) in: ",
         paste(invalid_genes, collapse = ", "))
  }
  
  probabilities <- tryCatch(
    suppressWarnings(predict(fit, newdata = X_test, type = "prob")$Adverse),
    error = function(e) NULL
  )
  if (!is.null(probabilities) && !anyNA(probabilities)) return(probabilities)
  
  warning("caret/kernlab class probabilities failed; using SVM decision values instead")
  X_scaled <- as.matrix(predict(fit$preProcess, X_test))
  train_scaled <- as.matrix(predict(
    fit$preProcess, fit$trainingData[, required_genes, drop = FALSE]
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

validate_roc <- function(genes) {
  genes <- intersect(genes, intersect(colnames(tcga), colnames(gaml)))
  X_train <- scale(tcga[, genes])
  X_test <- scale(gaml[, genes])  # Preserve original independent cohort scaling.
  
  set.seed(1)
  control <- trainControl(
    method = "cv", number = 5, classProbs = TRUE,
    summaryFunction = twoClassSummary
  )
  fit <- train(
    x = X_train, y = y_train, method = "svmRadial", metric = "ROC",
    trControl = control, preProcess = c("center", "scale"), tuneLength = 5
  )
  
  scores <- adverse_score(fit, X_test)
  roc(y_test, scores, levels = c("Adverse", "Favorable"), quiet = TRUE)
}

# 06 | VALIDATE GENE SETS AND REPORT AUC --------------------------------------
roc_known <- validate_roc(genes_known)
roc_novel <- validate_roc(genes_novel)
roc_top <- validate_roc(genes_top)

auc_known <- as.numeric(auc(roc_known))
auc_novel <- as.numeric(auc(roc_novel))
auc_top <- as.numeric(auc(roc_top))
print(c(Known = auc_known, Novel = auc_novel, Top = auc_top))

# 07 | PLOT AND SAVE ROC CURVES -----------------------------------------------
tiff(out_file, width = 6, height = 6, units = "in", res = 300)

plot.roc(
  roc_known, col = "red", lwd = 2, legacy.axes = TRUE,
  main = plot_title, xlab = "False Positive Rate", ylab = "True Positive Rate",
  cex.main = 1.5, cex.lab = 1.8, cex.axis = 1.4, text.font = 2
)
plot.roc(roc_novel, col = "blue", lwd = 2, add = TRUE)
plot.roc(roc_top, col = "orange", lwd = 2, add = TRUE)

legend(
  "bottomright",
  legend = c(
    "AUC:",
    sprintf("Known = %.3f", auc_known),
    sprintf("Novel = %.3f", auc_novel),
    sprintf("Top Genes = %.3f", auc_top)
  ),
  col = c(NA, "red", "blue", "orange"),
  lwd = c(NA, 2, 2, 2), lty = c(NA, 1, 1, 1),
  cex = 1.4, bty = "n", text.font = 2
)

dev.off()
