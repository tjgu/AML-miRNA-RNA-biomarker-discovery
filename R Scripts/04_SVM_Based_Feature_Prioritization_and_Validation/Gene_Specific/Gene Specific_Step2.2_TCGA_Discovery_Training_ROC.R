# =============================================================================
# TCGA-LAML | Gene Expression SVM Classification
# =============================================================================
# Description:
# Evaluate known, novel, and selected top survival-associated genes for
# classifying Favorable versus Adverse ELN-2022 risk using radial SVMs.
# Models use 5-fold cross-validation with preprocessing within resampling.
# Save ROC curves, trained models, cross-validation predictions, and AUCs.
# =============================================================================

# 01 | Load packages and define paths -----------------------------------------
library(dplyr)
library(pROC)
library(caret)
library(kernlab)

base_dir <- "~/ROC"
data_file <- file.path(base_dir, "Data/TCGA_GE_data.txt")
out_file <- file.path(base_dir, "Output/Gene Specific_Step2.2_TCGA_Discovery_Training_ROC/Fig3A. ROC_Genes_TCGA_Training.tiff")
plot_title <- "TCGA-LAML Training: Gene Expression"

# 02 | Load and filter clinical/gene expression data --------------------------
# Patient IDs are row names; clinical variables and expression share one file.
survival_data <- read.delim(
  data_file, header = TRUE, row.names = 1,
  check.names = FALSE, stringsAsFactors = FALSE
)

survival_data_clean <- survival_data %>%
  filter(
    !is.na(OS_MONTHS), OS_MONTHS > 0,
    ELN_2022_risk %in% c("Favorable", "Adverse")
  )

cat("Training patients:", nrow(survival_data_clean), "\n")
print(table(survival_data_clean$ELN_2022_risk))

# 03 | Define candidate gene sets ---------------------------------------------
# Known and novel genes were selected based on consistent HR directions.
genes_known <- c(
  "CALCOCO2", "CTGF", "CXCL3", "ABCC4", "ETFB", "TAL1", "HMGA2", "GATA1",
  "FHL2", "GDF15", "C1QBP", "MDH2", "OTUB1", "RNF182", "NAGLU"
)

genes_novel <- c(
  "CCDC57", "DSN1", "FAM89A", "MRPL16", "FKBP5", "ZNF793", "GNL3", "APOE",
  "NCKAP5L", "DOCK6", "AFAP1L1", "CDC37", "FUT1", "IQCE", "ITGB4", "DEPDC7",
  "IRF8", "IRF7", "MLEC", "GDF11"
)

# Top genes selected from SVM feature-importance analysis (20 listed).
genes_top <- c(
  "HMGA2", "FHL2", "DEPDC7", "MLEC", "ZNF793", "CTGF", "NAGLU", "TAL1",
  "CCDC57", "MDH2", "MRPL16", "C1QBP", "IRF8", "GNL3", "APOE", "GATA1",
  "RNF182", "CXCL3", "NCKAP5L", "OTUB1"
)

# 04 | Define radial SVM training and ROC evaluation --------------------------
run_svm_roc <- function(genes) {
  missing_genes <- setdiff(genes, names(survival_data_clean))
  if (length(missing_genes) > 0) {
    stop("Missing genes: ", paste(missing_genes, collapse = ", "))
  }
  
  df <- survival_data_clean[, c("ELN_2022_risk", genes), drop = FALSE]
  df[, genes] <- lapply(df[, genes, drop = FALSE], function(x) {
    as.numeric(as.character(x))
  })
  df <- df[complete.cases(df), , drop = FALSE]
  
  y <- factor(df$ELN_2022_risk, levels = c("Adverse", "Favorable"))
  X <- df[, genes, drop = FALSE]
  if (any(table(y) < 5)) {
    stop("Too few patients per risk group for 5-fold CV")
  }
  
  set.seed(1)
  ctrl <- trainControl(
    method = "cv", number = 5,
    classProbs = TRUE, summaryFunction = twoClassSummary,
    savePredictions = "final"
  )
  
  fit <- train(
    x = X, y = y, method = "svmRadial", metric = "ROC",
    trControl = ctrl, preProcess = c("center", "scale"), tuneLength = 5
  )
  
  preds <- fit$pred
  roc_obj <- roc(
    preds$obs, preds$Adverse,
    levels = c("Favorable", "Adverse"), direction = "<", quiet = TRUE
  )
  
  list(
    model = fit, predictions = preds, roc = roc_obj,
    auc = as.numeric(auc(roc_obj)), n = nrow(df)
  )
}

# 05 | Train models and summarize AUCs ----------------------------------------
known_result <- run_svm_roc(genes_known)
novel_result <- run_svm_roc(genes_novel)
top_result <- run_svm_roc(genes_top)

roc_known <- known_result$roc
roc_unknown <- novel_result$roc
roc_used <- top_result$roc

auc_known <- known_result$auc
auc_unknown <- novel_result$auc
auc_used <- top_result$auc

print(c(Known = auc_known, Novel = auc_unknown, Top_Genes = auc_used))

# 06 | Plot and save ROC curves ------------------------------------------------
# Higher Adverse-class probability is treated as evidence for Adverse risk.
tiff(out_file, width = 6, height = 6, units = "in", res = 300)
plot.roc(
  roc_known, col = "red", lwd = 2, legacy.axes = TRUE,
  main = plot_title, xlab = "False Positive Rate", ylab = "True Positive Rate",
  cex.main = 1.4, cex.lab = 1.8, cex.axis = 1.4, text.font = 2
)
plot.roc(roc_unknown, col = "blue", lwd = 2, add = TRUE)
plot.roc(roc_used, col = "orange", lwd = 2, add = TRUE)
legend(
  "bottomright",
  legend = c(
    "AUC:", sprintf("Known = %.3f", auc_known),
    sprintf("Novel = %.3f", auc_unknown),
    sprintf("Top Genes = %.3f", auc_used)
  ),
  col = c(NA, "red", "blue", "orange"),
  lwd = c(NA, 2, 2, 2), lty = c(NA, 1, 1, 1),
  cex = 1.4, bty = "n", text.font = 2
)
dev.off()

# 07 | Save models, predictions, and AUC summary ------------------------------
saveRDS(
  list(known = known_result, novel = novel_result, top = top_result),
  file.path(base_dir, "Data/TCGA_Genes_SVM_Training_Results.rds")
)

write.csv(
  data.frame(
    Gene_Set = c("Known", "Novel", "Top Genes"),
    AUC = c(auc_known, auc_unknown, auc_used),
    N = c(known_result$n, novel_result$n, top_result$n)
  ),
  file.path(base_dir, "Data/TCGA_Genes_CV_AUC.csv"),
  row.names = FALSE
)
