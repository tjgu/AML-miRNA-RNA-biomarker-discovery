############################################################
# Gene Expression SVM Classification (TCGA-LAML)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Preprocess TCGA gene expression & clinical data
#   - Train SVM classifiers for:
#       Known, Novel, Combined, Top (used), Mixed, Random gene sets
#   - Compute ROC, AUC, confusion matrices, metrics
#   - Save predictions, importance, and plots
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
library(e1071)
library(pROC)
library(caret)
library(reshape2)
library(purrr)
library(tibble)
library(readr)

# ---- Paths ----
setwd("~/Documents/AML_Analysis/TCGA/Data")

out_tables <- "~/Documents/AML_Analysis/Validation/Results/SVM_tables/"
out_plots  <- "~/Documents/AML_Analysis/Validation/Results/Plots/"
out_random <- "~/Documents/AML_Analysis/Validation/Results/RandomGenes_ROC_Out/"
dir.create(out_tables, showWarnings = FALSE, recursive = TRUE)
dir.create(out_plots,  showWarnings = FALSE, recursive = TRUE)
dir.create(out_random, showWarnings = FALSE, recursive = TRUE)

# ---- Load data ----
gene_expression <- read.table("renormalized_separate_cpm(>1)_TCGA_UQ.txt")
patient_orderd  <- read.csv("data_clinical_patient_orderd.csv")

# ---- Preprocessing ----
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- gsub("TCGA\\.", "", colnames(gene_expression))
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_colnames

expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- row.names(expression)

filtered_data <- patient_orderd %>% filter(RISK_CYTO_updated != "N.D.")
patient_orderd_sub <- filtered_data[, c("PATIENT_ID", "OS_MONTHS", "OS_STATUS",
                                        "AGE_CATEGORY", "RISK_CYTO_updated", "FAB")]
patient_orderd_sub$OS_Status <- as.numeric(sub(":.*", "", patient_orderd_sub$OS_STATUS))

survival_data <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
row.names(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[ , -1]

survival_data_clean <- survival_data %>%
  filter(OS_MONTHS > 0, RISK_CYTO_updated != "Intermediate")

# ---- Helper: Train SVM + compute metrics ----
run_svm <- function(data, genes, label, outfile_prefix) {
  df <- data[, c("RISK_CYTO_updated", genes)]
  df$BinaryRisk <- factor(ifelse(df$RISK_CYTO_updated == "Poor", "Adverse", "Favorable"),
                          levels = c("Adverse", "Favorable"))
  
  X <- scale(df[, genes])
  y <- df$BinaryRisk
  
  set.seed(1)
  ctrl <- trainControl(method = "cv", number = 5,
                       classProbs = TRUE, summaryFunction = twoClassSummary,
                       savePredictions = TRUE)
  
  svm_fit <- train(x = X, y = y, method = "svmRadial",
                   metric = "ROC", trControl = ctrl,
                   preProcess = c("center", "scale"), tuneLength = 5)
  
  best <- svm_fit$bestTune
  preds <- svm_fit$pred %>% filter(sigma == best$sigma & C == best$C)
  preds$pred <- factor(ifelse(preds$Adverse > 0.5, "Adverse", "Favorable"),
                       levels = c("Adverse", "Favorable"))
  
  # Save predictions
  write.csv(preds, file = file.path(out_tables, paste0("SVM_", outfile_prefix, ".csv")),
            row.names = FALSE)
  
  # ROC / AUC
  roc_obj <- roc(preds$obs, preds$Adverse, levels = c("Adverse", "Favorable"))
  auc_val <- auc(roc_obj)
  
  # Confusion matrix & metrics
  cm <- confusionMatrix(preds$pred, preds$obs)
  precision <- cm$byClass["Pos Pred Value"]
  recall    <- cm$byClass["Sensitivity"]
  f1_score  <- 2 * (precision * recall) / (precision + recall)
  
  cat("\n---", label, "---\n")
  cat("AUC:", round(auc_val, 3), 
      "Precision:", round(precision, 3), 
      "Recall:", round(recall, 3), 
      "F1:", round(f1_score, 3), "\n")
  
  return(list(model = svm_fit, preds = preds, roc = roc_obj, auc = auc_val,
              precision = precision, recall = recall, f1 = f1_score))
}

# ---- Define gene sets ----
genes_poor_k <- c("CALCOCO2","CTGF","CXCL3","ABCC4","ETFB","TAL1","HMGA2","GATA1")
genes_good_k <- c("FHL2","GDF15","C1QBP","MDH2","OTUB1","RNF182","NAGLU")
genes_poor_u <- c("CCDC57","DSN1","FAM89A","MRPL16","FKBP5","ZNF793","GNL3","APOE","NCKAP5L","DOCK6")
genes_good_u <- c("AFAP1L1","CDC37","FUT1","IQCE","ITGB4","DEPDC7","IRF8","IRF7","MLEC","GDF11")

genes_known  <- c(genes_poor_k, genes_good_k)
genes_novel  <- c(genes_poor_u, genes_good_u)
genes_all    <- c(genes_known, genes_novel)
genes_used   <- c("HMGA2","FHL2","DEPDC7","MLEC","ZNF793","CTGF","NAGLU","TAL1",
                  "CCDC57","MDH2","MRPL16","C1QBP","IRF8","GNL3","APOE","GATA1",
                  "RNF182","CXCL3","NCKAP5L","OTUB1")
genes_mixed  <- c("CDC42BPA","CTSE","IDH2","IFRD1","ITGA2B","PPP1R14A","PROS1")

# ---- Run analyses for main sets ----
res_known <- run_svm(survival_data_clean, genes_known, "Known Genes", "known_genes")
res_novel <- run_svm(survival_data_clean, genes_novel, "Novel Genes", "novel_genes")
res_all   <- run_svm(survival_data_clean, genes_all,   "Known+Novel", "all_genes")
res_used  <- run_svm(survival_data_clean, genes_used,  "Top Genes",   "used_genes")
res_mixed <- run_svm(survival_data_clean, genes_mixed, "Mixed Genes", "mixed_genes")

# ---- Save variable importance ----
write.csv(varImp(res_all$model, scale = TRUE)$importance,
          file = file.path(out_tables, "gene_importance_all.csv"))
write.csv(round(varImp(res_used$model, scale = TRUE)$importance[order(-res_used$model$finalModel@xmatrix[[1]]), ], 3),
          file = file.path(out_tables, "gene_importance_used.csv"))

# ---- ROC Plot: All methods ----
tiff(file.path(out_plots, "ROC_Genes_TCGA_all_methods.tiff"),
     width = 6, height = 6, units = "in", res = 300)

plot.roc(res_known$roc, col = "red",   lwd = 2, legacy.axes = TRUE,
         main = "ROC Curves: Genes (TCGA-LAML)",
         xlab = "False Positive Rate", ylab = "True Positive Rate")
plot.roc(res_novel$roc, col = "blue",  lwd = 2, add = TRUE)
plot.roc(res_all$roc,   col = "green", lwd = 2, add = TRUE)
plot.roc(res_used$roc,  col = "orange",lwd = 2, add = TRUE)

legend("bottomright",
       legend = c(
         paste0("Known (AUC = ", round(res_known$auc, 3), ")"),
         paste0("Novel (AUC = ", round(res_novel$auc, 3), ")"),
         paste0("Known+Novel (AUC = ", round(res_all$auc, 3), ")"),
         paste0("Top Genes (AUC = ", round(res_used$auc, 3), ")")
       ),
       col = c("red","blue","green","orange"), lwd = 2, lty = 1)

dev.off()

# ---- ROC Plot: Mixed ----
tiff(file.path(out_plots, "ROC_Genes_TCGA_mixed.tiff"),
     width = 6, height = 6, units = "in", res = 300)

plot.roc(res_mixed$roc, col = "darkgrey", lwd = 2, legacy.axes = TRUE,
         main = "ROC Curve: Mixed Genes (TCGA-LAML)",
         xlab = "False Positive Rate", ylab = "True Positive Rate")
legend("bottomright", legend = paste0("Mixed (AUC = ", round(res_mixed$auc, 3), ")"),
       col = "darkgrey", lwd = 2, lty = 1)
dev.off()

############################################################
# Random Genes: 100 sets, Average ROC + CI band
############################################################

set.seed(100)
target_n <- 100
max_runs <- 5000

results_list <- list()
roc_curves   <- list()

all_genes   <- setdiff(colnames(survival_data_clean), "RISK_CYTO_updated")
unused_genes <- setdiff(all_genes, c(genes_known, genes_novel))

for (i in seq_len(max_runs)) {
  res <- try({
    genes_random <- sample(unused_genes, length(genes_used), replace = TRUE)
    df <- survival_data_clean[, c("RISK_CYTO_updated", genes_random)]
    df$BinaryRisk <- factor(ifelse(df$RISK_CYTO_updated == "Poor", "Adverse", "Favorable"),
                            levels = c("Adverse", "Favorable"))
    if (length(unique(df$BinaryRisk)) < 2) stop("Only one class present.")
    
    X <- scale(df[, genes_random])
    y <- df$BinaryRisk
    
    ctrl <- trainControl(method = "cv", number = 5,
                         classProbs = TRUE, summaryFunction = twoClassSummary,
                         savePredictions = TRUE)
    svm_fit <- train(x = X, y = y, method = "svmRadial",
                     metric = "ROC", trControl = ctrl,
                     preProcess = c("center", "scale"), tuneLength = 5)
    
    best <- svm_fit$bestTune
    preds <- svm_fit$pred %>% filter(sigma == best$sigma & C == best$C)
    roc_obj <- roc(preds$obs, preds$Adverse, levels = c("Adverse", "Favorable"))
    auc_val <- as.numeric(auc(roc_obj))
    
    preds$pred <- factor(ifelse(preds$Adverse > 0.5, "Adverse", "Favorable"),
                         levels = c("Adverse", "Favorable"))
    cm <- confusionMatrix(preds$pred, preds$obs)
    
    results_list[[length(results_list) + 1]] <- data.frame(
      Run = i,
      AUC = auc_val,
      Accuracy  = cm$overall["Accuracy"],
      Precision = cm$byClass["Pos Pred Value"],
      Recall    = cm$byClass["Sensitivity"],
      F1        = 2 * (cm$byClass["Pos Pred Value"] * cm$byClass["Sensitivity"]) /
        (cm$byClass["Pos Pred Value"] + cm$byClass["Sensitivity"])
    )
    roc_curves[[length(roc_curves) + 1]] <- roc_obj
    
    if (length(results_list) >= target_n) break
  }, silent = TRUE)
}

# Save results
saveRDS(roc_curves, file = file.path(out_random, "ROC_100_randomGenes.rds"))
write_csv(bind_rows(results_list), file.path(out_random, "metrics_100_randomGenes.csv"))

# Build average ROC
roc_curves <- readRDS(file.path(out_random, "ROC_100_randomGenes.rds"))
fpr_grid  <- seq(0, 1, by = 0.001)
spec_grid <- 1 - fpr_grid

get_tpr <- function(rc, spec_grid) {
  approx(x = rc$specificities, y = rc$sensitivities,
         xout = spec_grid, rule = 2, ties = "ordered")$y
}

tpr_mat <- sapply(roc_curves, function(rc) get_tpr(rc, spec_grid))
tpr_lower <- apply(tpr_mat, 1, quantile, probs = 0.025, na.rm = TRUE)
tpr_upper <- apply(tpr_mat, 1, quantile, probs = 0.975, na.rm = TRUE)
tpr_mean  <- rowMeans(tpr_mat, na.rm = TRUE)

auc_vals <- as.numeric(sapply(roc_curves, auc))
auc_mean <- mean(auc_vals)
auc_ci   <- 1.96 * sd(auc_vals) / sqrt(length(auc_vals))

# Plot average ROC
tiff(file.path(out_plots, "ROC_Non_sig_GE_TCGA_genes.tiff"),
     width = 6, height = 6, units = "in", res = 300)

plot(NA, NA, xlim = c(0, 1), ylim = c(0, 1),
     xlab = "False Positive Rate", ylab = "True Positive Rate",
     main = "Average ROC Curve for Random Non-Significant Genes\n(TCGA-LAML)")

polygon(c(fpr_grid, rev(fpr_grid)),
        c(tpr_lower, rev(tpr_upper)),
        col = adjustcolor("#1f7a1f", alpha.f = 0.18), border = NA)
lines(fpr_grid, tpr_mean, col = "#1f7a1f", lwd = 2.5)
abline(a = 0, b = 1, lty = 2, col = "grey60")

legend("bottomright",
       legend = sprintf("Mean AUC = %.3f (95%% CI: %.3f - %.3f, n=%d)",
                        auc_mean, auc_mean - auc_ci, auc_mean + auc_ci, length(auc_vals)),
       col = "#1f7a1f", lwd = 2, bty = "n")
dev.off()
