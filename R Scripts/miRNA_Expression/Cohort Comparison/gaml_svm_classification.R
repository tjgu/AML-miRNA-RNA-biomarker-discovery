############################################################
# SVM Classification of miRNAs (GAML cohort)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Train SVM (Radial Kernel) classifiers using novel,
#     reported (known), all (common), and top-selected miRNAs
#   - Evaluate classification into Tumor vs Normal
#   - Compute ROC/AUC, precision, recall, F1
#   - Generate comparative ROC plots
#
# Input:
#   - miRNA_cleaned.txt
#   - clinical_GAML.txt
#   - Common_miRNAs_GAML_TCGA.txt
#   - miRNA_Importance_TCGA.csv
#
# Output:
#   - Variable importance tables (CSV)
#   - ROC plots (TIFF)
#   - Performance metrics (console)
############################################################

# ---- Load packages ----
library(dplyr)
library(caret)
library(pROC)

# ---- Paths ----
summ_dir <- "~/Documents/miRNA/GAML/Results/Summary_tables"
compare_dir <- "~/Documents/miRNA/Compare"
out_dir <- file.path(compare_dir, "Plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load data ----
miRNA_GAML <- read.table(file.path(summ_dir, "miRNA_cleaned.txt"),
                         header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

clinical_GAML <- read.table(file.path(summ_dir, "clinical_GAML.txt"))
group_labels <- clinical_GAML$HISTOLOGICAL_GROUP

# ---- Helper function: Run SVM + ROC ----
run_svm <- function(expr_mat, group_labels, label_levels = c("Tumor", "Normal")) {
  df <- as.data.frame(t(expr_mat))
  df$SampleID <- rownames(df)
  df$Group <- group_labels
  
  df$Group <- factor(df$Group, levels = label_levels)
  
  X <- scale(df[, setdiff(names(df), c("SampleID", "Group"))])
  y <- df$Group
  
  set.seed(123)
  ctrl <- trainControl(method = "cv", number = 5,
                       classProbs = TRUE,
                       summaryFunction = twoClassSummary,
                       savePredictions = TRUE)
  
  svm_fit <- train(x = X, y = y, method = "svmRadial",
                   metric = "ROC", trControl = ctrl,
                   preProcess = c("center", "scale"), tuneLength = 5)
  
  best <- svm_fit$bestTune
  preds <- svm_fit$pred %>%
    filter(sigma == best$sigma & C == best$C)
  
  roc_obj <- roc(preds$obs, preds$Tumor, levels = label_levels)
  cm <- confusionMatrix(preds$pred, preds$obs)
  
  precision <- cm$byClass["Pos Pred Value"]
  recall    <- cm$byClass["Sensitivity"]
  f1_score  <- 2 * (precision * recall) / (precision + recall)
  
  cat("Precision:", round(precision, 3), "\n")
  cat("Recall:", round(recall, 3), "\n")
  cat("F1 Score:", round(f1_score, 3), "\n\n")
  
  return(list(model = svm_fit, roc = roc_obj, cm = cm))
}

# ---- 1. Novel miRNAs ----
novel_miRNAs <- c("hsa-miR-1260a|hsa-mir-1260a", "hsa-miR-1260b|hsa-mir-1260b",
                  "hsa-miR-2355-3p|hsa-mir-2355", "hsa-miR-3613-5p|hsa-mir-3613",
                  "hsa-miR-651-5p|hsa-mir-651", "hsa-miR-942-5p|hsa-mir-942",
                  "hsa-miR-140-5p|hsa-mir-140", "hsa-miR-32-5p|hsa-mir-32",
                  "hsa-miR-197-3p|hsa-mir-197", "hsa-miR-582-5p|hsa-mir-582",
                  "hsa-miR-548d-5p|hsa-mir-548d-1")

res_novel <- run_svm(miRNA_GAML[rownames(miRNA_GAML) %in% novel_miRNAs, ], group_labels)
roc_novel <- res_novel$roc

# ---- 2. Reported (Known) miRNAs ----
reported_miRNAs <- c("hsa-let-7b-3p|hsa-let-7b", "hsa-let-7d-3p|hsa-let-7d",
                     "hsa-miR-106a-5p|hsa-mir-106a", "hsa-miR-450a-5p|hsa-mir-450a-1",
                     "hsa-miR-107|hsa-mir-107", "hsa-miR-10a-5p|hsa-mir-10a",
                     "hsa-miR-142-3p|hsa-mir-142", "hsa-miR-181a-3p|hsa-mir-181a-1",
                     "hsa-miR-186-5p|hsa-mir-186", "hsa-miR-197-3p|hsa-mir-197",
                     "hsa-miR-203a-3p|hsa-mir-203a", "hsa-miR-222-3p|hsa-mir-222",
                     "hsa-miR-26a-5p|hsa-mir-26a-1", "hsa-miR-335-5p|hsa-mir-335",
                     "hsa-miR-374a-3p|hsa-mir-374a", "hsa-miR-423-5p|hsa-mir-423",
                     "hsa-miR-424-5p|hsa-mir-424", "hsa-miR-542-3p|hsa-mir-542",
                     "hsa-miR-7-5p|hsa-mir-7-1")

res_known <- run_svm(miRNA_GAML[rownames(miRNA_GAML) %in% reported_miRNAs, ], group_labels)
roc_known <- res_known$roc

# ---- 3. All Common Significant miRNAs ----
all_miRNAs <- readLines(file.path(compare_dir, "Summary_tables/Common_miRNAs_GAML_TCGA.txt"))
res_all <- run_svm(miRNA_GAML[rownames(miRNA_GAML) %in% all_miRNAs, ], group_labels)
roc_all <- res_all$roc

# Save importance
importance <- varImp(res_all$model, scale = TRUE)
all_imp <- importance$importance
all_imp_sorted <- all_imp[order(-all_imp$Tumor), ]
all_imp_df <- data.frame(miRNA = rownames(all_imp_sorted), GAML = all_imp_sorted[, "Tumor"])
write.csv(all_imp_df, file.path(compare_dir, "Summary_tables/miRNA_Importance_GAML.csv"),
          row.names = FALSE)

# ---- 4. Top miRNAs (high importance in both datasets) ----
imp_GAML <- read.csv(file.path(compare_dir, "Summary_tables/miRNA_Importance_GAML.csv"))
imp_TCGA <- read.csv(file.path(compare_dir, "Summary_tables/miRNA_Importance_TCGA.csv"))
both_imp <- merge(imp_GAML, imp_TCGA, by = "miRNA")
colnames(both_imp) <- c("miRNA", "GAML", "TCGA")

top_miRNAs <- both_imp %>%
  filter(GAML >= 20 & TCGA >= 20) %>%
  pull(miRNA)

res_top <- run_svm(miRNA_GAML[rownames(miRNA_GAML) %in% top_miRNAs, ], group_labels)
roc_top <- res_top$roc

# ---- Plot ROC curves ----
tiff(file.path(out_dir, "ROC_sig_miRNA_GAML.tiff"),
     width = 6, height = 6, units = "in", res = 300)

plot.roc(roc_novel, col = "blue", lwd = 2, legacy.axes = TRUE,
         main = "ROC Curves: miRNAs (GAML)",
         xlab = "False Positive Rate", ylab = "True Positive Rate")

plot.roc(roc_known, col = "red", lwd = 2, add = TRUE)
plot.roc(roc_all,   col = "green", lwd = 2, add = TRUE)
plot.roc(roc_top,   col = "orange", lwd = 2, add = TRUE)

legend("bottomright",
       legend = c(
         paste0("Known miRNAs (AUC = ", round(auc(roc_known), 3), ")"),
         paste0("Novel miRNAs (AUC = ", round(auc(roc_novel), 3), ")"),
         paste0("All Known+Novel miRNAs (AUC = ", round(auc(roc_all), 3), ")"),
         paste0("Top miRNAs (AUC = ", round(auc(roc_top), 3), ")")
       ),
       col = c("red", "blue", "green", "orange"),
       lwd = 2, lty = 1)

dev.off()
