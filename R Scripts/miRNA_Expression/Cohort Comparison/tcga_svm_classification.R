############################################################
# SVM Classification of miRNAs (TCGA-LAML)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Train SVM (Radial Kernel) classifiers using known, novel,
#     all (known+novel), and top-selected miRNAs
#   - Evaluate classification into Poor vs Good ELN risk
#   - Compute ROC/AUC, precision, recall, F1
#   - Generate comparative ROC plots
#
# Input:
#   - miRNA_cpm(>1)_TCGA.txt
#   - data_clinical_patient_orderd.csv
#   - Common_miRNAs_GAML_TCGA.txt
#   - miRNA_Importance_GAML.csv
#
# Output:
#   - Variable importance tables
#   - ROC plots (TIFF)
#   - Performance metrics (console)
############################################################

# ---- Load packages ----
library(survival)
library(dplyr)
library(ggplot2)
library(caret)
library(e1071)
library(pROC)

# ---- Paths ----
data_dir <- "~/Documents/miRNA/TCGA/Data"
compare_dir <- "~/Documents/miRNA/Compare"
out_dir <- file.path(compare_dir, "Plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load data ----
miRNA <- read.table(file.path(data_dir, "miRNA_cpm(>1)_TCGA.txt"),
                    header = TRUE, row.names = 1)

clinical <- read.csv(file.path(data_dir, "data_clinical_patient_orderd.csv"))

# Map sample IDs
id_mapping <- clinical %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(miRNA))
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(miRNA) <- new_colnames

miRNA_TCGA <- as.data.frame(miRNA)

# ---- Helper function: Run SVM + ROC ----
run_svm <- function(expr_mat, clinical_data, label_levels = c("Poor", "Good")) {
  df <- as.data.frame(t(expr_mat))
  df$SampleID <- rownames(df)
  
  # Match with clinical data
  clin_sub <- clinical_data[clinical_data$PATIENT_ID %in% df$SampleID, ]
  df <- df[df$SampleID %in% clin_sub$PATIENT_ID, ]
  df$Group <- clin_sub$RISK_CYTO_updated
  
  # Remove "Intermediate"
  df <- df[df$Group %in% label_levels, ]
  df$Group <- factor(df$Group, levels = label_levels)
  
  X <- scale(df[, setdiff(names(df), c("SampleID", "Group"))])
  y <- df$Group
  
  set.seed(123)
  ctrl <- trainControl(
    method = "cv", number = 5,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = TRUE
  )
  
  svm_fit <- train(x = X, y = y, method = "svmRadial",
                   metric = "ROC", trControl = ctrl,
                   preProcess = c("center", "scale"), tuneLength = 5)
  
  best <- svm_fit$bestTune
  preds <- svm_fit$pred %>%
    filter(sigma == best$sigma & C == best$C)
  
  roc_obj <- roc(preds$obs, preds$Poor, levels = label_levels)
  cm <- confusionMatrix(preds$pred, preds$obs)
  
  precision <- cm$byClass["Pos Pred Value"]
  recall    <- cm$byClass["Sensitivity"]
  f1_score  <- 2 * (precision * recall) / (precision + recall)
  
  cat("Precision:", round(precision, 3), "\n")
  cat("Recall:", round(recall, 3), "\n")
  cat("F1 Score:", round(f1_score, 3), "\n\n")
  
  return(list(model = svm_fit, roc = roc_obj, cm = cm))
}

# ---- Known vs Novel vs All vs Top ----
# 1. Novel miRNAs
novel_miRNAs <- c("hsa-miR-1260a|hsa-mir-1260a", "hsa-miR-1260b|hsa-mir-1260b",
                  "hsa-miR-2355-3p|hsa-mir-2355", "hsa-miR-3613-5p|hsa-mir-3613",
                  "hsa-miR-651-5p|hsa-mir-651", "hsa-miR-942-5p|hsa-mir-942",
                  "hsa-miR-140-5p|hsa-mir-140", "hsa-miR-32-5p|hsa-mir-32",
                  "hsa-miR-197-3p|hsa-mir-197", "hsa-miR-582-5p|hsa-mir-582",
                  "hsa-miR-548d-5p|hsa-mir-548d-1")

res_novel <- run_svm(miRNA_TCGA[rownames(miRNA_TCGA) %in% novel_miRNAs, ], clinical)
roc_novel <- res_novel$roc

# 2. Known miRNAs
known_miRNAs <- c("hsa-let-7b-3p|hsa-let-7b", "hsa-let-7d-3p|hsa-let-7d",
                  "hsa-miR-101-3p|hsa-mir-101-1", "hsa-miR-106a-5p|hsa-mir-106a",
                  "hsa-miR-142-3p|hsa-mir-142", "hsa-miR-181a-3p|hsa-mir-181a-1",
                  "hsa-miR-186-5p|hsa-mir-186", "hsa-miR-203a-3p|hsa-mir-203a",
                  "hsa-miR-222-3p|hsa-mir-222", "hsa-miR-26a-5p|hsa-mir-26a-1",
                  "hsa-miR-335-5p|hsa-mir-335", "hsa-miR-374a-3p|hsa-mir-374a",
                  "hsa-miR-423-5p|hsa-mir-423", "hsa-miR-424-5p|hsa-mir-424",
                  "hsa-miR-542-3p|hsa-mir-542", "hsa-miR-582-5p|hsa-mir-582",
                  "hsa-miR-7-5p|hsa-mir-7-1")
res_known <- run_svm(miRNA_TCGA[rownames(miRNA_TCGA) %in% known_miRNAs, ], clinical)
roc_known <- res_known$roc

# 3. All (Common)
all_miRNAs <- readLines(file.path(compare_dir, "Summary_tables/Common_miRNAs_GAML_TCGA.txt"))
res_all <- run_svm(miRNA_TCGA[rownames(miRNA_TCGA) %in% all_miRNAs, ], clinical)
roc_all <- res_all$roc

# 4. Top (importance >= 20 in both datasets)
imp_GAML <- read.csv(file.path(compare_dir, "Summary_tables/miRNA_Importance_GAML.csv"))
imp_TCGA <- read.csv(file.path(compare_dir, "Summary_tables/miRNA_Importance_TCGA.csv"))
both_imp <- merge(imp_GAML, imp_TCGA, by = "miRNA")
colnames(both_imp) <- c("miRNA", "GAML", "TCGA")

top_miRNAs <- both_imp %>%
  filter(GAML >= 20 & TCGA >= 20) %>%
  pull(miRNA)
res_top <- run_svm(miRNA_TCGA[rownames(miRNA_TCGA) %in% top_miRNAs, ], clinical)
roc_top <- res_top$roc

# ---- Plot ROC curves ----
tiff(file.path(out_dir, "ROC_sig_miRNA_TCGA.tiff"),
     width = 6, height = 6, units = "in", res = 300)

plot.roc(roc_novel, col = "blue", lwd = 2, legacy.axes = TRUE,
         main = "ROC Curves: miRNAs (TCGA-LAML)",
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
