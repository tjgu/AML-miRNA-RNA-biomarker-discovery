############################################################
# SVM Classification with miRNA–Gene Pairs (TCGA-LAML)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Preprocess TCGA miRNA and gene expression data
#   - Train SVM classifiers on:
#       (a) Paired miRNAs only
#       (b) Paired genes only
#       (c) Combined miRNAs + target genes
#   - Compute ROC, AUC, confusion matrices, metrics
#   - Save variable importance tables and ROC plots
#
# Output:
#   - ROC plots in ~/Documents/Integration/Results/ROC/
#   - Variable importance CSVs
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

# ---- Paths ----
outdir <- "~/Documents/Integration/Results/ROC"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- Load miRNA data ----
microRNA <- read.table(
  "~/Documents/miRNA/TCGA/Data/miRNA_cpm(>1)_TCGA.txt",
  header = TRUE, row.names = 1
)

patient_orderd <- read.csv("~/Documents/miRNA/TCGA/Data/data_clinical_patient_orderd.csv")

# Map sample IDs
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

short_ids <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(microRNA))
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(microRNA) <- new_colnames

miRNA_TCGA <- as.data.frame(microRNA)

# ---- Select paired miRNAs ----
paired_miRNAs <- c(
  "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-942-5p|hsa-mir-942",
  "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-26a-5p|hsa-mir-26a-2",
  "hsa-miR-181a-3p|hsa-mir-181a-1",
  "hsa-miR-1260a|hsa-mir-1260a"
)

sig_TCGA <- miRNA_TCGA[row.names(miRNA_TCGA) %in% paired_miRNAs, ]
sig_TCGA_t_df <- as.data.frame(t(sig_TCGA))
sig_TCGA_t_df$SampleID <- rownames(sig_TCGA_t_df)

clinical_data <- patient_orderd %>%
  filter(PATIENT_ID %in% sig_TCGA_t_df$SampleID, RISK_CYTO_updated != "N.D.")

sig_TCGA_t_df <- sig_TCGA_t_df[sig_TCGA_t_df$SampleID %in% clinical_data$PATIENT_ID, ]
sig_TCGA_t_df$Group <- clinical_data$RISK_CYTO_updated
sig_TCGA_sub <- sig_TCGA_t_df[!(sig_TCGA_t_df$Group == "Intermediate"), ]
sig_TCGA_sub$Group <- factor(sig_TCGA_sub$Group, levels = c("Poor", "Good"))

# ---- Helper function: Run SVM ----
run_svm <- function(X, y, pos_label, label, color, outfile) {
  set.seed(100)
  ctrl <- trainControl(method = "cv", number = 5,
                       classProbs = TRUE, summaryFunction = twoClassSummary,
                       savePredictions = TRUE)
  
  svm_fit <- train(
    x = scale(X), y = y,
    method = "svmRadial", metric = "ROC",
    trControl = ctrl, preProcess = c("center", "scale"),
    tuneLength = 5
  )
  
  best <- svm_fit$bestTune
  preds <- svm_fit$pred %>% filter(sigma == best$sigma & C == best$C)
  
  # Adjust threshold prediction
  preds$pred <- factor(ifelse(preds[, pos_label] > 0.5, pos_label, setdiff(levels(y), pos_label)[1]),
                       levels = levels(y))
  
  # ROC and metrics
  roc_obj <- roc(preds$obs, preds[, pos_label], levels = levels(y))
  cm <- confusionMatrix(preds$pred, preds$obs)
  precision <- cm$byClass["Pos Pred Value"]
  recall <- cm$byClass["Sensitivity"]
  f1 <- 2 * (precision * recall) / (precision + recall)
  
  cat("\n---", label, "---\n")
  cat("AUC:", round(auc(roc_obj), 3),
      "Precision:", round(precision, 3),
      "Recall:", round(recall, 3),
      "F1:", round(f1, 3), "\n")
  
  # Save ROC plot
  tiff(file.path(outdir, outfile), width = 6, height = 6, units = "in", res = 300)
  plot.roc(roc_obj, col = color, lwd = 2, legacy.axes = TRUE,
           main = paste("ROC Curve:", label),
           xlab = "False Positive Rate", ylab = "True Positive Rate")
  legend("bottomright", legend = paste0(label, " (AUC = ", round(auc(roc_obj), 3), ")"),
         col = color, lwd = 2, lty = 1)
  dev.off()
  
  return(list(model = svm_fit, roc = roc_obj))
}

# ---- (a) Paired miRNAs only ----
X_miRNA <- sig_TCGA_sub[, setdiff(names(sig_TCGA_sub), c("SampleID", "Group"))]
y_miRNA <- sig_TCGA_sub$Group
res_miRNA <- run_svm(X_miRNA, y_miRNA, "Poor", "Paired miRNAs", "purple", "ROC_sig_miRNAonly.tiff")

# ---- (b) Paired genes only ----
gene_expression <- read.table("~/Documents/AML_Analysis/TCGA/Data/renormalized_separate_cpm(>1)_TCGA_UQ.txt")
old_colnames <- colnames(gene_expression)
short_ids <- gsub("TCGA\\.", "", old_colnames)
colnames(gene_expression) <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- rownames(expression)

survival_data <- merge(patient_orderd, expression, by = "PATIENT_ID")
survival_data <- survival_data[survival_data$OS_MONTHS > 0 & survival_data$RISK_CYTO_updated != "Intermediate", ]
rownames(survival_data) <- survival_data$PATIENT_ID

genes_pairs <- c("FHL2", "HMGA2", "APOE", "MDH2", "MLEC", "CCDC57", "DEPDC7", "IRF8")
df_pairs <- survival_data[, c("RISK_CYTO_updated", genes_pairs)]
df_pairs$SampleID <- rownames(df_pairs)

X_genes <- df_pairs[, genes_pairs]
y_genes <- factor(df_pairs$RISK_CYTO_updated, levels = c("Poor", "Good"))
res_genes <- run_svm(X_genes, y_genes, "Poor", "Paired genes", "purple", "ROC_sig_GE_TCGA_Pairs.tiff")

# ---- (c) Combined miRNAs + target genes ----
sig_TCGA_sub2 <- sig_TCGA_sub %>% select(-Group)
miRNA_target <- merge(sig_TCGA_sub2, df_pairs, by = "SampleID")

X_both <- miRNA_target[, setdiff(names(miRNA_target), c("SampleID", "RISK_CYTO_updated"))]
y_both <- factor(miRNA_target$RISK_CYTO_updated, levels = c("Poor", "Good"))
res_both <- run_svm(X_both, y_both, "Poor", "miRNA:target genes", "red", "ROC_sig_miRNA_target.tiff")

# # ---- Save importance tables ----
# write.csv(res_miRNA$importance, file.path(outdir, "importance_miRNA.csv"))
# write.csv(res_genes$importance, file.path(outdir, "importance_pairs.csv"))
# write.csv(res_both$importance, file.path(outdir, "importance_both.csv"))
