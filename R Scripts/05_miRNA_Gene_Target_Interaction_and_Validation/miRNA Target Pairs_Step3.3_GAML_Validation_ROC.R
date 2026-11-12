# ==========================================================================
# MIRNA–GENE PAIR CLASSIFICATION | TCGA-LAML TRAINING AND GAML VALIDATION
# ==========================================================================
# Description:
# Compare gene-only, miRNA-only, and combined expression classifiers using
# radial SVM with 5-fold cross-validation in TCGA-LAML and external GAML
# validation. GAML Tumor/Normal labels are mapped to Adverse/Favorable as
# a binary proxy; they are not ELN-2022 risk categories.
# Note: External data are scaled independently, as in the original script.
# ==========================================================================

# 01 | LOAD PACKAGES AND SET PATHS -------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(pROC)
  library(caret)
  library(kernlab)
})

data_dir <- "Data"
plot_dir <- "/Output/miRNA Target Pairs_Step3.3_GAML_Validation_ROC"
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# 02 | DEFINE MIRNA AND GENE PANELS ------------------------------------------
sig_miRNA <- c(
  "hsa-miR-3613-5p|hsa-mir-3613", "hsa-miR-942-5p|hsa-mir-942", "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-26a-5p|hsa-mir-26a-1", "hsa-miR-26a-5p|hsa-mir-26a-2", "hsa-miR-181a-3p|hsa-mir-181a-1",
  "hsa-miR-1260a|hsa-mir-1260a"
)

genes_pairs <- c("FHL2", "HMGA2", "APOE", "MDH2", "MLEC", "CCDC57", "DEPDC7", "IRF8", "C1QBP", "CXCL3", "TAL1")


# 03 | LOAD AND MATCH TCGA-LAML TRAINING DATA -------------------------------
microRNA <- read.table(
  file.path(data_dir, "TCGA_miRNA_data.txt"),
  header = TRUE, row.names = 1, sep = "\t", quote = "", check.names = FALSE
)
microRNA <- na.omit(microRNA)
microRNA$PATIENT_ID <- rownames(microRNA)
mir_tcga <- microRNA %>%
  select(ELN_2022_risk, PATIENT_ID, all_of(sig_miRNA))

gene_expression <- read.table(
  file.path(data_dir, "TCGA_GE_data.txt"),
  header = TRUE, row.names = 1, sep = "\t", quote = "", check.names = FALSE
)
gene_expression$PATIENT_ID <- rownames(gene_expression)
gene_tcga <- gene_expression %>%
  select(ELN_2022_risk, PATIENT_ID, all_of(genes_pairs))

# Preserve the original two-stage join and clinical risk-column selection.
joint_tcga <- inner_join(gene_tcga, mir_tcga, by = "PATIENT_ID")
joint_tcga <- joint_tcga %>%
  left_join(
    gene_tcga %>% select(PATIENT_ID, ELN_2022_risk),
    by = "PATIENT_ID"
  ) %>%
  relocate(PATIENT_ID, ELN_2022_risk)

cat("TCGA gene-expression patients:", nrow(gene_tcga), "\n")
cat("TCGA miRNA-expression patients:", nrow(mir_tcga), "\n")
cat("TCGA matched patients:", nrow(joint_tcga), "\n")
cat("TCGA matched risk labels:\n")
print(table(joint_tcga$ELN_2022_risk, useNA = "ifany"))

tcga <- joint_tcga %>%
  filter(ELN_2022_risk %in% c("Favorable", "Adverse")) %>%
  mutate(
    ELN_2022_risk = factor(
      ELN_2022_risk, levels = c("Favorable", "Adverse")
    )
  )

if (nrow(tcga) == 0) {
  stop("No TCGA samples after matching miRNA, mRNA and clinical data; inspect diagnostic counts above.")
}
cat("TCGA samples used:", nrow(tcga), "\n")
y_train <- factor(tcga$ELN_2022_risk, levels = c("Adverse", "Favorable"))

# 04 | LOAD AND MATCH GAML VALIDATION DATA -----------------------------------
sample_map <- read.csv(file.path(data_dir, "GAML_miRNA_mRNA_sample_map.csv"))
mirna_gaml <- read.table(
  file.path(data_dir, "GAML_miRNA_data.txt"),
  header = TRUE, row.names = 1, sep = "\t", quote = "", check.names = FALSE
)
mirna_gaml$Run <- rownames(mirna_gaml)

gene_gaml <- read.table(
  file.path(data_dir, "GAML_GE_data.txt"),
  header = TRUE, row.names = 1, sep = "\t", quote = "", check.names = FALSE
)
gene_gaml$Run <- sub("^GAML", "SRR", gene_gaml$Run)

gaml_mir <- mirna_gaml %>%
  select(Run, any_of(sig_miRNA)) %>%
  rename(miRNA_sample = Run)

gaml_gene <- gene_gaml %>%
  select(Run, all_of(genes_pairs)) %>%
  rename(mRNA_Run = Run)

gaml <- sample_map %>%
  inner_join(gaml_mir, by = "miRNA_sample") %>%
  inner_join(gaml_gene, by = "mRNA_Run") %>%
  mutate(BinaryRisk = factor(
    ifelse(group == "Tumor", "Adverse", "Favorable"),
    levels = c("Adverse", "Favorable")
  ))

if (nrow(gaml) == 0) stop("No GAML samples after matching miRNA and mRNA data.")
y_gaml <- gaml$BinaryRisk
cat("GAML matched samples:", nrow(gaml), "(",
    sum(y_gaml == "Adverse"), "Tumor /",
    sum(y_gaml == "Favorable"), "Normal )\n")

# 05 | DEFINE SVM TRAINING AND ROC FUNCTIONS ---------------------------------
fit_svm <- function(features) {
  features <- intersect(features, colnames(tcga))
  set.seed(100)
  ctrl <- trainControl(method = "cv", number = 5, classProbs = TRUE,
                       summaryFunction = twoClassSummary, savePredictions = TRUE)
  train(x = scale(tcga[, features]), y = y_train, method = "svmRadial", metric = "ROC",
        trControl = ctrl, preProcess = c("center", "scale"), tuneLength = 5)
}

# Figure 1 curve: pooled out-of-fold predictions at the chosen hyper-parameters
cv_roc <- function(fit) {
  best  <- fit$bestTune
  preds <- fit$pred %>% filter(sigma == best$sigma & C == best$C)
  roc(preds$obs, preds$Adverse, levels = c("Adverse", "Favorable"), quiet = TRUE)
}

# Score = P("Adverse") for an external cohort (falls back to SVM decision values if kernlab probabilities fail)
adverse_score <- function(fit, X_te) {
  need <- setdiff(colnames(fit$trainingData), ".outcome")
  X_te <- as.data.frame(matrix(as.numeric(X_te), nrow = nrow(X_te),
                               dimnames = list(NULL, colnames(X_te))), check.names = FALSE)
  miss <- setdiff(need, colnames(X_te))
  if (length(miss)) stop("External cohort is missing model features: ", paste(miss, collapse = ", "))
  X_te <- X_te[, need, drop = FALSE]
  bad  <- colnames(X_te)[colSums(!is.finite(as.matrix(X_te))) > 0]
  if (length(bad)) stop("NA/NaN/Inf after scaling in: ", paste(bad, collapse = ", "))
  
  p <- tryCatch(suppressWarnings(predict(fit, newdata = X_te, type = "prob")$Adverse),
                error = function(e) NULL)
  if (!is.null(p) && !anyNA(p)) return(p)
  
  warning("caret/kernlab class probabilities failed; using SVM decision values instead")
  Z   <- as.matrix(predict(fit$preProcess, X_te))
  Ztr <- as.matrix(predict(fit$preProcess, fit$trainingData[, need, drop = FALSE]))
  d   <- as.numeric(kernlab::predict(fit$finalModel, Z,   type = "decision"))
  dtr <- as.numeric(kernlab::predict(fit$finalModel, Ztr, type = "decision"))
  y   <- fit$trainingData$.outcome
  if (mean(dtr[y == "Adverse"]) < mean(dtr[y == "Favorable"])) d <- -d   # orientation from TRAINING data only
  d
}

# Figure 2 curve: final model (trained on all of TCGA) applied to the external cohort #
ext_roc <- function(fit, features, ext_df, y_ext) {
  features <- intersect(features, intersect(colnames(tcga), colnames(ext_df)))
  X_te <- scale(ext_df[, features])          # external cohort standardised on its own
  p    <- adverse_score(fit, X_te)
  roc(y_ext, p, levels = c("Adverse", "Favorable"), quiet = TRUE)
}


# 06 | TRAIN MODELS AND CALCULATE AUC ----------------------------------------
fit_gene  <- fit_svm(genes_pairs)
fit_miRNA <- fit_svm(sig_miRNA)
fit_pairs <- fit_svm(c(sig_miRNA, genes_pairs))

# Figure 1: TCGA (cross-validated)
roc_gene  <- cv_roc(fit_gene)
roc_miRNA <- cv_roc(fit_miRNA)
roc_pairs <- cv_roc(fit_pairs)

# Figure 2: GAML (external)
roc_gene_gaml  <- ext_roc(fit_gene,  genes_pairs,                gaml, y_gaml)
roc_miRNA_gaml <- ext_roc(fit_miRNA, sig_miRNA,                  gaml, y_gaml)
roc_pairs_gaml <- ext_roc(fit_pairs, c(sig_miRNA, genes_pairs),  gaml, y_gaml)

# AUCs come straight from the ROC objects
auc_gene  <- as.numeric(auc(roc_gene));  auc_miRNA  <- as.numeric(auc(roc_miRNA));  auc_pairs  <- as.numeric(auc(roc_pairs))
auc_gene_gaml  <- as.numeric(auc(roc_gene_gaml))
auc_miRNA_gaml <- as.numeric(auc(roc_miRNA_gaml))
auc_pairs_gaml <- as.numeric(auc(roc_pairs_gaml))

auc_summary <- rbind(
  TCGA_cv = c(auc_gene, auc_miRNA, auc_pairs),
  GAML = c(auc_gene_gaml, auc_miRNA_gaml, auc_pairs_gaml)
)
colnames(auc_summary) <- c("Genes", "miRNAs", "miRNA:target")
print(auc_summary)


# 07 | PLOT TCGA-LAML TRAINING ROC -------------------------------------------
tiff(
  filename = file.path(plot_dir, "Fig5D. ROC_sig_TCGA_Pairs.tiff"),
  width = 6,
  height = 6,
  units = "in",
  res = 300
)

plot.roc(roc_gene,
         col = "green4",
         lwd = 2,
         legacy.axes = TRUE,
         main = "Training on TCGA-LAML",
         xlab = "False Positive Rate",
         ylab = "True Positive Rate",
         cex.main = 1.5,
         cex.lab = 1.8,
         cex.axis = 1.4,
         text.font = 2)

plot.roc(roc_miRNA,
         col = "orange",
         lwd = 2,
         add = TRUE)

plot.roc(roc_pairs,
         col = "purple",
         lwd = 2,
         add = TRUE)

legend("bottomright",
       legend = c("AUC:",
                  paste0("Genes = ", round(auc_gene, 3)),
                  paste0("miRNAs = ", round(auc_miRNA, 3)),
                  paste0("miRNA:target = ", round(auc_pairs, 3))
       ),
       col = c(NA, "green4", "orange", "purple"),
       lwd = c(NA, 2, 2, 2),
       lty = c(NA, 1, 1, 1),
       cex = 1.4,
       bty = "n",
       text.font = 2
)

dev.off()

# 08 | PLOT GAML EXTERNAL VALIDATION ROC -------------------------------------
tiff(
  filename = file.path(plot_dir, "Fig5D. ROC_expression_GAML_pairs.tiff"),
  width = 6,
  height = 6,
  units = "in",
  res = 300
)

plot.roc(roc_gene_gaml,
         col = "green4",
         lwd = 2,
         legacy.axes = TRUE,
         main = "Validation on GAML",
         xlab = "False Positive Rate",
         ylab = "True Positive Rate",
         cex.main = 1.5,
         cex.lab = 1.8,
         cex.axis = 1.4,
         text.font = 2)

plot.roc(roc_miRNA_gaml,
         col = "orange",
         lwd = 2,
         add = TRUE)

plot.roc(roc_pairs_gaml,
         col = "purple",
         lwd = 2,
         add = TRUE)

legend("bottomright",
       legend = c("AUC:",
                  paste0("Genes = ", round(auc_gene_gaml, 3)),
                  paste0("miRNAs = ", round(auc_miRNA_gaml, 3)),
                  paste0("miRNA:target = ", round(auc_pairs_gaml, 3))
       ),
       col = c(NA, "green4", "orange", "purple"),
       lwd = c(NA, 2, 2, 2),
       lty = c(NA, 1, 1, 1),
       cex = 1.4,
       bty = "n",
       text.font = 2
)

dev.off()
