############################################################
# SVM (RBF) for miRNA Panels: TCGA Training, GAML Validation
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Train SVM (RBF) models on TCGA-LAML miRNA data for
#     Known, Novel, All, and Top miRNA panels (5-fold CV).
#   - Derive panel-specific probability thresholds from
#     TCGA ROC (Youden index).
#   - Apply the same TCGA-trained models and thresholds to
#     GAML (Tumor -> Adverse, Normal -> Favorable) for external
#     validation.
#   - Save importance tables, predictions, metrics and ROC
#     plots for TCGA (OOF) and GAML.
############################################################

rm(list = ls())
set.seed(1)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(readxl)
  library(tidyr)
  library(ggplot2)
  library(caret)
  library(e1071)
  library(pROC)
  library(tibble)
})

# -------------------------------
# Directories (adjust as needed)
# -------------------------------
DIR_TCGA_miR <- "~/Documents/miRNA/TCGA/Data"
DIR_GAML_miR <- "~/Documents/miRNA/GAML/Results/Summary_tables"
DIR_OUT      <- "~/Documents/miRNA/Compare"
DIR_TAB_miR  <- file.path(DIR_OUT, "Summary_tables_SVM")
DIR_PLOTS_miR<- file.path(DIR_OUT, "Plots", "Two_groups_miRNA")
DIR_SUMMARY  <- file.path(DIR_OUT, "Summary_tables") # holds importance CSVs + Common list

dir.create(DIR_OUT,      recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_TAB_miR,  recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PLOTS_miR,recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_SUMMARY,  recursive = TRUE, showWarnings = FALSE)

# ================================
# Helpers
# ================================
tcga_make_binary_miR <- function(x) {
  out <- ifelse(x == "Adverse", "Adverse",
                ifelse(x == "Favorable", "Favorable", NA_character_))
  factor(out, levels = c("Adverse", "Favorable"))
}

# Map GAML Tumor/Normal to Adverse/Favorable for external testing
gaml_make_binary_miR <- function(x) {
  out <- ifelse(x == "Tumor", "Adverse",
                ifelse(x == "Normal", "Favorable", NA_character_))
  factor(out, levels = c("Adverse", "Favorable"))
}

ctrl_5fold_miR <- trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = TRUE
)

fit_svm_panel <- function(df, outcome_col, feature_list, panel_name,
                          out_table_dir = DIR_TAB_miR) {
  have <- intersect(feature_list, colnames(df))
  miss <- setdiff(feature_list, have)
  if (length(miss) > 0) {
    message(sprintf("[%s] WARNING: dropped %d missing miRNAs: %s",
                    panel_name, length(miss), paste(miss, collapse = ", ")))
  }
  stopifnot(outcome_col %in% colnames(df))
  dat <- df[, c(outcome_col, have), drop = FALSE]
  
  y <- dat[[outcome_col]]  # factor Adverse/Favorable
  x <- dat[, have, drop = FALSE]
  
  svm_fit <- train(
    x = x, y = y,
    method = "svmRadial",
    metric = "ROC",
    trControl = ctrl_5fold_miR,
    preProcess = c("center", "scale"),
    tuneLength = 5
  )
  
  # VarImp
  vi <- varImp(svm_fit, scale = TRUE)$importance
  # Use the "Favorable" column to rank by how predictive of the positive class
  rank_col <- if ("Favorable" %in% colnames(vi)) "Favorable" else colnames(vi)[1]
  vi <- vi[order(-vi[, rank_col]), , drop = FALSE]
  write.csv(
    vi,
    file = file.path(out_table_dir, sprintf("miRNA_importance_%s_TCGA.csv", panel_name)),
    row.names = TRUE
  )
  
  # OOF predictions (best tune)
  best  <- svm_fit$bestTune
  preds <- svm_fit$pred %>%
    dplyr::filter(sigma == best$sigma, C == best$C)
  
  if (!"Favorable" %in% colnames(preds)) {
    stop("Expected 'Favorable' probability column from caret predictions.")
  }
  
  # ROC, AUC on TCGA OOF
  roc_obj <- roc(
    response  = preds$obs,
    predictor = preds$Favorable,
    levels    = c("Adverse", "Favorable"),
    quiet     = TRUE
  )
  auc_val <- as.numeric(auc(roc_obj))
  
  # Optimal probability threshold (Youden index) on TCGA
  thr <- coords(roc_obj, "best", ret = "threshold")[1]
  
  # Classification at optimal threshold
  pred_class_thr <- ifelse(preds$Favorable >= thr, "Favorable", "Adverse")
  pred_class_thr <- factor(pred_class_thr, levels = c("Adverse", "Favorable"))
  
  cm <- confusionMatrix(pred_class_thr, preds$obs, positive = "Favorable")
  
  out_preds <- preds %>%
    mutate(pred_opt = pred_class_thr)
  write.csv(
    out_preds,
    file = file.path(out_table_dir, sprintf("SVM_miR_%s_TCGA_OOF.csv", panel_name)),
    row.names = FALSE
  )
  
  list(
    model     = svm_fit,
    varimp    = vi,
    oof_preds = out_preds,
    roc       = roc_obj,
    auc       = auc_val,
    cm        = cm,
    threshold = thr
  )
}

predict_external <- function(caret_model, feature_list, external_df, outcome_col,
                             panel_name, out_table_dir = DIR_TAB_miR,
                             positive = "Favorable", negative = "Adverse", thr = 0.5) {
  have <- intersect(feature_list, colnames(external_df))
  miss <- setdiff(feature_list, have)
  if (length(miss) > 0) {
    message(sprintf("[%s][EXT] WARNING: dropped %d missing miRNAs: %s",
                    panel_name, length(miss), paste(miss, collapse = ", ")))
  }
  stopifnot(outcome_col %in% colnames(external_df))
  dat <- external_df[, c(outcome_col, have), drop = FALSE]
  
  X_ext <- dat[, have, drop = FALSE]
  y_ext <- dat[[outcome_col]]  # factor Adverse/Favorable
  
  prob <- predict(caret_model, newdata = X_ext, type = "prob")
  if (!all(c(negative, positive) %in% colnames(prob))) {
    stop("Expected probability columns named by class levels.")
  }
  
  cls <- ifelse(prob[[positive]] >= thr, positive, negative)
  cls <- factor(cls, levels = c(negative, positive))
  
  roc_obj <- roc(
    response  = y_ext,
    predictor = prob[[positive]],
    levels    = c(negative, positive),
    quiet     = TRUE
  )
  auc_val <- as.numeric(auc(roc_obj))
  cm <- confusionMatrix(cls, y_ext, positive = positive)
  
  out <- data.frame(
    SampleID   = rownames(external_df),
    True       = y_ext,
    Prob_Adverse  = prob[[negative]],
    Prob_Favorable  = prob[[positive]],
    Pred_thr   = cls
  )
  write.csv(
    out,
    file = file.path(out_table_dir, sprintf("SVM_miR_%s_GAML_external.csv", panel_name)),
    row.names = FALSE
  )
  
  list(preds = out, roc = roc_obj, auc = auc_val, cm = cm)
}

plot_rocs <- function(roc_list, name_list, title, outfile, auc_list = NULL) {
  tiff(outfile, width = 6, height = 6, units = "in", res = 300)
  on.exit(dev.off(), add = TRUE)
  
  cols <- c("red", "blue", "green4", "orange", "gray40")
  stopifnot(length(roc_list) == length(name_list))
  
  plot.roc(
    roc_list[[1]], col = cols[1], lwd = 2, legacy.axes = TRUE,
    main = title, xlab = "False Positive Rate", ylab = "True Positive Rate"
  )
  if (length(roc_list) > 1) {
    for (i in 2:length(roc_list)) {
      plot.roc(roc_list[[i]], col = cols[i], lwd = 2, add = TRUE)
    }
  }
  
  if (is.null(auc_list)) {
    auc_text <- vapply(
      roc_list,
      function(r) sprintf("%.3f", as.numeric(auc(r))),
      character(1)
    )
  } else {
    stopifnot(length(auc_list) == length(roc_list))
    auc_text <- sprintf("%.3f", auc_list)
  }
  legend(
    "bottomright",
    legend = paste0(name_list, " (AUC = ", auc_text, ")"),
    col = cols[seq_along(roc_list)], lwd = 2, lty = 1
  )
}

metrics_from_confusion <- function(cm, label) {
  acc  <- as.numeric(cm$overall["Accuracy"])
  prec <- as.numeric(cm$byClass["Pos Pred Value"])
  rec  <- as.numeric(cm$byClass["Sensitivity"])
  f1   <- ifelse(is.na(prec) | is.na(rec) | (prec + rec) == 0, NA_real_,
                 2 * prec * rec / (prec + rec))
  tibble(
    Panel      = label,
    Accuracy   = round(acc,  3),
    Precision  = round(prec, 3),
    Recall     = round(rec,  3),
    `F1 score` = round(f1,   3)
  )
}

# ================================
# TCGA: Load & Preprocess (miRNA)
# ================================
message("Loading TCGA miRNA...")
setwd(DIR_TCGA_miR)

miR_tcga_raw <- read.table(
  "miRNA_cpm(>1)_TCGA.txt",
  header = TRUE, row.names = 1, check.names = FALSE
)
clin_tcga_all <- read.csv("TCGA_clinical_updated_ELN2022.csv")

# Map "TCGA.AB.XXXX..." -> "TCGA-AB-XXXX"
old_colnames <- colnames(miR_tcga_raw)
short_ids <- sub("TCGA\\.AB\\.(\\d+)\\..*$", "\\1", old_colnames)
id_map <- clin_tcga_all %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)
new_cols <- id_map$PATIENT_ID[match(short_ids, id_map$short_id)]
colnames(miR_tcga_raw) <- new_cols
miR_tcga_raw <- miR_tcga_raw[, !is.na(colnames(miR_tcga_raw)), drop = FALSE]

tcga_mir <- as.data.frame(t(miR_tcga_raw))
tcga_mir$PATIENT_ID <- rownames(tcga_mir)

clin_tcga <- clin_tcga_all %>%
  filter(ELN_2022_risk != "NA") %>%
  select(PATIENT_ID, ELN_2022_risk)

tcga_merged <- merge(clin_tcga, tcga_mir, by = "PATIENT_ID")
rownames(tcga_merged) <- tcga_merged$PATIENT_ID
tcga_merged <- tcga_merged[, -1]

tcga_clean <- tcga_merged %>%
  filter(ELN_2022_risk != "Intermediate") %>%
  mutate(BinaryRisk = tcga_make_binary_miR(ELN_2022_risk))

# ================================
# Define miRNA Panels (Known / Novel / All)
# ================================
miR_novel <- c(
  "hsa-miR-1260a|hsa-mir-1260a",
  "hsa-miR-1260b|hsa-mir-1260b",
  "hsa-miR-2355-3p|hsa-mir-2355",
  "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-651-5p|hsa-mir-651",
  "hsa-miR-942-5p|hsa-mir-942",
  "hsa-miR-140-5p|hsa-mir-140",
  "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-197-3p|hsa-mir-197",
  "hsa-miR-582-5p|hsa-mir-582",
  "hsa-miR-548d-5p|hsa-mir-548d-1"
)

miR_known <- c(
  "hsa-let-7b-3p|hsa-let-7b",
  "hsa-let-7b-5p|hsa-let-7b",
  "hsa-let-7d-3p|hsa-let-7d",
  "hsa-miR-101-3p|hsa-mir-101-1",
  "hsa-miR-101-3p|hsa-mir-101-2",
  "hsa-miR-106a-5p|hsa-mir-106a",
  "hsa-miR-450a-5p|hsa-mir-450a-1",
  "hsa-miR-450a-5p|hsa-mir-450a-2",
  "hsa-miR-107|hsa-mir-107",
  "hsa-miR-10a-5p|hsa-mir-10a",
  "hsa-miR-142-3p|hsa-mir-142",
  "hsa-miR-17-3p|hsa-mir-17",
  "hsa-miR-181a-3p|hsa-mir-181a-1",
  "hsa-miR-186-5p|hsa-mir-186",
  "hsa-miR-197-3p|hsa-mir-197",
  "hsa-miR-203a-3p|hsa-mir-203a",
  "hsa-miR-222-3p|hsa-mir-222",
  "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-26a-5p|hsa-mir-26a-2",
  "hsa-miR-335-5p|hsa-mir-335",
  "hsa-miR-374a-3p|hsa-mir-374a",
  "hsa-miR-374a-5p|hsa-mir-374a",
  "hsa-miR-423-5p|hsa-mir-423",
  "hsa-miR-424-5p|hsa-mir-424",
  "hsa-miR-542-3p|hsa-mir-542",
  "hsa-miR-7-5p|hsa-mir-7-1",
  "hsa-miR-7-5p|hsa-mir-7-2"
)

common_file <- file.path(DIR_SUMMARY, "Common_miRNAs_GAML_TCGA.txt")
if (file.exists(common_file)) {
  miR_all <- readLines(common_file)
} else {
  miR_all <- unique(c(miR_novel, miR_known))
  message("Common_miRNAs_GAML_TCGA.txt not found; using union(known, novel) as 'All'.")
}

tcga_df <- tcga_clean %>%
  select(BinaryRisk, all_of(unique(c(miR_known, miR_novel, miR_all)))) %>%
  { .[, c("BinaryRisk", setdiff(colnames(.), "BinaryRisk")), drop = FALSE] }

# ================================
# GAML: Load for External Testing + Mapping
# ================================
message("Loading GAML miRNA (for external testing) + mapping Tumor/Normal -> Adverse/Favorable...")

miR_gaml_raw <- read.table(
  file.path(DIR_GAML_miR, "miRNA_cleaned.txt"),
  header = TRUE, sep = "\t", quote = "", row.names = 1, check.names = FALSE
)
gaml_mir <- as.data.frame(t(miR_gaml_raw))
gaml_mir$SampleID <- rownames(gaml_mir)

clin_gaml <- read.table(file.path(DIR_GAML_miR, "clinical_GAML.txt"), header = TRUE)
stopifnot("HISTOLOGICAL_GROUP" %in% colnames(clin_gaml))

if (!"SampleID" %in% colnames(clin_gaml)) {
  gaml_merged <- cbind(HISTOLOGICAL_GROUP = clin_gaml$HISTOLOGICAL_GROUP, gaml_mir)
} else {
  gaml_merged <- merge(
    clin_gaml[, c("SampleID","HISTOLOGICAL_GROUP")],
    gaml_mir,
    by = "SampleID"
  )
}
rownames(gaml_merged) <- gaml_merged$SampleID
gaml_merged <- gaml_merged %>% select(-SampleID)

gaml_clean <- gaml_merged %>%
  mutate(BinaryRisk = gaml_make_binary_miR(HISTOLOGICAL_GROUP)) %>%
  select(BinaryRisk, everything(), -HISTOLOGICAL_GROUP)

# ================================
# Build "Top" panel from your saved importance CSVs
# (GAML >= 20 & TCGA >= 20), then ensure features present in TCGA & GAML
# ================================
imp_gaml_path <- file.path(DIR_SUMMARY, "miRNA_Importance_GAML.csv")
imp_tcga_path <- file.path(DIR_SUMMARY, "miRNA_Importance_TCGA.csv")
if (!file.exists(imp_gaml_path) || !file.exists(imp_tcga_path)) {
  stop(
    "Top panel needs importance files:\n",
    "  - ", imp_tcga_path, "\n",
    "  - ", imp_gaml_path, "\n",
    "Please generate them first (All panels in both cohorts)."
  )
}
imp_GAML <- read.csv(imp_gaml_path, check.names = FALSE)
imp_TCGA <- read.csv(imp_tcga_path, check.names = FALSE)
both_imp <- merge(imp_GAML, imp_TCGA, by = "miRNA")
colnames(both_imp) <- c("miRNA", "GAML", "TCGA")

df_filtered <- subset(both_imp, GAML >= 20 & TCGA >= 20)

mature_names   <- sub(" \\(.*\\)", "", df_filtered$miRNA)  # strip "(a-1)" etc.
top_candidates <- intersect(mature_names, colnames(tcga_df))
top_set        <- intersect(top_candidates, colnames(gaml_clean)) # ensure present in both

if (length(top_set) < 2) {
  stop(sprintf("Top panel too small (n=%d). Lower threshold or check name mapping.", length(top_set)))
}
message(sprintf("Top miRNA panel size = %d", length(top_set)))

# ================================
# TRAIN on TCGA (OOF) — Known / Novel / All / Top
# ================================
message("Training SVMs on TCGA (Known, Novel, All, Top)...")

fit_known_tcga <- fit_svm_panel(tcga_df, "BinaryRisk", miR_known, "known")
fit_novel_tcga <- fit_svm_panel(tcga_df, "BinaryRisk", miR_novel, "novel")
fit_all_tcga   <- fit_svm_panel(tcga_df, "BinaryRisk", miR_all,   "all")
fit_top_tcga   <- fit_svm_panel(tcga_df, "BinaryRisk", top_set,   "top")

saveRDS(fit_known_tcga$model, file.path(DIR_TAB_miR, "svm_known_miR_TCGA.rds"))
saveRDS(fit_novel_tcga$model, file.path(DIR_TAB_miR, "svm_novel_miR_TCGA.rds"))
saveRDS(fit_all_tcga$model,   file.path(DIR_TAB_miR, "svm_all_miR_TCGA.rds"))
saveRDS(fit_top_tcga$model,   file.path(DIR_TAB_miR, "svm_top_miR_TCGA.rds"))

# ================================
# External validation on GAML (TCGA-trained) — ALL FOUR
# using panel-specific TCGA thresholds
# ================================
message("External validation on GAML with all four panels (TCGA-trained, ROC-based thresholds)...")

res_known_ext <- predict_external(
  fit_known_tcga$model, miR_known, gaml_clean, "BinaryRisk",
  "known", thr = fit_known_tcga$threshold
)
res_novel_ext <- predict_external(
  fit_novel_tcga$model, miR_novel, gaml_clean, "BinaryRisk",
  "novel", thr = fit_novel_tcga$threshold
)
res_all_ext <- predict_external(
  fit_all_tcga$model, miR_all, gaml_clean, "BinaryRisk",
  "all", thr = fit_all_tcga$threshold
)
res_top_ext <- predict_external(
  fit_top_tcga$model, top_set, gaml_clean, "BinaryRisk",
  "top", thr = fit_top_tcga$threshold
)

# Save external metrics
ext_metrics_all4 <- dplyr::bind_rows(
  metrics_from_confusion(res_known_ext$cm, "Known miRNAs"),
  metrics_from_confusion(res_novel_ext$cm, "Novel miRNAs"),
  metrics_from_confusion(res_all_ext$cm,   "Known+Novel miRNAs"),
  metrics_from_confusion(res_top_ext$cm,   "Top miRNAs")
)
write.csv(
  ext_metrics_all4,
  file.path(DIR_TAB_miR, "External_Metrics_GAML_from_TCGA_miRNA_ALL4.csv"),
  row.names = FALSE
)
print(ext_metrics_all4)

# Sanity: TCGA AUCs
auc(fit_known_tcga$roc)
auc(fit_novel_tcga$roc)
auc(fit_all_tcga$roc)
auc(fit_top_tcga$roc)

# Plot: TCGA OOF ROC with ALL FOUR
plot_rocs(
  roc_list  = list(
    fit_known_tcga$roc,
    fit_novel_tcga$roc,
    fit_all_tcga$roc,
    fit_top_tcga$roc
  ),
  name_list = c(
    "Known miRNAs", "Novel miRNAs",
    "Known+Novel miRNAs", "Top miRNAs"
  ),
  title     = "Training on TCGA-LAML",
  outfile   = file.path(DIR_PLOTS_miR, "ROC_miRNA_TCGA.tiff")
)

# External AUCs
auc(res_known_ext$roc)
auc(res_novel_ext$roc)
auc(res_all_ext$roc)
auc(res_top_ext$roc)

# Plot: External ROC on GAML with ALL FOUR
plot_rocs(
  roc_list  = list(
    res_known_ext$roc,
    res_novel_ext$roc,
    res_all_ext$roc,
    res_top_ext$roc
  ),
  name_list = c(
    "Known miRNAs", "Novel miRNAs",
    "Known+Novel miRNAs", "Top miRNAs"
  ),
  title     = "Independent validation on GAML",
  outfile   = file.path(DIR_PLOTS_miR, "ROC_miRNA_GAML_external_from_TCGA.tiff")
)

message("All done. Tables in: ", DIR_TAB_miR, " | Plots in: ", DIR_PLOTS_miR)
