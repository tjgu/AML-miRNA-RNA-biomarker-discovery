############################################################
# Multi-Cohort SVM Classification for ELN 2022 Risk in AML
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Train SVM (radial) classifiers on TCGA-LAML using
#     Known, Novel, All, and Top gene panels
#   - Derive panel-specific probability thresholds from
#     TCGA ROC (5-fold CV, Youden index)
#   - Externally validate the same models and thresholds on
#     BEATAML 2.0, ESAML, and GAML cohorts
#   - Output ROC curves, AUCs, confusion matrices, and
#     performance metrics for all cohorts and panels
############################################################```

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
  library(survival)
  library(survminer)
  library(ggpubr)
  library(tibble)
})

############################################################
## Directories
############################################################

DIR_TCGA   <- "~/Documents/AML_Analysis/TCGA/Data"
DIR_BEAT   <- "~/Documents/AML_Analysis/BEATAML/Data"
DIR_ESAML  <- "~/Documents/AML_Analysis/ESAML/Data"
DIR_GAML   <- "~/Documents/AML_Analysis/GAML/Data"
DIR_OUT    <- "~/Documents/AML_Analysis/Validation/Results"
DIR_MODELS <- file.path(DIR_OUT, "SVM_models_TCGA")
DIR_PLOTS  <- file.path(DIR_OUT, "Plots", "ELN2022")

dir.create(DIR_OUT,    recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_MODELS, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_PLOTS,  recursive = TRUE, showWarnings = FALSE)

############################################################
## Gene panels (global)
############################################################

# Known panel
genes_Adverse_k <- c("CALCOCO2", "CTGF", "CXCL3", "ABCC4", "ETFB", "TAL1","HMGA2", "GATA1")
genes_Favorable_k <- c("FHL2", "GDF15", "C1QBP", "MDH2", "OTUB1","RNF182","NAGLU")
genes_k <- c(genes_Adverse_k , genes_Favorable_k)

# Novel panel
genes_Adverse_u <- c("CCDC57", "DSN1", "FAM89A", "MRPL16",  "FKBP5", "ZNF793", "GNL3", "APOE","NCKAP5L","DOCK6")
genes_Favorable_u <- c("AFAP1L1", "CDC37", "FUT1", "IQCE", "ITGB4","DEPDC7","IRF8", "IRF7","MLEC","GDF11")
genes_u <- c(genes_Adverse_u , genes_Favorable_u)

# All = known + novel
genes_all <- unique(c(genes_k, genes_u))

############################################################
## Helper functions
############################################################

## Construct BinaryRisk from ELN_2022_risk (Adverse vs Favorable)
make_binary_df_from_survival <- function(surv_df, genes) {
  keep_genes <- intersect(genes, colnames(surv_df))
  df <- surv_df[, c("ELN_2022_risk", keep_genes), drop = FALSE]
  df$BinaryRisk <- ifelse(df$ELN_2022_risk == "Adverse", "Adverse", "Favorable")
  df$BinaryRisk <- factor(df$BinaryRisk, levels = c("Adverse","Favorable"))
  df
}

## Train SVM for one panel on TCGA
train_svm_panel <- function(df, panel_name) {
  genes <- setdiff(colnames(df), c("ELN_2022_risk", "BinaryRisk"))
  X <- scale(df[, genes, drop = FALSE])
  y <- df$BinaryRisk
  
  ctrl <- trainControl(
    method = "cv",
    number = 5,
    classProbs = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = TRUE
  )
  
  svm_fit <- train(
    x = X,
    y = y,
    method = "svmRadial",
    metric = "ROC",
    trControl = ctrl,
    preProcess = c("center", "scale"),
    tuneLength = 5
  )
  
  # CV predictions at best hyperparameters
  best <- svm_fit$bestTune
  preds_cv <- svm_fit$pred %>%
    dplyr::filter(sigma == best$sigma, C == best$C)
  
  # ROC and AUC on TCGA CV predictions
  roc_obj <- pROC::roc(
    response = preds_cv$obs,
    predictor = preds_cv$Adverse,
    levels   = c("Adverse","Favorable")
  )
  auc_val <- pROC::auc(roc_obj)
  
  # Optimal probability threshold (TCGA)
  thr <- pROC::coords(roc_obj, "best", ret = "threshold")[1]
  
  list(
    panel      = panel_name,
    genes      = genes,
    model      = svm_fit,
    roc_tcga   = roc_obj,
    auc_tcga   = as.numeric(auc_val),
    threshold  = thr,
    cv_preds   = preds_cv
  )
}

## Apply TCGA-trained model + threshold to a new cohort
validate_panel <- function(fit_obj, df_test, cohort_name) {
  genes <- fit_obj$genes
  thr   <- fit_obj$threshold
  
  # Keep only genes available in this cohort
  missing_genes <- setdiff(genes, colnames(df_test))
  if (length(missing_genes) > 0) {
    warning(sprintf("[%s - %s] Missing genes dropped: %s",
                    cohort_name, fit_obj$panel,
                    paste(missing_genes, collapse = ", ")))
  }
  genes_used <- intersect(genes, colnames(df_test))
  
  X_test <- df_test[, genes_used, drop = FALSE]
  y_test <- df_test$BinaryRisk
  
  prob_mat <- predict(fit_obj$model, newdata = X_test, type = "prob")
  prob_adverse <- prob_mat[,"Adverse"]
  
  # ROC & AUC in test cohort
  roc_obj <- pROC::roc(
    response = y_test,
    predictor = prob_adverse,
    levels   = c("Adverse","Favorable")
  )
  auc_val <- pROC::auc(roc_obj)
  
  # Use TCGA threshold to classify
  pred_class <- factor(
    ifelse(prob_adverse > thr, "Adverse", "Favorable"),
    levels = c("Adverse","Favorable")
  )
  
  cm <- caret::confusionMatrix(pred_class, y_test)
  
  precision <- cm$byClass["Pos Pred Value"]
  recall    <- cm$byClass["Sensitivity"]
  f1        <- 2 * (precision * recall) / (precision + recall)
  spec      <- cm$byClass["Specificity"]
  
  metrics <- data.frame(
    cohort    = cohort_name,
    panel     = fit_obj$panel,
    AUC       = as.numeric(auc_val),
    Precision = as.numeric(precision),
    Recall    = as.numeric(recall),
    F1        = as.numeric(f1),
    Specificity = as.numeric(spec),
    Threshold = thr
  )
  
  list(
    roc     = roc_obj,
    cm      = cm,
    metrics = metrics,
    probs   = data.frame(
      sample = rownames(df_test),
      obs    = y_test,
      prob_Adverse = prob_adverse,
      pred   = pred_class
    )
  )
}

## Generic ROC plotting helper
plot_rocs <- function(roc_list, name_list, title, outfile) {
  tiff(outfile, width = 6, height = 6, units = "in", res = 300)
  on.exit(dev.off(), add = TRUE)
  
  cols <- c("red", "blue", "green4", "orange", "gray40")
  stopifnot(length(roc_list) == length(name_list))
  
  plot.roc(roc_list[[1]], col = cols[1], lwd = 2,
           legacy.axes = TRUE, main = title,
           xlab = "False Positive Rate", ylab = "True Positive Rate")
  if (length(roc_list) > 1) {
    for (i in 2:length(roc_list)) {
      plot.roc(roc_list[[i]], col = cols[i], lwd = 2, add = TRUE)
    }
  }
  
  aucs <- sapply(roc_list, function(r) round(pROC::auc(r), 3))
  legend("bottomright",
         legend = paste0(name_list, " (AUC = ", aucs, ")"),
         col = cols[seq_along(roc_list)], lwd = 2, lty = 1,
         cex = 1.2, bty = "n")
}

############################################################
## 1) TCGA: load, preprocess, train panels
############################################################

cat("Loading TCGA...\n")
setwd(DIR_TCGA)

gene_expression <- read.table("renormalized_separate_cpm(>1)_TCGA_UQ.txt")
patient_orderd  <- read.csv("TCGA_clinical_updated_ELN2022.csv")

# ID mapping: TCGA.AB.2803 -> TCGA-AB-2803
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

old_colnames <- colnames(gene_expression)
short_ids    <- gsub("TCGA\\.", "", old_colnames)
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_colnames

expression <- as.data.frame(t(gene_expression))
expression$PATIENT_ID <- rownames(expression)

filtered_data <- patient_orderd %>%
  filter(ELN_2022_risk != "NA")

patient_orderd_sub <- filtered_data[, c(
  "PATIENT_ID", "OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN_2022_risk"
)]

patient_orderd_sub$OS_Status <- as.numeric(sub(":.*", "", patient_orderd_sub$OS_STATUS))

survival_data <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
row.names(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[, -1]

# Remove OS_MONTHS <= 0 and Intermediate ELN
survival_data_clean <- survival_data[
  survival_data$OS_MONTHS > 0 & survival_data$ELN_2022_risk != "Intermediate",
]

# TCGA data frames for each panel
tcga_known_df <- make_binary_df_from_survival(survival_data_clean, genes_k)
tcga_novel_df <- make_binary_df_from_survival(survival_data_clean, genes_u)
tcga_all_df   <- make_binary_df_from_survival(survival_data_clean, genes_all)

# First train on ALL to derive TOP genes via importance
cat("Training TCGA ALL panel to derive TOP genes (importance > 30)...\n")
fit_all_temp <- train_svm_panel(tcga_all_df, "all_temp")
imp_all <- varImp(fit_all_temp$model, scale = TRUE)$importance

genes_top <- rownames(imp_all)[imp_all$Adverse > 30]
cat("Number of TOP genes with importance > 30:", length(genes_top), "\n")
print(genes_top)

tcga_top_df <- make_binary_df_from_survival(survival_data_clean, genes_top)

# Train final SVMs for each panel
cat("\nTraining TCGA SVMs (Known, Novel, All, Top gene list)...\n")
fit_known <- train_svm_panel(tcga_known_df, "known")
fit_novel <- train_svm_panel(tcga_novel_df, "novel")
fit_all   <- train_svm_panel(tcga_all_df,   "all")
fit_top   <- train_svm_panel(tcga_top_df,   "top")

cat("\nTCGA AUCs (CV):\n")
cat("Known:", round(fit_known$auc_tcga, 3), "\n")
cat("Novel:", round(fit_novel$auc_tcga, 3), "\n")
cat("All  :", round(fit_all$auc_tcga,   3), "\n")
cat("Top  :", round(fit_top$auc_tcga,   3), "\n")

# Save TCGA model objects if needed
saveRDS(fit_known, file.path(DIR_MODELS, "svm_tcga_known_panel.rds"))
saveRDS(fit_novel, file.path(DIR_MODELS, "svm_tcga_novel_panel.rds"))
saveRDS(fit_all,   file.path(DIR_MODELS, "svm_tcga_all_panel.rds"))
saveRDS(fit_top,   file.path(DIR_MODELS, "svm_tcga_top_panel.rds"))

panels <- list(
  known = fit_known,
  novel = fit_novel,
  all   = fit_all,
  top   = fit_top
)

# -------- TCGA ROC plot (all 4 panels together) --------
plot_rocs(
  roc_list  = list(fit_known$roc_tcga,
                   fit_novel$roc_tcga,
                   fit_all$roc_tcga,
                   fit_top$roc_tcga),
  name_list = c("Known", "Novel", "All", "Top gene list"),
  title     = "ROC — TCGA Training (5-fold CV)",
  outfile   = file.path(DIR_PLOTS, "ROC_TCGA_all_panels.tiff")
)

############################################################
## 2) BEATAML: preprocess
############################################################

cat("\nPreparing BEATAML2.0...\n")
setwd(DIR_BEAT)

gene_expression <- read.table("renormalized_separate_cpm(>1)_BEATAML_UQ.txt", row.names = 1)
gene_expression <- gene_expression[,-1]  # drop gene column

filtered_data <- read.csv("BEATAML_clinical_updated_ELN2022.csv")

id_mapping <- filtered_data %>%
  mutate(short_id = gsub("BA", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

old_colnames <- colnames(gene_expression)
short_ids    <- gsub("BA\\.", "", old_colnames)
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_colnames

gene_expression_cleaned <- gene_expression[, !is.na(colnames(gene_expression))]

expression <- as.data.frame(t(gene_expression_cleaned))
expression$PATIENT_ID <- rownames(expression)

patient_orderd_sub <- filtered_data[, c(
  "PATIENT_ID", "OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN_2022_risk"
)]

patient_orderd_sub <- patient_orderd_sub %>%
  mutate(OS_STATUS = dplyr::case_when(
    OS_STATUS == "Dead"  ~ 1,
    OS_STATUS == "Alive" ~ 0,
    TRUE ~ NA_real_
  ))

survival_data_beat <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
row.names(survival_data_beat) <- survival_data_beat$PATIENT_ID
survival_data_beat <- survival_data_beat[, -1]

survival_data_beat <- survival_data_beat[
  survival_data_beat$OS_MONTHS > 0 &
    survival_data_beat$ELN_2022_risk != "Intermediate",
]
survival_data_beat <- na.omit(survival_data_beat)

############################################################
## 3) ESAML: preprocess
############################################################

cat("Preparing ESAML...\n")
setwd(DIR_ESAML)

ESAML_meta <- read.csv("processed_Phenotype_ELN1.csv", header = TRUE)
srun       <- read.csv("SraRunTable.csv", header = TRUE)
GE_esaml   <- read.table("renormalized_separate_cpm_log2_ESAML_UQ_dedup.txt",
                         header = TRUE)

ESAML_meta_updated <- ESAML_meta %>%
  left_join(
    srun %>% dplyr::select(BioSample, Run),
    by = c("BioSample.Accession" = "BioSample")
  )

ESAML_meta_updated$Run <- gsub("^SRR", "ESAML", ESAML_meta_updated$Run)

GE_mat <- GE_esaml
rownames(GE_mat) <- GE_mat$Genes
GE_mat <- GE_mat[, setdiff(colnames(GE_mat), "Genes")]
rownames(GE_mat) <- make.unique(rownames(GE_mat))

GE_t <- as.data.frame(t(as.matrix(GE_mat)), stringsAsFactors = FALSE)
GE_t <- GE_t %>% rownames_to_column("Run")

meta_FA <- ESAML_meta_updated %>%
  dplyr::filter(ELN_2022_risk %in% c("Favorable", "Adverse")) %>%
  dplyr::distinct(Run, .keep_all = TRUE) %>%
  dplyr::select(Run, ELN_2022_risk)

GE_FA <- GE_t %>%
  dplyr::inner_join(meta_FA, by = "Run") %>%
  dplyr::relocate(Run, ELN_2022_risk)

meta_cols_esaml <- c("Run","ELN_2022_risk")
gene_cols_esaml <- setdiff(colnames(GE_FA), meta_cols_esaml)
GE_FA[gene_cols_esaml] <- lapply(GE_FA[gene_cols_esaml], function(x) suppressWarnings(as.numeric(x)))

esaml_make_binary <- function(x) {
  dplyr::case_when(
    x %in% c("Adverse", "Poor", "High")  ~ "Adverse",
    x %in% c("Favorable", "Good", "Low") ~ "Favorable",
    TRUE                                 ~ NA_character_
  )
}

esaml_df_raw <- GE_FA %>%
  dplyr::mutate(BinaryRisk = esaml_make_binary(ELN_2022_risk)) %>%
  dplyr::filter(!is.na(BinaryRisk))

esaml_df <- esaml_df_raw %>%
  dplyr::select(BinaryRisk, dplyr::all_of(gene_cols_esaml))

esaml_df$BinaryRisk <- factor(esaml_df$BinaryRisk,
                              levels = c("Adverse","Favorable"))

############################################################
## 4) GAML: preprocess
############################################################

cat("Preparing GAML...\n")
setwd(DIR_GAML)

gaml_ge <- read.table("renormalized_separate_cpm_log2_GAML_UQ_dedup.txt",
                      header = TRUE, row.names = 1)
meta_data <- read.csv("meta_data.csv", header = TRUE)

meta_data <- meta_data %>%
  filter(
    !grepl("xenograft|secondary|tAML", histological_type, ignore.case = TRUE),
    !histological_type %in% c(
      "Myeloproliferative Neoplasm",
      "mediastinal nonseminomatous germ cell tumor",
      "AML FAB M7: acute megakaryoblastic leukemia",
      "hematopoietic stem cell"
    )
  ) %>%
  mutate(histological_type = case_when(
    grepl("normal",    histological_type, ignore.case = TRUE) ~ "Normal",
    grepl("primary",   histological_type, ignore.case = TRUE) ~ "Primary Tumor",
    grepl("relapse",   histological_type, ignore.case = TRUE) ~ "Relapse",
    grepl("remission", histological_type, ignore.case = TRUE) ~ "Remission",
    grepl("MDS",       histological_type, ignore.case = TRUE) ~ "MDS",
    grepl("tumor",     histological_type, ignore.case = TRUE) ~ "Tumor",
    TRUE ~ histological_type
  ))

meta_data_ge <- meta_data %>%
  filter(Assay.Type == "RNA-Seq") %>%
  filter(!grepl("relapse", histological_type, ignore.case = TRUE)) %>%
  filter(histological_type %in% c("Normal", "Tumor"))

meta_data_ge$Run <- gsub("^SRR", "GAML", meta_data_ge$Run)

GE_gaml <- gaml_ge[, colnames(gaml_ge) %in% meta_data_ge$Run, drop = FALSE]

gaml_expr_t <- as.data.frame(t(GE_gaml))
gaml_expr_t$Run <- rownames(gaml_expr_t)

gaml_labels <- meta_data_ge %>%
  mutate(BinaryRisk = factor(
    ifelse(histological_type == "Normal", "Favorable", "Adverse"),
    levels = c("Adverse","Favorable")
  )) %>%
  dplyr::select(Run, BinaryRisk)

gaml_df_raw <- dplyr::inner_join(gaml_labels, gaml_expr_t, by = "Run")
rownames(gaml_df_raw) <- gaml_df_raw$Run

gaml_df <- gaml_df_raw %>%
  dplyr::select(BinaryRisk, dplyr::all_of(setdiff(colnames(gaml_df_raw), c("Run","BinaryRisk"))))

############################################################
## 5) Build panel-specific test data frames + validate
############################################################

make_test_df <- function(cohort_df, genes, cohort_type = c("BEAT","ESAML","GAML")) {
  cohort_type <- match.arg(cohort_type)
  
  if (cohort_type == "BEAT") {
    keep <- intersect(genes, colnames(cohort_df))
    df <- cohort_df[, c("ELN_2022_risk", keep), drop = FALSE]
    df$BinaryRisk <- ifelse(df$ELN_2022_risk == "Adverse", "Adverse","Favorable")
    df$BinaryRisk <- factor(df$BinaryRisk, levels = c("Adverse","Favorable"))
    df$ELN_2022_risk <- NULL
    df
  } else if (cohort_type == "ESAML") {
    keep <- intersect(genes, colnames(cohort_df))
    df <- cohort_df[, c("BinaryRisk", keep), drop = FALSE]
    df$BinaryRisk <- factor(df$BinaryRisk, levels = c("Adverse","Favorable"))
    df
  } else { # GAML
    keep <- intersect(genes, colnames(cohort_df))
    df <- cohort_df[, c("BinaryRisk", keep), drop = FALSE]
    df$BinaryRisk <- factor(df$BinaryRisk, levels = c("Adverse","Favorable"))
    df
  }
}

metrics_list <- list()
roc_BEAT   <- list()
roc_ESAML  <- list()
roc_GAML   <- list()

# ----- BEATAML -----
cat("\n=== VALIDATION: BEATAML2.0 ===\n")
for (nm in names(panels)) {
  fit        <- panels[[nm]]
  genes_panel <- fit$genes
  
  beat_test_df <- make_test_df(survival_data_beat, genes_panel, "BEAT")
  res <- validate_panel(fit, beat_test_df, cohort_name = paste0("BEATAML_", nm))
  
  print(res$cm)
  print(res$metrics)
  
  metrics_list[[paste0("BEATAML_", nm)]] <- res$metrics
  roc_BEAT[[nm]] <- res$roc
}

# ----- ESAML -----
cat("\n=== VALIDATION: ESAML ===\n")
for (nm in names(panels)) {
  fit        <- panels[[nm]]
  genes_panel <- fit$genes
  
  esaml_test_df <- make_test_df(esaml_df, genes_panel, "ESAML")
  res <- validate_panel(fit, esaml_test_df, cohort_name = paste0("ESAML_", nm))
  
  print(res$cm)
  print(res$metrics)
  
  metrics_list[[paste0("ESAML_", nm)]] <- res$metrics
  roc_ESAML[[nm]] <- res$roc
}

# ----- GAML -----
cat("\n=== VALIDATION: GAML ===\n")
for (nm in names(panels)) {
  fit        <- panels[[nm]]
  genes_panel <- fit$genes
  
  gaml_test_df <- make_test_df(gaml_df, genes_panel, "GAML")
  res <- validate_panel(fit, gaml_test_df, cohort_name = paste0("GAML_", nm))
  
  print(res$cm)
  print(res$metrics)
  
  metrics_list[[paste0("GAML_", nm)]] <- res$metrics
  roc_GAML[[nm]] <- res$roc
}

# Combine metrics and save
metrics_df <- dplyr::bind_rows(metrics_list)
write.csv(metrics_df,
          file = file.path(DIR_OUT, "SVM_external_validation_metrics_all_panels.csv"),
          row.names = FALSE)

cat("\nSaved external validation metrics to:\n",
    file.path(DIR_OUT, "SVM_external_validation_metrics_all_panels.csv"), "\n")

############################################################
## 6) ROC plots for each cohort (all 4 panels)
############################################################

panel_order <- c("known","novel","all","top")

# BEATAML ROC
plot_rocs(
  roc_list   = roc_BEAT[panel_order],
  name_list  = c("Known","Novel","All","Top gene list"),
  title      = "Validation on BEATAML2.0",
  outfile    = file.path(DIR_PLOTS, "ROC_Genes_BEATAML_external_from_TCGA_22.tiff")
)

# ESAML ROC
plot_rocs(
  roc_list   = roc_ESAML[panel_order],
  name_list  = c("Known","Novel","All","Top gene list"),
  title      = "Validation on ESAML",
  outfile    = file.path(DIR_PLOTS, "ROC_Genes_ESAML_external_from_TCGA_22.tiff")
)

# GAML ROC
plot_rocs(
  roc_list   = roc_GAML[panel_order],
  name_list  = c("Known","Novel","All","Top gene list"),
  title      = "Validation on GAML",
  outfile    = file.path(DIR_PLOTS, "ROC_Genes_GAML_external_from_TCGA_22.tiff")
)

cat("\nDone.\n")



