##AML Epitranscriptomic Biomarkers — R Script Collection

This repository contains R scripts for comprehensive integrative analysis of **gene expression**, **miRNA expression**, **miRNA:gene regulatory interactions**, and **ELN-2022** AML risk classification across multiple cohorts (TCGA-LAML, BEATAML2.0, ESAML, and GAML).

The analyses include:

ELN-2022 risk classification (from raw cytogenetic & mutation patterns)

Survival-based PCA (gene and miRNA)

SVM-based molecular classification models

Validated miRNA–gene interaction filtering (TarBase + correlation)

Cox proportional hazards modeling

Molecular risk score generation & comparisons with ELN-2022

Cross-cohort validation, including BEATAML2.0, ESAML, and GAML

📁 Repository Structure

├── ELN_2022/
│   ├── BEATAML_ELN2022_classification.R
│   ├── Derivation of ELN2022
│   ├── ESAML_ELN2022_classification.R
│   └── TCGA_ELN2022_classification.R
│
├── Gene_Expression/
│   ├── BEATAML2.0/
│   │   ├── Clinical_EDA/
│   │   │   ├── beataml_clinical_eda_survival.R
│   │   │   └── beataml_pca_by_demographics.R
│   │   └── Survival_Based_PCA_Analysis/
│   │       └── beataml_pca_survival_analysis.R
│   │
│   └── TCGA-LAML/
│       ├── Clinical_EDA/
│       │   └── tcga_clinical_eda_survival.R
│       └── Survival_Based_PCA_Analysis/
│           └── tcga_pca_survival_analysis.R
│
├── miRNA_Expression/
│   ├── Cohort Comparison/
│   │   ├── gaml_svm_classification.R
│   │   └── tcga_svm_classification.R
│   │
│   ├── GAML/
│   │   ├── Descriptive/
│   │   │   └── gaml_histology_eda.R
│   │   └── Wilcoxon/
│   │       ├── gaml_pca_all_vs_sig_mirna.R
│   │       └── gaml_wilcoxon_sign_rank_test.R
│   │
│   └── TCGA-LAML/
│       ├── Clinical_EDA/
│       │   └── tcga_pca_by_demographics.R
│       └── Survival_Based_PCA_Analysis/
│           └── tcga_pca_survival_analysis.R
│
├── Integration/
│   ├── svm_mirna-gene_pairs.R
│   ├── tcga_correlation_analysis_mirna-gene_pairs.R
│   └── tcga_cox_risk_model.R
│
├── Risk_Prediction/
│   └── added_prognostic_value_beyond_ELN2022.R
│
├── Validation/
│   ├── svm_validation_gene.R
│   └── svm_validation_miRNA.R
│
└── README.md

📌 Folder-Level Descriptions
🔵 1. ELN_2022/

Scripts for deriving ELN-2022 AML risk classification using cytogenetic abnormalities and molecular markers.
Includes ELN-2022 classification pipelines for:

TCGA-LAML

BEATAML2.0

ESAML

A reference script showing the full derivation of ELN-2022 rules

🧬 2. Gene Expression Analysis
TCGA-LAML

Survival PCA: Identifies survival-associated axes of transcriptional variation.

Clinical EDA: Demographic analysis, OS distribution, Kaplan–Meier plotting.

BEATAML2.0

Scripts parallel the TCGA workflows to allow cross-cohort validation of gene-level patterns.
Used to evaluate consistency of survival-related PCs and clinical associations.

🧬 3. miRNA Expression Analysis
TCGA-LAML

Survival-based PCA

PCA stratified by demographic variables

GAML Cohort

Wilcoxon Rank-Sum differential expression (Tumor vs Normal)

PCA using all vs significant miRNAs

Histology-based exploratory analysis

Cohort Comparison (Cross-Cohort Validation)

SVM classification scripts for:

TCGA miRNA panels

GAML miRNA panels
Used to confirm robustness of miRNA signatures across independent cohorts.

🔗 4. Integration (miRNA–Gene Regulatory Modeling)

Scripts that integrate matched miRNA + gene expression through validated interactions:

svm_mirna-gene_pairs.R
Builds SVM classifiers using final filtered miRNA–gene regulatory pairs.

tcga_correlation_analysis_mirna-gene_pairs.R
Calculates correlations between experimentally validated miRNA–gene pairs
(TarBase → correlation filtering → final regulatory set).

tcga_cox_risk_model.R
Constructs a Cox molecular risk score using combined gene + miRNA biomarkers.
Computes CV betas, risk score distribution, median splits, KM curves.

🔁 Cross-cohort validation
Gene Expression Models:
Validated from TCGA-LAML → BEATAML2.0 → ESAML → GAML (when data are available for the modality).

miRNA Models:
Validated from TCGA-LAML → GAML, since GAML provides the tumor/normal miRNA expression needed for cross-cohort evaluation.

Integrated miRNA:Gene Pair Models:
Validated from TCGA-LAML → GAML, ensuring regulatory pair signatures generalize across independent datasets.

📈 5. Risk Prediction (Cox Models + AIC Comparisons)

added_prognostic_value_beyond_ELN2022.R implements all survival models used in the manuscript:

Model 1 — Clinical predictors + ELN-2022

Model 2 — Clinical predictors + ELN-2022 + Molecular Risk Score

Model 3A — ELN-based categorical classification

Model 3B — Molecular Risk Group (High/Low)

Model 4A/4B — miRNA+gene panels with/without ELN

Model 5A/5B — Gene-only panels with/without ELN

Includes:
✔ AIC computation
✔ Model comparison
✔ Assessment of added prognostic value beyond ELN-2022

🧪 6. Validation (Cross-Cohort Consistency)

Scripts used to validate predictive performance across cohorts:

svm_validation_gene.R

svm_validation_miRNA.R

Validation covers each modality independently:

Gene-only models

miRNA-only models

Integrated miRNA:gene pair models

Ensures robustness across TCGA, BEATAML2.0, ESAML, and GAML.

📦 Dependencies

Install all required packages:

install.packages(c(
  "survival","survminer","ggplot2","dplyr","tidyr","glmnet",
  "ggpubr","pheatmap","gridExtra","e1071","pROC",
  "reshape2","patchwork","plotROC","paletteer",
  "VennDiagram","eulerr"
))

📘 Notes

All scripts assume cohort files follow standardized naming conventions
(TCGA, BEATAML2.0, ESAML, GAML).

Risk score scripts generate:

β-coefficient tables (CV averaged & full model)

Median/IQR thresholds

Predicted risk groups

Violin plots, PCAs, and KM curves

SVM scripts save predicted probabilities, confusion matrices, ROC curves, and metrics across datasets.
