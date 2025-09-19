# AML Epitranscriptomic Biomarkers (R Scripts)

This repository contains R scripts used for integrative analyses of **gene expression** and **miRNA expression** in Acute Myeloid Leukemia (AML) across multiple cohorts (**TCGA-LAML**, **BEATAML2.0**, and **GAML**).  
The scripts cover **exploratory data analysis (EDA)**, **survival-informed PCA**, **SVM-based classification**, and **miRNA:gene integration**.

---

## 📂 Repository Structure

```plaintext
AML_Epitranscriptomic_Biomarkers/
│
├── Gene_Expression/
│   ├── TCGA-LAML/
│   │   ├── Survival_Based_PCA_Analysis/
│   │   │   └── tcga_pca_survival_analysis.R
│   │   └── Clinical_EDA/
│   │       ├── tcga_pca_by_demographics.R
│   │       └── tcga_clinical_eda_survival.R
│   │
│   ├── BEATAML2.0/
│   │   ├── Survival_Based_PCA_Analysis/
│   │   │   └── beataml_pca_survival_analysis.R
│   │   └── Clinical_EDA/
│   │       ├── beataml_clinical_eda_survival.R
│   │       └── beataml_pca_by_demographics.R
│   │
│   └── Cohort_Comparison/
│       ├── tcga_svm_classification.R
│       └── beataml_svm_classification.R
│
├── miRNA_Expression/
│   ├── TCGA-LAML/
│   │   ├── Survival_Based_PCA_Analysis/
│   │   │   └── tcga_pca_survival_analysis.R
│   │   └── Clinical_EDA/
│   │       └── tcga_pca_by_demographics.R
│   │
│   ├── GAML/
│   │   ├── Wilcoxon/
│   │   │   ├── gaml_wilcoxon_sign_rank_test.R
│   │   │   └── gaml_pca_all_vs_sig_mirna.R
│   │   └── Descriptive/
│   │       └── gaml_histology_eda.R
│   │
│   └── Cohort_Comparison/
│       ├── gaml_svm_classification.R
│       └── tcga_svm_classification.R
│
└── Integration/
    ├── svm_mirna-gene_pairs.R
    └── tcga_correlation_analysis_mirna-gene_pairs.R
    └── tcga_cox_risk_model.R

```
---
## 📑 Script Descriptions

### 🧬 Gene Expression
- **TCGA-LAML/**
  - `Survival_Based_PCA_Analysis/tcga_pca_survival_analysis.R` – PCA guided by survival outcomes.  
  - `Clinical_EDA/tcga_pca_by_demographics.R` – PCA stratified by demographics.  
  - `Clinical_EDA/tcga_clinical_eda_survival.R` – Clinical exploratory analysis and survival plots.  

- **BEATAML2.0/**
  - `Survival_Based_PCA_Analysis/beataml_pca_survival_analysis.R` – Survival-informed PCA for BEATAML.  
  - `Clinical_EDA/beataml_clinical_eda_survival.R` – Kaplan–Meier survival analysis.  
  - `Clinical_EDA/beataml_pca_by_demographics.R` – Demographic-based PCA plots.  

- **Cohort Comparison/**
  - `tcga_svm_classification.R` – TCGA-LAML SVM classification models.  
  - `beataml_svm_classification.R` – BEATAML SVM classification models.  

### 🧬 miRNA Expression
- **TCGA-LAML/**
  - `Survival_Based_PCA_Analysis/tcga_pca_survival_analysis.R` – Survival-informed PCA for TCGA miRNAs.  
  - `Clinical_EDA/tcga_pca_by_demographics.R` – Demographic PCA analysis for TCGA miRNAs.  

- **GAML/**
  - `Wilcoxon/gaml_wilcoxon_sign_rank_test.R` – Wilcoxon rank-sum test for differential miRNA expression.  
  - `Wilcoxon/gaml_pca_all_vs_sig_mirna.R` – PCA of all vs significant miRNAs.  
  - `Descriptive/gaml_histology_eda.R` – Descriptive statistics and histology-based EDA.  

- **Cohort Comparison/**
  - `gaml_svm_classification.R` – SVM classification for GAML.  
  - `tcga_svm_classification.R` – SVM classification for TCGA miRNAs.  

### 🧬 Integration
- **svm_mirna-gene_pairs.R** – SVM classification models using paired miRNA and gene expression data.  
- **tcga_correlation_analysis_mirna-gene_pairs.R** – Correlation analysis between miRNAs and their target genes in TCGA-LAML.
- **tcga_cox_risk_model.R** – Cox proportional hazards modeling integrating gene and miRNA features in TCGA-LAML to derive risk scores, compute median/IQR thresholds, and visualize distributions across ELN categories.

---

## 🛠 Dependencies

All scripts are written in **R** and rely on the following packages:

- `survival`
- `survminer`
- `ggplot2`
- `dplyr`
- `tidyr`
- `glmnet`
- `ggpubr`
- `pheatmap`
- `gridExtra`

Make sure to install them before running:

```r
install.packages(c(
  "survival", "survminer", "ggplot2", "dplyr", "tidyr",
  "glmnet", "ggpubr", "pheatmap", "gridExtra"
))
