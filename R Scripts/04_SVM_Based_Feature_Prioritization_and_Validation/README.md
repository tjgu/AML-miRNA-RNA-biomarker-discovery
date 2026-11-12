# SVM-Based Feature Prioritization and External Validation in AML

This repository contains R scripts for evaluating gene-expression and miRNA biomarker panels in acute myeloid leukemia (AML). Radial support vector machine (SVM) classifiers are trained using TCGA-LAML data, with performance assessed through cross-validation and external cohorts.

## Repository structure

```text
AML-SVM-Feature-Prioritization-and-Validation/
├── README.md
├── Gene_Specific/
│   ├── Gene Specific_Step2.1_BEATAML_and_TCGA_Genes_Comparison.R
│   ├── Gene Specific_Step2.2_TCGA_Discovery_Training_ROC.R
│   ├── Gene Specific_Step2.3.1_ESAML_Validation_ROC.R
│   └── Gene Specific_Step2.3.2_GAML_Validation_ROC.R
└── miRNA_Specific/
    └── miRNA Specific_Step2_TCGA_Discovery_and_GAML_Validation.R
```

## Analysis workflow

### Gene-based analysis

| Step | Script | Purpose |
| --- | --- | --- |
| 2.1 | `Gene Specific_Step2.1_BEATAML_and_TCGA_Genes_Comparison.R` | Discover survival-associated genes in BEATAML2.0 using PCA and covariate-adjusted Cox regression, and compare with TCGA-LAML candidates to identify genes with common HR patterns. |
| 2.2 | `Gene Specific_Step2.2_TCGA_Discovery_Training_ROC.R` | Train radial SVMs on TCGA-LAML for known, novel, and selected top-gene panels; evaluate 5-fold cross-validation ROC/AUC. |
| 2.3.1 | `Gene Specific_Step2.3.1_ESAML_Validation_ROC.R` | Train on TCGA-LAML and evaluate gene-panel classifiers in ESAML. |
| 2.3.2 | `Gene Specific_Step2.3.2_GAML_Validation_ROC.R` | Train on TCGA-LAML and evaluate gene-panel classifiers in GAML. |

### miRNA-based analysis

| Script | Purpose |
| --- | --- |
| `miRNA Specific_Step2_TCGA_Discovery_and_GAML_Validation.R` | Compare known, novel, and selected top-miRNA panels using TCGA-LAML 5-fold cross-validation and GAML external validation; generate ROC curves and AUC summaries. |


## Requirements and execution

Install the required R packages:

```r
install.packages(c("survival", "dplyr", "ggplot2", "pROC", "caret", "kernlab"))
```

1. Update `data_dir`, `base_dir`, `plot_dir`, `out_file`, or `setwd()` paths to match your local directory structure. The supplied scripts contain machine-specific or absolute paths.
2. Prepare the input data and ensure output directories exist where required.
3. Run the gene-based scripts in step order; the miRNA-based script can be run separately.

For example:

```bash
Rscript "Gene_Based/Gene Specific_Step2.2_TCGA_Discovery_Training_ROC.R"
Rscript "miRNA_Based/miRNA Specific_Step2_TCGA_Discovery_and_GAML_Validation.R"
```

## Outputs

- ROC plots (`.tiff`) and AUC values for known, novel, and top-feature panels.
- Gene-based TCGA training also saves an RDS object with trained models/predictions and a CSV AUC summary.

## Important notes

- **GAML labels are histology-based**, not actual ELN-2022 categories: Tumor/non-Normal is mapped to “Adverse,” and Normal to “Favorable” for the classification comparison. GAML ROC results should not be described as external validation of ELN-2022 risk prediction.
- ESAML is used for gene-based external validation; the supplied miRNA script validates only in GAML.
- The external validation scripts independently scale cohorts, following their implemented workflow. Review preprocessing carefully when interpreting transfer performance.
- Although the same random seed is used, the SVM model involves cross-validation and hyperparameter optimization, and differences in R package versions, numerical libraries, and  random-number handling can lead to small variations in the fitted model and predicted probabilities. 
