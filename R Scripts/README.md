# R Analysis Pipeline

This repository contains R scripts for the analysis of gene expression, miRNA expression, miRNA–gene target interactions, and molecular risk prediction in acute myeloid leukemia (AML). Analyses use TCGA-LAML, BEATAML2.0, ESAML, and GAML cohorts, as applicable, and incorporate ELN-2022 risk classification.

## Repository Structure

```text
R Scripts/
├── README.md
├── 01_ELN2022_Risk_Classification/
├── 02_Clinical_Data_Visualization/
├── 03_PCA_Based_Survival_Biomarker_Discovery/
├── 04_SVM_Based_Feature_Prioritization_and_Validation/
│   ├── Gene_Based/
│   └── miRNA_Based/
├── 05_miRNA_Gene_Target_Interaction_and_Validation/
└── 06_Risk_Scoring/
```

## Important: Create the `Data` Folder Before Running Scripts

**Create a folder named `Data` in the root directory of this repository and store all required input datasets in that folder.** The `Data` folder is not automatically created by the analysis scripts. Organize the data there before starting the workflow.


The filenames above are examples of inputs referenced by the analysis scripts; additional files may be required for particular steps. **Update each R script's `data_dir`, input filenames, and output paths to match your local repository location.** Some scripts currently contain computer-specific absolute paths, so they will not run unchanged on another computer.

For example, when running R from the repository root:

```r
data_dir <- "Data"
out_dir <- file.path("Output", "Analysis_Name")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
```

Input data should be curated and checked for consistent patient identifiers, expression feature names, and clinical labels. TCGA clinical and expression files were manually curated to accommodate ELN-2022 classification and checked through repeated and random verification.

## Analysis Workflow

### 01 — ELN-2022 Risk Classification

Derives or harmonizes AML risk categories using available cytogenetic and molecular information, including classification workflows for TCGA-LAML, BEATAML2.0, and ESAML.

### 02 — Clinical Data Visualization

Exploratory visualization of clinical characteristics, patient distributions, ELN-2022 risk groups, and survival-related variables.

### 03 — PCA-Based Survival Biomarker Discovery

Uses principal component analysis and survival modeling to identify survival-associated gene and miRNA features, including analyses across discovery cohorts.

### 04 — SVM-Based Feature Prioritization and Validation

Contains two analysis folders:

- **`Gene_Specific/`** — Compares selected gene features, trains SVM classifiers using TCGA-LAML, and evaluates performance in external cohorts including ESAML and GAML.
- **`miRNA_Specific/`** — Trains SVM classifiers using TCGA-LAML miRNA panels and evaluates performance in GAML.

Classification performance is assessed using ROC curves and area under the curve (AUC).

### 05 — miRNA–Gene Target Interaction and Validation

Identifies experimentally supported miRNA–gene interactions using TarBase, evaluates predefined interactions using Spearman correlation in matched TCGA-LAML samples, and compares gene-only, miRNA-only, and combined SVM classifiers using TCGA-LAML training and GAML validation.

### 06 — Risk Scoring

Calculates patient-level molecular risk scores. Patients are stratified into high- and low-risk groups using the median score. Visualizations compare molecular risk groups with ELN-2022 classifications and overall survival.

Additionally Cox models assess whether molecular risk scores or marker panels provide prognostic information beyond clinical covariates and ELN-2022, including AIC-based model comparisons.

## Running the Analyses

1. Clone or download this repository.
2. **Create the root-level `Data` folder and place all required input files inside it.**
3. Check input filenames and update file paths in the R scripts.
4. Install the R packages required by the scripts being run.
5. Run the numbered analysis folders in sequence, following each script's stated inputs and outputs.

Common packages include `survival`, `dplyr`, `ggplot2`, `caret`, `kernlab`, `pROC`, `ggalluvial`, and `gridExtra`. Additional packages may be needed for specific analyses.

## Interpretation Notes

- **GAML tumor/normal labels are not ELN-2022 risk categories.** Where scripts map GAML Tumor to “Adverse” and Normal to “Favorable,” this is a binary classification proxy, not an independent validation of ELN-2022 prognosis.
- Some external-validation scripts standardize the external cohort independently; check this preprocessing choice when interpreting or reusing the models.
- Risk-scoring scripts using supplied Cox coefficients calculate scores but do not necessarily refit the Cox model.
- Availability of molecular and clinical variables differs by cohort; not every analysis is performed in every dataset.

## Outputs

Depending on the analysis, scripts generate clinical figures, PCA plots, biomarker and correlation summaries, ROC/AUC figures, molecular risk visualizations, and Cox model comparison tables. Output paths are specified within individual scripts.
