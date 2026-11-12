# miRNA–Gene Target Interaction and Validation in AML

This directory contains R scripts and supporting documentation for examining miRNA–gene target relationships in acute myeloid leukemia (AML). The workflow starts with experimentally supported interactions from **TarBase v9.0**, evaluates expression correlations in **TCGA-LAML**, and compares gene-only, miRNA-only, and combined-feature SVM classifiers in TCGA-LAML and an external **GAML** cohort.

## Workflow

| Step | File | Purpose |
| --- | --- | --- |
| 3.1 | `miRNA Target Pairs_Step3.1 TarBase_Identified_Pairs(1).txt` | Describes manual identification of experimentally validated miRNA–gene interactions using TarBase v9.0. |
| 3.2 | `miRNA Target Pairs_Step3.2_Correlation_Calculation(1).R` | Matches TCGA-LAML gene and miRNA samples and calculates Spearman correlations for **16 predefined pairs** among ELN-2022 Favorable/Adverse cases. |
| 3.3 | `miRNA Target Pairs_Step3.3_GAML_Validation_ROC(1).R` | Trains radial SVM models in TCGA-LAML and compares gene-only, miRNA-only, and combined panels with external GAML validation. |


## R requirements

Install the packages used by the scripts:

```r
install.packages(c("ggplot2", "dplyr", "pROC", "caret", "kernlab"))
```

## Running the analysis

1. Review the TarBase selection description in Step 3.1.
2. Update `data_dir` and `out_root` in the correlation script, then run:

   ```bash
   Rscript "miRNA Target Pairs_Step3.2_Correlation_Calculation.R"
   ```

3. Update `data_dir` and `plot_dir` in the classification script, then run:

   ```bash
   Rscript "miRNA Target Pairs_Step3.3_GAML_Validation_ROC.R"
   ```

## Outputs

- **Step 3.2:** TIFF scatterplots for each of the 16 predefined miRNA–gene pairs, with Spearman rho displayed; a console table of correlation coefficients and p-values, plus a count meeting `|rho| > 0.1` and `p < 0.05`. The script does **not** save this table as a separate file.
- **Step 3.3:** Console AUC summary and two TIFF ROC figures: `Fig5D. ROC_sig_TCGA_Pairs.tiff` (TCGA cross-validation) and `Fig5D. ROC_expression_GAML_pairs.tiff` (GAML external evaluation).

## Interpretation notes

- The TCGA classification task compares **ELN-2022 Favorable vs Adverse** cases.
- The GAML evaluation maps **Tumor → Adverse** and **Normal → Favorable** as binary proxy labels. **These are not GAML ELN-2022 risk categories**, so GAML ROC/AUC results should not be described as direct external validation of ELN-2022 risk classification.
- The supplied SVM script independently scales TCGA and GAML expression data, and also uses caret preprocessing. Preserve this behavior when reproducing the provided analysis, but consider preprocessing consistency when interpreting transfer performance.
- The scripts contain machine-specific absolute paths; adjust them for your environment before execution.

## Resource

TarBase v9.0: https://dianalab.e-ce.uth.gr/tarbasev9
