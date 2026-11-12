# Cox-Based Multi-Omics Risk Score and Survival Visualization in AML

This directory contains the R workflow for calculating a patient-level risk score from selected **miRNA and gene expression biomarkers** in TCGA-LAML, and comparing the resulting risk groups with **ELN-2022** classification and overall survival.

## Script

`miRNA Target Pairs_Step4_Risk_Score.R` — Computes a weighted risk score, divides patients into high- and low-risk groups at the median, and produces a Sankey diagram and survival-time boxplots.


## Method

For each patient, expression is transformed as `log2(CPM + 1)` and the risk score is calculated as:

`Risk score = sum(beta_i * log2(expression_i + 1))`

Patients with scores **above** the cohort median are assigned **High** risk; all others are assigned **Low** risk. The resulting classification is compared with ELN-2022 Favorable, Intermediate, and Adverse groups.

## Outputs

The script saves two 300-dpi TIFF figures to its configured output directory:

- `Fig6A. Sankey_ELN_vs_risk.tiff` — ELN-2022 versus model-derived risk groups.
- `Fig6B. Survival_boxplots.tiff` — Overall survival time by ELN-2022 category and model-derived risk group.

## Requirements and execution

R packages: `dplyr`, `ggplot2`, `ggalluvial`, and `gridExtra`.

1. Update `data_dir` and `out_dir` to match your local folders.
2. Place the combined expression file in `data_dir`.
3. Run:

```bash
Rscript "miRNA Target Pairs_Step4_Risk_Score(1).R"
```

## Interpretation notes

- The high/low classification is **relative to the median score of the analyzed cohort**, not a clinically established cutoff.
- The boxplots display observed survival times; they do not account for censoring in the way a Kaplan–Meier or Cox survival analysis would.
- Verify expression units, column names, and clinical coding before running the analysis.
