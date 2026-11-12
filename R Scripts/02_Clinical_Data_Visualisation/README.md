# AML Clinical Data Visualization

This repository contains R scripts for visualizing clinical characteristics and overall survival in the **TCGA-LAML** and **BEATAML2.0** acute myeloid leukemia (AML) cohorts. The analyses summarize ELN-2022 risk groups, age, sex, and ethnicity/race, using bar plots, boxplots, and Kaplan–Meier survival curves.

## Scripts

| Script | Cohort | Clinical input |
|---|---|---|
| `Clinical Data Visualization - TCGA-LAML.R` | TCGA-LAML | `TCGA_clinical_updated_ELN2022.csv` |
| `Clinical Data Visualization - BEATAML2.0.R` | BEATAML2.0 | `BEATAML_clinical_updated_ELN2022.csv` |

The BEATAML2.0 script additionally reads `renormalized_separate_cpm_BEATAML_UQ.txt` (gene expression data).

## Analyses

- **TCGA-LAML:** Overall survival and age by ELN-2022 risk group; Kaplan–Meier survival by ELN risk, age category, and sex; and ethnicity/race-related survival visualizations. The script saves manuscript-oriented TIFF figures (Figure 1A–1D and Supplementary Figure 2B–2C).
- **BEATAML2.0:** Bar plots of ELN risk and demographic distributions; boxplots of age and overall survival across clinical groups; and Kaplan–Meier curves by ELN risk, age, sex, and ethnicity. Plots are generated in the R session.

## Requirements

Install the packages used by the scripts:

```r
install.packages(c(
  "readxl", "dplyr", "ggplot2", "gridExtra", "tidyr",
  "survival", "survminer", "ggpubr", "paletteer",
  "pheatmap", "glmnet", "eulerr", "VennDiagram"
))
```

## How to Run

1. Prepare the clinical CSV files with the expected column names, including `ELN_2022_risk`, `OS_MONTHS`, and `OS_STATUS`. The two cohorts use different names for some demographic variables; consult the scripts.
2. **Edit the hard-coded paths before running.** TCGA-LAML uses `data_dir <- "/Data"` and `out_dir <- "/Output/Clinical-Data-Visualization_Figure1"`; BEATAML2.0 uses `setwd("/Data")`. Point these to your own folders.
3. Run the scripts in R or from a terminal:

```bash
Rscript "Clinical Data Visualization - TCGA-LAML.R"
Rscript "Clinical Data Visualization - BEATAML2.0.R"
```

TCGA-LAML saves TIFF files in the specified output directory. The BEATAML2.0 script creates plots interactively; save them separately if files are needed.

## Important Notes

- **Check clinical data manually** before interpreting figures. In particular, verify ELN-2022 risk labels, survival times, event coding (`OS_STATUS`), and missing or inconsistent demographic values.
- The scripts contain cohort-specific filtering and recoding rules. For example, the BEATAML2.0 script merges some intermediate-like ELN labels into `Intermediate` and excludes specified missing/non-AML categories. Review these decisions for your dataset.
- The TCGA-LAML script recodes survival status into a binary event indicator. Confirm that the source file uses the assumed coding before running survival analyses.
- These scripts are for research visualization and exploratory analysis, not clinical decision-making.

## ELN-2022 Reference

Döhner H, Wei AH, Appelbaum FR, et al. Diagnosis and management of AML in adults: 2022 recommendations from an international expert panel on behalf of the European LeukemiaNet. *Blood*. 2022;140(12):1345–1377. https://doi.org/10.1182/blood.2022016867
