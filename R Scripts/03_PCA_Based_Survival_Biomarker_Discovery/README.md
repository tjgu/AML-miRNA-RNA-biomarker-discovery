# PCA-Based Discovery of Survival-Associated Genes and miRNAs in TCGA-LAML

This directory contains R scripts for PCA-based discovery of survival-associated gene and miRNA features in the **TCGA-LAML** cohort. The analyses combine principal component analysis (PCA) with Cox proportional hazards regression adjusted for age category and sex, followed by feature selection based on absolute PCA loadings.

The scripts represent the **initial discovery stage** of the gene-specific and miRNA-specific workflows. 

## Scripts

| Script | Analysis | Input files |
|---|---|---|
| `Gene Specific_Step1_TCGA_GE_PCA_Discovery(1).R` | PCA, survival-associated PC identification, and candidate gene selection | `renormalized_separate_cpm_gt1_TCGA_UQ.txt`, `data_clinical_patient_ordered.csv` |
| `miRNA Specific_Step1_TCGA_miRNA_Expression_PCA_Discovery(1).R` | PCA, survival-associated PC identification, and candidate miRNA selection | `miRNA_cpm_gt1_TCGA.txt`, `TCGA_clinical_updated_ELN2022.csv` |

## Workflow

1. Match expression sample identifiers to TCGA patient IDs and merge with clinical survival information.
2. Perform scaled PCA on gene or miRNA expression data.
3. Fit Cox models using principal components, adjusting for covariates.
4. Identify significant PCs using false discovery rate (FDR)-adjusted p-values.
5. Select features with the largest absolute loadings from significant PCs.
6. Repeat PCA and survival analysis within risk groups and combine unique candidates.

## Requirements

Install the R packages used by the scripts:

```r
install.packages(c("survival", "dplyr", "ggplot2", "gridExtra"))
```

## How to run

Update the `setwd()`, `base_dir`, `data_dir`, and `out_dir` paths in the scripts to match your local environment, and place the required input files in the configured data directory. Then run:

```bash
Rscript "Gene Specific_Step1_TCGA_GE_PCA_Discovery(1).R"
Rscript "miRNA Specific_Step1_TCGA_miRNA_Expression_PCA_Discovery(1).R"
```

The scripts print significant PC and selected-feature information to the console. The gene script displays a scree plot interactively; the miRNA script additionally saves scree, PCA comparison, and cumulative-loading plots as TIFF files to its configured output directory. Neither script currently writes the final selected-feature list to a file automatically.

## Important notes

- Input expression matrices must have the orientation and sample identifiers expected by each script. Check successful patient-ID matching before analysis.
- PCA with `scale. = TRUE` requires nonconstant, finite feature columns. Missing values or zero-variance features can cause errors; check the expression matrices before running.
- Verify the survival event coding, survival time units, clinical covariates, and risk-group labels against the source data.

