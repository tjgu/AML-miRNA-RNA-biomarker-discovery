# ELN-2022 Risk Classification for AML Cohorts

This repository contains R scripts for assigning European LeukemiaNet (ELN) 2022 risk categories to patients with acute myeloid leukemia (AML) in three cohorts: **TCGA-LAML**, **BEATAML2.0**, and **ESAML**.

The scripts use rule-based interpretation of available cytogenetic, fusion, and mutation annotations to derive an `ELN_2022_risk` column (**Favorable**, **Intermediate**, **Adverse**, or missing when a classification cannot be assigned). The implementation is based on the ELN-2022 recommendations (Döhner et al., 2022). Detailed cohort-specific preparation and classification procedures are described in the accompanying **Derivation of ELN2022** document.

## Scripts

| Script | Cohort | Expected input file | Main classification fields |
|---|---|---|---|
| `TCGA_ELN2022_classification.R` | TCGA-LAML | `TCGA_Clinical_update.csv` | `CYTOGENETICS`, `CYTOGENETIC_CODE_OTHER`, `Mutations` |
| `BEATAML_ELN2022_classification.R` | BEATAML2.0 | `data_clinical_patient_orderd_BAML_All.csv` | `karyotype`, `otherCytogenetics`, `consensusAMLFusions`, `variantSummary`, and mutation indicator columns |
| `ESAML_ELN2022_classification.R` | ESAML | `processed_Phenotype.csv` | `Cytogenetics`, `mutGenes` |

Prepare the input files in the formats expected by the scripts. The TCGA and BEATAML scripts include comments describing the preparation of their input files. Built-in default paths refer to the original working environment, so **explicit input and output paths are recommended**.

## How to run

Install the required R packages:

```r
install.packages(c("dplyr", "stringr", "readr"))
```

Run each script from a terminal with the prepared input CSV and desired output CSV:

**TCGA-LAML**

```bash
Rscript TCGA_ELN2022_classification.R TCGA_Clinical_update.csv TCGA_clinical_updated_ELN2022.csv
```

**BEATAML2.0**

```bash
Rscript BEATAML_ELN2022_classification.R data_clinical_patient_orderd_BAML_All.csv BEATAML_clinical_updated_ELN2022.csv
```

**ESAML**

```bash
Rscript ESAML_ELN2022_classification.R processed_Phenotype.csv ESAML_clinical_updated_ELN2022.csv
```

Each script writes a CSV with the original data and an `ELN_2022_risk` column. Check the console for missing-column or input-format errors.

## Detailed methodology

The accompanying [Derivation of ELN2022](<Derivation%20of%20ELN2022.docx>) document provides a detailed description of **how the ELN-2022 classifications were derived** for TCGA-LAML, BEATAML2.0, and ESAML. It covers cohort-specific data preparation, cytogenetic and molecular annotations, classification rules, and manual review considerations. Read this document alongside the R scripts to understand the workflow and verify the resulting classifications.

## Important: manual verification required

**Do not treat the automatically generated risk categories as fully validated.** These scripts use pattern matching on **character/string-formatted** cytogenetic and molecular annotations. Variations in spelling, punctuation, ISCN notation, missing or ambiguous mutation descriptions, and complex or co-occurring abnormalities can lead to incorrect or missing assignments.

After running the scripts, **manually verify risk assignments against the original patient-level records and the ELN-2022 guidelines**. In particular:

- Review complex or monosomal karyotypes, FLT3-ITD status, CEBPA mutation subtype, KMT2A rearrangements, and conflicting abnormalities.
- Check a random sample of classifications **and** all ambiguous, missing, or unexpected assignments.
- Correct confirmed errors before using the classifications in downstream analyses.
- Remember that detecting a gene name in a text field does not necessarily establish the precise mutation subtype required by ELN-2022.

These scripts are intended to support **research data curation**, not to replace expert clinical or molecular interpretation or guide patient care.

## Reference

Döhner H, Wei AH, Appelbaum FR, et al. Diagnosis and management of AML in adults: 2022 recommendations from an international expert panel on behalf of the European LeukemiaNet. *Blood*. 2022;140(12):1345–1377. https://doi.org/10.1182/blood.2022016867
