# Discovery of miRNA–RNA Biomarkers for Risk Stratification in Acute Myeloid Leukemia with Multi-Cohort Validation

This repository contains the **R scripts and analytical workflows** developed for our study investigating gene expression, microRNA (miRNA) expression, and miRNA–gene regulatory interactions for risk stratification in acute myeloid leukemia (AML).

The analyses incorporate multiple  AML cohorts, including **TCGA-LAML, BEATAML2.0, ESAML, and GAML**, and use the European LeukemiaNet 2022 (ELN-2022) risk classification framework.

---

## ✨ Overview
This study presents a multi-stage computational framework integrating **principal component analysis (PCA), survival modeling, support vector machine (SVM) classification, and miRNA–gene target interaction analysis** to identify and evaluate molecular biomarkers associated with AML risk stratification.

The analytical framework includes:

- Rule-based updating and harmonization of ELN-2017 risk annotations to ELN-2022.
- Clinical data characterization and visualization.
- PCA-based survival-associated biomarker discovery from gene and miRNA expression profiles.
- SVM-based feature prioritization and multi-cohort validation.
- Identification and evaluation of experimentally supported miRNA–gene regulatory interactions.
- Molecular risk score construction and assessment of additional prognostic value beyond ELN-2022 and clinical covariates.

---

## Analysis Workflow

The overall analytical workflow is illustrated below.

![Biomarker Discovery Workflow](Figures/Workflow.pdf)

The workflow summarizes the major stages of molecular biomarker discovery, feature prioritization, external validation, regulatory interaction analysis, and prognostic risk assessment.

---

## 📂 Repository Contents
The repository provides R scripts and analytical workflows supporting:

- **ELN-2022 Risk Classification** — Rule-based updating and harmonization of ELN-2017 risk annotations to ELN-2022.
- **Clinical Data Visualization** — Exploration and visualization of clinical characteristics and AML risk groups.
- **PCA-Based Survival Biomarker Discovery** — PCA-based analysis and survival-informed feature extraction from gene and miRNA expression profiles.
- **SVM-Based Feature Prioritization and Validation** — Gene- and miRNA-based classification models with multi-cohort validation.
- **miRNA–Gene Target Interaction Analysis** — Identification and evaluation of experimentally supported miRNA–gene regulatory interactions.
- **Molecular Risk Scoring** — Construction of molecular risk scores and evaluation of prognostic value beyond ELN-2022 and clinical covariates.

**Detailed instructions, required packages, and execution procedures are provided in the `R Scripts/README.md` file and the corresponding analysis directories.**
---

## 🔬 Significance
This framework demonstrates how **transcriptional regulatory profiles** can advance **risk-adapted therapy** in AML, paving the way for **precision biomarker discovery** and **improved patient stratification**.

---
## 🔬 Contact
tgu at versiti.org

---

## 📖 Citation
If you use this code or build upon this work, please cite our manuscript:

> *Discovery of miRNA–RNA Biomarkers for Risk Stratification in Acute Myeloid Leukemia with Multi-Cohort Validation*  
> Authors: [Dona Hasini Gammune, Doan Bui, Tongjun Gu]  
> [bioRxiv], 2025.  

([Preprint/DOI link will be added here upon publication.](https://www.biorxiv.org/content/10.1101/2025.11.26.690852v2.abstract))
