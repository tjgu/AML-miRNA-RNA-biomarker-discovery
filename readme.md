# Discovery of miRNA–RNA Biomarkers for Risk Stratification in Acute Myeloid Leukemia with Multi-Cohort Validation

This repository contains the **analysis R scripts and workflows** used in our study of multi-omic integration for **precision risk stratification** in Acute Myeloid Leukemia (AML).

---

## ✨ Overview
In this work, we developed a **robust ensemble framework** that models genome-wide **gene expression** and **microRNA (miRNA) expression** profiles separately, followed by an integrative analysis of miRNA–target pairs across multiple large, independent AML cohorts.

Using **PCA-based survival analysis framework** coupled with **support vector machine (SVM) classifiers validation**, we identified:

- **19-gene panel**  
  - Includes established oncogenes (*HMGA2*, *TAL1*)  
  - Includes novel candidates (*MLEC*, *NAGLU*)

- **16-miRNA panel**  
  - Includes established tumore processors (*hsa-miR-26a-5p*, *hsa-miR-7b-3p*)
  - Includes novel candidates (*hsa-miR-3613-5p*, "hsa-miR-942-5p")
  - Demonstrated strong predictive power

- **10 biologically coherent miRNA–gene regulatory pairs**  
  - Further improved patient stratification performance

- **Integrated miRNA:target models achieved high performance**  
  - **AUC = 0.923**, outperforming single-omic models  
  - Underscored the complementary roles of **oncogenic mRNAs** and **tumor-suppressive miRNAs**

- **Results were validated across multiple AML cohorts**
  - highlighting reproducibility and clinical relevance

- **Cox regression–based risk score for AML patient stratification**  
  - Model comparison demonstrated that our risk score provides superior prognostic value compared with ELN

- **A reproducible rule-based approach for updating publicly available ELN-2017 annotations to ELN-2022**   

---

## 📂 Repository Contents
The provided code supports:
- Data preprocessing
- PCA-based ensemble analysis framework
- Survival-informed feature extraction
- Multi-cohort validation through SVM models
- Rule-based method for updating ELN 2017 to ELN 2022

---

## 🔬 Significance
This framework demonstrates how **transcriptional regulatory profiles** can advance **risk-adapted therapy** in AML, paving the way for **precision biomarker discovery** and **improved patient stratification**.

---
## 🔬 Contact
tgu at versiti.org

---

## 📖 Citation
If you use this code, please cite our manuscript:

> *Discovery of miRNA–RNA Biomarkers for Risk Stratification in Acute Myeloid Leukemia with Multi-Cohort Validation*  
> Authors: [Dona Hasini Gammune, Doan Bui, Tongjun Gu]  
> [bioRxiv], 2025.  

([Preprint/DOI link will be added here upon publication.](https://www.biorxiv.org/content/10.1101/2025.11.26.690852v2.abstract))
