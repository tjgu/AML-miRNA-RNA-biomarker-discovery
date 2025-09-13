# Discovery of Epitranscriptomic Risk-Specific Biomarkers in Acute Myeloid Leukemia

This repository contains the **analysis R scripts and workflows** used in our study of multi-omic integration for **precision risk stratification** in Acute Myeloid Leukemia (AML).

---

## ✨ Overview
In this work, we developed a **robust ensemble framework** that integrates **gene expression** and **microRNA (miRNA) expression** across three large, independent AML cohorts.

Using **survival-informed principal component analysis** coupled with **support vector machine (SVM) classifiers**, we identified:

- **19-gene panel**  
  - Includes established oncogenes (*HMGA2*, *TAL1*)  
  - Includes novel candidates (*MLEC*, *NAGLU*)

- **16-miRNA panel**  
  - Includes established tumore processors (*hsa-miR-26a-5p*, *hsa-miR-335-5p*)
  - Includes novel candidates (*hsa-miR-3613-5p*, "hsa-miR-197-3p")
  - Demonstrated strong predictive power

- **10 biologically coherent miRNA–gene regulatory pairs**  
  - Further improved patient stratification performance

- **Integrated miRNA:target models achieved the highest performance**  
  - **AUC = 0.933**, outperforming single-omic models  
  - Underscored the complementary roles of **oncogenic mRNAs** and **tumor-suppressive miRNAs**

- **Results were validated across multiple AML cohorts**
  - highlighting reproducibility and clinical relevance

---

## 📂 Repository Contents
The provided code supports:
- Data preprocessing
- Ensemble analysis framework
- Survival-informed feature extraction
- Multi-cohort validation through SVM models

---

## 🔬 Significance
This framework demonstrates how **multi-epitranscriptomic profiling** can advance **risk-adapted therapy** in AML, paving the way for **precision biomarker discovery** and **improved patient stratification**.

---

## 📖 Citation
If you use this code, please cite our manuscript:

> *Discovery of Epitranscriptomic Risk-Specific Biomarkers in Acute Myeloid Leukemia Through Ensemble Analysis and Multi-Omics Integration across Multiple Cohorts*  
> Authors: [Dona Hasini Gammune, Doan Bui, Tongjun Gu]  
> [Journal/Preprint], Year.  

(Preprint/DOI link will be added here upon publication.)
