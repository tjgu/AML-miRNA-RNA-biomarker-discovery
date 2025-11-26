# Cox Regression Coefficients for Candidate Biomarkers

This document summarizes the Cox proportional hazards regression coefficients (β) and standard errors (SE) for the selected **miRNA** and **gene** biomarkers in TCGA-LAML.  

The following coefficients can be used to compute patient-level risk scores. Patients with scores **≥ 0.021** can be classified as having **high-risk AML**.

| **Biomarker**   | **Beta**          | **SE**            |
|-----------------|-------------------|-------------------|
| miR-1260a       | −5.36 × 10⁻²      | 6.55 × 10⁻³       |
| miR-181a-3p     | 5.85 × 10⁻¹       | 5.28 × 10⁻³       |
| miR-26a-5p      | −6.36 × 10⁻²      | 9.52 × 10⁻³       |
| miR-32-5p       | −1.83 × 10⁻²      | 2.76 × 10⁻³       |
| miR-3613-5p     | −3.79 × 10⁻²      | 1.85 × 10⁻³       |
| miR-942-5p      | 7.00 × 10⁻²       | 2.54 × 10⁻³       |
| MLEC            | −2.95 × 10⁻²      | 1.23 × 10⁻³       |
| FHL2            | 2.97 × 10⁻¹       | 4.78 × 10⁻³       |
| HMGA2           | 1.33 × 10⁻²       | 4.12 × 10⁻³       |
| MDH2            | 3.63 × 10⁻²       | 1.80 × 10⁻³       |
| APOE            | −1.02 × 10⁻²      | 6.14 × 10⁻⁴       |
| DEPDC7          | −5.23 × 10⁻²      | 1.37 × 10⁻²       |
| IRF8            | 7.35 × 10⁻³       | 1.43 × 10⁻⁴       |
| CCDC57          | −2.03 × 10⁻³      | 1.58 × 10⁻⁴       |


---

### Usage

- Risk score for patient *i* can be computed as:  

  \[
  \text{Risk Score}_i = \sum_j (\beta_j \times x_{ij})
  \]

  where \( x_{ij} \) is the normalized expression of biomarker \( j \) for patient \( i \), and \( \beta_j \) is the coefficient above.  

- Patients with **Risk Score ≥ 0.021** are classified as **High-Risk AML**.  
- Patients with **Risk Score < 0.021** are classified as **Low-Risk AML**.  
