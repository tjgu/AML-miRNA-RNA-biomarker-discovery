# Cox Regression Coefficients for Candidate Biomarkers

This document summarizes the Cox proportional hazards regression coefficients ($\beta$) and standard errors (SE) for the selected **miRNA** and **gene** biomarkers of final **miRNA:gene** pairs in TCGA-LAML cohort.  

The following coefficients can be used to compute patient-level risk scores. Patients with scores **$\geq$ 0.021** can be classified as having **high-risk AML**.

| Biomarker       | Coefficient (β) | SE          |
|-----------------|-----------------|-------------|
| hsa-miR-26a-5p  | -8.56 × 10⁻²    | 6.98 × 10⁻⁴ |
| hsa-miR-32-5p   |  7.52 × 10⁻²    | 5.26 × 10⁻³ |
| hsa-miR-3613-5p | -7.02 × 10⁻²    | 1.04 × 10⁻³ |
| hsa-miR-181a-3p | -1.12 × 10⁻²    | 2.95 × 10⁻⁴ |
| hsa-miR-942-5p  |  6.87 × 10⁻²    | 1.82 × 10⁻⁴ |
| hsa-miR-1260a   |  9.39 × 10⁻³    | 7.75 × 10⁻⁴ |
| MLEC            | -1.88 × 10⁻²    | 1.32 × 10⁻³ |
| FHL2            |  2.94 × 10⁻²    | 1.03 × 10⁻² |
| HMGA2           |  8.56 × 10⁻²    | 7.45 × 10⁻³ |
| MDH2            |  3.75 × 10⁻²    | 2.97 × 10⁻⁴ |
| APOE            | -8.31 × 10⁻²    | 8.52 × 10⁻⁴ |
| DEPDC7          | -4.63 × 10⁻²    | 2.46 × 10⁻³ |
| IRF8            |  7.52 × 10⁻²    | 5.94 × 10⁻⁴ |
| CCDC57          | -2.72 × 10⁻³    | 1.78 × 10⁻⁴ |

---

### Usage

- Risk score for patient *i* can be computed as:

```math
  \text{RiskScore}_i = \sum_{j}\beta_j \times x_{ij}
```
$$\left( \sum_{k=1}^n a_k b_k \right)^2 \leq \left( \sum_{k=1}^n a_k^2 \right) \left( \sum_{k=1}^n b_k^2 \right)$$

  where:
  - \(x_{ij}\) = normalized expression of biomarker \(j\) for patient \(i\)  
  - \(\beta_j\) = Cox regression coefficient for biomarker \(j\)  

- Patients with **Risk Score ≥ 0.021** are classified as **High-Risk AML**.  
- Patients with **Risk Score < 0.021** are classified as **Low-Risk AML**.  
