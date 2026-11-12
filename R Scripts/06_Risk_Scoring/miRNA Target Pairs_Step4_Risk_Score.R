# ==========================================================================
# MIRNA–GENE TARGET PAIRS | COX RISK SCORE AND SURVIVAL VISUALIZATION
# ==========================================================================
# Description:
# Calculate patient-level risk scores from 18 predefined Cox regression
# coefficients and log2(CPM + 1) TCGA-LAML expression values. Patients are
# classified as High or Low risk using the median score. Generate a Sankey
# plot comparing predicted risk with ELN-2022 categories and box plots of
# overall survival by ELN-2022 classification and predicted risk.
# Note: Cox coefficients are supplied below; no Cox model is fitted here.

# 01 | LOAD PACKAGES AND SET PATHS -------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggalluvial)
  library(gridExtra)
})

data_dir <- "/Data"
out_dir <- "/Output/miRNA Target Pairs_Step4_Risk_Score"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 02 | DEFINE COX REGRESSION COEFFICIENTS ------------------------------------
coef_tab <- data.frame(
  feature = c(
    "hsa-miR-125a-3p|hsa-mir-125a", "hsa-miR-1260a|hsa-mir-1260a",
    "hsa-miR-181a-3p|hsa-mir-181a-1", "hsa-miR-181a-5p|hsa-mir-181a-1",
    "hsa-miR-26a-5p|hsa-mir-26a-1", "hsa-miR-32-5p|hsa-mir-32",
    "hsa-miR-3613-5p|hsa-mir-3613", "hsa-miR-942-5p|hsa-mir-942",
    "MLEC", "FHL2", "HMGA2", "MDH2", "APOE", "DEPDC7", "IRF8",
    "CCDC57", "C1QBP", "CXCL3"
  ),
  type = c(rep("miRNA", 8), rep("mRNA", 10)),
  beta = c(
    3.03e-1, -1.69e-1, 1.72e-1, 1.82e-1, -6.97e-1, -1.53e-1,
    4.46e-1, -3.33e-2, -6.97e-1, 2.09e-1, 1.25e-1, 1.61e-1,
    -1.60e-1, -1.18e-1, -4.02e-1, -2.03e-1, 1.39e-2, 5.81e-1
  ),
  stringsAsFactors = FALSE
)

# 03 | LOAD EXPRESSION DATA AND CALCULATE RISK SCORES -------------------------
clin <- read.delim(
  file.path(data_dir, "TCGA_miRNA_GE_combined_expression.txt"),
  header = TRUE, sep = "\t", check.names = FALSE,
  stringsAsFactors = FALSE
)

X <- as.matrix(clin[, coef_tab$feature, drop = FALSE])
storage.mode(X) <- "numeric"
X <- log2(X + 1)
clin$risk_score <- as.numeric(X %*% coef_tab$beta)

cutoff <- median(clin$risk_score, na.rm = TRUE)
clin$risk <- factor(
  ifelse(clin$risk_score > cutoff, "High", "Low"),
  levels = c("Low", "High")
)
clin$ELN <- factor(
  clin$ELN_2022_risk,
  levels = c("Favorable", "Intermediate", "Adverse")
)

cols <- c(
  Favorable = "#4DAF4A",
  Intermediate = "#FFB000",
  Adverse = "#E41A1C"
)

# 04 | PLOT ELN-2022 AND PREDICTED RISK SANKEY -------------------------------
flow <- clin %>% count(ELN, risk, name = "n")

p_sankey <- ggplot(flow, aes(axis1 = ELN, axis2 = risk, y = n)) +
  geom_alluvium(aes(fill = ELN), alpha = 0.7, width = 1 / 6) +
  geom_stratum(width = 1 / 6, fill = "grey85", colour = "grey40") +
  geom_text(
    stat = "stratum",
    aes(label = paste0(after_stat(stratum), "\nn=", after_stat(count))),
    size = 3.2
  ) +
  scale_x_discrete(
    limits = c("ELN 2022", "Predicted risk (median)"),
    expand = c(0.08, 0.08)
  ) +
  scale_fill_manual(values = cols) +
  labs(title = "ELN 2022 vs Predicted Risk", y = "Patients") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none", panel.grid = element_blank())

tiff(file.path(out_dir, "Fig6A. Sankey_ELN_vs_risk.tiff"),
     width = 6, height = 5, units = "in", res = 300)
print(p_sankey)
dev.off()

# 05 | PLOT OVERALL SURVIVAL BY ELN AND PREDICTED RISK ------------------------
clin$dead <- as.integer(grepl("^1", clin$OS_STATUS))

p1 <- ggplot(clin, aes(ELN, OS_MONTHS, fill = ELN)) +
  geom_boxplot() +
  scale_fill_manual(values = cols) +
  labs(title = "OS by ELN 2022", x = NULL, y = "OS (months)") +
  theme_bw() +
  theme(legend.position = "none")

p2 <- ggplot(clin, aes(risk, OS_MONTHS, fill = ELN)) +
  geom_boxplot() +
  facet_wrap(~ELN) +
  scale_fill_manual(values = cols) +
  labs(title = "OS by ELN and Predicted Risk", x = NULL, y = "OS (months)") +
  theme_bw() +
  theme(legend.position = "none")

tiff(file.path(out_dir, "Fig6B. Survival_boxplots.tiff"),
     width = 10, height = 4.5, units = "in", res = 300)
grid.arrange(p1, p2, ncol = 2, widths = c(1, 1.6))
dev.off()
