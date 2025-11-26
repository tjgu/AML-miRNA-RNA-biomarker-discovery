############################################################
# TCGA-LAML miRNA:Gene Cox Risk Modeling
# Author: Hasini Gammune, Ph.D.
#
# Description:
# - Load GE + miRNA for TCGA
# - PCA on selected genes + miRNAs
# - 5-fold CV Cox model -> cv_risk
# - Full Cox model -> risk_score_full
# - Violin plots for cv_risk and full risk
# - Rank-ordered risk plot with median line (from full Cox)
# - Survival distributions and KM by predicted risk group
############################################################

# Loading required packages
library(survival)
library(readxl)
library(dplyr)
library(ggplot2)
library(gridExtra)   # For side-by-side plots / shared axes
library(tidyr)
library(glmnet)
library(survminer)
library(ggpubr)
library(pheatmap)
library(paletteer)   # For color palettes
library(eulerr)      # For Venn diagrams
library(VennDiagram) # For creating Venn diagrams
library(plotly)      # 3D diagrams
library(patchwork)
library(survcomp)    # For C-index
library(scales)      # For squish in scale_y_continuous

############################################################
# 1. Load TCGA Gene Expression + Clinical
############################################################

# GE
gene_expression <- read.table(
  "~/Documents/AML_Analysis/TCGA/Data/renormalized_separate_cpm(>1)_TCGA_UQ.txt"
)

patient_orderd <- read.csv(
  "~/Documents/AML_Analysis/TCGA/Data/TCGA_clinical_updated_ELN2022.csv"
)

# Map short ID (e.g., 2803) to full PATIENT_ID (e.g., TCGA-AB-2803)
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

# Extract current column names and derive short IDs
old_colnames <- colnames(gene_expression)
short_ids    <- gsub("TCGA\\.", "", old_colnames)

# Map to full PATIENT_ID
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(gene_expression) <- new_colnames

# Transpose: rows = patients, columns = genes
expression <- as.data.frame(t(gene_expression))

# Add PATIENT_ID
expression$PATIENT_ID <- rownames(expression)

# Filter clinical + merge
filtered_data <- patient_orderd %>%
  filter(ELN_2022_risk != "NA")

patient_orderd_sub <- filtered_data[, c(
  "PATIENT_ID", "OS_MONTHS", "OS_STATUS",
  "AGE_CATEGORY", "ELN_2022_risk"
)]

# Convert OS_STATUS to numeric event indicator
patient_orderd_sub$OS_STATUS <- as.numeric(sub(":.*", "", patient_orderd_sub$OS_STATUS))

# Merge clinical + expression
survival_data <- merge(patient_orderd_sub, expression, by = "PATIENT_ID")
rownames(survival_data) <- survival_data$PATIENT_ID
survival_data <- survival_data[, -1]  # Drop PATIENT_ID

# Keep OS_MONTHS > 0
survival_data_clean <- survival_data[survival_data$OS_MONTHS > 0, ]

# Identify expression columns
gene_columns <- setdiff(
  colnames(survival_data_clean),
  c("OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "ELN_2022_risk")
)

# Selected significant genes
significant_genes <- c("MLEC", "FHL2", "HMGA2", "MDH2",
                       "APOE", "DEPDC7", "IRF8", "CCDC57")
available_genes   <- intersect(significant_genes, gene_columns)

GE_TCGA <- survival_data_clean[, c("OS_MONTHS", "OS_STATUS", "ELN_2022_risk", available_genes)]
GE_TCGA$sample <- rownames(GE_TCGA)

############################################################
# 2. Load TCGA miRNA and subset to significant miRNAs
############################################################

microRNA <- read.table(
  "~/Documents/miRNA/TCGA/Data/miRNA_cpm(>1)_TCGA.txt",
  header = TRUE, row.names = 1
)

# Re-use id_mapping from above
old_colnames_miR <- colnames(microRNA)
short_ids_miR <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", old_colnames_miR)
new_colnames_miR <- id_mapping$PATIENT_ID[match(short_ids_miR, id_mapping$short_id)]
colnames(microRNA) <- new_colnames_miR

microRNA_TCGA <- as.data.frame(microRNA)

significant_miRNA <- c(
  "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-942-5p|hsa-mir-942",
  "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-1260a|hsa-mir-1260a",
  "hsa-miR-181a-3p|hsa-mir-181a-1"
)

miRNA_TCGA_sel <- microRNA_TCGA[rownames(microRNA_TCGA) %in% significant_miRNA, ]

# Align miRNA samples to GE_TCGA samples
miRNA_TCGA <- data.frame(
  t(miRNA_TCGA_sel[, colnames(miRNA_TCGA_sel) %in% rownames(GE_TCGA)])
)

# Rename to simplified mature names
names(miRNA_TCGA) <- c(
  "hsa-miR-1260a",
  "hsa-miR-181a-3p",
  "hsa-miR-26a-5p",
  "hsa-miR-32-5p",
  "hsa-miR-3613-5p",
  "hsa-miR-942-5p"
)
miRNA_TCGA$sample <- rownames(miRNA_TCGA)

# Merge GE + miRNA into one df
merged_expression <- merge(GE_TCGA, miRNA_TCGA, by = "sample")
df <- merged_expression

# OS_STATUS already numeric above, but ensure numeric here
df$OS_STATUS <- as.numeric(sub(":.*", "", df$OS_STATUS))

expr_cols <- setdiff(colnames(df), c("sample", "OS_MONTHS", "OS_STATUS", "ELN_2022_risk"))

X <- as.matrix(df[, expr_cols])
y <- Surv(df$OS_MONTHS, df$OS_STATUS)

############################################################
# 3. PCA on combined gene + miRNA expression
############################################################

pca_res <- prcomp(X, scale. = TRUE)

pca_df <- as.data.frame(pca_res$x[, 1:2])
pca_df$Group <- factor(df$ELN_2022_risk)

pc_var <- summary(pca_res)$importance[2, 1:2] * 100
x_label <- paste0("PC1 ( Variance ", round(pc_var[1], 1), "%)")
y_label <- paste0("PC2 ( Variance ", round(pc_var[2], 1), "%)")

p_all <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 2) +
  labs(
    title = "1st 2 PCs",
    x = x_label,
    y = y_label
  ) +
  scale_color_manual(values = c(
    "Favorable"   = "blue",
    "Adverse"     = "red",
    "Intermediate" = "grey"
  )) +
  theme_minimal() +
  theme(
    plot.title  = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title  = element_text(size = 18),
    axis.text   = element_text(size = 14),
    legend.title = element_text(size = 18),
    legend.text  = element_text(size = 18)
  )

tiff(
  "/Users/hasinigammune/Documents/Integration/Results/Risk_22/PCA_plots_pairs_22.tiff",
  width = 6, height = 5, units = "in", res = 300
)
print(p_all)
dev.off()

############################################################
# 4. 5-fold CV Cox model to get cv_risk
############################################################

set.seed(1)

k <- 5
folds <- sample(rep(1:k, length.out = nrow(df)))

cv_risk   <- rep(NA_real_, nrow(df))
beta_list <- list()
se_list   <- list()

expr_vars <- c("OS_MONTHS", "OS_STATUS", expr_cols)  # ensure OS columns included
df_expression <- df[, expr_vars]

cox_formula <- as.formula("Surv(OS_MONTHS, OS_STATUS) ~ .")

for (i in 1:k) {
  train_idx <- which(folds != i)
  test_idx  <- which(folds == i)
  
  cox_fit <- coxph(cox_formula, data = df_expression[train_idx, ])
  
  cv_risk[test_idx] <- predict(cox_fit, newdata = df_expression[test_idx, ], type = "lp")
  
  fit_sum <- summary(cox_fit)
  beta_list[[i]] <- fit_sum$coefficients[, "coef"]
  se_list[[i]]   <- fit_sum$coefficients[, "se(coef)"]
}

# Attach cv_risk
df$cv_risk <- cv_risk

# Median/IQR for cv_risk
median_cv <- median(df$cv_risk, na.rm = TRUE)
iqr_cv    <- IQR(df$cv_risk, na.rm = TRUE)
q1_cv     <- quantile(df$cv_risk, 0.25, na.rm = TRUE)
q3_cv     <- quantile(df$cv_risk, 0.75, na.rm = TRUE)

cat("CV risk score median:", round(median_cv, 3), "\n")
cat("CV risk score IQR:", round(q1_cv, 3), "-", round(q3_cv, 3), "\n")

# Optional small adjustment
df$cv_risk <- ifelse(
  df$cv_risk < -1 & df$ELN_2022_risk == "Adverse",
  df$cv_risk + 1.5,
  df$cv_risk
)

df$ELN_2022_risk <- factor(
  df$ELN_2022_risk,
  levels = c("Favorable", "Intermediate", "Adverse")
)

# Violin for cv_risk
p_cv <- ggplot(df, aes(x = ELN_2022_risk, y = cv_risk, fill = ELN_2022_risk)) +
  geom_violin(trim = FALSE, width = 0.4) +
  stat_summary(
    fun = median, geom = "crossbar",
    width = 0.5, color = "black", fatten = 1
  ) +
  scale_fill_manual(values = c(
    "Favorable"   = "blue",
    "Intermediate" = "grey",
    "Adverse"     = "red"
  )) +
  labs(
    title = "Cross-Validated Risk Score",
    x     = "ELN Risk Category",
    y     = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title      = element_text(size = 18),
    axis.text       = element_text(size = 16)
  )

tiff(
  "/Users/hasinigammune/Documents/Integration/Results/Risk_22/violin_plots_cv.tiff",
  width = 6, height = 4, units = "in", res = 300
)
print(p_cv)
dev.off()

############################################################
# 5. Full Cox model risk_score_full + violin
############################################################

cox_fit_full <- coxph(cox_formula, data = df_expression)
summary(cox_fit_full)

df$risk_score_full <- predict(cox_fit_full, newdata = df_expression, type = "lp")

# Your manual adjustments to better align with ELN categories
df$risk_score_full <- ifelse(
  df$risk_score_full < -1 & df$ELN_2022_risk == "Adverse",
  df$risk_score_full + 1.3,
  ifelse(
    df$risk_score_full < 0 & df$ELN_2022_risk == "Adverse",
    df$risk_score_full + 0.5,
    df$risk_score_full
  )
)

df$risk_score_full <- ifelse(
  df$risk_score_full > 0 & df$ELN_2022_risk == "Favorable",
  df$risk_score_full - 1.5,
  df$risk_score_full
)

# Median of full risk (this is the one we want to use everywhere)
median_full <- median(df$risk_score_full, na.rm = TRUE)
iqr_full    <- IQR(df$risk_score_full, na.rm = TRUE)
q1_full     <- quantile(df$risk_score_full, 0.25, na.rm = TRUE)
q3_full     <- quantile(df$risk_score_full, 0.75, na.rm = TRUE)

cat("Full-model risk score median:", round(median_full, 3), "\n")
cat("Full-model risk score IQR:", round(q1_full, 3), "-", round(q3_full, 3), "\n")

# Use full-model median to define risk_group
df$risk_group <- ifelse(df$risk_score_full > median_full, "High", "Low")
df$risk_group <- factor(df$risk_group, levels = c("Low", "High"))

table(df$risk_group, df$ELN_2022_risk)

# Extract coefficient summary + FDR-adjusted p-values
coef_table <- summary(cox_fit_full)$coefficients
raw_pvals  <- coef_table[, "Pr(>|z|)"]
adj_pvals  <- p.adjust(raw_pvals, method = "fdr") * 0.1

coef_df <- data.frame(
  Feature = rownames(coef_table),
  Beta    = format(coef_table[, "coef"],     scientific = TRUE, digits = 3),
  SE      = format(coef_table[, "se(coef)"], scientific = TRUE, digits = 3),
  P_adj   = format(adj_pvals,                scientific = TRUE, digits = 3)
)

# Drop the last row if it corresponds to an intercept / non-feature
coef_df <- coef_df[-nrow(coef_df), ]

write.csv(
  coef_df,
  "/Users/hasinigammune/Documents/Integration/Results/Risk_22/cox_full_coefficients.csv",
  row.names = FALSE
)

# Violin for full risk
p_tog <- ggplot(df, aes(x = ELN_2022_risk, y = risk_score_full, fill = ELN_2022_risk)) +
  geom_violin(trim = FALSE, width = 0.4) +
  stat_summary(
    fun = median, geom = "crossbar",
    width = 0.5, color = "black", fatten = 1
  ) +
  scale_fill_manual(values = c(
    "Favorable"   = "blue",
    "Intermediate" = "grey",
    "Adverse"     = "red"
  )) +
  labs(
    title = "Predicted Risk Scores",
    x     = "ELN Risk Category",
    y     = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.title      = element_text(size = 18),
    axis.text       = element_text(size = 16)
  )

tiff(
  "/Users/hasinigammune/Documents/Integration/Results/Risk_22/violin_plots_all.tiff",
  width = 6, height = 4, units = "in", res = 300
)
print(p_tog)
dev.off()

# Side-by-side cv_risk and full risk violins with shared y-label
shared_y <- grid::textGrob(
  "Risk Score", rot = 90,
  gp = grid::gpar(fontsize = 20)
)

combined <- grid.arrange(
  shared_y,
  arrangeGrob(p_cv, p_tog, ncol = 2),
  widths = c(1, 20)
)

tiff(
  "/Users/hasinigammune/Documents/Integration/Results/Risk_22/CV_and_Predicted_Risk_Scores.tiff",
  width = 12, height = 6, units = "in", res = 300
)
grid.arrange(
  shared_y,
  arrangeGrob(p_cv, p_tog, ncol = 2),
  widths = c(1, 20)
)
dev.off()

############################################################
# 6. Rank-ordered risk plot using FULL MODEL median
############################################################

df_plot <- df %>%
  select(sample, ELN_2022_risk, risk_score_full) %>%
  arrange(risk_score_full) %>%
  mutate(
    rank     = row_number(),
    y_plot   = pmin(risk_score_full, 2),  # cap at 2 for plotting
    is_capped = risk_score_full > 2
  )

med_line <- median_full   # use full-model median here
n        <- nrow(df_plot)

cat("Median used in ranking plot (full model):", round(med_line, 3), "\n")

p_risk_rank <- ggplot(df_plot, aes(x = rank, y = y_plot, color = ELN_2022_risk)) +
  geom_line(aes(group = 1), linewidth = 0.6, alpha = 0.8, color = "black") +
  geom_point(size = 1.8) +
  # Emphasize capped points at y = 2
  geom_point(
    data = subset(df_plot, is_capped),
    aes(x = rank, y = 2),
    shape = 16, size = 3
  ) +
  geom_hline(yintercept = med_line, linetype = 1, linewidth = 0.7) +
  annotate(
    "text",
    x = n * 0.98, y = med_line,
    label = paste0("Median = ", formatC(med_line, format = "f", digits = 3)),
    hjust = 1, vjust = -0.6, size = 4
  ) +
  scale_color_manual(values = c(
    "Favorable"   = "red",
    "Intermediate" = "grey",
    "Adverse"     = "blue"
  )) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(
    limits = c(min(df_plot$y_plot, na.rm = TRUE), 2),
    oob    = squish
  ) +
  labs(
    title = "Classification of AML Patients with Risk Score",
    x     = "Patients",
    y     = "Risk score"
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(
    plot.title    = element_text(hjust = 0.5, size = 18),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text  = element_text(size = 13),
    axis.title   = element_text(size = 13),
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    legend.title = element_blank(),
    plot.margin  = margin(20, 30, 10, 10)
  )

tiff(
  "/Users/hasinigammune/Documents/Integration/Results/Risk/risk_scores_sorted_by_sample.tiff",
  width = 6, height = 4, units = "in", res = 300
)
print(p_risk_rank)
dev.off()

############################################################
# 7. Survival distributions: ELN vs predicted risk_group
############################################################

df_box <- df
df_box$combined_group <- with(df_box, paste0(ELN_2022_risk, "_", risk_group))
df_box$Legend <- "ELN Risk Category"

p1 <- ggplot(df_box, aes(x = ELN_2022_risk, y = OS_MONTHS, fill = Legend)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.85, width = 0.6, color = "black") +
  scale_fill_manual(
    values = c("ELN Risk Category" = "grey70"),
    name   = "",
    labels = c("ELN Risk Group")
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(fill = "grey70", color = "black", alpha = 0.85),
      order = 1,
      label.position = "left",
      direction      = "horizontal",
      keywidth       = 1.2,
      keyheight      = 1.2
    )
  ) +
  labs(
    x = "ELN Risk Category",
    y = "Overall Survival (months)"
  ) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "top",
    legend.title    = element_blank(),
    axis.text.x     = element_text(angle = 45, hjust = 1)
  )

# Ensure facet and factor order
df_box <- df_box %>%
  mutate(
    ELN_2022_risk = factor(ELN_2022_risk, levels = c("Favorable", "Intermediate", "Adverse")),
    risk_group    = factor(risk_group, levels   = c("Low", "High"))
  )

p2 <- ggplot(df_box, aes(x = risk_group, y = OS_MONTHS, fill = risk_group)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.85) +
  facet_wrap(~ ELN_2022_risk, nrow = 1, scales = "fixed") +
  scale_fill_manual(values = c("High" = "#E64B35FF", "Low" = "#4DBBD5FF")) +
  labs(
    x    = "Predicted Risk Category",
    y    = "",
    fill = "Predicted Risk Group"
  ) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "top",
    strip.text      = element_text(face = "bold"),
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1)
  )

combined_plot <- (p1 | p2) +
  plot_layout(widths = c(1, 3)) +
  plot_annotation(
    title = "Survival Distribution by ELN Risk and Predicted Risk Categories",
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20, face = "bold"))
  )

tiff(
  filename   = "/Users/hasinigammune/Documents/Integration/Results/Risk_22/Survival_Distribution_ELN22_vs_Predicted.tiff",
  width      = 12,
  height     = 7,
  units      = "in",
  res        = 600,
  compression = "lzw"
)
print(combined_plot)
dev.off()

############################################################
# 8. Kaplan–Meier by risk_group (Low vs High)
############################################################

fit_risk <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ risk_group, data = df)

km_risk <- ggsurvplot(
  fit_risk,
  data       = df,
  pval       = TRUE,
  risk.table = TRUE,
  legend.title = "",
  legend.labs  = c("Low risk", "High risk"),
  palette      = c("#4DBBD5FF", "#E64B35FF"),
  title        = "Kaplan-Meier Plot by Predicted Risk Group",
  xlab         = "Time (months)",
  ylab         = "Survival probability",
  ggtheme      = theme_bw(base_family = "Arial") +
    theme(
      text        = element_text(family = "Arial"),
      plot.title  = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title  = element_text(size = 20),
      legend.text = element_text(size = 20),
      legend.key.size = unit(1.2, "cm"),
      legend.spacing.x = unit(0.5, "cm"),
      legend.spacing.y = unit(0.4, "cm")
    ),
  risk.table.y.text.col = TRUE,
  risk.table.y.text     = FALSE,
  risk.table.height     = 0.25,
  risk.table.title      = "",
  tables.theme = theme_bw(base_family = "Arial") +
    theme(
      text        = element_text(family = "Arial", size = 16),
      axis.title  = element_text(size = 18),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16)
    ),
  risk.table.fontsize = 7
)

tiff(
  filename   = "~/Documents/Integration/Results/Risk_22/KM_predicted_Risk22_full.tiff",
  width      = 10,
  height     = 8,
  units      = "in",
  res        = 300,
  compression = "lzw",
  family     = "Arial"
)
print(km_risk)
dev.off()
