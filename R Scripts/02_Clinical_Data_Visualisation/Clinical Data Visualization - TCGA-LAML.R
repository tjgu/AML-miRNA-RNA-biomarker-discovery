# ==========================================================================
# TCGA-LAML CLINICAL DATA VISUALIZATION
# ==========================================================================
# Description:
# Visualize TCGA-LAML clinical characteristics and overall survival by
# ELN-2022 risk group, age, sex, and ethnicity. Generate Figure 1A–1D
# and Supplementary Figure 2B–2C in manuscript order.

# 01 | LOAD PACKAGES AND SET PATHS ----------------------------------------
data_dir <- "/Data"
out_dir <- "/Output/Clinical-Data-Visualization_Figure1"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(ggplot2)
library(ggpubr)
library(survminer)
library(paletteer)
library(survival)

# 02 | LOAD AND PREPROCESS CLINICAL DATA ----------------------------------
clinical_patient_updated <- read.csv(file.path(data_dir, "TCGA_clinical_updated_ELN2022.csv"), header = TRUE)
patient_ordered <- clinical_patient_updated[order(clinical_patient_updated$PATIENT_ID),]
patient_ordered <- patient_ordered %>%
  mutate(
    AGE_CATEGORY = case_when(
      AGE > 60 ~ "Elder",
      AGE < 18 ~ "Child",
      TRUE ~ "Young"
    ),
    SEX = as.factor(SEX),
    FAB = as.factor(FAB),
    ELN_2022_risk = as.factor(ELN_2022_risk),
    OS_STATUS = as.factor(OS_STATUS)
  )

write.csv(patient_ordered, file = file.path(data_dir, "data_clinical_patient_ordered.csv"), row.names = FALSE)

# 03 | PREPARE ELN-2022 RISK GROUPS ---------------------------------------
filtered_data <- patient_ordered %>%
  filter(ELN_2022_risk != "NA")

filtered_data$ELN_2022_risk <- factor(
  filtered_data$ELN_2022_risk,
  levels = c("Favorable", "Intermediate", "Adverse")
)

# 04 | FIG 1A | OVERALL SURVIVAL BY ELN RISK ------------------------------
bp3 <- ggplot(filtered_data, aes(x = ELN_2022_risk, y = OS_MONTHS, fill = ELN_2022_risk)) +
  geom_boxplot(width = 0.4) +
  scale_fill_brewer(palette = "Pastel1") +
  labs(
    title = "Overall Survival by ELN 2022 Risk Category",
    x = "ELN-2022 Risk",
    y = "Overall Survival (Months)"
  ) +
  stat_compare_means(method = "kruskal.test", label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE) + 10, size = 7) +
  theme_minimal(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial"),
    plot.title = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x = element_text(size = 18, face = "bold"),
    axis.text.y = element_text(size = 16),
    axis.title = element_text(size = 18),
    legend.position = "none"
  )

ggsave(
  file.path(out_dir, "Fig1A. Survival_by_risk22_comparisons.tiff"),
  plot = bp3,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
)

# 05 | PREPARE SURVIVAL ANALYSIS DATA -------------------------------------
filtered_data_complete <- filtered_data[complete.cases(filtered_data$OS_MONTHS, 
                                                       filtered_data$OS_STATUS, 
                                                       filtered_data$ELN_2022_risk,
                                                       filtered_data$RACE), ]
filtered_data_complete$OS_STATUS <- ifelse(filtered_data_complete$OS_STATUS %in% c("1", "1:DECEASED"), 1, 0)
filtered_data_complete$OS_STATUS <- as.numeric(filtered_data_complete$OS_STATUS)

# 06 | FIG 1B | KAPLAN-MEIER SURVIVAL BY ELN RISK -------------------------
fit_risk <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ ELN_2022_risk, data = filtered_data_complete)
Risk_levels <- levels(factor(filtered_data_complete$ELN_2022_risk))

km_risk <- ggsurvplot(
  fit_risk,
  data = filtered_data_complete,
  pval = TRUE,
  risk.table = TRUE,
  title = "Kaplan-Meier Plot by ELN 2022 Risk",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = Risk_levels,
  ggtheme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial"),
      plot.title = element_text(hjust = 0.5, size = 23, face = "bold"),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.text = element_text(size = 18),
      legend.key.size = unit(1.2, "cm"),
      legend.spacing.x = unit(0.5, "cm"),
      legend.spacing.y = unit(0.4, "cm")
    ),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE,
  risk.table.height = 0.25,
  risk.table.title = "",
  tables.theme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", size = 16),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 14)
    ),
  risk.table.fontsize = 7
)

tiff(
  filename = file.path(out_dir, "Fig1B. KM_Cytogenetic_Risk22_full.tiff"),
  width = 10,
  height = 8,
  units = "in",
  res = 300,
  compression = "lzw",
  family = "Arial"
)

print(km_risk)
dev.off()

# 07 | FIG 1C | AGE DISTRIBUTION BY ELN RISK ------------------------------
bp1 <- ggplot(filtered_data, aes(x = ELN_2022_risk, y = AGE, fill = ELN_2022_risk)) +
  geom_boxplot(width = 0.4) +
  scale_fill_brewer(palette = "Pastel1") +
  labs(
    title = "Age Distribution by ELN 2022 Risk Category",
    x = "ELN-2022 Risk",
    y = "Age"
  ) +
  stat_compare_means(method = "kruskal.test", label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE)+10 , size = 7) +
  theme_minimal(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial"),
    plot.title = element_text(hjust = 0.5, size = 22, face = "bold"),
    axis.text.x = element_text(size = 18, face = "bold"),
    axis.text.y = element_text(size = 16),
    axis.title = element_text(size = 18),
    legend.position = "none"
  )
ggsave(
  file.path(out_dir, "Fig1C. Age_by_risk22_comparisons.tiff"),
  plot = bp1,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300
)

# 08 | FIG 1D | KAPLAN-MEIER SURVIVAL BY AGE ------------------------------
filtered_data_Age_Category <- filtered_data_complete
fit_Age_Category <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY, data = filtered_data_Age_Category)
Age_levels <- levels(factor(filtered_data_Age_Category$AGE_CATEGORY))
km_Age_Category <- ggsurvplot(
  fit_Age_Category,
  data = filtered_data_Age_Category,
  pval = TRUE,
  risk.table = TRUE,
  title = "Kaplan-Meier Plot by Age Category",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = Age_levels, 
  ggtheme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial"),
      plot.title = element_text(hjust = 0.5, size = 23, face = "bold"),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.text = element_text(size = 18),
      legend.key.size = unit(1.2, "cm"),
      legend.spacing.x = unit(0.5, "cm"),
      legend.spacing.y = unit(0.4, "cm")
    ),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE,
  risk.table.height = 0.25,
  risk.table.title = "",
  tables.theme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", size = 16),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 14)
    ),
  risk.table.fontsize = 7
)

tiff(
  filename = file.path(out_dir, "Fig1D. KM_Age.tiff"),
  width = 10,
  height = 8,
  units = "in",
  res = 300,
  compression = "lzw",
  family = "Arial"
)

print(km_Age_Category)
dev.off()

# 09 | SUPP FIG 2B | KAPLAN-MEIER SURVIVAL BY SEX -------------------------
filtered_data_complete$SEX <- as.factor(filtered_data_complete$SEX)
fit_sex <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ SEX, data = filtered_data_complete)
Sex_levels <- levels(factor(filtered_data_complete$SEX))
km_sex <- ggsurvplot(
  fit_sex,
  data = filtered_data_complete,
  pval = TRUE,
  title = "Kaplan-Meier Plot by Sex",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = Sex_levels, 
  ggtheme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial"),
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.text = element_text(size = 18)
    ),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE,
  risk.table.height = 0.25,
  risk.table.title = "",
  tables.theme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial"),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14)
    )
)

tiff(
  filename = file.path(out_dir, "Supp Fig2B. KM_SEX_full.tiff"),
  width = 8,
  height = 6,
  units = "in",
  res = 300,
  compression = "lzw"
)

print(km_sex)
dev.off()

# 10 | PREPARE ETHNICITY SURVIVAL DATA ------------------------------------
filtered_data_ethnicity <- filtered_data_complete[filtered_data_complete$RACE != "[Not Available]", ]

filtered_data_ethnicity <- filtered_data_ethnicity %>%
  mutate(Ethnicity_Clean = gsub("^MERGED_ETHNICITY=", "", RACE))

fit_ethnicity <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ Ethnicity_Clean, data = filtered_data_ethnicity)

ethnicity_levels <- levels(factor(filtered_data_ethnicity$Ethnicity_Clean))
km_ethnicity <- ggsurvplot(
  fit_ethnicity,
  data = filtered_data_ethnicity,
  pval = TRUE,
  title = "Kaplan-Meier Plot by Ethnicity",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = ethnicity_levels,
  ggtheme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial"),
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
      axis.text.x = element_text(size = 16),
      axis.text.y = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.text = element_text(size = 18)
    ),
  risk.table.y.text.col = TRUE,
  risk.table.y.text = FALSE,
  risk.table.height = 0.25,
  risk.table.title = "",
  tables.theme = theme_bw(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial"),
      axis.text.x = element_text(size = 14),
      axis.text.y = element_text(size = 14)
    )
)

# 11 | SUPP FIG 2C | OVERALL SURVIVAL BY ETHNICITY ------------------------
n_ethnicities <- length(unique(filtered_data_ethnicity$RACE))

ethnicity_colors <- as.character(paletteer::paletteer_c("ggthemes::Sunset-Sunrise Diverging", n_ethnicities))

max_os <- max(filtered_data_ethnicity$OS_MONTHS, na.rm = TRUE)

box_ethnicity <- ggplot(filtered_data_ethnicity,
                        aes(x = RACE, y = OS_MONTHS, fill = RACE)) +
  geom_boxplot(width = 0.5) +
  stat_compare_means(method = "kruskal.test",
                     label.y = max_os + 10, size = 5) +
  scale_fill_manual(values = ethnicity_colors) +
  labs(title = "Overall Survival by Ethnicity",
       x = "Ethnicity", y = "Overall Survival (Months)") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    axis.text.x = element_text(size = 18, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 16),
    axis.title  = element_text(size = 18),
    legend.position = "none"
  )

ggsave(file.path(out_dir, "Supp Fig2C. Ethnicity_comparisons.tiff"), 
       plot = box_ethnicity, 
       width = 10, 
       height = 6, 
       units = "in", 
       dpi = 300)

