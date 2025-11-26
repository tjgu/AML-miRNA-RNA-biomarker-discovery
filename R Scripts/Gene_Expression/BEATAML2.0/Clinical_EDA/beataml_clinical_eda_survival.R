# ======================================================================
# Title: BEATAML Clinical Data Analysis: Barplots, Boxplots, KM Curves
# Author: Hasini Gammune, Ph.D.
# Description: This script processes BEATAML patient metadata to:
#              - Generate ELN and demographic barplots
#              - Visualize survival distributions via boxplots and KM curves
#              - Summarize distributions by Age, Sex, and Ethnicity
# ======================================================================

# ---------------------------- SETUP ----------------------------------

setwd("~/Documents/AML_Analysis/BEATAML/Data")

# Load packages
library(readxl)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyr)
library(survival)
library(survminer)
library(ggpubr)
library(paletteer)
library(pheatmap)
library(glmnet)
library(eulerr)
library(VennDiagram)

# ------------------------ LOAD & CLEAN DATA ---------------------------

# Gene expression data (genes x samples)
gene_expression <- read.table("renormalized_separate_cpm_BEATAML_UQ.txt", row.names = 1)

# Adjust sample IDs (remove extra dots)
colnames(gene_expression)[-1] <- gsub("BA\\.(\\d+)", "BA\\1", colnames(gene_expression)[-1])

# Clinical data
clinical_patient <- read.csv("BEATAML_clinical_updated_ELN2022.csv")

# Sort by patient ID
patient_orderd <- clinical_patient[order(clinical_patient$PATIENT_ID), ]

# -------------------- FILTER & FORMAT FOR PLOTTING --------------------

# Save clean subset
filtered_data_save <- patient_orderd %>%
  select(PATIENT_ID, SAMPLE_ID, OS_MONTHS, OS_STATUS,
         inferred_sex, reportedRace, reportedEthnicity,
         inferred_ethnicity, ageAtDiagnosis, ELN_2022_risk) %>%
  filter(!ELN_2022_risk %in% c("MissingKaryo", "MissingMutations", "NonAML", "NonInitial"),
         ageAtDiagnosis >= 18)

# Final filtered dataset
filtered_data <- patient_orderd %>%
  mutate(ELN_2022_risk = case_when(
    ELN_2022_risk %in% c("FavorableOrIntermediate", "Intermediate", "IntermediateOrAdverse") ~ "Intermediate",
    TRUE ~ as.character(ELN_2022_risk)
  )) %>%
  filter(!ELN_2022_risk %in% c("MissingKaryo", "MissingMutations", "NonAML", "NonInitial"),
         AGE_CATEGORY != "Child") %>%
  mutate(
    ELN_2022_risk = factor(ELN_2022_risk, levels = c("Favorable", "Intermediate", "Adverse")),
    MERGED_ETHNICITY = coalesce(inferred_ethnicity, reportedRace, reportedEthnicity)
  )

# ---------------------------- BAR PLOTS ------------------------------

# 1. ELN frequency
p_risk_freq <- ggplot(filtered_data, aes(x = ELN_2022_risk)) +
  geom_bar(width = 0.4, fill = "#74C9BC") +
  labs(title = "Frequency of ELN Risk", x = "ELN Risk Category", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 2. ELN by Age Category
p_risk_age <- ggplot(filtered_data, aes(x = ELN_2022_risk, fill = AGE_CATEGORY)) +
  geom_bar(position = "fill", width = 0.4) +
  labs(title = "Distribution of ELN Risk by Age Group", y = "Proportion") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 3. ELN by Sex
filtered_data <- filtered_data %>%
  filter(inferred_sex != "Female;Male", !is.na(inferred_sex), inferred_sex != "")

p_risk_sex <- ggplot(filtered_data, aes(x = ELN_2022_risk, fill = inferred_sex)) +
  geom_bar(position = "fill", width = 0.4) +
  labs(title = "Distribution of ELN Risk by Sex", y = "Proportion", fill = "Sex") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 4. Sex distribution
p_sex <- ggplot(filtered_data, aes(x = inferred_sex)) +
  geom_bar(width = 0.4, fill = "#6AB1D6") +
  labs(title = "Frequency of Patients by Sex", x = "Sex", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 5. Age category distribution
p_age <- ggplot(filtered_data, aes(x = AGE_CATEGORY)) +
  geom_bar(width = 0.4, fill = "#FBBC70") +
  labs(title = "Frequency of Patients by Age Category", x = "Age Category", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 6. Ethnicity distribution
p_ethnicity <- ggplot(filtered_data, aes(x = MERGED_ETHNICITY)) +
  geom_bar(width = 0.4, fill = "#CD6E94") +
  labs(title = "Frequency of Patients by Ethnicity", x = "Ethnicity", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 30, hjust = 1))

# ---------------------------- BOXPLOTS -------------------------------

# 1. Age by ELN
bp_age <- ggplot(filtered_data, aes(x = ELN_2022_risk, y = ageAtDiagnosis, fill = ELN_2022_risk)) +
  geom_boxplot(width = 0.4) +
  labs(title = "Age Distribution by ELN Risk", y = "Age") +
  scale_fill_brewer(palette = "Pastel1") +
  stat_compare_means(method = "kruskal.test", size = 6,
                     label.y = max(filtered_data$ageAtDiagnosis, na.rm = TRUE) + 5) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "none")

# 2. OS by ELN
bp_os <- ggplot(filtered_data, aes(x = ELN_2022_risk, y = OS_MONTHS, fill = ELN_2022_risk)) +
  geom_boxplot(width = 0.4) +
  labs(title = "Overall Survival by ELN Risk", y = "OS (Months)") +
  scale_fill_brewer(palette = "Pastel2") +
  stat_compare_means(method = "kruskal.test", size = 6,
                     label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE) + 10) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "none")

# 3. OS by Sex
bp_os_sex <- ggplot(filtered_data, aes(x = inferred_sex, y = OS_MONTHS, fill = inferred_sex)) +
  geom_boxplot(width = 0.4) +
  labs(title = "Overall Survival by Sex", y = "OS (Months)") +
  scale_fill_manual(values = c("Male" = "#4D7EAB", "Female" = "#D276A7")) +
  stat_compare_means(method = "kruskal.test", size = 6,
                     label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE) + 10) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "none")

# 4. OS by Ethnicity
ethnicity_colors <- as.character(paletteer_c("ggthemes::Sunset-Sunrise Diverging",
                                             length(unique(filtered_data$MERGED_ETHNICITY))))

bp_ethnicity <- ggplot(filtered_data, aes(x = MERGED_ETHNICITY, y = OS_MONTHS, fill = MERGED_ETHNICITY)) +
  geom_boxplot(width = 0.5) +
  labs(title = "Overall Survival by Ethnicity", y = "OS (Months)") +
  stat_compare_means(method = "kruskal.test", size = 4,
                     label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE) + 10) +
  scale_fill_manual(values = ethnicity_colors) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "none")

# ------------------------ KAPLAN–MEIER PLOTS --------------------------

# Prepare for KM
filtered_km <- filtered_data %>%
  filter(complete.cases(OS_MONTHS, OS_STATUS, ELN_2022_risk, inferred_sex, AGE_CATEGORY, MERGED_ETHNICITY)) %>%
  mutate(
    OS_STATUS = as.numeric(as.character(OS_STATUS)),
    ELN_2022_risk = droplevels(factor(ELN_2022_risk)),
    inferred_sex = factor(inferred_sex),
    AGE_CATEGORY = factor(AGE_CATEGORY),
    MERGED_ETHNICITY = factor(MERGED_ETHNICITY)
  )

# 1. KM by ELN
fit_risk <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ ELN_2022_risk, data = filtered_km)
km_risk <- ggsurvplot(fit_risk, data = filtered_km,
                      pval = TRUE, title = "Kaplan–Meier by ELN Risk",
                      xlab = "Time (months)", ylab = "Survival Probability",
                      legend.title = "", legend.labs = levels(filtered_km$ELN_2022_risk),
                      ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_risk)

# 2. KM by Sex
fit_sex <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ inferred_sex, data = filtered_km)
km_sex <- ggsurvplot(fit_sex, data = filtered_km,
                     pval = TRUE, title = "Kaplan–Meier by Sex",
                     xlab = "Time (months)", ylab = "Survival Probability",
                     legend.title = "", legend.labs = levels(filtered_km$inferred_sex),
                     ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_sex)

# 3. KM by Age
fit_age <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY, data = filtered_km)
km_age <- ggsurvplot(fit_age, data = filtered_km,
                     pval = TRUE, title = "Kaplan–Meier by Age Category",
                     xlab = "Time (months)", ylab = "Survival Probability",
                     legend.title = "", legend.labs = levels(filtered_km$AGE_CATEGORY),
                     ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_age)

# 4. KM by Ethnicity
fit_ethnicity <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ MERGED_ETHNICITY, data = filtered_km)
km_ethnicity <- ggsurvplot(fit_ethnicity, data = filtered_km,
                           pval = TRUE, title = "Kaplan–Meier by Ethnicity",
                           xlab = "Time (months)", ylab = "Survival Probability",
                           legend.title = "", legend.labs = levels(filtered_km$MERGED_ETHNICITY),
                           ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_ethnicity)
