# ======================================================================
# Title: TCGA-LAML Clinical Data Analysis: Barplots, Boxplots, KM Curves
# Author: Hasini Gammune, Ph.D.
# Description: This script processes TCGA AML patient metadata to:
#              - Generate ELN and demographic barplots
#              - Visualize survival distributions via boxplots and KM curves
#              - Perform chi-square association tests
# ======================================================================

# ---------------------------- SETUP ----------------------------------

setwd("~/Documents/AML_Analysis/TCGA/Data")

# Load packages
library(readxl)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyr)
library(survminer)
library(ggpubr)

# ---------------------------- LOAD & CLEAN DATA ----------------------

# Load patient clinical data
clinical_patient_updated <- read_excel("data_clinical_patient_update_06-11-2024.xlsx")

# Sort by patient ID
patient_orderd <- clinical_patient_updated[order(clinical_patient_updated$PATIENT_ID), ]

# Create derived variables
patient_orderd <- patient_orderd %>%
  mutate(
    AGE_CATEGORY = case_when(
      AGE > 60 ~ "Elder",
      AGE < 18 ~ "Child",
      TRUE     ~ "Young"
    ),
    SEX               = as.factor(SEX),
    RISK_CYTO_updated = as.factor(RISK_CYTO_updated),
    OS_STATUS         = as.factor(OS_STATUS)
  )

# Subset excluding "N.D." risk category
filtered_data <- patient_orderd %>% filter(RISK_CYTO_updated != "N.D.")

# ---------------------------- BAR PLOTS ------------------------------

# 1. Frequency of ELN risk categories
p_risk_freq <- ggplot(filtered_data, aes(x = RISK_CYTO_updated)) +
  geom_bar(width = 0.4, fill = "#74C9BC") +
  labs(title = "Frequency of ELN Risk Categories", x = "ELN Risk Category", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 2. ELN risk categories stratified by age
p_risk_age <- ggplot(filtered_data, aes(x = RISK_CYTO_updated, fill = AGE_CATEGORY)) +
  geom_bar(position = "fill", width = 0.4) +
  labs(title = "Distribution of ELN Risk Categories by Age Group",
       x = "ELN Risk Category", y = "Proportion", fill = "Age Category") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 3. ELN risk categories stratified by sex
p_risk_sex <- ggplot(filtered_data, aes(x = RISK_CYTO_updated, fill = SEX)) +
  geom_bar(position = "fill", width = 0.4) +
  labs(title = "Distribution of ELN Risk Categories by Sex",
       x = "ELN Risk Category", y = "Proportion", fill = "Sex") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 4. Patient distribution by sex
p_sex <- ggplot(patient_orderd, aes(x = SEX)) +
  geom_bar(width = 0.4, fill = "#6AB1D6") +
  labs(title = "Frequency of Patients by Sex", x = "Sex", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 5. Patient distribution by age category
p_age <- ggplot(patient_orderd, aes(x = AGE_CATEGORY)) +
  geom_bar(width = 0.4, fill = "#FBBC70") +
  labs(title = "Frequency of Patients by Age Category", x = "Age Category", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# 6. Patient distribution by ethnicity
p_race <- ggplot(patient_orderd, aes(x = RACE)) +
  geom_bar(width = 0.4, fill = "#CD6E94") +
  labs(title = "Frequency of Patients by Ethnicity", x = "Ethnicity", y = "Count") +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 30, hjust = 1))

# ---------------------------- BOXPLOTS -------------------------------

# 1. Age distribution by ELN risk
bp_age_risk <- ggplot(filtered_data, aes(x = RISK_CYTO_updated, y = AGE, fill = RISK_CYTO_updated)) +
  geom_boxplot(width = 0.4) +
  labs(title = "Age Distribution by ELN Risk Category", x = "ELN Risk", y = "Age") +
  scale_fill_brewer(palette = "Pastel1") +
  stat_compare_means(method = "kruskal.test",
                     label.y = max(filtered_data$AGE, na.rm = TRUE) + 5, size = 6) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "none")

# 2. Overall survival by ELN risk
bp_os_risk <- ggplot(filtered_data, aes(x = RISK_CYTO_updated, y = OS_MONTHS, fill = RISK_CYTO_updated)) +
  geom_boxplot(width = 0.4) +
  labs(title = "Overall Survival by ELN Risk Category", x = "ELN Risk", y = "OS (Months)") +
  scale_fill_brewer(palette = "Pastel2") +
  stat_compare_means(method = "kruskal.test",
                     label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE) + 10, size = 6) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5), legend.position = "none")

# 3. Overall survival by sex
bp_os_sex <- ggplot(patient_orderd, aes(x = SEX, y = OS_MONTHS, fill = SEX)) +
  geom_boxplot(width = 0.4) +
  labs(title = "Overall Survival by Sex", x = "Sex", y = "OS (Months)") +
  scale_fill_manual(values = c("Male" = "#4D7EAB", "Female" = "#D276A7")) +
  stat_compare_means(method = "kruskal.test",
                     label.y = max(filtered_data$OS_MONTHS, na.rm = TRUE) + 10, size = 6) +
  theme_minimal(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5))

# ----------------------- KAPLAN–MEIER PLOTS --------------------------

# Prepare data
filtered_data_complete <- filtered_data %>%
  filter(complete.cases(OS_MONTHS, OS_STATUS, RISK_CYTO_updated, RACE, SEX, AGE_CATEGORY)) %>%
  mutate(
    OS_STATUS = ifelse(OS_STATUS %in% c("1", "1:DECEASED"), 1, 0),
    OS_STATUS = as.numeric(OS_STATUS),
    SEX = as.factor(SEX),
    RACE = as.factor(RACE),
    AGE_CATEGORY = factor(AGE_CATEGORY, levels = c("Child", "Young", "Elder")),
    RISK_CYTO_updated = factor(RISK_CYTO_updated, levels = c("Favorable", "Intermediate", "Adverse"))
  )

# 1. By ELN Risk
fit_risk <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ RISK_CYTO_updated, data = filtered_data_complete)
km_risk <- ggsurvplot(fit_risk, data = filtered_data_complete,
                      pval = TRUE, title = "Kaplan–Meier by ELN Risk",
                      xlab = "Time (months)", ylab = "Survival Probability",
                      legend.title = "", legend.labs = levels(filtered_data_complete$RISK_CYTO_updated),
                      ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_risk)

# 2. By Sex
fit_sex <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ SEX, data = filtered_data_complete)
km_sex <- ggsurvplot(fit_sex, data = filtered_data_complete,
                     pval = TRUE, title = "Kaplan–Meier by Sex",
                     xlab = "Time (months)", ylab = "Survival Probability",
                     legend.title = "", legend.labs = levels(filtered_data_complete$SEX),
                     ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_sex)

# 3. By Age Category
fit_age <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ AGE_CATEGORY, data = filtered_data_complete)
km_age <- ggsurvplot(fit_age, data = filtered_data_complete,
                     pval = TRUE, title = "Kaplan–Meier by Age Category",
                     xlab = "Time (months)", ylab = "Survival Probability",
                     legend.title = "", legend.labs = levels(filtered_data_complete$AGE_CATEGORY),
                     ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_age)

# 4. By Ethnicity (excluding [Not Available])
filtered_data_ethnicity <- filtered_data_complete %>%
  filter(RACE != "[Not Available]") %>%
  mutate(Ethnicity_Clean = gsub("^MERGED_ETHNICITY=", "", RACE),
         Ethnicity_Clean = factor(Ethnicity_Clean))

fit_ethnicity <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ Ethnicity_Clean, data = filtered_data_ethnicity)
km_ethnicity <- ggsurvplot(fit_ethnicity, data = filtered_data_ethnicity,
                           pval = TRUE, title = "Kaplan–Meier by Ethnicity",
                           xlab = "Time (months)", ylab = "Survival Probability",
                           legend.title = "", legend.labs = levels(filtered_data_ethnicity$Ethnicity_Clean),
                           ggtheme = theme_bw(base_size = 16) + theme(plot.title = element_text(hjust = 0.5)))
print(km_ethnicity)

# ------------------------ CHI-SQUARE TESTS ---------------------------

# 1. Sex vs ELN Risk
tab_sex <- table(patient_orderd$SEX, patient_orderd$RISK_CYTO_updated)
sex_chisq <- chisq.test(tab_sex)
print(sex_chisq)

# 2. Race vs ELN Risk
tab_race <- table(patient_orderd$RACE, patient_orderd$RISK_CYTO_updated)
race_chisq <- chisq.test(tab_race)
print(race_chisq)

