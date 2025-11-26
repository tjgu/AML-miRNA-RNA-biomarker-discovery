############################################################
# Descriptive Analysis of GAML Clinical & miRNA Data
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Load and clean clinical metadata
#   - Define histological groups
#   - Subset clinical + miRNA samples to matched metadata
#   - Generate descriptive plots of histological groups
############################################################

# ---- Load packages ----
library(readxl)
library(dplyr)
library(ggplot2)
library(gridExtra)

# ---- Paths ----
setwd("~/Documents/miRNA/GAML/Data")
out_dir <- "~/Documents/miRNA/GAML/Results/Descriptive_Analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load and clean clinical data ----
clinical_data <- read_excel("phs000159_patient_and_sample_Info.v15.xlsx")

clinical_data_updated <- clinical_data %>%
  filter(
    !grepl("xenograft|secondary|tAML", HISTOLOGICAL_TYPE, ignore.case = TRUE),
    !HISTOLOGICAL_TYPE %in% c(
      "Myeloproliferative Neoplasm",
      "mediastinal nonseminomatous germ cell tumor",
      "AML FAB M7: acute megakaryoblastic leukemia",
      "hematopoietic stem cell"
    )
  ) %>%
  mutate(HISTOLOGICAL_GROUP = case_when(
    grepl("normal", HISTOLOGICAL_TYPE, ignore.case = TRUE)    ~ "Normal",
    grepl("primary", HISTOLOGICAL_TYPE, ignore.case = TRUE)   ~ "Primary Tumor",
    grepl("relapse", HISTOLOGICAL_TYPE, ignore.case = TRUE)   ~ "Relapse",
    grepl("remission", HISTOLOGICAL_TYPE, ignore.case = TRUE) ~ "Remission",
    grepl("MDS", HISTOLOGICAL_TYPE, ignore.case = TRUE)       ~ "MDS",
    grepl("tumor", HISTOLOGICAL_TYPE, ignore.case = TRUE)     ~ "Tumor",
    TRUE ~ HISTOLOGICAL_TYPE
  ))

# Save cleaned clinical data
write.csv(clinical_data_updated, "clinical_data_updated.csv", row.names = FALSE)

# ---- Match metadata with miRNA ----
miRNA <- read.table("miRNA_cpm(>1)_GAML.txt", header = TRUE, row.names = 1)
meta_data <- read.csv("meta_data.csv", header = TRUE)
meta_sub <- meta_data[meta_data$Run %in% colnames(miRNA), ]

clinical_data_sub <- clinical_data_updated %>%
  filter(SAMPID %in% meta_sub$Sample.Name)

# ---- Plots ----
p1 <- ggplot(clinical_data_sub, aes(x = HISTOLOGICAL_GROUP)) +
  geom_bar(width = 0.4, fill = "#6AB1D6") +
  labs(title = "Histological Groups", x = "Histological Group", y = "Count") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

p2 <- ggplot(clinical_data_sub, aes(x = HISTOLOGICAL_GROUP, fill = IS_TUMOR)) +
  geom_bar(width = 0.4, position = "fill") +
  labs(title = "Histological Groups with Tumor Status",
       x = "Histological Group", y = "Proportion", fill = "Is Tumor") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

# Save plots
ggsave(file.path(out_dir, "Histological_Groups_Barplot.tiff"), plot = p1, width = 8, height = 5, dpi = 300)
ggsave(file.path(out_dir, "Histological_Groups_TumorStatus.tiff"), plot = p2, width = 8, height = 5, dpi = 300)
ggsave(file.path(out_dir, "Histological_Groups_SideBySide.tiff"),
       plot = grid.arrange(p1, p2, ncol = 2), width = 10, height = 5, dpi = 300)

# ---- Save matched miRNA + clinical data ----
meta_removed <- meta_sub %>% filter(Sample.Name %in% clinical_data_sub$SAMPID)
microRNA <- miRNA[, colnames(miRNA) %in% meta_removed$Run]
clinical_data_ordered <- clinical_data_sub[match(meta_removed$Sample.Name, clinical_data_sub$SAMPID), ]

write.table(microRNA, file = "~/Documents/miRNA/GAML/Results/Summary_tables/miRNA_cleaned.txt",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(clinical_data_ordered, file = "~/Documents/miRNA/GAML/Results/Summary_tables/clinical_GAML.txt",
            sep = "\t", quote = FALSE, col.names = NA)
