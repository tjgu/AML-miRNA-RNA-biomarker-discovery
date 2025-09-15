############################################################
# Correlation Analysis of miRNA:Gene Pairs (TCGA-LAML)
# Author: Hasini Gammune, Ph.D.
#
# Description:
#   - Load and preprocess TCGA gene and miRNA expression data
#   - Identify significant genes and miRNAs for analysis
#   - Compute spearman correlations for predefined miRNA–gene pairs
#   - Apply log2 transformation and remove outliers
#   - Summarize correlations and p-values
#   - Generate scatterplots with regression lines
#   - Generate violin plots for expression by ELN risk categories
#
# Output:
#   - Correlation summary tables:
#       * cor_summary_all.csv
#       * cor_summary_high_corr.csv
#   - Correlation scatterplots (.tiff) in ~/Documents/Integration/Results/Correlation_plots/
#   - Violin plots of expression (.tiff) in ~/Documents/Integration/Results/GE_Vs_miRNA/
############################################################

# ---- Load libraries ----
library(dplyr)
library(ggplot2)
library(gridExtra)
library(patchwork)


# ----------------------------
# Load gene expression data
# ----------------------------
gene_expression <- read.csv(
  "~/Documents/AML_Analysis/TCGA/Results/Cox_Regression/expression_merged_clinical.csv", 
  row.names = 1
)

# Extract available genes
gene_columns <- setdiff(
  colnames(gene_expression), 
  c("OS_MONTHS", "OS_STATUS", "AGE_CATEGORY", "RISK_CYTO_updated", "FAB", "OS_Status")
)

significant_genes <- c(
  "MLEC", "FHL2", "HMGA2", "MDH2", "APOE", "GNL3", "ZNF793",
  "C1QBP", "DEPDC7", "IRF8", "RNF182", "CCDC57"
)
available_genes <- intersect(significant_genes, gene_columns)

GE_TCGA <- gene_expression[, c("RISK_CYTO_updated", available_genes)]

# ----------------------------
# Load miRNA expression data
# ----------------------------
microRNA <- read.table(
  "~/Documents/miRNA/TCGA/Data/miRNA_cpm(>1)_TCGA.txt", 
  header = TRUE, row.names = 1
)

# Load patient ID mapping
patient_orderd <- read.csv("~/Documents/miRNA/TCGA/Data/data_clinical_patient_orderd.csv")
id_mapping <- patient_orderd %>%
  mutate(short_id = gsub("TCGA-AB-", "", PATIENT_ID)) %>%
  select(short_id, PATIENT_ID)

# Map column names to patient IDs
short_ids <- sub("TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(microRNA))
new_colnames <- id_mapping$PATIENT_ID[match(short_ids, id_mapping$short_id)]
colnames(microRNA) <- new_colnames

microRNA_TCGA <- as.data.frame(microRNA)

# Select significant miRNAs
significant_miRNA <- c(
  "hsa-miR-26a-5p|hsa-mir-26a-1",
  "hsa-miR-3613-5p|hsa-mir-3613",
  "hsa-miR-942-5p|hsa-mir-942",
  "hsa-miR-32-5p|hsa-mir-32",
  "hsa-miR-1260a|hsa-mir-1260a",
  "hsa-miR-181a-3p|hsa-mir-181a-1",
  "hsa-miR-197-3p|hsa-mir-197"
)

miRNA_TCGA_sel <- microRNA_TCGA[row.names(microRNA_TCGA) %in% significant_miRNA, ]
miRNA_TCGA <- data.frame(
  t(miRNA_TCGA_sel[, colnames(miRNA_TCGA_sel) %in% row.names(GE_TCGA)])
)
colnames(miRNA_TCGA) <- make.names(colnames(miRNA_TCGA))

# ----------------------------
# Load gene–miRNA pairs
# ----------------------------
pairs_df <- read.csv(
  "~/Documents/Integration/GE_miRNA_pairs_withagesex.csv", 
  header = TRUE
)[, c("gene_name", "mirna_name")]
colnames(pairs_df) <- c("Gene", "miRNA")

# ----------------------------
# Utility: remove outliers
# ----------------------------
remove_outliers <- function(x) {
  Q1 <- quantile(x, 0.25, na.rm = TRUE)
  Q3 <- quantile(x, 0.75, na.rm = TRUE)
  IQR_val <- Q3 - Q1
  lower <- Q1 - 1.5 * IQR_val
  upper <- Q3 + 1.5 * IQR_val
  return(x >= lower & x <= upper)
}

# ----------------------------
# Output directories
# ----------------------------
output_dir1 <- "~/Documents/Integration/Results/Correlation_plots"
output_dir2 <- "~/Documents/Integration/Results/GE_Vs_miRNA"
output_dir3 <- "~/Documents/Integration/Results"

if (!dir.exists(output_dir1)) dir.create(output_dir1, recursive = TRUE)
if (!dir.exists(output_dir2)) dir.create(output_dir2, recursive = TRUE)
if (!dir.exists(output_dir3)) dir.create(output_dir3, recursive = TRUE)

# ----------------------------
# Correlation analysis
# ----------------------------
cor_summary <- data.frame(Gene = character(),
                          miRNA = character(),
                          Correlation = numeric(),
                          P_Value = numeric(),
                          stringsAsFactors = FALSE)

high_corr_data <- list()

for (i in 1:nrow(pairs_df)) {
  gene <- pairs_df$Gene[i]
  mir <- pairs_df$miRNA[i]
  
  if (!(gene %in% colnames(GE_TCGA)) || !(mir %in% colnames(miRNA_TCGA))) next
  
  df <- data.frame(
    gene_expr = GE_TCGA[[gene]],
    mir_expr  = miRNA_TCGA[[mir]]
  )
  rownames(df) <- rownames(GE_TCGA)
  
  df <- na.omit(df)
  if (nrow(df) < 10) next
  
  df$log_gene <- log2(df$gene_expr + 1)
  df$log_mir  <- log2(df$mir_expr + 1)
  
  df_filtered <- df[remove_outliers(df$log_gene) & remove_outliers(df$log_mir), ]
  if (nrow(df_filtered) < 10) next
  
  cor_val <- cor(df_filtered$log_gene, df_filtered$log_mir)
  test_result <- cor.test(df_filtered$log_gene, df_filtered$log_mir, method = "spearman")
  p_val <- signif(test_result$p.value, 3)
  
  cor_summary <- rbind(cor_summary, data.frame(
    Gene = gene, miRNA = mir, Correlation = round(cor_val, 2), P_Value = p_val
  ))
  
  if (abs(cor_val) > 0.08) {
    df_filtered$Risk <- GE_TCGA[rownames(df_filtered), "RISK_CYTO_updated"]
    high_corr_data[[paste0(gene, "_", mir)]] <- list(data = df_filtered, cor = cor_val, pval = p_val)
  }
}

# Save results
write.csv(cor_summary, file.path(output_dir3, "cor_summary_all.csv"), row.names = FALSE)
high_cor_summary <- subset(cor_summary, abs(Correlation) > 0.08)
write.csv(high_cor_summary, file.path(output_dir3, "cor_summary_high_corr.csv"), row.names = FALSE)

# ----------------------------
# Plotting for high-correlation pairs
# ----------------------------
for (name in names(high_corr_data)) {
  df_filtered <- high_corr_data[[name]]$data
  cor_val <- high_corr_data[[name]]$cor
  p_val <- high_corr_data[[name]]$pval
  
  split_name <- strsplit(name, "_")[[1]]
  gene <- split_name[1]
  mir <- paste(split_name[-1], collapse = "_")
  
  # Correlation scatterplot
  p <- ggplot(df_filtered, aes(x = log_gene, y = log_mir)) +
    geom_point(color = "blue", alpha = 0.7) +
    geom_smooth(method = "lm", color = "red", se = TRUE) +
    labs(
      title = paste0(gene, " vs ", mir,
                     "\nspearman Correlation = ", round(cor_val, 3),
                     " (p = ", signif(p_val, 3), ")"),
      x = expression(log[2]("Gene Expression (CPM)")),
      y = expression(log[2]("miRNA Expression (CPM)"))
    ) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, size = 16))
  
  ggsave(file.path(output_dir1, paste0(gene, "_vs_", mir, "_correlation.tiff")),
         plot = p, width = 6, height = 5, dpi = 300)
  
  # Violin plots
  p_gene <- ggplot(df_filtered, aes(x = Risk, y = log_gene, fill = Risk)) +
    geom_violin(trim = FALSE) +
    stat_summary(fun = mean, geom = "crossbar", width = 1, color = "red", linewidth = 0.3) +
    labs(title = paste0("Gene: ", gene), y = expression(log[2]("Gene Expression")), x = "") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
  
  p_mir <- ggplot(df_filtered, aes(x = Risk, y = log_mir, fill = Risk)) +
    geom_violin(trim = FALSE) +
    stat_summary(fun = mean, geom = "crossbar", width = 1, color = "red", linewidth = 0.3) +
    labs(title = paste0("miRNA: ", mir), y = expression(log[2]("miRNA Expression")), x = "") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
  
  combined_violin <- p_mir + p_gene + plot_layout(ncol = 2)
  ggsave(file.path(output_dir2, paste0(gene, "_", mir, "_high_corr_violin.tiff")),
         plot = combined_violin, width = 8, height = 5, dpi = 300)
}
