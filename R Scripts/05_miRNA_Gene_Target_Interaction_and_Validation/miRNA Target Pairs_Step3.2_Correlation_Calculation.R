# =============================================================================
# MIRNA–GENE TARGET PAIRS | TCGA-LAML CORRELATION ANALYSIS
# =============================================================================
# Description:
# Calculate Spearman correlations for 16 predefined miRNA–gene pairs using
# matched TCGA-LAML expression data from ELN-2022 Favorable/Adverse patients.
# Expression values are transformed as log2(CPM + 1). Save correlation plots
# and report rho and p-values for each pair.
# Note: The predefined pairs are plotted without additional rho/p-value filtering.

# 01 | LOAD PACKAGES AND SET PATHS -------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
})

data_dir <- "/Data"
out_root <- "/Output/miRNA Target Pairs_Step3.2_Correlation_Calculation"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# 02 | LOAD EXPRESSION AND CLINICAL DATA -------------------------------------
clin <- read.csv(file.path(data_dir, "TCGA_clinical_updated_ELN2022.csv"))
gene <- read.table(
  file.path(data_dir, "Gene_expression_sub.txt"),
  header = TRUE, sep = "\t", check.names = FALSE
)
rownames(gene) <- gene[[1]]
gene <- na.omit(gene)

mirna <- read.table(
  file.path(data_dir, "miRNA_cpm_TCGA_sub.txt"),
  header = TRUE, row.names = 1, sep = "\t", quote = "", check.names = FALSE
)
mirna <- na.omit(mirna)

# 03 | MATCH PATIENT IDS AND PREPARE MATRICES --------------------------------
gene_id <- sub("^TCGA\\.", "", colnames(gene))
mirna_id <- sub("^TCGA\\.AB\\.(\\d+)\\.\\d+[A-Z]$", "\\1", colnames(mirna))
clin$short_id <- sub("^TCGA-AB-", "", clin$PATIENT_ID)

keep <- clin$short_id[clin$ELN_2022_risk %in% c("Adverse", "Favorable")]
keep <- keep[keep %in% gene_id & keep %in% mirna_id]
if (!length(keep)) stop("No patients shared by the gene and miRNA tables.")
cat("Patients used:", length(keep), "\n")

gene_mat <- as.matrix(gene[, match(keep, gene_id), drop = FALSE])
mirna_mat <- as.matrix(mirna[, match(keep, mirna_id), drop = FALSE])

if (is.null(rownames(gene_mat)) || anyDuplicated(rownames(gene_mat))) {
  stop("Gene expression table must have unique gene names as row names.")
}

# 04 | DEFINE SPEARMAN CORRELATION AND PLOTTING FUNCTION ---------------------
plot_corr <- function(gene_name, mirna_row) {
  if (!gene_name %in% rownames(gene_mat)) stop("Missing gene: ", gene_name)
  if (!mirna_row %in% rownames(mirna_mat)) stop("Missing miRNA: ", mirna_row)
  
  mir_label <- sub("\\|.*$", "", mirna_row)
  df <- data.frame(
    x = log2(as.numeric(gene_mat[gene_name, ]) + 1),
    y = log2(as.numeric(mirna_mat[mirna_row, ]) + 1)
  )
  
  ct <- suppressWarnings(cor.test(df$x, df$y, method = "spearman", exact = FALSE))
  p_txt <- if (ct$p.value < 0.001) {
    formatC(ct$p.value, format = "e", digits = 2)
  } else {
    as.character(signif(ct$p.value, 3))
  }
  
  plot <- ggplot(df, aes(x = x, y = y)) +
    geom_point(color = "blue", alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", formula = y ~ x, color = "red",
                fill = "grey70", linewidth = 1.3) +
    labs(
      title = paste0(gene_name, " vs ", mir_label,
                     "\nSpearman rho = ", round(unname(ct$estimate), 3)),
      x = expression(log[2]("Gene Expression (CPM + 1)")),
      y = expression(log[2]("miRNA Expression (CPM + 1)")),
      caption = ""
    ) +
    theme_minimal(base_size = 15) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 15),
      plot.caption = element_text(size = 9, color = "grey40")
    )
  
  ggsave(
    filename = file.path(out_root, paste0(gene_name, "_vs_", mir_label, "_correlation.tiff")),
    plot = plot, width = 6, height = 5, dpi = 300, device = "tiff", bg = "white"
  )
  
  data.frame(gene = gene_name, miRNA = mir_label,
             rho = unname(ct$estimate), p_value = ct$p.value)
}

# 05 | DEFINE FINAL MIRNA–GENE TARGET PAIRS ----------------------------------
pairs <- list(
  c("APOE", "hsa-miR-32-5p|hsa-mir-32"),
  c("C1QBP", "hsa-miR-125a-3p|hsa-mir-125a"),
  c("CCDC57", "hsa-miR-26a-5p|hsa-mir-26a-1"),
  c("CXCL3", "hsa-miR-99b-5p|hsa-mir-99b"),
  c("DEPDC7", "hsa-miR-942-5p|hsa-mir-942"),
  c("FHL2", "hsa-miR-32-5p|hsa-mir-32"),
  c("FHL2", "hsa-miR-3613-5p|hsa-mir-3613"),
  c("FHL2", "hsa-miR-181a-5p|hsa-mir-181a-1"),
  c("HMGA2", "hsa-miR-32-5p|hsa-mir-32"),
  c("HMGA2", "hsa-miR-181a-5p|hsa-mir-181a-1"),
  c("IRF8", "hsa-miR-1260a|hsa-mir-1260a"),
  c("IRF8", "hsa-miR-181a-5p|hsa-mir-181a-1"),
  c("MDH2", "hsa-miR-942-5p|hsa-mir-942"),
  c("MDH2", "hsa-miR-125a-3p|hsa-mir-125a"),
  c("MLEC", "hsa-miR-3613-5p|hsa-mir-3613"),
  c("MLEC", "hsa-miR-181a-3p|hsa-mir-181a-1")
)

# 06 | GENERATE CORRELATION PLOTS AND REPORT RESULTS -------------------------
corr_table <- do.call(rbind, lapply(pairs, function(pair) {
  plot_corr(pair[1], pair[2])
}))

print(corr_table)

