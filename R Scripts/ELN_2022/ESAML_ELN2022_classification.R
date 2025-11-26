# ================================================================
# ELN 2022 risk classification from Cytogenetics + mutGenes fields
#
# Cohort : TCGA-LAML
# Input : processed_Phenotype.csv
# Usage : Rscript 01_ESAML_ELN2022_classification.R [infile] [outfile]
#
# If arguments are omitted:
#   infile  = "~/Documents/AML_Analysis/ESAML/Data/processed_Phenotype.csv"
#   Output : <input>_ELN2022.csv  (adds ELN_2022_risk column)
#
#
# Author : Hasini Gammune
# ================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
})

# ---------- Resolve input / output paths ----------

default_in  <- "~/Documents/AML_Analysis/ESAML/Data/processed_Phenotype.csv"

args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 1) {
  in_file <- args[1]
} else {
  in_file <- default_in
}

if (length(args) >= 2) {
  out_file <- args[2]
} else {
  # auto-generate: foo.csv -> foo_ELN.csv
  out_file <- sub("\\.csv$", "_ELN.csv", in_file)
}

cat("Input file : ", in_file,  "\n")
cat("Output file: ", out_file, "\n\n")

# ---------- Load data ----------

df <- read_csv(in_file, show_col_types = FALSE)

# Ensure required columns exist
required_cols <- c("Cytogenetics", "mutGenes")
if (!all(required_cols %in% colnames(df))) {
  stop("Input file must contain columns: ", paste(required_cols, collapse = ", "))
}

# ---------- ELN 2022 classification function ----------

eln2022_risk_from_strings <- function(cyto, mut) {
  # --- local helpers ---
  norm_txt <- function(x) {
    x <- ifelse(is.na(x), "", x)
    x <- tolower(gsub("\\s+", " ", x))
    x
  }
  has <- function(txt, pattern) {
    stringr::str_detect(txt, stringr::regex(pattern, ignore_case = TRUE))
  }
  has_any <- function(txt, patterns) {
    has(txt, paste0("(", paste(patterns, collapse = ")|("), ")"))
  }
  # match a loss like -7 or −7 with safe boundaries
  loss_pat <- function(n) {
    paste0("(?:(?<=^)|(?<=[\\s\\(]))[\\-−]\\s*", n, "(?=$|[^0-9])")
  }
  
  cyto_raw <- norm_txt(cyto)
  mut      <- norm_txt(mut)
  
  # --- Pre-clean cytogenetics text (karyotype) ---
  cyto <- stringr::str_replace_all(cyto_raw, "\\[(\\s*[^\\]]+\\s*)\\]", "")  # remove [x/y], [cp20], etc.
  cyto <- stringr::str_replace_all(cyto, "[,/]", " ")                        # normalize commas/slashes (KEEP ';')
  
  # remove obvious constitutional sex-chromosome findings
  constitutional_patterns <- c(
    "mos\\s*47,\\s*xxy", "47,\\s*xxy", "mos\\s*47,\\s*xyy", "47,\\s*xyy",
    "mos\\s*45,\\s*x",   "45,\\s*x",   "mos\\s*47,\\s*xxx","47,\\s*xxx",
    "\\b46,\\s*xy\\b",   "\\b46,\\s*xx\\b",
    "mos\\s*46,\\s*xy",  "mos\\s*46,\\s*xx"
  )
  for (p in constitutional_patterns) {
    cyto <- stringr::str_replace_all(cyto, stringr::regex(p, ignore_case = TRUE), "")
  }
  cyto <- stringr::str_squish(cyto)
  
  # If both missing/empty, return NA
  if (cyto == "" && mut == "") return(NA_character_)
  
  # ---- Cytogenetics (named favorable lesions) ----
  # Accept ; or , or space between the two numbers
  t_8_21 <- has(cyto, "t\\(\\s*8\\s*[,;\\s]\\s*21\\s*\\)")
  inv16  <- has_any(cyto, c(
    "inv\\(\\s*16\\s*\\)",
    "t\\(\\s*16\\s*[,;\\s]\\s*16\\s*\\)"
  ))
  t_9_11 <- has(cyto, "t\\(\\s*9\\s*[,;\\s]\\s*11\\s*\\)")
  
  # RUNX1–RUNX1T1-equivalent insertions: ins(21;8) or ins(8;21)
  ins_21_8 <- has_any(
    cyto,
    c(
      "ins\\(\\s*21\\s*[,;\\s]\\s*8\\s*\\)",
      "ins\\(\\s*8\\s*[,;\\s]\\s*21\\s*\\)"
    )
  )
  
  # ---- Explicit adverse losses (robust) ----
  del7q_7 <- has_any(cyto, c("del\\(\\s*7[qp]?\\s*\\)", loss_pat("7"),  "monosomy\\s*7"))
  del5q_5 <- has_any(cyto, c("del\\(\\s*5[qp]?\\s*\\)", loss_pat("5"),  "monosomy\\s*5"))
  abn17p  <- has_any(cyto, c("abn\\(\\s*17p\\s*\\)","del\\(\\s*17p\\s*\\)", loss_pat("17")))
  
  # ---- Other adverse rearrangements ----
  t_6_9    <- has_any(cyto, c("t\\(\\s*6\\s*[,;\\s]\\s*9\\s*\\)",  "dek::?nup214"))
  bcr_abl1 <- has_any(cyto, c("t\\(\\s*9\\s*[,;\\s]\\s*22\\s*\\)", "bcr::?abl1"))
  t_8_16   <- has_any(cyto, c("t\\(\\s*8\\s*[,;\\s]\\s*16\\s*\\)", "kat6a::?crebbp","moz"))
  inv3_t3  <- has_any(cyto, c("inv\\(\\s*3\\s*\\)", "t\\(\\s*3\\s*[,;\\s]\\s*3\\s*\\)", "3q26"))
  mecom_re <- has_any(cyto, c("mecom\\s*\\(evi1\\).*rearranged", "evi1"))
  t_3_21   <- has_any(cyto, c("t\\(\\s*3\\s*[,;\\s]\\s*21\\s*\\)", "runx1::?mecom"))
  
  # ---- KMT2A-specific handling ----
  # ELN 2022: t(9;11) -> Intermediate; other KMT2A-rearrangements -> Adverse
  t_6_11   <- has(cyto, "t\\(\\s*6\\s*[,;\\s]\\s*11\\s*\\)")
  t_10_11  <- has(cyto, "t\\(\\s*10\\s*[,;\\s]\\s*11\\s*\\)")
  t_11_19  <- has(cyto, "t\\(\\s*11\\s*[,;\\s]\\s*19\\s*\\)")
  t_19_11  <- has(cyto, "t\\(\\s*19\\s*[,;\\s]\\s*11\\s*\\)")
  
  kmt2a_specific_adverse <- (t_6_11 | t_10_11 | t_11_19 | t_19_11) & !t_9_11
  
  kmt2a_any          <- has_any(cyto, c("kmt2a","11q23"))
  kmt2a_re_not_9_11  <- kmt2a_any & !t_9_11
  
  # ---- Multiple monosomies (adverse if ≥2 losses) ----
  mono_count <- stringr::str_count(
    cyto,
    stringr::regex(
      "(?:(?<=^)|(?<=[\\s\\(]))[\\-−]\\s*(?:[1-9]|1[0-9]|2[0-2])(?=$|[^0-9])",
      ignore_case = TRUE
    )
  )
  multi_monosomy <- mono_count >= 2
  
  complex       <- has_any(cyto, c("complex karyotype", "\\bcomplex\\b"))
  monosomal_lit <- has_any(cyto, c("monosomal karyotype","\\bmonosomal\\b"))
  
  adverse_cyto <- del5q_5 | del7q_7 | abn17p | multi_monosomy |
    t_6_9 | bcr_abl1 | inv3_t3 | t_8_16 | mecom_re | t_3_21 |
    complex | monosomal_lit |
    kmt2a_specific_adverse | kmt2a_re_not_9_11
  
  # ---- Mutations ----
  npm1      <- has(mut, "\\bnpm1\\b")
  flt3_itd  <- has_any(mut, c("flt3[-_ ]?itd","itd\\b.*flt3","flt3\\b.*itd"))
  tp53      <- has(mut, "\\btp53\\b")
  mds_genes <- has_any(
    mut,
    c("\\basxl1\\b","\\bbcor\\b","\\bezh2\\b","\\brunx1\\b",
      "\\bsf3b1\\b","\\bsrsf2\\b","\\bstag2\\b","\\bu2af1\\b","\\bzrsr2\\b")
  )
  cebpa_bzip_or_biallelic <- has_any(
    mut,
    c(
      "cebpa.*bzip","bzip.*cebpa","in[- ]?frame.*bzip.*cebpa",
      "cebpa.*biallelic","biallelic.*cebpa","double[- ]?mut.*cebpa","dm[- ]?cebpa"
    )
  )
  
  # INV(16) reported in mutation column (safety net)
  inv16_mut <- has(mut, "inv\\(\\s*16\\s*\\)")
  
  adverse_gene <- tp53 | mds_genes
  
  # ---- Favorable rules ----
  favorable <- (t_8_21 | ins_21_8 | inv16 | inv16_mut) |
    (npm1 & !flt3_itd) |
    cebpa_bzip_or_biallelic
  
  # ---- Adverse overrides & special precedence ----
  npm1_plus_adverse <- npm1 & adverse_cyto
  adverse_raw       <- adverse_cyto | adverse_gene | npm1_plus_adverse
  
  # special handling for t(9;11) (KMT2A::MLLT3) – intermediate, not adverse,
  # unless overridden by strong adverse features; keep your original logic:
  t911_overrides <- t_9_11 & !adverse_cyto & !tp53 & mds_genes
  adverse <- ifelse(t911_overrides, FALSE, adverse_raw)
  
  # ---- Intermediate explicit ----
  intermediate_explicit <- (npm1 & flt3_itd) | (flt3_itd & !adverse) | t_9_11
  
  # ---- Final classification ----
  dplyr::case_when(
    adverse              ~ "Adverse",
    favorable            ~ "Favorable",
    intermediate_explicit ~ "Intermediate",
    TRUE                 ~ NA_character_
  )
}

# ---------- Apply classification ----------

df <- df %>%
  mutate(
    Cytogenetics   = ifelse(is.na(Cytogenetics), "", Cytogenetics),
    mutGenes       = ifelse(is.na(mutGenes), "", mutGenes),
    ELN_2022_risk  = mapply(eln2022_risk_from_strings, Cytogenetics, mutGenes)
  )

# Optional quick sanity check (commented for GitHub cleanliness)
# table(df$ELN_2022_risk, useNA = "ifany")

# ---------- Save output ----------
write_csv(df, out_file)
cat("✅ ELN 2022 classification completed and saved to:\n", out_file, "\n")
