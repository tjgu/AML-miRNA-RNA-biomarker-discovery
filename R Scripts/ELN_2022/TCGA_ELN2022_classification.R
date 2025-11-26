# ================================================================
# ELN 2022 risk classification from Cytogenetics + Mutations fields
#
# Cohort : TCGA-LAML
# Input  : TCGA_Clinical_update.csv
# Output : <input>_ELN2022.csv  (adds ELN_2022_risk column)
#
# Usage  : Rscript 01_TCGA_ELN2022_classification.R [infile] [outfile]
#   - If arguments are omitted:
#       infile  = "~/Documents/AML_Analysis/ELN2022/TCGA_Clinical_update.csv"
#       outfile = infile with "_ELN2022" appended before ".csv"
#
# Author : Hasini Gammune
# ================================================================


# ================================================================
# (REFERENCE ONLY – NOT EXECUTED HERE)
# How TCGA_Clinical_update.csv was generated
#
# 1) Start from updated clinical patient data
#    - Read the Excel file with updated clinical information:
#        clinical_patient_updated <- readxl::read_excel(
#          "data_clinical_patient_update_06-11-2024.xlsx"
#        )
#    - Order patients by PATIENT_ID and derive additional covariates:
#        patient_ordered <- clinical_patient_updated[order(
#          clinical_patient_updated$PATIENT_ID
#        ), ]
#
#        patient_ordered <- patient_ordered %>%
#          dplyr::mutate(
#            AGE_CATEGORY = dplyr::case_when(
#              AGE > 60  ~ "Elder",
#              AGE < 18  ~ "Child",
#              TRUE      ~ "Young"
#            ),
#            SEX             = as.factor(SEX),
#            FAB             = as.factor(FAB),
#            RISK_CYTO_updated = as.factor(RISK_CYTO_updated),
#            OS_STATUS       = as.factor(OS_STATUS)
#          )
#
# 2) Read and filter mutation data (MAF-like file)
#    - Load the mutation file:
#        Mutation_df <- read.table(
#          "~/Documents/AML_Analysis/ELN2022/TCGA_SV/data_mutations.txt",
#          sep   = "\t",
#          header = TRUE,
#          stringsAsFactors = FALSE,
#          quote = ""
#        )
#
#    - Remove variants with consequences unlikely to affect protein:
#        remove_terms <- c(
#          "3_prime_UTR_variant",
#          "5_prime_UTR_variant",
#          "downstream_gene_variant",
#          "intron_variant",
#          "non_coding_transcript_exon_variant",
#          "synonymous_variant",
#          "upstream_gene_variant",
#          "non_coding_transcript_exon_variant,non_coding_transcript_variant",
#          "intron_variant,non_coding_transcript_variant",
#          ""
#        )
#
#        Mutation_df_filtered <- Mutation_df %>%
#          dplyr::filter(!Consequence %in% remove_terms)
#
# 3) Recode FLT3 variants into FLT3-ITD vs FLT3-TKD
#    - Using Variant_Type or more detailed variant annotations:
#        Mutation_df_filtered <- Mutation_df_filtered %>%
#          dplyr::mutate(
#            Hugo_Symbol = dplyr::if_else(
#              Hugo_Symbol == "FLT3",
#              dplyr::if_else(
#                Variant_Type == "SNP",
#                "FLT3-TKD",      # point mutation in TKD (e.g., D835)
#                "FLT3-ITD"       # non-SNP alterations (internal tandem duplication)
#              ),
#              Hugo_Symbol
#            )
#          )
#
#    - (If desired, additional filtering for CEBPA inframe events can be
#       performed before or after this step.)
#
# 4) Collapse mutation list per sample
#    - Keep only sample ID and gene symbol:
#        sub <- Mutation_df_filtered[, c(
#          "Hugo_Symbol", "Matched_Norm_Sample_Barcode"
#        )]
#
#    - Remove missing or empty sample IDs:
#        sub <- sub %>%
#          dplyr::filter(
#            Matched_Norm_Sample_Barcode != "",
#            !is.na(Matched_Norm_Sample_Barcode)
#          )
#
#    - Group by sample and collapse unique genes into a comma-separated string:
#        gene_list_by_sample <- sub %>%
#          dplyr::group_by(Matched_Norm_Sample_Barcode) %>%
#          dplyr::summarise(
#            Hugo_Symbols = paste(unique(Hugo_Symbol), collapse = ",")
#          ) %>%
#          dplyr::rename(
#            PATIENT_ID = Matched_Norm_Sample_Barcode,
#            Mutations  = Hugo_Symbols
#          )
#
# 5) Merge clinical and mutation data
#    - Merge with the ordered clinical data so all patients are retained:
#        merged_df <- patient_ordered %>%
#          dplyr::left_join(gene_list_by_sample, by = "PATIENT_ID")
#
#    - Save the merged file:
#        readr::write_csv(
#          merged_df,
#          "~/Documents/AML_Analysis/ELN2022/TCGA_Clinical_update.csv"
#        )
#
# The resulting file (TCGA_Clinical_update.csv) is the input to this script.
# ================================================================


suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
})

# ---------- Resolve input / output paths ----------

default_in <- "~/Documents/AML_Analysis/ELN2022/TCGA_Clinical_update.csv"
args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 1) {
  in_file <- args[1]
} else {
  in_file <- default_in
}

if (length(args) >= 2) {
  out_file <- args[2]
} else {
  # foo.csv -> foo_ELN2022.csv
  out_file <- sub("\\.csv$", "_ELN2022.csv", in_file)
}

cat("Input file : ", in_file,  "\n")
cat("Output file: ", out_file, "\n\n")

# ---------- Load data ----------

df <- read_csv(in_file, show_col_types = FALSE)

# Ensure required columns exist
required_cols <- c("CYTOGENETICS", "Mutations", "CYTOGENETIC_CODE_OTHER")
if (!all(required_cols %in% colnames(df))) {
  stop(
    "Input file must contain columns: ",
    paste(required_cols, collapse = ", ")
  )
}

# ---------- ELN 2022 classification function ----------

eln2022_risk_from_strings <- function(cyto, cyto_code_other, mut) {
  # --- helpers ---
  norm_txt <- function(x) {
    x <- ifelse(is.na(x), "", x)
    tolower(gsub("\\s+", " ", x))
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
  
  cyto_raw      <- norm_txt(cyto)
  cyto_code_raw <- norm_txt(cyto_code_other)
  mut           <- norm_txt(mut)   # mutations only
  
  # --- Pre-clean cytogenetics text (karyotype) ---
  cyto <- stringr::str_replace_all(
    cyto_raw, "\\[(\\s*[^\\]]+\\s*)\\]", ""
  )  # remove [x/y], [cp20], etc.
  cyto <- stringr::str_replace_all(cyto, "[,/]", " ")  # normalize commas/slashes (KEEP ';')
  
  # remove obvious constitutional sex-chromosome findings
  constitutional_patterns <- c(
    "mos\\s*47,\\s*xxy", "47,\\s*xxy", "mos\\s*47,\\s*xyy", "47,\\s*xyy",
    "mos\\s*45,\\s*x",   "45,\\s*x",   "mos\\s*47,\\s*xxx", "47,\\s*xxx",
    "\\b46,\\s*xy\\b",   "\\b46,\\s*xx\\b",
    "mos\\s*46,\\s*xy",  "mos\\s*46,\\s*xx"
  )
  for (p in constitutional_patterns) {
    cyto <- stringr::str_replace_all(
      cyto, stringr::regex(p, ignore_case = TRUE), ""
    )
  }
  cyto      <- stringr::str_squish(cyto)
  cyto_code <- stringr::str_squish(cyto_code_raw)
  
  # If completely empty, return NA
  if (cyto == "" & cyto_code == "" & mut == "") return(NA_character_)
  
  # ---- Cytogenetics (named lesions from karyotype) ----
  # Accept ; or , or space between the two numbers
  t_8_21 <- has(cyto, "t\\(\\s*8\\s*[,;\\s]\\s*21\\s*\\)")
  
  # inv(16)(p13q22) / t(16;16)(p13;q22) -> Favorable (CBFB::MYH11)
  inv16 <- has_any(
    cyto,
    c(
      "inv\\(\\s*16\\s*\\)",                      # generic inv(16)
      "inv\\(\\s*16\\s*\\)\\(p13q22\\)",          # inv(16)(p13q22)
      "inv\\(\\s*16\\s*\\)\\(p13;q22\\)",         # inv(16)(p13;q22)
      "t\\(\\s*16\\s*[,;\\s]\\s*16\\s*\\)",       # t(16;16)
      "t\\(\\s*16\\s*[,;\\s]\\s*16\\s*\\)\\(p13;q22\\)" # t(16;16)(p13;q22)
    )
  )
  
  t_9_11 <- has(cyto, "t\\(\\s*9\\s*[,;\\s]\\s*11\\s*\\)")
  
  # APL t(15;17) detection (karyotype)
  t_15_17 <- has_any(
    cyto,
    c(
      "t\\(\\s*15\\s*[,;\\s]\\s*17\\s*\\)",
      "t\\(\\s*17\\s*[,;\\s]\\s*15\\s*\\)"
    )
  )
  
  # RUNX1–RUNX1T1-equivalent insertions: ins(21;8) or ins(8;21) in karyotype
  ins_21_8 <- has_any(
    cyto,
    c(
      "ins\\(\\s*21\\s*[,;\\s]\\s*8\\s*\\)",
      "ins\\(\\s*8\\s*[,;\\s]\\s*21\\s*\\)"
    )
  )
  
  # ---- Explicit adverse losses (robust) from karyotype ----
  del7q_7 <- has_any(
    cyto,
    c("del\\(\\s*7[qp]?\\s*\\)", loss_pat("7"), "monosomy\\s*7")
  )
  del5q_5 <- has_any(
    cyto,
    c("del\\(\\s*5[qp]?\\s*\\)", loss_pat("5"), "monosomy\\s*5")
  )
  abn17p  <- has_any(
    cyto,
    c("abn\\(\\s*17p\\s*\\)", "del\\(\\s*17p\\s*\\)", loss_pat("17"))
  )
  
  # ---- Other adverse rearrangements from karyotype ----
  t_6_9    <- has_any(cyto, c("t\\(\\s*6\\s*[,;\\s]\\s*9\\s*\\)", "dek::?nup214"))
  bcr_abl1 <- has_any(cyto, c("t\\(\\s*9\\s*[,;\\s]\\s*22\\s*\\)", "bcr::?abl1"))
  t_8_16   <- has_any(cyto, c("t\\(\\s*8\\s*[,;\\s]\\s*16\\s*\\)", "kat6a::?crebbp", "moz"))
  inv3_t3  <- has_any(
    cyto,
    c("inv\\(\\s*3\\s*\\)", "t\\(\\s*3\\s*[,;\\s]\\s*3\\s*\\)", "3q26")
  )
  mecom_re <- has_any(
    cyto,
    c("mecom\\s*\\(evi1\\).*rearranged", "evi1")
  )
  
  # ---- KMT2A::MLLT3 (t(9;11)) special handling ----
  kmt2a_mllt3_code <- has_any(
    cyto_code,
    c("kmt2a\\s*[-:]*\\s*mllt3", "mllt3\\s*[-:]*\\s*kmt2a")
  )
  kmt2a_mllt3_kary <- has_any(
    cyto,
    c("kmt2a\\s*[-:]*\\s*mllt3", "mllt3\\s*[-:]*\\s*kmt2a")
  )
  # Treat any of these as the same biological entity as t(9;11)
  kmt2a_mllt3 <- t_9_11 | kmt2a_mllt3_code | kmt2a_mllt3_kary
  
  # ---- KMT2A-specific handling (other rearrangements) ----
  t_6_11  <- has(cyto, "t\\(\\s*6\\s*[,;\\s]\\s*11\\s*\\)")
  t_10_11 <- has(cyto, "t\\(\\s*10\\s*[,;\\s]\\s*11\\s*\\)")
  t_11_19 <- has(cyto, "t\\(\\s*11\\s*[,;\\s]\\s*19\\s*\\)")
  t_19_11 <- has(cyto, "t\\(\\s*19\\s*[,;\\s]\\s*11\\s*\\)")
  
  kmt2a_any <- has_any(cyto, c("kmt2a","11q23")) |
    has_any(cyto_code, c("kmt2a","11q23"))
  
  # explicit adverse KMT2A partners (not MLLT3)
  kmt2a_specific_adverse <- (t_6_11 | t_10_11 | t_11_19 | t_19_11) & !kmt2a_mllt3
  
  # generic KMT2A/11q23 rearrangement text -> adverse unless clearly MLLT3
  kmt2a_re_not_mllt3 <- kmt2a_any & !kmt2a_mllt3
  
  # generic "MLL/KMT2A translocation" text (adverse unless clearly MLLT3)
  mll_trans_text <- has_any(
    cyto_code,
    c("mll translocation", "kmt2a translocation")
  )
  mll_trans_other <- mll_trans_text & !kmt2a_mllt3
  
  # ---- Multiple monosomies (adverse if ≥2 losses) ----
  mono_count <- stringr::str_count(
    cyto,
    stringr::regex(
      "(?:(?<=^)|(?<=[\\s\\(]))[\\-−]\\s*(?:[1-9]|1[0-9]|2[0-2])(?=$|[^0-9])",
      ignore_case = TRUE
    )
  )
  multi_monosomy <- mono_count >= 2
  
  # Karyotype text for complex / monosomal
  complex_karyo <- has_any(
    cyto,
    c("complex karyotype", "\\bcomplex\\b")
  )
  monosomal_lit <- has_any(
    cyto,
    c("monosomal karyotype","\\bmonosomal\\b")
  )
  
  adverse_cyto <- del5q_5 | del7q_7 | abn17p | multi_monosomy |
    t_6_9 | bcr_abl1 | inv3_t3 | t_8_16 | mecom_re |
    complex_karyo | monosomal_lit |
    kmt2a_specific_adverse | kmt2a_re_not_mllt3 | mll_trans_other
  
  # ---- Cytogenetic_code_other-based fusions ----
  runx1_runx1t1_code <- has_any(
    cyto_code,
    c("runx1\\s*[-:]*\\s*runx1t1", "runx1t1\\s*[-:]*\\s*runx1")
  )
  cbfb_myh11_code <- has_any(
    cyto_code,
    c("cbfb\\s*[-:]*\\s*myh11", "myh11\\s*[-:]*\\s*cbfb")
  )
  pml_rara_code <- has_any(
    cyto_code,
    c("pml\\s*[-:]*\\s*rara", "rara\\s*[-:]*\\s*pml", "pml\\s*rara")
  )
  
  # ---- Text label for intermediate cytogenetic risk ----
  intermediate_cyto_text <- has_any(
    cyto_code,
    c(
      "intermediate risk cytogenetic abnormality",
      "intermediate-risk cytogenetic abnormality"
    )
  )
  
  # ---- Mutations / Mutation column ----
  npm1 <- has(mut, "\\bnpm1\\b")
  
  # FLT3-ITD from text (e.g. "FLT3-ITD", "FLT3_ITD")
  flt3_itd <- has_any(
    mut,
    c("flt3[-_]?itd", "itd[-_]?flt3")
  )
  
  # Any FLT3 mention
  flt3_any <- has(mut, "\\bflt3\\b")
  
  tp53 <- has(mut, "\\btp53\\b")
  
  # RUNX1 point mutation (exclude fusions)
  runx1_point_mut <- has(mut, "\\brunx1\\b") & !runx1_runx1t1_code
  
  # ---- MDS genes ----
  # Raw presence of any MDS gene (regardless of NPM1)
  mds_genes_any <- has_any(
    mut,
    c(
      "\\basxl1\\b","\\bbcor\\b","\\bezh2\\b",
      "\\bsf3b1\\b","\\bsrsf2\\b","\\bstag2\\b",
      "\\bu2af1\\b","\\bzrsr2\\b"
    )
  ) | runx1_point_mut
  
  # Adverse only when they DON'T co-occur with NPM1
  mds_genes_adverse <- mds_genes_any & !npm1
  
  strong_adverse_genes <- tp53
  adverse_gene_or_text <- strong_adverse_genes | mds_genes_adverse
  
  # CEBPA: bZIP/biallelic patterns …
  cebpa_bzip_or_biallelic <- has_any(
    mut,
    c(
      "cebpa.*bzip","bzip.*cebpa","in[- ]?frame.*bzip.*cebpa",
      "cebpa.*biallelic","biallelic.*cebpa",
      "double[- ]?mut.*cebpa","dm[- ]?cebpa"
    )
  )
  # … PLUS: any CEBPA mutation at all is considered favorable
  cebpa_any       <- has(mut, "\\bcebpa\\b")
  cebpa_favorable <- cebpa_any | cebpa_bzip_or_biallelic
  
  # ---- PML–RARA / APL flag ----
  apl_pml_rara <- t_15_17 | pml_rara_code
  
  # ---- Favorable lesions (core-binding factor etc.) ----
  runx1_runx1t1_kary <- has_any(
    cyto,
    c("runx1\\s*[-:]*\\s*runx1t1", "runx1t1\\s*[-:]*\\s*runx1")
  )
  cbfb_myh11_kary <- has_any(
    cyto,
    c("cbfb\\s*[-:]*\\s*myh11", "myh11\\s*[-:]*\\s*cbfb")
  )
  
  runx1_runx1t1_fusion <- t_8_21 | ins_21_8 | runx1_runx1t1_code | runx1_runx1t1_kary
  cbfb_myh11_fusion    <- inv16 | cbfb_myh11_code | cbfb_myh11_kary
  
  # *** NPM1 / FLT3-ITD / CEBPA logic ***
  favorable_core <- runx1_runx1t1_fusion | cbfb_myh11_fusion |
    (npm1 & !flt3_itd) | cebpa_favorable
  
  # ---- Adverse overrides & KMT2A::MLLT3 precedence ----
  npm1_plus_adverse_cyto <- npm1 & adverse_cyto
  adverse_raw            <- adverse_cyto | adverse_gene_or_text | npm1_plus_adverse_cyto
  
  # KMT2A::MLLT3 / t(9;11) stays Intermediate when only MDS genes present,
  # and NO TP53 and NO strong adverse cytogenetics.
  kmt2a_mllt3_mds_only <- kmt2a_mllt3 & mds_genes_any &
    !strong_adverse_genes & !adverse_cyto
  
  adverse <- ifelse(kmt2a_mllt3_mds_only, FALSE, adverse_raw)
  
  # ---- Intermediate explicit ----
  # - NPM1 + FLT3-ITD → Intermediate
  # - NPM1 wild-type + FLT3-ITD → Intermediate by default IF not adverse
  # - KMT2A::MLLT3 / t(9;11) → Intermediate
  intermediate_explicit <- (npm1 & flt3_itd) |
    (!npm1 & flt3_itd & !adverse) |
    kmt2a_mllt3
  
  # ---- Final classification ----
  dplyr::case_when(
    apl_pml_rara           ~ "Favorable",   # APL (PML–RARA) always favorable
    adverse                ~ "Adverse",
    favorable_core         ~ "Favorable",
    intermediate_explicit  ~ "Intermediate",
    intermediate_cyto_text ~ "Intermediate",  # text fallback
    TRUE                   ~ NA_character_
  )
}

# ---------- Apply classification ----------

df <- df %>%
  mutate(
    CYTOGENETICS           = ifelse(is.na(CYTOGENETICS), "", CYTOGENETICS),
    CYTOGENETIC_CODE_OTHER = ifelse(is.na(CYTOGENETIC_CODE_OTHER), "", CYTOGENETIC_CODE_OTHER),
    Mutations              = ifelse(is.na(Mutations), "", Mutations),
    ELN_2022_risk          = mapply(
      eln2022_risk_from_strings,
      CYTOGENETICS,
      CYTOGENETIC_CODE_OTHER,
      Mutations
    )
  )

# Optional quick sanity check (uncomment if needed)
# print(table(df$ELN_2022_risk, useNA = "ifany"))

# ---------- Save output ----------

write_csv(df, out_file)
cat("✅ ELN 2022 classification completed and saved to:\n", out_file, "\n")
