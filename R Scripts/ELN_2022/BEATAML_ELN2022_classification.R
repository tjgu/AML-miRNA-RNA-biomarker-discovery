# ================================================================
# ELN 2022 risk classification from Cytogenetics + Mutations fields
#
# Cohort : BEATAML2.0
#
# Input  : data_clinical_patient_orderd_BAML_All.csv
# Output : <input>_ELN2022.csv
#          (adds ELN_2022_risk using cytogenetics + mutations)
#
# Usage  : Rscript 01_BEATAML_ELN2022_classification.R [infile] [outfile]
#   - If arguments are omitted:
#       infile  = "~/Documents/AML_Analysis/BEATAML/Data/data_clinical_patient_orderd_BAML_All.csv"
#       outfile = "~/Documents/AML_Analysis/ELN2022/BEATAML_clinical_updated_ELN2022.csv"
#
# Author : Hasini Gammune
# ================================================================


# ================================================================
# (REFERENCE ONLY – NOT EXECUTED HERE)
# How data_clinical_patient_orderd_BAML_All.csv was generated
#
# 1) Read and clean the BEAT-AML clinical file
#    clinical_patient <- read.csv("beataml2_wv1to4_clinical.csv")
#
#    # Remove rows without dbgap_rnaseq_sample
#    clinical_patient <- clinical_patient[
#      !is.na(clinical_patient$dbgap_rnaseq_sample) &
#        clinical_patient$dbgap_rnaseq_sample != "",
#    ]
#
# 2) Construct PATIENT_ID and SAMPLE_ID
#    # PATIENT_ID: "BA" + dbgap_subject_id + "." + last 5 chars of dbgap_rnaseq_sample
#    clinical_patient$PATIENT_ID <- paste0(
#      "BA",
#      clinical_patient$dbgap_subject_id, ".",
#      substr(clinical_patient$dbgap_rnaseq_sample, 3, 7)
#    )
#
#    # Reorder columns to put PATIENT_ID first
#    clinical_patient <- clinical_patient[
#      , c("PATIENT_ID", setdiff(names(clinical_patient), "dbgap_subject_id"))
#    ]
#
#    # Drop last column (original dbgap_subject_id if still present)
#    clinical_patient <- clinical_patient[, -ncol(clinical_patient)]
#
#    # Use dbgap_rnaseq_sample as SAMPLE_ID (trimming last character)
#    clinical_patient$SAMPLE_ID <- sub(
#      ".$", "", clinical_patient$dbgap_rnaseq_sample
#    )
#
#    # Reorder to keep PATIENT_ID and SAMPLE_ID first
#    clinical_patient <- clinical_patient[
#      , c(
#          "PATIENT_ID", "SAMPLE_ID",
#          setdiff(names(clinical_patient), c("PATIENT_ID", "SAMPLE_ID"))
#        )
#    ]
#
# 3) Order by PATIENT_ID and derive clinical covariates
#    patient_orderd <- clinical_patient[
#      order(clinical_patient$PATIENT_ID),
#    ]
#
#    patient_orderd <- patient_orderd %>%
#      dplyr::mutate(
#        AGE_CATEGORY = dplyr::case_when(
#          ageAtDiagnosis > 60 ~ "Elder",
#          ageAtDiagnosis < 18 ~ "Child",
#          TRUE               ~ "Young"
#        ),
#        inferred_sex = as.factor(inferred_sex),
#        ELN2017      = as.factor(ELN2017),
#        vitalStatus  = as.factor(vitalStatus),
#        # Convert OS from days to months
#        overallSurvival = round(overallSurvival / 30.44, 2)
#      )
#
#    # Rename OS columns
#    colnames(patient_orderd)[
#      colnames(patient_orderd) == "vitalStatus"
#    ] <- "OS_STATUS"
#    colnames(patient_orderd)[
#      colnames(patient_orderd) == "overallSurvival"
#    ] <- "OS_MONTHS"
#
# 4) Filter out Non-AML and pediatric cases
#    filtered_data <- patient_orderd %>%
#      dplyr::filter(!ELN2017 %in% c("NonAML")) %>%
#      dplyr::filter(AGE_CATEGORY != "Child")
#
# 5) Merge ethnicity fields into MERGED_ETHNICITY
#    filtered_data$MERGED_ETHNICITY <- ifelse(
#      !is.na(filtered_data$inferred_ethnicity) &
#        filtered_data$inferred_ethnicity != "",
#      filtered_data$inferred_ethnicity,
#      ifelse(
#        !is.na(filtered_data$reportedRace) &
#          filtered_data$reportedRace != "",
#        filtered_data$reportedRace,
#        filtered_data$reportedEthnicity
#      )
#    )
#
# 6) Save the processed BEAT-AML clinical file
#    write.csv(
#      filtered_data,
#      file = "data_clinical_patient_orderd_BAML_All.csv",
#      row.names = FALSE
#    )
#
# The resulting file (data_clinical_patient_orderd_BAML_All.csv)
# is the input to this script.
# ================================================================


suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
})

# ---------- Resolve input / output paths ----------

default_in  <- "~/Documents/AML_Analysis/BEATAML/Data/data_clinical_patient_orderd_BAML_All.csv"
default_out <- "~/Documents/AML_Analysis/ELN2022/BEATAML_clinical_updated_ELN2022.csv"

args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 1) {
  in_file <- args[1]
} else {
  in_file <- default_in
}

if (length(args) >= 2) {
  out_file <- args[2]
} else {
  # if input is the default, keep your original default_out
  if (identical(in_file, default_in)) {
    out_file <- default_out
  } else {
    out_file <- sub("\\.csv$", "_ELN2022.csv", in_file)
  }
}

cat("Input file : ", in_file,  "\n")
cat("Output file: ", out_file, "\n\n")

# ---------- Load data ----------

df <- read_csv(in_file, show_col_types = FALSE)

# Basic column check (you can relax this if needed)
required_cols <- c(
  "PATIENT_ID",
  "variantSummary",
  "NPM1",
  "FLT3.ITD",
  "RUNX1",
  "ASXL1",
  "TP53",
  "CEBPA_Biallelic",
  "karyotype",
  "otherCytogenetics",
  "consensusAMLFusions"
)
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# ================================================================
# ELN 2022 classifier
# (same core logic as TCGA script, adapted for BEAT-AML fields)
# ================================================================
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
  cyto <- stringr::str_replace_all(cyto_raw, "\\[(\\s*[^\\]]+\\s*)\\]", "")   # remove [x/y], [cp20], etc.
  cyto <- stringr::str_replace_all(cyto, "[,/]", " ")                         # normalize commas/slashes (KEEP ';')
  
  # remove obvious constitutional sex-chromosome findings
  constitutional_patterns <- c(
    "mos\\s*47,\\s*xxy","47,\\s*xxy","mos\\s*47,\\s*xyy","47,\\s*xyy",
    "mos\\s*45,\\s*x","45,\\s*x","mos\\s*47,\\s*xxx","47,\\s*xxx",
    "\\b46,\\s*xy\\b","\\b46,\\s*xx\\b","mos\\s*46,\\s*xy","mos\\s*46,\\s*xx"
  )
  for (p in constitutional_patterns) {
    cyto <- stringr::str_replace_all(cyto, stringr::regex(p, ignore_case = TRUE), "")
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
  
  # ---- Explicit adverse losses ----
  del7q_7 <- has_any(cyto, c("del\\(\\s*7[qp]?\\s*\\)", loss_pat("7"),  "monosomy\\s*7"))
  del5q_5 <- has_any(cyto, c("del\\(\\s*5[qp]?\\s*\\)", loss_pat("5"),  "monosomy\\s*5"))
  abn17p  <- has_any(cyto, c("abn\\(\\s*17p\\s*\\)","del\\(\\s*17p\\s*\\)", loss_pat("17")))
  
  # ---- Other adverse rearrangements ----
  t_6_9    <- has_any(cyto, c("t\\(\\s*6\\s*[,;\\s]\\s*9\\s*\\)","dek::?nup214"))
  bcr_abl1 <- has_any(cyto, c("t\\(\\s*9\\s*[,;\\s]\\s*22\\s*\\)","bcr::?abl1"))
  t_8_16   <- has_any(cyto, c("t\\(\\s*8\\s*[,;\\s]\\s*16\\s*\\)","kat6a::?crebbp","moz"))
  inv3_t3  <- has_any(cyto, c("inv\\(\\s*3\\s*\\)","t\\(\\s*3\\s*[,;\\s]\\s*3\\s*\\)","3q26"))
  mecom_re <- has_any(cyto, c("mecom\\s*\\(evi1\\).*rearranged","evi1"))
  
  # ---- KMT2A::MLLT3 (t(9;11)) special handling ----
  kmt2a_mllt3_code <- has_any(
    cyto_code,
    c(
      "kmt2a\\s*[-:]*\\s*mllt3",
      "mllt3\\s*[-:]*\\s*kmt2a"
    )
  )
  kmt2a_mllt3_kary <- has_any(
    cyto,
    c(
      "kmt2a\\s*[-:]*\\s*mllt3",
      "mllt3\\s*[-:]*\\s*kmt2a"
    )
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
    c(
      "mll translocation",
      "kmt2a translocation"
    )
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
  complex_karyo <- has_any(cyto, c("complex karyotype","\\bcomplex\\b"))
  monosomal_lit <- has_any(cyto, c("monosomal karyotype","\\bmonosomal\\b"))
  
  adverse_cyto <- del5q_5 | del7q_7 | abn17p | multi_monosomy |
    t_6_9 | bcr_abl1 | inv3_t3 | t_8_16 | mecom_re |
    complex_karyo | monosomal_lit |
    kmt2a_specific_adverse | kmt2a_re_not_mllt3 | mll_trans_other
  
  # ---- Cytogenetic_code_other-based fusions ----
  runx1_runx1t1_code <- has_any(
    cyto_code,
    c(
      "runx1\\s*[-:]*\\s*runx1t1",
      "runx1t1\\s*[-:]*\\s*runx1"
    )
  )
  cbfb_myh11_code <- has_any(
    cyto_code,
    c(
      "cbfb\\s*[-:]*\\s*myh11",
      "myh11\\s*[-:]*\\s*cbfb"
    )
  )
  pml_rara_code <- has_any(
    cyto_code,
    c(
      "pml\\s*[-:]*\\s*rara",
      "rara\\s*[-:]*\\s*pml",
      "pml\\s*rara"
    )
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
    c(
      "flt3[-_]?itd",
      "itd[-_]?flt3"
    )
  )
  
  # Any FLT3 mention
  flt3_any <- has(mut, "\\bflt3\\b")
  
  tp53 <- has(mut, "\\btp53\\b")
  
  # RUNX1 point mutation (exclude fusions)
  runx1_point_mut <- has(mut, "\\brunx1\\b") & !runx1_runx1t1_code
  
  # ---- MDS genes ----
  # Raw presence of any MDS gene (regardless of NPM1)
  mds_genes_any <- has_any(mut, c(
    "\\basxl1\\b","\\bbcor\\b","\\bezh2\\b",
    "\\bsf3b1\\b","\\bsrsf2\\b","\\bstag2\\b",
    "\\bu2af1\\b","\\bzrsr2\\b"
  )) | runx1_point_mut
  
  # Adverse only when they DON'T co-occur with NPM1
  mds_genes_adverse <- mds_genes_any & !npm1
  
  strong_adverse_genes <- tp53
  adverse_gene_or_text <- strong_adverse_genes | mds_genes_adverse
  
  # CEBPA: bZIP/biallelic patterns …
  cebpa_bzip_or_biallelic <- has_any(mut, c(
    "cebpa.*bzip","bzip.*cebpa","in[- ]?frame.*bzip.*cebpa",
    "cebpa.*biallelic","biallelic.*cebpa",
    "double[- ]?mut.*cebpa","dm[- ]?cebpa"
  ))
  # … PLUS: any CEBPA mutation at all is considered favorable
  cebpa_any       <- has(mut, "\\bcebpa\\b")
  cebpa_favorable <- cebpa_any | cebpa_bzip_or_biallelic
  
  # ---- PML–RARA / APL flag ----
  apl_pml_rara <- t_15_17 | pml_rara_code
  
  # ---- Favorable lesions (core-binding factor etc.) ----
  runx1_runx1t1_kary <- has_any(
    cyto,
    c(
      "runx1\\s*[-:]*\\s*runx1t1",
      "runx1t1\\s*[-:]*\\s*runx1"
    )
  )
  cbfb_myh11_kary <- has_any(
    cyto,
    c(
      "cbfb\\s*[-:]*\\s*myh11",
      "myh11\\s*[-:]*\\s*cbfb"
    )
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

# ================================================================
# Build mut_str and cytogenetic fields for ELN 2022
# ================================================================

df <- df %>%
  mutate(
    variantSummary_clean = ifelse(is.na(variantSummary), "", variantSummary),
    variantSummary_clean = str_replace_all(variantSummary_clean, "\\|", " "),
    variantSummary_clean = str_replace_all(variantSummary_clean, ";", " "),
    variantSummary_clean = str_squish(variantSummary_clean),
    
    mut_str = paste(
      ifelse(NPM1 == "positive", "NPM1", ""),
      ifelse(`FLT3.ITD` == "positive", "FLT3-ITD", ""),
      ifelse(!is.na(RUNX1), "RUNX1", ""),
      ifelse(!is.na(ASXL1), "ASXL1", ""),
      ifelse(!is.na(TP53), "TP53", ""),
      ifelse(!is.na(CEBPA_Biallelic), "CEBPA", ""),
      variantSummary_clean,
      sep = " "
    ) |>
      stringr::str_squish()
  )

# Cytogenetics: combine karyotype + otherCytogenetics + consensusAMLFusions

df <- df %>%
  mutate(
    cyto_for_eln      = dplyr::coalesce(karyotype, ""),
    cyto_code_for_eln = dplyr::coalesce(otherCytogenetics, ""),
    cyto_code_for_eln = ifelse(
      is.na(consensusAMLFusions) | consensusAMLFusions == "",
      cyto_code_for_eln,
      paste(cyto_code_for_eln, consensusAMLFusions, sep = "; ")
    )
  )

# ================================================================
# Apply ELN 2022 classifier
# ================================================================
df <- df %>%
  mutate(
    ELN_2022_risk = mapply(
      eln2022_risk_from_strings,
      cyto            = cyto_for_eln,
      cyto_code_other = cyto_code_for_eln,
      mut             = mut_str,
      SIMPLIFY        = TRUE
    )
  )

# Optional sanity check
# table(df$ELN_2022_risk, useNA = "ifany")

# ================================================================
# Save output
# ================================================================
write_csv(df, out_file)
cat("✅ ELN 2022 classification completed and saved to:\n", out_file, "\n")
