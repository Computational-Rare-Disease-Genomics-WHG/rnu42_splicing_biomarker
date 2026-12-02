#!/usr/bin/env Rscript
# =============================================================================
# export_supplementary_tables_xlsx.R
# Builds the paper's supplementary tables straight from their sources: writes
# one CSV per table and bundles them into one workbook, one sheet per table.
#
#   Table S1  insT candidate events      (strict feature selection candidate table,
#                                         concordant events only)
#   Table S2  insT signature             (K=11 LASSO sites)
#   Table S3  Stem III candidate events  (strict feature selection candidate table,
#                                         concordant events only)
#   Table S4  Stem III signature         (K=6 LASSO sites)
#   Table S5  iPSC validation            (concordant insT candidate events x 4 DIVs;
#                                         scripts/export_table_s4_ipsc.R)
#
# The candidate and signature tables come from airlock exports downloaded into
# data/splicing_signature/strict_featsel_export/:
#   documents_20261105/  export 3852171732744273920: insT signature
#   documents_20261202/  Export Q: Stem III signature + both candidate tables
#                        (the candidate tables used by every local script)
#
# Outputs (outputs/strict_featsel/supplementary_tables/):
#   Table_S1_insT_candidate_events.csv, Table_S2_insT_signature.csv,
#   Table_S3_stemIII_candidate_events.csv, Table_S4_stemIII_signature.csv,
#   Table_S5_ipsc_validation.csv, supplementary_tables.xlsx (each sheet has a
#   "Table Sn. ..." title in row 1; edit `titles` below to change them)
#
# Run from project root: Rscript scripts/export_supplementary_tables_xlsx.R
# =============================================================================

suppressPackageStartupMessages({
  library(openxlsx)
  library(readr)
})

EXPORT_ROOT  <- "data/splicing_signature/strict_featsel_export"
INST_SIG_DIR <- file.path(EXPORT_ROOT, "documents_20261105")
EXPORT_Q_DIR <- file.path(EXPORT_ROOT, "documents_20261202")
OUT_DIR      <- "outputs/strict_featsel/supplementary_tables"
OUT_XLSX     <- file.path(OUT_DIR, "supplementary_tables.xlsx")

sources <- c(
  Table_S1 = file.path(EXPORT_Q_DIR, "a5ss_candidate_table_insT.csv"),
  Table_S2 = file.path(INST_SIG_DIR, "insT_signature_export.csv"),
  Table_S3 = file.path(EXPORT_Q_DIR, "a5ss_candidate_table_stemIII.csv"),
  Table_S4 = file.path(EXPORT_Q_DIR, "stemIII_signature_export.csv"),
  Table_S5 = "outputs/strict_featsel/table_s4_ipsc.csv")
out_names <- c(
  Table_S1 = "Table_S1_insT_candidate_events.csv",
  Table_S2 = "Table_S2_insT_signature.csv",
  Table_S3 = "Table_S3_stemIII_candidate_events.csv",
  Table_S4 = "Table_S4_stemIII_signature.csv",
  Table_S5 = "Table_S5_ipsc_validation.csv")
# Candidate tables are limited to events with the same direction of change in
# both cohorts (concordant), the pool the signatures were selected from; the
# all-TRUE concordant column is then dropped.
CONCORDANT_ONLY <- c("Table_S1", "Table_S3")
# Title written in row 1 of each workbook sheet (data start at row 3). CSVs
# carry the data only.
titles <- c(
  Table_S1 = "Table S1. Concordant candidate alternative 5′ splice site events for the n.64_65insT (T-loop) signature",
  Table_S2 = "Table S2. n.64_65insT (T-loop) splicing signature: 11 events with direction and weight",
  Table_S3 = "Table S3. Concordant candidate alternative 5′ splice site events for the Stem III signature",
  Table_S4 = "Table S4. Stem III splicing signature: 6 events with direction and weight",
  Table_S5 = "Table S5. n.64_65insT (T-loop) candidate events in iPSC-derived neurons across differentiation")

missing <- sources[!file.exists(sources)]
if (length(missing))
  stop("Supplementary table source(s) not found:\n  ", paste(missing, collapse = "\n  "))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
wb <- createWorkbook()
for (sheet in names(sources)) {
  df <- read_csv(sources[[sheet]], show_col_types = FALSE)
  if (sheet %in% CONCORDANT_ONLY) {
    stopifnot("concordant column missing or NA" = "concordant" %in% names(df) && !anyNA(df$concordant))
    df <- df[df$concordant, setdiff(names(df), "concordant")]
  }
  write_csv(df, file.path(OUT_DIR, out_names[[sheet]]))
  addWorksheet(wb, sheet)
  writeData(wb, sheet, titles[[sheet]], startRow = 1, startCol = 1)
  addStyle(wb, sheet, createStyle(textDecoration = "bold", fontSize = 12), rows = 1, cols = 1)
  writeData(wb, sheet, df, startRow = 3, headerStyle = createStyle(textDecoration = "bold"))
  freezePane(wb, sheet, firstActiveRow = 4)
  setColWidths(wb, sheet, cols = seq_len(ncol(df)), widths = "auto")
  cat(sprintf("%s: %d rows, %d cols (from %s)\n", sheet, nrow(df), ncol(df), sources[[sheet]]))
}

# The signature tables must match the signature flags in the candidate tables
s1 <- read_csv(sources[["Table_S1"]], show_col_types = FALSE)
s2 <- read_csv(sources[["Table_S2"]], show_col_types = FALSE)
s3 <- read_csv(sources[["Table_S3"]], show_col_types = FALSE)
s4 <- read_csv(sources[["Table_S4"]], show_col_types = FALSE)
stopifnot(
  "Table S2 events differ from Table S1's insT signature flags" =
    setequal(s2$event_id, s1$event_id[s1$is_insT_Tloop_signature & s1$concordant]),
  "Table S4 events differ from Table S3's Stem III signature flags" =
    setequal(s4$event_id, s3$event_id[s3$is_stemIII_signature & s3$concordant]))

saveWorkbook(wb, OUT_XLSX, overwrite = TRUE)
cat(sprintf("\nSaved: %s\n", OUT_XLSX))
