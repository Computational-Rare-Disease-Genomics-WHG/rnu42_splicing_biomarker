#!/usr/bin/env Rscript
# =============================================================================
# dev_cohort_read_depth.R
# Per-sample sequencing depth for the 44 GEL whole-blood development samples
# (11 ReNU cases + 33 matched controls), for a supplementary table.
#
# Sample order and IDs follow the rMATS run (gel:case:N = Nth BAM in the b1
# file, gel:control:N = Nth BAM in the b2 file; as build_psi_matrix.R and
# make_sample_genotype.R). Platekey = the folder containing each BAM. QC
# metrics come from the GEL rnaseq_qc_metrics table via the control manifest
# (get_control_manifest.py; cases are not excluded from it), falling back to
# the QC-fail manifest.
#
# Columns (export table): sample label, group (ReNU case / matched control),
#   total reads, mapping rate, duplicate rate of mapped reads, rRNA rate,
#   mapped unique reads (= total x mapping rate x (1 - duplicate rate)).
# No participant IDs, platekeys or variants in the export table.
#
# Inputs:
#   data/renu_11_cases_paths.txt, data/renu_11_cases_control_paths.txt
#   data/control_manifest.csv (+ data/qcfail_manifest.csv if present)
#   data/sample_genotype.csv
# Outputs:
#   outputs/dev_cohort_read_depth.csv            (export table, no IDs)
#   outputs/dev_cohort_read_depth_with_ids.csv   (workspace only: + variant, platekey)
#
# Run: pixi run Rscript scripts/gel/dev_cohort_read_depth.R
# =============================================================================

CASES_IN   <- "data/renu_11_cases_paths.txt"
CTRLS_IN   <- "data/renu_11_cases_control_paths.txt"
MANIFEST   <- "data/control_manifest.csv"
QCFAIL     <- "data/qcfail_manifest.csv"
GENO_FILE  <- "data/sample_genotype.csv"
OUT_EXPORT <- "outputs/dev_cohort_read_depth.csv"
OUT_IDS    <- "outputs/dev_cohort_read_depth_with_ids.csv"
QC_COLS    <- c("rnaseqc_total_reads", "rnaseqc_mapping_rate",
                "rnaseqc_duplicate_rate_of_mapped", "rnaseqc_rrna_rate",
                "mapped_unique_reads")

stopifnot("Missing input" = all(file.exists(c(CASES_IN, CTRLS_IN, MANIFEST, GENO_FILE))))

read_paths <- function(f) {
  p <- trimws(unlist(strsplit(readLines(f), ",")))
  p[nzchar(p)]
}
cases <- read_paths(CASES_IN); ctrls <- read_paths(CTRLS_IN)
stopifnot("Expected 11 case BAMs" = length(cases) == 11L,
          "Expected 33 control BAMs" = length(ctrls) == 33L)
s <- data.frame(
  sample_id = c(paste0("gel:case:", seq_along(cases)), paste0("gel:control:", seq_along(ctrls))),
  group     = rep(c("ReNU case", "Matched control"), c(length(cases), length(ctrls))),
  platekey  = basename(dirname(c(cases, ctrls))),
  stringsAsFactors = FALSE)
stopifnot("Duplicate platekeys" = !anyDuplicated(s$platekey))

man <- read.csv(MANIFEST, stringsAsFactors = FALSE)
if (file.exists(QCFAIL)) {
  qf  <- read.csv(QCFAIL, stringsAsFactors = FALSE)
  sh  <- intersect(names(man), names(qf))
  man <- rbind(man[, sh], qf[, sh])
}
stopifnot("Manifest missing QC columns" = all(c("rnaseq_platekey", QC_COLS) %in% names(man)))
man <- man[!duplicated(man$rnaseq_platekey), c("rnaseq_platekey", QC_COLS)]
m <- match(s$platekey, man$rnaseq_platekey)
if (anyNA(m)) stop("No QC metrics for ", sum(is.na(m)), " dev samples: ",
                   paste(s$sample_id[is.na(m)], collapse = ", "))
s <- cbind(s, man[m, QC_COLS])

geno <- read.csv(GENO_FILE, stringsAsFactors = FALSE)
s$variant <- ifelse(s$group == "ReNU case", geno$hgvs[match(s$sample_id, geno$sample_id)], "")
stopifnot("Case missing variant" = !anyNA(s$variant))

out <- data.frame(
  sample                    = ifelse(s$group == "ReNU case",
                                     sub("gel:case:", "Case ", s$sample_id),
                                     sub("gel:control:", "Control ", s$sample_id)),
  group                     = s$group,
  total_reads_millions      = round(s$rnaseqc_total_reads / 1e6, 1),
  mapping_rate              = round(s$rnaseqc_mapping_rate, 3),
  duplicate_rate_of_mapped  = round(s$rnaseqc_duplicate_rate_of_mapped, 3),
  rrna_rate                 = round(s$rnaseqc_rrna_rate, 4),
  mapped_unique_reads_millions = round(s$mapped_unique_reads / 1e6, 1),
  stringsAsFactors = FALSE)

write.csv(out, OUT_EXPORT, row.names = FALSE)
# Workspace-only file keeps the variant and platekey for checking.
write.csv(cbind(out, rnu4_2_variant = s$variant, platekey = s$platekey), OUT_IDS, row.names = FALSE)

cat("Per-group summary (millions):\n")
for (g in unique(out$group)) {
  d <- out[out$group == g, ]
  cat(sprintf("  %-16s n=%2d  total reads median %.1f (%.1f-%.1f)  mapped unique median %.1f (%.1f-%.1f)\n",
              g, nrow(d), median(d$total_reads_millions), min(d$total_reads_millions),
              max(d$total_reads_millions), median(d$mapped_unique_reads_millions),
              min(d$mapped_unique_reads_millions), max(d$mapped_unique_reads_millions)))
}
# Test on unrounded values (rounding to 0.1 M creates ties).
cat(sprintf("  Wilcoxon cases vs controls, mapped unique reads: P = %.2g\n",
            wilcox.test(s$mapped_unique_reads[s$group == "ReNU case"],
                        s$mapped_unique_reads[s$group == "Matched control"])$p.value))
cat(sprintf("\nWrote %s (no IDs)\n      %s (workspace only, with platekeys)\n", OUT_EXPORT, OUT_IDS))
