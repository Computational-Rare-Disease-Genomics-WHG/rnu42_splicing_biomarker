#!/usr/bin/env Rscript
# =============================================================================
# audit_unmatched_controls.R
# Audit the whole-blood "unmatched control" set (Figure 2E, S6): how many
# samples remain after each exclusion, and whether any participant appears
# more than once (several RNA platekeys) or is a dev-cohort / biallelic / HD
# participant under a different platekey. The scoring scripts exclude by
# platekey only.
#
# Inputs:
#   outputs/strict_featsel/gel_controls_psi_strict_pool.rds   ($samples: sample_id, participant_id)
#   outputs/strict_featsel/participants_dev.csv               (export_rnaseq_participants.py, dev cohort)
#   data/control_manifest.csv
#   data/rmats/inputs/renu_11_cases_paths.txt, renu_11_cases_control_paths.txt
#   data/biallelic_rnu42_platekeys.txt, data/renu_highdepth_case_path.txt
#
# Outputs:
#   console: counts only
#   outputs/strict_featsel/audit_unmatched_controls_flagged.csv  (GEL protected:
#     platekeys + participant IDs of every flagged sample, for follow-up)
#
# Run: pixi run Rscript scripts/gel/audit_unmatched_controls.R
# =============================================================================

CTRL_MAT       <- "outputs/strict_featsel/gel_controls_psi_strict_pool.rds"
DEV_PART       <- "outputs/strict_featsel/participants_dev.csv"
MANIFEST       <- "data/control_manifest.csv"
DEV_CASE_BAMS  <- "data/rmats/inputs/renu_11_cases_paths.txt"
DEV_CTRL_BAMS  <- "data/rmats/inputs/renu_11_cases_control_paths.txt"
BIALLELIC_FILE <- "data/biallelic_rnu42_platekeys.txt"
HD_CASE_FILE   <- "data/renu_highdepth_case_path.txt"
OUT_FLAGGED    <- "outputs/strict_featsel/audit_unmatched_controls_flagged.csv"

stopifnot(all(file.exists(c(CTRL_MAT, DEV_PART, MANIFEST, DEV_CASE_BAMS, DEV_CTRL_BAMS,
                            BIALLELIC_FILE, HD_CASE_FILE))))

# As score_gel_controls_insT.R
read_bam_list <- function(path) {
  raw  <- paste(readLines(path), collapse = ",")
  bams <- trimws(unlist(strsplit(raw, ",")))
  bams <- bams[nzchar(bams)]
  sub("\\.bam$", "", basename(bams))
}
dev_case_pk <- read_bam_list(DEV_CASE_BAMS)
dev_ctrl_pk <- read_bam_list(DEV_CTRL_BAMS)
hd_pk       <- read_bam_list(HD_CASE_FILE)
bial_pk     <- trimws(readLines(BIALLELIC_FILE)); bial_pk <- bial_pk[nzchar(bial_pk)]
stopifnot(length(dev_case_pk) == 11L, length(dev_ctrl_pk) == 33L)

s <- readRDS(CTRL_MAT)$samples
stopifnot(all(c("sample_id", "participant_id") %in% names(s)))
s$participant_id <- as.character(s$participant_id)

manifest <- read.csv(MANIFEST, stringsAsFactors = FALSE)
manifest$platekey <- sub("\\.bam$", "", basename(manifest$file_path))
pk_to_pid <- setNames(as.character(manifest$participant_id), manifest$platekey)

dev <- read.csv(DEV_PART, stringsAsFactors = FALSE)
dev$participant_id <- as.character(dev$participant_id)
stopifnot("participants_dev.csv platekeys differ from the dev BAM lists" =
            setequal(dev$rnaseq_platekey, c(dev_case_pk, dev_ctrl_pk)))
dev_pid  <- unique(dev$participant_id)
bial_pid <- unique(na.omit(pk_to_pid[bial_pk]))
hd_pid   <- unique(na.omit(pk_to_pid[hd_pk]))

cat("== Exclusions as the scoring scripts apply them (by platekey) ==\n")
step <- function(lab, keep) { cat(sprintf("  %-52s %5d\n", lab, sum(keep))); keep }
k <- step("6k matrix rows", rep(TRUE, nrow(s)))
k <- step("minus dev cases (platekey)",      k & !s$sample_id %in% dev_case_pk)
k <- step("minus dev controls (platekey)",   k & !s$sample_id %in% dev_ctrl_pk)
k <- step("minus biallelic RNU4-2 (platekey)", k & !s$sample_id %in% bial_pk)
k <- step("minus high-depth ReNU case (platekey)", k & !s$sample_id %in% hd_pk)
u <- s[k, ]
cat(sprintf("  -> current unmatched-control n: %d samples, %d unique participants\n",
            nrow(u), length(unique(u$participant_id))))

cat("\n== Participant-level checks on that set ==\n")
cat(sprintf("  samples with no participant_id:                     %d\n", sum(is.na(u$participant_id) | !nzchar(u$participant_id))))
dup_pid <- names(which(table(u$participant_id) > 1L))
cat(sprintf("  participants with >1 platekey:                      %d (%d samples, %d surplus)\n",
            length(dup_pid), sum(u$participant_id %in% dup_pid),
            sum(u$participant_id %in% dup_pid) - length(dup_pid)))
cat(sprintf("  samples from a dev-cohort CASE participant:         %d\n",
            sum(u$participant_id %in% dev$participant_id[dev$rnaseq_platekey %in% dev_case_pk])))
cat(sprintf("  samples from a dev-cohort CONTROL participant:      %d\n",
            sum(u$participant_id %in% dev$participant_id[dev$rnaseq_platekey %in% dev_ctrl_pk])))
cat(sprintf("  samples from a biallelic RNU4-2 participant:        %d\n", sum(u$participant_id %in% bial_pid)))
cat(sprintf("  samples from the high-depth ReNU participant:       %d\n", sum(u$participant_id %in% hd_pid)))

leak <- u$participant_id %in% c(dev_pid, bial_pid, hd_pid)
v <- u[!leak, ]
cat(sprintf("\n  after removing every sample of those participants:  %d samples, %d participants\n",
            nrow(v), length(unique(v$participant_id))))

cat("\n== Dev cohort itself ==\n")
cat(sprintf("  dev participants: %d for %d platekeys\n", length(dev_pid), nrow(dev)))

flagged <- u[u$participant_id %in% c(dup_pid, dev_pid, bial_pid, hd_pid), c("sample_id", "participant_id")]
flagged$reason <- ifelse(flagged$participant_id %in% dev_pid, "dev participant",
                  ifelse(flagged$participant_id %in% bial_pid, "biallelic participant",
                  ifelse(flagged$participant_id %in% hd_pid, "HD ReNU participant", "duplicate participant")))
flagged <- flagged[order(flagged$participant_id, flagged$sample_id), ]
write.csv(flagged, OUT_FLAGGED, row.names = FALSE)
cat(sprintf("\nWrote %s (%d rows; GEL protected)\n", OUT_FLAGGED, nrow(flagged)))
