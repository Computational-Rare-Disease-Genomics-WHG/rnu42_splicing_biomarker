#!/usr/bin/env Rscript
#
# strict_featsel_extract_6k.R
# Extract PSI + IJC + SJC for the ~6k GEL whole-blood controls at the strict
# candidate pools (depth-filtered, pre best-per-gene) of every strict
# signature version in VERSIONS, so any of them can be scored. Events are
# matched to each control batch's rMATS A5SS output by coord_nostrand.
#
# Inputs:
#   outputs/strict_featsel/loo_results_insT_lasso_strict.rds,
#   outputs/strict_featsel/loo_results_stemIII_lasso_strict.rds (VERSIONS)
#   outputs/rmats_controls/batch_N/A5SS.MATS.JC.txt
#   rmats_tmp/batch_N/merged/bam_list_for_post.txt
#   data/bam_paths_batch_N.txt, data/control_manifest.csv
#
# Output: outputs/strict_featsel/gel_controls_psi_strict_pool.rds
#   list of $psi, $ijc, $sjc (samples x events matrices; rows = platekeys,
#   columns = GEL event_id), $samples (control manifest metadata per row),
#   $events (event_id, GeneSymbol, direction, EventType, coord_nostrand, plus
#   in_<version>_pool and in_<version>_sig for each version),
#   $n_batches_combined and $batch_dirs_used.
#
# DATA PROTECTION: event identifiers derived from GEL-protected rMATS output.
#
# Run: pixi run Rscript scripts/gel/strict_featsel_extract_6k.R

# ---- libpath -----------------------------------------------------------------
invisible(local({
  user_lib <- path.expand("~/re_gecip/machine_learning/R_packages")
  if (nzchar(Sys.getenv("PIXI_ENVIRONMENT_NAME"))) {
    keep <- !normalizePath(.libPaths(), mustWork = FALSE) %in%
            normalizePath(user_lib,    mustWork = FALSE)
    if (any(!keep)) .libPaths(.libPaths()[keep])
    return(invisible(NULL))
  }
  v <- substr(as.character(getRversion()), 1, 3)
  candidate <- switch(v,
    "4.0" = "/tools/aws-workspace-apps/ce/R/4.0.2",
    "4.3" = "/tools/aws-workspace-ubuntu-apps/ce/R/4.3.3",
    "4.5" = "/tools/aws-workspace-ubuntu-apps/ce/R/4.5.2",
    NULL)
  if (!is.null(candidate) && dir.exists(candidate)) .libPaths(c(.libPaths(), candidate))
  if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
}))

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------
WORKSPACE   <- "/re_gecip/machine_learning/CRDG_Shared/renu_splicing_signature"
BATCH_DIR   <- file.path(WORKSPACE, "outputs/rmats_controls")
RMATS_TMP   <- file.path(WORKSPACE, "rmats_tmp")
BAM_LISTS   <- file.path(WORKSPACE, "data")
MANIFEST    <- file.path(WORKSPACE, "data/control_manifest.csv")
# Every strict signature version; the union of their pools is extracted.
# Names become the in_<name>_pool / in_<name>_sig flags.
VERSIONS <- c(
  insT    = "loo_results_insT_lasso_strict.rds",
  stemIII = "loo_results_stemIII_lasso_strict.rds")
VERSIONS[] <- file.path(WORKSPACE, "outputs/strict_featsel", VERSIONS)
OUT_PATH    <- file.path(WORKSPACE, "outputs/strict_featsel/gel_controls_psi_strict_pool.rds")

EVENT_TYPE  <- "A5SS"
# Batches 1-61 are the original QC-pass samples
BATCH_RANGE <- c(1L, 61L)

missing <- VERSIONS[!file.exists(VERSIONS)]
if (length(missing)) stop("Strict signature RDS not found: ", paste(missing, collapse = ", "))
stopifnot("Control manifest not found" = file.exists(MANIFEST))

# --------------------------------------------------------------------------
# Event list: union of the strict depth-filtered pools
# --------------------------------------------------------------------------
res <- lapply(VERSIONS, readRDS)

pool_df <- function(r) {
  p <- r$candidate_sites_pre
  data.frame(event_id = p$gel_ev_id, GeneSymbol = p$GeneSymbol,
             direction = p$direction, stringsAsFactors = FALSE)
}
sig_ids <- function(r) r$a5ss_cand$gel_ev_id[r$selected_idx]
pools   <- lapply(res, pool_df)

# $events$direction is taken from the first version containing the event
sig <- pools[[1L]]
for (p in pools[-1L]) sig <- rbind(sig, p[!p$event_id %in% sig$event_id, ])
rownames(sig) <- NULL
sig$EventType <- EVENT_TYPE
# gel_ev_id = "A5SS:<gene>:<coord_nostrand>"
sig$coord_nostrand <- sub("^[^:]+:[^:]+:", "", sig$event_id)
for (v in names(res)) {
  sig[[paste0("in_", v, "_pool")]] <- sig$event_id %in% pools[[v]]$event_id
  sig[[paste0("in_", v, "_sig")]]  <- sig$event_id %in% sig_ids(res[[v]])
}

stopifnot(
  "Event IDs not A5SS"       = all(startsWith(sig$event_id, paste0(EVENT_TYPE, ":"))),
  "Duplicate coord_nostrand" = !anyDuplicated(sig$coord_nostrand),
  "Selected sites missing"   = all(vapply(names(res), function(v)
    sum(sig[[paste0("in_", v, "_sig")]]) == length(sig_ids(res[[v]])), logical(1)))
)
# Direction differs only if an event is in two pools with opposite signs
all_pools <- do.call(rbind, pools)
dir_conflict <- names(which(tapply(all_pools$direction, all_pools$event_id,
                                   function(d) length(unique(d)) > 1)))
if (length(dir_conflict)) cat("NOTE:", length(dir_conflict),
                              "events have opposite direction in different pools;",
                              "$events$direction is from the first version listed\n")
cat(sprintf("Events to extract: %d\n", nrow(sig)))
for (v in names(res))
  cat(sprintf("  %-18s pool %3d  signature %2d\n", v, nrow(pools[[v]]), length(sig_ids(res[[v]]))))

# --------------------------------------------------------------------------
# Batch directories (sorted numerically)
# --------------------------------------------------------------------------
batch_dirs <- list.dirs(BATCH_DIR, recursive = FALSE, full.names = TRUE)
batch_dirs <- batch_dirs[grepl("/batch_\\d+$", batch_dirs)]
batch_nums <- as.integer(sub(".*batch_", "", batch_dirs))
batch_dirs <- batch_dirs[order(batch_nums)]
batch_nums <- sort(batch_nums)
keep       <- batch_nums >= BATCH_RANGE[1L] & batch_nums <= BATCH_RANGE[2L]
batch_dirs <- batch_dirs[keep]; batch_nums <- batch_nums[keep]
stopifnot("No batch directories found" = length(batch_dirs) > 0L)
cat("Processing", length(batch_dirs), "batches\n")

# --------------------------------------------------------------------------
# Helpers: parse rMATS comma-separated per-sample fields; coord_nostrand key
# --------------------------------------------------------------------------
parse_inc <- function(col, n) {
  t(sapply(col, function(x) {
    vals <- suppressWarnings(as.numeric(strsplit(x, ",")[[1]]))
    if (length(vals) != n) rep(NA_real_, n) else vals
  }))
}
parse_counts <- function(col, n) {
  t(sapply(col, function(x) {
    vals <- suppressWarnings(as.integer(strsplit(x, ",")[[1]]))
    if (length(vals) != n) rep(NA_integer_, n) else vals
  }))
}
platekey_from_path <- function(path) sub("\\.bam$", "", basename(path))
build_coord_nostrand <- function(df) {
  coord_key <- do.call(paste, c(df[, 4:11], sep = ":"))
  sub("^([^:]+):[^:]+:", "\\1:", coord_key)
}

# --------------------------------------------------------------------------
# Extract per batch
# --------------------------------------------------------------------------
batch_psi <- batch_ijc <- batch_sjc <- vector("list", length(batch_dirs))
for (i in seq_along(batch_dirs)) {
  bnum     <- batch_nums[i]
  bam_file <- file.path(RMATS_TMP, paste0("batch_", bnum), "merged", "bam_list_for_post.txt")
  if (!file.exists(bam_file)) stop("bam_list_for_post.txt not found: ", bam_file)
  bams <- trimws(unlist(strsplit(readLines(bam_file), ",")))
  bams <- bams[nzchar(bams)]
  n_batch   <- length(bams)
  platekeys <- platekey_from_path(bams)

  orig_bam_file <- file.path(BAM_LISTS, paste0("bam_paths_batch_", bnum, ".txt"))
  if (file.exists(orig_bam_file) && n_batch < length(readLines(orig_bam_file)))
    stop("Batch ", bnum, ": bam_list_for_post.txt has fewer samples than ", orig_bam_file)

  psi_m <- matrix(NA_real_,    nrow(sig), n_batch, dimnames = list(sig$event_id, platekeys))
  ijc_m <- matrix(NA_integer_, nrow(sig), n_batch, dimnames = list(sig$event_id, platekeys))
  sjc_m <- ijc_m

  fname <- file.path(batch_dirs[i], paste0(EVENT_TYPE, ".MATS.JC.txt"))
  if (!file.exists(fname)) {
    cat("  Batch", bnum, ": A5SS output missing - filling with NA\n")
  } else {
    df <- read.delim(fname, stringsAsFactors = FALSE)
    if (length(strsplit(df$IncLevel1[1], ",")[[1]]) != n_batch)
      stop("Batch ", bnum, ": IncLevel1 length does not match BAM list")
    hit   <- match(sig$coord_nostrand, build_coord_nostrand(df))
    found <- which(!is.na(hit))
    if (length(found)) {
      psi_m[found, ] <- parse_inc(   df$IncLevel1[hit[found]],    n_batch)
      ijc_m[found, ] <- parse_counts(df$IJC_SAMPLE_1[hit[found]], n_batch)
      sjc_m[found, ] <- parse_counts(df$SJC_SAMPLE_1[hit[found]], n_batch)
    }
    cat(sprintf("  Batch %d: %d/%d events found, %d samples\n",
                bnum, length(found), nrow(sig), n_batch))
  }
  batch_psi[[i]] <- psi_m; batch_ijc[[i]] <- ijc_m; batch_sjc[[i]] <- sjc_m
}

psi_mat <- t(do.call(cbind, batch_psi))
ijc_mat <- t(do.call(cbind, batch_ijc))
sjc_mat <- t(do.call(cbind, batch_sjc))
stopifnot("Duplicate sample IDs across batches" = !anyDuplicated(rownames(psi_mat)))

# --------------------------------------------------------------------------
# Sample metadata from the control manifest, matched by platekey
# --------------------------------------------------------------------------
manifest <- read.csv(MANIFEST, stringsAsFactors = FALSE)
manifest$platekey <- platekey_from_path(manifest$file_path)
keep_cols <- intersect(c("platekey", "participant_id", "spliceopathy_flag",
                         "spliceopathy_evidence", "spliceopathy_gene"), names(manifest))
samples_meta <- merge(data.frame(sample_id = rownames(psi_mat), stringsAsFactors = FALSE),
                      manifest[, keep_cols, drop = FALSE],
                      by.x = "sample_id", by.y = "platekey", all.x = TRUE, sort = FALSE)
samples_meta <- samples_meta[match(rownames(psi_mat), samples_meta$sample_id), ]
stopifnot(identical(samples_meta$sample_id, rownames(psi_mat)))

saveRDS(list(psi = psi_mat, ijc = ijc_mat, sjc = sjc_mat,
             samples = samples_meta, events = sig,
             n_batches_combined = length(batch_dirs), batch_dirs_used = batch_dirs),
        OUT_PATH)

# --------------------------------------------------------------------------
# Coverage of the selected sites (counts only)
# --------------------------------------------------------------------------
cov <- colMeans(!is.na(psi_mat))
for (s in names(VERSIONS)) {
  ids <- sig$event_id[sig[[paste0("in_", s, "_sig")]]]
  cat(sprintf("%s signature: %d sites | non-NA PSI fraction per site: min %.3f, median %.3f\n",
              s, length(ids), min(cov[ids]), median(cov[ids])))
}
cat(sprintf("\nSaved %s: %d samples x %d events\n", OUT_PATH, nrow(psi_mat), ncol(psi_mat)))
