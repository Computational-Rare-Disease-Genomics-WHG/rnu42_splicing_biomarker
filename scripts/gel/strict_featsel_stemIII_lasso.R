#!/usr/bin/env Rscript
#
# strict_featsel_stemIII_lasso.R
# Stem-III signature with strict feature selection. Held out: one Nava
# carrier and the same 6 controls held out for insT (3 GEL + 3 Nava).
# Phase 3 (after strict_featsel_prepare.R and strict_featsel_rmats_stat.sh).
#
# The held-out Nava carrier and the held-out GEL and Nava controls
# (data/split_strict_featsel_stemIII.csv, set == "holdout", GEL carrier rows
# excepted) touch no step; both GEL carriers are in training. Steps:
#   - Significance: rMATS FDR re-run on stem-III carriers vs controls
#     (insT and other carriers removed), per cohort: gel_stemIII_train and
#     nava_stemIII_train. Candidate pool = A5SS events significant in both
#     cohorts.
#   - Direction concordance: training stem-III carriers vs training controls.
#   - Depth (>= MIN_DEPTH) and non-NA filters on training samples.
#   - Features: beta-binomial logit PSI, centred on training control means,
#     direction-oriented; best site per gene by G_AUC (MAX_PER_GENE = 1).
#   - cv.glmnet LASSO (binomial, lower.limits = 0, case-LOO folds),
#     lambda.1se.
# Held-out samples are scored at the end.
#
# Before fitting, checks that the all-samples stat rerun reproduces the
# original FDRs; stops if it does not.
#
# Inputs:
#   outputs/psi_matrix.rds, outputs/nava_psi_matrix.rds
#   outputs/strict_featsel/rmats_stat/{gel_all,nava_all,gel_stemIII_train,nava_stemIII_train}/A5SS.MATS.JC.txt
#   data/split_strict_featsel_stemIII.csv, data/split_strict_featsel.csv (held-out controls check)
#   data/sample_genotype.csv, outputs/nava_severity_labels.csv
#
# Outputs:
#   outputs/strict_featsel/loo_results_stemIII_lasso_strict.rds  (GEL protected)
#   outputs/strict_featsel/strict_featsel_stemIII_summary.csv    (counts + AUCs only)
#
# Run: pixi run Rscript scripts/gel/strict_featsel_stemIII_lasso.R

# ---- libpath -----------------------------------------------------------------
invisible(local({
  user_lib <- path.expand("~/re_gecip/machine_learning/R_packages")
  if (nzchar(Sys.getenv("PIXI_ENVIRONMENT_NAME"))) {
    keep <- !normalizePath(.libPaths(), mustWork = FALSE) %in%
            normalizePath(user_lib,    mustWork = FALSE)
    if (any(!keep)) {
      message("[pixi] removing ", sum(!keep),
              " GEL-system libpath entries to avoid ABI mismatch")
      .libPaths(.libPaths()[keep])
    }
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
suppressPackageStartupMessages({
  library(glmnet)
})

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------
PSI_PATH      <- "outputs/psi_matrix.rds"
NAVA_PSI_PATH <- "outputs/nava_psi_matrix.rds"
STAT_DIR      <- "outputs/strict_featsel/rmats_stat"
GENO_FILE     <- "data/sample_genotype.csv"
NAVA_SEV_FILE <- "outputs/nava_severity_labels.csv"
OUT_DIR       <- "outputs/strict_featsel"
STEMIII_SPLIT <- "data/split_strict_featsel_stemIII.csv"
INST_SPLIT    <- "data/split_strict_featsel.csv"

RUNS        <- c(gel = "gel_stemIII_train", nava = "nava_stemIII_train")
OUT_RDS     <- file.path(OUT_DIR, "loo_results_stemIII_lasso_strict.rds")
OUT_SUMMARY <- file.path(OUT_DIR, "strict_featsel_stemIII_summary.csv")

N_GEL_CASES     <- 11L
N_GEL_CONTROLS  <- 33L
N_NAVA_CASES    <- 19L
N_NAVA_CONTROLS <- 21L

STEMIII_POS_MIN <- 75L
STEMIII_POS_MAX <- 79L
EVENT_TYPE   <- "A5SS"
FDR_THRESH   <- 0.05
MIN_DEPTH    <- 10L
MAX_PER_GENE <- 1L

LAMBDA_RULE  <- "lambda.1se"
ALPHA_LASSO  <- 1
SEED         <- 2026L

stat_file <- function(run) file.path(STAT_DIR, run, "A5SS.MATS.JC.txt")
stopifnot(
  "GEL PSI matrix not found"     = file.exists(PSI_PATH),
  "Nava PSI matrix not found"    = file.exists(NAVA_PSI_PATH),
  "Genotype file not found"      = file.exists(GENO_FILE),
  "Nava severity file not found" = file.exists(NAVA_SEV_FILE),
  "rMATS stat outputs missing -- run strict_featsel_rmats_stat.sh" =
    all(file.exists(stat_file(c("gel_all", "nava_all", RUNS)))),
  "Stem-III split not found -- run strict_featsel_prepare.R" =
    file.exists(STEMIII_SPLIT),
  "insT split not found -- run strict_featsel_prepare.R" =
    file.exists(INST_SPLIT)
)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --------------------------------------------------------------------------
# Load PSI matrices (counts are the same whichever samples rMATS tested)
# --------------------------------------------------------------------------
cat("Loading PSI matrices...\n")
gel_obj  <- readRDS(PSI_PATH)
nava_obj <- readRDS(NAVA_PSI_PATH)
gel_ijc  <- gel_obj$ijc;  gel_sjc  <- gel_obj$sjc;  gel_events  <- gel_obj$events
nava_ijc <- nava_obj$ijc; nava_sjc <- nava_obj$sjc; nava_events <- nava_obj$events

gel_case_ids  <- paste0("gel:case:",     seq_len(N_GEL_CASES))
gel_ctrl_ids  <- paste0("gel:control:",  seq_len(N_GEL_CONTROLS))
nava_case_ids <- paste0("nava:case:",    seq_len(N_NAVA_CASES))
nava_ctrl_ids <- paste0("nava:control:", seq_len(N_NAVA_CONTROLS))
stopifnot(all(c(gel_case_ids, gel_ctrl_ids)   %in% rownames(gel_ijc)),
          all(c(nava_case_ids, nava_ctrl_ids) %in% rownames(nava_ijc)))

# --------------------------------------------------------------------------
# Stem-III carriers (same sources and parsing as strict_featsel_prepare.R)
# --------------------------------------------------------------------------
read_sep_tolerant <- function(path) {
  first <- readLines(path, n = 1L)
  sep   <- if (grepl(",", first, fixed = TRUE)) "," else "\t"
  read.table(path, header = TRUE, sep = sep, stringsAsFactors = FALSE)
}
geno     <- read.csv(GENO_FILE, stringsAsFactors = FALSE)
nava_lbl <- read_sep_tolerant(NAVA_SEV_FILE)
nava_lbl$sample_id <- paste0("nava:case:", nava_lbl$sample_n)
hgvs <- setNames(c(geno$hgvs, nava_lbl$hgvs), c(geno$sample_id, nava_lbl$sample_id))

is_stemIII <- function(h) {
  pos <- suppressWarnings(as.integer(ifelse(grepl("[0-9]", h),
                                            sub("^[^0-9]*([0-9]+).*$", "\\1", h), NA)))
  !is.na(pos) & pos >= STEMIII_POS_MIN & pos <= STEMIII_POS_MAX
}
gel_stemIII  <- gel_case_ids[is_stemIII(hgvs[gel_case_ids])]
nava_stemIII <- nava_case_ids[is_stemIII(hgvs[nava_case_ids])]
cat(sprintf("Stem-III carriers: GEL=%d  Nava=%d (vs %d + %d controls)\n",
            length(gel_stemIII), length(nava_stemIII), N_GEL_CONTROLS, N_NAVA_CONTROLS))
stopifnot(length(gel_stemIII) > 0L, length(nava_stemIII) > 0L)

# Training / held-out samples: every holdout row of the split except the GEL
# carrier (only 2 GEL carriers, both used for training)
st_split  <- read.csv(STEMIII_SPLIT, stringsAsFactors = FALSE)
ho_ids    <- st_split$sample_id[st_split$set == "holdout"]
ho_ids    <- ho_ids[!startsWith(ho_ids, "gel:case:")]
stopifnot("Stem-III split carriers differ from genotype files" =
            setequal(st_split$sample_id[grepl(":case:", st_split$sample_id)],
                     c(gel_stemIII, nava_stemIII)))
gel_st_tr   <- setdiff(gel_stemIII,   ho_ids); gel_st_ho   <- intersect(gel_stemIII,   ho_ids)
nava_st_tr  <- setdiff(nava_stemIII,  ho_ids); nava_st_ho  <- intersect(nava_stemIII,  ho_ids)
gel_ctrl_tr <- setdiff(gel_ctrl_ids,  ho_ids); gel_ctrl_ho <- intersect(gel_ctrl_ids,  ho_ids)
nava_ctrl_tr <- setdiff(nava_ctrl_ids, ho_ids); nava_ctrl_ho <- intersect(nava_ctrl_ids, ho_ids)
cat(sprintf("Training: GEL %d carriers vs %d ctrl | Nava %d vs %d\n",
            length(gel_st_tr), length(gel_ctrl_tr), length(nava_st_tr), length(nava_ctrl_tr)))
cat(sprintf("Holdout:  GEL %d carrier + %d ctrl | Nava %d carrier + %d ctrl\n",
            length(gel_st_ho), length(gel_ctrl_ho), length(nava_st_ho), length(nava_ctrl_ho)))
stopifnot(length(gel_st_tr) > 0L, length(nava_st_tr) > 0L, length(nava_st_ho) == 1L)
insT_split <- read.csv(INST_SPLIT, stringsAsFactors = FALSE)
stopifnot("Held-out controls differ from the insT signature's" =
            setequal(c(gel_ctrl_ho, nava_ctrl_ho),
                     insT_split$sample_id[insT_split$set == "holdout" &
                                          grepl(":control:", insT_split$sample_id)]))

gel_train_rows  <- c(gel_st_tr,  gel_ctrl_tr)
nava_train_rows <- c(nava_st_tr, nava_ctrl_tr)

# --------------------------------------------------------------------------
# rMATS stat outputs -> event_id (same construction as build_psi_matrix.R)
# --------------------------------------------------------------------------
read_stat <- function(run) {
  df <- read.delim(stat_file(run), stringsAsFactors = FALSE)
  coord_key      <- do.call(paste, c(df[, 4:11], sep = ":"))
  coord_nostrand <- sub("^([^:]+):[^:]+:", "\\1:", coord_key)
  ev   <- paste(EVENT_TYPE, df[[3]], coord_nostrand, sep = ":")
  keep <- !duplicated(ev)
  data.frame(event_id = ev[keep],
             FDR      = suppressWarnings(as.numeric(df$FDR[keep])),
             stringsAsFactors = FALSE)
}

# Step 1: the all-samples rerun must reproduce the original significant set
check_repro <- function(run, events) {
  st  <- read_stat(run)
  ev  <- events[events$EventType == EVENT_TYPE, c("event_id", "FDR")]
  m   <- match(ev$event_id, st$event_id)
  if (anyNA(m)) stop(run, ": ", sum(is.na(m)), " original events missing from stat rerun")
  fdr_new  <- st$FDR[m]
  sig_orig <- !is.na(ev$FDR) & ev$FDR < FDR_THRESH
  sig_new  <- !is.na(fdr_new) & fdr_new < FDR_THRESH
  cat(sprintf("  %s: %d events | sig orig=%d rerun=%d | disagree=%d\n",
              run, nrow(ev), sum(sig_orig), sum(sig_new), sum(sig_orig != sig_new)))
  if (any(sig_orig != sig_new))
    stop(run, ": all-samples rerun does not reproduce the original significant set")
}
cat("\nStep 1: reproduction check (all cases vs all controls)\n")
check_repro("gel_all",  gel_events)
check_repro("nava_all", nava_events)

# --------------------------------------------------------------------------
# Candidate pool: sig in both (stem-III-only FDR) + concordant direction
# --------------------------------------------------------------------------
cat("\nStep 2: candidate pool from stem-III-only significance (", RUNS[["gel"]], ", ",
    RUNS[["nava"]], ")\n", sep = "")
gel_st  <- read_stat(RUNS[["gel"]])
nava_st <- read_stat(RUNS[["nava"]])

gel_a5  <- gel_events[gel_events$EventType   == EVENT_TYPE, ]
nava_a5 <- nava_events[nava_events$EventType == EVENT_TYPE, ]
gel_a5$FDR_stemIII  <- gel_st$FDR[match(gel_a5$event_id,   gel_st$event_id)]
nava_a5$FDR_stemIII <- nava_st$FDR[match(nava_a5$event_id, nava_st$event_id)]

gel_sig  <- gel_a5[!is.na(gel_a5$FDR_stemIII)   & gel_a5$FDR_stemIII  < FDR_THRESH, ]
nava_sig <- nava_a5[!is.na(nava_a5$FDR_stemIII) & nava_a5$FDR_stemIII < FDR_THRESH, ]
both_keys <- intersect(gel_sig$coord_nostrand, nava_sig$coord_nostrand)
gel_m  <- gel_sig[match(both_keys,  gel_sig$coord_nostrand),  ]
nava_m <- nava_sig[match(both_keys, nava_sig$coord_nostrand), ]
cat(sprintf("  Sig (stem-III FDR<%.2f): GEL=%d  Nava=%d  both=%d\n",
            FDR_THRESH, nrow(gel_sig), nrow(nava_sig), length(both_keys)))

# Same pool from the all-cases run (original FDRs), for comparison
gel_all_sig  <- gel_a5$coord_nostrand[!is.na(gel_a5$FDR)   & gel_a5$FDR  < FDR_THRESH]
nava_all_sig <- nava_a5$coord_nostrand[!is.na(nava_a5$FDR) & nava_a5$FDR < FDR_THRESH]
both_all     <- intersect(gel_all_sig, nava_all_sig)
cat(sprintf("  Sig-in-both: stem-III-only=%d  all-cases=%d  shared=%d  new=%d  lost=%d\n",
            length(both_keys), length(both_all), length(intersect(both_keys, both_all)),
            length(setdiff(both_keys, both_all)), length(setdiff(both_all, both_keys))))

bb_logit <- function(ijc, sjc) {
  p <- (ijc + 0.5) / (ijc + sjc + 1)
  log(p / (1 - p))
}
gel_lp  <- bb_logit(gel_ijc[,  gel_m$event_id,  drop = FALSE],
                    gel_sjc[,  gel_m$event_id,  drop = FALSE])
nava_lp <- bb_logit(nava_ijc[, nava_m$event_id, drop = FALSE],
                    nava_sjc[, nava_m$event_id, drop = FALSE])
colnames(nava_lp) <- gel_m$event_id   # shared names = GEL event_id

dl_gel  <- colMeans(gel_lp[gel_st_tr,     , drop = FALSE], na.rm = TRUE) -
           colMeans(gel_lp[gel_ctrl_tr,   , drop = FALSE], na.rm = TRUE)
dl_nava <- colMeans(nava_lp[nava_st_tr,   , drop = FALSE], na.rm = TRUE) -
           colMeans(nava_lp[nava_ctrl_tr, , drop = FALSE], na.rm = TRUE)
dl_gel[!is.finite(dl_gel)]   <- NA_real_
dl_nava[!is.finite(dl_nava)] <- NA_real_
concordant <- !is.na(dl_gel) & !is.na(dl_nava) &
              sign(dl_gel) == sign(dl_nava) & sign(dl_gel) != 0

a5ss_df <- data.frame(
  gel_ev_id   = gel_m$event_id[concordant],
  nava_ev_id  = nava_m$event_id[concordant],
  GeneSymbol  = gel_m$GeneSymbol[concordant],
  dlogit_GEL  = unname(dl_gel[concordant]),
  dlogit_Nava = unname(dl_nava[concordant]),
  direction   = sign(unname(dl_gel[concordant])),
  stringsAsFactors = FALSE)
cat(sprintf("  Concordant A5SS pool: %d\n", nrow(a5ss_df)))
stopifnot("Empty concordant pool" = nrow(a5ss_df) > 0L)

gel_lp  <- gel_lp[,  a5ss_df$gel_ev_id, drop = FALSE]
nava_lp <- nava_lp[, a5ss_df$gel_ev_id, drop = FALSE]

# --------------------------------------------------------------------------
# Depth + non-NA filters: training carriers + training controls
# --------------------------------------------------------------------------
gel_depth  <- gel_ijc[gel_train_rows,   a5ss_df$gel_ev_id,  drop = FALSE] +
              gel_sjc[gel_train_rows,   a5ss_df$gel_ev_id,  drop = FALSE]
nava_depth <- nava_ijc[nava_train_rows, a5ss_df$nava_ev_id, drop = FALSE] +
              nava_sjc[nava_train_rows, a5ss_df$nava_ev_id, drop = FALSE]
min_gel  <- suppressWarnings(apply(gel_depth,  2, min, na.rm = TRUE))
min_nava <- suppressWarnings(apply(nava_depth, 2, min, na.rm = TRUE))
depth_pass <- is.finite(min_gel) & is.finite(min_nava) &
              min_gel >= MIN_DEPTH & min_nava >= MIN_DEPTH
nona_pass  <- colSums(is.na(gel_lp[gel_train_rows,   , drop = FALSE])) == 0L &
              colSums(is.na(nava_lp[nava_train_rows, , drop = FALSE])) == 0L

a5ss_cand <- a5ss_df[depth_pass & nona_pass, , drop = FALSE]
rownames(a5ss_cand) <- NULL
cat(sprintf("  After depth (>=%d) + non-NA filter: %d\n", MIN_DEPTH, nrow(a5ss_cand)))
stopifnot("No sites passed depth/NA filters" = nrow(a5ss_cand) > 0L)

gel_lp  <- gel_lp[,  a5ss_cand$gel_ev_id, drop = FALSE]
nava_lp <- nava_lp[, a5ss_cand$gel_ev_id, drop = FALSE]

# --------------------------------------------------------------------------
# G_AUC -> best site per gene
# --------------------------------------------------------------------------
auc_two_sample <- function(case_scores, ctrl_scores) {
  case_scores <- case_scores[!is.na(case_scores)]
  ctrl_scores <- ctrl_scores[!is.na(ctrl_scores)]
  if (length(case_scores) == 0L || length(ctrl_scores) == 0L) return(NA_real_)
  r <- rank(c(case_scores, ctrl_scores))
  U <- sum(r[seq_along(case_scores)]) - length(case_scores) * (length(case_scores) + 1L) / 2
  U / (length(case_scores) * length(ctrl_scores))
}
auc_per_site <- function(case_mat, ctrl_mat, direction) {
  vapply(seq_len(ncol(case_mat)), function(j)
    auc_two_sample(direction[j] * case_mat[, j], direction[j] * ctrl_mat[, j]),
    numeric(1L))
}
auc_gel  <- auc_per_site(gel_lp[gel_st_tr,     , drop = FALSE],
                         gel_lp[gel_ctrl_tr,   , drop = FALSE], a5ss_cand$direction)
auc_nava <- auc_per_site(nava_lp[nava_st_tr,   , drop = FALSE],
                         nava_lp[nava_ctrl_tr, , drop = FALSE], a5ss_cand$direction)
a1 <- auc_gel - 0.5; a2 <- auc_nava - 0.5
g_auc <- ifelse(!is.na(a1) & !is.na(a2) & a1 > 0 & a2 > 0, 0.5 + sqrt(pmax(a1, 0) * pmax(a2, 0)), NA_real_)
a5ss_cand$g_auc <- g_auc; a5ss_cand$auc_gel <- auc_gel; a5ss_cand$auc_nava <- auc_nava
a5ss_cand_pre <- a5ss_cand

eligible <- which(!is.na(g_auc))
ord      <- eligible[order(-g_auc[eligible])]
keep_idx <- ord[!duplicated(a5ss_cand$GeneSymbol[ord])]   # MAX_PER_GENE = 1
stopifnot(MAX_PER_GENE == 1L, length(keep_idx) > 0L)
a5ss_cand <- a5ss_cand[keep_idx, , drop = FALSE]
rownames(a5ss_cand) <- NULL
cat(sprintf("  After best-site-per-gene (G_AUC): %d\n", nrow(a5ss_cand)))

gel_lp    <- gel_lp[,  a5ss_cand$gel_ev_id, drop = FALSE]
nava_lp   <- nava_lp[, a5ss_cand$gel_ev_id, drop = FALSE]
direction <- a5ss_cand$direction

# --------------------------------------------------------------------------
# Features: centred on training control means, direction-oriented
# --------------------------------------------------------------------------
gel_ctrl_means  <- colMeans(gel_lp[gel_ctrl_tr,   , drop = FALSE])
nava_ctrl_means <- colMeans(nava_lp[nava_ctrl_tr, , drop = FALSE])
orient_gel  <- sweep(sweep(gel_lp,  2, gel_ctrl_means,  "-"), 2, direction, "*")
orient_nava <- sweep(sweep(nava_lp, 2, nava_ctrl_means, "-"), 2, direction, "*")

X <- rbind(orient_gel[gel_train_rows,   , drop = FALSE],
           orient_nava[nava_train_rows, , drop = FALSE])
y <- c(rep(1L, length(gel_st_tr)),  rep(0L, length(gel_ctrl_tr)),
       rep(1L, length(nava_st_tr)), rep(0L, length(nava_ctrl_tr)))
cohort_train <- c(rep("GEL", length(gel_train_rows)), rep("Nava", length(nava_train_rows)))
stopifnot(nrow(X) == length(y), !anyNA(X))

case_idx <- which(y == 1L); ctrl_idx <- which(y == 0L); n_cases <- length(case_idx)
foldid <- integer(length(y))
foldid[case_idx] <- seq_along(case_idx)
foldid[ctrl_idx] <- ((seq_along(ctrl_idx) - 1L) %% n_cases) + 1L

# --------------------------------------------------------------------------
# LASSO
# --------------------------------------------------------------------------
cat(sprintf("\nStep 3: cv.glmnet on %d samples x %d sites (%d case-LOO folds)\n",
            nrow(X), ncol(X), n_cases))
set.seed(SEED)
cv_fit <- cv.glmnet(x = X, y = y, family = "binomial", alpha = ALPHA_LASSO,
                    foldid = foldid, standardize = TRUE, lower.limits = 0,
                    type.measure = "deviance", keep = TRUE)
cat(sprintf("  lambda.min=%.5g  lambda.1se=%.5g\n", cv_fit$lambda.min, cv_fit$lambda.1se))

extract_fit <- function(cv_fit, s) {
  co <- coef(cv_fit, s = s)
  cv <- as.numeric(co); names(cv) <- rownames(co)
  intercept <- cv[1]; beta <- cv[-1]; nz <- which(beta != 0)
  list(lambda = if (s == "lambda.1se") cv_fit$lambda.1se else cv_fit$lambda.min,
       intercept = intercept, beta = beta,
       n_selected = length(nz), event_ids = names(beta)[nz], coefs = beta[nz])
}
fit_at_1se <- extract_fit(cv_fit, "lambda.1se")
fit_at_min <- extract_fit(cv_fit, "lambda.min")
chosen_label <- LAMBDA_RULE
if (fit_at_1se$n_selected == 0L) {
  warning("lambda.1se selected 0 sites; falling back to lambda.min")
  chosen_label <- "lambda.min"
}
chosen_fit <- if (chosen_label == "lambda.1se") fit_at_1se else fit_at_min
beta <- chosen_fit$beta
sel  <- which(beta != 0)
K    <- length(sel)
cat(sprintf("  %s: K = %d selected sites\n", chosen_label, K))

# Union of sites at lambda.1se / lambda.min
nz_union <- which(fit_at_1se$beta != 0 | fit_at_min$beta != 0)
selected_sites <- data.frame(gel_ev_id  = a5ss_cand$gel_ev_id[nz_union],
                             GeneSymbol = a5ss_cand$GeneSymbol[nz_union],
                             direction  = direction[nz_union],
                             g_auc      = a5ss_cand$g_auc[nz_union],
                             coef_1se   = unname(fit_at_1se$beta[nz_union]),
                             coef_min   = unname(fit_at_min$beta[nz_union]),
                             stringsAsFactors = FALSE)
selected_sites <- selected_sites[order(-selected_sites$coef_1se,
                                       -selected_sites$coef_min), , drop = FALSE]
cat("Selected sites (union @1se/@min):\n")
print(selected_sites, row.names = FALSE)
sel_ids <- a5ss_cand$gel_ev_id[sel]

preval_at <- function(l) setNames(as.numeric(cv_fit$fit.preval[, which.min(abs(cv_fit$lambda - l))]),
                                  rownames(X))
preval_lp     <- preval_at(chosen_fit$lambda)
preval_lp_1se <- preval_at(cv_fit$lambda.1se)
preval_lp_min <- preval_at(cv_fit$lambda.min)

# --------------------------------------------------------------------------
# Per-carrier case-LOO probability (primary performance)
# --------------------------------------------------------------------------
sigmoid <- function(z) 1 / (1 + exp(-z))
per_case <- data.frame(sample_id = rownames(X)[case_idx], cohort = cohort_train[case_idx],
                       hgvs = unname(hgvs[rownames(X)[case_idx]]),
                       prob_loo = sigmoid(preval_lp[case_idx]),
                       uniform_sum = rowSums(X[case_idx, sel, drop = FALSE]),
                       stringsAsFactors = FALSE)
cat("\nPer-carrier case-LOO P(case):\n")
print(per_case[, c("cohort", "hgvs", "prob_loo", "uniform_sum")], row.names = FALSE, digits = 3)

# --------------------------------------------------------------------------
# Held-out samples (never used above)
# --------------------------------------------------------------------------
score_rows <- function(orient, ids, cohort, group) {
  if (length(ids) == 0L) return(NULL)
  Xh <- orient[ids, , drop = FALSE]
  if (anyNA(Xh[, sel])) stop("NA feature for held-out sample(s) in ", cohort,
                             " at selected sites -- check counts")
  lp <- as.numeric(Xh %*% beta + chosen_fit$intercept)
  data.frame(sample_id = ids, cohort = cohort, group = group,
             hgvs = if (group == "stemIII") unname(hgvs[ids]) else NA_character_,
             linpred = lp, prob = sigmoid(lp),
             uniform_sum = rowSums(Xh[, sel, drop = FALSE]), stringsAsFactors = FALSE)
}
ho_eval <- rbind(score_rows(orient_gel,  gel_st_ho,    "GEL",  "stemIII"),
                 score_rows(orient_gel,  gel_ctrl_ho,  "GEL",  "control"),
                 score_rows(orient_nava, nava_st_ho,   "Nava", "stemIII"),
                 score_rows(orient_nava, nava_ctrl_ho, "Nava", "control"))
sel_nava_ev <- a5ss_cand$nava_ev_id[sel]
ho_eval$min_depth_selected <- c(
  apply(gel_ijc[c(gel_st_ho, gel_ctrl_ho), sel_ids, drop = FALSE] +
        gel_sjc[c(gel_st_ho, gel_ctrl_ho), sel_ids, drop = FALSE], 1, min),
  apply(nava_ijc[c(nava_st_ho, nava_ctrl_ho), sel_nava_ev, drop = FALSE] +
        nava_sjc[c(nava_st_ho, nava_ctrl_ho), sel_nava_ev, drop = FALSE], 1, min)
)[ho_eval$sample_id]
cat("\nHeld-out samples:\n")
print(ho_eval[, c("cohort", "group", "hgvs", "prob", "uniform_sum", "min_depth_selected")],
      row.names = FALSE, digits = 3)
for (co in unique(ho_eval$cohort)) {
  h <- ho_eval[ho_eval$cohort == co, ]
  cat(sprintf("  %s: held-out carrier above all held-out controls -- P(case): %s, uniform sum: %s\n", co,
              all(h$prob[h$group == "stemIII"] > max(h$prob[h$group == "control"])),
              all(h$uniform_sum[h$group == "stemIII"] > max(h$uniform_sum[h$group == "control"]))))
}

# --------------------------------------------------------------------------
# Summary (counts and AUCs only -- airlock-safe) + full RDS
# --------------------------------------------------------------------------
is_case <- y == 1L
summary_df <- data.frame(
  metric = c("sig_both_stemIII_fdr", "sig_both_all_cases_fdr", "sig_both_new_vs_all_cases",
             "concordant_pool", "depth_filtered_pool", "best_per_gene_pool",
             "K_selected",
             "loo_auc_gel", "loo_auc_nava", "loo_auc_combined",
             "loo_auc_uniform_gel", "loo_auc_uniform_nava"),
  value = c(length(both_keys), length(both_all), length(setdiff(both_keys, both_all)),
            nrow(a5ss_df), nrow(a5ss_cand_pre), nrow(a5ss_cand),
            K,
            auc_two_sample(preval_lp[is_case & cohort_train == "GEL"],
                           preval_lp[!is_case & cohort_train == "GEL"]),
            auc_two_sample(preval_lp[is_case & cohort_train == "Nava"],
                           preval_lp[!is_case & cohort_train == "Nava"]),
            auc_two_sample(preval_lp[is_case], preval_lp[!is_case]),
            # uniform sum is not cross-validated (sites chosen on all samples)
            auc_two_sample(rowSums(X[is_case & cohort_train == "GEL",  sel, drop = FALSE]),
                           rowSums(X[!is_case & cohort_train == "GEL", sel, drop = FALSE])),
            auc_two_sample(rowSums(X[is_case & cohort_train == "Nava",  sel, drop = FALSE]),
                           rowSums(X[!is_case & cohort_train == "Nava", sel, drop = FALSE]))),
  stringsAsFactors = FALSE)
ho_above <- function(co, col) {
  h <- ho_eval[ho_eval$cohort == co, ]
  if (!nrow(h)) return(NA_integer_)
  sum(h[[col]][h$group == "stemIII"] > max(h[[col]][h$group == "control"]))
}
summary_df <- rbind(summary_df, data.frame(
  metric = c("holdout_gel_carriers_above_all_ctrl_prob", "holdout_nava_carriers_above_all_ctrl_prob",
             "holdout_gel_carriers_above_all_ctrl_uniform", "holdout_nava_carriers_above_all_ctrl_uniform"),
  value  = c(ho_above("GEL", "prob"), ho_above("Nava", "prob"),
             ho_above("GEL", "uniform_sum"), ho_above("Nava", "uniform_sum")),
  stringsAsFactors = FALSE))
cat("\nSummary:\n")
print(summary_df, row.names = FALSE, digits = 3)
write.csv(summary_df, OUT_SUMMARY, row.names = FALSE)

# --------------------------------------------------------------------------
# Per-carrier metadata, fit objects and full RDS
# --------------------------------------------------------------------------
all_ids <- c(gel_stemIII, nava_stemIII)
X_all   <- rbind(orient_gel[gel_stemIII, , drop = FALSE], orient_nava[nava_stemIII, , drop = FALSE])
per_case_meta <- data.frame(
  sample_id = all_ids,
  cohort    = rep(c("GEL", "Nava"), c(length(gel_stemIII), length(nava_stemIII))),
  set       = ifelse(all_ids %in% ho_ids, "holdout", "train"),
  hgvs      = unname(hgvs[all_ids]),
  stringsAsFactors = FALSE)
per_case_meta$linpred_full <- as.numeric(X_all[all_ids, , drop = FALSE] %*%
                                         fit_at_1se$beta + fit_at_1se$intercept)
per_case_meta$prob_full    <- sigmoid(per_case_meta$linpred_full)
per_case_meta$linpred_loo  <- unname(preval_lp[all_ids])
per_case_meta$prob_loo     <- sigmoid(per_case_meta$linpred_loo)
per_case_meta <- per_case_meta[order(-per_case_meta$prob_full), , drop = FALSE]

all_sizes <- list(gel_cases  = length(gel_st_tr),  gel_ctrl  = length(gel_ctrl_tr),
                  nava_cases = length(nava_st_tr), nava_ctrl = length(nava_ctrl_tr))

# Uniform-sum score for every dev sample; read by score_gel_controls_stemIII.R
gel_score  <- rowSums(orient_gel[,  sel, drop = FALSE], na.rm = TRUE)
nava_score <- rowSums(orient_nava[, sel, drop = FALSE], na.rm = TRUE)

saveRDS(list(
  candidate_sites_pre = a5ss_cand_pre,
  sample_sizes        = list(depth_scope = all_sizes, fit_scope = all_sizes),
  a5ss_cand           = a5ss_cand,
  direction           = direction,
  gel_ctrl_means      = gel_ctrl_means,
  nava_ctrl_means     = nava_ctrl_means,
  X_train             = X,
  y_train             = y,
  cohort_train        = cohort_train,
  sample_ids_train    = rownames(X),
  foldid              = foldid,
  cv_fit              = cv_fit,
  lambda_min          = cv_fit$lambda.min,
  lambda_1se          = cv_fit$lambda.1se,
  chosen_lambda_label = chosen_label,
  selected_sites      = selected_sites,
  selected_idx        = sel,
  K_selected          = K,
  fit_at_1se          = fit_at_1se,
  fit_at_min          = fit_at_min,
  preval_lp_1se       = preval_lp_1se,
  preval_lp_min       = preval_lp_min,
  metrics = list(
    auc_gel_loo  = auc_two_sample(preval_lp[is_case & cohort_train == "GEL"],
                                  preval_lp[!is_case & cohort_train == "GEL"]),
    auc_nava_loo = auc_two_sample(preval_lp[is_case & cohort_train == "Nava"],
                                  preval_lp[!is_case & cohort_train == "Nava"])),
  per_case_meta       = per_case_meta,
  ho_scores = list(
    gel  = data.frame(sample_id = gel_st_ho,  stringsAsFactors = FALSE),
    nava = data.frame(sample_id = nava_st_ho, stringsAsFactors = FALSE)
  ),
  ho_ctrl_ids         = list(gel = gel_ctrl_ho, nava = nava_ctrl_ho),
  ho_eval             = ho_eval,
  gel_score           = gel_score,
  nava_score          = nava_score,
  summary             = summary_df,
  config = list(LAMBDA_RULE = LAMBDA_RULE, ALPHA = ALPHA_LASSO, FAMILY = "binomial",
                LOWER_LIMITS = 0, STANDARDIZE = TRUE, FOLDS = "case-LOO",
                PSI_SCALE = "logit_bb", CENTER = "cohort_ctrl_mean",
                DIRECTION_ORIENTED = TRUE, MAX_PER_GENE = MAX_PER_GENE,
                EVENT_TYPE = EVENT_TYPE, FDR_THRESH = FDR_THRESH, MIN_DEPTH = MIN_DEPTH,
                STEMIII_POS_MIN = STEMIII_POS_MIN, STEMIII_POS_MAX = STEMIII_POS_MAX,
                CANDIDATE_POOL = "stem-III-only rMATS, sig in both cohorts, concordant A5SS",
                HOLDOUT = TRUE, SPLIT_FILE = STEMIII_SPLIT,
                NOTE = "Pool from rMATS on all GEL carriers and training carriers/controls; 1 Nava carrier + the 6 insT held-out controls (3 GEL, 3 Nava) held out")
), OUT_RDS)
cat("\nSaved:", OUT_RDS, "\n      ", OUT_SUMMARY, "\n")
