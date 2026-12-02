#!/usr/bin/env Rscript
#
# null_auc_export.R  (Desktop, pixi)
# Export files for a null_lasso_permutations.R run: a per-permutation table
# and a two-panel histogram of training and holdout AUC, stacked by whether
# LASSO selected any sites (empty models score every sample the same, so
# their holdout AUC is exactly 0.5).
#
# Env vars:
#   SAMPLE_TAG   default strict_n19v54
#   AGG_TAG      default stratified_p17
#   OBS_HOLDOUT  default 1     observed true-model holdout AUC (dashed line)
#   OBS_TRAIN    default ""    observed true-model training AUC; no line if empty
#
# Reads:  outputs/null_within_batch/<SAMPLE_TAG>/<AGG_TAG>/null_auc_distribution.csv
# Writes (same folder):
#   null_auc_permutations_export.csv  one row per permutation: perm_id,
#       n_fdr_pass, n_candidates, K (chosen lambda), lambda_rule, train_auc,
#       holdout_auc. No sample or event identifiers, no batch numbers.
#   null_auc_distribution.pdf
#
# Run: pixi run Rscript scripts/gel/null_auc_export.R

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

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

WORKSPACE   <- "/re_gecip/machine_learning/CRDG_Shared/renu_splicing_signature"
SAMPLE_TAG  <- Sys.getenv("SAMPLE_TAG", "strict_n19v54")
AGG_TAG     <- Sys.getenv("AGG_TAG",    "stratified_p17")
OBS_HOLDOUT <- as.numeric(Sys.getenv("OBS_HOLDOUT", "1"))
OBS_TRAIN   <- suppressWarnings(as.numeric(Sys.getenv("OBS_TRAIN", "")))

AGG_DIR <- file.path(WORKSPACE, "outputs/null_within_batch", SAMPLE_TAG, AGG_TAG)
IN_CSV  <- file.path(AGG_DIR, "null_auc_distribution.csv")
OUT_CSV <- file.path(AGG_DIR, "null_auc_permutations_export.csv")
OUT_PDF <- file.path(AGG_DIR, "null_auc_distribution.pdf")
stopifnot("Aggregate CSV not found" = file.exists(IN_CSV))

d <- read.csv(IN_CSV, stringsAsFactors = FALSE)
if (anyNA(d$train_auc) || anyNA(d$holdout_auc))
  stop(sum(is.na(d$train_auc) | is.na(d$holdout_auc)), " permutations have no AUC")
d$K <- ifelse(d$chosen == "lambda.1se", d$K_1se, d$K_min)

out <- data.frame(perm_id = d$perm_id, n_fdr_pass = d$n_fdr_pass,
                  n_candidates = d$n_candidates, K = d$K, lambda_rule = d$chosen,
                  train_auc = d$train_auc, holdout_auc = d$holdout_auc)
write.csv(out, OUT_CSV, row.names = FALSE)

# ---- plot ----------------------------------------------------------------------
PAL_MODEL <- c("Sites selected" = "#1F3A93", "No sites selected" = "#9E9E9E")
d$model <- factor(ifelse(d$K > 0, "Sites selected", "No sites selected"),
                  levels = names(PAL_MODEL))
n <- nrow(d)

theme_fig <- theme_classic(base_size = 8) +
  theme(axis.text = element_text(size = 7), axis.title = element_text(size = 8),
        legend.title = element_blank(), legend.text = element_text(size = 7),
        legend.key.size = unit(3, "mm"), plot.margin = margin(4, 6, 4, 4))

panel <- function(col, binwidth, obs, xlab) {
  x <- d[[col]]
  lab <- sprintf("median %.2f\n95th pct %.2f\nAUC = 1: %d/%d", median(x),
                 quantile(x, 0.95), sum(x >= 1), n)
  p <- ggplot(d, aes(.data[[col]], fill = model)) +
    geom_histogram(binwidth = binwidth, center = 0, colour = "white",
                   linewidth = 0.2) +
    scale_fill_manual(values = PAL_MODEL, drop = FALSE) +
    scale_x_continuous(breaks = seq(0, 1, 0.25)) +
    coord_cartesian(xlim = c(-0.02, 1.04)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    annotate("text", x = 0.02, y = Inf, label = lab, hjust = 0, vjust = 1.2,
             size = 2.4, colour = "grey20") +
    labs(x = xlab, y = "Permutations") +
    theme_fig
  if (is.finite(obs))
    p <- p + geom_vline(xintercept = obs, linetype = "dashed", linewidth = 0.4,
                        colour = "grey20")
  p
}

# Holdout AUC takes values in steps of 1/30 (5 held-out cases x 6 controls):
# bins centred on 0 put one bin on each possible value
fig <- panel("train_auc", 0.025, OBS_TRAIN, "Training AUC (null)") +
  panel("holdout_auc", 1 / 30, OBS_HOLDOUT, "Holdout AUC (null)") +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10))

ggsave(OUT_PDF, fig, width = 170, height = 75, units = "mm", bg = "white")

cat(sprintf("%d permutations; %d with no sites selected\n", n, sum(d$K == 0)))
cat("Wrote", OUT_CSV, "\n      ", OUT_PDF, "\n")
