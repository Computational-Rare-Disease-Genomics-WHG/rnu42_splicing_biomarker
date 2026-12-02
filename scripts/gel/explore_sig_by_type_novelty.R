#!/usr/bin/env Rscript
# Layout: patchwork only -- never gridExtra arrangeGrob/grid.arrange
# =============================================================================
# explore_sig_by_type_novelty.R
# Exploratory (reviewer question, not yet a paper figure): does the exome-
# capture protocol of the lymphocyte (Nava) cohort reduce detection of
# particular classes of splicing event, and does that explain its lower number
# of significant events (3,290 vs 11,557 among events quantified in both)?
#
# Separates detection from power (the plot shows B; A and C are in the CSV
# and console):
#   A. Events quantified per cohort, by rMATS event type and annotated vs
#      novel splice site (all events in each cohort's matrix).
#      -> does Nava see fewer novel / intronic events at all?
#   B. % significant (FDR < 0.05) among events quantified in BOTH cohorts,
#      same split. Capture cannot explain differences here, because both
#      cohorts detect these events.
#   C. Median control read depth (IJC + SJC) per event among events
#      quantified in both cohorts, same split.
#      -> does capture lower coverage at novel sites even when detected?
#
# Novel = any splice-site coordinate of the event absent from GENCODE v49 exon
# boundaries (same classification as figure1.R paragraph 1; read from
# figure1.R's events cache, so run figure1.R first).
#
# Inputs:
#   outputs/psi_matrix.rds, outputs/nava_psi_matrix.rds
#   outputs/figure1_events_cache.rds   (written by scripts/gel/figure1.R)
# Outputs (aggregate counts only, airlock-safe):
#   outputs/explore/sig_by_type_novelty.pdf
#   outputs/explore/sig_by_type_novelty.csv
#
# Run from workspace root: pixi run Rscript scripts/gel/explore_sig_by_type_novelty.R
# =============================================================================

# ---- libpath setup (pixi-aware) --------------------------------------------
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

# ---- Configuration ----------------------------------------------------------
GEL_PSI_PATH      <- "outputs/psi_matrix.rds"
NAVA_PSI_PATH     <- "outputs/nava_psi_matrix.rds"
EVENTS_CACHE_PATH <- "outputs/figure1_events_cache.rds"
OUT_DIR           <- "outputs/explore"
OUT_PDF           <- file.path(OUT_DIR, "sig_by_type_novelty.pdf")
OUT_CSV           <- file.path(OUT_DIR, "sig_by_type_novelty.csv")

FDR_THRESH  <- 0.05
EVENT_TYPES <- c("SE", "A5SS", "A3SS", "MXE", "RI")   # as figure1.R
WB_LAB <- "whole blood"; LY_LAB <- "lymphocytes"
PAL    <- c(`whole blood` = "#2C5AA0", lymphocytes = "#2AA198")   # figure1.R PAL_WB / PAL_LY

TXT_PT   <- 7
TXT_GEOM <- TXT_PT / ggplot2::.pt
pub_theme <- theme_classic(base_size = TXT_PT) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(size = TXT_PT),
        axis.text        = element_text(colour = "black", size = TXT_PT),
        axis.title       = element_text(size = TXT_PT),
        legend.text      = element_text(size = TXT_PT),
        legend.key.size  = unit(3, "mm"),
        plot.title       = element_text(size = TXT_PT, face = "bold"),
        plot.margin      = margin(4, 6, 4, 4))

stopifnot("GEL PSI matrix not found"  = file.exists(GEL_PSI_PATH),
          "Nava PSI matrix not found" = file.exists(NAVA_PSI_PATH),
          "figure1 events cache not found -- run scripts/gel/figure1.R first" =
            file.exists(EVENTS_CACHE_PATH))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- Load events + novelty --------------------------------------------------
load_events <- function(path, cohort_lab, cached) {
  ev <- readRDS(path)$events
  stopifnot(all(c("EventType", "coord_nostrand", "FDR", "mean_ctrl_depth") %in% names(ev)))
  ev$event_key <- paste(ev$EventType, ev$coord_nostrand, sep = "|")
  stopifnot("event_key not unique" = !anyDuplicated(ev$event_key),
            "events cache does not match PSI matrix -- rerun figure1.R" =
              identical(cached$event_key, ev$event_key))
  data.frame(cohort    = cohort_lab,
             event_key = ev$event_key,
             EventType = factor(ev$EventType, levels = EVENT_TYPES),
             novelty   = factor(ifelse(cached$is_novel, "Novel splice site", "Annotated"),
                                levels = c("Annotated", "Novel splice site")),
             sig       = !is.na(ev$FDR) & ev$FDR < FDR_THRESH,
             depth     = ev$mean_ctrl_depth,
             stringsAsFactors = FALSE)
}
cache <- readRDS(EVENTS_CACHE_PATH)
ev <- rbind(load_events(GEL_PSI_PATH,  WB_LAB, cache$gel),
            load_events(NAVA_PSI_PATH, LY_LAB, cache$nava))
stopifnot("Unexpected event types" = !anyNA(ev$EventType))
ev$cohort <- factor(ev$cohort, levels = c(WB_LAB, LY_LAB))
shared    <- intersect(ev$event_key[ev$cohort == WB_LAB], ev$event_key[ev$cohort == LY_LAB])
ev$shared <- ev$event_key %in% shared

# Sanity: significant-in-each-cohort counts among shared events (Figure 1B)
cat(sprintf("Events quantified in both cohorts: %s\n", format(length(shared), big.mark = ",")))
for (co in levels(ev$cohort))
  cat(sprintf("  significant among shared, %s: %s\n", co,
              format(sum(ev$sig & ev$shared & ev$cohort == co), big.mark = ",")))

# ---- Summary table ----------------------------------------------------------
grid <- expand.grid(cohort = levels(ev$cohort), EventType = EVENT_TYPES,
                    novelty = levels(ev$novelty), stringsAsFactors = FALSE)
tab <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g  <- grid[i, ]
  a  <- ev[ev$cohort == g$cohort & ev$EventType == g$EventType & ev$novelty == g$novelty, ]
  s  <- a[a$shared, ]
  data.frame(g,
             n_quantified        = nrow(a),
             n_shared            = nrow(s),
             n_sig_shared        = sum(s$sig),
             pct_sig_shared      = if (nrow(s)) 100 * mean(s$sig) else NA_real_,
             median_depth_shared = if (nrow(s)) median(s$depth, na.rm = TRUE) else NA_real_,
             stringsAsFactors = FALSE)
}))
tab$cohort    <- factor(tab$cohort, levels = c(WB_LAB, LY_LAB))
tab$EventType <- factor(tab$EventType, levels = EVENT_TYPES)
tab$novelty   <- factor(tab$novelty, levels = levels(ev$novelty))

cat("\nPer cohort x event type x annotation:\n")
print(tab[order(tab$novelty, tab$EventType, tab$cohort), ], row.names = FALSE, digits = 3)

pct_novel <- aggregate(cbind(novel = novelty == "Novel splice site") ~ cohort + EventType,
                       data = ev, FUN = function(x) round(100 * mean(x), 1))
cat("\n% of quantified events with a novel splice site:\n")
print(reshape(pct_novel, idvar = "EventType", timevar = "cohort", direction = "wide"),
      row.names = FALSE)

write.csv(tab, OUT_CSV, row.names = FALSE)

# ---- Plot -------------------------------------------------------------------
# One panel: % significant among events quantified in both cohorts, per event
# type; four bars per type = cohort (navy / teal, figure1.R) x annotation
# (annotated = full colour, novel splice site = light shade). Detection counts
# and depth stay in the CSV / console.
nov_lab <- tolower(levels(tab$novelty))
tab$grp <- factor(paste(tab$cohort, tolower(as.character(tab$novelty)), sep = ", "),
                  levels = c(paste(WB_LAB, nov_lab, sep = ", "),
                             paste(LY_LAB, nov_lab, sep = ", ")))
PAL_GRP <- setNames(c("#2C5AA0", "#9DB3DA", "#2AA198", "#9ED9D3"), levels(tab$grp))

fig <- ggplot(tab, aes(x = EventType, y = pct_sig_shared, fill = grp)) +
  geom_col(position = position_dodge(0.85), width = 0.8) +
  geom_text(aes(label = sprintf("%.1f", pct_sig_shared)), position = position_dodge(0.85),
            vjust = -0.3, size = TXT_GEOM) +
  scale_fill_manual(values = PAL_GRP, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "% of events quantified in both cohorts\nthat are significant (FDR < 0.05)") +
  pub_theme +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

pdf(OUT_PDF, width = 170 / 25.4, height = 85 / 25.4)
print(fig)
dev.off()
cat(sprintf("\nWrote %s\n      %s\n", OUT_PDF, OUT_CSV))
cat("Aggregate counts only -- no participant or sample identifiers.\n")
