#!/usr/bin/env Rscript
# Layout: patchwork only -- never gridExtra arrangeGrob/grid.arrange
# =============================================================================
# go_enrichment_candidates.R
# GO over-representation (BP, MF, CC) for the insT and Stem III candidate
# event sets -- concordant events from the candidate tables
# (export_a5ss_candidate_full_table.R), one entry per gene.
#
# Background: genes with an A5SS event quantified in both cohorts (event
# present in both the GEL and Nava rMATS A5SS outputs -- the figure1.R
# "quantified in both cohorts" definition, restricted to A5SS). Gene IDs
# (Ensembl, version stripped) from the GEL rMATS A5SS file, as the tables.
#
# Test: clusterProfiler::enrichGO, BH-adjusted; terms with 10-500 background
# genes. Full result tables are kept; plots show terms at FDR < 0.05.
#
# Inputs:
#   outputs/strict_featsel/a5ss_candidate_table_{insT,stemIII}.csv
#   outputs/psi_matrix.rds, outputs/nava_psi_matrix.rds
#   data/rmats/A5SS.MATS.JC.txt
#
# Outputs:
#   outputs/strict_featsel/go_enrichment_candidates.rds  (result tables incl.
#     per-term gene lists -- GEL-derived, review before airlock -- plus the
#     2 x 3 dot-plot panel)
#
# Reported in the text only (2026-11-04: one term at FDR < 0.05 -- insT MF
# "transcription coregulator activity"; none for Stem III). Not a figure panel.
#   outputs/strict_featsel/go_enrichment_candidates_summary.csv  (terms,
#     counts, q-values only)
#   outputs/strict_featsel/figures/go_enrichment_candidates.pdf
#
# Requires clusterProfiler, org.Hs.eg.db and GO.db. GO.db/org.Hs.eg.db can't
# be installed through pixi on GEL (their install step downloads from
# bioconductor.org) -- install once inside `pixi shell` with BiocManager.
#
# Run: pixi run Rscript scripts/gel/go_enrichment_candidates.R
# =============================================================================

# ---- libpath (pixi-aware) ---------------------------------------------------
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
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(patchwork)
})

# ---- Configuration ----------------------------------------------------------
TABLES      <- c(insT    = "outputs/strict_featsel/a5ss_candidate_table_insT.csv",
                 stemIII = "outputs/strict_featsel/a5ss_candidate_table_stemIII.csv")
SET_LAB     <- c(insT = "insT", stemIII = "Stem III")
GEL_PSI     <- "outputs/psi_matrix.rds"
NAVA_PSI    <- "outputs/nava_psi_matrix.rds"
GEL_A5SS    <- "data/rmats/A5SS.MATS.JC.txt"
OUT_RDS     <- "outputs/strict_featsel/go_enrichment_candidates.rds"
OUT_SUMMARY <- "outputs/strict_featsel/go_enrichment_candidates_summary.csv"
OUT_PDF     <- "outputs/strict_featsel/figures/go_enrichment_candidates.pdf"

ONTS        <- c(BP = "Biological process", MF = "Molecular function", CC = "Cellular component")
FDR         <- 0.05
MIN_GS      <- 10L
MAX_GS      <- 500L
TOP_N       <- 10L     # terms shown per dot plot
TXT_PT      <- 7

stopifnot(all(file.exists(c(TABLES, GEL_PSI, NAVA_PSI, GEL_A5SS))))
dir.create(dirname(OUT_PDF), recursive = TRUE, showWarnings = FALSE)

# ---- Background: genes with an A5SS event in both cohorts -------------------
gel_ev  <- readRDS(GEL_PSI)$events
nava_ev <- readRDS(NAVA_PSI)$events
shared_a5ss <- intersect(gel_ev$coord_nostrand[gel_ev$EventType   == "A5SS"],
                         nava_ev$coord_nostrand[nava_ev$EventType == "A5SS"])

a5 <- read.delim(GEL_A5SS, stringsAsFactors = FALSE, check.names = FALSE)
a5_cns  <- sub("^([^:]+):[^:]+:", "\\1:", do.call(paste, c(a5[, 4:11], sep = ":")))
a5_ensg <- sub("\\..*$", "", gsub('"', "", a5[[2L]]))
universe <- unique(a5_ensg[a5_cns %in% shared_a5ss])
universe <- universe[!is.na(universe) & nzchar(universe)]
cat(sprintf("Background: %d A5SS events in both cohorts -> %d genes\n",
            length(shared_a5ss), length(universe)))

# ---- Foreground: concordant candidate genes ---------------------------------
fg <- lapply(TABLES, function(p) {
  t <- read.csv(p, stringsAsFactors = FALSE)
  stopifnot(all(c("ensg", "concordant") %in% names(t)))
  g <- unique(t$ensg[t$concordant & !is.na(t$ensg) & nzchar(t$ensg)])
  stopifnot("Candidate genes missing from background" = all(g %in% universe))
  g
})
for (s in names(fg)) cat(sprintf("%s: %d concordant-event genes\n", SET_LAB[[s]], length(fg[[s]])))

# ---- Enrichment --------------------------------------------------------------
run_go <- function(genes, ont) {
  res <- enrichGO(gene = genes, universe = universe, OrgDb = org.Hs.eg.db,
                  keyType = "ENSEMBL", ont = ont, pAdjustMethod = "BH",
                  pvalueCutoff = 1, qvalueCutoff = 1,
                  minGSSize = MIN_GS, maxGSSize = MAX_GS, readable = TRUE)
  df <- if (is.null(res)) data.frame() else as.data.frame(res)
  if (nrow(df)) df$GeneRatio_num <- vapply(strsplit(df$GeneRatio, "/"),
                                           function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
  df
}
results <- lapply(fg, function(g) setNames(lapply(names(ONTS), function(o) run_go(g, o)), names(ONTS)))

for (s in names(results)) for (o in names(ONTS)) {
  df <- results[[s]][[o]]
  cat(sprintf("%s %s: %d terms tested, %d at FDR < %.2f\n", SET_LAB[[s]], o,
              nrow(df), sum(df$p.adjust < FDR), FDR))
}

# ---- Dot plots ----------------------------------------------------------------
wrap_term <- function(x, width = 32) vapply(x, function(s) paste(strwrap(s, width), collapse = "\n"), character(1))

go_dot <- function(df, title) {
  sig <- if (nrow(df)) df[df$p.adjust < FDR, , drop = FALSE] else df
  if (!nrow(sig)) {
    best <- if (nrow(df)) sprintf("\n(lowest q = %.2g)", min(df$p.adjust)) else ""
    return(ggplot() + annotate("text", x = 0, y = 0, size = TXT_PT / .pt, colour = "grey40",
                               label = sprintf("No terms at FDR < %.2f%s", FDR, best)) +
             labs(title = title) + theme_void(base_size = TXT_PT) +
             theme(plot.title = element_text(size = TXT_PT, hjust = 0.5)))
  }
  sig <- head(sig[order(sig$p.adjust), , drop = FALSE], TOP_N)
  sig$term <- factor(wrap_term(sig$Description), levels = rev(wrap_term(sig$Description)))
  ggplot(sig, aes(x = GeneRatio_num, y = term, size = Count, colour = p.adjust)) +
    geom_point() +
    scale_colour_gradient(low = "#E64B35", high = "#4DBBD5", name = "p.adjust") +
    scale_size_continuous(range = c(1.5, 4), name = "Count") +
    labs(x = "GeneRatio", y = NULL, title = title) +
    theme_bw(base_size = TXT_PT) +
    theme(plot.title   = element_text(size = TXT_PT, hjust = 0.5),
          axis.text    = element_text(size = TXT_PT),
          axis.text.y  = element_text(lineheight = 0.85),
          legend.key.size = unit(3, "mm"))
}

plots <- unlist(lapply(names(results), function(s) lapply(names(ONTS), function(o)
  go_dot(results[[s]][[o]], sprintf("%s: %s", SET_LAB[[s]], ONTS[[o]])))), recursive = FALSE)
panel <- wrap_plots(plots, ncol = length(ONTS), byrow = TRUE)

pdf(OUT_PDF, width = 170 / 25.4, height = 120 / 25.4)
print(panel)
dev.off()

# ---- Save ---------------------------------------------------------------------
summary_df <- do.call(rbind, lapply(names(results), function(s) do.call(rbind, lapply(names(ONTS), function(o) {
  df <- results[[s]][[o]]
  if (!nrow(df)) return(NULL)
  data.frame(set = SET_LAB[[s]], ontology = o, ID = df$ID, Description = df$Description,
             GeneRatio = df$GeneRatio, BgRatio = df$BgRatio, Count = df$Count,
             pvalue = df$pvalue, p.adjust = df$p.adjust, stringsAsFactors = FALSE)
}))))
write.csv(summary_df, OUT_SUMMARY, row.names = FALSE)
saveRDS(list(results = results, panel = panel, n_universe = length(universe),
             n_fg = lengths(fg), settings = list(FDR = FDR, MIN_GS = MIN_GS, MAX_GS = MAX_GS,
                                                 TOP_N = TOP_N, background = "A5SS events in both cohorts")),
        OUT_RDS)
cat(sprintf("\nWrote %s\n      %s\n      %s\n", OUT_RDS, OUT_SUMMARY, OUT_PDF))
