#!/usr/bin/env Rscript
# =============================================================================
# figure_s9.R
# Paper Supplementary Figure S9: the splicing signatures in UDN fibroblasts
# (2 n.64_65insT cases, 13 controls). Styled as Figure 4C/4D (figure4.R).
#
#   Panels A/B - n.64_65insT (T-loop) signature, 11 events
#   Panels C/D - Stem III signature, 6 events, applied to the same fibroblasts
#
#   A/C - signature events: x = mean Delta logit-PSI of whole blood and
#         lymphocytes for that signature's carriers (insT or Stem III
#         carriers - controls; candidate table, as Figure 4C), y = Delta
#         logit-PSI in fibroblasts (mean bb-logit-PSI of the n.64_65insT
#         cases - mean of controls). Filled = rMATS FDR < 0.05 in the
#         fibroblast run, hollow otherwise. y = x line, R^2.
#   B/D - LASSO P(case) per sample, control means from the fibroblast
#         controls, jitter + median line as Figure 4D. Computed here from
#         each signature export, as for the iPSCs (Figure 4D / S8D); same
#         formula as the public renu-score tool.
#
# Inputs (local; no GEL data):
#   data/udn_fibs/A5SS.MATS.JC.txt          fibroblast rMATS (group 1 = cases)
#   data/splicing_signature/strict_featsel_export/documents_20261202/
#     a5ss_candidate_table_insT.csv         insT blood/lymphocyte effects, signature flag
#   data/splicing_signature/strict_featsel_export/documents_20261202/
#     a5ss_candidate_table_stemIII.csv      Stem III equivalents
#   data/splicing_signature/strict_featsel_export/documents_20261105/
#     insT_signature_export{.csv,_meta.txt}     insT weights + intercept (panel B)
#   data/splicing_signature/strict_featsel_export/documents_20261202/
#     stemIII_signature_export{.csv,_meta.txt}  Stem III weights + intercept (panel D)
#
# Outputs:
#   outputs/strict_featsel/figures/figure_s9.{pdf,png}
#
# Run from project root: Rscript scripts/figure_s9.R
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

FIB_RMATS <- "data/udn_fibs/A5SS.MATS.JC.txt"
OUT_DIR   <- "outputs/strict_featsel/figures"
OUT_PDF   <- file.path(OUT_DIR, "figure_s9.pdf")
OUT_PNG   <- file.path(OUT_DIR, "figure_s9.png")
N_CASE    <- 2L     # rMATS group 1 = n.64_65insT cases; group 2 = controls
N_CTRL    <- 13L
PAL_DISC  <- "#BBBBBB"

SIGS <- list(
  insT = list(
    cand  = "data/splicing_signature/strict_featsel_export/documents_20261202/a5ss_candidate_table_insT.csv",
    flag  = "is_insT_Tloop_signature", wb = "wb_delta_logitPSI_Tloop",
    ly    = "lymph_delta_logitPSI_Tloop", K = 11L,
    sig   = "data/splicing_signature/strict_featsel_export/documents_20261105/insT_signature_export.csv",
    meta  = "data/splicing_signature/strict_featsel_export/documents_20261105/insT_signature_export_meta.txt",
    col   = "#D55E00",   # PAL_TLOOP, figure4.R
    xlab  = "WB + lymphocyte mean Δ logit-PSI\n(n.64_65insT - controls)",
    ylab_b = "T-loop signature P(case)"),
  stemIII = list(
    cand  = "data/splicing_signature/strict_featsel_export/documents_20261202/a5ss_candidate_table_stemIII.csv",
    flag  = "is_stemIII_signature", wb = "wb_delta_logitPSI_StemIII",
    ly    = "lymph_delta_logitPSI_StemIII", K = 6L,
    sig   = "data/splicing_signature/strict_featsel_export/documents_20261202/stemIII_signature_export.csv",
    meta  = "data/splicing_signature/strict_featsel_export/documents_20261202/stemIII_signature_export_meta.txt",
    col   = "#F4A582",  # PAL_STEMIII, figure3.R
    xlab  = "WB + lymphocyte mean Δ logit-PSI\n(Stem III - controls)",
    ylab_b = "Stem III signature P(case)"))

stopifnot("Fibroblast rMATS not found" = file.exists(FIB_RMATS))
for (s in SIGS) stopifnot("Candidate table not found" = file.exists(s$cand),
                          "Signature export not found" = file.exists(s$sig) && file.exists(s$meta))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

pub_theme <- theme_classic(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        axis.text        = element_text(size = 7),
        axis.title       = element_text(size = 8),
        legend.text      = element_text(size = 7),
        plot.margin      = margin(2, 4, 2, 2))

fib <- read.delim(FIB_RMATS, stringsAsFactors = FALSE, check.names = FALSE)
key <- function(chr, s, a, b, c, d, e, f) paste(chr, s, a, b, c, d, e, f, sep = ":")
fib_key <- key(fib$chr, fib$strand, fib$longExonStart_0base, fib$longExonEnd,
               fib$shortES, fib$shortEE, fib$flankingES, fib$flankingEE)
num <- function(x) as.numeric(strsplit(x, ",")[[1]])
bb_logit <- function(ijc, sjc) { p <- (ijc + 0.5) / (ijc + sjc + 1); log(p / (1 - p)) }

# ---- Effect-size scatter (A/C) ----------------------------------------------------
scatter_panel <- function(cfg, label) {
  cand <- read.csv(cfg$cand, stringsAsFactors = FALSE)
  sig  <- cand[cand[[cfg$flag]], ]
  stopifnot("Unexpected number of signature events" = nrow(sig) == cfg$K)
  m <- match(key(sig$chr, sig$strand, sig$longExonStart_0base, sig$longExonEnd_1based,
                 sig$shortES_0base, sig$shortEE_1based, sig$flankingES_0base, sig$flankingEE_1based),
             fib_key)
  stopifnot("Signature events missing from fibroblast rMATS" = !anyNA(m))
  fib_delta <- vapply(m, function(i) {
    ijc <- c(num(fib$IJC_SAMPLE_1[i]), num(fib$IJC_SAMPLE_2[i]))
    sjc <- c(num(fib$SJC_SAMPLE_1[i]), num(fib$SJC_SAMPLE_2[i]))
    stopifnot("Unexpected sample count" = length(ijc) == N_CASE + N_CTRL)
    lp <- bb_logit(ijc, sjc)
    mean(lp[seq_len(N_CASE)]) - mean(lp[-seq_len(N_CASE)])
  }, numeric(1))
  d <- data.frame(gene = sig$gene_symbol,
                  x = rowMeans(cbind(sig[[cfg$wb]], sig[[cfg$ly]]), na.rm = TRUE),
                  y = fib_delta, fdr = as.numeric(fib$FDR[m]), stringsAsFactors = FALSE)
  d$fdr_sig  <- d$fdr < 0.05
  d$fill_col <- ifelse(d$fdr_sig, cfg$col, NA)
  r2 <- cor(d$x, d$y)^2
  cat(sprintf("\n%s scatter: %d events, R^2 = %.2f, FDR < 0.05 in fibroblasts: %d, same direction: %d\n",
              label, nrow(d), r2, sum(d$fdr_sig), sum(sign(d$x) == sign(d$y))))
  print(d[, c("gene", "x", "y", "fdr")], row.names = FALSE, digits = 3)

  lim <- ceiling(max(abs(c(d$x, d$y))) * 10) / 10
  leg <- data.frame(x = rep(-10 * lim, 2), y = rep(-10 * lim, 2), fdr_sig = c(TRUE, FALSE))
  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60", linewidth = 0.3) +
    geom_point(aes(fill = fill_col), colour = cfg$col, shape = 21, size = 2.2, stroke = 0.6) +
    scale_fill_identity() +
    geom_point(data = leg, aes(shape = fdr_sig), colour = "grey30", size = 1.8) +
    scale_shape_manual(name = NULL, values = c(`TRUE` = 16, `FALSE` = 1),
                       labels = c(`TRUE` = "Fibroblast FDR < 0.05",
                                  `FALSE` = "Fibroblast FDR ≥ 0.05")) +
    geom_text_repel(aes(label = gene), colour = cfg$col, size = 2.2, fontface = "italic",
                    segment.size = 0.2, segment.alpha = 0.5, box.padding = 0.3,
                    point.padding = 0.15, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
    annotate("text", x = -lim, y = lim, label = sprintf("R² = %.2f", r2),
             hjust = 0, vjust = 1, size = 2.6, colour = "grey20") +
    coord_cartesian(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    labs(x = cfg$xlab, y = "Δ logit-PSI\n(fibroblast n.64_65insT - control)") +
    pub_theme
}

# ---- Local LASSO scoring (B/D) -----------------------------------------------------
# Same as the iPSC scoring and the renu-score tool: oriented Delta bb-logit-PSI against
# the fibroblast control means, then intercept + weights from the export.
score_local <- function(cfg) {
  sig <- read.csv(cfg$sig, stringsAsFactors = FALSE)
  ic  <- as.numeric(sub(".*: *", "", grep("^intercept_at_1se", readLines(cfg$meta), value = TRUE)))
  stopifnot("Could not parse intercept_at_1se" = length(ic) == 1L && is.finite(ic),
            "Signature size differs from K" = nrow(sig) == cfg$K)
  m <- match(key(sig$chr, sig$strand, sig$longExonStart_0base, sig$longExonEnd_1based,
                 sig$shortES_0base, sig$shortEE_1based, sig$flankingES_0base, sig$flankingEE_1based),
             fib_key)
  stopifnot("Signature events missing from fibroblast rMATS" = !anyNA(m))
  lp <- vapply(m, function(i)
    bb_logit(c(num(fib$IJC_SAMPLE_1[i]), num(fib$IJC_SAMPLE_2[i])),
             c(num(fib$SJC_SAMPLE_1[i]), num(fib$SJC_SAMPLE_2[i]))),
    numeric(N_CASE + N_CTRL))
  is_ctrl <- seq_len(N_CASE + N_CTRL) > N_CASE
  oriented <- sweep(sweep(lp, 2, colMeans(lp[is_ctrl, , drop = FALSE])), 2, sig$direction, "*")
  data.frame(role = ifelse(is_ctrl, "control", "case"),
             lasso_prob = plogis(ic + as.numeric(oriented %*% sig$beta_at_lambda1se)),
             stringsAsFactors = FALSE)
}

# ---- P(case) panels (B/D) ------------------------------------------------------------
score_panel <- function(cfg, label) {
  sc <- score_local(cfg)
  stopifnot("Unexpected case/control counts" = sum(sc$role == "case") == N_CASE &&
                                               sum(sc$role == "control") == N_CTRL)
  sc$group <- factor(ifelse(sc$role == "case", "n.64_65insT", "Control"),
                     levels = c("Control", "n.64_65insT"))
  med <- aggregate(lasso_prob ~ group, sc, median)
  med$label <- sprintf("median = %.2f", med$lasso_prob)
  cat(sprintf("\n%s P(case): median control %.3g, median n.64_65insT %.3g; lowest case %.3g, highest control %.3g\n",
              label, med$lasso_prob[med$group == "Control"], med$lasso_prob[med$group == "n.64_65insT"],
              min(sc$lasso_prob[sc$group == "n.64_65insT"]), max(sc$lasso_prob[sc$group == "Control"])))
  set.seed(1)
  ggplot(sc, aes(group, lasso_prob, colour = group)) +
    geom_jitter(width = 0.12, height = 0, size = 1.5, alpha = 0.85) +
    geom_errorbar(data = med, aes(x = group, ymin = lasso_prob, ymax = lasso_prob, colour = group),
                  inherit.aes = FALSE, width = 0.35, linewidth = 0.6) +
    geom_text(data = med, aes(x = group, y = lasso_prob, label = label),
              vjust = -1.4, size = 2.2, show.legend = FALSE) +
    scale_colour_manual(values = c(Control = PAL_DISC, `n.64_65insT` = cfg$col), guide = "none") +
    scale_y_continuous(limits = c(0, 1.1), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
    labs(x = NULL, y = cfg$ylab_b) +
    pub_theme
}

p_a <- scatter_panel(SIGS$insT,    "insT")
p_b <- score_panel(SIGS$insT,      "insT")
p_c <- scatter_panel(SIGS$stemIII, "Stem III")
p_d <- score_panel(SIGS$stemIII,   "Stem III")

fig <- (p_a + p_b) / (p_c + p_d) +
  plot_layout(widths = c(1.15, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 14),
        legend.position = "bottom", legend.key.size = unit(2.5, "mm"))
ggsave(OUT_PDF, fig, width = 170, height = 165, units = "mm", bg = "white", device = cairo_pdf)
ggsave(OUT_PNG, fig, width = 170, height = 165, units = "mm", dpi = 600, bg = "white")
cat(sprintf("\nSaved: %s and %s\n", OUT_PDF, OUT_PNG))
