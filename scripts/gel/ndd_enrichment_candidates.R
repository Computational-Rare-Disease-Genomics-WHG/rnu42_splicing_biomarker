#!/usr/bin/env Rscript
# =============================================================================
# ndd_enrichment_candidates.R
# Exploratory: are neurodevelopmental-disorder (NDD) genes over-represented
# among the insT and Stem III candidate genes and signature genes? Redo of the
# April 2026 test (figure2_panelC_enrichment.R, v4 signature; negative after
# length adjustment) on the strict-featsel candidate tables.
#
# NDD genes: Ensembl G2P Developmental Disorders panel (DDG2P export
# 2026-10-29), genes with a definitive, strong or moderate record. Gene
# symbols mapped to Ensembl IDs with org.Hs.eg.db; the 10 symbols it does
# not know (renamed since that release, or non-coding) are mapped by HGNC ID
# from GENCODE v49 (HGNC_FALLBACK below). Any other unmapped gene stops.
# Background: genes with an A5SS event quantified in both cohorts -- the same
# background as go_enrichment_candidates.R (candidates are A5SS events).
#
# Gene sets (one entry per gene, Ensembl ID, version stripped):
#   insT candidates      concordant events in the insT candidate table
#   insT signature       is_insT_Tloop_signature
#   Stem III candidates  concordant events in the Stem III candidate table
#   Stem III signature   is_stemIII_signature
#
# Tests per set:
#   - Fisher's exact (two-sided) vs the background.
#   - Length-adjusted OR: logistic regression over background genes,
#       in_set ~ in_NDD + log(n A5SS events in both cohorts)
#     NDD genes are long and carry more events, hence more chances to be hit.
#   - Signatures only: hypergeometric P of the signature's NDD count given its
#     concordant candidate pool (did LASSO pick NDD genes preferentially?).
#
# Inputs:
#   outputs/strict_featsel/a5ss_candidate_table_{insT,stemIII}.csv
#   outputs/psi_matrix.rds, outputs/nava_psi_matrix.rds
#   data/rmats/A5SS.MATS.JC.txt
#   data/DDG2P_2026-10-29.csv
# Output (counts, odds ratios and P values only; no gene names):
#   outputs/strict_featsel/ndd_enrichment_candidates_ddg2p.csv
#
# Run: pixi run Rscript scripts/gel/ndd_enrichment_candidates.R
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

# ---- Configuration ----------------------------------------------------------
TABLES     <- c(insT    = "outputs/strict_featsel/a5ss_candidate_table_insT.csv",
                stemIII = "outputs/strict_featsel/a5ss_candidate_table_stemIII.csv")
SIG_FLAG   <- c(insT = "is_insT_Tloop_signature", stemIII = "is_stemIII_signature")
SET_LAB    <- c(insT = "insT", stemIII = "Stem III")
GEL_PSI    <- "outputs/psi_matrix.rds"
NAVA_PSI   <- "outputs/nava_psi_matrix.rds"
GEL_A5SS   <- "data/rmats/A5SS.MATS.JC.txt"
DDG2P_PATH <- "data/DDG2P_2026-10-29.csv"
DDG2P_CONF <- c("definitive", "strong", "moderate")
# DDG2P genes whose current symbol is not in org.Hs.eg.db v3.20: HGNC ID ->
# Ensembl gene, from the hgnc_id attribute of GENCODE v49 gene records.
HGNC_FALLBACK <- c(`7494`  = "ENSG00000210196",   # MT-TP
                   `17272` = "ENSG00000151849",   # CPAP (CENPJ)
                   `32700` = "ENSG00000167131",   # DNAAF19 (CCDC103)
                   `29937` = "ENSG00000139537",   # DRC2 (CCDC65)
                   `18119` = "ENSG00000145375",   # AFG2A (SPATA5)
                   `4166`  = "ENSG00000141013",   # DRC4 (GAS8)
                   `28178` = "ENSG00000136710",   # VMA22 (CCDC115)
                   `18085` = "ENSG00000244045",   # VMA12 (TMEM199)
                   `28762` = "ENSG00000171763",   # AFG2B (SPATA5L1)
                   `10152` = "ENSG00000222328")   # RNU2-2
OUT_CSV    <- "outputs/strict_featsel/ndd_enrichment_candidates_ddg2p.csv"

stopifnot("Missing input" = all(file.exists(c(TABLES, GEL_PSI, NAVA_PSI, GEL_A5SS, DDG2P_PATH))))

# ---- NDD genes: DDG2P DD panel, definitive/strong/moderate -----------------
g2p <- read.csv(DDG2P_PATH, check.names = FALSE, stringsAsFactors = FALSE)
need <- c("gene symbol", "hgnc id", "confidence", "panel")
if (!all(need %in% names(g2p)))
  stop("DDG2P columns missing: ", paste(setdiff(need, names(g2p)), collapse = ", "),
       "\n  columns found: ", paste(names(g2p), collapse = " | "))
on_dd <- vapply(strsplit(g2p$panel, ";"), function(x) "DD" %in% trimws(x), logical(1))
genes <- unique(g2p[on_dd & g2p$confidence %in% DDG2P_CONF, c("gene symbol", "hgnc id")])
stopifnot("DDG2P symbol / HGNC ID not one-to-one" =
            !anyDuplicated(genes[["gene symbol"]]) && !anyDuplicated(genes[["hgnc id"]]))
map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = genes[["gene symbol"]],
                                              keytype = "SYMBOL", columns = "ENSEMBL"))
by_sym   <- map$ENSEMBL[!is.na(map$ENSEMBL)]
unmapped <- genes[!genes[["gene symbol"]] %in% map$SYMBOL[!is.na(map$ENSEMBL)], ]
fb <- HGNC_FALLBACK[as.character(unmapped[["hgnc id"]])]
if (anyNA(fb)) stop("DDG2P genes with no Ensembl mapping (add to HGNC_FALLBACK): ",
                    paste(unmapped[["gene symbol"]][is.na(fb)], collapse = ", "))
ndd <- unique(c(by_sym, unname(fb)))
cat(sprintf("DDG2P DD panel (%s): %d genes; %d mapped by symbol, %d by HGNC ID (%s)\n",
            paste(DDG2P_CONF, collapse = "/"), nrow(genes), nrow(genes) - nrow(unmapped),
            nrow(unmapped), paste(unmapped[["gene symbol"]], collapse = ", ")))

# ---- Background: genes with an A5SS event in both cohorts -------------------
# Same construction as go_enrichment_candidates.R, plus events per gene.
gel_ev  <- readRDS(GEL_PSI)$events
nava_ev <- readRDS(NAVA_PSI)$events
shared_a5ss <- intersect(gel_ev$coord_nostrand[gel_ev$EventType   == "A5SS"],
                         nava_ev$coord_nostrand[nava_ev$EventType == "A5SS"])
a5 <- read.delim(GEL_A5SS, stringsAsFactors = FALSE, check.names = FALSE)
a5_cns  <- sub("^([^:]+):[^:]+:", "\\1:", do.call(paste, c(a5[, 4:11], sep = ":")))
a5_ensg <- sub("\\..*$", "", gsub('"', "", a5[[2L]]))
keep    <- a5_cns %in% shared_a5ss & !is.na(a5_ensg) & nzchar(a5_ensg)
ev_gene <- unique(data.frame(cns = a5_cns[keep], ensg = a5_ensg[keep]))
n_ev    <- table(ev_gene$ensg)
bg <- data.frame(ensg = names(n_ev), n_events = as.integer(n_ev), stringsAsFactors = FALSE)

bg$in_ndd <- bg$ensg %in% ndd
cat(sprintf("Background: %d A5SS events in both cohorts -> %d genes, %d NDD (%.1f%%)\n",
            length(shared_a5ss), nrow(bg), sum(bg$in_ndd), 100 * mean(bg$in_ndd)))
cat(sprintf("A5SS events per gene: median NDD %g, other %g\n",
            median(bg$n_events[bg$in_ndd]), median(bg$n_events[!bg$in_ndd])))

# ---- Gene sets --------------------------------------------------------------
sets <- list(); pools <- list()
for (s in names(TABLES)) {
  t <- read.csv(TABLES[[s]], stringsAsFactors = FALSE)
  stopifnot(all(c("ensg", "concordant", SIG_FLAG[[s]]) %in% names(t)))
  ok   <- !is.na(t$ensg) & nzchar(t$ensg)
  conc <- unique(t$ensg[ok & t$concordant %in% TRUE])
  sig  <- unique(t$ensg[ok & t[[SIG_FLAG[[s]]]] %in% TRUE])
  stopifnot("Candidate genes missing from background" = all(conc %in% bg$ensg),
            "Signature genes not in concordant pool"  = all(sig %in% conc))
  sets[[paste(SET_LAB[[s]], "candidates")]] <- conc
  sets[[paste(SET_LAB[[s]], "signature")]]  <- sig
  pools[[paste(SET_LAB[[s]], "signature")]] <- conc
}

# ---- Tests ------------------------------------------------------------------
res <- do.call(rbind, lapply(names(sets), function(nm) {
  g <- sets[[nm]]
  in_set <- bg$ensg %in% g
  a <- sum(in_set & bg$in_ndd);  b <- sum(in_set & !bg$in_ndd)
  c <- sum(!in_set & bg$in_ndd); d <- sum(!in_set & !bg$in_ndd)
  ft <- fisher.test(matrix(c(a, b, c, d), 2L, byrow = TRUE))
  fit <- suppressWarnings(glm(in_set ~ in_ndd + log(n_events), data = bg, family = binomial()))
  co  <- summary(fit)$coefficients["in_nddTRUE", ]
  pool_p <- NA_real_; pool_exp <- NA_real_
  if (!is.null(pools[[nm]])) {
    pl <- pools[[nm]]; M <- sum(pl %in% ndd); N <- length(pl); K <- length(g)
    pool_exp <- K * M / N
    pool_p   <- phyper(a - 1L, M, N - M, K, lower.tail = FALSE)
  }
  data.frame(set = nm, n_genes = length(g), n_ndd = a,
             pct_ndd = 100 * a / length(g),
             pct_ndd_background = 100 * mean(bg$in_ndd),
             fisher_or = unname(ft$estimate), fisher_lo = ft$conf.int[1], fisher_hi = ft$conf.int[2],
             fisher_p = ft$p.value,
             length_adj_or = exp(co[["Estimate"]]),
             length_adj_lo = exp(co[["Estimate"]] - 1.96 * co[["Std. Error"]]),
             length_adj_hi = exp(co[["Estimate"]] + 1.96 * co[["Std. Error"]]),
             length_adj_p  = co[["Pr(>|z|)"]],
             vs_pool_expected = pool_exp, vs_pool_p = pool_p,
             stringsAsFactors = FALSE)
}))

cat("\nNDD enrichment (background: genes with A5SS events in both cohorts):\n")
print(res, row.names = FALSE, digits = 3)
write.csv(res, OUT_CSV, row.names = FALSE)
cat(sprintf("\nWrote %s (counts, ORs and P values only; no gene names)\n", OUT_CSV))
