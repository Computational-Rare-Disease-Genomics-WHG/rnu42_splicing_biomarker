#!/usr/bin/env Rscript
# =============================================================================
# go_enrichment_event_adjusted.R
# GO over-representation for the insT and Stem III candidate genes, adjusted
# for the number of A5SS events per gene, using goseq (Young et al. 2010,
# Genome Biology). Genes with more quantified A5SS events have more chances to
# contain a candidate event; enrichGO (go_enrichment_candidates.R) does not
# allow for that.
#
# goseq fits the probability of a gene being a candidate as a function of a
# per-gene bias covariate (here: number of A5SS events quantified in both
# cohorts) and tests each GO term against that weighted null (Wallenius).
# The same run with method = "Hypergeometric" (no adjustment) is reported
# alongside as a check against the enrichGO result.
#
# Matches go_enrichment_candidates.R: background = genes with an A5SS event
# quantified in both cohorts; gene sets = concordant insT / Stem III candidate
# genes; GO annotation from org.Hs.eg.db (GOALL, as enrichGO); per ontology,
# universe = background genes annotated in that ontology; terms with 10-500
# universe genes and >= 1 candidate gene; BH adjustment per set x ontology.
#
# Inputs:
#   outputs/strict_featsel/a5ss_candidate_table_{insT,stemIII}.csv
#   outputs/psi_matrix.rds, outputs/nava_psi_matrix.rds
#   data/rmats/A5SS.MATS.JC.txt
# Output (term IDs, names, counts, P/q values; no gene names):
#   outputs/strict_featsel/go_enrichment_event_adjusted.csv
#
# Requires goseq (pixi.toml; install with CURL_CA_BUNDLE, as GO.db).
# Run: pixi run Rscript scripts/gel/go_enrichment_event_adjusted.R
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
  library(goseq)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# ---- Configuration ----------------------------------------------------------
TABLES   <- c(insT    = "outputs/strict_featsel/a5ss_candidate_table_insT.csv",
              stemIII = "outputs/strict_featsel/a5ss_candidate_table_stemIII.csv")
SET_LAB  <- c(insT = "insT", stemIII = "Stem III")
GEL_PSI  <- "outputs/psi_matrix.rds"
NAVA_PSI <- "outputs/nava_psi_matrix.rds"
GEL_A5SS <- "data/rmats/A5SS.MATS.JC.txt"
OUT_CSV  <- "outputs/strict_featsel/go_enrichment_event_adjusted.csv"
ONTS     <- c("BP", "MF", "CC")
FDR      <- 0.05
MIN_GS   <- 10L
MAX_GS   <- 500L

stopifnot("Missing input" = all(file.exists(c(TABLES, GEL_PSI, NAVA_PSI, GEL_A5SS))))

# ---- Background + events per gene (as ndd_enrichment_candidates.R) ----------
gel_ev  <- readRDS(GEL_PSI)$events
nava_ev <- readRDS(NAVA_PSI)$events
shared_a5ss <- intersect(gel_ev$coord_nostrand[gel_ev$EventType   == "A5SS"],
                         nava_ev$coord_nostrand[nava_ev$EventType == "A5SS"])
a5 <- read.delim(GEL_A5SS, stringsAsFactors = FALSE, check.names = FALSE)
a5_cns  <- sub("^([^:]+):[^:]+:", "\\1:", do.call(paste, c(a5[, 4:11], sep = ":")))
a5_ensg <- sub("\\..*$", "", gsub('"', "", a5[[2L]]))
keep    <- a5_cns %in% shared_a5ss & !is.na(a5_ensg) & nzchar(a5_ensg)
n_ev    <- table(unique(data.frame(cns = a5_cns[keep], ensg = a5_ensg[keep]))$ensg)
n_ev    <- setNames(as.integer(n_ev), names(n_ev))
cat(sprintf("Background: %d genes\n", length(n_ev)))

# ---- Gene sets --------------------------------------------------------------
fg <- lapply(TABLES, function(p) {
  t <- read.csv(p, stringsAsFactors = FALSE)
  stopifnot(all(c("ensg", "concordant") %in% names(t)))
  g <- unique(t$ensg[t$concordant %in% TRUE & !is.na(t$ensg) & nzchar(t$ensg)])
  stopifnot("Candidate genes missing from background" = all(g %in% names(n_ev)))
  g
})

# ---- GO annotation (GOALL = term plus descendants' genes, as enrichGO) -------
ann <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = names(n_ev), keytype = "ENSEMBL",
                                              columns = c("GOALL", "ONTOLOGYALL")))
ann <- unique(ann[!is.na(ann$GOALL), c("ENSEMBL", "GOALL", "ONTOLOGYALL")])

# ---- goseq per set x ontology -----------------------------------------------
res <- list()
for (o in ONTS) {
  g2c <- ann[ann$ONTOLOGYALL == o, c("ENSEMBL", "GOALL")]
  uni <- names(n_ev)[names(n_ev) %in% g2c$ENSEMBL]   # enrichGO universe for this ontology
  g2c <- g2c[g2c$ENSEMBL %in% uni, ]
  size <- table(g2c$GOALL)
  for (s in names(fg)) {
    de  <- setNames(as.integer(uni %in% fg[[s]]), uni)
    pwf <- nullp(de, bias.data = n_ev[uni], plot.fit = FALSE)
    adj <- goseq(pwf, gene2cat = g2c, method = "Wallenius")
    raw <- goseq(pwf, gene2cat = g2c, method = "Hypergeometric")
    df  <- merge(adj[, c("category", "over_represented_pvalue", "numDEInCat", "numInCat", "term")],
                 setNames(raw[, c("category", "over_represented_pvalue")], c("category", "unadjusted_p")),
                 by = "category")
    names(df)[names(df) == "over_represented_pvalue"] <- "adjusted_p"
    # Tested terms as enrichGO: 10-500 universe genes, >= 1 candidate gene
    df <- df[df$numInCat >= MIN_GS & df$numInCat <= MAX_GS & df$numDEInCat >= 1L, ]
    stopifnot("goseq term sizes disagree with annotation" =
                all(df$numInCat == as.integer(size[df$category])))
    df$unadjusted_q <- p.adjust(df$unadjusted_p, "BH")
    df$adjusted_q   <- p.adjust(df$adjusted_p,   "BH")
    cat(sprintf("%s %s: %d/%d candidate genes annotated, %d terms tested; FDR < %.2f: unadjusted %d, adjusted %d\n",
                SET_LAB[[s]], o, sum(de), length(de), nrow(df), FDR,
                sum(df$unadjusted_q < FDR), sum(df$adjusted_q < FDR)))
    res[[paste(s, o)]] <- data.frame(set = SET_LAB[[s]], ontology = o, ID = df$category,
                                     Description = df$term, Count = df$numDEInCat,
                                     n_set = sum(de), BgCount = df$numInCat, n_bg = length(de),
                                     unadjusted_p = df$unadjusted_p, unadjusted_q = df$unadjusted_q,
                                     adjusted_p = df$adjusted_p, adjusted_q = df$adjusted_q,
                                     stringsAsFactors = FALSE)
  }
}
out <- do.call(rbind, res)
out <- out[order(out$set, out$ontology, out$unadjusted_p), ]
rownames(out) <- NULL

cat(sprintf("\nTerms at FDR < %.2f by either test:\n", FDR))
hits <- out[out$unadjusted_q < FDR | out$adjusted_q < FDR, ]
if (nrow(hits)) print(hits[, c("set", "ontology", "Description", "Count", "BgCount",
                               "unadjusted_q", "adjusted_q")], row.names = FALSE, digits = 3) else cat("  none\n")
write.csv(out, OUT_CSV, row.names = FALSE)
cat(sprintf("\nWrote %s (term IDs, counts, P/q values; no gene names)\n", OUT_CSV))
