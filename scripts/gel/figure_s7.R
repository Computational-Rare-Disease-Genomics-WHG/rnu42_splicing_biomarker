#!/usr/bin/env Rscript
# Layout: patchwork only -- never gridExtra arrangeGrob/grid.arrange
# =============================================================================
# figure_s7.R
# Paper Supplementary Figure S5 (RNU4-2 splicing biomarker manuscript):
# splice-site context for the insT and Stem III signature events.
#
# Event sets: the selected events of each signature, read from its candidate
# table (export_a5ss_candidate_full_table.R; is_insT_Tloop_signature /
# is_stemIII_signature). An event in both signatures appears in both sets.
#
#   Panel A - SpliceAI donor strengths at the decreased- and increased-usage
#             5'SS, per signature (placeholder if SpliceAI data missing).
#   Panel B - 5'SS sequence logos: insT signature (middle) and Stem III signature
#             (bottom); increased-usage and decreased-usage donor windows shown
#             side by side. Top, centred: reference logo of every distinct 5'SS
#             of the A5SS events quantified in both cohorts. ggseqlogo bits scale
#             (common 0-2 y axis), fallback bar chart if needed.
#
# Primary inputs:
#   outputs/strict_featsel/a5ss_candidate_table_insT.csv
#   outputs/strict_featsel/a5ss_candidate_table_stemIII.csv
#   outputs/psi_matrix.rds, outputs/nava_psi_matrix.rds, data/rmats/A5SS.MATS.JC.txt
#     (reference donor set)
#   <genome FASTA> + .fai
#
# Outputs:
#   outputs/strict_featsel/figures/figure_s7.pdf
#   outputs/strict_featsel/figure_s7_summary.rds   (counts + stats; airlock-safe)
#   outputs/strict_featsel/figure_s7_cache/*.rds   (workspace-only; carry gene identifiers;
#       each cache stores the event IDs it was built for and is rebuilt only
#       when the signature's events change)
#
# Run from workspace root: pixi run Rscript scripts/gel/figure_s7.R
#
# DATA PROTECTION: selected event_ids and gene symbols are GEL protected.
# Summary RDS carries only counts / aggregate stats and is airlock-safe.
# =============================================================================

# ---- libpath setup (pixi-aware) --------------------------------------------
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
  if (!is.null(candidate) && dir.exists(candidate)) {
    .libPaths(c(.libPaths(), candidate))
  }
  if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
}))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

# ---- Configuration ----------------------------------------------------------
INST_TABLE       <- "outputs/strict_featsel/a5ss_candidate_table_insT.csv"
STEMIII_TABLE    <- "outputs/strict_featsel/a5ss_candidate_table_stemIII.csv"
# Reference logo: every 5'SS (long and short donor) of the A5SS events
# quantified in both cohorts -- same background as go_enrichment_candidates.R.
GEL_PSI          <- "outputs/psi_matrix.rds"
NAVA_PSI         <- "outputs/nava_psi_matrix.rds"
GEL_A5SS         <- "data/rmats/A5SS.MATS.JC.txt"
FASTA_PATH       <- Sys.getenv("FASTA_PATH",
  "/public_data_resources/reference/GRCh38/GRCh38Decoy_no_alt.fa")

OUT_DIR_FIG  <- "outputs/strict_featsel/figures"
OUT_FIG_S7   <- file.path(OUT_DIR_FIG, "figure_s7.pdf")
OUT_SUMMARY  <- "outputs/strict_featsel/figure_s7_summary.rds"
CACHE_DIR_S5 <- "outputs/strict_featsel/figure_s7_cache"

SPLICEAI_BY_CHROM <- Sys.getenv("SPLICEAI_BY_CHROM",
                                 "data/spliceai_ref_scores/by_chrom")

PAL_INC  <- "#D55E00"
PAL_DEC  <- "#0072B2"
PAL_CTRL <- "#888888"
PAL_STEMIII <- "#F4A582"

dir.create(OUT_DIR_FIG,  recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR_S5, recursive = TRUE, showWarnings = FALSE)

# ---- Text size: one size for all text in every panel (except panel tags) ----
# Matches figure2.R/figure3.R. geom_text/annotate sizes are in mm, hence / .pt.
TXT_PT   <- 7
TXT_GEOM <- TXT_PT / ggplot2::.pt

pub_theme <- theme_classic(base_size = TXT_PT) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_blank(),
        strip.text       = element_text(size = TXT_PT, face = "plain"),
        axis.text        = element_text(size = TXT_PT),
        axis.title       = element_text(size = TXT_PT),
        legend.title     = element_text(size = TXT_PT),
        legend.text      = element_text(size = TXT_PT),
        plot.margin      = margin(2, 2, 2, 2))

placeholder_panel <- function(label, msg) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = msg,
             size = TXT_GEOM, colour = "grey40") +
    theme_void() +
    theme(panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.3),
          plot.margin  = margin(2, 2, 2, 2))
}

p_to_stars <- function(p) {
  if (is.na(p))         "ns"
  else if (p <= 0.0001) "****"
  else if (p <= 0.001)  "***"
  else if (p <= 0.01)   "**"
  else if (p <= 0.05)   "*"
  else                  "ns"
}

# ---- Sequence helpers -------------------------------------------------------
revcomp <- function(seq) {
  comp <- chartr("ACGTNacgtn", "TGCANtgcan", seq)
  paste(rev(strsplit(comp, NULL, fixed = TRUE)[[1]]), collapse = "")
}

.fasta_handle_s4 <- new.env(parent = emptyenv())

get_fasta_s4 <- function() {
  if (!is.null(.fasta_handle_s4$f)) return(.fasta_handle_s4$f)
  if (!requireNamespace("Rsamtools", quietly = TRUE)) return(NULL)
  if (!file.exists(FASTA_PATH) || !file.exists(paste0(FASTA_PATH, ".fai"))) return(NULL)
  .fasta_handle_s4$f <- Rsamtools::FaFile(FASTA_PATH)
  .fasta_handle_s4$f
}

fasta_fetch_s4 <- function(chr, start_1, end_1) {
  fa <- get_fasta_s4()
  if (is.null(fa)) return(NA_character_)
  gr <- tryCatch(
    GenomicRanges::GRanges(seqnames = chr,
                           ranges   = IRanges::IRanges(start = start_1, end = end_1)),
    error = function(e) NULL)
  if (is.null(gr)) return(NA_character_)
  seq <- tryCatch(toupper(unname(as.character(Rsamtools::scanFa(fa, gr)))),
                  error = function(e) NA_character_)
  if (length(seq) != 1L || is.na(seq)) return(NA_character_)
  seq
}

extract_5ss_s4 <- function(chr, donor_1, strand) {
  seq <- if (strand == "+")
    fasta_fetch_s4(chr, donor_1 - 2L, donor_1 + 6L)
  else {
    s <- fasta_fetch_s4(chr, donor_1 - 6L, donor_1 + 2L)
    if (!is.na(s)) revcomp(s) else NA_character_
  }
  if (is.na(seq) || nchar(seq) != 9L) NA_character_ else seq
}

# Signature events from the candidate tables (one row per event; long/short
# 5'SS positions are 1-based genomic, direction = +1 if the long form is
# favoured in ReNU).
read_signature_s7 <- function(path, flag) {
  t <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(all(c("event_id", "chr", "strand", "direction", flag,
                  "long_5ss_pos", "short_5ss_pos") %in% names(t)))
  t <- t[t[[flag]], , drop = FALSE]
  if (!nrow(t)) stop("No signature events flagged in ", path)
  t
}
stopifnot("insT candidate table not found"    = file.exists(INST_TABLE),
          "Stem III candidate table not found" = file.exists(STEMIII_TABLE))
ev_insT <- read_signature_s7(INST_TABLE,    "is_insT_Tloop_signature")
ev_siii <- read_signature_s7(STEMIII_TABLE, "is_stemIII_signature")
cat(sprintf("Signature events: insT %d, Stem III %d (%d in both)\n",
            nrow(ev_insT), nrow(ev_siii), sum(ev_insT$event_id %in% ev_siii$event_id)))
SET_LAB <- c(insT = "insT signature", `Stem III` = "Stem III signature")

compute_donor_seqs_s4 <- function(ev, id_prefix) {
  if (nrow(ev) == 0L) return(NULL)
  dir       <- as.integer(ev$direction)
  long_seq  <- mapply(extract_5ss_s4, ev$chr, ev$long_5ss_pos,  ev$strand)
  short_seq <- mapply(extract_5ss_s4, ev$chr, ev$short_5ss_pos, ev$strand)
  data.frame(event_id_short = sprintf("%s_%02d", id_prefix, seq_len(nrow(ev))),
             chr = ev$chr, strand = ev$strand, direction = dir,
             inc_donor_pos_1 = ifelse(dir == 1L, ev$long_5ss_pos, ev$short_5ss_pos),
             dec_donor_pos_1 = ifelse(dir == 1L, ev$short_5ss_pos, ev$long_5ss_pos),
             inc_seq_9mer = unname(ifelse(dir == 1L, long_seq,  short_seq)),
             dec_seq_9mer = unname(ifelse(dir == 1L, short_seq, long_seq)),
             stringsAsFactors = FALSE)
}

# ---- Cache helper -----------------------------------------------------------
# Keyed on the event IDs the result was built for, not on file dates:
# regenerating the candidate tables does not force a rebuild unless the
# signature events themselves change.
build_or_load_cache_s4 <- function(cache_path, key, build_fn, label) {
  key <- sort(unique(key))
  if (file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    if (is.list(cached) && identical(cached$key, key)) {
      cat(sprintf("[cache] %s: hit\n", label)); return(cached$result)
    }
  }
  cat(sprintf("[cache] %s: building...\n", label))
  result <- build_fn()
  saveRDS(list(key = key, result = result), cache_path)
  result
}

# ---- Logo helpers -----------------------------------------------------------
is_clean_9mer_s4 <- function(s) !is.na(s) & nchar(s) == 9L & !grepl("[^ACGT]", s)
pos_labels_s4    <- c("-3","-2","-1","+1","+2","+3","+4","+5","+6")

ic_per_pos_s4 <- function(seqs) {
  if (!length(seqs)) return(rep(NA_real_, 9L))
  m <- do.call(rbind, strsplit(seqs, NULL, fixed = TRUE))
  apply(m, 2L, function(col) {
    p <- table(factor(col, levels = c("A","C","G","T"))) / length(col)
    p <- p[p > 0]; 2 - (-sum(p * log2(p)))
  })
}

make_logo_panel_s4 <- function(seqs_df_in, sig_title) {
  if (is.null(seqs_df_in))
    return(placeholder_panel(sig_title, paste0(sig_title, "\nlogo unavailable")))
  inc_cl <- seqs_df_in$inc_seq_9mer[is_clean_9mer_s4(seqs_df_in$inc_seq_9mer)]
  dec_cl <- seqs_df_in$dec_seq_9mer[is_clean_9mer_s4(seqs_df_in$dec_seq_9mer)]
  cat(sprintf("Panel B %s: clean 9-mers inc=%d dec=%d\n",
              sig_title, length(inc_cl), length(dec_cl)))
  if (requireNamespace("ggseqlogo", quietly = TRUE) &&
      length(inc_cl) > 0L && length(dec_cl) > 0L) {
    p <- tryCatch({
      ggseqlogo::ggseqlogo(list(`Increased usage` = inc_cl,
                                `Decreased usage` = dec_cl),
                           method = "bits", ncol = 2L) +
        scale_x_continuous(breaks = 1:9, labels = pos_labels_s4) +
        coord_cartesian(ylim = c(0, 2)) +
        labs(x = "Position relative to 5'SS", y = "Bits", title = sig_title) +
        pub_theme +
        theme(strip.text = element_text(size = TXT_PT),
              plot.title = element_text(size = TXT_PT, hjust = 0, face = "bold"))
    }, error = function(e) NULL)
    if (!is.null(p)) return(p)
  }
  # Fallback IC bar chart
  bits_df <- data.frame(
    pos   = rep(seq_len(9L), 2L),
    bits  = c(ic_per_pos_s4(inc_cl), ic_per_pos_s4(dec_cl)),
    group = rep(c("Increased usage", "Decreased usage"), each = 9L),
    stringsAsFactors = FALSE)
  bits_df$group <- factor(bits_df$group, levels = c("Increased usage", "Decreased usage"))
  ggplot(bits_df, aes(x = pos, y = bits, fill = group)) +
    geom_col(colour = "grey20", linewidth = 0.2) +
    facet_wrap(~ group, ncol = 2L) +
    scale_x_continuous(breaks = 1:9, labels = pos_labels_s4) +
    scale_fill_manual(values = c(`Increased usage` = PAL_INC,
                                 `Decreased usage` = PAL_DEC),
                      guide = "none") +
    labs(x = "Position relative to 5'SS", y = "Bits", title = sig_title) +
    pub_theme +
    theme(plot.title = element_text(size = TXT_PT, hjust = 0, face = "bold"))
}

# ---- Reference donor set ----------------------------------------------------
# Every distinct 5'SS (long and short donor) of the A5SS events quantified in
# both cohorts (EventType + coord_nostrand join, as go_enrichment_candidates.R).
# Donor = last exonic nt, 1-based: + strand longExonEnd / shortEE; - strand
# longExonStart_0base + 1 / shortES + 1 (same convention as long_5ss_pos /
# short_5ss_pos in the candidate tables).
reference_donor_sites_s7 <- function() {
  gel_ev  <- readRDS(GEL_PSI)$events
  nava_ev <- readRDS(NAVA_PSI)$events
  shared  <- intersect(gel_ev$coord_nostrand[gel_ev$EventType   == "A5SS"],
                       nava_ev$coord_nostrand[nava_ev$EventType == "A5SS"])
  a5  <- read.delim(GEL_A5SS, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(all(c("chr", "strand", "longExonStart_0base", "longExonEnd",
                  "shortES", "shortEE") %in% names(a5)))
  cns <- sub("^([^:]+):[^:]+:", "\\1:", do.call(paste, c(a5[, 4:11], sep = ":")))
  a5  <- a5[cns %in% shared, , drop = FALSE]
  stopifnot("No shared A5SS events matched in GEL A5SS table" = nrow(a5) > 0L)
  plus <- a5$strand == "+"
  d <- unique(data.frame(
    chr    = rep(a5$chr, 2L),
    strand = rep(a5$strand, 2L),
    pos    = c(ifelse(plus, a5$longExonEnd, a5$longExonStart_0base + 1L),
               ifelse(plus, a5$shortEE,     a5$shortES + 1L)),
    stringsAsFactors = FALSE))
  cat(sprintf("Reference: %d shared A5SS events -> %d distinct 5'SS\n",
              length(shared), nrow(d)))
  d
}

# Vectorised 9-mer fetch (-3..+6) for many donors at once.
fetch_donor_9mers_s7 <- function(d) {
  fa <- get_fasta_s4()
  stopifnot("FASTA not available for reference donors" = !is.null(fa))
  plus  <- d$strand == "+"
  gr <- GenomicRanges::GRanges(
    seqnames = d$chr,
    ranges   = IRanges::IRanges(start = ifelse(plus, d$pos - 2L, d$pos - 6L),
                                end   = ifelse(plus, d$pos + 6L, d$pos + 2L)))
  s <- Rsamtools::scanFa(fa, gr)
  s[!plus] <- Biostrings::reverseComplement(s[!plus])
  toupper(as.character(s))
}

make_reference_logo_s7 <- function(seqs, title) {
  cl <- seqs[is_clean_9mer_s4(seqs)]
  cat(sprintf("Panel B reference: clean 9-mers %d of %d\n", length(cl), length(seqs)))
  stopifnot("No clean reference 9-mers" = length(cl) > 0L,
            "ggseqlogo needed for the reference logo" =
              requireNamespace("ggseqlogo", quietly = TRUE))
  ggseqlogo::ggseqlogo(list(`Background` = cl), method = "bits") +
    scale_x_continuous(breaks = 1:9, labels = pos_labels_s4) +
    coord_cartesian(ylim = c(0, 2)) +
    labs(x = "Position relative to 5'SS", y = "Bits", title = title) +
    pub_theme +
    theme(strip.text = element_text(size = TXT_PT),
          plot.title = element_text(size = TXT_PT, hjust = 0, face = "bold"))
}


# ============================================================================
# ---- Panel A helpers: SpliceAI reference donor strengths -------------------
# ============================================================================

# Donor positions for an event set.
# Returns data.frame(event_id, chr, strand, direction, inc_pos, dec_pos).
get_event_positions_s4 <- function(ev) {
  if (is.null(ev) || nrow(ev) == 0L) return(NULL)
  dv <- as.integer(ev$direction)
  data.frame(event_id  = ev$event_id, chr = ev$chr, strand = ev$strand, direction = dv,
             inc_pos   = ifelse(dv == 1L, ev$long_5ss_pos,  ev$short_5ss_pos),
             dec_pos   = ifelse(dv == 1L, ev$short_5ss_pos, ev$long_5ss_pos),
             stringsAsFactors = FALSE)
}

# Find zip file(s) for a given chromosome from the by_chrom directory.
# For split chromosomes (chr4/chr5), returns the top-level part zips
# (chr4_part1, chr4_part2) and excludes sub-split (part1a, part1b).
get_chr_zips_s4 <- function(chr_name, by_chrom_dir) {
  chr_num <- sub("^chr", "", chr_name)
  direct  <- file.path(by_chrom_dir,
                       sprintf("MANE_44_spliceAI_chr%s.zip", chr_num))
  if (file.exists(direct)) return(direct)
  # Split chromosomes: prefer partN over partNa/partNb (no trailing letter)
  parts <- sort(list.files(by_chrom_dir,
    pattern = sprintf("^MANE_44_spliceAI_chr%s_part[0-9]+\\.zip$", chr_num),
    full.names = TRUE))
  if (length(parts) > 0L) return(parts)
  character(0L)
}

# Find donor_prob at each (chr, pos) in target_df (chr_str e.g. "chr12",
# pos_int integer). Streams every file in the chromosome's zip(s) through
# unzip | gzip | awk, keeping only target positions (one pass, no R
# parsing). Returns named numeric vector "chr_str:pos_int" -> donor_prob.
# Each chromosome's result is cached as soon as it is scanned
# (<cache_dir>/spliceai_<chr>.rds, keyed on the positions asked for), so a
# rerun or a failure later on never repeats a finished chromosome.
# Stops, naming the chromosome, if a scan fails.
build_spliceai_pos_lookup_s4 <- function(target_df, by_chrom_dir, cache_dir) {
  missing_tools <- c("unzip", "gzip", "awk")[!nzchar(Sys.which(c("unzip", "gzip", "awk")))]
  if (length(missing_tools))
    stop("SpliceAI lookup needs command-line tools not found: ", paste(missing_tools, collapse = ", "))
  ud     <- unique(target_df[c("chr_str","pos_int")])
  keys   <- paste(ud$chr_str, ud$pos_int, sep = ":")
  result <- setNames(rep(NA_real_, length(keys)), keys)
  for (chr_name in unique(ud$chr_str)) {
    zips <- get_chr_zips_s4(chr_name, by_chrom_dir)
    if (length(zips) == 0L) { cat(sprintf("  SpliceAI: no zip for %s\n", chr_name)); next }
    t_pos <- ud$pos_int[ud$chr_str == chr_name]
    chr_cache <- file.path(cache_dir, sprintf("spliceai_%s.rds", chr_name))
    if (file.exists(chr_cache)) {
      cached <- readRDS(chr_cache)
      if (identical(cached$pos, sort(t_pos))) {
        result[names(cached$prob)] <- cached$prob
        cat(sprintf("  SpliceAI %s: cached\n", chr_name))
        next
      }
    }
    tf    <- tempfile(fileext = ".txt")
    writeLines(as.character(t_pos), tf)
    # columns: chr, pos, ref_nt, acceptor_prob, donor_prob; first hit per pos kept
    cmd <- sprintf(
      "for z in %s; do unzip -p \"$z\"; done | gzip -dcf | awk -F'\\t' 'NR==FNR{w[$1]=1;next} ($2 in w) && !($2 in seen){seen[$2]=1; print $2\"\\t\"$5}' %s -",
      paste(shQuote(zips), collapse = " "), shQuote(tf))
    out <- withCallingHandlers(system(cmd, intern = TRUE),
                               warning = function(w) stop("SpliceAI scan failed for ", chr_name,
                                                          ": ", conditionMessage(w)))
    unlink(tf)
    if (length(out)) {
      f <- do.call(rbind, strsplit(out, "\t", fixed = TRUE))
      result[paste(chr_name, f[, 1], sep = ":")] <- as.numeric(f[, 2])
    }
    chr_keys <- paste(chr_name, t_pos, sep = ":")
    saveRDS(list(pos = sort(t_pos), prob = result[chr_keys]), chr_cache)
    cat(sprintf("  SpliceAI %s: %d/%d positions found\n",
                chr_name, sum(!is.na(result[chr_keys])), length(t_pos)))
  }
  result
}

# ============================================================================
# ---- Panel A: SpliceAI reference donor strengths ---------------------------
# Two groups: insT and Stem III signature events.
# For each event: donor_prob at decreased 5'SS (left) and increased 5'SS (right).
# ============================================================================
fig_s4_panelA <- placeholder_panel("A", "SpliceAI donor strengths\nloading...")
panel_a_wide  <- NULL   # per-event wide table: group, event_id, inc_prob, dec_prob

if (dir.exists(SPLICEAI_BY_CHROM)) {
  tryCatch({
    SPLICEAI_CACHE_A <- file.path(CACHE_DIR_S5, "spliceai_panel_a_signatures.rds")
    panel_a_wide <- build_or_load_cache_s4(SPLICEAI_CACHE_A,
      key = c(paste0("insT:", ev_insT$event_id), paste0("stemIII:", ev_siii$event_id)),
      label = "panel A SpliceAI (scanning zip files)", build_fn = function() {
      pos_inst <- get_event_positions_s4(ev_insT)
      pos_siii <- get_event_positions_s4(ev_siii)

      # Bulk position lookup across both groups
      mk_tgt <- function(pd) {
        if (is.null(pd)) return(NULL)
        data.frame(chr_str = pd$chr,
                   pos_int = c(pd$inc_pos, pd$dec_pos),
                   stringsAsFactors = FALSE)
      }
      all_tgt <- do.call(rbind, list(mk_tgt(pos_inst), mk_tgt(pos_siii)))
      all_tgt <- all_tgt[!is.na(all_tgt$pos_int), ]
      lkp     <- build_spliceai_pos_lookup_s4(all_tgt, SPLICEAI_BY_CHROM, CACHE_DIR_S5)

      mk_wide <- function(pd, grp) {
        if (is.null(pd) || nrow(pd) == 0L) return(NULL)
        data.frame(
          group    = grp,
          event_id = pd$event_id,
          inc_prob = lkp[paste(pd$chr, pd$inc_pos, sep = ":")],
          dec_prob = lkp[paste(pd$chr, pd$dec_pos, sep = ":")],
          stringsAsFactors = FALSE
        )
      }
      rbind(mk_wide(pos_inst, "insT"), mk_wide(pos_siii, "Stem III"))
    })

    if (!is.null(panel_a_wide) && nrow(panel_a_wide) > 0L) {
      sig_levels <- c("insT", "Stem III")
      sig_levels <- sig_levels[sig_levels %in% panel_a_wide$group]
      panel_a_wide$group <- factor(panel_a_wide$group, levels = sig_levels)

      # Long format: x = donor type (Decreased / Increased), fill = signature group
      plot_long <- rbind(
        data.frame(sig_group  = panel_a_wide$group,
                   event_id   = panel_a_wide$event_id,
                   donor_type = "Decreased 5'SS",
                   prob       = panel_a_wide$dec_prob,
                   stringsAsFactors = FALSE),
        data.frame(sig_group  = panel_a_wide$group,
                   event_id   = panel_a_wide$event_id,
                   donor_type = "Increased 5'SS",
                   prob       = panel_a_wide$inc_prob,
                   stringsAsFactors = FALSE)
      )
      plot_long <- plot_long[!is.na(plot_long$prob), ]
      plot_long$donor_type <- factor(plot_long$donor_type,
                                     levels = c("Decreased 5'SS", "Increased 5'SS"))
      plot_long$sig_group  <- factor(plot_long$sig_group, levels = sig_levels)

      pal_pa <- c("insT" = PAL_INC, "Stem III" = PAL_STEMIII)

      # Paired Wilcoxon signed-rank test per signature: increased- vs
      # decreased-usage 5'SS of the same event (events with both scores).
      fmt_p <- function(p) if (p < 0.001) sprintf("P = %.1e", p) else sprintf("P = %.2g", p)
      panel_a_tests <- do.call(rbind, lapply(sig_levels, function(g) {
        w  <- panel_a_wide[panel_a_wide$group == g &
                           !is.na(panel_a_wide$inc_prob) & !is.na(panel_a_wide$dec_prob), ]
        wt <- suppressWarnings(wilcox.test(w$inc_prob, w$dec_prob, paired = TRUE))
        data.frame(sig_group = g, n = nrow(w),
                   median_inc = median(w$inc_prob), median_dec = median(w$dec_prob),
                   p = wt$p.value, stringsAsFactors = FALSE)
      }))
      cat("Panel A paired Wilcoxon (increased vs decreased 5'SS):\n")
      print(panel_a_tests, row.names = FALSE)

      # Lines: decreased box -> increased box of the same signature. Dodge
      # offsets for 2 groups at dodge.width 0.7 are -/+ 0.175; lines stacked.
      off <- setNames(c(-0.175, 0.175), c("insT", "Stem III"))[sig_levels]
      br  <- data.frame(sig_group = factor(sig_levels, levels = sig_levels),
                        x0 = 1 + off, x1 = 2 + off,
                        y  = 1.03 + 0.08 * (seq_along(sig_levels) - 1),
                        label = vapply(panel_a_tests$p, fmt_p, character(1)))

      fig_s4_panelA <- ggplot(plot_long,
                               aes(x = donor_type, y = prob, fill = sig_group)) +
        geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.35, alpha = 0.7,
                     position = position_dodge(0.7)) +
        geom_jitter(aes(colour = sig_group),
                    position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.7),
                    size = 1.0, alpha = 0.7, show.legend = FALSE) +
        # Plain grey line + P above, as figure2.R (Figure 2D).
        geom_segment(data = br, aes(x = x0, xend = x1, y = y, yend = y),
                     colour = "grey30", linewidth = 0.35, inherit.aes = FALSE) +
        geom_text(data = br, aes(x = (x0 + x1) / 2, y = y + 0.012, label = label),
                  vjust = 0, size = TXT_GEOM, colour = "grey20", inherit.aes = FALSE) +
        scale_fill_manual(values = pal_pa, labels = SET_LAB, name = NULL) +
        scale_colour_manual(values = pal_pa, guide = "none") +
        scale_y_continuous(limits = c(0, 1.17),
                           breaks = c(0, 0.25, 0.5, 0.75, 1),
                           name = "Raw SpliceAI score") +
        labs(x = NULL) +
        pub_theme +
        theme(legend.position   = "top",
              legend.key.size   = unit(3, "mm"),
              legend.text       = element_text(size = TXT_PT),
              legend.margin     = margin(0, 0, 0, 0),
              legend.box.margin = margin(-4, 0, -4, 0),
              axis.text.x       = element_text(size = TXT_PT))

      n_inst <- sum(panel_a_wide$group == "insT")
      n_siii <- sum(panel_a_wide$group == "Stem III")
      cat(sprintf("Panel A: insT signature n=%d, Stem III signature n=%d\n", n_inst, n_siii))
    }
  }, error = function(e) stop("Panel A (SpliceAI) failed: ", conditionMessage(e), call. = FALSE))
}

# ============================================================================
# ---- Panel B: 5'SS sequence logos ------------------------------------------
# Sequence logos for the insT and Stem III signature events (2 rows).
# ============================================================================
fig_s4_panelB <- patchwork::plot_spacer()

if (file.exists(FASTA_PATH) &&
    file.exists(paste0(FASTA_PATH, ".fai"))) {
  seqs_insT_s4 <- tryCatch(
    build_or_load_cache_s4(
      file.path(CACHE_DIR_S5, "donor_seqs_insT_signature.rds"),
      key      = ev_insT$event_id,
      build_fn = function() compute_donor_seqs_s4(ev_insT, "insT"),
      label    = "panel B insT seqs"),
    error = function(e) { cat("Panel B insT:", conditionMessage(e), "\n"); NULL })

  seqs_sIII_s4 <- tryCatch(
    build_or_load_cache_s4(
      file.path(CACHE_DIR_S5, "donor_seqs_stemIII_signature.rds"),
      key      = ev_siii$event_id,
      build_fn = function() compute_donor_seqs_s4(ev_siii, "stemIII"),
      label    = "panel B stemIII seqs"),
    error = function(e) { cat("Panel B stemIII:", conditionMessage(e), "\n"); NULL })

  logo_insT_s4    <- make_logo_panel_s4(seqs_insT_s4,
                                        sprintf("insT signature (n = %d)", nrow(ev_insT)))
  logo_stemIII_s4 <- make_logo_panel_s4(seqs_sIII_s4,
                                        sprintf("Stem III signature (n = %d)", nrow(ev_siii)))

  stopifnot("Reference inputs missing" = all(file.exists(c(GEL_PSI, NAVA_PSI, GEL_A5SS))))
  ref_sites <- reference_donor_sites_s7()
  seqs_ref  <- build_or_load_cache_s4(
    file.path(CACHE_DIR_S5, "donor_seqs_reference.rds"),
    key      = paste(ref_sites$chr, ref_sites$strand, ref_sites$pos, sep = ":"),
    build_fn = function() fetch_donor_9mers_s7(ref_sites),
    label    = "panel B reference seqs")
  logo_ref_s7 <- make_reference_logo_s7(seqs_ref,
    sprintf("Unique 5'SS quantified in both cohorts (n = %s)",
            format(sum(is_clean_9mer_s4(seqs_ref)), big.mark = ",")))

  # Reference on top, centred and one logo wide; signature rows unchanged below.
  ref_row <- patchwork::plot_spacer() + logo_ref_s7 + patchwork::plot_spacer() +
    patchwork::plot_layout(widths = c(1, 2, 1))
  fig_s4_panelB <- patchwork::wrap_elements(
    full = ref_row / logo_insT_s4 / logo_stemIII_s4)
} else {
  stop("Panel B needs the genome FASTA + .fai: ", FASTA_PATH)
}

# ============================================================================
# ---- Combine into Figure S5 PDF --------------------------------------------
# Two-panel layout: A (SpliceAI boxplots) | B (5'SS logos).
# ============================================================================
mm_to_in <- function(mm) mm / 25.4

fig_s4_combined <- (fig_s4_panelA + labs(tag = "A")) |
                   (fig_s4_panelB + labs(tag = "B"))
fig_s4_combined <- fig_s4_combined + plot_layout(widths = c(0.35, 0.65))

pdf(OUT_FIG_S7, width = mm_to_in(170), height = mm_to_in(130))
print(fig_s4_combined & theme(plot.tag = element_text(size = 14, face = "bold"),
                              plot.tag.position = "topleft"))
dev.off()
cat(sprintf("Figure S7 saved to: %s\n", OUT_FIG_S7))

# ---- Summary RDS (airlock-safe) --------------------------------------------
clean_inc_insT  <- if (!is.null(seqs_insT_s4))
  seqs_insT_s4$inc_seq_9mer[is_clean_9mer_s4(seqs_insT_s4$inc_seq_9mer)] else character(0L)
clean_dec_insT  <- if (!is.null(seqs_insT_s4))
  seqs_insT_s4$dec_seq_9mer[is_clean_9mer_s4(seqs_insT_s4$dec_seq_9mer)] else character(0L)
clean_inc_sIII  <- if (!is.null(seqs_sIII_s4))
  seqs_sIII_s4$inc_seq_9mer[is_clean_9mer_s4(seqs_sIII_s4$inc_seq_9mer)] else character(0L)
clean_dec_sIII  <- if (!is.null(seqs_sIII_s4))
  seqs_sIII_s4$dec_seq_9mer[is_clean_9mer_s4(seqs_sIII_s4$dec_seq_9mer)] else character(0L)

summary_out <- list(
  # Panel A: SpliceAI counts per group
  panel_a_n_insT_only = if (!is.null(panel_a_wide))
    sum(!is.na(panel_a_wide$inc_prob) & !is.na(panel_a_wide$dec_prob) &
        panel_a_wide$group == "insT") else 0L,
  panel_a_n_stemIII   = if (!is.null(panel_a_wide))
    sum(!is.na(panel_a_wide$inc_prob) & !is.na(panel_a_wide$dec_prob) &
        panel_a_wide$group == "Stem III") else 0L,
  # Panel B: logo 9-mer counts
  panel_b_n_clean_inc_insT    = length(clean_inc_insT),
  panel_b_n_clean_dec_insT    = length(clean_dec_insT),
  panel_b_n_clean_inc_stemIII = length(clean_inc_sIII),
  panel_b_n_clean_dec_stemIII = length(clean_dec_sIII),
  panel_b_n_reference_5ss     = sum(is_clean_9mer_s4(seqs_ref)),
  panel_a_wilcoxon            = if (exists("panel_a_tests")) panel_a_tests else NULL)
saveRDS(summary_out, OUT_SUMMARY)
cat(sprintf("Summary saved to: %s\n", OUT_SUMMARY))

cat("\n=== Done. Figure S5 ===\n")
cat(sprintf("Panel A: insT n=%d, Stem III n=%d events with SpliceAI scores\n",
            summary_out$panel_a_n_insT_only, summary_out$panel_a_n_stemIII))
cat(sprintf("Panel B logos: insT inc=%d dec=%d; stemIII inc=%d dec=%d clean 9-mers\n",
            summary_out$panel_b_n_clean_inc_insT, summary_out$panel_b_n_clean_dec_insT,
            summary_out$panel_b_n_clean_inc_stemIII, summary_out$panel_b_n_clean_dec_stemIII))
cat("\nNOTE: GEL-derived figure stays in workspace unless airlocked.\n")
