#!/usr/bin/env Rscript
# =============================================================================
# figure_s4_flowchart.R
# Local, fast-iteration draft of Supplementary Figure S2 (RNU4-2 splicing
# biomarker manuscript). NOT the airlocked source of truth -- counts are
# hardcoded here (verified against a confirmed GEL Desktop run of
# scripts/gel/figure_s4.R, both chosen_lambda_label == "lambda.1se") so the
# layout/style can be iterated on locally without a GEL round trip. Figure
# S2 itself is being built manually in Illustrator -- this just gets the
# layout and numbers right first.
#
# Plain vertical flowchart (replaces an earlier proportional-sankey draft,
# abandoned -- ribbon widths spanning 5+ orders of magnitude made every node
# past "FDR<0.05" illegible, and there's no per-event transition data to
# honestly justify drawing overlap as flowing ribbons anyway). Every box is
# the same size; counts are annotated, not encoded in box size or ribbon
# width.
#
#   Shared trunk (top, single column):
#     Quantified in either cohort -> Quantified in both cohorts
#   Split (same filtering logic, two independent genotype-specific case
#   sets; every branch step uses that signature's training samples only,
#   held-out samples touch none -- see scripts/gel/figure_s4.R header):
#     n.64_65insT Signature Development     |  Stem III Signature Development
#     A5SS differentially spliced (FDR<0.05)|  (same)
#     Concordant direction                  |  Concordant direction
#     Depth >= 10                           |  Depth >= 10
#     Best event per gene                   |  Best event per gene
#     LASSO-selected sites                  |  LASSO-selected sites
#
# Output:
#   outputs/strict_featsel/figures/figure_s4_flowchart.pdf / .png
#
# Run: Rscript scripts/figure_s4_flowchart.R
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

OUT_DIR <- "outputs/strict_featsel/figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Verified counts (GEL Desktop run, both lambda.1se) --------------------
# "Quantified in either cohort" = 1,403,466 (n_gel_only + n_nava_only +
# n_shared -- the true union). scripts/gel/figure_s4.R previously used
# fig1$n_unique_combined for this, which is actually n_gel_only + n_nava_only
# ONLY (built in figure1.R for a different, cohort-exclusive-events
# calculation) -- that bug gave 1,154,036 and has been fixed in figure_s4.R.
TRUNK_LABS <- c("Quantified in\neither cohort", "Quantified in\nboth cohorts")
TRUNK_N    <- c(1403466, 249430)

BRANCH_LABS <- c("A5SS differentially\nspliced in both\ncohorts (FDR < 0.05)",
                 "Concordant\ndirection", "Depth ≥ 10", "Best event\nper gene",
                 "LASSO-selected\nsites")
INST_HEADER <- "n.64_65insT\nSignature Development"
STEM_HEADER <- "Stem III\nSignature Development"
# insT: verified GEL Desktop run of scripts/gel/figure_s4.R, 2026-11-05.
# Stem III (same 6 held-out controls as insT): verified GEL Desktop run of
# scripts/gel/figure_s4.R, 2026-11-30.
INST_N <- c(92, 85, 77, 71, 11)
STEM_N <- c(68, 40, 33, 30, 6)

# Training samples (every selection step) and held-out samples, combined
# across cohorts. insT: train GEL 7+30, Nava 7+18; held out GEL 2+3,
# Nava 3+3. Stem III: train GEL 2+30, Nava 3+18; held out GEL 0+3, Nava 1+3.
INST_SAMPLE_TXT <- "Training: 14 cases, 48 controls\nHeld out: 5 cases, 6 controls"
STEM_SAMPLE_TXT <- "Training: 5 cases, 48 controls\nHeld out: 1 case, 6 controls"

fmt_n_compact <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

PAL_TRUNK <- "#7B94AD"   # lighter slate blue -- one colour for the whole shared funnel
PAL_INST  <- "#D55E00"   # matches figure2.R PAL_TLOOP
PAL_STEM  <- "#F4A582"   # matches figure2.R PAL_STEM3
TXT_LIGHT <- "black"
TXT_DARK  <- "black"

# =============================================================================
# Layout: 8 stacked levels (2 trunk + header + 5 branch steps), trunk
# centered at x = 0, branches at x = +-BRANCH_OFFSET below the split.
# =============================================================================
box_w <- 2.25; box_h <- 1.2; pitch <- 1.45
BRANCH_OFFSET <- 2.5
EXTRA_SPLIT_GAP <- 0.3   # small visual gap marking the split point

N_TRUNK  <- length(TRUNK_N)
n_levels <- N_TRUNK + 1L + length(BRANCH_LABS)
level_y  <- function(level) {
  y <- (n_levels - 1L - level) * pitch   # level 0 = top
  ifelse(level >= N_TRUNK, y - EXTRA_SPLIT_GAP, y)
}

trunk_df <- tibble(
  level = seq_len(N_TRUNK) - 1L, x = 0, y = sapply(seq_len(N_TRUNK) - 1L, level_y),
  label = TRUNK_LABS, n = TRUNK_N, fill = PAL_TRUNK, text_col = TXT_LIGHT
)

branch_levels <- N_TRUNK:(n_levels - 1L)
n_steps <- length(BRANCH_LABS)
inst_df <- tibble(
  level = branch_levels, x = -BRANCH_OFFSET, y = sapply(branch_levels, level_y),
  label = c(INST_HEADER, BRANCH_LABS), n = c(NA, INST_N),
  n_label_override = c(INST_SAMPLE_TXT, rep(NA, n_steps)),
  fill = PAL_INST, text_col = TXT_LIGHT
)
stem_df <- tibble(
  level = branch_levels, x = BRANCH_OFFSET, y = sapply(branch_levels, level_y),
  label = c(STEM_HEADER, BRANCH_LABS), n = c(NA, STEM_N),
  n_label_override = c(STEM_SAMPLE_TXT, rep(NA, n_steps)),
  fill = PAL_STEM, text_col = TXT_DARK
)
trunk_df <- trunk_df %>% mutate(n_label_override = NA_character_)

boxes <- bind_rows(trunk_df, inst_df, stem_df) %>%
  mutate(xmin = x - box_w / 2, xmax = x + box_w / 2,
         ymin = y - box_h / 2, ymax = y + box_h / 2,
         is_header = level == N_TRUNK,
         n_label = ifelse(!is.na(n_label_override), n_label_override,
                    ifelse(is.na(n), NA_character_, sprintf("n = %s", fmt_n_compact(n)))),
         title_y  = y + ifelse(is_header, 0.3, ifelse(is.na(n_label), 0, 0.16)),
         nlabel_y = ifelse(is_header, y - 0.32, ymin + 0.2))

# ---- Straight vertical arrows within a column -------------------------------
vert_arrows <- bind_rows(
  boxes %>% filter(x == 0)              %>% arrange(level) %>%
    mutate(xend = x, yend = lead(y)) %>% filter(!is.na(yend)),
  boxes %>% filter(x == -BRANCH_OFFSET) %>% arrange(level) %>%
    mutate(xend = x, yend = lead(y)) %>% filter(!is.na(yend)),
  boxes %>% filter(x == BRANCH_OFFSET)  %>% arrange(level) %>%
    mutate(xend = x, yend = lead(y)) %>% filter(!is.na(yend))
) %>%
  transmute(x, xend, y = y - box_h / 2, yend = yend + box_h / 2)

# ---- Diagonal split arrows: last trunk box -> each branch header ----------
concordant <- boxes %>% filter(level == N_TRUNK - 1L)
split_arrows <- bind_rows(
  tibble(x = concordant$x, y = concordant$y - box_h / 2,
         xend = -BRANCH_OFFSET, yend = level_y(N_TRUNK) + box_h / 2),
  tibble(x = concordant$x, y = concordant$y - box_h / 2,
         xend =  BRANCH_OFFSET, yend = level_y(N_TRUNK) + box_h / 2)
)

# =============================================================================
# Plot
# =============================================================================
p <- ggplot() +
  geom_segment(data = vert_arrows, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
               linewidth = 0.4, color = "grey35") +
  geom_segment(data = split_arrows, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.09, "cm"), type = "closed"),
               linewidth = 0.4, color = "grey35") +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
            color = NA) +
  geom_text(data = boxes, aes(x = x, y = title_y, label = label, color = text_col),
            size = 3.0, lineheight = 0.92, fontface = "plain") +
  geom_text(data = boxes %>% filter(!is.na(n_label)),
            aes(x = x, y = nlabel_y, label = n_label, color = text_col),
            size = 3.0, fontface = "plain", lineheight = 0.92) +
  scale_fill_identity() +
  scale_color_identity() +
  coord_cartesian(xlim = c(-BRANCH_OFFSET - box_w / 2 - 0.2, BRANCH_OFFSET + box_w / 2 + 0.2),
                  ylim = c(min(boxes$ymin) - 0.2, max(boxes$ymax) + 0.2),
                  clip = "off") +
  theme_void(base_size = 9) +
  theme(plot.margin = margin(6, 6, 6, 6))

mm_to_in <- function(mm) mm / 25.4

fig_w_mm <- 170
fig_h_mm <- 165   # tightened pitch/EXTRA_SPLIT_GAP above shrank the layout;
                  # this is the smallest height that still keeps every box's
                  # text clear of its neighbours (checked by eye, print is
                  # not aspect-matched to data units -- box_h is print-only).

ggsave(file.path(OUT_DIR, "figure_s4_flowchart.pdf"), p,
       width = mm_to_in(fig_w_mm), height = mm_to_in(fig_h_mm), units = "in")
ggsave(file.path(OUT_DIR, "figure_s4_flowchart.png"), p,
       width = mm_to_in(fig_w_mm), height = mm_to_in(fig_h_mm), units = "in", dpi = 300)

cat("Wrote", file.path(OUT_DIR, "figure_s4_flowchart.pdf / .png"), "\n")
