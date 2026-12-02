# RNU4-2 Splicing Biomarker

Analysis pipeline for a cross-tissue splicing signature for RNU4-2-related
neurodevelopmental syndrome (ReNU syndrome). Each signature is a LASSO
case-vs-control classifier, P(case), over a small set of alternative 5′ splice
site (A5SS) events quantified with rMATS.

The signatures can be applied to new rMATS output with the companion
command-line tool
[`renu-score`](https://github.com/Computational-Rare-Disease-Genomics-WHG/renu_splicing_signature),
which bundles the event coordinates, directions and weights of both signatures.

## Datasets

| Dataset | Tissue | Samples | Purpose |
|---------|--------|---------|---------|
| GEL whole blood | Whole blood | 11 ReNU cases + 33 matched controls; 5,976 unmatched controls | Signature development; specificity in unmatched controls |
| Nava et al. lymphocytes | Stimulated lymphocyte culture | 19 cases + 21 controls | Co-development cohort (joint fitting with GEL) |
| iPSC neurons | iPSC-derived neurons | 24 (3 KOLF + 3 ReNU lines × 4 differentiation stages) | Application across neuronal differentiation |
| UDN fibroblasts | Primary dermal fibroblasts | 2 n.64_65insT + 13 controls | Application in a second non-blood tissue |

## Structure

```
scripts/                        Local (non-GEL) scripts: iPSC and fibroblast
                                 scoring, iPSC/fibroblast figures, supplementary
                                 tables -- see scripts/README.md
  gel/                          GEL Research Environment scripts (run on GEL only)
                                 -- see scripts/gel/README.md

03-analysis/                    rMATS run configs (iPSC)

data/                           Local data (gitignored)
outputs/                        Analysis outputs (gitignored)
```

## Splicing signatures

Two genotype-restricted signatures are fitted with strict feature selection:
every selection step (rMATS significance, direction concordance across the GEL
and Nava cohorts, depth and missingness filters, per-gene event choice, control
centring and the LASSO itself) uses training samples only, and held-out samples
are scored only at the end. LASSO settings: `cv.glmnet`, alpha = 1,
non-negative coefficients, case-leave-one-out folds, λ1se.

- **T-loop (n.64_65insT), 11 events** -- fitted on n.64_65insT training cases
  versus training controls from both cohorts; held-out n.64_65insT cases and
  controls from both cohorts are used for evaluation.
- **Stem III, 6 events** -- fitted on individuals with Stem III variants
  (HGVS n.75-79) versus training controls; one Nava Stem III individual and
  the same six held-out controls as the T-loop signature (three per cohort)
  are used for evaluation.

Each signature produces a single score:
```
P(case) = sigmoid(intercept + Σ_j  β_j · direction_j · (bb_logit_PSI_sample,j − mean bb_logit_PSI_controls,j))
```
where bb_logit_PSI = logit((IJC + 0.5) / (IJC + SJC + 1)) and the control means
are computed from the cohort's own controls.

## Pipeline dependencies

**Alignment:** nf-core/rnaseq 3.22.2 (STAR + Salmon), run via Seqera Platform

**Splicing:** rMATS-turbo v4.3.0 (`--libType fr-firststrand`, `--anchorLength 1`,
`--novelSS`)

**R packages:** tidyverse, glmnet, patchwork, ggsci, ggrepel, pheatmap,
RColorBrewer, UpSetR, rtracklayer, DESeq2, clusterProfiler

**GEL workspace** (`scripts/gel/`, never run locally): pixi environment
(`pixi.toml`, workspace root).

