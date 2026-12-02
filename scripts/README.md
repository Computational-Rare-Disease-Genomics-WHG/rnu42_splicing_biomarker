# scripts/ — local (non-GEL) scripts

Everything here runs locally (not on the GEL research workspace -- see
`scripts/gel/README.md` for that side). Flat folder by design; this file
groups scripts by role and notes what has to run before what. Run from
project root.

Signature and candidate-table inputs are airlock exports from GEL, downloaded
into `data/splicing_signature/strict_featsel_export/`:
`documents_20261105/` (T-loop signature and candidate table) and
`documents_20261202/` (Stem III signature and both candidate tables).

## 1. Signature scoring

- **`score_ipsc_against_insT_signature.R`** — applies the 11-event T-loop
  (n.64_65insT) signature to the iPSC rMATS output
  (`data/splicing/div{1,5,9,14}/A5SS.MATS.JC.txt`), centring on the KOLF
  samples of each stage → `outputs/strict_featsel/ipsc_insT_signature_scores.rds`.
- **`score_ipsc_against_stemIII_signature.R`** — same, for the 6-event Stem III
  signature → `outputs/strict_featsel/ipsc_stemIII_signature_scores.rds`. The
  iPSC ReNU lines carry n.64_65insT, so this is a specificity check.

## 2. Paper figures and tables

- **`export_table_s4_ipsc.R`** — joins the T-loop candidate table against the
  per-DIV iPSC rMATS: per event and DIV, quantified flag, FDR/PValue and
  Δlogit-PSI (ReNU − KOLF) → `outputs/strict_featsel/table1_ipsc_annotated.csv`
  (read by `figure4.R` and `figure_s8.R`), plus the long-format iPSC table
  with novel/annotated splice-site classification (GENCODE v49) →
  `outputs/strict_featsel/table_s4_ipsc.csv`. Rerun if the candidate table or
  iPSC rMATS data change.
- **`figure4.R`** — Figure 4: the concordant T-loop candidate events in iPSC
  neuronal differentiation. A: hypergeometric enrichment of FDR < 0.05 events
  per DIV against A5SS events quantified in GEL whole blood, Nava lymphocytes
  and that DIV. B: candidate-event Δlogit-PSI, blood versus iPSC, per DIV.
  C: the same for the 11 signature events. D: T-loop P(case) by cell line and
  DIV. Needs `table1_ipsc_annotated.csv`, `ipsc_insT_signature_scores.rds`,
  the GEL and Nava rMATS summary tables and the per-DIV iPSC rMATS tables.
- **`figure_s8.R`** — Supplementary Figure S10. A: genome-wide FDR < 0.05 iPSC
  events by rMATS type (shared concordant / discordant / single DIV). B: per-type
  Fisher OR for the shared concordant fraction. C: the 6 Stem III signature
  events, blood versus iPSC Δlogit-PSI per DIV. D: Stem III P(case) by cell
  line and DIV. Also writes `outputs/strict_featsel/table1_missingness_summary.csv`.
  Needs `table1_ipsc_annotated.csv`, `ipsc_stemIII_signature_scores.rds`, the
  Stem III candidate table and the GENCODE v49 GTF under `data/reference/`.
- **`figure_s9.R`** — Supplementary Figure S11: both signatures in UDN
  fibroblasts. A/C: signature-event Δlogit-PSI, blood versus fibroblasts
  (filled = fibroblast FDR < 0.05). B/D: P(case) computed in the script from
  each signature export (same formula as the public `renu-score` tool), on
  `data/udn_fibs/A5SS.MATS.JC.txt` (group 1 = 2 n.64_65insT, group 2 = 13
  controls).
- **`figure_s1.R`** — Supplementary Figure S1: iPSC cell-identity marker
  expression, log2(TPM+1) by cell line and DIV. Needs
  `data/gene_expression/gene_tpm_long.rds` only.
- **`figure_s2.R`** — Supplementary Figure S2: iPSC RNA-seq QC (MultiQC
  metrics, DESeq2 PCA). Needs `data/qc/general_stats_table.tsv` and
  `data/qc/star_salmon_deseq2_pca-plot.tsv` only.
- **`figure_s4_flowchart.R`** — Supplementary Figure S5: flowchart of the
  T-loop and Stem III candidate-event filtering. Counts come from
  `scripts/gel/figure_s4.R`.
- **`export_supplementary_tables_xlsx.R`** — builds Tables S1-S5 (T-loop and
  Stem III candidate events and signatures; iPSC table) from the airlock exports
  and `table_s4_ipsc.csv`, checks that each signature table matches its
  candidate table's signature flags, and writes one CSV per table plus
  `outputs/strict_featsel/supplementary_tables/supplementary_tables.xlsx`.

## 3. Comparison with published event lists

- **`compare_105_vs_chen_and_nava.R`** — compares the 105 A5SS events
  significant in both cohorts when every case is compared with every control
  (the submitted Table S1; reproduced on GEL by `scripts/gel/export_a5ss_candidate_full_table.R all`)
  with the RNU4-2-associated splicing events reported by Chen et al. (FRASER)
  and Nava et al. (rMATS), matching by exact coordinates.

## `gel/` subfolder

Everything under `scripts/gel/` runs on the GEL research workspace only —
see `scripts/gel/README.md`.
