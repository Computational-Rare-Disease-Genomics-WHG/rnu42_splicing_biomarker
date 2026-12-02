# scripts/gel/ — GEL research workspace scripts

Everything here runs on the GEL research workspace only (never locally — see
project CLAUDE.md). Flat folder by design; this file groups scripts by role
and notes what has to run before what. Run from workspace root. R scripts run
on the Desktop with `pixi run Rscript ...`; the `.sh` workers are submitted to
the HPC with `bsub` (pixi is not available on the HPC nodes).

## 1. rMATS batch orchestration (whole-blood control cohort)

Run in this order:

1. **`get_control_manifest.py`** (wrapper: `run_get_control_manifest.sh`) —
   builds `data/control_manifest.csv` (+ `data/qcfail_manifest.csv` in
   `--mode fail`). Must run before batch submission — `submit_rmats_batched.sh`
   derives its BAM list from this manifest.
2. **`submit_rmats_batched.sh`** — submits rMATS prep+post as batched LSF jobs
   (100 BAMs/batch). Internally drives:
   - `rmats_prep_array.sh` (one job per BAM array index — never submit directly)
   - `rmats_post.sh` (merges prep outputs per batch — never submit directly)

**Exception-handling scripts** (only needed if a batch fails):
- `cleanup_dup_rmats_prep.sh` — removes duplicate `.rmats`/read_outcomes files
  in a prep tmp dir after a rerun.
- `rerun_failed_qcfail_batches.sh` — identifies and resubmits failed prep
  indices for QC-fail continuation batches.
- `resubmit_post_rerun_batches.sh` — resubmits rMATS post after prep dedup.

## 2. Data processing (PSI matrices, salmon quant, genotypes)

- **`build_psi_matrix.R`** — builds `outputs/psi_matrix.rds` from the GEL
  11-case + 33-control rMATS run. Foundational input to the signature and
  figure scripts.
- **`build_nava_psi_matrix.R`** — same for Nava → `outputs/nava_psi_matrix.rds`.
- **`make_sample_genotype.R`** — builds `data/sample_genotype.csv` (sample_id
  → HGVS) by matching the rMATS `b1` BAM order to participant genotype info.
- **`build_salmon_quant_paths.sh`** — builds `data/salmon_quant_paths.csv`
  (platekey → salmon quant path) for the 44-sample dev cohort; used by the TPM
  panels of the figure scripts.

## 3. Signature creation (strict feature selection)

Every selection step uses training samples only; held-out samples are scored
at the end. Run in this order:

1. **`strict_featsel_prepare.R`** (Desktop) — writes the training/holdout splits
   (`data/split_strict_featsel.csv`, `data/split_strict_featsel_stemIII.csv`)
   and the rMATS stat input directories under
   `outputs/strict_featsel/rmats_stat/`.
2. **`strict_featsel_rmats_stat.sh`** (HPC, `bsub`) — runs `rmats.py --task stat`
   in each input directory (training-only significance).
3. **`strict_featsel_insT_lasso.R`** (Desktop) — T-loop (n.64_65insT) signature,
   11 events → `outputs/strict_featsel/loo_results_insT_lasso_strict.rds`.
   Holdout: n.64_65insT cases and controls from both cohorts.
4. **`strict_featsel_stemIII_lasso.R`** (Desktop) — Stem III signature;
   one lymphocyte n.76C>T individual and the same 6 controls as insT held out →
   `outputs/strict_featsel/loo_results_stemIII_lasso_strict.rds`.
5. **`strict_featsel_extract_6k.R`** — extracts PSI+IJC+SJC for the control
   cohort at the strict candidate pools →
   `outputs/strict_featsel/gel_controls_psi_strict_pool.rds`.
6. **`score_gel_controls_insT.R`** / **`score_gel_controls_stemIII.R`** — score
   the 5,976 unmatched whole-blood controls (one RNA sample per participant;
   development cohort, biallelic and high-depth cases excluded) →
   `outputs/strict_featsel/gel_controls_{insT,stemIII}_robustness.rds`.

Check:
- **`audit_unmatched_controls.R`** — counts the unmatched-control set after each
  exclusion and flags participants with several RNA samples or overlap with
  the development cohort.

## 4. Paper figures and reported tests

Script names predate the final figure numbering; the paper figure each one
makes is given in brackets. See each script's own header for its exact input
list.

- **`figure1.R`** [Figure 1] — variant groups, significant-event overlap, PCA,
  T-loop Δlogit-PSI scatter. Needs both PSI matrices, `sample_genotype.csv`,
  `nava_severity_labels.csv` → `outputs/figure1_summary.rds`.
- **`figure2.R`** [Figure 2] — T-loop signature (coefficients, P(case) by
  cohort and genotype, unmatched controls, event table, TPM panel). Needs the
  strict T-loop RDS, `gel_controls_insT_robustness.rds`,
  `gel_controls_psi_strict_pool.rds`, `a5ss_candidate_table_insT.csv` (§6),
  `salmon_quant_paths.csv`, `control_manifest.csv`.
- **`figure3.R`** [Figure 3] — Stem III signature and the combined T-loop +
  Stem III heatmap. Needs both strict RDS files,
  `gel_controls_stemIII_robustness.rds`, `gel_controls_psi_strict_pool.rds`,
  `a5ss_candidate_table_stemIII.csv` (§6).
- **`explore_sig_by_type_novelty.R`** [Figure S3] — percentage of events
  quantified in both cohorts that are significant (FDR < 0.05) in each cohort,
  by rMATS event type and annotated vs novel splice site. Needs both PSI
  matrices.
- **`figure_s3.R`** [Figure S4] — Δlogit-PSI scatter, whole blood vs lymphocytes, for events
  significant in both cohorts. Needs both PSI matrices.
- **`figure_s4.R`** [Figure S5] — not a plot: computes the candidate-filtering
  counts for the flowchart (drawn locally by `scripts/figure_s4_flowchart.R`). Needs `figure1_summary.rds` and both strict RDS files.
- **`figure_s5.R`** [Figure S7] — TPM of the T-loop signature genes not shown
  in Figure 2D (A) and of all Stem III signature genes (B).
- **`figure_s6.R [insT|stemIII]`** [Figure S8 = `insT`] — specificity in the unmatched whole-blood
  controls: per-site PSI, PCA by age/sex/depth, false positives by number of
  quantified sites.
- **`figure_s7.R`** [Figure S9] — splice-site context of the signature events (SpliceAI
  donor strengths, sequence logos). Needs both candidate tables and
  `data/spliceai_ref_scores/by_chrom`.
- **`go_enrichment_event_adjusted.R`** — GO over-representation (goseq) for the
  concordant T-loop and Stem III candidate genes, adjusted for the number of
  A5SS events per gene; the test reported in the paper (text only) →
  `outputs/strict_featsel/go_enrichment_event_adjusted.csv`.
- **`go_enrichment_candidates.R`** — the same test without the per-gene event
  adjustment (clusterProfiler `enrichGO`).
- **`ndd_enrichment_candidates.R`** — enrichment of Ensembl G2P Developmental
  Disorders genes (definitive/strong/moderate) among the concordant candidate
  and signature genes: Fisher's exact test and logistic regression adjusted
  for log(A5SS events per gene) → `outputs/strict_featsel/ndd_enrichment_candidates_ddg2p.csv`
  (text only). Needs both candidate tables, both PSI matrices and
  `data/DDG2P_2026-10-29.csv`.
- **`dev_cohort_read_depth.R`** — per-sample sequencing metrics (total reads,
  mapping, duplicate and rRNA rates, mapped unique reads) for the 44
  development-cohort samples → `outputs/dev_cohort_read_depth.csv`
  (anonymous labels, for export).

## 5. Robustness experiment — null LASSO within batch

Runs in three phases: draw (Desktop) → rMATS statistical test (HPC, LSF array)
→ LASSO scoring + aggregate (Desktop).

- **`check_batch_clean_availability.R`** — per-batch count of samples
  surviving the clean-unmatched filter; run first to confirm feasibility.
- **`null_lasso_within_batch.R`** — single-draw driver (env vars `BATCH_ID`,
  `DRAW_SEED`).
- **`null_lasso_permutations.R`** — batch-of-draws driver (stratified across
  qualifying batches). Env vars `PER_BATCH`, `N_CASES`, `N_CTRLS`,
  `N_HOLDOUT`, `N_HOLDOUT_CTRL`, `SAMPLE_TAG`. With `N_HOLDOUT_CTRL > 0`
  (strict mode), held-out pseudo-cases and pseudo-controls are excluded from
  the rMATS stat step and every later step, matching the strict T-loop design
  (`N_CASES=19 N_CTRLS=54 N_HOLDOUT=5 N_HOLDOUT_CTRL=6`). Aggregates into
  `outputs/null_within_batch/<SAMPLE_TAG>/<AGG_TAG>/null_auc_distribution.csv`.
- **`null_lasso_rmats_stat.sh`** — HPC worker for one draw (`rmats.py --task
  stat` in the rMATS container, A5SS only).
- **`null_lasso_rmats_stat_array.sh`** — LSF-array wrapper over the
  permutation manifest; idempotent.
- **`summarise_null_auc.R`** [Figure S6] — summary tables and histogram for a
  `null_auc_distribution.csv`.
- **`null_auc_export.R`** — airlock-safe export of the null AUC results
  (default `SAMPLE_TAG=strict_n19v54`).

## 6. Airlock exports

- **`export_insT_signature.R`** / **`export_stemIII_signature.R`** — signature
  exports (event coordinates, direction, weight, intercept) from the strict RDS
  files → `outputs/strict_featsel/{insT,stemIII}_signature_export{.csv,_meta.txt}`.
- **`export_a5ss_candidate_full_table.R <insT|stemIII|all>`** — candidate
  tables (concordant and discordant events, with transcript annotation,
  protein consequence and per-cohort effect sizes) →
  `outputs/strict_featsel/a5ss_candidate_table_{insT,stemIII,all}.csv`. `insT`
  and `stemIII` use each signature's training samples and must run before the
  Figure 2/3/S5/S7 scripts; `all` (every case vs every control, 105 events)
  feeds only the comparison with published event lists
  (`scripts/compare_105_vs_chen_and_nava.R`).
- **`export_rmats_summary_allTypes.R`** — dev-cohort rMATS output (all 5 event
  types) reduced to group-level statistics, for airlock.
- **`export_rnaseq_participants.py`** — participant ID / cohort-role exports
  for airlock requests.
