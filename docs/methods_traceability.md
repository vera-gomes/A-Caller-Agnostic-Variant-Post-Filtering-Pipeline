# Methods to code

Every methodological statement in the manuscript should be traceable to one
function and one configuration value. Update this table whenever either the
Methods section or the code changes; Reviewer 2 rejected the previous
submission partly because the public code did not match the described
procedure.

| Manuscript statement | Code | Configuration |
|---|---|---|
| Benchmark: GIAB v4.2.1 GRCh38, benchmark regions only | `workflow/run_sample.sh` step 4 | `config/samples.tsv` |
| Labels from vcfeval, genotype match; allele match as sensitivity analysis | `run_sample.sh` step 4; `table.build_table` (INFO/CALL) | `--squash-ploidy` for allele mode |
| Calls normalised (left-aligned, multi-allelic split) | `run_sample.sh` step 3 (`bcftools norm -m -any`) | |
| Downsampling of the 300x GIAB BAMs | `run_sample.sh` step 1 (`samtools view -s`) | `fraction` column, `SEED` |
| Caller commands and versions | `run_sample.sh` step 2; `logs/versions.txt` | |
| Canonical features and their definitions (FS, SOR as in GATK; bias features as Phred-scaled p-values) | `harmonize.py` (`fisher_strand`, `strand_odds_ratio`, `phred_from_z`, `EXTRACTORS`) | |
| Read-level features | `bamfeatures.BamAnnotator` | |
| Context features and stratifications | `context.ContextAnnotator` | `config/stratifications.tsv` |
| Feature sets (native, harmonised, context, agnostic) | `models.feature_columns` | `evaluation.feature_sets` |
| Models and hyperparameters | `models.build_models`, `TunedLGBM` | `models.*` |
| Preprocessing inside the training partition | `models._impute_scale` (sklearn Pipeline) | |
| Folds by chromosome or 5 Mb blocks | `evaluation.make_splits`, `genomic_groups` | `evaluation.split`, `n_splits`, `block_bp` |
| Thresholds from inner CV on training data | `evaluation.inner_scores`, `threshold_at_sensitivity` | `inner_splits`, `threshold_source` |
| Target sensitivities | `evaluation.run_cv` | `evaluation.sensitivities` |
| Filter recall and end-to-end recall | `evaluation.confusion_metrics` | |
| Baselines (FILTER, QUAL, hard filter) | `evaluation.baseline_oof`, `hard_filter_keep` | |
| Precision at matched recall | `evaluation.precision_at_matched_recall` | |
| Cross-caller transfer | `evaluation.run_transfer` | `--test-chroms` / `HOLDOUT` |
| External validation | `cli.cmd_external` | `TRAIN`, `TEST` |
| Paired block bootstrap | `stats.paired_bootstrap` | `n_boot`, `bootstrap_block_bp`, `seed` |
| DeLong, McNemar, Holm | `stats.delong_paired`, `mcnemar_exact`, `holm` | |
| Per-variant audit, uniquely correct calls, review queue | `audit.audit_table`, `unique_summary`, `review_queue` | `audit_sensitivity` |
| Genome-wide design: train chr1-19 (subsample), test chr20-22 | `workflow/run_wgs.sh`; `evaluation.subsample_train` | `config/wgs.yaml` (`test_chroms`, `max_train_rows`) |
| End-to-end recall restricted to evaluated chromosomes | `table.count_baseline` (`BY_CHROM`), `table.missed_count` | |
| Caller confidence scores (QUAL, QD, GQ) separated from read evidence; evidence-only and rank-normalised feature sets | `harmonize.CALLER_SCORES`; `table.add_rank_features`; `models.feature_columns` | `evaluation.feature_sets` |
| Separate thresholds for SNPs and indels | `evaluation.decide` | `evaluation.threshold_by` |
| Pre-specified contrasts, Holm across the family | `cli.prespecified_contrasts` | `evaluation.contrasts` |
| Bootstrap p-values with add-one correction | `stats.paired_bootstrap` | |
| Stratification columns added to existing tables | `cli.cmd_annotate_strat` | `config/stratifications.tsv` |
| Proposition (rank invariance to monotone recalibration) | `table.add_rank_features`; test `test_rank_invariance_proposition` | |
| Simulation study (ADEMP) | `simulation.py`; `cli.cmd_simulate` | `config/simulation.yaml` |
| Figures | `report.py` | |
