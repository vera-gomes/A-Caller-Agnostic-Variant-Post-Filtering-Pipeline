# Changelog

## 2.0.0 (unreleased)

A methodological reformulation of version 1, in response to the editorial
decision and the two reviews at BMC Bioinformatics. Version 1 is kept
unchanged in `legacy/`.

The manuscript has a new title. Version 1 accompanied *A Caller-Agnostic
Variant Post-Filtering Pipeline*, which was not published and has no preprint
but is cited under that title in some of the authors' documents. Version 2
accompanies *Transferring germline variant post-filters across variant
callers: rank invariance, read-level evidence and inference for spatially
dependent calls*. The repository name changes in the same way. The old
address `vera-gomes/A-Caller-Agnostic-Variant-Post-Filtering-Pipeline`
redirects to the new one, and tag `v1.0-bmc` marks the version 1 code.

### Central claim: from "runs on any VCF" to "the same features for every caller"

| Version 1 | Problem | Version 2 |
|---|---|---|
| Fixed list of GATK INFO tags (MQ, QD, FS, SOR, MQRankSum, ReadPosRankSum, BaseQRankSum, DP) requested from every caller | Only GATK supplies them; FreeBayes was effectively represented by DP alone, so the model learned depth effects rather than the caller's errors (Reviewer 1) | Canonical features with one definition each, extracted from each caller's native encoding (`harmonize.py`); read-level features recomputed from the BAM (`bamfeatures.py`); caller-independent context features (`context.py`); `capf audit-tags` measures availability per caller |
| Caller-agnostic asserted | Never tested | Cross-caller transfer (`capf transfer`) and external validation on other individuals (`capf external`); feature-set ablation native vs harmonised vs context vs combined |

### Labels and benchmark

| Version 1 | Problem | Version 2 |
|---|---|---|
| Truth described as the GIAB TruSeq exome GATK call set with an hg19 BED, while calls were whole-genome on hg38; the Limitations section referred to GIAB v4.2.1 | Wrong benchmark for WGS, build mismatch, internal contradiction | GIAB v4.2.1 GRCh38 benchmark VCF + BED per sample |
| Match on (chromosome, position) only | Ignores alleles, genotypes and representation; a wrong allele at a true position counted as TP | RTG `vcfeval` haplotype-aware matching at genotype level, allele level as sensitivity analysis |
| No restriction to benchmark regions | Calls outside confident regions labelled FP | Calls outside the benchmark BED excluded |
| No variants missed by the caller | Recall was only the filter's recall | End-to-end recall uses vcfeval baseline FN counts |

### Evaluation

| Version 1 | Problem | Version 2 |
|---|---|---|
| Random stratified 5-fold CV over variants | Neighbouring calls share reads and context: spatial leakage | Folds by chromosome or by contiguous 5 Mb blocks |
| Youden threshold chosen on the validation fold and evaluated on the same fold | Optimistic | Thresholds learned on the training partition (inner CV), applied unchanged to the test partition |
| Tranches, per-variant audit, ROC curves and uniquely correct calls computed with models refitted on all data and scored on the same data | In-sample; uniquely correct calls partly reflect memorisation | All per-variant outputs from out-of-fold predictions |
| Imputation inside folds for CV, but no scaling for LR or mixtures | LR and Gaussian mixtures sensitive to feature scale | Imputation, missing-value indicators and scaling inside each model pipeline |
| Accuracy reported | Uninformative under class imbalance | PR-AUC, precision at fixed sensitivity, FDR, fraction of false calls removed |
| No baselines in the code | Comparisons in the second submission could not be reproduced (Reviewer 2, point 1) | Caller FILTER, QUAL ranking and harmonised hard filter in `baseline_oof`; precision at matched recall vs the hard filter |
| No SNP/indel results in outputs (Reviewer 2, point 2) | | Every metric stratified by variant type and by stratification region |

### Statistics

| Version 1 | Problem | Version 2 |
|---|---|---|
| "Bootstrap" CIs obtained by resampling the five fold-level metric values | Five numbers cannot support a 95% interval; comparisons by CI overlap | Paired genomic-block bootstrap on out-of-fold predictions, with CIs for every pairwise difference |
| Seed 123 in the manuscript, 42 in the code | Inconsistency | All seeds in `config/default.yaml` |
| CI overlap used as a test | Overlap is not a test of difference | Paired DeLong (ROC AUC), exact McNemar (decisions), bootstrap p-values; Holm correction |

### Engineering

* Installable package with a command-line interface, configuration file,
  conda environment, sample sheet and two workflow scripts that reproduce
  every analysis from public data.
* 54 automated tests, including caller invariance of the harmonised
  features, absence of chromosome overlap between training and test folds,
  one out-of-fold prediction per variant, and chance-level performance with
  permuted labels (a leakage check).
* Every figure is written with the table of plotted values.

### Analyses added during the reformulation

| Addition | Why | Code |
|---|---|---|
| Caller scores separated from read evidence; within-caller percentile ranks; proposition (rank invariance) and simulation study | Make transfer across callers theoretically grounded and test its limits | `harmonize.CALLER_SCORES`, `table.add_rank_features`, `simulation.py` |
| Average precision for false calls as primary metric | PR-AUC with true calls as positives is close to 1 at 1-4% false calls | `evaluation.false_call_ap` |
| Pre-specified contrasts, Holm over the family; p-values from the bootstrap SE | Holm over all pairs floored p-values | `cli.prespecified_contrasts`, `capf contrasts` |
| Split-conformal thresholds | Inner-CV thresholds under-covered the target on chr20 (sensitivity 0.67-0.78 at target 0.90) | `evaluation.threshold_at_sensitivity(conformal=True)`, `calibration_split` |
| Label-free quantile-matching thresholds and shift diagnostics | Transferred thresholds failed on HG005 and at lower depth | `evaluation.decide_quantile`, `cli.shift_diagnostics` |
| Leave-one-individual-out validation | Training on one individual only | `capf external` with several training tables |
| Depth (HG002 at 30x and 15x) | Robustness to sequencing depth | `workflow/run_depth.sh` |
| Comparison with VQSR (VQSLOD and PASS) and the GATK CNN (NVScoreVariants 1D/2D) | Existing filters, as in version 1 | `capf annotate-score`, `workflow/run_comparison.sh` |
| Clair3 and DeepVariant: filtering within caller and transfer to callers never seen in training | Strongest test of the caller-agnostic claim | `capf transfer --sources gatk+freebayes+bcftools+octopus` |
| Genotype-only errors (FP_CA) as false, true or excluded, with retraining | 33-65% of false indel calls are genotype-only errors | `--fp-ca`, `capf reassess` |
| Genome-wide test restricted to chr21-22 | chr20 was used during development | `capf reassess --regions` |
| Learning curves and permutation importance by feature family | How much labelled data is needed; which evidence drives the filter | `extras.py` |
| Reproduction package: summary results, `capf paper` (tables, figures, `numbers.tex`), `collect_results.sh`, `pack_tables.sh` | Every number in the manuscript generated from result files | `paper.py`, `reproduce/` |

### Fixes during the reformulation

* Cross-caller transfer used the features common to all four callers for
  every pair; the shared feature set is now decided per (training callers,
  target) pair (`N_FEATURES` records it).
* External validation silently dropped training features missing from the
  test tables (HG002/HG005 had been built without stratification columns);
  it now stops with an error, except for native annotations that one sample
  lacks (logged).
* The lab-notebook `run` function left `set -e` active and closed
  interactive sessions on the first failing command.
* Large transfer summaries ran out of memory; `capf transfer-metrics` reads
  only the needed columns.

### Renamed

* The metric column `ARTEFACT_AP` is now `FALSE_CALL_AP` (function
  `false_call_ap`); result files written with the old name are still read
  (`evaluation.normalize_legacy`).
* Workflow scripts: `blocoB_setup.sh` -> `setup_comparison_tools.sh`,
  `blocoB_setup2.sh` -> `setup_gatk_python_deepvariant.sh`,
  `run_blocoB.sh` -> `run_comparison.sh`, `run_blocoC.sh` -> `run_depth.sh`;
  output folders `results/blocoB` -> `results/comparison`,
  `results/extra/blocoB` -> `results/extra/comparison`,
  `results/extra/blocoC` -> `results/extra/depth`,
  `results/blocoB_setup` -> `results/tool_tests`.
* `workflow/run_analysis.sh` was removed; `run_all.sh` and the scripts above
  cover every analysis.
* The repository was previously published as
  `A-Caller-Agnostic-Variant-Post-Filtering-Pipeline`, the title of the
  version 1 manuscript.

