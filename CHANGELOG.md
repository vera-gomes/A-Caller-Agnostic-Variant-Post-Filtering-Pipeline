# Changelog

## 2.0.0 (in development)

A methodological reformulation of version 1, in response to the editorial
decision and the two reviews at BMC Bioinformatics. Version 1 is kept
unchanged in `legacy/`.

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
* 30 automated tests, including caller invariance of the harmonised
  features, absence of chromosome overlap between training and test folds,
  one out-of-fold prediction per variant, and chance-level performance with
  permuted labels (a leakage check).
* Every figure is written with the table of plotted values.
