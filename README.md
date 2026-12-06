# capf: caller-agnostic post-filtering of germline small-variant calls

Code accompanying:

> Pinto V, Sousa L, Silva C. *A Caller-Agnostic Variant Post-Filtering Pipeline* (in preparation).

`capf` learns a post-filter that separates true germline SNVs and indels from
false calls in the output of **any** short-read variant caller. Version 2 is a
methodological reformulation of version 1; see [CHANGELOG.md](CHANGELOG.md)
for what changed and why.

## What makes it caller-agnostic

Callers report the same read evidence under different names and statistics.
GATK reports strand bias as `FS`/`SOR`, FreeBayes as four strand counts
(`SRF`, `SRR`, `SAF`, `SAR`), BCFtools as `DP4`. A model built on a fixed list
of GATK tags therefore sees the full evidence for GATK and almost nothing for
the other callers. `capf` instead uses three layers of features, each
computed **with the same definition for every caller**:

| Layer | Source | Examples | Module |
|---|---|---|---|
| Harmonised | the caller's VCF, through a chain of known encodings | VAF, QD, GQ, FS and SOR recomputed from strand counts, MQ, mapping/position/base-quality bias as Phred-scaled p-values | `harmonize.py` |
| Read-level (optional) | the BAM/CRAM, re-examined at every candidate site | VAF, alt/ref MQ, MQ0 fraction, alt base quality, strand bias, read-position bias, soft-clipping, NM | `bamfeatures.py` |
| Context | reference sequence and region annotations | homopolymer length, tandem-repeat period and tract, GC, local call density, GIAB stratifications | `context.py` |

`capf audit-tags` reports, per caller, which fraction of calls has each
canonical feature and which source tag supplied it, so the degree of
caller-agnosticism is measured, not assumed.

The caller's own annotation space (`native` feature set) is kept for
comparison. The central test of the claim is **cross-caller transfer**: a
filter trained on one caller (or on all but one) is applied unchanged to
another caller's calls.

## Evaluation design

* **Labels** come from RTG `vcfeval` (haplotype-aware, genotype-level match;
  allele-level with `--squash-ploidy` as a sensitivity analysis) against the
  GIAB v4.2.1 benchmark VCF, restricted to the benchmark BED. Calls outside
  the benchmark regions are excluded.
* **Splits** are by chromosome or by contiguous 5 Mb genomic blocks, never by
  random variant, because neighbouring calls share reads and context.
* **Thresholds** for fixed-sensitivity operating points (tranches) are learned
  on the training partition only, from inner cross-validated scores, and
  applied unchanged to the test partition; the achieved sensitivity is
  reported next to the target.
* **Every per-variant output** (scores, TP/FP/FN/TN status, uniquely correct
  calls, review queue) is computed on out-of-fold predictions.
* **Recall** is reported as filter recall (true calls kept / true calls
  emitted) and end-to-end recall (true calls kept / benchmark variants in the
  region, counting the variants the caller never emitted).
* **Baselines** on the same records: the caller's own `FILTER`, ranking by
  `QUAL` alone, and the GATK-recommended hard filter applied to the
  harmonised features. Learned callers and filters that produce their own
  filtered VCF (e.g. DeepVariant, Clair3, GATK CNN) are not run by the
  workflow; their output can be benchmarked with the same `vcfeval` command
  and compared at matched sensitivity.
* **Uncertainty**: paired, genomic-block bootstrap (1 Mb blocks) for every
  metric and every pairwise difference; paired DeLong test for ROC AUC;
  exact McNemar test for decisions at a fixed operating point; Holm
  correction across comparisons.
* **Results are stratified** by variant type (SNP, indel) and by every
  supplied stratification region.
* **External validation**: train on one individual (HG001), test on others
  (HG002, HG005) sequenced and aligned with the same protocol.

Models: class-conditional Gaussian mixtures (GM) and Bayesian Gaussian
mixtures (BGM) scored by the VQSR-style log-density ratio, logistic
regression (LR), random forest (RF), LightGBM (LGB) and LightGBM tuned by
randomised search with grouped inner cross-validation (LGB_tuned). All
preprocessing (median imputation with missing-value indicators, scaling) is
inside each model's pipeline and therefore learned on training data only.
All settings are in [`config/default.yaml`](config/default.yaml).

## Installation

```bash
mamba env create -f environment.yml          # Python package + samtools, bcftools, GATK, FreeBayes, RTG
mamba env create -f environment-octopus.yml  # Octopus, separately (its dependencies are pinned to old versions)
conda activate capf
pytest                                # 30 tests, about 10 s
```

The Python package alone: `pip install -e .`

## Reproducing the analyses

### 1. Data

Aligned GRCh38 BAMs from Genome in a Bottle (NHGRI Illumina HiSeq,
novoalign; listed in the
[GIAB data indexes](https://github.com/genome-in-a-bottle/giab_data_indexes)):

| Sample | Role | BAM |
|---|---|---|
| HG001 (NA12878) | training, internal test | `ftp://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/NIST_NA12878_HG001_HiSeq_300x/NHGRI_Illumina300X_novoalign_bams/HG001.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam` |
| HG002 | external test | `ftp://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam` |
| HG005 | external test | `ftp://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/ChineseTrio/HG005_NA24631_son/HG005_NA24631_son_HiSeq_300x/NHGRI_Illumina300X_Chinesetrio_novoalign_bams/HG005.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam` |

Only the analysed region is streamed, and it is downsampled to a realistic
depth; the full BAMs are never downloaded.

Also needed, from `https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/`:
the GIAB v4.2.1 GRCh38 benchmark VCF and BED for each sample, and the GIAB
GRCh38 genome stratifications. Record the exact file names and versions used
in `config/samples.tsv` and `config/stratifications.tsv`.

Reference: the GRCh38 analysis set without alternate contigs, indexed for
samtools and GATK, plus an RTG SDF (`rtg format -o GRCh38.sdf GRCh38.fa`).

### 2. Per-sample processing

```bash
cp config/samples.example.tsv config/samples.tsv   # fill in benchmark paths
export REF=GRCh38.fa REF_SDF=GRCh38.sdf REGION=chr20 THREADS=16 STRAT_DIR=strat/
for s in HG001 HG002 HG005; do workflow/run_sample.sh config/samples.tsv $s; done
```

For each sample this streams and downsamples the region, runs GATK
HaplotypeCaller, FreeBayes, BCFtools and Octopus on the same alignments
(unfiltered), normalises the calls, labels them with `vcfeval` and writes one
feature table per caller with `capf build-table`.

### All remaining analyses in one go

`workflow/run_all.sh` runs, in order and skipping whatever is already done:
stratification annotation, the full HG001 chr20 evaluation and transfer,
calling for HG002 and HG005, external validation (train HG001, test HG002
and HG005), and the genome-wide analysis. Run it inside `tmux`; select stages
with `STAGES="r2 call"`.

### Simulation study

`capf simulate --config config/simulation.yaml --jobs 6 --out results/simulation`
runs the simulation study of cross-caller transfer (30 scenarios x 100
replicates, about 20 minutes on 6 cores): a filter trained on a source caller
is applied to a target caller that differs in score calibration, false call
composition and reported evidence, using the raw caller score, the read
evidence alone, or the evidence with the within-caller rank of the score.
The data-generating model and the invariance result it tests are described in
`src/capf/simulation.py` and `paper/sections/proposition_simulation.tex`.

### Lab notebook

Both workflow scripts append to `results/NOTEBOOK.md`: every command exactly
as run, its duration and exit status, tool and package versions, the
configuration, and the size and MD5 of every input file, plus record counts
and the `vcfeval` summary at each step. The exact conda environment is
exported next to it. Add manual notes from the shell with

```bash
source workflow/notebook.sh
nb_note "Downloaded HG002 GRCh38 v4.2.1 benchmark from the GIAB release directory"
```

or edit the file directly; the "Manual records" section at the top lists what
the scripts cannot know (download dates, file origins, hardware).

### 3. Analyses and figures

```bash
TRAIN=HG001 TEST="HG002 HG005" REGION=chr20 workflow/run_analysis.sh
```

| Output | Content |
|---|---|
| `availability.tsv` | canonical-feature availability and source tag per caller |
| `eval/oof/<caller>.tsv.gz` | out-of-fold scores and decisions for every call, model and feature set |
| `eval/metrics.tsv` | ROC-AUC, PR-AUC and, per target sensitivity, precision, filter and end-to-end recall, F1, FDR; by caller, feature set, model, variant type and stratification |
| `eval/matched/` | precision of each model at the recall of the hard filter |
| `eval/stats/` | bootstrap CIs, pairwise DeLong and McNemar tests with Holm correction |
| `eval/audit/` | per-variant out-of-fold audit, uniquely correct calls, review queue |
| `transfer/` | cross-caller transfer predictions and metrics |
| `external_<S>/` | training sample to test sample |
| `figures/` | every figure as PDF and PNG with the plotted values as TSV |

### Genome-wide analysis (VCF only)

For existing whole-genome call sets (one unfiltered VCF per caller for
NA12878/HG001, named `NA12878.wgs.<caller>.vcf.gz`), no BAM is needed:

```bash
export REF=GRCh38.fa REF_SDF=GRCh38.sdf WGS_DIR=data/wgs
export TRUTH_VCF=HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz TRUTH_BED=HG001_GRCh38_1_22_v4.2.1_benchmark.bed
workflow/run_wgs.sh
```

This normalises and labels each call set against the whole HG001
benchmark, builds one table per caller and chromosome, and runs the
evaluation and cross-caller transfer with `config/wgs.yaml`: training on
chr1-19 (stratified subsample of 1.5 million calls), testing on every call on
chr20-22. To fit a 15 GB machine, callers are evaluated one at a time, tables
are stored in single precision, and the genome-wide configuration uses GM,
LR and LightGBM; the random forest and the tuned LightGBM are evaluated at
chr20 scale. Steps can be run separately with `STEPS="norm label"`,
`STEPS=tables`, `STEPS=analysis`.

### Running time

On synthetic data, `capf evaluate` takes about 8 minutes per caller and
feature set for 29,000 labelled calls on 4 cores, most of it in the tuned
LightGBM. A chr20 call set at ~45x has several times more candidates, so the
full ablation (4 callers x 4 feature sets x 6 models) is an overnight job on
a modest server. To shorten it, restrict the models used for the ablation
with `models.enabled` in the configuration and keep all six for the main
`agnostic` feature set, or reduce `LGB_tuned.n_iter`.

### Commands

```
capf build-table   labelled feature table for one caller
capf audit-tags    feature availability per caller
capf evaluate      within-caller evaluation
capf transfer      cross-caller transfer
capf external      train on one sample, test on another
capf figures       publication figures
```

`capf <command> --help` lists all options. Labels from engines other than
`vcfeval` (for example `hap.py`) can be supplied with `--labels` as a TSV
with columns `CHROM POS REF ALT LABEL`.

## Repository layout

```
src/capf/        package (harmonize, context, bamfeatures, table, models,
                 evaluation, stats, audit, report, cli)
config/          analysis configuration, sample sheet, stratifications
workflow/        run_sample.sh (chr20: calling + labelling), run_analysis.sh,
                 run_wgs.sh (genome-wide, VCF only), notebook.sh (lab notebook)
tests/           unit and end-to-end tests on synthetic data (simulate.py)
docs/            methods-to-code traceability
legacy/          version 1 scripts, kept unchanged for reference
```

## Citation

See [CITATION.cff](CITATION.cff).

## Licence

MIT, see [LICENSE](LICENSE).
