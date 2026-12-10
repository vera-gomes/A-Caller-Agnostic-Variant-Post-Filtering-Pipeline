# capf: caller-agnostic post-filtering of germline small-variant calls

Code accompanying:

> Pinto V, Sousa L, Silva C. *Transferring germline variant post-filters
> across variant callers: rank invariance, read-level evidence and inference
> for spatially dependent calls* (submitted).

**Previous title and name.** This work was first written up as
*A Caller-Agnostic Variant Post-Filtering Pipeline* (V. Pinto, L. Sousa,
C. Silva), and that title is still cited in some of the authors' documents.
That manuscript was not published and has no preprint. The current
manuscript, *Transferring germline variant post-filters across variant
callers: rank invariance, read-level evidence and inference for spatially
dependent calls*, is a methodological reformulation of the same work. A
reference to either title points to this repository. The repository was
first published as `A-Caller-Agnostic-Variant-Post-Filtering-Pipeline`, and
links to that address are redirected here. The version 1 code that went with
the earlier manuscript is kept unchanged in [`legacy/`](legacy/) and in the
`v1.0-bmc` tag. [CHANGELOG.md](CHANGELOG.md) lists every change and the
review comment it answers.

`capf` learns a post-filter that separates true germline SNVs and indels from
false calls in the output of a short-read variant caller, and is designed so
that a filter trained on some callers can be applied to another caller, and
to another individual or sequencing depth, without labels from the new data.

## The method in brief

**One feature space for every caller.** Each call is described by

| Layer | Source | Examples | Module |
|---|---|---|---|
| Harmonised VCF evidence | the caller's VCF, through a chain of known encodings | VAF, depth, FS and SOR recomputed from strand counts, MQ, position/mapping/base-quality bias as Phred-scaled p-values, genotype | `harmonize.py` |
| Read-level evidence | the BAM/CRAM, re-examined at the called site | VAF, alt/ref MQ, MQ0 fraction, alt base quality, strand and position bias, soft-clipping, NM, reads supporting another allele | `bamfeatures.py` |
| Context | reference sequence and region annotations | homopolymer, tandem repeat, GC, local call density, GIAB v3.6 stratifications | `context.py` |
| Caller scores | the caller's QUAL, QD, GQ | used raw, as **within-caller percentile ranks**, or not at all | `table.add_rank_features` |

GATK reports strand bias as `FS`/`SOR`, FreeBayes as four strand counts,
bcftools as `DP4`; `harmonize.py` turns each into the same statistic, and
`capf audit-tags` reports, per caller, which fraction of calls has each
feature and from which tag it came.

**Rank invariance.** If a caller's score is a strictly increasing function of
a latent support, its within-caller rank does not depend on that function, so
a filter that uses ranks is unaffected by how each caller calibrates its
scores; when the composition of true and false calls differs between callers
the error is bounded (proposition and proof in the manuscript; test
`test_rank_invariance_proposition`; simulation study in `simulation.py`).

**Operating points.** Thresholds for a target sensitivity are learned on
training data only, separately for SNPs and indels, by one of three rules:

| rule | when | how |
|---|---|---|
| `inner_cv` | reference | scores of inner cross-validation on the training data |
| `conformal` | same sample | split conformal: fit on 80% of the training genomic groups, threshold from the other 20% scored by the same model, finite-sample correction |
| `quantile` | new individual, depth or caller | label-free: remove from the new data the same fraction of calls that the training threshold removed |

## Evaluation design

* **Labels**: RTG `vcfeval` against GIAB v4.2.1 GRCh38, genotype-level match,
  benchmark regions only. Genotype-only errors (`FP_CA`, right allele, wrong
  genotype) are false calls; `--fp-ca positive|exclude` gives the
  alternative conventions (sensitivity analysis, with retraining).
* **Splits** by chromosome or by 5 Mb genomic blocks, never by random variant.
* **Primary metric**: average precision for false calls (`FALSE_CALL_AP`;
  chance level = fraction of false calls), plus the fraction of false calls
  removed and the sensitivity achieved at a fixed target.
* **Uncertainty**: paired genomic-block bootstrap (1 Mb), pre-specified
  contrasts with Holm correction; DeLong and McNemar tests.
* **Baselines**: QUAL, the GATK hard filter, the caller's FILTER and, for
  GATK, VQSR (VQSLOD and PASS) and the GATK CNN (`NVScoreVariants`, 1D and
  2D), all on the same calls and with the same threshold rules.
* **Generalisation**: transfer between the four study callers (bcftools,
  FreeBayes, GATK, Octopus) and to two callers never seen in training
  (Clair3, DeepVariant); leave-one-individual-out validation on HG001, HG002
  and HG005; HG002 downsampled to 30x and 15x; genome-wide analysis
  (training chr1-19, test chr20-22, and chr21-22 only).

All settings are in [`config/default.yaml`](config/default.yaml) (chr20),
[`config/wgs.yaml`](config/wgs.yaml) (genome-wide) and
[`config/simulation.yaml`](config/simulation.yaml).
[`docs/methods_traceability.md`](docs/methods_traceability.md) maps every
statement of the Methods section to a function and a configuration value.

## Installation

```bash
mamba env create -f environment.yml          # package + samtools, bcftools, GATK, FreeBayes, RTG
mamba env create -f environment-octopus.yml  # Octopus (pinned old dependencies, kept apart)
conda activate capf
pytest                                       # 54 tests, about 10 s
```

The Python package alone: `pip install -e .`

## Reproducing the manuscript

See [`reproduce/README.md`](reproduce/README.md). In short:

| level | input | command | time |
|---|---|---|---|
| 1 | summary results in `reproduce/results/` (in this repository) | `capf paper` | minutes |
| 2 | labelled feature tables (Zenodo) | `capf evaluate`, `transfer`, `external`, ... as logged in `reproduce/results/NOTEBOOK.md` | hours |
| 3 | public GIAB data | `workflow/run_all.sh`, then the scripts below | days |

`capf paper` writes every table (LaTeX and TSV), every figure (PDF) and
`numbers.tex`, which defines each table cell as a macro
`\capf{table}{row}{column}`; the manuscript reads its numbers from there.

### Workflow scripts (level 3)

| script | what it does |
|---|---|
| `run_sample.sh` | one individual, one region: stream and downsample the GIAB BAM, call with each caller, normalise, label with vcfeval, build feature tables (callers: gatk, freebayes, bcftools, octopus, clair3, deepvariant) |
| `run_all.sh` | HG001 chr20 evaluation and transfer, HG002/HG005 calling and external validation, genome-wide analysis, simulation; resumable |
| `run_wgs.sh` | genome-wide analysis from existing VCFs (no BAM) |
| `setup_comparison_tools.sh` | downloads the VQSR resources and tests NVScoreVariants, Clair3 and DeepVariant on 1 Mb |
| `setup_gatk_python_deepvariant.sh` | the GATK Python environment needed by NVScoreVariants and the DeepVariant model |
| `run_comparison.sh` | VQSR and NVScoreVariants on the GATK calls; Clair3 and DeepVariant; comparison, unseen-caller transfer |
| `run_depth.sh` | HG002 chr20 downsampled to 30x and 15x |
| `run_loio.sh` | leave-one-individual-out validation; VQSR PASS as a fixed rule |
| `collect_results.sh` | copies the summary results to `reproduce/results/` |
| `pack_tables.sh` | archives the feature tables for deposit |
| `notebook.sh` | lab notebook (`results/NOTEBOOK.md`): every command, duration, exit status, versions and input checksums |

DeepVariant is run from the official image (`google/deepvariant:1.6.1`) with
[udocker](https://github.com/indigo-dc/udocker), which needs neither root nor
Docker; NVScoreVariants (the replacement of CNNScoreVariants, removed in GATK
4.6.1.0) needs the Python environment shipped with the GATK release.

### Commands

```
capf build-table       labelled feature table for one caller
capf annotate-strat    add GIAB stratification columns to existing tables
capf annotate-score    add an external filter's score (VQSLOD, CNN_1D, ...) or FILTER decision
capf audit-tags        feature availability per caller
capf evaluate          within-caller evaluation (--threshold-source, --fp-ca, --models)
capf transfer          cross-caller transfer (--sources a+b+c for unseen callers)
capf transfer-metrics  summarise saved transfer predictions with little memory
capf external          train on one or more individuals, test on another (--thresholds)
capf reassess          re-evaluate saved predictions on a region subset or FP_CA convention
capf learning-curve    performance against the amount of labelled training data
capf importance        permutation importance of features and feature families
capf contrasts         recompute pre-specified contrasts from bootstrap files
capf simulate          simulation study
capf figures           diagnostic figures of one evaluation
capf paper             manuscript tables, figures and numbers
```

`capf <command> --help` lists all options.

## Repository layout

```
src/capf/        package: harmonize, context, bamfeatures, table, models,
                 evaluation, stats, audit, extras, simulation, report, paper, cli
config/          analysis configurations, sample sheet template, stratifications
workflow/        shell workflows (see above)
reproduce/       summary results and instructions to regenerate the manuscript
tests/           unit and end-to-end tests on synthetic data (simulate.py)
docs/            methods-to-code traceability
paper/           manuscript sections kept with the code (proposition, simulation)
legacy/          version 1 scripts, unchanged
```

## Related work by the authors

The class-conditional Gaussian-mixture models (GM, BGM) and the finding that
combining them with LightGBM does not improve on LightGBM alone come from
Pinto et al. (2026), *Combining Generative and Discriminative Evidence for
Variant Post-Filtering*, Frontiers in Bioinformatics,
doi:10.3389/fbinf.2026.1963592
([code](https://github.com/vera-gomes/Combining-Generative-and-Discriminative-Evidence-for-Variant-Post-Filtering)).

## Citation

See [CITATION.cff](CITATION.cff).

## Licence

MIT, see [LICENSE](LICENSE).
