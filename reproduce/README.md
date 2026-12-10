# Reproducing the manuscript

Three levels, from fastest to most complete. Each level starts from the
output of the next one.

## Level 1 — tables, figures and numbers from the summary results (minutes, any laptop)

`reproduce/results/` holds the summary result files of every analysis in the
manuscript (a few MB). From them:

```bash
conda env create -f environment.yml && conda activate capf
pip install -e .
capf paper --results reproduce/results --out paper/generated
```

This writes

| output | content |
|---|---|
| `paper/generated/tables/*.tex` | the manuscript tables (booktabs), also as `.tsv` |
| `paper/generated/figures/*.pdf` | the manuscript figures (and `.png` previews) |
| `paper/generated/numbers.tex` | every table cell as a macro: `\capf{table}{row}{column}` |
| `paper/generated/inputs.tsv` | md5 of each result file that was read |

The manuscript `\input`s `numbers.tex` and the tables, so the numbers in the
text are not typed by hand. `reproduce/results/MD5SUMS` lists the checksums
of the result files; `reproduce/results/NOTEBOOK.md` is the complete log of
the analysis (every command, its duration, exit status and the software
versions).

## Level 2 — all analyses from the labelled feature tables (hours, 8 cores, 16 GB)

The labelled feature tables (one row per call, with its GIAB label and all
features) are deposited at Zenodo (DOI in the manuscript and in
`CITATION.cff`). With them, every analysis can be rerun without variant
calling:

```bash
tar -xf capf_tables_chr20.tar && tar -xf capf_tables_wgs.tar   # restores results/*/tables
# then the capf commands recorded in reproduce/results/NOTEBOOK.md, e.g.
capf evaluate --tables results/HG001/chr20/tables/{gatk,freebayes,bcftools,octopus}.tsv.gz \
  --config config/default.yaml --out results/analysis_HG001_chr20_r2/eval
workflow/collect_results.sh            # copies the new summaries to reproduce/results
capf paper                             # regenerates tables and figures
```

The simulation study needs no data: `capf simulate --config config/simulation.yaml --out results/simulation`.

## Level 3 — everything from the public sequencing data (days)

`workflow/run_all.sh` downloads the GIAB alignments and benchmarks, calls
variants with the four study callers, labels them with RTG vcfeval and
builds the feature tables; `workflow/run_comparison.sh` (comparison with VQSR,
NVScoreVariants, Clair3 and DeepVariant), `workflow/run_depth.sh` (depth)
and `workflow/run_loio.sh` (leave-one-individual-out) complete the analyses.
Versions of every tool are in `environment.yml`, `environment-octopus.yml`
and the lock files written to `results/`. DeepVariant 1.6.1 is run from the
official image with udocker (no root, no Docker needed); NVScoreVariants
needs the Python environment shipped with the GATK release
(`workflow/setup_gatk_python_deepvariant.sh`).

## Map of results

| manuscript item | command (log in NOTEBOOK.md) | result file(s) |
|---|---|---|
| Table chr20, contrasts | `capf evaluate` (config/default.yaml) | `analysis_HG001_chr20_r2/eval/{metrics,stats/contrasts}.tsv` |
| Table genome, contrasts | `capf evaluate` (config/wgs.yaml) | `WGS/analysis/eval/...` |
| Transfer between callers | `capf transfer` | `*/transfer/transfer_metrics.tsv` |
| External validation, LOIO | `capf external` | `extra/external_thresholds_*`, `extra/loio/heldout_*` |
| Threshold rules | `capf evaluate --threshold-source conformal`, `capf external --thresholds` | `extra/conformal_*`, `extra/external_thresholds_*`, `extra/depth/*` |
| Comparison with GATK filters | `run_comparison.sh` | `extra/comparison/wgs_gatk_vqsr_pass_*`, `extra/comparison/*gatk_cnn*` |
| Deep-learning callers | `run_comparison.sh` | `extra/comparison/chr20_dl_within`, `extra/comparison/transfer_unseen`, `extra/comparison/external_*_HG002` |
| End-to-end accuracy | vcfeval + `capf external` | `HG002/chr20/vcfeval/*/summary.txt`, `extra/comparison/external_*` |
| Depth | `run_depth.sh` | `extra/depth/*` |
| Genotype-only errors (FP_CA) | `capf evaluate --fp-ca`, `capf reassess` | `*/eval_fpca_*`, `*/reassess_*`, `extra/comparison/*fpca_exclude` |
| Learning curve, importance | `capf learning-curve`, `capf importance` | `extra/learning_chr20`, `extra/importance_chr20` |
| Simulation | `capf simulate` | `simulation/simulation_summary.tsv` |
