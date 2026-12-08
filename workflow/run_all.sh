#!/usr/bin/env bash
# =============================================================================
# run_all.sh — every remaining analysis of the paper, in order, unattended.
#
# Each stage is skipped when its output already exists, so the script can be
# stopped and started again at any time. A stage that fails is recorded in
# the lab notebook and the script moves on to the next independent stage;
# stages that depend on a failed one are skipped.
#
# Stages
#   strat     add GIAB stratification columns to the HG001 chr20 tables
#             (only if STRAT_DIR is set and config/stratifications.tsv lists files)
#   r2        HG001 chr20: full evaluation (config/default.yaml), cross-caller
#             transfer and figures            -> results/analysis_HG001_chr20_r2
#   call      HG002 and HG005 chr20: calling, vcfeval, feature tables
#   external  train on HG001, test on HG002 and on HG005
#                                             -> results/analysis_external_<S>
#   wgs       NA12878 whole genome (VCF only): run_wgs.sh, all its steps
#   sim       simulation study (config/simulation.yaml) -> results/simulation
#
# Usage (inside tmux, with the capf environment active):
#   workflow/run_all.sh                 # all stages
#   STAGES="r2 call" workflow/run_all.sh
#
# Paths default to the layout on CHU04 (~/postfilter/data); override with
# REF, REF_SDF, WGS_DIR, GIAB_DIR, STRAT_DIR, THREADS.
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

DATA=${DATA:-$HOME/postfilter/data}
export REF=${REF:-$DATA/ref/GRCh38.fa}
export REF_SDF=${REF_SDF:-$DATA/ref/GRCh38.sdf}
export WGS_DIR=${WGS_DIR:-$DATA/wgs}
GIAB_DIR=${GIAB_DIR:-$DATA/giab}
export TRUTH_VCF=${TRUTH_VCF:-$GIAB_DIR/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz}
export TRUTH_BED=${TRUTH_BED:-$GIAB_DIR/HG001_GRCh38_1_22_v4.2.1_benchmark.bed}
export STRAT_DIR=${STRAT_DIR:-$DATA/strat}
export THREADS=${THREADS:-6}
export REGION=chr20
export HTS_CA_BUNDLE=${HTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}
STAGES=${STAGES:-"strat r2 call external wgs sim"}
CALLERS="gatk freebayes bcftools octopus"
CONFIG=config/default.yaml

mkdir -p results/logs
exec > >(tee -a results/logs/run_all.log) 2>&1
export NOTEBOOK=results/NOTEBOOK.md
source workflow/notebook.sh
nb_section "run_all.sh ($STAGES)"
nb_versions

FAILED=""
has() { [[ " $STAGES " == *" $1 "* ]]; }
stage() {  # stage NAME COMMAND...
  local name=$1; shift
  echo "[$(date)] >>> stage $name"
  echo -e "\n### Stage: $name" >> "$NOTEBOOK"
  if "$@"; then
    nb_note "stage $name finished"
  else
    nb_note "stage $name FAILED (see results/logs/run_all.log); dependent stages skipped"
    FAILED+=" $name"
  fi
}
tables_of() { for c in $CALLERS; do echo "results/$1/chr20/tables/$c.tsv.gz"; done; }
tables_ready() { for t in $(tables_of "$1"); do [[ -s "$t" ]] || return 1; done; }

strat_args() {
  local out=()
  [[ -n "$STRAT_DIR" && -s config/stratifications.tsv ]] || return 0
  while IFS=$'\t' read -r name file; do
    [[ "$name" == "name" || -z "$name" || "$name" == \#* ]] && continue
    [[ -s "$STRAT_DIR/$file" ]] || { echo "missing stratification $STRAT_DIR/$file" >&2; return 1; }
    out+=(--strat "$name=$STRAT_DIR/$file")
  done < config/stratifications.tsv
  echo "${out[@]}"
}

# --- strat -------------------------------------------------------------------
do_strat() {
  local args; args=$(strat_args) || return 1
  if [[ -z "$args" ]]; then nb_note "no stratifications configured; skipped"; return 0; fi
  # shellcheck disable=SC2086
  run capf annotate-strat --tables $(tables_of HG001) $args
}

# --- r2 ----------------------------------------------------------------------
do_r2() {
  local A=results/analysis_HG001_chr20_r2 T=results/HG001/chr20/tables
  if [[ ! -s $A/eval/metrics.tsv ]]; then
    run capf evaluate --tables $(tables_of HG001) \
      --missed $(for c in $CALLERS; do echo $T/$c.missed_by_caller.json; done) \
      --config $CONFIG --out $A/eval || return 1
  else nb_note "r2 evaluation already present"; fi
  if [[ ! -s $A/transfer/transfer_metrics.tsv ]]; then
    run capf transfer --tables $(tables_of HG001) --test-chroms 20:32000001- \
      --feature-sets harmonized evidence_vcf agnostic_vcf agnostic_vcf_rank evidence agnostic agnostic_rank \
      --config $CONFIG --out $A/transfer || return 1
  fi
  run capf figures --eval $A/eval --transfer $A/transfer --sources $T/*.feature_sources.tsv --out $A/figures
}

# --- call --------------------------------------------------------------------
do_call() {
  local s ok=0
  for s in HG002 HG005; do
    if tables_ready "$s"; then nb_note "$s tables already present"; continue; fi
    workflow/run_sample.sh config/samples.tsv "$s" || ok=1
  done
  return $ok
}

# --- external ----------------------------------------------------------------
do_external() {
  local s ok=0
  for s in HG002 HG005; do
    tables_ready "$s" || { nb_note "$s tables missing; external validation skipped"; ok=1; continue; }
    local A=results/analysis_external_$s
    [[ -s $A/external_metrics.tsv ]] && { nb_note "external $s already present"; continue; }
    run capf external --train $(tables_of HG001) --test $(tables_of "$s") \
      --feature-sets native agnostic_vcf agnostic_vcf_rank agnostic agnostic_rank \
      --config $CONFIG --out $A || ok=1
    run capf figures --external $A --out $A/figures || true
  done
  return $ok
}

# --- wgs ---------------------------------------------------------------------
do_wgs() {
  if [[ -s results/WGS/analysis/eval/metrics.tsv ]]; then
    nb_note "WGS analysis already present"; return 0
  fi
  workflow/run_wgs.sh
}

do_sim() {
  [[ -s results/simulation/simulation_summary.tsv ]] && { nb_note "simulation already present"; return 0; }
  run capf simulate --config config/simulation.yaml --jobs "$THREADS" --out results/simulation
}

has strat    && stage strat do_strat
has r2       && stage r2 do_r2
has call     && stage call do_call
has external && stage external do_external
has wgs      && stage wgs do_wgs
has sim      && stage sim do_sim

nb_note "run_all.sh finished; failed stages:${FAILED:- none}"
echo "[$(date)] done; failed stages:${FAILED:- none}"
