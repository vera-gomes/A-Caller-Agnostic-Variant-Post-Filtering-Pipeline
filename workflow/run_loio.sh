#!/usr/bin/env bash
# =============================================================================
# run_loio.sh — leave-one-individual-out validation and VQSR PASS baseline
#
# 1. For each of HG001, HG002 and HG005 (European, Ashkenazi Jewish and Han
#    Chinese ancestry), models are trained on chr20 of the other two and
#    applied to the held-out individual, separately for each caller, without
#    any label of the held-out individual (thresholds: quantile, the
#    label-free rule for new samples; inner_cv and conformal also reported).
# 2. The VQSR filter decision (FILTER = PASS at the 99.7% SNP / 99.0% indel
#    truth-sensitivity tranches) is added to the genome-wide GATK tables as a
#    fixed keep rule, next to VQSLOD, and the genome-wide GATK evaluation is
#    repeated (both FP_CA conventions).
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

export NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
source workflow/notebook.sh
CALLERS_L=${CALLERS_L:-"gatk freebayes bcftools octopus"}
IND=(HG001 HG002 HG005)
X=results/extra/loio
mkdir -p "$X"

nb_section "Leave-one-individual-out validation (chr20; HG001, HG002, HG005)"
for h in "${IND[@]}"; do
  trains=(); tests=()
  for c in $CALLERS_L; do
    for o in "${IND[@]}"; do
      [[ $o == "$h" ]] && continue
      trains+=("results/$o/chr20/tables/$c.tsv.gz")
    done
    tests+=("results/$h/chr20/tables/$c.tsv.gz")
  done
  run capf external --train "${trains[@]}" --test "${tests[@]}" --models LGB \
    --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal \
    --config config/default.yaml --out $X/heldout_$h
done

nb_section "VQSR PASS as a fixed rule (genome-wide GATK calls)"
run capf annotate-score --vcf results/comparison/vqsr/vqsr.norm.vcf.gz --filter-pass --name VQSR_PASS \
  --tables results/WGS/tables/gatk.chr*.tsv.gz
for fp in negative exclude; do
  run capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank \
    --models LGB --threshold-source conformal --fp-ca $fp --config config/wgs.yaml \
    --out results/extra/comparison/wgs_gatk_vqsr_pass_fpca_$fp
done
nb_note "leave-one-individual-out and VQSR PASS finished"
