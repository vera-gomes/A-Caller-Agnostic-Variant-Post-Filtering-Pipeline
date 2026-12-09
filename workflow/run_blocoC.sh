#!/usr/bin/env bash
# =============================================================================
# run_blocoC.sh — robustness to sequencing depth
#
# The HG002 chr20 BAM (~45x) is downsampled to ~30x and ~15x with samtools.
# The four study callers are run on each depth, calls are labelled against
# GIAB v4.2.1 and tabulated exactly as before, and the models trained on
# HG001 at ~45x are applied without retraining (thresholds: quantile, the
# label-free rule chosen for new samples; inner_cv and conformal reported).
#
# Downsampling uses a seed different from the one used to create the 45x BAM
# (samtools -s keeps reads by a hash of the read name and the seed: with the
# same seed, a second subsampling of an already subsampled BAM would keep
# almost every read).
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

DATA=${DATA:-$HOME/postfilter/data}
export REF=${REF:-$DATA/ref/GRCh38.fa}
export REF_SDF=${REF_SDF:-$DATA/ref/GRCh38.sdf}
export STRAT_DIR=${STRAT_DIR:-$DATA/strat}
export THREADS=${THREADS:-8}
DEPTHS=${DEPTHS:-"30x:0.667 15x:0.333"}
CALLERS_C=${CALLERS_C:-"gatk freebayes bcftools octopus"}
SRC=HG002
SRC_BAM=results/$SRC/chr20/bam/$SRC.chr20.bam
X=results/extra/blocoC
mkdir -p "$X"

export NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
source workflow/notebook.sh
nb_section "Bloco C — robustez à cobertura (HG002 chr20 subamostrado)"

# samples table with one row per depth (same truth set as HG002)
S=config/samples_depth.tsv
row=$(awk -F'\t' -v s="$SRC" 'NR>1 && $1==s' config/samples.tsv)
[[ -n "$row" ]] || { echo "HG002 not found in config/samples.tsv" >&2; exit 1; }
head -1 config/samples.tsv > "$S"
for d in $DEPTHS; do
  name=${SRC}_${d%%:*}; frac=${d##*:}
  echo "$row" | awk -F'\t' -v OFS='\t' -v n="$name" -v b="$SRC_BAM" -v f="$frac" '{$1=n; $2=b; $3=f; print}' >> "$S"
done
nb_file "$S"

mean_depth() {  # mean depth over chr20:30-31 Mb (a well-behaved 1 Mb window)
  samtools depth -a -r chr20:30000001-31000000 "$1" | awk '{s+=$3} END {printf "%.1f", s/NR}'
}
nb_kv "$SRC mean depth chr20:30-31Mb" "$(mean_depth "$SRC_BAM")"

T1=results/HG001/chr20/tables
for d in $DEPTHS; do
  name=${SRC}_${d%%:*}
  SEED=7 CALLERS="$CALLERS_C" REGION=chr20 run workflow/run_sample.sh "$S" "$name"
  nb_kv "$name mean depth chr20:30-31Mb" "$(mean_depth results/$name/chr20/bam/$name.chr20.bam)"
  tabs=(); trains=()
  for c in $CALLERS_C; do
    [[ -s results/$name/chr20/tables/$c.tsv.gz ]] || continue
    tabs+=("results/$name/chr20/tables/$c.tsv.gz"); trains+=("$T1/$c.tsv.gz")
  done
  run capf external --train "${trains[@]}" --test "${tabs[@]}" --models LGB \
    --feature-sets native agnostic_vcf agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal \
    --config config/default.yaml --out $X/external_$name
done
nb_note "Bloco C terminado"
