#!/usr/bin/env bash
# =============================================================================
# run_wgs.sh — genome-wide analysis of existing whole-genome call sets
#
# Input: one unfiltered whole-genome VCF per caller for NA12878/HG001,
#   $WGS_DIR/NA12878.wgs.<caller>.vcf.gz   (caller = gatk freebayes bcftools octopus)
# No BAM is needed: features are the harmonised and context features.
#
# Steps
#   1. normalise each call set (left-align, split multi-allelic records);
#   2. label every call with RTG vcfeval (genotype match) against the GIAB
#      v4.2.1 HG001 benchmark, chr1-22, benchmark regions only;
#   3. build one feature table per caller and chromosome;
#   4. evaluate (train chr1-19, test chr20-22), cross-caller transfer, figures.
#
# Usage:
#   export REF=... REF_SDF=... WGS_DIR=~/postfilter/data/wgs
#   export TRUTH_VCF=.../HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
#   export TRUTH_BED=.../HG001_GRCh38_1_22_v4.2.1_benchmark.bed
#   workflow/run_wgs.sh
#
# Optional: THREADS (default 6), PARALLEL (chromosome tables built in
# parallel, default 2; each process needs about 1-2 GB), STRAT_DIR,
# STEPS (default "norm label tables analysis"), OUT (default results/WGS).
# =============================================================================
set -euo pipefail

REF=${REF:?"set REF"}; REF_SDF=${REF_SDF:?"set REF_SDF"}
WGS_DIR=${WGS_DIR:?"set WGS_DIR"}
TRUTH_VCF=${TRUTH_VCF:?"set TRUTH_VCF"}; TRUTH_BED=${TRUTH_BED:?"set TRUTH_BED"}
THREADS=${THREADS:-6}
PARALLEL=${PARALLEL:-2}
OUT=${OUT:-results/WGS}
CALLERS=${CALLERS:-"gatk freebayes bcftools octopus"}
STEPS=${STEPS:-"norm label tables analysis"}
CONFIG=${CONFIG:-config/wgs.yaml}
CHROMS=${CHROMS:-$(seq 1 22 | sed 's/^/chr/')}
AUTOSOMES=$(echo $CHROMS | tr ' ' ',')

mkdir -p "$OUT"/{norm,vcfeval,tables,analysis,logs}
exec > >(tee -a "$OUT/logs/run_wgs.log") 2>&1

NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
source "$(dirname "$0")/notebook.sh"
nb_section "run_wgs.sh — NA12878 whole genome ($STEPS)"
nb_kv callers "$CALLERS"
nb_kv threads "$THREADS"
for c in $CALLERS; do nb_file "$(readlink -f "$WGS_DIR/NA12878.wgs.$c.vcf.gz")"; done
nb_file "$TRUTH_VCF"; nb_file "$TRUTH_BED"; nb_file "$REF"
nb_versions

has_step() { [[ " $STEPS " == *" $1 "* ]]; }

# --- 1. normalisation --------------------------------------------------------
if has_step norm; then
  echo -e "\n### WGS 1. Normalisation" >> "$NOTEBOOK"
  for c in $CALLERS; do
    [[ -s "$OUT/norm/$c.vcf.gz.tbi" ]] && { nb_note "$c already normalised"; continue; }
    # Keep chr1-22 only: the benchmark covers chr1-22, and some call sets
    # contain records on alternate or decoy contigs (e.g. KN707631.1) that
    # are absent from the no-alt reference, which makes bcftools norm fail.
    rm -f "$OUT/norm/$c.vcf.gz" "$OUT/norm/$c.vcf.gz.tbi"
    run bash -c "set -o pipefail; bcftools view -t '$AUTOSOMES' '$WGS_DIR/NA12878.wgs.$c.vcf.gz' -Ou | bcftools norm -f '$REF' -m -any --check-ref s --threads $THREADS -Ou | bcftools sort -m 4G -T '$OUT/norm/tmp_$c' -Oz -o '$OUT/norm/$c.vcf.gz'"
    run tabix -f -p vcf "$OUT/norm/$c.vcf.gz"
    nb_kv "$c normalised records" "$(bcftools index -n "$OUT/norm/$c.vcf.gz")"
  done
fi

# --- 2. labelling ------------------------------------------------------------
if has_step label; then
  echo -e "\n### WGS 2. Labelling with vcfeval" >> "$NOTEBOOK"
  for c in $CALLERS; do
    outdir="$OUT/vcfeval/$c.genotype"
    [[ -d "$outdir" ]] && { nb_note "vcfeval $c already present"; continue; }
    run rtg RTG_MEM=8g vcfeval -b "$TRUTH_VCF" -c "$OUT/norm/$c.vcf.gz" -e "$TRUTH_BED" -t "$REF_SDF" \
      --all-records --output-mode=annotate --threads "$THREADS" -o "$outdir"
    { echo; echo "vcfeval summary, $c, whole genome (unfiltered calls):"; echo; echo '```';
      cat "$outdir/summary.txt" 2>/dev/null; echo '```'; } >> "$NOTEBOOK"
  done
fi

# --- 3. feature tables per chromosome ----------------------------------------
if has_step tables; then
  echo -e "\n### WGS 3. Feature tables (one per caller and chromosome)" >> "$NOTEBOOK"
  STRAT_ARGS=""
  if [[ -n "${STRAT_DIR:-}" && -s config/stratifications.tsv ]]; then
    while IFS=$'\t' read -r name file; do
      [[ "$name" == "name" || -z "$name" || "$name" == \#* ]] && continue
      STRAT_ARGS+=" --strat $name=$STRAT_DIR/$file"
    done < config/stratifications.tsv
  fi
  jobs_file="$OUT/logs/table_jobs.txt"
  : > "$jobs_file"
  for c in $CALLERS; do
    for chr in $CHROMS; do
      out="$OUT/tables/$c.$chr.tsv.gz"
      [[ -s "$out" ]] && continue
      echo "capf build-table --calls $OUT/vcfeval/$c.genotype/calls.vcf.gz --baseline $OUT/vcfeval/$c.genotype/baseline.vcf.gz --caller $c --sample-name NA12878 --chromosomes $chr --reference $REF$STRAT_ARGS --out $out" >> "$jobs_file"
    done
  done
  nb_kv "table jobs" "$(wc -l < "$jobs_file") (run $PARALLEL at a time; commands in $jobs_file)"
  run bash -c "xargs -P $PARALLEL -I{} bash -c '{}' < '$jobs_file'"
  for c in $CALLERS; do
    n=$(for f in "$OUT"/tables/$c.chr*.tsv.gz; do zcat "$f" | tail -n +2 | wc -l; done | awk '{s+=$1} END {print s}')
    nb_kv "$c labelled records (TP+FP), chr1-22" "$n"
  done
fi

# --- 4. analysis -------------------------------------------------------------
if has_step analysis; then
  echo -e "\n### WGS 4. Analysis" >> "$NOTEBOOK"
  { echo; echo "Configuration used:"; echo; echo '```yaml'; cat "$CONFIG"; echo '```'; } >> "$NOTEBOOK"
  A="$OUT/analysis"
  TABLES=(); MISSED=(); SOURCES=()
  for c in $CALLERS; do
    TABLES+=("$OUT/tables/$c.chr*.tsv.gz")
    MISSED+=("$OUT/tables/$c.chr*.missed_by_caller.json")
    SOURCES+=($OUT/tables/$c.chr*.feature_sources.tsv)
  done
  run capf audit-tags "${SOURCES[@]}" --out "$A/availability.tsv"
  run capf evaluate --tables "${TABLES[@]}" --missed "${MISSED[@]}" --config "$CONFIG" --out "$A/eval"
  run capf transfer --tables "${TABLES[@]}" --config "$CONFIG" --out "$A/transfer" \
    --feature-sets harmonized evidence_vcf agnostic_vcf agnostic_vcf_rank
  run capf figures --eval "$A/eval" --transfer "$A/transfer" --sources "${SOURCES[@]}" --out "$A/figures"
fi

nb_note "run_wgs.sh finished ($STEPS)"
