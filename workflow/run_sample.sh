#!/usr/bin/env bash
# =============================================================================
# run_sample.sh: from a remote GIAB BAM to labelled call sets for 4 callers
#
# For one sample and one region (default chr20) this script:
#   1. streams the region from the remote BAM and downsamples it;
#   2. calls variants with GATK HaplotypeCaller, FreeBayes, BCFtools and
#      Octopus on the same alignments, keeping every record unfiltered;
#   3. normalises each call set (left-align, split multi-allelic records);
#   4. labels every call with RTG vcfeval (haplotype-aware, genotype match)
#      against the GIAB v4.2.1 benchmark restricted to the region;
#   5. builds the per-caller feature table with `capf build-table`.
#
# Usage:
#   workflow/run_sample.sh config/samples.tsv HG002
#
# The samples table (tab-separated, header required) has the columns:
#   sample  bam_url  fraction  truth_vcf  truth_bed
# where `fraction` is the samtools subsampling fraction (e.g. 0.15 turns a
# 300x BAM into ~45x; check real coverage with `samtools idxstats` first).
#
# Required environment variables (or edit the defaults below):
#   REF        GRCh38 FASTA with the same contig names as the BAMs
#              (e.g. GCA_000001405.15_GRCh38_no_alt_analysis_set.fna),
#              indexed with samtools faidx and with a GATK .dict
#   REF_SDF    RTG SDF of REF (create once: rtg format -o REF.sdf REF)
#   REGION     region to analyse (default chr20)
#   THREADS    threads (default 8)
#   OUT        output directory (default results)
#   STRAT_DIR  optional directory with GIAB stratification BEDs; the files
#              listed in config/stratifications.tsv are passed to capf
#   OCTOPUS    command that runs Octopus (default: conda run -n octopus octopus)
#   OCTOPUS_EXTRA  optional extra arguments for Octopus (e.g. additional
#              annotations; check `octopus --help` for the installed version)
#
#   CALLERS    callers to run (default: gatk freebayes bcftools octopus);
#              clair3 and deepvariant are also available (comparison)
#
# Tools (see environment.yml): samtools, bcftools, htslib, gatk4, freebayes,
# rtg-tools, this package (pip install -e .), and Octopus in its own
# environment (environment-octopus.yml).
# =============================================================================
set -euo pipefail

SAMPLES_TSV=${1:?"usage: $0 samples.tsv SAMPLE"}
SAMPLE=${2:?"usage: $0 samples.tsv SAMPLE"}

REF=${REF:?"set REF to the GRCh38 FASTA"}
REF_SDF=${REF_SDF:?"set REF_SDF to the RTG SDF of REF"}
REGION=${REGION:-chr20}
THREADS=${THREADS:-8}
OUT=${OUT:-results}
SEED=${SEED:-42}
OCTOPUS_EXTRA=${OCTOPUS_EXTRA:-}
# Octopus lives in its own conda environment (see environment-octopus.yml).
OCTOPUS=${OCTOPUS:-"conda run --no-capture-output -n octopus octopus"}
CALLERS=${CALLERS:-"gatk freebayes bcftools octopus"}

# --- read the sample row ----------------------------------------------------
row=$(awk -F'\t' -v s="$SAMPLE" 'NR>1 && $1==s' "$SAMPLES_TSV")
[[ -n "$row" ]] || { echo "sample $SAMPLE not found in $SAMPLES_TSV" >&2; exit 1; }
IFS=$'\t' read -r _ BAM_URL FRACTION TRUTH_VCF TRUTH_BED <<<"$row"

D="$OUT/$SAMPLE/$REGION"
mkdir -p "$D"/{bam,calls,norm,vcfeval,tables,logs}
LOG="$D/logs/run.log"
exec > >(tee -a "$LOG") 2>&1
echo "[$(date)] sample=$SAMPLE region=$REGION fraction=$FRACTION"

# Lab notebook (results/NOTEBOOK.md): every step, command, version and input.
NOTEBOOK=${NOTEBOOK:-$OUT/NOTEBOOK.md}
source "$(dirname "$0")/notebook.sh"
nb_section "run_sample.sh: $SAMPLE, $REGION"
nb_kv sample "$SAMPLE"
nb_kv region "$REGION"
nb_kv "subsampling fraction / seed" "$FRACTION / $SEED"
nb_kv threads "$THREADS"
nb_kv callers "$CALLERS"
nb_file "$BAM_URL"
nb_file "$REF"
nb_file "$TRUTH_VCF"
nb_file "$TRUTH_BED"
nb_versions

# --- 1. regional, downsampled BAM -------------------------------------------
BAM="$D/bam/$SAMPLE.$REGION.bam"
echo -e "\n### 1. Regional, downsampled BAM" >> "$NOTEBOOK"
if [[ ! -s "$BAM.bai" ]]; then
  # -s SEED.FRACTION: seed in the integer part, fraction after the point.
  frac_digits=${FRACTION#0.}
  run samtools view -@ "$THREADS" -b -s "${SEED}.${frac_digits}" -o "$BAM" "$BAM_URL" "$REGION"
  run samtools index "$BAM"
else
  nb_note "BAM already present, not regenerated"
fi
# GATK (and Octopus) need a read group with a sample name (@RG ... SM:).
# Some GIAB BAMs have none; add one if missing. Reads are unchanged, so calls
# already made by callers that do not need it remain valid.
if ! samtools view -H "$BAM" | grep -q $'^@RG.*\tSM:'; then
  nb_note "BAM has no read group with SM; adding @RG ID:$SAMPLE SM:$SAMPLE (reads unchanged)"
  run samtools addreplacerg -@ "$THREADS" -m overwrite_all \
    -r "ID:$SAMPLE" -r "SM:$SAMPLE" -r "PL:ILLUMINA" -r "LB:$SAMPLE" \
    -o "$BAM.rg.bam" "$BAM"
  mv "$BAM.rg.bam" "$BAM"
  run samtools index "$BAM"
fi
samtools idxstats "$BAM" | awk -v r="$REGION" '$1==r' > "$D/logs/idxstats.txt"
nb_kv "mapped reads in $REGION" "$(cut -f3 "$D/logs/idxstats.txt")"
nb_file "$BAM"

# --- 2. variant calling (raw, unfiltered) -----------------------------------
call_gatk() {
  run gatk --java-options "-Xmx8g" HaplotypeCaller -R "$REF" -I "$BAM" -L "$REGION" \
    -A StrandBiasBySample --native-pair-hmm-threads "$THREADS" \
    -O "$D/calls/gatk.vcf.gz"
}
call_freebayes() {
  run bash -c "set -o pipefail; freebayes -f '$REF' -r '$REGION' '$BAM' | bgzip -c > '$D/calls/freebayes.vcf.gz'"
}
call_bcftools() {
  run bash -c "set -o pipefail; bcftools mpileup -f '$REF' -r '$REGION' -a AD,ADF,ADR,DP,SP --threads $THREADS -Ou '$BAM' | bcftools call -mv -Oz -o '$D/calls/bcftools.vcf.gz'"
}
call_octopus() {
  # Octopus annotates FILTER but keeps the records; vcfeval --all-records
  # below evaluates them regardless of FILTER.
  # shellcheck disable=SC2086
  run $OCTOPUS -R "$REF" -I "$BAM" -T "$REGION" --threads "$THREADS" $OCTOPUS_EXTRA \
    -o "$D/calls/octopus.vcf.gz"
}

# Deep-learning callers used for comparison (block B). Neither needs root:
# Clair3 from bioconda (Illumina model shipped with the package) and the
# official DeepVariant image run with udocker (no Docker/Apptainer needed).
CLAIR3_ENV=${CLAIR3_ENV:-clair3}
UDOCKER=${UDOCKER:-$HOME/.local/bin/udocker}
DV_CONTAINER=${DV_CONTAINER:-dv}
call_clair3() {
  local c3
  c3=$(conda run -n "$CLAIR3_ENV" bash -c 'echo $CONDA_PREFIX')
  run conda run --no-capture-output -n "$CLAIR3_ENV" run_clair3.sh --bam_fn="$BAM" --ref_fn="$REF" \
    --threads="$THREADS" --platform=ilmn --model_path="$c3/bin/models/ilmn" \
    --output="$D/calls/clair3_out" --ctg_name="$REGION"
  cp "$D/calls/clair3_out/merge_output.vcf.gz" "$D/calls/clair3.vcf.gz"
}
call_deepvariant() {
  # paths inside the container: /work = repository root, /ref = REF directory
  run "$UDOCKER" run -v "$PWD:/work" -v "$(dirname "$REF"):/ref" "$DV_CONTAINER" \
    /opt/deepvariant/bin/run_deepvariant --model_type=WGS --ref="/ref/$(basename "$REF")" \
    --reads="/work/$BAM" --regions="$REGION" --num_shards="$THREADS" \
    --output_vcf="/work/$D/calls/deepvariant.vcf.gz" \
    --intermediate_results_dir="/work/$D/calls/dv_tmp"
}

echo -e "\n### 2. Variant calling (raw, unfiltered)" >> "$NOTEBOOK"
for c in $CALLERS; do
  if [[ ! -s "$D/calls/$c.vcf.gz" ]]; then
    echo "[$(date)] calling with $c"
    "call_$c"
  else
    nb_note "$c calls already present, not regenerated"
  fi
  nb_kv "$c raw records" "$(bcftools view -H "$D/calls/$c.vcf.gz" | wc -l)"
done

# --- 3. normalisation --------------------------------------------------------
echo -e "\n### 3. Normalisation" >> "$NOTEBOOK"
for c in $CALLERS; do
  run bash -c "set -o pipefail; bcftools norm -f '$REF' -m -any --check-ref s '$D/calls/$c.vcf.gz' -Ou | bcftools sort -Oz -o '$D/norm/$c.vcf.gz'"
  run tabix -f -p vcf "$D/norm/$c.vcf.gz"
  nb_kv "$c normalised records" "$(bcftools view -H "$D/norm/$c.vcf.gz" | wc -l)"
done

# --- 4. labelling with vcfeval ----------------------------------------------
echo -e "\n### 4. Labelling with vcfeval" >> "$NOTEBOOK"
# Benchmark regions restricted to the analysed region.
REGION_BED="$D/vcfeval/benchmark.$REGION.bed"
zcat -f "$TRUTH_BED" | awk -v r="$REGION" '$1==r' > "$REGION_BED"
nb_kv "benchmark bases in $REGION" "$(awk '{s+=$3-$2} END {print s}' "$REGION_BED")"

for c in $CALLERS; do
  for mode in genotype allele; do
    outdir="$D/vcfeval/$c.$mode"
    if [[ -d "$outdir" ]]; then
      nb_note "vcfeval $c ($mode) already present, not rerun"
      continue
    fi
    extra=()
    [[ "$mode" == "allele" ]] && extra+=(--squash-ploidy)
    run rtg vcfeval -b "$TRUTH_VCF" -c "$D/norm/$c.vcf.gz" -e "$REGION_BED" -t "$REF_SDF" \
      --all-records --output-mode=annotate --threads "$THREADS" "${extra[@]}" -o "$outdir"
    {
      echo
      echo "vcfeval summary, $c, $mode match (unfiltered calls):"
      echo
      echo '```'
      cat "$outdir/summary.txt" 2>/dev/null
      echo '```'
    } >> "$NOTEBOOK"
  done
done

# --- 5. feature tables -------------------------------------------------------
echo -e "\n### 5. Feature tables" >> "$NOTEBOOK"
STRAT_ARGS=()
if [[ -n "${STRAT_DIR:-}" && -s config/stratifications.tsv ]]; then
  while IFS=$'\t' read -r name file; do
    [[ "$name" == "name" || -z "$name" || "$name" == \#* ]] && continue
    STRAT_ARGS+=(--strat "$name=$STRAT_DIR/$file")
    nb_file "$STRAT_DIR/$file"
  done < config/stratifications.tsv
fi

for c in $CALLERS; do
  run capf build-table \
    --calls "$D/vcfeval/$c.genotype/calls.vcf.gz" \
    --baseline "$D/vcfeval/$c.genotype/baseline.vcf.gz" \
    --caller "$c" --sample-name "$SAMPLE" \
    --reference "$REF" --bam "$BAM" "${STRAT_ARGS[@]}" \
    --out "$D/tables/$c.tsv.gz"
  nb_kv "$c labelled records (TP+FP)" "$(( $(zcat "$D/tables/$c.tsv.gz" | wc -l) - 1 ))"
done

nb_note "run_sample.sh finished for $SAMPLE"
echo "[$(date)] done: $D/tables"
