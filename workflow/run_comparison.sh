#!/usr/bin/env bash
# =============================================================================
# run_comparison.sh — comparison with existing filters and deep-learning callers
#
# Stages (STAGES="vqsr nvwgs nv dlcall analysis" by default; each can be rerun):
#   vqsr      GATK VQSR on the genome-wide GATK call set (HG001); VQSLOD is
#             added to the genome-wide GATK tables as an untrained baseline
#   nvwgs     NVScoreVariants 1D (VCF and reference only; no BAM is available
#             genome-wide) on the same call set; CNN_1D added to the tables
#   nv        GATK NVScoreVariants (replacement of CNNScoreVariants) 1D and
#             2D on the chr20 GATK calls of HG001, HG002 and HG005; CNN_1D and
#             CNN_2D are added to the chr20 GATK tables
#   dlcall    Clair3 and DeepVariant on chr20 of DL_SAMPLES (default HG001
#             HG002), labelled and tabulated exactly like the other callers
#   analysis  evaluation with the new baselines, external validation, and
#             transfer of a model trained on the four study callers to the
#             two unseen callers
#
# Thresholds follow the rules chosen after block A: split conformal within a
# sample, quantile matching (label-free) on a new sample or caller.
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

DATA=${DATA:-$HOME/postfilter/data}
export REF=${REF:-$DATA/ref/GRCh38.fa}
export REF_SDF=${REF_SDF:-$DATA/ref/GRCh38.sdf}
export STRAT_DIR=${STRAT_DIR:-$DATA/strat}
WGS_DIR=${WGS_DIR:-$DATA/wgs}
RES=${RES:-$DATA/vqsr}
export THREADS=${THREADS:-8}
STAGES=${STAGES:-"vqsr nvwgs nv dlcall analysis"}
DL_SAMPLES=${DL_SAMPLES:-"HG001 HG002"}
GATK_PY=${GATK_PY:-$(conda run -n gatk bash -c 'echo $CONDA_PREFIX' 2>/dev/null)/bin}
B=results/comparison
X=results/extra/comparison
mkdir -p "$B" "$X"
export HTS_CA_BUNDLE=${HTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}

export NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
source workflow/notebook.sh
has() { [[ " $STAGES " == *" $1 "* ]]; }

# --- vqsr ---------------------------------------------------------------------
if has vqsr; then
  nb_section "Comparison: VQSR on the genome-wide GATK calls (HG001)"
  nb_note "VQSR training resources: HapMap 3.3, Omni 2.5, 1000G phase 1 (SNPs); Mills and Axiom Exome Plus (indels). They do not use the GIAB labels; HapMap and Omni include NA12878 genotypes, as in routine use of VQSR."
  V=$B/vqsr; mkdir -p "$V"
  AUTOS=$(printf 'chr%s,' $(seq 1 22)); AUTOS=${AUTOS%,}
  # The genome-wide call set was produced on a GRCh38 build with alt/decoy
  # contigs; keep chr1-22 and take the contig header from our reference so
  # that GATK accepts the sequence dictionary.
  if [[ ! -s $V/input.vcf.gz.tbi ]]; then
    run bash -c "set -o pipefail; bcftools view -t '$AUTOS' '$WGS_DIR/NA12878.wgs.gatk.vcf.gz' -Ou | bcftools reheader --fai '$REF.fai' | bcftools view -Oz -o '$V/input.vcf.gz' && tabix -f -p vcf '$V/input.vcf.gz'"
  fi
  if [[ ! -s $V/snp.recal ]]; then
    run gatk --java-options "-Xmx10g" VariantRecalibrator -R "$REF" -V "$V/input.vcf.gz" -mode SNP \
      --resource:hapmap,known=false,training=true,truth=true,prior=15 "$RES/hapmap_3.3.hg38.vcf.gz" \
      --resource:omni,known=false,training=true,truth=true,prior=12 "$RES/1000G_omni2.5.hg38.vcf.gz" \
      --resource:1000G,known=false,training=true,truth=false,prior=10 "$RES/1000G_phase1.snps.high_confidence.hg38.vcf.gz" \
      -an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR -an DP \
      -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0 \
      -O "$V/snp.recal" --tranches-file "$V/snp.tranches"
  fi
  if [[ ! -s $V/indel.recal ]]; then
    run gatk --java-options "-Xmx10g" VariantRecalibrator -R "$REF" -V "$V/input.vcf.gz" -mode INDEL \
      --resource:mills,known=false,training=true,truth=true,prior=12 "$RES/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" \
      --resource:axiomPoly,known=false,training=true,truth=false,prior=10 "$RES/Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz" \
      -an QD -an DP -an FS -an SOR -an ReadPosRankSum -an MQRankSum --max-gaussians 4 \
      -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0 \
      -O "$V/indel.recal" --tranches-file "$V/indel.tranches"
  fi
  run gatk --java-options "-Xmx8g" ApplyVQSR -R "$REF" -V "$V/input.vcf.gz" -mode SNP \
    --recal-file "$V/snp.recal" --tranches-file "$V/snp.tranches" --truth-sensitivity-filter-level 99.7 \
    -O "$V/snp_applied.vcf.gz"
  run gatk --java-options "-Xmx8g" ApplyVQSR -R "$REF" -V "$V/snp_applied.vcf.gz" -mode INDEL \
    --recal-file "$V/indel.recal" --tranches-file "$V/indel.tranches" --truth-sensitivity-filter-level 99.0 \
    -O "$V/vqsr.vcf.gz"
  run bash -c "set -o pipefail; bcftools norm -f '$REF' -m -any --check-ref s '$V/vqsr.vcf.gz' -Oz -o '$V/vqsr.norm.vcf.gz'"
  run capf annotate-score --vcf "$V/vqsr.norm.vcf.gz" --tags VQSLOD --tables results/WGS/tables/gatk.chr*.tsv.gz
fi

# --- nvwgs --------------------------------------------------------------------
if has nvwgs; then
  nb_section "Comparison: NVScoreVariants 1D on the genome-wide GATK calls (HG001)"
  V=$B/vqsr; N=$B/nv/WGS; mkdir -p "$N"
  [[ -s $V/input.vcf.gz.tbi ]] || { echo "run the vqsr stage first (input.vcf.gz)" >&2; exit 1; }
  if [[ ! -s $N/1d.vcf.gz ]]; then
    run bash -c "PATH='$GATK_PY':\$PATH gatk NVScoreVariants -V '$V/input.vcf.gz' -R '$REF' -O '$N/1d.vcf.gz' > '$N/1d.log' 2>&1"
  fi
  run bash -c "set -o pipefail; bcftools norm -f '$REF' -m -any --check-ref s '$N/1d.vcf.gz' -Oz -o '$N/1d.norm.vcf.gz'"
  run capf annotate-score --vcf "$N/1d.norm.vcf.gz" --tags CNN_1D --tables results/WGS/tables/gatk.chr*.tsv.gz
fi

# --- nv -----------------------------------------------------------------------
if has nv; then
  nb_section "Comparison: NVScoreVariants (CNN 1D and 2D), chr20 GATK calls"
  for s in HG001 HG002 HG005; do
    D=results/$s/chr20; N=$B/nv/$s; mkdir -p "$N"
    for k in 1d 2d; do
      [[ -s $N/$k.vcf.gz ]] && { nb_note "$s $k already present"; continue; }
      extra=(); [[ $k == 2d ]] && extra=(-I "$D/bam/$s.chr20.bam" --tensor-type read_tensor)
      run bash -c "PATH='$GATK_PY':\$PATH gatk NVScoreVariants -V '$D/norm/gatk.vcf.gz' -R '$REF' ${extra[*]} -O '$N/$k.vcf.gz' > '$N/$k.log' 2>&1"
    done
    run capf annotate-score --vcf "$N/1d.vcf.gz" --tags CNN_1D --tables "$D/tables/gatk.tsv.gz"
    run capf annotate-score --vcf "$N/2d.vcf.gz" --tags CNN_2D --tables "$D/tables/gatk.tsv.gz"
  done
fi

# --- dlcall -------------------------------------------------------------------
if has dlcall; then
  nb_section "Comparison: Clair3 and DeepVariant calls (chr20)"
  for s in $DL_SAMPLES; do
    CALLERS="deepvariant clair3" REGION=chr20 run workflow/run_sample.sh config/samples.tsv "$s"
  done
fi

# --- analysis -----------------------------------------------------------------
if has analysis; then
  nb_section "Comparison: analysis"
  T=results/HG001/chr20/tables
  # 1. genome-wide GATK: model vs VQSR (VQSLOD baseline), conformal thresholds
  run capf evaluate --tables 'results/WGS/tables/gatk.chr*.tsv.gz' --feature-sets native agnostic_vcf_rank \
    --models LGB --threshold-source conformal --config config/wgs.yaml --out $X/wgs_gatk_vqsr
  # 2. chr20 GATK, HG001: model vs CNN 1D/2D
  run capf evaluate --tables $T/gatk.tsv.gz --feature-sets native agnostic agnostic_rank \
    --models LGB --threshold-source conformal --config config/default.yaml --out $X/chr20_gatk_cnn
  # 3. HG002/HG005: model trained on HG001 vs CNN, quantile and other rules
  for s in HG002 HG005; do
    run capf external --train $T/gatk.tsv.gz --test results/$s/chr20/tables/gatk.tsv.gz --models LGB \
      --feature-sets native agnostic agnostic_rank --thresholds inner_cv quantile conformal \
      --config config/default.yaml --out $X/external_gatk_cnn_$s
  done
  # 4. deep-learning callers: within-caller evaluation (HG001) ...
  have_dl=()
  for c in clair3 deepvariant; do [[ -s $T/$c.tsv.gz ]] && have_dl+=("$T/$c.tsv.gz"); done
  if (( ${#have_dl[@]} )); then
    run capf evaluate --tables "${have_dl[@]}" --feature-sets native agnostic agnostic_rank evidence \
      --models LGB --threshold-source conformal --config config/default.yaml --out $X/chr20_dl_within
    # ... transfer from the four study callers to the unseen callers ...
    run capf transfer --tables $T/gatk.tsv.gz $T/freebayes.tsv.gz $T/bcftools.tsv.gz $T/octopus.tsv.gz "${have_dl[@]}" \
      --test-chroms 20:32000001- --feature-sets agnostic agnostic_rank evidence --models LGB \
      --sources gatk+freebayes+bcftools+octopus --config config/default.yaml --out $X/transfer_unseen
    # ... and external validation on HG002 (same caller, HG001 -> HG002)
    for c in clair3 deepvariant; do
      [[ -s $T/$c.tsv.gz && -s results/HG002/chr20/tables/$c.tsv.gz ]] || continue
      run capf external --train $T/$c.tsv.gz --test results/HG002/chr20/tables/$c.tsv.gz --models LGB \
        --feature-sets native agnostic agnostic_rank evidence --thresholds inner_cv quantile conformal \
        --config config/default.yaml --out $X/external_${c}_HG002
    done
  fi
  nb_note "comparison finished"
fi
