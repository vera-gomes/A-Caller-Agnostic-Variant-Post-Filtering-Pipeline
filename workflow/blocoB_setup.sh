#!/usr/bin/env bash
# =============================================================================
# blocoB_setup.sh — prepare the comparison with existing filters and callers
#
#   1. VQSR resources (Broad hg38 bundle, HTTPS) for GATK VariantRecalibrator
#   2. GATK CNN filter: short test of NVScoreVariants (1D and 2D)
#      on 1 Mb of the HG001 chr20 GATK calls (they need a Python environment
#      that the bioconda GATK package may not provide)
#   3. Clair3 (Illumina model) in its own conda environment, short test
#   4. DeepVariant from bioconda (no Docker/Apptainer on this machine), test
#   5. contig naming of the reference, the resources and the WGS GATK VCF
#
# Nothing here is an analysis; every step only checks feasibility and logs
# the outcome (and versions) in results/NOTEBOOK.md. Failures are recorded
# and the script continues.
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

DATA=${DATA:-$HOME/postfilter/data}
REF=${REF:-$DATA/ref/GRCh38.fa}
WGS_DIR=${WGS_DIR:-$DATA/wgs}
RES=${RES:-$DATA/vqsr}
THREADS=${THREADS:-8}
TEST_REGION=${TEST_REGION:-chr20:10000001-11000000}
D1=results/HG001/chr20
T=results/blocoB_setup
mkdir -p "$RES" "$T"
export HTS_CA_BUNDLE=${HTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}

NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
source workflow/notebook.sh
nb_section "Bloco B — preparação (viabilidade das ferramentas)"

# --- 1. VQSR resources -------------------------------------------------------
BUNDLE=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0
for f in hapmap_3.3.hg38.vcf.gz 1000G_omni2.5.hg38.vcf.gz \
         1000G_phase1.snps.high_confidence.hg38.vcf.gz \
         Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
         Axiom_Exome_Plus.genotypes.all_populations.poly.hg38.vcf.gz; do
  for x in "" .tbi; do
    [[ -s "$RES/$f$x" ]] || run curl -sSfL -o "$RES/$f$x" "$BUNDLE/$f$x"
  done
  nb_file "$RES/$f"
done

# --- 5. contig names ---------------------------------------------------------
{
  echo
  echo "contig names (first 3):"
  echo '```'
  echo "reference: $(cut -f1 "$REF.fai" | head -3 | xargs)"
  echo "hapmap:    $(tabix -l "$RES/hapmap_3.3.hg38.vcf.gz" | head -3 | xargs)"
  echo "WGS gatk:  $(tabix -l "$WGS_DIR/NA12878.wgs.gatk.vcf.gz" 2>/dev/null | head -3 | xargs)"
  echo "WGS gatk header contigs: $(bcftools view -h "$WGS_DIR/NA12878.wgs.gatk.vcf.gz" | grep -c '^##contig')"
  echo "reference contigs: $(wc -l < "$REF.fai")"
  echo '```'
} >> "$NOTEBOOK"

# --- 2. GATK CNN filters -----------------------------------------------------
# CNNScoreVariants was removed in GATK 4.6.1.0; NVScoreVariants is the
# official replacement ("virtually identical results"). 1D: VCF annotations
# and reference; 2D: also the read pileup (BAM).
GV="$D1/norm/gatk.vcf.gz"
run bash -c "gatk NVScoreVariants -V '$GV' -R '$REF' -L '$TEST_REGION' -O '$T/nv1d.vcf.gz' > '$T/nv1d.log' 2>&1"
run bash -c "gatk NVScoreVariants -V '$GV' -R '$REF' -I '$D1/bam/HG001.chr20.bam' --tensor-type read_tensor -L '$TEST_REGION' -O '$T/nv2d.vcf.gz' > '$T/nv2d.log' 2>&1"
for l in nv1d nv2d; do
  { echo; echo "$l (last lines):"; echo '```'; tail -n 6 "$T/$l.log"; echo '```'; } >> "$NOTEBOOK"
done

# --- 3. Clair3 ---------------------------------------------------------------
if ! conda env list | grep -q '^clair3 '; then
  run mamba create -y -q -n clair3 -c conda-forge -c bioconda clair3-illumina
fi
C3=$(conda run -n clair3 bash -c 'echo $CONDA_PREFIX')
nb_kv "clair3 version" "$(conda run -n clair3 run_clair3.sh --version 2>&1 | tail -1)"
nb_kv "clair3 Illumina model" "$(ls -d "$C3"/bin/models/ilmn 2>/dev/null || echo 'not found')"
printf '%s\t10000000\t11000000\n' "${TEST_REGION%%:*}" > "$T/test.bed"
run conda run --no-capture-output -n clair3 run_clair3.sh --bam_fn="$D1/bam/HG001.chr20.bam" --ref_fn="$REF" \
  --threads="$THREADS" --platform=ilmn --model_path="$C3/bin/models/ilmn" --output="$T/clair3_test" \
  --bed_fn="$T/test.bed"
nb_kv "clair3 test calls" "$(bcftools view -H "$T/clair3_test/merge_output.vcf.gz" 2>/dev/null | wc -l)"

# --- 4. DeepVariant ----------------------------------------------------------
if ! conda env list | grep -q '^deepvariant '; then
  run mamba create -y -q -n deepvariant -c conda-forge -c bioconda deepvariant
fi
nb_kv "deepvariant scripts" "$(conda run -n deepvariant bash -c 'ls $CONDA_PREFIX/bin | grep -iE "deepvariant|dv_" | xargs' 2>&1 | tail -1)"

nb_note "Bloco B preparação terminada"
