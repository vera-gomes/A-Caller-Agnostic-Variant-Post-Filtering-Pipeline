#!/usr/bin/env bash
# =============================================================================
# setup_gatk_python_deepvariant.sh — GATK Python environment (NVScoreVariants) and the
# DeepVariant WGS model, each tested on 1 Mb of HG001 chr20.
#
# NVScoreVariants (replacement of CNNScoreVariants since GATK 4.6.1.0) runs a
# Python package that the bioconda GATK does not include. The official route
# is the conda environment shipped with the GATK release (gatkcondaenv.yml +
# gatkPythonPackageArchive.zip), created here as the environment "gatk".
# DeepVariant from bioconda does not include the model; the WGS savedmodel is
# downloaded from the public DeepVariant bucket over HTTPS.
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

DATA=${DATA:-$HOME/postfilter/data}
REF=${REF:-$DATA/ref/GRCh38.fa}
THREADS=${THREADS:-8}
GATK_VERSION=${GATK_VERSION:-4.6.2.0}
DV_VERSION=${DV_VERSION:-1.10.0}
T=results/tool_tests
TOOLS=$DATA/tools
mkdir -p "$T" "$TOOLS"
export HTS_CA_BUNDLE=${HTS_CA_BUNDLE:-/etc/ssl/certs/ca-certificates.crt}

NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
source workflow/notebook.sh
nb_section "Comparison tools: GATK Python environment and DeepVariant model"

# --- 1. GATK Python environment ---------------------------------------------
if ! conda env list | grep -q '^gatk '; then
  Z="$TOOLS/gatk-$GATK_VERSION.zip"
  [[ -s "$Z" ]] || run curl -sSfL -o "$Z" \
    "https://github.com/broadinstitute/gatk/releases/download/$GATK_VERSION/gatk-$GATK_VERSION.zip"
  run unzip -o -q "$Z" "gatk-$GATK_VERSION/gatkcondaenv.yml" "gatk-$GATK_VERSION/gatkPythonPackageArchive.zip" -d "$TOOLS"
  # the yml installs the archive with a path relative to the yml directory
  run bash -c "cd '$TOOLS/gatk-$GATK_VERSION' && mamba env create -q -n gatk -f gatkcondaenv.yml"
fi
nb_kv "gatk python env" "$(conda run -n gatk python -c 'import scorevariants, torch; print(\"scorevariants ok, torch\", torch.__version__)' 2>&1 | tail -1)"

# test: the bioconda GATK jar, with the Python of the "gatk" environment first in PATH
GPY=$(conda run -n gatk bash -c 'echo $CONDA_PREFIX')/bin
[[ -s "$T/test.vcf.gz" ]] || { bcftools view -r chr20:10000001-11000000 results/HG001/chr20/norm/gatk.vcf.gz -Oz -o "$T/test.vcf.gz" && tabix -f "$T/test.vcf.gz"; }
run bash -c "PATH='$GPY':\$PATH gatk NVScoreVariants -V '$T/test.vcf.gz' -R '$REF' -O '$T/nv1d.vcf.gz' > '$T/nv1d.log' 2>&1"
run bash -c "PATH='$GPY':\$PATH gatk NVScoreVariants -V '$T/test.vcf.gz' -R '$REF' -I results/HG001/chr20/bam/HG001.chr20.bam --tensor-type read_tensor -O '$T/nv2d.vcf.gz' > '$T/nv2d.log' 2>&1"
for l in nv1d nv2d; do
  { echo; echo "$l:"; echo '```'; tail -n 3 "$T/$l.log";
    bcftools view -H "$T/$l.vcf.gz" 2>/dev/null | head -1 | cut -f8 | tr ';' '\n' | grep -i cnn; echo '```'; } >> "$NOTEBOOK"
done

# --- 2. DeepVariant model ----------------------------------------------------
M="$DATA/deepvariant/$DV_VERSION/wgs"
if [[ ! -s "$M/saved_model.pb" ]]; then
  mkdir -p "$M"
  run python - "$DV_VERSION" "$M" <<'PY'
import json, os, sys, urllib.request
ver, dest = sys.argv[1], sys.argv[2]
prefix = f"models/DeepVariant/{ver}/savedmodels/deepvariant.wgs.savedmodel/"
url = f"https://storage.googleapis.com/storage/v1/b/deepvariant/o?prefix={prefix}"
items = json.load(urllib.request.urlopen(url)).get("items", [])
if not items:
    sys.exit(f"no model files under gs://deepvariant/{prefix}")
for it in items:
    rel = it["name"][len(prefix):]
    if not rel or rel.endswith("/"):
        continue
    out = os.path.join(dest, rel)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    urllib.request.urlretrieve(f"https://storage.googleapis.com/deepvariant/{it['name']}", out)
    print(rel, os.path.getsize(out))
PY
fi
nb_kv "deepvariant model files" "$(find "$M" -type f | wc -l) in $M"
{ echo; echo "dv_make_examples.py --help (first lines):"; echo '```';
  conda run -n deepvariant dv_make_examples.py --help 2>&1 | head -25; echo '```'; } >> "$NOTEBOOK"

# test on 1 Mb
DV="$T/dv_test"; mkdir -p "$DV"
run conda run --no-capture-output -n deepvariant dv_make_examples.py --cores "$THREADS" --ref "$REF" \
  --reads results/HG001/chr20/bam/HG001.chr20.bam --sample HG001 --regions chr20:10000001-11000000 \
  --examples "$DV/examples" --logdir "$DV/logs"
run conda run --no-capture-output -n deepvariant dv_call_variants.py --cores "$THREADS" --sample HG001 \
  --examples "$DV/examples" --model "$M" --outfile "$DV/calls.tfrecord.gz"
run conda run --no-capture-output -n deepvariant dv_postprocess_variants.py --ref "$REF" \
  --infile "$DV/calls.tfrecord.gz" --outfile "$DV/HG001.test.vcf.gz"
nb_kv "deepvariant test calls" "$(bcftools view -H "$DV/HG001.test.vcf.gz" 2>/dev/null | wc -l)"

nb_note "GATK Python environment and DeepVariant model: finished"
