#!/usr/bin/env bash
# =============================================================================
# run_analysis.sh — every analysis reported in the manuscript, in order.
#
# Prerequisite: workflow/run_sample.sh has been run for every sample, so that
# results/<SAMPLE>/<REGION>/tables/<caller>.tsv.gz exist.
#
# Usage:
#   TRAIN=HG001 TEST="HG002 HG005" REGION=chr20 workflow/run_analysis.sh
#
# Outputs (under results/analysis/):
#   availability.tsv   canonical-feature availability per caller (Table 1)
#   eval/              within-sample evaluation, ablation, baselines, audit
#   transfer/          cross-caller transfer
#   external_<S>/      training sample -> test sample S
#   figures/           all figures with their source tables
# =============================================================================
set -euo pipefail

TRAIN=${TRAIN:-HG001}
TEST=${TEST:-"HG002 HG005"}
REGION=${REGION:-chr20}
CONFIG=${CONFIG:-config/default.yaml}
RESULTS=${RESULTS:-results}
OUT="$RESULTS/analysis"
CALLERS=${CALLERS:-"gatk freebayes bcftools octopus"}
mkdir -p "$OUT"

NOTEBOOK=${NOTEBOOK:-$RESULTS/NOTEBOOK.md}
source "$(dirname "$0")/notebook.sh"
nb_section "run_analysis.sh — train $TRAIN, test $TEST, $REGION"
nb_kv "configuration" "$CONFIG"
nb_file "$CONFIG"
{ echo; echo "Configuration used:"; echo; echo '```yaml'; cat "$CONFIG"; echo '```'; } >> "$NOTEBOOK"
nb_versions

tables() { for c in $CALLERS; do echo "$RESULTS/$1/$REGION/tables/$c.tsv.gz"; done; }
missed() { for c in $CALLERS; do echo "$RESULTS/$1/$REGION/tables/$c.missed_by_caller.json"; done; }
sources() { for c in $CALLERS; do echo "$RESULTS/$1/$REGION/tables/$c.feature_sources.tsv"; done; }

# 1. Which canonical features each caller supplies, and from which tag.
run capf audit-tags $(sources "$TRAIN") --out "$OUT/availability.tsv" > "$OUT/availability.txt"
{ echo; echo '```'; cat "$OUT/availability.txt"; echo '```'; } >> "$NOTEBOOK"

# 2. Within-sample evaluation: feature-set ablation x models x baselines,
#    per-variant audit and paired statistics.
run capf evaluate --tables $(tables "$TRAIN") --missed $(missed "$TRAIN") \
  --config "$CONFIG" --out "$OUT/eval"

# 3. Cross-caller transfer. Callers share most true variants, so training and
#    test records must come from different regions. With chr20 only, the
#    default holds out the second half of chr20 (GRCh38 chr20 is 64.4 Mb).
HOLDOUT=${HOLDOUT:-"20:32000001-"}
run capf transfer --tables $(tables "$TRAIN") --test-chroms $HOLDOUT \
  --config "$CONFIG" --out "$OUT/transfer"

# 4. External validation on other individuals.
for s in $TEST; do
  run capf external --train $(tables "$TRAIN") --test $(tables "$s") \
    --config "$CONFIG" --out "$OUT/external_$s"
done

# 5. Figures.
first_test=${TEST%% *}
run capf figures --eval "$OUT/eval" \
  --transfer "$OUT/transfer" \
  --external "$OUT/external_$first_test" \
  --sources $(sources "$TRAIN") --out "$OUT/figures"

nb_note "run_analysis.sh finished; outputs in $OUT"
