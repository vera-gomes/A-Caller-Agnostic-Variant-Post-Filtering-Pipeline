#!/usr/bin/env bash
# =============================================================================
# collect_results.sh — copy the summary result files used by the manuscript
# into reproduce/results/ (a few MB, kept in the repository).
#
# Only summaries are copied: metrics, contrasts, transfer/external metrics,
# learning curves, importance, simulation summary, vcfeval summaries, VQSR
# tranches, feature availability and run_info.json files. Predictions,
# out-of-fold scores and feature tables are not (see pack_tables.sh).
# Superseded runs (transfer_old, *_semstrat) are skipped.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
SRC=${1:-results}
DST=${2:-reproduce/results}
DST=$(mkdir -p "$DST" && cd "$DST" && pwd)   # absolute, so it survives the cd below
rm -rf "${DST:?}"/*
LIST=$(mktemp)
cd "$SRC"
# find may report unreadable or dangling entries; that must not stop the copy
{ find . -type f \( -name "metrics.tsv" -o -name "external_metrics.tsv" -o -name "transfer_metrics.tsv" \
  -o -name "contrasts.tsv" -o -name "learning_curve.tsv" -o -name "importance.tsv" \
  -o -name "shift_diagnostics.tsv" -o -name "fp_ca_counts.tsv" -o -name "simulation_summary.tsv" \
  -o -name "availability.tsv" -o -name "summary.txt" -o -name "*.tranches" -o -name "run_info.json" \
  -o -name "samples_depth.tsv" \) \
  2>/dev/null || true; } | { grep -v -E "_old/|_semstrat/|/figures/|blocoB_setup/" || true; } | sort > "$LIST"
[[ -s "$LIST" ]] || { echo "no result files found under $SRC" >&2; exit 1; }
while read -r f; do mkdir -p "$DST/$(dirname "$f")"; cp "$f" "$DST/$f"; done < "$LIST"
cp NOTEBOOK.md "$DST/" 2>/dev/null || true
cp environment.*.lock.yml "$DST/" 2>/dev/null || true
(cd "$DST" && find . -type f ! -name MD5SUMS | sort | xargs md5sum > MD5SUMS)
echo "copied $(wc -l < "$LIST") result files to $DST ($(du -sh "$DST" | cut -f1))"
rm -f "$LIST"
