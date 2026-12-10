#!/usr/bin/env bash
# =============================================================================
# pack_tables.sh — archive the labelled feature tables for deposit (Zenodo).
#
# With these tables every analysis can be rerun from `capf evaluate`,
# `transfer`, `external`, ... without calling variants again (the exact
# commands are in reproduce/results/NOTEBOOK.md). The genome-wide tables are
# packed separately because of their size.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=${OUT:-$HOME/capf_tables}
mkdir -p "$OUT"
tar -cf "$OUT/capf_tables_chr20.tar" results/HG00*/chr20/tables
tar -cf "$OUT/capf_tables_wgs.tar" results/WGS/tables
(cd "$OUT" && md5sum capf_tables_*.tar > MD5SUMS && ls -lh)
