#!/usr/bin/env bash
# =============================================================================
# notebook.sh — automatic lab notebook for the Methods section.
#
# Sourced by run_sample.sh and run_analysis.sh. Everything is appended to a
# single Markdown file (default results/NOTEBOOK.md) that can be opened in any
# editor, kept under version control and copied into the manuscript:
#
#   nb_section "title"      a new heading with date and host
#   nb_note "text"          a free-text note
#   nb_kv key value         a "key: value" line (parameters, sample, region)
#   nb_file path            path, size, MD5 and modification date of a file
#   nb_versions             versions of every tool used
#   run cmd args...         log the exact command, run it, log duration/status
#
# Manual notes from the command line:
#   source workflow/notebook.sh
#   nb_note "Downloaded HG002 v4.2.1 benchmark on 2026-10-20"
# =============================================================================

NOTEBOOK=${NOTEBOOK:-results/NOTEBOOK.md}
mkdir -p "$(dirname "$NOTEBOOK")"
if [[ ! -s "$NOTEBOOK" ]]; then
  {
    echo "# Lab notebook: caller-agnostic post-filtering"
    echo
    echo "Written automatically by the workflow scripts. Manual notes added with nb_note"
    echo "appear as \"note:\" lines; edit freely, but keep the automatic records."
    echo "Each section records what was run, with which versions and on which files."
    echo
    echo "## Manual records (fill in by hand)"
    echo
    echo "- Reference FASTA (name, source URL, download date):"
    echo "- GIAB benchmark VCF/BED per sample (exact file names, version, URL, download date):"
    echo "- GIAB stratifications (version, files used):"
    echo "- Machine (CPU cores, RAM) used for calling and for the analyses:"
    echo "- Deviations from the workflow, failures and reruns (what and why):"
  } > "$NOTEBOOK"
fi

nb_section() {
  {
    echo
    echo "## $1"
    echo
    echo "- date: $(date '+%Y-%m-%d %H:%M:%S %Z')"
    echo "- host: $(hostname)  user: $(whoami)"
    echo "- working directory: $(pwd)"
    if git rev-parse --short HEAD >/dev/null 2>&1; then
      echo "- capf repository commit: $(git rev-parse --short HEAD)$(git diff --quiet || echo ' (uncommitted changes)')"
    fi
  } >> "$NOTEBOOK"
}

nb_note() { echo "- note: $*" >> "$NOTEBOOK"; }

nb_kv() { local k=$1; shift; echo "- $k: $*" >> "$NOTEBOOK"; }

nb_file() {
  local f=$1
  if [[ "$f" == ftp://* || "$f" == http*://* ]]; then
    echo "- remote file: \`$f\`" >> "$NOTEBOOK"
    return
  fi
  if [[ -e "$f" ]]; then
    local size md5 mod
    size=$(du -h "$f" | cut -f1)
    md5=$(md5sum "$f" | cut -d' ' -f1)
    mod=$(date -r "$f" '+%Y-%m-%d')
    echo "- file: \`$f\`  size: $size  md5: \`$md5\`  modified: $mod" >> "$NOTEBOOK"
  else
    echo "- file: \`$f\`  (not found)" >> "$NOTEBOOK"
  fi
}

nb_versions() {
  {
    echo
    echo "Tool versions:"
    echo
    echo '```'
    echo "python: $(python --version 2>&1)"
    echo "capf: $(capf --version 2>&1)"
    python - <<'PY' 2>/dev/null
import importlib
for m in ("numpy", "pandas", "scipy", "sklearn", "lightgbm", "pysam", "matplotlib"):
    try:
        print(f"{m}: {importlib.import_module(m).__version__}")
    except Exception:
        print(f"{m}: not installed")
PY
    _v() { command -v "$1" >/dev/null 2>&1 && "$@" 2>/dev/null | head -2 | tr '\n' ' ' || echo "not found"; }
    echo "samtools: $(_v samtools --version)"
    echo "bcftools/htslib: $(_v bcftools --version)"
    echo "gatk: $(gatk --version 2>/dev/null | grep -m1 -i 'gatk' || echo 'not found')"
    echo "freebayes: $(freebayes --version 2>/dev/null || echo 'not found')"
    echo "octopus: $(${OCTOPUS:-octopus} --version 2>/dev/null | head -1 || echo 'not found')"
    echo "rtg: $(rtg version 2>/dev/null | head -1 || echo 'not found')"
    echo "conda env: ${CONDA_DEFAULT_ENV:-none}"
    echo '```'
  } >> "$NOTEBOOK"
  # Full, exact environment for the supplementary material.
  if command -v conda >/dev/null && [[ -n "${CONDA_DEFAULT_ENV:-}" ]]; then
    conda env export --no-builds > "$(dirname "$NOTEBOOK")/environment.${CONDA_DEFAULT_ENV}.lock.yml" 2>/dev/null \
      && echo "- exact environment: \`$(dirname "$NOTEBOOK")/environment.${CONDA_DEFAULT_ENV}.lock.yml\`" >> "$NOTEBOOK"
  fi
}

run() {
  # Runs a command and logs it. Never changes the caller's shell options:
  # a failing command is recorded with its exit status and returned, but it
  # does not close an interactive shell (or the tmux session it runs in).
  local start end status had_e=""
  [[ $- == *e* ]] && had_e=1
  start=$(date +%s)
  {
    echo
    echo '```bash'
    if [[ "$1" == "bash" && "${2:-}" == "-c" ]]; then
      echo "$3"            # pipelines: log the command line as written
    else
      local out="" a
      for a in "$@"; do
        if [[ "$a" =~ ^[A-Za-z0-9_./:=,@+-]+$ ]]; then out+="$a "; else out+="'$a' "; fi
      done
      echo "${out% }"
    fi
    echo '```'
  } >> "$NOTEBOOK"
  set +e
  "$@"
  status=$?
  [[ -n "$had_e" ]] && set -e
  end=$(date +%s)
  echo "- finished: $(date '+%Y-%m-%d %H:%M:%S'), duration $(( (end - start) / 60 )) min $(( (end - start) % 60 )) s, exit status $status" >> "$NOTEBOOK"
  return $status
}
