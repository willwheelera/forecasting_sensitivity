#!/usr/bin/env bash
# Build notes/lmp_sensitivity.pdf quietly, then remove auxiliary files.
# Prints one line on success; on failure prints the LaTeX error and keeps the log.
# Usage: notes/build.sh   (works from any directory)
set -euo pipefail
cd "$(dirname "$0")"

if ! latexmk -pdf -interaction=nonstopmode -halt-on-error lmp_sensitivity.tex >/dev/null 2>&1; then
  echo "Build failed:" >&2
  grep -A3 '^!' lmp_sensitivity.log >&2 || true
  echo "Full log: notes/lmp_sensitivity.log" >&2
  exit 1
fi

grep 'undefined' lmp_sensitivity.log >&2 || true
latexmk -c lmp_sensitivity.tex >/dev/null 2>&1
rm -f lmp_sensitivity.bbl  # regenerated from references.bib on every build
echo "Built notes/lmp_sensitivity.pdf"
