#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
verify() {
  sha256sum --quiet -c validation/checksums.sha256
  echo "PASS archived file checksums"
}
case "${1:-all}" in
  verify) verify ;;
  all)
    verify
    python scripts/analysis.py
    python scripts/validate.py --publication
    verify ;;
  results) python scripts/analysis.py ;;
  tables)
    python scripts/analysis.py
    python scripts/supplement.py
    python scripts/claims.py ;;
  figures) python scripts/publish_figures.py ;;
  manuscript)
    cd manuscript
    for pass in 1 2 3; do
      pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
    done
    ! grep -E 'undefined|Overfull|multiply defined' manuscript.log || exit 1 ;;
  *) echo 'Choose all, verify, results, tables, figures or manuscript' >&2; exit 2 ;;
esac
