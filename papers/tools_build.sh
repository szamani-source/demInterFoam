#!/bin/bash
# Build all paper PDFs and regenerate GAPS.md. Needs latexmk + texlive (elsarticle).
set -e
cd "$(dirname "$0")"
for p in paper1-framework paper2-physics paper3-drying-drop; do
  (cd $p && latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex >/dev/null && cp main.pdf ../$p.pdf)
done
python3 tools_gaps.py > GAPS.md
