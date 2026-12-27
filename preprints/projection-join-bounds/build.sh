#!/usr/bin/env bash
# Standard TeX Live, no manuscript edits and no class overrides.
set -eu
cd "$(dirname "$0")"
mkdir -p build
cp paper/*.tex paper/*.cls paper/*.bst paper/*.sty paper/*.bib build/
cd build
export SOURCE_DATE_EPOCH=1798243200
export FORCE_SOURCE_DATE=1
for i in 1 2 3 4; do
  pdflatex -file-line-error -halt-on-error -interaction=nonstopmode main.tex > "pass$i.log" || { tail -32 "pass$i.log";exit 1; }
  if [ "$i" = 1 ]; then bibtex main > bibtex.log || { cat bibtex.log;exit 1; }; fi
done
cp main.pdf ../paper/main.pdf
grep -E 'Overfull|Missing character|Warning:|undefined|Output written' main.log || true
cat bibtex.log | tail -12
