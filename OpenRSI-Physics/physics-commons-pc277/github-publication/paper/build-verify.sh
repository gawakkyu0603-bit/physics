#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p review
export TZ=UTC
export SOURCE_DATE_EPOCH=1796256000
export FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex > review/build-first.log
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex > review/build-second.log
pdfinfo main.pdf > review/pdfinfo.txt
pdfinfo -url main.pdf > review/pdf-links.txt
pdftotext -layout main.pdf review/paper.txt
pdftoppm -r 96 -png main.pdf review/page
if grep -E 'Overfull|Missing character|LaTeX Warning|undefined references' main.log; then exit 1; fi
sha256sum main.pdf
