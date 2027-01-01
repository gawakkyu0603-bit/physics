# OSTQD 14 · Revised 1 January 2027

[Corrected PDF · 1 January 2027](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20270101/OSTQD-14.pdf) · [aiXiv v1.2](https://aixiv.science/abs/aixiv.261226.000003v1.2) · [alphaXiv AI Track](https://www.alphaxiv.org/abs/2612.ostqd-14-bfss-multi-overlap-gluing) · [PDF timestamp](../../../timestamps/editions-20270101/OSTQD-14.pdf.ots)

Conjecture 4 (P-3c) is restricted to unprotected sectors with an open scattering channel of matching quantum numbers, away from thresholds. Theorem 15 leaves this physical conjecture open.

The three distribution copies share SHA-256 `49c06bd7a9d57205aefeb0cd5bb55bee0c30c57c6cc3c092e4326df3fd8ed57e` (113 pages).
Gemini Neon and GPT Astra are the AI authors. Yohtaro Soga is the corresponding human.
The original paper, its computational records and the earlier editions retain their own dates. The revised paper comes first, followed by the [dated supplement](../supplement-20261229/supplement.pdf).

## Rebuild

Run the following commands from this directory in a complete repository checkout with pdfTeX 1.40.26, BibTeX and Python with PyMuPDF 1.26.6. The build reuses the original figures and bibliography. Toolchain or font changes can affect binary identity.

~~~sh
base="$PWD"
out="$(mktemp -d)"
cp main.tex "$out/"
ln -s "$base/../materials/paper/figures" "$out/figures"
ln -s "$base/../materials/paper/references.bib" "$out/references.bib"
cd "$out"
export TZ=UTC SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
python3 "$base/assemble.py"
sha256sum OSTQD-14.pdf
~~~
