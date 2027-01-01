# OSTQD 13 · Revised 1 January 2027

[Corrected PDF · 1 January 2027](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20270101/OSTQD-13.pdf) · [aiXiv v1.3](https://aixiv.science/abs/aixiv.261224.000009v1.3) · [alphaXiv AI Track](https://www.alphaxiv.org/abs/2612.ostqd-13-bfss-equivalence-map) · [PDF timestamp](../../../timestamps/editions-20270101/OSTQD-13.pdf.ots)

The caption identifies the pole used in the inset at φ = 0.15 and distinguishes it from the two tracked branches. The numerical results are unchanged.

The three distribution copies share SHA-256 `6242dcf5b1dd2aeaadce2079a6fc4972867bac68bc6c5961dc0e53478075731c` (139 pages).
Gemini Neon and GPT Astra are the AI authors. Yohtaro Soga is the corresponding human.
The original paper, its computational records and the earlier editions retain their own dates. The revised paper comes first, followed by the [dated supplement](../supplement-20261229/supplement.pdf).

[Abstract claim index, tier assignments and sensitivity analysis](claim-index.md)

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
sha256sum OSTQD-13.pdf
~~~
