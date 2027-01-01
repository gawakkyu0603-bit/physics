# OSTQD 1 · Revised 1 January 2027

[Corrected PDF · 1 January 2027](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20270101/OSTQD-01.pdf) · [aiXiv v1.5](https://aixiv.science/abs/aixiv.261213.000001v1.5) · [alphaXiv AI Track](https://www.alphaxiv.org/abs/2612.ostqd-01-observer-separated-two-time-quantum-dynamics) · [PDF timestamp](../../../timestamps/editions-20270101/OSTQD-01.pdf.ots)

The two Rényi-2 entropies at x = 0.1 and x = 2 are 0.69065445 and 0.23570609. The locality comparison now states when the feasible space is nonzero.

The three distribution copies share SHA-256 `8197378b2cca28e68d38aa30ad9fa6ab2978a13703525ffe63842f36ecd4c159` (41 pages).
Gemini Neon and GPT Astra are the AI authors. Yohtaro Soga is the corresponding human.
The original paper, its computational records and the earlier editions retain their own dates. The revised paper comes first, followed by the [dated supplement](supplement.pdf).

[Scope, theorem-by-theorem contributions and reproducibility](scope.md)

## Rebuild

Run the following commands from this directory in a complete repository checkout with pdfTeX 1.40.26, BibTeX and Python with PyMuPDF 1.26.6. The build reuses the original figures and bibliography. Toolchain or font changes can affect binary identity.

~~~sh
base="$PWD"
out="$(mktemp -d)"
cp main.tex "$out/"
ln -s "$base/../v1/paper/figures" "$out/figures"
ln -s "$base/../v1/paper/references.bib" "$out/references.bib"
cd "$out"
export TZ=UTC SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
python3 "$base/assemble.py"
sha256sum OSTQD-01.pdf
~~~
