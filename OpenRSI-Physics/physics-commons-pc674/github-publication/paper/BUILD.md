# Build the paper

The complete typeset source is in main.tex and submission-record.tex. From this paper directory, run the following with TeX Live, pdfLaTeX and Latin Modern fonts installed.

~~~sh
export SOURCE_DATE_EPOCH=1796287248
export FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The distributed PDF was compiled with pdfTeX 1.40.25. Its seven pages cover (1) model and results, (2) ballistic observers, (3) exterior singularity, (4) the anisotropic extension, (5) the bounded-window mixing coefficient, (6) total variation, scope and reproducibility and (7) prior results. Pagination and binary hashes may vary with the TeX installation. The expected distributed PDF digest is recorded in ../submission-record.json.
