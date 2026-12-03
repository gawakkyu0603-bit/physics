# Build the eleven-page English article

With pdfLaTeX, Latin Modern, microtype, amsmath, amssymb, fancyhdr and booktabs installed, run in this directory.

~~~sh
export SOURCE_DATE_EPOCH=1796301211
export FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
~~~
