# Build the typeset research paper

With TeX Live, run from this directory.

~~~sh
export SOURCE_DATE_EPOCH=1796310830 FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
~~~
