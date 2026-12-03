# Rebuild the English paper

Run these commands from this directory with TeX Live (the original build used pdfTeX 1.40.25) and the packages listed at the top of main.tex.

~~~sh
export SOURCE_DATE_EPOCH=1796303313 FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
~~~
