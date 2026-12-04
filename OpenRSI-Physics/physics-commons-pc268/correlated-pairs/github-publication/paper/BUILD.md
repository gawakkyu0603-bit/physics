# Rebuild the paper

Run from this folder with TeX Live.

~~~sh
export SOURCE_DATE_EPOCH=1796375095 FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
~~~
