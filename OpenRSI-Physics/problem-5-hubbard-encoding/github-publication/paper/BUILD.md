# Rebuild the English paper

In this directory run pdflatex twice with Latin Modern, amsmath, microtype and hyperref installed.

~~~sh
export SOURCE_DATE_EPOCH=1796295348
export FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
~~~
