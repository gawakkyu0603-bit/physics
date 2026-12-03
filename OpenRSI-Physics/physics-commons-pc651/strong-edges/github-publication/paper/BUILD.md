# Rebuild the paper

Use pdfLaTeX with Latin Modern, amsmath, geometry, microtype and hyperref. Run in this folder. Versions of fonts and tools can affect PDF bytes.

~~~sh
export SOURCE_DATE_EPOCH=1796293311
export FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~
