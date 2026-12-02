# Build the paper

Keep main.tex, submission-record.tex and kernel-figure.pdf together. With TeX Live run the following command twice.

~~~sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The PDF contains the official Issue comment link and its time of publication.
