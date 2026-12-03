# Rebuild the paper

Copy or extract the archive before running the commands. From the paper directory with pdfLaTeX, Latin Modern, amsmath, microtype, geometry and hyperref installed, use the complete source main.tex and submission-record.tex.

~~~sh
export SOURCE_DATE_EPOCH=1796290530
export FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
~~~

The distributed manuscript was built with pdfTeX 1.40.25 and has six pages. It covers the model and theorem (p. 1), systematic updates (p. 2), the discrete random budget (p. 3), clock comparison and rounding (p. 4), identical components (p. 5), and the product profile and verification (p. 6). Page 1 links to the actual filing. The PDF hash is recorded in ../submission-record.json; it can depend on distribution versions and build context.
