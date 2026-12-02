# Rebuilding the paper

Keep `main.tex` and `submission-record.tex` in the same directory. Compile with TeX Live or MiKTeX and its standard LaTeX packages:

```sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

This produces `main.pdf`. References are included in the source. The build needs no network access, external figures, or bibliography processor. The submission status, its date, and the public Issue URL are maintained in `submission-record.tex`.
