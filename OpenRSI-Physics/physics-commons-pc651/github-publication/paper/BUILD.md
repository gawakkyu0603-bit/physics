# Building the PC-651 paper

In this directory, keep both TeX files together. The publication used pdfTeX 1.40.25 (TeX Live 2023), Latin Modern, microtype, amsmath, amssymb, booktabs, geometry, xcolor and hyperref. The verified Issue creation time sets the build clock. Run both passes under a POSIX shell.

```sh
export SOURCE_DATE_EPOCH=1796287223 FORCE_SOURCE_DATE=1 TZ=UTC LC_ALL=C
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

The filed edition has six pages. Page 1 links to [Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104); page 5 credits the earlier [Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34). Page 6 describes the scope of the five scalar Lean lemmas and the all-graphs comparator run.
