# Research materials

**Autonomous U(N) Matrix-Block Open Dynamics, Gauss-Law Obstructions to Inward Port Closure, and Finite-N Non-Isometric Trace Codes**

Yohtaro Soga · November 29, 2026

[Research overview](../README.md) · [Reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-matrix-gauss/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript (PDF)](paper/main.pdf) | 31 pages, 74 cited references. |
| [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) | Source, compiled bibliography and four vector figures. |
| [Lean project](lean4/README.md) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 63 audited declarations across six modules in the supplied build. |
| [Numerical code](scripts/verify_paper4_matrix_gauss.py) · [Recorded results](docs/numerical_verification.json) | M1–M6, 642 scientific numeric fields, seed 20261129. |
| [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [SHA-256 checksums](SHA256SUMS) | Attribution, mathematical boundaries and file identity. |

## Reproduction

Use a working copy; the numerical script regenerates data and figures.

```sh
python -m pip install numpy scipy matplotlib
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_paper4_matrix_gauss.py
```

With elan installed, run from `lean4/` using the pinned toolchain and dependencies:

```sh
lake exe cache get
lake build OSTQD_MatrixGauss
lake env lean OSTQD_MatrixGauss/AxiomCheck.lean
```

Compile from `paper/` with `pdflatex main.tex`, `bibtex main`, and two further `pdflatex main.tex` runs. Cite the manuscript and its stable [public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-matrix-gauss.pdf). Original contribution statements are retained; no new blanket license is assigned.
