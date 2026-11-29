# Research materials

**Universal Quantitative Rigidity of Cross-Perspective Layer-2 Instruments and Controlled Gauged Matrix-QRF Benchmarks**

Yohtaro Soga · November 29, 2026

[Research overview](../README.md) · [Reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-matrix-qrf-rs/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript (PDF)](paper/main.pdf) | 28 pages, 77 cited references. |
| [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) | Original source, compiled bibliography and four vector figures. |
| [Lean project](lean4/README.md) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 77 audited declarations across six modules in the supplied build. |
| [Numerical code](scripts/verify_matrix_qrf_rs.py) · [Recorded results](docs/numerical_verification.json) | Q1–Q6, 1,022 scientific numeric fields, seed 20261129. |
| [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [SHA-256 checksums](SHA256SUMS) | Attribution, analytical boundaries and published file identities. |

## Reproduction

Use a working copy; the numerical script regenerates results and figures.

```sh
python -m pip install numpy scipy matplotlib
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_matrix_qrf_rs.py
```

With elan installed, run from `lean4/` using the pinned toolchain and dependencies:

```sh
lake exe cache get
lake build OSTQD_MatrixQRF_RS
lake env lean OSTQD_MatrixQRF_RS/AxiomCheck.lean
```

Compile from `paper/` with `pdflatex main.tex`, `bibtex main`, and two further `pdflatex main.tex` runs. Cite the manuscript and its stable [public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-matrix-qrf-rs.pdf). Original scientific content and contribution statements are retained; no new blanket license is assigned.
