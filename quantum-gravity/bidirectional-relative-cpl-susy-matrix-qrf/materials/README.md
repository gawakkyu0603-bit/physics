# Research materials

**Bidirectional Relative-CPL Rigidity, Additive d ≤ M Obstructions, and Fixed-Background Supersymmetric Matrix-QRF Realizations**

Yohtaro Soga · December 2, 2026

[Research overview](../README.md) · [English reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-susy-matrix-rcpl/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript](paper/main.pdf) | 33 pages; 71 cited references. |
| [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) | Manuscript source and four vector PDF figures. |
| [Lean project](lean4/README.md) · [Archived verification log](lean4/VERIFICATION_LOG.txt) | 148 audited public declarations, including 17 ring helpers, in the supplied Lean 4.36.0 verification. |
| [Numerical audit](scripts/verify_susy_matrix_rcpl.py) · [Pinned dependencies](scripts/requirements-lock.txt) · [Recorded results](docs/numerical_verification.json) | Modules S1–S6; 8,167 serialized numeric fields, seed 20261130. |
| [Prior literature](PRIOR_ART.md) · [Verification boundary](VERIFICATION.md) · [SHA-256 checksums](SHA256SUMS) | Attribution, evidence classes, limits, and published byte identities. |

## Reproduction

Use a working copy: the numerical audit regenerates recorded results and figures. Use the pinned environment (the supplied record specifies Python 3.14.7).

```sh
python -m pip install -r scripts/requirements-lock.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0 python scripts/verify_susy_matrix_rcpl.py
```

With elan installed, use the pinned Lean and Mathlib project from `lean4/`:

```sh
lake exe cache get
lake build OSTQD_SUSY_RCPL
lake env lean OSTQD_SUSY_RCPL/AxiomCheck.lean
```

From `paper/`, run `pdflatex main.tex`, `bibtex main`, then two more `pdflatex main.tex` runs. Cite the [stable public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-susy-matrix-rcpl.pdf). Supplied verification logs are distinguished from independent reproduction. The original manuscript, source and contribution disclosures are retained.

## Supplementary calculation

The paired comparison uses the existing S6 control data. Each pair row gives the gap, seed, generic and matched ratios, their quotient and the indicator for adjusting the generic ground-state entry. Time samples within a pair share the same draw. The [script](additional_check.py) and [output](additional_output.txt) are separate from the original audit totals. Run the following command from this directory. The recorded calculation used Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=python python3 additional_check.py
```
