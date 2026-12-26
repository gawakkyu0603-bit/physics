# Research materials

**Consistency Audits of Observer-Separated Open Dynamics in 2D Dilaton Gravity: KMS Covariance, Non-Gaussian JT Fluctuations, and Chiral-Horizon Obstructions**

Yohtaro Soga · December 13, 2026

[aiXiv](https://aixiv.science/abs/aixiv.261213.000002) · [Research overview](../README.md) · [Reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-sk-jt/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript (PDF)](paper/main.pdf) | 43 pages; 94 cited references. |
| [LaTeX source](paper/main.tex) · [Bibliography](paper/references.bib) | Manuscript source and 4 vector PDF figures. |
| [Lean sources](lean4/) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 40 audited public declarations in the supplied build. |
| [Numerical code](scripts/verify_paper2_sk_jt.py) · [Recorded data](docs/numerical_verification.json) | 309 scientific numeric fields, seed 20261127. |
| [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [Checksums](SHA256SUMS) | Attribution, analytical boundaries and current file identities. |

Section 1.3 of the manuscript maps each result to its assumptions and to the relevant Lean modules and numerical checks. For the energy cumulants, see Proposition 2 and the integrating factor in §4. For the crossing detector, see Proposition 3 and the two-observer example in §5. Section 8 distinguishes formal identities from the analytic arguments that connect them to these models.

## Reproduction

Run on a working copy because Python regenerates the data and figures.

```sh
python -m pip install -r scripts/requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/verify_paper2_sk_jt.py
```

With elan and the supplied Lean/Mathlib configuration, run `bash verify_lean.sh` from `lean4/`. Compile from `paper/` using `pdflatex main.tex`, `bibtex main`, and two further `pdflatex main.tex` runs. See the verification scope for the exact mathematical hypotheses and analytical boundaries. Cite the manuscript and stable PDF URL (https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-sk-jt.pdf). No new blanket license is assigned.
