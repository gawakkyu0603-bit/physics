# Research materials

**Matrix KMS Cones, Aliasing Horizons, Gauge-Singlet Trichotomy, and Half-Sided Modular Inclusions in Thermal Matrix Quantum Mechanics**

Yohtaro Soga · December 11, 2026

[Research overview](../README.md) · [English reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-matrix-kms-hsmi/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript](paper/main.pdf) | 40 pages, 140 references. |
| [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Build script](scripts/build_pdf.sh) | Original manuscript and four vector figures. |
| [Lean project](lean4/README.md) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 71 audited public declarations (40 theorems and 31 definitions) in five substantive modules. |
| [Numerical runner](python/run_all_paper10.py) · [Pinned dependencies](scripts/requirements-lock.txt) · [Results](python/paper10_results.json) | Four numerical tiers; 37 computed checks (31 independent, 6 regression); 4,123 tier numeric leaves and 4,151 full-payload numeric leaves. |
| [AST audit](scripts/audit_python_ast.py) · [Figure generation](scripts/generate_figures.py) · [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [Checksums](SHA256SUMS) | Scientific provenance, reproducibility, and current public byte identities. |

## Reproduction

Use a working copy. The supplied record uses Python 3.12.3 under Ubuntu 24.04, with the dependencies pinned in the lock file. The scripts regenerate numerical results and figures. The canonical scientific payload digest excludes volatile metadata; it is distinct from the raw file digest.

```sh
python -m pip install -r scripts/requirements-lock.txt
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 python -B -W error python/run_all_paper10.py
python scripts/audit_python_ast.py
SOURCE_DATE_EPOCH=0 python -B -W error scripts/generate_figures.py
```

From `lean4/`, with elan and the pinned toolchain:

```sh
lake exe cache get
lake build OSTQD_MATRIX_KMS_HSMI
lake env lean OSTQD_MATRIX_KMS_HSMI/AxiomCheck.lean
```

From the materials directory, use `bash scripts/build_pdf.sh` with the documented TeX environment. The original PDF and scientific sources are retained. Minor editorial wording in VERIFICATION.md is removed for public presentation; the current published-file checksums are authoritative. The recorded scientific checks are not independently rerun by the site builder. Cite the [stable public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-matrix-kms-hsmi.pdf).
