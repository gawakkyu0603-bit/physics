# Research materials

**Scale-Invariance, Algebraic, and Cosmological-Clock Obstructions in Background-Independent Matrix Models**

Yohtaro Soga · December 14, 2026

[Research overview](../README.md) · [English reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-background-independent-ikkt/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript](paper/main.pdf) | 51 pages, 143 references. |
| [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Build script](scripts/build_pdf.sh) | Original manuscript and four vector figures. |
| [Lean project](lean4/README.md) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 52 audited public declarations (41 theorems and 11 definitions), in five substantive modules. |
| [Numerical runner](python/run_all_paper9.py) · [Pinned dependencies](scripts/requirements-lock.txt) · [Results](python/paper9_results.json) · [Verification JSON](docs/numerical_verification.json) | Five modules, 27 computed verdicts and 7,326 scientific numeric leaves, as recorded in the supplied audit. |
| [DESI input data](data/desi_bao/) | Four bundled full-precision Cobaya DR1/DR2 mean and covariance files, with provenance in Appendix A.2 and VERIFICATION.md. |
| [Figure generation](scripts/generate_figures.py) · [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [Checksums](SHA256SUMS) | Reproduction, evidence boundary and current public byte identities. |

## Reproduction

Use a working copy. The Python scripts regenerate numerical results and figures. The supplied record uses Python 3.14.7 with pinned dependencies; the archived JSON mirrors are byte-identical. The canonical scientific payload digest excludes volatile timing/hash fields.

```sh
python -m pip install -r scripts/requirements-lock.txt
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 python -W error python/run_all_paper9.py
SOURCE_DATE_EPOCH=0 python scripts/generate_figures.py
```

From `lean4/`, with elan and the pinned toolchain:

```sh
lake exe cache get
lake build OSTQD_BGIND_IKKT_COSMO
lake env lean OSTQD_BGIND_IKKT_COSMO/AxiomCheck.lean
```

From the materials directory, use `bash scripts/build_pdf.sh` with the documented TeX environment. The original PDF and scientific sources are retained; the literature and verification Markdown have only minor editorial wording cleanup. The current published-file checksums are authoritative for those two documents. The recorded scientific checks are not independently rerun by the site builder. Cite the [stable public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-background-independent-ikkt.pdf).
