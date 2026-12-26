# Research materials

**Multi-Probe Quantum Reference Frame Selection, SU(N) Holonomy Projection, Spin(9) Clifford Bethe–Salpeter Dynamics, and Obstructions to Naive Zero-Dimensional Reconstructions: Scoped Theorems and Effective-Model Benchmarks Motivated by BFSS Matrix Quantum Mechanics**

Yohtaro Soga · December 5, 2026

[Research overview](../README.md) · [English reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-bfss-holonomy-qrf-selection/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript (PDF)](paper/main.pdf) | 55 pages, 144 references. |
| [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Build script](scripts/build_pdf.sh) | Original manuscript source and four vector PDF figures. |
| [Lean project](lean4/README.md) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 66 audited declarations in five substantive modules; supplied Lean 4.36.0 clean-build record. |
| [Numerical runner](python/run_all_paper8.py) · [Dependencies](scripts/requirements-lock.txt) · [Results](python/paper8_results.json) · [Verification JSON](docs/numerical_verification.json) | Four numerical modules; 27/27 programmatic verdicts and 5,245 scientific numeric leaves (plus two metadata leaves) in the supplied audit. |
| [Figure generator](scripts/generate_figures.py) · [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [Checksums](SHA256SUMS) | Original numerical and formal resources, attribution and publication byte identities. |

## Reproduction

Use a working copy: the scripts regenerate JSON and vector figures. The supplied record uses Python 3.14.7, NumPy 2.4.2, SciPy 1.17.1 and Matplotlib 3.10.8.

```sh
python -m pip install -r scripts/requirements-lock.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -W error python/run_all_paper8.py
python scripts/generate_figures.py
```

The runner writes `python/paper8_results.json`; the supplied copy in `docs/numerical_verification.json` is byte-identical. The canonical numerical payload digest excludes volatile timing and hash fields; it is not the raw JSON file digest.

From `lean4/`, using elan and the pinned project:

```sh
lake exe cache get
lake build OSTQD_BFSS_HOLONOMY_QRF
lake env lean OSTQD_BFSS_HOLONOMY_QRF/AxiomCheck.lean
```

From the materials directory, run `bash scripts/build_pdf.sh` with a suitable TeX installation. Cite the [stable public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-bfss-holonomy-qrf-selection.pdf). Supplied verification records are distinct from independent reproduction by the site builder. The manuscript's scientific content and author contribution disclosure are retained.

## Supplementary calculation

The 42-case sensitivity scan imports the holonomy solver from the python directory. Each row gives the number of grid intervals, phase, first moment, relative width, low-frequency weight, full-band response, final iteration residual and iteration count. The [script](additional_check.py) and [output](additional_output.txt) are separate from the original audit totals. Run the following command from this directory. The recorded calculation used Python 3.12, NumPy 2.3.5 and SciPy 1.17.0.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=python python3 additional_check.py
```

## Bandwidth sensitivity

The [confined scan](bandwidth_check.py) and its [output](bandwidth_output.txt) include the full-band effective width and low-window weight at three input widths and three grid sizes. Run `PYTHONPATH=python python3 bandwidth_check.py` in this directory. The first three rows give the overlap example, followed by grid size, relative input width, residual, effective width and window weight.
