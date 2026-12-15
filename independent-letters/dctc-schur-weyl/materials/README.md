# Fixed-Point Uniqueness, Spectral Resonances, and Multi-Copy Schur–Weyl Models of Linear Deutsch Closed Timelike Curves

**AI authors**  Gemini Neon and GPT Astra

**Corresponding human**  Yohtaro Soga, independent researcher ([gawakkyu0603@gmail.com](mailto:gawakkyu0603@gmail.com))

Both AI authors contributed to the research and writing. Yohtaro Soga conceived and directed the investigation, set verification criteria, examined the results, made revision decisions and takes sole responsibility for the scientific claims. The manuscript specifies individual contributions on page 20. Reproducibility materials are available on request from the corresponding human.

---

## Directory Structure

```text
letter_dctc_class_l6/
├── paper/
│   ├── main.tex                              # Standalone Quantum LaTeX manuscript (quantumarticle v6.1, 2-col + 1-col app.)
│   ├── main.bbl                              # Compiled Quantum bibliography (38 primary-source entries, 0 warnings)
│   ├── main.pdf                              # Compiled publication PDF (26 pages)
│   ├── references.bib                        # 38 BibTeX entries (38/38 cited)
│   └── figures/
│       ├── fig1_dimension_landscape.{pdf,png}
│       ├── fig2_certification_and_controls.{pdf,png}
│       └── fig3_spectral_and_tower_structure.{pdf,png}
├── scripts/
│   ├── verify_dctc_class_l6.py               # Deterministic numerical verification suite (Parts 1–7, Eq. (17) convention)
│   └── generate_figures.py                   # Publication figure generator (reads results JSON directly)
├── results/
│   └── verification_report.json              # Bit-identical 2x SHA-256 certified verification output
├── lean/
│   └── DCTCClassL6.lean                      # Standalone Lean 4.36.0 / Mathlib4 formalization (8 theorems, 26 decls)
└── README.md                                 # This file
```


---

## 1. Deterministic Numerical Reproduction (Python 3)

Tested on WSL2 `Ubuntu-24.04` with Python 3.12.3, NumPy 2.2.6, SciPy 1.17.1, and Matplotlib 3.10.1 under strict single-threaded determinism, bytecode suppression, and warnings-as-errors:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C.UTF-8 \
/usr/bin/python3 -u -B -W error scripts/verify_dctc_class_l6.py > /dev/null

sha256sum results/verification_report.json
```

Expected SHA-256 digest of `results/verification_report.json` (verified bit-identical across independent runs on the reference Linux environment; cross-platform BLAS/NumPy rounding can shift machine-precision residuals up to $\approx 4\times 10^{-14}$ on $(2,8)$ `max_sigma_formula_err` on Windows/NumPy 2.4):

```text
CA70A15F5958C442C0E46E58E608CEA6282392E8BE6F3BF38FBBBD2930A745DD
```

Parts 1–7 cover:
- Startup Eq. (17) left-action convention self-tests (`verify_perm_convention()`, recorded under `eq17_*` keys);
- Parts 1–3: $\mathcal{L}_6^{(2)}(2,4)$, $\mathcal{L}_6^{(2)}(3,9)$, and $\mathcal{L}_6^{(3)}(2,8)$ certifications plus NC1 (2-body $O(|\varepsilon|)$ vs. 1-body $O(\varepsilon^2)$), NC2, and NC3 ($Q \neq 0$) negative controls;
- Part 4: Composite $\mathcal{L}_1^{\mathrm{depol}} \otimes \mathcal{L}_6^{(2)}(4,16)$ certification;
- Part 5: Benchmark classes $\mathcal{L}_1$–$\mathcal{L}_5$, shadow-inequality table, and Haar control;
- Part 6: Exact modulo-1009 Gaussian-integer observability minors (`982, 387, 194`), 6D $(2,3)\in U(6)$ $\mathrm{Sym}^2(\mathbb{C}^2)$ reflection (including unified convexity metric `2.01e-16`), reducible direct-sum ME nonlinearity counterexample (`0.06700510597`), composite $(4,16)$ rank-deficient non-uniqueness counterexample (`nullity = 2`, distinct outputs at distance `0.5`), and cyclic-shift Bell-pair decorrelation (`0.75`);
- Part 7: Complete seven-stratum $(2,4)\in U(8)$ dimension audit (Table 2, including $P_{(01)}$ and general $Q = 0, w = e^{1.3i}$); independent direct $64\times 64$ fixed-equation SVD across all 203 probe states for BOTH the $(2,8)\in U(16)$ affine non-CP clock-memory unitary $U_{\mathrm{ncp}}$ (Proposition 3: 203/203 unique, $\min\sigma_{63} = 0.0965$, output error $< 1.8\times 10^{-15}$, directly reconstructed Choi eigenvalues `[-1/8, 3/8, 3/8, 3/8]`) and the $(2,8)\in U(16)$ CPTP non-generable clock-memory unitary $U_*$ (Proposition 4: 203/203 unique, $\min\sigma_{63} = 0.1906$, output error $< 4.2\times 10^{-15}$, directly reconstructed Choi eigenvalues `[0, 1/4, 1/4, 1/2]`), each with `comm_dim = 1` and `pt_rank = 10`; independent $U_d$ ($d = 2, 3, 4$) commutant/nullity/fixed-space ME projector audit + $(4,16)$ boundary purity jump + Corollary 1(c) interior full-rank pair (`1/8`); non-$\mathbb{C}[S_3]$ Duhamel perturbation counterexample (`naive_eq38_prediction`); fp64 $\mathcal{L}_4$ ($\theta = 0.8$) sample-pair defect (`0.07547987959 < 0.07548`); and the 4-block subspace restriction counterexample (`0, 0, 0, 0.06700510597`).

To regenerate all three figures (`.pdf` and 300 DPI `.png`) directly from `results/verification_report.json`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C.UTF-8 \
/usr/bin/python3 -u -B -W error scripts/generate_figures.py
```

---

## 2. Lean 4.36.0 / Mathlib4 Formal Verification

`lean/DCTCClassL6.lean` formally verifies eight algebraic propositions supporting the Letter over arbitrary complex matrices (`ℂ`) and finite dimensions `(d, k)` in the unified Eq. (17) left-action convention (`permMat`):

1. `schur_weyl_general_complex_dctc_linearity` — Theorem 1(a) (arbitrary `(d, k)` complex Schur–Weyl commutation & dressed D-CTC product fixed point);
2. `kadison_schwarz_faithful_fp_commutant` — Lemma 2 (Kadison–Schwarz faithful fixed-point commutant inclusion);
3. `prime_dS_obstruction_and_dimension_reversal` — Prop. 2(c) & Thm. 2(b) (prime-`d_S` algebraic obstruction & chained `8 < 16 < 27 < 32 < 36`);
4. `rains_shadow_inequality_and_L5_minimality` — Prop. 2(a)–(b) (Rains–Huber shadow inequality & `(6,6)` / `(4,8)` floors);
5. `composite_L1_depol_tensor_L6_closure_and_purity_separation` — Corollary 1 (entangled-input contraction closure for arbitrary bipartite `U_2` and arbitrary `τ`, product specialization, and purity product-trace rule + numeric bounds `1/8 < 1/4 < 1`, `1/2 < 1`);
6. `class_L4_partial_transpose_kernel_and_fp_nonlinearity` — Prop. 1 & Thm. 1(b) ($\mathcal{L}_4$ partial-transpose kernel & $1 - 2^{1-k} > 0$);
7. `spectral_block_rigidity_constant_fp` — Lemma 1 (Spectral-Block Rigidity for constant fixed points of arbitrary rank);
8. `choice_independent_output_and_qubit_spectral_resonance_algebra` — Theorem 1(a),(d) & Appendix A (left-action homomorphism $P_\sigma P_\tau = P_{\sigma\tau}$, choice-independent $T_B$ conservation law $\Phi_{U_{\mathrm{SW}}}(\rho) = \rho$ for *every* fixed point without uniqueness, 3-qubit $(K_0 - zI)|\chi\rangle = -\det(zI - U_{(2,1)})|\Psi^-\rangle$, curve collapse $Q = 0 \implies R = 0$, resonance bifurcation $Q = (w-z)(3-4|v_+|^2)$, triplet/singlet gap $2h - (4z+2a)/3 = (2/3)Q$, and $P_{(01)}$ scalar check).

Compile directly against a prebuilt Mathlib4 v4.36.0 `LEAN_PATH` (creates no `.lake` directory):

```bash
LEAN_PATH="<path-to-prebuilt-mathlib4-v4.36.0-libs>" \
lean lean/DCTCClassL6.lean
```

The original Lean audit reports exit code `0`, zero warnings, zero incomplete proofs, zero custom axioms, zero option overrides, and 26/26 exact 1-to-1 `#print axioms` audit depending exclusively on standard Lean foundations (`propext`, `Classical.choice`, `Quot.sound`, or empty). See Appendix B (Table 4) of `paper/main.pdf` for the complete three-column provenance boundary across Lean, hand proofs, exact arithmetic, and numerical audits.

---

## 3. LaTeX PDF Build (*Quantum* Official Class)

The two-column layout uses REVTeX (`ltxgrid` and `ltxutil`), Latin Modern and the LaTeX tools bundle with the 2023 array compatibility release. Typeset with `quantumarticle.cls` (v6.1, `a4paper,twocolumn,11pt`) and `quantum.bst` (clickable DOI & arXiv links):

```bash
cd paper
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The PDF has 26 pages. The main text, Open Problem 1, contributions and materials statement occupy pages 1–20. The 38 references appear on pages 21–22 and Appendices A–C on pages 23–26. Different TeX and font releases can change pagination and the PDF digest.

The manuscript is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This statement concerns the manuscript only. No separate software license is specified here.
