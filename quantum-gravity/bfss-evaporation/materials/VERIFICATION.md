> **Manuscript build.** The accompanying [PDF](paper/main.pdf) has 64 pages and SHA-256 `cc770e805c8cb83eab39eab590e54253c4924ebbbd6fbd07ff54c54a90512ef7`. Its bibliography and internal cross-references were checked after typesetting. The verification record below accompanies the earlier source build. Its pagination, build digests and run counts apply to that build. Use [SHA256SUMS](SHA256SUMS) for the present files.

# Reproducible Verification Record

**Monograph**: *Rigorous Estimates, Operator-Algebraic Obstructions, and Numerical Diagnostics Motivated by Black-Hole Evaporation in Sixteen-Supercharge $SU(N)$ BFSS Matrix Quantum Mechanics*  
**AI authors**: Gemini Neon and GPT Astra  
**Corresponding human**: Yohtaro Soga (`gawakkyu0603@gmail.com`)  
**Platform Scope**: Single $(0+1)$D sixteen-supercharge $SU(N)$ BFSS matrix quantum mechanics (with $\mu \to 0^+$ limit, smooth $\Omega > 0$ regularization, Tier III massless-quadratic three-matrix YM+Myers deformations, and quarantined Tier III / semiclassical Tier IV proxy diagnostics strictly separated in Appendix A).  
**Reproducibility Environment**: Linux x86\_64 (Ubuntu 24.04), Lean 4.36.0 + Mathlib4 v4.36.0 (`leanprover/lean4:v4.36.0`), `/usr/bin/python3 -u -B -W error` in a tested Python environment with minimum-version constraints in `requirements.txt` and single-thread deterministic pinning (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `BLIS_NUM_THREADS=1`, `PYTHONHASHSEED=0`, `PYTHONDONTWRITEBYTECODE=1`, `LC_ALL=C.UTF-8`, `SOURCE_DATE_EPOCH=1700000000`), TeX Live 2023 (`pdflatex` + `bibtex`).

---

## 1. Executive Verification Summary

The complete Python and Lean results below are the archived computational records. The manuscript build was repeated twice. Targeted checks independently reproduced the two-atom example, the Haar normalization at N = 2, and the fourth-order Wick bounds at N = 10. Both the Wick interval and the wider Jensen interval compare values of the integral on the same scale.

| Verification Gate | Command / Target | Measured Outcome |
|---|---|---|
| **Lean 4.36.0 Clean Build** | `lake build` (`OSTQD_P12`, 10 core modules + `AxiomsCheck`) | `7,248` jobs in `77.92` seconds (reusing prebuilt Mathlib4 v4.36.0 `.olean` cache while compiling all `12` local `OSTQD_P12` files from scratch); `0 Replayed`; `0` errors; `0` non-module warnings (`344` upstream Mathlib4 `module`-system import warning lines grouped under `20` Lake `⚠` header glyphs); `148/148` public declarations (`66` theorems + `82` definitions/structures/inductives) |
| **Lean Axiom & Bijection Audit** | `OSTQD_P12/AxiomsCheck.lean` + `scripts/audit_p12_hygiene.py` | Exact 1-to-1 `#print axioms` bijection (`148/148`); `0` forbidden tokens (`sorry`, `admit`, `axiom`, `unsafe`, `native_decide`, etc.); standard Lean axioms only (`propext`: 146, `Quot.sound`: 146, `Classical.choice`: 141, zero-axiom declarations: 2) |
| **Deterministic Python Suite (24/24)** | `scripts/run_p12_verification.py` (2 consecutive runs; deps in `requirements.txt`) | `24/24` scripts pass; `100%` two-run bitwise-identical raw stdout & canonical JSON SHA-256; workspace manifest canonical SHA-256 `1d09a63c50905e535a4cef4422b6923bf82645492c7c679fdc0c1db2ab2ca496` (`audited_clean`) / standalone unpacked-archive canonical manifest SHA-256 `20041ba549dd8324e3142c58f9accd7e98e9bfd1bcaa09f38a7d60cc058fdd65` (`skipped_standalone`) |
| **Deterministic Vector Figures (4/4)** | `scripts/generate_p12_figures.py` (2 consecutive runs) | `4/4` vector PDF figures (`fig1`--`fig4`) bitwise-identical across consecutive runs; `0` warnings under `-W error`; `0` internal IDs or path leaks (`results/figures_manifest.json` SHA-256 `ebebc00a...`; `fig4` `7f71e7a8...`) |
| **4-Pass Deterministic Monograph PDF** | `bash scripts/build_pdf.sh` (2 consecutive runs) | `63` pages, `1,270,369` B; two-run bitwise-identical SHA-256 `1e109b38e0e445a9b0b03688c625f919f9f10c4caf5757f2ffdcb801dcdaa922`; `ZERO_WARNINGS`; `BIB_CLEAN` |

---

## 2. Lean 4.36.0 Formalization & Trust Boundaries

The Lean 4.36.0 package `OSTQD_P12` builds cleanly against Mathlib4 v4.36.0 (`lake-manifest.json` pinned commit; `7,248` Lake jobs reusing prebuilt Mathlib4 `.olean` caches while compiling all `12` local `.lean` files from scratch, `0 Replayed`, `0` errors, `0` non-module warnings, `344` upstream Mathlib4 `module`-system import warning lines grouped under `20` Lake UTF-8 `⚠` diagnostic header glyphs preserved untouched in `lean4/CLEAN_BUILD_LOG.txt`) across 10 core modules plus `AxiomsCheck.lean` (`148` public declarations = `66` theorems + `82` definitions/structures/inductives, `10,642` total lines across `lean4/OSTQD_P12/*.lean` + `lean4/OSTQD_P12.lean`):

- **Substantive finite-dimensional, operator, algebra, Hilbert, and matrix nuclei (`35` theorems = `25` across Modules 1–6 + `10` across Modules 7 and 10, with ~10–12 core finite-dimensional/abstract formalizations distinct from algebraic/scalar wrappers as detailed in Appendix C Table 16 of `paper/main.tex`):** Modules 1, 2, 3, 4, 5, 6, 7, and 10 formalize finite-dimensional crossed-product trace cyclicity & Takesaki--Witten uniqueness, Connes cocycle chain rules, Pimsner--Popa $Q$-systems & infinite-index no-go, rotated Petz CP/modular intertwining (noting $t_{\mathrm{Lean}} = 2 t_{\mathrm{paper}}$), Araki split invariance, Frauchiger--Renner $5\times 16$ Farkas $1/12$ (Module 1), KMS detailed-balance Dirichlet positivity, HJX pinching & dual-circle $\theta$-symbol `gnsInner`-weighted HJX lift, partial-deconfinement barrier, Petz metric, MLSI--DV matrix Klein positivity (Module 2), algebraic $\mathbb{C}$-algebra HSMI recoil & KMS-slope obstruction (Module 3), $8\times 2$ Bužek--Hillery $5/6$ cloning & 3D YM BFG fuzzy-sphere saturation (Module 4), noncommutative operator perspective $X^\dagger Y^{-1} X$, parallel sum $(A^{-1}+B^{-1})^{-1}$, Kraus monotonicity/Kadison--Choi/$\chi^2$-DPI, full abstract $C^*$-GNS pre-Hilbert quotient & Ford boundedness (Module 5), $*$-algebra Cauchy--Schwarz, Cayley isometry & Pusz--Woronowicz Gibbs passivity ($\beta>0$, Module 6), abstract `BimoduleCondExp` $3$-patch $2$-cocycle defect, matrix partial-trace witness $\mathbf{1}_2\otimes\sigma_x$, complete-normed-algebra $\mathcal{Z}_{123}$ invariance & $3\times 3$ Hermitian BCH plaquette witnesses (Module 7), and Hilbert orthogonal-projection contraction, conditional-expectation strong$^*$ contraction & Takesaki/Borchers matrix no-go (Module 10). All `148` declarations are unique by fully qualified name (`OSTQD_P12.<Module>.<Name>`; short names `gnsInner` and `CStarState` appear in two distinct module namespaces).
- **Nonstandard hyperreal ($\mathbb{R}^*$) valuation, trichotomy, Loeb, and ultrafilter nuclei (`10` theorems = `6` in Module 8 + `4` in Module 9):** Modules 8 and 9 formalize simultaneous hyperfinite foliation separation in $\mathbb{R}^*$, constructive non-vacuity witness, all three failure counterexamples, ultrafilter independence of sequential limits, nonstandard three-phase trichotomy, Phase I massless closure, one-way detector + converse-failure witnesses, and the two-atom Loeb UV $S$-integrability defect ($\Delta_{\mathrm{UV}}=1/2$).
- **Real-analytic, scalar, and rational-combinatorial nuclei (`21` theorems = `9` across Modules 1–6 [Modules 1, 2, 3, 4, 6; zero in Module 5] + `12` across Modules 8–10):** Modules 1, 2, 3, 4, 6, 8, 9, and 10 formalize Araki--Woods UV scaling, Spohn entropy decay, Bakry--Émery MLSI, HJX fiber cancellation, concave/convex entropy dichotomy, Vaidya three-class spin-bundle eigenvalues & evaporating Kruskal shift, Myers/Landau--Zener bounds, discrete Kruskal kernel annihilation & fundamental-solution identity (Module 6), $+\dot{\beta}/\alpha_{\mathrm{sec}}$ cumulant generator & MLSI--DV Grönwall tracking envelopes, 16F Virial / $SO(9)$ $44$-plet quadrupole $c_3$ (noting the `Q12` 44-plet docstring precision in Appendix C) & all-$N$ Yukawa logarithmic bounds / Phase III ceiling, kernel-certified $SU(N)$ Haar collapse rationals ($c_2 = 715/32768$, $c_3 = 2616825265/2^{47}$, order-9 $\pm 175/32$, AM--GM super-exponential `haarUpperEnvelope` decay), uniform-in-holonomy Gaussian planar momentum bounds, and Stieltjes IR ratio antitonicity & three-exponent Caldeira--Leggett degeneracy.
- **Five Explicitly Disclosed Mathlib4 v4.36.0 Missing-Library Trust Boundaries** (aligned with Appendix C Table 17 of `paper/main.tex` and Section 0 of `lean4/FORMAL_TO_CLAIM_MAP.md`; all analytic bridges beyond these boundaries are verified by pen-and-paper proofs in `paper/main.tex` and deterministic Python scripts in `scripts/verify_*.py`, and none are hidden behind axioms or `sorry`):
  1. **Von Neumann Factor Classification & Ultraproducts:** Murray--von Neumann / Connes Type $\mathrm{I}/\mathrm{II}/\mathrm{III}$ factor theory, Ocneanu / Ando--Haagerup ultraproducts $\mathcal{M}^{\mathcal{U}}$, Connes' $S$-invariant (for factors) and Connes--Takesaki continuous-core dual-action flow-of-weights exclusion (for general non-factor, non-separable Type $\mathrm{III}_\lambda$ central direct summands) of the full-ultraproduct Type $\mathrm{III}_\lambda$ no-go (`Connes1973`, `Connes1974AlmostPeriodic`, `ConnesTakesaki1977`, `AndoHaagerup2014`) together with the $D\otimes D$ restricted-periodicity control ($\sigma_t^{\rho'}(E_{12}\otimes\mathbf{1})=E_{12}\otimes\operatorname{diag}(1,2^{-it})$ vs. restricted period $2\pi/\ln(3/2)$), strict one-sided HSMI and compact-$\Xi$ triviality (proved self-containedly in Appendix B of `paper/main.tex`), existential state-pair-compatible embedding obstruction (`uAE_col_signs` + analytic Bell-basis witness + closed-form $C_{\mathrm{clock}}$), regular-representation $\mathcal{B}(L^2(G))$ finite Peter--Weyl $p_\Lambda$ proof & $\mathbb{T}$ $\mathrm{Mat}_2(\mathbb{C})\otimes\mathbf{1}$ control (`Connes1975Outer`, `IzumiLongoPopa1998`), and Takesaki duality.
  2. **Noncommutative $L^p$ Predual & Infinite-Dim QOT / HJX:** Noncommutative $L^p(\mathcal{M})$, Haagerup--Junge--Xu (HJX) dyadic ultraproduct reductions (restricted strictly to GNS-symmetric generators; `VernooijWirth2023`; separating Lean's unweighted cyclic `hjxTrace` from continuous $e^{-2^n s}ds$), Ojima Thm. 2.1 exact Type $\mathrm{III}$ Takesaki hypothesis ($\mathrm{Mat}_2(\mathbb{C})\bar\otimes R_{\mathrm{II}_1}$ counterexample, `Ojima2004PRIMS`), Powers $R_\lambda\bar\otimes R_\mu$ (`Hiai2021`, `HaagerupMusat2009`), reset-witness half-convention $\alpha_{\mathrm{cert}}=r_n/2$ ($r_n=2/n^2$, local $n^{-3}$ lag scaling, $L_n=4n$ vs. $L=12$), general-$\theta$ unbounded-spectrum MLSI--DV tracking ($Z(\beta-u_\theta)<\infty$, `HolleyStroock1988`), and interacting 16F BFSS $\kappa_{\mathrm{sec}}>0$.
  3. **Tomita--Takesaki Modular Theory & HSMI:** Unbounded modular operators $\Delta_\Omega$, modular conjugations $J_\Omega$, KMS analytic strips, Connes Radon--Nikodym cocycles $(D\psi:D\varphi)_t$, Borchers--Wiesbrock HSMI, exact slope-$2\pi$ fixed-cut controls, and modular crossed products.
  4. **Unbounded Schrödinger / Non-Perturbative BFSS Dynamics:** Essential self-adjointness on singular orbit spaces, non-perturbative large-$N$ 16F $SU(N)$ BFSS thermal KMS states, real-valued Agmon cutoff-weight moment finiteness & Cartan $1/(N+1)$ dilution, parity-reversal lower bound $c_3\ge 15/(16x)$ + closed-$[0,\infty)$ all-sequence static-susceptibility criterion $\delta_1\to 0\iff G_E(0)\to\infty$ & explicit $\Delta_{\mathrm{seq}}=\sup_{\mathcal{U}\text{ free}}\Delta_{\mathcal{U}}$ proof, all-$N\ge 2$ exact $r=6$ ($\sigma_{\min}(T_+^{(+)})>0.4276\implies F_{\mathbf{2}_{\mathbb{R}}}\ge 0.4276^{32}>0$) & order-9 Pfaffian proofs (`NishimuraVernizzi2000`), and clean-room free-fermion Haar-kernel global minimization (Katz--Sarnak Weyl $1/N!$ normalization [`KatzSarnak1999`], derivative-free quantile chord uniqueness + arcsine counterexample, rotation-mixture $L^2$ regularity proved first, **analytic density factorization** $d\nu_*(\theta)=\sqrt{b_*^2-\theta^2}h(\theta)d\theta$, $C^{0,\alpha}$ zero-extended tangent & equal-quantile max-comparison pure-`Fraction` baseline [$9/2$: 22-dp $6H/a_1$, 26-dp $2H/9$, 45-dp $\gamma_{\mathrm{H}}$] and **sharpened on the same fixed $(m,K)=(16,103)$ trial** [$V''\ge\frac{9}{2}+2\sqrt{2}>\kappa_{\mathrm{H}}=18321/2500$, exact $L^2$ residual $D/(2\kappa_{\mathrm{H}})$ with $D\le H^2$, distance moment $w_K=4^{-K}\mu_{\mathrm{pair},K}$ $\implies$ $\ge 12{,}194\times$ narrower 51-dp $\gamma_{\mathrm{H}}$ pre-rounding width $\le 2.53852456\times 10^{-49}$ & 28-dp $b_*$ width $\le 7.88713828\times 10^{-25}$], $\gamma_{\mathrm{H}}-4/N\le F_N^{\mathrm{H}}\le\gamma_{\mathrm{H}}+7/N$, full LDP on $S^1,T_{SU(N)}$ [`BenArousGuionnet1997`, `HiaiPetz2000`], and self-contained **zero-RNG GUE Wick $P^4$ $c_{10}\in[8.70403912,8.70534700]\times 10^{-64}$**; Lean Theorem `#63` [row `#142` in `FORMAL_TO_CLAIM_MAP.md`] covers pointwise max / upper-envelope decay only), $D=2$ proxy HMC $p=2$ vs. $p=1.5$ $\chi^2$ comparison (asymptotic exponent undetermined), selected model-bath $\alpha=2/5$ ($F=1/G$) vs. D0 quadrupole $\nu=-3/5$ (`0.47398806`), positive-measure temperature-dependent bath $\nu_T=\nu_0+t^\alpha(\delta_t-\delta_1)$ (`0.57575872`) & thermal 1D CFT $\mathcal{R}_{123}$ sensitivity ($21/40, 27/40, 23/40, 3/8$), exact $2c_5=M^2+am_1$, and large-$N$ Yukawa Pfaffian phase measures.
  5. **Locally Covariant AQFT, 2-Cosheaves & Curved-Spacetime Backreaction:** Fewster--Verch curved-spacetime AQFT functors, Haagerup operator-valued weight 2-cosheaf descent, 3-state pairwise Connes-cocycle pullback (`Hiai2021` Cor. 8.8) and finite-matrix double-integral commutator proof $[e^Y,e^X]$ (strictly separated from Lean Module 7), reduced 2-var Vaidya QES root uniqueness ($b\in(1,2), v_R-v_0>8/(b-1)$), off-shell instantaneous $b=1$ nonzero-$\mu_M$ **massless-quadratic three-matrix YM+Myers** orthogonal quadratic-form compression probe mass-matrix spectral window (Tier III, omitting plane-wave BMN $+m^2\mathbf{1}$ [`BMN2002`, `DasguptaSheikhJabbariVanRaamsdonk2002`]; proved analytically for all $N\ge 2$ and certified rationally across all $62$ integers $3\le N\le 64$; Lean covers $\mu_M=0$ only), $U(d)\times U(K-d)$ Beta/Gamma coupling & quantified remote-state-preparation no-signaling (`SimonBuzekGisin2001`), Type II Horowitz--Polchinski normalization and weak-backreaction EFT breakdown (`ChenMaldacenaWitten2023`, `Hawking1976BlackHolesThermodynamics`), spherical RN--dS eikonal qualification ($Q\in\{1.003,1.007,1.010\}$, `Cardoso2018PRL`) and smooth global-hyperbolicity cosmic censorship of exotic $\mathbb{R}^4$ (`BernalSanchez2003`, `ChernovNemirovski2013`), and nonlinear $1/N$ Einstein--Vaidya backreaction PDEs.


---

## 3. Monograph PDF Build

The monograph `paper/main.tex` compiles via the deterministic 4-pass script `scripts/build_pdf.sh` (`pdflatex` -> `bibtex` -> `pdflatex` -> `pdflatex` -> `pdflatex` with `SOURCE_DATE_EPOCH=1700000000`):

- **Consecutive Build Determinism**: Run 1 and Run 2 produce bitwise-identical `paper/main.pdf` (`63` pages, `1,270,369` B, SHA-256 `1e109b38e0e445a9b0b03688c625f919f9f10c4caf5757f2ffdcb801dcdaa922`).

---

The build produced no LaTeX or BibTeX warnings. All 215 bibliography keys are cited. The source contains 17 numbered tables, one unnumbered dependency map and four PDF figures.

## 4. Cryptographic File Manifest (55 files, excluding this record)

### 4.1 Monograph, Dependencies, Figures, and Companion Documentation

- `PRIOR_ART.md` -- `24,997` B, `56` lines, SHA-256 `b001b5698e5743d053b5f5674fb28693e8499aea2fb5555bca66680aeb16051d`
- `requirements.txt` -- `662` B, `10` lines, SHA-256 `7d3573f16289e1fcd9fd03845c16928fd92fa42a44d1ee2d1b16084909410c5f`
- `paper/main.tex` -- `258,073` B, `1,994` lines, SHA-256 `344d07f67d23dd036ffadece2b9b6addc7ec0c640696a18a9ad621da60e49aa3`
- `paper/references.bib` -- `87,026` B, `2,497` lines, SHA-256 `bca3c912ec5eab9f2a6667c657db18ff5d74fef1a75a20c14eda2a9f971eb5dd`
- `paper/main.pdf` -- `1,270,369` B, SHA-256 `1e109b38e0e445a9b0b03688c625f919f9f10c4caf5757f2ffdcb801dcdaa922`
- `paper/figures/fig1_gluing_cocycle_holonomy.pdf` -- `40,629` B, SHA-256 `0b2d1043133810ac898343e99ecf08ef158ee08fe544600af75a266e5db1d9e9`
- `paper/figures/fig2_hyperfinite_foliation_qot.pdf` -- `43,069` B, SHA-256 `cfc3452c8c04b7c91ce0cba69b278fc534ae475771e4b2170c44b54a9c6c0ee1`
- `paper/figures/fig3_yukawa_trichotomy_loeb.pdf` -- `48,672` B, SHA-256 `80275be3b99e8b5d121b6b415639f2140ccd6caccad6b86fcd07fca6cb8c9d83`
- `paper/figures/fig4_haar_momentum_stieltjes.pdf` -- `51,511` B, SHA-256 `7f71e7a8658694ba89cdb3b626a90b1b4abb3038c99b24d238d9e4f9469bc744`

### 4.2 Lean 4.36.0 Formalization (`OSTQD_P12`)

- `lean4/lean-toolchain` -- `25` B, `1` lines, SHA-256 `582a63f8f9c5128067b688778c1051cf1464c3ca9d57b9325025c051c29b774a`
- `lean4/lakefile.toml` -- `226` B, `11` lines, SHA-256 `9ae5fb8b153d6a59440b64cf8f9238def0087284dd3c588a53df787ac9f67b33`
- `lean4/lake-manifest.json` -- `3,145` B, `96` lines, SHA-256 `57280df2d85d75874afd3f0c8988215a285df0c45bbf6361e50dbd638920eea9`
- `lean4/CLEAN_BUILD_LOG.txt` -- `102,153` B, `651` lines, SHA-256 `475866849b1943981cc60f763789e7d9d7f18118599ad3cebf5d04ad859d56d6`
- `lean4/FORMAL_TO_CLAIM_MAP.md` -- `96,936` B, `273` lines, SHA-256 `97dcd8892d686cb622948895cac514d51553f3fffcefa6fbf54013530ac208ad`
- `lean4/OSTQD_P12.lean` -- `688` B, `19` lines, SHA-256 `45b7785a483156a703a5d06507c0210c22e5a1e2a3e18ede82b9f617a6657619`
- `lean4/OSTQD_P12/AxiomsCheck.lean` -- `13,688` B, `195` lines, SHA-256 `600c16d1aceb5c5c313479e0687956adaf8fc6e2e1977c4b2d508cd62b7cc64c`
- `lean4/OSTQD_P12/DiamondGluingCrossedProduct.lean` -- `94,125` B, `1,777` lines, SHA-256 `a3ba1ddd1bf7154e30eab466ad8125607cf971fe7d3ff63d9e4722a8a4fb2e42`
- `lean4/OSTQD_P12/DynamicFoliationHJXQOT.lean` -- `117,730` B, `2,045` lines, SHA-256 `85b59b7d2c6497be76a22da107e23530332c8b9c71f57153cf964c0000659e7d`
- `lean4/OSTQD_P12/EvaporationEndpointCensorship.lean` -- `59,000` B, `981` lines, SHA-256 `2972546f80f8d22e142788b59e94180dbddce3cb5272d18dced8bb853aedbf11`
- `lean4/OSTQD_P12/GluingObstruction.lean` -- `31,384` B, `596` lines, SHA-256 `e642d57cc6e2e0d94ae9f987f3b41ec0a523980686cfbe5fb8da76e544a3d8d1`
- `lean4/OSTQD_P12/HyperfiniteFoliation.lean` -- `42,407` B, `833` lines, SHA-256 `648e486b88e0dde9ab2eb0d8c2729b1d2d1eb508af8df76e257da6e855722f62`
- `lean4/OSTQD_P12/KMSPassivityDiscreteKruskal.lean` -- `49,035` B, `871` lines, SHA-256 `35a5dd1ddb81b8b65b5efc45ffe6bbc0d776f3d52d74f6d5cce5e695fad0517a`
- `lean4/OSTQD_P12/NonstandardTrichotomyLoeb.lean` -- `37,253` B, `690` lines, SHA-256 `1a6c971468e01e717217cc11970baf804ec565c0c449dfcfe5e32895b15583e0`
- `lean4/OSTQD_P12/OperatorPerspectiveCStarGNS.lean` -- `48,169` B, `885` lines, SHA-256 `3422b40c8331293d0320a9b00d8d9b0566cf262c94cff72c5f2cd49180bf888d`
- `lean4/OSTQD_P12/UltraproductHSMIAndHaar.lean` -- `45,466` B, `802` lines, SHA-256 `5327abc69a1f2018a7203203c846cf4442dbb1663b523be6d16584edfb47d4ae`
- `lean4/OSTQD_P12/VaidyaQESHSMIRecoil.lean` -- `52,227` B, `948` lines, SHA-256 `91a75610e6d2039f36cacc3638f3e21a93097a723fe969b2ac6d9ef323c91e36`

### 4.3 Build, Audit, Figure Generation, and Verification Scripts & Manifests

- `scripts/build_pdf.sh` -- `1,308` B, `39` lines, SHA-256 `a845f6fff0bbb17aba4bf3b9bb502a9e3e0abebd7432952151a1cb6915cf1f8f`
- `scripts/run_p12_verification.py` -- `11,741` B, `270` lines, SHA-256 `3bdecd8d776bf70ad5714ee10924baa81848dc221dda9b474fb60db0806abae0`
- `scripts/generate_p12_figures.py` -- `32,996` B, `669` lines, SHA-256 `4f48c33d3c17134f3efbf478dbd387d3ddf5a4ddfc09bba684d7156e53d2c1c9`
- `results/full_24_sha256.json` -- `22,050` B, `482` lines, SHA-256 `3eafa0f52521c1184c1696897bdb26a01839f90455d1f6566f99d19f281367a6`
- `results/figures_manifest.json` -- `856` B, `27` lines, SHA-256 `ebebc00a448c13fb8a1a7293ff43c6b5f3f9fe231c98de589f857d2d4e889c74`
- `scripts/verify_4d_planck_endpoint_string_ball.py` -- `43,425` B, `762` lines, SHA-256 `74e5c76678ce771caf1f86794d4af96767de13212c0ca36eaffe9cef1bcaab22`
- `scripts/verify_bfss_partial_deconfinement_hjx_mlsi.py` -- `46,928` B, `993` lines, SHA-256 `5ee12963ca301fff0f18b02cea430486ba314a36b9f7a54b8a9ddbe6112cafde`
- `scripts/verify_bfss_pfaffian_gram_rank.py` -- `60,570` B, `1,294` lines, SHA-256 `40a1677aa11eb10def9c62a24b209ef538c2e89ce8f584f95f4cd8ef927c732f`
- `scripts/verify_bfss_quadrupole_cubic_sumrule.py` -- `13,942` B, `342` lines, SHA-256 `9d0dccbe78ef24d20aedc2b6e383d756ed41475788641fe2c21f7c58e726aa26`
- `scripts/verify_bh_merger_reobservation_cloning.py` -- `38,608` B, `676` lines, SHA-256 `dd8c98ae4f18eca933c4cc624196aca831e93bd141d0e4efa6ba8fb6ec2d61c3`
- `scripts/verify_crossed_product_multipatch_dressing.py` -- `36,858` B, `686` lines, SHA-256 `114f98bb2a001edf7cc6afdc09cac200b6b4380bff59d5b367325bca1a6f027c`
- `scripts/verify_diamond_gluing_qsystem_hsmi.py` -- `72,199` B, `1,353` lines, SHA-256 `af2a347788c8de637cd1a3d5ba05a4723d96968bff4ed609c3ffc5b70e3e42ba`
- `scripts/verify_evaporation_dynamics_and_jt_proxy.py` -- `43,686` B, `814` lines, SHA-256 `8a0369c346c1d366f3bee743f8df13a14ffc59b4ac8333ac5956a09df17c7fea`
- `scripts/verify_haagerup_ovw_2cosheaf_descent.py` -- `39,443` B, `727` lines, SHA-256 `56a520654939f82c45330e17f84bc52f552780e7f9c29e81f65cce8790a7a6a5`
- `scripts/verify_haar_collapse_planar_momentum_stieltjes.py` -- `151,042` B, `3,272` lines, SHA-256 `f752aff6aad82f54a3e4ce353d04371d783f3c5b878ae78717a9fe63d7ec6d00`
- `scripts/verify_hadamard_tachyon_horizon_dissolution.py` -- `32,931` B, `589` lines, SHA-256 `b66e10fac19e5dc837728989692275c62d66dea9a9d567d0b5d3a3e7b500c5d9`
- `scripts/verify_hyperfinite_foliation_separation.py` -- `44,727` B, `920` lines, SHA-256 `f78794ad0bb4e93993b3ae361675f7f805ddf8437d772cac36342aeaf19b5cf4`
- `scripts/verify_intrinsic_signal_curvature_shift.py` -- `24,704` B, `644` lines, SHA-256 `b87c7b24625b7aebddcbd714ee9193ddc839befbb646fe2efdac31771af7824a`
- `scripts/verify_kerr_cauchy_censorship_exotic_r4.py` -- `22,837` B, `341` lines, SHA-256 `0aad58194e412f1878d171bb0e7abcf5b50ac13f477ff558e13169d6a348c063`
- `scripts/verify_nontracial_qot_afw_petz_lift.py` -- `62,640` B, `1,185` lines, SHA-256 `a2cd3022387722c22c173e82c3cc5af1bf00e65d2989e47e4543e7a8762c3a53`
- `scripts/verify_overlap_cocycle_weyl_obstruction.py` -- `47,167` B, `953` lines, SHA-256 `c67324a81a501f36fcce80201d0ccfaddc8171538219177053e794ac773f6576`
- `scripts/verify_planck_endpoint_myers_aehpv_lz.py` -- `59,760` B, `1,023` lines, SHA-256 `5f73d253f19ba0f1ee7722d6eed314a7c6d46a72c61e248f5c26b21ca870f9bc`
- `scripts/verify_proxy_appendix_collapse_falsifiability.py` -- `36,225` B, `640` lines, SHA-256 `4f3f745f21014ffd331b46c4d3d905725661e9968ddec3b0131d56a73c3d2308`
- `scripts/verify_proxy_appendix_spin_hjx_bakry_emery.py` -- `76,230` B, `1,577` lines, SHA-256 `6fda733d383b53e89995ca6e619419a67ac3a7a9104c38dc23946d1d198bdb4f`
- `scripts/verify_proxy_appendix_spin_qot_geodesics.py` -- `43,224` B, `938` lines, SHA-256 `7b1f7b234da89f4513528474b9c86e6adce2759b3f33d63605ef5a2e7d67f20f`
- `scripts/verify_qes_hsmi_recoil_fhsw_recovery.py` -- `39,629` B, `752` lines, SHA-256 `63fca7911df809c05233323231dd5e4a306f41f93e31bf5d9684991f29c4aec3`
- `scripts/verify_takesaki_foliation_qot_tracking.py` -- `35,643` B, `761` lines, SHA-256 `93eede9b88d38ad404560d6ad05c9814827a11c513d9e6beff2ffa1657dbddf8`
- `scripts/verify_vaidya_higher_l_qes_curvature.py` -- `32,468` B, `654` lines, SHA-256 `550c0dad63a3b73d02dced011c01fe79ad4267b6ce5b7ec0fb1aac20ffb80ba0`
- `scripts/verify_yukawa_trichotomy_loeb_hsmi.py` -- `43,449` B, `870` lines, SHA-256 `517e032f092ab5889b3d95c1d918238a6f47e565db7c0d3ff84264507070c9ed`

---

## 5. Two-Run Bitwise-Identical Python Audit Table (24/24 Scripts)

All 24 scripts below achieved `run1 == run2` bitwise identity on both raw stdout and canonical JSON summary digests (workspace `audited_clean` manifest canonical SHA-256: `1d09a63c50905e535a4cef4422b6923bf82645492c7c679fdc0c1db2ab2ca496`; standalone unpacked-archive `skipped_standalone` canonical manifest SHA-256: `20041ba549dd8324e3142c58f9accd7e98e9bfd1bcaa09f38a7d60cc058fdd65`):

| # | Script | Raw Stdout SHA-256 (Run 1 = Run 2) | Canonical JSON SHA-256 (Run 1 = Run 2) |
|---:|---|---|---|
| 1 | `scripts/verify_4d_planck_endpoint_string_ball.py` | `36f5271881f1c9d8d0fae22e3c8ed18047e9f24d4449d7e0f929a54f092aec16` | `e45c4941cf3d804baf7f7778a4402e254fbbf5adc796c4f9dae421c6bbaa7c53` |
| 2 | `scripts/verify_bfss_partial_deconfinement_hjx_mlsi.py` | `49310a526af6c598e08ea211f95570a2ef9827a1bb5a5d8d1504dd7dcb8609dd` | `0768deb613b03634c9f6ab0c493aa981631e07afc79717bcb31e696d8f11ca0c` |
| 3 | `scripts/verify_bfss_pfaffian_gram_rank.py` | `770835800cf95f10e457dc5c99677280359864850fbed48cabc6f41465d44800` | `e0984c62976f8cab1a1e5df65196a2c9f16130f156624e2a4ac568305772bd1f` |
| 4 | `scripts/verify_bfss_quadrupole_cubic_sumrule.py` | `aa1dcbe5db87b011a79bcb098c1a69b6c20b351416110b269f66d8e43dca3b63` | `42e3c33f9e1ecfdf171e1550c6fd306a68b29acdf2a095d4b343658ff0261307` |
| 5 | `scripts/verify_bh_merger_reobservation_cloning.py` | `42324adb34c8c949baf7c767607b81429f987e5f7c1fa5a6dd8f74ada685b758` | `6b47808ccce48efe16ebc1266cc42a9e16ade4d9e9412bc1ac2ff0ca28a3c722` |
| 6 | `scripts/verify_crossed_product_multipatch_dressing.py` | `1de0f80a585b6a4b19368e96b9d064ba03639e3ff3e330514c68b7e134244f0c` | `5a4ba7f297a833c45c12724f79c82bcc67c931660f916e1cc854739e8f3b6a33` |
| 7 | `scripts/verify_diamond_gluing_qsystem_hsmi.py` | `3b4d42f65e96ad39c24b75f5e3eb4b8de9e7664b01a9ceba0a8fcf11969934da` | `d9f696003e310ff4c440a0920237678992d4ef8464183a1238a02c26e11b6889` |
| 8 | `scripts/verify_evaporation_dynamics_and_jt_proxy.py` | `29141e756fb8e62943dab7d1e15dd7f3c6971016680af361fbada69528fef79b` | `620d64e01e9199f05adf3be5f3accc3bb4e2e0e9634a10299e851b215207de01` |
| 9 | `scripts/verify_haagerup_ovw_2cosheaf_descent.py` | `d98763f77d6c4cb39d3537b54e8084acd6b56c61becdc06d2cff6b74efefb7b1` | `39b7422d04c5c3127b5b255d214bc094f93038b9512d37064f777d24fdfde8da` |
| 10 | `scripts/verify_haar_collapse_planar_momentum_stieltjes.py` | `d7daa8800a12927ade74c511203720cf21cf790d45897287fd5022867a9f048b` | `60ee733afa3d75bdb3ac947d590238a0857bb924ff163a90821192c483aadd56` |
| 11 | `scripts/verify_hadamard_tachyon_horizon_dissolution.py` | `6f8045bd0e5a40f375b1a8a06909cbf408244840ddefed957905786a2cd5e892` | `f9cb01d28010c240ce37989d189d3234d1b93e73dd5de9b8a584fdb2187f5c45` |
| 12 | `scripts/verify_hyperfinite_foliation_separation.py` | `fb7e76cd2845c37d2292d506309477ef961b088d34d06e125be6d3d7b1c1f907` | `30ef14a2bdae2acdfe0e920cfe2a216fab23acdc184e506d08c64129a23c222b` |
| 13 | `scripts/verify_intrinsic_signal_curvature_shift.py` | `4b1c3a5ba75d8549a7365e907990e2327b4f896495a035e912c888adff59988c` | `64fb6766acc76f3e66de5a7a07f1ed3d9298abb9206f3e2aabd93249026b0bb2` |
| 14 | `scripts/verify_kerr_cauchy_censorship_exotic_r4.py` | `f4d9260fe427943eb93f67b23dbd950946e7d52fe0def08415a5aa10a1d0be0d` | `6d660a6e9290b6eedec88ea6ffd824ce7ac23aaf9994291f322f4468062583c0` |
| 15 | `scripts/verify_nontracial_qot_afw_petz_lift.py` | `fbe2d9814617695d133f0c63e6f4b39077f7479329845541c325aba3fdf020d2` | `46e8ce298c1bc3ef5ee5422fb124210ffb4d92694d79c0f276a36df7b1784223` |
| 16 | `scripts/verify_overlap_cocycle_weyl_obstruction.py` | `72e25253283d9b0905d9f22ee6d77612494b80054db28cf0c8ed1e8771c67ec7` | `fcb76f87b6d725826c6a5b5d010a98bc2e2c1b6a3db81fe6364ddf3080c1568a` |
| 17 | `scripts/verify_planck_endpoint_myers_aehpv_lz.py` | `06114dc17eec5ffaf789150eeb28fa293eb1f8d2fd995783382598cc7498ad46` | `ca99313afc8a4d1af78cf5f60852c723f1b661feb72bfcc8c273d6fbe39af880` |
| 18 | `scripts/verify_proxy_appendix_collapse_falsifiability.py` | `9e77cb6611d79be921a863b1a850821b4e57724de5a0018a28917646a6863ca9` | `02e8128fcbb2acfc961d4ae063c49231ac42b20a84a8a194c8304126478e8d64` |
| 19 | `scripts/verify_proxy_appendix_spin_hjx_bakry_emery.py` | `dd0efc8a4caa6cdae9916a055e0be4139a340bc8d3e97144604efe0fbf9bb27b` | `7e8d2784278307d272538f813546785f10d5c334eae5f7badbf01e301ed4f6bf` |
| 20 | `scripts/verify_proxy_appendix_spin_qot_geodesics.py` | `c3bbc98b61f922efe02140d00cb524dfcb604a43a2a44c44d096c2f82d168da6` | `69bbaac1daf854742c73884b89fbfb71728bfc47caa8188dd018d96b61fa2f3c` |
| 21 | `scripts/verify_qes_hsmi_recoil_fhsw_recovery.py` | `c0063f7cb30cada39bfff5f59694ecb78012e5e2ed2849ea60dd0aa954b14370` | `fb8f0cd68fbf595da2f9a171fc1bfe23f69e3b66a5fcd7014e7ab1927e11ee4b` |
| 22 | `scripts/verify_takesaki_foliation_qot_tracking.py` | `19a3ac2129dd09a941262ff053e3b96db65c9efa6d2e2586dd302fca8520e768` | `5e0d808ca578e9b596b1c09148c06dd8b9fdbe1954f238c9f4ef8475cf7a1334` |
| 23 | `scripts/verify_vaidya_higher_l_qes_curvature.py` | `cfc8989c6ec1d154fbc08c94e461b678941703f67cc0c591b84de4b411fa9740` | `da450175082c8edf723d0a174db45fba84213c3eeb8de6dbd7bd1db9b554ad86` |
| 24 | `scripts/verify_yukawa_trichotomy_loeb_hsmi.py` | `955d28fdd849dc6f01dcf8e6efec4d6fd23f7b89f1b14f5f68edb3cc3fa95bd4` | `ebd3b4c24faf235bc7750e6a666977becbdd913323b2e0c62624faa39bbdfd4c` |

---

## 6. Independent Reproduction Commands

From the unpacked `57`-file public distribution archive root under Linux (WSL2 Ubuntu 24.04; tested Python environment with minimum-version constraints in `requirements.txt`):

```bash
# 0. Optional: install Python dependencies meeting minimum-version constraints into a clean environment
python3 -m pip install -r requirements.txt

# 1. Verify Lean 4.36.0 clean build and axiom bijection (online: fetch Mathlib4 v4.36.0 cache first)
cd lean4 && lake exe cache get && lake build && cd ..

# 2a. Run the 2x deterministic verification harness standalone (reproduces all 24 raw/canonical hashes;
#     explicitly prints `hyg=SKIP` and records `"stdout_hygiene_status": "skipped_standalone"` with
#     `"stdout_hygiene_clean": null` when excluded author-side `scripts/audit_p12_hygiene.py` is absent,
#     while retaining full live stdout-hygiene scanning `"audited_clean"` inside the author workspace)
/usr/bin/python3 -u -B -W error scripts/run_p12_verification.py --out results/full_24_sha256.json

# 2b. Or run all 24/24 deterministic Python verification scripts directly via a standalone shell loop
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 \
    LC_ALL=C.UTF-8 LANG=C.UTF-8 bash -euo pipefail -c '
for s in scripts/verify_*.py; do
  h1=$(/usr/bin/python3 -u -B -W error "$s" | sha256sum | cut -d" " -f1)
  h2=$(/usr/bin/python3 -u -B -W error "$s" | sha256sum | cut -d" " -f1)
  test "$h1" = "$h2"
  printf "OK %s %s\n" "$h1" "$s"
done'

# 3. Regenerate 4 deterministic vector PDF figures (reproduces results/figures_manifest.json and paper/figures/*.pdf)
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 \
    LC_ALL=C.UTF-8 SOURCE_DATE_EPOCH=1700000000 \
    /usr/bin/python3 -u -B -W error scripts/generate_p12_figures.py

# 4. Run 4-pass deterministic monograph PDF build (executable bit 0o755 preserved by unzip)
SOURCE_DATE_EPOCH=1700000000 ./scripts/build_pdf.sh
```

In the full author-side workspace (where the excluded governance scripts `scripts/audit_p12_hygiene.py` and `scripts/audit_paper_pub.py` are present alongside the `57` archived files), `scripts/run_p12_verification.py` automatically imports `scan_stdout_hygiene` from `scripts/audit_p12_hygiene.py` for full live stdout-hygiene scanning (`hyg=1`, `"stdout_hygiene_status": "audited_clean"`), and the dual governance auditors are invoked as:

```bash
# 5. Author-side static AST, hygiene, Lean bijection, and full publication-gate auditors
/usr/bin/python3 -u -B -W error scripts/audit_p12_hygiene.py --json-out results/full_hygiene_audit.json
/usr/bin/python3 -u -B -W error scripts/audit_paper_pub.py --png-dir /tmp/p12_v65_final_png --dpi 150 --require-docs --json-out results/pub_audit.json
```

---

## 7. Distribution

The 56 files comprise three documentation and dependency files, seven manuscript and figure files, seventeen Lean files, twenty-seven scripts and two result manifests. Python and Lean outcomes refer to the supplied computational records. The PDF was built twice with pdfTeX (TeX Live 2025/dev, Debian) and BibTeX. Output bytes can depend on the TeX installation and font maps. The author disclosure is on page 42. The standalone Python runner omits the optional author-side hygiene scan.
