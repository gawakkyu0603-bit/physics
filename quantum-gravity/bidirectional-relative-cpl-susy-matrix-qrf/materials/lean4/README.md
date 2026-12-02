# OSTQD_SUSY_RCPL — Lean 4.36.0 Formalization (Paper 6)

Self-contained Lean 4.36.0 + Mathlib4 (`v4.36.0`) formalization accompanying Paper 6:
*Bidirectional Relative-CPL Rigidity, Additive $d \le M$ Obstructions, and Fixed-Background Supersymmetric Matrix-QRF Realizations*.

## Toolchain & Dependencies
- Lean toolchain: `leanprover/lean4:v4.36.0` (see `lean-toolchain`)
- Mathlib4: `v4.36.0` (`fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, pinned in `lakefile.toml` and `lake-manifest.json`)
- Standard axioms only: `[propext, Classical.choice, Quot.sound]` (0 `sorry`, 0 `admit`, 0 `axiom`, 0 `unsafe`, 0 `implemented_by`, 0 `extern`, 0 `native_decide`).

## Module Architecture (7 Modules + `AxiomCheck.lean` — 148 Audited Public Declarations: 131 Primary + 17 Ring Helpers)

To maintain an exact verification boundary (matching Section 8.1 and Table 4 of `paper/main.pdf`), each module below explicitly distinguishes **substantive formalized operator theorems** from **lightweight algebraic cores or assumed hypotheses**. Every public `theorem` and `lemma` across all seven library modules is audited in `AxiomCheck.lean` (**0** unaudited public declarations).

1. **`OSTQD_SUSY_RCPL/WardEOMIdentity.lean`** (15 verified declarations — algebraic consequences of assumed `hWard`)
   - Accepts the linearized Ward--EOM relation ($V_c^{\mathrm{tot}}\mathcal{A}^\dagger = g^2 r^2 \mathcal{A}^\dagger + E_{\mathrm{op}}^\dagger$) as hypothesis `hWard` (the full index-explicit action-to-Hessian derivation for massless SYM and $SO(6)$-axis BMN is presented analytically in Section 5 and Appendix B and verified via full polarization Hessians in S1);
   - Non-Abelian Gauss-constraint kinetic metric $K_c = 1 + r^{-2} \mathcal{A}^\dagger\mathcal{A}$ (`gaussKineticMetric_quad_ge_normSq`),
   - Exact Ward–EOM identity $K_c V_c^{\mathrm{tot}} = V_c^{\mathrm{BFG}} + r^{-2}\mathcal{A}^\dagger E_{\mathrm{op}}$ (`ward_eom_KV_identity`, `ward_eom_commutator_KV`),
   - On-shell 1/2-BPS restoration (`ward_eom_onshell_bps_restoration`),
   - Commuting-$K_c V_c^{\mathrm{tot}}$ insufficiency witness (`commuting_KV_not_sufficient_for_BFG`),
   - Massless Yang–Mills EOM trace sign (`ym_eom_trace_eq_commutator_frobSq`, `ym_eom_trace_nonneg`),
   - Transverse BMN $SO(6)$ fermion gap protection (`transverse_fermion_gap_lower_bound`, `transverse_fermion_no_zero_mode`) vs. $SO(3)$ point-background zero-mode crossing at $r = \mu/(4g)$ (`bmn_so3_axis_fermion_zero_mode_crossing`),
   - Sylvester negative-direction existence equivalence (`sylvester_negative_direction_iff`; full inertia multiplicity count checked in S1).

2. **`OSTQD_SUSY_RCPL/FermionicDiracTilt.lean`** (19 verified declarations — centered AM--GM & full-domain crossover theorems + scalar cores)
   - Zero-force BPS Dirac-sea tilt: $g$-independence (`dirac_cosine_g_independent`), strict monotonicity in $r$ (`diracModeOverlap_strictMono_r`), multi-mode product decay (`fermionic_multimode_orthogonality`),
   - Traceless $N_{\mathrm{BH}} = 2$ global $SO(D)$ frame non-removability, strict penalty, and general-$SO(D)$ unit-vector bound (`traceless_two_color_soD_irreducible`, `traceless_two_color_soD_strict_penalty`, `traceless_two_color_general_soD_bound`),
   - **General-$N_{\mathrm{BH}}\ge 1$ centered ($\sum_i \mathbf{x}_i = 0$) AM--GM global $SO(D)$ frame non-removability** (`centered_multicolor_soD_irreducible`),
   - **Exact existence, uniqueness, and full-domain real-boson crossover equivalence** $p_F^{(1)}(Z) < p_B^{(1,\mathbb{R})}(Z) \iff 4+4u-u^3 > 0 \iff 1 < Z < (1+u_*)^4$ (`exists_unique_real_crossover_root`, `fermionic_dominates_bosonic_root_iff`, `fermionic_dominates_bosonic_iff`, `fermionic_dominates_bosonic_up_to_crossover`, `fermionic_dominates_bosonic_exterior`) and **crossover equality at the golden-ratio complex threshold** $Z_*^{(\mathbb{C})} = 9+4\sqrt{5}$ (`complex_boson_crossover_exact`; full-domain comparison follows algebraically and is checked in S2),
   - Canonical 't Hooft monomial scaling ratio (`thooft_coupling_ratio_fermion_vs_boson` using $\lambda_{\mathrm{eff}}(r) = N/(gr^3)$).

3. **`OSTQD_SUSY_RCPL/SpectralTraceNorm.lean`** (31 verified declarations — substantive, built atop Mathlib's finite-dimensional spectral theorem)
   - Finite-dimensional spectral indicator projector `spectralIndicator hE τ` (Hermiticity, idempotency, exact Loewner inequalities $\tau P_\tau \le E$ and $(1-\tau)(1 - P_\tau) \le 1 - E$),
   - Schatten-1 trace norm `hermTraceNorm` with exact Hermitian sign unitary `hermSign`, dual contraction equivalence (`dual_contraction_le_hermTraceNorm`, `hermTraceNorm_le_of_contraction_bound`), triangle inequality (`hermTraceNorm_add_le`),
   - Multi-Kraus gentle measurement lemma in literal `hermTraceNorm` (`multi_kraus_gentle_measurement_traceNorm`).

4. **`OSTQD_SUSY_RCPL/ForwardRelativeCPL.lean`** (16 verified declarations — substantive)
   - Uniform normalized forward localization in literal `hermTraceNorm` on `spectralIndicator` (`forward_relative_cpl_uniform_localization`),
   - Sharp $d < M$ dimension lower bound $\delta_F \ge 1 - d/M$ (`forward_rcpl_dimension_lower_bound`),
   - Weight-independent rank-1 replacer floor $\delta_F \ge 1 - 1/M$ (`rank1_replacer_weight_independent_floor`),
   - Concrete $3\times 3$ Kraus-operator $\mathbb{C}^3$ cross-branch flooding no-go witness (`c3_cross_branch_flooding_nogo` via `c3FloodKraus`, `cpApply`, `cpDual`, and literal `hermTraceNorm`).

5. **`OSTQD_SUSY_RCPL/BidirectionalRigidity.lean`** (23 verified declarations — substantive)
   - Uniform normalized bidirectional relative-CPL rigidity in literal `hermTraceNorm` on `spectralIndicator` (`bidirectional_relative_cpl_uniform_rigidity`),
   - Floor-protected normalized rigidity for physical full-rank channels (`floor_protected_normalized_rigidity`, requiring $\mathrm{Tr}\,\rho = 1$ and $q_x > 0$),
   - Full-rank effect obstruction for arbitrary finite $(d, M)$ (`universal_full_rank_effect_obstruction`, `retrodiction_floor_antitone`),
   - **Norm-Subunit Effect Obstruction** (`norm_subunit_effect_obstruction`) and **Additive $1 \le d \le M$ Obstruction Theorem** (`exact_d_le_M_additive_collapse`), proving $\delta_F + \delta_B \ge 1$ for every non-PVM $M$-outcome instrument on $\mathbb{C}^d$ with $1 \le d \le M$ (tightly saturated across $d=M\ge 2$ by the family $\delta_F=\lambda, \delta_B=1-\lambda$), alongside the earlier linear/quadratic forms (`universal_d_eq_M_bidirectional_collapse`, `c2_collapse_corollary`),
   - Concrete $3\times 3$ Kraus-operator $2\sqrt{2}$ leading-constant saturation witness on $\mathbb{C}^3$ (`c3_bidirectional_two_sqrt_two_saturation` via `c3SatKraus`, `cpApply`, `cpDual`, and literal `hermTraceNorm`).

6. **`OSTQD_SUSY_RCPL/ProcessTensorComb.lean`** (13 primary theorems + 8 `ZSqrt2` ring helpers = 21 verified declarations — substantive $U_{\mathrm{dep}}$/$U_{\mathrm{backflow}}$ + scalar-level algebraic cores)
   - Exact $10\times 10$ Stinespring unitary $U_{\mathrm{dep}}$ (`U_dep_unitary_left`, `U_dep_unitary_right`, `U_dep_kraus_eq_stinespring`), completely depolarizing primitive marginal (`U_dep_marginal_is_completely_depolarizing`), fresh-bath cross-branch error $1/2$ vs. retained-comb exact zero contradiction (`U_dep_fresh_cross_branch`, `U_dep_retained_comb_zero_contradiction`),
   - Exact $4\times 4$ non-Markovian backflow unitary $U_{\mathrm{backflow}}$ (`U_backflow_unitary`, `U_backflow_fresh_zero_comb_one`, `U_backflow_fresh_zero_contradiction`; $\delta_B^{\mathrm{comb}}=+\infty$ is inferred from these matrix identities under $\inf\emptyset=+\infty$ rather than formalized as an extended-real infimum),
   - **Memory-Conditioned Comb Full-Rank Obstruction (scalar-level algebraic core)** (`memory_conditioned_comb_full_rank_obstruction`): takes fresh-side lower bounds and memory inequalities as scalar hypotheses to prove $\max(0, 1-\lambda-\mu_B) \le \delta_B^{\mathrm{comb}}$, $1 \le \delta_F^{\mathrm{comb}} + \delta_B^{\mathrm{comb}} + \mu_F + \mu_B$, and $\frac{1-\lambda-\mu_B}{2-\lambda-\mu_B} \le \eta_B^{\mathrm{comb}}$ whenever $1-\lambda-\mu_B > 0$ (operator-to-scalar reduction of Proposition 1(c) is carried out analytically in Section 4 and checked numerically in S5/S6),
   - Quadratic-form triangle inequality (`markov_conditioned_comb_recovery_forward_and_backward`) and scalar reset-interpolation identity (`bath_reset_interpolation_exact_saturation`).

7. **`OSTQD_SUSY_RCPL/IntrinsicCliffordGauss.lean`** (14 primary theorems + 9 `GaussZ` ring helpers = 23 verified declarations — substantive 16D operator Clifford theorems + trace/index cores)
   - Concrete $4\times 4$ Jordan–Wigner $\mathrm{Cl}_4$ realization: Hermiticity, CAR, Majorana CAR, chirality $\Gamma_5$, non-commutativity of the even subalgebra $\mathrm{Cl}_4^0$ (`even_clifford_subalgebra_noncommutative`),
   - Trace-cyclicity $U(N)$ gauge invariance (`riesz_probe_majorana_gauge_invariant`), Dirac-sea real-symmetry vanishing (`dirac_sea_real_symmetry_vanishing`), pure-probe bilinear chirality commutativity (`probe_bilinear_commutes_with_gamma5`), excited-string symmetry-breaking witness (`excited_string_symmetry_breaking_nonzero`),
   - **Parity-superselection-consistent 16D composite probe$\,\otimes\,$cluster Clifford algebra** ($\hat M_\alpha = M_\alpha\otimes\mathbf{1}_4$, $\hat\Theta_\beta = \Gamma_5\otimes M_\beta$): 8-generator composite CAR (`jwOp_composite_car`), simultaneous antisymmetry / probe-odd / cluster-odd / **total-parity-even** properties of $C_{\alpha\beta}^{\mathrm{op}}$ (`opCrossBilinear_properties`), exact operator-level characterization $\sum \Pi_{\beta\alpha} C_{\alpha\beta}^{\mathrm{op}} = 0 \iff \Pi^\top = \Pi$ (`opCrossBilinear_contraction_eq_zero_iff`), and explicit physical even-total-parity transition witness $-2\neq 0$ (`opCrossBilinear_even_sector_witness`).

## Reproducing Verification

```bash
lake build OSTQD_SUSY_RCPL
lake env lean OSTQD_SUSY_RCPL/AxiomCheck.lean
```

Full archived verification output is recorded in `VERIFICATION_LOG.txt` (**148** audited public declarations in `AxiomCheck.lean` = 131 primary theorems/lemmas + 17 ring-homomorphism helpers, **0** unaudited public declarations, 100% standard axioms only, 0 errors, 0 code/linter warnings [with Mathlib `module`-system import advisory lines noted transparently], 0 forbidden tokens).
