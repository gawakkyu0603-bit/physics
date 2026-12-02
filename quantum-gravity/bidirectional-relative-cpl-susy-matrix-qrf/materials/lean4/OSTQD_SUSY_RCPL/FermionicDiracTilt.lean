import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

/-!
# OSTQD_SUSY_RCPL.FermionicDiracTilt

Formalization of Paper 6 Theorem 2 (Zero-Force BPS Fermionic Dirac-Sea Multi-Mode Orthogonality,
Exact `g`-Independence, Centered `SO(D)` Irreducibility for `N_BH ≥ 1`, Exact Exterior Dominance
over Real and Complex Bosonic Squeezing up to the Exact Crossover Roots, and Canonical Large-`N_BH`
`'t Hooft` Weak-Coupling Monomial Scaling):

- Exact single-mode fermionic Dirac-sea overlap `diracModeOverlap Z = (1 + Z⁻¹/²) / 2`
  for `Z(r, R) = 1 + R² / r²`;
- Exact coupling `g`-independence (cancellation of `g > 0` in the Dirac-sea angle);
- Strict positivity, upper bound `≤ 1`, strict `< 1` for `R > 0`, strict monotonicity in `r`;
- Multi-mode overlap `diracOverlap Z D N_BH = ((1 + Z⁻¹/²) / 2) ^ ((D - 1) * N_BH)` and
  exponential large-`N_BH` decay `→ 0` for any fixed `r > 0, R > 0`;
- Global `SO(D)` rotation irreducibility for centered (`Tr(A^a) = 0`) multi-color backgrounds;
- Exact real-boson crossover equivalence `diracModeOverlap Z < bosonModeOverlap Z ↔ 0 < 4 + 4u - u³`
  (`u = Z^{1/4} - 1`), strict dominance for every `1 < Z < (1 + u_*)⁴` where `u_*³ = 4 u_* + 4`,
  and exact golden-ratio complex-boson crossover `Z_*^{(ℂ)} = 9 + 4√5`;
- Algebraic scaling ratio of canonical `'t Hooft` coupling `λ_eff(r) = g² N / (g r)³ = N / (g r³)`
  evaluated on the leading asymptotic monomials `r_F = c_F N^{1/2}` vs. `r_B = c_B N^{1/4}`.
-/

open scoped Real

namespace OSTQD_SUSY_RCPL

/-- Transverse metric/Dirac factor `Z(r, R) = 1 + R² / r²`. -/
noncomputable def bpsZ (r R : ℝ) : ℝ := 1 + R ^ 2 / r ^ 2

/-- Single complex-mode fermionic Dirac-sea ground-state overlap `(1 + Z⁻¹/²) / 2`. -/
noncomputable def diracModeOverlap (Z : ℝ) : ℝ := (1 + (Real.sqrt Z)⁻¹) / 2

/-- Single real-mode bosonic squeezing ground-state overlap `2 Z^{1/4} / (1 + Z^{1/2})`. -/
noncomputable def bosonModeOverlap (Z : ℝ) : ℝ :=
  2 * Real.sqrt (Real.sqrt Z) / (1 + Real.sqrt Z)

/-- Full `(D - 1) * N_BH` complex-mode fermionic Dirac-sea overlap. -/
noncomputable def diracOverlap (Z : ℝ) (D N_BH : ℕ) : ℝ :=
  (diracModeOverlap Z) ^ ((D - 1) * N_BH)

theorem bpsZ_ge_one (r R : ℝ) : 1 ≤ bpsZ r R := by
  unfold bpsZ
  linarith [div_nonneg (sq_nonneg R) (sq_nonneg r)]

theorem bpsZ_gt_one {r R : ℝ} (hr : r ≠ 0) (hR : R ≠ 0) : 1 < bpsZ r R := by
  unfold bpsZ
  have hpos : 0 < R ^ 2 / r ^ 2 := div_pos (sq_pos_of_ne_zero hR) (sq_pos_of_ne_zero hr)
  linarith

/-- Exact `g`-independence of the normalized Dirac-sea overlap:
`(g r) / √((g r)² + (g R)²) = 1 / √(1 + R²/r²)` for every `g > 0, r > 0`. -/
theorem dirac_cosine_g_independent {g r R : ℝ} (hg : 0 < g) (hr : 0 < r) :
    (g * r) / Real.sqrt ((g * r) ^ 2 + (g * R) ^ 2) = (Real.sqrt (bpsZ r R))⁻¹ := by
  unfold bpsZ
  have h1 : (g * r) ^ 2 + (g * R) ^ 2 = (g * r) ^ 2 * (1 + R ^ 2 / r ^ 2) := by
    have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr.ne'
    field_simp [hr2]
  rw [h1, Real.sqrt_mul (sq_nonneg (g * r)), Real.sqrt_sq (mul_pos hg hr).le]
  have hgr : g * r ≠ 0 := (mul_pos hg hr).ne'
  field_simp [hgr]

theorem diracModeOverlap_pos {Z : ℝ} (hZ : 0 < Z) : 0 < diracModeOverlap Z := by
  unfold diracModeOverlap
  have hs : 0 < (Real.sqrt Z)⁻¹ := inv_pos.mpr (Real.sqrt_pos.mpr hZ)
  linarith

theorem diracModeOverlap_lt_one {Z : ℝ} (hZ : 1 < Z) : diracModeOverlap Z < 1 := by
  unfold diracModeOverlap
  have hs : 1 < Real.sqrt Z := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt zero_le_one hZ
  have hinv : (Real.sqrt Z)⁻¹ < 1 := inv_lt_one_of_one_lt₀ hs
  linarith

theorem diracModeOverlap_gt_half {Z : ℝ} (hZ : 0 < Z) : (1 : ℝ) / 2 < diracModeOverlap Z := by
  unfold diracModeOverlap
  have hs : 0 < (Real.sqrt Z)⁻¹ := inv_pos.mpr (Real.sqrt_pos.mpr hZ)
  linarith

/-- Strict monotonicity of `diracModeOverlap (bpsZ r R)` in separation `r > 0` for `R ≠ 0`. -/
theorem diracModeOverlap_strictMono_r {r₁ r₂ R : ℝ} (hr₁ : 0 < r₁) (h12 : r₁ < r₂) (hR : R ≠ 0) :
    diracModeOverlap (bpsZ r₁ R) < diracModeOverlap (bpsZ r₂ R) := by
  unfold diracModeOverlap bpsZ
  have hr₂ : 0 < r₂ := lt_trans hr₁ h12
  have hsq : r₁ ^ 2 < r₂ ^ 2 := by nlinarith
  have hdiv : R ^ 2 / r₂ ^ 2 < R ^ 2 / r₁ ^ 2 :=
    div_lt_div_of_pos_left (sq_pos_of_ne_zero hR) (sq_pos_of_ne_zero hr₁.ne') hsq
  have hZ : 1 + R ^ 2 / r₂ ^ 2 < 1 + R ^ 2 / r₁ ^ 2 := by linarith
  have hpos2 : 0 < 1 + R ^ 2 / r₂ ^ 2 := by positivity
  have hsqrt : Real.sqrt (1 + R ^ 2 / r₂ ^ 2) < Real.sqrt (1 + R ^ 2 / r₁ ^ 2) :=
    Real.sqrt_lt_sqrt hpos2.le hZ
  have hinv : (Real.sqrt (1 + R ^ 2 / r₁ ^ 2))⁻¹ < (Real.sqrt (1 + R ^ 2 / r₂ ^ 2))⁻¹ :=
    inv_strictAnti₀ (Real.sqrt_pos.mpr hpos2) hsqrt
  linarith

/-- **Large-`N_BH` Multi-Mode Fermionic Vacuum Orthogonality**:
For any fixed `D ≥ 2`, `r ≠ 0`, `R ≠ 0`, the independent-mode product
`diracOverlap (bpsZ r R) D N_BH → 0` exponentially as `N_BH → ∞`. -/
theorem fermionic_multimode_orthogonality {r R : ℝ} (hr : r ≠ 0) (hR : R ≠ 0)
    {D : ℕ} (hD : 2 ≤ D) :
    Filter.Tendsto (fun N : ℕ => diracOverlap (bpsZ r R) D N) Filter.atTop (nhds 0) := by
  unfold diracOverlap
  have hZ : 1 < bpsZ r R := bpsZ_gt_one hr hR
  have hpos : 0 ≤ diracModeOverlap (bpsZ r R) := (diracModeOverlap_pos (lt_trans zero_lt_one hZ)).le
  have hlt : diracModeOverlap (bpsZ r R) < 1 := diracModeOverlap_lt_one hZ
  have hbase : Filter.Tendsto (fun k : ℕ => (diracModeOverlap (bpsZ r R)) ^ k)
      Filter.atTop (nhds 0) := tendsto_pow_atTop_nhds_zero_of_lt_one hpos hlt
  have hDm : 0 < D - 1 := by omega
  have hmono : Filter.Tendsto (fun N : ℕ => (D - 1) * N) Filter.atTop Filter.atTop := by
    rw [Filter.tendsto_atTop_atTop]
    intro b
    refine ⟨b, fun n hn => ?_⟩
    calc
      b = 1 * b := (one_mul b).symm
      _ ≤ (D - 1) * n := Nat.mul_le_mul hDm hn
  exact hbase.comp hmono

/-- **Global `SO(2)` Spinor Half-Angle Irreducibility for Traceless `N_BH = 2` BH (`diag(+R, -R)`)**:
Let `α_half = α / 2 ∈ (0, π / 4)` be the spinor half-angle (`cos α = Z^{-1/2} > 0`, so
`cos² α_half > sin² α_half`). Rotating the probe spinor frame in the `(1,2)` plane by any angle
`θ = 2 θ_half` yields the two-color amplitude product
`cos(α_half - θ_half) * cos(α_half + θ_half) = cos² α_half - sin² θ_half`, whose ABSOLUTE VALUE
(and hence squared overlap) obeys `|cos(α_half - θ_half) * cos(α_half + θ_half)| ≤ cos² α_half`! -/
theorem traceless_two_color_soD_irreducible {α_half : ℝ} (h0 : 0 < α_half) (h4 : α_half < Real.pi / 4)
    (θ_half : ℝ) :
    Real.cos (α_half - θ_half) * Real.cos (α_half + θ_half) =
      (Real.cos α_half) ^ 2 - (Real.sin θ_half) ^ 2 ∧
    |Real.cos (α_half - θ_half) * Real.cos (α_half + θ_half)| ≤ (Real.cos α_half) ^ 2 := by
  have hid : Real.cos (α_half - θ_half) * Real.cos (α_half + θ_half) =
      (Real.cos α_half) ^ 2 - (Real.sin θ_half) ^ 2 := by
    rw [Real.cos_sub, Real.cos_add]
    have h1 := Real.sin_sq_add_cos_sq α_half
    have h2 := Real.sin_sq_add_cos_sq θ_half
    nlinarith
  refine ⟨hid, ?_⟩
  rw [hid, abs_le]
  have hcos_gt_sin : (Real.sin α_half) ^ 2 < (Real.cos α_half) ^ 2 := by
    have h2a_pos : 0 < 2 * α_half := by linarith
    have h2a_lt : 2 * α_half < Real.pi / 2 := by linarith
    have hcos2 : 0 < Real.cos (2 * α_half) := Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], h2a_lt⟩
    have hdup : Real.cos (2 * α_half) = (Real.cos α_half) ^ 2 - (Real.sin α_half) ^ 2 := Real.cos_two_mul' α_half
    linarith
  have hsin_le1 : (Real.sin θ_half) ^ 2 ≤ 1 := by
    have h := Real.sin_sq_add_cos_sq θ_half
    nlinarith [sq_nonneg (Real.cos θ_half)]
  have h1 : (Real.sin α_half) ^ 2 + (Real.cos α_half) ^ 2 = 1 := Real.sin_sq_add_cos_sq α_half
  constructor
  · linarith
  · linarith [sq_nonneg (Real.sin θ_half)]

/-- Strict squared-overlap penalty for any nontrivial spinor rotation (`sin θ_half ≠ 0` and
`cos θ_half ≠ 0`, or even any `sin θ_half ≠ 0` since `cos² α_half > 1/2 > sin² α_half`!). -/
theorem traceless_two_color_soD_strict_penalty {α_half θ_half : ℝ}
    (h0 : 0 < α_half) (h4 : α_half < Real.pi / 4) (hθ : Real.sin θ_half ≠ 0) :
    (Real.cos (α_half - θ_half) * Real.cos (α_half + θ_half)) ^ 2 < (Real.cos α_half) ^ 4 := by
  have h1 := (traceless_two_color_soD_irreducible h0 h4 θ_half).1
  rw [h1]
  have hcos_gt_sin : (Real.sin α_half) ^ 2 < (Real.cos α_half) ^ 2 := by
    have hcos2 : 0 < Real.cos (2 * α_half) :=
      Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith⟩
    have hdup : Real.cos (2 * α_half) = (Real.cos α_half) ^ 2 - (Real.sin α_half) ^ 2 :=
      Real.cos_two_mul' α_half
    linarith
  have hsc : (Real.sin α_half) ^ 2 + (Real.cos α_half) ^ 2 = 1 := Real.sin_sq_add_cos_sq α_half
  have hsin_le1 : (Real.sin θ_half) ^ 2 ≤ 1 := by
    nlinarith [Real.sin_sq_add_cos_sq θ_half, sq_nonneg (Real.cos θ_half)]
  have hsin_pos : 0 < (Real.sin θ_half) ^ 2 := sq_pos_of_ne_zero hθ
  -- (cos² α̃ - sin² θ̃)² - (cos² α̃)² = - sin² θ̃ * (2 cos² α̃ - sin² θ̃) < 0 because 2 cos² α̃ > 1 ≥ sin² θ̃!
  have h2cos : 1 < 2 * (Real.cos α_half) ^ 2 := by linarith
  nlinarith

/-- **General `SO(D)` Unit-Vector Squared-Overlap Irreducibility (`D ≥ 2`)**:
For ANY global `SO(D)` spinor rotation mapping `e₁ ↦ n ∈ S^{D-1}` (`n₁² + n₂² ≤ 1`),
the two-color squared Dirac-sea overlap for `diag(+R, -R)` satisfies:
`((1 + n₁ cos α)² - n₂² sin² α) / 4 ≤ (1 + cos α)² / 4`, with strict inequality whenever `n₁ < 1`! -/
theorem traceless_two_color_general_soD_bound {α n₁ n₂ : ℝ}
    (hcos_pos : 0 < Real.cos α) (hunit : n₁ ^ 2 + n₂ ^ 2 ≤ 1) :
    ((1 + n₁ * Real.cos α) ^ 2 - n₂ ^ 2 * (Real.sin α) ^ 2) / 4 ≤ (1 + Real.cos α) ^ 2 / 4 ∧
    (n₁ < 1 → ((1 + n₁ * Real.cos α) ^ 2 - n₂ ^ 2 * (Real.sin α) ^ 2) / 4 <
      (1 + Real.cos α) ^ 2 / 4) := by
  have hn1_sq : n₁ ^ 2 ≤ 1 := by linarith [sq_nonneg n₂]
  have hn1_le : n₁ ≤ 1 := by nlinarith
  have hn1_ge : -1 ≤ n₁ := by nlinarith
  have hcos_le1 : Real.cos α ≤ 1 := Real.cos_le_one α
  have hprod : 1 + n₁ * Real.cos α ≤ 1 + Real.cos α := by nlinarith
  have hsum_pos : 0 ≤ 2 + (1 + n₁) * Real.cos α := by nlinarith
  have hsq_le : (1 + n₁ * Real.cos α) ^ 2 ≤ (1 + Real.cos α) ^ 2 := by nlinarith
  have hsub : 0 ≤ n₂ ^ 2 * (Real.sin α) ^ 2 := mul_nonneg (sq_nonneg n₂) (sq_nonneg (Real.sin α))
  refine ⟨by linarith, fun hlt => ?_⟩
  have hstrict : (1 + n₁ * Real.cos α) ^ 2 < (1 + Real.cos α) ^ 2 := by
    have hdiff : (1 + Real.cos α) ^ 2 - (1 + n₁ * Real.cos α) ^ 2 =
        (1 - n₁) * Real.cos α * (2 + (1 + n₁) * Real.cos α) := by ring
    have h2pos : 0 < 2 + (1 + n₁) * Real.cos α := by nlinarith
    have hpos : 0 < (1 - n₁) * Real.cos α * (2 + (1 + n₁) * Real.cos α) :=
      mul_pos (mul_pos (by linarith) hcos_pos) h2pos
    linarith
  linarith

/-- **General `N_BH ≥ 1` Centered-Background `SO(D)` Spinor-Rotation Irreducibility (AM–GM)**:
For ANY commuting equal-radius background with center-of-mass condition `∑ i : Fin N, δ i = 0`
(i.e. traceless `Tr(A^a) = 0`, where `δ i = (n_⊥ · x_i) / √(r² + R²)`) and any rotated reference
direction `n = (n₁, n_⊥) ∈ S^{D-1}` (`n₁ ≤ 1`), each color overlap factor `a i = (1 + n₁ c - δ i)/2 ≥ 0`
obeys the AM–GM bound `∏ i, a i ≤ ((1 + n₁ c)/2)^N ≤ ((1 + c)/2)^N`, hence raising to `(D - 1)`
gives `∏ i, (a i)^(D - 1) ≤ ((1 + c)/2)^((D - 1) * N)`, with strict inequality whenever `n₁ < 1`
(for `N ≥ 1, D ≥ 2`). This closes the non-centered parallel-shift counterexample (`A² = R I_N`). -/
theorem centered_multicolor_soD_irreducible {N D : ℕ} {c n₁ : ℝ} {δ : Fin N → ℝ}
    (hN : 1 ≤ N) (hD : 2 ≤ D) (hc : 0 < c) (hn1 : n₁ ≤ 1)
    (hm_pos : 0 < (1 + n₁ * c) / 2)
    (ha_nonneg : ∀ i : Fin N, 0 ≤ (1 + n₁ * c - δ i) / 2)
    (hcenter : ∑ i : Fin N, δ i = 0) :
    (∏ i : Fin N, ((1 + n₁ * c - δ i) / 2) ^ (D - 1)) ≤ ((1 + c) / 2) ^ ((D - 1) * N) ∧
    (n₁ < 1 →
      (∏ i : Fin N, ((1 + n₁ * c - δ i) / 2) ^ (D - 1)) < ((1 + c) / 2) ^ ((D - 1) * N)) := by
  set m : ℝ := (1 + n₁ * c) / 2
  set m0 : ℝ := (1 + c) / 2
  have hm_le_m0 : m ≤ m0 := by
    show (1 + n₁ * c) / 2 ≤ (1 + c) / 2
    nlinarith
  have hprod_div : (∏ i : Fin N, ((1 + n₁ * c - δ i) / 2) / m) ≤ 1 := by
    have hstep : ∀ i ∈ (Finset.univ : Finset (Fin N)),
        ((1 + n₁ * c - δ i) / 2) / m ≤ Real.exp (((1 + n₁ * c - δ i) / 2) / m - 1) := by
      intro i _
      have h := Real.add_one_le_exp (((1 + n₁ * c - δ i) / 2) / m - 1)
      linarith
    have hle_all : ∀ s : Finset (Fin N),
        (∏ i ∈ s, ((1 + n₁ * c - δ i) / 2) / m) ≤
          ∏ i ∈ s, Real.exp (((1 + n₁ * c - δ i) / 2) / m - 1) := by
      intro s
      induction s using Finset.induction_on with
      | empty => simp
      | @insert a s ha ih =>
        rw [Finset.prod_insert ha, Finset.prod_insert ha]
        exact mul_le_mul (hstep a (Finset.mem_univ a)) ih
          (Finset.prod_nonneg (fun i _ => div_nonneg (ha_nonneg i) hm_pos.le))
          (Real.exp_pos _).le
    have hle := hle_all Finset.univ
    rw [← Real.exp_sum] at hle
    have hsum_zero : (∑ i : Fin N, (((1 + n₁ * c - δ i) / 2) / m - 1)) = 0 := by
      have hterm : ∀ i : Fin N, (((1 + n₁ * c - δ i) / 2) / m - 1) = -(δ i) / (2 * m) := by
        intro i
        have hm_ne : m ≠ 0 := hm_pos.ne'
        have hm_def : 2 * m = 1 + n₁ * c := by simp only [m]; ring
        field_simp [hm_ne]
        linarith
      simp_rw [hterm, neg_div, Finset.sum_neg_distrib, ← Finset.sum_div, hcenter]
      norm_num
    rw [hsum_zero, Real.exp_zero] at hle
    exact hle
  have hprod_le_mN : (∏ i : Fin N, (1 + n₁ * c - δ i) / 2) ≤ m ^ N := by
    have hrewrite : (∏ i : Fin N, ((1 + n₁ * c - δ i) / 2) / m) =
        (∏ i : Fin N, (1 + n₁ * c - δ i) / 2) / m ^ N := by
      rw [Finset.prod_div_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    rw [hrewrite] at hprod_div
    have hmN_pos : 0 < m ^ N := pow_pos hm_pos N
    exact (div_le_one hmN_pos).mp hprod_div
  have hprod_nonneg : 0 ≤ ∏ i : Fin N, (1 + n₁ * c - δ i) / 2 :=
    Finset.prod_nonneg (fun i _ => ha_nonneg i)
  have hpow_prod : (∏ i : Fin N, ((1 + n₁ * c - δ i) / 2) ^ (D - 1)) =
      (∏ i : Fin N, (1 + n₁ * c - δ i) / 2) ^ (D - 1) := by
    rw [Finset.prod_pow]
  have hpow_m : (m ^ N) ^ (D - 1) = m ^ ((D - 1) * N) := by
    rw [← pow_mul, mul_comm]
  have hle_m : (∏ i : Fin N, ((1 + n₁ * c - δ i) / 2) ^ (D - 1)) ≤ m ^ ((D - 1) * N) := by
    rw [hpow_prod, ← hpow_m]
    exact pow_le_pow_left₀ hprod_nonneg hprod_le_mN (D - 1)
  refine ⟨le_trans hle_m (pow_le_pow_left₀ hm_pos.le hm_le_m0 _), fun hlt => ?_⟩
  have hm_lt_m0 : m < m0 := by
    show (1 + n₁ * c) / 2 < (1 + c) / 2
    nlinarith
  have hpos_exp : (D - 1) * N ≠ 0 := Nat.mul_ne_zero (by omega) (by omega)
  exact lt_of_le_of_lt hle_m (pow_lt_pow_left₀ hm_lt_m0 hm_pos.le hpos_exp)

/-- **Exact Closed-Form Complex Bosonic Crossover `Z_*^{(ℂ)} = 9 + 4√5`**:
At the golden-ratio point `Z_*^{(ℂ)} = 9 + 4√5 ≈ 17.94427`, the single complex-mode fermionic
overlap `p_F^{(1)}` and complex bosonic overlap `p_B^{(1,ℂ)} = (p_B^{(1,ℝ)})²` intersect
identically at `(√5 - 1) / 2 = φ⁻¹ ≈ 0.618034`. -/
theorem complex_boson_crossover_exact :
    diracModeOverlap (9 + 4 * Real.sqrt 5) = (Real.sqrt 5 - 1) / 2 ∧
    (bosonModeOverlap (9 + 4 * Real.sqrt 5)) ^ 2 = (Real.sqrt 5 - 1) / 2 := by
  have h5_nonneg : (0 : ℝ) ≤ 5 := by norm_num
  have h5_sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt h5_nonneg
  have h5_pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have h25_pos : 0 < 2 + Real.sqrt 5 := by linarith
  have hsqZ : Real.sqrt (9 + 4 * Real.sqrt 5) = 2 + Real.sqrt 5 := by
    have hsq : (2 + Real.sqrt 5) ^ 2 = 9 + 4 * Real.sqrt 5 := by nlinarith [h5_sq]
    rw [← hsq, Real.sqrt_sq h25_pos.le]
  have hsqZ_nonneg : 0 ≤ Real.sqrt (9 + 4 * Real.sqrt 5) := by rw [hsqZ]; exact h25_pos.le
  constructor
  · unfold diracModeOverlap
    rw [hsqZ]
    have hne : 2 + Real.sqrt 5 ≠ 0 := h25_pos.ne'
    field_simp [hne]
    nlinarith [h5_sq]
  · unfold bosonModeOverlap
    rw [div_pow, mul_pow, Real.sq_sqrt hsqZ_nonneg, hsqZ]
    have hden' : 1 + (2 + Real.sqrt 5) ≠ 0 := by linarith
    field_simp [hden']
    nlinarith [h5_sq]

/-- **Exact Real-Boson Crossover Polynomial Characterization**:
For every `Z > 1`, writing `u = Z^{1/4} - 1 > 0`, the single-mode fermionic Dirac-sea overlap
is strictly smaller than the single real-mode bosonic squeezing overlap if and only if
`4 + 4 u - u³ > 0`. -/
theorem fermionic_dominates_bosonic_iff {Z : ℝ} (hZ1 : 1 < Z) :
    diracModeOverlap Z < bosonModeOverlap Z ↔
      0 < 4 + 4 * (Real.sqrt (Real.sqrt Z) - 1) - (Real.sqrt (Real.sqrt Z) - 1) ^ 3 := by
  unfold diracModeOverlap bosonModeOverlap
  set s : ℝ := Real.sqrt (Real.sqrt Z)
  have hZpos : 0 < Z := lt_trans zero_lt_one hZ1
  have hsqZ_pos : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZpos
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hsqZ_pos
  have hs_sq : s ^ 2 = Real.sqrt Z := Real.sq_sqrt hsqZ_pos.le
  have hs_gt1 : 1 < s := by
    have h1 : 1 < Real.sqrt Z := by
      rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one hZ1
    rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one h1
  have hdenom1 : 0 < 2 * s ^ 2 := by positivity
  have hdenom2 : 0 < 1 + s ^ 2 := by positivity
  rw [← hs_sq]
  have hrew : (1 + (s ^ 2)⁻¹) / 2 = (s ^ 2 + 1) / (2 * s ^ 2) := by
    have hs2 : s ^ 2 ≠ 0 := pow_ne_zero 2 hs_pos.ne'
    field_simp [hs2]
  rw [hrew, div_lt_div_iff₀ hdenom1 hdenom2]
  have hfac : 4 * s ^ 3 - (s ^ 2 + 1) ^ 2 =
      (s - 1) * (4 + 4 * (s - 1) - (s - 1) ^ 3) := by ring
  have ht0 : 0 < s - 1 := by linarith
  constructor
  · intro hlt
    have hpos : 0 < (s - 1) * (4 + 4 * (s - 1) - (s - 1) ^ 3) := by linarith
    exact pos_of_mul_pos_right hpos ht0.le
  · intro hpoly
    have hpos : 0 < (s - 1) * (4 + 4 * (s - 1) - (s - 1) ^ 3) := mul_pos ht0 hpoly
    linarith

/-- **Exact Dominance up to the Unique Real Crossover Root `Z_*^{(ℝ)} = (1 + u_*)⁴`**:
For any positive root `u_* > 0` of `u_*³ = 4 u_* + 4` (giving `u_* > 2` and `Z_*^{(ℝ)} ≈ 130.98`),
`diracModeOverlap Z < bosonModeOverlap Z` holds strictly for EVERY `1 < Z < (1 + u_*)⁴`. -/
theorem fermionic_dominates_bosonic_up_to_crossover {Z u_star : ℝ}
    (hZ1 : 1 < Z) (hu_pos : 0 < u_star) (hroot : u_star ^ 3 = 4 * u_star + 4)
    (hZ_lt : Z < (1 + u_star) ^ 4) :
    diracModeOverlap Z < bosonModeOverlap Z := by
  rw [fermionic_dominates_bosonic_iff hZ1]
  set s : ℝ := Real.sqrt (Real.sqrt Z)
  set u : ℝ := s - 1
  have hZpos : 0 < Z := lt_trans zero_lt_one hZ1
  have hsqZ_pos : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZpos
  have hs_gt1 : 1 < s := by
    have h1 : 1 < Real.sqrt Z := by
      rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one hZ1
    rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one h1
  have hu0 : 0 < u := by linarith
  have h1u_pos : 0 < 1 + u_star := by linarith
  have hs_lt : s < 1 + u_star := by
    have hsqZ_lt : Real.sqrt Z < (1 + u_star) ^ 2 := by
      have hsq : ((1 + u_star) ^ 2) ^ 2 = (1 + u_star) ^ 4 := by ring
      rw [← Real.sqrt_sq (sq_nonneg (1 + u_star)), hsq]
      exact Real.sqrt_lt_sqrt hZpos.le hZ_lt
    rw [← Real.sqrt_sq h1u_pos.le]
    exact Real.sqrt_lt_sqrt hsqZ_pos.le hsqZ_lt
  have hu_lt : u < u_star := by linarith
  have hustar_gt2 : 2 < u_star := by
    by_contra hlt
    have hle : u_star ≤ 2 := le_of_not_gt hlt
    have hsq : u_star ^ 2 ≤ 4 := by nlinarith
    have hcu : u_star ^ 3 ≤ 4 * u_star := by nlinarith
    linarith
  have hfac : 4 + 4 * u - u ^ 3 = (u_star - u) * (u_star ^ 2 + u_star * u + u ^ 2 - 4) := by
    linear_combination -hroot
  have hquad_pos : 0 < u_star ^ 2 + u_star * u + u ^ 2 - 4 := by nlinarith
  rw [hfac]
  exact mul_pos (by linarith) hquad_pos

/-- **Existence and Uniqueness of the Real-Boson Crossover Root `u_* ∈ (2, 3)`**:
There exists a unique positive real root `u_* > 0` of `u_*³ = 4 u_* + 4`, and it satisfies `2 < u_* < 3`. -/
theorem exists_unique_real_crossover_root :
    ∃! u_star : ℝ, 0 < u_star ∧ u_star ^ 3 = 4 * u_star + 4 := by
  let f : ℝ → ℝ := fun u => u ^ 3 - 4 * u - 4
  have hcont : ContinuousOn f (Set.Icc 2 3) := by fun_prop
  have hf2 : f 2 ≤ 0 := by norm_num [f]
  have hf3 : 0 ≤ f 3 := by norm_num [f]
  have h0_mem : (0 : ℝ) ∈ Set.Icc (f 2) (f 3) := ⟨hf2, hf3⟩
  rcases intermediate_value_Icc (by norm_num : (2 : ℝ) ≤ 3) hcont h0_mem with ⟨u₀, hu₀_mem, hfu₀⟩
  have hroot0 : u₀ ^ 3 = 4 * u₀ + 4 := by dsimp [f] at hfu₀; linarith
  have hu₀_pos : 0 < u₀ := lt_of_lt_of_le (by norm_num : (0 : ℝ) < 2) hu₀_mem.1
  refine ⟨u₀, ⟨hu₀_pos, hroot0⟩, ?_⟩
  intro u₁ ⟨hu₁_pos, hroot1⟩
  have hgt2 : ∀ u : ℝ, 0 < u → u ^ 3 = 4 * u + 4 → 2 < u := by
    intro u hu hr
    by_contra hle
    have hle' : u ≤ 2 := le_of_not_gt hle
    have hsq : u ^ 2 ≤ 4 := by nlinarith
    have hcu : u ^ 3 ≤ 4 * u := by nlinarith
    linarith
  have hu0_gt2 : 2 < u₀ := hgt2 u₀ hu₀_pos hroot0
  have hu1_gt2 : 2 < u₁ := hgt2 u₁ hu₁_pos hroot1
  have hdiff : (u₁ - u₀) * (u₁ ^ 2 + u₁ * u₀ + u₀ ^ 2 - 4) = 0 := by
    linear_combination hroot1 - hroot0
  have hquad_pos : 0 < u₁ ^ 2 + u₁ * u₀ + u₀ ^ 2 - 4 := by nlinarith
  rcases mul_eq_zero.mp hdiff with hsub | hq
  · linarith
  · linarith

/-- **Full-Domain Bidirectional Crossover Equivalence**:
For every `Z > 1` and the unique positive root `u_* > 0` of `u_*³ = 4 u_* + 4`,
`diracModeOverlap Z < bosonModeOverlap Z ↔ Z < (1 + u_*)⁴`. -/
theorem fermionic_dominates_bosonic_root_iff {Z u_star : ℝ}
    (hZ1 : 1 < Z) (hu_pos : 0 < u_star) (hroot : u_star ^ 3 = 4 * u_star + 4) :
    diracModeOverlap Z < bosonModeOverlap Z ↔ Z < (1 + u_star) ^ 4 := by
  constructor
  · intro hlt
    rw [fermionic_dominates_bosonic_iff hZ1] at hlt
    set s : ℝ := Real.sqrt (Real.sqrt Z)
    set u : ℝ := s - 1
    have hZpos : 0 < Z := lt_trans zero_lt_one hZ1
    have hsqZ_pos : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZpos
    have hs_gt1 : 1 < s := by
      have h1 : 1 < Real.sqrt Z := by
        rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one hZ1
      rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one h1
    have hu0 : 0 < u := by linarith
    have hustar_gt2 : 2 < u_star := by
      by_contra hle
      have hle' : u_star ≤ 2 := le_of_not_gt hle
      have hsq : u_star ^ 2 ≤ 4 := by nlinarith
      have hcu : u_star ^ 3 ≤ 4 * u_star := by nlinarith
      linarith
    have hfac : 4 + 4 * u - u ^ 3 = (u_star - u) * (u_star ^ 2 + u_star * u + u ^ 2 - 4) := by
      linear_combination -hroot
    have hquad_pos : 0 < u_star ^ 2 + u_star * u + u ^ 2 - 4 := by nlinarith
    have hu_lt : u < u_star := by
      rw [hfac] at hlt
      have hsub_pos : 0 < u_star - u := pos_of_mul_pos_left hlt hquad_pos.le
      linarith
    have hs_lt : s < 1 + u_star := by linarith
    have h1u_pos : 0 < 1 + u_star := by linarith
    have hs_pos : 0 < s := by linarith
    have hs4 : s ^ 4 = Z := by
      have h1 : s ^ 2 = Real.sqrt Z := Real.sq_sqrt hsqZ_pos.le
      calc
        s ^ 4 = (s ^ 2) ^ 2 := by ring
        _ = (Real.sqrt Z) ^ 2 := by rw [h1]
        _ = Z := Real.sq_sqrt hZpos.le
    rw [← hs4]
    exact pow_lt_pow_left₀ hs_lt hs_pos.le (by norm_num)
  · exact fermionic_dominates_bosonic_up_to_crossover hZ1 hu_pos hroot

/-- Corollary covering the exterior benchmark `1 < Z < 16` (`r > R / √15`). -/
theorem fermionic_dominates_bosonic_exterior {Z : ℝ} (hZ1 : 1 < Z) (hZ16 : Z < 16) :
    diracModeOverlap Z < bosonModeOverlap Z := by
  rw [fermionic_dominates_bosonic_iff hZ1]
  have hZpos : 0 < Z := lt_trans zero_lt_one hZ1
  have hsqZ_pos : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZpos
  have hs_gt1 : 1 < Real.sqrt (Real.sqrt Z) := by
    have h1 : 1 < Real.sqrt Z := by
      rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one hZ1
    rw [← Real.sqrt_one]; exact Real.sqrt_lt_sqrt zero_le_one h1
  have hs_lt2 : Real.sqrt (Real.sqrt Z) < 2 := by
    have h4 : Real.sqrt Z < 4 := by
      have : Real.sqrt (16 : ℝ) = 4 := by norm_num
      rw [← this]; exact Real.sqrt_lt_sqrt hZpos.le hZ16
    have : Real.sqrt (4 : ℝ) = 2 := by norm_num
    rw [← this]; exact Real.sqrt_lt_sqrt hsqZ_pos.le h4
  set u : ℝ := Real.sqrt (Real.sqrt Z) - 1
  have hu0 : 0 < u := by linarith
  have hu1 : u < 1 := by linarith
  have hu2 : u ^ 2 < 1 := by nlinarith
  have hu3 : u ^ 3 < 1 := by nlinarith
  linarith

/-- **Large-`N_BH` Scaling Separation of Canonical `'t Hooft` Effective Coupling**:
In canonical matrix quantum mechanics (`[X] = E^{-1/2}, [g] = E^{3/2}`), the energy separation is
`U = g * r` and the dimensionless effective `'t Hooft` coupling (Itzhaki et al. 1998) is
`λ_eff(r) = g² N / (g r)³ = N / (g r³)`.
Evaluating `λ_eff` at the leading asymptotic monomials `r_F = c_F N^{1/2}` versus
`r_B = c_B N^{1/4}` (`g, c_F, c_B, N > 0`) verifies both `g² N / (g r)³ = N / (g r³)` and the
exact `g`-independent algebraic scaling ratio `λ_eff(r_F) / λ_eff(r_B) = (c_B / c_F)³ N^{-3/4}`! -/
theorem thooft_coupling_ratio_fermion_vs_boson {g c_F c_B N : ℝ}
    (hg : 0 < g) (hcF : 0 < c_F) (hcB : 0 < c_B) (hN : 0 < N) :
    ((g ^ 2 * N) / (g * (c_F * Real.sqrt N)) ^ 3 = N / (g * (c_F * Real.sqrt N) ^ 3)) ∧
    (((g ^ 2 * N) / (g * (c_F * Real.sqrt N)) ^ 3) /
      ((g ^ 2 * N) / (g * (c_B * Real.sqrt (Real.sqrt N))) ^ 3) =
      (c_B / c_F) ^ 3 * (Real.sqrt (Real.sqrt N))⁻¹ ^ 3) := by
  set q : ℝ := Real.sqrt (Real.sqrt N)
  have hq_pos : 0 < q := Real.sqrt_pos.mpr (Real.sqrt_pos.mpr hN)
  have hq2 : q ^ 2 = Real.sqrt N := Real.sq_sqrt (Real.sqrt_pos.mpr hN).le
  have hg' : g ≠ 0 := hg.ne'
  have hN' : N ≠ 0 := hN.ne'
  have hcF' : c_F ≠ 0 := hcF.ne'
  have hcB' : c_B ≠ 0 := hcB.ne'
  have hq' : q ≠ 0 := hq_pos.ne'
  constructor
  · rw [← hq2]
    field_simp [hg', hN', hcF', hq']
  · rw [← hq2]
    field_simp [hg', hN', hcF', hcB', hq']

end OSTQD_SUSY_RCPL
