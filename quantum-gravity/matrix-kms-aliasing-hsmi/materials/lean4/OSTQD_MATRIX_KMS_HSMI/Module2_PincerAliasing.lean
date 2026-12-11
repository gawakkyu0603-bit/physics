import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Data.Matrix.Basic
import Mathlib.Algebra.Polynomial.Degree.Defs
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic

/-!
# OSTQD_MATRIX_KMS_HSMI.Module2_PincerAliasing

Machine-checked analytic, moment-geometric, and linear-algebraic cores for the computational
pincer obstruction and aliasing time horizon:

1. **`K = 1, L = 1` Universal Collapse (Explicit `K = 1` Case of `L_crit(K) = K`)**:
   Given only `(mom0, mom2)` (`mom0, mom2 > 0`), for every lag `τ > 0` an explicit 3-atom
   symmetric measure (`{0, ±Ω_N}` with `Ω_N = 2πN/τ`) matches `(mom0, mom2)` identically with
   zero `L = 1` prediction error (`a = +1`).
2. **`K = 2, L = 2` Conjugate-Aliasing Collapse (Explicit `K = 2` Case of `L_crit(K) = K`)**:
   This module explicitly formalizes the sample barrier `L_crit(K) = K` at `K = 1` and `K = 2`:
   for every `(mom0, mom2, mom4)` with strict kurtosis `κ = mom0 * mom4 / mom2² > 1` and every
   lag `τ > 0`, an explicit 2-pair conjugate-aliased symmetric measure (`ω₀ + ω₁ = 2πN/τ`,
   constructed via the Intermediate Value Theorem) matches `(mom0, mom2, mom4)` identically with
   zero `L = 2` real prediction error (`a = [2 cos(ω₀ τ), -1]`).
3. **Exact `K = 2, L = 1` Aliasing Horizon and Complete Revival Taxonomy**:
   - Below the exact horizon
     `τ_crit(2) = min(2π / √(mom4 / mom2), π / √(mom2 / mom0))`,
     a uniform strictly positive prediction-error floor `δ > 0` holds across all finite even
     measures matching `(mom0, mom2, mom4)` and all real predictors `a ∈ ℝ`.
   - Complete revival taxonomy above the horizon:
     - `a = +1` branch: zero-error attainment for all `τ ≥ 2π / √(mom4 / mom2)` when
       `κ ≥ 25 / 16`, and a uniform strictly positive revival floor `δ > 0` when
       `1 < κ < 25 / 16`.
     - `a = -1` branch: finite-measure zero-error attainment for all strict `τ > π / √(mom2 / mom0)`
       when `κ ≥ 25 / 9` (and at the exact boundary `τ = π / √(mom2 / mom0)` under strict kurtosis
       `κ > 1`, `k2_l1_odd_lattice_boundary_inf_zero_no_finite_attainment` formally certifies that
       no finite measure attains zero error — even for unconstrained `a ∈ ℝ` when `1 < κ < 4` —
       yet explicit 2-atom measures drive `predErrorSq → 0`, so the infimum is `0`), and a uniform
       strictly positive revival floor `δ > 0` when `1 < κ < 25 / 9`.
     - Unconstrained `a ∈ ℝ`: finite-measure zero-error attainment for all strict `τ > τ_crit(2)`
       when `κ ≥ 8 / 3`, and explicit revival proof at `z = (72 + 3κ)/(20κ)` certifying a uniform
       strictly positive prediction-error floor `δ > 0` across every finite matching measure and
       every `a ∈ ℝ` when `1 < κ < 8 / 3`.
4. **Unaliased Hankel Rank Saturation for `L ≥ K + 1`**:
   Strict positive definiteness of the `r × r` Hankel matrix on `r` pairwise distinct support
   points, exact rank saturation and zero Schur-complement prediction error for every `L ≥ r`
   (including `L ≥ K + 1` whenever `r ≤ K + 1`) via the monic annihilating polynomial,
   exact complex-exponential Toeplitz zero-error prediction for `L ≥ r`, and exact real-predictor
   zero-error collapse `predErrorSq w ω τ a = 0` for `L ≥ 2r` via the real reciprocal polynomial.
5. **General-`K` Small-`τ` Finite-Difference Sharpness Lower Bound**:
   For arbitrary predictor order `L ≥ 1` and lag `0 < τ ≤ 1`, Cauchy-Schwarz on the
   finite-difference polynomial normalization `∑_{j=0}^L b_j (-1 / τ)^j = 1` yields the uniform
   coefficient floor `∑_{j=0}^L ‖b_j‖² ≥ τ^{2L} / (L + 1)` (with explicit Cauchy-Schwarz
   minimizer attaining `≤ τ^{2L}` and certifying sharpness of the `τ^{2L}` scaling), lifting
   directly to coercive finite-difference Gram matrices (`bᴴ G_τ b ≥ c τ^{2L} / (L + 1) > 0`),
   complex `L`-step prediction errors, and real `L`-step prediction errors `predErrorSq w ω τ a`
   via BOTH the one-sided Gram matrix `G_τ` and the symmetrized real-measure Gram matrix
   `G_τ^{sym}` under an explicit coercivity / minimum-eigenvalue lower bound `c > 0` accepted as
   an input hypothesis (whereas proving a uniform `c > 0` across all matching measures for
   `L ≤ K - 1` via uniform moment convergence up to order `2L + 1 ≤ 2K - 1 < 2K` is established
   analytically in the manuscript), contrasted explicitly on the `L = 1, r = 1` symmetric pair
   where `det G_τ = 0` while `det G_τ^{sym} = (sin τ / τ)² > 0`.
-/

open scoped BigOperators Matrix ComplexOrder
open Matrix Polynomial

namespace OSTQD_MATRIX_KMS_HSMI

/-! ### Core Definitions -/

/-- `2k`-th even moment `∑_j w_j ω_j^{2k}` of a symmetric discrete spectral measure
    `∑_j (w_j / 2) (δ_{ω_j} + δ_{-ω_j})`. -/
def evenMoment {r : ℕ} (w ω : Fin r → ℝ) (k : ℕ) : ℝ :=
  ∑ j : Fin r, w j * (ω j) ^ (2 * k)

/-- Real `L`-step linear prediction error `∑_j w_j |1 - ∑_{l=1}^L a_l e^{-i l ω_j τ}|²`
    evaluated on an even discrete spectral measure. -/
noncomputable def predErrorSq {r L : ℕ} (w ω : Fin r → ℝ) (τ : ℝ) (a : Fin L → ℝ) : ℝ :=
  ∑ j : Fin r, w j *
    ((1 - ∑ l : Fin L, a l * Real.cos (((l.1 + 1 : ℕ) : ℝ) * ω j * τ)) ^ 2 +
     (∑ l : Fin L, a l * Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω j * τ)) ^ 2)

/-- Exact `K = 2, L = 1` aliasing time horizon
    `τ_crit(2) = min(2π / √(mom4 / mom2), π / √(mom2 / mom0))`. -/
noncomputable def aliasingHorizonK2 (mom0 mom2 mom4 : ℝ) : ℝ :=
  min (2 * Real.pi / Real.sqrt (mom4 / mom2)) (Real.pi / Real.sqrt (mom2 / mom0))

/-- `(L + 1) × (L + 1)` real Hankel matrix `H_{ab} = ∑_j w_j x_j^{a + b}`. -/
def hankelMatrix {r : ℕ} (w x : Fin r → ℝ) (L : ℕ) : Matrix (Fin (L + 1)) (Fin (L + 1)) ℝ :=
  Matrix.of fun a b => ∑ j : Fin r, w j * (x j) ^ (a.1 + b.1)

/-! ### Auxiliary Trigonometric & Vandermonde Lemmas -/

private lemma cos_nat_mul_two_pi (n : ℕ) : Real.cos ((n : ℝ) * (2 * Real.pi)) = 1 := by
  have h : (n : ℝ) * (2 * Real.pi) = 0 + ((n : ℤ) : ℝ) * (2 * Real.pi) := by simp
  rw [h, Real.cos_add_int_mul_two_pi, Real.cos_zero]

private lemma sin_nat_mul_two_pi (n : ℕ) : Real.sin ((n : ℝ) * (2 * Real.pi)) = 0 := by
  have h : (n : ℝ) * (2 * Real.pi) = 0 + ((n : ℤ) : ℝ) * (2 * Real.pi) := by simp
  rw [h, Real.sin_add_int_mul_two_pi, Real.sin_zero]

private lemma cos_odd_nat_mul_pi (n : ℕ) : Real.cos (((2 * n + 1 : ℕ) : ℝ) * Real.pi) = -1 := by
  have h : (((2 * n + 1 : ℕ) : ℝ) * Real.pi) = Real.pi + ((n : ℤ) : ℝ) * (2 * Real.pi) := by
    push_cast; ring
  rw [h, Real.cos_add_int_mul_two_pi, Real.cos_pi]

private lemma sin_odd_nat_mul_pi (n : ℕ) : Real.sin (((2 * n + 1 : ℕ) : ℝ) * Real.pi) = 0 := by
  have h : (((2 * n + 1 : ℕ) : ℝ) * Real.pi) = Real.pi + ((n : ℤ) : ℝ) * (2 * Real.pi) := by
    push_cast; ring
  rw [h, Real.sin_add_int_mul_two_pi, Real.sin_pi]

private lemma predErrorSq_one_expand {r : ℕ} (w ω : Fin r → ℝ) (τ a : ℝ) :
    predErrorSq w ω τ (fun _ : Fin 1 => a) =
    ∑ j : Fin r, w j * (1 - 2 * a * Real.cos (ω j * τ) + a ^ 2) := by
  unfold predErrorSq
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [Fin.sum_univ_one, Fin.val_zero, zero_add, Nat.cast_one, one_mul]
  have htrig : Real.cos (ω j * τ) ^ 2 + Real.sin (ω j * τ) ^ 2 = 1 :=
    Real.cos_sq_add_sin_sq (ω j * τ)
  have hpt :
      (1 - a * Real.cos (ω j * τ)) ^ 2 + (a * Real.sin (ω j * τ)) ^ 2 =
      1 - 2 * a * Real.cos (ω j * τ) + a ^ 2 := by
    calc
      (1 - a * Real.cos (ω j * τ)) ^ 2 + (a * Real.sin (ω j * τ)) ^ 2
          = 1 - 2 * a * Real.cos (ω j * τ) +
            a ^ 2 * (Real.cos (ω j * τ) ^ 2 + Real.sin (ω j * τ) ^ 2) := by ring
      _ = 1 - 2 * a * Real.cos (ω j * τ) + a ^ 2 := by rw [htrig, mul_one]
  rw [hpt]

private lemma three_point_moment_weights
    (a b c x y : ℝ) (hab : a < b) (hbc : b < c)
    (hnum_a : 0 ≤ c * (b - x) + (y - b * x))
    (hnum_b : 0 ≤ c * (x - a) - (y - a * x))
    (hnum_c : 0 ≤ y - (a + b) * x + a * b) :
    let wa := (c * (b - x) + (y - b * x)) / ((b - a) * (c - a))
    let wb := (c * (x - a) - (y - a * x)) / ((b - a) * (c - b))
    let wc := (y - (a + b) * x + a * b) / ((c - a) * (c - b))
    0 ≤ wa ∧ 0 ≤ wb ∧ 0 ≤ wc ∧
    wa + wb + wc = 1 ∧
    wa * a + wb * b + wc * c = x ∧
    wa * a ^ 2 + wb * b ^ 2 + wc * c ^ 2 = y := by
  intro wa wb wc
  have hba : 0 < b - a := sub_pos.mpr hab
  have hca : 0 < c - a := sub_pos.mpr (lt_trans hab hbc)
  have hcb : 0 < c - b := sub_pos.mpr hbc
  have hba_ne : b - a ≠ 0 := ne_of_gt hba
  have hca_ne : c - a ≠ 0 := ne_of_gt hca
  have hcb_ne : c - b ≠ 0 := ne_of_gt hcb
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact div_nonneg hnum_a (mul_nonneg (le_of_lt hba) (le_of_lt hca))
  · exact div_nonneg hnum_b (mul_nonneg (le_of_lt hba) (le_of_lt hcb))
  · exact div_nonneg hnum_c (mul_nonneg (le_of_lt hca) (le_of_lt hcb))
  · dsimp only [wa, wb, wc]
    field_simp [hba_ne, hca_ne, hcb_ne]
    ring
  · dsimp only [wa, wb, wc]
    field_simp [hba_ne, hca_ne, hcb_ne]
    ring
  · dsimp only [wa, wb, wc]
    field_simp [hba_ne, hca_ne, hcb_ne]
    ring

/-! ### Part 1: `K = 1, L = 1` Universal Collapse -/

/-- `K = 1, L = 1` universal collapse (explicit `K = 1` instance of `L_crit(K) = K`):
    for every `mom0 > 0`, `mom2 > 0`, and every lag `τ > 0`, an explicit symmetric 3-atom measure
    (`{0, ±Ω_N}` with `Ω_N = 2πN/τ`) matches `(mom0, mom2)` and achieves identically zero `L = 1`
    prediction error (`a = +1`). -/
theorem k1_l1_universal_collapse (mom0 mom2 τ : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hτ : 0 < τ) :
    ∃ (w ω : Fin 2 → ℝ),
      (∀ j, 0 ≤ w j) ∧
      evenMoment w ω 0 = mom0 ∧
      evenMoment w ω 1 = mom2 ∧
      predErrorSq w ω τ (fun _ : Fin 1 => (1 : ℝ)) = 0 := by
  have hstep_pos : 0 < 2 * Real.pi / τ := div_pos (by positivity) hτ
  obtain ⟨N, hN⟩ := exists_nat_gt (Real.sqrt (mom2 / mom0) / (2 * Real.pi / τ) + 1)
  have hN_pos : (0 : ℝ) < (N : ℝ) := by
    have : 0 ≤ Real.sqrt (mom2 / mom0) / (2 * Real.pi / τ) := by positivity
    linarith
  let Ω : ℝ := (N : ℝ) * (2 * Real.pi / τ)
  have hΩ_gt : Real.sqrt (mom2 / mom0) < Ω := by
    dsimp only [Ω]
    have h1 : Real.sqrt (mom2 / mom0) / (2 * Real.pi / τ) < (N : ℝ) := by linarith
    exact (div_lt_iff₀ hstep_pos).mp h1
  have hΩ_pos : 0 < Ω := lt_of_le_of_lt (Real.sqrt_nonneg _) hΩ_gt
  have hΩsq_gt : mom2 / mom0 < Ω ^ 2 := by
    have hsq : (Real.sqrt (mom2 / mom0)) ^ 2 < Ω ^ 2 :=
      sq_lt_sq' (by linarith [Real.sqrt_nonneg (mom2 / mom0)]) hΩ_gt
    rwa [Real.sq_sqrt (le_of_lt (div_pos hm2 hm0))] at hsq
  have hΩsq_pos : 0 < Ω ^ 2 := sq_pos_of_pos hΩ_pos
  have hΩsq_ne : Ω ^ 2 ≠ 0 := ne_of_gt hΩsq_pos
  have hm2_le : mom2 / Ω ^ 2 < mom0 := by
    rw [div_lt_iff₀ hΩsq_pos]
    have := (div_lt_iff₀ hm0).mp hΩsq_gt
    linarith
  let w : Fin 2 → ℝ := ![mom0 - mom2 / Ω ^ 2, mom2 / Ω ^ 2]
  let ω : Fin 2 → ℝ := ![0, Ω]
  refine ⟨w, ω, ?_, ?_, ?_, ?_⟩
  · intro j
    fin_cases j
    · dsimp only [w]; simp; linarith
    · dsimp only [w]; simp; positivity
  · unfold evenMoment
    simp [w, ω, Fin.sum_univ_two]
  · unfold evenMoment
    simp [w, ω, Fin.sum_univ_two]
    field_simp [hΩsq_ne]
  · rw [predErrorSq_one_expand]
    have hΩτ : Ω * τ = (N : ℝ) * (2 * Real.pi) := by
      dsimp only [Ω]
      field_simp [ne_of_gt hτ]
    simp [w, ω, Fin.sum_univ_two, hΩτ]
    ring

/-! ### Part 2: `K = 2, L = 2` Conjugate-Aliasing Collapse (Explicit `K = 2` Instance of `L_crit(K) = K`) -/

/-- Explicit `K = 2, L = 2` instance of the sample barrier `L_crit(K) = K` (together with
    `k1_l1_universal_collapse`, formalizing `L_crit(K) = K` explicitly at `K = 1, 2`):
    for every `(mom0, mom2, mom4)` with strict kurtosis `mom2² < mom0 * mom4` and EVERY lag
    `τ > 0`, an explicit 2-pair conjugate-aliased symmetric measure (`ω₀ + ω₁ = 2πN/τ`) matches
    `(mom0, mom2, mom4)` identically and achieves zero `L = 2` real prediction error with
    `a = ![2 cos(ω₀ τ), -1]`. -/
theorem k2_l2_conjugate_aliasing_universal_collapse (mom0 mom2 mom4 τ : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hm4 : 0 < mom4)
    (hκ : mom2 ^ 2 < mom0 * mom4) (hτ : 0 < τ) :
    ∃ (w ω a : Fin 2 → ℝ),
      (∀ j, 0 < w j) ∧
      0 < ω 0 ∧ ω 0 < ω 1 ∧
      evenMoment w ω 0 = mom0 ∧
      evenMoment w ω 1 = mom2 ∧
      evenMoment w ω 2 = mom4 ∧
      predErrorSq w ω τ a = 0 := by
  let ubar : ℝ := mom2 / mom0
  let vbar : ℝ := mom4 / mom0
  have hubar_pos : 0 < ubar := div_pos hm2 hm0
  have hvbar_gt : ubar ^ 2 < vbar := by
    dsimp only [ubar, vbar]
    have hm02 : 0 < mom0 ^ 2 := sq_pos_of_pos hm0
    rw [div_pow, div_lt_div_iff₀ hm02 hm0]
    nlinarith
  have hstep_pos : 0 < 2 * Real.pi / τ := div_pos (by positivity) hτ
  let sMin : ℝ := max (2 * Real.sqrt ubar) (Real.sqrt (vbar / ubar)) + 1
  obtain ⟨N, hN⟩ := exists_nat_gt (sMin / (2 * Real.pi / τ))
  let s : ℝ := (N : ℝ) * (2 * Real.pi / τ)
  have hs_gt_min : sMin < s := by
    dsimp only [s]
    exact (div_lt_iff₀ hstep_pos).mp hN
  have hs_gt_2sqrt : 2 * Real.sqrt ubar < s := by
    have : 2 * Real.sqrt ubar ≤ max (2 * Real.sqrt ubar) (Real.sqrt (vbar / ubar)) := le_max_left _ _
    dsimp only [sMin] at hs_gt_min
    linarith
  have hs_gt_ratio : Real.sqrt (vbar / ubar) < s := by
    have : Real.sqrt (vbar / ubar) ≤ max (2 * Real.sqrt ubar) (Real.sqrt (vbar / ubar)) :=
      le_max_right _ _
    dsimp only [sMin] at hs_gt_min
    linarith
  have hs_sq_ubar : vbar < s ^ 2 * ubar := by
    have hsq : (Real.sqrt (vbar / ubar)) ^ 2 < s ^ 2 :=
      sq_lt_sq' (by linarith [Real.sqrt_nonneg (vbar / ubar)]) hs_gt_ratio
    rw [Real.sq_sqrt (le_of_lt (div_pos (div_pos hm4 hm0) hubar_pos))] at hsq
    exact (div_lt_iff₀ hubar_pos).mp hsq
  let h : ℝ → ℝ := fun t => ((s - t) ^ 2 - ubar) * (ubar - t ^ 2) - (vbar - ubar ^ 2)
  have hcont : ContinuousOn h (Set.Icc 0 (Real.sqrt ubar)) := by
    dsimp only [h]
    fun_prop
  have h0_pos : 0 < h 0 := by
    dsimp only [h]
    have : ((s - 0) ^ 2 - ubar) * (ubar - 0 ^ 2) - (vbar - ubar ^ 2) = s ^ 2 * ubar - vbar := by
      ring
    linarith
  have h1_neg : h (Real.sqrt ubar) < 0 := by
    dsimp only [h]
    rw [Real.sq_sqrt (le_of_lt hubar_pos)]
    linarith
  have h0_mem : (0 : ℝ) ∈ Set.Icc (h (Real.sqrt ubar)) (h 0) :=
    ⟨le_of_lt h1_neg, le_of_lt h0_pos⟩
  have hIcc := intermediate_value_Icc' (Real.sqrt_nonneg ubar) hcont h0_mem
  rcases hIcc with ⟨ω0, ⟨hω0_ge, hω0_le⟩, hω0_root⟩
  have hω0_pos : 0 < ω0 := by
    rcases eq_or_lt_of_le hω0_ge with rfl | hlt
    · linarith
    · exact hlt
  have hω0_lt : ω0 < Real.sqrt ubar := by
    rcases eq_or_lt_of_le hω0_le with rfl | hlt
    · linarith
    · exact hlt
  let ω1 : ℝ := s - ω0
  have hω1_gt_sqrt : Real.sqrt ubar < ω1 := by dsimp only [ω1]; linarith
  have hω0_lt_ω1 : ω0 < ω1 := lt_trans hω0_lt hω1_gt_sqrt
  have hu0_lt : ω0 ^ 2 < ubar := by
    have hsq : ω0 ^ 2 < (Real.sqrt ubar) ^ 2 :=
      sq_lt_sq' (by linarith [Real.sqrt_nonneg ubar]) hω0_lt
    rwa [Real.sq_sqrt (le_of_lt hubar_pos)] at hsq
  have hu1_gt : ubar < ω1 ^ 2 := by
    have hsq : (Real.sqrt ubar) ^ 2 < ω1 ^ 2 :=
      sq_lt_sq' (by linarith [Real.sqrt_nonneg ubar]) hω1_gt_sqrt
    rwa [Real.sq_sqrt (le_of_lt hubar_pos)] at hsq
  have hdiff_pos : 0 < ω1 ^ 2 - ω0 ^ 2 := by linarith
  have hdiff_ne : ω1 ^ 2 - ω0 ^ 2 ≠ 0 := ne_of_gt hdiff_pos
  have hrel : (ω1 ^ 2 - ubar) * (ubar - ω0 ^ 2) = vbar - ubar ^ 2 := by
    dsimp only [ω1]
    dsimp only [h] at hω0_root
    linarith
  let w : Fin 2 → ℝ :=
    ![mom0 * (ω1 ^ 2 - ubar) / (ω1 ^ 2 - ω0 ^ 2),
      mom0 * (ubar - ω0 ^ 2) / (ω1 ^ 2 - ω0 ^ 2)]
  let ω : Fin 2 → ℝ := ![ω0, ω1]
  let a : Fin 2 → ℝ := ![2 * Real.cos (ω0 * τ), -1]
  refine ⟨w, ω, a, ?_, hω0_pos, hω0_lt_ω1, ?_, ?_, ?_, ?_⟩
  · intro j
    fin_cases j
    · dsimp only [w]; simp; exact div_pos (mul_pos hm0 (sub_pos.mpr hu1_gt)) hdiff_pos
    · dsimp only [w]; simp; exact div_pos (mul_pos hm0 (sub_pos.mpr hu0_lt)) hdiff_pos
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
               mul_zero, pow_zero, mul_one]
    field_simp [hdiff_ne]
    ring
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
               mul_one]
    have hident :
        mom0 * (ω1 ^ 2 - ubar) / (ω1 ^ 2 - ω0 ^ 2) * ω0 ^ 2 +
        mom0 * (ubar - ω0 ^ 2) / (ω1 ^ 2 - ω0 ^ 2) * ω1 ^ 2 = mom0 * ubar := by
      field_simp [hdiff_ne]
      ring
    rw [hident]
    dsimp only [ubar]
    field_simp [ne_of_gt hm0]
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
    have hident :
        mom0 * (ω1 ^ 2 - ubar) / (ω1 ^ 2 - ω0 ^ 2) * ω0 ^ (2 * 2) +
        mom0 * (ubar - ω0 ^ 2) / (ω1 ^ 2 - ω0 ^ 2) * ω1 ^ (2 * 2) =
        mom0 * (ubar ^ 2 + (ω1 ^ 2 - ubar) * (ubar - ω0 ^ 2)) := by
      field_simp [hdiff_ne]
      ring
    rw [hident, hrel]
    have hv : mom0 * (ubar ^ 2 + (vbar - ubar ^ 2)) = mom0 * vbar := by ring
    rw [hv]
    dsimp only [vbar]
    field_simp [ne_of_gt hm0]
  · unfold predErrorSq
    have hcos_eq : Real.cos (ω1 * τ) = Real.cos (ω0 * τ) := by
      have harg : ω1 * τ = (N : ℝ) * (2 * Real.pi) - ω0 * τ := by
        dsimp only [ω1, s]
        field_simp [ne_of_gt hτ]
      rw [harg, Real.cos_sub, cos_nat_mul_two_pi, sin_nat_mul_two_pi]
      ring
    have hvanish : ∀ φ : ℝ, Real.cos φ = Real.cos (ω0 * τ) →
        (1 - (2 * Real.cos (ω0 * τ) * Real.cos φ + (-1) * Real.cos (2 * φ))) ^ 2 +
        (2 * Real.cos (ω0 * τ) * Real.sin φ + (-1) * Real.sin (2 * φ)) ^ 2 = 0 := by
      intro φ hφ
      rw [hφ, Real.cos_two_mul, Real.sin_two_mul]
      have hre : 1 - (2 * Real.cos (ω0 * τ) * Real.cos (ω0 * τ) +
          (-1) * (2 * Real.cos φ ^ 2 - 1)) = 0 := by rw [hφ]; ring
      have him : 2 * Real.cos (ω0 * τ) * Real.sin φ +
          (-1) * (2 * Real.sin φ * Real.cos φ) = 0 := by rw [hφ]; ring
      rw [hre, him]
      ring
    have h11 : ((1 + 1 : ℕ) : ℝ) = 2 := by norm_num
    simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
               Fin.val_zero, Fin.val_one, zero_add, Nat.cast_one, one_mul, h11,
               w, ω, a]
    have h0 := hvanish (ω0 * τ) rfl
    have h1 := hvanish (ω1 * τ) hcos_eq
    have h0' :
        (1 - (2 * Real.cos (ω0 * τ) * Real.cos (ω0 * τ) + -1 * Real.cos (2 * ω0 * τ))) ^ 2 +
        (2 * Real.cos (ω0 * τ) * Real.sin (ω0 * τ) + -1 * Real.sin (2 * ω0 * τ)) ^ 2 = 0 := by
      simpa only [mul_assoc] using h0
    have h1' :
        (1 - (2 * Real.cos (ω0 * τ) * Real.cos (ω1 * τ) + -1 * Real.cos (2 * ω1 * τ))) ^ 2 +
        (2 * Real.cos (ω0 * τ) * Real.sin (ω1 * τ) + -1 * Real.sin (2 * ω1 * τ)) ^ 2 = 0 := by
      simpa only [mul_assoc] using h1
    rw [h0', h1', mul_zero, mul_zero, add_zero]

/-! ### Part 3: Exact `K = 2, L = 1` Horizon Floor and Complete Revival Taxonomy -/

private lemma one_sub_cos_quadratic_lower (θ₀ : ℝ) (h0 : 0 < θ₀) (h2pi : θ₀ < 2 * Real.pi) :
    let c₀ : ℝ := min (2 / (Real.pi ^ 2 * θ₀ ^ 2))
                      (2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4))
    0 < c₀ ∧ ∀ θ : ℝ, c₀ * θ ^ 2 * (θ₀ ^ 2 - θ ^ 2) ≤ 1 - Real.cos θ := by
  intro c₀
  have hpi : 0 < Real.pi := Real.pi_pos
  have hgap : 0 < 2 * Real.pi - θ₀ := by linarith
  have hc0_pos : 0 < c₀ := by
    dsimp only [c₀]
    exact lt_min (by positivity) (by positivity)
  refine ⟨hc0_pos, fun θ => ?_⟩
  have heven : 1 - Real.cos θ = 1 - Real.cos |θ| := by
    rw [Real.cos_abs]
  have hsq_abs : θ ^ 2 = |θ| ^ 2 := (sq_abs θ).symm
  rw [heven, hsq_abs]
  set t : ℝ := |θ|
  have ht_nn : 0 ≤ t := abs_nonneg θ
  by_cases hgt : θ₀ ≤ t
  · have hnonpos : θ₀ ^ 2 - t ^ 2 ≤ 0 := by nlinarith
    have h1 : c₀ * t ^ 2 * (θ₀ ^ 2 - t ^ 2) ≤ 0 := by
      have : 0 ≤ c₀ * t ^ 2 := by positivity
      nlinarith
    have h2 : 0 ≤ 1 - Real.cos t := by linarith [Real.cos_le_one t]
    linarith
  · push Not at hgt
    have hhalf_id : 1 - Real.cos t = 2 * Real.sin (t / 2) ^ 2 := by
      have h := Real.cos_two_mul (t / 2)
      have hcs := Real.cos_sq_add_sin_sq (t / 2)
      have h2t : 2 * (t / 2) = t := by ring
      rw [h2t] at h
      linarith
    rw [hhalf_id]
    by_cases hpi_le : t ≤ Real.pi
    · have hjordan : 2 / Real.pi * (t / 2) ≤ Real.sin (t / 2) :=
        Real.mul_le_sin (by linarith) (by linarith)
      have hsin_sq : (t / Real.pi) ^ 2 ≤ Real.sin (t / 2) ^ 2 := by
        have h1 : t / Real.pi = 2 / Real.pi * (t / 2) := by ring
        rw [h1]
        exact pow_le_pow_left₀ (by positivity) hjordan 2
      have hc0_le1 : c₀ ≤ 2 / (Real.pi ^ 2 * θ₀ ^ 2) := min_le_left _ _
      have hmid : c₀ * t ^ 2 * (θ₀ ^ 2 - t ^ 2) ≤ 2 * (t / Real.pi) ^ 2 := by
        have h1 : c₀ * t ^ 2 * (θ₀ ^ 2 - t ^ 2) ≤ c₀ * t ^ 2 * θ₀ ^ 2 := by
          have : 0 ≤ c₀ * t ^ 2 := by positivity
          nlinarith [sq_nonneg t]
        have h2 : c₀ * t ^ 2 * θ₀ ^ 2 ≤ (2 / (Real.pi ^ 2 * θ₀ ^ 2)) * t ^ 2 * θ₀ ^ 2 := by
          have : 0 ≤ t ^ 2 * θ₀ ^ 2 := by positivity
          nlinarith
        have h3 : (2 / (Real.pi ^ 2 * θ₀ ^ 2)) * t ^ 2 * θ₀ ^ 2 = 2 * (t / Real.pi) ^ 2 := by
          field_simp [ne_of_gt hpi, ne_of_gt h0]
        linarith
      linarith
    · push Not at hpi_le
      have harg_nn : 0 ≤ Real.pi - t / 2 := by linarith
      have harg_le : Real.pi - t / 2 ≤ Real.pi / 2 := by linarith
      have hsin_sym : Real.sin (t / 2) = Real.sin (Real.pi - t / 2) :=
        (Real.sin_pi_sub (t / 2)).symm
      have hjordan : 2 / Real.pi * (Real.pi - t / 2) ≤ Real.sin (Real.pi - t / 2) :=
        Real.mul_le_sin harg_nn harg_le
      have hlb_lin : (2 * Real.pi - θ₀) / Real.pi ≤ Real.sin (t / 2) := by
        rw [hsin_sym]
        have h1 : (2 * Real.pi - θ₀) / Real.pi ≤ 2 / Real.pi * (Real.pi - t / 2) := by
          have : 2 / Real.pi * (Real.pi - t / 2) = (2 * Real.pi - t) / Real.pi := by ring
          rw [this]
          exact div_le_div_of_nonneg_right (by linarith) (le_of_lt hpi)
        linarith
      have hsin_sq : ((2 * Real.pi - θ₀) / Real.pi) ^ 2 ≤ Real.sin (t / 2) ^ 2 :=
        pow_le_pow_left₀ (by positivity) hlb_lin 2
      have hc0_le2 : c₀ ≤ 2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4) := min_le_right _ _
      have hpoly_le : t ^ 2 * (θ₀ ^ 2 - t ^ 2) ≤ θ₀ ^ 4 := by
        have ht2_le : t ^ 2 ≤ θ₀ ^ 2 := by nlinarith
        nlinarith [sq_nonneg t]
      have h1 : c₀ * t ^ 2 * (θ₀ ^ 2 - t ^ 2) ≤ c₀ * θ₀ ^ 4 := by
        have : c₀ * (t ^ 2 * (θ₀ ^ 2 - t ^ 2)) ≤ c₀ * θ₀ ^ 4 :=
          mul_le_mul_of_nonneg_left hpoly_le (le_of_lt hc0_pos)
        linarith
      have h2 : c₀ * θ₀ ^ 4 ≤ (2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4)) * θ₀ ^ 4 :=
        mul_le_mul_of_nonneg_right hc0_le2 (by positivity)
      have h3 :
          (2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4)) * θ₀ ^ 4 =
          2 * ((2 * Real.pi - θ₀) / Real.pi) ^ 2 := by
        field_simp [ne_of_gt hpi, ne_of_gt h0]
      linarith

private lemma one_add_cos_linear_lower (θ₁ : ℝ) (h0 : 0 < θ₁) (hpi_lt : θ₁ < Real.pi) :
    let c₁ : ℝ := 2 * (Real.pi - θ₁) ^ 2 / (Real.pi ^ 2 * θ₁ ^ 2)
    0 < c₁ ∧ ∀ θ : ℝ, c₁ * (θ₁ ^ 2 - θ ^ 2) ≤ 1 + Real.cos θ := by
  intro c₁
  have hpi : 0 < Real.pi := Real.pi_pos
  have hgap : 0 < Real.pi - θ₁ := by linarith
  have hc1_pos : 0 < c₁ := by dsimp only [c₁]; positivity
  refine ⟨hc1_pos, fun θ => ?_⟩
  have heven : 1 + Real.cos θ = 1 + Real.cos |θ| := by rw [Real.cos_abs]
  have hsq_abs : θ ^ 2 = |θ| ^ 2 := (sq_abs θ).symm
  rw [heven, hsq_abs]
  set t : ℝ := |θ|
  have ht_nn : 0 ≤ t := abs_nonneg θ
  by_cases hgt : θ₁ ≤ t
  · have hnonpos : θ₁ ^ 2 - t ^ 2 ≤ 0 := by nlinarith
    have h1 : c₁ * (θ₁ ^ 2 - t ^ 2) ≤ 0 := by nlinarith
    have h2 : 0 ≤ 1 + Real.cos t := by linarith [Real.neg_one_le_cos t]
    linarith
  · push Not at hgt
    have hhalf_id : 1 + Real.cos t = 2 * Real.cos (t / 2) ^ 2 := by
      have h := Real.cos_two_mul (t / 2)
      have h2t : 2 * (t / 2) = t := by ring
      rw [h2t] at h
      linarith
    rw [hhalf_id]
    have hcos_sin : Real.cos (t / 2) = Real.sin (Real.pi / 2 - t / 2) :=
      (Real.sin_pi_div_two_sub (t / 2)).symm
    have hjordan : 2 / Real.pi * (Real.pi / 2 - t / 2) ≤ Real.sin (Real.pi / 2 - t / 2) :=
      Real.mul_le_sin (by linarith) (by linarith)
    have hlb : (Real.pi - θ₁) / Real.pi ≤ Real.cos (t / 2) := by
      rw [hcos_sin]
      have h1 : (Real.pi - θ₁) / Real.pi ≤ 2 / Real.pi * (Real.pi / 2 - t / 2) := by
        have : 2 / Real.pi * (Real.pi / 2 - t / 2) = (Real.pi - t) / Real.pi := by ring
        rw [this]
        exact div_le_div_of_nonneg_right (by linarith) (le_of_lt hpi)
      linarith
    have hcos_sq : ((Real.pi - θ₁) / Real.pi) ^ 2 ≤ Real.cos (t / 2) ^ 2 :=
      pow_le_pow_left₀ (by positivity) hlb 2
    have h1 : c₁ * (θ₁ ^ 2 - t ^ 2) ≤ c₁ * θ₁ ^ 2 := by nlinarith [sq_nonneg t]
    have h2 : c₁ * θ₁ ^ 2 = 2 * ((Real.pi - θ₁) / Real.pi) ^ 2 := by
      dsimp only [c₁]
      field_simp [ne_of_gt hpi, ne_of_gt h0]
    linarith

/-- Uniform strictly positive `L = 1` prediction-error floor strictly below the exact `K = 2`
    aliasing horizon `τ_crit(2) = min(2π / √(mom4 / mom2), π / √(mom2 / mom0))`. -/
theorem k2_l1_exact_horizon_positive_below (mom0 mom2 mom4 τ : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hm4 : 0 < mom4)
    (hτ_pos : 0 < τ) (hτ_lt : τ < aliasingHorizonK2 mom0 mom2 mom4) :
    ∃ δ : ℝ, 0 < δ ∧
      ∀ (r : ℕ) (w ω : Fin r → ℝ) (a : ℝ),
        (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = mom0 →
        evenMoment w ω 1 = mom2 →
        evenMoment w ω 2 = mom4 →
        δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => a) := by
  have hτ_lt_plus : τ < 2 * Real.pi / Real.sqrt (mom4 / mom2) :=
    lt_of_lt_of_le hτ_lt (min_le_left _ _)
  have hτ_lt_minus : τ < Real.pi / Real.sqrt (mom2 / mom0) :=
    lt_of_lt_of_le hτ_lt (min_le_right _ _)
  have hs42_pos : 0 < Real.sqrt (mom4 / mom2) := Real.sqrt_pos.mpr (div_pos hm4 hm2)
  have hs20_pos : 0 < Real.sqrt (mom2 / mom0) := Real.sqrt_pos.mpr (div_pos hm2 hm0)
  have hτ_s42_lt : τ * Real.sqrt (mom4 / mom2) < 2 * Real.pi :=
    (lt_div_iff₀ hs42_pos).mp hτ_lt_plus
  have hτ_s20_lt : τ * Real.sqrt (mom2 / mom0) < Real.pi :=
    (lt_div_iff₀ hs20_pos).mp hτ_lt_minus
  let θ₀ : ℝ := (τ * Real.sqrt (mom4 / mom2) + 2 * Real.pi) / 2
  let θ₁ : ℝ := (τ * Real.sqrt (mom2 / mom0) + Real.pi) / 2
  have hθ0_pos : 0 < θ₀ := by dsimp only [θ₀]; positivity
  have hθ0_lt : θ₀ < 2 * Real.pi := by dsimp only [θ₀]; linarith
  have hθ0_gt : τ * Real.sqrt (mom4 / mom2) < θ₀ := by dsimp only [θ₀]; linarith
  have hθ1_pos : 0 < θ₁ := by dsimp only [θ₁]; positivity
  have hθ1_lt : θ₁ < Real.pi := by dsimp only [θ₁]; linarith
  have hθ1_gt : τ * Real.sqrt (mom2 / mom0) < θ₁ := by dsimp only [θ₁]; linarith
  obtain ⟨hc0_pos, hlb0⟩ := one_sub_cos_quadratic_lower θ₀ hθ0_pos hθ0_lt
  obtain ⟨hc1_pos, hlb1⟩ := one_add_cos_linear_lower θ₁ hθ1_pos hθ1_lt
  set c₀ := min (2 / (Real.pi ^ 2 * θ₀ ^ 2))
                (2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4))
  set c₁ := 2 * (Real.pi - θ₁) ^ 2 / (Real.pi ^ 2 * θ₁ ^ 2)
  have hgap0 : 0 < θ₀ ^ 2 * mom2 - τ ^ 2 * mom4 := by
    have hsq : (τ * Real.sqrt (mom4 / mom2)) ^ 2 < θ₀ ^ 2 :=
      sq_lt_sq' (by linarith [mul_pos hτ_pos hs42_pos]) hθ0_gt
    rw [mul_pow, Real.sq_sqrt (le_of_lt (div_pos hm4 hm2))] at hsq
    have := mul_lt_mul_of_pos_right hsq hm2
    have hcancel : τ ^ 2 * (mom4 / mom2) * mom2 = τ ^ 2 * mom4 := by
      field_simp [ne_of_gt hm2]
    linarith
  have hgap1 : 0 < θ₁ ^ 2 * mom0 - τ ^ 2 * mom2 := by
    have hsq : (τ * Real.sqrt (mom2 / mom0)) ^ 2 < θ₁ ^ 2 :=
      sq_lt_sq' (by linarith [mul_pos hτ_pos hs20_pos]) hθ1_gt
    rw [mul_pow, Real.sq_sqrt (le_of_lt (div_pos hm2 hm0))] at hsq
    have := mul_lt_mul_of_pos_right hsq hm0
    have hcancel : τ ^ 2 * (mom2 / mom0) * mom0 = τ ^ 2 * mom2 := by
      field_simp [ne_of_gt hm0]
    linarith
  let δ₀ : ℝ := c₀ * τ ^ 2 * (θ₀ ^ 2 * mom2 - τ ^ 2 * mom4)
  let δ₁ : ℝ := c₁ * (θ₁ ^ 2 * mom0 - τ ^ 2 * mom2)
  have hδ0_pos : 0 < δ₀ := by dsimp only [δ₀]; positivity
  have hδ1_pos : 0 < δ₁ := by dsimp only [δ₁]; positivity
  refine ⟨δ₀ * δ₁ / mom0, by positivity, ?_⟩
  intro r w ω a hw hm0_eq hm2_eq hm4_eq
  let C : ℝ := ∑ j : Fin r, w j * Real.cos (ω j * τ)
  have herr_id : predErrorSq w ω τ (fun _ : Fin 1 => a) = mom0 * (1 + a ^ 2) - 2 * a * C := by
    rw [predErrorSq_one_expand]
    have hsum0 : ∑ j : Fin r, w j = mom0 := by
      simpa [evenMoment] using hm0_eq
    calc
      ∑ j : Fin r, w j * (1 - 2 * a * Real.cos (ω j * τ) + a ^ 2)
          = ∑ j : Fin r, (w j * (1 + a ^ 2) - (2 * a) * (w j * Real.cos (ω j * τ))) := by
              refine Finset.sum_congr rfl fun j _ => by ring
      _ = (∑ j : Fin r, w j * (1 + a ^ 2)) - ∑ j : Fin r, (2 * a) * (w j * Real.cos (ω j * τ)) :=
            Finset.sum_sub_distrib _ _
      _ = (∑ j : Fin r, w j) * (1 + a ^ 2) - 2 * a * C := by
            rw [← Finset.sum_mul, ← Finset.mul_sum]
      _ = mom0 * (1 + a ^ 2) - 2 * a * C := by rw [hsum0]
  have herr_ge : (mom0 - C) * (mom0 + C) / mom0 ≤ predErrorSq w ω τ (fun _ : Fin 1 => a) := by
    rw [herr_id]
    have hcomp :
        mom0 * (1 + a ^ 2) - 2 * a * C - (mom0 - C) * (mom0 + C) / mom0 =
        mom0 * (a - C / mom0) ^ 2 := by
      field_simp [ne_of_gt hm0]
      ring
    have hsq_nn : 0 ≤ mom0 * (a - C / mom0) ^ 2 := by positivity
    linarith
  have hsub_ge : δ₀ ≤ mom0 - C := by
    have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
    have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
    have hsum4 : ∑ j : Fin r, w j * (ω j) ^ 4 = mom4 := by simpa [evenMoment] using hm4_eq
    have hdiff_sum : mom0 - C = ∑ j : Fin r, w j * (1 - Real.cos (ω j * τ)) := by
      rw [← hsum0]
      dsimp only [C]
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun j _ => by ring
    rw [hdiff_sum]
    have hpt :
        ∑ j : Fin r, w j * (c₀ * (ω j * τ) ^ 2 * (θ₀ ^ 2 - (ω j * τ) ^ 2)) ≤
        ∑ j : Fin r, w j * (1 - Real.cos (ω j * τ)) :=
      Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hlb0 (ω j * τ)) (hw j)
    have hval :
        ∑ j : Fin r, w j * (c₀ * (ω j * τ) ^ 2 * (θ₀ ^ 2 - (ω j * τ) ^ 2)) = δ₀ := by
      calc
        ∑ j : Fin r, w j * (c₀ * (ω j * τ) ^ 2 * (θ₀ ^ 2 - (ω j * τ) ^ 2))
            = ∑ j : Fin r, ((c₀ * τ ^ 2 * θ₀ ^ 2) * (w j * (ω j) ^ 2) -
                            (c₀ * τ ^ 4) * (w j * (ω j) ^ 4)) := by
                refine Finset.sum_congr rfl fun j _ => by ring
        _ = (c₀ * τ ^ 2 * θ₀ ^ 2) * (∑ j : Fin r, w j * (ω j) ^ 2) -
            (c₀ * τ ^ 4) * (∑ j : Fin r, w j * (ω j) ^ 4) := by
              rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
        _ = (c₀ * τ ^ 2 * θ₀ ^ 2) * mom2 - (c₀ * τ ^ 4) * mom4 := by rw [hsum2, hsum4]
        _ = δ₀ := by dsimp only [δ₀]; ring
    linarith
  have hadd_ge : δ₁ ≤ mom0 + C := by
    have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
    have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
    have hadd_sum : mom0 + C = ∑ j : Fin r, w j * (1 + Real.cos (ω j * τ)) := by
      rw [← hsum0]
      dsimp only [C]
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => by ring
    rw [hadd_sum]
    have hpt :
        ∑ j : Fin r, w j * (c₁ * (θ₁ ^ 2 - (ω j * τ) ^ 2)) ≤
        ∑ j : Fin r, w j * (1 + Real.cos (ω j * τ)) :=
      Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hlb1 (ω j * τ)) (hw j)
    have hval : ∑ j : Fin r, w j * (c₁ * (θ₁ ^ 2 - (ω j * τ) ^ 2)) = δ₁ := by
      calc
        ∑ j : Fin r, w j * (c₁ * (θ₁ ^ 2 - (ω j * τ) ^ 2))
            = ∑ j : Fin r, ((c₁ * θ₁ ^ 2) * w j - (c₁ * τ ^ 2) * (w j * (ω j) ^ 2)) := by
                refine Finset.sum_congr rfl fun j _ => by ring
        _ = (c₁ * θ₁ ^ 2) * (∑ j : Fin r, w j) - (c₁ * τ ^ 2) * (∑ j : Fin r, w j * (ω j) ^ 2) := by
              rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
        _ = (c₁ * θ₁ ^ 2) * mom0 - (c₁ * τ ^ 2) * mom2 := by rw [hsum0, hsum2]
        _ = δ₁ := by dsimp only [δ₁]; ring
    linarith
  have hprod_ge : δ₀ * δ₁ ≤ (mom0 - C) * (mom0 + C) :=
    mul_le_mul hsub_ge hadd_ge (le_of_lt hδ1_pos) (le_trans (le_of_lt hδ0_pos) hsub_ge)
  have hdiv_ge : δ₀ * δ₁ / mom0 ≤ (mom0 - C) * (mom0 + C) / mom0 :=
    div_le_div_of_nonneg_right hprod_ge (le_of_lt hm0)
  linarith

private lemma a_plus_one_lattice_attain
    (mom0 mom2 mom4 τ : ℝ) (hm0 : 0 < mom0) (hm2 : 0 < mom2)
    (hκ : mom2 ^ 2 < mom0 * mom4) (hτ_pos : 0 < τ)
    (hge_thresh : 25 / 16 ≤ mom0 * mom4 / mom2 ^ 2)
    (hτ_ge : 2 * Real.pi / Real.sqrt (mom4 / mom2) ≤ τ) :
    ∃ (w ω : Fin 3 → ℝ),
      (∀ j, 0 ≤ w j) ∧
      evenMoment w ω 0 = mom0 ∧
      evenMoment w ω 1 = mom2 ∧
      evenMoment w ω 2 = mom4 ∧
      predErrorSq w ω τ (fun _ : Fin 1 => (1 : ℝ)) = 0 := by
  let Ω : ℝ := 2 * Real.pi / τ
  have hΩ_pos : 0 < Ω := div_pos (by positivity) hτ_pos
  have hΩ_ne : Ω ≠ 0 := ne_of_gt hΩ_pos
  let x : ℝ := mom2 / (mom0 * Ω ^ 2)
  let y : ℝ := mom4 / (mom0 * Ω ^ 4)
  let κ : ℝ := mom0 * mom4 / mom2 ^ 2
  have hx_pos : 0 < x := by dsimp only [x]; positivity
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]
    rw [one_lt_div (sq_pos_of_pos hm2)]
    exact hκ
  have hy_eq : y = κ * x ^ 2 := by
    dsimp only [y, κ, x]
    field_simp [ne_of_gt hm0, ne_of_gt hm2, hΩ_ne]
  have hx_ge_invκ : 1 ≤ κ * x := by
    have h42_pos : 0 < mom4 / mom2 := div_pos (by nlinarith) hm2
    have hsqrt_pos : 0 < Real.sqrt (mom4 / mom2) := Real.sqrt_pos.mpr h42_pos
    have hΩ_le : Ω ≤ Real.sqrt (mom4 / mom2) := by
      dsimp only [Ω]
      rw [div_le_iff₀ hτ_pos]
      have := (div_le_iff₀ hsqrt_pos).mp hτ_ge
      linarith
    have hΩsq_le : Ω ^ 2 ≤ mom4 / mom2 := by
      have hsq : Ω ^ 2 ≤ (Real.sqrt (mom4 / mom2)) ^ 2 :=
        pow_le_pow_left₀ (le_of_lt hΩ_pos) hΩ_le 2
      rwa [Real.sq_sqrt (le_of_lt h42_pos)] at hsq
    have hkx : κ * x = (mom4 / mom2) / Ω ^ 2 := by
      dsimp only [κ, x]
      field_simp [ne_of_gt hm0, ne_of_gt hm2, hΩ_ne]
    rw [hkx]
    exact (one_le_div (sq_pos_of_pos hΩ_pos)).mpr hΩsq_le
  -- Choose integer triple (nA, nB, nC) with nA < nB < nC so squares a, b, c give nonnegative weights
  have hex_triple : ∃ (nA nB nC : ℕ),
      let a : ℝ := ((nA : ℝ) ^ 2)
      let b : ℝ := ((nB : ℝ) ^ 2)
      let c : ℝ := ((nC : ℝ) ^ 2)
      a < b ∧ b < c ∧
      0 ≤ c * (b - x) + (y - b * x) ∧
      0 ≤ c * (x - a) - (y - a * x) ∧
      0 ≤ y - (a + b) * x + a * b := by
    let k : ℕ := Nat.floor (Real.sqrt x)
    have hk_le : (k : ℝ) ≤ Real.sqrt x := Nat.floor_le (Real.sqrt_nonneg x)
    have hk_lt : Real.sqrt x < ((k + 1 : ℕ) : ℝ) := by
      simpa [Nat.cast_add, Nat.cast_one] using Nat.lt_floor_add_one (Real.sqrt x)
    have hk_sq_le : (k : ℝ) ^ 2 ≤ x := by
      have hsq : (k : ℝ) ^ 2 ≤ (Real.sqrt x) ^ 2 := pow_le_pow_left₀ (Nat.cast_nonneg k) hk_le 2
      rwa [Real.sq_sqrt (le_of_lt hx_pos)] at hsq
    have hx_lt_succ : x < ((k + 1 : ℕ) : ℝ) ^ 2 := by
      have hsq : (Real.sqrt x) ^ 2 < ((k + 1 : ℕ) : ℝ) ^ 2 :=
        sq_lt_sq' (by linarith [Real.sqrt_nonneg x]) hk_lt
      rwa [Real.sq_sqrt (le_of_lt hx_pos)] at hsq
    rcases eq_or_lt_of_le hk_sq_le with hx_eq_ksq | hk_sq_lt
    · -- Exact square case x = k² (note k ≥ 1 since x > 0)
      have hk_ge1 : 1 ≤ k := by
        by_contra h0
        have hk0 : k = 0 := by omega
        rw [hk0] at hx_eq_ksq
        simp at hx_eq_ksq
        linarith
      let nA : ℕ := k - 1
      let nB : ℕ := k
      have ha_lt_b : (nA : ℝ) ^ 2 < (nB : ℝ) ^ 2 := by
        have hlt : (nA : ℝ) < (nB : ℝ) := by
          dsimp only [nA, nB]
          exact_mod_cast (by omega : k - 1 < k)
        exact sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) nA, Nat.cast_nonneg (α := ℝ) nB]) hlt
      have hba_pos : 0 < (nB : ℝ) ^ 2 - (nA : ℝ) ^ 2 := sub_pos.mpr ha_lt_b
      let need : ℝ := (y - (nA : ℝ) ^ 2 * x) / ((nB : ℝ) ^ 2 - (nA : ℝ) ^ 2)
      obtain ⟨nC, hnC⟩ := exists_nat_gt (max (nB : ℝ) (Real.sqrt (max 0 need)) + 1)
      have hnC_gt_B : (nB : ℝ) < (nC : ℝ) := by
        have : (nB : ℝ) ≤ max (nB : ℝ) (Real.sqrt (max 0 need)) := le_max_left _ _
        linarith
      have hb_lt_c : (nB : ℝ) ^ 2 < (nC : ℝ) ^ 2 :=
        sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) nB, Nat.cast_nonneg (α := ℝ) nC]) hnC_gt_B
      have hc_ge : need ≤ (nC : ℝ) ^ 2 := by
        have h1 : Real.sqrt (max 0 need) < (nC : ℝ) := by
          have : Real.sqrt (max 0 need) ≤ max (nB : ℝ) (Real.sqrt (max 0 need)) := le_max_right _ _
          linarith
        have hsq : (Real.sqrt (max 0 need)) ^ 2 ≤ (nC : ℝ) ^ 2 :=
          le_of_lt (sq_lt_sq' (by linarith [Real.sqrt_nonneg (max 0 need)]) h1)
        rw [Real.sq_sqrt (le_max_left _ _)] at hsq
        exact le_trans (le_max_right _ _) hsq
      refine ⟨nA, nB, nC, ha_lt_b, hb_lt_c, ?_, ?_, ?_⟩
      · have hxb : x = (nB : ℝ) ^ 2 := hx_eq_ksq.symm
        rw [hxb, hy_eq, hxb]
        nlinarith [sq_nonneg ((nB : ℝ) ^ 2)]
      · have hxb : x = (nB : ℝ) ^ 2 := hx_eq_ksq.symm
        have hmul := (div_le_iff₀ hba_pos).mp hc_ge
        rw [hxb] at hmul ⊢
        linarith
      · have hxb : x = (nB : ℝ) ^ 2 := hx_eq_ksq.symm
        rw [hxb, hy_eq, hxb]
        nlinarith [sq_nonneg ((nB : ℝ) ^ 2)]
    · -- Strict interior case k² < x < (k+1)²
      let nA : ℕ := k
      let nB : ℕ := k + 1
      have ha_lt_b : (nA : ℝ) ^ 2 < (nB : ℝ) ^ 2 := by
        have hlt : (nA : ℝ) < (nB : ℝ) := by dsimp only [nA, nB]; push_cast; linarith
        exact sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) nA, Nat.cast_nonneg (α := ℝ) nB]) hlt
      have hxa_pos : 0 < x - (nA : ℝ) ^ 2 := sub_pos.mpr hk_sq_lt
      have hbx_pos : 0 < (nB : ℝ) ^ 2 - x := sub_pos.mpr hx_lt_succ
      let cNeed : ℝ :=
        max ((y - (nA : ℝ) ^ 2 * x) / (x - (nA : ℝ) ^ 2))
            (((nB : ℝ) ^ 2 * x - y) / ((nB : ℝ) ^ 2 - x))
      obtain ⟨nC, hnC⟩ := exists_nat_gt (max (nB : ℝ) (Real.sqrt (max 0 cNeed)) + 1)
      have hnC_gt_B : (nB : ℝ) < (nC : ℝ) := by
        have : (nB : ℝ) ≤ max (nB : ℝ) (Real.sqrt (max 0 cNeed)) := le_max_left _ _
        linarith
      have hb_lt_c : (nB : ℝ) ^ 2 < (nC : ℝ) ^ 2 :=
        sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) nB, Nat.cast_nonneg (α := ℝ) nC]) hnC_gt_B
      have hc_ge_need : cNeed ≤ (nC : ℝ) ^ 2 := by
        have h1 : Real.sqrt (max 0 cNeed) < (nC : ℝ) := by
          have : Real.sqrt (max 0 cNeed) ≤ max (nB : ℝ) (Real.sqrt (max 0 cNeed)) := le_max_right _ _
          linarith
        have hsq : (Real.sqrt (max 0 cNeed)) ^ 2 ≤ (nC : ℝ) ^ 2 :=
          le_of_lt (sq_lt_sq' (by linarith [Real.sqrt_nonneg (max 0 cNeed)]) h1)
        rw [Real.sq_sqrt (le_max_left _ _)] at hsq
        exact le_trans (le_max_right _ _) hsq
      have hc_ge1 : (y - (nA : ℝ) ^ 2 * x) / (x - (nA : ℝ) ^ 2) ≤ (nC : ℝ) ^ 2 :=
        le_trans (le_max_left _ _) hc_ge_need
      have hc_ge2 : ((nB : ℝ) ^ 2 * x - y) / ((nB : ℝ) ^ 2 - x) ≤ (nC : ℝ) ^ 2 :=
        le_trans (le_max_right _ _) hc_ge_need
      refine ⟨nA, nB, nC, ha_lt_b, hb_lt_c, ?_, ?_, ?_⟩
      · have hmul := (div_le_iff₀ hbx_pos).mp hc_ge2
        linarith
      · have hmul := (div_le_iff₀ hxa_pos).mp hc_ge1
        linarith
      · rw [hy_eq]
        by_cases hk0 : k = 0
        · dsimp only [nA, nB]
          rw [hk0]
          simp only [Nat.cast_zero, zero_add, Nat.cast_one, one_pow, zero_pow (by norm_num : 2 ≠ 0),
                     zero_mul, one_mul]
          nlinarith
        · have hk_ge1 : (1 : ℝ) ≤ (k : ℝ) := by exact_mod_cast (Nat.one_le_iff_ne_zero.mpr hk0)
          let t : ℝ := (k : ℝ) * ((k : ℝ) + 1)
          have ht_ge2 : 2 ≤ t := by dsimp only [t]; nlinarith
          have hab_sum : (nA : ℝ) ^ 2 + (nB : ℝ) ^ 2 = 2 * t + 1 := by
            dsimp only [nA, nB, t]; push_cast; ring
          have hab_prod : (nA : ℝ) ^ 2 * (nB : ℝ) ^ 2 = t ^ 2 := by
            dsimp only [nA, nB, t]; push_cast; ring
          rw [hab_sum, hab_prod]
          have hdisc : (2 * t + 1) ^ 2 ≤ 4 * κ * t ^ 2 := by
            have h25 : 4 * (2 * t + 1) ^ 2 ≤ 25 * t ^ 2 := by
              have hfac : 25 * t ^ 2 - 4 * (2 * t + 1) ^ 2 = (t - 2) * (9 * t + 2) := by ring
              have hpos : 0 ≤ (t - 2) * (9 * t + 2) := by nlinarith
              linarith
            have h16 : 25 * t ^ 2 ≤ 16 * κ * t ^ 2 := by
              have : 0 ≤ (16 * κ - 25) * t ^ 2 := mul_nonneg (by linarith) (sq_nonneg t)
              linarith
            linarith
          have hcomp :
              4 * κ * (κ * x ^ 2 - (2 * t + 1) * x + t ^ 2) =
              (2 * κ * x - (2 * t + 1)) ^ 2 + (4 * κ * t ^ 2 - (2 * t + 1) ^ 2) := by ring
          have hprod_nn : 0 ≤ 4 * κ * (κ * x ^ 2 - (2 * t + 1) * x + t ^ 2) := by
            rw [hcomp]
            have h1 := sq_nonneg (2 * κ * x - (2 * t + 1))
            linarith
          exact nonneg_of_mul_nonneg_right hprod_nn (by linarith)
  rcases hex_triple with ⟨nA, nB, nC, hab, hbc, hna, hnb, hnc⟩
  have hw := three_point_moment_weights ((nA : ℝ) ^ 2) ((nB : ℝ) ^ 2) ((nC : ℝ) ^ 2) x y
    hab hbc hna hnb hnc
  rcases hw with ⟨hwa, hwb, hwc, hsum1, hsumx, hsumy⟩
  set a := (nA : ℝ) ^ 2
  set b := (nB : ℝ) ^ 2
  set c := (nC : ℝ) ^ 2
  set wa := (c * (b - x) + (y - b * x)) / ((b - a) * (c - a))
  set wb := (c * (x - a) - (y - a * x)) / ((b - a) * (c - b))
  set wc := (y - (a + b) * x + a * b) / ((c - a) * (c - b))
  let w : Fin 3 → ℝ := ![mom0 * wa, mom0 * wb, mom0 * wc]
  let ω : Fin 3 → ℝ := ![(nA : ℝ) * Ω, (nB : ℝ) * Ω, (nC : ℝ) * Ω]
  refine ⟨w, ω, ?_, ?_, ?_, ?_, ?_⟩
  · intro j
    fin_cases j
    · exact mul_nonneg (le_of_lt hm0) hwa
    · exact mul_nonneg (le_of_lt hm0) hwb
    · exact mul_nonneg (le_of_lt hm0) hwc
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, mul_zero, pow_zero, mul_one]
    linarith [congrArg (mom0 * ·) hsum1]
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, mul_one]
    have hcalc :
        mom0 * wa * ((nA : ℝ) * Ω) ^ 2 + mom0 * wb * ((nB : ℝ) * Ω) ^ 2 +
        mom0 * wc * ((nC : ℝ) * Ω) ^ 2 =
        mom0 * Ω ^ 2 * (wa * a + wb * b + wc * c) := by dsimp only [a, b, c]; ring
    rw [hcalc, hsumx]
    dsimp only [x]
    exact mul_div_cancel₀ mom2 (mul_ne_zero (ne_of_gt hm0) (pow_ne_zero 2 hΩ_ne))
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons]
    have hcalc :
        mom0 * wa * ((nA : ℝ) * Ω) ^ (2 * 2) + mom0 * wb * ((nB : ℝ) * Ω) ^ (2 * 2) +
        mom0 * wc * ((nC : ℝ) * Ω) ^ (2 * 2) =
        mom0 * Ω ^ 4 * (wa * a ^ 2 + wb * b ^ 2 + wc * c ^ 2) := by dsimp only [a, b, c]; ring
    rw [hcalc, hsumy]
    dsimp only [y]
    exact mul_div_cancel₀ mom4 (mul_ne_zero (ne_of_gt hm0) (pow_ne_zero 4 hΩ_ne))
  · rw [predErrorSq_one_expand]
    have hΩτ : Ω * τ = 2 * Real.pi := by dsimp only [Ω]; field_simp [ne_of_gt hτ_pos]
    have hcosA : Real.cos (((nA : ℝ) * Ω) * τ) = 1 := by
      rw [mul_assoc, hΩτ]; exact cos_nat_mul_two_pi nA
    have hcosB : Real.cos (((nB : ℝ) * Ω) * τ) = 1 := by
      rw [mul_assoc, hΩτ]; exact cos_nat_mul_two_pi nB
    have hcosC : Real.cos (((nC : ℝ) * Ω) * τ) = 1 := by
      rw [mul_assoc, hΩτ]; exact cos_nat_mul_two_pi nC
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, hcosA, hcosB, hcosC]
    ring

private lemma a_minus_one_lattice_attain
    (mom0 mom2 mom4 τ : ℝ) (hm0 : 0 < mom0) (hm2 : 0 < mom2)
    (hκ : mom2 ^ 2 < mom0 * mom4) (hτ_pos : 0 < τ)
    (hτ_gt : Real.pi / Real.sqrt (mom2 / mom0) < τ)
    (hquad : ∀ k : ℕ,
      ((2 * k + 1 : ℕ) : ℝ) ^ 2 < mom2 / (mom0 * (Real.pi / τ) ^ 2) →
      mom2 / (mom0 * (Real.pi / τ) ^ 2) < ((2 * k + 3 : ℕ) : ℝ) ^ 2 →
      0 ≤ (mom0 * mom4 / mom2 ^ 2) * (mom2 / (mom0 * (Real.pi / τ) ^ 2)) ^ 2 -
          (((2 * k + 1 : ℕ) : ℝ) ^ 2 + ((2 * k + 3 : ℕ) : ℝ) ^ 2) *
            (mom2 / (mom0 * (Real.pi / τ) ^ 2)) +
          ((2 * k + 1 : ℕ) : ℝ) ^ 2 * ((2 * k + 3 : ℕ) : ℝ) ^ 2) :
    ∃ (w ω : Fin 3 → ℝ),
      (∀ j, 0 ≤ w j) ∧
      evenMoment w ω 0 = mom0 ∧
      evenMoment w ω 1 = mom2 ∧
      evenMoment w ω 2 = mom4 ∧
      predErrorSq w ω τ (fun _ : Fin 1 => (-1 : ℝ)) = 0 := by
  let Ωm : ℝ := Real.pi / τ
  have hΩ_pos : 0 < Ωm := div_pos Real.pi_pos hτ_pos
  have hΩ_ne : Ωm ≠ 0 := ne_of_gt hΩ_pos
  let z : ℝ := mom2 / (mom0 * Ωm ^ 2)
  let y : ℝ := mom4 / (mom0 * Ωm ^ 4)
  let κ : ℝ := mom0 * mom4 / mom2 ^ 2
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]
    rw [one_lt_div (sq_pos_of_pos hm2)]
    exact hκ
  have hy_eq : y = κ * z ^ 2 := by
    dsimp only [y, κ, z]
    field_simp [ne_of_gt hm0, ne_of_gt hm2, hΩ_ne]
  have hz_gt1 : 1 < z := by
    have h20_pos : 0 < mom2 / mom0 := div_pos hm2 hm0
    have hs_pos : 0 < Real.sqrt (mom2 / mom0) := Real.sqrt_pos.mpr h20_pos
    have hΩ_lt : Ωm < Real.sqrt (mom2 / mom0) := by
      dsimp only [Ωm]
      rw [div_lt_iff₀ hτ_pos]
      have := (div_lt_iff₀ hs_pos).mp hτ_gt
      linarith
    have hΩsq_lt : Ωm ^ 2 < mom2 / mom0 := by
      have hsq : Ωm ^ 2 < (Real.sqrt (mom2 / mom0)) ^ 2 :=
        sq_lt_sq' (by linarith) hΩ_lt
      rwa [Real.sq_sqrt (le_of_lt h20_pos)] at hsq
    have hz_eq : z = (mom2 / mom0) / Ωm ^ 2 := by
      dsimp only [z]; field_simp [ne_of_gt hm0, hΩ_ne]
    rw [hz_eq]
    exact (one_lt_div (sq_pos_of_pos hΩ_pos)).mpr hΩsq_lt
  have hsqrtz_gt1 : 1 < Real.sqrt z := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (by norm_num) hz_gt1
  have hex_triple : ∃ (kA kB kC : ℕ),
      let a : ℝ := ((2 * kA + 1 : ℕ) : ℝ) ^ 2
      let b : ℝ := ((2 * kB + 1 : ℕ) : ℝ) ^ 2
      let c : ℝ := ((2 * kC + 1 : ℕ) : ℝ) ^ 2
      a < b ∧ b < c ∧
      0 ≤ c * (b - z) + (y - b * z) ∧
      0 ≤ c * (z - a) - (y - a * z) ∧
      0 ≤ y - (a + b) * z + a * b := by
    let k : ℕ := Nat.floor ((Real.sqrt z - 1) / 2)
    have hk_le : (k : ℝ) ≤ (Real.sqrt z - 1) / 2 := Nat.floor_le (by linarith)
    have hk_lt : (Real.sqrt z - 1) / 2 < ((k + 1 : ℕ) : ℝ) := by
      simpa [Nat.cast_add, Nat.cast_one] using Nat.lt_floor_add_one ((Real.sqrt z - 1) / 2)
    have hodd_le : ((2 * k + 1 : ℕ) : ℝ) ≤ Real.sqrt z := by push_cast; linarith
    have hodd_lt : Real.sqrt z < ((2 * k + 3 : ℕ) : ℝ) := by push_cast at hk_lt ⊢; linarith
    have ha_le_z : ((2 * k + 1 : ℕ) : ℝ) ^ 2 ≤ z := by
      have hsq : ((2 * k + 1 : ℕ) : ℝ) ^ 2 ≤ (Real.sqrt z) ^ 2 :=
        pow_le_pow_left₀ (by positivity) hodd_le 2
      rwa [Real.sq_sqrt (by linarith)] at hsq
    have hz_lt_b : z < ((2 * k + 3 : ℕ) : ℝ) ^ 2 := by
      have hsq : (Real.sqrt z) ^ 2 < ((2 * k + 3 : ℕ) : ℝ) ^ 2 :=
        sq_lt_sq' (by linarith) hodd_lt
      rwa [Real.sq_sqrt (by linarith)] at hsq
    rcases eq_or_lt_of_le ha_le_z with hz_eq | ha_lt_z
    · have hk_ge1 : 1 ≤ k := by
        by_contra h0
        have hk0 : k = 0 := by omega
        rw [hk0] at hz_eq
        simp at hz_eq
        linarith
      let kA : ℕ := k - 1
      let kB : ℕ := k
      have ha_lt_b : ((2 * kA + 1 : ℕ) : ℝ) ^ 2 < ((2 * kB + 1 : ℕ) : ℝ) ^ 2 := by
        have hlt : ((2 * kA + 1 : ℕ) : ℝ) < ((2 * kB + 1 : ℕ) : ℝ) := by
          dsimp only [kA, kB]
          exact_mod_cast (by omega : 2 * (k - 1) + 1 < 2 * k + 1)
        exact sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) (2 * kA + 1),
                                      Nat.cast_nonneg (α := ℝ) (2 * kB + 1)]) hlt
      have hba_pos : 0 < ((2 * kB + 1 : ℕ) : ℝ) ^ 2 - ((2 * kA + 1 : ℕ) : ℝ) ^ 2 :=
        sub_pos.mpr ha_lt_b
      let need : ℝ := (y - ((2 * kA + 1 : ℕ) : ℝ) ^ 2 * z) /
                      (((2 * kB + 1 : ℕ) : ℝ) ^ 2 - ((2 * kA + 1 : ℕ) : ℝ) ^ 2)
      obtain ⟨kC, hkC⟩ := exists_nat_gt (max (kB : ℝ) (Real.sqrt (max 0 need)) + 1)
      have hkC_gt : ((2 * kB + 1 : ℕ) : ℝ) < ((2 * kC + 1 : ℕ) : ℝ) := by
        have : (kB : ℝ) ≤ max (kB : ℝ) (Real.sqrt (max 0 need)) := le_max_left _ _
        push_cast; linarith
      have hb_lt_c : ((2 * kB + 1 : ℕ) : ℝ) ^ 2 < ((2 * kC + 1 : ℕ) : ℝ) ^ 2 :=
        sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) (2 * kB + 1),
                                Nat.cast_nonneg (α := ℝ) (2 * kC + 1)]) hkC_gt
      have hc_ge : need ≤ ((2 * kC + 1 : ℕ) : ℝ) ^ 2 := by
        have h1 : Real.sqrt (max 0 need) < ((2 * kC + 1 : ℕ) : ℝ) := by
          have : Real.sqrt (max 0 need) ≤ max (kB : ℝ) (Real.sqrt (max 0 need)) := le_max_right _ _
          push_cast; linarith [Nat.cast_nonneg (α := ℝ) kC]
        have hsq : (Real.sqrt (max 0 need)) ^ 2 ≤ ((2 * kC + 1 : ℕ) : ℝ) ^ 2 :=
          le_of_lt (sq_lt_sq' (by linarith [Real.sqrt_nonneg (max 0 need)]) h1)
        rw [Real.sq_sqrt (le_max_left _ _)] at hsq
        exact le_trans (le_max_right _ _) hsq
      refine ⟨kA, kB, kC, ha_lt_b, hb_lt_c, ?_, ?_, ?_⟩
      · have hzb : z = ((2 * kB + 1 : ℕ) : ℝ) ^ 2 := hz_eq.symm
        rw [hzb, hy_eq, hzb]
        nlinarith [sq_nonneg (((2 * kB + 1 : ℕ) : ℝ) ^ 2)]
      · have hzb : z = ((2 * kB + 1 : ℕ) : ℝ) ^ 2 := hz_eq.symm
        have hmul := (div_le_iff₀ hba_pos).mp hc_ge
        rw [hzb] at hmul ⊢
        linarith
      · have hzb : z = ((2 * kB + 1 : ℕ) : ℝ) ^ 2 := hz_eq.symm
        rw [hzb, hy_eq, hzb]
        nlinarith [sq_nonneg (((2 * kB + 1 : ℕ) : ℝ) ^ 2)]
    · let kA : ℕ := k
      let kB : ℕ := k + 1
      have h2kB : (2 * kB + 1 : ℕ) = 2 * k + 3 := by dsimp only [kB]; omega
      have ha_lt_b : ((2 * kA + 1 : ℕ) : ℝ) ^ 2 < ((2 * kB + 1 : ℕ) : ℝ) ^ 2 := by
        have hlt : ((2 * kA + 1 : ℕ) : ℝ) < ((2 * kB + 1 : ℕ) : ℝ) := by
          dsimp only [kA, kB]; push_cast; linarith
        exact sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) (2 * kA + 1),
                                      Nat.cast_nonneg (α := ℝ) (2 * kB + 1)]) hlt
      have hza_pos : 0 < z - ((2 * kA + 1 : ℕ) : ℝ) ^ 2 := sub_pos.mpr ha_lt_z
      have hbz_pos : 0 < ((2 * kB + 1 : ℕ) : ℝ) ^ 2 - z := by rw [h2kB]; exact sub_pos.mpr hz_lt_b
      let cNeed : ℝ :=
        max ((y - ((2 * kA + 1 : ℕ) : ℝ) ^ 2 * z) / (z - ((2 * kA + 1 : ℕ) : ℝ) ^ 2))
            ((((2 * kB + 1 : ℕ) : ℝ) ^ 2 * z - y) / (((2 * kB + 1 : ℕ) : ℝ) ^ 2 - z))
      obtain ⟨kC, hkC⟩ := exists_nat_gt (max (kB : ℝ) (Real.sqrt (max 0 cNeed)) + 1)
      have hkC_gt : ((2 * kB + 1 : ℕ) : ℝ) < ((2 * kC + 1 : ℕ) : ℝ) := by
        have : (kB : ℝ) ≤ max (kB : ℝ) (Real.sqrt (max 0 cNeed)) := le_max_left _ _
        push_cast; linarith
      have hb_lt_c : ((2 * kB + 1 : ℕ) : ℝ) ^ 2 < ((2 * kC + 1 : ℕ) : ℝ) ^ 2 :=
        sq_lt_sq' (by linarith [Nat.cast_nonneg (α := ℝ) (2 * kB + 1),
                                Nat.cast_nonneg (α := ℝ) (2 * kC + 1)]) hkC_gt
      have hc_ge_need : cNeed ≤ ((2 * kC + 1 : ℕ) : ℝ) ^ 2 := by
        have h1 : Real.sqrt (max 0 cNeed) < ((2 * kC + 1 : ℕ) : ℝ) := by
          have : Real.sqrt (max 0 cNeed) ≤ max (kB : ℝ) (Real.sqrt (max 0 cNeed)) := le_max_right _ _
          push_cast; linarith [Nat.cast_nonneg (α := ℝ) kC]
        have hsq : (Real.sqrt (max 0 cNeed)) ^ 2 ≤ ((2 * kC + 1 : ℕ) : ℝ) ^ 2 :=
          le_of_lt (sq_lt_sq' (by linarith [Real.sqrt_nonneg (max 0 cNeed)]) h1)
        rw [Real.sq_sqrt (le_max_left _ _)] at hsq
        exact le_trans (le_max_right _ _) hsq
      have hc_ge1 : (y - ((2 * kA + 1 : ℕ) : ℝ) ^ 2 * z) / (z - ((2 * kA + 1 : ℕ) : ℝ) ^ 2) ≤
          ((2 * kC + 1 : ℕ) : ℝ) ^ 2 := le_trans (le_max_left _ _) hc_ge_need
      have hc_ge2 : (((2 * kB + 1 : ℕ) : ℝ) ^ 2 * z - y) / (((2 * kB + 1 : ℕ) : ℝ) ^ 2 - z) ≤
          ((2 * kC + 1 : ℕ) : ℝ) ^ 2 := le_trans (le_max_right _ _) hc_ge_need
      refine ⟨kA, kB, kC, ha_lt_b, hb_lt_c, ?_, ?_, ?_⟩
      · have hmul := (div_le_iff₀ hbz_pos).mp hc_ge2; linarith
      · have hmul := (div_le_iff₀ hza_pos).mp hc_ge1; linarith
      · rw [hy_eq, h2kB]
        exact hquad k ha_lt_z hz_lt_b
  rcases hex_triple with ⟨kA, kB, kC, hab, hbc, hna, hnb, hnc⟩
  have hw := three_point_moment_weights
    (((2 * kA + 1 : ℕ) : ℝ) ^ 2) (((2 * kB + 1 : ℕ) : ℝ) ^ 2) (((2 * kC + 1 : ℕ) : ℝ) ^ 2)
    z y hab hbc hna hnb hnc
  rcases hw with ⟨hwa, hwb, hwc, hsum1, hsumz, hsumy⟩
  set a := ((2 * kA + 1 : ℕ) : ℝ) ^ 2
  set b := ((2 * kB + 1 : ℕ) : ℝ) ^ 2
  set c := ((2 * kC + 1 : ℕ) : ℝ) ^ 2
  set wa := (c * (b - z) + (y - b * z)) / ((b - a) * (c - a))
  set wb := (c * (z - a) - (y - a * z)) / ((b - a) * (c - b))
  set wc := (y - (a + b) * z + a * b) / ((c - a) * (c - b))
  let w : Fin 3 → ℝ := ![mom0 * wa, mom0 * wb, mom0 * wc]
  let ω : Fin 3 → ℝ := ![((2 * kA + 1 : ℕ) : ℝ) * Ωm, ((2 * kB + 1 : ℕ) : ℝ) * Ωm,
                         ((2 * kC + 1 : ℕ) : ℝ) * Ωm]
  refine ⟨w, ω, ?_, ?_, ?_, ?_, ?_⟩
  · intro j; fin_cases j <;> simp [w] <;> positivity
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, mul_zero, pow_zero, mul_one]
    linarith [congrArg (mom0 * ·) hsum1]
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, mul_one]
    have hcalc :
        mom0 * wa * (((2 * kA + 1 : ℕ) : ℝ) * Ωm) ^ 2 +
        mom0 * wb * (((2 * kB + 1 : ℕ) : ℝ) * Ωm) ^ 2 +
        mom0 * wc * (((2 * kC + 1 : ℕ) : ℝ) * Ωm) ^ 2 =
        mom0 * Ωm ^ 2 * (wa * a + wb * b + wc * c) := by dsimp only [a, b, c]; ring
    rw [hcalc, hsumz]
    dsimp only [z]
    field_simp [ne_of_gt hm0, hΩ_ne]
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons]
    have hcalc :
        mom0 * wa * (((2 * kA + 1 : ℕ) : ℝ) * Ωm) ^ (2 * 2) +
        mom0 * wb * (((2 * kB + 1 : ℕ) : ℝ) * Ωm) ^ (2 * 2) +
        mom0 * wc * (((2 * kC + 1 : ℕ) : ℝ) * Ωm) ^ (2 * 2) =
        mom0 * Ωm ^ 4 * (wa * a ^ 2 + wb * b ^ 2 + wc * c ^ 2) := by dsimp only [a, b, c]; ring
    rw [hcalc, hsumy]
    dsimp only [y]
    field_simp [ne_of_gt hm0, hΩ_ne]
  · rw [predErrorSq_one_expand]
    have hΩτ : Ωm * τ = Real.pi := by dsimp only [Ωm]; field_simp [ne_of_gt hτ_pos]
    simp only [w, ω, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
               Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, mul_assoc, hΩτ,
               cos_odd_nat_mul_pi]
    ring

private lemma one_sub_cos_shifted_chord_lower (ε : ℝ) (hε0 : 0 < ε) (hε1 : ε ≤ 1 / 2) :
    let α : ℝ := 1 + ε
    let β : ℝ := 4 - ε
    let c : ℝ := ε ^ 2 / 18
    0 < c ∧
    ∀ θ : ℝ, -(c * (((θ / (2 * Real.pi)) ^ 2 - α) * ((θ / (2 * Real.pi)) ^ 2 - β))) ≤
      1 - Real.cos θ := by
  intro α β c
  have hpi : 0 < Real.pi := Real.pi_pos
  have hc_pos : 0 < c := by dsimp only [c]; positivity
  refine ⟨hc_pos, fun θ => ?_⟩
  have heven : 1 - Real.cos θ = 1 - Real.cos |θ| := by rw [Real.cos_abs]
  have hsq_abs : (θ / (2 * Real.pi)) ^ 2 = (|θ| / (2 * Real.pi)) ^ 2 := by
    rw [div_pow, div_pow, sq_abs]
  rw [heven, hsq_abs]
  set t : ℝ := |θ| / (2 * Real.pi)
  have ht_nn : 0 ≤ t := div_nonneg (abs_nonneg θ) (by positivity)
  have hcos_ge : 0 ≤ 1 - Real.cos |θ| := by linarith [Real.cos_le_one |θ|]
  by_cases hlow : t ^ 2 ≤ α
  · have hq_nn : 0 ≤ (t ^ 2 - α) * (t ^ 2 - β) :=
      mul_nonneg_of_nonpos_of_nonpos (by linarith) (by dsimp only [α, β] at hlow ⊢; linarith)
    nlinarith
  · push Not at hlow
    by_cases hhi : β ≤ t ^ 2
    · have hq_nn : 0 ≤ (t ^ 2 - α) * (t ^ 2 - β) :=
        mul_nonneg (by dsimp only [α, β] at hhi ⊢; linarith) (by linarith)
      nlinarith
    · push Not at hhi
      have ht_gt_low : 1 + ε / 3 < t := by
        have hsq : (1 + ε / 3) ^ 2 < t ^ 2 := by
          dsimp only [α] at hlow
          nlinarith
        nlinarith
      have ht_lt_hi : t < 2 - ε / 4 := by
        have hsq : t ^ 2 < (2 - ε / 4) ^ 2 := by
          dsimp only [β] at hhi
          nlinarith
        nlinarith
      have harg_eq : |θ| = 2 * (Real.pi * t) := by
        dsimp only [t]
        field_simp [ne_of_gt hpi]
      have hhalf_id : 1 - Real.cos |θ| = 2 * Real.sin (Real.pi * t) ^ 2 := by
        rw [harg_eq, Real.cos_two_mul]
        have hcs := Real.cos_sq_add_sin_sq (Real.pi * t)
        linarith
      rw [hhalf_id]
      let φ : ℝ := Real.pi * (t - 1)
      have hsin_shift : Real.sin (Real.pi * t) = -Real.sin φ := by
        have h1 : Real.pi * t = φ + Real.pi := by dsimp only [φ]; ring
        rw [h1, Real.sin_add_pi]
      have hsin_sq_eq : Real.sin (Real.pi * t) ^ 2 = Real.sin φ ^ 2 := by
        rw [hsin_shift]; ring
      rw [hsin_sq_eq]
      have hsin_ge : ε / 2 ≤ Real.sin φ := by
        by_cases hmid : φ ≤ Real.pi / 2
        · have hj := Real.mul_le_sin (by dsimp only [φ]; nlinarith) hmid
          have hval : 2 / Real.pi * φ = 2 * (t - 1) := by
            dsimp only [φ]; field_simp [ne_of_gt hpi]
          linarith
        · push Not at hmid
          have hsym : Real.sin φ = Real.sin (Real.pi - φ) := (Real.sin_pi_sub φ).symm
          have harg1 : 0 ≤ Real.pi - φ := by dsimp only [φ]; nlinarith
          have harg2 : Real.pi - φ ≤ Real.pi / 2 := by linarith
          have hj := Real.mul_le_sin harg1 harg2
          have hval : 2 / Real.pi * (Real.pi - φ) = 2 * (2 - t) := by
            dsimp only [φ]; field_simp [ne_of_gt hpi]; ring
          rw [hsym]
          linarith
      have hsin_sq_ge : (ε / 2) ^ 2 ≤ Real.sin φ ^ 2 :=
        pow_le_pow_left₀ (by positivity) hsin_ge 2
      have hq_bound : -((t ^ 2 - α) * (t ^ 2 - β)) ≤ 9 := by
        have h1 : 0 ≤ t ^ 2 - α := by linarith
        have h2 : t ^ 2 - α ≤ 3 := by dsimp only [α, β] at hlow hhi ⊢; linarith
        have h3 : 0 ≤ β - t ^ 2 := by linarith
        have h4 : β - t ^ 2 ≤ 3 := by dsimp only [α, β] at hlow hhi ⊢; linarith
        have hprod : (t ^ 2 - α) * (β - t ^ 2) ≤ 3 * 3 := mul_le_mul h2 h4 h3 (by norm_num)
        linarith
      have hmul_le : -(c * ((t ^ 2 - α) * (t ^ 2 - β))) ≤ c * 9 := by
        have := mul_le_mul_of_nonneg_left hq_bound (le_of_lt hc_pos)
        linarith
      dsimp only [c] at hmul_le ⊢
      linarith

private lemma one_add_cos_shifted_chord_lower (ε : ℝ) (hε0 : 0 < ε) (hε1 : ε ≤ 1 / 2) :
    let α : ℝ := 1 + ε
    let β : ℝ := 9 - ε
    let c : ℝ := ε ^ 2 / 1152
    0 < c ∧
    ∀ θ : ℝ, -(c * (((θ / Real.pi) ^ 2 - α) * ((θ / Real.pi) ^ 2 - β))) ≤
      1 + Real.cos θ := by
  intro α β c
  have hpi : 0 < Real.pi := Real.pi_pos
  have hc_pos : 0 < c := by dsimp only [c]; positivity
  refine ⟨hc_pos, fun θ => ?_⟩
  have heven : 1 + Real.cos θ = 1 + Real.cos |θ| := by rw [Real.cos_abs]
  have hsq_abs : (θ / Real.pi) ^ 2 = (|θ| / Real.pi) ^ 2 := by
    rw [div_pow, div_pow, sq_abs]
  rw [heven, hsq_abs]
  set t : ℝ := |θ| / Real.pi
  have ht_nn : 0 ≤ t := div_nonneg (abs_nonneg θ) (le_of_lt hpi)
  have hcos_ge : 0 ≤ 1 + Real.cos |θ| := by linarith [Real.neg_one_le_cos |θ|]
  by_cases hlow : t ^ 2 ≤ α
  · have hq_nn : 0 ≤ (t ^ 2 - α) * (t ^ 2 - β) :=
      mul_nonneg_of_nonpos_of_nonpos (by linarith) (by dsimp only [α, β] at hlow ⊢; linarith)
    nlinarith
  · push Not at hlow
    by_cases hhi : β ≤ t ^ 2
    · have hq_nn : 0 ≤ (t ^ 2 - α) * (t ^ 2 - β) :=
        mul_nonneg (by dsimp only [α, β] at hhi ⊢; linarith) (by linarith)
      nlinarith
    · push Not at hhi
      have ht_gt_low : 1 + ε / 3 < t := by
        have hsq : (1 + ε / 3) ^ 2 < t ^ 2 := by
          dsimp only [α] at hlow
          nlinarith
        nlinarith
      have ht_lt_hi : t < 3 - ε / 6 := by
        have hsq : t ^ 2 < (3 - ε / 6) ^ 2 := by
          dsimp only [β] at hhi
          nlinarith
        nlinarith
      have harg_eq : |θ| = 2 * (Real.pi * t / 2) := by
        dsimp only [t]
        field_simp [ne_of_gt hpi]
      have hhalf_id : 1 + Real.cos |θ| = 2 * Real.cos (Real.pi * t / 2) ^ 2 := by
        rw [harg_eq, Real.cos_two_mul]
        linarith
      rw [hhalf_id]
      let φ : ℝ := Real.pi * (t - 1) / 2
      have hcos_shift : Real.cos (Real.pi * t / 2) = -Real.sin φ := by
        have h1 : Real.pi * t / 2 = φ + Real.pi / 2 := by dsimp only [φ]; ring
        rw [h1, Real.cos_add_pi_div_two]
      have hcos_sq_eq : Real.cos (Real.pi * t / 2) ^ 2 = Real.sin φ ^ 2 := by
        rw [hcos_shift]; ring
      rw [hcos_sq_eq]
      have hsin_ge : ε / 6 ≤ Real.sin φ := by
        by_cases hmid : φ ≤ Real.pi / 2
        · have hj := Real.mul_le_sin (by dsimp only [φ]; nlinarith) hmid
          have hval : 2 / Real.pi * φ = t - 1 := by
            dsimp only [φ]; field_simp [ne_of_gt hpi]
          linarith
        · push Not at hmid
          have hsym : Real.sin φ = Real.sin (Real.pi - φ) := (Real.sin_pi_sub φ).symm
          have harg1 : 0 ≤ Real.pi - φ := by dsimp only [φ]; nlinarith
          have harg2 : Real.pi - φ ≤ Real.pi / 2 := by linarith
          have hj := Real.mul_le_sin harg1 harg2
          have hval : 2 / Real.pi * (Real.pi - φ) = 3 - t := by
            dsimp only [φ]; field_simp [ne_of_gt hpi]; ring
          rw [hsym]
          linarith
      have hsin_sq_ge : (ε / 6) ^ 2 ≤ Real.sin φ ^ 2 :=
        pow_le_pow_left₀ (by positivity) hsin_ge 2
      have hq_bound : -((t ^ 2 - α) * (t ^ 2 - β)) ≤ 64 := by
        have h1 : 0 ≤ t ^ 2 - α := by linarith
        have h2 : t ^ 2 - α ≤ 8 := by dsimp only [α, β] at hlow hhi ⊢; linarith
        have h3 : 0 ≤ β - t ^ 2 := by linarith
        have h4 : β - t ^ 2 ≤ 8 := by dsimp only [α, β] at hlow hhi ⊢; linarith
        have hprod : (t ^ 2 - α) * (β - t ^ 2) ≤ 8 * 8 := mul_le_mul h2 h4 h3 (by norm_num)
        linarith
      have hmul_le : -(c * ((t ^ 2 - α) * (t ^ 2 - β))) ≤ c * 64 := by
        have := mul_le_mul_of_nonneg_left hq_bound (le_of_lt hc_pos)
        linarith
      dsimp only [c] at hmul_le ⊢
      linarith

private lemma k2_l1_revival_plus_one (mom0 mom2 mom4 : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hm4 : 0 < mom4)
    (hκ : mom2 ^ 2 < mom0 * mom4) (hlt25 : mom0 * mom4 / mom2 ^ 2 < 25 / 16) :
    ∃ τ δ, 2 * Real.pi / Real.sqrt (mom4 / mom2) < τ ∧ 0 < δ ∧
      ∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
        δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => (1 : ℝ)) := by
  let κ : ℝ := mom0 * mom4 / mom2 ^ 2
  let τPlus : ℝ := 2 * Real.pi / Real.sqrt (mom4 / mom2)
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]
    rw [one_lt_div (sq_pos_of_pos hm2)]
    exact hκ
  have hκ_pos : 0 < κ := by linarith
  have hτPlus_pos : 0 < τPlus := div_pos (by positivity) (Real.sqrt_pos.mpr (div_pos hm4 hm2))
  let xStar : ℝ := 5 / (2 * κ)
  have hxStar_pos : 0 < xStar := by dsimp only [xStar]; positivity
  let τ : ℝ := 2 * Real.pi * Real.sqrt (xStar * mom0 / mom2)
  have hτ_pos : 0 < τ := by dsimp only [τ]; positivity
  have hτ_gt_plus : τPlus < τ := by
    have hsq : τPlus ^ 2 < τ ^ 2 := by
      dsimp only [τPlus, τ, xStar]
      rw [div_pow, mul_pow (2 * Real.pi) (Real.sqrt _),
          Real.sq_sqrt (le_of_lt (div_pos hm4 hm2)),
          Real.sq_sqrt (by positivity)]
      have h1 : (2 * Real.pi) ^ 2 / (mom4 / mom2) = (2 * Real.pi) ^ 2 * (mom2 / mom4) := by
        field_simp [ne_of_gt hm2, ne_of_gt hm4]
      have h2 : (2 * Real.pi) ^ 2 * (5 / (2 * κ) * mom0 / mom2) =
          (2 * Real.pi) ^ 2 * (5 / 2 * (mom2 / mom4)) := by
        dsimp only [κ]; field_simp [ne_of_gt hm0, ne_of_gt hm2, ne_of_gt hm4]
      rw [h1, h2]
      have : 0 < (2 * Real.pi) ^ 2 * (mom2 / mom4) := by positivity
      nlinarith
    nlinarith
  let ε : ℝ := min (1 / 2) ((25 - 16 * κ) / (24 * κ))
  have hε0 : 0 < ε := lt_min (by norm_num) (div_pos (by dsimp only [κ]; linarith) (by positivity))
  have hε1 : ε ≤ 1 / 2 := min_le_left _ _
  have hε_gap : ε ≤ (25 - 16 * κ) / (24 * κ) := min_le_right _ _
  obtain ⟨hc_pos, hlb⟩ := one_sub_cos_shifted_chord_lower ε hε0 hε1
  set c : ℝ := ε ^ 2 / 18
  set α : ℝ := 1 + ε
  set β : ℝ := 4 - ε
  let δ : ℝ := 2 * c * mom0 * ((25 - 16 * κ) / (8 * κ))
  have hδ_pos : 0 < δ := by
    dsimp only [δ]
    have hnum : 0 < (25 - 16 * κ) / (8 * κ) := div_pos (by dsimp only [κ]; linarith) (by positivity)
    positivity
  refine ⟨τ, δ, hτ_gt_plus, hδ_pos, ?_⟩
  intro r w ω hw hm0_eq hm2_eq hm4_eq
  let Ω : ℝ := 2 * Real.pi / τ
  have hΩ_pos : 0 < Ω := div_pos (by positivity) hτ_pos
  have hΩ_ne : Ω ≠ 0 := ne_of_gt hΩ_pos
  have hΩsq : mom2 / (mom0 * Ω ^ 2) = xStar := by
    dsimp only [Ω, τ]
    rw [div_pow, mul_pow (2 * Real.pi) (Real.sqrt _), Real.sq_sqrt (by positivity)]
    field_simp [ne_of_gt hm0, ne_of_gt hm2, ne_of_gt Real.pi_pos, ne_of_gt hxStar_pos]
  have hpred_eq : predErrorSq w ω τ (fun _ : Fin 1 => (1 : ℝ)) =
      2 * ∑ j : Fin r, w j * (1 - Real.cos (ω j * τ)) := by
    rw [predErrorSq_one_expand, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => by ring
  have hpt_sum :
      -(c * ∑ j : Fin r, w j * (((ω j / Ω) ^ 2 - α) * ((ω j / Ω) ^ 2 - β))) ≤
      ∑ j : Fin r, w j * (1 - Real.cos (ω j * τ)) := by
    have hrew :
        -(c * ∑ j : Fin r, w j * (((ω j / Ω) ^ 2 - α) * ((ω j / Ω) ^ 2 - β))) =
        ∑ j : Fin r, w j * -(c * (((ω j * τ / (2 * Real.pi)) ^ 2 - α) *
          ((ω j * τ / (2 * Real.pi)) ^ 2 - β))) := by
      rw [Finset.mul_sum, ← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      have hrat : ω j / Ω = ω j * τ / (2 * Real.pi) := by
        dsimp only [Ω]; field_simp [ne_of_gt hτ_pos, ne_of_gt Real.pi_pos]
      rw [hrat]; ring
    rw [hrew]
    exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hlb (ω j * τ)) (hw j)
  have hsum_eval :
      ∑ j : Fin r, w j * (((ω j / Ω) ^ 2 - α) * ((ω j / Ω) ^ 2 - β)) =
      mom0 * (κ * xStar ^ 2 - 5 * xStar + α * β) := by
    have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
    have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
    have hsum4 : ∑ j : Fin r, w j * (ω j) ^ 4 = mom4 := by simpa [evenMoment] using hm4_eq
    have hαβ_sum : α + β = 5 := by dsimp only [α, β]; ring
    calc
      ∑ j : Fin r, w j * (((ω j / Ω) ^ 2 - α) * ((ω j / Ω) ^ 2 - β))
          = ∑ j : Fin r, ((1 / Ω ^ 4) * (w j * (ω j) ^ 4) -
                          (5 / Ω ^ 2) * (w j * (ω j) ^ 2) + (α * β) * w j) := by
              refine Finset.sum_congr rfl fun j _ => ?_
              have : (ω j / Ω) ^ 2 * (ω j / Ω) ^ 2 - (α + β) * (ω j / Ω) ^ 2 + α * β =
                  ((ω j / Ω) ^ 2 - α) * ((ω j / Ω) ^ 2 - β) := by ring
              rw [← this, hαβ_sum]
              field_simp [hΩ_ne]
      _ = (1 / Ω ^ 4) * mom4 - (5 / Ω ^ 2) * mom2 + (α * β) * mom0 := by
            rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
                ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, hsum4, hsum2, hsum0]
      _ = mom0 * (κ * xStar ^ 2 - 5 * xStar + α * β) := by
            rw [← hΩsq]; dsimp only [κ]; field_simp [ne_of_gt hm0, ne_of_gt hm2, hΩ_ne]
  have hpoly_le : κ * xStar ^ 2 - 5 * xStar + α * β ≤ -((25 - 16 * κ) / (8 * κ)) := by
    have hid : κ * xStar ^ 2 - 5 * xStar + α * β =
        -((25 - 16 * κ) / (4 * κ)) + 3 * ε - ε ^ 2 := by
      dsimp only [xStar, α, β]; field_simp [ne_of_gt hκ_pos]; ring
    have h3id : 3 * ((25 - 16 * κ) / (24 * κ)) = (25 - 16 * κ) / (8 * κ) := by
      field_simp [ne_of_gt hκ_pos]; ring
    have h2id : (25 - 16 * κ) / (4 * κ) = 2 * ((25 - 16 * κ) / (8 * κ)) := by
      field_simp [ne_of_gt hκ_pos]; ring
    have h3ε : 3 * ε ≤ (25 - 16 * κ) / (8 * κ) := by linarith
    rw [hid, h2id]
    linarith [sq_nonneg ε]
  rw [hsum_eval] at hpt_sum
  have h1 : mom0 * ((25 - 16 * κ) / (8 * κ)) ≤
      -(mom0 * (κ * xStar ^ 2 - 5 * xStar + α * β)) := by
    have := mul_le_mul_of_nonneg_left hpoly_le (le_of_lt hm0)
    linarith
  have h2 : c * (mom0 * ((25 - 16 * κ) / (8 * κ))) ≤
      -(c * (mom0 * (κ * xStar ^ 2 - 5 * xStar + α * β))) := by
    have := mul_le_mul_of_nonneg_left h1 (le_of_lt hc_pos)
    linarith
  rw [hpred_eq]
  dsimp only [δ]
  linarith

private lemma k2_l1_revival_minus_one (mom0 mom2 mom4 : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hm4 : 0 < mom4)
    (hκ : mom2 ^ 2 < mom0 * mom4) (hlt259 : mom0 * mom4 / mom2 ^ 2 < 25 / 9) :
    ∃ τ δ, Real.pi / Real.sqrt (mom2 / mom0) < τ ∧ 0 < δ ∧
      ∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
        δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => (-1 : ℝ)) := by
  let κ : ℝ := mom0 * mom4 / mom2 ^ 2
  let τMinus : ℝ := Real.pi / Real.sqrt (mom2 / mom0)
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]
    rw [one_lt_div (sq_pos_of_pos hm2)]
    exact hκ
  have hκ_pos : 0 < κ := by linarith
  have hτMinus_pos : 0 < τMinus := div_pos Real.pi_pos (Real.sqrt_pos.mpr (div_pos hm2 hm0))
  let zStar : ℝ := 5 / κ
  have hzStar_gt1 : 1 < zStar := by
    dsimp only [zStar]
    rw [one_lt_div hκ_pos]
    dsimp only [κ] at hlt259 ⊢; linarith
  let τ : ℝ := Real.pi * Real.sqrt (zStar * mom0 / mom2)
  have hτ_pos : 0 < τ := by dsimp only [τ]; positivity
  have hτ_gt_minus : τMinus < τ := by
    have hsq : τMinus ^ 2 < τ ^ 2 := by
      dsimp only [τMinus, τ]
      rw [div_pow, mul_pow, Real.sq_sqrt (le_of_lt (div_pos hm2 hm0)),
          Real.sq_sqrt (by positivity)]
      have h1 : Real.pi ^ 2 / (mom2 / mom0) = Real.pi ^ 2 * (mom0 / mom2) := by
        field_simp [ne_of_gt hm0, ne_of_gt hm2]
      have h2 : Real.pi ^ 2 * (zStar * mom0 / mom2) = zStar * (Real.pi ^ 2 * (mom0 / mom2)) := by
        ring
      rw [h1, h2]
      have : 0 < Real.pi ^ 2 * (mom0 / mom2) := by positivity
      nlinarith
    nlinarith
  let ε : ℝ := min (1 / 2) ((25 - 9 * κ) / (16 * κ))
  have hε0 : 0 < ε := lt_min (by norm_num) (div_pos (by dsimp only [κ]; linarith) (by positivity))
  have hε1 : ε ≤ 1 / 2 := min_le_left _ _
  have hε_gap : ε ≤ (25 - 9 * κ) / (16 * κ) := min_le_right _ _
  obtain ⟨hc_pos, hlb⟩ := one_add_cos_shifted_chord_lower ε hε0 hε1
  set c : ℝ := ε ^ 2 / 1152
  set α : ℝ := 1 + ε
  set β : ℝ := 9 - ε
  let δ : ℝ := 2 * c * mom0 * ((25 - 9 * κ) / (2 * κ))
  have hδ_pos : 0 < δ := by
    dsimp only [δ]
    have hnum : 0 < (25 - 9 * κ) / (2 * κ) := div_pos (by dsimp only [κ]; linarith) (by positivity)
    positivity
  refine ⟨τ, δ, hτ_gt_minus, hδ_pos, ?_⟩
  intro r w ω hw hm0_eq hm2_eq hm4_eq
  let Ωm : ℝ := Real.pi / τ
  have hΩ_pos : 0 < Ωm := div_pos Real.pi_pos hτ_pos
  have hΩ_ne : Ωm ≠ 0 := ne_of_gt hΩ_pos
  have hΩsq : mom2 / (mom0 * Ωm ^ 2) = zStar := by
    dsimp only [Ωm, τ]
    rw [div_pow, mul_pow, Real.sq_sqrt (by positivity)]
    field_simp [ne_of_gt hm0, ne_of_gt hm2, ne_of_gt Real.pi_pos, (by linarith : zStar ≠ 0)]
  have hpred_eq : predErrorSq w ω τ (fun _ : Fin 1 => (-1 : ℝ)) =
      2 * ∑ j : Fin r, w j * (1 + Real.cos (ω j * τ)) := by
    rw [predErrorSq_one_expand, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => by ring
  have hpt_sum :
      -(c * ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β))) ≤
      ∑ j : Fin r, w j * (1 + Real.cos (ω j * τ)) := by
    have hrew :
        -(c * ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β))) =
        ∑ j : Fin r, w j * -(c * (((ω j * τ / Real.pi) ^ 2 - α) *
          ((ω j * τ / Real.pi) ^ 2 - β))) := by
      rw [Finset.mul_sum, ← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      have hrat : ω j / Ωm = ω j * τ / Real.pi := by
        dsimp only [Ωm]; field_simp [ne_of_gt hτ_pos, ne_of_gt Real.pi_pos]
      rw [hrat]; ring
    rw [hrew]
    exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hlb (ω j * τ)) (hw j)
  have hsum_eval :
      ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β)) =
      mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β) := by
    have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
    have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
    have hsum4 : ∑ j : Fin r, w j * (ω j) ^ 4 = mom4 := by simpa [evenMoment] using hm4_eq
    have hαβ_sum : α + β = 10 := by dsimp only [α, β]; ring
    calc
      ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β))
          = ∑ j : Fin r, ((1 / Ωm ^ 4) * (w j * (ω j) ^ 4) -
                          (10 / Ωm ^ 2) * (w j * (ω j) ^ 2) + (α * β) * w j) := by
              refine Finset.sum_congr rfl fun j _ => ?_
              have : (ω j / Ωm) ^ 2 * (ω j / Ωm) ^ 2 - (α + β) * (ω j / Ωm) ^ 2 + α * β =
                  ((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β) := by ring
              rw [← this, hαβ_sum]
              field_simp [hΩ_ne]
      _ = (1 / Ωm ^ 4) * mom4 - (10 / Ωm ^ 2) * mom2 + (α * β) * mom0 := by
            rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
                ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, hsum4, hsum2, hsum0]
      _ = mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β) := by
            rw [← hΩsq]; dsimp only [κ]; field_simp [ne_of_gt hm0, ne_of_gt hm2, hΩ_ne]
  have hpoly_le : κ * zStar ^ 2 - 10 * zStar + α * β ≤ -((25 - 9 * κ) / (2 * κ)) := by
    have hid : κ * zStar ^ 2 - 10 * zStar + α * β =
        -((25 - 9 * κ) / κ) + 8 * ε - ε ^ 2 := by
      dsimp only [zStar, α, β]; field_simp [ne_of_gt hκ_pos]; ring
    have h8id : 8 * ((25 - 9 * κ) / (16 * κ)) = (25 - 9 * κ) / (2 * κ) := by
      field_simp [ne_of_gt hκ_pos]; ring
    have h2id : (25 - 9 * κ) / κ = 2 * ((25 - 9 * κ) / (2 * κ)) := by
      field_simp [ne_of_gt hκ_pos]
    have h8ε : 8 * ε ≤ (25 - 9 * κ) / (2 * κ) := by linarith
    rw [hid, h2id]
    linarith [sq_nonneg ε]
  rw [hsum_eval] at hpt_sum
  have h1 : mom0 * ((25 - 9 * κ) / (2 * κ)) ≤
      -(mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β)) := by
    have := mul_le_mul_of_nonneg_left hpoly_le (le_of_lt hm0)
    linarith
  have h2 : c * (mom0 * ((25 - 9 * κ) / (2 * κ))) ≤
      -(c * (mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β))) := by
    have := mul_le_mul_of_nonneg_left h1 (le_of_lt hc_pos)
    linarith
  rw [hpred_eq]
  dsimp only [δ]
  linarith

private lemma k2_l1_revival_unconstrained (mom0 mom2 mom4 : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hm4 : 0 < mom4)
    (hκ : mom2 ^ 2 < mom0 * mom4) (hlt83 : mom0 * mom4 / mom2 ^ 2 < 8 / 3) :
    ∃ τ δ, aliasingHorizonK2 mom0 mom2 mom4 < τ ∧ 0 < δ ∧
      ∀ (r : ℕ) (w ω : Fin r → ℝ) (a : ℝ), (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
        δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => a) := by
  let κ : ℝ := mom0 * mom4 / mom2 ^ 2
  let τPlus : ℝ := 2 * Real.pi / Real.sqrt (mom4 / mom2)
  let τMinus : ℝ := Real.pi / Real.sqrt (mom2 / mom0)
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]
    rw [one_lt_div (sq_pos_of_pos hm2)]
    exact hκ
  have hκ_pos : 0 < κ := by linarith
  have hκ_lt83 : κ < 8 / 3 := hlt83
  have hτPlus_pos : 0 < τPlus := div_pos (by positivity) (Real.sqrt_pos.mpr (div_pos hm4 hm2))
  have hτMinus_pos : 0 < τMinus := div_pos Real.pi_pos (Real.sqrt_pos.mpr (div_pos hm2 hm0))
  let zStar : ℝ := (72 + 3 * κ) / (20 * κ)
  have hzStar_gt1 : 1 < zStar := by
    dsimp only [zStar]
    rw [one_lt_div (by positivity)]
    linarith
  have hzStar_lt_4k : zStar < 4 / κ := by
    dsimp only [zStar]
    rw [div_lt_div_iff₀ (by positivity) hκ_pos]
    nlinarith
  have hτMinus_le_plus : τMinus < τPlus := by
    have hsq : τMinus ^ 2 < τPlus ^ 2 := by
      dsimp only [τMinus, τPlus]
      rw [div_pow, div_pow, Real.sq_sqrt (le_of_lt (div_pos hm2 hm0)),
          Real.sq_sqrt (le_of_lt (div_pos hm4 hm2))]
      have hκ_lt4 : κ < 4 := by linarith
      dsimp only [κ] at hκ_lt4
      have h1 : mom0 * mom4 < 4 * mom2 ^ 2 := (div_lt_iff₀ (sq_pos_of_pos hm2)).mp hκ_lt4
      rw [div_lt_div_iff₀ (div_pos hm2 hm0) (div_pos hm4 hm2)]
      have hL : Real.pi ^ 2 * (mom4 / mom2) = Real.pi ^ 2 * (mom0 * mom4) / (mom0 * mom2) := by
        field_simp [ne_of_gt hm0, ne_of_gt hm2]
      have hR : (2 * Real.pi) ^ 2 * (mom2 / mom0) = Real.pi ^ 2 * (4 * mom2 ^ 2) / (mom0 * mom2) := by
        field_simp [ne_of_gt hm0, ne_of_gt hm2]; ring
      rw [hL, hR]
      exact div_lt_div_of_pos_right (mul_lt_mul_of_pos_left h1 (sq_pos_of_pos Real.pi_pos))
        (mul_pos hm0 hm2)
    nlinarith
  let τ : ℝ := Real.pi * Real.sqrt (zStar * mom0 / mom2)
  have hτ_pos : 0 < τ := by dsimp only [τ]; positivity
  have hτ_gt_horiz : aliasingHorizonK2 mom0 mom2 mom4 < τ := by
    have hhoriz : aliasingHorizonK2 mom0 mom2 mom4 = τMinus :=
      min_eq_right (le_of_lt hτMinus_le_plus)
    rw [hhoriz]
    have hsq : τMinus ^ 2 < τ ^ 2 := by
      dsimp only [τMinus, τ]
      rw [div_pow, mul_pow, Real.sq_sqrt (le_of_lt (div_pos hm2 hm0)),
          Real.sq_sqrt (by positivity)]
      have h1 : Real.pi ^ 2 / (mom2 / mom0) = Real.pi ^ 2 * (mom0 / mom2) := by
        field_simp [ne_of_gt hm0, ne_of_gt hm2]
      have h2 : Real.pi ^ 2 * (zStar * mom0 / mom2) = zStar * (Real.pi ^ 2 * (mom0 / mom2)) := by
        ring
      rw [h1, h2]
      have : 0 < Real.pi ^ 2 * (mom0 / mom2) := by positivity
      nlinarith
    nlinarith
  -- Part (i): τ < τPlus yields uniform lower bound mom0 - C ≥ δ₀ > 0 via one_sub_cos_quadratic_lower
  have hτ_lt_plus : τ < τPlus := by
    have hsq : τ ^ 2 < τPlus ^ 2 := by
      dsimp only [τ, τPlus]
      rw [mul_pow, div_pow, Real.sq_sqrt (by positivity),
          Real.sq_sqrt (le_of_lt (div_pos hm4 hm2))]
      have h1 : Real.pi ^ 2 * (zStar * mom0 / mom2) =
          (zStar * κ / 4) * ((2 * Real.pi) ^ 2 / (mom4 / mom2)) := by
        dsimp only [κ]; field_simp [ne_of_gt hm0, ne_of_gt hm2, ne_of_gt hm4]; ring
      have hzk : zStar * κ / 4 < 1 := by
        have : κ * zStar < 4 := (lt_div_iff₀' hκ_pos).mp hzStar_lt_4k
        linarith
      have hpos_r : 0 < (2 * Real.pi) ^ 2 / (mom4 / mom2) := by positivity
      rw [h1]
      nlinarith
    nlinarith
  have hs42_pos : 0 < Real.sqrt (mom4 / mom2) := Real.sqrt_pos.mpr (div_pos hm4 hm2)
  have hτ_s42_lt : τ * Real.sqrt (mom4 / mom2) < 2 * Real.pi :=
    (lt_div_iff₀ hs42_pos).mp hτ_lt_plus
  let θ₀ : ℝ := (τ * Real.sqrt (mom4 / mom2) + 2 * Real.pi) / 2
  have hθ0_pos : 0 < θ₀ := by dsimp only [θ₀]; positivity
  have hθ0_lt : θ₀ < 2 * Real.pi := by dsimp only [θ₀]; linarith
  have hθ0_gt : τ * Real.sqrt (mom4 / mom2) < θ₀ := by dsimp only [θ₀]; linarith
  obtain ⟨hc0_pos, hlb0⟩ := one_sub_cos_quadratic_lower θ₀ hθ0_pos hθ0_lt
  set c₀ := min (2 / (Real.pi ^ 2 * θ₀ ^ 2))
                (2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4))
  have hgap0 : 0 < θ₀ ^ 2 * mom2 - τ ^ 2 * mom4 := by
    have hsq : (τ * Real.sqrt (mom4 / mom2)) ^ 2 < θ₀ ^ 2 :=
      sq_lt_sq' (by linarith [mul_pos hτ_pos hs42_pos]) hθ0_gt
    rw [mul_pow, Real.sq_sqrt (le_of_lt (div_pos hm4 hm2))] at hsq
    have := mul_lt_mul_of_pos_right hsq hm2
    have hcancel : τ ^ 2 * (mom4 / mom2) * mom2 = τ ^ 2 * mom4 := by
      field_simp [ne_of_gt hm2]
    linarith
  let δ₀ : ℝ := c₀ * τ ^ 2 * (θ₀ ^ 2 * mom2 - τ ^ 2 * mom4)
  have hδ0_pos : 0 < δ₀ := by dsimp only [δ₀]; positivity
  -- Part (ii): Shifted odd-lattice chord yields uniform lower bound mom0 + C ≥ δ₁ > 0
  let gap : ℝ := (8 - 3 * κ) * (3 * κ + 1152) / (400 * κ)
  have hgap_pos : 0 < gap := by
    dsimp only [gap]
    exact div_pos (mul_pos (by linarith) (by linarith)) (by positivity)
  let ε : ℝ := min (1 / 2) (gap / 16)
  have hε0 : 0 < ε := lt_min (by norm_num) (by linarith)
  have hε1 : ε ≤ 1 / 2 := min_le_left _ _
  have hε_gap : ε ≤ gap / 16 := min_le_right _ _
  obtain ⟨hc1_pos, hlb1⟩ := one_add_cos_shifted_chord_lower ε hε0 hε1
  set c₁ : ℝ := ε ^ 2 / 1152
  set α : ℝ := 1 + ε
  set β : ℝ := 9 - ε
  let δ₁ : ℝ := c₁ * mom0 * (gap / 2)
  have hδ1_pos : 0 < δ₁ := by dsimp only [δ₁]; positivity
  refine ⟨τ, δ₀ * δ₁ / mom0, hτ_gt_horiz, by positivity, ?_⟩
  intro r w ω a hw hm0_eq hm2_eq hm4_eq
  let C : ℝ := ∑ j : Fin r, w j * Real.cos (ω j * τ)
  have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
  have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
  have hsum4 : ∑ j : Fin r, w j * (ω j) ^ 4 = mom4 := by simpa [evenMoment] using hm4_eq
  have herr_id : predErrorSq w ω τ (fun _ : Fin 1 => a) = mom0 * (1 + a ^ 2) - 2 * a * C := by
    rw [predErrorSq_one_expand]
    calc
      ∑ j : Fin r, w j * (1 - 2 * a * Real.cos (ω j * τ) + a ^ 2)
          = ∑ j : Fin r, (w j * (1 + a ^ 2) - (2 * a) * (w j * Real.cos (ω j * τ))) := by
              refine Finset.sum_congr rfl fun j _ => by ring
      _ = (∑ j : Fin r, w j) * (1 + a ^ 2) - 2 * a * C := by
            rw [Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum]
      _ = mom0 * (1 + a ^ 2) - 2 * a * C := by rw [hsum0]
  have herr_ge : (mom0 - C) * (mom0 + C) / mom0 ≤ predErrorSq w ω τ (fun _ : Fin 1 => a) := by
    rw [herr_id]
    have hcomp :
        mom0 * (1 + a ^ 2) - 2 * a * C - (mom0 - C) * (mom0 + C) / mom0 =
        mom0 * (a - C / mom0) ^ 2 := by
      field_simp [ne_of_gt hm0]; ring
    have hsq_nn : 0 ≤ mom0 * (a - C / mom0) ^ 2 := by positivity
    linarith
  have hsub_ge : δ₀ ≤ mom0 - C := by
    have hdiff_sum : mom0 - C = ∑ j : Fin r, w j * (1 - Real.cos (ω j * τ)) := by
      rw [← hsum0]; dsimp only [C]; rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun j _ => by ring
    rw [hdiff_sum]
    have hpt :
        ∑ j : Fin r, w j * (c₀ * (ω j * τ) ^ 2 * (θ₀ ^ 2 - (ω j * τ) ^ 2)) ≤
        ∑ j : Fin r, w j * (1 - Real.cos (ω j * τ)) :=
      Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hlb0 (ω j * τ)) (hw j)
    have hval :
        ∑ j : Fin r, w j * (c₀ * (ω j * τ) ^ 2 * (θ₀ ^ 2 - (ω j * τ) ^ 2)) = δ₀ := by
      calc
        ∑ j : Fin r, w j * (c₀ * (ω j * τ) ^ 2 * (θ₀ ^ 2 - (ω j * τ) ^ 2))
            = ∑ j : Fin r, ((c₀ * τ ^ 2 * θ₀ ^ 2) * (w j * (ω j) ^ 2) -
                            (c₀ * τ ^ 4) * (w j * (ω j) ^ 4)) := by
                refine Finset.sum_congr rfl fun j _ => by ring
        _ = (c₀ * τ ^ 2 * θ₀ ^ 2) * mom2 - (c₀ * τ ^ 4) * mom4 := by
              rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hsum2, hsum4]
        _ = δ₀ := by dsimp only [δ₀]; ring
    linarith
  have hadd_ge : δ₁ ≤ mom0 + C := by
    let Ωm : ℝ := Real.pi / τ
    have hΩ_pos : 0 < Ωm := div_pos Real.pi_pos hτ_pos
    have hΩ_ne : Ωm ≠ 0 := ne_of_gt hΩ_pos
    have hΩsq : mom2 / (mom0 * Ωm ^ 2) = zStar := by
      dsimp only [Ωm, τ]
      rw [div_pow, mul_pow, Real.sq_sqrt (by positivity)]
      field_simp [ne_of_gt hm0, ne_of_gt hm2, ne_of_gt Real.pi_pos, (by linarith : zStar ≠ 0)]
    have hadd_sum : mom0 + C = ∑ j : Fin r, w j * (1 + Real.cos (ω j * τ)) := by
      rw [← hsum0]; dsimp only [C]; rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => by ring
    rw [hadd_sum]
    have hpt_sum :
        -(c₁ * ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β))) ≤
        ∑ j : Fin r, w j * (1 + Real.cos (ω j * τ)) := by
      have hrew :
          -(c₁ * ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β))) =
          ∑ j : Fin r, w j * -(c₁ * (((ω j * τ / Real.pi) ^ 2 - α) *
            ((ω j * τ / Real.pi) ^ 2 - β))) := by
        rw [Finset.mul_sum, ← Finset.sum_neg_distrib]
        refine Finset.sum_congr rfl fun j _ => ?_
        have hrat : ω j / Ωm = ω j * τ / Real.pi := by
          dsimp only [Ωm]; field_simp [ne_of_gt hτ_pos, ne_of_gt Real.pi_pos]
        rw [hrat]; ring
      rw [hrew]
      exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hlb1 (ω j * τ)) (hw j)
    have hsum_eval :
        ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β)) =
        mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β) := by
      have hαβ_sum : α + β = 10 := by dsimp only [α, β]; ring
      calc
        ∑ j : Fin r, w j * (((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β))
            = ∑ j : Fin r, ((1 / Ωm ^ 4) * (w j * (ω j) ^ 4) -
                            (10 / Ωm ^ 2) * (w j * (ω j) ^ 2) + (α * β) * w j) := by
                refine Finset.sum_congr rfl fun j _ => ?_
                have : (ω j / Ωm) ^ 2 * (ω j / Ωm) ^ 2 - (α + β) * (ω j / Ωm) ^ 2 + α * β =
                    ((ω j / Ωm) ^ 2 - α) * ((ω j / Ωm) ^ 2 - β) := by ring
                rw [← this, hαβ_sum]
                field_simp [hΩ_ne]
        _ = (1 / Ωm ^ 4) * mom4 - (10 / Ωm ^ 2) * mom2 + (α * β) * mom0 := by
              rw [Finset.sum_add_distrib, Finset.sum_sub_distrib,
                  ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, hsum4, hsum2, hsum0]
        _ = mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β) := by
              rw [← hΩsq]; dsimp only [κ]; field_simp [ne_of_gt hm0, ne_of_gt hm2, hΩ_ne]
    have hpoly_le : κ * zStar ^ 2 - 10 * zStar + α * β ≤ -(gap / 2) := by
      have hid : κ * zStar ^ 2 - 10 * zStar + α * β = -gap + 8 * ε - ε ^ 2 := by
        dsimp only [zStar, gap, α, β]; field_simp [ne_of_gt hκ_pos]; ring
      have h8ε : 8 * ε ≤ gap / 2 := by linarith
      rw [hid]
      linarith [sq_nonneg ε]
    rw [hsum_eval] at hpt_sum
    dsimp only [δ₁]
    have h1 : mom0 * (gap / 2) ≤ -(mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β)) := by
      have := mul_le_mul_of_nonneg_left hpoly_le (le_of_lt hm0)
      linarith
    have h2 : c₁ * (mom0 * (gap / 2)) ≤
        -(c₁ * (mom0 * (κ * zStar ^ 2 - 10 * zStar + α * β))) := by
      have := mul_le_mul_of_nonneg_left h1 (le_of_lt hc1_pos)
      linarith
    linarith
  have hprod_ge : δ₀ * δ₁ ≤ (mom0 - C) * (mom0 + C) :=
    mul_le_mul hsub_ge hadd_ge (le_of_lt hδ1_pos) (le_trans (le_of_lt hδ0_pos) hsub_ge)
  have hdiv_ge : δ₀ * δ₁ / mom0 ≤ (mom0 - C) * (mom0 + C) / mom0 :=
    div_le_div_of_nonneg_right hprod_ge (le_of_lt hm0)
  linarith

/-- Complete `K = 2, L = 1` revival taxonomy across all kurtosis regimes `κ = mom0 * mom4 / mom2²`:
    1. `a = +1` branch: zero-error attainment for all `τ ≥ 2π / √(mom4 / mom2)` when
       `κ ≥ 25 / 16`, and uniform strictly positive revival floor `δ > 0` (`inf σ₁² ≥ δ > 0`) at
       `x = 5 / (2κ)` when `1 < κ < 25 / 16`.
    2. `a = -1` branch: finite-measure zero-error attainment for all strict `τ > π / √(mom2 / mom0)`
       when `κ ≥ 25 / 9` (the exact boundary `τ = τ_minus` dichotomy — zero infimum vs no finite
       attainment under `κ > 1` — is formally certified in
       `k2_l1_odd_lattice_boundary_inf_zero_no_finite_attainment`), and
       uniform strictly positive revival floor `δ > 0` at `z = 5 / κ` when `1 < κ < 25 / 9`.
    3. Unconstrained `a ∈ ℝ`: zero-error attainment for all `τ > τ_crit(2)` when `κ ≥ 8 / 3`,
       and explicit revival proof at `z = (72 + 3κ) / (20κ)` (`τ > τ_crit(2)`) certifying a
       UNIFORM strictly positive prediction-error floor `δ > 0` (`inf_{μ, a} predErrorSq ≥ δ > 0`)
       across EVERY finite matching measure and EVERY `a ∈ ℝ` when `1 < κ < 8 / 3`. -/
theorem k2_l1_revival_taxonomy_complete (mom0 mom2 mom4 : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2) (hm4 : 0 < mom4)
    (hκ : mom2 ^ 2 < mom0 * mom4) :
    let κ : ℝ := mom0 * mom4 / mom2 ^ 2
    let τPlus : ℝ := 2 * Real.pi / Real.sqrt (mom4 / mom2)
    let τMinus : ℝ := Real.pi / Real.sqrt (mom2 / mom0)
    -- (1) a = +1 branch: threshold κ ≥ 25 / 16
    ((25 / 16 ≤ κ → ∀ τ, τPlus ≤ τ →
        ∃ (w ω : Fin 3 → ℝ), (∀ j, 0 ≤ w j) ∧
          evenMoment w ω 0 = mom0 ∧ evenMoment w ω 1 = mom2 ∧ evenMoment w ω 2 = mom4 ∧
          predErrorSq w ω τ (fun _ : Fin 1 => (1 : ℝ)) = 0) ∧
     (κ < 25 / 16 → ∃ τ δ, τPlus < τ ∧ 0 < δ ∧
        ∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
          evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
          δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => (1 : ℝ)))) ∧
    -- (2) a = -1 branch: threshold κ ≥ 25 / 9
    ((25 / 9 ≤ κ → ∀ τ, τMinus < τ →
        ∃ (w ω : Fin 3 → ℝ), (∀ j, 0 ≤ w j) ∧
          evenMoment w ω 0 = mom0 ∧ evenMoment w ω 1 = mom2 ∧ evenMoment w ω 2 = mom4 ∧
          predErrorSq w ω τ (fun _ : Fin 1 => (-1 : ℝ)) = 0) ∧
     (κ < 25 / 9 → ∃ τ δ, τMinus < τ ∧ 0 < δ ∧
        ∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
          evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
          δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => (-1 : ℝ)))) ∧
    -- (3) Unconstrained a ∈ ℝ: threshold κ ≥ 8 / 3 and uniform revival floor for 1 < κ < 8 / 3
    ((8 / 3 ≤ κ → ∀ τ, aliasingHorizonK2 mom0 mom2 mom4 < τ →
        ∃ (w ω : Fin 3 → ℝ) (a : ℝ), (∀ j, 0 ≤ w j) ∧
          evenMoment w ω 0 = mom0 ∧ evenMoment w ω 1 = mom2 ∧ evenMoment w ω 2 = mom4 ∧
          predErrorSq w ω τ (fun _ : Fin 1 => a) = 0) ∧
     (κ < 8 / 3 → ∃ τ δ, aliasingHorizonK2 mom0 mom2 mom4 < τ ∧ 0 < δ ∧
        ∀ (r : ℕ) (w ω : Fin r → ℝ) (a : ℝ), (∀ j, 0 ≤ w j) →
          evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
          δ ≤ predErrorSq w ω τ (fun _ : Fin 1 => a))) := by
  intro κ τPlus τMinus
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]
    rw [one_lt_div (sq_pos_of_pos hm2)]
    exact hκ
  have hκ_pos : 0 < κ := by linarith
  have hτPlus_pos : 0 < τPlus := div_pos (by positivity) (Real.sqrt_pos.mpr (div_pos hm4 hm2))
  have hτMinus_pos : 0 < τMinus := div_pos Real.pi_pos (Real.sqrt_pos.mpr (div_pos hm2 hm0))
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · -- (1a) a = +1 attainment for κ ≥ 25/16
    intro h25 τ hτ_ge
    exact a_plus_one_lattice_attain mom0 mom2 mom4 τ hm0 hm2 hκ (lt_of_lt_of_le hτPlus_pos hτ_ge)
      h25 hτ_ge
  · -- (1b) a = +1 uniform strict revival floor for 1 < κ < 25/16 at x = 5 / (2κ)
    intro hlt25
    exact k2_l1_revival_plus_one mom0 mom2 mom4 hm0 hm2 hm4 hκ hlt25
  · -- (2a) a = -1 attainment for κ ≥ 25/9
    intro h259 τ hτ_gt
    refine a_minus_one_lattice_attain mom0 mom2 mom4 τ hm0 hm2 hκ (lt_trans hτMinus_pos hτ_gt)
      hτ_gt ?_
    intro k _ _
    set z := mom2 / (mom0 * (Real.pi / τ) ^ 2)
    change 0 ≤ κ * z ^ 2 -
        (((2 * k + 1 : ℕ) : ℝ) ^ 2 + ((2 * k + 3 : ℕ) : ℝ) ^ 2) * z +
        ((2 * k + 1 : ℕ) : ℝ) ^ 2 * ((2 * k + 3 : ℕ) : ℝ) ^ 2
    let s : ℝ := ((2 * k + 1 : ℕ) : ℝ) * ((2 * k + 3 : ℕ) : ℝ)
    have hs_ge3 : 3 ≤ s := by
      dsimp only [s]
      have h1 : (1 : ℝ) ≤ ((2 * k + 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ 2 * k + 1)
      have h3 : (3 : ℝ) ≤ ((2 * k + 3 : ℕ) : ℝ) := by exact_mod_cast (by omega : 3 ≤ 2 * k + 3)
      nlinarith
    have hsum : ((2 * k + 1 : ℕ) : ℝ) ^ 2 + ((2 * k + 3 : ℕ) : ℝ) ^ 2 = 2 * s + 4 := by
      dsimp only [s]; push_cast; ring
    have hprod : ((2 * k + 1 : ℕ) : ℝ) ^ 2 * ((2 * k + 3 : ℕ) : ℝ) ^ 2 = s ^ 2 := by
      dsimp only [s]; push_cast; ring
    rw [hsum, hprod]
    have hdisc : (2 * s + 4) ^ 2 ≤ 4 * κ * s ^ 2 := by
      have hfac : 100 * s ^ 2 - 9 * (2 * s + 4) ^ 2 = 16 * (s - 3) * (4 * s + 3) := by ring
      have hpos : 0 ≤ 16 * (s - 3) * (4 * s + 3) := by nlinarith
      have h100 : 9 * (2 * s + 4) ^ 2 ≤ 100 * s ^ 2 := by linarith
      have h36 : 100 * s ^ 2 ≤ 36 * κ * s ^ 2 := by
        have : 0 ≤ (36 * κ - 100) * s ^ 2 := mul_nonneg (by linarith) (sq_nonneg s)
        linarith
      linarith
    have hcomp :
        4 * κ * (κ * z ^ 2 - (2 * s + 4) * z + s ^ 2) =
        (2 * κ * z - (2 * s + 4)) ^ 2 + (4 * κ * s ^ 2 - (2 * s + 4) ^ 2) := by ring
    have hprod_nn : 0 ≤ 4 * κ * (κ * z ^ 2 - (2 * s + 4) * z + s ^ 2) := by
      rw [hcomp]
      have h1 := sq_nonneg (2 * κ * z - (2 * s + 4))
      linarith
    exact nonneg_of_mul_nonneg_right hprod_nn (by linarith)
  · -- (2b) a = -1 uniform strict revival floor for 1 < κ < 25/9 at z = 5 / κ
    intro hlt259
    exact k2_l1_revival_minus_one mom0 mom2 mom4 hm0 hm2 hm4 hκ hlt259
  · -- (3a) Unconstrained a ∈ ℝ attainment for κ ≥ 8/3 across all τ > τ_crit(2)
    intro h83 τ hτ_gt
    by_cases hge_plus : τPlus ≤ τ
    · obtain ⟨w, ω, hw, hm0', hm2', hm4', herr⟩ :=
        a_plus_one_lattice_attain mom0 mom2 mom4 τ hm0 hm2 hκ
          (lt_of_lt_of_le hτPlus_pos hge_plus) (by linarith) hge_plus
      exact ⟨w, ω, 1, hw, hm0', hm2', hm4', herr⟩
    · push Not at hge_plus
      have hτ_gt_minus : τMinus < τ := by
        unfold aliasingHorizonK2 at hτ_gt
        change min τPlus τMinus < τ at hτ_gt
        rcases le_or_gt τPlus τMinus with hle | hgt
        · rw [min_eq_left hle] at hτ_gt; linarith
        · rw [min_eq_right (le_of_lt hgt)] at hτ_gt; exact hτ_gt
      have hτ_pos : 0 < τ := lt_trans hτMinus_pos hτ_gt_minus
      have hquad_ok : ∀ k : ℕ,
          ((2 * k + 1 : ℕ) : ℝ) ^ 2 < mom2 / (mom0 * (Real.pi / τ) ^ 2) →
          mom2 / (mom0 * (Real.pi / τ) ^ 2) < ((2 * k + 3 : ℕ) : ℝ) ^ 2 →
          0 ≤ (mom0 * mom4 / mom2 ^ 2) * (mom2 / (mom0 * (Real.pi / τ) ^ 2)) ^ 2 -
              (((2 * k + 1 : ℕ) : ℝ) ^ 2 + ((2 * k + 3 : ℕ) : ℝ) ^ 2) *
                (mom2 / (mom0 * (Real.pi / τ) ^ 2)) +
              ((2 * k + 1 : ℕ) : ℝ) ^ 2 * ((2 * k + 3 : ℕ) : ℝ) ^ 2 := by
        intro k hlt_low hlt_hi
        set z := mom2 / (mom0 * (Real.pi / τ) ^ 2)
        change 0 ≤ κ * z ^ 2 -
            (((2 * k + 1 : ℕ) : ℝ) ^ 2 + ((2 * k + 3 : ℕ) : ℝ) ^ 2) * z +
            ((2 * k + 1 : ℕ) : ℝ) ^ 2 * ((2 * k + 3 : ℕ) : ℝ) ^ 2
        have hz_lt_4k : z < 4 / κ := by
          have h42_pos : 0 < mom4 / mom2 := div_pos hm4 hm2
          have hsq : τ ^ 2 < τPlus ^ 2 := sq_lt_sq' (by linarith) hge_plus
          dsimp only [τPlus] at hsq
          rw [div_pow, Real.sq_sqrt (le_of_lt h42_pos)] at hsq
          have hz_id : z = τ ^ 2 * (mom2 / (mom0 * Real.pi ^ 2)) := by
            dsimp only [z]; field_simp [ne_of_gt hm0, ne_of_gt Real.pi_pos, ne_of_gt hτ_pos]
          have h4k_id : 4 / κ = ((2 * Real.pi) ^ 2 / (mom4 / mom2)) * (mom2 / (mom0 * Real.pi ^ 2)) := by
            dsimp only [κ]; field_simp [ne_of_gt hm0, ne_of_gt hm2, ne_of_gt hm4, ne_of_gt Real.pi_pos]
            ring
          rw [hz_id, h4k_id]
          exact mul_lt_mul_of_pos_right hsq (by positivity)
        have hz_lt_9 : z < 9 := by
          have : 4 / κ ≤ 3 / 2 := by
            rw [div_le_div_iff₀ hκ_pos (by norm_num : (0 : ℝ) < 2)]
            linarith
          linarith
        have hk0 : k = 0 := by
          by_contra hne
          have hge1 : 1 ≤ k := Nat.one_le_iff_ne_zero.mpr hne
          have hge9 : (9 : ℝ) ≤ ((2 * k + 1 : ℕ) : ℝ) ^ 2 := by
            have : (3 : ℝ) ≤ ((2 * k + 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 3 ≤ 2 * k + 1)
            nlinarith
          linarith
        subst hk0
        simp only [mul_zero, zero_add, Nat.cast_one, one_pow, Nat.cast_ofNat]
        -- On z ∈ (1, 4/κ) with κ ≥ 8/3, κ z² - 10 z + 9 ≥ 9 - 24/κ ≥ 0
        have hstep : 0 ≤ (4 / κ - z) * (10 - κ * (4 / κ + z)) := by
          have h1 : 0 ≤ 4 / κ - z := by linarith
          have h2 : κ * (4 / κ + z) < 8 := by
            have : κ * (4 / κ) = 4 := by field_simp [ne_of_gt hκ_pos]
            have : κ * z < 4 := (lt_div_iff₀' hκ_pos).mp hz_lt_4k
            linarith
          nlinarith
        have hdiff :
            (κ * z ^ 2 - 10 * z + 9) - (9 - 24 / κ) = (4 / κ - z) * (10 - κ * (4 / κ + z)) := by
          field_simp [ne_of_gt hκ_pos]; ring
        have hbase : 0 ≤ 9 - 24 / κ := by
          have : 24 / κ ≤ 9 := (div_le_iff₀ hκ_pos).mpr (by linarith)
          linarith
        linarith
      obtain ⟨w, ω, hw, hm0', hm2', hm4', herr⟩ :=
        a_minus_one_lattice_attain mom0 mom2 mom4 τ hm0 hm2 hκ hτ_pos hτ_gt_minus hquad_ok
      exact ⟨w, ω, -1, hw, hm0', hm2', hm4', herr⟩
  · -- (3b) Explicit uniform revival floor for 1 < κ < 8/3 at zStar = (72 + 3κ) / (20κ)
    intro hlt83
    exact k2_l1_revival_unconstrained mom0 mom2 mom4 hm0 hm2 hm4 hκ hlt83

private lemma k2_l1_odd_lattice_boundary_inf_zero (mom0 mom2 mom4 : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2)
    (hκ : mom2 ^ 2 < mom0 * mom4) (ε : ℝ) (hε : 0 < ε) :
    ∃ (w ω : Fin 2 → ℝ), (∀ j, 0 < w j) ∧
      evenMoment w ω 0 = mom0 ∧ evenMoment w ω 1 = mom2 ∧ evenMoment w ω 2 = mom4 ∧
      predErrorSq w ω (Real.pi / Real.sqrt (mom2 / mom0)) (fun _ : Fin 1 => (-1 : ℝ)) < ε := by
  let τMinus : ℝ := Real.pi / Real.sqrt (mom2 / mom0)
  have h20_pos : 0 < mom2 / mom0 := div_pos hm2 hm0
  have hΩ_pos : 0 < Real.sqrt (mom2 / mom0) := Real.sqrt_pos.mpr h20_pos
  have hΩ_sq : Real.sqrt (mom2 / mom0) ^ 2 = mom2 / mom0 := Real.sq_sqrt (le_of_lt h20_pos)
  have hΩτ : Real.sqrt (mom2 / mom0) * τMinus = Real.pi := by
    dsimp only [τMinus]; field_simp [ne_of_gt hΩ_pos]
  let κ : ℝ := mom0 * mom4 / mom2 ^ 2
  have hκ_gt1 : 1 < κ := by
    dsimp only [κ]; rw [one_lt_div (sq_pos_of_pos hm2)]; exact hκ
  have hκm1_pos : 0 < κ - 1 := sub_pos.mpr hκ_gt1
  let bound : ℝ := max (2 * (κ - 1)) (mom0 * Real.pi ^ 2 * (κ - 1) / ε) + 1
  obtain ⟨N, hN⟩ := exists_nat_gt (Real.sqrt (max 0 bound) + 1)
  let M : ℝ := ((2 * N + 1 : ℕ) : ℝ)
  have hN_gt_sqrt : Real.sqrt (max 0 bound) < (N : ℝ) := by linarith
  have hN2_gt_bound : bound < (N : ℝ) ^ 2 := by
    have hsq : (Real.sqrt (max 0 bound)) ^ 2 < (N : ℝ) ^ 2 :=
      sq_lt_sq' (by linarith [Real.sqrt_nonneg (max 0 bound)]) hN_gt_sqrt
    rw [Real.sq_sqrt (le_max_left _ _)] at hsq
    exact lt_of_le_of_lt (le_max_right _ _) hsq
  have hM2_sub1_gt : bound < M ^ 2 - 1 := by
    have hM_eq : M ^ 2 - 1 = 4 * (N : ℝ) ^ 2 + 4 * (N : ℝ) := by
      dsimp only [M]; push_cast; ring
    rw [hM_eq]
    nlinarith [Nat.cast_nonneg (α := ℝ) N, sq_nonneg (N : ℝ)]
  have hM2_gt1 : 0 < M ^ 2 - 1 := by
    have h1 : 0 < bound := by
      dsimp only [bound]; linarith [le_max_left (2 * (κ - 1)) (mom0 * Real.pi ^ 2 * (κ - 1) / ε)]
    linarith
  let δ : ℝ := (κ - 1) / (M ^ 2 - 1)
  have hδ_pos : 0 < δ := div_pos hκm1_pos hM2_gt1
  have hδ_lt_half : δ < 1 / 2 := by
    dsimp only [δ]
    rw [div_lt_iff₀ hM2_gt1]
    have : 2 * (κ - 1) < M ^ 2 - 1 := by
      have h1 : 2 * (κ - 1) ≤ max (2 * (κ - 1)) (mom0 * Real.pi ^ 2 * (κ - 1) / ε) := le_max_left _ _
      dsimp only [bound] at hM2_sub1_gt; linarith
    linarith
  have hδ_small : mom0 * Real.pi ^ 2 * δ < ε := by
    dsimp only [δ]
    have h1 : mom0 * Real.pi ^ 2 * (κ - 1) / ε < M ^ 2 - 1 := by
      have h2 : mom0 * Real.pi ^ 2 * (κ - 1) / ε ≤
          max (2 * (κ - 1)) (mom0 * Real.pi ^ 2 * (κ - 1) / ε) := le_max_right _ _
      dsimp only [bound] at hM2_sub1_gt; linarith
    have h3 : mom0 * Real.pi ^ 2 * (κ - 1) < (M ^ 2 - 1) * ε := by
      have := (div_lt_iff₀ hε).mp h1; linarith
    have hrew : mom0 * Real.pi ^ 2 * ((κ - 1) / (M ^ 2 - 1)) =
        (mom0 * Real.pi ^ 2 * (κ - 1)) / (M ^ 2 - 1) := by ring
    rw [hrew, div_lt_iff₀ hM2_gt1]
    linarith
  have h1mδ_pos : 0 < 1 - δ := by linarith
  have hden_pos : 0 < M ^ 2 - 1 + δ := by linarith
  have hden_ne : M ^ 2 - 1 + δ ≠ 0 := ne_of_gt hden_pos
  let w : Fin 2 → ℝ := ![mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ), mom0 * δ / (M ^ 2 - 1 + δ)]
  let ω : Fin 2 → ℝ := ![Real.sqrt (1 - δ) * Real.sqrt (mom2 / mom0), M * Real.sqrt (mom2 / mom0)]
  refine ⟨w, ω, ?_, ?_, ?_, ?_, ?_⟩
  · intro j; fin_cases j <;> simp [w] <;> positivity
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
               mul_zero, pow_zero, mul_one]
    field_simp [hden_ne]
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, mul_one]
    rw [mul_pow, mul_pow, Real.sq_sqrt (le_of_lt h1mδ_pos), hΩ_sq]
    field_simp [hden_ne, ne_of_gt hm0]
    ring
  · unfold evenMoment
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
    have hpow4 : ∀ x : ℝ, x ^ (2 * 2) = (x ^ 2) ^ 2 := fun x => by ring
    have hsq0 : (Real.sqrt (1 - δ) * Real.sqrt (mom2 / mom0)) ^ 2 = (1 - δ) * (mom2 / mom0) := by
      rw [mul_pow, Real.sq_sqrt (le_of_lt h1mδ_pos), hΩ_sq]
    have hsq1 : (M * Real.sqrt (mom2 / mom0)) ^ 2 = M ^ 2 * (mom2 / mom0) := by
      rw [mul_pow, hΩ_sq]
    rw [hpow4, hpow4, hsq0, hsq1]
    have hδM : δ * (M ^ 2 - 1) = κ - 1 := by
      dsimp only [δ]; field_simp [ne_of_gt hM2_gt1]
    have hnum :
        mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ) * ((1 - δ) * (mom2 / mom0)) ^ 2 +
        mom0 * δ / (M ^ 2 - 1 + δ) * (M ^ 2 * (mom2 / mom0)) ^ 2 =
        mom0 * (1 + δ * (M ^ 2 - 1)) * (mom2 / mom0) ^ 2 := by
      field_simp [hden_ne, ne_of_gt hm0]; ring
    rw [hnum, hδM]
    dsimp only [κ]
    field_simp [ne_of_gt hm0, ne_of_gt hm2]
    ring
  · change predErrorSq w ω τMinus (fun _ : Fin 1 => (-1 : ℝ)) < ε
    rw [predErrorSq_one_expand]
    simp only [w, ω, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one]
    have harg1 : M * Real.sqrt (mom2 / mom0) * τMinus = ((2 * N + 1 : ℕ) : ℝ) * Real.pi := by
      dsimp only [M]; rw [mul_assoc, hΩτ]
    rw [harg1, cos_odd_nat_mul_pi N]
    have hzero1 : mom0 * δ / (M ^ 2 - 1 + δ) * (1 - 2 * (-1) * (-1) + (-1) ^ 2) = 0 := by ring
    rw [hzero1, add_zero]
    have harg0 : Real.sqrt (1 - δ) * Real.sqrt (mom2 / mom0) * τMinus =
        Real.sqrt (1 - δ) * Real.pi := by rw [mul_assoc, hΩτ]
    rw [harg0]
    let φ : ℝ := Real.pi * (1 - Real.sqrt (1 - δ))
    have hsqrt_le1 : Real.sqrt (1 - δ) ≤ 1 := by
      calc
        Real.sqrt (1 - δ) ≤ Real.sqrt 1 := Real.sqrt_le_sqrt (by linarith)
        _ = 1 := Real.sqrt_one
    have hφ_nn : 0 ≤ φ := mul_nonneg (le_of_lt Real.pi_pos) (by linarith)
    have hφ_le : φ ≤ Real.pi * δ := by
      dsimp only [φ]
      have h1ms : 1 - Real.sqrt (1 - δ) ≤ δ := by
        have hsq : Real.sqrt (1 - δ) ^ 2 = 1 - δ := Real.sq_sqrt (le_of_lt h1mδ_pos)
        have h0 : 0 ≤ Real.sqrt (1 - δ) := Real.sqrt_nonneg _
        have hprod : (1 - Real.sqrt (1 - δ)) * (1 + Real.sqrt (1 - δ)) = δ := by
          linear_combination -hsq
        nlinarith only [hprod, h0, hsqrt_le1]
      exact mul_le_mul_of_nonneg_left h1ms (le_of_lt Real.pi_pos)
    have hcos_id : 1 - 2 * (-1) * Real.cos (Real.sqrt (1 - δ) * Real.pi) + (-1) ^ 2 =
        4 * Real.sin (φ / 2) ^ 2 := by
      have hsub : Real.sqrt (1 - δ) * Real.pi = Real.pi - φ := by dsimp only [φ]; ring
      rw [hsub, Real.cos_pi_sub]
      have h2 := Real.cos_two_mul (φ / 2)
      have hcs := Real.cos_sq_add_sin_sq (φ / 2)
      have h2φ : 2 * (φ / 2) = φ := by ring
      rw [h2φ] at h2
      linarith only [h2, hcs]
    rw [hcos_id]
    have hsin_le : Real.sin (φ / 2) ^ 2 ≤ (φ / 2) ^ 2 := by
      have h1 : |Real.sin (φ / 2)| ≤ |φ / 2| := Real.abs_sin_le_abs
      have h2 : |Real.sin (φ / 2)| ^ 2 ≤ |φ / 2| ^ 2 :=
        pow_le_pow_left₀ (abs_nonneg _) h1 2
      simpa [sq_abs] using h2
    have h4sin_le : 4 * Real.sin (φ / 2) ^ 2 ≤ (Real.pi * δ) ^ 2 := by
      have h1 : 4 * (φ / 2) ^ 2 = φ ^ 2 := by ring
      have h2 : φ ^ 2 ≤ (Real.pi * δ) ^ 2 := pow_le_pow_left₀ hφ_nn hφ_le 2
      linarith only [hsin_le, h1, h2]
    have hw0_le : mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ) ≤ mom0 := by
      rw [div_le_iff₀ hden_pos]
      have hdiff : mom0 * (M ^ 2 - 1 + δ) - mom0 * (M ^ 2 - 1) = mom0 * δ := by ring
      have hpos : 0 < mom0 * δ := mul_pos hm0 hδ_pos
      linarith only [hdiff, hpos]
    have hw0_nn : 0 ≤ mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ) := by positivity
    have hδ2_le : δ ^ 2 ≤ δ := by
      have hdiff : δ - δ ^ 2 = δ * (1 - δ) := by ring
      have hnn : 0 ≤ δ * (1 - δ) := mul_nonneg (le_of_lt hδ_pos) (le_of_lt h1mδ_pos)
      linarith only [hdiff, hnn]
    have hstep1 : mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ) * (4 * Real.sin (φ / 2) ^ 2) ≤
        mom0 * (Real.pi * δ) ^ 2 := by
      calc
        mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ) * (4 * Real.sin (φ / 2) ^ 2)
            ≤ mom0 * (M ^ 2 - 1) / (M ^ 2 - 1 + δ) * (Real.pi * δ) ^ 2 :=
              mul_le_mul_of_nonneg_left h4sin_le hw0_nn
        _ ≤ mom0 * (Real.pi * δ) ^ 2 := mul_le_mul_of_nonneg_right hw0_le (sq_nonneg _)
    have hstep2 : mom0 * (Real.pi * δ) ^ 2 ≤ mom0 * Real.pi ^ 2 * δ := by
      have : mom0 * (Real.pi * δ) ^ 2 = (mom0 * Real.pi ^ 2) * δ ^ 2 := by ring
      rw [this]
      have hmul := mul_le_mul_of_nonneg_left hδ2_le (by positivity : 0 ≤ mom0 * Real.pi ^ 2)
      linarith only [hmul]
    linarith only [hstep1, hstep2, hδ_small]

/-- Exact `K = 2, L = 1` odd-lattice boundary dichotomy at `τ = τ_minus = π / √(mom2 / mom0)`
    (specializing to `τ = π` when `mom0 = mom2 = 1`) under strict kurtosis `κ > 1`:
    1. **No finite-measure attainment for `a = -1`**: EVERY finite nonnegative discrete measure
       matching `(mom0, mom2, mom4)` with `mom2² < mom0 * mom4` has strictly positive `a = -1`
       prediction error `0 < predErrorSq w ω τ_minus ![(-1)]` (because `cos(ω_j τ_minus) = -1`
       forces `ω_j² ≥ mom2 / mom0` on the support, collapsing `κ = 1`).
    2. **No finite-measure attainment for ANY `a ∈ ℝ` when `1 < κ < 4`**: whenever `κ < 4`
       (so `aliasingHorizonK2 = τ_minus`), EVERY finite matching measure and EVERY real predictor
       `a ∈ ℝ` satisfy `0 < predErrorSq w ω τ_minus ![a]` strictly.
    3. **Strict infimum equals `0`**: for EVERY `ε > 0`, an explicit 2-atom strictly positive
       measure `{ω₀ < √(mom2 / mom0), ω₁ = (2N + 1) √(mom2 / mom0)}` matches `(mom0, mom2, mom4)`
       identically while achieving `predErrorSq w ω τ_minus ![(-1)] < ε`.
    4. **Canonical `mom0 = mom2 = 1` (`τ = π`) specialization**: explicitly certifies the exact
       `τ = π` boundary dichotomy for every `κ > 1`. -/
theorem k2_l1_odd_lattice_boundary_inf_zero_no_finite_attainment (mom0 mom2 mom4 : ℝ)
    (hm0 : 0 < mom0) (hm2 : 0 < mom2)
    (hκ : mom2 ^ 2 < mom0 * mom4) :
    let τMinus : ℝ := Real.pi / Real.sqrt (mom2 / mom0)
    -- (1) No finite measure attains zero error at a = -1 on τ = τMinus
    (∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
      evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
      0 < predErrorSq w ω τMinus (fun _ : Fin 1 => (-1 : ℝ))) ∧
    -- (2) For 1 < κ < 4, no finite measure attains zero error for ANY a ∈ ℝ on τ = τMinus
    (mom0 * mom4 / mom2 ^ 2 < 4 →
      ∀ (r : ℕ) (w ω : Fin r → ℝ) (a : ℝ), (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
        0 < predErrorSq w ω τMinus (fun _ : Fin 1 => a)) ∧
    -- (3) Strict infimum is 0 via explicit 2-atom runaway odd-lattice sequence
    (∀ ε : ℝ, 0 < ε →
      ∃ (w ω : Fin 2 → ℝ), (∀ j, 0 < w j) ∧
        evenMoment w ω 0 = mom0 ∧ evenMoment w ω 1 = mom2 ∧ evenMoment w ω 2 = mom4 ∧
        predErrorSq w ω τMinus (fun _ : Fin 1 => (-1 : ℝ)) < ε) ∧
    -- (4) Exact τ = π specialization when mom0 = 1, mom2 = 1
    (mom0 = 1 → mom2 = 1 → τMinus = Real.pi ∧
      (∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = 1 → evenMoment w ω 1 = 1 → evenMoment w ω 2 = mom4 →
        0 < predErrorSq w ω Real.pi (fun _ : Fin 1 => (-1 : ℝ))) ∧
      (∀ ε : ℝ, 0 < ε →
        ∃ (w ω : Fin 2 → ℝ), (∀ j, 0 < w j) ∧
          evenMoment w ω 0 = 1 ∧ evenMoment w ω 1 = 1 ∧ evenMoment w ω 2 = mom4 ∧
          predErrorSq w ω Real.pi (fun _ : Fin 1 => (-1 : ℝ)) < ε)) := by
  intro τMinus
  have h20_pos : 0 < mom2 / mom0 := div_pos hm2 hm0
  have hΩ_pos : 0 < Real.sqrt (mom2 / mom0) := Real.sqrt_pos.mpr h20_pos
  have hΩ_sq : Real.sqrt (mom2 / mom0) ^ 2 = mom2 / mom0 := Real.sq_sqrt (le_of_lt h20_pos)
  have hτ_pos : 0 < τMinus := div_pos Real.pi_pos hΩ_pos
  have hΩτ : Real.sqrt (mom2 / mom0) * τMinus = Real.pi := by
    dsimp only [τMinus]; field_simp [ne_of_gt hΩ_pos]
  have hcos_neg1_ge_pi : ∀ θ : ℝ, Real.cos θ = -1 → Real.pi ^ 2 ≤ θ ^ 2 := by
    intro θ hcos
    by_contra hlt
    push Not at hlt
    have habs_lt : |θ| < Real.pi := by
      have hsq : |θ| ^ 2 < Real.pi ^ 2 := by rwa [sq_abs]
      nlinarith [abs_nonneg θ, Real.pi_pos]
    let θ₁ : ℝ := (|θ| + Real.pi) / 2
    have hθ1_pos : 0 < θ₁ := by dsimp only [θ₁]; linarith [abs_nonneg θ, Real.pi_pos]
    have hθ1_lt : θ₁ < Real.pi := by dsimp only [θ₁]; linarith
    have hθ_lt_θ1 : |θ| < θ₁ := by dsimp only [θ₁]; linarith
    obtain ⟨hc1_pos, hlb1⟩ := one_add_cos_linear_lower θ₁ hθ1_pos hθ1_lt
    have hlb := hlb1 θ
    have hsq_lt : θ ^ 2 < θ₁ ^ 2 := by
      rw [← sq_abs]
      exact sq_lt_sq' (by linarith [abs_nonneg θ]) hθ_lt_θ1
    have hpos : 0 < (2 * (Real.pi - θ₁) ^ 2 / (Real.pi ^ 2 * θ₁ ^ 2)) * (θ₁ ^ 2 - θ ^ 2) :=
      mul_pos hc1_pos (sub_pos.mpr hsq_lt)
    linarith
  have hcos_pos1_ge_2pi : ∀ θ : ℝ, Real.cos θ = 1 → θ ≠ 0 → (2 * Real.pi) ^ 2 ≤ θ ^ 2 := by
    intro θ hcos hne
    by_contra hlt
    push Not at hlt
    have habs_lt : |θ| < 2 * Real.pi := by
      have hsq : |θ| ^ 2 < (2 * Real.pi) ^ 2 := by rwa [sq_abs]
      nlinarith [abs_nonneg θ, Real.pi_pos]
    let θ₀ : ℝ := (|θ| + 2 * Real.pi) / 2
    have hθ0_pos : 0 < θ₀ := by dsimp only [θ₀]; linarith [abs_nonneg θ, Real.pi_pos]
    have hθ0_lt : θ₀ < 2 * Real.pi := by dsimp only [θ₀]; linarith
    have hθ_lt_θ0 : |θ| < θ₀ := by dsimp only [θ₀]; linarith
    obtain ⟨hc0_pos, hlb0⟩ := one_sub_cos_quadratic_lower θ₀ hθ0_pos hθ0_lt
    have hlb := hlb0 θ
    have hsq_lt : θ ^ 2 < θ₀ ^ 2 := by
      rw [← sq_abs]
      exact sq_lt_sq' (by linarith [abs_nonneg θ]) hθ_lt_θ0
    have hθ2_pos : 0 < θ ^ 2 := sq_pos_of_ne_zero hne
    have hpos : 0 < min (2 / (Real.pi ^ 2 * θ₀ ^ 2))
        (2 * (2 * Real.pi - θ₀) ^ 2 / (Real.pi ^ 2 * θ₀ ^ 4)) * θ ^ 2 * (θ₀ ^ 2 - θ ^ 2) :=
      mul_pos (mul_pos hc0_pos hθ2_pos) (sub_pos.mpr hsq_lt)
    linarith
  have hno_minus : ∀ (r : ℕ) (w ω : Fin r → ℝ), (∀ j, 0 ≤ w j) →
      evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
      0 < predErrorSq w ω τMinus (fun _ : Fin 1 => (-1 : ℝ)) := by
    intro r w ω hw hm0_eq hm2_eq hm4_eq
    have hnn : 0 ≤ predErrorSq w ω τMinus (fun _ : Fin 1 => (-1 : ℝ)) := by
      rw [predErrorSq_one_expand]
      refine Finset.sum_nonneg fun j _ => mul_nonneg (hw j) ?_
      linarith [Real.neg_one_le_cos (ω j * τMinus)]
    rcases lt_or_eq_of_le hnn with hpos | hzero
    · exact hpos
    · exfalso
      have hsum_zero : ∑ j : Fin r, w j * (2 * (1 + Real.cos (ω j * τMinus))) = 0 := by
        rw [predErrorSq_one_expand] at hzero
        calc
          ∑ j : Fin r, w j * (2 * (1 + Real.cos (ω j * τMinus)))
              = ∑ j : Fin r, w j * (1 - 2 * (-1) * Real.cos (ω j * τMinus) + (-1) ^ 2) := by
                  refine Finset.sum_congr rfl fun j _ => by ring
          _ = 0 := hzero.symm
      have hall_ge : ∀ j : Fin r, 0 ≤ w j * ((ω j) ^ 2 - mom2 / mom0) := by
        intro j
        rcases eq_or_lt_of_le (hw j) with hw0 | hw_pos
        · rw [← hw0, zero_mul]
        · have hj0 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ =>
            mul_nonneg (hw i) (by linarith [Real.neg_one_le_cos (ω i * τMinus)])).mp
            hsum_zero j (Finset.mem_univ j)
          have hcos_eq : Real.cos (ω j * τMinus) = -1 := by
            have := (mul_eq_zero.mp hj0).resolve_left (ne_of_gt hw_pos)
            linarith
          have hpi2 := hcos_neg1_ge_pi (ω j * τMinus) hcos_eq
          have hω2_ge : mom2 / mom0 ≤ (ω j) ^ 2 := by
            have h1 : (Real.sqrt (mom2 / mom0) * τMinus) ^ 2 ≤ (ω j * τMinus) ^ 2 := by
              rwa [hΩτ]
            have h2 : (mom2 / mom0) * τMinus ^ 2 ≤ (ω j) ^ 2 * τMinus ^ 2 := by
              rw [mul_pow, mul_pow, hΩ_sq] at h1
              exact h1
            exact le_of_mul_le_mul_right h2 (sq_pos_of_pos hτ_pos)
          exact mul_nonneg (hw j) (sub_nonneg.mpr hω2_ge)
      have hdiff_sum : ∑ j : Fin r, w j * ((ω j) ^ 2 - mom2 / mom0) = 0 := by
        have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
        have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
        have hpt : ∀ j : Fin r, w j * ((ω j) ^ 2 - mom2 / mom0) =
            w j * (ω j) ^ 2 - (mom2 / mom0) * w j := fun j => by ring
        simp_rw [hpt]
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum, hsum2, hsum0]
        field_simp [ne_of_gt hm0]
        ring
      have hall_eq : ∀ j : Fin r, w j * (ω j) ^ 4 = w j * (mom2 / mom0) ^ 2 := by
        intro j
        have hj := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => hall_ge i).mp hdiff_sum j
          (Finset.mem_univ j)
        rcases mul_eq_zero.mp hj with hw0 | hsub0
        · rw [hw0, zero_mul, zero_mul]
        · have hω2 : (ω j) ^ 2 = mom2 / mom0 := sub_eq_zero.mp hsub0
          have hω4 : (ω j) ^ 4 = (mom2 / mom0) ^ 2 := by
            calc
              (ω j) ^ 4 = ((ω j) ^ 2) ^ 2 := by ring
              _ = (mom2 / mom0) ^ 2 := by rw [hω2]
          rw [hω4]
      have hm4_eq_deg : mom4 = mom2 ^ 2 / mom0 := by
        have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
        have hsum4 : ∑ j : Fin r, w j * (ω j) ^ 4 = mom4 := by simpa [evenMoment] using hm4_eq
        rw [← hsum4]
        simp_rw [hall_eq]
        rw [← Finset.sum_mul, hsum0]
        field_simp [ne_of_gt hm0]
      have hbad : mom0 * mom4 = mom2 ^ 2 := by
        rw [hm4_eq_deg]; field_simp [ne_of_gt hm0]
      linarith
  have hno_any : mom0 * mom4 / mom2 ^ 2 < 4 →
      ∀ (r : ℕ) (w ω : Fin r → ℝ) (a : ℝ), (∀ j, 0 ≤ w j) →
        evenMoment w ω 0 = mom0 → evenMoment w ω 1 = mom2 → evenMoment w ω 2 = mom4 →
        0 < predErrorSq w ω τMinus (fun _ : Fin 1 => a) := by
    intro hκ4 r w ω a hw hm0_eq hm2_eq hm4_eq
    have hnn : 0 ≤ predErrorSq w ω τMinus (fun _ : Fin 1 => a) := by
      unfold predErrorSq
      refine Finset.sum_nonneg fun j _ => mul_nonneg (hw j) (by positivity)
    rcases lt_or_eq_of_le hnn with hpos | hzero
    · exact hpos
    · exfalso
      have hsum0 : ∑ j : Fin r, w j = mom0 := by simpa [evenMoment] using hm0_eq
      have hsum2 : ∑ j : Fin r, w j * (ω j) ^ 2 = mom2 := by simpa [evenMoment] using hm2_eq
      have hsum4 : ∑ j : Fin r, w j * (ω j) ^ 4 = mom4 := by simpa [evenMoment] using hm4_eq
      have hex_pos : ∃ j₀ : Fin r, 0 < w j₀ := by
        by_contra hall; push Not at hall
        have h0 : ∑ j : Fin r, w j = 0 :=
          Finset.sum_eq_zero fun j _ => le_antisymm (hall j) (hw j)
        linarith
      have hterm0 : ∀ j : Fin r, 0 < w j →
          1 - a * Real.cos (ω j * τMinus) = 0 ∧ a * Real.sin (ω j * τMinus) = 0 := by
        intro j hwj
        unfold predErrorSq at hzero
        have hj := (Finset.sum_eq_zero_iff_of_nonneg fun i _ =>
          mul_nonneg (hw i) (by positivity)).mp hzero.symm j (Finset.mem_univ j)
        have hsq0 := (mul_eq_zero.mp hj).resolve_left (ne_of_gt hwj)
        simp only [Fin.sum_univ_one, Fin.val_zero, zero_add, Nat.cast_one, one_mul] at hsq0
        have h1 : (1 - a * Real.cos (ω j * τMinus)) ^ 2 = 0 := by
          nlinarith [sq_nonneg (1 - a * Real.cos (ω j * τMinus)),
                     sq_nonneg (a * Real.sin (ω j * τMinus))]
        have h2 : (a * Real.sin (ω j * τMinus)) ^ 2 = 0 := by
          nlinarith [sq_nonneg (1 - a * Real.cos (ω j * τMinus)),
                     sq_nonneg (a * Real.sin (ω j * τMinus))]
        exact ⟨sq_eq_zero_iff.mp h1, sq_eq_zero_iff.mp h2⟩
      rcases hex_pos with ⟨j₀, hj₀⟩
      obtain ⟨hc0, hs0⟩ := hterm0 j₀ hj₀
      have ha_ne : a ≠ 0 := by
        intro ha0; rw [ha0, zero_mul, sub_zero] at hc0; norm_num at hc0
      have hsin0 : Real.sin (ω j₀ * τMinus) = 0 := (mul_eq_zero.mp hs0).resolve_left ha_ne
      have hcos2 : Real.cos (ω j₀ * τMinus) ^ 2 = 1 := by
        have := Real.cos_sq_add_sin_sq (ω j₀ * τMinus)
        rw [hsin0] at this; linarith
      have ha_sq : a ^ 2 = 1 := by
        have h1 : a * Real.cos (ω j₀ * τMinus) = 1 := by linarith
        have h2 : a ^ 2 * Real.cos (ω j₀ * τMinus) ^ 2 = 1 := by nlinarith
        rw [hcos2, mul_one] at h2
        exact h2
      have ha_pm : a = 1 ∨ a = -1 := by
        have hfac : (a - 1) * (a + 1) = 0 := by linarith
        rcases mul_eq_zero.mp hfac with h1 | h2
        · left; linarith
        · right; linarith
      rcases ha_pm with rfl | rfl
      · -- a = +1 forces even-lattice support ω_j² (ω_j² - 4 mom2/mom0) ≥ 0, hence κ ≥ 4
        have hge_term : ∀ j : Fin r,
            0 ≤ w j * ((ω j) ^ 2 * ((ω j) ^ 2 - 4 * (mom2 / mom0))) := by
          intro j
          rcases eq_or_lt_of_le (hw j) with hw0 | hwj
          · rw [← hw0, zero_mul]
          · obtain ⟨hcj, _⟩ := hterm0 j hwj
            have hcos1 : Real.cos (ω j * τMinus) = 1 := by linarith
            by_cases hω0 : ω j = 0
            · rw [hω0]; simp
            · have hne_arg : ω j * τMinus ≠ 0 := mul_ne_zero hω0 (ne_of_gt hτ_pos)
              have h4pi2 := hcos_pos1_ge_2pi (ω j * τMinus) hcos1 hne_arg
              have hω2_ge : 4 * (mom2 / mom0) ≤ (ω j) ^ 2 := by
                have h1 : (2 * (Real.sqrt (mom2 / mom0) * τMinus)) ^ 2 ≤ (ω j * τMinus) ^ 2 := by
                  rwa [hΩτ]
                have h2 : (4 * (mom2 / mom0)) * τMinus ^ 2 ≤ (ω j) ^ 2 * τMinus ^ 2 := by
                  have hrew : (2 * (Real.sqrt (mom2 / mom0) * τMinus)) ^ 2 =
                      4 * (Real.sqrt (mom2 / mom0) ^ 2) * τMinus ^ 2 := by ring
                  rw [hrew, hΩ_sq, mul_pow] at h1
                  linarith
                exact le_of_mul_le_mul_right h2 (sq_pos_of_pos hτ_pos)
              exact mul_nonneg (hw j) (mul_nonneg (sq_nonneg _) (sub_nonneg.mpr hω2_ge))
        have hsum_nn : 0 ≤ ∑ j : Fin r, w j * ((ω j) ^ 2 * ((ω j) ^ 2 - 4 * (mom2 / mom0))) :=
          Finset.sum_nonneg fun j _ => hge_term j
        have hsum_eval :
            ∑ j : Fin r, w j * ((ω j) ^ 2 * ((ω j) ^ 2 - 4 * (mom2 / mom0))) =
            mom4 - 4 * mom2 ^ 2 / mom0 := by
          have hpt : ∀ j : Fin r, w j * ((ω j) ^ 2 * ((ω j) ^ 2 - 4 * (mom2 / mom0))) =
              w j * (ω j) ^ 4 - (4 * (mom2 / mom0)) * (w j * (ω j) ^ 2) := fun j => by ring
          simp_rw [hpt]
          rw [Finset.sum_sub_distrib, ← Finset.mul_sum, hsum4, hsum2]
          field_simp [ne_of_gt hm0]
        rw [hsum_eval] at hsum_nn
        have hκ_ge4 : 4 ≤ mom0 * mom4 / mom2 ^ 2 := by
          rw [le_div_iff₀ (sq_pos_of_pos hm2)]
          have h1 : 4 * mom2 ^ 2 / mom0 ≤ mom4 := by linarith
          have h2 := mul_le_mul_of_nonneg_left h1 (le_of_lt hm0)
          have hcancel : mom0 * (4 * mom2 ^ 2 / mom0) = 4 * mom2 ^ 2 := by
            field_simp [ne_of_gt hm0]
          linarith
        linarith
      · have hpos_m := hno_minus r w ω hw hm0_eq hm2_eq hm4_eq
        linarith
  have hinf_zero : ∀ ε : ℝ, 0 < ε →
      ∃ (w ω : Fin 2 → ℝ), (∀ j, 0 < w j) ∧
        evenMoment w ω 0 = mom0 ∧ evenMoment w ω 1 = mom2 ∧ evenMoment w ω 2 = mom4 ∧
        predErrorSq w ω τMinus (fun _ : Fin 1 => (-1 : ℝ)) < ε :=
    fun ε hε => k2_l1_odd_lattice_boundary_inf_zero mom0 mom2 mom4 hm0 hm2 hκ ε hε
  refine ⟨hno_minus, hno_any, hinf_zero, ?_⟩
  intro hm01 hm21
  have hτ_pi : τMinus = Real.pi := by
    dsimp only [τMinus]
    rw [hm01, hm21, div_one, Real.sqrt_one, div_one]
  refine ⟨hτ_pi, ?_, ?_⟩
  · intro r w ω hw h0 h2 h4
    rw [← hτ_pi]
    exact hno_minus r w ω hw (by rwa [hm01]) (by rwa [hm21]) h4
  · intro ε hε
    rcases hinf_zero ε hε with ⟨w, ω, hw, h0, h2, h4, herr⟩
    rw [hτ_pi] at herr
    rw [hm01] at h0
    rw [hm21] at h2
    exact ⟨w, ω, hw, h0, h2, h4, herr⟩

/-! ### Part 4: Unaliased Hankel Rank Saturation for `L ≥ K + 1` -/

/-- Unaliased Hankel rank saturation and Toeplitz complex-exponential prediction collapse:
    1. On `r` pairwise distinct support points with strictly positive weights, the `r × r` Hankel
       matrix is strictly positive definite (`vᵀ H v > 0` for all `v ≠ 0`).
    2. For every `L ≥ r` (in particular every `L ≥ K + 1` whenever `r ≤ K + 1`), the
       `(L + 1) × (L + 1)` Hankel matrix has an explicit monic kernel vector `c` (`c_r = 1`) from
       the annihilating polynomial `∏_j (X - x_j)`, certifying exact rank saturation at `r` and
       vanishing Schur-complement prediction error `cᵀ H_L c = 0`.
    3. Likewise, for any `r` frequencies `ω_j`, lag `τ`, and `L ≥ r`, an explicit complex
       predictor `a : Fin L → ℂ` annihilates every exponential atom `e^{-i ω_j τ}` identically.
    4. For any `r` real frequencies `ω_j`, lag `τ`, and `L ≥ 2r`, an explicit real predictor
       `a : Fin L → ℝ` extracted from the real reciprocal polynomial
       `∏_j (1 - 2 cos(ω_j τ) X + X²)` achieves `predErrorSq w ω τ a = 0`. -/
theorem unaliased_hankel_rank_saturation {r : ℕ}
    (w x : Fin r → ℝ) (hw : ∀ j, 0 < w j) (hx : Function.Injective x) :
    let Hr : Matrix (Fin r) (Fin r) ℝ :=
      Matrix.of fun a b => ∑ j : Fin r, w j * (x j) ^ (a.1 + b.1)
    Hr.PosSemidef ∧
    (∀ v : Fin r → ℝ, v ≠ 0 → 0 < dotProduct v (Hr.mulVec v)) ∧
    (∀ L : ℕ, (hL : r ≤ L) →
      ∃ c : Fin (L + 1) → ℝ,
        c ⟨r, by omega⟩ = 1 ∧
        (hankelMatrix w x L).mulVec c = 0 ∧
        dotProduct c ((hankelMatrix w x L).mulVec c) = 0) ∧
    (∀ (ω : Fin r → ℝ) (τ : ℝ) (L : ℕ), r ≤ L →
      ∃ a : Fin L → ℂ, ∀ j : Fin r,
        1 - ∑ l : Fin L, a l *
          Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω j : ℂ) * (τ : ℂ)))) = 0) ∧
    (∀ (ω : Fin r → ℝ) (τ : ℝ) (L : ℕ), 2 * r ≤ L →
      ∃ a : Fin L → ℝ, predErrorSq w ω τ a = 0) := by
  intro Hr
  have hquad_Hr' : ∀ v : Fin r → ℝ,
      dotProduct v (Hr.mulVec v) =
      ∑ j : Fin r, w j * (∑ a : Fin r, v a * (x j) ^ a.1) ^ 2 := by
    intro v
    simp only [dotProduct, Matrix.mulVec, Hr, Matrix.of_apply]
    have hstep1 :
        ∑ a : Fin r, v a * ∑ b : Fin r, (∑ j : Fin r, w j * (x j) ^ (a.1 + b.1)) * v b =
        ∑ a : Fin r, ∑ j : Fin r, ∑ b : Fin r, w j * (v a * (x j) ^ a.1) * (v b * (x j) ^ b.1) := by
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum]
      calc
        ∑ b : Fin r, v a * ((∑ j : Fin r, w j * (x j) ^ (a.1 + b.1)) * v b)
            = ∑ b : Fin r, ∑ j : Fin r, w j * (v a * (x j) ^ a.1) * (v b * (x j) ^ b.1) := by
                refine Finset.sum_congr rfl fun b _ => ?_
                rw [Finset.sum_mul, Finset.mul_sum]
                refine Finset.sum_congr rfl fun j _ => by rw [pow_add]; ring
        _ = ∑ j : Fin r, ∑ b : Fin r, w j * (v a * (x j) ^ a.1) * (v b * (x j) ^ b.1) :=
              Finset.sum_comm
    rw [hstep1, Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [sq, Finset.sum_mul]
    simp_rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
  have hHr_herm : Hr.IsHermitian := by
    ext a b
    simp only [Matrix.conjTranspose_apply, star_trivial, Hr, Matrix.of_apply, add_comm]
  have hHr_nn : ∀ v : Fin r → ℝ, 0 ≤ dotProduct v (Hr.mulVec v) := by
    intro v
    rw [hquad_Hr' v]
    exact Finset.sum_nonneg fun j _ => mul_nonneg (le_of_lt (hw j)) (sq_nonneg _)
  have hHr_psd : Hr.PosSemidef :=
    Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHr_herm, fun v => by
      simpa [star_trivial] using hHr_nn v⟩
  have hHr_pos : ∀ v : Fin r → ℝ, v ≠ 0 → 0 < dotProduct v (Hr.mulVec v) := by
    intro v hv
    rcases lt_or_eq_of_le (hHr_nn v) with hlt | heq0
    · exact hlt
    · exfalso
      rw [hquad_Hr' v] at heq0
      have hall0 : ∀ j : Fin r, ∑ a : Fin r, v a * (x j) ^ a.1 = 0 := by
        intro j
        have hj := (Finset.sum_eq_zero_iff_of_nonneg fun i _ =>
          mul_nonneg (le_of_lt (hw i)) (sq_nonneg _)).mp heq0.symm j (Finset.mem_univ j)
        exact sq_eq_zero_iff.mp ((mul_eq_zero.mp hj).resolve_left (ne_of_gt (hw j)))
      let P : ℝ[X] := ∑ a : Fin r, Polynomial.C (v a) * Polynomial.X ^ a.1
      have hP_eval : ∀ j : Fin r, P.eval (x j) = 0 := by
        intro j
        dsimp only [P]
        change (Polynomial.evalRingHom (x j)) (∑ a : Fin r, Polynomial.C (v a) * Polynomial.X ^ a.1) = 0
        rw [map_sum]
        simpa [Polynomial.evalRingHom] using hall0 j
      have hP_coeff : ∀ a : Fin r, P.coeff a.1 = v a := by
        intro a
        dsimp only [P]
        have hsum_coeff : ∀ (s : Finset (Fin r)),
            (∑ b ∈ s, Polynomial.C (v b) * Polynomial.X ^ b.1).coeff a.1 =
            ∑ b ∈ s, (Polynomial.C (v b) * Polynomial.X ^ b.1).coeff a.1 := by
          intro s
          classical
          induction s using Finset.induction with
          | empty => simp
          | insert b s hb ih =>
              rw [Finset.sum_insert hb, Polynomial.coeff_add, ih, Finset.sum_insert hb]
        rw [hsum_coeff Finset.univ]
        simp only [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow]
        rw [Finset.sum_eq_single a]
        · simp
        · intro b _ hba
          have hne : a.1 ≠ b.1 := fun h => hba (Fin.ext h.symm)
          simp [hne]
        · intro ha; exact absurd (Finset.mem_univ a) ha
      have hP_ne : P ≠ 0 := by
        intro hP0
        apply hv
        funext a
        simp [← hP_coeff a, hP0]
      have hdeg_lt : P.natDegree < r := by
        have hr_pos : 0 < r := by
          by_contra hr0
          have : r = 0 := by omega
          subst this
          exact hv (funext fun a => Fin.elim0 a)
        calc
          P.natDegree ≤ Finset.univ.sup (fun a : Fin r => (Polynomial.C (v a) * Polynomial.X ^ a.1).natDegree) :=
            Polynomial.natDegree_sum_le Finset.univ _
          _ < r := by
            rw [Finset.sup_lt_iff hr_pos]
            intro a _
            calc
              (Polynomial.C (v a) * Polynomial.X ^ a.1).natDegree
                  ≤ (Polynomial.C (v a)).natDegree + (Polynomial.X ^ a.1).natDegree :=
                    Polynomial.natDegree_mul_le
              _ ≤ 0 + a.1 := by
                    rw [Polynomial.natDegree_C]
                    exact Nat.add_le_add_left (Polynomial.natDegree_X_pow_le a.1) 0
              _ = a.1 := zero_add _
              _ < r := a.2
      have hsub : Finset.univ.image x ⊆ P.roots.toFinset := by
        intro y hy
        rcases Finset.mem_image.mp hy with ⟨j, _, rfl⟩
        rw [Multiset.mem_toFinset, Polynomial.mem_roots hP_ne]
        exact hP_eval j
      have hcard_img : (Finset.univ.image x).card = r := by
        rw [Finset.card_image_of_injective _ hx, Finset.card_fin]
      have hcard_le : (Finset.univ.image x).card ≤ P.natDegree := by
        calc
          (Finset.univ.image x).card ≤ P.roots.toFinset.card := Finset.card_le_card hsub
          _ ≤ P.roots.card := Multiset.toFinset_card_le P.roots
          _ ≤ P.natDegree := Polynomial.card_roots' P
      omega
  refine ⟨hHr_psd, hHr_pos, ?_, ?_, ?_⟩
  · -- Monic annihilating kernel vector for Hankel matrix of order L ≥ r
    intro L hL
    let Q : ℝ[X] := ∏ j : Fin r, (Polynomial.X - Polynomial.C (x j))
    have hQ_monic : Q.Monic :=
      Polynomial.monic_prod_of_monic Finset.univ _ fun j _ => Polynomial.monic_X_sub_C (x j)
    have hQ_deg : Q.natDegree = r := by
      dsimp only [Q]
      rw [Polynomial.natDegree_prod_of_monic _ _ (fun j _ => Polynomial.monic_X_sub_C (x j))]
      simp
    have hQ_eval : ∀ j : Fin r, Q.eval (x j) = 0 := by
      intro j
      dsimp only [Q]
      rw [Polynomial.eval_prod]
      exact Finset.prod_eq_zero (Finset.mem_univ j) (by simp)
    let c : Fin (L + 1) → ℝ := fun b => Q.coeff b.1
    have hc_r : c ⟨r, by omega⟩ = 1 := by
      dsimp only [c]
      rw [← hQ_deg]
      exact hQ_monic.leadingCoeff
    have hsum_c : ∀ j : Fin r, ∑ b : Fin (L + 1), c b * (x j) ^ b.1 = 0 := by
      intro j
      have h1 : ∑ b : Fin (L + 1), Q.coeff b.1 * (x j) ^ b.1 =
          ∑ k ∈ Finset.range (L + 1), Q.coeff k * (x j) ^ k :=
        Fin.sum_univ_eq_sum_range (fun k => Q.coeff k * (x j) ^ k) (L + 1)
      have h2 : Q.eval (x j) = ∑ k ∈ Finset.range (L + 1), Q.coeff k * (x j) ^ k := by
        rw [Polynomial.eval_eq_sum_range' (by omega : Q.natDegree < L + 1)]
      dsimp only [c]
      rw [h1, ← h2, hQ_eval j]
    have hker : (hankelMatrix w x L).mulVec c = 0 := by
      funext a
      simp only [Matrix.mulVec, dotProduct, hankelMatrix, Matrix.of_apply, Pi.zero_apply]
      calc
        ∑ b : Fin (L + 1), (∑ j : Fin r, w j * (x j) ^ (a.1 + b.1)) * c b
            = ∑ b : Fin (L + 1), ∑ j : Fin r, w j * (x j) ^ a.1 * (c b * (x j) ^ b.1) := by
                refine Finset.sum_congr rfl fun b _ => ?_
                rw [Finset.sum_mul]
                refine Finset.sum_congr rfl fun j _ => by rw [pow_add]; ring
        _ = ∑ j : Fin r, ∑ b : Fin (L + 1), w j * (x j) ^ a.1 * (c b * (x j) ^ b.1) :=
              Finset.sum_comm
        _ = ∑ j : Fin r, w j * (x j) ^ a.1 * (∑ b : Fin (L + 1), c b * (x j) ^ b.1) := by
              refine Finset.sum_congr rfl fun j _ => (Finset.mul_sum _ _ _).symm
        _ = 0 := Finset.sum_eq_zero fun j _ => by rw [hsum_c j, mul_zero]
    refine ⟨c, hc_r, hker, ?_⟩
    rw [hker, dotProduct_zero]
  · -- Complex-exponential Toeplitz zero-error predictor for L ≥ r
    intro ω τ L hL
    let z : Fin r → ℂ := fun j => Complex.exp (-(Complex.I * ((ω j : ℂ) * (τ : ℂ))))
    let zInv : Fin r → ℂ := fun j => Complex.exp (Complex.I * ((ω j : ℂ) * (τ : ℂ)))
    have hz_inv : ∀ j : Fin r, zInv j * z j = 1 := by
      intro j
      dsimp only [z, zInv]
      rw [← Complex.exp_add, add_neg_cancel, Complex.exp_zero]
    let Q : ℂ[X] := ∏ j : Fin r, (1 - Polynomial.C (zInv j) * Polynomial.X)
    have hQ_c0 : Q.coeff 0 = 1 := by
      dsimp only [Q]
      rw [Polynomial.coeff_zero_eq_eval_zero, Polynomial.eval_prod]
      exact Finset.prod_eq_one fun j _ => by simp
    have hQ_deg : Q.natDegree ≤ r := by
      dsimp only [Q]
      calc
        (∏ j : Fin r, (1 - Polynomial.C (zInv j) * Polynomial.X)).natDegree
            ≤ ∑ j : Fin r, (1 - Polynomial.C (zInv j) * Polynomial.X).natDegree :=
              Polynomial.natDegree_prod_le _ _
        _ ≤ ∑ _j : Fin r, 1 := by
              refine Finset.sum_le_sum fun j _ => ?_
              refine le_trans (Polynomial.natDegree_sub_le _ _) ?_
              rw [Polynomial.natDegree_one]
              exact max_le (by norm_num) (le_trans Polynomial.natDegree_mul_le (by simp))
        _ = r := by simp
    have hQ_eval : ∀ j : Fin r, Q.eval (z j) = 0 := by
      intro j
      dsimp only [Q]
      rw [Polynomial.eval_prod]
      refine Finset.prod_eq_zero (Finset.mem_univ j) ?_
      simp [hz_inv j]
    let a : Fin L → ℂ := fun l => -(Q.coeff (l.1 + 1))
    refine ⟨a, fun j => ?_⟩
    have hexp_pow : ∀ l : Fin L,
        Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω j : ℂ) * (τ : ℂ)))) =
        (z j) ^ (l.1 + 1) := by
      intro l
      dsimp only [z]
      rw [← Complex.exp_nat_mul]
      congr 1
      ring
    have hsum_range :
        Q.eval (z j) = Q.coeff 0 + ∑ l : Fin L, Q.coeff (l.1 + 1) * (z j) ^ (l.1 + 1) := by
      rw [Polynomial.eval_eq_sum_range' (by omega : Q.natDegree < L + 1),
          Finset.sum_range_succ', pow_zero, mul_one, add_comm]
      congr 1
      exact (Fin.sum_univ_eq_sum_range (fun k => Q.coeff (k + 1) * (z j) ^ (k + 1)) L).symm
    have h0 := hQ_eval j
    rw [hsum_range, hQ_c0] at h0
    calc
      1 - ∑ l : Fin L, a l *
          Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω j : ℂ) * (τ : ℂ))))
          = 1 - ∑ l : Fin L, (-(Q.coeff (l.1 + 1))) * (z j) ^ (l.1 + 1) := by
              congr 1
              refine Finset.sum_congr rfl fun l _ => by rw [hexp_pow l]
      _ = 1 + ∑ l : Fin L, Q.coeff (l.1 + 1) * (z j) ^ (l.1 + 1) := by
            simp only [neg_mul, Finset.sum_neg_distrib, sub_neg_eq_add]
      _ = 0 := h0
  · -- Real predictor zero-error collapse for symmetric r-pair measures at L ≥ 2r
    intro ω τ L hL
    let P : ℝ[X] := ∏ j : Fin r,
      (1 - Polynomial.C (2 * Real.cos (ω j * τ)) * Polynomial.X + Polynomial.X ^ 2)
    have hP_c0 : P.coeff 0 = 1 := by
      dsimp only [P]
      rw [Polynomial.coeff_zero_eq_eval_zero, Polynomial.eval_prod]
      exact Finset.prod_eq_one fun j _ => by simp
    have hP_deg : P.natDegree ≤ 2 * r := by
      dsimp only [P]
      calc
        (∏ j : Fin r, (1 - Polynomial.C (2 * Real.cos (ω j * τ)) * Polynomial.X +
            Polynomial.X ^ 2)).natDegree
            ≤ ∑ j : Fin r, (1 - Polynomial.C (2 * Real.cos (ω j * τ)) * Polynomial.X +
                Polynomial.X ^ 2).natDegree := Polynomial.natDegree_prod_le _ _
        _ ≤ ∑ _j : Fin r, 2 := by
              refine Finset.sum_le_sum fun j _ => ?_
              refine le_trans (Polynomial.natDegree_add_le _ _) (max_le ?_ (by simp))
              refine le_trans (Polynomial.natDegree_sub_le _ _) ?_
              rw [Polynomial.natDegree_one]
              refine max_le (by norm_num) ?_
              calc
                (Polynomial.C (2 * Real.cos (ω j * τ)) * Polynomial.X).natDegree
                    ≤ (Polynomial.C (2 * Real.cos (ω j * τ))).natDegree +
                      (Polynomial.X : ℝ[X]).natDegree := Polynomial.natDegree_mul_le
                _ = 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
                _ ≤ 2 := by norm_num
        _ = 2 * r := by simp [mul_comm]
    let a : Fin L → ℝ := fun l => -(P.coeff (l.1 + 1))
    refine ⟨a, ?_⟩
    unfold predErrorSq
    refine Finset.sum_eq_zero fun j _ => ?_
    let θ : ℝ := ω j * τ
    let z : ℂ := Complex.exp (-(Complex.I * (θ : ℂ)))
    have hfac0 :
        (1 : ℂ) - ((2 * Real.cos θ : ℝ) : ℂ) * z + z ^ 2 = 0 := by
      have hcos_id : ((2 * Real.cos θ : ℝ) : ℂ) =
          Complex.exp (Complex.I * (θ : ℂ)) + Complex.exp (-(Complex.I * (θ : ℂ))) := by
        rw [Complex.ofReal_mul, Complex.ofReal_ofNat, Complex.ofReal_cos, Complex.cos]
        have h1 : (θ : ℂ) * Complex.I = Complex.I * (θ : ℂ) := mul_comm _ _
        have h2 : -(θ : ℂ) * Complex.I = -(Complex.I * (θ : ℂ)) := by ring
        rw [h1, h2]; ring
      have hinv : Complex.exp (Complex.I * (θ : ℂ)) * z = 1 := by
        dsimp only [z]; rw [← Complex.exp_add, add_neg_cancel, Complex.exp_zero]
      rw [hcos_id, add_mul, hinv, sq]
      ring
    have hPeval_c : (P.map Complex.ofRealHom).eval z = 0 := by
      dsimp only [P]
      rw [Polynomial.map_prod, Polynomial.eval_prod]
      refine Finset.prod_eq_zero (Finset.mem_univ j) ?_
      simp only [Polynomial.map_add, Polynomial.map_sub, Polynomial.map_mul, Polynomial.map_pow,
                 Polynomial.map_one, Polynomial.map_C, Polynomial.map_X,
                 Polynomial.eval_add, Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_pow,
                 Polynomial.eval_one, Polynomial.eval_C, Polynomial.eval_X,
                 Complex.ofRealHom_eq_coe]
      exact hfac0
    have hsum_c : (P.map Complex.ofRealHom).eval z =
        1 - ∑ l : Fin L, (a l : ℂ) * z ^ (l.1 + 1) := by
      have hdeg_c : (P.map Complex.ofRealHom).natDegree ≤ 2 * r :=
        le_trans Polynomial.natDegree_map_le hP_deg
      rw [Polynomial.eval_eq_sum_range' (by omega : (P.map Complex.ofRealHom).natDegree < L + 1),
          Finset.sum_range_succ', pow_zero, mul_one, Polynomial.coeff_map, hP_c0, map_one, add_comm]
      have htail :
          ∑ k ∈ Finset.range L, (P.map Complex.ofRealHom).coeff (k + 1) * z ^ (k + 1) =
          -∑ l : Fin L, (a l : ℂ) * z ^ (l.1 + 1) := by
        rw [← Fin.sum_univ_eq_sum_range (fun k => (P.map Complex.ofRealHom).coeff (k + 1) * z ^ (k + 1)) L,
            ← Finset.sum_neg_distrib]
        refine Finset.sum_congr rfl fun l _ => ?_
        dsimp only [a]
        rw [Polynomial.coeff_map]
        simp
      rw [htail, sub_eq_add_neg]
    have hzero_c : 1 - ∑ l : Fin L, (a l : ℂ) * z ^ (l.1 + 1) = 0 := by
      rw [← hsum_c, hPeval_c]
    have hz_pow : ∀ l : Fin L,
        z ^ (l.1 + 1) =
        ((Real.cos (((l.1 + 1 : ℕ) : ℝ) * ω j * τ) : ℝ) : ℂ) -
        ((Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω j * τ) : ℝ) : ℂ) * Complex.I := by
      intro l
      dsimp only [z, θ]
      rw [← Complex.exp_nat_mul]
      have harg : (l.1 + 1 : ℕ) * -(Complex.I * ((ω j * τ : ℝ) : ℂ)) =
          (((-(((l.1 + 1 : ℕ) : ℝ) * ω j * τ)) : ℝ) : ℂ) * Complex.I := by push_cast; ring
      rw [harg, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
          Real.cos_neg, Real.sin_neg, Complex.ofReal_neg]
      ring
    have hre0 : 1 - ∑ l : Fin L, a l * Real.cos (((l.1 + 1 : ℕ) : ℝ) * ω j * τ) = 0 := by
      have hre := congrArg Complex.re hzero_c
      simp only [Complex.sub_re, Complex.one_re, Complex.zero_re, Complex.re_sum] at hre
      have hterm : ∀ l : Fin L, ((a l : ℂ) * z ^ (l.1 + 1)).re =
          a l * Real.cos (((l.1 + 1 : ℕ) : ℝ) * ω j * τ) := by
        intro l
        rw [hz_pow l]
        simp only [Complex.mul_re, Complex.sub_re, Complex.sub_im, Complex.ofReal_re,
                   Complex.ofReal_im, Complex.I_re, Complex.I_im, mul_zero, mul_one,
                   zero_mul, sub_zero, zero_sub]
      simp_rw [hterm] at hre
      exact hre
    have him0 : ∑ l : Fin L, a l * Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω j * τ) = 0 := by
      have him := congrArg Complex.im hzero_c
      simp only [Complex.sub_im, Complex.one_im, Complex.zero_im, Complex.im_sum] at him
      have hterm : ∀ l : Fin L, ((a l : ℂ) * z ^ (l.1 + 1)).im =
          -(a l * Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω j * τ)) := by
        intro l
        rw [hz_pow l]
        simp only [Complex.mul_im, Complex.mul_re, Complex.sub_re, Complex.sub_im,
                   Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im,
                   mul_zero, mul_one, zero_mul, sub_zero, zero_sub, add_zero, mul_neg]
      simp_rw [hterm] at him
      simp only [Finset.sum_neg_distrib, zero_sub, neg_neg] at him
      exact him
    rw [hre0, him0]
    ring

/-! ### Part 5: General-`K` Small-`τ` Finite-Difference Sharpness Lower Bound -/

private lemma real_cauchy_schwarz_fin {n : ℕ} (u v : Fin n → ℝ) :
    (∑ j : Fin n, u j * v j) ^ 2 ≤ (∑ j : Fin n, u j ^ 2) * (∑ j : Fin n, v j ^ 2) := by
  have hdbl : 0 ≤ ∑ i : Fin n, ∑ j : Fin n, (u i * v j - u j * v i) ^ 2 :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => sq_nonneg _
  have hexp :
      ∑ i : Fin n, ∑ j : Fin n, (u i * v j - u j * v i) ^ 2 =
      2 * ((∑ i : Fin n, u i ^ 2) * (∑ j : Fin n, v j ^ 2) - (∑ i : Fin n, u i * v i) ^ 2) := by
    have hpt : ∀ i j : Fin n,
        (u i * v j - u j * v i) ^ 2 =
        u i ^ 2 * v j ^ 2 + u j ^ 2 * v i ^ 2 - 2 * ((u i * v i) * (u j * v j)) := by
      intro i j; ring
    simp_rw [hpt]
    simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
    ring
  rw [hexp] at hdbl
  linarith

/-- General-`K` (arbitrary predictor order `L ≥ 1`) small-`τ` finite-difference polynomial
    sharpness lower bound:
    1. **Finite-difference Cauchy-Schwarz coefficient floor & exact `τ^{2L}` sharpness**: for any
       `L ≥ 1`, any `0 < τ ≤ 1`, and any complex coefficients `b : Fin (L + 1) → ℂ` satisfying
       `∑_{j=0}^L b_j (-1 / τ)^j = 1` (i.e. `P(0) = 1` for `P(z) = ∑_{j=0}^L b_j ((z - 1) / τ)^j`),
         `τ ^ (2 * L) / (L + 1 : ℝ) ≤ ∑ j : Fin (L + 1), ‖b j‖ ^ 2`,
       with `τ ^ (2 * L) ≤ τ ^ 2` and an explicit Cauchy-Schwarz minimizer `b*` attaining
       `∑ j, ‖b* j‖ ^ 2 ≤ τ ^ (2 * L)` (certifying exactness of the `τ^{2L}` scaling exponent).
    2. **Coercive Gram-matrix lower bound**: if `G : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ` satisfies
       `c * ∑ j, ‖v j‖² ≤ (star v ⬝ᵥ G *ᵥ v).re` for all `v` (in particular whenever
       `(G - (c : ℂ) • 1).PosSemidef`) with `c > 0`, then every normalized `b` obeys
         `0 < c * (τ ^ (2 * L) / (L + 1 : ℝ)) ≤ (star b ⬝ᵥ G *ᵥ b).re`.
    3. **End-to-end discrete-measure prediction-error lower bound (one-sided `G_τ` AND symmetrized
       real-measure `G_τ^{sym}`, with `c > 0` accepted as an input hypothesis)**: for any finite
       discrete measure `(w, ω)` (`w_k ≥ 0`), let `Y_±(k) = (e^{∓i ω_k τ} - 1) / τ`, let
       `G_τ(j, m) = ∑_k w_k conj(Y_+(k)^j) Y_+(k)^m` be the one-sided finite-difference Gram
       matrix, and let
       `G_τ^{sym}(j, m) = ∑_k (w_k / 2) (conj(Y_+(k)^j) Y_+(k)^m + conj(Y_-(k)^j) Y_-(k)^m)` be
       the symmetrized Gram matrix of the even measure `∑_k (w_k / 2) (δ_{ω_k} + δ_{-ω_k})`.
       This theorem accepts the uniform Gram minimum-eigenvalue lower bound `c > 0`
       (`(G_τ - (c : ℂ) • 1).PosSemidef` or `(G_τ^{sym} - (c : ℂ) • 1).PosSemidef`) explicitly
       as an input hypothesis (whereas the manuscript proves `c > 0` analytically for
       `L ≤ K - 1` via uniform moment convergence up to order `2L + 1 ≤ 2K - 1 < 2K`):
       - Whenever `(G_τ - (c : ℂ) • 1).PosSemidef` (`c > 0`), every complex predictor `a : Fin L → ℂ`
         and every real predictor `a : Fin L → ℝ` obey the `c τ^{2L} / (L + 1)` floor.
       - Whenever `(G_τ^{sym} - (c : ℂ) • 1).PosSemidef` (`c > 0`), every real predictor
         `a : Fin L → ℝ` obeys `0 < c * (τ ^ (2 * L) / (L + 1 : ℝ)) ≤ predErrorSq w ω τ a`.
    4. **Explicit `L = 1, r = 1` non-vacuity contrast**: on the 1-pair symmetric measure
       `w = ![1], ω = ![1]` (`0 < τ ≤ 1`), the one-sided `2 × 2` matrix `G_τ` is singular
       (`det G_τ = 0`, never coercive for any `c > 0`), whereas the symmetrized matrix `G_τ^{sym}`
       has `det G_τ^{sym} = (sin τ / τ)² > 0` and satisfies `(G_τ^{sym} - c₀ • 1).PosSemidef` for
       explicit `c₀ > 0`. -/
theorem general_K_small_tau_sharpness_lower_bound {L : ℕ} (hL : 1 ≤ L)
    (τ : ℝ) (hτ_pos : 0 < τ) (hτ_le1 : τ ≤ 1) :
    ((∀ b : Fin (L + 1) → ℂ,
        (∑ j : Fin (L + 1), b j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) →
        τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ) ≤ ∑ j : Fin (L + 1), ‖b j‖ ^ 2) ∧
     τ ^ (2 * L) ≤ τ ^ 2 ∧
     (∃ bStar : Fin (L + 1) → ℂ,
       (∑ j : Fin (L + 1), bStar j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) ∧
       ∑ j : Fin (L + 1), ‖bStar j‖ ^ 2 ≤ τ ^ (2 * L))) ∧
    (∀ (G : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ) (c : ℝ), 0 < c →
      ((∀ v : Fin (L + 1) → ℂ,
          c * (∑ j : Fin (L + 1), ‖v j‖ ^ 2) ≤ (star v ⬝ᵥ G *ᵥ v).re) →
        ∀ b : Fin (L + 1) → ℂ,
          (∑ j : Fin (L + 1), b j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) →
          0 < c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ∧
          c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ≤ (star b ⬝ᵥ G *ᵥ b).re) ∧
      ((G - (c : ℂ) • (1 : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ)).PosSemidef →
        ∀ b : Fin (L + 1) → ℂ,
          (∑ j : Fin (L + 1), b j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) →
          0 < c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ∧
          c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ≤ (star b ⬝ᵥ G *ᵥ b).re)) ∧
    (∀ {r : ℕ} (w ω : Fin r → ℝ) (c : ℝ), (∀ k, 0 ≤ w k) → 0 < c →
      let Y : Fin r → ℂ := fun k =>
        (Complex.exp (-(Complex.I * ((ω k : ℂ) * (τ : ℂ)))) - 1) / (τ : ℂ)
      let Ym : Fin r → ℂ := fun k =>
        (Complex.exp (Complex.I * ((ω k : ℂ) * (τ : ℂ))) - 1) / (τ : ℂ)
      let Gτ : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ :=
        Matrix.of fun j m =>
          ∑ k : Fin r, (w k : ℂ) * starRingEnd ℂ ((Y k) ^ j.1) * (Y k) ^ m.1
      let GτSym : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ :=
        Matrix.of fun j m =>
          ∑ k : Fin r, ((w k / 2 : ℝ) : ℂ) *
            (starRingEnd ℂ ((Y k) ^ j.1) * (Y k) ^ m.1 +
             starRingEnd ℂ ((Ym k) ^ j.1) * (Ym k) ^ m.1)
      ((Gτ - (c : ℂ) • (1 : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ)).PosSemidef →
        (∀ a : Fin L → ℂ,
          0 < c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ∧
          c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ≤
            ∑ k : Fin r, w k *
              ‖1 - ∑ l : Fin L, a l *
                Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))‖ ^ 2) ∧
        (∀ a : Fin L → ℝ,
          0 < c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ∧
          c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ≤ predErrorSq w ω τ a)) ∧
      ((GτSym - (c : ℂ) • (1 : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ)).PosSemidef →
        ∀ a : Fin L → ℝ,
          0 < c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ∧
          c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ≤ predErrorSq w ω τ a)) ∧
    (let y1 : ℂ := (Complex.exp (-(Complex.I * (τ : ℂ))) - 1) / (τ : ℂ)
     let ym1 : ℂ := (Complex.exp (Complex.I * (τ : ℂ)) - 1) / (τ : ℂ)
     let G1 : Matrix (Fin 2) (Fin 2) ℂ :=
       Matrix.of fun j m => starRingEnd ℂ (y1 ^ j.1) * y1 ^ m.1
     let G1Sym : Matrix (Fin 2) (Fin 2) ℂ :=
       Matrix.of fun j m =>
         ((1 / 2 : ℝ) : ℂ) * (starRingEnd ℂ (y1 ^ j.1) * y1 ^ m.1 +
                              starRingEnd ℂ (ym1 ^ j.1) * ym1 ^ m.1)
     G1.det = 0 ∧
     (∀ c : ℝ, 0 < c → ¬ (G1 - (c : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)).PosSemidef) ∧
     G1Sym.det = (((Real.sin τ / τ) ^ 2 : ℝ) : ℂ) ∧
     ∃ c0 : ℝ, 0 < c0 ∧
       (G1Sym - (c0 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)).PosSemidef) := by
  have hL1_pos : (0 : ℝ) < ((L + 1 : ℕ) : ℝ) := by positivity
  have hfloor_pos : 0 < τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ) := by positivity
  have hCS : ∀ b : Fin (L + 1) → ℂ,
      (∑ j : Fin (L + 1), b j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) →
      τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ) ≤ ∑ j : Fin (L + 1), ‖b j‖ ^ 2 := by
    intro b hb
    have hnorm1 : (1 : ℝ) ≤ ∑ j : Fin (L + 1), ‖b j‖ * (τ⁻¹) ^ j.1 := by
      have h1 : (1 : ℝ) = ‖∑ j : Fin (L + 1), b j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1‖ := by
        rw [hb, norm_one]
      rw [h1]
      refine le_trans (norm_sum_le Finset.univ _) ?_
      refine le_of_eq (Finset.sum_congr rfl fun j _ => ?_)
      rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_neg, one_div,
          abs_of_pos (inv_pos.mpr hτ_pos)]
    have hsq1 : (1 : ℝ) ≤ (∑ j : Fin (L + 1), ‖b j‖ * (τ⁻¹) ^ j.1) ^ 2 := by nlinarith
    have hcs := real_cauchy_schwarz_fin (fun j : Fin (L + 1) => ‖b j‖) (fun j : Fin (L + 1) => (τ⁻¹) ^ j.1)
    have htau_inv_ge1 : (1 : ℝ) ≤ τ⁻¹ := (one_le_inv₀ hτ_pos).mpr hτ_le1
    have htau_sq_ge1 : (1 : ℝ) ≤ (τ⁻¹) ^ 2 := by nlinarith
    have hsum_v : ∑ j : Fin (L + 1), ((τ⁻¹) ^ j.1) ^ 2 ≤ ((L + 1 : ℕ) : ℝ) * (τ ^ (2 * L))⁻¹ := by
      have hterm : ∀ j : Fin (L + 1), ((τ⁻¹) ^ j.1) ^ 2 ≤ (τ ^ (2 * L))⁻¹ := by
        intro j
        have hrew : ((τ⁻¹) ^ j.1) ^ 2 = ((τ⁻¹) ^ 2) ^ j.1 := by rw [← pow_mul, mul_comm, pow_mul]
        have hrewL : (τ ^ (2 * L))⁻¹ = ((τ⁻¹) ^ 2) ^ L := by rw [pow_mul, inv_pow, inv_pow]
        rw [hrew, hrewL]
        exact pow_le_pow_right₀ htau_sq_ge1 (Nat.lt_succ_iff.mp j.2)
      calc
        ∑ j : Fin (L + 1), ((τ⁻¹) ^ j.1) ^ 2
            ≤ ∑ _j : Fin (L + 1), (τ ^ (2 * L))⁻¹ := Finset.sum_le_sum fun j _ => hterm j
        _ = ((L + 1 : ℕ) : ℝ) * (τ ^ (2 * L))⁻¹ := by simp
    have hsum_b_nn : 0 ≤ ∑ j : Fin (L + 1), ‖b j‖ ^ 2 :=
      Finset.sum_nonneg fun j _ => sq_nonneg _
    have hprod_le : (1 : ℝ) ≤ (∑ j : Fin (L + 1), ‖b j‖ ^ 2) * (((L + 1 : ℕ) : ℝ) * (τ ^ (2 * L))⁻¹) := by
      have hmul := mul_le_mul_of_nonneg_left hsum_v hsum_b_nn
      linarith
    have hmul_pos := mul_le_mul_of_nonneg_right hprod_le (le_of_lt hfloor_pos)
    have hcancel :
        ((∑ j : Fin (L + 1), ‖b j‖ ^ 2) * (((L + 1 : ℕ) : ℝ) * (τ ^ (2 * L))⁻¹)) *
          (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) =
        ∑ j : Fin (L + 1), ‖b j‖ ^ 2 := by
      field_simp [ne_of_gt hτ_pos, ne_of_gt hL1_pos]
    linarith
  have htau2L_le_tau2 : τ ^ (2 * L) ≤ τ ^ 2 :=
    pow_le_pow_of_le_one (le_of_lt hτ_pos) hτ_le1 (by omega)
  have hsharp : ∃ bStar : Fin (L + 1) → ℂ,
      (∑ j : Fin (L + 1), bStar j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) ∧
      ∑ j : Fin (L + 1), ‖bStar j‖ ^ 2 ≤ τ ^ (2 * L) := by
    let S : ℝ := ∑ j : Fin (L + 1), ((τ⁻¹) ^ j.1) ^ 2
    have hS_ge : (τ ^ (2 * L))⁻¹ ≤ S := by
      have hmem : (⟨L, Nat.lt_succ_self L⟩ : Fin (L + 1)) ∈ Finset.univ := Finset.mem_univ _
      have hle := Finset.single_le_sum (f := fun j : Fin (L + 1) => ((τ⁻¹) ^ j.1) ^ 2)
        (fun j _ => sq_nonneg _) hmem
      have hrew : ((τ⁻¹) ^ L) ^ 2 = (τ ^ (2 * L))⁻¹ := by
        rw [← pow_mul, mul_comm L 2, inv_pow]
      change (τ ^ (2 * L))⁻¹ ≤ ∑ j : Fin (L + 1), ((τ⁻¹) ^ j.1) ^ 2
      rw [← hrew]
      exact hle
    have hS_pos : 0 < S := lt_of_lt_of_le (by positivity) hS_ge
    let bStar : Fin (L + 1) → ℂ := fun j => (((-(1 / τ) : ℝ) : ℂ) ^ j.1) / (S : ℂ)
    refine ⟨bStar, ?_, ?_⟩
    · have hpt : ∀ j : Fin (L + 1),
          bStar j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = ((((τ⁻¹) ^ j.1) ^ 2 : ℝ) : ℂ) / (S : ℂ) := by
        intro j
        dsimp only [bStar]
        have hsq : (((-(1 / τ) : ℝ) : ℂ) ^ j.1) * (((-(1 / τ) : ℝ) : ℂ) ^ j.1) =
            ((((τ⁻¹) ^ j.1) ^ 2 : ℝ) : ℂ) := by
          rw [← Complex.ofReal_pow, ← Complex.ofReal_mul]
          congr 1
          rw [← sq, ← pow_mul, mul_comm j.1 2, pow_mul, neg_sq, one_div, ← pow_mul, mul_comm 2 j.1,
              pow_mul]
        rw [div_mul_eq_mul_div, hsq]
      simp_rw [hpt, ← Finset.sum_div, ← Complex.ofReal_sum]
      exact div_self (Complex.ofReal_ne_zero.mpr (ne_of_gt hS_pos))
    · have hnorm_pt : ∀ j : Fin (L + 1), ‖bStar j‖ ^ 2 = ((τ⁻¹) ^ j.1) ^ 2 / S ^ 2 := by
        intro j
        dsimp only [bStar]
        rw [norm_div, norm_pow, Complex.norm_real, Complex.norm_real,
            Real.norm_eq_abs, Real.norm_eq_abs, abs_neg, one_div,
            abs_of_pos (inv_pos.mpr hτ_pos), abs_of_pos hS_pos, div_pow]
      simp_rw [hnorm_pt, ← Finset.sum_div]
      change S / S ^ 2 ≤ τ ^ (2 * L)
      have hdiv_eq : S / S ^ 2 = S⁻¹ := by field_simp [ne_of_gt hS_pos]
      rw [hdiv_eq]
      have hinv := inv_anti₀ (by positivity : 0 < (τ ^ (2 * L))⁻¹) hS_ge
      rwa [inv_inv] at hinv
  have hpsd_coerc : ∀ (G : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ) (c : ℝ),
      (G - (c : ℂ) • (1 : Matrix (Fin (L + 1)) (Fin (L + 1)) ℂ)).PosSemidef →
      ∀ v : Fin (L + 1) → ℂ, c * (∑ j : Fin (L + 1), ‖v j‖ ^ 2) ≤ (star v ⬝ᵥ G *ᵥ v).re := by
    intro G c hG v
    have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hG).2 v
    have hre := (Complex.le_def.mp hnn).1
    rw [Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, dotProduct_sub,
        dotProduct_smul, smul_eq_mul, Complex.sub_re, Complex.zero_re] at hre
    have hdot_v : star v ⬝ᵥ v = ((∑ j : Fin (L + 1), ‖v j‖ ^ 2 : ℝ) : ℂ) := by
      simp only [dotProduct, Pi.star_apply, Complex.star_def, Complex.ofReal_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [mul_comm, Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [hdot_v, ← Complex.ofReal_mul, Complex.ofReal_re] at hre
    linarith
  refine ⟨⟨hCS, htau2L_le_tau2, hsharp⟩, ?_, ?_, ?_⟩
  · intro G c hc
    refine ⟨?_, ?_⟩
    · intro hcoerc b hb
      refine ⟨mul_pos hc hfloor_pos, ?_⟩
      have h1 := hcoerc b
      have h2 := mul_le_mul_of_nonneg_left (hCS b hb) (le_of_lt hc)
      linarith
    · intro hG b hb
      refine ⟨mul_pos hc hfloor_pos, ?_⟩
      have h1 := hpsd_coerc G c hG b
      have h2 := mul_le_mul_of_nonneg_left (hCS b hb) (le_of_lt hc)
      linarith
  · intro r w ω c hw hc Y Ym Gτ GτSym
    have hreexpand : ∀ a : Fin L → ℂ,
        ∃ b : Fin (L + 1) → ℂ,
          (∀ z : ℂ, 1 - ∑ l : Fin L, a l * z ^ (l.1 + 1) =
            ∑ j : Fin (L + 1), b j * ((z - 1) / (τ : ℂ)) ^ j.1) ∧
          (∑ j : Fin (L + 1), b j * ((-(1 / τ) : ℝ) : ℂ) ^ j.1 = 1) := by
      intro a
      let b : Fin (L + 1) → ℂ := fun j =>
        (if j.1 = 0 then (1 : ℂ) else 0) -
        ∑ l : Fin L, a l *
          (if j.1 ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) j.1 : ℕ) : ℂ) * (τ : ℂ) ^ j.1 else 0)
      have hpoly : ∀ z : ℂ,
          1 - ∑ l : Fin L, a l * z ^ (l.1 + 1) =
          ∑ j : Fin (L + 1), b j * ((z - 1) / (τ : ℂ)) ^ j.1 := by
        intro z
        let y : ℂ := (z - 1) / (τ : ℂ)
        have hz_eq : z = (τ : ℂ) * y + 1 := by
          dsimp only [y]
          have hτc : (τ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt hτ_pos)
          field_simp [hτc]
          ring
        have hstep1 :
            ∑ j : Fin (L + 1), b j * y ^ j.1 =
            (∑ j : Fin (L + 1), (if j.1 = 0 then (1 : ℂ) else 0) * y ^ j.1) -
            ∑ j : Fin (L + 1),
              (∑ l : Fin L, a l *
                (if j.1 ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) j.1 : ℕ) : ℂ) * (τ : ℂ) ^ j.1 else 0)) *
                y ^ j.1 := by
          dsimp only [b]
          simp_rw [sub_mul]
          rw [Finset.sum_sub_distrib]
        have hfirst : (∑ j : Fin (L + 1), (if j.1 = 0 then (1 : ℂ) else 0) * y ^ j.1) = 1 := by
          rw [Finset.sum_eq_single (⟨0, Nat.zero_lt_succ L⟩ : Fin (L + 1))]
          · simp
          · intro j _ hj
            have hj0 : j.1 ≠ 0 := fun h => hj (Fin.ext h)
            simp [hj0]
          · intro hmem; exact absurd (Finset.mem_univ _) hmem
        have hsecond :
            (∑ j : Fin (L + 1),
              (∑ l : Fin L, a l *
                (if j.1 ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) j.1 : ℕ) : ℂ) * (τ : ℂ) ^ j.1 else 0)) *
                y ^ j.1) =
            ∑ l : Fin L, a l * z ^ (l.1 + 1) := by
          simp_rw [Finset.sum_mul]
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun l _ => ?_
          have hpull :
              ∑ j : Fin (L + 1),
                a l * (if j.1 ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) j.1 : ℕ) : ℂ) * (τ : ℂ) ^ j.1 else 0) *
                  y ^ j.1 =
              a l * ∑ j : Fin (L + 1),
                (if j.1 ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) j.1 : ℕ) : ℂ) * ((τ : ℂ) * y) ^ j.1 else 0) := by
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun j _ => ?_
            split_ifs
            · rw [mul_pow]; ring
            · ring
          rw [hpull]
          congr 1
          rw [Fin.sum_univ_eq_sum_range (fun k =>
                if k ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) k : ℕ) : ℂ) * ((τ : ℂ) * y) ^ k else 0) (L + 1)]
          have hsub : Finset.range (l.1 + 2) ⊆ Finset.range (L + 1) :=
            Finset.range_mono (by omega)
          have hsum_cut :
              (∑ k ∈ Finset.range (L + 1),
                if k ≤ l.1 + 1 then ((Nat.choose (l.1 + 1) k : ℕ) : ℂ) * ((τ : ℂ) * y) ^ k else 0) =
              ∑ k ∈ Finset.range (l.1 + 2),
                ((Nat.choose (l.1 + 1) k : ℕ) : ℂ) * ((τ : ℂ) * y) ^ k := by
            rw [← Finset.sum_subset hsub]
            · refine Finset.sum_congr rfl fun k hk => ?_
              have hle : k ≤ l.1 + 1 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
              simp [hle]
            · intro k _ hnot
              have hgt : ¬ k ≤ l.1 + 1 := by
                intro hle
                exact hnot (Finset.mem_range.mpr (Nat.lt_succ_of_le hle))
              simp [hgt]
          rw [hsum_cut, hz_eq, add_pow]
          refine Finset.sum_congr rfl fun k _ => by simp only [one_pow, mul_one]; ring
        rw [hstep1, hfirst, hsecond]
      refine ⟨b, hpoly, ?_⟩
      have h0 := hpoly 0
      have harg : ((0 : ℂ) - 1) / (τ : ℂ) = ((-(1 / τ) : ℝ) : ℂ) := by
        push_cast; ring
      have hsum0 : ∑ l : Fin L, a l * (0 : ℂ) ^ (l.1 + 1) = 0 :=
        Finset.sum_eq_zero fun l _ => by simp
      rw [harg, hsum0, sub_zero] at h0
      exact h0.symm
    have hquad_gen : ∀ (w' : Fin r → ℝ) (Z : Fin r → ℂ) (b : Fin (L + 1) → ℂ),
        star b ⬝ᵥ (Matrix.of fun j m : Fin (L + 1) =>
          ∑ k : Fin r, (w' k : ℂ) * starRingEnd ℂ ((Z k) ^ j.1) * (Z k) ^ m.1) *ᵥ b =
        ∑ k : Fin r, ((w' k * ‖∑ j : Fin (L + 1), b j * (Z k) ^ j.1‖ ^ 2 : ℝ) : ℂ) := by
      intro w' Z b
      have h1 :
          star b ⬝ᵥ (Matrix.of fun j m : Fin (L + 1) =>
            ∑ k : Fin r, (w' k : ℂ) * starRingEnd ℂ ((Z k) ^ j.1) * (Z k) ^ m.1) *ᵥ b =
          ∑ k : Fin r, (w' k : ℂ) *
            (starRingEnd ℂ (∑ j : Fin (L + 1), b j * (Z k) ^ j.1) *
             (∑ m : Fin (L + 1), b m * (Z k) ^ m.1)) := by
        simp only [dotProduct, Matrix.mulVec, Matrix.of_apply, Pi.star_apply, Complex.star_def]
        have hstep :
            ∑ j : Fin (L + 1), starRingEnd ℂ (b j) *
              ∑ m : Fin (L + 1), (∑ k : Fin r, (w' k : ℂ) * starRingEnd ℂ ((Z k) ^ j.1) * (Z k) ^ m.1) * b m =
            ∑ j : Fin (L + 1), ∑ k : Fin r, ∑ m : Fin (L + 1),
              (w' k : ℂ) * (starRingEnd ℂ (b j) * starRingEnd ℂ ((Z k) ^ j.1)) * (b m * (Z k) ^ m.1) := by
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [Finset.mul_sum]
          calc
            ∑ m : Fin (L + 1), starRingEnd ℂ (b j) *
                ((∑ k : Fin r, (w' k : ℂ) * starRingEnd ℂ ((Z k) ^ j.1) * (Z k) ^ m.1) * b m)
                = ∑ m : Fin (L + 1), ∑ k : Fin r,
                    (w' k : ℂ) * (starRingEnd ℂ (b j) * starRingEnd ℂ ((Z k) ^ j.1)) * (b m * (Z k) ^ m.1) := by
                      refine Finset.sum_congr rfl fun m _ => ?_
                      rw [Finset.sum_mul, Finset.mul_sum]
                      refine Finset.sum_congr rfl fun k _ => by ring
            _ = ∑ k : Fin r, ∑ m : Fin (L + 1),
                  (w' k : ℂ) * (starRingEnd ℂ (b j) * starRingEnd ℂ ((Z k) ^ j.1)) * (b m * (Z k) ^ m.1) :=
                  Finset.sum_comm
        rw [hstep, Finset.sum_comm]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [map_sum, Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [map_mul, Finset.mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun m _ => by ring
      rw [h1]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [mul_comm (starRingEnd ℂ _), Complex.mul_conj, Complex.normSq_eq_norm_sq,
          Complex.ofReal_mul]
    have hpred_eq_sign : ∀ (a : Fin L → ℝ) (sgn : ℝ), (sgn = 1 ∨ sgn = -1) →
        predErrorSq w ω τ a =
        ∑ k : Fin r, w k *
          ‖1 - ∑ l : Fin L, (a l : ℂ) *
            Complex.exp ((sgn : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))‖ ^ 2 := by
      intro a sgn hsgn
      unfold predErrorSq
      refine Finset.sum_congr rfl fun k _ => ?_
      congr 1
      let v : ℂ := 1 - ∑ l : Fin L, (a l : ℂ) *
        Complex.exp ((sgn : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))
      have hexp_l : ∀ l : Fin L,
          Complex.exp ((sgn : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) =
          ((Real.cos (((l.1 + 1 : ℕ) : ℝ) * ω k * τ) : ℝ) : ℂ) +
          ((sgn * Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω k * τ) : ℝ) : ℂ) * Complex.I := by
        intro l
        have harg : (sgn : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))) =
            (((sgn * (((l.1 + 1 : ℕ) : ℝ) * ω k * τ)) : ℝ) : ℂ) * Complex.I := by push_cast; ring
        rw [harg, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
        rcases hsgn with rfl | rfl
        · simp
        · simp [Real.cos_neg, Real.sin_neg]
      have hre : v.re = 1 - ∑ l : Fin L, a l * Real.cos (((l.1 + 1 : ℕ) : ℝ) * ω k * τ) := by
        dsimp only [v]
        simp only [Complex.sub_re, Complex.one_re, Complex.re_sum]
        congr 1
        refine Finset.sum_congr rfl fun l _ => ?_
        rw [hexp_l l]
        simp only [Complex.mul_re, Complex.add_re, Complex.add_im, Complex.ofReal_re,
                   Complex.ofReal_im, Complex.I_re, Complex.I_im, mul_zero, mul_one,
                   zero_mul, sub_zero, add_zero]
      have him : v.im = -(sgn * ∑ l : Fin L, a l * Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω k * τ)) := by
        dsimp only [v]
        simp only [Complex.sub_im, Complex.one_im, Complex.im_sum]
        have hterm : ∀ l : Fin L,
            ((a l : ℂ) *
              Complex.exp ((sgn : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))).im =
            sgn * (a l * Real.sin (((l.1 + 1 : ℕ) : ℝ) * ω k * τ)) := by
          intro l
          rw [hexp_l l]
          simp only [Complex.mul_im, Complex.mul_re, Complex.add_re, Complex.add_im,
                     Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im,
                     mul_zero, mul_one, zero_mul, sub_zero, add_zero]
          ring
        simp_rw [hterm, ← Finset.mul_sum]
        ring
      rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply, hre, him]
      rcases hsgn with rfl | rfl <;> ring
    refine ⟨?_, ?_⟩
    · intro hGτ
      have hcomplex : ∀ a : Fin L → ℂ,
          0 < c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ∧
          c * (τ ^ (2 * L) / ((L + 1 : ℕ) : ℝ)) ≤
            ∑ k : Fin r, w k *
              ‖1 - ∑ l : Fin L, a l *
                Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))‖ ^ 2 := by
        intro a
        obtain ⟨b, hpoly, hnorm_b⟩ := hreexpand a
        have hcoerc := hpsd_coerc Gτ c hGτ b
        have hfloor := mul_le_mul_of_nonneg_left (hCS b hnorm_b) (le_of_lt hc)
        have hgram_eq :
            (star b ⬝ᵥ Gτ *ᵥ b).re =
            ∑ k : Fin r, w k *
              ‖1 - ∑ l : Fin L, a l *
                Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))‖ ^ 2 := by
          have hdot := hquad_gen w Y b
          change (star b ⬝ᵥ Gτ *ᵥ b) = _ at hdot
          rw [hdot, Complex.re_sum]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Complex.ofReal_re]
          let zk : ℂ := Complex.exp (-(Complex.I * ((ω k : ℂ) * (τ : ℂ))))
          have hpoly_k := hpoly zk
          have hpow_l : ∀ l : Fin L,
              zk ^ (l.1 + 1) =
              Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) := by
            intro l; dsimp only [zk]; rw [← Complex.exp_nat_mul]; congr 1; ring
          have hsum_k :
              ∑ j : Fin (L + 1), b j * (Y k) ^ j.1 =
              1 - ∑ l : Fin L, a l *
                Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) := by
            rw [← hpoly_k]; congr 1
            refine Finset.sum_congr rfl fun l _ => by rw [hpow_l l]
          rw [hsum_k]
        refine ⟨mul_pos hc hfloor_pos, ?_⟩
        linarith
      refine ⟨hcomplex, fun a => ?_⟩
      obtain ⟨hpos, hle⟩ := hcomplex (fun l => (a l : ℂ))
      have hpeq := hpred_eq_sign a (-1) (Or.inr rfl)
      have hrew :
          (∑ k : Fin r, w k *
            ‖1 - ∑ l : Fin L, (a l : ℂ) *
              Complex.exp (((-1 : ℝ) : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))‖ ^ 2) =
          ∑ k : Fin r, w k *
            ‖1 - ∑ l : Fin L, (a l : ℂ) *
              Complex.exp (-(Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ))))‖ ^ 2 := by
        refine Finset.sum_congr rfl fun k _ => by simp
      rw [hpeq, hrew]
      exact ⟨hpos, hle⟩
    · intro hGτSym a
      obtain ⟨b, hpoly, hnorm_b⟩ := hreexpand (fun l => (a l : ℂ))
      have hcoerc := hpsd_coerc GτSym c hGτSym b
      have hfloor := mul_le_mul_of_nonneg_left (hCS b hnorm_b) (le_of_lt hc)
      have hsplit : GτSym =
          (Matrix.of fun j m : Fin (L + 1) =>
            ∑ k : Fin r, ((w k / 2 : ℝ) : ℂ) * starRingEnd ℂ ((Y k) ^ j.1) * (Y k) ^ m.1) +
          (Matrix.of fun j m : Fin (L + 1) =>
            ∑ k : Fin r, ((w k / 2 : ℝ) : ℂ) * starRingEnd ℂ ((Ym k) ^ j.1) * (Ym k) ^ m.1) := by
        ext j m
        simp only [GτSym, Matrix.add_apply, Matrix.of_apply, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun k _ => by ring
      have hdot_sym :
          (star b ⬝ᵥ GτSym *ᵥ b).re = predErrorSq w ω τ a := by
        rw [hsplit, Matrix.add_mulVec, dotProduct_add,
            hquad_gen (fun k => w k / 2) Y b, hquad_gen (fun k => w k / 2) Ym b,
            Complex.add_re, Complex.re_sum, Complex.re_sum]
        have hp_re :
            ∑ k : Fin r, (((w k / 2 * ‖∑ j : Fin (L + 1), b j * (Y k) ^ j.1‖ ^ 2 : ℝ) : ℂ)).re =
            predErrorSq w ω τ a / 2 := by
          rw [hpred_eq_sign a (-1) (Or.inr rfl), Finset.sum_div]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Complex.ofReal_re]
          let zk : ℂ := Complex.exp (-(Complex.I * ((ω k : ℂ) * (τ : ℂ))))
          have hpoly_k := hpoly zk
          have hpow_l : ∀ l : Fin L,
              zk ^ (l.1 + 1) =
              Complex.exp (((-1 : ℝ) : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) := by
            intro l; dsimp only [zk]; rw [← Complex.exp_nat_mul]; congr 1; push_cast; ring
          have hsum_k :
              ∑ j : Fin (L + 1), b j * (Y k) ^ j.1 =
              1 - ∑ l : Fin L, (a l : ℂ) *
                Complex.exp (((-1 : ℝ) : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) := by
            rw [← hpoly_k]; congr 1
            refine Finset.sum_congr rfl fun l _ => by rw [hpow_l l]
          rw [hsum_k]; ring
        have hm_re :
            ∑ k : Fin r, (((w k / 2 * ‖∑ j : Fin (L + 1), b j * (Ym k) ^ j.1‖ ^ 2 : ℝ) : ℂ)).re =
            predErrorSq w ω τ a / 2 := by
          rw [hpred_eq_sign a 1 (Or.inl rfl), Finset.sum_div]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Complex.ofReal_re]
          let zk : ℂ := Complex.exp (Complex.I * ((ω k : ℂ) * (τ : ℂ)))
          have hpoly_k := hpoly zk
          have hpow_l : ∀ l : Fin L,
              zk ^ (l.1 + 1) =
              Complex.exp (((1 : ℝ) : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) := by
            intro l; dsimp only [zk]; rw [← Complex.exp_nat_mul]; congr 1; push_cast; ring
          have hsum_k :
              ∑ j : Fin (L + 1), b j * (Ym k) ^ j.1 =
              1 - ∑ l : Fin L, (a l : ℂ) *
                Complex.exp (((1 : ℝ) : ℂ) * (Complex.I * (((l.1 + 1 : ℕ) : ℂ) * (ω k : ℂ) * (τ : ℂ)))) := by
            rw [← hpoly_k]; congr 1
            refine Finset.sum_congr rfl fun l _ => by rw [hpow_l l]
          rw [hsum_k]; ring
        rw [hp_re, hm_re]
        ring
      refine ⟨mul_pos hc hfloor_pos, ?_⟩
      linarith
  · -- (4) Explicit L = 1, r = 1 non-vacuity contrast
    intro y1 ym1 G1 G1Sym
    have hG1_det : G1.det = 0 := by
      simp [G1, Matrix.det_fin_two]
      ring
    have hG1_not_coerc : ∀ c : ℝ, 0 < c →
        ¬ (G1 - (c : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)).PosSemidef := by
      intro c hc hpsd
      let v : Fin 2 → ℂ := ![-y1, 1]
      have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hpsd).2 v
      have hre := (Complex.le_def.mp hnn).1
      have hGv : G1 *ᵥ v = 0 := by
        funext i; fin_cases i <;>
          simp [G1, v, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
      rw [Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, hGv, zero_sub,
          dotProduct_neg, dotProduct_smul, smul_eq_mul] at hre
      have hdot_v : star v ⬝ᵥ v = ((‖y1‖ ^ 2 + 1 : ℝ) : ℂ) := by
        simp only [v, dotProduct, Fin.sum_univ_two, Pi.star_apply, Complex.star_def,
                   Matrix.cons_val_zero, Matrix.cons_val_one, map_neg, map_one, neg_mul_neg, mul_one]
        rw [mul_comm (starRingEnd ℂ y1), Complex.mul_conj, Complex.normSq_eq_norm_sq]
        push_cast; ring
      rw [hdot_v, ← Complex.ofReal_mul, Complex.neg_re, Complex.ofReal_re, Complex.zero_re] at hre
      have hpos : 0 < c * (‖y1‖ ^ 2 + 1) := mul_pos hc (by positivity)
      linarith
    have hτ_ne : τ ≠ 0 := ne_of_gt hτ_pos
    have hτc_ne : (τ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hτ_ne
    have hy1_eq : y1 = (((Real.cos τ - 1) / τ : ℝ) : ℂ) - (((Real.sin τ / τ : ℝ) : ℂ) * Complex.I) := by
      dsimp only [y1]
      have hexp : Complex.exp (-(Complex.I * (τ : ℂ))) =
          (Real.cos τ : ℂ) - (Real.sin τ : ℂ) * Complex.I := by
        have harg : -(Complex.I * (τ : ℂ)) = ((-τ : ℝ) : ℂ) * Complex.I := by push_cast; ring
        rw [harg, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
            Real.cos_neg, Real.sin_neg, Complex.ofReal_neg]
        ring
      rw [hexp]; push_cast; field_simp [hτc_ne]; ring
    have hym1_eq : ym1 = (((Real.cos τ - 1) / τ : ℝ) : ℂ) + (((Real.sin τ / τ : ℝ) : ℂ) * Complex.I) := by
      dsimp only [ym1]
      have hexp : Complex.exp (Complex.I * (τ : ℂ)) =
          (Real.cos τ : ℂ) + (Real.sin τ : ℂ) * Complex.I := by
        rw [mul_comm, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
      rw [hexp]; push_cast; field_simp [hτc_ne]; ring
    let b1 : ℝ := (Real.cos τ - 1) / τ
    let d1 : ℝ := 2 * (1 - Real.cos τ) / τ ^ 2
    have hG1Sym_eq : G1Sym = !![(1 : ℂ), (b1 : ℂ); (b1 : ℂ), (d1 : ℂ)] := by
      ext i j; fin_cases i <;> fin_cases j
      · simp [G1Sym]; ring
      · simp only [G1Sym, Matrix.of_apply, pow_zero, pow_one, map_one, one_mul]
        rw [hy1_eq, hym1_eq]; dsimp only [b1]
        simp only [Matrix.cons_val', Matrix.cons_val_fin_one]
        push_cast; ring
      · simp only [G1Sym, Matrix.of_apply, pow_zero, pow_one, mul_one]
        rw [hy1_eq, hym1_eq]
        simp only [map_sub, map_add, map_mul, Complex.conj_ofReal, Complex.conj_I,
          Matrix.cons_val', Matrix.cons_val_fin_one]
        dsimp only [b1]; push_cast; ring
      · simp only [G1Sym, Matrix.of_apply, pow_one]
        rw [hy1_eq, hym1_eq]
        simp only [map_sub, map_add, map_mul, Complex.conj_ofReal, Complex.conj_I,
          Matrix.cons_val', Matrix.cons_val_fin_one]
        have hcs : Real.cos τ ^ 2 + Real.sin τ ^ 2 = 1 := Real.cos_sq_add_sin_sq τ
        have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
        dsimp only [d1]
        have hcalc :
            ((1 / 2 : ℝ) : ℂ) *
              (((((Real.cos τ - 1) / τ : ℝ) : ℂ) - (((Real.sin τ / τ : ℝ) : ℂ) * -Complex.I)) *
                ((((Real.cos τ - 1) / τ : ℝ) : ℂ) - (((Real.sin τ / τ : ℝ) : ℂ) * Complex.I)) +
               ((((Real.cos τ - 1) / τ : ℝ) : ℂ) + (((Real.sin τ / τ : ℝ) : ℂ) * -Complex.I)) *
                ((((Real.cos τ - 1) / τ : ℝ) : ℂ) + (((Real.sin τ / τ : ℝ) : ℂ) * Complex.I))) =
            ((((Real.cos τ - 1) / τ) ^ 2 + (Real.sin τ / τ) ^ 2 : ℝ) : ℂ) := by
          simp only [Complex.ofReal_add, Complex.ofReal_pow, Complex.ofReal_div, Complex.ofReal_one,
                     Complex.ofReal_ofNat]
          linear_combination -(((Real.sin τ : ℂ) / (τ : ℂ)) ^ 2) * hI2
        rw [hcalc]
        congr 1
        field_simp [hτ_ne]
        nlinarith [hcs]
    have hdet_real : 1 * d1 - b1 ^ 2 = (Real.sin τ / τ) ^ 2 := by
      dsimp only [d1, b1]
      have hcs : Real.cos τ ^ 2 + Real.sin τ ^ 2 = 1 := Real.cos_sq_add_sin_sq τ
      field_simp [hτ_ne]
      linarith
    have hG1Sym_det : G1Sym.det = (((Real.sin τ / τ) ^ 2 : ℝ) : ℂ) := by
      rw [hG1Sym_eq, ← hdet_real]
      simp only [Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
                 Matrix.cons_val_one, Matrix.cons_val_fin_one]
      push_cast; ring
    have hsin_pos : 0 < Real.sin τ :=
      Real.sin_pos_of_pos_of_lt_pi hτ_pos (by linarith [Real.two_le_pi])
    have hdet_pos : 0 < 1 * d1 - b1 ^ 2 := by rw [hdet_real]; positivity
    have hd1_pos : 0 < d1 := by nlinarith [sq_nonneg b1]
    let c0 : ℝ := (1 * d1 - b1 ^ 2) / (1 + d1)
    have hc0_pos : 0 < c0 := div_pos hdet_pos (by linarith)
    have h1mc0_pos : 0 < 1 - c0 := by
      dsimp only [c0]
      have h1 : 1 - (1 * d1 - b1 ^ 2) / (1 + d1) = (1 + b1 ^ 2) / (1 + d1) := by
        field_simp [ne_of_gt (by linarith : 0 < 1 + d1)]; ring
      rw [h1]; positivity
    have hdisc_pos : 0 < (1 - c0) * (d1 - c0) - b1 ^ 2 := by
      have hid : (1 - c0) * (d1 - c0) - b1 ^ 2 = c0 ^ 2 := by
        dsimp only [c0]
        field_simp [ne_of_gt (by linarith : 0 < 1 + d1)]
        ring
      rw [hid]; exact sq_pos_of_pos hc0_pos
    refine ⟨hG1_det, hG1_not_coerc, hG1Sym_det, c0, hc0_pos, ?_⟩
    set M := G1Sym - (c0 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)
    have hM_eq : M = !![((1 - c0 : ℝ) : ℂ), (b1 : ℂ); (b1 : ℂ), ((d1 - c0 : ℝ) : ℂ)] := by
      dsimp only [M]; rw [hG1Sym_eq]
      ext i j; fin_cases i <;> fin_cases j <;> simp
    have hHerm : M.IsHermitian := by
      rw [hM_eq]; ext i j; fin_cases i <;> fin_cases j <;> simp
    refine Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHerm, fun v => ?_⟩
    have hre_id :
        (1 - c0) * (star v ⬝ᵥ M *ᵥ v).re =
        ((1 - c0) * (v 0).re + b1 * (v 1).re) ^ 2 +
        ((1 - c0) * (v 0).im + b1 * (v 1).im) ^ 2 +
        ((1 - c0) * (d1 - c0) - b1 ^ 2) * ((v 1).re ^ 2 + (v 1).im ^ 2) := by
      rw [hM_eq]
      simp [dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      ring
    have him_zero : (star v ⬝ᵥ M *ᵥ v).im = 0 := by
      rw [hM_eq]
      simp [dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      ring
    refine Complex.le_def.mpr ⟨?_, by rw [Complex.zero_im, him_zero]⟩
    simp only [Complex.zero_re]
    have hprod_nn : 0 ≤ (1 - c0) * (star v ⬝ᵥ M *ᵥ v).re := by
      rw [hre_id]
      have h1 : 0 ≤ ((1 - c0) * (v 0).re + b1 * (v 1).re) ^ 2 := sq_nonneg _
      have h2 : 0 ≤ ((1 - c0) * (v 0).im + b1 * (v 1).im) ^ 2 := sq_nonneg _
      have h3 : 0 ≤ ((1 - c0) * (d1 - c0) - b1 ^ 2) * ((v 1).re ^ 2 + (v 1).im ^ 2) :=
        mul_nonneg (le_of_lt hdisc_pos) (add_nonneg (sq_nonneg _) (sq_nonneg _))
      linarith
    nlinarith

end OSTQD_MATRIX_KMS_HSMI
