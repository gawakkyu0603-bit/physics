import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_BGIND_IKKT_COSMO.ThermalCosmoScalingAndBootstrapDuality

Machine-checked analytic, symmetry, and optimization-duality cores for conditional fixed-`T`
thermal matrix cosmology scaling separation, `O(N)/Sp(N)` orientifold `Z_2` Polyakov-moment
parity, exact massless Level-3 bootstrap bounds, finite-dimensional SDP weak duality, Sylvester
leading-principal-minor positive-definiteness certification, and analytical supercritical
unboundedness of the closed 6-variable relaxation:

1. **Conditional Fixed-`T` Thermal Scaling Identity and Target-Exponent Separation**:
   Exact equivalence `n_s - 1 = 2 - α ↔ α = 3 - n_s`, and constant arithmetic separation ratios
   from the Planck 2018 target `α_obs = 2.0351 ± 0.0042` for `α ∈ {8, 7, 4, 3, 0}`.
2. **`O(N)/Sp(N)` Orientifold `Z_2` Polyakov-Moment Parity**:
   Under angle reflection `θ ↦ π - θ`, every even Polyakov moment `P_{2k}` is invariant while
   every odd moment `P_{2k+1}` flips sign, showing why `O(1/N)` orientifold terms coupling solely
   to `P_{2k}` leave the free 9-boson Hagedorn threshold `T_c = T_H = 1 / ln 9` unchanged on
   reflection-symmetric eigenvalue distributions.
3. **Exact Massless Level-3 Matrix Bootstrap Lower Bounds**:
   From the Level-3 PSD + Schwinger-Dyson inequalities `x_2 (4 x_2 + 14 y_2) ≥ 1` and
   `y_2 (6 x_2 + 12 y_2) ≥ 1` (`x_2, y_2 ≥ 0`), exact sum-of-squares completion proves
   `3 x_2 + 7 y_2 ≥ 10 / √18` (with equality iff `x_2 = y_2 = 1 / √18`), `SO(10)` symmetry
   (`x_2 = y_2`) gives `x_2 ≥ 1 / √18`, while without `SO(10)` the individual infimum of `x_2`
   is strictly `0`.
4. **General Finite-Dimensional SDP Weak Duality, Sylvester PD Criteria, and Supercritical Runaway**:
   Machine-checked conic weak duality over `Matrix.PosSemidef`, exact sum-of-squares proofs of
   the `2 × 2` and `3 × 3` Sylvester leading-principal-minor positive-definiteness criteria used
   to certify zero-residual rational dual matrices, and `supercritical_sixvar_unbounded_family_posdef`
   certifying strict positive-definiteness of the closed-form supercritical runaway curve for all
   `Ω > 0` and `t ≥ 1`.
-/

open scoped BigOperators Matrix
open Matrix

namespace OSTQD_BGIND_IKKT_COSMO

/-! ### Part 1: Thermal Matrix Cosmology Scaling Identity and Planck Separation -/

/-- Conditional fixed-`T` thermal scaling equivalence `n_s - 1 = 2 - α ↔ α = 3 - n_s` and
    constant arithmetic target-separation ratios relative to Planck 2018
    (`n_s = 0.9649 ± 0.0042`, `α_obs = 2.0351 ± 0.0042`) for `α ∈ {8, 7, 4, 3, 0}`. -/
theorem thermal_cosmo_scaling_and_planck_separation (ns alpha : ℝ) :
    (ns - 1 = 2 - alpha ↔ alpha = 3 - ns) ∧
    let aObs : ℝ := 3 - 0.9649
    let sig : ℝ := 0.0042
    (|(8 : ℝ) - aObs| / sig > 1419 ∧
     |(7 : ℝ) - aObs| / sig > 1181 ∧
     |(4 : ℝ) - aObs| / sig > 467 ∧
     |(3 : ℝ) - aObs| / sig > 229 ∧
     |(0 : ℝ) - aObs| / sig > 484) := by
  constructor
  · constructor <;> intro h <;> linarith
  · norm_num

/-! ### Part 2: `O(N)/Sp(N)` Orientifold `Z_2` Polyakov-Moment Parity -/

/-- Polyakov moment `P_n(w, θ) = ∑_i w_i cos(n θ_i)` of a discrete holonomy distribution. -/
noncomputable def polyakovMoment {M : ℕ} (w θ : Fin M → ℝ) (n : ℕ) : ℝ :=
  ∑ i : Fin M, w i * Real.cos ((n : ℝ) * θ i)

private lemma cos_nat_mul_pi_local (n : ℕ) : Real.cos ((n : ℝ) * Real.pi) = (-1 : ℝ) ^ n := by
  induction n with
  | zero => simp
  | succ m ih =>
      rw [Nat.cast_succ, add_mul, one_mul, Real.cos_add_pi, ih, pow_succ]
      ring

private lemma sin_nat_mul_pi_local (n : ℕ) : Real.sin ((n : ℝ) * Real.pi) = 0 := by
  induction n with
  | zero => simp
  | succ m ih =>
      rw [Nat.cast_succ, add_mul, one_mul, Real.sin_add_pi, ih, neg_zero]

/-- Exact `Z_2` orientifold reflection parity (`θ ↦ π - θ`) of Polyakov moments:
    every even moment `P_{2k}` is strictly invariant, while every odd moment `P_{2k+1}`
    flips sign. Consequently, any `Z_2`-symmetric confined distribution (`P_n(θ') = P_n(θ)`)
    has all odd Polyakov moments vanishing identically (`P_{2k+1} = 0`), decoupling the
    `O(1/N)` orientifold terms (which depend only on `P_{2k}`) from the linear `P_1`
    deconfinement instability at `T_c = T_H`. -/
theorem orientifold_z2_polyakov_moment_parity {M : ℕ} (w θ : Fin M → ℝ) (k : ℕ) :
    let θ' : Fin M → ℝ := fun i => Real.pi - θ i
    polyakovMoment w θ' (2 * k) = polyakovMoment w θ (2 * k) ∧
    polyakovMoment w θ' (2 * k + 1) = -polyakovMoment w θ (2 * k + 1) ∧
    (polyakovMoment w θ' (2 * k + 1) = polyakovMoment w θ (2 * k + 1) →
      polyakovMoment w θ (2 * k + 1) = 0) := by
  intro θ'
  have hEven : polyakovMoment w θ' (2 * k) = polyakovMoment w θ (2 * k) := by
    unfold polyakovMoment
    refine Finset.sum_congr rfl fun i _ => ?_
    apply congrArg (w i * ·)
    dsimp only [θ']
    rw [mul_sub, Real.cos_sub, cos_nat_mul_pi_local, sin_nat_mul_pi_local]
    have hpow : (-1 : ℝ) ^ (2 * k) = 1 := by
      rw [pow_mul]
      norm_num
    rw [hpow, one_mul, zero_mul, add_zero]
  have hOdd : polyakovMoment w θ' (2 * k + 1) = -polyakovMoment w θ (2 * k + 1) := by
    unfold polyakovMoment
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← mul_neg]
    apply congrArg (w i * ·)
    dsimp only [θ']
    rw [mul_sub, Real.cos_sub, cos_nat_mul_pi_local, sin_nat_mul_pi_local]
    have hpow : (-1 : ℝ) ^ (2 * k + 1) = -1 := by
      rw [pow_succ, pow_mul]
      norm_num
    rw [hpow, neg_one_mul, zero_mul, add_zero]
  refine ⟨hEven, hOdd, ?_⟩
  intro hsym
  linarith

/-! ### Part 3: Exact Massless Level-3 Matrix Bootstrap Lower Bounds -/

/-- Exact massless Level-3 bootstrap bounds via sum-of-squares completion:
    1. From `x_2, y_2 ≥ 0`, `x_2 (4 x_2 + 14 y_2) ≥ 1`, and `y_2 (6 x_2 + 12 y_2) ≥ 1`,
       the exact SOS identity
         `(9/5)(3 x_2 + 7 y_2)² - [3 x_2 (4 x_2 + 14 y_2) + 7 y_2 (6 x_2 + 12 y_2)] = (21/5)(x_2 - y_2)² ≥ 0`
       forces `3 x_2 + 7 y_2 ≥ 10 / √18`;
    2. Under `SO(10)` symmetry (`x_2 = y_2`), `x_2 ≥ 1 / √18`;
    3. Under `SO(3) × SO(7)` alone, for every `ε > 0` there exist feasible `x_2, y_2 > 0`
       with `x_2 < ε` (proving the exact infimum of individual `x_2` is `0`). -/
theorem massless_bootstrap_level3_lower_bounds :
    (∀ x2 y2 : ℝ, 0 ≤ x2 → 0 ≤ y2 →
      1 ≤ x2 * (4 * x2 + 14 * y2) → 1 ≤ y2 * (6 * x2 + 12 * y2) →
      10 / Real.sqrt 18 ≤ 3 * x2 + 7 * y2) ∧
    (∀ x2 : ℝ, 0 ≤ x2 → 1 ≤ x2 * (4 * x2 + 14 * x2) → 1 / Real.sqrt 18 ≤ x2) ∧
    (∀ eps : ℝ, 0 < eps → ∃ x2 y2 : ℝ,
      0 < x2 ∧ 0 < y2 ∧ x2 < eps ∧
      1 ≤ x2 * (4 * x2 + 14 * y2) ∧ 1 ≤ y2 * (6 * x2 + 12 * y2)) := by
  have hs18_pos : 0 < Real.sqrt 18 := Real.sqrt_pos.mpr (by norm_num)
  have hs18_sq : (Real.sqrt 18) ^ 2 = 18 := Real.sq_sqrt (by norm_num)
  refine ⟨?_, ?_, ?_⟩
  · intro x2 y2 hx hy h1 h2
    have hsum : (10 : ℝ) ≤ 3 * (x2 * (4 * x2 + 14 * y2)) + 7 * (y2 * (6 * x2 + 12 * y2)) := by
      linarith
    have hsos :
        (9 / 5 : ℝ) * (3 * x2 + 7 * y2) ^ 2 -
        (3 * (x2 * (4 * x2 + 14 * y2)) + 7 * (y2 * (6 * x2 + 12 * y2))) =
        (21 / 5 : ℝ) * (x2 - y2) ^ 2 := by ring
    have hsq : (10 / Real.sqrt 18) ^ 2 ≤ (3 * x2 + 7 * y2) ^ 2 := by
      rw [div_pow, hs18_sq]
      nlinarith [sq_nonneg (x2 - y2)]
    have hnn : 0 ≤ 3 * x2 + 7 * y2 := by linarith
    nlinarith [sq_nonneg ((3 * x2 + 7 * y2) - 10 / Real.sqrt 18)]
  · intro x2 hx h1
    have hsq : (1 / Real.sqrt 18) ^ 2 ≤ x2 ^ 2 := by
      rw [div_pow, one_pow, hs18_sq]
      nlinarith
    nlinarith [sq_nonneg (x2 - 1 / Real.sqrt 18)]
  · intro eps heps
    let y2 : ℝ := max 1 (1 / (7 * eps))
    let x2 : ℝ := 1 / (14 * y2)
    have hy_ge1 : 1 ≤ y2 := le_max_left _ _
    have hy_pos : 0 < y2 := by linarith
    have hx_pos : 0 < x2 := by positivity
    have hx_lt : x2 < eps := by
      have hy_ge : 1 / (7 * eps) ≤ y2 := le_max_right _ _
      have h1 : 1 ≤ y2 * (7 * eps) := (div_le_iff₀ (by positivity : 0 < 7 * eps)).mp hy_ge
      dsimp only [x2]
      rw [div_lt_iff₀ (by positivity : 0 < 14 * y2)]
      nlinarith
    refine ⟨x2, y2, hx_pos, hy_pos, hx_lt, ?_, ?_⟩
    · have hprod : x2 * (14 * y2) = 1 := by
        dsimp only [x2]
        field_simp [ne_of_gt hy_pos]
      nlinarith [sq_nonneg x2]
    · nlinarith

/-! ### Part 4: Finite-Dimensional SDP Weak Duality & Exact Sylvester PD Criteria -/

private lemma posSemidef_trace_mul_nonneg {r : ℕ}
    {A B : Matrix (Fin r) (Fin r) ℝ} (hA : A.PosSemidef) (hB : B.PosSemidef) :
    0 ≤ (A * B).trace := by
  let U : Matrix (Fin r) (Fin r) ℝ := (hA.isHermitian.eigenvectorUnitary : Matrix (Fin r) (Fin r) ℝ)
  have hspec : A = U * Matrix.diagonal hA.isHermitian.eigenvalues * U.conjTranspose := by
    have hs := hA.isHermitian.spectral_theorem
    simpa [U, Unitary.conjStarAlgAut_apply, Function.comp_def, Matrix.star_eq_conjTranspose] using hs
  have hconj : (U.conjTranspose * B * U).PosSemidef := by
    have h := hB.mul_mul_conjTranspose_same U.conjTranspose
    simpa [Matrix.conjTranspose_conjTranspose] using h
  have htr : (A * B).trace =
      ∑ i : Fin r, hA.isHermitian.eigenvalues i * (U.conjTranspose * B * U) i i := by
    conv_lhs => rw [hspec]
    calc
      (U * Matrix.diagonal hA.isHermitian.eigenvalues * U.conjTranspose * B).trace
          = (Matrix.diagonal hA.isHermitian.eigenvalues * (U.conjTranspose * B * U)).trace := by
              rw [Matrix.mul_assoc, Matrix.mul_assoc, Matrix.trace_mul_comm U]
              simp only [Matrix.mul_assoc]
      _ = ∑ i : Fin r, hA.isHermitian.eigenvalues i * (U.conjTranspose * B * U) i i := by
            simp [Matrix.trace, Matrix.diag_apply, Matrix.diagonal_mul]
  rw [htr]
  exact Finset.sum_nonneg fun i _ =>
    mul_nonneg (hA.eigenvalues_nonneg i) (hconj.diag_nonneg)

/-- General finite-dimensional semidefinite programming weak duality:
    for any primal `x : Fin n → ℝ` satisfying affine equalities `∑_k A_{ik} x_k = b_i` and
    LMI feasibility `M(x) = F_0 + ∑_k x_k F_k ⪰ 0`, and any dual `(y, Z)` with `Z ⪰ 0` and
    slack `s_k = c_k - ∑_i A_{ik} y_i - Tr(Z F_k)` satisfying `∑_k s_k x_k ≥ 0`
    (covering both equality `s_k = 0` for free variables and `s_k ≥ 0, x_k ≥ 0` for
    non-negative variables), the primal objective is bounded below by the dual value:
      `∑_k c_k x_k ≥ ∑_i b_i y_i - Tr(Z F_0)`. -/
theorem finite_dim_sdp_weak_duality {n m r : ℕ}
    (c x : Fin n → ℝ) (A : Matrix (Fin m) (Fin n) ℝ) (b y : Fin m → ℝ)
    (F0 : Matrix (Fin r) (Fin r) ℝ) (F : Fin n → Matrix (Fin r) (Fin r) ℝ)
    (Z : Matrix (Fin r) (Fin r) ℝ)
    (hAff : ∀ i : Fin m, ∑ k : Fin n, A i k * x k = b i)
    (hPrimalPSD : (F0 + ∑ k : Fin n, x k • F k).PosSemidef)
    (hDualPSD : Z.PosSemidef)
    (hSlack : 0 ≤ ∑ k : Fin n,
      (c k - (∑ i : Fin m, A i k * y i) - (Z * F k).trace) * x k) :
    (∑ i : Fin m, b i * y i) - (Z * F0).trace ≤ ∑ k : Fin n, c k * x k := by
  have htr_nonneg : 0 ≤ (Z * (F0 + ∑ k : Fin n, x k • F k)).trace :=
    posSemidef_trace_mul_nonneg hDualPSD hPrimalPSD
  have htr_expand :
      (Z * (F0 + ∑ k : Fin n, x k • F k)).trace =
      (Z * F0).trace + ∑ k : Fin n, (Z * F k).trace * x k := by
    rw [Matrix.mul_add, Matrix.trace_add, Matrix.mul_sum, Matrix.trace_sum]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, mul_comm]
  have hbilin :
      ∑ k : Fin n, (∑ i : Fin m, A i k * y i) * x k = ∑ i : Fin m, b i * y i := by
    calc
      ∑ k : Fin n, (∑ i : Fin m, A i k * y i) * x k
          = ∑ k : Fin n, ∑ i : Fin m, (A i k * x k) * y i := by
              refine Finset.sum_congr rfl fun k _ => ?_
              rw [Finset.sum_mul]
              refine Finset.sum_congr rfl fun i _ => by ring
      _ = ∑ i : Fin m, ∑ k : Fin n, (A i k * x k) * y i := Finset.sum_comm
      _ = ∑ i : Fin m, (∑ k : Fin n, A i k * x k) * y i := by
              refine Finset.sum_congr rfl fun i _ => (Finset.sum_mul _ _ _).symm
      _ = ∑ i : Fin m, b i * y i := by
              refine Finset.sum_congr rfl fun i _ => by rw [hAff i]
  have hsplit :
      ∑ k : Fin n, (c k - (∑ i : Fin m, A i k * y i) - (Z * F k).trace) * x k =
      (∑ k : Fin n, c k * x k) - (∑ i : Fin m, b i * y i) -
      ∑ k : Fin n, (Z * F k).trace * x k := by
    calc
      ∑ k : Fin n, (c k - (∑ i : Fin m, A i k * y i) - (Z * F k).trace) * x k
          = ∑ k : Fin n,
              (c k * x k - (∑ i : Fin m, A i k * y i) * x k - (Z * F k).trace * x k) := by
                refine Finset.sum_congr rfl fun k _ => by ring
      _ = (∑ k : Fin n, c k * x k) - (∑ k : Fin n, (∑ i : Fin m, A i k * y i) * x k) -
            (∑ k : Fin n, (Z * F k).trace * x k) := by
              simp only [Finset.sum_sub_distrib]
      _ = (∑ k : Fin n, c k * x k) - (∑ i : Fin m, b i * y i) -
            ∑ k : Fin n, (Z * F k).trace * x k := by rw [hbilin]
  rw [htr_expand] at htr_nonneg
  rw [hsplit] at hSlack
  linarith

/-- Exact Sylvester `2 × 2` leading-principal-minor criterion via sum of squares:
    any real symmetric `2 × 2` matrix with `m_1 > 0` and `m_2 = det > 0` is strictly positive
    definite (`0 < vᵀ M v` for all `v ≠ 0`) and satisfies `M.PosSemidef`. -/
theorem sylvester_2x2_posdef (a b d : ℝ) (ha : 0 < a) (hdet : 0 < a * d - b ^ 2) :
    let M : Matrix (Fin 2) (Fin 2) ℝ := !![a, b; b, d]
    M.PosSemidef ∧
    (∀ v : Fin 2 → ℝ, 0 ≤ dotProduct v (M.mulVec v)) ∧
    (∀ v : Fin 2 → ℝ, v ≠ 0 → 0 < dotProduct v (M.mulVec v)) := by
  intro M
  have hquad : ∀ v : Fin 2 → ℝ,
      a * dotProduct v (M.mulVec v) = (a * v 0 + b * v 1) ^ 2 + (a * d - b ^ 2) * (v 1) ^ 2 := by
    intro v
    simp [M, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
    ring
  have hnn_all : ∀ v : Fin 2 → ℝ, 0 ≤ dotProduct v (M.mulVec v) := by
    intro v
    have hnn : 0 ≤ a * dotProduct v (M.mulVec v) := by
      rw [hquad v]
      positivity
    nlinarith
  have hHerm : M.IsHermitian := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [M]
  have hpsd : M.PosSemidef :=
    Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHerm, fun v => by
      simpa [star_trivial] using hnn_all v⟩
  refine ⟨hpsd, hnn_all, ?_⟩
  intro v hv
  have hpos_rhs : 0 < a * dotProduct v (M.mulVec v) := by
    rw [hquad v]
    by_cases hv1 : v 1 = 0
    · have hv0 : v 0 ≠ 0 := by
        intro h0
        apply hv
        ext i
        fin_cases i <;> assumption
      have hsq0 : 0 < (a * v 0) ^ 2 := sq_pos_of_ne_zero (mul_ne_zero (ne_of_gt ha) hv0)
      rw [hv1]
      nlinarith
    · have hsq1 : 0 < (v 1) ^ 2 := sq_pos_of_ne_zero hv1
      nlinarith [sq_nonneg (a * v 0 + b * v 1)]
  nlinarith

/-- Exact Sylvester `3 × 3` leading-principal-minor criterion via nested sum of squares:
    any real symmetric `3 × 3` matrix with `minor1 = a > 0`, `minor2 = a d - b² > 0`, and
    `minor3 = det(M) > 0` is strictly positive definite (`0 < vᵀ M v` for all `v ≠ 0`)
    and satisfies `M.PosSemidef`. -/
theorem sylvester_3x3_posdef (a b c d e f : ℝ)
    (hmin1 : 0 < a) (hmin2 : 0 < a * d - b ^ 2)
    (hmin3 : 0 < a * (d * f - e ^ 2) - b * (b * f - c * e) + c * (b * e - c * d)) :
    let M : Matrix (Fin 3) (Fin 3) ℝ := !![a, b, c; b, d, e; c, e, f]
    M.PosSemidef ∧
    (∀ v : Fin 3 → ℝ, 0 ≤ dotProduct v (M.mulVec v)) ∧
    (∀ v : Fin 3 → ℝ, v ≠ 0 → 0 < dotProduct v (M.mulVec v)) := by
  intro M
  let minor2 : ℝ := a * d - b ^ 2
  let minor3 : ℝ := a * (d * f - e ^ 2) - b * (b * f - c * e) + c * (b * e - c * d)
  have hquad : ∀ v : Fin 3 → ℝ,
      a * minor2 * dotProduct v (M.mulVec v) =
        minor2 * (a * v 0 + b * v 1 + c * v 2) ^ 2 +
        (minor2 * v 1 + (a * e - b * c) * v 2) ^ 2 +
        a * minor3 * (v 2) ^ 2 := by
    intro v
    dsimp only [M, minor2, minor3]
    simp [dotProduct, Matrix.mulVec, Fin.sum_univ_three]
    ring
  have hamin2 : 0 < a * minor2 := mul_pos hmin1 hmin2
  have hnn_all : ∀ v : Fin 3 → ℝ, 0 ≤ dotProduct v (M.mulVec v) := by
    intro v
    have hnn : 0 ≤ a * minor2 * dotProduct v (M.mulVec v) := by
      rw [hquad v]
      have t1 : 0 ≤ minor2 * (a * v 0 + b * v 1 + c * v 2) ^ 2 := by positivity
      have t2 : 0 ≤ (minor2 * v 1 + (a * e - b * c) * v 2) ^ 2 := sq_nonneg _
      have t3 : 0 ≤ a * minor3 * (v 2) ^ 2 := by positivity
      linarith
    nlinarith
  have hHerm : M.IsHermitian := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [M]
  have hpsd : M.PosSemidef :=
    Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHerm, fun v => by
      simpa [star_trivial] using hnn_all v⟩
  refine ⟨hpsd, hnn_all, ?_⟩
  intro v hv
  have hpos : 0 < a * minor2 * dotProduct v (M.mulVec v) := by
    rw [hquad v]
    by_cases hv2 : v 2 ≠ 0
    · have h3 : 0 < a * minor3 * (v 2) ^ 2 :=
        mul_pos (mul_pos hmin1 hmin3) (sq_pos_of_ne_zero hv2)
      have t1 : 0 ≤ minor2 * (a * v 0 + b * v 1 + c * v 2) ^ 2 := by positivity
      have t2 : 0 ≤ (minor2 * v 1 + (a * e - b * c) * v 2) ^ 2 := sq_nonneg _
      linarith
    · push Not at hv2
      by_cases hv1 : v 1 ≠ 0
      · have h2 : 0 < (minor2 * v 1 + (a * e - b * c) * v 2) ^ 2 := by
          rw [hv2, mul_zero, add_zero]
          exact sq_pos_of_ne_zero (mul_ne_zero (ne_of_gt hmin2) hv1)
        have t1 : 0 ≤ minor2 * (a * v 0 + b * v 1 + c * v 2) ^ 2 := by positivity
        have t3 : 0 ≤ a * minor3 * (v 2) ^ 2 := by positivity
        linarith
      · push Not at hv1
        have hv0 : v 0 ≠ 0 := by
          intro h0
          apply hv
          ext i
          fin_cases i <;> assumption
        have h1 : 0 < minor2 * (a * v 0 + b * v 1 + c * v 2) ^ 2 := by
          rw [hv1, hv2, mul_zero, mul_zero, add_zero, add_zero]
          exact mul_pos hmin2 (sq_pos_of_ne_zero (mul_ne_zero (ne_of_gt hmin1) hv0))
        have t2 : 0 ≤ (minor2 * v 1 + (a * e - b * c) * v 2) ^ 2 := sq_nonneg _
        have t3 : 0 ≤ a * minor3 * (v 2) ^ 2 := by positivity
        linarith
  nlinarith

/-- Exact closed-form analytical proof of supercritical (`μ = Ω > 0`) unboundedness of the
    closed 6-variable `(3 × 3, 2 × 2)` principal-submatrix relaxation:
    for EVERY `Ω > 0` and EVERY `t ≥ 1`, the explicit curve
      `x2 = t, x3 = -Ω t / 8, y2 = 32 / Ω², cX = 1 / 4 + 5 Ω² t / 128, cY = 0, cM = 0`
    satisfies both planar Schwinger-Dyson equalities identically (`eq1 = 1, eq2 = 1`),
    cone non-negativity (`cX > 0, cY = cM = 0`), and strict positive definiteness of both
    `M_X` and `M_Y` via `sylvester_3x3_posdef` and `sylvester_2x2_posdef`, proving
    `sup x2 = +∞` and `inf x3 = -∞` within this 6-variable relaxation. -/
theorem supercritical_sixvar_unbounded_family_posdef (Om t : ℝ) (hOm : 0 < Om) (ht : 1 ≤ t) :
    let mX2 : ℝ := 3 * Om ^ 2 / 32
    let mY2 : ℝ := Om ^ 2 / 32
    let x2 : ℝ := t
    let x3 : ℝ := -Om * t / 8
    let y2 : ℝ := 32 / Om ^ 2
    let cX : ℝ := 1 / 4 + 5 * Om ^ 2 * t / 128
    let mx02 : ℝ := 12 * cX
    let w5 : ℝ := -6 * mX2 * x3 - 6 * Om * cX
    let w6X : ℝ := 12 * x2 + 42 * y2 - mX2 * mx02 - Om * w5
    let w6Y : ℝ := 84 * y2 + 42 * x2
    let MX : Matrix (Fin 3) (Fin 3) ℝ := !![3 * x2, 6 * x3, mx02; 6 * x3, 6 * cX, w5; mx02, w5, w6X]
    let MY : Matrix (Fin 2) (Fin 2) ℝ := !![7 * y2, 0; 0, w6Y]
    (4 * cX + mX2 * x2 + 2 * Om * x3 = 1) ∧
    (mY2 * y2 = 1) ∧
    (0 < cX) ∧
    MX.PosSemidef ∧
    (∀ v : Fin 3 → ℝ, v ≠ 0 → 0 < dotProduct v (MX.mulVec v)) ∧
    MY.PosSemidef ∧
    (∀ v : Fin 2 → ℝ, v ≠ 0 → 0 < dotProduct v (MY.mulVec v)) := by
  intro mX2 mY2 x2 x3 y2 cX mx02 w5 w6X w6Y MX MY
  have ht_pos : 0 < t := by linarith
  have hOm_ne : Om ≠ 0 := ne_of_gt hOm
  have hOm2_pos : 0 < Om ^ 2 := sq_pos_of_pos hOm
  have hmin1 : 0 < 3 * x2 := by dsimp only [x2]; linarith
  have hmin2 : 0 < (3 * x2) * (6 * cX) - (6 * x3) ^ 2 := by
    have hident : (3 * x2) * (6 * cX) - (6 * x3) ^ 2 = 9 * Om ^ 2 * t ^ 2 / 64 + 9 * t / 2 := by
      dsimp only [x2, x3, cX]; ring
    rw [hident]
    positivity
  have hmin3 : 0 <
      (3 * x2) * ((6 * cX) * w6X - w5 ^ 2) -
      (6 * x3) * ((6 * x3) * w6X - mx02 * w5) +
      mx02 * ((6 * x3) * w5 - mx02 * (6 * cX)) := by
    have hpoly :
        Om ^ 2 * (
          (3 * x2) * ((6 * cX) * w6X - w5 ^ 2) -
          (6 * x3) * ((6 * x3) * w6X - mx02 * w5) +
          mx02 * ((6 * x3) * w5 - mx02 * (6 * cX))) =
        81 * Om ^ 6 * t ^ 2 / 2048 +
        27 * Om ^ 4 * t * (2 * t ^ 2 - 1) / 32 +
        27 * Om ^ 2 * (18 * t ^ 2 - 1) / 2 +
        6048 * t := by
      dsimp only [mX2, x2, x3, y2, cX, mx02, w5, w6X]
      field_simp [hOm_ne]
      ring
    have ht2 : 1 ≤ t ^ 2 := by nlinarith
    have h2t2 : 0 < 2 * t ^ 2 - 1 := by linarith
    have h18t2 : 0 < 18 * t ^ 2 - 1 := by linarith
    have hprod_pos :
        0 < Om ^ 2 * (
          (3 * x2) * ((6 * cX) * w6X - w5 ^ 2) -
          (6 * x3) * ((6 * x3) * w6X - mx02 * w5) +
          mx02 * ((6 * x3) * w5 - mx02 * (6 * cX))) := by
      rw [hpoly]
      positivity
    nlinarith
  have hMX := sylvester_3x3_posdef (3 * x2) (6 * x3) mx02 (6 * cX) w5 w6X hmin1 hmin2 hmin3
  have hMY_a : 0 < 7 * y2 := by dsimp only [y2]; positivity
  have hMY_det : 0 < (7 * y2) * w6Y - 0 ^ 2 := by
    dsimp only [y2, w6Y, x2]
    have h0 : (0 : ℝ) ^ 2 = 0 := by norm_num
    rw [h0, sub_zero]
    positivity
  have hMY := sylvester_2x2_posdef (7 * y2) 0 w6Y hMY_a hMY_det
  refine ⟨?_, ?_, ?_, hMX.1, hMX.2.2, hMY.1, hMY.2.2⟩
  · dsimp only [mX2, x2, x3, cX]; ring
  · dsimp only [mY2, y2]; field_simp [hOm_ne]
  · dsimp only [cX]; positivity

end OSTQD_BGIND_IKKT_COSMO
