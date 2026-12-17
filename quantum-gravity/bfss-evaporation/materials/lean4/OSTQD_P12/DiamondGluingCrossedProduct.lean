import Mathlib.Analysis.Asymptotics.AsymptoticEquivalent
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.SpecificFunctions.Deriv
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Normed.Algebra.Exponential
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Analysis.SpecialFunctions.Pow.Complex
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Integral
import Mathlib.Tactic

/-!
# OSTQD_P12.DiamondGluingCrossedProduct

Machine-checked operator-algebraic cores for multi-overlap causal-diamond gluing:
crossed-product trace cyclicity and Takesaki-Witten uniqueness, Araki-Woods UV
invariance, Connes Radon-Nikodym cocycle chain rule, holonomy curvature commutator,
Pimsner-Popa Q-system and infinite-index no-go, Araki split perturbation,
Frauchiger-Renner global AoE no-go, KMS Spohn entropy production, and rotated Petz recovery.
-/

namespace OSTQD_P12.DiamondGluingCrossedProduct

open scoped BigOperators Matrix ComplexConjugate ComplexOrder Kronecker
open Complex Matrix MeasureTheory Filter Topology Asymptotics

-- ============================================================================
-- Section 0: Spectral Complex Powers & Modular Automorphism Group on PosDef Matrices
-- ============================================================================

/-- Spectral complex power `σ^z` of a positive-definite complex matrix `σ` via its
    orthonormal eigenbasis (`Matrix.IsHermitian.eigenvectorUnitary`) and `Complex.cpow`. -/
noncomputable def matCpow {n : ℕ} (σ : Matrix (Fin n) (Fin n) ℂ) (hσ : σ.PosDef) (z : ℂ) :
    Matrix (Fin n) (Fin n) ℂ :=
  (hσ.isHermitian.eigenvectorUnitary : Matrix (Fin n) (Fin n) ℂ) *
    Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ z)) *
    (hσ.isHermitian.eigenvectorUnitary : Matrix (Fin n) (Fin n) ℂ)ᴴ

/-- Finite-dimensional Tomita–Takesaki modular flow `σ_s^ρ(X) = ρ^{i s} X ρ^{-i s}`. -/
noncomputable def modularFlow {n : ℕ} (ρ : Matrix (Fin n) (Fin n) ℂ) (hρ : ρ.PosDef)
    (s : ℝ) (X : Matrix (Fin n) (Fin n) ℂ) : Matrix (Fin n) (Fin n) ℂ :=
  matCpow ρ hρ (Complex.I * (s : ℂ)) * X * matCpow ρ hρ (-(Complex.I * (s : ℂ)))

/-- Finite-dimensional Connes Radon–Nikodym 1-cocycle `[Dρ_B : Dρ_A]_t = ρ_B^{i t} ρ_A^{-i t}`. -/
noncomputable def connesCocycle {n : ℕ}
    (ρB : Matrix (Fin n) (Fin n) ℂ) (hB : ρB.PosDef)
    (ρA : Matrix (Fin n) (Fin n) ℂ) (hA : ρA.PosDef) (t : ℝ) :
    Matrix (Fin n) (Fin n) ℂ :=
  matCpow ρB hB (Complex.I * (t : ℂ)) * matCpow ρA hA (-(Complex.I * (t : ℂ)))

private lemma matCpow_add {n : ℕ} (σ : Matrix (Fin n) (Fin n) ℂ) (hσ : σ.PosDef) (z w : ℂ) :
    matCpow σ hσ (z + w) = matCpow σ hσ z * matCpow σ hσ w := by
  unfold matCpow
  set U : Matrix (Fin n) (Fin n) ℂ := hσ.isHermitian.eigenvectorUnitary.val
  have hU_lr : Uᴴ * U = 1 := Matrix.mem_unitaryGroup_iff'.mp hσ.isHermitian.eigenvectorUnitary.2
  calc U * Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ (z + w))) * Uᴴ
      = U * (Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ z)) *
          Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ w))) * Uᴴ := by
            rw [Matrix.diagonal_mul_diagonal]
            congr 3; funext i
            have hne : (hσ.isHermitian.eigenvalues i : ℂ) ≠ 0 :=
              Complex.ofReal_ne_zero.mpr (ne_of_gt (hσ.eigenvalues_pos i))
            exact Complex.cpow_add z w hne
    _ = U * Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ z)) *
          (Uᴴ * U) *
          Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ w)) * Uᴴ := by
            rw [hU_lr, Matrix.mul_one]; simp [Matrix.mul_assoc]
    _ = (U * Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ z)) * Uᴴ) *
          (U * Matrix.diagonal (fun i => ((hσ.isHermitian.eigenvalues i : ℂ) ^ w)) * Uᴴ) := by
            simp [Matrix.mul_assoc]

private lemma matCpow_zero {n : ℕ} (σ : Matrix (Fin n) (Fin n) ℂ) (hσ : σ.PosDef) :
    matCpow σ hσ 0 = 1 := by
  unfold matCpow
  set U : Matrix (Fin n) (Fin n) ℂ := hσ.isHermitian.eigenvectorUnitary.val
  have hU_rl : U * Uᴴ = 1 := Matrix.mem_unitaryGroup_iff.mp hσ.isHermitian.eigenvectorUnitary.2
  have hdiag : Matrix.diagonal (fun i : Fin n => ((hσ.isHermitian.eigenvalues i : ℂ) ^ (0 : ℂ))) =
      (1 : Matrix (Fin n) (Fin n) ℂ) := by
    simp [Complex.cpow_zero]
  rw [hdiag, Matrix.mul_one, hU_rl]

private lemma matCpow_one {n : ℕ} (σ : Matrix (Fin n) (Fin n) ℂ) (hσ : σ.PosDef) :
    matCpow σ hσ 1 = σ := by
  unfold matCpow
  have hspec := hσ.isHermitian.spectral_theorem
  rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose] at hspec
  conv_rhs => rw [hspec]
  have hdiag :
      Matrix.diagonal (fun i : Fin n => ((hσ.isHermitian.eigenvalues i : ℂ) ^ (1 : ℂ))) =
      Matrix.diagonal (RCLike.ofReal ∘ hσ.isHermitian.eigenvalues) := by
    congr 1; funext i; simp [Complex.cpow_one]
  rw [hdiag]

private lemma matCpow_conjTranspose {n : ℕ} (σ : Matrix (Fin n) (Fin n) ℂ) (hσ : σ.PosDef)
    (z : ℂ) :
    (matCpow σ hσ z)ᴴ = matCpow σ hσ (starRingEnd ℂ z) := by
  unfold matCpow
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
    Matrix.diagonal_conjTranspose, Matrix.mul_assoc]
  congr 3; funext i
  have hpos : 0 < hσ.isHermitian.eigenvalues i := hσ.eigenvalues_pos i
  have harg : (hσ.isHermitian.eigenvalues i : ℂ).arg ≠ Real.pi := by
    rw [Complex.arg_ofReal_of_nonneg (le_of_lt hpos)]
    exact Real.pi_ne_zero.symm
  have hconj := Complex.cpow_conj (hσ.isHermitian.eigenvalues i : ℂ) z harg
  rw [Complex.conj_ofReal] at hconj
  simpa [Pi.star_apply, Complex.star_def] using hconj.symm

private lemma matCpow_imag_unitary {n : ℕ} (σ : Matrix (Fin n) (Fin n) ℂ) (hσ : σ.PosDef)
    (t : ℝ) :
    (matCpow σ hσ (Complex.I * (t : ℂ)))ᴴ = matCpow σ hσ (-(Complex.I * (t : ℂ))) ∧
    matCpow σ hσ (-(Complex.I * (t : ℂ))) * matCpow σ hσ (Complex.I * (t : ℂ)) = 1 ∧
    matCpow σ hσ (Complex.I * (t : ℂ)) * matCpow σ hσ (-(Complex.I * (t : ℂ))) = 1 := by
  have hstar : starRingEnd ℂ (Complex.I * (t : ℂ)) = -(Complex.I * (t : ℂ)) := by
    simp [map_mul, Complex.conj_I, Complex.conj_ofReal]
  refine ⟨?_, ?_, ?_⟩
  · rw [matCpow_conjTranspose, hstar]
  · rw [← matCpow_add, neg_add_cancel, matCpow_zero]
  · rw [← matCpow_add, add_neg_cancel, matCpow_zero]

-- ============================================================================
-- Crossed-Product Trace Cyclicity & Takesaki–Witten α = -1
-- ============================================================================

theorem crossed_product_trace_cyclicity_and_tw_uniqueness {d : ℕ}
    (r : Fin d → ℝ) (hr : ∀ i, 0 < r i) :
    let Dr : Matrix (Fin d) (Fin d) ℂ := Matrix.diagonal (fun i => (r i : ℂ))
    (∀ w_shift : Fin d → Fin d → ℂ,
      (∀ A B : Matrix (Fin d) (Fin d) ℂ,
        (Dr * (Matrix.of fun i j => w_shift i j * A i j) * B).trace =
          (Dr * (B * A)).trace) ↔
      (∀ i j : Fin d, w_shift i j = ((r j / r i : ℝ) : ℂ))) ∧
    ((∃ i j : Fin d, r i ≠ r j) →
      ∀ α : ℝ,
        (∀ A B : Matrix (Fin d) (Fin d) ℂ,
          (Dr * (Matrix.of fun i j => (((r i / r j) ^ α : ℝ) : ℂ) * A i j) * B).trace =
            (Dr * (B * A)).trace) ↔ α = -1) := by
  intro Dr
  have htrace_lhs : ∀ (w_shift : Fin d → Fin d → ℂ) (A B : Matrix (Fin d) (Fin d) ℂ),
      (Dr * (Matrix.of fun i j => w_shift i j * A i j) * B).trace =
        ∑ i : Fin d, ∑ j : Fin d, (r i : ℂ) * w_shift i j * A i j * B j i := by
    intro w_shift A B
    simp only [Matrix.trace, Matrix.diag]
    apply Finset.sum_congr rfl; intro i _
    rw [Matrix.mul_apply]
    apply Finset.sum_congr rfl; intro j _
    simp only [Dr, Matrix.diagonal_mul, Matrix.of_apply]
    ring
  have htrace_rhs : ∀ (A B : Matrix (Fin d) (Fin d) ℂ),
      (Dr * (B * A)).trace =
        ∑ i : Fin d, ∑ j : Fin d, (r j : ℂ) * B j i * A i j := by
    intro A B
    simp only [Matrix.trace, Matrix.diag]
    have hstep : ∑ j : Fin d, (Dr * (B * A)) j j =
        ∑ j : Fin d, ∑ i : Fin d, (r j : ℂ) * B j i * A i j := by
      apply Finset.sum_congr rfl; intro j _
      dsimp only [Dr]
      rw [Matrix.diagonal_mul, Matrix.mul_apply, Finset.mul_sum]
      apply Finset.sum_congr rfl; intro i _
      ring
    rw [hstep, Finset.sum_comm]
  have hchar : ∀ w_shift : Fin d → Fin d → ℂ,
      (∀ A B : Matrix (Fin d) (Fin d) ℂ,
        (Dr * (Matrix.of fun i j => w_shift i j * A i j) * B).trace =
          (Dr * (B * A)).trace) ↔
      (∀ i j : Fin d, w_shift i j = ((r j / r i : ℝ) : ℂ)) := by
    intro w_shift
    constructor
    · intro hcyc i0 j0
      have hinst := hcyc (Matrix.single i0 j0 (1 : ℂ)) (Matrix.single j0 i0 (1 : ℂ))
      rw [htrace_lhs, htrace_rhs] at hinst
      have hlhs : ∑ i : Fin d, ∑ j : Fin d,
          (r i : ℂ) * w_shift i j * Matrix.single i0 j0 (1 : ℂ) i j *
            Matrix.single j0 i0 (1 : ℂ) j i = (r i0 : ℂ) * w_shift i0 j0 := by
        rw [Finset.sum_eq_single i0]
        · rw [Finset.sum_eq_single j0]
          · simp [Matrix.single]
          · intro j _ hne; simp [Matrix.single, Ne.symm hne]
          · intro h; exact absurd (Finset.mem_univ j0) h
        · intro i _ hne
          apply Finset.sum_eq_zero; intro j _
          simp [Matrix.single, Ne.symm hne]
        · intro h; exact absurd (Finset.mem_univ i0) h
      have hrhs : ∑ i : Fin d, ∑ j : Fin d,
          (r j : ℂ) * Matrix.single j0 i0 (1 : ℂ) j i *
            Matrix.single i0 j0 (1 : ℂ) i j = (r j0 : ℂ) := by
        rw [Finset.sum_eq_single i0]
        · rw [Finset.sum_eq_single j0]
          · simp [Matrix.single]
          · intro j _ hne; simp [Matrix.single, Ne.symm hne]
          · intro h; exact absurd (Finset.mem_univ j0) h
        · intro i _ hne
          apply Finset.sum_eq_zero; intro j _
          simp [Matrix.single, Ne.symm hne]
        · intro h; exact absurd (Finset.mem_univ i0) h
      rw [hlhs, hrhs] at hinst
      have hri_ne : (r i0 : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt (hr i0))
      rw [Complex.ofReal_div]
      exact eq_div_of_mul_eq hri_ne (by linear_combination hinst)
    · intro hwt A B
      rw [htrace_lhs, htrace_rhs]
      apply Finset.sum_congr rfl; intro i _
      apply Finset.sum_congr rfl; intro j _
      rw [hwt i j, Complex.ofReal_div]
      have hri_ne : (r i : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt (hr i))
      field_simp [hri_ne]
  refine ⟨hchar, ?_⟩
  rintro ⟨i0, j0, hne⟩ α
  rw [hchar]
  constructor
  · intro h
    have h0 := h i0 j0
    have hreal : (r i0 / r j0) ^ α = r j0 / r i0 := Complex.ofReal_injective h0
    have hpos : 0 < r i0 / r j0 := div_pos (hr i0) (hr j0)
    have hinv : r j0 / r i0 = (r i0 / r j0) ^ (-1 : ℝ) := by
      rw [Real.rpow_neg_one, inv_div]
    rw [hinv] at hreal
    have hlog := congrArg Real.log hreal
    rw [Real.log_rpow hpos, Real.log_rpow hpos] at hlog
    have hlog_ne : Real.log (r i0 / r j0) ≠ 0 := by
      intro h0'
      have h1 : r i0 / r j0 = 1 := by
        calc r i0 / r j0 = Real.exp (Real.log (r i0 / r j0)) := (Real.exp_log hpos).symm
          _ = Real.exp 0 := by rw [h0']
          _ = 1 := Real.exp_zero
      exact hne ((div_eq_one_iff_eq (ne_of_gt (hr j0))).mp h1)
    exact mul_right_cancel₀ hlog_ne hlog
  · intro hα i j
    subst hα
    rw [Real.rpow_neg_one, inv_div]

-- ============================================================================
-- Bare UV Entropy Divergence vs Crossed-Product
--                              UV-Tail Invariance (Genuine Lebesgue Integral on ℝ)
-- ============================================================================

/-- Finite-mode Shannon / von Neumann entropy `H(p) = -∑_a p_a log p_a`. -/
noncomputable def shannonEntropy {d : ℕ} (p : Fin d → ℝ) : ℝ :=
  -∑ a : Fin d, p a * Real.log (p a)

private lemma prod_dist_sum_eq_one {d : ℕ} (p : Fin d → ℝ) (hsum : ∑ a : Fin d, p a = 1) :
    ∀ L : ℕ, ∑ ω : Fin L → Fin d, (∏ k : Fin L, p (ω k)) = 1 := by
  intro L
  rw [← Fintype.prod_sum (fun (_ : Fin L) (a : Fin d) => p a)]
  simp [hsum]

private lemma prod_dist_entropy_linear {d : ℕ} (p : Fin d → ℝ)
    (hp : ∀ a, 0 < p a) (hsum : ∑ a : Fin d, p a = 1) :
    ∀ L : ℕ,
      -∑ ω : Fin L → Fin d,
          (∏ k : Fin L, p (ω k)) * Real.log (∏ k : Fin L, p (ω k)) =
        (L : ℝ) * shannonEntropy p := by
  intro L
  induction L with
  | zero =>
    simp [shannonEntropy]
  | succ m ih =>
    let e : (Fin (m + 1) → Fin d) ≃ (Fin d × (Fin m → Fin d)) :=
      { toFun := fun ω => (ω 0, fun k => ω k.succ)
        invFun := fun pair => Fin.cons pair.1 pair.2
        left_inv := fun ω => by
          funext i
          cases i using Fin.cases with
          | zero => rfl
          | succ k => rfl
        right_inv := fun ⟨a, ω⟩ => by simp }
    have hrew :
        ∑ ω : Fin (m + 1) → Fin d,
            (∏ k : Fin (m + 1), p (ω k)) * Real.log (∏ k : Fin (m + 1), p (ω k)) =
          ∑ a : Fin d, ∑ ω : Fin m → Fin d,
            (p a * ∏ k : Fin m, p (ω k)) * Real.log (p a * ∏ k : Fin m, p (ω k)) := by
      rw [← Equiv.sum_comp e.symm, Fintype.sum_prod_type]
      apply Finset.sum_congr rfl; intro a _
      apply Finset.sum_congr rfl; intro ω _
      simp only [e, Equiv.coe_fn_symm_mk, Fin.prod_univ_succ, Fin.cons_zero, Fin.cons_succ]
    rw [hrew]
    have hsplit :
        ∑ a : Fin d, ∑ ω : Fin m → Fin d,
            (p a * ∏ k : Fin m, p (ω k)) * Real.log (p a * ∏ k : Fin m, p (ω k)) =
          (∑ a : Fin d, p a * Real.log (p a)) * (∑ ω : Fin m → Fin d, ∏ k : Fin m, p (ω k)) +
          (∑ a : Fin d, p a) *
            (∑ ω : Fin m → Fin d, (∏ k : Fin m, p (ω k)) * Real.log (∏ k : Fin m, p (ω k))) := by
      have hpt : ∀ (a : Fin d) (ω : Fin m → Fin d),
          (p a * ∏ k : Fin m, p (ω k)) * Real.log (p a * ∏ k : Fin m, p (ω k)) =
            (p a * Real.log (p a)) * (∏ k : Fin m, p (ω k)) +
            p a * ((∏ k : Fin m, p (ω k)) * Real.log (∏ k : Fin m, p (ω k))) := by
        intro a ω
        have hpa_ne : p a ≠ 0 := ne_of_gt (hp a)
        have hprod_pos : 0 < ∏ k : Fin m, p (ω k) := Finset.prod_pos (fun k _ => hp (ω k))
        rw [Real.log_mul hpa_ne (ne_of_gt hprod_pos)]
        ring
      trans ∑ a : Fin d, ((p a * Real.log (p a)) * (∑ ω : Fin m → Fin d, ∏ k : Fin m, p (ω k)) +
          p a * (∑ ω : Fin m → Fin d, (∏ k : Fin m, p (ω k)) * Real.log (∏ k : Fin m, p (ω k))))
      · apply Finset.sum_congr rfl; intro a _
        rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl; intro ω _
        exact hpt a ω
      · rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.sum_mul]
    rw [hsplit, prod_dist_sum_eq_one p hsum m, hsum, mul_one, one_mul]
    have ih' : ∑ ω : Fin m → Fin d,
        (∏ k : Fin m, p (ω k)) * Real.log (∏ k : Fin m, p (ω k)) =
        -((m : ℝ) * shannonEntropy p) := by linarith
    rw [ih']
    unfold shannonEntropy
    push_cast
    ring

theorem araki_woods_bare_divergence_vs_crossed_product_uv_invariance {d : ℕ}
    (p : Fin d → ℝ) (hp : ∀ a, 0 < p a) (hsum : ∑ a : Fin d, p a = 1) :
    (∀ L : ℕ,
      let PL : (Fin L → Fin d) → ℝ := fun ω => ∏ k : Fin L, p (ω k)
      ∑ ω : Fin L → Fin d, PL ω = 1 ∧
      -∑ ω : Fin L → Fin d, PL ω * Real.log (PL ω) = (L : ℝ) * shannonEntropy p) ∧
    ((∃ a : Fin d, p a < 1) →
      0 < shannonEntropy p ∧
      Filter.Tendsto (fun L : ℕ => (L : ℝ) * shannonEntropy p) Filter.atTop Filter.atTop) ∧
    (∀ (L : ℕ) (F : ℝ → ℝ),
      let PL : (Fin L → Fin d) → ℝ := fun ω => ∏ k : Fin L, p (ω k)
      ∑ ω : Fin L → Fin d, PL ω * (∫ u : ℝ, F (u - Real.log (PL ω))) = ∫ u : ℝ, F u) := by
  refine ⟨?_, ?_, ?_⟩
  · intro L
    exact ⟨prod_dist_sum_eq_one p hsum L, prod_dist_entropy_linear p hp hsum L⟩
  · rintro ⟨a0, ha0_lt⟩
    have hle1 : ∀ a : Fin d, p a ≤ 1 := by
      intro a
      have hsingle : p a ≤ ∑ b : Fin d, p b :=
        Finset.single_le_sum (fun b _ => le_of_lt (hp b)) (Finset.mem_univ a)
      linarith
    have hterm_nonpos : ∀ a : Fin d, p a * Real.log (p a) ≤ 0 := by
      intro a
      exact mul_nonpos_of_nonneg_of_nonpos (le_of_lt (hp a)) (Real.log_nonpos (le_of_lt (hp a)) (hle1 a))
    have hterm_neg : p a0 * Real.log (p a0) < 0 :=
      mul_neg_of_pos_of_neg (hp a0) (Real.log_neg (hp a0) ha0_lt)
    have hsum_neg : ∑ a : Fin d, p a * Real.log (p a) < 0 := by
      have hsplit := Finset.add_sum_erase Finset.univ (fun a => p a * Real.log (p a)) (Finset.mem_univ a0)
      have hrest : ∑ a ∈ Finset.univ.erase a0, p a * Real.log (p a) ≤ 0 :=
        Finset.sum_nonpos (fun a _ => hterm_nonpos a)
      linarith
    have hH_pos : 0 < shannonEntropy p := by unfold shannonEntropy; linarith
    refine ⟨hH_pos, ?_⟩
    exact Filter.Tendsto.atTop_mul_const hH_pos tendsto_natCast_atTop_atTop
  · intro L F
    dsimp only
    have htrans : ∀ ω : Fin L → Fin d,
        (∫ u : ℝ, F (u - Real.log (∏ k : Fin L, p (ω k)))) = ∫ u : ℝ, F u := by
      intro ω
      exact MeasureTheory.integral_sub_right_eq_self F (Real.log (∏ k : Fin L, p (ω k)))
    simp_rw [htrans]
    rw [← Finset.sum_mul, prod_dist_sum_eq_one p hsum L, one_mul]

-- ============================================================================
-- Connes Radon–Nikodym 1-Cocycle on PosDef Matrices
-- ============================================================================

theorem connes_cocycle_unitary_chain_rule_and_intertwining {n : ℕ}
    (ρA ρB ρC : Matrix (Fin n) (Fin n) ℂ)
    (hA : ρA.PosDef) (hB : ρB.PosDef) (hC : ρC.PosDef) :
    (∀ t : ℝ,
      (connesCocycle ρB hB ρA hA t)ᴴ * connesCocycle ρB hB ρA hA t = 1 ∧
      connesCocycle ρB hB ρA hA t * (connesCocycle ρB hB ρA hA t)ᴴ = 1) ∧
    (∀ t s : ℝ,
      connesCocycle ρB hB ρA hA (t + s) =
        connesCocycle ρB hB ρA hA t * modularFlow ρA hA t (connesCocycle ρB hB ρA hA s)) ∧
    (∀ t : ℝ,
      connesCocycle ρC hC ρB hB t * connesCocycle ρB hB ρA hA t =
        connesCocycle ρC hC ρA hA t) ∧
    (∀ (t : ℝ) (X : Matrix (Fin n) (Fin n) ℂ),
      modularFlow ρB hB t X =
        connesCocycle ρB hB ρA hA t * modularFlow ρA hA t X *
          (connesCocycle ρB hB ρA hA t)ᴴ) := by
  have hAdj : ∀ t : ℝ,
      (connesCocycle ρB hB ρA hA t)ᴴ =
        matCpow ρA hA (Complex.I * (t : ℂ)) * matCpow ρB hB (-(Complex.I * (t : ℂ))) := by
    intro t
    unfold connesCocycle
    rw [Matrix.conjTranspose_mul, (matCpow_imag_unitary ρB hB t).1]
    have hstar_neg : starRingEnd ℂ (-(Complex.I * (t : ℂ))) = Complex.I * (t : ℂ) := by
      simp [map_neg, map_mul, Complex.conj_I, Complex.conj_ofReal]
    rw [matCpow_conjTranspose, hstar_neg]
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro t
    rcases matCpow_imag_unitary ρA hA t with ⟨_, hA_lr, hA_rl⟩
    rcases matCpow_imag_unitary ρB hB t with ⟨_, hB_lr, hB_rl⟩
    rw [hAdj t]
    unfold connesCocycle
    constructor
    · calc (matCpow ρA hA (Complex.I * ↑t) * matCpow ρB hB (-(Complex.I * ↑t))) *
            (matCpow ρB hB (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t)))
          = matCpow ρA hA (Complex.I * ↑t) *
              (matCpow ρB hB (-(Complex.I * ↑t)) * matCpow ρB hB (Complex.I * ↑t)) *
              matCpow ρA hA (-(Complex.I * ↑t)) := by simp [Matrix.mul_assoc]
        _ = matCpow ρA hA (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t)) := by
              rw [hB_lr, Matrix.mul_one]
        _ = 1 := hA_rl
    · calc (matCpow ρB hB (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t))) *
            (matCpow ρA hA (Complex.I * ↑t) * matCpow ρB hB (-(Complex.I * ↑t)))
          = matCpow ρB hB (Complex.I * ↑t) *
              (matCpow ρA hA (-(Complex.I * ↑t)) * matCpow ρA hA (Complex.I * ↑t)) *
              matCpow ρB hB (-(Complex.I * ↑t)) := by simp [Matrix.mul_assoc]
        _ = matCpow ρB hB (Complex.I * ↑t) * matCpow ρB hB (-(Complex.I * ↑t)) := by
              rw [hA_lr, Matrix.mul_one]
        _ = 1 := hB_rl
  · intro t s
    unfold connesCocycle modularFlow
    rcases matCpow_imag_unitary ρA hA t with ⟨_, hA_lr, _⟩
    have hsum1 : Complex.I * ((t + s : ℝ) : ℂ) = Complex.I * (t : ℂ) + Complex.I * (s : ℂ) := by
      push_cast; ring
    have hsum2 : -(Complex.I * ((t + s : ℝ) : ℂ)) =
        -(Complex.I * (s : ℂ)) + -(Complex.I * (t : ℂ)) := by
      push_cast; ring
    calc matCpow ρB hB (Complex.I * ↑(t + s)) * matCpow ρA hA (-(Complex.I * ↑(t + s)))
        = (matCpow ρB hB (Complex.I * ↑t) * matCpow ρB hB (Complex.I * ↑s)) *
          (matCpow ρA hA (-(Complex.I * ↑s)) * matCpow ρA hA (-(Complex.I * ↑t))) := by
            rw [hsum2, hsum1, matCpow_add, matCpow_add]
      _ = matCpow ρB hB (Complex.I * ↑t) *
          (matCpow ρA hA (-(Complex.I * ↑t)) * matCpow ρA hA (Complex.I * ↑t)) *
          matCpow ρB hB (Complex.I * ↑s) * matCpow ρA hA (-(Complex.I * ↑s)) *
          matCpow ρA hA (-(Complex.I * ↑t)) := by
            rw [hA_lr, Matrix.mul_one]; simp [Matrix.mul_assoc]
      _ = matCpow ρB hB (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t)) *
          (matCpow ρA hA (Complex.I * ↑t) *
            (matCpow ρB hB (Complex.I * ↑s) * matCpow ρA hA (-(Complex.I * ↑s))) *
            matCpow ρA hA (-(Complex.I * ↑t))) := by simp [Matrix.mul_assoc]
  · intro t
    unfold connesCocycle
    rcases matCpow_imag_unitary ρB hB t with ⟨_, hB_lr, _⟩
    calc (matCpow ρC hC (Complex.I * ↑t) * matCpow ρB hB (-(Complex.I * ↑t))) *
          (matCpow ρB hB (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t)))
        = matCpow ρC hC (Complex.I * ↑t) *
            (matCpow ρB hB (-(Complex.I * ↑t)) * matCpow ρB hB (Complex.I * ↑t)) *
            matCpow ρA hA (-(Complex.I * ↑t)) := by simp [Matrix.mul_assoc]
      _ = matCpow ρC hC (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t)) := by
            rw [hB_lr, Matrix.mul_one]
  · intro t X
    rw [hAdj t]
    unfold connesCocycle modularFlow
    rcases matCpow_imag_unitary ρA hA t with ⟨_, hA_lr, _⟩
    calc matCpow ρB hB (Complex.I * ↑t) * X * matCpow ρB hB (-(Complex.I * ↑t))
        = matCpow ρB hB (Complex.I * ↑t) *
            (matCpow ρA hA (-(Complex.I * ↑t)) * matCpow ρA hA (Complex.I * ↑t)) *
            X *
            (matCpow ρA hA (-(Complex.I * ↑t)) * matCpow ρA hA (Complex.I * ↑t)) *
            matCpow ρB hB (-(Complex.I * ↑t)) := by
              rw [hA_lr, Matrix.mul_one, Matrix.mul_one]
      _ = matCpow ρB hB (Complex.I * ↑t) * matCpow ρA hA (-(Complex.I * ↑t)) *
            (matCpow ρA hA (Complex.I * ↑t) * X * matCpow ρA hA (-(Complex.I * ↑t))) *
            (matCpow ρA hA (Complex.I * ↑t) * matCpow ρB hB (-(Complex.I * ↑t))) := by
              simp [Matrix.mul_assoc]

-- ============================================================================
-- O(ε²) Holonomy Curvature & Non-Abelian Witness
-- ============================================================================

theorem quadratic_holonomy_commutator_and_nonabelian_witness {n : ℕ}
    (H0 VA VB : Matrix (Fin n) (Fin n) ℂ)
    (hA : H0 * VA = VA * H0) (hB : H0 * VB = VB * H0) :
    let hol : ℂ → Matrix (Fin n) (Fin n) ℂ :=
      fun ε => (H0 + ε • VA) * (H0 + ε • VB) - (H0 + ε • VB) * (H0 + ε • VA)
    (∀ ε : ℂ, hol ε = (ε ^ 2) • (VA * VB - VB * VA)) ∧
    (∀ i j : Fin n,
      HasDerivAt (fun ε : ℂ => hol ε i j) 0 0 ∧
      HasDerivAt (deriv (fun ε : ℂ => hol ε i j)) (2 * (VA * VB - VB * VA) i j) 0) ∧
    (VA * VB = VB * VA ↔ ∀ ε : ℂ, hol ε = 0) ∧
    (∃ (H0' VA' VB' : Matrix (Fin 2) (Fin 2) ℂ),
      H0'.IsHermitian ∧ VA'.IsHermitian ∧ VB'.IsHermitian ∧
      H0' * VA' = VA' * H0' ∧ H0' * VB' = VB' * H0' ∧
      ∀ ε : ℂ, ε ≠ 0 →
        (H0' + ε • VA') * (H0' + ε • VB') - (H0' + ε • VB') * (H0' + ε • VA') ≠ 0) := by
  intro hol
  have hquad : ∀ ε : ℂ, hol ε = (ε ^ 2) • (VA * VB - VB * VA) := by
    intro ε
    dsimp only [hol]
    simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul, smul_add,
      smul_smul, hA, hB, smul_sub, sq]
    abel
  refine ⟨hquad, ?_, ?_, ?_⟩
  · intro i j
    have hfun : (fun ε : ℂ => hol ε i j) = fun ε : ℂ => ε ^ 2 * (VA * VB - VB * VA) i j := by
      funext ε
      rw [hquad ε]
      simp [Matrix.smul_apply]
    have hd1 : ∀ ε : ℂ, HasDerivAt (fun z : ℂ => hol z i j)
        (2 * ε * (VA * VB - VB * VA) i j) ε := by
      intro ε
      rw [hfun]
      have hsq : HasDerivAt (fun z : ℂ => z ^ 2) (2 * ε) ε := by
        simpa using (hasDerivAt_pow 2 ε)
      exact hsq.mul_const _
    have hderiv_eq : deriv (fun z : ℂ => hol z i j) =
        fun ε : ℂ => 2 * ε * (VA * VB - VB * VA) i j := by
      funext ε
      exact (hd1 ε).deriv
    refine ⟨by simpa using hd1 0, ?_⟩
    rw [hderiv_eq]
    have hlin : HasDerivAt (fun ε : ℂ => (2 * (VA * VB - VB * VA) i j) * ε)
        (2 * (VA * VB - VB * VA) i j) 0 := by
      simpa using (hasDerivAt_id (0 : ℂ)).const_mul (2 * (VA * VB - VB * VA) i j)
    convert hlin using 1
    funext ε; ring
  · constructor
    · intro hcomm ε
      rw [hquad ε, hcomm, sub_self, smul_zero]
    · intro hall
      have h1 := hall 1
      rw [hquad 1, one_pow, one_smul, sub_eq_zero] at h1
      exact h1
  · refine ⟨1, !![0, 1; 1, 0], !![0, -Complex.I; Complex.I, 0],
      Matrix.isHermitian_one, ?_, ?_, by simp, by simp, ?_⟩
    · ext i j; fin_cases i <;> fin_cases j <;> simp
    · ext i j; fin_cases i <;> fin_cases j <;> simp
    · intro ε hε hzero
      have h00 := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℂ => M 0 0) hzero
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h00
      have hval : (2 : ℂ) * Complex.I * ε ^ 2 = 0 := by linear_combination h00
      have hne : (2 : ℂ) * Complex.I * ε ^ 2 ≠ 0 :=
        mul_ne_zero (mul_ne_zero two_ne_zero Complex.I_ne_zero) (pow_ne_zero 2 hε)
      exact hne hval

-- ============================================================================
-- Operator-Order Matrix Pimsner–Popa Theorem &
--                              Infinite-Index Collapse No-Go
-- ============================================================================

/-- Unitary `ℤ/Mℤ` phase-shift group-averaging conditional expectation on `Matrix (Fin M) (Fin M) ℂ`:
    `E_G(X) = (1/M) ∑_{k : Fin M} U_k X U_kᴴ` with `U_k = diag(e^{2πi k j / M})`. -/
noncomputable def groupAvgExpect (M : ℕ) (X : Matrix (Fin M) (Fin M) ℂ) :
    Matrix (Fin M) (Fin M) ℂ :=
  ((1 / (M : ℝ) : ℝ) : ℂ) •
    ∑ k : Fin M,
      let Uk : Matrix (Fin M) (Fin M) ℂ :=
        Matrix.diagonal (fun j : Fin M =>
          Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (j.val : ℂ) / (M : ℂ)))
      Uk * X * Ukᴴ

private lemma roots_of_unity_sum_eq_zero {M : ℕ} (hM : 0 < M) {a b : Fin M} (hne : a ≠ b) :
    ∑ k : Fin M,
      Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ)) = 0 := by
  let ζ : ℂ := Complex.exp (2 * Real.pi * Complex.I * ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ))
  have hpow : ∀ k : Fin M,
      Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ)) =
        ζ ^ k.val := by
    intro k
    dsimp only [ζ]
    rw [← Complex.exp_nat_mul]
    congr 1; ring
  simp_rw [hpow]
  have hsum_eq : ∑ k : Fin M, ζ ^ k.val = ∑ k ∈ Finset.range M, ζ ^ k := by
    rw [Fin.sum_univ_eq_sum_range (fun k => ζ ^ k) M]
  rw [hsum_eq]
  have hζ_ne_one : ζ ≠ 1 := by
    intro h1
    rw [Complex.exp_eq_one_iff] at h1
    rcases h1 with ⟨n, hn⟩
    have hM_ne : (M : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hM)
    have h2piI : (2 : ℂ) * Real.pi * Complex.I ≠ 0 :=
      mul_ne_zero (mul_ne_zero two_ne_zero (Complex.ofReal_ne_zero.mpr Real.pi_ne_zero)) Complex.I_ne_zero
    have heq1 : ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ) = (n : ℂ) := by
      have : (2 * Real.pi * Complex.I) * (((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ)) =
          (2 * Real.pi * Complex.I) * (n : ℂ) := by
        calc (2 * Real.pi * Complex.I) * (((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ))
            = 2 * Real.pi * Complex.I * ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ) := by ring
          _ = (n : ℂ) * (2 * Real.pi * Complex.I) := hn
          _ = (2 * Real.pi * Complex.I) * (n : ℂ) := by ring
      exact mul_left_cancel₀ h2piI this
    have heq2 : (a.val : ℂ) - (b.val : ℂ) = (n : ℂ) * (M : ℂ) := by
      rwa [div_eq_iff hM_ne] at heq1
    have hint : ((a.val : ℤ) - (b.val : ℤ) : ℤ) = n * (M : ℤ) := by
      have hcast : (((a.val : ℤ) - (b.val : ℤ) : ℤ) : ℂ) = ((n * (M : ℤ) : ℤ) : ℂ) := by
        push_cast; exact heq2
      exact Int.cast_injective hcast
    have ha_lt : (a.val : ℤ) < (M : ℤ) := Int.ofNat_lt.mpr a.isLt
    have hb_lt : (b.val : ℤ) < (M : ℤ) := Int.ofNat_lt.mpr b.isLt
    have hnegM : -(M : ℤ) < (a.val : ℤ) - (b.val : ℤ) := by omega
    have hposM : (a.val : ℤ) - (b.val : ℤ) < (M : ℤ) := by omega
    have hM_int : (0 : ℤ) < (M : ℤ) := by omega
    have hn0 : n = 0 := by
      by_contra hn_ne
      rcases lt_or_gt_of_ne hn_ne with hn_neg | hn_pos
      · have : n * (M : ℤ) ≤ -(M : ℤ) := by nlinarith
        omega
      · have : (M : ℤ) ≤ n * (M : ℤ) := by nlinarith
        omega
    rw [hn0, zero_mul] at hint
    have hab : a.val = b.val := by omega
    exact hne (Fin.ext hab)
  have hζ_M : ζ ^ M = 1 := by
    dsimp only [ζ]
    rw [← Complex.exp_nat_mul]
    have hM_ne : (M : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hM)
    have harg : (M : ℂ) * (2 * Real.pi * Complex.I * ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ)) =
        (((a.val : ℤ) - (b.val : ℤ) : ℤ) : ℂ) * (2 * Real.pi * Complex.I) := by
      push_cast; field_simp [hM_ne]
    rw [harg]
    exact Complex.exp_int_mul_two_pi_mul_I ((a.val : ℤ) - (b.val : ℤ))
  have hgeom := mul_geom_sum ζ M
  rw [hζ_M, sub_self] at hgeom
  have hsub_ne : ζ - 1 ≠ 0 := sub_ne_zero.mpr hζ_ne_one
  exact (mul_eq_zero.mp hgeom).resolve_left hsub_ne

private lemma groupAvgExpect_eq_diagonal {M : ℕ} (hM : 0 < M) (X : Matrix (Fin M) (Fin M) ℂ) :
    groupAvgExpect M X = Matrix.diagonal (Matrix.diag X) := by
  ext a b
  simp only [groupAvgExpect, Matrix.smul_apply, Matrix.sum_apply, Matrix.diagonal_mul,
    Matrix.mul_diagonal, Matrix.diagonal_conjTranspose, Pi.star_apply, smul_eq_mul,
    Matrix.diagonal_apply, Matrix.diag_apply]
  have hconj : ∀ (k j : Fin M),
      star (Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (j.val : ℂ) / (M : ℂ))) =
        Complex.exp (-(2 * Real.pi * Complex.I * (k.val : ℂ) * (j.val : ℂ) / (M : ℂ))) := by
    intro k j
    rw [Complex.star_def, ← Complex.exp_conj]
    congr 1
    simp [map_div₀, map_mul, map_ofNat, Complex.conj_I, Complex.conj_ofReal]
    ring
  have hterm : ∀ k : Fin M,
      Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (a.val : ℂ) / (M : ℂ)) * X a b *
        star (Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (b.val : ℂ) / (M : ℂ))) =
      Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * ((a.val : ℂ) - (b.val : ℂ)) / (M : ℂ)) *
        X a b := by
    intro k
    rw [hconj k b]
    have hre :
        Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (a.val : ℂ) / (M : ℂ)) * X a b *
          Complex.exp (-(2 * Real.pi * Complex.I * (k.val : ℂ) * (b.val : ℂ) / (M : ℂ))) =
        (Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (a.val : ℂ) / (M : ℂ)) *
          Complex.exp (-(2 * Real.pi * Complex.I * (k.val : ℂ) * (b.val : ℂ) / (M : ℂ)))) * X a b := by
      ring
    rw [hre, ← Complex.exp_add]
    congr 2; ring
  simp_rw [hterm]
  rw [← Finset.sum_mul]
  by_cases hab : a = b
  · subst hab
    simp only [sub_self, mul_zero, zero_div, Complex.exp_zero, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, nsmul_eq_mul, mul_one, ↓reduceIte]
    have hM_ne : (M : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hM)
    rw [Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_natCast]
    field_simp [hM_ne]
  · rw [roots_of_unity_sum_eq_zero hM hab, zero_mul, mul_zero]
    simp [hab]

private lemma posSemidef_sum {n ι : Type*} [Fintype n] [DecidableEq n]
    (s : Finset ι) (f : ι → Matrix n n ℂ) (hf : ∀ i ∈ s, (f i).PosSemidef) :
    (∑ i ∈ s, f i).PosSemidef := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    exact Matrix.PosSemidef.zero
  | insert a s ha ih =>
    rw [Finset.sum_insert ha]
    exact (hf a (Finset.mem_insert_self a s)).add
      (ih fun i hi => hf i (Finset.mem_insert_of_mem hi))

theorem pimsner_popa_group_averaging_posSemidef_and_infinite_index_nogo :
    (∀ (M : ℕ), 0 < M →
      (∀ X : Matrix (Fin M) (Fin M) ℂ,
        groupAvgExpect M X = Matrix.diagonal (Matrix.diag X) ∧
        groupAvgExpect M (groupAvgExpect M X) = groupAvgExpect M X ∧
        (groupAvgExpect M X).trace = X.trace) ∧
      groupAvgExpect M 1 = 1 ∧
      (∀ X : Matrix (Fin M) (Fin M) ℂ, X.PosSemidef →
        (groupAvgExpect M X - ((1 / (M : ℝ) : ℝ) : ℂ) • X).PosSemidef) ∧
      (let J : Matrix (Fin M) (Fin M) ℂ := Matrix.of (fun _ _ => (1 : ℂ))
       J.PosSemidef ∧
       ∀ c : ℝ, (groupAvgExpect M J - (c : ℂ) • J).PosSemidef ↔ c ≤ 1 / (M : ℝ))) ∧
    (¬ ∃ c : ℝ, 0 < c ∧ ∀ (M : ℕ), 0 < M → ∀ (X : Matrix (Fin M) (Fin M) ℂ),
      X.PosSemidef → (groupAvgExpect M X - (c : ℂ) • X).PosSemidef) := by
  have hMain : ∀ (M : ℕ), 0 < M →
      (∀ X : Matrix (Fin M) (Fin M) ℂ,
        groupAvgExpect M X = Matrix.diagonal (Matrix.diag X) ∧
        groupAvgExpect M (groupAvgExpect M X) = groupAvgExpect M X ∧
        (groupAvgExpect M X).trace = X.trace) ∧
      groupAvgExpect M 1 = 1 ∧
      (∀ X : Matrix (Fin M) (Fin M) ℂ, X.PosSemidef →
        (groupAvgExpect M X - ((1 / (M : ℝ) : ℝ) : ℂ) • X).PosSemidef) ∧
      (let J : Matrix (Fin M) (Fin M) ℂ := Matrix.of (fun _ _ => (1 : ℂ))
       J.PosSemidef ∧
       ∀ c : ℝ, (groupAvgExpect M J - (c : ℂ) • J).PosSemidef ↔ c ≤ 1 / (M : ℝ)) := by
    intro M hM
    have hdiag : ∀ X : Matrix (Fin M) (Fin M) ℂ, groupAvgExpect M X = Matrix.diagonal (Matrix.diag X) :=
      groupAvgExpect_eq_diagonal hM
    have hPP : ∀ X : Matrix (Fin M) (Fin M) ℂ, X.PosSemidef →
        (groupAvgExpect M X - ((1 / (M : ℝ) : ℝ) : ℂ) • X).PosSemidef := by
      intro X hX
      let U : Fin M → Matrix (Fin M) (Fin M) ℂ := fun k =>
        Matrix.diagonal (fun j : Fin M =>
          Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) * (j.val : ℂ) / (M : ℂ)))
      let k0 : Fin M := ⟨0, hM⟩
      have hU0 : U k0 = 1 := by
        ext a b
        by_cases hab : a = b
        · subst hab; simp [U, k0]
        · simp [U, hab]
      have hsplit : groupAvgExpect M X - ((1 / (M : ℝ) : ℝ) : ℂ) • X =
          ((1 / (M : ℝ) : ℝ) : ℂ) • ∑ k ∈ Finset.univ.erase k0, U k * X * (U k)ᴴ := by
        unfold groupAvgExpect
        have hsum_split : ∑ k : Fin M, U k * X * (U k)ᴴ =
            U k0 * X * (U k0)ᴴ + ∑ k ∈ Finset.univ.erase k0, U k * X * (U k)ᴴ :=
          (Finset.add_sum_erase Finset.univ (fun k => U k * X * (U k)ᴴ) (Finset.mem_univ k0)).symm
        change ((1 / (M : ℝ) : ℝ) : ℂ) • ∑ k : Fin M, U k * X * (U k)ᴴ -
            ((1 / (M : ℝ) : ℝ) : ℂ) • X = _
        rw [hsum_split, hU0, Matrix.conjTranspose_one, Matrix.one_mul, Matrix.mul_one, smul_add]
        abel
      rw [hsplit]
      have hsum_psd : (∑ k ∈ Finset.univ.erase k0, U k * X * (U k)ᴴ).PosSemidef :=
        posSemidef_sum _ _ (fun k _ => hX.mul_mul_conjTranspose_same (U k))
      have hpos : (0 : ℝ) ≤ 1 / (M : ℝ) := by positivity
      have hsmul_psd : ((1 / (M : ℝ) : ℝ) : ℂ) • (∑ k ∈ Finset.univ.erase k0, U k * X * (U k)ᴴ) =
          (1 / (M : ℝ)) • (∑ k ∈ Finset.univ.erase k0, U k * X * (U k)ᴴ) := by
        ext i j; simp [Complex.real_smul]
      rw [hsmul_psd]
      exact hsum_psd.smul hpos
    refine ⟨?_, ?_, hPP, ?_⟩
    · intro X
      refine ⟨hdiag X, ?_, ?_⟩
      · rw [hdiag, hdiag]; ext i j; by_cases h : i = j <;> simp [h]
      · rw [hdiag, Matrix.trace_diagonal]; rfl
    · rw [hdiag]; ext i j; by_cases h : i = j <;> simp [Matrix.one_apply, h]
    · intro J
      have hJ_psd : J.PosSemidef := by
        have hJ_eq : J = (Matrix.of fun (_ : Fin M) (_ : Fin 1) => (1 : ℂ)) *
            (Matrix.of fun (_ : Fin M) (_ : Fin 1) => (1 : ℂ))ᴴ := by
          ext i j; simp [J, Matrix.mul_apply]
        rw [hJ_eq]
        exact Matrix.posSemidef_self_mul_conjTranspose _
      refine ⟨hJ_psd, ?_⟩
      intro c
      constructor
      · intro hpsd
        have hnn := hpsd.re_dotProduct_nonneg (fun _ : Fin M => (1 : ℂ))
        rw [hdiag J] at hnn
        have hdiagJ : Matrix.diagonal (Matrix.diag J) = (1 : Matrix (Fin M) (Fin M) ℂ) := by
          ext i j; by_cases h : i = j <;> simp [Matrix.one_apply, J, h]
        rw [hdiagJ] at hnn
        have hcalc : star (fun _ : Fin M => (1 : ℂ)) ⬝ᵥ
            (((1 : Matrix (Fin M) (Fin M) ℂ) - (c : ℂ) • J) *ᵥ (fun _ : Fin M => (1 : ℂ))) =
            ((M : ℝ) - c * (M : ℝ) ^ 2 : ℝ) := by
          simp only [dotProduct, Matrix.mulVec, Matrix.sub_apply, Matrix.smul_apply,
            Matrix.one_apply, J, Matrix.of_apply, Pi.star_apply, star_one, one_mul,
            smul_eq_mul, mul_one, Finset.sum_sub_distrib, Finset.sum_ite_eq,
            Finset.mem_univ, ↓reduceIte, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
            nsmul_eq_mul]
          push_cast; ring
        rw [hcalc, RCLike.re_to_complex, Complex.ofReal_re] at hnn
        have hM_pos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr hM
        rw [le_div_iff₀ hM_pos]
        nlinarith
      · intro hc
        have h1 := hPP J hJ_psd
        have hdiff : groupAvgExpect M J - (c : ℂ) • J =
            (groupAvgExpect M J - ((1 / (M : ℝ) : ℝ) : ℂ) • J) +
              (((1 / (M : ℝ) - c : ℝ)) • J) := by
          ext i j
          simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul,
            Complex.real_smul, Complex.ofReal_sub]
          ring
        rw [hdiff]
        exact h1.add (hJ_psd.smul (sub_nonneg.mpr hc))
  refine ⟨hMain, ?_⟩
  rintro ⟨c, hc_pos, hbound⟩
  obtain ⟨M, hM_gt⟩ := exists_nat_gt (1 / c)
  have hM_pos : 0 < M := by
    by_contra h0
    have hM0 : M = 0 := by omega
    subst hM0
    have : 0 < 1 / c := one_div_pos.mpr hc_pos
    simp at hM_gt
    linarith
  have hsharp := (hMain M hM_pos).2.2.2
  dsimp only at hsharp
  have hJ_psd : (Matrix.of (fun (_ _ : Fin M) => (1 : ℂ))).PosSemidef := hsharp.1
  have hc_le : c ≤ 1 / (M : ℝ) := (hsharp.2 c).mp (hbound M hM_pos _ hJ_psd)
  have hM_real_pos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr hM_pos
  have hcM_le : c * (M : ℝ) ≤ 1 := (le_div_iff₀ hM_real_pos).mp hc_le
  have hcM_gt : 1 < c * (M : ℝ) := by
    have := (div_lt_iff₀ hc_pos).mp hM_gt
    linarith
  linarith

-- ============================================================================
-- Non-Tracial KMS Detailed-Balance Entropy Production
--                              (Actual `Real.log` + `HasDerivAt` KL-Decay)
-- ============================================================================

/-- Kullback–Leibler relative entropy `D(q ‖ p) = ∑_i q_i log(q_i / p_i)`. -/
noncomputable def klRelativeEntropy {n : ℕ} (q p : Fin n → ℝ) : ℝ :=
  ∑ i : Fin n, q i * Real.log (q i / p i)

/-- Non-tracial KMS detailed-balance entropy production rate
    `EP(p, q, c) = ∑_{i,j} (c_{ij} q_j - c_{ji} q_i) log(q_j / p_j)`. -/
noncomputable def kmsEntropyProduction {n : ℕ}
    (p q : Fin n → ℝ) (c : Fin n → Fin n → ℝ) : ℝ :=
  ∑ i : Fin n, ∑ j : Fin n, (c i j * q j - c j i * q i) * Real.log (q j / p j)

theorem nontracial_kms_spohn_ep_nonneg_and_kl_decay {n : ℕ}
    (p : Fin n → ℝ) (c : Fin n → Fin n → ℝ)
    (hp : ∀ i, 0 < p i) (hc : ∀ i j, 0 ≤ c i j)
    (hdb : ∀ i j, c i j * p j = c j i * p i) :
    (∀ q : Fin n → ℝ, (∀ i, 0 < q i) →
      2 * kmsEntropyProduction p q c =
        ∑ i : Fin n, ∑ j : Fin n,
          (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) ∧
      0 ≤ kmsEntropyProduction p q c ∧
      (kmsEntropyProduction p q c = 0 ↔
        ∀ i j : Fin n, c i j = 0 ∨ q i / p i = q j / p j)) ∧
    (∀ (q : ℝ → Fin n → ℝ) (t : ℝ),
      (∀ i, 0 < q t i) →
      (∀ i, HasDerivAt (fun s => q s i) (∑ j : Fin n, (c i j * q t j - c j i * q t i)) t) →
      HasDerivAt (fun s => klRelativeEntropy (q s) p) (- kmsEntropyProduction p (q t) c) t ∧
      deriv (fun s => klRelativeEntropy (q s) p) t ≤ 0) := by
  have hCore : ∀ q : Fin n → ℝ, (∀ i, 0 < q i) →
      2 * kmsEntropyProduction p q c =
        ∑ i : Fin n, ∑ j : Fin n,
          (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) ∧
      0 ≤ kmsEntropyProduction p q c ∧
      (kmsEntropyProduction p q c = 0 ↔
        ∀ i j : Fin n, c i j = 0 ∨ q i / p i = q j / p j) := by
    intro q hq
    have hswap : kmsEntropyProduction p q c =
        ∑ i : Fin n, ∑ j : Fin n, -(c i j * q j - c j i * q i) * Real.log (q i / p i) := by
      unfold kmsEntropyProduction
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro i _
      apply Finset.sum_congr rfl; intro j _
      ring
    have h2ep : 2 * kmsEntropyProduction p q c =
        ∑ i : Fin n, ∑ j : Fin n,
          (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) := by
      have hadd : 2 * kmsEntropyProduction p q c =
          kmsEntropyProduction p q c + kmsEntropyProduction p q c := by ring
      rw [hadd]
      conv_lhs => rhs; rw [hswap]
      unfold kmsEntropyProduction
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro i _
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro j _
      ring
    have hflux_eq : ∀ i j : Fin n,
        c i j * q j - c j i * q i = c i j * p j * (q j / p j - q i / p i) := by
      intro i j
      have hpi_ne : p i ≠ 0 := ne_of_gt (hp i)
      have hpj_ne : p j ≠ 0 := ne_of_gt (hp j)
      have hdbij := hdb i j
      field_simp [hpi_ne, hpj_ne]
      linarith [congrArg (· * q i) hdbij]
    have hterm_nn : ∀ i j : Fin n,
        0 ≤ (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) := by
      intro i j
      rw [hflux_eq i j]
      have hcp_nn : 0 ≤ c i j * p j := mul_nonneg (hc i j) (le_of_lt (hp j))
      have hrj : 0 < q j / p j := div_pos (hq j) (hp j)
      have hri : 0 < q i / p i := div_pos (hq i) (hp i)
      rcases le_total (q i / p i) (q j / p j) with hle | hge
      · have hlog : Real.log (q i / p i) ≤ Real.log (q j / p j) :=
          Real.log_le_log hri hle
        exact mul_nonneg (mul_nonneg hcp_nn (sub_nonneg.mpr hle)) (sub_nonneg.mpr hlog)
      · have hlog : Real.log (q j / p j) ≤ Real.log (q i / p i) :=
          Real.log_le_log hrj hge
        have h1 : q j / p j - q i / p i ≤ 0 := sub_nonpos.mpr hge
        have h2 : Real.log (q j / p j) - Real.log (q i / p i) ≤ 0 := sub_nonpos.mpr hlog
        have hmul_nn : 0 ≤ (q j / p j - q i / p i) * (Real.log (q j / p j) - Real.log (q i / p i)) :=
          mul_nonneg_of_nonpos_of_nonpos h1 h2
        rw [mul_assoc]
        exact mul_nonneg hcp_nn hmul_nn
    have hnn : 0 ≤ kmsEntropyProduction p q c := by
      have hsum_nn : 0 ≤ ∑ i : Fin n, ∑ j : Fin n,
          (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) :=
        Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => hterm_nn i j
      linarith
    have heq_iff : kmsEntropyProduction p q c = 0 ↔
        ∀ i j : Fin n, c i j = 0 ∨ q i / p i = q j / p j := by
      constructor
      · intro h0 i j
        have hsum0 : ∑ a : Fin n, ∑ b : Fin n,
            (c a b * q b - c b a * q a) * (Real.log (q b / p b) - Real.log (q a / p a)) = 0 := by
          linarith
        have hi0 : ∑ b : Fin n,
            (c i b * q b - c b i * q i) * (Real.log (q b / p b) - Real.log (q i / p i)) = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg (fun a _ => Finset.sum_nonneg fun b _ => hterm_nn a b)).mp
            hsum0 i (Finset.mem_univ i)
        have hij0 : (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg (fun b _ => hterm_nn i b)).mp hi0 j (Finset.mem_univ j)
        rw [hflux_eq i j] at hij0
        rcases mul_eq_zero.mp hij0 with hleft | hlog_eq
        · rcases mul_eq_zero.mp hleft with hcp | hdiff
          · rcases mul_eq_zero.mp hcp with hc0 | hp0
            · exact Or.inl hc0
            · exact absurd hp0 (ne_of_gt (hp j))
          · exact Or.inr (sub_eq_zero.mp hdiff).symm
        · have hlog : Real.log (q j / p j) = Real.log (q i / p i) := sub_eq_zero.mp hlog_eq
          have hrj : 0 < q j / p j := div_pos (hq j) (hp j)
          have hri : 0 < q i / p i := div_pos (hq i) (hp i)
          have hrat : q j / p j = q i / p i := by
            calc q j / p j = Real.exp (Real.log (q j / p j)) := (Real.exp_log hrj).symm
              _ = Real.exp (Real.log (q i / p i)) := by rw [hlog]
              _ = q i / p i := Real.exp_log hri
          exact Or.inr hrat.symm
      · intro hall
        have hsum0 : ∑ i : Fin n, ∑ j : Fin n,
            (c i j * q j - c j i * q i) * (Real.log (q j / p j) - Real.log (q i / p i)) = 0 := by
          apply Finset.sum_eq_zero; intro i _
          apply Finset.sum_eq_zero; intro j _
          rw [hflux_eq i j]
          rcases hall i j with hc0 | hrat
          · simp [hc0]
          · simp [hrat]
        linarith
    exact ⟨h2ep, hnn, heq_iff⟩
  refine ⟨hCore, ?_⟩
  intro q t hq hode
  have hterm_deriv : ∀ i : Fin n,
      HasDerivAt (fun s => q s i * Real.log (q s i / p i))
        ((∑ j : Fin n, (c i j * q t j - c j i * q t i)) * (Real.log (q t i / p i) + 1)) t := by
    intro i
    have hqi : 0 < q t i := hq i
    have hpi : 0 < p i := hp i
    have hdiv_pos : 0 < q t i / p i := div_pos hqi hpi
    have hq_div : HasDerivAt (fun s => q s i / p i)
        ((∑ j : Fin n, (c i j * q t j - c j i * q t i)) / p i) t :=
      (hode i).div_const (p i)
    have hlog : HasDerivAt (fun s => Real.log (q s i / p i))
        (((∑ j : Fin n, (c i j * q t j - c j i * q t i)) / p i) / (q t i / p i)) t :=
      hq_div.log (ne_of_gt hdiv_pos)
    have hmul := (hode i).mul hlog
    convert hmul using 1
    set S : ℝ := ∑ j : Fin n, (c i j * q t j - c j i * q t i)
    have hpi_ne : p i ≠ 0 := ne_of_gt hpi
    have hqi_ne : q t i ≠ 0 := ne_of_gt hqi
    field_simp [hpi_ne, hqi_ne]
  have hsum_deriv : HasDerivAt (fun s => klRelativeEntropy (q s) p)
      (∑ i : Fin n, (∑ j : Fin n, (c i j * q t j - c j i * q t i)) *
        (Real.log (q t i / p i) + 1)) t := by
    unfold klRelativeEntropy
    have hfin := HasDerivAt.fun_sum (u := Finset.univ)
      (A := fun i s => q s i * Real.log (q s i / p i))
      (A' := fun i => (∑ j : Fin n, (c i j * q t j - c j i * q t i)) * (Real.log (q t i / p i) + 1))
      (fun i _ => hterm_deriv i)
    exact hfin
  have hmass_cons : ∑ i : Fin n, ∑ j : Fin n, (c i j * q t j - c j i * q t i) = 0 := by
    have h1 : ∑ i : Fin n, ∑ j : Fin n, (c i j * q t j - c j i * q t i) =
        (∑ i : Fin n, ∑ j : Fin n, c i j * q t j) - (∑ i : Fin n, ∑ j : Fin n, c j i * q t i) := by
      simp only [Finset.sum_sub_distrib]
    rw [h1]
    have h2 : ∑ i : Fin n, ∑ j : Fin n, c j i * q t i = ∑ i : Fin n, ∑ j : Fin n, c i j * q t j :=
      Finset.sum_comm
    rw [h2, sub_self]
  have hval_eq :
      ∑ i : Fin n, (∑ j : Fin n, (c i j * q t j - c j i * q t i)) * (Real.log (q t i / p i) + 1) =
        - kmsEntropyProduction p (q t) c := by
    have hexp :
        ∑ i : Fin n, (∑ j : Fin n, (c i j * q t j - c j i * q t i)) * (Real.log (q t i / p i) + 1) =
          (∑ i : Fin n, ∑ j : Fin n, (c i j * q t j - c j i * q t i) * Real.log (q t i / p i)) +
          (∑ i : Fin n, ∑ j : Fin n, (c i j * q t j - c j i * q t i)) := by
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro i _
      rw [mul_add, mul_one, Finset.sum_mul]
    rw [hexp, hmass_cons, add_zero]
    unfold kmsEntropyProduction
    rw [Finset.sum_comm, ← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl; intro i _
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl; intro j _
    ring
  rw [hval_eq] at hsum_deriv
  refine ⟨hsum_deriv, ?_⟩
  rw [hsum_deriv.deriv]
  linarith [(hCore (q t) hq).2.1]

-- ============================================================================
-- JRSWW / FHSW Rotated Petz Recovery Map
--                             Intertwining, Exact Reference Recovery & CP
-- ============================================================================

/-- JRSWW / FHSW `t`-rotated Petz recovery map on arbitrary `PosDef` reference states
    `σA`, `σAE` and Hilbert–Schmidt adjoint channel `Φ_adj` over continuous `t : ℝ`:
    `R_σ^{[t]}(X) = σ_AE^{(1+it)/2} Φ†(σ_A^{-(1+it)/2} X σ_A^{-(1-it)/2}) σ_AE^{(1-it)/2}`. -/
noncomputable def rotatedPetz {dA dAE : ℕ}
    (σA : Matrix (Fin dA) (Fin dA) ℂ) (hA : σA.PosDef)
    (σAE : Matrix (Fin dAE) (Fin dAE) ℂ) (hAE : σAE.PosDef)
    (Φ_adj : Matrix (Fin dA) (Fin dA) ℂ → Matrix (Fin dAE) (Fin dAE) ℂ)
    (t : ℝ) (X : Matrix (Fin dA) (Fin dA) ℂ) : Matrix (Fin dAE) (Fin dAE) ℂ :=
  matCpow σAE hAE ((1 + Complex.I * (t : ℂ)) / 2) *
    Φ_adj (matCpow σA hA (-(1 + Complex.I * (t : ℂ)) / 2) * X *
      matCpow σA hA (-(1 - Complex.I * (t : ℂ)) / 2)) *
    matCpow σAE hAE ((1 - Complex.I * (t : ℂ)) / 2)

/-- Ancilla tensor extension `(id_k ⊗ Φ)(X)_{(i,a),(j,b)} = Φ(X_{ij})_{a,b}` on
    `Matrix (Fin k × Fin d1) (Fin k × Fin d1) ℂ` for complete positivity. -/
def tensorIdMap {d1 d2 : ℕ} (k : ℕ)
    (Φ : Matrix (Fin d1) (Fin d1) ℂ → Matrix (Fin d2) (Fin d2) ℂ)
    (X : Matrix (Fin k × Fin d1) (Fin k × Fin d1) ℂ) :
    Matrix (Fin k × Fin d2) (Fin k × Fin d2) ℂ :=
  Matrix.of (fun p q => Φ (Matrix.of fun a b => X (p.1, a) (q.1, b)) p.2 q.2)

private def ancillaLift (k : ℕ) {d : ℕ} (M : Matrix (Fin d) (Fin d) ℂ) :
    Matrix (Fin k × Fin d) (Fin k × Fin d) ℂ :=
  Matrix.of (fun p q => if p.1 = q.1 then M p.2 q.2 else 0)

private lemma ancillaLift_conjTranspose (k : ℕ) {d : ℕ} (M : Matrix (Fin d) (Fin d) ℂ) :
    (ancillaLift k M)ᴴ = ancillaLift k Mᴴ := by
  ext p q
  simp only [Matrix.conjTranspose_apply, ancillaLift, Matrix.of_apply]
  by_cases h : p.1 = q.1
  · rw [h]; simp
  · have h' : q.1 ≠ p.1 := Ne.symm h
    simp [h, h']

private lemma ancillaLift_mul_block (k : ℕ) {d : ℕ} (A B : Matrix (Fin d) (Fin d) ℂ)
    (X : Matrix (Fin k × Fin d) (Fin k × Fin d) ℂ) (i j : Fin k) (a b : Fin d) :
    (ancillaLift k A * X * ancillaLift k B) (i, a) (j, b) =
      (A * (Matrix.of fun u v => X (i, u) (j, v)) * B) a b := by
  have hleft : ∀ (j' : Fin k) (v : Fin d),
      (ancillaLift k A * X) (i, a) (j', v) = ∑ u : Fin d, A a u * X (i, u) (j', v) := by
    intro j' v
    rw [Matrix.mul_apply, Fintype.sum_prod_type]
    rw [Finset.sum_eq_single i]
    · apply Finset.sum_congr rfl; intro u _
      simp [ancillaLift]
    · intro i' _ hne
      apply Finset.sum_eq_zero; intro u _
      simp [ancillaLift, Ne.symm hne]
    · intro h; exact absurd (Finset.mem_univ i) h
  rw [Matrix.mul_apply, Fintype.sum_prod_type]
  rw [Finset.sum_eq_single j]
  · conv_rhs => rw [Matrix.mul_apply]
    apply Finset.sum_congr rfl; intro v _
    rw [hleft j v]
    simp [Matrix.mul_apply, ancillaLift]
  · intro j' _ hne
    apply Finset.sum_eq_zero; intro v _
    simp [ancillaLift, hne]
  · intro h; exact absurd (Finset.mem_univ j) h

theorem rotated_petz_modular_intertwining_recovery_and_cp {dA dAE : ℕ}
    (σA : Matrix (Fin dA) (Fin dA) ℂ) (hA : σA.PosDef)
    (σAE : Matrix (Fin dAE) (Fin dAE) ℂ) (hAE : σAE.PosDef)
    (Φ_adj : Matrix (Fin dA) (Fin dA) ℂ → Matrix (Fin dAE) (Fin dAE) ℂ) :
    (∀ (t s : ℝ) (X : Matrix (Fin dA) (Fin dA) ℂ),
      rotatedPetz σA hA σAE hAE Φ_adj t (modularFlow σA hA s X) =
        modularFlow σAE hAE s (rotatedPetz σA hA σAE hAE Φ_adj (t - 2 * s) X)) ∧
    (Φ_adj 1 = 1 → ∀ t : ℝ, rotatedPetz σA hA σAE hAE Φ_adj t σA = σAE) ∧
    ((∀ (k : ℕ) (Y : Matrix (Fin k × Fin dA) (Fin k × Fin dA) ℂ),
        Y.PosSemidef → (tensorIdMap k Φ_adj Y).PosSemidef) →
      ∀ (t : ℝ) (k : ℕ) (X : Matrix (Fin k × Fin dA) (Fin k × Fin dA) ℂ),
        X.PosSemidef →
        (tensorIdMap k (rotatedPetz σA hA σAE hAE Φ_adj t) X).PosSemidef) := by
  refine ⟨?_, ?_, ?_⟩
  · intro t s X
    unfold rotatedPetz modularFlow
    have hAE_l : (1 + Complex.I * (t : ℂ)) / 2 =
        Complex.I * (s : ℂ) + (1 + Complex.I * ((t - 2 * s : ℝ) : ℂ)) / 2 := by
      push_cast; ring
    have hAE_r : (1 - Complex.I * (t : ℂ)) / 2 =
        (1 - Complex.I * ((t - 2 * s : ℝ) : ℂ)) / 2 + -(Complex.I * (s : ℂ)) := by
      push_cast; ring
    have hA_l : -(1 + Complex.I * (t : ℂ)) / 2 + Complex.I * (s : ℂ) =
        -(1 + Complex.I * ((t - 2 * s : ℝ) : ℂ)) / 2 := by
      push_cast; ring
    have hA_r : -(Complex.I * (s : ℂ)) + -(1 - Complex.I * (t : ℂ)) / 2 =
        -(1 - Complex.I * ((t - 2 * s : ℝ) : ℂ)) / 2 := by
      push_cast; ring
    have hinner :
        matCpow σA hA (-(1 + Complex.I * ↑t) / 2) *
          (matCpow σA hA (Complex.I * ↑s) * X * matCpow σA hA (-(Complex.I * ↑s))) *
          matCpow σA hA (-(1 - Complex.I * ↑t) / 2) =
        matCpow σA hA (-(1 + Complex.I * ↑(t - 2 * s)) / 2) * X *
          matCpow σA hA (-(1 - Complex.I * ↑(t - 2 * s)) / 2) := by
      calc matCpow σA hA (-(1 + Complex.I * ↑t) / 2) *
            (matCpow σA hA (Complex.I * ↑s) * X * matCpow σA hA (-(Complex.I * ↑s))) *
            matCpow σA hA (-(1 - Complex.I * ↑t) / 2)
          = (matCpow σA hA (-(1 + Complex.I * ↑t) / 2) * matCpow σA hA (Complex.I * ↑s)) * X *
              (matCpow σA hA (-(Complex.I * ↑s)) * matCpow σA hA (-(1 - Complex.I * ↑t) / 2)) := by
                simp [Matrix.mul_assoc]
        _ = matCpow σA hA (-(1 + Complex.I * ↑(t - 2 * s)) / 2) * X *
              matCpow σA hA (-(1 - Complex.I * ↑(t - 2 * s)) / 2) := by
                rw [← matCpow_add, ← matCpow_add, hA_l, hA_r]
    rw [hinner, hAE_l, hAE_r, matCpow_add, matCpow_add]
    simp [Matrix.mul_assoc]
  · intro hUnital t
    unfold rotatedPetz
    have hinner :
        matCpow σA hA (-(1 + Complex.I * ↑t) / 2) * σA *
          matCpow σA hA (-(1 - Complex.I * ↑t) / 2) = 1 := by
      have hstep :
          matCpow σA hA (-(1 + Complex.I * ↑t) / 2) * σA *
            matCpow σA hA (-(1 - Complex.I * ↑t) / 2) =
          matCpow σA hA (-(1 + Complex.I * ↑t) / 2) * matCpow σA hA 1 *
            matCpow σA hA (-(1 - Complex.I * ↑t) / 2) := by
        rw [matCpow_one σA hA]
      rw [hstep, ← matCpow_add, ← matCpow_add]
      have h0 : -(1 + Complex.I * (t : ℂ)) / 2 + 1 + -(1 - Complex.I * (t : ℂ)) / 2 = 0 := by ring
      rw [h0, matCpow_zero]
    rw [hinner, hUnital, Matrix.mul_one, ← matCpow_add]
    have h1 : (1 + Complex.I * (t : ℂ)) / 2 + (1 - Complex.I * (t : ℂ)) / 2 = 1 := by ring
    rw [h1, matCpow_one]
  · intro hCP t k X hX
    set A_l := matCpow σA hA (-(1 + Complex.I * (t : ℂ)) / 2)
    set A_r := matCpow σA hA (-(1 - Complex.I * (t : ℂ)) / 2)
    set E_l := matCpow σAE hAE ((1 + Complex.I * (t : ℂ)) / 2)
    set E_r := matCpow σAE hAE ((1 - Complex.I * (t : ℂ)) / 2)
    have hstarA : starRingEnd ℂ (-(1 + Complex.I * (t : ℂ)) / 2) =
        -(1 - Complex.I * (t : ℂ)) / 2 := by
      simp [map_div₀, map_neg, map_add, map_mul, map_ofNat, Complex.conj_I, Complex.conj_ofReal]
      ring
    have hstarAE : starRingEnd ℂ ((1 + Complex.I * (t : ℂ)) / 2) =
        (1 - Complex.I * (t : ℂ)) / 2 := by
      simp [map_div₀, map_add, map_mul, map_ofNat, Complex.conj_I, Complex.conj_ofReal]
      ring
    have hA_adj : A_lᴴ = A_r := by
      dsimp only [A_l, A_r]; rw [matCpow_conjTranspose, hstarA]
    have hAE_adj : E_lᴴ = E_r := by
      dsimp only [E_l, E_r]; rw [matCpow_conjTranspose, hstarAE]
    have hFactor :
        tensorIdMap k (rotatedPetz σA hA σAE hAE Φ_adj t) X =
          ancillaLift k E_l *
            tensorIdMap k Φ_adj (ancillaLift k A_l * X * (ancillaLift k A_l)ᴴ) *
            (ancillaLift k E_l)ᴴ := by
      rw [ancillaLift_conjTranspose, ancillaLift_conjTranspose, hA_adj, hAE_adj]
      ext p q
      rcases p with ⟨i, a⟩
      rcases q with ⟨j, b⟩
      rw [ancillaLift_mul_block]
      simp only [tensorIdMap, Matrix.of_apply, rotatedPetz]
      have hblock :
          (Matrix.of fun u v =>
            Φ_adj (Matrix.of fun c d => (ancillaLift k A_l * X * ancillaLift k A_r) (i, c) (j, d)) u v) =
          Φ_adj (A_l * (Matrix.of fun u v => X (i, u) (j, v)) * A_r) := by
        ext u v
        simp only [Matrix.of_apply]
        have hinner_mat :
            (Matrix.of fun c d => (ancillaLift k A_l * X * ancillaLift k A_r) (i, c) (j, d)) =
            A_l * (Matrix.of fun u v => X (i, u) (j, v)) * A_r := by
          ext c d
          simp only [Matrix.of_apply]
          exact ancillaLift_mul_block k A_l A_r X i j c d
        rw [hinner_mat]
      rw [hblock]
    rw [hFactor]
    have hinner_psd : (ancillaLift k A_l * X * (ancillaLift k A_l)ᴴ).PosSemidef :=
      hX.mul_mul_conjTranspose_same _
    exact (hCP k _ hinner_psd).mul_mul_conjTranspose_same _


/-! ## Subfactor Q-System, Araki Split Perturbation, and Global Consistency No-Go -/

/-- Finite-dimensional Pimsner–Popa conditional expectation and basis structure on a complex
    `*-algebra` `M` over a `*-subalgebra` specified by an `N`-predicate `inN : M → Prop`. -/
structure PimsnerPopaBasis (M : Type*) [Ring M] [StarRing M] [Algebra ℂ M] [StarModule ℂ M]
    (k : ℕ) where
  inN : M → Prop
  E : M →ₗ[ℂ] M
  m : Fin k → M
  E_range : ∀ x, inN (E x)
  E_one : E 1 = 1
  E_star : ∀ x, E (star x) = star (E x)
  E_mul_left : ∀ n x, inN n → E (n * x) = n * E x
  E_mul_right : ∀ x n, inN n → E (x * n) = E x * n
  ortho : ∀ i j : Fin k, E (star (m i) * m j) = if i = j then 1 else 0
  basis_left : ∀ x : M, ∑ i : Fin k, m i * E (star (m i) * x) = x

/-- Finite-dimensional Pimsner–Popa basis implies Q-system
    Frobenius algebra, coassociativity, `N`-`N` bimodule equivariance, Watatani centrality of the
    index `Ind = ∑ i, m_i m_i* ∈ Z(M)`, and separability `m₀ ∘ Δ₀ = Ind · id`, plus an explicit
    `M₂(ℂ) ⊃ ℂ I₂` matrix-unit realization (`Ind = 4 I₂`).
    **Outside-Lean Boundary**: Infinite-dimensional subfactor Jones index theory lies outside Mathlib4. -/
theorem pimsner_popa_basis_qsystem_frobenius_and_index
    {M : Type*} [Ring M] [StarRing M] [Algebra ℂ M] [StarModule ℂ M] {k : ℕ}
    (PP : PimsnerPopaBasis M k) :
    let Ind : M := ∑ i : Fin k, PP.m i * star (PP.m i)
    -- (1) Right Pimsner-Popa expansion derived from star-preservation
    (∀ x : M, ∑ i : Fin k, PP.E (x * PP.m i) * star (PP.m i) = x) ∧
    -- (2) Watatani index is Hermitian and strictly central: Ind ∈ Z(M)
    (star Ind = Ind ∧ ∀ x : M, x * Ind = Ind * x) ∧
    -- (3) Q-system separability / index identity: m₀(Δ₀(x)) = ∑ i, (x * m_i) * m_i* = Ind * x
    (∀ x : M, ∑ i : Fin k, (x * PP.m i) * star (PP.m i) = Ind * x) ∧
    -- (4) Q-system right & left Frobenius laws on EVERY N-balanced bilinear map B
    (∀ {V : Type*} [AddCommGroup V] (B : M → M → V),
      (∀ a b c, B (a + b) c = B a c + B b c) →
      (∀ a b c, B a (b + c) = B a b + B a c) →
      (∀ a n b, PP.inN n → B (a * n) b = B a (n * b)) →
      ∀ a b : M,
        (∑ i : Fin k, B (a * (b * PP.m i)) (star (PP.m i)) =
          ∑ i : Fin k, B ((a * b) * PP.m i) (star (PP.m i))) ∧
        (∑ i : Fin k, B (a * PP.m i) (star (PP.m i) * b) =
          ∑ i : Fin k, B ((a * b) * PP.m i) (star (PP.m i)))) ∧
    -- (5) Q-system coassociativity on EVERY N-balanced trilinear map T
    (∀ {V : Type*} [AddCommGroup V] (T : M → M → M → V),
      (∀ a1 a2 b c, T (a1 + a2) b c = T a1 b c + T a2 b c) →
      (∀ a b1 b2 c, T a (b1 + b2) c = T a b1 c + T a b2 c) →
      (∀ a b c1 c2, T a b (c1 + c2) = T a b c1 + T a b c2) →
      (∀ a n b c, PP.inN n → T (a * n) b c = T a (n * b) c) →
      ∀ x : M,
        ∑ i : Fin k, ∑ j : Fin k, T (x * PP.m i * PP.m j) (star (PP.m j)) (star (PP.m i)) =
        ∑ r : Fin k, ∑ i : Fin k, T (x * PP.m r) (star (PP.m r) * PP.m i) (star (PP.m i))) ∧
    -- (6) Explicit non-vacuous M₂(ℂ) ⊃ ℂ I₂ realization with Ind = 4 I₂
    (∃ PP2 : PimsnerPopaBasis (Matrix (Fin 2) (Fin 2) ℂ) 4,
      (∑ i : Fin 4, PP2.m i * star (PP2.m i)) = (4 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)) := by
  intro Ind
  have hRight : ∀ x : M, ∑ i : Fin k, PP.E (x * PP.m i) * star (PP.m i) = x := by
    intro x
    have hL := congr_arg star (PP.basis_left (star x))
    rw [star_star, star_sum] at hL
    refine (Finset.sum_congr rfl fun i _ => ?_).symm.trans hL
    rw [star_mul, ← PP.E_star, star_mul, star_star, star_star]
  have hIndStar : star Ind = Ind := by
    dsimp [Ind]; rw [star_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [star_mul, star_star]
  have hIndCenter : ∀ x : M, x * Ind = Ind * x := by
    intro x
    dsimp [Ind]
    rw [Finset.mul_sum, Finset.sum_mul]
    calc ∑ i : Fin k, x * (PP.m i * star (PP.m i))
        = ∑ i : Fin k, (∑ j : Fin k, PP.m j * PP.E (star (PP.m j) * (x * PP.m i))) * star (PP.m i) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [← mul_assoc, PP.basis_left (x * PP.m i)]
      _ = ∑ i : Fin k, ∑ j : Fin k, PP.m j * (PP.E ((star (PP.m j) * x) * PP.m i) * star (PP.m i)) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun j _ => by simp only [mul_assoc]
      _ = ∑ j : Fin k, PP.m j * ∑ i : Fin k, PP.E ((star (PP.m j) * x) * PP.m i) * star (PP.m i) := by
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun j _ => (Finset.mul_sum _ _ _).symm
      _ = ∑ j : Fin k, PP.m j * (star (PP.m j) * x) := by
            refine Finset.sum_congr rfl fun j _ => by rw [hRight (star (PP.m j) * x)]
      _ = ∑ j : Fin k, PP.m j * star (PP.m j) * x := by
            refine Finset.sum_congr rfl fun j _ => by rw [mul_assoc]
  have hSep : ∀ x : M, ∑ i : Fin k, (x * PP.m i) * star (PP.m i) = Ind * x := by
    intro x
    rw [← hIndCenter x]
    dsimp [Ind]; rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => by rw [mul_assoc]
  refine ⟨hRight, ⟨hIndStar, hIndCenter⟩, hSep, ?_, ?_, ?_⟩
  · intro V _ B hBaddL hBaddR hBbal a b
    have hBsumL : ∀ (s : Finset (Fin k)) (f : Fin k → M) (y : M),
        B (∑ i ∈ s, f i) y = ∑ i ∈ s, B (f i) y := by
      intro s f y
      have h0 : B 0 y = 0 := by
        have h := hBaddL 0 0 y; rw [add_zero] at h
        have h1 : B 0 y + 0 = B 0 y + B 0 y := by rw [add_zero]; exact h
        exact (add_left_cancel h1).symm
      induction s using Finset.induction_on with
      | empty => simp [h0]
      | insert u s hu ih => rw [Finset.sum_insert hu, hBaddL, ih, Finset.sum_insert hu]
    have hBsumR : ∀ (s : Finset (Fin k)) (x : M) (f : Fin k → M),
        B x (∑ i ∈ s, f i) = ∑ i ∈ s, B x (f i) := by
      intro s x f
      have h0 : B x 0 = 0 := by
        have h := hBaddR x 0 0; rw [add_zero] at h
        have h1 : B x 0 + 0 = B x 0 + B x 0 := by rw [add_zero]; exact h
        exact (add_left_cancel h1).symm
      induction s using Finset.induction_on with
      | empty => simp [h0]
      | insert u s hu ih => rw [Finset.sum_insert hu, hBaddR, ih, Finset.sum_insert hu]
    constructor
    · refine Finset.sum_congr rfl fun i _ => by rw [mul_assoc]
    · calc ∑ i : Fin k, B (a * PP.m i) (star (PP.m i) * b)
          = ∑ i : Fin k, B (a * PP.m i) (∑ j : Fin k, PP.E ((star (PP.m i) * b) * PP.m j) * star (PP.m j)) := by
              refine Finset.sum_congr rfl fun i _ => by rw [hRight (star (PP.m i) * b)]
        _ = ∑ i : Fin k, ∑ j : Fin k, B (a * PP.m i) (PP.E (star (PP.m i) * (b * PP.m j)) * star (PP.m j)) := by
              refine Finset.sum_congr rfl fun i _ => ?_
              rw [hBsumR]
              refine Finset.sum_congr rfl fun j _ => by rw [mul_assoc]
        _ = ∑ i : Fin k, ∑ j : Fin k, B ((a * PP.m i) * PP.E (star (PP.m i) * (b * PP.m j))) (star (PP.m j)) := by
              refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ =>
                (hBbal (a * PP.m i) _ (star (PP.m j)) (PP.E_range _)).symm
        _ = ∑ j : Fin k, B (∑ i : Fin k, a * (PP.m i * PP.E (star (PP.m i) * (b * PP.m j)))) (star (PP.m j)) := by
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun j _ => ?_
              rw [hBsumL]
              refine Finset.sum_congr rfl fun i _ => by rw [mul_assoc]
        _ = ∑ j : Fin k, B (a * (b * PP.m j)) (star (PP.m j)) := by
              refine Finset.sum_congr rfl fun j _ => ?_
              rw [← Finset.mul_sum, PP.basis_left (b * PP.m j)]
        _ = ∑ j : Fin k, B ((a * b) * PP.m j) (star (PP.m j)) := by
              refine Finset.sum_congr rfl fun j _ => by rw [mul_assoc]
  · intro V _ T hT1 hT2 _ hTbal x
    have hTsum1 : ∀ (s : Finset (Fin k)) (f : Fin k → M) (b c : M),
        T (∑ i ∈ s, f i) b c = ∑ i ∈ s, T (f i) b c := by
      intro s f b c
      have h0 : T 0 b c = 0 := by
        have h := hT1 0 0 b c; rw [add_zero] at h
        have h1 : T 0 b c + 0 = T 0 b c + T 0 b c := by rw [add_zero]; exact h
        exact (add_left_cancel h1).symm
      induction s using Finset.induction_on with
      | empty => simp [h0]
      | insert u s hu ih => rw [Finset.sum_insert hu, hT1, ih, Finset.sum_insert hu]
    have hTsum2 : ∀ (s : Finset (Fin k)) (a : M) (f : Fin k → M) (c : M),
        T a (∑ i ∈ s, f i) c = ∑ i ∈ s, T a (f i) c := by
      intro s a f c
      have h0 : T a 0 c = 0 := by
        have h := hT2 a 0 0 c; rw [add_zero] at h
        have h1 : T a 0 c + 0 = T a 0 c + T a 0 c := by rw [add_zero]; exact h
        exact (add_left_cancel h1).symm
      induction s using Finset.induction_on with
      | empty => simp [h0]
      | insert u s hu ih => rw [Finset.sum_insert hu, hT2, ih, Finset.sum_insert hu]
    calc ∑ i : Fin k, ∑ j : Fin k, T (x * PP.m i * PP.m j) (star (PP.m j)) (star (PP.m i))
        = ∑ i : Fin k, ∑ j : Fin k,
            T (∑ r : Fin k, (x * PP.m r) * PP.E (star (PP.m r) * (PP.m i * PP.m j)))
              (star (PP.m j)) (star (PP.m i)) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
            congr 1
            conv_lhs => rw [mul_assoc, ← PP.basis_left (PP.m i * PP.m j), Finset.mul_sum]
            refine Finset.sum_congr rfl fun r _ => by rw [mul_assoc]
      _ = ∑ i : Fin k, ∑ j : Fin k, ∑ r : Fin k,
            T (x * PP.m r) (PP.E ((star (PP.m r) * PP.m i) * PP.m j) * star (PP.m j)) (star (PP.m i)) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
            rw [hTsum1]
            refine Finset.sum_congr rfl fun r _ => ?_
            rw [hTbal (x * PP.m r) _ (star (PP.m j)) (star (PP.m i)) (PP.E_range _), mul_assoc]
      _ = ∑ r : Fin k, ∑ i : Fin k,
            T (x * PP.m r) (∑ j : Fin k, PP.E ((star (PP.m r) * PP.m i) * PP.m j) * star (PP.m j)) (star (PP.m i)) := by
            calc _ = ∑ i : Fin k, ∑ r : Fin k, ∑ j : Fin k, _ := by
                    refine Finset.sum_congr rfl fun i _ => Finset.sum_comm
              _ = ∑ r : Fin k, ∑ i : Fin k, ∑ j : Fin k, _ := Finset.sum_comm
              _ = _ := by
                    refine Finset.sum_congr rfl fun r _ => Finset.sum_congr rfl fun i _ =>
                      (hTsum2 _ _ _ _).symm
      _ = ∑ r : Fin k, ∑ i : Fin k, T (x * PP.m r) (star (PP.m r) * PP.m i) (star (PP.m i)) := by
            refine Finset.sum_congr rfl fun r _ => Finset.sum_congr rfl fun i _ => by
              rw [hRight (star (PP.m r) * PP.m i)]
  · -- Concrete M₂(ℂ) ⊃ ℂ I₂ realization via scaled matrix units √2 · E_{ab}
    let idx : Fin 4 → Fin 2 × Fin 2 := ![(0, 0), (0, 1), (1, 0), (1, 1)]
    let basis : Fin 4 → Matrix (Fin 2) (Fin 2) ℂ :=
      fun i => ((Real.sqrt 2 : ℝ) : ℂ) • Matrix.single (idx i).1 (idx i).2 (1 : ℂ)
    let E2 : Matrix (Fin 2) (Fin 2) ℂ →ₗ[ℂ] Matrix (Fin 2) (Fin 2) ℂ :=
      { toFun := fun A => ((1 / 2 : ℂ) * A.trace) • (1 : Matrix (Fin 2) (Fin 2) ℂ)
        map_add' := fun A B => by rw [Matrix.trace_add, mul_add, add_smul]
        map_smul' := fun c A => by
          simp only [Matrix.trace_smul, smul_eq_mul, RingHom.id_apply, smul_smul]; congr 1; ring }
    have hsq2 : (((Real.sqrt 2 : ℝ) : ℂ)) * (((Real.sqrt 2 : ℝ) : ℂ)) = (2 : ℂ) := by
      norm_cast; exact Real.mul_self_sqrt (by norm_num)
    let PP2 : PimsnerPopaBasis (Matrix (Fin 2) (Fin 2) ℂ) 4 :=
      { inN := fun A => ∃ c : ℂ, A = c • (1 : Matrix (Fin 2) (Fin 2) ℂ)
        E := E2
        m := basis
        E_range := fun A => ⟨(1 / 2 : ℂ) * A.trace, rfl⟩
        E_one := by
          dsimp [E2]
          rw [Matrix.trace_one, Fintype.card_fin]
          norm_num
        E_star := fun A => by
          dsimp [E2]
          rw [Matrix.star_eq_conjTranspose, Matrix.star_eq_conjTranspose,
              Matrix.conjTranspose_smul, Matrix.conjTranspose_one, Matrix.trace_conjTranspose]
          simp [star_mul']
        E_mul_left := fun A B ⟨c, hc⟩ => by
          subst hc; dsimp [E2]
          rw [Matrix.smul_mul, Matrix.one_mul, Matrix.trace_smul, smul_eq_mul,
              Matrix.smul_mul, Matrix.one_mul, smul_smul]; congr 1; ring
        E_mul_right := fun A B ⟨c, hc⟩ => by
          subst hc; dsimp [E2]
          rw [Matrix.mul_smul, Matrix.mul_one, Matrix.trace_smul, smul_eq_mul,
              Matrix.mul_smul, Matrix.mul_one, smul_smul]; congr 1; ring
        ortho := fun i j => by
          dsimp [E2, basis, idx]
          fin_cases i <;> fin_cases j <;>
          · ext r c
            fin_cases r <;> fin_cases c <;>
              simp [Matrix.star_eq_conjTranspose, Matrix.trace, Matrix.diag_apply,
                Complex.conj_ofReal, hsq2]
        basis_left := fun X => by
          ext r c
          dsimp [E2, basis, idx]
          fin_cases r <;> fin_cases c <;>
          · simp [Fin.sum_univ_four, Matrix.star_eq_conjTranspose,
              Matrix.single_apply, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply,
              Fin.sum_univ_two, Complex.conj_ofReal]
            have h2 : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by rw [sq, hsq2]
            linear_combination (X _ _) * (1 / 2 : ℂ) * h2 }
    refine ⟨PP2, ?_⟩
    ext r c
    dsimp [PP2, basis, idx]
    fin_cases r <;> fin_cases c
    · simp [Fin.sum_univ_four, Matrix.star_eq_conjTranspose, Matrix.single_apply, Complex.conj_ofReal]
      have h2 : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by rw [sq, hsq2]
      linear_combination (2 : ℂ) * h2
    · simp [Fin.sum_univ_four, Matrix.star_eq_conjTranspose, Matrix.single_apply, Complex.conj_ofReal]
    · simp [Fin.sum_univ_four, Matrix.star_eq_conjTranspose, Matrix.single_apply, Complex.conj_ofReal]
    · simp [Fin.sum_univ_four, Matrix.star_eq_conjTranspose, Matrix.single_apply, Complex.conj_ofReal]
      have h2 : ((Real.sqrt 2 : ℝ) : ℂ) ^ 2 = 2 := by rw [sq, hsq2]
      linear_combination (2 : ℂ) * h2

private noncomputable def matOp {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) : (ι → ℂ) →L[ℂ] (ι → ℂ) :=
  (Matrix.toLin' A).toContinuousLinearMap

private noncomputable def opMat {ι : Type*} [Fintype ι] [DecidableEq ι]
    (T : (ι → ℂ) →L[ℂ] (ι → ℂ)) : Matrix ι ι ℂ :=
  LinearMap.toMatrix' T.toLinearMap

/-- Complex matrix exponential defined via the Banach-algebra operator exponential on the
    finite-dimensional operator algebra `(ι → ℂ) →L[ℂ] (ι → ℂ)`. -/
noncomputable def matExp {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) : Matrix ι ι ℂ :=
  opMat (NormedSpace.exp (matOp A))

private lemma opMat_matOp {ι : Type*} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℂ) :
    opMat (matOp A) = A := by
  dsimp [opMat, matOp]
  exact LinearMap.toMatrix'_toLin' A

private lemma matOp_opMat {ι : Type*} [Fintype ι] [DecidableEq ι]
    (T : (ι → ℂ) →L[ℂ] (ι → ℂ)) : matOp (opMat T) = T := by
  ext x i
  dsimp [matOp, opMat]
  change (Matrix.toLin' (LinearMap.toMatrix' T.toLinearMap) x) i = T x i
  rw [Matrix.toLin'_toMatrix']
  rfl

private lemma matOp_zero {ι : Type*} [Fintype ι] [DecidableEq ι] :
    matOp (0 : Matrix ι ι ℂ) = 0 := by
  ext x i; simp [matOp]

private lemma matOp_one {ι : Type*} [Fintype ι] [DecidableEq ι] :
    matOp (1 : Matrix ι ι ℂ) = 1 := by
  ext x i; simp [matOp]

private lemma matOp_add {ι : Type*} [Fintype ι] [DecidableEq ι] (A B : Matrix ι ι ℂ) :
    matOp (A + B) = matOp A + matOp B := by
  ext x i; simp [matOp]

private lemma matOp_smul {ι : Type*} [Fintype ι] [DecidableEq ι] (c : ℂ) (A : Matrix ι ι ℂ) :
    matOp (c • A) = c • matOp A := by
  ext x i; simp [matOp]

private lemma matOp_mul {ι : Type*} [Fintype ι] [DecidableEq ι] (A B : Matrix ι ι ℂ) :
    matOp (A * B) = matOp A * matOp B := by
  ext x i
  dsimp [matOp]
  change (Matrix.toLin' (A * B) x) i = (Matrix.toLin' A (Matrix.toLin' B x)) i
  rw [Matrix.toLin'_mul]; rfl

private lemma opMat_mul {ι : Type*} [Fintype ι] [DecidableEq ι]
    (T S : (ι → ℂ) →L[ℂ] (ι → ℂ)) : opMat (T * S) = opMat T * opMat S := by
  dsimp [opMat]
  change LinearMap.toMatrix' (T.toLinearMap.comp S.toLinearMap) = _
  exact LinearMap.toMatrix'_comp _ _

private lemma matExp_zero {ι : Type*} [Fintype ι] [DecidableEq ι] :
    matExp (0 : Matrix ι ι ℂ) = 1 := by
  dsimp [matExp]
  rw [matOp_zero, NormedSpace.exp_zero, ← matOp_one, opMat_matOp]

private noncomputable instance instNormedAlgebraRatCLM {ι : Type*} [Fintype ι] [DecidableEq ι] :
    NormedAlgebra ℚ ((ι → ℂ) →L[ℂ] (ι → ℂ)) where
  norm_smul_le q T := by
    have hEq : q • T = ((q : ℂ)) • T := by
      ext x i; simp [Algebra.smul_def]
    rw [hEq, norm_smul]
    have hq : ‖(q : ℂ)‖ = ‖q‖ := by
      rw [← Complex.ofReal_ratCast, Complex.norm_real, Real.norm_eq_abs, ← Rat.cast_abs]; rfl
    rw [hq]

private lemma matExp_add_of_commute {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (h : Commute A B) :
    matExp (A + B) = matExp A * matExp B := by
  have hOp : Commute (matOp A) (matOp B) := by
    show matOp A * matOp B = matOp B * matOp A
    rw [← matOp_mul, ← matOp_mul, h.eq]
  dsimp [matExp]
  rw [matOp_add, NormedSpace.exp_add_of_commute hOp, opMat_mul]

private lemma kronecker_matExp_left {m n : ℕ} (X : Matrix (Fin m) (Fin m) ℂ) :
    matExp (X ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ)) =
    matExp X ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) := by
  let f : ((Fin m → ℂ) →L[ℂ] (Fin m → ℂ)) →ₐ[ℂ]
      ((Fin m × Fin n → ℂ) →L[ℂ] (Fin m × Fin n → ℂ)) :=
    { toFun := fun T => matOp (opMat T ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ))
      map_one' := by
        rw [← matOp_one, opMat_matOp]
        have h1 : (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) = 1 := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩
          simp only [Matrix.kroneckerMap_apply, Matrix.one_apply, Prod.mk.injEq]
          split_ifs <;> simp_all
        rw [h1, matOp_one]
      map_mul' := fun T S => by
        rw [opMat_mul]
        have hM : (opMat T * opMat S) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) =
            (opMat T ⊗ₖ 1) * (opMat S ⊗ₖ 1) := by
          rw [← Matrix.mul_kronecker_mul, Matrix.mul_one]
        rw [hM, matOp_mul]
      map_zero' := by
        have h0 : opMat (0 : (Fin m → ℂ) →L[ℂ] (Fin m → ℂ)) = 0 := by
          rw [← matOp_zero, opMat_matOp]
        rw [h0]
        have h0k : (0 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) = 0 := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩; simp [Matrix.kroneckerMap_apply]
        rw [h0k, matOp_zero]
      map_add' := fun T S => by
        have hAdd : opMat (T + S) = opMat T + opMat S := by
          dsimp [opMat]; exact map_add LinearMap.toMatrix' _ _
        have hAddK : (opMat T + opMat S) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) =
            opMat T ⊗ₖ 1 + opMat S ⊗ₖ 1 := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩; simp [Matrix.kroneckerMap_apply, add_mul]
        rw [hAdd, hAddK, matOp_add]
      commutes' := fun c => by
        have hSc : opMat (algebraMap ℂ ((Fin m → ℂ) →L[ℂ] (Fin m → ℂ)) c) =
            c • (1 : Matrix (Fin m) (Fin m) ℂ) := by
          rw [Algebra.algebraMap_eq_smul_one, ← matOp_one, ← matOp_smul, opMat_matOp]
        have hScK : (c • (1 : Matrix (Fin m) (Fin m) ℂ)) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) =
            c • (1 : Matrix (Fin m × Fin n) (Fin m × Fin n) ℂ) := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩
          simp only [Matrix.kroneckerMap_apply, Matrix.smul_apply, Matrix.one_apply,
            smul_eq_mul, Prod.mk.injEq]
          split_ifs <;> simp_all
        rw [hSc, hScK, matOp_smul, matOp_one, Algebra.algebraMap_eq_smul_one] }
  have hCont : Continuous f := f.toLinearMap.continuous_of_finiteDimensional
  have hMap := NormedSpace.map_exp f hCont (matOp X)
  have hL : f (matOp X) = matOp (X ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ)) := by
    dsimp [f]; rw [opMat_matOp]
  rw [hL] at hMap
  have hApply := congr_arg opMat hMap.symm
  simpa [f, matExp, opMat_matOp] using hApply

private lemma kronecker_matExp_right {m n : ℕ} (Y : Matrix (Fin n) (Fin n) ℂ) :
    matExp ((1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ Y) =
    (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ matExp Y := by
  let f : ((Fin n → ℂ) →L[ℂ] (Fin n → ℂ)) →ₐ[ℂ]
      ((Fin m × Fin n → ℂ) →L[ℂ] (Fin m × Fin n → ℂ)) :=
    { toFun := fun T => matOp ((1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ opMat T)
      map_one' := by
        rw [← matOp_one, opMat_matOp]
        have h1 : (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) = 1 := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩
          simp only [Matrix.kroneckerMap_apply, Matrix.one_apply, Prod.mk.injEq]
          split_ifs <;> simp_all
        rw [h1, matOp_one]
      map_mul' := fun T S => by
        rw [opMat_mul]
        have hM : (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (opMat T * opMat S) =
            (1 ⊗ₖ opMat T) * (1 ⊗ₖ opMat S) := by
          rw [← Matrix.mul_kronecker_mul, Matrix.mul_one]
        rw [hM, matOp_mul]
      map_zero' := by
        have h0 : opMat (0 : (Fin n → ℂ) →L[ℂ] (Fin n → ℂ)) = 0 := by
          rw [← matOp_zero, opMat_matOp]
        rw [h0]
        have h0k : (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (0 : Matrix (Fin n) (Fin n) ℂ) = 0 := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩; simp [Matrix.kroneckerMap_apply]
        rw [h0k, matOp_zero]
      map_add' := fun T S => by
        have hAdd : opMat (T + S) = opMat T + opMat S := by
          dsimp [opMat]; exact map_add LinearMap.toMatrix' _ _
        have hAddK : (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (opMat T + opMat S) =
            1 ⊗ₖ opMat T + 1 ⊗ₖ opMat S := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩; simp [Matrix.kroneckerMap_apply, mul_add]
        rw [hAdd, hAddK, matOp_add]
      commutes' := fun c => by
        have hSc : opMat (algebraMap ℂ ((Fin n → ℂ) →L[ℂ] (Fin n → ℂ)) c) =
            c • (1 : Matrix (Fin n) (Fin n) ℂ) := by
          rw [Algebra.algebraMap_eq_smul_one, ← matOp_one, ← matOp_smul, opMat_matOp]
        have hScK : (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (c • (1 : Matrix (Fin n) (Fin n) ℂ)) =
            c • (1 : Matrix (Fin m × Fin n) (Fin m × Fin n) ℂ) := by
          ext ⟨i1, i2⟩ ⟨j1, j2⟩
          simp only [Matrix.kroneckerMap_apply, Matrix.smul_apply, Matrix.one_apply,
            smul_eq_mul, Prod.mk.injEq]
          split_ifs <;> simp_all
        rw [hSc, hScK, matOp_smul, matOp_one, Algebra.algebraMap_eq_smul_one] }
  have hCont : Continuous f := f.toLinearMap.continuous_of_finiteDimensional
  have hMap := NormedSpace.map_exp f hCont (matOp Y)
  have hL : f (matOp Y) = matOp ((1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ Y) := by
    dsimp [f]; rw [opMat_matOp]
  rw [hL] at hMap
  have hApply := congr_arg opMat hMap.symm
  simpa [f, matExp, opMat_matOp] using hApply

/-- Araki split perturbation modular-invariance and conditional
    expectation preservation theorem on finite-dimensional tensor products `M_m(ℂ) ⊗ M_n(ℂ)`.
    For ANY `L_A, H_A ∈ M_m(ℂ)`, `L_B, H_B ∈ M_n(ℂ)`, and perturbation `ε ∈ ℂ`:
    (a) Exact factorization `exp((L_A ⊗ I + I ⊗ L_B) + ε (H_A ⊗ I + I ⊗ H_B)) =
        exp(L_A + ε H_A) ⊗ exp(L_B + ε H_B)`.
    (b) Modular automorphism `σ_s^{ρ_ε}(A ⊗ I)` leaves the local subalgebra `N = M_m(ℂ) ⊗ I_n`
        strictly invariant for ALL `s ∈ ℂ`.
    (c) Partial-trace conditional expectation weighted by `ρ_{ε,B} / Tr(ρ_{ε,B})` fixes every
        element of `N` (`E_{AC}(A ⊗ I) = A`).
    **Outside-Lean Boundary**: Infinite-dimensional Tomita–Takesaki relative modular operator
    theory lies outside Mathlib4. -/
theorem araki_split_perturbation_modular_invariance {m n : ℕ}
    (LA HA : Matrix (Fin m) (Fin m) ℂ) (LB HB : Matrix (Fin n) (Fin n) ℂ) (ε : ℂ) :
    let L0 : Matrix (Fin m × Fin n) (Fin m × Fin n) ℂ :=
      LA ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) + (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ LB
    let V : Matrix (Fin m × Fin n) (Fin m × Fin n) ℂ :=
      HA ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) + (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ HB
    let XA : Matrix (Fin m) (Fin m) ℂ := LA + ε • HA
    let XB : Matrix (Fin n) (Fin n) ℂ := LB + ε • HB
    -- (a) Exact Araki split exponential factorization
    (matExp (L0 + ε • V) = matExp XA ⊗ₖ matExp XB) ∧
    -- (b) Exact modular flow invariance of N = M_m(ℂ) ⊗ I_n for ALL s : ℂ
    (∀ (s : ℂ) (A : Matrix (Fin m) (Fin m) ℂ),
      matExp (s • (L0 + ε • V)) * (A ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ)) *
        matExp ((-s) • (L0 + ε • V)) =
      (matExp (s • XA) * A * matExp ((-s) • XA)) ⊗ₖ
        (1 : Matrix (Fin n) (Fin n) ℂ)) ∧
    -- (c) Partial-trace conditional expectation fixes N whenever Tr(exp XB) ≠ 0
    (∀ (A : Matrix (Fin m) (Fin m) ℂ), (matExp XB).trace ≠ 0 →
      Matrix.of (fun i j =>
        ((matExp XB).trace)⁻¹ *
          ∑ b : Fin n, ((A ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ)) *
            ((1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ matExp XB)) (i, b) (j, b)) = A) := by
  intro L0 V XA XB
  have hSplit : L0 + ε • V =
      XA ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) + (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ XB := by
    ext ⟨i1, i2⟩ ⟨j1, j2⟩
    simp only [L0, V, XA, XB, Matrix.add_apply, Matrix.smul_apply, Matrix.kroneckerMap_apply,
      smul_eq_mul]
    ring
  have hComm : ∀ (P : Matrix (Fin m) (Fin m) ℂ) (Q : Matrix (Fin n) (Fin n) ℂ),
      Commute (P ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ)) ((1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ Q) := by
    intro P Q
    show (P ⊗ₖ 1) * (1 ⊗ₖ Q) = (1 ⊗ₖ Q) * (P ⊗ₖ 1)
    rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul,
        Matrix.mul_one, Matrix.one_mul, Matrix.mul_one, Matrix.one_mul]
  have hExpFactor : ∀ (P : Matrix (Fin m) (Fin m) ℂ) (Q : Matrix (Fin n) (Fin n) ℂ),
      matExp (P ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) + (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ Q) =
      matExp P ⊗ₖ matExp Q := by
    intro P Q
    rw [matExp_add_of_commute (hComm P Q), kronecker_matExp_left, kronecker_matExp_right,
        ← Matrix.mul_kronecker_mul, Matrix.mul_one, Matrix.one_mul]
  refine ⟨by rw [hSplit]; exact hExpFactor XA XB, ?_, ?_⟩
  · intro s A
    have hSmul1 : s • (L0 + ε • V) =
        (s • XA) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) + (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ (s • XB) := by
      rw [hSplit, smul_add]
      ext ⟨i1, i2⟩ ⟨j1, j2⟩
      simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.kroneckerMap_apply, smul_eq_mul]
      ring
    have hSmul2 : (-s) • (L0 + ε • V) =
        ((-s) • XA) ⊗ₖ (1 : Matrix (Fin n) (Fin n) ℂ) + (1 : Matrix (Fin m) (Fin m) ℂ) ⊗ₖ ((-s) • XB) := by
      rw [hSplit, smul_add]
      ext ⟨i1, i2⟩ ⟨j1, j2⟩
      simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.kroneckerMap_apply, smul_eq_mul]
      ring
    rw [hSmul1, hSmul2, hExpFactor (s • XA) (s • XB), hExpFactor ((-s) • XA) ((-s) • XB)]
    rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul, Matrix.mul_one]
    have hCancelB : matExp (s • XB) * matExp ((-s) • XB) = 1 := by
      rw [← matExp_add_of_commute (by
            show (s • XB) * ((-s) • XB) = ((-s) • XB) * (s • XB)
            simp [smul_smul]),
          neg_smul, add_neg_cancel, matExp_zero]
    rw [hCancelB]
  · intro A hTr
    ext i j
    simp only [Matrix.of_apply]
    rw [← Matrix.mul_kronecker_mul, Matrix.mul_one, Matrix.one_mul]
    simp only [Matrix.kroneckerMap_apply, ← Finset.mul_sum]
    have hTrEq : ∑ b : Fin n, matExp XB b b = (matExp XB).trace := rfl
    rw [hTrEq]
    field_simp [hTr]

/-- The 16 joint outcomes `(fbar, f, wbar, w) ∈ Bool⁴` of the Frauchiger–Renner thought
    experiment: `fbar = false (h) / true (t)`, `f = false (d) / true (u)`,
    `wbar = false (fail) / true (ok)`, `w = false (fail) / true (ok)`. -/
def frConstraintMatrix : Matrix (Fin 5) (Bool × Bool × Bool × Bool) ℚ :=
  Matrix.of fun row s =>
    match row with
    | ⟨0, _⟩ => if s.2.2.1 = true ∧ s.2.2.2 = true then 1 else 0   -- P(wbar=ok, w=ok) = 1/12
    | ⟨1, _⟩ => if s.1 = false ∧ s.2.1 = true then 1 else 0        -- P(fbar=h, f=u) = 0
    | ⟨2, _⟩ => if s.1 = true ∧ s.2.2.2 = true then 1 else 0       -- P(fbar=t, w=ok) = 0
    | ⟨3, _⟩ => if s.2.2.1 = true ∧ s.2.1 = false then 1 else 0    -- P(wbar=ok, f=d) = 0
    | ⟨4, _⟩ => 1                                                    -- sum p = 1

/-- Exact right-hand side `b_eq = (1/12, 0, 0, 0, 1)` of the Frauchiger–Renner joint system. -/
def frConstraintRhs : Fin 5 → ℚ := ![(1 / 12 : ℚ), 0, 0, 0, 1]

/-- Explicit rational Farkas dual certificate `y = (1, -1, -1, -1, 0) ∈ ℚ⁵`. -/
def frFarkasDual : Fin 5 → ℚ := ![1, -1, -1, -1, 0]

/-- Frauchiger–Renner global AOE non-existence and exact `L¹`
    negative-probability lower bound `1/12` (with exact attainability witness).
    (a) Exact Farkas box verification: `-1 ≤ (yᵀ A_eq)_s ≤ 0` for ALL 16 states `s ∈ Bool⁴` and
        `yᵀ b_eq = 1/12 > 0`.
    (b) Strict infeasibility of ANY global nonnegative distribution `p ≥ 0` obeying `A_eq p = b_eq`.
    (c) Sharp `L¹` negative-probability bound: for EVERY decomposition `p = p₊ - p₋` (`p₊, p₋ ≥ 0`)
        with `A_eq (p₊ - p₋) = b_eq`, `∑ s, p₋ s ≥ 1/12`.
    (d) Exact tightness: constructs explicit `(p₊⁰, p₋⁰)` attaining `∑ s, p₋⁰ s = 1/12`. -/
theorem frauchiger_renner_global_aoe_nogo_and_l1_bound :
    ((∀ s : Bool × Bool × Bool × Bool,
        -1 ≤ (frFarkasDual ᵥ* frConstraintMatrix) s ∧
        (frFarkasDual ᵥ* frConstraintMatrix) s ≤ 0) ∧
      dotProduct frFarkasDual frConstraintRhs = (1 / 12 : ℚ)) ∧
    (¬ ∃ p : Bool × Bool × Bool × Bool → ℚ,
      (∀ s, 0 ≤ p s) ∧ frConstraintMatrix *ᵥ p = frConstraintRhs) ∧
    (∀ pPos pNeg : Bool × Bool × Bool × Bool → ℚ,
      (∀ s, 0 ≤ pPos s) → (∀ s, 0 ≤ pNeg s) →
      frConstraintMatrix *ᵥ (pPos - pNeg) = frConstraintRhs →
      (1 / 12 : ℚ) ≤ ∑ s : Bool × Bool × Bool × Bool, pNeg s) ∧
    (∃ pPos pNeg : Bool × Bool × Bool × Bool → ℚ,
      (∀ s, 0 ≤ pPos s) ∧ (∀ s, 0 ≤ pNeg s) ∧
      frConstraintMatrix *ᵥ (pPos - pNeg) = frConstraintRhs ∧
      ∑ s : Bool × Bool × Bool × Bool, pNeg s = (1 / 12 : ℚ)) := by
  have hDualBox : ∀ s : Bool × Bool × Bool × Bool,
      -1 ≤ (frFarkasDual ᵥ* frConstraintMatrix) s ∧
      (frFarkasDual ᵥ* frConstraintMatrix) s ≤ 0 := by
    intro ⟨a, b, c, d⟩
    cases a <;> cases b <;> cases c <;> cases d <;>
      simp [Matrix.vecMul, dotProduct, frFarkasDual, frConstraintMatrix, Fin.sum_univ_five]
  have hDualRhs : dotProduct frFarkasDual frConstraintRhs = (1 / 12 : ℚ) := by
    simp [dotProduct, frFarkasDual, frConstraintRhs, Fin.sum_univ_five]
  have hBound :
      ∀ pPos pNeg : Bool × Bool × Bool × Bool → ℚ,
        (∀ s, 0 ≤ pPos s) → (∀ s, 0 ≤ pNeg s) →
        frConstraintMatrix *ᵥ (pPos - pNeg) = frConstraintRhs →
        (1 / 12 : ℚ) ≤ ∑ s : Bool × Bool × Bool × Bool, pNeg s := by
    intro pPos pNeg hpPos hpNeg hEq
    have hDot : dotProduct (frFarkasDual ᵥ* frConstraintMatrix) (pPos - pNeg) = (1 / 12 : ℚ) := by
      rw [← Matrix.dotProduct_mulVec, hEq, hDualRhs]
    have hLe : dotProduct (frFarkasDual ᵥ* frConstraintMatrix) (pPos - pNeg) ≤
        ∑ s : Bool × Bool × Bool × Bool, pNeg s := by
      rw [dotProduct]
      refine Finset.sum_le_sum fun s _ => ?_
      have ⟨hLo, hHi⟩ := hDualBox s
      have h1 : (frFarkasDual ᵥ* frConstraintMatrix) s * pPos s ≤ 0 :=
        mul_nonpos_of_nonpos_of_nonneg hHi (hpPos s)
      have h2 : -((frFarkasDual ᵥ* frConstraintMatrix) s) * pNeg s ≤ 1 * pNeg s :=
        mul_le_mul_of_nonneg_right (by linarith) (hpNeg s)
      simp only [Pi.sub_apply]
      linarith
    linarith
  have hNoGo :
      ¬ ∃ p : Bool × Bool × Bool × Bool → ℚ,
        (∀ s, 0 ≤ p s) ∧ frConstraintMatrix *ᵥ p = frConstraintRhs := by
    rintro ⟨p, hp, hEq⟩
    have h0 := hBound p 0 hp (fun _ => le_refl 0) (by simpa using hEq)
    norm_num at h0
  refine ⟨⟨hDualBox, hDualRhs⟩, hNoGo, hBound, ?_⟩
  -- Explicit sharp witness achieving L¹ negative mass = 1/12
  let pPos0 : Bool × Bool × Bool × Bool → ℚ := fun s =>
    if s = (false, false, true, true) then 1 / 12
    else if s = (true, true, true, true) then 1 / 12
    else if s = (false, false, false, false) then 11 / 12
    else 0
  let pNeg0 : Bool × Bool × Bool × Bool → ℚ := fun s =>
    if s = (true, false, true, true) then 1 / 12 else 0
  refine ⟨pPos0, pNeg0, ?_, ?_, ?_, ?_⟩
  · intro ⟨a, b, c, d⟩; cases a <;> cases b <;> cases c <;> cases d <;> norm_num [pPos0]
  · intro ⟨a, b, c, d⟩; cases a <;> cases b <;> cases c <;> cases d <;> norm_num [pNeg0]
  · ext row
    fin_cases row
    · simp [Matrix.mulVec, dotProduct, frConstraintMatrix, frConstraintRhs,
        pPos0, pNeg0, Fintype.sum_prod_type]
    · simp [Matrix.mulVec, dotProduct, frConstraintMatrix, frConstraintRhs,
        pPos0, pNeg0, Fintype.sum_prod_type]
    · simp [Matrix.mulVec, dotProduct, frConstraintMatrix, frConstraintRhs,
        pPos0, pNeg0, Fintype.sum_prod_type]
    · simp [Matrix.mulVec, dotProduct, frConstraintMatrix, frConstraintRhs,
        pPos0, pNeg0, Fintype.sum_prod_type]
    · simp [Matrix.mulVec, dotProduct, frConstraintMatrix, frConstraintRhs,
        pPos0, pNeg0, Fintype.sum_prod_type]
      norm_num
  · simp [pNeg0]

end OSTQD_P12.DiamondGluingCrossedProduct
