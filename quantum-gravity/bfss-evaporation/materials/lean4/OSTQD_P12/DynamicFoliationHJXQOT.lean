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
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Measure.Lebesgue.Integral
import Mathlib.Topology.MetricSpace.Cauchy
import Mathlib.Tactic
import OSTQD_P12.VaidyaQESHSMIRecoil

/-!
# OSTQD_P12.DynamicFoliationHJXQOT

Machine-checked operator-algebraic and quantum-optimal-transport cores for dynamic
temperature foliations and Haagerup-Junge-Xu (HJX) reduction: KMS detailed-balance
Dirichlet forms, HJX pinching and true tracial lift, Bakry-Emery intertwining to MLSI,
BFSS partial-deconfinement barrier dichotomy, Petz monotone metric invariance,
MLSI-Donsker-Varadhan tracking envelope, and concave/convex entropy dichotomy.
-/

namespace OSTQD_P12.DynamicFoliationHJXQOT

open scoped BigOperators Matrix ComplexConjugate ComplexOrder Kronecker
open Complex Matrix MeasureTheory Filter Topology Asymptotics
open OSTQD_P12.VaidyaQESHSMIRecoil (algComm)

-- Section 1: Complex GNS Detailed-Balance Lindbladian,
--                        Commutator Dirichlet Form & Unconditional Positivity
-- ============================================================================

/-- Left GNS inner product `⟨X, Y⟩_σ = Tr(D_σ Xᴴ Y)` on `Matrix (Fin d) (Fin d) ℂ`. -/
def gnsInner {d : ℕ} (sigma : Fin d → ℝ) (X Y : Matrix (Fin d) (Fin d) ℂ) : ℂ :=
  (Matrix.diagonal (fun i => (sigma i : ℂ)) * Xᴴ * Y).trace

/-- Unscaled complex Bohr-frequency Lindblad generator in the Heisenberg picture. -/
noncomputable def lindblad {d : ℕ} (L : Matrix (Fin d) (Fin d) ℂ) (gp gm : ℝ)
    (X : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  (gp : ℂ) • (Lᴴ * X * L - ((1 / 2 : ℝ) : ℂ) • (Lᴴ * L * X + X * Lᴴ * L)) +
  (gm : ℂ) • (L * X * Lᴴ - ((1 / 2 : ℝ) : ℂ) • (L * Lᴴ * X + X * L * Lᴴ))

/-- Exact non-commutative commutator Dirichlet form:
    `(1/2) (gp ⟨[L, X], [L, X]⟩_σ + gm ⟨[Lᴴ, X], [Lᴴ, X]⟩_σ)`. -/
noncomputable def commutatorDirichlet {d : ℕ} (sigma : Fin d → ℝ)
    (L : Matrix (Fin d) (Fin d) ℂ) (gp gm : ℝ) (X : Matrix (Fin d) (Fin d) ℂ) : ℂ :=
  ((1 / 2 : ℝ) : ℂ) *
    ((gp : ℂ) * gnsInner sigma (algComm L X) (algComm L X) +
     (gm : ℂ) * gnsInner sigma (algComm Lᴴ X) (algComm Lᴴ X))

private lemma gnsInner_add_right {d : ℕ} (sigma : Fin d → ℝ)
    (X Y Z : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma X (Y + Z) = gnsInner sigma X Y + gnsInner sigma X Z := by
  simp only [gnsInner, Matrix.mul_add, Matrix.trace_add]

private lemma gnsInner_sub_right {d : ℕ} (sigma : Fin d → ℝ)
    (X Y Z : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma X (Y - Z) = gnsInner sigma X Y - gnsInner sigma X Z := by
  simp only [gnsInner, Matrix.mul_sub, Matrix.trace_sub]

private lemma gnsInner_smul_right {d : ℕ} (sigma : Fin d → ℝ) (c : ℂ)
    (X Y : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma X (c • Y) = c * gnsInner sigma X Y := by
  simp only [gnsInner, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul]

private lemma gnsInner_add_left {d : ℕ} (sigma : Fin d → ℝ)
    (X Y Z : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma (X + Y) Z = gnsInner sigma X Z + gnsInner sigma Y Z := by
  simp only [gnsInner, Matrix.conjTranspose_add, Matrix.mul_add, Matrix.add_mul, Matrix.trace_add]

private lemma gnsInner_sub_left {d : ℕ} (sigma : Fin d → ℝ)
    (X Y Z : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma (X - Y) Z = gnsInner sigma X Z - gnsInner sigma Y Z := by
  simp only [gnsInner, Matrix.conjTranspose_sub, Matrix.mul_sub, Matrix.sub_mul, Matrix.trace_sub]

private lemma gnsInner_smul_left {d : ℕ} (sigma : Fin d → ℝ) (c : ℂ)
    (X Y : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma (c • X) Y = starRingEnd ℂ c * gnsInner sigma X Y := by
  simp only [gnsInner, Matrix.conjTranspose_smul, Matrix.mul_smul, Matrix.smul_mul,
    Matrix.trace_smul, smul_eq_mul, Complex.star_def]

private lemma detailed_balance_matrix_forms {d : ℕ} (sigma : Fin d → ℝ)
    (L : Matrix (Fin d) (Fin d) ℂ) (gp gm : ℝ)
    (hDB : ∀ a b : Fin d, (gm : ℂ) * (sigma a : ℂ) * L a b = (gp : ℂ) * (sigma b : ℂ) * L a b) :
    let Dσ : Matrix (Fin d) (Fin d) ℂ := Matrix.diagonal (fun i => (sigma i : ℂ))
    (gm : ℂ) • (Dσ * L) = (gp : ℂ) • (L * Dσ) ∧
    (gp : ℂ) • (Dσ * Lᴴ) = (gm : ℂ) • (Lᴴ * Dσ) ∧
    (gp : ℂ) • (Dσ * (Lᴴ * L)) = (gp : ℂ) • ((Lᴴ * L) * Dσ) ∧
    (gm : ℂ) • (Dσ * (L * Lᴴ)) = (gm : ℂ) • ((L * Lᴴ) * Dσ) := by
  intro Dσ
  have h1 : (gm : ℂ) • (Dσ * L) = (gp : ℂ) • (L * Dσ) := by
    ext a b
    simp only [Dσ, Matrix.smul_apply, Matrix.diagonal_mul, Matrix.mul_diagonal, smul_eq_mul]
    have h := hDB a b
    linear_combination h
  have h2 : (gp : ℂ) • (Dσ * Lᴴ) = (gm : ℂ) • (Lᴴ * Dσ) := by
    have hD_herm : Dσᴴ = Dσ := by
      ext i j; by_cases hij : i = j <;> simp [Dσ, hij, Ne.symm]
    have hconj := congrArg Matrix.conjTranspose h1
    simp only [Matrix.conjTranspose_smul, Matrix.conjTranspose_mul, hD_herm,
      Complex.star_def, Complex.conj_ofReal] at hconj
    exact hconj.symm
  have h3 : (gp : ℂ) • (Dσ * (Lᴴ * L)) = (gp : ℂ) • ((Lᴴ * L) * Dσ) := by
    calc (gp : ℂ) • (Dσ * (Lᴴ * L))
        = ((gp : ℂ) • (Dσ * Lᴴ)) * L := by simp [Matrix.mul_assoc]
      _ = ((gm : ℂ) • (Lᴴ * Dσ)) * L := by rw [h2]
      _ = Lᴴ * ((gm : ℂ) • (Dσ * L)) := by simp [Matrix.mul_assoc]
      _ = Lᴴ * ((gp : ℂ) • (L * Dσ)) := by rw [h1]
      _ = (gp : ℂ) • ((Lᴴ * L) * Dσ) := by simp [Matrix.mul_assoc]
  have h4 : (gm : ℂ) • (Dσ * (L * Lᴴ)) = (gm : ℂ) • ((L * Lᴴ) * Dσ) := by
    calc (gm : ℂ) • (Dσ * (L * Lᴴ))
        = ((gm : ℂ) • (Dσ * L)) * Lᴴ := by simp [Matrix.mul_assoc]
      _ = ((gp : ℂ) • (L * Dσ)) * Lᴴ := by rw [h1]
      _ = L * ((gp : ℂ) • (Dσ * Lᴴ)) := by simp [Matrix.mul_assoc]
      _ = L * ((gm : ℂ) • (Lᴴ * Dσ)) := by rw [h2]
      _ = (gm : ℂ) • ((L * Lᴴ) * Dσ) := by simp [Matrix.mul_assoc]
  exact ⟨h1, h2, h3, h4⟩

private lemma gnsInner_self_nonneg {d : ℕ} (sigma : Fin d → ℝ) (hSig : ∀ i, 0 ≤ sigma i)
    (A : Matrix (Fin d) (Fin d) ℂ) :
    0 ≤ (gnsInner sigma A A).re ∧ (gnsInner sigma A A).im = 0 := by
  have hexpand : gnsInner sigma A A =
      ∑ i : Fin d, ∑ j : Fin d, (sigma i : ℂ) * (star (A j i) * A j i) := by
    unfold gnsInner
    simp only [Matrix.trace, Matrix.diag]
    apply Finset.sum_congr rfl; intro i _
    rw [Matrix.mul_apply]
    apply Finset.sum_congr rfl; intro j _
    rw [Matrix.diagonal_mul, Matrix.conjTranspose_apply]
    ring
  rw [hexpand, Complex.re_sum, Complex.im_sum]
  constructor
  · apply Finset.sum_nonneg; intro i _
    rw [Complex.re_sum]
    apply Finset.sum_nonneg; intro j _
    have hmul : (star (A j i) * A j i).re = (A j i).re ^ 2 + (A j i).im ^ 2 := by
      simp [Complex.mul_re]; ring
    rw [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero, hmul]
    exact mul_nonneg (hSig i) (by positivity)
  · apply Finset.sum_eq_zero; intro i _
    rw [Complex.im_sum]
    apply Finset.sum_eq_zero; intro j _
    have him : (star (A j i) * A j i).im = 0 := by
      simp [Complex.mul_im]; ring
    rw [Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, him, mul_zero, zero_mul, add_zero]

private lemma gns_symmetry_general {d : ℕ} (sigma : Fin d → ℝ)
    (L : Matrix (Fin d) (Fin d) ℂ) (gp gm : ℝ)
    (hDB : ∀ a b : Fin d, (gm : ℂ) * (sigma a : ℂ) * L a b = (gp : ℂ) * (sigma b : ℂ) * L a b)
    (X Y : Matrix (Fin d) (Fin d) ℂ) :
    gnsInner sigma X (lindblad L gp gm Y) = gnsInner sigma (lindblad L gp gm X) Y := by
  set Dσ : Matrix (Fin d) (Fin d) ℂ := Matrix.diagonal (fun i => (sigma i : ℂ))
  rcases detailed_balance_matrix_forms sigma L gp gm hDB with ⟨h1, h2, h3, h4⟩
  have hJump1 : (gp : ℂ) * gnsInner sigma X (Lᴴ * Y * L) =
      (gm : ℂ) * gnsInner sigma (L * X * Lᴴ) Y := by
    unfold gnsInner
    calc (gp : ℂ) * (Dσ * Xᴴ * (Lᴴ * Y * L)).trace
        = (gp : ℂ) * ((Dσ * Xᴴ * Lᴴ * Y) * L).trace := by simp [Matrix.mul_assoc]
      _ = (gp : ℂ) * (L * (Dσ * Xᴴ * Lᴴ * Y)).trace := by rw [Matrix.trace_mul_comm]
      _ = (((gp : ℂ) • (L * Dσ)) * (Xᴴ * Lᴴ * Y)).trace := by
            simp [Matrix.trace_smul, Matrix.mul_assoc]
      _ = (((gm : ℂ) • (Dσ * L)) * (Xᴴ * Lᴴ * Y)).trace := by rw [← h1]
      _ = (gm : ℂ) * (Dσ * (L * X * Lᴴ)ᴴ * Y).trace := by
            simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
              Matrix.trace_smul]
  have hJump2 : (gm : ℂ) * gnsInner sigma X (L * Y * Lᴴ) =
      (gp : ℂ) * gnsInner sigma (Lᴴ * X * L) Y := by
    unfold gnsInner
    calc (gm : ℂ) * (Dσ * Xᴴ * (L * Y * Lᴴ)).trace
        = (gm : ℂ) * ((Dσ * Xᴴ * L * Y) * Lᴴ).trace := by simp [Matrix.mul_assoc]
      _ = (gm : ℂ) * (Lᴴ * (Dσ * Xᴴ * L * Y)).trace := by rw [Matrix.trace_mul_comm]
      _ = (((gm : ℂ) • (Lᴴ * Dσ)) * (Xᴴ * L * Y)).trace := by
            simp [Matrix.trace_smul, Matrix.mul_assoc]
      _ = (((gp : ℂ) • (Dσ * Lᴴ)) * (Xᴴ * L * Y)).trace := by rw [← h2]
      _ = (gp : ℂ) * (Dσ * (Lᴴ * X * L)ᴴ * Y).trace := by
            simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
              Matrix.trace_smul]
  have hAL1 : gnsInner sigma X (Lᴴ * L * Y) = gnsInner sigma (Lᴴ * L * X) Y := by
    unfold gnsInner
    simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
  have hAL2 : gnsInner sigma X (L * Lᴴ * Y) = gnsInner sigma (L * Lᴴ * X) Y := by
    unfold gnsInner
    simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
  have hAR1 : (gp : ℂ) * gnsInner sigma X (Y * Lᴴ * L) =
      (gp : ℂ) * gnsInner sigma (X * Lᴴ * L) Y := by
    unfold gnsInner
    calc (gp : ℂ) * (Dσ * Xᴴ * (Y * Lᴴ * L)).trace
        = (gp : ℂ) * ((Dσ * Xᴴ * Y) * (Lᴴ * L)).trace := by simp [Matrix.mul_assoc]
      _ = (gp : ℂ) * ((Lᴴ * L) * (Dσ * Xᴴ * Y)).trace := by rw [Matrix.trace_mul_comm]
      _ = (((gp : ℂ) • ((Lᴴ * L) * Dσ)) * (Xᴴ * Y)).trace := by
            simp [Matrix.trace_smul, Matrix.mul_assoc]
      _ = (((gp : ℂ) • (Dσ * (Lᴴ * L))) * (Xᴴ * Y)).trace := by rw [← h3]
      _ = (gp : ℂ) * (Dσ * (X * Lᴴ * L)ᴴ * Y).trace := by
            simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
              Matrix.trace_smul]
  have hAR2 : (gm : ℂ) * gnsInner sigma X (Y * L * Lᴴ) =
      (gm : ℂ) * gnsInner sigma (X * L * Lᴴ) Y := by
    unfold gnsInner
    calc (gm : ℂ) * (Dσ * Xᴴ * (Y * L * Lᴴ)).trace
        = (gm : ℂ) * ((Dσ * Xᴴ * Y) * (L * Lᴴ)).trace := by simp [Matrix.mul_assoc]
      _ = (gm : ℂ) * ((L * Lᴴ) * (Dσ * Xᴴ * Y)).trace := by rw [Matrix.trace_mul_comm]
      _ = (((gm : ℂ) • ((L * Lᴴ) * Dσ)) * (Xᴴ * Y)).trace := by
            simp [Matrix.trace_smul, Matrix.mul_assoc]
      _ = (((gm : ℂ) • (Dσ * (L * Lᴴ))) * (Xᴴ * Y)).trace := by rw [← h4]
      _ = (gm : ℂ) * (Dσ * (X * L * Lᴴ)ᴴ * Y).trace := by
            simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
              Matrix.trace_smul]
  simp only [lindblad, gnsInner_add_right, gnsInner_sub_right, gnsInner_smul_right,
    gnsInner_add_left, gnsInner_sub_left, gnsInner_smul_left, Complex.conj_ofReal]
  linear_combination hJump1 + hJump2 -
    ((1 / 2 : ℝ) : ℂ) * ((gp : ℂ) * hAL1 + hAR1 + (gm : ℂ) * hAL2 + hAR2)

theorem kms_detailed_balance_dirichlet_identity_and_positivity
    {d : ℕ} (sigma : Fin d → ℝ) (L : Matrix (Fin d) (Fin d) ℂ) (gp gm : ℝ)
    (hSig : ∀ i, 0 ≤ sigma i) (hgp : 0 ≤ gp) (hgm : 0 ≤ gm)
    (hDB : ∀ a b : Fin d, (gm : ℂ) * (sigma a : ℂ) * L a b = (gp : ℂ) * (sigma b : ℂ) * L a b) :
    (∀ X Y : Matrix (Fin d) (Fin d) ℂ,
      gnsInner sigma X (lindblad L gp gm Y) = gnsInner sigma (lindblad L gp gm X) Y) ∧
    (∀ X : Matrix (Fin d) (Fin d) ℂ,
      - gnsInner sigma X (lindblad L gp gm X) = commutatorDirichlet sigma L gp gm X ∧
      0 ≤ (- gnsInner sigma X (lindblad L gp gm X)).re ∧
      (- gnsInner sigma X (lindblad L gp gm X)).im = 0) := by
  refine ⟨fun X Y => gns_symmetry_general sigma L gp gm hDB X Y, ?_⟩
  intro X
  set Dσ : Matrix (Fin d) (Fin d) ℂ := Matrix.diagonal (fun i => (sigma i : ℂ))
  rcases detailed_balance_matrix_forms sigma L gp gm hDB with ⟨h1, h2, _, _⟩
  have hC1 : (gp : ℂ) * gnsInner sigma (algComm L X) (algComm L X) =
      (gp : ℂ) * gnsInner sigma X (Lᴴ * L * X) +
      (gm : ℂ) * gnsInner sigma X (X * L * Lᴴ) -
      (gp : ℂ) * gnsInner sigma X (Lᴴ * X * L) -
      (gm : ℂ) * gnsInner sigma X (L * X * Lᴴ) := by
    simp only [algComm, gnsInner_sub_left, gnsInner_sub_right]
    have t1 : gnsInner sigma (L * X) (L * X) = gnsInner sigma X (Lᴴ * L * X) := by
      unfold gnsInner; simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    have t2 : (gp : ℂ) * gnsInner sigma (X * L) (X * L) =
        (gm : ℂ) * gnsInner sigma X (X * L * Lᴴ) := by
      unfold gnsInner
      calc (gp : ℂ) * (Dσ * (X * L)ᴴ * (X * L)).trace
          = (((gp : ℂ) • (Dσ * Lᴴ)) * (Xᴴ * X * L)).trace := by
              simp [Matrix.conjTranspose_mul, Matrix.mul_assoc, Matrix.trace_smul]
        _ = (((gm : ℂ) • (Lᴴ * Dσ)) * (Xᴴ * X * L)).trace := by rw [h2]
        _ = (gm : ℂ) * (Lᴴ * (Dσ * Xᴴ * X * L)).trace := by
              simp [Matrix.mul_assoc, Matrix.trace_smul]
        _ = (gm : ℂ) * ((Dσ * Xᴴ * X * L) * Lᴴ).trace := by rw [Matrix.trace_mul_comm]
        _ = (gm : ℂ) * (Dσ * Xᴴ * (X * L * Lᴴ)).trace := by simp [Matrix.mul_assoc]
    have t3 : gnsInner sigma (L * X) (X * L) = gnsInner sigma X (Lᴴ * X * L) := by
      unfold gnsInner; simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    have t4 : (gp : ℂ) * gnsInner sigma (X * L) (L * X) =
        (gm : ℂ) * gnsInner sigma X (L * X * Lᴴ) := by
      unfold gnsInner
      calc (gp : ℂ) * (Dσ * (X * L)ᴴ * (L * X)).trace
          = (((gp : ℂ) • (Dσ * Lᴴ)) * (Xᴴ * L * X)).trace := by
              simp [Matrix.conjTranspose_mul, Matrix.mul_assoc, Matrix.trace_smul]
        _ = (((gm : ℂ) • (Lᴴ * Dσ)) * (Xᴴ * L * X)).trace := by rw [h2]
        _ = (gm : ℂ) * (Lᴴ * (Dσ * Xᴴ * L * X)).trace := by
              simp [Matrix.mul_assoc, Matrix.trace_smul]
        _ = (gm : ℂ) * ((Dσ * Xᴴ * L * X) * Lᴴ).trace := by rw [Matrix.trace_mul_comm]
        _ = (gm : ℂ) * (Dσ * Xᴴ * (L * X * Lᴴ)).trace := by simp [Matrix.mul_assoc]
    rw [t1, t3]
    linear_combination t2 - t4
  have hC2 : (gm : ℂ) * gnsInner sigma (algComm Lᴴ X) (algComm Lᴴ X) =
      (gm : ℂ) * gnsInner sigma X (L * Lᴴ * X) +
      (gp : ℂ) * gnsInner sigma X (X * Lᴴ * L) -
      (gm : ℂ) * gnsInner sigma X (L * X * Lᴴ) -
      (gp : ℂ) * gnsInner sigma X (Lᴴ * X * L) := by
    simp only [algComm, gnsInner_sub_left, gnsInner_sub_right]
    have t1 : gnsInner sigma (Lᴴ * X) (Lᴴ * X) = gnsInner sigma X (L * Lᴴ * X) := by
      unfold gnsInner
      simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    have t2 : (gm : ℂ) * gnsInner sigma (X * Lᴴ) (X * Lᴴ) =
        (gp : ℂ) * gnsInner sigma X (X * Lᴴ * L) := by
      unfold gnsInner
      calc (gm : ℂ) * (Dσ * (X * Lᴴ)ᴴ * (X * Lᴴ)).trace
          = (((gm : ℂ) • (Dσ * L)) * (Xᴴ * X * Lᴴ)).trace := by
              simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
                Matrix.trace_smul]
        _ = (((gp : ℂ) • (L * Dσ)) * (Xᴴ * X * Lᴴ)).trace := by rw [h1]
        _ = (gp : ℂ) * (L * (Dσ * Xᴴ * X * Lᴴ)).trace := by
              simp [Matrix.mul_assoc, Matrix.trace_smul]
        _ = (gp : ℂ) * ((Dσ * Xᴴ * X * Lᴴ) * L).trace := by rw [Matrix.trace_mul_comm]
        _ = (gp : ℂ) * (Dσ * Xᴴ * (X * Lᴴ * L)).trace := by simp [Matrix.mul_assoc]
    have t3 : gnsInner sigma (Lᴴ * X) (X * Lᴴ) = gnsInner sigma X (L * X * Lᴴ) := by
      unfold gnsInner
      simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    have t4 : (gm : ℂ) * gnsInner sigma (X * Lᴴ) (Lᴴ * X) =
        (gp : ℂ) * gnsInner sigma X (Lᴴ * X * L) := by
      unfold gnsInner
      calc (gm : ℂ) * (Dσ * (X * Lᴴ)ᴴ * (Lᴴ * X)).trace
          = (((gm : ℂ) • (Dσ * L)) * (Xᴴ * Lᴴ * X)).trace := by
              simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
                Matrix.trace_smul]
        _ = (((gp : ℂ) • (L * Dσ)) * (Xᴴ * Lᴴ * X)).trace := by rw [h1]
        _ = (gp : ℂ) * (L * (Dσ * Xᴴ * Lᴴ * X)).trace := by
              simp [Matrix.mul_assoc, Matrix.trace_smul]
        _ = (gp : ℂ) * ((Dσ * Xᴴ * Lᴴ * X) * L).trace := by rw [Matrix.trace_mul_comm]
        _ = (gp : ℂ) * (Dσ * Xᴴ * (Lᴴ * X * L)).trace := by simp [Matrix.mul_assoc]
    rw [t1, t3]
    linear_combination t2 - t4
  have hId : - gnsInner sigma X (lindblad L gp gm X) = commutatorDirichlet sigma L gp gm X := by
    unfold commutatorDirichlet
    rw [hC1, hC2]
    simp only [lindblad, gnsInner_add_right, gnsInner_sub_right, gnsInner_smul_right,
      Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_ofNat]
    ring
  refine ⟨hId, ?_, ?_⟩
  · rw [hId]
    unfold commutatorDirichlet
    rcases gnsInner_self_nonneg sigma hSig (algComm L X) with ⟨hre1, him1⟩
    rcases gnsInner_self_nonneg sigma hSig (algComm Lᴴ X) with ⟨hre2, him2⟩
    simp only [Complex.mul_re, Complex.add_re, Complex.mul_im, Complex.add_im,
      Complex.ofReal_re, Complex.ofReal_im, him1, him2, mul_zero, zero_mul, sub_zero, add_zero]
    have hnn : 0 ≤ gp * (gnsInner sigma (algComm L X) (algComm L X)).re +
        gm * (gnsInner sigma (algComm Lᴴ X) (algComm Lᴴ X)).re :=
      add_nonneg (mul_nonneg hgp hre1) (mul_nonneg hgm hre2)
    linarith
  · rw [hId]
    unfold commutatorDirichlet
    rcases gnsInner_self_nonneg sigma hSig (algComm L X) with ⟨_, him1⟩
    rcases gnsInner_self_nonneg sigma hSig (algComm Lᴴ X) with ⟨_, him2⟩
    simp only [Complex.mul_im, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im,
      him1, him2, mul_zero, zero_mul, add_zero]

-- ============================================================================
-- Section 2: Arbitrary K-Sector HJX Pinching Conditional Expectation,
--                        PosSemidef Kraus Decomposition & Surrogate Inheritance
-- ============================================================================

/-- HJX energy-window block-diagonal pinching projection on `Matrix (Fin d) (Fin d) ℂ`. -/
def hjxPinch {d : ℕ} (part : Fin d → ℕ) (X : Matrix (Fin d) (Fin d) ℂ) :
    Matrix (Fin d) (Fin d) ℂ :=
  Matrix.of (fun i j => if part i = part j then X i j else 0)

private lemma posSemidef_sum_mat {d ι : Type*} [Fintype d] [DecidableEq d]
    (s : Finset ι) (f : ι → Matrix d d ℂ) (hf : ∀ k ∈ s, (f k).PosSemidef) :
    (∑ k ∈ s, f k).PosSemidef := by
  classical
  induction s using Finset.induction_on with
  | empty => simp only [Finset.sum_empty]; exact Matrix.PosSemidef.zero
  | insert a s ha ih =>
    rw [Finset.sum_insert ha]
    exact (hf a (Finset.mem_insert_self a s)).add
      (ih fun k hk => hf k (Finset.mem_insert_of_mem hk))

theorem hjx_pinching_conditional_expectation_and_inheritance
    {d : ℕ} (part : Fin d → ℕ) (sigma : Fin d → ℝ) :
    hjxPinch part 1 = 1 ∧
    (∀ X : Matrix (Fin d) (Fin d) ℂ, hjxPinch part (hjxPinch part X) = hjxPinch part X) ∧
    (∀ X : Matrix (Fin d) (Fin d) ℂ, (hjxPinch part X)ᴴ = hjxPinch part Xᴴ) ∧
    (∀ A X B : Matrix (Fin d) (Fin d) ℂ,
      hjxPinch part A = A → hjxPinch part B = B →
      hjxPinch part (A * X * B) = A * hjxPinch part X * B) ∧
    (∀ X : Matrix (Fin d) (Fin d) ℂ, X.PosSemidef → (hjxPinch part X).PosSemidef) ∧
    (∀ X Y : Matrix (Fin d) (Fin d) ℂ,
      gnsInner sigma X (hjxPinch part Y) = gnsInner sigma (hjxPinch part X) Y) ∧
    (∀ (L_op : Matrix (Fin d) (Fin d) ℂ → Matrix (Fin d) (Fin d) ℂ),
      (∀ X Y, gnsInner sigma X (L_op Y) = gnsInner sigma (L_op X) Y) →
      (∀ X Y, hjxPinch part X = X → hjxPinch part Y = Y →
        gnsInner sigma X (hjxPinch part (L_op Y)) = gnsInner sigma (hjxPinch part (L_op X)) Y) ∧
      (∀ X, hjxPinch part X = X →
        gnsInner sigma X (hjxPinch part (L_op X)) = gnsInner sigma X (L_op X))) := by
  have hSelfAdj : ∀ X Y : Matrix (Fin d) (Fin d) ℂ,
      gnsInner sigma X (hjxPinch part Y) = gnsInner sigma (hjxPinch part X) Y := by
    intro X Y
    unfold gnsInner
    simp only [Matrix.trace, Matrix.diag]
    apply Finset.sum_congr rfl; intro i _
    rw [Matrix.mul_apply, Matrix.mul_apply]
    apply Finset.sum_congr rfl; intro j _
    rw [Matrix.diagonal_mul, Matrix.diagonal_mul, Matrix.conjTranspose_apply,
      Matrix.conjTranspose_apply]
    simp only [hjxPinch, Matrix.of_apply]
    by_cases h : part j = part i
    · rw [h]; simp
    · simp [h]
  refine ⟨?_, ?_, ?_, ?_, ?_, hSelfAdj, ?_⟩
  · ext i j
    simp only [hjxPinch, Matrix.of_apply, Matrix.one_apply]
    by_cases hij : i = j
    · subst hij; simp
    · simp [hij]
  · intro X; ext i j
    simp only [hjxPinch, Matrix.of_apply]
    by_cases h : part i = part j <;> simp [h]
  · intro X; ext i j
    simp only [Matrix.conjTranspose_apply, hjxPinch, Matrix.of_apply]
    by_cases h : part i = part j
    · rw [h]; simp
    · simp [h, Ne.symm h]
  · intro A X B hA hB
    have hA0 : ∀ u v, part u ≠ part v → A u v = 0 := by
      intro u v hne
      have := congrArg (fun M : Matrix (Fin d) (Fin d) ℂ => M u v) hA
      simp only [hjxPinch, Matrix.of_apply, hne, ↓reduceIte] at this
      exact this.symm
    have hB0 : ∀ u v, part u ≠ part v → B u v = 0 := by
      intro u v hne
      have := congrArg (fun M : Matrix (Fin d) (Fin d) ℂ => M u v) hB
      simp only [hjxPinch, Matrix.of_apply, hne, ↓reduceIte] at this
      exact this.symm
    ext i j
    simp only [hjxPinch, Matrix.of_apply, Matrix.mul_apply]
    by_cases hij : part i = part j
    · simp only [hij, ↓reduceIte]
      apply Finset.sum_congr rfl; intro l _
      by_cases hlj : part l = part j
      · have hil : part i = part l := hij.trans hlj.symm
        congr 1
        apply Finset.sum_congr rfl; intro k _
        by_cases hik : part i = part k
        · have hkl : part k = part l := hik.symm.trans hil
          simp [hkl]
        · rw [hA0 i k hik]; simp
      · rw [hB0 l j hlj]; simp
    · simp only [hij, ↓reduceIte]
      symm
      apply Finset.sum_eq_zero; intro l _
      by_cases hlj : part l = part j
      · have hil : part i ≠ part l := fun h => hij (h.trans hlj)
        have hinner : ∑ k : Fin d, A i k * (if part k = part l then X k l else 0) = 0 := by
          apply Finset.sum_eq_zero; intro k _
          by_cases hkl : part k = part l
          · have hik : part i ≠ part k := fun h => hil (h.trans hkl)
            rw [hA0 i k hik]; simp
          · simp [hkl]
        rw [hinner, zero_mul]
      · rw [hB0 l j hlj, mul_zero]
  · intro X hX
    let S : Finset ℕ := Finset.image part Finset.univ
    let P : ℕ → Matrix (Fin d) (Fin d) ℂ :=
      fun k => Matrix.diagonal (fun i => if part i = k then (1 : ℂ) else 0)
    have hKraus : hjxPinch part X = ∑ k ∈ S, P k * X * (P k)ᴴ := by
      ext i j
      simp only [hjxPinch, Matrix.of_apply, Matrix.sum_apply]
      have hterm : ∀ k : ℕ, (P k * X * (P k)ᴴ) i j =
          if part i = k ∧ part j = k then X i j else 0 := by
        intro k
        have hPh : (P k)ᴴ = P k := by
          ext u v; by_cases huv : u = v
          · subst huv; by_cases hpk : part u = k <;> simp [P, hpk]
          · simp [P, huv, Ne.symm huv]
        rw [hPh]
        simp only [P, Matrix.diagonal_mul, Matrix.mul_diagonal]
        by_cases hi : part i = k <;> by_cases hj : part j = k <;> simp [hi, hj]
      simp_rw [hterm]
      by_cases hij : part i = part j
      · simp only [hij, ↓reduceIte]
        symm
        rw [Finset.sum_eq_single (part j)]
        · simp
        · intro k _ hne; simp [Ne.symm hne]
        · intro hnot
          exact absurd (Finset.mem_image.mpr ⟨j, Finset.mem_univ j, rfl⟩) hnot
      · simp only [hij, ↓reduceIte]
        symm
        apply Finset.sum_eq_zero; intro k _
        have hnot : ¬ (part i = k ∧ part j = k) := by
          rintro ⟨h1, h2⟩; exact hij (h1.trans h2.symm)
        simp [hnot]
    rw [hKraus]
    exact posSemidef_sum_mat S (fun k => P k * X * (P k)ᴴ)
      (fun k _ => hX.mul_mul_conjTranspose_same (P k))
  · intro L_op hSym
    refine ⟨?_, ?_⟩
    · intro X Y hX hY
      calc gnsInner sigma X (hjxPinch part (L_op Y))
          = gnsInner sigma (hjxPinch part X) (L_op Y) := hSelfAdj X (L_op Y)
        _ = gnsInner sigma X (L_op Y) := by rw [hX]
        _ = gnsInner sigma (L_op X) Y := hSym X Y
        _ = gnsInner sigma (L_op X) (hjxPinch part Y) := by rw [hY]
        _ = gnsInner sigma (hjxPinch part (L_op X)) Y := hSelfAdj (L_op X) Y
    · intro X hX
      rw [hSelfAdj X (L_op X), hX]

-- ============================================================================
-- Section 3: Discrete & Continuous Bakry–Émery Intertwining ⇒ MLSI
-- ============================================================================

theorem bakry_emery_intertwining_implies_discrete_and_continuous_mlsi :
    (∀ (E I : ℕ → ℝ) (q : ℝ),
      0 ≤ q → q < 1 →
      (∀ k, 0 ≤ I k) →
      (∀ k, E k - E (k + 1) = I k) →
      (∀ k, I (k + 1) ≤ q * I k) →
      (∀ k : ℕ, I k ≤ q ^ k * I 0) ∧
      (∀ N : ℕ, E 0 - E N ≤ ((1 - q ^ N) / (1 - q)) * I 0) ∧
      (Filter.Tendsto E Filter.atTop (nhds 0) → E 0 ≤ I 0 / (1 - q))) ∧
    (∀ (E I I' : ℝ → ℝ) (κ : ℝ),
      0 < κ →
      (∀ t : ℝ, 0 ≤ t → HasDerivAt E (-I t) t) →
      (∀ t : ℝ, 0 ≤ t → HasDerivAt I (I' t) t) →
      (∀ t : ℝ, 0 ≤ t → I' t ≤ -2 * κ * I t) →
      (∀ t : ℝ, 0 ≤ t → I t ≤ Real.exp (-2 * κ * t) * I 0) ∧
      (∀ t : ℝ, 0 ≤ t → E 0 - E t ≤ (I 0 / (2 * κ)) * (1 - Real.exp (-2 * κ * t))) ∧
      (Filter.Tendsto E Filter.atTop (nhds 0) → 2 * κ * E 0 ≤ I 0)) := by
  refine ⟨?_, ?_⟩
  · intro E I q hq0 hq1 hI_nn hBal hBE
    have hDecay : ∀ k : ℕ, I k ≤ q ^ k * I 0 := by
      intro k
      induction k with
      | zero => simp
      | succ m ih =>
        calc I (m + 1) ≤ q * I m := hBE m
          _ ≤ q * (q ^ m * I 0) := mul_le_mul_of_nonneg_left ih hq0
          _ = q ^ (m + 1) * I 0 := by rw [pow_succ']; ring
    have hFinite : ∀ N : ℕ, E 0 - E N ≤ ((1 - q ^ N) / (1 - q)) * I 0 := by
      intro N
      have h1q : 0 < 1 - q := sub_pos.mpr hq1
      induction N with
      | zero => simp
      | succ m ih =>
        have htel : E 0 - E (m + 1) = (E 0 - E m) + I m := by linarith [hBal m]
        have hstep := add_le_add ih (hDecay m)
        have hsum : ((1 - q ^ m) / (1 - q)) * I 0 + q ^ m * I 0 =
            ((1 - q ^ (m + 1)) / (1 - q)) * I 0 := by
          rw [pow_succ]
          field_simp [ne_of_gt h1q]
          ring
        linarith
    refine ⟨hDecay, hFinite, ?_⟩
    intro hTend
    have h1q : 0 < 1 - q := sub_pos.mpr hq1
    have hbound : ∀ N : ℕ, E 0 - I 0 / (1 - q) ≤ E N := by
      intro N
      have hqN : 0 ≤ q ^ N := pow_nonneg hq0 N
      have hle : ((1 - q ^ N) / (1 - q)) * I 0 ≤ I 0 / (1 - q) := by
        have hfrac : (1 - q ^ N) / (1 - q) ≤ 1 / (1 - q) :=
          div_le_div_of_nonneg_right (by linarith) (le_of_lt h1q)
        have := mul_le_mul_of_nonneg_right hfrac (hI_nn 0)
        linarith [show (1 / (1 - q)) * I 0 = I 0 / (1 - q) by ring]
      linarith [hFinite N]
    have hlim : E 0 - I 0 / (1 - q) ≤ 0 :=
      ge_of_tendsto hTend (Filter.Eventually.of_forall hbound)
    linarith
  · intro E I I' κ hκ hE_deriv hI_deriv hBE
    have hExpDecay : ∀ t : ℝ, 0 ≤ t → I t ≤ Real.exp (-2 * κ * t) * I 0 := by
      intro t ht
      let g1 : ℝ → ℝ := fun s => Real.exp (2 * κ * s) * I s
      have hg1_deriv : ∀ s : ℝ, 0 ≤ s →
          HasDerivAt g1 (Real.exp (2 * κ * s) * (2 * κ * I s + I' s)) s := by
        intro s hs
        have hlin : HasDerivAt (fun u : ℝ => 2 * κ * u) (2 * κ) s := by
          simpa using (hasDerivAt_id s).const_mul (2 * κ)
        have hexp := hlin.exp
        have hmul := hexp.mul (hI_deriv s hs)
        convert hmul using 1
        ring
      have hanti : AntitoneOn g1 (Set.Ici 0) := by
        apply antitoneOn_of_deriv_nonpos (convex_Ici 0)
        · intro s hs
          simp only [Set.mem_Ici] at hs
          exact (hg1_deriv s hs).continuousAt.continuousWithinAt
        · intro s hs
          rw [interior_Ici] at hs
          simp only [Set.mem_Ioi] at hs
          exact (hg1_deriv s (le_of_lt hs)).differentiableAt.differentiableWithinAt
        · intro s hs
          rw [interior_Ici] at hs
          simp only [Set.mem_Ioi] at hs
          rw [(hg1_deriv s (le_of_lt hs)).deriv]
          have hexp_nn : 0 ≤ Real.exp (2 * κ * s) := le_of_lt (Real.exp_pos _)
          have hneg : 2 * κ * I s + I' s ≤ 0 := by linarith [hBE s (le_of_lt hs)]
          exact mul_nonpos_of_nonneg_of_nonpos hexp_nn hneg
      have hle : g1 t ≤ g1 0 := hanti (Set.mem_Ici.mpr (le_refl 0)) (Set.mem_Ici.mpr ht) ht
      dsimp only [g1] at hle
      simp only [mul_zero, Real.exp_zero, one_mul] at hle
      have hmul := mul_le_mul_of_nonneg_left hle (le_of_lt (Real.exp_pos (-2 * κ * t)))
      have hcancel : Real.exp (-2 * κ * t) * (Real.exp (2 * κ * t) * I t) = I t := by
        rw [← mul_assoc, ← Real.exp_add]
        have : -2 * κ * t + 2 * κ * t = 0 := by ring
        rw [this, Real.exp_zero, one_mul]
      linarith
    have hFinite : ∀ t : ℝ, 0 ≤ t → E 0 - E t ≤ (I 0 / (2 * κ)) * (1 - Real.exp (-2 * κ * t)) := by
      intro t ht
      let g2 : ℝ → ℝ := fun s => E s - (I 0 / (2 * κ)) * Real.exp (-2 * κ * s)
      have hg2_deriv : ∀ s : ℝ, 0 ≤ s →
          HasDerivAt g2 (-I s + I 0 * Real.exp (-2 * κ * s)) s := by
        intro s hs
        have hlin : HasDerivAt (fun u : ℝ => -2 * κ * u) (-2 * κ) s := by
          simpa using (hasDerivAt_id s).const_mul (-2 * κ)
        have hexp := hlin.exp
        have hmul := hexp.const_mul (I 0 / (2 * κ))
        have hsub := (hE_deriv s hs).sub hmul
        convert hsub using 1
        field_simp [ne_of_gt hκ]
        ring
      have hmono : MonotoneOn g2 (Set.Ici 0) := by
        apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
        · intro s hs
          simp only [Set.mem_Ici] at hs
          exact (hg2_deriv s hs).continuousAt.continuousWithinAt
        · intro s hs
          rw [interior_Ici] at hs
          simp only [Set.mem_Ioi] at hs
          exact (hg2_deriv s (le_of_lt hs)).differentiableAt.differentiableWithinAt
        · intro s hs
          rw [interior_Ici] at hs
          simp only [Set.mem_Ioi] at hs
          rw [(hg2_deriv s (le_of_lt hs)).deriv]
          have hdec := hExpDecay s (le_of_lt hs)
          linarith
      have hle : g2 0 ≤ g2 t := hmono (Set.mem_Ici.mpr (le_refl 0)) (Set.mem_Ici.mpr ht) ht
      dsimp only [g2] at hle
      simp only [mul_zero, Real.exp_zero, mul_one] at hle
      linarith
    refine ⟨hExpDecay, hFinite, ?_⟩
    intro hTend
    have hExpZero : Filter.Tendsto (fun t : ℝ => Real.exp (-2 * κ * t)) Filter.atTop (nhds 0) := by
      have hlin : Filter.Tendsto (fun t : ℝ => (-2 * κ) * t) Filter.atTop Filter.atBot :=
        Filter.Tendsto.const_mul_atTop_of_neg (by linarith) Filter.tendsto_id
      exact Real.tendsto_exp_atBot.comp hlin
    have hRhsTend : Filter.Tendsto
        (fun t : ℝ => E t - (I 0 / (2 * κ)) * Real.exp (-2 * κ * t)) Filter.atTop (nhds 0) := by
      have h1 := hExpZero.const_mul (I 0 / (2 * κ))
      simpa using hTend.sub h1
    have hev : ∀ᶠ t : ℝ in Filter.atTop,
        E 0 - I 0 / (2 * κ) ≤ E t - (I 0 / (2 * κ)) * Real.exp (-2 * κ * t) := by
      filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with t ht
      linarith [hFinite t ht]
    have hlim : E 0 - I 0 / (2 * κ) ≤ 0 := ge_of_tendsto hRhsTend hev
    have h2κ : 0 < 2 * κ := by linarith
    have hdiv : E 0 ≤ I 0 / (2 * κ) := by linarith
    have hmul := (le_div_iff₀ h2κ).mp hdiv
    linarith

-- ============================================================================
-- Section 4: HJX Exponential-Logarithm Fiber Trace
--                               Cancellation & Dyadic O(2^{-n}) Cauchy Convergence
-- ============================================================================

/-- HJX fiber trace weight `σ_i * exp(-2^n (s + 2^{-n} log σ_i))`. -/
noncomputable def hjxFiberWeight {d : ℕ} (sigma : Fin d → ℝ) (n : ℕ) (s : ℝ) (i : Fin d) : ℝ :=
  sigma i * Real.exp (-(2 : ℝ) ^ n * (s + (2 : ℝ) ^ (-(n : ℤ)) * Real.log (sigma i)))

theorem hjx_fiber_trace_cancellation_and_dyadic_cauchy {d : ℕ}
    (sigma : Fin d → ℝ) (hSig : ∀ i, 0 < sigma i) :
    (∀ (n : ℕ) (s : ℝ),
      (∀ i : Fin d, hjxFiberWeight sigma n s i = Real.exp (-(2 : ℝ) ^ n * s)) ∧
      (∀ A B : Matrix (Fin d) (Fin d) ℂ,
        (Matrix.diagonal (fun i => (hjxFiberWeight sigma n s i : ℂ)) * A * B).trace =
        (Matrix.diagonal (fun i => (hjxFiberWeight sigma n s i : ℂ)) * B * A).trace)) ∧
    (∀ (F : ℕ → ℝ) (F_inf F_bdy c : ℝ) (n0 : ℕ),
      0 ≤ c →
      (∀ k : ℕ, n0 ≤ k → F k = (1 - c / (2 : ℝ) ^ k) * F_inf + (c / (2 : ℝ) ^ k) * F_bdy) →
      (∀ n m : ℕ, n0 ≤ n → n ≤ m →
        F m - F n = c * ((2 : ℝ) ^ (m - n) - 1) / (2 : ℝ) ^ m * (F_inf - F_bdy) ∧
        |F m - F n| ≤ c * |F_inf - F_bdy| / (2 : ℝ) ^ n) ∧
      CauchySeq F ∧
      Filter.Tendsto F Filter.atTop (nhds F_inf)) := by
  refine ⟨?_, ?_⟩
  · intro n s
    have hCancel : ∀ i : Fin d, hjxFiberWeight sigma n s i = Real.exp (-(2 : ℝ) ^ n * s) := by
      intro i
      unfold hjxFiberWeight
      have h2n_ne : (2 : ℝ) ^ n ≠ 0 := pow_ne_zero n two_ne_zero
      have harg : -(2 : ℝ) ^ n * (s + (2 : ℝ) ^ (-(n : ℤ)) * Real.log (sigma i)) =
          -(2 : ℝ) ^ n * s + (-Real.log (sigma i)) := by
        rw [_root_.zpow_neg, zpow_natCast]
        field_simp [h2n_ne]
        ring
      rw [harg, Real.exp_add, Real.exp_neg, Real.exp_log (hSig i)]
      have hsi_ne : sigma i ≠ 0 := ne_of_gt (hSig i)
      field_simp [hsi_ne]
    refine ⟨hCancel, ?_⟩
    intro A B
    have hDiag : Matrix.diagonal (fun i : Fin d => (hjxFiberWeight sigma n s i : ℂ)) =
        ((Real.exp (-(2 : ℝ) ^ n * s) : ℂ)) • (1 : Matrix (Fin d) (Fin d) ℂ) := by
      ext i j
      by_cases hij : i = j
      · subst hij; simp [hCancel i]
      · simp [hij]
    rw [hDiag, Matrix.smul_mul, Matrix.one_mul, Matrix.smul_mul, Matrix.trace_smul,
      Matrix.smul_mul, Matrix.one_mul, Matrix.smul_mul, Matrix.trace_smul, Matrix.trace_mul_comm]
  · intro F F_inf F_bdy c n0 hc hForm
    have hDiff : ∀ n m : ℕ, n0 ≤ n → n ≤ m →
        F m - F n = c * ((2 : ℝ) ^ (m - n) - 1) / (2 : ℝ) ^ m * (F_inf - F_bdy) ∧
        |F m - F n| ≤ c * |F_inf - F_bdy| / (2 : ℝ) ^ n := by
      intro n m hn0 hnm
      have hm0 : n0 ≤ m := le_trans hn0 hnm
      have hFm := hForm m hm0
      have hFn := hForm n hn0
      have h2m_pos : (0 : ℝ) < (2 : ℝ) ^ m := pow_pos two_pos m
      have h2n_pos : (0 : ℝ) < (2 : ℝ) ^ n := pow_pos two_pos n
      have h2mn_pos : (0 : ℝ) < (2 : ℝ) ^ (m - n) := pow_pos two_pos (m - n)
      have hPowSplit : (2 : ℝ) ^ m = (2 : ℝ) ^ (m - n) * (2 : ℝ) ^ n := by
        calc (2 : ℝ) ^ m = (2 : ℝ) ^ ((m - n) + n) := by rw [Nat.sub_add_cancel hnm]
          _ = (2 : ℝ) ^ (m - n) * (2 : ℝ) ^ n := pow_add 2 (m - n) n
      have hExact : F m - F n = c * ((2 : ℝ) ^ (m - n) - 1) / (2 : ℝ) ^ m * (F_inf - F_bdy) := by
        rw [hFm, hFn, hPowSplit]
        field_simp [ne_of_gt h2mn_pos, ne_of_gt h2n_pos]
        ring
      refine ⟨hExact, ?_⟩
      rw [hExact, abs_mul, abs_div, abs_mul, abs_of_nonneg hc, abs_of_pos h2m_pos]
      have h2mn_ge1 : (1 : ℝ) ≤ (2 : ℝ) ^ (m - n) := one_le_pow₀ (by norm_num)
      rw [abs_of_nonneg (sub_nonneg.mpr h2mn_ge1)]
      have hfrac_le : c * ((2 : ℝ) ^ (m - n) - 1) / (2 : ℝ) ^ m ≤ c / (2 : ℝ) ^ n := by
        rw [hPowSplit]
        have hstep : c * ((2 : ℝ) ^ (m - n) - 1) ≤ c * (2 : ℝ) ^ (m - n) :=
          mul_le_mul_of_nonneg_left (by linarith) hc
        have hdiv : c * ((2 : ℝ) ^ (m - n) - 1) / ((2 : ℝ) ^ (m - n) * (2 : ℝ) ^ n) ≤
            c * (2 : ℝ) ^ (m - n) / ((2 : ℝ) ^ (m - n) * (2 : ℝ) ^ n) :=
          div_le_div_of_nonneg_right hstep (le_of_lt (mul_pos h2mn_pos h2n_pos))
        have hsimp : c * (2 : ℝ) ^ (m - n) / ((2 : ℝ) ^ (m - n) * (2 : ℝ) ^ n) = c / (2 : ℝ) ^ n := by
          field_simp [ne_of_gt h2mn_pos, ne_of_gt h2n_pos]
        linarith
      have hmul := mul_le_mul_of_nonneg_right hfrac_le (abs_nonneg (F_inf - F_bdy))
      linarith [show c / (2 : ℝ) ^ n * |F_inf - F_bdy| = c * |F_inf - F_bdy| / (2 : ℝ) ^ n by ring]
    have hTend : Filter.Tendsto F Filter.atTop (nhds F_inf) := by
      have hinv2 : Filter.Tendsto (fun k : ℕ => ((1 / 2 : ℝ) ^ k)) Filter.atTop (nhds 0) :=
        tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
      have htail : Filter.Tendsto (fun k : ℕ => c * (F_bdy - F_inf) * ((1 / 2 : ℝ) ^ k))
          Filter.atTop (nhds 0) := by
        simpa using hinv2.const_mul (c * (F_bdy - F_inf))
      have hlim : Filter.Tendsto (fun k : ℕ => F_inf + c * (F_bdy - F_inf) * ((1 / 2 : ℝ) ^ k))
          Filter.atTop (nhds F_inf) := by
        simpa using htail.const_add F_inf
      refine hlim.congr' ?_
      filter_upwards [Filter.eventually_ge_atTop n0] with k hk
      rw [hForm k hk, one_div, inv_pow]
      ring
    exact ⟨hDiff, hTend.cauchySeq, hTend⟩

-- ============================================================================
-- Section 5: True τ_n-Symmetric HJX Centralizer Lift &
--                               Shifted-Fiber Bimodule Leibniz / Fourier Mode
-- ============================================================================

/-- HJX dual-circle lifted inner product on complex `θ`-symbol families. -/
def hjxLiftInner {M d : ℕ} (wt : Fin M → ℝ) (sigma : Fin d → ℝ)
    (X Y : Fin M → Matrix (Fin d) (Fin d) ℂ) : ℂ :=
  ∑ th : Fin M, (wt th : ℂ) * gnsInner sigma (X th) (Y th)

/-- `φ`-phase-twisted Bohr-shift commutator `L * X - exp(-i φ) • (X * L)`. -/
noncomputable def twistedComm {d : ℕ} (L : Matrix (Fin d) (Fin d) ℂ) (φ : ℝ)
    (X : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  L * X - Complex.exp (-(Complex.I * (φ : ℂ))) • (X * L)

/-- `φ`-phase-twisted Bohr-frequency Lindbladian in the Heisenberg picture:
    `ℒ_φ(X) = gp (e^{-i φ} Lᴴ X L - ½{Lᴴ L, X}) + gm (e^{+i φ} L X Lᴴ - ½{L Lᴴ, X})`. -/
noncomputable def twistedLindblad {d : ℕ} (L : Matrix (Fin d) (Fin d) ℂ) (gp gm φ : ℝ)
    (X : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  (gp : ℂ) • (Complex.exp (-(Complex.I * (φ : ℂ))) • (Lᴴ * X * L) -
      ((1 / 2 : ℝ) : ℂ) • (Lᴴ * L * X + X * Lᴴ * L)) +
  (gm : ℂ) • (Complex.exp (Complex.I * (φ : ℂ)) • (L * X * Lᴴ) -
      ((1 / 2 : ℝ) : ℂ) • (L * Lᴴ * X + X * L * Lᴴ))

/-- Exact `φ`-twisted commutator Dirichlet form:
    `½ (gp ‖L X - e^{-i φ} X L‖_σ² + gm ‖Lᴴ X - e^{+i φ} X Lᴴ‖_σ²)`. -/
noncomputable def twistedDirichlet {d : ℕ} (sigma : Fin d → ℝ)
    (L : Matrix (Fin d) (Fin d) ℂ) (gp gm φ : ℝ) (X : Matrix (Fin d) (Fin d) ℂ) : ℂ :=
  ((1 / 2 : ℝ) : ℂ) *
    ((gp : ℂ) * gnsInner sigma (twistedComm L φ X) (twistedComm L φ X) +
     (gm : ℂ) * gnsInner sigma (twistedComm Lᴴ (-φ) X) (twistedComm Lᴴ (-φ) X))

/-- True `θ`-twisted HJX centralizer lift in Fourier `θ`-symbol representation with Bohr shift `dw`. -/
noncomputable def hjxTrueLift {M d : ℕ} (L : Matrix (Fin d) (Fin d) ℂ) (gp gm dw : ℝ)
    (θ : Fin M → ℝ) (Y : Fin M → Matrix (Fin d) (Fin d) ℂ) : Fin M → Matrix (Fin d) (Fin d) ℂ :=
  fun m => twistedLindblad L gp gm (θ m * dw) (Y m)

/-- Lifted dual-circle `θ`-twisted commutator Dirichlet form on `θ`-symbol families. -/
noncomputable def hjxLiftDirichlet {M d : ℕ} (wt : Fin M → ℝ) (sigma : Fin d → ℝ)
    (L : Matrix (Fin d) (Fin d) ℂ) (gp gm dw : ℝ) (θ : Fin M → ℝ)
    (X : Fin M → Matrix (Fin d) (Fin d) ℂ) : ℂ :=
  ∑ m : Fin M, (wt m : ℂ) * twistedDirichlet sigma L gp gm (θ m * dw) (X m)

/-- Shifted-fiber bimodule derivation `∂_w(A)^{fib}(s) = L * A(s) - A(s - dw) * L`. -/
def hjxShiftedDeriv {d : ℕ} (L : Matrix (Fin d) (Fin d) ℂ) (dw : ℝ)
    (A : ℝ → Matrix (Fin d) (Fin d) ℂ) (s : ℝ) : Matrix (Fin d) (Fin d) ℂ :=
  L * A s - A (s - dw) * L

private lemma exp_imag_phase_props (φ : ℝ) :
    starRingEnd ℂ (Complex.exp (-(Complex.I * (φ : ℂ)))) = Complex.exp (Complex.I * (φ : ℂ)) ∧
    starRingEnd ℂ (Complex.exp (Complex.I * (φ : ℂ))) = Complex.exp (-(Complex.I * (φ : ℂ))) ∧
    Complex.exp (Complex.I * (φ : ℂ)) * Complex.exp (-(Complex.I * (φ : ℂ))) = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [← Complex.exp_conj]; congr 1
    simp [map_neg, map_mul, Complex.conj_I, Complex.conj_ofReal]
  · rw [← Complex.exp_conj]; congr 1
    simp [map_mul, Complex.conj_I, Complex.conj_ofReal]
  · rw [← Complex.exp_add, add_neg_cancel, Complex.exp_zero]

private lemma twisted_gns_symmetry_and_dirichlet {d : ℕ} (sigma : Fin d → ℝ)
    (L : Matrix (Fin d) (Fin d) ℂ) (gp gm φ : ℝ)
    (hDB : ∀ a b : Fin d, (gm : ℂ) * (sigma a : ℂ) * L a b = (gp : ℂ) * (sigma b : ℂ) * L a b) :
    (∀ X Y : Matrix (Fin d) (Fin d) ℂ,
      gnsInner sigma X (twistedLindblad L gp gm φ Y) =
      gnsInner sigma (twistedLindblad L gp gm φ X) Y) ∧
    (∀ X : Matrix (Fin d) (Fin d) ℂ,
      - gnsInner sigma X (twistedLindblad L gp gm φ X) = twistedDirichlet sigma L gp gm φ X) := by
  set Dσ : Matrix (Fin d) (Fin d) ℂ := Matrix.diagonal (fun i => (sigma i : ℂ))
  rcases detailed_balance_matrix_forms sigma L gp gm hDB with ⟨h1, h2, h3, h4⟩
  rcases exp_imag_phase_props φ with ⟨hstar_neg, hstar_pos, hprod_one⟩
  have hprod_one' : Complex.exp (-(Complex.I * (φ : ℂ))) * Complex.exp (Complex.I * (φ : ℂ)) = 1 := by
    rw [mul_comm, hprod_one]
  have hJump1 : ∀ X Y : Matrix (Fin d) (Fin d) ℂ,
      (gp : ℂ) * gnsInner sigma X (Lᴴ * Y * L) = (gm : ℂ) * gnsInner sigma (L * X * Lᴴ) Y := by
    intro X Y; unfold gnsInner
    calc (gp : ℂ) * (Dσ * Xᴴ * (Lᴴ * Y * L)).trace
        = (gp : ℂ) * ((Dσ * Xᴴ * Lᴴ * Y) * L).trace := by simp [Matrix.mul_assoc]
      _ = (gp : ℂ) * (L * (Dσ * Xᴴ * Lᴴ * Y)).trace := by rw [Matrix.trace_mul_comm]
      _ = (((gp : ℂ) • (L * Dσ)) * (Xᴴ * Lᴴ * Y)).trace := by
            simp [Matrix.trace_smul, Matrix.mul_assoc]
      _ = (((gm : ℂ) • (Dσ * L)) * (Xᴴ * Lᴴ * Y)).trace := by rw [← h1]
      _ = (gm : ℂ) * (Dσ * (L * X * Lᴴ)ᴴ * Y).trace := by
            simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
              Matrix.trace_smul]
  have hJump2 : ∀ X Y : Matrix (Fin d) (Fin d) ℂ,
      (gm : ℂ) * gnsInner sigma X (L * Y * Lᴴ) = (gp : ℂ) * gnsInner sigma (Lᴴ * X * L) Y := by
    intro X Y; unfold gnsInner
    calc (gm : ℂ) * (Dσ * Xᴴ * (L * Y * Lᴴ)).trace
        = (gm : ℂ) * ((Dσ * Xᴴ * L * Y) * Lᴴ).trace := by simp [Matrix.mul_assoc]
      _ = (gm : ℂ) * (Lᴴ * (Dσ * Xᴴ * L * Y)).trace := by rw [Matrix.trace_mul_comm]
      _ = (((gm : ℂ) • (Lᴴ * Dσ)) * (Xᴴ * L * Y)).trace := by
            simp [Matrix.trace_smul, Matrix.mul_assoc]
      _ = (((gp : ℂ) • (Dσ * Lᴴ)) * (Xᴴ * L * Y)).trace := by rw [← h2]
      _ = (gp : ℂ) * (Dσ * (Lᴴ * X * L)ᴴ * Y).trace := by
            simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
              Matrix.trace_smul]
  refine ⟨?_, ?_⟩
  · intro X Y
    have hAL1 : gnsInner sigma X (Lᴴ * L * Y) = gnsInner sigma (Lᴴ * L * X) Y := by
      unfold gnsInner
      simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    have hAL2 : gnsInner sigma X (L * Lᴴ * Y) = gnsInner sigma (L * Lᴴ * X) Y := by
      unfold gnsInner
      simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    have hAR1 : (gp : ℂ) * gnsInner sigma X (Y * Lᴴ * L) =
        (gp : ℂ) * gnsInner sigma (X * Lᴴ * L) Y := by
      unfold gnsInner
      calc (gp : ℂ) * (Dσ * Xᴴ * (Y * Lᴴ * L)).trace
          = (gp : ℂ) * ((Dσ * Xᴴ * Y) * (Lᴴ * L)).trace := by simp [Matrix.mul_assoc]
        _ = (gp : ℂ) * ((Lᴴ * L) * (Dσ * Xᴴ * Y)).trace := by rw [Matrix.trace_mul_comm]
        _ = (((gp : ℂ) • ((Lᴴ * L) * Dσ)) * (Xᴴ * Y)).trace := by
              simp [Matrix.trace_smul, Matrix.mul_assoc]
        _ = (((gp : ℂ) • (Dσ * (Lᴴ * L))) * (Xᴴ * Y)).trace := by rw [← h3]
        _ = (gp : ℂ) * (Dσ * (X * Lᴴ * L)ᴴ * Y).trace := by
              simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
                Matrix.trace_smul]
    have hAR2 : (gm : ℂ) * gnsInner sigma X (Y * L * Lᴴ) =
        (gm : ℂ) * gnsInner sigma (X * L * Lᴴ) Y := by
      unfold gnsInner
      calc (gm : ℂ) * (Dσ * Xᴴ * (Y * L * Lᴴ)).trace
          = (gm : ℂ) * ((Dσ * Xᴴ * Y) * (L * Lᴴ)).trace := by simp [Matrix.mul_assoc]
        _ = (gm : ℂ) * ((L * Lᴴ) * (Dσ * Xᴴ * Y)).trace := by rw [Matrix.trace_mul_comm]
        _ = (((gm : ℂ) • ((L * Lᴴ) * Dσ)) * (Xᴴ * Y)).trace := by
              simp [Matrix.trace_smul, Matrix.mul_assoc]
        _ = (((gm : ℂ) • (Dσ * (L * Lᴴ))) * (Xᴴ * Y)).trace := by rw [← h4]
        _ = (gm : ℂ) * (Dσ * (X * L * Lᴴ)ᴴ * Y).trace := by
              simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
                Matrix.trace_smul]
    simp only [twistedLindblad, gnsInner_add_right, gnsInner_sub_right, gnsInner_smul_right,
      gnsInner_add_left, gnsInner_sub_left, gnsInner_smul_left, Complex.conj_ofReal,
      hstar_neg, hstar_pos]
    linear_combination Complex.exp (-(Complex.I * (φ : ℂ))) * hJump1 X Y +
      Complex.exp (Complex.I * (φ : ℂ)) * hJump2 X Y -
      ((1 / 2 : ℝ) : ℂ) * ((gp : ℂ) * hAL1 + hAR1 + (gm : ℂ) * hAL2 + hAR2)
  · intro X
    have hC1 : (gp : ℂ) * gnsInner sigma (twistedComm L φ X) (twistedComm L φ X) =
        (gp : ℂ) * gnsInner sigma X (Lᴴ * L * X) +
        (gm : ℂ) * gnsInner sigma X (X * L * Lᴴ) -
        (gp : ℂ) * Complex.exp (-(Complex.I * (φ : ℂ))) * gnsInner sigma X (Lᴴ * X * L) -
        (gm : ℂ) * Complex.exp (Complex.I * (φ : ℂ)) * gnsInner sigma X (L * X * Lᴴ) := by
      simp only [twistedComm, gnsInner_sub_left, gnsInner_sub_right, gnsInner_smul_left,
        gnsInner_smul_right, hstar_neg]
      have t1 : gnsInner sigma (L * X) (L * X) = gnsInner sigma X (Lᴴ * L * X) := by
        unfold gnsInner; simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      have t2 : (gp : ℂ) * gnsInner sigma (X * L) (X * L) =
          (gm : ℂ) * gnsInner sigma X (X * L * Lᴴ) := by
        unfold gnsInner
        calc (gp : ℂ) * (Dσ * (X * L)ᴴ * (X * L)).trace
            = (((gp : ℂ) • (Dσ * Lᴴ)) * (Xᴴ * X * L)).trace := by
                simp [Matrix.conjTranspose_mul, Matrix.mul_assoc, Matrix.trace_smul]
          _ = (((gm : ℂ) • (Lᴴ * Dσ)) * (Xᴴ * X * L)).trace := by rw [h2]
          _ = (gm : ℂ) * (Lᴴ * (Dσ * Xᴴ * X * L)).trace := by
                simp [Matrix.mul_assoc, Matrix.trace_smul]
          _ = (gm : ℂ) * ((Dσ * Xᴴ * X * L) * Lᴴ).trace := by rw [Matrix.trace_mul_comm]
          _ = (gm : ℂ) * (Dσ * Xᴴ * (X * L * Lᴴ)).trace := by simp [Matrix.mul_assoc]
      have t3 : gnsInner sigma (L * X) (X * L) = gnsInner sigma X (Lᴴ * X * L) := by
        unfold gnsInner; simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      have t4 : (gp : ℂ) * gnsInner sigma (X * L) (L * X) =
          (gm : ℂ) * gnsInner sigma X (L * X * Lᴴ) := by
        unfold gnsInner
        calc (gp : ℂ) * (Dσ * (X * L)ᴴ * (L * X)).trace
            = (((gp : ℂ) • (Dσ * Lᴴ)) * (Xᴴ * L * X)).trace := by
                simp [Matrix.conjTranspose_mul, Matrix.mul_assoc, Matrix.trace_smul]
          _ = (((gm : ℂ) • (Lᴴ * Dσ)) * (Xᴴ * L * X)).trace := by rw [h2]
          _ = (gm : ℂ) * (Lᴴ * (Dσ * Xᴴ * L * X)).trace := by
                simp [Matrix.mul_assoc, Matrix.trace_smul]
          _ = (gm : ℂ) * ((Dσ * Xᴴ * L * X) * Lᴴ).trace := by rw [Matrix.trace_mul_comm]
          _ = (gm : ℂ) * (Dσ * Xᴴ * (L * X * Lᴴ)).trace := by simp [Matrix.mul_assoc]
      rw [t1, t3]
      linear_combination (Complex.exp (Complex.I * (φ : ℂ)) * Complex.exp (-(Complex.I * (φ : ℂ)))) * t2 +
        (gm : ℂ) * gnsInner sigma X (X * L * Lᴴ) * hprod_one -
        Complex.exp (Complex.I * (φ : ℂ)) * t4
    have hC2 : (gm : ℂ) * gnsInner sigma (twistedComm Lᴴ (-φ) X) (twistedComm Lᴴ (-φ) X) =
        (gm : ℂ) * gnsInner sigma X (L * Lᴴ * X) +
        (gp : ℂ) * gnsInner sigma X (X * Lᴴ * L) -
        (gm : ℂ) * Complex.exp (Complex.I * (φ : ℂ)) * gnsInner sigma X (L * X * Lᴴ) -
        (gp : ℂ) * Complex.exp (-(Complex.I * (φ : ℂ))) * gnsInner sigma X (Lᴴ * X * L) := by
      have hneg_arg : -(Complex.I * ((-φ : ℝ) : ℂ)) = Complex.I * (φ : ℂ) := by
        push_cast; ring
      simp only [twistedComm, hneg_arg, gnsInner_sub_left, gnsInner_sub_right,
        gnsInner_smul_left, gnsInner_smul_right, hstar_pos]
      have t1 : gnsInner sigma (Lᴴ * X) (Lᴴ * X) = gnsInner sigma X (L * Lᴴ * X) := by
        unfold gnsInner
        simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
      have t2 : (gm : ℂ) * gnsInner sigma (X * Lᴴ) (X * Lᴴ) =
          (gp : ℂ) * gnsInner sigma X (X * Lᴴ * L) := by
        unfold gnsInner
        calc (gm : ℂ) * (Dσ * (X * Lᴴ)ᴴ * (X * Lᴴ)).trace
            = (((gm : ℂ) • (Dσ * L)) * (Xᴴ * X * Lᴴ)).trace := by
                simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
                  Matrix.trace_smul]
          _ = (((gp : ℂ) • (L * Dσ)) * (Xᴴ * X * Lᴴ)).trace := by rw [h1]
          _ = (gp : ℂ) * (L * (Dσ * Xᴴ * X * Lᴴ)).trace := by
                simp [Matrix.mul_assoc, Matrix.trace_smul]
          _ = (gp : ℂ) * ((Dσ * Xᴴ * X * Lᴴ) * L).trace := by rw [Matrix.trace_mul_comm]
          _ = (gp : ℂ) * (Dσ * Xᴴ * (X * Lᴴ * L)).trace := by simp [Matrix.mul_assoc]
      have t3 : gnsInner sigma (Lᴴ * X) (X * Lᴴ) = gnsInner sigma X (L * X * Lᴴ) := by
        unfold gnsInner
        simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
      have t4 : (gm : ℂ) * gnsInner sigma (X * Lᴴ) (Lᴴ * X) =
          (gp : ℂ) * gnsInner sigma X (Lᴴ * X * L) := by
        unfold gnsInner
        calc (gm : ℂ) * (Dσ * (X * Lᴴ)ᴴ * (Lᴴ * X)).trace
            = (((gm : ℂ) • (Dσ * L)) * (Xᴴ * Lᴴ * X)).trace := by
                simp [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
                  Matrix.trace_smul]
          _ = (((gp : ℂ) • (L * Dσ)) * (Xᴴ * Lᴴ * X)).trace := by rw [h1]
          _ = (gp : ℂ) * (L * (Dσ * Xᴴ * Lᴴ * X)).trace := by
                simp [Matrix.mul_assoc, Matrix.trace_smul]
          _ = (gp : ℂ) * ((Dσ * Xᴴ * Lᴴ * X) * L).trace := by rw [Matrix.trace_mul_comm]
          _ = (gp : ℂ) * (Dσ * Xᴴ * (Lᴴ * X * L)).trace := by simp [Matrix.mul_assoc]
      rw [t1, t3]
      linear_combination (Complex.exp (-(Complex.I * (φ : ℂ))) * Complex.exp (Complex.I * (φ : ℂ))) * t2 +
        (gp : ℂ) * gnsInner sigma X (X * Lᴴ * L) * hprod_one' -
        Complex.exp (-(Complex.I * (φ : ℂ))) * t4
    unfold twistedDirichlet
    rw [hC1, hC2]
    simp only [twistedLindblad, gnsInner_add_right, gnsInner_sub_right, gnsInner_smul_right,
      Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_ofNat]
    ring

theorem hjx_true_lift_tracial_symmetry_and_shifted_leibniz
    {M d : ℕ} (wt : Fin M → ℝ) (sigma : Fin d → ℝ) (L : Matrix (Fin d) (Fin d) ℂ)
    (gp gm dw : ℝ) (θ : Fin M → ℝ)
    (hDB : ∀ a b : Fin d, (gm : ℂ) * (sigma a : ℂ) * L a b = (gp : ℂ) * (sigma b : ℂ) * L a b) :
    (∀ X Y : Fin M → Matrix (Fin d) (Fin d) ℂ,
      hjxLiftInner wt sigma X (hjxTrueLift L gp gm dw θ Y) =
      hjxLiftInner wt sigma (hjxTrueLift L gp gm dw θ X) Y) ∧
    (∀ X : Fin M → Matrix (Fin d) (Fin d) ℂ,
      - hjxLiftInner wt sigma X (hjxTrueLift L gp gm dw θ X) =
      hjxLiftDirichlet wt sigma L gp gm dw θ X) ∧
    ((∀ m, 0 ≤ wt m) → (∀ i, 0 ≤ sigma i) → 0 ≤ gp → 0 ≤ gm →
      ∀ X : Fin M → Matrix (Fin d) (Fin d) ℂ,
        0 ≤ (- hjxLiftInner wt sigma X (hjxTrueLift L gp gm dw θ X)).re ∧
        (- hjxLiftInner wt sigma X (hjxTrueLift L gp gm dw θ X)).im = 0) ∧
    (∀ (s : ℝ) (A B : ℝ → Matrix (Fin d) (Fin d) ℂ),
      hjxShiftedDeriv L dw (fun t => A t * B t) s =
      hjxShiftedDeriv L dw A s * B s + A (s - dw) * hjxShiftedDeriv L dw B s) ∧
    (∀ (s θ_val : ℝ) (K : Matrix (Fin d) (Fin d) ℂ),
      hjxShiftedDeriv L dw (fun t => Complex.exp (Complex.I * (θ_val : ℂ) * (t : ℂ)) • K) s =
      Complex.exp (Complex.I * (θ_val : ℂ) * (s : ℂ)) • twistedComm L (θ_val * dw) K) := by
  have hDirEq : ∀ X : Fin M → Matrix (Fin d) (Fin d) ℂ,
      - hjxLiftInner wt sigma X (hjxTrueLift L gp gm dw θ X) =
      hjxLiftDirichlet wt sigma L gp gm dw θ X := by
    intro X
    unfold hjxLiftInner hjxTrueLift hjxLiftDirichlet
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl; intro m _
    have hdir := (twisted_gns_symmetry_and_dirichlet sigma L gp gm (θ m * dw) hDB).2 (X m)
    rw [← hdir]
    ring
  refine ⟨?_, hDirEq, ?_, ?_, ?_⟩
  · intro X Y
    unfold hjxLiftInner hjxTrueLift
    apply Finset.sum_congr rfl; intro m _
    rw [(twisted_gns_symmetry_and_dirichlet sigma L gp gm (θ m * dw) hDB).1 (X m) (Y m)]
  · intro hwt hSig hgp hgm X
    rw [hDirEq X]
    unfold hjxLiftDirichlet twistedDirichlet
    rw [Complex.re_sum, Complex.im_sum]
    constructor
    · apply Finset.sum_nonneg; intro m _
      rcases gnsInner_self_nonneg sigma hSig (twistedComm L (θ m * dw) (X m)) with ⟨hre1, him1⟩
      rcases gnsInner_self_nonneg sigma hSig (twistedComm Lᴴ (-(θ m * dw)) (X m)) with ⟨hre2, him2⟩
      simp only [Complex.mul_re, Complex.add_re, Complex.mul_im, Complex.add_im,
        Complex.ofReal_re, Complex.ofReal_im, him1, him2, mul_zero, zero_mul, sub_zero, add_zero]
      have hinner_nn : 0 ≤ (1 / 2 : ℝ) *
          (gp * (gnsInner sigma (twistedComm L (θ m * dw) (X m)) (twistedComm L (θ m * dw) (X m))).re +
           gm * (gnsInner sigma (twistedComm Lᴴ (-(θ m * dw)) (X m))
                  (twistedComm Lᴴ (-(θ m * dw)) (X m))).re) := by
        have := add_nonneg (mul_nonneg hgp hre1) (mul_nonneg hgm hre2)
        linarith
      exact mul_nonneg (hwt m) hinner_nn
    · apply Finset.sum_eq_zero; intro m _
      rcases gnsInner_self_nonneg sigma hSig (twistedComm L (θ m * dw) (X m)) with ⟨_, him1⟩
      rcases gnsInner_self_nonneg sigma hSig (twistedComm Lᴴ (-(θ m * dw)) (X m)) with ⟨_, him2⟩
      simp only [Complex.mul_im, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im,
        him1, him2, mul_zero, zero_mul, add_zero]
  · intro s A B
    simp only [hjxShiftedDeriv, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_assoc]
    abel
  · intro s θ_val K
    unfold hjxShiftedDeriv twistedComm
    dsimp only
    have hexp : Complex.exp (Complex.I * (θ_val : ℂ) * ((s - dw : ℝ) : ℂ)) =
        Complex.exp (Complex.I * (θ_val : ℂ) * (s : ℂ)) *
          Complex.exp (-(Complex.I * ((θ_val * dw : ℝ) : ℂ))) := by
      rw [← Complex.exp_add]
      congr 1
      push_cast; ring
    rw [hexp, Matrix.mul_smul, Matrix.smul_mul, smul_sub, smul_smul]



/-- Cyclic shift on a finite fiber algebra `Fin n → Matrix (Fin d) (Fin d) ℂ` for HJX lifting. -/
def hjxShift {n d : ℕ} (k : Fin n) (X : Fin n → Matrix (Fin d) (Fin d) ℂ) :
    Fin n → Matrix (Fin d) (Fin d) ℂ :=
  fun j => X (j + k)

/-- Fiber-averaged HJX tracial state `τ_n(X) = (1 / n) ∑_j Tr(X_j)`. -/
noncomputable def hjxTrace {n d : ℕ} (X : Fin n → Matrix (Fin d) (Fin d) ℂ) : ℂ :=
  ((n : ℂ))⁻¹ * ∑ j : Fin n, (X j).trace

/-- BFSS HJX Shift-Fiber Invariance and Partial-Deconfinement Barrier Dichotomy:
    1. Exact `τ_n`-shift invariance of the HJX lift: for every `n ≥ 1`, shift `k : Fin n`, and
       fiber functional `E : Matrix (Fin d) (Fin d) ℂ → ℝ`, both `hjxTrace (hjxShift k X) =
       hjxTrace X` and the fiber-averaged Dirichlet form `∑_j E(X_{j+k}) = ∑_j E(X_j)` are
       identically invariant!
    2. Partial-deconfinement 2-sector barrier No-Go vs single-sector uniform `κ_sec > 0`:
       on a 2-sector symmetric Markov/Lindblad generator `L_ε = blockDiag(L_sec, L_sec) + ε K_hop`
       with `ε = exp(-ΔS_1)` where `L_sec` annihilates constant sector vectors `1_sec` and has
       uniform single-sector gap `κ_sec > 0` on `1_sec^⊥`:
       (a) evaluating the global Rayleigh quotient on the inter-sector antisymmetric test vector
           `v_anti = (1_sec, -1_sec)` yields `⟨v_anti, (-L_ε) v_anti⟩ / ‖v_anti‖² = 2 exp(-ΔS_1)
           → 0` as `ΔS_1 → +∞` (refuting a uniform global `κ_BE > 0` across metastable sectors!),
       (b) whereas on every single-sector vector `(u, 0)` with `u ⊥ 1_sec`, the quadratic form
           stays uniformly bounded below by `κ_sec ‖u‖²`!
    3. `L²` Pythagorean tensorization of `N × N` copies: for every `N ≥ 1` and `d ≥ 0`,
       `√(∑_{Fin (N * N)} d²) / N = d` (justifying the intensive normalization `W̄_2 = W_2 / N_BH`).

    *Formal-to-Claim Boundary*: Lean proves exact HJX shift invariance, the 2-sector barrier
    exponential gap collapse vs single-sector coercivity, and `L²` Pythagorean tensorization
    rescaling. Analytic `κ_BE` for the uncut 9-matrix 16F BFSS `L, N → ∞` limit remains an analytic boundary outside Lean. -/
theorem bfss_hjx_shift_invariance_and_partial_deconfinement_barrier :
    -- (1) Exact HJX shift-fiber trace & Dirichlet-form invariance
    (∀ {n d : ℕ} [NeZero n] (k : Fin n) (X : Fin n → Matrix (Fin d) (Fin d) ℂ)
      (E : Matrix (Fin d) (Fin d) ℂ → ℝ),
      hjxTrace (hjxShift k X) = hjxTrace X ∧
      (∑ j : Fin n, E (hjxShift k X j)) = ∑ j : Fin n, E (X j)) ∧
    -- (2) Partial-deconfinement 2-sector barrier exponential collapse vs single-sector gap
    (∀ {d : ℕ}, 1 ≤ d → ∀ (A : Matrix (Fin d) (Fin d) ℝ) (κ_sec : ℝ),
      0 < κ_sec →
      A.mulVec (fun _ => 1) = 0 →
      (∀ u : Fin d → ℝ, (∑ i, u i) = 0 → κ_sec * (u ⬝ᵥ u) ≤ u ⬝ᵥ A.mulVec u) →
      -- Global Rayleigh quotient on v_anti = (1, -1) equals 2 * exp(-ΔS_1) → 0
      (∀ ΔS : ℝ,
        let ε := Real.exp (-ΔS);
        let L_global : Matrix (Fin d ⊕ Fin d) (Fin d ⊕ Fin d) ℝ :=
          Matrix.fromBlocks (A + ε • 1) (-(ε • 1)) (-(ε • 1)) (A + ε • 1);
        let v_anti : Fin d ⊕ Fin d → ℝ := Sum.elim (fun _ => 1) (fun _ => -1);
        (v_anti ⬝ᵥ L_global.mulVec v_anti) / (v_anti ⬝ᵥ v_anti) = 2 * Real.exp (-ΔS)) ∧
      Tendsto (fun ΔS : ℝ => 2 * Real.exp (-ΔS)) atTop (nhds 0) ∧
      -- Single-sector restriction remains uniformly ≥ κ_sec
      (∀ ΔS : ℝ, ∀ u : Fin d → ℝ, (∑ i, u i) = 0 →
        let ε := Real.exp (-ΔS);
        let L_global : Matrix (Fin d ⊕ Fin d) (Fin d ⊕ Fin d) ℝ :=
          Matrix.fromBlocks (A + ε • 1) (-(ε • 1)) (-(ε • 1)) (A + ε • 1);
        let v_sec : Fin d ⊕ Fin d → ℝ := Sum.elim u (fun _ => 0);
        κ_sec * (v_sec ⬝ᵥ v_sec) ≤ v_sec ⬝ᵥ L_global.mulVec v_sec)) ∧
    -- (3) L² Pythagorean tensorization of N × N copies ⇒ intensive W̄_2 = W_2(N²) / N = d
    (∀ (N : ℕ) (d : ℝ), 1 ≤ N → 0 ≤ d →
      Real.sqrt (∑ _ : Fin (N * N), d ^ 2) / (N : ℝ) = d) := by
  refine ⟨?_, ?_, ?_⟩
  · intro n d _ k X E
    have hbij : Function.Bijective (fun j : Fin n => j + k) :=
      (Equiv.addRight k).bijective
    refine ⟨?_, ?_⟩
    · rw [hjxTrace, hjxTrace]
      congr 1
      exact Fintype.sum_bijective (fun j : Fin n => j + k) hbij _ _ (fun _ => rfl)
    · exact Fintype.sum_bijective (fun j : Fin n => j + k) hbij _ _ (fun _ => rfl)
  · intro d hd A κ_sec hκ hA1 hAsec
    refine ⟨?_, ?_, ?_⟩
    · intro ΔS
      dsimp only
      set ε := Real.exp (-ΔS)
      have hAneg : A.mulVec (fun _ => (-1 : ℝ)) = 0 := by
        have h : (fun _ : Fin d => (-1 : ℝ)) = -(fun _ : Fin d => (1 : ℝ)) := rfl
        rw [h, Matrix.mulVec_neg, hA1, neg_zero]
      have hmul : (Matrix.fromBlocks (A + ε • (1 : Matrix (Fin d) (Fin d) ℝ))
          (-(ε • 1)) (-(ε • 1)) (A + ε • 1)).mulVec (Sum.elim (fun _ => 1) (fun _ => -1)) =
          Sum.elim (fun _ => 2 * ε) (fun _ => -(2 * ε)) := by
        rw [Matrix.fromBlocks_mulVec]
        congr 1
        · funext i
          simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, Matrix.add_mulVec, Matrix.smul_mulVec,
            Matrix.one_mulVec, Matrix.neg_mulVec, hA1, Pi.add_apply, Pi.zero_apply, Pi.smul_apply,
            Pi.neg_apply, smul_eq_mul]
          ring
        · funext i
          simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, Matrix.add_mulVec, Matrix.smul_mulVec,
            Matrix.one_mulVec, Matrix.neg_mulVec, hAneg, Pi.add_apply, Pi.zero_apply, Pi.smul_apply,
            Pi.neg_apply, smul_eq_mul]
          ring
      rw [hmul]
      have hnum : Sum.elim (fun _ : Fin d => (1 : ℝ)) (fun _ : Fin d => (-1 : ℝ)) ⬝ᵥ
          Sum.elim (fun _ => 2 * ε) (fun _ => -(2 * ε)) = 4 * ε * (d : ℝ) := by
        simp [dotProduct, Fintype.sum_sum_type]
        ring
      have hden : Sum.elim (fun _ : Fin d => (1 : ℝ)) (fun _ : Fin d => (-1 : ℝ)) ⬝ᵥ
          Sum.elim (fun _ => 1) (fun _ => (-1 : ℝ)) = 2 * (d : ℝ) := by
        simp [dotProduct, Fintype.sum_sum_type]
        ring
      rw [hnum, hden]
      have hdpos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr hd
      field_simp [ne_of_gt hdpos]
      ring
    · have hexp : Tendsto (fun ΔS : ℝ => Real.exp (-ΔS)) atTop (nhds 0) :=
        Real.tendsto_exp_atBot.comp tendsto_neg_atTop_atBot
      simpa using hexp.const_mul (2 : ℝ)
    · intro ΔS u hu
      dsimp only
      set ε := Real.exp (-ΔS)
      have hmul : (Matrix.fromBlocks (A + ε • (1 : Matrix (Fin d) (Fin d) ℝ))
          (-(ε • 1)) (-(ε • 1)) (A + ε • 1)).mulVec (Sum.elim u (fun _ => 0)) =
          Sum.elim (A.mulVec u + ε • u) (-(ε • u)) := by
        have hz : (fun _ : Fin d => (0 : ℝ)) = 0 := rfl
        rw [hz, Matrix.fromBlocks_mulVec]
        congr 1
        · simp [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
        · simp [Matrix.neg_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec]
      rw [hmul]
      have hlhs : Sum.elim u (fun _ : Fin d => (0 : ℝ)) ⬝ᵥ
          Sum.elim u (fun _ : Fin d => (0 : ℝ)) = u ⬝ᵥ u := by
        simp [dotProduct, Fintype.sum_sum_type]
      have hrhs : Sum.elim u (fun _ : Fin d => (0 : ℝ)) ⬝ᵥ
          Sum.elim (A.mulVec u + ε • u) (-(ε • u)) =
          u ⬝ᵥ A.mulVec u + ε * (u ⬝ᵥ u) := by
        simp [dotProduct, Fintype.sum_sum_type, mul_add, Finset.sum_add_distrib, Finset.mul_sum]
        refine Finset.sum_congr rfl fun i _ => by ring
      rw [hlhs, hrhs]
      have hsec := hAsec u hu
      have hu2 : 0 ≤ u ⬝ᵥ u := Finset.sum_nonneg (fun i _ => mul_self_nonneg (u i))
      have hεpos : 0 ≤ ε := le_of_lt (Real.exp_pos _)
      nlinarith
  · intro N d hN hd
    have hNpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN
    have hsum : (∑ _ : Fin (N * N), d ^ 2) = ((N : ℝ) ^ 2) * d ^ 2 := by
      rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_mul]
      ring
    rw [hsum, Real.sqrt_mul (sq_nonneg (N : ℝ)), Real.sqrt_sq (le_of_lt hNpos), Real.sqrt_sq hd,
        mul_div_cancel_left₀ _ (ne_of_gt hNpos)]


private lemma herm_unitary_mul_conj {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.IsHermitian) :
    (hA.eigenvectorUnitary : Matrix ι ι ℂ) * (hA.eigenvectorUnitary : Matrix ι ι ℂ)ᴴ = 1 := by
  have h := Unitary.coe_mul_star_self hA.eigenvectorUnitary
  simpa [Matrix.star_eq_conjTranspose] using h

private lemma herm_conj_mul_unitary {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.IsHermitian) :
    (hA.eigenvectorUnitary : Matrix ι ι ℂ)ᴴ * (hA.eigenvectorUnitary : Matrix ι ι ℂ) = 1 := by
  have h := Unitary.coe_star_mul_self hA.eigenvectorUnitary
  simpa [Matrix.star_eq_conjTranspose] using h

private lemma herm_spectral_eq {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.IsHermitian) :
    A = (hA.eigenvectorUnitary : Matrix ι ι ℂ) *
      diagonal (fun i => (hA.eigenvalues i : ℂ)) *
      (hA.eigenvectorUnitary : Matrix ι ι ℂ)ᴴ := by
  have h := hA.spectral_theorem
  rw [Unitary.conjStarAlgAut_apply] at h
  simpa [Matrix.star_eq_conjTranspose, Function.comp_def] using h

private lemma star_mul_self_eq_norm_sq (z : ℂ) : star z * z = ((‖z‖ ^ 2 : ℝ) : ℂ) := by
  rw [Complex.star_def, Complex.conj_mul', Complex.ofReal_pow]

private lemma quadForm_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : Matrix ι ι ℂ) (d : ι → ℝ) (x : ι → ℂ) :
    star x ⬝ᵥ (U * diagonal (fun i => (d i : ℂ)) * Uᴴ) *ᵥ x =
      ((∑ i : ι, d i * ‖(Uᴴ *ᵥ x) i‖ ^ 2 : ℝ) : ℂ) := by
  have hStep : star x ⬝ᵥ (U * diagonal (fun i => (d i : ℂ)) * Uᴴ) *ᵥ x =
      star (Uᴴ *ᵥ x) ⬝ᵥ diagonal (fun i => (d i : ℂ)) *ᵥ (Uᴴ *ᵥ x) := by
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
        Matrix.dotProduct_mulVec]
    have hVec : star x ᵥ* U = star (Uᴴ *ᵥ x) := by
      ext i
      simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    rw [hVec]
  rw [hStep]
  simp only [dotProduct, Matrix.mulVec_diagonal, Pi.star_apply, Complex.ofReal_sum,
    Complex.ofReal_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← star_mul_self_eq_norm_sq ((Uᴴ *ᵥ x) i)]
  ring

private lemma posDef_of_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A U : Matrix ι ι ℂ} {d : ι → ℝ}
    (hU1 : U * Uᴴ = 1) (_hU2 : Uᴴ * U = 1) (hd : ∀ i, 0 < d i)
    (hEq : A = U * diagonal (fun i => (d i : ℂ)) * Uᴴ) : A.PosDef := by
  have hHerm : A.IsHermitian := by
    show Aᴴ = A
    have hD : (diagonal (fun i => (d i : ℂ)))ᴴ = diagonal (fun i => (d i : ℂ)) := by
      ext i j; by_cases h : i = j
      · subst h; simp
      · simp [Matrix.conjTranspose_apply, h, Ne.symm h]
    rw [hEq, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
        hD, Matrix.mul_assoc]
  rw [Matrix.posDef_iff_dotProduct_mulVec]
  refine ⟨hHerm, fun x hx => ?_⟩
  rw [hEq, quadForm_unitary_diag]
  refine Complex.lt_def.mpr ⟨?_, by rw [Complex.zero_im, Complex.ofReal_im]⟩
  rw [Complex.zero_re, Complex.ofReal_re]
  let y : ι → ℂ := Uᴴ *ᵥ x
  have hy_ne : y ≠ 0 := by
    intro h0
    apply hx
    have : x = U *ᵥ y := by rw [Matrix.mulVec_mulVec, hU1, Matrix.one_mulVec]
    rw [this, h0, Matrix.mulVec_zero]
  obtain ⟨i0, hi0⟩ : ∃ i, y i ≠ 0 := Function.ne_iff.mp hy_ne
  refine Finset.sum_pos' (fun i _ => mul_nonneg (le_of_lt (hd i)) (sq_nonneg _)) ?_
  refine ⟨i0, Finset.mem_univ _, mul_pos (hd i0) (sq_pos_of_pos (norm_pos_iff.mpr hi0))⟩

private lemma posDef_kronecker {m k : ℕ}
    {A : Matrix (Fin m) (Fin m) ℂ} {B : Matrix (Fin k) (Fin k) ℂ}
    (hA : A.PosDef) (hB : B.PosDef) : (A ⊗ₖ B).PosDef := by
  let UA : Matrix (Fin m) (Fin m) ℂ := (hA.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
  let UB : Matrix (Fin k) (Fin k) ℂ := (hB.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
  have hKronConj : ∀ {a b : ℕ} (X : Matrix (Fin a) (Fin a) ℂ) (Y : Matrix (Fin b) (Fin b) ℂ),
      (X ⊗ₖ Y)ᴴ = Xᴴ ⊗ₖ Yᴴ := by
    intro a b X Y; ext ⟨i1, i2⟩ ⟨j1, j2⟩
    simp [Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply, star_mul']
  have hU1 : (UA ⊗ₖ UB) * (UA ⊗ₖ UB)ᴴ = 1 := by
    rw [hKronConj, ← Matrix.mul_kronecker_mul, herm_unitary_mul_conj hA.isHermitian,
        herm_unitary_mul_conj hB.isHermitian, Matrix.one_kronecker_one]
  have hU2 : (UA ⊗ₖ UB)ᴴ * (UA ⊗ₖ UB) = 1 := by
    rw [hKronConj, ← Matrix.mul_kronecker_mul, herm_conj_mul_unitary hA.isHermitian,
        herm_conj_mul_unitary hB.isHermitian, Matrix.one_kronecker_one]
  have hDiag :
      diagonal (fun i : Fin m => (hA.isHermitian.eigenvalues i : ℂ)) ⊗ₖ
        diagonal (fun j : Fin k => (hB.isHermitian.eigenvalues j : ℂ)) =
      diagonal (fun p : Fin m × Fin k =>
        ((hA.isHermitian.eigenvalues p.1 * hB.isHermitian.eigenvalues p.2 : ℝ) : ℂ)) := by
    ext ⟨i1, j1⟩ ⟨i2, j2⟩
    by_cases h1 : i1 = i2 <;> by_cases h2 : j1 = j2 <;>
      simp [Matrix.kroneckerMap_apply, Prod.mk.injEq, h1, h2]
  have hEq : A ⊗ₖ B = (UA ⊗ₖ UB) *
      diagonal (fun p : Fin m × Fin k =>
        ((hA.isHermitian.eigenvalues p.1 * hB.isHermitian.eigenvalues p.2 : ℝ) : ℂ)) *
      (UA ⊗ₖ UB)ᴴ := by
    rw [← hDiag, hKronConj, ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul,
        ← herm_spectral_eq hA.isHermitian, ← herm_spectral_eq hB.isHermitian]
  exact posDef_of_unitary_diag hU1 hU2
    (fun p => mul_pos (hA.eigenvalues_pos p.1) (hB.eigenvalues_pos p.2)) hEq

/-- Canonical basis-independent spectral matrix logarithm on finite-dimensional positive definite
    matrices `A : Matrix ι ι ℂ`. -/
noncomputable def matLog {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.PosDef) : Matrix ι ι ℂ :=
  let U : Matrix ι ι ℂ := (hA.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
  U * diagonal (fun i => ((Real.log (hA.isHermitian.eigenvalues i) : ℝ) : ℂ)) * Uᴴ

private lemma matLog_def {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.PosDef) :
    matLog A hA = (hA.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ) *
      diagonal (fun i => ((Real.log (hA.isHermitian.eigenvalues i) : ℝ) : ℂ)) *
      (hA.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)ᴴ := rfl

/-- Finite-dimensional Araki–Umegaki quantum relative entropy `D(ρ ‖ σ) = Re Tr(ρ (log ρ - log σ))`
    on positive definite matrices `ρ, σ : Matrix ι ι ℂ`. -/
noncomputable def qRelEnt {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ρ σ : Matrix ι ι ℂ) (hρ : ρ.PosDef) (hσ : σ.PosDef) : ℝ :=
  (ρ * (matLog ρ hρ - matLog σ hσ)).trace.re

/-! ## Petz Monotone Metrics, MLSI–Donsker–Varadhan Tracking, and Entropy Dichotomy -/

/-- Canonical basis-independent Petz monotone Riemannian metric
    `g_ρ^f(X, X) = ∑_{i,j} ‖(Uᴴ X U)_{ij}‖² / (λ_j f(λ_i / λ_j))` on `PosDef` matrices. -/
noncomputable def petzMetric {ι : Type*} [Fintype ι] [DecidableEq ι]
    (f : ℝ → ℝ) (ρ : Matrix ι ι ℂ) (hρ : ρ.PosDef) (X : Matrix ι ι ℂ) : ℝ :=
  let U : Matrix ι ι ℂ := (hρ.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
  let lam : ι → ℝ := hρ.isHermitian.eigenvalues
  let Xt : Matrix ι ι ℂ := Uᴴ * X * U
  ∑ i : ι, ∑ j : ι, ‖Xt i j‖ ^ 2 / (lam j * f (lam i / lam j))

private lemma petzMetric_eq_of_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    (f : ℝ → ℝ) {ρ U : Matrix ι ι ℂ} {d : ι → ℝ} (hρ : ρ.PosDef)
    (hU1 : U * Uᴴ = 1) (hU2 : Uᴴ * U = 1)
    (hEq : ρ = U * diagonal (fun i => (d i : ℂ)) * Uᴴ) (X : Matrix ι ι ℂ) :
    petzMetric f ρ hρ X =
      ∑ i : ι, ∑ j : ι, ‖(Uᴴ * X * U) i j‖ ^ 2 / (d j * f (d i / d j)) := by
  let V : Matrix ι ι ℂ := (hρ.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
  let lam : ι → ℝ := hρ.isHermitian.eigenvalues
  have hV1 : V * Vᴴ = 1 := herm_unitary_mul_conj hρ.isHermitian
  have hV2 : Vᴴ * V = 1 := herm_conj_mul_unitary hρ.isHermitian
  have hSpec : ρ = V * diagonal (fun i => (lam i : ℂ)) * Vᴴ := herm_spectral_eq hρ.isHermitian
  let W : Matrix ι ι ℂ := Vᴴ * U
  have hW1 : W * Wᴴ = 1 := by
    dsimp [W]; rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
    calc Vᴴ * U * (Uᴴ * V) = Vᴴ * (U * Uᴴ) * V := by simp [Matrix.mul_assoc]
      _ = 1 := by rw [hU1, Matrix.mul_one, hV2]
  have hInter : diagonal (fun i => (lam i : ℂ)) * W = W * diagonal (fun j => (d j : ℂ)) := by
    calc diagonal (fun i => (lam i : ℂ)) * W
        = (Vᴴ * V) * diagonal (fun i => (lam i : ℂ)) * (Vᴴ * U) := by
            rw [hV2, Matrix.one_mul]
      _ = Vᴴ * (V * diagonal (fun i => (lam i : ℂ)) * Vᴴ) * U := by
            simp only [Matrix.mul_assoc]
      _ = Vᴴ * (U * diagonal (fun j => (d j : ℂ)) * Uᴴ) * U := by rw [← hSpec, hEq]
      _ = (Vᴴ * U) * diagonal (fun j => (d j : ℂ)) * (Uᴴ * U) := by
            simp only [Matrix.mul_assoc]
      _ = W * diagonal (fun j => (d j : ℂ)) := by rw [hU2, Matrix.mul_one]
  have hW_eig : ∀ a i, W a i ≠ 0 → lam a = d i := by
    intro a i hne
    have h := congr_fun (congr_fun hInter a) i
    simp only [Matrix.mul_diagonal, Matrix.diagonal_mul] at h
    exact Complex.ofReal_injective (mul_right_cancel₀ hne (by rw [h, mul_comm]))
  let Xt : Matrix ι ι ℂ := Vᴴ * X * V
  let Y : Matrix ι ι ℂ := Uᴴ * X * U
  have hY : Y = Wᴴ * Xt * W := by
    dsimp [Y, Xt, W]
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
    calc Uᴴ * X * U = Uᴴ * (V * Vᴴ) * X * (V * Vᴴ) * U := by rw [hV1, Matrix.mul_one, Matrix.mul_one]
      _ = Uᴴ * V * (Vᴴ * X * V) * (Vᴴ * U) := by simp [Matrix.mul_assoc]
  let c : ℝ → ℝ → ℝ := fun x y => (y * f (x / y))⁻¹
  let MV : Matrix ι ι ℂ := Matrix.of fun a b => ((c (lam a) (lam b) : ℝ) : ℂ) * Xt a b
  let MU : Matrix ι ι ℂ := Matrix.of fun i j => ((c (d i) (d j) : ℝ) : ℂ) * Y i j
  have hConjM : Wᴴ * MV * W = MU := by
    ext i j
    simp only [MU, MV, Matrix.of_apply, Matrix.mul_apply, Matrix.conjTranspose_apply]
    have hTerm : ∀ a b : ι,
        star (W a i) * (((c (lam a) (lam b) : ℝ) : ℂ) * Xt a b) * W b j =
        ((c (d i) (d j) : ℝ) : ℂ) * (star (W a i) * Xt a b * W b j) := by
      intro a b
      by_cases ha : W a i = 0
      · simp [ha]
      · by_cases hb : W b j = 0
        · simp [hb]
        · rw [hW_eig a i ha, hW_eig b j hb]; ring
    calc ∑ b : ι, (∑ a : ι, star (W a i) * (((c (lam a) (lam b) : ℝ) : ℂ) * Xt a b)) * W b j
        = ∑ b : ι, ∑ a : ι, star (W a i) * (((c (lam a) (lam b) : ℝ) : ℂ) * Xt a b) * W b j := by
            refine Finset.sum_congr rfl fun b _ => Finset.sum_mul _ _ _
      _ = ∑ b : ι, ∑ a : ι, ((c (d i) (d j) : ℝ) : ℂ) * (star (W a i) * Xt a b * W b j) := by
            refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => hTerm a b
      _ = ((c (d i) (d j) : ℝ) : ℂ) * Y i j := by
            rw [hY]
            simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Finset.mul_sum, Finset.sum_mul]
  have hYH : Yᴴ = Wᴴ * Xtᴴ * W := by
    calc Yᴴ = (Wᴴ * Xt * W)ᴴ := by rw [hY]
      _ = Wᴴ * (Wᴴ * Xt)ᴴ := Matrix.conjTranspose_mul (Wᴴ * Xt) W
      _ = Wᴴ * (Xtᴴ * (Wᴴ)ᴴ) := congrArg (Wᴴ * ·) (Matrix.conjTranspose_mul Wᴴ Xt)
      _ = Wᴴ * Xtᴴ * W := by rw [Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
  have hTrEq : (Xtᴴ * MV).trace = (Yᴴ * MU).trace := by
    calc (Xtᴴ * MV).trace
        = ((W * Wᴴ) * (Xtᴴ * MV)).trace := by rw [hW1, Matrix.one_mul]
      _ = (Wᴴ * (Xtᴴ * MV) * W).trace := by
            rw [Matrix.mul_assoc]; exact Matrix.trace_mul_comm W _
      _ = (Wᴴ * Xtᴴ * (W * Wᴴ) * MV * W).trace := by
            rw [hW1, Matrix.mul_one]; simp only [Matrix.mul_assoc]
      _ = ((Wᴴ * Xtᴴ * W) * (Wᴴ * MV * W)).trace := by
            simp only [Matrix.mul_assoc]
      _ = (Yᴴ * MU).trace := by rw [hConjM, hYH]
  have hEval : ∀ (Z : Matrix ι ι ℂ) (e : ι → ℝ),
      (Zᴴ * Matrix.of (fun a b => ((c (e a) (e b) : ℝ) : ℂ) * Z a b)).trace.re =
      ∑ a : ι, ∑ b : ι, ‖Z a b‖ ^ 2 / (e b * f (e a / e b)) := by
    intro Z e
    simp only [Matrix.trace, Matrix.diag_apply, Complex.re_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => ?_
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.of_apply, Complex.re_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    have hMul : star (Z a b) * (((c (e a) (e b) : ℝ) : ℂ) * Z a b) =
        ((c (e a) (e b) * ‖Z a b‖ ^ 2 : ℝ) : ℂ) := by
      calc star (Z a b) * (((c (e a) (e b) : ℝ) : ℂ) * Z a b)
          = ((c (e a) (e b) : ℝ) : ℂ) * (star (Z a b) * Z a b) := by ring
        _ = ((c (e a) (e b) : ℝ) : ℂ) * ((‖Z a b‖ ^ 2 : ℝ) : ℂ) := by rw [star_mul_self_eq_norm_sq]
        _ = ((c (e a) (e b) * ‖Z a b‖ ^ 2 : ℝ) : ℂ) := by rw [Complex.ofReal_mul]
    rw [hMul, Complex.ofReal_re, div_eq_mul_inv, mul_comm]
  have hRe := congr_arg Complex.re hTrEq
  rw [hEval Xt lam, hEval Y d] at hRe
  exact hRe

/-- Universal Petz monotone metric invariance on commuting Gibbs
    families & general non-commuting Hermitian product additivity.
    (a) Commuting Gibbs collapse: for EVERY `n : ℕ`, strictly positive weights `p : Fin n → ℝ`,
        energies `E : Fin n → ℝ`, `Ebar : ℝ`, and ANY Petz operator-monotone function `f` with
        `f 1 = 1`: `petzMetric f (diag p) hρ (diag (-(E - Ebar) * p)) = ∑ i, p_i (E_i - Ebar)²`,
        completely independent of `f`.
    (b) Non-commuting Hermitian product additivity: for EVERY `n : ℕ`, `PosDef` density matrix
        `ρ ∈ M_n(ℂ)` (`Tr ρ = 1`), EVERY traceless Hermitian tangent `X ∈ M_n(ℂ)` (`Xᴴ = X`,
        `Tr X = 0`, NOT assumed to commute with `ρ`), and EVERY `f` strictly positive on `(0, ∞)`:
        `petzMetric f (ρ ⊗ ρ) hρρ (X ⊗ ρ + ρ ⊗ X) = 2 * petzMetric f ρ hρ X`.
    **Outside-Lean Boundary**: Operator-monotone integral characterization of general Petz
    functions `f` lies outside Mathlib4. -/
theorem petz_metric_commuting_gibbs_collapse_and_product_additivity :
    (∀ {n : ℕ} (p E : Fin n → ℝ) (Ebar : ℝ) (f : ℝ → ℝ)
      (hp : ∀ i, 0 < p i) (hf1 : f 1 = 1),
      let ρ : Matrix (Fin n) (Fin n) ℂ := diagonal (fun i => (p i : ℂ))
      let X : Matrix (Fin n) (Fin n) ℂ := diagonal (fun i => -(((E i - Ebar) * p i : ℝ) : ℂ))
      have hρ : ρ.PosDef := posDef_of_unitary_diag (U := 1) (by simp) (by simp) hp (by simp [ρ])
      petzMetric f ρ hρ X = ∑ i : Fin n, p i * (E i - Ebar) ^ 2) ∧
    (∀ {n : ℕ} (ρ X : Matrix (Fin n) (Fin n) ℂ) (f : ℝ → ℝ) (hρ : ρ.PosDef),
      ρ.trace = 1 → X.IsHermitian → X.trace = 0 →
      (∀ t : ℝ, 0 < t → 0 < f t) →
      petzMetric f (ρ ⊗ₖ ρ) (posDef_kronecker hρ hρ) (X ⊗ₖ ρ + ρ ⊗ₖ X) =
        2 * petzMetric f ρ hρ X) := by
  constructor
  · intro n p E Ebar f hp hf1 ρ X hρ
    rw [petzMetric_eq_of_unitary_diag f hρ (U := 1) (d := p) (by simp) (by simp) (by simp [ρ])]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_eq_single i]
    · simp only [Matrix.conjTranspose_one, Matrix.one_mul, Matrix.mul_one, X,
        Matrix.diagonal_apply_eq, norm_neg, Complex.norm_real, Real.norm_eq_abs, sq_abs]
      rw [div_self (hp i).ne', hf1, mul_one]
      have hpi : p i ≠ 0 := (hp i).ne'
      field_simp [hpi]
    · intro j _ hji
      simp [X, Ne.symm hji]
    · intro hi; exact absurd (Finset.mem_univ i) hi
  · intro n ρ X f hρ hTrρ hXH hTrX hfPos
    let V : Matrix (Fin n) (Fin n) ℂ := (hρ.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
    let lam : Fin n → ℝ := hρ.isHermitian.eigenvalues
    have hV1 : V * Vᴴ = 1 := herm_unitary_mul_conj hρ.isHermitian
    have hV2 : Vᴴ * V = 1 := herm_conj_mul_unitary hρ.isHermitian
    have hSpec : ρ = V * diagonal (fun i => (lam i : ℂ)) * Vᴴ := herm_spectral_eq hρ.isHermitian
    have hLamPos : ∀ i, 0 < lam i := hρ.eigenvalues_pos
    have hSumLam : ∑ i : Fin n, lam i = 1 := by
      have hTr : ρ.trace = (diagonal (fun i => (lam i : ℂ))).trace := by
        rw [hSpec]
        calc (V * diagonal (fun i => (lam i : ℂ)) * Vᴴ).trace
            = (Vᴴ * (V * diagonal (fun i => (lam i : ℂ)))).trace := Matrix.trace_mul_comm _ _
          _ = (diagonal (fun i => (lam i : ℂ))).trace := by
                rw [← Matrix.mul_assoc, hV2, Matrix.one_mul]
      rw [hTrρ] at hTr
      have hRe := congr_arg Complex.re hTr
      simpa [Matrix.trace, Matrix.diag_apply, Complex.re_sum] using hRe.symm
    let Xt : Matrix (Fin n) (Fin n) ℂ := Vᴴ * X * V
    have hXtH : Xt.IsHermitian := by
      show Xtᴴ = Xt
      dsimp [Xt]
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
          hXH.eq, Matrix.mul_assoc]
    have hXtDiagReal : ∀ a : Fin n, Xt a a = ((Xt a a).re : ℂ) := by
      intro a
      have h := congr_fun (congr_fun hXtH.eq a) a
      simp only [Matrix.conjTranspose_apply, Complex.star_def] at h
      have hIm : (Xt a a).im = 0 := by
        have := congr_arg Complex.im h; simp at this; linarith
      exact Complex.ext rfl (by simp [hIm])
    have hSumXtRe : ∑ a : Fin n, (Xt a a).re = 0 := by
      have hTr : Xt.trace = 0 := by
        calc (Vᴴ * X * V).trace = (V * (Vᴴ * X)).trace := Matrix.trace_mul_comm _ _
          _ = X.trace := by rw [← Matrix.mul_assoc, hV1, Matrix.one_mul]
          _ = 0 := hTrX
      have hRe := congr_arg Complex.re hTr
      simpa [Matrix.trace, Matrix.diag_apply, Complex.re_sum] using hRe
    have hKronConj : ∀ A B : Matrix (Fin n) (Fin n) ℂ, (A ⊗ₖ B)ᴴ = Aᴴ ⊗ₖ Bᴴ := by
      intro A B; ext ⟨i1, i2⟩ ⟨j1, j2⟩
      simp [Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply, star_mul']
    have hVV1 : (V ⊗ₖ V) * (V ⊗ₖ V)ᴴ = 1 := by
      rw [hKronConj, ← Matrix.mul_kronecker_mul, hV1, Matrix.one_kronecker_one]
    have hVV2 : (V ⊗ₖ V)ᴴ * (V ⊗ₖ V) = 1 := by
      rw [hKronConj, ← Matrix.mul_kronecker_mul, hV2, Matrix.one_kronecker_one]
    have hDiag2 :
        diagonal (fun i : Fin n => (lam i : ℂ)) ⊗ₖ diagonal (fun j : Fin n => (lam j : ℂ)) =
        diagonal (fun p : Fin n × Fin n => ((lam p.1 * lam p.2 : ℝ) : ℂ)) := by
      ext ⟨i1, j1⟩ ⟨i2, j2⟩
      by_cases h1 : i1 = i2 <;> by_cases h2 : j1 = j2 <;>
        simp [Matrix.kroneckerMap_apply, Prod.mk.injEq, h1, h2]
    have hEq2 : ρ ⊗ₖ ρ = (V ⊗ₖ V) *
        diagonal (fun p : Fin n × Fin n => ((lam p.1 * lam p.2 : ℝ) : ℂ)) * (V ⊗ₖ V)ᴴ := by
      rw [← hDiag2, hKronConj, ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul, ← hSpec]
    rw [petzMetric_eq_of_unitary_diag f (posDef_kronecker hρ hρ) hVV1 hVV2 hEq2]
    have hY : (V ⊗ₖ V)ᴴ * (X ⊗ₖ ρ + ρ ⊗ₖ X) * (V ⊗ₖ V) =
        Xt ⊗ₖ diagonal (fun i => (lam i : ℂ)) + diagonal (fun i => (lam i : ℂ)) ⊗ₖ Xt := by
      rw [mul_add, add_mul, hKronConj,
          ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul,
          ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul]
      have hρDiag : Vᴴ * ρ * V = diagonal (fun i => (lam i : ℂ)) := by
        rw [hSpec]
        calc Vᴴ * (V * diagonal (fun i => (lam i : ℂ)) * Vᴴ) * V
            = (Vᴴ * V) * diagonal (fun i => (lam i : ℂ)) * (Vᴴ * V) := by simp [Matrix.mul_assoc]
          _ = diagonal (fun i => (lam i : ℂ)) := by rw [hV2, Matrix.one_mul, Matrix.mul_one]
      rw [hρDiag]
    rw [hY]
    let Dlam : Matrix (Fin n) (Fin n) ℂ := diagonal (fun i => (lam i : ℂ))
    have hTerm : ∀ a b c d : Fin n,
        ‖(Xt ⊗ₖ Dlam + Dlam ⊗ₖ Xt) (a, b) (c, d)‖ ^ 2 /
          (lam c * lam d * f ((lam a * lam b) / (lam c * lam d))) =
        (if b = d then lam b * (‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c))) else 0) +
        (if a = c then lam a * (‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d))) else 0) +
        (if a = c ∧ b = d then 2 * (Xt a a).re * (Xt b b).re / f 1 else 0) := by
      intro a b c d
      simp only [Matrix.add_apply, Matrix.kroneckerMap_apply, Dlam, Matrix.diagonal_apply]
      by_cases hac : a = c <;> by_cases hbd : b = d
      · subst hac; subst hbd
        simp only [↓reduceIte, and_self]
        have hEqZ : Xt a a * (lam b : ℂ) + (lam a : ℂ) * Xt b b =
            (((Xt a a).re * lam b + lam a * (Xt b b).re : ℝ) : ℂ) := by
          conv_lhs => rw [hXtDiagReal a, hXtDiagReal b]
          push_cast; ring
        have hNormA : ‖Xt a a‖ ^ 2 = (Xt a a).re ^ 2 := by
          conv_lhs => rw [hXtDiagReal a]
          rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
        have hNormB : ‖Xt b b‖ ^ 2 = (Xt b b).re ^ 2 := by
          conv_lhs => rw [hXtDiagReal b]
          rw [Complex.norm_real, Real.norm_eq_abs, sq_abs]
        rw [hEqZ, Complex.norm_real, Real.norm_eq_abs, sq_abs, hNormA, hNormB]
        have hla : lam a ≠ 0 := (hLamPos a).ne'
        have hlb : lam b ≠ 0 := (hLamPos b).ne'
        have hlab : lam a * lam b ≠ 0 := mul_ne_zero hla hlb
        have hf1_ne : f 1 ≠ 0 := (hfPos 1 one_pos).ne'
        rw [div_self hlab, div_self hla, div_self hlb]
        field_simp [hla, hlb, hf1_ne]
        ring
      · subst hac
        simp only [↓reduceIte, hbd, mul_zero, zero_add, and_false, add_zero]
        rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (hLamPos a), mul_pow]
        have hla : lam a ≠ 0 := (hLamPos a).ne'
        have hld : lam d ≠ 0 := (hLamPos d).ne'
        have hRatio : (lam a * lam b) / (lam a * lam d) = lam b / lam d :=
          mul_div_mul_left _ _ hla
        rw [hRatio]
        have hf_ne : f (lam b / lam d) ≠ 0 := (hfPos _ (div_pos (hLamPos b) (hLamPos d))).ne'
        field_simp [hla, hld, hf_ne]
      · subst hbd
        simp only [hac, ↓reduceIte, zero_mul, add_zero, false_and]
        rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (hLamPos b), mul_pow]
        have hlb : lam b ≠ 0 := (hLamPos b).ne'
        have hlc : lam c ≠ 0 := (hLamPos c).ne'
        have hRatio : (lam a * lam b) / (lam c * lam b) = lam a / lam c :=
          mul_div_mul_right _ _ hlb
        rw [hRatio]
        have hf_ne : f (lam a / lam c) ≠ 0 := (hfPos _ (div_pos (hLamPos a) (hLamPos c))).ne'
        field_simp [hlb, hlc, hf_ne]
      · simp [hac, hbd]
    simp only [Fintype.sum_prod_type]
    have hRewrite :
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          ‖(Xt ⊗ₖ Dlam + Dlam ⊗ₖ Xt) (a, b) (c, d)‖ ^ 2 /
            (lam c * lam d * f ((lam a * lam b) / (lam c * lam d)))) =
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          if b = d then lam b * (‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c))) else 0) +
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          if a = c then lam a * (‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d))) else 0) +
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          if a = c ∧ b = d then 2 * (Xt a a).re * (Xt b b).re / f 1 else 0) := by
      simp_rw [hTerm, Finset.sum_add_distrib]
    rw [hRewrite]
    have hPart1 :
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          if b = d then lam b * (‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c))) else 0) =
        petzMetric f ρ hρ X := by
      dsimp [petzMetric]
      calc ∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
            (if b = d then lam b * (‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c))) else 0)
          = ∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n,
              lam b * (‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c))) := by
              refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
                Finset.sum_congr rfl fun c _ => ?_
              rw [Finset.sum_eq_single b]
              · simp
              · intro d _ hdb; simp [Ne.symm hdb]
              · intro hb; exact absurd (Finset.mem_univ b) hb
        _ = (∑ b : Fin n, lam b) *
              ∑ a : Fin n, ∑ c : Fin n, ‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c)) := by
              rw [Finset.sum_comm]
              simp only [← Finset.mul_sum, ← Finset.sum_mul]
        _ = ∑ a : Fin n, ∑ c : Fin n, ‖Xt a c‖ ^ 2 / (lam c * f (lam a / lam c)) := by
              rw [hSumLam, one_mul]
    have hPart2 :
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          if a = c then lam a * (‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d))) else 0) =
        petzMetric f ρ hρ X := by
      dsimp [petzMetric]
      calc ∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
            (if a = c then lam a * (‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d))) else 0)
          = ∑ a : Fin n, ∑ b : Fin n, ∑ d : Fin n,
              lam a * (‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d))) := by
              refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
              rw [Finset.sum_eq_single a]
              · simp
              · intro c _ hca
                refine Finset.sum_eq_zero fun d _ => by simp [Ne.symm hca]
              · intro ha; exact absurd (Finset.mem_univ a) ha
        _ = (∑ a : Fin n, lam a) *
              ∑ b : Fin n, ∑ d : Fin n, ‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d)) := by
              simp only [← Finset.mul_sum, ← Finset.sum_mul]
        _ = ∑ b : Fin n, ∑ d : Fin n, ‖Xt b d‖ ^ 2 / (lam d * f (lam b / lam d)) := by
              rw [hSumLam, one_mul]
    have hPart3 :
        (∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
          if a = c ∧ b = d then 2 * (Xt a a).re * (Xt b b).re / f 1 else 0) = 0 := by
      calc ∑ a : Fin n, ∑ b : Fin n, ∑ c : Fin n, ∑ d : Fin n,
            (if a = c ∧ b = d then 2 * (Xt a a).re * (Xt b b).re / f 1 else 0)
          = ∑ a : Fin n, ∑ b : Fin n, 2 * (Xt a a).re * (Xt b b).re / f 1 := by
              refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
              rw [Finset.sum_eq_single a]
              · rw [Finset.sum_eq_single b]
                · simp
                · intro d _ hdb; simp [Ne.symm hdb]
                · intro hb; exact absurd (Finset.mem_univ b) hb
              · intro c _ hca
                refine Finset.sum_eq_zero fun d _ => by simp [Ne.symm hca]
              · intro ha; exact absurd (Finset.mem_univ a) ha
        _ = (2 / f 1) * ((∑ a : Fin n, (Xt a a).re) * (∑ b : Fin n, (Xt b b).re)) := by
              rw [Finset.sum_mul, Finset.mul_sum]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [Finset.mul_sum, Finset.mul_sum]
              refine Finset.sum_congr rfl fun b _ => by ring
        _ = 0 := by rw [hSumXtRe, zero_mul, mul_zero]
    rw [hPart1, hPart2, hPart3]
    ring

/-- Finite-state Donsker–Varadhan variational
    inequality, general non-commuting Quantum Klein inequality, continuous-time MLSI tracking
    envelope, and unique `θ = 1` optimal relaxation rate.
    (a) Donsker–Varadhan: for strictly positive `r, q : Fin n → ℝ` (`∑ r_i = 1`) and any `A`,
        `∑ r_i A_i ≤ (∑ r_i log(r_i / q_i)) + log(∑ q_i exp(A_i))`.
    (b) Non-commuting Quantum Klein inequality: for EVERY `PosDef` density matrices `ρ, τ ∈ M_n(ℂ)`
        with `Tr ρ = Tr τ = 1`, `0 ≤ qRelEnt ρ τ hρ hτ`.
    (c) Continuous-time MLSI Grönwall envelope: for `α > 0`, `θ ∈ (0, 2)`, `C ≥ 0`, `T ≥ 0`, and
        `D'(t) ≤ -2 α D(t) + θ α (D(t) + C)` on `[0, T]`:
        `D(T) ≤ exp(-(2 - θ) α T) D(0) + (1 - exp(-(2 - θ) α T)) (θ / (2 - θ) · C)`.
    (d) Exact `θ = 1` global optimality: for all `θ ∈ (0, 2)`, `1 ≤ (θ (2 - θ))⁻¹` with
        equality iff `θ = 1`. -/
theorem mlsi_donsker_varadhan_tracking_envelope_and_theta_opt :
    (∀ {n : ℕ} (r q A : Fin n → ℝ),
      (∀ i, 0 < r i) → (∀ i, 0 < q i) → ∑ i : Fin n, r i = 1 →
      ∑ i : Fin n, r i * A i ≤
        (∑ i : Fin n, r i * Real.log (r i / q i)) + Real.log (∑ i : Fin n, q i * Real.exp (A i))) ∧
    (∀ {n : ℕ} (ρ τ : Matrix (Fin n) (Fin n) ℂ) (hρ : ρ.PosDef) (hτ : τ.PosDef),
      ρ.trace = 1 → τ.trace = 1 → 0 ≤ qRelEnt ρ τ hρ hτ) ∧
    (∀ (α θ C T : ℝ) (D D' : ℝ → ℝ),
      0 < α → 0 < θ → θ < 2 → 0 ≤ C → 0 ≤ T →
      (∀ t ∈ Set.Icc 0 T, HasDerivAt D (D' t) t) →
      (∀ t ∈ Set.Icc 0 T, D' t ≤ -(2 * α) * D t + θ * α * (D t + C)) →
      D T ≤ Real.exp (-((2 - θ) * α * T)) * D 0 +
        (1 - Real.exp (-((2 - θ) * α * T))) * ((θ / (2 - θ)) * C)) ∧
    (∀ θ : ℝ, 0 < θ → θ < 2 → 1 ≤ (θ * (2 - θ))⁻¹ ∧ ((θ * (2 - θ))⁻¹ = 1 ↔ θ = 1)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro n r q A hr hq hr1
    have hNonempty : Nonempty (Fin n) := by
      by_contra hEmp
      rw [not_nonempty_iff] at hEmp
      have : (∑ i : Fin n, r i) = 0 := Finset.sum_eq_zero fun i _ => absurd ⟨i⟩ (not_nonempty_iff.mpr hEmp)
      linarith
    let Z : ℝ := ∑ i : Fin n, q i * Real.exp (A i)
    have hZpos : 0 < Z :=
      Finset.sum_pos (fun i _ => mul_pos (hq i) (Real.exp_pos (A i))) Finset.univ_nonempty
    let p : Fin n → ℝ := fun i => q i * Real.exp (A i) / Z
    have hp_pos : ∀ i, 0 < p i := fun i => div_pos (mul_pos (hq i) (Real.exp_pos (A i))) hZpos
    have hp1 : ∑ i : Fin n, p i = 1 := by
      dsimp [p]; rw [← Finset.sum_div, div_self hZpos.ne']
    have hStep : ∀ i : Fin n,
        r i * A i - r i * Real.log (r i / q i) - r i * Real.log Z ≤ p i - r i := by
      intro i
      have hLog : Real.log (p i / r i) = A i - Real.log (r i / q i) - Real.log Z := by
        dsimp [p]
        have hEq : q i * Real.exp (A i) / Z / r i =
            Real.exp (A i) / ((r i / q i) * Z) := by
          field_simp [(hr i).ne', (hq i).ne', hZpos.ne']
        rw [hEq, Real.log_div (Real.exp_pos _).ne' (mul_pos (div_pos (hr i) (hq i)) hZpos).ne',
            Real.log_exp, Real.log_mul (div_pos (hr i) (hq i)).ne' hZpos.ne']
        ring
      have hIne := Real.log_le_sub_one_of_pos (div_pos (hp_pos i) (hr i))
      rw [hLog] at hIne
      have hMul := mul_le_mul_of_nonneg_left hIne (le_of_lt (hr i))
      have hRhs : r i * (p i / r i - 1) = p i - r i := by
        field_simp [(hr i).ne']
      linarith
    have hSum := Finset.sum_le_sum fun i (_ : i ∈ Finset.univ) => hStep i
    simp only [Finset.sum_sub_distrib, ← Finset.sum_mul, hr1, hp1, one_mul, sub_self] at hSum
    linarith
  · intro n ρ τ hρ hτ hTrρ hTrτ
    let U : Matrix (Fin n) (Fin n) ℂ := (hρ.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
    let V : Matrix (Fin n) (Fin n) ℂ := (hτ.isHermitian.eigenvectorUnitary : Matrix _ _ ℂ)
    let lam : Fin n → ℝ := hρ.isHermitian.eigenvalues
    let mu : Fin n → ℝ := hτ.isHermitian.eigenvalues
    have hU1 : U * Uᴴ = 1 := herm_unitary_mul_conj hρ.isHermitian
    have hU2 : Uᴴ * U = 1 := herm_conj_mul_unitary hρ.isHermitian
    have hV1 : V * Vᴴ = 1 := herm_unitary_mul_conj hτ.isHermitian
    have hV2 : Vᴴ * V = 1 := herm_conj_mul_unitary hτ.isHermitian
    have hSpecρ : ρ = U * diagonal (fun i => (lam i : ℂ)) * Uᴴ := herm_spectral_eq hρ.isHermitian
    let W : Matrix (Fin n) (Fin n) ℂ := Uᴴ * V
    have hW1 : W * Wᴴ = 1 := by
      dsimp [W]; rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
      calc Uᴴ * V * (Vᴴ * U) = Uᴴ * (V * Vᴴ) * U := by simp [Matrix.mul_assoc]
        _ = 1 := by rw [hV1, Matrix.mul_one, hU2]
    have hW2 : Wᴴ * W = 1 := by
      dsimp [W]; rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
      calc Vᴴ * U * (Uᴴ * V) = Vᴴ * (U * Uᴴ) * V := by simp [Matrix.mul_assoc]
        _ = 1 := by rw [hU1, Matrix.mul_one, hV2]
    have hRowSum : ∀ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 = 1 := by
      intro i
      have h := congr_fun (congr_fun hW1 i) i
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq] at h
      have hRe := congr_arg Complex.re h
      simp only [Complex.re_sum, Complex.one_re] at hRe
      rw [← hRe]
      refine Finset.sum_congr rfl fun j _ => ?_
      have : W i j * star (W i j) = ((‖W i j‖ ^ 2 : ℝ) : ℂ) := by
        rw [mul_comm, star_mul_self_eq_norm_sq]
      rw [this, Complex.ofReal_re]
    have hColSum : ∀ j : Fin n, ∑ i : Fin n, ‖W i j‖ ^ 2 = 1 := by
      intro j
      have h := congr_fun (congr_fun hW2 j) j
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq] at h
      have hRe := congr_arg Complex.re h
      simp only [Complex.re_sum, Complex.one_re] at hRe
      rw [← hRe]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [star_mul_self_eq_norm_sq, Complex.ofReal_re]
    have hSumLam : ∑ i : Fin n, lam i = 1 := by
      have hTr : ρ.trace = (diagonal (fun i => (lam i : ℂ))).trace := by
        rw [hSpecρ]
        calc (U * diagonal (fun i => (lam i : ℂ)) * Uᴴ).trace
            = (Uᴴ * (U * diagonal (fun i => (lam i : ℂ)))).trace := Matrix.trace_mul_comm _ _
          _ = (diagonal (fun i => (lam i : ℂ))).trace := by rw [← Matrix.mul_assoc, hU2, Matrix.one_mul]
      rw [hTrρ] at hTr
      simpa [Matrix.trace, Matrix.diag_apply, Complex.re_sum] using (congr_arg Complex.re hTr).symm
    have hSumMu : ∑ j : Fin n, mu j = 1 := by
      have hSpecτ : τ = V * diagonal (fun j => (mu j : ℂ)) * Vᴴ := herm_spectral_eq hτ.isHermitian
      have hTr : τ.trace = (diagonal (fun j => (mu j : ℂ))).trace := by
        rw [hSpecτ]
        calc (V * diagonal (fun j => (mu j : ℂ)) * Vᴴ).trace
            = (Vᴴ * (V * diagonal (fun j => (mu j : ℂ)))).trace := Matrix.trace_mul_comm _ _
          _ = (diagonal (fun j => (mu j : ℂ))).trace := by rw [← Matrix.mul_assoc, hV2, Matrix.one_mul]
      rw [hTrτ] at hTr
      simpa [Matrix.trace, Matrix.diag_apply, Complex.re_sum] using (congr_arg Complex.re hTr).symm
    have hTr1 : (ρ * matLog ρ hρ).trace.re = ∑ i : Fin n, lam i * Real.log (lam i) := by
      have hC : (ρ * matLog ρ hρ).trace =
          (diagonal (fun i => (lam i : ℂ)) *
            diagonal (fun i => ((Real.log (lam i) : ℝ) : ℂ))).trace := by
        rw [matLog_def]
        conv_lhs => arg 1; arg 1; rw [hSpecρ]
        calc (U * diagonal (fun i => (lam i : ℂ)) * Uᴴ *
              (U * diagonal (fun i => ((Real.log (lam i) : ℝ) : ℂ)) * Uᴴ)).trace
            = (U * (diagonal (fun i => (lam i : ℂ)) * (Uᴴ * U) *
                diagonal (fun i => ((Real.log (lam i) : ℝ) : ℂ))) * Uᴴ).trace := by
                simp only [Matrix.mul_assoc]
          _ = (Uᴴ * (U * (diagonal (fun i => (lam i : ℂ)) *
                diagonal (fun i => ((Real.log (lam i) : ℝ) : ℂ))))).trace := by
                rw [hU2, Matrix.mul_one]; exact Matrix.trace_mul_comm _ _
          _ = (diagonal (fun i => (lam i : ℂ)) *
                diagonal (fun i => ((Real.log (lam i) : ℝ) : ℂ))).trace := by
                rw [← Matrix.mul_assoc, hU2, Matrix.one_mul]
      rw [hC, Matrix.diagonal_mul_diagonal]
      simp [Matrix.trace, Matrix.diag_apply, Complex.re_sum]
    have hTr2 : (ρ * matLog τ hτ).trace.re =
        ∑ i : Fin n, ∑ j : Fin n, lam i * ‖W i j‖ ^ 2 * Real.log (mu j) := by
      have hC : (ρ * matLog τ hτ).trace =
          (diagonal (fun i => (lam i : ℂ)) *
            (W * diagonal (fun j => ((Real.log (mu j) : ℝ) : ℂ)) * Wᴴ)).trace := by
        rw [matLog_def]
        conv_lhs => arg 1; arg 1; rw [hSpecρ]
        have hWH : Wᴴ = Vᴴ * U := by
          dsimp [W]; rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
        calc (U * diagonal (fun i => (lam i : ℂ)) * Uᴴ *
              (V * diagonal (fun j => ((Real.log (mu j) : ℝ) : ℂ)) * Vᴴ)).trace
            = (U * (diagonal (fun i => (lam i : ℂ)) * (Uᴴ * V) *
                diagonal (fun j => ((Real.log (mu j) : ℝ) : ℂ)) * Vᴴ)).trace := by
                simp only [Matrix.mul_assoc]
          _ = (diagonal (fun i => (lam i : ℂ)) * (Uᴴ * V) *
                diagonal (fun j => ((Real.log (mu j) : ℝ) : ℂ)) * Vᴴ * U).trace :=
                Matrix.trace_mul_comm _ _
          _ = (diagonal (fun i => (lam i : ℂ)) *
                (W * diagonal (fun j => ((Real.log (mu j) : ℝ) : ℂ)) * Wᴴ)).trace := by
                rw [hWH]; dsimp [W]; simp only [Matrix.mul_assoc]
      rw [hC]
      simp only [Matrix.trace, Matrix.diag_apply, Matrix.diagonal_mul, Complex.re_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Matrix.mul_apply, Finset.mul_sum, Complex.re_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [Matrix.mul_diagonal, Matrix.conjTranspose_apply]
      have hEqC : (lam i : ℂ) * (W i j * ((Real.log (mu j) : ℝ) : ℂ) * star (W i j)) =
          ((lam i * ‖W i j‖ ^ 2 * Real.log (mu j) : ℝ) : ℂ) := by
        calc (lam i : ℂ) * (W i j * ((Real.log (mu j) : ℝ) : ℂ) * star (W i j))
            = (lam i : ℂ) * (star (W i j) * W i j) * ((Real.log (mu j) : ℝ) : ℂ) := by ring
          _ = (lam i : ℂ) * ((‖W i j‖ ^ 2 : ℝ) : ℂ) * ((Real.log (mu j) : ℝ) : ℂ) := by
                rw [star_mul_self_eq_norm_sq]
          _ = ((lam i * ‖W i j‖ ^ 2 * Real.log (mu j) : ℝ) : ℂ) := by push_cast; ring
      rw [hEqC, Complex.ofReal_re]
    dsimp [qRelEnt]
    rw [mul_sub, Matrix.trace_sub, Complex.sub_re, hTr1, hTr2]
    have hRewrite :
        (∑ i : Fin n, lam i * Real.log (lam i)) -
        (∑ i : Fin n, ∑ j : Fin n, lam i * ‖W i j‖ ^ 2 * Real.log (mu j)) =
        ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * lam i * (-Real.log (mu j / lam i)) := by
      have h1 : ∑ i : Fin n, lam i * Real.log (lam i) =
          ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * lam i * Real.log (lam i) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_mul, ← Finset.sum_mul, hRowSum i, one_mul]
      rw [h1, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [Real.log_div (hτ.eigenvalues_pos j).ne' (hρ.eigenvalues_pos i).ne']
      ring
    rw [hRewrite]
    have hGe : ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * (lam i - mu j) ≤
        ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * lam i * (-Real.log (mu j / lam i)) := by
      refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
      have hLog := Real.log_le_sub_one_of_pos (div_pos (hτ.eigenvalues_pos j) (hρ.eigenvalues_pos i))
      have hNeg : 1 - mu j / lam i ≤ -Real.log (mu j / lam i) := by linarith
      have hMul := mul_le_mul_of_nonneg_left hNeg
        (mul_nonneg (sq_nonneg ‖W i j‖) (le_of_lt (hρ.eigenvalues_pos i)))
      have hLamNe : lam i ≠ 0 := (hρ.eigenvalues_pos i).ne'
      have hLhs : ‖W i j‖ ^ 2 * lam i * (1 - mu j / lam i) = ‖W i j‖ ^ 2 * (lam i - mu j) := by
        field_simp [hLamNe]
      linarith
    have hZero : ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * (lam i - mu j) = 0 := by
      have hS1 : ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * lam i = 1 := by
        calc ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * lam i
            = ∑ i : Fin n, (∑ j : Fin n, ‖W i j‖ ^ 2) * lam i := by
                refine Finset.sum_congr rfl fun i _ => (Finset.sum_mul _ _ _).symm
          _ = ∑ i : Fin n, lam i := by
                refine Finset.sum_congr rfl fun i _ => by rw [hRowSum i, one_mul]
          _ = 1 := hSumLam
      have hS2 : ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * mu j = 1 := by
        calc ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * mu j
            = ∑ j : Fin n, ∑ i : Fin n, ‖W i j‖ ^ 2 * mu j := Finset.sum_comm
          _ = ∑ j : Fin n, (∑ i : Fin n, ‖W i j‖ ^ 2) * mu j := by
                refine Finset.sum_congr rfl fun j _ => (Finset.sum_mul _ _ _).symm
          _ = ∑ j : Fin n, mu j := by
                refine Finset.sum_congr rfl fun j _ => by rw [hColSum j, one_mul]
          _ = 1 := hSumMu
      calc ∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * (lam i - mu j)
          = (∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * lam i) -
            (∑ i : Fin n, ∑ j : Fin n, ‖W i j‖ ^ 2 * mu j) := by
              simp only [mul_sub, Finset.sum_sub_distrib]
        _ = 1 - 1 := by rw [hS1, hS2]
        _ = 0 := sub_self 1
    linarith
  · intro α θ C T D D' hα hθ0 hθ2 hC hT hDeriv hODE
    let γ : ℝ := (2 - θ) * α
    let Deq : ℝ := (θ / (2 - θ)) * C
    have h2θ : 0 < 2 - θ := by linarith
    let g : ℝ → ℝ := fun t => Real.exp (γ * t) * (D t - Deq)
    have hg_deriv : ∀ t ∈ Set.Icc 0 T,
        HasDerivAt g (Real.exp (γ * t) * (D' t + γ * (D t - Deq))) t := by
      intro t ht
      have hExp : HasDerivAt (fun s => Real.exp (γ * s)) (Real.exp (γ * t) * γ) t := by
        have hLin : HasDerivAt (fun s => γ * s) γ t := by
          simpa using (hasDerivAt_id t).const_mul γ
        exact hLin.exp
      have hSub : HasDerivAt (fun s => D s - Deq) (D' t) t := (hDeriv t ht).sub_const Deq
      convert hExp.mul hSub using 1
      ring
    have hg_cont : ContinuousOn g (Set.Icc 0 T) :=
      fun t ht => (hg_deriv t ht).continuousAt.continuousWithinAt
    have hg_diff : DifferentiableOn ℝ g (interior (Set.Icc 0 T)) := by
      rw [interior_Icc]
      exact fun t ht => (hg_deriv t (Set.Ioo_subset_Icc_self ht)).differentiableAt.differentiableWithinAt
    have hg_anti : AntitoneOn g (Set.Icc 0 T) := by
      refine antitoneOn_of_deriv_nonpos (convex_Icc 0 T) hg_cont hg_diff fun t ht => ?_
      rw [interior_Icc] at ht
      have htIcc := Set.Ioo_subset_Icc_self ht
      rw [(hg_deriv t htIcc).deriv]
      refine mul_nonpos_of_nonneg_of_nonpos (le_of_lt (Real.exp_pos _)) ?_
      have hEq : γ * (D t - Deq) = (2 * α) * D t - θ * α * (D t + C) := by
        dsimp [γ, Deq]
        field_simp [h2θ.ne']
        ring
      have hIne := hODE t htIcc
      linarith
    have hLe := hg_anti ⟨le_rfl, hT⟩ ⟨hT, le_rfl⟩ hT
    dsimp [g] at hLe
    rw [mul_zero, Real.exp_zero, one_mul] at hLe
    have hMul := mul_le_mul_of_nonneg_left hLe (le_of_lt (Real.exp_pos (-(γ * T))))
    rw [← mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero, one_mul] at hMul
    dsimp [γ, Deq] at hMul
    linarith
  · intro θ hθ0 hθ2
    have hProdPos : 0 < θ * (2 - θ) := mul_pos hθ0 (by linarith)
    have hProdLe : θ * (2 - θ) ≤ 1 := by nlinarith [sq_nonneg (θ - 1)]
    constructor
    · exact one_le_inv₀ hProdPos |>.mpr hProdLe
    · constructor
      · intro hInv
        have hEq : θ * (2 - θ) = 1 := inv_eq_one.mp hInv
        have hSq : (θ - 1) ^ 2 = 0 := by linarith
        linarith [sq_eq_zero_iff.mp hSq]
      · intro h1; subst h1; norm_num

/-- Concave (`0 < γ < 1`) vs convex (`γ = 2`) entropy dichotomy,
    exact finite-`q` detailed balance, and canonical partition divergence.
    For `S(E) = σ₀ E^γ` (`σ₀ > 0`):
    (a) Sublinear concave regime (`0 < γ < 1`): `S` is `StrictConcaveOn ℝ (Set.Ioi 0)`, obeys the
        strict downward-jump tangent bound `S(E - q) - S(E) < -q S'(E)` (`0 < q < E`), and
        satisfies exact finite-`q` detailed balance `π(E) w₊(E, q) = π(E + q) w₋(E + q, q)`.
    (b) Convex BH regime (`γ = 2`): `S` is `StrictConvexOn ℝ (Set.Ioi 0)`, satisfies the strict
        two-sided tangent bracket `q S'(E) < S(E + q) - S(E) < q S'(E + q)` (`E > 0, q > 0`), and
        for EVERY `β : ℝ`, `exp(σ₀ E² - β E) → +∞` as `E → +∞` and is NOT `IntegrableOn (Set.Ici 0)`. -/
theorem concave_vs_convex_entropy_detailed_balance_dichotomy :
    (∀ (σ₀ γ β : ℝ), 0 < σ₀ → 0 < γ → γ < 1 →
      StrictConcaveOn ℝ (Set.Ioi 0) (fun E : ℝ => σ₀ * E ^ γ) ∧
      (∀ E q : ℝ, 0 < q → q < E →
        σ₀ * (E - q) ^ γ - σ₀ * E ^ γ < -q * (σ₀ * γ * E ^ (γ - 1))) ∧
      (∀ E q : ℝ,
        let π : ℝ → ℝ := fun x => Real.exp (σ₀ * x ^ γ - β * x)
        let wP : ℝ → ℝ → ℝ := fun x dq => Real.exp ((σ₀ * (x + dq) ^ γ - σ₀ * x ^ γ - β * dq) / 2)
        let wM : ℝ → ℝ → ℝ := fun x dq => Real.exp ((σ₀ * (x - dq) ^ γ - σ₀ * x ^ γ + β * dq) / 2)
        π E * wP E q = π (E + q) * wM (E + q) q)) ∧
    (∀ (σ₀ β : ℝ), 0 < σ₀ →
      StrictConvexOn ℝ (Set.Ioi 0) (fun E : ℝ => σ₀ * E ^ 2) ∧
      (∀ E q : ℝ, 0 < E → 0 < q →
        q * (2 * σ₀ * E) < σ₀ * (E + q) ^ 2 - σ₀ * E ^ 2 ∧
        σ₀ * (E + q) ^ 2 - σ₀ * E ^ 2 < q * (2 * σ₀ * (E + q))) ∧
      Filter.Tendsto (fun E : ℝ => Real.exp (σ₀ * E ^ 2 - β * E)) Filter.atTop Filter.atTop ∧
      ¬ MeasureTheory.IntegrableOn (fun E : ℝ => Real.exp (σ₀ * E ^ 2 - β * E))
          (Set.Ici 0) MeasureTheory.volume) := by
  constructor
  · intro σ₀ γ β hσ₀ hγ0 hγ1
    have hDeriv1 : ∀ x : ℝ, 0 < x →
        HasDerivAt (fun E : ℝ => σ₀ * E ^ γ) (σ₀ * γ * x ^ (γ - 1)) x := by
      intro x hx
      have h := (Real.hasDerivAt_rpow_const (Or.inl hx.ne') (p := γ)).const_mul σ₀
      convert h using 1; ring
    have hDeriv2 : ∀ x : ℝ, 0 < x →
        HasDerivAt (fun E : ℝ => σ₀ * γ * E ^ (γ - 1))
          (σ₀ * γ * (γ - 1) * x ^ (γ - 2)) x := by
      intro x hx
      have h := (Real.hasDerivAt_rpow_const (Or.inl hx.ne') (p := γ - 1)).const_mul (σ₀ * γ)
      have hExp : γ - 1 - 1 = γ - 2 := by ring
      rw [hExp] at h
      convert h using 1; ring
    have hConc : StrictConcaveOn ℝ (Set.Ioi 0) (fun E : ℝ => σ₀ * E ^ γ) := by
      refine strictConcaveOn_of_deriv2_neg (convex_Ioi 0) ?_ ?_
      · exact fun x hx => (hDeriv1 x hx).continuousAt.continuousWithinAt
      · intro x hx
        rw [interior_Ioi] at hx
        have hEqLoc : deriv (fun E : ℝ => σ₀ * E ^ γ) =ᶠ[nhds x]
            fun E : ℝ => σ₀ * γ * E ^ (γ - 1) := by
          filter_upwards [isOpen_Ioi.mem_nhds hx] with y hy
          exact (hDeriv1 y hy).deriv
        change deriv (deriv (fun E : ℝ => σ₀ * E ^ γ)) x < 0
        rw [hEqLoc.deriv_eq, (hDeriv2 x hx).deriv]
        have hxPow : 0 < x ^ (γ - 2) := Real.rpow_pos_of_pos hx _
        have hNeg : σ₀ * γ * (γ - 1) < 0 := mul_neg_of_pos_of_neg (mul_pos hσ₀ hγ0) (by linarith)
        exact mul_neg_of_neg_of_pos hNeg hxPow
    refine ⟨hConc, ?_, ?_⟩
    · intro E q hq hqE
      have hCont : ContinuousOn (fun x : ℝ => σ₀ * x ^ γ) (Set.Icc (E - q) E) :=
        fun x hx => (hDeriv1 x (by linarith [hx.1])).continuousAt.continuousWithinAt
      obtain ⟨c, hc, hSlope⟩ := exists_hasDerivAt_eq_slope (fun x : ℝ => σ₀ * x ^ γ)
        (fun x => σ₀ * γ * x ^ (γ - 1)) (by linarith : E - q < E) hCont
        (fun x hx => hDeriv1 x (by linarith [hx.1]))
      have hcPos : 0 < c := by linarith [hc.1]
      have hPowGt : E ^ (γ - 1) < c ^ (γ - 1) := by
        have hNeg : γ - 1 < 0 := by linarith
        exact Real.rpow_lt_rpow_of_neg hcPos hc.2 hNeg
      have hDerivGt : σ₀ * γ * E ^ (γ - 1) < σ₀ * γ * c ^ (γ - 1) :=
        mul_lt_mul_of_pos_left hPowGt (mul_pos hσ₀ hγ0)
      have hEq : σ₀ * E ^ γ - σ₀ * (E - q) ^ γ = q * (σ₀ * γ * c ^ (γ - 1)) := by
        have hSub : E - (E - q) = q := by ring
        rw [hSub] at hSlope
        have := (eq_div_iff hq.ne').mp hSlope
        linarith
      nlinarith
    · intro E q π wP wM
      dsimp [π, wP, wM]
      rw [← Real.exp_add, ← Real.exp_add]
      congr 1
      have hCancel : E + q - q = E := by ring
      rw [hCancel]
      ring
  · intro σ₀ β hσ₀
    have hConv : StrictConvexOn ℝ (Set.Ioi 0) (fun E : ℝ => σ₀ * E ^ 2) := by
      refine ⟨convex_Ioi 0, fun x _ y _ hxy a b ha hb hab => ?_⟩
      simp only [smul_eq_mul]
      have hSub : a * (σ₀ * x ^ 2) + b * (σ₀ * y ^ 2) - σ₀ * (a * x + b * y) ^ 2 =
          σ₀ * a * b * (x - y) ^ 2 := by
        have hb1 : b = 1 - a := by linarith
        rw [hb1]; ring
      have hPos : 0 < σ₀ * a * b * (x - y) ^ 2 :=
        mul_pos (mul_pos (mul_pos hσ₀ ha) hb) (sq_pos_of_ne_zero (sub_ne_zero.mpr hxy))
      linarith
    have hTend : Filter.Tendsto (fun E : ℝ => Real.exp (σ₀ * E ^ 2 - β * E))
        Filter.atTop Filter.atTop := by
      refine Real.tendsto_exp_atTop.comp ?_
      rw [Filter.tendsto_atTop_atTop]
      intro M
      refine ⟨max (|β| / σ₀ + 1) (max 1 (M / σ₀ + 1)), fun E hE => ?_⟩
      have hE1 : |β| / σ₀ + 1 ≤ E := le_trans (le_max_left _ _) hE
      have hE2 : 1 ≤ E := le_trans (le_trans (le_max_left _ _) (le_max_right _ _)) hE
      have hE3 : M / σ₀ + 1 ≤ E := le_trans (le_trans (le_max_right _ _) (le_max_right _ _)) hE
      have hσE : |β| + σ₀ ≤ σ₀ * E := by
        have := mul_le_mul_of_nonneg_left hE1 (le_of_lt hσ₀)
        rwa [mul_add, mul_div_cancel₀ _ hσ₀.ne', mul_one] at this
      have hσM : M + σ₀ ≤ σ₀ * E := by
        have := mul_le_mul_of_nonneg_left hE3 (le_of_lt hσ₀)
        rwa [mul_add, mul_div_cancel₀ _ hσ₀.ne', mul_one] at this
      have hβ_le : β ≤ |β| := le_abs_self β
      nlinarith
    have hNotInt : ¬ MeasureTheory.IntegrableOn (fun E : ℝ => Real.exp (σ₀ * E ^ 2 - β * E))
        (Set.Ici 0) MeasureTheory.volume := by
      intro hInt
      obtain ⟨M, hM⟩ := (Filter.tendsto_atTop_atTop.mp hTend) 1
      let M0 : ℝ := max 0 M
      have hSub : Set.Ici M0 ⊆ Set.Ici (0 : ℝ) := Set.Ici_subset_Ici.mpr (le_max_left 0 M)
      have hIntM : MeasureTheory.IntegrableOn (fun E : ℝ => Real.exp (σ₀ * E ^ 2 - β * E))
          (Set.Ici M0) MeasureTheory.volume := hInt.mono_set hSub
      have hConstInt : MeasureTheory.IntegrableOn (fun _ : ℝ => (1 : ℝ))
          (Set.Ici M0) MeasureTheory.volume := by
        refine hIntM.mono' (MeasureTheory.aestronglyMeasurable_const) ?_
        filter_upwards [MeasureTheory.ae_restrict_mem measurableSet_Ici] with E hE
        have hEM : M ≤ E := le_trans (le_max_right 0 M) hE
        simpa [Real.norm_eq_abs] using hM E hEM
      have hIff := (MeasureTheory.integrableOn_const_iff (C := (1 : ℝ)) (s := Set.Ici M0)
        (μ := MeasureTheory.volume)).mp hConstInt
      rcases hIff with hZero | hFin
      · simp at hZero
      · rw [Real.volume_Ici] at hFin
        exact lt_irrefl ⊤ hFin
    refine ⟨hConv, ?_, hTend, hNotInt⟩
    intro E q hE hq
    have hDiff : σ₀ * (E + q) ^ 2 - σ₀ * E ^ 2 = q * (2 * σ₀ * E) + σ₀ * q ^ 2 := by ring
    have hDiff2 : q * (2 * σ₀ * (E + q)) - (σ₀ * (E + q) ^ 2 - σ₀ * E ^ 2) = σ₀ * q ^ 2 := by ring
    have hPos : 0 < σ₀ * q ^ 2 := by positivity
    constructor <;> linarith

end OSTQD_P12.DynamicFoliationHJXQOT
