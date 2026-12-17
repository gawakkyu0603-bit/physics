import Mathlib.Analysis.CStarAlgebra.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Quotient.Basic
import Mathlib.Topology.MetricSpace.Cauchy
import Mathlib.Tactic

/-!
# OSTQD_P12.OperatorPerspectiveCStarGNS

Machine-checked operator-algebraic cores for noncommutative operator perspectives,
harmonic means, Kraus/CPTP monotonicity, Kadison-Choi and quantum chi-squared DPI,
and abstract infinite-dimensional Banach C*-algebra GNS quotient representations.
-/

namespace OSTQD_P12.OperatorPerspectiveCStarGNS

open scoped BigOperators Matrix ComplexOrder
open Complex Matrix

/-! ============================================================================
    SECTION 1: NON-COMMUTATIVE OPERATOR PERSPECTIVE, HARMONIC MEAN, KRAUS
               MONOTONICITY, KADISON–CHOI, & QUANTUM χ²-DIVERGENCE DPI
    ============================================================================ -/

/-- Non-commutative Kiefer–Lieb–Effros matrix perspective `(X, Y) ↦ Xᴴ * Y⁻¹ * X`. -/
noncomputable def matPerspective {n : ℕ} (X Y : Matrix (Fin n) (Fin n) ℂ) :
    Matrix (Fin n) (Fin n) ℂ :=
  Xᴴ * Y⁻¹ * X

/-- Non-commutative Kubo–Ando matrix harmonic mean (parallel sum) `A : B := (A⁻¹ + B⁻¹)⁻¹`. -/
noncomputable def matHarmonicMean {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℂ) :
    Matrix (Fin n) (Fin n) ℂ :=
  (A⁻¹ + B⁻¹)⁻¹

/-- General finite-dimensional completely positive Kraus channel `Φ(M) = ∑ k, K k * M * (K k)ᴴ`. -/
def krausMap {n m r : ℕ} (K : Fin r → Matrix (Fin m) (Fin n) ℂ)
    (M : Matrix (Fin n) (Fin n) ℂ) : Matrix (Fin m) (Fin m) ℂ :=
  ∑ k : Fin r, K k * M * (K k)ᴴ

private lemma smul_posSemidef_real {ι : Type*} [Fintype ι] [DecidableEq ι]
    (c : ℝ) (hc : 0 ≤ c)
    (M : Matrix ι ι ℂ) (hM : M.PosSemidef) :
    ((c : ℂ) • M).PosSemidef := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec] at hM ⊢
  refine ⟨?_, fun x => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, Complex.star_def,
      Complex.conj_ofReal, hM.1.eq]
  · rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    have hcC : (0 : ℂ) ≤ (c : ℂ) := by
      rw [Complex.le_def]; exact ⟨hc, rfl⟩
    exact mul_nonneg hcC (hM.2 x)

private lemma posDef_add_posDef {n : ℕ} {A B : Matrix (Fin n) (Fin n) ℂ}
    (hA : A.PosDef) (hB : B.PosDef) : (A + B).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hA hB ⊢
  refine ⟨hA.1.add hB.1, fun x hx => ?_⟩
  rw [Matrix.add_mulVec, dotProduct_add]
  exact add_pos (hA.2 hx) (hB.2 hx)

private lemma posDef_convex_comb {n : ℕ} {A B : Matrix (Fin n) (Fin n) ℂ}
    (hA : A.PosDef) (hB : B.PosDef) {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    (((1 - t : ℝ) : ℂ) • A + (t : ℂ) • B).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hA hB ⊢
  refine ⟨?_, fun x hx => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.conjTranspose_add, Matrix.conjTranspose_smul,
      Matrix.conjTranspose_smul, Complex.star_def, Complex.conj_ofReal,
      Complex.conj_ofReal, hA.1.eq, hB.1.eq]
  · rw [Matrix.add_mulVec, dotProduct_add, Matrix.smul_mulVec, Matrix.smul_mulVec,
      dotProduct_smul, dotProduct_smul, smul_eq_mul, smul_eq_mul]
    have hAx := hA.2 hx
    have hBx := hB.2 hx
    rw [Complex.lt_def, Complex.zero_re, Complex.zero_im] at hAx hBx ⊢
    rw [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_re,
      Complex.mul_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
      Complex.ofReal_re, Complex.ofReal_im]
    refine ⟨?_, by rw [← hAx.2, ← hBx.2]; ring⟩
    by_cases ht : t = 0
    · subst ht; linarith [hAx.1]
    · have ht_pos : 0 < t := lt_of_le_of_ne ht0 (Ne.symm ht)
      nlinarith [hAx.1, hBx.1]

private lemma perspective_schur_block_psd {n : ℕ}
    (X Y : Matrix (Fin n) (Fin n) ℂ) (hY : Y.PosDef) :
    (Matrix.fromBlocks Y X Xᴴ (matPerspective X Y)).PosSemidef := by
  let _ : Invertible Y := hY.isUnit.invertible
  rw [Matrix.PosDef.fromBlocks₁₁ X (matPerspective X Y) hY]
  have hzero : matPerspective X Y - Xᴴ * Y⁻¹ * X = 0 := by
    dsimp only [matPerspective]; exact sub_self _
  rw [hzero]
  exact Matrix.PosSemidef.zero

private lemma harmonic_mean_identity {n : ℕ} {A B : Matrix (Fin n) (Fin n) ℂ}
    (hA : A.PosDef) (hB : B.PosDef) :
    matHarmonicMean A B = A - A * (A + B)⁻¹ * A := by
  have hAB : (A + B).PosDef := posDef_add_posDef hA hB
  let _ : Invertible A := hA.isUnit.invertible
  let _ : Invertible B := hB.isUnit.invertible
  let _ : Invertible (A + B) := hAB.isUnit.invertible
  have hmul : (A⁻¹ + B⁻¹) * (A - A * (A + B)⁻¹ * A) = 1 := by
    have hA_inv : A⁻¹ * A = 1 := by rw [← invOf_eq_nonsing_inv A]; exact invOf_mul_self A
    have hB_inv : B⁻¹ * B = 1 := by rw [← invOf_eq_nonsing_inv B]; exact invOf_mul_self B
    have hAB_inv : (A + B) * (A + B)⁻¹ = 1 := by
      rw [← invOf_eq_nonsing_inv (A + B)]; exact mul_invOf_self (A + B)
    have hfac : (1 + B⁻¹ * A) * (A + B)⁻¹ = B⁻¹ * ((B + A) * (A + B)⁻¹) := by
      calc (1 + B⁻¹ * A) * (A + B)⁻¹
          = (B⁻¹ * B + B⁻¹ * A) * (A + B)⁻¹ := by rw [hB_inv]
        _ = (B⁻¹ * (B + A)) * (A + B)⁻¹ := by rw [mul_add]
        _ = B⁻¹ * ((B + A) * (A + B)⁻¹) := by rw [Matrix.mul_assoc]
    calc (A⁻¹ + B⁻¹) * (A - A * (A + B)⁻¹ * A)
        = (A⁻¹ + B⁻¹) * A - (A⁻¹ + B⁻¹) * (A * (A + B)⁻¹ * A) := by rw [mul_sub]
      _ = (A⁻¹ * A + B⁻¹ * A) - ((A⁻¹ * A + B⁻¹ * A) * (A + B)⁻¹) * A := by
          simp only [add_mul, Matrix.mul_assoc]
      _ = (1 + B⁻¹ * A) - ((1 + B⁻¹ * A) * (A + B)⁻¹) * A := by rw [hA_inv]
      _ = (1 + B⁻¹ * A) - (B⁻¹ * ((B + A) * (A + B)⁻¹)) * A := by rw [hfac]
      _ = (1 + B⁻¹ * A) - (B⁻¹ * ((A + B) * (A + B)⁻¹)) * A := by rw [add_comm B A]
      _ = (1 + B⁻¹ * A) - B⁻¹ * A := by rw [hAB_inv, Matrix.mul_one]
      _ = 1 := by abel
  dsimp only [matHarmonicMean]
  exact Matrix.inv_eq_right_inv hmul

/-- Noncommutative Operator Perspective Joint Convexity and Harmonic Mean Concavity:
    Full **Non-Commutative Two-Variable Joint Operator Convexity** of the Kiefer–Lieb–Effros
    matrix perspective `(X, Y) ↦ Xᴴ * Y⁻¹ * X`, exact non-commutative parallel-sum identity
    `A : B = A - A (A + B)⁻¹ A`, and **Kubo–Ando Joint Operator Concavity** of the matrix
    harmonic mean `(A, B) ↦ (A⁻¹ + B⁻¹)⁻¹`, with ZERO commutativity assumptions. -/
theorem noncommutative_perspective_joint_convexity_and_harmonic_concavity
    {n : ℕ} (X₁ X₂ Y₁ Y₂ A₁ A₂ B₁ B₂ : Matrix (Fin n) (Fin n) ℂ)
    (hY₁ : Y₁.PosDef) (hY₂ : Y₂.PosDef)
    (hA₁ : A₁.PosDef) (hA₂ : A₂.PosDef) (hB₁ : B₁.PosDef) (hB₂ : B₂.PosDef)
    (t : ℝ) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    (((1 - t : ℝ) : ℂ) • matPerspective X₁ Y₁ + (t : ℂ) • matPerspective X₂ Y₂ -
      matPerspective (((1 - t : ℝ) : ℂ) • X₁ + (t : ℂ) • X₂)
        (((1 - t : ℝ) : ℂ) • Y₁ + (t : ℂ) • Y₂)).PosSemidef ∧
    (matHarmonicMean A₁ B₁ = A₁ - A₁ * (A₁ + B₁)⁻¹ * A₁) ∧
    (matHarmonicMean (((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂)
        (((1 - t : ℝ) : ℂ) • B₁ + (t : ℂ) • B₂) -
      (((1 - t : ℝ) : ℂ) • matHarmonicMean A₁ B₁ +
        (t : ℂ) • matHarmonicMean A₂ B₂)).PosSemidef := by
  have hjoint : ∀ (U₁ U₂ V₁ V₂ : Matrix (Fin n) (Fin n) ℂ), V₁.PosDef → V₂.PosDef →
      (((1 - t : ℝ) : ℂ) • matPerspective U₁ V₁ + (t : ℂ) • matPerspective U₂ V₂ -
        matPerspective (((1 - t : ℝ) : ℂ) • U₁ + (t : ℂ) • U₂)
          (((1 - t : ℝ) : ℂ) • V₁ + (t : ℂ) • V₂)).PosSemidef := by
    intro U₁ U₂ V₁ V₂ hV₁ hV₂
    have hV : (((1 - t : ℝ) : ℂ) • V₁ + (t : ℂ) • V₂).PosDef :=
      posDef_convex_comb hV₁ hV₂ ht0 ht1
    have h1 := smul_posSemidef_real (1 - t) (by linarith) _ (perspective_schur_block_psd U₁ V₁ hV₁)
    have h2 := smul_posSemidef_real t ht0 _ (perspective_schur_block_psd U₂ V₂ hV₂)
    have hsum := h1.add h2
    have hblk_eq :
        ((1 - t : ℝ) : ℂ) • Matrix.fromBlocks V₁ U₁ U₁ᴴ (matPerspective U₁ V₁) +
        (t : ℂ) • Matrix.fromBlocks V₂ U₂ U₂ᴴ (matPerspective U₂ V₂) =
        Matrix.fromBlocks
          (((1 - t : ℝ) : ℂ) • V₁ + (t : ℂ) • V₂)
          (((1 - t : ℝ) : ℂ) • U₁ + (t : ℂ) • U₂)
          ((((1 - t : ℝ) : ℂ) • U₁ + (t : ℂ) • U₂)ᴴ)
          (((1 - t : ℝ) : ℂ) • matPerspective U₁ V₁ + (t : ℂ) • matPerspective U₂ V₂) := by
      rw [Matrix.fromBlocks_smul, Matrix.fromBlocks_smul, Matrix.fromBlocks_add]
      congr 1
      rw [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, Matrix.conjTranspose_smul,
        Complex.star_def, Complex.conj_ofReal, Complex.conj_ofReal]
    rw [hblk_eq] at hsum
    let _ : Invertible (((1 - t : ℝ) : ℂ) • V₁ + (t : ℂ) • V₂) := hV.isUnit.invertible
    have hschur := (Matrix.PosDef.fromBlocks₁₁
      (((1 - t : ℝ) : ℂ) • U₁ + (t : ℂ) • U₂)
      (((1 - t : ℝ) : ℂ) • matPerspective U₁ V₁ + (t : ℂ) • matPerspective U₂ V₂) hV).mp hsum
    have hinv : ⅟ (((1 - t : ℝ) : ℂ) • V₁ + (t : ℂ) • V₂) =
        (((1 - t : ℝ) : ℂ) • V₁ + (t : ℂ) • V₂)⁻¹ := invOf_eq_nonsing_inv _
    simpa only [matPerspective, hinv] using hschur
  refine ⟨hjoint X₁ X₂ Y₁ Y₂ hY₁ hY₂, harmonic_mean_identity hA₁ hB₁, ?_⟩
  have hA : (((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂).PosDef := posDef_convex_comb hA₁ hA₂ ht0 ht1
  have hB : (((1 - t : ℝ) : ℂ) • B₁ + (t : ℂ) • B₂).PosDef := posDef_convex_comb hB₁ hB₂ ht0 ht1
  have hAB1 : (A₁ + B₁).PosDef := posDef_add_posDef hA₁ hB₁
  have hAB2 : (A₂ + B₂).PosDef := posDef_add_posDef hA₂ hB₂
  have hpersp := hjoint A₁ A₂ (A₁ + B₁) (A₂ + B₂) hAB1 hAB2
  have hid1 := harmonic_mean_identity hA₁ hB₁
  have hid2 := harmonic_mean_identity hA₂ hB₂
  have hidc := harmonic_mean_identity hA hB
  have hcomb_eq :
      (((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂) + (((1 - t : ℝ) : ℂ) • B₁ + (t : ℂ) • B₂) =
      ((1 - t : ℝ) : ℂ) • (A₁ + B₁) + (t : ℂ) • (A₂ + B₂) := by
    simp only [smul_add]; abel
  have hA1h : A₁ᴴ = A₁ := hA₁.1.eq
  have hA2h : A₂ᴴ = A₂ := hA₂.1.eq
  have hAch : (((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂)ᴴ =
      ((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂ := hA.1.eq
  have heq :
      matHarmonicMean (((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂)
        (((1 - t : ℝ) : ℂ) • B₁ + (t : ℂ) • B₂) -
      (((1 - t : ℝ) : ℂ) • matHarmonicMean A₁ B₁ + (t : ℂ) • matHarmonicMean A₂ B₂) =
      ((1 - t : ℝ) : ℂ) • matPerspective A₁ (A₁ + B₁) +
      (t : ℂ) • matPerspective A₂ (A₂ + B₂) -
      matPerspective (((1 - t : ℝ) : ℂ) • A₁ + (t : ℂ) • A₂)
        (((1 - t : ℝ) : ℂ) • (A₁ + B₁) + (t : ℂ) • (A₂ + B₂)) := by
    rw [hidc, hid1, hid2, hcomb_eq]
    dsimp only [matPerspective]
    rw [hA1h, hA2h, hAch, smul_sub, smul_sub]
    abel
  rw [heq]
  exact hpersp

private lemma block_diag_kraus_psd {n m r : ℕ}
    (K : Fin r → Matrix (Fin m) (Fin n) ℂ)
    (P Q R S : Matrix (Fin n) (Fin n) ℂ)
    (hM : (Matrix.fromBlocks P Q R S).PosSemidef) :
    (Matrix.fromBlocks (krausMap K P) (krausMap K Q)
      (krausMap K R) (krausMap K S)).PosSemidef := by
  have hsum_eq :
      Matrix.fromBlocks (krausMap K P) (krausMap K Q) (krausMap K R) (krausMap K S) =
      ∑ k : Fin r,
        Matrix.fromBlocks (K k) 0 0 (K k) *
        Matrix.fromBlocks P Q R S *
        (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ := by
    dsimp only [krausMap]
    have hstep : ∀ k : Fin r,
        Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
          (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ =
        Matrix.fromBlocks (K k * P * (K k)ᴴ) (K k * Q * (K k)ᴴ)
          (K k * R * (K k)ᴴ) (K k * S * (K k)ᴴ) := by
      intro k
      rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
        Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
      simp [Matrix.mul_assoc]
    simp_rw [hstep]
    ext (i | i) (j | j) <;> simp [Matrix.sum_apply]
  rw [hsum_eq]
  -- Sum of PSD congruences is PSD
  have hterm : ∀ k : Fin r,
      (Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
        (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ).PosSemidef := by
    intro k
    let Bk : Matrix (Fin m ⊕ Fin m) (Fin n ⊕ Fin n) ℂ := Matrix.fromBlocks (K k) 0 0 (K k)
    let M : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ := Matrix.fromBlocks P Q R S
    change (Bk * M * Bkᴴ).PosSemidef
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨?_, fun z => ?_⟩
    · rw [Matrix.IsHermitian, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
        Matrix.conjTranspose_conjTranspose, hM.isHermitian.eq, Matrix.mul_assoc]
    · have hvec : star z ⬝ᵥ (Bk * M * Bkᴴ) *ᵥ z = star (Bkᴴ *ᵥ z) ⬝ᵥ M *ᵥ (Bkᴴ *ᵥ z) := by
        rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
          Matrix.dotProduct_mulVec]
        congr 1
        ext i
        simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
      rw [hvec]
      exact (Matrix.posSemidef_iff_dotProduct_mulVec.mp hM).2 (Bkᴴ *ᵥ z)
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨?_, fun z => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.conjTranspose_sum]
    refine Finset.sum_congr rfl fun k _ => (hterm k).isHermitian.eq
  · have hlin :
        star z ⬝ᵥ (∑ k : Fin r,
          Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
            (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) *ᵥ z =
        ∑ k : Fin r,
          star z ⬝ᵥ (Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
            (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) *ᵥ z := by
      simp only [dotProduct, Matrix.mulVec, Matrix.sum_apply, Finset.sum_mul, Finset.mul_sum]
      have hswap1 : ∀ x,
          ∑ y, ∑ k : Fin r, star z x *
            ((Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
              (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) x y * z y) =
          ∑ k : Fin r, ∑ y, star z x *
            ((Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
              (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) x y * z y) := fun x => Finset.sum_comm
      simp_rw [hswap1]
      exact Finset.sum_comm
    rw [hlin]
    exact Finset.sum_nonneg fun k _ => (Matrix.posSemidef_iff_dotProduct_mulVec.mp (hterm k)).2 z

private lemma krausMap_conjTranspose {n m r : ℕ}
    (K : Fin r → Matrix (Fin m) (Fin n) ℂ) (X : Matrix (Fin n) (Fin n) ℂ) :
    (krausMap K X)ᴴ = krausMap K Xᴴ := by
  dsimp only [krausMap]
  rw [Matrix.conjTranspose_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
    Matrix.mul_assoc]

private lemma krausMap_add {n m r : ℕ}
    (K : Fin r → Matrix (Fin m) (Fin n) ℂ) (A B : Matrix (Fin n) (Fin n) ℂ) :
    krausMap K (A + B) = krausMap K A + krausMap K B := by
  dsimp only [krausMap]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => by rw [Matrix.mul_add, Matrix.add_mul]

private lemma krausMap_sub {n m r : ℕ}
    (K : Fin r → Matrix (Fin m) (Fin n) ℂ) (A B : Matrix (Fin n) (Fin n) ℂ) :
    krausMap K (A - B) = krausMap K A - krausMap K B := by
  dsimp only [krausMap]
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun k _ => by rw [Matrix.mul_sub, Matrix.sub_mul]

private lemma krausMap_trace_preserving {n m r : ℕ}
    (K : Fin r → Matrix (Fin m) (Fin n) ℂ)
    (hTP : ∑ k : Fin r, (K k)ᴴ * K k = 1)
    (M : Matrix (Fin n) (Fin n) ℂ) :
    (krausMap K M).trace = M.trace := by
  dsimp only [krausMap]
  rw [Matrix.trace_sum]
  have hstep : ∀ k : Fin r, (K k * M * (K k)ᴴ).trace = ((K k)ᴴ * K k * M).trace := by
    intro k
    rw [Matrix.trace_mul_comm (K k * M) (K k)ᴴ, Matrix.mul_assoc]
  simp_rw [hstep]
  rw [← Matrix.trace_sum, ← Finset.sum_mul, hTP, Matrix.one_mul]

private lemma posSemidef_trace_re_nonneg {n : ℕ} {M : Matrix (Fin n) (Fin n) ℂ}
    (hM : M.PosSemidef) : 0 ≤ M.trace.re := by
  rw [Matrix.trace, Complex.re_sum]
  refine Finset.sum_nonneg fun i _ => ?_
  have hdiag : (0 : ℂ) ≤ M i i := by
    have hq := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hM).2 (Pi.single i 1)
    simpa [dotProduct, Matrix.mulVec, Pi.single_apply] using hq
  exact (Complex.le_def.mp hdiag).1

/-- Kraus/CPTP Monotonicity, Kadison–Choi Inequality, and Quantum χ² Data Processing:
    For EVERY finite-dimensional completely positive Kraus channel
    `Φ(M) = ∑ k, K k * M * (K k)ᴴ`:
    1. **Operator-Perspective Monotonicity (Petz / Lieb–Effros DPI Core)**:
       `Φ(X)ᴴ Φ(Y)⁻¹ Φ(X) ⪯ Φ(Xᴴ Y⁻¹ X)` for ALL `X` and `Y ≻ 0` with `Φ(Y) ≻ 0`.
    2. **Kubo–Ando Operator Harmonic-Mean Monotonicity**:
       `Φ(A : B) ⪯ Φ(A) : Φ(B)` for ALL `A, B ≻ 0` with `Φ(A), Φ(B) ≻ 0`.
    3. **Non-Commutative Kadison–Choi Operator Jensen Inequalities** (when `Φ` is unital):
       `Φ(Y)⁻¹ ⪯ Φ(Y⁻¹)` AND `Φ(H)² ⪯ Φ(H²)` for EVERY Hermitian `H`.
    4. **Non-Commutative Quantum χ²-Divergence Data Processing Inequality** (when `Φ` is CPTP):
       `Re Tr(Φ(ρ) Φ(σ)⁻¹ Φ(ρ)) ≤ Re Tr(ρ σ⁻¹ ρ)` for EVERY Hermitian `ρ` and `σ ≻ 0` with `Φ(σ) ≻ 0`. -/
theorem kraus_monotonicity_perspective_harmonic_kadison_choi_and_chi2_dpi
    {n m r : ℕ} (K : Fin r → Matrix (Fin m) (Fin n) ℂ) :
    (∀ (X Y : Matrix (Fin n) (Fin n) ℂ), Y.PosDef → (krausMap K Y).PosDef →
      (krausMap K (matPerspective X Y) -
        matPerspective (krausMap K X) (krausMap K Y)).PosSemidef) ∧
    (∀ (A B : Matrix (Fin n) (Fin n) ℂ), A.PosDef → B.PosDef →
      (krausMap K A).PosDef → (krausMap K B).PosDef →
      (matHarmonicMean (krausMap K A) (krausMap K B) -
        krausMap K (matHarmonicMean A B)).PosSemidef) ∧
    (krausMap K 1 = 1 →
      (∀ (Y : Matrix (Fin n) (Fin n) ℂ), Y.PosDef → (krausMap K Y).PosDef →
        (krausMap K Y⁻¹ - (krausMap K Y)⁻¹).PosSemidef) ∧
      (∀ (H : Matrix (Fin n) (Fin n) ℂ), H.IsHermitian →
        (krausMap K (H * H) - krausMap K H * krausMap K H).PosSemidef)) ∧
    ((∑ k : Fin r, (K k)ᴴ * K k = 1) →
      ∀ (ρ σ : Matrix (Fin n) (Fin n) ℂ), ρ.IsHermitian → σ.PosDef → (krausMap K σ).PosDef →
        (krausMap K ρ * (krausMap K σ)⁻¹ * krausMap K ρ).trace.re ≤
          (ρ * σ⁻¹ * ρ).trace.re) := by
  have hpersp_mono : ∀ (X Y : Matrix (Fin n) (Fin n) ℂ), Y.PosDef → (krausMap K Y).PosDef →
      (krausMap K (matPerspective X Y) -
        matPerspective (krausMap K X) (krausMap K Y)).PosSemidef := by
    intro X Y hY hΦY
    have hblk := block_diag_kraus_psd K Y X Xᴴ (matPerspective X Y)
      (perspective_schur_block_psd X Y hY)
    rw [← krausMap_conjTranspose] at hblk
    let _ : Invertible (krausMap K Y) := hΦY.isUnit.invertible
    have hschur := (Matrix.PosDef.fromBlocks₁₁ (krausMap K X)
      (krausMap K (matPerspective X Y)) hΦY).mp hblk
    have hinv : ⅟ (krausMap K Y) = (krausMap K Y)⁻¹ := invOf_eq_nonsing_inv _
    simpa only [matPerspective, hinv] using hschur
  refine ⟨hpersp_mono, ?_, ?_, ?_⟩
  · -- Part 2: Kubo-Ando harmonic mean monotonicity Φ(A : B) ⪯ Φ(A) : Φ(B)
    intro A B hA hB hΦA hΦB
    have hAB : (A + B).PosDef := posDef_add_posDef hA hB
    have hΦAB : (krausMap K (A + B)).PosDef := by
      rw [krausMap_add]; exact posDef_add_posDef hΦA hΦB
    have hp := hpersp_mono A (A + B) hAB hΦAB
    have hid1 := harmonic_mean_identity hA hB
    have hid2 := harmonic_mean_identity hΦA hΦB
    have heq :
        matHarmonicMean (krausMap K A) (krausMap K B) - krausMap K (matHarmonicMean A B) =
        krausMap K (matPerspective A (A + B)) -
          matPerspective (krausMap K A) (krausMap K (A + B)) := by
      rw [hid1, hid2, krausMap_sub, krausMap_add]
      dsimp only [matPerspective]
      rw [hA.1.eq, hΦA.1.eq]
      abel
    rw [heq]
    exact hp
  · -- Part 3: Unital Kadison-Choi inequalities
    intro hUnital
    refine ⟨?_, ?_⟩
    · intro Y hY hΦY
      have hp := hpersp_mono 1 Y hY hΦY
      simpa only [matPerspective, hUnital, Matrix.conjTranspose_one, Matrix.one_mul,
        Matrix.mul_one] using hp
    · intro H hH
      have hI : (1 : Matrix (Fin n) (Fin n) ℂ).PosDef := Matrix.PosDef.one
      have hΦI : (krausMap K 1).PosDef := by rw [hUnital]; exact Matrix.PosDef.one
      have hp := hpersp_mono H 1 hI hΦI
      have hΦH_herm : (krausMap K H)ᴴ = krausMap K H := by
        rw [krausMap_conjTranspose, hH.eq]
      simpa only [matPerspective, hUnital, inv_one, Matrix.mul_one, hH.eq, hΦH_herm] using hp
  · -- Part 4: CPTP Quantum χ²-divergence Data Processing Inequality
    intro hTP ρ σ hρ hσ hΦσ
    have hp := hpersp_mono ρ σ hσ hΦσ
    have htr_nn : 0 ≤ (krausMap K (matPerspective ρ σ) -
        matPerspective (krausMap K ρ) (krausMap K σ)).trace.re :=
      posSemidef_trace_re_nonneg hp
    have hΦρ_herm : (krausMap K ρ)ᴴ = krausMap K ρ := by
      rw [krausMap_conjTranspose, hρ.eq]
    rw [Matrix.trace_sub, Complex.sub_re, krausMap_trace_preserving K hTP] at htr_nn
    dsimp only [matPerspective] at htr_nn
    rw [hρ.eq, hΦρ_herm] at htr_nn
    linarith

/-! ============================================================================
    SECTION 2: INFINITE-DIMENSIONAL ABSTRACT C*-ALGEBRA GNS QUOTIENT
               QUOTIENT `A ⧸ N_φ`, `*-REPRESENTATION` `π_φ`, & BOUNDEDNESS
    ============================================================================ -/

/-- Unital positive linear functional (state) on an arbitrary complex `*-algebra` `A`
    (zero finite-dimensionality assumption). -/
structure CStarState (A : Type*) [Ring A] [StarRing A] [Algebra ℂ A] where
  toLinearMap : A →ₗ[ℂ] ℂ
  map_one : toLinearMap 1 = 1
  pos_re : ∀ a : A, 0 ≤ (toLinearMap (star a * a)).re
  pos_im : ∀ a : A, (toLinearMap (star a * a)).im = 0

private instance {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] :
    CoeFun (CStarState A) (fun _ => A → ℂ) :=
  ⟨fun φ => φ.toLinearMap⟩

private lemma cstar_state_herm_cs {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) :
    (∀ a b : A, φ (star b * a) = star (φ (star a * b))) ∧
    (∀ a b : A, Complex.normSq (φ (star a * b)) ≤
      (φ (star a * a)).re * (φ (star b * b)).re) := by
  have hlin_add : ∀ x y : A, φ (x + y) = φ x + φ y := fun x y => φ.toLinearMap.map_add x y
  have hlin_smul : ∀ (c : ℂ) (x : A), φ (c • x) = c * φ x := fun c x => φ.toLinearMap.map_smul c x
  have hherm : ∀ a b : A, φ (star b * a) = star (φ (star a * b)) := by
    intro a b
    have h1 : (φ (star (a + b) * (a + b))).im = 0 := φ.pos_im (a + b)
    have h2 : (φ (star (a + Complex.I • b) * (a + Complex.I • b))).im = 0 :=
      φ.pos_im (a + Complex.I • b)
    have hexp1 : star (a + b) * (a + b) =
        star a * a + star a * b + star b * a + star b * b := by
      rw [star_add, add_mul, mul_add, mul_add]; abel
    have hexp2 : star (a + Complex.I • b) * (a + Complex.I • b) =
        star a * a + Complex.I • (star a * b) + (-Complex.I) • (star b * a) + star b * b := by
      rw [star_add, star_smul, Complex.star_def, Complex.conj_I, add_mul, mul_add, mul_add,
        mul_smul_comm, smul_mul_assoc, smul_mul_assoc, mul_smul_comm, smul_smul]
      have hI : (-Complex.I) * Complex.I = 1 := by rw [neg_mul, Complex.I_mul_I, neg_neg]
      rw [hI, one_smul]; abel
    rw [hexp1, hlin_add, hlin_add, hlin_add] at h1
    rw [hexp2, hlin_add, hlin_add, hlin_add, hlin_smul, hlin_smul] at h2
    simp only [Complex.add_im, φ.pos_im a, φ.pos_im b, zero_add, add_zero,
      Complex.mul_im, Complex.I_re, Complex.I_im, Complex.neg_re, Complex.neg_im,
      zero_mul, one_mul, neg_zero, neg_one_mul] at h1 h2
    apply Complex.ext
    · simp only [Complex.star_def, Complex.conj_re]; linarith
    · simp only [Complex.star_def, Complex.conj_im]; linarith
  refine ⟨hherm, ?_⟩
  intro a b
  set u : ℂ := φ (star a * b)
  set aa : ℝ := (φ (star a * a)).re
  set bb : ℝ := (φ (star b * b)).re
  have haa : 0 ≤ aa := φ.pos_re a
  have hbb : 0 ≤ bb := φ.pos_re b
  have hquad : ∀ t : ℝ, 0 ≤ t ^ 2 * Complex.normSq u * aa + 2 * t * Complex.normSq u + bb := by
    intro t
    let x : A := ((t : ℂ) * u) • a + b
    have hpos : 0 ≤ (φ (star x * x)).re := φ.pos_re x
    have hexp : star x * x =
        (star ((t : ℂ) * u) * ((t : ℂ) * u)) • (star a * a) +
        star ((t : ℂ) * u) • (star a * b) +
        ((t : ℂ) * u) • (star b * a) +
        star b * b := by
      dsimp only [x]
      rw [star_add, star_smul, add_mul, mul_add, mul_add,
        smul_mul_assoc, mul_smul_comm, smul_smul, smul_mul_assoc, mul_smul_comm]
      abel
    rw [hexp, hlin_add, hlin_add, hlin_add, hlin_smul, hlin_smul, hlin_smul, hherm a b] at hpos
    have hre1 : (star ((t : ℂ) * u) * ((t : ℂ) * u) * φ (star a * a)).re =
        t ^ 2 * Complex.normSq u * aa := by
      have hns : star ((t : ℂ) * u) * ((t : ℂ) * u) = ((t ^ 2 * Complex.normSq u : ℝ) : ℂ) := by
        rw [star_mul, Complex.star_def, Complex.conj_ofReal]
        have h1 : (starRingEnd ℂ u) * u = ((Complex.normSq u : ℝ) : ℂ) := by
          rw [mul_comm, Complex.mul_conj]
        push_cast
        calc (starRingEnd ℂ u) * (t : ℂ) * ((t : ℂ) * u)
            = (t : ℂ) ^ 2 * ((starRingEnd ℂ u) * u) := by ring
          _ = (t : ℂ) ^ 2 * ((Complex.normSq u : ℝ) : ℂ) := by rw [h1]
      rw [hns, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
    have hre2 : (star ((t : ℂ) * u) * u).re = t * Complex.normSq u := by
      have h1 : star ((t : ℂ) * u) * u = ((t * Complex.normSq u : ℝ) : ℂ) := by
        rw [star_mul, Complex.star_def, Complex.conj_ofReal]
        have h2 : (starRingEnd ℂ u) * u = ((Complex.normSq u : ℝ) : ℂ) := by
          rw [mul_comm, Complex.mul_conj]
        push_cast
        calc (starRingEnd ℂ u) * (t : ℂ) * u
            = (t : ℂ) * ((starRingEnd ℂ u) * u) := by ring
          _ = (t : ℂ) * ((Complex.normSq u : ℝ) : ℂ) := by rw [h2]
      rw [h1, Complex.ofReal_re]
    have hre3 : (((t : ℂ) * u) * star u).re = t * Complex.normSq u := by
      have h1 : ((t : ℂ) * u) * star u = ((t * Complex.normSq u : ℝ) : ℂ) := by
        rw [Complex.star_def, mul_assoc, Complex.mul_conj]; push_cast; rfl
      rw [h1, Complex.ofReal_re]
    simp only [Complex.add_re] at hpos
    change 0 ≤ (star ((t : ℂ) * u) * ((t : ℂ) * u) * φ (star a * a)).re +
        (star ((t : ℂ) * u) * u).re + (((t : ℂ) * u) * star u).re + bb at hpos
    linarith [hre1, hre2, hre3]
  by_cases hu : Complex.normSq u = 0
  · rw [hu]; exact mul_nonneg haa hbb
  · have hu_pos : 0 < Complex.normSq u := lt_of_le_of_ne (Complex.normSq_nonneg u) (Ne.symm hu)
    by_cases haa0 : aa = 0
    · have hq := hquad (-(bb + 1) / (2 * Complex.normSq u))
      rw [haa0] at hq
      have hne : 2 * Complex.normSq u ≠ 0 := by linarith
      have hsimp : 2 * (-(bb + 1) / (2 * Complex.normSq u)) * Complex.normSq u = -(bb + 1) := by
        field_simp [hne]
      linarith
    · have haa_pos : 0 < aa := lt_of_le_of_ne haa (Ne.symm haa0)
      have hq := hquad (-1 / aa)
      have hne : aa ≠ 0 := ne_of_gt haa_pos
      have hsimp : (-1 / aa) ^ 2 * Complex.normSq u * aa + 2 * (-1 / aa) * Complex.normSq u =
          -Complex.normSq u / aa := by field_simp [hne]; ring
      rw [hsimp] at hq
      have hmul : 0 ≤ aa * (-Complex.normSq u / aa + bb) := mul_nonneg haa hq
      have hsimp2 : aa * (-Complex.normSq u / aa + bb) = aa * bb - Complex.normSq u := by
        field_simp [hne]; ring
      linarith

private lemma cstar_null_left_ideal {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A]
    [StarModule ℂ A] (φ : CStarState A) {a : A} (ha : φ (star a * a) = 0) (b : A) :
    φ (star b * a) = 0 ∧ φ (star a * b) = 0 ∧ φ (star (b * a) * (b * a)) = 0 := by
  have ⟨hherm, hcs⟩ := cstar_state_herm_cs φ
  have ha_re : (φ (star a * a)).re = 0 := by rw [ha]; rfl
  have hba : φ (star b * a) = 0 := by
    have hle := hcs b a
    rw [ha_re, mul_zero] at hle
    exact Complex.normSq_eq_zero.mp (le_antisymm hle (Complex.normSq_nonneg _))
  have hab : φ (star a * b) = 0 := by
    rw [hherm b a, hba, star_zero]
  have hmul : φ (star (b * a) * (b * a)) = 0 := by
    have heq : star (b * a) * (b * a) = star (star b * b * a) * a := by
      simp only [star_mul, star_star, mul_assoc]
    rw [heq]
    have hle := hcs (star b * b * a) a
    rw [ha_re, mul_zero] at hle
    exact Complex.normSq_eq_zero.mp (le_antisymm hle (Complex.normSq_nonneg _))
  exact ⟨hba, hab, hmul⟩

/-- The GNS Gel'fand left ideal `N_φ = {a ∈ A | φ(a* a) = 0}` as a genuine `ℂ`-submodule of `A`. -/
def gnsLeftIdeal {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) : Submodule ℂ A where
  carrier := {a : A | φ (star a * a) = 0}
  zero_mem' := by simp [φ.toLinearMap.map_zero]
  add_mem' := by
    intro a b ha hb
    change φ (star (a + b) * (a + b)) = 0
    have hexp : star (a + b) * (a + b) = star a * a + star a * b + star b * a + star b * b := by
      rw [star_add, add_mul, mul_add, mul_add]; abel
    rw [hexp, φ.toLinearMap.map_add, φ.toLinearMap.map_add, φ.toLinearMap.map_add, ha, hb,
      (cstar_null_left_ideal φ ha b).2.1, (cstar_null_left_ideal φ ha b).1]
    simp
  smul_mem' := by
    intro c a ha
    change φ (star (c • a) * (c • a)) = 0
    rw [star_smul, smul_mul_assoc, mul_smul_comm, smul_smul, φ.toLinearMap.map_smul, ha, smul_zero]

/-- The GNS quotient pre-Hilbert vector space `A ⧸ N_φ`. -/
abbrev GNSQuot (A : Type*) [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) :=
  A ⧸ gnsLeftIdeal φ

/-- The cyclic GNS vacuum vector `Ω_φ = [1] ∈ A ⧸ N_φ`. -/
def gnsCyclic {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) : GNSQuot A φ :=
  Submodule.Quotient.mk 1

/-- Well-defined lifted GNS inner product `⟨[a], [b]⟩_φ = φ(a* b)` on the quotient `A ⧸ N_φ`. -/
def gnsInner {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) : GNSQuot A φ → GNSQuot A φ → ℂ :=
  Quotient.lift₂ (fun a b : A => φ (star a * b)) (by
    intro a₁ b₁ a₂ b₂ ha hb
    have ha_mem : a₁ - a₂ ∈ gnsLeftIdeal φ := (Submodule.quotientRel_def (gnsLeftIdeal φ)).mp ha
    have hb_mem : b₁ - b₂ ∈ gnsLeftIdeal φ := (Submodule.quotientRel_def (gnsLeftIdeal φ)).mp hb
    have hdiff : star a₁ * b₁ - star a₂ * b₂ =
        star (a₁ - a₂) * b₁ + star a₂ * (b₁ - b₂) := by
      rw [star_sub, sub_mul, mul_sub]; abel
    have hzero : φ (star a₁ * b₁) - φ (star a₂ * b₂) = 0 := by
      rw [← φ.toLinearMap.map_sub, hdiff, φ.toLinearMap.map_add,
        (cstar_null_left_ideal φ ha_mem b₁).2.1, (cstar_null_left_ideal φ hb_mem a₂).1, add_zero]
    exact sub_eq_zero.mp hzero)

/-- Well-defined GNS left-multiplication `*-representation` `π_φ(a) [b] = [a * b]` on `A ⧸ N_φ`. -/
def gnsRep {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) (a : A) : GNSQuot A φ →ₗ[ℂ] GNSQuot A φ :=
  Submodule.liftQ (gnsLeftIdeal φ)
    ((Submodule.mkQ (gnsLeftIdeal φ)).comp (LinearMap.mulLeft ℂ a)) (by
      intro b hb
      rw [LinearMap.mem_ker, LinearMap.comp_apply, LinearMap.mulLeft_apply,
        Submodule.mkQ_apply, Submodule.Quotient.mk_eq_zero]
      exact (cstar_null_left_ideal φ hb a).2.2)

/-- Infinite-Dimensional Abstract C*-Algebra GNS Quotient and
    `*-Representation` Functor):
    For EVERY complex unital `*-algebra` `A` (no finite-dimensionality!) and EVERY `CStarState A`:
    1. `gnsInner φ` is conjugate-symmetric, `ℂ`-linear in its 2nd argument, nonnegative, and
       **strictly positive-definite** on `A ⧸ N_φ` (`gnsInner φ x x = 0 ↔ x = 0`).
    2. `gnsRep φ` is a unital `*-representation`: `π_φ(1) = id`, `π_φ(a * b) = π_φ(a) ∘ₗ π_φ(b)`,
       `π_φ(a + b) = π_φ(a) + π_φ(b)`, `π_φ(c • a) = c • π_φ(a)`, and
       `gnsInner φ (π_φ a x) y = gnsInner φ x (π_φ (star a) y)`.
    3. Cyclic state reproduction: `gnsInner φ (gnsCyclic φ) (π_φ a (gnsCyclic φ)) = φ a`. -/
theorem cstar_gns_quotient_prehilbert_and_star_representation
    {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) :
    (∀ x y : GNSQuot A φ, gnsInner φ y x = star (gnsInner φ x y)) ∧
    (∀ (x y₁ y₂ : GNSQuot A φ) (c : ℂ),
      gnsInner φ x (y₁ + c • y₂) = gnsInner φ x y₁ + c * gnsInner φ x y₂) ∧
    (∀ x : GNSQuot A φ,
      0 ≤ (gnsInner φ x x).re ∧ (gnsInner φ x x).im = 0 ∧ (gnsInner φ x x = 0 ↔ x = 0)) ∧
    (gnsRep φ 1 = LinearMap.id ∧
      (∀ a b : A, gnsRep φ (a * b) = (gnsRep φ a).comp (gnsRep φ b)) ∧
      (∀ a b : A, gnsRep φ (a + b) = gnsRep φ a + gnsRep φ b) ∧
      (∀ (c : ℂ) (a : A), gnsRep φ (c • a) = c • gnsRep φ a) ∧
      (∀ (a : A) (x y : GNSQuot A φ),
        gnsInner φ (gnsRep φ a x) y = gnsInner φ x (gnsRep φ (star a) y))) ∧
    (∀ a : A, gnsInner φ (gnsCyclic φ) (gnsRep φ a (gnsCyclic φ)) = φ a) := by
  have ⟨hherm, _⟩ := cstar_state_herm_cs φ
  have hrep_mk : ∀ a b : A, gnsRep φ a (Submodule.Quotient.mk b) = Submodule.Quotient.mk (a * b) := by
    intro a b; rfl
  refine ⟨?_, ?_, ?_, ⟨?_, ?_, ?_, ?_, ?_⟩, ?_⟩
  · intro x y
    refine Quotient.inductionOn₂' x y fun a b => hherm a b
  · intro x y₁ y₂ c
    refine Quotient.inductionOn₃' x y₁ y₂ fun a b₁ b₂ => ?_
    change φ (star a * (b₁ + c • b₂)) = φ (star a * b₁) + c * φ (star a * b₂)
    rw [mul_add, mul_smul_comm, φ.toLinearMap.map_add, φ.toLinearMap.map_smul, smul_eq_mul]
  · intro x
    refine Quotient.inductionOn' x fun a => ?_
    refine ⟨φ.pos_re a, φ.pos_im a, ?_⟩
    change φ (star a * a) = 0 ↔ Submodule.Quotient.mk (p := gnsLeftIdeal φ) a = 0
    rw [Submodule.Quotient.mk_eq_zero]
    rfl
  · apply LinearMap.ext; intro x
    refine Quotient.inductionOn' x fun b => ?_
    change Submodule.Quotient.mk (p := gnsLeftIdeal φ) (1 * b) = Submodule.Quotient.mk b
    rw [one_mul]
  · intro a b; apply LinearMap.ext; intro x
    refine Quotient.inductionOn' x fun d => ?_
    change Submodule.Quotient.mk (p := gnsLeftIdeal φ) ((a * b) * d) =
      Submodule.Quotient.mk (a * (b * d))
    rw [mul_assoc]
  · intro a b; apply LinearMap.ext; intro x
    refine Quotient.inductionOn' x fun d => ?_
    change Submodule.Quotient.mk (p := gnsLeftIdeal φ) ((a + b) * d) =
      Submodule.Quotient.mk (a * d) + Submodule.Quotient.mk (b * d)
    rw [add_mul, Submodule.Quotient.mk_add]
  · intro c a; apply LinearMap.ext; intro x
    refine Quotient.inductionOn' x fun d => ?_
    change Submodule.Quotient.mk (p := gnsLeftIdeal φ) ((c • a) * d) =
      c • Submodule.Quotient.mk (a * d)
    rw [smul_mul_assoc, Submodule.Quotient.mk_smul]
  · intro a x y
    refine Quotient.inductionOn₂' x y fun b d => ?_
    change φ (star (a * b) * d) = φ (star b * (star a * d))
    rw [star_mul, mul_assoc]
  · intro a
    change φ (star (1 : A) * (a * 1)) = φ a
    rw [star_one, one_mul, mul_one]

/-- Ford's recursive quadratic iteration `x_0 = 0`, `x_{n+1} = (1/2) • (u + x_n * x_n)` in an
    arbitrary Banach `*-algebra`, converging geometrically to a self-adjoint root `1 - s` of
    `s² = 1 - u` whenever `u* = u` and `‖u‖ < 1`. -/
noncomputable def fordSeq {A : Type*} [Ring A] [Algebra ℂ A] (u : A) : ℕ → A
  | 0 => 0
  | n + 1 => ((2⁻¹ : ℝ) : ℂ) • (u + fordSeq u n * fordSeq u n)

private lemma banach_cstar_selfadjoint_sqrt {A : Type*}
    [NormedRing A] [StarRing A] [CStarRing A] [CompleteSpace A]
    [NormedAlgebra ℂ A] [StarModule ℂ A]
    (u : A) (hu_sa : star u = u) (hu_lt : ‖u‖ < 1) :
    ∃ s : A, star s = s ∧ s * s = 1 - u := by
  have hu_nn : 0 ≤ ‖u‖ := norm_nonneg u
  set r : ℝ := 1 - Real.sqrt (1 - ‖u‖)
  have h1mu_pos : 0 < 1 - ‖u‖ := by linarith
  have hsq_pos : 0 < Real.sqrt (1 - ‖u‖) := Real.sqrt_pos.mpr h1mu_pos
  have hsq_le1 : Real.sqrt (1 - ‖u‖) ≤ 1 := by
    have : 1 - ‖u‖ ≤ 1 ^ 2 := by linarith
    exact Real.sqrt_le_iff.mpr ⟨by norm_num, this⟩
  have hr_nn : 0 ≤ r := by dsimp [r]; linarith
  have hr_lt1 : r < 1 := by dsimp [r]; linarith
  have hr_eq : (2 : ℝ)⁻¹ * (‖u‖ + r ^ 2) = r := by
    have hsq : Real.sqrt (1 - ‖u‖) ^ 2 = 1 - ‖u‖ := Real.sq_sqrt (le_of_lt h1mu_pos)
    dsimp [r]; nlinarith [hsq]
  -- 1. Self-adjointness of fordSeq u n
  have hsa : ∀ n : ℕ, star (fordSeq u n) = fordSeq u n := by
    intro n
    induction n with
    | zero => simp [fordSeq]
    | succ k ih =>
        simp only [fordSeq, star_smul, star_add, star_mul, hu_sa, ih,
          Complex.star_def, Complex.conj_ofReal]
  -- 2. Commutativity of fordSeq u n with u and with fordSeq u m
  have hcomm_u : ∀ n : ℕ, fordSeq u n * u = u * fordSeq u n := by
    intro n
    induction n with
    | zero => simp [fordSeq]
    | succ k ih =>
        simp only [fordSeq, smul_mul_assoc, mul_smul_comm, add_mul, mul_add]
        congr 1; congr 1
        calc fordSeq u k * fordSeq u k * u
            = fordSeq u k * (fordSeq u k * u) := by rw [mul_assoc]
          _ = fordSeq u k * (u * fordSeq u k) := by rw [ih]
          _ = (fordSeq u k * u) * fordSeq u k := by rw [mul_assoc]
          _ = (u * fordSeq u k) * fordSeq u k := by rw [ih]
          _ = u * (fordSeq u k * fordSeq u k) := by rw [mul_assoc]
  have hcomm : ∀ n m : ℕ, fordSeq u n * fordSeq u m = fordSeq u m * fordSeq u n := by
    intro n
    induction n with
    | zero => intro m; simp [fordSeq]
    | succ k ih =>
        intro m
        simp only [fordSeq, smul_mul_assoc, mul_smul_comm, add_mul, mul_add]
        congr 1
        rw [← hcomm_u m]
        congr 1
        calc fordSeq u k * fordSeq u k * fordSeq u m
            = fordSeq u k * (fordSeq u k * fordSeq u m) := by rw [mul_assoc]
          _ = fordSeq u k * (fordSeq u m * fordSeq u k) := by rw [ih m]
          _ = (fordSeq u k * fordSeq u m) * fordSeq u k := by rw [mul_assoc]
          _ = (fordSeq u m * fordSeq u k) * fordSeq u k := by rw [ih m]
          _ = fordSeq u m * (fordSeq u k * fordSeq u k) := by rw [mul_assoc]
  -- 3. Uniform norm bound ‖fordSeq u n‖ ≤ r < 1
  have hnorm_half : ‖((2⁻¹ : ℝ) : ℂ)‖ = (2 : ℝ)⁻¹ := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by norm_num)]
  have hbound : ∀ n : ℕ, ‖fordSeq u n‖ ≤ r := by
    intro n
    induction n with
    | zero => simp [fordSeq, hr_nn]
    | succ k ih =>
        dsimp only [fordSeq]
        calc ‖((2⁻¹ : ℝ) : ℂ) • (u + fordSeq u k * fordSeq u k)‖
            = ‖((2⁻¹ : ℝ) : ℂ)‖ * ‖u + fordSeq u k * fordSeq u k‖ := norm_smul _ _
          _ ≤ (2 : ℝ)⁻¹ * (‖u‖ + ‖fordSeq u k * fordSeq u k‖) := by
              rw [hnorm_half]
              exact mul_le_mul_of_nonneg_left (norm_add_le _ _) (by norm_num)
          _ ≤ (2 : ℝ)⁻¹ * (‖u‖ + ‖fordSeq u k‖ * ‖fordSeq u k‖) := by
              gcongr; exact norm_mul_le _ _
          _ ≤ (2 : ℝ)⁻¹ * (‖u‖ + r ^ 2) := by
              have hsq : ‖fordSeq u k‖ * ‖fordSeq u k‖ ≤ r ^ 2 := by
                rw [sq]; exact mul_le_mul ih ih (norm_nonneg _) hr_nn
              linarith
          _ = r := hr_eq
  -- 4. Geometric Cauchy contraction ‖x_{n+1} - x_n‖ ≤ r^n * ‖x_1‖
  have hstep : ∀ n : ℕ, ‖fordSeq u (n + 1) - fordSeq u n‖ ≤ r ^ n * ‖fordSeq u 1‖ := by
    intro n
    induction n with
    | zero => simp [fordSeq]
    | succ k ih =>
        have hdiff : fordSeq u (k + 2) - fordSeq u (k + 1) =
            ((2⁻¹ : ℝ) : ℂ) • ((fordSeq u (k + 1) + fordSeq u k) *
              (fordSeq u (k + 1) - fordSeq u k)) := by
          set x₁ := fordSeq u (k + 1)
          set x₀ := fordSeq u k
          have hc : x₁ * x₀ = x₀ * x₁ := hcomm (k + 1) k
          calc fordSeq u (k + 2) - fordSeq u (k + 1)
              = ((2⁻¹ : ℝ) : ℂ) • (u + x₁ * x₁) - ((2⁻¹ : ℝ) : ℂ) • (u + x₀ * x₀) := rfl
            _ = ((2⁻¹ : ℝ) : ℂ) • ((u + x₁ * x₁) - (u + x₀ * x₀)) := (smul_sub _ _ _).symm
            _ = ((2⁻¹ : ℝ) : ℂ) • ((x₁ + x₀) * (x₁ - x₀)) := by
                  congr 1; rw [add_mul, mul_sub, mul_sub, hc]; abel
        rw [hdiff, norm_smul, hnorm_half]
        calc (2 : ℝ)⁻¹ * ‖(fordSeq u (k + 1) + fordSeq u k) * (fordSeq u (k + 1) - fordSeq u k)‖
            ≤ (2 : ℝ)⁻¹ * (‖fordSeq u (k + 1) + fordSeq u k‖ *
                ‖fordSeq u (k + 1) - fordSeq u k‖) := by
              gcongr; exact norm_mul_le _ _
          _ ≤ (2 : ℝ)⁻¹ * ((‖fordSeq u (k + 1)‖ + ‖fordSeq u k‖) *
                ‖fordSeq u (k + 1) - fordSeq u k‖) := by
              gcongr; exact norm_add_le _ _
          _ ≤ (2 : ℝ)⁻¹ * ((r + r) * (r ^ k * ‖fordSeq u 1‖)) := by
              have hsum : ‖fordSeq u (k + 1)‖ + ‖fordSeq u k‖ ≤ r + r :=
                add_le_add (hbound (k + 1)) (hbound k)
              have hmul := mul_le_mul hsum ih (norm_nonneg _) (by linarith)
              linarith
          _ = r ^ (k + 1) * ‖fordSeq u 1‖ := by rw [pow_succ]; ring
  have hcauchy : CauchySeq (fordSeq u) := by
    refine cauchySeq_of_le_geometric r ‖fordSeq u 1‖ hr_lt1 fun n => ?_
    rw [dist_eq_norm, norm_sub_rev, mul_comm]
    exact hstep n
  -- 5. Banach convergence & limit identities
  rcases cauchySeq_tendsto_of_complete hcauchy with ⟨x, hx⟩
  have hstar_cont : Continuous (star : A → A) := by
    refine continuous_iff_continuousAt.mpr fun a => Metric.continuousAt_iff.mpr fun ε hε => ⟨ε, hε, ?_⟩
    intro b hba
    rw [dist_eq_norm, ← star_sub, norm_star]
    simpa only [dist_eq_norm] using hba
  have hx_sa : star x = x := by
    have h1 : Filter.Tendsto (fun n => star (fordSeq u n)) Filter.atTop (nhds (star x)) :=
      (hstar_cont.tendsto x).comp hx
    have h2 : (fun n => star (fordSeq u n)) = fordSeq u := funext hsa
    rw [h2] at h1
    exact tendsto_nhds_unique h1 hx
  have hx_eq : x = ((2⁻¹ : ℝ) : ℂ) • (u + x * x) := by
    have hshift : Filter.Tendsto (fun n => fordSeq u (n + 1)) Filter.atTop (nhds x) :=
      hx.comp (Filter.tendsto_add_atTop_nat 1)
    have hrhs : Filter.Tendsto
        (fun n => ((2⁻¹ : ℝ) : ℂ) • (u + fordSeq u n * fordSeq u n))
        Filter.atTop (nhds (((2⁻¹ : ℝ) : ℂ) • (u + x * x))) :=
      (tendsto_const_nhds.add (hx.mul hx)).const_smul _
    exact tendsto_nhds_unique hshift hrhs
  refine ⟨1 - x, ?_, ?_⟩
  · rw [star_sub, star_one, hx_sa]
  · have h2x : (2 : ℂ) • x = u + x * x := by
      calc (2 : ℂ) • x = (2 : ℂ) • (((2⁻¹ : ℝ) : ℂ) • (u + x * x)) := by rw [← hx_eq]
        _ = ((2 : ℂ) * ((2⁻¹ : ℝ) : ℂ)) • (u + x * x) := by rw [smul_smul]
        _ = (1 : ℂ) • (u + x * x) := by
            congr 1; push_cast; norm_num
        _ = u + x * x := one_smul _ _
    have h2x_add : x + x = u + x * x := by
      have h2 : (2 : ℂ) • x = x + x := by rw [two_smul]
      rw [← h2, h2x]
    calc (1 - x) * (1 - x) = 1 - (x + x) + x * x := by rw [sub_mul, mul_sub, mul_sub]; simp; abel
      _ = 1 - (u + x * x) + x * x := by rw [h2x_add]
      _ = 1 - u := by abel

/-- Infinite-Dimensional Banach C*-Algebra GNS
    Representation Boundedness):
    For EVERY (generally infinite-dimensional!) unital Banach `C*-algebra` `A`, EVERY
    `CStarState A` `φ`, EVERY element `a : A`, and EVERY quotient vector `x : GNSQuot A φ`:
      `‖π_φ(a) x‖_φ² ≤ ‖a‖² * ‖x‖_φ²`. -/
theorem cstar_gns_representation_bounded
    {A : Type*} [NormedRing A] [StarRing A] [CStarRing A] [CompleteSpace A]
    [NormedAlgebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) (a : A) (x : GNSQuot A φ) :
    (gnsInner φ (gnsRep φ a x) (gnsRep φ a x)).re ≤ ‖a‖ ^ 2 * (gnsInner φ x x).re := by
  refine Quotient.inductionOn' x fun b => ?_
  change (φ (star (a * b) * (a * b))).re ≤ ‖a‖ ^ 2 * (φ (star b * b)).re
  have hbb_nn : 0 ≤ (φ (star b * b)).re := φ.pos_re b
  -- Prove for every r > ‖a‖² that Re φ((ab)*(ab)) ≤ r * Re φ(b*b), then take r ↓ ‖a‖²!
  have hgt : ∀ r : ℝ, ‖a‖ ^ 2 < r →
      (φ (star (a * b) * (a * b))).re ≤ r * (φ (star b * b)).re := by
    intro r hr
    have hr_pos : 0 < r := lt_of_le_of_lt (sq_nonneg ‖a‖) hr
    set u : A := ((r⁻¹ : ℝ) : ℂ) • (star a * a)
    have hu_sa : star u = u := by
      dsimp only [u]
      rw [star_smul, star_mul, star_star, Complex.star_def, Complex.conj_ofReal]
    have hu_lt : ‖u‖ < 1 := by
      dsimp only [u]
      rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hr_pos),
        CStarRing.norm_star_mul_self, ← sq]
      exact (inv_mul_lt_one₀ hr_pos).mpr hr
    rcases banach_cstar_selfadjoint_sqrt u hu_sa hu_lt with ⟨s, hs_sa, hs_sq⟩
    have hpos_sb : 0 ≤ (φ (star (s * b) * (s * b))).re := φ.pos_re (s * b)
    have hsb_eq : star (s * b) * (s * b) =
        star b * b - ((r⁻¹ : ℝ) : ℂ) • (star (a * b) * (a * b)) := by
      calc star (s * b) * (s * b)
          = star b * (star s * s) * b := by simp only [star_mul, mul_assoc]
        _ = star b * (1 - u) * b := by rw [hs_sa, hs_sq]
        _ = star b * b - star b * u * b := by rw [mul_sub, sub_mul, mul_one]
        _ = star b * b - ((r⁻¹ : ℝ) : ℂ) • (star (a * b) * (a * b)) := by
            dsimp only [u]
            rw [mul_smul_comm, smul_mul_assoc]
            congr 1; simp only [star_mul, mul_assoc]
    rw [hsb_eq, φ.toLinearMap.map_sub, φ.toLinearMap.map_smul, smul_eq_mul, Complex.sub_re,
      Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero] at hpos_sb
    have hmul := mul_nonneg (le_of_lt hr_pos) hpos_sb
    have hr_ne : r ≠ 0 := ne_of_gt hr_pos
    have hsimp : r * ((φ (star b * b)).re - r⁻¹ * (φ (star (a * b) * (a * b))).re) =
        r * (φ (star b * b)).re - (φ (star (a * b) * (a * b))).re := by
      field_simp [hr_ne]
    linarith
  refine le_of_forall_pos_le_add fun ε hε => ?_
  by_cases hbb0 : (φ (star b * b)).re = 0
  · have hstep := hgt (‖a‖ ^ 2 + 1) (by linarith)
    rw [hbb0, mul_zero] at hstep ⊢
    linarith
  · have hbb_pos : 0 < (φ (star b * b)).re := lt_of_le_of_ne hbb_nn (Ne.symm hbb0)
    have hstep := hgt (‖a‖ ^ 2 + ε / (φ (star b * b)).re)
      (by linarith [div_pos hε hbb_pos])
    have hne : (φ (star b * b)).re ≠ 0 := ne_of_gt hbb_pos
    have hsimp : (‖a‖ ^ 2 + ε / (φ (star b * b)).re) * (φ (star b * b)).re =
        ‖a‖ ^ 2 * (φ (star b * b)).re + ε := by field_simp [hne]
    linarith

end OSTQD_P12.OperatorPerspectiveCStarGNS
