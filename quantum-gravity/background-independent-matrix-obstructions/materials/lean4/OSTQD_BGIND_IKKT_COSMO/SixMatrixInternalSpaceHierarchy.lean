import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

/-!
# OSTQD_BGIND_IKKT_COSMO.SixMatrixInternalSpaceHierarchy

Machine-checked algebraic, representation-theoretic, and symmetry cores for the ten-dimensional
IKKT six-matrix internal-space hierarchy:

1. **Ten-Dimensional Six-Matrix Embedding Obstructions**:
   Exact dimensional deficits showing that the `10 - 4 = 6` transverse matrices of ten-dimensional
   IKKT strictly exclude unprojected embeddings of `S² × S² × S² ⊂ ℝ⁹`, `ℂP² × S² ⊂ ℝ¹¹`,
   `ℂP³ ⊂ su(4) ≅ ℝ¹⁵`, `SU(3)/U(1)² ⊂ su(3) ≅ ℝ⁸`, and seven-dimensional `G_2` structures.
2. **Exact Vanishing of `SO(5)`-Invariant Three-Forms on `ℝ⁵`**:
   Using explicit diagonal sign-flip matrices in `SO(5)` (proved orthogonal with determinant `+1`),
   any `SO(5)`-invariant 3-tensor `C : Fin 5 → Fin 5 → Fin 5 → ℝ` vanishes identically
   (`∀ i j k, C i j k = 0`), proving `Inv_{SO(5)}(Λ³(5)) = 0` and excluding cubic Myers flux
   stabilization on fuzzy `S⁴_N ⊂ ℝ⁵ ⊂ ℝ⁶`.
3. **Exact `SU(3)` Holomorphic `(3, 0)` Three-Form on `ℂ³ ≅ ℝ⁶`**:
   Explicit construction of `Re(Ω_{3,0})` as a totally antisymmetric nonzero tensor on `Fin 6`
   with squared Frobenius norm `24` and exact `U(1)² ⊂ SU(3)` phase invariance.
4. **Quadratic UV Cancellation Locus and Opposite-Sign Chiral Bifurcation**:
   Exact equivalence `STr(M²) = 6 M² - μ_f² Tr(M_{f,1}²) = 0 ↔ μ_f² = 6 M² / Tr(M_{f,1}²)`,
   yielding two opposite-sign roots `± μ_f^*` with opposite signs of `μ_f μ_bos`.
5. **Exact All-Loop Goldstone Flatness Along Symmetry Orbits**:
   For any `G`-invariant effective potential `V(g(θ) x) = V(x)`, both the first and second
   derivatives along the symmetry orbit vanish identically.
6. **Curved-Valley Radial-Euler Algebraic Core for Exact `μ_R`-Independence**:
   Machine-checked radial-Euler scaling identity showing that along any `r`-independent flat
   direction with `⟨T_0, y_2⟩ = -‖φ‖²`, both `∂_φ² Q_2 = 0` and `∂_φ² Q_3 = 0` identically,
   yielding exact analytical `μ_R`-independence of one-loop `DR̄` CW curvatures via the
   `10D N=1` quartic supertrace identity.
-/

open scoped BigOperators Matrix
open Matrix

namespace OSTQD_BGIND_IKKT_COSMO

/-! ### Part 1: Ten-Dimensional Six-Matrix Embedding Obstructions -/

/-- Exact transverse matrix-count deficit in ten-dimensional IKKT (`10 - 4 = 6`):
    unprojected embeddings of `S²×S²×S²` (9), `ℂP²×S²` (11), `ℂP³ ⊂ su(4)` (15),
    `SU(3)/U(1)² ⊂ su(3)` (8), and `G_2` (7) all exceed the six available internal matrices. -/
theorem tenD_six_matrix_embedding_obstruction :
    let dInt : ℕ := 10 - 4
    dInt = 6 ∧ dInt < 9 ∧ dInt < 11 ∧ dInt < 15 ∧ dInt < 8 ∧ dInt < 7 := by
  decide

/-! ### Part 2: Exact Vanishing of `SO(5)`-Invariant 3-Tensors on `ℝ⁵` -/

/-- Explicit diagonal sign-flip matrix on `ℝ⁵` flipping coordinates `p` and `q`. -/
def so5PairFlip (p q : Fin 5) : Matrix (Fin 5) (Fin 5) ℝ :=
  Matrix.diagonal fun r => if r = p ∨ r = q then (-1 : ℝ) else 1

private lemma so5PairFlip_sign_exists :
    ∀ i j k : Fin 5, ∃ p q : Fin 5, p ≠ q ∧
      (if i = p ∨ i = q then (-1 : ℤ) else 1) *
      (if j = p ∨ j = q then (-1 : ℤ) else 1) *
      (if k = p ∨ k = q then (-1 : ℤ) else 1) = -1 := by
  decide

/-- For any two distinct indices `p ≠ q` in `Fin 5`, `so5PairFlip p q` is an element of `SO(5)`:
    orthogonal (`Rᵀ R = 1`) and unimodular (`det R = 1`). -/
theorem so5PairFlip_mem_SO5 (p q : Fin 5) (hpq : p ≠ q) :
    (so5PairFlip p q)ᵀ * so5PairFlip p q = 1 ∧ Matrix.det (so5PairFlip p q) = 1 := by
  constructor
  · unfold so5PairFlip
    rw [Matrix.diagonal_transpose, Matrix.diagonal_mul_diagonal]
    have h1 : (fun r : Fin 5 => (if r = p ∨ r = q then (-1 : ℝ) else 1) *
        (if r = p ∨ r = q then (-1 : ℝ) else 1)) = fun _ => (1 : ℝ) := by
      funext r
      split_ifs <;> norm_num
    rw [h1, Matrix.diagonal_one]
  · unfold so5PairFlip
    rw [Matrix.det_diagonal]
    have hint : ∀ a b : Fin 5, a ≠ b →
        (∏ r : Fin 5, if r = a ∨ r = b then (-1 : ℤ) else 1) = 1 := by
      decide
    have h := hint p q hpq
    have hcast : ((∏ r : Fin 5, if r = p ∨ r = q then (-1 : ℤ) else 1 : ℤ) : ℝ) = (1 : ℝ) := by
      exact_mod_cast h
    simpa [Int.cast_prod, apply_ite] using hcast

/-- Representation-theoretic vanishing of `SO(5)`-invariant 3-forms on `ℝ⁵`:
    any 3-tensor `C : Fin 5 → Fin 5 → Fin 5 → ℝ` invariant under all orthogonal matrices
    `R ∈ SO(5)` (`Rᵀ R = 1 ∧ det R = 1`) vanishes identically (`∀ i j k, C i j k = 0`).
    In particular, `Inv_{SO(5)}(Λ³(5)) = 0`, ruling out cubic Myers flux on fuzzy `S⁴_N ⊂ ℝ⁵`. -/
theorem so5_invariant_three_tensor_vanishes
    (C : Fin 5 → Fin 5 → Fin 5 → ℝ)
    (hInv : ∀ R : Matrix (Fin 5) (Fin 5) ℝ,
      Rᵀ * R = 1 → Matrix.det R = 1 →
      ∀ i j k : Fin 5,
        ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5, R i a * R j b * R k c * C a b c = C i j k) :
    ∀ i j k : Fin 5, C i j k = 0 := by
  intro i j k
  rcases so5PairFlip_sign_exists i j k with ⟨p, q, hpq, hsignZ⟩
  have hsign :
      (if i = p ∨ i = q then (-1 : ℝ) else 1) *
      (if j = p ∨ j = q then (-1 : ℝ) else 1) *
      (if k = p ∨ k = q then (-1 : ℝ) else 1) = -1 := by
    have hc : (((if i = p ∨ i = q then (-1 : ℤ) else 1) *
               (if j = p ∨ j = q then (-1 : ℤ) else 1) *
               (if k = p ∨ k = q then (-1 : ℤ) else 1) : ℤ) : ℝ) = (-1 : ℝ) := by
      exact_mod_cast hsignZ
    push_cast at hc
    exact hc
  have hSO5 := so5PairFlip_mem_SO5 p q hpq
  have hC := hInv (so5PairFlip p q) hSO5.1 hSO5.2 i j k
  have hdiag :
      ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
        so5PairFlip p q i a * so5PairFlip p q j b * so5PairFlip p q k c * C a b c =
      (if i = p ∨ i = q then (-1 : ℝ) else 1) *
      (if j = p ∨ j = q then (-1 : ℝ) else 1) *
      (if k = p ∨ k = q then (-1 : ℝ) else 1) * C i j k := by
    unfold so5PairFlip
    simp [Matrix.diagonal_apply]
  rw [hdiag, hsign, neg_one_mul] at hC
  linarith

/-! ### Part 3: Explicit `SU(3)` Holomorphic `(3, 0)` Three-Form on `ℂ³ ≅ ℝ⁶` -/

private def su3HolomorphicThreeFormInt (a b c : Fin 6) : ℤ :=
  let evalBasis (u v w : Fin 6) (p q r : Fin 6) : ℤ :=
    if (u, v, w) = (p, q, r) ∨ (u, v, w) = (q, r, p) ∨ (u, v, w) = (r, p, q) then 1
    else if (u, v, w) = (p, r, q) ∨ (u, v, w) = (r, q, p) ∨ (u, v, w) = (q, p, r) then -1
    else 0
  evalBasis a b c 0 2 4 - evalBasis a b c 0 3 5 - evalBasis a b c 1 2 5 - evalBasis a b c 1 3 4

private lemma su3HolomorphicThreeFormInt_props :
    (∀ a b c : Fin 6, su3HolomorphicThreeFormInt b a c = -su3HolomorphicThreeFormInt a b c) ∧
    (∀ a b c : Fin 6, su3HolomorphicThreeFormInt a c b = -su3HolomorphicThreeFormInt a b c) ∧
    (su3HolomorphicThreeFormInt 0 2 4 = 1) ∧
    (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6, (su3HolomorphicThreeFormInt a b c) ^ 2 = 24) := by
  decide

/-- Explicit real part of the `SU(3)` holomorphic `(3, 0)` 3-form on `ℂ³ ≅ ℝ⁶`:
    `Re(Ω_{3,0}) = dx^0 ∧ dx^2 ∧ dx^4 - dx^0 ∧ dx^3 ∧ dx^5 - dx^1 ∧ dx^2 ∧ dx^5 - dx^1 ∧ dx^3 ∧ dx^4`. -/
def su3HolomorphicThreeForm (a b c : Fin 6) : ℝ :=
  (su3HolomorphicThreeFormInt a b c : ℝ)

/-- `su3HolomorphicThreeForm` is totally antisymmetric, strictly nonzero (`C 0 2 4 = 1`),
    and has exact squared Frobenius norm `24`. -/
theorem su3_holomorphic_three_form_properties :
    (∀ a b c : Fin 6, su3HolomorphicThreeForm b a c = -su3HolomorphicThreeForm a b c) ∧
    (∀ a b c : Fin 6, su3HolomorphicThreeForm a c b = -su3HolomorphicThreeForm a b c) ∧
    (su3HolomorphicThreeForm 0 2 4 = 1) ∧
    (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6, (su3HolomorphicThreeForm a b c) ^ 2 = 24) := by
  obtain ⟨h1, h2, h3, h4⟩ := su3HolomorphicThreeFormInt_props
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro a b c; unfold su3HolomorphicThreeForm; exact_mod_cast h1 a b c
  · intro a b c; unfold su3HolomorphicThreeForm; exact_mod_cast h2 a b c
  · unfold su3HolomorphicThreeForm; exact_mod_cast h3
  · unfold su3HolomorphicThreeForm
    have hc : ((∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
        (su3HolomorphicThreeFormInt a b c) ^ 2 : ℤ) : ℝ) = (24 : ℝ) := by
      exact_mod_cast h4
    simpa [Int.cast_sum, Int.cast_pow] using hc

private noncomputable def rot2 (t : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![Real.cos t, -Real.sin t; Real.sin t, Real.cos t]

private def fin6Equiv : Fin 6 ≃ Fin 2 ⊕ (Fin 2 ⊕ Fin 2) where
  toFun
    | 0 => Sum.inl 0
    | 1 => Sum.inl 1
    | 2 => Sum.inr (Sum.inl 0)
    | 3 => Sum.inr (Sum.inl 1)
    | 4 => Sum.inr (Sum.inr 0)
    | 5 => Sum.inr (Sum.inr 1)
  invFun
    | Sum.inl 0 => 0
    | Sum.inl 1 => 1
    | Sum.inr (Sum.inl 0) => 2
    | Sum.inr (Sum.inl 1) => 3
    | Sum.inr (Sum.inr 0) => 4
    | Sum.inr (Sum.inr 1) => 5
  left_inv i := by fin_cases i <;> rfl
  right_inv x := by rcases x with i | (i | i) <;> fin_cases i <;> rfl

private def su3BasisRe : Fin 6 → Fin 3 → ℤ
  | 0, 0 => 1
  | 2, 1 => 1
  | 4, 2 => 1
  | _, _ => 0

private def su3BasisIm : Fin 6 → Fin 3 → ℤ
  | 1, 0 => 1
  | 3, 1 => 1
  | 5, 2 => 1
  | _, _ => 0

private def su3ComplexBasis (a : Fin 6) (m : Fin 3) : ℂ :=
  (su3BasisRe a m : ℂ) + (su3BasisIm a m : ℂ) * Complex.I

private def omega30Complex (a b c : Fin 6) : ℂ :=
  let w := su3ComplexBasis
  w a 0 * (w b 1 * w c 2 - w b 2 * w c 1)
  - w a 1 * (w b 0 * w c 2 - w b 2 * w c 0)
  + w a 2 * (w b 0 * w c 1 - w b 1 * w c 0)

private def gaussTripleRe (a b c : Fin 6) (p q r : Fin 3) : ℤ :=
  let ar := su3BasisRe a p; let ai := su3BasisIm a p
  let br := su3BasisRe b q; let bi := su3BasisIm b q
  let cr := su3BasisRe c r; let ci := su3BasisIm c r
  (ar * br - ai * bi) * cr - (ar * bi + ai * br) * ci

private lemma su3HolomorphicThreeFormInt_eq_gaussRe :
    ∀ a b c : Fin 6,
      su3HolomorphicThreeFormInt a b c =
        gaussTripleRe a b c 0 1 2 - gaussTripleRe a b c 0 2 1
        - gaussTripleRe a b c 1 0 2 + gaussTripleRe a b c 1 2 0
        + gaussTripleRe a b c 2 0 1 - gaussTripleRe a b c 2 1 0 := by
  decide

private lemma su3HolomorphicThreeForm_eq_omega30_re (a b c : Fin 6) :
    su3HolomorphicThreeForm a b c = (omega30Complex a b c).re := by
  have hZ := su3HolomorphicThreeFormInt_eq_gaussRe a b c
  have hR : (su3HolomorphicThreeFormInt a b c : ℝ) =
      ((gaussTripleRe a b c 0 1 2 - gaussTripleRe a b c 0 2 1
        - gaussTripleRe a b c 1 0 2 + gaussTripleRe a b c 1 2 0
        + gaussTripleRe a b c 2 0 1 - gaussTripleRe a b c 2 1 0 : ℤ) : ℝ) := by
    exact_mod_cast hZ
  unfold su3HolomorphicThreeForm
  rw [hR]
  unfold omega30Complex su3ComplexBasis gaussTripleRe
  push_cast
  simp only [Complex.add_re, Complex.sub_re, Complex.mul_re, Complex.add_im, Complex.sub_im,
             Complex.mul_im, Complex.intCast_re, Complex.intCast_im, Complex.I_re, Complex.I_im]
  ring

private noncomputable def u1SqRot (t0 t1 t2 : ℝ) : Matrix (Fin 6) (Fin 6) ℝ :=
  Matrix.of fun i j =>
    match i, j with
    | 0, 0 => Real.cos t0
    | 0, 1 => -Real.sin t0
    | 1, 0 => Real.sin t0
    | 1, 1 => Real.cos t0
    | 2, 2 => Real.cos t1
    | 2, 3 => -Real.sin t1
    | 3, 2 => Real.sin t1
    | 3, 3 => Real.cos t1
    | 4, 4 => Real.cos t2
    | 4, 5 => -Real.sin t2
    | 5, 4 => Real.sin t2
    | 5, 5 => Real.cos t2
    | _, _ => 0

private lemma u1SqRot_eq_reindex (t0 t1 t2 : ℝ) :
    u1SqRot t0 t1 t2 =
      Matrix.reindex fin6Equiv.symm fin6Equiv.symm
        (Matrix.fromBlocks (rot2 t0) 0 0 (Matrix.fromBlocks (rot2 t1) 0 0 (rot2 t2))) := by
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

private lemma u1SqRot_orth (t0 t1 t2 : ℝ) :
    (u1SqRot t0 t1 t2)ᵀ * u1SqRot t0 t1 t2 = 1 := by
  have hrot : ∀ t : ℝ, (rot2 t)ᵀ * rot2 t = 1 := by
    intro t
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [rot2, Matrix.mul_apply, Fin.sum_univ_two]
    · linarith [Real.cos_sq_add_sin_sq t]
    · ring
    · ring
    · linarith [Real.cos_sq_add_sin_sq t]
  have htr : ∀ M : Matrix (Fin 2 ⊕ (Fin 2 ⊕ Fin 2)) (Fin 2 ⊕ (Fin 2 ⊕ Fin 2)) ℝ,
      (Matrix.reindex fin6Equiv.symm fin6Equiv.symm M)ᵀ =
        Matrix.reindex fin6Equiv.symm fin6Equiv.symm Mᵀ := fun _ => by ext i j; rfl
  have hmul : ∀ A B : Matrix (Fin 2 ⊕ (Fin 2 ⊕ Fin 2)) (Fin 2 ⊕ (Fin 2 ⊕ Fin 2)) ℝ,
      Matrix.reindex fin6Equiv.symm fin6Equiv.symm A *
        Matrix.reindex fin6Equiv.symm fin6Equiv.symm B =
      Matrix.reindex fin6Equiv.symm fin6Equiv.symm (A * B) := by
    intro A B; ext i j
    simpa [Matrix.mul_apply, Matrix.reindex_apply] using
      Equiv.sum_comp fin6Equiv (fun x => A (fin6Equiv i) x * B x (fin6Equiv j))
  rw [u1SqRot_eq_reindex, htr, hmul]
  have hblk :
      (Matrix.fromBlocks (rot2 t0) 0 0 (Matrix.fromBlocks (rot2 t1) 0 0 (rot2 t2)))ᵀ *
        Matrix.fromBlocks (rot2 t0) 0 0 (Matrix.fromBlocks (rot2 t1) 0 0 (rot2 t2)) = 1 := by
    simp [Matrix.fromBlocks_transpose, Matrix.fromBlocks_multiply, hrot, Matrix.fromBlocks_one]
  rw [hblk]
  ext i j
  simp [Matrix.one_apply, Matrix.reindex_apply]

private lemma u1SqRot_det (t0 t1 t2 : ℝ) :
    Matrix.det (u1SqRot t0 t1 t2) = 1 := by
  have hrot_det : ∀ t : ℝ, Matrix.det (rot2 t) = 1 := by
    intro t
    simp [rot2, Matrix.det_fin_two]
    linarith [Real.cos_sq_add_sin_sq t]
  rw [u1SqRot_eq_reindex, Matrix.det_reindex_self, Matrix.det_fromBlocks_zero₁₂,
      Matrix.det_fromBlocks_zero₁₂, hrot_det t0, hrot_det t1, hrot_det t2, mul_one, mul_one]

private lemma u1SqRot_action (t0 t1 t2 : ℝ) (i : Fin 6) (m : Fin 3) :
    ∑ a : Fin 6, ((u1SqRot t0 t1 t2) i a : ℂ) * su3ComplexBasis a m =
    Complex.exp (-(Complex.I * ((![t0, t1, t2] m : ℝ) : ℂ))) * su3ComplexBasis i m := by
  have heul : ∀ t : ℝ,
      Complex.exp (-(Complex.I * (t : ℂ))) = (Real.cos t : ℂ) - Complex.I * (Real.sin t : ℂ) := by
    intro t
    have h : -(Complex.I * (t : ℂ)) = ((-t : ℝ) : ℂ) * Complex.I := by push_cast; ring
    rw [h, Complex.exp_mul_I]
    apply Complex.ext <;> simp
  fin_cases i <;> fin_cases m <;>
    simp [u1SqRot, su3ComplexBasis, su3BasisRe, su3BasisIm, Fin.sum_univ_six]
  · rw [heul]; apply Complex.ext <;> simp
  · rw [heul]; apply Complex.ext <;> simp
  · rw [heul]; apply Complex.ext <;> simp
  · rw [heul]; apply Complex.ext <;> simp
  · rw [heul]; apply Complex.ext <;> simp
  · rw [heul]; apply Complex.ext <;> simp

private lemma u1SqRot_trilin (t0 t1 t2 : ℝ) (i j k : Fin 6) (p q r : Fin 3) :
    ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
        ((u1SqRot t0 t1 t2) k c : ℂ) *
        (su3ComplexBasis a p * su3ComplexBasis b q * su3ComplexBasis c r) =
    (∑ a : Fin 6, ((u1SqRot t0 t1 t2) i a : ℂ) * su3ComplexBasis a p) *
    (∑ b : Fin 6, ((u1SqRot t0 t1 t2) j b : ℂ) * su3ComplexBasis b q) *
    (∑ c : Fin 6, ((u1SqRot t0 t1 t2) k c : ℂ) * su3ComplexBasis c r) := by
  let f : Fin 6 → ℂ := fun a => ((u1SqRot t0 t1 t2) i a : ℂ) * su3ComplexBasis a p
  let g : Fin 6 → ℂ := fun b => ((u1SqRot t0 t1 t2) j b : ℂ) * su3ComplexBasis b q
  let h : Fin 6 → ℂ := fun c => ((u1SqRot t0 t1 t2) k c : ℂ) * su3ComplexBasis c r
  change (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
        ((u1SqRot t0 t1 t2) k c : ℂ) *
        (su3ComplexBasis a p * su3ComplexBasis b q * su3ComplexBasis c r)) =
    (∑ a : Fin 6, f a) * (∑ b : Fin 6, g b) * (∑ c : Fin 6, h c)
  have h1 : ∀ a b c : Fin 6,
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
        ((u1SqRot t0 t1 t2) k c : ℂ) *
        (su3ComplexBasis a p * su3ComplexBasis b q * su3ComplexBasis c r) =
      f a * (g b * h c) := by
    intro a b c; dsimp only [f, g, h]; ring
  calc
    ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
        ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
          ((u1SqRot t0 t1 t2) k c : ℂ) *
          (su3ComplexBasis a p * su3ComplexBasis b q * su3ComplexBasis c r)
        = ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6, f a * (g b * h c) := by
            refine Finset.sum_congr rfl fun a _ =>
              Finset.sum_congr rfl fun b _ =>
                Finset.sum_congr rfl fun c _ => h1 a b c
    _ = ∑ a : Fin 6, f a * (∑ b : Fin 6, g b * (∑ c : Fin 6, h c)) := by
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun b _ => ?_
            rw [Finset.mul_sum, Finset.mul_sum]
    _ = ∑ a : Fin 6, f a * ((∑ b : Fin 6, g b) * (∑ c : Fin 6, h c)) := by
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [← Finset.sum_mul]
    _ = (∑ a : Fin 6, f a) * ((∑ b : Fin 6, g b) * (∑ c : Fin 6, h c)) := by
            rw [← Finset.sum_mul]
    _ = (∑ a : Fin 6, f a) * (∑ b : Fin 6, g b) * (∑ c : Fin 6, h c) := by
            rw [mul_assoc]

private lemma u1SqRot_perm (t0 t1 t2 : ℝ) (hSU3 : t0 + t1 + t2 = 0)
    (i j k : Fin 6) (p q r : Fin 3) (hpq : p ≠ q) (hpr : p ≠ r) (hqr : q ≠ r) :
    ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
        ((u1SqRot t0 t1 t2) k c : ℂ) *
        (su3ComplexBasis a p * su3ComplexBasis b q * su3ComplexBasis c r) =
    su3ComplexBasis i p * su3ComplexBasis j q * su3ComplexBasis k r := by
  rw [u1SqRot_trilin, u1SqRot_action, u1SqRot_action, u1SqRot_action]
  have htsum : ![t0, t1, t2] p + ![t0, t1, t2] q + ![t0, t1, t2] r = 0 := by
    fin_cases p <;> fin_cases q <;> fin_cases r <;>
      first | contradiction | (dsimp; linarith)
  have hmul :
      Complex.exp (-(Complex.I * ((![t0, t1, t2] p : ℝ) : ℂ))) *
      Complex.exp (-(Complex.I * ((![t0, t1, t2] q : ℝ) : ℂ))) *
      Complex.exp (-(Complex.I * ((![t0, t1, t2] r : ℝ) : ℂ))) = 1 := by
    rw [← Complex.exp_add, ← Complex.exp_add]
    have hex :
        -(Complex.I * ((![t0, t1, t2] p : ℝ) : ℂ)) +
        -(Complex.I * ((![t0, t1, t2] q : ℝ) : ℂ)) +
        -(Complex.I * ((![t0, t1, t2] r : ℝ) : ℂ)) =
        -(Complex.I * (((![t0, t1, t2] p + ![t0, t1, t2] q + ![t0, t1, t2] r : ℝ) : ℂ))) := by
      push_cast; ring
    rw [hex, htsum]
    simp
  calc
    Complex.exp (-(Complex.I * ((![t0, t1, t2] p : ℝ) : ℂ))) * su3ComplexBasis i p *
      (Complex.exp (-(Complex.I * ((![t0, t1, t2] q : ℝ) : ℂ))) * su3ComplexBasis j q) *
      (Complex.exp (-(Complex.I * ((![t0, t1, t2] r : ℝ) : ℂ))) * su3ComplexBasis k r)
        = (Complex.exp (-(Complex.I * ((![t0, t1, t2] p : ℝ) : ℂ))) *
           Complex.exp (-(Complex.I * ((![t0, t1, t2] q : ℝ) : ℂ))) *
           Complex.exp (-(Complex.I * ((![t0, t1, t2] r : ℝ) : ℂ)))) *
          (su3ComplexBasis i p * su3ComplexBasis j q * su3ComplexBasis k r) := by ring
    _ = su3ComplexBasis i p * su3ComplexBasis j q * su3ComplexBasis k r := by
          rw [hmul, one_mul]

private lemma u1SqRot_preserves_threeForm (t0 t1 t2 : ℝ) (hSU3 : t0 + t1 + t2 = 0)
    (i j k : Fin 6) :
    ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
      (u1SqRot t0 t1 t2) i a * (u1SqRot t0 t1 t2) j b * (u1SqRot t0 t1 t2) k c *
        su3HolomorphicThreeForm a b c =
    su3HolomorphicThreeForm i j k := by
  have hexp_om : ∀ a b c : Fin 6,
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
        ((u1SqRot t0 t1 t2) k c : ℂ) * omega30Complex a b c =
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 0 * su3ComplexBasis b 1 * su3ComplexBasis c 2) -
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 0 * su3ComplexBasis b 2 * su3ComplexBasis c 1) -
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 1 * su3ComplexBasis b 0 * su3ComplexBasis c 2) +
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 1 * su3ComplexBasis b 2 * su3ComplexBasis c 0) +
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 2 * su3ComplexBasis b 0 * su3ComplexBasis c 1) -
      ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 2 * su3ComplexBasis b 1 * su3ComplexBasis c 0) := by
    intro a b c; unfold omega30Complex; ring
  have hC :
      ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
        ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
          ((u1SqRot t0 t1 t2) k c : ℂ) * omega30Complex a b c =
      omega30Complex i j k := by
    have hsplit :
        ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) *
            ((u1SqRot t0 t1 t2) k c : ℂ) * omega30Complex a b c =
        (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 0 * su3ComplexBasis b 1 * su3ComplexBasis c 2)) -
        (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 0 * su3ComplexBasis b 2 * su3ComplexBasis c 1)) -
        (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 1 * su3ComplexBasis b 0 * su3ComplexBasis c 2)) +
        (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 1 * su3ComplexBasis b 2 * su3ComplexBasis c 0)) +
        (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 2 * su3ComplexBasis b 0 * su3ComplexBasis c 1)) -
        (∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
          ((u1SqRot t0 t1 t2) i a : ℂ) * ((u1SqRot t0 t1 t2) j b : ℂ) * ((u1SqRot t0 t1 t2) k c : ℂ) * (su3ComplexBasis a 2 * su3ComplexBasis b 1 * su3ComplexBasis c 0)) := by
      simp only [← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun a _ =>
        Finset.sum_congr rfl fun b _ =>
          Finset.sum_congr rfl fun c _ => hexp_om a b c
    rw [hsplit,
        u1SqRot_perm t0 t1 t2 hSU3 i j k 0 1 2 (by decide) (by decide) (by decide),
        u1SqRot_perm t0 t1 t2 hSU3 i j k 0 2 1 (by decide) (by decide) (by decide),
        u1SqRot_perm t0 t1 t2 hSU3 i j k 1 0 2 (by decide) (by decide) (by decide),
        u1SqRot_perm t0 t1 t2 hSU3 i j k 1 2 0 (by decide) (by decide) (by decide),
        u1SqRot_perm t0 t1 t2 hSU3 i j k 2 0 1 (by decide) (by decide) (by decide),
        u1SqRot_perm t0 t1 t2 hSU3 i j k 2 1 0 (by decide) (by decide) (by decide)]
    unfold omega30Complex
    ring
  have hRe := congrArg Complex.re hC
  rw [su3HolomorphicThreeForm_eq_omega30_re i j k, ← hRe]
  simp only [Complex.re_sum]
  refine Finset.sum_congr rfl fun a _ =>
    Finset.sum_congr rfl fun b _ =>
      Finset.sum_congr rfl fun c _ => ?_
  rw [su3HolomorphicThreeForm_eq_omega30_re a b c,
      ← Complex.ofReal_mul, ← Complex.ofReal_mul, Complex.re_ofReal_mul]

/-- Exact `U(1)² ⊂ SU(3) ⊂ SO(6)` invariance of the explicit holomorphic `(3, 0)` three-form
    `su3HolomorphicThreeForm` on `ℂ³ ≅ ℝ⁶`: for any `t_0 + t_1 + t_2 = 0`, the `6 × 6`
    block-diagonal rotation `R(t_0, t_1, t_2)` lies in `SO(6)` (`Rᵀ R = 1` and `det R = 1`)
    and leaves `su3HolomorphicThreeForm` identically invariant under the 3-tensor pullback
    `∑ a b c, R i a * R j b * R k c * C a b c = C i j k`, alongside complex-phase invariance
    of `Re(z_0 z_1 z_2)`. -/
theorem su3_holomorphic_cubic_phase_invariance (z0 z1 z2 : ℂ) (t0 t1 t2 : ℝ)
    (hSU3 : t0 + t1 + t2 = 0) :
    let R : Matrix (Fin 6) (Fin 6) ℝ :=
      Matrix.of fun i j =>
        match i, j with
        | 0, 0 => Real.cos t0 | 0, 1 => -Real.sin t0 | 1, 0 => Real.sin t0 | 1, 1 => Real.cos t0
        | 2, 2 => Real.cos t1 | 2, 3 => -Real.sin t1 | 3, 2 => Real.sin t1 | 3, 3 => Real.cos t1
        | 4, 4 => Real.cos t2 | 4, 5 => -Real.sin t2 | 5, 4 => Real.sin t2 | 5, 5 => Real.cos t2
        | _, _ => 0
    (Rᵀ * R = 1) ∧
    (Matrix.det R = 1) ∧
    (∀ i j k : Fin 6,
      ∑ a : Fin 6, ∑ b : Fin 6, ∑ c : Fin 6,
        R i a * R j b * R k c * su3HolomorphicThreeForm a b c = su3HolomorphicThreeForm i j k) ∧
    (((Complex.exp (Complex.I * t0) * z0) *
      (Complex.exp (Complex.I * t1) * z1) *
      (Complex.exp (Complex.I * t2) * z2)).re = (z0 * z1 * z2).re) := by
  intro R
  have hReq : R = u1SqRot t0 t1 t2 := rfl
  refine ⟨by rw [hReq]; exact u1SqRot_orth t0 t1 t2,
          by rw [hReq]; exact u1SqRot_det t0 t1 t2,
          fun i j k => by rw [hReq]; exact u1SqRot_preserves_threeForm t0 t1 t2 hSU3 i j k,
          ?_⟩
  have hprod :
      (Complex.exp (Complex.I * t0) * z0) *
      (Complex.exp (Complex.I * t1) * z1) *
      (Complex.exp (Complex.I * t2) * z2) =
      Complex.exp (Complex.I * ((t0 + t1 + t2 : ℝ) : ℂ)) * (z0 * z1 * z2) := by
    push_cast
    rw [mul_add, mul_add, Complex.exp_add, Complex.exp_add]
    ring
  rw [hprod, hSU3]
  simp

/-! ### Part 4: Quadratic UV Cancellation Locus & Chiral Sign Bifurcation -/

/-- Exact quadratic UV supertrace cancellation condition `STr(M²) = 6 M² - μ_f² Tr(M_{f,1}²) = 0`:
    for `M² > 0` and `trMf1Sq > 0`, `STr(M²) = 0` holds if and only if
    `μ_f = +μ_f^*` or `μ_f = -μ_f^*` where `μ_f^* = √(6 M² / trMf1Sq) > 0`, giving
    strictly opposite signs of `μ_f μ_bos` whenever `μ_bos ≠ 0`. -/
theorem quadratic_uv_cancellation_fixes_muf_star (mSq trMf1Sq muBos muF : ℝ)
    (hmSq : 0 < mSq) (hTr : 0 < trMf1Sq) (hBos : muBos ≠ 0) :
    let muStar : ℝ := Real.sqrt (6 * mSq / trMf1Sq)
    (0 < muStar) ∧
    (6 * mSq - muF ^ 2 * trMf1Sq = 0 ↔ muF = muStar ∨ muF = -muStar) ∧
    ((muStar * muBos) * ((-muStar) * muBos) < 0) := by
  intro muStar
  have hq : 0 < 6 * mSq / trMf1Sq := by positivity
  have hstar_pos : 0 < muStar := Real.sqrt_pos.mpr hq
  have hstar_sq : muStar ^ 2 = 6 * mSq / trMf1Sq := Real.sq_sqrt (le_of_lt hq)
  refine ⟨hstar_pos, ?_, ?_⟩
  · constructor
    · intro h0
      have hsq : muF ^ 2 = muStar ^ 2 := by
        rw [hstar_sq]
        have htr_ne : trMf1Sq ≠ 0 := ne_of_gt hTr
        field_simp [htr_ne]
        linarith
      exact sq_eq_sq_iff_eq_or_eq_neg.mp hsq
    · rintro (rfl | rfl)
      · rw [hstar_sq]; field_simp [ne_of_gt hTr]; ring
      · rw [neg_sq, hstar_sq]; field_simp [ne_of_gt hTr]; ring
  · have hprod : (muStar * muBos) * ((-muStar) * muBos) = -((muStar * muBos) ^ 2) := by ring
    rw [hprod]
    have hne : muStar * muBos ≠ 0 := mul_ne_zero (ne_of_gt hstar_pos) hBos
    have hpos : 0 < (muStar * muBos) ^ 2 := sq_pos_of_ne_zero hne
    linarith

/-! ### Part 5: Exact All-Loop Goldstone Flatness Along Symmetry Orbits -/

/-- Exact all-loop Goldstone protection: if an effective potential `V : X → ℝ` is invariant along
    a one-parameter symmetry orbit `θ ↦ g θ x` (`∀ θ, V (g θ x) = V x`), then both the first
    and second derivatives of `θ ↦ V (g θ x)` vanish identically for every `θ ∈ ℝ`. -/
theorem goldstone_orbit_exact_flatness {X : Type*} (V : X → ℝ) (g : ℝ → X → X) (x : X)
    (hSym : ∀ θ : ℝ, V (g θ x) = V x) (θ : ℝ) :
    deriv (fun t : ℝ => V (g t x)) θ = 0 ∧
    deriv (fun t : ℝ => deriv (fun u : ℝ => V (g u x)) t) θ = 0 := by
  have hconst : (fun t : ℝ => V (g t x)) = fun _ => V x := funext hSym
  rw [hconst]
  have hd1 : (fun t : ℝ => deriv (fun _ : ℝ => V x) t) = fun _ => (0 : ℝ) := by
    funext t
    exact deriv_const t (V x)
  exact ⟨deriv_const θ (V x), by rw [hd1]; exact deriv_const θ (0 : ℝ)⟩

/-! ### Part 6: Curved-Valley Radial-Euler Algebraic Core for Exact `μ_R`-Independence -/

/-- Radial Euler-scaling algebraic core proving exact vanishing of `∂_φ² Q_2` and `∂_φ² Q_3`
    along any `r`-independent curved tree-level moduli valley `K(u) = T_0 + u φ + (1/2) u² y_2`:
    given background EOM `λ_vec + M² + μ_b c_M = 0`, non-degenerate radial eigenvalue
    `λ_vec - M² ≠ 0`, nonzero Myers coupling `μ_b ≠ 0`, `r`-independent zero-mode eigenvalues
    `q_4 = λ_vec n_φ` and `q_3 = μ_b c_M n_φ`, and radial Euler relaxation
    `(λ_vec - M²) r_y = -(2 q_4 + q_3)` (where `r_y = ⟨T_0, y_2⟩` and `n_φ = ‖φ‖²`),
    we obtain `r_y = -n_φ`, hence `d²Q_2 = 2 (n_φ + r_y) = 0`, `d²Q_3 = 3 c_M r_y + 3 q_3 / μ_b = 0`,
    and therefore `α_2 d²Q_2 + α_3 d²Q_3 = 0` for every affine combination of `(Q_2, Q_3)`
    (in particular, for `STr(M⁴(K))` after 10D `N = 1` supersymmetric quartic cancellation). -/
theorem curved_valley_muR_invariance_algebraic_core
    (lamVec mSq muB cM nPhi q4 q3 ry a2 a3 : ℝ)
    (hEOM : lamVec + mSq + muB * cM = 0)
    (hRad : lamVec - mSq ≠ 0)
    (hMuB : muB ≠ 0)
    (hQ4 : q4 = lamVec * nPhi)
    (hQ3 : q3 = muB * cM * nPhi)
    (hEuler : (lamVec - mSq) * ry = -(2 * q4 + q3)) :
    ry = -nPhi ∧
    2 * (nPhi + ry) = 0 ∧
    3 * cM * ry + 3 * (q3 / muB) = 0 ∧
    a2 * (2 * (nPhi + ry)) + a3 * (3 * cM * ry + 3 * (q3 / muB)) = 0 := by
  have hry : ry = -nPhi := by
    have hmul : (lamVec - mSq) * (ry + nPhi) = 0 := by
      calc
        (lamVec - mSq) * (ry + nPhi)
            = (lamVec - mSq) * ry + (lamVec - mSq) * nPhi := by ring
        _ = -(2 * q4 + q3) + (lamVec - mSq) * nPhi := by rw [hEuler]
        _ = -(2 * (lamVec * nPhi) + muB * cM * nPhi) + (lamVec - mSq) * nPhi := by rw [hQ4, hQ3]
        _ = -(lamVec + mSq + muB * cM) * nPhi := by ring
        _ = 0 := by rw [hEOM, neg_zero, zero_mul]
    have hsum : ry + nPhi = 0 := (mul_eq_zero.mp hmul).resolve_left hRad
    linarith
  have hd2Q2 : 2 * (nPhi + ry) = 0 := by rw [hry]; ring
  have hd2Q3 : 3 * cM * ry + 3 * (q3 / muB) = 0 := by
    rw [hry, hQ3]
    field_simp [hMuB]
    ring
  refine ⟨hry, hd2Q2, hd2Q3, ?_⟩
  rw [hd2Q2, hd2Q3]
  ring

end OSTQD_BGIND_IKKT_COSMO
