import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_MatrixGauss.BlockDecomp

Exact `N = nA + nB` block matrix decomposition (`Fin nA ⊕ Fin nB`), Frobenius norm,
commutator block expansion, diagonal adjoint trace cancellation, exact opposite-sign
`U(1)_rel` off-diagonal flux identity, and Yang-Mills commutator mass-gap lower bound.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixGauss

variable {d m n nA nB : ℕ}

/-- Matrix commutator `[A, B] = A * B - B * A`. -/
def comm (A B : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  A * B - B * A

/-- Block commutator on `Fin nA ⊕ Fin nB`. -/
def bcomm (A B : Matrix (Fin nA ⊕ Fin nB) (Fin nA ⊕ Fin nB) ℂ) :
    Matrix (Fin nA ⊕ Fin nB) (Fin nA ⊕ Fin nB) ℂ :=
  A * B - B * A

/-- Squared Frobenius norm `‖A‖_F² = ∑_{i,j} |A_{ij}|²` over arbitrary finite index types. -/
def frobNormSq {ι κ : Type*} [Fintype ι] [Fintype κ] (A : Matrix ι κ ℂ) : ℝ :=
  ∑ i : ι, ∑ j : κ, Complex.normSq (A i j)

lemma star_mul_self_re (z : ℂ) : (star z * z).re = Complex.normSq z := by
  simp [Complex.normSq_apply]

lemma mul_star_self_re (z : ℂ) : (z * star z).re = Complex.normSq z := by
  simp [Complex.normSq_apply]

/-- Nonnegativity of squared Frobenius norm. -/
theorem frobNormSq_nonneg {ι κ : Type*} [Fintype ι] [Fintype κ] (A : Matrix ι κ ℂ) :
    0 ≤ frobNormSq A :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _

/-- Exact vanishing characterization of the Frobenius norm. -/
theorem frobNormSq_eq_zero_iff {ι κ : Type*} [Fintype ι] [Fintype κ] (A : Matrix ι κ ℂ) :
    frobNormSq A = 0 ↔ A = 0 := by
  constructor
  · intro h
    unfold frobNormSq at h
    ext i j
    have hi : ∑ j' : κ, Complex.normSq (A i j') = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun i' _ =>
        Finset.sum_nonneg (fun j' _ => Complex.normSq_nonneg (A i' j')))).mp h i (Finset.mem_univ i)
    have hij : Complex.normSq (A i j) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun j' _ => Complex.normSq_nonneg (A i j'))).mp hi j
        (Finset.mem_univ j)
    exact Complex.normSq_eq_zero.mp hij
  · intro h
    subst h
    simp [frobNormSq]

/-- Trace-Frobenius identity `Re Tr(Aᴴ A) = ‖A‖_F²`. -/
theorem trace_conjTranspose_mul_self_re {ι κ : Type*} [Fintype ι] [Fintype κ]
    (A : Matrix ι κ ℂ) :
    ((Aᴴ * A).trace).re = frobNormSq A := by
  unfold frobNormSq
  rw [Matrix.trace, Complex.re_sum]
  simp_rw [Matrix.diag_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.re_sum,
    star_mul_self_re]
  rw [Finset.sum_comm]

/-- The commutator of two Hermitian matrices is anti-Hermitian: `[X, Y]ᴴ = -[X, Y]`. -/
theorem hermitian_comm_antiHermitian
    (X Y : Matrix (Fin d) (Fin d) ℂ) (hX : Xᴴ = X) (hY : Yᴴ = Y) :
    (comm X Y)ᴴ = -comm X Y := by
  unfold comm
  rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hX, hY]
  abel

/-- For any two Hermitian matrices `A, B` (including truncated coordinates `P_Λ X^I P_Λ`
substituted directly into the matrix commutator), `-[A, B]² = [A, B]ᴴ [A, B]`. Thus direct
substitution of truncated Hermitian coordinates into Eq. (3) preserves positive semidefiniteness
(in contrast to reordered cross-product truncations that break Hermiticity at the cutoff). -/
theorem negative_commutator_square_eq_gram
    (A B : Matrix (Fin d) (Fin d) ℂ) (hA : Aᴴ = A) (hB : Bᴴ = B) :
    -(comm A B * comm A B) = (comm A B)ᴴ * comm A B := by
  have hAnti : (comm A B)ᴴ = -comm A B := hermitian_comm_antiHermitian A B hA hB
  rw [hAnti, neg_mul]

/-- Positivity and exact Frobenius form of the Yang-Mills commutator potential
`-Re Tr([X, Y]²) = ‖[X, Y]‖_F² ≥ 0` for Hermitian matrices `X, Y`. -/
theorem ym_potential_eq_frobNormSq
    (X Y : Matrix (Fin d) (Fin d) ℂ) (hX : Xᴴ = X) (hY : Yᴴ = Y) :
    (-(comm X Y * comm X Y).trace).re = frobNormSq (comm X Y) := by
  rw [← Matrix.trace_neg, negative_commutator_square_eq_gram X Y hX hY]
  exact trace_conjTranspose_mul_self_re (comm X Y)

/-- Exact `2 × 2` block commutator expansion on `Fin nA ⊕ Fin nB`. -/
theorem fromBlocks_comm
    (XAA YAA : Matrix (Fin nA) (Fin nA) ℂ)
    (XAB YAB : Matrix (Fin nA) (Fin nB) ℂ)
    (XBA YBA : Matrix (Fin nB) (Fin nA) ℂ)
    (XBB YBB : Matrix (Fin nB) (Fin nB) ℂ) :
    bcomm (Matrix.fromBlocks XAA XAB XBA XBB) (Matrix.fromBlocks YAA YAB YBA YBB) =
      Matrix.fromBlocks
        (XAA * YAA - YAA * XAA + (XAB * YBA - YAB * XBA))
        (XAA * YAB - YAA * XAB + (XAB * YBB - YAB * XBB))
        (XBA * YAA - YBA * XAA + (XBB * YBA - YBB * XBA))
        (XBB * YBB - YBB * XBB + (XBA * YAB - YBA * XAB)) := by
  unfold bcomm
  rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
  ext (i | i) (j | j) <;> simp [Matrix.fromBlocks] <;> ring

/-- Identical vanishing of the trace of any diagonal-block commutator `Tr([X_AA, P_AA]) = 0`. -/
theorem diag_block_comm_trace_zero
    (X P : Matrix (Fin d) (Fin d) ℂ) :
    (comm X P).trace = 0 := by
  unfold comm
  rw [Matrix.trace_sub, Matrix.trace_mul_comm, sub_self]

/-- Exact opposite-sign `U(1)_rel` off-diagonal flux identity:
`Tr_A(X_AB P_BA - P_AB X_BA) = -Tr_B(X_BA P_AB - P_BA X_AB)`. -/
theorem offdiag_flux_opposite_sign
    (XAB PAB : Matrix (Fin nA) (Fin nB) ℂ)
    (XBA PBA : Matrix (Fin nB) (Fin nA) ℂ) :
    (XAB * PBA - PAB * XBA).trace = -(XBA * PAB - PBA * XAB).trace := by
  rw [Matrix.trace_sub, Matrix.trace_sub]
  rw [Matrix.trace_mul_comm XAB PBA, Matrix.trace_mul_comm PAB XBA]
  ring

/-- Exact vanishing of the sum of `A`-block and `B`-block Gauss commutator traces
(global `U(1)` center decouples from adjoint matter). -/
theorem block_total_gauss_trace_zero
    (XAA PAA : Matrix (Fin nA) (Fin nA) ℂ)
    (XAB PAB : Matrix (Fin nA) (Fin nB) ℂ)
    (XBA PBA : Matrix (Fin nB) (Fin nA) ℂ)
    (XBB PBB : Matrix (Fin nB) (Fin nB) ℂ) :
    (XAA * PAA - PAA * XAA + (XAB * PBA - PAB * XBA)).trace +
      (XBB * PBB - PBB * XBB + (XBA * PAB - PBA * XAB)).trace = 0 := by
  rw [Matrix.trace_add, Matrix.trace_add]
  have hA : (XAA * PAA - PAA * XAA).trace = 0 := diag_block_comm_trace_zero XAA PAA
  have hB : (XBB * PBB - PBB * XBB).trace = 0 := diag_block_comm_trace_zero XBB PBB
  rw [hA, hB, zero_add, zero_add, offdiag_flux_opposite_sign XAB PAB XBA PBA, neg_add_cancel]

/-- Exact commutator of a separated-brane scalar background `r_A 1_A ⊕ r_B 1_B`
with an arbitrary block matrix `Y`: diagonal blocks commute and off-diagonal blocks
scale strictly by `±(r_A - r_B)`. -/
theorem separated_branes_comm_offdiag
    (rA rB : ℝ)
    (YAA : Matrix (Fin nA) (Fin nA) ℂ)
    (YAB : Matrix (Fin nA) (Fin nB) ℂ)
    (YBA : Matrix (Fin nB) (Fin nA) ℂ)
    (YBB : Matrix (Fin nB) (Fin nB) ℂ) :
    bcomm
      (Matrix.fromBlocks ((rA : ℂ) • (1 : Matrix (Fin nA) (Fin nA) ℂ)) 0 0
        ((rB : ℂ) • (1 : Matrix (Fin nB) (Fin nB) ℂ)))
      (Matrix.fromBlocks YAA YAB YBA YBB) =
    Matrix.fromBlocks 0 (((rA - rB : ℝ) : ℂ) • YAB) (((rB - rA : ℝ) : ℂ) • YBA) 0 := by
  rw [fromBlocks_comm]
  congr 1
  · simp
  · ext i j
    simp
    ring
  · ext i j
    simp
    ring
  · simp

/-- Exact spin-blind Yang-Mills commutator mass gap for separated brane blocks:
`‖[r_A 1_A ⊕ r_B 1_B, Y]‖_F² = (r_A - r_B)² (‖Y_AB‖_F² + ‖Y_BA‖_F²)`. -/
theorem separated_branes_ym_mass_gap
    (rA rB : ℝ)
    (YAA : Matrix (Fin nA) (Fin nA) ℂ)
    (YAB : Matrix (Fin nA) (Fin nB) ℂ)
    (YBA : Matrix (Fin nB) (Fin nA) ℂ)
    (YBB : Matrix (Fin nB) (Fin nB) ℂ) :
    frobNormSq
      (bcomm
        (Matrix.fromBlocks ((rA : ℂ) • (1 : Matrix (Fin nA) (Fin nA) ℂ)) 0 0
          ((rB : ℂ) • (1 : Matrix (Fin nB) (Fin nB) ℂ)))
        (Matrix.fromBlocks YAA YAB YBA YBB)) =
    (rA - rB) ^ 2 * (frobNormSq YAB + frobNormSq YBA) := by
  rw [separated_branes_comm_offdiag]
  unfold frobNormSq
  rw [Fintype.sum_sum_type]
  simp_rw [Fintype.sum_sum_type, Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₁₂,
    Matrix.fromBlocks_apply₂₁, Matrix.fromBlocks_apply₂₂, Matrix.zero_apply, map_zero,
    Finset.sum_const_zero, zero_add, add_zero, Matrix.smul_apply, smul_eq_mul,
    Complex.normSq_mul, Complex.normSq_ofReal]
  have h1 : ∀ a : Fin nA,
      ∑ b : Fin nB, (rA - rB) * (rA - rB) * Complex.normSq (YAB a b) =
        (rA - rB) ^ 2 * ∑ b : Fin nB, Complex.normSq (YAB a b) := by
    intro a
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    ring
  have h2 : ∀ b : Fin nB,
      ∑ a : Fin nA, (rB - rA) * (rB - rA) * Complex.normSq (YBA b a) =
        (rA - rB) ^ 2 * ∑ a : Fin nA, Complex.normSq (YBA b a) := by
    intro b
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    ring
  simp_rw [h1, h2, ← Finset.mul_sum]
  ring

end OSTQD_MatrixGauss
