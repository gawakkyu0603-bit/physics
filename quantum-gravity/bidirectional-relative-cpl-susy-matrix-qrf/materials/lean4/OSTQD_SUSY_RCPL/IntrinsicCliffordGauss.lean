import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic

/-!
# OSTQD_SUSY_RCPL.IntrinsicCliffordGauss

Formalization of Paper 6 Theorem 6 (Intrinsic `ker G` Clifford Probe Register `Cl_4^0`,
Exact `U(N)` Gauge Invariance of Riesz-Projected Probe Majoranas, Dirac-Sea Real-Symmetry
Vanishing Theorem, and Excited-String Symmetry-Breaking Backflow Non-Vanishing Witness).
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_SUSY_RCPL

/-- Exact Gaussian-integer coefficient `(re, im) ∈ ℤ × ℤ` embedding into `ℂ` as `re + im * I`. -/
structure GaussZ where
  re : ℤ
  im : ℤ
  deriving DecidableEq

namespace GaussZ

def zero : GaussZ := ⟨0, 0⟩
def one : GaussZ := ⟨1, 0⟩
def add (x y : GaussZ) : GaussZ := ⟨x.re + y.re, x.im + y.im⟩
def neg (x : GaussZ) : GaussZ := ⟨-x.re, -x.im⟩
def mul (x y : GaussZ) : GaussZ := ⟨x.re * y.re - x.im * y.im, x.re * y.im + x.im * y.re⟩
def gconj (x : GaussZ) : GaussZ := ⟨x.re, -x.im⟩

def toC (x : GaussZ) : ℂ := (x.re : ℂ) + (x.im : ℂ) * Complex.I

theorem toC_zero : toC zero = 0 := by simp [toC, zero]
theorem toC_one : toC one = 1 := by simp [toC, one]
theorem toC_add (x y : GaussZ) : toC (add x y) = toC x + toC y := by
  simp only [toC, add, Int.cast_add]; ring
theorem toC_neg (x : GaussZ) : toC (neg x) = -toC x := by
  simp only [toC, neg, Int.cast_neg]; ring
theorem toC_mul (x y : GaussZ) : toC (mul x y) = toC x * toC y := by
  simp only [toC, mul, Int.cast_sub, Int.cast_add, Int.cast_mul]
  have hi : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination -(x.im : ℂ) * (y.im : ℂ) * hi
theorem toC_gconj (x : GaussZ) : toC (gconj x) = star (toC x) := by
  simp [toC, gconj]

def matMul {n : ℕ} (A B : Fin n → Fin n → GaussZ) : Fin n → Fin n → GaussZ :=
  fun i j => (List.finRange n).foldl (fun acc k => add acc (mul (A i k) (B k j))) zero

def matAdd {n : ℕ} (A B : Fin n → Fin n → GaussZ) : Fin n → Fin n → GaussZ :=
  fun i j => add (A i j) (B i j)

def matAdj {n : ℕ} (A : Fin n → Fin n → GaussZ) : Fin n → Fin n → GaussZ :=
  fun i j => gconj (A j i)

def toCMat {n : ℕ} (A : Fin n → Fin n → GaussZ) : Matrix (Fin n) (Fin n) ℂ :=
  Matrix.of fun i j => toC (A i j)

private lemma foldl_add_toC {α : Type*} (l : List α) (f : α → GaussZ) (init : GaussZ) :
    toC (l.foldl (fun acc x => add acc (f x)) init) =
      toC init + (l.map (fun x => toC (f x))).sum := by
  induction l generalizing init with
  | nil => simp
  | cons a t ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih, toC_add]
    ring

theorem toCMat_mul {n : ℕ} (A B : Fin n → Fin n → GaussZ) :
    toCMat (matMul A B) = toCMat A * toCMat B := by
  ext i j
  simp only [toCMat, matMul, Matrix.of_apply, Matrix.mul_apply, foldl_add_toC, toC_zero, zero_add]
  rw [← Fin.sum_univ_def]
  refine Finset.sum_congr rfl fun k _ => toC_mul (A i k) (B k j)

theorem toCMat_add {n : ℕ} (A B : Fin n → Fin n → GaussZ) :
    toCMat (matAdd A B) = toCMat A + toCMat B := by
  ext i j; simp [toCMat, matAdd, toC_add]

theorem toCMat_adj {n : ℕ} (A : Fin n → Fin n → GaussZ) :
    toCMat (matAdj A) = (toCMat A)ᴴ := by
  ext i j; simp [toCMat, matAdj, Matrix.conjTranspose_apply, toC_gconj]

end GaussZ

/-- Exact Gaussian-integer tables for `4 × 4` Jordan–Wigner generators `M₀..M₃`. -/
def jwMZ (α i j : Fin 4) : GaussZ :=
  match α.val, i.val, j.val with
  | 0, 0, 2 => ⟨1, 0⟩
  | 0, 1, 3 => ⟨1, 0⟩
  | 0, 2, 0 => ⟨1, 0⟩
  | 0, 3, 1 => ⟨1, 0⟩
  | 1, 0, 2 => ⟨0, -1⟩
  | 1, 1, 3 => ⟨0, -1⟩
  | 1, 2, 0 => ⟨0, 1⟩
  | 1, 3, 1 => ⟨0, 1⟩
  | 2, 0, 1 => ⟨1, 0⟩
  | 2, 1, 0 => ⟨1, 0⟩
  | 2, 2, 3 => ⟨-1, 0⟩
  | 2, 3, 2 => ⟨-1, 0⟩
  | 3, 0, 1 => ⟨0, -1⟩
  | 3, 1, 0 => ⟨0, 1⟩
  | 3, 2, 3 => ⟨0, 1⟩
  | 3, 3, 2 => ⟨0, -1⟩
  | _, _, _ => ⟨0, 0⟩

def jwGamma5Z (i j : Fin 4) : GaussZ :=
  if i = j then (if i.val = 0 ∨ i.val = 3 then ⟨1, 0⟩ else ⟨-1, 0⟩) else ⟨0, 0⟩

/-- Concrete `4 × 4` Jordan–Wigner Clifford generators `M₀, M₁, M₂, M₃` on `ℂ⁴`. -/
def jwM (α : Fin 4) : Matrix (Fin 4) (Fin 4) ℂ := GaussZ.toCMat (jwMZ α)

/-- Concrete chirality operator `Γ₅ = σ_z ⊗ σ_z = diag(1, -1, -1, 1)` on `ℂ⁴`. -/
def jwGamma5 : Matrix (Fin 4) (Fin 4) ℂ := GaussZ.toCMat jwGamma5Z

/-- Normalized Majorana operators `θ_α = (1/√2) • jwM α` obeying `{θ_α, θ_β} = δ_{αβ} • 1`. -/
noncomputable def jwTheta (α : Fin 4) : Matrix (Fin 4) (Fin 4) ℂ :=
  (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • jwM α

theorem jwM_isHermitian (α : Fin 4) : (jwM α).IsHermitian := by
  have hZ : ∀ α i j : Fin 4, GaussZ.matAdj (jwMZ α) i j = jwMZ α i j := by decide
  unfold Matrix.IsHermitian jwM
  rw [← GaussZ.toCMat_adj]
  ext i j; exact congrArg GaussZ.toC (hZ α i j)

/-- Exact Clifford algebra anticommutation `{M_α, M_β} = 2 δ_{αβ} 1_4`. -/
theorem jwM_clifford_car (α β : Fin 4) :
    jwM α * jwM β + jwM β * jwM α =
      if α = β then (2 : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) else 0 := by
  have hZ : ∀ α β i j : Fin 4,
      GaussZ.matAdd (GaussZ.matMul (jwMZ α) (jwMZ β)) (GaussZ.matMul (jwMZ β) (jwMZ α)) i j =
        if α = β then (if i = j then ⟨2, 0⟩ else ⟨0, 0⟩) else ⟨0, 0⟩ := by decide
  unfold jwM
  rw [← GaussZ.toCMat_mul, ← GaussZ.toCMat_mul, ← GaussZ.toCMat_add]
  ext i j
  simp only [GaussZ.toCMat, Matrix.of_apply, hZ α β i j]
  split_ifs with hαβ hij
  · subst hij; simp [GaussZ.toC]
  · simp [GaussZ.toC, Matrix.one_apply_ne hij]
  · simp [GaussZ.toC]

/-- Exact normalized Majorana CAR `{θ_α, θ_β} = δ_{αβ} • 1_4` for all `α, β ∈ Fin 4`. -/
theorem jwTheta_majorana_car (α β : Fin 4) :
    jwTheta α * jwTheta β + jwTheta β * jwTheta α =
      if α = β then (1 : Matrix (Fin 4) (Fin 4) ℂ) else 0 := by
  unfold jwTheta
  have hlhs :
      ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • jwM α) * ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • jwM β) +
      ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • jwM β) * ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • jwM α) =
      (((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (((Real.sqrt 2)⁻¹ : ℝ) : ℂ))) •
        (jwM α * jwM β + jwM β * jwM α) := by
    simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul, smul_add]
  rw [hlhs, jwM_clifford_car]
  have hsq : (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) = (2 : ℂ)⁻¹ := by
    have h2 : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = (2 : ℝ)⁻¹ := by
      rw [← mul_inv, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    rw [← Complex.ofReal_mul, h2]; norm_num
  split_ifs with h
  · rw [smul_smul, hsq, inv_mul_cancel₀ (by norm_num : (2 : ℂ) ≠ 0), one_smul]
  · simp

/-- Exact chirality formula `-4 • (θ₀ θ₁ θ₂ θ₃) = Γ₅ = diag(1, -1, -1, 1)`. -/
theorem jwGamma5_eq_product :
    (-4 : ℂ) • (jwTheta 0 * jwTheta 1 * jwTheta 2 * jwTheta 3) = jwGamma5 := by
  have hZ : ∀ i j : Fin 4,
      GaussZ.neg (GaussZ.matMul (GaussZ.matMul (GaussZ.matMul (jwMZ 0) (jwMZ 1)) (jwMZ 2)) (jwMZ 3) i j) =
        jwGamma5Z i j := by decide
  have hM : -(jwM 0 * jwM 1 * jwM 2 * jwM 3) = jwGamma5 := by
    unfold jwM jwGamma5
    rw [← GaussZ.toCMat_mul, ← GaussZ.toCMat_mul, ← GaussZ.toCMat_mul]
    ext i j
    simp only [Matrix.neg_apply, GaussZ.toCMat, Matrix.of_apply, ← GaussZ.toC_neg, hZ i j]
  unfold jwTheta
  simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul]
  have hcoeff : (-4 : ℂ) * ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) *
      ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) *
      (((Real.sqrt 2)⁻¹ : ℝ) : ℂ)))) = -1 := by
    have h2 : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = (2 : ℝ)⁻¹ := by
      rw [← mul_inv, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    have hr : (Real.sqrt 2)⁻¹ * ((Real.sqrt 2)⁻¹ * ((Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹)) =
        (4 : ℝ)⁻¹ := by
      calc
        _ = ((Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹) * ((Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹) := by ring
        _ = (2 : ℝ)⁻¹ * (2 : ℝ)⁻¹ := by rw [h2]
        _ = (4 : ℝ)⁻¹ := by norm_num
    have hc : ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) *
        ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (((Real.sqrt 2)⁻¹ : ℝ) : ℂ)))) = (4 : ℂ)⁻¹ := by
      rw [← Complex.ofReal_mul, ← Complex.ofReal_mul, ← Complex.ofReal_mul, hr]; norm_num
    rw [hc]; norm_num
  rw [hcoeff, neg_one_smul, hM]

/-- `Γ₅` is Hermitian, involutory (`Γ₅² = 1`), and anticommutes with every `θ_α`. -/
theorem jwGamma5_properties :
    jwGamma5.IsHermitian ∧
    jwGamma5 * jwGamma5 = 1 ∧
    (∀ α : Fin 4, jwGamma5 * jwTheta α + jwTheta α * jwGamma5 = 0) := by
  have hH : ∀ i j : Fin 4, GaussZ.matAdj jwGamma5Z i j = jwGamma5Z i j := by decide
  have hSq : ∀ i j : Fin 4, GaussZ.matMul jwGamma5Z jwGamma5Z i j =
      if i = j then ⟨1, 0⟩ else ⟨0, 0⟩ := by decide
  have hAnti : ∀ α i j : Fin 4,
      GaussZ.matAdd (GaussZ.matMul jwGamma5Z (jwMZ α)) (GaussZ.matMul (jwMZ α) jwGamma5Z) i j =
        ⟨0, 0⟩ := by decide
  refine ⟨?_, ?_, ?_⟩
  · unfold Matrix.IsHermitian jwGamma5
    rw [← GaussZ.toCMat_adj]; ext i j; exact congrArg GaussZ.toC (hH i j)
  · unfold jwGamma5
    rw [← GaussZ.toCMat_mul]; ext i j
    simp only [GaussZ.toCMat, Matrix.of_apply, hSq i j]
    split_ifs with hij
    · subst hij; simp [GaussZ.toC]
    · simp [GaussZ.toC, Matrix.one_apply_ne hij]
  · intro α
    unfold jwTheta jwGamma5 jwM
    rw [Matrix.mul_smul, Matrix.smul_mul, ← smul_add, ← GaussZ.toCMat_mul, ← GaussZ.toCMat_mul,
      ← GaussZ.toCMat_add]
    have hz : GaussZ.toCMat (GaussZ.matAdd (GaussZ.matMul jwGamma5Z (jwMZ α))
        (GaussZ.matMul (jwMZ α) jwGamma5Z)) = 0 := by
      ext i j; simp [GaussZ.toCMat, hAnti α i j, GaussZ.toC]
    rw [hz, smul_zero]

/-- **Strict Non-Commutativity of the Intrinsic Even Probe Subalgebra `Cl_4^0`**. -/
theorem even_clifford_subalgebra_noncommutative :
    (jwTheta 0 * jwTheta 1) * (jwTheta 1 * jwTheta 2) ≠
    (jwTheta 1 * jwTheta 2) * (jwTheta 0 * jwTheta 1) := by
  have hL : GaussZ.matMul (GaussZ.matMul (jwMZ 0) (jwMZ 1)) (GaussZ.matMul (jwMZ 1) (jwMZ 2)) 0 3 =
      ⟨-1, 0⟩ := by decide
  have hR : GaussZ.matMul (GaussZ.matMul (jwMZ 1) (jwMZ 2)) (GaussZ.matMul (jwMZ 0) (jwMZ 1)) 0 3 =
      ⟨1, 0⟩ := by decide
  intro heq
  unfold jwTheta at heq
  simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul] at heq
  have hs : (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast inv_ne_zero (Real.sqrt_pos.mpr (by norm_num : (0 : ℝ) < 2)).ne'
  have hsc : ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) *
      ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (((Real.sqrt 2)⁻¹ : ℝ) : ℂ))) ≠ 0 :=
    mul_ne_zero (mul_ne_zero hs hs) (mul_ne_zero hs hs)
  have hcomm : (jwM 0 * jwM 1) * (jwM 1 * jwM 2) = (jwM 1 * jwM 2) * (jwM 0 * jwM 1) := by
    have hsub := sub_eq_zero.mpr heq
    rw [← smul_sub] at hsub
    exact sub_eq_zero.mp ((smul_eq_zero.mp hsub).resolve_left hsc)
  unfold jwM at hcomm
  simp only [← GaussZ.toCMat_mul] at hcomm
  have h03 := congrArg (fun M : Matrix (Fin 4) (Fin 4) ℂ => M 0 3) hcomm
  simp only [GaussZ.toCMat, Matrix.of_apply, hL, hR, GaussZ.toC] at h03
  norm_num at h03

/-- **Exact `U(N)` Gauge Invariance of Riesz-Projected Probe Majoranas**. -/
theorem riesz_probe_majorana_gauge_invariant {N : ℕ}
    (U P_O Ψ : Matrix (Fin N) (Fin N) ℂ)
    (hU : Uᴴ * U = 1) :
    ((U * P_O * Uᴴ) * (U * Ψ * Uᴴ)).trace = (P_O * Ψ).trace := by
  calc
    ((U * P_O * Uᴴ) * (U * Ψ * Uᴴ)).trace
        = (U * (P_O * (Uᴴ * U) * Ψ) * Uᴴ).trace := by simp only [Matrix.mul_assoc]
    _ = (U * (P_O * Ψ) * Uᴴ).trace := by rw [hU, Matrix.mul_one]
    _ = (Uᴴ * (U * (P_O * Ψ))).trace := Matrix.trace_mul_comm (U * (P_O * Ψ)) Uᴴ
    _ = ((Uᴴ * U) * (P_O * Ψ)).trace := by simp only [Matrix.mul_assoc]
    _ = (P_O * Ψ).trace := by rw [hU, Matrix.one_mul]

/-- **Dirac-Sea Real-Symmetry Vanishing Theorem**:
For ANY symmetric matrix `PiMat` (`PiMatᵀ = PiMat`) and ANY antisymmetric bilinear
`B α β = -B β α`, `∑ α, ∑ β, PiMat β α • B α β = 0` identically. -/
theorem dirac_sea_real_symmetry_vanishing {n : ℕ} {M : Type*}
    [AddCommGroup M] [Module ℂ M]
    (PiMat : Matrix (Fin n) (Fin n) ℂ) (hSym : PiMatᵀ = PiMat)
    (B : Fin n → Fin n → M) (hAnti : ∀ α β, B α β = -B β α) :
    (∑ α : Fin n, ∑ β : Fin n, PiMat β α • B α β) = 0 := by
  set S : M := ∑ α : Fin n, ∑ β : Fin n, PiMat β α • B α β
  have hneg : S = -S := by
    calc
      S = ∑ α : Fin n, ∑ β : Fin n, PiMat β α • B α β := rfl
      _ = ∑ β : Fin n, ∑ α : Fin n, PiMat β α • B α β := Finset.sum_comm
      _ = ∑ α : Fin n, ∑ β : Fin n, PiMat α β • B β α := rfl
      _ = ∑ α : Fin n, ∑ β : Fin n, PiMat β α • (-B α β) := by
            refine Finset.sum_congr rfl fun α _ => Finset.sum_congr rfl fun β _ => ?_
            have hEntry : PiMat α β = PiMat β α := by
              have := congrArg (fun X => X β α) hSym
              simpa [Matrix.transpose_apply] using this
            rw [hEntry, hAnti β α]
      _ = ∑ α : Fin n, ∑ β : Fin n, -(PiMat β α • B α β) := by simp only [smul_neg]
      _ = -S := by simp only [S, Finset.sum_neg_distrib]
  have h2 : (2 : ℂ) • S = 0 := by
    rw [two_smul]
    calc
      S + S = S + (-S) := by nth_rw 2 [hneg]
      _ = 0 := add_neg_cancel S
  exact (smul_eq_zero.mp h2).resolve_left (by norm_num : (2 : ℂ) ≠ 0)

/-- **Excited-String Symmetry-Breaking Non-Vanishing Witness**:
Explicit rank-1 complex Hermitian projector `PiExc` with nonzero imaginary antisymmetric part
yields a strictly nonzero Majorana bilinear contraction. -/
theorem excited_string_symmetry_breaking_nonzero :
    let PiExc : Matrix (Fin 4) (Fin 4) ℂ :=
      Matrix.of fun i j =>
        match i.val, j.val with
        | 0, 0 => (1 / 2 : ℂ)
        | 0, 1 => -(Complex.I / 2)
        | 1, 0 => (Complex.I / 2)
        | 1, 1 => (1 / 2 : ℂ)
        | _, _ => 0
    (∑ α : Fin 4, ∑ β : Fin 4,
      PiExc β α • ((1 / 2 : ℂ) • (jwM α * jwM β - jwM β * jwM α))) ≠ 0 := by
  have h01 : GaussZ.matMul (jwMZ 0) (jwMZ 1) 0 0 = ⟨0, 1⟩ := by decide
  have h10 : GaussZ.matMul (jwMZ 1) (jwMZ 0) 0 0 = ⟨0, -1⟩ := by decide
  intro PiExc hzero
  have h00 := congrArg (fun M : Matrix (Fin 4) (Fin 4) ℂ => M 0 0) hzero
  simp only [Matrix.sum_apply, Fin.sum_univ_four, PiExc, Matrix.of_apply, Fin.val_zero,
    Fin.val_one, Fin.val_two, Fin.isValue, Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply,
    Matrix.zero_apply, smul_eq_mul, zero_mul, add_zero, zero_add, sub_self, mul_zero] at h00
  have hM01 : (jwM 0 * jwM 1) 0 0 = Complex.I := by
    unfold jwM; rw [← GaussZ.toCMat_mul]; simp [GaussZ.toCMat, h01, GaussZ.toC]
  have hM10 : (jwM 1 * jwM 0) 0 0 = -Complex.I := by
    unfold jwM; rw [← GaussZ.toCMat_mul]; simp [GaussZ.toCMat, h10, GaussZ.toC]
  rw [hM01, hM10] at h00
  have heval : (Complex.I / 2 * (1 / 2 * (Complex.I - -Complex.I)) +
      -(Complex.I / 2) * (1 / 2 * (-Complex.I - Complex.I))) = (-1 : ℂ) := by
    have hi : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination hi
  rw [heval] at h00
  norm_num at h00

/-- Auxiliary anticommutation `{Γ₅, jwM α} = 0` from `{Γ₅, jwTheta α} = 0`. -/
private lemma jwGamma5_anticomm_jwM (α : Fin 4) :
    jwGamma5 * jwM α + jwM α * jwGamma5 = 0 := by
  have hθ := jwGamma5_properties.2.2 α
  unfold jwTheta at hθ
  have h1 : (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • (jwGamma5 * jwM α + jwM α * jwGamma5) = 0 := by
    rw [smul_add, ← Matrix.mul_smul, ← Matrix.smul_mul]
    exact hθ
  have hs : (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast inv_ne_zero (Real.sqrt_pos.mpr (by norm_num : (0 : ℝ) < 2)).ne'
  exact (smul_eq_zero.mp h1).resolve_left hs

/-- **Pure-Probe Bilinear Parity-Evenness (`[B_{αβ}, Γ₅] = 0`)**:
Every pure-probe Majorana bilinear `B_{αβ} = (1/2)[M_α, M_β]` commutes with probe chirality `Γ₅`
and therefore cannot flip probe parity on its own; probe-parity flips require the probe–BH
operator cross-bilinear `C_{αβ}^{\mathrm{op}}` on the graded tensor product `Cl_4^probe ⊗̂ Cl_4^BH`. -/
theorem probe_bilinear_commutes_with_gamma5 (α β : Fin 4) :
    ((1 / 2 : ℂ) • (jwM α * jwM β - jwM β * jwM α)) * jwGamma5 =
      jwGamma5 * ((1 / 2 : ℂ) • (jwM α * jwM β - jwM β * jwM α)) := by
  have hα : jwM α * jwGamma5 = -(jwGamma5 * jwM α) :=
    eq_neg_of_add_eq_zero_right (jwGamma5_anticomm_jwM α)
  have hβ : jwM β * jwGamma5 = -(jwGamma5 * jwM β) :=
    eq_neg_of_add_eq_zero_right (jwGamma5_anticomm_jwM β)
  rw [Matrix.smul_mul, Matrix.mul_smul]
  congr 1
  calc
    (jwM α * jwM β - jwM β * jwM α) * jwGamma5
        = jwM α * (jwM β * jwGamma5) - jwM β * (jwM α * jwGamma5) := by noncomm_ring
    _ = jwM α * (-(jwGamma5 * jwM β)) - jwM β * (-(jwGamma5 * jwM α)) := by rw [hα, hβ]
    _ = -(jwM α * jwGamma5) * jwM β + (jwM β * jwGamma5) * jwM α := by noncomm_ring
    _ = -(-(jwGamma5 * jwM α)) * jwM β + (-(jwGamma5 * jwM β)) * jwM α := by rw [hα, hβ]
    _ = jwGamma5 * (jwM α * jwM β - jwM β * jwM α) := by noncomm_ring

/-! ### Operator-Level Parity-Superselection-Consistent Probe ⊗ BH Clifford Algebra -/

/-- Kronecker tensor product on `ℂ⁴ ⊗ ℂ⁴` indexed by `Fin 4 × Fin 4`. -/
def kron4 (A B : Matrix (Fin 4) (Fin 4) ℂ) : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  Matrix.of fun i j => A i.1 j.1 * B i.2 j.2

private lemma kron4_mul (A₁ A₂ B₁ B₂ : Matrix (Fin 4) (Fin 4) ℂ) :
    kron4 A₁ B₁ * kron4 A₂ B₂ = kron4 (A₁ * A₂) (B₁ * B₂) := by
  ext i j
  simp only [Matrix.mul_apply, kron4, Matrix.of_apply, Fintype.sum_prod_type]
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun k₁ _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k₂ _ => by ring

private lemma kron4_add_left (A₁ A₂ B : Matrix (Fin 4) (Fin 4) ℂ) :
    kron4 A₁ B + kron4 A₂ B = kron4 (A₁ + A₂) B := by
  ext i j; simp only [Matrix.add_apply, kron4, Matrix.of_apply]; ring

private lemma kron4_add_right (A B₁ B₂ : Matrix (Fin 4) (Fin 4) ℂ) :
    kron4 A B₁ + kron4 A B₂ = kron4 A (B₁ + B₂) := by
  ext i j; simp only [Matrix.add_apply, kron4, Matrix.of_apply]; ring

private lemma kron4_smul_left (c : ℂ) (A B : Matrix (Fin 4) (Fin 4) ℂ) :
    c • kron4 A B = kron4 (c • A) B := by
  ext i j; simp only [Matrix.smul_apply, kron4, Matrix.of_apply, smul_eq_mul]; ring

private lemma kron4_smul_right (c : ℂ) (A B : Matrix (Fin 4) (Fin 4) ℂ) :
    c • kron4 A B = kron4 A (c • B) := by
  ext i j; simp only [Matrix.smul_apply, kron4, Matrix.of_apply, smul_eq_mul]; ring

private lemma kron4_zero_left (B : Matrix (Fin 4) (Fin 4) ℂ) : kron4 0 B = 0 := by
  ext i j; simp [kron4]

private lemma kron4_zero_right (A : Matrix (Fin 4) (Fin 4) ℂ) : kron4 A 0 = 0 := by
  ext i j; simp [kron4]

private lemma kron4_one :
    kron4 (1 : Matrix (Fin 4) (Fin 4) ℂ) (1 : Matrix (Fin 4) (Fin 4) ℂ) = 1 := by
  ext ⟨i₁, i₂⟩ ⟨j₁, j₂⟩
  by_cases h1 : i₁ = j₁ <;> by_cases h2 : i₂ = j₂ <;> simp [kron4, Matrix.one_apply, h1, h2]

private lemma kron4_trace (A B : Matrix (Fin 4) (Fin 4) ℂ) :
    (kron4 A B).trace = A.trace * B.trace := by
  simp only [Matrix.trace, Matrix.diag, kron4, Matrix.of_apply, Fintype.sum_prod_type]
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun k₁ _ => ?_
  rw [Finset.mul_sum]

/-- Probe Majorana generator `M̂_α = M_α ⊗ 1` on `ℂ⁴_probe ⊗ ℂ⁴_BH`. -/
def jwProbeM (α : Fin 4) : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  kron4 (jwM α) 1

/-- BH Majorana generator `Θ̂_β = Γ₅ ⊗ M_β` (Jordan–Wigner graded so `{M̂_α, Θ̂_β} = 0`). -/
def jwBHM (β : Fin 4) : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  kron4 jwGamma5 (jwM β)

/-- Probe chirality operator `Γ₅^probe = Γ₅ ⊗ 1`. -/
def jwGamma5Probe : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  kron4 jwGamma5 1

/-- BH chirality operator `Γ₅^BH = 1 ⊗ Γ₅`. -/
def jwGamma5BH : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  kron4 1 jwGamma5

/-- Total fermion parity operator `Γ₅^tot = Γ₅ ⊗ Γ₅` defining the superselection sectors. -/
def jwGamma5Tot : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  kron4 jwGamma5 jwGamma5

/-- Physical operator-level probe–BH cross-bilinear
`C_{αβ}^{op} = -(M̂_α Θ̂_β - M̂_β Θ̂_α)` on `ℂ⁴_probe ⊗ ℂ⁴_BH`. -/
def opCrossBilinear (α β : Fin 4) : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
  -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α)

/-- **Exact 8-Generator Composite Clifford CAR on `ℂ⁴_probe ⊗ ℂ⁴_BH`**:
Both probe generators `M̂_α` and BH generators `Θ̂_β` satisfy `{M̂_α, M̂_β} = 2δ_{αβ} 1`,
`{Θ̂_α, Θ̂_β} = 2δ_{αβ} 1`, and mutually anticommute `{M̂_α, Θ̂_β} = 0` as physical fermions. -/
theorem jwOp_composite_car (α β : Fin 4) :
    (jwProbeM α * jwProbeM β + jwProbeM β * jwProbeM α =
      if α = β then (2 : ℂ) • (1 : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ) else 0) ∧
    (jwBHM α * jwBHM β + jwBHM β * jwBHM α =
      if α = β then (2 : ℂ) • (1 : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ) else 0) ∧
    (jwProbeM α * jwBHM β + jwBHM β * jwProbeM α = 0) := by
  refine ⟨?_, ?_, ?_⟩
  · unfold jwProbeM
    rw [kron4_mul, kron4_mul, Matrix.mul_one, kron4_add_left, jwM_clifford_car]
    split_ifs
    · rw [← kron4_smul_left, kron4_one]
    · exact kron4_zero_left 1
  · unfold jwBHM
    rw [kron4_mul, kron4_mul, jwGamma5_properties.2.1, kron4_add_right, jwM_clifford_car]
    split_ifs
    · rw [← kron4_smul_right, kron4_one]
    · exact kron4_zero_right 1
  · unfold jwProbeM jwBHM
    rw [kron4_mul, kron4_mul, Matrix.one_mul, Matrix.mul_one, kron4_add_left,
      add_comm (jwM α * jwGamma5), jwGamma5_anticomm_jwM α, kron4_zero_left]

/-- **Operator-Level Parity Properties of `C_{αβ}^{op}` (Superselection-Consistent)**:
Every operator cross-bilinear `C_{αβ}^{op}` is:
1. Antisymmetric (`C_{αβ}^{op} = -C_{βα}^{op}`),
2. Probe-parity-odd (`{Γ₅^probe, C_{αβ}^{op}} = 0`),
3. BH-parity-odd (`{Γ₅^BH, C_{αβ}^{op}} = 0`),
4. Strictly **total-parity-even** (`[Γ₅^tot, C_{αβ}^{op}] = 0`), preserving fermion-parity
   superselection without invoking any unphysical c-number expectation `⟨Θ⟩`. -/
theorem opCrossBilinear_properties (α β : Fin 4) :
    opCrossBilinear α β = -opCrossBilinear β α ∧
    jwGamma5Probe * opCrossBilinear α β + opCrossBilinear α β * jwGamma5Probe = 0 ∧
    jwGamma5BH * opCrossBilinear α β + opCrossBilinear α β * jwGamma5BH = 0 ∧
    jwGamma5Tot * opCrossBilinear α β = opCrossBilinear α β * jwGamma5Tot := by
  have hterm_probe : ∀ a b : Fin 4,
      jwGamma5Probe * (jwProbeM a * jwBHM b) + (jwProbeM a * jwBHM b) * jwGamma5Probe = 0 := by
    intro a b
    unfold jwGamma5Probe jwProbeM jwBHM
    rw [kron4_mul, Matrix.one_mul, kron4_mul, kron4_mul, Matrix.one_mul, Matrix.mul_one,
      kron4_add_left]
    have h0 : jwGamma5 * (jwM a * jwGamma5) + (jwM a * jwGamma5) * jwGamma5 = 0 := by
      calc
        jwGamma5 * (jwM a * jwGamma5) + (jwM a * jwGamma5) * jwGamma5
            = (jwGamma5 * jwM a + jwM a * jwGamma5) * jwGamma5 := by noncomm_ring
        _ = 0 * jwGamma5 := by rw [jwGamma5_anticomm_jwM a]
        _ = 0 := Matrix.zero_mul _
    rw [h0, kron4_zero_left]
  have hterm_bh : ∀ a b : Fin 4,
      jwGamma5BH * (jwProbeM a * jwBHM b) + (jwProbeM a * jwBHM b) * jwGamma5BH = 0 := by
    intro a b
    unfold jwGamma5BH jwProbeM jwBHM
    rw [kron4_mul, Matrix.one_mul, kron4_mul, kron4_mul, Matrix.one_mul, Matrix.mul_one,
      kron4_add_right, jwGamma5_anticomm_jwM b, kron4_zero_right]
  have hterm_tot : ∀ a b : Fin 4,
      jwGamma5Tot * (jwProbeM a * jwBHM b) = (jwProbeM a * jwBHM b) * jwGamma5Tot := by
    intro a b
    unfold jwGamma5Tot jwProbeM jwBHM
    rw [kron4_mul, Matrix.one_mul, kron4_mul, kron4_mul]
    have ha : jwGamma5 * (jwM a * jwGamma5) = -((jwM a * jwGamma5) * jwGamma5) :=
      eq_neg_of_add_eq_zero_left (by
        calc
          jwGamma5 * (jwM a * jwGamma5) + (jwM a * jwGamma5) * jwGamma5
              = (jwGamma5 * jwM a + jwM a * jwGamma5) * jwGamma5 := by noncomm_ring
          _ = 0 := by rw [jwGamma5_anticomm_jwM a, Matrix.zero_mul])
    have hb : jwGamma5 * jwM b = -(jwM b * jwGamma5) :=
      eq_neg_of_add_eq_zero_left (jwGamma5_anticomm_jwM b)
    rw [ha, hb]
    ext i j; simp only [kron4, Matrix.of_apply, Matrix.neg_apply]; ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold opCrossBilinear; abel
  · unfold opCrossBilinear
    have h1 := hterm_probe α β
    have h2 := hterm_probe β α
    calc
      jwGamma5Probe * -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α) +
          -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α) * jwGamma5Probe
          = -(jwGamma5Probe * (jwProbeM α * jwBHM β) + (jwProbeM α * jwBHM β) * jwGamma5Probe) +
            (jwGamma5Probe * (jwProbeM β * jwBHM α) + (jwProbeM β * jwBHM α) * jwGamma5Probe) := by
              noncomm_ring
      _ = 0 := by rw [h1, h2, neg_zero, add_zero]
  · unfold opCrossBilinear
    have h1 := hterm_bh α β
    have h2 := hterm_bh β α
    calc
      jwGamma5BH * -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α) +
          -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α) * jwGamma5BH
          = -(jwGamma5BH * (jwProbeM α * jwBHM β) + (jwProbeM α * jwBHM β) * jwGamma5BH) +
            (jwGamma5BH * (jwProbeM β * jwBHM α) + (jwProbeM β * jwBHM α) * jwGamma5BH) := by
              noncomm_ring
      _ = 0 := by rw [h1, h2, neg_zero, add_zero]
  · unfold opCrossBilinear
    have h1 := hterm_tot α β
    have h2 := hterm_tot β α
    calc
      jwGamma5Tot * -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α)
          = -(jwGamma5Tot * (jwProbeM α * jwBHM β) - jwGamma5Tot * (jwProbeM β * jwBHM α)) := by
              noncomm_ring
      _ = -((jwProbeM α * jwBHM β) * jwGamma5Tot - (jwProbeM β * jwBHM α) * jwGamma5Tot) := by
              rw [h1, h2]
      _ = -(jwProbeM α * jwBHM β - jwProbeM β * jwBHM α) * jwGamma5Tot := by noncomm_ring

private lemma jwM_trace_mul (γ α : Fin 4) :
    Matrix.trace (jwM γ * jwM α) = if α = γ then (4 : ℂ) else 0 := by
  have hcar := jwM_clifford_car γ α
  have htr_car : Matrix.trace (jwM γ * jwM α + jwM α * jwM γ) =
      if α = γ then (8 : ℂ) else 0 := by
    rw [hcar]
    by_cases h : α = γ
    · subst h
      simp [Matrix.trace_smul, Matrix.trace_one]
      norm_num
    · have hne : γ ≠ α := Ne.symm h
      simp [h, hne]
  rw [Matrix.trace_add, Matrix.trace_mul_comm (jwM α) (jwM γ)] at htr_car
  by_cases h : α = γ
  · simp only [h, ↓reduceIte] at htr_car ⊢; linear_combination htr_car / 2
  · simp only [h, ↓reduceIte] at htr_car ⊢; linear_combination htr_car / 2

private lemma kron4_probe_bh_trace (γ δ α β : Fin 4) :
    Matrix.trace (kron4 (jwGamma5 * jwM γ) (jwM δ) * (jwProbeM α * jwBHM β)) =
      (if α = γ then (4 : ℂ) else 0) * (if β = δ then (4 : ℂ) else 0) := by
  unfold jwProbeM jwBHM
  rw [kron4_mul, Matrix.one_mul, kron4_mul, kron4_trace]
  have htrL : Matrix.trace ((jwGamma5 * jwM γ) * (jwM α * jwGamma5)) =
      Matrix.trace (jwM γ * jwM α) := by
    calc
      Matrix.trace ((jwGamma5 * jwM γ) * (jwM α * jwGamma5))
          = Matrix.trace (((jwGamma5 * jwM γ) * jwM α) * jwGamma5) := by
              simp only [Matrix.mul_assoc]
      _ = Matrix.trace (jwGamma5 * ((jwGamma5 * jwM γ) * jwM α)) :=
              Matrix.trace_mul_comm _ jwGamma5
      _ = Matrix.trace ((jwGamma5 * jwGamma5) * (jwM γ * jwM α)) := by
              simp only [Matrix.mul_assoc]
      _ = Matrix.trace (jwM γ * jwM α) := by
              rw [jwGamma5_properties.2.1, Matrix.one_mul]
  rw [htrL, jwM_trace_mul γ α, jwM_trace_mul δ β]

/-- **Exact Operator-Level Non-Vanishing Characterization (`∑ P_{βα} C_{αβ}^{op} = 0 ↔ Pᵀ = P`)**:
On the full composite probe ⊗ BH Clifford algebra, the contraction of `opCrossBilinear` against
ANY matrix `P : Matrix (Fin 4) (Fin 4) ℂ` vanishes identically if and only if `P` is symmetric
(`Pᵀ = P`). Every non-symmetric excited-string projector (`Pᵀ ≠ P`) therefore yields a strictly
nonzero, total-parity-conserving, probe-parity-flipping quantum operator. -/
theorem opCrossBilinear_contraction_eq_zero_iff (P : Matrix (Fin 4) (Fin 4) ℂ) :
    (∑ α : Fin 4, ∑ β : Fin 4, P β α • opCrossBilinear α β) = 0 ↔ Pᵀ = P := by
  have hexp :
      (∑ α : Fin 4, ∑ β : Fin 4, P β α • opCrossBilinear α β) =
        ∑ α : Fin 4, ∑ β : Fin 4, (P α β - P β α) • (jwProbeM α * jwBHM β) := by
    unfold opCrossBilinear
    simp only [smul_neg, smul_sub, Finset.sum_neg_distrib, Finset.sum_sub_distrib]
    have hswap :
        (∑ α : Fin 4, ∑ β : Fin 4, P β α • (jwProbeM β * jwBHM α)) =
          ∑ α : Fin 4, ∑ β : Fin 4, P α β • (jwProbeM α * jwBHM β) := by
      rw [Finset.sum_comm]
    rw [hswap, neg_sub]
    simp_rw [← Finset.sum_sub_distrib, ← sub_smul]
  rw [hexp]
  constructor
  · intro hzero
    ext γ δ
    simp only [Matrix.transpose_apply]
    have htr : Matrix.trace (kron4 (jwGamma5 * jwM γ) (jwM δ) *
        ∑ α : Fin 4, ∑ β : Fin 4, (P α β - P β α) • (jwProbeM α * jwBHM β)) = 0 := by
      rw [hzero, Matrix.mul_zero, Matrix.trace_zero]
    rw [Matrix.mul_sum] at htr
    have htr_outer :
        Matrix.trace (∑ α : Fin 4, kron4 (jwGamma5 * jwM γ) (jwM δ) *
            ∑ β : Fin 4, (P α β - P β α) • (jwProbeM α * jwBHM β)) =
          ∑ α : Fin 4, Matrix.trace (kron4 (jwGamma5 * jwM γ) (jwM δ) *
            ∑ β : Fin 4, (P α β - P β α) • (jwProbeM α * jwBHM β)) := by
      simp only [Matrix.trace, Matrix.diag, Matrix.sum_apply]
      rw [Finset.sum_comm]
    rw [htr_outer] at htr
    have hinner : ∀ α : Fin 4,
        Matrix.trace (kron4 (jwGamma5 * jwM γ) (jwM δ) *
            ∑ β : Fin 4, (P α β - P β α) • (jwProbeM α * jwBHM β)) =
          ∑ β : Fin 4, (P α β - P β α) *
            ((if α = γ then (4 : ℂ) else 0) * (if β = δ then (4 : ℂ) else 0)) := by
      intro α
      rw [Matrix.mul_sum]
      have htr_in :
          Matrix.trace (∑ β : Fin 4, kron4 (jwGamma5 * jwM γ) (jwM δ) *
              ((P α β - P β α) • (jwProbeM α * jwBHM β))) =
            ∑ β : Fin 4, Matrix.trace (kron4 (jwGamma5 * jwM γ) (jwM δ) *
              ((P α β - P β α) • (jwProbeM α * jwBHM β))) := by
        simp only [Matrix.trace, Matrix.diag, Matrix.sum_apply]
        rw [Finset.sum_comm]
      rw [htr_in]
      refine Finset.sum_congr rfl fun β _ => ?_
      rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, kron4_probe_bh_trace]
    simp_rw [hinner] at htr
    have hcollapse :
        (∑ α : Fin 4, ∑ β : Fin 4, (P α β - P β α) *
            ((if α = γ then (4 : ℂ) else 0) * (if β = δ then (4 : ℂ) else 0))) =
          (16 : ℂ) * (P γ δ - P δ γ) := by
      have hβ : ∀ α : Fin 4,
          (∑ β : Fin 4, (P α β - P β α) *
              ((if α = γ then (4 : ℂ) else 0) * (if β = δ then (4 : ℂ) else 0))) =
            (P α δ - P δ α) * ((if α = γ then (4 : ℂ) else 0) * 4) := by
        intro α
        rw [Finset.sum_eq_single δ]
        · simp
        · intro b _ hne; simp [hne]
        · intro h; exact absurd (Finset.mem_univ δ) h
      simp_rw [hβ]
      rw [Finset.sum_eq_single γ]
      · simp; ring
      · intro a _ hne; simp [hne]
      · intro h; exact absurd (Finset.mem_univ γ) h
    rw [hcollapse] at htr
    have h16 : (16 : ℂ) ≠ 0 := by norm_num
    have hsub : P γ δ - P δ γ = 0 := (mul_eq_zero.mp htr).resolve_left h16
    exact (sub_eq_zero.mp hsub).symm
  · intro hsym
    have hzero_term : ∀ α β : Fin 4, P α β - P β α = 0 := by
      intro α β
      have h := congrArg (fun X => X β α) hsym
      simp only [Matrix.transpose_apply] at h
      exact sub_eq_zero.mpr h
    simp [hzero_term]

/-- **Physical Even-Total-Parity Sector Probe-Flip Witness**:
For the rank-1 excited-string projector `PiExc` (`PiExcᵀ ≠ PiExc`), the total-parity-conserving
operator `S = ∑ α β, PiExc β α • opCrossBilinear α β` has an explicitly nonzero transition
matrix element `⟨(2,1) | S | (0,3)⟩ = -2 ≠ 0` connecting two physical total-parity-even states
(`Γ₅^tot |0,3⟩ = +|0,3⟩`, `Γ₅^tot |2,1⟩ = +|2,1⟩`) of opposite probe parity
(`Γ₅^probe |0,3⟩ = +|0,3⟩`, `Γ₅^probe |2,1⟩ = -|2,1⟩`). -/
theorem opCrossBilinear_even_sector_witness :
    let PiExc : Matrix (Fin 4) (Fin 4) ℂ :=
      Matrix.of fun i j =>
        match i.val, j.val with
        | 0, 0 => (1 / 2 : ℂ)
        | 0, 1 => -(Complex.I / 2)
        | 1, 0 => (Complex.I / 2)
        | 1, 1 => (1 / 2 : ℂ)
        | _, _ => 0
    let S : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
      ∑ α : Fin 4, ∑ β : Fin 4, PiExc β α • opCrossBilinear α β
    let P_tot_even : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
      (1 / 2 : ℂ) • (1 + jwGamma5Tot)
    let P_probe_plus : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
      (1 / 2 : ℂ) • (1 + jwGamma5Probe)
    let P_probe_minus : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ :=
      (1 / 2 : ℂ) • (1 - jwGamma5Probe)
    jwGamma5Tot * S = S * jwGamma5Tot ∧
    jwGamma5Probe * S + S * jwGamma5Probe = 0 ∧
    (P_probe_minus * P_tot_even * S * P_tot_even * P_probe_plus) ((2 : Fin 4), (1 : Fin 4))
      ((0 : Fin 4), (3 : Fin 4)) = (-2 : ℂ) ∧
    P_probe_minus * P_tot_even * S * P_tot_even * P_probe_plus ≠ 0 := by
  intro PiExc S P_tot_even P_probe_plus P_probe_minus
  have hcomm_S : jwGamma5Tot * S = S * jwGamma5Tot := by
    simp only [S, Matrix.mul_sum, Matrix.sum_mul, Matrix.mul_smul, Matrix.smul_mul]
    refine Finset.sum_congr rfl fun α _ => Finset.sum_congr rfl fun β _ => ?_
    rw [(opCrossBilinear_properties α β).2.2.2]
  have hanti_S : jwGamma5Probe * S + S * jwGamma5Probe = 0 := by
    simp only [S, Matrix.mul_sum, Matrix.sum_mul, Matrix.mul_smul, Matrix.smul_mul,
      ← Finset.sum_add_distrib, ← smul_add]
    refine Finset.sum_eq_zero fun α _ => Finset.sum_eq_zero fun β _ => ?_
    rw [(opCrossBilinear_properties α β).2.1, smul_zero]
  have hS_eq : S = (-Complex.I) • (jwProbeM 0 * jwBHM 1) + Complex.I • (jwProbeM 1 * jwBHM 0) := by
    have hexp :
        S = ∑ α : Fin 4, ∑ β : Fin 4, (PiExc α β - PiExc β α) • (jwProbeM α * jwBHM β) := by
      unfold S opCrossBilinear
      simp only [smul_neg, smul_sub, Finset.sum_neg_distrib, Finset.sum_sub_distrib]
      have hswap :
          (∑ α : Fin 4, ∑ β : Fin 4, PiExc β α • (jwProbeM β * jwBHM α)) =
            ∑ α : Fin 4, ∑ β : Fin 4, PiExc α β • (jwProbeM α * jwBHM β) := by
        rw [Finset.sum_comm]
      rw [hswap, neg_sub]
      simp_rw [← Finset.sum_sub_distrib, ← sub_smul]
    rw [hexp]
    simp only [Fin.sum_univ_four, PiExc, Matrix.of_apply, Fin.val_zero, Fin.val_one, Fin.val_two,
      Fin.isValue, sub_self, zero_smul, add_zero, zero_add]
    have hc1 : -(Complex.I / 2) - Complex.I / 2 = -Complex.I := by ring
    have hc2 : Complex.I / 2 - -(Complex.I / 2) = Complex.I := by ring
    rw [hc1, hc2]
  have hdiag_tot : ∀ i j : Fin 4 × Fin 4,
      P_tot_even i j = if i = j then
        (1 / 2 : ℂ) * (1 + jwGamma5 i.1 i.1 * jwGamma5 i.2 i.2) else 0 := by
    intro i j
    unfold P_tot_even jwGamma5Tot kron4 jwGamma5
    have hg : ∀ a b : Fin 4, a ≠ b → jwGamma5Z a b = ⟨0, 0⟩ := by decide
    by_cases hij : i = j
    · subst hij; simp [Matrix.of_apply]
    · simp only [hij, ↓reduceIte, Matrix.smul_apply, Matrix.add_apply, Matrix.one_apply_ne hij,
        zero_add, Matrix.of_apply, smul_eq_mul]
      by_cases h1 : i.1 = j.1
      · have h2 : i.2 ≠ j.2 := fun h2 => hij (Prod.ext h1 h2)
        simp [GaussZ.toCMat, hg i.2 j.2 h2, GaussZ.toC]
      · simp [GaussZ.toCMat, hg i.1 j.1 h1, GaussZ.toC]
  have hdiag_plus : ∀ i j : Fin 4 × Fin 4,
      P_probe_plus i j = if i = j then (1 / 2 : ℂ) * (1 + jwGamma5 i.1 i.1) else 0 := by
    intro i j
    unfold P_probe_plus jwGamma5Probe kron4 jwGamma5
    have hg : ∀ a b : Fin 4, a ≠ b → jwGamma5Z a b = ⟨0, 0⟩ := by decide
    by_cases hij : i = j
    · subst hij; simp [Matrix.of_apply]
    · simp only [hij, ↓reduceIte, Matrix.smul_apply, Matrix.add_apply, Matrix.one_apply_ne hij,
        zero_add, Matrix.of_apply, smul_eq_mul]
      by_cases h2 : i.2 = j.2
      · have h1 : i.1 ≠ j.1 := fun h => hij (Prod.ext h h2)
        simp [GaussZ.toCMat, hg i.1 j.1 h1, GaussZ.toC]
      · simp [Matrix.one_apply_ne h2]
  have hdiag_minus : ∀ i j : Fin 4 × Fin 4,
      P_probe_minus i j = if i = j then (1 / 2 : ℂ) * (1 - jwGamma5 i.1 i.1) else 0 := by
    intro i j
    unfold P_probe_minus jwGamma5Probe kron4 jwGamma5
    have hg : ∀ a b : Fin 4, a ≠ b → jwGamma5Z a b = ⟨0, 0⟩ := by decide
    by_cases hij : i = j
    · subst hij; simp [Matrix.of_apply]
    · simp only [hij, ↓reduceIte, Matrix.smul_apply, Matrix.sub_apply, Matrix.one_apply_ne hij,
        zero_sub, Matrix.of_apply, smul_eq_mul]
      by_cases h2 : i.2 = j.2
      · have h1 : i.1 ≠ j.1 := fun h => hij (Prod.ext h h2)
        simp [GaussZ.toCMat, hg i.1 j.1 h1, GaussZ.toC]
      · simp [Matrix.one_apply_ne h2]
  have hg0 : jwGamma5 0 0 = 1 := by
    have : jwGamma5Z 0 0 = ⟨1, 0⟩ := by decide
    simp [jwGamma5, GaussZ.toCMat, this, GaussZ.toC]
  have hg1 : jwGamma5 1 1 = -1 := by
    have : jwGamma5Z 1 1 = ⟨-1, 0⟩ := by decide
    simp [jwGamma5, GaussZ.toCMat, this, GaussZ.toC]
  have hg2 : jwGamma5 2 2 = -1 := by
    have : jwGamma5Z 2 2 = ⟨-1, 0⟩ := by decide
    simp [jwGamma5, GaussZ.toCMat, this, GaussZ.toC]
  have hg3 : jwGamma5 3 3 = 1 := by
    have : jwGamma5Z 3 3 = ⟨1, 0⟩ := by decide
    simp [jwGamma5, GaussZ.toCMat, this, GaussZ.toC]
  have hmat_entry :
      (P_probe_minus * P_tot_even * S * P_tot_even * P_probe_plus) ((2 : Fin 4), (1 : Fin 4))
        ((0 : Fin 4), (3 : Fin 4)) = (-2 : ℂ) := by
    set u : Fin 4 × Fin 4 := ((2 : Fin 4), (1 : Fin 4))
    set v : Fin 4 × Fin 4 := ((0 : Fin 4), (3 : Fin 4))
    have hmul_diag_left : ∀ (D M : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ) (i j : Fin 4 × Fin 4),
        (∀ k, k ≠ i → D i k = 0) → (D * M) i j = D i i * M i j := by
      intro D M i j hD
      rw [Matrix.mul_apply, Finset.sum_eq_single i]
      · intro k _ hki; rw [hD k hki, zero_mul]
      · intro hi; exact absurd (Finset.mem_univ i) hi
    have hmul_diag_right : ∀ (M D : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ) (i j : Fin 4 × Fin 4),
        (∀ k, k ≠ j → D k j = 0) → (M * D) i j = M i j * D j j := by
      intro M D i j hD
      rw [Matrix.mul_apply, Finset.sum_eq_single j]
      · intro k _ hkj; rw [hD k hkj, mul_zero]
      · intro hj; exact absurd (Finset.mem_univ j) hj
    have h1 : (P_probe_minus * P_tot_even * S * P_tot_even * P_probe_plus) u v =
        P_probe_minus u u * P_tot_even u u * S u v * P_tot_even v v * P_probe_plus v v := by
      rw [hmul_diag_right _ P_probe_plus u v (fun k hk => by rw [hdiag_plus k v]; simp [hk])]
      rw [hmul_diag_right _ P_tot_even u v (fun k hk => by rw [hdiag_tot k v]; simp [hk])]
      rw [Matrix.mul_assoc P_probe_minus P_tot_even S]
      rw [hmul_diag_left P_probe_minus (P_tot_even * S) u v (fun k hk => by
        rw [hdiag_minus u k]; simp [hk.symm])]
      rw [hmul_diag_left P_tot_even S u v (fun k hk => by
        rw [hdiag_tot u k]; simp [hk.symm])]
      ring
    rw [h1, hdiag_minus u u, hdiag_tot u u, hdiag_tot v v, hdiag_plus v v]
    simp only [↓reduceIte, u, v, hg0, hg1, hg2, hg3]
    have hM0G : (jwM 0 * jwGamma5) 2 0 = (1 : ℂ) := by
      have hz : GaussZ.matMul (jwMZ 0) jwGamma5Z 2 0 = ⟨1, 0⟩ := by decide
      unfold jwM jwGamma5; rw [← GaussZ.toCMat_mul]; simp [GaussZ.toCMat, hz, GaussZ.toC]
    have hM1G : (jwM 1 * jwGamma5) 2 0 = Complex.I := by
      have hz : GaussZ.matMul (jwMZ 1) jwGamma5Z 2 0 = ⟨0, 1⟩ := by decide
      unfold jwM jwGamma5; rw [← GaussZ.toCMat_mul]; simp [GaussZ.toCMat, hz, GaussZ.toC]
    have hM1_13 : jwM 1 1 3 = -Complex.I := by
      have hz : jwMZ 1 1 3 = ⟨0, -1⟩ := by decide
      unfold jwM; simp [GaussZ.toCMat, hz, GaussZ.toC]
    have hM0_13 : jwM 0 1 3 = (1 : ℂ) := by
      have hz : jwMZ 0 1 3 = ⟨1, 0⟩ := by decide
      unfold jwM; simp [GaussZ.toCMat, hz, GaussZ.toC]
    have hSuv : S ((2 : Fin 4), (1 : Fin 4)) ((0 : Fin 4), (3 : Fin 4)) = (-2 : ℂ) := by
      rw [hS_eq]
      unfold jwProbeM jwBHM
      rw [kron4_mul, kron4_mul, Matrix.one_mul, Matrix.one_mul]
      simp only [Matrix.add_apply, Matrix.smul_apply, kron4, Matrix.of_apply, smul_eq_mul,
        hM0G, hM1G, hM1_13, hM0_13]
      have hi : Complex.I ^ 2 = -1 := Complex.I_sq
      linear_combination 2 * hi
    rw [hSuv]
    norm_num
  refine ⟨hcomm_S, hanti_S, hmat_entry, ?_⟩
  intro hz
  have h0 := congrArg (fun M => M ((2 : Fin 4), (1 : Fin 4)) ((0 : Fin 4), (3 : Fin 4))) hz
  rw [hmat_entry] at h0
  norm_num at h0

end OSTQD_SUSY_RCPL
