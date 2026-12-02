import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic

/-!
# OSTQD_SUSY_RCPL.ProcessTensorComb

Formalization of Paper 6 Theorem 5 (Process-Tensor Primitive-Channel Circumvention No-Go,
Two-Way Fresh-vs.-Comb Separation, and Symmetric Forward & Backward Markov-Conditioned
Comb Rigidity Recovery) via pure-integer `ℤ[√2]` reflection into `ℂ`.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_SUSY_RCPL

/-- Pure-integer ring `ℤ[√2]` (`a + b * √2` with `a, b ∈ ℤ`), enabling instant kernel `decide`
for `10 × 10` matrix unitarity and comb identities without rational `gcd` overhead. -/
structure ZSqrt2 where
  a : ℤ
  b : ℤ
  deriving DecidableEq

namespace ZSqrt2

def zero : ZSqrt2 := ⟨0, 0⟩
def one : ZSqrt2 := ⟨1, 0⟩
def sqrt2 : ZSqrt2 := ⟨0, 1⟩
def add (x y : ZSqrt2) : ZSqrt2 := ⟨x.a + y.a, x.b + y.b⟩
def mul (x y : ZSqrt2) : ZSqrt2 := ⟨x.a * y.a + 2 * (x.b * y.b), x.a * y.b + x.b * y.a⟩

noncomputable def toC (x : ZSqrt2) : ℂ :=
  (x.a : ℂ) + (x.b : ℂ) * ((Real.sqrt 2 : ℝ) : ℂ)

private lemma sqrt2_sq :
    (((Real.sqrt 2 : ℝ) : ℂ) * ((Real.sqrt 2 : ℝ) : ℂ)) = (2 : ℂ) := by
  rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
  norm_num

theorem toC_zero : toC zero = 0 := by simp [toC, zero]
theorem toC_one : toC one = 1 := by simp [toC, one]
theorem toC_add (x y : ZSqrt2) : toC (add x y) = toC x + toC y := by
  simp only [toC, add, Int.cast_add]; ring
theorem toC_mul (x y : ZSqrt2) : toC (mul x y) = toC x * toC y := by
  simp only [toC, mul, Int.cast_add, Int.cast_mul, Int.cast_ofNat]
  linear_combination -(x.b : ℂ) * (y.b : ℂ) * sqrt2_sq
theorem toC_star (x : ZSqrt2) : star (toC x) = toC x := by
  simp [toC]

def matMul {m k n : ℕ} (A : Fin m → Fin k → ZSqrt2) (B : Fin k → Fin n → ZSqrt2) :
    Fin m → Fin n → ZSqrt2 :=
  fun i j => (List.finRange k).foldl (fun acc t => add acc (mul (A i t) (B t j))) zero

def matTrans {m n : ℕ} (A : Fin m → Fin n → ZSqrt2) : Fin n → Fin m → ZSqrt2 :=
  fun i j => A j i

noncomputable def toCMat {m n : ℕ} (A : Fin m → Fin n → ZSqrt2) : Matrix (Fin m) (Fin n) ℂ :=
  Matrix.of fun i j => toC (A i j)

lemma foldl_add_toC {α : Type*} (l : List α) (f : α → ZSqrt2) (init : ZSqrt2) :
    toC (l.foldl (fun acc x => add acc (f x)) init) =
      toC init + (l.map (fun x => toC (f x))).sum := by
  induction l generalizing init with
  | nil => simp
  | cons x t ih =>
    simp only [List.foldl_cons, List.map_cons, List.sum_cons, ih, toC_add]
    ring

theorem toCMat_mul {m k n : ℕ} (A : Fin m → Fin k → ZSqrt2) (B : Fin k → Fin n → ZSqrt2) :
    toCMat (matMul A B) = toCMat A * toCMat B := by
  ext i j
  simp only [toCMat, matMul, Matrix.of_apply, Matrix.mul_apply, foldl_add_toC, toC_zero, zero_add]
  rw [← Fin.sum_univ_def]
  refine Finset.sum_congr rfl fun t _ => toC_mul (A i t) (B t j)

theorem toCMat_adj {m n : ℕ} (A : Fin m → Fin n → ZSqrt2) :
    toCMat (matTrans A) = (toCMat A)ᴴ := by
  ext i j; simp [toCMat, matTrans, Matrix.conjTranspose_apply, toC_star]

end ZSqrt2

/-- Scaled integer table `V_dep = √2 • U_dep` over `ℤ[√2]`:
`1/√2 ↦ ⟨1, 0⟩`, `1 ↦ ⟨0, 1⟩`, so `V_depᴴ V_dep = 2 • 1` identically in `ℤ[√2]`! -/
def V_depZ (i j : Fin 10) : ZSqrt2 :=
  match i.val, j.val with
  | 1, 0 => ⟨1, 0⟩
  | 7, 0 => ⟨1, 0⟩
  | 0, 1 => ⟨0, 1⟩
  | 1, 2 => ⟨1, 0⟩
  | 7, 2 => ⟨-1, 0⟩
  | 2, 3 => ⟨0, 1⟩
  | 3, 4 => ⟨1, 0⟩
  | 9, 4 => ⟨-1, 0⟩
  | 3, 5 => ⟨1, 0⟩
  | 9, 5 => ⟨1, 0⟩
  | 4, 6 => ⟨0, 1⟩
  | 5, 7 => ⟨0, 1⟩
  | 8, 8 => ⟨0, 1⟩
  | 6, 9 => ⟨0, 1⟩
  | _, _ => ⟨0, 0⟩

def projS_E5Z (x : Fin 2) (i j : Fin 10) : ZSqrt2 :=
  if i = j ∧ i.val / 5 = x.val then ⟨1, 0⟩ else ⟨0, 0⟩

def embedE5Z (i : Fin 10) (s : Fin 2) : ZSqrt2 :=
  if i.val = 5 * s.val then ⟨1, 0⟩ else ⟨0, 0⟩

def V_dep_krausZ (x : Fin 2) (e : Fin 5) (s' a : Fin 2) : ZSqrt2 :=
  match x.val, e.val, s'.val, a.val with
  | 0, 1, 0, 0 => ⟨1, 0⟩
  | 0, 3, 0, 1 => ⟨1, 0⟩
  | 1, 2, 1, 0 => ⟨1, 0⟩
  | 1, 4, 1, 1 => ⟨1, 0⟩
  | _, _, _, _ => ⟨0, 0⟩

/-- Concrete `10 × 10` witness unitary `U_dep = (1/√2) • V_dep` on `ℂ²_S ⊗ ℂ⁵_E`. -/
noncomputable def U_dep : Matrix (Fin 10) (Fin 10) ℂ :=
  (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • ZSqrt2.toCMat V_depZ

noncomputable def projS_E5 (x : Fin 2) : Matrix (Fin 10) (Fin 10) ℂ := ZSqrt2.toCMat (projS_E5Z x)
noncomputable def embedE5 : Matrix (Fin 10) (Fin 2) ℂ := ZSqrt2.toCMat embedE5Z

noncomputable def U_dep_kraus (x : Fin 2) (e : Fin 5) : Matrix (Fin 2) (Fin 2) ℂ :=
  (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • ZSqrt2.toCMat (V_dep_krausZ x e)

private lemma inv_sqrt2_sq :
    ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (((Real.sqrt 2)⁻¹ : ℝ) : ℂ)) = (1 / 2 : ℂ) := by
  have h : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = (1 / 2 : ℝ) := by
    rw [← mul_inv, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    norm_num
  rw [← Complex.ofReal_mul, h]; norm_num

/-- Exact unitarity `U_depᴴ * U_dep = 1` of the `10 × 10` witness matrix. -/
theorem U_dep_unitary_left : U_depᴴ * U_dep = 1 := by
  have hZ : ∀ i j : Fin 10,
      ZSqrt2.matMul (ZSqrt2.matTrans V_depZ) V_depZ i j =
        if i = j then ⟨2, 0⟩ else ⟨0, 0⟩ := by decide
  unfold U_dep
  rw [Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
    ← ZSqrt2.toCMat_adj, ← ZSqrt2.toCMat_mul]
  have hst : star ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ)) = (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) := by simp
  rw [hst, inv_sqrt2_sq]
  ext i j
  simp only [Matrix.smul_apply, ZSqrt2.toCMat, Matrix.of_apply, smul_eq_mul, hZ i j]
  split_ifs with hij
  · subst hij; simp [ZSqrt2.toC]
  · simp [ZSqrt2.toC, Matrix.one_apply_ne hij]

/-- Exact unitarity `U_dep * U_depᴴ = 1` of the `10 × 10` witness matrix. -/
theorem U_dep_unitary_right : U_dep * U_depᴴ = 1 := by
  have hZ : ∀ i j : Fin 10,
      ZSqrt2.matMul V_depZ (ZSqrt2.matTrans V_depZ) i j =
        if i = j then ⟨2, 0⟩ else ⟨0, 0⟩ := by decide
  unfold U_dep
  rw [Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
    ← ZSqrt2.toCMat_adj, ← ZSqrt2.toCMat_mul]
  have hst : star ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ)) = (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) := by simp
  rw [hst, inv_sqrt2_sq]
  ext i j
  simp only [Matrix.smul_apply, ZSqrt2.toCMat, Matrix.of_apply, smul_eq_mul, hZ i j]
  split_ifs with hij
  · subst hij; simp [ZSqrt2.toC]
  · simp [ZSqrt2.toC, Matrix.one_apply_ne hij]

/-- Exact Stinespring identification: `U_dep_kraus x e s' a = ((P_x ⊗ I_5) U_dep V₀)_{5 s' + e, a}`. -/
theorem U_dep_kraus_eq_stinespring (x : Fin 2) (e : Fin 5) (s' a : Fin 2) :
    U_dep_kraus x e s' a =
      (projS_E5 x * U_dep * embedE5) ⟨5 * s'.val + e.val, by omega⟩ a := by
  have hZ : ∀ x : Fin 2, ∀ e : Fin 5, ∀ s' a : Fin 2,
      V_dep_krausZ x e s' a =
        ZSqrt2.matMul (ZSqrt2.matMul (projS_E5Z x) V_depZ) embedE5Z
          ⟨5 * s'.val + e.val, by omega⟩ a := by decide
  unfold U_dep_kraus projS_E5 U_dep embedE5
  rw [Matrix.mul_smul, Matrix.smul_mul, ← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_mul]
  simp only [Matrix.smul_apply, ZSqrt2.toCMat, Matrix.of_apply, hZ x e s' a]

/-- Exact first-step POVM effects of `U_dep`: `E₀ = E₁ = (1/2) • 1₂`. -/
theorem U_dep_first_step_effects (x : Fin 2) :
    (∑ e : Fin 5, (U_dep_kraus x e)ᴴ * U_dep_kraus x e) =
      ((1 / 2 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)) := by
  have hZ : ∀ x i j : Fin 2,
      (List.finRange 5).foldl (fun acc e =>
        ZSqrt2.add acc (ZSqrt2.matMul (ZSqrt2.matTrans (V_dep_krausZ x e)) (V_dep_krausZ x e) i j))
        ZSqrt2.zero = if i = j then ⟨1, 0⟩ else ⟨0, 0⟩ := by decide
  have hst : star ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ)) = (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) := by simp
  ext i j
  simp only [Matrix.sum_apply, U_dep_kraus, Matrix.conjTranspose_smul, hst, Matrix.smul_mul,
    Matrix.mul_smul, smul_smul, inv_sqrt2_sq, ← ZSqrt2.toCMat_adj, ← ZSqrt2.toCMat_mul,
    Matrix.smul_apply, smul_eq_mul, ← Finset.mul_sum]
  have hfold : (∑ e : Fin 5, ZSqrt2.toCMat
      (ZSqrt2.matMul (ZSqrt2.matTrans (V_dep_krausZ x e)) (V_dep_krausZ x e)) i j) =
      ZSqrt2.toC ((List.finRange 5).foldl (fun acc e =>
        ZSqrt2.add acc (ZSqrt2.matMul (ZSqrt2.matTrans (V_dep_krausZ x e)) (V_dep_krausZ x e) i j))
        ZSqrt2.zero) := by
    rw [ZSqrt2.foldl_add_toC, ZSqrt2.toC_zero, zero_add, ← Fin.sum_univ_def]
    rfl
  rw [hfold, hZ x i j]
  split_ifs with hij
  · subst hij; simp [ZSqrt2.toC]
  · simp [ZSqrt2.toC, Matrix.one_apply_ne hij]

/-- **Primitive-Channel Marginal Identity**:
The first-step reduced channel `Φ₁(ρ)` of `U_dep` is identically the strictly primitive
completely depolarizing channel `(1/2) Tr(ρ) • 1₂`! -/
theorem U_dep_marginal_is_completely_depolarizing (ρ : Matrix (Fin 2) (Fin 2) ℂ) :
    (∑ x : Fin 2, ∑ e : Fin 5, U_dep_kraus x e * ρ * (U_dep_kraus x e)ᴴ) =
      ((1 / 2 : ℂ) * ρ.trace) • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  have hst : star ((((Real.sqrt 2)⁻¹ : ℝ) : ℂ)) = (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) := by simp
  have hpull : (∑ x : Fin 2, ∑ e : Fin 5, U_dep_kraus x e * ρ * (U_dep_kraus x e)ᴴ) =
      (1 / 2 : ℂ) • (∑ x : Fin 2, ∑ e : Fin 5,
        ZSqrt2.toCMat (V_dep_krausZ x e) * ρ * (ZSqrt2.toCMat (V_dep_krausZ x e))ᴴ) := by
    rw [Finset.smul_sum]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.smul_sum]
    refine Finset.sum_congr rfl fun e _ => ?_
    simp only [U_dep_kraus, Matrix.conjTranspose_smul, hst, Matrix.smul_mul, Matrix.mul_smul,
      smul_smul, inv_sqrt2_sq]
  rw [hpull, mul_smul]
  refine congrArg ((1 / 2 : ℂ) • ·) ?_
  set K : Fin 2 → Fin 5 → Matrix (Fin 2) (Fin 2) ℂ := fun x e => ZSqrt2.toCMat (V_dep_krausZ x e)
  have hK00 : K 0 0 = 0 := by
    ext i j
    have h : ∀ i j : Fin 2, V_dep_krausZ 0 0 i j = ⟨0, 0⟩ := by decide
    simp [K, ZSqrt2.toCMat, h i j, ZSqrt2.toC]
  have hK02 : K 0 2 = 0 := by
    ext i j
    have h : ∀ i j : Fin 2, V_dep_krausZ 0 2 i j = ⟨0, 0⟩ := by decide
    simp [K, ZSqrt2.toCMat, h i j, ZSqrt2.toC]
  have hK04 : K 0 4 = 0 := by
    ext i j
    have h : ∀ i j : Fin 2, V_dep_krausZ 0 4 i j = ⟨0, 0⟩ := by decide
    simp [K, ZSqrt2.toCMat, h i j, ZSqrt2.toC]
  have hK10 : K 1 0 = 0 := by
    ext i j
    have h : ∀ i j : Fin 2, V_dep_krausZ 1 0 i j = ⟨0, 0⟩ := by decide
    simp [K, ZSqrt2.toCMat, h i j, ZSqrt2.toC]
  have hK11 : K 1 1 = 0 := by
    ext i j
    have h : ∀ i j : Fin 2, V_dep_krausZ 1 1 i j = ⟨0, 0⟩ := by decide
    simp [K, ZSqrt2.toCMat, h i j, ZSqrt2.toC]
  have hK13 : K 1 3 = 0 := by
    ext i j
    have h : ∀ i j : Fin 2, V_dep_krausZ 1 3 i j = ⟨0, 0⟩ := by decide
    simp [K, ZSqrt2.toCMat, h i j, ZSqrt2.toC]
  have hsum4 : (∑ x : Fin 2, ∑ e : Fin 5, K x e * ρ * (K x e)ᴴ) =
      K 0 1 * ρ * (K 0 1)ᴴ + K 0 3 * ρ * (K 0 3)ᴴ + K 1 2 * ρ * (K 1 2)ᴴ + K 1 4 * ρ * (K 1 4)ᴴ := by
    simp only [Fin.sum_univ_two, Fin.sum_univ_five, hK00, hK02, hK04, hK10, hK11, hK13,
      Matrix.zero_mul, Matrix.conjTranspose_zero, Matrix.mul_zero, zero_add, add_zero]
    abel
  rw [hsum4]
  have hE01 : ∀ i j : Fin 2, (K 0 1 * ρ * (K 0 1)ᴴ) i j = if i = 0 ∧ j = 0 then ρ 0 0 else 0 := by
    intro i j; rw [Matrix.mul_apply, Fin.sum_univ_two]
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;> simp [K, ZSqrt2.toCMat, V_dep_krausZ, ZSqrt2.toC]
  have hE03 : ∀ i j : Fin 2, (K 0 3 * ρ * (K 0 3)ᴴ) i j = if i = 0 ∧ j = 0 then ρ 1 1 else 0 := by
    intro i j; rw [Matrix.mul_apply, Fin.sum_univ_two]
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;> simp [K, ZSqrt2.toCMat, V_dep_krausZ, ZSqrt2.toC]
  have hE12 : ∀ i j : Fin 2, (K 1 2 * ρ * (K 1 2)ᴴ) i j = if i = 1 ∧ j = 1 then ρ 0 0 else 0 := by
    intro i j; rw [Matrix.mul_apply, Fin.sum_univ_two]
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;> simp [K, ZSqrt2.toCMat, V_dep_krausZ, ZSqrt2.toC]
  have hE14 : ∀ i j : Fin 2, (K 1 4 * ρ * (K 1 4)ᴴ) i j = if i = 1 ∧ j = 1 then ρ 1 1 else 0 := by
    intro i j; rw [Matrix.mul_apply, Fin.sum_univ_two]
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
    fin_cases i <;> fin_cases j <;> simp [K, ZSqrt2.toCMat, V_dep_krausZ, ZSqrt2.toC]
  ext i j
  simp only [Matrix.add_apply, hE01, hE03, hE12, hE14, Matrix.smul_apply, smul_eq_mul,
    Matrix.trace, Matrix.diag, Fin.sum_univ_two]
  fin_cases i <;> fin_cases j <;> simp

/-- **Fresh-Bath Contradiction of `U_dep`**: `fresh_dF = fresh_dB = 1/2`. -/
theorem U_dep_fresh_cross_branch (x : Fin 2) :
    (∑ e : Fin 5, (U_dep_kraus x e)ᴴ *
      ((1 / 2 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)) * U_dep_kraus x e) =
      (1 / 2 : ℂ) • ((1 / 2 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)) := by
  rw [show (∑ e : Fin 5, (U_dep_kraus x e)ᴴ *
      ((1 / 2 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)) * U_dep_kraus x e) =
      (1 / 2 : ℂ) • (∑ e : Fin 5, (U_dep_kraus x e)ᴴ * U_dep_kraus x e) by
    simp [Finset.smul_sum]]
  rw [U_dep_first_step_effects x]

/-- **Exact Retained-Bath Bidirectional Zero-Contradiction of `U_dep`**:
`(P_y ⊗ I₅) U_dep (P_x ⊗ I₅) U_dep V₀ = 0` identically for all `x ≠ y` (`comb_dF = comb_dB = 0`)! -/
theorem U_dep_retained_comb_zero_contradiction (x y : Fin 2) (hxy : x ≠ y) :
    projS_E5 y * U_dep * projS_E5 x * U_dep * embedE5 = 0 := by
  have hZ : ∀ x y : Fin 2, x ≠ y → ∀ i : Fin 10, ∀ a : Fin 2,
      ZSqrt2.matMul
        (ZSqrt2.matMul (projS_E5Z y) V_depZ)
        (ZSqrt2.matMul (ZSqrt2.matMul (projS_E5Z x) V_depZ) embedE5Z) i a =
        ⟨0, 0⟩ := by decide
  unfold projS_E5 U_dep embedE5
  simp only [Matrix.mul_smul, Matrix.smul_mul, smul_smul]
  have hassoc : ZSqrt2.toCMat (projS_E5Z y) * ZSqrt2.toCMat V_depZ *
      ZSqrt2.toCMat (projS_E5Z x) * ZSqrt2.toCMat V_depZ * ZSqrt2.toCMat embedE5Z =
      (ZSqrt2.toCMat (projS_E5Z y) * ZSqrt2.toCMat V_depZ) *
      (ZSqrt2.toCMat (projS_E5Z x) * ZSqrt2.toCMat V_depZ * ZSqrt2.toCMat embedE5Z) := by
    simp only [Matrix.mul_assoc]
  rw [hassoc, ← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_mul]
  have hz : ZSqrt2.toCMat
      (ZSqrt2.matMul (ZSqrt2.matMul (projS_E5Z y) V_depZ)
        (ZSqrt2.matMul (ZSqrt2.matMul (projS_E5Z x) V_depZ) embedE5Z)) = 0 := by
    ext i a; simp [ZSqrt2.toCMat, hZ x y hxy i a, ZSqrt2.toC]
  rw [hz, smul_zero]

/-- Concrete `4 × 4` 4-cycle permutation unitary `U_backflow` on `ℂ²_S ⊗ ℂ²_E`. -/
def U_backflowZ (i j : Fin 4) : ZSqrt2 :=
  match i.val, j.val with
  | 1, 0 => ⟨1, 0⟩
  | 2, 1 => ⟨1, 0⟩
  | 3, 2 => ⟨1, 0⟩
  | 0, 3 => ⟨1, 0⟩
  | _, _ => ⟨0, 0⟩

def projS_E2Z (x : Fin 2) (i j : Fin 4) : ZSqrt2 :=
  if i = j ∧ i.val / 2 = x.val then ⟨1, 0⟩ else ⟨0, 0⟩

def embedE2Z (i : Fin 4) (s : Fin 2) : ZSqrt2 :=
  if i.val = 2 * s.val then ⟨1, 0⟩ else ⟨0, 0⟩

noncomputable def U_backflow : Matrix (Fin 4) (Fin 4) ℂ := ZSqrt2.toCMat U_backflowZ
noncomputable def projS_E2 (x : Fin 2) : Matrix (Fin 4) (Fin 4) ℂ := ZSqrt2.toCMat (projS_E2Z x)
noncomputable def embedE2 : Matrix (Fin 4) (Fin 2) ℂ := ZSqrt2.toCMat embedE2Z

theorem U_backflow_unitary : U_backflowᴴ * U_backflow = 1 := by
  have hZ : ∀ i j : Fin 4,
      ZSqrt2.matMul (ZSqrt2.matTrans U_backflowZ) U_backflowZ i j =
        if i = j then ⟨1, 0⟩ else ⟨0, 0⟩ := by decide
  unfold U_backflow
  rw [← ZSqrt2.toCMat_adj, ← ZSqrt2.toCMat_mul]
  ext i j
  simp only [ZSqrt2.toCMat, Matrix.of_apply, hZ i j]
  split_ifs with hij
  · subst hij; simp [ZSqrt2.toC]
  · simp [ZSqrt2.toC, Matrix.one_apply_ne hij]

/-- **Converse Separation (`fresh = 0`, `comb = 1`) on `U_backflow`**. -/
theorem U_backflow_fresh_zero_comb_one (x : Fin 2) :
    (projS_E2 x * U_backflow * embedE2)ᴴ * (projS_E2 x * U_backflow * embedE2) =
      Matrix.diagonal (fun s : Fin 2 => if s = x then (1 : ℂ) else 0) ∧
    projS_E2 x * U_backflow * projS_E2 x * U_backflow * embedE2 = 0 := by
  have hZ1 : ∀ x i j : Fin 2,
      ZSqrt2.matMul
        (ZSqrt2.matTrans (ZSqrt2.matMul (ZSqrt2.matMul (projS_E2Z x) U_backflowZ) embedE2Z))
        (ZSqrt2.matMul (ZSqrt2.matMul (projS_E2Z x) U_backflowZ) embedE2Z) i j =
        if i = j ∧ i = x then ⟨1, 0⟩ else ⟨0, 0⟩ := by decide
  have hZ2 : ∀ x : Fin 2, ∀ i : Fin 4, ∀ a : Fin 2,
      ZSqrt2.matMul
        (ZSqrt2.matMul (projS_E2Z x) U_backflowZ)
        (ZSqrt2.matMul (ZSqrt2.matMul (projS_E2Z x) U_backflowZ) embedE2Z) i a =
        ⟨0, 0⟩ := by decide
  unfold projS_E2 U_backflow embedE2
  constructor
  · rw [← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_adj, ← ZSqrt2.toCMat_mul]
    ext i j
    simp only [ZSqrt2.toCMat, Matrix.of_apply, hZ1 x i j]
    by_cases hij : i = j
    · subst hij
      by_cases hix : i = x <;> simp [hix, ZSqrt2.toC]
    · simp [hij, ZSqrt2.toC]
  · have hassoc : ZSqrt2.toCMat (projS_E2Z x) * ZSqrt2.toCMat U_backflowZ *
        ZSqrt2.toCMat (projS_E2Z x) * ZSqrt2.toCMat U_backflowZ * ZSqrt2.toCMat embedE2Z =
        (ZSqrt2.toCMat (projS_E2Z x) * ZSqrt2.toCMat U_backflowZ) *
        (ZSqrt2.toCMat (projS_E2Z x) * ZSqrt2.toCMat U_backflowZ * ZSqrt2.toCMat embedE2Z) := by
      simp only [Matrix.mul_assoc]
    rw [hassoc]
    simp only [← ZSqrt2.toCMat_mul]
    ext i a
    simp [ZSqrt2.toCMat, hZ2 x i a, ZSqrt2.toC]

/-- **Direct Fresh-Bath Zero-Contradiction Corollary for `U_backflow`**:
For `x ≠ y`, the single-step Stinespring operators `V_x = (P_x ⊗ I₂) U_backflow (I₂ ⊗ |0⟩)`
have mutually orthogonal Kraus outputs and sharp orthogonal effects `E_x = |x⟩⟨x|`, so the
single-step fresh-bath cross-branch Heisenberg operator `∑_e K_{x,e}ᴴ E_y K_{x,e} = 0`
vanishes identically (`δ_F^fresh = δ_B^fresh = 0`). -/
noncomputable def U_backflow_kraus (x e : Fin 2) : Matrix (Fin 2) (Fin 2) ℂ :=
  Matrix.of fun s' s => (projS_E2 x * U_backflow * embedE2) ⟨2 * s'.val + e.val, by omega⟩ s

theorem U_backflow_fresh_zero_contradiction (x y : Fin 2) (hxy : x ≠ y) :
    (∑ e : Fin 2, (U_backflow_kraus x e)ᴴ *
      Matrix.diagonal (fun s : Fin 2 => if s = y then (1 : ℂ) else 0) *
      U_backflow_kraus x e) = 0 := by
  have hZ : ∀ x : Fin 2, ∀ i : Fin 4, ∀ s : Fin 2,
      ZSqrt2.matMul (ZSqrt2.matMul (projS_E2Z x) U_backflowZ) embedE2Z i s =
        if i.val = 2 * x.val + 1 ∧ s = x then ⟨1, 0⟩ else ⟨0, 0⟩ := by decide
  have hK : ∀ x e : Fin 2, ∀ s' s : Fin 2,
      U_backflow_kraus x e s' s = if s' = x ∧ e = 1 ∧ s = x then (1 : ℂ) else 0 := by
    intro x e s' s
    unfold U_backflow_kraus projS_E2 U_backflow embedE2
    rw [← ZSqrt2.toCMat_mul, ← ZSqrt2.toCMat_mul]
    simp only [Matrix.of_apply, ZSqrt2.toCMat, hZ x ⟨2 * s'.val + e.val, by omega⟩ s]
    fin_cases x <;> fin_cases e <;> fin_cases s' <;> fin_cases s <;> simp [ZSqrt2.toC]
  ext i j
  simp only [Matrix.sum_apply, Fin.sum_univ_two, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Matrix.diagonal_apply, Matrix.zero_apply, hK]
  fin_cases x <;> fin_cases y <;> fin_cases i <;> fin_cases j <;>
    simp_all [Fin.ext_iff]

/-- **Symmetric Forward & Backward Markov-Conditioned Comb Rigidity Recovery**. -/
theorem markov_conditioned_comb_recovery_forward_and_backward {d : ℕ}
    (A_fresh A_comb E : Matrix (Fin d) (Fin d) ℂ)
    (δ_comb μ_rel : ℝ)
    (hComb : ∀ v : Fin d → ℂ,
      (dotProduct (star v) (A_comb.mulVec v)).re ≤
        δ_comb * (dotProduct (star v) (E.mulVec v)).re)
    (hMem : ∀ v : Fin d → ℂ,
      |(dotProduct (star v) ((A_comb - A_fresh).mulVec v)).re| ≤
        μ_rel * (dotProduct (star v) (E.mulVec v)).re) :
    ∀ v : Fin d → ℂ,
      (dotProduct (star v) (A_fresh.mulVec v)).re ≤
        (δ_comb + μ_rel) * (dotProduct (star v) (E.mulVec v)).re := by
  intro v
  have hdiff : (dotProduct (star v) ((A_comb - A_fresh).mulVec v)).re =
      (dotProduct (star v) (A_comb.mulVec v)).re -
        (dotProduct (star v) (A_fresh.mulVec v)).re := by
    rw [Matrix.sub_mulVec, dotProduct_sub, Complex.sub_re]
  have hm := hMem v
  rw [hdiff] at hm
  have h1 := (abs_le.mp hm).1
  have hc := hComb v
  linarith

/-- Exact saturation of forward & backward Markov-conditioned recovery along bath-reset
interpolation `p ∈ [0, 1]` on `U_dep`. -/
theorem bath_reset_interpolation_exact_saturation {c p : ℝ} (hc : 0 ≤ c) (hp1 : p ≤ 1) :
    (c * p) + |c * p - c| = c := by
  have hle : c * p - c ≤ 0 := by nlinarith
  rw [abs_of_nonpos hle]
  ring

/-- **Memory-Conditioned Retained-Bath Comb Full-Rank Obstruction**:
For a full-rank effect `E` with minimal eigenvalue `λ ∈ (0, 1)` attained on unit vector `u`
(`⟨u, E u⟩ = λ`), fresh-bath backward lower bound `λ (1 - λ) ≤ ⟨u, B_fresh u⟩` (from the
fresh-bath full-rank obstruction), and fresh forward floor `λ ≤ δ_F_fresh`:
under two-sided relative comb-memory bounds `|⟨u, (B_comb - B_fresh) u⟩| ≤ μ_B ⟨u, E u⟩`
and `δ_F_fresh ≤ δ_F_comb + μ_F`, with retained-comb self-branch bound `⟨u, A_xx_comb u⟩ ≤ ⟨u, E u⟩`
and `0 ≤ ⟨u, A_xx_comb u⟩`:
1. `max 0 (1 - λ - μ_B) ≤ δ_B_comb`,
2. `1 ≤ δ_F_comb + δ_B_comb + μ_F + μ_B`,
3. Whenever `0 < 1 - λ - μ_B`, the comb backward likelihood-ratio error obeys
   `(1 - λ - μ_B) / (2 - λ - μ_B) ≤ ⟨u, B_comb u⟩ / (⟨u, A_xx_comb u⟩ + ⟨u, B_comb u⟩)`.
Note that on `U_dep` (`λ = 1/2`, `μ_B = 1/2`), `1 - λ - μ_B = 0`, consistently permitting
`δ_B_comb = η_B_comb = 0` for a full-rank retained-bath comb. -/
theorem memory_conditioned_comb_full_rank_obstruction {d : ℕ}
    (E B_fresh B_comb A_xx_comb : Matrix (Fin d) (Fin d) ℂ)
    (u : Fin d → ℂ)
    {lam δ_F_fresh δ_F_comb δ_B_comb μ_F μ_B : ℝ}
    (hL0 : 0 < lam) (_hL1 : lam < 1) (hδB_nn : 0 ≤ δ_B_comb)
    (hu_E : (dotProduct (star u) (E.mulVec u)).re = lam)
    (hFresh_F : lam ≤ δ_F_fresh)
    (hFresh_B : lam * (1 - lam) ≤ (dotProduct (star u) (B_fresh.mulVec u)).re)
    (hMem_F : δ_F_fresh ≤ δ_F_comb + μ_F)
    (hMem_B : |(dotProduct (star u) ((B_comb - B_fresh).mulVec u)).re| ≤
      μ_B * (dotProduct (star u) (E.mulVec u)).re)
    (hComb_B : (dotProduct (star u) (B_comb.mulVec u)).re ≤
      δ_B_comb * (dotProduct (star u) (E.mulVec u)).re)
    (hSelf_nn : 0 ≤ (dotProduct (star u) (A_xx_comb.mulVec u)).re)
    (hSelf_le : (dotProduct (star u) (A_xx_comb.mulVec u)).re ≤
      (dotProduct (star u) (E.mulVec u)).re) :
    max 0 (1 - lam - μ_B) ≤ δ_B_comb ∧
    1 ≤ δ_F_comb + δ_B_comb + μ_F + μ_B ∧
    (0 < 1 - lam - μ_B →
      (1 - lam - μ_B) / (2 - lam - μ_B) ≤
        (dotProduct (star u) (B_comb.mulVec u)).re /
        ((dotProduct (star u) (A_xx_comb.mulVec u)).re +
          (dotProduct (star u) (B_comb.mulVec u)).re)) := by
  have hdiff : (dotProduct (star u) ((B_comb - B_fresh).mulVec u)).re =
      (dotProduct (star u) (B_comb.mulVec u)).re -
        (dotProduct (star u) (B_fresh.mulVec u)).re := by
    rw [Matrix.sub_mulVec, dotProduct_sub, Complex.sub_re]
  rw [hdiff, hu_E] at hMem_B
  rw [hu_E] at hComb_B hSelf_le
  have hB_ge : lam * (1 - lam - μ_B) ≤ (dotProduct (star u) (B_comb.mulVec u)).re := by
    have h1 := (abs_le.mp hMem_B).1
    nlinarith
  have h1m_le : 1 - lam - μ_B ≤ δ_B_comb := by nlinarith
  refine ⟨max_le hδB_nn h1m_le, by linarith, fun hc_pos => ?_⟩
  set c : ℝ := 1 - lam - μ_B
  set b : ℝ := (dotProduct (star u) (B_comb.mulVec u)).re
  set s : ℝ := (dotProduct (star u) (A_xx_comb.mulVec u)).re
  have hb_pos : 0 < b := lt_of_lt_of_le (mul_pos hL0 hc_pos) hB_ge
  have hden_pos : 0 < s + b := by linarith
  have h1c_pos : 0 < 1 + c := by linarith
  have h2eq : 2 - lam - μ_B = 1 + c := by simp only [c]; ring
  rw [h2eq, div_le_div_iff₀ h1c_pos hden_pos]
  nlinarith

end OSTQD_SUSY_RCPL
