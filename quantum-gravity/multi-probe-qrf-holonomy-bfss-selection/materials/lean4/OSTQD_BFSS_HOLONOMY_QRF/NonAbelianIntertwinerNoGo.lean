import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Tactic

/-!
# OSTQD_BFSS_HOLONOMY_QRF.NonAbelianIntertwinerNoGo

Machine-checked formalization of irreducible non-Abelian gauge-intertwiner moduli:

1. **Abstract Schur-Commutant Local Invisibility Theorem on Tensor-Factor Embedding `ℳ ⊗ ℐ`**:
   - Every local observable `A ⊗ₖ 1_ℐ` commutes with every intertwiner rotation `1_ℳ ⊗ₖ U_ℐ`.
   - Every single-party local POVM statistic `Tr((E ⊗ₖ 1_ℐ) (1 ⊗ₖ U_ℐ) ρ (1 ⊗ₖ U_ℐ)ᴴ)`,
     the reduced state `Tr_ℐ((1 ⊗ₖ U_ℐ) ρ (1 ⊗ₖ U_ℐ)ᴴ)`, and every frame-free locally gauge-invariant
     separable observable `Tr((∑_k (A_k ⊗ₖ B_k) ⊗ₖ 1_ℐ) ρ_U)` (i.e., tensor-factor intertwiner
     embeddings acting trivially as `1_ℐ` on `ℐ`, NOT arbitrary shared-reference-frame LOCC)
     are strictly invariant over the entire continuous group `U(dim ℐ)`.
2. **Exact Concrete `SU(3)` `8 ⊗ 8 ⊗ 8` Witness** (via pure-integer `ℤ[√3]` reflection):
   - Directly certifies the scaled structure constants `f6 = 6 f_{ABC}` and `d6 = 6 d_{ABC}`
     against the `3 × 3` Gell-Mann generators `T^A` (`Tr(T^A T^B) = (1/2) δ^{AB}`,
     `[T^A, T^B] = i f_{ABC} T^C`, `{T^A, T^B} = (1/3) δ^{AB} I + d_{ABC} T^C`).
   - Proves exact normalizations `∑ f_{ABC}² = 24`, `∑ d_{ABC}² = 40/3`, orthogonality
     `∑ f_{ABC} d_{ABC} = 0`, exact `SU(3)` Gauss-singlet invariance `(L_0^E + L_1^E + L_2^E)|f⟩ = 0`
     and `(L_0^E + L_1^E + L_2^E)|d⟩ = 0`, and opposite `S_2` swap parities
     `W_{12}|f⟩ = -|f⟩`, `W_{12}|d⟩ = +|d⟩`.
   - Proves the exact 512-dimensional bilocal operator action and `2 × 2` matrix identities
     in the orthonormal `{|f⟩, |d⟩}` basis for the `(1, 2)` slot embedding `1_0 ⊗ O_{12}`
     (by `S_3` slot symmetry — total antisymmetry of `f_{ABC}` and total symmetry of `d_{ABC}` —
     any chosen pair of slots gives identical `O_{TT}`/`O_{DD}` eigenvalues and `O_{TD}` up to sign):
       * `O_{TT} = ∑_E 1_0 ⊗ T_1^E ⊗ T_2^E = -(3/2) I_2` (completely blind to `|f⟩` vs `|d⟩`),
       * `O_{DD} = ∑_E 1_0 ⊗ D_1^E ⊗ D_2^E = diag(5/6, -1/2)` (strictly separating `|f⟩` and `|d⟩`),
       * `O_{TD} = (1/2) ∑_E 1_0 ⊗ (T_1^E ⊗ D_2^E - D_1^E ⊗ T_2^E)` maps `d ↦ (5i/6) f`, `f ↦ -(3i/2) d`
         (`-(√5/2) σ_y` on `{|f⟩, |d⟩}`).
     (The fourth commutator observable `O_{comm} = i [O_{DD}, O_{TD}] = -(2√5/3) σ_x` on `{|f⟩, |d⟩}`
     completing full Bloch-sphere tomography is verified at full 512D matrix precision in
     `python/mod1_multiprobe_qrf_clock.py` rather than in this Lean module.)
-/

open scoped BigOperators Matrix Kronecker
open Complex Matrix

namespace OSTQD_BFSS_HOLONOMY_QRF

/-! ### Part 1: Abstract Schur-Commutant Local & Tensor-Factor Intertwiner Invisibility on `ℳ ⊗ ℐ` -/

/-- Every local operator `A ⊗ₖ 1_ℐ` commutes with every intertwiner rotation `1_ℳ ⊗ₖ U_ℐ`. -/
theorem schur_local_intertwiner_commutes {α β : Type*} [Fintype α] [DecidableEq α]
    [Fintype β] [DecidableEq β]
    (A : Matrix α α ℂ) (U : Matrix β β ℂ) :
    (A ⊗ₖ (1 : Matrix β β ℂ)) * ((1 : Matrix α α ℂ) ⊗ₖ U) =
      ((1 : Matrix α α ℂ) ⊗ₖ U) * (A ⊗ₖ (1 : Matrix β β ℂ)) := by
  rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul]
  simp

/-- **Abstract Schur-Commutant Local POVM Invisibility Theorem**:
    For ANY unitary `U_ℐ` on the intertwiner space `ℐ` (`U_ℐᴴ * U_ℐ = 1`),
    ANY state `ρ` on `ℳ ⊗ ℐ`, and ANY local POVM effect `E` on `ℳ`, the outcome probability
    `Tr((E ⊗ₖ 1_ℐ) (1_ℳ ⊗ₖ U_ℐ) ρ (1_ℳ ⊗ₖ U_ℐ)ᴴ)` is strictly invariant over `U(dim ℐ)`. -/
theorem schur_local_povm_invariance {α β : Type*} [Fintype α] [DecidableEq α]
    [Fintype β] [DecidableEq β]
    (E : Matrix α α ℂ)
    (ρ : Matrix (α × β) (α × β) ℂ)
    (U : Matrix β β ℂ)
    (hU : Uᴴ * U = 1) :
    let W : Matrix (α × β) (α × β) ℂ := (1 : Matrix α α ℂ) ⊗ₖ U
    Matrix.trace ((E ⊗ₖ (1 : Matrix β β ℂ)) * (W * ρ * Wᴴ)) =
      Matrix.trace ((E ⊗ₖ (1 : Matrix β β ℂ)) * ρ) := by
  intro W
  have hWhW : Wᴴ * W = 1 := by
    change ((1 : Matrix α α ℂ) ⊗ₖ U)ᴴ * ((1 : Matrix α α ℂ) ⊗ₖ U) = 1
    rw [Matrix.conjTranspose_kronecker, Matrix.conjTranspose_one, ← Matrix.mul_kronecker_mul,
      Matrix.one_mul, hU, Matrix.one_kronecker_one]
  calc Matrix.trace ((E ⊗ₖ (1 : Matrix β β ℂ)) * (W * ρ * Wᴴ))
      = Matrix.trace (((E ⊗ₖ (1 : Matrix β β ℂ)) * W * ρ) * Wᴴ) := by
        simp [Matrix.mul_assoc]
    _ = Matrix.trace (Wᴴ * ((E ⊗ₖ (1 : Matrix β β ℂ)) * W * ρ)) := Matrix.trace_mul_comm _ _
    _ = Matrix.trace (Wᴴ * (W * (E ⊗ₖ (1 : Matrix β β ℂ)) * ρ)) := by
        rw [schur_local_intertwiner_commutes E U]
    _ = Matrix.trace ((Wᴴ * W) * ((E ⊗ₖ (1 : Matrix β β ℂ)) * ρ)) := by
        simp [Matrix.mul_assoc]
    _ = Matrix.trace ((E ⊗ₖ (1 : Matrix β β ℂ)) * ρ) := by
        rw [hWhW, Matrix.one_mul]

/-- Partial trace over the intertwiner multiplicity space `ℐ`. -/
def partialTraceI {α β : Type*} [Fintype β]
    (ρ : Matrix (α × β) (α × β) ℂ) : Matrix α α ℂ :=
  fun i j => ∑ k : β, ρ (i, k) (j, k)

/-- **Reduced-State Intertwiner Invisibility**:
    The reduced density matrix `Tr_ℐ((1 ⊗ₖ U_ℐ) ρ (1 ⊗ₖ U_ℐ)ᴴ)` on `ℳ` is identically equal
    to `Tr_ℐ(ρ)` for EVERY unitary `U_ℐ ∈ U(dim ℐ)`. -/
theorem schur_partial_trace_intertwiner_invariance {α β : Type*} [Fintype α] [DecidableEq α]
    [Fintype β] [DecidableEq β]
    (ρ : Matrix (α × β) (α × β) ℂ)
    (U : Matrix β β ℂ)
    (hU : Uᴴ * U = 1) :
    let W : Matrix (α × β) (α × β) ℂ := (1 : Matrix α α ℂ) ⊗ₖ U
    partialTraceI (W * ρ * Wᴴ) = partialTraceI ρ := by
  intro W
  ext i j
  unfold partialTraceI
  have hcol : ∀ a b : β, ∑ k : β, star (U k b) * U k a = if b = a then 1 else 0 := by
    intro a b
    have h := congr_fun (congr_fun hU b) a
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] at h
    exact h
  have hentry : ∀ k : β,
      (W * ρ * Wᴴ) (i, k) (j, k) =
        ∑ a : β, ∑ b : β, U k a * ρ (i, a) (j, b) * star (U k b) := by
    intro k
    have hstar_ite : ∀ p : α, star (if j = p then (1 : ℂ) else 0) = if j = p then 1 else 0 := by
      intro p; by_cases h : j = p <;> simp [h]
    simp only [W, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply,
      Matrix.one_apply, Fintype.sum_prod_type, star_mul', hstar_ite]
    have h1 : ∀ p : α, ∀ b : β,
        (∑ x : α, ∑ a : β, (if i = x then (1 : ℂ) else 0) * U k a * ρ (x, a) (p, b)) *
          ((if j = p then (1 : ℂ) else 0) * star (U k b)) =
        (if j = p then (1 : ℂ) else 0) *
          ∑ a : β, U k a * ρ (i, a) (p, b) * star (U k b) := by
      intro p b
      have hinner : (∑ x : α, ∑ a : β,
          (if i = x then (1 : ℂ) else 0) * U k a * ρ (x, a) (p, b)) =
          ∑ a : β, U k a * ρ (i, a) (p, b) := by
        rw [Finset.sum_eq_single i]
        · refine Finset.sum_congr rfl fun a _ => by simp
        · intro x _ hx; exact Finset.sum_eq_zero fun a _ => by simp [Ne.symm hx]
        · intro h; exact absurd (Finset.mem_univ _) h
      rw [hinner, Finset.mul_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl fun a _ => by ring
    calc ∑ p : α, ∑ b : β,
            (∑ x : α, ∑ a : β,
              (if i = x then (1 : ℂ) else 0) * U k a * ρ (x, a) (p, b)) *
              ((if j = p then (1 : ℂ) else 0) * star (U k b))
        = ∑ p : α, ∑ b : β,
            (if j = p then (1 : ℂ) else 0) * ∑ a : β, U k a * ρ (i, a) (p, b) * star (U k b) :=
          Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun b _ => h1 p b
      _ = ∑ b : β, ∑ a : β, U k a * ρ (i, a) (j, b) * star (U k b) := by
          rw [Finset.sum_eq_single j]
          · refine Finset.sum_congr rfl fun b _ => by simp
          · intro p _ hp; exact Finset.sum_eq_zero fun b _ => by simp [Ne.symm hp]
          · intro h; exact absurd (Finset.mem_univ _) h
      _ = ∑ a : β, ∑ b : β, U k a * ρ (i, a) (j, b) * star (U k b) := Finset.sum_comm
  calc ∑ k : β, (W * ρ * Wᴴ) (i, k) (j, k)
      = ∑ k : β, ∑ a : β, ∑ b : β, U k a * ρ (i, a) (j, b) * star (U k b) :=
        Finset.sum_congr rfl fun k _ => hentry k
    _ = ∑ a : β, ∑ b : β, (∑ k : β, star (U k b) * U k a) * ρ (i, a) (j, b) := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun b _ => ?_
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun k _ => by ring
    _ = ∑ a : β, ∑ b : β, (if b = a then (1 : ℂ) else 0) * ρ (i, a) (j, b) := by
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by rw [hcol a b]
    _ = ∑ a : β, ρ (i, a) (j, a) := by
        refine Finset.sum_congr rfl fun a _ => by simp

/-- **Frame-Free Separable / Tensor-Factor Intertwiner-Embedding Invisibility**:
    Scope: applies to tensor-factor intertwiner embeddings `(ℳ_1 ⊗ ℳ_2) ⊗ ℐ` and finite
    separable / frame-free locally gauge-invariant observables of the form `∑_r (A_r ⊗ₖ B_r) ⊗ₖ 1_ℐ`
    acting trivially on the intertwiner multiplicity factor `ℐ` (NOT arbitrary shared-frame LOCC
    protocols that exploit a pre-shared non-Abelian reference frame). Every such statistic is
    strictly invariant under all intertwiner unitaries `U_ℐ ∈ U(dim ℐ)`. -/
theorem schur_locc_separable_invariance {d1 d2 dI m : ℕ}
    (A : Fin m → Matrix (Fin d1) (Fin d1) ℂ)
    (B : Fin m → Matrix (Fin d2) (Fin d2) ℂ)
    (ρ : Matrix ((Fin d1 × Fin d2) × Fin dI) ((Fin d1 × Fin d2) × Fin dI) ℂ)
    (U : Matrix (Fin dI) (Fin dI) ℂ)
    (hU : Uᴴ * U = 1) :
    let W : Matrix ((Fin d1 × Fin d2) × Fin dI) ((Fin d1 × Fin d2) × Fin dI) ℂ :=
      (1 : Matrix (Fin d1 × Fin d2) (Fin d1 × Fin d2) ℂ) ⊗ₖ U
    let E_locc : Matrix ((Fin d1 × Fin d2) × Fin dI) ((Fin d1 × Fin d2) × Fin dI) ℂ :=
      ∑ r : Fin m, (A r ⊗ₖ B r) ⊗ₖ (1 : Matrix (Fin dI) (Fin dI) ℂ)
    Matrix.trace (E_locc * (W * ρ * Wᴴ)) = Matrix.trace (E_locc * ρ) := by
  intro W E_locc
  have hsum : E_locc = (∑ r : Fin m, A r ⊗ₖ B r) ⊗ₖ (1 : Matrix (Fin dI) (Fin dI) ℂ) := by
    ext ⟨p, a⟩ ⟨q, b⟩
    simp [E_locc, Matrix.kroneckerMap_apply, Finset.sum_mul]
  rw [hsum]
  exact schur_local_povm_invariance (∑ r : Fin m, A r ⊗ₖ B r) ρ U hU

/-! ### Part 2: Exact Concrete `SU(3)` `8 ⊗ 8 ⊗ 8` Witness via Sparse `ℤ[√3]` Kernel Reflection -/

/-- Exact integer ring `ℤ[√3]` (`a + b √3` with `a, b ∈ ℤ`). -/
structure ZSqrt3 where
  a : ℤ
  b : ℤ
  deriving DecidableEq, Repr

namespace ZSqrt3

def zero : ZSqrt3 := ⟨0, 0⟩
def one : ZSqrt3 := ⟨1, 0⟩
def add (x y : ZSqrt3) : ZSqrt3 := ⟨x.a + y.a, x.b + y.b⟩
def neg (x : ZSqrt3) : ZSqrt3 := ⟨-x.a, -x.b⟩
def sub (x y : ZSqrt3) : ZSqrt3 := ⟨x.a - y.a, x.b - y.b⟩
def mul (x y : ZSqrt3) : ZSqrt3 := ⟨x.a * y.a + 3 * x.b * y.b, x.a * y.b + x.b * y.a⟩

instance : Zero ZSqrt3 := ⟨zero⟩
instance : One ZSqrt3 := ⟨one⟩
instance : Add ZSqrt3 := ⟨add⟩
instance : Neg ZSqrt3 := ⟨neg⟩
instance : Sub ZSqrt3 := ⟨sub⟩
instance : Mul ZSqrt3 := ⟨mul⟩

noncomputable def toReal (x : ZSqrt3) : ℝ := (x.a : ℝ) + (x.b : ℝ) * Real.sqrt 3

private lemma toReal_zero : toReal 0 = 0 := by
  change ((0 : ℤ) : ℝ) + ((0 : ℤ) : ℝ) * Real.sqrt 3 = 0; simp

private lemma toReal_add (x y : ZSqrt3) : toReal (x + y) = toReal x + toReal y := by
  change ((x.a + y.a : ℤ) : ℝ) + ((x.b + y.b : ℤ) : ℝ) * Real.sqrt 3 =
    ((x.a : ℝ) + (x.b : ℝ) * Real.sqrt 3) + ((y.a : ℝ) + (y.b : ℝ) * Real.sqrt 3)
  push_cast; ring

private lemma toReal_neg (x : ZSqrt3) : toReal (-x) = -toReal x := by
  change ((-x.a : ℤ) : ℝ) + ((-x.b : ℤ) : ℝ) * Real.sqrt 3 = -((x.a : ℝ) + (x.b : ℝ) * Real.sqrt 3)
  push_cast; ring

private lemma toReal_sub (x y : ZSqrt3) : toReal (x - y) = toReal x - toReal y := by
  change ((x.a - y.a : ℤ) : ℝ) + ((x.b - y.b : ℤ) : ℝ) * Real.sqrt 3 =
    ((x.a : ℝ) + (x.b : ℝ) * Real.sqrt 3) - ((y.a : ℝ) + (y.b : ℝ) * Real.sqrt 3)
  push_cast; ring

private lemma toReal_mul (x y : ZSqrt3) : toReal (x * y) = toReal x * toReal y := by
  change ((x.a * y.a + 3 * x.b * y.b : ℤ) : ℝ) + ((x.a * y.b + x.b * y.a : ℤ) : ℝ) * Real.sqrt 3 =
    ((x.a : ℝ) + (x.b : ℝ) * Real.sqrt 3) * ((y.a : ℝ) + (y.b : ℝ) * Real.sqrt 3)
  push_cast
  have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  linear_combination -(x.b : ℝ) * (y.b : ℝ) * h3

def sumFin8 (g : Fin 8 → ZSqrt3) : ZSqrt3 :=
  g 0 + g 1 + g 2 + g 3 + g 4 + g 5 + g 6 + g 7

private lemma toReal_sumFin8 (g : Fin 8 → ZSqrt3) :
    toReal (sumFin8 g) = ∑ i : Fin 8, toReal (g i) := by
  rw [Fin.sum_univ_eight]
  simp only [sumFin8, toReal_add]

def listSum : List ZSqrt3 → ZSqrt3
  | [] => 0
  | x :: xs => x + listSum xs

private lemma toReal_listSum : ∀ l : List ZSqrt3, toReal (listSum l) = (l.map toReal).sum
  | [] => by simp [listSum, toReal_zero]
  | x :: xs => by simp [listSum, toReal_add, toReal_listSum xs]

end ZSqrt3

/-- Gaussian `ℤ[√3][i]` (`re + i * im`) for exact Gell-Mann matrix certification. -/
structure GZSqrt3 where
  re : ZSqrt3
  im : ZSqrt3
  deriving DecidableEq

namespace GZSqrt3
def zero : GZSqrt3 := ⟨0, 0⟩
def add (x y : GZSqrt3) : GZSqrt3 := ⟨x.re + y.re, x.im + y.im⟩
def sub (x y : GZSqrt3) : GZSqrt3 := ⟨x.re - y.re, x.im - y.im⟩
def mul (x y : GZSqrt3) : GZSqrt3 := ⟨x.re * y.re - x.im * y.im, x.re * y.im + x.im * y.re⟩
def smulRe (c : ZSqrt3) (x : GZSqrt3) : GZSqrt3 := ⟨c * x.re, c * x.im⟩
def smulIm (c : ZSqrt3) (x : GZSqrt3) : GZSqrt3 := ⟨-(c * x.im), c * x.re⟩
instance : Zero GZSqrt3 := ⟨zero⟩
instance : Add GZSqrt3 := ⟨add⟩
instance : Sub GZSqrt3 := ⟨sub⟩
instance : Mul GZSqrt3 := ⟨mul⟩

noncomputable def toComplex (x : GZSqrt3) : ℂ := (x.re.toReal : ℂ) + (x.im.toReal : ℂ) * Complex.I

private lemma toComplex_zero : toComplex 0 = 0 := by
  change ((ZSqrt3.toReal 0 : ℝ) : ℂ) + ((ZSqrt3.toReal 0 : ℝ) : ℂ) * Complex.I = 0
  simp [ZSqrt3.toReal_zero]

private lemma toComplex_add (x y : GZSqrt3) : toComplex (x + y) = toComplex x + toComplex y := by
  change (((x.re + y.re).toReal : ℝ) : ℂ) + (((x.im + y.im).toReal : ℝ) : ℂ) * Complex.I =
    ((x.re.toReal : ℂ) + (x.im.toReal : ℂ) * Complex.I) + ((y.re.toReal : ℂ) + (y.im.toReal : ℂ) * Complex.I)
  simp only [ZSqrt3.toReal_add, Complex.ofReal_add]; ring

private lemma toComplex_sub (x y : GZSqrt3) : toComplex (x - y) = toComplex x - toComplex y := by
  change (((x.re - y.re).toReal : ℝ) : ℂ) + (((x.im - y.im).toReal : ℝ) : ℂ) * Complex.I =
    ((x.re.toReal : ℂ) + (x.im.toReal : ℂ) * Complex.I) - ((y.re.toReal : ℂ) + (y.im.toReal : ℂ) * Complex.I)
  simp only [ZSqrt3.toReal_sub, Complex.ofReal_sub]; ring

private lemma toComplex_mul (x y : GZSqrt3) : toComplex (x * y) = toComplex x * toComplex y := by
  change (((x.re * y.re - x.im * y.im).toReal : ℝ) : ℂ) +
      (((x.re * y.im + x.im * y.re).toReal : ℝ) : ℂ) * Complex.I =
    ((x.re.toReal : ℂ) + (x.im.toReal : ℂ) * Complex.I) * ((y.re.toReal : ℂ) + (y.im.toReal : ℂ) * Complex.I)
  simp only [ZSqrt3.toReal_sub, ZSqrt3.toReal_add, ZSqrt3.toReal_mul, Complex.ofReal_sub,
    Complex.ofReal_add, Complex.ofReal_mul]
  linear_combination -(x.im.toReal : ℂ) * (y.im.toReal : ℂ) * Complex.I_sq

private lemma toComplex_smulRe (c : ZSqrt3) (x : GZSqrt3) :
    toComplex (smulRe c x) = (c.toReal : ℂ) * toComplex x := by
  change (((c * x.re).toReal : ℝ) : ℂ) + (((c * x.im).toReal : ℝ) : ℂ) * Complex.I =
    (c.toReal : ℂ) * ((x.re.toReal : ℂ) + (x.im.toReal : ℂ) * Complex.I)
  simp only [ZSqrt3.toReal_mul, Complex.ofReal_mul]; ring

private lemma toComplex_smulIm (c : ZSqrt3) (x : GZSqrt3) :
    toComplex (smulIm c x) = Complex.I * ((c.toReal : ℂ) * toComplex x) := by
  change (((-(c * x.im)).toReal : ℝ) : ℂ) + (((c * x.re).toReal : ℝ) : ℂ) * Complex.I =
    Complex.I * ((c.toReal : ℂ) * ((x.re.toReal : ℂ) + (x.im.toReal : ℂ) * Complex.I))
  simp only [ZSqrt3.toReal_neg, ZSqrt3.toReal_mul, Complex.ofReal_neg, Complex.ofReal_mul]
  linear_combination -(c.toReal : ℂ) * (x.im.toReal : ℂ) * Complex.I_sq

end GZSqrt3

/-- Scaled `SU(3)` Gell-Mann generators `T6 A = 6 T^A = 3 λ_A` in `M_3(ℤ[√3][i])`. -/
def gellMannT6 (A : Fin 8) (i j : Fin 3) : GZSqrt3 :=
  match A.val, i.val, j.val with
  | 0, 0, 1 => ⟨⟨3, 0⟩, 0⟩ | 0, 1, 0 => ⟨⟨3, 0⟩, 0⟩
  | 1, 0, 1 => ⟨0, ⟨-3, 0⟩⟩ | 1, 1, 0 => ⟨0, ⟨3, 0⟩⟩
  | 2, 0, 0 => ⟨⟨3, 0⟩, 0⟩ | 2, 1, 1 => ⟨⟨-3, 0⟩, 0⟩
  | 3, 0, 2 => ⟨⟨3, 0⟩, 0⟩ | 3, 2, 0 => ⟨⟨3, 0⟩, 0⟩
  | 4, 0, 2 => ⟨0, ⟨-3, 0⟩⟩ | 4, 2, 0 => ⟨0, ⟨3, 0⟩⟩
  | 5, 1, 2 => ⟨⟨3, 0⟩, 0⟩ | 5, 2, 1 => ⟨⟨3, 0⟩, 0⟩
  | 6, 1, 2 => ⟨0, ⟨-3, 0⟩⟩ | 6, 2, 1 => ⟨0, ⟨3, 0⟩⟩
  | 7, 0, 0 => ⟨⟨0, 1⟩, 0⟩ | 7, 1, 1 => ⟨⟨0, 1⟩, 0⟩ | 7, 2, 2 => ⟨⟨0, -2⟩, 0⟩
  | _, _, _ => 0

def mat3Mul (M N : Fin 3 → Fin 3 → GZSqrt3) (i j : Fin 3) : GZSqrt3 :=
  M i 0 * N 0 j + M i 1 * N 1 j + M i 2 * N 2 j

def mat3Tr (M : Fin 3 → Fin 3 → GZSqrt3) : GZSqrt3 :=
  M 0 0 + M 1 1 + M 2 2

def mat3Comm (M N : Fin 3 → Fin 3 → GZSqrt3) (i j : Fin 3) : GZSqrt3 :=
  mat3Mul M N i j - mat3Mul N M i j

def mat3AComm (M N : Fin 3 → Fin 3 → GZSqrt3) (i j : Fin 3) : GZSqrt3 :=
  mat3Mul M N i j + mat3Mul N M i j

/-- Sparse nonzero adjacency list for `f6 A B C = 6 f_{ABC}` (at most 2 entries per `(A, B)`!). -/
def su3f6Row (A B : Fin 8) : List (Fin 8 × ZSqrt3) :=
  match A.val, B.val with
  | 0, 1 => [(2, ⟨6, 0⟩)]     | 0, 2 => [(1, ⟨-6, 0⟩)]
  | 0, 3 => [(6, ⟨3, 0⟩)]     | 0, 4 => [(5, ⟨-3, 0⟩)]
  | 0, 5 => [(4, ⟨3, 0⟩)]     | 0, 6 => [(3, ⟨-3, 0⟩)]
  | 1, 0 => [(2, ⟨-6, 0⟩)]    | 1, 2 => [(0, ⟨6, 0⟩)]
  | 1, 3 => [(5, ⟨3, 0⟩)]     | 1, 4 => [(6, ⟨3, 0⟩)]
  | 1, 5 => [(3, ⟨-3, 0⟩)]    | 1, 6 => [(4, ⟨-3, 0⟩)]
  | 2, 0 => [(1, ⟨6, 0⟩)]     | 2, 1 => [(0, ⟨-6, 0⟩)]
  | 2, 3 => [(4, ⟨3, 0⟩)]     | 2, 4 => [(3, ⟨-3, 0⟩)]
  | 2, 5 => [(6, ⟨-3, 0⟩)]    | 2, 6 => [(5, ⟨3, 0⟩)]
  | 3, 0 => [(6, ⟨-3, 0⟩)]    | 3, 1 => [(5, ⟨-3, 0⟩)]
  | 3, 2 => [(4, ⟨-3, 0⟩)]    | 3, 4 => [(2, ⟨3, 0⟩), (7, ⟨0, 3⟩)]
  | 3, 5 => [(1, ⟨3, 0⟩)]     | 3, 6 => [(0, ⟨3, 0⟩)]
  | 3, 7 => [(4, ⟨0, -3⟩)]
  | 4, 0 => [(5, ⟨3, 0⟩)]     | 4, 1 => [(6, ⟨-3, 0⟩)]
  | 4, 2 => [(3, ⟨3, 0⟩)]     | 4, 3 => [(2, ⟨-3, 0⟩), (7, ⟨0, -3⟩)]
  | 4, 5 => [(0, ⟨-3, 0⟩)]    | 4, 6 => [(1, ⟨3, 0⟩)]
  | 4, 7 => [(3, ⟨0, 3⟩)]
  | 5, 0 => [(4, ⟨-3, 0⟩)]    | 5, 1 => [(3, ⟨3, 0⟩)]
  | 5, 2 => [(6, ⟨3, 0⟩)]     | 5, 3 => [(1, ⟨-3, 0⟩)]
  | 5, 4 => [(0, ⟨3, 0⟩)]     | 5, 6 => [(2, ⟨-3, 0⟩), (7, ⟨0, 3⟩)]
  | 5, 7 => [(6, ⟨0, -3⟩)]
  | 6, 0 => [(3, ⟨3, 0⟩)]     | 6, 1 => [(4, ⟨3, 0⟩)]
  | 6, 2 => [(5, ⟨-3, 0⟩)]    | 6, 3 => [(0, ⟨-3, 0⟩)]
  | 6, 4 => [(1, ⟨-3, 0⟩)]    | 6, 5 => [(2, ⟨3, 0⟩), (7, ⟨0, -3⟩)]
  | 6, 7 => [(5, ⟨0, 3⟩)]
  | 7, 3 => [(4, ⟨0, 3⟩)]     | 7, 4 => [(3, ⟨0, -3⟩)]
  | 7, 5 => [(6, ⟨0, 3⟩)]     | 7, 6 => [(5, ⟨0, -3⟩)]
  | _, _ => []

/-- Sparse nonzero adjacency list for `d6 A B C = 6 d_{ABC}` (at most 2 entries per `(A, B)`!). -/
def su3d6Row (A B : Fin 8) : List (Fin 8 × ZSqrt3) :=
  match A.val, B.val with
  | 0, 0 => [(7, ⟨0, 2⟩)]     | 0, 3 => [(5, ⟨3, 0⟩)]
  | 0, 4 => [(6, ⟨3, 0⟩)]     | 0, 5 => [(3, ⟨3, 0⟩)]
  | 0, 6 => [(4, ⟨3, 0⟩)]     | 0, 7 => [(0, ⟨0, 2⟩)]
  | 1, 1 => [(7, ⟨0, 2⟩)]     | 1, 3 => [(6, ⟨-3, 0⟩)]
  | 1, 4 => [(5, ⟨3, 0⟩)]     | 1, 5 => [(4, ⟨3, 0⟩)]
  | 1, 6 => [(3, ⟨-3, 0⟩)]    | 1, 7 => [(1, ⟨0, 2⟩)]
  | 2, 2 => [(7, ⟨0, 2⟩)]     | 2, 3 => [(3, ⟨3, 0⟩)]
  | 2, 4 => [(4, ⟨3, 0⟩)]     | 2, 5 => [(5, ⟨-3, 0⟩)]
  | 2, 6 => [(6, ⟨-3, 0⟩)]    | 2, 7 => [(2, ⟨0, 2⟩)]
  | 3, 0 => [(5, ⟨3, 0⟩)]     | 3, 1 => [(6, ⟨-3, 0⟩)]
  | 3, 2 => [(3, ⟨3, 0⟩)]     | 3, 3 => [(2, ⟨3, 0⟩), (7, ⟨0, -1⟩)]
  | 3, 5 => [(0, ⟨3, 0⟩)]     | 3, 6 => [(1, ⟨-3, 0⟩)]
  | 3, 7 => [(3, ⟨0, -1⟩)]
  | 4, 0 => [(6, ⟨3, 0⟩)]     | 4, 1 => [(5, ⟨3, 0⟩)]
  | 4, 2 => [(4, ⟨3, 0⟩)]     | 4, 4 => [(2, ⟨3, 0⟩), (7, ⟨0, -1⟩)]
  | 4, 5 => [(1, ⟨3, 0⟩)]     | 4, 6 => [(0, ⟨3, 0⟩)]
  | 4, 7 => [(4, ⟨0, -1⟩)]
  | 5, 0 => [(3, ⟨3, 0⟩)]     | 5, 1 => [(4, ⟨3, 0⟩)]
  | 5, 2 => [(5, ⟨-3, 0⟩)]    | 5, 3 => [(0, ⟨3, 0⟩)]
  | 5, 4 => [(1, ⟨3, 0⟩)]     | 5, 5 => [(2, ⟨-3, 0⟩), (7, ⟨0, -1⟩)]
  | 5, 7 => [(5, ⟨0, -1⟩)]
  | 6, 0 => [(4, ⟨3, 0⟩)]     | 6, 1 => [(3, ⟨-3, 0⟩)]
  | 6, 2 => [(6, ⟨-3, 0⟩)]    | 6, 3 => [(1, ⟨-3, 0⟩)]
  | 6, 4 => [(0, ⟨3, 0⟩)]     | 6, 6 => [(2, ⟨-3, 0⟩), (7, ⟨0, -1⟩)]
  | 6, 7 => [(6, ⟨0, -1⟩)]
  | 7, 0 => [(0, ⟨0, 2⟩)]     | 7, 1 => [(1, ⟨0, 2⟩)]
  | 7, 2 => [(2, ⟨0, 2⟩)]     | 7, 3 => [(3, ⟨0, -1⟩)]
  | 7, 4 => [(4, ⟨0, -1⟩)]    | 7, 5 => [(5, ⟨0, -1⟩)]
  | 7, 6 => [(6, ⟨0, -1⟩)]    | 7, 7 => [(7, ⟨0, -2⟩)]
  | _, _ => []

/-- Lookup entry `C` in a sparse row list (returns `0` if absent). -/
def rowLookup (l : List (Fin 8 × ZSqrt3)) (C : Fin 8) : ZSqrt3 :=
  match l with
  | [] => 0
  | (c, v) :: rest => if C = c then v else rowLookup rest C

def su3f6 (A B C : Fin 8) : ZSqrt3 := rowLookup (su3f6Row A B) C
def su3d6 (A B C : Fin 8) : ZSqrt3 := rowLookup (su3d6Row A B) C

/-- Exact real-valued `SU(3)` structure constants `f_{ABC} = f6_{ABC} / 6` and `d_{ABC} = d6_{ABC} / 6`. -/
noncomputable def su3f (A B C : Fin 8) : ℝ := (su3f6 A B C).toReal / 6
noncomputable def su3d (A B C : Fin 8) : ℝ := (su3d6 A B C).toReal / 6

/-- Sparse linear combination of Gell-Mann matrices for fast `64`-pair certification. -/
def gellMannRowComb (l : List (Fin 8 × ZSqrt3)) (imFlag : Bool) (i j : Fin 3) : GZSqrt3 :=
  match l with
  | [] => 0
  | (C, v) :: rest =>
    let term := if imFlag then GZSqrt3.smulIm v (gellMannT6 C i j) else GZSqrt3.smulRe v (gellMannT6 C i j)
    term + gellMannRowComb rest imFlag i j

private lemma su3_gellmann_trace_check :
    ∀ A B : Fin 8, mat3Tr (mat3Mul (gellMannT6 A) (gellMannT6 B)) =
      if A = B then ⟨⟨18, 0⟩, 0⟩ else 0 := by decide

private lemma su3_gellmann_comm_check :
    ∀ A B : Fin 8, ∀ i j : Fin 3,
      mat3Comm (gellMannT6 A) (gellMannT6 B) i j = gellMannRowComb (su3f6Row A B) true i j := by decide

private lemma su3_gellmann_acomm_check :
    ∀ A B : Fin 8, ∀ i j : Fin 3,
      mat3AComm (gellMannT6 A) (gellMannT6 B) i j =
        (if A = B ∧ i = j then ⟨⟨12, 0⟩, 0⟩ else 0) + gellMannRowComb (su3d6Row A B) false i j := by decide

private lemma su3f6Row_nodup : ∀ A B : Fin 8, ((su3f6Row A B).map Prod.fst).Nodup := by decide
private lemma su3d6Row_nodup : ∀ A B : Fin 8, ((su3d6Row A B).map Prod.fst).Nodup := by decide

/-- Complex `3 × 3` `SU(3)` Gell-Mann generators `T^A = (1/6) T6^A = (1/2) λ_A`. -/
noncomputable def gellMannT (A : Fin 8) : Matrix (Fin 3) (Fin 3) ℂ :=
  fun i j => (gellMannT6 A i j).toComplex / 6

private lemma toComplex_gellMannRowComb (l : List (Fin 8 × ZSqrt3)) (hnodup : (l.map Prod.fst).Nodup)
    (imFlag : Bool) (i j : Fin 3) :
    (gellMannRowComb l imFlag i j).toComplex =
      (if imFlag then Complex.I else 1) *
        ∑ C : Fin 8, ((rowLookup l C).toReal : ℂ) * (gellMannT6 C i j).toComplex := by
  induction l with
  | nil =>
    simp [gellMannRowComb, rowLookup, GZSqrt3.toComplex_zero, ZSqrt3.toReal_zero]
  | cons hd tl ih =>
    rcases hd with ⟨c, v⟩
    simp only [List.map_cons, List.nodup_cons] at hnodup
    obtain ⟨hnotmem, hnodup_tl⟩ := hnodup
    have hlook_c : rowLookup tl c = 0 := by
      clear ih hnodup_tl
      induction tl with
      | nil => rfl
      | cons h2 t2 ih2 =>
        rcases h2 with ⟨c2, v2⟩
        simp only [List.map_cons, List.mem_cons, not_or] at hnotmem
        simp [rowLookup, hnotmem.1, ih2 hnotmem.2]
    have hsplit : ∀ C : Fin 8,
        ((rowLookup ((c, v) :: tl) C).toReal : ℂ) * (gellMannT6 C i j).toComplex =
          (if C = c then (v.toReal : ℂ) * (gellMannT6 c i j).toComplex else 0) +
          ((rowLookup tl C).toReal : ℂ) * (gellMannT6 C i j).toComplex := by
      intro C
      by_cases hCc : C = c
      · subst hCc; simp [rowLookup, hlook_c, ZSqrt3.toReal_zero]
      · simp [rowLookup, hCc]
    have hsum_eq : (∑ C : Fin 8, ((rowLookup ((c, v) :: tl) C).toReal : ℂ) * (gellMannT6 C i j).toComplex) =
        (v.toReal : ℂ) * (gellMannT6 c i j).toComplex +
        ∑ C : Fin 8, ((rowLookup tl C).toReal : ℂ) * (gellMannT6 C i j).toComplex := by
      simp_rw [hsplit, Finset.sum_add_distrib]
      simp
    simp only [gellMannRowComb, GZSqrt3.toComplex_add, ih hnodup_tl, hsum_eq]
    cases imFlag
    · simp only [Bool.false_eq_true, ↓reduceIte, GZSqrt3.toComplex_smulRe, one_mul]
    · simp only [↓reduceIte, GZSqrt3.toComplex_smulIm]; ring

/-- **Direct Complex `3 × 3` Matrix Certification of `SU(3)` Gell-Mann Algebra**:
    Bridges the exact `ℤ[√3][i]` kernel computation via `GZSqrt3.toComplex` to actual complex
    `3 × 3` matrices `gellMannT A : Matrix (Fin 3) (Fin 3) ℂ`, certifying for ALL `A, B : Fin 8`:
    - `Tr(T^A T^B) = (1/2) δ^{AB}`,
    - `[T^A, T^B] = i ∑_C f_{ABC} T^C`,
    - `{T^A, T^B} = (1/3) δ^{AB} I_3 + ∑_C d_{ABC} T^C`. -/
theorem su3_gellmann_complex_3x3_certified :
    (∀ A B : Fin 8, Matrix.trace (gellMannT A * gellMannT B) = if A = B then (1 / 2 : ℂ) else 0) ∧
    (∀ A B : Fin 8,
      gellMannT A * gellMannT B - gellMannT B * gellMannT A =
        Complex.I • ∑ C : Fin 8, (su3f A B C : ℂ) • gellMannT C) ∧
    (∀ A B : Fin 8,
      gellMannT A * gellMannT B + gellMannT B * gellMannT A =
        (if A = B then ((1 / 3 : ℝ) : ℂ) • (1 : Matrix (Fin 3) (Fin 3) ℂ) else 0) +
          ∑ C : Fin 8, (su3d A B C : ℂ) • gellMannT C) := by
  have hmul_toC : ∀ (A B : Fin 8) (i j : Fin 3),
      (gellMannT A * gellMannT B) i j = (mat3Mul (gellMannT6 A) (gellMannT6 B) i j).toComplex / 36 := by
    intro A B i j
    simp only [Matrix.mul_apply, Fin.sum_univ_three, gellMannT, mat3Mul,
      GZSqrt3.toComplex_add, GZSqrt3.toComplex_mul]
    ring
  refine ⟨?_, ?_, ?_⟩
  · intro A B
    have htr := congr_arg GZSqrt3.toComplex (su3_gellmann_trace_check A B)
    simp only [mat3Tr, GZSqrt3.toComplex_add] at htr
    simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_three, hmul_toC]
    have hsum : (mat3Mul (gellMannT6 A) (gellMannT6 B) 0 0).toComplex / 36 +
        (mat3Mul (gellMannT6 A) (gellMannT6 B) 1 1).toComplex / 36 +
        (mat3Mul (gellMannT6 A) (gellMannT6 B) 2 2).toComplex / 36 =
        ((mat3Mul (gellMannT6 A) (gellMannT6 B) 0 0).toComplex +
         (mat3Mul (gellMannT6 A) (gellMannT6 B) 1 1).toComplex +
         (mat3Mul (gellMannT6 A) (gellMannT6 B) 2 2).toComplex) / 36 := by ring
    rw [hsum, htr]
    by_cases hAB : A = B
    · simp only [hAB, ↓reduceIte, GZSqrt3.toComplex]
      rw [ZSqrt3.toReal_zero]
      simp only [ZSqrt3.toReal]
      norm_num
    · simp only [hAB, ↓reduceIte, GZSqrt3.toComplex_zero, zero_div]
  · intro A B
    ext i j
    have hcm := congr_arg GZSqrt3.toComplex (su3_gellmann_comm_check A B i j)
    rw [mat3Comm, GZSqrt3.toComplex_sub, toComplex_gellMannRowComb _ (su3f6Row_nodup A B)] at hcm
    simp only [↓reduceIte] at hcm
    simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.sum_apply, smul_eq_mul, hmul_toC,
      su3f, su3f6, gellMannT, Complex.ofReal_div]
    have hlhs : (mat3Mul (gellMannT6 A) (gellMannT6 B) i j).toComplex / 36 -
        (mat3Mul (gellMannT6 B) (gellMannT6 A) i j).toComplex / 36 =
        ((mat3Mul (gellMannT6 A) (gellMannT6 B) i j).toComplex -
         (mat3Mul (gellMannT6 B) (gellMannT6 A) i j).toComplex) / 36 := by ring
    rw [hlhs, hcm]
    have hrhs : Complex.I * (∑ C : Fin 8, ((rowLookup (su3f6Row A B) C).toReal : ℂ) * (gellMannT6 C i j).toComplex) / 36 =
        Complex.I * ∑ C : Fin 8, ((rowLookup (su3f6Row A B) C).toReal : ℂ) / (6 : ℂ) * ((gellMannT6 C i j).toComplex / 6) := by
      rw [mul_div_assoc, Finset.sum_div]
      congr 1
      refine Finset.sum_congr rfl fun C _ => by ring
    simpa using hrhs
  · intro A B
    ext i j
    have hac := congr_arg GZSqrt3.toComplex (su3_gellmann_acomm_check A B i j)
    rw [mat3AComm, GZSqrt3.toComplex_add, GZSqrt3.toComplex_add,
      toComplex_gellMannRowComb _ (su3d6Row_nodup A B)] at hac
    simp only [Bool.false_eq_true, ↓reduceIte, one_mul] at hac
    simp only [Matrix.add_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, hmul_toC,
      su3d, su3d6, gellMannT, Complex.ofReal_div]
    have hlhs : (mat3Mul (gellMannT6 A) (gellMannT6 B) i j).toComplex / 36 +
        (mat3Mul (gellMannT6 B) (gellMannT6 A) i j).toComplex / 36 =
        ((mat3Mul (gellMannT6 A) (gellMannT6 B) i j).toComplex +
         (mat3Mul (gellMannT6 B) (gellMannT6 A) i j).toComplex) / 36 := by ring
    rw [hlhs, hac, add_div]
    have hsum : (∑ C : Fin 8, ((rowLookup (su3d6Row A B) C).toReal : ℂ) * (gellMannT6 C i j).toComplex) / 36 =
        ∑ C : Fin 8, ((rowLookup (su3d6Row A B) C).toReal : ℂ) / (6 : ℂ) * ((gellMannT6 C i j).toComplex / 6) := by
      rw [Finset.sum_div]
      refine Finset.sum_congr rfl fun C _ => by ring
    rw [hsum]
    congr 1
    by_cases hAB : A = B
    · simp only [hAB, ↓reduceIte, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
      by_cases hij : i = j
      · simp only [hij, and_self, ↓reduceIte, GZSqrt3.toComplex]
        rw [ZSqrt3.toReal_zero]
        simp only [ZSqrt3.toReal]
        norm_num
      · simp only [hij, and_false, ↓reduceIte, GZSqrt3.toComplex_zero, zero_div, mul_zero]
    · simp only [hAB, false_and, ↓reduceIte, Matrix.zero_apply, GZSqrt3.toComplex_zero, zero_div]

/-- **Direct Kernel Certification of `f6`, `d6` Against `3 × 3` Gell-Mann Generators** in `ℤ[√3][i]`. -/
private theorem su3_gellmann_structure_constants_certified :
    (∀ A B : Fin 8, mat3Tr (mat3Mul (gellMannT6 A) (gellMannT6 B)) =
      if A = B then ⟨⟨18, 0⟩, 0⟩ else 0) ∧
    (∀ A B : Fin 8, ∀ i j : Fin 3,
      mat3Comm (gellMannT6 A) (gellMannT6 B) i j = gellMannRowComb (su3f6Row A B) true i j) ∧
    (∀ A B : Fin 8, ∀ i j : Fin 3,
      mat3AComm (gellMannT6 A) (gellMannT6 B) i j =
        (if A = B ∧ i = j then ⟨⟨12, 0⟩, 0⟩ else 0) + gellMannRowComb (su3d6Row A B) false i j) :=
  ⟨su3_gellmann_trace_check, su3_gellmann_comm_check, su3_gellmann_acomm_check⟩

/-- Exact sparse-row dot-product lemma: summing `rowLookup l D * g D` over `D : Fin 8` equals
    walking the sparse list `l` (whenever keys in `l` are duplicate-free). -/
def rowDot (l : List (Fin 8 × ZSqrt3)) (g : Fin 8 → ZSqrt3) : ZSqrt3 :=
  match l with
  | [] => 0
  | (c, v) :: rest => v * g c + rowDot rest g

private lemma toReal_rowDot_eq_sum (l : List (Fin 8 × ZSqrt3)) (hnodup : (l.map Prod.fst).Nodup)
    (g : Fin 8 → ZSqrt3) :
    (rowDot l g).toReal = ∑ D : Fin 8, (rowLookup l D).toReal * (g D).toReal := by
  induction l with
  | nil => simp [rowDot, rowLookup, ZSqrt3.toReal_zero]
  | cons hd tl ih =>
    rcases hd with ⟨c, v⟩
    simp only [List.map_cons, List.nodup_cons] at hnodup
    obtain ⟨hnotmem, hnodup_tl⟩ := hnodup
    have hlook_c : rowLookup tl c = 0 := by
      clear ih hnodup_tl
      induction tl with
      | nil => rfl
      | cons h2 t2 ih2 =>
        rcases h2 with ⟨c2, v2⟩
        simp only [List.map_cons, List.mem_cons, not_or] at hnotmem
        simp [rowLookup, hnotmem.1, ih2 hnotmem.2]
    simp only [rowDot, ZSqrt3.toReal_add, ZSqrt3.toReal_mul, ih hnodup_tl]
    have hsplit : ∀ D : Fin 8,
        (rowLookup ((c, v) :: tl) D).toReal * (g D).toReal =
          (if D = c then v.toReal * (g c).toReal else 0) +
          (rowLookup tl D).toReal * (g D).toReal := by
      intro D
      by_cases hDc : D = c
      · subst hDc; simp [rowLookup, hlook_c, ZSqrt3.toReal_zero]
      · simp [rowLookup, hDc]
    simp_rw [hsplit, Finset.sum_add_distrib]
    simp

/-- Exact `SU(3)` `8 ⊗ 8 ⊗ 8` norms, orthogonality, and opposite `S_2` swap parities. -/
theorem su3_intertwiner_norms_orthogonality_parities :
    (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f A B C) ^ 2 = 24) ∧
    (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3d A B C) ^ 2 = 40 / 3) ∧
    (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, su3f A B C * su3d A B C = 0) ∧
    (∀ A B C : Fin 8, su3f A C B = -su3f A B C) ∧
    (∀ A B C : Fin 8, su3d A C B = su3d A B C) := by
  have hf_int : ZSqrt3.sumFin8 (fun A => ZSqrt3.sumFin8 (fun B =>
      rowDot (su3f6Row A B) (fun C => su3f6 A B C))) = ⟨864, 0⟩ := by decide
  have hd_int : ZSqrt3.sumFin8 (fun A => ZSqrt3.sumFin8 (fun B =>
      rowDot (su3d6Row A B) (fun C => su3d6 A B C))) = ⟨480, 0⟩ := by decide
  have hfd_int : ZSqrt3.sumFin8 (fun A => ZSqrt3.sumFin8 (fun B =>
      rowDot (su3f6Row A B) (fun C => su3d6 A B C))) = 0 := by decide
  have hf_swap : ∀ A B C : Fin 8, su3f6 A C B = -su3f6 A B C := by decide
  have hd_swap : ∀ A B C : Fin 8, su3d6 A C B = su3d6 A B C := by decide
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · have h := congr_arg ZSqrt3.toReal hf_int
    simp only [ZSqrt3.toReal_sumFin8, toReal_rowDot_eq_sum _ (su3f6Row_nodup _ _)] at h
    have hr : ZSqrt3.toReal ⟨864, 0⟩ = 864 := by simp [ZSqrt3.toReal]
    rw [hr] at h
    have hdiv : (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f A B C) ^ 2) =
        (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f6 A B C).toReal * (su3f6 A B C).toReal) / 36 := by
      simp only [su3f, sq, Finset.sum_div]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => by ring
    rw [hdiv]; exact (by rw [show (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f6 A B C).toReal * (su3f6 A B C).toReal) = 864 from h]; norm_num)
  · have h := congr_arg ZSqrt3.toReal hd_int
    simp only [ZSqrt3.toReal_sumFin8, toReal_rowDot_eq_sum _ (su3d6Row_nodup _ _)] at h
    have hr : ZSqrt3.toReal ⟨480, 0⟩ = 480 := by simp [ZSqrt3.toReal]
    rw [hr] at h
    have hdiv : (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3d A B C) ^ 2) =
        (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3d6 A B C).toReal * (su3d6 A B C).toReal) / 36 := by
      simp only [su3d, sq, Finset.sum_div]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => by ring
    rw [hdiv]; exact (by rw [show (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3d6 A B C).toReal * (su3d6 A B C).toReal) = 480 from h]; norm_num)
  · have h := congr_arg ZSqrt3.toReal hfd_int
    simp only [ZSqrt3.toReal_sumFin8, toReal_rowDot_eq_sum _ (su3f6Row_nodup _ _),
      ZSqrt3.toReal_zero] at h
    have hdiv : (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, su3f A B C * su3d A B C) =
        (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f6 A B C).toReal * (su3d6 A B C).toReal) / 36 := by
      simp only [su3f, su3d, Finset.sum_div]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => by ring
    rw [hdiv]; exact (by rw [show (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f6 A B C).toReal * (su3d6 A B C).toReal) = 0 from h]; norm_num)
  · intro A B C
    unfold su3f; rw [hf_swap A B C, ZSqrt3.toReal_neg]; ring
  · intro A B C
    unfold su3d; rw [hd_swap A B C]

/-- Exact `SU(3)` Gauss-singlet invariance `(L_0^E + L_1^E + L_2^E)|f⟩ = 0` and
    `(L_0^E + L_1^E + L_2^E)|d⟩ = 0` on the full 512-dimensional space `8 ⊗ 8 ⊗ 8`. -/
theorem su3_f_d_gauss_singlet :
    (∀ E A B C : Fin 8,
      ∑ D : Fin 8, (su3f E A D * su3f D B C + su3f E B D * su3f A D C + su3f E C D * su3f A B D) = 0) ∧
    (∀ E A B C : Fin 8,
      ∑ D : Fin 8, (su3f E A D * su3d D B C + su3f E B D * su3d A D C + su3f E C D * su3d A B D) = 0) := by
  have hgf : ∀ E A B C : Fin 8,
      rowDot (su3f6Row E A) (fun D => su3f6 D B C) +
      rowDot (su3f6Row E B) (fun D => su3f6 A D C) +
      rowDot (su3f6Row E C) (fun D => su3f6 A B D) = 0 := by decide
  have hgd : ∀ E A B C : Fin 8,
      rowDot (su3f6Row E A) (fun D => su3d6 D B C) +
      rowDot (su3f6Row E B) (fun D => su3d6 A D C) +
      rowDot (su3f6Row E C) (fun D => su3d6 A B D) = 0 := by decide
  constructor
  · intro E A B C
    have h := congr_arg ZSqrt3.toReal (hgf E A B C)
    simp only [ZSqrt3.toReal_add, toReal_rowDot_eq_sum _ (su3f6Row_nodup _ _),
      ZSqrt3.toReal_zero] at h
    have hdiv : (∑ D : Fin 8, (su3f E A D * su3f D B C + su3f E B D * su3f A D C + su3f E C D * su3f A B D)) =
        ((∑ D : Fin 8, (su3f6 E A D).toReal * (su3f6 D B C).toReal) +
         (∑ D : Fin 8, (su3f6 E B D).toReal * (su3f6 A D C).toReal) +
         (∑ D : Fin 8, (su3f6 E C D).toReal * (su3f6 A B D).toReal)) / 36 := by
      simp only [su3f, Finset.sum_add_distrib, Finset.sum_div, add_div]
      congr 1; congr 1
      · refine Finset.sum_congr rfl fun D _ => by ring
      · refine Finset.sum_congr rfl fun D _ => by ring
      · refine Finset.sum_congr rfl fun D _ => by ring
    rw [hdiv]; exact (by rw [show ((∑ D : Fin 8, (su3f6 E A D).toReal * (su3f6 D B C).toReal) +
      (∑ D : Fin 8, (su3f6 E B D).toReal * (su3f6 A D C).toReal) +
      (∑ D : Fin 8, (su3f6 E C D).toReal * (su3f6 A B D).toReal)) = 0 from h]; norm_num)
  · intro E A B C
    have h := congr_arg ZSqrt3.toReal (hgd E A B C)
    simp only [ZSqrt3.toReal_add, toReal_rowDot_eq_sum _ (su3f6Row_nodup _ _),
      ZSqrt3.toReal_zero] at h
    have hdiv : (∑ D : Fin 8, (su3f E A D * su3d D B C + su3f E B D * su3d A D C + su3f E C D * su3d A B D)) =
        ((∑ D : Fin 8, (su3f6 E A D).toReal * (su3d6 D B C).toReal) +
         (∑ D : Fin 8, (su3f6 E B D).toReal * (su3d6 A D C).toReal) +
         (∑ D : Fin 8, (su3f6 E C D).toReal * (su3d6 A B D).toReal)) / 36 := by
      simp only [su3f, su3d, Finset.sum_add_distrib, Finset.sum_div, add_div]
      congr 1; congr 1
      · refine Finset.sum_congr rfl fun D _ => by ring
      · refine Finset.sum_congr rfl fun D _ => by ring
      · refine Finset.sum_congr rfl fun D _ => by ring
    rw [hdiv]; exact (by rw [show ((∑ D : Fin 8, (su3f6 E A D).toReal * (su3d6 D B C).toReal) +
      (∑ D : Fin 8, (su3f6 E B D).toReal * (su3d6 A D C).toReal) +
      (∑ D : Fin 8, (su3f6 E C D).toReal * (su3d6 A B D).toReal)) = 0 from h]; norm_num)

/-- Ultra-fast sparse contraction `(∑_E M_E · X_A · N_E)_{B,C}` walking only nonzero entries
    (`≤ 2` entries per row, `~64×` fewer operations than dense triple sums!). -/
def bilocalSparse6 (Mrow Xrow : Fin 8 → Fin 8 → List (Fin 8 × ZSqrt3))
    (N : Fin 8 → Fin 8 → Fin 8 → ZSqrt3) (A B C : Fin 8) : ZSqrt3 :=
  ZSqrt3.sumFin8 (fun E =>
    rowDot (Mrow E B) (fun D₁ =>
      rowDot (Xrow A D₁) (fun D₂ => N E D₂ C)))

private lemma toReal_bilocalSparse6 (Mrow Xrow : Fin 8 → Fin 8 → List (Fin 8 × ZSqrt3))
    (hMnd : ∀ E B, ((Mrow E B).map Prod.fst).Nodup)
    (hXnd : ∀ A D₁, ((Xrow A D₁).map Prod.fst).Nodup)
    (N : Fin 8 → Fin 8 → Fin 8 → ZSqrt3) (A B C : Fin 8) :
    (bilocalSparse6 Mrow Xrow N A B C).toReal =
      ∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (rowLookup (Mrow E B) D₁).toReal * (rowLookup (Xrow A D₁) D₂).toReal * (N E D₂ C).toReal := by
  unfold bilocalSparse6
  rw [ZSqrt3.toReal_sumFin8]
  refine Finset.sum_congr rfl fun E _ => ?_
  rw [toReal_rowDot_eq_sum _ (hMnd E B)]
  refine Finset.sum_congr rfl fun D₁ _ => ?_
  rw [toReal_rowDot_eq_sum _ (hXnd A D₁), Finset.mul_sum]
  refine Finset.sum_congr rfl fun D₂ _ => by ring

private lemma hTTf_check : ∀ A B C : Fin 8, bilocalSparse6 su3f6Row su3f6Row su3f6 A B C = ⟨-54, 0⟩ * su3f6 A B C := by decide
private lemma hTTd_check : ∀ A B C : Fin 8, bilocalSparse6 su3f6Row su3d6Row su3f6 A B C = ⟨-54, 0⟩ * su3d6 A B C := by decide
private lemma hDDf_check : ∀ A B C : Fin 8, bilocalSparse6 su3d6Row su3f6Row su3d6 A B C = ⟨30, 0⟩ * su3f6 A B C := by decide
private lemma hDDd_check : ∀ A B C : Fin 8, bilocalSparse6 su3d6Row su3d6Row su3d6 A B C = ⟨-18, 0⟩ * su3d6 A B C := by decide
private lemma hTDd_check : ∀ A B C : Fin 8,
    bilocalSparse6 su3f6Row su3d6Row su3d6 A B C + bilocalSparse6 su3d6Row su3d6Row su3f6 A B C =
      ⟨-60, 0⟩ * su3f6 A B C := by decide
private lemma hTDf_check : ∀ A B C : Fin 8,
    bilocalSparse6 su3f6Row su3f6Row su3d6 A B C + bilocalSparse6 su3d6Row su3f6Row su3f6 A B C =
      ⟨108, 0⟩ * su3d6 A B C := by decide

/-- **Exact 512-Dimensional Bilocal Operator Identities (`O_{TT}` Blind vs `O_{DD}` Separating & `O_{TD}` Off-Diagonal)**:
    Acting on `8_0 ⊗ 8_1 ⊗ 8_2` via the `(1, 2)` slot embedding `1_0 ⊗ O_{12}` with
    `(T_adj^E)_{BD} = -i f_{EBD}` and `(D_adj^E)_{BD} = d_{EBD}` (with equivalent action on any
    other pair of slots by `S_3` slot symmetry of `f_{ABC}` and `d_{ABC}`):
    - `O_{TT} f = -(3/2) f` and `O_{TT} d = -(3/2) d` (`-(3/2) I_2` in `{|f⟩, |d⟩}` — blind!),
    - `O_{DD} f = (5/6) f` and `O_{DD} d = -(1/2) d` (`diag(5/6, -1/2)` in `{|f⟩, |d⟩}` — separating!),
    - `O_{TD}` maps `d ↦ (5i/6) f` and `f ↦ -(3i/2) d` (`-(√5/2) σ_y` on orthonormal `{|f⟩, |d⟩}`).
    (The commutator `O_{comm} = i [O_{DD}, O_{TD}]` is checked in full 512D in `python/mod1_multiprobe_qrf_clock.py`.) -/
private lemma triple_div_216 (u v w : Fin 8 → Fin 8 → Fin 8 → ZSqrt3) (A B C : Fin 8) :
    (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
      ((u E B D₁).toReal / 6) * ((v A D₁ D₂).toReal / 6) * ((w E D₂ C).toReal / 6)) =
    (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
      (u E B D₁).toReal * (v A D₁ D₂).toReal * (w E D₂ C).toReal) / 216 := by
  simp only [Finset.sum_div]
  refine Finset.sum_congr rfl fun E _ => Finset.sum_congr rfl fun D₁ _ =>
    Finset.sum_congr rfl fun D₂ _ => by ring

theorem su3_bilocal_operators_512d_identities :
    (∀ A B C : Fin 8,
      (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3f E B D₁ * su3f A D₁ D₂ * su3f E D₂ C) =
        -(3 / 2 : ℝ) * su3f A B C) ∧
    (∀ A B C : Fin 8,
      (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3f E B D₁ * su3d A D₁ D₂ * su3f E D₂ C) =
        -(3 / 2 : ℝ) * su3d A B C) ∧
    (∀ A B C : Fin 8,
      (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3d E B D₁ * su3f A D₁ D₂ * su3d E D₂ C) =
        (5 / 6 : ℝ) * su3f A B C) ∧
    (∀ A B C : Fin 8,
      (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3d E B D₁ * su3d A D₁ D₂ * su3d E D₂ C) =
        -(1 / 2 : ℝ) * su3d A B C) ∧
    (∀ A B C : Fin 8,
      (-(1 / 2 : ℝ) * ∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
          (su3f E B D₁ * su3d A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3d A D₁ D₂ * su3f E D₂ C)) =
        (5 / 6 : ℝ) * su3f A B C) ∧
    (∀ A B C : Fin 8,
      (-(1 / 2 : ℝ) * ∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
          (su3f E B D₁ * su3f A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3f A D₁ D₂ * su3f E D₂ C)) =
        -(3 / 2 : ℝ) * su3d A B C) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro A B C
    have h := congr_arg ZSqrt3.toReal (hTTf_check A B C)
    rw [toReal_bilocalSparse6 _ _ su3f6Row_nodup su3f6Row_nodup, ZSqrt3.toReal_mul] at h
    have hc : ZSqrt3.toReal ⟨-54, 0⟩ = -54 := by simp [ZSqrt3.toReal]
    rw [hc] at h
    have h' : (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f6 E B D₁).toReal * (su3f6 A D₁ D₂).toReal * (su3f6 E D₂ C).toReal) =
        -54 * (su3f6 A B C).toReal := h
    simp only [su3f]; rw [triple_div_216 su3f6 su3f6 su3f6 A B C, h']; ring
  · intro A B C
    have h := congr_arg ZSqrt3.toReal (hTTd_check A B C)
    rw [toReal_bilocalSparse6 _ _ su3f6Row_nodup su3d6Row_nodup, ZSqrt3.toReal_mul] at h
    have hc : ZSqrt3.toReal ⟨-54, 0⟩ = -54 := by simp [ZSqrt3.toReal]
    rw [hc] at h
    have h' : (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f6 E B D₁).toReal * (su3d6 A D₁ D₂).toReal * (su3f6 E D₂ C).toReal) =
        -54 * (su3d6 A B C).toReal := h
    simp only [su3f, su3d]; rw [triple_div_216 su3f6 su3d6 su3f6 A B C, h']; ring
  · intro A B C
    have h := congr_arg ZSqrt3.toReal (hDDf_check A B C)
    rw [toReal_bilocalSparse6 _ _ su3d6Row_nodup su3f6Row_nodup, ZSqrt3.toReal_mul] at h
    have hc : ZSqrt3.toReal ⟨30, 0⟩ = 30 := by simp [ZSqrt3.toReal]
    rw [hc] at h
    have h' : (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3d6 E B D₁).toReal * (su3f6 A D₁ D₂).toReal * (su3d6 E D₂ C).toReal) =
        30 * (su3f6 A B C).toReal := h
    simp only [su3f, su3d]; rw [triple_div_216 su3d6 su3f6 su3d6 A B C, h']; ring
  · intro A B C
    have h := congr_arg ZSqrt3.toReal (hDDd_check A B C)
    rw [toReal_bilocalSparse6 _ _ su3d6Row_nodup su3d6Row_nodup, ZSqrt3.toReal_mul] at h
    have hc : ZSqrt3.toReal ⟨-18, 0⟩ = -18 := by simp [ZSqrt3.toReal]
    rw [hc] at h
    have h' : (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3d6 E B D₁).toReal * (su3d6 A D₁ D₂).toReal * (su3d6 E D₂ C).toReal) =
        -18 * (su3d6 A B C).toReal := h
    simp only [su3d]; rw [triple_div_216 su3d6 su3d6 su3d6 A B C, h']; ring
  · intro A B C
    have h := congr_arg ZSqrt3.toReal (hTDd_check A B C)
    rw [ZSqrt3.toReal_add, toReal_bilocalSparse6 _ _ su3f6Row_nodup su3d6Row_nodup,
      toReal_bilocalSparse6 _ _ su3d6Row_nodup su3d6Row_nodup, ZSqrt3.toReal_mul] at h
    have hc : ZSqrt3.toReal ⟨-60, 0⟩ = -60 := by simp [ZSqrt3.toReal]
    rw [hc] at h
    have h' : (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f6 E B D₁).toReal * (su3d6 A D₁ D₂).toReal * (su3d6 E D₂ C).toReal) +
        (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3d6 E B D₁).toReal * (su3d6 A D₁ D₂).toReal * (su3f6 E D₂ C).toReal) =
        -60 * (su3f6 A B C).toReal := h
    simp only [su3f, su3d, Finset.sum_add_distrib]
    rw [triple_div_216 su3f6 su3d6 su3d6 A B C, triple_div_216 su3d6 su3d6 su3f6 A B C, ← add_div, h']
    ring
  · intro A B C
    have h := congr_arg ZSqrt3.toReal (hTDf_check A B C)
    rw [ZSqrt3.toReal_add, toReal_bilocalSparse6 _ _ su3f6Row_nodup su3f6Row_nodup,
      toReal_bilocalSparse6 _ _ su3d6Row_nodup su3f6Row_nodup, ZSqrt3.toReal_mul] at h
    have hc : ZSqrt3.toReal ⟨108, 0⟩ = 108 := by simp [ZSqrt3.toReal]
    rw [hc] at h
    have h' : (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f6 E B D₁).toReal * (su3f6 A D₁ D₂).toReal * (su3d6 E D₂ C).toReal) +
        (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3d6 E B D₁).toReal * (su3f6 A D₁ D₂).toReal * (su3f6 E D₂ C).toReal) =
        108 * (su3d6 A B C).toReal := h
    simp only [su3f, su3d, Finset.sum_add_distrib]
    rw [triple_div_216 su3f6 su3f6 su3d6 A B C, triple_div_216 su3d6 su3f6 su3f6 A B C, ← add_div, h']
    ring

/-- **Exact `2 × 2` Matrix Representation of `1_0 ⊗ O_{12}` (`O_{TT}`, `O_{DD}`, `O_{TD}`) in Orthonormal `{|f⟩, |d⟩}`**:
    Evaluated in the `(1, 2)` slot embedding `1_0 ⊗ O_{12}` (equivalent on any pair of slots by `S_3` symmetry):
    - `O_{TT}|_{span{|f⟩,|d⟩}} = !![-3/2, 0; 0, -3/2]` (blind to `|f⟩` vs `|d⟩`),
    - `O_{DD}|_{span{|f⟩,|d⟩}} = !![5/6, 0; 0, -1/2]` (strictly separating `|f⟩` and `|d⟩`),
    - `O_{TD}|_{span{|f⟩,|d⟩}} = !![0, i √5 / 2; -i √5 / 2, 0] = -(√5/2) σ_y` (exact off-diagonal generator!).
    (Full 512D verification of `O_{comm} = i [O_{DD}, O_{TD}] = -(2√5/3) σ_x` is performed in Python `mod1`.) -/
theorem su3_bilocal_2x2_matrix_identities :
    let ketF : Fin 8 → Fin 8 → Fin 8 → ℝ := fun A B C => su3f A B C / Real.sqrt 24
    let ketD : Fin 8 → Fin 8 → Fin 8 → ℝ := fun A B C => su3d A B C / Real.sqrt (40 / 3)
    let inner512 (u v : Fin 8 → Fin 8 → Fin 8 → ℝ) : ℝ :=
      ∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, u A B C * v A B C
    let inner512C (u v : Fin 8 → Fin 8 → Fin 8 → ℂ) : ℂ :=
      ∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, star (u A B C) * v A B C
    let applyTT (v : Fin 8 → Fin 8 → Fin 8 → ℝ) : Fin 8 → Fin 8 → Fin 8 → ℝ :=
      fun A B C => ∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3f E B D₁ * v A D₁ D₂ * su3f E D₂ C
    let applyDD (v : Fin 8 → Fin 8 → Fin 8 → ℝ) : Fin 8 → Fin 8 → Fin 8 → ℝ :=
      fun A B C => ∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3d E B D₁ * v A D₁ D₂ * su3d E D₂ C
    let applyTD (v : Fin 8 → Fin 8 → Fin 8 → ℝ) : Fin 8 → Fin 8 → Fin 8 → ℂ :=
      fun A B C => Complex.I *
        Complex.ofReal (-(1 / 2 : ℝ) * ∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
            (su3f E B D₁ * v A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * v A D₁ D₂ * su3f E D₂ C))
    let ketFC : Fin 8 → Fin 8 → Fin 8 → ℂ := fun A B C => (ketF A B C : ℂ)
    let ketDC : Fin 8 → Fin 8 → Fin 8 → ℂ := fun A B C => (ketD A B C : ℂ)
    (!![inner512 ketF (applyTT ketF), inner512 ketF (applyTT ketD);
        inner512 ketD (applyTT ketF), inner512 ketD (applyTT ketD)] =
      !![-(3 / 2 : ℝ), (0 : ℝ); (0 : ℝ), -(3 / 2 : ℝ)]) ∧
    (!![inner512 ketF (applyDD ketF), inner512 ketF (applyDD ketD);
        inner512 ketD (applyDD ketF), inner512 ketD (applyDD ketD)] =
      !![(5 / 6 : ℝ), (0 : ℝ); (0 : ℝ), -(1 / 2 : ℝ)]) ∧
    (!![inner512C ketFC (applyTD ketF), inner512C ketFC (applyTD ketD);
        inner512C ketDC (applyTD ketF), inner512C ketDC (applyTD ketD)] =
      !![(0 : ℂ), Complex.I * ((Real.sqrt 5 / 2 : ℝ) : ℂ);
         -(Complex.I * ((Real.sqrt 5 / 2 : ℝ) : ℂ)), (0 : ℂ)]) := by
  intro ketF ketD inner512 inner512C applyTT applyDD applyTD ketFC ketDC
  obtain ⟨hf_n, hd_n, hfd_o, _, _⟩ := su3_intertwiner_norms_orthogonality_parities
  obtain ⟨hTTf, hTTd, hDDf, hDDd, hTDd, hTDf⟩ := su3_bilocal_operators_512d_identities
  have h24 : Real.sqrt 24 * Real.sqrt 24 = 24 := Real.mul_self_sqrt (by norm_num)
  have h40 : Real.sqrt (40 / 3) * Real.sqrt (40 / 3) = 40 / 3 := Real.mul_self_sqrt (by norm_num)
  have hff : inner512 ketF ketF = 1 := by
    have h : inner512 ketF ketF = (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3f A B C) ^ 2) / 24 := by
      simp only [inner512, ketF, Finset.sum_div]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => ?_
      rw [div_mul_div_comm, h24, sq]
    rw [h, hf_n]; norm_num
  have hdd : inner512 ketD ketD = 1 := by
    have h : inner512 ketD ketD = (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, (su3d A B C) ^ 2) / (40 / 3) := by
      simp only [inner512, ketD, Finset.sum_div]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => ?_
      rw [div_mul_div_comm, h40, sq]
    rw [h, hd_n]; norm_num
  have hfd : inner512 ketF ketD = 0 := by
    have h : inner512 ketF ketD =
        (∑ A : Fin 8, ∑ B : Fin 8, ∑ C : Fin 8, su3f A B C * su3d A B C) /
          (Real.sqrt 24 * Real.sqrt (40 / 3)) := by
      simp only [inner512, ketF, ketD, Finset.sum_div]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => by ring
    rw [h, hfd_o, zero_div]
  have hdf : inner512 ketD ketF = 0 := by
    have hsym : inner512 ketD ketF = inner512 ketF ketD := by
      simp only [inner512]
      refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
        Finset.sum_congr rfl fun C _ => mul_comm _ _
    rw [hsym, hfd]
  have heig : ∀ (op : (Fin 8 → Fin 8 → Fin 8 → ℝ) → Fin 8 → Fin 8 → Fin 8 → ℝ)
      (v : Fin 8 → Fin 8 → Fin 8 → ℝ) (c : ℝ),
      (∀ A B C, op v A B C = c * v A B C) →
      ∀ u, inner512 u (op v) = c * inner512 u v := by
    intro op v c hc u
    simp only [inner512, Finset.mul_sum]
    refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
      Finset.sum_congr rfl fun C _ => by rw [hc A B C]; ring
  have hTT_kf : ∀ A B C, applyTT ketF A B C = -(3 / 2 : ℝ) * ketF A B C := by
    intro A B C
    have h : applyTT ketF A B C =
        (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3f E B D₁ * su3f A D₁ D₂ * su3f E D₂ C) / Real.sqrt 24 := by
      simp only [applyTT, ketF, Finset.sum_div]
      refine Finset.sum_congr rfl fun E _ => Finset.sum_congr rfl fun D₁ _ =>
        Finset.sum_congr rfl fun D₂ _ => by ring
    rw [h, hTTf A B C]; simp only [ketF]; ring
  have hTT_kd : ∀ A B C, applyTT ketD A B C = -(3 / 2 : ℝ) * ketD A B C := by
    intro A B C
    have h : applyTT ketD A B C =
        (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3f E B D₁ * su3d A D₁ D₂ * su3f E D₂ C) / Real.sqrt (40 / 3) := by
      simp only [applyTT, ketD, Finset.sum_div]
      refine Finset.sum_congr rfl fun E _ => Finset.sum_congr rfl fun D₁ _ =>
        Finset.sum_congr rfl fun D₂ _ => by ring
    rw [h, hTTd A B C]; simp only [ketD]; ring
  have hDD_kf : ∀ A B C, applyDD ketF A B C = (5 / 6 : ℝ) * ketF A B C := by
    intro A B C
    have h : applyDD ketF A B C =
        (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3d E B D₁ * su3f A D₁ D₂ * su3d E D₂ C) / Real.sqrt 24 := by
      simp only [applyDD, ketF, Finset.sum_div]
      refine Finset.sum_congr rfl fun E _ => Finset.sum_congr rfl fun D₁ _ =>
        Finset.sum_congr rfl fun D₂ _ => by ring
    rw [h, hDDf A B C]; simp only [ketF]; ring
  have hDD_kd : ∀ A B C, applyDD ketD A B C = -(1 / 2 : ℝ) * ketD A B C := by
    intro A B C
    have h : applyDD ketD A B C =
        (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, su3d E B D₁ * su3d A D₁ D₂ * su3d E D₂ C) / Real.sqrt (40 / 3) := by
      simp only [applyDD, ketD, Finset.sum_div]
      refine Finset.sum_congr rfl fun E _ => Finset.sum_congr rfl fun D₁ _ =>
        Finset.sum_congr rfl fun D₂ _ => by ring
    rw [h, hDDd A B C]; simp only [ketD]; ring
  have hTD_scale_d : (5 / 6 : ℝ) * Real.sqrt 24 / Real.sqrt (40 / 3) = Real.sqrt 5 / 2 := by
    have hpos2 : (0 : ℝ) ≤ Real.sqrt 5 / 2 := by positivity
    have hpos_l : (0 : ℝ) ≤ (5 / 6 : ℝ) * Real.sqrt 24 / Real.sqrt (40 / 3) := by positivity
    rw [← Real.sqrt_sq hpos_l, ← Real.sqrt_sq hpos2]
    congr 1
    simp only [div_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 24),
      Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 40 / 3), Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)]
    norm_num
  have hTD_scale_f : -(3 / 2 : ℝ) * Real.sqrt (40 / 3) / Real.sqrt 24 = -(Real.sqrt 5 / 2) := by
    have hpos_r : (0 : ℝ) ≤ (3 / 2 : ℝ) * Real.sqrt (40 / 3) / Real.sqrt 24 := by positivity
    have hpos2 : (0 : ℝ) ≤ Real.sqrt 5 / 2 := by positivity
    have habs : (3 / 2 : ℝ) * Real.sqrt (40 / 3) / Real.sqrt 24 = Real.sqrt 5 / 2 := by
      rw [← Real.sqrt_sq hpos_r, ← Real.sqrt_sq hpos2]
      congr 1
      simp only [div_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 40 / 3),
        Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 24), Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 5)]
      norm_num
    rw [neg_mul, neg_div, habs]
  have hsum3_div : ∀ (F : Fin 8 → Fin 8 → Fin 8 → ℝ) (c : ℝ),
      (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, F E D₁ D₂ / c) =
      (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8, F E D₁ D₂) / c := by
    intro F c; simp only [Finset.sum_div]
  have hTD_kd : ∀ A B C, applyTD ketD A B C = Complex.I * (((Real.sqrt 5 / 2 : ℝ) * ketF A B C : ℝ) : ℂ) := by
    intro A B C
    dsimp only [applyTD]
    apply congrArg (Complex.I * ·)
    apply congrArg Complex.ofReal
    have hterm : ∀ E D₁ D₂ : Fin 8,
        su3f E B D₁ * ketD A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * ketD A D₁ D₂ * su3f E D₂ C =
        (su3f E B D₁ * su3d A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3d A D₁ D₂ * su3f E D₂ C) / Real.sqrt (40 / 3) := by
      intro E D₁ D₂; dsimp only [ketD]; ring
    have hdiv : -(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f E B D₁ * ketD A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * ketD A D₁ D₂ * su3f E D₂ C)) =
        (-(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f E B D₁ * su3d A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3d A D₁ D₂ * su3f E D₂ C))) / Real.sqrt (40 / 3) := by
      calc -(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
              (su3f E B D₁ * ketD A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * ketD A D₁ D₂ * su3f E D₂ C))
          = -(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
              (su3f E B D₁ * su3d A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3d A D₁ D₂ * su3f E D₂ C) / Real.sqrt (40 / 3)) := by
            simp_rw [hterm]
        _ = -(1 / 2 : ℝ) * ((∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
              (su3f E B D₁ * su3d A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3d A D₁ D₂ * su3f E D₂ C)) / Real.sqrt (40 / 3)) := by
            rw [hsum3_div]
        _ = _ := by rw [mul_div_assoc]
    rw [hdiv, hTDd A B C]
    have h24_ne : Real.sqrt 24 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
    calc (5 / 6 : ℝ) * su3f A B C / Real.sqrt (40 / 3)
        = ((5 / 6 : ℝ) * Real.sqrt 24 / Real.sqrt (40 / 3)) * (su3f A B C / Real.sqrt 24) := by
          field_simp [h24_ne]
      _ = (Real.sqrt 5 / 2) * ketF A B C := by rw [hTD_scale_d]
  have hTD_kf : ∀ A B C, applyTD ketF A B C = Complex.I * ((-(Real.sqrt 5 / 2 : ℝ) * ketD A B C : ℝ) : ℂ) := by
    intro A B C
    dsimp only [applyTD]
    apply congrArg (Complex.I * ·)
    apply congrArg Complex.ofReal
    have hterm : ∀ E D₁ D₂ : Fin 8,
        su3f E B D₁ * ketF A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * ketF A D₁ D₂ * su3f E D₂ C =
        (su3f E B D₁ * su3f A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3f A D₁ D₂ * su3f E D₂ C) / Real.sqrt 24 := by
      intro E D₁ D₂; dsimp only [ketF]; ring
    have hdiv : -(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f E B D₁ * ketF A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * ketF A D₁ D₂ * su3f E D₂ C)) =
        (-(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
        (su3f E B D₁ * su3f A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3f A D₁ D₂ * su3f E D₂ C))) / Real.sqrt 24 := by
      calc -(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
              (su3f E B D₁ * ketF A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * ketF A D₁ D₂ * su3f E D₂ C))
          = -(1 / 2 : ℝ) * (∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
              (su3f E B D₁ * su3f A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3f A D₁ D₂ * su3f E D₂ C) / Real.sqrt 24) := by
            simp_rw [hterm]
        _ = -(1 / 2 : ℝ) * ((∑ E : Fin 8, ∑ D₁ : Fin 8, ∑ D₂ : Fin 8,
              (su3f E B D₁ * su3f A D₁ D₂ * su3d E D₂ C + su3d E B D₁ * su3f A D₁ D₂ * su3f E D₂ C)) / Real.sqrt 24) := by
            rw [hsum3_div]
        _ = _ := by rw [mul_div_assoc]
    rw [hdiv, hTDf A B C]
    have h40_ne : Real.sqrt (40 / 3) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
    calc -(3 / 2 : ℝ) * su3d A B C / Real.sqrt 24
        = (-(3 / 2 : ℝ) * Real.sqrt (40 / 3) / Real.sqrt 24) * (su3d A B C / Real.sqrt (40 / 3)) := by
          field_simp [h40_ne]
      _ = -(Real.sqrt 5 / 2) * ketD A B C := by rw [hTD_scale_f]
  have hinnerC : ∀ (u w : Fin 8 → Fin 8 → Fin 8 → ℝ) (c : ℝ),
      inner512C (fun A B C => (u A B C : ℂ)) (fun A B C => Complex.I * ((c * w A B C : ℝ) : ℂ)) =
        Complex.I * ((c * inner512 u w : ℝ) : ℂ) := by
    intro u w c
    simp only [inner512C, inner512, Complex.star_def, Complex.conj_ofReal, Complex.ofReal_mul,
      Complex.ofReal_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
      Finset.sum_congr rfl fun C _ => by ring
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [heig applyTT ketF _ hTT_kf, heig applyTT ketD _ hTT_kd, hff, hdd, hfd, hdf]
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [heig applyDD ketF _ hDD_kf, heig applyDD ketD _ hDD_kd, hff, hdd, hfd, hdf]
  · ext i j
    fin_cases i <;> fin_cases j
    · simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one, ketFC]
      have h := hinnerC ketF ketD (-(Real.sqrt 5 / 2))
      have heq : inner512C (fun A B C => (ketF A B C : ℂ)) (applyTD ketF) =
          inner512C (fun A B C => (ketF A B C : ℂ)) (fun A B C => Complex.I * ((-(Real.sqrt 5 / 2) * ketD A B C : ℝ) : ℂ)) := by
        simp only [inner512C]; refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
          Finset.sum_congr rfl fun C _ => by rw [hTD_kf A B C]
      rw [heq, h, hfd]; simp
    · simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one, ketFC]
      have h := hinnerC ketF ketF (Real.sqrt 5 / 2)
      have heq : inner512C (fun A B C => (ketF A B C : ℂ)) (applyTD ketD) =
          inner512C (fun A B C => (ketF A B C : ℂ)) (fun A B C => Complex.I * (((Real.sqrt 5 / 2) * ketF A B C : ℝ) : ℂ)) := by
        simp only [inner512C]; refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
          Finset.sum_congr rfl fun C _ => by rw [hTD_kd A B C]
      rw [heq, h, hff]; simp
    · simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one, ketDC]
      have h := hinnerC ketD ketD (-(Real.sqrt 5 / 2))
      have heq : inner512C (fun A B C => (ketD A B C : ℂ)) (applyTD ketF) =
          inner512C (fun A B C => (ketD A B C : ℂ)) (fun A B C => Complex.I * ((-(Real.sqrt 5 / 2) * ketD A B C : ℝ) : ℂ)) := by
        simp only [inner512C]; refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
          Finset.sum_congr rfl fun C _ => by rw [hTD_kf A B C]
      rw [heq, h, hdd]; simp
    · simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one, ketDC]
      have h := hinnerC ketD ketF (Real.sqrt 5 / 2)
      have heq : inner512C (fun A B C => (ketD A B C : ℂ)) (applyTD ketD) =
          inner512C (fun A B C => (ketD A B C : ℂ)) (fun A B C => Complex.I * (((Real.sqrt 5 / 2) * ketF A B C : ℝ) : ℂ)) := by
        simp only [inner512C]; refine Finset.sum_congr rfl fun A _ => Finset.sum_congr rfl fun B _ =>
          Finset.sum_congr rfl fun C _ => by rw [hTD_kd A B C]
      rw [heq, h, hdf]; simp

end OSTQD_BFSS_HOLONOMY_QRF
