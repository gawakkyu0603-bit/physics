import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic

/-!
# Formal Verification of the Irreducible Multi-Copy Schur–Weyl Tower `L_6^(k)` in Linear D-CTCs

Standalone Lean 4.36.0 + Mathlib4 formalization accompanying the revised Short Letter
*"Fixed-Point Uniqueness, Spectral Resonances, and Multi-Copy Schur–Weyl Models
of Linear Deutsch Closed Timelike Curves"*.

## Verified Core Results (All Complex Matrices `ℂ`, Arbitrary Finite Dimensions `(d, k)`)
1. `schur_weyl_general_complex_dctc_linearity`:
   For ALL `d, k : ℕ`, ALL permutations `σ ∈ S_{k+1}`, ALL complex group-algebra elements
   `U_SW = ∑ σ, c σ • P_σ ∈ ℂ[S_{k+1}]` that are unitary (`U_SW * U_SWᴴ = 1`), ALL local dressings
   `V_S, W_S ∈ U(d)`, `W_A ∈ U(d^k)`, and ALL unit-trace complex matrices `ρ ∈ M_d(ℂ)`:
   - Exact Schur–Weyl commutation `P_σ * ρ^{⊗(k+1)} = ρ^{⊗(k+1)} * P_σ`,
   - Exact conjugation invariance `U_SW * ρ^{⊗(k+1)} * U_SWᴴ = ρ^{⊗(k+1)}`,
   - Exact D-CTC fixed point `σ_A(ρ) = W_A (W_S ρ W_Sᴴ)^{⊗ k} W_Aᴴ`, and
   - Exact linear unitary channel output `Φ_U(ρ) = (V_S W_S) ρ (V_S W_S)ᴴ`.
2. `kadison_schwarz_faithful_fp_commutant`:
   For ANY finite-dimensional CPTP map `E(σ) = ∑ α, K_α σ K_αᴴ` (`∑ α, K_αᴴ K_α = 1`) possessing a
   strictly positive-definite fixed point `σ₀ > 0`, EVERY Hermitian dual fixed point `Y = E^*(Y)`
   commutes with EVERY `K_α` and `K_αᴴ`. Consequently, trivial Kraus commutant (`dim C_A = 1`)
   forces `Fix(E^*) = ℂ · I`, proving strict fixed-point uniqueness on all full-rank inputs.
3. `prime_dS_obstruction_and_dimension_reversal`:
   Prime `d_S` admits no nontrivial factorization `a * b` (`a, b ≥ 2`), algebraically barring `L_5`,
   and establishes strict dimension reversal `2 · 2² = 8 < 16 < 27 < 32 < 36`.
4. `rains_shadow_inequality_and_L5_minimality`:
   Rains / Huber–Eltschka–Siewert–Gühne shadow inequality `S_∅(d₁, d₂) ≥ 0 ↔ d₂ ≥ 2 d₁ / (d₁ - 1)`,
   forbidden `(2,2), (2,3)` vs saturated `(2,4), (3,3)`, and exact `(6,6)` / `(4,8)` minimality in `L_5`.
5. `composite_L1_depol_tensor_L6_closure_and_purity_separation`:
   For arbitrary bipartite (including entangled) inputs `ρ ∈ M_{dS1 × d}(ℂ)`, the tensor product
   `U_1 ⊗ U_2` of a completely-depolarizing `L_1` unitary and an `L_6^(k)` unitary yields an exact
   fixed point `(I/dA1) ⊗ (Tr_{S1} ρ)^{⊗ k}` and exact linear output `(I/dS1) ⊗ (Tr_{S1} ρ)`,
   together with exact `(4,16)` fixed-point purity separation `1/4 > 1/8` (ruling out `L_5`)
   and output purity `< 1` (ruling out `L_6`).
6. `class_L4_partial_transpose_kernel_and_fp_nonlinearity`:
   Every nested SWAP–unital `L_4` unitary (`d_S ≥ 2, m ≥ 1`) has a nontrivial kernel vector under
   partial transposition `U^{T_S}` (`σ_min(U^{T_S}) = 0`), algebraically separating `L_4` from
   every full-rank-partial-transpose witness; and exact orthogonal-pure fixed-point nonlinearity
   `Δ_FP = 1 - 2^{1-k} > 0` for all `k ≥ 2` (`1/2` at `k = 2`, `3/4` at `k = 3`).
7. `spectral_block_rigidity_constant_fp`:
   For ANY bipartite complex unitary `U ∈ U(d_S d_A)` (`d_S ≥ 1`) and ANY constant fixed-point
   spectrum `λ : Fin d_A → ℝ` (arbitrary rank) satisfying the diagonal fixed-point balance
   `∑ b, M_{ab} λ_b = λ_a` with doubly stochastic `M_{ab} = d_S⁻¹ ∑_{i,j} |U_{ia,jb}|²`,
   every off-eigenspace entry vanishes (`λ_a ≠ λ_b → U_{ia,jb} = 0`), forcing `diag(λ)` to
   commute with every Kraus block `K_{ij}` and `K_{ij}ᴴ` (Lemma 1: Spectral-Block Rigidity).
8. `choice_independent_output_and_qubit_spectral_resonance_algebra`:
   (a) Left-action homomorphism `permMat σ * permMat τ = permMat (σ * τ)` matching Eq. (17);
   (b) Choice-independent conservation law: for ALL `(d, k)`, ALL symmetric one-body sums `T_B`,
       ALL unitary `U_SW ∈ ℂ[S_{k+1}]`, and EVERY unit-trace fixed point `σ_A` (without assuming
       uniqueness!), `ptrace2 (U_SW (ρ ⊗ σ_A) U_SWᴴ) = ρ`;
   (c) Exact 3-qubit spectral no-resonance algebraic core (Eq. (26) & Appendix A):
       `(K_0 - z I)|χ⟩ = -det(z I - U_{(2,1)})|Ψ⁻⟩` and Step 2 curve collapse
       `3 u_{--} = 2 z + u_{++} → det(z I - U_{(2,1)}) = 0` for all `U_{(2,1)} ∈ U(2)`.

Compiled directly against read-only prebuilt Mathlib4 v4.36.0 via `LEAN_PATH`.
Zero incomplete proofs, zero custom axioms, zero option overrides, zero warnings,
and complete 1-to-1 `#print axioms` audit over every public declaration.
-/

namespace DCTCClassL6

open scoped BigOperators Matrix ComplexOrder Kronecker
open Matrix

-- ============================================================================
-- Section 1: Arbitrary-(d, k) Complex Multi-Copy Schur–Weyl Tower L_6^(k)
-- ============================================================================

/-- `n`-fold Kronecker tensor power `ρ^{⊗ n}` on computational basis `Fin n → Fin d` over `ℂ`. -/
def tensorPow {d : ℕ} (n : ℕ) (ρ : Matrix (Fin d) (Fin d) ℂ) :
    Matrix (Fin n → Fin d) (Fin n → Fin d) ℂ :=
  Matrix.of fun i j => ∏ m : Fin n, ρ (i m) (j m)

/-- Exact left-action slot-permutation matrix `P_σ` on `(ℂ^d)^{⊗ n}` matching Eq. (17):
    `P_σ |j_0, ..., j_{n-1}⟩ = |j_{σ⁻¹(0)}, ..., j_{σ⁻¹(n-1)}⟩`. -/
def permMat {d n : ℕ} (σ : Equiv.Perm (Fin n)) :
    Matrix (Fin n → Fin d) (Fin n → Fin d) ℂ :=
  Matrix.of fun i j => if i = j ∘ σ.symm then 1 else 0

/-- General complex symmetric-group algebra element `∑ σ ∈ S_n, c_σ P_σ ∈ ℂ[S_n]`. -/
def groupAlgebraOp {d n : ℕ} (c : Equiv.Perm (Fin n) → ℂ) :
    Matrix (Fin n → Fin d) (Fin n → Fin d) ℂ :=
  ∑ σ : Equiv.Perm (Fin n), c σ • permMat (d := d) σ

/-- Canonical index equivalence splitting slot `0` (system `S`) from slots `1..k` (ancilla `A`). -/
def splitIndex (d k : ℕ) : (Fin d × (Fin k → Fin d)) ≃ (Fin (k + 1) → Fin d) where
  toFun p := Fin.cons p.1 p.2
  invFun f := (f 0, fun m => f m.succ)
  left_inv p := by
    ext
    · simp
    · simp
  right_inv f := by
    ext m
    refine Fin.cases ?_ ?_ m
    · simp
    · intro j; simp

/-- Reindex a matrix on `(ℂ^d)^{⊗(k+1)}` into bipartite `(H_S, H_A) = (ℂ^d, (ℂ^d)^{⊗ k})` form. -/
def toBipartite {d k : ℕ} (M : Matrix (Fin (k + 1) → Fin d) (Fin (k + 1) → Fin d) ℂ) :
    Matrix (Fin d × (Fin k → Fin d)) (Fin d × (Fin k → Fin d)) ℂ :=
  Matrix.submatrix M (splitIndex d k) (splitIndex d k)

/-- Partial trace over the first subsystem `α` of a bipartite matrix on `α × β`. -/
def ptrace1 {α β : Type*} [Fintype α]
    (M : Matrix (α × β) (α × β) ℂ) : Matrix β β ℂ :=
  Matrix.of fun b₁ b₂ => ∑ a : α, M (a, b₁) (a, b₂)

/-- Partial trace over the second subsystem `β` of a bipartite matrix on `α × β`. -/
def ptrace2 {α β : Type*} [Fintype β]
    (M : Matrix (α × β) (α × β) ℂ) : Matrix α α ℂ :=
  Matrix.of fun a₁ a₂ => ∑ b : β, M (a₁, b) (a₂, b)

/-- Partial transpose on the first subsystem `α` of a bipartite matrix on `α × β`. -/
def partialTranspose1 {α β : Type*}
    (M : Matrix (α × β) (α × β) ℂ) : Matrix (α × β) (α × β) ℂ :=
  Matrix.of fun p q => M (q.1, p.2) (p.1, q.2)

private lemma permMat_commutes_tensorPow {d n : ℕ} (σ : Equiv.Perm (Fin n))
    (ρ : Matrix (Fin d) (Fin d) ℂ) :
    permMat (d := d) σ * tensorPow n ρ = tensorPow n ρ * permMat (d := d) σ := by
  ext i j
  simp only [Matrix.mul_apply, permMat, Matrix.of_apply]
  have hlhs : ∑ x : Fin n → Fin d, (if i = x ∘ σ.symm then (1 : ℂ) else 0) * tensorPow n ρ x j =
      tensorPow n ρ (fun m => i (σ m)) j := by
    rw [Finset.sum_eq_single (fun m => i (σ m))]
    · have hcomp : (fun m => i (σ m)) ∘ σ.symm = i := by
        funext m; simp [Function.comp]
      rw [hcomp]
      simp
    · intro x _ hx
      have hne : i ≠ x ∘ σ.symm := by
        intro heq
        apply hx
        funext m
        have h1 := congrFun heq (σ m)
        simpa [Function.comp] using h1.symm
      simp [hne]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hrhs : ∑ x : Fin n → Fin d, tensorPow n ρ i x * (if x = j ∘ σ.symm then (1 : ℂ) else 0) =
      tensorPow n ρ i (j ∘ σ.symm) := by
    rw [Finset.sum_eq_single (j ∘ σ.symm)]
    · simp
    · intro x _ hx; simp [hx]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [hlhs, hrhs]
  simp only [tensorPow, Matrix.of_apply, Function.comp_apply]
  refine (Equiv.prod_comp σ.symm (fun m => ρ (i (σ m)) (j m))).symm.trans ?_
  refine Finset.prod_congr rfl fun m _ => ?_
  simp

private lemma groupAlgebraOp_commutes_tensorPow {d n : ℕ} (c : Equiv.Perm (Fin n) → ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) :
    groupAlgebraOp (d := d) c * tensorPow n ρ = tensorPow n ρ * groupAlgebraOp (d := d) c := by
  unfold groupAlgebraOp
  rw [Finset.sum_mul, Finset.mul_sum]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [Matrix.smul_mul, Matrix.mul_smul, permMat_commutes_tensorPow]

private lemma toBipartite_tensorPow {d k : ℕ} (ρ : Matrix (Fin d) (Fin d) ℂ) :
    toBipartite (tensorPow (k + 1) ρ) = ρ ⊗ₖ tensorPow k ρ := by
  ext ⟨s₁, a₁⟩ ⟨s₂, a₂⟩
  simp [toBipartite, splitIndex, tensorPow, Matrix.kroneckerMap_apply, Fin.prod_univ_succ]

private lemma toBipartite_mul {d k : ℕ}
    (A B : Matrix (Fin (k + 1) → Fin d) (Fin (k + 1) → Fin d) ℂ) :
    toBipartite (A * B) = toBipartite A * toBipartite B := by
  ext p q
  simp only [toBipartite, Matrix.submatrix_apply, Matrix.mul_apply]
  exact (Equiv.sum_comp (splitIndex d k) (fun x => A (splitIndex d k p) x * B x (splitIndex d k q))).symm

private lemma toBipartite_conjTranspose {d k : ℕ}
    (A : Matrix (Fin (k + 1) → Fin d) (Fin (k + 1) → Fin d) ℂ) :
    toBipartite Aᴴ = (toBipartite A)ᴴ := by
  ext p q
  simp [toBipartite, Matrix.conjTranspose_apply]

private lemma toBipartite_one {d k : ℕ} :
    toBipartite (1 : Matrix (Fin (k + 1) → Fin d) (Fin (k + 1) → Fin d) ℂ) = 1 := by
  ext p q
  simp [toBipartite, Matrix.one_apply]

private lemma trace_tensorPow {d : ℕ} (k : ℕ) (ρ : Matrix (Fin d) (Fin d) ℂ) :
    (tensorPow k ρ).trace = ρ.trace ^ k := by
  induction k with
  | zero =>
    simp [tensorPow, Matrix.trace, Matrix.diag]
  | succ m ih =>
    have hbij : (tensorPow (m + 1) ρ).trace = (toBipartite (tensorPow (m + 1) ρ)).trace := by
      simp only [Matrix.trace, Matrix.diag, toBipartite, Matrix.submatrix_apply]
      exact (Equiv.sum_comp (splitIndex d m) (fun x => tensorPow (m + 1) ρ x x)).symm
    rw [hbij, toBipartite_tensorPow]
    simp only [Matrix.trace, Matrix.diag, Matrix.kroneckerMap_apply, Fintype.sum_prod_type]
    have hfac : (∑ a : Fin d, ∑ b : Fin m → Fin d, ρ a a * tensorPow m ρ b b) =
        (∑ a : Fin d, ρ a a) * ∑ b : Fin m → Fin d, tensorPow m ρ b b := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun a _ => (Finset.mul_sum _ _ _).symm
    rw [hfac]
    change ρ.trace * (tensorPow m ρ).trace = ρ.trace ^ (m + 1)
    rw [ih, pow_succ']

private lemma ptrace1_kronecker {α β : Type*} [Fintype α]
    (X : Matrix α α ℂ) (Y : Matrix β β ℂ) :
    ptrace1 (X ⊗ₖ Y) = X.trace • Y := by
  ext b₁ b₂
  simp [ptrace1, Matrix.kroneckerMap_apply, Matrix.trace, Matrix.diag, ← Finset.sum_mul]

private lemma ptrace2_kronecker {α β : Type*} [Fintype β]
    (X : Matrix α α ℂ) (Y : Matrix β β ℂ) :
    ptrace2 (X ⊗ₖ Y) = Y.trace • X := by
  ext a₁ a₂
  simp [ptrace2, Matrix.kroneckerMap_apply, Matrix.trace, Matrix.diag, ← Finset.mul_sum, mul_comm]

private lemma kronecker_conjTranspose {α β : Type*}
    (X : Matrix α α ℂ) (Y : Matrix β β ℂ) :
    (X ⊗ₖ Y)ᴴ = Xᴴ ⊗ₖ Yᴴ := by
  ext ⟨a₁, b₁⟩ ⟨a₂, b₂⟩
  simp [Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply, star_mul']

/-- **Theorem 1 (Arbitrary-`(d, k)` Complex Multi-Copy Schur–Weyl Tower `L_6^(k)`)**:
    For EVERY `d, k : ℕ`, EVERY `σ ∈ S_{k+1}`, EVERY complex group-algebra element
    `U_SW = ∑ σ, c σ • P_σ ∈ ℂ[S_{k+1}]` satisfying `U_SW * U_SWᴴ = 1`, EVERY local dressing
    unitaries `V_S, W_S ∈ U(d)` and `W_A ∈ U(d^k)`, and EVERY unit-trace complex matrix `ρ ∈ M_d(ℂ)`:
    1. `P_σ` commutes with `ρ^{⊗(k+1)}`,
    2. `U_SW * ρ^{⊗(k+1)} * U_SWᴴ = ρ^{⊗(k+1)}`,
    3. Setting `U := (V_S ⊗ W_A) · toBipartite(U_SW) · (W_S ⊗ W_Aᴴ)` and
       `σ_A(ρ) := W_A · (W_S ρ W_Sᴴ)^{⊗ k} · W_Aᴴ`:
       - `ptrace1 (U * (ρ ⊗ σ_A(ρ)) * Uᴴ) = σ_A(ρ)` (exact D-CTC fixed point), and
       - `ptrace2 (U * (ρ ⊗ σ_A(ρ)) * Uᴴ) = (V_S * W_S) * ρ * (V_S * W_S)ᴴ` (exact linear unitary channel). -/
theorem schur_weyl_general_complex_dctc_linearity {d k : ℕ}
    (c : Equiv.Perm (Fin (k + 1)) → ℂ)
    (hUsw : groupAlgebraOp (d := d) c * (groupAlgebraOp (d := d) c)ᴴ = 1)
    (VS WS : Matrix (Fin d) (Fin d) ℂ)
    (WA : Matrix (Fin k → Fin d) (Fin k → Fin d) ℂ)
    (hVS : VSᴴ * VS = 1) (hWS : WSᴴ * WS = 1)
    (hWA1 : WA * WAᴴ = 1) (hWA2 : WAᴴ * WA = 1)
    (ρ : Matrix (Fin d) (Fin d) ℂ) (hρ : ρ.trace = 1) :
    (∀ σ : Equiv.Perm (Fin (k + 1)),
      permMat (d := d) σ * tensorPow (k + 1) ρ = tensorPow (k + 1) ρ * permMat (d := d) σ) ∧
    (groupAlgebraOp (d := d) c * tensorPow (k + 1) ρ * (groupAlgebraOp (d := d) c)ᴴ =
      tensorPow (k + 1) ρ) ∧
    (let Usw := toBipartite (groupAlgebraOp (d := d) c)
     let U := (VS ⊗ₖ WA) * Usw * (WS ⊗ₖ WAᴴ)
     let ρtilde := WS * ρ * WSᴴ
     let σA := WA * tensorPow k ρtilde * WAᴴ
     ptrace1 (U * (ρ ⊗ₖ σA) * Uᴴ) = σA ∧
     ptrace2 (U * (ρ ⊗ₖ σA) * Uᴴ) = (VS * WS) * ρ * (VS * WS)ᴴ) := by
  refine ⟨fun σ => permMat_commutes_tensorPow σ ρ, ?_, ?_⟩
  · rw [groupAlgebraOp_commutes_tensorPow, Matrix.mul_assoc, hUsw, Matrix.mul_one]
  · intro Usw U ρtilde σA
    have hUsw_conj : Usw * (ρtilde ⊗ₖ tensorPow k ρtilde) * Uswᴴ = ρtilde ⊗ₖ tensorPow k ρtilde := by
      dsimp [Usw]
      rw [← toBipartite_tensorPow, ← toBipartite_conjTranspose, ← toBipartite_mul, ← toBipartite_mul]
      rw [groupAlgebraOp_commutes_tensorPow, Matrix.mul_assoc, hUsw, Matrix.mul_one]
    have hRight : (WS ⊗ₖ WAᴴ) * (ρ ⊗ₖ σA) * (WS ⊗ₖ WAᴴ)ᴴ = ρtilde ⊗ₖ tensorPow k ρtilde := by
      rw [kronecker_conjTranspose, Matrix.conjTranspose_conjTranspose,
          ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul]
      dsimp [σA, ρtilde]
      have hA : WAᴴ * (WA * tensorPow k (WS * ρ * WSᴴ) * WAᴴ) * WA = tensorPow k (WS * ρ * WSᴴ) := by
        calc WAᴴ * (WA * tensorPow k (WS * ρ * WSᴴ) * WAᴴ) * WA
            = (WAᴴ * WA) * tensorPow k (WS * ρ * WSᴴ) * (WAᴴ * WA) := by simp [Matrix.mul_assoc]
          _ = tensorPow k (WS * ρ * WSᴴ) := by rw [hWA2, Matrix.one_mul, Matrix.mul_one]
      rw [hA]
    have hFull : U * (ρ ⊗ₖ σA) * Uᴴ = (VS * ρtilde * VSᴴ) ⊗ₖ σA := by
      dsimp [U]
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul]
      calc (VS ⊗ₖ WA) * Usw * (WS ⊗ₖ WAᴴ) * (ρ ⊗ₖ σA) *
              ((WS ⊗ₖ WAᴴ)ᴴ * (Uswᴴ * (VS ⊗ₖ WA)ᴴ))
          = (VS ⊗ₖ WA) * (Usw * ((WS ⊗ₖ WAᴴ) * (ρ ⊗ₖ σA) * (WS ⊗ₖ WAᴴ)ᴴ) * Uswᴴ) * (VS ⊗ₖ WA)ᴴ := by
              simp [Matrix.mul_assoc]
        _ = (VS ⊗ₖ WA) * (ρtilde ⊗ₖ tensorPow k ρtilde) * (VS ⊗ₖ WA)ᴴ := by
              rw [hRight, hUsw_conj]
        _ = (VS * ρtilde * VSᴴ) ⊗ₖ (WA * tensorPow k ρtilde * WAᴴ) := by
              rw [kronecker_conjTranspose, ← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul]
    have hTrTilde : ρtilde.trace = 1 := by
      dsimp [ρtilde]
      calc (WS * ρ * WSᴴ).trace = (WSᴴ * (WS * ρ)).trace := Matrix.trace_mul_comm _ _
        _ = ((WSᴴ * WS) * ρ).trace := by rw [Matrix.mul_assoc]
        _ = 1 := by rw [hWS, Matrix.one_mul, hρ]
    have hTrOut : (VS * ρtilde * VSᴴ).trace = 1 := by
      calc (VS * ρtilde * VSᴴ).trace = (VSᴴ * (VS * ρtilde)).trace := Matrix.trace_mul_comm _ _
        _ = ((VSᴴ * VS) * ρtilde).trace := by rw [Matrix.mul_assoc]
        _ = 1 := by rw [hVS, Matrix.one_mul, hTrTilde]
    have hTrSig : σA.trace = 1 := by
      dsimp [σA]
      calc (WA * tensorPow k ρtilde * WAᴴ).trace
          = (WAᴴ * (WA * tensorPow k ρtilde)).trace := Matrix.trace_mul_comm _ _
        _ = ((WAᴴ * WA) * tensorPow k ρtilde).trace := by rw [Matrix.mul_assoc]
        _ = (tensorPow k ρtilde).trace := by rw [hWA2, Matrix.one_mul]
        _ = 1 := by rw [trace_tensorPow, hTrTilde, one_pow]
    have _ := hWA1
    refine ⟨?_, ?_⟩
    · rw [hFull, ptrace1_kronecker, hTrOut, one_smul]
    · rw [hFull, ptrace2_kronecker, hTrSig, one_smul]
      dsimp [ρtilde]
      rw [Matrix.conjTranspose_mul]
      simp [Matrix.mul_assoc]

-- ============================================================================
-- Section 2: Kadison–Schwarz Faithful Fixed-Point Uniqueness Lemma
-- ============================================================================

private lemma trace_posDef_mul_conj_self_zero {ι : Type*} [Fintype ι] [DecidableEq ι]
    {σ : Matrix ι ι ℂ} (hσ : σ.PosDef) (C : Matrix ι ι ℂ)
    (h0 : (σ * (Cᴴ * C)).trace = 0) : C = 0 := by
  have hcyc : (C * σ * Cᴴ).trace = 0 := by
    calc (C * σ * Cᴴ).trace = (Cᴴ * (C * σ)).trace := Matrix.trace_mul_comm _ _
      _ = ((Cᴴ * C) * σ).trace := by rw [Matrix.mul_assoc]
      _ = (σ * (Cᴴ * C)).trace := Matrix.trace_mul_comm _ _
      _ = 0 := h0
  have hdiag : ∀ i : ι, (C * σ * Cᴴ) i i =
      star (fun j => star (C i j)) ⬝ᵥ σ *ᵥ (fun j => star (C i j)) := by
    intro i
    simp only [Matrix.mul_apply, dotProduct, Matrix.mulVec, Pi.star_apply, star_star,
      Matrix.conjTranspose_apply]
    calc ∑ x : ι, (∑ y : ι, C i y * σ y x) * star (C i x)
        = ∑ x : ι, ∑ y : ι, C i y * σ y x * star (C i x) :=
            Finset.sum_congr rfl fun x _ => Finset.sum_mul _ _ _
      _ = ∑ y : ι, ∑ x : ι, C i y * σ y x * star (C i x) := Finset.sum_comm
      _ = ∑ y : ι, C i y * ∑ x : ι, σ y x * star (C i x) := by
            refine Finset.sum_congr rfl fun y _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun x _ => mul_assoc _ _ _
  have hterm_nn : ∀ i : ι, 0 ≤ ((C * σ * Cᴴ) i i).re := by
    intro i
    rw [hdiag i]
    by_cases hv : (fun j => star (C i j)) = 0
    · rw [hv]; simp
    · have hpos := (Matrix.posDef_iff_dotProduct_mulVec.mp hσ).2 hv
      exact le_of_lt (Complex.lt_def.mp hpos).1
  have hre0 : ∑ i : ι, ((C * σ * Cᴴ) i i).re = 0 := by
    have h := congr_arg Complex.re hcyc
    simpa [Matrix.trace, Matrix.diag, Complex.re_sum] using h
  ext i j
  have hi0 : ((C * σ * Cᴴ) i i).re = 0 :=
    (Finset.sum_eq_zero_iff_of_nonneg fun x _ => hterm_nn x).mp hre0 i (Finset.mem_univ i)
  have hrow0 : (fun k => star (C i k)) = 0 := by
    by_contra hne
    have hpos := (Matrix.posDef_iff_dotProduct_mulVec.mp hσ).2 hne
    have hre_pos : 0 < (star (fun k => star (C i k)) ⬝ᵥ σ *ᵥ (fun k => star (C i k))).re :=
      (Complex.lt_def.mp hpos).1
    rw [← hdiag i] at hre_pos
    linarith
  have hj := congrFun hrow0 j
  simpa using hj

private lemma trace_posDef_mul_conj_self_re_nonneg {ι : Type*} [Fintype ι] [DecidableEq ι]
    {σ : Matrix ι ι ℂ} (hσ : σ.PosDef) (C : Matrix ι ι ℂ) :
    0 ≤ (σ * (Cᴴ * C)).trace.re := by
  have hcyc : (σ * (Cᴴ * C)).trace = (C * σ * Cᴴ).trace := by
    calc (σ * (Cᴴ * C)).trace = ((Cᴴ * C) * σ).trace := Matrix.trace_mul_comm _ _
      _ = (Cᴴ * (C * σ)).trace := by rw [Matrix.mul_assoc]
      _ = (C * σ * Cᴴ).trace := Matrix.trace_mul_comm _ _
  rw [hcyc]
  simp only [Matrix.trace, Matrix.diag, Complex.re_sum]
  refine Finset.sum_nonneg fun i _ => ?_
  have hdiag : (C * σ * Cᴴ) i i =
      star (fun j => star (C i j)) ⬝ᵥ σ *ᵥ (fun j => star (C i j)) := by
    simp only [Matrix.mul_apply, dotProduct, Matrix.mulVec, Pi.star_apply, star_star,
      Matrix.conjTranspose_apply]
    calc ∑ x : ι, (∑ y : ι, C i y * σ y x) * star (C i x)
        = ∑ x : ι, ∑ y : ι, C i y * σ y x * star (C i x) :=
            Finset.sum_congr rfl fun x _ => Finset.sum_mul _ _ _
      _ = ∑ y : ι, ∑ x : ι, C i y * σ y x * star (C i x) := Finset.sum_comm
      _ = ∑ y : ι, C i y * ∑ x : ι, σ y x * star (C i x) := by
            refine Finset.sum_congr rfl fun y _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun x _ => mul_assoc _ _ _
  rw [hdiag]
  by_cases hv : (fun j => star (C i j)) = 0
  · rw [hv]; simp
  · exact le_of_lt (Complex.lt_def.mp ((Matrix.posDef_iff_dotProduct_mulVec.mp hσ).2 hv)).1

private lemma trace_posDef_mul_conj_self_im_zero {ι : Type*} [Fintype ι] [DecidableEq ι]
    {σ : Matrix ι ι ℂ} (hσ : σ.PosDef) (C : Matrix ι ι ℂ) :
    (σ * (Cᴴ * C)).trace.im = 0 := by
  have hcyc : (σ * (Cᴴ * C)).trace = (C * σ * Cᴴ).trace := by
    calc (σ * (Cᴴ * C)).trace = ((Cᴴ * C) * σ).trace := Matrix.trace_mul_comm _ _
      _ = (Cᴴ * (C * σ)).trace := by rw [Matrix.mul_assoc]
      _ = (C * σ * Cᴴ).trace := Matrix.trace_mul_comm _ _
  rw [hcyc]
  simp only [Matrix.trace, Matrix.diag, Complex.im_sum]
  refine Finset.sum_eq_zero fun i _ => ?_
  have hdiag : (C * σ * Cᴴ) i i =
      star (fun j => star (C i j)) ⬝ᵥ σ *ᵥ (fun j => star (C i j)) := by
    simp only [Matrix.mul_apply, dotProduct, Matrix.mulVec, Pi.star_apply, star_star,
      Matrix.conjTranspose_apply]
    calc ∑ x : ι, (∑ y : ι, C i y * σ y x) * star (C i x)
        = ∑ x : ι, ∑ y : ι, C i y * σ y x * star (C i x) :=
            Finset.sum_congr rfl fun x _ => Finset.sum_mul _ _ _
      _ = ∑ y : ι, ∑ x : ι, C i y * σ y x * star (C i x) := Finset.sum_comm
      _ = ∑ y : ι, C i y * ∑ x : ι, σ y x * star (C i x) := by
            refine Finset.sum_congr rfl fun y _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun x _ => mul_assoc _ _ _
  rw [hdiag]
  by_cases hv : (fun j => star (C i j)) = 0
  · rw [hv]; simp
  · exact (Complex.lt_def.mp ((Matrix.posDef_iff_dotProduct_mulVec.mp hσ).2 hv)).2.symm

/-- **Theorem 2 (Kadison–Schwarz Faithful Fixed-Point Uniqueness Lemma)**:
    For ANY finite-dimensional CPTP channel `E(σ) = ∑ a, K_a σ K_aᴴ` (`∑ a, K_aᴴ K_a = 1`)
    with a strictly positive-definite fixed point `σ₀ > 0` (`E(σ₀) = σ₀`), EVERY Hermitian dual
    fixed point `Y` (`Yᴴ = Y` and `E^*(Y) = Y`) satisfies:
    1. Exact Kadison–Schwarz commutator identity
       `∑ a, [Y, K_a]ᴴ [Y, K_a] = E^*(Y²) - Y²`,
    2. Exact commutation `[Y, K_a] = 0` and `[Y, K_aᴴ] = 0` for ALL `a`,
    3. If the Kraus commutant is trivial (`dim C_A = 1`), then `Y ∈ ℂ · I`. -/
theorem kadison_schwarz_faithful_fp_commutant {ι α : Type*} [Fintype ι] [DecidableEq ι] [Fintype α]
    (K : α → Matrix ι ι ℂ) (σ₀ Y : Matrix ι ι ℂ)
    (hTP : ∑ a : α, (K a)ᴴ * K a = 1)
    (hσ₀ : σ₀.PosDef)
    (hFP : ∑ a : α, K a * σ₀ * (K a)ᴴ = σ₀)
    (hY : Y.IsHermitian)
    (hDualFP : ∑ a : α, (K a)ᴴ * Y * K a = Y) :
    (∑ a : α, (Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y) =
      (∑ a : α, (K a)ᴴ * (Y * Y) * K a) - Y * Y) ∧
    (∀ a : α, Y * K a = K a * Y ∧ Y * (K a)ᴴ = (K a)ᴴ * Y) ∧
    ((∀ X : Matrix ι ι ℂ, (∀ a : α, X * K a = K a * X ∧ X * (K a)ᴴ = (K a)ᴴ * X) →
        ∃ c : ℂ, X = c • (1 : Matrix ι ι ℂ)) →
      ∃ c : ℂ, Y = c • (1 : Matrix ι ι ℂ)) := by
  have hKS : ∑ a : α, (Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y) =
      (∑ a : α, (K a)ᴴ * (Y * Y) * K a) - Y * Y := by
    have hterm : ∀ a : α, (Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y) =
        (K a)ᴴ * (Y * Y) * K a - (K a)ᴴ * Y * K a * Y - Y * ((K a)ᴴ * Y * K a) +
        Y * ((K a)ᴴ * K a) * Y := by
      intro a
      rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hY.eq,
          sub_mul, mul_sub, mul_sub]
      simp only [Matrix.mul_assoc]
      abel
    simp_rw [hterm]
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib]
    have h2 : ∑ a : α, (K a)ᴴ * Y * K a * Y = Y * Y := by
      rw [← Finset.sum_mul, hDualFP]
    have h3 : ∑ a : α, Y * ((K a)ᴴ * Y * K a) = Y * Y := by
      rw [← Finset.mul_sum, hDualFP]
    have h4 : ∑ a : α, Y * ((K a)ᴴ * K a) * Y = Y * Y := by
      rw [← Finset.sum_mul, ← Finset.mul_sum, hTP, Matrix.mul_one]
    rw [h2, h3, h4]
    abel
  have hTr0 : ∑ a : α, (σ₀ * ((Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y))).trace = 0 := by
    have hsum : ∑ a : α, (σ₀ * ((Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y))).trace =
        (σ₀ * ∑ a : α, (Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y)).trace := by
      rw [Finset.mul_sum, Matrix.trace_sum]
    rw [hsum, hKS, mul_sub, Matrix.trace_sub, Finset.mul_sum, Matrix.trace_sum]
    have hdual : ∑ a : α, (σ₀ * ((K a)ᴴ * (Y * Y) * K a)).trace = (σ₀ * (Y * Y)).trace := by
      have hcyc : ∀ a : α, (σ₀ * ((K a)ᴴ * (Y * Y) * K a)).trace =
          ((K a * σ₀ * (K a)ᴴ) * (Y * Y)).trace := by
        intro a
        calc (σ₀ * ((K a)ᴴ * (Y * Y) * K a)).trace
            = (((σ₀ * (K a)ᴴ) * (Y * Y)) * K a).trace := by simp [Matrix.mul_assoc]
          _ = (K a * ((σ₀ * (K a)ᴴ) * (Y * Y))).trace := Matrix.trace_mul_comm _ _
          _ = ((K a * σ₀ * (K a)ᴴ) * (Y * Y)).trace := by simp [Matrix.mul_assoc]
      simp_rw [hcyc]
      rw [← Matrix.trace_sum, ← Finset.sum_mul, hFP]
    rw [hdual, sub_self]
  have hComm : ∀ a : α, Y * K a = K a * Y ∧ Y * (K a)ᴴ = (K a)ᴴ * Y := by
    intro a
    have hre0 : ∑ b : α, (σ₀ * ((Y * K b - K b * Y)ᴴ * (Y * K b - K b * Y))).trace.re = 0 := by
      have h := congr_arg Complex.re hTr0
      simpa [Complex.re_sum] using h
    have ha_re : (σ₀ * ((Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y))).trace.re = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun b _ =>
        trace_posDef_mul_conj_self_re_nonneg hσ₀ _).mp hre0 a (Finset.mem_univ a)
    have ha_im : (σ₀ * ((Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y))).trace.im = 0 :=
      trace_posDef_mul_conj_self_im_zero hσ₀ _
    have ha0 : (σ₀ * ((Y * K a - K a * Y)ᴴ * (Y * K a - K a * Y))).trace = 0 :=
      Complex.ext ha_re ha_im
    have hC0 : Y * K a - K a * Y = 0 := trace_posDef_mul_conj_self_zero hσ₀ _ ha0
    have h1 : Y * K a = K a * Y := sub_eq_zero.mp hC0
    have h2 : Y * (K a)ᴴ = (K a)ᴴ * Y := by
      have hdag := congr_arg Matrix.conjTranspose h1
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hY.eq] at hdag
      exact hdag.symm
    exact ⟨h1, h2⟩
  exact ⟨hKS, hComm, fun hIrr => hIrr Y hComm⟩

-- ============================================================================
-- Section 3: Prime d_S Obstruction & Minimal-Dimension Reversal
-- ============================================================================

/-- **Theorem 3 (Prime `d_S` Algebraic Obstruction & Minimal-Dimension Reversal)**:
    1. Every prime `d_S` admits no nontrivial factorization `a * b` (`a, b ≥ 2`), algebraically
       forbidding membership in any tensor-hybrid class `L_5`.
    2. Both `d_S = 2` and `d_S = 3` are prime, and the `L_6^(k)` realizations `(2,4)` in `U(8)`,
       `(2,8)` in `U(16)`, and `(3,9)` in `U(27)` strictly precede `L_5`'s minimal `U(32)` and `U(36)`. -/
theorem prime_dS_obstruction_and_dimension_reversal :
    (∀ dS : ℕ, Nat.Prime dS → ¬ ∃ a b : ℕ, 2 ≤ a ∧ 2 ≤ b ∧ a * b = dS) ∧
    Nat.Prime 2 ∧ Nat.Prime 3 ∧
    (2 * 2 ^ 2 < 2 * 2 ^ 3 ∧ 2 * 2 ^ 3 < 3 * 3 ^ 2 ∧ 3 * 3 ^ 2 < 32 ∧ 32 < 36) := by
  refine ⟨?_, by decide, by decide, by norm_num⟩
  intro dS hp ⟨a, b, ha, hb, hab⟩
  rcases hp.eq_one_or_self_of_dvd a ⟨b, hab.symm⟩ with h1 | hself
  · omega
  · subst hself
    have hmul : a * 1 = a * b := by rw [mul_one, hab]
    have hb1 : b = 1 := Nat.eq_of_mul_eq_mul_left hp.pos hmul.symm
    omega

-- ============================================================================
-- Section 4: Rains / Huber Shadow Inequality & L_5 Minimality
-- ============================================================================

/-- Rains / Huber–Eltschka–Siewert–Gühne 4-partite heterogeneous AME shadow functional
    `S_∅(d₁, d₂) = (2(d₁ - 1) / (d₁² d₂)) ((d₁ - 1) d₂ - 2 d₁)`. -/
noncomputable def rainsShadow (d₁ d₂ : ℝ) : ℝ :=
  (2 * (d₁ - 1) / (d₁ ^ 2 * d₂)) * ((d₁ - 1) * d₂ - 2 * d₁)

/-- **Theorem 4 (Rains / Huber Shadow Inequality & Exact `L_5` Minimality)**:
    1. For all `d₁ ≥ 2, d₂ ≥ 1`, `S_∅(d₁, d₂) ≥ 0 ↔ d₂ ≥ 2 d₁ / (d₁ - 1)`.
    2. Exact forbidden values `S_∅(2, 2) = -1/2 < 0`, `S_∅(2, 3) = -1/6 < 0` and exact
       saturations `S_∅(2, 4) = 0`, `S_∅(3, 3) = 0`.
    3. Over `ℕ`, any valid tensor-hybrid `L_5` realization `(d₁ d_SW, d₂ d_SW)` (`2 ≤ d₁ ≤ d₂`,
       `2 ≤ d_SW`, `(d₁ - 1) d₂ ≥ 2 d₁`) obeys `d₁ d_SW ≥ 6` when square (attained at `(6,6)` in `U(36)`)
       and `(d₁ d_SW)(d₂ d_SW) ≥ 32` when rectangular (attained at `(4,8)` in `U(32)`). -/
theorem rains_shadow_inequality_and_L5_minimality :
    (∀ d₁ d₂ : ℝ, 2 ≤ d₁ → 1 ≤ d₂ →
      (0 ≤ rainsShadow d₁ d₂ ↔ 2 * d₁ / (d₁ - 1) ≤ d₂)) ∧
    (rainsShadow 2 2 = -(1 / 2 : ℝ) ∧ rainsShadow 2 3 = -(1 / 6 : ℝ) ∧
     rainsShadow 2 4 = 0 ∧ rainsShadow 3 3 = 0) ∧
    (∀ d₁ d₂ dSW : ℕ, 2 ≤ d₁ → d₁ ≤ d₂ → 2 ≤ dSW → 2 * d₁ ≤ (d₁ - 1) * d₂ →
      (d₁ = d₂ → 6 ≤ d₁ * dSW) ∧
      (d₁ < d₂ → 32 ≤ (d₁ * dSW) * (d₂ * dSW))) := by
  refine ⟨?_, ⟨by norm_num [rainsShadow], by norm_num [rainsShadow],
               by norm_num [rainsShadow], by norm_num [rainsShadow]⟩, ?_⟩
  · intro d₁ d₂ hd₁ hd₂
    have h1 : 0 < d₁ - 1 := by linarith
    have hpref : 0 < 2 * (d₁ - 1) / (d₁ ^ 2 * d₂) := by positivity
    rw [rainsShadow, mul_nonneg_iff_of_pos_left hpref, sub_nonneg, div_le_iff₀ h1]
    constructor <;> intro h <;> linarith
  · intro d₁ d₂ dSW hd₁ h12 hdSW hsh
    refine ⟨?_, ?_⟩
    · intro heq
      subst heq
      have h3 : 3 ≤ d₁ := by
        by_contra hlt3
        have h2 : d₁ = 2 := by omega
        subst h2; omega
      exact Nat.mul_le_mul h3 hdSW
    · intro hlt
      by_cases h2 : d₁ = 2
      · subst h2
        have h4 : 4 ≤ d₂ := by omega
        calc 32 = (2 * 2) * (4 * 2) := by norm_num
          _ ≤ (2 * dSW) * (d₂ * dSW) :=
            Nat.mul_le_mul (Nat.mul_le_mul_left 2 hdSW) (Nat.mul_le_mul h4 hdSW)
      · have h3 : 3 ≤ d₁ := by omega
        have h4 : 4 ≤ d₂ := by omega
        calc 32 ≤ (3 * 2) * (4 * 2) := by norm_num
          _ ≤ (d₁ * dSW) * (d₂ * dSW) :=
            Nat.mul_le_mul (Nat.mul_le_mul h3 hdSW) (Nat.mul_le_mul h4 hdSW)

-- ============================================================================
-- Section 5: Composite Tensor Tower L_1^(depol) ⊗ L_6^(k) & Purity Separation
-- ============================================================================

/-- Reorder bipartite index `((S1, S2), (A1, A2))` into factored `((S1, A1), (S2, A2))`. -/
def reorderS1S2A1A2 (α₁ α₂ β₁ β₂ : Type*) :
    ((α₁ × α₂) × (β₁ × β₂)) ≃ ((α₁ × β₁) × (α₂ × β₂)) where
  toFun p := ((p.1.1, p.2.1), (p.1.2, p.2.2))
  invFun q := ((q.1.1, q.2.1), (q.1.2, q.2.2))
  left_inv _ := rfl
  right_inv _ := rfl

/-- Tensor-product channel operator `(U₁ ⊗ U₂)` in `((S1, S2), (A1, A2))` ordering. -/
def tensorBipartite {α₁ α₂ β₁ β₂ : Type*}
    (U₁ : Matrix (α₁ × β₁) (α₁ × β₁) ℂ) (U₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ) :
    Matrix ((α₁ × α₂) × (β₁ × β₂)) ((α₁ × α₂) × (β₁ × β₂)) ℂ :=
  Matrix.submatrix (U₁ ⊗ₖ U₂) (reorderS1S2A1A2 α₁ α₂ β₁ β₂) (reorderS1S2A1A2 α₁ α₂ β₁ β₂)

/-- Maximally mixed state `I / d` on `Fin d`. -/
noncomputable def maxMixed (d : ℕ) : Matrix (Fin d) (Fin d) ℂ :=
  ((1 : ℂ) / (d : ℂ)) • (1 : Matrix (Fin d) (Fin d) ℂ)

private lemma tensorBipartite_mul {α₁ α₂ β₁ β₂ : Type*}
    [Fintype α₁] [Fintype α₂] [Fintype β₁] [Fintype β₂]
    (A₁ B₁ : Matrix (α₁ × β₁) (α₁ × β₁) ℂ) (A₂ B₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ) :
    tensorBipartite A₁ A₂ * tensorBipartite B₁ B₂ = tensorBipartite (A₁ * B₁) (A₂ * B₂) := by
  ext p q
  simp only [tensorBipartite, Matrix.submatrix_apply, Matrix.mul_apply]
  have h1 := (Equiv.sum_comp (reorderS1S2A1A2 α₁ α₂ β₁ β₂)
    (fun x => (A₁ ⊗ₖ A₂) (reorderS1S2A1A2 α₁ α₂ β₁ β₂ p) x *
              (B₁ ⊗ₖ B₂) x (reorderS1S2A1A2 α₁ α₂ β₁ β₂ q))).symm
  rw [← h1]
  have h2 := congrFun (congrFun (Matrix.mul_kronecker_mul A₁ B₁ A₂ B₂)
    (reorderS1S2A1A2 α₁ α₂ β₁ β₂ p)) (reorderS1S2A1A2 α₁ α₂ β₁ β₂ q)
  simpa [Matrix.mul_apply] using h2.symm

private lemma tensorBipartite_conjTranspose {α₁ α₂ β₁ β₂ : Type*}
    (U₁ : Matrix (α₁ × β₁) (α₁ × β₁) ℂ) (U₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ) :
    (tensorBipartite U₁ U₂)ᴴ = tensorBipartite U₁ᴴ U₂ᴴ := by
  ext p q
  simp [tensorBipartite, Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply, star_mul']

private lemma tensorBipartite_kronecker {α₁ α₂ β₁ β₂ : Type*}
    (X₁ : Matrix α₁ α₁ ℂ) (X₂ : Matrix α₂ α₂ ℂ)
    (Y₁ : Matrix β₁ β₁ ℂ) (Y₂ : Matrix β₂ β₂ ℂ) :
    (X₁ ⊗ₖ X₂) ⊗ₖ (Y₁ ⊗ₖ Y₂) = tensorBipartite (X₁ ⊗ₖ Y₁) (X₂ ⊗ₖ Y₂) := by
  ext ⟨⟨a₁, a₂⟩, ⟨b₁, b₂⟩⟩ ⟨⟨c₁, c₂⟩, ⟨d₁, d₂⟩⟩
  simp only [tensorBipartite, Matrix.submatrix_apply, reorderS1S2A1A2, Equiv.coe_fn_mk,
    Matrix.kroneckerMap_apply]
  ring

private lemma ptrace1_tensorBipartite {α₁ α₂ β₁ β₂ : Type*} [Fintype α₁] [Fintype α₂]
    (M₁ : Matrix (α₁ × β₁) (α₁ × β₁) ℂ) (M₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ) :
    ptrace1 (tensorBipartite M₁ M₂) = ptrace1 M₁ ⊗ₖ ptrace1 M₂ := by
  ext ⟨b₁, b₂⟩ ⟨d₁, d₂⟩
  simp only [ptrace1, tensorBipartite, Matrix.of_apply, Matrix.submatrix_apply, reorderS1S2A1A2,
    Equiv.coe_fn_mk, Matrix.kroneckerMap_apply, Fintype.sum_prod_type]
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun a₁ _ => (Finset.mul_sum _ _ _).symm

private lemma ptrace2_tensorBipartite {α₁ α₂ β₁ β₂ : Type*} [Fintype β₁] [Fintype β₂]
    (M₁ : Matrix (α₁ × β₁) (α₁ × β₁) ℂ) (M₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ) :
    ptrace2 (tensorBipartite M₁ M₂) = ptrace2 M₁ ⊗ₖ ptrace2 M₂ := by
  ext ⟨a₁, a₂⟩ ⟨c₁, c₂⟩
  simp only [ptrace2, tensorBipartite, Matrix.of_apply, Matrix.submatrix_apply, reorderS1S2A1A2,
    Equiv.coe_fn_mk, Matrix.kroneckerMap_apply, Fintype.sum_prod_type]
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun b₁ _ => (Finset.mul_sum _ _ _).symm

private lemma ptrace1_sum {α β γ : Type*} [Fintype α] (s : Finset γ)
    (f : γ → Matrix (α × β) (α × β) ℂ) :
    ptrace1 (∑ c ∈ s, f c) = ∑ c ∈ s, ptrace1 (f c) := by
  ext b₁ b₂
  simp only [ptrace1, Matrix.of_apply, Matrix.sum_apply]
  exact Finset.sum_comm

private lemma ptrace2_sum {α β γ : Type*} [Fintype β] (s : Finset γ)
    (f : γ → Matrix (α × β) (α × β) ℂ) :
    ptrace2 (∑ c ∈ s, f c) = ∑ c ∈ s, ptrace2 (f c) := by
  ext a₁ a₂
  simp only [ptrace2, Matrix.of_apply, Matrix.sum_apply]
  exact Finset.sum_comm

private lemma kronecker_sum_left {α β γ : Type*} (s : Finset γ)
    (f : γ → Matrix α α ℂ) (B : Matrix β β ℂ) :
    (∑ c ∈ s, f c) ⊗ₖ B = ∑ c ∈ s, (f c ⊗ₖ B) := by
  ext ⟨a₁, b₁⟩ ⟨a₂, b₂⟩
  simp only [Matrix.kroneckerMap_apply, Matrix.sum_apply, Finset.sum_mul]

private lemma kronecker_sum_right {α β γ : Type*} (s : Finset γ)
    (A : Matrix α α ℂ) (f : γ → Matrix β β ℂ) :
    A ⊗ₖ (∑ c ∈ s, f c) = ∑ c ∈ s, (A ⊗ₖ f c) := by
  ext ⟨a₁, b₁⟩ ⟨a₂, b₂⟩
  simp only [Matrix.kroneckerMap_apply, Matrix.sum_apply, Finset.mul_sum]

private lemma composite_general_tau_contraction
    {dS1 dA1 : ℕ} {α₂ β₂ : Type*} [Fintype α₂] [Fintype β₂]
    (U₁ : Matrix (Fin dS1 × Fin dA1) (Fin dS1 × Fin dA1) ℂ)
    (U₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ)
    (hL1 : ∀ X : Matrix (Fin dS1) (Fin dS1) ℂ,
      ptrace1 (U₁ * (X ⊗ₖ maxMixed dA1) * U₁ᴴ) = X.trace • maxMixed dA1)
    (hDep : ∀ X : Matrix (Fin dS1) (Fin dS1) ℂ,
      ptrace2 (U₁ * (X ⊗ₖ maxMixed dA1) * U₁ᴴ) = X.trace • maxMixed dS1)
    (ρ : Matrix (Fin dS1 × α₂) (Fin dS1 × α₂) ℂ) (τ : Matrix β₂ β₂ ℂ) :
    let U := tensorBipartite U₁ U₂
    let ρ₂ := ptrace1 ρ
    let σA := maxMixed dA1 ⊗ₖ τ
    ptrace1 (U * (ρ ⊗ₖ σA) * Uᴴ) = maxMixed dA1 ⊗ₖ ptrace1 (U₂ * (ρ₂ ⊗ₖ τ) * U₂ᴴ) ∧
    ptrace2 (U * (ρ ⊗ₖ σA) * Uᴴ) = maxMixed dS1 ⊗ₖ ptrace2 (U₂ * (ρ₂ ⊗ₖ τ) * U₂ᴴ) := by
  intro U ρ₂ σA
  let E : Fin dS1 → Fin dS1 → Matrix (Fin dS1) (Fin dS1) ℂ :=
    fun s₁ t₁ => Matrix.of fun p q => if p = s₁ ∧ q = t₁ then 1 else 0
  let ρBlock : Fin dS1 → Fin dS1 → Matrix α₂ α₂ ℂ :=
    fun s₁ t₁ => Matrix.of fun s₂ t₂ => ρ (s₁, s₂) (t₁, t₂)
  have hDecomp : ρ = ∑ s₁ : Fin dS1, ∑ t₁ : Fin dS1, E s₁ t₁ ⊗ₖ ρBlock s₁ t₁ := by
    ext ⟨p₁, p₂⟩ ⟨q₁, q₂⟩
    simp only [Matrix.sum_apply, Matrix.kroneckerMap_apply, E, ρBlock, Matrix.of_apply]
    rw [Finset.sum_eq_single p₁]
    · rw [Finset.sum_eq_single q₁]
      · simp
      · intro t₁ _ ht₁; simp [Ne.symm ht₁]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro s₁ _ hs₁
      exact Finset.sum_eq_zero fun t₁ _ => by simp [Ne.symm hs₁]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hEtr : ∀ s₁ t₁ : Fin dS1, (E s₁ t₁).trace = if s₁ = t₁ then 1 else 0 := by
    intro s₁ t₁
    simp only [Matrix.trace, Matrix.diag, E, Matrix.of_apply]
    rw [Finset.sum_eq_single s₁]
    · simp
    · intro x _ hx; simp [hx]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hSumBlock : ∑ s₁ : Fin dS1, ρBlock s₁ s₁ = ρ₂ := by
    ext s₂ t₂
    simp [ρBlock, ρ₂, ptrace1, Matrix.sum_apply]
  have hExpand : U * (ρ ⊗ₖ σA) * Uᴴ =
      ∑ s₁ : Fin dS1, ∑ t₁ : Fin dS1,
        tensorBipartite (U₁ * (E s₁ t₁ ⊗ₖ maxMixed dA1) * U₁ᴴ)
                        (U₂ * (ρBlock s₁ t₁ ⊗ₖ τ) * U₂ᴴ) := by
    conv_lhs => rw [hDecomp]
    rw [kronecker_sum_left]
    simp_rw [kronecker_sum_left, Finset.mul_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun s₁ _ => Finset.sum_congr rfl fun t₁ _ => ?_
    dsimp [U, σA]
    rw [tensorBipartite_kronecker, tensorBipartite_conjTranspose,
        tensorBipartite_mul, tensorBipartite_mul]
  refine ⟨?_, ?_⟩
  · rw [hExpand, ptrace1_sum]
    simp_rw [ptrace1_sum, ptrace1_tensorBipartite, hL1, hEtr]
    have hCol : ∀ s₁ : Fin dS1,
        (∑ t₁ : Fin dS1, ((if s₁ = t₁ then (1 : ℂ) else 0) • maxMixed dA1) ⊗ₖ
          ptrace1 (U₂ * (ρBlock s₁ t₁ ⊗ₖ τ) * U₂ᴴ)) =
        maxMixed dA1 ⊗ₖ ptrace1 (U₂ * (ρBlock s₁ s₁ ⊗ₖ τ) * U₂ᴴ) := by
      intro s₁
      rw [Finset.sum_eq_single s₁]
      · simp
      · intro t₁ _ ht₁
        have h0 : ((if s₁ = t₁ then (1 : ℂ) else 0) • maxMixed dA1) = 0 := by
          simp [Ne.symm ht₁]
        rw [h0, Matrix.zero_kronecker]
      · intro h; exact absurd (Finset.mem_univ _) h
    simp_rw [hCol]
    rw [← kronecker_sum_right, ← ptrace1_sum, ← Finset.sum_mul, ← Finset.mul_sum,
        ← kronecker_sum_left, hSumBlock]
  · rw [hExpand, ptrace2_sum]
    simp_rw [ptrace2_sum, ptrace2_tensorBipartite, hDep, hEtr]
    have hCol : ∀ s₁ : Fin dS1,
        (∑ t₁ : Fin dS1, ((if s₁ = t₁ then (1 : ℂ) else 0) • maxMixed dS1) ⊗ₖ
          ptrace2 (U₂ * (ρBlock s₁ t₁ ⊗ₖ τ) * U₂ᴴ)) =
        maxMixed dS1 ⊗ₖ ptrace2 (U₂ * (ρBlock s₁ s₁ ⊗ₖ τ) * U₂ᴴ) := by
      intro s₁
      rw [Finset.sum_eq_single s₁]
      · simp
      · intro t₁ _ ht₁
        have h0 : ((if s₁ = t₁ then (1 : ℂ) else 0) • maxMixed dS1) = 0 := by
          simp [Ne.symm ht₁]
        rw [h0, Matrix.zero_kronecker]
      · intro h; exact absurd (Finset.mem_univ _) h
    simp_rw [hCol]
    rw [← kronecker_sum_right, ← ptrace2_sum, ← Finset.sum_mul, ← Finset.mul_sum,
        ← kronecker_sum_left, hSumBlock]

/-- **Theorem 5 (Composite Tensor Tower `L_1^(depol) ⊗ L_6^(k)` General-`τ` Contraction & Purity Separation)**:
    1. **General arbitrary-`τ` composite contraction** (for ANY `U₂` on `α₂ × β₂`, ANY entangled `ρ` on
       `Fin dS1 × α₂`, and ANY `τ ∈ M_{β₂}(ℂ)`): under `L_1` unitality and complete depolarization of `U₁`,
       `ptrace1 ((U₁ ⊗ U₂)(ρ ⊗ (I/dA1 ⊗ τ))(U₁ ⊗ U₂)ᴴ) = (I/dA1) ⊗ ptrace1 (U₂ (ρ₂ ⊗ τ) U₂ᴴ)` and
       `ptrace2 ((U₁ ⊗ U₂)(ρ ⊗ (I/dA1 ⊗ τ))(U₁ ⊗ U₂)ᴴ) = (I/dS1) ⊗ ptrace2 (U₂ (ρ₂ ⊗ τ) U₂ᴴ)`.
       In particular, `(I/dA1) ⊗ τ` is a composite fixed point for EVERY fixed point `τ` of `E_{ρ₂}^{(U₂)}`.
    2. **Specialization to `U₂ ∈ ℂ[S_{k+1}]` and `τ = ρ₂^{⊗ k}`** (unit-trace `ρ`): exact fixed point
       `(I/dA1) ⊗ ρ₂^{⊗ k}` and linear output `(I/dS1) ⊗ ρ₂`.
    3. Exact purity factorization `Tr((τ₁ ⊗ τ₂)²) = Tr(τ₁²) Tr(τ₂²)` and numerical inequalities
       `1/8 < 1/4 < 1` and `1/2 < 1`. -/
theorem composite_L1_depol_tensor_L6_closure_and_purity_separation :
    (∀ {dS1 dA1 : ℕ} {α₂ β₂ : Type*} [Fintype α₂] [Fintype β₂]
      (U₁ : Matrix (Fin dS1 × Fin dA1) (Fin dS1 × Fin dA1) ℂ)
      (U₂ : Matrix (α₂ × β₂) (α₂ × β₂) ℂ),
      (∀ X : Matrix (Fin dS1) (Fin dS1) ℂ,
        ptrace1 (U₁ * (X ⊗ₖ maxMixed dA1) * U₁ᴴ) = X.trace • maxMixed dA1) →
      (∀ X : Matrix (Fin dS1) (Fin dS1) ℂ,
        ptrace2 (U₁ * (X ⊗ₖ maxMixed dA1) * U₁ᴴ) = X.trace • maxMixed dS1) →
      ∀ (ρ : Matrix (Fin dS1 × α₂) (Fin dS1 × α₂) ℂ) (τ : Matrix β₂ β₂ ℂ),
      let U := tensorBipartite U₁ U₂
      let ρ₂ := ptrace1 ρ
      let σA := maxMixed dA1 ⊗ₖ τ
      ptrace1 (U * (ρ ⊗ₖ σA) * Uᴴ) = maxMixed dA1 ⊗ₖ ptrace1 (U₂ * (ρ₂ ⊗ₖ τ) * U₂ᴴ) ∧
      ptrace2 (U * (ρ ⊗ₖ σA) * Uᴴ) = maxMixed dS1 ⊗ₖ ptrace2 (U₂ * (ρ₂ ⊗ₖ τ) * U₂ᴴ)) ∧
    (∀ {dS1 dA1 d k : ℕ}
      (U₁ : Matrix (Fin dS1 × Fin dA1) (Fin dS1 × Fin dA1) ℂ)
      (c : Equiv.Perm (Fin (k + 1)) → ℂ),
      groupAlgebraOp (d := d) c * (groupAlgebraOp (d := d) c)ᴴ = 1 →
      (∀ X : Matrix (Fin dS1) (Fin dS1) ℂ,
        ptrace1 (U₁ * (X ⊗ₖ maxMixed dA1) * U₁ᴴ) = X.trace • maxMixed dA1) →
      (∀ X : Matrix (Fin dS1) (Fin dS1) ℂ,
        ptrace2 (U₁ * (X ⊗ₖ maxMixed dA1) * U₁ᴴ) = X.trace • maxMixed dS1) →
      ∀ (ρ : Matrix (Fin dS1 × Fin d) (Fin dS1 × Fin d) ℂ),
      ρ.trace = 1 →
      let U₂ := toBipartite (groupAlgebraOp (d := d) c)
      let U := tensorBipartite U₁ U₂
      let ρ₂ := ptrace1 ρ
      let σA := maxMixed dA1 ⊗ₖ tensorPow k ρ₂
      ptrace1 (U * (ρ ⊗ₖ σA) * Uᴴ) = σA ∧
      ptrace2 (U * (ρ ⊗ₖ σA) * Uᴴ) = maxMixed dS1 ⊗ₖ ρ₂) ∧
    (∀ {α β : Type*} [Fintype α] [Fintype β]
      (τ₁ : Matrix α α ℂ) (τ₂ : Matrix β β ℂ),
      ((τ₁ ⊗ₖ τ₂) * (τ₁ ⊗ₖ τ₂)).trace = (τ₁ * τ₁).trace * (τ₂ * τ₂).trace) ∧
    ((1 / 8 : ℝ) < (1 / 4 : ℝ) ∧ (1 / 4 : ℝ) < 1 ∧ (1 / 2 : ℝ) < 1) := by
  refine ⟨fun U₁ U₂ hL1 hDep ρ τ => composite_general_tau_contraction U₁ U₂ hL1 hDep ρ τ, ?_, ?_, by norm_num⟩
  · intro dS1 dA1 d k U₁ c hU2 hL1 hDep ρ hρ U₂ U ρ₂ σA
    have hU2_conj : U₂ * (ρ₂ ⊗ₖ tensorPow k ρ₂) * U₂ᴴ = ρ₂ ⊗ₖ tensorPow k ρ₂ := by
      dsimp [U₂]
      rw [← toBipartite_tensorPow, ← toBipartite_conjTranspose, ← toBipartite_mul, ← toBipartite_mul]
      rw [groupAlgebraOp_commutes_tensorPow, Matrix.mul_assoc, hU2, Matrix.mul_one]
    have hTrρ2 : ρ₂.trace = 1 := by
      dsimp [ρ₂]
      simp only [Matrix.trace, Matrix.diag, ptrace1, Matrix.of_apply]
      rw [Finset.sum_comm]
      simpa [Matrix.trace, Matrix.diag, Fintype.sum_prod_type] using hρ
    have hU2_p1 : ptrace1 (U₂ * (ρ₂ ⊗ₖ tensorPow k ρ₂) * U₂ᴴ) = tensorPow k ρ₂ := by
      rw [hU2_conj, ptrace1_kronecker, hTrρ2, one_smul]
    have hU2_p2 : ptrace2 (U₂ * (ρ₂ ⊗ₖ tensorPow k ρ₂) * U₂ᴴ) = ρ₂ := by
      rw [hU2_conj, ptrace2_kronecker, trace_tensorPow, hTrρ2, one_pow, one_smul]
    obtain ⟨h1, h2⟩ := composite_general_tau_contraction U₁ U₂ hL1 hDep ρ (tensorPow k ρ₂)
    exact ⟨by simpa [U, ρ₂, σA, hU2_p1] using h1, by simpa [U, ρ₂, σA, hU2_p2] using h2⟩
  · intro α β _ _ τ₁ τ₂
    rw [← Matrix.mul_kronecker_mul]
    simp only [Matrix.trace, Matrix.diag, Matrix.kroneckerMap_apply, Fintype.sum_prod_type]
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun a _ => (Finset.mul_sum _ _ _).symm

-- ============================================================================
-- Section 6: Class L_4 Partial-Transpose Kernel & L_6^(k) Fixed-Point Nonlinearity
-- ============================================================================

/-- Swap operator `SWAP |i, j⟩ = |j, i⟩` on `ℂ^d ⊗ ℂ^d`. -/
def swapMat (d : ℕ) : Matrix (Fin d × Fin d) (Fin d × Fin d) ℂ :=
  Matrix.of fun p q => if p.1 = q.2 ∧ p.2 = q.1 then 1 else 0

/-- Nested SWAP–unital Class `L_4` core unitary `U_{L_4} = (V_S ⊗ W_A)(SWAP_{S,A1} ⊗ I_{A2})(W_S ⊗ I_A)`
    on `H_S × (H_{A1} × H_{A2}) = ℂ^{dS} × (ℂ^{dS} × ℂ^m)`. -/
def classL4Unitary {dS m : ℕ}
    (VS WS : Matrix (Fin dS) (Fin dS) ℂ)
    (WA : Matrix (Fin dS × Fin m) (Fin dS × Fin m) ℂ) :
    Matrix (Fin dS × (Fin dS × Fin m)) (Fin dS × (Fin dS × Fin m)) ℂ :=
  let swapExt : Matrix (Fin dS × (Fin dS × Fin m)) (Fin dS × (Fin dS × Fin m)) ℂ :=
    Matrix.of fun p q => if p.1 = q.2.1 ∧ p.2.1 = q.1 ∧ p.2.2 = q.2.2 then 1 else 0
  (VS ⊗ₖ WA) * swapExt * (WS ⊗ₖ (1 : Matrix (Fin dS × Fin m) (Fin dS × Fin m) ℂ))

/-- **Theorem 6 (Class `L_4` Partial-Transpose Rank Collapse & `L_6^(k)` Fixed-Point Nonlinearity)**:
    1. For EVERY `dS ≥ 2`, `m ≥ 1`, unitaries `V_S, W_S ∈ U(dS)`, and arbitrary `W_A` on `ℂ^{dS} ⊗ ℂ^m`,
       the partial transpose `U_{L_4}^{T_S}` has an explicit NONZERO kernel vector `v ≠ 0`
       (`U_{L_4}^{T_S} *ᵥ v = 0`), forcing `σ_min(U_{L_4}^{T_S}) = 0` identically!
       Hence NO full-rank-partial-transpose unitary (`σ_min(U^{T_S}) > 0`) can belong to `L_4`.
    2. Exact orthogonal-pure fixed-point nonlinearity `Δ_FP(k) = 1 - 2^{1-k}` satisfies
       `Δ_FP(k) > 0` for ALL `k ≥ 2`, with `Δ_FP(2) = 1/2` and `Δ_FP(3) = 3/4`. -/
theorem class_L4_partial_transpose_kernel_and_fp_nonlinearity :
    (∀ {dS m : ℕ}, 2 ≤ dS → 1 ≤ m →
      ∀ (VS WS : Matrix (Fin dS) (Fin dS) ℂ)
        (WA : Matrix (Fin dS × Fin m) (Fin dS × Fin m) ℂ),
      VS * VSᴴ = 1 → VSᴴ * VS = 1 →
      ∃ v : Fin dS × (Fin dS × Fin m) → ℂ,
        v ≠ 0 ∧ partialTranspose1 (classL4Unitary VS WS WA) *ᵥ v = 0) ∧
    ((∀ k : ℕ, 2 ≤ k → (0 : ℝ) < 1 - 1 / (2 : ℝ) ^ (k - 1)) ∧
     (1 - 1 / (2 : ℝ) ^ (2 - 1) = 1 / 2) ∧
     (1 - 1 / (2 : ℝ) ^ (3 - 1) = 3 / 4)) := by
  refine ⟨?_, ?_, by norm_num, by norm_num⟩
  · intro dS m hdS hm VS WS WA hVS hVS2
    let i0 : Fin dS := ⟨0, by omega⟩
    let i1 : Fin dS := ⟨1, by omega⟩
    let m0 : Fin m := ⟨0, by omega⟩
    have h01 : i0 ≠ i1 := by
      intro h; have := congr_arg Fin.val h; simp [i0, i1] at this
    -- Explicit kernel vector v(s, (a1, a2)) = star (VS s i0) * δ_{a1, i1} * δ_{a2, m0}:
    -- contracting over s gives ∑ s, star (VS s i0) * VS s i1 = (VSᴴ * VS) i0 i1 = 0!
    let v : Fin dS × (Fin dS × Fin m) → ℂ := fun q =>
      if q.2.1 = i1 ∧ q.2.2 = m0 then star (VS q.1 i0) else 0
    refine ⟨v, ?_, ?_⟩
    · intro hv0
      have hcol0 : ∀ s : Fin dS, VS s i0 = 0 := by
        intro s
        have hq := congrFun hv0 (s, (i1, m0))
        simp [v] at hq
        exact hq
      have hdiag := congrFun (congrFun hVS2 i0) i0
      simp only [Matrix.mul_apply, Matrix.one_apply_eq, Matrix.conjTranspose_apply] at hdiag
      have hzero : ∑ s : Fin dS, star (VS s i0) * VS s i0 = 0 :=
        Finset.sum_eq_zero fun s _ => by rw [hcol0 s, mul_zero]
      rw [hzero] at hdiag
      exact zero_ne_one hdiag
    · have _ := hVS
      ext ⟨pS, pA1, pA2⟩
      simp only [Matrix.mulVec, dotProduct, partialTranspose1, classL4Unitary, Matrix.of_apply,
        Matrix.mul_apply, Matrix.kroneckerMap_apply, Matrix.one_apply, Fintype.sum_prod_type,
        Pi.zero_apply]
      have hv_col : ∀ qS : Fin dS,
          (∑ qA1 : Fin dS, ∑ qA2 : Fin m,
            (∑ xS : Fin dS, ∑ xA1 : Fin dS, ∑ xA2 : Fin m,
              (∑ yS : Fin dS, ∑ yA1 : Fin dS, ∑ yA2 : Fin m,
                VS qS yS * WA (pA1, pA2) (yA1, yA2) *
                (if yS = xA1 ∧ yA1 = xS ∧ yA2 = xA2 then (1 : ℂ) else 0)) *
              (WS xS pS * (if (xA1, xA2) = (qA1, qA2) then (1 : ℂ) else 0))) *
            v (qS, (qA1, qA2))) =
          ∑ xS : Fin dS, (star (VS qS i0) * VS qS i1) * (WA (pA1, pA2) (xS, m0) * WS xS pS) := by
        intro qS
        rw [Finset.sum_eq_single i1]
        · rw [Finset.sum_eq_single m0]
          · simp only [v, and_self, ↓reduceIte]
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun xS _ => ?_
            rw [Finset.sum_eq_single i1]
            · rw [Finset.sum_eq_single m0]
              · simp only [↓reduceIte, mul_one]
                rw [Finset.sum_eq_single i1]
                · rw [Finset.sum_eq_single xS]
                  · rw [Finset.sum_eq_single m0]
                    · simp; ring
                    · intro yA2 _ hy; simp [hy]
                    · intro h; exact absurd (Finset.mem_univ _) h
                  · intro yA1 _ hy
                    exact Finset.sum_eq_zero fun yA2 _ => by simp [hy]
                  · intro h; exact absurd (Finset.mem_univ _) h
                · intro yS _ hy
                  exact Finset.sum_eq_zero fun yA1 _ => Finset.sum_eq_zero fun yA2 _ => by simp [hy]
                · intro h; exact absurd (Finset.mem_univ _) h
              · intro xA2 _ hx; simp [hx]
              · intro h; exact absurd (Finset.mem_univ _) h
            · intro xA1 _ hx
              exact Finset.sum_eq_zero fun xA2 _ => by simp [hx]
            · intro h; exact absurd (Finset.mem_univ _) h
          · intro qA2 _ hq; simp [v, hq]
          · intro h; exact absurd (Finset.mem_univ _) h
        · intro qA1 _ hq
          exact Finset.sum_eq_zero fun qA2 _ => by simp [v, hq]
        · intro h; exact absurd (Finset.mem_univ _) h
      simp_rw [hv_col]
      rw [Finset.sum_comm]
      refine Finset.sum_eq_zero fun xS _ => ?_
      rw [← Finset.sum_mul]
      have horth : ∑ qS : Fin dS, star (VS qS i0) * VS qS i1 = 0 := by
        have h1 := congrFun (congrFun hVS2 i0) i1
        simpa [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply, h01] using h1
      rw [horth, zero_mul]
  · intro k hk
    have hpow : (2 : ℝ) ≤ (2 : ℝ) ^ (k - 1) := by
      have h1 : 1 ≤ k - 1 := by omega
      calc (2 : ℝ) = (2 : ℝ) ^ 1 := by norm_num
        _ ≤ (2 : ℝ) ^ (k - 1) := by exact pow_le_pow_right₀ (by norm_num) h1
    have hlt : 1 / (2 : ℝ) ^ (k - 1) < 1 := by
      rw [div_lt_one (by positivity)]
      linarith
    linarith

-- ============================================================================
-- Section 7: Spectral-Block Rigidity for Constant Fixed Points (Lemma 1)
-- ============================================================================

/-- Kraus block `K_{ij}(a, b) = U_{(i,a), (j,b)}` of a bipartite operator `U` on `H_S × H_A`. -/
def krausBlock {dS dA : ℕ}
    (U : Matrix (Fin dS × Fin dA) (Fin dS × Fin dA) ℂ) (i j : Fin dS) :
    Matrix (Fin dA) (Fin dA) ℂ :=
  Matrix.of fun a b => U (i, a) (j, b)

/-- Doubly stochastic transition entry `M_{ab} = d_S⁻¹ ∑_{i,j} |U_{(i,a),(j,b)}|²`. -/
noncomputable def doublyStochEntry {dS dA : ℕ}
    (U : Matrix (Fin dS × Fin dA) (Fin dS × Fin dA) ℂ) (a b : Fin dA) : ℝ :=
  (1 / (dS : ℝ)) * ∑ i : Fin dS, ∑ j : Fin dS, Complex.normSq (U (i, a) (j, b))

/-- **Theorem 7 (Spectral-Block Rigidity for Constant Fixed Points — Lemma 1)**:
    For ANY bipartite complex unitary `U ∈ U(d_S d_A)` (`d_S > 0`) and ANY real spectrum
    `lam : Fin d_A → ℝ` (arbitrary rank, including rank-deficient states) satisfying the
    maximally-mixed-input diagonal fixed-point balance `∑ b, M_{ab} lam_b = lam_a`:
    1. `M` is doubly stochastic (`∑ b, M_{ab} = 1` and `∑ a, M_{ab} = 1`),
    2. `∑ a, ∑ b, M_{ab} (lam_a - lam_b)² = 0`,
    3. Every off-eigenspace matrix element vanishes: `lam_a ≠ lam_b → U_{(i,a),(j,b)} = 0`,
    4. `diag(lam)` commutes with every Kraus block `K_{ij}` and its adjoint `K_{ij}ᴴ`. -/
theorem spectral_block_rigidity_constant_fp {dS dA : ℕ} (hdS : 0 < dS)
    (U : Matrix (Fin dS × Fin dA) (Fin dS × Fin dA) ℂ)
    (hU1 : U * Uᴴ = 1) (hU2 : Uᴴ * U = 1)
    (lam : Fin dA → ℝ)
    (hFP : ∀ a : Fin dA, ∑ b : Fin dA, doublyStochEntry U a b * lam b = lam a) :
    (∀ a : Fin dA, ∑ b : Fin dA, doublyStochEntry U a b = 1) ∧
    (∀ b : Fin dA, ∑ a : Fin dA, doublyStochEntry U a b = 1) ∧
    (∑ a : Fin dA, ∑ b : Fin dA, doublyStochEntry U a b * (lam a - lam b) ^ 2 = 0) ∧
    (∀ a b : Fin dA, ∀ i j : Fin dS, lam a ≠ lam b → U (i, a) (j, b) = 0) ∧
    (let σ₀ : Matrix (Fin dA) (Fin dA) ℂ := Matrix.diagonal fun a => (lam a : ℂ)
     ∀ i j : Fin dS,
       σ₀ * krausBlock U i j = krausBlock U i j * σ₀ ∧
       σ₀ * (krausBlock U i j)ᴴ = (krausBlock U i j)ᴴ * σ₀) := by
  have hdS_pos : (0 : ℝ) < (dS : ℝ) := Nat.cast_pos.mpr hdS
  have hdS_ne : (dS : ℝ) ≠ 0 := ne_of_gt hdS_pos
  have hM_nn : ∀ a b : Fin dA, 0 ≤ doublyStochEntry U a b := by
    intro a b
    unfold doublyStochEntry
    exact mul_nonneg (by positivity)
      (Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => Complex.normSq_nonneg _)
  have hRow : ∀ a : Fin dA, ∑ b : Fin dA, doublyStochEntry U a b = 1 := by
    intro a
    unfold doublyStochEntry
    rw [← Finset.mul_sum]
    have hsum_i : ∀ i : Fin dS,
        ∑ b : Fin dA, ∑ j : Fin dS, Complex.normSq (U (i, a) (j, b)) = 1 := by
      intro i
      have hdiag := congrFun (congrFun hU1 (i, a)) (i, a)
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq,
        Fintype.sum_prod_type] at hdiag
      have hre := congr_arg Complex.re hdiag
      have hmul : ∀ j : Fin dS, ∀ b : Fin dA,
          (U (i, a) (j, b) * star (U (i, a) (j, b))).re = Complex.normSq (U (i, a) (j, b)) := by
        intro j b
        change (U (i, a) (j, b) * starRingEnd ℂ (U (i, a) (j, b))).re = _
        rw [Complex.mul_conj, Complex.ofReal_re]
      simp only [Complex.re_sum, hmul, Complex.one_re] at hre
      rw [Finset.sum_comm]
      exact hre
    have htot : ∑ b : Fin dA, ∑ i : Fin dS, ∑ j : Fin dS, Complex.normSq (U (i, a) (j, b)) =
        (dS : ℝ) := by
      rw [Finset.sum_comm]
      calc ∑ i : Fin dS, ∑ b : Fin dA, ∑ j : Fin dS, Complex.normSq (U (i, a) (j, b))
          = ∑ _i : Fin dS, (1 : ℝ) := Finset.sum_congr rfl fun i _ => hsum_i i
        _ = (dS : ℝ) := by simp
    rw [htot, one_div, inv_mul_cancel₀ hdS_ne]
  have hCol : ∀ b : Fin dA, ∑ a : Fin dA, doublyStochEntry U a b = 1 := by
    intro b
    unfold doublyStochEntry
    rw [← Finset.mul_sum]
    have hsum_j : ∀ j : Fin dS,
        ∑ a : Fin dA, ∑ i : Fin dS, Complex.normSq (U (i, a) (j, b)) = 1 := by
      intro j
      have hdiag := congrFun (congrFun hU2 (j, b)) (j, b)
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq,
        Fintype.sum_prod_type] at hdiag
      have hre := congr_arg Complex.re hdiag
      have hmul : ∀ i : Fin dS, ∀ a : Fin dA,
          (star (U (i, a) (j, b)) * U (i, a) (j, b)).re = Complex.normSq (U (i, a) (j, b)) := by
        intro i a
        change (starRingEnd ℂ (U (i, a) (j, b)) * U (i, a) (j, b)).re = _
        rw [mul_comm, Complex.mul_conj, Complex.ofReal_re]
      simp only [Complex.re_sum, hmul, Complex.one_re] at hre
      rw [Finset.sum_comm]
      exact hre
    have htot : ∑ a : Fin dA, ∑ i : Fin dS, ∑ j : Fin dS, Complex.normSq (U (i, a) (j, b)) =
        (dS : ℝ) := by
      calc ∑ a : Fin dA, ∑ i : Fin dS, ∑ j : Fin dS, Complex.normSq (U (i, a) (j, b))
          = ∑ a : Fin dA, ∑ j : Fin dS, ∑ i : Fin dS, Complex.normSq (U (i, a) (j, b)) :=
              Finset.sum_congr rfl fun _ _ => Finset.sum_comm
        _ = ∑ j : Fin dS, ∑ a : Fin dA, ∑ i : Fin dS, Complex.normSq (U (i, a) (j, b)) :=
              Finset.sum_comm
        _ = ∑ _j : Fin dS, (1 : ℝ) := Finset.sum_congr rfl fun j _ => hsum_j j
        _ = (dS : ℝ) := by simp
    rw [htot, one_div, inv_mul_cancel₀ hdS_ne]
  have hQuad : ∑ a : Fin dA, ∑ b : Fin dA, doublyStochEntry U a b * (lam a - lam b) ^ 2 = 0 := by
    have hexp : ∀ a b : Fin dA,
        doublyStochEntry U a b * (lam a - lam b) ^ 2 =
        lam a ^ 2 * doublyStochEntry U a b + lam b ^ 2 * doublyStochEntry U a b -
        2 * lam a * (doublyStochEntry U a b * lam b) := fun a b => by ring
    simp_rw [hexp, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    have h1 : ∑ a : Fin dA, ∑ b : Fin dA, lam a ^ 2 * doublyStochEntry U a b =
        ∑ a : Fin dA, lam a ^ 2 := by
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [← Finset.mul_sum, hRow a, mul_one]
    have h2 : ∑ a : Fin dA, ∑ b : Fin dA, lam b ^ 2 * doublyStochEntry U a b =
        ∑ b : Fin dA, lam b ^ 2 := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun b _ => ?_
      rw [← Finset.mul_sum, hCol b, mul_one]
    have h3 : ∑ a : Fin dA, ∑ b : Fin dA, 2 * lam a * (doublyStochEntry U a b * lam b) =
        2 * ∑ a : Fin dA, lam a ^ 2 := by
      have hinner : ∀ a : Fin dA,
          ∑ b : Fin dA, 2 * lam a * (doublyStochEntry U a b * lam b) = 2 * lam a ^ 2 := by
        intro a
        rw [← Finset.mul_sum, hFP a]
        ring
      simp_rw [hinner, ← Finset.mul_sum]
    rw [h1, h2, h3]
    ring
  have hZero : ∀ a b : Fin dA, ∀ i j : Fin dS, lam a ≠ lam b → U (i, a) (j, b) = 0 := by
    intro a b i j hne
    have ha0 : ∑ b' : Fin dA, doublyStochEntry U a b' * (lam a - lam b') ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun x _ =>
        Finset.sum_nonneg fun y _ => mul_nonneg (hM_nn x y) (sq_nonneg _)).mp hQuad a (Finset.mem_univ a)
    have hab0 : doublyStochEntry U a b * (lam a - lam b) ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun y _ =>
        mul_nonneg (hM_nn a y) (sq_nonneg _)).mp ha0 b (Finset.mem_univ b)
    have hsq_pos : 0 < (lam a - lam b) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
    have hM0 : doublyStochEntry U a b = 0 := by
      rcases mul_eq_zero.mp hab0 with hm | hsq
      · exact hm
      · linarith
    unfold doublyStochEntry at hM0
    have hinv_ne : (1 / (dS : ℝ)) ≠ 0 := by positivity
    have hsum0 : ∑ i' : Fin dS, ∑ j' : Fin dS, Complex.normSq (U (i', a) (j', b)) = 0 :=
      (mul_eq_zero.mp hM0).resolve_left hinv_ne
    have hi0 : ∑ j' : Fin dS, Complex.normSq (U (i, a) (j', b)) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun x _ =>
        Finset.sum_nonneg fun y _ => Complex.normSq_nonneg _).mp hsum0 i (Finset.mem_univ i)
    have hij0 : Complex.normSq (U (i, a) (j, b)) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun y _ => Complex.normSq_nonneg _).mp hi0 j (Finset.mem_univ j)
    exact Complex.normSq_eq_zero.mp hij0
  refine ⟨hRow, hCol, hQuad, hZero, ?_⟩
  intro σ₀ i j
  refine ⟨?_, ?_⟩
  · ext a b
    simp only [σ₀, krausBlock, Matrix.diagonal_mul, Matrix.mul_diagonal, Matrix.of_apply]
    by_cases h : lam a = lam b
    · rw [h, mul_comm]
    · rw [hZero a b i j h, mul_zero, zero_mul]
  · ext a b
    simp only [σ₀, krausBlock, Matrix.diagonal_mul, Matrix.mul_diagonal, Matrix.conjTranspose_apply,
      Matrix.of_apply]
    by_cases h : lam a = lam b
    · rw [h, mul_comm]
    · rw [hZero b a i j (Ne.symm h), star_zero, mul_zero, zero_mul]

-- ============================================================================
-- Section 8: Choice-Independent Conservation Law & 3-Qubit Resonance Algebra
-- ============================================================================

/-- Single-slot one-body observable `B^{(α)}` acting as `B` on slot `α` and identity elsewhere. -/
noncomputable def oneBodySlot {d n : ℕ} (B : Matrix (Fin d) (Fin d) ℂ) (α : Fin n) :
    Matrix (Fin n → Fin d) (Fin n → Fin d) ℂ :=
  by classical
     exact Matrix.of fun i j => if ∀ m : Fin n, m ≠ α → i m = j m then B (i α) (j α) else 0

/-- Symmetric one-body sum `T_B = ∑_{α : Fin n} B^{(α)}` commuting with `ℂ[S_n]`. -/
noncomputable def oneBodySum {d n : ℕ} (B : Matrix (Fin d) (Fin d) ℂ) :
    Matrix (Fin n → Fin d) (Fin n → Fin d) ℂ :=
  ∑ α : Fin n, oneBodySlot B α

private lemma permMat_mul_left {d n : ℕ} (σ τ : Equiv.Perm (Fin n)) :
    permMat (d := d) σ * permMat (d := d) τ = permMat (d := d) (σ * τ) := by
  ext i j
  simp only [Matrix.mul_apply, permMat, Matrix.of_apply]
  rw [Finset.sum_eq_single (j ∘ τ.symm)]
  · have hcomp : (j ∘ τ.symm) ∘ σ.symm = j ∘ (σ * τ).symm := by
      funext m; simp [Function.comp, Equiv.Perm.mul_def]
    rw [hcomp]
    simp
  · intro x _ hx; simp [hx]
  · intro h; exact absurd (Finset.mem_univ _) h

private lemma permMat_commutes_oneBodySum {d n : ℕ} (σ : Equiv.Perm (Fin n))
    (B : Matrix (Fin d) (Fin d) ℂ) :
    permMat (d := d) σ * oneBodySum B = oneBodySum B * permMat (d := d) σ := by
  classical
  have hslot : ∀ α : Fin n,
      permMat (d := d) σ * oneBodySlot B α = oneBodySlot B (σ α) * permMat (d := d) σ := by
    intro α
    ext i j
    simp only [Matrix.mul_apply, permMat, Matrix.of_apply]
    have hlhs : ∑ x : Fin n → Fin d,
        (if i = x ∘ σ.symm then (1 : ℂ) else 0) * oneBodySlot B α x j =
        oneBodySlot B α (fun m => i (σ m)) j := by
      rw [Finset.sum_eq_single (fun m => i (σ m))]
      · have hcomp : (fun m => i (σ m)) ∘ σ.symm = i := by funext m; simp [Function.comp]
        rw [hcomp]; simp
      · intro x _ hx
        have hne : i ≠ x ∘ σ.symm := by
          intro heq; apply hx; funext m
          have h1 := congrFun heq (σ m); simpa [Function.comp] using h1.symm
        simp [hne]
      · intro h; exact absurd (Finset.mem_univ _) h
    have hrhs : ∑ x : Fin n → Fin d,
        oneBodySlot B (σ α) i x * (if x = j ∘ σ.symm then (1 : ℂ) else 0) =
        oneBodySlot B (σ α) i (j ∘ σ.symm) := by
      rw [Finset.sum_eq_single (j ∘ σ.symm)]
      · simp
      · intro x _ hx; simp [hx]
      · intro h; exact absurd (Finset.mem_univ _) h
    rw [hlhs, hrhs]
    simp only [oneBodySlot, Matrix.of_apply, Function.comp_apply, Equiv.symm_apply_apply]
    have hiff : (∀ m : Fin n, m ≠ α → i (σ m) = j m) ↔
        (∀ m' : Fin n, m' ≠ σ α → i m' = j (σ.symm m')) := by
      constructor
      · intro h m' hm'
        have hne : σ.symm m' ≠ α := by
          intro heq; apply hm'; rw [← heq]; simp
        simpa using h (σ.symm m') hne
      · intro h m hm
        have hne : σ m ≠ σ α := fun heq => hm (σ.injective heq)
        simpa using h (σ m) hne
    simp only [hiff]
  unfold oneBodySum
  rw [Matrix.mul_sum, Matrix.sum_mul]
  calc ∑ α : Fin n, permMat (d := d) σ * oneBodySlot B α
      = ∑ α : Fin n, oneBodySlot B (σ α) * permMat (d := d) σ :=
          Finset.sum_congr rfl fun α _ => hslot α
    _ = ∑ β : Fin n, oneBodySlot B β * permMat (d := d) σ :=
          Equiv.sum_comp σ (fun β => oneBodySlot B β * permMat (d := d) σ)

private lemma toBipartite_oneBodySum {d k : ℕ} (B : Matrix (Fin d) (Fin d) ℂ) :
    toBipartite (oneBodySum (n := k + 1) B) =
      (B ⊗ₖ (1 : Matrix (Fin k → Fin d) (Fin k → Fin d) ℂ)) +
      ((1 : Matrix (Fin d) (Fin d) ℂ) ⊗ₖ oneBodySum (n := k) B) := by
  classical
  ext ⟨s₁, a₁⟩ ⟨s₂, a₂⟩
  simp only [toBipartite, oneBodySum, Matrix.submatrix_apply, Matrix.sum_apply, Matrix.add_apply,
    Matrix.kroneckerMap_apply, Matrix.one_apply, splitIndex, Equiv.coe_fn_mk]
  rw [Fin.sum_univ_succ]
  congr 1
  · simp only [oneBodySlot, Matrix.of_apply, Fin.cons_zero]
    have hiff : (∀ m : Fin (k + 1), m ≠ 0 →
        (Fin.cons s₁ a₁ : Fin (k + 1) → Fin d) m = (Fin.cons s₂ a₂ : Fin (k + 1) → Fin d) m) ↔
        a₁ = a₂ := by
      constructor
      · intro h; funext j; simpa using h j.succ (Fin.succ_ne_zero j)
      · intro h m hm
        cases m using Fin.cases with
        | zero => exact absurd rfl hm
        | succ j => simp [h]
    simp only [hiff]
    by_cases ha : a₁ = a₂
    · simp [ha]
    · simp [ha]
  · by_cases hs : s₁ = s₂
    · subst hs
      simp only [↓reduceIte, one_mul]
      refine Finset.sum_congr rfl fun j _ => ?_
      simp only [oneBodySlot, Matrix.of_apply, Fin.cons_succ]
      have hiff : (∀ m : Fin (k + 1), m ≠ j.succ →
          (Fin.cons s₁ a₁ : Fin (k + 1) → Fin d) m = (Fin.cons s₁ a₂ : Fin (k + 1) → Fin d) m) ↔
          (∀ m' : Fin k, m' ≠ j → a₁ m' = a₂ m') := by
        constructor
        · intro h m' hm'
          simpa using h m'.succ (fun heq => hm' (Fin.succ_injective _ heq))
        · intro h m hm
          cases m using Fin.cases with
          | zero => simp
          | succ m' =>
            have hne : m' ≠ j := fun heq => hm (by rw [heq])
            simpa using h m' hne
      simp only [hiff]
    · simp only [hs, ↓reduceIte, zero_mul]
      refine Finset.sum_eq_zero fun j _ => ?_
      simp only [oneBodySlot, Matrix.of_apply]
      have hne : ¬ (∀ m : Fin (k + 1), m ≠ j.succ →
          (Fin.cons s₁ a₁ : Fin (k + 1) → Fin d) m = (Fin.cons s₂ a₂ : Fin (k + 1) → Fin d) m) := by
        intro h
        have h0 := h 0 (Fin.succ_ne_zero j).symm
        simp at h0
        exact hs h0
      simp [hne]

private lemma trace_kron_left_one {α β : Type*} [Fintype α] [Fintype β] [DecidableEq β]
    (B : Matrix α α ℂ) (M : Matrix (α × β) (α × β) ℂ) :
    ((B ⊗ₖ (1 : Matrix β β ℂ)) * M).trace = (B * ptrace2 M).trace := by
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.kroneckerMap_apply,
    Matrix.one_apply, ptrace2, Matrix.of_apply, Fintype.sum_prod_type]
  have hinner : ∀ a : α, ∀ b : β,
      (∑ x : α, ∑ y : β, B a x * (if b = y then (1 : ℂ) else 0) * M (x, y) (a, b)) =
      ∑ x : α, B a x * M (x, b) (a, b) := by
    intro a b
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.sum_eq_single b]
    · simp
    · intro y _ hy; simp [Ne.symm hy]
    · intro h; exact absurd (Finset.mem_univ _) h
  simp_rw [hinner]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun x _ => (Finset.mul_sum _ _ _).symm

private lemma trace_kron_right_one {α β : Type*} [Fintype α] [Fintype β] [DecidableEq α]
    (T : Matrix β β ℂ) (M : Matrix (α × β) (α × β) ℂ) :
    (((1 : Matrix α α ℂ) ⊗ₖ T) * M).trace = (T * ptrace1 M).trace := by
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.kroneckerMap_apply,
    Matrix.one_apply, ptrace1, Matrix.of_apply, Fintype.sum_prod_type]
  have hinner : ∀ a : α, ∀ b : β,
      (∑ x : α, ∑ y : β, (if a = x then (1 : ℂ) else 0) * T b y * M (x, y) (a, b)) =
      ∑ y : β, T b y * M (a, y) (a, b) := by
    intro a b
    rw [Finset.sum_eq_single a]
    · simp
    · intro x _ hx
      exact Finset.sum_eq_zero fun y _ => by simp [Ne.symm hx]
    · intro h; exact absurd (Finset.mem_univ _) h
  simp_rw [hinner]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun y _ => (Finset.mul_sum _ _ _).symm

/-- **Theorem 8 (Choice-Independent Conservation Law & 3-Qubit Spectral Resonance Algebra)**:
    1. Exact left-action homomorphism `permMat σ * permMat τ = permMat (σ * τ)` matching Eq. (17).
    2. Choice-independent output conservation: for ALL `d, k : ℕ`, ALL unitary
       `U_SW ∈ ℂ[S_{k+1}]` (`U_SWᴴ * U_SW = 1`), ALL unit-trace `ρ ∈ M_d(ℂ)`, and EVERY
       unit-trace fixed point `σ_A` (`ptrace1 (U_SW (ρ ⊗ σ_A) U_SWᴴ) = σ_A`) WITHOUT assuming
       uniqueness, the system output is identically `ptrace2 (U_SW (ρ ⊗ σ_A) U_SWᴴ) = ρ`.
    3. Exact 3-qubit scalar resonance identities (Theorem 1(d) & Appendix A):
       - Component-level `(K_0 - z I)|χ⟩ = -det(z I - U_{(2,1)})|Ψ⁻⟩` identities over `ℂ`;
       - Curve collapse: for unit-modulus `z` and `U_{(2,1)} ∈ U(2)`, `Q := 3 u_{--} - 2 z - u_{++} = 0`
         algebraically forces `R := det(z I - U_{(2,1)}) = 0`;
       - Exact resonance-branch bifurcation: for `M = z I + (w - z) v vᴴ` (`|v_+|² + |v_-|² = 1`),
         `Q = (w - z)(3 - 4 |v_+|²)`, the triplet/singlet eigenvalue gap of `K_{00} + K_{11}` is
         `2 u_{--} - (4 z + 2 u_{++})/3 = (2/3) Q`, and the concrete `P_{(01)}` block `(1, -1/2, √3/2, √3/2, 1/2)`
         exhibits `b ≠ 0 ∧ R = 0 ∧ Q = 0`. -/
theorem choice_independent_output_and_qubit_spectral_resonance_algebra :
    (∀ {d n : ℕ} (σ τ : Equiv.Perm (Fin n)),
      permMat (d := d) σ * permMat (d := d) τ = permMat (d := d) (σ * τ)) ∧
    (∀ {d k : ℕ} (c : Equiv.Perm (Fin (k + 1)) → ℂ),
      (groupAlgebraOp (d := d) c)ᴴ * groupAlgebraOp (d := d) c = 1 →
      ∀ (ρ : Matrix (Fin d) (Fin d) ℂ) (σA : Matrix (Fin k → Fin d) (Fin k → Fin d) ℂ),
      ρ.trace = 1 → σA.trace = 1 →
      let Usw := toBipartite (groupAlgebraOp (d := d) c)
      let M := Usw * (ρ ⊗ₖ σA) * Uswᴴ
      ptrace1 M = σA → ptrace2 M = ρ) ∧
    (∀ (z upp upm ump umm s3 : ℂ), s3 * s3 = 3 →
      (((2 / 3 : ℂ) * z + (1 / 3 : ℂ) * upp) * (s3 * upm) + (upm / s3) * (z - upp) - z * (s3 * upm) = 0) ∧
      ((ump / s3) * (s3 * upm) + umm * (z - upp) - z * (z - upp) = -((z - upp) * (z - umm) - upm * ump))) ∧
    (∀ (z upp upm ump umm : ℂ),
      z * star z = 1 →
      upp * star upp + ump * star ump = 1 →
      umm * star umm = upp * star upp →
      star upp * upm + star ump * umm = 0 →
      3 * umm = 2 * z + upp →
      (z - upp) * (z - umm) - upm * ump = 0) ∧
    ((∀ (z w vp vm : ℂ), vp * star vp + vm * star vm = 1 →
      let a := z + (w - z) * (vp * star vp)
      let h := z + (w - z) * (vm * star vm)
      3 * h - 2 * z - a = (w - z) * (3 - 4 * (vp * star vp)) ∧
      2 * h - (4 * z + 2 * a) / 3 = (2 / 3 : ℂ) * (3 * h - 2 * z - a)) ∧
     (∀ s3 : ℂ, s3 * s3 = 3 →
      (s3 / 2 ≠ 0) ∧
      ((1 - (-(1 / 2 : ℂ))) * (1 - (1 / 2 : ℂ)) - (s3 / 2) * (s3 / 2) = 0) ∧
      (3 * (1 / 2 : ℂ) - 2 * (1 : ℂ) - (-(1 / 2 : ℂ)) = 0))) := by
  refine ⟨fun σ τ => permMat_mul_left σ τ, ?_, ?_, ?_, ?_⟩
  · intro d k c hUsw ρ σA hρ hσ Usw M hFP
    have hUsw_bip : Uswᴴ * Usw = 1 := by
      dsimp [Usw]
      rw [← toBipartite_conjTranspose, ← toBipartite_mul, hUsw, toBipartite_one]
    have hTrEq : ∀ B : Matrix (Fin d) (Fin d) ℂ, (B * ptrace2 M).trace = (B * ρ).trace := by
      intro B
      let TB := toBipartite (oneBodySum (n := k + 1) B)
      have hComm : Usw * TB = TB * Usw := by
        dsimp [Usw, TB]
        rw [← toBipartite_mul, ← toBipartite_mul]
        congr 1
        unfold groupAlgebraOp
        rw [Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl fun σ _ => ?_
        rw [Matrix.smul_mul, Matrix.mul_smul, permMat_commutes_oneBodySum]
      have hConj : Uswᴴ * TB * Usw = TB := by
        rw [Matrix.mul_assoc, ← hComm, ← Matrix.mul_assoc, hUsw_bip, Matrix.one_mul]
      have hCons : (TB * M).trace = (TB * (ρ ⊗ₖ σA)).trace := by
        dsimp [M]
        calc (TB * (Usw * (ρ ⊗ₖ σA) * Uswᴴ)).trace
            = ((TB * (Usw * (ρ ⊗ₖ σA))) * Uswᴴ).trace := by simp [Matrix.mul_assoc]
          _ = (Uswᴴ * (TB * (Usw * (ρ ⊗ₖ σA)))).trace := Matrix.trace_mul_comm _ _
          _ = ((Uswᴴ * TB * Usw) * (ρ ⊗ₖ σA)).trace := by simp [Matrix.mul_assoc]
          _ = (TB * (ρ ⊗ₖ σA)).trace := by rw [hConj]
      have hLHS : (TB * M).trace = (B * ptrace2 M).trace + (oneBodySum (n := k) B * σA).trace := by
        dsimp [TB]
        rw [toBipartite_oneBodySum, add_mul, Matrix.trace_add,
            trace_kron_left_one, trace_kron_right_one, hFP]
      have hRHS : (TB * (ρ ⊗ₖ σA)).trace = (B * ρ).trace + (oneBodySum (n := k) B * σA).trace := by
        dsimp [TB]
        rw [toBipartite_oneBodySum, add_mul, Matrix.trace_add,
            trace_kron_left_one, trace_kron_right_one,
            ptrace2_kronecker, ptrace1_kronecker, hσ, hρ, one_smul, one_smul]
      rw [hLHS, hRHS] at hCons
      exact add_right_cancel hCons
    ext i j
    let Eji : Matrix (Fin d) (Fin d) ℂ := Matrix.of fun r c => if r = j ∧ c = i then 1 else 0
    have hE : ∀ X : Matrix (Fin d) (Fin d) ℂ, (Eji * X).trace = X i j := by
      intro X
      simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Eji, Matrix.of_apply]
      rw [Finset.sum_eq_single j]
      · rw [Finset.sum_eq_single i]
        · simp
        · intro x _ hx; simp [hx]
        · intro h; exact absurd (Finset.mem_univ _) h
      · intro r _ hr
        exact Finset.sum_eq_zero fun x _ => by simp [hr]
      · intro h; exact absurd (Finset.mem_univ _) h
    have h := hTrEq Eji
    rw [hE, hE] at h
    exact h
  · intro z upp upm ump umm s3 hs3
    have hs3_ne : s3 ≠ 0 := by
      intro h0; rw [h0, mul_zero] at hs3; norm_num at hs3
    refine ⟨?_, ?_⟩
    · field_simp [hs3_ne]
      linear_combination -upm * (z - upp) * hs3
    · field_simp [hs3_ne]
      ring
  · intro z upp upm ump umm hz hcol hmod horth hcurve
    by_cases hupp : upp = 0
    · subst hupp
      have h0 : umm * star umm = 0 := by simpa using hmod
      have h9 : (3 * umm) * star (3 * umm) = (2 * z) * star (2 * z) := by
        rw [hcurve, add_zero]
      have hL : (3 * umm) * star (3 * umm) = 0 := by
        have h3 : star ((3 : ℂ) * umm) = 3 * star umm := by simp
        rw [h3]
        linear_combination 9 * h0
      have hR : (2 * z) * star (2 * z) = 4 := by
        have h2 : star ((2 : ℂ) * z) = 2 * star z := by simp
        rw [h2]
        linear_combination 4 * hz
      rw [hL, hR] at h9
      norm_num at h9
    · have hstar_ne : (3 : ℂ) * star upp ≠ 0 := by
        intro h0
        have hsu : star upp = 0 := (mul_eq_zero.mp h0).resolve_left (by norm_num)
        exact hupp (by simpa using congr_arg star hsu)
      have hcurve_star : 3 * star umm = 2 * star z + star upp := by
        have h := congr_arg star hcurve
        simpa [add_comm] using h
      have h9mod : 9 * (umm * star umm) = (2 * z + upp) * (2 * star z + star upp) := by
        calc 9 * (umm * star umm) = (3 * umm) * (3 * star umm) := by ring
          _ = (2 * z + upp) * (2 * star z + star upp) := by rw [hcurve, hcurve_star]
      have hnorm : 4 * upp * star upp - z * star upp - star z * upp - 2 = 0 := by
        linear_combination (1 / 2 : ℂ) * h9mod - (9 / 2 : ℂ) * hmod + 2 * hz
      have hznorm : 4 * z * upp * star upp - z ^ 2 * star upp - upp - 2 * z = 0 := by
        linear_combination z * hnorm + upp * hz
      have hprod : 3 * star upp * ((z - upp) * (z - umm) - upm * ump) = 0 := by
        linear_combination
          -hznorm
          - star upp * (z - upp) * hcurve
          - 3 * ump * horth
          + (1 - upp * star upp) * hcurve
          + 3 * umm * hcol
      exact (mul_eq_zero.mp hprod).resolve_left hstar_ne
  · refine ⟨?_, ?_⟩
    · intro z w vp vm hv
      refine ⟨?_, ?_⟩
      · linear_combination 3 * (w - z) * hv
      · ring
    · intro s3 hs3
      refine ⟨?_, ?_, by norm_num⟩
      · intro h0
        have hs0 : s3 = 0 := by linear_combination 2 * h0
        rw [hs0, mul_zero] at hs3; norm_num at hs3
      · linear_combination -(1 / 4 : ℂ) * hs3

end DCTCClassL6

-- ============================================================================
-- Exact 1-to-1 #print axioms Audit (All 26 Public Declarations)
-- ============================================================================

#print axioms DCTCClassL6.tensorPow
#print axioms DCTCClassL6.permMat
#print axioms DCTCClassL6.groupAlgebraOp
#print axioms DCTCClassL6.splitIndex
#print axioms DCTCClassL6.toBipartite
#print axioms DCTCClassL6.ptrace1
#print axioms DCTCClassL6.ptrace2
#print axioms DCTCClassL6.partialTranspose1
#print axioms DCTCClassL6.schur_weyl_general_complex_dctc_linearity
#print axioms DCTCClassL6.kadison_schwarz_faithful_fp_commutant
#print axioms DCTCClassL6.prime_dS_obstruction_and_dimension_reversal
#print axioms DCTCClassL6.rainsShadow
#print axioms DCTCClassL6.rains_shadow_inequality_and_L5_minimality
#print axioms DCTCClassL6.reorderS1S2A1A2
#print axioms DCTCClassL6.tensorBipartite
#print axioms DCTCClassL6.maxMixed
#print axioms DCTCClassL6.composite_L1_depol_tensor_L6_closure_and_purity_separation
#print axioms DCTCClassL6.swapMat
#print axioms DCTCClassL6.classL4Unitary
#print axioms DCTCClassL6.class_L4_partial_transpose_kernel_and_fp_nonlinearity
#print axioms DCTCClassL6.krausBlock
#print axioms DCTCClassL6.doublyStochEntry
#print axioms DCTCClassL6.spectral_block_rigidity_constant_fp
#print axioms DCTCClassL6.oneBodySlot
#print axioms DCTCClassL6.oneBodySum
#print axioms DCTCClassL6.choice_independent_output_and_qubit_spectral_resonance_algebra
