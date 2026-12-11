import Mathlib.Algebra.Polynomial.Degree.Defs
import Mathlib.Algebra.Polynomial.Div
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic

/-!
# OSTQD_MATRIX_KMS_HSMI.Module4_DivFreeGRAndSOS

Machine-checked analytic, operator-theoretic, and conic-duality cores for the division-free
Gauss-Radau matrix KMS outer relaxation, the exact 16-supercharge BFSS Level-1 closed-form
theorem, and the `tanh`-eliminated continuous piecewise-polynomial SOS weak-duality bridge:

1. **Division-Free Kernel Identity and Block Schur Positivity**:
   Exact scalar identity `(1 - x) / ((1 - s) x + s) = (1 - x) + (1 - s) (1 - x)² / ((1 - s) x + s)`
   and general `2n × 2n` Hermitian block-matrix Schur-complement equivalences (including unitary
   conjugation/realification invariance and auxiliary-variable form `[[D, X], [X, W']] ⪰ 0`)
   certifying the division-free LMI representation without matrix inversion in the objective.
2. **Right Gauss-Radau Outer Relaxation `r_m(x) ≤ -log x` Soundness (Scalar & Diagonalizable
   Matrix)**:
   Pure polynomial-division + Fundamental Theorem of Calculus proof that EVERY `m`-node right
   Gauss-Radau quadrature rule exact on degree `≤ 2m - 2` (with right endpoint node `s_m = 1`)
   satisfies `r_m(x) ≤ -log x` for all `x > 0`, lifted to positive diagonalizable matrices
   `-log(X) - r_m(X) ⪰ 0`, multi-node Schur-LMI aggregation, and simultaneously diagonalizable
   matrix-perspective outer bounds, with concrete certified instances for `m = 1` and `m = 2`.
3. **16F BFSS Level-1 Exact Closed-Form & All-Order Resolvent Theorems**:
   From the exact planar 16F BFSS double-commutator relation `∫ ω² dσ = 16 x₂` on the odd KMS
   probability measure `dσ`, strict convexity of `u ↦ coth(β√u/2)/(2√u)` (via exact 2nd
   derivative), `y cosh y > sinh y`, IVT existence of `ω_* > 0`, and Chebyshev covariance + Jensen:
   - `x₂ ≥ ω_*² / 16` where `ω_* > 0` solves `ω_*³ = 8 coth(β ω_* / 2)`,
   - `p₂ > T = 1 / β`,
   - `R₁(μ) ≥ (ω_*² / 16) / (ω_*² + μ²)` for all `μ ∈ ℝ`,
   - Exact time-reversal unitary realification `U_T = diag(1, i)` simultaneously mapping all three
     Level-1 KMS correlation matrices `(A, B, C)` to real symmetric matrices,
   - Global dual tangent hyperplane certificate (`bfss_16f_level1_all_order_resolvent_bound`):
     via `3 cosh² x - 2 x² ≥ 3 + x² > 0`, strict concavity of `u ↦ √u tanh(β√u/2)`, strict
     convexity of `u ↦ u^{3/2} tanh(β√u/2)`, and strict convexity of `u ↦ (u + μ²)⁻ᵖ`, proving
     global nonnegativity of `F(u) = (u + μ²)⁻ᵖ - α √u tanh(β√u/2) + γ (u^{3/2} tanh(β√u/2) - 8)`
     on `(0, ∞)` and the unconditional all-order resolvent lower bound
     `R_p(μ) ≥ (ω_*² / 16) / (ω_*² + μ²)ᵖ` for all `p > 0` (including all natural `n ≥ 1`),
     `μ ∈ ℝ`, and `β > 0`.
   - All-temperature analytic BFSS Euclidean midpoint lower bound
     (`sech_sqrt_strict_convex_and_bfss_midpoint_bound`): via exact 2nd derivative
     `k''(u) = (a⁴ sech z / (4 z³)) (tanh z - z sech² z + z tanh² z) > 0` (`z = a√u > 0`),
     certifying strict convexity of `u ↦ (cosh(a√u))⁻¹`, strict zero-mode positivity `F(0) > 0`,
     and the dual tangent hyperplane bound `G_E(β / 2) ≥ (ω_*² / 16) sech(β ω_* / 2)` for all
     nonnegative-support measures (`u_i ≥ 0`, including zero-mode atoms `u_i = 0`).
   - Mass-deformed Level-1 outer relaxation upper bound
     (`bfss_mass_deformed_relaxation_mu4_upper_bound`):
     formalizes the `β = 1` **outer quadratic inequality upper bound** and its limit
     `μ⁴ sup x₂ → 11,664`: from `1 - z ≤ -log z`, proves the genuine **non-commuting**
     operator-perspective lower bound `P_{-log}(A, B) ⪰ A - B` (`∀ n` and arbitrary non-commuting
     `A, B ≻ 0`), the exact `2 × 2` outer precursor `C_m - (A - B) ⪰ 0 ↔ (p - 1)² ≤ m² / 4 + 4 x`,
     the `H_BFSS ≥ 0` virial bound `p ≥ (2 / 3) m² x`, and the sharp closed-form outer upper bound
     `m⁴ x ≤ (9 / 2) (1 + m² / 3 + √(1 + 2 m² / 3 + m⁶ / 36))` with exact `m ↓ 0` limit `9`
     (and `μ⁴ x → 9 · 6⁴ = 11664` for `m = μ / 6`); the matching lower feasible branch from the
     exact KMS determinant certifying `lim_{μ ↓ 0} μ⁴ sup x₂ = 11,664` is proved analytically in
     the manuscript.
   - Constructive two-atom sharpness of `inf p₂ = T` under the exact BFSS sum rule
     (`bfss_two_atom_sum_rule_inf_p2`): for every `β > 0` and `ε > 0`, explicit `0 < a < b` and
     `s₁, s₂ > 0` (`s₁ + s₂ = 1`) solving `s₁ d(a) + s₂ d(b) = 0` with
     `T < s₁ a² q(a) + s₂ b² q(b) < T + ε`.
4. **`tanh`-Eliminated Odd-KMS Continuous Piecewise-Polynomial SOS Weak Duality**:
   Exact cancellation of `tanh(βω/2)` in the retarded kernel via the even, nonnegative odd-KMS
   measure `dν`, non-negativity of even/odd Markov-Lukacs certificates on `[0, 1]` and Stieltjes
   certificates on `[u_max, ∞)`, and zero-grid-error continuous weak-duality lower and upper bounds
   across arbitrary multi-segment partitions with per-segment even or odd SOS degree parity and
   exact polynomial SOS equalities separated from analytic piecewise approximation bounds.
-/

open scoped BigOperators Matrix ComplexOrder
open Complex Matrix Polynomial MeasureTheory intervalIntegral

namespace OSTQD_MATRIX_KMS_HSMI

/-! ### Part 1: Division-Free Kernel Identity and Block Schur Positivity -/

/-- Division-free rational kernel `(1 - x) / ((1 - s) x + s)` appearing in the integral
    representation `-log x = ∫_0^1 (1 - x) / ((1 - s) x + s) ds`. -/
noncomputable def divFreeKernel (s x : ℝ) : ℝ :=
  (1 - x) / ((1 - s) * x + s)

/-- Scalar division-free kernel identity and `2 × 2` Schur-complement LMI equivalence. -/
theorem division_free_kernel_scalar_and_schur (s x a b w : ℝ)
    (hs0 : 0 ≤ s) (hs1 : s < 1) (hx : 0 < x) (ha : 0 < a) (hb : 0 < b) :
    let d : ℝ := (1 - s) * b + s * a
    let schurMat : Matrix (Fin 2) (Fin 2) ℝ :=
      !![w - (a - b), (1 - s) * (a - b);
         (1 - s) * (a - b), (1 - s) * d]
    (0 < (1 - s) * x + s) ∧
    (divFreeKernel s x = (1 - x) + (1 - s) * (1 - x) ^ 2 / ((1 - s) * x + s)) ∧
    (0 < d) ∧
    (schurMat.PosSemidef ↔ a * divFreeKernel s (b / a) ≤ w) := by
  intro d schurMat
  have h1ms : 0 < 1 - s := by linarith
  have hden_x : 0 < (1 - s) * x + s := by nlinarith
  have hd_pos : 0 < d := by dsimp only [d]; nlinarith
  have hker_id : divFreeKernel s x = (1 - x) + (1 - s) * (1 - x) ^ 2 / ((1 - s) * x + s) := by
    unfold divFreeKernel
    field_simp [ne_of_gt hden_x]
    ring
  have hpersp : a * divFreeKernel s (b / a) = (a - b) + (1 - s) * (a - b) ^ 2 / d := by
    unfold divFreeKernel
    dsimp only [d]
    have hden_ba : (1 - s) * (b / a) + s = ((1 - s) * b + s * a) / a := by
      field_simp [ne_of_gt ha]
    rw [hden_ba]
    field_simp [ne_of_gt ha, ne_of_gt hd_pos]
    ring
  have hHerm : schurMat.IsHermitian := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [schurMat]
  have hquad : ∀ v : Fin 2 → ℝ,
      d * dotProduct v (schurMat.mulVec v) =
      (d * (w - (a - b)) - (1 - s) * (a - b) ^ 2) * (v 0) ^ 2 +
      (1 - s) * ((a - b) * v 0 + d * v 1) ^ 2 := by
    intro v
    simp [schurMat, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
    ring
  refine ⟨hden_x, hker_id, hd_pos, ?_⟩
  rw [hpersp]
  constructor
  · intro hpsd
    let v : Fin 2 → ℝ := ![1, -(a - b) / d]
    have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hpsd).2 v
    have hnn_r : 0 ≤ dotProduct v (schurMat.mulVec v) := by simpa [star_trivial] using hnn
    have hq := hquad v
    have hv0 : v 0 = 1 := rfl
    have hv_cancel : (a - b) * v 0 + d * v 1 = 0 := by
      simp [v]
      field_simp [ne_of_gt hd_pos]
      ring
    rw [hv_cancel, hv0] at hq
    have hmul_nn : 0 ≤ d * (w - (a - b)) - (1 - s) * (a - b) ^ 2 := by nlinarith
    have hdiv : (1 - s) * (a - b) ^ 2 / d ≤ w - (a - b) := by
      rw [div_le_iff₀ hd_pos]
      linarith
    linarith
  · intro hle
    refine Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHerm, fun v => ?_⟩
    have hcoef_nn : 0 ≤ d * (w - (a - b)) - (1 - s) * (a - b) ^ 2 := by
      have h1 : (1 - s) * (a - b) ^ 2 / d ≤ w - (a - b) := by linarith
      have h2 := (div_le_iff₀ hd_pos).mp h1
      linarith
    have hq_nn : 0 ≤ d * dotProduct v (schurMat.mulVec v) := by
      rw [hquad v]
      positivity
    have hnn : 0 ≤ dotProduct v (schurMat.mulVec v) := by nlinarith
    simpa [star_trivial] using hnn

private lemma fromBlocks_diag_posSemidef_iff {n : ℕ}
    (S T : Matrix (Fin n) (Fin n) ℂ) :
    (Matrix.fromBlocks S 0 0 T).PosSemidef ↔ S.PosSemidef ∧ T.PosSemidef := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec, Matrix.posSemidef_iff_dotProduct_mulVec,
      Matrix.posSemidef_iff_dotProduct_mulVec]
  have hHerm_iff : (Matrix.fromBlocks S 0 0 T).IsHermitian ↔ S.IsHermitian ∧ T.IsHermitian := by
    constructor
    · intro h
      constructor
      · ext i j
        have hij := congr_fun (congr_fun h (Sum.inl i)) (Sum.inl j)
        simpa [Matrix.conjTranspose_apply] using hij
      · ext i j
        have hij := congr_fun (congr_fun h (Sum.inr i)) (Sum.inr j)
        simpa [Matrix.conjTranspose_apply] using hij
    · rintro ⟨hS, hT⟩
      rw [Matrix.IsHermitian, Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
          hS.eq, hT.eq]
  have hdot : ∀ v : Fin n ⊕ Fin n → ℂ,
      star v ⬝ᵥ (Matrix.fromBlocks S 0 0 T) *ᵥ v =
      star (v ∘ Sum.inl) ⬝ᵥ S *ᵥ (v ∘ Sum.inl) +
      star (v ∘ Sum.inr) ⬝ᵥ T *ᵥ (v ∘ Sum.inr) := by
    intro v
    simp only [dotProduct, Fintype.sum_sum_type, Pi.star_apply, Matrix.mulVec]
    congr 1
    · refine Finset.sum_congr rfl fun i _ => by simp
    · refine Finset.sum_congr rfl fun i _ => by simp
  constructor
  · rintro ⟨hH, hQ⟩
    rcases hHerm_iff.mp hH with ⟨hSH, hTH⟩
    refine ⟨⟨hSH, fun u => ?_⟩, ⟨hTH, fun u => ?_⟩⟩
    · have h := hQ (Sum.elim u 0)
      rw [hdot] at h
      simpa using h
    · have h := hQ (Sum.elim 0 u)
      rw [hdot] at h
      simpa using h
  · rintro ⟨⟨hSH, hSQ⟩, ⟨hTH, hTQ⟩⟩
    refine ⟨hHerm_iff.mpr ⟨hSH, hTH⟩, fun v => ?_⟩
    rw [hdot v]
    exact add_nonneg (hSQ (v ∘ Sum.inl)) (hTQ (v ∘ Sum.inr))

private lemma fromBlocks_eq_of_blocks {n : ℕ} {A₁ B₁ C₁ D₁ A₂ B₂ C₂ D₂ : Matrix (Fin n) (Fin n) ℂ}
    (hA : A₁ = A₂) (hB : B₁ = B₂) (hC : C₁ = C₂) (hD : D₁ = D₂) :
    Matrix.fromBlocks A₁ B₁ C₁ D₁ = Matrix.fromBlocks A₂ B₂ C₂ D₂ := by
  subst hA hB hC hD; rfl

/-- General `2n × 2n` block-matrix Schur-complement equivalence, unitary realification invariance,
    and auxiliary-variable Schur form for the division-free matrix KMS LMI:
    for `s < 1`, matrix `W`, Hermitian `X` (representing `A - B`), and invertible positive
    semidefinite `D` (representing `(1-s)B + sA`) with inverse `Dinv`:
    1. `[[W - X, (1 - s) X], [(1 - s) X, (1 - s) D]] ⪰ 0 ↔ W - X - (1 - s) X D⁻¹ X ⪰ 0`.
    2. Unitary conjugation invariance: for any unitary `U` (`Uᴴ U = U Uᴴ = 1`), conjugating
       `(W, X, D)` to `(Uᴴ W U, Uᴴ X U, Uᴴ D U)` preserves positive semidefiniteness identically.
    3. Auxiliary-variable Schur form: for any `W'`,
       `[[D, X], [X, W']] ⪰ 0 ↔ W' - X D⁻¹ X ⪰ 0`. -/
theorem division_free_block_matrix_schur_positivity {n : ℕ}
    (s : ℝ) (hs1 : s < 1)
    (W X D Dinv : Matrix (Fin n) (Fin n) ℂ)
    (hXHerm : X.IsHermitian)
    (hDpsd : D.PosSemidef)
    (hDinvL : Dinv * D = 1) (hDinvR : D * Dinv = 1) :
    let c : ℂ := ((1 - s : ℝ) : ℂ)
    let M : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ :=
      Matrix.fromBlocks (W - X) (c • X) (c • X) (c • D)
    (M.PosSemidef ↔ (W - X - c • (X * Dinv * X)).PosSemidef) ∧
    (∀ U : Matrix (Fin n) (Fin n) ℂ, Uᴴ * U = 1 → U * Uᴴ = 1 →
      ((Matrix.fromBlocks (Uᴴ * W * U - Uᴴ * X * U) (c • (Uᴴ * X * U))
        (c • (Uᴴ * X * U)) (c • (Uᴴ * D * U))).PosSemidef ↔ M.PosSemidef)) ∧
    (∀ W' : Matrix (Fin n) (Fin n) ℂ,
      (Matrix.fromBlocks D X X W').PosSemidef ↔ (W' - X * Dinv * X).PosSemidef) := by
  intro c M
  have h1ms : 0 < 1 - s := by linarith
  have hDHerm : D.IsHermitian := hDpsd.isHermitian
  have hDinvHerm : Dinvᴴ = Dinv := by
    have h1 : Dinvᴴ * D = 1 := by
      have h := congrArg Matrix.conjTranspose hDinvR
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_one, hDHerm.eq] at h
      exact h
    calc
      Dinvᴴ = Dinvᴴ * (D * Dinv) := by rw [hDinvR, Matrix.mul_one]
      _ = (Dinvᴴ * D) * Dinv := (Matrix.mul_assoc _ _ _).symm
      _ = Dinv := by rw [h1, Matrix.one_mul]
  let L : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ :=
    Matrix.fromBlocks 1 (-(X * Dinv)) 0 1
  let Linv : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ :=
    Matrix.fromBlocks 1 (X * Dinv) 0 1
  have hLLinv : L * Linv = 1 := by
    dsimp only [L, Linv]
    rw [Matrix.fromBlocks_multiply]
    simp [Matrix.fromBlocks_one]
  have hLinvL : Linv * L = 1 := by
    dsimp only [L, Linv]
    rw [Matrix.fromBlocks_multiply]
    simp [Matrix.fromBlocks_one]
  have hLdag : Lᴴ = Matrix.fromBlocks 1 0 (-(Dinv * X)) 1 := by
    dsimp only [L]
    rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_one, Matrix.conjTranspose_zero,
        Matrix.conjTranspose_neg, Matrix.conjTranspose_mul, hDinvHerm, hXHerm.eq]
  have hcong : L * M * Lᴴ = Matrix.fromBlocks (W - X - c • (X * Dinv * X)) 0 0 (c • D) := by
    have h12 : c • X + -(X * Dinv) * (c • D) = 0 := by
      rw [Matrix.neg_mul, Matrix.mul_smul, Matrix.mul_assoc X Dinv D, hDinvL, Matrix.mul_one,
          add_neg_cancel]
    have h21 : c • X + (c • D) * -(Dinv * X) = 0 := by
      rw [Matrix.mul_neg, Matrix.smul_mul, ← Matrix.mul_assoc D Dinv X, hDinvR, Matrix.one_mul,
          add_neg_cancel]
    have hLM : L * M = Matrix.fromBlocks (W - X - c • (X * Dinv * X)) 0 (c • X) (c • D) := by
      dsimp only [L, M]
      rw [Matrix.fromBlocks_multiply]
      refine fromBlocks_eq_of_blocks ?_ ?_ ?_ ?_
      · simp only [Matrix.one_mul, Matrix.neg_mul, Matrix.mul_smul, smul_neg, sub_eq_add_neg]
      · simpa only [Matrix.one_mul] using h12
      · simp
      · simp
    rw [hLM, hLdag, Matrix.fromBlocks_multiply]
    refine fromBlocks_eq_of_blocks ?_ ?_ ?_ ?_
    · simp
    · simp
    · simpa only [Matrix.mul_one] using h21
    · simp
  have hcD_psd : (c • D).PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    have hH : (c • D).IsHermitian := by
      rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, hDHerm.eq]
      dsimp only [c]
      simp
    refine ⟨hH, fun v => ?_⟩
    have hv := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hDpsd).2 v
    have hdot : star v ⬝ᵥ (c • D) *ᵥ v = ((1 - s : ℝ) : ℂ) * (star v ⬝ᵥ D *ᵥ v) := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    rw [hdot]
    exact mul_nonneg (Complex.le_def.mpr ⟨by simp [le_of_lt h1ms], by simp⟩) hv
  have hM_iff_cong : M.PosSemidef ↔ (L * M * Lᴴ).PosSemidef := by
    constructor
    · intro hM
      simpa [Matrix.conjTranspose_conjTranspose] using hM.mul_mul_conjTranspose_same L
    · intro hC
      have hrec : M = Linv * (L * M * Lᴴ) * Linvᴴ := by
        have hLinv_dag : Lᴴ * Linvᴴ = 1 := by
          rw [← Matrix.conjTranspose_mul, hLinvL, Matrix.conjTranspose_one]
        calc
          M = (Linv * L) * M * (Lᴴ * Linvᴴ) := by rw [hLinvL, hLinv_dag, Matrix.one_mul, Matrix.mul_one]
          _ = Linv * (L * M * Lᴴ) * Linvᴴ := by simp only [Matrix.mul_assoc]
      rw [hrec]
      exact hC.mul_mul_conjTranspose_same Linv
  have hmain_iff : M.PosSemidef ↔ (W - X - c • (X * Dinv * X)).PosSemidef := by
    rw [hM_iff_cong, hcong, fromBlocks_diag_posSemidef_iff]
    exact ⟨fun h => h.1, fun h => ⟨h, hcD_psd⟩⟩
  refine ⟨hmain_iff, ?_, ?_⟩
  · intro U hU1 hU2
    let B : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ := Matrix.fromBlocks U 0 0 U
    have hBdag : Bᴴ = Matrix.fromBlocks Uᴴ 0 0 Uᴴ := by
      dsimp only [B]; rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero]
    have hBBdag : B * Bᴴ = 1 := by
      dsimp only [B]; rw [hBdag, Matrix.fromBlocks_multiply]
      simp [hU2, Matrix.fromBlocks_one]
    have hBdagB : Bᴴ * B = 1 := by
      dsimp only [B]; rw [hBdag, Matrix.fromBlocks_multiply]
      simp [hU1, Matrix.fromBlocks_one]
    have hconj_eq :
        Bᴴ * M * B =
        Matrix.fromBlocks (Uᴴ * W * U - Uᴴ * X * U) (c • (Uᴴ * X * U))
          (c • (Uᴴ * X * U)) (c • (Uᴴ * D * U)) := by
      dsimp only [B, M]
      rw [hBdag, Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
      refine fromBlocks_eq_of_blocks ?_ ?_ ?_ ?_
      · simp [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc]
      · simp [Matrix.mul_assoc]
      · simp [Matrix.mul_assoc]
      · simp [Matrix.mul_assoc]
    rw [← hconj_eq]
    constructor
    · intro hC
      have hrec : M = B * (Bᴴ * M * B) * Bᴴ := by
        calc
          M = (B * Bᴴ) * M * (B * Bᴴ) := by rw [hBBdag, Matrix.one_mul, Matrix.mul_one]
          _ = B * (Bᴴ * M * B) * Bᴴ := by simp only [Matrix.mul_assoc]
      rw [hrec]
      exact hC.mul_mul_conjTranspose_same B
    · intro hM
      exact hM.conjTranspose_mul_mul_same B
  · intro W'
    let L2 : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ :=
      Matrix.fromBlocks 1 0 (-(X * Dinv)) 1
    let L2inv : Matrix (Fin n ⊕ Fin n) (Fin n ⊕ Fin n) ℂ :=
      Matrix.fromBlocks 1 0 (X * Dinv) 1
    have hL2invL2 : L2inv * L2 = 1 := by
      dsimp only [L2, L2inv]; rw [Matrix.fromBlocks_multiply]; simp [Matrix.fromBlocks_one]
    have hL2dag : L2ᴴ = Matrix.fromBlocks 1 (-(Dinv * X)) 0 1 := by
      dsimp only [L2]
      rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_one, Matrix.conjTranspose_zero,
          Matrix.conjTranspose_neg, Matrix.conjTranspose_mul, hDinvHerm, hXHerm.eq]
    have hcong2 :
        L2 * Matrix.fromBlocks D X X W' * L2ᴴ =
        Matrix.fromBlocks D 0 0 (W' - X * Dinv * X) := by
      have h21 : -(X * Dinv) * D + X = 0 := by
        rw [Matrix.neg_mul, Matrix.mul_assoc, hDinvL, Matrix.mul_one, neg_add_cancel]
      have h12 : D * -(Dinv * X) + X = 0 := by
        rw [Matrix.mul_neg, ← Matrix.mul_assoc, hDinvR, Matrix.one_mul, neg_add_cancel]
      have hL2M : L2 * Matrix.fromBlocks D X X W' =
          Matrix.fromBlocks D X 0 (W' - X * Dinv * X) := by
        dsimp only [L2]
        rw [Matrix.fromBlocks_multiply]
        refine fromBlocks_eq_of_blocks ?_ ?_ ?_ ?_
        · simp
        · simp
        · rw [Matrix.one_mul]; exact h21
        · rw [Matrix.one_mul, Matrix.neg_mul, sub_eq_neg_add]
      rw [hL2M, hL2dag, Matrix.fromBlocks_multiply]
      simp only [Matrix.mul_one, Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add, h12]
    have hiff2 : (Matrix.fromBlocks D X X W').PosSemidef ↔
        (L2 * Matrix.fromBlocks D X X W' * L2ᴴ).PosSemidef := by
      constructor
      · intro hM; simpa [Matrix.conjTranspose_conjTranspose] using hM.mul_mul_conjTranspose_same L2
      · intro hC
        have hL2inv_dag : L2ᴴ * L2invᴴ = 1 := by
          rw [← Matrix.conjTranspose_mul, hL2invL2, Matrix.conjTranspose_one]
        have hrec : Matrix.fromBlocks D X X W' =
            L2inv * (L2 * Matrix.fromBlocks D X X W' * L2ᴴ) * L2invᴴ := by
          calc
            Matrix.fromBlocks D X X W'
                = (L2inv * L2) * Matrix.fromBlocks D X X W' * (L2ᴴ * L2invᴴ) := by
                    rw [hL2invL2, hL2inv_dag, Matrix.one_mul, Matrix.mul_one]
            _ = L2inv * (L2 * Matrix.fromBlocks D X X W' * L2ᴴ) * L2invᴴ := by
                  simp only [Matrix.mul_assoc]
        rw [hrec]
        exact hC.mul_mul_conjTranspose_same L2inv
    rw [hiff2, hcong2, fromBlocks_diag_posSemidef_iff]
    exact ⟨fun h => h.2, fun h => ⟨hDpsd, h⟩⟩

/-! ### Part 2: Right Gauss-Radau Outer Relaxation `r_m(x) ≤ -log x` (Scalar & Matrix) -/

/-- Right Gauss-Radau rational approximation
    `r_m(x) = w_right (1 - x) + ∑_{j=1}^k w_j (1 - x) / ((1 - s_j) x + s_j)`
    with `k` interior nodes `s_j ∈ (0, 1)` and right endpoint node `s_m = 1`. -/
noncomputable def rightGaussRadau {k : ℕ} (s wInt : Fin k → ℝ) (wRight x : ℝ) : ℝ :=
  wRight * (1 - x) + ∑ j : Fin k, wInt j * divFreeKernel (s j) x

/-- Integral representation `-log x = ∫_0^1 (1 - x) / ((1 - t) x + t) dt` for all `x > 0`. -/
private lemma neg_log_eq_integral_divFreeKernel (x : ℝ) (hx : 0 < x) :
    ∫ t in (0 : ℝ)..1, divFreeKernel t x = -Real.log x := by
  have hden_pos : ∀ t ∈ Set.uIcc (0 : ℝ) 1, 0 < (1 - t) * x + t := by
    intro t ht
    rw [Set.uIcc_of_le (by norm_num : (0 : ℝ) ≤ 1)] at ht
    rcases ht with ⟨ht0, ht1⟩
    by_cases h0 : t = 0
    · subst h0; linarith
    · have ht_pos : 0 < t := lt_of_le_of_ne ht0 (Ne.symm h0)
      nlinarith
  have hderiv : ∀ t ∈ Set.uIcc (0 : ℝ) 1,
      HasDerivAt (fun u : ℝ => Real.log ((1 - u) * x + u)) (divFreeKernel t x) t := by
    intro t ht
    have hlin : HasDerivAt (fun u : ℝ => (1 - u) * x + u) (1 - x) t := by
      have h1 : HasDerivAt (fun u : ℝ => (1 - u) * x) ((-1) * x) t :=
        ((hasDerivAt_id t).const_sub 1).mul_const x
      have h2 := h1.add (hasDerivAt_id t)
      have hfn : ((fun u : ℝ => (1 - u) * x) + id) = fun u => (1 - u) * x + u := by
        funext u; rfl
      rw [hfn] at h2
      convert h2 using 1
      ring
    have hlog := hlin.log (ne_of_gt (hden_pos t ht))
    simpa [divFreeKernel] using hlog
  have hcont : ContinuousOn (fun t : ℝ => divFreeKernel t x) (Set.uIcc 0 1) := by
    unfold divFreeKernel
    refine ContinuousOn.div continuousOn_const ?_ (fun t ht => ne_of_gt (hden_pos t ht))
    exact (((continuous_const.sub continuous_id).mul continuous_const).add continuous_id).continuousOn
  have hint := intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable
  rw [hint]
  simp [Real.log_one]

/-- Right Gauss-Radau outer relaxation soundness (scalar, division-free bridge, diagonalizable
    matrix, and multi-node Schur-LMI aggregation):
    for ANY `k`-interior-node right Gauss-Radau rule (`s_j ∈ (0, 1)`, right node `1`) that
    integrates all polynomials of degree `≤ 2k` exactly:
    1. Scalar soundness: `rightGaussRadau s wInt wRight x ≤ -Real.log x` for ALL `x > 0`.
    2. Diagonalizable matrix soundness: for any `U` and positive spectrum `λ_i > 0`,
       `U diag(-log λ) Uᴴ - U diag(r_m(λ)) Uᴴ ⪰ 0`.
    3. Exact weight normalization `wRight + ∑ wInt = 1` and division-free kernel rewrite
       `rightGaussRadau s wInt wRight x = (1 - x) + ∑ w_j (1 - s_j) (1 - x)² / ((1 - s_j) x + s_j)`.
    4. Multi-node division-free Schur-LMI soundness and diagonalizable matrix-perspective bridge:
       any feasible solution of the `k`-block division-free Schur LMI dominates the exact
       rational sum `(A - B) + ∑ w_j (1 - s_j) (A - B) D_j⁻¹ (A - B)`, which on simultaneously
       unitarily diagonalizable `(A, B)` is dominated by the operator perspective
       `U diag(a_i (-log(b_i / a_i))) Uᴴ`. -/
theorem right_gauss_radau_outer_relaxation_soundness {k : ℕ}
    (s wInt : Fin k → ℝ) (wRight : ℝ)
    (hs : ∀ j : Fin k, 0 < s j ∧ s j < 1)
    (hExact : ∀ P : ℝ[X], P.natDegree ≤ 2 * k →
      (∫ t in (0 : ℝ)..1, P.eval t) =
      wRight * P.eval 1 + ∑ j : Fin k, wInt j * P.eval (s j)) :
    (∀ x : ℝ, 0 < x → rightGaussRadau s wInt wRight x ≤ -Real.log x) ∧
    (∀ {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ) (lam : Fin n → ℝ),
      (∀ i, 0 < lam i) →
      (U * Matrix.diagonal (fun i => (-Real.log (lam i) : ℂ)) * Uᴴ -
       U * Matrix.diagonal (fun i => (rightGaussRadau s wInt wRight (lam i) : ℂ)) * Uᴴ).PosSemidef) ∧
    ((wRight + ∑ j : Fin k, wInt j = 1) ∧
     (∀ x : ℝ, 0 < x →
       rightGaussRadau s wInt wRight x =
       (1 - x) + ∑ j : Fin k, wInt j * (1 - s j) * (1 - x) ^ 2 / ((1 - s j) * x + s j))) ∧
    ((∀ {n : ℕ} (A B C : Matrix (Fin n) (Fin n) ℂ) (β : ℝ)
        (W Dinv : Fin k → Matrix (Fin n) (Fin n) ℂ),
        A.IsHermitian → B.IsHermitian → (∀ j, 0 ≤ wInt j) →
        (∀ j,
          let Dj : Matrix (Fin n) (Fin n) ℂ := ((1 - s j : ℝ) : ℂ) • B + ((s j : ℝ) : ℂ) • A
          Dj.PosSemidef ∧ Dinv j * Dj = 1 ∧ Dj * Dinv j = 1 ∧
          (Matrix.fromBlocks Dj (A - B) (A - B) (W j)).PosSemidef) →
        ((β : ℂ) • C -
          ((A - B) + ∑ j : Fin k, ((wInt j * (1 - s j) : ℝ) : ℂ) • W j)).PosSemidef →
        ((β : ℂ) • C -
          ((A - B) + ∑ j : Fin k,
            ((wInt j * (1 - s j) : ℝ) : ℂ) • ((A - B) * Dinv j * (A - B)))).PosSemidef) ∧
     (∀ {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ) (a b : Fin n → ℝ),
        U * Uᴴ = 1 → Uᴴ * U = 1 → (∀ i, 0 < a i) → (∀ i, 0 < b i) →
        let A : Matrix (Fin n) (Fin n) ℂ := U * Matrix.diagonal (fun i => (a i : ℂ)) * Uᴴ
        let B : Matrix (Fin n) (Fin n) ℂ := U * Matrix.diagonal (fun i => (b i : ℂ)) * Uᴴ
        let Dinv : Fin k → Matrix (Fin n) (Fin n) ℂ := fun j =>
          U * Matrix.diagonal (fun i => ((((1 - s j) * b i + s j * a i)⁻¹ : ℝ) : ℂ)) * Uᴴ
        (U * Matrix.diagonal (fun i => (a i * (-Real.log (b i / a i)) : ℂ)) * Uᴴ -
         ((A - B) + ∑ j : Fin k,
           ((wInt j * (1 - s j) : ℝ) : ℂ) • ((A - B) * Dinv j * (A - B)))).PosSemidef)) := by
  have hscalar : ∀ x : ℝ, 0 < x → rightGaussRadau s wInt wRight x ≤ -Real.log x := by
    intro x hx
    by_cases hx1 : x = 1
    · subst hx1
      simp [rightGaussRadau, divFreeKernel]
    · have h1mx_ne : 1 - x ≠ 0 := sub_ne_zero.mpr (Ne.symm hx1)
      let sStar : ℝ := -x / (1 - x)
      let Q : ℝ[X] := (1 - Polynomial.X) * ∏ j : Fin k, (Polynomial.X - Polynomial.C (s j)) ^ 2
      have hQ_deg : Q.natDegree ≤ 2 * k + 1 := by
        dsimp only [Q]
        have h1 : (1 - Polynomial.X : ℝ[X]).natDegree ≤ 1 := by
          refine le_trans (Polynomial.natDegree_sub_le _ _) ?_
          simp
        have h2 : (∏ j : Fin k, (Polynomial.X - Polynomial.C (s j)) ^ 2).natDegree ≤ 2 * k := by
          calc
            (∏ j : Fin k, (Polynomial.X - Polynomial.C (s j)) ^ 2).natDegree
                ≤ ∑ j : Fin k, ((Polynomial.X - Polynomial.C (s j)) ^ 2).natDegree :=
                  Polynomial.natDegree_prod_le _ _
            _ ≤ ∑ _j : Fin k, 2 := by
                  refine Finset.sum_le_sum fun j _ => ?_
                  calc
                    ((Polynomial.X - Polynomial.C (s j)) ^ 2).natDegree
                        ≤ 2 * (Polynomial.X - Polynomial.C (s j)).natDegree :=
                          Polynomial.natDegree_pow_le
                    _ = 2 := by simp
            _ = 2 * k := by simp [mul_comm]
        calc
          ((1 - Polynomial.X) * ∏ j : Fin k, (Polynomial.X - Polynomial.C (s j)) ^ 2).natDegree
              ≤ (1 - Polynomial.X : ℝ[X]).natDegree +
                (∏ j : Fin k, (Polynomial.X - Polynomial.C (s j)) ^ 2).natDegree :=
                Polynomial.natDegree_mul_le
          _ ≤ 1 + 2 * k := add_le_add h1 h2
          _ = 2 * k + 1 := by omega
      have hroot : (Q - Polynomial.C (Q.eval sStar)).IsRoot sStar := by
        simp [Polynomial.IsRoot]
      obtain ⟨Htilde, hdiv⟩ := Polynomial.dvd_iff_isRoot.mpr hroot
      have hHtilde_deg : Htilde.natDegree ≤ 2 * k := by
        by_cases hH0 : Htilde = 0
        · rw [hH0, Polynomial.natDegree_zero]; omega
        · have hdeg_eq : (Q - Polynomial.C (Q.eval sStar)).natDegree = 1 + Htilde.natDegree := by
            rw [hdiv, Polynomial.natDegree_mul (Polynomial.X_sub_C_ne_zero sStar) hH0,
                Polynomial.natDegree_X_sub_C]
          have hdeg_le : (Q - Polynomial.C (Q.eval sStar)).natDegree ≤ 2 * k + 1 := by
            refine le_trans (Polynomial.natDegree_sub_le _ _) ?_
            rw [Polynomial.natDegree_C]
            exact max_le hQ_deg (by omega)
          omega
      have hQ_sStar :
          Q.eval sStar =
          (∏ j : Fin k, ((1 - s j) * x + s j) ^ 2) / (1 - x) ^ (2 * k + 1) := by
        dsimp only [Q, sStar]
        simp only [Polynomial.eval_mul, Polynomial.eval_sub, Polynomial.eval_one, Polynomial.eval_X,
                   Polynomial.eval_prod, Polynomial.eval_pow, Polynomial.eval_C]
        have h1 : 1 - -x / (1 - x) = 1 / (1 - x) := by field_simp [h1mx_ne]; ring
        have hfac : ∀ j : Fin k,
            (-x / (1 - x) - s j) ^ 2 = ((1 - s j) * x + s j) ^ 2 / (1 - x) ^ 2 := by
          intro j
          field_simp [h1mx_ne]
          ring
        rw [h1]
        simp_rw [hfac]
        rw [Finset.prod_div_distrib, Finset.prod_const, Finset.card_fin, ← pow_mul]
        have hpow_add : (1 - x) * (1 - x) ^ (2 * k) = (1 - x) ^ (2 * k + 1) := by
          rw [pow_succ']
        field_simp [h1mx_ne]
        rw [← hpow_add]
        ring
      have hprod_pos : 0 < ∏ j : Fin k, ((1 - s j) * x + s j) ^ 2 := by
        refine Finset.prod_pos fun j _ => ?_
        have hsj := hs j
        have hpos_j : 0 < (1 - s j) * x + s j := by nlinarith
        exact sq_pos_of_pos hpos_j
      have hQ_sStar_ne : Q.eval sStar ≠ 0 := by
        rw [hQ_sStar]
        exact div_ne_zero (ne_of_gt hprod_pos) (pow_ne_zero _ h1mx_ne)
      let Hx : ℝ[X] := Polynomial.C (-(1 / Q.eval sStar)) * Htilde
      have hHx_deg : Hx.natDegree ≤ 2 * k := by
        dsimp only [Hx]
        exact le_trans (Polynomial.natDegree_C_mul_le _ _) hHtilde_deg
      have hdiff_id : ∀ t : ℝ, (1 - t) * x + t ≠ 0 →
          divFreeKernel t x - Hx.eval t =
          (1 - x) * Q.eval t / (Q.eval sStar * ((1 - t) * x + t)) := by
        intro t hden
        have hrel : Q.eval t - Q.eval sStar = (t - sStar) * Htilde.eval t := by
          have := congrArg (Polynomial.eval t) hdiv
          simpa using this
        have hlin : (1 - x) * (t - sStar) = (1 - t) * x + t := by
          dsimp only [sStar]
          field_simp [h1mx_ne]
          ring
        have hHval : Hx.eval t = -Htilde.eval t / Q.eval sStar := by
          dsimp only [Hx]; simp; ring
        rw [hHval]
        unfold divFreeKernel
        have hmul : (1 - x) * Q.eval t - (1 - x) * Q.eval sStar =
            ((1 - t) * x + t) * Htilde.eval t := by
          calc
            (1 - x) * Q.eval t - (1 - x) * Q.eval sStar
                = (1 - x) * (Q.eval t - Q.eval sStar) := by ring
            _ = (1 - x) * ((t - sStar) * Htilde.eval t) := by rw [hrel]
            _ = ((1 - x) * (t - sStar)) * Htilde.eval t := by ring
            _ = ((1 - t) * x + t) * Htilde.eval t := by rw [hlin]
        rw [div_sub_div _ _ hden hQ_sStar_ne,
            div_eq_div_iff (mul_ne_zero hden hQ_sStar_ne) (mul_ne_zero hQ_sStar_ne hden)]
        linear_combination -Q.eval sStar * ((1 - t) * x + t) * hmul
      have hHx_node1 : Hx.eval 1 = 1 - x := by
        have hQ1 : Q.eval 1 = 0 := by dsimp only [Q]; simp
        have h := hdiff_id 1 (by norm_num)
        rw [hQ1, mul_zero, zero_div] at h
        unfold divFreeKernel at h
        simp only [sub_self, zero_mul, zero_add, div_one] at h
        linarith
      have hHx_nodej : ∀ j : Fin k, Hx.eval (s j) = divFreeKernel (s j) x := by
        intro j
        have hQj : Q.eval (s j) = 0 := by
          dsimp only [Q]
          rw [Polynomial.eval_mul, Polynomial.eval_prod]
          have : ∏ i : Fin k, ((Polynomial.X - Polynomial.C (s i)) ^ 2).eval (s j) = 0 :=
            Finset.prod_eq_zero (Finset.mem_univ j) (by simp)
          rw [this, mul_zero]
        have hsj := hs j
        have hden : (1 - s j) * x + s j ≠ 0 := ne_of_gt (by nlinarith)
        have h := hdiff_id (s j) hden
        rw [hQj, mul_zero, zero_div] at h
        linarith
      have hpt_le : ∀ t ∈ Set.Icc (0 : ℝ) 1, Hx.eval t ≤ divFreeKernel t x := by
        intro t ht
        rcases ht with ⟨ht0, ht1⟩
        have hden_pos : 0 < (1 - t) * x + t := by
          by_cases h0 : t = 0
          · subst h0; linarith
          · have ht_pos : 0 < t := lt_of_le_of_ne ht0 (Ne.symm h0)
            nlinarith
        have hsub := hdiff_id t (ne_of_gt hden_pos)
        have hQt_nn : 0 ≤ Q.eval t := by
          dsimp only [Q]
          simp only [Polynomial.eval_mul, Polynomial.eval_sub, Polynomial.eval_one, Polynomial.eval_X,
                     Polynomial.eval_prod, Polynomial.eval_pow, Polynomial.eval_C]
          refine mul_nonneg (by linarith) ?_
          exact Finset.prod_nonneg fun j _ => sq_nonneg _
        have hrhs_nn : 0 ≤ (1 - x) * Q.eval t / (Q.eval sStar * ((1 - t) * x + t)) := by
          rw [hQ_sStar]
          have hrew :
              (1 - x) * Q.eval t /
                (((∏ j : Fin k, ((1 - s j) * x + s j) ^ 2) / (1 - x) ^ (2 * k + 1)) *
                  ((1 - t) * x + t)) =
              ((1 - x) ^ (2 * (k + 1)) * Q.eval t) /
                ((∏ j : Fin k, ((1 - s j) * x + s j) ^ 2) * ((1 - t) * x + t)) := by
            have hpow : (1 - x) * (1 - x) ^ (2 * k + 1) = (1 - x) ^ (2 * (k + 1)) := by
              have hexp : 2 * k + 1 + 1 = 2 * (k + 1) := by omega
              rw [← pow_succ', hexp]
            field_simp [h1mx_ne, ne_of_gt hprod_pos, ne_of_gt hden_pos]
            rw [← hpow]
            ring
          rw [hrew]
          have heven_nn : 0 ≤ (1 - x) ^ (2 * (k + 1)) := by
            rw [pow_mul]
            exact pow_nonneg (sq_nonneg _) _
          positivity
        linarith
      have hcont_K : ContinuousOn (fun t : ℝ => divFreeKernel t x) (Set.uIcc 0 1) := by
        have hden_ne : ∀ t ∈ Set.uIcc (0 : ℝ) 1, (1 - t) * x + t ≠ 0 := by
          intro t ht
          rw [Set.uIcc_of_le (by norm_num : (0 : ℝ) ≤ 1)] at ht
          rcases ht with ⟨ht0, ht1⟩
          by_cases h0 : t = 0
          · subst h0; exact ne_of_gt (by linarith)
          · have ht_pos : 0 < t := lt_of_le_of_ne ht0 (Ne.symm h0)
            exact ne_of_gt (by nlinarith)
        unfold divFreeKernel
        exact ContinuousOn.div continuousOn_const
          ((((continuous_const.sub continuous_id).mul continuous_const).add continuous_id).continuousOn)
          hden_ne
      have hint_le : (∫ t in (0 : ℝ)..1, Hx.eval t) ≤ ∫ t in (0 : ℝ)..1, divFreeKernel t x :=
        intervalIntegral.integral_mono_on (by norm_num)
          (Hx.continuous.intervalIntegrable 0 1) hcont_K.intervalIntegrable hpt_le
      rw [hExact Hx hHx_deg, hHx_node1, neg_log_eq_integral_divFreeKernel x hx] at hint_le
      have hsum_eq : ∑ j : Fin k, wInt j * Hx.eval (s j) =
          ∑ j : Fin k, wInt j * divFreeKernel (s j) x :=
        Finset.sum_congr rfl fun j _ => by rw [hHx_nodej j]
      rw [hsum_eq] at hint_le
      exact hint_le
  have hweights_one : wRight + ∑ j : Fin k, wInt j = 1 := by
    have h1 := hExact 1 (by simp)
    simp only [Polynomial.eval_one, mul_one, intervalIntegral.integral_const, sub_zero,
               smul_eq_mul] at h1
    exact h1.symm
  have hdivfree_sum : ∀ x : ℝ, 0 < x →
      rightGaussRadau s wInt wRight x =
      (1 - x) + ∑ j : Fin k, wInt j * (1 - s j) * (1 - x) ^ 2 / ((1 - s j) * x + s j) := by
    intro x hx
    unfold rightGaussRadau
    have hsplit : ∀ j : Fin k,
        wInt j * divFreeKernel (s j) x =
        wInt j * (1 - x) + wInt j * (1 - s j) * (1 - x) ^ 2 / ((1 - s j) * x + s j) := by
      intro j
      have hsj := hs j
      have hker := (division_free_kernel_scalar_and_schur (s j) x 1 1 0
        (le_of_lt hsj.1) hsj.2 hx one_pos one_pos).2.1
      rw [hker]; ring
    simp_rw [hsplit]
    rw [Finset.sum_add_distrib, ← Finset.sum_mul]
    calc
      wRight * (1 - x) + ((∑ j : Fin k, wInt j) * (1 - x) +
          ∑ j : Fin k, wInt j * (1 - s j) * (1 - x) ^ 2 / ((1 - s j) * x + s j))
          = (wRight + ∑ j : Fin k, wInt j) * (1 - x) +
            ∑ j : Fin k, wInt j * (1 - s j) * (1 - x) ^ 2 / ((1 - s j) * x + s j) := by ring
      _ = (1 - x) + ∑ j : Fin k, wInt j * (1 - s j) * (1 - x) ^ 2 / ((1 - s j) * x + s j) := by
            rw [hweights_one, one_mul]
  have hmat_diag : ∀ {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ) (lam : Fin n → ℝ),
      (∀ i, 0 < lam i) →
      (U * Matrix.diagonal (fun i => (-Real.log (lam i) : ℂ)) * Uᴴ -
       U * Matrix.diagonal (fun i => (rightGaussRadau s wInt wRight (lam i) : ℂ)) * Uᴴ).PosSemidef := by
    intro n U lam hlam
    let d : Fin n → ℂ := fun i => ((-Real.log (lam i) - rightGaussRadau s wInt wRight (lam i) : ℝ) : ℂ)
    have hdiff :
        U * Matrix.diagonal (fun i => (-Real.log (lam i) : ℂ)) * Uᴴ -
        U * Matrix.diagonal (fun i => (rightGaussRadau s wInt wRight (lam i) : ℂ)) * Uᴴ =
        U * Matrix.diagonal d * Uᴴ := by
      rw [← Matrix.sub_mul, ← Matrix.mul_sub]
      congr 2
      ext i j
      by_cases hij : i = j
      · subst hij; simp [d]
      · simp [Matrix.diagonal_apply_ne _ hij]
    rw [hdiff]
    have hdiag_psd : (Matrix.diagonal d).PosSemidef := by
      rw [Matrix.posSemidef_diagonal_iff]
      intro i
      dsimp only [d]
      exact Complex.le_def.mpr ⟨by simp [sub_nonneg.mpr (hscalar (lam i) (hlam i))], by simp⟩
    exact hdiag_psd.mul_mul_conjTranspose_same U
  refine ⟨hscalar, hmat_diag, ⟨hweights_one, hdivfree_sum⟩, ?_, ?_⟩
  · intro n A B C β W Dinv hAH hBH hwInt hBlocks hC_ge
    have hXHerm : (A - B).IsHermitian := by
      rw [Matrix.IsHermitian, Matrix.conjTranspose_sub, hAH.eq, hBH.eq]
    have hterm_psd : ∀ j : Fin k,
        (((wInt j * (1 - s j) : ℝ) : ℂ) • (W j - (A - B) * Dinv j * (A - B))).PosSemidef := by
      intro j
      obtain ⟨hDj_psd, hL, hR, hBlk⟩ := hBlocks j
      have hschur : (W j - (A - B) * Dinv j * (A - B)).PosSemidef :=
        ((division_free_block_matrix_schur_positivity (s j) (hs j).2 0 (A - B)
          (((1 - s j : ℝ) : ℂ) • B + ((s j : ℝ) : ℂ) • A) (Dinv j)
          hXHerm hDj_psd hL hR).2.2 (W j)).mp hBlk
      have hc_nn : 0 ≤ wInt j * (1 - s j) := mul_nonneg (hwInt j) (by linarith [(hs j).2])
      rw [Matrix.posSemidef_iff_dotProduct_mulVec]
      refine ⟨?_, fun v => ?_⟩
      · rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, hschur.isHermitian.eq]; simp
      · have hv := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hschur).2 v
        rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
        exact mul_nonneg (Complex.le_def.mpr ⟨by simp [hc_nn], by simp⟩) hv
    have hsum_psd :
        (∑ j : Fin k,
          ((wInt j * (1 - s j) : ℝ) : ℂ) • (W j - (A - B) * Dinv j * (A - B))).PosSemidef := by
      have hfold : ∀ t : Finset (Fin k),
          (∑ j ∈ t,
            ((wInt j * (1 - s j) : ℝ) : ℂ) • (W j - (A - B) * Dinv j * (A - B))).PosSemidef := by
        intro t
        classical
        induction t using Finset.induction with
        | empty => simp [Matrix.PosSemidef.zero]
        | insert a t ha ih => rw [Finset.sum_insert ha]; exact (hterm_psd a).add ih
      exact hfold Finset.univ
    have hdecomp :
        (β : ℂ) • C -
          ((A - B) + ∑ j : Fin k,
            ((wInt j * (1 - s j) : ℝ) : ℂ) • ((A - B) * Dinv j * (A - B))) =
        ((β : ℂ) • C -
          ((A - B) + ∑ j : Fin k, ((wInt j * (1 - s j) : ℝ) : ℂ) • W j)) +
        ∑ j : Fin k,
          ((wInt j * (1 - s j) : ℝ) : ℂ) • (W j - (A - B) * Dinv j * (A - B)) := by
      simp only [smul_sub, Finset.sum_sub_distrib]
      abel
    rw [hdecomp]
    exact hC_ge.add hsum_psd
  · intro n U a b hUUh hUhU ha hb A B Dinv
    have hAB_diag : A - B = U * Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ)) * Uᴴ := by
      dsimp only [A, B]
      rw [← Matrix.sub_mul, ← Matrix.mul_sub]
      congr 2; ext i j
      by_cases hij : i = j
      · subst hij; simp
      · simp [Matrix.diagonal_apply_ne _ hij]
    have hquad_diag : ∀ j : Fin k,
        (A - B) * Dinv j * (A - B) =
        U * Matrix.diagonal (fun i =>
          (((a i - b i) ^ 2 / ((1 - s j) * b i + s j * a i) : ℝ) : ℂ)) * Uᴴ := by
      intro j
      rw [hAB_diag]
      dsimp only [Dinv]
      have hstep1 :
          (U * Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ)) * Uᴴ) *
          (U * Matrix.diagonal (fun i => ((((1 - s j) * b i + s j * a i)⁻¹ : ℝ) : ℂ)) * Uᴴ) *
          (U * Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ)) * Uᴴ) =
          U * (Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ)) *
               Matrix.diagonal (fun i => ((((1 - s j) * b i + s j * a i)⁻¹ : ℝ) : ℂ)) *
               Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ))) * Uᴴ := by
        calc
          _ = U * Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ)) * (Uᴴ * U) *
              Matrix.diagonal (fun i => ((((1 - s j) * b i + s j * a i)⁻¹ : ℝ) : ℂ)) * (Uᴴ * U) *
              Matrix.diagonal (fun i => ((a i - b i : ℝ) : ℂ)) * Uᴴ := by simp only [Matrix.mul_assoc]
          _ = _ := by rw [hUhU, Matrix.mul_one, Matrix.mul_one]; simp only [Matrix.mul_assoc]
      rw [hstep1]
      congr 2
      rw [Matrix.diagonal_mul_diagonal, Matrix.diagonal_mul_diagonal]
      congr 1; funext i
      push_cast; rw [div_eq_mul_inv]; ring
    have hsum_eq :
        (A - B) + ∑ j : Fin k, ((wInt j * (1 - s j) : ℝ) : ℂ) • ((A - B) * Dinv j * (A - B)) =
        U * Matrix.diagonal (fun i => ((a i * rightGaussRadau s wInt wRight (b i / a i) : ℝ) : ℂ)) * Uᴴ := by
      simp_rw [hquad_diag]
      have hpull : ∀ j : Fin k,
          ((wInt j * (1 - s j) : ℝ) : ℂ) •
            (U * Matrix.diagonal (fun i =>
              (((a i - b i) ^ 2 / ((1 - s j) * b i + s j * a i) : ℝ) : ℂ)) * Uᴴ) =
          U * Matrix.diagonal (fun i =>
            ((wInt j * (1 - s j) * (a i - b i) ^ 2 / ((1 - s j) * b i + s j * a i) : ℝ) : ℂ)) * Uᴴ := by
        intro j
        rw [← Matrix.smul_mul, ← Matrix.mul_smul]
        congr 2; ext i l
        by_cases hil : i = l
        · subst hil; simp; ring
        · simp [Matrix.diagonal_apply_ne _ hil]
      simp_rw [hpull]
      have hfold_diag : ∀ (t : Finset (Fin k)) (f : Fin k → Fin n → ℂ),
          ∑ j ∈ t, U * Matrix.diagonal (f j) * Uᴴ =
          U * Matrix.diagonal (fun i => ∑ j ∈ t, f j i) * Uᴴ := by
        intro t f
        classical
        induction t using Finset.induction with
        | empty => simp
        | insert a t ha ih =>
            rw [Finset.sum_insert ha, ih, ← Matrix.add_mul, ← Matrix.mul_add]
            congr 2; ext i l
            by_cases hil : i = l
            · subst hil; simp [Finset.sum_insert ha]
            · simp [Matrix.diagonal_apply_ne _ hil]
      rw [hfold_diag, hAB_diag, ← Matrix.add_mul, ← Matrix.mul_add]
      congr 2; ext i l
      by_cases hil : i = l
      · subst hil
        simp only [Matrix.add_apply, Matrix.diagonal_apply_eq]
        rw [← Complex.ofReal_sum, ← Complex.ofReal_add]
        congr 1
        rw [hdivfree_sum (b i / a i) (div_pos (hb i) (ha i))]
        have hai : a i ≠ 0 := ne_of_gt (ha i)
        have hterm : ∀ j : Fin k,
            wInt j * (1 - s j) * (a i - b i) ^ 2 / ((1 - s j) * b i + s j * a i) =
            a i * (wInt j * (1 - s j) * (1 - b i / a i) ^ 2 / ((1 - s j) * (b i / a i) + s j)) := by
          intro j
          have hsj := hs j
          have hden : (1 - s j) * b i + s j * a i ≠ 0 := ne_of_gt (by nlinarith [ha i, hb i])
          have hden2 : (1 - s j) * (b i / a i) + s j = ((1 - s j) * b i + s j * a i) / a i := by
            field_simp [hai]
          rw [hden2]
          field_simp [hai, hden]
        simp_rw [hterm, ← Finset.mul_sum]
        field_simp [hai]
      · simp [Matrix.diagonal_apply_ne _ hil]
    rw [hsum_eq, ← Matrix.sub_mul, ← Matrix.mul_sub]
    have hdiag_diff :
        Matrix.diagonal (fun i => (a i * (-Real.log (b i / a i)) : ℂ)) -
        Matrix.diagonal (fun i => ((a i * rightGaussRadau s wInt wRight (b i / a i) : ℝ) : ℂ)) =
        Matrix.diagonal (fun i =>
          ((a i * (-Real.log (b i / a i) - rightGaussRadau s wInt wRight (b i / a i)) : ℝ) : ℂ)) := by
      ext i l
      by_cases hil : i = l
      · subst hil; simp; ring
      · simp [Matrix.diagonal_apply_ne _ hil]
    rw [hdiag_diff]
    have hpsd : (Matrix.diagonal (fun i =>
        ((a i * (-Real.log (b i / a i) - rightGaussRadau s wInt wRight (b i / a i)) : ℝ) : ℂ))).PosSemidef := by
      rw [Matrix.posSemidef_diagonal_iff]
      intro i
      have hge := sub_nonneg.mpr (hscalar (b i / a i) (div_pos (hb i) (ha i)))
      exact Complex.le_def.mpr ⟨by simp [mul_nonneg (le_of_lt (ha i)) hge], by simp⟩
    exact hpsd.mul_mul_conjTranspose_same U

/-- Certified concrete `m = 1` and `m = 2` right Gauss-Radau outer relaxations:
    - `m = 1`: `1 - x ≤ -log x`,
    - `m = 2` (`s₀ = 1/3, w₀ = 3/4, wRight = 1/4`):
      `(1 / 4) (1 - x) + (3 / 4) (1 - x) / ((2 / 3) x + 1 / 3) ≤ -log x` for all `x > 0`. -/
theorem right_gauss_radau_low_order_instances (x : ℝ) (hx : 0 < x) :
    (1 - x ≤ -Real.log x) ∧
    ((1 / 4 : ℝ) * (1 - x) + (3 / 4 : ℝ) * divFreeKernel (1 / 3) x ≤ -Real.log x) := by
  have hm1 : 1 - x ≤ -Real.log x := by
    have h := (right_gauss_radau_outer_relaxation_soundness (k := 0) Fin.elim0 Fin.elim0 1
      (fun j => Fin.elim0 j) (fun P hP => by
        have hdeg0 : P.natDegree = 0 := by omega
        have hPeq : P = Polynomial.C (P.coeff 0) := Polynomial.eq_C_of_natDegree_eq_zero hdeg0
        rw [hPeq]
        simp)).1 x hx
    simpa [rightGaussRadau] using h
  have hm2 : (1 / 4 : ℝ) * (1 - x) + (3 / 4 : ℝ) * divFreeKernel (1 / 3) x ≤ -Real.log x := by
    let s : Fin 1 → ℝ := fun _ => 1 / 3
    let w : Fin 1 → ℝ := fun _ => 3 / 4
    have h := (right_gauss_radau_outer_relaxation_soundness (k := 1) s w (1 / 4)
      (fun _ => ⟨by norm_num, by norm_num⟩) (fun P hP => by
        have hPsum : ∀ t : ℝ, P.eval t = P.coeff 0 + P.coeff 1 * t + P.coeff 2 * t ^ 2 := by
          intro t
          rw [Polynomial.eval_eq_sum_range' (by omega : P.natDegree < 3)]
          simp [Finset.sum_range_succ]
        have hfn : (fun t : ℝ => P.eval t) =
            fun t => P.coeff 0 + P.coeff 1 * t + P.coeff 2 * t ^ 2 := funext hPsum
        rw [hfn,
            intervalIntegral.integral_add
              (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) 1)
              (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) 1),
            intervalIntegral.integral_add
              (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) 1)
              (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) 1),
            intervalIntegral.integral_const, intervalIntegral.integral_const_mul,
            intervalIntegral.integral_const_mul]
        have hp1 : ∫ t in (0 : ℝ)..1, t = 1 / 2 := by simp
        have hp2 : ∫ t in (0 : ℝ)..1, t ^ 2 = 1 / 3 := by
          rw [integral_pow]; push_cast; ring
        rw [hp1, hp2]
        simp only [Fin.sum_univ_one, s, w, hPsum 1, hPsum (1 / 3), smul_eq_mul]
        ring)).1 x hx
    simpa [rightGaussRadau, s, w] using h
  exact ⟨hm1, hm2⟩

/-! ### Part 3: 16F BFSS Level-1 Exact Closed-Form Theorem -/

/-- Thermal bosonic coordinate weight `coth(β ω / 2) / (2 ω)`. -/
noncomputable def thermalCoordWeight (β ω : ℝ) : ℝ :=
  Real.cosh (β * ω / 2) / (2 * ω * Real.sinh (β * ω / 2))

/-- Thermal bosonic momentum weight `ω coth(β ω / 2) / 2`. -/
noncomputable def thermalMomWeight (β ω : ℝ) : ℝ :=
  ω * Real.cosh (β * ω / 2) / (2 * Real.sinh (β * ω / 2))

private lemma sinh_pos_of_pos {y : ℝ} (hy : 0 < y) : 0 < Real.sinh y := by
  rw [Real.sinh_eq]
  have h1 : 1 < Real.exp y := Real.one_lt_exp_iff.mpr hy
  have h2 : Real.exp (-y) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  linarith

private lemma hasDerivAt_cosh_local (t : ℝ) : HasDerivAt Real.cosh (Real.sinh t) t := by
  have hfn : Real.cosh = fun u => (Real.exp u + Real.exp (-u)) / 2 := funext Real.cosh_eq
  rw [hfn]
  have hneg : HasDerivAt (fun u : ℝ => Real.exp (-u)) (Real.exp (-t) * (-1)) t :=
    (Real.hasDerivAt_exp (-t)).comp t (hasDerivAt_id t).neg
  have hsum := ((Real.hasDerivAt_exp t).add hneg).div_const 2
  convert hsum using 1
  rw [Real.sinh_eq]
  ring

private lemma hasDerivAt_sinh_local (t : ℝ) : HasDerivAt Real.sinh (Real.cosh t) t := by
  have hfn : Real.sinh = fun u => (Real.exp u - Real.exp (-u)) / 2 := funext Real.sinh_eq
  rw [hfn]
  have hneg : HasDerivAt (fun u : ℝ => Real.exp (-u)) (Real.exp (-t) * (-1)) t :=
    (Real.hasDerivAt_exp (-t)).comp t (hasDerivAt_id t).neg
  have hsub := ((Real.hasDerivAt_exp t).sub hneg).div_const 2
  convert hsub using 1
  rw [Real.cosh_eq]
  ring

private lemma y_cosh_gt_sinh {y : ℝ} (hy : 0 < y) : Real.sinh y < y * Real.cosh y := by
  let q : ℝ → ℝ := fun t => t * Real.cosh t - Real.sinh t
  have hderiv : ∀ t : ℝ, HasDerivAt q (t * Real.sinh t) t := by
    intro t
    have h1 : HasDerivAt (fun u => u * Real.cosh u) (1 * Real.cosh t + t * Real.sinh t) t :=
      (hasDerivAt_id t).mul (hasDerivAt_cosh_local t)
    have h2 := h1.sub (hasDerivAt_sinh_local t)
    convert h2 using 1
    ring
  have hmvt := exists_hasDerivAt_eq_slope q (fun t => t * Real.sinh t) hy
    (fun t _ => (hderiv t).continuousAt.continuousWithinAt)
    (fun t _ => hderiv t)
  rcases hmvt with ⟨c, ⟨hc0, _⟩, hslope⟩
  have hq0 : q 0 = 0 := by dsimp only [q]; simp
  have hcs_pos : 0 < c * Real.sinh c := mul_pos hc0 (sinh_pos_of_pos hc0)
  rw [hq0, sub_zero, sub_zero] at hslope
  have hqy_pos : 0 < q y := by
    have := (div_pos_iff_of_pos_right hy).mp (hslope ▸ hcs_pos)
    exact this
  dsimp only [q] at hqy_pos
  linarith

private lemma coth_sqrt_strict_antitone_and_convex :
    let h : ℝ → ℝ := fun t => Real.cosh (Real.sqrt t) / (Real.sqrt t * Real.sinh (Real.sqrt t))
    StrictAntiOn h (Set.Ioi 0) ∧ ConvexOn ℝ (Set.Ioi 0) h := by
  intro h
  let h' : ℝ → ℝ := fun t =>
    -(Real.sqrt t + Real.sinh (Real.sqrt t) * Real.cosh (Real.sqrt t)) /
    (2 * (Real.sqrt t) ^ 3 * (Real.sinh (Real.sqrt t)) ^ 2)
  let h'' : ℝ → ℝ := fun t =>
    (3 * Real.sqrt t * Real.sinh (Real.sqrt t) +
     2 * (Real.sqrt t) ^ 2 * Real.cosh (Real.sqrt t) +
     3 * (Real.sinh (Real.sqrt t)) ^ 2 * Real.cosh (Real.sqrt t)) /
    (4 * (Real.sqrt t) ^ 5 * (Real.sinh (Real.sqrt t)) ^ 3)
  have hderiv1 : ∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt h (h' t) t := by
    intro t ht
    have ht_pos : 0 < t := ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht_pos
    have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
    have hsq : HasDerivAt (fun u : ℝ => Real.sqrt u) (1 / (2 * Real.sqrt t)) t :=
      Real.hasDerivAt_sqrt (ne_of_gt ht_pos)
    have hnum : HasDerivAt (fun u => Real.cosh (Real.sqrt u))
        (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_cosh_local (Real.sqrt t)).comp t hsq
    have hsh_d : HasDerivAt (fun u => Real.sinh (Real.sqrt u))
        (Real.cosh (Real.sqrt t) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_sinh_local (Real.sqrt t)).comp t hsq
    have hden : HasDerivAt (fun u => Real.sqrt u * Real.sinh (Real.sqrt u))
        ((1 / (2 * Real.sqrt t)) * Real.sinh (Real.sqrt t) +
         Real.sqrt t * (Real.cosh (Real.sqrt t) * (1 / (2 * Real.sqrt t)))) t :=
      hsq.mul hsh_d
    have hq := hnum.div hden (ne_of_gt (mul_pos hy_pos hsh_pos))
    convert hq using 1
    dsimp only [h']
    have hcs : Real.cosh (Real.sqrt t) ^ 2 - Real.sinh (Real.sqrt t) ^ 2 = 1 :=
      Real.cosh_sq_sub_sinh_sq _
    field_simp [ne_of_gt hy_pos, ne_of_gt hsh_pos]
    nlinarith [hcs]
  have hderiv2 : ∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt h' (h'' t) t := by
    intro t ht
    have ht_pos : 0 < t := ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht_pos
    have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
    have hy_sq : Real.sqrt t ^ 2 = t := Real.sq_sqrt (le_of_lt ht_pos)
    have hsq : HasDerivAt (fun u : ℝ => Real.sqrt u) (1 / (2 * Real.sqrt t)) t :=
      Real.hasDerivAt_sqrt (ne_of_gt ht_pos)
    have hsh_d : HasDerivAt (fun u => Real.sinh (Real.sqrt u))
        (Real.cosh (Real.sqrt t) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_sinh_local (Real.sqrt t)).comp t hsq
    have hch_d : HasDerivAt (fun u => Real.cosh (Real.sqrt u))
        (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_cosh_local (Real.sqrt t)).comp t hsq
    have hN : HasDerivAt (fun u => -(Real.sqrt u + Real.sinh (Real.sqrt u) * Real.cosh (Real.sqrt u)))
        (-(1 / (2 * Real.sqrt t) +
          (Real.cosh (Real.sqrt t) * (1 / (2 * Real.sqrt t)) * Real.cosh (Real.sqrt t) +
           Real.sinh (Real.sqrt t) * (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t)))))) t :=
      (hsq.add (hsh_d.mul hch_d)).neg
    have hD1 : HasDerivAt (fun u => 2 * (Real.sqrt u) ^ 3)
        (2 * (3 * (Real.sqrt t) ^ 2 * (1 / (2 * Real.sqrt t)))) t := by
      have hp := (hsq.pow 3).const_mul 2
      simpa [mul_assoc] using hp
    have hD2 : HasDerivAt (fun u => (Real.sinh (Real.sqrt u)) ^ 2)
        (2 * Real.sinh (Real.sqrt t) * (Real.cosh (Real.sqrt t) * (1 / (2 * Real.sqrt t)))) t := by
      have hp := hsh_d.pow 2
      convert hp using 1
      ring
    have hD : HasDerivAt (fun u => 2 * (Real.sqrt u) ^ 3 * (Real.sinh (Real.sqrt u)) ^ 2)
        (2 * (3 * (Real.sqrt t) ^ 2 * (1 / (2 * Real.sqrt t))) * (Real.sinh (Real.sqrt t)) ^ 2 +
         2 * (Real.sqrt t) ^ 3 * (2 * Real.sinh (Real.sqrt t) * (Real.cosh (Real.sqrt t) * (1 / (2 * Real.sqrt t))))) t :=
      hD1.mul hD2
    have hq := hN.div hD (ne_of_gt (by positivity : 0 < 2 * (Real.sqrt t) ^ 3 * (Real.sinh (Real.sqrt t)) ^ 2))
    convert hq using 1
    dsimp only [h'']
    set y := Real.sqrt t
    set s := Real.sinh y
    set c := Real.cosh y
    have hcs : c ^ 2 - s ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq y
    have hNval : -(1 / (2 * y) + (c * (1 / (2 * y)) * c + s * (s * (1 / (2 * y))))) =
        -(c ^ 2 / y) := by
      field_simp [ne_of_gt hy_pos]
      linear_combination hcs
    have hDval : 2 * (3 * y ^ 2 * (1 / (2 * y))) * s ^ 2 +
        2 * y ^ 3 * (2 * s * (c * (1 / (2 * y)))) = 3 * y * s ^ 2 + 2 * y ^ 2 * s * c := by
      field_simp [ne_of_gt hy_pos]
    rw [hNval, hDval]
    field_simp [ne_of_gt hy_pos, ne_of_gt hsh_pos]
    ring
  have hh'_neg : ∀ t ∈ Set.Ioi (0 : ℝ), h' t < 0 := by
    intro t ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht
    have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
    have hch_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
    dsimp only [h']
    exact div_neg_of_neg_of_pos (by nlinarith) (by positivity)
  have hh''_pos : ∀ t ∈ Set.Ioi (0 : ℝ), 0 < h'' t := by
    intro t ht
    have ht_pos : 0 < t := ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht_pos
    have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
    have hch_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
    dsimp only [h'']
    positivity
  have hanti : StrictAntiOn h (Set.Ioi 0) := by
    intro x hx y hy hxy
    have hx_pos : 0 < x := hx
    have hmvt := exists_hasDerivAt_eq_slope h h' hxy
      (fun t ht => (hderiv1 t (lt_of_lt_of_le hx_pos ht.1)).continuousAt.continuousWithinAt)
      (fun t ht => hderiv1 t (lt_trans hx_pos ht.1))
    rcases hmvt with ⟨c, ⟨hcx, _⟩, hslope⟩
    have hc_neg : h' c < 0 := hh'_neg c (lt_trans hx_pos hcx)
    have hdiv_neg : (h y - h x) / (y - x) < 0 := hslope ▸ hc_neg
    have hsub_neg : h y - h x < 0 := (div_neg_iff.mp hdiv_neg).resolve_left (fun h => by linarith) |>.1
    linarith
  have hmono' : StrictMonoOn h' (Set.Ioi 0) := by
    intro x hx y hy hxy
    have hx_pos : 0 < x := hx
    have hmvt := exists_hasDerivAt_eq_slope h' h'' hxy
      (fun t ht => (hderiv2 t (lt_of_lt_of_le hx_pos ht.1)).continuousAt.continuousWithinAt)
      (fun t ht => hderiv2 t (lt_trans hx_pos ht.1))
    rcases hmvt with ⟨c, ⟨hcx, _⟩, hslope⟩
    have hc_pos : 0 < h'' c := hh''_pos c (lt_trans hx_pos hcx)
    have hdiv_pos : 0 < (h' y - h' x) / (y - x) := hslope ▸ hc_pos
    have hsub_pos : 0 < h' y - h' x := (div_pos_iff_of_pos_right (sub_pos.mpr hxy)).mp hdiv_pos
    linarith
  have hconv : ConvexOn ℝ (Set.Ioi 0) h := by
    refine ⟨convex_Ioi 0, fun x hx y hy a b ha hb hab => ?_⟩
    simp only [smul_eq_mul]
    rcases eq_or_lt_of_le ha with rfl | ha_pos
    · have hb1 : b = 1 := by linarith
      subst hb1; simp
    · rcases eq_or_lt_of_le hb with rfl | hb_pos
      · have ha1 : a = 1 := by linarith
        subst ha1; simp
      · have hcase : ∀ u v p q : ℝ, 0 < u → u < v → 0 < p → 0 < q → p + q = 1 →
            h (p * u + q * v) ≤ p * h u + q * h v := by
          intro u v p q hu huv hp hq hpq
          let z : ℝ := p * u + q * v
          have huz : u < z := by dsimp only [z]; nlinarith
          have hzv : z < v := by dsimp only [z]; nlinarith
          have hm1 := exists_hasDerivAt_eq_slope h h' huz
            (fun t ht => (hderiv1 t (lt_of_lt_of_le hu ht.1)).continuousAt.continuousWithinAt)
            (fun t ht => hderiv1 t (lt_trans hu ht.1))
          have hm2 := exists_hasDerivAt_eq_slope h h' hzv
            (fun t ht => (hderiv1 t (lt_of_lt_of_le (lt_trans hu huz) ht.1)).continuousAt.continuousWithinAt)
            (fun t ht => hderiv1 t (lt_trans (lt_trans hu huz) ht.1))
          rcases hm1 with ⟨c1, ⟨hc1_gt, hc1_lt⟩, hs1⟩
          rcases hm2 with ⟨c2, ⟨hc2_gt, _⟩, hs2⟩
          have hle : h' c1 ≤ h' c2 :=
            le_of_lt (hmono' (lt_trans hu hc1_gt) (lt_trans (lt_trans hu huz) hc2_gt) (lt_trans hc1_lt hc2_gt))
          rw [hs1, hs2] at hle
          have hzu : z - u = q * (v - u) := by dsimp only [z]; nlinarith
          have hvz : v - z = p * (v - u) := by dsimp only [z]; nlinarith
          rw [hzu, hvz] at hle
          have h1 : (h z - h u) / (q * (v - u)) ≤ (h v - h z) / (p * (v - u)) := hle
          have hvu : 0 < v - u := sub_pos.mpr huv
          rw [div_le_div_iff₀ (mul_pos hq hvu) (mul_pos hp hvu)] at h1
          have h2 : (h z - h u) * p ≤ (h v - h z) * q := by nlinarith
          have h3 : (p + q) * h z ≤ p * h u + q * h v := by linarith
          rw [hpq, one_mul] at h3
          exact h3
        rcases lt_trichotomy x y with hxy | rfl | hyx
        · exact hcase x y a b hx hxy ha_pos hb_pos hab
        · have hax : a * x + b * x = x := by rw [← add_mul, hab, one_mul]
          have hfx : a * h x + b * h x = h x := by rw [← add_mul, hab, one_mul]
          rw [hax, hfx]
        · rw [add_comm (a * x), add_comm (a * h x)]
          exact hcase y x b a hy hyx hb_pos ha_pos (by linarith)
  exact ⟨hanti, hconv⟩

private lemma chebyshev_antitone_sum_ge {r : ℕ}
    (w u : Fin r → ℝ) (g₁ g₂ : ℝ → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hw1 : ∑ i : Fin r, w i = 1)
    (hu : ∀ i, 0 < u i)
    (hg1 : StrictAntiOn g₁ (Set.Ioi 0)) (hg2 : StrictAntiOn g₂ (Set.Ioi 0)) :
    (∑ i : Fin r, w i * g₁ (u i)) * (∑ i : Fin r, w i * g₂ (u i)) ≤
    ∑ i : Fin r, w i * (g₁ (u i) * g₂ (u i)) := by
  have hdbl : 0 ≤ ∑ i : Fin r, ∑ j : Fin r,
      w i * w j * (g₁ (u i) - g₁ (u j)) * (g₂ (u i) - g₂ (u j)) := by
    refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
    have hprod_nn : 0 ≤ (g₁ (u i) - g₁ (u j)) * (g₂ (u i) - g₂ (u j)) := by
      rcases lt_trichotomy (u i) (u j) with hlt | heq | hgt
      · have h1 := hg1 (hu i) (hu j) hlt
        have h2 := hg2 (hu i) (hu j) hlt
        exact mul_nonneg (by linarith) (by linarith)
      · rw [heq, sub_self, zero_mul]
      · have h1 := hg1 (hu j) (hu i) hgt
        have h2 := hg2 (hu j) (hu i) hgt
        exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
    have hww : 0 ≤ w i * w j := mul_nonneg (hw i) (hw j)
    have hrew : w i * w j * (g₁ (u i) - g₁ (u j)) * (g₂ (u i) - g₂ (u j)) =
        (w i * w j) * ((g₁ (u i) - g₁ (u j)) * (g₂ (u i) - g₂ (u j))) := by ring
    rw [hrew]
    exact mul_nonneg hww hprod_nn
  have hexp :
      ∑ i : Fin r, ∑ j : Fin r,
        w i * w j * (g₁ (u i) - g₁ (u j)) * (g₂ (u i) - g₂ (u j)) =
      2 * ((∑ i : Fin r, w i * (g₁ (u i) * g₂ (u i))) -
           (∑ i : Fin r, w i * g₁ (u i)) * (∑ j : Fin r, w j * g₂ (u j))) := by
    have hterm : ∀ i j : Fin r,
        w i * w j * (g₁ (u i) - g₁ (u j)) * (g₂ (u i) - g₂ (u j)) =
        (w i * (g₁ (u i) * g₂ (u i))) * w j + w i * (w j * (g₁ (u j) * g₂ (u j))) -
        (w i * g₁ (u i)) * (w j * g₂ (u j)) - (w i * g₂ (u i)) * (w j * g₁ (u j)) := by
      intro i j; ring
    simp_rw [hterm]
    simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum,
               hw1, mul_one, one_mul]
    ring
  rw [hexp] at hdbl
  linarith

/-- 16F BFSS Level-1 exact closed-form theorem:
    Let `β > 0` (`T = 1 / β`), and let `ω_* > 0` be the unique positive solution of
    `ω_*³ = 8 coth(β ω_* / 2)`. For ANY odd-KMS probability measure `(w, ω)` on `(0, ∞)` satisfying
    the planar 16F BFSS double-commutator identity `∑ w_i ω_i² = 16 x₂`:
    1. Unconditional existence and uniqueness of `ω_* > 0` (via IVT + strict monotonicity of
       `ω ↦ ω³ - 8 coth(βω/2)` on `(0, ∞)`),
    2. Exact lower bound `x₂ ≥ ω_*² / 16` (via Jensen on `u ↦ coth(β√u/2)/(2√u)`),
    3. Strict quantum momentum excess `p₂ > T`,
    4. Exact resolvent lower bound `R₁(μ) ≥ (ω_*² / 16) / (ω_*² + μ²)` for all `μ ∈ ℝ`
       (via Chebyshev covariance + Jensen on `u ↦ 1 / (u + μ²)`),
    5. Exact time-reversal unitary realification `U_T = diag(1, i)` simultaneously mapping all
       three Level-1 KMS matrices `(A, B = Aᵀ, C)` to real symmetric matrices. -/
theorem bfss_16f_level1_exact_closed_form {r : ℕ}
    (β ωStar : ℝ) (hβ : 0 < β) (hωStar_pos : 0 < ωStar)
    (hωStar_eq : ωStar ^ 3 = 8 * (Real.cosh (β * ωStar / 2) / Real.sinh (β * ωStar / 2)))
    (w ω : Fin r → ℝ) (hw : ∀ i, 0 ≤ w i) (hw1 : ∑ i : Fin r, w i = 1)
    (hω : ∀ i, 0 < ω i)
    (hBFSS_SD : ∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) :
    let T : ℝ := β⁻¹
    let x2 : ℝ := ∑ i : Fin r, w i * thermalCoordWeight β (ω i)
    let p2 : ℝ := ∑ i : Fin r, w i * thermalMomWeight β (ω i)
    let R1 : ℝ → ℝ := fun μ =>
      ∑ i : Fin r, w i * ((1 / ((ω i) ^ 2 + μ ^ 2)) * thermalCoordWeight β (ω i))
    let A : Matrix (Fin 2) (Fin 2) ℂ := !![(x2 : ℂ), Complex.I / 2; -(Complex.I / 2), (p2 : ℂ)]
    let B : Matrix (Fin 2) (Fin 2) ℂ := !![(x2 : ℂ), -(Complex.I / 2); Complex.I / 2, (p2 : ℂ)]
    let C : Matrix (Fin 2) (Fin 2) ℂ :=
      !![((1 / 2 : ℝ) : ℂ), Complex.I * (p2 : ℂ); -(Complex.I * (p2 : ℂ)), ((8 * x2 : ℝ) : ℂ)]
    let UT : Matrix (Fin 2) (Fin 2) ℂ := !![(1 : ℂ), 0; 0, Complex.I]
    ((∃ ω0 : ℝ, 0 < ω0 ∧ ω0 ^ 3 = 8 * (Real.cosh (β * ω0 / 2) / Real.sinh (β * ω0 / 2))) ∧
     (∀ ω' : ℝ, 0 < ω' →
       ω' ^ 3 = 8 * (Real.cosh (β * ω' / 2) / Real.sinh (β * ω' / 2)) → ω' = ωStar)) ∧
    (ωStar ^ 2 / 16 ≤ x2) ∧
    (T < p2) ∧
    (∀ μ : ℝ, (ωStar ^ 2 / 16) / (ωStar ^ 2 + μ ^ 2) ≤ R1 μ) ∧
    (UTᴴ * UT = 1 ∧ UT * UTᴴ = 1 ∧ B = Aᵀ ∧
     UTᴴ * A * UT = !![(x2 : ℂ), -((1 / 2 : ℝ) : ℂ); -((1 / 2 : ℝ) : ℂ), (p2 : ℂ)] ∧
     UTᴴ * B * UT = !![(x2 : ℂ), ((1 / 2 : ℝ) : ℂ); ((1 / 2 : ℝ) : ℂ), (p2 : ℂ)] ∧
     UTᴴ * C * UT = !![((1 / 2 : ℝ) : ℂ), -(p2 : ℂ); -(p2 : ℂ), ((8 * x2 : ℝ) : ℂ)]) := by
  intro T x2 p2 R1 A B C UT
  obtain ⟨hh_anti, hh_conv⟩ := coth_sqrt_strict_antitone_and_convex
  set h : ℝ → ℝ := fun t => Real.cosh (Real.sqrt t) / (Real.sqrt t * Real.sinh (Real.sqrt t))
  let f : ℝ → ℝ := fun u => (β / 4) * h ((β / 2) ^ 2 * u)
  have hf_eq : ∀ v : ℝ, 0 < v → f (v ^ 2) = thermalCoordWeight β v := by
    intro v hv
    dsimp only [f, h, thermalCoordWeight]
    have hsqrt : Real.sqrt ((β / 2) ^ 2 * v ^ 2) = β * v / 2 := by
      have h1 : (β / 2) ^ 2 * v ^ 2 = (β * v / 2) ^ 2 := by ring
      rw [h1, Real.sqrt_sq (by positivity)]
    rw [hsqrt]
    have hsh : Real.sinh (β * v / 2) ≠ 0 := ne_of_gt (sinh_pos_of_pos (by positivity))
    field_simp [ne_of_gt hβ, ne_of_gt hv, hsh]
    ring
  have hf_anti : StrictAntiOn f (Set.Ioi 0) := by
    intro u₁ hu₁ u₂ hu₂ hlt
    have hu1_pos : 0 < u₁ := hu₁
    have hu2_pos : 0 < u₂ := hu₂
    dsimp only [f]
    have hscaled : (β / 2) ^ 2 * u₁ < (β / 2) ^ 2 * u₂ :=
      mul_lt_mul_of_pos_left hlt (by positivity)
    exact mul_lt_mul_of_pos_left
      (hh_anti (show 0 < (β / 2) ^ 2 * u₁ by positivity)
               (show 0 < (β / 2) ^ 2 * u₂ by positivity) hscaled) (by positivity)
  have hf_conv : ConvexOn ℝ (Set.Ioi 0) f := by
    refine ⟨convex_Ioi 0, fun u₁ hu₁ u₂ hu₂ a b ha hb hab => ?_⟩
    have hu1_pos : 0 < u₁ := hu₁
    have hu2_pos : 0 < u₂ := hu₂
    simp only [smul_eq_mul, f]
    have hscale_eq : (β / 2) ^ 2 * (a * u₁ + b * u₂) =
        a * ((β / 2) ^ 2 * u₁) + b * ((β / 2) ^ 2 * u₂) := by ring
    rw [hscale_eq]
    have hu1' : (β / 2) ^ 2 * u₁ ∈ Set.Ioi (0 : ℝ) := by
      change 0 < (β / 2) ^ 2 * u₁; positivity
    have hu2' : (β / 2) ^ 2 * u₂ ∈ Set.Ioi (0 : ℝ) := by
      change 0 < (β / 2) ^ 2 * u₂; positivity
    have h1 := hh_conv.2 hu1' hu2' ha hb hab
    simp only [smul_eq_mul] at h1
    nlinarith
  -- Strict monotonicity of ω ↦ ω³ - 8 coth(βω/2) on (0, ∞)
  have hg_mono : StrictMonoOn
      (fun v : ℝ => v ^ 3 - 8 * (Real.cosh (β * v / 2) / Real.sinh (β * v / 2))) (Set.Ioi 0) := by
    intro v₁ hv₁ v₂ hv₂ hlt
    have hv1_pos : 0 < v₁ := hv₁
    have hv2_pos : 0 < v₂ := hv₂
    have hcub : v₁ ^ 3 < v₂ ^ 3 := pow_lt_pow_left₀ hlt (le_of_lt hv1_pos) (by norm_num)
    have hcoth_anti :
        Real.cosh (β * v₂ / 2) / Real.sinh (β * v₂ / 2) <
        Real.cosh (β * v₁ / 2) / Real.sinh (β * v₁ / 2) := by
      have hsh1 : 0 < Real.sinh (β * v₁ / 2) := sinh_pos_of_pos (by positivity)
      have hsh2 : 0 < Real.sinh (β * v₂ / 2) := sinh_pos_of_pos (by positivity)
      rw [div_lt_div_iff₀ hsh2 hsh1]
      have hdiff : Real.cosh (β * v₁ / 2) * Real.sinh (β * v₂ / 2) -
          Real.cosh (β * v₂ / 2) * Real.sinh (β * v₁ / 2) =
          Real.sinh (β * (v₂ - v₁) / 2) := by
        have harg : β * (v₂ - v₁) / 2 = β * v₂ / 2 - β * v₁ / 2 := by ring
        rw [harg, Real.sinh_sub]
        ring
      have hpos : 0 < Real.sinh (β * (v₂ - v₁) / 2) := sinh_pos_of_pos (by nlinarith)
      linarith
    linarith
  have hexist_root :
      ∃ ω0 : ℝ, 0 < ω0 ∧ ω0 ^ 3 = 8 * (Real.cosh (β * ω0 / 2) / Real.sinh (β * ω0 / 2)) := by
    let gRoot : ℝ → ℝ := fun v => v ^ 3 - 8 * (Real.cosh (β * v / 2) / Real.sinh (β * v / 2))
    let ωR : ℝ := max 3 (4 / β)
    have hωR_ge3 : 3 ≤ ωR := le_max_left _ _
    have hωR_ge4β : 4 / β ≤ ωR := le_max_right _ _
    have hcont : ContinuousOn gRoot (Set.Icc 1 ωR) := by
      dsimp only [gRoot]
      refine (continuous_pow 3).continuousOn.sub (continuousOn_const.mul ?_)
      refine ContinuousOn.div ?_ ?_ (fun v hv => ne_of_gt (sinh_pos_of_pos (by have : 1 ≤ v := hv.1; positivity)))
      · exact (Real.continuous_cosh.comp (by fun_prop)).continuousOn
      · exact (Real.continuous_sinh.comp (by fun_prop)).continuousOn
    have hg1_neg : gRoot 1 < 0 := by
      dsimp only [gRoot]
      have hsh : 0 < Real.sinh (β * 1 / 2) := sinh_pos_of_pos (by positivity)
      have hch_gt : Real.sinh (β * 1 / 2) < Real.cosh (β * 1 / 2) := by
        rw [Real.sinh_eq, Real.cosh_eq]
        have := Real.exp_pos (-(β * 1 / 2))
        linarith
      have h1lt : 1 < Real.cosh (β * 1 / 2) / Real.sinh (β * 1 / 2) := (one_lt_div hsh).mpr hch_gt
      linarith
    have hgR_pos : 0 < gRoot ωR := by
      dsimp only [gRoot]
      have hy_ge2 : 2 ≤ β * ωR / 2 := by
        have h1 : 4 ≤ β * ωR := (div_le_iff₀' hβ).mp hωR_ge4β
        linarith
      have hexp_ge3 : 3 ≤ Real.exp (β * ωR / 2) := by
        linarith [Real.add_one_le_exp (β * ωR / 2)]
      have hexp_neg_le : Real.exp (-(β * ωR / 2)) ≤ 1 / 3 := by
        rw [Real.exp_neg, one_div]
        exact inv_anti₀ (by norm_num) hexp_ge3
      have hsh : 0 < Real.sinh (β * ωR / 2) := sinh_pos_of_pos (by linarith)
      have hcoth_lt2 : Real.cosh (β * ωR / 2) / Real.sinh (β * ωR / 2) < 2 := by
        rw [div_lt_iff₀ hsh, Real.cosh_eq, Real.sinh_eq]
        linarith
      have hcub : 27 ≤ ωR ^ 3 := by
        have h3 : (3 : ℝ) ^ 3 ≤ ωR ^ 3 := pow_le_pow_left₀ (by norm_num) hωR_ge3 3
        norm_num at h3
        exact h3
      linarith
    have h0_mem : (0 : ℝ) ∈ Set.Icc (gRoot 1) (gRoot ωR) := ⟨le_of_lt hg1_neg, le_of_lt hgR_pos⟩
    obtain ⟨ω0, hmem, hroot⟩ := intermediate_value_Icc (by linarith : (1 : ℝ) ≤ ωR) hcont h0_mem
    refine ⟨ω0, by linarith [hmem.1], ?_⟩
    dsimp only [gRoot] at hroot
    linarith
  have huniq : ∀ ω' : ℝ, 0 < ω' →
      ω' ^ 3 = 8 * (Real.cosh (β * ω' / 2) / Real.sinh (β * ω' / 2)) → ω' = ωStar := by
    intro ω' hω' heq'
    rcases lt_trichotomy ω' ωStar with hlt | rfl | hgt
    · have := hg_mono hω' hωStar_pos hlt; linarith
    · rfl
    · have := hg_mono hωStar_pos hω' hgt; linarith
  -- Positivity of x2
  have hx2_pos : 0 < x2 := by
    have hex : ∃ i₀ : Fin r, 0 < w i₀ := by
      by_contra hall; push Not at hall
      have h0 : ∑ i : Fin r, w i = 0 :=
        Finset.sum_eq_zero fun i _ => le_antisymm (hall i) (hw i)
      linarith
    rcases hex with ⟨i₀, hi₀⟩
    refine Finset.sum_pos' (fun i _ => ?_) ⟨i₀, Finset.mem_univ i₀, ?_⟩
    · have hωi := hω i
      have hch : 0 < Real.cosh (β * ω i / 2) := Real.cosh_pos _
      have hsh : 0 < Real.sinh (β * ω i / 2) := sinh_pos_of_pos (by positivity)
      unfold thermalCoordWeight
      exact mul_nonneg (hw i) (by positivity)
    · have hωi := hω i₀
      have hch : 0 < Real.cosh (β * ω i₀ / 2) := Real.cosh_pos _
      have hsh : 0 < Real.sinh (β * ω i₀ / 2) := sinh_pos_of_pos (by positivity)
      unfold thermalCoordWeight
      positivity
  -- (2) x2 ≥ ωStar² / 16 via Jensen
  have hx2_lb : ωStar ^ 2 / 16 ≤ x2 := by
    have hjensen := hf_conv.map_sum_le (t := Finset.univ) (w := w) (p := fun i => (ω i) ^ 2)
      (fun i _ => hw i) hw1 (fun i _ => sq_pos_of_pos (hω i))
    simp only [smul_eq_mul] at hjensen
    have hmean_eq : ∑ i : Fin r, w i * (ω i) ^ 2 = 16 * x2 := hBFSS_SD
    have hrhs_eq : ∑ i : Fin r, w i * f ((ω i) ^ 2) = x2 := by
      dsimp only [x2]
      refine Finset.sum_congr rfl fun i _ => by rw [hf_eq (ω i) (hω i)]
    rw [hmean_eq, hrhs_eq] at hjensen
    let v : ℝ := Real.sqrt (16 * x2)
    have hv_pos : 0 < v := Real.sqrt_pos.mpr (by linarith)
    have hv_sq : v ^ 2 = 16 * x2 := Real.sq_sqrt (by linarith)
    rw [← hv_sq, hf_eq v hv_pos] at hjensen
    unfold thermalCoordWeight at hjensen
    have hsh_pos : 0 < Real.sinh (β * v / 2) := sinh_pos_of_pos (by positivity)
    have hcub_ge : 8 * (Real.cosh (β * v / 2) / Real.sinh (β * v / 2)) ≤ v ^ 3 := by
      have h1 : Real.cosh (β * v / 2) / (2 * v * Real.sinh (β * v / 2)) ≤ v ^ 2 / 16 := by
        linarith
      have h2 := (div_le_iff₀ (by positivity : 0 < 2 * v * Real.sinh (β * v / 2))).mp h1
      have h3 : 8 * Real.cosh (β * v / 2) ≤ v ^ 3 * Real.sinh (β * v / 2) := by nlinarith
      have h4 : Real.cosh (β * v / 2) / Real.sinh (β * v / 2) ≤ v ^ 3 / 8 := by
        rw [div_le_iff₀ hsh_pos]; linarith
      linarith
    have hv_ge : ωStar ≤ v := by
      by_contra hlt
      push Not at hlt
      have := hg_mono hv_pos hωStar_pos hlt
      linarith
    have hsq_ge : ωStar ^ 2 ≤ v ^ 2 := pow_le_pow_left₀ (le_of_lt hωStar_pos) hv_ge 2
    linarith
  -- (3) p2 > T via y cosh y > sinh y
  have hp2_gt : T < p2 := by
    have hpt : ∀ i : Fin r, T < thermalMomWeight β (ω i) := by
      intro i
      unfold thermalMomWeight
      dsimp only [T]
      have hy : 0 < β * ω i / 2 := by have := hω i; positivity
      have hsh : 0 < Real.sinh (β * ω i / 2) := sinh_pos_of_pos hy
      have hgt := y_cosh_gt_sinh hy
      rw [inv_eq_one_div, div_lt_div_iff₀ hβ (by positivity)]
      linarith
    have hex : ∃ i₀ : Fin r, 0 < w i₀ := by
      by_contra hall; push Not at hall
      have h0 : ∑ i : Fin r, w i = 0 :=
        Finset.sum_eq_zero fun i _ => le_antisymm (hall i) (hw i)
      linarith
    rcases hex with ⟨i₀, hi₀⟩
    have hsum_gt : ∑ i : Fin r, w i * T < ∑ i : Fin r, w i * thermalMomWeight β (ω i) :=
      Finset.sum_lt_sum (fun i _ => mul_le_mul_of_nonneg_left (le_of_lt (hpt i)) (hw i))
        ⟨i₀, Finset.mem_univ i₀, mul_lt_mul_of_pos_left (hpt i₀) hi₀⟩
    have hL : ∑ i : Fin r, w i * T = T := by rw [← Finset.sum_mul, hw1, one_mul]
    linarith
  -- (4) R1(μ) ≥ (ωStar² / 16) / (ωStar² + μ²) via Chebyshev + Jensen
  have hR1_lb : ∀ μ : ℝ, (ωStar ^ 2 / 16) / (ωStar ^ 2 + μ ^ 2) ≤ R1 μ := by
    intro μ
    let g₁ : ℝ → ℝ := fun u => 1 / (u + μ ^ 2)
    have hg1_anti : StrictAntiOn g₁ (Set.Ioi 0) := by
      intro u₁ hu₁ u₂ hu₂ hlt
      dsimp only [g₁]
      have h1 : 0 < u₁ + μ ^ 2 := by have : 0 < u₁ := hu₁; positivity
      have h2 : 0 < u₂ + μ ^ 2 := by have : 0 < u₂ := hu₂; positivity
      rw [div_lt_div_iff₀ h2 h1]
      linarith
    have hg1_conv : ConvexOn ℝ (Set.Ioi 0) g₁ := by
      refine ⟨convex_Ioi 0, fun u₁ hu₁ u₂ hu₂ a b ha hb hab => ?_⟩
      simp only [smul_eq_mul, g₁]
      have h1 : 0 < u₁ + μ ^ 2 := by have : 0 < u₁ := hu₁; positivity
      have h2 : 0 < u₂ + μ ^ 2 := by have : 0 < u₂ := hu₂; positivity
      have hm : 0 < a * u₁ + b * u₂ + μ ^ 2 := by
        have hpos : 0 < a * u₁ + b * u₂ := by
          rcases eq_or_lt_of_le ha with rfl | ha'
          · have hb1 : b = 1 := by linarith
            subst hb1; simp; exact hu₂
          · have : 0 ≤ b * u₂ := mul_nonneg hb (le_of_lt hu₂)
            nlinarith [mul_pos ha' hu₁]
        positivity
      have hdiff :
          a * (1 / (u₁ + μ ^ 2)) + b * (1 / (u₂ + μ ^ 2)) - 1 / (a * u₁ + b * u₂ + μ ^ 2) =
          a * b * (u₁ - u₂) ^ 2 / ((u₁ + μ ^ 2) * (u₂ + μ ^ 2) * (a * u₁ + b * u₂ + μ ^ 2)) := by
        have hb_eq : b = 1 - a := by linarith
        subst hb_eq
        field_simp [ne_of_gt h1, ne_of_gt h2, ne_of_gt hm]
        ring
      have hnn : 0 ≤ a * b * (u₁ - u₂) ^ 2 / ((u₁ + μ ^ 2) * (u₂ + μ ^ 2) * (a * u₁ + b * u₂ + μ ^ 2)) := by
        positivity
      linarith
    have hcheb := chebyshev_antitone_sum_ge w (fun i => (ω i) ^ 2) g₁ f hw hw1
      (fun i => sq_pos_of_pos (hω i)) hg1_anti hf_anti
    have hR1_eq : R1 μ = ∑ i : Fin r, w i * (g₁ ((ω i) ^ 2) * f ((ω i) ^ 2)) := by
      dsimp only [R1, g₁]
      refine Finset.sum_congr rfl fun i _ => by rw [hf_eq (ω i) (hω i)]
    have hx2_eq : x2 = ∑ i : Fin r, w i * f ((ω i) ^ 2) := by
      dsimp only [x2]
      refine Finset.sum_congr rfl fun i _ => by rw [hf_eq (ω i) (hω i)]
    have hjensen_g1 := hg1_conv.map_sum_le (t := Finset.univ) (w := w) (p := fun i => (ω i) ^ 2)
      (fun i _ => hw i) hw1 (fun i _ => sq_pos_of_pos (hω i))
    simp only [smul_eq_mul] at hjensen_g1
    rw [hBFSS_SD] at hjensen_g1
    have hstep1 : g₁ (16 * x2) * x2 ≤ R1 μ := by
      rw [hR1_eq]
      rw [← hx2_eq] at hcheb
      have hmul := mul_le_mul_of_nonneg_right hjensen_g1 (le_of_lt hx2_pos)
      linarith
    have hstep2 : (ωStar ^ 2 / 16) / (ωStar ^ 2 + μ ^ 2) ≤ g₁ (16 * x2) * x2 := by
      dsimp only [g₁]
      have hd1 : 0 < ωStar ^ 2 + μ ^ 2 := by positivity
      have hd2 : 0 < 16 * x2 + μ ^ 2 := by positivity
      have hrew : 1 / (16 * x2 + μ ^ 2) * x2 = x2 / (16 * x2 + μ ^ 2) := by ring
      rw [hrew, div_le_div_iff₀ hd1 hd2]
      nlinarith [sq_nonneg μ]
    linarith
  -- (5) Time-reversal unitary realification of ALL THREE Level-1 KMS matrices (A, B, C)
  have hrealif :
      UTᴴ * UT = 1 ∧ UT * UTᴴ = 1 ∧ B = Aᵀ ∧
      UTᴴ * A * UT = !![(x2 : ℂ), -((1 / 2 : ℝ) : ℂ); -((1 / 2 : ℝ) : ℂ), (p2 : ℂ)] ∧
      UTᴴ * B * UT = !![(x2 : ℂ), ((1 / 2 : ℝ) : ℂ); ((1 / 2 : ℝ) : ℂ), (p2 : ℂ)] ∧
      UTᴴ * C * UT = !![((1 / 2 : ℝ) : ℂ), -(p2 : ℂ); -(p2 : ℂ), ((8 * x2 : ℝ) : ℂ)] := by
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · ext i j; fin_cases i <;> fin_cases j <;> simp [UT, Matrix.mul_apply, Fin.sum_univ_two]
    · ext i j; fin_cases i <;> fin_cases j <;> simp [UT, Matrix.mul_apply, Fin.sum_univ_two]
    · ext i j; fin_cases i <;> fin_cases j <;> simp [A, B]
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [UT, A, Matrix.mul_apply, Fin.sum_univ_two]
      all_goals (ring_nf; rw [Complex.I_sq]; ring)
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [UT, B, Matrix.mul_apply, Fin.sum_univ_two]
      all_goals (ring_nf; rw [Complex.I_sq]; ring)
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [UT, C, Matrix.mul_apply, Fin.sum_univ_two]
      all_goals (ring_nf; rw [Complex.I_sq]; ring)
  exact ⟨⟨hexist_root, huniq⟩, hx2_lb, hp2_gt, hR1_lb, hrealif⟩

private lemma hasDerivAt_tanh_local (t : ℝ) :
    HasDerivAt Real.tanh (1 / Real.cosh t ^ 2) t := by
  have hfn : Real.tanh = fun u => Real.sinh u / Real.cosh u := funext Real.tanh_eq_sinh_div_cosh
  rw [hfn]
  have h := (hasDerivAt_sinh_local t).div (hasDerivAt_cosh_local t) (ne_of_gt (Real.cosh_pos t))
  convert h using 1
  have hcs : Real.cosh t ^ 2 - Real.sinh t ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq t
  field_simp [ne_of_gt (Real.cosh_pos t)]
  linarith

private lemma lt_sinh_of_pos {x : ℝ} (hx : 0 < x) : x < Real.sinh x := by
  let q : ℝ → ℝ := fun t => Real.sinh t - t
  have hderiv : ∀ t : ℝ, HasDerivAt q (Real.cosh t - 1) t := fun t =>
    (hasDerivAt_sinh_local t).sub (hasDerivAt_id t)
  have hmvt := exists_hasDerivAt_eq_slope q (fun t => Real.cosh t - 1) hx
    (fun t _ => (hderiv t).continuousAt.continuousWithinAt)
    (fun t _ => hderiv t)
  rcases hmvt with ⟨c, ⟨hc0, _⟩, hslope⟩
  have hq0 : q 0 = 0 := by dsimp only [q]; simp
  have hch_gt1 : 1 < Real.cosh c := by
    have hsh : 0 < Real.sinh c := sinh_pos_of_pos hc0
    have hcs := Real.cosh_sq_sub_sinh_sq c
    have hch_pos := Real.cosh_pos c
    nlinarith
  rw [hq0, sub_zero, sub_zero] at hslope
  have hpos : 0 < q x := (div_pos_iff_of_pos_right hx).mp (hslope ▸ sub_pos.mpr hch_gt1)
  dsimp only [q] at hpos
  linarith

private lemma rpow_three_halves_eq_mul_sqrt {u : ℝ} (hu : 0 < u) :
    u ^ ((3 : ℝ) / 2) = u * Real.sqrt u := by
  have h1 : ((3 : ℝ) / 2) = 1 + (1 / 2 : ℝ) := by norm_num
  rw [h1, Real.rpow_add hu, Real.rpow_one, Real.sqrt_eq_rpow]

private lemma strictConvexOn_Ioi_of_second_deriv_pos
    (f f' f'' : ℝ → ℝ)
    (h1 : ∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt f (f' t) t)
    (h2 : ∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt f' (f'' t) t)
    (hpos : ∀ t ∈ Set.Ioi (0 : ℝ), 0 < f'' t) :
    StrictMonoOn f' (Set.Ioi 0) ∧
    StrictConvexOn ℝ (Set.Ioi 0) f ∧
    (∀ u₀ ∈ Set.Ioi (0 : ℝ), ∀ u ∈ Set.Ioi (0 : ℝ), u ≠ u₀ →
      f u₀ + f' u₀ * (u - u₀) < f u) := by
  have hmono' : StrictMonoOn f' (Set.Ioi 0) := by
    intro x hx y hy hxy
    have hx_pos : 0 < x := hx
    have hmvt := exists_hasDerivAt_eq_slope f' f'' hxy
      (fun t ht => (h2 t (lt_of_lt_of_le hx_pos ht.1)).continuousAt.continuousWithinAt)
      (fun t ht => h2 t (lt_trans hx_pos ht.1))
    rcases hmvt with ⟨c, ⟨hcx, _⟩, hslope⟩
    have hc_pos : 0 < f'' c := hpos c (lt_trans hx_pos hcx)
    have hdiv_pos : 0 < (f' y - f' x) / (y - x) := hslope ▸ hc_pos
    have hsub_pos : 0 < f' y - f' x := (div_pos_iff_of_pos_right (sub_pos.mpr hxy)).mp hdiv_pos
    linarith
  have hstrict_case : ∀ u v a b : ℝ, 0 < u → u < v → 0 < a → 0 < b → a + b = 1 →
      f (a * u + b * v) < a * f u + b * f v := by
    intro u v a b hu huv ha hb hab
    let z : ℝ := a * u + b * v
    have huz : u < z := by dsimp only [z]; nlinarith
    have hzv : z < v := by dsimp only [z]; nlinarith
    have hm1 := exists_hasDerivAt_eq_slope f f' huz
      (fun t ht => (h1 t (lt_of_lt_of_le hu ht.1)).continuousAt.continuousWithinAt)
      (fun t ht => h1 t (lt_trans hu ht.1))
    have hm2 := exists_hasDerivAt_eq_slope f f' hzv
      (fun t ht => (h1 t (lt_of_lt_of_le (lt_trans hu huz) ht.1)).continuousAt.continuousWithinAt)
      (fun t ht => h1 t (lt_trans (lt_trans hu huz) ht.1))
    rcases hm1 with ⟨c1, ⟨hc1_gt, hc1_lt⟩, hs1⟩
    rcases hm2 with ⟨c2, ⟨hc2_gt, _⟩, hs2⟩
    have hlt : f' c1 < f' c2 :=
      hmono' (lt_trans hu hc1_gt) (lt_trans (lt_trans hu huz) hc2_gt) (lt_trans hc1_lt hc2_gt)
    rw [hs1, hs2] at hlt
    have hzu : z - u = b * (v - u) := by dsimp only [z]; nlinarith
    have hvz : v - z = a * (v - u) := by dsimp only [z]; nlinarith
    rw [hzu, hvz] at hlt
    have hvu : 0 < v - u := sub_pos.mpr huv
    rw [div_lt_div_iff₀ (mul_pos hb hvu) (mul_pos ha hvu)] at hlt
    have hstep : (f z - f u) * a < (f v - f z) * b := by nlinarith
    have hcomb : (a + b) * f z < a * f u + b * f v := by linarith
    rw [hab, one_mul] at hcomb
    exact hcomb
  have hsconv : StrictConvexOn ℝ (Set.Ioi 0) f := by
    refine ⟨convex_Ioi 0, fun x hx y hy hxy a b ha hb hab => ?_⟩
    simp only [smul_eq_mul]
    rcases lt_or_gt_of_ne hxy with hlt | hgt
    · exact hstrict_case x y a b hx hlt ha hb hab
    · rw [add_comm (a * x), add_comm (a * f x)]
      exact hstrict_case y x b a hy hgt hb ha (by linarith)
  have htan : ∀ u₀ ∈ Set.Ioi (0 : ℝ), ∀ u ∈ Set.Ioi (0 : ℝ), u ≠ u₀ →
      f u₀ + f' u₀ * (u - u₀) < f u := by
    intro u₀ hu₀ u hu hne
    have hu₀_pos : 0 < u₀ := hu₀
    have hu_pos : 0 < u := hu
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · have hmvt := exists_hasDerivAt_eq_slope f f' hlt
        (fun t ht => (h1 t (lt_of_lt_of_le hu_pos ht.1)).continuousAt.continuousWithinAt)
        (fun t ht => h1 t (lt_trans hu_pos ht.1))
      rcases hmvt with ⟨c, ⟨hc_gt, hc_lt⟩, hslope⟩
      have hfc_lt : f' c < f' u₀ := hmono' (lt_trans hu_pos hc_gt) hu₀ hc_lt
      rw [hslope] at hfc_lt
      have hmul := (div_lt_iff₀ (sub_pos.mpr hlt)).mp hfc_lt
      linarith
    · have hmvt := exists_hasDerivAt_eq_slope f f' hgt
        (fun t ht => (h1 t (lt_of_lt_of_le hu₀_pos ht.1)).continuousAt.continuousWithinAt)
        (fun t ht => h1 t (lt_trans hu₀_pos ht.1))
      rcases hmvt with ⟨c, ⟨hc_gt, _⟩, hslope⟩
      have hfc_gt : f' u₀ < f' c := hmono' hu₀ (lt_trans hu₀_pos hc_gt) hc_gt
      rw [hslope] at hfc_gt
      have hmul := (lt_div_iff₀ (sub_pos.mpr hgt)).mp hfc_gt
      linarith
  exact ⟨hmono', hsconv, htan⟩

private lemma sqrt_tanh_and_rpow32_tanh_derivs :
    let G : ℝ → ℝ := fun t => Real.sqrt t * Real.tanh (Real.sqrt t)
    let G' : ℝ → ℝ := fun t =>
      Real.tanh (Real.sqrt t) / (2 * Real.sqrt t) + 1 / (2 * Real.cosh (Real.sqrt t) ^ 2)
    let G'' : ℝ → ℝ := fun t =>
      (Real.sqrt t * Real.cosh (Real.sqrt t) -
       Real.sinh (Real.sqrt t) * Real.cosh (Real.sqrt t) ^ 2 -
       2 * (Real.sqrt t) ^ 2 * Real.sinh (Real.sqrt t)) /
      (4 * (Real.sqrt t) ^ 3 * Real.cosh (Real.sqrt t) ^ 3)
    let H : ℝ → ℝ := fun t => t * Real.sqrt t * Real.tanh (Real.sqrt t)
    let H' : ℝ → ℝ := fun t =>
      (3 / 2 : ℝ) * Real.sqrt t * Real.tanh (Real.sqrt t) + t / (2 * Real.cosh (Real.sqrt t) ^ 2)
    let H'' : ℝ → ℝ := fun t =>
      (Real.sinh (Real.sqrt t) * (3 * Real.cosh (Real.sqrt t) ^ 2 - 2 * (Real.sqrt t) ^ 2) +
       5 * Real.sqrt t * Real.cosh (Real.sqrt t)) /
      (4 * Real.sqrt t * Real.cosh (Real.sqrt t) ^ 3)
    (∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt G (G' t) t ∧ HasDerivAt G' (G'' t) t ∧ 0 < G' t ∧ G'' t < 0) ∧
    (∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt H (H' t) t ∧ HasDerivAt H' (H'' t) t ∧ 0 < H' t ∧ 0 < H'' t) := by
  intro G G' G'' H H' H''
  have hG1 : ∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt G (G' t) t := by
    intro t ht
    have ht_pos : 0 < t := ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht_pos
    have hc_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
    have hsq : HasDerivAt (fun u : ℝ => Real.sqrt u) (1 / (2 * Real.sqrt t)) t :=
      Real.hasDerivAt_sqrt (ne_of_gt ht_pos)
    have hth : HasDerivAt (fun u : ℝ => Real.tanh (Real.sqrt u))
        ((1 / Real.cosh (Real.sqrt t) ^ 2) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_tanh_local (Real.sqrt t)).comp t hsq
    have hm := hsq.mul hth
    refine hm.congr_deriv ?_
    dsimp only [G']
    field_simp [ne_of_gt hy_pos, ne_of_gt hc_pos]
  have hG2 : ∀ t ∈ Set.Ioi (0 : ℝ), HasDerivAt G' (G'' t) t := by
    intro t ht
    have ht_pos : 0 < t := ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht_pos
    have hc_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
    have hsq : HasDerivAt (fun u : ℝ => Real.sqrt u) (1 / (2 * Real.sqrt t)) t :=
      Real.hasDerivAt_sqrt (ne_of_gt ht_pos)
    have hth : HasDerivAt (fun u : ℝ => Real.tanh (Real.sqrt u))
        ((1 / Real.cosh (Real.sqrt t) ^ 2) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_tanh_local (Real.sqrt t)).comp t hsq
    have hch : HasDerivAt (fun u : ℝ => Real.cosh (Real.sqrt u))
        (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_cosh_local (Real.sqrt t)).comp t hsq
    have hd1 := hth.div (hsq.const_mul 2) (ne_of_gt (by positivity : 0 < 2 * Real.sqrt t))
    have hden2 : HasDerivAt (fun u : ℝ => 2 * Real.cosh (Real.sqrt u) ^ 2)
        (2 * (2 * Real.cosh (Real.sqrt t) ^ 1 * (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t))))) t :=
      (hch.pow 2).const_mul 2
    have hd2 := (hasDerivAt_const t (1 : ℝ)).div hden2
      (ne_of_gt (by positivity : 0 < 2 * Real.cosh (Real.sqrt t) ^ 2))
    have hsum := hd1.add hd2
    convert hsum using 1
    dsimp only [G'']
    rw [Real.tanh_eq_sinh_div_cosh]
    field_simp [ne_of_gt hy_pos, ne_of_gt hc_pos]
    ring
  have hG'_pos : ∀ t ∈ Set.Ioi (0 : ℝ), 0 < G' t := by
    intro t ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht
    have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
    have hch_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
    dsimp only [G']
    rw [Real.tanh_eq_sinh_div_cosh]
    positivity
  have hG''_neg : ∀ t ∈ Set.Ioi (0 : ℝ), G'' t < 0 := by
    intro t ht
    have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht
    have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
    have hch_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
    have hlt_sh : Real.sqrt t < Real.sinh (Real.sqrt t) := lt_sinh_of_pos hy_pos
    have hch_gt1 : 1 < Real.cosh (Real.sqrt t) := by
      have hcs := Real.cosh_sq_sub_sinh_sq (Real.sqrt t)
      nlinarith
    dsimp only [G'']
    refine div_neg_of_neg_of_pos ?_ (by positivity)
    have h1 : Real.sqrt t * Real.cosh (Real.sqrt t) <
        Real.sinh (Real.sqrt t) * Real.cosh (Real.sqrt t) :=
      mul_lt_mul_of_pos_right hlt_sh hch_pos
    have h2 : Real.sinh (Real.sqrt t) * Real.cosh (Real.sqrt t) <
        Real.sinh (Real.sqrt t) * Real.cosh (Real.sqrt t) ^ 2 := by
      have hch_sq : Real.cosh (Real.sqrt t) < Real.cosh (Real.sqrt t) ^ 2 := by
        calc
          Real.cosh (Real.sqrt t) = Real.cosh (Real.sqrt t) * 1 := (mul_one _).symm
          _ < Real.cosh (Real.sqrt t) * Real.cosh (Real.sqrt t) :=
                mul_lt_mul_of_pos_left hch_gt1 hch_pos
          _ = Real.cosh (Real.sqrt t) ^ 2 := (sq _).symm
      exact mul_lt_mul_of_pos_left hch_sq hsh_pos
    have h3 : 0 < 2 * (Real.sqrt t) ^ 2 * Real.sinh (Real.sqrt t) := by positivity
    linarith
  refine ⟨fun t ht => ⟨hG1 t ht, hG2 t ht, hG'_pos t ht, hG''_neg t ht⟩, fun t ht => ?_⟩
  have ht_pos : 0 < t := ht
  have hy_pos : 0 < Real.sqrt t := Real.sqrt_pos.mpr ht_pos
  have hsh_pos : 0 < Real.sinh (Real.sqrt t) := sinh_pos_of_pos hy_pos
  have hc_pos : 0 < Real.cosh (Real.sqrt t) := Real.cosh_pos _
  have hy_sq : Real.sqrt t ^ 2 = t := Real.sq_sqrt (le_of_lt ht_pos)
  have hH1 : HasDerivAt H (H' t) t := by
    have hfn : H = fun u => u * G u := by funext u; dsimp only [H, G]; ring
    rw [hfn]
    refine ((hasDerivAt_id t).mul (hG1 t ht)).congr_deriv ?_
    simp only [id_eq]
    dsimp only [G, G', H']
    rw [Real.tanh_eq_sinh_div_cosh]
    field_simp [ne_of_gt hy_pos, ne_of_gt hc_pos]
    ring_nf
    rw [hy_sq]
    ring
  have hH2 : HasDerivAt H' (H'' t) t := by
    have hfn : H' = fun u => (3 / 2 : ℝ) * G u + u / (2 * Real.cosh (Real.sqrt u) ^ 2) := by
      funext u; dsimp only [H', G]; ring
    rw [hfn]
    have hsq : HasDerivAt (fun u : ℝ => Real.sqrt u) (1 / (2 * Real.sqrt t)) t :=
      Real.hasDerivAt_sqrt (ne_of_gt ht_pos)
    have hch : HasDerivAt (fun u : ℝ => Real.cosh (Real.sqrt u))
        (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t))) t :=
      (hasDerivAt_cosh_local (Real.sqrt t)).comp t hsq
    have hden2 : HasDerivAt (fun u : ℝ => 2 * Real.cosh (Real.sqrt u) ^ 2)
        (2 * (2 * Real.cosh (Real.sqrt t) ^ 1 * (Real.sinh (Real.sqrt t) * (1 / (2 * Real.sqrt t))))) t :=
      (hch.pow 2).const_mul 2
    have hd2 := (hasDerivAt_id t).div hden2
      (ne_of_gt (by positivity : 0 < 2 * Real.cosh (Real.sqrt t) ^ 2))
    refine (((hG1 t ht).const_mul (3 / 2 : ℝ)).add hd2).congr_deriv ?_
    simp only [id_eq]
    dsimp only [G', H'']
    rw [Real.tanh_eq_sinh_div_cosh]
    field_simp [ne_of_gt hy_pos, ne_of_gt hc_pos]
    rw [hy_sq]
    ring
  have hH'_pos : 0 < H' t := by
    dsimp only [H']
    rw [Real.tanh_eq_sinh_div_cosh]
    positivity
  have hH''_pos : 0 < H'' t := by
    have hlt_sh : Real.sqrt t < Real.sinh (Real.sqrt t) := lt_sinh_of_pos hy_pos
    have hcs := Real.cosh_sq_sub_sinh_sq (Real.sqrt t)
    have hcore : 3 + (Real.sqrt t) ^ 2 <
        3 * Real.cosh (Real.sqrt t) ^ 2 - 2 * (Real.sqrt t) ^ 2 := by
      have hsq_lt : (Real.sqrt t) ^ 2 < (Real.sinh (Real.sqrt t)) ^ 2 := by nlinarith
      linarith
    have hcore_pos : 0 < 3 * Real.cosh (Real.sqrt t) ^ 2 - 2 * (Real.sqrt t) ^ 2 := by
      nlinarith [sq_nonneg (Real.sqrt t)]
    dsimp only [H'']
    positivity
  exact ⟨hH1, hH2, hH'_pos, hH''_pos⟩

private lemma bfss_scaled_g_h_derivs (β : ℝ) (hβ : 0 < β) :
    let g : ℝ → ℝ := fun u => Real.sqrt u * Real.tanh (β * Real.sqrt u / 2)
    let h : ℝ → ℝ := fun u => u ^ ((3 : ℝ) / 2) * Real.tanh (β * Real.sqrt u / 2)
    ∃ (g' g'' h' h'' : ℝ → ℝ),
      (∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt g (g' u) u ∧ HasDerivAt g' (g'' u) u ∧ 0 < g' u ∧ g'' u < 0) ∧
      (∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt h (h' u) u ∧ HasDerivAt h' (h'' u) u ∧ 0 < h' u ∧ 0 < h'' u) := by
  intro g h
  obtain ⟨hG_all, hH_all⟩ := sqrt_tanh_and_rpow32_tanh_derivs
  let G : ℝ → ℝ := fun t => Real.sqrt t * Real.tanh (Real.sqrt t)
  let G' : ℝ → ℝ := fun t =>
    Real.tanh (Real.sqrt t) / (2 * Real.sqrt t) + 1 / (2 * Real.cosh (Real.sqrt t) ^ 2)
  let G'' : ℝ → ℝ := fun t =>
    (Real.sqrt t * Real.cosh (Real.sqrt t) -
     Real.sinh (Real.sqrt t) * Real.cosh (Real.sqrt t) ^ 2 -
     2 * (Real.sqrt t) ^ 2 * Real.sinh (Real.sqrt t)) /
    (4 * (Real.sqrt t) ^ 3 * Real.cosh (Real.sqrt t) ^ 3)
  let H : ℝ → ℝ := fun t => t * Real.sqrt t * Real.tanh (Real.sqrt t)
  let H' : ℝ → ℝ := fun t =>
    (3 / 2 : ℝ) * Real.sqrt t * Real.tanh (Real.sqrt t) + t / (2 * Real.cosh (Real.sqrt t) ^ 2)
  let H'' : ℝ → ℝ := fun t =>
    (Real.sinh (Real.sqrt t) * (3 * Real.cosh (Real.sqrt t) ^ 2 - 2 * (Real.sqrt t) ^ 2) +
     5 * Real.sqrt t * Real.cosh (Real.sqrt t)) /
    (4 * Real.sqrt t * Real.cosh (Real.sqrt t) ^ 3)
  let c : ℝ := (β / 2) ^ 2
  have hc_pos : 0 < c := by dsimp only [c]; positivity
  have hsqrt_cu : ∀ u : ℝ, 0 < u → Real.sqrt (c * u) = β * Real.sqrt u / 2 := by
    intro u hu
    dsimp only [c]
    rw [Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
    ring
  have hg_scale : ∀ u : ℝ, 0 < u → g u = (2 / β) * G (c * u) := by
    intro u hu
    dsimp only [g, G]
    rw [hsqrt_cu u hu]
    field_simp [ne_of_gt hβ]
  have hh_scale : ∀ u : ℝ, 0 < u → h u = (8 / β ^ 3) * H (c * u) := by
    intro u hu
    dsimp only [h, H]
    rw [rpow_three_halves_eq_mul_sqrt hu, hsqrt_cu u hu]
    dsimp only [c]
    field_simp [ne_of_gt hβ]
    ring
  refine ⟨fun u => (β / 2) * G' (c * u), fun u => (β ^ 3 / 8) * G'' (c * u),
          fun u => (2 / β) * H' (c * u), fun u => (β / 2) * H'' (c * u), ?_, ?_⟩
  · intro u hu
    have hu_pos : 0 < u := hu
    have hcu_pos : 0 < c * u := mul_pos hc_pos hu_pos
    obtain ⟨hd1, hd2, hp1, hn2⟩ := hG_all (c * u) hcu_pos
    have hlin : HasDerivAt (fun x : ℝ => c * x) c u := by
      simpa using (hasDerivAt_id u).const_mul c
    have hg1 : HasDerivAt g ((β / 2) * G' (c * u)) u := by
      have hev : ∀ᶠ x : ℝ in nhds u, g x = (2 / β) * G (c * x) := by
        filter_upwards [eventually_gt_nhds hu_pos] with x hx
        exact hg_scale x hx
      refine (((hd1.comp u hlin).const_mul (2 / β)).congr_of_eventuallyEq hev).congr_deriv ?_
      change (2 / β) * (G' (c * u) * c) = (β / 2) * G' (c * u)
      dsimp only [c]
      field_simp [ne_of_gt hβ]
    have hg2 : HasDerivAt (fun x => (β / 2) * G' (c * x)) ((β ^ 3 / 8) * G'' (c * u)) u := by
      refine ((hd2.comp u hlin).const_mul (β / 2)).congr_deriv ?_
      change (β / 2) * (G'' (c * u) * c) = (β ^ 3 / 8) * G'' (c * u)
      dsimp only [c]
      ring
    refine ⟨hg1, hg2, mul_pos (by positivity) hp1, mul_neg_of_pos_of_neg (by positivity) hn2⟩
  · intro u hu
    have hu_pos : 0 < u := hu
    have hcu_pos : 0 < c * u := mul_pos hc_pos hu_pos
    obtain ⟨hd1, hd2, hp1, hp2⟩ := hH_all (c * u) hcu_pos
    have hlin : HasDerivAt (fun x : ℝ => c * x) c u := by
      simpa using (hasDerivAt_id u).const_mul c
    have hh1 : HasDerivAt h ((2 / β) * H' (c * u)) u := by
      have hev : ∀ᶠ x : ℝ in nhds u, h x = (8 / β ^ 3) * H (c * x) := by
        filter_upwards [eventually_gt_nhds hu_pos] with x hx
        exact hh_scale x hx
      refine (((hd1.comp u hlin).const_mul (8 / β ^ 3)).congr_of_eventuallyEq hev).congr_deriv ?_
      change (8 / β ^ 3) * (H' (c * u) * c) = (2 / β) * H' (c * u)
      dsimp only [c]
      field_simp [ne_of_gt hβ]
      ring
    have hh2 : HasDerivAt (fun x => (2 / β) * H' (c * x)) ((β / 2) * H'' (c * u)) u := by
      refine ((hd2.comp u hlin).const_mul (2 / β)).congr_deriv ?_
      change (2 / β) * (H'' (c * u) * c) = (β / 2) * H'' (c * u)
      dsimp only [c]
      field_simp [ne_of_gt hβ]
    refine ⟨hh1, hh2, mul_pos (by positivity) hp1, mul_pos (by positivity) hp2⟩

private lemma bfss_resolvent_kernel_derivs (p μ : ℝ) (hp : 0 < p) :
    ∀ u ∈ Set.Ioi (0 : ℝ),
      HasDerivAt (fun x : ℝ => (x + μ ^ 2) ^ (-p)) ((-p) * (u + μ ^ 2) ^ (-p - 1)) u ∧
      HasDerivAt (fun x : ℝ => (-p) * (x + μ ^ 2) ^ (-p - 1))
        (p * (p + 1) * (u + μ ^ 2) ^ (-p - 2)) u ∧
      (-p) * (u + μ ^ 2) ^ (-p - 1) < 0 ∧
      0 < p * (p + 1) * (u + μ ^ 2) ^ (-p - 2) := by
  intro u hu
  have hden_pos : 0 < u + μ ^ 2 := by have : 0 < u := hu; positivity
  have hden_ne : u + μ ^ 2 ≠ 0 := ne_of_gt hden_pos
  have hadd : HasDerivAt (fun x : ℝ => x + μ ^ 2) 1 u := (hasDerivAt_id u).add_const (μ ^ 2)
  have hd1 : HasDerivAt (fun x : ℝ => (x + μ ^ 2) ^ (-p)) ((-p) * (u + μ ^ 2) ^ (-p - 1)) u := by
    refine ((Real.hasDerivAt_rpow_const (p := -p) (Or.inl hden_ne)).comp u hadd).congr_deriv ?_
    ring
  have hd2 : HasDerivAt (fun x : ℝ => (-p) * (x + μ ^ 2) ^ (-p - 1))
      (p * (p + 1) * (u + μ ^ 2) ^ (-p - 2)) u := by
    refine (((Real.hasDerivAt_rpow_const (p := -p - 1) (Or.inl hden_ne)).comp u hadd).const_mul (-p)).congr_deriv ?_
    have hexp : -p - 1 - 1 = -p - 2 := by ring
    rw [hexp]; ring
  have hp1_neg : (-p) * (u + μ ^ 2) ^ (-p - 1) < 0 :=
    mul_neg_of_neg_of_pos (neg_neg_of_pos hp) (Real.rpow_pos_of_pos hden_pos _)
  have hp2_pos : 0 < p * (p + 1) * (u + μ ^ 2) ^ (-p - 2) := by
    have hrp : 0 < (u + μ ^ 2) ^ (-p - 2) := Real.rpow_pos_of_pos hden_pos _
    positivity
  exact ⟨hd1, hd2, hp1_neg, hp2_pos⟩

/-- All-order 16F BFSS Level-1 resolvent lower bound via the global dual tangent hyperplane:
    Let `β > 0` and let `ωStar > 0` solve `ωStar³ = 8 coth(β ωStar / 2)`. Define
      `g(u) = √u tanh(β √u / 2)` and `h(u) = u^{3/2} tanh(β √u / 2)`.
    1. **Hyperbolic positivity core**: `3 + x² ≤ 3 cosh² x - 2 x²` (strictly positive) for all `x > 0`.
    2. **Strict curvature dichotomy**: on `(0, ∞)`, `g` is strictly concave (`StrictConcaveOn`)
       and `h` is strictly convex (`StrictConvexOn`).
    3. **Strict convexity of all resolvent kernels**: for every real `p > 0` and every `μ ∈ ℝ`,
       `u ↦ (u + μ²)⁻ᵖ` is strictly convex (`StrictConvexOn`) on `(0, ∞)`.
    4. **Global dual tangent hyperplane certificate**: for every real `p > 0` and every `μ ∈ ℝ`,
       with `α = (ωStar² / 8) (ωStar² + μ²)⁻ᵖ > 0`, there exists `γ > 0` such that
         `F(u) = (u + μ²)⁻ᵖ - α √u tanh(β √u / 2) + γ (u^{3/2} tanh(β √u / 2) - 8)`
       vanishes at `u = ωStar²`, satisfies `0 ≤ F(u)` for ALL `u > 0`, and satisfies `0 < F(u)`
       strictly for ALL `u > 0, u ≠ ωStar²`.
    5. **Unconditional all-order resolvent lower bound**: for EVERY real `p > 0` (in particular
       every real `p ≥ 1` and natural `n ≥ 1`), EVERY `μ ∈ ℝ` (in particular every `μ > 0`), and
       EVERY finite discrete positive spectral measure satisfying the BFSS Level-1 constraints
       (`C_XX = 1 / 2`, `C_PP = 8 x₂`), both in symmetrized coordinate-measure form `(m, u)` and
       in odd-KMS probability-measure form `(w, ω)`:
         `R_p(μ) ≥ (ωStar² / 16) / (ωStar² + μ²)ᵖ`. -/
theorem bfss_16f_level1_all_order_resolvent_bound
    (β ωStar : ℝ) (hβ : 0 < β) (hωStar_pos : 0 < ωStar)
    (hωStar_eq : ωStar ^ 3 = 8 * (Real.cosh (β * ωStar / 2) / Real.sinh (β * ωStar / 2))) :
    let g : ℝ → ℝ := fun u => Real.sqrt u * Real.tanh (β * Real.sqrt u / 2)
    let h : ℝ → ℝ := fun u => u ^ ((3 : ℝ) / 2) * Real.tanh (β * Real.sqrt u / 2)
    (∀ x : ℝ, 0 < x → 3 + x ^ 2 ≤ 3 * Real.cosh x ^ 2 - 2 * x ^ 2 ∧
      0 < 3 * Real.cosh x ^ 2 - 2 * x ^ 2) ∧
    (StrictConcaveOn ℝ (Set.Ioi 0) g ∧ StrictConvexOn ℝ (Set.Ioi 0) h) ∧
    (∀ p μ : ℝ, 0 < p → StrictConvexOn ℝ (Set.Ioi 0) (fun u : ℝ => (u + μ ^ 2) ^ (-p))) ∧
    (∀ p μ : ℝ, 0 < p →
      let uStar : ℝ := ωStar ^ 2
      let α : ℝ := (uStar / 8) * (uStar + μ ^ 2) ^ (-p)
      ∃ γ : ℝ, 0 < α ∧ 0 < γ ∧
        let F : ℝ → ℝ := fun u => (u + μ ^ 2) ^ (-p) - α * g u + γ * (h u - 8)
        F uStar = 0 ∧
        (∀ u : ℝ, 0 < u → 0 ≤ F u) ∧
        (∀ u : ℝ, 0 < u → u ≠ uStar → 0 < F u)) ∧
    ((∀ {r : ℕ} (p μ : ℝ) (m u : Fin r → ℝ),
        0 < p → (∀ i, 0 ≤ m i) → (∀ i, 0 < u i) →
        (∑ i : Fin r, m i * g (u i) = 1 / 2) →
        (∑ i : Fin r, m i * (h (u i) - 8) = 0) →
        (ωStar ^ 2 / 16) * (ωStar ^ 2 + μ ^ 2) ^ (-p) ≤
          ∑ i : Fin r, m i * (u i + μ ^ 2) ^ (-p)) ∧
     (∀ {r : ℕ} (p μ : ℝ) (w ω : Fin r → ℝ),
        0 < p → (∀ i, 0 ≤ w i) → (∑ i : Fin r, w i = 1) → (∀ i, 0 < ω i) →
        (∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) →
        (ωStar ^ 2 / 16) * (ωStar ^ 2 + μ ^ 2) ^ (-p) ≤
          ∑ i : Fin r, w i * ((ω i) ^ 2 + μ ^ 2) ^ (-p) * thermalCoordWeight β (ω i)) ∧
     (∀ {r : ℕ} (n : ℕ) (μ : ℝ) (w ω : Fin r → ℝ),
        1 ≤ n → (∀ i, 0 ≤ w i) → (∑ i : Fin r, w i = 1) → (∀ i, 0 < ω i) →
        (∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) →
        (ωStar ^ 2 / 16) / (ωStar ^ 2 + μ ^ 2) ^ n ≤
          ∑ i : Fin r, w i * (thermalCoordWeight β (ω i) / ((ω i) ^ 2 + μ ^ 2) ^ n))) := by
  intro g h
  -- (1) Hyperbolic positivity core
  have hhyp : ∀ x : ℝ, 0 < x → 3 + x ^ 2 ≤ 3 * Real.cosh x ^ 2 - 2 * x ^ 2 ∧
      0 < 3 * Real.cosh x ^ 2 - 2 * x ^ 2 := by
    intro x hx
    have hlt := lt_sinh_of_pos hx
    have hcs := Real.cosh_sq_sub_sinh_sq x
    have hsq : x ^ 2 ≤ (Real.sinh x) ^ 2 := by nlinarith
    exact ⟨by linarith, by nlinarith [sq_nonneg x]⟩
  -- Scaled derivatives for g and h
  obtain ⟨g', g'', h', h'', hg_deriv, hh_deriv⟩ := bfss_scaled_g_h_derivs β hβ
  -- (2) Strict concavity of g and strict convexity of h
  have hg_sconc : StrictConcaveOn ℝ (Set.Ioi 0) g := by
    have hneg_sconv := (strictConvexOn_Ioi_of_second_deriv_pos
      (fun u => -g u) (fun u => -g' u) (fun u => -g'' u)
      (fun u hu => (hg_deriv u hu).1.neg)
      (fun u hu => (hg_deriv u hu).2.1.neg)
      (fun u hu => neg_pos.mpr (hg_deriv u hu).2.2.2)).2.1
    refine ⟨convex_Ioi 0, fun x hx y hy hxy a b ha hb hab => ?_⟩
    have h1 := hneg_sconv.2 hx hy hxy ha hb hab
    simp only [smul_eq_mul] at h1 ⊢
    linarith
  have hh_sconv : StrictConvexOn ℝ (Set.Ioi 0) h :=
    (strictConvexOn_Ioi_of_second_deriv_pos h h' h''
      (fun u hu => (hh_deriv u hu).1)
      (fun u hu => (hh_deriv u hu).2.1)
      (fun u hu => (hh_deriv u hu).2.2.2)).2.1
  -- (3) Strict convexity of u ↦ (u + μ²)^{-p} on (0, ∞)
  have hphi_sconv : ∀ p μ : ℝ, 0 < p →
      StrictConvexOn ℝ (Set.Ioi 0) (fun u : ℝ => (u + μ ^ 2) ^ (-p)) := by
    intro p μ hp
    exact (strictConvexOn_Ioi_of_second_deriv_pos
      (fun u => (u + μ ^ 2) ^ (-p))
      (fun u => (-p) * (u + μ ^ 2) ^ (-p - 1))
      (fun u => p * (p + 1) * (u + μ ^ 2) ^ (-p - 2))
      (fun u hu => (bfss_resolvent_kernel_derivs p μ hp u hu).1)
      (fun u hu => (bfss_resolvent_kernel_derivs p μ hp u hu).2.1)
      (fun u hu => (bfss_resolvent_kernel_derivs p μ hp u hu).2.2.2)).2.1
  -- (4) Global dual tangent hyperplane certificate
  have hdual : ∀ p μ : ℝ, 0 < p →
      let uStar : ℝ := ωStar ^ 2
      let α : ℝ := (uStar / 8) * (uStar + μ ^ 2) ^ (-p)
      ∃ γ : ℝ, 0 < α ∧ 0 < γ ∧
        let F : ℝ → ℝ := fun u => (u + μ ^ 2) ^ (-p) - α * g u + γ * (h u - 8)
        F uStar = 0 ∧
        (∀ u : ℝ, 0 < u → 0 ≤ F u) ∧
        (∀ u : ℝ, 0 < u → u ≠ uStar → 0 < F u) := by
    intro p μ hp uStar α
    have huStar_pos : 0 < uStar := sq_pos_of_pos hωStar_pos
    have hdenStar_pos : 0 < uStar + μ ^ 2 := by positivity
    have hα_pos : 0 < α := by
      dsimp only [α]
      have hrp : 0 < (uStar + μ ^ 2) ^ (-p) := Real.rpow_pos_of_pos hdenStar_pos _
      positivity
    have hφStar := bfss_resolvent_kernel_derivs p μ hp uStar huStar_pos
    have hgStar := hg_deriv uStar huStar_pos
    have hhStar := hh_deriv uStar huStar_pos
    let φ' : ℝ → ℝ := fun u => (-p) * (u + μ ^ 2) ^ (-p - 1)
    let γ : ℝ := (α * g' uStar - φ' uStar) / h' uStar
    have hγ_pos : 0 < γ := by
      dsimp only [γ]
      refine div_pos ?_ hhStar.2.2.1
      have h1 : 0 < α * g' uStar := mul_pos hα_pos hgStar.2.2.1
      have h2 : φ' uStar < 0 := hφStar.2.2.1
      linarith
    let F : ℝ → ℝ := fun u => (u + μ ^ 2) ^ (-p) - α * g u + γ * (h u - 8)
    let F' : ℝ → ℝ := fun u => φ' u - α * g' u + γ * h' u
    let F'' : ℝ → ℝ := fun u => p * (p + 1) * (u + μ ^ 2) ^ (-p - 2) - α * g'' u + γ * h'' u
    have hF1 : ∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt F (F' u) u := by
      intro u hu
      have d1 := (bfss_resolvent_kernel_derivs p μ hp u hu).1
      have d2 := (hg_deriv u hu).1.const_mul α
      have d3 := ((hh_deriv u hu).1.sub (hasDerivAt_const u (8 : ℝ))).const_mul γ
      refine ((d1.sub d2).add d3).congr_deriv ?_
      dsimp only [F']; ring
    have hF2 : ∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt F' (F'' u) u := by
      intro u hu
      have d1 := (bfss_resolvent_kernel_derivs p μ hp u hu).2.1
      have d2 := (hg_deriv u hu).2.1.const_mul α
      have d3 := (hh_deriv u hu).2.1.const_mul γ
      exact (d1.sub d2).add d3
    have hF''_pos : ∀ u ∈ Set.Ioi (0 : ℝ), 0 < F'' u := by
      intro u hu
      have h1 : 0 < p * (p + 1) * (u + μ ^ 2) ^ (-p - 2) := (bfss_resolvent_kernel_derivs p μ hp u hu).2.2.2
      have h2 : 0 < -(α * g'' u) := neg_pos.mpr (mul_neg_of_pos_of_neg hα_pos (hg_deriv u hu).2.2.2)
      have h3 : 0 < γ * h'' u := mul_pos hγ_pos (hh_deriv u hu).2.2.2
      dsimp only [F'']; linarith
    have hF_tan := (strictConvexOn_Ioi_of_second_deriv_pos F F' F'' hF1 hF2 hF''_pos).2.2
    -- Verify F(uStar) = 0 and F'(uStar) = 0
    have hsqrt_uStar : Real.sqrt uStar = ωStar := Real.sqrt_sq (le_of_lt hωStar_pos)
    have hshStar_pos : 0 < Real.sinh (β * ωStar / 2) := sinh_pos_of_pos (by positivity)
    have hchStar_pos : 0 < Real.cosh (β * ωStar / 2) := Real.cosh_pos _
    have hth_eq : ωStar ^ 3 * Real.tanh (β * ωStar / 2) = 8 := by
      rw [Real.tanh_eq_sinh_div_cosh, hωStar_eq]
      field_simp [ne_of_gt hshStar_pos, ne_of_gt hchStar_pos]
    have hh_uStar : h uStar = 8 := by
      dsimp only [h]
      rw [rpow_three_halves_eq_mul_sqrt huStar_pos, hsqrt_uStar]
      have hpow : uStar * ωStar = ωStar ^ 3 := by dsimp only [uStar]; ring
      rw [hpow, hth_eq]
    have hg_uStar : g uStar = 8 / uStar := by
      dsimp only [g]
      rw [hsqrt_uStar]
      have huStar_ne : uStar ≠ 0 := ne_of_gt huStar_pos
      have h1 : uStar * (ωStar * Real.tanh (β * ωStar / 2)) = 8 := by
        dsimp only [uStar]
        have : ωStar ^ 2 * (ωStar * Real.tanh (β * ωStar / 2)) =
            ωStar ^ 3 * Real.tanh (β * ωStar / 2) := by ring
        rw [this, hth_eq]
      rw [eq_div_iff huStar_ne]
      linarith
    have hF_zero : F uStar = 0 := by
      dsimp only [F, α]
      rw [hg_uStar, hh_uStar]
      field_simp [ne_of_gt huStar_pos]
      ring
    have hF'_zero : F' uStar = 0 := by
      dsimp only [F', γ]
      field_simp [ne_of_gt hhStar.2.2.1]
      ring
    have hF_gt : ∀ u : ℝ, 0 < u → u ≠ uStar → 0 < F u := by
      intro u hu hne
      have h1 := hF_tan uStar huStar_pos u hu hne
      rw [hF_zero, hF'_zero] at h1
      linarith
    have hF_nn : ∀ u : ℝ, 0 < u → 0 ≤ F u := by
      intro u hu
      by_cases hEq : u = uStar
      · rw [hEq, hF_zero]
      · exact le_of_lt (hF_gt u hu hEq)
    exact ⟨γ, hα_pos, hγ_pos, hF_zero, hF_nn, hF_gt⟩
  -- (5) Unconditional all-order resolvent lower bound
  have hbound_coord : ∀ {r : ℕ} (p μ : ℝ) (m u : Fin r → ℝ),
      0 < p → (∀ i, 0 ≤ m i) → (∀ i, 0 < u i) →
      (∑ i : Fin r, m i * g (u i) = 1 / 2) →
      (∑ i : Fin r, m i * (h (u i) - 8) = 0) →
      (ωStar ^ 2 / 16) * (ωStar ^ 2 + μ ^ 2) ^ (-p) ≤
        ∑ i : Fin r, m i * (u i + μ ^ 2) ^ (-p) := by
    intro r p μ m u hp hm hu hCCR hSD
    obtain ⟨γ, _, _, _, hF_nn, _⟩ := hdual p μ hp
    let α : ℝ := (ωStar ^ 2 / 8) * (ωStar ^ 2 + μ ^ 2) ^ (-p)
    have hsum_nn : 0 ≤ ∑ i : Fin r,
        m i * ((u i + μ ^ 2) ^ (-p) - α * g (u i) + γ * (h (u i) - 8)) :=
      Finset.sum_nonneg fun i _ => mul_nonneg (hm i) (hF_nn (u i) (hu i))
    have hexp :
        ∑ i : Fin r, m i * ((u i + μ ^ 2) ^ (-p) - α * g (u i) + γ * (h (u i) - 8)) =
        (∑ i : Fin r, m i * (u i + μ ^ 2) ^ (-p)) -
        α * (∑ i : Fin r, m i * g (u i)) +
        γ * (∑ i : Fin r, m i * (h (u i) - 8)) := by
      have hpt : ∀ i : Fin r,
          m i * ((u i + μ ^ 2) ^ (-p) - α * g (u i) + γ * (h (u i) - 8)) =
          m i * (u i + μ ^ 2) ^ (-p) - α * (m i * g (u i)) + γ * (m i * (h (u i) - 8)) := by
        intro i; ring
      simp_rw [hpt]
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    rw [hexp, hCCR, hSD] at hsum_nn
    dsimp only [α] at hsum_nn
    linarith
  have hbound_odd : ∀ {r : ℕ} (p μ : ℝ) (w ω : Fin r → ℝ),
      0 < p → (∀ i, 0 ≤ w i) → (∑ i : Fin r, w i = 1) → (∀ i, 0 < ω i) →
      (∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) →
      (ωStar ^ 2 / 16) * (ωStar ^ 2 + μ ^ 2) ^ (-p) ≤
        ∑ i : Fin r, w i * ((ω i) ^ 2 + μ ^ 2) ^ (-p) * thermalCoordWeight β (ω i) := by
    intro r p μ w ω hp hw hw1 hω hSD
    let m : Fin r → ℝ := fun i => w i * thermalCoordWeight β (ω i)
    let u : Fin r → ℝ := fun i => (ω i) ^ 2
    have hm_nn : ∀ i, 0 ≤ m i := fun i => by
      dsimp only [m, thermalCoordWeight]
      have hωi := hω i
      have hch := Real.cosh_pos (β * ω i / 2)
      have hsh := sinh_pos_of_pos (by positivity : 0 < β * ω i / 2)
      exact mul_nonneg (hw i) (by positivity)
    have hu_pos : ∀ i, 0 < u i := fun i => sq_pos_of_pos (hω i)
    have hprod_id : ∀ i, thermalCoordWeight β (ω i) * g (u i) = 1 / 2 := by
      intro i
      dsimp only [thermalCoordWeight, g, u]
      rw [Real.sqrt_sq (le_of_lt (hω i)), Real.tanh_eq_sinh_div_cosh]
      have hωi := hω i
      have hsh := sinh_pos_of_pos (by positivity : 0 < β * ω i / 2)
      have hch := Real.cosh_pos (β * ω i / 2)
      field_simp [ne_of_gt hωi, ne_of_gt hsh, ne_of_gt hch]
    have hCCR : ∑ i : Fin r, m i * g (u i) = 1 / 2 := by
      have hpt : ∀ i : Fin r, m i * g (u i) = w i * (1 / 2) := fun i => by
        dsimp only [m]; rw [mul_assoc, hprod_id i]
      simp_rw [hpt]
      rw [← Finset.sum_mul, hw1, one_mul]
    have hSD_m : ∑ i : Fin r, m i * (h (u i) - 8) = 0 := by
      have hpt : ∀ i : Fin r, m i * (h (u i) - 8) = (1 / 2) * (w i * (ω i) ^ 2) - 8 * m i := by
        intro i
        have hh_eq : h (u i) = u i * g (u i) := by
          dsimp only [h, g]
          rw [rpow_three_halves_eq_mul_sqrt (hu_pos i)]
          ring
        rw [hh_eq]
        have h1 : m i * (u i * g (u i)) = u i * (m i * g (u i)) := by ring
        have h2 : m i * g (u i) = w i * (1 / 2) := by dsimp only [m]; rw [mul_assoc, hprod_id i]
        calc
          m i * (u i * g (u i) - 8) = m i * (u i * g (u i)) - 8 * m i := by ring
          _ = u i * (m i * g (u i)) - 8 * m i := by rw [h1]
          _ = (1 / 2) * (w i * (ω i) ^ 2) - 8 * m i := by rw [h2]; dsimp only [u]; ring
      simp_rw [hpt]
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      dsimp only [m]
      linarith
    have hres := hbound_coord p μ m u hp hm_nn hu_pos hCCR hSD_m
    have hrhs : (∑ i : Fin r, m i * (u i + μ ^ 2) ^ (-p)) =
        ∑ i : Fin r, w i * ((ω i) ^ 2 + μ ^ 2) ^ (-p) * thermalCoordWeight β (ω i) :=
      Finset.sum_congr rfl fun i _ => by dsimp only [m, u]; ring
    rw [hrhs] at hres
    exact hres
  have hbound_nat : ∀ {r : ℕ} (n : ℕ) (μ : ℝ) (w ω : Fin r → ℝ),
      1 ≤ n → (∀ i, 0 ≤ w i) → (∑ i : Fin r, w i = 1) → (∀ i, 0 < ω i) →
      (∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) →
      (ωStar ^ 2 / 16) / (ωStar ^ 2 + μ ^ 2) ^ n ≤
        ∑ i : Fin r, w i * (thermalCoordWeight β (ω i) / ((ω i) ^ 2 + μ ^ 2) ^ n) := by
    intro r n μ w ω hn hw hw1 hω hSD
    have hn_pos : (0 : ℝ) < (n : ℝ) := by exact_mod_cast (show 0 < n by omega)
    have hres := hbound_odd (n : ℝ) μ w ω hn_pos hw hw1 hω hSD
    have hlhs : (ωStar ^ 2 / 16) * (ωStar ^ 2 + μ ^ 2) ^ (-(n : ℝ)) =
        (ωStar ^ 2 / 16) / (ωStar ^ 2 + μ ^ 2) ^ n := by
      have hpos : 0 ≤ ωStar ^ 2 + μ ^ 2 := add_nonneg (sq_nonneg _) (sq_nonneg _)
      rw [Real.rpow_neg hpos, Real.rpow_natCast]
      ring
    have hrhs : (∑ i : Fin r, w i * ((ω i) ^ 2 + μ ^ 2) ^ (-(n : ℝ)) * thermalCoordWeight β (ω i)) =
        ∑ i : Fin r, w i * (thermalCoordWeight β (ω i) / ((ω i) ^ 2 + μ ^ 2) ^ n) := by
      refine Finset.sum_congr rfl fun i _ => ?_
      have hpos : 0 ≤ (ω i) ^ 2 + μ ^ 2 := add_nonneg (sq_nonneg _) (sq_nonneg _)
      rw [Real.rpow_neg hpos, Real.rpow_natCast, div_eq_mul_inv]
      ring
    rw [hlhs, hrhs] at hres
    exact hres
  exact ⟨hhyp, ⟨hg_sconc, hh_sconv⟩, hphi_sconv, hdual, ⟨hbound_coord, hbound_odd, hbound_nat⟩⟩

private lemma sech_sqrt_derivs (a : ℝ) (ha : 0 < a) :
    let k : ℝ → ℝ := fun u => (Real.cosh (a * Real.sqrt u))⁻¹
    let k' : ℝ → ℝ := fun u =>
      -(a * Real.sinh (a * Real.sqrt u)) / (2 * Real.sqrt u * Real.cosh (a * Real.sqrt u) ^ 2)
    let k'' : ℝ → ℝ := fun u =>
      (a ^ 4 * (Real.cosh (a * Real.sqrt u))⁻¹) / (4 * (a * Real.sqrt u) ^ 3) *
        (Real.tanh (a * Real.sqrt u) -
         (a * Real.sqrt u) * (Real.cosh (a * Real.sqrt u))⁻¹ ^ 2 +
         (a * Real.sqrt u) * Real.tanh (a * Real.sqrt u) ^ 2)
    ∀ u ∈ Set.Ioi (0 : ℝ),
      HasDerivAt k (k' u) u ∧ HasDerivAt k' (k'' u) u ∧ k' u < 0 ∧ 0 < k'' u := by
  intro k k' k'' u hu
  have hu_pos : 0 < u := hu
  have hr_pos : 0 < Real.sqrt u := Real.sqrt_pos.mpr hu_pos
  have hz_pos : 0 < a * Real.sqrt u := mul_pos ha hr_pos
  have hsh_pos : 0 < Real.sinh (a * Real.sqrt u) := sinh_pos_of_pos hz_pos
  have hch_pos : 0 < Real.cosh (a * Real.sqrt u) := Real.cosh_pos _
  have hsqrt : HasDerivAt (fun x : ℝ => Real.sqrt x) (1 / (2 * Real.sqrt u)) u :=
    Real.hasDerivAt_sqrt (ne_of_gt hu_pos)
  have hz : HasDerivAt (fun x : ℝ => a * Real.sqrt x) (a * (1 / (2 * Real.sqrt u))) u :=
    hsqrt.const_mul a
  have hch : HasDerivAt (fun x : ℝ => Real.cosh (a * Real.sqrt x))
      (Real.sinh (a * Real.sqrt u) * (a * (1 / (2 * Real.sqrt u)))) u := by
    change HasDerivAt (Real.cosh ∘ fun x : ℝ => a * Real.sqrt x) _ u
    exact (hasDerivAt_cosh_local (a * Real.sqrt u)).comp u hz
  have hsh : HasDerivAt (fun x : ℝ => Real.sinh (a * Real.sqrt x))
      (Real.cosh (a * Real.sqrt u) * (a * (1 / (2 * Real.sqrt u)))) u := by
    change HasDerivAt (Real.sinh ∘ fun x : ℝ => a * Real.sqrt x) _ u
    exact (hasDerivAt_sinh_local (a * Real.sqrt u)).comp u hz
  have hk1 : HasDerivAt k (k' u) u := by
    refine (hch.inv (ne_of_gt hch_pos)).congr_deriv ?_
    dsimp only [k']
    field_simp [ne_of_gt hr_pos, ne_of_gt hch_pos]
  have hk2 : HasDerivAt k' (k'' u) u := by
    have hN : HasDerivAt (fun x : ℝ => -(a * Real.sinh (a * Real.sqrt x)))
        (-(a * (Real.cosh (a * Real.sqrt u) * (a * (1 / (2 * Real.sqrt u)))))) u :=
      (hsh.const_mul a).neg
    have hD1 : HasDerivAt (fun x : ℝ => 2 * Real.sqrt x) (2 * (1 / (2 * Real.sqrt u))) u :=
      hsqrt.const_mul 2
    have hD2 : HasDerivAt (fun x : ℝ => Real.cosh (a * Real.sqrt x) ^ 2)
        (2 * Real.cosh (a * Real.sqrt u) ^ 1 *
          (Real.sinh (a * Real.sqrt u) * (a * (1 / (2 * Real.sqrt u))))) u :=
      hch.pow 2
    have hD : HasDerivAt (fun x : ℝ => 2 * Real.sqrt x * Real.cosh (a * Real.sqrt x) ^ 2)
        (2 * (1 / (2 * Real.sqrt u)) * Real.cosh (a * Real.sqrt u) ^ 2 +
         2 * Real.sqrt u *
           (2 * Real.cosh (a * Real.sqrt u) ^ 1 *
             (Real.sinh (a * Real.sqrt u) * (a * (1 / (2 * Real.sqrt u)))))) u :=
      hD1.mul hD2
    have hq := hN.div hD (ne_of_gt (by positivity : 0 < 2 * Real.sqrt u * Real.cosh (a * Real.sqrt u) ^ 2))
    refine hq.congr_deriv ?_
    dsimp only [k'']
    rw [Real.tanh_eq_sinh_div_cosh]
    set r := Real.sqrt u
    set s := Real.sinh (a * r)
    set c := Real.cosh (a * r)
    have hcs : c ^ 2 - s ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq (a * r)
    field_simp [ne_of_gt ha, ne_of_gt hr_pos, ne_of_gt hch_pos]
    linear_combination -4 * a * r * hcs
  have hk'_neg : k' u < 0 := by
    dsimp only [k']
    exact div_neg_of_neg_of_pos (by nlinarith) (by positivity)
  have hk''_pos : 0 < k'' u := by
    dsimp only [k'']
    set z := a * Real.sqrt u
    set s := Real.sinh z
    set c := Real.cosh z
    have hlt_sh : z < s := lt_sinh_of_pos hz_pos
    have hcs : c ^ 2 - s ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq z
    have hc_gt1 : 1 < c := by nlinarith
    have hsc_gt_z : z < s * c := by nlinarith
    have hbr_eq :
        Real.tanh z - z * c⁻¹ ^ 2 + z * Real.tanh z ^ 2 =
        (s * c - z + z * s ^ 2) / c ^ 2 := by
      rw [Real.tanh_eq_sinh_div_cosh]
      dsimp only [s, c]
      field_simp [ne_of_gt hch_pos]
    rw [hbr_eq]
    have hnum_pos : 0 < s * c - z + z * s ^ 2 := by nlinarith [sq_pos_of_pos hsh_pos]
    positivity
  exact ⟨hk1, hk2, hk'_neg, hk''_pos⟩

/-- Strict convexity of `u ↦ (cosh(a√u))⁻¹` and all-temperature analytic BFSS Euclidean midpoint
    lower bound:
    1. **Exact 2nd derivative and strict convexity**: for every `a > 0`, `k(u) = (cosh(a√u))⁻¹`
       has `k'(u) < 0` and strictly positive 2nd derivative
         `k''(u) = (a⁴ sech z / (4 z³)) (tanh z - z sech² z + z tanh² z) > 0` (`z = a√u > 0`),
       yielding `StrictConvexOn ℝ (Set.Ioi 0) k`.
    2. **Global dual tangent hyperplane certificate (including `u = 0`)**: for any `β > 0` and
       `ωStar > 0` solving `ωStar³ = 8 coth(β ωStar / 2)`, with `uStar = ωStar²` and
       `α = (uStar / 8) (cosh(β ωStar / 2))⁻¹ > 0`, there exists `γ > 0` such that
         `F(u) = (cosh(β √u / 2))⁻¹ - α g(u) + γ (h(u) - 8)`
       satisfies `F(uStar) = 0`, `0 < F(0)`, `0 ≤ F(u)` for all `u ≥ 0`, and `0 < F(u)` strictly
       for all `u ≥ 0, u ≠ uStar`.
    3. **All-temperature BFSS Euclidean midpoint lower bound (allowing zero-mode atoms `u_i = 0`)**:
       for EVERY finite nonnegative-support measure (`∀ i, 0 ≤ u i`) satisfying the Level-1 BFSS
       sum rules `∑ w_i g(u_i) = 1 / 2` and `∑ w_i (h(u_i) - 8) = 0`,
         `G_E(β / 2) = ∑_i w_i (cosh(β √u_i / 2))⁻¹ ≥ (ωStar² / 16) (cosh(β ωStar / 2))⁻¹`,
       and equivalently in odd-KMS probability-measure form `(w, ω)`:
         `∑_i w_i / (2 ω_i sinh(β ω_i / 2)) ≥ (ωStar² / 16) (cosh(β ωStar / 2))⁻¹`. -/
theorem sech_sqrt_strict_convex_and_bfss_midpoint_bound
    (β ωStar : ℝ) (hβ : 0 < β) (hωStar_pos : 0 < ωStar)
    (hωStar_eq : ωStar ^ 3 = 8 * (Real.cosh (β * ωStar / 2) / Real.sinh (β * ωStar / 2))) :
    let g : ℝ → ℝ := fun u => Real.sqrt u * Real.tanh (β * Real.sqrt u / 2)
    let h : ℝ → ℝ := fun u => u ^ ((3 : ℝ) / 2) * Real.tanh (β * Real.sqrt u / 2)
    (∀ a : ℝ, 0 < a →
      let k : ℝ → ℝ := fun u => (Real.cosh (a * Real.sqrt u))⁻¹
      let k' : ℝ → ℝ := fun u =>
        -(a * Real.sinh (a * Real.sqrt u)) / (2 * Real.sqrt u * Real.cosh (a * Real.sqrt u) ^ 2)
      let k'' : ℝ → ℝ := fun u =>
        (a ^ 4 * (Real.cosh (a * Real.sqrt u))⁻¹) / (4 * (a * Real.sqrt u) ^ 3) *
          (Real.tanh (a * Real.sqrt u) -
           (a * Real.sqrt u) * (Real.cosh (a * Real.sqrt u))⁻¹ ^ 2 +
           (a * Real.sqrt u) * Real.tanh (a * Real.sqrt u) ^ 2)
      (∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt k (k' u) u ∧ HasDerivAt k' (k'' u) u ∧ k' u < 0 ∧ 0 < k'' u) ∧
      StrictConvexOn ℝ (Set.Ioi 0) k) ∧
    (let uStar : ℝ := ωStar ^ 2
     let α : ℝ := (uStar / 8) * (Real.cosh (β * ωStar / 2))⁻¹
     ∃ γ : ℝ, 0 < α ∧ 0 < γ ∧
       let F : ℝ → ℝ := fun u => (Real.cosh (β * Real.sqrt u / 2))⁻¹ - α * g u + γ * (h u - 8)
       F uStar = 0 ∧
       0 < F 0 ∧
       (∀ u : ℝ, 0 ≤ u → 0 ≤ F u) ∧
       (∀ u : ℝ, 0 ≤ u → u ≠ uStar → 0 < F u)) ∧
    ((∀ {r : ℕ} (w u : Fin r → ℝ),
        (∀ i, 0 ≤ w i) → (∀ i, 0 ≤ u i) →
        (∑ i : Fin r, w i * g (u i) = 1 / 2) →
        (∑ i : Fin r, w i * (h (u i) - 8) = 0) →
        (ωStar ^ 2 / 16) * (Real.cosh (β * ωStar / 2))⁻¹ ≤
          ∑ i : Fin r, w i * (Real.cosh (β * Real.sqrt (u i) / 2))⁻¹) ∧
     (∀ {r : ℕ} (w ω : Fin r → ℝ),
        (∀ i, 0 ≤ w i) → (∑ i : Fin r, w i = 1) → (∀ i, 0 < ω i) →
        (∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) →
        (ωStar ^ 2 / 16) * (Real.cosh (β * ωStar / 2))⁻¹ ≤
          ∑ i : Fin r, w i * thermalCoordWeight β (ω i) * (Real.cosh (β * ω i / 2))⁻¹ ∧
        (ωStar ^ 2 / 16) * (Real.cosh (β * ωStar / 2))⁻¹ ≤
          ∑ i : Fin r, w i / (2 * ω i * Real.sinh (β * ω i / 2)))) := by
  intro g h
  have hpart1 : ∀ a : ℝ, 0 < a →
      let k : ℝ → ℝ := fun u => (Real.cosh (a * Real.sqrt u))⁻¹
      let k' : ℝ → ℝ := fun u =>
        -(a * Real.sinh (a * Real.sqrt u)) / (2 * Real.sqrt u * Real.cosh (a * Real.sqrt u) ^ 2)
      let k'' : ℝ → ℝ := fun u =>
        (a ^ 4 * (Real.cosh (a * Real.sqrt u))⁻¹) / (4 * (a * Real.sqrt u) ^ 3) *
          (Real.tanh (a * Real.sqrt u) -
           (a * Real.sqrt u) * (Real.cosh (a * Real.sqrt u))⁻¹ ^ 2 +
           (a * Real.sqrt u) * Real.tanh (a * Real.sqrt u) ^ 2)
      (∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt k (k' u) u ∧ HasDerivAt k' (k'' u) u ∧ k' u < 0 ∧ 0 < k'' u) ∧
      StrictConvexOn ℝ (Set.Ioi 0) k := by
    intro a ha k k' k''
    have hd := sech_sqrt_derivs a ha
    refine ⟨hd, (strictConvexOn_Ioi_of_second_deriv_pos k k' k''
      (fun u hu => (hd u hu).1) (fun u hu => (hd u hu).2.1) (fun u hu => (hd u hu).2.2.2)).2.1⟩
  obtain ⟨g', g'', h', h'', hg_deriv, hh_deriv⟩ := bfss_scaled_g_h_derivs β hβ
  have hβ2 : 0 < β / 2 := by linarith
  have hk_raw := sech_sqrt_derivs (β / 2) hβ2
  have harg_eq : ∀ u : ℝ, (β / 2) * Real.sqrt u = β * Real.sqrt u / 2 := fun u => by ring
  let k : ℝ → ℝ := fun u => (Real.cosh (β * Real.sqrt u / 2))⁻¹
  let k' : ℝ → ℝ := fun u =>
    -((β / 2) * Real.sinh ((β / 2) * Real.sqrt u)) /
      (2 * Real.sqrt u * Real.cosh ((β / 2) * Real.sqrt u) ^ 2)
  let k'' : ℝ → ℝ := fun u =>
    ((β / 2) ^ 4 * (Real.cosh ((β / 2) * Real.sqrt u))⁻¹) / (4 * ((β / 2) * Real.sqrt u) ^ 3) *
      (Real.tanh ((β / 2) * Real.sqrt u) -
       ((β / 2) * Real.sqrt u) * (Real.cosh ((β / 2) * Real.sqrt u))⁻¹ ^ 2 +
       ((β / 2) * Real.sqrt u) * Real.tanh ((β / 2) * Real.sqrt u) ^ 2)
  have hk_fn : k = fun u => (Real.cosh ((β / 2) * Real.sqrt u))⁻¹ := by
    funext u; dsimp only [k]; rw [harg_eq u]
  have hk_deriv : ∀ u ∈ Set.Ioi (0 : ℝ),
      HasDerivAt k (k' u) u ∧ HasDerivAt k' (k'' u) u ∧ k' u < 0 ∧ 0 < k'' u := by
    rw [hk_fn]; exact hk_raw
  have hdual :
      let uStar : ℝ := ωStar ^ 2
      let α : ℝ := (uStar / 8) * (Real.cosh (β * ωStar / 2))⁻¹
      ∃ γ : ℝ, 0 < α ∧ 0 < γ ∧
        let F : ℝ → ℝ := fun u => (Real.cosh (β * Real.sqrt u / 2))⁻¹ - α * g u + γ * (h u - 8)
        F uStar = 0 ∧
        0 < F 0 ∧
        (∀ u : ℝ, 0 ≤ u → 0 ≤ F u) ∧
        (∀ u : ℝ, 0 ≤ u → u ≠ uStar → 0 < F u) := by
    intro uStar α
    have huStar_pos : 0 < uStar := sq_pos_of_pos hωStar_pos
    have hchStar_pos : 0 < Real.cosh (β * ωStar / 2) := Real.cosh_pos _
    have hshStar_pos : 0 < Real.sinh (β * ωStar / 2) := sinh_pos_of_pos (by positivity)
    have hα_pos : 0 < α := by dsimp only [α]; positivity
    have hkStar := hk_deriv uStar huStar_pos
    have hgStar := hg_deriv uStar huStar_pos
    have hhStar := hh_deriv uStar huStar_pos
    let γ : ℝ := (α * g' uStar - k' uStar) / h' uStar
    have hγ_pos : 0 < γ := by
      dsimp only [γ]
      refine div_pos ?_ hhStar.2.2.1
      have h1 : 0 < α * g' uStar := mul_pos hα_pos hgStar.2.2.1
      have h2 : k' uStar < 0 := hkStar.2.2.1
      linarith
    let F : ℝ → ℝ := fun u => k u - α * g u + γ * (h u - 8)
    let F' : ℝ → ℝ := fun u => k' u - α * g' u + γ * h' u
    let F'' : ℝ → ℝ := fun u => k'' u - α * g'' u + γ * h'' u
    have hF1 : ∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt F (F' u) u := by
      intro u hu
      have d1 := (hk_deriv u hu).1
      have d2 := (hg_deriv u hu).1.const_mul α
      have d3 := ((hh_deriv u hu).1.sub (hasDerivAt_const u (8 : ℝ))).const_mul γ
      refine ((d1.sub d2).add d3).congr_deriv ?_
      dsimp only [F']; ring
    have hF2 : ∀ u ∈ Set.Ioi (0 : ℝ), HasDerivAt F' (F'' u) u := by
      intro u hu
      exact ((hk_deriv u hu).2.1.sub ((hg_deriv u hu).2.1.const_mul α)).add
        ((hh_deriv u hu).2.1.const_mul γ)
    have hF''_pos : ∀ u ∈ Set.Ioi (0 : ℝ), 0 < F'' u := by
      intro u hu
      have h1 : 0 < k'' u := (hk_deriv u hu).2.2.2
      have h2 : 0 < -(α * g'' u) := neg_pos.mpr (mul_neg_of_pos_of_neg hα_pos (hg_deriv u hu).2.2.2)
      have h3 : 0 < γ * h'' u := mul_pos hγ_pos (hh_deriv u hu).2.2.2
      dsimp only [F'']; linarith
    obtain ⟨hF'_mono, _, hF_tan⟩ := strictConvexOn_Ioi_of_second_deriv_pos F F' F'' hF1 hF2 hF''_pos
    have hsqrt_uStar : Real.sqrt uStar = ωStar := Real.sqrt_sq (le_of_lt hωStar_pos)
    have hth_eq : ωStar ^ 3 * Real.tanh (β * ωStar / 2) = 8 := by
      rw [Real.tanh_eq_sinh_div_cosh, hωStar_eq]
      field_simp [ne_of_gt hshStar_pos, ne_of_gt hchStar_pos]
    have hh_uStar : h uStar = 8 := by
      dsimp only [h]
      rw [rpow_three_halves_eq_mul_sqrt huStar_pos, hsqrt_uStar]
      have hpow : uStar * ωStar = ωStar ^ 3 := by dsimp only [uStar]; ring
      rw [hpow, hth_eq]
    have hg_uStar : g uStar = 8 / uStar := by
      dsimp only [g]
      rw [hsqrt_uStar]
      have huStar_ne : uStar ≠ 0 := ne_of_gt huStar_pos
      have h1 : uStar * (ωStar * Real.tanh (β * ωStar / 2)) = 8 := by
        dsimp only [uStar]
        have : ωStar ^ 2 * (ωStar * Real.tanh (β * ωStar / 2)) =
            ωStar ^ 3 * Real.tanh (β * ωStar / 2) := by ring
        rw [this, hth_eq]
      rw [eq_div_iff huStar_ne]
      linarith
    have hF_zero : F uStar = 0 := by
      dsimp only [F, k, α]
      rw [hsqrt_uStar, hg_uStar, hh_uStar]
      field_simp [ne_of_gt huStar_pos]
      ring
    have hF'_zero : F' uStar = 0 := by
      dsimp only [F', γ]
      field_simp [ne_of_gt hhStar.2.2.1]
      ring
    have hF_gt_pos : ∀ u : ℝ, 0 < u → u ≠ uStar → 0 < F u := by
      intro u hu hne
      have h1 := hF_tan uStar huStar_pos u hu hne
      rw [hF_zero, hF'_zero] at h1
      linarith
    have hF_at_zero_pos : 0 < F 0 := by
      have hmid_pos : 0 < uStar / 2 := by linarith
      have hmid_lt : uStar / 2 < uStar := by linarith
      have hF_mid_pos : 0 < F (uStar / 2) := hF_gt_pos (uStar / 2) hmid_pos (ne_of_lt hmid_lt)
      have hF_le_on_Ioo : ∀ u : ℝ, 0 < u → u < uStar / 2 → F (uStar / 2) ≤ F u := by
        intro u hu0 hu_lt
        have hmvt := exists_hasDerivAt_eq_slope F F' hu_lt
          (fun t ht => (hF1 t (lt_of_lt_of_le hu0 ht.1)).continuousAt.continuousWithinAt)
          (fun t ht => hF1 t (lt_trans hu0 ht.1))
        rcases hmvt with ⟨c, ⟨hc_gt, hc_lt⟩, hslope⟩
        have hc_lt_star : c < uStar := lt_trans hc_lt hmid_lt
        have hF'c_neg : F' c < 0 := by
          rw [← hF'_zero]
          exact hF'_mono (lt_trans hu0 hc_gt) huStar_pos hc_lt_star
        rw [hslope] at hF'c_neg
        have hsub_neg : F (uStar / 2) - F u < 0 :=
          (div_neg_iff.mp hF'c_neg).resolve_left (fun h => by linarith) |>.1
        linarith
      have hF_cont0 : ContinuousAt F 0 := by
        dsimp only [F, k, g, h]
        have hsq : Continuous (fun u : ℝ => Real.sqrt u) := Real.continuous_sqrt
        have harg : Continuous (fun u : ℝ => β * Real.sqrt u / 2) := by fun_prop
        have hch : Continuous (fun u : ℝ => Real.cosh (β * Real.sqrt u / 2)) :=
          Real.continuous_cosh.comp harg
        have hsh : Continuous (fun u : ℝ => Real.sinh (β * Real.sqrt u / 2)) :=
          Real.continuous_sinh.comp harg
        have hth : Continuous (fun u : ℝ => Real.tanh (β * Real.sqrt u / 2)) := by
          have heq : (fun u : ℝ => Real.tanh (β * Real.sqrt u / 2)) =
              fun u => Real.sinh (β * Real.sqrt u / 2) / Real.cosh (β * Real.sqrt u / 2) := by
            funext u; exact Real.tanh_eq_sinh_div_cosh _
          rw [heq]
          exact hsh.div hch (fun u => ne_of_gt (Real.cosh_pos _))
        have hk_cont : Continuous (fun u : ℝ => (Real.cosh (β * Real.sqrt u / 2))⁻¹) :=
          hch.inv₀ (fun u => ne_of_gt (Real.cosh_pos _))
        have hrpow : Continuous (fun u : ℝ => u ^ ((3 : ℝ) / 2)) :=
          continuous_id.rpow_const (fun _ => Or.inr (by norm_num))
        exact (((hk_cont.sub (continuous_const.mul (hsq.mul hth))).add
          (continuous_const.mul ((hrpow.mul hth).sub continuous_const)))).continuousAt
      have htend : Filter.Tendsto F (nhdsWithin 0 (Set.Ioi 0)) (nhds (F 0)) :=
        hF_cont0.tendsto.mono_left nhdsWithin_le_nhds
      have hev : ∀ᶠ u in nhdsWithin (0 : ℝ) (Set.Ioi 0), F (uStar / 2) ≤ F u := by
        have hmem : Set.Ioo (0 : ℝ) (uStar / 2) ∈ nhdsWithin (0 : ℝ) (Set.Ioi 0) :=
          Ioo_mem_nhdsGT hmid_pos
        filter_upwards [hmem] with u hu
        exact hF_le_on_Ioo u hu.1 hu.2
      have hle0 : F (uStar / 2) ≤ F 0 := ge_of_tendsto htend hev
      linarith
    have hF_gt : ∀ u : ℝ, 0 ≤ u → u ≠ uStar → 0 < F u := by
      intro u hu hne
      rcases eq_or_lt_of_le hu with rfl | hpos
      · exact hF_at_zero_pos
      · exact hF_gt_pos u hpos hne
    have hF_nn : ∀ u : ℝ, 0 ≤ u → 0 ≤ F u := by
      intro u hu
      by_cases hEq : u = uStar
      · rw [hEq, hF_zero]
      · exact le_of_lt (hF_gt u hu hEq)
    exact ⟨γ, hα_pos, hγ_pos, hF_zero, hF_at_zero_pos, hF_nn, hF_gt⟩
  have hbound_coord : ∀ {r : ℕ} (w u : Fin r → ℝ),
      (∀ i, 0 ≤ w i) → (∀ i, 0 ≤ u i) →
      (∑ i : Fin r, w i * g (u i) = 1 / 2) →
      (∑ i : Fin r, w i * (h (u i) - 8) = 0) →
      (ωStar ^ 2 / 16) * (Real.cosh (β * ωStar / 2))⁻¹ ≤
        ∑ i : Fin r, w i * (Real.cosh (β * Real.sqrt (u i) / 2))⁻¹ := by
    intro r w u hw hu hCCR hSD
    obtain ⟨γ, _, _, _, _, hF_nn, _⟩ := hdual
    let α : ℝ := (ωStar ^ 2 / 8) * (Real.cosh (β * ωStar / 2))⁻¹
    have hsum_nn : 0 ≤ ∑ i : Fin r,
        w i * ((Real.cosh (β * Real.sqrt (u i) / 2))⁻¹ - α * g (u i) + γ * (h (u i) - 8)) :=
      Finset.sum_nonneg fun i _ => mul_nonneg (hw i) (hF_nn (u i) (hu i))
    have hexp :
        ∑ i : Fin r, w i * ((Real.cosh (β * Real.sqrt (u i) / 2))⁻¹ - α * g (u i) + γ * (h (u i) - 8)) =
        (∑ i : Fin r, w i * (Real.cosh (β * Real.sqrt (u i) / 2))⁻¹) -
        α * (∑ i : Fin r, w i * g (u i)) +
        γ * (∑ i : Fin r, w i * (h (u i) - 8)) := by
      have hpt : ∀ i : Fin r,
          w i * ((Real.cosh (β * Real.sqrt (u i) / 2))⁻¹ - α * g (u i) + γ * (h (u i) - 8)) =
          w i * (Real.cosh (β * Real.sqrt (u i) / 2))⁻¹ - α * (w i * g (u i)) +
          γ * (w i * (h (u i) - 8)) := by intro i; ring
      simp_rw [hpt]
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    rw [hexp, hCCR, hSD] at hsum_nn
    dsimp only [α] at hsum_nn
    linarith
  have hbound_odd : ∀ {r : ℕ} (w ω : Fin r → ℝ),
      (∀ i, 0 ≤ w i) → (∑ i : Fin r, w i = 1) → (∀ i, 0 < ω i) →
      (∑ i : Fin r, w i * (ω i) ^ 2 = 16 * ∑ i : Fin r, w i * thermalCoordWeight β (ω i)) →
      (ωStar ^ 2 / 16) * (Real.cosh (β * ωStar / 2))⁻¹ ≤
        ∑ i : Fin r, w i * thermalCoordWeight β (ω i) * (Real.cosh (β * ω i / 2))⁻¹ ∧
      (ωStar ^ 2 / 16) * (Real.cosh (β * ωStar / 2))⁻¹ ≤
        ∑ i : Fin r, w i / (2 * ω i * Real.sinh (β * ω i / 2)) := by
    intro r w ω hw hw1 hω hSD
    let m : Fin r → ℝ := fun i => w i * thermalCoordWeight β (ω i)
    let u : Fin r → ℝ := fun i => (ω i) ^ 2
    have hm_nn : ∀ i, 0 ≤ m i := fun i => by
      dsimp only [m, thermalCoordWeight]
      have hωi := hω i
      have hch := Real.cosh_pos (β * ω i / 2)
      have hsh := sinh_pos_of_pos (by positivity : 0 < β * ω i / 2)
      exact mul_nonneg (hw i) (by positivity)
    have hu_pos : ∀ i, 0 < u i := fun i => sq_pos_of_pos (hω i)
    have hprod_id : ∀ i, thermalCoordWeight β (ω i) * g (u i) = 1 / 2 := by
      intro i
      dsimp only [thermalCoordWeight, g, u]
      rw [Real.sqrt_sq (le_of_lt (hω i)), Real.tanh_eq_sinh_div_cosh]
      have hωi := hω i
      have hsh := sinh_pos_of_pos (by positivity : 0 < β * ω i / 2)
      have hch := Real.cosh_pos (β * ω i / 2)
      field_simp [ne_of_gt hωi, ne_of_gt hsh, ne_of_gt hch]
    have hCCR : ∑ i : Fin r, m i * g (u i) = 1 / 2 := by
      have hpt : ∀ i : Fin r, m i * g (u i) = w i * (1 / 2) := fun i => by
        dsimp only [m]; rw [mul_assoc, hprod_id i]
      simp_rw [hpt]
      rw [← Finset.sum_mul, hw1, one_mul]
    have hSD_m : ∑ i : Fin r, m i * (h (u i) - 8) = 0 := by
      have hpt : ∀ i : Fin r, m i * (h (u i) - 8) = (1 / 2) * (w i * (ω i) ^ 2) - 8 * m i := by
        intro i
        have hh_eq : h (u i) = u i * g (u i) := by
          dsimp only [h, g]
          rw [rpow_three_halves_eq_mul_sqrt (hu_pos i)]; ring
        rw [hh_eq]
        have h1 : m i * (u i * g (u i)) = u i * (m i * g (u i)) := by ring
        have h2 : m i * g (u i) = w i * (1 / 2) := by dsimp only [m]; rw [mul_assoc, hprod_id i]
        calc
          m i * (u i * g (u i) - 8) = m i * (u i * g (u i)) - 8 * m i := by ring
          _ = u i * (m i * g (u i)) - 8 * m i := by rw [h1]
          _ = (1 / 2) * (w i * (ω i) ^ 2) - 8 * m i := by rw [h2]; dsimp only [u]; ring
      simp_rw [hpt]
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      dsimp only [m]
      linarith
    have hres := hbound_coord m u hm_nn (fun i => le_of_lt (hu_pos i)) hCCR hSD_m
    have hsum1 :
        ∑ i : Fin r, m i * (Real.cosh (β * Real.sqrt (u i) / 2))⁻¹ =
        ∑ i : Fin r, w i * thermalCoordWeight β (ω i) * (Real.cosh (β * ω i / 2))⁻¹ :=
      Finset.sum_congr rfl fun i _ => by
        dsimp only [m, u]; rw [Real.sqrt_sq (le_of_lt (hω i))]
    have hsum2 :
        ∑ i : Fin r, w i * thermalCoordWeight β (ω i) * (Real.cosh (β * ω i / 2))⁻¹ =
        ∑ i : Fin r, w i / (2 * ω i * Real.sinh (β * ω i / 2)) := by
      refine Finset.sum_congr rfl fun i _ => ?_
      unfold thermalCoordWeight
      have hωi := hω i
      have hch := Real.cosh_pos (β * ω i / 2)
      have hsh := sinh_pos_of_pos (by positivity : 0 < β * ω i / 2)
      field_simp [ne_of_gt hωi, ne_of_gt hch, ne_of_gt hsh]
    rw [hsum1] at hres
    refine ⟨hres, ?_⟩
    rwa [hsum2] at hres
  exact ⟨hpart1, hdual, ⟨hbound_coord, hbound_odd⟩⟩

/-- Mass-deformed BFSS Level-1 outer relaxation `m⁴ x` upper bound and `m ↓ 0` limit at `β = 1`:
    This theorem formalizes the `β = 1` **outer quadratic inequality upper bound** and its
    asymptotic limit `μ⁴ sup x₂ → 11,664` (at `m = μ / 6`), whereas the matching lower feasible
    branch from the exact KMS determinant (proving the exact equality `lim_{μ ↓ 0} μ⁴ sup x₂ = 11,664`)
    is established analytically in the manuscript.
    1. **Scalar, non-commuting operator-perspective, and `2 × 2` outer matrix precursor**:
       - Scalar Gauss-Radau precursor: `1 - z ≤ -log z` for all `z > 0`.
       - Genuine **non-commuting** operator-perspective lower bound: for ANY `n : ℕ` and ANY
         (not necessarily commuting) positive-definite `A, B ∈ Mat_n(ℂ)` with invertible factor
         `S` (`Sinv * S = 1`, `Sᴴ S = A`) and `X = (Sinv)ᴴ B Sinv ≻ 0`, the spectral operator
         perspective `P_{-log}(A, B) = Sᴴ (-log X) S` obeys `P_{-log}(A, B) - (A - B) ⪰ 0`, so
         every matrix KMS certificate `C - P_{-log}(A, B) ⪰ 0` immediately forces `C - (A - B) ⪰ 0`.
       - Exact `2 × 2` mass-deformed BFSS outer-precursor equivalence: for
         `A = !![x, i/2; -i/2, p]`, `B = Aᵀ`, `C_m = !![1/2, ip; -ip, 8x + m²/2]`,
         `(C_m - (A - B)).PosSemidef ↔ (p - 1)² ≤ m² / 4 + 4 x`.
       - Mass-deformed Level-2 virial link: `(27 / 2) p - 54 c_X - 9 m² x ≥ 0 ∧ c_X ≥ 0 →
         (2 / 3) m² x ≤ p`.
    2. **Exact sharp algebraic outer upper bound for every `m > 0`**: whenever `0 < m`, `0 ≤ x`,
       `(2 / 3) m² x ≤ p`, and `(p - 1)² ≤ m² / 4 + 4 x`,
         `m⁴ x ≤ B(m) := (9 / 2) (1 + m² / 3 + √(1 + 2 m² / 3 + m⁶ / 36))`,
       along with the elementary polynomial envelope `B(m) ≤ 9 + 3 m² + (3 / 4) m³`.
    3. **Exact sharpness of the outer quadratic inequality**: for every `m > 0`, equality
       `m⁴ x = B(m)` is attained on the outer quadratic boundary at `x₀ = B(m) / m⁴ > 0`,
       `p₀ = (2 / 3) m² x₀` satisfying `(p₀ - 1)² = m² / 4 + 4 x₀`.
    4. **Exact `m ↓ 0` limit and BMN scaling (`m = μ / 6`)**:
       `Filter.Tendsto B (nhds 0) (nhds 9)`, and with `m = μ / 6` (`μ > 0`),
       `μ⁴ x ≤ 1296 B(μ / 6)` with `Filter.Tendsto (fun μ => 1296 * B (μ / 6)) (nhds 0) (nhds 11664)`. -/
theorem bfss_mass_deformed_relaxation_mu4_upper_bound :
    let B : ℝ → ℝ := fun m =>
      (9 / 2 : ℝ) * (1 + m ^ 2 / 3 + Real.sqrt (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36))
    ((∀ z : ℝ, 0 < z → 1 - z ≤ -Real.log z) ∧
     (∀ {n : ℕ} (A Bmat S Sinv : Matrix (Fin n) (Fin n) ℂ),
       Sinv * S = 1 → Sᴴ * S = A →
       ∀ (hX : (Sinvᴴ * Bmat * Sinv).PosDef),
         let U : Matrix (Fin n) (Fin n) ℂ := hX.isHermitian.eigenvectorUnitary
         let PnegLog : Matrix (Fin n) (Fin n) ℂ :=
           Sᴴ * (U * Matrix.diagonal (fun i => ((-Real.log (hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) * Uᴴ) * S
         (PnegLog - (A - Bmat)).PosSemidef ∧
         ∀ C : Matrix (Fin n) (Fin n) ℂ, (C - PnegLog).PosSemidef → (C - (A - Bmat)).PosSemidef) ∧
     (∀ m x p : ℝ,
       let A : Matrix (Fin 2) (Fin 2) ℂ := !![(x : ℂ), Complex.I / 2; -(Complex.I / 2), (p : ℂ)]
       let Bmat : Matrix (Fin 2) (Fin 2) ℂ := !![(x : ℂ), -(Complex.I / 2); Complex.I / 2, (p : ℂ)]
       let Cm : Matrix (Fin 2) (Fin 2) ℂ :=
         !![((1 / 2 : ℝ) : ℂ), Complex.I * (p : ℂ);
            -(Complex.I * (p : ℂ)), ((8 * x + m ^ 2 / 2 : ℝ) : ℂ)]
       (Cm - (A - Bmat)).PosSemidef ↔ (p - 1) ^ 2 ≤ m ^ 2 / 4 + 4 * x) ∧
     (∀ m x p cX : ℝ, 0 ≤ cX → 0 ≤ (27 / 2 : ℝ) * p - 54 * cX - 9 * m ^ 2 * x →
       (2 / 3 : ℝ) * m ^ 2 * x ≤ p)) ∧
    (∀ m x p : ℝ, 0 < m → 0 ≤ x →
      (2 / 3 : ℝ) * m ^ 2 * x ≤ p →
      (p - 1) ^ 2 ≤ m ^ 2 / 4 + 4 * x →
      m ^ 4 * x ≤ B m ∧ m ^ 4 * x ≤ 9 + 3 * m ^ 2 + (3 / 4 : ℝ) * m ^ 3) ∧
    (∀ m : ℝ, 0 < m →
      let x0 : ℝ := B m / m ^ 4
      let p0 : ℝ := (2 / 3 : ℝ) * m ^ 2 * x0
      0 < x0 ∧ (p0 - 1) ^ 2 = m ^ 2 / 4 + 4 * x0 ∧ m ^ 4 * x0 = B m) ∧
    (Filter.Tendsto B (nhds 0) (nhds 9) ∧
     (∀ μ x p : ℝ, 0 < μ → 0 ≤ x →
       (2 / 3 : ℝ) * (μ / 6) ^ 2 * x ≤ p →
       (p - 1) ^ 2 ≤ (μ / 6) ^ 2 / 4 + 4 * x →
       μ ^ 4 * x ≤ 1296 * B (μ / 6)) ∧
     Filter.Tendsto (fun μ : ℝ => 1296 * B (μ / 6)) (nhds 0) (nhds 11664)) := by
  intro B
  have hrad_pos : ∀ m : ℝ, 0 < 1 + 2 * m ^ 2 / 3 + m ^ 6 / 36 := fun m => by positivity
  have hB_env : ∀ m : ℝ, 0 < m → B m ≤ 9 + 3 * m ^ 2 + (3 / 4 : ℝ) * m ^ 3 := by
    intro m hm
    dsimp only [B]
    have hsq_le : 1 + 2 * m ^ 2 / 3 + m ^ 6 / 36 ≤ (1 + m ^ 2 / 3 + m ^ 3 / 6) ^ 2 := by
      have hdiff :
          (1 + m ^ 2 / 3 + m ^ 3 / 6) ^ 2 - (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36) =
          m ^ 3 / 3 + m ^ 4 / 9 + m ^ 5 / 9 := by ring
      have hnn : 0 ≤ m ^ 3 / 3 + m ^ 4 / 9 + m ^ 5 / 9 := by positivity
      linarith
    have hsqrt_le : Real.sqrt (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36) ≤ 1 + m ^ 2 / 3 + m ^ 3 / 6 := by
      have h1 := Real.sqrt_le_sqrt hsq_le
      rwa [Real.sqrt_sq (by positivity : 0 ≤ 1 + m ^ 2 / 3 + m ^ 3 / 6)] at h1
    linarith
  have hbound : ∀ m x p : ℝ, 0 < m → 0 ≤ x →
      (2 / 3 : ℝ) * m ^ 2 * x ≤ p → (p - 1) ^ 2 ≤ m ^ 2 / 4 + 4 * x →
      m ^ 4 * x ≤ B m ∧ m ^ 4 * x ≤ 9 + 3 * m ^ 2 + (3 / 4 : ℝ) * m ^ 3 := by
    intro m x p hm hx hp hquad
    have hBm : m ^ 4 * x ≤ B m := by
      by_cases hsmall : (2 / 3 : ℝ) * m ^ 2 * x ≤ 1
      · have h1 : m ^ 4 * x ≤ (3 / 2 : ℝ) * m ^ 2 := by nlinarith [sq_pos_of_pos hm]
        have hsqrt_nn : 0 ≤ Real.sqrt (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36) := Real.sqrt_nonneg _
        dsimp only [B]
        linarith
      · push Not at hsmall
        have hsq_p : ((2 / 3 : ℝ) * m ^ 2 * x - 1) ^ 2 ≤ (p - 1) ^ 2 :=
          pow_le_pow_left₀ (by linarith) (by linarith) 2
        have hineq : ((2 / 3 : ℝ) * m ^ 2 * x - 1) ^ 2 ≤ m ^ 2 / 4 + 4 * x := le_trans hsq_p hquad
        set Y := m ^ 4 * x
        have hquadY : 4 * Y ^ 2 - 12 * (3 + m ^ 2) * Y + m ^ 4 * (9 - 9 * m ^ 2 / 4) ≤ 0 := by
          have hid :
              4 * Y ^ 2 - 12 * (3 + m ^ 2) * Y + m ^ 4 * (9 - 9 * m ^ 2 / 4) =
              9 * m ^ 4 * (((2 / 3 : ℝ) * m ^ 2 * x - 1) ^ 2 - (m ^ 2 / 4 + 4 * x)) := by
            dsimp only [Y]; ring
          rw [hid]
          have hm4 : 0 < 9 * m ^ 4 := by positivity
          nlinarith
        set S := Real.sqrt (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36)
        have hS_pos : 0 < S := Real.sqrt_pos.mpr (hrad_pos m)
        have hS_sq : S ^ 2 = 1 + 2 * m ^ 2 / 3 + m ^ 6 / 36 :=
          Real.sq_sqrt (le_of_lt (hrad_pos m))
        have hcomp : (2 * Y - (9 + 3 * m ^ 2)) ^ 2 ≤ (9 * S) ^ 2 := by
          have hid :
              (9 * S) ^ 2 - (2 * Y - (9 + 3 * m ^ 2)) ^ 2 =
              -(4 * Y ^ 2 - 12 * (3 + m ^ 2) * Y + m ^ 4 * (9 - 9 * m ^ 2 / 4)) +
              81 * (S ^ 2 - (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36)) := by ring
          rw [hS_sq, sub_self, mul_zero, add_zero] at hid
          linarith
        have hlin : 2 * Y - (9 + 3 * m ^ 2) ≤ 9 * S := by nlinarith
        dsimp only [B]
        linarith
    exact ⟨hBm, le_trans hBm (hB_env m hm)⟩
  have hlimB : Filter.Tendsto B (nhds 0) (nhds 9) := by
    have hcont : Continuous B := by
      dsimp only [B]
      fun_prop
    have h0 : B 0 = 9 := by
      dsimp only [B]
      norm_num
    simpa [h0] using (hcont.continuousAt (x := (0 : ℝ))).tendsto
  refine ⟨⟨fun z hz => (right_gauss_radau_low_order_instances z hz).1, ?_, ?_, ?_⟩, hbound, ?_, ?_⟩
  · -- Non-commuting operator perspective lower bound P_{-log}(A, B) ⪰ A - B
    intro n A Bmat S Sinv hSinvS hSA hX U PnegLog
    have hUUH : U * Uᴴ = 1 := by
      have hmem := (hX.isHermitian.eigenvectorUnitary).2.2
      simpa [U, Matrix.star_eq_conjTranspose] using hmem
    have hX_spec : Sinvᴴ * Bmat * Sinv =
        U * Matrix.diagonal (fun i => (hX.isHermitian.eigenvalues i : ℂ)) * Uᴴ := by
      have hs := hX.isHermitian.spectral_theorem
      simpa [U, Unitary.conjStarAlgAut_apply, Function.comp_def, Matrix.star_eq_conjTranspose] using hs
    have hB_eq : Bmat = Sᴴ * (Sinvᴴ * Bmat * Sinv) * S := by
      have hSinvSH : Sᴴ * Sinvᴴ = 1 := by
        rw [← Matrix.conjTranspose_mul, hSinvS, Matrix.conjTranspose_one]
      calc
        Bmat = 1 * Bmat * 1 := by rw [Matrix.one_mul, Matrix.mul_one]
        _ = (Sᴴ * Sinvᴴ) * Bmat * (Sinv * S) := by rw [hSinvSH, hSinvS]
        _ = Sᴴ * (Sinvᴴ * Bmat * Sinv) * S := by simp only [Matrix.mul_assoc]
    have hAB_eq : A - Bmat =
        Sᴴ * (U * Matrix.diagonal (fun i => ((1 - hX.isHermitian.eigenvalues i : ℝ) : ℂ)) * Uᴴ) * S := by
      have h1X : (1 : Matrix (Fin n) (Fin n) ℂ) - Sinvᴴ * Bmat * Sinv =
          U * Matrix.diagonal (fun i => ((1 - hX.isHermitian.eigenvalues i : ℝ) : ℂ)) * Uᴴ := by
        have h1U : (1 : Matrix (Fin n) (Fin n) ℂ) = U * (1 : Matrix (Fin n) (Fin n) ℂ) * Uᴴ := by
          rw [Matrix.mul_one, hUUH]
        conv_lhs => rw [h1U, hX_spec]
        rw [← Matrix.sub_mul, ← Matrix.mul_sub]
        congr 2
        ext i j
        by_cases hij : i = j
        · subst hij; simp
        · simp [Matrix.one_apply_ne hij, Matrix.diagonal_apply_ne _ hij]
      calc
        A - Bmat = Sᴴ * (1 : Matrix (Fin n) (Fin n) ℂ) * S - Sᴴ * (Sinvᴴ * Bmat * Sinv) * S := by
              rw [Matrix.mul_one, hSA, ← hB_eq]
        _ = Sᴴ * ((1 : Matrix (Fin n) (Fin n) ℂ) - Sinvᴴ * Bmat * Sinv) * S := by
              rw [Matrix.mul_sub, Matrix.sub_mul]
        _ = Sᴴ * (U * Matrix.diagonal (fun i => ((1 - hX.isHermitian.eigenvalues i : ℝ) : ℂ)) * Uᴴ) * S := by
              rw [h1X]
    have hdiff_eq : PnegLog - (A - Bmat) =
        (Uᴴ * S)ᴴ *
          Matrix.diagonal (fun i =>
            ((-Real.log (hX.isHermitian.eigenvalues i) - (1 - hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) *
          (Uᴴ * S) := by
      dsimp only [PnegLog]
      rw [hAB_eq]
      have hsubD :
          Matrix.diagonal (fun i => ((-Real.log (hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) -
          Matrix.diagonal (fun i => ((1 - hX.isHermitian.eigenvalues i : ℝ) : ℂ)) =
          Matrix.diagonal (fun i =>
            ((-Real.log (hX.isHermitian.eigenvalues i) - (1 - hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) := by
        ext i j
        by_cases hij : i = j
        · subst hij; simp
        · simp [Matrix.diagonal_apply_ne _ hij]
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
      calc
        Sᴴ * (U * Matrix.diagonal (fun i => ((-Real.log (hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) * Uᴴ) * S -
            Sᴴ * (U * Matrix.diagonal (fun i => ((1 - hX.isHermitian.eigenvalues i : ℝ) : ℂ)) * Uᴴ) * S
            = Sᴴ * (U * (Matrix.diagonal (fun i => ((-Real.log (hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) -
                Matrix.diagonal (fun i => ((1 - hX.isHermitian.eigenvalues i : ℝ) : ℂ))) * Uᴴ) * S := by
                simp only [Matrix.mul_sub, Matrix.sub_mul]
        _ = Sᴴ * U * Matrix.diagonal (fun i =>
              ((-Real.log (hX.isHermitian.eigenvalues i) - (1 - hX.isHermitian.eigenvalues i) : ℝ) : ℂ)) *
              (Uᴴ * S) := by
              rw [hsubD]; simp only [Matrix.mul_assoc]
    have hD_psd : (Matrix.diagonal (fun i =>
        ((-Real.log (hX.isHermitian.eigenvalues i) - (1 - hX.isHermitian.eigenvalues i) : ℝ) : ℂ))).PosSemidef := by
      rw [Matrix.posSemidef_diagonal_iff]
      intro i
      have heig_pos : 0 < hX.isHermitian.eigenvalues i := hX.eigenvalues_pos i
      have hge := sub_nonneg.mpr (right_gauss_radau_low_order_instances _ heig_pos).1
      exact Complex.le_def.mpr ⟨by simp [hge], by simp⟩
    have hP_ge : (PnegLog - (A - Bmat)).PosSemidef := by
      rw [hdiff_eq]
      exact hD_psd.conjTranspose_mul_mul_same (Uᴴ * S)
    refine ⟨hP_ge, fun C hC => ?_⟩
    have hsum : C - (A - Bmat) = (C - PnegLog) + (PnegLog - (A - Bmat)) := by abel
    rw [hsum]
    exact hC.add hP_ge
  · intro m x p A Bmat Cm
    set c22 : ℝ := 8 * x + m ^ 2 / 2
    set M : Matrix (Fin 2) (Fin 2) ℂ := Cm - (A - Bmat)
    have hM_explicit :
        M = !![((1 / 2 : ℝ) : ℂ), Complex.I * ((p - 1 : ℝ) : ℂ);
               -(Complex.I * ((p - 1 : ℝ) : ℂ)), (c22 : ℂ)] := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [M, Cm, A, Bmat, c22] <;> ring
    have hHerm : M.IsHermitian := by
      rw [hM_explicit]
      ext i j; fin_cases i <;> fin_cases j <;> simp
    have hre_id : ∀ v : Fin 2 → ℂ,
        (star v ⬝ᵥ M *ᵥ v).re =
        (1 / 2 : ℝ) * (((v 0).re - 2 * (p - 1) * (v 1).im) ^ 2 +
                       ((v 0).im + 2 * (p - 1) * (v 1).re) ^ 2) +
        2 * (m ^ 2 / 4 + 4 * x - (p - 1) ^ 2) * ((v 1).re ^ 2 + (v 1).im ^ 2) := by
      intro v
      rw [hM_explicit]
      simp [dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      dsimp only [c22]
      ring
    have him_zero : ∀ v : Fin 2 → ℂ, (star v ⬝ᵥ M *ᵥ v).im = 0 := by
      intro v
      rw [hM_explicit]
      simp [dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      ring
    constructor
    · intro hpsd
      let v : Fin 2 → ℂ := ![-(((2 * (p - 1) : ℝ) : ℂ) * Complex.I), 1]
      have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hpsd).2 v
      have hre_nn : 0 ≤ (star v ⬝ᵥ M *ᵥ v).re := (Complex.le_def.mp hnn).1
      have hq := hre_id v
      have hv0_re : (v 0).re = 0 := by
        simp only [v, Matrix.cons_val_zero, Complex.neg_re, Complex.mul_re, Complex.ofReal_re,
                   Complex.ofReal_im, Complex.I_re, Complex.I_im]
        ring
      have hv0_im : (v 0).im = -(2 * (p - 1)) := by
        simp only [v, Matrix.cons_val_zero, Complex.neg_im, Complex.mul_im, Complex.ofReal_re,
                   Complex.ofReal_im, Complex.I_re, Complex.I_im]
        ring
      have hv1_re : (v 1).re = 1 := by simp [v]
      have hv1_im : (v 1).im = 0 := by simp [v]
      rw [hv0_re, hv0_im, hv1_re, hv1_im] at hq
      linarith
    · intro hle
      refine Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHerm, fun v => ?_⟩
      refine Complex.le_def.mpr ⟨?_, ?_⟩
      · simp only [Complex.zero_re]
        rw [hre_id v]
        have h1 : 0 ≤ ((v 0).re - 2 * (p - 1) * (v 1).im) ^ 2 := sq_nonneg _
        have h2 : 0 ≤ ((v 0).im + 2 * (p - 1) * (v 1).re) ^ 2 := sq_nonneg _
        have h3 : 0 ≤ (m ^ 2 / 4 + 4 * x - (p - 1) ^ 2) * ((v 1).re ^ 2 + (v 1).im ^ 2) :=
          mul_nonneg (by linarith) (add_nonneg (sq_nonneg _) (sq_nonneg _))
        linarith
      · rw [Complex.zero_im, him_zero v]
  · intro m x p cX hcX hH
    linarith
  · intro m hm x0 p0
    have hm_ne : m ≠ 0 := ne_of_gt hm
    have hB_pos : 0 < B m := by
      dsimp only [B]
      have hS := Real.sqrt_pos.mpr (hrad_pos m)
      positivity
    have hx0_pos : 0 < x0 := div_pos hB_pos (by positivity)
    have hY : m ^ 4 * x0 = B m := by dsimp only [x0]; field_simp [hm_ne]
    refine ⟨hx0_pos, ?_, hY⟩
    set S := Real.sqrt (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36)
    have hS_sq : S ^ 2 = 1 + 2 * m ^ 2 / 3 + m ^ 6 / 36 :=
      Real.sq_sqrt (le_of_lt (hrad_pos m))
    have hroot :
        4 * (B m) ^ 2 - 12 * (3 + m ^ 2) * B m + m ^ 4 * (9 - 9 * m ^ 2 / 4) = 0 := by
      dsimp only [B]
      have hid :
          4 * ((9 / 2 : ℝ) * (1 + m ^ 2 / 3 + S)) ^ 2 -
            12 * (3 + m ^ 2) * ((9 / 2 : ℝ) * (1 + m ^ 2 / 3 + S)) +
            m ^ 4 * (9 - 9 * m ^ 2 / 4) =
          81 * (S ^ 2 - (1 + 2 * m ^ 2 / 3 + m ^ 6 / 36)) := by ring
      rw [hid, hS_sq, sub_self, mul_zero]
    have hB_eq : B m = (9 / 2 : ℝ) * (1 + m ^ 2 / 3 + S) := rfl
    dsimp only [p0, x0]
    rw [hB_eq]
    field_simp [hm_ne]
    ring_nf
    rw [hS_sq]
    ring
  · refine ⟨hlimB, ?_, ?_⟩
    · intro μ x p hμ hx hp hq
      have hm_pos : 0 < μ / 6 := by linarith
      have h1 := (hbound (μ / 6) x p hm_pos hx hp hq).1
      have hscale : μ ^ 4 * x = 1296 * ((μ / 6) ^ 4 * x) := by ring
      rw [hscale]
      linarith
    · have hcont : Continuous (fun μ : ℝ => 1296 * B (μ / 6)) := by
        dsimp only [B]
        fun_prop
      have h0 : 1296 * B 0 = 11664 := by
        dsimp only [B]
        norm_num
      simpa [h0] using (hcont.continuousAt (x := (0 : ℝ))).tendsto

private lemma sinh_le_five_halves_mul_of_le_one {y : ℝ} (hy0 : 0 < y) (hy1 : y ≤ 1) :
    Real.sinh y ≤ (5 / 2 : ℝ) * y := by
  have hmvt := exists_hasDerivAt_eq_slope Real.sinh Real.cosh hy0
    (fun t _ => (hasDerivAt_sinh_local t).continuousAt.continuousWithinAt)
    (fun t _ => hasDerivAt_sinh_local t)
  rcases hmvt with ⟨c, ⟨hc0, hcy⟩, hslope⟩
  have hexp_half_le2 : Real.exp (1 / 2 : ℝ) ≤ 2 := by
    have h1 : (1 / 2 : ℝ) ≤ Real.exp (-(1 / 2 : ℝ)) := by
      linarith [Real.add_one_le_exp (-(1 / 2 : ℝ))]
    rw [Real.exp_neg] at h1
    have hpos : 0 < Real.exp (1 / 2 : ℝ) := Real.exp_pos _
    have hmul := mul_le_mul_of_nonneg_right h1 (le_of_lt hpos)
    rw [inv_mul_cancel₀ (ne_of_gt hpos)] at hmul
    linarith
  have hexp1_le4 : Real.exp 1 ≤ 4 := by
    have hsq : Real.exp 1 = Real.exp (1 / 2 : ℝ) * Real.exp (1 / 2 : ℝ) := by
      rw [← Real.exp_add]; congr 1; norm_num
    rw [hsq]
    nlinarith [Real.exp_pos (1 / 2 : ℝ)]
  have hcosh_le : Real.cosh c ≤ 5 / 2 := by
    rw [Real.cosh_eq]
    have hexp1 : Real.exp c ≤ Real.exp 1 := Real.exp_le_exp.mpr (by linarith)
    have hexp_neg : Real.exp (-c) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
    linarith
  rw [Real.sinh_zero, sub_zero, sub_zero] at hslope
  have hdiv : Real.sinh y / y ≤ 5 / 2 := hslope ▸ hcosh_le
  exact (div_le_iff₀ hy0).mp hdiv

private lemma y_cosh_sub_sinh_lt_cube {y : ℝ} (hy0 : 0 < y) (hy1 : y ≤ 1) :
    y * Real.cosh y - Real.sinh y < y ^ 3 := by
  let φ : ℝ → ℝ := fun t => t ^ 3 - (t * Real.cosh t - Real.sinh t)
  have hderiv : ∀ t : ℝ, HasDerivAt φ (3 * t ^ 2 - t * Real.sinh t) t := by
    intro t
    have h1 : HasDerivAt (fun u : ℝ => u ^ 3) (3 * t ^ 2) t := by
      simpa using (hasDerivAt_pow 3 t)
    have h2 : HasDerivAt (fun u : ℝ => u * Real.cosh u) (1 * Real.cosh t + t * Real.sinh t) t :=
      (hasDerivAt_id t).mul (hasDerivAt_cosh_local t)
    refine (h1.sub (h2.sub (hasDerivAt_sinh_local t))).congr_deriv ?_
    ring
  have hmvt := exists_hasDerivAt_eq_slope φ (fun t => 3 * t ^ 2 - t * Real.sinh t) hy0
    (fun t _ => (hderiv t).continuousAt.continuousWithinAt)
    (fun t _ => hderiv t)
  rcases hmvt with ⟨c, ⟨hc0, hcy⟩, hslope⟩
  have hsh_le : Real.sinh c ≤ (5 / 2 : ℝ) * c := sinh_le_five_halves_mul_of_le_one hc0 (by linarith)
  have hder_pos : 0 < 3 * c ^ 2 - c * Real.sinh c := by nlinarith
  have hφ0 : φ 0 = 0 := by dsimp only [φ]; simp
  rw [hφ0, sub_zero, sub_zero] at hslope
  have hφy_pos : 0 < φ y := (div_pos_iff_of_pos_right hy0).mp (hslope ▸ hder_pos)
  dsimp only [φ] at hφy_pos
  linarith

/-- Constructive two-atom sharpness of `inf p₂ = T = 1 / β` under the exact 16F BFSS Level-1
    sum rule `C_PP = 8 x₂` (`s₁ d(a) + s₂ d(b) = 0`):
    For EVERY `β > 0` (`T = β⁻¹`) and EVERY `ε > 0`, there exist explicit frequencies `0 < a < b`
    and strictly positive probability weights `s₁, s₂ > 0` (`s₁ + s₂ = 1`) satisfying the exact
    BFSS double-commutator sum rule `s₁ d(a) + s₂ d(b) = 0` (equivalently
    `s₁ a² + s₂ b² = 16 (s₁ q(a) + s₂ q(b))`, where `q(w) = thermalCoordWeight β w` and
    `d(w) = w² - 16 q(w)`) such that
      `T < s₁ a² q(a) + s₂ b² q(b) < T + ε`. -/
theorem bfss_two_atom_sum_rule_inf_p2 (β ε : ℝ) (hβ : 0 < β) (hε : 0 < ε) :
    let T : ℝ := β⁻¹
    let q : ℝ → ℝ := fun w => thermalCoordWeight β w
    let d : ℝ → ℝ := fun w => w ^ 2 - 16 * q w
    ∃ (a b s1 s2 : ℝ),
      0 < a ∧ a < b ∧ 0 < s1 ∧ 0 < s2 ∧ s1 + s2 = 1 ∧
      s1 * d a + s2 * d b = 0 ∧
      s1 * a ^ 2 + s2 * b ^ 2 = 16 * (s1 * q a + s2 * q b) ∧
      T < s1 * (a ^ 2 * q a) + s2 * (b ^ 2 * q b) ∧
      s1 * (a ^ 2 * q a) + s2 * (b ^ 2 * q b) < T + ε := by
  intro T q d
  have hT_pos : 0 < T := inv_pos.mpr hβ
  have hmom_eq : ∀ w : ℝ, 0 < w → w ^ 2 * q w = thermalMomWeight β w := by
    intro w hw
    dsimp only [q, thermalCoordWeight, thermalMomWeight]
    have hsh : Real.sinh (β * w / 2) ≠ 0 := ne_of_gt (sinh_pos_of_pos (by positivity))
    field_simp [ne_of_gt hw, hsh]
  have hmom_gt_T : ∀ w : ℝ, 0 < w → T < thermalMomWeight β w := by
    intro w hw
    unfold thermalMomWeight
    dsimp only [T]
    have hy : 0 < β * w / 2 := by positivity
    have hsh : 0 < Real.sinh (β * w / 2) := sinh_pos_of_pos hy
    have hgt := y_cosh_gt_sinh hy
    rw [inv_eq_one_div, div_lt_div_iff₀ hβ (by positivity)]
    linarith
  -- Step 1: Choose small atom a > 0
  let a : ℝ := min (min 1 (Real.sqrt T)) (min (2 / β) (Real.sqrt (ε / β)))
  have ha_pos : 0 < a := by
    dsimp only [a]
    refine lt_min (lt_min one_pos (Real.sqrt_pos.mpr hT_pos))
      (lt_min (div_pos (by norm_num) hβ) (Real.sqrt_pos.mpr (div_pos hε hβ)))
  have ha_le1 : a ≤ 1 := le_trans (min_le_left _ _) (min_le_left _ _)
  have ha_le_sqrtT : a ≤ Real.sqrt T := le_trans (min_le_left _ _) (min_le_right _ _)
  have ha_le_2β : a ≤ 2 / β := le_trans (min_le_right _ _) (min_le_left _ _)
  have ha_le_sqrtε : a ≤ Real.sqrt (ε / β) := le_trans (min_le_right _ _) (min_le_right _ _)
  have hda_neg : d a < 0 := by
    have ha2_le1 : a ^ 2 ≤ 1 := by nlinarith
    have ha2_leT : a ^ 2 ≤ T := by
      have hsq : a ^ 2 ≤ (Real.sqrt T) ^ 2 := pow_le_pow_left₀ (le_of_lt ha_pos) ha_le_sqrtT 2
      rwa [Real.sq_sqrt (le_of_lt hT_pos)] at hsq
    have ha4_lt : a ^ 4 < 16 * T := by nlinarith
    have hma_gt : T < a ^ 2 * q a := by rw [hmom_eq a ha_pos]; exact hmom_gt_T a ha_pos
    have h16qa : a ^ 2 < 16 * q a := by
      have h1 : a ^ 4 < 16 * (a ^ 2 * q a) := by linarith
      have ha2_pos : 0 < a ^ 2 := sq_pos_of_pos ha_pos
      nlinarith
    dsimp only [d]; linarith
  have hma_lt : a ^ 2 * q a < T + ε / 2 := by
    rw [hmom_eq a ha_pos]
    set ya := β * a / 2
    have hya_pos : 0 < ya := by dsimp only [ya]; positivity
    have hya_le1 : ya ≤ 1 := by
      dsimp only [ya]
      have h1 := (le_div_iff₀' hβ).mp ha_le_2β
      linarith
    have hsh_pos : 0 < Real.sinh ya := sinh_pos_of_pos hya_pos
    have hlt_sh : ya < Real.sinh ya := lt_sinh_of_pos hya_pos
    have hsub_pos : 0 < ya * Real.cosh ya - Real.sinh ya := sub_pos.mpr (y_cosh_gt_sinh hya_pos)
    have hsub_lt : ya * Real.cosh ya - Real.sinh ya < ya ^ 3 := y_cosh_sub_sinh_lt_cube hya_pos hya_le1
    have hratio_lt : (ya * Real.cosh ya - Real.sinh ya) / Real.sinh ya < ya ^ 2 := by
      have h1 : (ya * Real.cosh ya - Real.sinh ya) / Real.sinh ya <
          (ya * Real.cosh ya - Real.sinh ya) / ya :=
        div_lt_div_of_pos_left hsub_pos hya_pos hlt_sh
      have h2 : (ya * Real.cosh ya - Real.sinh ya) / ya < ya ^ 3 / ya :=
        div_lt_div_of_pos_right hsub_lt hya_pos
      have h3 : ya ^ 3 / ya = ya ^ 2 := by field_simp [ne_of_gt hya_pos]
      linarith
    have hmom_diff : thermalMomWeight β a - T = T * ((ya * Real.cosh ya - Real.sinh ya) / Real.sinh ya) := by
      unfold thermalMomWeight
      set sa := Real.sinh (β * a / 2)
      set ca := Real.cosh (β * a / 2)
      have hsa_ne : sa ≠ 0 := ne_of_gt hsh_pos
      change a * ca / (2 * sa) - β⁻¹ = β⁻¹ * ((β * a / 2 * ca - sa) / sa)
      field_simp [ne_of_gt hβ, hsa_ne]
    have hTya2 : T * ya ^ 2 = β * a ^ 2 / 4 := by
      dsimp only [T, ya]
      field_simp [ne_of_gt hβ]
      ring
    have ha2_le_εβ : a ^ 2 ≤ ε / β := by
      have hsq : a ^ 2 ≤ (Real.sqrt (ε / β)) ^ 2 := pow_le_pow_left₀ (le_of_lt ha_pos) ha_le_sqrtε 2
      rwa [Real.sq_sqrt (le_of_lt (div_pos hε hβ))] at hsq
    have hβa2_le : β * a ^ 2 ≤ ε := (le_div_iff₀' hβ).mp ha2_le_εβ
    have hstep := mul_lt_mul_of_pos_left hratio_lt hT_pos
    linarith
  -- Step 2: Choose large atom b > a
  let b : ℝ := max (max (a + 1) 4) (max (4 / β) (4 * (-d a) / ε + 1))
  have hb_gt_a : a < b := by
    have : a + 1 ≤ b := le_trans (le_max_left _ _) (le_max_left _ _)
    linarith
  have hb_pos : 0 < b := lt_trans ha_pos hb_gt_a
  have hb_ge4 : 4 ≤ b := le_trans (le_max_right _ _) (le_max_left _ _)
  have hb_ge4β : 4 / β ≤ b := le_trans (le_max_left _ _) (le_max_right _ _)
  have hb_gt_tail : 4 * (-d a) / ε < b := by
    have : 4 * (-d a) / ε + 1 ≤ b := le_trans (le_max_right _ _) (le_max_right _ _)
    linarith
  have hcoth_b_lt2 : Real.cosh (β * b / 2) / Real.sinh (β * b / 2) < 2 := by
    have hy_ge2 : 2 ≤ β * b / 2 := by
      have h1 : 4 ≤ β * b := (div_le_iff₀' hβ).mp hb_ge4β
      linarith
    have hexp_ge3 : 3 ≤ Real.exp (β * b / 2) := by
      linarith [Real.add_one_le_exp (β * b / 2)]
    have hexp_neg_le : Real.exp (-(β * b / 2)) ≤ 1 / 3 := by
      rw [Real.exp_neg, one_div]
      exact inv_anti₀ (by norm_num) hexp_ge3
    have hsh : 0 < Real.sinh (β * b / 2) := sinh_pos_of_pos (by linarith)
    rw [div_lt_iff₀ hsh, Real.cosh_eq, Real.sinh_eq]
    linarith
  have hqb_lt : q b < 1 / b := by
    dsimp only [q, thermalCoordWeight]
    have hrew : Real.cosh (β * b / 2) / (2 * b * Real.sinh (β * b / 2)) =
        (Real.cosh (β * b / 2) / Real.sinh (β * b / 2)) / (2 * b) := by
      have hsh : Real.sinh (β * b / 2) ≠ 0 := ne_of_gt (sinh_pos_of_pos (by positivity))
      field_simp [ne_of_gt hb_pos, hsh]
    rw [hrew]
    have h1 : (Real.cosh (β * b / 2) / Real.sinh (β * b / 2)) / (2 * b) < 2 / (2 * b) :=
      div_lt_div_of_pos_right hcoth_b_lt2 (by positivity)
    have h2 : 2 / (2 * b) = 1 / b := by field_simp [ne_of_gt hb_pos]
    linarith
  have hmb_lt : b ^ 2 * q b < b := by
    have h1 := mul_lt_mul_of_pos_left hqb_lt (sq_pos_of_pos hb_pos)
    have h2 : b ^ 2 * (1 / b) = b := by field_simp [ne_of_gt hb_pos]
    linarith
  have hdb_gt : b ^ 2 / 2 < d b := by
    dsimp only [d]
    have h16q : 16 * q b < 16 / b := by
      have h1 := mul_lt_mul_of_pos_left hqb_lt (by norm_num : (0 : ℝ) < 16)
      rwa [mul_one_div] at h1
    have h16_le : 16 / b ≤ b ^ 2 / 2 := by
      rw [div_le_div_iff₀ hb_pos (by norm_num : (0 : ℝ) < 2)]
      nlinarith
    linarith
  have hdb_pos : 0 < d b := lt_trans (by positivity) hdb_gt
  -- Step 3: Exact probability weights solving s1 * d a + s2 * d b = 0
  have hden_pos : 0 < d b - d a := by linarith
  have hden_ne : d b - d a ≠ 0 := ne_of_gt hden_pos
  let s1 : ℝ := d b / (d b - d a)
  let s2 : ℝ := (-d a) / (d b - d a)
  have hs1_pos : 0 < s1 := div_pos hdb_pos hden_pos
  have hs2_pos : 0 < s2 := div_pos (by linarith) hden_pos
  have hs_sum : s1 + s2 = 1 := by
    dsimp only [s1, s2]; field_simp [hden_ne]; ring
  have hsum_d : s1 * d a + s2 * d b = 0 := by
    dsimp only [s1, s2]; field_simp [hden_ne]; ring
  have hsum_bfss : s1 * a ^ 2 + s2 * b ^ 2 = 16 * (s1 * q a + s2 * q b) := by
    dsimp only [d] at hsum_d; linarith
  have hp2_gt : T < s1 * (a ^ 2 * q a) + s2 * (b ^ 2 * q b) := by
    have ha_gt : T < a ^ 2 * q a := by rw [hmom_eq a ha_pos]; exact hmom_gt_T a ha_pos
    have hb_gt : T < b ^ 2 * q b := by rw [hmom_eq b hb_pos]; exact hmom_gt_T b hb_pos
    have h1 : s1 * T < s1 * (a ^ 2 * q a) := mul_lt_mul_of_pos_left ha_gt hs1_pos
    have h2 : s2 * T < s2 * (b ^ 2 * q b) := mul_lt_mul_of_pos_left hb_gt hs2_pos
    have hT_split : (s1 + s2) * T = T := by rw [hs_sum, one_mul]
    linarith
  have hp2_lt : s1 * (a ^ 2 * q a) + s2 * (b ^ 2 * q b) < T + ε := by
    have hs1_lt1 : s1 < 1 := by linarith
    have hma_pos : 0 < a ^ 2 * q a := by rw [hmom_eq a ha_pos]; exact lt_trans hT_pos (hmom_gt_T a ha_pos)
    have hterm1 : s1 * (a ^ 2 * q a) < T + ε / 2 := by
      have h1 : s1 * (a ^ 2 * q a) < 1 * (a ^ 2 * q a) := mul_lt_mul_of_pos_right hs1_lt1 hma_pos
      linarith
    have hterm2 : s2 * (b ^ 2 * q b) < ε / 2 := by
      have h1 : s2 * (b ^ 2 * q b) < s2 * b := mul_lt_mul_of_pos_left hmb_lt hs2_pos
      have hs2_le : s2 < (-d a) / (b ^ 2 / 2) := by
        dsimp only [s2]
        exact div_lt_div_of_pos_left (by linarith) (by positivity) (by linarith)
      have h2 : s2 * b < ((-d a) / (b ^ 2 / 2)) * b := mul_lt_mul_of_pos_right hs2_le hb_pos
      have h3 : ((-d a) / (b ^ 2 / 2)) * b = 2 * (-d a) / b := by
        field_simp [ne_of_gt hb_pos]
      have h4 : 2 * (-d a) / b < ε / 2 := by
        rw [div_lt_div_iff₀ hb_pos (by norm_num : (0 : ℝ) < 2)]
        have := (div_lt_iff₀ hε).mp hb_gt_tail
        linarith
      linarith
    linarith
  exact ⟨a, b, s1, s2, ha_pos, hb_gt_a, hs1_pos, hs2_pos, hs_sum, hsum_d, hsum_bfss, hp2_gt, hp2_lt⟩

/-! ### Part 4: `tanh`-Eliminated Continuous Piecewise-Polynomial SOS Weak Duality -/

/-- Monomial basis vector `(1, t, t², …, t^d)` of degree `d`. -/
def monoVec (d : ℕ) (t : ℝ) : Fin (d + 1) → ℝ :=
  fun k => t ^ k.1

/-- Quadratic polynomial form `v_d(t)ᵀ Q v_d(t)` evaluated at `t`. -/
def polyQuadForm {d : ℕ} (Q : Matrix (Fin (d + 1)) (Fin (d + 1)) ℝ) (t : ℝ) : ℝ :=
  dotProduct (monoVec d t) (Q.mulVec (monoVec d t))

/-- Even-degree Markov-Lukacs certificate on `[0, 1]`:
    `v_{d1}(s)ᵀ A v_{d1}(s) + s (1 - s) v_{d2}(s)ᵀ B v_{d2}(s)`. -/
def markovLukacsEven {d1 d2 : ℕ}
    (A : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
    (B : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ) (s : ℝ) : ℝ :=
  polyQuadForm A s + s * (1 - s) * polyQuadForm B s

/-- Odd-degree Markov-Lukacs certificate on `[0, 1]`:
    `s v_{d1}(s)ᵀ A v_{d1}(s) + (1 - s) v_{d2}(s)ᵀ B v_{d2}(s)`. -/
def markovLukacsOdd {d1 d2 : ℕ}
    (A : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
    (B : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ) (s : ℝ) : ℝ :=
  s * polyQuadForm A s + (1 - s) * polyQuadForm B s

/-- Stieltjes tail certificate on `[u_max, ∞)` (`v = u - u_max ≥ 0`):
    `v_{d1}(v)ᵀ C v_{d1}(v) + v v_{d2}(v)ᵀ D v_{d2}(v)`. -/
def stieltjesTail {d1 d2 : ℕ}
    (C : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
    (D : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ) (v : ℝ) : ℝ :=
  polyQuadForm C v + v * polyQuadForm D v

private lemma polyQuadForm_nonneg {d : ℕ}
    {Q : Matrix (Fin (d + 1)) (Fin (d + 1)) ℝ} (hQ : Q.PosSemidef) (t : ℝ) :
    0 ≤ polyQuadForm Q t := by
  unfold polyQuadForm
  simpa [star_trivial] using (Matrix.posSemidef_iff_dotProduct_mulVec.mp hQ).2 (monoVec d t)

private lemma exists_segment_of_Icc : ∀ {S : ℕ} (edges : Fin (S + 1) → ℝ)
    (_hMono : ∀ j : Fin S, edges j.castSucc < edges j.succ)
    (u : ℝ) (_hu0 : edges 0 ≤ u) (_huS : u ≤ edges ⟨S, Nat.lt_succ_self S⟩),
    1 ≤ S → ∃ j : Fin S, edges j.castSucc ≤ u ∧ u ≤ edges j.succ := by
  intro S
  induction S with
  | zero => intro _ _ _ _ _ hS; omega
  | succ m ih =>
      intro edges hMono u hu0 huS _
      cases m with
      | zero =>
          refine ⟨⟨0, by omega⟩, hu0, huS⟩
      | succ k =>
          let last : Fin (k + 2) := ⟨k + 1, by omega⟩
          by_cases hle : u ≤ edges last.castSucc
          · let edges' : Fin (k + 2) → ℝ := fun i => edges i.castSucc
            have hMono' : ∀ j : Fin (k + 1), edges' j.castSucc < edges' j.succ := fun j =>
              hMono j.castSucc
            obtain ⟨j, hj1, hj2⟩ := ih edges' hMono' u hu0 hle (by omega)
            exact ⟨j.castSucc, hj1, hj2⟩
          · exact ⟨last, le_of_not_ge hle, huS⟩

/-- `tanh`-eliminated odd-KMS-measure identity and zero-grid-error multi-segment piecewise-polynomial
    Markov-Lukacs `[0, 1]` + Stieltjes tail continuous SOS weak duality soundness:
    1. Under KMS detailed balance `S(-ω) = exp(-βω) S(ω)`, the odd KMS measure density
       `ν(ω) = 2 ω tanh(βω/2) G_sym(ω)` is even (`ν(-ω) = ν(ω)`), nonnegative for `β > 0, S ω ≥ 0`,
       equals `2 ω G_anti(ω)`, and eliminates `tanh(βω/2)` identically from the retarded kernel:
         `2 G_anti(ω) sin(ω t) = (sin(ω t) / ω) ν(ω)`.
    2. Even- and odd-degree Markov-Lukacs certificates are nonnegative on `[0, 1]`, and Stieltjes
       tail certificates are nonnegative on `[0, ∞)`.
    3. For ANY positive Borel measure `μ` supported on `[0, ∞)` (`μ (Set.Iio 0) = 0`), ANY
       multi-segment partition `0 = e_0 < e_1 < ⋯ < e_S = u_max` (`S ≥ 1`), ANY target kernel `K`,
       ANY interval-coupled moments `mLo_k ≤ ∫ u^k dμ ≤ mHi_k`, analytic uniform piecewise
       polynomial approximation bounds `qLo_j(s) - εLo_j ≤ K(u) ≤ qHi_j(s) + εHi_j` on each
       subinterval `[e_j, e_{j+1}]`, analytic tail envelopes `fTailMin ≤ K(u) ≤ fTailMax` on
       `[u_max, ∞)`, and exact polynomial Markov-Lukacs `[0, 1]` (even OR odd degree per segment,
       independently for lower and upper bounds) + Stieltjes tail SOS decompositions, the dual
       moment expressions certify rigorous lower and upper bounds on `∫ K(u) dμ(u)` with ZERO
       discretization error. -/
theorem tanh_eliminated_continuous_sos_weak_duality
    (β : ℝ) (S : ℝ → ℝ) (hKMS : ∀ ω : ℝ, S (-ω) = Real.exp (-β * ω) * S ω) :
    let gsym : ℝ → ℝ := fun ω => (S ω + S (-ω)) / 2
    let ganti : ℝ → ℝ := fun ω => (S ω - S (-ω)) / 2
    let nuDens : ℝ → ℝ := fun ω => 2 * ω * Real.tanh (β * ω / 2) * gsym ω
    -- (1) Exact tanh elimination, evenness, and nonnegativity of the odd KMS measure density
    ((∀ ω : ℝ, nuDens (-ω) = nuDens ω) ∧
     (∀ ω : ℝ, 0 < β → 0 ≤ S ω → 0 ≤ nuDens ω) ∧
     (∀ ω t : ℝ, ω ≠ 0 →
       nuDens ω = 2 * ω * ganti ω ∧
       2 * ganti ω * Real.sin (ω * t) = (Real.sin (ω * t) / ω) * nuDens ω)) ∧
    -- (2) Nonnegativity of Markov-Lukacs [0,1] and Stieltjes tail SOS certificates
    (∀ {d1 d2 : ℕ} (A : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
       (B : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ),
       A.PosSemidef → B.PosSemidef →
       (∀ s : ℝ, 0 ≤ s → s ≤ 1 → 0 ≤ markovLukacsEven A B s ∧ 0 ≤ markovLukacsOdd A B s) ∧
       (∀ v : ℝ, 0 ≤ v → 0 ≤ stieltjesTail A B v)) ∧
    -- (3) Multi-segment piecewise Chebyshev + arbitrary-parity Markov-Lukacs + Stieltjes weak duality
    (∀ {M segs : ℕ} (_hSegs : 1 ≤ segs) (μ : Measure ℝ) (_hSupp : μ (Set.Iio 0) = 0)
       (edges : Fin (segs + 1) → ℝ)
       (_hEdge0 : edges 0 = 0)
       (_hEdgeMono : ∀ j : Fin segs, edges j.castSucc < edges j.succ)
       (K : ℝ → ℝ) (_hIntK : Integrable K μ)
       (_hIntPow : ∀ k : Fin (M + 1), Integrable (fun u : ℝ => u ^ k.1) μ)
       (mLo mHi cLo cHi : Fin (M + 1) → ℝ)
       (_hMom : ∀ k : Fin (M + 1), mLo k ≤ (∫ u, u ^ k.1 ∂μ) ∧ (∫ u, u ^ k.1 ∂μ) ≤ mHi k)
       (qLo qHi : Fin segs → ℝ → ℝ) (εLo εHi : Fin segs → ℝ)
       (_hApproxLo : ∀ (j : Fin segs) (u : ℝ), edges j.castSucc ≤ u → u ≤ edges j.succ →
         qLo j ((u - edges j.castSucc) / (edges j.succ - edges j.castSucc)) - εLo j ≤ K u)
       (_hApproxHi : ∀ (j : Fin segs) (u : ℝ), edges j.castSucc ≤ u → u ≤ edges j.succ →
         K u ≤ qHi j ((u - edges j.castSucc) / (edges j.succ - edges j.castSucc)) + εHi j)
       (_hCertLo : ∀ j : Fin segs,
         ∃ (d1 d2 : ℕ) (A : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
           (B : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ),
           A.PosSemidef ∧ B.PosSemidef ∧
           ((∀ s : ℝ, 0 ≤ s → s ≤ 1 →
               qLo j s - εLo j -
                 (∑ k : Fin (M + 1),
                   cLo k * (edges j.castSucc + (edges j.succ - edges j.castSucc) * s) ^ k.1) =
               markovLukacsEven A B s) ∨
            (∀ s : ℝ, 0 ≤ s → s ≤ 1 →
               qLo j s - εLo j -
                 (∑ k : Fin (M + 1),
                   cLo k * (edges j.castSucc + (edges j.succ - edges j.castSucc) * s) ^ k.1) =
               markovLukacsOdd A B s)))
       (_hCertHi : ∀ j : Fin segs,
         ∃ (d1 d2 : ℕ) (A : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
           (B : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ),
           A.PosSemidef ∧ B.PosSemidef ∧
           ((∀ s : ℝ, 0 ≤ s → s ≤ 1 →
               (∑ k : Fin (M + 1),
                 cHi k * (edges j.castSucc + (edges j.succ - edges j.castSucc) * s) ^ k.1) -
                 (qHi j s + εHi j) =
               markovLukacsEven A B s) ∨
            (∀ s : ℝ, 0 ≤ s → s ≤ 1 →
               (∑ k : Fin (M + 1),
                 cHi k * (edges j.castSucc + (edges j.succ - edges j.castSucc) * s) ^ k.1) -
                 (qHi j s + εHi j) =
               markovLukacsOdd A B s)))
       (fTailMin fTailMax : ℝ)
       (_hTailLo : ∀ u : ℝ, edges ⟨segs, Nat.lt_succ_self segs⟩ ≤ u → fTailMin ≤ K u)
       (_hTailHi : ∀ u : ℝ, edges ⟨segs, Nat.lt_succ_self segs⟩ ≤ u → K u ≤ fTailMax)
       (_hTailCertLo : ∃ (d1 d2 : ℕ) (C : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
           (D : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ),
           C.PosSemidef ∧ D.PosSemidef ∧
           ∀ v : ℝ, 0 ≤ v →
             fTailMin - (∑ k : Fin (M + 1), cLo k * (edges ⟨segs, Nat.lt_succ_self segs⟩ + v) ^ k.1) =
             stieltjesTail C D v)
       (_hTailCertHi : ∃ (d1 d2 : ℕ) (C : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
           (D : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ),
           C.PosSemidef ∧ D.PosSemidef ∧
           ∀ v : ℝ, 0 ≤ v →
             (∑ k : Fin (M + 1), cHi k * (edges ⟨segs, Nat.lt_succ_self segs⟩ + v) ^ k.1) - fTailMax =
             stieltjesTail C D v),
       (∑ k : Fin (M + 1), (max (cLo k) 0 * mLo k - max (-cLo k) 0 * mHi k)) ≤ (∫ u, K u ∂μ) ∧
       (∫ u, K u ∂μ) ≤ ∑ k : Fin (M + 1), (max (cHi k) 0 * mHi k - max (-cHi k) 0 * mLo k)) := by
  intro gsym ganti nuDens
  have htanh_id : ∀ ω : ℝ, ganti ω = Real.tanh (β * ω / 2) * gsym ω := by
    intro ω
    dsimp only [gsym, ganti]
    rw [hKMS ω, Real.tanh_eq_sinh_div_cosh, Real.sinh_eq, Real.cosh_eq]
    have hden1 : Real.exp (β * ω / 2) + Real.exp (-(β * ω / 2)) ≠ 0 := by positivity
    have hexp_mul : Real.exp (β * ω / 2) * Real.exp (-β * ω) = Real.exp (-(β * ω / 2)) := by
      rw [← Real.exp_add]; congr 1; ring
    field_simp [hden1]
    have hneg : -(β * ω) = -β * ω := by ring
    simp only [hneg]
    have hkey :
        (1 - Real.exp (-β * ω)) * (Real.exp (β * ω / 2) + Real.exp (-(β * ω / 2))) =
        (Real.exp (β * ω / 2) - Real.exp (-(β * ω / 2))) * (1 + Real.exp (-β * ω)) := by
      nlinarith [hexp_mul]
    linear_combination S ω * hkey
  have hcert : ∀ {d1 d2 : ℕ} (A : Matrix (Fin (d1 + 1)) (Fin (d1 + 1)) ℝ)
      (B : Matrix (Fin (d2 + 1)) (Fin (d2 + 1)) ℝ),
      A.PosSemidef → B.PosSemidef →
      (∀ s : ℝ, 0 ≤ s → s ≤ 1 → 0 ≤ markovLukacsEven A B s ∧ 0 ≤ markovLukacsOdd A B s) ∧
      (∀ v : ℝ, 0 ≤ v → 0 ≤ stieltjesTail A B v) := by
    intro d1 d2 A B hA hB
    refine ⟨fun s hs0 hs1 => ⟨?_, ?_⟩, fun v hv => ?_⟩
    · unfold markovLukacsEven
      have h1 := polyQuadForm_nonneg hA s
      have h2 := polyQuadForm_nonneg hB s
      have h3 : 0 ≤ s * (1 - s) := mul_nonneg hs0 (by linarith)
      nlinarith
    · unfold markovLukacsOdd
      have h1 := polyQuadForm_nonneg hA s
      have h2 := polyQuadForm_nonneg hB s
      have h3 : 0 ≤ 1 - s := by linarith
      nlinarith
    · unfold stieltjesTail
      have h1 := polyQuadForm_nonneg hA v
      have h2 := polyQuadForm_nonneg hB v
      nlinarith
  refine ⟨⟨?_, ?_, ?_⟩, hcert, ?_⟩
  · intro ω
    dsimp only [nuDens, gsym]
    have htanh_neg : Real.tanh (β * (-ω) / 2) = -Real.tanh (β * ω / 2) := by
      have harg : β * (-ω) / 2 = -(β * ω / 2) := by ring
      rw [harg, Real.tanh_eq_sinh_div_cosh, Real.sinh_neg, Real.cosh_neg, neg_div,
          ← Real.tanh_eq_sinh_div_cosh]
    rw [htanh_neg, neg_neg]
    ring
  · intro ω hβ hS
    have hnu : nuDens ω = 2 * ω * ganti ω := by dsimp only [nuDens]; rw [htanh_id ω]; ring
    rw [hnu]
    dsimp only [ganti]
    rw [hKMS ω]
    have hrew : 2 * ω * ((S ω - Real.exp (-β * ω) * S ω) / 2) =
        (ω * (1 - Real.exp (-β * ω))) * S ω := by ring
    rw [hrew]
    refine mul_nonneg ?_ hS
    rcases le_or_gt 0 ω with hω | hω
    · have hexp : Real.exp (-β * ω) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
      exact mul_nonneg hω (by linarith)
    · have hexp : 1 ≤ Real.exp (-β * ω) := Real.one_le_exp (by nlinarith)
      exact mul_nonneg_of_nonpos_of_nonpos (le_of_lt hω) (by linarith)
  · intro ω t hω
    have hnu : nuDens ω = 2 * ω * ganti ω := by
      dsimp only [nuDens]
      rw [htanh_id ω]; ring
    refine ⟨hnu, ?_⟩
    rw [hnu]
    field_simp [hω]
  · intro M segs hSegs μ hSupp edges hEdge0 hEdgeMono K hIntK hIntPow mLo mHi cLo cHi hMom
      qLo qHi εLo εHi hApproxLo hApproxHi hCertLo hCertHi fTailMin fTailMax hTailLo hTailHi
      hTailCertLo hTailCertHi
    set uMax : ℝ := edges ⟨segs, Nat.lt_succ_self segs⟩
    have hae_nn : ∀ᵐ u ∂μ, (0 : ℝ) ≤ u := by
      rw [ae_iff]
      have hsub : {u : ℝ | ¬(0 : ℝ) ≤ u} = Set.Iio 0 := by
        ext u; simp
      rw [hsub, hSupp]
    have hint_sum_helper : ∀ (c : Fin (M + 1) → ℝ),
        Integrable (fun u => ∑ k : Fin (M + 1), c k * u ^ k.1) μ ∧
        (∫ u, (∑ k : Fin (M + 1), c k * u ^ k.1) ∂μ) =
        ∑ k : Fin (M + 1), c k * (∫ u, u ^ k.1 ∂μ) := by
      intro c
      have hfold : ∀ s : Finset (Fin (M + 1)),
          Integrable (fun u => ∑ k ∈ s, c k * u ^ k.1) μ ∧
          (∫ u, (∑ k ∈ s, c k * u ^ k.1) ∂μ) = ∑ k ∈ s, c k * (∫ u, u ^ k.1 ∂μ) := by
        intro s
        classical
        induction s using Finset.induction with
        | empty =>
            simp only [Finset.sum_empty]
            exact ⟨integrable_zero _ _ _, integral_zero _ _⟩
        | insert a s ha ih =>
            have hfn : (fun u : ℝ => ∑ k ∈ insert a s, c k * u ^ k.1) =
                fun u => c a * u ^ a.1 + ∑ k ∈ s, c k * u ^ k.1 := by
              funext u; exact Finset.sum_insert ha
            rw [hfn, Finset.sum_insert ha]
            have ha_int : Integrable (fun u : ℝ => c a * u ^ a.1) μ :=
              (hIntPow a).const_mul (c a)
            refine ⟨ha_int.add ih.1, ?_⟩
            rw [integral_add ha_int ih.1, MeasureTheory.integral_const_mul (c a), ih.2]
      exact hfold Finset.univ
    let pLo : ℝ → ℝ := fun u => ∑ k : Fin (M + 1), cLo k * u ^ k.1
    let pHi : ℝ → ℝ := fun u => ∑ k : Fin (M + 1), cHi k * u ^ k.1
    have hIntPLo : Integrable pLo μ := (hint_sum_helper cLo).1
    have hIntPHi : Integrable pHi μ := (hint_sum_helper cHi).1
    have hpt_lo : ∀ᵐ u ∂μ, pLo u ≤ K u := by
      filter_upwards [hae_nn] with u hu
      by_cases hle : u ≤ uMax
      · obtain ⟨j, hj1, hj2⟩ := exists_segment_of_Icc edges hEdgeMono u (by rw [hEdge0]; exact hu) hle hSegs
        have hlen_pos : 0 < edges j.succ - edges j.castSucc := sub_pos.mpr (hEdgeMono j)
        let s : ℝ := (u - edges j.castSucc) / (edges j.succ - edges j.castSucc)
        have hs0 : 0 ≤ s := div_nonneg (sub_nonneg.mpr hj1) (le_of_lt hlen_pos)
        have hs1 : s ≤ 1 := (div_le_one hlen_pos).mpr (by linarith)
        have hu_rec : edges j.castSucc + (edges j.succ - edges j.castSucc) * s = u := by
          dsimp only [s]; field_simp [ne_of_gt hlen_pos]; ring
        have happrox := hApproxLo j u hj1 hj2
        rcases hCertLo j with ⟨d1, d2, A, B, hA, hB, hEven | hOdd⟩
        · have heq := hEven s hs0 hs1
          rw [hu_rec] at heq
          have hml := ((hcert A B hA hB).1 s hs0 hs1).1
          dsimp only [pLo, s] at heq happrox ⊢; linarith
        · have heq := hOdd s hs0 hs1
          rw [hu_rec] at heq
          have hml := ((hcert A B hA hB).1 s hs0 hs1).2
          dsimp only [pLo, s] at heq happrox ⊢; linarith
      · have hge : uMax ≤ u := le_of_not_ge hle
        have htail := hTailLo u hge
        rcases hTailCertLo with ⟨d1, d2, C, D, hC, hD, hTeq⟩
        have heq := hTeq (u - uMax) (sub_nonneg.mpr hge)
        have hu_rec : uMax + (u - uMax) = u := by ring
        rw [hu_rec] at heq
        have hst := (hcert C D hC hD).2 (u - uMax) (sub_nonneg.mpr hge)
        dsimp only [pLo] at heq ⊢; linarith
    have hpt_hi : ∀ᵐ u ∂μ, K u ≤ pHi u := by
      filter_upwards [hae_nn] with u hu
      by_cases hle : u ≤ uMax
      · obtain ⟨j, hj1, hj2⟩ := exists_segment_of_Icc edges hEdgeMono u (by rw [hEdge0]; exact hu) hle hSegs
        have hlen_pos : 0 < edges j.succ - edges j.castSucc := sub_pos.mpr (hEdgeMono j)
        let s : ℝ := (u - edges j.castSucc) / (edges j.succ - edges j.castSucc)
        have hs0 : 0 ≤ s := div_nonneg (sub_nonneg.mpr hj1) (le_of_lt hlen_pos)
        have hs1 : s ≤ 1 := (div_le_one hlen_pos).mpr (by linarith)
        have hu_rec : edges j.castSucc + (edges j.succ - edges j.castSucc) * s = u := by
          dsimp only [s]; field_simp [ne_of_gt hlen_pos]; ring
        have happrox := hApproxHi j u hj1 hj2
        rcases hCertHi j with ⟨d1, d2, A, B, hA, hB, hEven | hOdd⟩
        · have heq := hEven s hs0 hs1
          rw [hu_rec] at heq
          have hml := ((hcert A B hA hB).1 s hs0 hs1).1
          dsimp only [pHi, s] at heq happrox ⊢; linarith
        · have heq := hOdd s hs0 hs1
          rw [hu_rec] at heq
          have hml := ((hcert A B hA hB).1 s hs0 hs1).2
          dsimp only [pHi, s] at heq happrox ⊢; linarith
      · have hge : uMax ≤ u := le_of_not_ge hle
        have htail := hTailHi u hge
        rcases hTailCertHi with ⟨d1, d2, C, D, hC, hD, hTeq⟩
        have heq := hTeq (u - uMax) (sub_nonneg.mpr hge)
        have hu_rec : uMax + (u - uMax) = u := by ring
        rw [hu_rec] at heq
        have hst := (hcert C D hC hD).2 (u - uMax) (sub_nonneg.mpr hge)
        dsimp only [pHi] at heq ⊢; linarith
    have hint_lo : (∫ u, pLo u ∂μ) ≤ ∫ u, K u ∂μ :=
      integral_mono_ae hIntPLo hIntK hpt_lo
    have hint_hi : (∫ u, K u ∂μ) ≤ ∫ u, pHi u ∂μ :=
      integral_mono_ae hIntK hIntPHi hpt_hi
    have hpLo_eval : (∫ u, pLo u ∂μ) = ∑ k : Fin (M + 1), cLo k * (∫ u, u ^ k.1 ∂μ) :=
      (hint_sum_helper cLo).2
    have hpHi_eval : (∫ u, pHi u ∂μ) = ∑ k : Fin (M + 1), cHi k * (∫ u, u ^ k.1 ∂μ) :=
      (hint_sum_helper cHi).2
    have hsplit_c : ∀ c : ℝ, c = max c 0 - max (-c) 0 := fun c => by
      rcases le_or_gt 0 c with hc | hc
      · rw [max_eq_left hc, max_eq_right (by linarith)]; ring
      · rw [max_eq_right (le_of_lt hc), max_eq_left (by linarith)]; ring
    constructor
    · rw [hpLo_eval] at hint_lo
      refine le_trans ?_ hint_lo
      refine Finset.sum_le_sum fun k _ => ?_
      have hmk := hMom k
      have h1 : max (cLo k) 0 * mLo k ≤ max (cLo k) 0 * (∫ u, u ^ k.1 ∂μ) :=
        mul_le_mul_of_nonneg_left hmk.1 (le_max_right _ _)
      have h2 : max (-cLo k) 0 * (∫ u, u ^ k.1 ∂μ) ≤ max (-cLo k) 0 * mHi k :=
        mul_le_mul_of_nonneg_left hmk.2 (le_max_right _ _)
      have hc := hsplit_c (cLo k)
      calc
        max (cLo k) 0 * mLo k - max (-cLo k) 0 * mHi k
            ≤ max (cLo k) 0 * (∫ u, u ^ k.1 ∂μ) - max (-cLo k) 0 * (∫ u, u ^ k.1 ∂μ) := by linarith
        _ = (max (cLo k) 0 - max (-cLo k) 0) * (∫ u, u ^ k.1 ∂μ) := by ring
        _ = cLo k * (∫ u, u ^ k.1 ∂μ) := by rw [← hc]
    · rw [hpHi_eval] at hint_hi
      refine le_trans hint_hi ?_
      refine Finset.sum_le_sum fun k _ => ?_
      have hmk := hMom k
      have h1 : max (cHi k) 0 * (∫ u, u ^ k.1 ∂μ) ≤ max (cHi k) 0 * mHi k :=
        mul_le_mul_of_nonneg_left hmk.2 (le_max_right _ _)
      have h2 : max (-cHi k) 0 * mLo k ≤ max (-cHi k) 0 * (∫ u, u ^ k.1 ∂μ) :=
        mul_le_mul_of_nonneg_left hmk.1 (le_max_right _ _)
      have hc := hsplit_c (cHi k)
      calc
        cHi k * (∫ u, u ^ k.1 ∂μ)
            = (max (cHi k) 0 - max (-cHi k) 0) * (∫ u, u ^ k.1 ∂μ) := by rw [← hc]
        _ = max (cHi k) 0 * (∫ u, u ^ k.1 ∂μ) - max (-cHi k) 0 * (∫ u, u ^ k.1 ∂μ) := by ring
        _ ≤ max (cHi k) 0 * mHi k - max (-cHi k) 0 * mLo k := by linarith

end OSTQD_MATRIX_KMS_HSMI
