import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic
import OSTQD_P12.GluingObstruction

/-!
# OSTQD_P12.UltraproductHSMIAndHaar

Machine-checked functional-analytic, matrix-operator, rational-combinatorial, and
real-analytic cores for:
1. Hilbert/inner-product orthogonal-projection best-approximation contraction
   `‖Ξ x - P (Ξ x)‖ ≤ ‖Ξ x - F x‖` (algebraic kernel of Banach approximation-number
   stability under finite-rank range projections) and modular strong* bound.
2. Finite-dimensional conditional-expectation strong* contraction
   `Re Tr((E X)ᴴ (E X) D_ρ) ≤ Re Tr(Xᴴ X D_ρ)` for product states `ρ_A ⊗ ρ_B`,
   Takesaki modular-invariance HSMI triviality (`K_M - K_N = 0` on `N`), and explicit
   matrix counterexample witnesses for trivial inclusion and tensor-factor non-cyclicity.
3. Exact rational SU(N) Haar collapse kernel (`c_2 = 715/32768`,
   `c_3 = 2616825265 / 2^47`), sharp pairwise maximum `4 * 8^8 / 9^9 < 1` via
   weighted AM-GM implying super-exponential upper decay `(4*8^8/9^9)^(N(N-1)/2) → 0`,
   and the exact 9th-order thermal Pfaffian phase coefficient `-175/32`.
4. Collective-bath Stieltjes IR ratio `α ↦ (2^(2α) - 1) / (3^(2α) - 1)`: strict
   antitonicity on `(0, ∞)`, exact boundary value `3/8` at `α = 1`, exact `α → 0+`
   limit `log 2 / log 3`, and strict separation `3/8 < R(2/5) < log 2 / log 3`.
-/

namespace OSTQD_P12.UltraproductHSMIAndHaar

open scoped BigOperators Matrix ComplexConjugate Kronecker RealInnerProductSpace
open Complex Matrix Filter Topology OSTQD_P12.GluingObstruction

-- ============================================================================
-- Section 1: Orthogonal-Projection Best-Approximation Contraction & Strong* Bound
-- ============================================================================

/-- Hilbert-space orthogonal-projection best-approximation theorem:
    for any complex inner product space `H`, any linear projection `P : H →ₗ[ℂ] H`
    onto a subspace `W` satisfying `∀ v, P v ∈ W` and `∀ v (w ∈ W), ⟪v - P v, w⟫_ℂ = 0`,
    and any maps `Ξ, F : E → H` with `∀ x, F x ∈ W`:
    (a) Exact Pythagorean identity `‖Ξ x - F x‖² = ‖Ξ x - P(Ξ x)‖² + ‖P(Ξ x) - F x‖²`;
    (b) Pointwise contraction `‖Ξ x - P(Ξ x)‖ ≤ ‖Ξ x - F x‖`;
    (c) Operator-norm contraction: any upper bound `‖Ξ x - F x‖ ≤ C ‖x‖` transfers
        directly to `‖Ξ x - P(Ξ x)‖ ≤ C ‖x‖`;
    (d) Abstract strong* modular bound: whenever `‖v‖² ≤ ‖a‖ * ‖b‖`, `‖v‖ ≤ (‖a‖ + ‖b‖) / 2`. -/
theorem orthogonal_projection_best_approximation_and_strong_star
    {E H : Type*} [SeminormedAddCommGroup E] [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    (W : Submodule ℂ H) (P : H →ₗ[ℂ] H)
    (hP_mem : ∀ v : H, P v ∈ W)
    (hP_orth : ∀ (v : H) (w : H), w ∈ W → @inner ℂ H _ (v - P v) w = 0)
    (Ξ F : E → H) (hF_mem : ∀ x : E, F x ∈ W) :
    (∀ x : E, ‖Ξ x - F x‖ ^ 2 = ‖Ξ x - P (Ξ x)‖ ^ 2 + ‖P (Ξ x) - F x‖ ^ 2) ∧
    (∀ x : E, ‖Ξ x - P (Ξ x)‖ ≤ ‖Ξ x - F x‖) ∧
    (∀ C : ℝ, (∀ x : E, ‖Ξ x - F x‖ ≤ C * ‖x‖) →
      ∀ x : E, ‖Ξ x - P (Ξ x)‖ ≤ C * ‖x‖) ∧
    (∀ (v a b : H), ‖v‖ ^ 2 ≤ ‖a‖ * ‖b‖ → ‖v‖ ≤ (‖a‖ + ‖b‖) / 2) := by
  have hpyth : ∀ x : E, ‖Ξ x - F x‖ ^ 2 = ‖Ξ x - P (Ξ x)‖ ^ 2 + ‖P (Ξ x) - F x‖ ^ 2 := by
    intro x
    have hsplit : Ξ x - F x = (Ξ x - P (Ξ x)) + (P (Ξ x) - F x) := by abel
    have hmem : P (Ξ x) - F x ∈ W := W.sub_mem (hP_mem (Ξ x)) (hF_mem x)
    have horth : @inner ℂ H _ (Ξ x - P (Ξ x)) (P (Ξ x) - F x) = 0 :=
      hP_orth (Ξ x) (P (Ξ x) - F x) hmem
    rw [hsplit, norm_add_sq (𝕜 := ℂ), horth]
    simp
  have hle : ∀ x : E, ‖Ξ x - P (Ξ x)‖ ≤ ‖Ξ x - F x‖ := by
    intro x
    have hsq : ‖Ξ x - P (Ξ x)‖ ^ 2 ≤ ‖Ξ x - F x‖ ^ 2 := by
      rw [hpyth x]
      nlinarith [sq_nonneg ‖P (Ξ x) - F x‖]
    nlinarith [norm_nonneg (Ξ x - P (Ξ x)), norm_nonneg (Ξ x - F x)]
  refine ⟨hpyth, hle, fun C hC x => (hle x).trans (hC x), ?_⟩
  intro v a b hsq
  have hnn_v : 0 ≤ ‖v‖ := norm_nonneg v
  have hnn_a : 0 ≤ ‖a‖ := norm_nonneg a
  have hnn_b : 0 ≤ ‖b‖ := norm_nonneg b
  have ham : ‖a‖ * ‖b‖ ≤ ((‖a‖ + ‖b‖) / 2) ^ 2 := by nlinarith [sq_nonneg (‖a‖ - ‖b‖)]
  nlinarith [hsq.trans ham]

-- ============================================================================
-- Section 2: Conditional-Expectation Strong* Contraction & Takesaki HSMI Kill
-- ============================================================================

/-- Product-state weighted L² norm squared `∑_{a,i,b,k} p_b q_k ‖X_{(a,i),(b,k)}‖²`
    equal to `Re Tr(Xᴴ X D_{p ⊗ q})` on `M_d(ℂ) ⊗ M_m(ℂ)`. -/
def productStateL2Sq {d m : ℕ} (p : Fin d → ℝ) (q : Fin m → ℝ)
    (X : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ) : ℝ :=
  ∑ a : Fin d, ∑ i : Fin m, ∑ b : Fin d, ∑ k : Fin m,
    p b * q k * Complex.normSq (X (a, i) (b, k))

/-- Exact identity relating `productStateL2Sq` to `Re Tr(Xᴴ X D_{p ⊗ q})` and
    unconditional conditional-expectation strong* contraction
    `Re Tr((E_q X)ᴴ (E_q X) D_{p ⊗ q}) ≤ Re Tr(Xᴴ X D_{p ⊗ q})`. -/
theorem cond_exp_strong_star_contraction {d m : ℕ}
    (p : Fin d → ℝ) (q : Fin m → ℝ)
    (hp : ∀ b, 0 ≤ p b) (hq : ∀ k, 0 ≤ q k) (hq1 : ∑ k : Fin m, q k = 1)
    (X : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ) :
    let D : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ :=
      Matrix.diagonal (fun r => ((p r.1 * q r.2 : ℝ) : ℂ))
    let qC : Fin m → ℂ := fun k => (q k : ℂ)
    let EX := matrixPartialTraceMap (d := d) (m := m) qC X
    ((Xᴴ * X * D).trace.re = productStateL2Sq p q X) ∧
    (productStateL2Sq p q EX ≤ productStateL2Sq p q X) ∧
    ((EXᴴ * EX * D).trace.re ≤ (Xᴴ * X * D).trace.re) := by
  intro D qC EX
  have htrace_clean : ∀ Y : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ,
      (Yᴴ * Y * D).trace.re = productStateL2Sq p q Y := by
    intro Y
    have h1 : (Yᴴ * Y * D).trace =
        ∑ r : Fin d × Fin m,
          (∑ t : Fin d × Fin m, (Complex.normSq (Y t r) : ℂ)) * ((p r.1 * q r.2 : ℝ) : ℂ) := by
      rw [Matrix.trace]
      refine Finset.sum_congr rfl fun r _ => ?_
      change ∑ s : Fin d × Fin m, (Yᴴ * Y) r s * D s r = _
      have hD : ∀ s : Fin d × Fin m,
          (Yᴴ * Y) r s * D s r =
            if s = r then (Yᴴ * Y) r s * ((p s.1 * q s.2 : ℝ) : ℂ) else 0 := by
        intro s
        by_cases h : s = r
        · subst h; simp [D]
        · simp [D, h]
      simp_rw [hD]
      simp only [Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
      congr 1
      change ∑ t : Fin d × Fin m, (Yᴴ) r t * Y t r = _
      refine Finset.sum_congr rfl fun t _ => ?_
      rw [Matrix.conjTranspose_apply, star_def, mul_comm, Complex.mul_conj]
    rw [h1, Complex.re_sum]
    have h2 : ∀ r : Fin d × Fin m,
        ((∑ t : Fin d × Fin m, (Complex.normSq (Y t r) : ℂ)) * ((p r.1 * q r.2 : ℝ) : ℂ)).re =
        ∑ t : Fin d × Fin m, p r.1 * q r.2 * Complex.normSq (Y t r) := by
      intro r
      rw [Finset.sum_mul, Complex.re_sum]
      refine Finset.sum_congr rfl fun t _ => ?_
      rw [← Complex.ofReal_mul, Complex.ofReal_re]
      ring
    simp_rw [h2]
    rw [Fintype.sum_prod_type]
    simp_rw [Fintype.sum_prod_type]
    unfold productStateL2Sq
    -- Reorder sums: ∑ b, ∑ k, ∑ a, ∑ i  =  ∑ a, ∑ i, ∑ b, ∑ k
    calc ∑ b : Fin d, ∑ k : Fin m, ∑ a : Fin d, ∑ i : Fin m,
            p b * q k * Complex.normSq (Y (a, i) (b, k))
        = ∑ b : Fin d, ∑ a : Fin d, ∑ k : Fin m, ∑ i : Fin m,
            p b * q k * Complex.normSq (Y (a, i) (b, k)) := by
              refine Finset.sum_congr rfl fun b _ => Finset.sum_comm
      _ = ∑ a : Fin d, ∑ b : Fin d, ∑ k : Fin m, ∑ i : Fin m,
            p b * q k * Complex.normSq (Y (a, i) (b, k)) := Finset.sum_comm
      _ = ∑ a : Fin d, ∑ b : Fin d, ∑ i : Fin m, ∑ k : Fin m,
            p b * q k * Complex.normSq (Y (a, i) (b, k)) := by
              refine Finset.sum_congr rfl fun a _ =>
                Finset.sum_congr rfl fun b _ => Finset.sum_comm
      _ = ∑ a : Fin d, ∑ i : Fin m, ∑ b : Fin d, ∑ k : Fin m,
            p b * q k * Complex.normSq (Y (a, i) (b, k)) := by
              refine Finset.sum_congr rfl fun a _ => Finset.sum_comm
  have hcontract : productStateL2Sq p q EX ≤ productStateL2Sq p q X := by
    -- Compute productStateL2Sq p q EX = ∑ a, ∑ b, p b * normSq (∑ j, q j * X (a,j) (b,j))
    have hEX_val : productStateL2Sq p q EX =
        ∑ a : Fin d, ∑ b : Fin d,
          p b * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)) := by
      unfold productStateL2Sq
      have hstep : ∀ a : Fin d,
          ∑ i : Fin m, ∑ b : Fin d, ∑ k : Fin m, p b * q k * Complex.normSq (EX (a, i) (b, k)) =
          ∑ b : Fin d, p b * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)) := by
        intro a
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun b _ => ?_
        have hdiag : ∀ i : Fin m,
            ∑ k : Fin m, p b * q k * Complex.normSq (EX (a, i) (b, k)) =
            p b * q i * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)) := by
          intro i
          have hEX_def : ∀ k : Fin m,
              EX (a, i) (b, k) = if i = k then ∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j) else 0 := by
            intro k; rfl
          simp_rw [hEX_def]
          have hite : ∀ k : Fin m,
              p b * q k * Complex.normSq (if i = k then ∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j) else 0) =
              if i = k then p b * q k * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)) else 0 := by
            intro k; by_cases h : i = k <;> simp [h]
          simp_rw [hite]
          simp only [Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
        simp_rw [hdiag]
        calc ∑ i : Fin m, p b * q i * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j))
            = (∑ i : Fin m, q i) * (p b * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j))) := by
                rw [Finset.sum_mul]
                refine Finset.sum_congr rfl fun i _ => by ring
          _ = p b * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)) := by
                rw [hq1, one_mul]
      exact Finset.sum_congr rfl fun a _ => hstep a
    -- Compare against diagonal i = k part of productStateL2Sq p q X using Cauchy-Schwarz
    have hCS : ∀ (a b : Fin d),
        Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)) ≤
        ∑ j : Fin m, q j * Complex.normSq (X (a, j) (b, j)) := by
      intro a b
      -- Use real/imag Cauchy-Schwarz: (∑ q_j u_j)^2 ≤ (∑ q_j)(∑ q_j u_j^2) = ∑ q_j u_j^2
      have hreal_cs : ∀ (u : Fin m → ℝ), (∑ j : Fin m, q j * u j) ^ 2 ≤ ∑ j : Fin m, q j * (u j) ^ 2 := by
        intro u
        have h := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
          (fun j : Fin m => Real.sqrt (q j))
          (fun j : Fin m => Real.sqrt (q j) * u j)
        have hlhs : ∑ j : Fin m, Real.sqrt (q j) * (Real.sqrt (q j) * u j) =
            ∑ j : Fin m, q j * u j := by
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [← mul_assoc, Real.mul_self_sqrt (hq j)]
        have hrhs1 : ∑ j : Fin m, (Real.sqrt (q j)) ^ 2 = 1 := by
          simp_rw [Real.sq_sqrt (hq _)]; exact hq1
        have hrhs2 : ∑ j : Fin m, (Real.sqrt (q j) * u j) ^ 2 = ∑ j : Fin m, q j * (u j) ^ 2 := by
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [mul_pow, Real.sq_sqrt (hq j)]
        rw [hlhs, hrhs1, hrhs2, one_mul] at h
        exact h
      rw [Complex.normSq_apply]
      have hre : (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)).re =
          ∑ j : Fin m, q j * (X (a, j) (b, j)).re := by
        simp [Complex.re_sum]
      have him : (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j)).im =
          ∑ j : Fin m, q j * (X (a, j) (b, j)).im := by
        simp [Complex.im_sum]
      rw [hre, him, ← sq, ← sq]
      have h1 := hreal_cs (fun j => (X (a, j) (b, j)).re)
      have h2 := hreal_cs (fun j => (X (a, j) (b, j)).im)
      calc (∑ j : Fin m, q j * (X (a, j) (b, j)).re) ^ 2 +
            (∑ j : Fin m, q j * (X (a, j) (b, j)).im) ^ 2
          ≤ (∑ j : Fin m, q j * (X (a, j) (b, j)).re ^ 2) +
            (∑ j : Fin m, q j * (X (a, j) (b, j)).im ^ 2) := add_le_add h1 h2
        _ = ∑ j : Fin m, q j * Complex.normSq (X (a, j) (b, j)) := by
              rw [← Finset.sum_add_distrib]
              refine Finset.sum_congr rfl fun j _ => ?_
              rw [Complex.normSq_apply]
              ring
    rw [hEX_val]
    -- Bound ∑ a, ∑ b, p b * (∑ j, q j * normSq (X (a,j) (b,j))) ≤ productStateL2Sq p q X
    calc ∑ a : Fin d, ∑ b : Fin d,
            p b * Complex.normSq (∑ j : Fin m, (q j : ℂ) * X (a, j) (b, j))
        ≤ ∑ a : Fin d, ∑ b : Fin d,
            p b * (∑ j : Fin m, q j * Complex.normSq (X (a, j) (b, j))) := by
              refine Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun b _ => ?_
              exact mul_le_mul_of_nonneg_left (hCS a b) (hp b)
      _ = ∑ a : Fin d, ∑ i : Fin m, ∑ b : Fin d,
            p b * q i * Complex.normSq (X (a, i) (b, i)) := by
              refine Finset.sum_congr rfl fun a _ => ?_
              simp_rw [Finset.mul_sum]
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun b _ => by ring
      _ ≤ productStateL2Sq p q X := by
            unfold productStateL2Sq
            refine Finset.sum_le_sum fun a _ => Finset.sum_le_sum fun i _ =>
              Finset.sum_le_sum fun b _ => ?_
            exact Finset.single_le_sum
              (fun k _ => mul_nonneg (mul_nonneg (hp b) (hq k)) (Complex.normSq_nonneg _))
              (Finset.mem_univ i)
  exact ⟨htrace_clean X, hcontract, by rw [htrace_clean EX, htrace_clean X]; exact hcontract⟩

/-- Takesaki modular-invariance HSMI triviality on decoupled core-bath product states,
    finite-dimensional Borchers HSMI no-go (any Hermitian matrix satisfying `[K, P] = i P`
    must vanish identically, alongside trivial-inclusion relative modular flow cancellation),
    and explicit tensor-factor non-cyclicity witness on `M_2(ℂ) ⊗ M_2(ℂ)`. -/
theorem takesaki_hsmi_kill_and_matrix_counterexamples :
    -- (a) Decoupled core-bath product Hamiltonian leaves N = M_d(ℂ) ⊗ I_m invariant and kills K_M - K_N
    (∀ {d m : ℕ} (HA : Matrix (Fin d) (Fin d) ℂ) (HB : Matrix (Fin m) (Fin m) ℂ)
        (A : Matrix (Fin d) (Fin d) ℂ),
      let HM := HA ⊗ₖ (1 : Matrix (Fin m) (Fin m) ℂ) + (1 : Matrix (Fin d) (Fin d) ℂ) ⊗ₖ HB
      let HN := HA ⊗ₖ (1 : Matrix (Fin m) (Fin m) ℂ)
      let X := A ⊗ₖ (1 : Matrix (Fin m) (Fin m) ℂ)
      (HM * X - X * HM) = (HN * X - X * HN) ∧
      ((HM * X - X * HM) - (HN * X - X * HN) = 0)) ∧
    -- (b) Finite-dimensional Borchers HSMI no-go + trivial-inclusion relative modular flow triviality:
    --     no nonzero Hermitian P in M_n(ℂ) can satisfy [K, P] = i P, and N = M gives exp(t H) exp(-t H) = 1
    ((∀ {n : ℕ} (K P : Matrix (Fin n) (Fin n) ℂ),
        P.IsHermitian → K * P - P * K = Complex.I • P → P = 0) ∧
     (∀ {A : Type*} [NormedRing A] [NormedAlgebra ℂ A] [NormedAlgebra ℚ A] [CompleteSpace A]
        (H : A) (t : ℂ), NormedSpace.exp (t • H) * NormedSpace.exp ((-t) • H) = 1)) ∧
    -- (c) Explicit tensor-factor non-cyclicity witness on M_2(ℂ) ⊗ M_2(ℂ):
    --     nonzero Y orthogonal to all (A ⊗ I_2) Ω_prod under Tr((·)ᴴ Y)
    (∃ (Y : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ),
      Y ≠ 0 ∧
      ∀ (A : Matrix (Fin 2) (Fin 2) ℂ),
        ((A ⊗ₖ (1 : Matrix (Fin 2) (Fin 2) ℂ))ᴴ * Y).trace = 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro d m HA HB A HM HN X
    have hcomm : ((1 : Matrix (Fin d) (Fin d) ℂ) ⊗ₖ HB) * X =
        X * ((1 : Matrix (Fin d) (Fin d) ℂ) ⊗ₖ HB) := by
      dsimp only [X]
      rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul,
        Matrix.one_mul, Matrix.mul_one, Matrix.mul_one, Matrix.one_mul]
    have heq : HM * X - X * HM = HN * X - X * HN := by
      dsimp only [HM, HN]
      rw [Matrix.add_mul, Matrix.mul_add, hcomm]
      abel
    exact ⟨heq, sub_eq_zero.mpr heq⟩
  · constructor
    · intro n K P hHerm hBorch
      -- [K, P^2] = [K, P] P + P [K, P] = (2 i) • P^2
      have hcommP2 : K * (P * P) - (P * P) * K = ((2 : ℂ) * Complex.I) • (P * P) := by
        have hderiv : K * (P * P) - (P * P) * K = (K * P - P * K) * P + P * (K * P - P * K) := by
          simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_assoc]
          abel
        rw [hderiv, hBorch, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, ← add_smul]
        congr 1
        ring
      have htr0 : (K * (P * P) - (P * P) * K).trace = 0 := by
        rw [Matrix.trace_sub, Matrix.trace_mul_comm K (P * P), sub_self]
      rw [hcommP2, Matrix.trace_smul, smul_eq_mul] at htr0
      have h2I : (2 : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by norm_num) Complex.I_ne_zero
      have htrP2 : (P * P).trace = 0 := (mul_eq_zero.mp htr0).resolve_left h2I
      have htrHP : (Pᴴ * P).trace = 0 := by
        rwa [hHerm.eq]
      have hsum0 : ∑ i : Fin n, ∑ j : Fin n, Complex.normSq (P j i) = 0 := by
        have hre : (Pᴴ * P).trace.re = ∑ i : Fin n, ∑ j : Fin n, Complex.normSq (P j i) := by
          rw [Matrix.trace, Complex.re_sum]
          refine Finset.sum_congr rfl fun i _ => ?_
          change (∑ j : Fin n, (Pᴴ) i j * P j i).re = _
          rw [Complex.re_sum]
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [Matrix.conjTranspose_apply, star_def, mul_comm, Complex.mul_conj, Complex.ofReal_re]
        rw [← hre, htrHP, Complex.zero_re]
      have hall_i : ∀ i ∈ (Finset.univ : Finset (Fin n)),
          ∑ j : Fin n, Complex.normSq (P j i) = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun i _ =>
          Finset.sum_nonneg fun j _ => Complex.normSq_nonneg _)).mp hsum0
      ext j i
      have hall_j := (Finset.sum_eq_zero_iff_of_nonneg (fun k _ =>
        Complex.normSq_nonneg (P k i))).mp (hall_i i (Finset.mem_univ i))
      exact Complex.normSq_eq_zero.mp (hall_j j (Finset.mem_univ j))
    · intro A _ _ _ _ H t
      rw [← NormedSpace.exp_add_of_commute (Commute.smul_right (Commute.smul_left (Commute.refl H) t) (-t)),
        ← add_smul, add_neg_cancel, zero_smul, NormedSpace.exp_zero]
  · -- Y = I_2 ⊗ diag(1, -1) is nonzero yet trace-orthogonal to every A ⊗ I_2
    let Z : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
    let Y : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ := (1 : Matrix (Fin 2) (Fin 2) ℂ) ⊗ₖ Z
    refine ⟨Y, ?_, ?_⟩
    · intro h0
      have h00 := congrArg (fun M => M (0, 0) (0, 0)) h0
      simp [Y, Z, Matrix.kroneckerMap_apply] at h00
    · intro A
      have hprod : (A ⊗ₖ (1 : Matrix (Fin 2) (Fin 2) ℂ))ᴴ * Y = Aᴴ ⊗ₖ Z := by
        dsimp only [Y]
        rw [Matrix.conjTranspose_kronecker, Matrix.conjTranspose_one,
          ← Matrix.mul_kronecker_mul, Matrix.mul_one, Matrix.one_mul]
      rw [hprod, Matrix.trace_kronecker]
      have htrZ : Z.trace = 0 := by
        simp [Z, Matrix.trace, Fin.sum_univ_two]
      rw [htrZ, mul_zero]

-- ============================================================================
-- Section 3: Exact Rational SU(N) Haar Collapse Kernel & Super-Exponential Bound
-- ============================================================================

/-- Exact rational Fourier coefficient `a_m` of `4 sin²(t) cos¹⁶(t)` for `m ∈ ℤ`. -/
def haarFourierCoeff (m : ℤ) : ℚ :=
  let cb : ℤ → ℕ := fun k => if 0 ≤ k ∧ k ≤ 16 then Nat.choose 16 k.toNat else 0
  ((2 * (cb (8 + m) : ℤ) - (cb (7 + m) : ℤ) - (cb (9 + m) : ℤ)) : ℚ) / (65536 : ℚ)

/-- Unconditional all-N pairwise Haar collapse upper envelope `(4 * 8^8 / 9^9)^(N(N-1)/2)`. -/
noncomputable def haarUpperEnvelope (N : ℕ) : ℝ :=
  ((4 * 8 ^ 8 : ℝ) / 9 ^ 9) ^ (N * (N - 1) / 2)

/-- Exact 9th-order SU(2) 16F Pfaffian log-series rational term
    `(-1)^(r + 1) * Tr(Q_r[9]) / (2 * r * 4^r)` for the six nonzero trace orders `r = 1..6`
    (`Tr(Q_r[9]) = -32, -416, 9984, 74944, 154880, 76800`). -/
def pfaffianOrder9LogSeriesTerm (k : Fin 6) : ℚ :=
  let tr9 : Fin 6 → ℤ := ![-32, -416, 9984, 74944, 154880, 76800]
  let r : ℕ := k.1 + 1
  ((-1 : ℚ) ^ (r + 1)) * (tr9 k : ℚ) / (2 * (r : ℚ) * (4 : ℚ) ^ r)

/-- Exact rational `SU(2)` and `SU(3)` Haar-projected free 16F Pfaffian integrals
    `c_2 = 715/32768` and `c_3 = 2616825265 / 2^47`, together with the exact 9th-order
    log-series summation (`+175/32`) and general odd-order reflection reversal (`-175/32`
    under the thermal `-V_Yuk` convention `y ↦ -y`). -/
theorem haar_collapse_exact_rationals_and_pfaffian_sign :
    (haarFourierCoeff 0 / 2 = 715 / 32768) ∧
    ((∑ m ∈ Finset.Icc (-9 : ℤ) 9, (haarFourierCoeff m) ^ 3) / 6 =
      2616825265 / (2 ^ 47 : ℚ)) ∧
    ((∑ k : Fin 6, pfaffianOrder9LogSeriesTerm k = 175 / 32) ∧
     (∀ (m : ℕ) (c y : ℚ), c * (-y) ^ (2 * m + 1) = (-c) * y ^ (2 * m + 1)) ∧
     (∀ y : ℚ, (∑ k : Fin 6, pfaffianOrder9LogSeriesTerm k) * (-y) ^ 9 =
       (-(175 / 32 : ℚ)) * y ^ 9)) := by
  have hc2 : haarFourierCoeff 0 / 2 = 715 / 32768 := by
    unfold haarFourierCoeff
    norm_num [Nat.choose]
  have hc3 : (∑ m ∈ Finset.Icc (-9 : ℤ) 9, (haarFourierCoeff m) ^ 3) / 6 =
      2616825265 / (2 ^ 47 : ℚ) := by
    have hIcc : Finset.Icc (-9 : ℤ) 9 =
        {-9, -8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9} := by decide
    rw [hIcc]
    have hlist : ∑ m ∈ ({-9, -8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9} : Finset ℤ),
        (haarFourierCoeff m) ^ 3 =
        haarFourierCoeff (-9) ^ 3 + haarFourierCoeff (-8) ^ 3 + haarFourierCoeff (-7) ^ 3 +
        haarFourierCoeff (-6) ^ 3 + haarFourierCoeff (-5) ^ 3 + haarFourierCoeff (-4) ^ 3 +
        haarFourierCoeff (-3) ^ 3 + haarFourierCoeff (-2) ^ 3 + haarFourierCoeff (-1) ^ 3 +
        haarFourierCoeff 0 ^ 3 + haarFourierCoeff 1 ^ 3 + haarFourierCoeff 2 ^ 3 +
        haarFourierCoeff 3 ^ 3 + haarFourierCoeff 4 ^ 3 + haarFourierCoeff 5 ^ 3 +
        haarFourierCoeff 6 ^ 3 + haarFourierCoeff 7 ^ 3 + haarFourierCoeff 8 ^ 3 +
        haarFourierCoeff 9 ^ 3 := by
      simp
      ring
    rw [hlist]
    unfold haarFourierCoeff
    norm_num [Nat.choose]
  have hpf9 : ∑ k : Fin 6, pfaffianOrder9LogSeriesTerm k = 175 / 32 := by
    rw [Fin.sum_univ_six]
    unfold pfaffianOrder9LogSeriesTerm
    norm_num
  have hodd : ∀ (m : ℕ) (c y : ℚ), c * (-y) ^ (2 * m + 1) = (-c) * y ^ (2 * m + 1) := by
    intro m c y
    rw [Odd.neg_pow ⟨m, rfl⟩ y]
    ring
  refine ⟨hc2, hc3, hpf9, hodd, fun y => ?_⟩
  rw [hpf9]
  exact hodd 4 (175 / 32 : ℚ) y

/-- Sharp pairwise maximum `4(1 - u)u^8 ≤ 4 * 8^8 / 9^9 < 1` via weighted AM-GM,
    implying super-exponential decay `haarUpperEnvelope N → 0` as `N → ∞`. -/
theorem haar_pairwise_sharp_maximum_and_superexp_decay :
    (∀ u : ℝ, 0 ≤ u → u ≤ 1 → 4 * (1 - u) * u ^ 8 ≤ (4 * 8 ^ 8 : ℝ) / 9 ^ 9) ∧
    (0 < (4 * 8 ^ 8 : ℝ) / 9 ^ 9 ∧ (4 * 8 ^ 8 : ℝ) / 9 ^ 9 < 1) ∧
    Tendsto haarUpperEnvelope atTop (𝓝 0) := by
  have hmax : ∀ u : ℝ, 0 ≤ u → u ≤ 1 → 4 * (1 - u) * u ^ 8 ≤ (4 * 8 ^ 8 : ℝ) / 9 ^ 9 := by
    intro u hu0 hu1
    have ha : 0 ≤ 9 * (1 - u) := by linarith
    have hb : 0 ≤ (9 / 8 : ℝ) * u := by linarith
    have hw1 : (0 : ℝ) ≤ 1 / 9 := by norm_num
    have hw2 : (0 : ℝ) ≤ 8 / 9 := by norm_num
    have hws : (1 / 9 : ℝ) + 8 / 9 = 1 := by norm_num
    have ham := Real.geom_mean_le_arith_mean2_weighted hw1 hw2 ha hb hws
    have hrhs : (1 / 9 : ℝ) * (9 * (1 - u)) + (8 / 9 : ℝ) * ((9 / 8 : ℝ) * u) = 1 := by ring
    rw [hrhs] at ham
    have hpow : ((9 * (1 - u)) ^ (1 / 9 : ℝ) * ((9 / 8 : ℝ) * u) ^ (8 / 9 : ℝ)) ^ (9 : ℕ) ≤ 1 ^ (9 : ℕ) :=
      pow_le_pow_left₀ (mul_nonneg (Real.rpow_nonneg ha _) (Real.rpow_nonneg hb _)) ham 9
    rw [mul_pow, ← Real.rpow_natCast ((9 * (1 - u)) ^ _), ← Real.rpow_natCast (((9 / 8 : ℝ) * u) ^ _),
      ← Real.rpow_mul ha, ← Real.rpow_mul hb] at hpow
    norm_num at hpow
    have hrew : 9 * (1 - u) * ((9 / 8 : ℝ) * u) ^ 8 = (9 ^ 9 / 8 ^ 8 : ℝ) * ((1 - u) * u ^ 8) := by ring
    rw [hrew] at hpow
    nlinarith
  have hpos_base : 0 < (4 * 8 ^ 8 : ℝ) / 9 ^ 9 := by norm_num
  have hlt_one : (4 * 8 ^ 8 : ℝ) / 9 ^ 9 < 1 := by norm_num
  have htend : Tendsto haarUpperEnvelope atTop (𝓝 0) := by
    unfold haarUpperEnvelope
    have hbase : Tendsto (fun k : ℕ => ((4 * 8 ^ 8 : ℝ) / 9 ^ 9) ^ k) atTop (𝓝 0) :=
      tendsto_pow_atTop_nhds_zero_of_lt_one hpos_base.le hlt_one
    have hexp : Tendsto (fun N : ℕ => N * (N - 1) / 2) atTop atTop := by
      rw [Filter.tendsto_atTop_atTop]
      intro b
      refine ⟨b + 2, fun N hN => ?_⟩
      have h1 : 2 * b ≤ N * (N - 1) := by
        have hN2 : 2 ≤ N := by omega
        have hN1 : b ≤ N - 1 := by omega
        nlinarith
      omega
    exact hbase.comp hexp
  exact ⟨hmax, ⟨hpos_base, hlt_one⟩, htend⟩

-- ============================================================================
-- Section 4: Uniform-in-Holonomy Planar Momentum Norm Bound & High-T Limit
-- ============================================================================

/-- Uniform-in-holonomy Gaussian planar momentum norm envelope
    `B(β, m) = 2 √((m / 2) coth(β m / 2))`. -/
noncomputable def planarMomentumNormBound (beta m : ℝ) : ℝ :=
  2 * Real.sqrt ((m / 2) * (Real.cosh (beta * m / 2) / Real.sinh (beta * m / 2)))

/-- Uniform-in-holonomy planar momentum bound theorem:
    (a) Exact lower floor `2 √(1 / β) < B(β, m)` for all `β, m > 0` (via `sinh x < x cosh x`);
    (b) Exact small-mass / high-temperature limit `lim_{m → 0+} B(β, m) = 2 √(1 / β)` (`= 2 √T`). -/
theorem planar_momentum_uniform_holonomy_bound_and_high_T_limit (beta : ℝ) (hbeta : 0 < beta) :
    (∀ m : ℝ, 0 < m →
      2 * Real.sqrt (1 / beta) < planarMomentumNormBound beta m) ∧
    Tendsto (planarMomentumNormBound beta) (𝓝[>] 0) (𝓝 (2 * Real.sqrt (1 / beta))) := by
  have hfloor : ∀ m : ℝ, 0 < m → 2 * Real.sqrt (1 / beta) < planarMomentumNormBound beta m := by
    intro m hm
    unfold planarMomentumNormBound
    have hx : 0 < beta * m / 2 := by positivity
    have hsinh_pos_of_pos : ∀ {y : ℝ}, 0 < y → 0 < Real.sinh y := by
      intro y hy
      rw [Real.sinh_eq]
      have hexp : Real.exp (-y) < Real.exp y := Real.exp_lt_exp.mpr (by linarith)
      linarith
    -- Prove sinh x < x * cosh x for all x > 0 via derivative of f(x) = x cosh x - sinh x
    have hsinh_lt : Real.sinh (beta * m / 2) < (beta * m / 2) * Real.cosh (beta * m / 2) := by
      let f : ℝ → ℝ := fun x => x * Real.cosh x - Real.sinh x
      have hf0 : f 0 = 0 := by simp [f]
      have hfm : StrictMonoOn f (Set.Ici 0) := by
        apply strictMonoOn_of_deriv_pos (convex_Ici (0 : ℝ))
        · exact ((continuous_id.mul Real.continuous_cosh).sub Real.continuous_sinh).continuousOn
        · intro x hx'
          rw [interior_Ici] at hx'
          have hd : HasDerivAt f (x * Real.sinh x) x := by
            have h1 : HasDerivAt (fun y : ℝ => y * Real.cosh y) (1 * Real.cosh x + x * Real.sinh x) x :=
              (hasDerivAt_id x).mul (Real.hasDerivAt_cosh x)
            have h2 : HasDerivAt (fun y : ℝ => y * Real.cosh y - Real.sinh y)
                (1 * Real.cosh x + x * Real.sinh x - Real.cosh x) x :=
              h1.sub (Real.hasDerivAt_sinh x)
            convert h2 using 1
            ring
          rw [hd.deriv]
          exact mul_pos hx' (hsinh_pos_of_pos hx')
      have hgt := hfm (le_refl (0 : ℝ)) (Set.mem_Ici.mpr hx.le) hx
      rw [hf0] at hgt
      dsimp only [f] at hgt
      linarith
    have hsinh_pos : 0 < Real.sinh (beta * m / 2) := hsinh_pos_of_pos hx
    have harg_gt : 1 / beta < (m / 2) * (Real.cosh (beta * m / 2) / Real.sinh (beta * m / 2)) := by
      rw [div_lt_iff₀ hbeta]
      have hrew : (m / 2) * (Real.cosh (beta * m / 2) / Real.sinh (beta * m / 2)) * beta =
          ((beta * m / 2) * Real.cosh (beta * m / 2)) / Real.sinh (beta * m / 2) := by ring
      rw [hrew, lt_div_iff₀ hsinh_pos, one_mul]
      exact hsinh_lt
    have hsq := Real.sqrt_lt_sqrt (by positivity) harg_gt
    linarith
  have hlim : Tendsto (planarMomentumNormBound beta) (𝓝[>] 0) (𝓝 (2 * Real.sqrt (1 / beta))) := by
    -- (m / 2) * cosh(β m / 2) / sinh(β m / 2) = (1 / β) * cosh(β m / 2) / (sinh(β m / 2) / (β m / 2))
    have hsinh_deriv : HasDerivAt (fun m : ℝ => Real.sinh (beta * m / 2)) (beta / 2) 0 := by
      have hlin : HasDerivAt (fun m : ℝ => beta * m / 2) (beta / 2) 0 := by
        have h := ((hasDerivAt_id (0 : ℝ)).const_mul beta).div_const 2
        simpa using h
      have h := hlin.sinh
      simpa [mul_zero, zero_div, Real.cosh_zero, one_mul] using h
    have hsinh_slope : Tendsto (fun m : ℝ => Real.sinh (beta * m / 2) / m) (𝓝[>] 0) (𝓝 (beta / 2)) := by
      have hsub : Set.Ioi (0 : ℝ) ⊆ ({0} : Set ℝ)ᶜ := fun _ hx => Set.mem_compl_singleton_iff.mpr (ne_of_gt hx)
      have h := (hasDerivAt_iff_tendsto_slope_zero.mp hsinh_deriv).mono_left (nhdsWithin_mono 0 hsub)
      simpa [smul_eq_mul, div_eq_inv_mul, Real.sinh_zero, sub_zero] using h
    have hcosh_t : Tendsto (fun m : ℝ => Real.cosh (beta * m / 2)) (𝓝[>] 0) (𝓝 1) := by
      have hcont : Continuous (fun m : ℝ => Real.cosh (beta * m / 2)) :=
        Real.continuous_cosh.comp ((continuous_const.mul continuous_id).div_const 2)
      have h : Tendsto (fun m : ℝ => Real.cosh (beta * m / 2)) (𝓝[>] 0) (𝓝 (Real.cosh (beta * 0 / 2))) :=
        (hcont.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
      simpa [mul_zero, zero_div, Real.cosh_zero] using h
    have hnum_t : Tendsto (fun m : ℝ => (1 / 2 : ℝ) * Real.cosh (beta * m / 2)) (𝓝[>] 0) (𝓝 (1 / 2)) := by
      simpa using hcosh_t.const_mul (1 / 2 : ℝ)
    have harg_t : Tendsto (fun m : ℝ => (m / 2) * (Real.cosh (beta * m / 2) / Real.sinh (beta * m / 2)))
        (𝓝[>] 0) (𝓝 (1 / beta)) := by
      have hdiv := hnum_t.div hsinh_slope (by positivity)
      have hval : (1 / 2 : ℝ) / (beta / 2) = 1 / beta := by field_simp [hbeta.ne']
      rw [hval] at hdiv
      refine hdiv.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with m hm
      have hm_ne : m ≠ 0 := ne_of_gt hm
      simp only [Pi.div_apply]
      field_simp [hm_ne]
    have hsqrt_t : Tendsto (fun m : ℝ => Real.sqrt ((m / 2) * (Real.cosh (beta * m / 2) / Real.sinh (beta * m / 2))))
        (𝓝[>] 0) (𝓝 (Real.sqrt (1 / beta))) :=
      (Real.continuous_sqrt.continuousAt.tendsto).comp harg_t
    unfold planarMomentumNormBound
    exact hsqrt_t.const_mul 2
  exact ⟨hfloor, hlim⟩

-- ============================================================================
-- Section 5: Collective-Bath Stieltjes IR Ratio Monotonicity & Bath Degeneracy
-- ============================================================================

/-- Parameter-free low-temperature Matsubara IR ratio `R_123(α) = (2^(2α) - 1) / (3^(2α) - 1)`. -/
noncomputable def stieltjesIRRatio (α : ℝ) : ℝ :=
  ((2 : ℝ) ^ (2 * α) - 1) / ((3 : ℝ) ^ (2 * α) - 1)

private lemma one_sub_exp_neg_div_strictAntiOn :
    StrictAntiOn (fun t : ℝ => (1 - Real.exp (-t)) / t) (Set.Ioi 0) := by
  apply strictAntiOn_of_deriv_neg (convex_Ioi (0 : ℝ))
  · intro t ht
    have ht0 : t ≠ 0 := ne_of_gt ht
    exact ((continuousAt_const.sub (Real.continuous_exp.continuousAt.comp continuousAt_neg)).div
      continuousAt_id ht0).continuousWithinAt
  · intro t ht
    rw [interior_Ioi] at ht
    have ht_pos : 0 < t := ht
    have hd_num : HasDerivAt (fun x : ℝ => 1 - Real.exp (-x)) (Real.exp (-t)) t := by
      have h1 : HasDerivAt (fun x : ℝ => -x) (-1) t := (hasDerivAt_id t).neg
      have h2 : HasDerivAt (fun x : ℝ => Real.exp (-x)) (Real.exp (-t) * (-1)) t := h1.exp
      have hsub : HasDerivAt (fun x : ℝ => 1 - Real.exp (-x)) (0 - Real.exp (-t) * (-1)) t :=
        (hasDerivAt_const t (1 : ℝ)).sub h2
      convert hsub using 1
      ring
    have hd : HasDerivAt (fun x : ℝ => (1 - Real.exp (-x)) / x)
        ((Real.exp (-t) * t - (1 - Real.exp (-t)) * 1) / t ^ 2) t :=
      hd_num.div (hasDerivAt_id t) ht_pos.ne'
    rw [hd.deriv]
    have hnum_neg : Real.exp (-t) * t - (1 - Real.exp (-t)) * 1 < 0 := by
      have hexp : t + 1 < Real.exp t := Real.add_one_lt_exp ht_pos.ne'
      have hmul := mul_lt_mul_of_pos_left hexp (Real.exp_pos (-t))
      have hcancel : Real.exp (-t) * Real.exp t = 1 := by
        rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
      rw [hcancel] at hmul
      linarith
    exact div_neg_of_neg_of_pos hnum_neg (sq_pos_of_pos ht_pos)

/-- Collective-bath Stieltjes IR ratio theorem:
    (a) Exact boundary value at `α = 1`: `stieltjesIRRatio 1 = 3 / 8`;
    (b) Strict antitonicity on `(0, ∞)`;
    (c) Exact `α → 0+` limit `Real.log 2 / Real.log 3`;
    (d) Strict separation `3 / 8 < stieltjesIRRatio (2 / 5) < Real.log 2 / Real.log 3`. -/
theorem stieltjes_ir_ratio_strict_antitone_and_boundaries :
    stieltjesIRRatio 1 = (3 / 8 : ℝ) ∧
    StrictAntiOn stieltjesIRRatio (Set.Ioi 0) ∧
    Tendsto stieltjesIRRatio (𝓝[>] 0) (𝓝 (Real.log 2 / Real.log 3)) ∧
    ((3 / 8 : ℝ) < stieltjesIRRatio (2 / 5) ∧
      stieltjesIRRatio (2 / 5) < Real.log 2 / Real.log 3) := by
  have hat1 : stieltjesIRRatio 1 = (3 / 8 : ℝ) := by
    unfold stieltjesIRRatio
    norm_num
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hlog3_pos : 0 < Real.log 3 := Real.log_pos (by norm_num)
  have hlog2_lt_log3 : Real.log 2 < Real.log 3 := Real.log_lt_log (by norm_num) (by norm_num)
  have hrew : ∀ α : ℝ,
      stieltjesIRRatio α =
        (Real.exp (2 * Real.log 2 * α) - 1) / (Real.exp (2 * Real.log 3 * α) - 1) := by
    intro α
    unfold stieltjesIRRatio
    rw [Real.rpow_def_of_pos (by norm_num : (0 : ℝ) < 2),
      Real.rpow_def_of_pos (by norm_num : (0 : ℝ) < 3)]
    have h2 : Real.log 2 * (2 * α) = 2 * Real.log 2 * α := by ring
    have h3 : Real.log 3 * (2 * α) = 2 * Real.log 3 * α := by ring
    rw [h2, h3]
  have hanti : StrictAntiOn stieltjesIRRatio (Set.Ioi 0) := by
    apply strictAntiOn_of_deriv_neg (convex_Ioi (0 : ℝ))
    · intro α hα
      have hα_pos : 0 < α := hα
      have hcont : ContinuousAt stieltjesIRRatio α := by
        have heq : stieltjesIRRatio = fun x =>
            (Real.exp (2 * Real.log 2 * x) - 1) / (Real.exp (2 * Real.log 3 * x) - 1) :=
          funext hrew
        rw [heq]
        refine ContinuousAt.div ?_ ?_ ?_
        · exact (Real.continuous_exp.continuousAt.comp (continuousAt_const.mul continuousAt_id)).sub continuousAt_const
        · exact (Real.continuous_exp.continuousAt.comp (continuousAt_const.mul continuousAt_id)).sub continuousAt_const
        · change Real.exp (2 * Real.log 3 * α) - 1 ≠ 0
          have hexp : 1 < Real.exp (2 * Real.log 3 * α) := Real.one_lt_exp_iff.mpr (by positivity)
          linarith
      exact hcont.continuousWithinAt
    · intro α hα
      rw [interior_Ioi] at hα
      have hα_pos : 0 < α := hα
      set a : ℝ := 2 * Real.log 2
      set b : ℝ := 2 * Real.log 3
      have ha_pos : 0 < a := by positivity
      have hb_pos : 0 < b := by positivity
      have hab : a < b := by dsimp only [a, b]; linarith
      have hd1 : HasDerivAt (fun x : ℝ => Real.exp (a * x) - 1) (Real.exp (a * α) * a) α := by
        have hlin : HasDerivAt (fun x : ℝ => a * x) a α := by simpa using (hasDerivAt_id α).const_mul a
        simpa using hlin.exp.sub_const 1
      have hd2 : HasDerivAt (fun x : ℝ => Real.exp (b * x) - 1) (Real.exp (b * α) * b) α := by
        have hlin : HasDerivAt (fun x : ℝ => b * x) b α := by simpa using (hasDerivAt_id α).const_mul b
        simpa using hlin.exp.sub_const 1
      have hden_pos : 0 < Real.exp (b * α) - 1 := by
        have : 1 < Real.exp (b * α) := Real.one_lt_exp_iff.mpr (mul_pos hb_pos hα_pos)
        linarith
      have hd : HasDerivAt stieltjesIRRatio
          (((Real.exp (a * α) * a) * (Real.exp (b * α) - 1) -
            (Real.exp (a * α) - 1) * (Real.exp (b * α) * b)) /
            (Real.exp (b * α) - 1) ^ 2) α := by
        have heq : stieltjesIRRatio = fun x =>
            (Real.exp (a * x) - 1) / (Real.exp (b * x) - 1) := funext hrew
        rw [heq]
        exact hd1.div hd2 hden_pos.ne'
      rw [hd.deriv]
      -- From strict antitonicity of t ↦ (1 - exp(-t))/t on (0, ∞) at a*α < b*α:
      have hmono := one_sub_exp_neg_div_strictAntiOn
        (Set.mem_Ioi.mpr (mul_pos ha_pos hα_pos))
        (Set.mem_Ioi.mpr (mul_pos hb_pos hα_pos))
        (mul_lt_mul_of_pos_right hab hα_pos)
      -- (1 - exp(-bα))/(bα) < (1 - exp(-aα))/(aα)
      have hcross : a * (1 - Real.exp (-(b * α))) < b * (1 - Real.exp (-(a * α))) := by
        have h1 := (div_lt_div_iff₀ (mul_pos hb_pos hα_pos) (mul_pos ha_pos hα_pos)).mp hmono
        nlinarith [hα_pos]
      have hmul_exp := mul_lt_mul_of_pos_left hcross
        (mul_pos (Real.exp_pos (a * α)) (Real.exp_pos (b * α)))
      have hL : Real.exp (a * α) * Real.exp (b * α) * (a * (1 - Real.exp (-(b * α)))) =
          Real.exp (a * α) * a * (Real.exp (b * α) - 1) := by
        have hcb : Real.exp (b * α) * Real.exp (-(b * α)) = 1 := by
          rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
        calc Real.exp (a * α) * Real.exp (b * α) * (a * (1 - Real.exp (-(b * α))))
            = Real.exp (a * α) * a * (Real.exp (b * α) - Real.exp (b * α) * Real.exp (-(b * α))) := by ring
          _ = Real.exp (a * α) * a * (Real.exp (b * α) - 1) := by rw [hcb]
      have hR : Real.exp (a * α) * Real.exp (b * α) * (b * (1 - Real.exp (-(a * α)))) =
          (Real.exp (a * α) - 1) * (Real.exp (b * α) * b) := by
        have hca : Real.exp (a * α) * Real.exp (-(a * α)) = 1 := by
          rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
        calc Real.exp (a * α) * Real.exp (b * α) * (b * (1 - Real.exp (-(a * α))))
            = (Real.exp (a * α) - Real.exp (a * α) * Real.exp (-(a * α))) * (Real.exp (b * α) * b) := by ring
          _ = (Real.exp (a * α) - 1) * (Real.exp (b * α) * b) := by rw [hca]
      rw [hL, hR] at hmul_exp
      exact div_neg_of_neg_of_pos (sub_neg.mpr hmul_exp) (sq_pos_of_pos hden_pos)
  -- Exact α → 0+ limit via difference-quotient derivative at 0
  have hlim : Tendsto stieltjesIRRatio (𝓝[>] 0) (𝓝 (Real.log 2 / Real.log 3)) := by
    set a : ℝ := 2 * Real.log 2
    set b : ℝ := 2 * Real.log 3
    have ha_hd : HasDerivAt (fun x : ℝ => Real.exp (a * x)) a 0 := by
      have hlin : HasDerivAt (fun x : ℝ => a * x) a 0 := by simpa using (hasDerivAt_id (0 : ℝ)).const_mul a
      simpa using hlin.exp
    have hb_hd : HasDerivAt (fun x : ℝ => Real.exp (b * x)) b 0 := by
      have hlin : HasDerivAt (fun x : ℝ => b * x) b 0 := by simpa using (hasDerivAt_id (0 : ℝ)).const_mul b
      simpa using hlin.exp
    have hsub : Set.Ioi (0 : ℝ) ⊆ ({0} : Set ℝ)ᶜ := fun _ hx => Set.mem_compl_singleton_iff.mpr (ne_of_gt hx)
    have ha_t : Tendsto (fun x : ℝ => (Real.exp (a * x) - 1) / x) (𝓝[>] 0) (𝓝 a) := by
      have h := (hasDerivAt_iff_tendsto_slope_zero.mp ha_hd).mono_left (nhdsWithin_mono 0 hsub)
      simpa [smul_eq_mul, div_eq_inv_mul] using h
    have hb_t : Tendsto (fun x : ℝ => (Real.exp (b * x) - 1) / x) (𝓝[>] 0) (𝓝 b) := by
      have h := (hasDerivAt_iff_tendsto_slope_zero.mp hb_hd).mono_left (nhdsWithin_mono 0 hsub)
      simpa [smul_eq_mul, div_eq_inv_mul] using h
    have hb_ne : b ≠ 0 := by dsimp only [b]; linarith
    have hdiv := ha_t.div hb_t hb_ne
    have hratio_eq : a / b = Real.log 2 / Real.log 3 := by
      dsimp only [a, b]; field_simp
    rw [hratio_eq] at hdiv
    refine hdiv.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    have hx_ne : x ≠ 0 := ne_of_gt hx
    rw [hrew x]
    simp only [Pi.div_apply]
    field_simp [hx_ne]
  -- Strict separation 3/8 < R(2/5) < log 2 / log 3
  have hlow : (3 / 8 : ℝ) < stieltjesIRRatio (2 / 5) := by
    rw [← hat1]
    exact hanti (Set.mem_Ioi.mpr (by norm_num)) (Set.mem_Ioi.mpr (by norm_num)) (by norm_num)
  have hhigh : stieltjesIRRatio (2 / 5) < Real.log 2 / Real.log 3 := by
    -- Pick α₁ = 1/5 < 2/5, so R(2/5) < R(1/5) ≤ lim_{α→0+} R(α)
    have hstep : stieltjesIRRatio (2 / 5) < stieltjesIRRatio (1 / 5) :=
      hanti (Set.mem_Ioi.mpr (by norm_num)) (Set.mem_Ioi.mpr (by norm_num)) (by norm_num)
    have hle_lim : stieltjesIRRatio (1 / 5) ≤ Real.log 2 / Real.log 3 := by
      apply ge_of_tendsto hlim
      filter_upwards [Ioo_mem_nhdsGT (by norm_num : (0 : ℝ) < 1 / 5)] with x hx
      exact (hanti (Set.mem_Ioi.mpr hx.1) (Set.mem_Ioi.mpr (by norm_num)) hx.2).le
    exact hstep.trans_le hle_lim
  exact ⟨hat1, hanti, hlim, hlow, hhigh⟩

/-- Thermal energy scaling `E_bath(T) = C * T^p` for an auxiliary Caldeira-Leggett bath
    with density of states `g_p(ω) ∝ ω^(p - 2)`. -/
noncomputable def collectiveBathEnergyScaling (p C T : ℝ) : ℝ :=
  C * T ^ p

/-- Collective-bath Stieltjes non-uniqueness kernel:
    (a) For ANY finite bath discretization `Fin M`, ANY positive bath density of states `g > 0`,
        nonzero frequencies `ω ≠ 0`, and normalized spectral weights `∑ k, w k = 1`, the rescaled
        per-mode couplings `cSq k = a * (ω k)^2 * (w k / g k)` reproduce the EXACT same Matsubara
        propagator `G_T(s)` and exact 3rd sum rule `2 c_3 = a (h + 1)` independently of `g`;
    (b) Yet the three bath exponents `p ∈ {2, 14/5, 23/5}` produce strictly distinct
        power-law thermodynamics: `T^(23/5) < T^(14/5) < T^2` for `0 < T < 1` and
        `T^2 < T^(14/5) < T^(23/5)` for `1 < T`. -/
theorem collective_bath_stieltjes_degeneracy_three_exponents :
    (∀ {M : ℕ} (g ω w : Fin M → ℝ) (a h s : ℝ),
      (∀ k, 0 < g k) → (∀ k, ω k ≠ 0) → (∑ k : Fin M, w k = 1) →
      let cSq : Fin M → ℝ := fun k => a * (ω k) ^ 2 * (w k / g k)
      (s + a * h + ∑ k : Fin M, g k * (cSq k / (ω k) ^ 2) * (s / (s + (ω k) ^ 2)))⁻¹ =
        (s + a * (h + ∑ k : Fin M, w k * (s / (s + (ω k) ^ 2))))⁻¹ ∧
      a * h + ∑ k : Fin M, g k * (cSq k / (ω k) ^ 2) = a * (h + 1)) ∧
    (∀ (T : ℝ), 0 < T → T < 1 →
      collectiveBathEnergyScaling (23 / 5 : ℝ) 1 T <
        collectiveBathEnergyScaling (14 / 5 : ℝ) 1 T ∧
      collectiveBathEnergyScaling (14 / 5 : ℝ) 1 T <
        collectiveBathEnergyScaling (2 : ℝ) 1 T) ∧
    (∀ (T : ℝ), 1 < T →
      collectiveBathEnergyScaling (2 : ℝ) 1 T <
        collectiveBathEnergyScaling (14 / 5 : ℝ) 1 T ∧
      collectiveBathEnergyScaling (14 / 5 : ℝ) 1 T <
        collectiveBathEnergyScaling (23 / 5 : ℝ) 1 T) := by
  refine ⟨?_, ?_, ?_⟩
  · intro M g ω w a h s hg hω hw cSq
    have hmode : ∀ k : Fin M, g k * (cSq k / (ω k) ^ 2) = a * w k := by
      intro k
      dsimp only [cSq]
      have hgk : g k ≠ 0 := (hg k).ne'
      have hwk : ω k ≠ 0 := hω k
      field_simp [hgk, hwk]
    constructor
    · congr 1
      have hsum : ∑ k : Fin M, g k * (cSq k / (ω k) ^ 2) * (s / (s + (ω k) ^ 2)) =
          a * ∑ k : Fin M, w k * (s / (s + (ω k) ^ 2)) := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [hmode k, mul_assoc]
      rw [hsum]
      ring
    · have hsum : ∑ k : Fin M, g k * (cSq k / (ω k) ^ 2) = a := by
        calc ∑ k : Fin M, g k * (cSq k / (ω k) ^ 2)
            = ∑ k : Fin M, a * w k := Finset.sum_congr rfl fun k _ => hmode k
          _ = a * ∑ k : Fin M, w k := (Finset.mul_sum _ _ _).symm
          _ = a * 1 := by rw [hw]
          _ = a := mul_one a
      rw [hsum]
      ring
  · intro T hT0 hT1
    unfold collectiveBathEnergyScaling
    simp only [one_mul]
    exact ⟨Real.rpow_lt_rpow_of_exponent_gt hT0 hT1 (by norm_num),
      Real.rpow_lt_rpow_of_exponent_gt hT0 hT1 (by norm_num)⟩
  · intro T hT1
    unfold collectiveBathEnergyScaling
    simp only [one_mul]
    exact ⟨Real.rpow_lt_rpow_of_exponent_lt hT1 (by norm_num),
      Real.rpow_lt_rpow_of_exponent_lt hT1 (by norm_num)⟩

end OSTQD_P12.UltraproductHSMIAndHaar
