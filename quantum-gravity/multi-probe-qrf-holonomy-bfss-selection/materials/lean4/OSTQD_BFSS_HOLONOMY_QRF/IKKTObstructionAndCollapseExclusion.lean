import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.Tactic

/-!
# OSTQD_BFSS_HOLONOMY_QRF.IKKTObstructionAndCollapseExclusion

Machine-checked formalization of scoped Euclidean & Lorentzian 0D IKKT obstructions
and scoped collapse-subclass obstructions (unitary extremality & global-Hamiltonian Milburn):

1. **Universal Determinantal Positive-Half-Line Target-Space OS Obstruction Theorem**:
   For ANY finite index set `α`, ANY target-space reflection involution `θ : α → α` (`θ (θ x) = x`,
   modeling eigenvalue reflection `λ ↦ -λ` rather than Euclidean-time worldline reflection),
   ANY genuine positive-half-line observable `f : α → ℝ` (`f x ≥ 0` and `f x * f (θ x) = 0`),
   and ANY determinantal point-process kernel `K : α → α → ℂ` with 2-point correlation
   `ρ_2(x, y) = K(x, x) K(y, y) - |K(x, y)|²`, the contact term `f(x) f(θ x) ρ_1(x)` vanishes
   identically and the reflected covariance satisfies:
     `Cov(∑ f, Θ_0 ∑ f) = - ∑_{x, y} f(x) f(y) |K(x, θ y)|² ≤ 0`
   (strictly `< 0` whenever `∃ x y, f x > 0 ∧ f y > 0 ∧ K x (θ y) ≠ 0`),
   forcing the `2 × 2` OS Gram determinant `det G = Cov < 0`!
   (Note: target-space half-line reflection negativity also arises at `N = 1` without eigenvalue
   repulsion, as explicitly audited in `python/mod4_ikkt_os_and_sk_nogo.py`.)
2. **Exact `N = 2` Myers Polar IKKT Block Covariance Identity**:
   For independent `s, D ∈ ℝ³` with `s` centered isotropic (`E[s_i] = 0`, `E[s_i s_j] = v_s δ_{ij}`,
   `E[‖s‖²] = 3 v_s`, `E[‖s‖⁴] = 15 v_s²`, `E[(s·D)²] = v_s E[‖D‖²]`) and `a = s + D/2`, `b = s - D/2`:
     `Cov(‖b‖², ‖a‖²) = 6 v_s² - v_s E[‖D‖²] + (1/16) Var(‖D‖²)`,
   which becomes strictly negative whenever `v_s E[‖D‖²] > 6 v_s² + (1/16) Var(‖D‖²)`,
   simultaneously violating BOTH `Θ_+` and `Θ_-` OS reflection positivity!
3. **0D Single-Contour Scalar c-Number Commutativity Obstruction (`G_I ≡ 0` vs Non-Commuting Quantum Witness),
   Pointwise Fine Bounds (All Four `K_3 ≤ 1` Sign Combinations & `|CHSH| ≤ 2`),
   and Covariant `A_0`-Riesz `1 / (2 Δ)` Singularity Scaling**:
   - Applies strictly to a single scalar c-number integral/sum expectation functional
     (`Z = ∑ w ≠ 0`) over classical scalar observables `O_1, O_2 : Ω → ℂ` (NOT multi-contour
     Schwinger–Keldysh or operator-valued constructions): obeys `⟨1⟩_w = 1`,
     `⟨O_1 O_2⟩_w - ⟨O_2 O_1⟩_w = 0`, and cannot reproduce both ordered two-point correlators
     `Tr(ρ A B)` and `Tr(ρ B A)` of any non-commuting operator pair (`Tr(ρ [A, B]) ≠ 0`),
     witnessed explicitly by Pauli `σ_x, σ_y` on `|0⟩⟨0|`.
   - Pointwise Fine inequalities for all four Leggett–Garg `K_3 ≤ 1 < 3/2` sign combinations and
     `|a_0 b_0 + a_0 b_1 + a_1 b_0 - a_1 b_1| ≤ 2 < 2√2`, lifted to ANY probability measure.
   - Exact covariant `A_0`-Riesz Sylvester equation `[A_0(Δ), δP] = [P_+, V]` with existence and
     uniqueness of the off-diagonal solution `δP = (1 / (2 Δ)) V`, exact Frobenius norm
     `‖δP‖_F² = ‖V‖_F² / (4 Δ²)`, and full unitary covariance of projectors and the Sylvester equation.
4. **Dynamical-Collapse Exclusion Algebraic Cores**:
   - **Unitary-Channel Extremality**: finite-dimensional Kraus extremality — for ANY `d ≥ 1`, `r ≥ 1`,
     unitary `U`, and Kraus operators `K_a` satisfying `∑_a K_a ρ K_aᴴ = U ρ Uᴴ` for all `ρ`,
     there exist scalars `c_a ∈ ℂ` with `K_a = c_a • U` and `∑_a |c_a|² = 1` (proves any non-trivial
     unraveling must alter the Layer-1 channel away from pure unitary conjugation; does not by itself
     exclude non-unitary collapse channels).
   - **Global-Hamiltonian Milburn Cluster-Decomposition Violation**: applies specifically to
     global-Hamiltonian Milburn intrinsic decoherence `-(γ_0 / 2) [H, [H, ρ_A ⊗ ρ_B]]` with additive
     non-interacting `H = H_A ⊗ 1_B + 1_A ⊗ H_B` (NOT spatially local CSL or local Lindbladians),
     generating the exact non-local cross-correlation term `-γ_0 ([H_A, ρ_A] ⊗ [H_B, ρ_B])`,
     which is strictly nonzero whenever `γ_0 ≠ 0`, `[H_A, ρ_A] ≠ 0`, and `[H_B, ρ_B] ≠ 0`.
-/

open scoped BigOperators Matrix Kronecker
open Complex Matrix

namespace OSTQD_BFSS_HOLONOMY_QRF

/-! ### Part 1: Universal Determinantal Positive-Half-Line OS Obstruction Theorem -/

/-- **Universal Determinantal Positive-Half-Line Target-Space OS Obstruction Theorem**:
    Verbatim scope: finite-set determinantal-process algebraic theorem under target-space
    reflection involution `θ : α → α` (`θ (θ x) = x`, modeling eigenvalue reflection `λ ↦ -λ`,
    NOT Euclidean-time worldline reflection) for any genuine half-line observable `f : α → ℝ`
    (`f x ≥ 0`, `f x * f (θ x) = 0`) and determinantal kernel `K : α → α → ℂ` with real diagonal
    `ρ_1(x) = (K x x).re` and 2-point correlation `ρ_2(x, y) = ρ_1(x) ρ_1(y) - |K(x, y)|²`:
    1. The diagonal contact term vanishes identically: `∑_x f(x) f(θ x) ρ_1(x) = 0`,
    2. `Cov(∑ f, Θ_0 ∑ f) = - ∑_{x, y} f(x) f(y) |K(x, θ y)|² ≤ 0`,
    3. Strictly `< 0` whenever `∃ x y, 0 < f x ∧ 0 < f y ∧ K x (θ y) ≠ 0`,
    4. The explicit `2 × 2` OS Gram matrix `G = !![1, meanThetaF; meanF, expProd]` has
       `Matrix.det G = cov ≤ 0`, and under reflection symmetry `∀ x, ρ1 (θ x) = ρ1 x`,
       `Gᵀ = G` and the centered half-line test vector `v = ![-meanF, 1]` explicitly certifies
       failure of positive semidefiniteness: `∑ i j, v i * G i j * v j = cov < 0`! -/
theorem determinantal_halfline_os_obstruction {α : Type*} [Fintype α] [DecidableEq α]
    (θ : α → α) (hθ : ∀ x, θ (θ x) = x)
    (f : α → ℝ) (hf_nn : ∀ x, 0 ≤ f x) (hf_disj : ∀ x, f x * f (θ x) = 0)
    (K : α → α → ℂ) :
    let ρ1 (x : α) : ℝ := (K x x).re
    let ρ2 (x y : α) : ℝ := ρ1 x * ρ1 y - Complex.normSq (K x y)
    let meanF : ℝ := ∑ x : α, f x * ρ1 x
    let meanThetaF : ℝ := ∑ y : α, f y * ρ1 (θ y)
    let expProd : ℝ :=
      (∑ x : α, ∑ y : α, f x * f y * (if x = θ y then ρ1 x else 0)) +
      (∑ x : α, ∑ y : α, f x * f y * ρ2 x (θ y))
    let cov : ℝ := expProd - meanF * meanThetaF
    let G : Matrix (Fin 2) (Fin 2) ℝ := !![1, meanThetaF; meanF, expProd]
    let v : Fin 2 → ℝ := ![-meanF, 1]
    (cov = -(∑ x : α, ∑ y : α, f x * f y * Complex.normSq (K x (θ y)))) ∧
    (cov ≤ 0) ∧
    ((∃ x y : α, 0 < f x ∧ 0 < f y ∧ K x (θ y) ≠ 0) → cov < 0) ∧
    (Matrix.det G = cov) ∧
    ((∀ x : α, ρ1 (θ x) = ρ1 x) →
      Gᵀ = G ∧ (∑ i : Fin 2, ∑ j : Fin 2, v i * G i j * v j = cov)) := by
  intro ρ1 ρ2 meanF meanThetaF expProd cov G v
  have hcontact : ∑ x : α, ∑ y : α, f x * f y * (if x = θ y then ρ1 x else 0) = 0 := by
    refine Finset.sum_eq_zero fun x _ => Finset.sum_eq_zero fun y _ => ?_
    by_cases hxy : x = θ y
    · subst hxy
      have hy : θ (θ y) = y := hθ y
      have h0 : f (θ y) * f y = 0 := by
        have h := hf_disj (θ y)
        rwa [hy] at h
      simp only [↓reduceIte, h0, zero_mul]
    · simp [hxy]
  have hmean_prod : meanF * meanThetaF = ∑ x : α, ∑ y : α, f x * f y * (ρ1 x * ρ1 (θ y)) := by
    dsimp only [meanF, meanThetaF]
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun y _ => by ring
  have hcov_eq : cov = -(∑ x : α, ∑ y : α, f x * f y * Complex.normSq (K x (θ y))) := by
    dsimp only [cov, expProd, ρ2]
    rw [hcontact, zero_add, hmean_prod]
    have hsplit : (∑ x : α, ∑ y : α, f x * f y * (ρ1 x * ρ1 (θ y) - Complex.normSq (K x (θ y)))) =
        (∑ x : α, ∑ y : α, f x * f y * (ρ1 x * ρ1 (θ y))) -
        (∑ x : α, ∑ y : α, f x * f y * Complex.normSq (K x (θ y))) := by
      simp_rw [mul_sub, Finset.sum_sub_distrib]
    rw [hsplit]; ring
  have hnn : 0 ≤ ∑ x : α, ∑ y : α, f x * f y * Complex.normSq (K x (θ y)) :=
    Finset.sum_nonneg fun x _ => Finset.sum_nonneg fun y _ =>
      mul_nonneg (mul_nonneg (hf_nn x) (hf_nn y)) (Complex.normSq_nonneg _)
  have hdet : Matrix.det G = cov := by
    simp only [G, Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
      Matrix.cons_val_one, Matrix.cons_val_fin_one, one_mul, cov]
    ring
  refine ⟨hcov_eq, ?_, ?_, hdet, ?_⟩
  · rw [hcov_eq]; exact neg_nonpos.mpr hnn
  · rintro ⟨x₀, y₀, hfx₀, hfy₀, hK₀⟩
    have hterm_pos : 0 < f x₀ * f y₀ * Complex.normSq (K x₀ (θ y₀)) :=
      mul_pos (mul_pos hfx₀ hfy₀) (Complex.normSq_pos.mpr hK₀)
    have hle_y : f x₀ * f y₀ * Complex.normSq (K x₀ (θ y₀)) ≤
        ∑ y : α, f x₀ * f y * Complex.normSq (K x₀ (θ y)) :=
      Finset.single_le_sum (f := fun y => f x₀ * f y * Complex.normSq (K x₀ (θ y)))
        (fun y _ => mul_nonneg (mul_nonneg (hf_nn x₀) (hf_nn y)) (Complex.normSq_nonneg _))
        (Finset.mem_univ y₀)
    have hle_x : (∑ y : α, f x₀ * f y * Complex.normSq (K x₀ (θ y))) ≤
        ∑ x : α, ∑ y : α, f x * f y * Complex.normSq (K x (θ y)) :=
      Finset.single_le_sum (f := fun x => ∑ y : α, f x * f y * Complex.normSq (K x (θ y)))
        (fun x _ => Finset.sum_nonneg fun y _ =>
          mul_nonneg (mul_nonneg (hf_nn x) (hf_nn y)) (Complex.normSq_nonneg _))
        (Finset.mem_univ x₀)
    rw [hcov_eq]
    exact neg_lt_zero.mpr (lt_of_lt_of_le hterm_pos (le_trans hle_y hle_x))
  · intro hsym
    have hmean_eq : meanThetaF = meanF := by
      dsimp only [meanThetaF, meanF]
      refine Finset.sum_congr rfl fun x _ => by rw [hsym x]
    constructor
    · ext i j
      fin_cases i <;> fin_cases j <;> simp [G, hmean_eq]
    · simp only [Fin.sum_univ_two, G, v, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.cons_val_fin_one, hmean_eq, cov]
      ring

/-! ### Part 2: Exact `N = 2` Myers Polar IKKT Block Covariance Identity -/

/-- Pointwise `ℝ³` algebraic expansion of `‖s - D/2‖² ‖s + D/2‖²`. -/
theorem n2_myers_pointwise_norm_sq_product (s D : Fin 3 → ℝ) :
    let normSq3 (v : Fin 3 → ℝ) : ℝ := ∑ i : Fin 3, (v i) ^ 2
    let dot3 (u v : Fin 3 → ℝ) : ℝ := ∑ i : Fin 3, u i * v i
    let a : Fin 3 → ℝ := fun i => s i + D i / 2
    let b : Fin 3 → ℝ := fun i => s i - D i / 2
    normSq3 b * normSq3 a =
      (normSq3 s) ^ 2 + (1 / 2 : ℝ) * normSq3 s * normSq3 D +
        (1 / 16 : ℝ) * (normSq3 D) ^ 2 - (dot3 s D) ^ 2 := by
  intro normSq3 dot3 a b
  have ha : normSq3 a = normSq3 s + dot3 s D + (1 / 4 : ℝ) * normSq3 D := by
    simp only [normSq3, dot3, a, Fin.sum_univ_three]; ring
  have hb : normSq3 b = normSq3 s - dot3 s D + (1 / 4 : ℝ) * normSq3 D := by
    simp only [normSq3, dot3, b, Fin.sum_univ_three]; ring
  rw [ha, hb]; ring

/-- **Exact `N = 2` Myers Polar IKKT Block Covariance Identity** (over ANY independent product
    probability space `(Ω_s, p_s) × (Ω_D, p_D)`):
    For independent random vectors `s : Ω_s → Fin 3 → ℝ` and `D : Ω_D → Fin 3 → ℝ` where `s` is
    centered isotropic Gaussian-matched (`E[s_i] = 0`, `E[s_i s_j] = v_s δ_{ij}`, `E[‖s‖⁴] = 15 v_s²`),
    setting `a(ω_s, ω_D) = s(ω_s) + D(ω_D)/2` and `b(ω_s, ω_D) = s(ω_s) - D(ω_D)/2`:
    1. `E[‖a‖²] = E[‖b‖²] = 3 v_s + (1/4) E[‖D‖²]`,
    2. `Cov(‖b‖², ‖a‖²) = E[‖b‖² ‖a‖²] - E[‖b‖²] E[‖a‖²] = 6 v_s² - v_s E[‖D‖²] + (1/16) Var(‖D‖²)`,
    3. Strictly `< 0` whenever `v_s E[‖D‖²] > 6 v_s² + (1/16) Var(‖D‖²)`
       (simultaneously breaking BOTH `Θ_+` and `Θ_-` OS reflection positivity!). -/
theorem n2_myers_polar_ikkt_block_covariance {Ωs ΩD : Type*} [Fintype Ωs] [Fintype ΩD]
    (ps : Ωs → ℝ) (pD : ΩD → ℝ)
    (hps_sum : ∑ ωs : Ωs, ps ωs = 1) (hpD_sum : ∑ ωD : ΩD, pD ωD = 1)
    (s : Ωs → Fin 3 → ℝ) (D : ΩD → Fin 3 → ℝ) (v_s : ℝ)
    (hs_mean : ∀ i : Fin 3, ∑ ωs : Ωs, ps ωs * s ωs i = 0)
    (hs_cov : ∀ i j : Fin 3, ∑ ωs : Ωs, ps ωs * (s ωs i * s ωs j) = if i = j then v_s else 0)
    (hs_m4 : ∑ ωs : Ωs, ps ωs * (∑ i : Fin 3, (s ωs i) ^ 2) ^ 2 = 15 * v_s ^ 2) :
    let normSq3 (v : Fin 3 → ℝ) : ℝ := ∑ i : Fin 3, (v i) ^ 2
    let a (ωs : Ωs) (ωD : ΩD) : Fin 3 → ℝ := fun i => s ωs i + D ωD i / 2
    let b (ωs : Ωs) (ωD : ΩD) : Fin 3 → ℝ := fun i => s ωs i - D ωD i / 2
    let E_D2 : ℝ := ∑ ωD : ΩD, pD ωD * normSq3 (D ωD)
    let E_D4 : ℝ := ∑ ωD : ΩD, pD ωD * (normSq3 (D ωD)) ^ 2
    let Var_D2 : ℝ := E_D4 - E_D2 ^ 2
    let E_a2 : ℝ := ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * normSq3 (a ωs ωD)
    let E_b2 : ℝ := ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * normSq3 (b ωs ωD)
    let E_b2_a2 : ℝ := ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * (normSq3 (b ωs ωD) * normSq3 (a ωs ωD))
    let Cov_ba : ℝ := E_b2_a2 - E_b2 * E_a2
    (E_a2 = 3 * v_s + (1 / 4 : ℝ) * E_D2) ∧
    (E_b2 = 3 * v_s + (1 / 4 : ℝ) * E_D2) ∧
    (Cov_ba = 6 * v_s ^ 2 - v_s * E_D2 + (1 / 16 : ℝ) * Var_D2) ∧
    (6 * v_s ^ 2 + (1 / 16 : ℝ) * Var_D2 < v_s * E_D2 → Cov_ba < 0) := by
  intro normSq3 a b E_D2 E_D4 Var_D2 E_a2 E_b2 E_b2_a2 Cov_ba
  let dot3 (u v : Fin 3 → ℝ) : ℝ := ∑ i : Fin 3, u i * v i
  have hEs2 : ∑ ωs : Ωs, ps ωs * normSq3 (s ωs) = 3 * v_s := by
    have h1 : (∑ ωs : Ωs, ps ωs * normSq3 (s ωs)) =
        ∑ i : Fin 3, ∑ ωs : Ωs, ps ωs * (s ωs i * s ωs i) := by
      simp only [normSq3, Finset.mul_sum]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun ωs _ => by ring
    rw [h1]
    simp only [hs_cov, ↓reduceIte, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul, Nat.cast_ofNat]
  have hEdot : ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * dot3 (s ωs) (D ωD) = 0 := by
    have h1 : (∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * dot3 (s ωs) (D ωD)) =
        ∑ i : Fin 3, (∑ ωs : Ωs, ps ωs * s ωs i) * (∑ ωD : ΩD, pD ωD * D ωD i) := by
      calc ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * dot3 (s ωs) (D ωD)
          = ∑ ωs : Ωs, ∑ ωD : ΩD, ∑ i : Fin 3, ps ωs * pD ωD * (s ωs i * D ωD i) := by
            simp only [dot3, Finset.mul_sum]
        _ = ∑ ωs : Ωs, ∑ i : Fin 3, ∑ ωD : ΩD, ps ωs * pD ωD * (s ωs i * D ωD i) :=
            Finset.sum_congr rfl fun ωs _ => Finset.sum_comm
        _ = ∑ i : Fin 3, ∑ ωs : Ωs, ∑ ωD : ΩD, ps ωs * pD ωD * (s ωs i * D ωD i) :=
            Finset.sum_comm
        _ = ∑ i : Fin 3, (∑ ωs : Ωs, ps ωs * s ωs i) * (∑ ωD : ΩD, pD ωD * D ωD i) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            symm
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun ωs _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun ωD _ => by ring
    rw [h1]
    refine Finset.sum_eq_zero fun i _ => by rw [hs_mean i, zero_mul]
  have hEdot2 : ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * (dot3 (s ωs) (D ωD)) ^ 2 = v_s * E_D2 := by
    have hpt : ∀ ωs ωD, (dot3 (s ωs) (D ωD)) ^ 2 =
        ∑ i : Fin 3, ∑ j : Fin 3, (s ωs i * s ωs j) * (D ωD i * D ωD j) := by
      intro ωs ωD
      simp only [dot3, Fin.sum_univ_three]; ring
    have h1 : (∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * (dot3 (s ωs) (D ωD)) ^ 2) =
        ∑ i : Fin 3, ∑ j : Fin 3,
          (∑ ωs : Ωs, ps ωs * (s ωs i * s ωs j)) * (∑ ωD : ΩD, pD ωD * (D ωD i * D ωD j)) := by
      calc ∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * (dot3 (s ωs) (D ωD)) ^ 2
          = ∑ ωs : Ωs, ∑ ωD : ΩD, ∑ i : Fin 3, ∑ j : Fin 3,
              ps ωs * pD ωD * ((s ωs i * s ωs j) * (D ωD i * D ωD j)) := by
            simp_rw [hpt, Finset.mul_sum]
        _ = ∑ ωs : Ωs, ∑ i : Fin 3, ∑ ωD : ΩD, ∑ j : Fin 3,
              ps ωs * pD ωD * ((s ωs i * s ωs j) * (D ωD i * D ωD j)) :=
            Finset.sum_congr rfl fun ωs _ => Finset.sum_comm
        _ = ∑ i : Fin 3, ∑ ωs : Ωs, ∑ ωD : ΩD, ∑ j : Fin 3,
              ps ωs * pD ωD * ((s ωs i * s ωs j) * (D ωD i * D ωD j)) := Finset.sum_comm
        _ = ∑ i : Fin 3, ∑ ωs : Ωs, ∑ j : Fin 3, ∑ ωD : ΩD,
              ps ωs * pD ωD * ((s ωs i * s ωs j) * (D ωD i * D ωD j)) :=
            Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun ωs _ => Finset.sum_comm
        _ = ∑ i : Fin 3, ∑ j : Fin 3, ∑ ωs : Ωs, ∑ ωD : ΩD,
              ps ωs * pD ωD * ((s ωs i * s ωs j) * (D ωD i * D ωD j)) :=
            Finset.sum_congr rfl fun i _ => Finset.sum_comm
        _ = ∑ i : Fin 3, ∑ j : Fin 3,
              (∑ ωs : Ωs, ps ωs * (s ωs i * s ωs j)) * (∑ ωD : ΩD, pD ωD * (D ωD i * D ωD j)) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
            symm
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun ωs _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun ωD _ => by ring
    rw [h1]
    have hdiag : (∑ i : Fin 3, ∑ j : Fin 3,
        (if i = j then v_s else 0) * (∑ ωD : ΩD, pD ωD * (D ωD i * D ωD j))) =
        v_s * E_D2 := by
      simp only [ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte, ← Finset.mul_sum]
      congr 1
      dsimp only [E_D2, normSq3]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun ωD _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => by ring
    simpa [hs_cov] using hdiag
  have hprod_fact : ∀ (f1 : Ωs → ℝ) (f2 : ΩD → ℝ),
      (∑ ωs : Ωs, ∑ ωD : ΩD, (ps ωs * pD ωD) * (f1 ωs * f2 ωD)) =
        (∑ ωs : Ωs, ps ωs * f1 ωs) * (∑ ωD : ΩD, pD ωD * f2 ωD) := by
    intro f1 f2
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun ωs _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun ωD _ => by ring
  have hEa2 : E_a2 = 3 * v_s + (1 / 4 : ℝ) * E_D2 := by
    have hpt : ∀ ωs ωD, normSq3 (a ωs ωD) =
        normSq3 (s ωs) * 1 + dot3 (s ωs) (D ωD) + (1 / 4 : ℝ) * (1 * normSq3 (D ωD)) := by
      intro ωs ωD; simp only [normSq3, dot3, a, Fin.sum_univ_three]; ring
    dsimp only [E_a2]
    simp_rw [hpt, mul_add, Finset.sum_add_distrib]
    have h1 := hprod_fact (fun ωs => normSq3 (s ωs)) (fun _ => 1)
    have h3 : (∑ ωs : Ωs, ∑ ωD : ΩD, ps ωs * pD ωD * ((1 / 4 : ℝ) * (1 * normSq3 (D ωD)))) =
        (1 / 4 : ℝ) * ((∑ ωs : Ωs, ps ωs * 1) * (∑ ωD : ΩD, pD ωD * normSq3 (D ωD))) := by
      rw [← hprod_fact (fun _ => 1) (fun ωD => normSq3 (D ωD)), Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωs _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωD _ => by ring
    rw [h1, hEdot, h3]
    simp only [mul_one, hEs2, hps_sum, hpD_sum, one_mul, E_D2]
    ring
  have hEb2 : E_b2 = 3 * v_s + (1 / 4 : ℝ) * E_D2 := by
    have hpt : ∀ ωs ωD, normSq3 (b ωs ωD) =
        normSq3 (s ωs) * 1 + (-dot3 (s ωs) (D ωD)) + (1 / 4 : ℝ) * (1 * normSq3 (D ωD)) := by
      intro ωs ωD; simp only [normSq3, dot3, b, Fin.sum_univ_three]; ring
    dsimp only [E_b2]
    simp_rw [hpt, mul_add, mul_neg, Finset.sum_add_distrib, Finset.sum_neg_distrib]
    have h1 := hprod_fact (fun ωs => normSq3 (s ωs)) (fun _ => 1)
    have h3 : (∑ ωs : Ωs, ∑ ωD : ΩD, ps ωs * pD ωD * ((1 / 4 : ℝ) * (1 * normSq3 (D ωD)))) =
        (1 / 4 : ℝ) * ((∑ ωs : Ωs, ps ωs * 1) * (∑ ωD : ΩD, pD ωD * normSq3 (D ωD))) := by
      rw [← hprod_fact (fun _ => 1) (fun ωD => normSq3 (D ωD)), Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωs _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωD _ => by ring
    rw [h1, hEdot, h3]
    simp only [mul_one, hEs2, hps_sum, hpD_sum, one_mul, E_D2]
    ring
  have hEb2a2 : E_b2_a2 = 15 * v_s ^ 2 + (1 / 2 : ℝ) * v_s * E_D2 + (1 / 16 : ℝ) * E_D4 := by
    have hpt : ∀ ωs ωD, normSq3 (b ωs ωD) * normSq3 (a ωs ωD) =
        ((normSq3 (s ωs)) ^ 2 * 1 + (1 / 2 : ℝ) * (normSq3 (s ωs) * normSq3 (D ωD)) +
         (1 / 16 : ℝ) * (1 * (normSq3 (D ωD)) ^ 2)) - (dot3 (s ωs) (D ωD)) ^ 2 := by
      intro ωs ωD
      have h := n2_myers_pointwise_norm_sq_product (s ωs) (D ωD)
      dsimp only [normSq3, dot3, a, b] at h ⊢
      linarith
    dsimp only [E_b2_a2]
    simp_rw [hpt, mul_sub, mul_add, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    have h1 := hprod_fact (fun ωs => (normSq3 (s ωs)) ^ 2) (fun _ => 1)
    have h2 : (∑ ωs : Ωs, ∑ ωD : ΩD, ps ωs * pD ωD * ((1 / 2 : ℝ) * (normSq3 (s ωs) * normSq3 (D ωD)))) =
        (1 / 2 : ℝ) * ((∑ ωs : Ωs, ps ωs * normSq3 (s ωs)) * (∑ ωD : ΩD, pD ωD * normSq3 (D ωD))) := by
      rw [← hprod_fact (fun ωs => normSq3 (s ωs)) (fun ωD => normSq3 (D ωD)), Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωs _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωD _ => by ring
    have h3 : (∑ ωs : Ωs, ∑ ωD : ΩD, ps ωs * pD ωD * ((1 / 16 : ℝ) * (1 * (normSq3 (D ωD)) ^ 2))) =
        (1 / 16 : ℝ) * ((∑ ωs : Ωs, ps ωs * 1) * (∑ ωD : ΩD, pD ωD * (normSq3 (D ωD)) ^ 2)) := by
      rw [← hprod_fact (fun _ => 1) (fun ωD => (normSq3 (D ωD)) ^ 2), Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωs _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun ωD _ => by ring
    rw [h1, h2, h3, hEdot2]
    simp only [mul_one, hEs2, hps_sum, hpD_sum, one_mul, E_D2, E_D4]
    have hm4 : ∑ ωs : Ωs, ps ωs * (normSq3 (s ωs)) ^ 2 = 15 * v_s ^ 2 := hs_m4
    rw [hm4]; ring
  have hcov : Cov_ba = 6 * v_s ^ 2 - v_s * E_D2 + (1 / 16 : ℝ) * Var_D2 := by
    dsimp only [Cov_ba, Var_D2]
    rw [hEb2a2, hEa2, hEb2]; ring
  exact ⟨hEa2, hEb2, hcov, fun h => by linarith⟩

/-! ### Part 3: 0D Single-Contour Commutativity Obstruction, Pointwise Fine Bounds & Covariant `A_0`-Riesz `1/(2Δ)` Scaling -/

/-- **0D Single-Contour Scalar c-Number Commutativity Obstruction (`G_I ≡ 0` vs Quantum Operator Commutator)**:
    Verbatim scope: applies strictly to a normalized complex-weighted scalar c-number single
    sum/integral expectation functional (`Z = ∑_ω w(ω) ≠ 0`, positive OR oscillatory `e^{i S_L}`)
    evaluated on classical scalar observables `O₁, O₂ : Ω → ℂ` (does NOT exclude multi-contour
    Schwinger–Keldysh or operator-valued formulations):
    1. Obey exact unit normalization `⟨1⟩_w = 1`,
    2. Have identically vanishing causal ordering commutator `⟨O₁ O₂⟩_w - ⟨O₂ O₁⟩_w = 0`,
    3. Cannot simultaneously reproduce BOTH ordered two-point quantum correlators `Tr(ρ A B)`
       and `Tr(ρ B A)` of ANY non-commuting operator triple `(A, B, ρ)` with `Tr(ρ (A B - B A)) ≠ 0`,
    4. Witnessed explicitly by the qubit Pauli pair `(σ_x, σ_y)` on `ρ_0 = |0⟩⟨0|`, where
       `Tr(ρ_0 (σ_x σ_y - σ_y σ_x)) = 2 i ≠ 0`. -/
theorem zeroD_single_contour_commutativity_obstruction {Ω : Type*} [Fintype Ω]
    (w O₁ O₂ : Ω → ℂ) (hZ : ∑ ω : Ω, w ω ≠ 0) :
    let Z : ℂ := ∑ ω : Ω, w ω
    let expW (F : Ω → ℂ) : ℂ := (∑ ω : Ω, w ω * F ω) / Z
    let σx : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
    let σy : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]
    let ρ0 : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, 0]
    (expW (fun _ => 1) = 1) ∧
    (expW (fun ω => O₁ ω * O₂ ω) - expW (fun ω => O₂ ω * O₁ ω) = 0) ∧
    (∀ {d : ℕ} (ρ A B : Matrix (Fin d) (Fin d) ℂ),
      Matrix.trace (ρ * (A * B - B * A)) ≠ 0 →
      ¬ (expW (fun ω => O₁ ω * O₂ ω) = Matrix.trace (ρ * (A * B)) ∧
         expW (fun ω => O₂ ω * O₁ ω) = Matrix.trace (ρ * (B * A)))) ∧
    (Matrix.trace (ρ0 * (σx * σy - σy * σx)) = 2 * Complex.I ∧
      Matrix.trace (ρ0 * (σx * σy - σy * σx)) ≠ 0) := by
  intro Z expW σx σy ρ0
  have hnorm : expW (fun _ => 1) = 1 := by
    dsimp only [expW, Z]
    simp only [mul_one]
    exact div_self hZ
  have hcomm : expW (fun ω => O₁ ω * O₂ ω) = expW (fun ω => O₂ ω * O₁ ω) := by
    dsimp only [expW]
    congr 1
    exact Finset.sum_congr rfl fun ω _ => by ring
  have hwitness : Matrix.trace (ρ0 * (σx * σy - σy * σx)) = 2 * Complex.I := by
    simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply, Matrix.sub_apply,
      ρ0, σx, σy, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_fin_one]
    ring
  refine ⟨hnorm, by rw [hcomm, sub_self], ?_, hwitness, ?_⟩
  · intro d ρ A B hne ⟨h1, h2⟩
    apply hne
    rw [Matrix.mul_sub, Matrix.trace_sub, ← h1, ← h2, hcomm, sub_self]
  · rw [hwitness]
    exact mul_ne_zero (by norm_num) Complex.I_ne_zero

/-- **Pointwise Fine Leggett–Garg Bounds (`K_3 ≤ 1 < 3/2`, ALL Four Sign Combinations)**
    and **Pointwise Fine Bell–CHSH Bound (`|CHSH| ≤ 2 < 2√2`)** lifted to ANY probability measure. -/
theorem fine_pointwise_and_measure_bounds {Ω : Type*} [Fintype Ω]
    (p : Ω → ℝ) (hp_nn : ∀ ω, 0 ≤ p ω) (hp_sum : ∑ ω : Ω, p ω = 1)
    (q₁ q₂ q₃ a₀ a₁ b₀ b₁ : Ω → ℝ)
    (hq₁ : ∀ ω, q₁ ω = 1 ∨ q₁ ω = -1) (hq₂ : ∀ ω, q₂ ω = 1 ∨ q₂ ω = -1)
    (hq₃ : ∀ ω, q₃ ω = 1 ∨ q₃ ω = -1)
    (ha₀ : ∀ ω, a₀ ω = 1 ∨ a₀ ω = -1) (ha₁ : ∀ ω, a₁ ω = 1 ∨ a₁ ω = -1)
    (hb₀ : ∀ ω, b₀ ω = 1 ∨ b₀ ω = -1) (hb₁ : ∀ ω, b₁ ω = 1 ∨ b₁ ω = -1) :
    let K3_1 : ℝ := ∑ ω : Ω, p ω * (q₁ ω * q₂ ω + q₂ ω * q₃ ω - q₁ ω * q₃ ω)
    let K3_2 : ℝ := ∑ ω : Ω, p ω * (q₁ ω * q₂ ω - q₂ ω * q₃ ω + q₁ ω * q₃ ω)
    let K3_3 : ℝ := ∑ ω : Ω, p ω * (-q₁ ω * q₂ ω + q₂ ω * q₃ ω + q₁ ω * q₃ ω)
    let K3_4 : ℝ := ∑ ω : Ω, p ω * (-q₁ ω * q₂ ω - q₂ ω * q₃ ω - q₁ ω * q₃ ω)
    let CHSH : ℝ := ∑ ω : Ω, p ω * (a₀ ω * b₀ ω + a₀ ω * b₁ ω + a₁ ω * b₀ ω - a₁ ω * b₁ ω)
    (K3_1 ≤ 1 ∧ K3_2 ≤ 1 ∧ K3_3 ≤ 1 ∧ K3_4 ≤ 1 ∧ (1 : ℝ) < 3 / 2) ∧
    (|CHSH| ≤ 2 ∧ (2 : ℝ) < 2 * Real.sqrt 2) := by
  intro K3_1 K3_2 K3_3 K3_4 CHSH
  have hK3_1_pt : ∀ ω, q₁ ω * q₂ ω + q₂ ω * q₃ ω - q₁ ω * q₃ ω ≤ 1 := by
    intro ω
    rcases hq₁ ω with h1 | h1 <;> rcases hq₂ ω with h2 | h2 <;> rcases hq₃ ω with h3 | h3 <;>
      rw [h1, h2, h3] <;> norm_num
  have hK3_2_pt : ∀ ω, q₁ ω * q₂ ω - q₂ ω * q₃ ω + q₁ ω * q₃ ω ≤ 1 := by
    intro ω
    rcases hq₁ ω with h1 | h1 <;> rcases hq₂ ω with h2 | h2 <;> rcases hq₃ ω with h3 | h3 <;>
      rw [h1, h2, h3] <;> norm_num
  have hK3_3_pt : ∀ ω, -q₁ ω * q₂ ω + q₂ ω * q₃ ω + q₁ ω * q₃ ω ≤ 1 := by
    intro ω
    rcases hq₁ ω with h1 | h1 <;> rcases hq₂ ω with h2 | h2 <;> rcases hq₃ ω with h3 | h3 <;>
      rw [h1, h2, h3] <;> norm_num
  have hK3_4_pt : ∀ ω, -q₁ ω * q₂ ω - q₂ ω * q₃ ω - q₁ ω * q₃ ω ≤ 1 := by
    intro ω
    rcases hq₁ ω with h1 | h1 <;> rcases hq₂ ω with h2 | h2 <;> rcases hq₃ ω with h3 | h3 <;>
      rw [h1, h2, h3] <;> norm_num
  have hCHSH_pt : ∀ ω, |a₀ ω * b₀ ω + a₀ ω * b₁ ω + a₁ ω * b₀ ω - a₁ ω * b₁ ω| ≤ 2 := by
    intro ω
    rcases ha₀ ω with h1 | h1 <;> rcases ha₁ ω with h2 | h2 <;>
      rcases hb₀ ω with h3 | h3 <;> rcases hb₁ ω with h4 | h4 <;>
      rw [h1, h2, h3, h4] <;> norm_num
  have hlift : ∀ (g : Ω → ℝ), (∀ ω, g ω ≤ 1) → ∑ ω : Ω, p ω * g ω ≤ 1 := by
    intro g hg
    calc ∑ ω : Ω, p ω * g ω ≤ ∑ ω : Ω, p ω * 1 := Finset.sum_le_sum fun ω _ =>
          mul_le_mul_of_nonneg_left (hg ω) (hp_nn ω)
      _ = 1 := by simp [hp_sum]
  have hCHSH_le : |CHSH| ≤ 2 := by
    calc |CHSH| ≤ ∑ ω : Ω, |p ω * (a₀ ω * b₀ ω + a₀ ω * b₁ ω + a₁ ω * b₀ ω - a₁ ω * b₁ ω)| :=
          Finset.abs_sum_le_sum_abs _ _
      _ = ∑ ω : Ω, p ω * |a₀ ω * b₀ ω + a₀ ω * b₁ ω + a₁ ω * b₀ ω - a₁ ω * b₁ ω| :=
          Finset.sum_congr rfl fun ω _ => by rw [abs_mul, abs_of_nonneg (hp_nn ω)]
      _ ≤ ∑ ω : Ω, p ω * 2 := Finset.sum_le_sum fun ω _ =>
          mul_le_mul_of_nonneg_left (hCHSH_pt ω) (hp_nn ω)
      _ = 2 := by rw [← Finset.sum_mul, hp_sum, one_mul]
  have hrt2 : (2 : ℝ) < 2 * Real.sqrt 2 := by
    have h1 : (1 : ℝ) < Real.sqrt 2 := by
      rw [Real.lt_sqrt (by norm_num)]; norm_num
    linarith
  exact ⟨⟨hlift _ hK3_1_pt, hlift _ hK3_2_pt, hlift _ hK3_3_pt, hlift _ hK3_4_pt, by norm_num⟩,
    ⟨hCHSH_le, hrt2⟩⟩

/-- **Covariant `A_0`-Riesz `1 / (2 Δ)` Level-Crossing Singularity & Unitary Covariance**:
    For `A_0(Δ) = diag(+Δ, -Δ)` (`Δ > 0`, distinct eigenvalues `+Δ ≠ -Δ`), spectral band
    projector `P_+ = diag(1, 0)`, and off-diagonal Hermitian perturbation `V = !![0, v; star v, 0]`:
    1. **Existence & Uniqueness**: among ALL off-diagonal `2 × 2` matrices `X` (`X 0 0 = 0`, `X 1 1 = 0`),
       the first-order Riesz Sylvester equation `[A_0(Δ), X] = [P_+, V]` holds IF AND ONLY IF
       `X = δP := (1 / (2 Δ)) • V`,
    2. Exact Frobenius norm scaling: `‖δP‖_F² = ‖V‖_F² / (4 Δ²)` (exact `1 / (2 Δ)` divergence),
    3. Full unitary covariance for ANY unitary `U` (`U * Uᴴ = 1`, `Uᴴ * U = 1`):
       `U P_+ Uᴴ` is an exact projector commuting with `U A_0(Δ) Uᴴ`, its complement satisfies
       `U (1 - P_+) Uᴴ = 1 - U P_+ Uᴴ`, and `U δP Uᴴ` solves the conjugated Sylvester equation
       `[U A_0(Δ) Uᴴ, U δP Uᴴ] = [U P_+ Uᴴ, U V Uᴴ]`. -/
theorem covariant_A0_riesz_singularity_scaling {Δ : ℝ} (hΔ : 0 < Δ) (v : ℂ)
    (U : Matrix (Fin 2) (Fin 2) ℂ) (hU1 : U * Uᴴ = 1) (hU2 : Uᴴ * U = 1) :
    let A0 : Matrix (Fin 2) (Fin 2) ℂ := !![(Δ : ℂ), 0; 0, -(Δ : ℂ)]
    let Pp : Matrix (Fin 2) (Fin 2) ℂ := !![(1 : ℂ), 0; 0, 0]
    let V : Matrix (Fin 2) (Fin 2) ℂ := !![0, v; star v, 0]
    let dP : Matrix (Fin 2) (Fin 2) ℂ := (((2 * Δ)⁻¹ : ℝ) : ℂ) • V
    (A0 * dP - dP * A0 = Pp * V - V * Pp) ∧
    (∀ X : Matrix (Fin 2) (Fin 2) ℂ, X 0 0 = 0 → X 1 1 = 0 →
      (A0 * X - X * A0 = Pp * V - V * Pp ↔ X = dP)) ∧
    ((∑ i : Fin 2, ∑ j : Fin 2, Complex.normSq (dP i j)) =
      (∑ i : Fin 2, ∑ j : Fin 2, Complex.normSq (V i j)) / (4 * Δ ^ 2)) ∧
    ((U * Pp * Uᴴ) * (U * Pp * Uᴴ) = U * Pp * Uᴴ ∧
      (U * A0 * Uᴴ) * (U * Pp * Uᴴ) = (U * Pp * Uᴴ) * (U * A0 * Uᴴ) ∧
      U * (1 - Pp) * Uᴴ = 1 - U * Pp * Uᴴ ∧
      (U * A0 * Uᴴ) * (U * dP * Uᴴ) - (U * dP * Uᴴ) * (U * A0 * Uᴴ) =
        (U * Pp * Uᴴ) * (U * V * Uᴴ) - (U * V * Uᴴ) * (U * Pp * Uᴴ)) := by
  intro A0 Pp V dP
  have hΔ0 : (Δ : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt hΔ)
  have h2Δ0 : (2 * (Δ : ℂ)) ≠ 0 := mul_ne_zero (by norm_num) hΔ0
  have hsylv : A0 * dP - dP * A0 = Pp * V - V * Pp := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [A0, Pp, V, dP]
    · field_simp [hΔ0]; ring
    · field_simp [hΔ0]; ring
  refine ⟨hsylv, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro X hX00 hX11
    constructor
    · intro hX
      ext i j
      fin_cases i <;> fin_cases j
      · simp [dP, V, hX00]
      · have h01 := congr_fun (congr_fun hX 0) 1
        simp only [Matrix.sub_apply, Matrix.mul_apply, Fin.sum_univ_two, A0, Pp, V,
          Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
          Matrix.cons_val_fin_one, zero_mul, mul_zero, add_zero, zero_add, one_mul, sub_zero] at h01
        have hlin : (2 * (Δ : ℂ)) * X 0 1 = v := by linear_combination h01
        simp only [dP, V, Matrix.smul_apply, smul_eq_mul, Matrix.of_apply, Matrix.cons_val',
          Matrix.cons_val_fin_one, Complex.ofReal_inv, Complex.ofReal_mul, Complex.ofReal_ofNat]
        calc X 0 1 = (2 * (Δ : ℂ))⁻¹ * ((2 * (Δ : ℂ)) * X 0 1) := by
              rw [← mul_assoc, inv_mul_cancel₀ h2Δ0, one_mul]
          _ = (2 * (Δ : ℂ))⁻¹ * v := by rw [hlin]
      · have h10 := congr_fun (congr_fun hX 1) 0
        simp only [Matrix.sub_apply, Matrix.mul_apply, Fin.sum_univ_two, A0, Pp, V,
          Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
          Matrix.cons_val_fin_one, zero_mul, mul_zero, add_zero, zero_add, mul_one, zero_sub] at h10
        have hlin : (2 * (Δ : ℂ)) * X 1 0 = star v := by linear_combination -h10
        simp only [dP, V, Matrix.smul_apply, smul_eq_mul, Matrix.of_apply, Matrix.cons_val',
          Matrix.cons_val_fin_one, Complex.ofReal_inv, Complex.ofReal_mul, Complex.ofReal_ofNat]
        calc X 1 0 = (2 * (Δ : ℂ))⁻¹ * ((2 * (Δ : ℂ)) * X 1 0) := by
              rw [← mul_assoc, inv_mul_cancel₀ h2Δ0, one_mul]
          _ = (2 * (Δ : ℂ))⁻¹ * star v := by rw [hlin]
      · simp [dP, V, hX11]
    · intro hXeq
      rw [hXeq]; exact hsylv
  · simp only [dP, V, Matrix.smul_apply, smul_eq_mul, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
      Complex.normSq_mul, Complex.normSq_ofReal, Complex.normSq_zero, mul_zero, zero_add, add_zero]
    have hinv : ((2 * Δ)⁻¹) * ((2 * Δ)⁻¹) = (4 * Δ ^ 2)⁻¹ := by
      field_simp [ne_of_gt hΔ]; ring
    rw [← mul_add, hinv, div_eq_inv_mul]
  · have hPp2 : Pp * Pp = Pp := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Pp, Matrix.mul_apply, Fin.sum_univ_two]
    calc (U * Pp * Uᴴ) * (U * Pp * Uᴴ)
        = U * Pp * (Uᴴ * U) * Pp * Uᴴ := by simp [Matrix.mul_assoc]
      _ = U * (Pp * Pp) * Uᴴ := by rw [hU2, Matrix.mul_one]; simp [Matrix.mul_assoc]
      _ = U * Pp * Uᴴ := by rw [hPp2]
  · have hcomm : A0 * Pp = Pp * A0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [A0, Pp, Matrix.mul_apply, Fin.sum_univ_two]
    calc (U * A0 * Uᴴ) * (U * Pp * Uᴴ)
        = U * A0 * (Uᴴ * U) * Pp * Uᴴ := by simp [Matrix.mul_assoc]
      _ = U * (A0 * Pp) * Uᴴ := by rw [hU2, Matrix.mul_one]; simp [Matrix.mul_assoc]
      _ = U * (Pp * A0) * Uᴴ := by rw [hcomm]
      _ = U * Pp * (Uᴴ * U) * A0 * Uᴴ := by rw [hU2, Matrix.mul_one]; simp [Matrix.mul_assoc]
      _ = (U * Pp * Uᴴ) * (U * A0 * Uᴴ) := by simp [Matrix.mul_assoc]
  · rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, hU1]
  · have hconj_mul : ∀ M N : Matrix (Fin 2) (Fin 2) ℂ,
        (U * M * Uᴴ) * (U * N * Uᴴ) = U * (M * N) * Uᴴ := fun M N => by
      calc (U * M * Uᴴ) * (U * N * Uᴴ) = U * M * (Uᴴ * U) * N * Uᴴ := by simp [Matrix.mul_assoc]
        _ = U * (M * N) * Uᴴ := by rw [hU2, Matrix.mul_one]; simp [Matrix.mul_assoc]
    rw [hconj_mul, hconj_mul, hconj_mul, hconj_mul, ← Matrix.sub_mul, ← Matrix.mul_sub,
      ← Matrix.sub_mul, ← Matrix.mul_sub, hsylv]

/-! ### Part 4: Scoped Collapse-Subclass Obstructions (Unitary Extremality & Global-Hamiltonian Milburn) -/

/-- **Unitary-Channel Extremality Theorem** (arbitrary finite `d ≥ 1`, arbitrary Kraus rank `r`):
    Verbatim scope: finite-dimensional Kraus extremality — if a CPTP channel
    `Φ(ρ) = ∑_{a : Fin r} K_a ρ K_aᴴ` equals unitary conjugation `U ρ Uᴴ` for ALL `d × d` matrices `ρ`
    (with `Uᴴ * U = 1`, `U * Uᴴ = 1`), then EVERY Kraus operator is a scalar multiple of `U`:
    `∃ c : Fin r → ℂ, (∀ a, K_a = c a • U) ∧ ∑ a, |c a|² = 1`.
    (Establishes that any non-trivial Layer-2 collapse decomposition must modify Layer-1 away from
    exact unitary conjugation; does not itself exclude non-unitary collapse channels.) -/
theorem unitary_channel_extremality {d r : ℕ} (hd : 1 ≤ d)
    (U : Matrix (Fin d) (Fin d) ℂ) (hU1 : Uᴴ * U = 1) (hU2 : U * Uᴴ = 1)
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hchan : ∀ ρ : Matrix (Fin d) (Fin d) ℂ, ∑ a : Fin r, K a * ρ * (K a)ᴴ = U * ρ * Uᴴ) :
    ∃ c : Fin r → ℂ, (∀ a : Fin r, K a = c a • U) ∧ (∑ a : Fin r, Complex.normSq (c a) = 1) := by
  let M : Fin r → Matrix (Fin d) (Fin d) ℂ := fun a => Uᴴ * K a
  have hM_chan : ∀ ρ : Matrix (Fin d) (Fin d) ℂ, ∑ a : Fin r, M a * ρ * (M a)ᴴ = ρ := by
    intro ρ
    calc ∑ a : Fin r, M a * ρ * (M a)ᴴ
        = ∑ a : Fin r, Uᴴ * (K a * ρ * (K a)ᴴ) * U := by
          refine Finset.sum_congr rfl fun a _ => ?_
          simp only [M, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
      _ = Uᴴ * (∑ a : Fin r, K a * ρ * (K a)ᴴ) * U := by
          rw [Matrix.mul_sum, Finset.sum_mul]
      _ = Uᴴ * (U * ρ * Uᴴ) * U := by rw [hchan ρ]
      _ = (Uᴴ * U) * ρ * (Uᴴ * U) := by simp [Matrix.mul_assoc]
      _ = ρ := by rw [hU1, Matrix.one_mul, Matrix.mul_one]
  -- Evaluate on rank-1 matrix unit E_{ij}
  have hunit_eval : ∀ (i j p q : Fin d),
      ∑ a : Fin r, M a p i * star (M a q j) = if p = i ∧ q = j then 1 else 0 := by
    intro i j p q
    let Eij : Matrix (Fin d) (Fin d) ℂ := Matrix.of fun x y => if x = i ∧ y = j then 1 else 0
    have h := congr_fun (congr_fun (hM_chan Eij) p) q
    simp only [Matrix.sum_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, Eij, Matrix.of_apply] at h
    rw [← h]
    refine Finset.sum_congr rfl fun a _ => ?_
    symm
    rw [Finset.sum_eq_single j]
    · rw [Finset.sum_eq_single i]
      · simp
      · intro x _ hx; simp [hx]
      · intro h'; exact absurd (Finset.mem_univ _) h'
    · intro y _ hy
      have hz : ∑ x : Fin d, M a p x * (if x = i ∧ y = j then (1 : ℂ) else 0) = 0 :=
        Finset.sum_eq_zero fun x _ => by simp [hy]
      rw [hz, zero_mul]
    · intro h'; exact absurd (Finset.mem_univ _) h'
  -- Step 1: Every M a is diagonal (take i = j, p = q ≠ i)
  have hM_off : ∀ a : Fin r, ∀ p i : Fin d, p ≠ i → M a p i = 0 := by
    intro a p i hpi
    have h0 := congr_arg Complex.re (hunit_eval i i p p)
    simp only [hpi, false_and, ↓reduceIte, Complex.zero_re, Complex.re_sum] at h0
    have hns : ∑ a' : Fin r, Complex.normSq (M a' p i) = 0 := by
      rw [← h0]
      refine Finset.sum_congr rfl fun a' _ => ?_
      simp [Complex.normSq_apply]
    have ha0 : Complex.normSq (M a p i) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Complex.normSq_nonneg _)).mp hns a (Finset.mem_univ a)
    exact Complex.normSq_eq_zero.mp ha0
  -- Step 2: Diagonal entries are equal across all i, j ∈ Fin d via ∑_a |M a i i - M a j j|^2 = 0
  have hM_diag_eq : ∀ a : Fin r, ∀ i j : Fin d, M a i i = M a j j := by
    intro a i j
    have hii := congr_arg Complex.re (hunit_eval i i i i)
    have hjj := congr_arg Complex.re (hunit_eval j j j j)
    have hij := congr_arg Complex.re (hunit_eval i j i j)
    simp only [and_self, ↓reduceIte, Complex.one_re, Complex.re_sum] at hii hjj hij
    have hdiff : ∑ a' : Fin r, Complex.normSq (M a' i i - M a' j j) = 0 := by
      have hexp : ∀ a' : Fin r,
          Complex.normSq (M a' i i - M a' j j) =
            (M a' i i * star (M a' i i)).re + (M a' j j * star (M a' j j)).re -
            2 * (M a' i i * star (M a' j j)).re := by
        intro a'
        simp [Complex.normSq_apply]; ring
      simp_rw [hexp, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
      linarith
    have ha0 : Complex.normSq (M a i i - M a j j) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Complex.normSq_nonneg _)).mp hdiff a (Finset.mem_univ a)
    exact sub_eq_zero.mp (Complex.normSq_eq_zero.mp ha0)
  -- Step 3: Set c a := M a 0 0, then M a = c a • 1, so K a = U * M a = c a • U and ∑ |c a|^2 = 1!
  let i0 : Fin d := ⟨0, hd⟩
  refine ⟨fun a => M a i0 i0, ?_, ?_⟩
  · intro a
    have hMa : M a = M a i0 i0 • (1 : Matrix (Fin d) (Fin d) ℂ) := by
      ext p q
      by_cases hpq : p = q
      · subst hpq; simp [hM_diag_eq a p i0]
      · simp [hpq, hM_off a p q hpq]
    calc K a = (U * Uᴴ) * K a := by rw [hU2, Matrix.one_mul]
      _ = U * M a := by simp [M, Matrix.mul_assoc]
      _ = U * (M a i0 i0 • 1) := congr_arg (U * ·) hMa
      _ = M a i0 i0 • U := by rw [Matrix.mul_smul, Matrix.mul_one]
  · have h0 := congr_arg Complex.re (hunit_eval i0 i0 i0 i0)
    simp only [and_self, ↓reduceIte, Complex.one_re, Complex.re_sum] at h0
    rw [← h0]
    refine Finset.sum_congr rfl fun a _ => ?_
    simp [Complex.normSq_apply]

/-- Matrix commutator `[A, B] = A * B - B * A`. -/
def matComm {α : Type*} [Fintype α] [DecidableEq α] (A B : Matrix α α ℂ) : Matrix α α ℂ :=
  A * B - B * A

/-- **Global-Hamiltonian Milburn Intrinsic-Decoherence Cluster-Decomposition Violation Theorem**:
    Verbatim scope: applies specifically to global-Hamiltonian Milburn intrinsic decoherence
    `-(γ_0 / 2) • [H, [H, ρ]]` for two completely non-interacting subsystems
    `H = H_A ⊗ₖ 1_B + 1_A ⊗ₖ H_B` in a product state `ρ = ρ_A ⊗ₖ ρ_B` (does NOT apply to spatially
    local CSL or independent local-subsystem Lindbladians). The double-commutator dissipator equals:
      `(-(γ_0 / 2) • [H_A, [H_A, ρ_A]]) ⊗ₖ ρ_B + ρ_A ⊗ₖ (-(γ_0 / 2) • [H_B, [H_B, ρ_B]])`
      `- γ_0 • ([H_A, ρ_A] ⊗ₖ [H_B, ρ_B])`,
    producing a STRICTLY NONZERO instantaneous non-local cross-correlation term
    `-γ_0 • ([H_A, ρ_A] ⊗ₖ [H_B, ρ_B]) ≠ 0` whenever `γ_0 ≠ 0`, `[H_A, ρ_A] ≠ 0`, and `[H_B, ρ_B] ≠ 0`! -/
theorem milburn_cluster_decomposition_violation {dA dB : ℕ}
    (γ₀ : ℂ) (H_A ρ_A : Matrix (Fin dA) (Fin dA) ℂ) (H_B ρ_B : Matrix (Fin dB) (Fin dB) ℂ) :
    let H : Matrix (Fin dA × Fin dB) (Fin dA × Fin dB) ℂ :=
      H_A ⊗ₖ (1 : Matrix (Fin dB) (Fin dB) ℂ) + (1 : Matrix (Fin dA) (Fin dA) ℂ) ⊗ₖ H_B
    let ρ : Matrix (Fin dA × Fin dB) (Fin dA × Fin dB) ℂ := ρ_A ⊗ₖ ρ_B
    let D_milburn := -(γ₀ / 2) • matComm H (matComm H ρ)
    let D_local := (-(γ₀ / 2) • matComm H_A (matComm H_A ρ_A)) ⊗ₖ ρ_B +
      ρ_A ⊗ₖ (-(γ₀ / 2) • matComm H_B (matComm H_B ρ_B))
    let D_cross := -γ₀ • (matComm H_A ρ_A ⊗ₖ matComm H_B ρ_B)
    (D_milburn = D_local + D_cross) ∧
    (γ₀ ≠ 0 → matComm H_A ρ_A ≠ 0 → matComm H_B ρ_B ≠ 0 → D_cross ≠ 0) := by
  intro H ρ D_milburn D_local D_cross
  have hk_add_l : ∀ (X Y : Matrix (Fin dA) (Fin dA) ℂ) (Z : Matrix (Fin dB) (Fin dB) ℂ),
      (X + Y) ⊗ₖ Z = X ⊗ₖ Z + Y ⊗ₖ Z := fun X Y Z => by
    ext ⟨i, k⟩ ⟨j, l⟩; simp [Matrix.kroneckerMap_apply, add_mul]
  have hk_add_r : ∀ (X : Matrix (Fin dA) (Fin dA) ℂ) (Y Z : Matrix (Fin dB) (Fin dB) ℂ),
      X ⊗ₖ (Y + Z) = X ⊗ₖ Y + X ⊗ₖ Z := fun X Y Z => by
    ext ⟨i, k⟩ ⟨j, l⟩; simp [Matrix.kroneckerMap_apply, mul_add]
  have hk_sub_l : ∀ (X Y : Matrix (Fin dA) (Fin dA) ℂ) (Z : Matrix (Fin dB) (Fin dB) ℂ),
      (X - Y) ⊗ₖ Z = X ⊗ₖ Z - Y ⊗ₖ Z := fun X Y Z => by
    ext ⟨i, k⟩ ⟨j, l⟩; simp [Matrix.kroneckerMap_apply, sub_mul]
  have hk_sub_r : ∀ (X : Matrix (Fin dA) (Fin dA) ℂ) (Y Z : Matrix (Fin dB) (Fin dB) ℂ),
      X ⊗ₖ (Y - Z) = X ⊗ₖ Y - X ⊗ₖ Z := fun X Y Z => by
    ext ⟨i, k⟩ ⟨j, l⟩; simp [Matrix.kroneckerMap_apply, mul_sub]
  have hk_smul_l : ∀ (c : ℂ) (X : Matrix (Fin dA) (Fin dA) ℂ) (Z : Matrix (Fin dB) (Fin dB) ℂ),
      (c • X) ⊗ₖ Z = c • (X ⊗ₖ Z) := fun c X Z => by
    ext ⟨i, k⟩ ⟨j, l⟩; simp [Matrix.kroneckerMap_apply, mul_assoc]
  have hk_smul_r : ∀ (c : ℂ) (X : Matrix (Fin dA) (Fin dA) ℂ) (Z : Matrix (Fin dB) (Fin dB) ℂ),
      X ⊗ₖ (c • Z) = c • (X ⊗ₖ Z) := fun c X Z => by
    ext ⟨i, k⟩ ⟨j, l⟩; simp [Matrix.kroneckerMap_apply]; ring
  have hcomm1 : ∀ (X : Matrix (Fin dA) (Fin dA) ℂ) (Y : Matrix (Fin dB) (Fin dB) ℂ),
      matComm H (X ⊗ₖ Y) = matComm H_A X ⊗ₖ Y + X ⊗ₖ matComm H_B Y := by
    intro X Y
    simp only [matComm, H, Matrix.add_mul, Matrix.mul_add, ← Matrix.mul_kronecker_mul,
      Matrix.one_mul, Matrix.mul_one, hk_sub_l, hk_sub_r]
    abel
  have hcomm2 : matComm H (matComm H ρ) =
      matComm H_A (matComm H_A ρ_A) ⊗ₖ ρ_B +
      (matComm H_A ρ_A ⊗ₖ matComm H_B ρ_B + matComm H_A ρ_A ⊗ₖ matComm H_B ρ_B) +
      ρ_A ⊗ₖ matComm H_B (matComm H_B ρ_B) := by
    rw [hcomm1 ρ_A ρ_B]
    have hadd : matComm H (matComm H_A ρ_A ⊗ₖ ρ_B + ρ_A ⊗ₖ matComm H_B ρ_B) =
        matComm H (matComm H_A ρ_A ⊗ₖ ρ_B) + matComm H (ρ_A ⊗ₖ matComm H_B ρ_B) := by
      simp only [matComm, Matrix.mul_add, Matrix.add_mul]; abel
    rw [hadd, hcomm1 (matComm H_A ρ_A) ρ_B, hcomm1 ρ_A (matComm H_B ρ_B)]
    abel
  constructor
  · dsimp only [D_milburn, D_local, D_cross]
    rw [hcomm2, smul_add, smul_add, smul_add, hk_smul_l, hk_smul_r]
    ext ⟨i, k⟩ ⟨j, l⟩
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
    ring
  · intro hγ hA hB h0
    have hexA : ∃ i j : Fin dA, matComm H_A ρ_A i j ≠ 0 := by
      by_contra hno
      push Not at hno
      apply hA; ext i j; exact hno i j
    have hexB : ∃ k l : Fin dB, matComm H_B ρ_B k l ≠ 0 := by
      by_contra hno
      push Not at hno
      apply hB; ext k l; exact hno k l
    obtain ⟨i, j, hij⟩ := hexA
    obtain ⟨k, l, hkl⟩ := hexB
    have he := congr_fun (congr_fun h0 (i, k)) (j, l)
    simp only [D_cross, Matrix.smul_apply, smul_eq_mul, Matrix.kroneckerMap_apply,
      Matrix.zero_apply, neg_mul, neg_eq_zero] at he
    exact mul_ne_zero hγ (mul_ne_zero hij hkl) he

end OSTQD_BFSS_HOLONOMY_QRF
