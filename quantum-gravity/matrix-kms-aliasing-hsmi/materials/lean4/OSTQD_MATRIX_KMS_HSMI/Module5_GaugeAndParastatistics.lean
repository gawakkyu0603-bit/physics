import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Combinatorics.Enumerative.Partition.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_MATRIX_KMS_HSMI.Module5_GaugeAndParastatistics

Machine-checked algebraic, differential, spectral, and combinatorial cores for gauge-singlet KMS
obstructions, finite-temperature supercharge Ward collapse, and the finite-`N` gauge-singlet
trichotomy across `D = 1`, `D = 2`, and `D ≥ 3`:

1. **Free 1-MQM Open-Index KMS Mismatch**:
   Exact thermal Bose-Einstein decomposition `(1 / 2) coth(β / 2) = 1 / 2 + 1 / (exp β - 1) > 1 / β`,
   specializing at `β = 1` to `(1 / 2) coth(1 / 2) > 1 > 1 / 2`, separating the ungauged
   open-index KMS value from the large-`N` gauge-singlet Fermi-sea value `1 / 2` (at which the
   Level-1 open-index KMS matrix `A` becomes singular with `det A = 0` and explicitly violates the
   finite-`β` open-index matrix KMS relaxation, both for 2-node right Gauss-Radau at `β = 1` and
   for single-node rational kernels at every `β > 0`).
2. **Finite-`T` Supercharge Commutator vs Anticommutator Theorem with `2 × 2` Witness**:
   Whenever `[ρ, Q] = 0`, `Tr(ρ [Q, O]) = 0` identically while `Tr(ρ {Q, O}) = 2 Tr(ρ Q O)`,
   which vanishes at `T = 0` (`ρ₀ Q = 0`) but is strictly nonzero at finite `T > 0`, certified
   by an explicit `ℤ₂`-graded `2 × 2` SUSY doublet witness (`Q² = E I₂`, `Tr(ρ {Q, O_F}) = 2√E > 0`).
3. **Finite-`N` Gauge-Singlet Trichotomy**:
   - **Howe `Sp(2D, ℝ)` Casimir Dichotomy**: `C₂(D, d) = (D / 4) d (d - 2D - 2)` exhibits exact
     `D = 1` degeneracy `C₂(1, 3) = C₂(1, 1) = -3 / 4` (enabling Vandermonde reduction to 1D),
     whereas `D = 2` has a unique strict global minimum `C₂(2, 3) = -9 / 2` over all `d ∈ ℝ`
     (no twin dimension), and `D ≥ 3` reflects `d = 3` to a strictly larger twin `2D - 1 > 3`.
   - **Weyl Limit-Point Criterion**: exact `HasDerivAt`-certified similarity transformation of the
     `d_⊥`-dimensional radial Laplacian yielding centrifugal coefficient
     `c(d_⊥) = (d_⊥ - 1)(d_⊥ - 3) / 4`, which for `D ≥ 2` satisfies the Weyl limit-point threshold
     `≥ 3 / 4` at collinear codimension `d_⊥ = 2D - 2` if and only if `D ≥ 3` (`D = 2` has
     `c(2) = -1/4 < 3/4`).
   - **`D = 2, N = 2` Constant-Shift Exclusion, `D_u`-Invariant Counterexample, and Full Howe
     `𝔤𝔩₂(ℝ)` Exclusion vs `D = 1` Neumann Invariance**:
     exact `HasDerivAt`-certified `SO(3)`-invariant Laplacian harmonicity `L₂(log Δ₂) = 0` and
     unitary dilation shift `D_u(log Δ₂ + α) = -3 (log Δ₂ + α + 4 / 3)` proving no constant-`α`
     shift is `D_u`-invariant, contrasted with exact zero-shift eigenfunction invariance of both
     `D = 1` Neumann (`r⁻¹`) and Dirichlet (`1`) modes. Crucially, `D_u` and `SO(2)` alone do NOT
     exclude all non-Friedrichs logarithmic extensions — witnessed explicitly by the scale-invariant
     logarithmic defect `f_α(u, v, w) = log(Δ₂ / (u + v)²) + α` satisfying `D_u(f_α) + 3 f_α = 0`
     and `R₁₂(f_α) = 0` — whereas the full Howe `𝔤𝔩₂(ℝ) = ℝ D_u ⊕ 𝔰𝔩₂(ℝ)` subalgebra
     (`H_fl, R₁₂, S_fl` annihilating `log Δ₂` while `H_fl(f_α) = -4(u - v)/(u + v)` and
     `S_fl(f_α) = -8w/(u + v)` fail to vanish, together with global `SL(2, ℝ)` transitivity on
     `∂𝒞 \ {0}` forcing constant `γ ≡ α`) eliminates EVERY local logarithmic extension.
   - **`D = 1` `Nat.Partition N` Multiplicity, Ambient 3D Uncertainty Exclusion of Neumann
     Branches, and `Tr(γ^I) = 0` Gauss-Law Cancellation for `H_BFSS ⪰ 0`**:
     exact `Nat.Partition N` combinatorial counts `p(1)=1, p(2)=2, p(3)=3, p(4)=5` and general
     lower bound `N ≥ 3 → 3 ≤ p(N)` via explicit bosonic/hook/fermionic partitions (which the
     Harish-Chandra–Levasseur–Stafford theorem links to radial `U(N)`-invariant symmetry sectors
     at `D = 1`); ambient 3D gauge-invariant canonical positivity
     `∑_{a=1}^3 (p_a - iλ x_a)ᴴ (p_a - iλ x_a) ⪰ 0` forcing `r² p² ≥ 9 / 4` and excluding every
     radial state with `r² p² < 9 / 4` (including the 1D Neumann harmonic ground state `r² p² = 1/4`
     and certified rational ED enclosures of the `D = 1, N = 2` Neumann branch at `β = 1` for
     `g_rad ∈ {1/16, 1/4, 1}`), complemented by the exact free half-line Neumann oscillator
     temperature boundary `9 / 4 ≤ (1/2 + 2 / (exp(2β) - 1))² ↔ β ≤ (1/2) log 3` separating
     low-to-moderate temperature exclusion (`β > (1/2) log 3`, e.g. `β = 1`) from high-temperature
     non-exclusion (`0 < β ≤ (1/2) log 3`, e.g. `β = 1/4`); universal Clifford tracelessness
     `Tr(γ^I) = 0` (`D ≥ 2`) forcing exact Gauss-law cancellation in the 16-supercharge BFSS algebra
     `H_BFSS = (1/16) ∑_α Q_α² ⪰ 0` even outside the gauge-singlet sector, with exact BPS kernel
     characterization `⟨v, H_BFSS v⟩ = 0 ↔ ∀ α, Q_α v = 0`.
-/

open scoped BigOperators Matrix ComplexOrder
open Complex Matrix

namespace OSTQD_MATRIX_KMS_HSMI

/-! ### Part 1: Free 1-MQM Open-Index KMS Mismatch -/

/-- Exact thermal harmonic oscillator coordinate expectation `(1 / 2) coth(β / 2)`. -/
noncomputable def freeOscThermalX2 (β : ℝ) : ℝ :=
  (1 / 2 : ℝ) * (Real.cosh (β / 2) / Real.sinh (β / 2))

private lemma sinh_pos_local {y : ℝ} (hy : 0 < y) : 0 < Real.sinh y := by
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

private lemma y_cosh_gt_sinh_local {y : ℝ} (hy : 0 < y) : Real.sinh y < y * Real.cosh y := by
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
  have hcs_pos : 0 < c * Real.sinh c := mul_pos hc0 (sinh_pos_local hc0)
  rw [hq0, sub_zero, sub_zero] at hslope
  have hqy_pos : 0 < q y := (div_pos_iff_of_pos_right hy).mp (hslope ▸ hcs_pos)
  dsimp only [q] at hqy_pos
  linarith

/-- Free 1-MQM open-index KMS mismatch theorem:
    1. For every `β > 0`, `(1 / 2) coth(β / 2) = 1 / 2 + 1 / (exp β - 1) > max(1 / β, 1 / 2)`.
    2. At `β = 1`, `(1 / 2) coth(1 / 2) > 1 > 1 / 2`, strictly separating the open-index planar
       KMS value from the large-`N` gauge-singlet value `1 / 2`.
    3. At the gauge-singlet point `x₂ = p₂ = 1 / 2`, the Level-1 open-index matrices
       `A = C = !![1/2, i/2; -i/2, 1/2]` and `B = Aᵀ` have `det A = 0` with `A [1, i] = 0`,
       and strictly violate the finite-`β` open-index matrix KMS relaxation:
       - at `β = 1`, even the 2-node right Gauss-Radau outer relaxation `R₂(A, B)` fails
         (`¬ (C - R₂).PosSemidef`, witnessed by `u = [1, -i]` giving `uᴴ C u = 2 < 5 = uᴴ R₂ u`),
       - for EVERY `β > 0`, the division-free kernel at `s = 1 / (2β + 1) ∈ (0, 1)` strictly
         exceeds `β C` on `u = [1, -i]`, proving `¬ (β C - K_s(A, B)).PosSemidef`. -/
theorem free_1mqm_open_index_kms_mismatch :
    (∀ β : ℝ, 0 < β →
      freeOscThermalX2 β = (1 / 2 : ℝ) + 1 / (Real.exp β - 1) ∧
      β⁻¹ < freeOscThermalX2 β ∧
      (1 / 2 : ℝ) < freeOscThermalX2 β) ∧
    ((1 / 2 : ℝ) < 1 ∧ 1 < freeOscThermalX2 1) ∧
    (let A : Matrix (Fin 2) (Fin 2) ℂ :=
        !![((1 / 2 : ℝ) : ℂ), Complex.I / 2; -(Complex.I / 2), ((1 / 2 : ℝ) : ℂ)]
     let B : Matrix (Fin 2) (Fin 2) ℂ :=
        !![((1 / 2 : ℝ) : ℂ), -(Complex.I / 2); Complex.I / 2, ((1 / 2 : ℝ) : ℂ)]
     let v : Fin 2 → ℂ := ![1, Complex.I]
     let u : Fin 2 → ℂ := ![1, -Complex.I]
     let D13 : Matrix (Fin 2) (Fin 2) ℂ := ((2 / 3 : ℝ) : ℂ) • B + ((1 / 3 : ℝ) : ℂ) • A
     let D13inv : Matrix (Fin 2) (Fin 2) ℂ := ((3 / 2 : ℝ) : ℂ) • B + ((3 : ℝ) : ℂ) • A
     let R2 : Matrix (Fin 2) (Fin 2) ℂ :=
       (A - B) + ((3 / 4 : ℝ) * (2 / 3 : ℝ) : ℂ) • ((A - B) * D13inv * (A - B))
     v ≠ 0 ∧ A.mulVec v = 0 ∧ A.det = 0 ∧
     B.mulVec u = 0 ∧ D13 * D13inv = 1 ∧ D13inv * D13 = 1 ∧
     (star u ⬝ᵥ A *ᵥ u).re = 2 ∧ (star u ⬝ᵥ R2 *ᵥ u).re = 5 ∧
     ¬ (A - R2).PosSemidef ∧
     (∀ β : ℝ, 0 < β →
       let s : ℝ := 1 / (2 * β + 1)
       let Ds : Matrix (Fin 2) (Fin 2) ℂ := ((1 - s : ℝ) : ℂ) • B + (s : ℂ) • A
       let Dsinv : Matrix (Fin 2) (Fin 2) ℂ := (((1 - s)⁻¹ : ℝ) : ℂ) • B + ((s⁻¹ : ℝ) : ℂ) • A
       let Ks : Matrix (Fin 2) (Fin 2) ℂ :=
         (A - B) + ((1 - s : ℝ) : ℂ) • ((A - B) * Dsinv * (A - B))
       0 < s ∧ s < 1 ∧ Ds * Dsinv = 1 ∧ Dsinv * Ds = 1 ∧
       ¬ ((β : ℂ) • A - Ks).PosSemidef)) := by
  have hgen : ∀ β : ℝ, 0 < β →
      freeOscThermalX2 β = (1 / 2 : ℝ) + 1 / (Real.exp β - 1) ∧
      β⁻¹ < freeOscThermalX2 β ∧
      (1 / 2 : ℝ) < freeOscThermalX2 β := by
    intro β hβ
    have hhalf : 0 < β / 2 := by linarith
    have hsh_pos : 0 < Real.sinh (β / 2) := sinh_pos_local hhalf
    have hexp_gt1 : 1 < Real.exp β := Real.one_lt_exp_iff.mpr hβ
    have hden_pos : 0 < Real.exp β - 1 := by linarith
    have hdecomp : freeOscThermalX2 β = (1 / 2 : ℝ) + 1 / (Real.exp β - 1) := by
      unfold freeOscThermalX2
      rw [Real.cosh_eq, Real.sinh_eq]
      have hsq : Real.exp (β / 2) * Real.exp (β / 2) = Real.exp β := by
        rw [← Real.exp_add]; congr 1; ring
      have hinv : Real.exp (β / 2) * Real.exp (-(β / 2)) = 1 := by
        rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
      have hsh_ne : Real.exp (β / 2) - Real.exp (-(β / 2)) ≠ 0 := by
        intro h0
        have : Real.sinh (β / 2) = 0 := by rw [Real.sinh_eq, h0, zero_div]
        linarith
      field_simp [hsh_ne, ne_of_gt hden_pos]
      rw [← hsq]
      linear_combination 2 * Real.exp (β / 2) * hinv
    have hgt_T : β⁻¹ < freeOscThermalX2 β := by
      unfold freeOscThermalX2
      have hgt := y_cosh_gt_sinh_local hhalf
      rw [inv_eq_one_div]
      have hrew : (1 / 2 : ℝ) * (Real.cosh (β / 2) / Real.sinh (β / 2)) =
          Real.cosh (β / 2) / (2 * Real.sinh (β / 2)) := by ring
      rw [hrew, div_lt_div_iff₀ hβ (by positivity)]
      linarith
    have hgt_half : (1 / 2 : ℝ) < freeOscThermalX2 β := by
      rw [hdecomp]
      have : 0 < 1 / (Real.exp β - 1) := div_pos one_pos hden_pos
      linarith
    exact ⟨hdecomp, hgt_T, hgt_half⟩
  refine ⟨hgen, ?_, ?_⟩
  · have h1 := (hgen 1 one_pos).2.1
    rw [inv_one] at h1
    exact ⟨by norm_num, h1⟩
  · intro A B v u D13 D13inv R2
    have hA2 : A * A = A := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A, Matrix.mul_apply, Fin.sum_univ_two]
      · ring_nf; rw [Complex.I_sq]; ring
      · ring
      · ring
      · ring_nf; rw [Complex.I_sq]; ring
    have hB2 : B * B = B := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [B, Matrix.mul_apply, Fin.sum_univ_two]
      · ring_nf; rw [Complex.I_sq]; ring
      · ring
      · ring
      · ring_nf; rw [Complex.I_sq]; ring
    have hAB : A * B = 0 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A, B, Matrix.mul_apply, Fin.sum_univ_two]
      · ring_nf; rw [Complex.I_sq]; ring
      · ring
      · ring
      · ring_nf; rw [Complex.I_sq]; ring
    have hBA : B * A = 0 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A, B, Matrix.mul_apply, Fin.sum_univ_two]
      · ring_nf; rw [Complex.I_sq]; ring
      · ring
      · ring
      · ring_nf; rw [Complex.I_sq]; ring
    have hAB_sum : B + A = 1 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [A, B] <;> ring
    have hAu : A.mulVec u = u := by
      funext i; fin_cases i
      · simp [A, u, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
        ring_nf; rw [Complex.I_sq]; ring
      · simp [A, u, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
        ring
    have hBu : B.mulVec u = 0 := by
      funext i; fin_cases i
      · simp [B, u, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
        ring_nf; rw [Complex.I_sq]; ring
      · simp [B, u, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
        ring
    have hu_norm : star u ⬝ᵥ u = 2 := by
      simp [u, dotProduct, Fin.sum_univ_two]
      norm_num
    have hdot_A : star u ⬝ᵥ A *ᵥ u = 2 := by rw [hAu, hu_norm]
    have hdot_B : star u ⬝ᵥ B *ᵥ u = 0 := by rw [hBu, dotProduct_zero]
    have hdiag_inv : ∀ (c1 c2 : ℂ), c1 ≠ 0 → c2 ≠ 0 →
        (c1 • B + c2 • A) * (c1⁻¹ • B + c2⁻¹ • A) = 1 ∧
        (c1⁻¹ • B + c2⁻¹ • A) * (c1 • B + c2 • A) = 1 := by
      intro c1 c2 hc1 hc2
      constructor
      · rw [Matrix.add_mul, Matrix.mul_add, Matrix.mul_add,
            Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
            Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
            hB2, hBA, hAB, hA2, smul_zero, smul_zero, smul_zero, smul_zero,
            add_zero, zero_add, smul_smul, smul_smul,
            mul_inv_cancel₀ hc1, mul_inv_cancel₀ hc2, one_smul, one_smul, hAB_sum]
      · rw [Matrix.add_mul, Matrix.mul_add, Matrix.mul_add,
            Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
            Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
            hB2, hBA, hAB, hA2, smul_zero, smul_zero, smul_zero, smul_zero,
            add_zero, zero_add, smul_smul, smul_smul,
            inv_mul_cancel₀ hc1, inv_mul_cancel₀ hc2, one_smul, one_smul, hAB_sum]
    have hquad_AB : ∀ (c1 c2 : ℂ),
        (A - B) * (c1 • B + c2 • A) * (A - B) = c1 • B + c2 • A := by
      intro c1 c2
      have h1 : (A - B) * (c1 • B + c2 • A) = -(c1 • B) + c2 • A := by
        rw [Matrix.sub_mul, Matrix.mul_add, Matrix.mul_add,
            Matrix.mul_smul, Matrix.mul_smul, Matrix.mul_smul, Matrix.mul_smul,
            hAB, hA2, hB2, hBA, smul_zero, smul_zero, zero_add, add_zero, sub_eq_add_neg]
        abel
      rw [h1, Matrix.add_mul, Matrix.mul_sub, Matrix.mul_sub,
          Matrix.neg_mul, Matrix.neg_mul,
          Matrix.smul_mul, Matrix.smul_mul, Matrix.smul_mul, Matrix.smul_mul,
          hBA, hB2, hA2, hAB, smul_zero, smul_zero]
      simp [sub_eq_add_neg]
    have hD13_inv := hdiag_inv ((2 / 3 : ℝ) : ℂ) ((1 / 3 : ℝ) : ℂ) (by norm_num) (by norm_num)
    have hD13_eq : D13inv = (((2 / 3 : ℝ) : ℂ)⁻¹ • B + ((1 / 3 : ℝ) : ℂ)⁻¹ • A) := by
      dsimp only [D13inv]; congr 1 <;> (congr 1; norm_num)
    have hR2_eq : R2 = ((5 / 2 : ℝ) : ℂ) • A - ((1 / 4 : ℝ) : ℂ) • B := by
      dsimp only [R2, D13inv]
      rw [hquad_AB]
      ext i j; fin_cases i <;> fin_cases j <;> simp [A, B] <;> ring
    have hR2_dot : star u ⬝ᵥ R2 *ᵥ u = 5 := by
      rw [hR2_eq, Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.smul_mulVec,
          dotProduct_sub, dotProduct_smul, dotProduct_smul, smul_eq_mul, smul_eq_mul,
          hdot_A, hdot_B]
      norm_num
    refine ⟨?_, ?_, ?_, hBu, by rw [hD13_eq]; exact hD13_inv.1, by rw [hD13_eq]; exact hD13_inv.2,
            by rw [hdot_A]; simp, by rw [hR2_dot]; simp, ?_, ?_⟩
    · intro hv0
      have h0 := congr_fun hv0 0
      simp [v] at h0
    · funext i
      fin_cases i
      · simp [A, v, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
        ring_nf; rw [Complex.I_sq]; ring
      · simp [A, v, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
        ring
    · simp [A, Matrix.det_fin_two]
      ring_nf; rw [Complex.I_sq]; ring
    · intro hpsd
      have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hpsd).2 u
      rw [Matrix.sub_mulVec, dotProduct_sub, hdot_A, hR2_dot] at hnn
      have hre := (Complex.le_def.mp hnn).1
      norm_num at hre
    · intro β hβ s Ds Dsinv Ks
      have hs0 : 0 < s := div_pos one_pos (by linarith)
      have hs1 : s < 1 := (div_lt_one (by linarith)).mpr (by linarith)
      have h1ms_pos : 0 < 1 - s := by linarith
      have hc1_ne : ((1 - s : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt h1ms_pos)
      have hc2_ne : (s : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (ne_of_gt hs0)
      have hinv := hdiag_inv ((1 - s : ℝ) : ℂ) (s : ℂ) hc1_ne hc2_ne
      have hDsinv_eq : Dsinv = ((1 - s : ℝ) : ℂ)⁻¹ • B + (s : ℂ)⁻¹ • A := by
        dsimp only [Dsinv]; simp [Complex.ofReal_inv]
      have hKs_dot : star u ⬝ᵥ Ks *ᵥ u = ((2 * s⁻¹ : ℝ) : ℂ) := by
        dsimp only [Ks]
        rw [hDsinv_eq, hquad_AB]
        rw [Matrix.add_mulVec, Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.add_mulVec,
            Matrix.smul_mulVec, Matrix.smul_mulVec,
            dotProduct_add, dotProduct_sub, dotProduct_smul, dotProduct_add,
            dotProduct_smul, dotProduct_smul, smul_eq_mul, smul_eq_mul, smul_eq_mul,
            hdot_A, hdot_B]
        have hs_ne : (s : ℂ) ≠ 0 := hc2_ne
        push_cast
        field_simp [hs_ne]
        ring
      refine ⟨hs0, hs1, by rw [hDsinv_eq]; exact hinv.1, by rw [hDsinv_eq]; exact hinv.2, ?_⟩
      intro hpsd
      have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hpsd).2 u
      rw [Matrix.sub_mulVec, Matrix.smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul,
          hdot_A, hKs_dot] at hnn
      have hre := (Complex.le_def.mp hnn).1
      have hs_inv : s⁻¹ = 2 * β + 1 := by dsimp only [s]; rw [one_div, inv_inv]
      simp only [Complex.sub_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
                 Complex.re_ofNat, Complex.im_ofNat, mul_zero, sub_zero, Complex.zero_re] at hre
      rw [hs_inv] at hre
      linarith

/-! ### Part 2: Finite-`T` Supercharge Commutator vs Anticommutator Theorem -/

/-- Finite-temperature supercharge commutator vs anticommutator theorem with explicit `2 × 2`
    `ℤ₂`-graded SUSY doublet witness:
    1. For any matrices `ρ, Q, O` with `ρ Q = Q ρ`, `Tr(ρ [Q, O]) = 0` identically, while
       `Tr(ρ {Q, O}) = 2 Tr(ρ Q O)`.
    2. At zero temperature (`ρ₀ Q = 0`), the anticommutator also vanishes (`Tr(ρ₀ {Q, O}) = 0`).
    3. At finite temperature `T > 0` on a `2 × 2` `ℤ₂`-graded SUSY doublet at energy `E > 0`,
       `Q` and `O_F` are strictly odd (`{F, Q} = 0, {F, O_F} = 0`), `Q² = E I₂`, `ρ = (1/2) I₂`
       commutes with `Q` and has `Tr(ρ) = 1`, `Tr(ρ [Q, O_F]) = 0`, yet
       `Tr(ρ {Q, O_F}) = 2 √E ≠ 0`. -/
theorem finite_T_supercharge_comm_vs_anticomm {n : ℕ}
    (ρ Q O : Matrix (Fin n) (Fin n) ℂ) (hComm : ρ * Q = Q * ρ) :
    ((ρ * (Q * O - O * Q)).trace = 0) ∧
    ((ρ * (Q * O + O * Q)).trace = 2 * (ρ * Q * O).trace) ∧
    (ρ * Q = 0 → (ρ * (Q * O + O * Q)).trace = 0) ∧
    (∀ E : ℝ, 0 < E →
      let F : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
      let qMat : Matrix (Fin 2) (Fin 2) ℂ := !![0, (Real.sqrt E : ℂ); (Real.sqrt E : ℂ), 0]
      let rhoMat : Matrix (Fin 2) (Fin 2) ℂ := ((1 / 2 : ℝ) : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)
      let oF : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
      F * F = 1 ∧
      F * qMat + qMat * F = 0 ∧
      F * oF + oF * F = 0 ∧
      qMatᴴ = qMat ∧
      qMat * qMat = (E : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
      rhoMat.trace = 1 ∧
      rhoMat * qMat = qMat * rhoMat ∧
      (rhoMat * (qMat * oF - oF * qMat)).trace = 0 ∧
      (rhoMat * (qMat * oF + oF * qMat)).trace = ((2 * Real.sqrt E : ℝ) : ℂ) ∧
      (rhoMat * (qMat * oF + oF * qMat)).trace ≠ 0) := by
  have htr_swap : (ρ * O * Q).trace = (ρ * Q * O).trace := by
    calc
      (ρ * O * Q).trace = (Q * (ρ * O)).trace := Matrix.trace_mul_comm (ρ * O) Q
      _ = ((Q * ρ) * O).trace := by rw [Matrix.mul_assoc]
      _ = (ρ * Q * O).trace := by rw [hComm]
  have hcomm0 : (ρ * (Q * O - O * Q)).trace = 0 := by
    rw [Matrix.mul_sub, Matrix.trace_sub, ← Matrix.mul_assoc, ← Matrix.mul_assoc, htr_swap, sub_self]
  have hanti : (ρ * (Q * O + O * Q)).trace = 2 * (ρ * Q * O).trace := by
    rw [Matrix.mul_add, Matrix.trace_add, ← Matrix.mul_assoc, ← Matrix.mul_assoc, htr_swap]
    ring
  refine ⟨hcomm0, hanti, ?_, ?_⟩
  · intro h0
    rw [hanti, h0, Matrix.zero_mul, Matrix.trace_zero, mul_zero]
  · intro E hE F qMat rhoMat oF
    have hsqE : (Real.sqrt E : ℂ) * (Real.sqrt E : ℂ) = (E : ℂ) := by
      rw [← Complex.ofReal_mul, Real.mul_self_sqrt (le_of_lt hE)]
    have hanti_val : (rhoMat * (qMat * oF + oF * qMat)).trace = ((2 * Real.sqrt E : ℝ) : ℂ) := by
      simp [rhoMat, qMat, oF, Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two]
      ring
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, hanti_val, ?_⟩
    · ext i j; fin_cases i <;> fin_cases j <;> simp [F, Matrix.mul_apply, Fin.sum_univ_two]
    · ext i j; fin_cases i <;> fin_cases j <;> simp [F, qMat]
    · ext i j; fin_cases i <;> fin_cases j <;> simp [F, oF]
    · ext i j; fin_cases i <;> fin_cases j <;> simp [qMat]
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [qMat, Matrix.mul_apply, Fin.sum_univ_two, hsqE]
    · simp [rhoMat, Matrix.trace, Matrix.diag]
    · simp [rhoMat]
    · simp [rhoMat, qMat, oF, Matrix.trace, Matrix.diag, Matrix.mul_apply]
    · rw [hanti_val]
      exact Complex.ofReal_ne_zero.mpr (by positivity)

/-! ### Part 3: Finite-`N` Gauge-Singlet Trichotomy -/

/-- Howe dual-pair `Sp(2D, ℝ)` quadratic Casimir `C₂(D, d) = (D / 4) d (d - 2D - 2)`. -/
noncomputable def howeSpCasimir (D d : ℝ) : ℝ :=
  (D / 4) * d * (d - 2 * D - 2)

/-- Radial centrifugal coefficient `c(d_⊥) = (d_⊥ - 1)(d_⊥ - 3) / 4`. -/
noncomputable def radialCentrifugal (dPerp : ℝ) : ℝ :=
  (dPerp - 1) * (dPerp - 3) / 4

/-- `SO(3)`-invariant Gram determinant `Δ₂(u₁, u₂, w) = u₁ u₂ - w²` for `D = 2, N = 2`. -/
def gramDet2 (u₁ u₂ w : ℝ) : ℝ :=
  u₁ * u₂ - w ^ 2

/-- Howe `Sp(2D, ℝ)` Casimir dichotomy:
    1. Reflection symmetry `C₂(D, 2D + 2 - d) = C₂(D, d)` around the unique vertex `d = D + 1`.
    2. `D = 1` degeneracy: `C₂(1, 3) = C₂(1, 1) = -3 / 4` (dimensional reduction `d = 3 ↔ d = 1`).
    3. `D = 2` unique global minimum at `d = 3`: `C₂(2, 3) = -9 / 2 < C₂(2, d)` for every `d ≠ 3`,
       ruling out any distinct twin dimension.
    4. `D ≥ 3`: the reflection twin `d' = 2D - 1` of `d = 3` satisfies `d' > 3`. -/
theorem howe_sp2d_casimir_dichotomy :
    (∀ D d : ℝ,
      howeSpCasimir D d = (D / 4) * ((d - (D + 1)) ^ 2 - (D + 1) ^ 2) ∧
      howeSpCasimir D (2 * D + 2 - d) = howeSpCasimir D d) ∧
    (howeSpCasimir 1 3 = howeSpCasimir 1 1 ∧ howeSpCasimir 1 3 = -(3 / 4 : ℝ)) ∧
    (howeSpCasimir 2 3 = -(9 / 2 : ℝ) ∧
     ∀ d : ℝ, d ≠ 3 → howeSpCasimir 2 3 < howeSpCasimir 2 d) ∧
    (∀ D : ℕ, 3 ≤ D →
      howeSpCasimir (D : ℝ) 3 = howeSpCasimir (D : ℝ) (2 * (D : ℝ) - 1) ∧
      (3 : ℝ) < 2 * (D : ℝ) - 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro D d
    unfold howeSpCasimir
    exact ⟨by ring, by ring⟩
  · unfold howeSpCasimir; norm_num
  · refine ⟨by unfold howeSpCasimir; norm_num, ?_⟩
    intro d hd
    unfold howeSpCasimir
    have hdiff : (2 / 4 : ℝ) * d * (d - 2 * 2 - 2) - (2 / 4 : ℝ) * 3 * (3 - 2 * 2 - 2) =
        (1 / 2 : ℝ) * (d - 3) ^ 2 := by ring
    have hsq : 0 < (d - 3) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hd)
    linarith
  · intro D hD
    have hD_r : (3 : ℝ) ≤ (D : ℝ) := by exact_mod_cast hD
    constructor
    · unfold howeSpCasimir; ring
    · linarith

/-- Weyl limit-point criterion at collinear codimension `d_⊥ = 2D - 2`:
    1. Exact `HasDerivAt`-certified similarity transformation of the `d_⊥`-dimensional radial
       Laplacian via `f(r) = r^{-(d_⊥ - 1)/2} u(r)` producing centrifugal potential
       `c(d_⊥) / r²` with `c(d_⊥) = (d_⊥ - 1)(d_⊥ - 3) / 4`.
    2. For `D ≥ 2` and `d_⊥ = 2D - 2`, the Weyl limit-point condition `c(d_⊥) ≥ 3 / 4` holds
       if and only if `D ≥ 3` (at `D = 2`, `d_⊥ = 2` gives `c(2) = -1 / 4 < 3 / 4`, Weyl
       limit-circle; for all `D ≥ 3`, `d_⊥ ≥ 4` gives `c(2D - 2) ≥ 3 / 4`, Weyl limit-point;
       at `D = 1`, collinearity of `≥ 2` vectors is vacuous and `d_⊥ = 0` formally evaluates
       to `c(0) = 3 / 4`). -/
theorem weyl_limit_point_collinear_codimension :
    (∀ (dPerp r : ℝ) (u u' u'' : ℝ → ℝ),
      0 < r →
      HasDerivAt u (u' r) r →
      HasDerivAt u' (u'' r) r →
      let α : ℝ := (dPerp - 1) / 2
      let f : ℝ → ℝ := fun t => t ^ (-α) * u t
      let f' : ℝ → ℝ := fun t => (-α) * t ^ (-α - 1) * u t + t ^ (-α) * u' t
      HasDerivAt f (f' r) r ∧
      HasDerivAt f'
        (r ^ (-α) * (u'' r - radialCentrifugal dPerp / r ^ 2 * u r) -
         (dPerp - 1) / r * f' r) r) ∧
    (radialCentrifugal 2 = -(1 / 4 : ℝ) ∧ radialCentrifugal 2 < 3 / 4) ∧
    (∀ D : ℕ, 2 ≤ D →
      (3 / 4 ≤ radialCentrifugal (2 * (D : ℝ) - 2) ↔ 3 ≤ D)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro dPerp r u u' u'' hr hu hu' α f f'
    have hr_ne : r ≠ 0 := ne_of_gt hr
    have hpow1 : HasDerivAt (fun t : ℝ => t ^ (-α)) ((-α) * r ^ (-α - 1)) r :=
      Real.hasDerivAt_rpow_const (Or.inl hr_ne)
    have hpow2 : HasDerivAt (fun t : ℝ => t ^ (-α - 1)) ((-α - 1) * r ^ (-α - 1 - 1)) r :=
      Real.hasDerivAt_rpow_const (Or.inl hr_ne)
    have hf : HasDerivAt f (f' r) r := by
      dsimp only [f, f']
      exact hpow1.mul hu
    have hf' : HasDerivAt f'
        (((-α) * ((-α - 1) * r ^ (-α - 1 - 1))) * u r + ((-α) * r ^ (-α - 1)) * u' r +
         (((-α) * r ^ (-α - 1)) * u' r + r ^ (-α) * u'' r)) r := by
      dsimp only [f']
      exact ((hpow2.const_mul (-α)).mul hu).add (hpow1.mul hu')
    refine ⟨hf, ?_⟩
    convert hf' using 1
    have hpow_sub1 : r ^ (-α - 1) = r ^ (-α) / r := by
      rw [Real.rpow_sub hr, Real.rpow_one]
    have hpow_sub2 : r ^ (-α - 1 - 1) = r ^ (-α) / r ^ 2 := by
      have h1 : -α - 1 - 1 = -α - 2 := by ring
      rw [h1, Real.rpow_sub hr, Real.rpow_two]
    dsimp only [f', α]
    unfold radialCentrifugal
    rw [hpow_sub1, hpow_sub2]
    field_simp [hr_ne]
    ring
  · unfold radialCentrifugal; norm_num
  · intro D hD
    unfold radialCentrifugal
    constructor
    · intro hge
      by_contra hlt
      have hD2 : D = 2 := by omega
      subst hD2
      norm_num at hge
    · intro h3
      have hD_r : (3 : ℝ) ≤ (D : ℝ) := by exact_mod_cast h3
      have hfac :
          ((2 * (D : ℝ) - 2 - 1) * (2 * (D : ℝ) - 2 - 3)) / 4 - 3 / 4 =
          ((D : ℝ) - 3) * ((D : ℝ) - 1) := by ring
      nlinarith

/-- `D = 2, N = 2` constant-`α` algebraic shift exclusion vs `D = 1` Neumann/Dirichlet invariance:
    1. Exact `HasDerivAt`-certified `SO(3)`-invariant Laplacian harmonicity `L₂(log Δ₂) = 0` for
       all `Δ₂ = u₁ u₂ - w² > 0` (certifying all 1st and 2nd partial derivatives of `log Δ₂`).
    2. Exact `HasDerivAt`-certified unitary dilation shift for `D = 2` (`3D / 2 = 3`):
         `D_u(log Δ₂ + α) = -3 (log Δ₂ + α + 4 / 3)`.
    3. Constant-`α` shift exclusion: no constant parameter `α ∈ ℝ` and eigenvalue `λ ∈ ℝ` satisfy
       `D_u(log Δ₂ + α) = λ (log Δ₂ + α)` identically for all `Δ₂ > 0`. Note that `D_u` alone does
       NOT exclude non-constant scale-invariant logarithmic defects such as
       `f_α(u, v, w) = log(Δ₂ / (u + v)²) + α`; elimination of ALL local logarithmic extensions
       requires the full Howe `𝔤𝔩₂(ℝ) = ℝ D_u ⊕ 𝔰𝔩₂(ℝ)` subalgebra, certified in
       `d2_n2_gl2_howe_exclusion_and_du_counterexample`.
    4. Exact contrast at `D = 1` (`3D / 2 = 3 / 2`): both Neumann (`r⁻¹`) and Dirichlet (`1`)
       modes are exact zero-shift eigenfunctions of `D_u^{(1)}` with eigenvalues `-1 / 2` and
       `-3 / 2`. -/
theorem d2_n2_algebraic_shift_exclusion_vs_d1_neumann :
    (∀ u₁ u₂ w : ℝ, 0 < gramDet2 u₁ u₂ w →
      let Δ := gramDet2 u₁ u₂ w
      HasDerivAt (fun x => Real.log (gramDet2 x u₂ w)) (u₂ / Δ) u₁ ∧
      HasDerivAt (fun y => Real.log (gramDet2 u₁ y w)) (u₁ / Δ) u₂ ∧
      HasDerivAt (fun z => Real.log (gramDet2 u₁ u₂ z)) (-(2 * w) / Δ) w ∧
      HasDerivAt (fun x => u₂ / gramDet2 x u₂ w) (-(u₂ ^ 2 / Δ ^ 2)) u₁ ∧
      HasDerivAt (fun y => u₁ / gramDet2 u₁ y w) (-(u₁ ^ 2 / Δ ^ 2)) u₂ ∧
      HasDerivAt (fun z => u₂ / gramDet2 u₁ u₂ z) (2 * w * u₂ / Δ ^ 2) w ∧
      HasDerivAt (fun z => u₁ / gramDet2 u₁ u₂ z) (2 * w * u₁ / Δ ^ 2) w ∧
      HasDerivAt (fun z => -(2 * z) / gramDet2 u₁ u₂ z) ((-2 * u₁ * u₂ - 2 * w ^ 2) / Δ ^ 2) w ∧
      6 * (u₂ / Δ + u₁ / Δ) +
      4 * u₁ * (-(u₂ ^ 2 / Δ ^ 2)) +
      4 * u₂ * (-(u₁ ^ 2 / Δ ^ 2)) +
      4 * w * (2 * w * u₂ / Δ ^ 2 + 2 * w * u₁ / Δ ^ 2) +
      (u₁ + u₂) * ((-2 * u₁ * u₂ - 2 * w ^ 2) / Δ ^ 2) = 0) ∧
    (∀ u₁ u₂ w α : ℝ, 0 < gramDet2 u₁ u₂ w →
      HasDerivAt
        (fun t : ℝ => -(t ^ (3 : ℕ) * (Real.log (gramDet2 (t ^ 2 * u₁) (t ^ 2 * u₂) (t ^ 2 * w)) + α)))
        (-3 * (Real.log (gramDet2 u₁ u₂ w) + α + 4 / 3)) 1) ∧
    (¬ ∃ α lam : ℝ, ∀ Δ : ℝ, 0 < Δ →
      -3 * (Real.log Δ + α + 4 / 3) = lam * (Real.log Δ + α)) ∧
    (∀ r : ℝ, 0 < r →
      HasDerivAt (fun t : ℝ => -(t ^ ((3 : ℝ) / 2) * (t * r)⁻¹)) (-(1 / 2 : ℝ) * r⁻¹) 1 ∧
      HasDerivAt (fun t : ℝ => -(t ^ ((3 : ℝ) / 2) * (1 : ℝ))) (-(3 / 2 : ℝ) * 1) 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro u₁ u₂ w hΔ_pos Δ
    have hΔ : Δ ≠ 0 := ne_of_gt hΔ_pos
    have hd_u₁ : HasDerivAt (fun x => gramDet2 x u₂ w) u₂ u₁ := by
      have h1 := ((hasDerivAt_id u₁).mul_const u₂).sub (hasDerivAt_const u₁ (w ^ 2))
      have hfn : (fun x => gramDet2 x u₂ w) = ((fun y => id y * u₂) - fun _ => w ^ 2) := by
        funext x; rfl
      rw [hfn]
      convert h1 using 1; ring
    have hd_u₂ : HasDerivAt (fun y => gramDet2 u₁ y w) u₁ u₂ := by
      have h1 := ((hasDerivAt_id u₂).const_mul u₁).sub (hasDerivAt_const u₂ (w ^ 2))
      have hfn : (fun y => gramDet2 u₁ y w) = ((fun y => u₁ * id y) - fun _ => w ^ 2) := by
        funext y; rfl
      rw [hfn]
      convert h1 using 1; ring
    have hd_w : HasDerivAt (fun z => gramDet2 u₁ u₂ z) (-(2 * w)) w := by
      have h1 := (hasDerivAt_const w (u₁ * u₂)).sub (hasDerivAt_pow 2 w)
      have hfn : (fun z => gramDet2 u₁ u₂ z) = ((fun _ => u₁ * u₂) - fun z => z ^ 2) := by
        funext z; rfl
      rw [hfn]
      convert h1 using 1; ring
    refine ⟨hd_u₁.log hΔ, hd_u₂.log hΔ, hd_w.log hΔ, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · have h := (hasDerivAt_const u₁ u₂).div hd_u₁ hΔ
      convert h using 1; field_simp [hΔ]; ring
    · have h := (hasDerivAt_const u₂ u₁).div hd_u₂ hΔ
      convert h using 1; field_simp [hΔ]; ring
    · have h := (hasDerivAt_const w u₂).div hd_w hΔ
      convert h using 1; field_simp [hΔ]; ring
    · have h := (hasDerivAt_const w u₁).div hd_w hΔ
      convert h using 1; field_simp [hΔ]; ring
    · have hnum : HasDerivAt (fun z : ℝ => -(2 * z)) (-2) w := by
        have h1 := ((hasDerivAt_id w).const_mul (2 : ℝ)).neg
        have hfn : (fun z : ℝ => -(2 * z)) = -fun y => (2 : ℝ) * id y := by funext z; rfl
        rw [hfn]
        convert h1 using 1; ring
      have h := hnum.div hd_w hΔ
      convert h using 1
      dsimp only [Δ, gramDet2] at hΔ ⊢
      field_simp [hΔ]; ring
    · dsimp only [Δ, gramDet2] at hΔ ⊢
      field_simp [hΔ]; ring
  · intro u₁ u₂ w α hΔ
    have hdet_scale : ∀ t : ℝ, gramDet2 (t ^ 2 * u₁) (t ^ 2 * u₂) (t ^ 2 * w) =
        t ^ 4 * gramDet2 u₁ u₂ w := fun t => by unfold gramDet2; ring
    have hlog_eq : ∀ᶠ t : ℝ in nhds (1 : ℝ),
        -(t ^ (3 : ℕ) * (Real.log (gramDet2 (t ^ 2 * u₁) (t ^ 2 * u₂) (t ^ 2 * w)) + α)) =
        -(t ^ (3 : ℕ) * (Real.log (gramDet2 u₁ u₂ w) + 4 * Real.log t + α)) := by
      filter_upwards [eventually_gt_nhds (by norm_num : (0 : ℝ) < 1)] with t ht
      rw [hdet_scale t, Real.log_mul (ne_of_gt (pow_pos ht 4)) (ne_of_gt hΔ), Real.log_pow]
      push_cast; ring
    have hderiv_rhs :
        HasDerivAt (fun t : ℝ => -(t ^ (3 : ℕ) * (Real.log (gramDet2 u₁ u₂ w) + 4 * Real.log t + α)))
          (-3 * (Real.log (gramDet2 u₁ u₂ w) + α + 4 / 3)) 1 := by
      have hp3 : HasDerivAt (fun t : ℝ => t ^ (3 : ℕ)) (3 * (1 : ℝ) ^ 2) 1 := by
        simpa using (hasDerivAt_pow 3 (1 : ℝ))
      have hlog : HasDerivAt (fun t : ℝ => Real.log t) (1 : ℝ)⁻¹ 1 :=
        Real.hasDerivAt_log one_ne_zero
      have hinner :
          HasDerivAt (fun t : ℝ => Real.log (gramDet2 u₁ u₂ w) + 4 * Real.log t + α)
            (0 + 4 * (1 : ℝ)⁻¹ + 0) 1 :=
        ((hasDerivAt_const 1 _).add (hlog.const_mul 4)).add (hasDerivAt_const 1 α)
      have hprod := (hp3.mul hinner).neg
      convert hprod using 1
      simp [Real.log_one]
      ring
    exact hderiv_rhs.congr_of_eventuallyEq hlog_eq
  · rintro ⟨α, lam, hall⟩
    have h1 := hall 1 one_pos
    have he := hall (Real.exp 1) (Real.exp_pos 1)
    rw [Real.log_one] at h1
    rw [Real.log_exp] at he
    have hlam : lam = -3 := by linarith
    rw [hlam] at h1
    linarith
  · intro r hr
    have hr_ne : r ≠ 0 := ne_of_gt hr
    constructor
    · have heq : ∀ᶠ t : ℝ in nhds (1 : ℝ),
          -(t ^ ((3 : ℝ) / 2) * (t * r)⁻¹) = -(t ^ ((1 : ℝ) / 2) * r⁻¹) := by
        filter_upwards [eventually_gt_nhds (by norm_num : (0 : ℝ) < 1)] with t ht
        rw [mul_inv, ← mul_assoc]
        congr 1
        have ht1 : t ^ ((3 : ℝ) / 2) * t⁻¹ = t ^ ((1 : ℝ) / 2) := by
          have : t⁻¹ = t ^ (-1 : ℝ) := (Real.rpow_neg_one t).symm
          rw [this, ← Real.rpow_add ht]
          congr 1; norm_num
        rw [ht1]
      have hd : HasDerivAt (fun t : ℝ => -(t ^ ((1 : ℝ) / 2) * r⁻¹)) (-(1 / 2 : ℝ) * r⁻¹) 1 := by
        have hp : HasDerivAt (fun t : ℝ => t ^ ((1 : ℝ) / 2))
            (((1 : ℝ) / 2) * (1 : ℝ) ^ (((1 : ℝ) / 2) - 1)) 1 :=
          Real.hasDerivAt_rpow_const (Or.inl one_ne_zero)
        have hm := (hp.mul_const r⁻¹).neg
        convert hm using 1
        simp
      exact hd.congr_of_eventuallyEq heq
    · have hp : HasDerivAt (fun t : ℝ => t ^ ((3 : ℝ) / 2))
          (((3 : ℝ) / 2) * (1 : ℝ) ^ (((3 : ℝ) / 2) - 1)) 1 :=
        Real.hasDerivAt_rpow_const (Or.inl one_ne_zero)
      have hm := (hp.mul_const (1 : ℝ)).neg
      convert hm using 1
      simp

/-- `D = 2, N = 2` Howe `𝔤𝔩₂(ℝ) = ℝ D_u ⊕ 𝔰𝔩₂(ℝ)` exclusion of all local logarithmic extensions
    and explicit `D_u`- and `SO(2)`-invariant counterexample:
    1. **Explicit `D_u`- and `SO(2)`-invariant counterexample**:
       For `f_α(u, v, w) = log(Δ₂(u, v, w) / (u + v)²) + α` on `Δ₂ > 0, u + v > 0`, exact
       `HasDerivAt`-certified partial derivatives `(∂_u f_α, ∂_v f_α, ∂_w f_α)` and the unitary
       dilation flow derivative certify both `D_u(f_α) + 3 f_α = 0` (zero shift) and
       `R₁₂(f_α) = 2w (∂_v f_α - ∂_u f_α) + (u - v) ∂_w f_α = 0`, showing that `D_u` and `SO(2)`
       alone do not exclude scale-invariant non-Friedrichs logarithmic defects.
    2. **Full `𝔰𝔩₂(ℝ)` annihilation of `log Δ₂`**:
       With `HasDerivAt`-certified partial derivatives of `log Δ₂`, all three Howe `𝔰𝔩₂(ℝ)`
       generators `H_fl = 2u ∂_u - 2v ∂_v`, `R₁₂ = 2w (∂_v - ∂_u) + (u - v) ∂_w`, and
       `S_fl = 2w (∂_v + ∂_u) + (u + v) ∂_w` annihilate `log Δ₂` identically on `Δ₂ > 0`.
    3. **Exclusion of `f_α` by `𝔰𝔩₂(ℝ)`**:
       On `Δ₂ > 0, u + v > 0`, `H_fl(f_α) = -4 (u - v) / (u + v)` (strictly nonzero whenever
       `u ≠ v`) and `S_fl(f_α) = -8 w / (u + v)` (strictly nonzero whenever `w ≠ 0`).
    4. **Global `SL(2, ℝ)` transitivity on `∂𝒞 \ {0}` and full `𝔤𝔩₂(ℝ)` exclusion**:
       Every `g ∈ SL(2, ℝ)` (`det g = 1`) preserves `Δ₂ = det M` under `M ↦ g M gᵀ`, and
       `SL(2, ℝ)` acts transitively on the collinear cone `∂𝒞 \ {0} = {(u, v, w) : u v = w²,
       u + v > 0}`. Hence any `SL(2, ℝ)`-invariant boundary parameter `γ` on `∂𝒞 \ {0}` is forced
       to be a constant `α ∈ ℝ`, which `D_u` then eliminates via the nonzero shift `+4 / 3`. -/
theorem d2_n2_gl2_howe_exclusion_and_du_counterexample :
    (∀ u v w α : ℝ, 0 < gramDet2 u v w → 0 < u + v →
      let Δ := gramDet2 u v w
      let f : ℝ → ℝ → ℝ → ℝ := fun x y z => Real.log (gramDet2 x y z / (x + y) ^ 2) + α
      let dfu : ℝ := v / Δ - 2 / (u + v)
      let dfv : ℝ := u / Δ - 2 / (u + v)
      let dfw : ℝ := -(2 * w) / Δ
      HasDerivAt (fun x => f x v w) dfu u ∧
      HasDerivAt (fun y => f u y w) dfv v ∧
      HasDerivAt (fun z => f u v z) dfw w ∧
      HasDerivAt (fun t : ℝ => -(t ^ (3 : ℕ) * f (t ^ 2 * u) (t ^ 2 * v) (t ^ 2 * w)))
        (-3 * f u v w) 1 ∧
      (-(3 * f u v w + (2 * u * dfu + 2 * v * dfv + 2 * w * dfw)) + 3 * f u v w = 0) ∧
      (2 * w * (dfv - dfu) + (u - v) * dfw = 0)) ∧
    (∀ u v w : ℝ, 0 < gramDet2 u v w →
      let Δ := gramDet2 u v w
      let dlu : ℝ := v / Δ
      let dlv : ℝ := u / Δ
      let dlw : ℝ := -(2 * w) / Δ
      HasDerivAt (fun x => Real.log (gramDet2 x v w)) dlu u ∧
      HasDerivAt (fun y => Real.log (gramDet2 u y w)) dlv v ∧
      HasDerivAt (fun z => Real.log (gramDet2 u v z)) dlw w ∧
      (2 * u * dlu - 2 * v * dlv = 0) ∧
      (2 * w * (dlv - dlu) + (u - v) * dlw = 0) ∧
      (2 * w * (dlv + dlu) + (u + v) * dlw = 0)) ∧
    (∀ u v w α : ℝ, 0 < gramDet2 u v w → 0 < u + v →
      let Δ := gramDet2 u v w
      let f : ℝ → ℝ → ℝ → ℝ := fun x y z => Real.log (gramDet2 x y z / (x + y) ^ 2) + α
      let dfu : ℝ := v / Δ - 2 / (u + v)
      let dfv : ℝ := u / Δ - 2 / (u + v)
      let dfw : ℝ := -(2 * w) / Δ
      let hFl : ℝ := 2 * u * dfu - 2 * v * dfv
      let sFl : ℝ := 2 * w * (dfv + dfu) + (u + v) * dfw
      HasDerivAt (fun x => f x v w) dfu u ∧
      HasDerivAt (fun y => f u y w) dfv v ∧
      HasDerivAt (fun z => f u v z) dfw w ∧
      hFl = -(4 * (u - v)) / (u + v) ∧
      sFl = -(8 * w) / (u + v) ∧
      (u ≠ v → hFl ≠ 0) ∧
      (w ≠ 0 → sFl ≠ 0)) ∧
    ((∀ (g M : Matrix (Fin 2) (Fin 2) ℝ), g.det = 1 → (g * M * gᵀ).det = M.det) ∧
     (∀ u v w : ℝ, u * v = w ^ 2 → 0 < u + v →
       ∃ g : Matrix (Fin 2) (Fin 2) ℝ,
         g.det = 1 ∧
         g * !![(1 : ℝ), 0; 0, 0] * gᵀ = !![u, w; w, v]) ∧
     (∀ γ : Matrix (Fin 2) (Fin 2) ℝ → ℝ,
       (∀ (g : Matrix (Fin 2) (Fin 2) ℝ) (u v w : ℝ),
         g.det = 1 → u * v = w ^ 2 → 0 < u + v →
         γ (g * !![u, w; w, v] * gᵀ) = γ !![u, w; w, v]) →
       ∃ α : ℝ,
         (∀ u v w : ℝ, u * v = w ^ 2 → 0 < u + v → γ !![u, w; w, v] = α) ∧
         (¬ ∃ lam : ℝ, ∀ Δ : ℝ, 0 < Δ →
           -3 * (Real.log Δ + α + 4 / 3) = lam * (Real.log Δ + α)))) := by
  have hpart1 : ∀ u v w α : ℝ, 0 < gramDet2 u v w → 0 < u + v →
      let Δ := gramDet2 u v w
      let f : ℝ → ℝ → ℝ → ℝ := fun x y z => Real.log (gramDet2 x y z / (x + y) ^ 2) + α
      let dfu : ℝ := v / Δ - 2 / (u + v)
      let dfv : ℝ := u / Δ - 2 / (u + v)
      let dfw : ℝ := -(2 * w) / Δ
      HasDerivAt (fun x => f x v w) dfu u ∧
      HasDerivAt (fun y => f u y w) dfv v ∧
      HasDerivAt (fun z => f u v z) dfw w ∧
      HasDerivAt (fun t : ℝ => -(t ^ (3 : ℕ) * f (t ^ 2 * u) (t ^ 2 * v) (t ^ 2 * w)))
        (-3 * f u v w) 1 ∧
      (-(3 * f u v w + (2 * u * dfu + 2 * v * dfv + 2 * w * dfw)) + 3 * f u v w = 0) ∧
      (2 * w * (dfv - dfu) + (u - v) * dfw = 0) := by
    intro u v w α hΔ_pos huv_pos Δ f dfu dfv dfw
    have hΔ : Δ ≠ 0 := ne_of_gt hΔ_pos
    have huv : u + v ≠ 0 := ne_of_gt huv_pos
    have huv2 : (u + v) ^ 2 ≠ 0 := pow_ne_zero 2 huv
    have hrat_ne : Δ / (u + v) ^ 2 ≠ 0 := div_ne_zero hΔ huv2
    have hd_u : HasDerivAt (fun x => gramDet2 x v w) v u := by
      have h1 := ((hasDerivAt_id u).mul_const v).sub (hasDerivAt_const u (w ^ 2))
      have hfn : (fun x => gramDet2 x v w) = ((fun y => id y * v) - fun _ => w ^ 2) := by
        funext x; rfl
      rw [hfn]
      convert h1 using 1; ring
    have hd_v : HasDerivAt (fun y => gramDet2 u y w) u v := by
      have h1 := ((hasDerivAt_id v).const_mul u).sub (hasDerivAt_const v (w ^ 2))
      have hfn : (fun y => gramDet2 u y w) = ((fun y => u * id y) - fun _ => w ^ 2) := by
        funext y; rfl
      rw [hfn]
      convert h1 using 1; ring
    have hd_w : HasDerivAt (fun z => gramDet2 u v z) (-(2 * w)) w := by
      have h1 := (hasDerivAt_const w (u * v)).sub (hasDerivAt_pow 2 w)
      have hfn : (fun z => gramDet2 u v z) = ((fun _ => u * v) - fun z => z ^ 2) := by
        funext z; rfl
      rw [hfn]
      convert h1 using 1; ring
    have hsum_u : HasDerivAt (fun x : ℝ => (x + v) ^ 2) (2 * (u + v)) u := by
      refine (((hasDerivAt_id u).add (hasDerivAt_const u v)).pow 2).congr_deriv ?_
      simp
    have hsum_v : HasDerivAt (fun y : ℝ => (u + y) ^ 2) (2 * (u + v)) v := by
      refine (((hasDerivAt_const v u).add (hasDerivAt_id v)).pow 2).congr_deriv ?_
      simp
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · refine (((hd_u.div hsum_u huv2).log hrat_ne).add (hasDerivAt_const u α)).congr_deriv ?_
      simp only [Pi.div_apply, add_zero]
      dsimp only [dfu, Δ] at hΔ ⊢
      field_simp [hΔ, huv]
    · refine (((hd_v.div hsum_v huv2).log hrat_ne).add (hasDerivAt_const v α)).congr_deriv ?_
      simp only [Pi.div_apply, add_zero]
      dsimp only [dfv, Δ] at hΔ ⊢
      field_simp [hΔ, huv]
    · refine (((hd_w.div_const ((u + v) ^ 2)).log hrat_ne).add (hasDerivAt_const w α)).congr_deriv ?_
      simp only [add_zero]
      dsimp only [dfw, Δ] at hΔ ⊢
      field_simp [hΔ, huv]
    · have heq : ∀ᶠ t : ℝ in nhds (1 : ℝ),
          -(t ^ (3 : ℕ) * f (t ^ 2 * u) (t ^ 2 * v) (t ^ 2 * w)) = -(t ^ (3 : ℕ) * f u v w) := by
        filter_upwards [eventually_gt_nhds (by norm_num : (0 : ℝ) < 1)] with t ht
        have ht_ne : t ≠ 0 := ne_of_gt ht
        have hscale : gramDet2 (t ^ 2 * u) (t ^ 2 * v) (t ^ 2 * w) / (t ^ 2 * u + t ^ 2 * v) ^ 2 =
            gramDet2 u v w / (u + v) ^ 2 := by
          unfold gramDet2
          field_simp [ht_ne, huv]
        dsimp only [f]
        rw [hscale]
      have hd : HasDerivAt (fun t : ℝ => -(t ^ (3 : ℕ) * f u v w)) (-3 * f u v w) 1 := by
        have hp3 : HasDerivAt (fun t : ℝ => t ^ (3 : ℕ)) (3 * (1 : ℝ) ^ 2) 1 := by
          simpa using (hasDerivAt_pow 3 (1 : ℝ))
        refine ((hp3.mul_const (f u v w)).neg).congr_deriv ?_
        ring
      exact hd.congr_of_eventuallyEq heq
    · dsimp only [dfu, dfv, dfw, Δ, gramDet2] at hΔ ⊢
      field_simp [hΔ, huv]; ring
    · dsimp only [dfu, dfv, dfw, Δ, gramDet2] at hΔ ⊢
      field_simp [hΔ, huv]; ring
  refine ⟨hpart1, ?_, ?_, ?_⟩
  · intro u v w hΔ_pos Δ dlu dlv dlw
    have h1 := d2_n2_algebraic_shift_exclusion_vs_d1_neumann.1 u v w hΔ_pos
    have hΔ : Δ ≠ 0 := ne_of_gt hΔ_pos
    refine ⟨h1.1, h1.2.1, h1.2.2.1, ?_, ?_, ?_⟩
    · dsimp only [dlu, dlv, Δ] at hΔ ⊢; field_simp [hΔ]; ring
    · dsimp only [dlu, dlv, dlw, Δ] at hΔ ⊢; field_simp [hΔ]; ring
    · dsimp only [dlu, dlv, dlw, Δ] at hΔ ⊢; field_simp [hΔ]; ring
  · intro u v w α hΔ_pos huv_pos Δ f dfu dfv dfw hFl sFl
    have hp := hpart1 u v w α hΔ_pos huv_pos
    have hΔ : Δ ≠ 0 := ne_of_gt hΔ_pos
    have huv : u + v ≠ 0 := ne_of_gt huv_pos
    have hhFl : hFl = -(4 * (u - v)) / (u + v) := by
      dsimp only [hFl, dfu, dfv, Δ] at hΔ ⊢
      field_simp [hΔ, huv]; ring
    have hsFl : sFl = -(8 * w) / (u + v) := by
      dsimp only [sFl, dfu, dfv, dfw, Δ] at hΔ ⊢
      field_simp [hΔ, huv]; ring
    refine ⟨hp.1, hp.2.1, hp.2.2.1, hhFl, hsFl, ?_, ?_⟩
    · intro hne
      rw [hhFl]
      refine div_ne_zero ?_ huv
      intro h0
      exact hne (by linarith)
    · intro hne
      rw [hsFl]
      refine div_ne_zero ?_ huv
      intro h0
      exact hne (by linarith)
  · have htrans : ∀ u v w : ℝ, u * v = w ^ 2 → 0 < u + v →
        ∃ g : Matrix (Fin 2) (Fin 2) ℝ,
          g.det = 1 ∧
          g * !![(1 : ℝ), 0; 0, 0] * gᵀ = !![u, w; w, v] := by
      intro u v w hcone huv
      have hu_nn : 0 ≤ u := by
        by_contra hlt
        push Not at hlt
        have hv_le : v ≤ 0 := by nlinarith [sq_nonneg w]
        linarith
      rcases eq_or_lt_of_le hu_nn with rfl | hu_pos
      · have hw0 : w = 0 := by nlinarith
        have hv_pos : 0 < v := by linarith
        let b : ℝ := Real.sqrt v
        have hb_pos : 0 < b := Real.sqrt_pos.mpr hv_pos
        have hb_ne : b ≠ 0 := ne_of_gt hb_pos
        have hb2 : b ^ 2 = v := Real.sq_sqrt (le_of_lt hv_pos)
        refine ⟨!![(0 : ℝ), -b⁻¹; b, 0], ?_, ?_⟩
        · simp [Matrix.det_fin_two, inv_mul_cancel₀ hb_ne]
        · ext i j
          fin_cases i <;> fin_cases j <;>
            simp [Matrix.mul_apply, Fin.sum_univ_two, hw0]
          nlinarith [hb2]
      · let a : ℝ := Real.sqrt u
        have ha_pos : 0 < a := Real.sqrt_pos.mpr hu_pos
        have ha_ne : a ≠ 0 := ne_of_gt ha_pos
        have ha2 : a ^ 2 = u := Real.sq_sqrt (le_of_lt hu_pos)
        let b : ℝ := w / a
        refine ⟨!![a, (0 : ℝ); b, a⁻¹], ?_, ?_⟩
        · simp [Matrix.det_fin_two, mul_inv_cancel₀ ha_ne]
        · ext i j
          fin_cases i <;> fin_cases j
          · simp [Matrix.mul_apply, Fin.sum_univ_two]; nlinarith [ha2]
          · simp [Matrix.mul_apply, Fin.sum_univ_two, b]; field_simp [ha_ne]
          · simp [Matrix.mul_apply, Fin.sum_univ_two, b]; field_simp [ha_ne]
          · simp [Matrix.mul_apply, Fin.sum_univ_two, b]
            have hba : (w / a) * (w / a) = v := by
              field_simp [ha_ne]
              nlinarith [ha2, hcone]
            exact hba
    refine ⟨?_, htrans, ?_⟩
    · intro g M hg
      rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, hg, one_mul, mul_one]
    · intro γ hInv
      refine ⟨γ !![(1 : ℝ), 0; 0, 0], ?_, ?_⟩
      · intro u v w hcone huv
        rcases htrans u v w hcone huv with ⟨g, hg_det, hg_eq⟩
        rw [← hg_eq]
        exact hInv g 1 0 0 hg_det (by norm_num) (by norm_num)
      · rintro ⟨lam, hall⟩
        exact d2_n2_algebraic_shift_exclusion_vs_d1_neumann.2.2.1 ⟨γ !![(1 : ℝ), 0; 0, 0], lam, hall⟩

private lemma list_pos_sum_le_four :
    (∀ l : List ℕ, (∀ x ∈ l, 0 < x) → l.sum = 2 →
      (l : Multiset ℕ) = {2} ∨ (l : Multiset ℕ) = {1, 1}) ∧
    (∀ l : List ℕ, (∀ x ∈ l, 0 < x) → l.sum = 3 →
      (l : Multiset ℕ) = {3} ∨ (l : Multiset ℕ) = {2, 1} ∨ (l : Multiset ℕ) = {1, 1, 1}) ∧
    (∀ l : List ℕ, (∀ x ∈ l, 0 < x) → l.sum = 4 →
      (l : Multiset ℕ) = {4} ∨ (l : Multiset ℕ) = {3, 1} ∨ (l : Multiset ℕ) = {2, 2} ∨
      (l : Multiset ℕ) = {2, 1, 1} ∨ (l : Multiset ℕ) = {1, 1, 1, 1}) := by
  have h1 : ∀ l : List ℕ, (∀ x ∈ l, 0 < x) → l.sum = 1 → (l : Multiset ℕ) = {1} := by
    intro l hpos hsum
    cases l with
    | nil => simp at hsum
    | cons a tl =>
        have ha : 0 < a := hpos a (by simp)
        cases tl with
        | nil => simp at hsum; subst hsum; rfl
        | cons b tl2 =>
            have hb : 0 < b := hpos b (by simp)
            simp at hsum; omega
  have h2 : ∀ l : List ℕ, (∀ x ∈ l, 0 < x) → l.sum = 2 →
      (l : Multiset ℕ) = {2} ∨ (l : Multiset ℕ) = {1, 1} := by
    intro l hpos hsum
    cases l with
    | nil => simp at hsum
    | cons a tl =>
        have ha : 0 < a := hpos a (by simp)
        simp at hsum
        have hcases : a = 1 ∨ a = 2 := by omega
        rcases hcases with rfl | rfl
        · have htl := h1 tl (fun x hx => hpos x (by simp [hx])) (by omega)
          right
          change (1 ::ₘ (tl : Multiset ℕ)) = {1, 1}
          rw [htl]; rfl
        · cases tl with
          | nil => left; rfl
          | cons b _ => have hb : 0 < b := hpos b (by simp); simp at hsum; omega
  have h3 : ∀ l : List ℕ, (∀ x ∈ l, 0 < x) → l.sum = 3 →
      (l : Multiset ℕ) = {3} ∨ (l : Multiset ℕ) = {2, 1} ∨ (l : Multiset ℕ) = {1, 1, 1} := by
    intro l hpos hsum
    cases l with
    | nil => simp at hsum
    | cons a tl =>
        have ha : 0 < a := hpos a (by simp)
        simp at hsum
        have hcases : a = 1 ∨ a = 2 ∨ a = 3 := by omega
        rcases hcases with rfl | rfl | rfl
        · rcases h2 tl (fun x hx => hpos x (by simp [hx])) (by omega) with htl | htl
          · right; left
            change (1 ::ₘ (tl : Multiset ℕ)) = {2, 1}
            rw [htl, Multiset.pair_comm]; rfl
          · right; right
            change (1 ::ₘ (tl : Multiset ℕ)) = {1, 1, 1}
            rw [htl]; rfl
        · have htl := h1 tl (fun x hx => hpos x (by simp [hx])) (by omega)
          right; left
          change (2 ::ₘ (tl : Multiset ℕ)) = {2, 1}
          rw [htl]; rfl
        · cases tl with
          | nil => left; rfl
          | cons b _ => have hb : 0 < b := hpos b (by simp); simp at hsum; omega
  refine ⟨h2, h3, ?_⟩
  intro l hpos hsum
  cases l with
  | nil => simp at hsum
  | cons a tl =>
      have ha : 0 < a := hpos a (by simp)
      simp at hsum
      have hcases : a = 1 ∨ a = 2 ∨ a = 3 ∨ a = 4 := by omega
      rcases hcases with rfl | rfl | rfl | rfl
      · rcases h3 tl (fun x hx => hpos x (by simp [hx])) (by omega) with htl | htl | htl
        · right; left
          change (1 ::ₘ (tl : Multiset ℕ)) = {3, 1}
          rw [htl, Multiset.pair_comm]; rfl
        · right; right; right; left
          change (1 ::ₘ (tl : Multiset ℕ)) = {2, 1, 1}
          rw [htl]
          exact Multiset.cons_swap 1 2 {1}
        · right; right; right; right
          change (1 ::ₘ (tl : Multiset ℕ)) = {1, 1, 1, 1}
          rw [htl]; rfl
      · rcases h2 tl (fun x hx => hpos x (by simp [hx])) (by omega) with htl | htl
        · right; right; left
          change (2 ::ₘ (tl : Multiset ℕ)) = {2, 2}
          rw [htl]; rfl
        · right; right; right; left
          change (2 ::ₘ (tl : Multiset ℕ)) = {2, 1, 1}
          rw [htl]; rfl
      · have htl := h1 tl (fun x hx => hpos x (by simp [hx])) (by omega)
        right; left
        change (3 ::ₘ (tl : Multiset ℕ)) = {3, 1}
        rw [htl]; rfl
      · cases tl with
        | nil => left; rfl
        | cons b _ => have hb : 0 < b := hpos b (by simp); simp at hsum; omega

/-- Combinatorial `Nat.Partition N` multiplicity underlying the `D = 1` `p(N)`-fold `S_N`
    symmetry-sector count: certifies the exact partition counts `p(1) = 1, p(2) = 2, p(3) = 3,
    p(4) = 5` and general lower bound `3 ≤ p(N)` for every `N ≥ 3` (via explicit bosonic `[N]`,
    hook `[N - 1, 1]`, and fermionic `[1, …, 1]` Young diagrams having pairwise distinct row
    counts `1, 2, N`), which the Harish-Chandra–Levasseur–Stafford theorem links to the radial
    `U(N)`-invariant symmetry sectors of `D = 1` matrix quantum mechanics. -/
theorem d1_partition_sector_multiplicity :
    (Fintype.card (Nat.Partition 1) = 1) ∧
    (Fintype.card (Nat.Partition 2) = 2) ∧
    (Fintype.card (Nat.Partition 3) = 3) ∧
    (Fintype.card (Nat.Partition 4) = 5) ∧
    (∀ N : ℕ, 3 ≤ N → 3 ≤ Fintype.card (Nat.Partition N)) := by
  obtain ⟨hl2, hl3, hl4⟩ := list_pos_sum_le_four
  have hcard2 : Fintype.card (Nat.Partition 2) = 2 := by
    let p20 : Nat.Partition 2 := ⟨{2}, by intro x hx; simp at hx; omega, by simp⟩
    let p11 : Nat.Partition 2 := ⟨{1, 1}, by intro x hx; simp at hx; omega, by simp⟩
    have huniv : (Finset.univ : Finset (Nat.Partition 2)) = {p20, p11} := by
      ext p; simp only [Finset.mem_univ, Finset.mem_insert, Finset.mem_singleton, true_iff]
      rcases Quotient.exists_rep p.parts with ⟨l, hl⟩
      have hpos : ∀ x ∈ l, 0 < x := fun x hx => p.parts_pos (by rw [← hl]; exact Multiset.mem_coe.mpr hx)
      have hsum : l.sum = 2 := by have := p.parts_sum; rw [← hl] at this; simpa using this
      rcases hl2 l hpos hsum with h | h
      · left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; exact Nat.Partition.ext (by rw [← hl]; exact h)
    rw [← Finset.card_univ, huniv, Finset.card_pair]
    intro h; have hc := congrArg (fun p : Nat.Partition 2 => Multiset.card p.parts) h
    simp [p20, p11] at hc
  have hcard3 : Fintype.card (Nat.Partition 3) = 3 := by
    let p30 : Nat.Partition 3 := ⟨{3}, by intro x hx; simp at hx; omega, by simp⟩
    let p21 : Nat.Partition 3 := ⟨{2, 1}, by intro x hx; simp at hx; omega, by simp⟩
    let p111 : Nat.Partition 3 := ⟨{1, 1, 1}, by intro x hx; simp at hx; omega, by simp⟩
    have huniv : (Finset.univ : Finset (Nat.Partition 3)) = {p30, p21, p111} := by
      ext p; simp only [Finset.mem_univ, Finset.mem_insert, Finset.mem_singleton, true_iff]
      rcases Quotient.exists_rep p.parts with ⟨l, hl⟩
      have hpos : ∀ x ∈ l, 0 < x := fun x hx => p.parts_pos (by rw [← hl]; exact Multiset.mem_coe.mpr hx)
      have hsum : l.sum = 3 := by have := p.parts_sum; rw [← hl] at this; simpa using this
      rcases hl3 l hpos hsum with h | h | h
      · left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; right; exact Nat.Partition.ext (by rw [← hl]; exact h)
    rw [← Finset.card_univ, huniv, Finset.card_insert_of_notMem, Finset.card_pair]
    · intro h; have hc := congrArg (fun p : Nat.Partition 3 => Multiset.card p.parts) h
      simp [p21, p111] at hc
    · simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
      constructor <;> intro h <;>
        (have hc := congrArg (fun p : Nat.Partition 3 => Multiset.card p.parts) h;
         simp [p30, p21, p111] at hc)
  have hcard4 : Fintype.card (Nat.Partition 4) = 5 := by
    let p4 : Nat.Partition 4 := ⟨{4}, by intro x hx; simp at hx; omega, by simp⟩
    let p31 : Nat.Partition 4 := ⟨{3, 1}, by intro x hx; simp at hx; omega, by simp⟩
    let p22 : Nat.Partition 4 := ⟨{2, 2}, by intro x hx; simp at hx; omega, by simp⟩
    let p211 : Nat.Partition 4 := ⟨{2, 1, 1}, by intro x hx; simp at hx; omega, by simp⟩
    let p1111 : Nat.Partition 4 := ⟨{1, 1, 1, 1}, by intro x hx; simp at hx; omega, by simp⟩
    have huniv : (Finset.univ : Finset (Nat.Partition 4)) = {p4, p31, p22, p211, p1111} := by
      ext p; simp only [Finset.mem_univ, Finset.mem_insert, Finset.mem_singleton, true_iff]
      rcases Quotient.exists_rep p.parts with ⟨l, hl⟩
      have hpos : ∀ x ∈ l, 0 < x := fun x hx => p.parts_pos (by rw [← hl]; exact Multiset.mem_coe.mpr hx)
      have hsum : l.sum = 4 := by have := p.parts_sum; rw [← hl] at this; simpa using this
      rcases hl4 l hpos hsum with h | h | h | h | h
      · left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; right; left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; right; right; left; exact Nat.Partition.ext (by rw [← hl]; exact h)
      · right; right; right; right; exact Nat.Partition.ext (by rw [← hl]; exact h)
    have hne_31_22 : p31 ≠ p22 := by
      intro h; have hm := congrArg (fun p : Nat.Partition 4 => (3 : ℕ) ∈ p.parts) h
      simp [p31, p22] at hm
    rw [← Finset.card_univ, huniv,
        Finset.card_insert_of_notMem, Finset.card_insert_of_notMem,
        Finset.card_insert_of_notMem, Finset.card_pair]
    · intro h; have hc := congrArg (fun p : Nat.Partition 4 => Multiset.card p.parts) h
      simp [p211, p1111] at hc
    · simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
      constructor <;> intro h <;>
        (have hc := congrArg (fun p : Nat.Partition 4 => Multiset.card p.parts) h;
         simp [p22, p211, p1111] at hc)
    · simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
      refine ⟨hne_31_22, ?_, ?_⟩ <;> intro h <;>
        (have hc := congrArg (fun p : Nat.Partition 4 => Multiset.card p.parts) h;
         simp [p31, p211, p1111] at hc)
    · simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
      refine ⟨?_, ?_, ?_, ?_⟩ <;> intro h <;>
        (have hc := congrArg (fun p : Nat.Partition 4 => Multiset.card p.parts) h;
         simp [p4, p31, p22, p211, p1111] at hc)
  refine ⟨by decide, hcard2, hcard3, hcard4, ?_⟩
  intro N hN
  let pBos : Nat.Partition N :=
    { parts := {N}
      parts_pos := by intro i hi; simp at hi; omega
      parts_sum := by simp }
  let pHook : Nat.Partition N :=
    { parts := (N - 1) ::ₘ {1}
      parts_pos := by
        intro i hi
        simp only [Multiset.mem_cons, Multiset.mem_singleton] at hi
        rcases hi with rfl | rfl <;> omega
      parts_sum := by
        simp only [Multiset.sum_cons, Multiset.sum_singleton]
        omega }
  let pFerm : Nat.Partition N :=
    { parts := Multiset.replicate N 1
      parts_pos := by
        intro i hi
        rw [Multiset.mem_replicate] at hi
        omega
      parts_sum := by simp }
  have h12 : pBos ≠ pHook := by
    intro h
    have hc := congrArg (fun p : Nat.Partition N => Multiset.card p.parts) h
    simp [pBos, pHook] at hc
  have h13 : pBos ≠ pFerm := by
    intro h
    have hc := congrArg (fun p : Nat.Partition N => Multiset.card p.parts) h
    simp [pBos, pFerm] at hc
    omega
  have h23 : pHook ≠ pFerm := by
    intro h
    have hc := congrArg (fun p : Nat.Partition N => Multiset.card p.parts) h
    simp [pHook, pFerm] at hc
    omega
  let S : Finset (Nat.Partition N) := {pBos, pHook, pFerm}
  have hcardS : S.card = 3 := by
    dsimp only [S]
    rw [Finset.card_insert_of_notMem, Finset.card_insert_of_notMem, Finset.card_singleton]
    · simp [h23]
    · simp [h12, h13]
  calc
    3 = S.card := hcardS.symm
    _ ≤ Fintype.card (Nat.Partition N) := Finset.card_le_univ S

/-- Universal Clifford tracelessness (`Tr(γ^I) = 0` for `D ≥ 2`) and exact 16-supercharge BFSS
    Gauss-law cancellation proving ungauged `H_BFSS ⪰ 0`:
    1. Any family of `D ≥ 2` matrices satisfying `{γ^I, γ^J} = 2 δ^{IJ} I` has `Tr(γ^I) = 0`.
    2. In the 16-supercharge BFSS superalgebra
         `{Q_α, Q_β} = 2 δ_{αβ} H_BFSS + 2 ∑_{I=1}^9 γ^I_{αβ} G_I`
       with Hermitian `Q_α` (`Q_αᴴ = Q_α`) and ARBITRARY (non-vanishing) Gauss-law operators `G_I`,
       summing over `α = β` cancels every `G_I` via `Tr(γ^I) = 0`, giving
       `H_BFSS = (1 / 16) ∑_α Q_α² ⪰ 0` everywhere on the ungauged Hilbert space, with exact
       BPS energy-zero criterion `⟨v, H_BFSS v⟩ = 0 ↔ ∀ α, Q_α v = 0`. -/
theorem clifford_trace_zero_and_bfss_gauss_cancellation
    {D m : ℕ} (hD : 2 ≤ D) (γ : Fin D → Matrix (Fin m) (Fin m) ℂ)
    (hCliff : ∀ I J : Fin D,
      γ I * γ J + γ J * γ I = if I = J then (2 : ℂ) • (1 : Matrix (Fin m) (Fin m) ℂ) else 0) :
    (∀ I : Fin D, (γ I).trace = 0) ∧
    (∀ {n : ℕ} (γ9 : Fin 9 → Matrix (Fin 16) (Fin 16) ℂ),
      (∀ I J : Fin 9,
        γ9 I * γ9 J + γ9 J * γ9 I =
        if I = J then (2 : ℂ) • (1 : Matrix (Fin 16) (Fin 16) ℂ) else 0) →
      ∀ (Q : Fin 16 → Matrix (Fin n) (Fin n) ℂ)
        (H : Matrix (Fin n) (Fin n) ℂ)
        (G : Fin 9 → Matrix (Fin n) (Fin n) ℂ),
        (∀ α : Fin 16, (Q α)ᴴ = Q α) →
        (∀ α β : Fin 16,
          Q α * Q β + Q β * Q α =
          (if α = β then (2 : ℂ) • H else 0) +
          (2 : ℂ) • ∑ I : Fin 9, (γ9 I α β) • G I) →
        H = ((16 : ℂ)⁻¹) • ∑ α : Fin 16, Q α * Q α ∧
        H.PosSemidef ∧
        (∀ v : Fin n → ℂ, star v ⬝ᵥ H *ᵥ v = 0 ↔ ∀ α : Fin 16, (Q α).mulVec v = 0)) := by
  have htr_zero : ∀ {D' m' : ℕ}, 2 ≤ D' →
      ∀ (g : Fin D' → Matrix (Fin m') (Fin m') ℂ),
      (∀ I J : Fin D',
        g I * g J + g J * g I = if I = J then (2 : ℂ) • (1 : Matrix (Fin m') (Fin m') ℂ) else 0) →
      ∀ I : Fin D', (g I).trace = 0 := by
    intro D' m' hD' g hC I
    have hexJ : ∃ J : Fin D', J ≠ I := by
      by_cases hI0 : I.1 = 0
      · refine ⟨⟨1, by omega⟩, fun h => ?_⟩
        have := congrArg Fin.val h
        dsimp at this
        omega
      · refine ⟨⟨0, by omega⟩, fun h => ?_⟩
        have := congrArg Fin.val h
        dsimp at this
        omega
    rcases hexJ with ⟨J, hJI⟩
    have hIJ : I ≠ J := hJI.symm
    have hsqJ : g J * g J = 1 := by
      have hJJ := hC J J
      simp only [ite_true] at hJJ
      have h2 : (2 : ℂ) • (g J * g J) = (2 : ℂ) • (1 : Matrix (Fin m') (Fin m') ℂ) := by
        rw [two_smul]; exact hJJ
      exact smul_right_injective _ (by norm_num : (2 : ℂ) ≠ 0) h2
    have hanti : g I * g J = -(g J * g I) := by
      have h := hC I J
      simp only [hIJ, ite_false] at h
      exact eq_neg_of_add_eq_zero_left h
    have htr_neg : (g I).trace = -(g I).trace := by
      calc
        (g I).trace = (g I * (g J * g J)).trace := by rw [hsqJ, Matrix.mul_one]
        _ = ((g I * g J) * g J).trace := by rw [Matrix.mul_assoc]
        _ = ((-(g J * g I)) * g J).trace := by rw [hanti]
        _ = -((g J * (g I * g J)).trace) := by rw [Matrix.neg_mul, Matrix.trace_neg, Matrix.mul_assoc]
        _ = -(((g I * g J) * g J).trace) := by rw [Matrix.trace_mul_comm (g J) (g I * g J)]
        _ = -((g I * (g J * g J)).trace) := by rw [Matrix.mul_assoc]
        _ = -(g I).trace := by rw [hsqJ, Matrix.mul_one]
    have h2tr : (2 : ℂ) * (g I).trace = 0 := by
      calc
        (2 : ℂ) * (g I).trace = (g I).trace + (g I).trace := two_mul _
        _ = 0 := by
              have : (g I).trace + (g I).trace = (g I).trace + -(g I).trace := by
                conv_rhs => rw [← htr_neg]
              rw [this, add_neg_cancel]
    exact (mul_eq_zero.mp h2tr).resolve_left (by norm_num)
  refine ⟨htr_zero hD γ hCliff, ?_⟩
  intro n γ9 hC9 Q H G hQHerm hAlg
  have hγ9_tr : ∀ I : Fin 9, (γ9 I).trace = 0 := htr_zero (by norm_num) γ9 hC9
  have hsum_diag :
      ∑ α : Fin 16, (Q α * Q α + Q α * Q α) = (32 : ℂ) • H := by
    have hdiag : ∀ α : Fin 16,
        Q α * Q α + Q α * Q α = (2 : ℂ) • H + (2 : ℂ) • ∑ I : Fin 9, (γ9 I α α) • G I := by
      intro α
      simpa using hAlg α α
    simp_rw [hdiag]
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_fin,
        ← Finset.smul_sum, Finset.sum_comm]
    have hG_cancel : ∑ I : Fin 9, ∑ α : Fin 16, (γ9 I α α) • G I = 0 := by
      refine Finset.sum_eq_zero fun I _ => ?_
      rw [← Finset.sum_smul]
      have htrI : ∑ α : Fin 16, γ9 I α α = 0 := by
        simpa [Matrix.trace, Matrix.diag] using hγ9_tr I
      rw [htrI, zero_smul]
    rw [hG_cancel, smul_zero, add_zero, ← Nat.cast_smul_eq_nsmul ℂ, smul_smul]
    norm_num
  have hH_eq : H = ((16 : ℂ)⁻¹) • ∑ α : Fin 16, Q α * Q α := by
    have h2sum : (2 : ℂ) • ∑ α : Fin 16, Q α * Q α = (32 : ℂ) • H := by
      rw [two_smul, ← Finset.sum_add_distrib]
      exact hsum_diag
    have h1 : ((32 : ℂ)⁻¹) • ((2 : ℂ) • ∑ α : Fin 16, Q α * Q α) =
        ((32 : ℂ)⁻¹) • ((32 : ℂ) • H) := congrArg ((32 : ℂ)⁻¹ • ·) h2sum
    rw [smul_smul, smul_smul] at h1
    have hc1 : (32 : ℂ)⁻¹ * 2 = (16 : ℂ)⁻¹ := by norm_num
    have hc2 : (32 : ℂ)⁻¹ * 32 = 1 := by norm_num
    rw [hc1, hc2, one_smul] at h1
    exact h1.symm
  have hH_psd : H.PosSemidef := by
    rw [hH_eq]
    have hsum_psd : (∑ α : Fin 16, Q α * Q α).PosSemidef := by
      have hterm : ∀ α : Fin 16, (Q α * Q α).PosSemidef := fun α => by
        have h := Matrix.posSemidef_conjTranspose_mul_self (Q α)
        rwa [hQHerm α] at h
      have hfold : ∀ s : Finset (Fin 16), (∑ α ∈ s, Q α * Q α).PosSemidef := by
        intro s
        classical
        induction s using Finset.induction with
        | empty => simp [Matrix.PosSemidef.zero]
        | insert a s ha ih =>
            rw [Finset.sum_insert ha]
            exact (hterm a).add ih
      exact hfold Finset.univ
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    have hHerm : (((16 : ℂ)⁻¹) • ∑ α : Fin 16, Q α * Q α).IsHermitian := by
      rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, hsum_psd.isHermitian.eq]
      simp
    refine ⟨hHerm, fun v => ?_⟩
    have hv := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hsum_psd).2 v
    have hdot : star v ⬝ᵥ (((16 : ℂ)⁻¹) • ∑ α : Fin 16, Q α * Q α) *ᵥ v =
        (((16 : ℝ)⁻¹ : ℝ) : ℂ) * (star v ⬝ᵥ (∑ α : Fin 16, Q α * Q α) *ᵥ v) := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
      push_cast; rfl
    rw [hdot]
    exact mul_nonneg (Complex.le_def.mpr ⟨by norm_num, by norm_num⟩) hv
  refine ⟨hH_eq, hH_psd, ?_⟩
  intro v
  have hexpand : star v ⬝ᵥ H *ᵥ v =
      ((16 : ℂ)⁻¹) * ∑ α : Fin 16, ((∑ i : Fin n, Complex.normSq (((Q α).mulVec v) i) : ℝ) : ℂ) := by
    rw [hH_eq, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    congr 1
    have hsum_mv : (∑ α : Fin 16, Q α * Q α) *ᵥ v = ∑ α : Fin 16, (Q α * Q α) *ᵥ v := by
      ext i
      simp [Matrix.mulVec, dotProduct, Finset.sum_mul]
      rw [Finset.sum_comm]
    rw [hsum_mv, dotProduct_sum]
    refine Finset.sum_congr rfl fun α _ => ?_
    have hinner : star v ⬝ᵥ (Q α * Q α) *ᵥ v =
        star ((Q α).mulVec v) ⬝ᵥ (Q α).mulVec v := by
      rw [Matrix.star_mulVec, hQHerm α, ← Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec]
    rw [hinner]
    simp only [dotProduct, Pi.star_apply, Complex.star_def, Complex.ofReal_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [mul_comm, Complex.mul_conj]
  rw [hexpand]
  constructor
  · intro h0 α
    have hsum0 : ∑ β : Fin 16, ((∑ i : Fin n, Complex.normSq (((Q β).mulVec v) i) : ℝ) : ℂ) = 0 :=
      (mul_eq_zero.mp h0).resolve_left (by norm_num)
    have hre0 : ∑ β : Fin 16, ∑ i : Fin n, Complex.normSq (((Q β).mulVec v) i) = 0 := by
      have := congrArg Complex.re hsum0
      simpa [Complex.re_sum] using this
    have hα0 : ∑ i : Fin n, Complex.normSq (((Q α).mulVec v) i) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun β _ =>
        Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _).mp hre0 α (Finset.mem_univ α)
    funext i
    have hi0 : Complex.normSq (((Q α).mulVec v) i) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun j _ => Complex.normSq_nonneg _).mp hα0 i (Finset.mem_univ i)
    exact Complex.normSq_eq_zero.mp hi0
  · intro hall
    have hsum0 : ∑ α : Fin 16, ((∑ i : Fin n, Complex.normSq (((Q α).mulVec v) i) : ℝ) : ℂ) = 0 :=
      Finset.sum_eq_zero fun α _ => by simp [hall α]
    rw [hsum0, mul_zero]

/-! ### Part 4: Ambient 3D Heisenberg Uncertainty Excludes Radial Neumann Branches -/

/-- Gauge-invariant ambient 3D Heisenberg uncertainty lower bound excluding radial Neumann branches:
    1. **Operator sum-of-squares expansion**: for any three Hermitian operators/matrices
       `X_a, P_a` (`a ∈ Fin 3`) and any `λ ∈ ℝ`,
         `∑_a (P_a - iλ X_a)ᴴ (P_a - iλ X_a) = ∑_a P_a² + λ² ∑_a X_a² + iλ ∑_a [X_a, P_a] ⪰ 0`,
       whose canonical expectation value under `[X_a, P_a] = i I` yields the ambient 3D quadratic
       positivity cone `∀ λ ∈ ℝ, p2 + λ² r2 - 3λ ≥ 0`.
    2. **Exact uncertainty equivalence**: for every `r2 > 0` and `p2 ∈ ℝ`, the ambient 3D
       positivity cone `∀ λ ∈ ℝ, 0 ≤ p2 + λ² r2 - 3λ` is equivalent to the `2 × 2` canonical
       matrix positivity `!![r2, (3/2)i; -(3/2)i, p2] ⪰ 0` and equivalent to `9 / 4 ≤ r2 * p2`
       (which automatically forces `0 ≤ p2`).
    3. **Exclusion of sub-`9/4` radial Neumann states**: any radial state with `r2 > 0` and
       `r2 * p2 < 9 / 4` (including the `D = 1, N = 2` Neumann branch) strictly violates the
       ambient 3D gauge-invariant positivity cone at `λ = 3 / (2 r2)`.
    4. **Exact 1D-radial vs 3D-ambient cone separation and concrete `D = 1, N = 2` virial
       Neumann-vs-Dirichlet exclusion at `β = 1` for `g_rad ∈ {1/16, 1/4, 1}`**:
       - Every state in the band `1 / 4 ≤ r2 * p2 < 9 / 4` (witnessed concretely by the 1D Neumann
         harmonic ground state `r2 = 1 / 2, p2 = 1 / 2`) satisfies the 1D radial cone while
         strictly violating the ambient 3D gauge-invariant cone.
       - For the radial `SU(2)` Hamiltonian `H = p2 / 2 + r2 / 2 + g * r4` with virial relation
         `p2 = r2 + 4 * g * r4`, exact algebraic elimination yields `p2 = (4 * H - r2) / 3`.
       - Concrete certified rational ED enclosures at `β = 1` for all three couplings
         `g_rad ∈ {1/16, 1/4, 1}`: the `D = 1, N = 2` Neumann branch enclosures at
         `g_rad = 1/16` (`0 < r2 ≤ 58/100, H ≤ 77/100`), `g_rad = 1/4`
         (`0 < r2 ≤ 41/100, H ≤ 77/100`), and `g_rad = 1` (`0 < r2 ≤ 27/100, H ≤ 86/100`) strictly
         force `r2 * p2 < 9 / 4` and violate the ambient 3D cone, whereas the physical Dirichlet
         `(1²)` branch enclosures at `g_rad = 1/16` (`132/100 ≤ r2 ≤ 133/100, 188/100 ≤ H`),
         `g_rad = 1/4` (`97/100 ≤ r2 ≤ 98/100, 212/100 ≤ H`), and `g_rad = 1`
         (`665/1000 ≤ r2 ≤ 667/1000, 2765/1000 ≤ H`) strictly satisfy `9 / 4 ≤ r2 * p2` and the
         ambient 3D cone. This `β = 1` exclusion is complemented by
         `free_neumann_high_temp_exceeds_3d_heisenberg`, which proves the exact free
         high-temperature boundary `β ≤ (1 / 2) log 3` above which the single ambient 3D
         Heisenberg inequality no longer excludes the free Neumann branch. -/
theorem ambient_3d_heisenberg_uncertainty_excludes_neumann :
    (∀ {n : ℕ} (X P : Fin 3 → Matrix (Fin n) (Fin n) ℂ) (lam : ℝ),
      (∀ a : Fin 3, (X a)ᴴ = X a) →
      (∀ a : Fin 3, (P a)ᴴ = P a) →
      let D : Fin 3 → Matrix (Fin n) (Fin n) ℂ :=
        fun a => P a - ((lam : ℂ) * Complex.I) • X a
      (∑ a : Fin 3, (D a)ᴴ * D a).PosSemidef ∧
      (∑ a : Fin 3, (D a)ᴴ * D a) =
        (∑ a : Fin 3, P a * P a) +
        ((lam ^ 2 : ℝ) : ℂ) • (∑ a : Fin 3, X a * X a) +
        ((lam : ℂ) * Complex.I) • (∑ a : Fin 3, (X a * P a - P a * X a))) ∧
    (∀ r2 p2 : ℝ, 0 < r2 →
      let M3D : Matrix (Fin 2) (Fin 2) ℂ :=
        !![(r2 : ℂ), ((3 / 2 : ℝ) : ℂ) * Complex.I;
           -(((3 / 2 : ℝ) : ℂ) * Complex.I), (p2 : ℂ)]
      ((∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam) ↔ 9 / 4 ≤ r2 * p2) ∧
      (M3D.PosSemidef ↔ 9 / 4 ≤ r2 * p2) ∧
      ((∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam) → 0 ≤ p2 ∧ 9 / 4 ≤ r2 * p2)) ∧
    (∀ r2 p2 : ℝ, 0 < r2 → r2 * p2 < 9 / 4 →
      let lam0 : ℝ := 3 / (2 * r2)
      let M3D : Matrix (Fin 2) (Fin 2) ℂ :=
        !![(r2 : ℂ), ((3 / 2 : ℝ) : ℂ) * Complex.I;
           -(((3 / 2 : ℝ) : ℂ) * Complex.I), (p2 : ℂ)]
      p2 + lam0 ^ 2 * r2 - 3 * lam0 < 0 ∧
      ¬ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam) ∧
      ¬ M3D.PosSemidef) ∧
    ((∀ r2 p2 : ℝ, 0 < r2 → 1 / 4 ≤ r2 * p2 → r2 * p2 < 9 / 4 →
        (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - lam) ∧
        ¬ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)) ∧
     ((∀ lam : ℝ, 0 ≤ (1 / 2 : ℝ) + lam ^ 2 * (1 / 2) - lam) ∧
      ¬ (∀ lam : ℝ, 0 ≤ (1 / 2 : ℝ) + lam ^ 2 * (1 / 2) - 3 * lam)) ∧
     (∀ H r2 p2 g r4 : ℝ, H = p2 / 2 + r2 / 2 + g * r4 → p2 = r2 + 4 * g * r4 →
       p2 = (4 * H - r2) / 3) ∧
     ((∀ r2 H : ℝ, 0 < r2 → r2 ≤ 58 / 100 → H ≤ 77 / 100 →
         let p2 : ℝ := (4 * H - r2) / 3
         r2 * p2 < 9 / 4 ∧ ¬ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)) ∧
      (∀ r2 H : ℝ, 0 < r2 → r2 ≤ 41 / 100 → H ≤ 77 / 100 →
         let p2 : ℝ := (4 * H - r2) / 3
         r2 * p2 < 9 / 4 ∧ ¬ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)) ∧
      (∀ r2 H : ℝ, 0 < r2 → r2 ≤ 27 / 100 → H ≤ 86 / 100 →
         let p2 : ℝ := (4 * H - r2) / 3
         r2 * p2 < 9 / 4 ∧ ¬ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)) ∧
      (∀ r2 H : ℝ, 132 / 100 ≤ r2 → r2 ≤ 133 / 100 → 188 / 100 ≤ H →
         let p2 : ℝ := (4 * H - r2) / 3
         9 / 4 ≤ r2 * p2 ∧ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)) ∧
      (∀ r2 H : ℝ, 97 / 100 ≤ r2 → r2 ≤ 98 / 100 → 212 / 100 ≤ H →
         let p2 : ℝ := (4 * H - r2) / 3
         9 / 4 ≤ r2 * p2 ∧ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)) ∧
      (∀ r2 H : ℝ, 665 / 1000 ≤ r2 → r2 ≤ 667 / 1000 → 2765 / 1000 ≤ H →
         let p2 : ℝ := (4 * H - r2) / 3
         9 / 4 ≤ r2 * p2 ∧ (∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam)))) := by
  have hcone_iff : ∀ r2 p2 : ℝ, 0 < r2 →
      ((∀ lam : ℝ, 0 ≤ p2 + lam ^ 2 * r2 - 3 * lam) ↔ 9 / 4 ≤ r2 * p2) := by
    intro r2 p2 hr2
    have hr2_ne : r2 ≠ 0 := ne_of_gt hr2
    constructor
    · intro hall
      have hspec := hall (3 / (2 * r2))
      have hval : r2 * (p2 + (3 / (2 * r2)) ^ 2 * r2 - 3 * (3 / (2 * r2))) = r2 * p2 - 9 / 4 := by
        field_simp [hr2_ne]
        ring
      have hmul : 0 ≤ r2 * (p2 + (3 / (2 * r2)) ^ 2 * r2 - 3 * (3 / (2 * r2))) :=
        mul_nonneg (le_of_lt hr2) hspec
      linarith
    · intro hge lam
      have hid : r2 * (p2 + lam ^ 2 * r2 - 3 * lam) =
          (r2 * lam - 3 / 2) ^ 2 + (r2 * p2 - 9 / 4) := by ring
      have hprod : 0 ≤ r2 * (p2 + lam ^ 2 * r2 - 3 * lam) := by
        rw [hid]
        nlinarith [sq_nonneg (r2 * lam - 3 / 2)]
      nlinarith
  have hM3D_iff : ∀ r2 p2 : ℝ, 0 < r2 →
      ((!![(r2 : ℂ), ((3 / 2 : ℝ) : ℂ) * Complex.I;
           -(((3 / 2 : ℝ) : ℂ) * Complex.I), (p2 : ℂ)] : Matrix (Fin 2) (Fin 2) ℂ).PosSemidef ↔
        9 / 4 ≤ r2 * p2) := by
    intro r2 p2 hr2
    set M3D : Matrix (Fin 2) (Fin 2) ℂ :=
      !![(r2 : ℂ), ((3 / 2 : ℝ) : ℂ) * Complex.I;
         -(((3 / 2 : ℝ) : ℂ) * Complex.I), (p2 : ℂ)]
    have hHerm : M3D.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [M3D]
    have hre_id : ∀ v : Fin 2 → ℂ,
        r2 * (star v ⬝ᵥ M3D *ᵥ v).re =
        (r2 * (v 0).re - (3 / 2 : ℝ) * (v 1).im) ^ 2 +
        (r2 * (v 0).im + (3 / 2 : ℝ) * (v 1).re) ^ 2 +
        (r2 * p2 - 9 / 4) * ((v 1).re ^ 2 + (v 1).im ^ 2) := by
      intro v
      simp [M3D, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      ring
    have him_zero : ∀ v : Fin 2 → ℂ, (star v ⬝ᵥ M3D *ᵥ v).im = 0 := by
      intro v
      simp [M3D, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
      ring
    constructor
    · intro hpsd
      let v : Fin 2 → ℂ := ![-(((3 / (2 * r2) : ℝ) : ℂ) * Complex.I), 1]
      have hnn := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hpsd).2 v
      have hre_nn : 0 ≤ (star v ⬝ᵥ M3D *ᵥ v).re := (Complex.le_def.mp hnn).1
      have hq := hre_id v
      have hv0_re : (v 0).re = 0 := by
        simp only [v, Matrix.cons_val_zero, Complex.neg_re, Complex.mul_re, Complex.ofReal_re,
                   Complex.ofReal_im, Complex.I_re, Complex.I_im]
        ring
      have hv0_im : (v 0).im = -(3 / (2 * r2)) := by
        simp only [v, Matrix.cons_val_zero, Complex.neg_im, Complex.mul_im, Complex.ofReal_re,
                   Complex.ofReal_im, Complex.I_re, Complex.I_im]
        ring
      have hv1_re : (v 1).re = 1 := by simp [v]
      have hv1_im : (v 1).im = 0 := by simp [v]
      rw [hv0_re, hv0_im, hv1_re, hv1_im] at hq
      have hcancel : r2 * -(3 / (2 * r2)) + (3 / 2 : ℝ) * 1 = 0 := by
        field_simp [ne_of_gt hr2]; ring
      rw [hcancel] at hq
      have hmul : 0 ≤ r2 * (star v ⬝ᵥ M3D *ᵥ v).re := mul_nonneg (le_of_lt hr2) hre_nn
      linarith
    · intro hge
      refine Matrix.posSemidef_iff_dotProduct_mulVec.mpr ⟨hHerm, fun v => ?_⟩
      refine Complex.le_def.mpr ⟨?_, ?_⟩
      · have hprod : 0 ≤ r2 * (star v ⬝ᵥ M3D *ᵥ v).re := by
          rw [hre_id v]
          have h1 : 0 ≤ (r2 * (v 0).re - (3 / 2 : ℝ) * (v 1).im) ^ 2 := sq_nonneg _
          have h2 : 0 ≤ (r2 * (v 0).im + (3 / 2 : ℝ) * (v 1).re) ^ 2 := sq_nonneg _
          have h3 : 0 ≤ (r2 * p2 - 9 / 4) * ((v 1).re ^ 2 + (v 1).im ^ 2) :=
            mul_nonneg (by linarith) (add_nonneg (sq_nonneg _) (sq_nonneg _))
          linarith
        simp only [Complex.zero_re]
        nlinarith
      · rw [Complex.zero_im, him_zero v]
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro n X P lam hX hP D
    have hpsd : (∑ a : Fin 3, (D a)ᴴ * D a).PosSemidef := by
      have hfold : ∀ s : Finset (Fin 3), (∑ a ∈ s, (D a)ᴴ * D a).PosSemidef := by
        intro s
        classical
        induction s using Finset.induction with
        | empty => simp [Matrix.PosSemidef.zero]
        | insert a s ha ih =>
            rw [Finset.sum_insert ha]
            exact (Matrix.posSemidef_conjTranspose_mul_self (D a)).add ih
      exact hfold Finset.univ
    have hexpand :
        (∑ a : Fin 3, (D a)ᴴ * D a) =
          (∑ a : Fin 3, P a * P a) +
          ((lam ^ 2 : ℝ) : ℂ) • (∑ a : Fin 3, X a * X a) +
          ((lam : ℂ) * Complex.I) • (∑ a : Fin 3, (X a * P a - P a * X a)) := by
      have hterm : ∀ a : Fin 3,
          (D a)ᴴ * D a =
            P a * P a + ((lam ^ 2 : ℝ) : ℂ) • (X a * X a) +
            ((lam : ℂ) * Complex.I) • (X a * P a - P a * X a) := by
        intro a
        have hDdag : (D a)ᴴ = P a + ((lam : ℂ) * Complex.I) • X a := by
          dsimp only [D]
          rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_smul, hP a, hX a]
          have hstar : star ((lam : ℂ) * Complex.I) = -((lam : ℂ) * Complex.I) := by
            simp
          rw [hstar, neg_smul, sub_neg_eq_add]
        dsimp only [D] at hDdag ⊢
        rw [hDdag, Matrix.add_mul, Matrix.mul_sub, Matrix.mul_sub,
            Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
        have hcoef : ((lam : ℂ) * Complex.I) * ((lam : ℂ) * Complex.I) = -((lam ^ 2 : ℝ) : ℂ) := by
          have hi2 : Complex.I * Complex.I = -1 := Complex.I_mul_I
          calc
            ((lam : ℂ) * Complex.I) * ((lam : ℂ) * Complex.I)
                = ((lam : ℂ) ^ 2) * (Complex.I * Complex.I) := by ring
            _ = ((lam : ℂ) ^ 2) * (-1) := by rw [hi2]
            _ = -((lam ^ 2 : ℝ) : ℂ) := by push_cast; ring
        rw [hcoef, neg_smul, sub_neg_eq_add, smul_sub]
        abel
      simp_rw [hterm]
      rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.smul_sum, Finset.smul_sum]
    exact ⟨hpsd, hexpand⟩
  · intro r2 p2 hr2 M3D
    refine ⟨hcone_iff r2 p2 hr2, hM3D_iff r2 p2 hr2, ?_⟩
    intro hall
    have hge := (hcone_iff r2 p2 hr2).mp hall
    refine ⟨?_, hge⟩
    nlinarith
  · intro r2 p2 hr2 hlt lam0 M3D
    have hr2_ne : r2 ≠ 0 := ne_of_gt hr2
    have hval : r2 * (p2 + lam0 ^ 2 * r2 - 3 * lam0) = r2 * p2 - 9 / 4 := by
      dsimp only [lam0]; field_simp [hr2_ne]; ring
    have hneg : p2 + lam0 ^ 2 * r2 - 3 * lam0 < 0 := by nlinarith
    refine ⟨hneg, ?_, ?_⟩
    · intro hall
      linarith [hall lam0]
    · intro hpsd
      linarith [(hM3D_iff r2 p2 hr2).mp hpsd]
  · refine ⟨?_, ?_, ?_, ?_⟩
    · intro r2 p2 hr2 h1d h3d
      refine ⟨?_, ?_⟩
      · intro lam
        have hid : r2 * (p2 + lam ^ 2 * r2 - lam) = (r2 * lam - 1 / 2) ^ 2 + (r2 * p2 - 1 / 4) := by
          ring
        have hprod : 0 ≤ r2 * (p2 + lam ^ 2 * r2 - lam) := by
          rw [hid]
          nlinarith [sq_nonneg (r2 * lam - 1 / 2)]
        nlinarith
      · intro hall
        linarith [(hcone_iff r2 p2 hr2).mp hall]
    · refine ⟨fun lam => ?_, ?_⟩
      · have : (1 / 2 : ℝ) + lam ^ 2 * (1 / 2) - lam = (1 / 2 : ℝ) * (lam - 1) ^ 2 := by ring
        rw [this]
        positivity
      · intro hall
        have h3 := hall 3
        norm_num at h3
    · intro H r2 p2 g r4 hH hvir
      linarith
    · refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
      · intro r2 H hr2 hr2_le hH_le p2
        have hlt : r2 * p2 < 9 / 4 := by
          dsimp only [p2]; nlinarith
        refine ⟨hlt, fun hall => ?_⟩
        linarith [(hcone_iff r2 p2 hr2).mp hall]
      · intro r2 H hr2 hr2_le hH_le p2
        have hlt : r2 * p2 < 9 / 4 := by
          dsimp only [p2]; nlinarith
        refine ⟨hlt, fun hall => ?_⟩
        linarith [(hcone_iff r2 p2 hr2).mp hall]
      · intro r2 H hr2 hr2_le hH_le p2
        have hlt : r2 * p2 < 9 / 4 := by
          dsimp only [p2]; nlinarith
        refine ⟨hlt, fun hall => ?_⟩
        linarith [(hcone_iff r2 p2 hr2).mp hall]
      · intro r2 H hr2_lo hr2_hi hH_lo p2
        have hr2 : 0 < r2 := by linarith
        have hge : 9 / 4 ≤ r2 * p2 := by
          dsimp only [p2]; nlinarith
        exact ⟨hge, (hcone_iff r2 p2 hr2).mpr hge⟩
      · intro r2 H hr2_lo hr2_hi hH_lo p2
        have hr2 : 0 < r2 := by linarith
        have hge : 9 / 4 ≤ r2 * p2 := by
          dsimp only [p2]; nlinarith
        exact ⟨hge, (hcone_iff r2 p2 hr2).mpr hge⟩
      · intro r2 H hr2_lo hr2_hi hH_lo p2
        have hr2 : 0 < r2 := by linarith
        have hge : 9 / 4 ≤ r2 * p2 := by
          dsimp only [p2]; nlinarith
        exact ⟨hge, (hcone_iff r2 p2 hr2).mpr hge⟩

/-- Exact temperature boundary of the single ambient 3D Heisenberg inequality
    `⟨r²⟩_β ⟨p²⟩_β ≥ 9 / 4` on the free half-line Neumann oscillator (levels `E_n = 2n + 1 / 2`,
    where `⟨r²⟩_β = ⟨p²⟩_β = 1 / 2 + 2 / (exp(2β) - 1)`):
    1. For every inverse temperature `β > 0`, letting
       `x2(β) := 1 / 2 + 2 / (exp(2β) - 1)` and `P(β) := (x2(β))²`:
       - `0 < x2(β)`,
       - `(9 : ℝ) / 4 ≤ P β ↔ β ≤ Real.log 3 / 2` (high-temperature non-exclusion counterexample
         regime, showing that the single ambient 3D Heisenberg inequality alone does NOT exclude
         the free Neumann branch for `0 < β ≤ (1 / 2) log 3`),
       - `(9 : ℝ) / 4 < P β ↔ β < Real.log 3 / 2` (strict high-temperature non-exclusion),
       - `P β < (9 : ℝ) / 4 ↔ Real.log 3 / 2 < β` (low-to-moderate temperature exclusion regime),
       - `(∀ lam : ℝ, 0 ≤ x2 β + lam ^ 2 * x2 β - 3 * lam) ↔ β ≤ Real.log 3 / 2` (exact
         equivalence with the ambient 3D gauge-invariant positivity cone),
       - exact boundary value `P (Real.log 3 / 2) = 9 / 4`.
    2. Explicit concrete witnesses:
       - `P 1 < 9 / 4` and violation of the ambient 3D cone (excluded at `β = 1`),
       - `(9 : ℝ) / 4 < P (1 / 4)` and satisfaction of the ambient 3D cone (strictly NOT excluded
         at `β = 1 / 4`). -/
theorem free_neumann_high_temp_exceeds_3d_heisenberg :
    let x2 : ℝ → ℝ := fun β => (1 / 2 : ℝ) + 2 / (Real.exp (2 * β) - 1)
    let P : ℝ → ℝ := fun β => (x2 β) ^ 2
    (∀ β : ℝ, 0 < β →
      0 < x2 β ∧
      ((9 : ℝ) / 4 ≤ P β ↔ β ≤ Real.log 3 / 2) ∧
      ((9 : ℝ) / 4 < P β ↔ β < Real.log 3 / 2) ∧
      (P β < (9 : ℝ) / 4 ↔ Real.log 3 / 2 < β) ∧
      ((∀ lam : ℝ, 0 ≤ x2 β + lam ^ 2 * x2 β - 3 * lam) ↔ β ≤ Real.log 3 / 2)) ∧
    P (Real.log 3 / 2) = (9 : ℝ) / 4 ∧
    (P 1 < (9 : ℝ) / 4 ∧ ¬ (∀ lam : ℝ, 0 ≤ x2 1 + lam ^ 2 * x2 1 - 3 * lam)) ∧
    ((9 : ℝ) / 4 < P (1 / 4) ∧ (∀ lam : ℝ, 0 ≤ x2 (1 / 4) + lam ^ 2 * x2 (1 / 4) - 3 * lam)) := by
  intro x2 P
  have hgen : ∀ β : ℝ, 0 < β →
      0 < x2 β ∧
      ((9 : ℝ) / 4 ≤ P β ↔ β ≤ Real.log 3 / 2) ∧
      ((9 : ℝ) / 4 < P β ↔ β < Real.log 3 / 2) ∧
      (P β < (9 : ℝ) / 4 ↔ Real.log 3 / 2 < β) ∧
      ((∀ lam : ℝ, 0 ≤ x2 β + lam ^ 2 * x2 β - 3 * lam) ↔ β ≤ Real.log 3 / 2) := by
    intro β hβ
    have h2β : 0 < 2 * β := by linarith
    have hexp_gt1 : 1 < Real.exp (2 * β) := Real.one_lt_exp_iff.mpr h2β
    have hden : 0 < Real.exp (2 * β) - 1 := by linarith
    have hx2_pos : 0 < x2 β := by
      dsimp only [x2]
      positivity
    have hdiff : x2 β - 3 / 2 = (3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1) := by
      dsimp only [x2]
      field_simp [ne_of_gt hden]
      ring
    have hle_iff : (9 : ℝ) / 4 ≤ P β ↔ β ≤ Real.log 3 / 2 := by
      constructor
      · intro hge
        have hx2_ge : (3 / 2 : ℝ) ≤ x2 β := by
          dsimp only [P] at hge
          nlinarith
        have hdiv_nn : 0 ≤ (3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1) := by
          linarith
        have hmul_nn : 0 ≤ (Real.exp (2 * β) - 1) * ((3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1)) :=
          mul_nonneg (le_of_lt hden) hdiv_nn
        rw [mul_div_cancel₀ _ (ne_of_gt hden)] at hmul_nn
        have hexp_le : Real.exp (2 * β) ≤ Real.exp (Real.log 3) := by
          rw [Real.exp_log (by norm_num : (0 : ℝ) < 3)]
          linarith
        have h2β_le : 2 * β ≤ Real.log 3 := Real.exp_le_exp.mp hexp_le
        linarith
      · intro hβ_le
        have h2β_le : 2 * β ≤ Real.log 3 := by linarith
        have hexp_le : Real.exp (2 * β) ≤ 3 := by
          have h := Real.exp_le_exp.mpr h2β_le
          rwa [Real.exp_log (by norm_num : (0 : ℝ) < 3)] at h
        have hdiv_nn : 0 ≤ (3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1) :=
          div_nonneg (by linarith) (le_of_lt hden)
        have hx2_ge : (3 / 2 : ℝ) ≤ x2 β := by linarith
        dsimp only [P]
        nlinarith
    have hlt_iff : (9 : ℝ) / 4 < P β ↔ β < Real.log 3 / 2 := by
      constructor
      · intro hgt
        have hx2_gt : (3 / 2 : ℝ) < x2 β := by
          dsimp only [P] at hgt
          nlinarith
        have hdiv_pos : 0 < (3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1) := by
          linarith
        have hmul_pos : 0 < (Real.exp (2 * β) - 1) * ((3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1)) :=
          mul_pos hden hdiv_pos
        rw [mul_div_cancel₀ _ (ne_of_gt hden)] at hmul_pos
        have hexp_lt : Real.exp (2 * β) < Real.exp (Real.log 3) := by
          rw [Real.exp_log (by norm_num : (0 : ℝ) < 3)]
          linarith
        have h2β_lt : 2 * β < Real.log 3 := Real.exp_lt_exp.mp hexp_lt
        linarith
      · intro hβ_lt
        have h2β_lt : 2 * β < Real.log 3 := by linarith
        have hexp_lt : Real.exp (2 * β) < 3 := by
          have h := Real.exp_lt_exp.mpr h2β_lt
          rwa [Real.exp_log (by norm_num : (0 : ℝ) < 3)] at h
        have hdiv_pos : 0 < (3 - Real.exp (2 * β)) / (Real.exp (2 * β) - 1) :=
          div_pos (by linarith) hden
        have hx2_gt : (3 / 2 : ℝ) < x2 β := by linarith
        dsimp only [P]
        nlinarith
    have hexcl_iff : P β < (9 : ℝ) / 4 ↔ Real.log 3 / 2 < β := by
      rw [← not_le, hle_iff, not_le]
    have hcone_iff :
        (∀ lam : ℝ, 0 ≤ x2 β + lam ^ 2 * x2 β - 3 * lam) ↔ β ≤ Real.log 3 / 2 := by
      have hc := (ambient_3d_heisenberg_uncertainty_excludes_neumann.2.1 (x2 β) (x2 β) hx2_pos).1
      have hsq : x2 β * x2 β = P β := by dsimp only [P]; ring
      rw [hsq] at hc
      exact hc.trans hle_iff
    exact ⟨hx2_pos, hle_iff, hlt_iff, hexcl_iff, hcone_iff⟩
  have hbd : P (Real.log 3 / 2) = (9 : ℝ) / 4 := by
    dsimp only [P, x2]
    have h2 : 2 * (Real.log 3 / 2) = Real.log 3 := by ring
    rw [h2, Real.exp_log (by norm_num : (0 : ℝ) < 3)]
    norm_num
  have hlog3_lt2 : Real.log 3 < 2 := by
    have h3lt : (3 : ℝ) < Real.exp 2 := by
      have h := Real.add_one_lt_exp (by norm_num : (2 : ℝ) ≠ 0)
      linarith
    have hexp_lt : Real.exp (Real.log 3) < Real.exp 2 := by
      rwa [Real.exp_log (by norm_num : (0 : ℝ) < 3)]
    exact Real.exp_lt_exp.mp hexp_lt
  have hhalf_lt_log3 : (1 / 2 : ℝ) < Real.log 3 := by
    have hneg : (1 / 2 : ℝ) < Real.exp (-(1 / 2 : ℝ)) := by
      have h := Real.add_one_lt_exp (by norm_num : (-(1 / 2 : ℝ)) ≠ 0)
      linarith
    rw [Real.exp_neg] at hneg
    have hexp_pos : 0 < Real.exp (1 / 2 : ℝ) := Real.exp_pos _
    have hmul : (1 / 2 : ℝ) * Real.exp (1 / 2 : ℝ) < 1 := by
      have h := mul_lt_mul_of_pos_right hneg hexp_pos
      rwa [inv_mul_cancel₀ (ne_of_gt hexp_pos)] at h
    have hexp_lt3 : Real.exp (1 / 2 : ℝ) < Real.exp (Real.log 3) := by
      rw [Real.exp_log (by norm_num : (0 : ℝ) < 3)]
      linarith
    exact Real.exp_lt_exp.mp hexp_lt3
  refine ⟨hgen, hbd, ?_, ?_⟩
  · have h1 := hgen 1 one_pos
    have hlt1 : Real.log 3 / 2 < (1 : ℝ) := by linarith
    refine ⟨h1.2.2.2.1.mpr hlt1, fun hcone => ?_⟩
    have hle1 := h1.2.2.2.2.mp hcone
    linarith
  · have hq := hgen (1 / 4) (by norm_num)
    have hltq : (1 / 4 : ℝ) < Real.log 3 / 2 := by linarith
    exact ⟨hq.2.2.1.mpr hltq, hq.2.2.2.2.mpr (le_of_lt hltq)⟩

end OSTQD_MATRIX_KMS_HSMI
