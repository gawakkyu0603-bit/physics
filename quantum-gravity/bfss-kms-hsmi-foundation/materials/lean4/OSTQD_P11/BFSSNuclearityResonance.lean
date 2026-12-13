import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic

/-!
# OSTQD_P11.BFSSNuclearityResonance

Machine-checked algebraic, operator-theoretic, and analytic cores for Theorem 1:
1. Massless limit `μ → 0⁺` Cartan multiplet ZPE cancellation and `O((βμ)⁻⁹)` partition divergence.
2. Unprojected Schatten `𝒮_p` divergence from essential spectrum accumulation below threshold.
3. Parity-induced KLMN relative form-bound unit saturation `a ≤ 1` for symmetric matrix perturbations.
4. One-loop `SO(9)` complex velocity supertrace cancellation `STr(δ^k) = 0` (`k = 0..3`) and
   exact `k = 4` coefficient `-15/16`, plus angular thermal-mass sign reversal for `x ≥ 8`.
5. Two-loop Becker-Becker-Polchinski-Tseytlin Legendre sign reversal (`+4 A² p⁶`), exact
   Legendre duality, global Hamiltonian bounds, and resummed gravitational well softening.
6. All-loop finite-rank observer-core BDL nuclearity upper-bound (`ln Z_R = O(M_O²)`) two-regime
   theorem (`β ≥ β_*` `β`-uniform IR bound; `0 < β < β_*` UV log-order `n = 0⁺ < 1`), IMS
   `O(M_O⁻²)` localization penalty decay, and microscopic 3-parton Fock KLMN stability bound.
7. Finite-sum Gibbs-weight Hilbert-Schmidt nuclearity ratio & energy-shift invariance,
   scale-invariant matrix-element pure-point HSMI eigenvector triviality core, and explicit
   `-7` vs `+4` analytic-expression core-partition `Θ(M_O²)` sign-reversal counterexample.
-/

open scoped BigOperators Matrix ComplexOrder
open Filter Topology

namespace OSTQD_P11.BFSSNuclearityResonance

/-! ### 1. Cartan Multiplet `μ → 0⁺` Divergence and Unprojected Schatten No-Go -/

/-- Bosonic part of the single-mode 16-supercharge BMN Cartan partition function
`((2 sinh(x/6))³ (2 sinh(x/12))⁶)⁻¹` at dimensionless `x = β μ > 0`. -/
noncomputable def bmnCartanBosonPartition (x : ℝ) : ℝ :=
  ((2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6)⁻¹

/-- Full single-mode 16-supercharge BMN Cartan partition function with 3 `SO(3)` bosons (`μ/3`),
6 `SO(6)` bosons (`μ/6`), and 8 complex fermions (`μ/4`). -/
noncomputable def bmnCartanPartition (x : ℝ) : ℝ :=
  (2 * Real.cosh (x / 8)) ^ 8 * bmnCartanBosonPartition x

/-- Exact zero-point energy cancellation of the 16-supercharge BMN Cartan supermultiplet
(`3·(μ/3) + 6·(μ/6) - 8·(μ/4) = 0`) and strict positivity with fermionic enhancement factor
`(2 cosh(x/8))^8 ≥ 256` for all `x > 0`. -/
theorem cartan_zpe_cancellation_and_positivity (μ x : ℝ) (hx : 0 < x) :
    3 * (μ / 3) + 6 * (μ / 6) - 8 * (μ / 4) = 0 ∧
    256 * bmnCartanBosonPartition x ≤ bmnCartanPartition x ∧
    0 < bmnCartanPartition x := by
  have hs1 : 0 < Real.sinh (x / 6) := Real.sinh_pos_iff.mpr (by linarith)
  have hs2 : 0 < Real.sinh (x / 12) := Real.sinh_pos_iff.mpr (by linarith)
  have hbos : 0 < bmnCartanBosonPartition x := by
    unfold bmnCartanBosonPartition; positivity
  have hcosh1 : 1 ≤ Real.cosh (x / 8) := Real.one_le_cosh (x / 8)
  have hpow : (256 : ℝ) ≤ (2 * Real.cosh (x / 8)) ^ 8 := by
    have h2 : (2 : ℝ) ≤ 2 * Real.cosh (x / 8) := by linarith
    have h8 : (2 : ℝ) ^ 8 ≤ (2 * Real.cosh (x / 8)) ^ 8 := pow_le_pow_left₀ (by norm_num) h2 8
    norm_num at h8
    exact h8
  refine ⟨by ring, ?_, ?_⟩
  · unfold bmnCartanPartition
    exact mul_le_mul_of_nonneg_right hpow hbos.le
  · unfold bmnCartanPartition
    have : (0 : ℝ) < (2 * Real.cosh (x / 8)) ^ 8 := by linarith
    positivity

/-- For every fixed `β > 0`, the 16-supercharge Cartan partition function satisfies the explicit
asymptotic lower bound `629856 / (β μ)⁹ ≤ bmnCartanPartition (β μ)` on `0 < β μ ≤ 1` and diverges
as `μ → 0⁺` (`bmnCartanPartition (β * μ) → +∞`), precluding an unprojected massless trace. -/
theorem cartan_partition_tendsto_top_mu_zero (β : ℝ) (hβ : 0 < β) :
    (∀ μ : ℝ, 0 < μ → β * μ ≤ 1 →
      (629856 : ℝ) / (β * μ) ^ 9 ≤ bmnCartanPartition (β * μ)) ∧
    Tendsto (fun μ : ℝ => bmnCartanPartition (β * μ)) (nhdsWithin 0 (Set.Ioi 0)) atTop := by
  have hsinh_le : ∀ t : ℝ, 0 < t → t ≤ 1 / 2 → Real.sinh t ≤ 2 * t := by
    intro t ht0 ht1
    have h1mt_pos : 0 < 1 - t := by linarith
    have hexp_neg_ge : 1 - t ≤ Real.exp (-t) := by
      have := Real.add_one_le_exp (-t)
      linarith
    have hexp_le : Real.exp t ≤ (1 - t)⁻¹ := by
      rw [← inv_inv (Real.exp t), ← Real.exp_neg]
      exact (inv_le_inv₀ (Real.exp_pos (-t)) h1mt_pos).mpr hexp_neg_ge
    rw [Real.sinh_eq]
    have hdiff : (1 - t)⁻¹ - (1 - t) ≤ 4 * t := by
      have hmul : 1 - (1 - t) ^ 2 ≤ 4 * t * (1 - t) := by nlinarith
      have hrew : (1 - t)⁻¹ - (1 - t) = (1 - (1 - t) ^ 2) / (1 - t) := by
        field_simp [h1mt_pos.ne']
      rw [hrew, div_le_iff₀ h1mt_pos]
      exact hmul
    linarith
  have hquant : ∀ μ : ℝ, 0 < μ → β * μ ≤ 1 →
      (629856 : ℝ) / (β * μ) ^ 9 ≤ bmnCartanPartition (β * μ) := by
    intro μ hμ hbm1
    set x := β * μ
    have hx : 0 < x := mul_pos hβ hμ
    have hs1_pos : 0 < 2 * Real.sinh (x / 6) := by
      have := Real.sinh_pos_iff.mpr (show 0 < x / 6 by linarith)
      linarith
    have hs2_pos : 0 < 2 * Real.sinh (x / 12) := by
      have := Real.sinh_pos_iff.mpr (show 0 < x / 12 by linarith)
      linarith
    have hs1_le : 2 * Real.sinh (x / 6) ≤ (2 / 3 : ℝ) * x := by
      have := hsinh_le (x / 6) (by linarith) (by linarith)
      linarith
    have hs2_le : 2 * Real.sinh (x / 12) ≤ (1 / 3 : ℝ) * x := by
      have := hsinh_le (x / 12) (by linarith) (by linarith)
      linarith
    have hpow1 : (2 * Real.sinh (x / 6)) ^ 3 ≤ ((2 / 3 : ℝ) * x) ^ 3 :=
      pow_le_pow_left₀ hs1_pos.le hs1_le 3
    have hpow2 : (2 * Real.sinh (x / 12)) ^ 6 ≤ ((1 / 3 : ℝ) * x) ^ 6 :=
      pow_le_pow_left₀ hs2_pos.le hs2_le 6
    have hden_pos : 0 < (2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6 := by positivity
    have hden_le : (2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6 ≤
        (8 / 19683 : ℝ) * x ^ 9 := by
      have hmul := mul_le_mul hpow1 hpow2 (by positivity) (by positivity)
      have hrhs : ((2 / 3 : ℝ) * x) ^ 3 * ((1 / 3 : ℝ) * x) ^ 6 = (8 / 19683 : ℝ) * x ^ 9 := by ring
      rwa [hrhs] at hmul
    have hinv_ge : ((8 / 19683 : ℝ) * x ^ 9)⁻¹ ≤ bmnCartanBosonPartition x := by
      unfold bmnCartanBosonPartition
      exact (inv_le_inv₀ (by positivity) hden_pos).mpr hden_le
    have h256 := (cartan_zpe_cancellation_and_positivity 0 x hx).2.1
    have hlhs : (629856 : ℝ) / x ^ 9 = 256 * ((8 / 19683 : ℝ) * x ^ 9)⁻¹ := by
      have hx9 : x ^ 9 ≠ 0 := by positivity
      field_simp [hx9]
      norm_num
    rw [hlhs]
    exact le_trans (mul_le_mul_of_nonneg_left hinv_ge (by norm_num)) h256
  refine ⟨hquant, ?_⟩
  have hbm : Tendsto (fun μ : ℝ => β * μ) (nhdsWithin 0 (Set.Ioi 0)) (nhdsWithin 0 (Set.Ioi 0)) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _ ?_ ?_
    · have hc : Continuous (fun μ : ℝ => β * μ) := by fun_prop
      simpa using (hc.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with μ hμ
      exact mul_pos hβ hμ
  suffices h0 : Tendsto bmnCartanPartition (nhdsWithin 0 (Set.Ioi 0)) atTop from h0.comp hbm
  have hden : Tendsto (fun x : ℝ => (2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6)
      (nhdsWithin 0 (Set.Ioi 0)) (nhdsWithin 0 (Set.Ioi 0)) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _ ?_ ?_
    · have hc : Continuous (fun x : ℝ => (2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6) := by
        fun_prop
      have hval : (2 * Real.sinh ((0 : ℝ) / 6)) ^ 3 * (2 * Real.sinh ((0 : ℝ) / 12)) ^ 6 = 0 := by
        simp
      simpa [hval] using (hc.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with x hx
      have hx0 : 0 < x := hx
      have hs1 : 0 < Real.sinh (x / 6) := Real.sinh_pos_iff.mpr (by linarith)
      have hs2 : 0 < Real.sinh (x / 12) := Real.sinh_pos_iff.mpr (by linarith)
      show 0 < (2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6
      positivity
  have hbos : Tendsto bmnCartanBosonPartition (nhdsWithin 0 (Set.Ioi 0)) atTop := by
    change Tendsto (fun x : ℝ => ((2 * Real.sinh (x / 6)) ^ 3 * (2 * Real.sinh (x / 12)) ^ 6)⁻¹)
      (nhdsWithin 0 (Set.Ioi 0)) atTop
    exact tendsto_inv_nhdsGT_zero.comp hden
  have h256 : Tendsto (fun x : ℝ => 256 * bmnCartanBosonPartition x) (nhdsWithin 0 (Set.Ioi 0)) atTop :=
    hbos.const_mul_atTop (by norm_num : (0 : ℝ) < 256)
  refine tendsto_atTop_mono' _ ?_ h256
  filter_upwards [self_mem_nhdsWithin] with x hx
  exact (cartan_zpe_cancellation_and_positivity 0 x hx).2.1

/-- Unprojected Schatten `𝒮_p` divergence core: given any infinite sequence `E : ℕ → ℝ`
bounded above by `E_*` (representing energies of an infinite orthonormal family inside a
bounded-energy infinite-rank spectral projection `Ran P_{(-∞, E_*]}`), for every `β > 0` and
`p > 0`, the partial Schatten-`p` sums `∑_{k < M} exp(-p β E k)` are bounded below by
`M * exp(-p β E_*)` and diverge to `+∞` as `M → ∞`. -/
theorem essential_spectrum_schatten_nogo (E : ℕ → ℝ) (E_star β p : ℝ)
    (hβ : 0 < β) (hp : 0 < p) (hE : ∀ k, E k ≤ E_star) :
    (∀ M : ℕ, (M : ℝ) * Real.exp (-(p * β * E_star)) ≤
        ∑ k ∈ Finset.range M, Real.exp (-(p * β * E k))) ∧
    Tendsto (fun M : ℕ => ∑ k ∈ Finset.range M, Real.exp (-(p * β * E k))) atTop atTop := by
  have hlb : ∀ M : ℕ, (M : ℝ) * Real.exp (-(p * β * E_star)) ≤
      ∑ k ∈ Finset.range M, Real.exp (-(p * β * E k)) := by
    intro M
    have hterm : ∀ k ∈ Finset.range M,
        Real.exp (-(p * β * E_star)) ≤ Real.exp (-(p * β * E k)) := by
      intro k _
      apply Real.exp_le_exp.mpr
      have hpb : 0 < p * β := mul_pos hp hβ
      nlinarith [hE k]
    calc (M : ℝ) * Real.exp (-(p * β * E_star))
        = ∑ _k ∈ Finset.range M, Real.exp (-(p * β * E_star)) := by
            simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ k ∈ Finset.range M, Real.exp (-(p * β * E k)) := Finset.sum_le_sum hterm
  refine ⟨hlb, ?_⟩
  have hpos : 0 < Real.exp (-(p * β * E_star)) := Real.exp_pos _
  have hlin : Tendsto (fun M : ℕ => (M : ℝ) * Real.exp (-(p * β * E_star))) atTop atTop :=
    tendsto_natCast_atTop_atTop.atTop_mul_const hpos
  exact tendsto_atTop_mono hlb hlin

/-! ### 2. Parity-Induced KLMN Relative Form-Bound Unit Saturation -/

/-- Parity-induced KLMN unit saturation on finite-dimensional complex matrix algebras:
if Hermitian `H₀, V` and `P` satisfy `P * H₀ * Pᴴ = H₀`, `P * V * Pᴴ = -V`, and `H₀ + V ⪰ 0`,
then:
1. `H₀ - V ⪰ 0` (so relative form bound `a ≤ 1` with `b = 0`), AND
2. Any zero-energy state `v` of `H₀ + V` with positive free energy `⟨v, H₀ v⟩ > 0` saturates
   `|⟨v, V v⟩| = ⟨v, H₀ v⟩`, obstructing any strict `b = 0` relative form bound `a < 1`. -/
theorem parity_klmn_unit_saturation {ι : Type*} [Fintype ι] [DecidableEq ι]
    (H₀ V P : Matrix ι ι ℂ)
    (hPH : P * H₀ * Pᴴ = H₀) (hPV : P * V * Pᴴ = -V)
    (hpos : (H₀ + V).PosSemidef) :
    (H₀ - V).PosSemidef ∧
    (∀ v : ι → ℂ, (star v ⬝ᵥ (H₀ + V) *ᵥ v).re = 0 → 0 < (star v ⬝ᵥ H₀ *ᵥ v).re →
      |(star v ⬝ᵥ V *ᵥ v).re| = (star v ⬝ᵥ H₀ *ᵥ v).re ∧
      ∀ a : ℝ, a < 1 → ¬ (|(star v ⬝ᵥ V *ᵥ v).re| ≤ a * (star v ⬝ᵥ H₀ *ᵥ v).re)) := by
  have hconj : (P * (H₀ + V) * Pᴴ).PosSemidef := hpos.mul_mul_conjTranspose_same P
  have heq : P * (H₀ + V) * Pᴴ = H₀ - V := by
    calc P * (H₀ + V) * Pᴴ
        = P * H₀ * Pᴴ + P * V * Pᴴ := by
            rw [Matrix.mul_add, Matrix.add_mul]
      _ = H₀ + (-V) := by rw [hPH, hPV]
      _ = H₀ - V := sub_eq_add_neg H₀ V |>.symm
  have hsub : (H₀ - V).PosSemidef := by rwa [heq] at hconj
  refine ⟨hsub, ?_⟩
  intro v hv0 hH0
  have hsplit : (star v ⬝ᵥ (H₀ + V) *ᵥ v).re = (star v ⬝ᵥ H₀ *ᵥ v).re + (star v ⬝ᵥ V *ᵥ v).re := by
    rw [Matrix.add_mulVec, dotProduct_add, Complex.add_re]
  have hV_eq : (star v ⬝ᵥ V *ᵥ v).re = -(star v ⬝ᵥ H₀ *ᵥ v).re := by linarith
  have habs : |(star v ⬝ᵥ V *ᵥ v).re| = (star v ⬝ᵥ H₀ *ᵥ v).re := by
    rw [hV_eq, abs_neg, abs_of_pos hH0]
  refine ⟨habs, fun a ha hle => ?_⟩
  rw [habs] at hle
  nlinarith

/-! ### 3. One-Loop `SO(9)` Velocity Supertrace and Angular Thermal Mass -/

/-- Complex-mode velocity-shift supertrace `STr^ℂ(δ^k)` for all 8 complex off-diagonal bosonic
shifts `(0⁶, +2Δ, -2Δ)` minus the 8 complex off-diagonal fermionic shifts `(+Δ⁴, -Δ⁴)`. -/
def velocitySupertrace (Δ : ℝ) (k : ℕ) : ℝ :=
  6 * (0 : ℝ) ^ k + (2 * Δ) ^ k + (-2 * Δ) ^ k - (4 * Δ ^ k + 4 * (-Δ) ^ k)

/-- Exact supersymmetric cancellation of `STr^ℂ(δ^k)` for `k = 0, 1, 2, 3` (matching the
vanishing of `r, 1/r, 1/r³, 1/r⁵` static and velocity potentials) and exact `k = 4` gravitational
coefficient `-(5/128) · STr^ℂ(δ⁴) = -(15/16) Δ⁴` reproducing the 11D supergravity `-15 v⁴/(16 r⁷)`. -/
theorem oneloop_so9_velocity_supertrace_vanishing (Δ : ℝ) :
    velocitySupertrace Δ 0 = 0 ∧
    velocitySupertrace Δ 1 = 0 ∧
    velocitySupertrace Δ 2 = 0 ∧
    velocitySupertrace Δ 3 = 0 ∧
    velocitySupertrace Δ 4 = 24 * Δ ^ 4 ∧
    (-(5 : ℝ) / 128) * velocitySupertrace Δ 4 = -(15 : ℝ) / 16 * Δ ^ 4 := by
  unfold velocitySupertrace
  refine ⟨by norm_num, by ring, by ring, by ring, by ring, by ring⟩

/-- Dimensionless `SO(9)` angular-averaged thermal-mass sign factor `8 - x coth(x)`. -/
noncomputable def thermalMassSignFactor (x : ℝ) : ℝ :=
  8 - x * (Real.cosh x / Real.sinh x)

/-- Exact sign reversal of the one-loop `SO(9)` angular-averaged thermal mass:
`thermalMassSignFactor 1 > 0` at small `x` AND `thermalMassSignFactor x < 0` for every `x ≥ 8`
(since `cosh x > sinh x > 0` implies `x coth x > x ≥ 8`). -/
theorem thermal_mass_sign_reversal_high_bw0 :
    0 < thermalMassSignFactor 1 ∧
    ∀ x : ℝ, 8 ≤ x → thermalMassSignFactor x < 0 := by
  refine ⟨?_, ?_⟩
  · unfold thermalMassSignFactor
    have hsh1 : 0 < Real.sinh 1 := Real.sinh_pos_iff.mpr one_pos
    have h2_lt_e : (2 : ℝ) < Real.exp 1 := by linarith [Real.add_one_lt_exp (one_ne_zero)]
    have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
    have hprod : Real.exp 1 * Real.exp (-1) = 1 := by
      rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
    have hch_lt : Real.cosh 1 < 8 * Real.sinh 1 := by
      rw [Real.cosh_eq, Real.sinh_eq]
      have h9 : 9 * Real.exp (-1) < 7 * Real.exp 1 := by
        have hsq : 4 < Real.exp 1 * Real.exp 1 := by nlinarith
        nlinarith [hprod, hsq, Real.exp_pos (-1)]
      linarith
    have hcoth_lt8 : Real.cosh 1 / Real.sinh 1 < 8 := (div_lt_iff₀ hsh1).mpr hch_lt
    linarith
  · intro x hx
    unfold thermalMassSignFactor
    have hxpos : 0 < x := by linarith
    have hsh : 0 < Real.sinh x := Real.sinh_pos_iff.mpr hxpos
    have hch_gt_sh : Real.sinh x < Real.cosh x := by
      have hdiff : Real.cosh x - Real.sinh x = Real.exp (-x) := by
        rw [Real.cosh_eq, Real.sinh_eq]
        ring
      linarith [Real.exp_pos (-x)]
    have hcoth : 1 < Real.cosh x / Real.sinh x := (one_lt_div hsh).mpr hch_gt_sh
    nlinarith

/-! ### 4. Two-Loop BBPT Legendre Sign Reversal and Global Hamiltonian Bounds -/

/-- Resummed Becker-Becker-Polchinski-Tseytlin (BBPT) two-loop Lagrangian
`L(v) = (1 - √(1 - 8 A v²)) / (8 A)`. -/
noncomputable def bbptLagrangian (A v : ℝ) : ℝ :=
  (1 - Real.sqrt (1 - 8 * A * v ^ 2)) / (8 * A)

/-- Resummed BBPT Hamiltonian `H(p) = (√(1 + 8 A p²) - 1) / (8 A)`. -/
noncomputable def bbptHamiltonian (A p : ℝ) : ℝ :=
  (Real.sqrt (1 + 8 * A * p ^ 2) - 1) / (8 * A)

/-- Exact Legendre duality between `bbptLagrangian` and `bbptHamiltonian`: for every `A > 0`
and `p ∈ ℝ`, setting `v = p / √(1 + 8 A p²)` satisfies `8 A v² < 1`, `H(p) + L(v) = p * v`,
and `v / √(1 - 8 A v²) = p`. -/
theorem bbpt_legendre_duality_exact (A p : ℝ) (hA : 0 < A) :
    let s := Real.sqrt (1 + 8 * A * p ^ 2)
    let v := p / s
    8 * A * v ^ 2 < 1 ∧
    bbptHamiltonian A p + bbptLagrangian A v = p * v ∧
    v / Real.sqrt (1 - 8 * A * v ^ 2) = p := by
  intro s v
  have hpos : 0 < 1 + 8 * A * p ^ 2 := by positivity
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hpos
  have hs_sq : s ^ 2 = 1 + 8 * A * p ^ 2 := Real.sq_sqrt hpos.le
  have hv_sq : 1 - 8 * A * v ^ 2 = (1 / s) ^ 2 := by
    dsimp [v]
    field_simp [hs_pos.ne']
    nlinarith [hs_sq]
  have hlt : 8 * A * v ^ 2 < 1 := by
    have : 0 < (1 / s) ^ 2 := by positivity
    linarith [hv_sq]
  have hsqrt_v : Real.sqrt (1 - 8 * A * v ^ 2) = 1 / s := by
    rw [hv_sq, Real.sqrt_sq (by positivity)]
  refine ⟨hlt, ?_, ?_⟩
  · unfold bbptHamiltonian bbptLagrangian
    rw [hsqrt_v]
    have h8A : (8 : ℝ) * A ≠ 0 := by positivity
    dsimp [v]
    field_simp [h8A, hs_pos.ne']
    nlinarith [hs_sq]
  · rw [hsqrt_v]
    dsimp [v]
    field_simp [hs_pos.ne']

/-- Global BBPT Hamiltonian two-sided sandwich and two-loop repulsive sign reversal:
for all `A > 0` and `p ∈ ℝ`,
`max(0, p²/2 - A p⁴) ≤ H(p) ≤ min(p²/2, p²/2 - A p⁴ + 4 A² p⁶)`.
In particular, the two-loop term `+4 A² p⁶` is strictly repulsive, reversing the sign of
`-L^{(2L)}` and guaranteeing global positivity `H(p) ≥ 0`. -/
theorem bbpt_hamiltonian_global_bounds (A p : ℝ) (hA : 0 < A) :
    0 ≤ bbptHamiltonian A p ∧
    (1 / 2 : ℝ) * p ^ 2 - A * p ^ 4 ≤ bbptHamiltonian A p ∧
    bbptHamiltonian A p ≤ (1 / 2 : ℝ) * p ^ 2 ∧
    bbptHamiltonian A p ≤ (1 / 2 : ℝ) * p ^ 2 - A * p ^ 4 + 4 * A ^ 2 * p ^ 6 := by
  unfold bbptHamiltonian
  set u := 8 * A * p ^ 2 with hu_def
  have hu : 0 ≤ u := by positivity
  have h8A : 0 < 8 * A := by positivity
  set s := Real.sqrt (1 + u)
  have hs_nonneg : 0 ≤ s := Real.sqrt_nonneg _
  have hs_sq : s ^ 2 = 1 + u := Real.sq_sqrt (by linarith)
  have hs_ge1 : 1 ≤ s := by nlinarith [hs_sq, hs_nonneg]
  have h1 : 0 ≤ (s - 1) / (8 * A) := div_nonneg (by linarith) h8A.le
  have h2 : (1 / 2 : ℝ) * p ^ 2 - A * p ^ 4 ≤ (s - 1) / (8 * A) := by
    rw [le_div_iff₀ h8A]
    have htarget : ((1 / 2 : ℝ) * p ^ 2 - A * p ^ 4) * (8 * A) = (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2 := by
      rw [hu_def]; ring
    rw [htarget]
    by_cases hsign : 1 + (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2 ≤ 0
    · linarith [hs_nonneg]
    · push Not at hsign
      have hsq : (1 + (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2) ^ 2 ≤ s ^ 2 := by
        rw [hs_sq]
        have hfact : (1 + u) - (1 + (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2) ^ 2 =
            (1 / 8 : ℝ) * u ^ 3 * (1 - u / 8) := by ring
        have hquad_pos : 0 ≤ (1 / 8 : ℝ) * u ^ 3 * (1 - u / 8) := by
          -- Wait: if u > 8, 1 + u/2 - u^2/8 = 1 + u(4 - u)/8 <= 1 - 4 < 0, contradicting hsign!
          have hu_lt : u < 8 := by nlinarith
          have : 0 ≤ 1 - u / 8 := by linarith
          positivity
        linarith
      nlinarith
  have h3 : (s - 1) / (8 * A) ≤ (1 / 2 : ℝ) * p ^ 2 := by
    rw [div_le_iff₀ h8A]
    have htarget : (1 / 2 : ℝ) * p ^ 2 * (8 * A) = (1 / 2 : ℝ) * u := by rw [hu_def]; ring
    rw [htarget]
    nlinarith [hs_sq, hs_nonneg]
  have h4 : (s - 1) / (8 * A) ≤ (1 / 2 : ℝ) * p ^ 2 - A * p ^ 4 + 4 * A ^ 2 * p ^ 6 := by
    rw [div_le_iff₀ h8A]
    have htarget : ((1 / 2 : ℝ) * p ^ 2 - A * p ^ 4 + 4 * A ^ 2 * p ^ 6) * (8 * A) =
        (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2 + (1 / 16 : ℝ) * u ^ 3 := by
      rw [hu_def]; ring
    rw [htarget]
    have hrhs_pos : 0 ≤ 1 + (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2 + (1 / 16 : ℝ) * u ^ 3 := by
      have : 1 + (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2 + (1 / 16 : ℝ) * u ^ 3 =
          1 + (1 / 2 : ℝ) * u + (1 / 16 : ℝ) * u ^ 2 * (u - 2) := by ring
      nlinarith [sq_nonneg (u - 1)]
    have hdiff : (1 + (1 / 2 : ℝ) * u - (1 / 8 : ℝ) * u ^ 2 + (1 / 16 : ℝ) * u ^ 3) ^ 2 - s ^ 2 =
        (1 / 256 : ℝ) * u ^ 4 * (u ^ 2 - 4 * u + 20) := by
      rw [hs_sq]; ring
    have hpos_diff : 0 ≤ (1 / 256 : ℝ) * u ^ 4 * (u ^ 2 - 4 * u + 20) := by
      have hq : 0 ≤ u ^ 2 - 4 * u + 20 := by nlinarith [sq_nonneg (u - 2)]
      positivity
    nlinarith [hdiff, hpos_diff, hrhs_pos, hs_nonneg]
  exact ⟨h1, h2, h3, h4⟩

/-- Exact softening of the resummed gravitational well depth per bulk D0-brane:
for every `f₀ > 0` and `σ_P > 0`, the resummed depth `δE_res = (1/2 - (√(1+f₀) - 1)/f₀) σ_P`
is strictly positive, strictly softer than the bare one-loop depth `(1/8) f₀ σ_P`, and strictly
bounded by the kinetic ceiling `(1/2) σ_P`. -/
theorem bbpt_resummed_well_depth_bounds (f₀ σ_P : ℝ) (hf : 0 < f₀) (hσ : 0 < σ_P) :
    let dE := ((1 / 2 : ℝ) - (Real.sqrt (1 + f₀) - 1) / f₀) * σ_P
    0 < dE ∧ dE < (1 / 8 : ℝ) * f₀ * σ_P ∧ dE < (1 / 2 : ℝ) * σ_P := by
  intro dE
  set s := Real.sqrt (1 + f₀)
  have hs_pos : 0 < s := Real.sqrt_pos.mpr (by linarith)
  have hs_sq : s ^ 2 = 1 + f₀ := Real.sq_sqrt (by linarith)
  have hs_gt1 : 1 < s := by nlinarith [hs_sq, hs_pos]
  have hlt1 : (s - 1) / f₀ < 1 / 2 := by
    rw [div_lt_iff₀ hf]
    nlinarith [hs_sq, hs_pos]
  have hgt_sub : 1 / 2 - f₀ / 8 < (s - 1) / f₀ := by
    rw [lt_div_iff₀ hf]
    by_cases hneg : 1 + f₀ / 2 - f₀ ^ 2 / 8 ≤ 0
    · linarith [hs_pos]
    · push Not at hneg
      have hsq : (1 + f₀ / 2 - f₀ ^ 2 / 8) ^ 2 < s ^ 2 := by
        rw [hs_sq]
        have hf_lt : f₀ < 8 := by nlinarith
        have hfact : (1 + f₀) - (1 + f₀ / 2 - f₀ ^ 2 / 8) ^ 2 = (1 / 8 : ℝ) * f₀ ^ 3 * (1 - f₀ / 8) := by
          ring
        have hpos : 0 < (1 / 8 : ℝ) * f₀ ^ 3 * (1 - f₀ / 8) := by
          have : 0 < 1 - f₀ / 8 := by linarith
          positivity
        linarith
      nlinarith
  have hpos_ratio : 0 < (s - 1) / f₀ := div_pos (by linarith) hf
  refine ⟨?_, ?_, ?_⟩
  · dsimp [dE]; nlinarith
  · dsimp [dE]; nlinarith
  · dsimp [dE]; nlinarith

/-! ### 5. All-Loop Finite-Rank Observer-Core BDL Modular Nuclearity (Two-Regime Theorem) -/

/-- Convex `θ`-splitting nuclearity bound per adjoint degree of freedom on a finite-radius
observer core `SU(M_O)` at inverse temperature `β > 0` with Yukawa/Weyl parameters `A > 0, B`. -/
noncomputable def coreNuclearitySplit (A B β θ : ℝ) : ℝ :=
  B + A * (θ * β) + (9 / 2 : ℝ) * Real.log ((θ * β)⁻¹)

/-- Optimal crossover inverse temperature `β_* = 9 / (2 A)` separating the `β`-uniform IR regime
from the logarithmic UV regime. -/
noncomputable def coreNuclearityBetaStar (A : ℝ) : ℝ :=
  (9 : ℝ) / (2 * A)

/-- Two-regime optimal core BDL nuclearity bound `C_core(β)` achieved at `θ_* = min(1, β_*/β)`. -/
noncomputable def coreNuclearityOptimal (A B β : ℝ) : ℝ :=
  coreNuclearitySplit A B β (min 1 (coreNuclearityBetaStar A / β))

/-- Exact pointwise optimality of the `θ`-splitting bound: for every `A > 0`, `β > 0`, and
every admissible `θ ∈ (0, 1]`, the optimal two-regime bound satisfies
`coreNuclearityOptimal A B β ≤ coreNuclearitySplit A B β θ`. -/
theorem core_bdl_theta_splitting_optimal (A B β θ : ℝ)
    (hA : 0 < A) (hβ : 0 < β) (hθ0 : 0 < θ) (hθ1 : θ ≤ 1) :
    coreNuclearityOptimal A B β ≤ coreNuclearitySplit A B β θ := by
  unfold coreNuclearityOptimal coreNuclearitySplit coreNuclearityBetaStar
  set t := θ * β
  set t_star := min 1 ((9 : ℝ) / (2 * A) / β) * β
  have ht_pos : 0 < t := mul_pos hθ0 hβ
  have hts_eq : t_star = min β ((9 : ℝ) / (2 * A)) := by
    dsimp [t_star]
    rw [min_mul_of_nonneg _ _ hβ.le, one_mul, div_mul_cancel₀ _ hβ.ne']
  have hts_pos : 0 < t_star := by
    rw [hts_eq]
    exact lt_min hβ (by positivity)
  -- Key elementary convexity inequality: for all r > 0, log r ≤ r - 1 (from Real.log_le_sub_one_of_pos)
  have hlog : Real.log (t / t_star) ≤ t / t_star - 1 :=
    Real.log_le_sub_one_of_pos (div_pos ht_pos hts_pos)
  have hlog_eq : Real.log (t_star⁻¹) - Real.log (t⁻¹) = Real.log (t / t_star) := by
    rw [Real.log_inv, Real.log_inv, Real.log_div ht_pos.ne' hts_pos.ne']
    ring
  -- Show (9/2) * (t / t_star - 1) ≤ A * (t - t_star):
  by_cases hreg : (9 : ℝ) / (2 * A) ≤ β
  · -- IR regime: t_star = 9 / (2 A) => (9/2) / t_star = A identically!
    have hts : t_star = (9 : ℝ) / (2 * A) := by rw [hts_eq, min_eq_right hreg]
    have hcoef : (9 / 2 : ℝ) * (t / t_star - 1) = A * (t - t_star) := by
      rw [hts]; field_simp [hA.ne']
    linarith [hlog_eq, hlog, hcoef]
  · -- UV regime: β < 9 / (2 A) => t_star = β, t = θ β ≤ β = t_star, so t - t_star ≤ 0 and (9/2)/t_star > A!
    push Not at hreg
    have hts : t_star = β := by rw [hts_eq, min_eq_left hreg.le]
    have ht_le : t ≤ t_star := by
      rw [hts]; dsimp [t]; nlinarith
    have hA_lt : A < (9 / 2 : ℝ) / t_star := by
      rw [hts, lt_div_iff₀ hβ]
      have : (9 : ℝ) / (2 * A) * (2 * A) = 9 := div_mul_cancel₀ _ (by positivity)
      nlinarith
    have hlin : (9 / 2 : ℝ) * (t / t_star - 1) ≤ A * (t - t_star) := by
      have hrew : (9 / 2 : ℝ) * (t / t_star - 1) = ((9 / 2 : ℝ) / t_star) * (t - t_star) := by
        field_simp [hts_pos.ne']
      rw [hrew]
      nlinarith
    linarith [hlog_eq, hlog, hlin]

/-- IR / Low-Temperature `β`-Uniformity of the Core Nuclearity Upper Bound: for every
`β ≥ β_* = 9 / (2 A)`, the optimal all-loop core BDL nuclearity *upper bound*
`coreNuclearityOptimal A B β` plateaus to the `β`-independent constant
`B + 9/2 + (9/2) log(2A/9)` (the exact partition function itself is not claimed constant). -/
theorem core_bdl_ir_regime_beta_uniform (A B β : ℝ)
    (hA : 0 < A) (hβ : coreNuclearityBetaStar A ≤ β) :
    coreNuclearityOptimal A B β = B + (9 / 2 : ℝ) + (9 / 2 : ℝ) * Real.log (2 * A / 9) := by
  unfold coreNuclearityOptimal coreNuclearitySplit coreNuclearityBetaStar at *
  have hβ_pos : 0 < β := lt_of_lt_of_le (by positivity) hβ
  have hmin : min 1 ((9 : ℝ) / (2 * A) / β) = (9 : ℝ) / (2 * A) / β :=
    min_eq_right ((div_le_one hβ_pos).mpr hβ)
  rw [hmin, div_mul_cancel₀ _ hβ_pos.ne']
  have hmul : A * ((9 : ℝ) / (2 * A)) = 9 / 2 := by field_simp [hA.ne']
  have hinv : ((9 : ℝ) / (2 * A))⁻¹ = 2 * A / 9 := by field_simp
  rw [hmul, hinv]

/-- UV / High-Temperature Exact Logarithmic Formula and Buchholz-Wichmann Nuclearity Order
`n = 0⁺ < 1`: for every `0 < β < β_*`, `coreNuclearityOptimal A B β` equals
`C_IR + (9/2) log(β_* / β) - (9/2)(1 - β / β_*)`, and for every `ε > 0`,
`β ^ ε * coreNuclearityOptimal A B β → 0` as `β → 0⁺`. -/
theorem core_bdl_uv_regime_log_order_zero_plus (A B : ℝ) (hA : 0 < A) :
    (∀ β : ℝ, 0 < β → β < coreNuclearityBetaStar A →
      coreNuclearityOptimal A B β =
        (B + (9 / 2 : ℝ) + (9 / 2 : ℝ) * Real.log (2 * A / 9)) +
        (9 / 2 : ℝ) * Real.log (coreNuclearityBetaStar A / β) -
        (9 / 2 : ℝ) * (1 - β / coreNuclearityBetaStar A)) ∧
    (∀ ε : ℝ, 0 < ε →
      Tendsto (fun β : ℝ => β ^ ε * coreNuclearityOptimal A B β)
        (nhdsWithin 0 (Set.Ioi 0)) (nhds 0)) := by
  have hβs_pos : 0 < coreNuclearityBetaStar A := by unfold coreNuclearityBetaStar; positivity
  have huv_eq : ∀ β : ℝ, 0 < β → β < coreNuclearityBetaStar A →
      coreNuclearityOptimal A B β =
        (B + (9 / 2 : ℝ) + (9 / 2 : ℝ) * Real.log (2 * A / 9)) +
        (9 / 2 : ℝ) * Real.log (coreNuclearityBetaStar A / β) -
        (9 / 2 : ℝ) * (1 - β / coreNuclearityBetaStar A) := by
    intro β hβ hlt
    unfold coreNuclearityOptimal coreNuclearitySplit coreNuclearityBetaStar at *
    have hmin : min 1 ((9 : ℝ) / (2 * A) / β) = 1 :=
      min_eq_left ((one_le_div hβ).mpr hlt.le)
    rw [hmin, one_mul]
    have hlog_sum : Real.log (2 * A / 9) + Real.log (9 / (2 * A) / β) = Real.log (β⁻¹) := by
      rw [← Real.log_mul (by positivity) (by positivity)]
      congr 1
      field_simp [hA.ne', hβ.ne']
    have hAb : A * β = (9 / 2 : ℝ) * (β / (9 / (2 * A))) := by
      field_simp [hA.ne']
    linarith [hlog_sum, hAb]
  refine ⟨huv_eq, ?_⟩
  intro ε hε
  have hev : (fun β : ℝ => β ^ ε * coreNuclearityOptimal A B β) =ᶠ[nhdsWithin 0 (Set.Ioi 0)]
      (fun β : ℝ => β ^ ε * (B + A * β - (9 / 2 : ℝ) * Real.log β)) := by
    have hmem : Set.Ioo (0 : ℝ) (coreNuclearityBetaStar A) ∈ nhdsWithin (0 : ℝ) (Set.Ioi 0) :=
      Ioo_mem_nhdsGT hβs_pos
    filter_upwards [hmem] with β hβ
    unfold coreNuclearityOptimal coreNuclearitySplit
    have hmin : min 1 (coreNuclearityBetaStar A / β) = 1 :=
      min_eq_left ((one_le_div hβ.1).mpr hβ.2.le)
    rw [hmin, one_mul, Real.log_inv]
    ring
  rw [tendsto_congr' hev]
  have h1 : Tendsto (fun β : ℝ => β ^ ε) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    simpa [Real.zero_rpow hε.ne'] using
      (Real.continuousAt_rpow_const (0 : ℝ) ε (Or.inr hε.le)).tendsto.mono_left nhdsWithin_le_nhds
  have h2 : Tendsto (fun β : ℝ => β ^ ε * (B + A * β)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    have hlin : Tendsto (fun β : ℝ => B + A * β) (nhdsWithin 0 (Set.Ioi 0)) (nhds B) := by
      have hc : Continuous (fun β : ℝ => B + A * β) := by fun_prop
      simpa using (hc.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
    simpa using h1.mul hlin
  have h3 : Tendsto (fun β : ℝ => β ^ ε * Real.log β) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    simpa [mul_comm] using tendsto_log_mul_rpow_nhdsGT_zero hε
  have hcomb : Tendsto (fun β : ℝ => β ^ ε * (B + A * β) - (9 / 2 : ℝ) * (β ^ ε * Real.log β))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds (0 - (9 / 2 : ℝ) * 0)) :=
    h2.sub (h3.const_mul (9 / 2 : ℝ))
  simpa [mul_sub, mul_left_comm, mul_comm] using hcomb

/-- IMS localization kinetic penalty on an observer core of rank `M_O` and radius scale `c √x₂`. -/
noncomputable def imsLocalizationPenalty (c x₂ : ℝ) (M_O : ℕ) : ℝ :=
  Real.pi ^ 2 / (72 * c ^ 2 * (M_O : ℝ) ^ 2 * x₂)

/-- Exact `O(M_O⁻²)` decay and strict monotonic decrease of the IMS localization kinetic
penalty as the observer-core rank `M_O → ∞`, with strict positivity for every `M_O ≥ 1`. -/
theorem ims_penalty_inv_M2_decay (c x₂ : ℝ) (hc : 0 < c) (hx₂ : 0 < x₂) :
    (∀ M_O : ℕ, 1 ≤ M_O → 0 < imsLocalizationPenalty c x₂ M_O) ∧
    (∀ M_O : ℕ, 1 ≤ M_O →
      imsLocalizationPenalty c x₂ (M_O + 1) < imsLocalizationPenalty c x₂ M_O) ∧
    Tendsto (fun M_O : ℕ => imsLocalizationPenalty c x₂ M_O) atTop (nhds 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro M_O hM
    unfold imsLocalizationPenalty
    have hMpos : (0 : ℝ) < (M_O : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hM)
    have hpi : 0 < Real.pi := Real.pi_pos
    positivity
  · intro M_O hM
    unfold imsLocalizationPenalty
    have hMpos : (0 : ℝ) < (M_O : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hM)
    have hMlt : (M_O : ℝ) < ((M_O + 1 : ℕ) : ℝ) := by exact_mod_cast Nat.lt_succ_self M_O
    have hpi : 0 < Real.pi := Real.pi_pos
    apply div_lt_div_of_pos_left (by positivity) (by positivity)
    have hsq : (M_O : ℝ) ^ 2 < ((M_O + 1 : ℕ) : ℝ) ^ 2 := by nlinarith
    have hcoef : 0 < 72 * c ^ 2 * x₂ := by positivity
    nlinarith
  · have hrew : (fun M_O : ℕ => imsLocalizationPenalty c x₂ M_O) =
        fun M_O : ℕ => (Real.pi ^ 2 / (72 * c ^ 2 * x₂)) * ((M_O : ℝ) ^ 2)⁻¹ := by
      funext M_O
      unfold imsLocalizationPenalty
      ring
    rw [hrew]
    have hsq : Tendsto (fun M_O : ℕ => (M_O : ℝ) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num : 2 ≠ 0)).comp tendsto_natCast_atTop_atTop
    simpa using (tendsto_inv_atTop_zero.comp hsq).const_mul (Real.pi ^ 2 / (72 * c ^ 2 * x₂))

/-! ### 6. Microscopic 3-Parton Color-Algebra Prefactor and Fock KLMN Form Bound -/

/-- Exact microscopic `SU(N)` 3-parton Yukawa splitting prefactor
`C₃^{micro}(N, λ, m) = 2 √(λ / m) · N² / (N² - 2)`. -/
noncomputable def microscopicC3 (N : ℕ) (lam m : ℝ) : ℝ :=
  2 * Real.sqrt (lam / m) * ((N : ℝ) ^ 2 / ((N : ℝ) ^ 2 - 2))

/-- For all `N ≥ 2` and `λ, m > 0`, `microscopicC3 N lam m` exceeds its planar limit
`2 √(λ/m)`, strictly decreases with `N`, and converges to `2 √(λ/m)` as `N → ∞`. -/
theorem microscopic_c3_color_prefactor_limit (lam m : ℝ) (hlam : 0 < lam) (hm : 0 < m) :
    (∀ N : ℕ, 2 ≤ N → 2 * Real.sqrt (lam / m) < microscopicC3 N lam m) ∧
    (∀ N : ℕ, 2 ≤ N → microscopicC3 (N + 1) lam m < microscopicC3 N lam m) ∧
    Tendsto (fun N : ℕ => microscopicC3 N lam m) atTop (nhds (2 * Real.sqrt (lam / m))) := by
  have hrt : 0 < 2 * Real.sqrt (lam / m) := by positivity
  refine ⟨?_, ?_, ?_⟩
  · intro N hN
    unfold microscopicC3
    have hN2 : (4 : ℝ) ≤ (N : ℝ) ^ 2 := by
      have : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
      nlinarith
    have hden : 0 < (N : ℝ) ^ 2 - 2 := by linarith
    have hgt1 : 1 < (N : ℝ) ^ 2 / ((N : ℝ) ^ 2 - 2) := (one_lt_div hden).mpr (by linarith)
    nlinarith
  · intro N hN
    unfold microscopicC3
    have hN2 : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
    have hN1 : ((N + 1 : ℕ) : ℝ) = (N : ℝ) + 1 := by push_cast; ring
    rw [hN1]
    have hden1 : 0 < (N : ℝ) ^ 2 - 2 := by nlinarith
    have hden2 : 0 < ((N : ℝ) + 1) ^ 2 - 2 := by nlinarith
    have hfrac : ((N : ℝ) + 1) ^ 2 / (((N : ℝ) + 1) ^ 2 - 2) < (N : ℝ) ^ 2 / ((N : ℝ) ^ 2 - 2) := by
      rw [div_lt_div_iff₀ hden2 hden1]
      nlinarith
    exact mul_lt_mul_of_pos_left hfrac hrt
  · have hev : (fun N : ℕ => microscopicC3 N lam m) =ᶠ[atTop]
        (fun N : ℕ => 2 * Real.sqrt (lam / m) * (1 - 2 * ((N : ℝ) ^ 2)⁻¹)⁻¹) := by
      filter_upwards [eventually_ge_atTop 2] with N hN
      unfold microscopicC3
      have hNne : (N : ℝ) ≠ 0 := by exact_mod_cast (by omega : N ≠ 0)
      have hN2 : (4 : ℝ) ≤ (N : ℝ) ^ 2 := by
        have : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
        nlinarith
      have hden : (N : ℝ) ^ 2 - 2 ≠ 0 := by linarith
      congr 1
      field_simp [hNne, hden]
    rw [tendsto_congr' hev]
    have hinv2 : Tendsto (fun N : ℕ => ((N : ℝ) ^ 2)⁻¹) atTop (nhds 0) :=
      tendsto_inv_atTop_zero.comp ((tendsto_pow_atTop (by norm_num : 2 ≠ 0)).comp tendsto_natCast_atTop_atTop)
    have h1 : Tendsto (fun N : ℕ => (1 - 2 * ((N : ℝ) ^ 2)⁻¹)⁻¹) atTop (nhds ((1 - 2 * (0 : ℝ))⁻¹)) := by
      refine Tendsto.inv₀ ?_ (by norm_num)
      exact tendsto_const_nhds.sub (hinv2.const_mul 2)
    simpa using h1.const_mul (2 * Real.sqrt (lam / m))

/-- Finite-Fock-sector cubic 3-parton KLMN form bound: on the truncated sector `k ≤ n_max`
with free energy `H₀ |k⟩ = m k |k⟩`, the cubic matrix element `∑_{k < n_max} 2 (C₃/N) k √(k+1) |c_k| |c_{k+1}|`
is bounded by `a_st · ∑_{k ≤ n_max} m k |c_k|²` with `a_st = 2 C₃ √(m · n_max) / (N m^{3/2})`. -/
theorem fock_cubic_klmn_form_bound (n_max : ℕ) (C₃ N m : ℝ) (c : ℕ → ℝ)
    (hC : 0 ≤ C₃) (hN : 0 < N) (hm : 0 < m) :
    ∑ k ∈ Finset.range n_max,
      2 * (C₃ / N) * (k : ℝ) * Real.sqrt ((k : ℝ) + 1) * |c k| * |c (k + 1)| ≤
    (2 * C₃ * Real.sqrt (m * (n_max : ℝ)) / (N * m * Real.sqrt m)) *
      ∑ k ∈ Finset.range (n_max + 1), m * (k : ℝ) * (c k) ^ 2 := by
  have hsqrt_m : 0 < Real.sqrt m := Real.sqrt_pos.mpr hm
  have hcoef : 2 * C₃ * Real.sqrt (m * (n_max : ℝ)) / (N * m * Real.sqrt m) * m =
      2 * (C₃ / N) * Real.sqrt (n_max : ℝ) := by
    rw [Real.sqrt_mul hm.le]
    field_simp [hN.ne', hm.ne', hsqrt_m.ne']
  have hsum_step :
      ∑ k ∈ Finset.range n_max,
        2 * (C₃ / N) * (k : ℝ) * Real.sqrt ((k : ℝ) + 1) * |c k| * |c (k + 1)| ≤
      ∑ k ∈ Finset.range n_max,
        (C₃ / N) * Real.sqrt (n_max : ℝ) * ((k : ℝ) * (c k) ^ 2 + ((k : ℝ) + 1) * (c (k + 1)) ^ 2) := by
    apply Finset.sum_le_sum
    intro k hk
    have hk_lt : k < n_max := Finset.mem_range.mp hk
    have hk_le : (k : ℝ) + 1 ≤ (n_max : ℝ) := by exact_mod_cast hk_lt
    have hk0 : (0 : ℝ) ≤ (k : ℝ) := Nat.cast_nonneg k
    have hsq_k : Real.sqrt (k : ℝ) ≤ Real.sqrt (n_max : ℝ) :=
      Real.sqrt_le_sqrt (by linarith)
    have hamgm : 2 * (Real.sqrt (k : ℝ) * |c k|) * (Real.sqrt ((k : ℝ) + 1) * |c (k + 1)|) ≤
        (k : ℝ) * (c k) ^ 2 + ((k : ℝ) + 1) * (c (k + 1)) ^ 2 := by
      have h1 : (Real.sqrt (k : ℝ) * |c k|) ^ 2 = (k : ℝ) * (c k) ^ 2 := by
        rw [mul_pow, Real.sq_sqrt hk0, sq_abs]
      have h2 : (Real.sqrt ((k : ℝ) + 1) * |c (k + 1)|) ^ 2 = ((k : ℝ) + 1) * (c (k + 1)) ^ 2 := by
        rw [mul_pow, Real.sq_sqrt (by linarith), sq_abs]
      nlinarith [sq_nonneg (Real.sqrt (k : ℝ) * |c k| - Real.sqrt ((k : ℝ) + 1) * |c (k + 1)|)]
    have hk_eq : (k : ℝ) = Real.sqrt (k : ℝ) * Real.sqrt (k : ℝ) := (Real.mul_self_sqrt hk0).symm
    have hCN : 0 ≤ C₃ / N := div_nonneg hC hN.le
    calc 2 * (C₃ / N) * (k : ℝ) * Real.sqrt ((k : ℝ) + 1) * |c k| * |c (k + 1)|
        = (C₃ / N) * Real.sqrt (k : ℝ) *
            (2 * (Real.sqrt (k : ℝ) * |c k|) * (Real.sqrt ((k : ℝ) + 1) * |c (k + 1)|)) := by
            nth_rw 1 [hk_eq]
            ring
      _ ≤ (C₃ / N) * Real.sqrt (n_max : ℝ) *
            ((k : ℝ) * (c k) ^ 2 + ((k : ℝ) + 1) * (c (k + 1)) ^ 2) := by
            have hmid : 0 ≤ 2 * (Real.sqrt (k : ℝ) * |c k|) * (Real.sqrt ((k : ℝ) + 1) * |c (k + 1)|) := by
              positivity
            have hstep1 : (C₃ / N) * Real.sqrt (k : ℝ) ≤ (C₃ / N) * Real.sqrt (n_max : ℝ) :=
              mul_le_mul_of_nonneg_left hsq_k hCN
            exact mul_le_mul hstep1 hamgm hmid (by positivity)
  have hdouble :
      ∑ k ∈ Finset.range n_max, ((k : ℝ) * (c k) ^ 2 + ((k : ℝ) + 1) * (c (k + 1)) ^ 2) ≤
      2 * ∑ k ∈ Finset.range (n_max + 1), (k : ℝ) * (c k) ^ 2 := by
    rw [Finset.sum_add_distrib]
    have hleft : ∑ k ∈ Finset.range n_max, (k : ℝ) * (c k) ^ 2 ≤
        ∑ k ∈ Finset.range (n_max + 1), (k : ℝ) * (c k) ^ 2 := by
      rw [Finset.sum_range_succ]
      have : 0 ≤ (n_max : ℝ) * (c n_max) ^ 2 := by positivity
      linarith
    have hright : ∑ k ∈ Finset.range n_max, ((k : ℝ) + 1) * (c (k + 1)) ^ 2 ≤
        ∑ k ∈ Finset.range (n_max + 1), (k : ℝ) * (c k) ^ 2 := by
      rw [Finset.sum_range_succ']
      simp only [Nat.cast_zero, zero_mul, add_zero, Nat.cast_add, Nat.cast_one]
      exact le_rfl
    linarith
  calc ∑ k ∈ Finset.range n_max,
        2 * (C₃ / N) * (k : ℝ) * Real.sqrt ((k : ℝ) + 1) * |c k| * |c (k + 1)|
      ≤ ∑ k ∈ Finset.range n_max,
          (C₃ / N) * Real.sqrt (n_max : ℝ) *
            ((k : ℝ) * (c k) ^ 2 + ((k : ℝ) + 1) * (c (k + 1)) ^ 2) := hsum_step
    _ = (C₃ / N) * Real.sqrt (n_max : ℝ) *
          ∑ k ∈ Finset.range n_max, ((k : ℝ) * (c k) ^ 2 + ((k : ℝ) + 1) * (c (k + 1)) ^ 2) := by
          rw [← Finset.mul_sum]
    _ ≤ (C₃ / N) * Real.sqrt (n_max : ℝ) *
          (2 * ∑ k ∈ Finset.range (n_max + 1), (k : ℝ) * (c k) ^ 2) := by
          exact mul_le_mul_of_nonneg_left hdouble (by positivity)
    _ = (2 * C₃ * Real.sqrt (m * (n_max : ℝ)) / (N * m * Real.sqrt m)) *
          ∑ k ∈ Finset.range (n_max + 1), m * (k : ℝ) * (c k) ^ 2 := by
          have hpull : ∑ k ∈ Finset.range (n_max + 1), m * (k : ℝ) * (c k) ^ 2 =
              m * ∑ k ∈ Finset.range (n_max + 1), (k : ℝ) * (c k) ^ 2 := by
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun k _ => by ring
          rw [hpull]
          conv_rhs => rw [← mul_assoc, hcoef]
          ring

/-! ### 7. Hilbert-Schmidt Nuclearity Ratio, Pure-Point HSMI Triviality, and Sign Reversal -/

/-- Finite-rank Hilbert-Schmidt modular nuclearity ratio identity and energy-origin shift
invariance: for any nonempty finite spectrum `E : ι → ℝ`, inverse temperature `β ∈ ℝ`, and
Boltzmann weights `p i = exp(-β E i) / Z(β)` (`Z(b) = ∑ i ∈ s, exp(-b E i)`):
1. `0 < Z(β)` and the double-sum nuclearity ratio satisfies the exact identity
   `∑ i ∈ s, ∑ j ∈ s, (p i * p j)^(1/4) = Z(β / 4)² / √(Z(β))`,
2. Energy-origin shift invariance: shifting `E i ↦ E i - E₀` leaves `Z(β / 4)² / √(Z(β))`
   identically invariant for every `E₀ ∈ ℝ`,
3. Whenever `0 ≤ β`, `∀ i ∈ s, E₀ ≤ E i`, and `∃ i₀ ∈ s, E i₀ = E₀`, the shifted partition
   function satisfies `1 ≤ Z_shift(β) ≤ s.card`, `Z_shift(β / 4) ≤ s.card`, and consequently
   the nuclearity ratio is bounded above by `Z_shift(β / 4)²`. -/
theorem hilbert_schmidt_modular_nuclearity_ratio_bound {ι : Type*} (s : Finset ι)
    (hs : s.Nonempty) (β : ℝ) (E : ι → ℝ) :
    let Z : ℝ → ℝ := fun b => ∑ i ∈ s, Real.exp (-(b * E i))
    let p : ι → ℝ := fun i => Real.exp (-(β * E i)) / Z β
    (0 < Z β) ∧
    (∑ i ∈ s, ∑ j ∈ s, (p i * p j) ^ ((1 / 4 : ℝ)) =
      (Z (β / 4)) ^ 2 / Real.sqrt (Z β)) ∧
    (∀ E₀ : ℝ,
      let Zs : ℝ → ℝ := fun b => ∑ i ∈ s, Real.exp (-(b * (E i - E₀)))
      (Zs (β / 4)) ^ 2 / Real.sqrt (Zs β) = (Z (β / 4)) ^ 2 / Real.sqrt (Z β)) ∧
    (∀ E₀ : ℝ, 0 ≤ β → (∀ i ∈ s, E₀ ≤ E i) → (∃ i₀ ∈ s, E i₀ = E₀) →
      let Zs : ℝ → ℝ := fun b => ∑ i ∈ s, Real.exp (-(b * (E i - E₀)))
      1 ≤ Zs β ∧
      Zs β ≤ (s.card : ℝ) ∧
      Zs (β / 4) ≤ (s.card : ℝ) ∧
      (Z (β / 4)) ^ 2 / Real.sqrt (Z β) ≤ (Zs (β / 4)) ^ 2) := by
  intro Z p
  have hZpos : ∀ b : ℝ, 0 < Z b := fun b =>
    Finset.sum_pos (fun i _ => Real.exp_pos _) hs
  have hZβ : 0 < Z β := hZpos β
  have hdouble :
      ∑ i ∈ s, ∑ j ∈ s, (p i * p j) ^ ((1 / 4 : ℝ)) =
        (Z (β / 4)) ^ 2 / Real.sqrt (Z β) := by
    have hterm : ∀ i j : ι,
        (p i * p j) ^ ((1 / 4 : ℝ)) =
          (Real.exp (-((β / 4) * E i)) / (Z β) ^ ((1 / 4 : ℝ))) *
          (Real.exp (-((β / 4) * E j)) / (Z β) ^ ((1 / 4 : ℝ))) := by
      intro i j
      have hp_pos : ∀ k : ι, 0 ≤ p k := fun k => div_nonneg (Real.exp_pos _).le hZβ.le
      rw [Real.mul_rpow (hp_pos i) (hp_pos j)]
      have hfac : ∀ k : ι, (p k) ^ ((1 / 4 : ℝ)) =
          Real.exp (-((β / 4) * E k)) / (Z β) ^ ((1 / 4 : ℝ)) := by
        intro k
        dsimp only [p]
        rw [Real.div_rpow (Real.exp_pos _).le hZβ.le, ← Real.exp_mul]
        congr 2
        ring
      rw [hfac i, hfac j]
    simp_rw [hterm]
    have hfactor :
        ∑ i ∈ s, ∑ j ∈ s,
            (Real.exp (-((β / 4) * E i)) / (Z β) ^ ((1 / 4 : ℝ))) *
            (Real.exp (-((β / 4) * E j)) / (Z β) ^ ((1 / 4 : ℝ))) =
          (∑ i ∈ s, Real.exp (-((β / 4) * E i)) / (Z β) ^ ((1 / 4 : ℝ))) *
          (∑ j ∈ s, Real.exp (-((β / 4) * E j)) / (Z β) ^ ((1 / 4 : ℝ))) := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.mul_sum]
    rw [hfactor]
    have hsum_div :
        ∑ i ∈ s, Real.exp (-((β / 4) * E i)) / (Z β) ^ ((1 / 4 : ℝ)) =
          Z (β / 4) / (Z β) ^ ((1 / 4 : ℝ)) := by
      rw [← Finset.sum_div]
    rw [hsum_div, ← sq, div_pow]
    have hsq_rpow : ((Z β) ^ ((1 / 4 : ℝ))) ^ 2 = Real.sqrt (Z β) := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul hZβ.le, Real.sqrt_eq_rpow]
      norm_num
    rw [hsq_rpow]
  have hshift : ∀ E₀ : ℝ,
      let Zs : ℝ → ℝ := fun b => ∑ i ∈ s, Real.exp (-(b * (E i - E₀)))
      (Zs (β / 4)) ^ 2 / Real.sqrt (Zs β) = (Z (β / 4)) ^ 2 / Real.sqrt (Z β) := by
    intro E₀ Zs
    have hZs_eq : ∀ b : ℝ, Zs b = Real.exp (b * E₀) * Z b := by
      intro b
      dsimp only [Zs, Z]
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Real.exp_add]
      congr 1
      ring
    rw [hZs_eq (β / 4), hZs_eq β, mul_pow, Real.sqrt_mul (Real.exp_pos _).le]
    have hexp_sq : (Real.exp ((β / 4) * E₀)) ^ 2 = Real.exp (β * E₀ / 2) := by
      rw [sq, ← Real.exp_add]
      congr 1; ring
    have hexp_sqrt : Real.sqrt (Real.exp (β * E₀)) = Real.exp (β * E₀ / 2) := by
      have hsq : Real.exp (β * E₀) = (Real.exp (β * E₀ / 2)) ^ 2 := by
        rw [sq, ← Real.exp_add]
        congr 1; ring
      rw [hsq, Real.sqrt_sq (Real.exp_pos _).le]
    rw [hexp_sq, hexp_sqrt]
    have he_ne : Real.exp (β * E₀ / 2) ≠ 0 := (Real.exp_pos _).ne'
    have hrt_ne : Real.sqrt (Z β) ≠ 0 := (Real.sqrt_pos.mpr hZβ).ne'
    field_simp [he_ne, hrt_ne]
  refine ⟨hZβ, hdouble, hshift, ?_⟩
  intro E₀ hβ hmin ⟨i₀, hi₀, hEi₀⟩ Zs
  have hZs_ge1 : 1 ≤ Zs β := by
    have hterm : Real.exp (-(β * (E i₀ - E₀))) = 1 := by
      rw [hEi₀, sub_self, mul_zero, neg_zero, Real.exp_zero]
    have hle := Finset.single_le_sum (f := fun i => Real.exp (-(β * (E i - E₀))))
      (fun i _ => (Real.exp_pos _).le) hi₀
    linarith
  have hZs_le_card : ∀ b : ℝ, 0 ≤ b → Zs b ≤ (s.card : ℝ) := by
    intro b hb
    calc Zs b = ∑ i ∈ s, Real.exp (-(b * (E i - E₀))) := rfl
      _ ≤ ∑ _i ∈ s, (1 : ℝ) := by
          refine Finset.sum_le_sum fun i hi => ?_
          have hdiff : 0 ≤ E i - E₀ := sub_nonneg.mpr (hmin i hi)
          have hneg : -(b * (E i - E₀)) ≤ 0 := by nlinarith
          exact Real.exp_le_one_iff.mpr hneg
      _ = (s.card : ℝ) := by simp
  have hratio_le : (Z (β / 4)) ^ 2 / Real.sqrt (Z β) ≤ (Zs (β / 4)) ^ 2 := by
    rw [← hshift E₀]
    have hrt_ge1 : 1 ≤ Real.sqrt (Zs β) := by
      rw [← Real.sqrt_one]
      exact Real.sqrt_le_sqrt hZs_ge1
    exact div_le_self (sq_nonneg _) hrt_ge1
  exact ⟨hZs_ge1, hZs_le_card β hβ, hZs_le_card (β / 4) (by linarith), hratio_le⟩

/-- Algebraic Hilbert-space core of pure-point HSMI eigenvector triviality:
on any complex inner-product space `H` and unit vector `ξ` (`‖ξ‖ = 1`):
1. For any unitary operator `U : H ≃ₗᵢ[ℂ] H`, `‖U ξ - ξ‖² = 2 - 2 Re ⟨ξ, U ξ⟩`, so
   `Re ⟨ξ, U ξ⟩ = 1` forces `U ξ = ξ`,
2. For any function `f : ℝ → ℂ` continuous at `0` with `f 0 = 1` obeying the Borchers–Wiesbrock /
   Araki–Zsidó modular scaling identity `f s = f (exp(2π t) * s)` for all `s, t ∈ ℝ`, necessarily `f s = 1`
   identically for all `s ∈ ℝ`,
3. Combining (1) and (2): any one-parameter unitary family `U : ℝ → (H ≃ₗᵢ[ℂ] H)` whose matrix
   element `s ↦ ⟨ξ, U(s) ξ⟩` is continuous at `0` with `U(0) ξ = ξ` and satisfies the modular
   scaling identity `⟨ξ, U(s) ξ⟩ = ⟨ξ, U(exp(2π t) * s) ξ⟩` (as holds for every eigenvector `ξ`
   of the modular group `Δ^{it}`) necessarily fixes `ξ` identically: `U(s) ξ = ξ` for all `s ∈ ℝ`. -/
theorem pure_point_hsmi_eigenvector_triviality_core
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H]
    (ξ : H) (hξ : ‖ξ‖ = 1) :
    (∀ U : H ≃ₗᵢ[ℂ] H,
      ‖U ξ - ξ‖ ^ 2 = 2 - 2 * (inner ℂ ξ (U ξ)).re ∧
      ((inner ℂ ξ (U ξ)).re = 1 → U ξ = ξ)) ∧
    (∀ f : ℝ → ℂ, ContinuousAt f 0 → f 0 = 1 →
      (∀ s t : ℝ, f s = f (Real.exp (2 * Real.pi * t) * s)) →
      ∀ s : ℝ, f s = 1) ∧
    (∀ U : ℝ → (H ≃ₗᵢ[ℂ] H),
      ContinuousAt (fun s : ℝ => inner ℂ ξ (U s ξ)) 0 →
      U 0 ξ = ξ →
      (∀ s t : ℝ, inner ℂ ξ (U s ξ) = inner ℂ ξ (U (Real.exp (2 * Real.pi * t) * s) ξ)) →
      ∀ s : ℝ, U s ξ = ξ) := by
  have hunit : ∀ U : H ≃ₗᵢ[ℂ] H,
      ‖U ξ - ξ‖ ^ 2 = 2 - 2 * (inner ℂ ξ (U ξ)).re ∧
      ((inner ℂ ξ (U ξ)).re = 1 → U ξ = ξ) := by
    intro U
    have hnorm : ‖U ξ - ξ‖ ^ 2 = 2 - 2 * (inner ℂ ξ (U ξ)).re := by
      rw [norm_sub_rev, @norm_sub_sq ℂ H _ _ _ ξ (U ξ), U.norm_map, hξ]
      change (1 : ℝ) ^ 2 - 2 * (inner ℂ ξ (U ξ)).re + (1 : ℝ) ^ 2 =
        2 - 2 * (inner ℂ ξ (U ξ)).re
      ring
    refine ⟨hnorm, ?_⟩
    intro hre
    have hsq0 : ‖U ξ - ξ‖ ^ 2 = 0 := by rw [hnorm, hre]; ring
    have h0 : ‖U ξ - ξ‖ = 0 := sq_eq_zero_iff.mp hsq0
    exact sub_eq_zero.mp (norm_eq_zero.mp h0)
  have hscale_const : ∀ f : ℝ → ℂ, ContinuousAt f 0 → f 0 = 1 →
      (∀ s t : ℝ, f s = f (Real.exp (2 * Real.pi * t) * s)) →
      ∀ s : ℝ, f s = 1 := by
    intro f hcont hf0 hscale s
    have h2pi : 0 < 2 * Real.pi := by have := Real.pi_pos; positivity
    have hlin : Tendsto (fun t : ℝ => 2 * Real.pi * t) atBot atBot :=
      Filter.Tendsto.const_mul_atBot h2pi tendsto_id
    have hexp : Tendsto (fun t : ℝ => Real.exp (2 * Real.pi * t)) atBot (nhds 0) :=
      Real.tendsto_exp_atBot.comp hlin
    have hg : Tendsto (fun t : ℝ => Real.exp (2 * Real.pi * t) * s) atBot (nhds 0) := by
      simpa using hexp.mul_const s
    have hcomp : Tendsto (fun t : ℝ => f (Real.exp (2 * Real.pi * t) * s)) atBot (nhds (f 0)) :=
      hcont.tendsto.comp hg
    have hconst_eq : (fun t : ℝ => f (Real.exp (2 * Real.pi * t) * s)) = fun _ : ℝ => f s :=
      funext fun t => (hscale s t).symm
    rw [hconst_eq] at hcomp
    have heq : f s = f 0 := tendsto_nhds_unique tendsto_const_nhds hcomp
    rw [heq, hf0]
  refine ⟨hunit, hscale_const, ?_⟩
  intro U hcontU hU0 hscaleU s
  have hf0 : inner ℂ ξ (U 0 ξ) = 1 := by
    rw [hU0, inner_self_eq_norm_sq_to_K, hξ]
    norm_num
  have hfs : inner ℂ ξ (U s ξ) = 1 :=
    hscale_const (fun r => inner ℂ ξ (U r ξ)) hcontU hf0 hscaleU s
  exact (hunit (U s)).2 (by rw [hfs]; rfl)

/-- Core-partition `Θ(M_O²)` sign-reversal counterexample at `λ = 1, x = 0.01`:
1. For EVERY rank `M ≥ 2`, `u := M² / (M² - 1)` lies strictly in `(1, 4/3]`, and the
   per-adjoint-dof upper bound at `β = 1` satisfies
   `8 ln 2 + (9/2) ln(0.01 * e * u) + 0.3 √(32 u) < -7 < 0`,
2. By contrast, at `β = 0.001`, the Dirichlet cosine-cube lower bound satisfies
   `8 ln 2 - 0.001 * (9 π² / (8 * 0.01) + 36 * 0.01²) > 4 > 0`,
witnessing strict sign reversal of the core free-energy exponent and refuting any uniform
positive `Θ(M_O²)` lower bound on `ln Z_core(β)` across all `β > 0`. -/
theorem core_partition_theta_m2_sign_reversal_counterexample :
    (∀ M : ℕ, 2 ≤ M →
      let u : ℝ := (M : ℝ) ^ 2 / ((M : ℝ) ^ 2 - 1)
      1 < u ∧ u ≤ 4 / 3 ∧
      8 * Real.log 2 + (9 / 2 : ℝ) * Real.log ((1 / 100 : ℝ) * Real.exp 1 * u) +
        (3 / 10 : ℝ) * Real.sqrt (32 * u) < -7) ∧
    4 < 8 * Real.log 2 - (1 / 1000 : ℝ) *
      (9 * Real.pi ^ 2 / (8 * (1 / 100 : ℝ)) + 36 * (1 / 100 : ℝ) ^ 2) := by
  have hlog2_lt : Real.log 2 < (6932 / 10000 : ℝ) := by
    have := Real.log_two_lt_d9
    linarith
  have hlog2_gt : (6931 / 10000 : ℝ) < Real.log 2 := by
    have := Real.log_two_gt_d9
    linarith
  have hexp1_lt : Real.exp 1 < (272 / 100 : ℝ) := by
    have := Real.exp_one_lt_d9
    linarith
  have hlog75_gt : (17 / 4 : ℝ) < Real.log 75 := by
    rw [Real.lt_log_iff_exp_lt (by norm_num : (0 : ℝ) < 75)]
    have hpow4 : (Real.exp (17 / 4 : ℝ)) ^ 4 < (75 : ℝ) ^ 4 := by
      have he17 : (Real.exp (17 / 4 : ℝ)) ^ 4 = (Real.exp 1) ^ 17 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        congr 1; norm_num
      rw [he17]
      have h1 : (Real.exp 1) ^ 17 < (272 / 100 : ℝ) ^ 17 :=
        pow_lt_pow_left₀ hexp1_lt (Real.exp_pos 1).le (by norm_num)
      have h2 : (272 / 100 : ℝ) ^ 17 < (75 : ℝ) ^ 4 := by norm_num
      linarith
    by_contra hge
    push Not at hge
    have hpow_ge : (75 : ℝ) ^ 4 ≤ (Real.exp (17 / 4 : ℝ)) ^ 4 :=
      pow_le_pow_left₀ (by norm_num) hge 4
    linarith
  refine ⟨?_, ?_⟩
  · intro M hM u
    have hM2 : (2 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hM
    have hMsq : (4 : ℝ) ≤ (M : ℝ) ^ 2 := by nlinarith
    have hden : 0 < (M : ℝ) ^ 2 - 1 := by linarith
    have hu_gt1 : 1 < u := by
      dsimp only [u]
      exact (one_lt_div hden).mpr (by linarith)
    have hu_le : u ≤ 4 / 3 := by
      dsimp only [u]
      rw [div_le_div_iff₀ hden (by norm_num)]
      linarith
    have hu_pos : 0 < u := by linarith
    have hlog_ub : Real.log ((1 / 100 : ℝ) * Real.exp 1 * u) ≤ 1 - Real.log 75 := by
      have harg_le : (1 / 100 : ℝ) * Real.exp 1 * u ≤ Real.exp 1 / 75 := by
        have hpos_coef : 0 < (1 / 100 : ℝ) * Real.exp 1 := by positivity
        have h1 : (1 / 100 : ℝ) * Real.exp 1 * u ≤ (1 / 100 : ℝ) * Real.exp 1 * (4 / 3) :=
          mul_le_mul_of_nonneg_left hu_le hpos_coef.le
        have h2 : (1 / 100 : ℝ) * Real.exp 1 * (4 / 3) = Real.exp 1 / 75 := by ring
        linarith
      have hmono : Real.log ((1 / 100 : ℝ) * Real.exp 1 * u) ≤ Real.log (Real.exp 1 / 75) :=
        Real.log_le_log (by positivity) harg_le
      rw [Real.log_div (Real.exp_pos 1).ne' (by norm_num), Real.log_exp] at hmono
      exact hmono
    have hsqrt_ub : Real.sqrt (32 * u) < (654 / 100 : ℝ) := by
      have h32u : 32 * u ≤ 128 / 3 := by linarith
      have hlt_sq : 32 * u < (654 / 100 : ℝ) ^ 2 := by
        have : (128 / 3 : ℝ) < (654 / 100 : ℝ) ^ 2 := by norm_num
        linarith
      rw [← Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 654 / 100)]
      exact Real.sqrt_lt_sqrt (by positivity) hlt_sq
    refine ⟨hu_gt1, hu_le, ?_⟩
    linarith
  · have hpi_lt : Real.pi < (315 / 100 : ℝ) := by
      have := Real.pi_lt_d4
      linarith
    have hpi_sq : Real.pi ^ 2 < (99225 / 10000 : ℝ) := by
      have hsq : Real.pi ^ 2 < (315 / 100 : ℝ) ^ 2 :=
        pow_lt_pow_left₀ hpi_lt Real.pi_pos.le (by norm_num)
      linarith [show (315 / 100 : ℝ) ^ 2 = 99225 / 10000 by norm_num]
    have hconst : (1 / 1000 : ℝ) *
        (9 * Real.pi ^ 2 / (8 * (1 / 100 : ℝ)) + 36 * (1 / 100 : ℝ) ^ 2) < (112 / 100 : ℝ) := by
      have hrew : (1 / 1000 : ℝ) *
          (9 * Real.pi ^ 2 / (8 * (1 / 100 : ℝ)) + 36 * (1 / 100 : ℝ) ^ 2) =
          (9 / 80 : ℝ) * Real.pi ^ 2 + (36 / 10000000 : ℝ) := by ring
      rw [hrew]
      linarith
    linarith

end OSTQD_P11.BFSSNuclearityResonance
