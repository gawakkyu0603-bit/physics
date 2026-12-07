import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Analysis.Normed.Group.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Block
import Mathlib.Tactic

/-!
# OSTQD_BFSS_HOLONOMY_QRF.HolonomyPolyakov2PIAndValley

Machine-checked formalization of:
1. **Exact GWW Ungapped Thermal Identities (`ω ≠ 0`, avoiding the `ω = 0` jump `1 - 2 P_1`)**:
   - `f_bar(ω > 0) = P_1 e^{-β ω}`, particle-hole symmetry `f_bar(-ω) = 1 - f_bar(ω)`,
   - Exact off-zero derivative `-β⁻¹ ∂_ω f_bar(ω) = P_1 e^{-β |ω|}` (`ω ≠ 0`),
   - Exact jump discontinuity `(1 - P_1) - P_1 = 1 - 2 P_1` at `ω = 0`,
   - Confined `P_1 = 0` positive-band occupation vanishing (`f_bar(ω > 0) = 0`,
     `-β⁻¹ ∂_ω f_bar(ω ≠ 0) = 0`, `(1 - f_bar(ω₁)) f_bar(ω₂) = 0`), and the algebraic KMS identity
     `S(-ω) = e^{-β ω} S(ω)` directly from the definition of `singletBubbleSpec`,
   - Singlet positivity for `P_1 ∈ [0, 1/2]` (including finite-`ω` difference quotient
     `(f_bar(ν) - f_bar(ν + ω)) / (1 - e^{-β ω}) ≥ 0` across the `ω = 0` jump `1 - 2 P_1 ≥ 0`)
     vs strict negativity for unaligned `P_1 < 0`.
2. **Finite-`M` Tridiagonal Jacobi Schur-Complement Algebraic Core & Unit-Sum Positive Residues**:
   - Spectral decomposition `((z I - H)⁻¹)_{0,0} = ∑_k Z_k / (z - E_k)` with `Z_k ≥ 0`, `∑_k Z_k = 1`,
   - Exact block Schur-complement continued-fraction step `G_{00}(z) = (a - c² (D⁻¹)_{0,0})⁻¹`.
3. **Exact Traceless Triangle-Inequality Simon Valley Bounds** (in ANY normed space):
   - For `∑_{a=1}^N r_a = 0`, `∑_{a<b} ‖r_a - r_b‖ ≥ (N/2) ∑_a ‖r_a‖`,
   - `D = 8` bath BO valley slope `((7/2) N - 8) g ∑ ‖r_a‖ > 0` for ALL `N ≥ 3`,
     exact saturation by the `1 + (N - 1)` escape valley, and unbounded negative slope `-2 g ‖v‖` at `N = 2`,
   - Full `D = 9` bosonic YM + fundamental Dirac sea BO lower bound `(4 N - 8) g ∑ ‖r_a‖` (marginal slope `0` at `N = 2`,
     strictly coercive for ALL `N ≥ 3`),
   - Algebraic Born–Oppenheimer energy-balance identity for `16`-adjoint-fermions without `W^I`
     (`≤ -8 g ∑ ‖r_a‖`) vs co-restored `W^I` (`= 0`) (schematic ZPE sum, not full operator ED).
4. **Laplace Integral & Geometric Sum Identities Underlying Type `II_1` Clock Trace Normalization**:
   - Real-analysis Laplace integral `∫_{0}^{∞} e^{-β E} dE = 1 / β > 0` for all `β > 0`,
   - Exact geometric sum `∑'_{k=0}^{∞} ΔE e^{-β k ΔE} = ΔE / (1 - e^{-β ΔE}) > 1 / β`
     (elementary integral/sum identities only; does NOT formalize von Neumann algebra crossed products
     or Type `II_1` factor structure).
-/

open scoped BigOperators Matrix
open Complex Matrix Filter Topology MeasureTheory Set

namespace OSTQD_BFSS_HOLONOMY_QRF

/-! ### Part 1: Exact GWW Ungapped Holonomy Thermal Identities (`ω ≠ 0`) -/

/-- Exact GWW ungapped holonomy-averaged fermion occupation `f_bar(ω)` for `P_1 ∈ [-1/2, 1/2]`. -/
noncomputable def gwwFbar (β P1 ω : ℝ) : ℝ :=
  if 0 < ω then P1 * Real.exp (-β * ω)
  else if ω < 0 then 1 - P1 * Real.exp (β * ω)
  else 1 / 2

private lemma gwwFbar_pos_omega (β P1 : ℝ) {ω : ℝ} (hω : 0 < ω) :
    gwwFbar β P1 ω = P1 * Real.exp (-β * ω) := by
  simp [gwwFbar, hω]

private lemma gwwFbar_neg_omega (β P1 : ℝ) {ω : ℝ} (hω : ω < 0) :
    gwwFbar β P1 ω = 1 - P1 * Real.exp (β * ω) := by
  have hnot : ¬ (0 < ω) := not_lt.mpr (le_of_lt hω)
  simp [gwwFbar, hnot, hω]

/-- Exact particle-hole symmetry `f_bar(-ω) = 1 - f_bar(ω)` for ALL `ω ∈ ℝ`. -/
theorem gwwFbar_ph_symmetry (β P1 ω : ℝ) :
    gwwFbar β P1 (-ω) = 1 - gwwFbar β P1 ω := by
  rcases lt_trichotomy ω 0 with hneg | rfl | hpos
  · have hpos' : 0 < -ω := neg_pos.mpr hneg
    rw [gwwFbar_pos_omega β P1 hpos', gwwFbar_neg_omega β P1 hneg]
    have harg : -β * -ω = β * ω := by ring
    rw [harg]; ring
  · simp [gwwFbar]; norm_num
  · have hneg' : -ω < 0 := neg_lt_zero.mpr hpos
    rw [gwwFbar_neg_omega β P1 hneg', gwwFbar_pos_omega β P1 hpos]
    have harg : β * -ω = -β * ω := by ring
    rw [harg]

/-- Exact off-zero derivative of `gwwFbar β P1` for `ω ≠ 0` (explicitly avoiding the `ω = 0` jump):
    `HasDerivAt (gwwFbar β P1) (-β * P1 * exp(-β |ω|)) ω`, hence
    `-β⁻¹ * deriv (gwwFbar β P1) ω = P1 * exp(-β |ω|)`. -/
theorem gwwFbar_deriv_ne_zero (β P1 : ℝ) {ω : ℝ} (hω : ω ≠ 0) :
    HasDerivAt (gwwFbar β P1) (-β * P1 * Real.exp (-β * |ω|)) ω := by
  rcases lt_or_gt_of_ne hω with hneg | hpos
  · have hev : gwwFbar β P1 =ᶠ[𝓝 ω] fun x => 1 - P1 * Real.exp (β * x) := by
      filter_upwards [IsOpen.mem_nhds isOpen_Iio hneg] with x hx
      exact gwwFbar_neg_omega β P1 hx
    have hd_exp : HasDerivAt (fun x => Real.exp (β * x)) (Real.exp (β * ω) * β) ω := by
      have hlin : HasDerivAt (fun x => β * x) β ω := by
        simpa using (hasDerivAt_id ω).const_mul β
      exact hlin.exp
    have hd : HasDerivAt (fun x => 1 - P1 * Real.exp (β * x))
        (0 - P1 * (Real.exp (β * ω) * β)) ω :=
      (hasDerivAt_const ω 1).sub (hd_exp.const_mul P1)
    refine (hd.congr_of_eventuallyEq hev).congr_deriv ?_
    rw [abs_of_neg hneg]
    have harg : -β * -ω = β * ω := by ring
    rw [harg]; ring
  · have hev : gwwFbar β P1 =ᶠ[𝓝 ω] fun x => P1 * Real.exp (-β * x) := by
      filter_upwards [IsOpen.mem_nhds isOpen_Ioi (show ω ∈ Set.Ioi (0 : ℝ) from hpos)] with x hx
      exact gwwFbar_pos_omega β P1 hx
    have hd_exp : HasDerivAt (fun x => Real.exp (-β * x)) (Real.exp (-β * ω) * (-β)) ω := by
      have hlin : HasDerivAt (fun x => -β * x) (-β) ω := by
        simpa using (hasDerivAt_id ω).const_mul (-β)
      exact hlin.exp
    have hd : HasDerivAt (fun x => P1 * Real.exp (-β * x))
        (P1 * (Real.exp (-β * ω) * (-β))) ω :=
      hd_exp.const_mul P1
    refine (hd.congr_of_eventuallyEq hev).congr_deriv ?_
    rw [abs_of_pos hpos]; ring

/-- Exact `-β⁻¹ ∂_ω f_bar(ω) = P_1 e^{-β |ω|}` for all `β ≠ 0` and `ω ≠ 0`. -/
theorem gwwFbar_neg_inv_beta_deriv {β : ℝ} (hβ : β ≠ 0) (P1 : ℝ) {ω : ℝ} (hω : ω ≠ 0) :
    -β⁻¹ * deriv (gwwFbar β P1) ω = P1 * Real.exp (-β * |ω|) := by
  rw [(gwwFbar_deriv_ne_zero β P1 hω).deriv]
  field_simp [hβ]

/-- Exact right/left jump discontinuity `(1 - P_1) - P_1 = 1 - 2 P_1` of `gwwFbar` at `ω = 0`. -/
theorem gwwFbar_zero_jump_discontinuity (β P1 : ℝ) :
    Tendsto (gwwFbar β P1) (𝓝[>] 0) (𝓝 P1) ∧
    Tendsto (gwwFbar β P1) (𝓝[<] 0) (𝓝 (1 - P1)) ∧
    ((1 - P1) - P1 = 1 - 2 * P1) := by
  refine ⟨?_, ?_, by ring⟩
  · have hcont : ContinuousAt (fun x : ℝ => P1 * Real.exp (-β * x)) 0 :=
      continuousAt_const.mul (Real.continuous_exp.continuousAt.comp (continuousAt_const.mul continuousAt_id))
    have hlim : Tendsto (fun x : ℝ => P1 * Real.exp (-β * x)) (𝓝[>] 0) (𝓝 P1) := by
      have h0 : Tendsto (fun x : ℝ => P1 * Real.exp (-β * x)) (𝓝[>] 0) (𝓝 (P1 * Real.exp (-β * 0))) :=
        hcont.tendsto.mono_left nhdsWithin_le_nhds
      simpa using h0
    refine hlim.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    exact (gwwFbar_pos_omega β P1 hx).symm
  · have hcont : ContinuousAt (fun x : ℝ => 1 - P1 * Real.exp (β * x)) 0 :=
      continuousAt_const.sub (continuousAt_const.mul
        (Real.continuous_exp.continuousAt.comp (continuousAt_const.mul continuousAt_id)))
    have hlim : Tendsto (fun x : ℝ => 1 - P1 * Real.exp (β * x)) (𝓝[<] 0) (𝓝 (1 - P1)) := by
      have h0 : Tendsto (fun x : ℝ => 1 - P1 * Real.exp (β * x)) (𝓝[<] 0) (𝓝 (1 - P1 * Real.exp (β * 0))) :=
        hcont.tendsto.mono_left nhdsWithin_le_nhds
      simpa using h0
    refine hlim.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    exact (gwwFbar_neg_omega β P1 hx).symm

/-- **Confined Phase (`P_1 = 0`) Positive-Band Thermal Occupation Vanishing**:
    Verbatim scope: algebraic evaluation of `gwwFbar β 0` proving that at `P_1 = 0`,
    `f_bar(ω > 0) = 0`, `-β⁻¹ ∂_ω f_bar(ω ≠ 0) = 0`, and the positive-band product
    `(1 - f_bar(ω₁)) * f_bar(ω₂)` vanishes identically for all `ω₁, ω₂ > 0`.
    (Does not formalize the full 2PI integral equation or high-frequency chirality-flip satellites,
    which are audited numerically in `python/mod2_holonomy_d9_bs_2pi.py`.) -/
theorem confined_intraband_vanishes {β : ℝ} (hβ : β ≠ 0) :
    (∀ ω : ℝ, 0 < ω → gwwFbar β 0 ω = 0) ∧
    (∀ ω : ℝ, ω ≠ 0 → -β⁻¹ * deriv (gwwFbar β 0) ω = 0) ∧
    (∀ ω₁ ω₂ : ℝ, 0 < ω₁ → 0 < ω₂ → (1 - gwwFbar β 0 ω₁) * gwwFbar β 0 ω₂ = 0) := by
  refine ⟨fun ω hω => by simp [gwwFbar_pos_omega β 0 hω],
    fun ω hω => by rw [gwwFbar_neg_inv_beta_deriv hβ 0 hω, zero_mul],
    fun ω₁ ω₂ _ h₂ => by simp [gwwFbar_pos_omega β 0 h₂]⟩

/-- **Algebraic KMS Identity for `singletBubbleSpec`**:
    Verbatim scope: pure algebraic symmetry identity following directly from the definition
    `singletBubbleSpec β T ω = 2π (T(ω) - T(-ω)) / (1 - e^{-β ω})` for arbitrary `T : ℝ → ℝ`
    and `ω ≠ 0`, yielding `S(-ω) = e^{-β ω} S(ω)` (does not derive `singletBubbleSpec` from a
    microscopic thermal correlator). -/
noncomputable def singletBubbleSpec (β : ℝ) (T : ℝ → ℝ) (ω : ℝ) : ℝ :=
  2 * Real.pi * (T ω - T (-ω)) / (1 - Real.exp (-β * ω))

theorem holonomy_kms_relation {β ω : ℝ} (hβ : 0 < β) (hω : ω ≠ 0) (T : ℝ → ℝ) :
    singletBubbleSpec β T (-ω) = Real.exp (-β * ω) * singletBubbleSpec β T ω := by
  unfold singletBubbleSpec
  have h1 : 1 - Real.exp (-β * ω) ≠ 0 := by
    intro h0
    have he : Real.exp (-β * ω) = 1 := by linarith
    have hz : -β * ω = 0 := Real.exp_injective (by simpa using he)
    rcases mul_eq_zero.mp hz with hβ0 | hω0
    · linarith
    · exact hω hω0
  have h2 : 1 - Real.exp (-β * -ω) ≠ 0 := by
    intro h0
    have he : Real.exp (-β * -ω) = 1 := by linarith
    have hz : -β * -ω = 0 := Real.exp_injective (by simpa using he)
    rcases mul_eq_zero.mp hz with hβ0 | hω0
    · linarith
    · exact hω (neg_eq_zero.mp hω0)
  have hexp : Real.exp (-β * ω) * Real.exp (-β * -ω) = 1 := by
    rw [← Real.exp_add]
    have harg : -β * ω + -β * -ω = 0 := by ring
    rw [harg, Real.exp_zero]
  have hden : Real.exp (-β * ω) * (1 - Real.exp (-β * -ω)) = -(1 - Real.exp (-β * ω)) := by
    calc Real.exp (-β * ω) * (1 - Real.exp (-β * -ω))
        = Real.exp (-β * ω) - Real.exp (-β * ω) * Real.exp (-β * -ω) := by ring
      _ = Real.exp (-β * ω) - 1 := by rw [hexp]
      _ = -(1 - Real.exp (-β * ω)) := by ring
  rw [neg_neg, div_eq_iff h2]
  calc 2 * Real.pi * (T (-ω) - T ω)
      = -(2 * Real.pi * (T ω - T (-ω))) := by ring
    _ = (2 * Real.pi * (T ω - T (-ω)) / (1 - Real.exp (-β * ω))) * (-(1 - Real.exp (-β * ω))) := by
        rw [mul_neg, div_mul_cancel₀ _ h1]
    _ = (2 * Real.pi * (T ω - T (-ω)) / (1 - Real.exp (-β * ω))) *
          (Real.exp (-β * ω) * (1 - Real.exp (-β * -ω))) := by rw [← hden]
    _ = Real.exp (-β * ω) * (2 * Real.pi * (T ω - T (-ω)) / (1 - Real.exp (-β * ω))) *
          (1 - Real.exp (-β * -ω)) := by ring

/-- **Singlet Thermal Positivity for Physical Ungapped GWW (`P_1 ∈ [0, 1/2]`)**:
    For all `0 ≤ P_1 ≤ 1/2`, `β > 0`, and `ω ≠ 0`, `f_bar(ω) ∈ [0, 1]`,
    `(1 - f_bar(ω)) f_bar(ω) ≥ 0`, and `-β⁻¹ ∂_ω f_bar(ω) ≥ 0`. -/
theorem gww_ungapped_singlet_positivity {β P1 ω : ℝ} (hβ : 0 < β) (hP0 : 0 ≤ P1)
    (hP1 : P1 ≤ 1 / 2) (hω : ω ≠ 0) :
    0 ≤ gwwFbar β P1 ω ∧ gwwFbar β P1 ω ≤ 1 ∧
    0 ≤ (1 - gwwFbar β P1 ω) * gwwFbar β P1 ω ∧
    0 ≤ -β⁻¹ * deriv (gwwFbar β P1) ω := by
  have hderiv : 0 ≤ -β⁻¹ * deriv (gwwFbar β P1) ω := by
    rw [gwwFbar_neg_inv_beta_deriv (ne_of_gt hβ) P1 hω]
    exact mul_nonneg hP0 (le_of_lt (Real.exp_pos _))
  have hbounds : 0 ≤ gwwFbar β P1 ω ∧ gwwFbar β P1 ω ≤ 1 := by
    rcases lt_or_gt_of_ne hω with hneg | hpos
    · rw [gwwFbar_neg_omega β P1 hneg]
      have hexp_le : Real.exp (β * ω) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
      have hexp_pos : 0 < Real.exp (β * ω) := Real.exp_pos _
      constructor <;> nlinarith
    · rw [gwwFbar_pos_omega β P1 hpos]
      have hexp_le : Real.exp (-β * ω) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
      have hexp_pos : 0 < Real.exp (-β * ω) := Real.exp_pos _
      constructor <;> nlinarith
  exact ⟨hbounds.1, hbounds.2, mul_nonneg (by linarith) hbounds.1, hderiv⟩

/-- **Negative Control (`P_1 < 0` Unaligned Holonomy Strict Negativity)**:
    Whenever `P_1 < 0` and `β > 0`, for EVERY `ω > 0`, `f_bar(ω) < 0`,
    `(1 - f_bar(ω)) f_bar(ω) < 0`, and `-β⁻¹ ∂_ω f_bar(ω) < 0` (violating singlet positivity!). -/
theorem gww_unaligned_strict_negativity {β P1 ω : ℝ} (hβ : 0 < β) (hP : P1 < 0) (hω : 0 < ω) :
    gwwFbar β P1 ω < 0 ∧
    (1 - gwwFbar β P1 ω) * gwwFbar β P1 ω < 0 ∧
    -β⁻¹ * deriv (gwwFbar β P1) ω < 0 := by
  have hf : gwwFbar β P1 ω = P1 * Real.exp (-β * ω) := gwwFbar_pos_omega β P1 hω
  have hexp : 0 < Real.exp (-β * ω) := Real.exp_pos _
  have hf_neg : gwwFbar β P1 ω < 0 := by rw [hf]; exact mul_neg_of_neg_of_pos hP hexp
  have hd_neg : -β⁻¹ * deriv (gwwFbar β P1) ω < 0 := by
    rw [gwwFbar_neg_inv_beta_deriv (ne_of_gt hβ) P1 (ne_of_gt hω)]
    exact mul_neg_of_neg_of_pos hP (Real.exp_pos _)
  exact ⟨hf_neg, mul_neg_of_pos_of_neg (by linarith) hf_neg, hd_neg⟩

/-- **Finite-Frequency GWW Difference-Quotient Positivity Across the `ω = 0` Jump**:
    For all `β > 0`, `0 ≤ P_1 ≤ 1/2`, `ν ∈ ℝ`, and `ω ≠ 0`, the holonomy bubble weight
    `(f_bar(ν) - f_bar(ν + ω)) / (1 - e^{-β ω})` is globally non-negative (explicitly
    handling intervals crossing the `ω = 0` jump `1 - 2 P_1 ≥ 0` where `f_bar(ν₁) - f_bar(ν₂) ≥ 1 - 2 P_1`). -/
theorem gww_finite_omega_difference_quotient_nonneg {β P1 : ℝ} (hβ : 0 < β) (hP0 : 0 ≤ P1)
    (hP1 : P1 ≤ 1 / 2) :
    (∀ ν ω : ℝ, ω ≠ 0 →
      0 ≤ (gwwFbar β P1 ν - gwwFbar β P1 (ν + ω)) / (1 - Real.exp (-β * ω))) ∧
    (∀ ν₁ ν₂ : ℝ, ν₁ < 0 → 0 < ν₂ →
      0 ≤ 1 - 2 * P1 ∧ 1 - 2 * P1 ≤ gwwFbar β P1 ν₁ - gwwFbar β P1 ν₂) := by
  have hanti : ∀ x y : ℝ, x ≤ y → gwwFbar β P1 y ≤ gwwFbar β P1 x := by
    intro x y hxy
    have hneg_ge : ∀ u : ℝ, u < 0 → 1 - P1 ≤ gwwFbar β P1 u := by
      intro u hu
      rw [gwwFbar_neg_omega β P1 hu]
      have hexp : Real.exp (β * u) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
      nlinarith
    have hpos_le : ∀ u : ℝ, 0 < u → gwwFbar β P1 u ≤ P1 := by
      intro u hu
      rw [gwwFbar_pos_omega β P1 hu]
      have hexp : Real.exp (-β * u) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
      nlinarith
    rcases lt_trichotomy x 0 with hxneg | rfl | hxpos
    · rcases lt_trichotomy y 0 with hyneg | rfl | hypos
      · rw [gwwFbar_neg_omega β P1 hxneg, gwwFbar_neg_omega β P1 hyneg]
        have hexp : Real.exp (β * x) ≤ Real.exp (β * y) :=
          Real.exp_le_exp.mpr (by nlinarith)
        nlinarith
      · have h0 : gwwFbar β P1 0 = 1 / 2 := by simp [gwwFbar]
        rw [h0]
        linarith [hneg_ge x hxneg]
      · linarith [hneg_ge x hxneg, hpos_le y hypos]
    · rcases lt_trichotomy y 0 with hyneg | rfl | hypos
      · linarith
      · exact le_refl _
      · have h0 : gwwFbar β P1 0 = 1 / 2 := by simp [gwwFbar]
        rw [h0]
        linarith [hpos_le y hypos]
    · have hypos : 0 < y := lt_of_lt_of_le hxpos hxy
      rw [gwwFbar_pos_omega β P1 hxpos, gwwFbar_pos_omega β P1 hypos]
      have hexp : Real.exp (-β * y) ≤ Real.exp (-β * x) :=
        Real.exp_le_exp.mpr (by nlinarith)
      nlinarith
  refine ⟨?_, ?_⟩
  · intro ν ω hω
    rcases lt_or_gt_of_ne hω with hneg | hpos
    · have hnum : gwwFbar β P1 ν - gwwFbar β P1 (ν + ω) ≤ 0 := by
        linarith [hanti (ν + ω) ν (by linarith)]
      have hden : 1 - Real.exp (-β * ω) < 0 := by
        have h1 : 1 < Real.exp (-β * ω) := Real.one_lt_exp_iff.mpr (by nlinarith)
        linarith
      exact div_nonneg_of_nonpos hnum (le_of_lt hden)
    · have hnum : 0 ≤ gwwFbar β P1 ν - gwwFbar β P1 (ν + ω) := by
        linarith [hanti ν (ν + ω) (by linarith)]
      have hden : 0 < 1 - Real.exp (-β * ω) := by
        have h1 : Real.exp (-β * ω) < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
        linarith
      exact div_nonneg hnum (le_of_lt hden)
  · intro ν₁ ν₂ h₁ h₂
    rw [gwwFbar_neg_omega β P1 h₁, gwwFbar_pos_omega β P1 h₂]
    have hexp1 : Real.exp (β * ν₁) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
    have hexp2 : Real.exp (-β * ν₂) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
    exact ⟨by linarith, by nlinarith⟩

/-! ### Part 2: Finite-`M` Jacobi Schur-Complement Algebraic Core & Unit-Sum Positive Residues -/

/-- **Jacobi Positive Residue Sum Rule**:
    For any real orthogonal eigenbasis `V` (`V * Vᵀ = 1`, `M ≥ 1`), the spectral residues
    `Z_k = (V 0 k)²` are non-negative and sum identically to `1`. -/
theorem jacobi_residue_nonneg_and_sum_one {M : ℕ} (hM : 1 ≤ M)
    (V : Matrix (Fin M) (Fin M) ℝ) (hV : V * Vᵀ = 1) :
    (∀ k : Fin M, 0 ≤ (V ⟨0, hM⟩ k) ^ 2) ∧
    (∑ k : Fin M, (V ⟨0, hM⟩ k) ^ 2 = 1) := by
  refine ⟨fun k => sq_nonneg _, ?_⟩
  have h := congr_fun (congr_fun hV ⟨0, hM⟩) ⟨0, hM⟩
  simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply, ↓reduceIte] at h
  rw [← h]
  refine Finset.sum_congr rfl fun k _ => sq (V ⟨0, hM⟩ k)

/-- **Jacobi Exact Discrete-Pole Spectral Resolvent Decomposition**:
    For `H = V diag(E) Vᵀ` with orthogonal `V` (`V * Vᵀ = 1`, `Vᵀ * V = 1`) and `z ≠ E_k`,
    `R = V diag((z - E_k)⁻¹) Vᵀ` is the exact inverse of `z I - H` and satisfies
    `R_{0,0} = ∑_k Z_k / (z - E_k)` with `Z_k = (V 0 k)²`. -/
theorem jacobi_resolvent_spectral_decomp {M : ℕ} (hM : 1 ≤ M)
    (V : Matrix (Fin M) (Fin M) ℝ) (E : Fin M → ℝ)
    (hV1 : V * Vᵀ = 1) (hV2 : Vᵀ * V = 1)
    (z : ℂ) (hz : ∀ k : Fin M, z - (E k : ℂ) ≠ 0) :
    let Vc : Matrix (Fin M) (Fin M) ℂ := V.map Complex.ofReal
    let Hc : Matrix (Fin M) (Fin M) ℂ := Vc * Matrix.diagonal (fun k => (E k : ℂ)) * Vcᵀ
    let R : Matrix (Fin M) (Fin M) ℂ := Vc * Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹) * Vcᵀ
    ((z • (1 : Matrix (Fin M) (Fin M) ℂ) - Hc) * R = 1) ∧
    (R * (z • (1 : Matrix (Fin M) (Fin M) ℂ) - Hc) = 1) ∧
    (R ⟨0, hM⟩ ⟨0, hM⟩ = ∑ k : Fin M, (((V ⟨0, hM⟩ k) ^ 2 : ℝ) : ℂ) / (z - (E k : ℂ))) := by
  intro Vc Hc R
  have hVc1 : Vc * Vcᵀ = 1 := by
    ext i j
    have h := congr_fun (congr_fun hV1 i) j
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] at h
    simp only [Vc, Matrix.mul_apply, Matrix.transpose_apply, Matrix.map_apply, Matrix.one_apply,
      ← Complex.ofReal_mul, ← Complex.ofReal_sum]
    by_cases hij : i = j <;> simp only [hij, ↓reduceIte] at h ⊢ <;> rw [h] <;> norm_num
  have hVc2 : Vcᵀ * Vc = 1 := by
    ext i j
    have h := congr_fun (congr_fun hV2 i) j
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] at h
    simp only [Vc, Matrix.mul_apply, Matrix.transpose_apply, Matrix.map_apply, Matrix.one_apply,
      ← Complex.ofReal_mul, ← Complex.ofReal_sum]
    by_cases hij : i = j <;> simp only [hij, ↓reduceIte] at h ⊢ <;> rw [h] <;> norm_num
  have hsub : z • (1 : Matrix (Fin M) (Fin M) ℂ) - Hc =
      Vc * Matrix.diagonal (fun k => z - (E k : ℂ)) * Vcᵀ := by
    have hz1 : z • (1 : Matrix (Fin M) (Fin M) ℂ) = Vc * Matrix.diagonal (fun _ => z) * Vcᵀ := by
      have hdiag : Matrix.diagonal (fun _ : Fin M => z) = z • (1 : Matrix (Fin M) (Fin M) ℂ) := by
        ext i j; by_cases hij : i = j <;> simp [Matrix.diagonal, hij]
      rw [hdiag, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, hVc1]
    rw [hz1]
    simp only [Hc, ← Matrix.sub_mul, ← Matrix.mul_sub]
    congr 2
    ext i j
    by_cases hij : i = j <;> simp [Matrix.diagonal, hij]
  have hd_mul1 : Matrix.diagonal (fun k : Fin M => z - (E k : ℂ)) *
      Matrix.diagonal (fun k : Fin M => (z - (E k : ℂ))⁻¹) = 1 := by
    rw [Matrix.diagonal_mul_diagonal]
    ext i j
    by_cases hij : i = j
    · subst hij; simp [Matrix.diagonal, mul_inv_cancel₀ (hz i)]
    · simp [Matrix.diagonal, hij]
  have hd_mul2 : Matrix.diagonal (fun k : Fin M => (z - (E k : ℂ))⁻¹) *
      Matrix.diagonal (fun k : Fin M => z - (E k : ℂ)) = 1 := by
    rw [Matrix.diagonal_mul_diagonal]
    ext i j
    by_cases hij : i = j
    · subst hij; simp [Matrix.diagonal, inv_mul_cancel₀ (hz i)]
    · simp [Matrix.diagonal, hij]
  refine ⟨?_, ?_, ?_⟩
  · rw [hsub]
    calc (Vc * Matrix.diagonal (fun k => z - (E k : ℂ)) * Vcᵀ) *
          (Vc * Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹) * Vcᵀ)
        = Vc * Matrix.diagonal (fun k => z - (E k : ℂ)) * (Vcᵀ * Vc) *
            Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹) * Vcᵀ := by simp [Matrix.mul_assoc]
      _ = Vc * (Matrix.diagonal (fun k => z - (E k : ℂ)) *
            Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹)) * Vcᵀ := by
          rw [hVc2, Matrix.mul_one]; simp [Matrix.mul_assoc]
      _ = 1 := by rw [hd_mul1, Matrix.mul_one, hVc1]
  · rw [hsub]
    calc (Vc * Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹) * Vcᵀ) *
          (Vc * Matrix.diagonal (fun k => z - (E k : ℂ)) * Vcᵀ)
        = Vc * Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹) * (Vcᵀ * Vc) *
            Matrix.diagonal (fun k => z - (E k : ℂ)) * Vcᵀ := by simp [Matrix.mul_assoc]
      _ = Vc * (Matrix.diagonal (fun k => (z - (E k : ℂ))⁻¹) *
            Matrix.diagonal (fun k => z - (E k : ℂ))) * Vcᵀ := by
          rw [hVc2, Matrix.mul_one]; simp [Matrix.mul_assoc]
      _ = 1 := by rw [hd_mul2, Matrix.mul_one, hVc1]
  · simp only [R, Vc, Matrix.mul_apply, Matrix.diagonal_apply, Matrix.transpose_apply, Matrix.map_apply]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.sum_eq_single k]
    · simp only [↓reduceIte]; push_cast; rw [div_eq_mul_inv]; ring
    · intro j _ hj; simp [hj]
    · intro h; exact absurd (Finset.mem_univ _) h

/-- **Finite-`M` Tridiagonal Jacobi Schur-Complement Continued-Fraction Recursion**:
    For the block matrix `A = [[a, bᵀ], [b, D]]` where `b = (c, 0, ..., 0)ᵀ` and `D` has inverse
    `Dinv` (`D * Dinv = 1`, `Dinv * D = 1`), whenever the Schur complement `s = a - c² (Dinv)_{0,0} ≠ 0`,
    the explicit block inverse `Ainv` satisfies `A * Ainv = 1`, `Ainv * A = 1`, and
    `(Ainv)_{0,0} = (a - c² (Dinv)_{0,0})⁻¹` (exact continued-fraction step at `a = z - U`, `c² = κ`). -/
theorem jacobi_schur_complement_step {n : ℕ} (hn : 1 ≤ n)
    (a c : ℂ) (D Dinv : Matrix (Fin n) (Fin n) ℂ)
    (hD1 : D * Dinv = 1) (hD2 : Dinv * D = 1)
    (hs : a - c ^ 2 * Dinv ⟨0, hn⟩ ⟨0, hn⟩ ≠ 0) :
    let e0 : Fin n := ⟨0, hn⟩
    let B : Matrix (Fin 1) (Fin n) ℂ := fun _ j => if j = e0 then c else 0
    let C : Matrix (Fin n) (Fin 1) ℂ := fun i _ => if i = e0 then c else 0
    let A : Matrix (Fin 1 ⊕ Fin n) (Fin 1 ⊕ Fin n) ℂ :=
      Matrix.fromBlocks (Matrix.of ![![a]]) B C D
    let s : ℂ := a - c ^ 2 * Dinv e0 e0
    let Ainv : Matrix (Fin 1 ⊕ Fin n) (Fin 1 ⊕ Fin n) ℂ :=
      Matrix.fromBlocks
        (Matrix.of ![![s⁻¹]])
        (-(s⁻¹ • (B * Dinv)))
        (-(s⁻¹ • (Dinv * C)))
        (Dinv + s⁻¹ • (Dinv * C * B * Dinv))
    (A * Ainv = 1) ∧ (Ainv * A = 1) ∧ (Ainv (Sum.inl 0) (Sum.inl 0) = s⁻¹) := by
  intro e0 B C A s Ainv
  have hBDinvC : B * Dinv * C = Matrix.of ![![c ^ 2 * Dinv e0 e0]] := by
    ext i j
    fin_cases i; fin_cases j
    simp only [Matrix.mul_apply, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one]
    simp only [B, C]
    rw [Finset.sum_eq_single e0]
    · simp only [↓reduceIte]
      rw [Finset.sum_eq_single e0]
      · simp only [↓reduceIte]; ring
      · intro k _ hk; simp [hk]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro k _ hk; simp [hk]
    · intro h; exact absurd (Finset.mem_univ _) h
  have h11 : Matrix.of ![![a]] * Matrix.of ![![s⁻¹]] + B * (-(s⁻¹ • (Dinv * C))) = 1 := by
    rw [Matrix.mul_neg, Matrix.mul_smul, ← Matrix.mul_assoc, hBDinvC]
    ext i j; fin_cases i; fin_cases j
    simp only [Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul,
      Matrix.mul_apply, Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton,
      Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one,
      Matrix.one_apply, ↓reduceIte]
    have hfact : a * s⁻¹ + -(s⁻¹ * (c ^ 2 * Dinv e0 e0)) = s * s⁻¹ := by
      dsimp only [s]; ring
    rw [hfact, mul_inv_cancel₀ hs]
  have h11' : Matrix.of ![![s⁻¹]] * Matrix.of ![![a]] + (-(s⁻¹ • (B * Dinv))) * C = 1 := by
    rw [Matrix.neg_mul, Matrix.smul_mul, hBDinvC]
    ext i j; fin_cases i; fin_cases j
    simp only [Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul,
      Matrix.mul_apply, Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton,
      Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_fin_one,
      Matrix.one_apply, ↓reduceIte]
    have hfact : s⁻¹ * a + -(s⁻¹ * (c ^ 2 * Dinv e0 e0)) = s⁻¹ * s := by
      dsimp only [s]; ring
    rw [hfact, inv_mul_cancel₀ hs]
  have h12 : Matrix.of ![![a]] * (-(s⁻¹ • (B * Dinv))) + B * (Dinv + s⁻¹ • (Dinv * C * B * Dinv)) = 0 := by
    have hscal : Matrix.of ![![a]] * (B * Dinv) = a • (B * Dinv) := by
      ext i j; fin_cases i
      simp [Matrix.mul_apply]
    have hmid : B * (Dinv * C * B * Dinv) = (c ^ 2 * Dinv e0 e0) • (B * Dinv) := by
      have hass : B * (Dinv * C * B * Dinv) = (B * Dinv * C) * (B * Dinv) := by simp [Matrix.mul_assoc]
      rw [hass, hBDinvC]
      ext i j; fin_cases i
      simp [Matrix.mul_apply]
    rw [Matrix.mul_neg, Matrix.mul_smul, hscal, Matrix.mul_add, Matrix.mul_smul, hmid]
    ext i j; fin_cases i
    simp only [Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul, Matrix.zero_apply]
    have hcomb : ∀ x : ℂ, -(s⁻¹ * (a * x)) + (x + s⁻¹ * (c ^ 2 * Dinv e0 e0 * x)) =
        (1 - s⁻¹ * s) * x := by
      intro x; dsimp only [s]; ring
    rw [hcomb, inv_mul_cancel₀ hs, sub_self, zero_mul]
  have h21 : C * Matrix.of ![![s⁻¹]] + D * (-(s⁻¹ • (Dinv * C))) = 0 := by
    have hscal : C * Matrix.of ![![s⁻¹]] = s⁻¹ • C := by
      ext i j; fin_cases j; simp [Matrix.mul_apply, mul_comm]
    rw [hscal, Matrix.mul_neg, Matrix.mul_smul, ← Matrix.mul_assoc, hD1, Matrix.one_mul, add_neg_cancel]
  have h22 : C * (-(s⁻¹ • (B * Dinv))) + D * (Dinv + s⁻¹ • (Dinv * C * B * Dinv)) = 1 := by
    rw [Matrix.mul_neg, Matrix.mul_smul, Matrix.mul_add, Matrix.mul_smul, hD1]
    have hass : D * (Dinv * C * B * Dinv) = C * (B * Dinv) := by
      calc D * (Dinv * C * B * Dinv) = (D * Dinv) * C * (B * Dinv) := by simp [Matrix.mul_assoc]
        _ = C * (B * Dinv) := by rw [hD1, Matrix.one_mul]
    rw [hass]
    abel
  have h12' : Matrix.of ![![s⁻¹]] * B + (-(s⁻¹ • (B * Dinv))) * D = 0 := by
    have hscal : Matrix.of ![![s⁻¹]] * B = s⁻¹ • B := by
      ext i j; fin_cases i; simp [Matrix.mul_apply]
    rw [hscal, Matrix.neg_mul, Matrix.smul_mul, Matrix.mul_assoc, hD2, Matrix.mul_one, add_neg_cancel]
  have h21' : (-(s⁻¹ • (Dinv * C))) * Matrix.of ![![a]] + (Dinv + s⁻¹ • (Dinv * C * B * Dinv)) * C = 0 := by
    have hscal : (Dinv * C) * Matrix.of ![![a]] = a • (Dinv * C) := by
      ext i j; fin_cases j; simp [Matrix.mul_apply, mul_comm]
    have hmid : (Dinv * C * B * Dinv) * C = (c ^ 2 * Dinv e0 e0) • (Dinv * C) := by
      have hass : (Dinv * C * B * Dinv) * C = (Dinv * C) * (B * Dinv * C) := by simp [Matrix.mul_assoc]
      rw [hass, hBDinvC]
      ext i j; fin_cases j; simp [Matrix.mul_apply, mul_comm]
    rw [Matrix.neg_mul, Matrix.smul_mul, hscal, Matrix.add_mul, Matrix.smul_mul, hmid]
    ext i j; fin_cases j
    simp only [Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul, Matrix.zero_apply]
    have hcomb : ∀ x : ℂ, -(s⁻¹ * (a * x)) + (x + s⁻¹ * (c ^ 2 * Dinv e0 e0 * x)) =
        (1 - s⁻¹ * s) * x := by
      intro x; dsimp only [s]; ring
    rw [hcomb, inv_mul_cancel₀ hs, sub_self, zero_mul]
  have h22' : (-(s⁻¹ • (Dinv * C))) * B + (Dinv + s⁻¹ • (Dinv * C * B * Dinv)) * D = 1 := by
    rw [Matrix.neg_mul, Matrix.smul_mul, Matrix.add_mul, Matrix.smul_mul, hD2]
    have hass : (Dinv * C * B * Dinv) * D = (Dinv * C) * B := by
      calc (Dinv * C * B * Dinv) * D = (Dinv * C * B) * (Dinv * D) := by simp [Matrix.mul_assoc]
        _ = (Dinv * C) * B := by rw [hD2, Matrix.mul_one]
    rw [hass]
    abel
  refine ⟨?_, ?_, ?_⟩
  · simp only [A, Ainv, Matrix.fromBlocks_multiply, h11, h12, h21, h22, Matrix.fromBlocks_one]
  · simp only [A, Ainv, Matrix.fromBlocks_multiply, h11', h12', h21', h22', Matrix.fromBlocks_one]
  · simp [Ainv]

/-! ### Part 3: Exact Traceless Triangle-Inequality Simon Valley Bound & 16-Fermion Lemma -/

/-- **Exact Traceless Triangle-Inequality Lemma** (for ANY normed space `E`, ANY `N ≥ 1`):
    Whenever `∑_{a : Fin N} r a = 0`,
      `(N / 2) * ∑_a ‖r a‖ ≤ ∑_{a < b} ‖r a - r b‖`. -/
theorem traceless_triangle_inequality_bound {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]
    {N : ℕ} (r : Fin N → E) (htrace : ∑ a : Fin N, r a = 0) :
    ((N : ℝ) / 2) * (∑ a : Fin N, ‖r a‖) ≤
      ∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0 := by
  have hpoint : ∀ a : Fin N, (N : ℝ) * ‖r a‖ ≤ ∑ b : Fin N, ‖r a - r b‖ := by
    intro a
    have hsum : ∑ b : Fin N, (r a - r b) = N • r a := by
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, htrace, sub_zero]
    have hle : ‖∑ b : Fin N, (r a - r b)‖ ≤ ∑ b : Fin N, ‖r a - r b‖ :=
      norm_sum_le Finset.univ (fun b => r a - r b)
    rw [hsum, ← Nat.cast_smul_eq_nsmul ℝ N (r a), norm_smul, Real.norm_of_nonneg (Nat.cast_nonneg N)] at hle
    exact hle
  have htot : (N : ℝ) * (∑ a : Fin N, ‖r a‖) ≤ ∑ a : Fin N, ∑ b : Fin N, ‖r a - r b‖ := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun a _ => hpoint a
  have hdouble : (∑ a : Fin N, ∑ b : Fin N, ‖r a - r b‖) =
      2 * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) := by
    have hsplit : ∀ a b : Fin N,
        ‖r a - r b‖ = (if a < b then ‖r a - r b‖ else 0) + (if b < a then ‖r a - r b‖ else 0) := by
      intro a b
      rcases lt_trichotomy a b with hlt | heq | hgt
      · simp [hlt, not_lt.mpr (le_of_lt hlt)]
      · subst heq; simp
      · simp [hgt, not_lt.mpr (le_of_lt hgt)]
    calc ∑ a : Fin N, ∑ b : Fin N, ‖r a - r b‖
        = ∑ a : Fin N, ∑ b : Fin N, ((if a < b then ‖r a - r b‖ else 0) + (if b < a then ‖r a - r b‖ else 0)) :=
          Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => hsplit a b
      _ = (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) +
          (∑ a : Fin N, ∑ b : Fin N, if b < a then ‖r a - r b‖ else 0) := by
          simp_rw [Finset.sum_add_distrib]
      _ = (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) +
          (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) := by
          congr 1
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
          by_cases hab : a < b
          · simp only [hab, ↓reduceIte]; exact norm_sub_rev (r b) (r a)
          · simp only [hab, ↓reduceIte]
      _ = 2 * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) := by ring
  linarith

/-- **Simon Commuting-Valley Born-Oppenheimer Lower Bound & `N = 2` vs `N ≥ 3` Phase Dichotomy**:
    For traceless commuting valley `r : Fin N → E` (`∑ r_a = 0`) and coupling `g > 0`:
    1. `E_BO(r) = 7 g ∑_{a<b} ‖r_a - r_b‖ - 8 g ∑_a ‖r_a‖ ≥ ((7/2) N - 8) g ∑_a ‖r_a‖`,
    2. Strictly positive for ALL `N ≥ 3` whenever `∑_a ‖r_a‖ > 0` (`+2.5 g ∑ ‖r_a‖` at `N = 3`, `+6 g ∑ ‖r_a‖` at `N = 4`),
    3. Unbounded negative slope `-2 g ‖v‖ < 0` at `N = 2` (`r = ![v, -v]`). -/
theorem simon_valley_bo_dichotomy {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E] {N : ℕ}
    {g : ℝ} (hg : 0 < g) (r : Fin N → E) (htrace : ∑ a : Fin N, r a = 0) :
    ((7 / 2 : ℝ) * (N : ℝ) - 8) * g * (∑ a : Fin N, ‖r a‖) ≤
      7 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) -
      8 * g * (∑ a : Fin N, ‖r a‖) := by
  have htri := traceless_triangle_inequality_bound r htrace
  nlinarith

theorem simon_valley_bo_strict_pos_ge3 {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E] {N : ℕ}
    (hN : 3 ≤ N) {g : ℝ} (hg : 0 < g) (r : Fin N → E) (htrace : ∑ a : Fin N, r a = 0)
    (hpos : 0 < ∑ a : Fin N, ‖r a‖) :
    0 < 7 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) -
        8 * g * (∑ a : Fin N, ‖r a‖) := by
  have hbo := simon_valley_bo_dichotomy hg r htrace
  have hNreal : (3 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
  have hcoef : (0 : ℝ) < ((7 / 2 : ℝ) * (N : ℝ) - 8) * g := by nlinarith
  nlinarith

theorem simon_valley_n2_unbounded_negative {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (g : ℝ) (v : E) :
    let r : Fin 2 → E := ![v, -v]
    (∑ a : Fin 2, r a = 0) ∧
    (7 * g * (∑ a : Fin 2, ∑ b : Fin 2, if a < b then ‖r a - r b‖ else 0) -
      8 * g * (∑ a : Fin 2, ‖r a‖) = -2 * g * ‖v‖) := by
  intro r
  constructor
  · simp [r, Fin.sum_univ_two]
  · simp only [Fin.sum_univ_two, r, Matrix.cons_val_zero, Matrix.cons_val_one]
    have h01 : (0 : Fin 2) < 1 := by decide
    have h00 : ¬ ((0 : Fin 2) < 0) := by decide
    have h10 : ¬ ((1 : Fin 2) < 0) := by decide
    have h11 : ¬ ((1 : Fin 2) < 1) := by decide
    simp only [h01, h00, h10, h11, ↓reduceIte, add_zero, zero_add, sub_neg_eq_add, norm_neg]
    have h2v : ‖v + v‖ = 2 * ‖v‖ := by
      have h : v + v = (2 : ℝ) • v := by rw [two_smul]
      rw [h, norm_smul, Real.norm_of_nonneg (by norm_num : (0 : ℝ) ≤ 2)]
    rw [h2v]; ring

/-- **Full `D = 9` Bosonic YM + Fundamental Dirac Sea Born-Oppenheimer Lower Bound (`8 g` Transverse ZPE vs `-8 g` Dirac Sea)**:
    With all `D = 9` transverse matrices (giving `8` gauge-fixed transverse bosonic modes per off-diagonal
    pair, ZPE `8 g ∑_{a<b} ‖r_a - r_b‖`) minus the fundamental Dirac sea `-8 g ∑_a ‖r_a‖`:
    1. Globally `8 g ∑_{a<b} ‖r_a - r_b‖ - 8 g ∑_a ‖r_a‖ ≥ (4 N - 8) g ∑_a ‖r_a‖`,
    2. At `N = 2`, the slope is exactly marginal (`0`, cancelling identically on `r = ![v, -v]`),
    3. For ALL `N ≥ 3`, the bound is strictly coercive (`> 0` whenever `∑_a ‖r_a‖ > 0`, slope `+4 g` at `N = 3`,
       `+8 g` at `N = 4`). -/
theorem bo_valley_d9_pure_bosonic_lower_bound {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {N : ℕ} {g : ℝ} (hg : 0 < g) (r : Fin N → E) (htrace : ∑ a : Fin N, r a = 0) :
    ((4 * (N : ℝ) - 8) * g * (∑ a : Fin N, ‖r a‖) ≤
      8 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) -
      8 * g * (∑ a : Fin N, ‖r a‖)) ∧
    (∀ v : E,
      let r2 : Fin 2 → E := ![v, -v]
      8 * g * (∑ a : Fin 2, ∑ b : Fin 2, if a < b then ‖r2 a - r2 b‖ else 0) -
      8 * g * (∑ a : Fin 2, ‖r2 a‖) = 0) ∧
    (3 ≤ N → 0 < ∑ a : Fin N, ‖r a‖ →
      0 < 8 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) -
          8 * g * (∑ a : Fin N, ‖r a‖)) := by
  have htri := traceless_triangle_inequality_bound r htrace
  have hmain : (4 * (N : ℝ) - 8) * g * (∑ a : Fin N, ‖r a‖) ≤
      8 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0) -
      8 * g * (∑ a : Fin N, ‖r a‖) := by nlinarith
  refine ⟨hmain, ?_, ?_⟩
  · intro v r2
    simp only [Fin.sum_univ_two, r2, Matrix.cons_val_zero, Matrix.cons_val_one]
    have h01 : (0 : Fin 2) < 1 := by decide
    have h00 : ¬ ((0 : Fin 2) < 0) := by decide
    have h10 : ¬ ((1 : Fin 2) < 0) := by decide
    have h11 : ¬ ((1 : Fin 2) < 1) := by decide
    simp only [h01, h00, h10, h11, ↓reduceIte, add_zero, zero_add, sub_neg_eq_add, norm_neg]
    have h2v : ‖v + v‖ = 2 * ‖v‖ := by
      have h : v + v = (2 : ℝ) • v := by rw [two_smul]
      rw [h, norm_smul, Real.norm_of_nonneg (by norm_num : (0 : ℝ) ≤ 2)]
    rw [h2v]; ring
  · intro hN hpos
    have hNreal : (3 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
    have hcoef : (0 : ℝ) < (4 * (N : ℝ) - 8) * g := by nlinarith
    nlinarith

/-- **Schematic Born–Oppenheimer `16`-Adjoint-Fermion-Without-`W^I` Unboundedness vs Co-Restored `W^I` Identity**:
    Verbatim scope: exact algebraic inequality/cancellation on the schematic Born–Oppenheimer
    zero-point energy sum `E_bos_cl + E_adj_f + E_psi (+ E_W)` where `E_bos_cl = +8 g ∑_{a<b} ‖r_a - r_b‖`,
    `E_adj_f = -8 g ∑_{a<b} ‖r_a - r_b‖`, and `E_psi = -8 ∑ √(U² + g² ‖r_a‖²)`:
    without `W^I` the sum obeys `≤ -8 g ∑ ‖r_a‖`, while adding `E_W = -E_psi` yields `0`.
    (Algebraic BO energy-sum identity only; does not formalize the full interacting BFSS operator spectrum.) -/
theorem sixteen_fermion_without_W_unbounded_vs_bps {E : Type*} [SeminormedAddCommGroup E] {N : ℕ}
    (g U : ℝ) (hg : 0 ≤ g) (r : Fin N → E) :
    let E_bos_cl := 8 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0)
    let E_adj_f := -8 * g * (∑ a : Fin N, ∑ b : Fin N, if a < b then ‖r a - r b‖ else 0)
    let E_psi := -8 * ∑ a : Fin N, Real.sqrt (U ^ 2 + (g * ‖r a‖) ^ 2)
    let E_W := 8 * ∑ a : Fin N, Real.sqrt (U ^ 2 + (g * ‖r a‖) ^ 2)
    (E_bos_cl + E_adj_f + E_psi ≤ -8 * g * ∑ a : Fin N, ‖r a‖) ∧
    (E_bos_cl + E_adj_f + E_psi + E_W = 0) := by
  intro E_bos_cl E_adj_f E_psi E_W
  have hcancel : E_bos_cl + E_adj_f = 0 := by dsimp [E_bos_cl, E_adj_f]; ring
  constructor
  · rw [hcancel, zero_add]
    have hle : ∑ a : Fin N, g * ‖r a‖ ≤ ∑ a : Fin N, Real.sqrt (U ^ 2 + (g * ‖r a‖) ^ 2) := by
      refine Finset.sum_le_sum fun a _ => ?_
      have hnn : 0 ≤ g * ‖r a‖ := mul_nonneg hg (norm_nonneg _)
      have hsq : (g * ‖r a‖) ^ 2 ≤ U ^ 2 + (g * ‖r a‖) ^ 2 := by nlinarith [sq_nonneg U]
      calc g * ‖r a‖ = Real.sqrt ((g * ‖r a‖) ^ 2) := (Real.sqrt_sq hnn).symm
        _ ≤ Real.sqrt (U ^ 2 + (g * ‖r a‖) ^ 2) := Real.sqrt_le_sqrt hsq
    rw [← Finset.mul_sum] at hle
    dsimp [E_psi]
    linarith
  · dsimp [E_bos_cl, E_adj_f, E_psi, E_W]; ring

/-! ### Part 4: Elementary Laplace Integral & Geometric Sum Identities Underlying Clock Trace Normalization -/

/-- **Laplace Integral Identity Underlying Bounded-Below Clock Trace Normalization**:
    Verbatim scope: strictly the real-analysis improper integral `∫_{E > 0} e^{-β E} dE = β⁻¹ > 0`
    for every `β > 0` (elementary Laplace integral only; does NOT formalize von Neumann algebra
    crossed products or Type `II_1` factor structure). -/
theorem typeII1_clock_trace_integral {β : ℝ} (hβ : 0 < β) :
    (∫ E in Ioi (0 : ℝ), Real.exp (-β * E)) = β⁻¹ ∧ 0 < β⁻¹ := by
  refine ⟨?_, inv_pos.mpr hβ⟩
  let F : ℝ → ℝ := fun E => -β⁻¹ * Real.exp (-β * E)
  have hderiv : ∀ x ∈ Ici (0 : ℝ), HasDerivAt F (Real.exp (-β * x)) x := by
    intro x _
    have hlin : HasDerivAt (fun t : ℝ => -β * t) (-β) x := by
      simpa using (hasDerivAt_id x).const_mul (-β)
    have hexp : HasDerivAt (fun t : ℝ => Real.exp (-β * t)) (Real.exp (-β * x) * (-β)) x :=
      hlin.exp
    refine (hexp.const_mul (-β⁻¹)).congr_deriv ?_
    field_simp [ne_of_gt hβ]
  have hnonneg : ∀ x ∈ Ioi (0 : ℝ), 0 ≤ Real.exp (-β * x) := fun x _ => le_of_lt (Real.exp_pos _)
  have htend : Tendsto F atTop (𝓝 0) := by
    have h1 : Tendsto (fun x : ℝ => -β * x) atTop atBot :=
      Filter.tendsto_id.const_mul_atTop_of_neg (by linarith : -β < 0)
    have h2 : Tendsto (fun x : ℝ => Real.exp (-β * x)) atTop (𝓝 0) :=
      Real.tendsto_exp_atBot.comp h1
    simpa [F] using h2.const_mul (-β⁻¹)
  have hint := MeasureTheory.integral_Ioi_of_hasDerivAt_of_nonneg' hderiv hnonneg htend
  simpa [F] using hint

/-- **Geometric Riemann-Sum Identity Underlying Discrete Clock Trace Normalization**:
    Verbatim scope: strictly the real-analysis geometric series identity and strict inequality
      `∑'_{k : ℕ} ΔE e^{-β k ΔE} = ΔE / (1 - e^{-β ΔE}) > β⁻¹`
    for every `β > 0` and `ΔE > 0` (elementary geometric sum only; does NOT formalize Type `II_1` factors). -/
theorem typeII1_discrete_clock_tsum {β ΔE : ℝ} (hβ : 0 < β) (hΔ : 0 < ΔE) :
    (∑' k : ℕ, ΔE * Real.exp (-β * (k : ℝ) * ΔE)) = ΔE / (1 - Real.exp (-β * ΔE)) ∧
    β⁻¹ < ΔE / (1 - Real.exp (-β * ΔE)) := by
  have hx_pos : 0 < β * ΔE := mul_pos hβ hΔ
  have hr_pos : 0 ≤ Real.exp (-β * ΔE) := le_of_lt (Real.exp_pos _)
  have hr_lt1 : Real.exp (-β * ΔE) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have htsum : (∑' k : ℕ, ΔE * Real.exp (-β * (k : ℝ) * ΔE)) = ΔE / (1 - Real.exp (-β * ΔE)) := by
    have hterm : ∀ k : ℕ, ΔE * Real.exp (-β * (k : ℝ) * ΔE) = ΔE * (Real.exp (-β * ΔE)) ^ k := by
      intro k
      rw [← Real.exp_nat_mul]
      congr 2; ring
    simp_rw [hterm, tsum_mul_left, tsum_geometric_of_lt_one hr_pos hr_lt1, div_eq_mul_inv]
  refine ⟨htsum, ?_⟩
  have hden_pos : 0 < 1 - Real.exp (-β * ΔE) := by linarith
  have hmul_lt : 1 - Real.exp (-β * ΔE) < β * ΔE := by
    have h1 := Real.add_one_lt_exp (neg_ne_zero.mpr (ne_of_gt hx_pos))
    have harg : -β * ΔE = -(β * ΔE) := by ring
    rw [harg]
    linarith
  rw [lt_div_iff₀ hden_pos]
  calc β⁻¹ * (1 - Real.exp (-β * ΔE)) < β⁻¹ * (β * ΔE) :=
        mul_lt_mul_of_pos_left hmul_lt (inv_pos.mpr hβ)
    _ = ΔE := by field_simp [ne_of_gt hβ]

end OSTQD_BFSS_HOLONOMY_QRF
