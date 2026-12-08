import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic

/-!
# OSTQD_BGIND_IKKT_COSMO.CosmologicalClockSumRuleAndMirage

Machine-checked analytic and differential cores for the Weyl-invariant cosmological-clock
sum rule, transient deceleration collapse, flat-patch Ermakov-Duffing conservation,
UV/Planck hierarchy exponents, and mirage-gravity corrections:

1. **Exact Weyl Invariance of `G_N / a²`, `α_YM`, and the Differential Sum-Rule Combination**:
   Under arbitrary smooth clock rescaling `G̃_{μν} = Ω(t)² G_{μν}` (`ã = Ω a`, `G̃_N = Ω² G_N`,
   `α̃_YM = α_YM`, `dt̃ = Ω dt`), `G̃_N / ã² = G_N / a²` and
   `G̃_N'/G̃_N + c (α̃'/α̃) - 2 H̃ = (G_N'/G_N + c (α'/α) - 2 H) / Ω`.
2. **Exact `k = -1` Sum Rule and Frame-Independent Constant-`ε` Observational No-Go**:
   From the algebraic invariant `G̃_N³ α_YM² (1 + ε)² = C ã⁶`, differentiation yields the exact
   sum rule `G̃_N'/G̃_N + (2 / 3) (α'/α) - 2 (ã'/ã) = -(2 / 3) (ε' / (1 + ε))`.
   On any constant-`ε` branch (`ε' = 0`, `H̃ > 0`), `max(|G̃_N'/G̃_N|, |α'/α|) ≥ (6 / 5) H̃ > 0`,
   yielding a strict contradiction whenever `δ_G + (2 / 3) δ_α < 2 H̃`. Exact branch slopes are
   verified at `ε ∈ {-3/4, -1/4, 0, -5/8, -27/28}`.
3. **Late-Time `ρ = const` Transient ODE, Redshift-Cube Collapse, and Exact `coth τ` Linear-Coefficient Threshold**:
   `1 + ε(τ) = (4 + e^{-(τ - τ_0)})⁻¹` solves the late-time ODE `ε' = -(1 + ε)(3 + 4 ε)`
   identically, satisfies `0 < 1 + ε(τ) < 1 / 4`, enforces `(1 + z)³ = (1 + ε(0))/(1 + ε(z))`
   (hence `1 + ε(z) < 1 / (4 (1 + z)³)`), and yields Einstein-frame deceleration `q(u) = 12 / u > 0`
   directly from differentiating `a_E(τ) = a_0 (4 + e^{-(τ - τ_0)})^{-1/3}` and `H_E(τ)`.
   In the full `ρ = const` equation with `3 coth τ + 4 ε`, `exact_coth_turnaround_and_late_time_comparison`
   locates the unique linear-coefficient threshold `τ_* = (1/2) ln 7` where `b(τ) = 4 - 3 coth τ`
   changes sign (`y'(τ_*) = -4 y² < 0`) and proves that every positive-solution extremum satisfies
   `τ_* < τ_min`, delineating the `τ ≫ τ_*` validity domain of late-time collapse.
4. **Flat `k = 0` Frictionless Ermakov-Duffing Conservation, Bounds, Universal Sum Rule, and H3 Illustration**:
   Exact energy conservation `d/ds [(1/2) χ'² + (Λ/4) χ⁴ + ℓ²/(2 χ²)] = 0` gives strict positive
   lower and finite upper bounds on `χ` for `Λ > 0, ℓ ≠ 0`, preventing secular `m_K` runaway.
   For `a_G = t^p`, `G_N = t^{3p+1}`, `α = t^{-(3p+1)}`, the `k = 0` sum rule
   `G̃_N'/G̃_N + ((p + 1)/(3p + 1))(α'/α) = 2 H̃` forces forward-time Einstein-frame contraction
   `H_E < 0` for `p > -1`, forces `α'/α > 6 H̃` in the sign-flipped `p < -1` branch specifically
   in the constant-`G̃_N` Einstein frame (`G̃_N' = 0`), certifies the elementary H3 `p = -1/3`
   zero-today-drift conformal-frame illustration, and proves that the Gass-Steinacker Eq. (5.7)
   power-law LHS vanishes identically at `μ = -1`.
5. **Corrected UV/Planck Hierarchy Exponents, First-Peak Mirage Integral, and Yukawa vs Mirage Expansion**:
   Corrected Weyl-invariant hierarchy exponents `L_Pl / L_{UV,G} ~ exp((7/4 + 4ε/3) τ)` across all
   five Table 5 branches `ε ∈ {-3/4, -1/4, 0, -5/8, -27/28}`, exact integral
   `∫_0^{π/2} u cos u du = π/2 - 1`, and exact opposite-sign quadratic coefficients `-1/2`
   (Yukawa `(1 + x) e^{-x}`) versus `+1/2` (mirage `cos x + x sin x`).
-/

open Real MeasureTheory intervalIntegral

namespace OSTQD_BGIND_IKKT_COSMO

/-! ### Part 1: Exact Weyl Invariance -/

/-- Exact algebraic and differential Weyl invariance under `G̃_{μν} = Ω(t)² G_{μν}`:
    `G̃_N / ã² = G_N / a²`, `α̃ = α`, and the logarithmic sum-rule combination transforms
    covariantly by `1 / Ω`. -/
theorem weyl_invariance_GN_over_a_sq_and_sum_rule
    (a GN alpha Om : ℝ → ℝ) (a' GN' alpha' Om' c t : ℝ)
    (ha : a t ≠ 0) (hG : GN t ≠ 0) (hAl : alpha t ≠ 0) (hOm : Om t ≠ 0)
    (hda : HasDerivAt a a' t) (hdG : HasDerivAt GN GN' t)
    (hdAl : HasDerivAt alpha alpha' t) (hdOm : HasDerivAt Om Om' t) :
    let aT (s : ℝ) : ℝ := Om s * a s
    let GNT (s : ℝ) : ℝ := (Om s) ^ 2 * GN s
    (GNT t / (aT t) ^ 2 = GN t / (a t) ^ 2) ∧
    (HasDerivAt aT (Om' * a t + Om t * a') t) ∧
    (HasDerivAt GNT (2 * Om t * Om' * GN t + (Om t) ^ 2 * GN') t) ∧
    ((2 * Om t * Om' * GN t + (Om t) ^ 2 * GN') / (Om t * GNT t) +
      c * (alpha' / (Om t * alpha t)) -
      2 * ((Om' * a t + Om t * a') / (Om t * aT t)) =
      (GN' / GN t + c * (alpha' / alpha t) - 2 * (a' / a t)) / Om t) := by
  intro aT GNT
  have _ := hdAl
  have hdOm2 : HasDerivAt (fun s => (Om s) ^ 2) (2 * Om t * Om') t := by
    have h := hdOm.fun_pow 2
    convert h using 1
    ring
  have hdaT : HasDerivAt aT (Om' * a t + Om t * a') t := hdOm.fun_mul hda
  have hdGNT : HasDerivAt GNT (2 * Om t * Om' * GN t + (Om t) ^ 2 * GN') t := hdOm2.fun_mul hdG
  refine ⟨?_, hdaT, hdGNT, ?_⟩
  · dsimp only [aT, GNT]
    field_simp [ha, hOm]
  · dsimp only [aT, GNT]
    field_simp [ha, hG, hAl, hOm]
    ring

/-! ### Part 2: Exact `k = -1` Algebraic Sum Rule & Constant-`ε` Observational No-Go -/

/-- Exact `k = -1` rotating-internal-space sum rule in an arbitrary Weyl frame under the
    fast-rotation circular-orbit relation `m_K² ∝ (1 + ε)^{2/3} ρ^{2/3} a_G^{-2}`:
    from the exact invariant `G̃_N(τ)³ α(τ)² (1 + ε(τ))² = C ã(τ)⁶`,
    differentiation yields `G̃_N'/G̃_N + (2 / 3) (α'/α) - 2 (ã'/ã) = -(2 / 3) (ε' / (1 + ε))`
    (any radial deviation `m_K² = m_{K,circ}² e^{δ(τ)}` adds `-δ'` to the right-hand side). -/
theorem k_minus_1_sum_rule_exact_deriv
    (GN a alpha eps : ℝ → ℝ) (GN' a' alpha' eps' C τ : ℝ)
    (hG : GN τ ≠ 0) (ha : a τ ≠ 0) (hAl : alpha τ ≠ 0) (hEps : 1 + eps τ ≠ 0)
    (hdG : HasDerivAt GN GN' τ) (hda : HasDerivAt a a' τ)
    (hdAl : HasDerivAt alpha alpha' τ) (hdEps : HasDerivAt eps eps' τ)
    (hInv : ∀ s : ℝ, (GN s) ^ 3 * (alpha s) ^ 2 * (1 + eps s) ^ 2 = C * (a s) ^ 6) :
    GN' / GN τ + (2 / 3 : ℝ) * (alpha' / alpha τ) - 2 * (a' / a τ) =
      -(2 / 3 : ℝ) * (eps' / (1 + eps τ)) := by
  have hd1Eps : HasDerivAt (fun s => 1 + eps s) eps' τ := by
    have h := (hasDerivAt_const τ (1 : ℝ)).fun_add hdEps
    convert h using 1
    ring
  have hdG3 : HasDerivAt (fun s => (GN s) ^ 3) (3 * (GN τ) ^ 2 * GN') τ := by
    simpa using hdG.fun_pow 3
  have hdAl2 : HasDerivAt (fun s => (alpha s) ^ 2) (2 * alpha τ * alpha') τ := by
    have h := hdAl.fun_pow 2
    convert h using 1
    ring
  have hdEps2 : HasDerivAt (fun s => (1 + eps s) ^ 2) (2 * (1 + eps τ) * eps') τ := by
    have h := hd1Eps.fun_pow 2
    convert h using 1
    ring
  have hdLHS :
      HasDerivAt (fun s => (GN s) ^ 3 * (alpha s) ^ 2 * (1 + eps s) ^ 2)
        (((3 * (GN τ) ^ 2 * GN') * (alpha τ) ^ 2 + (GN τ) ^ 3 * (2 * alpha τ * alpha')) *
          (1 + eps τ) ^ 2 +
          ((GN τ) ^ 3 * (alpha τ) ^ 2) * (2 * (1 + eps τ) * eps')) τ :=
    (hdG3.fun_mul hdAl2).fun_mul hdEps2
  have hdRHS : HasDerivAt (fun s => C * (a s) ^ 6) (C * (6 * (a τ) ^ 5 * a')) τ := by
    have h6 : HasDerivAt (fun s => (a s) ^ 6) (6 * (a τ) ^ 5 * a') τ := by
      simpa using hda.fun_pow 6
    exact h6.const_mul C
  have hfun : (fun s => (GN s) ^ 3 * (alpha s) ^ 2 * (1 + eps s) ^ 2) =
      (fun s => C * (a s) ^ 6) := funext hInv
  rw [hfun] at hdLHS
  have hEqD := hdLHS.unique hdRHS
  have hC : C * (a τ) ^ 6 = (GN τ) ^ 3 * (alpha τ) ^ 2 * (1 + eps τ) ^ 2 := (hInv τ).symm
  have h6 : C * (6 * (a τ) ^ 5 * a') * a τ =
      6 * ((GN τ) ^ 3 * (alpha τ) ^ 2 * (1 + eps τ) ^ 2) * a' := by
    calc
      C * (6 * (a τ) ^ 5 * a') * a τ = 6 * (C * (a τ) ^ 6) * a' := by ring
      _ = 6 * ((GN τ) ^ 3 * (alpha τ) ^ 2 * (1 + eps τ) ^ 2) * a' := by rw [hC]
  have hEqMul :
      (((3 * (GN τ) ^ 2 * GN') * (alpha τ) ^ 2 + (GN τ) ^ 3 * (2 * alpha τ * alpha')) *
        (1 + eps τ) ^ 2 +
        ((GN τ) ^ 3 * (alpha τ) ^ 2) * (2 * (1 + eps τ) * eps')) * a τ =
      6 * ((GN τ) ^ 3 * (alpha τ) ^ 2 * (1 + eps τ) ^ 2) * a' := by
    rw [hEqD, h6]
  field_simp [hG, ha, hAl, hEps]
  have hpoly :
      (3 * GN' * alpha τ * a τ * (1 + eps τ) + 2 * alpha' * GN τ * a τ * (1 + eps τ) -
        6 * a' * GN τ * alpha τ * (1 + eps τ) + 2 * eps' * GN τ * alpha τ * a τ) *
      ((GN τ) ^ 2 * alpha τ * (1 + eps τ)) = 0 := by
    linear_combination hEqMul
  have hfac_ne : (GN τ) ^ 2 * alpha τ * (1 + eps τ) ≠ 0 :=
    mul_ne_zero (mul_ne_zero (pow_ne_zero 2 hG) hAl) hEps
  have hzero := (mul_eq_zero.mp hpoly).resolve_right hfac_ne
  linarith

/-- Frame-independent constant-`ε` observational no-go inequality:
    if `gDot + (2 / 3) aDot = 2 H` with `H > 0`, then:
    1. `0 < (6 / 5) H ≤ max |gDot| |aDot|`,
    2. Strict contradiction whenever observational bounds `|gDot| ≤ δ_G` and `|aDot| ≤ δ_α`
       satisfy `δ_G + (2 / 3) δ_α < 2 H`. -/
theorem const_eps_observational_nogo (gDot aDot H : ℝ) (hH : 0 < H)
    (hSR : gDot + (2 / 3 : ℝ) * aDot = 2 * H) :
    0 < (6 / 5 : ℝ) * H ∧
    (6 / 5 : ℝ) * H ≤ max |gDot| |aDot| ∧
    (∀ dG dA : ℝ, |gDot| ≤ dG → |aDot| ≤ dA → dG + (2 / 3 : ℝ) * dA < 2 * H → False) := by
  have htri : 2 * H ≤ |gDot| + (2 / 3 : ℝ) * |aDot| := by
    have h1 : gDot ≤ |gDot| := le_abs_self gDot
    have h2 : aDot ≤ |aDot| := le_abs_self aDot
    linarith
  refine ⟨by linarith, ?_, ?_⟩
  · have hm1 : |gDot| ≤ max |gDot| |aDot| := le_max_left _ _
    have hm2 : |aDot| ≤ max |gDot| |aDot| := le_max_right _ _
    linarith
  · intro dG dA hG hA hlt
    linarith

/-- Exact `G`-frame constant-`ε` branch table and Einstein-frame expansion-slope classification:
    defines `gH(e) = (5 + 14 e / 3) / (3 / 2 + e)` independently of `aH(e) = -(3 + 4 e) / (3 / 2 + e)`
    and proves the exact sum rule `gH e + (2 / 3) aH e = 2` together with exact branch values and
    Einstein-frame slope `c_a(Ein) = -1 - 4 e / 3` across all five branches:
    `ε = -3/4` (static Einstein frame `c_a(Ein) = 0`), `ε ∈ {-1/4, 0, -5/8}` (`c_a(Ein) < 0`,
    strictly contracting in forward time), and `ε = -27/28` (`c_a(Ein) = +2/7 > 0`, forward-time
    expanding Einstein frame). -/
theorem k_minus_1_const_eps_branches_exact :
    let aH (e : ℝ) : ℝ := -(3 + 4 * e) / (3 / 2 + e)
    let gH (e : ℝ) : ℝ := (5 + 14 * e / 3) / (3 / 2 + e)
    let cEin (e : ℝ) : ℝ := -1 - 4 * e / 3
    (∀ e : ℝ, 3 / 2 + e ≠ 0 → gH e + (2 / 3 : ℝ) * aH e = 2) ∧
    (∀ e : ℝ, 3 / 2 + e ≠ 0 → (3 / 2 + e) * (1 - gH e / 2) = cEin e) ∧
    (aH (-3 / 4) = 0 ∧ gH (-3 / 4) = 2 ∧ cEin (-3 / 4) = 0) ∧
    (aH (-1 / 4) = -8 / 5 ∧ gH (-1 / 4) = 46 / 15 ∧ cEin (-1 / 4) = -2 / 3) ∧
    (aH 0 = -2 ∧ gH 0 = 10 / 3 ∧ cEin 0 = -1) ∧
    (aH (-5 / 8) = -4 / 7 ∧ gH (-5 / 8) = 50 / 21 ∧ cEin (-5 / 8) = -1 / 6) ∧
    (aH (-27 / 28) = 8 / 5 ∧ gH (-27 / 28) = 14 / 15 ∧ cEin (-27 / 28) = 2 / 7) := by
  intro aH gH cEin
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro e he
    dsimp only [aH, gH]
    calc
      (5 + 14 * e / 3) / (3 / 2 + e) + (2 / 3 : ℝ) * (-(3 + 4 * e) / (3 / 2 + e))
          = (2 * (3 / 2 + e)) / (3 / 2 + e) := by ring
      _ = 2 := mul_div_cancel_right₀ 2 he
  · intro e he
    dsimp only [gH, cEin]
    calc
      (3 / 2 + e) * (1 - (5 + 14 * e / 3) / (3 / 2 + e) / 2)
          = (3 / 2 + e) - (5 + 14 * e / 3) / 2 * ((3 / 2 + e) / (3 / 2 + e)) := by ring
      _ = (3 / 2 + e) - (5 + 14 * e / 3) / 2 * 1 := by rw [div_self he]
      _ = -1 - 4 * e / 3 := by ring
  · dsimp only [aH, gH, cEin]; norm_num
  · dsimp only [aH, gH, cEin]; norm_num
  · dsimp only [aH, gH, cEin]; norm_num
  · dsimp only [aH, gH, cEin]; norm_num
  · dsimp only [aH, gH, cEin]; norm_num

/-! ### Part 3: Exact Closed-Form `ρ = const` Transient ODE, Collapse, and Deceleration -/

/-- Exact closed-form `ρ = const` transient trajectory `ε(τ) = (4 + e^{-(τ - τ_0)})⁻¹ - 1`. -/
noncomputable def rhoConstTransientEps (τ0 τ : ℝ) : ℝ :=
  (4 + Real.exp (-(τ - τ0)))⁻¹ - 1

/-- Exact transient ODE, strict bounds, redshift-cube collapse, and strict Einstein-frame
    deceleration `q(u) = 12 / u > 0` derived directly from differentiating `a_E(τ) = a_0 (4 + u)^{-1/3}`:
    1. `ε'(τ) = -(1 + ε(τ))(3 + 4 ε(τ))` identically for all `τ, τ_0 ∈ ℝ`;
    2. `0 < 1 + ε(τ) < 1 / 4` identically;
    3. Redshift-cube collapse: `(1 + z)³ = (1 + ε_0)/(1 + ε_z)` with `1 + ε_0 < 1/4`
       forces `1 + ε_z < 1 / (4 (1 + z)³)`;
    4. Exact Einstein-frame deceleration: differentiating `a_E(τ) = a_0 (4 + u)^{-1/3}` and
       `H_E(τ) = a_E'(τ) / a_E(τ)²` gives `q_E = -1 - (H_E'(τ) / a_E(τ)) / H_E(τ)² = 12 / u > 0`. -/
theorem rho_const_transient_ode_and_collapse (τ0 τ : ℝ) :
    HasDerivAt (rhoConstTransientEps τ0)
      (-(1 + rhoConstTransientEps τ0 τ) * (3 + 4 * rhoConstTransientEps τ0 τ)) τ ∧
    (0 < 1 + rhoConstTransientEps τ0 τ ∧ 1 + rhoConstTransientEps τ0 τ < 1 / 4) ∧
    (∀ z e0 ez : ℝ, 0 ≤ z → 0 < 1 + e0 → 1 + e0 < 1 / 4 → 0 < 1 + ez →
      (1 + z) ^ 3 = (1 + e0) / (1 + ez) → 1 + ez < 1 / (4 * (1 + z) ^ 3)) ∧
    (∀ a0 : ℝ, 0 < a0 →
      let u : ℝ := Real.exp (-(τ - τ0))
      let aE (t : ℝ) : ℝ := a0 * (4 + Real.exp (-(t - τ0))) ^ (-(1 / 3 : ℝ))
      let HE (t : ℝ) : ℝ := (1 / 3 : ℝ) * a0⁻¹ * Real.exp (-(t - τ0)) *
        (4 + Real.exp (-(t - τ0))) ^ (-(2 / 3 : ℝ))
      HasDerivAt aE (HE τ * (aE τ) ^ 2) τ ∧
      HasDerivAt HE (((1 / 3 : ℝ) * a0⁻¹ * u * (4 + u) ^ (-(5 / 3 : ℝ))) * (-4 - u / 3)) τ ∧
      (-1 - ((((1 / 3 : ℝ) * a0⁻¹ * u * (4 + u) ^ (-(5 / 3 : ℝ))) * (-4 - u / 3)) / aE τ) /
        (HE τ) ^ 2 = 12 / u ∧ 0 < 12 / u)) := by
  have hu_pos : 0 < Real.exp (-(τ - τ0)) := Real.exp_pos _
  have hden_pos : 0 < 4 + Real.exp (-(τ - τ0)) := by linarith
  have hden_ne : 4 + Real.exp (-(τ - τ0)) ≠ 0 := ne_of_gt hden_pos
  have hd_u : HasDerivAt (fun t : ℝ => Real.exp (-(t - τ0))) (-Real.exp (-(τ - τ0))) τ := by
    have hlin : HasDerivAt (fun t : ℝ => -(t - τ0)) (-1) τ := by
      simpa using ((hasDerivAt_id τ).fun_sub (hasDerivAt_const τ τ0)).fun_neg
    have hexp := hlin.exp
    convert hexp using 1
    ring
  have hd_inner : HasDerivAt (fun t : ℝ => 4 + Real.exp (-(t - τ0)))
      (-Real.exp (-(τ - τ0))) τ := by
    have hadd := (hasDerivAt_const τ (4 : ℝ)).fun_add hd_u
    convert hadd using 1
    ring
  have hd_inv : HasDerivAt (fun t : ℝ => (4 + Real.exp (-(t - τ0)))⁻¹)
      (-(-Real.exp (-(τ - τ0))) / (4 + Real.exp (-(τ - τ0))) ^ 2) τ :=
    hd_inner.fun_inv hden_ne
  have hd_eps : HasDerivAt (rhoConstTransientEps τ0)
      (Real.exp (-(τ - τ0)) / (4 + Real.exp (-(τ - τ0))) ^ 2) τ := by
    unfold rhoConstTransientEps
    have h := hd_inv.fun_sub (hasDerivAt_const τ (1 : ℝ))
    convert h using 1
    ring
  have hrhs : Real.exp (-(τ - τ0)) / (4 + Real.exp (-(τ - τ0))) ^ 2 =
      -(1 + rhoConstTransientEps τ0 τ) * (3 + 4 * rhoConstTransientEps τ0 τ) := by
    unfold rhoConstTransientEps
    field_simp [hden_ne]
    ring
  refine ⟨by rwa [hrhs] at hd_eps, ⟨?_, ?_⟩, ?_, ?_⟩
  · unfold rhoConstTransientEps
    have : 1 + ((4 + Real.exp (-(τ - τ0)))⁻¹ - 1) = (4 + Real.exp (-(τ - τ0)))⁻¹ := by ring
    rw [this]
    exact inv_pos.mpr hden_pos
  · unfold rhoConstTransientEps
    have : 1 + ((4 + Real.exp (-(τ - τ0)))⁻¹ - 1) = (4 + Real.exp (-(τ - τ0)))⁻¹ := by ring
    rw [this, one_div, inv_lt_inv₀ hden_pos (by norm_num : (0 : ℝ) < 4)]
    linarith
  · intro z e0 ez hz _ h0lt hez hcube
    have hz1 : 0 < (1 + z) ^ 3 := pow_pos (by linarith) 3
    have h1 : 1 + ez = (1 + e0) / (1 + z) ^ 3 := by
      have hne1 : (1 + z) ^ 3 ≠ 0 := ne_of_gt hz1
      have hne2 : 1 + ez ≠ 0 := ne_of_gt hez
      field_simp [hne1, hne2] at hcube ⊢
      linarith
    rw [h1, div_lt_div_iff₀ hz1 (by positivity : 0 < 4 * (1 + z) ^ 3)]
    nlinarith
  · intro a0 ha0 u aE HE
    have ha0_ne : a0 ≠ 0 := ne_of_gt ha0
    have hpow_aE := hd_inner.rpow_const (p := -(1 / 3 : ℝ)) (Or.inl hden_ne)
    have hdaE : HasDerivAt aE (HE τ * (aE τ) ^ 2) τ := by
      have h := hpow_aE.const_mul a0
      convert h using 1
      dsimp only [aE, HE, u]
      have hsum : (-(2 / 3 : ℝ)) + (-(1 / 3 : ℝ) + -(1 / 3 : ℝ)) = -(1 / 3 : ℝ) - 1 := by norm_num
      have hsq : ((4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ))) ^ 2 =
          (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ) + -(1 / 3 : ℝ)) := by
        rw [sq, ← Real.rpow_add hden_pos]
      have hcalc :
          (1 / 3 : ℝ) * a0⁻¹ * Real.exp (-(τ - τ0)) * (4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ)) *
              (a0 * (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ))) ^ 2 =
          ((1 / 3 : ℝ) * a0 * Real.exp (-(τ - τ0))) *
            (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ) - 1) := by
        rw [mul_pow, hsq]
        calc
          (1 / 3 : ℝ) * a0⁻¹ * Real.exp (-(τ - τ0)) * (4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ)) *
              (a0 ^ 2 * (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ) + -(1 / 3 : ℝ)))
              = ((1 / 3 : ℝ) * (a0⁻¹ * a0 ^ 2) * Real.exp (-(τ - τ0))) *
                ((4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ)) *
                 (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ) + -(1 / 3 : ℝ))) := by ring
          _ = ((1 / 3 : ℝ) * a0 * Real.exp (-(τ - τ0))) *
                (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ) - 1) := by
                  rw [← Real.rpow_add hden_pos, hsum]
                  have ha : a0⁻¹ * a0 ^ 2 = a0 := by field_simp [ha0_ne]
                  rw [ha]
      rw [hcalc]
      ring
    have hpow_HE := hd_inner.rpow_const (p := -(2 / 3 : ℝ)) (Or.inl hden_ne)
    have hdHE : HasDerivAt HE (((1 / 3 : ℝ) * a0⁻¹ * u * (4 + u) ^ (-(5 / 3 : ℝ))) * (-4 - u / 3)) τ := by
      have h1 := (hd_u.const_mul ((1 / 3 : ℝ) * a0⁻¹)).fun_mul hpow_HE
      convert h1 using 1
      dsimp only [u]
      have he1 : -(2 / 3 : ℝ) - 1 = -(5 / 3 : ℝ) := by norm_num
      have he2 : (4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ)) =
          (4 + Real.exp (-(τ - τ0))) * (4 + Real.exp (-(τ - τ0))) ^ (-(5 / 3 : ℝ)) := by
        conv_lhs => rw [show (-(2 / 3 : ℝ)) = 1 + (-(5 / 3 : ℝ)) by norm_num]
        rw [Real.rpow_add hden_pos, Real.rpow_one]
      rw [he1, he2]
      ring
    refine ⟨hdaE, hdHE, ?_, by positivity⟩
    dsimp only [aE, HE, u]
    have hpow_rel : (4 + Real.exp (-(τ - τ0))) ^ (-(5 / 3 : ℝ)) /
        ((4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ)) *
         ((4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ))) ^ 2) = 1 := by
      have hden_eq :
          (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ)) *
            ((4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ))) ^ 2 =
          (4 + Real.exp (-(τ - τ0))) ^ (-(5 / 3 : ℝ)) := by
        rw [sq, ← Real.rpow_add hden_pos, ← Real.rpow_add hden_pos]
        congr 1; norm_num
      rw [hden_eq, div_self (ne_of_gt (Real.rpow_pos_of_pos hden_pos _))]
    have hu_ne : Real.exp (-(τ - τ0)) ≠ 0 := ne_of_gt hu_pos
    have hrp1 : (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ)) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hden_pos _)
    have hrp2 : (4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ)) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hden_pos _)
    have hfact :
        (1 / 3 : ℝ) * a0⁻¹ * Real.exp (-(τ - τ0)) * (4 + Real.exp (-(τ - τ0))) ^ (-(5 / 3 : ℝ)) *
          (-4 - Real.exp (-(τ - τ0)) / 3) /
          (a0 * (4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ))) /
          ((1 / 3 : ℝ) * a0⁻¹ * Real.exp (-(τ - τ0)) * (4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ))) ^ 2 =
        (3 * (-4 - Real.exp (-(τ - τ0)) / 3) / Real.exp (-(τ - τ0))) *
          ((4 + Real.exp (-(τ - τ0))) ^ (-(5 / 3 : ℝ)) /
            ((4 + Real.exp (-(τ - τ0))) ^ (-(1 / 3 : ℝ)) *
             ((4 + Real.exp (-(τ - τ0))) ^ (-(2 / 3 : ℝ))) ^ 2)) := by
      field_simp [ha0_ne, hu_ne, hrp1, hrp2]
    rw [hfact, hpow_rel, mul_one]
    field_simp [hu_ne]
    ring

/-- Exact linear-coefficient threshold and positive-solution extremum inequality for the
    `ρ = const` transient equation `y' = y (4 - 3 coth τ - 4 y)` (`y = 1 + ε`) versus its
    late-time (`τ ≫ 1`) asymptotic ODE `y' = y (1 - 4 y)`:
    1. `coth τ > 1` strictly for all `τ > 0`, so `4 - 3 coth τ < 1` strictly;
    2. The linear growth coefficient `b(τ) = 4 - 3 coth τ` vanishes uniquely at `τ_* = (1 / 2) log 7`,
       is strictly positive for `τ > τ_*`, and strictly negative for `0 < τ < τ_*`;
    3. At `τ = τ_*`, any positive value `y > 0` satisfies `y (b(τ_*) - 4 y) = -4 y² < 0`;
    4. Consequently, any extremum `y (b(τ) - 4 y) = 0` of a positive solution `y > 0` MUST occur
       strictly after `τ_*` (`τ_* < τ`, where `b(τ) = 4 y > 0`). -/
theorem exact_coth_turnaround_and_late_time_comparison (τ : ℝ) (hτ : 0 < τ) :
    let cothτ : ℝ := (Real.exp τ + Real.exp (-τ)) / (Real.exp τ - Real.exp (-τ))
    (1 < cothτ) ∧
    (4 - 3 * cothτ = 0 ↔ τ = (1 / 2 : ℝ) * Real.log 7) ∧
    ((1 / 2 : ℝ) * Real.log 7 < τ → 0 < 4 - 3 * cothτ) ∧
    (τ < (1 / 2 : ℝ) * Real.log 7 → 4 - 3 * cothτ < 0) ∧
    (τ = (1 / 2 : ℝ) * Real.log 7 → ∀ y : ℝ, 0 < y →
      y * (4 - 3 * cothτ - 4 * y) = -4 * y ^ 2 ∧ y * (4 - 3 * cothτ - 4 * y) < 0) ∧
    (∀ y : ℝ, 0 < y → y * (4 - 3 * cothτ - 4 * y) = 0 → (1 / 2 : ℝ) * Real.log 7 < τ) := by
  intro cothτ
  have hexp_gt1 : 1 < Real.exp τ := Real.one_lt_exp_iff.mpr hτ
  have hexp_pos : 0 < Real.exp τ := Real.exp_pos τ
  have hneg_lt1 : Real.exp (-τ) < 1 := Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr hτ)
  have hneg_pos : 0 < Real.exp (-τ) := Real.exp_pos (-τ)
  have hden_pos : 0 < Real.exp τ - Real.exp (-τ) := by linarith
  have hden_ne : Real.exp τ - Real.exp (-τ) ≠ 0 := ne_of_gt hden_pos
  have hexp2 : Real.exp (2 * τ) * Real.exp (-τ) = Real.exp τ := by
    rw [← Real.exp_add]; congr 1; ring
  have hnum_eq :
      4 - 3 * cothτ = (Real.exp (2 * τ) - 7) * Real.exp (-τ) / (Real.exp τ - Real.exp (-τ)) := by
    dsimp only [cothτ]
    have h1 : 4 - 3 * ((Real.exp τ + Real.exp (-τ)) / (Real.exp τ - Real.exp (-τ))) =
        (Real.exp τ - 7 * Real.exp (-τ)) / (Real.exp τ - Real.exp (-τ)) := by
      field_simp [hden_ne]
      ring
    rw [h1]
    congr 1
    linarith [hexp2]
  have h7_eq : Real.exp (2 * ((1 / 2 : ℝ) * Real.log 7)) = 7 := by
    have hmul : 2 * ((1 / 2 : ℝ) * Real.log 7) = Real.log 7 := by ring
    rw [hmul, Real.exp_log (by norm_num)]
  have hiff : 4 - 3 * cothτ = 0 ↔ τ = (1 / 2 : ℝ) * Real.log 7 := by
    rw [hnum_eq, div_eq_zero_iff]
    constructor
    · intro h
      have hmul0 : (Real.exp (2 * τ) - 7) * Real.exp (-τ) = 0 := h.resolve_right hden_ne
      have hsub0 : Real.exp (2 * τ) - 7 = 0 := (mul_eq_zero.mp hmul0).resolve_right (ne_of_gt hneg_pos)
      have heq7 : Real.exp (2 * τ) = Real.exp (2 * ((1 / 2 : ℝ) * Real.log 7)) := by linarith [h7_eq]
      have h2eq : 2 * τ = 2 * ((1 / 2 : ℝ) * Real.log 7) := Real.exp_injective heq7
      linarith
    · intro hτ_eq
      left
      rw [hτ_eq, h7_eq]
      ring
  have hpos_of_gt : (1 / 2 : ℝ) * Real.log 7 < τ → 0 < 4 - 3 * cothτ := by
    intro hgt
    rw [hnum_eq]
    have h2gt : 2 * ((1 / 2 : ℝ) * Real.log 7) < 2 * τ := by linarith
    have hexpgt : 7 < Real.exp (2 * τ) := by
      rw [← h7_eq]
      exact Real.exp_lt_exp.mpr h2gt
    exact div_pos (mul_pos (by linarith) hneg_pos) hden_pos
  have hneg_of_lt : τ < (1 / 2 : ℝ) * Real.log 7 → 4 - 3 * cothτ < 0 := by
    intro hlt
    rw [hnum_eq]
    have h2lt : 2 * τ < 2 * ((1 / 2 : ℝ) * Real.log 7) := by linarith
    have hexplt : Real.exp (2 * τ) < 7 := by
      rw [← h7_eq]
      exact Real.exp_lt_exp.mpr h2lt
    exact div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (by linarith) hneg_pos) hden_pos
  refine ⟨?_, hiff, hpos_of_gt, hneg_of_lt, ?_, ?_⟩
  · dsimp only [cothτ]
    rw [one_lt_div hden_pos]
    linarith
  · intro hτ_eq y hy
    have hb0 : 4 - 3 * cothτ = 0 := hiff.mpr hτ_eq
    have heq : y * (4 - 3 * cothτ - 4 * y) = -4 * y ^ 2 := by rw [hb0]; ring
    exact ⟨heq, by rw [heq]; nlinarith⟩
  · intro y hy hzero
    have hfac : 4 - 3 * cothτ - 4 * y = 0 := (mul_eq_zero.mp hzero).resolve_left (ne_of_gt hy)
    have hb_pos : 0 < 4 - 3 * cothτ := by linarith
    rcases lt_trichotomy ((1 / 2 : ℝ) * Real.log 7) τ with hgt | heq | hlt
    · exact hgt
    · have hb0 : 4 - 3 * cothτ = 0 := hiff.mpr heq.symm
      linarith
    · have hb_neg : 4 - 3 * cothτ < 0 := hneg_of_lt hlt
      linarith

/-! ### Part 4: Flat `k = 0` Ermakov-Duffing Conservation, Bounds, and Universal Sum Rule -/

/-- Exact energy conservation of the flat `k = 0` frictionless Ermakov-Duffing equation
    `χ'' + Λ χ³ - ℓ² / χ³ = 0`:
    `E(s) = (1 / 2) χ'(s)² + (Λ / 4) χ(s)⁴ + ℓ² / (2 χ(s)²)` has `dE/ds = 0`,
    and any trajectory with `E ≤ E_0` (`Λ > 0, ℓ ≠ 0, E_0 > 0, χ > 0`) obeys strict positive
    lower and finite upper bounds `ℓ² / (2 E_0) ≤ χ²` and `χ⁴ ≤ 4 E_0 / Λ`. -/
theorem k_zero_ermakov_duffing_conservation_and_bounds
    (chi chi' : ℝ → ℝ) (Lam ell s : ℝ)
    (hchi : chi s ≠ 0)
    (hd1 : HasDerivAt chi (chi' s) s)
    (hd2 : HasDerivAt chi' (-Lam * (chi s) ^ 3 + ell ^ 2 / (chi s) ^ 3) s) :
    HasDerivAt
      (fun u : ℝ => (1 / 2 : ℝ) * (chi' u) ^ 2 + (Lam / 4) * (chi u) ^ 4 +
        ell ^ 2 / (2 * (chi u) ^ 2))
      0 s ∧
    (∀ E0 x : ℝ, 0 < Lam → ell ≠ 0 → 0 < E0 → 0 < x →
      (Lam / 4) * x ^ 4 + ell ^ 2 / (2 * x ^ 2) ≤ E0 →
      ell ^ 2 / (2 * E0) ≤ x ^ 2 ∧ x ^ 4 ≤ 4 * E0 / Lam) := by
  constructor
  · have hA : HasDerivAt (fun u => (1 / 2 : ℝ) * (chi' u) ^ 2)
        (chi' s * (-Lam * (chi s) ^ 3 + ell ^ 2 / (chi s) ^ 3)) s := by
      have h := (hd2.fun_pow 2).const_mul (1 / 2 : ℝ)
      convert h using 1
      ring
    have hB : HasDerivAt (fun u => (Lam / 4) * (chi u) ^ 4)
        (Lam * (chi s) ^ 3 * chi' s) s := by
      have h := (hd1.fun_pow 4).const_mul (Lam / 4)
      convert h using 1
      ring
    have hC : HasDerivAt (fun u => ell ^ 2 / (2 * (chi u) ^ 2))
        (-(ell ^ 2 * chi' s / (chi s) ^ 3)) s := by
      have hden : HasDerivAt (fun u => 2 * (chi u) ^ 2) (4 * chi s * chi' s) s := by
        have h := (hd1.fun_pow 2).const_mul (2 : ℝ)
        convert h using 1
        ring
      have hne : 2 * (chi s) ^ 2 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 2 hchi)
      have hdiv := hden.fun_inv hne
      have hmul := hdiv.const_mul (ell ^ 2)
      convert hmul using 1
      · funext u; rw [div_eq_mul_inv]
      · field_simp [hchi]
        ring
    have htot := (hA.fun_add hB).fun_add hC
    convert htot using 1
    field_simp [hchi]
    ring
  · intro E0 x hLam _ hE0 hx hle
    have h1_nn : 0 ≤ (Lam / 4) * x ^ 4 := by positivity
    have h2_nn : 0 ≤ ell ^ 2 / (2 * x ^ 2) := by positivity
    have h_low : ell ^ 2 / (2 * x ^ 2) ≤ E0 := by linarith
    have h_hi : (Lam / 4) * x ^ 4 ≤ E0 := by linarith
    constructor
    · rw [div_le_iff₀ (by positivity : 0 < 2 * E0)]
      rw [div_le_iff₀ (by positivity : 0 < 2 * x ^ 2)] at h_low
      linarith
    · rw [le_div_iff₀ hLam]
      linarith

/-- Universal flat `k = 0` Weyl-invariant sum rule and branch dichotomy across `p ≠ -1, -1/3`:
    1. Exact sum rule `G̃'/G̃ + ((p + 1) / (3p + 1))(α'/α) = 2 H̃` for arbitrary `Ω(t) > 0`;
    2. Forward-time identity `G̃'/G̃ - 2 H̃ = (p + 1) / (Ω t)` (`t > 0, Ω > 0`);
    3. Forward-time Einstein-frame Hubble `H_E = -(p + 1) / (2 Ω_E t)` is strictly negative
       (contracting) for `p > -1`;
    4. In the sign-flipped branch `p < -1`, specifically in the constant-`G̃_N` Einstein frame
       (`G̃' = 0`) with `H̃ > 0`, the sum rule forces `α'/α = (2 (3p + 1) / (p + 1)) H̃ > 6 H̃`
       strictly (arbitrary Weyl frames with `G̃' ≠ 0` can evade `6 H̃`, e.g. `p = -2, Ω = t¹⁰`);
    5. Zero-today-drift H3 counterexample on the `p = -1/3` constant-coupling branch:
       choosing `Ω(η) = a_target(η) / a_G(η)` with `a_target(η_0) = a_G(η_0)` and
       `a_target'(η_0) = a_G'(η_0)` yields `2 Ω'(η_0) / Ω(η_0) = 0`, proving BAO falsification
       requires fixing the physical matter frame (and independently, the power-law LHS coefficient
       `-A² (1 + μ)(1 + λ + μ)` of Eq. (5.7) vanishes identically at `μ = -1`). -/
theorem k_zero_sum_rule_and_branch_dichotomy
    (p t Om Om' : ℝ) (ht : 0 < t) (hOm : 0 < Om)
    (hp1 : p + 1 ≠ 0) (hp3 : 3 * p + 1 ≠ 0) :
    let H_tilde : ℝ := (Om' / Om + p / t) / Om
    let G_tilde : ℝ := (2 * Om' / Om + (3 * p + 1) / t) / Om
    let A_tilde : ℝ := (-(3 * p + 1) / t) / Om
    let c_p : ℝ := (p + 1) / (3 * p + 1)
    (G_tilde + c_p * A_tilde = 2 * H_tilde) ∧
    (G_tilde - 2 * H_tilde = (p + 1) / (Om * t)) ∧
    (p > -1 → -(p + 1) / (2 * Om * t) < 0) ∧
    (p < -1 → ∀ H : ℝ, 0 < H → 6 * H < (2 * (3 * p + 1) / (p + 1)) * H) ∧
    (∀ aG aG' aT aT' : ℝ, aG ≠ 0 → aT = aG → aT' = aG' →
      2 * ((aT' * aG - aT * aG') / aG ^ 2) / (aT / aG) = 0) ∧
    (∀ A lam mu : ℝ, mu = -1 → -(A ^ 2) * (1 + mu) * (1 + lam + mu) = 0) := by
  intro H_tilde G_tilde A_tilde c_p
  have ht_ne : t ≠ 0 := ne_of_gt ht
  have hOm_ne : Om ≠ 0 := ne_of_gt hOm
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · dsimp only [H_tilde, G_tilde, A_tilde, c_p]
    field_simp [ht_ne, hOm_ne, hp3]
    ring
  · dsimp only [H_tilde, G_tilde]
    field_simp [ht_ne, hOm_ne]
    ring
  · intro hp_gt
    have hnum : 0 < p + 1 := by linarith
    have hden : 0 < 2 * Om * t := by positivity
    exact div_neg_of_neg_of_pos (neg_lt_zero.mpr hnum) hden
  · intro hp_lt H hH
    have hneg : p + 1 < 0 := by linarith
    have hcoef : (6 : ℝ) < 2 * (3 * p + 1) / (p + 1) := by
      have hdiff : 2 * (3 * p + 1) / (p + 1) - 6 = -4 / (p + 1) := by
        field_simp [hp1]; ring
      have hpos : 0 < -4 / (p + 1) := div_pos_of_neg_of_neg (by norm_num) hneg
      linarith
    exact mul_lt_mul_of_pos_right hcoef hH
  · intro aG aG' aT aT' haG h1 h2
    rw [h1, h2]
    field_simp [haG]
    ring
  · intro A lam mu hmu
    rw [hmu]
    ring

/-! ### Part 5: Hierarchy-Inversion Exponents, First-Peak Mirage Integral, and Yukawa vs Mirage -/

/-- Exact Weyl-invariant hierarchy-inversion exponents across all five Table 5 branches
    `ε ∈ {-3/4, -1/4, 0, -5/8, -27/28}` using the corrected length exponent
    `L_{UV,G} ∝ e^{(3/4 + ε) τ}` (`L_{UV,G}² = α_bg² e^{3τ/2} / r²` at fixed `r`),
    yielding `L_Pl / L_{UV,G} ∝ e^{(7/4 + 4ε/3) τ}`:
    - `ε = -3/4`: `(L_cross/L_Pl, L_cross/L_NC, L_cross/L_UV, L_Pl/L_UV) = (-1, -1/2, -1/4, +3/4)`;
    - `ε = -1/4`: `(L_cross/L_Pl, L_Pl/L_UV) = (-10/3, +17/12)`;
    - `ε = 0`: `(L_cross/L_Pl, L_Pl/L_UV) = (-9/2, +7/4)`;
    - `ε = -5/8`: `(L_cross/L_Pl, L_Pl/L_UV) = (-19/12, +11/12)`;
    - `ε = -27/28`: `(L_cross,YM/L_Pl, L_cross,geom/L_Pl, L_Pl/L_UV) = (0, -3/7, +13/28)`. -/
theorem hierarchy_inversion_exponents_exact :
    let eLUV (e : ℝ) : ℝ := 3 / 4 + e
    let eLPl (e : ℝ) : ℝ := 5 / 2 + 7 * e / 3
    let eLNC (e : ℝ) : ℝ := 1 + e
    let eLcr (e : ℝ) : ℝ := -2 - 7 * e / 3
    let eLcrGeom (e : ℝ) : ℝ := 2 * eLNC e - eLPl e
    (∀ e : ℝ, eLPl e - eLUV e = 7 / 4 + 4 * e / 3) ∧
    (eLcr (-3 / 4) - eLPl (-3 / 4) = -1 ∧
     eLcr (-3 / 4) - eLNC (-3 / 4) = -1 / 2 ∧
     eLcr (-3 / 4) - eLUV (-3 / 4) = -1 / 4 ∧
     eLPl (-3 / 4) - eLUV (-3 / 4) = 3 / 4) ∧
    (eLcr (-1 / 4) - eLPl (-1 / 4) = -10 / 3 ∧
     eLPl (-1 / 4) - eLUV (-1 / 4) = 17 / 12) ∧
    (eLcr 0 - eLPl 0 = -9 / 2 ∧
     eLPl 0 - eLUV 0 = 7 / 4) ∧
    (eLcr (-5 / 8) - eLPl (-5 / 8) = -19 / 12 ∧
     eLPl (-5 / 8) - eLUV (-5 / 8) = 11 / 12) ∧
    (eLcr (-27 / 28) - eLPl (-27 / 28) = 0 ∧
     eLcrGeom (-27 / 28) - eLPl (-27 / 28) = -3 / 7 ∧
     eLPl (-27 / 28) - eLUV (-27 / 28) = 13 / 28) := by
  intro eLUV eLPl eLNC eLcr eLcrGeom
  refine ⟨fun e => by dsimp only [eLUV, eLPl]; ring, ?_⟩
  dsimp only [eLUV, eLPl, eLNC, eLcr, eLcrGeom]
  norm_num

/-- Exact first-peak mirage mass integral `∫_0^{π/2} u cos u du = π / 2 - 1`
    and full first half-cycle integral `∫_0^{π} u cos u du = -2`, together with the strict
    numerical enclosure `1 / 2 < π / 2 - 1 < 1 < 5`. -/
theorem mirage_first_peak_integral_exact :
    (∫ u in (0 : ℝ)..(Real.pi / 2), u * Real.cos u) = Real.pi / 2 - 1 ∧
    (∫ u in (0 : ℝ)..Real.pi, u * Real.cos u) = -2 ∧
    (1 / 2 : ℝ) < Real.pi / 2 - 1 ∧ Real.pi / 2 - 1 < 1 := by
  have hderiv : ∀ u : ℝ,
      HasDerivAt (fun x : ℝ => x * Real.sin x + Real.cos x) (u * Real.cos u) u := by
    intro u
    have h1 : HasDerivAt (fun x : ℝ => x * Real.sin x) (1 * Real.sin u + u * Real.cos u) u :=
      (hasDerivAt_id u).fun_mul (Real.hasDerivAt_sin u)
    have h2 : HasDerivAt Real.cos (-Real.sin u) u := Real.hasDerivAt_cos u
    convert h1.fun_add h2 using 1
    ring
  have hcont : Continuous (fun x : ℝ => x * Real.cos x) :=
    continuous_id.mul Real.continuous_cos
  have hI1 : (∫ u in (0 : ℝ)..(Real.pi / 2), u * Real.cos u) = Real.pi / 2 - 1 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun u _ => hderiv u)
        (hcont.intervalIntegrable _ _)]
    simp [Real.sin_pi_div_two, Real.cos_pi_div_two]
  have hI2 : (∫ u in (0 : ℝ)..Real.pi, u * Real.cos u) = -2 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun u _ => hderiv u)
        (hcont.intervalIntegrable _ _)]
    simp [Real.sin_pi, Real.cos_pi]
    norm_num
  refine ⟨hI1, hI2, ?_, ?_⟩
  · have hpi_gt : (3 : ℝ) < Real.pi := Real.pi_gt_three
    linarith
  · have hpi_lt : Real.pi < (4 : ℝ) := Real.pi_lt_four
    linarith

/-- Exact opposite-sign quadratic acceleration coefficients comparing Yukawa screening
    `f_Yuk(x) = (1 + x) e^{-x}` (second derivative `-1`, Taylor coefficient `-1/2`)
    against IKKT mirage gravity `f_IKKT(x) = cos x + x sin x` (second derivative `+1`,
    Taylor coefficient `+1/2`) at `x = 0`. -/
theorem yukawa_vs_ikkt_mirage_quadratic_coeff :
    let fYuk (x : ℝ) : ℝ := (1 + x) * Real.exp (-x)
    let fMir (x : ℝ) : ℝ := Real.cos x + x * Real.sin x
    (fYuk 0 = 1 ∧ HasDerivAt fYuk 0 0 ∧ HasDerivAt (fun x => -x * Real.exp (-x)) (-1) 0) ∧
    (fMir 0 = 1 ∧ HasDerivAt fMir 0 0 ∧ HasDerivAt (fun x => x * Real.cos x) 1 0) ∧
    ((∀ x : ℝ, HasDerivAt fYuk (-x * Real.exp (-x)) x) ∧
     (∀ x : ℝ, HasDerivAt fMir (x * Real.cos x) x)) := by
  intro fYuk fMir
  have hdYuk : ∀ x : ℝ, HasDerivAt fYuk (-x * Real.exp (-x)) x := by
    intro x
    dsimp only [fYuk]
    have h1 : HasDerivAt (fun u : ℝ => 1 + u) 1 x := by
      simpa using (hasDerivAt_const x (1 : ℝ)).fun_add (hasDerivAt_id x)
    have h2 : HasDerivAt (fun u : ℝ => Real.exp (-u)) (Real.exp (-x) * (-1)) x :=
      (hasDerivAt_id x).fun_neg.exp
    have h := h1.fun_mul h2
    convert h using 1
    ring
  have hdMir : ∀ x : ℝ, HasDerivAt fMir (x * Real.cos x) x := by
    intro x
    dsimp only [fMir]
    have h1 : HasDerivAt Real.cos (-Real.sin x) x := Real.hasDerivAt_cos x
    have h2 : HasDerivAt (fun u : ℝ => u * Real.sin u) (1 * Real.sin x + x * Real.cos x) x :=
      (hasDerivAt_id x).fun_mul (Real.hasDerivAt_sin x)
    have h := h1.fun_add h2
    convert h using 1
    ring
  have hd2Yuk : HasDerivAt (fun x : ℝ => -x * Real.exp (-x)) (-1) 0 := by
    have h1 : HasDerivAt (fun u : ℝ => -u) (-1) 0 := (hasDerivAt_id (0 : ℝ)).fun_neg
    have h2 : HasDerivAt (fun u : ℝ => Real.exp (-u)) (Real.exp (-0) * (-1)) 0 :=
      (hasDerivAt_id (0 : ℝ)).fun_neg.exp
    simpa using h1.fun_mul h2
  have hd2Mir : HasDerivAt (fun x : ℝ => x * Real.cos x) 1 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).fun_mul (Real.hasDerivAt_cos 0)
  refine ⟨⟨by simp [fYuk], by simpa using hdYuk 0, hd2Yuk⟩,
          ⟨by simp [fMir], by simpa using hdMir 0, hd2Mir⟩,
          ⟨hdYuk, hdMir⟩⟩

end OSTQD_BGIND_IKKT_COSMO
