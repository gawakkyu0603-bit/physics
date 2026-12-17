import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Real.Hyperreal
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

/-!
# OSTQD_P12.NonstandardTrichotomyLoeb

Machine-checked algebraic, real-analytic, and nonstandard (`ℝ*`) foundations for the
16-supercharge SU(N) BFSS quadrupole sum rule, all-N Yukawa cancellation, Phase III
logarithmic ceiling, exact 3-phase trichotomy, one-way Matsubara collapse detector,
and 2-atom Loeb UV S-integrability defect witness:
1. Exact Virial and Spin(9) quadrupole 3rd sum rule identities (`p = (4/3)u - y - (1/3)Ω²x`,
   `c_3 = (9p + Ω²x)/2 - u = 5u - (9/2)y - Ω²x` with exact minus sign) and all-N uniform
   Yukawa `d = N^2 - 1` cancellation bound `|y| ≤ √(32 λ x / 9)`.
2. Unconditional Phase III all-N logarithmic ceiling in `ℝ`:
   `w ≤ c₀ + (3/2) T log(1 + 2w/Ω²) → w ≤ 2 c₀ + 2 C(T) + 3 T log(1 + Ω⁻²)`
   with `C(T) = (6 T log(6 T) - 6 T + 1) / 4 ≥ 0`, refuting polynomial blow-up.
3. Exact mutually exclusive and exhaustive 3-phase trichotomy in `ℝ*`, Phase I massless
   Virial and quadrupole standard-part closure, sharp one-way detector theorem,
   Phase II intermediate runaway witness `(Ω = ε, x = ω)`, and converse failure witness.
4. Exact hyperreal 2-atom Loeb UV S-integrability defect witness (`Δ_UV = 1/2`, `0 < mk p`,
   `stdPart Σ_n = (1/4)/(1/2 + ω_n²) + 1/2`).
-/

namespace OSTQD_P12.NonstandardTrichotomyLoeb

open Hyperreal ArchimedeanClass

-- ============================================================================
-- Section 0: Helper Lemmas for Nonstandard Valuation (`ArchimedeanClass`)
-- ============================================================================

private lemma mk_le_mk_of_nonneg_le {a b : ℝ*} (ha : 0 ≤ a) (hab : a ≤ b) :
    ArchimedeanClass.mk b ≤ ArchimedeanClass.mk a := by
  have hb : 0 ≤ b := ha.trans hab
  exact ⟨1, by simpa [abs_of_nonneg ha, abs_of_nonneg hb] using hab⟩

private lemma ac_add_pos_of_pos_nonneg {a b : ArchimedeanClass ℝ*} (ha : 0 < a) (hb : 0 ≤ b) :
    0 < a + b :=
  ha.trans_le (by simpa using add_le_add (le_refl a) hb)

private lemma ac_add_pos_of_nonneg_pos {a b : ArchimedeanClass ℝ*} (ha : 0 ≤ a) (hb : 0 < b) :
    0 < a + b :=
  hb.trans_le (by simpa using add_le_add ha (le_refl b))

private lemma ac_add_neg_of_le_neg {a b : ArchimedeanClass ℝ*} (ha : a ≤ 0) (hb : b < 0) :
    a + b < 0 :=
  (add_le_add ha (le_refl b)).trans_lt (by simpa using hb)

private lemma mk_rat_zero (q : ℚ) (hq : q ≠ 0) :
    ArchimedeanClass.mk (q : ℝ*) = 0 :=
  ArchimedeanClass.mk_ratCast hq

-- ============================================================================
-- Section 1: Exact Virial, Quadrupole 3rd Sum Rule & All-N Yukawa Cancellation
-- ============================================================================

/-- Virial momentum per bosonic mode `p = (4/3)u - y - (1/3) Ω² x`. -/
noncomputable def virialMomentum (u y om x : ℝ) : ℝ :=
  (4 / 3 : ℝ) * u - y - (1 / 3 : ℝ) * om ^ 2 * x

/-- Spin(9)-singlet quadrupole 3rd sum rule `c_3(Q_12) = (9p + Ω²x)/2 - u`. -/
noncomputable def quadrupoleC3 (u p om x : ℝ) : ℝ :=
  (9 * p + om ^ 2 * x) / 2 - u

/-- Exact algebraic Virial and quadrupole 3rd sum rule identities, plus all-N
    `d = N^2 - 1` cancellation yielding `|y| ≤ √(32 λ x / 9)` uniformly for all `N ≥ 2`. -/
theorem virial_quadrupole_c3_and_all_N_yukawa_cancellation :
    -- (a) Exact Virial energy-momentum identity & quadrupole c_3 exact minus sign
    (∀ (u v y p om x : ℝ),
      u = p / 2 + v + y + om ^ 2 * x / 2 →
      p - 4 * v - y - om ^ 2 * x = 0 →
      p = virialMomentum u y om x ∧
      quadrupoleC3 u p om x = 5 * u - (9 / 2 : ℝ) * y - om ^ 2 * x) ∧
    -- (b) All-N uniform Yukawa cancellation (d = N^2 - 1 and N cancel identically)
    (∀ (N : ℕ) (lam x y : ℝ),
      2 ≤ N → 0 ≤ lam → 0 ≤ x →
      let d : ℝ := (N : ℝ) ^ 2 - 1
      let trMtM : ℝ := (lam / (N : ℝ)) * 16 * (2 * (N : ℝ)) * (9 * d * x)
      |y| ≤ Real.sqrt (d * trMtM) / (9 * d) →
      |y| ≤ Real.sqrt (32 * lam * x / 9)) := by
  constructor
  · intro u v y p om x hu hvir
    have hp : p = virialMomentum u y om x := by
      unfold virialMomentum
      linarith
    have hc3 : quadrupoleC3 u p om x = 5 * u - (9 / 2 : ℝ) * y - om ^ 2 * x := by
      unfold quadrupoleC3
      rw [hp]
      unfold virialMomentum
      ring
    exact ⟨hp, hc3⟩
  · intro N lam x y hN hlam hx d trMtM hy
    have hN_pos : (0 : ℝ) < (N : ℝ) := by exact_mod_cast (lt_of_lt_of_le (by decide : 0 < 2) hN)
    have hd_pos : 0 < d := by
      dsimp only [d]
      have hN2 : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
      nlinarith
    have htr : trMtM = 288 * lam * d * x := by
      dsimp only [trMtM]
      field_simp [hN_pos.ne']
      ring
    have hsq : Real.sqrt (d * trMtM) / (9 * d) = Real.sqrt (32 * lam * x / 9) := by
      rw [htr]
      have hprod : d * (288 * lam * d * x) = (9 * d) ^ 2 * (32 * lam * x / 9) := by ring
      rw [hprod, Real.sqrt_mul (sq_nonneg (9 * d)), Real.sqrt_sq (by linarith)]
      field_simp [hd_pos.ne']
    rwa [hsq] at hy

/-- Exact isotropic Gaussian trial energy per bosonic mode `e_0(a) = (a + Ω²/a)/4 + λ/a²`. -/
noncomputable def gaussianTrialEnergy (om lam a : ℝ) : ℝ :=
  (a + om ^ 2 / a) / 4 + lam / a ^ 2

/-- Exact stationarity condition and certified numerical upper bound for `gaussianTrialEnergy`:
    (a) Exact derivative `e_0'(a) = (a^3 - Ω² a - 8 λ) / (4 a^3)` for every `a > 0`;
    (b) `e_0'(a) = 0 ↔ a^3 - Ω² a = 8 λ`;
    (c) Certified evaluation at `Ω = λ = 1, a = 217/100`: `e_0(1, 1, 217/100) < 9 / 10`. -/
theorem gaussian_trial_stationarity_and_positivity :
    (∀ (om lam a : ℝ), 0 < a →
      HasDerivAt (gaussianTrialEnergy om lam) ((a ^ 3 - om ^ 2 * a - 8 * lam) / (4 * a ^ 3)) a) ∧
    (∀ (om lam a : ℝ), 0 < a →
      ((a ^ 3 - om ^ 2 * a - 8 * lam) / (4 * a ^ 3) = 0 ↔ a ^ 3 - om ^ 2 * a = 8 * lam)) ∧
    (gaussianTrialEnergy 1 1 (217 / 100 : ℝ) < (9 / 10 : ℝ)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro om lam a ha
    have ha0 : a ≠ 0 := ha.ne'
    have hd1 : HasDerivAt (fun x : ℝ => x + om ^ 2 / x) (1 - om ^ 2 / a ^ 2) a := by
      have hinv : HasDerivAt (fun x : ℝ => om ^ 2 / x) (-(om ^ 2) / a ^ 2) a := by
        have h := (hasDerivAt_inv ha0).const_mul (om ^ 2)
        simpa [div_eq_mul_inv, mul_neg, neg_div] using h
      have hadd : HasDerivAt (fun x : ℝ => x + om ^ 2 / x) (1 + -(om ^ 2) / a ^ 2) a :=
        (hasDerivAt_id a).add hinv
      convert hadd using 1
      ring
    have hd2 : HasDerivAt (fun x : ℝ => (x + om ^ 2 / x) / 4) ((1 - om ^ 2 / a ^ 2) / 4) a :=
      hd1.div_const 4
    have hd3 : HasDerivAt (fun x : ℝ => lam / x ^ 2) (-(2 * lam) / a ^ 3) a := by
      have hsq : HasDerivAt (fun x : ℝ => x ^ 2) (2 * a) a := by simpa using hasDerivAt_pow 2 a
      have hdiv := (hasDerivAt_const a lam).div hsq (pow_ne_zero 2 ha0)
      convert hdiv using 1
      field_simp [ha0]
      ring
    have hsum : HasDerivAt (gaussianTrialEnergy om lam)
        (((1 - om ^ 2 / a ^ 2) / 4) + (-(2 * lam) / a ^ 3)) a := by
      show HasDerivAt (fun x : ℝ => (x + om ^ 2 / x) / 4 + lam / x ^ 2) _ a
      exact hd2.add hd3
    convert hsum using 1
    field_simp [ha0]
    ring
  · intro om lam a ha
    have hden : (4 * a ^ 3 : ℝ) ≠ 0 := by positivity
    rw [div_eq_zero_iff]
    constructor
    · intro h
      rcases h with hnum | hzero
      · linarith
      · exact absurd hzero hden
    · intro h
      left; linarith
  · unfold gaussianTrialEnergy
    norm_num

/-- Explicit all-N uniform constant `c_0(e_0, λ, T) = 2 e_0 + √(2λ) + T ((16/9) log 2 + 1 - log(3/(4T)))`. -/
noncomputable def yukawaExplicitC0 (e0 lam T : ℝ) : ℝ :=
  2 * e0 + Real.sqrt (2 * lam) + T * ((16 / 9 : ℝ) * Real.log 2 + 1 - Real.log (3 / (4 * T)))

/-- Exact all-N decoupling theorem: any `(u, x)` obeying the implicit 16F Gibbs-entropy
    inequality `u ≤ e_0 + T ((8/9) log 2 + 1 + (1/2) log(x ((4/3) u + √(32 λ x / 9))))`
    satisfies the explicit logarithmic ceiling `u ≤ c_0(e_0, λ, T) + (3/2) T log(1 + x)`. -/
theorem yukawa_implicit_to_explicit_log_bound (e0 lam T x u : ℝ)
    (hT : 0 < T) (hlam : 0 ≤ lam) (hx : 0 < x) (hu : 0 ≤ u)
    (hpos_sum : 0 < u + Real.sqrt (2 * lam))
    (himp : u ≤ e0 + T * ((8 / 9 : ℝ) * Real.log 2 + 1 +
      (1 / 2 : ℝ) * Real.log (x * ((4 / 3 : ℝ) * u + Real.sqrt (32 * lam * x / 9))))) :
    u ≤ yukawaExplicitC0 e0 lam T + (3 / 2 : ℝ) * T * Real.log (1 + x) := by
  have h1x_pos : 0 < 1 + x := by linarith
  have hsqrt1x_ge1 : 1 ≤ Real.sqrt (1 + x) :=
    calc (1 : ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
      _ ≤ Real.sqrt (1 + x) := Real.sqrt_le_sqrt (by linarith)
  have hsqrtx_le : Real.sqrt x ≤ Real.sqrt (1 + x) := Real.sqrt_le_sqrt (by linarith)
  have hyuk_eq : Real.sqrt (32 * lam * x / 9) = (4 / 3 : ℝ) * Real.sqrt (2 * lam) * Real.sqrt x := by
    have hprod : 32 * lam * x / 9 = (4 / 3 : ℝ) ^ 2 * (2 * lam) * x := by ring
    rw [hprod, Real.sqrt_mul (mul_nonneg (sq_nonneg (4 / 3)) (by linarith)),
      Real.sqrt_mul (sq_nonneg (4 / 3)), Real.sqrt_sq (by norm_num)]
  have harg_pos : 0 < x * ((4 / 3 : ℝ) * u + Real.sqrt (32 * lam * x / 9)) := by
    rw [hyuk_eq]
    have hlin : 0 < (4 / 3 : ℝ) * u + (4 / 3 : ℝ) * Real.sqrt (2 * lam) * Real.sqrt x := by
      rcases lt_or_eq_of_le hu with hu_pos | hu0
      · have : 0 ≤ (4 / 3 : ℝ) * Real.sqrt (2 * lam) * Real.sqrt x := by positivity
        linarith
      · have hsq_pos : 0 < Real.sqrt (2 * lam) := by linarith
        rw [← hu0, mul_zero, zero_add]
        exact mul_pos (mul_pos (by norm_num) hsq_pos) (Real.sqrt_pos.mpr hx)
    exact mul_pos hx hlin
  set S : ℝ := u + Real.sqrt (2 * lam)
  have harg_le : x * ((4 / 3 : ℝ) * u + Real.sqrt (32 * lam * x / 9)) ≤
      (4 / 3 : ℝ) * ((1 + x) * Real.sqrt (1 + x)) * S := by
    rw [hyuk_eq]
    have hinner : u + Real.sqrt (2 * lam) * Real.sqrt x ≤ S * Real.sqrt (1 + x) := by
      dsimp only [S]
      have h1 : u ≤ u * Real.sqrt (1 + x) := le_mul_of_one_le_right hu hsqrt1x_ge1
      have h2 : Real.sqrt (2 * lam) * Real.sqrt x ≤ Real.sqrt (2 * lam) * Real.sqrt (1 + x) :=
        mul_le_mul_of_nonneg_left hsqrtx_le (Real.sqrt_nonneg _)
      linarith
    have hx_le : x ≤ 1 + x := by linarith
    have hmul1 : (4 / 3 : ℝ) * u + (4 / 3 : ℝ) * Real.sqrt (2 * lam) * Real.sqrt x ≤
        (4 / 3 : ℝ) * (S * Real.sqrt (1 + x)) := by linarith
    calc x * ((4 / 3 : ℝ) * u + (4 / 3 : ℝ) * Real.sqrt (2 * lam) * Real.sqrt x)
        ≤ (1 + x) * ((4 / 3 : ℝ) * (S * Real.sqrt (1 + x))) := by
            exact mul_le_mul hx_le hmul1 (by positivity) h1x_pos.le
      _ = (4 / 3 : ℝ) * ((1 + x) * Real.sqrt (1 + x)) * S := by ring
  have hlog_arg : Real.log (x * ((4 / 3 : ℝ) * u + Real.sqrt (32 * lam * x / 9))) ≤
      Real.log (4 / 3 : ℝ) + (3 / 2 : ℝ) * Real.log (1 + x) + Real.log S := by
    have hrhs_pos : 0 < (4 / 3 : ℝ) * ((1 + x) * Real.sqrt (1 + x)) * S := by positivity
    calc Real.log (x * ((4 / 3 : ℝ) * u + Real.sqrt (32 * lam * x / 9)))
        ≤ Real.log ((4 / 3 : ℝ) * ((1 + x) * Real.sqrt (1 + x)) * S) :=
            Real.log_le_log harg_pos harg_le
      _ = Real.log ((4 / 3 : ℝ) * ((1 + x) * Real.sqrt (1 + x))) + Real.log S :=
            Real.log_mul (by positivity) hpos_sum.ne'
      _ = Real.log (4 / 3 : ℝ) + Real.log ((1 + x) * Real.sqrt (1 + x)) + Real.log S := by
            rw [Real.log_mul (by norm_num) (by positivity)]
      _ = Real.log (4 / 3 : ℝ) + (Real.log (1 + x) + Real.log (Real.sqrt (1 + x))) + Real.log S := by
            rw [Real.log_mul h1x_pos.ne' (Real.sqrt_pos.mpr h1x_pos).ne']
      _ = Real.log (4 / 3 : ℝ) + (3 / 2 : ℝ) * Real.log (1 + x) + Real.log S := by
            rw [Real.log_sqrt h1x_pos.le]; ring
  have hlogS : Real.log S ≤ S / T - 1 + Real.log T := by
    have h := Real.log_le_sub_one_of_pos (div_pos hpos_sum hT)
    rw [Real.log_div hpos_sum.ne' hT.ne'] at h
    linarith
  have hlog43T : Real.log (4 / 3 : ℝ) + Real.log T = -Real.log (3 / (4 * T)) := by
    have h1 : Real.log (4 / 3 : ℝ) + Real.log T = Real.log ((4 / 3 : ℝ) * T) :=
      (Real.log_mul (by norm_num) hT.ne').symm
    have h2 : (4 / 3 : ℝ) * T = (3 / (4 * T))⁻¹ := by field_simp [hT.ne']
    rw [h1, h2, Real.log_inv]
  have hlog_tot : Real.log (x * ((4 / 3 : ℝ) * u + Real.sqrt (32 * lam * x / 9))) ≤
      -Real.log (3 / (4 * T)) + (3 / 2 : ℝ) * Real.log (1 + x) + S / T - 1 := by
    linarith [hlog_arg, hlogS, hlog43T]
  have hT2 : 0 ≤ T * (1 / 2 : ℝ) := by linarith
  have hmul_T := mul_le_mul_of_nonneg_left hlog_tot hT2
  have hST : T * (1 / 2 : ℝ) * (S / T) = S / 2 := by field_simp [hT.ne']
  have hstep : u ≤ e0 + T * ((8 / 9 : ℝ) * Real.log 2 + 1) +
      T * (1 / 2 : ℝ) * (-Real.log (3 / (4 * T)) + (3 / 2 : ℝ) * Real.log (1 + x) + S / T - 1) := by
    linarith [himp, hmul_T]
  unfold yukawaExplicitC0
  dsimp only [S] at hstep hST
  linarith [hstep, hST]

-- ============================================================================
-- Section 2: Unconditional Phase III All-N Logarithmic Ceiling in `ℝ`
-- ============================================================================

/-- Exact Legendre constant `C(T) = (6T log(6T) - 6T + 1) / 4 ≥ 0` bounding
    `(3/2) T log(1 + 2w) ≤ (1/2) w + C(T)` unconditionally for all `w ≥ 0, T > 0`. -/
noncomputable def phaseThreeLegendreConst (T : ℝ) : ℝ :=
  (6 * T * Real.log (6 * T) - 6 * T + 1) / 4

/-- Unconditional Phase III logarithmic ceiling: any state obeying SUSY positivity `w ≤ u`
    and the all-N logarithmic bound `u ≤ c₀ + (3/2) T log(1 + 2w / Ω²)` satisfies
    `w ≤ 2 c₀ + 2 C(T) + 3 T log(1 + Ω⁻²)` uniformly in `N`, ruling out polynomial blow-up. -/
theorem phase_three_logarithmic_ceiling (T c0 om w : ℝ)
    (hT : 0 < T) (hom : 0 < om) (hw : 0 ≤ w)
    (hbound : w ≤ c0 + (3 / 2 : ℝ) * T * Real.log (1 + 2 * w / om ^ 2)) :
    0 ≤ phaseThreeLegendreConst T ∧
    (3 / 2 : ℝ) * T * Real.log (1 + 2 * w) ≤ w / 2 + phaseThreeLegendreConst T ∧
    w ≤ 2 * c0 + 2 * phaseThreeLegendreConst T + 3 * T * Real.log (1 + (om ^ 2)⁻¹) := by
  have h6T : 0 < 6 * T := by linarith
  have hC_nn : 0 ≤ phaseThreeLegendreConst T := by
    unfold phaseThreeLegendreConst
    have hinv_pos : 0 < (6 * T)⁻¹ := inv_pos.mpr h6T
    have hlog := Real.log_le_sub_one_of_pos hinv_pos
    rw [Real.log_inv] at hlog
    -- -log(6T) ≤ (6T)⁻¹ - 1  =>  6T * (-log(6T)) ≤ 1 - 6T
    have hmul := mul_le_mul_of_nonneg_left hlog h6T.le
    have hmul_rhs : 6 * T * ((6 * T)⁻¹ - 1) = 1 - 6 * T := by
      field_simp [h6T.ne']
    rw [hmul_rhs] at hmul
    linarith
  have h1w_pos : 0 < 1 + 2 * w := by linarith
  have hleg : (3 / 2 : ℝ) * T * Real.log (1 + 2 * w) ≤ w / 2 + phaseThreeLegendreConst T := by
    unfold phaseThreeLegendreConst
    have hratio_pos : 0 < (1 + 2 * w) / (6 * T) := div_pos h1w_pos h6T
    have hlog := Real.log_le_sub_one_of_pos hratio_pos
    rw [Real.log_div h1w_pos.ne' h6T.ne'] at hlog
    have h32T : 0 < (3 / 2 : ℝ) * T := by linarith
    have hmul := mul_le_mul_of_nonneg_left hlog h32T.le
    have hrhs : (3 / 2 : ℝ) * T * ((1 + 2 * w) / (6 * T) - 1) =
        (1 + 2 * w) / 4 - (3 / 2 : ℝ) * T := by
      field_simp [hT.ne']
      ring
    rw [hrhs] at hmul
    linarith
  have hom2_pos : 0 < om ^ 2 := sq_pos_of_pos hom
  have hprod_le : 1 + 2 * w / om ^ 2 ≤ (1 + 2 * w) * (1 + (om ^ 2)⁻¹) := by
    have hdiff : (1 + 2 * w) * (1 + (om ^ 2)⁻¹) - (1 + 2 * w / om ^ 2) = 2 * w + (om ^ 2)⁻¹ := by
      rw [div_eq_mul_inv]
      ring
    have hnn : 0 ≤ 2 * w + (om ^ 2)⁻¹ := add_nonneg (by linarith) (inv_nonneg.mpr hom2_pos.le)
    linarith
  have hlog_split : Real.log (1 + 2 * w / om ^ 2) ≤
      Real.log (1 + 2 * w) + Real.log (1 + (om ^ 2)⁻¹) := by
    have h1 : 0 < 1 + 2 * w / om ^ 2 := by positivity
    have h2 : 0 < 1 + (om ^ 2)⁻¹ := by positivity
    calc Real.log (1 + 2 * w / om ^ 2)
        ≤ Real.log ((1 + 2 * w) * (1 + (om ^ 2)⁻¹)) := Real.log_le_log h1 hprod_le
      _ = Real.log (1 + 2 * w) + Real.log (1 + (om ^ 2)⁻¹) := Real.log_mul h1w_pos.ne' h2.ne'
  have h32T_nn : 0 ≤ (3 / 2 : ℝ) * T := by linarith
  have hstep : w ≤ c0 + (w / 2 + phaseThreeLegendreConst T) +
      (3 / 2 : ℝ) * T * Real.log (1 + (om ^ 2)⁻¹) := by
    have hmul := mul_le_mul_of_nonneg_left hlog_split h32T_nn
    linarith
  refine ⟨hC_nn, hleg, by linarith⟩

-- ============================================================================
-- Section 3: Nonstandard 3-Phase Trichotomy, Closure & One-Way Detector in `ℝ*`
-- ============================================================================

/-- Classification of a nonstandard `(Ω, x)` pair into the 3 mutually exclusive phases:
    - `phaseI`: `0 ≤ mk x` (finite coordinate variance, massless closure)
    - `phaseII`: `mk x < 0 ∧ 0 < mk (Ω² x)` (intermediate flat-direction runaway with vanishing regulator energy)
    - `phaseIII`: `mk (Ω² x) ≤ 0` (hard Virial runaway with non-infinitesimal regulator energy). -/
inductive NonstandardPhase where
  | phaseI
  | phaseII
  | phaseIII
  deriving DecidableEq

/-- Exact mutually exclusive and exhaustive 3-phase trichotomy in `ℝ*` for infinitesimal
    regulator `0 < mk Ω` and positive coordinate variance `0 < x`. -/
theorem nonstandard_three_phase_trichotomy (om x : ℝ*) (hom : 0 < ArchimedeanClass.mk om) :
    -- Exhaustiveness
    ((0 ≤ ArchimedeanClass.mk x) ∨
     (ArchimedeanClass.mk x < 0 ∧ 0 < ArchimedeanClass.mk (om ^ 2 * x)) ∨
     (ArchimedeanClass.mk (om ^ 2 * x) ≤ 0)) ∧
    -- Mutual exclusivity (Phase I excludes Phase II and III; Phase II excludes Phase III)
    (0 ≤ ArchimedeanClass.mk x → 0 < ArchimedeanClass.mk (om ^ 2 * x)) ∧
    (ArchimedeanClass.mk (om ^ 2 * x) ≤ 0 → ArchimedeanClass.mk x < 0) := by
  have hom2_pos : 0 < ArchimedeanClass.mk (om ^ 2) := by
    rw [ArchimedeanClass.mk_pow, two_nsmul]
    exact ac_add_pos_of_pos_nonneg hom hom.le
  have hI_imp : 0 ≤ ArchimedeanClass.mk x → 0 < ArchimedeanClass.mk (om ^ 2 * x) := by
    intro hx
    rw [ArchimedeanClass.mk_mul]
    exact ac_add_pos_of_pos_nonneg hom2_pos hx
  have hIII_imp : ArchimedeanClass.mk (om ^ 2 * x) ≤ 0 → ArchimedeanClass.mk x < 0 := by
    intro hwx
    by_contra hx
    push Not at hx
    exact not_lt_of_ge hwx (hI_imp hx)
  refine ⟨?_, hI_imp, hIII_imp⟩
  by_cases hx : 0 ≤ ArchimedeanClass.mk x
  · exact Or.inl hx
  · push Not at hx
    by_cases hwx : 0 < ArchimedeanClass.mk (om ^ 2 * x)
    · exact Or.inr (Or.inl ⟨hx, hwx⟩)
    · push Not at hwx
      exact Or.inr (Or.inr hwx)

/-- Phase I massless Virial and quadrupole standard-part closure in `ℝ*`:
    whenever `0 < mk Ω` and `0 ≤ mk x`, the harmonic regulator term `w = (1/2) Ω² x`
    is strictly infinitesimal (`0 < mk w ∧ stdPart w = 0`), and the standard parts of
    the Virial momentum and quadrupole `c_3` close cleanly to their massless limits. -/
theorem phase_one_massless_closure (om x u y : ℝ*)
    (hom : 0 < ArchimedeanClass.mk om)
    (hx : 0 ≤ ArchimedeanClass.mk x)
    (hu : 0 ≤ ArchimedeanClass.mk u)
    (hy : 0 ≤ ArchimedeanClass.mk y) :
    let w : ℝ* := (1 / 2 : ℝ*) * om ^ 2 * x
    let p : ℝ* := (4 / 3 : ℝ*) * u - y - (1 / 3 : ℝ*) * om ^ 2 * x
    let c3 : ℝ* := 5 * u - (9 / 2 : ℝ*) * y - om ^ 2 * x
    0 < ArchimedeanClass.mk w ∧
    ArchimedeanClass.stdPart w = 0 ∧
    ArchimedeanClass.stdPart p = (4 / 3 : ℝ) * ArchimedeanClass.stdPart u - ArchimedeanClass.stdPart y ∧
    ArchimedeanClass.stdPart c3 = 5 * ArchimedeanClass.stdPart u - (9 / 2 : ℝ) * ArchimedeanClass.stdPart y := by
  intro w p c3
  have hom2x_pos : 0 < ArchimedeanClass.mk (om ^ 2 * x) :=
    (nonstandard_three_phase_trichotomy om x hom).2.1 hx
  have h12_mk : ArchimedeanClass.mk (1 / 2 : ℝ*) = 0 := by
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this]; exact mk_rat_zero (1 / 2) (by norm_num)
  have h13_mk : ArchimedeanClass.mk (1 / 3 : ℝ*) = 0 := by
    have : (1 / 3 : ℝ*) = ((1 / 3 : ℚ) : ℝ*) := by norm_num
    rw [this]; exact mk_rat_zero (1 / 3) (by norm_num)
  have h43_mk : ArchimedeanClass.mk (4 / 3 : ℝ*) = 0 := by
    have : (4 / 3 : ℝ*) = ((4 / 3 : ℚ) : ℝ*) := by norm_num
    rw [this]; exact mk_rat_zero (4 / 3) (by norm_num)
  have h92_mk : ArchimedeanClass.mk (9 / 2 : ℝ*) = 0 := by
    have : (9 / 2 : ℝ*) = ((9 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this]; exact mk_rat_zero (9 / 2) (by norm_num)
  have h5_mk : ArchimedeanClass.mk (5 : ℝ*) = 0 := ArchimedeanClass.mk_ofNat (n := 5)
  have hw_pos : 0 < ArchimedeanClass.mk w := by
    have hre : w = (1 / 2 : ℝ*) * (om ^ 2 * x) := by dsimp only [w]; ring
    rw [hre, ArchimedeanClass.mk_mul, h12_mk, zero_add]
    exact hom2x_pos
  have hw_std : ArchimedeanClass.stdPart w = 0 :=
    ArchimedeanClass.stdPart_eq_zero.mpr hw_pos.ne'
  have h13w_pos : 0 < ArchimedeanClass.mk ((1 / 3 : ℝ*) * om ^ 2 * x) := by
    have hre : (1 / 3 : ℝ*) * om ^ 2 * x = (1 / 3 : ℝ*) * (om ^ 2 * x) := by ring
    rw [hre, ArchimedeanClass.mk_mul, h13_mk, zero_add]
    exact hom2x_pos
  have hp_std : ArchimedeanClass.stdPart p =
      (4 / 3 : ℝ) * ArchimedeanClass.stdPart u - ArchimedeanClass.stdPart y := by
    dsimp only [p]
    rw [ArchimedeanClass.stdPart_sub_eq_left h13w_pos]
    have h43u : 0 ≤ ArchimedeanClass.mk ((4 / 3 : ℝ*) * u) := by
      rw [ArchimedeanClass.mk_mul, h43_mk, zero_add]; exact hu
    rw [ArchimedeanClass.stdPart_sub h43u hy, ArchimedeanClass.stdPart_mul h43_mk.ge hu]
    have h43s : ArchimedeanClass.stdPart (4 / 3 : ℝ*) = (4 / 3 : ℝ) := by
      have : (4 / 3 : ℝ*) = ((4 / 3 : ℚ) : ℝ*) := by norm_num
      rw [this, ArchimedeanClass.stdPart_ratCast]; norm_num
    rw [h43s]
  have hc3_std : ArchimedeanClass.stdPart c3 =
      5 * ArchimedeanClass.stdPart u - (9 / 2 : ℝ) * ArchimedeanClass.stdPart y := by
    dsimp only [c3]
    rw [ArchimedeanClass.stdPart_sub_eq_left hom2x_pos]
    have h5u : 0 ≤ ArchimedeanClass.mk (5 * u) := by
      rw [ArchimedeanClass.mk_mul, h5_mk, zero_add]; exact hu
    have h92y : 0 ≤ ArchimedeanClass.mk ((9 / 2 : ℝ*) * y) := by
      rw [ArchimedeanClass.mk_mul, h92_mk, zero_add]; exact hy
    rw [ArchimedeanClass.stdPart_sub h5u h92y,
      ArchimedeanClass.stdPart_mul h5_mk.ge hu,
      ArchimedeanClass.stdPart_mul h92_mk.ge hy]
    have h5s : ArchimedeanClass.stdPart (5 : ℝ*) = 5 := ArchimedeanClass.stdPart_ofNat 5
    have h92s : ArchimedeanClass.stdPart (9 / 2 : ℝ*) = (9 / 2 : ℝ) := by
      have : (9 / 2 : ℝ*) = ((9 / 2 : ℚ) : ℝ*) := by norm_num
      rw [this, ArchimedeanClass.stdPart_ratCast]; norm_num
    rw [h5s, h92s]
  exact ⟨hw_pos, hw_std, hp_std, hc3_std⟩

/-- Sharp one-way Matsubara collapse detector in `ℝ*`, together with the explicit
    Phase II intermediate runaway witness `(Ω = ε, x = ω)` and the explicit finite-`x`
    converse failure witness (`0 ≤ mk x ∧ 0 < mk δ₁`). -/
theorem sharp_one_way_detector_and_witnesses :
    -- (a) One-way implication: appreciable positive δ_1 forces mk δ_1 = 0 (excluding junk-0) and finite x (Phase I)
    (∀ (x r delta1 c_scale C_eff : ℝ*),
      0 < x → 0 ≤ r → 0 ≤ delta1 → 0 < c_scale →
      ArchimedeanClass.mk c_scale = 0 →
      0 ≤ ArchimedeanClass.mk C_eff →
      r ^ 2 * x ≤ C_eff →
      delta1 ≤ r / (r + c_scale) →
      0 < ArchimedeanClass.stdPart delta1 →
      ArchimedeanClass.mk delta1 = 0 ∧ 0 ≤ ArchimedeanClass.mk x) ∧
    -- (b) Phase II intermediate runaway witness: (Ω = ε, x = ω) has infinite x yet infinitesimal w = (1/2) ε
    (let om : ℝ* := ε
     let x : ℝ* := ω
     let w : ℝ* := (1 / 2 : ℝ*) * om ^ 2 * x
     ArchimedeanClass.mk x < 0 ∧
     w = (1 / 2 : ℝ*) * ε ∧
     0 < ArchimedeanClass.mk w ∧
     ArchimedeanClass.stdPart w = 0) ∧
    -- (c) Converse failure witness: finite x = 1 with IR-collapsed spectral scale y = ε gives infinitesimal δ_1
    (let x : ℝ* := 1
     let y_ir : ℝ* := ε
     let c_scale : ℝ* := 1
     let delta1 : ℝ* := y_ir / (y_ir + c_scale)
     0 ≤ ArchimedeanClass.mk x ∧
     0 < ArchimedeanClass.mk delta1 ∧
     ArchimedeanClass.stdPart delta1 = 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro x r delta1 c_scale C_eff hx hr hd1 hc hmk_c hmk_C hdecay hdet hstd_pos
    have hmk_d1_zero : ArchimedeanClass.mk delta1 = 0 := by
      by_contra hne
      have hstd0 : ArchimedeanClass.stdPart delta1 = 0 :=
        ArchimedeanClass.stdPart_eq_zero.mpr hne
      linarith
    refine ⟨hmk_d1_zero, ?_⟩
    by_contra hx_inf
    push Not at hx_inf
    have hr2x_nn : 0 ≤ r ^ 2 * x := mul_nonneg (sq_nonneg r) hx.le
    have hmk_le : ArchimedeanClass.mk C_eff ≤ ArchimedeanClass.mk (r ^ 2 * x) :=
      mk_le_mk_of_nonneg_le hr2x_nn hdecay
    rw [ArchimedeanClass.mk_mul, ArchimedeanClass.mk_pow] at hmk_le
    have hr_pos : 0 < ArchimedeanClass.mk r := by
      by_contra hr_np
      push Not at hr_np
      have h2r : 2 • ArchimedeanClass.mk r ≤ 0 := by
        rw [two_nsmul]; exact add_nonpos hr_np hr_np
      have hneg : 2 • ArchimedeanClass.mk r + ArchimedeanClass.mk x < 0 :=
        ac_add_neg_of_le_neg h2r hx_inf
      exact not_lt_of_ge (hmk_C.trans hmk_le) hneg
    have hfrac_le : r / (r + c_scale) ≤ r / c_scale := by
      exact div_le_div_of_nonneg_left hr hc (by linarith)
    have hd1_le : delta1 ≤ r / c_scale := hdet.trans hfrac_le
    have hmk_rc : 0 < ArchimedeanClass.mk (r / c_scale) := by
      rw [ArchimedeanClass.mk_div, hmk_c, sub_zero]
      exact hr_pos
    have hmk_d1_pos : 0 < ArchimedeanClass.mk delta1 :=
      hmk_rc.trans_le (mk_le_mk_of_nonneg_le hd1 hd1_le)
    have hstd0 : ArchimedeanClass.stdPart delta1 = 0 :=
      ArchimedeanClass.stdPart_eq_zero.mpr hmk_d1_pos.ne'
    linarith
  · intro om x w
    have hwo : ε * ω = 1 := Hyperreal.epsilon_mul_omega
    have hw_eq : w = (1 / 2 : ℝ*) * ε := by
      dsimp only [w, om, x]
      calc (1 / 2 : ℝ*) * ε ^ 2 * ω = (1 / 2 : ℝ*) * ε * (ε * ω) := by ring
        _ = (1 / 2 : ℝ*) * ε * 1 := by rw [hwo]
        _ = (1 / 2 : ℝ*) * ε := by ring
    have h12_mk : ArchimedeanClass.mk (1 / 2 : ℝ*) = 0 := by
      have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
      rw [this]; exact mk_rat_zero (1 / 2) (by norm_num)
    have hw_pos : 0 < ArchimedeanClass.mk w := by
      rw [hw_eq, ArchimedeanClass.mk_mul, h12_mk, zero_add]
      exact Hyperreal.archimedeanClassMk_epsilon_pos
    exact ⟨Hyperreal.archimedeanClassMk_omega_neg, hw_eq, hw_pos,
      ArchimedeanClass.stdPart_eq_zero.mpr hw_pos.ne'⟩
  · intro x y_ir c_scale delta1
    have hε_pos : (0 : ℝ*) < ε := Hyperreal.epsilon_pos
    have hd1_nn : 0 ≤ delta1 := div_nonneg hε_pos.le (by linarith)
    have hd1_le : delta1 ≤ ε := by
      dsimp only [delta1, y_ir, c_scale]
      rw [div_le_iff₀ (by linarith : (0 : ℝ*) < ε + 1)]
      nlinarith
    have hd1_pos : 0 < ArchimedeanClass.mk delta1 :=
      Hyperreal.archimedeanClassMk_epsilon_pos.trans_le (mk_le_mk_of_nonneg_le hd1_nn hd1_le)
    exact ⟨ArchimedeanClass.mk_one.ge, hd1_pos, ArchimedeanClass.stdPart_eq_zero.mpr hd1_pos.ne'⟩

-- ============================================================================
-- Section 4: Exact Hyperreal 2-Atom Loeb UV S-Integrability Defect Witness
-- ============================================================================

/-- Exact hyperreal 2-atom Loeb UV S-integrability defect witness:
    for `*P_y = (1 - p) δ_{1/2} + p δ_{ω²}` with `p = (1/2)/(ω² - 1/2)`:
    (a) `0 < p`, `0 < mk p`, and `stdPart p = 0` (infinitesimal UV atom weight);
    (b) exact total first moment `(1 - p)(1/2) + p ω² = 1`, while the Loeb pushforward
        moment is `1/2`, producing exact UV defect `Δ_UV = 1/2 > 0`;
    (c) for every standard Matsubara frequency squared `w2 ≥ 0`, the UV-stable
        Matsubara observable `Σ_n` is finite with exact standard part
        `stdPart Σ_n = (1/4)/(1/2 + w2) + 1/2`. -/
theorem loeb_two_atom_uv_defect_witness (w2 : ℝ) (hw2 : 0 ≤ w2) :
    let p : ℝ* := (1 / 2 : ℝ*) / (ω ^ 2 - 1 / 2)
    let total_m1 : ℝ* := (1 - p) * (1 / 2 : ℝ*) + p * ω ^ 2
    let sigma_n : ℝ* :=
      (1 - p) * ((1 / 4 : ℝ*) / ((1 / 2 : ℝ*) + (w2 : ℝ*))) +
      p * (ω ^ 4 / (ω ^ 2 + (w2 : ℝ*)))
    0 < p ∧
    0 < ArchimedeanClass.mk p ∧
    ArchimedeanClass.stdPart p = 0 ∧
    total_m1 = 1 ∧
    ArchimedeanClass.stdPart total_m1 - (1 / 2 : ℝ) = (1 / 2 : ℝ) ∧
    0 ≤ ArchimedeanClass.mk sigma_n ∧
    ArchimedeanClass.stdPart sigma_n = (1 / 4 : ℝ) / ((1 / 2 : ℝ) + w2) + (1 / 2 : ℝ) := by
  intro p total_m1 sigma_n
  have hω_gt_1 : (1 : ℝ*) < ω := Hyperreal.coe_lt_omega 1
  have hω2_gt_1 : (1 : ℝ*) < ω ^ 2 := by nlinarith
  have hden_pos : (0 : ℝ*) < ω ^ 2 - 1 / 2 := by linarith
  have hp_pos_val : 0 < p := div_pos (by norm_num) hden_pos
  have hwo : ε * ω = 1 := Hyperreal.epsilon_mul_omega
  have hε2_pos : 0 < ArchimedeanClass.mk (ε ^ 2) := by
    rw [ArchimedeanClass.mk_pow, two_nsmul]
    exact ac_add_pos_of_pos_nonneg Hyperreal.archimedeanClassMk_epsilon_pos Hyperreal.archimedeanClassMk_epsilon_pos.le
  have h12_mk : ArchimedeanClass.mk (1 / 2 : ℝ*) = 0 := by
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this]; exact mk_rat_zero (1 / 2) (by norm_num)
  have h14_mk : ArchimedeanClass.mk (1 / 4 : ℝ*) = 0 := by
    have : (1 / 4 : ℝ*) = ((1 / 4 : ℚ) : ℝ*) := by norm_num
    rw [this]; exact mk_rat_zero (1 / 4) (by norm_num)
  -- p <= ε^2 because (1/2) <= ε^2 * (ω^2 - 1/2) = 1 - (1/2) ε^2
  have hε_lt_half : ε < (1 / 2 : ℝ*) := Hyperreal.epsilon_lt_of_pos (by norm_num : (0 : ℝ) < 1 / 2)
  have hε_pos : (0 : ℝ*) < ε := Hyperreal.epsilon_pos
  have hp_le_ε2 : p ≤ ε ^ 2 := by
    dsimp only [p]
    rw [div_le_iff₀ hden_pos]
    have hmul : ε ^ 2 * (ω ^ 2 - 1 / 2) = 1 - (1 / 2 : ℝ*) * ε ^ 2 := by
      calc ε ^ 2 * (ω ^ 2 - 1 / 2) = (ε * ω) ^ 2 - (1 / 2 : ℝ*) * ε ^ 2 := by ring
        _ = 1 ^ 2 - (1 / 2 : ℝ*) * ε ^ 2 := by rw [hwo]
        _ = 1 - (1 / 2 : ℝ*) * ε ^ 2 := by ring
    rw [hmul]
    nlinarith
  have hp_mk_pos : 0 < ArchimedeanClass.mk p :=
    hε2_pos.trans_le (mk_le_mk_of_nonneg_le hp_pos_val.le hp_le_ε2)
  have hp_std : ArchimedeanClass.stdPart p = 0 :=
    ArchimedeanClass.stdPart_eq_zero.mpr hp_mk_pos.ne'
  have hm1_eq : total_m1 = 1 := by
    dsimp only [total_m1, p]
    have hrew : (1 - (1 / 2 : ℝ*) / (ω ^ 2 - 1 / 2)) * (1 / 2 : ℝ*) +
        (1 / 2 : ℝ*) / (ω ^ 2 - 1 / 2) * ω ^ 2 =
        (1 / 2 : ℝ*) + ((1 / 2 : ℝ*) / (ω ^ 2 - 1 / 2)) * (ω ^ 2 - 1 / 2) := by ring
    rw [hrew, div_mul_cancel₀ _ hden_pos.ne']
    norm_num
  have hdefect : ArchimedeanClass.stdPart total_m1 - (1 / 2 : ℝ) = (1 / 2 : ℝ) := by
    rw [hm1_eq, ArchimedeanClass.stdPart_one]
    norm_num
  -- Rewrite the two pieces of sigma_n cleanly to extract standard parts
  set A : ℝ* := (1 - p) * ((1 / 4 : ℝ*) / ((1 / 2 : ℝ*) + (w2 : ℝ*)))
  set B : ℝ* := p * (ω ^ 4 / (ω ^ 2 + (w2 : ℝ*)))
  have hhalf_w2_pos : (0 : ℝ) < (1 / 2 : ℝ) + w2 := by linarith
  have hcoeff_coe : ((1 / 4 : ℝ*) / ((1 / 2 : ℝ*) + (w2 : ℝ*))) =
      (((1 / 4 : ℝ) / ((1 / 2 : ℝ) + w2) : ℝ) : ℝ*) := by
    push_cast; rfl
  have hA_mk : 0 ≤ ArchimedeanClass.mk A := by
    dsimp only [A]
    rw [ArchimedeanClass.mk_mul, hcoeff_coe]
    have h1p_std : ArchimedeanClass.stdPart (1 - p) = 1 := by
      rw [ArchimedeanClass.stdPart_sub_eq_left hp_mk_pos, ArchimedeanClass.stdPart_one]
    have h1p_mk : ArchimedeanClass.mk (1 - p) = 0 := by
      by_contra hne
      have := ArchimedeanClass.stdPart_eq_zero.mpr hne
      linarith
    rw [h1p_mk, zero_add]
    exact Hyperreal.archimedeanClassMk_coe_nonneg _
  have hA_std : ArchimedeanClass.stdPart A = (1 / 4 : ℝ) / ((1 / 2 : ℝ) + w2) := by
    dsimp only [A]
    have h1p_std : ArchimedeanClass.stdPart (1 - p) = 1 := by
      rw [ArchimedeanClass.stdPart_sub_eq_left hp_mk_pos, ArchimedeanClass.stdPart_one]
    have h1p_mk : 0 ≤ ArchimedeanClass.mk (1 - p) := by
      by_contra hlt
      push Not at hlt
      have := ArchimedeanClass.stdPart_eq_zero.mpr hlt.ne
      linarith
    rw [hcoeff_coe, ArchimedeanClass.stdPart_mul h1p_mk (Hyperreal.archimedeanClassMk_coe_nonneg _),
      h1p_std, Hyperreal.stdPart_coe, one_mul]
  -- Simplify B = (1/2) / ((1 - (1/2) ε^2) * (1 + w2 * ε^2))
  have hD1_pos : (0 : ℝ*) < 1 - (1 / 2 : ℝ*) * ε ^ 2 := by nlinarith
  have hD2_pos : (0 : ℝ*) < 1 + (w2 : ℝ*) * ε ^ 2 := by
    have hw2_h : (0 : ℝ*) ≤ (w2 : ℝ*) := Hyperreal.coe_nonneg.mpr hw2
    nlinarith [sq_nonneg ε]
  have hω2w_pos : (0 : ℝ*) < ω ^ 2 + (w2 : ℝ*) := by
    have hw2_h : (0 : ℝ*) ≤ (w2 : ℝ*) := Hyperreal.coe_nonneg.mpr hw2
    linarith
  have hB_eq : B = (1 / 2 : ℝ*) / ((1 - (1 / 2 : ℝ*) * ε ^ 2) * (1 + (w2 : ℝ*) * ε ^ 2)) := by
    dsimp only [B, p]
    have hprod_den : (ω ^ 2 - 1 / 2) * (ω ^ 2 + (w2 : ℝ*)) =
        ω ^ 4 * ((1 - (1 / 2 : ℝ*) * ε ^ 2) * (1 + (w2 : ℝ*) * ε ^ 2)) := by
      have h1 : ω ^ 2 * (1 - (1 / 2 : ℝ*) * ε ^ 2) = ω ^ 2 - 1 / 2 := by
        calc ω ^ 2 * (1 - (1 / 2 : ℝ*) * ε ^ 2)
            = ω ^ 2 - (1 / 2 : ℝ*) * (ε * ω) ^ 2 := by ring
          _ = ω ^ 2 - (1 / 2 : ℝ*) * 1 ^ 2 := by rw [hwo]
          _ = ω ^ 2 - 1 / 2 := by ring
      have h2 : ω ^ 2 * (1 + (w2 : ℝ*) * ε ^ 2) = ω ^ 2 + (w2 : ℝ*) := by
        calc ω ^ 2 * (1 + (w2 : ℝ*) * ε ^ 2)
            = ω ^ 2 + (w2 : ℝ*) * (ε * ω) ^ 2 := by ring
          _ = ω ^ 2 + (w2 : ℝ*) * 1 ^ 2 := by rw [hwo]
          _ = ω ^ 2 + (w2 : ℝ*) := by ring
      calc (ω ^ 2 - 1 / 2) * (ω ^ 2 + (w2 : ℝ*))
          = (ω ^ 2 * (1 - (1 / 2 : ℝ*) * ε ^ 2)) * (ω ^ 2 * (1 + (w2 : ℝ*) * ε ^ 2)) := by
              rw [h1, h2]
        _ = ω ^ 4 * ((1 - (1 / 2 : ℝ*) * ε ^ 2) * (1 + (w2 : ℝ*) * ε ^ 2)) := by ring
    have hω4_ne : (ω ^ 4 : ℝ*) ≠ 0 := pow_ne_zero 4 Hyperreal.omega_ne_zero
    calc (1 / 2 : ℝ*) / (ω ^ 2 - 1 / 2) * (ω ^ 4 / (ω ^ 2 + (w2 : ℝ*)))
        = ((1 / 2 : ℝ*) * ω ^ 4) / ((ω ^ 2 - 1 / 2) * (ω ^ 2 + (w2 : ℝ*))) := by
            rw [div_mul_div_comm]
      _ = (ω ^ 4 * (1 / 2 : ℝ*)) / (ω ^ 4 * ((1 - (1 / 2 : ℝ*) * ε ^ 2) * (1 + (w2 : ℝ*) * ε ^ 2))) := by
            rw [hprod_den, mul_comm (1 / 2 : ℝ*) (ω ^ 4)]
      _ = (1 / 2 : ℝ*) / ((1 - (1 / 2 : ℝ*) * ε ^ 2) * (1 + (w2 : ℝ*) * ε ^ 2)) :=
            mul_div_mul_left _ _ hω4_ne
  have h12ε2_pos : 0 < ArchimedeanClass.mk ((1 / 2 : ℝ*) * ε ^ 2) := by
    rw [ArchimedeanClass.mk_mul, h12_mk, zero_add]; exact hε2_pos
  have hw2ε2_pos : 0 < ArchimedeanClass.mk ((w2 : ℝ*) * ε ^ 2) := by
    rw [ArchimedeanClass.mk_mul]
    exact ac_add_pos_of_nonneg_pos (Hyperreal.archimedeanClassMk_coe_nonneg w2) hε2_pos
  have hD1_std : ArchimedeanClass.stdPart (1 - (1 / 2 : ℝ*) * ε ^ 2) = 1 := by
    rw [ArchimedeanClass.stdPart_sub_eq_left h12ε2_pos, ArchimedeanClass.stdPart_one]
  have hD2_std : ArchimedeanClass.stdPart (1 + (w2 : ℝ*) * ε ^ 2) = 1 := by
    rw [ArchimedeanClass.stdPart_add_eq_left hw2ε2_pos, ArchimedeanClass.stdPart_one]
  have hD1_mk : ArchimedeanClass.mk (1 - (1 / 2 : ℝ*) * ε ^ 2) = 0 := by
    by_contra hne
    have := ArchimedeanClass.stdPart_eq_zero.mpr hne
    linarith
  have hD2_mk : ArchimedeanClass.mk (1 + (w2 : ℝ*) * ε ^ 2) = 0 := by
    by_contra hne
    have := ArchimedeanClass.stdPart_eq_zero.mpr hne
    linarith
  set Dprod : ℝ* := (1 - (1 / 2 : ℝ*) * ε ^ 2) * (1 + (w2 : ℝ*) * ε ^ 2)
  have hDprod_mk : ArchimedeanClass.mk Dprod = 0 := by
    dsimp only [Dprod]; rw [ArchimedeanClass.mk_mul, hD1_mk, hD2_mk, add_zero]
  have hDprod_std : ArchimedeanClass.stdPart Dprod = 1 := by
    dsimp only [Dprod]
    rw [ArchimedeanClass.stdPart_mul hD1_mk.ge hD2_mk.ge, hD1_std, hD2_std, one_mul]
  have hB_mk : ArchimedeanClass.mk B = 0 := by
    rw [hB_eq, ArchimedeanClass.mk_div, h12_mk, hDprod_mk, sub_zero]
  have hB_std : ArchimedeanClass.stdPart B = (1 / 2 : ℝ) := by
    rw [hB_eq, ArchimedeanClass.stdPart_div h12_mk.ge (by rw [hDprod_mk, neg_zero]), hDprod_std, div_one]
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this, ArchimedeanClass.stdPart_ratCast]
    norm_num
  have hsig_mk : 0 ≤ ArchimedeanClass.mk sigma_n := by
    have : sigma_n = A + B := rfl
    rw [this]
    exact le_trans (le_min hA_mk hB_mk.ge) (ArchimedeanClass.min_le_mk_add A B)
  have hsig_std : ArchimedeanClass.stdPart sigma_n =
      (1 / 4 : ℝ) / ((1 / 2 : ℝ) + w2) + (1 / 2 : ℝ) := by
    have : sigma_n = A + B := rfl
    rw [this, ArchimedeanClass.stdPart_add hA_mk hB_mk.ge, hA_std, hB_std]
  exact ⟨hp_pos_val, hp_mk_pos, hp_std, hm1_eq, hdefect, hsig_mk, hsig_std⟩

end OSTQD_P12.NonstandardTrichotomyLoeb
