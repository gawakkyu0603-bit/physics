import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Analysis.Real.Hyperreal
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic

/-!
# OSTQD_P12.HyperfiniteFoliation

Machine-checked nonstandard (`ℝ*`) foundations for simultaneous hyperfinite foliation
separation during dynamic black hole evaporation:
1. Simultaneous hyperfinite separation theorem in `ℝ*`: global Bures divergence
   (`mk (L_glob^2) < 0`), global fidelity vanishing (`0 < mk F_glob ∧ stdPart F_glob = 0`),
   local diamond indistinguishability (`0 < mk D_O ∧ stdPart D_O = 0`,
   `0 < mk (1 - F_O) ∧ stdPart F_O = 1`), dynamical MLSI-DV tracking convergence
   (`0 < mk D_track ∧ stdPart D_track = 0`), and automatic Donsker-Varadhan interior
   domain margin satisfaction (`r_dot / α_sec < δ`) for every standard `δ > 0`.
2. Non-vacuity witness at `(M_dec = ω^4, M_O = ω, Δβ = ε)`.
3. Three sharp nonstandard failure counterexamples: gapped freeze-out (`v_- = ε^4`),
   critical specific-heat blow-up (`v_+ = ω^4`), and cross-barrier partial-deconfinement
   MLSI collapse (`α_glob = ε^2`).
4. Ultrafilter independence theorem: standard sequential convergence (`Tendsto f atTop`)
   fixes the ultralimit across every nonprincipal ultrafilter `U : Ultrafilter ℕ` and
   determines the exact `ArchimedeanClass` and `stdPart` of `Hyperreal.ofSeq f`.
-/

namespace OSTQD_P12.HyperfiniteFoliation

open Filter Topology Hyperreal ArchimedeanClass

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

private lemma ac_add_neg_of_le_neg {a b : ArchimedeanClass ℝ*} (ha : a ≤ 0) (hb : b < 0) :
    a + b < 0 :=
  (add_le_add ha (le_refl b)).trans_lt (by simpa using hb)

private lemma ac_neg_mk_pos_of_neg {x : ℝ*} (hx : ArchimedeanClass.mk x < 0) :
    0 < -ArchimedeanClass.mk x := by
  have hx0 : x ≠ 0 := by
    intro h0
    rw [h0, ArchimedeanClass.mk_zero] at hx
    exact not_lt_of_ge le_top hx
  by_contra h
  push Not at h
  have hsum : ArchimedeanClass.mk x + -ArchimedeanClass.mk x < 0 :=
    (add_le_add (le_refl (ArchimedeanClass.mk x)) h).trans_lt (by simpa using hx)
  rw [← ArchimedeanClass.mk_inv, ← ArchimedeanClass.mk_mul, mul_inv_cancel₀ hx0,
    ArchimedeanClass.mk_one] at hsum
  exact lt_irrefl 0 hsum

private lemma mk_pos_of_two_nsmul_pos {c : ArchimedeanClass ℝ*} (h : 0 < 2 • c) : 0 < c := by
  by_contra hc
  push Not at hc
  have h2 : 2 • c ≤ 0 := by
    rw [two_nsmul]
    exact add_nonpos hc hc
  exact not_lt_of_ge h2 h

private lemma ac_nsmul_neg_of_neg {n : ℕ} (hn : 0 < n) {a : ArchimedeanClass ℝ*} (ha : a < 0) :
    n • a < 0 := by
  induction n with
  | zero => exact absurd hn (lt_irrefl 0)
  | succ k ih =>
      rcases Nat.eq_zero_or_pos k with rfl | hk
      · simpa using ha
      · rw [add_nsmul, one_nsmul]
        exact ac_add_neg_of_le_neg (ih hk).le ha

private lemma ac_nsmul_pos_of_pos {n : ℕ} (hn : 0 < n) {a : ArchimedeanClass ℝ*} (ha : 0 < a) :
    0 < n • a := by
  induction n with
  | zero => exact absurd hn (lt_irrefl 0)
  | succ k ih =>
      rcases Nat.eq_zero_or_pos k with rfl | hk
      · simpa using ha
      · rw [add_nsmul, one_nsmul]
        exact ac_add_pos_of_pos_nonneg (ih hk) ha.le

-- ============================================================================
-- Section 1: Simultaneous Hyperfinite Foliation Separation Theorem in `ℝ*`
-- ============================================================================

/-- Bundled hyperfinite evaporation-foliation parameters and observables in `ℝ*`. -/
structure FoliationRegime where
  M_dec : ℝ*
  M_O : ℝ*
  dBeta : ℝ*
  v_minus : ℝ*
  v_plus : ℝ*
  gamma_evap : ℝ*
  alpha_sec : ℝ*
  L_glob : ℝ*
  F_glob : ℝ*
  D_O : ℝ*
  F_O : ℝ*
  D_track : ℝ*

/-- Simultaneous hyperfinite foliation separation theorem in `ℝ*`.
    Whenever the global separation scale `M_dec * dBeta^2` is infinite (`mk < 0`),
    the local diamond scale `M_O * dBeta^2` is infinitesimal (`0 < mk`), the core size
    `M_dec` is infinite (`mk < 0`), and the thermodynamic/dissipative rates
    `(v_minus, v_plus, gamma_evap, alpha_sec)` are appreciable finite (`mk = 0`),
    global orthogonality, local diamond compatibility, dynamical MLSI-DV tracking,
    and automatic DV interior domain margin hold simultaneously. -/
theorem hyperfinite_simultaneous_foliation_separation
    (R : FoliationRegime)
    (hMdec_pos : 0 < R.M_dec) (_hMO_pos : 0 < R.M_O) (_hdB_pos : 0 < R.dBeta)
    (hvm_pos : 0 < R.v_minus) (_hvp_pos : 0 < R.v_plus)
    (hgam_pos : 0 < R.gamma_evap) (halp_pos : 0 < R.alpha_sec)
    -- Appreciable finite intensive bounds & sector MLSI rate
    (hvm_fin : ArchimedeanClass.mk R.v_minus = 0)
    (hvp_fin : ArchimedeanClass.mk R.v_plus = 0)
    (hgam_fin : ArchimedeanClass.mk R.gamma_evap = 0)
    (halp_fin : ArchimedeanClass.mk R.alpha_sec = 0)
    -- Scale separation hypotheses in `ℝ*`
    (hglob_inf : ArchimedeanClass.mk (R.M_dec * R.dBeta ^ 2) < 0)
    (hloc_inf : 0 < ArchimedeanClass.mk (R.M_O * R.dBeta ^ 2))
    (hMdec_inf : ArchimedeanClass.mk R.M_dec < 0)
    -- Algebraic operational bounds from Bures length, fidelity, Pinsker/Fuchs-van de Graaf, MLSI-DV
    (hL_lb : (1 / 4 : ℝ*) * R.v_minus * R.M_dec * R.dBeta ^ 2 ≤ R.L_glob ^ 2)
    (hFg_nn : 0 ≤ R.F_glob)
    (hFg_ub : R.F_glob ≤ 4 / (R.v_minus * R.M_dec * R.dBeta ^ 2))
    (hDO_nn : 0 ≤ R.D_O)
    (hDO_ub : R.D_O ≤ (1 / 2 : ℝ*) * R.v_plus * R.M_O * R.dBeta ^ 2)
    (_hFO_ub : R.F_O ≤ 1)
    (hFO_lb : (1 - R.F_O) ^ 2 ≤ R.v_plus * R.M_O * R.dBeta ^ 2)
    (hDt_nn : 0 ≤ R.D_track)
    (hDt_ub : R.D_track ≤ R.v_plus * R.gamma_evap ^ 2 / (2 * R.alpha_sec ^ 2 * R.M_dec)) :
    -- (1) Global Bures length squared is genuinely infinite
    ArchimedeanClass.mk (R.L_glob ^ 2) < 0 ∧
    -- (2) Global fidelity is genuinely infinitesimal with standard part 0
    (0 < ArchimedeanClass.mk R.F_glob ∧ ArchimedeanClass.stdPart R.F_glob = 0) ∧
    -- (3) Local diamond relative entropy is genuinely infinitesimal with standard part 0
    (0 < ArchimedeanClass.mk R.D_O ∧ ArchimedeanClass.stdPart R.D_O = 0) ∧
    -- (4) Local diamond fidelity is infinitesimally close to 1 with standard part 1
    (0 < ArchimedeanClass.mk (1 - R.F_O) ∧ ArchimedeanClass.stdPart R.F_O = 1) ∧
    -- (5) Dynamical MLSI-DV tracking lag is genuinely infinitesimal with standard part 0
    (0 < ArchimedeanClass.mk R.D_track ∧ ArchimedeanClass.stdPart R.D_track = 0) ∧
    -- (6) Automatic positive-infinitesimal DV interior domain margin for every standard δ > 0
    (0 < (R.gamma_evap / R.M_dec) / R.alpha_sec ∧
      0 < ArchimedeanClass.mk ((R.gamma_evap / R.M_dec) / R.alpha_sec) ∧
      ∀ δ : ℝ, 0 < δ → (R.gamma_evap / R.M_dec) / R.alpha_sec < (δ : ℝ*)) := by
  have h14_mk : ArchimedeanClass.mk ((1 / 4 : ℝ*)) = 0 := by
    have : (1 / 4 : ℝ*) = ((1 / 4 : ℚ) : ℝ*) := by norm_num
    rw [this]
    exact ArchimedeanClass.mk_ratCast (by norm_num)
  have h12_mk : ArchimedeanClass.mk ((1 / 2 : ℝ*)) = 0 := by
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this]
    exact ArchimedeanClass.mk_ratCast (by norm_num)
  have h4_mk : ArchimedeanClass.mk (4 : ℝ*) = 0 := ArchimedeanClass.mk_ofNat (n := 4)
  have h2_mk : ArchimedeanClass.mk (2 : ℝ*) = 0 := ArchimedeanClass.mk_ofNat (n := 2)
  -- (1) Global Bures length squared is infinite
  have hL_inf : ArchimedeanClass.mk (R.L_glob ^ 2) < 0 := by
    have hlb_nn : 0 ≤ (1 / 4 : ℝ*) * R.v_minus * R.M_dec * R.dBeta ^ 2 := by
      have : (0 : ℝ*) ≤ 1 / 4 := by norm_num
      exact mul_nonneg (mul_nonneg (mul_nonneg this hvm_pos.le) hMdec_pos.le) (sq_nonneg R.dBeta)
    have hmk_lb : ArchimedeanClass.mk ((1 / 4 : ℝ*) * R.v_minus * R.M_dec * R.dBeta ^ 2) < 0 := by
      have hre : (1 / 4 : ℝ*) * R.v_minus * R.M_dec * R.dBeta ^ 2 =
          ((1 / 4 : ℝ*) * R.v_minus) * (R.M_dec * R.dBeta ^ 2) := by ring
      rw [hre, ArchimedeanClass.mk_mul, ArchimedeanClass.mk_mul, h14_mk, hvm_fin, zero_add, zero_add]
      exact hglob_inf
    exact (mk_le_mk_of_nonneg_le hlb_nn hL_lb).trans_lt hmk_lb
  -- (2) Global fidelity is genuinely infinitesimal
  have hFg_pos : 0 < ArchimedeanClass.mk R.F_glob := by
    have hmk_ub : 0 < ArchimedeanClass.mk (4 / (R.v_minus * R.M_dec * R.dBeta ^ 2)) := by
      have hre : R.v_minus * R.M_dec * R.dBeta ^ 2 = R.v_minus * (R.M_dec * R.dBeta ^ 2) := by ring
      rw [hre, ArchimedeanClass.mk_div, h4_mk, ArchimedeanClass.mk_mul, hvm_fin, zero_add, zero_sub]
      exact ac_neg_mk_pos_of_neg hglob_inf
    exact hmk_ub.trans_le (mk_le_mk_of_nonneg_le hFg_nn hFg_ub)
  have hFg_std : ArchimedeanClass.stdPart R.F_glob = 0 :=
    ArchimedeanClass.stdPart_eq_zero.mpr hFg_pos.ne'
  -- (3) Local diamond relative entropy is genuinely infinitesimal
  have hDO_pos : 0 < ArchimedeanClass.mk R.D_O := by
    have hmk_ub : 0 < ArchimedeanClass.mk ((1 / 2 : ℝ*) * R.v_plus * R.M_O * R.dBeta ^ 2) := by
      have hre : (1 / 2 : ℝ*) * R.v_plus * R.M_O * R.dBeta ^ 2 =
          ((1 / 2 : ℝ*) * R.v_plus) * (R.M_O * R.dBeta ^ 2) := by ring
      rw [hre, ArchimedeanClass.mk_mul, ArchimedeanClass.mk_mul, h12_mk, hvp_fin, zero_add, zero_add]
      exact hloc_inf
    exact hmk_ub.trans_le (mk_le_mk_of_nonneg_le hDO_nn hDO_ub)
  have hDO_std : ArchimedeanClass.stdPart R.D_O = 0 :=
    ArchimedeanClass.stdPart_eq_zero.mpr hDO_pos.ne'
  -- (4) Local diamond fidelity is infinitesimally close to 1
  have hFO_diff_pos : 0 < ArchimedeanClass.mk (1 - R.F_O) := by
    have hmk_rhs : 0 < ArchimedeanClass.mk (R.v_plus * R.M_O * R.dBeta ^ 2) := by
      have hre : R.v_plus * R.M_O * R.dBeta ^ 2 = R.v_plus * (R.M_O * R.dBeta ^ 2) := by ring
      rw [hre, ArchimedeanClass.mk_mul, hvp_fin, zero_add]
      exact hloc_inf
    have hsq_pos : 0 < ArchimedeanClass.mk ((1 - R.F_O) ^ 2) :=
      hmk_rhs.trans_le (mk_le_mk_of_nonneg_le (sq_nonneg (1 - R.F_O)) hFO_lb)
    rw [ArchimedeanClass.mk_pow] at hsq_pos
    exact mk_pos_of_two_nsmul_pos hsq_pos
  have hFO_std : ArchimedeanClass.stdPart R.F_O = 1 := by
    have hrew : R.F_O = 1 - (1 - R.F_O) := by ring
    rw [hrew, ArchimedeanClass.stdPart_sub_eq_left hFO_diff_pos, ArchimedeanClass.stdPart_one]
  -- (5) Dynamical MLSI-DV tracking lag is genuinely infinitesimal
  have hDt_pos : 0 < ArchimedeanClass.mk R.D_track := by
    have hmk_ub : 0 < ArchimedeanClass.mk (R.v_plus * R.gamma_evap ^ 2 / (2 * R.alpha_sec ^ 2 * R.M_dec)) := by
      rw [ArchimedeanClass.mk_div, ArchimedeanClass.mk_mul, ArchimedeanClass.mk_pow,
        hvp_fin, hgam_fin, smul_zero, add_zero,
        ArchimedeanClass.mk_mul, ArchimedeanClass.mk_mul, ArchimedeanClass.mk_pow,
        h2_mk, halp_fin, smul_zero, add_zero, zero_add, zero_sub]
      exact ac_neg_mk_pos_of_neg hMdec_inf
    exact hmk_ub.trans_le (mk_le_mk_of_nonneg_le hDt_nn hDt_ub)
  have hDt_std : ArchimedeanClass.stdPart R.D_track = 0 :=
    ArchimedeanClass.stdPart_eq_zero.mpr hDt_pos.ne'
  -- (6) Automatic positive-infinitesimal DV interior domain margin satisfaction
  have hrate_gt0 : 0 < (R.gamma_evap / R.M_dec) / R.alpha_sec :=
    div_pos (div_pos hgam_pos hMdec_pos) halp_pos
  have hrate_pos : 0 < ArchimedeanClass.mk ((R.gamma_evap / R.M_dec) / R.alpha_sec) := by
    rw [ArchimedeanClass.mk_div, ArchimedeanClass.mk_div, hgam_fin, halp_fin, zero_sub, sub_zero]
    exact ac_neg_mk_pos_of_neg hMdec_inf
  have hDV : ∀ δ : ℝ, 0 < δ → (R.gamma_evap / R.M_dec) / R.alpha_sec < (δ : ℝ*) := by
    intro δ hδ
    have hrate_std : ArchimedeanClass.stdPart ((R.gamma_evap / R.M_dec) / R.alpha_sec) = 0 :=
      ArchimedeanClass.stdPart_eq_zero.mpr hrate_pos.ne'
    exact ArchimedeanClass.lt_of_stdPart_lt Hyperreal.coeRingHom hrate_pos.le (by rw [hrate_std]; exact hδ)
  exact ⟨hL_inf, ⟨hFg_pos, hFg_std⟩, ⟨hDO_pos, hDO_std⟩, ⟨hFO_diff_pos, hFO_std⟩,
    ⟨hDt_pos, hDt_std⟩, ⟨hrate_gt0, hrate_pos, hDV⟩⟩

-- ============================================================================
-- Section 2: Non-Vacuity Witness at (M_dec = ω^4, M_O = ω, Δβ = ε)
-- ============================================================================

/-- Explicit non-vacuity witness instantiating `hyperfinite_simultaneous_foliation_separation`
    at the canonical scaling `M_dec = ω^4`, `M_O = ω`, `Δβ = ε`, `v_- = v_+ = γ_evap = α_sec = 1`. -/
theorem hyperfinite_separation_nonvacuity_witness :
    ∃ R : FoliationRegime,
      R.M_dec = ω ^ 4 ∧ R.M_O = ω ∧ R.dBeta = ε ∧
      ArchimedeanClass.mk (R.L_glob ^ 2) < 0 ∧
      (0 < ArchimedeanClass.mk R.F_glob ∧ ArchimedeanClass.stdPart R.F_glob = 0) ∧
      (0 < ArchimedeanClass.mk R.D_O ∧ ArchimedeanClass.stdPart R.D_O = 0) ∧
      (0 < ArchimedeanClass.mk (1 - R.F_O) ∧ ArchimedeanClass.stdPart R.F_O = 1) ∧
      (0 < ArchimedeanClass.mk R.D_track ∧ ArchimedeanClass.stdPart R.D_track = 0) ∧
      (0 < (R.gamma_evap / R.M_dec) / R.alpha_sec ∧
        0 < ArchimedeanClass.mk ((R.gamma_evap / R.M_dec) / R.alpha_sec) ∧
        ∀ δ : ℝ, 0 < δ → (R.gamma_evap / R.M_dec) / R.alpha_sec < (δ : ℝ*)) := by
  let R : FoliationRegime := {
    M_dec := ω ^ 4
    M_O := ω
    dBeta := ε
    v_minus := 1
    v_plus := 1
    gamma_evap := 1
    alpha_sec := 1
    L_glob := (1 / 2 : ℝ*) * ω
    F_glob := 4 * ε ^ 2
    D_O := (1 / 2 : ℝ*) * ε
    F_O := 1 - ε
    D_track := (1 / 2 : ℝ*) * ε ^ 4
  }
  have hwo : ω * ε = 1 := by rw [mul_comm]; exact Hyperreal.epsilon_mul_omega
  have hMdec_dB2 : R.M_dec * R.dBeta ^ 2 = ω ^ 2 := by
    dsimp only [R]
    calc ω ^ 4 * ε ^ 2 = ω ^ 2 * (ω * ε) ^ 2 := by ring
      _ = ω ^ 2 * 1 ^ 2 := by rw [hwo]
      _ = ω ^ 2 := by ring
  have hMO_dB2 : R.M_O * R.dBeta ^ 2 = ε := by
    dsimp only [R]
    calc ω * ε ^ 2 = (ω * ε) * ε := by ring
      _ = 1 * ε := by rw [hwo]
      _ = ε := one_mul ε
  have hε_pos : (0 : ℝ*) < ε := Hyperreal.epsilon_pos
  have hω_pos : (0 : ℝ*) < ω := Hyperreal.omega_pos
  have hε_le_one : ε ≤ 1 := (Hyperreal.epsilon_lt_of_pos (by norm_num : (0 : ℝ) < 1)).le
  have hsep := hyperfinite_simultaneous_foliation_separation R
    (pow_pos hω_pos 4) hω_pos hε_pos zero_lt_one zero_lt_one zero_lt_one zero_lt_one
    ArchimedeanClass.mk_one ArchimedeanClass.mk_one ArchimedeanClass.mk_one ArchimedeanClass.mk_one
    (by
      rw [hMdec_dB2, ArchimedeanClass.mk_pow]
      exact ac_nsmul_neg_of_neg (by decide) Hyperreal.archimedeanClassMk_omega_neg)
    (by rw [hMO_dB2]; exact Hyperreal.archimedeanClassMk_epsilon_pos)
    (by
      dsimp only [R]
      rw [ArchimedeanClass.mk_pow]
      exact ac_nsmul_neg_of_neg (by decide) Hyperreal.archimedeanClassMk_omega_neg)
    (by
      have hre : (1 / 4 : ℝ*) * R.v_minus * R.M_dec * R.dBeta ^ 2 = (1 / 4 : ℝ*) * (R.M_dec * R.dBeta ^ 2) := by
        dsimp only [R]; ring
      rw [hre, hMdec_dB2]
      dsimp only [R]
      have : ((1 / 2 : ℝ*) * ω) ^ 2 = (1 / 4 : ℝ*) * ω ^ 2 := by ring
      rw [this])
    (by dsimp only [R]; positivity)
    (by
      have hre : R.v_minus * R.M_dec * R.dBeta ^ 2 = ω ^ 2 := by
        calc R.v_minus * R.M_dec * R.dBeta ^ 2 = 1 * (R.M_dec * R.dBeta ^ 2) := by dsimp only [R]; ring
          _ = ω ^ 2 := by rw [one_mul, hMdec_dB2]
      rw [hre]
      dsimp only [R]
      have hinv : (4 : ℝ*) / ω ^ 2 = 4 * ε ^ 2 := by
        rw [div_eq_mul_inv, ← inv_pow, Hyperreal.inv_omega]
      rw [hinv])
    (by dsimp only [R]; positivity)
    (by
      have hre : (1 / 2 : ℝ*) * R.v_plus * R.M_O * R.dBeta ^ 2 = (1 / 2 : ℝ*) * (R.M_O * R.dBeta ^ 2) := by
        dsimp only [R]; ring
      rw [hre, hMO_dB2])
    (by dsimp only [R]; linarith)
    (by
      have hre : R.v_plus * R.M_O * R.dBeta ^ 2 = ε := by
        calc R.v_plus * R.M_O * R.dBeta ^ 2 = 1 * (R.M_O * R.dBeta ^ 2) := by dsimp only [R]; ring
          _ = ε := by rw [one_mul, hMO_dB2]
      rw [hre]
      dsimp only [R]
      have hsub : (1 - (1 - ε)) ^ 2 = ε ^ 2 := by ring
      rw [hsub]
      nlinarith)
    (by dsimp only [R]; positivity)
    (by
      dsimp only [R]
      have hinv : (1 : ℝ*) * 1 ^ 2 / (2 * 1 ^ 2 * ω ^ 4) = (1 / 2 : ℝ*) * ε ^ 4 := by
        rw [one_pow, one_mul, mul_one, one_div, mul_inv, ← inv_pow, Hyperreal.inv_omega]
        ring
      rw [hinv])
  exact ⟨R, rfl, rfl, rfl, hsep⟩

-- ============================================================================
-- Section 3: Three Sharp Failure Counterexamples in `ℝ*`
-- ============================================================================

/-- Failure counterexample (i): Gapped freeze-out (`v_- = ε^4`) at the canonical scaling
    `M_dec = ω^4`, `Δβ = ε`. The global Fisher information `v_- * M_dec * Δβ^2 = ε^2`
    becomes infinitesimal, so global orthogonality fails (`F_glob` stays infinitesimally
    close to 1 with `stdPart F_glob = 1`). -/
theorem counterexample_gapped_freezeout :
    let M_dec : ℝ* := ω ^ 4
    let dBeta : ℝ* := ε
    let v_minus : ℝ* := ε ^ 4
    let I_glob : ℝ* := v_minus * M_dec * dBeta ^ 2
    I_glob = ε ^ 2 ∧
    0 < ArchimedeanClass.mk I_glob ∧
    ArchimedeanClass.stdPart I_glob = 0 ∧
    (∀ F_glob : ℝ*, 1 - I_glob ≤ F_glob → F_glob ≤ 1 →
      0 < ArchimedeanClass.mk (1 - F_glob) ∧ ArchimedeanClass.stdPart F_glob = 1) := by
  intro M_dec dBeta v_minus I_glob
  have hwo : ε * ω = 1 := Hyperreal.epsilon_mul_omega
  have hI : I_glob = ε ^ 2 := by
    dsimp only [I_glob, M_dec, dBeta, v_minus]
    calc ε ^ 4 * ω ^ 4 * ε ^ 2 = (ε * ω) ^ 4 * ε ^ 2 := by ring
      _ = 1 ^ 4 * ε ^ 2 := by rw [hwo]
      _ = ε ^ 2 := by ring
  have hI_pos : 0 < ArchimedeanClass.mk I_glob := by
    rw [hI, ArchimedeanClass.mk_pow]
    exact ac_nsmul_pos_of_pos (by decide) Hyperreal.archimedeanClassMk_epsilon_pos
  refine ⟨hI, hI_pos, ArchimedeanClass.stdPart_eq_zero.mpr hI_pos.ne', ?_⟩
  intro F_glob hlb hub
  have h1F_nn : 0 ≤ 1 - F_glob := sub_nonneg.mpr hub
  have h1F_le : 1 - F_glob ≤ I_glob := by linarith
  have h1F_pos : 0 < ArchimedeanClass.mk (1 - F_glob) :=
    hI_pos.trans_le (mk_le_mk_of_nonneg_le h1F_nn h1F_le)
  have hstd : ArchimedeanClass.stdPart F_glob = 1 := by
    have hrew : F_glob = 1 - (1 - F_glob) := by ring
    rw [hrew, ArchimedeanClass.stdPart_sub_eq_left h1F_pos, ArchimedeanClass.stdPart_one]
  exact ⟨h1F_pos, hstd⟩

/-- Failure counterexample (ii): Critical specific-heat blow-up (`v_+ = ω^4`) at
    `M_dec = ω^4`, `M_O = ω`, `Δβ = ε`, `γ_evap = α_sec = 1`.
    Both local compatibility (`v_+ * M_O * Δβ^2 = ω^3`, genuinely infinite) and
    MLSI-DV tracking (`v_+ * γ_evap^2 / (2 α_sec^2 M_dec) = 1/2`, strictly non-infinitesimal)
    fail simultaneously. -/
theorem counterexample_critical_blowup :
    let M_dec : ℝ* := ω ^ 4
    let M_O : ℝ* := ω
    let dBeta : ℝ* := ε
    let v_plus : ℝ* := ω ^ 4
    let gamma_evap : ℝ* := 1
    let alpha_sec : ℝ* := 1
    let local_scale : ℝ* := v_plus * M_O * dBeta ^ 2
    let track_env : ℝ* := v_plus * gamma_evap ^ 2 / (2 * alpha_sec ^ 2 * M_dec)
    local_scale = ω ^ 3 ∧
    ArchimedeanClass.mk local_scale < 0 ∧
    track_env = (1 / 2 : ℝ*) ∧
    ArchimedeanClass.mk track_env = 0 ∧
    ArchimedeanClass.stdPart track_env = (1 / 2 : ℝ) := by
  intro M_dec M_O dBeta v_plus gamma_evap alpha_sec local_scale track_env
  have hwo : ω * ε = 1 := by rw [mul_comm]; exact Hyperreal.epsilon_mul_omega
  have hloc : local_scale = ω ^ 3 := by
    dsimp only [local_scale, M_O, dBeta, v_plus]
    calc ω ^ 4 * ω * ε ^ 2 = ω ^ 3 * (ω * ε) ^ 2 := by ring
      _ = ω ^ 3 * 1 ^ 2 := by rw [hwo]
      _ = ω ^ 3 := by ring
  have hloc_inf : ArchimedeanClass.mk local_scale < 0 := by
    rw [hloc, ArchimedeanClass.mk_pow]
    exact ac_nsmul_neg_of_neg (by decide) Hyperreal.archimedeanClassMk_omega_neg
  have htr : track_env = (1 / 2 : ℝ*) := by
    dsimp only [track_env, M_dec, v_plus, gamma_evap, alpha_sec]
    have hne : (ω ^ 4 : ℝ*) ≠ 0 := pow_ne_zero 4 Hyperreal.omega_ne_zero
    field_simp [hne]
  have htr_mk : ArchimedeanClass.mk track_env = 0 := by
    rw [htr]
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this]
    exact ArchimedeanClass.mk_ratCast (by norm_num)
  have htr_std : ArchimedeanClass.stdPart track_env = (1 / 2 : ℝ) := by
    rw [htr]
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this, ArchimedeanClass.stdPart_ratCast]
    norm_num
  exact ⟨hloc, hloc_inf, htr, htr_mk, htr_std⟩

/-- Failure counterexample (iii): Cross-barrier partial-deconfinement MLSI collapse
    (`α_glob = ε^2`) at `M_dec = ω^4`, `v_+ = γ_evap = 1`.
    Even though static global separation (`M_dec * Δβ^2 = ω^2`) and local compatibility
    (`M_O * Δβ^2 = ε`) still hold, the dynamical tracking envelope collapses to `1/2 = Θ(1)`
    with standard part `1/2 ≠ 0`. -/
theorem counterexample_cross_barrier_collapse :
    let M_dec : ℝ* := ω ^ 4
    let v_plus : ℝ* := 1
    let gamma_evap : ℝ* := 1
    let alpha_glob : ℝ* := ε ^ 2
    let track_env : ℝ* := v_plus * gamma_evap ^ 2 / (2 * alpha_glob ^ 2 * M_dec)
    track_env = (1 / 2 : ℝ*) ∧
    ArchimedeanClass.mk track_env = 0 ∧
    ArchimedeanClass.stdPart track_env = (1 / 2 : ℝ) := by
  intro M_dec v_plus gamma_evap alpha_glob track_env
  have hwo : ε * ω = 1 := Hyperreal.epsilon_mul_omega
  have hprod : alpha_glob ^ 2 * M_dec = 1 := by
    dsimp only [alpha_glob, M_dec]
    calc (ε ^ 2) ^ 2 * ω ^ 4 = (ε * ω) ^ 4 := by ring
      _ = 1 ^ 4 := by rw [hwo]
      _ = 1 := one_pow 4
  have htr : track_env = (1 / 2 : ℝ*) := by
    dsimp only [track_env, v_plus, gamma_evap]
    rw [one_pow, one_mul, mul_assoc, hprod, mul_one]
  have htr_mk : ArchimedeanClass.mk track_env = 0 := by
    rw [htr]
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this]
    exact ArchimedeanClass.mk_ratCast (by norm_num)
  have htr_std : ArchimedeanClass.stdPart track_env = (1 / 2 : ℝ) := by
    rw [htr]
    have : (1 / 2 : ℝ*) = ((1 / 2 : ℚ) : ℝ*) := by norm_num
    rw [this, ArchimedeanClass.stdPart_ratCast]
    norm_num
  exact ⟨htr, htr_mk, htr_std⟩

-- ============================================================================
-- Section 4: Ultrafilter Independence via Standard Sequential Limits
-- ============================================================================

/-- Ultrafilter independence theorem: any real sequence `f : ℕ → ℝ` converging in the
    standard Fréchet filter (`Tendsto f atTop (𝓝 r)`) has the exact same ultralimit `r`
    along every nonprincipal ultrafilter `U : Ultrafilter ℕ`, and its hyperreal image
    `Hyperreal.ofSeq f` has finite Archimedean class, exact standard part `r`, and
    strictly positive Archimedean class when `r = 0` (excluding infinite junk-zero).
    Analogously, `Tendsto f atTop atTop` forces `0 < ofSeq f` and `mk (ofSeq f) < 0`
    independently of the ultrafilter. -/
theorem ultrafilter_independence_of_sequential_limits :
    (∀ (f : ℕ → ℝ) (r : ℝ), Tendsto f atTop (𝓝 r) →
      (∀ U : Ultrafilter ℕ, (U : Filter ℕ) ≤ cofinite → Tendsto f U (𝓝 r)) ∧
      0 ≤ ArchimedeanClass.mk (Hyperreal.ofSeq f) ∧
      ArchimedeanClass.stdPart (Hyperreal.ofSeq f) = r ∧
      (r = 0 → 0 < ArchimedeanClass.mk (Hyperreal.ofSeq f)) ∧
      (r ≠ 0 → ArchimedeanClass.mk (Hyperreal.ofSeq f) = 0)) ∧
    (∀ (f : ℕ → ℝ), Tendsto f atTop atTop →
      (∀ U : Ultrafilter ℕ, (U : Filter ℕ) ≤ cofinite → Tendsto f U atTop) ∧
      0 < Hyperreal.ofSeq f ∧
      ArchimedeanClass.mk (Hyperreal.ofSeq f) < 0) := by
  have hle_hyper : (hyperfilter ℕ : Filter ℕ) ≤ atTop := by
    rw [← Nat.cofinite_eq_atTop]
    exact hyperfilter_le_cofinite
  constructor
  · intro f r hf
    have hhyper : (Hyperreal.ofSeq f).Tendsto (𝓝 r) := by
      rw [Hyperreal.tendsto_ofSeq]
      exact hf.mono_left hle_hyper
    refine ⟨?_, Hyperreal.archimedeanClassMk_nonneg_of_tendsto hhyper,
      Hyperreal.stdPart_of_tendsto hhyper, ?_, ?_⟩
    · intro U hU
      rw [Nat.cofinite_eq_atTop] at hU
      exact hf.mono_left hU
    · intro hr0
      rw [hr0] at hhyper
      exact Hyperreal.archimedeanClassMk_pos_of_tendsto hhyper
    · intro hrne
      by_contra hmkne
      have hstd0 : ArchimedeanClass.stdPart (Hyperreal.ofSeq f) = 0 :=
        ArchimedeanClass.stdPart_eq_zero.mpr hmkne
      rw [Hyperreal.stdPart_of_tendsto hhyper] at hstd0
      exact hrne hstd0
  · intro f hf
    have hhyper : (Hyperreal.ofSeq f).Tendsto atTop := by
      rw [Hyperreal.tendsto_ofSeq]
      exact hf.mono_left hle_hyper
    refine ⟨?_, (Hyperreal.tendsto_atTop_iff.mp hhyper).1,
      (Hyperreal.tendsto_atTop_iff.mp hhyper).2⟩
    intro U hU
    rw [Nat.cofinite_eq_atTop] at hU
    exact hf.mono_left hU

-- ============================================================================
-- Section 5: Corrected-Sign (+β̇/α_sec) Cumulant Generator & MLSI-DV Grönwall Envelope
-- ============================================================================

/-- Log partition function `Φ(β) = log (∑_i exp(-β E_i))` for a finite discrete spectrum `E`. -/
noncomputable def logPartitionFn {n : ℕ} (E : Fin n → ℝ) (β : ℝ) : ℝ :=
  Real.log (∑ i : Fin n, Real.exp (-(β * E i)))

/-- Gibbs thermal mean energy `⟨H⟩_β = (∑_i E_i exp(-β E_i)) / (∑_i exp(-β E_i))`. -/
noncomputable def gibbsMeanEnergy {n : ℕ} (E : Fin n → ℝ) (β : ℝ) : ℝ :=
  (∑ i : Fin n, E i * Real.exp (-(β * E i))) / (∑ i : Fin n, Real.exp (-(β * E i)))

/-- Centered Gibbs cumulant generating function with the corrected PLUS sign:
    `ψ_β(u) = log (∑_i p_i(β) exp(+u (E_i - ⟨H⟩_β)))`. -/
noncomputable def cumulantGenFn {n : ℕ} (E : Fin n → ℝ) (β u : ℝ) : ℝ :=
  let Z := ∑ i : Fin n, Real.exp (-(β * E i))
  let mu := gibbsMeanEnergy E β
  Real.log (∑ i : Fin n, (Real.exp (-(β * E i)) / Z) * Real.exp (u * (E i - mu)))

/-- Gibbs thermal energy variance `Var_β(H) = ∑_i p_i(β) (E_i - ⟨H⟩_β)^2`. -/
noncomputable def gibbsVariance {n : ℕ} (E : Fin n → ℝ) (β : ℝ) : ℝ :=
  let Z := ∑ i : Fin n, Real.exp (-(β * E i))
  let mu := gibbsMeanEnergy E β
  ∑ i : Fin n, (Real.exp (-(β * E i)) / Z) * (E i - mu) ^ 2

/-- Exact cumulant-generating identity and nonnegativity for `ψ_β(+u)`:
    (a) `ψ_β(u) = Φ(β - u) - Φ(β) - u ⟨H⟩_β` for every `β, u : ℝ` and nonempty finite spectrum;
    (b) `0 ≤ ψ_β(u)` unconditionally by Jensen convexity of `Real.exp`. -/
theorem cumulant_gen_phi_identity_and_nonneg {n : ℕ} [NeZero n]
    (E : Fin n → ℝ) (β u : ℝ) :
    cumulantGenFn E β u =
      logPartitionFn E (β - u) - logPartitionFn E β - u * gibbsMeanEnergy E β ∧
    0 ≤ cumulantGenFn E β u := by
  set Z : ℝ := ∑ i : Fin n, Real.exp (-(β * E i))
  set Zu : ℝ := ∑ i : Fin n, Real.exp (-((β - u) * E i))
  set mu : ℝ := gibbsMeanEnergy E β
  have hZ_pos : 0 < Z :=
    Finset.sum_pos (fun i _ => Real.exp_pos _) Finset.univ_nonempty
  have hZu_pos : 0 < Zu :=
    Finset.sum_pos (fun i _ => Real.exp_pos _) Finset.univ_nonempty
  have hsum_eq :
      ∑ i : Fin n, (Real.exp (-(β * E i)) / Z) * Real.exp (u * (E i - mu)) =
      Zu / Z * Real.exp (-(u * mu)) := by
      have hterm : ∀ i : Fin n,
          (Real.exp (-(β * E i)) / Z) * Real.exp (u * (E i - mu)) =
          (Real.exp (-((β - u) * E i)) / Z) * Real.exp (-(u * mu)) := by
        intro i
        rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← Real.exp_add, ← Real.exp_add]
        congr 2
        ring
      calc ∑ i : Fin n, (Real.exp (-(β * E i)) / Z) * Real.exp (u * (E i - mu))
          = ∑ i : Fin n, (Real.exp (-((β - u) * E i)) / Z) * Real.exp (-(u * mu)) :=
              Finset.sum_congr rfl fun i _ => hterm i
        _ = (∑ i : Fin n, Real.exp (-((β - u) * E i)) / Z) * Real.exp (-(u * mu)) :=
              (Finset.sum_mul _ _ _).symm
        _ = (Zu / Z) * Real.exp (-(u * mu)) := by rw [← Finset.sum_div]
  have hid : cumulantGenFn E β u = logPartitionFn E (β - u) - logPartitionFn E β - u * mu := by
    unfold cumulantGenFn logPartitionFn
    dsimp only
    rw [hsum_eq, Real.log_mul (div_pos hZu_pos hZ_pos).ne' (Real.exp_pos _).ne',
      Real.log_div hZu_pos.ne' hZ_pos.ne', Real.log_exp]
    ring
  have hnonneg : 0 ≤ cumulantGenFn E β u := by
    unfold cumulantGenFn
    dsimp only
    apply Real.log_nonneg
    have hw_nn : ∀ i ∈ (Finset.univ : Finset (Fin n)), 0 ≤ Real.exp (-(β * E i)) / Z :=
      fun i _ => div_nonneg (Real.exp_pos _).le hZ_pos.le
    have hw_sum : ∑ i : Fin n, Real.exp (-(β * E i)) / Z = 1 := by
      rw [← Finset.sum_div, div_self hZ_pos.ne']
    have hjensen := convexOn_exp.map_sum_le hw_nn hw_sum
      (fun i _ => Set.mem_univ (u * (E i - mu)))
    have hexp_zero : ∑ i : Fin n, (Real.exp (-(β * E i)) / Z) * (u * (E i - mu)) = 0 := by
      have hre : ∀ i : Fin n,
          (Real.exp (-(β * E i)) / Z) * (u * (E i - mu)) =
          (u / Z) * (E i * Real.exp (-(β * E i)) - mu * Real.exp (-(β * E i))) := by
        intro i; ring
      simp_rw [hre, ← Finset.mul_sum, Finset.sum_sub_distrib, ← Finset.mul_sum]
      have hmu_mul : mu * Z = ∑ i : Fin n, E i * Real.exp (-(β * E i)) := by
        dsimp only [mu, gibbsMeanEnergy, Z]
        exact div_mul_cancel₀ _ hZ_pos.ne'
      rw [hmu_mul, sub_self, mul_zero]
    simp only [smul_eq_mul] at hjensen
    rw [hexp_zero, Real.exp_zero] at hjensen
    exact hjensen
  exact ⟨hid, hnonneg⟩

/-- Exact derivatives and quadratic interior-margin upper bound for the corrected-sign
    cumulant generator `ψ_β(+u)` bridging directly to the MLSI-DV Grönwall envelope:
    (a) `0 ≤ gibbsVariance E β`;
    (b) `d/du ψ_β(u) = ⟨H⟩_{β - u} - ⟨H⟩_β`;
    (c) `d²/du² ψ_β(u) = Var_{β - u}(H)`;
    (d) Whenever `Var_{β - s}(H) ≤ V_max` along the closed segment between `0` and `u`
        (covering both heating `u ≤ 0` and slow cooling `u ≥ 0`), `ψ_β(u) ≤ V_max u² / 2`. -/
theorem cumulant_gen_quadratic_variance_bound {n : ℕ} [NeZero n]
    (E : Fin n → ℝ) (β : ℝ) :
    (∀ b : ℝ, 0 ≤ gibbsVariance E b) ∧
    (∀ s : ℝ, HasDerivAt (fun t => cumulantGenFn E β t)
      (gibbsMeanEnergy E (β - s) - gibbsMeanEnergy E β) s) ∧
    (∀ s : ℝ, HasDerivAt (fun t => gibbsMeanEnergy E (β - t) - gibbsMeanEnergy E β)
      (gibbsVariance E (β - s)) s) ∧
    (∀ (u V_max : ℝ),
      (∀ s ∈ Set.Icc (min 0 u) (max 0 u), gibbsVariance E (β - s) ≤ V_max) →
      cumulantGenFn E β u ≤ V_max * u ^ 2 / 2) := by
  have hZ_pos : ∀ b : ℝ, 0 < ∑ i : Fin n, Real.exp (-(b * E i)) := fun b =>
    Finset.sum_pos (fun i _ => Real.exp_pos _) Finset.univ_nonempty
  have hvar_nn : ∀ b : ℝ, 0 ≤ gibbsVariance E b := by
    intro b
    unfold gibbsVariance
    exact Finset.sum_nonneg fun i _ =>
      mul_nonneg (div_nonneg (Real.exp_pos _).le (hZ_pos b).le) (sq_nonneg _)
  have hZ_deriv : ∀ b : ℝ, HasDerivAt (fun x : ℝ => ∑ i : Fin n, Real.exp (-(x * E i)))
      (-(∑ i : Fin n, E i * Real.exp (-(b * E i)))) b := by
    intro b
    have hterm : ∀ i ∈ (Finset.univ : Finset (Fin n)),
        HasDerivAt (fun x : ℝ => Real.exp (-(x * E i))) (-(E i * Real.exp (-(b * E i)))) b := by
      intro i _
      have hlin : HasDerivAt (fun x : ℝ => -(x * E i)) (-E i) b := by
        have hfn : (fun x : ℝ => -(x * E i)) = (fun x : ℝ => (-E i) * x) := funext fun x => by ring
        rw [hfn]
        simpa using (hasDerivAt_id b).const_mul (-E i)
      have hexp := hlin.exp
      convert hexp using 1
      ring
    have hsum := HasDerivAt.fun_sum hterm
    convert hsum using 1
    rw [Finset.sum_neg_distrib]
  have hN1_deriv : ∀ b : ℝ, HasDerivAt (fun x : ℝ => ∑ i : Fin n, E i * Real.exp (-(x * E i)))
      (-(∑ i : Fin n, E i ^ 2 * Real.exp (-(b * E i)))) b := by
    intro b
    have hterm : ∀ i ∈ (Finset.univ : Finset (Fin n)),
        HasDerivAt (fun x : ℝ => E i * Real.exp (-(x * E i)))
          (-(E i ^ 2 * Real.exp (-(b * E i)))) b := by
      intro i _
      have hlin : HasDerivAt (fun x : ℝ => -(x * E i)) (-E i) b := by
        have hfn : (fun x : ℝ => -(x * E i)) = (fun x : ℝ => (-E i) * x) := funext fun x => by ring
        rw [hfn]
        simpa using (hasDerivAt_id b).const_mul (-E i)
      have hexp := hlin.exp.const_mul (E i)
      convert hexp using 1
      ring
    have hsum := HasDerivAt.fun_sum hterm
    convert hsum using 1
    rw [Finset.sum_neg_distrib]
  have hPhi_deriv : ∀ b : ℝ, HasDerivAt (logPartitionFn E) (-gibbsMeanEnergy E b) b := by
    intro b
    show HasDerivAt (fun x : ℝ => Real.log (∑ i : Fin n, Real.exp (-(x * E i)))) (-gibbsMeanEnergy E b) b
    have hlog := (hZ_deriv b).log (hZ_pos b).ne'
    convert hlog using 1
    unfold gibbsMeanEnergy
    ring
  have hmu_deriv : ∀ b : ℝ, HasDerivAt (gibbsMeanEnergy E) (-gibbsVariance E b) b := by
    intro b
    show HasDerivAt (fun x : ℝ => (∑ i : Fin n, E i * Real.exp (-(x * E i))) /
      (∑ i : Fin n, Real.exp (-(x * E i)))) (-gibbsVariance E b) b
    have hdiv := (hN1_deriv b).fun_div (hZ_deriv b) (hZ_pos b).ne'
    convert hdiv using 1
    set Z : ℝ := ∑ i : Fin n, Real.exp (-(b * E i))
    set N1 : ℝ := ∑ i : Fin n, E i * Real.exp (-(b * E i))
    set N2 : ℝ := ∑ i : Fin n, E i ^ 2 * Real.exp (-(b * E i))
    set mu : ℝ := N1 / Z
    have hZne : Z ≠ 0 := (hZ_pos b).ne'
    have hvar_eq : gibbsVariance E b = N2 / Z - mu ^ 2 := by
      unfold gibbsVariance
      change ∑ i : Fin n, (Real.exp (-(b * E i)) / Z) * (E i - mu) ^ 2 = N2 / Z - mu ^ 2
      have hexp : ∀ i : Fin n,
          (Real.exp (-(b * E i)) / Z) * (E i - mu) ^ 2 =
          (E i ^ 2 * Real.exp (-(b * E i))) / Z -
          (2 * mu / Z) * (E i * Real.exp (-(b * E i))) +
          (mu ^ 2 / Z) * Real.exp (-(b * E i)) := by
        intro i; ring
      simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_div, ← Finset.mul_sum]
      change N2 / Z - 2 * mu / Z * N1 + mu ^ 2 / Z * Z = N2 / Z - mu ^ 2
      dsimp only [mu]
      field_simp [hZne]
      ring
    rw [hvar_eq]
    dsimp only [mu]
    field_simp [hZne]
    ring
  have hpsi_d1 : ∀ s : ℝ, HasDerivAt (fun t => cumulantGenFn E β t)
      (gibbsMeanEnergy E (β - s) - gibbsMeanEnergy E β) s := by
    intro s
    have hfun : (fun t => cumulantGenFn E β t) =
        (fun t => logPartitionFn E (β - t) - logPartitionFn E β - t * gibbsMeanEnergy E β) :=
      funext fun t => (cumulant_gen_phi_identity_and_nonneg E β t).1
    rw [hfun]
    have hsub_arg : HasDerivAt (fun t : ℝ => β - t) (-1) s := by
      have hfn : (fun t : ℝ => β - t) = (fun t : ℝ => β + (-1 : ℝ) * t) := funext fun t => by ring
      rw [hfn]
      simpa using ((hasDerivAt_id s).const_mul (-1 : ℝ)).const_add β
    have hcomp : HasDerivAt (fun t : ℝ => logPartitionFn E (β - t))
        (-gibbsMeanEnergy E (β - s) * (-1)) s := (hPhi_deriv (β - s)).comp s hsub_arg
    have hlin : HasDerivAt (fun t : ℝ => t * gibbsMeanEnergy E β) (gibbsMeanEnergy E β) s := by
      simpa using (hasDerivAt_id s).mul_const (gibbsMeanEnergy E β)
    have htot := (hcomp.sub_const (logPartitionFn E β)).sub hlin
    convert htot using 1
    ring
  have hpsi_d2 : ∀ s : ℝ, HasDerivAt (fun t => gibbsMeanEnergy E (β - t) - gibbsMeanEnergy E β)
      (gibbsVariance E (β - s)) s := by
    intro s
    have hsub_arg : HasDerivAt (fun t : ℝ => β - t) (-1) s := by
      have hfn : (fun t : ℝ => β - t) = (fun t : ℝ => β + (-1 : ℝ) * t) := funext fun t => by ring
      rw [hfn]
      simpa using ((hasDerivAt_id s).const_mul (-1 : ℝ)).const_add β
    have hcomp : HasDerivAt (fun t : ℝ => gibbsMeanEnergy E (β - t))
        (-gibbsVariance E (β - s) * (-1)) s := (hmu_deriv (β - s)).comp s hsub_arg
    have htot := hcomp.sub_const (gibbsMeanEnergy E β)
    convert htot using 1
    ring
  refine ⟨hvar_nn, hpsi_d1, hpsi_d2, ?_⟩
  intro u V_max hV
  let g : ℝ → ℝ := fun s => V_max * s ^ 2 / 2 - cumulantGenFn E β s
  let gp : ℝ → ℝ := fun s => V_max * s - (gibbsMeanEnergy E (β - s) - gibbsMeanEnergy E β)
  have hg_d1 : ∀ s : ℝ, HasDerivAt g (gp s) s := by
    intro s
    have hq : HasDerivAt (fun t : ℝ => V_max * t ^ 2 / 2) (V_max * s) s := by
      have hsq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * s) s := by simpa using hasDerivAt_pow 2 s
      convert (hsq.const_mul V_max).div_const 2 using 1
      ring
    exact hq.sub (hpsi_d1 s)
  have hgp_d : ∀ s : ℝ, HasDerivAt gp (V_max - gibbsVariance E (β - s)) s := by
    intro s
    have hl : HasDerivAt (fun t : ℝ => V_max * t) V_max s := by
      simpa using (hasDerivAt_id s).const_mul V_max
    exact hl.sub (hpsi_d2 s)
  have hg0 : g 0 = 0 := by
    dsimp only [g]
    rw [(cumulant_gen_phi_identity_and_nonneg E β 0).1]
    simp
  have hgp0 : gp 0 = 0 := by
    dsimp only [gp]
    simp
  have hgp_mono : MonotoneOn gp (Set.Icc (min 0 u) (max 0 u)) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
    · exact fun s _ => (hgp_d s).continuousAt.continuousWithinAt
    · exact fun s _ => (hgp_d s).differentiableAt.differentiableWithinAt
    · intro s hs
      rw [interior_Icc] at hs
      rw [(hgp_d s).deriv]
      have hle := hV s ⟨hs.1.le, hs.2.le⟩
      linarith
  rcases le_total 0 u with hu_nn | hu_np
  · have hmin : min 0 u = 0 := min_eq_left hu_nn
    have hmax : max 0 u = u := max_eq_right hu_nn
    rw [hmin, hmax] at hgp_mono
    have hg_mono : MonotoneOn g (Set.Icc 0 u) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc 0 u)
      · exact fun s _ => (hg_d1 s).continuousAt.continuousWithinAt
      · exact fun s _ => (hg_d1 s).differentiableAt.differentiableWithinAt
      · intro s hs
        rw [interior_Icc] at hs
        rw [(hg_d1 s).deriv, ← hgp0]
        exact hgp_mono (Set.left_mem_Icc.mpr hu_nn) ⟨hs.1.le, hs.2.le⟩ hs.1.le
    have hgu := hg_mono (Set.left_mem_Icc.mpr hu_nn) (Set.right_mem_Icc.mpr hu_nn) hu_nn
    rw [hg0] at hgu
    dsimp only [g] at hgu
    linarith
  · have hmin : min 0 u = u := min_eq_right hu_np
    have hmax : max 0 u = 0 := max_eq_left hu_np
    rw [hmin, hmax] at hgp_mono
    have hg_anti : AntitoneOn g (Set.Icc u 0) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc u 0)
      · exact fun s _ => (hg_d1 s).continuousAt.continuousWithinAt
      · exact fun s _ => (hg_d1 s).differentiableAt.differentiableWithinAt
      · intro s hs
        rw [interior_Icc] at hs
        rw [(hg_d1 s).deriv, ← hgp0]
        exact hgp_mono ⟨hs.1.le, hs.2.le⟩ (Set.right_mem_Icc.mpr hu_np) hs.2.le
    have hgu := hg_anti (Set.left_mem_Icc.mpr hu_np) (Set.right_mem_Icc.mpr hu_np) hu_np
    rw [hg0] at hgu
    dsimp only [g] at hgu
    linarith

/-- Corrected-sign (`+β̇/α_sec`) MLSI-DV Grönwall tracking envelope on `[0, T]`:
    any differentiable relative entropy trajectory `D` obeying
    `D'(t) ≤ -α_sec D(t) + α_sec * (V_max * r_dot^2 / (2 α_sec^2))`
    satisfies the exact exponential tracking envelope at `t = T`. -/
theorem corrected_mlsi_dv_gronwall_envelope
    (α_sec V_max r_dot T : ℝ) (D D' : ℝ → ℝ)
    (_hα : 0 < α_sec) (_hV : 0 ≤ V_max) (hT : 0 ≤ T)
    (hderiv : ∀ t ∈ Set.Icc 0 T, HasDerivAt D (D' t) t)
    (hineq : ∀ t ∈ Set.Icc 0 T,
      D' t ≤ -α_sec * D t + α_sec * (V_max * r_dot ^ 2 / (2 * α_sec ^ 2))) :
    D T ≤ Real.exp (-(α_sec * T)) * D 0 +
      (1 - Real.exp (-(α_sec * T))) * (V_max * r_dot ^ 2 / (2 * α_sec ^ 2)) := by
  set C : ℝ := V_max * r_dot ^ 2 / (2 * α_sec ^ 2)
  let g : ℝ → ℝ := fun t => Real.exp (α_sec * t) * (D t - C)
  have hg_deriv : ∀ t ∈ Set.Icc 0 T,
      HasDerivAt g (Real.exp (α_sec * t) * (D' t + α_sec * (D t - C))) t := by
    intro t ht
    have hexp : HasDerivAt (fun s => Real.exp (α_sec * s)) (Real.exp (α_sec * t) * α_sec) t := by
      have hlin : HasDerivAt (fun s => α_sec * s) α_sec t := by
        simpa using (hasDerivAt_id t).const_mul α_sec
      exact hlin.exp
    have hsub : HasDerivAt (fun s => D s - C) (D' t) t := (hderiv t ht).sub_const C
    convert hexp.mul hsub using 1
    ring
  have hg_anti : AntitoneOn g (Set.Icc 0 T) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 T)
    · exact fun t ht => (hg_deriv t ht).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      exact (hg_deriv t ⟨ht.1.le, ht.2.le⟩).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Icc] at ht
      have ht' : t ∈ Set.Icc 0 T := ⟨ht.1.le, ht.2.le⟩
      rw [(hg_deriv t ht').deriv]
      have hle : D' t + α_sec * (D t - C) ≤ 0 := by
        have hi := hineq t ht'
        linarith
      exact mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le hle
  have hg_le : g T ≤ g 0 := hg_anti (Set.left_mem_Icc.mpr hT) (Set.right_mem_Icc.mpr hT) hT
  dsimp only [g] at hg_le
  rw [mul_zero, Real.exp_zero, one_mul] at hg_le
  have hmul := mul_le_mul_of_nonneg_left hg_le (Real.exp_pos (-(α_sec * T))).le
  have hcancel : Real.exp (-(α_sec * T)) * (Real.exp (α_sec * T) * (D T - C)) = D T - C := by
    rw [← mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero, one_mul]
  rw [hcancel] at hmul
  linarith

end OSTQD_P12.HyperfiniteFoliation
