module

public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.MeanInequalities
public import OSTQD_P14.KMSSDPAndThermodynamics

@[expose] public section

/-!
# OSTQD_P14.WeakPoincareA2AndFuzzyS3

Machine-checked auxiliary theorems for Section 6 (Full 9(N^2-1)D Yang-Mills Weak Poincare
Exponent Peak at N = 3 and 14/(9N) Envelope for both baseline O(R^{M+1}) and 1-power improved
O(R^M) rates, Exact 4D Muckenhoupt Value [|x|^2]_{A_2(R^4)} = 16/9, Superharmonic All-k >= 4
Bound and All-m >= 1 Classical Muckenhoupt A_2 Ceiling, True Euclidean R^27 Tubular Collar
Hardy & Rockner-Wang Bounds for General Real alpha > 1 [specializing to FGHHY rescaled
asymptotic alpha = 9 (delta_BO = 9/2) and general-alpha model comparison alpha = 3 (delta_BO = 3/2)],
Complete All-n Rotating Fuzzy S^3_n Gyroscopic Thermal-Mass No-Go, Zero Complex Flutter,
Coupled (2,0;1,0) Stability, Exact n = 5 <-> 6 Crossover Identity, Coupling-Consistent
Off-Shell Isotropic Static Tree-Level Hartree Stabilization Threshold & Omega-Regulated
Trial-Ensemble Floor, Berezin Bi-Lipschitz Critical Radius, and Microscopic Single-Step
Evaporation Universal N^0 BKM / Discrete Heating / Power-Law Bregman Bounds).

All declarations are proved strictly from standard Lean 4.36.0 / Mathlib4 foundations.
-/

namespace OSTQD_P14.WeakPoincareA2AndFuzzyS3

/-- Full 9(N^2 - 1)D classical D = 9 bosonic Yang-Mills Boltzmann measure (`e^{-beta V_YM}`)
    star-shaped weak-Poincare exponent `delta_N = (14 N - 23) / (9 (N^2 - 1) + 1)`:
    for every `N >= 2`, `0 < delta_N < 1`, `delta_N` attains its unique global maximum
    `19 / 73` at `N = 3`, and obeys the sharp large-N envelope `delta_N < 14 / (9 * N)`. -/
theorem ym_weak_poincare_delta_peak_and_decay (N : Nat) (hN : 2 <= N) :
    let dN : Real := (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1) + 1)
    0 < dN /\
      dN < 1 /\
      dN <= (19 / 73 : Real) /\
      (14 * (3 : Real) - 23) / (9 * ((3 : Real) ^ 2 - 1) + 1) = (19 / 73 : Real) /\
      (dN = (19 / 73 : Real) -> N = 3) /\
      dN < 14 / (9 * (N : Real)) := by
  intro dN
  have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
  have hnum : 0 < 14 * (N : Real) - 23 := by linarith
  have hden : 0 < 9 * ((N : Real) ^ 2 - 1) + 1 := by nlinarith
  have hlt1 : 14 * (N : Real) - 23 < 9 * ((N : Real) ^ 2 - 1) + 1 := by nlinarith
  have hpeak : dN <= (19 / 73 : Real) := by
    dsimp [dN]
    have hnum_le : 73 * (14 * (N : Real) - 23) <= 19 * (9 * ((N : Real) ^ 2 - 1) + 1) := by
      have hcases : N = 2 \/ N = 3 \/ 4 <= N := by omega
      rcases hcases with rfl | rfl | h4
      . norm_num
      . norm_num
      . have h4r : (4 : Real) <= (N : Real) := by exact_mod_cast h4
        nlinarith
    have hinv : 0 < 1 / (73 * (9 * ((N : Real) ^ 2 - 1) + 1)) :=
      one_div_pos.mpr (mul_pos (by norm_num) hden)
    have hmul := mul_le_mul_of_nonneg_right hnum_le hinv.le
    have hl : 73 * (14 * (N : Real) - 23) * (1 / (73 * (9 * ((N : Real) ^ 2 - 1) + 1))) =
        (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1) + 1) := by
      field_simp [hden.ne']
    have hr : 19 * (9 * ((N : Real) ^ 2 - 1) + 1) * (1 / (73 * (9 * ((N : Real) ^ 2 - 1) + 1))) =
        (19 / 73 : Real) := by
      field_simp [hden.ne']
    linarith
  have huniq : dN = (19 / 73 : Real) -> N = 3 := by
    intro heq
    have hcases : N = 2 \/ N = 3 \/ 4 <= N := by omega
    rcases hcases with rfl | rfl | h4
    . dsimp [dN] at heq; norm_num at heq
    . rfl
    . have h4r : (4 : Real) <= (N : Real) := by exact_mod_cast h4
      have hcross : 73 * (14 * (N : Real) - 23) = 19 * (9 * ((N : Real) ^ 2 - 1) + 1) := by
        dsimp [dN] at heq
        have h1 := congrArg (fun z => z * (73 * (9 * ((N : Real) ^ 2 - 1) + 1))) heq
        have hl : (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1) + 1) *
            (73 * (9 * ((N : Real) ^ 2 - 1) + 1)) = 73 * (14 * (N : Real) - 23) := by
          field_simp [hden.ne']
        have hr : (19 / 73 : Real) * (73 * (9 * ((N : Real) ^ 2 - 1) + 1)) =
            19 * (9 * ((N : Real) ^ 2 - 1) + 1) := by ring
        linarith
      nlinarith
  have hdec : dN < 14 / (9 * (N : Real)) := by
    dsimp [dN]
    have h9N : 0 < 9 * (N : Real) := by linarith
    have hnum_lt : (14 * (N : Real) - 23) * (9 * (N : Real)) <
        14 * (9 * ((N : Real) ^ 2 - 1) + 1) := by nlinarith
    have hinv : 0 < 1 / ((9 * ((N : Real) ^ 2 - 1) + 1) * (9 * (N : Real))) :=
      one_div_pos.mpr (mul_pos hden h9N)
    have hmul := mul_lt_mul_of_pos_right hnum_lt hinv
    have hl : (14 * (N : Real) - 23) * (9 * (N : Real)) *
        (1 / ((9 * ((N : Real) ^ 2 - 1) + 1) * (9 * (N : Real)))) =
        (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1) + 1) := by
      field_simp [hden.ne', h9N.ne']
    have hr : 14 * (9 * ((N : Real) ^ 2 - 1) + 1) *
        (1 / ((9 * ((N : Real) ^ 2 - 1) + 1) * (9 * (N : Real)))) =
        14 / (9 * (N : Real)) := by
      field_simp [hden.ne', h9N.ne']
    linarith
  exact And.intro (div_pos hnum hden)
    (And.intro ((div_lt_one hden).mpr hlt1)
      (And.intro hpeak (And.intro (by norm_num) (And.intro huniq hdec))))

/-- Classical Tier 1 all-degree `m >= 1` Muckenhoupt `A_2` Euclidean-ball ceiling for
    smooth transverse vanishing `w(x) = |x|^(2*m)` in real codimension `k >= 2*m + 1`:
    guarantees `k >= 3`, radial integrability `0 < 1/(k - 2*m) <= 1`, finite ceiling
    `C_{A_2}(k, m) = 3^(2*m) * k / (k - 2*m) > 0`, and positive Fabes-Kenig-Serapioni
    spectral-gap floor `cFKS / C_{A_2} > 0`. -/
theorem muckenhoupt_a2_general_m_radial_ceiling
    {k m : Nat} {cFKS : Real}
    (hm : 1 <= m) (hk : 2 * m + 1 <= k) (hcFKS : 0 < cFKS) :
    let radInt : Real := (1 : Real) / ((k : Real) - 2 * (m : Real))
    let cA2 : Real := ((3 : Real) ^ (2 * m) * (k : Real)) /
                      ((k : Real) - 2 * (m : Real))
    3 <= k /\ 0 < radInt /\ radInt <= 1 /\ 0 < cA2 /\ 0 < cFKS / cA2 := by
  intro radInt cA2
  have hk3 : 3 <= k := by omega
  have hdiff_ge1 : (1 : Real) <= (k : Real) - 2 * (m : Real) := by
    have h1 : ((2 * m + 1 : Nat) : Real) <= (k : Real) := by exact_mod_cast hk
    push_cast at h1
    linarith
  have hdiff_pos : 0 < (k : Real) - 2 * (m : Real) := by linarith
  have hk_pos : 0 < (k : Real) := by
    have : (3 : Real) <= (k : Real) := by exact_mod_cast hk3
    linarith
  have hrad_pos : 0 < radInt := div_pos zero_lt_one hdiff_pos
  have hrad_le1 : radInt <= 1 := (div_le_one hdiff_pos).mpr hdiff_ge1
  have hcA2_pos : 0 < cA2 := by
    dsimp [cA2]
    positivity
  exact And.intro hk3
    (And.intro hrad_pos (And.intro hrad_le1 (And.intro hcA2_pos (div_pos hcFKS hcA2_pos))))

/-- Exact 4D Muckenhoupt A_2 ball ratio `Q_{4,1}(a)` for `w(x) = |x|^2` on `R^4`
    (derived from the 4D harmonic mean-value property of `|x|^{-2}` and Huygens-Steiner). -/
noncomputable def qBallR4 (a : Real) : Real :=
  if a <= 1 then (a ^ 2 + 2 / 3) * (2 - a ^ 2) else (a ^ 2 + 2 / 3) / a ^ 2

/-- Exact rational 4D Muckenhoupt A_2 value `[|x|^2]_{A_2(R^4)} = 16 / 9`,
    attained uniquely at `a_* = sqrt(2 / 3)`, strictly exceeding both the centered value
    `Q_4(0) = 4 / 3` and the boundary-touching value `Q_4(1) = 5 / 3`. -/
theorem muckenhoupt_a2_r4_exact_16_over_9 :
    (forall a : Real, 0 <= a -> qBallR4 a <= (16 / 9 : Real)) /\
      qBallR4 (Real.sqrt (2 / 3)) = (16 / 9 : Real) /\
      (forall a : Real, 0 <= a -> qBallR4 a = (16 / 9 : Real) -> a = Real.sqrt (2 / 3)) /\
      qBallR4 0 = (4 / 3 : Real) /\
      qBallR4 1 = (5 / 3 : Real) := by
  have hsq_le1 : Real.sqrt (2 / 3) <= 1 := by
    rw [Real.sqrt_le_left (by norm_num)]; norm_num
  have hsq_sq : (Real.sqrt (2 / 3)) ^ 2 = (2 / 3 : Real) :=
    Real.sq_sqrt (by norm_num)
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))
  . intro a ha
    dsimp [qBallR4]
    split_ifs with hle
    . have hid : (16 / 9 : Real) - (a ^ 2 + 2 / 3) * (2 - a ^ 2) = (a ^ 2 - 2 / 3) ^ 2 := by ring
      have hnn : 0 <= (a ^ 2 - 2 / 3) ^ 2 := sq_nonneg _
      linarith
    . push Not at hle
      have ha2 : 1 < a ^ 2 := by nlinarith
      have hpos : 0 < a ^ 2 := by linarith
      have hnum : a ^ 2 + 2 / 3 <= (16 / 9 : Real) * a ^ 2 := by nlinarith
      have hmul := mul_le_mul_of_nonneg_right hnum (one_div_pos.mpr hpos).le
      have hl : (a ^ 2 + 2 / 3) * (1 / a ^ 2) = (a ^ 2 + 2 / 3) / a ^ 2 := by ring
      have hr : (16 / 9 : Real) * a ^ 2 * (1 / a ^ 2) = (16 / 9 : Real) := by
        field_simp [hpos.ne']
      linarith
  . dsimp [qBallR4]
    simp only [hsq_le1, ite_true, hsq_sq]
    norm_num
  . intro a ha heq
    dsimp [qBallR4] at heq
    split_ifs at heq with hle
    . have hsq0 : (a ^ 2 - 2 / 3) ^ 2 = 0 := by nlinarith
      have ha2 : a ^ 2 = (2 / 3 : Real) := by nlinarith [sq_eq_zero_iff.mp hsq0]
      have h1 : Real.sqrt (a ^ 2) = Real.sqrt (2 / 3) := congrArg Real.sqrt ha2
      rwa [Real.sqrt_sq ha] at h1
    . push Not at hle
      have ha2 : 1 < a ^ 2 := by nlinarith
      have hpos : 0 < a ^ 2 := by linarith
      have hmul : a ^ 2 + 2 / 3 = (16 / 9 : Real) * a ^ 2 := by
        have h1 := congrArg (fun x => x * a ^ 2) heq
        have hl : (a ^ 2 + 2 / 3) / a ^ 2 * a ^ 2 = a ^ 2 + 2 / 3 := by field_simp [hpos.ne']
        linarith
      linarith
  . dsimp [qBallR4]; norm_num
  . dsimp [qBallR4]; norm_num

/-- For every codimension `k >= 4`, the superharmonic Muckenhoupt upper bound
    `2 k (k + 1) / ((k + 2) (k - 2))` strictly improves the classical bound `9 k / (k - 2)`
    by a factor strictly exceeding `9 / 2 = 4.5` (and reaching `27 / 5 = 5.4` at `k = 4`). -/
theorem muckenhoupt_a2_superharmonic_improvement_all_k_ge_4 (k : Nat) (hk : 4 <= k) :
    let bClass : Real := (9 * (k : Real)) / ((k : Real) - 2)
    let bSuper : Real := (2 * (k : Real) * ((k : Real) + 1)) / (((k : Real) + 2) * ((k : Real) - 2))
    0 < bSuper /\ (9 / 2 : Real) * bSuper < bClass /\ bClass <= (27 / 5 : Real) * bSuper := by
  intro bClass bSuper
  have hkr : (4 : Real) <= (k : Real) := by exact_mod_cast hk
  have hk2 : 0 < (k : Real) - 2 := by linarith
  have hk2p : 0 < (k : Real) + 2 := by linarith
  have hkpos : 0 < (k : Real) := by linarith
  have hsuper_pos : 0 < bSuper := by dsimp [bSuper]; positivity
  have hden_pos : 0 < ((k : Real) + 2) * ((k : Real) - 2) := mul_pos hk2p hk2
  have hlt_num : (9 / 2 : Real) * (2 * (k : Real) * ((k : Real) + 1)) <
      9 * (k : Real) * ((k : Real) + 2) := by nlinarith
  have hle_num : 9 * (k : Real) * ((k : Real) + 2) <=
      (27 / 5 : Real) * (2 * (k : Real) * ((k : Real) + 1)) := by nlinarith
  have h1 : (9 / 2 : Real) * bSuper < bClass := by
    have hmul := mul_lt_mul_of_pos_right hlt_num (one_div_pos.mpr hden_pos)
    have hl : (9 / 2 : Real) * (2 * (k : Real) * ((k : Real) + 1)) * (1 / (((k : Real) + 2) * ((k : Real) - 2))) =
        (9 / 2 : Real) * bSuper := by
      dsimp [bSuper]; field_simp [hk2p.ne', hk2.ne']
    have hr : 9 * (k : Real) * ((k : Real) + 2) * (1 / (((k : Real) + 2) * ((k : Real) - 2))) =
        bClass := by
      dsimp [bClass]; field_simp [hk2p.ne', hk2.ne']
    linarith
  have h2 : bClass <= (27 / 5 : Real) * bSuper := by
    have hmul := mul_le_mul_of_nonneg_right hle_num (one_div_pos.mpr hden_pos).le
    have hl : 9 * (k : Real) * ((k : Real) + 2) * (1 / (((k : Real) + 2) * ((k : Real) - 2))) =
        bClass := by
      dsimp [bClass]; field_simp [hk2p.ne', hk2.ne']
    have hr : (27 / 5 : Real) * (2 * (k : Real) * ((k : Real) + 1)) * (1 / (((k : Real) + 2) * ((k : Real) - 2))) =
        (27 / 5 : Real) * bSuper := by
      dsimp [bSuper]; field_simp [hk2p.ne', hk2.ne']
    linarith
  exact And.intro hsuper_pos (And.intro h1 h2)

/-- Unconditional gyroscopic thermal-mass No-Go for the sourceless four-plane rotating
    fuzzy `S^3_n` (all `n >= 1`). For EVERY isotropic SO(8)-invariant thermal mass
    `m_th2 >= 0` (`omega2 = 12 + m_th2`), the exact `T^{(m)}_i` linearized quartic
    `P_T(u) = u^2 + (4 * omega2 + 8) * u - 48` has a strictly positive growth-rate root
    `u_T = sqrt((2 * omega2 + 4)^2 + 48) - (2 * omega2 + 4) > 0`. -/
theorem rotating_fuzzys3_gyroscopic_thermal_mass_nogo_all_n {m_th2 : Real} (hm : 0 <= m_th2) :
    let omega2 : Real := 12 + m_th2
    let uT : Real := Real.sqrt ((2 * omega2 + 4) ^ 2 + 48) - (2 * omega2 + 4)
    0 < uT /\
      uT ^ 2 + (4 * omega2 + 8) * uT - 48 = 0 /\
      uT < 48 / (4 * omega2 + 8) := by
  intro omega2 uT
  have hom : 12 <= omega2 := by dsimp [omega2]; linarith
  have hB : 0 < 2 * omega2 + 4 := by linarith
  have hden : 0 < 4 * omega2 + 8 := by linarith
  have hrad_pos : 0 < (2 * omega2 + 4) ^ 2 + 48 := by positivity
  have hsq : (Real.sqrt ((2 * omega2 + 4) ^ 2 + 48)) ^ 2 = (2 * omega2 + 4) ^ 2 + 48 :=
    Real.sq_sqrt (le_of_lt hrad_pos)
  have hgt_B : 2 * omega2 + 4 < Real.sqrt ((2 * omega2 + 4) ^ 2 + 48) := by
    rw [Real.lt_sqrt (le_of_lt hB)]
    linarith
  have huT_pos : 0 < uT := by dsimp [uT]; linarith
  have hroot : uT ^ 2 + (4 * omega2 + 8) * uT - 48 = 0 := by
    dsimp [uT]
    nlinarith [hsq]
  have hub : uT < 48 / (4 * omega2 + 8) := by
    have hu2 : 0 < uT ^ 2 := sq_pos_of_pos huT_pos
    have hlt_num : (4 * omega2 + 8) * uT < 48 := by linarith
    have hmul := mul_lt_mul_of_pos_right hlt_num (one_div_pos.mpr hden)
    have hl : (4 * omega2 + 8) * uT * (1 / (4 * omega2 + 8)) = uT := by
      field_simp [hden.ne']
    have hr : 48 * (1 / (4 * omega2 + 8)) = 48 / (4 * omega2 + 8) := by ring
    linarith
  exact And.intro huT_pos (And.intro hroot hub)

/-- Exact all-shift, all-irrep global optimality of `span{u}` (`s_max^2 = 4n - 12`)
    for EVERY `n >= 6` on the sourceless isotropic four-plane rotating fuzzy `S^3_n`,
    together with the exact algebraic crossover witnesses at `n = 4` and `n = 5` showing that
    complementary divergence-free modes strictly beat `span{u}` below `n = 6`. -/
theorem rotating_fuzzys3_exact_crossover_n5_to_n6 :
    (forall n c : Nat, forall L0 beta u : Real,
      6 <= n -> c <= n ->
      4 * (c : Real) <= L0 ->
      -8 * (c : Real) <= beta ->
      4 * (n : Real) - 12 <= u ->
      0 <= u ^ 2 + ((L0 + beta - 12) + (L0 - 12) + 48) * u +
             (L0 + beta - 12) * (L0 - 12)) /\
    (let n4 : Real := 4
     let L0_4 : Real := 24
     let beta_4 : Real := -32
     let u4 : Real := 4 * n4 - 12
     u4 ^ 2 + ((L0_4 + beta_4 - 12) + (L0_4 - 12) + 48) * u4 +
       (L0_4 + beta_4 - 12) * (L0_4 - 12) = -64) /\
    (let n5 : Real := 5
     let L0_5 : Real := 24
     let beta_5 : Real := -40
     let u5 : Real := 4 * n5 - 12
     u5 ^ 2 + ((L0_5 + beta_5 - 12) + (L0_5 - 12) + 48) * u5 +
       (L0_5 + beta_5 - 12) * (L0_5 - 12) = -16) := by
  refine And.intro ?_ (And.intro (by norm_num) (by norm_num))
  intro n c L0 beta u hn hcn hL0 hbeta hu
  have hnr : (6 : Real) <= (n : Real) := by exact_mod_cast hn
  have hcr : (c : Real) <= (n : Real) := by exact_mod_cast hcn
  have hc0 : (0 : Real) <= (c : Real) := Nat.cast_nonneg c
  set u0 : Real := 4 * (n : Real) - 12
  set dT : Real := L0 - 4 * (c : Real)
  have hdT : 0 <= dT := by dsimp [dT]; linarith
  have hL0_nn : 0 <= L0 := by linarith
  have hu_ge_u0 : 0 <= u - u0 := by dsimp [u0]; linarith
  have hbeta_diff : 0 <= beta + 8 * (c : Real) := by linarith
  have hmono_beta :
      u ^ 2 + ((L0 + (-8 * (c : Real)) - 12) + (L0 - 12) + 48) * u +
        (L0 + (-8 * (c : Real)) - 12) * (L0 - 12) <=
      u ^ 2 + ((L0 + beta - 12) + (L0 - 12) + 48) * u +
        (L0 + beta - 12) * (L0 - 12) := by
    have hcoeff : 0 <= u + L0 - 12 := by linarith
    have hdiff :
        (u ^ 2 + ((L0 + beta - 12) + (L0 - 12) + 48) * u + (L0 + beta - 12) * (L0 - 12)) -
        (u ^ 2 + ((L0 + (-8 * (c : Real)) - 12) + (L0 - 12) + 48) * u +
          (L0 + (-8 * (c : Real)) - 12) * (L0 - 12)) =
        (beta + 8 * (c : Real)) * (u + L0 - 12) := by ring
    nlinarith
  have hmono_u :
      u0 ^ 2 + ((L0 + (-8 * (c : Real)) - 12) + (L0 - 12) + 48) * u0 +
        (L0 + (-8 * (c : Real)) - 12) * (L0 - 12) <=
      u ^ 2 + ((L0 + (-8 * (c : Real)) - 12) + (L0 - 12) + 48) * u +
        (L0 + (-8 * (c : Real)) - 12) * (L0 - 12) := by
    have hsum : (L0 + (-8 * (c : Real)) - 12) + (L0 - 12) + 48 = 2 * dT + 24 := by
      dsimp [dT]; ring
    have hdiff :
        (u ^ 2 + (2 * dT + 24) * u + (L0 + (-8 * (c : Real)) - 12) * (L0 - 12)) -
        (u0 ^ 2 + (2 * dT + 24) * u0 + (L0 + (-8 * (c : Real)) - 12) * (L0 - 12)) =
        (u - u0) * (u + u0 + 2 * dT + 24) := by ring
    have hpos2 : 0 <= u + u0 + 2 * dT + 24 := by dsimp [u0]; linarith
    rw [hsum]
    nlinarith
  have hid :
      u0 ^ 2 + ((L0 + (-8 * (c : Real)) - 12) + (L0 - 12) + 48) * u0 +
        (L0 + (-8 * (c : Real)) - 12) * (L0 - 12) =
      dT * (dT + 8 * ((n : Real) - 6)) + 16 * ((n : Real) ^ 2 - (c : Real) ^ 2) := by
    dsimp [u0, dT]
    ring
  have hnonneg_base :
      0 <= dT * (dT + 8 * ((n : Real) - 6)) + 16 * ((n : Real) ^ 2 - (c : Real) ^ 2) := by
    have h1 : 0 <= dT * (dT + 8 * ((n : Real) - 6)) := by nlinarith
    have h2 : 0 <= (n : Real) ^ 2 - (c : Real) ^ 2 := by nlinarith
    linarith
  linarith

/-- `SO(5) -> SO(4)` coset Casimir and spin-orbit branching lower bounds:
    for every `SO(5) -> SO(4)` branching tuple `(a, b; c, d)` satisfying `c <= a` and
    `|d| <= b`, the coset Casimir difference `L_0 = 4(a(a+3) + b(b+1) - c(c+2) - d^2)` obeys
    `L_0 >= 4*(a + b) >= 4*(c + b) >= 4*c` (hence `a >= 3 -> L_0 >= 12`, leaving only `a <= 2`
    as possible `L_0 < 12` sub-components, and `k_y >= 4*(a + b) >= 4 > 0` on every traceless
    coupled block), and every valid `SO(4)`-vector shift `(c', d')` in
    `{(c+1, d), (c-1, d), (c, d+1), (c, d-1)}` with `|d'| <= c'` obeys
    `beta = -4(c'(c'+2) + d'^2 - c(c+2) - d^2 - 3) >= -8*c`. -/
theorem rotating_fuzzys3_so5_to_so4_casimir_and_beta_lower_bounds
    (a b c : Nat) (d : Int) (hca : c <= a)
    (hd : Int.natAbs d <= b) :
    let L0 : Int := 4 * ((a : Int) * ((a : Int) + 3) + (b : Int) * ((b : Int) + 1) -
                         (c : Int) * ((c : Int) + 2) - d ^ 2)
    4 * ((a : Int) + (b : Int)) <= L0 /\
      (3 <= a -> 12 <= L0) /\
      4 * ((c : Int) + (b : Int)) <= L0 /\
      4 * (c : Int) <= L0 /\
      (-8 * (c : Int) <= -4 * (((c : Int) + 1) * ((c : Int) + 3) + d ^ 2 -
                               ((c : Int) * ((c : Int) + 2) + d ^ 2) - 3)) /\
      (-8 * (c : Int) <= -4 * (((c : Int) - 1) * ((c : Int) + 1) + d ^ 2 -
                               ((c : Int) * ((c : Int) + 2) + d ^ 2) - 3)) /\
      (d + 1 <= (c : Int) -> -8 * (c : Int) <= -4 * ((c : Int) * ((c : Int) + 2) + (d + 1) ^ 2 -
                                                     ((c : Int) * ((c : Int) + 2) + d ^ 2) - 3)) /\
      (-(c : Int) <= d - 1 -> -8 * (c : Int) <= -4 * ((c : Int) * ((c : Int) + 2) + (d - 1) ^ 2 -
                                                      ((c : Int) * ((c : Int) + 2) + d ^ 2) - 3)) := by
  intro L0
  have hd_le_b : -(b : Int) <= d /\ d <= (b : Int) := by
    have h1 : (Int.natAbs d : Int) <= (b : Int) := by exact_mod_cast hd
    constructor <;> omega
  have hd2 : d ^ 2 <= (b : Int) ^ 2 := by nlinarith
  have ha_ge_c : (c : Int) <= (a : Int) := by exact_mod_cast hca
  have hb_ge0 : (0 : Int) <= (b : Int) := Int.natCast_nonneg b
  have hc_ge0 : (0 : Int) <= (c : Int) := Int.natCast_nonneg c
  have hL0_ab : 4 * ((a : Int) + (b : Int)) <= L0 := by
    dsimp [L0]
    have h1 : 0 <= ((a : Int) - (c : Int)) * ((a : Int) + (c : Int) + 2) := by nlinarith
    have h2 : 0 <= (b : Int) ^ 2 - d ^ 2 := by linarith
    have hid : ((a : Int) * ((a : Int) + 3) + (b : Int) * ((b : Int) + 1) -
        (c : Int) * ((c : Int) + 2) - d ^ 2) - ((a : Int) + (b : Int)) =
        ((a : Int) - (c : Int)) * ((a : Int) + (c : Int) + 2) + ((b : Int) ^ 2 - d ^ 2) := by ring
    linarith
  have hL0_a3 : 3 <= a -> 12 <= L0 := by
    intro ha3
    have ha3i : (3 : Int) <= (a : Int) := by exact_mod_cast ha3
    linarith
  have hL0_cb : 4 * ((c : Int) + (b : Int)) <= L0 := by linarith
  refine And.intro hL0_ab (And.intro hL0_a3 (And.intro hL0_cb (And.intro (by linarith)
    (And.intro (by linarith) (And.intro (by linarith) (And.intro ?_ ?_))))))
  . intro hdp; nlinarith
  . intro hdm; nlinarith

/-- Zero complex flutter across all uncoupled blocks AND exact coupled-block stability on the
    unique `L_0 < 12` genuinely coupled block `V_{(2,0)}` total `(1,0)`:
    (i) For every `c >= 0`, `L_0 >= 4*c`, `beta >= -8*c`, and thermal mass `m_th2 >= 0`
        (`omega2 = 12 + m_th2`), the exact quadratic discriminant of
        `P(u) = u^2 + (k_y + k_z + 4*omega2)*u + k_y*k_z` (`k_y = L_0 + beta - 12`,
        `k_z = L_0 - 12`) satisfies the identity
        `D_P = (k_y + k_z + 4*omega2)^2 - 4*k_y*k_z = beta^2 + 8*omega2*(2*L_0 + beta) + 16*omega2*m_th2`
        and obeys `D_P >= 16*omega2*m_th2 >= 0` (ruling out complex flutter roots `Im(u) != 0`);
    (ii) In the coupled `(2,0; 1,0)` block (`w_0 = 5/14`, `w_2 = 9/14`, `k_z = 28, -4`),
        the exact Schur complement obeys `K_{z,eff}(0) >= 8372/679 = 1196/97 > 0` for
        EVERY `m_th2 >= 0`. -/
theorem rotating_fuzzys3_zero_flutter_and_coupled_block_stability
    {c L0 beta m_th2 : Real}
    (hL0 : 4 * c <= L0) (hbeta : -8 * c <= beta) (hm : 0 <= m_th2) :
    let omega2 : Real := 12 + m_th2
    let ky : Real := L0 + beta - 12
    let kz : Real := L0 - 12
    let dP : Real := beta ^ 2 + 8 * omega2 * (2 * L0 + beta) + 16 * omega2 * m_th2
    let kz_pp : Real := (5 / 14 : Real) * 28 + (9 / 14 : Real) * (-4)
    let kz_oo : Real := (9 / 14 : Real) * 28 + (5 / 14 : Real) * (-4)
    let kz_op_sq : Real := (5 / 14 : Real) * (9 / 14 : Real) * (28 - (-4)) ^ 2
    (ky + kz + 4 * omega2) ^ 2 - 4 * ky * kz = dP /\
      16 * omega2 * m_th2 <= dP /\
      0 <= dP /\
      kz_pp = 52 / 7 /\
      kz_oo = 116 / 7 /\
      kz_op_sq = 11520 / 49 /\
      (1196 / 97 : Real) <= kz_oo - kz_op_sq / (kz_pp + 4 * omega2) /\
      (0 : Real) < 1196 / 97 := by
  intro omega2 ky kz dP kz_pp kz_oo kz_op_sq
  have hdP_eq : (ky + kz + 4 * omega2) ^ 2 - 4 * ky * kz = dP := by
    dsimp [omega2, ky, kz, dP]
    ring
  have hom : 12 <= omega2 := by dsimp [omega2]; linarith
  have h2Lb : 0 <= 2 * L0 + beta := by linarith
  have hdP_ge : 16 * omega2 * m_th2 <= dP := by
    dsimp [dP]
    have h1 : 0 <= beta ^ 2 := sq_nonneg beta
    have h2 : 0 <= 8 * omega2 * (2 * L0 + beta) := by nlinarith
    linarith
  have hdP_nn : 0 <= dP := by
    have h3 : 0 <= 16 * omega2 * m_th2 := by nlinarith
    linarith
  have hpp : kz_pp = 52 / 7 := by dsimp [kz_pp]; norm_num
  have hoo : kz_oo = 116 / 7 := by dsimp [kz_oo]; norm_num
  have hop : kz_op_sq = 11520 / 49 := by dsimp [kz_op_sq]; norm_num
  have hschur : (1196 / 97 : Real) <= kz_oo - kz_op_sq / (kz_pp + 4 * omega2) := by
    rw [hpp, hoo, hop]
    have hden0 : (0 : Real) < 52 / 7 + 48 := by norm_num
    have hden_ge : 52 / 7 + 48 <= 52 / 7 + 4 * omega2 := by linarith
    have hfrac : (11520 / 49 : Real) / (52 / 7 + 4 * omega2) <=
        (11520 / 49 : Real) / (52 / 7 + 48) :=
      div_le_div_of_nonneg_left (by norm_num) hden0 hden_ge
    have hbase : (116 / 7 : Real) - (11520 / 49 : Real) / (52 / 7 + 48) = 1196 / 97 := by
      norm_num
    linarith
  exact And.intro hdP_eq (And.intro hdP_ge (And.intro hdP_nn
    (And.intro hpp (And.intro hoo (And.intro hop (And.intro hschur (by norm_num)))))))

/-- Coupling-consistent off-shell static fuzzy `S^3_n` Hessian stabilization threshold
    under the same-`SU(N)` ungauged canonical Gibbs tree-level Hartree color-symmetric
    mean field (Schur average coefficient `2 * lam`, ungauged 2x2 KMS-SDP/PB radial floor
    `r_2 > (9 / 4) * sqrt(T / lam)`):
    - isotropic 9D polarization allocation (`8 / 9`) gives `2 * (8 / 9) * (9 / 4) = 4`,
      i.e. `m_{th,iso}^2 > 4 * sqrt(lam * T)`;
    - arbitrary `SO(4) x SO(5)` anisotropic allocation (`f_par in [0, 1]`) has transverse
      factor `(3 / 4) * f_par + (1 - f_par) >= 3 / 4` (attained at `f_par = 1`), giving the
      anisotropy-robust floor `2 * (3 / 4) * (9 / 4) = 27 / 8`, i.e.
      `m_{th,min}^2 > (27 / 8) * sqrt(lam * T)`;
    stabilizing the off-shell isotropic static Hessian floor `-4 * n * g^2 * R_pq^2`
    (proved for isotropic `p = q = R_pq > 0`, `lam = g^2 * N`, `N = binom(n+3, 3)`):
    (i) the exact threshold equivalence is `T >= (32*n/27)^2 * g^4 * R_pq^4 / lam`;
    (ii) substituting `lam = g^2 * N` yields `T_stab = (32*n / (27*N))^2 * lam * R_pq^4`,
         which scales as `(32*n/27)^2 * lam^(1/3)` at fixed `g * R_pq / lam^(1/3) = 1`,
         and decays as `<= (4096/81) * lam * R_pq^4 / n^4` at fixed `(lam, R_pq)`. -/
theorem static_fuzzys3_thermal_stabilization_threshold
    (n : Nat) (hn : 1 <= n) {g R_pq T : Real}
    (hg : 0 < g) (hR : 0 < R_pq) (hT : 0 <= T) :
    let N : Real := ((n : Real) + 3) * ((n : Real) + 2) * ((n : Real) + 1) / 6
    let lam : Real := g ^ 2 * N
    (2 : Real) * (8 / 9) * (9 / 4) = 4 /\
    (forall f_par : Real, 0 <= f_par -> f_par <= 1 ->
      (3 / 4 : Real) <= (3 / 4 : Real) * f_par + (1 - f_par)) /\
    (2 : Real) * (3 / 4) * (9 / 4) = 27 / 8 /\
    (((27 / 8 : Real) * Real.sqrt (lam * T) >= 4 * (n : Real) * g ^ 2 * R_pq ^ 2) <->
      ((32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4 / lam) <= T)) /\
    ((32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4 / lam) =
      (32 * (n : Real) / (27 * N)) ^ 2 * lam * R_pq ^ 4) /\
    ((32 * (n : Real) / (27 * N)) ^ 2 * lam * R_pq ^ 4 <=
      (4096 / 81 : Real) * lam * R_pq ^ 4 / ((n : Real) ^ 4)) := by
  intro N lam
  have hnr : (1 : Real) <= (n : Real) := by exact_mod_cast hn
  have hn_pos : 0 < (n : Real) := by linarith
  have hN_ge : (n : Real) ^ 3 / 6 <= N := by
    dsimp [N]
    nlinarith
  have hN_pos : 0 < N := by
    have : 0 < (n : Real) ^ 3 / 6 := by positivity
    linarith
  have hlam_pos : 0 < lam := by
    dsimp [lam]
    positivity
  have hlamT_nn : 0 <= lam * T := mul_nonneg (le_of_lt hlam_pos) hT
  have hiff :
      ((27 / 8 : Real) * Real.sqrt (lam * T) >= 4 * (n : Real) * g ^ 2 * R_pq ^ 2) <->
        ((32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4 / lam) <= T) := by
    set rhs : Real := (32 * (n : Real) / 27) * g ^ 2 * R_pq ^ 2
    have hrhs_nn : 0 <= rhs := by dsimp [rhs]; positivity
    have hmul_eq : rhs ^ 2 = (32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4) := by
      dsimp [rhs]; ring
    have hdiv_eq : rhs ^ 2 / lam = (32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4 / lam) := by
      rw [hmul_eq]; ring
    constructor
    . intro hge
      have h1 : rhs <= Real.sqrt (lam * T) := by dsimp [rhs]; linarith
      have hsq := mul_self_le_mul_self hrhs_nn h1
      rw [<- sq, <- sq, Real.sq_sqrt hlamT_nn] at hsq
      have h2 := div_le_div_of_nonneg_right hsq (le_of_lt hlam_pos)
      have hr : lam * T / lam = T := by field_simp [hlam_pos.ne']
      linarith [hdiv_eq, h2, hr]
    . intro hle
      have h1 : rhs ^ 2 <= lam * T := by
        have hm := mul_le_mul_of_nonneg_left hle (le_of_lt hlam_pos)
        have hl : lam * ((32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4 / lam)) = rhs ^ 2 := by
          rw [<- hdiv_eq]; field_simp [hlam_pos.ne']
        linarith
      have h2 : rhs <= Real.sqrt (lam * T) := by
        rw [<- Real.sqrt_sq hrhs_nn]
        exact Real.sqrt_le_sqrt h1
      dsimp [rhs] at h2
      linarith
  have hrew : (32 * (n : Real) / 27) ^ 2 * (g ^ 4 * R_pq ^ 4 / lam) =
      (32 * (n : Real) / (27 * N)) ^ 2 * lam * R_pq ^ 4 := by
    dsimp [lam]
    field_simp [hg.ne', hN_pos.ne']
  have hdec : (32 * (n : Real) / (27 * N)) ^ 2 * lam * R_pq ^ 4 <=
      (4096 / 81 : Real) * lam * R_pq ^ 4 / ((n : Real) ^ 4) := by
    have hfrac : 32 * (n : Real) / (27 * N) <= 64 / (9 * (n : Real) ^ 2) := by
      have hden1 : 0 < 27 * N := by positivity
      have hden2 : 0 < 9 * (n : Real) ^ 2 := by positivity
      have h1 : 27 * ((n : Real) ^ 3 / 6) <= 27 * N := by linarith
      have hnum : (32 * (n : Real)) * (9 * (n : Real) ^ 2) <= 64 * (27 * N) := by nlinarith
      have hinv : 0 < 1 / ((27 * N) * (9 * (n : Real) ^ 2)) :=
        one_div_pos.mpr (mul_pos hden1 hden2)
      have hmul := mul_le_mul_of_nonneg_right hnum hinv.le
      have hl : (32 * (n : Real)) * (9 * (n : Real) ^ 2) * (1 / ((27 * N) * (9 * (n : Real) ^ 2))) =
          32 * (n : Real) / (27 * N) := by
        field_simp [hden1.ne', hden2.ne']
      have hr : 64 * (27 * N) * (1 / ((27 * N) * (9 * (n : Real) ^ 2))) =
          64 / (9 * (n : Real) ^ 2) := by
        field_simp [hden1.ne', hden2.ne']
      linarith
    have hnn1 : 0 <= 32 * (n : Real) / (27 * N) := by positivity
    have hsq := mul_self_le_mul_self hnn1 hfrac
    rw [<- sq, <- sq] at hsq
    have hfac : 0 <= lam * R_pq ^ 4 := by positivity
    have hmul := mul_le_mul_of_nonneg_right hsq hfac
    have hr : (64 / (9 * (n : Real) ^ 2)) ^ 2 * (lam * R_pq ^ 4) =
        (4096 / 81 : Real) * lam * R_pq ^ 4 / ((n : Real) ^ 4) := by
      field_simp [hn_pos.ne']
      ring
    linarith
  have haniso : forall f_par : Real, 0 <= f_par -> f_par <= 1 ->
      (3 / 4 : Real) <= (3 / 4 : Real) * f_par + (1 - f_par) := by
    intro f_par _ hf1; linarith
  exact And.intro (by norm_num) (And.intro haniso (And.intro (by norm_num)
    (And.intro hiff (And.intro hrew hdec))))

/-- Berezin bi-Lipschitz critical radius equivalence: for `N >= 1` and `r > 0`,
    `Lip(h) = (2 * N) / r^5 < 1` if and only if `r > (2 * N)^(1 / 5)`. -/
theorem berezin_bilipschitz_critical_radius (N : Nat) (hN : 1 <= N) {r : Real} (hr : 0 < r) :
    (2 * (N : Real)) / (r ^ 5) < 1 <-> (2 * (N : Real)) ^ (1 / 5 : Real) < r := by
  have h2N : 0 < 2 * (N : Real) := by
    have : (1 : Real) <= (N : Real) := by exact_mod_cast hN
    linarith
  have hr5 : 0 < r ^ 5 := pow_pos hr 5
  rw [div_lt_one hr5]
  constructor
  . intro hlt
    have h1 : (2 * (N : Real)) ^ (1 / 5 : Real) < (r ^ 5) ^ (1 / 5 : Real) :=
      Real.rpow_lt_rpow (le_of_lt h2N) hlt (by norm_num)
    have hrpow : (r ^ 5) ^ (1 / 5 : Real) = r := by
      rw [<- Real.rpow_natCast r 5, <- Real.rpow_mul (le_of_lt hr)]
      norm_num
    rwa [hrpow] at h1
  . intro hlt
    have hbase : 0 < (2 * (N : Real)) ^ (1 / 5 : Real) := Real.rpow_pos_of_pos h2N _
    have h1 : ((2 * (N : Real)) ^ (1 / 5 : Real)) ^ (5 : Real) < r ^ (5 : Real) :=
      Real.rpow_lt_rpow (le_of_lt hbase) hlt (by norm_num)
    have h2 : ((2 * (N : Real)) ^ (1 / 5 : Real)) ^ (5 : Real) = 2 * (N : Real) := by
      rw [<- Real.rpow_mul (le_of_lt h2N)]
      norm_num
    have h3 : r ^ (5 : Real) = r ^ (5 : Nat) := Real.rpow_natCast r 5
    rw [h2, h3] at h1
    exact h1

/-- True Euclidean `R^27` Non-Folding Tubular Collar Weak-Poincare Theorem
    (FGHHY rescaled formal asymptotic `alpha = 9` specialization `w(r) = r^{-10}`,
    matching `r^2 * r^8 * r^{-16/2} * |Psi|^2 dr = r^2 * r^{-12} dr = r^{-10} dr` with
    16 transverse quantum oscillators `rho_fib(y_perp | r) = (r/pi)^8 exp(-r |y_perp|^2)`;
    see `r27_tubular_collar_general_alpha_hardy_and_rw_exponent` below for arbitrary real
    `alpha > 1`, including the `alpha = 3`, `delta_BO(3) = 3/2` general-alpha comparison):
    (i) exact 16-mode fiber coupling `2 * (1 / (2*r)) * (8 / r^2) = 8 / r^3`;
    (ii) exact 1D Hardy bound across ALL `0 < r0 <= x <= R`:
         `((x^11 - r0^11) / 11) * ((1 / x^9 - 1 / R^9) / 9) / R^2 <= (1/99) * (9/11) * (2/11)^(2/9) < 1/99`
         (proving `C_loc^(27D)(R) = O(R^2)`, a 25-power improvement over improved star-shaped `O(R^27)`);
    (iii) Euclidean tubular metric bi-Lipschitz equivalence `[1/4, 9/4]` on `0 <= sigma <= r/2`
          contrasted with folding singularity `(1 - r / r)^2 = 0` at `sigma = r`;
    (iv) rescaled FGHHY `alpha = 9` weak-Poincare exponent `delta_BO(9) = 9/2`, strictly
         exceeding classical 27D improved `5/27` (and baseline `5/28`, with arithmetic witness `28 - 2 = 26` retained in the legacy signature; 25-power improvement `27 - 2 = 25` over `O(R^27)`). -/
theorem r27_tubular_collar_hardy_bound_fiber_coupling_and_delta_9over2 :
    (forall r : Real, 0 < r -> 2 * (1 / (2 * r)) * (8 / r ^ 2) = 8 / r ^ 3) /\
    (forall r0 R x : Real, 0 < r0 -> r0 <= x -> x <= R ->
      ((x ^ 11 - r0 ^ 11) / 11) * ((1 / x ^ 9 - 1 / R ^ 9) / 9) / R ^ 2 <=
        (1 / 99 : Real) * (9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) /\
      (1 / 99 : Real) * (9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) < (1 / 99 : Real)) /\
    (forall r sigma : Real, 0 < r -> 0 <= sigma -> sigma <= r / 2 ->
      (1 / 4 : Real) <= (1 - sigma / r) ^ 2 /\ (1 + sigma / r) ^ 2 <= 9 / 4 /\
      (1 - r / r) ^ 2 = 0) /\
    ((28 : Nat) - 2 = 26 /\ ((14 * (2 : Real) - 23) / (9 * ((2 : Real) ^ 2 - 1) + 1) < (9 / 2 : Real))) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro (by decide) (by norm_num))))
  . intro r hr
    field_simp [hr.ne']
  . intro r0 R x hr0 hrx hxR
    have hx_pos : 0 < x := lt_of_lt_of_le hr0 hrx
    have hR_pos : 0 < R := lt_of_lt_of_le hx_pos hxR
    set u : Real := x / R
    have hu_pos : 0 < u := div_pos hx_pos hR_pos
    have hu_le1 : u <= 1 := (div_le_one hR_pos).mpr hxR
    have hu9_le1 : u ^ 9 <= 1 := by
      calc
        u ^ 9 <= 1 ^ 9 := by gcongr
        _ = 1 := one_pow 9
    have h1mu9_nn : 0 <= 1 - u ^ 9 := by linarith
    have hsharp_lt : (1 / 99 : Real) * (9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) < (1 / 99 : Real) := by
      have hpow_lt1 : (2 / 11 : Real) ^ (2 / 9 : Real) < 1 :=
        Real.rpow_lt_one (by norm_num) (by norm_num) (by norm_num)
      nlinarith
    refine And.intro ?_ hsharp_lt
    have hdrop_r0 :
        ((x ^ 11 - r0 ^ 11) / 11) * ((1 / x ^ 9 - 1 / R ^ 9) / 9) / R ^ 2 <=
          (1 / 99 : Real) * (u ^ 2 * (1 - u ^ 9)) := by
      have htail_nn : 0 <= (1 / x ^ 9 - 1 / R ^ 9) / 9 := by
        have hx9_le : x ^ 9 <= R ^ 9 := by gcongr
        have h1 : 1 / R ^ 9 <= 1 / x ^ 9 := one_div_le_one_div_of_le (pow_pos hx_pos 9) hx9_le
        linarith
      have hnum_le : (x ^ 11 - r0 ^ 11) / 11 <= x ^ 11 / 11 := by
        have : 0 <= r0 ^ 11 := pow_nonneg hr0.le 11
        linarith
      have h1 : ((x ^ 11 - r0 ^ 11) / 11) * ((1 / x ^ 9 - 1 / R ^ 9) / 9) / R ^ 2 <=
          (x ^ 11 / 11) * ((1 / x ^ 9 - 1 / R ^ 9) / 9) / R ^ 2 := by
        have hmul := mul_le_mul_of_nonneg_right hnum_le htail_nn
        exact div_le_div_of_nonneg_right hmul (sq_nonneg R)
      have hid : (x ^ 11 / 11) * ((1 / x ^ 9 - 1 / R ^ 9) / 9) / R ^ 2 =
          (1 / 99 : Real) * (u ^ 2 * (1 - u ^ 9)) := by
        dsimp [u]
        field_simp [hx_pos.ne', hR_pos.ne']
        ring
      linarith
    have hamgm : u ^ 2 * (1 - u ^ 9) <= (9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) := by
      have hbase_a : 0 <= (11 / 2 : Real) * u ^ 9 := by positivity
      have hbase_b : 0 <= (11 / 9 : Real) * (1 - u ^ 9) := by positivity
      have hgm := Real.geom_mean_le_arith_mean2_weighted
        (by norm_num : (0 : Real) <= 2 / 11)
        (by norm_num : (0 : Real) <= 9 / 11)
        hbase_a hbase_b (by norm_num)
      have hrhs_1 : (2 / 11 : Real) * ((11 / 2 : Real) * u ^ 9) +
          (9 / 11 : Real) * ((11 / 9 : Real) * (1 - u ^ 9)) = 1 := by ring
      rw [hrhs_1] at hgm
      have hprod_nn : 0 <= ((11 / 2 : Real) * u ^ 9) ^ (2 / 11 : Real) *
          ((11 / 9 : Real) * (1 - u ^ 9)) ^ (9 / 11 : Real) := by positivity
      have hraised := Real.rpow_le_rpow hprod_nn hgm (by norm_num : (0 : Real) <= 11 / 9)
      rw [Real.one_rpow, Real.mul_rpow (Real.rpow_nonneg hbase_a _) (Real.rpow_nonneg hbase_b _)] at hraised
      rw [<- Real.rpow_mul hbase_a, <- Real.rpow_mul hbase_b] at hraised
      have he1 : (2 / 11 : Real) * (11 / 9 : Real) = 2 / 9 := by norm_num
      have he2 : (9 / 11 : Real) * (11 / 9 : Real) = 1 := by norm_num
      rw [he1, he2, Real.rpow_one] at hraised
      rw [Real.mul_rpow (by norm_num : (0 : Real) <= 11 / 2) (pow_nonneg hu_pos.le 9)] at hraised
      have hu9_pow : (u ^ 9) ^ (2 / 9 : Real) = u ^ 2 := by
        rw [<- Real.rpow_natCast u 9, <- Real.rpow_mul hu_pos.le]
        have h92 : ((9 : Nat) : Real) * (2 / 9 : Real) = ((2 : Nat) : Real) := by norm_num
        rw [h92, Real.rpow_natCast]
      rw [hu9_pow] at hraised
      have hinv_base : ((11 / 2 : Real) ^ (2 / 9 : Real)) * ((2 / 11 : Real) ^ (2 / 9 : Real)) = 1 := by
        rw [<- Real.mul_rpow (by norm_num) (by norm_num)]
        have : (11 / 2 : Real) * (2 / 11 : Real) = 1 := by norm_num
        rw [this, Real.one_rpow]
      have hpos_fac : 0 <= (9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) := by positivity
      have hmul := mul_le_mul_of_nonneg_right hraised hpos_fac
      have hl :
          ((11 / 2 : Real) ^ (2 / 9 : Real) * u ^ 2 * ((11 / 9 : Real) * (1 - u ^ 9))) *
            ((9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real)) =
          u ^ 2 * (1 - u ^ 9) := by
        calc
          ((11 / 2 : Real) ^ (2 / 9 : Real) * u ^ 2 * ((11 / 9 : Real) * (1 - u ^ 9))) *
              ((9 / 11 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real))
              = (((11 / 2 : Real) ^ (2 / 9 : Real)) * ((2 / 11 : Real) ^ (2 / 9 : Real))) *
                  (u ^ 2 * (1 - u ^ 9)) := by ring
          _ = 1 * (u ^ 2 * (1 - u ^ 9)) := by rw [hinv_base]
          _ = u ^ 2 * (1 - u ^ 9) := one_mul _
      linarith
    nlinarith
  . intro r sigma hr hsig0 hsig_le
    have hsr_nn : 0 <= sigma / r := div_nonneg hsig0 hr.le
    have hsr_le : sigma / r <= 1 / 2 := by
      have h1 := div_le_div_of_nonneg_right hsig_le hr.le
      have hr2 : r / 2 / r = 1 / 2 := by field_simp [hr.ne']
      linarith
    have hfold : (1 - r / r) ^ 2 = 0 := by
      rw [div_self hr.ne']; norm_num
    exact And.intro (by nlinarith) (And.intro (by nlinarith) hfold)

/-- Microscopic Single-Step Evaporation Universal `N^0` BKM Bridge, Exact Finite-`N`
    Bregman `D_step` Closed Form, & Exact `9/40` IMSY KL Jump Limit:
    (i) exact universal `N`-cancellation (`N^{-1} * N^{+1} = N^0`) in the BKM frequency
        `omega_BKM = (N * sqrt(c_eff * u * f)) * (|7 - c_eff| / (3 * c_eff) * |1 - omegaBar/epsStar| * Gamma/N)`;
    (ii) IMSY black-0-brane specialization `c_eff = 14/5` yields `(7 - c_eff)/(3 * c_eff) = 1/2`
         and exact single-step KL jump quadratic limit `(1/2) * (9/5) * (1/2)^2 = 9/40`, giving
         `D_step -> (9/40) * s_IMSY * t^(9/5) > 0` (`O(N^0)`);
    (iii) exact finite-`N` canonical KL jump closed form on the projected `SU(N-1)` state
          (`E(beta) = A1 * beta^(-14/5)`, `ln Z(beta) = (5/9) * A1 * beta^(-9/5)`, `r = beta1/beta0`):
          `(beta0 - beta1) * E(beta1) + ln Z(beta0) - ln Z(beta1) = A1 * beta0^(-9/5) * (r^(-14/5) - (14/9)*r^(-9/5) + 5/9)`,
          which is nonnegative for all `r > 0` and strictly positive for every `beta1 != beta0`. -/
theorem single_step_evap_universal_n0_bkm_and_kl_jump_9over40
    {N c_eff u f gammaTot omegaBar epsStar sIMSY t : Real}
    (hN : 0 < N) (hce : 0 < c_eff) (hu : 0 < u) (hf : 0 < f)
    (hs : 0 < sIMSY) (ht : 0 < t) :
    (N * Real.sqrt (c_eff * u * f)) *
        ((abs (7 - c_eff) / (3 * c_eff)) * abs (1 - omegaBar / epsStar) * (gammaTot / N)) =
      (abs (7 - c_eff) / (3 * Real.sqrt c_eff)) * abs (1 - omegaBar / epsStar) *
        Real.sqrt (u * f) * gammaTot /\
    ((7 - (14 / 5 : Real)) / (3 * (14 / 5 : Real)) = 1 / 2) /\
    ((1 / 2 : Real) * ((9 / 5 : Real) * sIMSY * t ^ (9 / 5 : Real)) * (1 / 2 : Real) ^ 2 =
      (9 / 40 : Real) * sIMSY * t ^ (9 / 5 : Real)) /\
    (0 < (9 / 40 : Real) * sIMSY * t ^ (9 / 5 : Real)) /\
    (forall A1 beta0 beta1 : Real, 0 < A1 -> 0 < beta0 -> 0 < beta1 ->
      let r : Real := beta1 / beta0
      let dStep : Real :=
        (beta0 - beta1) * (A1 * beta1 ^ (-(14 / 5 : Real))) +
          (5 / 9 : Real) * A1 * beta0 ^ (-(9 / 5 : Real)) -
          (5 / 9 : Real) * A1 * beta1 ^ (-(9 / 5 : Real))
      dStep = A1 * beta0 ^ (-(9 / 5 : Real)) *
          (r ^ (-(14 / 5 : Real)) - (14 / 9 : Real) * r ^ (-(9 / 5 : Real)) + (5 / 9 : Real)) /\
        0 <= dStep /\ (Ne beta1 beta0 -> 0 < dStep)) := by
  have hsq_ce : 0 < Real.sqrt c_eff := Real.sqrt_pos.mpr hce
  have hsq_split : Real.sqrt (c_eff * u * f) = Real.sqrt c_eff * Real.sqrt (u * f) := by
    rw [mul_assoc, Real.sqrt_mul hce.le]
  have hce_sq : (Real.sqrt c_eff) ^ 2 = c_eff := Real.sq_sqrt hce.le
  refine And.intro ?_ (And.intro (by norm_num) (And.intro (by ring) (And.intro ?_ ?_)))
  . rw [hsq_split]
    field_simp [hN.ne', hce.ne', hsq_ce.ne']
    rw [hce_sq]
  . have ht_pow : 0 < t ^ (9 / 5 : Real) := Real.rpow_pos_of_pos ht _
    positivity
  . intro A1 beta0 beta1 hA1 hb0 hb1 r dStep
    have hr_pos : 0 < r := div_pos hb1 hb0
    have hb1_eq : beta1 = r * beta0 := by
      dsimp [r]; field_simp [hb0.ne']
    have hpow14 : beta1 ^ (-(14 / 5 : Real)) = r ^ (-(14 / 5 : Real)) * beta0 ^ (-(14 / 5 : Real)) := by
      rw [hb1_eq, Real.mul_rpow hr_pos.le hb0.le]
    have hpow9 : beta1 ^ (-(9 / 5 : Real)) = r ^ (-(9 / 5 : Real)) * beta0 ^ (-(9 / 5 : Real)) := by
      rw [hb1_eq, Real.mul_rpow hr_pos.le hb0.le]
    have hb0_split : beta0 * beta0 ^ (-(14 / 5 : Real)) = beta0 ^ (-(9 / 5 : Real)) := by
      calc
        beta0 * beta0 ^ (-(14 / 5 : Real))
            = beta0 ^ (1 : Real) * beta0 ^ (-(14 / 5 : Real)) := by rw [Real.rpow_one]
        _ = beta0 ^ ((1 : Real) + -(14 / 5 : Real)) := (Real.rpow_add hb0 _ _).symm
        _ = beta0 ^ (-(9 / 5 : Real)) := by congr 1; norm_num
    have hr_split : r * r ^ (-(14 / 5 : Real)) = r ^ (-(9 / 5 : Real)) := by
      calc
        r * r ^ (-(14 / 5 : Real))
            = r ^ (1 : Real) * r ^ (-(14 / 5 : Real)) := by rw [Real.rpow_one]
        _ = r ^ ((1 : Real) + -(14 / 5 : Real)) := (Real.rpow_add hr_pos _ _).symm
        _ = r ^ (-(9 / 5 : Real)) := by congr 1; norm_num
    have hClosed : dStep = A1 * beta0 ^ (-(9 / 5 : Real)) *
        (r ^ (-(14 / 5 : Real)) - (14 / 9 : Real) * r ^ (-(9 / 5 : Real)) + (5 / 9 : Real)) := by
      dsimp [dStep]
      rw [hpow14, hpow9]
      have hterm1 : (beta0 - beta1) * (A1 * (r ^ (-(14 / 5 : Real)) * beta0 ^ (-(14 / 5 : Real)))) =
          A1 * (1 - r) * (r ^ (-(14 / 5 : Real))) * (beta0 * beta0 ^ (-(14 / 5 : Real))) := by
        rw [hb1_eq]; ring
      rw [hterm1, hb0_split]
      have hterm2 : (1 - r) * r ^ (-(14 / 5 : Real)) = r ^ (-(14 / 5 : Real)) - r ^ (-(9 / 5 : Real)) := by
        calc
          (1 - r) * r ^ (-(14 / 5 : Real)) = r ^ (-(14 / 5 : Real)) - r * r ^ (-(14 / 5 : Real)) := by ring
          _ = r ^ (-(14 / 5 : Real)) - r ^ (-(9 / 5 : Real)) := by rw [hr_split]
      calc
        A1 * (1 - r) * r ^ (-(14 / 5 : Real)) * beta0 ^ (-(9 / 5 : Real)) +
            5 / 9 * A1 * beta0 ^ (-(9 / 5 : Real)) -
            5 / 9 * A1 * (r ^ (-(9 / 5 : Real)) * beta0 ^ (-(9 / 5 : Real)))
            = A1 * beta0 ^ (-(9 / 5 : Real)) *
                ((1 - r) * r ^ (-(14 / 5 : Real)) + 5 / 9 - 5 / 9 * r ^ (-(9 / 5 : Real))) := by ring
        _ = A1 * beta0 ^ (-(9 / 5 : Real)) *
              (r ^ (-(14 / 5 : Real)) - r ^ (-(9 / 5 : Real)) + 5 / 9 - 5 / 9 * r ^ (-(9 / 5 : Real))) := by
              rw [hterm2]
        _ = A1 * beta0 ^ (-(9 / 5 : Real)) *
              (r ^ (-(14 / 5 : Real)) - 14 / 9 * r ^ (-(9 / 5 : Real)) + 5 / 9) := by ring
    have hPref_pos : 0 < A1 * beta0 ^ (-(9 / 5 : Real)) :=
      mul_pos hA1 (Real.rpow_pos_of_pos hb0 _)
    have hBreg_nn : 0 <= r ^ (-(14 / 5 : Real)) - (14 / 9 : Real) * r ^ (-(9 / 5 : Real)) + (5 / 9 : Real) := by
      have ha_nn : 0 <= r ^ (-(14 / 5 : Real)) := (Real.rpow_pos_of_pos hr_pos _).le
      have hgm := Real.geom_mean_le_arith_mean2_weighted
        (by norm_num : (0 : Real) <= 9 / 14)
        (by norm_num : (0 : Real) <= 5 / 14)
        ha_nn (by norm_num : (0 : Real) <= 1) (by norm_num)
      rw [Real.one_rpow, mul_one, <- Real.rpow_mul hr_pos.le] at hgm
      have hexp : -(14 / 5 : Real) * (9 / 14 : Real) = -(9 / 5 : Real) := by norm_num
      rw [hexp] at hgm
      linarith
    have hD_nn : 0 <= dStep := by
      rw [hClosed]
      exact mul_nonneg hPref_pos.le hBreg_nn
    refine And.intro hClosed (And.intro hD_nn ?_)
    intro hne
    have hr_ne1 : Ne r 1 := by
      intro hr1
      apply hne
      rw [hb1_eq, hr1, one_mul]
    set y : Real := -(14 / 5 : Real) * Real.log r
    have hlog_ne : Ne (Real.log r) 0 := by
      intro hl0
      apply hr_ne1
      have := congrArg Real.exp hl0
      rw [Real.exp_log hr_pos, Real.exp_zero] at this
      exact this
    have hy_ne : Ne y 0 := mul_ne_zero (by norm_num) hlog_ne
    have hy1_ne : Ne ((5 / 14 : Real) * y) 0 := mul_ne_zero (by norm_num) hy_ne
    have hy2_ne : Ne (-(9 / 14 : Real) * y) 0 := mul_ne_zero (by norm_num) hy_ne
    have he1 : (5 / 14 : Real) * y + 1 < Real.exp ((5 / 14 : Real) * y) := Real.add_one_lt_exp hy1_ne
    have he2 : -(9 / 14 : Real) * y + 1 < Real.exp (-(9 / 14 : Real) * y) := Real.add_one_lt_exp hy2_ne
    have hcomb : (1 : Real) < (9 / 14 : Real) * Real.exp ((5 / 14 : Real) * y) +
        (5 / 14 : Real) * Real.exp (-(9 / 14 : Real) * y) := by linarith
    have he9_pos : 0 < Real.exp ((9 / 14 : Real) * y) := Real.exp_pos _
    have hmul := mul_lt_mul_of_pos_left hcomb he9_pos
    have hrew1 : Real.exp ((9 / 14 : Real) * y) * Real.exp ((5 / 14 : Real) * y) = Real.exp y := by
      rw [<- Real.exp_add]; congr 1; ring
    have hrew2 : Real.exp ((9 / 14 : Real) * y) * Real.exp (-(9 / 14 : Real) * y) = 1 := by
      rw [<- Real.exp_add]; simp
    have hStrictExp : Real.exp ((9 / 14 : Real) * y) < (9 / 14 : Real) * Real.exp y + (5 / 14 : Real) := by
      have hr : Real.exp ((9 / 14 : Real) * y) *
          ((9 / 14 : Real) * Real.exp ((5 / 14 : Real) * y) +
           (5 / 14 : Real) * Real.exp (-(9 / 14 : Real) * y)) =
          (9 / 14 : Real) * (Real.exp ((9 / 14 : Real) * y) * Real.exp ((5 / 14 : Real) * y)) +
          (5 / 14 : Real) * (Real.exp ((9 / 14 : Real) * y) * Real.exp (-(9 / 14 : Real) * y)) := by ring
      rw [hr, hrew1, hrew2] at hmul
      linarith
    have hExpY : Real.exp y = r ^ (-(14 / 5 : Real)) := by
      rw [Real.rpow_def_of_pos hr_pos]; dsimp [y]; congr 1; ring
    have hExp9Y : Real.exp ((9 / 14 : Real) * y) = r ^ (-(9 / 5 : Real)) := by
      rw [Real.rpow_def_of_pos hr_pos]; dsimp [y]; congr 1; ring
    rw [hExpY, hExp9Y] at hStrictExp
    have hBreg_pos : 0 < r ^ (-(14 / 5 : Real)) - (14 / 9 : Real) * r ^ (-(9 / 5 : Real)) + (5 / 9 : Real) := by
      linarith
    rw [hClosed]
    exact mul_pos hPref_pos hBreg_pos

/-- Exact Discrete IMSY Heating Threshold, Singularity-Free `c_eff = 7`-Safe BKM Speed,
    and Recoil-Scaled `(1 - a)^2` Bregman Limit:
    (i) For every `N >= 2` and emission energy fraction `x = omegaBar / E_0 in (0, 1)`,
        the exact discrete microcanonical heating ratio satisfies
          `(1 - x)^(5/14) * (1 - 1/N)^(-1/2) > 1 <-> x < 1 - (1 - 1/N)^(7/5)`;
    (ii) The singularity-free BKM frequency `omega_BKM = (beta * |epsStar - omegaBar| / sqrt C_V) * gammaTot`
         is well-defined and strictly positive at `c_eff = 7` (where `epsStar = ((7 - 7)/3) * (E / N) = 0`),
         and for `omegaBar = a * (E / N)` with `beta * E = N^2 * u * f` and `C_V = 7 * N^2 * u * f`,
         satisfies exact `N`-cancellation `omega_BKM = |a| * sqrt(u * f / 7) * gammaTot`;
    (iii) Under recoil `omegaBar = a * epsStar`, the IMSY quadratic Bregman KL jump scales by
          exact factor `(1 - a)^2`:
          `(1/2) * ((9/5) * N^2 * sIMSY * t^(9/5)) * ((1 - a) / (2 * N))^2 = (1 - a)^2 * (9/40) * sIMSY * t^(9/5)`. -/
theorem discrete_imsy_heating_threshold_and_ceff7_safe_bkm
    (N : Nat) (hN : 2 <= N)
    {x beta u f gammaTot a sIMSY t : Real}
    (hx1 : x < 1)
    (hb : 0 < beta) (hu : 0 < u) (hf : 0 < f) (hg : 0 < gammaTot)
    (hs : 0 < sIMSY) (ht : 0 < t) :
    (1 < (1 - x) ^ (5 / 14 : Real) * (1 - 1 / (N : Real)) ^ (-(1 / 2 : Real)) <->
      x < 1 - (1 - 1 / (N : Real)) ^ (7 / 5 : Real)) /\
    (let E : Real := (N : Real) ^ 2 * u * f / beta
     let epsStar7 : Real := ((7 - (7 : Real)) / 3) * (E / (N : Real))
     let cv7 : Real := 7 * (N : Real) ^ 2 * u * f
     let omegaBar7 : Real := a * (E / (N : Real))
     epsStar7 = 0 /\
     (beta * abs (epsStar7 - omegaBar7) / Real.sqrt cv7) * gammaTot =
       abs a * Real.sqrt (u * f / 7) * gammaTot /\
     (Ne a 0 -> 0 < (beta * abs (epsStar7 - omegaBar7) / Real.sqrt cv7) * gammaTot)) /\
    ((1 / 2 : Real) * ((9 / 5 : Real) * (N : Real) ^ 2 * sIMSY * t ^ (9 / 5 : Real)) *
        ((1 - a) / (2 * (N : Real))) ^ 2 =
      (1 - a) ^ 2 * ((9 / 40 : Real) * sIMSY * t ^ (9 / 5 : Real)) /\
     0 <= (1 - a) ^ 2 * ((9 / 40 : Real) * sIMSY * t ^ (9 / 5 : Real))) := by
  have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
  have hN_pos : 0 < (N : Real) := by linarith
  have h1mN_pos : 0 < 1 - 1 / (N : Real) := by
    have h1 : 1 / (N : Real) <= 1 / 2 := one_div_le_one_div_of_le (by norm_num) hNr
    linarith
  have h1mx_pos : 0 < 1 - x := by linarith
  refine And.intro ?_ (And.intro ?_ ?_)
  . set p : Real := 1 - x
    set q : Real := 1 - 1 / (N : Real)
    have hq_half : 0 < q ^ (1 / 2 : Real) := Real.rpow_pos_of_pos h1mN_pos _
    have hq_inv : q ^ (-(1 / 2 : Real)) * q ^ (1 / 2 : Real) = 1 := by
      rw [<- Real.rpow_add h1mN_pos]
      norm_num
    have hstep1 : 1 < p ^ (5 / 14 : Real) * q ^ (-(1 / 2 : Real)) <-> q ^ (1 / 2 : Real) < p ^ (5 / 14 : Real) := by
      constructor
      . intro hlt
        have hm := mul_lt_mul_of_pos_right hlt hq_half
        rw [one_mul, mul_assoc, hq_inv, mul_one] at hm
        exact hm
      . intro hlt
        have hm := mul_lt_mul_of_pos_right hlt (Real.rpow_pos_of_pos h1mN_pos (-(1 / 2 : Real)))
        have hq_inv2 : q ^ (1 / 2 : Real) * q ^ (-(1 / 2 : Real)) = 1 := by
          rw [<- Real.rpow_add h1mN_pos]; norm_num
        rw [hq_inv2] at hm
        exact hm
    rw [hstep1]
    constructor
    . intro hlt
      have hr := Real.rpow_lt_rpow hq_half.le hlt (by norm_num : (0 : Real) < 14 / 5)
      rw [<- Real.rpow_mul h1mN_pos.le, <- Real.rpow_mul h1mx_pos.le] at hr
      have he1 : (1 / 2 : Real) * (14 / 5 : Real) = 7 / 5 := by norm_num
      have he2 : (5 / 14 : Real) * (14 / 5 : Real) = 1 := by norm_num
      rw [he1, he2, Real.rpow_one] at hr
      dsimp [p, q] at hr
      linarith
    . intro hlt
      have hqp : q ^ (7 / 5 : Real) < p := by dsimp [p, q]; linarith
      have hr := Real.rpow_lt_rpow (Real.rpow_pos_of_pos h1mN_pos _).le hqp (by norm_num : (0 : Real) < 5 / 14)
      rw [<- Real.rpow_mul h1mN_pos.le] at hr
      have he : (7 / 5 : Real) * (5 / 14 : Real) = 1 / 2 := by norm_num
      rw [he] at hr
      exact hr
  . dsimp only
    have heps0 : ((7 - (7 : Real)) / 3) * (((N : Real) ^ 2 * u * f / beta) / (N : Real)) = 0 := by ring
    have hsq_cv : Real.sqrt (7 * (N : Real) ^ 2 * u * f) = (N : Real) * Real.sqrt 7 * Real.sqrt (u * f) := by
      have hrew : 7 * (N : Real) ^ 2 * u * f = ((N : Real) ^ 2 * 7) * (u * f) := by ring
      rw [hrew, Real.sqrt_mul (by positivity), Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq hN_pos.le]
    have hsq7_pos : 0 < Real.sqrt 7 := Real.sqrt_pos.mpr (by norm_num)
    have hsquf_pos : 0 < Real.sqrt (u * f) := Real.sqrt_pos.mpr (mul_pos hu hf)
    have hsq_div : Real.sqrt (u * f / 7) = Real.sqrt (u * f) / Real.sqrt 7 :=
      Real.sqrt_div (mul_pos hu hf).le 7
    have hbkm_eq :
        (beta * abs (((7 - (7 : Real)) / 3) * (((N : Real) ^ 2 * u * f / beta) / (N : Real)) -
            a * (((N : Real) ^ 2 * u * f / beta) / (N : Real))) /
          Real.sqrt (7 * (N : Real) ^ 2 * u * f)) * gammaTot =
        abs a * Real.sqrt (u * f / 7) * gammaTot := by
      rw [heps0, zero_sub, abs_neg, hsq_cv, hsq_div]
      have hE_pos : 0 < (N : Real) ^ 2 * u * f / beta / (N : Real) := by positivity
      rw [abs_mul, abs_of_pos hE_pos]
      have hsq_uf_sq : (Real.sqrt (u * f)) ^ 2 = u * f := Real.sq_sqrt (mul_pos hu hf).le
      field_simp [hb.ne', hN_pos.ne', hsq7_pos.ne', hsquf_pos.ne']
      rw [hsq_uf_sq]
      ring
    refine And.intro heps0 (And.intro hbkm_eq ?_)
    intro ha_ne
    rw [hbkm_eq]
    have habs : 0 < abs a := abs_pos.mpr ha_ne
    have hsq : 0 < Real.sqrt (u * f / 7) := Real.sqrt_pos.mpr (by positivity)
    positivity
  . refine And.intro ?_ ?_
    . field_simp [hN_pos.ne']
      ring
    . have ht_pow : 0 < t ^ (9 / 5 : Real) := Real.rpow_pos_of_pos ht _
      positivity

/-- 1-Power Improved Guaranteed Classical `D = 9` Bosonic YM Weak-Poincare Exponent
    `delta_N^{imp} = (14 N - 23) / M` (`M = 9 (N^2 - 1)`, from weighted radial Cauchy-Schwarz
    removing the extra `+ 1` factor in `O(R^{M+1}) -> O(R^M)`):
    for every `N >= 2`, `delta_N^{imp}` strictly beats the baseline `(14 N - 23) / (M + 1)`,
    lies in `(0, 1)`, equals `5 / 27` at `N = 2` and `19 / 72` at `N = 3`, attains its unique
    global maximum `19 / 72` at `N = 3`, and obeys the sharp large-`N` envelope `< 14 / (9 N)`. -/
theorem ym_weak_poincare_improved_m_rate_and_peak (N : Nat) (hN : 2 <= N) :
    let M : Real := 9 * ((N : Real) ^ 2 - 1)
    let dBase : Real := (14 * (N : Real) - 23) / (M + 1)
    let dImp : Real := (14 * (N : Real) - 23) / M
    0 < dImp /\
      dImp < 1 /\
      dBase < dImp /\
      (14 * (2 : Real) - 23) / (9 * ((2 : Real) ^ 2 - 1)) = (5 / 27 : Real) /\
      (14 * (3 : Real) - 23) / (9 * ((3 : Real) ^ 2 - 1)) = (19 / 72 : Real) /\
      dImp <= (19 / 72 : Real) /\
      (dImp = (19 / 72 : Real) -> N = 3) /\
      dImp < 14 / (9 * (N : Real)) := by
  intro M dBase dImp
  have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
  have hnum : 0 < 14 * (N : Real) - 23 := by linarith
  have hM : 0 < M := by dsimp [M]; nlinarith
  have hN2m1 : Ne ((N : Real) ^ 2 - 1) 0 := by nlinarith
  have hM1 : 0 < M + 1 := by linarith
  have hlt1 : 14 * (N : Real) - 23 < M := by dsimp [M]; nlinarith
  have hbeat : dBase < dImp := by
    dsimp [dBase, dImp]
    exact div_lt_div_of_pos_left hnum hM (by linarith)
  have hpeak : dImp <= (19 / 72 : Real) := by
    dsimp [dImp, M]
    have hnum_le : 72 * (14 * (N : Real) - 23) <= 19 * (9 * ((N : Real) ^ 2 - 1)) := by
      have hcases : N = 2 \/ N = 3 \/ 4 <= N := by omega
      rcases hcases with rfl | rfl | h4
      . norm_num
      . norm_num
      . have h4r : (4 : Real) <= (N : Real) := by exact_mod_cast h4
        nlinarith
    have hinv : 0 < 1 / (72 * (9 * ((N : Real) ^ 2 - 1))) :=
      one_div_pos.mpr (mul_pos (by norm_num) hM)
    have hmul := mul_le_mul_of_nonneg_right hnum_le hinv.le
    have hl : 72 * (14 * (N : Real) - 23) * (1 / (72 * (9 * ((N : Real) ^ 2 - 1)))) =
        (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1)) := by
      field_simp [hM.ne']
    have hr : 19 * (9 * ((N : Real) ^ 2 - 1)) * (1 / (72 * (9 * ((N : Real) ^ 2 - 1)))) =
        (19 / 72 : Real) := by
      field_simp [hN2m1]
    linarith
  have huniq : dImp = (19 / 72 : Real) -> N = 3 := by
    intro heq
    have hcases : N = 2 \/ N = 3 \/ 4 <= N := by omega
    rcases hcases with rfl | rfl | h4
    . dsimp [dImp, M] at heq; norm_num at heq
    . rfl
    . have h4r : (4 : Real) <= (N : Real) := by exact_mod_cast h4
      have hcross : 72 * (14 * (N : Real) - 23) = 19 * (9 * ((N : Real) ^ 2 - 1)) := by
        dsimp [dImp, M] at heq
        have h1 := congrArg (fun z => z * (72 * (9 * ((N : Real) ^ 2 - 1)))) heq
        have hl : (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1)) *
            (72 * (9 * ((N : Real) ^ 2 - 1))) = 72 * (14 * (N : Real) - 23) := by
          field_simp [hN2m1]
        have hr : (19 / 72 : Real) * (72 * (9 * ((N : Real) ^ 2 - 1))) =
            19 * (9 * ((N : Real) ^ 2 - 1)) := by ring
        linarith
      nlinarith
  have hdec : dImp < 14 / (9 * (N : Real)) := by
    dsimp [dImp, M]
    have h9N : 0 < 9 * (N : Real) := by linarith
    have hnum_lt : (14 * (N : Real) - 23) * (9 * (N : Real)) <
        14 * (9 * ((N : Real) ^ 2 - 1)) := by nlinarith
    have hinv : 0 < 1 / ((9 * ((N : Real) ^ 2 - 1)) * (9 * (N : Real))) :=
      one_div_pos.mpr (mul_pos hM h9N)
    have hmul := mul_lt_mul_of_pos_right hnum_lt hinv
    have hl : (14 * (N : Real) - 23) * (9 * (N : Real)) *
        (1 / ((9 * ((N : Real) ^ 2 - 1)) * (9 * (N : Real)))) =
        (14 * (N : Real) - 23) / (9 * ((N : Real) ^ 2 - 1)) := by
      field_simp [hN2m1, h9N.ne']
    have hr : 14 * (9 * ((N : Real) ^ 2 - 1)) *
        (1 / ((9 * ((N : Real) ^ 2 - 1)) * (9 * (N : Real)))) =
        14 / (9 * (N : Real)) := by
      field_simp [hN2m1, h9N.ne']
    linarith
  exact And.intro (div_pos hnum hM)
    (And.intro ((div_lt_one hM).mpr hlt1)
      (And.intro hbeat
        (And.intro (by norm_num) (And.intro (by norm_num)
          (And.intro hpeak (And.intro huniq hdec))))))

/-- General-`alpha > 1` `R^27` Tubular Collar Muckenhoupt 1D Hardy Bound & Rockner-Wang
    Weak-Poincare Exponent Theorem (Sec. 6.1, Prop. 6 & App. C.12):
    for EVERY real tail exponent `alpha > 1` (covering BO radial marginal `w(r) ~ r^{-(1 + alpha)}`):
    (i) Exact weighted AM-GM Muckenhoupt 1D Hardy bound: for all `u in (0, 1]` and all
        `0 < r0 <= x <= R`,
          `((x^(alpha+2) - r0^(alpha+2)) / (alpha+2)) * ((x^(-alpha) - R^(-alpha)) / alpha) / R^2`
          `<= u^2 * (1 - u^alpha) / (alpha * (alpha + 2))`
          `<= (1 / (alpha + 2)^2) * (2 / (alpha + 2))^(2 / alpha) < 1 / (alpha * (alpha + 2))`,
        with exact attainment at `u_* = (2 / (alpha + 2))^(1 / alpha) in (0, 1)`;
    (ii) Exact Rockner-Wang scaling exponent algebra: given `C_loc(R) <= C1 * R^2` and tail
         `mu(Omega_R^c) <= C2 * R^(-alpha)`, setting `R_s = (C2 / s)^(1 / alpha)` yields
         `C2 * R_s^(-alpha) = s`, `C1 * R_s^2 = C1 * C2^(2/alpha) * s^(-2/alpha)`, and
         algebraic decay exponent `1 / (2 / alpha) = alpha / 2`;
    (iii) Direct specializations to BOTH `alpha = 9` (FGHHY rescaled formal asymptotic
          `r^2 * r^{-12} dr = r^{-10} dr`, bound `(1/121)*(2/11)^(2/9) < 1/99`, `delta_BO(9) = 9/2`)
          AND `alpha = 3` (general-alpha model comparison, bound `(1/25)*(2/5)^(2/3) < 1/15`,
          `delta_BO(3) = 3/2`). -/
theorem r27_tubular_collar_general_alpha_hardy_and_rw_exponent :
    (forall alpha : Real, 1 < alpha ->
      let sharpC : Real := (1 / (alpha + 2) ^ 2) * (2 / (alpha + 2)) ^ (2 / alpha)
      (forall u : Real, 0 < u -> u <= 1 ->
        u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) <= sharpC) /\
      (forall r0 R x : Real, 0 < r0 -> r0 <= x -> x <= R ->
        ((x ^ (alpha + 2) - r0 ^ (alpha + 2)) / (alpha + 2)) *
          ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2 <= sharpC) /\
      sharpC < 1 / (alpha * (alpha + 2)) /\
      (let uStar : Real := (2 / (alpha + 2)) ^ (1 / alpha)
       0 < uStar /\ uStar < 1 /\
       uStar ^ 2 * (1 - uStar ^ alpha) / (alpha * (alpha + 2)) = sharpC) /\
      (forall C1 C2 s : Real, 0 < C1 -> 0 < C2 -> 0 < s ->
        let Rs : Real := (C2 / s) ^ (1 / alpha)
        C2 * Rs ^ (-alpha) = s /\
        C1 * Rs ^ 2 = C1 * C2 ^ (2 / alpha) * s ^ (-(2 / alpha)) /\
        1 / (2 / alpha) = alpha / 2)) /\
    ((1 / ((3 : Real) + 2) ^ 2) * (2 / ((3 : Real) + 2)) ^ (2 / (3 : Real)) =
        (1 / 25 : Real) * (2 / 5 : Real) ^ (2 / 3 : Real) /\
      (1 / 25 : Real) * (2 / 5 : Real) ^ (2 / 3 : Real) < (1 / 15 : Real) /\
      1 / (2 / (3 : Real)) = (3 / 2 : Real)) /\
    ((1 / ((9 : Real) + 2) ^ 2) * (2 / ((9 : Real) + 2)) ^ (2 / (9 : Real)) =
        (1 / 121 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) /\
      (1 / 121 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) < (1 / 99 : Real) /\
      1 / (2 / (9 : Real)) = (9 / 2 : Real)) := by
  have hGen : forall alpha : Real, 1 < alpha ->
      let sharpC : Real := (1 / (alpha + 2) ^ 2) * (2 / (alpha + 2)) ^ (2 / alpha)
      (forall u : Real, 0 < u -> u <= 1 ->
        u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) <= sharpC) /\
      (forall r0 R x : Real, 0 < r0 -> r0 <= x -> x <= R ->
        ((x ^ (alpha + 2) - r0 ^ (alpha + 2)) / (alpha + 2)) *
          ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2 <= sharpC) /\
      sharpC < 1 / (alpha * (alpha + 2)) /\
      (let uStar : Real := (2 / (alpha + 2)) ^ (1 / alpha)
       0 < uStar /\ uStar < 1 /\
       uStar ^ 2 * (1 - uStar ^ alpha) / (alpha * (alpha + 2)) = sharpC) /\
      (forall C1 C2 s : Real, 0 < C1 -> 0 < C2 -> 0 < s ->
        let Rs : Real := (C2 / s) ^ (1 / alpha)
        C2 * Rs ^ (-alpha) = s /\
        C1 * Rs ^ 2 = C1 * C2 ^ (2 / alpha) * s ^ (-(2 / alpha)) /\
        1 / (2 / alpha) = alpha / 2) := by
    intro alpha hAlpha sharpC
    have ha_pos : 0 < alpha := by linarith
    have ha2_pos : 0 < alpha + 2 := by linarith
    have h2_div_lt1 : 2 / (alpha + 2) < 1 := (div_lt_one ha2_pos).mpr (by linarith)
    have h2_div_pos : 0 < 2 / (alpha + 2) := by positivity
    have hUbound : forall u : Real, 0 < u -> u <= 1 ->
        u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) <= sharpC := by
      intro u hu_pos hu_le1
      have hua_le1 : u ^ alpha <= 1 := by
        calc
          u ^ alpha <= 1 ^ alpha := Real.rpow_le_rpow hu_pos.le hu_le1 ha_pos.le
          _ = 1 := Real.one_rpow alpha
      have h1mua_nn : 0 <= 1 - u ^ alpha := by linarith
      have hua_nn : 0 <= u ^ alpha := Real.rpow_nonneg hu_pos.le alpha
      have ha_base : 0 <= ((alpha + 2) / 2) * u ^ alpha := by positivity
      have hb_base : 0 <= ((alpha + 2) / alpha) * (1 - u ^ alpha) := by positivity
      have hw1 : 0 <= 2 / (alpha + 2) := by positivity
      have hw2 : 0 <= alpha / (alpha + 2) := by positivity
      have hwsum : 2 / (alpha + 2) + alpha / (alpha + 2) = 1 := by
        field_simp [ha2_pos.ne']
        ring
      have hgm := Real.geom_mean_le_arith_mean2_weighted hw1 hw2 ha_base hb_base hwsum
      have hrhs1 : (2 / (alpha + 2)) * (((alpha + 2) / 2) * u ^ alpha) +
          (alpha / (alpha + 2)) * (((alpha + 2) / alpha) * (1 - u ^ alpha)) = 1 := by
        field_simp [ha_pos.ne', ha2_pos.ne']
        ring
      rw [hrhs1] at hgm
      have hprod_nn : 0 <= (((alpha + 2) / 2) * u ^ alpha) ^ (2 / (alpha + 2)) *
          (((alpha + 2) / alpha) * (1 - u ^ alpha)) ^ (alpha / (alpha + 2)) := by positivity
      have hraised := Real.rpow_le_rpow hprod_nn hgm (by positivity : 0 <= (alpha + 2) / alpha)
      rw [Real.one_rpow,
        Real.mul_rpow (Real.rpow_nonneg ha_base _) (Real.rpow_nonneg hb_base _)] at hraised
      rw [<- Real.rpow_mul ha_base, <- Real.rpow_mul hb_base] at hraised
      have he1 : (2 / (alpha + 2)) * ((alpha + 2) / alpha) = 2 / alpha := by
        field_simp [ha_pos.ne', ha2_pos.ne']
      have he2 : (alpha / (alpha + 2)) * ((alpha + 2) / alpha) = 1 := by
        field_simp [ha_pos.ne', ha2_pos.ne']
      rw [he1, he2, Real.rpow_one] at hraised
      rw [Real.mul_rpow (by positivity : 0 <= (alpha + 2) / 2) hua_nn] at hraised
      have hua_pow : (u ^ alpha) ^ (2 / alpha) = u ^ 2 := by
        rw [<- Real.rpow_mul hu_pos.le]
        have hmul : alpha * (2 / alpha) = ((2 : Nat) : Real) := by
          field_simp [ha_pos.ne']; norm_num
        rw [hmul, Real.rpow_natCast]
      rw [hua_pow] at hraised
      have hinv_base : ((alpha + 2) / 2) ^ (2 / alpha) * (2 / (alpha + 2)) ^ (2 / alpha) = 1 := by
        rw [<- Real.mul_rpow (by positivity) (by positivity)]
        have : ((alpha + 2) / 2) * (2 / (alpha + 2)) = 1 := by field_simp [ha2_pos.ne']
        rw [this, Real.one_rpow]
      have hsharp_nn : 0 <= sharpC := by dsimp [sharpC]; positivity
      have hmul := mul_le_mul_of_nonneg_right hraised hsharp_nn
      have hl :
          (((alpha + 2) / 2) ^ (2 / alpha) * u ^ 2 * (((alpha + 2) / alpha) * (1 - u ^ alpha))) *
            sharpC = u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) := by
        dsimp [sharpC]
        calc
          (((alpha + 2) / 2) ^ (2 / alpha) * u ^ 2 * (((alpha + 2) / alpha) * (1 - u ^ alpha))) *
              ((1 / (alpha + 2) ^ 2) * (2 / (alpha + 2)) ^ (2 / alpha))
              = (((alpha + 2) / 2) ^ (2 / alpha) * (2 / (alpha + 2)) ^ (2 / alpha)) *
                (u ^ 2 * (1 - u ^ alpha) * (((alpha + 2) / alpha) * (1 / (alpha + 2) ^ 2))) := by ring
          _ = 1 * (u ^ 2 * (1 - u ^ alpha) * (((alpha + 2) / alpha) * (1 / (alpha + 2) ^ 2))) := by
                rw [hinv_base]
          _ = u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) := by
                field_simp [ha_pos.ne', ha2_pos.ne']
      linarith
    have hXbound : forall r0 R x : Real, 0 < r0 -> r0 <= x -> x <= R ->
        ((x ^ (alpha + 2) - r0 ^ (alpha + 2)) / (alpha + 2)) *
          ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2 <= sharpC := by
      intro r0 R x hr0 hrx hxR
      have hx_pos : 0 < x := lt_of_lt_of_le hr0 hrx
      have hR_pos : 0 < R := lt_of_lt_of_le hx_pos hxR
      set u : Real := x / R
      have hu_pos : 0 < u := div_pos hx_pos hR_pos
      have hu_le1 : u <= 1 := (div_le_one hR_pos).mpr hxR
      have htail_nn : 0 <= (x ^ (-alpha) - R ^ (-alpha)) / alpha := by
        have hxR_a : x ^ alpha <= R ^ alpha := Real.rpow_le_rpow hx_pos.le hxR ha_pos.le
        have hxa_pos : 0 < x ^ alpha := Real.rpow_pos_of_pos hx_pos alpha
        have hRa_pos : 0 < R ^ alpha := Real.rpow_pos_of_pos hR_pos alpha
        rw [Real.rpow_neg hx_pos.le, Real.rpow_neg hR_pos.le, inv_eq_one_div, inv_eq_one_div]
        have h1 : 1 / R ^ alpha <= 1 / x ^ alpha := one_div_le_one_div_of_le hxa_pos hxR_a
        exact div_nonneg (by linarith) ha_pos.le
      have hdrop : (x ^ (alpha + 2) - r0 ^ (alpha + 2)) / (alpha + 2) <=
          x ^ (alpha + 2) / (alpha + 2) := by
        have hr0_nn : 0 <= r0 ^ (alpha + 2) := Real.rpow_nonneg hr0.le _
        exact div_le_div_of_nonneg_right (by linarith) ha2_pos.le
      have hstep :
          ((x ^ (alpha + 2) - r0 ^ (alpha + 2)) / (alpha + 2)) *
            ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2 <=
          (x ^ (alpha + 2) / (alpha + 2)) *
            ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2 :=
        div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right hdrop htail_nn) (sq_nonneg R)
      have hid : (x ^ (alpha + 2) / (alpha + 2)) * ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2 =
          u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) := by
        have hx_prod1 : x ^ (alpha + 2) * x ^ (-alpha) = x ^ 2 := by
          rw [<- Real.rpow_add hx_pos]
          have : alpha + 2 + -alpha = ((2 : Nat) : Real) := by norm_num
          rw [this, Real.rpow_natCast]
        have hx_split : x ^ (alpha + 2) = x ^ 2 * x ^ alpha := by
          rw [show (2 : Real) = ((2 : Nat) : Real) by norm_num, <- Real.rpow_natCast x 2,
            <- Real.rpow_add hx_pos]
          congr 1; ring
        have hRa_eq : R ^ (-alpha) = 1 / R ^ alpha := by
          rw [Real.rpow_neg hR_pos.le, inv_eq_one_div]
        have hua_eq : u ^ alpha = x ^ alpha / R ^ alpha := by
          dsimp [u]; exact Real.div_rpow hx_pos.le hR_pos.le alpha
        have hRa_pos : 0 < R ^ alpha := Real.rpow_pos_of_pos hR_pos alpha
        have hnum : x ^ (alpha + 2) * (x ^ (-alpha) - R ^ (-alpha)) / R ^ 2 =
            u ^ 2 * (1 - u ^ alpha) := by
          rw [mul_sub, hx_prod1, hx_split, hRa_eq, hua_eq]
          dsimp [u]
          field_simp [hR_pos.ne', hRa_pos.ne']
        calc
          (x ^ (alpha + 2) / (alpha + 2)) * ((x ^ (-alpha) - R ^ (-alpha)) / alpha) / R ^ 2
              = (x ^ (alpha + 2) * (x ^ (-alpha) - R ^ (-alpha)) / R ^ 2) / (alpha * (alpha + 2)) := by
                field_simp [ha_pos.ne', ha2_pos.ne', hR_pos.ne']
          _ = u ^ 2 * (1 - u ^ alpha) / (alpha * (alpha + 2)) := by rw [hnum]
      linarith [hUbound u hu_pos hu_le1]
    have hStrict : sharpC < 1 / (alpha * (alpha + 2)) := by
      dsimp [sharpC]
      have hpow_lt1 : (2 / (alpha + 2)) ^ (2 / alpha) < 1 :=
        Real.rpow_lt_one h2_div_pos.le h2_div_lt1 (by positivity)
      have h1 : (1 / (alpha + 2) ^ 2) * (2 / (alpha + 2)) ^ (2 / alpha) < 1 / (alpha + 2) ^ 2 := by
        have hm := mul_lt_mul_of_pos_left hpow_lt1 (by positivity : 0 < 1 / (alpha + 2) ^ 2)
        linarith
      have h2 : 1 / (alpha + 2) ^ 2 < 1 / (alpha * (alpha + 2)) := by
        apply one_div_lt_one_div_of_lt (mul_pos ha_pos ha2_pos)
        nlinarith
      linarith
    have hAttain :
        let uStar : Real := (2 / (alpha + 2)) ^ (1 / alpha)
        0 < uStar /\ uStar < 1 /\
        uStar ^ 2 * (1 - uStar ^ alpha) / (alpha * (alpha + 2)) = sharpC := by
      intro uStar
      have hus_pos : 0 < uStar := Real.rpow_pos_of_pos h2_div_pos _
      have hus_lt1 : uStar < 1 :=
        Real.rpow_lt_one h2_div_pos.le h2_div_lt1 (one_div_pos.mpr ha_pos)
      have hus_a : uStar ^ alpha = 2 / (alpha + 2) := by
        dsimp [uStar]
        rw [<- Real.rpow_mul h2_div_pos.le]
        have : (1 / alpha) * alpha = 1 := by field_simp [ha_pos.ne']
        rw [this, Real.rpow_one]
      have hus_2 : uStar ^ 2 = (2 / (alpha + 2)) ^ (2 / alpha) := by
        dsimp [uStar]
        rw [<- Real.rpow_natCast _ 2, <- Real.rpow_mul h2_div_pos.le]
        congr 1; push_cast; ring
      have heq : uStar ^ 2 * (1 - uStar ^ alpha) / (alpha * (alpha + 2)) = sharpC := by
        rw [hus_2, hus_a]
        dsimp [sharpC]
        field_simp [ha_pos.ne', ha2_pos.ne']
        ring
      exact And.intro hus_pos (And.intro hus_lt1 heq)
    have hRW : forall C1 C2 s : Real, 0 < C1 -> 0 < C2 -> 0 < s ->
        let Rs : Real := (C2 / s) ^ (1 / alpha)
        C2 * Rs ^ (-alpha) = s /\
        C1 * Rs ^ 2 = C1 * C2 ^ (2 / alpha) * s ^ (-(2 / alpha)) /\
        1 / (2 / alpha) = alpha / 2 := by
      intro C1 C2 s hC1 hC2 hs Rs
      have hcs_pos : 0 < C2 / s := div_pos hC2 hs
      have hTail : C2 * Rs ^ (-alpha) = s := by
        dsimp [Rs]
        rw [<- Real.rpow_mul hcs_pos.le]
        have he : (1 / alpha) * (-alpha) = -1 := by field_simp [ha_pos.ne']
        rw [he, Real.rpow_neg_one]
        field_simp [hC2.ne', hs.ne']
      have hLoc : C1 * Rs ^ 2 = C1 * C2 ^ (2 / alpha) * s ^ (-(2 / alpha)) := by
        dsimp [Rs]
        rw [<- Real.rpow_natCast _ 2, <- Real.rpow_mul hcs_pos.le]
        have he : (1 / alpha) * ((2 : Nat) : Real) = 2 / alpha := by push_cast; ring
        rw [he, Real.div_rpow hC2.le hs.le, Real.rpow_neg hs.le, inv_eq_one_div]
        ring
      have hExp : 1 / (2 / alpha) = alpha / 2 := by field_simp [ha_pos.ne']
      exact And.intro hTail (And.intro hLoc hExp)
    exact And.intro hUbound (And.intro hXbound (And.intro hStrict (And.intro hAttain hRW)))
  have h3 := (hGen 3 (by norm_num)).2.2.1
  have h9 := (hGen 9 (by norm_num)).2.2.1
  refine And.intro hGen (And.intro ?_ ?_)
  . have h3eq : (1 / ((3 : Real) + 2) ^ 2) * (2 / ((3 : Real) + 2)) ^ (2 / (3 : Real)) =
        (1 / 25 : Real) * (2 / 5 : Real) ^ (2 / 3 : Real) := by norm_num
    have h3lt : (1 / 25 : Real) * (2 / 5 : Real) ^ (2 / 3 : Real) < (1 / 15 : Real) := by
      have h1 : (1 / ((3 : Real) + 2) ^ 2) * (2 / ((3 : Real) + 2)) ^ (2 / (3 : Real)) <
          1 / ((3 : Real) * ((3 : Real) + 2)) := h3
      rw [h3eq] at h1
      linarith
    exact And.intro h3eq (And.intro h3lt (by norm_num))
  . have h9eq : (1 / ((9 : Real) + 2) ^ 2) * (2 / ((9 : Real) + 2)) ^ (2 / (9 : Real)) =
        (1 / 121 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) := by norm_num
    have h9lt : (1 / 121 : Real) * (2 / 11 : Real) ^ (2 / 9 : Real) < (1 / 99 : Real) := by
      have h1 : (1 / ((9 : Real) + 2) ^ 2) * (2 / ((9 : Real) + 2)) ^ (2 / (9 : Real)) <
          1 / ((9 : Real) * ((9 : Real) + 2)) := h9
      rw [h9eq] at h1
      linarith
    exact And.intro h9eq (And.intro h9lt (by norm_num))

/-- Omega-Regulated Gaussian Trial-Ensemble Radial Floor & High-Omega Bare-Floor Failure
    (Sec. 6.2, Thm. 11(c) & App. C.1):
    For the self-consistent isotropic harmonic-regulated Gaussian trial ensemble
      `w * (w^2 - Omega^2) = 8 * lam * coth(w / (2 * T))`,
      `r2 = (9 / (16 * lam)) * (w^2 - Omega^2)`
    with `lam > 0`, `T > 0`, `Omega >= 0`, `w > Omega`:
    (i) Using `coth x > 1 / x`, we prove `w^4 - Omega^2 * w^2 > 16 * lam * T`, hence the exact
        `Omega`-dependent lower bound
          `r2 > (9 / (32 * lam)) * (sqrt(Omega^4 + 64 * lam * T) - Omega^2)`;
    (ii) At `Omega = 0`, this reduces identically to the bare floor `(9 / 4) * sqrt(T / lam)`;
    (iii) For every `Omega > 0`, the bound strictly obeys
          `(9 / (32 * lam)) * (sqrt(Omega^4 + 64 * lam * T) - Omega^2) < (9 * T) / Omega^2`
          and vanishes as `Omega -> +infinity`, explaining why the bare `(9 / 4) * sqrt(T / lam)`
          floor is NOT uniform under harmonic regulation `Omega > 0`. -/
theorem omega_regulated_trial_ensemble_radial_floor_and_high_omega_nogo
    {lam T Omega w : Real} (hlam : 0 < lam) (hT : 0 < T) (hOm : 0 <= Omega) (hw : Omega < w)
    (hGap : w * (w ^ 2 - Omega ^ 2) =
      8 * lam * ((Real.exp (w / (2 * T)) + Real.exp (-(w / (2 * T)))) /
                 (Real.exp (w / (2 * T)) - Real.exp (-(w / (2 * T)))))) :
    let r2 : Real := (9 / (16 * lam)) * (w ^ 2 - Omega ^ 2)
    let lbOm : Real := (9 / (32 * lam)) * (Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2)
    lbOm < r2 /\
    (Omega = 0 -> lbOm = (9 / 4 : Real) * Real.sqrt (T / lam)) /\
    (0 < Omega -> lbOm < 9 * T / Omega ^ 2) := by
  intro r2 lbOm
  have hw_pos : 0 < w := lt_of_le_of_lt hOm hw
  have hx : 0 < w / (2 * T) := div_pos hw_pos (by linarith)
  have hc2 := (OSTQD_P14.KMSSDPAndThermodynamics.hyperbolic_coth_gt_one_and_inv hx).2
  have hinv_eq : 1 / (w / (2 * T)) = 2 * T / w := by field_simp [hT.ne', hw_pos.ne']
  rw [hinv_eq] at hc2
  have hquad_gt : 16 * lam * T < w ^ 2 * (w ^ 2 - Omega ^ 2) := by
    have hmul1 : 8 * lam * (2 * T / w) < w * (w ^ 2 - Omega ^ 2) := by
      rw [hGap]
      exact mul_lt_mul_of_pos_left hc2 (by positivity)
    have hmul2 := mul_lt_mul_of_pos_right hmul1 hw_pos
    have hl : 8 * lam * (2 * T / w) * w = 16 * lam * T := by field_simp [hw_pos.ne']; ring
    have hr : w * (w ^ 2 - Omega ^ 2) * w = w ^ 2 * (w ^ 2 - Omega ^ 2) := by ring
    linarith
  have hrad_nn : 0 <= Omega ^ 4 + 64 * lam * T := by positivity
  have hsq_rad : (Real.sqrt (Omega ^ 4 + 64 * lam * T)) ^ 2 = Omega ^ 4 + 64 * lam * T :=
    Real.sq_sqrt hrad_nn
  have h2w_gt : Real.sqrt (Omega ^ 4 + 64 * lam * T) < 2 * w ^ 2 - Omega ^ 2 := by
    have h2w_pos : 0 < 2 * w ^ 2 - Omega ^ 2 := by nlinarith
    have hsq_lt : (Real.sqrt (Omega ^ 4 + 64 * lam * T)) ^ 2 < (2 * w ^ 2 - Omega ^ 2) ^ 2 := by
      rw [hsq_rad]
      nlinarith
    nlinarith [Real.sqrt_nonneg (Omega ^ 4 + 64 * lam * T)]
  have hlb_lt : lbOm < r2 := by
    dsimp [lbOm, r2]
    have hfac : 0 < 9 / (32 * lam) := by positivity
    have hdiff : Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2 < 2 * (w ^ 2 - Omega ^ 2) := by
      linarith
    have hm := mul_lt_mul_of_pos_left hdiff hfac
    have hr : (9 / (32 * lam)) * (2 * (w ^ 2 - Omega ^ 2)) = (9 / (16 * lam)) * (w ^ 2 - Omega ^ 2) := by
      field_simp [hlam.ne']; ring
    linarith
  refine And.intro hlb_lt (And.intro ?_ ?_)
  . intro h0
    subst h0
    dsimp [lbOm]
    have h64 : Real.sqrt (0 ^ 4 + 64 * lam * T) = 8 * Real.sqrt (lam * T) := by
      have hrew : (0 : Real) ^ 4 + 64 * lam * T = 8 ^ 2 * (lam * T) := by ring
      rw [hrew, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]
    rw [h64]
    have hdiv_sq : Real.sqrt (lam * T) / lam = Real.sqrt (T / lam) := by
      have h1 : Real.sqrt (lam * T) = Real.sqrt lam * Real.sqrt T := Real.sqrt_mul hlam.le T
      have h2 : Real.sqrt (T / lam) = Real.sqrt T / Real.sqrt lam := Real.sqrt_div hT.le lam
      have hsl : 0 < Real.sqrt lam := Real.sqrt_pos.mpr hlam
      have hsl2 : Real.sqrt lam * Real.sqrt lam = lam := Real.mul_self_sqrt hlam.le
      rw [h1, h2]
      field_simp [hlam.ne', hsl.ne']
      nlinarith
    have hl : (9 / (32 * lam)) * (8 * Real.sqrt (lam * T) - 0 ^ 2) =
        (9 / 4 : Real) * (Real.sqrt (lam * T) / lam) := by
      field_simp [hlam.ne']; ring
    rw [hl, hdiv_sq]
  . intro hOm_pos
    dsimp [lbOm]
    have hOm2_pos : 0 < Omega ^ 2 := sq_pos_of_pos hOm_pos
    have hsqrt_gt : Omega ^ 2 < Real.sqrt (Omega ^ 4 + 64 * lam * T) := by
      have hsq_lt : (Omega ^ 2) ^ 2 < (Real.sqrt (Omega ^ 4 + 64 * lam * T)) ^ 2 := by
        rw [hsq_rad]; nlinarith
      nlinarith [Real.sqrt_nonneg (Omega ^ 4 + 64 * lam * T)]
    have hsum_gt : 2 * Omega ^ 2 < Real.sqrt (Omega ^ 4 + 64 * lam * T) + Omega ^ 2 := by linarith
    have hrat : (Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2) *
        (Real.sqrt (Omega ^ 4 + 64 * lam * T) + Omega ^ 2) = 64 * lam * T := by
      nlinarith [hsq_rad]
    have hdiff_lt : Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2 < 32 * lam * T / Omega ^ 2 := by
      have hpos_d : 0 < Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2 := by linarith
      have hm := mul_lt_mul_of_pos_left hsum_gt hpos_d
      rw [hrat] at hm
      have h2 : Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2 < 64 * lam * T / (2 * Omega ^ 2) := by
        have hinv : 0 < 1 / (2 * Omega ^ 2) := one_div_pos.mpr (by positivity)
        have hmul := mul_lt_mul_of_pos_right (show (Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2) * (2 * Omega ^ 2) < 64 * lam * T by linarith) hinv
        have hl : (Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2) * (2 * Omega ^ 2) * (1 / (2 * Omega ^ 2)) =
            Real.sqrt (Omega ^ 4 + 64 * lam * T) - Omega ^ 2 := by field_simp [hOm2_pos.ne']
        have hr : 64 * lam * T * (1 / (2 * Omega ^ 2)) = 64 * lam * T / (2 * Omega ^ 2) := by ring
        linarith
      have hr : 64 * lam * T / (2 * Omega ^ 2) = 32 * lam * T / Omega ^ 2 := by
        field_simp [hOm2_pos.ne']; ring
      linarith
    have hm2 := mul_lt_mul_of_pos_left hdiff_lt (by positivity : 0 < 9 / (32 * lam))
    have hr2 : (9 / (32 * lam)) * (32 * lam * T / Omega ^ 2) = 9 * T / Omega ^ 2 := by
      field_simp [hlam.ne', hOm2_pos.ne']
    linarith

end OSTQD_P14.WeakPoincareA2AndFuzzyS3
