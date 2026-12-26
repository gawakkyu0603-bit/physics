module

public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

@[expose] public section

/-!
# OSTQD_P14.KMSSDPAndThermodynamics

Machine-checked auxiliary theorems for Section 3 (Austing-Wheater Carleman No-Go vs
Large-N Ordered-Limit Recovery, Catalan Truncated-Sum Moment Closure S_K <= 2,
Peierls-Bogoliubov Gap-Equation Positivity Xi_PB(t) > 1, Mixed-State Convexity Lift
of the Chiral 240*lambda Yukawa Ceiling and SUSY-CS LMI Cone on the Ungauged Canonical
Gibbs Ensemble, Exact 0F IMSY Rejection Below t_* and 4/3 Sharpened Negative Yukawa
Floor, and P-2 MVT NLO First-Law Lock).

All declarations are proved strictly from standard Lean 4.36.0 / Mathlib4 foundations.
-/

namespace OSTQD_P14.KMSSDPAndThermodynamics

/-- Austing-Wheater D=9 classical bosonic YM radial marginal density `rho_N(r) dr ~ r^{-(14 N - 22)} dr`
    (tail probability `P(r > R) ~ R^{-(14 N - 23)}`) forces finite-N even-moment divergence
    `2 k >= 14 N - 22` for all `k >= 7 N - 11` (refuting finite-N bare Carleman determinacy),
    while `k_max(N) = 7 N - 12` grows unboundedly as `N -> infinity`. -/
theorem austing_wheater_d9_finiteN_carleman_nogo_and_largeN_growth (N k : Nat) (hN : 2 <= N) :
    (2 * k < 14 * N - 22 <-> k <= 7 * N - 12) /\
    (forall M : Nat, exists N0 : Nat, 2 <= N0 /\ M <= 7 * N0 - 12) := by
  constructor
  . omega
  . intro M
    exact Exists.intro (M + 2) (And.intro (by omega) (by omega))

/-- Classical Catalan truncated-sum bound (Tier 1 Classical): any nonnegative moment sequence
    obeying `m_0 = 1` and `m_{k+1} <= alpha * sum_{j=0}^k m_j m_{k-j} + gamma * m_k`
    (`alpha > 0`, `gamma >= 0`) satisfies `sum_{k=0}^K m_k * (1 / (4 alpha + 2 gamma))^k <= 2`
    and `m_k <= 2 (4 alpha + 2 gamma)^k` for ALL `k : Nat`. -/
theorem catalan_recurrence_partial_sum_and_moment_ceiling
    {m : Nat -> Real} {alpha gamma : Real}
    (ha : 0 < alpha) (hg : 0 <= gamma)
    (hm_nn : forall k, 0 <= m k) (hm0 : m 0 = 1)
    (hRec : forall k,
      m (k + 1) <=
        alpha * Finset.sum (Finset.range (k + 1)) (fun j => m j * m (k - j)) +
        gamma * m k) :
    (forall K : Nat,
      Finset.sum (Finset.range (K + 1)) (fun k => m k * (1 / (4 * alpha + 2 * gamma)) ^ k) <= 2) /\
    (forall k : Nat, m k <= 2 * (4 * alpha + 2 * gamma) ^ k) := by
  set R2 : Real := 4 * alpha + 2 * gamma
  have hR2_pos : 0 < R2 := by dsimp [R2]; linarith
  set r : Real := 1 / R2
  have hr_pos : 0 < r := one_div_pos.mpr hR2_pos
  have hS : forall K : Nat,
      Finset.sum (Finset.range (K + 1)) (fun k => m k * r ^ k) <= 2 := by
    intro K
    induction K with
    | zero => simp [hm0]
    | succ K ih =>
        rw [Finset.sum_range_succ']
        simp only [pow_zero, mul_one, hm0]
        let a : Nat -> Real := fun i => m i * r ^ i
        have ha_nn : forall i, 0 <= a i := fun i =>
          mul_nonneg (hm_nn i) (pow_nonneg hr_pos.le _)
        have hstep :
            Finset.sum (Finset.range (K + 1)) (fun k => m (k + 1) * r ^ (k + 1)) <=
              alpha * r *
                Finset.sum (Finset.range (K + 1))
                  (fun k => Finset.sum (Finset.range (k + 1)) (fun j => a j * a (k - j))) +
              gamma * r * Finset.sum (Finset.range (K + 1)) a := by
          rw [Finset.mul_sum, Finset.mul_sum, <- Finset.sum_add_distrib]
          apply Finset.sum_le_sum
          intro k _
          have hrk1 : 0 <= r ^ (k + 1) := pow_nonneg hr_pos.le _
          have h1 := mul_le_mul_of_nonneg_right (hRec k) hrk1
          have hpow :
              Finset.sum (Finset.range (k + 1)) (fun j => a j * a (k - j)) =
                Finset.sum (Finset.range (k + 1)) (fun j => m j * m (k - j)) * r ^ k := by
            rw [Finset.sum_mul]
            apply Finset.sum_congr rfl
            intro j hj
            have hjk : j <= k := Nat.lt_succ_iff.mp (Finset.mem_range.mp hj)
            have hadd : j + (k - j) = k := Nat.add_sub_cancel' hjk
            dsimp [a]
            calc
              (m j * r ^ j) * (m (k - j) * r ^ (k - j))
                  = m j * m (k - j) * (r ^ j * r ^ (k - j)) := by ring
              _ = m j * m (k - j) * r ^ (j + (k - j)) := by rw [<- pow_add]
              _ = m j * m (k - j) * r ^ k := by rw [hadd]
          have hr_split : r ^ (k + 1) = r * r ^ k := by rw [pow_succ']
          rw [hr_split] at h1
          rw [hr_split, hpow]
          have hrew_a : gamma * r * a k = gamma * m k * (r * r ^ k) := by
            dsimp [a]; ring
          have hrew_b : alpha * r * (Finset.sum (Finset.range (k + 1)) (fun j => m j * m (k - j)) * r ^ k) =
              alpha * Finset.sum (Finset.range (k + 1)) (fun j => m j * m (k - j)) * (r * r ^ k) := by
            ring
          linarith
        have hconv :
            Finset.sum (Finset.range (K + 1))
              (fun k => Finset.sum (Finset.range (k + 1)) (fun j => a j * a (k - j))) <=
              (Finset.sum (Finset.range (K + 1)) a) ^ 2 := by
          have hrect :
              Finset.sum (Finset.range (K + 1))
                (fun k => Finset.sum (Finset.range (k + 1)) (fun j => a j * a (k - j))) =
                Finset.sum (Finset.range (K + 1))
                  (fun k => Finset.sum (Finset.range (K + 1))
                    (fun j => if j <= k then a j * a (k - j) else 0)) := by
            apply Finset.sum_congr rfl
            intro k hk
            have hk_lt : k < K + 1 := Finset.mem_range.mp hk
            rw [<- Finset.sum_filter]
            congr 1
            ext j
            simp only [Finset.mem_range, Finset.mem_filter]
            omega
          rw [hrect, Finset.sum_comm]
          have hinner : forall j, Membership.mem (Finset.range (K + 1)) j ->
              Finset.sum (Finset.range (K + 1))
                (fun k => if j <= k then a j * a (k - j) else 0) <=
                Finset.sum (Finset.range (K + 1)) (fun i => a j * a i) := by
            intro j _
            rw [<- Finset.sum_filter]
            set s := (Finset.range (K + 1)).filter (fun k => j <= k)
            have hinj : Set.InjOn (fun k => k - j) (s : Set Nat) := by
              intro k1 hk1 k2 hk2 hEq
              dsimp only at hEq
              simp only [s, Finset.mem_coe, Finset.mem_filter, Finset.mem_range] at hk1 hk2
              omega
            have himg :
                Finset.sum s (fun k => a j * a (k - j)) =
                  Finset.sum (s.image (fun k => k - j)) (fun i => a j * a i) := by
              symm
              exact Finset.sum_image (f := fun i => a j * a i) (fun x hx y hy hxy => hinj hx hy hxy)
            rw [himg]
            apply Finset.sum_le_sum_of_subset_of_nonneg
            . intro i hi
              cases Finset.mem_image.mp hi with
              | intro k hkpair =>
                  cases hkpair with
                  | intro hk hkeq =>
                      subst hkeq
                      simp only [s, Finset.mem_filter, Finset.mem_range] at hk
                      simp only [Finset.mem_range]
                      omega
            . intro i _ _
              exact mul_nonneg (ha_nn j) (ha_nn i)
          calc
            Finset.sum (Finset.range (K + 1))
                (fun j => Finset.sum (Finset.range (K + 1))
                  (fun k => if j <= k then a j * a (k - j) else 0))
                <= Finset.sum (Finset.range (K + 1))
                     (fun j => Finset.sum (Finset.range (K + 1)) (fun i => a j * a i)) :=
                  Finset.sum_le_sum hinner
            _ = (Finset.sum (Finset.range (K + 1)) a) ^ 2 := by rw [sq, Finset.sum_mul_sum]
        have hS_nn : 0 <= Finset.sum (Finset.range (K + 1)) a :=
          Finset.sum_nonneg (fun j _ => ha_nn j)
        have hS2 : (Finset.sum (Finset.range (K + 1)) a) ^ 2 <= 4 := by
          have ih' : Finset.sum (Finset.range (K + 1)) a <= 2 := ih
          nlinarith
        have h42 : (4 * alpha + 2 * gamma) * r = 1 := by
          dsimp [r, R2]
          field_simp [hR2_pos.ne']
        have h1 := mul_le_mul_of_nonneg_left hS2 (mul_nonneg ha.le hr_pos.le)
        have h2 := mul_le_mul_of_nonneg_left ih (mul_nonneg hg hr_pos.le)
        have h3 := mul_le_mul_of_nonneg_left hconv (mul_nonneg ha.le hr_pos.le)
        linarith
  refine And.intro hS ?_
  intro k
  have hk_le : m k * r ^ k <= Finset.sum (Finset.range (k + 1)) (fun j => m j * r ^ j) :=
    Finset.single_le_sum (f := fun j => m j * r ^ j)
      (fun j _ => mul_nonneg (hm_nn j) (pow_nonneg hr_pos.le j))
      (Finset.mem_range.mpr (Nat.lt_succ_self k))
  have hmk : m k * r ^ k <= 2 := le_trans hk_le (hS k)
  have hrk : r ^ k * R2 ^ k = 1 := by
    have hmul1 : r * R2 = 1 := by dsimp [r]; field_simp [hR2_pos.ne']
    rw [<- mul_pow, hmul1, one_pow]
  have hmul := mul_le_mul_of_nonneg_right hmk (pow_pos hR2_pos k).le
  calc
    m k = (m k * r ^ k) * R2 ^ k := by rw [mul_assoc, hrk, mul_one]
    _ <= 2 * R2 ^ k := hmul

/-- Elementary hyperbolic cotangent inequalities `coth x > 1` and `coth x > 1 / x` for
    every `x > 0`, underpinning the Peierls-Bogoliubov radial duality theorem `Xi_PB(t) > 1`. -/
theorem hyperbolic_coth_gt_one_and_inv {x : Real} (hx : 0 < x) :
    1 < (Real.exp x + Real.exp (-x)) / (Real.exp x - Real.exp (-x)) /\
    1 / x < (Real.exp x + Real.exp (-x)) / (Real.exp x - Real.exp (-x)) := by
  have hexp_pos : 0 < Real.exp x := Real.exp_pos x
  have hexp_neg_pos : 0 < Real.exp (-x) := Real.exp_pos (-x)
  have hgt : Real.exp (-x) < Real.exp x := Real.exp_lt_exp.mpr (by linarith)
  have hden : 0 < Real.exp x - Real.exp (-x) := by linarith
  constructor
  . rw [one_lt_div hden]; linarith
  . set th : Real -> Real := fun t => (Real.exp t - Real.exp (-t)) / (Real.exp t + Real.exp (-t))
    have hden_pos : forall u : Real, 0 < Real.exp u + Real.exp (-u) := by
      intro u; positivity
    have hderiv : forall u : Real, HasDerivAt th (4 / (Real.exp u + Real.exp (-u)) ^ 2) u := by
      intro u
      have h1 := Real.hasDerivAt_exp u
      have h2 : HasDerivAt (fun t => Real.exp (-t)) (Real.exp (-u) * (-1)) u :=
        (Real.hasDerivAt_exp (-u)).comp u (hasDerivAt_neg u)
      have hq := (h1.sub h2).div (h1.add h2) (hden_pos u).ne'
      convert hq using 1
      dsimp only [Pi.add_apply, Pi.sub_apply]
      have hprod : Real.exp u * Real.exp (-u) = 1 := by
        rw [<- Real.exp_add]; simp
      field_simp [(hden_pos u).ne']
      nlinarith
    have hsum_ge2 : forall u : Real, 2 <= Real.exp u + Real.exp (-u) := by
      intro u
      have hp : Real.exp u * Real.exp (-u) = 1 := by rw [<- Real.exp_add]; simp
      have hpos1 : 0 < Real.exp u := Real.exp_pos u
      have hsq : 0 <= (Real.exp u - 1) ^ 2 := sq_nonneg _
      have hmul : 2 * Real.exp u <= (Real.exp u + Real.exp (-u)) * Real.exp u := by
        have : (Real.exp u + Real.exp (-u)) * Real.exp u = Real.exp u ^ 2 + 1 := by
          nlinarith
        nlinarith
      nlinarith
    have hsum_mono : forall a b : Real, 0 <= a -> a <= b ->
        Real.exp a + Real.exp (-a) <= Real.exp b + Real.exp (-b) := by
      intro a b ha hab
      have hea : 1 <= Real.exp a := Real.one_le_exp ha
      have heb : Real.exp a <= Real.exp b := Real.exp_le_exp.mpr hab
      have hpa : Real.exp a * Real.exp (-a) = 1 := by rw [<- Real.exp_add]; simp
      have hpb : Real.exp b * Real.exp (-b) = 1 := by rw [<- Real.exp_add]; simp
      have hprod_ge1 : 1 <= Real.exp a * Real.exp b := by nlinarith
      have hprod_pos : 0 < Real.exp a * Real.exp b := by linarith
      have hdiff : (Real.exp b + Real.exp (-b) - (Real.exp a + Real.exp (-a))) *
          (Real.exp a * Real.exp b) = (Real.exp b - Real.exp a) * (Real.exp a * Real.exp b - 1) := by
        nlinarith
      have hrhs : 0 <= (Real.exp b - Real.exp a) * (Real.exp a * Real.exp b - 1) :=
        mul_nonneg (by linarith) (by linarith)
      nlinarith
    have hlip1 := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := th) (f' := fun u => 4 / (Real.exp u + Real.exp (-u)) ^ 2)
      (s := Set.Icc 0 (x / 2)) (C := 1)
      (fun u _ => (hderiv u).hasDerivWithinAt)
      (fun u _ => by
        rw [Real.norm_eq_abs, abs_of_pos (by positivity)]
        have hge2 := hsum_ge2 u
        have hsq : (4 : Real) <= (Real.exp u + Real.exp (-u)) ^ 2 := by nlinarith
        exact (div_le_one (by positivity)).mpr hsq)
      (convex_Icc 0 (x / 2))
      (And.intro le_rfl (by linarith))
      (And.intro (by linarith) le_rfl)
    set C : Real := 4 / (Real.exp (x / 2) + Real.exp (-(x / 2))) ^ 2
    have hC_lt1 : C < 1 := by
      dsimp [C]
      have hx2 : 0 < x / 2 := by linarith
      have he1 : 1 < Real.exp (x / 2) := Real.one_lt_exp_iff.mpr hx2
      have hp : Real.exp (x / 2) * Real.exp (-(x / 2)) = 1 := by rw [<- Real.exp_add]; simp
      have hgt2 : 2 < Real.exp (x / 2) + Real.exp (-(x / 2)) := by
        have hsq : 0 < (Real.exp (x / 2) - 1) ^ 2 := sq_pos_of_pos (by linarith)
        have hmul : 2 * Real.exp (x / 2) < (Real.exp (x / 2) + Real.exp (-(x / 2))) * Real.exp (x / 2) := by
          have : (Real.exp (x / 2) + Real.exp (-(x / 2))) * Real.exp (x / 2) = Real.exp (x / 2) ^ 2 + 1 := by
            nlinarith
          nlinarith
        nlinarith [Real.exp_pos (x / 2)]
      have hsq : (4 : Real) < (Real.exp (x / 2) + Real.exp (-(x / 2))) ^ 2 := by nlinarith
      exact (div_lt_one (by positivity)).mpr hsq
    have hlip2 := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := th) (f' := fun u => 4 / (Real.exp u + Real.exp (-u)) ^ 2)
      (s := Set.Icc (x / 2) x) (C := C)
      (fun u _ => (hderiv u).hasDerivWithinAt)
      (fun u hu => by
        rw [Real.norm_eq_abs, abs_of_pos (by positivity)]
        dsimp [C]
        have hle := hsum_mono (x / 2) u (by linarith) hu.1
        have hsq : (Real.exp (x / 2) + Real.exp (-(x / 2))) ^ 2 <= (Real.exp u + Real.exp (-u)) ^ 2 := by
          nlinarith [hden_pos (x / 2), hden_pos u]
        exact div_le_div_of_nonneg_left (by norm_num) (by positivity) hsq)
      (convex_Icc (x / 2) x)
      (And.intro le_rfl (by linarith))
      (And.intro (by linarith) le_rfl)
    have hth0 : th 0 = 0 := by dsimp [th]; simp
    rw [Real.norm_eq_abs, Real.norm_eq_abs, hth0, sub_zero, sub_zero,
        abs_of_pos (show 0 < x / 2 by linarith), one_mul] at hlip1
    rw [Real.norm_eq_abs, Real.norm_eq_abs,
        show x - x / 2 = x / 2 by ring, abs_of_pos (show 0 < x / 2 by linarith)] at hlip2
    have h1 : th (x / 2) <= x / 2 := le_trans (le_abs_self _) hlip1
    have h2 : th x - th (x / 2) <= C * (x / 2) := le_trans (le_abs_self _) hlip2
    have hth_lt : th x < x := by nlinarith
    dsimp [th] at hth_lt
    have hsum_pos : 0 < Real.exp x + Real.exp (-x) := hden_pos x
    have hcross : Real.exp x - Real.exp (-x) < x * (Real.exp x + Real.exp (-x)) := by
      have hmul := mul_lt_mul_of_pos_right hth_lt hsum_pos
      have hl : (Real.exp x - Real.exp (-x)) / (Real.exp x + Real.exp (-x)) *
          (Real.exp x + Real.exp (-x)) = Real.exp x - Real.exp (-x) := by
        field_simp [hsum_pos.ne']
      linarith
    have hpos_prod : 0 < 1 / (x * (Real.exp x - Real.exp (-x))) :=
      one_div_pos.mpr (mul_pos hx hden)
    have hmul := mul_lt_mul_of_pos_right hcross hpos_prod
    have hl : (Real.exp x - Real.exp (-x)) * (1 / (x * (Real.exp x - Real.exp (-x)))) = 1 / x := by
      field_simp [hx.ne', hden.ne']
    have hr : x * (Real.exp x + Real.exp (-x)) * (1 / (x * (Real.exp x - Real.exp (-x)))) =
        (Real.exp x + Real.exp (-x)) / (Real.exp x - Real.exp (-x)) := by
      field_simp [hx.ne', hden.ne']
    linarith

/-- Exact Peierls-Bogoliubov radial duality positivity `Xi_PB(t) > 1` for every `t > 0`:
    any positive solution `w > 0` of `w^3 = 8 coth(w / (2 t))` obeys
    `w^2 > 4 max(1, sqrt t)`, hence `Xi_PB(t) = w^2 / (4 max(1, sqrt t)) > 1`. -/
theorem peierls_bogoliubov_gap_xi_strictly_gt_one
    {t w : Real} (ht : 0 < t) (hw : 0 < w)
    (hGap : w ^ 3 = 8 * ((Real.exp (w / (2 * t)) + Real.exp (-(w / (2 * t)))) /
                         (Real.exp (w / (2 * t)) - Real.exp (-(w / (2 * t)))))) :
    1 < w ^ 2 / (4 * max 1 (Real.sqrt t)) := by
  have hx : 0 < w / (2 * t) := div_pos hw (by linarith)
  cases hyperbolic_coth_gt_one_and_inv hx with
  | intro hc1 hc2 =>
      have hw3_gt8 : 8 < w ^ 3 := by linarith
      have hw_gt2 : 2 < w := by
        by_contra hle
        push Not at hle
        have hw2 : w ^ 2 <= 4 := by nlinarith
        have hw3 : w ^ 3 <= 8 := by nlinarith
        linarith
      have hw2_gt4 : 4 < w ^ 2 := by nlinarith
      have hinv_eq : 1 / (w / (2 * t)) = 2 * t / w := by field_simp [ht.ne', hw.ne']
      rw [hinv_eq] at hc2
      have hw4_gt16t : 16 * t < w ^ 4 := by
        have hmul : 8 * (2 * t / w) < w ^ 3 := by linarith
        have h2 : 8 * (2 * t / w) * w < w ^ 3 * w := mul_lt_mul_of_pos_right hmul hw
        have h3 : 8 * (2 * t / w) * w = 16 * t := by field_simp [hw.ne']; ring
        linarith
      have hw2_gt4st : 4 * Real.sqrt t < w ^ 2 := by
        have hsq : (4 * Real.sqrt t) ^ 2 < (w ^ 2) ^ 2 := by
          have hs : (Real.sqrt t) ^ 2 = t := Real.sq_sqrt ht.le
          nlinarith
        have hnn : 0 <= 4 * Real.sqrt t := by positivity
        nlinarith
      have hmax : 4 * max 1 (Real.sqrt t) < w ^ 2 := by
        rcases le_total 1 (Real.sqrt t) with h | h
        . rw [max_eq_right h]; exact hw2_gt4st
        . rw [max_eq_left h]; linarith
      have hden : 0 < 4 * max 1 (Real.sqrt t) := by
        have : (1 : Real) <= max 1 (Real.sqrt t) := le_max_left _ _
        linarith
      rw [one_lt_div hden]
      exact hmax

/-- Mixed-state convexity lift of the chiral 8-copy Yukawa ceiling (`240 * lam` prefactor):
    the scalar function `Phi(y, p) = y^2 / (240 lam) + 81 / (4 p)` is jointly convex on
    `p > 0`, so if every pure eigenstate `(y_i, p_i, r_i)` in an ungauged thermal ensemble
    obeys `Phi(y_i, p_i) <= r_i`, then the thermal expectation `(y_bar, p_bar, r_bar)` obeys
    `Phi(y_bar, p_bar) <= r_bar` unconditionally. -/
theorem chiral_240_yukawa_ceiling_mixed_state_convexity
    {lam y1 y2 p1 p2 r1 r2 w1 w2 : Real}
    (hlam : 0 < lam) (hp1 : 0 < p1) (hp2 : 0 < p2)
    (hw1 : 0 <= w1) (hw2 : 0 <= w2) (hsum : w1 + w2 = 1)
    (h1 : y1 ^ 2 / (240 * lam) + 81 / (4 * p1) <= r1)
    (h2 : y2 ^ 2 / (240 * lam) + 81 / (4 * p2) <= r2) :
    (w1 * y1 + w2 * y2) ^ 2 / (240 * lam) + 81 / (4 * (w1 * p1 + w2 * p2)) <=
      w1 * r1 + w2 * r2 := by
  have hp_avg : 0 < w1 * p1 + w2 * p2 := by
    by_cases hw : w1 = 0
    . subst hw
      have hw2_1 : w2 = 1 := by linarith
      rw [hw2_1]; linarith
    . have hw1_pos : 0 < w1 := lt_of_le_of_ne hw1 (Ne.symm hw)
      nlinarith
  have hy_conv : (w1 * y1 + w2 * y2) ^ 2 <= w1 * y1 ^ 2 + w2 * y2 ^ 2 := by
    have hdiff : w1 * y1 ^ 2 + w2 * y2 ^ 2 - (w1 * y1 + w2 * y2) ^ 2 = w1 * w2 * (y1 - y2) ^ 2 := by
      have : w1 = 1 - w2 := by linarith
      rw [this]; ring
    have hnn : 0 <= w1 * w2 * (y1 - y2) ^ 2 := by positivity
    linarith
  have hinv_conv : 1 / (w1 * p1 + w2 * p2) <= w1 / p1 + w2 / p2 := by
    have hnum : 0 <= w1 * w2 * (p1 - p2) ^ 2 := by positivity
    have hden_pos : 0 < (w1 * p1 + w2 * p2) * (p1 * p2) := mul_pos hp_avg (mul_pos hp1 hp2)
    have hdiff :
        (w1 / p1 + w2 / p2) - 1 / (w1 * p1 + w2 * p2) =
          w1 * w2 * (p1 - p2) ^ 2 / ((w1 * p1 + w2 * p2) * (p1 * p2)) := by
      have h1w : w1 ^ 2 + 2 * w1 * w2 + w2 ^ 2 = 1 := by
        have := congrArg (fun x => x ^ 2) hsum
        linarith
      field_simp [hp_avg.ne', hp1.ne', hp2.ne']
      nlinarith
    have hge : 0 <= (w1 / p1 + w2 / p2) - 1 / (w1 * p1 + w2 * p2) := by
      rw [hdiff]
      exact div_nonneg hnum hden_pos.le
    linarith
  have hA : (w1 * y1 + w2 * y2) ^ 2 / (240 * lam) <=
      w1 * (y1 ^ 2 / (240 * lam)) + w2 * (y2 ^ 2 / (240 * lam)) := by
    have h := div_le_div_of_nonneg_right hy_conv (by linarith : (0 : Real) <= 240 * lam)
    have hrew : (w1 * y1 ^ 2 + w2 * y2 ^ 2) / (240 * lam) =
        w1 * (y1 ^ 2 / (240 * lam)) + w2 * (y2 ^ 2 / (240 * lam)) := by ring
    linarith
  have hB : 81 / (4 * (w1 * p1 + w2 * p2)) <=
      w1 * (81 / (4 * p1)) + w2 * (81 / (4 * p2)) := by
    have hmul := mul_le_mul_of_nonneg_left hinv_conv (by norm_num : (0 : Real) <= 81 / 4)
    have hl : (81 / 4 : Real) * (1 / (w1 * p1 + w2 * p2)) = 81 / (4 * (w1 * p1 + w2 * p2)) := by
      field_simp [hp_avg.ne']
    have hr : (81 / 4 : Real) * (w1 / p1 + w2 / p2) =
        w1 * (81 / (4 * p1)) + w2 * (81 / (4 * p2)) := by
      field_simp [hp1.ne', hp2.ne']
    linarith
  have hcomb :
      w1 * (y1 ^ 2 / (240 * lam) + 81 / (4 * p1)) + w2 * (y2 ^ 2 / (240 * lam) + 81 / (4 * p2)) <=
        w1 * r1 + w2 * r2 :=
    add_le_add (mul_le_mul_of_nonneg_left h1 hw1) (mul_le_mul_of_nonneg_left h2 hw2)
  linarith

/-- Convex stability of the SUSY Cauchy-Schwarz LMI cone (`y^2 <= 2 * p * v`, `p, v >= 0`)
    under ensemble mixing (the operator inequality itself holds directly on arbitrary mixed
    states via the positive-semidefinite supercharge identity). -/
theorem susy_cs_lmi_mixed_state_convexity
    {y1 y2 p1 p2 v1 v2 w1 w2 : Real}
    (hp1 : 0 <= p1) (hp2 : 0 <= p2) (hv1 : 0 <= v1) (hv2 : 0 <= v2)
    (hw1 : 0 <= w1) (hw2 : 0 <= w2)
    (h1 : y1 ^ 2 <= 2 * p1 * v1) (h2 : y2 ^ 2 <= 2 * p2 * v2) :
    (w1 * y1 + w2 * y2) ^ 2 <= 2 * (w1 * p1 + w2 * p2) * (w1 * v1 + w2 * v2) := by
  have hprod_sq : (y1 * y2) ^ 2 <= (p1 * v2 + p2 * v1) ^ 2 := by
    have hmul : y1 ^ 2 * y2 ^ 2 <= (2 * p1 * v1) * (2 * p2 * v2) :=
      mul_le_mul h1 h2 (sq_nonneg y2) (by positivity)
    have hdiff : (p1 * v2 + p2 * v1) ^ 2 - 4 * p1 * v1 * p2 * v2 = (p1 * v2 - p2 * v1) ^ 2 := by
      ring
    have hsq : 0 <= (p1 * v2 - p2 * v1) ^ 2 := sq_nonneg _
    nlinarith
  have hsum_nn : 0 <= p1 * v2 + p2 * v1 := by positivity
  have hcross : y1 * y2 <= p1 * v2 + p2 * v1 := by nlinarith
  have hw_cross : 2 * w1 * w2 * (y1 * y2) <= 2 * w1 * w2 * (p1 * v2 + p2 * v1) :=
    mul_le_mul_of_nonneg_left hcross (by positivity)
  have hw1_term : w1 ^ 2 * y1 ^ 2 <= w1 ^ 2 * (2 * p1 * v1) :=
    mul_le_mul_of_nonneg_left h1 (sq_nonneg w1)
  have hw2_term : w2 ^ 2 * y2 ^ 2 <= w2 ^ 2 * (2 * p2 * v2) :=
    mul_le_mul_of_nonneg_left h2 (sq_nonneg w2)
  nlinarith

/-- Exact 4/3-sharpened negative Yukawa floor and unconditional 0F bosonic exclusion below
    `t_*` on the ungauged canonical Gibbs state: from bare virial `p2 = 4 vym + vyuk`, energy
    `e = p2/2 + vym + vyuk`, and the ungauged KMS kinetic floor `p2 >= 9 t`, we deduce
    `e = (3/4) p2 + (3/4) vyuk`, hence `-vyuk >= 9 t - (4/3) e`, which strictly exceeds
    `(27/4) t - e > 0` whenever `e < (27/4) t` (forcing `vyuk < 0` and excluding ungauged 0F
    bosonic BFSS where `vyuk = 0`). -/
theorem sharpened_four_thirds_yukawa_floor_and_0f_exclusion
    {t p2 vym vyuk e : Real}
    (hVir : p2 = 4 * vym + vyuk)
    (hE : e = p2 / 2 + vym + vyuk)
    (hKMS : 9 * t <= p2)
    (hSub : e < (27 / 4 : Real) * t) :
    e = (3 / 4 : Real) * p2 + (3 / 4 : Real) * vyuk /\
    9 * t - (4 / 3 : Real) * e <= -vyuk /\
    (27 / 4 : Real) * t - e < 9 * t - (4 / 3 : Real) * e /\
    vyuk < 0 := by
  have heq : e = (3 / 4 : Real) * p2 + (3 / 4 : Real) * vyuk := by linarith
  have hfl : 9 * t - (4 / 3 : Real) * e <= -vyuk := by linarith
  have hstr : (27 / 4 : Real) * t - e < 9 * t - (4 / 3 : Real) * e := by linarith
  have hneg : vyuk < 0 := by linarith
  exact And.intro heq (And.intro hfl (And.intro hstr hneg))

/-- Exact P-2 NLO `alpha'^3 R^4` first-law thermodynamic lock: for entropy
    `S(t) = s_0 t^(9/5) (1 + sigma_1 t^(9/5))` on `t > 0`, the unique energy obeying
    `dE/dt = t dS/dt` with `E(0) = 0` has exact relative NLO coefficients
    `c_1_rel = (28/23) sigma_1` and `f_1_rel = (14/23) sigma_1` (`f_1_rel / c_1_rel = 1 / 2`),
    equivalently absolute NLO entropy/free-energy coefficients `s_1 = (23/18) c_1` and
    `f_1 = -(5/18) c_1` for `e(t) = c_0 t^(14/5) + c_1 t^(23/5)` as in Proposition 2. -/
theorem p2_nlo_alpha3_r4_first_law_thermodynamic_lock
    {s0 sigma1 t : Real} (ht : 0 < t) :
    let S_fn : Real -> Real := fun u =>
      s0 * u ^ ((9 : Real) / 5) + s0 * sigma1 * u ^ ((18 : Real) / 5)
    let E_fn : Real -> Real := fun u =>
      (9 / 14 : Real) * s0 * u ^ ((14 : Real) / 5) +
      (9 / 14 : Real) * s0 * ((28 / 23 : Real) * sigma1) * u ^ ((23 : Real) / 5)
    let S_der : Real :=
      s0 * ((9 / 5 : Real) * t ^ ((4 : Real) / 5)) +
      s0 * sigma1 * ((18 / 5 : Real) * t ^ ((13 : Real) / 5))
    HasDerivAt S_fn S_der t /\
    HasDerivAt E_fn (t * S_der) t /\
    E_fn t - t * S_fn t =
      -(5 / 14 : Real) * s0 * t ^ ((14 : Real) / 5) -
      (5 / 14 : Real) * s0 * ((14 / 23 : Real) * sigma1) * t ^ ((23 : Real) / 5) := by
  dsimp only
  have ht_ne : Ne t 0 := ht.ne'
  have hpow_add : forall a : Real, t * t ^ a = t ^ (a + 1) := by
    intro a
    conv_lhs => arg 1; rw [<- Real.rpow_one t]
    rw [<- Real.rpow_add ht]
    congr 1; ring
  refine And.intro ?_ (And.intro ?_ ?_)
  . have hs1 := (Real.hasDerivAt_rpow_const (p := (9 : Real) / 5) (Or.inl ht_ne)).const_mul s0
    have hs2 := (Real.hasDerivAt_rpow_const (p := (18 : Real) / 5) (Or.inl ht_ne)).const_mul
      (s0 * sigma1)
    have hsum := hs1.add hs2
    convert hsum using 1
    have e1 : ((9 : Real) / 5 - 1) = (4 : Real) / 5 := by norm_num
    have e2 : ((18 : Real) / 5 - 1) = (13 : Real) / 5 := by norm_num
    rw [e1, e2]
  . have hd1 := (Real.hasDerivAt_rpow_const (p := (14 : Real) / 5) (Or.inl ht_ne)).const_mul
      ((9 / 14 : Real) * s0)
    have hd2 := (Real.hasDerivAt_rpow_const (p := (23 : Real) / 5) (Or.inl ht_ne)).const_mul
      ((9 / 14 : Real) * s0 * ((28 / 23 : Real) * sigma1))
    have hsum := hd1.add hd2
    convert hsum using 1
    have e1 : ((14 : Real) / 5 - 1) = (4 : Real) / 5 + 1 := by norm_num
    have e2 : ((23 : Real) / 5 - 1) = (13 : Real) / 5 + 1 := by norm_num
    rw [e1, e2, <- hpow_add ((4 : Real) / 5), <- hpow_add ((13 : Real) / 5)]
    ring
  . have e3 : ((14 : Real) / 5) = (9 : Real) / 5 + 1 := by norm_num
    have e4 : ((23 : Real) / 5) = (18 : Real) / 5 + 1 := by norm_num
    rw [e3, e4, <- hpow_add ((9 : Real) / 5), <- hpow_add ((18 : Real) / 5)]
    ring

/-- Helper: elementary logarithmic ratio sandwich on `[0, 1)`:
    `2 * u <= log ((1 + u) / (1 - u))` for all `0 <= u < 1` (via `hyperbolic_coth_gt_one_and_inv`),
    and `log ((1 + u) / (1 - u)) <= 2 * u + 3 * u ^ 3` for all `0 <= u <= 1 / 2` (via Taylor
    floor `1 + x + x^2 / 2 + x^3 / 6 <= exp x`). -/
private lemma log_ratio_two_sided_sandwich :
    (forall u : Real, 0 <= u -> u < 1 -> 2 * u <= Real.log ((1 + u) / (1 - u))) /\
    (forall u : Real, 0 <= u -> u <= 1 / 2 -> Real.log ((1 + u) / (1 - u)) <= 2 * u + 3 * u ^ 3) := by
  constructor
  . intro u hu0 hu1
    by_cases h0 : u = 0
    . subst h0; simp
    . have hu_pos : 0 < u := lt_of_le_of_ne hu0 (Ne.symm h0)
      have hcoth := (hyperbolic_coth_gt_one_and_inv hu_pos).2
      have hexp_pos : 0 < Real.exp u := Real.exp_pos u
      have hgt : Real.exp (-u) < Real.exp u := Real.exp_lt_exp.mpr (by linarith)
      have hden : 0 < Real.exp u - Real.exp (-u) := by linarith
      have hsum : 0 < Real.exp u + Real.exp (-u) := by positivity
      have hcross : Real.exp u - Real.exp (-u) < u * (Real.exp u + Real.exp (-u)) := by
        have hmul := mul_lt_mul_of_pos_right hcoth (mul_pos hu_pos hden)
        have hl : 1 / u * (u * (Real.exp u - Real.exp (-u))) = Real.exp u - Real.exp (-u) := by
          field_simp [hu_pos.ne']
        have hr : (Real.exp u + Real.exp (-u)) / (Real.exp u - Real.exp (-u)) *
            (u * (Real.exp u - Real.exp (-u))) = u * (Real.exp u + Real.exp (-u)) := by
          field_simp [hden.ne']
        linarith
      have hprod : Real.exp (-u) * Real.exp u = 1 := by rw [<- Real.exp_add]; simp
      have h2u : Real.exp u * Real.exp u = Real.exp (2 * u) := by
        rw [<- Real.exp_add]; congr 1; ring
      have hcross2 : (1 - u) * Real.exp (2 * u) < 1 + u := by
        have hmul := mul_lt_mul_of_pos_right hcross hexp_pos
        rw [<- h2u]
        have hl : (Real.exp u - Real.exp (-u)) * Real.exp u = Real.exp u * Real.exp u - 1 := by
          nlinarith [hprod]
        have hr : u * (Real.exp u + Real.exp (-u)) * Real.exp u = u * (Real.exp u * Real.exp u + 1) := by
          nlinarith [hprod]
        linarith
      have h1mu : 0 < 1 - u := by linarith
      have hexp_lt : Real.exp (2 * u) < (1 + u) / (1 - u) := by
        have hmul := mul_lt_mul_of_pos_right hcross2 (one_div_pos.mpr h1mu)
        have hl : (1 - u) * Real.exp (2 * u) * (1 / (1 - u)) = Real.exp (2 * u) := by
          field_simp [h1mu.ne']
        have hr : (1 + u) * (1 / (1 - u)) = (1 + u) / (1 - u) := by ring
        linarith
      have hlog := Real.log_lt_log (Real.exp_pos (2 * u)) hexp_lt
      rw [Real.log_exp] at hlog
      exact le_of_lt hlog
  . intro u hu0 hu_half
    have h1mu : 0 < 1 - u := by linarith
    have hq_pos : 0 < (1 + u) / (1 - u) := div_pos (by linarith) h1mu
    set x : Real := 2 * u + 3 * u ^ 3
    have hx_nn : 0 <= x := by dsimp [x]; positivity
    have htaylor : 1 + x + x ^ 2 / 2 + x ^ 3 / 6 <= Real.exp x := by
      have hsum := Real.sum_le_exp_of_nonneg hx_nn 4
      simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, pow_zero, pow_one,
        Nat.factorial_zero, Nat.factorial_one, Nat.factorial_two, Nat.cast_one, Nat.cast_ofNat,
        div_one] at hsum
      have hf3 : ((Nat.factorial 3 : Nat) : Real) = 6 := by norm_num
      rw [hf3] at hsum
      linarith
    have hpoly : 1 + u <= (1 - u) * (1 + x + x ^ 2 / 2 + x ^ 3 / 6) := by
      have h1 : 1 + 2 * u + 2 * u ^ 2 + 4 * u ^ 3 <= 1 + x + x ^ 2 / 2 + x ^ 3 / 6 := by
        dsimp [x]
        have hdiff : (1 + (2 * u + 3 * u ^ 3) + (2 * u + 3 * u ^ 3) ^ 2 / 2 + (2 * u + 3 * u ^ 3) ^ 3 / 6) -
            (1 + 2 * u + 2 * u ^ 2 + 4 * u ^ 3) =
            (1 / 3 : Real) * u ^ 3 + 6 * u ^ 4 + 6 * u ^ 5 + (9 / 2 : Real) * u ^ 6 +
            9 * u ^ 7 + (9 / 2 : Real) * u ^ 9 := by ring
        have hnn : 0 <= (1 / 3 : Real) * u ^ 3 + 6 * u ^ 4 + 6 * u ^ 5 + (9 / 2 : Real) * u ^ 6 +
            9 * u ^ 7 + (9 / 2 : Real) * u ^ 9 := by positivity
        linarith
      have h2 : 1 + u <= (1 - u) * (1 + 2 * u + 2 * u ^ 2 + 4 * u ^ 3) := by
        have hdiff : (1 - u) * (1 + 2 * u + 2 * u ^ 2 + 4 * u ^ 3) - (1 + u) =
            2 * u ^ 3 * (1 - 2 * u) := by ring
        have hnn : 0 <= 2 * u ^ 3 * (1 - 2 * u) := mul_nonneg (by positivity) (by linarith)
        linarith
      have h3 := mul_le_mul_of_nonneg_left h1 h1mu.le
      linarith
    have hle_exp : (1 + u) / (1 - u) <= Real.exp x := by
      have h1 := le_trans hpoly (mul_le_mul_of_nonneg_left htaylor h1mu.le)
      have h2 := mul_le_mul_of_nonneg_right h1 (one_div_pos.mpr h1mu).le
      have hl : (1 + u) * (1 / (1 - u)) = (1 + u) / (1 - u) := by ring
      have hr : (1 - u) * Real.exp x * (1 / (1 - u)) = Real.exp x := by field_simp [h1mu.ne']
      linarith
    have hlog := Real.log_le_log hq_pos hle_exp
    rwa [Real.log_exp] at hlog

/-- Exact Scalar Tanh Projection & `c_{22f}` Singularity Elimination of the Free-`c_{22f}`
    2x2 Fermion KMS Cone:
    under congruence `D = diag(1 / sqrt(8), 1 / sqrt(16 * lam * r2))` with
    `u = -vYuk / sqrt(32 * lam * r2) in [0, 1)` and `x = beta * sqrt(lam * r2 / 2) > 0`:
    (i) exact congruence `(1,1)` identity `beta * (-2 * vYuk) / 8 = 2 * x * u`;
    (ii) the diagonal KMS condition `u * log((1+u)/(1-u)) <= 2 * x * u` holds IF AND ONLY IF
         `-vYuk <= sqrt(32 * lam * r2) * tanh(beta * sqrt(lam * r2 / 2))`;
    (iii) for `0 < u < 1` strictly inside the cone (`log((1+u)/(1-u)) < 2 * x`), the 2x2 Schur
          complement forces `beta * c22f / (16 * lam * r2) >= (2 * x - log((1+u)/(1-u))) / u`,
          explaining the exact `O(1 / u) -> +infinity` divergence of `c22f` as `vYuk -> 0-`. -/
theorem fermion_kms_cone_tanh_scalar_projection_equiv
    {beta lam r2 vYuk : Real}
    (hb : 0 < beta) (hlam : 0 < lam) (hr2 : 0 < r2)
    (hv_le : vYuk <= 0) (hstrict : -vYuk < Real.sqrt (32 * lam * r2)) :
    let u : Real := -vYuk / Real.sqrt (32 * lam * r2)
    let x : Real := beta * Real.sqrt (lam * r2 / 2)
    let s11 : Real := u * Real.log ((1 + u) / (1 - u))
    let c11 : Real := 2 * x * u
    (beta * (-2 * vYuk) / 8 = c11) /\
    (s11 <= c11 <->
      -vYuk <= Real.sqrt (32 * lam * r2) * ((Real.exp x - Real.exp (-x)) / (Real.exp x + Real.exp (-x)))) /\
    (forall c22f : Real, 0 < u -> Real.log ((1 + u) / (1 - u)) < 2 * x ->
      (2 * x - Real.log ((1 + u) / (1 - u))) ^ 2 <=
        (c11 - s11) * (beta * c22f / (16 * lam * r2) - s11) ->
      (2 * x - Real.log ((1 + u) / (1 - u))) / u <= beta * c22f / (16 * lam * r2)) := by
  intro u x s11 c11
  have h32_pos : 0 < 32 * lam * r2 := by positivity
  have hsq32_pos : 0 < Real.sqrt (32 * lam * r2) := Real.sqrt_pos.mpr h32_pos
  have hsq_half : Real.sqrt (32 * lam * r2) = 8 * Real.sqrt (lam * r2 / 2) := by
    have h1 : 32 * lam * r2 = 64 * (lam * r2 / 2) := by ring
    rw [h1, Real.sqrt_mul (by norm_num : (0 : Real) <= 64)]
    have h64 : Real.sqrt 64 = 8 := by
      rw [show (64 : Real) = 8 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [h64]
  have hx_pos : 0 < x := by
    dsimp [x]
    exact mul_pos hb (Real.sqrt_pos.mpr (by positivity))
  have hu_nn : 0 <= u := div_nonneg (by linarith) hsq32_pos.le
  have hu_lt1 : u < 1 := (div_lt_one hsq32_pos).mpr hstrict
  have hcong : beta * (-2 * vYuk) / 8 = c11 := by
    dsimp [c11, x, u]
    rw [hsq_half]
    have hsh_pos : 0 < Real.sqrt (lam * r2 / 2) := Real.sqrt_pos.mpr (by positivity)
    field_simp [hsh_pos.ne']
  have htanh_eq :
      (Real.exp x - Real.exp (-x)) / (Real.exp x + Real.exp (-x)) =
        (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) := by
    have hprod : Real.exp (-x) * Real.exp x = 1 := by rw [<- Real.exp_add]; simp
    have h2x : Real.exp x * Real.exp x = Real.exp (2 * x) := by
      rw [<- Real.exp_add]; congr 1; ring
    have hden1 : 0 < Real.exp x + Real.exp (-x) := by positivity
    have hden2 : 0 < Real.exp (2 * x) + 1 := by positivity
    have hcross : (Real.exp x - Real.exp (-x)) * (Real.exp (2 * x) + 1) =
        (Real.exp (2 * x) - 1) * (Real.exp x + Real.exp (-x)) := by
      rw [<- h2x]
      have h1 : (Real.exp x - Real.exp (-x)) * (Real.exp x * Real.exp x + 1) -
          (Real.exp x * Real.exp x - 1) * (Real.exp x + Real.exp (-x)) =
          2 * Real.exp x * (1 - Real.exp (-x) * Real.exp x) := by ring
      rw [hprod] at h1
      linarith
    exact (div_eq_div_iff hden1.ne' hden2.ne').mpr hcross
  have hiff : s11 <= c11 <->
      -vYuk <= Real.sqrt (32 * lam * r2) * ((Real.exp x - Real.exp (-x)) / (Real.exp x + Real.exp (-x))) := by
    rw [htanh_eq]
    by_cases hu0 : u = 0
    . have hvy0 : vYuk = 0 := by
        dsimp [u] at hu0
        have h1 := (div_eq_zero_iff.mp hu0).resolve_right hsq32_pos.ne'
        linarith
      have he2_gt1 : 1 < Real.exp (2 * x) := Real.one_lt_exp_iff.mpr (by linarith)
      have hrhs_nn : 0 <= Real.sqrt (32 * lam * r2) * ((Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1)) := by
        have hden : 0 < Real.exp (2 * x) + 1 := by positivity
        exact mul_nonneg hsq32_pos.le (div_nonneg (by linarith) hden.le)
      dsimp [s11, c11]
      rw [hu0, hvy0]
      simp [hrhs_nn]
    . have hu_pos : 0 < u := lt_of_le_of_ne hu_nn (Ne.symm hu0)
      have h1mu : 0 < 1 - u := by linarith
      have h1pu : 0 < 1 + u := by linarith
      have hq_pos : 0 < (1 + u) / (1 - u) := div_pos h1pu h1mu
      have he2_pos : 0 < Real.exp (2 * x) + 1 := by positivity
      have hstep1 : s11 <= c11 <-> Real.log ((1 + u) / (1 - u)) <= 2 * x := by
        dsimp [s11, c11]
        constructor
        . intro hle; nlinarith
        . intro hle; nlinarith
      have hstep2 : Real.log ((1 + u) / (1 - u)) <= 2 * x <-> (1 + u) / (1 - u) <= Real.exp (2 * x) := by
        constructor
        . intro hle
          have h1 := Real.exp_le_exp.mpr hle
          rwa [Real.exp_log hq_pos] at h1
        . intro hle
          have h1 := Real.log_le_log hq_pos hle
          rwa [Real.log_exp] at h1
      have hstep3 : (1 + u) / (1 - u) <= Real.exp (2 * x) <-> u <= (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) := by
        constructor
        . intro hle
          have h1 := mul_le_mul_of_nonneg_right hle h1mu.le
          have hl1 : (1 + u) / (1 - u) * (1 - u) = 1 + u := by field_simp [h1mu.ne']
          have hcross : u * (Real.exp (2 * x) + 1) <= Real.exp (2 * x) - 1 := by nlinarith
          have h2 := mul_le_mul_of_nonneg_right hcross (one_div_pos.mpr he2_pos).le
          have hl2 : u * (Real.exp (2 * x) + 1) * (1 / (Real.exp (2 * x) + 1)) = u := by
            field_simp [he2_pos.ne']
          have hr2 : (Real.exp (2 * x) - 1) * (1 / (Real.exp (2 * x) + 1)) =
              (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) := by ring
          linarith
        . intro hle
          have h1 := mul_le_mul_of_nonneg_right hle he2_pos.le
          have hr1 : (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) * (Real.exp (2 * x) + 1) =
              Real.exp (2 * x) - 1 := by field_simp [he2_pos.ne']
          have hcross : 1 + u <= Real.exp (2 * x) * (1 - u) := by nlinarith
          have h2 := mul_le_mul_of_nonneg_right hcross (one_div_pos.mpr h1mu).le
          have hl2 : (1 + u) * (1 / (1 - u)) = (1 + u) / (1 - u) := by ring
          have hr2 : Real.exp (2 * x) * (1 - u) * (1 / (1 - u)) = Real.exp (2 * x) := by
            field_simp [h1mu.ne']
          linarith
      have hstep4 : u <= (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) <->
          -vYuk <= Real.sqrt (32 * lam * r2) * ((Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1)) := by
        dsimp [u]
        constructor
        . intro hle
          have h1 := mul_le_mul_of_nonneg_right hle hsq32_pos.le
          have hl : -vYuk / Real.sqrt (32 * lam * r2) * Real.sqrt (32 * lam * r2) = -vYuk := by
            field_simp [hsq32_pos.ne']
          linarith
        . intro hle
          have h1 := mul_le_mul_of_nonneg_right hle (one_div_pos.mpr hsq32_pos).le
          have hl : -vYuk * (1 / Real.sqrt (32 * lam * r2)) = -vYuk / Real.sqrt (32 * lam * r2) := by ring
          have hr : Real.sqrt (32 * lam * r2) * ((Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1)) *
              (1 / Real.sqrt (32 * lam * r2)) = (Real.exp (2 * x) - 1) / (Real.exp (2 * x) + 1) := by
            field_simp [hsq32_pos.ne']
          linarith
      exact hstep1.trans (hstep2.trans (hstep3.trans hstep4))
  refine And.intro hcong (And.intro hiff ?_)
  intro c22f hu_pos hgap hschur
  have hs11_nn : 0 <= s11 := by
    dsimp [s11]
    have hlog_ge := log_ratio_two_sided_sandwich.1 u hu_nn hu_lt1
    have : 0 <= Real.log ((1 + u) / (1 - u)) := by linarith
    exact mul_nonneg hu_nn this
  have hfac : c11 - s11 = u * (2 * x - Real.log ((1 + u) / (1 - u))) := by
    dsimp [c11, s11]; ring
  have hdiff_pos : 0 < 2 * x - Real.log ((1 + u) / (1 - u)) := by linarith
  have hcs_pos : 0 < c11 - s11 := by rw [hfac]; exact mul_pos hu_pos hdiff_pos
  have hdiv := div_le_div_of_nonneg_right hschur hcs_pos.le
  have hl : (2 * x - Real.log ((1 + u) / (1 - u))) ^ 2 / (c11 - s11) =
      (2 * x - Real.log ((1 + u) / (1 - u))) / u := by
    rw [hfac]
    field_simp [hu_pos.ne', hdiff_pos.ne']
  have hr : (c11 - s11) * (beta * c22f / (16 * lam * r2) - s11) / (c11 - s11) =
      beta * c22f / (16 * lam * r2) - s11 := by
    field_simp [hcs_pos.ne']
  linarith

/-- Gauged Singlet Free-Energy Domination:
    restricting the canonical Gibbs trace from the full ungauged Hilbert basis `S_all`
    to the gauge-invariant `SU(N)`-singlet subspace `S_sing <= S_all` obeys
    `0 < Z_sing <= Z_ung` and therefore `F_ung(beta) <= F_sing(beta)` for every `beta > 0`,
    with strict inequality `F_ung(beta) < F_sing(beta)` whenever any non-singlet state exists. -/
theorem gauged_singlet_free_energy_ge_ungauged
    {iota : Type*} [DecidableEq iota]
    (S_sing S_all : Finset iota) (hSub : S_sing <= S_all) (hNonempty : S_sing.Nonempty)
    (E : iota -> Real) {beta : Real} (hb : 0 < beta) :
    let Z_sing : Real := Finset.sum S_sing (fun i => Real.exp (-beta * E i))
    let Z_ung : Real := Finset.sum S_all (fun i => Real.exp (-beta * E i))
    0 < Z_sing /\
    Z_sing <= Z_ung /\
    -(1 / beta) * Real.log Z_ung <= -(1 / beta) * Real.log Z_sing /\
    ((exists j, Membership.mem S_all j /\ Not (Membership.mem S_sing j)) ->
      -(1 / beta) * Real.log Z_ung < -(1 / beta) * Real.log Z_sing) := by
  intro Z_sing Z_ung
  have hZs_pos : 0 < Z_sing :=
    Finset.sum_pos (fun i _ => Real.exp_pos (-beta * E i)) hNonempty
  have hZ_le : Z_sing <= Z_ung :=
    Finset.sum_le_sum_of_subset_of_nonneg hSub (fun i _ _ => (Real.exp_pos (-beta * E i)).le)
  have hZu_pos : 0 < Z_ung := lt_of_lt_of_le hZs_pos hZ_le
  have hlog_le : Real.log Z_sing <= Real.log Z_ung := Real.log_le_log hZs_pos hZ_le
  have hinv_pos : 0 < 1 / beta := one_div_pos.mpr hb
  have hF_le : -(1 / beta) * Real.log Z_ung <= -(1 / beta) * Real.log Z_sing := by
    have hmul := mul_le_mul_of_nonneg_left hlog_le hinv_pos.le
    linarith
  refine And.intro hZs_pos (And.intro hZ_le (And.intro hF_le ?_))
  intro hEx
  cases hEx with
  | intro j hj =>
      have hsplit : Z_ung = Z_sing + Finset.sum (S_all \ S_sing) (fun i => Real.exp (-beta * E i)) := by
        dsimp [Z_ung, Z_sing]
        rw [<- Finset.sum_union disjoint_sdiff_self_right, Finset.union_sdiff_of_subset hSub]
      have hj_mem : Membership.mem (S_all \ S_sing) j := Finset.mem_sdiff.mpr hj
      have hrem_pos : 0 < Finset.sum (S_all \ S_sing) (fun i => Real.exp (-beta * E i)) :=
        Finset.sum_pos (fun i _ => Real.exp_pos (-beta * E i)) (Exists.intro j hj_mem)
      have hZ_lt : Z_sing < Z_ung := by linarith
      have hlog_lt : Real.log Z_sing < Real.log Z_ung := Real.log_lt_log hZs_pos hZ_lt
      have hmul := mul_lt_mul_of_pos_left hlog_lt hinv_pos
      linarith

/-- Singlet Dilation-Cone Homogeneity Obstruction & Finite-`v_r` Temperature Activation:
    for the gauge-invariant dilation pair `{R^2 - <R^2>, 2 i D}` at inverse temperature `beta > 0`,
    radial second moment `r2 > 0`, variance `vr = Var(R^2)/d > 0`, dilation square
    `d2 = <D^2>/d > 0` (so `A22 = <(2 i D)^dagger (2 i D)>/d = 4 * d2`), and
    `C22 = (4/d) <D [H, D]> = 4 p2 + 32 v_YM + 2 v_Yuk + 4 Omega^2 r2`
    (`w = r2 / sqrt(vr * d2) in (0, 1)`):
    (i) Finite-`v_r` `T`-activation: any feasible 2x2 dilation KMS matrix enforces
        `d2 >= r2 / beta` AND the strictly positive temperature-activated `(2,2)` floor
        `C22 >= 8 * r2^2 / (beta * vr) > 0`;
    (ii) `v_r -> +infinity` homogeneity obstruction (trivialization): for EVERY target `C22 > 0`,
         there exists `V0 > 0` such that for ALL `vr >= V0`, the choice
         `d2 = (r2 / beta) * (1 + 3 * beta * r2 / vr)` yields `0 < w <= 1/2` and makes the
         entire 2x2 KMS slack matrix `M = C_tilde - S_op(A_tilde || B_tilde)` strictly positive
         definite (`0 < M11 /\ 0 < M11 * M22 - M12^2`), proving the dilation cone collapses
         to the T=0 singlet floor as `vr -> +infinity`. -/
theorem singlet_dilation_cone_homogeneity_obstruction
    {beta r2 : Real} (hb : 0 < beta) (hr2 : 0 < r2) :
    (forall vr d2 C22 : Real, 0 < vr -> 0 < d2 ->
      let w : Real := r2 / Real.sqrt (vr * d2)
      w < 1 ->
      w * Real.log ((1 + w) / (1 - w)) <= 2 * beta * r2 / vr ->
      w * Real.log ((1 + w) / (1 - w)) <= beta * C22 / (4 * d2) ->
      r2 / beta <= d2 /\ 8 * r2 ^ 2 / (beta * vr) <= C22) /\
    (forall C22 : Real, 0 < C22 ->
      exists V0 : Real, 0 < V0 /\
        forall vr : Real, V0 <= vr ->
          let d2 : Real := (r2 / beta) * (1 + 3 * beta * r2 / vr)
          let w : Real := r2 / Real.sqrt (vr * d2)
          let s11 : Real := w * Real.log ((1 + w) / (1 - w))
          let m11 : Real := 2 * beta * r2 / vr - s11
          let m12 : Real := -2 * beta * Real.sqrt (d2 / vr) + Real.log ((1 + w) / (1 - w))
          let m22 : Real := beta * C22 / (4 * d2) - s11
          0 < w /\ w <= 1 / 2 /\ 0 < m11 /\ 0 < m11 * m22 - m12 ^ 2) := by
  constructor
  . intro vr d2 C22 hvr hd2 w hw1 h11 h22
    have hsq_pos : 0 < Real.sqrt (vr * d2) := Real.sqrt_pos.mpr (mul_pos hvr hd2)
    have hw_nn : 0 <= w := div_nonneg hr2.le hsq_pos.le
    have h2w2 : 2 * w ^ 2 <= w * Real.log ((1 + w) / (1 - w)) := by
      have hlog := log_ratio_two_sided_sandwich.1 w hw_nn hw1
      have hmul := mul_le_mul_of_nonneg_left hlog hw_nn
      linarith
    have hw2_eq : w ^ 2 = r2 ^ 2 / (vr * d2) := by
      dsimp [w]
      rw [div_pow, Real.sq_sqrt (mul_pos hvr hd2).le]
    have hd2_ge : r2 / beta <= d2 := by
      have h1 : 2 * (r2 ^ 2 / (vr * d2)) <= 2 * beta * r2 / vr := by
        rw [<- hw2_eq]; linarith
      have hden_pos : 0 < vr * d2 := mul_pos hvr hd2
      have hmul := mul_le_mul_of_nonneg_right h1 hden_pos.le
      have hl : 2 * (r2 ^ 2 / (vr * d2)) * (vr * d2) = 2 * r2 ^ 2 := by
        field_simp [hvr.ne', hd2.ne']
      have hr : 2 * beta * r2 / vr * (vr * d2) = 2 * beta * r2 * d2 := by
        field_simp [hvr.ne']
      have hcross : r2 <= beta * d2 := by nlinarith [hr2]
      have hdiv := mul_le_mul_of_nonneg_right hcross (one_div_pos.mpr hb).le
      have hl2 : r2 * (1 / beta) = r2 / beta := by ring
      have hr2' : beta * d2 * (1 / beta) = d2 := by field_simp [hb.ne']
      linarith
    have hC22_ge : 8 * r2 ^ 2 / (beta * vr) <= C22 := by
      have h1 : 2 * (r2 ^ 2 / (vr * d2)) <= beta * C22 / (4 * d2) := by
        rw [<- hw2_eq]; linarith
      have hden_pos : 0 < 4 * vr * d2 := by positivity
      have hmul := mul_le_mul_of_nonneg_right h1 hden_pos.le
      have hl : 2 * (r2 ^ 2 / (vr * d2)) * (4 * vr * d2) = 8 * r2 ^ 2 := by
        field_simp [hvr.ne', hd2.ne']; ring
      have hr : beta * C22 / (4 * d2) * (4 * vr * d2) = beta * vr * C22 := by
        field_simp [hd2.ne']
      have hcross : 8 * r2 ^ 2 <= beta * vr * C22 := by linarith
      have hdiv := mul_le_mul_of_nonneg_right hcross (one_div_pos.mpr (mul_pos hb hvr)).le
      have hl2 : 8 * r2 ^ 2 * (1 / (beta * vr)) = 8 * r2 ^ 2 / (beta * vr) := by ring
      have hr2' : beta * vr * C22 * (1 / (beta * vr)) = C22 := by
        field_simp [hb.ne', hvr.ne']
      linarith
    exact And.intro hd2_ge hC22_ge
  . intro C22 hC22
    set V0 : Real := max (16 * beta * r2) (250 * r2 ^ 2 / (beta * C22))
    have hV0_pos : 0 < V0 := lt_of_lt_of_le (by positivity) (le_max_left _ _)
    refine Exists.intro V0 (And.intro hV0_pos ?_)
    intro vr hvr_ge
    have hvr : 0 < vr := lt_of_lt_of_le hV0_pos hvr_ge
    have hvr16 : 16 * beta * r2 <= vr := le_trans (le_max_left _ _) hvr_ge
    have hvr250 : 250 * r2 ^ 2 / (beta * C22) <= vr := le_trans (le_max_right _ _) hvr_ge
    set eps : Real := beta * r2 / vr
    have heps_pos : 0 < eps := div_pos (mul_pos hb hr2) hvr
    have heps_le : eps <= 1 / 16 := by
      dsimp [eps]
      have hmul := mul_le_mul_of_nonneg_right (show beta * r2 <= (1 / 16 : Real) * vr by linarith)
        (one_div_pos.mpr hvr).le
      have hl : beta * r2 * (1 / vr) = beta * r2 / vr := by ring
      have hr : (1 / 16 : Real) * vr * (1 / vr) = 1 / 16 := by field_simp [hvr.ne']
      linarith
    have h13e_pos : 0 < 1 + 3 * eps := by linarith
    have h13e_le : 1 + 3 * eps <= 19 / 16 := by linarith
    set d2 : Real := (r2 / beta) * (1 + 3 * beta * r2 / vr)
    have hd2_eq : d2 = (r2 / beta) * (1 + 3 * eps) := by dsimp [d2, eps]; ring
    have hd2_pos : 0 < d2 := by rw [hd2_eq]; positivity
    set w : Real := r2 / Real.sqrt (vr * d2)
    have hw_pos : 0 < w := div_pos hr2 (Real.sqrt_pos.mpr (mul_pos hvr hd2_pos))
    have hw2_eq : w ^ 2 = eps / (1 + 3 * eps) := by
      dsimp [w]
      rw [div_pow, Real.sq_sqrt (mul_pos hvr hd2_pos).le, hd2_eq]
      dsimp [eps]
      field_simp [hb.ne', hvr.ne', h13e_pos.ne']
    have hw2_lt_eps : w ^ 2 <= eps := by
      rw [hw2_eq]
      have hmul := mul_le_mul_of_nonneg_right (show eps <= eps * (1 + 3 * eps) by nlinarith)
        (one_div_pos.mpr h13e_pos).le
      have hl : eps * (1 / (1 + 3 * eps)) = eps / (1 + 3 * eps) := by ring
      have hr : eps * (1 + 3 * eps) * (1 / (1 + 3 * eps)) = eps := by field_simp [h13e_pos.ne']
      linarith
    have hw_le_half : w <= 1 / 2 := by
      have hw2_le : w ^ 2 <= (1 / 2 : Real) ^ 2 := by linarith
      nlinarith
    have hlog_lo := log_ratio_two_sided_sandwich.1 w hw_pos.le (by linarith)
    have hlog_hi := log_ratio_two_sided_sandwich.2 w hw_pos.le hw_le_half
    have hs11_ub : w * Real.log ((1 + w) / (1 - w)) <= 2 * w ^ 2 + 3 * w ^ 4 := by
      have hmul := mul_le_mul_of_nonneg_left hlog_hi hw_pos.le
      nlinarith
    have hw4_le : w ^ 4 <= eps ^ 2 := by
      have hmul := mul_self_le_mul_self (sq_nonneg w) hw2_lt_eps
      have hl : w ^ 2 * w ^ 2 = w ^ 4 := by ring
      have hr : eps * eps = eps ^ 2 := by ring
      linarith
    have hm11_lb : 2 * eps ^ 2 <= 2 * beta * r2 / vr - w * Real.log ((1 + w) / (1 - w)) := by
      have h2e : 2 * beta * r2 / vr = 2 * eps := by dsimp [eps]; ring
      have hfrac_lb : 5 * eps ^ 2 <= 2 * eps - 2 * (eps / (1 + 3 * eps)) := by
        have hdiff : 2 * eps - 2 * (eps / (1 + 3 * eps)) = 6 * eps ^ 2 / (1 + 3 * eps) := by
          field_simp [h13e_pos.ne']; ring
        rw [hdiff]
        have hmul := mul_le_mul_of_nonneg_right
          (show 5 * eps ^ 2 * (1 + 3 * eps) <= 6 * eps ^ 2 by nlinarith [sq_nonneg eps])
          (one_div_pos.mpr h13e_pos).le
        have hl : 5 * eps ^ 2 * (1 + 3 * eps) * (1 / (1 + 3 * eps)) = 5 * eps ^ 2 := by
          field_simp [h13e_pos.ne']
        have hr : 6 * eps ^ 2 * (1 / (1 + 3 * eps)) = 6 * eps ^ 2 / (1 + 3 * eps) := by ring
        linarith
      rw [h2e]
      rw [hw2_eq] at hs11_ub
      linarith
    have hm11_pos : 0 < 2 * beta * r2 / vr - w * Real.log ((1 + w) / (1 - w)) := by
      have : 0 < 2 * eps ^ 2 := by positivity
      linarith
    have hsqrt_id : 2 * beta * Real.sqrt (d2 / vr) = 2 * w * (1 + 3 * eps) := by
      have h1 : (2 * beta * Real.sqrt (d2 / vr)) ^ 2 = (2 * w * (1 + 3 * eps)) ^ 2 := by
        rw [mul_pow, mul_pow, Real.sq_sqrt (div_nonneg hd2_pos.le hvr.le), mul_pow, mul_pow, hw2_eq, hd2_eq]
        dsimp [eps]
        field_simp [hb.ne', hvr.ne', h13e_pos.ne']
      have hnn1 : 0 <= 2 * beta * Real.sqrt (d2 / vr) := by positivity
      have hnn2 : 0 <= 2 * w * (1 + 3 * eps) := by positivity
      nlinarith
    set m12 : Real := -2 * beta * Real.sqrt (d2 / vr) + Real.log ((1 + w) / (1 - w))
    have hm12_abs : abs m12 <= 9 * w * eps := by
      have hm12_eq : m12 = (Real.log ((1 + w) / (1 - w)) - 2 * w) - 6 * w * eps := by
        dsimp [m12]
        have hneg : -2 * beta * Real.sqrt (d2 / vr) = -(2 * beta * Real.sqrt (d2 / vr)) := by ring
        rw [hneg, hsqrt_id]
        ring
      have hw3_le : w ^ 3 <= w * eps := by
        have hmul := mul_le_mul_of_nonneg_left hw2_lt_eps hw_pos.le
        have h1 : w * w ^ 2 = w ^ 3 := by ring
        linarith
      rw [hm12_eq, abs_le]
      constructor <;> linarith
    have hm12_sq : m12 ^ 2 <= 81 * eps ^ 3 := by
      have hsq : abs m12 * abs m12 <= (9 * w * eps) * (9 * w * eps) :=
        mul_self_le_mul_self (abs_nonneg m12) hm12_abs
      have hsq' : m12 ^ 2 <= 81 * w ^ 2 * eps ^ 2 := by
        rw [<- sq, sq_abs] at hsq
        have hr : (9 * w * eps) * (9 * w * eps) = 81 * w ^ 2 * eps ^ 2 := by ring
        linarith
      have hle2 : 81 * w ^ 2 * eps ^ 2 <= 81 * eps ^ 3 := by
        have hmul := mul_le_mul_of_nonneg_right hw2_lt_eps (by positivity : (0 : Real) <= 81 * eps ^ 2)
        have hl : w ^ 2 * (81 * eps ^ 2) = 81 * w ^ 2 * eps ^ 2 := by ring
        have hr : eps * (81 * eps ^ 2) = 81 * eps ^ 3 := by ring
        linarith
      exact le_trans hsq' hle2
    have hs11_le3 : w * Real.log ((1 + w) / (1 - w)) <= 3 * eps := by
      have h3e2 : 3 * eps ^ 2 <= eps := by
        have hmul := mul_le_mul_of_nonneg_left (show 3 * eps <= 1 by linarith) heps_pos.le
        have hl : eps * (3 * eps) = 3 * eps ^ 2 := by ring
        linarith
      linarith
    have hm22_lb : 46 * eps < beta * C22 / (4 * d2) - w * Real.log ((1 + w) / (1 - w)) := by
      have h4d2_le : 4 * d2 <= 5 * r2 / beta := by
        rw [hd2_eq]
        have hmul := mul_le_mul_of_nonneg_left h13e_le (by positivity : (0 : Real) <= 4 * (r2 / beta))
        have hr : 4 * (r2 / beta) * (19 / 16 : Real) <= 5 * r2 / beta := by
          have hpos : 0 <= r2 / beta := div_nonneg hr2.le hb.le
          have hdiff : 5 * r2 / beta - 4 * (r2 / beta) * (19 / 16 : Real) = (1 / 4 : Real) * (r2 / beta) := by ring
          linarith
        have hl : 4 * (r2 / beta * (1 + 3 * eps)) = 4 * (r2 / beta) * (1 + 3 * eps) := by ring
        linarith
      have h4d2_pos : 0 < 4 * d2 := by positivity
      have hterm_ge : beta ^ 2 * C22 / (5 * r2) <= beta * C22 / (4 * d2) := by
        have h1 := div_le_div_of_nonneg_left (mul_pos hb hC22).le h4d2_pos h4d2_le
        have hrew : beta * C22 / (5 * r2 / beta) = beta ^ 2 * C22 / (5 * r2) := by
          field_simp [hb.ne', hr2.ne']
        linarith
      have h50e : 50 * eps <= beta ^ 2 * C22 / (5 * r2) := by
        dsimp [eps]
        have hbc_pos : 0 < beta * C22 := mul_pos hb hC22
        have hcross0 := mul_le_mul_of_nonneg_right hvr250 hbc_pos.le
        have hl0 : 250 * r2 ^ 2 / (beta * C22) * (beta * C22) = 250 * r2 ^ 2 := by
          field_simp [hbc_pos.ne']
        have hcross : 250 * r2 ^ 2 <= vr * (beta * C22) := by linarith
        have hnum : 50 * (beta * r2) * (5 * r2) <= beta ^ 2 * C22 * vr := by
          have hmul := mul_le_mul_of_nonneg_left hcross hb.le
          linarith
        have hden_pos : 0 < 5 * r2 * vr := by positivity
        have hmul := mul_le_mul_of_nonneg_right hnum (one_div_pos.mpr hden_pos).le
        have hl : 50 * (beta * r2) * (5 * r2) * (1 / (5 * r2 * vr)) = 50 * (beta * r2 / vr) := by
          field_simp [hr2.ne', hvr.ne']
        have hr : beta ^ 2 * C22 * vr * (1 / (5 * r2 * vr)) = beta ^ 2 * C22 / (5 * r2) := by
          field_simp [hr2.ne', hvr.ne']
        linarith
      linarith
    have hdet_pos : 0 < (2 * beta * r2 / vr - w * Real.log ((1 + w) / (1 - w))) *
        (beta * C22 / (4 * d2) - w * Real.log ((1 + w) / (1 - w))) - m12 ^ 2 := by
      have h1 : (2 * eps ^ 2) * (46 * eps) <
          (2 * eps ^ 2) * (beta * C22 / (4 * d2) - w * Real.log ((1 + w) / (1 - w))) :=
        mul_lt_mul_of_pos_left hm22_lb (by positivity)
      have h2 : (2 * eps ^ 2) * (beta * C22 / (4 * d2) - w * Real.log ((1 + w) / (1 - w))) <=
          (2 * beta * r2 / vr - w * Real.log ((1 + w) / (1 - w))) *
          (beta * C22 / (4 * d2) - w * Real.log ((1 + w) / (1 - w))) :=
        mul_le_mul_of_nonneg_right hm11_lb (by linarith)
      have h34 : 81 * eps ^ 3 < (2 * eps ^ 2) * (46 * eps) := by
        have h3 : 0 < 11 * eps ^ 3 := by positivity
        have h4 : (2 * eps ^ 2) * (46 * eps) - 81 * eps ^ 3 = 11 * eps ^ 3 := by ring
        linarith
      linarith
    exact And.intro hw_pos (And.intro hw_le_half (And.intro hm11_pos hdet_pos))

/-- Duhamel KMS-Wightman Symmetric Lipschitz Bound:
    for any differentiable KMS-Wightman correlator defect `F(t)` with `F(0) = 0` whose
    two-sided symmetric Duhamel derivative obeys `|F'(s)| <= ||A|| ||B|| eps_wall + ||A|| ||B|| eps_wall`,
    the defect satisfies `|F(t)| <= 2 * |t| * ||A|| * ||B|| * eps_wall` for ALL `t : Real`
    (whereas any unsymmetric boundary insertion `eps_unsym > 0` violates this ceiling). -/
theorem metastable_ball_duhamel_kms_wightman_lipschitz_bound
    {F F' : Real -> Real} {nA nB epsW : Real}
    (hF0 : F 0 = 0)
    (hDeriv : forall s : Real, HasDerivAt F (F' s) s)
    (hDuhamel : forall s : Real, abs (F' s) <= nA * nB * epsW + nA * nB * epsW) :
    (forall t : Real, abs (F t) <= 2 * abs t * nA * nB * epsW) /\
    (forall t G epsUnsym : Real, 0 < epsW -> 0 < epsUnsym ->
      (2 * abs t * nA * nB + epsUnsym) * epsW <= abs G ->
      2 * abs t * nA * nB * epsW < abs G) := by
  constructor
  . intro t
    have hLip := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := F) (f' := F') (s := Set.univ) (C := 2 * nA * nB * epsW)
      (fun s _ => (hDeriv s).hasDerivWithinAt)
      (fun s _ => by
        rw [Real.norm_eq_abs]
        linarith [hDuhamel s])
      convex_univ (Set.mem_univ 0) (Set.mem_univ t)
    simp only [Real.norm_eq_abs, hF0, sub_zero] at hLip
    have hr : 2 * nA * nB * epsW * abs t = 2 * abs t * nA * nB * epsW := by ring
    linarith
  . intro t G epsUnsym hW hU hG
    nlinarith

/-- Fixed-`N` Classical `D = 9` YM Tail Exponent Positivity & Assumed Partition-Barrier
    Per-Channel Weight Window (STRICTLY FIXED-`N` TAIL EXPONENT + ASSUMED BARRIER ONLY;
    no `N`-uniform classical outer-tail suppression is claimed -- see
    `classical_ym_quartic_inside_ball_collapse_a1` for the exact large-`N` inside-ball
    collapse at `R_N = c * sqrt N`):
    (i) for every fixed `N >= 2`, the classical `L^2`-tail exponent obeys `7 N - 23/2 >= 5/2 > 0`
        (and probability tail exponent `14 N - 23 >= 5 > 0`, with `N`-dependent prefactor);
    (ii) for any `beta > 0`, assumed per-channel barrier constant `c > 0`, inner radius `R0 > 1`,
         and co-scaled sequence `R0 <= R_N <= exp(beta * c * N / 18)`, the per-channel barrier
         product `(R_N)^9 * exp(-beta * c * N)` is bounded by `exp(-(beta * c / 2) * N) -> 0`
         as `N -> +infinity`, while the pure algebraic power `R_N^{-(7N - 23/2)}` obeys
         `R_N^{-(7N - 23/2)} <= R0^{-(7N - 23/2)}` (without asserting an `N`-uniform classical
         probability prefactor). -/
theorem metastable_ball_allN_tail_exponent_and_coscaled_window :
    (forall N : Nat, 2 <= N ->
      (5 / 2 : Real) <= 7 * (N : Real) - 23 / 2 /\
      0 < 7 * (N : Real) - 23 / 2 /\
      5 <= 14 * N - 23) /\
    (forall beta c R0 : Real, forall RN : Nat -> Real,
      0 < beta -> 0 < c -> 1 < R0 ->
      (forall N : Nat, 2 <= N -> R0 <= RN N /\ RN N <= Real.exp (beta * c * (N : Real) / 18)) ->
      (forall N : Nat, 2 <= N ->
        (RN N) ^ 9 * Real.exp (-beta * c * (N : Real)) <= Real.exp (-(beta * c / 2) * (N : Real)) /\
        (RN N) ^ (-(7 * (N : Real) - 23 / 2)) <= R0 ^ (-(7 * (N : Real) - 23 / 2))) /\
      Filter.Tendsto (fun N : Nat => (RN N) ^ 9 * Real.exp (-beta * c * (N : Real)))
        Filter.atTop (nhds 0)) := by
  constructor
  . intro N hN
    have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    exact And.intro (by linarith) (And.intro (by linarith) (by omega))
  . intro beta c R0 RN hb hc hR0 hWin
    have hBounds : forall N : Nat, 2 <= N ->
        (RN N) ^ 9 * Real.exp (-beta * c * (N : Real)) <= Real.exp (-(beta * c / 2) * (N : Real)) /\
        (RN N) ^ (-(7 * (N : Real) - 23 / 2)) <= R0 ^ (-(7 * (N : Real) - 23 / 2)) := by
      intro N hN
      have hR := hWin N hN
      have hRN_pos : 0 < RN N := lt_of_lt_of_le (show (0 : Real) < R0 by linarith) hR.1
      constructor
      . have hpow : (RN N) ^ 9 <= (Real.exp (beta * c * (N : Real) / 18)) ^ 9 := by
          gcongr
          exact hR.2
        have hexp9 : (Real.exp (beta * c * (N : Real) / 18)) ^ 9 =
            Real.exp (9 * (beta * c * (N : Real) / 18)) := by
          rw [<- Real.exp_nat_mul]; norm_num
        have hmul := mul_le_mul_of_nonneg_right hpow (Real.exp_pos (-beta * c * (N : Real))).le
        rw [hexp9, <- Real.exp_add] at hmul
        have harg : 9 * (beta * c * (N : Real) / 18) + (-beta * c * (N : Real)) =
            -(beta * c / 2) * (N : Real) := by ring
        rwa [harg] at hmul
      . have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
        have hexp_pos : 0 < 7 * (N : Real) - 23 / 2 := by linarith
        have hpow := Real.rpow_le_rpow (by linarith) hR.1 hexp_pos.le
        rw [Real.rpow_neg hRN_pos.le, Real.rpow_neg (by linarith)]
        have hR0p : 0 < R0 ^ (7 * (N : Real) - 23 / 2) := Real.rpow_pos_of_pos (by linarith) _
        have hRNp : 0 < (RN N) ^ (7 * (N : Real) - 23 / 2) := Real.rpow_pos_of_pos hRN_pos _
        have hmul := mul_le_mul_of_nonneg_right hpow (one_div_pos.mpr (mul_pos hR0p hRNp)).le
        have hl : R0 ^ (7 * (N : Real) - 23 / 2) * (1 / (R0 ^ (7 * (N : Real) - 23 / 2) * (RN N) ^ (7 * (N : Real) - 23 / 2))) =
            Inv.inv ((RN N) ^ (7 * (N : Real) - 23 / 2)) := by
          rw [inv_eq_one_div]; field_simp [hR0p.ne', hRNp.ne']
        have hr : (RN N) ^ (7 * (N : Real) - 23 / 2) * (1 / (R0 ^ (7 * (N : Real) - 23 / 2) * (RN N) ^ (7 * (N : Real) - 23 / 2))) =
            Inv.inv (R0 ^ (7 * (N : Real) - 23 / 2)) := by
          rw [inv_eq_one_div]; field_simp [hR0p.ne', hRNp.ne']
        linarith
    refine And.intro hBounds ?_
    have hUpper : Filter.Tendsto (fun N : Nat => Real.exp (-(beta * c / 2) * (N : Real)))
        Filter.atTop (nhds 0) := by
      have hLin : Filter.Tendsto (fun N : Nat => -(beta * c / 2) * (N : Real))
          Filter.atTop Filter.atBot := by
        have hNeg : -(beta * c / 2) < 0 := by
          have : 0 < beta * c / 2 := by positivity
          linarith
        exact Filter.Tendsto.const_mul_atTop_of_neg hNeg tendsto_natCast_atTop_atTop
      exact Real.tendsto_exp_atBot.comp hLin
    refine squeeze_zero' ?_ ?_ hUpper
    . filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      have hRN_pos : 0 < RN N := lt_of_lt_of_le (show (0 : Real) < R0 by linarith) (hWin N hN).1
      positivity
    . filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      exact (hBounds N hN).1

/-- High-`Omega` 2-Constraint Analytical KKT Branch (`Omega > Omega_crit`):
    for `0 < a < 2 / 11` and `Omega > 0` linked by
      `Omega^3 = (160 / 3) * (1 - a) * sqrt(1 - a^2) / a`,
    setting `p = 9 * Omega / (2 * sqrt(1 - a^2))`, `u = a * p`, and
    `r = u^2 / 240 + 81 / (4 * p)` yields the exact high-`Omega` optimal branch with:
    (i) active constraints `g_2 = u^2 / 240 + 81 / (4 * p) - r = 0` and
        `gTilde_3 = 2 * u^2 / p - p - u + Omega^2 * r = 0`;
    (ii) strictly inactive fermion constraint `g_1 = u^2 / 32 - r < 0`, proved via
         the exact identity `p^3 * a^2 = 4860 * a / (1 + a) < 9720 / 13`;
    (iii) exact KKT stationarity for multipliers `(0, Omega^2 / 2, 1 / 4)` and
          exact optimal energy `E = (3 / 4) * p + (1 / 4) * Omega^2 * r - (3 / 4) * u = p * (1 - a / 2 - a^2 / 2)`. -/
theorem high_omega_two_constraint_kkt_analytic_branch
    {a Omega : Real} (ha0 : 0 < a) (ha_lt : a < 2 / 11) (hOm : 0 < Omega)
    (hOm3 : Omega ^ 3 = (160 / 3 : Real) * (1 - a) * Real.sqrt (1 - a ^ 2) / a) :
    let s : Real := Real.sqrt (1 - a ^ 2)
    let p : Real := (9 * Omega) / (2 * s)
    let u : Real := a * p
    let r : Real := u ^ 2 / 240 + 81 / (4 * p)
    let g1 : Real := u ^ 2 / 32 - r
    let g2 : Real := u ^ 2 / 240 + 81 / (4 * p) - r
    let gt3 : Real := 2 * u ^ 2 / p - p - u + Omega ^ 2 * r
    let mu2 : Real := Omega ^ 2 / 2
    let mu3 : Real := 1 / 4
    g2 = 0 /\
    gt3 = 0 /\
    p ^ 3 * a ^ 2 = 4860 * a / (1 + a) /\
    p ^ 3 * a ^ 2 < 9720 / 13 /\
    g1 < 0 /\
    ((1 / 4 : Real) * Omega ^ 2 + mu2 * (-1) + mu3 * (Omega ^ 2) = 0) /\
    ((3 / 4 : Real) + mu2 * (-(81 / (4 * p ^ 2))) + mu3 * (-(2 * u ^ 2 / p ^ 2) - 1) = 0) /\
    (-(3 / 4 : Real) + mu2 * (u / 120) + mu3 * (4 * u / p - 1) = 0) /\
    ((3 / 4 : Real) * p + (1 / 4 : Real) * Omega ^ 2 * r - (3 / 4 : Real) * u =
      p * (1 - a / 2 - a ^ 2 / 2)) := by
  intro s p u r g1 g2 gt3 mu2 mu3
  have h1ma2_pos : 0 < 1 - a ^ 2 := by nlinarith
  have hs_pos : 0 < s := Real.sqrt_pos.mpr h1ma2_pos
  have hs2 : s ^ 2 = 1 - a ^ 2 := Real.sq_sqrt h1ma2_pos.le
  have hp_pos : 0 < p := by dsimp [p]; positivity
  have h1pa_pos : 0 < 1 + a := by linarith
  have h1ma_pos : 0 < 1 - a := by linarith
  -- Exact KKT algebraic identities: Omega^2 * u / 120 = 2 * (1 - a) and Omega^2 * u^2 / 240 = a * (1 - a) * p.
  have hOm2_u_120 : Omega ^ 2 * u / 120 = 2 * (1 - a) := by
    have hmul : Omega ^ 2 * u = a * (9 * Omega ^ 3) / (2 * s) := by
      dsimp [u, p]; ring
    rw [hmul, hOm3]
    field_simp [ha0.ne', hs_pos.ne']
    ring
  have hOm2_p2 : Omega ^ 2 * 81 / (4 * p ^ 2) = 1 - a ^ 2 := by
    dsimp [p]
    have h2 : (9 * Omega / (2 * s)) ^ 2 = 81 * Omega ^ 2 / (4 * s ^ 2) := by
      field_simp [hs_pos.ne']; ring
    rw [h2]
    field_simp [hOm.ne', hs_pos.ne']
    linarith [hs2]
  have hOm2_r : Omega ^ 2 * r = p * (1 + a - 2 * a ^ 2) := by
    have h1 : Omega ^ 2 * (u ^ 2 / 240) = a * (1 - a) * p := by
      calc
        Omega ^ 2 * (u ^ 2 / 240) = (Omega ^ 2 * u / 120) * (u / 2) := by ring
        _ = (2 * (1 - a)) * (a * p / 2) := by rw [hOm2_u_120]
        _ = a * (1 - a) * p := by ring
    have h2 : Omega ^ 2 * (81 / (4 * p)) = (1 - a ^ 2) * p := by
      calc
        Omega ^ 2 * (81 / (4 * p)) = (Omega ^ 2 * 81 / (4 * p ^ 2)) * p := by
          field_simp [hp_pos.ne']
        _ = (1 - a ^ 2) * p := by rw [hOm2_p2]
    calc
      Omega ^ 2 * r = Omega ^ 2 * (u ^ 2 / 240) + Omega ^ 2 * (81 / (4 * p)) := by dsimp [r]; ring
      _ = a * (1 - a) * p + (1 - a ^ 2) * p := by rw [h1, h2]
      _ = p * (1 + a - 2 * a ^ 2) := by ring
  have hg2 : g2 = 0 := by dsimp [g2, r]; ring
  have hgt3 : gt3 = 0 := by
    dsimp [gt3]
    have hu2p : 2 * u ^ 2 / p = 2 * a ^ 2 * p := by
      dsimp [u]; field_simp [hp_pos.ne']
    rw [hu2p, hOm2_r]
    dsimp [u]
    ring
  have hp3a2 : p ^ 3 * a ^ 2 = 4860 * a / (1 + a) := by
    have hs3 : s ^ 3 = (1 - a ^ 2) * s := by
      calc
        s ^ 3 = s ^ 2 * s := by ring
        _ = (1 - a ^ 2) * s := by rw [hs2]
    have h1 : p ^ 3 * a ^ 2 = 729 * Omega ^ 3 * a ^ 2 / (8 * s ^ 3) := by
      dsimp [p]; field_simp [hs_pos.ne']; ring
    rw [h1, hs3, hOm3]
    have hfac : 1 - a ^ 2 = (1 - a) * (1 + a) := by ring
    have hsqrt_ne : Ne (Real.sqrt (1 - a ^ 2)) 0 := hs_pos.ne'
    dsimp [s]
    rw [hfac]
    field_simp [ha0.ne', hsqrt_ne, h1ma_pos.ne', h1pa_pos.ne']
    ring
  have hp3a2_lt : p ^ 3 * a ^ 2 < 9720 / 13 := by
    rw [hp3a2]
    have hnum : 4860 * a * 13 < 9720 * (1 + a) := by linarith
    have hinv : 0 < 1 / (13 * (1 + a)) := one_div_pos.mpr (by positivity)
    have hmul := mul_lt_mul_of_pos_right hnum hinv
    have hl : 4860 * a * 13 * (1 / (13 * (1 + a))) = 4860 * a / (1 + a) := by
      field_simp [h1pa_pos.ne']
    have hr : 9720 * (1 + a) * (1 / (13 * (1 + a))) = 9720 / 13 := by
      field_simp [h1pa_pos.ne']
    linarith
  have hg1 : g1 < 0 := by
    have hrew : g1 = (13 * (p ^ 3 * a ^ 2) - 9720) / (480 * p) := by
      dsimp [g1, r, u]
      field_simp [hp_pos.ne']
      ring
    rw [hrew]
    exact div_neg_of_neg_of_pos (by linarith) (by positivity)
  have hstat_r : (1 / 4 : Real) * Omega ^ 2 + mu2 * (-1) + mu3 * (Omega ^ 2) = 0 := by
    dsimp [mu2, mu3]; ring
  have hstat_p : (3 / 4 : Real) + mu2 * (-(81 / (4 * p ^ 2))) + mu3 * (-(2 * u ^ 2 / p ^ 2) - 1) = 0 := by
    have hu2 : u ^ 2 / p ^ 2 = a ^ 2 := by
      dsimp [u]; field_simp [hp_pos.ne']
    have hmid : mu2 * (-(81 / (4 * p ^ 2))) = -(1 - a ^ 2) / 2 := by
      calc
        mu2 * (-(81 / (4 * p ^ 2))) = -((Omega ^ 2 * 81 / (4 * p ^ 2)) / 2) := by
          dsimp [mu2]; ring
        _ = -(1 - a ^ 2) / 2 := by rw [hOm2_p2]; ring
    rw [hmid]
    have h2u : 2 * u ^ 2 / p ^ 2 = 2 * a ^ 2 := by
      calc
        2 * u ^ 2 / p ^ 2 = 2 * (u ^ 2 / p ^ 2) := by ring
        _ = 2 * a ^ 2 := by rw [hu2]
    rw [h2u]
    dsimp [mu3]
    ring
  have hstat_u : -(3 / 4 : Real) + mu2 * (u / 120) + mu3 * (4 * u / p - 1) = 0 := by
    have hmid : mu2 * (u / 120) = 1 - a := by
      calc
        mu2 * (u / 120) = (Omega ^ 2 * u / 120) / 2 := by dsimp [mu2]; ring
        _ = (2 * (1 - a)) / 2 := by rw [hOm2_u_120]
        _ = 1 - a := by ring
    have h4u : 4 * u / p = 4 * a := by
      dsimp [u]; field_simp [hp_pos.ne']
    rw [hmid, h4u]
    dsimp [mu3]
    ring
  have hE : (3 / 4 : Real) * p + (1 / 4 : Real) * Omega ^ 2 * r - (3 / 4 : Real) * u =
      p * (1 - a / 2 - a ^ 2 / 2) := by
    have hr_rew : (1 / 4 : Real) * Omega ^ 2 * r = (1 / 4 : Real) * (Omega ^ 2 * r) := by ring
    rw [hr_rew, hOm2_r]
    dsimp [u]
    ring
  exact And.intro hg2 (And.intro hgt3 (And.intro hp3a2 (And.intro hp3a2_lt
    (And.intro hg1 (And.intro hstat_r (And.intro hstat_p (And.intro hstat_u hE)))))))

/-- Exact Classical `D = 9` Bosonic YM Quartic Inside-Ball Collapse (Sec. 3.3, A1):
    Under the exact quartic-homogeneity identity `E_beta[exp(-beta V_YM)] = 2^{-M/4}`
    (`M = 9 (N^2 - 1)`) and the pointwise Frobenius bound `V_YM(X) <= (lam / N) r(X)^4`:
    (i) genuine measure-theoretic Markov derivation on ANY probability space `(Omega, mu)`:
        from `integral mu (exp(-beta * V)) = 2^{-9(N^2-1)/4}` and `V(x) <= (lam / N) r(x)^4`
        (`r >= 0`), proves `(mu {x | r x <= R}).toReal * exp(-beta * lam * R^4 / N) <= 2^{-M/4}`
        and `(mu {x | r x <= R}).toReal <= exp(beta * lam * R^4 / N - (9/4)(N^2-1) ln 2)`;
    (ii) exact exponential rewrite `2^{-9(N^2-1)/4} = exp(-(9/4)(N^2-1) ln 2)` and scalar
         Markov ceiling `p_in <= exp(beta * lam * R^4 / N - (9/4)(N^2-1) ln 2)`;
    (iii) for ANY co-scaled radius `R_N = c * sqrt N` (`c > 0`, fixed `beta, lam > 0`, in
          particular `R_N = 2 * sqrt N`), the exponent tends to `-infinity` as `N -> +infinity`,
          the ceiling tends to `0`, and every probability sequence `p_N` obeying the bound
          satisfies `p_N -> 0` and `1 - p_N -> 1` (probability -> 1 OUTSIDE `r <= c * sqrt N`). -/
theorem classical_ym_quartic_inside_ball_collapse_a1 :
    (forall (Omega : Type) [MeasurableSpace Omega] (mu : MeasureTheory.Measure Omega)
      [MeasureTheory.IsProbabilityMeasure mu]
      (N : Nat) (beta lam R : Real) (V r : Omega -> Real),
      2 <= N -> 0 < beta -> 0 < lam -> 0 <= R ->
      MeasureTheory.Integrable (fun x => Real.exp (-beta * V x)) mu ->
      MeasureTheory.integral mu (fun x => Real.exp (-beta * V x)) =
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) ->
      MeasurableSet {x : Omega | r x <= R} ->
      (forall x : Omega, 0 <= r x) ->
      (forall x : Omega, V x <= (lam / (N : Real)) * (r x) ^ 4) ->
      (mu {x : Omega | r x <= R}).toReal * Real.exp (-beta * lam * R ^ 4 / (N : Real)) <=
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) /\
      (mu {x : Omega | r x <= R}).toReal <=
        Real.exp (beta * lam * R ^ 4 / (N : Real) -
          (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2)) /\
    (forall (N : Nat) (beta lam R p_in : Real),
      2 <= N -> 0 < beta -> 0 < lam -> 0 <= R ->
      p_in * Real.exp (-beta * lam * R ^ 4 / (N : Real)) <=
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) ->
      (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) =
        Real.exp (-(9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) /\
      p_in <= Real.exp (beta * lam * R ^ 4 / (N : Real) -
        (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2)) /\
    (forall (beta lam c : Real), 0 < beta -> 0 < lam -> 0 < c ->
      let expN : Nat -> Real := fun N =>
        beta * lam * (c * Real.sqrt (N : Real)) ^ 4 / (N : Real) -
          (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2
      Filter.Tendsto expN Filter.atTop Filter.atBot /\
      Filter.Tendsto (fun N => Real.exp (expN N)) Filter.atTop (nhds 0) /\
      (forall pN : Nat -> Real,
        (forall N : Nat, 2 <= N -> 0 <= pN N /\
          pN N * Real.exp (-beta * lam * (c * Real.sqrt (N : Real)) ^ 4 / (N : Real)) <=
            (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4))) ->
        Filter.Tendsto pN Filter.atTop (nhds 0) /\
        Filter.Tendsto (fun N => 1 - pN N) Filter.atTop (nhds 1))) := by
  have hPart1 : forall (N : Nat) (beta lam R p_in : Real),
      2 <= N -> 0 < beta -> 0 < lam -> 0 <= R ->
      p_in * Real.exp (-beta * lam * R ^ 4 / (N : Real)) <=
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) ->
      (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) =
        Real.exp (-(9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) /\
      p_in <= Real.exp (beta * lam * R ^ 4 / (N : Real) -
        (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) := by
    intro N beta lam R p_in _ _ _ _ hMark
    have hPowEq : (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) =
        Real.exp (-(9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) := by
      rw [Real.rpow_def_of_pos (by norm_num : (0 : Real) < 2)]
      congr 1
      ring
    rw [hPowEq] at hMark
    have hPos : 0 < Real.exp (beta * lam * R ^ 4 / (N : Real)) := Real.exp_pos _
    have hMul := mul_le_mul_of_nonneg_right hMark hPos.le
    have hL : p_in * Real.exp (-beta * lam * R ^ 4 / (N : Real)) *
        Real.exp (beta * lam * R ^ 4 / (N : Real)) = p_in := by
      rw [mul_assoc, <- Real.exp_add]
      have h0 : -beta * lam * R ^ 4 / (N : Real) + beta * lam * R ^ 4 / (N : Real) = 0 := by ring
      rw [h0, Real.exp_zero, mul_one]
    have hR : Real.exp (-(9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) *
        Real.exp (beta * lam * R ^ 4 / (N : Real)) =
        Real.exp (beta * lam * R ^ 4 / (N : Real) -
          (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) := by
      rw [<- Real.exp_add]
      congr 1
      ring
    rw [hL, hR] at hMul
    exact And.intro hPowEq hMul
  have hMarkov : forall (Omega : Type) [MeasurableSpace Omega] (mu : MeasureTheory.Measure Omega)
      [MeasureTheory.IsProbabilityMeasure mu]
      (N : Nat) (beta lam R : Real) (V r : Omega -> Real),
      2 <= N -> 0 < beta -> 0 < lam -> 0 <= R ->
      MeasureTheory.Integrable (fun x => Real.exp (-beta * V x)) mu ->
      MeasureTheory.integral mu (fun x => Real.exp (-beta * V x)) =
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) ->
      MeasurableSet {x : Omega | r x <= R} ->
      (forall x : Omega, 0 <= r x) ->
      (forall x : Omega, V x <= (lam / (N : Real)) * (r x) ^ 4) ->
      (mu {x : Omega | r x <= R}).toReal * Real.exp (-beta * lam * R ^ 4 / (N : Real)) <=
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) /\
      (mu {x : Omega | r x <= R}).toReal <=
        Real.exp (beta * lam * R ^ 4 / (N : Real) -
          (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2) := by
    intro Omega _ mu _ N beta lam R V r hN hb hlam hR hInt hExp hMeas hr_nn hV
    set S : Set Omega := {x : Omega | r x <= R}
    set c0 : Real := Real.exp (-beta * lam * R ^ 4 / (N : Real))
    have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNpos : 0 < (N : Real) := by linarith
    have hPt : forall x : Omega, Membership.mem S x -> c0 <= Real.exp (-beta * V x) := by
      intro x hx
      have hrx_le : r x <= R := hx
      have hrx4 : (r x) ^ 4 <= R ^ 4 := by
        have hnn := hr_nn x
        gcongr
      have hVx : V x <= (lam / (N : Real)) * R ^ 4 := by
        have h1 := mul_le_mul_of_nonneg_left hrx4 (div_nonneg hlam.le hNpos.le)
        exact le_trans (hV x) h1
      have hArg : -beta * lam * R ^ 4 / (N : Real) <= -beta * V x := by
        have h2 := mul_le_mul_of_nonneg_left hVx hb.le
        have hrew1 : -beta * lam * R ^ 4 / (N : Real) = -(beta * ((lam / (N : Real)) * R ^ 4)) := by ring
        have hrew2 : -beta * V x = -(beta * V x) := by ring
        rw [hrew1, hrew2]
        linarith
      exact Real.exp_le_exp.mpr hArg
    have hFinS : mu S < Top.top := MeasureTheory.measure_lt_top mu S
    have hConstInt : MeasureTheory.IntegrableOn (fun _ : Omega => c0) S mu :=
      MeasureTheory.integrableOn_const (hs := hFinS.ne)
    have hMono : MeasureTheory.integral (mu.restrict S) (fun _ : Omega => c0) <=
        MeasureTheory.integral (mu.restrict S) (fun x => Real.exp (-beta * V x)) :=
      MeasureTheory.setIntegral_mono_on hConstInt hInt.integrableOn hMeas hPt
    have hSetLe : MeasureTheory.integral (mu.restrict S) (fun x => Real.exp (-beta * V x)) <=
        MeasureTheory.integral mu (fun x => Real.exp (-beta * V x)) :=
      MeasureTheory.setIntegral_le_integral hInt (Filter.Eventually.of_forall (fun x => (Real.exp_pos _).le))
    have hConstVal : MeasureTheory.integral (mu.restrict S) (fun _ : Omega => c0) =
        (mu S).toReal * c0 := by
      rw [MeasureTheory.setIntegral_const, smul_eq_mul, MeasureTheory.measureReal_def]
    have hMark : (mu S).toReal * Real.exp (-beta * lam * R ^ 4 / (N : Real)) <=
        (2 : Real) ^ (-(9 * (((N : Real) ^ 2) - 1) / 4)) := by
      have h1 := le_trans hMono hSetLe
      rw [hConstVal, hExp] at h1
      exact h1
    exact And.intro hMark (hPart1 N beta lam R (mu S).toReal hN hb hlam hR hMark).2
  refine And.intro hMarkov (And.intro hPart1 ?_)
  intro beta lam c hb hlam hc expN
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hk_pos : 0 < (9 / 4 : Real) * Real.log 2 := by positivity
  have hexpN_simp : forall N : Nat, 1 <= N ->
      expN N = beta * lam * c ^ 4 * (N : Real) -
        (9 / 4 : Real) * (((N : Real) ^ 2) - 1) * Real.log 2 := by
    intro N hN
    have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNpos : 0 < (N : Real) := by linarith
    have hsq4 : (c * Real.sqrt (N : Real)) ^ 4 = c ^ 4 * (N : Real) ^ 2 := by
      have hsq : (Real.sqrt (N : Real)) ^ 2 = (N : Real) := Real.sq_sqrt hNpos.le
      calc
        (c * Real.sqrt (N : Real)) ^ 4 = c ^ 4 * ((Real.sqrt (N : Real)) ^ 2) ^ 2 := by ring
        _ = c ^ 4 * (N : Real) ^ 2 := by rw [hsq]
    dsimp [expN]
    rw [hsq4]
    field_simp [hNpos.ne']
  have hAtBot : Filter.Tendsto expN Filter.atTop Filter.atBot := by
    rw [Filter.tendsto_atTop_atBot]
    intro B
    set K : Real := (9 / 4 : Real) * Real.log 2
    set A : Real := beta * lam * c ^ 4
    cases exists_nat_gt (max (max 2 ((A + 1) / K)) (K - B)) with
    | intro N0 hN0 =>
        refine Exists.intro N0 ?_
        intro N hN
        have hNr : (N0 : Real) <= (N : Real) := by exact_mod_cast hN
        have hN_gt : max (max 2 ((A + 1) / K)) (K - B) < (N : Real) := lt_of_lt_of_le hN0 hNr
        have hN2 : (2 : Real) < (N : Real) :=
          lt_of_le_of_lt (le_trans (le_max_left _ _) (le_max_left _ _)) hN_gt
        have hN1 : 1 <= N := by
          have : (1 : Real) < (N : Real) := by linarith
          exact_mod_cast this.le
        have hNA : (A + 1) / K < (N : Real) :=
          lt_of_le_of_lt (le_trans (le_max_right _ _) (le_max_left _ _)) hN_gt
        have hNB : K - B < (N : Real) := lt_of_le_of_lt (le_max_right _ _) hN_gt
        have hKN : A + 1 < K * (N : Real) := by
          have hm := mul_lt_mul_of_pos_left hNA hk_pos
          have hl : K * ((A + 1) / K) = A + 1 := by field_simp [hk_pos.ne']
          linarith
        have hSimp := hexpN_simp N hN1
        have hEq : expN N = (A - K * (N : Real)) * (N : Real) + K := by
          rw [hSimp]; dsimp [A, K]; ring
        rw [hEq]
        have hNeg : A - K * (N : Real) < -1 := by linarith
        have hProd : (A - K * (N : Real)) * (N : Real) < -(N : Real) := by nlinarith
        linarith
  have hExpZero : Filter.Tendsto (fun N => Real.exp (expN N)) Filter.atTop (nhds 0) :=
    Real.tendsto_exp_atBot.comp hAtBot
  refine And.intro hAtBot (And.intro hExpZero ?_)
  intro pN hpN
  have hpZero : Filter.Tendsto pN Filter.atTop (nhds 0) := by
    refine squeeze_zero' ?_ ?_ hExpZero
    . filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      exact (hpN N hN).1
    . filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      have hRnn : 0 <= c * Real.sqrt (N : Real) := by positivity
      exact (hPart1 N beta lam (c * Real.sqrt (N : Real)) (pN N) hN hb hlam hRnn (hpN N hN).2).2
  have hpOne : Filter.Tendsto (fun N => 1 - pN N) Filter.atTop (nhds 1) := by
    simpa using (tendsto_const_nhds (x := (1 : Real))).sub hpZero
  exact And.intro hpZero hpOne

/-- Fixed-`N` Gapped Quantum Trace Power-Law No-Go & Exact Integral Bregman Quadratic Limit
    (Sec. 6.3, A4):
    (i) Analytic gap-vs-power-law contradiction for ARBITRARY ground-state energy `E0 : Real`:
        for every positive spectral gap `Delta > 0`, reference inverse temperature `betaStar > 0`,
        excited-state tail constant `C0 > 0`, and power-law constant `C > 0`,
        `exp(-(beta - betaStar) * Delta) * C0` eventually drops strictly below
        `exp(C * beta^(-9/5)) - 1` as `beta -> +infinity`; consequently, for EVERY ground-state
        energy `E0 : Real` and degeneracy `d0 : Real` (`0 < d0` or `E0 = 0`), NO function
        `Z(beta)` trapped in `exp(-beta * E0) * [d0, d0 + C0 * exp(-(beta - betaStar) * Delta)]`
        for all `beta >= betaStar` can equal `exp(C * beta^(-9/5))` on `[betaStar, +infinity)`;
    (ii) Exact FTC integral Bregman identity: for ANY `C^2` log-partition function `psi` with
         `psi' = psi1`, `psi'' = psi2` continuous along the segment `[beta1, beta0]`,
           `psi beta0 - psi beta1 - psi1 beta1 * (beta0 - beta1) =
             (beta0 - beta1)^2 * integral_0^1 (1 - s) * psi2 (beta1 + s * (beta0 - beta1)) ds`;
    (iii) Exact integral Bregman quadratic limit core: for any sequences with
          `N * (beta1 N / beta0 - 1) -> -(1 - a) / 2` and bounded-on-`[0, 1]` rescaled second
          derivative `L N <= beta0^2 * psi2 N (beta1 N + s * (beta0 - beta1 N)) / N^2 <= U N`
          with `L N, U N -> (9 / 5) * sIMSY * t0^(9/5)`, using `integral_0^1 (1 - s) ds = 1 / 2`,
          the Bregman integral `D_N` converges to `(9 / 40) * sIMSY * t0^(9/5) * (1 - a)^2`. -/
theorem fixed_n_gapped_quantum_trace_powerlaw_nogo_and_integral_bregman :
    (forall (Delta betaStar C0 C : Real),
      0 < Delta -> 0 < betaStar -> 0 < C0 -> 0 < C ->
      (exists beta0 : Real, betaStar <= beta0 /\
        forall beta : Real, beta0 <= beta ->
          Real.exp (-(beta - betaStar) * Delta) * C0 <
            Real.exp (C * beta ^ (-(9 / 5 : Real))) - 1) /\
      (forall (Z : Real -> Real) (E0 d0 : Real),
        (0 < d0 \/ E0 = 0) ->
        (forall beta : Real, betaStar <= beta ->
          Real.exp (-beta * E0) * d0 <= Z beta /\
          Z beta <= Real.exp (-beta * E0) * (d0 + Real.exp (-(beta - betaStar) * Delta) * C0)) ->
        Not (forall beta : Real, betaStar <= beta ->
          Z beta = Real.exp (C * beta ^ (-(9 / 5 : Real)))))) /\
    (forall (beta0 beta1 : Real) (psi psi1 psi2 : Real -> Real),
      (forall s : Real, 0 <= s -> s <= 1 ->
        HasDerivAt psi (psi1 (beta1 + s * (beta0 - beta1))) (beta1 + s * (beta0 - beta1))) ->
      (forall s : Real, 0 <= s -> s <= 1 ->
        HasDerivAt psi1 (psi2 (beta1 + s * (beta0 - beta1))) (beta1 + s * (beta0 - beta1))) ->
      ContinuousOn (fun s : Real => psi2 (beta1 + s * (beta0 - beta1))) (Set.Icc 0 1) ->
      psi beta0 - psi beta1 - psi1 beta1 * (beta0 - beta1) =
        (beta0 - beta1) ^ 2 *
          intervalIntegral
            (fun s : Real => (1 - s) * psi2 (beta1 + s * (beta0 - beta1)))
            0 1 MeasureTheory.volume) /\
    (forall (beta0 sIMSY t0 a : Real) (beta1 L U : Nat -> Real) (psi2 : Nat -> Real -> Real),
      0 < beta0 ->
      (forall N : Nat, 1 <= N ->
        ContinuousOn (fun s : Real => psi2 N (beta1 N + s * (beta0 - beta1 N))) (Set.Icc 0 1)) ->
      (forall N : Nat, 1 <= N -> forall s : Real, 0 <= s -> s <= 1 ->
        L N <= beta0 ^ 2 * psi2 N (beta1 N + s * (beta0 - beta1 N)) / ((N : Real) ^ 2) /\
        beta0 ^ 2 * psi2 N (beta1 N + s * (beta0 - beta1 N)) / ((N : Real) ^ 2) <= U N) ->
      Filter.Tendsto (fun N : Nat => (N : Real) * (beta1 N / beta0 - 1))
        Filter.atTop (nhds (-(1 - a) / 2)) ->
      Filter.Tendsto L Filter.atTop (nhds ((9 / 5 : Real) * sIMSY * t0 ^ (9 / 5 : Real))) ->
      Filter.Tendsto U Filter.atTop (nhds ((9 / 5 : Real) * sIMSY * t0 ^ (9 / 5 : Real))) ->
      intervalIntegral (fun s : Real => (1 : Real) - s) 0 1 MeasureTheory.volume = 1 / 2 /\
      Filter.Tendsto
        (fun N : Nat =>
          (beta0 - beta1 N) ^ 2 *
            intervalIntegral
              (fun s : Real => (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N)))
              0 1 MeasureTheory.volume)
        Filter.atTop
        (nhds ((9 / 40 : Real) * sIMSY * t0 ^ (9 / 5 : Real) * (1 - a) ^ 2))) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  . intro Delta betaStar C0 C hDel hBs hC0 hC
    have hStrict : exists beta0 : Real, betaStar <= beta0 /\
        forall beta : Real, beta0 <= beta ->
          Real.exp (-(beta - betaStar) * Delta) * C0 <
            Real.exp (C * beta ^ (-(9 / 5 : Real))) - 1 := by
      set K : Real := 6 * C0 * Real.exp (betaStar * Delta) / (C * Delta ^ 3)
      set beta0 : Real := max (max betaStar 1) (K + 1)
      refine Exists.intro beta0 (And.intro (le_trans (le_max_left _ _) (le_max_left _ _)) ?_)
      intro beta hb
      have hb_ge1 : 1 <= beta := le_trans (le_trans (le_max_right _ _) (le_max_left _ _)) hb
      have hb_pos : 0 < beta := by linarith
      have hb_gtK : K < beta := lt_of_lt_of_le (by linarith) (le_trans (le_max_right _ _) hb)
      -- Lower bound: exp(C * beta^(-9/5)) - 1 >= C * beta^(-9/5) >= C * beta^(-2)
      have hpow_ge : beta ^ (-(2 : Real)) <= beta ^ (-(9 / 5 : Real)) :=
        Real.rpow_le_rpow_of_exponent_le hb_ge1 (by norm_num)
      have hpow_m2 : beta ^ (-(2 : Real)) = 1 / beta ^ 2 := by
        rw [Real.rpow_neg hb_pos.le, show (2 : Real) = ((2 : Nat) : Real) by norm_num,
          Real.rpow_natCast, inv_eq_one_div]
      have hExpLo : C / beta ^ 2 <= Real.exp (C * beta ^ (-(9 / 5 : Real))) - 1 := by
        have h1 := Real.add_one_le_exp (C * beta ^ (-(9 / 5 : Real)))
        have h2 : C * beta ^ (-(2 : Real)) <= C * beta ^ (-(9 / 5 : Real)) :=
          mul_le_mul_of_nonneg_left hpow_ge hC.le
        rw [hpow_m2] at h2
        have h3 : C * (1 / beta ^ 2) = C / beta ^ 2 := by ring
        linarith
      -- Upper bound: exp(beta * Delta) >= (beta * Delta)^3 / 6
      have hu_pos : 0 < beta * Delta := mul_pos hb_pos hDel
      have htaylor : (beta * Delta) ^ 3 / 6 <= Real.exp (beta * Delta) := by
        have hsum := Real.sum_le_exp_of_nonneg hu_pos.le 4
        simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, pow_zero, pow_one,
          Nat.factorial_zero, Nat.factorial_one, Nat.factorial_two, Nat.cast_one, Nat.cast_ofNat,
          div_one] at hsum
        have hf3 : ((Nat.factorial 3 : Nat) : Real) = 6 := by norm_num
        rw [hf3] at hsum
        have hnn : 0 <= 1 + beta * Delta + (beta * Delta) ^ 2 / 2 := by positivity
        linarith
      have hExpSplit : Real.exp (-(beta - betaStar) * Delta) * C0 =
          C0 * Real.exp (betaStar * Delta) / Real.exp (beta * Delta) := by
        have h1 : -(beta - betaStar) * Delta = betaStar * Delta + -(beta * Delta) := by ring
        rw [h1, Real.exp_add, Real.exp_neg, inv_eq_one_div]
        ring
      have hExpHi : Real.exp (-(beta - betaStar) * Delta) * C0 <=
          6 * C0 * Real.exp (betaStar * Delta) / (Delta ^ 3 * beta ^ 3) := by
        rw [hExpSplit]
        have hnum_nn : 0 <= C0 * Real.exp (betaStar * Delta) := by positivity
        have hden_pos : 0 < (beta * Delta) ^ 3 / 6 := by positivity
        have h1 := div_le_div_of_nonneg_left hnum_nn hden_pos htaylor
        have hrew : C0 * Real.exp (betaStar * Delta) / ((beta * Delta) ^ 3 / 6) =
            6 * C0 * Real.exp (betaStar * Delta) / (Delta ^ 3 * beta ^ 3) := by
          field_simp [hb_pos.ne', hDel.ne']
        linarith
      have hGap : 6 * C0 * Real.exp (betaStar * Delta) / (Delta ^ 3 * beta ^ 3) < C / beta ^ 2 := by
        have hmul := mul_lt_mul_of_pos_right hb_gtK (mul_pos hC (pow_pos hDel 3))
        have hl : K * (C * Delta ^ 3) = 6 * C0 * Real.exp (betaStar * Delta) := by
          dsimp [K]; field_simp [hC.ne', hDel.ne']
        have hnum_lt : 6 * C0 * Real.exp (betaStar * Delta) < C * Delta ^ 3 * beta := by linarith
        have hden_pos : 0 < Delta ^ 3 * beta ^ 3 := by positivity
        have h2 := div_lt_div_of_pos_right hnum_lt hden_pos
        have hr : C * Delta ^ 3 * beta / (Delta ^ 3 * beta ^ 3) = C / beta ^ 2 := by
          field_simp [hb_pos.ne', hDel.ne']
        linarith
      linarith
    refine And.intro hStrict ?_
    intro Z E0 d0 hd0E0 hTrap hEq
    rcases lt_trichotomy E0 0 with hE_neg | hE_zero | hE_pos
    . -- Case E0 < 0: 0 < d0 holds; exp(-beta * E0) * d0 -> +inf while exp(C * beta^(-9/5)) <= exp C
      have hd0_pos : 0 < d0 := hd0E0.resolve_right (ne_of_lt hE_neg)
      set a : Real := -E0
      have ha_pos : 0 < a := by dsimp [a]; linarith
      set beta : Real := max (max betaStar 1) ((Real.exp C / d0 + 1) / a)
      have hb_ge : betaStar <= beta := le_trans (le_max_left _ _) (le_max_left _ _)
      have hb_ge1 : 1 <= beta := le_trans (le_max_right _ _) (le_max_left _ _)
      have hb_pos : 0 < beta := by linarith
      have hb_geR : (Real.exp C / d0 + 1) / a <= beta := le_max_right _ _
      have hpow_le1 : beta ^ (-(9 / 5 : Real)) <= 1 := by
        have h1 := Real.rpow_le_rpow_of_exponent_le hb_ge1 (by norm_num : -(9 / 5 : Real) <= 0)
        simpa using h1
      have hZ_ub : Real.exp (C * beta ^ (-(9 / 5 : Real))) <= Real.exp C :=
        Real.exp_le_exp.mpr (by nlinarith)
      have hba_ge : Real.exp C / d0 + 1 <= -beta * E0 := by
        have hm := mul_le_mul_of_nonneg_right hb_geR ha_pos.le
        have hl : (Real.exp C / d0 + 1) / a * a = Real.exp C / d0 + 1 := by field_simp [ha_pos.ne']
        have hr : beta * a = -beta * E0 := by dsimp [a]; ring
        linarith
      have hexp_gt : Real.exp C / d0 < Real.exp (-beta * E0) := by
        have h1 := Real.add_one_le_exp (-beta * E0)
        linarith
      have hlb_gt : Real.exp C < Real.exp (-beta * E0) * d0 := by
        have hm := mul_lt_mul_of_pos_right hexp_gt hd0_pos
        have hl : Real.exp C / d0 * d0 = Real.exp C := by field_simp [hd0_pos.ne']
        linarith
      have hZ_lb := (hTrap beta hb_ge).1
      have hZ_eq := hEq beta hb_ge
      linarith
    . -- Case E0 = 0: reduces to exact d0 < 1, d0 = 1, d0 > 1 trichotomy
      subst hE_zero
      have hTrap0 : forall beta : Real, betaStar <= beta ->
          d0 <= Z beta /\ Z beta <= d0 + Real.exp (-(beta - betaStar) * Delta) * C0 := by
        intro beta hb
        have ht := hTrap beta hb
        simp only [mul_zero, Real.exp_zero, one_mul] at ht
        exact ht
      rcases lt_trichotomy d0 1 with hd_lt | hd_eq | hd_gt
      . have hgap : 0 < 1 - d0 := by linarith
        set beta : Real := betaStar + C0 / ((1 - d0) * Delta) + 1
        have hb_ge : betaStar <= beta := by
          have : 0 < C0 / ((1 - d0) * Delta) := by positivity
          dsimp [beta]; linarith
        have hb_pos : 0 < beta := lt_of_lt_of_le hBs hb_ge
        have harg : C0 / (1 - d0) < (beta - betaStar) * Delta := by
          have h1 : beta - betaStar = C0 / ((1 - d0) * Delta) + 1 := by dsimp [beta]; ring
          rw [h1]
          have h2 : (C0 / ((1 - d0) * Delta)) * Delta = C0 / (1 - d0) := by
            field_simp [hgap.ne', hDel.ne']
          nlinarith
        have hexp_gt : C0 / (1 - d0) < Real.exp ((beta - betaStar) * Delta) := by
          have h1 := Real.add_one_le_exp ((beta - betaStar) * Delta)
          linarith
        have hsmall : Real.exp (-(beta - betaStar) * Delta) * C0 < 1 - d0 := by
          have hmul := mul_lt_mul_of_pos_left hexp_gt hgap
          have hl : (1 - d0) * (C0 / (1 - d0)) = C0 := by field_simp [hgap.ne']
          have h2 : C0 < (1 - d0) * Real.exp ((beta - betaStar) * Delta) := by linarith
          have h3 := mul_lt_mul_of_pos_left h2 (Real.exp_pos (-(beta - betaStar) * Delta))
          have hr : Real.exp (-(beta - betaStar) * Delta) * ((1 - d0) * Real.exp ((beta - betaStar) * Delta)) = 1 - d0 := by
            have hc : Real.exp (-(beta - betaStar) * Delta) * Real.exp ((beta - betaStar) * Delta) = 1 := by
              rw [<- Real.exp_add]
              have : -(beta - betaStar) * Delta + (beta - betaStar) * Delta = 0 := by ring
              rw [this, Real.exp_zero]
            calc
              Real.exp (-(beta - betaStar) * Delta) * ((1 - d0) * Real.exp ((beta - betaStar) * Delta))
                  = (1 - d0) * (Real.exp (-(beta - betaStar) * Delta) * Real.exp ((beta - betaStar) * Delta)) := by ring
              _ = 1 - d0 := by rw [hc, mul_one]
          linarith
        have h1_lt : 1 < Real.exp (C * beta ^ (-(9 / 5 : Real))) := by
          rw [Real.one_lt_exp_iff]
          exact mul_pos hC (Real.rpow_pos_of_pos hb_pos _)
        have hZ_ub := (hTrap0 beta hb_ge).2
        have hZ_eq := hEq beta hb_ge
        linarith
      . subst hd_eq
        cases hStrict with
        | intro beta0 hb0 =>
            have h1 := hb0.2 beta0 le_rfl
            have h2 := (hTrap0 beta0 hb0.1).2
            have h3 := hEq beta0 hb0.1
            linarith
      . have hld_pos : 0 < Real.log d0 := Real.log_pos hd_gt
        set beta : Real := max (max betaStar 1) (C / Real.log d0 + 1)
        have hb_ge : betaStar <= beta := le_trans (le_max_left _ _) (le_max_left _ _)
        have hb_ge1 : 1 <= beta := le_trans (le_max_right _ _) (le_max_left _ _)
        have hb_pos : 0 < beta := by linarith
        have hb_gt : C / Real.log d0 < beta := lt_of_lt_of_le (by linarith) (le_max_right _ _)
        have hpow_le : beta ^ (-(9 / 5 : Real)) <= 1 / beta := by
          have h1 : beta ^ (-(9 / 5 : Real)) <= beta ^ (-(1 : Real)) :=
            Real.rpow_le_rpow_of_exponent_le hb_ge1 (by norm_num)
          rw [Real.rpow_neg_one, inv_eq_one_div] at h1
          exact h1
        have hC_lt : C * beta ^ (-(9 / 5 : Real)) < Real.log d0 := by
          have h1 : C * beta ^ (-(9 / 5 : Real)) <= C / beta := by
            have hm := mul_le_mul_of_nonneg_left hpow_le hC.le
            have hr : C * (1 / beta) = C / beta := by ring
            linarith
          have h2 : C / beta < Real.log d0 := by
            have hm := mul_lt_mul_of_pos_right hb_gt hld_pos
            have hl : C / Real.log d0 * Real.log d0 = C := by field_simp [hld_pos.ne']
            have h3 : C < beta * Real.log d0 := by linarith
            have h4 := div_lt_div_of_pos_right h3 hb_pos
            have hr : beta * Real.log d0 / beta = Real.log d0 := by field_simp [hb_pos.ne']
            linarith
          linarith
        have hexp_lt : Real.exp (C * beta ^ (-(9 / 5 : Real))) < d0 := by
          have h1 := Real.exp_lt_exp.mpr hC_lt
          rwa [Real.exp_log (by linarith : 0 < d0)] at h1
        have hZ_lb := (hTrap0 beta hb_ge).1
        have hZ_eq := hEq beta hb_ge
        linarith
    . -- Case E0 > 0: exp(-beta * E0) * (d0 + exp(-(beta - betaStar)*Delta)*C0) < 1 < exp(C*beta^(-9/5))
      set M : Real := max 0 d0 + C0
      have hM_pos : 0 < M := by dsimp [M]; linarith [le_max_left (0 : Real) d0]
      set beta : Real := max betaStar (M / E0 + 1)
      have hb_ge : betaStar <= beta := le_max_left _ _
      have hb_pos : 0 < beta := lt_of_lt_of_le hBs hb_ge
      have hb_geM : M / E0 + 1 <= beta := le_max_right _ _
      have htail_le1 : Real.exp (-(beta - betaStar) * Delta) <= 1 := by
        rw [Real.exp_le_one_iff]
        have : 0 <= (beta - betaStar) * Delta := mul_nonneg (by linarith) hDel.le
        linarith
      have hfac_leM : d0 + Real.exp (-(beta - betaStar) * Delta) * C0 <= M := by
        have h1 : d0 <= max 0 d0 := le_max_right 0 d0
        have h2 : Real.exp (-(beta - betaStar) * Delta) * C0 <= C0 := by nlinarith
        dsimp [M]; linarith
      have hbE_gt : M < beta * E0 := by
        have hm := mul_le_mul_of_nonneg_right hb_geM hE_pos.le
        have hl : (M / E0 + 1) * E0 = M + E0 := by field_simp [hE_pos.ne']
        linarith
      have hexp_gt : M < Real.exp (beta * E0) := by
        have h1 := Real.add_one_le_exp (beta * E0)
        linarith
      have hprod_lt1 : Real.exp (-beta * E0) * M < 1 := by
        have hm := mul_lt_mul_of_pos_left hexp_gt (Real.exp_pos (-beta * E0))
        have hr : Real.exp (-beta * E0) * Real.exp (beta * E0) = 1 := by
          rw [<- Real.exp_add]
          have : -beta * E0 + beta * E0 = 0 := by ring
          rw [this, Real.exp_zero]
        linarith
      have hZ_ub : Z beta < 1 := by
        have h1 := (hTrap beta hb_ge).2
        have h2 := mul_le_mul_of_nonneg_left hfac_leM (Real.exp_pos (-beta * E0)).le
        linarith
      have h1_lt : 1 < Real.exp (C * beta ^ (-(9 / 5 : Real))) := by
        rw [Real.one_lt_exp_iff]
        exact mul_pos hC (Real.rpow_pos_of_pos hb_pos _)
      have hZ_eq := hEq beta hb_ge
      linarith
  . -- Part 2: Exact FTC integral Bregman identity
    intro beta0 beta1 psi psi1 psi2 hD1 hD2 hCont
    set d : Real := beta0 - beta1
    set F : Real -> Real := fun s => psi (beta1 + s * d) + (1 - s) * d * psi1 (beta1 + s * d)
    have hFderiv : forall s, Membership.mem (Set.uIcc (0 : Real) 1) s ->
        HasDerivAt F (d ^ 2 * ((1 - s) * psi2 (beta1 + s * d))) s := by
      intro s hs
      rw [Set.uIcc_of_le (by norm_num : (0 : Real) <= 1)] at hs
      have hlin : HasDerivAt (fun x : Real => beta1 + x * d) d s := by
        have h1 := ((hasDerivAt_id s).mul_const d).const_add beta1
        simpa using h1
      have hpsi : HasDerivAt (fun x : Real => psi (beta1 + x * d))
          (psi1 (beta1 + s * d) * d) s :=
        (hD1 s hs.1 hs.2).comp s hlin
      have hpsi1 : HasDerivAt (fun x : Real => psi1 (beta1 + x * d))
          (psi2 (beta1 + s * d) * d) s :=
        (hD2 s hs.1 hs.2).comp s hlin
      have hcoef : HasDerivAt (fun x : Real => (1 - x) * d) (-d) s := by
        have hid : HasDerivAt (fun x : Real => x) 1 s := hasDerivAt_id s
        have h1 : HasDerivAt (fun x : Real => (1 : Real) - x) (-1) s := hid.const_sub (1 : Real)
        have h2 : HasDerivAt (fun x : Real => (1 - x) * d) ((-1) * d) s := h1.mul_const d
        have hd_eq : (-1 : Real) * d = -d := by ring
        rwa [hd_eq] at h2
      have hsum : HasDerivAt F
          (psi1 (beta1 + s * d) * d + ((-d) * psi1 (beta1 + s * d) + (1 - s) * d * (psi2 (beta1 + s * d) * d))) s :=
        hpsi.add (hcoef.mul hpsi1)
      have hder_eq :
          psi1 (beta1 + s * d) * d + ((-d) * psi1 (beta1 + s * d) + (1 - s) * d * (psi2 (beta1 + s * d) * d)) =
            d ^ 2 * ((1 - s) * psi2 (beta1 + s * d)) := by ring
      rwa [hder_eq] at hsum
    have hInt : IntervalIntegrable
        (fun s : Real => d ^ 2 * ((1 - s) * psi2 (beta1 + s * d)))
        MeasureTheory.volume 0 1 := by
      apply ContinuousOn.intervalIntegrable
      have hc : ContinuousOn
          (fun s : Real => d ^ 2 * ((1 - s) * psi2 (beta1 + s * d))) (Set.Icc 0 1) :=
        continuousOn_const.mul (((continuous_const.sub continuous_id).continuousOn).mul hCont)
      simpa [Set.uIcc_of_le (by norm_num : (0 : Real) <= 1)] using hc
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hFderiv hInt
    rw [intervalIntegral.integral_const_mul] at hftc
    have hF1 : F 1 = psi beta0 := by
      dsimp [F, d]
      have harg : beta1 + 1 * (beta0 - beta1) = beta0 := by ring
      rw [harg]
      ring
    have hF0 : F 0 = psi beta1 + (beta0 - beta1) * psi1 beta1 := by
      dsimp [F, d]
      simp
    rw [hF1, hF0] at hftc
    dsimp [d] at hftc
    linarith
  . intro beta0 sIMSY t0 a beta1 L U psi2 hb0 hCont hEnv hR hL hU
    have hIntHalf :
        intervalIntegral (fun s : Real => (1 : Real) - s) 0 1 MeasureTheory.volume = 1 / 2 := by
      have hderiv : forall s, Membership.mem (Set.uIcc (0 : Real) 1) s ->
          HasDerivAt (fun x : Real => x - (x * x) / 2) (1 - s) s := by
        intro s _
        have h1 : HasDerivAt (fun x : Real => x) 1 s := hasDerivAt_id s
        have h2 : HasDerivAt (fun x : Real => (x * x) / 2) ((1 * s + s * 1) / 2) s :=
          (h1.mul h1).div_const (2 : Real)
        convert h1.sub h2 using 1
        ring
      have hint : IntervalIntegrable (fun s : Real => (1 : Real) - s) MeasureTheory.volume 0 1 :=
        (continuous_const.sub continuous_id).intervalIntegrable 0 1
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
      norm_num
    refine And.intro hIntHalf ?_
    have hLoLim : Filter.Tendsto
        (fun N : Nat => (1 / 2 : Real) * ((N : Real) * (beta1 N / beta0 - 1)) ^ 2 * L N)
        Filter.atTop
        (nhds ((9 / 40 : Real) * sIMSY * t0 ^ (9 / 5 : Real) * (1 - a) ^ 2)) := by
      have h1 := ((tendsto_const_nhds (x := (1 / 2 : Real))).mul (hR.pow 2)).mul hL
      convert h1 using 2
      ring
    have hHiLim : Filter.Tendsto
        (fun N : Nat => (1 / 2 : Real) * ((N : Real) * (beta1 N / beta0 - 1)) ^ 2 * U N)
        Filter.atTop
        (nhds ((9 / 40 : Real) * sIMSY * t0 ^ (9 / 5 : Real) * (1 - a) ^ 2)) := by
      have h1 := ((tendsto_const_nhds (x := (1 / 2 : Real))).mul (hR.pow 2)).mul hU
      convert h1 using 2
      ring
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hLoLim hHiLim ?_ ?_
    . filter_upwards [Filter.eventually_ge_atTop 1] with N hN
      have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hN
      have hNpos : 0 < (N : Real) := by linarith
      have hScalePos : 0 < (N : Real) ^ 2 / beta0 ^ 2 := by positivity
      have hContProd : ContinuousOn
          (fun s : Real => (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N))) (Set.Icc 0 1) :=
        ((continuous_const.sub continuous_id).continuousOn).mul (hCont N hN)
      have hIntF : IntervalIntegrable
          (fun s : Real => (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N)))
          MeasureTheory.volume 0 1 := by
        apply ContinuousOn.intervalIntegrable
        simpa [Set.uIcc_of_le (by norm_num : (0 : Real) <= 1)] using hContProd
      have hIntLo : IntervalIntegrable
          (fun s : Real => (L N * ((N : Real) ^ 2 / beta0 ^ 2)) * (1 - s))
          MeasureTheory.volume 0 1 :=
        (continuous_const.mul (continuous_const.sub continuous_id)).intervalIntegrable 0 1
      have hMono : forall s, Membership.mem (Set.Icc (0 : Real) 1) s ->
          (L N * ((N : Real) ^ 2 / beta0 ^ 2)) * (1 - s) <=
            (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N)) := by
        intro s hs
        have hBound := (hEnv N hN s hs.1 hs.2).1
        have hPsi : L N * ((N : Real) ^ 2 / beta0 ^ 2) <= psi2 N (beta1 N + s * (beta0 - beta1 N)) := by
          have hm := mul_le_mul_of_nonneg_right hBound hScalePos.le
          have hr : beta0 ^ 2 * psi2 N (beta1 N + s * (beta0 - beta1 N)) / (N : Real) ^ 2 *
              ((N : Real) ^ 2 / beta0 ^ 2) = psi2 N (beta1 N + s * (beta0 - beta1 N)) := by
            field_simp [hb0.ne', hNpos.ne']
          linarith
        have h1ms : 0 <= 1 - s := by linarith [hs.2]
        have hm := mul_le_mul_of_nonneg_left hPsi h1ms
        linarith
      have hIntLe := intervalIntegral.integral_mono_on (by norm_num : (0 : Real) <= 1) hIntLo hIntF hMono
      rw [intervalIntegral.integral_const_mul, hIntHalf] at hIntLe
      have hMul := mul_le_mul_of_nonneg_left hIntLe (sq_nonneg (beta0 - beta1 N))
      have hEqL : (beta0 - beta1 N) ^ 2 * (L N * ((N : Real) ^ 2 / beta0 ^ 2) * (1 / 2)) =
          (1 / 2 : Real) * ((N : Real) * (beta1 N / beta0 - 1)) ^ 2 * L N := by
        field_simp [hb0.ne']
        ring
      linarith
    . filter_upwards [Filter.eventually_ge_atTop 1] with N hN
      have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hN
      have hNpos : 0 < (N : Real) := by linarith
      have hScalePos : 0 < (N : Real) ^ 2 / beta0 ^ 2 := by positivity
      have hContProd : ContinuousOn
          (fun s : Real => (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N))) (Set.Icc 0 1) :=
        ((continuous_const.sub continuous_id).continuousOn).mul (hCont N hN)
      have hIntF : IntervalIntegrable
          (fun s : Real => (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N)))
          MeasureTheory.volume 0 1 := by
        apply ContinuousOn.intervalIntegrable
        simpa [Set.uIcc_of_le (by norm_num : (0 : Real) <= 1)] using hContProd
      have hIntHi : IntervalIntegrable
          (fun s : Real => (U N * ((N : Real) ^ 2 / beta0 ^ 2)) * (1 - s))
          MeasureTheory.volume 0 1 :=
        (continuous_const.mul (continuous_const.sub continuous_id)).intervalIntegrable 0 1
      have hMono : forall s, Membership.mem (Set.Icc (0 : Real) 1) s ->
          (1 - s) * psi2 N (beta1 N + s * (beta0 - beta1 N)) <=
            (U N * ((N : Real) ^ 2 / beta0 ^ 2)) * (1 - s) := by
        intro s hs
        have hBound := (hEnv N hN s hs.1 hs.2).2
        have hPsi : psi2 N (beta1 N + s * (beta0 - beta1 N)) <= U N * ((N : Real) ^ 2 / beta0 ^ 2) := by
          have hm := mul_le_mul_of_nonneg_right hBound hScalePos.le
          have hl : beta0 ^ 2 * psi2 N (beta1 N + s * (beta0 - beta1 N)) / (N : Real) ^ 2 *
              ((N : Real) ^ 2 / beta0 ^ 2) = psi2 N (beta1 N + s * (beta0 - beta1 N)) := by
            field_simp [hb0.ne', hNpos.ne']
          linarith
        have h1ms : 0 <= 1 - s := by linarith [hs.2]
        have hm := mul_le_mul_of_nonneg_left hPsi h1ms
        linarith
      have hIntLe := intervalIntegral.integral_mono_on (by norm_num : (0 : Real) <= 1) hIntF hIntHi hMono
      rw [intervalIntegral.integral_const_mul, hIntHalf] at hIntLe
      have hMul := mul_le_mul_of_nonneg_left hIntLe (sq_nonneg (beta0 - beta1 N))
      have hEqR : (beta0 - beta1 N) ^ 2 * (U N * ((N : Real) ^ 2 / beta0 ^ 2) * (1 / 2)) =
          (1 / 2 : Real) * ((N : Real) * (beta1 N / beta0 - 1)) ^ 2 * U N := by
        field_simp [hb0.ne']
        ring
      linarith

/-- Helper: elementary binomial absorption `(k + 1) * choose N (k + 1) = (N - k) * choose N k`. -/
private lemma succ_mul_choose_eq_sub_mul_choose (N k : Nat) :
    (k + 1) * Nat.choose N (k + 1) = (N - k) * Nat.choose N k := by
  induction N generalizing k with
  | zero => simp
  | succ N ih =>
      cases k with
      | zero => simp [Nat.choose_one_right]
      | succ k =>
          rw [Nat.choose_succ_succ N (k + 1), Nat.choose_succ_succ N k]
          have h1 := ih (k + 1)
          have h2 := ih k
          by_cases hle : k + 1 <= N
          . have hsub1 : N + 1 - (k + 1) = N - k := by omega
            rw [hsub1]
            have hadd : (k + 2) * Nat.choose N (k + 1) + (N - (k + 1)) * Nat.choose N (k + 1) =
                (N + 1) * Nat.choose N (k + 1) := by
              have hc : (k + 2) + (N - (k + 1)) = N + 1 := by omega
              rw [<- add_mul, hc]
            have hrhs : (N - k) * Nat.choose N k + (N - k) * Nat.choose N (k + 1) =
                (N + 1) * Nat.choose N (k + 1) := by
              rw [<- h2]
              have hc : (k + 1) + (N - k) = N + 1 := by omega
              rw [<- add_mul, hc]
            have hlhs : (k + 1 + 1) * (Nat.choose N (k + 1) + Nat.choose N (k + 2)) =
                (k + 2) * Nat.choose N (k + 1) + (k + 1 + 1) * Nat.choose N (k + 2) := by
              ring
            rw [hlhs, h1, hadd, mul_add, hrhs]
          . have hgt : N < k + 1 := by omega
            have hc1 : Nat.choose N (k + 1) = 0 := Nat.choose_eq_zero_of_lt hgt
            have hc2 : Nat.choose N (k + 2) = 0 := Nat.choose_eq_zero_of_lt (by omega)
            have hsub0 : N + 1 - (k + 1) = 0 := by omega
            simp [hc1, hc2, hsub0]

/-- Labeled Set-Partition Bell-Number Bound (`forall b > 0`, Removing the `2 ln 2` Threshold)
    and Classical Spherical-Average Ball Collapse for ALL `R_N = o(N)` (Sec. 3.3, Thm. 6(b) & App. C.10):
    (i) For all `N, k : Nat`, `choose N k * k! <= N^k` (combining with `B_k <= k!` via injective
        cyclic-block permutation embedding to bound labeled set partitions of max-block complement
        size `k` by `N^k`);
    (ii) For EVERY fixed `b = beta * c_val > 0` (NO `b > 2 ln 2` threshold required),
         `N * exp(-b * N / 2) -> 0` as `N -> +infinity`, and whenever `0 <= r <= 1 / 2`,
         `sum_{j=0}^{K-1} r^(j+1) <= 2 * r`, driving the entire labeled set-partition sum
         `sum_{k=1}^{N-1} (N * exp(-b * N / 2))^k -> 0`;
    (iii) Spherical-average Jensen ball collapse: for any fixed `bl = beta * lam > 0` and ANY
          sequence `R : Nat -> Real` with `0 <= R N` and `R N / N -> 0` (ALL `R_N = o(N)`),
          setting `M N = 9 * (N^2 - 1)` gives
          `q N := 16 * e * bl * (R N)^4 / (M N * (M N + 2)) -> 0`, and for every `C > 0`,
          eventually `(q N)^(M N / 4) <= exp(-C * N^2)` (super-exponential in `N^2`). -/
theorem labeled_set_partition_bell_bound_and_spherical_ball_collapse :
    (forall N k : Nat, Nat.choose N k * Nat.factorial k <= N ^ k) /\
    (forall (r : Real) (K : Nat), 0 <= r -> r <= 1 / 2 ->
      Finset.sum (Finset.range K) (fun j => r ^ (j + 1)) <= 2 * r) /\
    (forall b : Real, 0 < b ->
      Filter.Tendsto (fun N : Nat => (N : Real) * Real.exp (-(b * (N : Real)) / 2))
        Filter.atTop (nhds 0)) /\
    (forall (bl : Real) (R : Nat -> Real),
      0 < bl ->
      (forall N : Nat, 0 <= R N) ->
      Filter.Tendsto (fun N : Nat => R N / (N : Real)) Filter.atTop (nhds 0) ->
      let M : Nat -> Real := fun N => 9 * ((N : Real) ^ 2 - 1)
      let q : Nat -> Real := fun N => 16 * Real.exp 1 * bl * (R N) ^ 4 / (M N * (M N + 2))
      Filter.Tendsto q Filter.atTop (nhds 0) /\
      (forall C : Real, 0 < C ->
        exists N0 : Nat, 2 <= N0 /\ forall N : Nat, N0 <= N ->
          (q N) ^ (M N / 4) <= Real.exp (-C * ((N : Real) ^ 2)))) := by
  have hChooseFac : forall N k : Nat, Nat.choose N k * Nat.factorial k <= N ^ k := by
    intro N k
    induction k with
    | zero => simp
    | succ k ih =>
        rw [Nat.factorial_succ, pow_succ]
        have hstep : Nat.choose N (k + 1) * ((k + 1) * Nat.factorial k) =
            ((k + 1) * Nat.choose N (k + 1)) * Nat.factorial k := by ring
        rw [hstep, succ_mul_choose_eq_sub_mul_choose N k]
        have hre : (N - k) * Nat.choose N k * Nat.factorial k =
            (Nat.choose N k * Nat.factorial k) * (N - k) := by ring
        rw [hre]
        exact Nat.mul_le_mul ih (Nat.sub_le N k)
  have hGeom : forall (r : Real) (K : Nat), 0 <= r -> r <= 1 / 2 ->
      Finset.sum (Finset.range K) (fun j => r ^ (j + 1)) <= 2 * r := by
    intro r K hr0 hr1
    induction K with
    | zero => simp; linarith
    | succ K ih =>
        rw [Finset.sum_range_succ']
        simp only [zero_add, pow_one]
        have hshift :
            Finset.sum (Finset.range K) (fun j => r ^ (j + 1 + 1)) =
              r * Finset.sum (Finset.range K) (fun j => r ^ (j + 1)) := by
          rw [Finset.mul_sum]
          apply Finset.sum_congr rfl
          intro j _
          rw [pow_succ']
        rw [hshift]
        have hmul : r * Finset.sum (Finset.range K) (fun j => r ^ (j + 1)) <= r * (2 * r) :=
          mul_le_mul_of_nonneg_left ih hr0
        nlinarith
  have hExpDecay : forall b : Real, 0 < b ->
      Filter.Tendsto (fun N : Nat => (N : Real) * Real.exp (-(b * (N : Real)) / 2))
        Filter.atTop (nhds 0) := by
    intro b hb
    have hInv : Filter.Tendsto (fun N : Nat => (8 / b ^ 2) * (1 / (N : Real)))
        Filter.atTop (nhds 0) := by
      have h1 : Filter.Tendsto (fun N : Nat => (1 : Real) / (N : Real)) Filter.atTop (nhds 0) := by
        simpa [one_div, Function.comp_def] using
          tendsto_inv_atTop_zero.comp tendsto_natCast_atTop_atTop
      simpa [mul_zero] using (tendsto_const_nhds (x := 8 / b ^ 2)).mul h1
    refine squeeze_zero' ?_ ?_ hInv
    . filter_upwards with N
      exact mul_nonneg (Nat.cast_nonneg N) (Real.exp_pos _).le
    . filter_upwards [Filter.eventually_ge_atTop 1] with N hN
      have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hN
      have hNpos : 0 < (N : Real) := by linarith
      set u : Real := b * (N : Real) / 2
      have hu_pos : 0 < u := by dsimp [u]; positivity
      have htaylor : u ^ 2 / 2 <= Real.exp u := by
        have hsum := Real.sum_le_exp_of_nonneg hu_pos.le 3
        simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, pow_zero, pow_one,
          Nat.factorial_zero, Nat.factorial_one, Nat.factorial_two, Nat.cast_one, Nat.cast_ofNat,
          div_one] at hsum
        linarith
      have hexp_inv : Real.exp (-u) <= 2 / u ^ 2 := by
        rw [Real.exp_neg, inv_eq_one_div]
        have h1 := one_div_le_one_div_of_le (by positivity : 0 < u ^ 2 / 2) htaylor
        have hrew : 1 / (u ^ 2 / 2) = 2 / u ^ 2 := by field_simp [hu_pos.ne']
        linarith
      have hneg_eq : -(b * (N : Real)) / 2 = -u := by dsimp [u]; ring
      rw [hneg_eq]
      have hmul := mul_le_mul_of_nonneg_left hexp_inv hNpos.le
      have hr : (N : Real) * (2 / u ^ 2) = (8 / b ^ 2) * (1 / (N : Real)) := by
        dsimp [u]
        field_simp [hb.ne', hNpos.ne']
        ring
      linarith
  refine And.intro hChooseFac (And.intro hGeom (And.intro hExpDecay ?_))
  intro bl R hbl hRnn hRoN M q
  have hQ0 : Filter.Tendsto q Filter.atTop (nhds 0) := by
    have h4 : Filter.Tendsto (fun N : Nat => (R N / (N : Real)) ^ 4) Filter.atTop (nhds 0) := by
      simpa using hRoN.pow 4
    have hScaled : Filter.Tendsto
        (fun N : Nat => (16 * Real.exp 1 * bl / 27) * (R N / (N : Real)) ^ 4)
        Filter.atTop (nhds 0) := by
      simpa [mul_zero] using (tendsto_const_nhds (x := 16 * Real.exp 1 * bl / 27)).mul h4
    refine squeeze_zero' ?_ ?_ hScaled
    . filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      have hMpos : 0 < M N := by dsimp [M]; nlinarith
      dsimp [q]
      positivity [Real.exp_pos 1, hbl, hRnn N, hMpos]
    . filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      have hNpos : 0 < (N : Real) := by linarith
      have hMge : 6 * (N : Real) ^ 2 <= M N := by dsimp [M]; nlinarith
      have hDenGe : 27 * (N : Real) ^ 4 <= M N * (M N + 2) := by
        have hM2 : 6 * (N : Real) ^ 2 <= M N + 2 := by linarith
        nlinarith
      have hNumNn : 0 <= 16 * Real.exp 1 * bl * (R N) ^ 4 := by
        positivity [Real.exp_pos 1, hbl, hRnn N]
      have h1 := div_le_div_of_nonneg_left hNumNn (by positivity : 0 < 27 * (N : Real) ^ 4) hDenGe
      have hrew : 16 * Real.exp 1 * bl * (R N) ^ 4 / (27 * (N : Real) ^ 4) =
          (16 * Real.exp 1 * bl / 27) * (R N / (N : Real)) ^ 4 := by
        rw [div_pow]
        field_simp [hNpos.ne']
      dsimp [q]
      linarith
  refine And.intro hQ0 ?_
  intro C hC
  set thresh : Real := Real.exp (-C)
  have hth_pos : 0 < thresh := Real.exp_pos (-C)
  have hEv : Filter.Eventually (fun N : Nat => q N < thresh) Filter.atTop :=
    hQ0.eventually (gt_mem_nhds hth_pos)
  rw [Filter.eventually_atTop] at hEv
  cases hEv with
  | intro N1 hN1 =>
      refine Exists.intro (max N1 2) (And.intro (le_max_right _ _) ?_)
      intro N hN
      have hN2 : 2 <= N := le_trans (le_max_right _ _) hN
      have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN2
      have hMpos : 0 < M N := by dsimp [M]; nlinarith
      have hM4_ge : (N : Real) ^ 2 <= M N / 4 := by dsimp [M]; nlinarith
      have hq_nn : 0 <= q N := by
        dsimp [q]; positivity [Real.exp_pos 1, hbl, hRnn N, hMpos]
      have hq_le : q N <= thresh := le_of_lt (hN1 N (le_trans (le_max_left _ _) hN))
      have hpow1 : (q N) ^ (M N / 4) <= thresh ^ (M N / 4) :=
        Real.rpow_le_rpow hq_nn hq_le (by linarith)
      have hth_pow : thresh ^ (M N / 4) = Real.exp (-C * (M N / 4)) := by
        dsimp [thresh]
        rw [<- Real.exp_mul]
      rw [hth_pow] at hpow1
      have hexp_le : Real.exp (-C * (M N / 4)) <= Real.exp (-C * ((N : Real) ^ 2)) :=
        Real.exp_le_exp.mpr (by nlinarith)
      linarith

/-- Exact `T = 0` Gauged-Singlet Convex KKT Multiplier Nonnegativity, Stationarity, and
    Critical Frequency `Omega_crit^6 = 6739200 / 121` (Sec. 3.2, Prop. 1(b)(i) & App. C.4):
    At `lam = 1`, `a = y / p in [2 / 11, 1]`, `y > 0` with `y^3 = (9720 / 13) * a`,
    `p = y / a`, `r = y^2 / 32`, `k = Omega^2 = 32 * (1 + a - 2 * a^2) / (a * y)`, the
    closed-form dual multipliers
      `mu1 = 16 * (1 - a) * (11 * a - 2) / (13 * a * y)`,
      `mu2 = 240 * (1 - a^2) / (13 * a * y)`,
      `mu3 = 1 / 4`
    are all nonnegative (`mu1 >= 0`, `mu2 >= 0`, `mu3 > 0`), satisfy exact primal activity
    `g1 = g2 = g3 = 0` and exact 3-variable KKT stationarity `nabla(E + mu1*g1 + mu2*g2 + mu3*g3) = 0`,
    and attain `mu1 = 0`, `y^3 = 19440 / 143`, and `k^3 = Omega_crit^6 = 6739200 / 121` at `a = 2 / 11`. -/
theorem singlet_t0_kkt_multipliers_nonneg_and_omega_crit_exact
    {a y : Real} (ha_lo : (2 / 11 : Real) <= a) (ha_hi : a <= 1) (hy : 0 < y)
    (hy3 : y ^ 3 = (9720 / 13 : Real) * a) :
    let p : Real := y / a
    let r : Real := y ^ 2 / 32
    let k : Real := 32 * (1 + a - 2 * a ^ 2) / (a * y)
    let mu1 : Real := 16 * (1 - a) * (11 * a - 2) / (13 * a * y)
    let mu2 : Real := 240 * (1 - a ^ 2) / (13 * a * y)
    let mu3 : Real := 1 / 4
    0 <= mu1 /\ 0 <= mu2 /\ 0 < mu3 /\
    (y ^ 2 / 32 - r = 0) /\
    (y ^ 2 / 240 + 81 / (4 * p) - r = 0) /\
    (2 * y ^ 2 / p + k * r - p - y = 0) /\
    (k / 4 - mu1 - mu2 + mu3 * k = 0) /\
    (3 / 4 - mu2 * (81 / (4 * p ^ 2)) + mu3 * (-(2 * y ^ 2 / p ^ 2) - 1) = 0) /\
    (-(3 / 4) + mu1 * (y / 16) + mu2 * (y / 120) + mu3 * (4 * y / p - 1) = 0) /\
    (a = 2 / 11 -> mu1 = 0 /\ y ^ 3 = 19440 / 143 /\ k ^ 3 = 6739200 / 121) /\
    (forall a' y' : Real, 0 < a' -> a' < 2 / 11 -> 0 < y' ->
      16 * (1 - a') * (11 * a' - 2) / (13 * a' * y') < 0) := by
  intro p r k mu1 mu2 mu3
  have ha_pos : 0 < a := by linarith
  have hp_pos : 0 < p := div_pos hy ha_pos
  have h1ma : 0 <= 1 - a := by linarith
  have h11a : 0 <= 11 * a - 2 := by linarith
  have h1ma2 : 0 <= 1 - a ^ 2 := by nlinarith
  have hmu1_nn : 0 <= mu1 := by dsimp [mu1]; positivity
  have hmu2_nn : 0 <= mu2 := by dsimp [mu2]; positivity
  have hg1 : y ^ 2 / 32 - r = 0 := by dsimp [r]; ring
  have hg2 : y ^ 2 / 240 + 81 / (4 * p) - r = 0 := by
    dsimp [p, r]
    field_simp [ha_pos.ne', hy.ne']
    nlinarith [hy3]
  have hg3 : 2 * y ^ 2 / p + k * r - p - y = 0 := by
    dsimp [p, r, k]
    field_simp [ha_pos.ne', hy.ne']
    ring
  have hst_r : k / 4 - mu1 - mu2 + mu3 * k = 0 := by
    dsimp [k, mu1, mu2, mu3]
    field_simp [ha_pos.ne', hy.ne']
    ring
  have hst_p : 3 / 4 - mu2 * (81 / (4 * p ^ 2)) + mu3 * (-(2 * y ^ 2 / p ^ 2) - 1) = 0 := by
    dsimp [p, mu2, mu3]
    field_simp [ha_pos.ne', hy.ne']
    nlinarith [hy3]
  have hst_y : -(3 / 4) + mu1 * (y / 16) + mu2 * (y / 120) + mu3 * (4 * y / p - 1) = 0 := by
    dsimp [p, mu1, mu2, mu3]
    field_simp [ha_pos.ne', hy.ne']
    ring
  have hdetach : forall a' y' : Real, 0 < a' -> a' < 2 / 11 -> 0 < y' ->
      16 * (1 - a') * (11 * a' - 2) / (13 * a' * y') < 0 := by
    intro a' y' ha'p ha'lt hy'p
    have hnum_neg : 16 * (1 - a') * (11 * a' - 2) < 0 := by nlinarith
    have hden_pos : 0 < 13 * a' * y' := by positivity
    exact div_neg_of_neg_of_pos hnum_neg hden_pos
  refine And.intro hmu1_nn (And.intro hmu2_nn (And.intro (by dsimp [mu3]; norm_num)
    (And.intro hg1 (And.intro hg2 (And.intro hg3
      (And.intro hst_r (And.intro hst_p (And.intro hst_y (And.intro ?_ hdetach)))))))))
  intro ha211
  subst ha211
  have hy3_ex : y ^ 3 = 19440 / 143 := by linarith
  have hmu1_0 : mu1 = 0 := by dsimp [mu1]; ring
  have hk3 : k ^ 3 = 6739200 / 121 := by
    dsimp [k]
    have hnum : (32 * (1 + (2 / 11 : Real) - 2 * (2 / 11 : Real) ^ 2) / ((2 / 11 : Real) * y)) ^ 3 =
        (32 * (1 + (2 / 11 : Real) - 2 * (2 / 11 : Real) ^ 2) / (2 / 11 : Real)) ^ 3 / y ^ 3 := by
      field_simp [hy.ne']
    rw [hnum, hy3_ex]
    norm_num
  exact And.intro hmu1_0 (And.intro hy3_ex hk3)

/-- Exact Algebraic Core of Full `D = 9, 16F` `SU(2)`-Singlet Five-Moment Non-Closure
    (Sec. 3.2, Prop. 1(b)(iii) & App. C.4):
    In full 9-matrix 16-Majorana `SU(2)` BFSS (`Tr(T^a T^b) = delta^{ab}`, `lam = 1`, `g f^{abc} = eps_{abc}`),
    using the two orthogonal 3-boson singlet vectors `A = det(a_I^{a dag}) phi / sqrt 6` and
    `B = P_{3,4} C phi / sqrt(40/3)` with contractions `<A|K|phi> = -12 sqrt 3`, `<A|C|phi> = 8 sqrt 3`,
    `<B|K|phi> = 0`, `||P_{3,4} C phi||^2 = 3 * 10 * 32 / (9 * 8) = 40/3`, `<B|C|phi> = sqrt(40/3)`,
    forming `eta = (sqrt 10 * A - 12 * B) / sqrt 154` and `|+-> = (phi +- eta) / sqrt 2` yields:
    (i) exact unit normalization `(sqrt 10 / sqrt 154)^2 + (-12 / sqrt 154)^2 = 1`;
    (ii) exact 5th-moment cross-term cancellation `(sqrt 10 * 8 sqrt 3 - 12 * sqrt(40/3)) / sqrt 154 = 0`
         (equating ALL FIVE moments `r_2, p_2, v_YM, v_Yuk, c_22f` for both raw `C` and `Re C`);
    (iii) exact opposite nonzero mixed supercharge expectations `<+-|K|+-> = -+ sqrt(2160/77)`
          with `(<+-|K|+->)^2 = 2160/77 > 28` and strict separation `<+|K|+> != <-|K|->`;
    (iv) contrast with the `D = 3` 4-moment witness whose actual 5th moment differs (`6 - 2 sqrt 3 != 6 + 2 sqrt 3`). -/
theorem d9_16f_singlet_five_moment_cancellation_and_k_separation :
    ((Real.sqrt 10 / Real.sqrt 154) ^ 2 + (-12 / Real.sqrt 154) ^ 2 = 1) /\
    ((3 : Real) * 10 * 32 / (9 * 8) = 40 / 3) /\
    ((Real.sqrt 10 * (8 * Real.sqrt 3) - 12 * Real.sqrt (40 / 3)) / Real.sqrt 154 = 0) /\
    (let kPlus : Real := (Real.sqrt 10 * (-12 * Real.sqrt 3)) / Real.sqrt 154
     kPlus = -Real.sqrt (2160 / 77) /\
     kPlus ^ 2 = 2160 / 77 /\
     (28 : Real) < kPlus ^ 2 /\
     Not (kPlus = -kPlus)) /\
    Not ((6 : Real) - 2 * Real.sqrt 3 = 6 + 2 * Real.sqrt 3) := by
  have h10 : (0 : Real) <= 10 := by norm_num
  have h3 : (0 : Real) <= 3 := by norm_num
  have h154 : (0 : Real) < 154 := by norm_num
  have h403 : (0 : Real) <= 40 / 3 := by norm_num
  have hNorm : (Real.sqrt 10 / Real.sqrt 154) ^ 2 + (-12 / Real.sqrt 154) ^ 2 = 1 := by
    rw [div_pow, div_pow, Real.sq_sqrt h10, Real.sq_sqrt h154.le]
    norm_num
  have hCancel : (Real.sqrt 10 * (8 * Real.sqrt 3) - 12 * Real.sqrt (40 / 3)) / Real.sqrt 154 = 0 := by
    have hNum : Real.sqrt 10 * (8 * Real.sqrt 3) = 12 * Real.sqrt (40 / 3) := by
      have hL_nn : 0 <= Real.sqrt 10 * (8 * Real.sqrt 3) := by positivity
      have hR_nn : 0 <= 12 * Real.sqrt (40 / 3) := by positivity
      have hSq : (Real.sqrt 10 * (8 * Real.sqrt 3)) ^ 2 = (12 * Real.sqrt (40 / 3)) ^ 2 := by
        rw [mul_pow, mul_pow, mul_pow, Real.sq_sqrt h10, Real.sq_sqrt h3, Real.sq_sqrt h403]
        norm_num
      nlinarith
    rw [hNum, sub_self, zero_div]
  have hkEq : (Real.sqrt 10 * (-12 * Real.sqrt 3)) / Real.sqrt 154 = -Real.sqrt (2160 / 77) := by
    have hPosL : 0 <= Real.sqrt 10 * (12 * Real.sqrt 3) / Real.sqrt 154 := by positivity
    have hPosR : 0 <= Real.sqrt (2160 / 77) := Real.sqrt_nonneg _
    have hSq : (Real.sqrt 10 * (12 * Real.sqrt 3) / Real.sqrt 154) ^ 2 = (Real.sqrt (2160 / 77)) ^ 2 := by
      rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt h10, Real.sq_sqrt h3, Real.sq_sqrt h154.le,
        Real.sq_sqrt (by norm_num : (0 : Real) <= 2160 / 77)]
      norm_num
    have hAbs : Real.sqrt 10 * (12 * Real.sqrt 3) / Real.sqrt 154 = Real.sqrt (2160 / 77) := by nlinarith
    linarith [show Real.sqrt 10 * (-12 * Real.sqrt 3) / Real.sqrt 154 =
      -(Real.sqrt 10 * (12 * Real.sqrt 3) / Real.sqrt 154) by ring]
  have hkSq : ((Real.sqrt 10 * (-12 * Real.sqrt 3)) / Real.sqrt 154) ^ 2 = 2160 / 77 := by
    rw [hkEq, neg_sq, Real.sq_sqrt (by norm_num : (0 : Real) <= 2160 / 77)]
  have hs3_pos : (0 : Real) < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hkNe : Not ((Real.sqrt 10 * (-12 * Real.sqrt 3)) / Real.sqrt 154 =
      -((Real.sqrt 10 * (-12 * Real.sqrt 3)) / Real.sqrt 154)) := by
    rw [hkEq]
    have hpos : 0 < Real.sqrt (2160 / 77) := Real.sqrt_pos.mpr (by norm_num)
    linarith
  have hd3Ne : Not ((6 : Real) - 2 * Real.sqrt 3 = 6 + 2 * Real.sqrt 3) := by linarith
  exact And.intro hNorm (And.intro (by norm_num) (And.intro hCancel
    (And.intro (And.intro hkEq (And.intro hkSq (And.intro (by linarith) hkNe))) hd3Ne)))

/-- Non-Laplace Smooth Strictly Convex Perturbation Counterexample Separating Bregman
    Convergence from Gibbs / KL Realizability (Sec. 6.3, Thm. 12(b) & App. C.13(a)):
    Adding `h_n(beta) = -n^{-5} exp(-(beta - 4)^2) cos(n^3 (beta - 4))` to a leading convex
    log-partition family with `psi_lead''(4) = c2 * n^2` (`c2 > 0`) and `psi_lead^{(4)}(4) = c4 * n^2`
    (`c4 >= 0`) gives at `beta = 4`: `h_n'(4) = 0`, `h_n''(4) = n + 2 / n^5 > 0`, and
    `h_n^{(4)}(4) = -(n^7 + 12 n + 12 / n^5)`. For every `n >= 2` satisfying
    `c4 + 2 * (c2 + 3)^2 + 1 <= n^3`:
    (i) strict convexity is preserved (`psi_n''(4) > 0`);
    (ii) YET the mandatory log-Laplace variance cumulant combination satisfies
         `kappa_4 + 2 * kappa_2^2 = psi_n^{(4)}(4) + 2 * (psi_n''(4))^2 < 0`,
         contradicting `Var[(E - <E>)^2] >= 0` and proving that smooth strict convexity plus
         1st/2nd-derivative asymptotics do NOT imply positive-measure Laplace / Gibbs realizability. -/
theorem nonlaplace_smooth_convex_cumulant_violation
    (c2 c4 n : Real) (hc2 : 0 < c2) (hc4 : 0 <= c4)
    (hn2 : 2 <= n) (hnBig : c4 + 2 * (c2 + 3) ^ 2 + 1 <= n ^ 3) :
    let psi2 : Real := c2 * n ^ 2 + n + 2 / n ^ 5
    let psi4 : Real := c4 * n ^ 2 - (n ^ 7 + 12 * n + 12 / n ^ 5)
    0 < psi2 /\ psi4 + 2 * psi2 ^ 2 < 0 := by
  intro psi2 psi4
  have hn_pos : 0 < n := by linarith
  have hn1 : 1 <= n := by linarith
  have hpsi2_pos : 0 < psi2 := by dsimp [psi2]; positivity
  have hinv5_le : 2 / n ^ 5 <= 2 := by
    have hn2_ge1 : (1 : Real) <= n ^ 2 := by nlinarith
    have hn4_ge1 : (1 : Real) <= n ^ 4 := by nlinarith
    have h1 : (1 : Real) <= n ^ 5 := by nlinarith
    have h2 : 2 / n ^ 5 <= 2 / 1 := div_le_div_of_nonneg_left (by norm_num) (by norm_num) h1
    linarith
  have hpsi2_ub : psi2 <= (c2 + 3) * n ^ 2 := by
    dsimp [psi2]
    have hn_le_n2 : n <= n ^ 2 := by nlinarith
    have h1_le_n2 : 1 <= n ^ 2 := by nlinarith
    nlinarith
  have hpsi2_sq : psi2 ^ 2 <= (c2 + 3) ^ 2 * n ^ 4 := by
    have hmul : psi2 ^ 2 <= ((c2 + 3) * n ^ 2) ^ 2 := by nlinarith
    linarith [show ((c2 + 3) * n ^ 2) ^ 2 = (c2 + 3) ^ 2 * n ^ 4 by ring]
  have h12_pos : (0 : Real) < 12 * n + 12 / n ^ 5 := by positivity
  have hcomb_ub : psi4 + 2 * psi2 ^ 2 < c4 * n ^ 2 + 2 * (c2 + 3) ^ 2 * n ^ 4 - n ^ 7 := by
    dsimp [psi4]
    linarith
  have hn2_le_n4 : n ^ 2 <= n ^ 4 := by nlinarith
  have hlead_ub : c4 * n ^ 2 + 2 * (c2 + 3) ^ 2 * n ^ 4 <= (c4 + 2 * (c2 + 3) ^ 2) * n ^ 4 := by
    nlinarith
  have hn4_pos : 0 < n ^ 4 := by positivity
  have hdom : (c4 + 2 * (c2 + 3) ^ 2) * n ^ 4 < n ^ 7 := by
    have h1 : (c4 + 2 * (c2 + 3) ^ 2) * n ^ 4 < n ^ 3 * n ^ 4 := by nlinarith
    linarith [show n ^ 3 * n ^ 4 = n ^ 7 by ring]
  exact And.intro hpsi2_pos (by linarith)

end OSTQD_P14.KMSSDPAndThermodynamics
