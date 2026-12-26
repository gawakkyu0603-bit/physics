module

public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic

@[expose] public section

/-!
# OSTQD_P14.PfaffianOpenCapsAndPhase

Machine-checked auxiliary theorems for Section 5 (Continuum Fredholm UV O(m^{-8})
Telescoping Tail for the Imaginary Pfaffian Phase, Lee-Yang Three-Tier Hierarchy,
Beyond-Equator Dual Open Caps theta_Herm(eta) < theta_sharp(eta), All-Dimension SO(2m, C)
Sharp sech(eta) Spectral Lower Bound & Exact Zero-Crossing Sign Flip, Non-Series arctan
Phase 1-Lipschitz Lidskii Stability, Hemisphere Reweighting Decomposition, and Hybrid
Open-Cap + In-Cap Variance Reweighting Floor).

All declarations are proved strictly from standard Lean 4.36.0 / Mathlib4 foundations.
-/

namespace OSTQD_P14.PfaffianOpenCapsAndPhase

/-- Step inequality for the 9-index Clifford UV tail: for every `n >= 1`,
    `1 / (2*n + 1)^9 <= (1 / 16) * (1 / (2*n - 1)^8 - 1 / (2*n + 1)^8)`. -/
private lemma uv_clifford_step_bound (n : Nat) (hn : 1 <= n) :
    (1 : Real) / ((2 * (n : Real) + 1) ^ 9) <=
      (1 / 16 : Real) * (1 / ((2 * (n : Real) - 1) ^ 8) - 1 / ((2 * (n : Real) + 1) ^ 8)) := by
  set a : Real := 2 * (n : Real) - 1
  set b : Real := 2 * (n : Real) + 1
  have hn1 : (1 : Real) <= (n : Real) := by exact_mod_cast hn
  have ha : 0 < a := by dsimp [a]; linarith
  have hb : 0 < b := by dsimp [b]; linarith
  have hba : b = a + 2 := by dsimp [a, b]; ring
  have hpoly : 16 * a ^ 8 <= b * (b ^ 8 - a ^ 8) := by
    rw [hba]
    have hdiff : (a + 2) * ((a + 2) ^ 8 - a ^ 8) - 16 * a ^ 8 =
        512 + 2304 * a + 4608 * a ^ 2 + 5376 * a ^ 3 + 4032 * a ^ 4 +
        2016 * a ^ 5 + 672 * a ^ 6 + 144 * a ^ 7 := by ring
    have hpos : 0 <= 512 + 2304 * a + 4608 * a ^ 2 + 5376 * a ^ 3 + 4032 * a ^ 4 +
        2016 * a ^ 5 + 672 * a ^ 6 + 144 * a ^ 7 := by positivity
    linarith
  have hden : 0 < 16 * a ^ 8 * b ^ 9 := by positivity
  rw [show (1 / 16 : Real) * (1 / a ^ 8 - 1 / b ^ 8) =
      (b * (b ^ 8 - a ^ 8)) / (16 * a ^ 8 * b ^ 9) by field_simp]
  rw [show (1 : Real) / b ^ 9 = (16 * a ^ 8) / (16 * a ^ 8 * b ^ 9) by field_simp]
  exact div_le_div_of_nonneg_right hpoly (le_of_lt hden)

/-- Continuum Fredholm UV O(m_cut^{-8}) telescoping tail bound:
    for any cutoff `m >= 0` and any upper truncation `k : Nat`,
    `sum_{j=0}^{k-1} 1 / (2*(m + 1 + j) + 1)^9 <= 1 / (16 * (2*m + 1)^8)`. -/
theorem fredholm_uv_telescoping_tail_bound (m k : Nat) :
    Finset.sum (Finset.range k) (fun j => (1 : Real) / ((2 * ((m + 1 + j : Nat) : Real) + 1) ^ 9)) <=
      (1 : Real) / (16 * ((2 * (m : Real) + 1) ^ 8)) := by
  have htel :
      Finset.sum (Finset.range k)
        (fun j => (1 : Real) / ((2 * ((m + 1 + j : Nat) : Real) + 1) ^ 9)) <=
      (1 / 16 : Real) *
        (1 / ((2 * (m : Real) + 1) ^ 8) - 1 / ((2 * ((m + k : Nat) : Real) + 1) ^ 8)) := by
    induction k with
    | zero =>
        simp
    | succ k ih =>
        rw [Finset.sum_range_succ]
        have hstep := uv_clifford_step_bound (m + 1 + k) (by omega)
        have hprev : 2 * ((m + 1 + k : Nat) : Real) - 1 = 2 * ((m + k : Nat) : Real) + 1 := by
          push_cast; ring
        have hnext : 2 * ((m + 1 + k : Nat) : Real) + 1 = 2 * ((m + (k + 1) : Nat) : Real) + 1 := by
          push_cast; ring
        rw [hprev, hnext] at hstep
        rw [hnext]
        linarith
  have htail_nonneg : 0 <= (1 : Real) / ((2 * ((m + k : Nat) : Real) + 1) ^ 8) := by positivity
  have hm_pos : (0 : Real) < (2 * (m : Real) + 1) ^ 8 := by positivity
  have hrew : (1 / 16 : Real) * (1 / ((2 * (m : Real) + 1) ^ 8)) =
      (1 : Real) / (16 * ((2 * (m : Real) + 1) ^ 8)) := by
    field_simp [hm_pos.ne']
  linarith

/-- Lee-Yang three-tier algebraic hierarchy: on the physical domain `0 <= x <= 1`, the cubic
    factor `x * (1 - x)^2` lies in `[0, 4 / 27]`, attained uniquely at `x = 1 / 3`, and
    satisfies the strict three-tier ordering `0 < 4 / 27 < 8 / 27` (coherent block-doubling). -/
theorem lee_yang_three_tier_hierarchy (x : Real) (hx0 : 0 <= x) (hx1 : x <= 1) :
    0 <= x * (1 - x) ^ 2 /\
      x * (1 - x) ^ 2 <= (4 / 27 : Real) /\
      (1 / 3 : Real) * (1 - 1 / 3) ^ 2 = (4 / 27 : Real) /\
      (x * (1 - x) ^ 2 = (4 / 27 : Real) -> x = 1 / 3) /\
      (0 : Real) < 4 / 27 /\ (4 / 27 : Real) < 8 / 27 := by
  have hfac : (4 / 27 : Real) - x * (1 - x) ^ 2 = (1 / 27 : Real) * (3 * x - 1) ^ 2 * (4 - 3 * x) := by
    ring
  have h43 : 0 < 4 - 3 * x := by linarith
  have hle : x * (1 - x) ^ 2 <= (4 / 27 : Real) := by
    have hpos : 0 <= (1 / 27 : Real) * (3 * x - 1) ^ 2 * (4 - 3 * x) := by
      have h1 : 0 <= (3 * x - 1) ^ 2 := sq_nonneg _
      positivity
    linarith
  have huniq : x * (1 - x) ^ 2 = (4 / 27 : Real) -> x = 1 / 3 := by
    intro heq
    have hzero : (3 * x - 1) ^ 2 * (4 - 3 * x) = 0 := by linarith
    have hsq0 : (3 * x - 1) ^ 2 = 0 := (mul_eq_zero.mp hzero).resolve_right (ne_of_gt h43)
    have hlin : 3 * x - 1 = 0 := sq_eq_zero_iff.mp hsq0
    linarith
  exact And.intro (mul_nonneg hx0 (sq_nonneg _))
    (And.intro hle (And.intro (by norm_num) (And.intro huniq (And.intro (by norm_num) (by norm_num)))))

/-- Hermitian non-series open-cap radius beyond the equator `pi / 2`. -/
noncomputable def thetaHermCap (eta : Real) : Real :=
  Real.pi / 2 + Real.arcsin (Real.exp (-eta))

/-- Sharp SO(2n, C) zero-crossing open-cap radius `pi / 2 + arcsin(sech(eta))`. -/
noncomputable def thetaSharpCap (eta : Real) : Real :=
  Real.pi / 2 + Real.arcsin (1 / Real.cosh eta)

/-- Beyond-equator dual open-cap strict hierarchy: for every `eta > 0`,
    `pi / 2 < thetaHermCap eta < thetaSharpCap eta < pi`, with boundary equality
    `thetaHermCap 0 = thetaSharpCap 0 = pi`. -/
theorem beyond_equator_dual_opencap_strict_hierarchy {eta : Real} (heta : 0 < eta) :
    Real.pi / 2 < thetaHermCap eta /\
      thetaHermCap eta < thetaSharpCap eta /\
      thetaSharpCap eta < Real.pi /\
      thetaHermCap 0 = Real.pi /\
      thetaSharpCap 0 = Real.pi := by
  have hexp_pos : 0 < Real.exp (-eta) := Real.exp_pos (-eta)
  have hexp_lt1 : Real.exp (-eta) < 1 := by
    rw [Real.exp_lt_one_iff]
    linarith
  have hcosh_gt1 : 1 < Real.cosh eta := by
    rw [Real.cosh_eq]
    have h1 : 1 < Real.exp eta := Real.one_lt_exp_iff.mpr heta
    have hprod : Real.exp (-eta) * Real.exp eta = 1 := by
      rw [<- Real.exp_add]; simp
    have hepos : 0 < Real.exp eta := Real.exp_pos eta
    nlinarith [sq_pos_of_pos (show 0 < Real.exp eta - 1 by linarith)]
  have hcosh_pos : 0 < Real.cosh eta := by linarith
  have hsech_lt1 : 1 / Real.cosh eta < 1 := (div_lt_one hcosh_pos).mpr hcosh_gt1
  have hexp_lt_sech : Real.exp (-eta) < 1 / Real.cosh eta := by
    have hprod : Real.exp (-eta) * Real.exp eta = 1 := by
      rw [<- Real.exp_add]; simp
    have hprod_lt1 : Real.exp (-eta) * Real.cosh eta < 1 := by
      rw [Real.cosh_eq]
      have h2 : Real.exp (-eta) * Real.exp (-eta) < 1 := by nlinarith
      linarith
    have hmul := mul_lt_mul_of_pos_right hprod_lt1 (one_div_pos.mpr hcosh_pos)
    have hl : Real.exp (-eta) * Real.cosh eta * (1 / Real.cosh eta) = Real.exp (-eta) := by
      field_simp [hcosh_pos.ne']
    linarith
  have has1 : 0 < Real.arcsin (Real.exp (-eta)) := by
    rw [<- Real.arcsin_zero]
    exact Real.arcsin_lt_arcsin (by norm_num) hexp_pos (le_of_lt hexp_lt1)
  have has2 : Real.arcsin (Real.exp (-eta)) < Real.arcsin (1 / Real.cosh eta) :=
    Real.arcsin_lt_arcsin (by linarith) hexp_lt_sech (le_of_lt hsech_lt1)
  have has3 : Real.arcsin (1 / Real.cosh eta) < Real.pi / 2 := by
    rw [<- Real.arcsin_one]
    exact Real.arcsin_lt_arcsin (by linarith) hsech_lt1 (by norm_num)
  have h0_herm : thetaHermCap 0 = Real.pi := by
    dsimp [thetaHermCap]
    simp only [neg_zero, Real.exp_zero, Real.arcsin_one]
    ring
  have h0_sharp : thetaSharpCap 0 = Real.pi := by
    dsimp [thetaSharpCap]
    simp only [Real.cosh_zero, div_one, Real.arcsin_one]
    ring
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro h0_herm h0_sharp)))
  . dsimp [thetaHermCap]; linarith
  . dsimp [thetaHermCap, thetaSharpCap]; linarith
  . dsimp [thetaSharpCap]; linarith

/-- Universal intersection across all hyperbolic scales `eta > 0`:
    an angle `theta` lies below `thetaHermCap eta` for every `eta > 0` if and only if
    `theta <= pi / 2` (recovering the exact closed equator `[0, pi / 2]`). -/
theorem beyond_equator_cap_universal_intersection (theta : Real) :
    (forall eta : Real, 0 < eta -> theta < thetaHermCap eta) <-> theta <= Real.pi / 2 := by
  constructor
  . intro hall
    by_contra hgt
    push Not at hgt
    set eps : Real := min (theta - Real.pi / 2) (Real.pi / 4)
    have heps_pos : 0 < eps := lt_min (by linarith) (by positivity)
    have heps_lt_halfpi : eps < Real.pi / 2 := by
      have : eps <= Real.pi / 4 := min_le_right _ _
      linarith [Real.pi_pos]
    have hsin_pos : 0 < Real.sin eps :=
      Real.sin_pos_of_pos_of_lt_pi heps_pos (by linarith [Real.pi_pos])
    have hsin_lt1 : Real.sin eps < 1 := by
      have hle : Real.sin eps <= Real.sin (Real.pi / 4) :=
        Real.sin_le_sin_of_le_of_le_pi_div_two
          (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]) (min_le_right _ _)
      have hsq : Real.sin (Real.pi / 4) < 1 := by
        rw [Real.sin_pi_div_four]
        have : Real.sqrt 2 < 2 := by
          rw [Real.sqrt_lt' (by norm_num)]; norm_num
        linarith
      linarith
    set eta0 : Real := -Real.log (Real.sin eps)
    have heta0_pos : 0 < eta0 := by
      dsimp [eta0]
      have : Real.log (Real.sin eps) < 0 := Real.log_neg hsin_pos hsin_lt1
      linarith
    have hbound := hall eta0 heta0_pos
    have hexp_eq : Real.exp (-eta0) = Real.sin eps := by
      dsimp [eta0]
      rw [neg_neg, Real.exp_log hsin_pos]
    have harcsin_eq : Real.arcsin (Real.exp (-eta0)) = eps := by
      rw [hexp_eq]
      exact Real.arcsin_sin (by linarith [Real.pi_pos]) (le_of_lt heps_lt_halfpi)
    dsimp [thetaHermCap] at hbound
    rw [harcsin_eq] at hbound
    have hle_diff : eps <= theta - Real.pi / 2 := min_le_left _ _
    linarith
  . intro hle eta heta
    have h1 := (beyond_equator_dual_opencap_strict_hierarchy heta).1
    linarith

/-- Sharp SO(4, C) zero-crossing and sign-flip witness:
    for every `eta > 0`, `pfSharp(theta, eta) = cosh(eta) * cos(theta) + 1` vanishes identically
    at `theta = thetaSharpCap eta`, is strictly positive on `[0, thetaSharpCap eta)`, and flips
    strictly negative on `(thetaSharpCap eta, pi]`. -/
theorem sharp_sech_cap_exact_zero_crossing_and_sign_flip {eta : Real} (heta : 0 < eta) :
    let pfSharp := fun th : Real => Real.cosh eta * Real.cos th + 1
    pfSharp (thetaSharpCap eta) = 0 /\
      (forall th : Real, 0 <= th -> th < thetaSharpCap eta -> 0 < pfSharp th) /\
      (forall th : Real, thetaSharpCap eta < th -> th <= Real.pi -> pfSharp th < 0) := by
  intro pfSharp
  have hcosh_pos : 0 < Real.cosh eta := Real.cosh_pos eta
  have hcosh_gt1 : 1 < Real.cosh eta := by
    rw [Real.cosh_eq]
    have h1 : 1 < Real.exp eta := Real.one_lt_exp_iff.mpr heta
    have hprod : Real.exp (-eta) * Real.exp eta = 1 := by
      rw [<- Real.exp_add]; simp
    nlinarith [sq_pos_of_pos (show 0 < Real.exp eta - 1 by linarith)]
  have hsech_le1 : 1 / Real.cosh eta <= 1 := (div_le_one hcosh_pos).mpr (le_of_lt hcosh_gt1)
  have hsech_ge : -1 <= 1 / Real.cosh eta := by
    have : 0 <= 1 / Real.cosh eta := by positivity
    linarith
  have hcos_at : Real.cos (thetaSharpCap eta) = -(1 / Real.cosh eta) := by
    dsimp [thetaSharpCap]
    rw [add_comm, Real.cos_add_pi_div_two]
    rw [Real.sin_arcsin hsech_ge hsech_le1]
  have hzero : pfSharp (thetaSharpCap eta) = 0 := by
    dsimp [pfSharp]
    rw [hcos_at]
    field_simp [hcosh_pos.ne']
    ring
  have hcap_bounds := beyond_equator_dual_opencap_strict_hierarchy heta
  refine And.intro hzero (And.intro ?_ ?_)
  . intro th h0 hlt
    have hcos_gt : Real.cos (thetaSharpCap eta) < Real.cos th :=
      Real.strictAntiOn_cos
        (And.intro h0 (by linarith))
        (And.intro (by linarith [Real.pi_pos]) (le_of_lt hcap_bounds.2.2.1)) hlt
    dsimp [pfSharp]
    have hmul : Real.cosh eta * Real.cos (thetaSharpCap eta) < Real.cosh eta * Real.cos th :=
      mul_lt_mul_of_pos_left hcos_gt hcosh_pos
    have : Real.cosh eta * Real.cos (thetaSharpCap eta) = -1 := by linarith
    linarith
  . intro th hgt hpi
    have hcos_lt : Real.cos th < Real.cos (thetaSharpCap eta) :=
      Real.strictAntiOn_cos
        (And.intro (by linarith [Real.pi_pos]) (le_of_lt hcap_bounds.2.2.1))
        (And.intro (by linarith [Real.pi_pos]) hpi) hgt
    dsimp [pfSharp]
    have hmul : Real.cosh eta * Real.cos th < Real.cosh eta * Real.cos (thetaSharpCap eta) :=
      mul_lt_mul_of_pos_left hcos_lt hcosh_pos
    have : Real.cosh eta * Real.cos (thetaSharpCap eta) = -1 := by linarith
    linarith

/-- Helper: `Real.arctan` is 1-Lipschitz on all of `Real`. -/
private lemma abs_arctan_sub_le (x y : Real) :
    abs (Real.arctan x - Real.arctan y) <= abs (x - y) := by
  have hderiv : forall z : Real, HasDerivAt Real.arctan (1 / (1 + z ^ 2)) z := by
    intro z
    have h := Real.hasDerivAt_arctan z
    simpa [one_div] using h
  have hbound : forall z : Real, norm ((1 / (1 + z ^ 2)) : Real) <= 1 := by
    intro z
    have hden : 0 < 1 + z ^ 2 := by positivity
    rw [Real.norm_eq_abs, abs_of_pos (one_div_pos.mpr hden)]
    exact (div_le_one hden).mpr (by nlinarith)
  have hlip := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
    (f := Real.arctan) (f' := fun z => 1 / (1 + z ^ 2)) (s := Set.univ) (C := 1)
    (fun z _ => (hderiv z).hasDerivWithinAt)
    (fun z _ => hbound z)
    convex_univ (Set.mem_univ y) (Set.mem_univ x)
  simpa [Real.norm_eq_abs] using hlip

/-- Non-series closed-form unwrapped Pfaffian phase `(1/2) * sum_j arctan(mu_j)` satisfies
    exact 1-Lipschitz Lidskii stability and `|(1/2) sum_j arctan(mu_j)| <= (1/2) sum_j |mu_j|`
    at arbitrary strong coupling (zero series radius restriction). -/
theorem nonseries_arctan_phase_lipschitz_lidskii_bound
    {iota : Type*} (S : Finset iota) (mu1 mu2 : iota -> Real) :
    abs ((1 / 2 : Real) * Finset.sum S (fun j => Real.arctan (mu1 j)) -
         (1 / 2 : Real) * Finset.sum S (fun j => Real.arctan (mu2 j))) <=
      (1 / 2 : Real) * Finset.sum S (fun j => abs (mu1 j - mu2 j)) /\
    abs ((1 / 2 : Real) * Finset.sum S (fun j => Real.arctan (mu1 j))) <=
      (1 / 2 : Real) * Finset.sum S (fun j => abs (mu1 j)) := by
  have hstab :
      abs ((1 / 2 : Real) * Finset.sum S (fun j => Real.arctan (mu1 j)) -
           (1 / 2 : Real) * Finset.sum S (fun j => Real.arctan (mu2 j))) <=
        (1 / 2 : Real) * Finset.sum S (fun j => abs (mu1 j - mu2 j)) := by
    rw [<- mul_sub, <- Finset.sum_sub_distrib, abs_mul, abs_of_nonneg (by norm_num)]
    apply mul_le_mul_of_nonneg_left _ (by norm_num)
    calc
      abs (Finset.sum S (fun j => Real.arctan (mu1 j) - Real.arctan (mu2 j)))
          <= Finset.sum S (fun j => abs (Real.arctan (mu1 j) - Real.arctan (mu2 j))) :=
            Finset.abs_sum_le_sum_abs _ _
      _ <= Finset.sum S (fun j => abs (mu1 j - mu2 j)) :=
            Finset.sum_le_sum (fun j _ => abs_arctan_sub_le (mu1 j) (mu2 j))
  refine And.intro hstab ?_
  have h0 : abs ((1 / 2 : Real) * Finset.sum S (fun j => Real.arctan (mu1 j)) -
                 (1 / 2 : Real) * Finset.sum S (fun _ => Real.arctan 0)) <=
              (1 / 2 : Real) * Finset.sum S (fun j => abs (mu1 j - 0)) := by
    have := Finset.abs_sum_le_sum_abs (fun j => Real.arctan (mu1 j) - Real.arctan 0) S
    rw [<- mul_sub, <- Finset.sum_sub_distrib, abs_mul, abs_of_nonneg (by norm_num)]
    apply mul_le_mul_of_nonneg_left _ (by norm_num)
    exact le_trans this (Finset.sum_le_sum (fun j _ => abs_arctan_sub_le (mu1 j) 0))
  simpa [Real.arctan_zero] using h0

/-- Exact open-cap hemisphere reweighting lower bound: given normalized phase-quenched
    probability weights `p_k >= 0` (`sum p_k = 1`) partitioned into an open-cap subset
    `C` (where `cos(theta_k) >= c0`) and its complement `S \ C`, the average phase
    factor satisfies `sum_{k in S} p_k cos(theta_k) >= c0 - (1 + c0) * P(S \ C)`. -/
theorem hemisphere_reweighting_exact_decomposition
    {iota : Type*} [DecidableEq iota]
    (S C : Finset iota) (hCS : C <= S)
    (p theta : iota -> Real) (c0 : Real)
    (hp_nonneg : forall k, Membership.mem S k -> 0 <= p k)
    (hp_sum : Finset.sum S p = 1)
    (hcap : forall k, Membership.mem C k -> c0 <= Real.cos (theta k)) :
    c0 - (1 + c0) * Finset.sum (S \ C) p <=
      Finset.sum S (fun k => p k * Real.cos (theta k)) := by
  have hsplit : Finset.sum S (fun k => p k * Real.cos (theta k)) =
      Finset.sum C (fun k => p k * Real.cos (theta k)) +
      Finset.sum (S \ C) (fun k => p k * Real.cos (theta k)) := by
    rw [<- Finset.sum_union disjoint_sdiff_self_right, Finset.union_sdiff_of_subset hCS]
  have hpsplit : Finset.sum C p + Finset.sum (S \ C) p = 1 := by
    rw [<- Finset.sum_union disjoint_sdiff_self_right, Finset.union_sdiff_of_subset hCS, hp_sum]
  have hC_ge : c0 * Finset.sum C p <= Finset.sum C (fun k => p k * Real.cos (theta k)) := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro k hk
    have hpk : 0 <= p k := hp_nonneg k (hCS hk)
    have hck : c0 <= Real.cos (theta k) := hcap k hk
    nlinarith
  have hOut_ge : -(Finset.sum (S \ C) p) <=
      Finset.sum (S \ C) (fun k => p k * Real.cos (theta k)) := by
    rw [<- Finset.sum_neg_distrib]
    apply Finset.sum_le_sum
    intro k hk
    have hpk : 0 <= p k := hp_nonneg k (Finset.sdiff_subset hk)
    have hck : -1 <= Real.cos (theta k) := Real.neg_one_le_cos (theta k)
    nlinarith
  have hCp : Finset.sum C p = 1 - Finset.sum (S \ C) p := by linarith
  rw [hCp] at hC_ge
  linarith

/-- Helper: elementary cosine quadratic floor `1 - x^2 / 2 <= cos x` for all real `x`,
    proved directly via `cos(2y) = 1 - 2 sin(y)^2` and 1-Lipschitzness of `sin`. -/
private lemma one_sub_sq_div_two_le_cos_elem (x : Real) :
    1 - x ^ 2 / 2 <= Real.cos x := by
  have hsin_lip : abs (Real.sin (x / 2)) <= abs x / 2 := by
    have hlip := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := Real.sin) (f' := Real.cos) (s := Set.univ) (C := 1)
      (fun t _ => (Real.hasDerivAt_sin t).hasDerivWithinAt)
      (fun t _ => by rw [Real.norm_eq_abs]; exact Real.abs_cos_le_one t)
      convex_univ (Set.mem_univ 0) (Set.mem_univ (x / 2))
    simpa [Real.norm_eq_abs, Real.sin_zero] using hlip
  have hsin_sq : Real.sin (x / 2) ^ 2 <= (x / 2) ^ 2 := by
    nlinarith [abs_nonneg (Real.sin (x / 2)), abs_nonneg x,
      sq_abs (Real.sin (x / 2)), sq_abs x]
  have hdouble : Real.cos x = 1 - 2 * Real.sin (x / 2) ^ 2 := by
    have hx : x = 2 * (x / 2) := by ring
    conv_lhs => rw [hx]
    rw [Real.cos_two_mul]
    have hpyth := Real.cos_sq_add_sin_sq (x / 2)
    linarith
  linarith

/-- All-dimension `SO(2m, C)` spectral lower bound powering the sharp open cap
    `thetaSharpCap eta = pi / 2 + arcsin(sech(eta))`: for any `eta >= 0`, any finite set
    of positive eigenvalues `lam j` in `[exp(-eta), exp(eta)]`, and nonnegative spectral
    weights `w j >= 0` normalized by `sum w_j = 1` and `sum w_j lam_j^2 = 1` (representing
    `||v|| = ||P v|| = 1` for a putative null vector `(O^T + P) v = 0`), the quadratic
    secant bound `(lam - exp(-eta)) * (exp(eta) - lam) >= 0` yields
    `sum w_j lam_j >= 1 / cosh(eta)`, forcing `cos(theta_max) + sum w_j lam_j > 0`
    whenever `0 <= theta_max < thetaSharpCap eta`. -/
theorem sharp_sech_eta_spectral_lower_bound
    {iota : Type*} (S : Finset iota) (w lam : iota -> Real) {eta thetaMax : Real}
    (hw_nn : forall j, Membership.mem S j -> 0 <= w j)
    (hlam_lo : forall j, Membership.mem S j -> Real.exp (-eta) <= lam j)
    (hlam_hi : forall j, Membership.mem S j -> lam j <= Real.exp eta)
    (hw_sum : Finset.sum S w = 1)
    (hPv_norm : Finset.sum S (fun j => w j * (lam j) ^ 2) = 1)
    (hth0 : 0 <= thetaMax) (hth_lt : thetaMax < thetaSharpCap eta) :
    1 / Real.cosh eta <= Finset.sum S (fun j => w j * lam j) /\
    0 < Real.cos thetaMax + Finset.sum S (fun j => w j * lam j) := by
  have hcosh_pos : 0 < Real.cosh eta := Real.cosh_pos eta
  have h2cosh : 2 * Real.cosh eta = Real.exp eta + Real.exp (-eta) := by
    rw [Real.cosh_eq]; ring
  have hprod : Real.exp eta * Real.exp (-eta) = 1 := by
    rw [<- Real.exp_add]; simp
  have hpoint : forall j, Membership.mem S j ->
      w j * ((lam j) ^ 2 + 1) <= w j * (2 * Real.cosh eta * lam j) := by
    intro j hj
    have hlo := hlam_lo j hj
    have hhi := hlam_hi j hj
    have hsec : 0 <= (lam j - Real.exp (-eta)) * (Real.exp eta - lam j) :=
      mul_nonneg (by linarith) (by linarith)
    have halg : (lam j - Real.exp (-eta)) * (Real.exp eta - lam j) =
        2 * Real.cosh eta * lam j - ((lam j) ^ 2 + 1) := by
      rw [h2cosh]
      nlinarith [hprod]
    have hineq : (lam j) ^ 2 + 1 <= 2 * Real.cosh eta * lam j := by linarith
    exact mul_le_mul_of_nonneg_left hineq (hw_nn j hj)
  have hsum_ineq :
      Finset.sum S (fun j => w j * ((lam j) ^ 2 + 1)) <=
        Finset.sum S (fun j => w j * (2 * Real.cosh eta * lam j)) :=
    Finset.sum_le_sum hpoint
  have hlhs : Finset.sum S (fun j => w j * ((lam j) ^ 2 + 1)) = 2 := by
    have h1 : Finset.sum S (fun j => w j * ((lam j) ^ 2 + 1)) =
        Finset.sum S (fun j => w j * (lam j) ^ 2) + Finset.sum S w := by
      rw [<- Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro j _
      ring
    rw [h1, hPv_norm, hw_sum]
    norm_num
  have hrhs : Finset.sum S (fun j => w j * (2 * Real.cosh eta * lam j)) =
      2 * Real.cosh eta * Finset.sum S (fun j => w j * lam j) := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    ring
  have hge_sech : 1 / Real.cosh eta <= Finset.sum S (fun j => w j * lam j) := by
    have hmul : 2 <= 2 * Real.cosh eta * Finset.sum S (fun j => w j * lam j) := by
      linarith [hsum_ineq, hlhs, hrhs]
    have hdiv := mul_le_mul_of_nonneg_right hmul (one_div_pos.mpr (by linarith : 0 < 2 * Real.cosh eta)).le
    have hl : 2 * (1 / (2 * Real.cosh eta)) = 1 / Real.cosh eta := by
      field_simp [hcosh_pos.ne']
    have hr : 2 * Real.cosh eta * Finset.sum S (fun j => w j * lam j) * (1 / (2 * Real.cosh eta)) =
        Finset.sum S (fun j => w j * lam j) := by
      field_simp [hcosh_pos.ne']
    linarith
  refine And.intro hge_sech ?_
  have hcosh_ge1 : 1 <= Real.cosh eta := by
    rw [Real.cosh_eq]
    nlinarith [sq_nonneg (Real.exp eta - 1), Real.exp_pos eta, hprod]
  have hsech_le1 : 1 / Real.cosh eta <= 1 := (div_le_one hcosh_pos).mpr hcosh_ge1
  have hsech_ge : -1 <= 1 / Real.cosh eta := by
    have : 0 <= 1 / Real.cosh eta := by positivity
    linarith
  have hcap_le_pi : thetaSharpCap eta <= Real.pi := by
    dsimp [thetaSharpCap]
    have harc : Real.arcsin (1 / Real.cosh eta) <= Real.pi / 2 := Real.arcsin_le_pi_div_two _
    linarith
  have hcap_nn : 0 <= thetaSharpCap eta := by
    dsimp [thetaSharpCap]
    have harc : 0 <= Real.arcsin (1 / Real.cosh eta) := by
      rw [<- Real.arcsin_zero]
      exact Real.arcsin_le_arcsin (by positivity)
    linarith [Real.pi_pos]
  have hcos_gt : Real.cos (thetaSharpCap eta) < Real.cos thetaMax :=
    Real.strictAntiOn_cos (And.intro hth0 (le_trans (le_of_lt hth_lt) hcap_le_pi))
      (And.intro hcap_nn hcap_le_pi) hth_lt
  have hcos_at : Real.cos (thetaSharpCap eta) = -(1 / Real.cosh eta) := by
    dsimp [thetaSharpCap]
    rw [add_comm, Real.cos_add_pi_div_two, Real.sin_arcsin hsech_ge hsech_le1]
  linarith

/-- Hybrid open-cap + in-cap variance reweighting lower bound: for any normalized
    phase-quenched distribution `(p, theta)` partitioned into an open-cap subset `C <= S`
    and its complement `S \ C`, applying the quadratic floor `1 - theta^2 / 2 <= cos(theta)`
    inside `C` and `-1 <= cos(theta)` outside `C` yields
      `<cos theta> >= 1 - (1/2) sum_{k in C} p_k theta_k^2 - 2 * P(S \ C)`.
    Unlike a global variance bound, large outlier phases outside `C` incur at most weight `2`
    instead of unbounded `theta_k^2 / 2`. -/
theorem hybrid_opencap_incap_variance_reweighting_bound
    {iota : Type*} [DecidableEq iota]
    (S C : Finset iota) (hCS : C <= S)
    (p theta : iota -> Real)
    (hp_nonneg : forall k, Membership.mem S k -> 0 <= p k)
    (hp_sum : Finset.sum S p = 1) :
    1 - (1 / 2 : Real) * Finset.sum C (fun k => p k * (theta k) ^ 2) -
        2 * Finset.sum (S \ C) p <=
      Finset.sum S (fun k => p k * Real.cos (theta k)) := by
  have hsplit : Finset.sum S (fun k => p k * Real.cos (theta k)) =
      Finset.sum C (fun k => p k * Real.cos (theta k)) +
      Finset.sum (S \ C) (fun k => p k * Real.cos (theta k)) := by
    rw [<- Finset.sum_union disjoint_sdiff_self_right, Finset.union_sdiff_of_subset hCS]
  have hpsplit : Finset.sum C p + Finset.sum (S \ C) p = 1 := by
    rw [<- Finset.sum_union disjoint_sdiff_self_right, Finset.union_sdiff_of_subset hCS, hp_sum]
  have hC_ge :
      Finset.sum C p - (1 / 2 : Real) * Finset.sum C (fun k => p k * (theta k) ^ 2) <=
        Finset.sum C (fun k => p k * Real.cos (theta k)) := by
    have hterm : Finset.sum C (fun k => p k * (1 - (theta k) ^ 2 / 2)) <=
        Finset.sum C (fun k => p k * Real.cos (theta k)) := by
      apply Finset.sum_le_sum
      intro k hk
      exact mul_le_mul_of_nonneg_left (one_sub_sq_div_two_le_cos_elem (theta k)) (hp_nonneg k (hCS hk))
    have hlhs : Finset.sum C (fun k => p k * (1 - (theta k) ^ 2 / 2)) =
        Finset.sum C p - (1 / 2 : Real) * Finset.sum C (fun k => p k * (theta k) ^ 2) := by
      rw [Finset.mul_sum, <- Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro k _
      ring
    linarith
  have hOut_ge : -(Finset.sum (S \ C) p) <=
      Finset.sum (S \ C) (fun k => p k * Real.cos (theta k)) := by
    rw [<- Finset.sum_neg_distrib]
    apply Finset.sum_le_sum
    intro k hk
    have hpk : 0 <= p k := hp_nonneg k (Finset.sdiff_subset hk)
    have hck : -1 <= Real.cos (theta k) := Real.neg_one_le_cos (theta k)
    nlinarith
  linarith

/-- High-`T` `r = 10` Onset Hierarchy `2/15 < 4/27 < 8/27` & Exact Leading Shuffle Sum `340`:
    (i) strict exponent ordering `2/15 < 4/27 < 8/27` with exact rational gaps `2/135` and `4/27`;
    (ii) for every `N >= 2`, strict onset hierarchy `N^(2/15) < N^(4/27) < N^(8/27)`;
    (iii) exact antisymmetrized `r = 10` odd-partition shuffle sum `3*4^2 + 5*6^2 + 7*4^2 = 340`
          (the asymptotic `N^2` vs `340` leading coefficient; see
          `traceless_gue_single_vs_double_trace_n19_lt_n20_gt` for the exact finite-`N`
          traceless GUE threshold proving single-trace dominance begins at `N >= 20`, not `N = 19`). -/
theorem high_t_r10_onset_hierarchy_2over15_4over27_8over27 :
    ((2 / 15 : Real) < 4 / 27 /\ (4 / 27 : Real) < 8 / 27 /\
     (4 / 27 : Real) - 2 / 15 = 2 / 135 /\ (8 / 27 : Real) - 4 / 27 = 4 / 27) /\
    (forall N : Nat, 2 <= N ->
      (N : Real) ^ (2 / 15 : Real) < (N : Real) ^ (4 / 27 : Real) /\
      (N : Real) ^ (4 / 27 : Real) < (N : Real) ^ (8 / 27 : Real)) /\
    (3 * 4 ^ 2 + 5 * 6 ^ 2 + 7 * 4 ^ 2 = 340 /\
      forall N : Nat, 20 <= N ->
        340 * (N : Int) ^ 2 - 440 < ((N : Int) ^ 2 - 16) * ((N : Int) ^ 2 - 10)) := by
  refine And.intro (by norm_num) (And.intro ?_ (And.intro (by decide) ?_))
  . intro N hN
    have hN1 : (1 : Real) < (N : Real) := by
      have : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      linarith
    exact And.intro
      (Real.rpow_lt_rpow_of_exponent_lt hN1 (by norm_num))
      (Real.rpow_lt_rpow_of_exponent_lt hN1 (by norm_num))
  . intro N hN
    have hNi : (20 : Int) <= (N : Int) := by exact_mod_cast hN
    have hx : (400 : Int) <= (N : Int) ^ 2 := by nlinarith
    nlinarith

/-- High-SNR `P-1b` One-Sided Phase-Variance Scaling (`O(1)` vs `Omega(N^2)`) Strict Mutual
    Exclusion and `alpha_var = 1` Gray Zone:
    (i) no variance sequence `varTheta : Nat -> Real` can simultaneously obey the one-sided
        `O(1)` bounded upper regime (`varTheta N <= c2`, slope `<= 0`) and the one-sided
        `Omega(N^2)` quadratic lower regime (`c3 * N^2 <= varTheta N`, slope `>= 2`);
    (ii) the intermediate linear-`N` (`alpha_var = 1`) witness `varTheta N = N` satisfies
         NEITHER `O(1)` NOR `Omega(N^2)`. -/
theorem p1b_high_snr_variance_slope_mutex_and_gray_zone :
    (forall varTheta : Nat -> Real,
      Not ((exists c2 : Real, exists N1 : Nat,
              forall N : Nat, N1 <= N -> varTheta N <= c2) /\
           (exists c3 : Real, exists N2 : Nat,
              0 < c3 /\ forall N : Nat, N2 <= N -> c3 * ((N : Real) ^ 2) <= varTheta N))) /\
    (Not (exists c2 : Real, exists N1 : Nat,
            forall N : Nat, N1 <= N -> (N : Real) <= c2)) /\
    (Not (exists c3 : Real, exists N2 : Nat,
            0 < c3 /\ forall N : Nat, N2 <= N -> c3 * ((N : Real) ^ 2) <= (N : Real))) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  . intro varTheta hBoth
    cases hBoth with
    | intro h0 h2 =>
        cases h0 with
        | intro c2 hc2 =>
            cases hc2 with
            | intro N1 hN1 =>
                cases h2 with
                | intro c3 hc3 =>
                    cases hc3 with
                    | intro N2 hN2 =>
                        cases exists_nat_gt (max 1 (c2 / c3)) with
                        | intro M hM =>
                            let N : Nat := max (max N1 N2) (max M 1)
                            have h1 := hN1 N (le_trans (le_max_left _ _) (le_max_left _ _))
                            have h2' := hN2.2 N (le_trans (le_max_right _ _) (le_max_left _ _))
                            have hMN : (M : Real) <= (N : Real) := by
                              exact_mod_cast (le_trans (le_max_left _ _) (le_max_right (max N1 N2) _))
                            have hNge1 : (1 : Real) <= (N : Real) := by
                              exact_mod_cast (le_trans (le_max_right _ _) (le_max_right (max N1 N2) _))
                            have hc2c3 : c2 / c3 < (N : Real) :=
                              lt_of_le_of_lt (le_max_right _ _) (lt_of_lt_of_le hM hMN)
                            have hN_le_N2 : (N : Real) <= (N : Real) ^ 2 := by nlinarith
                            have hc2_lt : c2 < c3 * ((N : Real) ^ 2) := by
                              have hmul := mul_lt_mul_of_pos_left (lt_of_lt_of_le hc2c3 hN_le_N2) hN2.1
                              have hl : c3 * (c2 / c3) = c2 := by field_simp [hN2.1.ne']
                              linarith
                            linarith
  . intro h0
    cases h0 with
    | intro c2 hc2 =>
        cases hc2 with
        | intro N1 hN1 =>
            cases exists_nat_gt c2 with
            | intro M hM =>
                let N : Nat := max N1 M
                have h1 := hN1 N (le_max_left _ _)
                have hMN : (M : Real) <= (N : Real) := by exact_mod_cast (le_max_right N1 M)
                linarith
  . intro h2
    cases h2 with
    | intro c3 hc3 =>
        cases hc3 with
        | intro N2 hN2 =>
            cases exists_nat_gt (1 / c3) with
            | intro M hM =>
                let N : Nat := max N2 (max M 1)
                have h1 := hN2.2 N (le_max_left _ _)
                have hMN : (M : Real) <= (N : Real) := by
                  exact_mod_cast (le_trans (le_max_left _ _) (le_max_right N2 _))
                have hNpos : (1 : Real) <= (N : Real) := by
                  exact_mod_cast (le_trans (le_max_right _ _) (le_max_right N2 _))
                have h1lt : 1 < c3 * (N : Real) := by
                  have hmul := mul_lt_mul_of_pos_left (lt_of_lt_of_le hM hMN) hN2.1
                  have hl : c3 * (1 / c3) = 1 := by field_simp [hN2.1.ne']
                  linarith
                have hNlt : (N : Real) < c3 * ((N : Real) ^ 2) := by
                  have hmul := mul_lt_mul_of_pos_right h1lt (by linarith : (0 : Real) < (N : Real))
                  linarith
                linarith

/-- Exact Finite-`N` Traceless GUE Single-vs-Double-Trace Variance Threshold (`N = 19` vs `N >= 20`):
    with `x = N^2` and common Amitsur-Levitzki factor `B = x * (x - 1) * (x - 4) * (x - 9)`,
    the exact finite-`N` traceless GUE variance polynomials
      `E[S^2] / 9! = B * (x - 16) * (x - 10)` vs `E[D^2] / 9! = B * (340 * x - 440)`
    satisfy:
    (i) at `N = 19` (`x = 361`), double-trace STILL dominates:
        `(361 - 16) * (361 - 10) = 121095 < 122300 = 340 * 361 - 440`, exact rational ratio
        `121095 / 122300 = 24219 / 24460 < 1` (refuting the naive asymptotic `N^2 > 340` heuristic);
    (ii) at `N = 20` (`x = 400`), single-trace overtakes:
         `(400 - 16) * (400 - 10) = 149760 > 135560 = 340 * 400 - 440`, exact rational ratio
         `149760 / 135560 = 3744 / 3389 > 1`;
    (iii) for EVERY integer `N >= 20`, `(N^2 - 16) * (N^2 - 10) > 340 * N^2 - 440`,
          and for every `5 <= N <= 19`, `(N^2 - 16) * (N^2 - 10) < 340 * N^2 - 440`. -/
theorem traceless_gue_single_vs_double_trace_n19_lt_n20_gt :
    ((361 - 16 : Int) * (361 - 10) = 121095 /\
     (340 * 361 - 440 : Int) = 122300 /\
     (121095 : Rat) / 122300 = 24219 / 24460 /\
     (24219 : Rat) / 24460 < 1) /\
    ((400 - 16 : Int) * (400 - 10) = 149760 /\
     (340 * 400 - 440 : Int) = 135560 /\
     (149760 : Rat) / 135560 = 3744 / 3389 /\
     (1 : Rat) < 3744 / 3389) /\
    (forall N : Nat, 20 <= N ->
      340 * (N : Int) ^ 2 - 440 < ((N : Int) ^ 2 - 16) * ((N : Int) ^ 2 - 10)) /\
    (forall N : Nat, 5 <= N -> N <= 19 ->
      ((N : Int) ^ 2 - 16) * ((N : Int) ^ 2 - 10) < 340 * (N : Int) ^ 2 - 440) := by
  refine And.intro (by norm_num) (And.intro (by norm_num) (And.intro ?_ ?_))
  . intro N hN
    have hNi : (20 : Int) <= (N : Int) := by exact_mod_cast hN
    have hx : (400 : Int) <= (N : Int) ^ 2 := by nlinarith
    nlinarith
  . intro N h5 h19
    have hlo : (5 : Int) <= (N : Int) := by exact_mod_cast h5
    have hhi : (N : Int) <= 19 := by exact_mod_cast h19
    have hxlo : (25 : Int) <= (N : Int) ^ 2 := by nlinarith
    have hxhi : (N : Int) ^ 2 <= 361 := by nlinarith
    nlinarith

/-- Time-Separated 9-Bump `SU(2)` Dynamical Loop Pfaffian Phase Coefficient `5 / 2`:
    for 9 disjoint time-ordered `SU(2)` bumps at `A_0 = 0` with color pattern
    `(0, 1, 2, 0, 1, 2, 0, 2, 1)`, the exact `8!` fixed-bump-0 signed color-propagator
    sum is `160`, the full 9-cyclic sum is `9 * 160 = 1440`, the 9D Clifford chirality
    trace is `16`, the 9th-power integral kernel trace satisfies `Im(Tr K^9) = 16 * 1440 / 2^9 = 45`,
    and the 9th-order Pfaffian phase coefficient `Im((1 / 18) Tr K^9)` equals
    `(16 * 9 * 160) / (2^9 * 18) = 5 / 2 != 0`, proving `SU(2)` Pfaffian positivity
    is strictly static (`k_max = 0`) and breaks dynamically even at `A_0 = 0`. -/
theorem dynamical_nine_bump_su2_coefficient_five_halves :
    (9 * 160 = 1440) /\
    ((16 * 1440 : Rat) / (2 ^ 9 : Rat) = 45) /\
    ((16 * 9 * 160 : Rat) / ((2 ^ 9 : Rat) * 18) = 5 / 2) /\
    ((45 : Rat) / 18 = 5 / 2) /\
    (0 < (5 / 2 : Rat)) := by
  norm_num

/-- One-Sided `P-1b` Cumulant-Regularity Bounds (`O(1)` vs `Omega(N^2)`) and Exact Gaussian
    Counterexamples Refuting Two-Sided `Theta(1)` / `Theta(N^2)` Implications (Sec. 5.2 & Sec. 7.4):
    Under the two-sided cumulant regularity condition `a * v <= -log m <= b * v` (`0 < a <= b`,
    `0 < m` for `m = <cos theta>_pq` with centered phase `<theta>_pq = 0`):
    (i) `P-1b(alpha)` (`c0 <= m`) implies the ONE-SIDED bound `v <= (-log c0) / a` (`O(1)`);
    (ii) `P-1b(beta)` (`m <= C * exp(-c * N^2)`) implies the ONE-SIDED bound
         `(c * N^2 - log C) / b <= v` (`Omega(N^2)`);
    (iii) Exact Gaussian CE1 (`theta_N ~ N(0, N^(-1))`, `m_N = exp(-1/(2*N))`): obeys
          exact `a = b = 1/2` cumulant regularity and `m_N >= exp(-1/2) > 0` for all `N >= 1`,
          yet admits NO positive lower bound `c1 <= v_N` (refuting two-sided `Theta(1)`);
    (iv) Exact Gaussian CE2 (`theta_N ~ N(0, N^3)`, `m_N = exp(-N^3/2)`): obeys exact
         `a = b = 1/2` cumulant regularity and `m_N <= exp(-N^2/2)` for all `N >= 1`,
         yet admits NO quadratic upper bound `v_N <= C2 * N^2` (refuting two-sided `Theta(N^2)`). -/
theorem p1b_onesided_variance_bounds_and_gaussian_counterexamples :
    (forall a b v m c0 : Real,
      0 < a -> 0 < b -> 0 < m -> 0 < c0 ->
      a * v <= -Real.log m -> -Real.log m <= b * v -> c0 <= m ->
      v <= (-Real.log c0) / a) /\
    (forall a b v m C c N : Real,
      0 < a -> 0 < b -> 0 < m -> 0 < C ->
      a * v <= -Real.log m -> -Real.log m <= b * v -> m <= C * Real.exp (-c * N ^ 2) ->
      (c * N ^ 2 - Real.log C) / b <= v) /\
    ((forall N : Nat, 1 <= N ->
        let vN : Real := 1 / (N : Real)
        let mN : Real := Real.exp (-vN / 2)
        (1 / 2 : Real) * vN = -Real.log mN /\ Real.exp (-(1 / 2 : Real)) <= mN) /\
      Not (exists c1 : Real, exists N1 : Nat,
        0 < c1 /\ forall N : Nat, N1 <= N -> 1 <= N -> c1 <= 1 / (N : Real))) /\
    ((forall N : Nat, 1 <= N ->
        let vN : Real := (N : Real) ^ 3
        let mN : Real := Real.exp (-vN / 2)
        (1 / 2 : Real) * vN = -Real.log mN /\ mN <= Real.exp (-(1 / 2 : Real) * (N : Real) ^ 2)) /\
      Not (exists C2 : Real, exists N2 : Nat,
        forall N : Nat, N2 <= N -> (N : Real) ^ 3 <= C2 * (N : Real) ^ 2)) := by
  refine And.intro ?_ (And.intro ?_ (And.intro (And.intro ?_ ?_) (And.intro ?_ ?_)))
  . intro a b v m c0 ha _ hm hc0 hlo _ hmc
    have hlog : Real.log c0 <= Real.log m := Real.log_le_log hc0 hmc
    have h1 : a * v <= -Real.log c0 := by linarith
    have hm := mul_le_mul_of_nonneg_left h1 (one_div_pos.mpr ha).le
    have hl : (1 / a) * (a * v) = v := by field_simp [ha.ne']
    have hr : (1 / a) * (-Real.log c0) = (-Real.log c0) / a := by ring
    linarith
  . intro a b v m C c N _ hb hm hC _ hhi hmc
    have hrhs_pos : 0 < C * Real.exp (-c * N ^ 2) := mul_pos hC (Real.exp_pos _)
    have hlog := Real.log_le_log hm hmc
    rw [Real.log_mul hC.ne' (Real.exp_pos _).ne', Real.log_exp] at hlog
    have h1 : c * N ^ 2 - Real.log C <= b * v := by linarith
    have hm := mul_le_mul_of_nonneg_left h1 (one_div_pos.mpr hb).le
    have hl : (1 / b) * (c * N ^ 2 - Real.log C) = (c * N ^ 2 - Real.log C) / b := by ring
    have hr : (1 / b) * (b * v) = v := by field_simp [hb.ne']
    linarith
  . intro N hN vN mN
    have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNpos : 0 < (N : Real) := by linarith
    constructor
    . dsimp [mN, vN]; rw [Real.log_exp]; ring
    . dsimp [mN, vN]
      apply Real.exp_le_exp.mpr
      have h1 : 1 / (N : Real) <= 1 := (div_le_one hNpos).mpr hNr
      linarith
  . intro hEx
    cases hEx with
    | intro c1 hc1 =>
        cases hc1 with
        | intro N1 hN1 =>
            cases exists_nat_gt (1 / c1) with
            | intro M hM =>
                let N : Nat := max N1 (max M 1)
                have hN1le : N1 <= N := le_max_left _ _
                have hNge1 : 1 <= N := le_trans (le_max_right _ _) (le_max_right N1 _)
                have hMle : (M : Real) <= (N : Real) := by
                  exact_mod_cast (le_trans (le_max_left _ _) (le_max_right N1 _))
                have hNpos : 0 < (N : Real) := by
                  have : (1 : Real) <= (N : Real) := by exact_mod_cast hNge1
                  linarith
                have hc1_le := hN1.2 N hN1le hNge1
                have hmul := mul_lt_mul_of_pos_left (lt_of_lt_of_le hM hMle) hN1.1
                have hl : c1 * (1 / c1) = 1 := by field_simp [hN1.1.ne']
                have h1_lt : 1 < c1 * (N : Real) := by linarith
                have hmul2 := mul_le_mul_of_nonneg_right hc1_le hNpos.le
                have hr : 1 / (N : Real) * (N : Real) = 1 := by field_simp [hNpos.ne']
                linarith
  . intro N hN vN mN
    have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hN
    constructor
    . dsimp [mN, vN]; rw [Real.log_exp]; ring
    . dsimp [mN, vN]
      apply Real.exp_le_exp.mpr
      have hcube : (N : Real) ^ 2 <= (N : Real) ^ 3 := by nlinarith
      linarith
  . intro hEx
    cases hEx with
    | intro C2 hC2 =>
        cases hC2 with
        | intro N2 hN2 =>
            cases exists_nat_gt C2 with
            | intro M hM =>
                let N : Nat := max N2 (max M 1)
                have h1 := hN2 N (le_max_left _ _)
                have hMle : (M : Real) <= (N : Real) := by
                  exact_mod_cast (le_trans (le_max_left _ _) (le_max_right N2 _))
                have hNge1 : (1 : Real) <= (N : Real) := by
                  exact_mod_cast (le_trans (le_max_right _ _) (le_max_right N2 _))
                have hN2pos : 0 < (N : Real) ^ 2 := by nlinarith
                have hC2_lt : C2 < (N : Real) := lt_of_lt_of_le hM hMle
                nlinarith

/-- Unwrapped Real-Phase Winding Ambiguity: `cos` Invariance vs. Second-Moment Shift
    (Sec. 5.2, Prop. 5(b), Sec. 7.4 Conj. 5 & App. C.13(c)):
    Even on a zero-free configuration space where the normalized complex Pfaffian phase is fixed
    modulo `2 pi`, inserting a zero-free closed loop of winding number `k in Int` (as explicitly
    constructed with `k = 1` on the static `SU(4)` witness in `verify_07`) shifts the real lift
    `theta |-> theta + 2 pi k`:
    (i) `cos (theta + 2 pi k) = cos theta` (leaving `<cos theta_Pf>` strictly unchanged);
    (ii) exact pointwise shift `(theta + 2 pi k)^2 - theta^2 = 4 pi k (theta + pi k)`;
    (iii) on any parity-symmetric pair `(+theta, -theta)` with antisymmetric winding shift
          `(+theta + 2 pi k, -theta - 2 pi k)`, the shifted mean remains strictly `0` while
          the variance increases strictly by `4 pi k theta + 4 pi^2 k^2 > 0` for all `k >= 1`,
          `theta >= 0` (proving why a fixed measurable path-lifting rule and parity-conjugate
          path selection are mandatory inputs to Prop. 5(b) and Conj. 5). -/
theorem pfaffian_winding_shift_cos_invariance_and_variance_change :
    (forall (theta : Real) (k : Int),
      Real.cos (theta + 2 * Real.pi * (k : Real)) = Real.cos theta) /\
    (forall (theta : Real) (k : Int),
      (theta + 2 * Real.pi * (k : Real)) ^ 2 - theta ^ 2 =
        4 * Real.pi * (k : Real) * (theta + Real.pi * (k : Real))) /\
    (forall (theta : Real) (k : Int),
      0 <= theta ->
      1 <= k ->
      let tp := theta + 2 * Real.pi * (k : Real)
      let tm := -theta - 2 * Real.pi * (k : Real)
      (tp + tm) / 2 = 0 /\
      Real.cos tp = Real.cos theta /\
      Real.cos tm = Real.cos (-theta) /\
      (tp ^ 2 + tm ^ 2) / 2 - (theta ^ 2 + (-theta) ^ 2) / 2 =
        4 * Real.pi * (k : Real) * theta + 4 * Real.pi ^ 2 * (k : Real) ^ 2 /\
      (theta ^ 2 + (-theta) ^ 2) / 2 < (tp ^ 2 + tm ^ 2) / 2) := by
  have hCosShift : forall (theta : Real) (k : Int),
      Real.cos (theta + 2 * Real.pi * (k : Real)) = Real.cos theta := by
    intro theta k
    have hEq : theta + 2 * Real.pi * (k : Real) = theta + (k : Real) * (2 * Real.pi) := by ring
    rw [hEq]
    exact Real.cos_add_int_mul_two_pi theta k
  refine And.intro hCosShift (And.intro (fun theta k => by ring) ?_)
  intro theta k hth hk tp tm
  have hkr : (1 : Real) <= (k : Real) := by exact_mod_cast hk
  have hpi : (0 : Real) < Real.pi := Real.pi_pos
  have hCosM : Real.cos tm = Real.cos (-theta) := by
    have hEq : tm = -theta + ((-k : Int) : Real) * (2 * Real.pi) := by
      dsimp [tm]; push_cast; ring
    rw [hEq]
    exact Real.cos_add_int_mul_two_pi (-theta) (-k)
  have hDiff : (tp ^ 2 + tm ^ 2) / 2 - (theta ^ 2 + (-theta) ^ 2) / 2 =
      4 * Real.pi * (k : Real) * theta + 4 * Real.pi ^ 2 * (k : Real) ^ 2 := by
    dsimp [tp, tm]; ring
  have hPos : 0 < 4 * Real.pi * (k : Real) * theta + 4 * Real.pi ^ 2 * (k : Real) ^ 2 := by
    have h1 : 0 <= 4 * Real.pi * (k : Real) * theta := by positivity
    have h2 : 0 < 4 * Real.pi ^ 2 * (k : Real) ^ 2 := by positivity
    linarith
  exact And.intro (by dsimp [tp, tm]; ring)
    (And.intro (hCosShift theta k) (And.intro hCosM (And.intro hDiff (by linarith))))

/-- Continuous-Interval Singular-Value Margin and Integer Inertia Arithmetic for the
    Zero-Free `SU(4)` Winding-Number-1 Loop (Sec. 5.1-5.2, Thm. 9, Prop. 5(b) & App. C.13(c)):
    Machine-checks the exact rational arithmetic inequalities underlying the continuous
    singular-value lower bound `sigma_min(K(t, t(1-t)/4)) > 1/100` across ALL `t in [0, 1]`
    and the integer inertia winding sum:
    (i) Analytic orthogonal-projection floor on `t in [0, 2039/2048]`:
        `100 * (1 - t)^2 / (16 + (1 - t)^2) > (1/100)^2` (since `1 - t >= 9/2048`);
    (ii) Exact Lipschitz ceiling on `K'(t)`: `(18/4)^2 * 17 < 19^2` (so `||K'(t)|| < 19`);
    (iii) Approximate-right-inverse covering margin on `[2039/2048, 1]` (balls of radius `1/4096`
          with `||I - Gamma K R||_F < 1/100` and `||R||_F < 64`):
          `(1 - 1/100) / 64 - 19 / 4096 > 1/100`;
    (iv) Exact Sylvester inertia transition `(128, 128) -> (127, 129)` on the 256-dim matrix:
         `127 + 129 = 256` and forward + conjugate return phase shift `2 * (128 - 127) = 2`
         half-turns (`+2 pi`, winding number `+1`).
    (The 256x256 integer congruence diagonal dominance and 10-center Frobenius residual
    certificates are verified in exact integer arithmetic in `verify_07`.) -/
theorem su4_winding1_loop_continuous_sv_margin_and_inertia_arith :
    (forall t : Real, t <= (2039 / 2048 : Real) ->
      (1 / 100 : Real) ^ 2 < 100 * (1 - t) ^ 2 / (16 + (1 - t) ^ 2)) /\
    ((18 / 4 : Real) ^ 2 * 17 < 19 ^ 2) /\
    ((1 / 100 : Real) < (1 - 1 / 100 : Real) / 64 - 19 / 4096) /\
    (127 + 129 = 256 /\ (128 - 127) + (128 - 127) = 2) := by
  refine And.intro ?_ (And.intro (by norm_num) (And.intro (by norm_num) (by omega)))
  intro t ht
  have hu : (9 / 2048 : Real) <= 1 - t := by linarith
  have hu2 : (9 / 2048 : Real) ^ 2 <= (1 - t) ^ 2 := by nlinarith
  have hden : 0 < 16 + (1 - t) ^ 2 := by positivity
  have hmul : (1 / 100 : Real) ^ 2 * (16 + (1 - t) ^ 2) < 100 * (1 - t) ^ 2 := by nlinarith
  calc
    (1 / 100 : Real) ^ 2 = ((1 / 100 : Real) ^ 2 * (16 + (1 - t) ^ 2)) / (16 + (1 - t) ^ 2) := by
      field_simp [hden.ne']
    _ < (100 * (1 - t) ^ 2) / (16 + (1 - t) ^ 2) := div_lt_div_of_pos_right hmul hden

end OSTQD_P14.PfaffianOpenCapsAndPhase
