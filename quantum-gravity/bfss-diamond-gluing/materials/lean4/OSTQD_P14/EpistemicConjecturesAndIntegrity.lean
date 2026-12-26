module

public import Mathlib.Tactic
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import OSTQD_P14.GaloisMourreAndCascade

@[expose] public section

/-!
# OSTQD_P14.EpistemicConjecturesAndIntegrity

Machine-checked theorems for Section 7 (Epistemic Tier 4 Confidence-Stratified Physical
Conjectures: 4 Universal Single Cores + 4 Strictly Mutually Exclusive alpha vs beta
Branching Pairs, Simultaneous Realizability of All 4 Cores + All 16 Joint Branch
Combinations on Abstract Witness Families, Independent Strong P-1a Conditional Exclusion,
P-3a Bare vs Rational-Shell HSMI Dichotomy, Continuum Gluing Spatial/Petz Independence,
Explicit Intermediate Gray-Zone Non-Exhaustiveness Witnesses Across All 4 Pairs, and
Real Named-Node / Real-Edge 4-Tier Epistemic DAG Non-Contamination and Acyclicity Proof).

Epistemic hygiene:
- ZERO custom postulate declarations; all conjectures are explicit `Prop` structures.
- ZERO dummy repeated lists; the epistemic DAG operates on the actual 56 named claim nodes
  across 7 tier labels (`22` unconditional `Tier1Classical`, `5` `Tier1CondModel`,
  `2` `Tier2MicroATG`, `9` `Tier3MathBoundary`, `9` `Tier4PhysConjecture`,
  `3` `Tier4MetaConsistency`, `6` `SynthesisHub`) and all 113 directed dependency edges
  mirroring `verify_10_epistemic_4tier_branching_dag.py` 1-to-1.
-/

namespace OSTQD_P14.EpistemicConjecturesAndIntegrity

/-! ## Four Universal Single-Core Physical Conjectures (High-Confidence Tier 4) -/

/-- Core P-1a (single-variable bounded-support moment-sequence predicate):
    encodes the Carleman compact-support growth bound `|m(2k)| <= R^(2k)` guaranteeing
    Carleman determinacy of a FIXED single-variable moment sequence.
    Strictly distinct from thermodynamic KMS phase uniqueness (absence of phase coexistence
    across Banach-Alaoglu weak-* cluster points) and from unbounded canonical momentum /
    multi-matrix noncommutative word algebras (see Sec. 3.1 and Sec. 7.4). -/
structure P1aPlanarMomentsCore (m : Nat -> Real) (R : Real) : Prop where
  radius_pos : 0 < R
  moment_bound : forall k : Nat, abs (m (2 * k)) <= R ^ (2 * k)

/-- Core P-2_0: True asymptotic leading IMSY 10D black-0-brane low-temperature scaling
    `e(t) = c0 * t^(14/5) * (1 + o(1))` as `t -> 0+`: for EVERY relative tolerance `eps > 0`,
    there exists `tMax > 0` such that `|e(t) - c0 * t^(14/5)| <= eps * t^(14/5)` on `(0, tMax)`. -/
structure P20IMSYLeadCore (e : Real -> Real) (c0 : Real) : Prop where
  c0_pos : 0 < c0
  asymptotic_lead : forall eps : Real, 0 < eps ->
    exists tMax : Real, 0 < tMax /\
      forall t : Real, 0 < t -> t < tMax ->
        abs (e t - c0 * t ^ (14 / 5 : Real)) <= eps * t ^ (14 / 5 : Real)

/-- Core P-3b: Interacting free-probability ETH suppression of late-time connected 4-point OTOC. -/
structure P3bFreeETHCore (k4Free : Nat -> Real) (C : Real) : Prop where
  C_pos : 0 < C
  decay_bound : forall N : Nat, 2 <= N -> abs (k4Free N) <= C / ((N : Real) ^ 2)

/-- Core P-3c: Multi-step Pieri-76 Schur cascade + codimension >= 3 spinor A_2 ground-state regularity. -/
structure P3cCascadeA2Core (gap : Nat -> Real) (gMin : Real) : Prop where
  gMin_pos : 0 < gMin
  uniform_gap : forall N : Nat, 2 <= N -> gMin <= gap N

/-- Concrete non-vacuity model witnesses for all four high-confidence reduced scalar single-core
    predicates (explicitly abstract scalar witnesses; `741 / 100` is a positive rational surrogate
    distinct from exact `c_IMSY`, proving logical non-vacuity rather than a BFSS state construction). -/
theorem tier4_four_single_cores_nonvacuous :
    (exists m R, P1aPlanarMomentsCore m R) /\
      (exists e c0, P20IMSYLeadCore e c0) /\
      (exists k4 C, P3bFreeETHCore k4 C) /\
      (exists g gMin, P3cCascadeA2Core g gMin) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))
  . refine Exists.intro (fun _ => 1) (Exists.intro 1 (P1aPlanarMomentsCore.mk (by norm_num) ?_))
    intro k; simp
  . refine Exists.intro (fun t => (741 / 100 : Real) * t ^ (14 / 5 : Real))
      (Exists.intro (741 / 100) (P20IMSYLeadCore.mk (by norm_num) ?_))
    intro eps heps
    refine Exists.intro 1 (And.intro (by norm_num) ?_)
    intro t ht _
    simp only [sub_self, abs_zero]
    have : 0 <= t ^ (14 / 5 : Real) := Real.rpow_nonneg (le_of_lt ht) _
    nlinarith
  . refine Exists.intro (fun N => 1 / ((N : Real) ^ 2))
      (Exists.intro 1 (P3bFreeETHCore.mk (by norm_num) ?_))
    intro N _
    have hpos : 0 <= (1 : Real) / ((N : Real) ^ 2) := by positivity
    rw [abs_of_nonneg hpos]
  . exact Exists.intro (fun _ => 1) (Exists.intro 1 (P3cCascadeA2Core.mk (by norm_num) (fun _ _ => le_rfl)))

/-! ## Four Strictly Mutually Exclusive Branching Pairs (alpha vs beta) -/

/-- Pair 1 (P-1b, Branch alpha): Uniform phase-quenched concentration gives an O(1) positive
    average Pfaffian cosine `<cos theta_Pf> >= c0 > 0` for all sufficiently large `N >= N1`. -/
structure P1bAlphaHyp (avgCos : Nat -> Real) (c0 : Real) (N1 : Nat) : Prop where
  c0_pos : 0 < c0
  uniform_floor : forall N : Nat, N1 <= N -> c0 <= avgCos N

/-- Pair 1 (P-1b, Branch beta): Severe sign problem with exponential `N^2` decay
    `avgCos N <= C_b * exp(-c_s * N^2)` for all sufficiently large `N >= N2`. -/
structure P1bBetaHyp (avgCos : Nat -> Real) (Cb cs : Real) (N2 : Nat) : Prop where
  Cb_pos : 0 < Cb
  cs_pos : 0 < cs
  exp_n2_decay : forall N : Nat, N2 <= N -> avgCos N <= Cb * Real.exp (-cs * ((N : Real) ^ 2))

/-- Pair 1 Strict Mutual Exclusion & Intermediate Gray-Zone Honest Disclosure:
    (a) No sequence `avgCos : Nat -> Real` can simultaneously satisfy `P1bAlphaHyp` and `P1bBetaHyp`;
    (b) The sub-exponential intermediate sequence `f_gray N = exp(-0.3 * N)` belongs to NEITHER
        branch (honestly exposing the unexcluded sub-exponential gray zone). -/
theorem p1b_mutual_exclusion_and_gray_zone :
    (forall avgCos c0 Cb cs N1 N2,
      Not (P1bAlphaHyp avgCos c0 N1 /\ P1bBetaHyp avgCos Cb cs N2)) /\
    (forall c0 N1, Not (P1bAlphaHyp (fun N => Real.exp (-(3 / 10 : Real) * (N : Real))) c0 N1)) /\
    (forall Cb cs N2, Not (P1bBetaHyp (fun N => Real.exp (-(3 / 10 : Real) * (N : Real))) Cb cs N2)) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  . intro avgCos c0 Cb cs N1 N2 hBoth
    cases hBoth with
    | intro hA hB =>
        cases exists_nat_gt (Cb / (c0 * cs)) with
        | intro M hM =>
            let N : Nat := max (max N1 N2) (max M 1)
            have hN1 : N1 <= N := le_trans (le_max_left _ _) (le_max_left _ _)
            have hN2 : N2 <= N := le_trans (le_max_right _ _) (le_max_left _ _)
            have hNM : M <= N := le_trans (le_max_left _ _) (le_max_right _ _)
            have hNpos : 1 <= N := le_trans (le_max_right _ _) (le_max_right _ _)
            have h1 := hA.uniform_floor N hN1
            have h2 := hB.exp_n2_decay N hN2
            have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hNpos
            have hNsq_ge_N : (N : Real) <= (N : Real) ^ 2 := by nlinarith
            have hMr : (M : Real) <= (N : Real) := by exact_mod_cast hNM
            have hprod_pos : 0 < c0 * cs := mul_pos hA.c0_pos hB.cs_pos
            have hCb_lt : Cb < (M : Real) * (c0 * cs) := by
              have hmul := mul_lt_mul_of_pos_right hM hprod_pos
              have hl : Cb / (c0 * cs) * (c0 * cs) = Cb := by
                field_simp [hA.c0_pos.ne', hB.cs_pos.ne']
              linarith
            have hCb_lt_N2 : Cb < c0 * (cs * ((N : Real) ^ 2)) := by
              have hstep : (M : Real) * (c0 * cs) <= (N : Real) ^ 2 * (c0 * cs) := by
                nlinarith [hprod_pos]
              linarith
            have hexp_ge : 1 + cs * ((N : Real) ^ 2) <= Real.exp (cs * ((N : Real) ^ 2)) := by
              linarith [Real.add_one_le_exp (cs * ((N : Real) ^ 2))]
            have hexp_pos : 0 < Real.exp (cs * ((N : Real) ^ 2)) := Real.exp_pos _
            have hCb_lt_exp : Cb < c0 * Real.exp (cs * ((N : Real) ^ 2)) := by
              nlinarith [hA.c0_pos]
            have hcancel : Real.exp (-cs * ((N : Real) ^ 2)) * Real.exp (cs * ((N : Real) ^ 2)) = 1 := by
              rw [<- Real.exp_add]
              have : -cs * ((N : Real) ^ 2) + cs * ((N : Real) ^ 2) = 0 := by ring
              rw [this, Real.exp_zero]
            have hcomb : c0 * Real.exp (cs * ((N : Real) ^ 2)) <= Cb := by
              have hmul := mul_le_mul_of_nonneg_right (le_trans h1 h2) hexp_pos.le
              have hr : Cb * Real.exp (-cs * ((N : Real) ^ 2)) * Real.exp (cs * ((N : Real) ^ 2)) = Cb := by
                rw [mul_assoc, hcancel, mul_one]
              linarith
            linarith
  . intro c0 N1 hA
    cases exists_nat_gt (1 / (c0 * (3 / 10 : Real))) with
    | intro M hM =>
        let N : Nat := max N1 M
        have h1 := hA.uniform_floor N (le_max_left _ _)
        have hMr : (M : Real) <= (N : Real) := by exact_mod_cast (le_max_right N1 M)
        have hprod_pos : 0 < c0 * (3 / 10 : Real) := mul_pos hA.c0_pos (by norm_num)
        have h1_lt : 1 < (M : Real) * (c0 * (3 / 10 : Real)) := by
          have hmul := mul_lt_mul_of_pos_right hM hprod_pos
          have hl : 1 / (c0 * (3 / 10 : Real)) * (c0 * (3 / 10 : Real)) = 1 := by
            field_simp [hA.c0_pos.ne']
          linarith
        have hexp_ge : 1 + (3 / 10 : Real) * (N : Real) <= Real.exp ((3 / 10 : Real) * (N : Real)) := by
          linarith [Real.add_one_le_exp ((3 / 10 : Real) * (N : Real))]
        have hexp_pos : 0 < Real.exp ((3 / 10 : Real) * (N : Real)) := Real.exp_pos _
        have h1_lt_exp : 1 < c0 * Real.exp ((3 / 10 : Real) * (N : Real)) := by
          nlinarith [hA.c0_pos]
        have hcancel : Real.exp (-(3 / 10 : Real) * (N : Real)) * Real.exp ((3 / 10 : Real) * (N : Real)) = 1 := by
          rw [<- Real.exp_add]
          have : -(3 / 10 : Real) * (N : Real) + (3 / 10 : Real) * (N : Real) = 0 := by ring
          rw [this, Real.exp_zero]
        have hcomb : c0 * Real.exp ((3 / 10 : Real) * (N : Real)) <= 1 := by
          have hmul := mul_le_mul_of_nonneg_right h1 hexp_pos.le
          linarith
        linarith
  . intro Cb cs N2 hB
    cases exists_nat_gt ((Cb + 1 + (3 / 10 : Real)) / cs) with
    | intro M hM =>
        let N : Nat := max N2 (max M 1)
        have h1 := hB.exp_n2_decay N (le_max_left _ _)
        have hNM : (M : Real) <= (N : Real) := by
          exact_mod_cast (le_trans (le_max_left _ _) (le_max_right N2 _))
        have hN1 : (1 : Real) <= (N : Real) := by
          exact_mod_cast (le_trans (le_max_right _ _) (le_max_right N2 _))
        have hcsN : Cb + 1 + (3 / 10 : Real) < cs * (N : Real) := by
          have hmul := mul_lt_mul_of_pos_right hM hB.cs_pos
          have hl : (Cb + 1 + (3 / 10 : Real)) / cs * cs = Cb + 1 + (3 / 10 : Real) := by
            field_simp [hB.cs_pos.ne']
          nlinarith [hB.cs_pos]
        have hdiff_gt : Cb < cs * ((N : Real) ^ 2) - (3 / 10 : Real) * (N : Real) := by
          have hfac : cs * ((N : Real) ^ 2) - (3 / 10 : Real) * (N : Real) =
              (N : Real) * (cs * (N : Real) - (3 / 10 : Real)) := by ring
          rw [hfac]
          have hinner : Cb + 1 < cs * (N : Real) - (3 / 10 : Real) := by linarith
          nlinarith [hB.Cb_pos]
        have hexp_gt : Cb < Real.exp (cs * ((N : Real) ^ 2) - (3 / 10 : Real) * (N : Real)) := by
          have hge := Real.add_one_le_exp (cs * ((N : Real) ^ 2) - (3 / 10 : Real) * (N : Real))
          linarith
        have hmul_pos : 0 < Real.exp (cs * ((N : Real) ^ 2)) := Real.exp_pos _
        have hprod : Real.exp (-(3 / 10 : Real) * (N : Real)) * Real.exp (cs * ((N : Real) ^ 2)) =
            Real.exp (cs * ((N : Real) ^ 2) - (3 / 10 : Real) * (N : Real)) := by
          rw [<- Real.exp_add]; congr 1; ring
        have h1_mul := mul_le_mul_of_nonneg_right h1 (le_of_lt hmul_pos)
        have hcancel : Cb * Real.exp (-cs * ((N : Real) ^ 2)) * Real.exp (cs * ((N : Real) ^ 2)) = Cb := by
          rw [mul_assoc, <- Real.exp_add]
          have : -cs * ((N : Real) ^ 2) + cs * ((N : Real) ^ 2) = 0 := by ring
          rw [this, Real.exp_zero, mul_one]
        rw [hprod, hcancel] at h1_mul
        linarith

/-- Pair 2 (P-2, Branch alpha): Smooth 10D SUGRA next-order alpha'^3 R^4 window with
    NNLO alpha'^5 D^4 R^4 remainder: `|e(t) - e_lead(t) - c1 * t^(23/5)| <= C2 * t^(29/5)`
    on `(0, t1)`. -/
structure P2AlphaHyp (e eLead : Real -> Real) (c1 C2 t1 : Real) : Prop where
  C2_pos : 0 < C2
  t1_pos : 0 < t1
  smooth_nlo : forall t : Real, 0 < t -> t < t1 ->
    abs (e t - eLead t - c1 * t ^ (23 / 5 : Real)) <= C2 * t ^ (29 / 5 : Real)

/-- Pair 2 (P-2, Branch beta): Non-analytic fractional-deconfinement / core-repulsion
    deviation at an intermediate sub-NLO exponent `p in (14/5, 23/5)`:
    `|e(t) - e_lead(t)| >= delta0 * t^p` on `(0, t2)`.
    Because `p > 14/5`, this branch is simultaneously compatible with the leading IMSY core
    `P-2_0` (`e(t) = c0 * t^(14/5) * (1 + o(1))`) on the SAME energy function `e(t)`, while
    strictly contradicting the smooth `c1 * t^(23/5) + O(t^(29/5))` NLO branch `P-2(alpha)`. -/
structure P2BetaHyp (e eLead : Real -> Real) (p delta0 t2 : Real) : Prop where
  p_gt_lead : (14 / 5 : Real) < p
  p_lt_nlo : p < (23 / 5 : Real)
  delta0_pos : 0 < delta0
  t2_pos : 0 < t2
  nonanalytic_floor : forall t : Real, 0 < t -> t < t2 ->
    delta0 * t ^ p <= abs (e t - eLead t)

/-- Pair 2 Strict Mutual Exclusion and Intermediate Gray-Zone Disclosure:
    (a) No energy curve `e` can satisfy both `P2AlphaHyp` and `P2BetaHyp`;
    (b) The logarithmically enhanced NLO curve `e_gray(t) = e_lead(t) + t^(23/5) * |log t|`
        belongs to NEITHER branch (`P-2(alpha)` nor `P-2(beta)`), exposing the intermediate
        gray zone between `c1 * t^(23/5) + O(t^(29/5))` and power-law `Omega(t^p)` (`p < 23/5`);
    (c) For `e_lead(t) = c0 * t^(14/5)` (`c0 > 0`), `e_gray` directly satisfies the leading
        IMSY core `P20IMSYLeadCore e_gray c0` (since `t^(9/5) * |log t| -> 0` as `t -> 0+`). -/
theorem p2_mutual_exclusion_and_gray_zone :
    (forall e eLead c1 C2 t1 p delta0 t2,
      Not (P2AlphaHyp e eLead c1 C2 t1 /\ P2BetaHyp e eLead p delta0 t2)) /\
    (forall eLead : Real -> Real,
      let eGray : Real -> Real := fun t => eLead t + t ^ (23 / 5 : Real) * abs (Real.log t)
      (forall c1 C2 t1, Not (P2AlphaHyp eGray eLead c1 C2 t1)) /\
      (forall p delta0 t2, Not (P2BetaHyp eGray eLead p delta0 t2))) /\
    (forall c0 : Real, 0 < c0 ->
      P20IMSYLeadCore
        (fun t => c0 * t ^ (14 / 5 : Real) + t ^ (23 / 5 : Real) * abs (Real.log t)) c0) := by
  have hAlphaBound : forall (e eLead : Real -> Real) (c1 C2 t1 : Real),
      P2AlphaHyp e eLead c1 C2 t1 ->
      forall t : Real, 0 < t -> t < min t1 1 ->
        abs (e t - eLead t) <= (abs c1 + C2) * t ^ (23 / 5 : Real) := by
    intro e eLead c1 C2 t1 hA t ht hlt
    have ht_lt_t1 : t < t1 := lt_of_lt_of_le hlt (min_le_left _ _)
    have ht_lt_1 : t < 1 := lt_of_lt_of_le hlt (min_le_right _ _)
    have hrem := hA.smooth_nlo t ht ht_lt_t1
    have htri : abs (e t - eLead t) <=
        abs (e t - eLead t - c1 * t ^ (23 / 5 : Real)) + abs (c1 * t ^ (23 / 5 : Real)) := by
      have hid : e t - eLead t = (e t - eLead t - c1 * t ^ (23 / 5 : Real)) + c1 * t ^ (23 / 5 : Real) := by
        ring
      conv_lhs => rw [hid]
      exact abs_add_le _ _
    have ht23_pos : 0 <= t ^ (23 / 5 : Real) := Real.rpow_nonneg (le_of_lt ht) _
    have habs_c1 : abs (c1 * t ^ (23 / 5 : Real)) = abs c1 * t ^ (23 / 5 : Real) := by
      rw [abs_mul, abs_of_nonneg ht23_pos]
    have hpow_le : t ^ (29 / 5 : Real) <= t ^ (23 / 5 : Real) :=
      Real.rpow_le_rpow_of_exponent_ge ht (le_of_lt ht_lt_1) (by norm_num)
    have hC2_le : C2 * t ^ (29 / 5 : Real) <= C2 * t ^ (23 / 5 : Real) :=
      mul_le_mul_of_nonneg_left hpow_le (le_of_lt hA.C2_pos)
    linarith
  refine And.intro ?_ (And.intro ?_ ?_)
  . intro e eLead c1 C2 t1 p delta0 t2 hBoth
    cases hBoth with
    | intro hA hB =>
        set C1 : Real := abs c1 + C2
        have hC1_pos : 0 < C1 := by
          dsimp [C1]
          linarith [abs_nonneg c1, hA.C2_pos]
        set gap : Real := (23 / 5 : Real) - p
        have hgap_pos : 0 < gap := by dsimp [gap]; linarith [hB.p_lt_nlo]
        set r0 : Real := min (1 / 2 : Real) ((delta0 / (2 * C1)) ^ (1 / gap))
        have hr0_pos : 0 < r0 := by
          have h1 : 0 < delta0 / (2 * C1) := div_pos hB.delta0_pos (by linarith)
          have h2 : 0 < (delta0 / (2 * C1)) ^ (1 / gap) := Real.rpow_pos_of_pos h1 _
          exact lt_min (by norm_num) h2
        set t0 : Real := min (min (min t1 1 / 2) (t2 / 2)) r0
        have ht1'_pos : 0 < min t1 1 := lt_min hA.t1_pos (by norm_num)
        have ht0_pos : 0 < t0 :=
          lt_min (lt_min (by linarith) (by linarith [hB.t2_pos])) hr0_pos
        have ht0_lt_t1' : t0 < min t1 1 :=
          lt_of_le_of_lt (le_trans (min_le_left _ _) (min_le_left _ _)) (by linarith)
        have ht0_lt_t2 : t0 < t2 :=
          lt_of_le_of_lt (le_trans (min_le_left _ _) (min_le_right _ _)) (by linarith [hB.t2_pos])
        have ht0_le_r0 : t0 <= (delta0 / (2 * C1)) ^ (1 / gap) :=
          le_trans (min_le_right _ _) (min_le_right _ _)
        have h1 := hAlphaBound e eLead c1 C2 t1 hA t0 ht0_pos ht0_lt_t1'
        have h2 := hB.nonanalytic_floor t0 ht0_pos ht0_lt_t2
        have hpow_gap : t0 ^ gap <= delta0 / (2 * C1) := by
          have hle := Real.rpow_le_rpow (le_of_lt ht0_pos) ht0_le_r0 (le_of_lt hgap_pos)
          have hbase_nn : 0 <= delta0 / (2 * C1) :=
            le_of_lt (div_pos hB.delta0_pos (by linarith))
          rw [<- Real.rpow_mul hbase_nn] at hle
          have hinv : (1 / gap) * gap = 1 := by field_simp [hgap_pos.ne']
          rw [hinv, Real.rpow_one] at hle
          exact hle
        have hsplit : t0 ^ (23 / 5 : Real) = t0 ^ p * t0 ^ gap := by
          rw [<- Real.rpow_add ht0_pos]
          congr 1; dsimp [gap]; ring
        have ht0p_pos : 0 < t0 ^ p := Real.rpow_pos_of_pos ht0_pos p
        have hC1_bound : C1 * t0 ^ (23 / 5 : Real) <= (delta0 / 2) * t0 ^ p := by
          rw [hsplit]
          have hmul := mul_le_mul_of_nonneg_left hpow_gap (mul_nonneg (le_of_lt hC1_pos) (le_of_lt ht0p_pos))
          have hl : C1 * t0 ^ p * t0 ^ gap = C1 * (t0 ^ p * t0 ^ gap) := by ring
          have hr : C1 * t0 ^ p * (delta0 / (2 * C1)) = (delta0 / 2) * t0 ^ p := by
            field_simp [hC1_pos.ne']
          linarith
        have hlt_strict : (delta0 / 2) * t0 ^ p < delta0 * t0 ^ p := by
          nlinarith [hB.delta0_pos, ht0p_pos]
        dsimp [C1] at hC1_bound
        linarith
  . intro eLead
    dsimp only
    constructor
    . intro c1 C2 t1 hA
      set C1 : Real := abs c1 + C2
      have hC1_pos : 0 < C1 := by
        dsimp [C1]
        linarith [abs_nonneg c1, hA.C2_pos]
      have ht1'_pos : 0 < min t1 1 := lt_min hA.t1_pos (by norm_num)
      set t0 : Real := min (min (min t1 1 / 2) (1 / 2)) (Real.exp (-(C1 + 1)))
      have ht0_pos : 0 < t0 :=
        lt_min (lt_min (by linarith) (by norm_num)) (Real.exp_pos _)
      have ht0_lt_t1' : t0 < min t1 1 :=
        lt_of_le_of_lt (le_trans (min_le_left _ _) (min_le_left _ _)) (by linarith)
      have ht0_le_half : t0 <= 1 / 2 := le_trans (min_le_left _ _) (min_le_right _ _)
      have ht0_le_exp : t0 <= Real.exp (-(C1 + 1)) := min_le_right _ _
      have hlog_neg : Real.log t0 < 0 := Real.log_neg ht0_pos (by linarith)
      have hlog_le : Real.log t0 <= -(C1 + 1) := by
        have h1 := Real.log_le_log ht0_pos ht0_le_exp
        rwa [Real.log_exp] at h1
      have hneg_log : C1 + 1 <= -Real.log t0 := by linarith
      have hbound := hAlphaBound _ eLead c1 C2 t1 hA t0 ht0_pos ht0_lt_t1'
      have hdiff : eLead t0 + t0 ^ (23 / 5 : Real) * abs (Real.log t0) - eLead t0 =
          t0 ^ (23 / 5 : Real) * (-Real.log t0) := by
        rw [abs_of_neg hlog_neg]; ring
      rw [hdiff] at hbound
      have ht0pow_pos : 0 < t0 ^ (23 / 5 : Real) := Real.rpow_pos_of_pos ht0_pos _
      have hnn : 0 <= t0 ^ (23 / 5 : Real) * (-Real.log t0) := by nlinarith
      rw [abs_of_nonneg hnn] at hbound
      dsimp [C1] at hneg_log
      nlinarith
    . intro p delta0 t2 hB
      set gap : Real := (23 / 5 : Real) - p
      have hgap_pos : 0 < gap := by dsimp [gap]; linarith [hB.p_lt_nlo]
      set halfGap : Real := gap / 2
      have hhg_pos : 0 < halfGap := by dsimp [halfGap]; linarith
      set r1 : Real := (delta0 * halfGap / 2) ^ (1 / halfGap)
      have hr1_pos : 0 < r1 :=
        Real.rpow_pos_of_pos (by positivity [hB.delta0_pos, hhg_pos]) _
      set t0 : Real := min (min (t2 / 2) (1 / 2)) r1
      have ht0_pos : 0 < t0 :=
        lt_min (lt_min (by linarith [hB.t2_pos]) (by norm_num)) hr1_pos
      have ht0_lt_t2 : t0 < t2 :=
        lt_of_le_of_lt (le_trans (min_le_left _ _) (min_le_left _ _)) (by linarith [hB.t2_pos])
      have ht0_le_half : t0 <= 1 / 2 := le_trans (min_le_left _ _) (min_le_right _ _)
      have ht0_le_r1 : t0 <= r1 := min_le_right _ _
      have hlog_neg : Real.log t0 < 0 := Real.log_neg ht0_pos (by linarith)
      have hbound := hB.nonanalytic_floor t0 ht0_pos ht0_lt_t2
      have hdiff : eLead t0 + t0 ^ (23 / 5 : Real) * abs (Real.log t0) - eLead t0 =
          t0 ^ (23 / 5 : Real) * (-Real.log t0) := by
        rw [abs_of_neg hlog_neg]; ring
      rw [hdiff] at hbound
      have ht0pow_pos : 0 < t0 ^ (23 / 5 : Real) := Real.rpow_pos_of_pos ht0_pos _
      rw [abs_of_nonneg (mul_nonneg (le_of_lt ht0pow_pos) (by linarith))] at hbound
      -- Use log u <= u for u = t0^(-halfGap) > 0: -halfGap * log t0 = log(t0^(-halfGap)) <= t0^(-halfGap)
      have hu_pos : 0 < t0 ^ (-halfGap) := Real.rpow_pos_of_pos ht0_pos _
      have hlog_u : Real.log (t0 ^ (-halfGap)) <= t0 ^ (-halfGap) := by
        have h1 := Real.log_le_sub_one_of_pos hu_pos
        linarith
      have hlog_pow : Real.log (t0 ^ (-halfGap)) = (-halfGap) * Real.log t0 :=
        Real.log_rpow ht0_pos (-halfGap)
      have hneg_log_ub : -Real.log t0 <= (1 / halfGap) * t0 ^ (-halfGap) := by
        rw [hlog_pow] at hlog_u
        have hmul := mul_le_mul_of_nonneg_left hlog_u (one_div_pos.mpr hhg_pos).le
        have hl : (1 / halfGap) * ((-halfGap) * Real.log t0) = -Real.log t0 := by
          field_simp [hhg_pos.ne']
        linarith
      have ht0_hg : t0 ^ halfGap <= delta0 * halfGap / 2 := by
        have h1 := Real.rpow_le_rpow (le_of_lt ht0_pos) ht0_le_r1 (le_of_lt hhg_pos)
        dsimp [r1] at h1
        have hb_nn : 0 <= delta0 * halfGap / 2 := by positivity [hB.delta0_pos, hhg_pos]
        rw [<- Real.rpow_mul hb_nn] at h1
        have hinv : (1 / halfGap) * halfGap = 1 := by field_simp [hhg_pos.ne']
        rw [hinv, Real.rpow_one] at h1
        exact h1
      have hsplit : t0 ^ (23 / 5 : Real) * t0 ^ (-halfGap) = t0 ^ p * t0 ^ halfGap := by
        rw [<- Real.rpow_add ht0_pos, <- Real.rpow_add ht0_pos]
        congr 1; dsimp [halfGap, gap]; ring
      have ht0p_pos : 0 < t0 ^ p := Real.rpow_pos_of_pos ht0_pos p
      have hupper : t0 ^ (23 / 5 : Real) * (-Real.log t0) <= (delta0 / 2) * t0 ^ p := by
        calc
          t0 ^ (23 / 5 : Real) * (-Real.log t0)
              <= t0 ^ (23 / 5 : Real) * ((1 / halfGap) * t0 ^ (-halfGap)) :=
                mul_le_mul_of_nonneg_left hneg_log_ub (le_of_lt ht0pow_pos)
          _ = (1 / halfGap) * (t0 ^ (23 / 5 : Real) * t0 ^ (-halfGap)) := by ring
          _ = (1 / halfGap) * (t0 ^ p * t0 ^ halfGap) := by rw [hsplit]
          _ <= (1 / halfGap) * (t0 ^ p * (delta0 * halfGap / 2)) := by
                have hfac : 0 <= (1 / halfGap) * t0 ^ p := by positivity [hhg_pos, ht0p_pos]
                have hmul := mul_le_mul_of_nonneg_left ht0_hg hfac
                linarith
          _ = (delta0 / 2) * t0 ^ p := by field_simp [hhg_pos.ne']
      nlinarith [hB.delta0_pos, ht0p_pos]
  . intro c0 hc0
    refine P20IMSYLeadCore.mk hc0 ?_
    intro eps heps
    set tMax : Real := min (1 / 2 : Real) (((9 / 10 : Real) * eps) ^ ((10 / 9 : Real)))
    have htMax_pos : 0 < tMax :=
      lt_min (by norm_num) (Real.rpow_pos_of_pos (by positivity) _)
    refine Exists.intro tMax (And.intro htMax_pos ?_)
    intro t ht ht_lt
    have ht_lt_half : t < 1 / 2 := lt_of_lt_of_le ht_lt (min_le_left _ _)
    have ht_lt_r : t < ((9 / 10 : Real) * eps) ^ ((10 / 9 : Real)) :=
      lt_of_lt_of_le ht_lt (min_le_right _ _)
    have hlog_neg : Real.log t < 0 := Real.log_neg ht (by linarith)
    have hdiff :
        c0 * t ^ (14 / 5 : Real) + t ^ (23 / 5 : Real) * abs (Real.log t) -
          c0 * t ^ (14 / 5 : Real) = t ^ (23 / 5 : Real) * (-Real.log t) := by
      rw [abs_of_neg hlog_neg]; ring
    rw [hdiff]
    have ht23_pos : 0 < t ^ (23 / 5 : Real) := Real.rpow_pos_of_pos ht _
    have hnn : 0 <= t ^ (23 / 5 : Real) * (-Real.log t) :=
      mul_nonneg (le_of_lt ht23_pos) (by linarith)
    rw [abs_of_nonneg hnn]
    have hu_pos : 0 < t ^ (-(9 / 10 : Real)) := Real.rpow_pos_of_pos ht _
    have hlog_u : Real.log (t ^ (-(9 / 10 : Real))) <= t ^ (-(9 / 10 : Real)) := by
      linarith [Real.log_le_sub_one_of_pos hu_pos]
    have hlog_pow : Real.log (t ^ (-(9 / 10 : Real))) = (-(9 / 10 : Real)) * Real.log t :=
      Real.log_rpow ht (-(9 / 10 : Real))
    have hneg_log_ub : -Real.log t <= (10 / 9 : Real) * t ^ (-(9 / 10 : Real)) := by
      rw [hlog_pow] at hlog_u
      linarith
    have ht910_le : t ^ (9 / 10 : Real) <= (9 / 10 : Real) * eps := by
      have h1 := Real.rpow_le_rpow (le_of_lt ht) (le_of_lt ht_lt_r) (by norm_num : (0 : Real) <= 9 / 10)
      have hb_nn : 0 <= (9 / 10 : Real) * eps := by positivity
      rw [<- Real.rpow_mul hb_nn] at h1
      have hprod : (10 / 9 : Real) * (9 / 10 : Real) = 1 := by norm_num
      rw [hprod, Real.rpow_one] at h1
      exact h1
    have hsplit : t ^ (23 / 5 : Real) * t ^ (-(9 / 10 : Real)) =
        t ^ (14 / 5 : Real) * t ^ (9 / 10 : Real) := by
      rw [<- Real.rpow_add ht, <- Real.rpow_add ht]
      congr 1; norm_num
    have ht14_pos : 0 < t ^ (14 / 5 : Real) := Real.rpow_pos_of_pos ht _
    calc
      t ^ (23 / 5 : Real) * (-Real.log t)
          <= t ^ (23 / 5 : Real) * ((10 / 9 : Real) * t ^ (-(9 / 10 : Real))) :=
            mul_le_mul_of_nonneg_left hneg_log_ub (le_of_lt ht23_pos)
      _ = (10 / 9 : Real) * (t ^ (23 / 5 : Real) * t ^ (-(9 / 10 : Real))) := by ring
      _ = (10 / 9 : Real) * (t ^ (14 / 5 : Real) * t ^ (9 / 10 : Real)) := by rw [hsplit]
      _ <= (10 / 9 : Real) * (t ^ (14 / 5 : Real) * ((9 / 10 : Real) * eps)) := by
            have hfac : 0 <= (10 / 9 : Real) * t ^ (14 / 5 : Real) := by positivity
            have hmul := mul_le_mul_of_nonneg_left ht910_le hfac
            linarith
      _ = eps * t ^ (14 / 5 : Real) := by ring

/-- Pair 3 (P-3a, Branch alpha): Reduced scalar predicate encoding the superlinear combinatorial
    LP corridor `1 < deltaBare <= 4/3` TOGETHER WITH the separate analytic Krein-Szego finiteness
    proposition `bareJFinite : Prop` (`J(S_sym) > -infinity`). By the monotone determinate
    counterexample, Nevanlinna indeterminacy, and the same-Jacobi same-tail local-log-integrability
    counterexample (Sec. 4.2, Thm. 8(b) & App. C.11), `b_n ~ n^deltaBare` alone does NOT imply
    `bareJFinite`, while stretched-exponential tail matching (`gammaBare = 1 / deltaBare`) plus
    all-compact-interval local log-integrability is one sufficient analytic route (not necessary). -/
structure P3aAlphaHyp (deltaBare : Real) (bareJFinite : Prop) : Prop where
  superlinear : 1 < deltaBare
  planar_lp_upper : deltaBare <= 4 / 3
  bare_j_finite : bareJFinite

/-- Pair 3 (P-3a, Branch beta): Bare Lanczos growth saturates the linear boundary
    `deltaBare = 1` (forcing bare `J(S_sym) = -infinity` unconditionally via return-path
    exponential moments), paired with the separate analytic Krein-Szego finiteness proposition
    `bandJFinite : Prop` (`J(S_sym^band) > -infinity`) for the bounded shifted horizon band
    resolvent shell `F_{r_0, a}^{band}`. -/
structure P3aBetaHyp (deltaBare : Real) (bandJFinite : Prop) : Prop where
  linear_boundary : deltaBare = 1
  band_j_finite : bandJFinite

/-- Pair 3 Strict Mutual Exclusion, Analytic Sufficient-Tail Route, and Gray-Zone Disclosure:
    (a) `P3aAlphaHyp` and `P3aBetaHyp` are strictly mutually exclusive for ALL `jBare, jBand : Prop`;
    (b) Sufficient stretched-exponential + local-log-integrability route for Branch alpha:
        given any analytic bridge `(gammaBare < 1 /\ localLogInt -> jBare)`, any `1 < d <= 4/3`
        with `gammaBare = 1 / d` and `localLogInt` yields `3/4 <= gammaBare < 1` AND `P3aAlphaHyp d jBare`;
    (c) Sufficient stretched-exponential + local-log-integrability route for Branch beta:
        given any analytic bridge `(0 < gammaRat < 1 /\ bandLocalLogInt -> jBand)`, `d = 1`
        yields `1 / d = 1` AND `P3aBetaHyp 1 jBand`;
    (d) Berg-Szwarc & same-tail local-log negative controls: failing `bareJFinite` (`False`, e.g.
        Gaussian Pick `phi_2` or the same-tail `C_c^inf` local-log counterexample) rejects
        `P3aAlphaHyp (5/4) False`, and failing `bandJFinite` (`False`) rejects `P3aBetaHyp 1 False`;
    (e) Sublinear gray zone `deltaBare = 1/2` belongs to NEITHER branch for ANY `jBare, jBand : Prop`. -/
theorem p3a_mutual_exclusion_and_hsmi_dichotomy :
    (forall d (jBare jBand : Prop), Not (P3aAlphaHyp d jBare /\ P3aBetaHyp d jBand)) /\
      (forall d gammaBare (localLogInt jBare : Prop),
        1 < d -> d <= 4 / 3 -> gammaBare = 1 / d -> localLogInt ->
        (gammaBare < 1 /\ localLogInt -> jBare) ->
        (3 / 4 : Real) <= gammaBare /\ gammaBare < 1 /\ P3aAlphaHyp d jBare) /\
      (forall gammaRat (bandLocalLogInt jBand : Prop),
        0 < gammaRat -> gammaRat < 1 -> bandLocalLogInt ->
        (0 < gammaRat /\ gammaRat < 1 /\ bandLocalLogInt -> jBand) ->
        (1 / (1 : Real) = 1) /\ P3aBetaHyp 1 jBand) /\
      (Not (P3aAlphaHyp (5 / 4) False) /\ Not (P3aBetaHyp 1 False)) /\
      ((forall jBare : Prop, Not (P3aAlphaHyp (1 / 2) jBare)) /\
        forall jBand : Prop, Not (P3aBetaHyp (1 / 2) jBand)) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))
  . intro d jBare jBand hBoth
    cases hBoth with
    | intro hA hB => linarith [hA.superlinear, hB.linear_boundary]
  . intro d gammaBare localLogInt jBare hd1 hd43 hgam hLoc hBridge
    have hd_pos : 0 < d := by linarith
    have hlb : (3 / 4 : Real) <= 1 / d := by
      have hdiv := mul_le_mul_of_nonneg_right hd43 (one_div_pos.mpr (by linarith : 0 < (4 / 3 : Real) * d)).le
      have hl : d * (1 / ((4 / 3 : Real) * d)) = 3 / 4 := by field_simp [hd_pos.ne']
      have hr : (4 / 3 : Real) * (1 / ((4 / 3 : Real) * d)) = 1 / d := by field_simp [hd_pos.ne']
      linarith
    have hub : 1 / d < 1 := (div_lt_one hd_pos).mpr hd1
    have hgam_lb : (3 / 4 : Real) <= gammaBare := by rw [hgam]; exact hlb
    have hgam_ub : gammaBare < 1 := by rw [hgam]; exact hub
    exact And.intro hgam_lb (And.intro hgam_ub (P3aAlphaHyp.mk hd1 hd43 (hBridge (And.intro hgam_ub hLoc))))
  . intro gammaRat bandLocalLogInt jBand h0 h1 hLoc hBridge
    exact And.intro (by norm_num) (P3aBetaHyp.mk rfl (hBridge (And.intro h0 (And.intro h1 hLoc))))
  . constructor
    . intro hA; exact hA.bare_j_finite
    . intro hB; exact hB.band_j_finite
  . constructor
    . intro jBare hA; linarith [hA.superlinear]
    . intro jBand hB; linarith [hB.linear_boundary]

/-- Pair 4 (P-4, Branch alpha): On the common physical observable (single-trial multi-overlap
    gluing discrepancy `defect(N)` for fixed `K >= 3` and fixed `O(1)` code dimension),
    near-horizon rational-window gluing closes as `defect N <= C_g / N^2` (`N >= N1`). -/
structure P4AlphaHyp (defect : Nat -> Real) (Cg : Real) (N1 : Nat) : Prop where
  Cg_pos : 0 < Cg
  gluing_vanishes : forall N : Nat, N1 <= N -> 1 <= N -> defect N <= Cg / ((N : Real) ^ 2)

/-- Pair 4 (P-4, Branch beta): On the SAME physical observable `defect(N)`, capacity firewall
    obstruction enforces a uniform `O(1)` floor `defect N >= deltaFW > 0` (`N >= N2`). -/
structure P4BetaHyp (defect : Nat -> Real) (deltaFW : Real) (N2 : Nat) : Prop where
  deltaFW_pos : 0 < deltaFW
  firewall_floor : forall N : Nat, N2 <= N -> deltaFW <= defect N

/-- Pair 4 Strict Mutual Exclusion and Intermediate Gray-Zone Disclosure:
    (a) No defect sequence satisfies both `P4AlphaHyp` and `P4BetaHyp`;
    (b) The slow-decay sequence `defect_gray(N) = 1 / (N + 1)` belongs to NEITHER branch,
        exposing the intermediate `O(1/N)` gray zone. -/
theorem p4_mutual_exclusion_and_gray_zone :
    (forall defect Cg deltaFW N1 N2,
      Not (P4AlphaHyp defect Cg N1 /\ P4BetaHyp defect deltaFW N2)) /\
    (forall Cg N1, Not (P4AlphaHyp (fun N => 1 / ((N : Real) + 1)) Cg N1)) /\
    (forall deltaFW N2, Not (P4BetaHyp (fun N => 1 / ((N : Real) + 1)) deltaFW N2)) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  . intro defect Cg deltaFW N1 N2 hBoth
    cases hBoth with
    | intro hA hB =>
        cases exists_nat_gt (Cg / deltaFW) with
        | intro M hM =>
            let N : Nat := max (max N1 N2) (max M 1)
            have hN1 : N1 <= N := le_trans (le_max_left _ _) (le_max_left _ _)
            have hN2 : N2 <= N := le_trans (le_max_right _ _) (le_max_left _ _)
            have hNM : M <= N := le_trans (le_max_left _ _) (le_max_right _ _)
            have hNpos : 1 <= N := le_trans (le_max_right _ _) (le_max_right _ _)
            have h1 := hA.gluing_vanishes N hN1 hNpos
            have h2 := hB.firewall_floor N hN2
            have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hNpos
            have hMr : (M : Real) <= (N : Real) := by exact_mod_cast hNM
            have hN2_pos : 0 < (N : Real) ^ 2 := by nlinarith
            have hCg_lt : Cg < (M : Real) * deltaFW := by
              have hmul := mul_lt_mul_of_pos_right hM hB.deltaFW_pos
              have hl : Cg / deltaFW * deltaFW = Cg := by field_simp [hB.deltaFW_pos.ne']
              linarith
            have hCg_lt_N2 : Cg < deltaFW * ((N : Real) ^ 2) := by
              have hN_le_N2 : (N : Real) <= (N : Real) ^ 2 := by nlinarith
              nlinarith [hB.deltaFW_pos]
            have hlt : Cg / ((N : Real) ^ 2) < deltaFW := by
              have hmul := mul_lt_mul_of_pos_right hCg_lt_N2 (one_div_pos.mpr hN2_pos)
              have hl : Cg * (1 / ((N : Real) ^ 2)) = Cg / ((N : Real) ^ 2) := by ring
              have hr : deltaFW * ((N : Real) ^ 2) * (1 / ((N : Real) ^ 2)) = deltaFW := by
                field_simp [hN2_pos.ne']
              linarith
            linarith
  . intro Cg N1 hA
    cases exists_nat_gt (2 * Cg) with
    | intro M hM =>
        let N : Nat := max N1 (max M 1)
        have hN1 : N1 <= N := le_max_left _ _
        have hNM : M <= N := le_trans (le_max_left _ _) (le_max_right _ _)
        have hNpos : 1 <= N := le_trans (le_max_right _ _) (le_max_right _ _)
        have h1 := hA.gluing_vanishes N hN1 hNpos
        have hNr : (1 : Real) <= (N : Real) := by exact_mod_cast hNpos
        have hMr : (M : Real) <= (N : Real) := by exact_mod_cast hNM
        have hden1 : 0 < (N : Real) + 1 := by linarith
        have hden2 : 0 < (N : Real) ^ 2 := by nlinarith
        have hmul := mul_le_mul_of_nonneg_right h1 (mul_pos hden1 hden2).le
        have hl : (1 / ((N : Real) + 1)) * (((N : Real) + 1) * (N : Real) ^ 2) = (N : Real) ^ 2 := by
          field_simp [hden1.ne']
        have hr : (Cg / ((N : Real) ^ 2)) * (((N : Real) + 1) * (N : Real) ^ 2) = Cg * ((N : Real) + 1) := by
          field_simp [hden2.ne']
        have hcross : (N : Real) ^ 2 <= Cg * ((N : Real) + 1) := by linarith
        have h2Cg : 2 * Cg < (N : Real) := by linarith
        have hN1_le : (N : Real) + 1 <= 2 * (N : Real) := by linarith
        nlinarith [hA.Cg_pos]
  . intro deltaFW N2 hB
    cases exists_nat_gt (1 / deltaFW) with
    | intro M hM =>
        let N : Nat := max N2 M
        have h1 := hB.firewall_floor N (le_max_left _ _)
        have hMr : (M : Real) <= (N : Real) := by exact_mod_cast (le_max_right N2 M)
        have hden : 0 < (N : Real) + 1 := by positivity
        have hlt : 1 < deltaFW * ((N : Real) + 1) := by
          have hmul := mul_lt_mul_of_pos_right hM hB.deltaFW_pos
          have hl : 1 / deltaFW * deltaFW = 1 := by field_simp [hB.deltaFW_pos.ne']
          nlinarith [hB.deltaFW_pos]
        have hmul2 := mul_le_mul_of_nonneg_right h1 hden.le
        have hr : 1 / ((N : Real) + 1) * ((N : Real) + 1) = 1 := by field_simp [hden.ne']
        linarith

/-- Joint realizability of ALL 4 universal cores AND ALL `2^4 = 16` branch combinations
    `(b1, b2, b3, b4)` (`true = alpha`, `false = beta`) on abstract witness families
    (sharing `e(t)` for `P-2_0` and `P-2`): in particular, the SAME energy function `e(t)`
    simultaneously obeys `P20IMSYLeadCore` AND whichever of `P2AlphaHyp` or `P2BetaHyp` is
    selected by `b2`, eliminating any contradiction between `P-2_0` and `P-2(beta)` as well
    as any vacuous exclusion. -/
def all16BranchTuples : List (Prod Bool (Prod Bool (Prod Bool Bool))) :=
  let bs : List Bool := [true, false]
  bs.flatMap fun b1 =>
    bs.flatMap fun b2 =>
      bs.flatMap fun b3 =>
        bs.map fun b4 => (b1, b2, b3, b4)

theorem all_16_branch_combinations_and_4_cores_simultaneously_realizable :
    all16BranchTuples.length = 16 /\
      all16BranchTuples.Nodup /\
      (forall b1 b2 b3 b4 : Bool,
        (exists m R, P1aPlanarMomentsCore m R) /\
        (exists k4 C, P3bFreeETHCore k4 C) /\
        (exists g gMin, P3cCascadeA2Core g gMin) /\
        (exists (e : Real -> Real) (c0 : Real),
          let eLead : Real -> Real := fun t => c0 * t ^ (14 / 5 : Real)
          P20IMSYLeadCore e c0 /\
          (if b2 then exists c1 C2 t1, P2AlphaHyp e eLead c1 C2 t1
           else exists p d0 t2, P2BetaHyp e eLead p d0 t2)) /\
        (if b1 then exists f c0 N1, P1bAlphaHyp f c0 N1
         else exists f Cb cs N2, P1bBetaHyp f Cb cs N2) /\
        (if b3 then exists (d : Real) (jBare : Prop), P3aAlphaHyp d jBare
         else exists (d : Real) (jBand : Prop), P3aBetaHyp d jBand) /\
        (if b4 then exists def_ Cg N1, P4AlphaHyp def_ Cg N1
         else exists def_ dFW N2, P4BetaHyp def_ dFW N2)) := by
  have h4 := tier4_four_single_cores_nonvacuous
  refine And.intro (by decide) (And.intro (by decide) ?_)
  intro b1 b2 b3 b4
  refine And.intro h4.1 (And.intro h4.2.2.1 (And.intro h4.2.2.2
    (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))))
  . cases b2
    . -- b2 = false (P-2(beta) with p = 4 in (14/5, 23/5), SHARED e(t) with true asymptotic P-2_0)
      refine Exists.intro (fun t => (741 / 100 : Real) * t ^ (14 / 5 : Real) + t ^ (4 : Real))
        (Exists.intro (741 / 100) ?_)
      dsimp only
      constructor
      . refine P20IMSYLeadCore.mk (by norm_num) ?_
        intro eps heps
        refine Exists.intro (min 1 eps) (And.intro (lt_min (by norm_num) heps) ?_)
        intro t ht hlt
        have ht_le1 : t <= 1 := le_of_lt (lt_of_lt_of_le hlt (min_le_left _ _))
        have ht_le_eps : t <= eps := le_of_lt (lt_of_lt_of_le hlt (min_le_right _ _))
        have hdiff : (741 / 100 : Real) * t ^ (14 / 5 : Real) + t ^ (4 : Real) -
            (741 / 100 : Real) * t ^ (14 / 5 : Real) = t ^ (4 : Real) := by ring
        rw [hdiff, abs_of_nonneg (Real.rpow_nonneg (le_of_lt ht) _)]
        have hsplit : t ^ (4 : Real) = t ^ (6 / 5 : Real) * t ^ (14 / 5 : Real) := by
          rw [<- Real.rpow_add ht]; congr 1; norm_num
        have hpow_le : t ^ (6 / 5 : Real) <= t := by
          have h1 := Real.rpow_le_rpow_of_exponent_ge ht ht_le1 (by norm_num : (1 : Real) <= 6 / 5)
          simpa [Real.rpow_one] using h1
        have hlead_nn : 0 <= t ^ (14 / 5 : Real) := Real.rpow_nonneg (le_of_lt ht) _
        rw [hsplit]
        nlinarith
      . refine Exists.intro (4 : Real) (Exists.intro 1 (Exists.intro 1
          (P2BetaHyp.mk (by norm_num) (by norm_num) (by norm_num) (by norm_num) ?_)))
        intro t ht _
        have hdiff : (741 / 100 : Real) * t ^ (14 / 5 : Real) + t ^ (4 : Real) -
            (741 / 100 : Real) * t ^ (14 / 5 : Real) = t ^ (4 : Real) := by ring
        rw [hdiff, abs_of_nonneg (Real.rpow_nonneg (le_of_lt ht) _), one_mul]
    . -- b2 = true (P-2(alpha) smooth NLO c1*t^(23/5) + O(t^(29/5)), SHARED e(t) with true asymptotic P-2_0)
      refine Exists.intro (fun t => (741 / 100 : Real) * t ^ (14 / 5 : Real) + t ^ (23 / 5 : Real))
        (Exists.intro (741 / 100) ?_)
      dsimp only
      constructor
      . refine P20IMSYLeadCore.mk (by norm_num) ?_
        intro eps heps
        refine Exists.intro (min 1 eps) (And.intro (lt_min (by norm_num) heps) ?_)
        intro t ht hlt
        have ht_le1 : t <= 1 := le_of_lt (lt_of_lt_of_le hlt (min_le_left _ _))
        have ht_le_eps : t <= eps := le_of_lt (lt_of_lt_of_le hlt (min_le_right _ _))
        have hdiff : (741 / 100 : Real) * t ^ (14 / 5 : Real) + t ^ (23 / 5 : Real) -
            (741 / 100 : Real) * t ^ (14 / 5 : Real) = t ^ (23 / 5 : Real) := by ring
        rw [hdiff, abs_of_nonneg (Real.rpow_nonneg (le_of_lt ht) _)]
        have hsplit : t ^ (23 / 5 : Real) = t ^ (9 / 5 : Real) * t ^ (14 / 5 : Real) := by
          rw [<- Real.rpow_add ht]; congr 1; norm_num
        have hpow_le : t ^ (9 / 5 : Real) <= t := by
          have h1 := Real.rpow_le_rpow_of_exponent_ge ht ht_le1 (by norm_num : (1 : Real) <= 9 / 5)
          simpa [Real.rpow_one] using h1
        have hlead_nn : 0 <= t ^ (14 / 5 : Real) := Real.rpow_nonneg (le_of_lt ht) _
        rw [hsplit]
        nlinarith
      . refine Exists.intro 1 (Exists.intro 1 (Exists.intro 1 (P2AlphaHyp.mk (by norm_num) (by norm_num) ?_)))
        intro t ht _
        have hdiff : (741 / 100 : Real) * t ^ (14 / 5 : Real) + t ^ (23 / 5 : Real) -
            (741 / 100 : Real) * t ^ (14 / 5 : Real) - 1 * t ^ (23 / 5 : Real) = 0 := by ring
        rw [hdiff, abs_zero]
        have : 0 <= t ^ (29 / 5 : Real) := Real.rpow_nonneg (le_of_lt ht) _
        linarith
  . cases b1
    . exact Exists.intro (fun N => Real.exp (-((N : Real) ^ 2)))
        (Exists.intro 1 (Exists.intro 1 (Exists.intro 1
          (P1bBetaHyp.mk (by norm_num) (by norm_num) (fun N _ => by simp)))))
    . exact Exists.intro (fun _ => 1) (Exists.intro (1 / 2) (Exists.intro 1
        (P1bAlphaHyp.mk (by norm_num) (fun _ _ => by norm_num))))
  . cases b3
    . exact Exists.intro 1 (Exists.intro True (P3aBetaHyp.mk rfl trivial))
    . exact Exists.intro (6 / 5) (Exists.intro True (P3aAlphaHyp.mk (by norm_num) (by norm_num) trivial))
  . cases b4
    . exact Exists.intro (fun _ => 1) (Exists.intro (1 / 2) (Exists.intro 1
        (P4BetaHyp.mk (by norm_num) (fun _ _ => by norm_num))))
    . exact Exists.intro (fun N => 1 / ((N : Real) ^ 2)) (Exists.intro 1 (Exists.intro 1
        (P4AlphaHyp.mk (by norm_num) (fun _ _ _ => le_rfl))))

/-! ## Real Named-Node / Real-Edge 4-Tier Epistemic DAG Non-Contamination & Acyclicity -/

/-- The seven strict epistemic node classifications mirroring `verify_10` 1-to-1:
    unconditional `Tier1Classical` (`22` nodes) cleanly separated from conditional/model-measure/
    mean-field/EOS `Tier1CondModel` (`5`), `Tier2MicroATG` (`2`), `Tier3MathBoundary` (`9`),
    `Tier4PhysConjecture` (`9`), `Tier4MetaConsistency` (`3`), and `SynthesisHub` (`6`). -/
inductive EpistemicTier where
  | Tier1Classical
  | Tier1CondModel
  | Tier2MicroATG
  | Tier3MathBoundary
  | Tier4PhysConjecture
  | Tier4MetaConsistency
  | SynthesisHub
  deriving DecidableEq, Repr

/-- Real 56-node claim inventory mirroring `verify_10_epistemic_4tier_branching_dag.py` 1-to-1
    across all 7 epistemic classifications:
    - 22 strictly unconditional `Tier1Classical` theorem nodes;
    - 5 `Tier1CondModel` conditional/model-measure/mean-field/power-counting/EOS nodes;
    - 2 `Tier2MicroATG` refined microscopic ATG pillar nodes;
    - 9 `Tier3MathBoundary` nodes (6 residual boundaries + 3 bridge realization hypotheses);
    - 9 `Tier4PhysConjecture` nodes (4 universal cores + 4 branching pairs + `Obs. 2`);
    - 3 `Tier4MetaConsistency` predicate meta-consistency theorem nodes;
    - 6 `SynthesisHub` section hub nodes. -/
inductive ClaimNode where
  | T1_LivsicFeshbachKTheory
  | T1_WignerSmithChebyshevBK
  | T1_GeneralK_RationalWindows
  | T1_GeneralK_QRF_Telescoping
  | T1_GeneralK_Hodge_EdgeNoGo
  | T1_4SUSY_Petz_Singleton
  | T1_KMSCumulant_DirectInt_III1
  | T1_Carleman_Duhamel_PB
  | T1_Full9Mat_KMSSDP_ChiralConvex
  | T1_ScalarFermionCone_SingletObstr
  | T1_MetastableBall_DuhamelQuasiKMS
  | T1_AllNge4_Galois_ESA
  | T1_AllNge3_GaloisClosure
  | T1_TwoScaleMourre_Euler
  | T1_MourreThetaCancellationNoGo
  | T1_Entangled65536_Pieri76Cascade
  | T1_PlanarLP_KS_Lanczos_ATGNoGo
  | T1_BandShell_A3Counterexamples
  | T1_FredholmUV_Rank8_OpenTube
  | T1_GYMonodromy_DualCaps_NonSeries
  | T1_Full9D_WeakPoincare_A2_AllM
  | T1_AllN_RotatingS3_GyroNoGo
  | TM_IMSY50_0FExclusion_Yuk43
  | TM_HighT_Tm15_PowerCounting
  | TM_R27TubularCollar_GeneralAlpha
  | TM_StaticS3_HartreeMeanField
  | TM_SingleStepEvap_IntegralBregman
  | T2_ATG_I_ChevalleyResultantFGR
  | T2_ATG_II_SpinorIdealCodimA2
  | T3_Res1_UntruncatedGNS_TypeIII1
  | T3_Res2_BareOmega0_KMSTightness
  | T3_Res3_GlobalSigmaSC_EmbeddedEV
  | T3_Res4_DeepIR_PfaffianReweight
  | T3_Res5_FullL2_WeakPoincare_NonlinS3
  | T3_Res6_Mathlib4_5Pillars
  | T3_Hyp_Thm3_BFSSModularMixing
  | T3_Hyp_Thm6b_PartitionBarrier
  | T3_Hyp_Thm12_GeneralPsiBregman
  | T4_Core_P1a_PlanarMoments
  | T4_Core_P2_0_IMSYLead
  | T4_Core_P3b_FreeETH
  | T4_Core_P3c_CascadeA2
  | T4_Branch_P1b_SignPhase
  | T4_Branch_P2_NLO_Deconf
  | T4_Branch_P3a_LanczosHSMI
  | T4_Branch_P4_HorizonGluing
  | T4_Obs2_ParikhWilczek
  | T4M_Branching16_MutexGrayZones
  | T4M_StrongP1a_Excludes_P3aAlpha
  | T4M_ContinuumGluing_PredicateMeta
  | HUB_Sec2_DiamondGluing
  | HUB_Sec3_KMSSDP_Thermo
  | HUB_Sec4_Galois_Cascade
  | HUB_Sec5_Pfaffian_Caps
  | HUB_Sec6_WeakPoincare_S3
  | HUB_Sec7_4TierRoadmap
  deriving DecidableEq, Repr

/-- Exhaustive list of all 56 registered `ClaimNode` vertices. -/
def allClaimNodes : List ClaimNode :=
  [ .T1_LivsicFeshbachKTheory,
    .T1_WignerSmithChebyshevBK,
    .T1_GeneralK_RationalWindows,
    .T1_GeneralK_QRF_Telescoping,
    .T1_GeneralK_Hodge_EdgeNoGo,
    .T1_4SUSY_Petz_Singleton,
    .T1_KMSCumulant_DirectInt_III1,
    .T1_Carleman_Duhamel_PB,
    .T1_Full9Mat_KMSSDP_ChiralConvex,
    .T1_ScalarFermionCone_SingletObstr,
    .T1_MetastableBall_DuhamelQuasiKMS,
    .T1_AllNge4_Galois_ESA,
    .T1_AllNge3_GaloisClosure,
    .T1_TwoScaleMourre_Euler,
    .T1_MourreThetaCancellationNoGo,
    .T1_Entangled65536_Pieri76Cascade,
    .T1_PlanarLP_KS_Lanczos_ATGNoGo,
    .T1_BandShell_A3Counterexamples,
    .T1_FredholmUV_Rank8_OpenTube,
    .T1_GYMonodromy_DualCaps_NonSeries,
    .T1_Full9D_WeakPoincare_A2_AllM,
    .T1_AllN_RotatingS3_GyroNoGo,
    .TM_IMSY50_0FExclusion_Yuk43,
    .TM_HighT_Tm15_PowerCounting,
    .TM_R27TubularCollar_GeneralAlpha,
    .TM_StaticS3_HartreeMeanField,
    .TM_SingleStepEvap_IntegralBregman,
    .T2_ATG_I_ChevalleyResultantFGR,
    .T2_ATG_II_SpinorIdealCodimA2,
    .T3_Res1_UntruncatedGNS_TypeIII1,
    .T3_Res2_BareOmega0_KMSTightness,
    .T3_Res3_GlobalSigmaSC_EmbeddedEV,
    .T3_Res4_DeepIR_PfaffianReweight,
    .T3_Res5_FullL2_WeakPoincare_NonlinS3,
    .T3_Res6_Mathlib4_5Pillars,
    .T3_Hyp_Thm3_BFSSModularMixing,
    .T3_Hyp_Thm6b_PartitionBarrier,
    .T3_Hyp_Thm12_GeneralPsiBregman,
    .T4_Core_P1a_PlanarMoments,
    .T4_Core_P2_0_IMSYLead,
    .T4_Core_P3b_FreeETH,
    .T4_Core_P3c_CascadeA2,
    .T4_Branch_P1b_SignPhase,
    .T4_Branch_P2_NLO_Deconf,
    .T4_Branch_P3a_LanczosHSMI,
    .T4_Branch_P4_HorizonGluing,
    .T4_Obs2_ParikhWilczek,
    .T4M_Branching16_MutexGrayZones,
    .T4M_StrongP1a_Excludes_P3aAlpha,
    .T4M_ContinuumGluing_PredicateMeta,
    .HUB_Sec2_DiamondGluing,
    .HUB_Sec3_KMSSDP_Thermo,
    .HUB_Sec4_Galois_Cascade,
    .HUB_Sec5_Pfaffian_Caps,
    .HUB_Sec6_WeakPoincare_S3,
    .HUB_Sec7_4TierRoadmap
  ]

/-- Epistemic tier classification of every claim node (synced 1-to-1 with `verify_10`). -/
def tierOf : ClaimNode -> EpistemicTier
  | .T1_LivsicFeshbachKTheory => .Tier1Classical
  | .T1_WignerSmithChebyshevBK => .Tier1Classical
  | .T1_GeneralK_RationalWindows => .Tier1Classical
  | .T1_GeneralK_QRF_Telescoping => .Tier1Classical
  | .T1_GeneralK_Hodge_EdgeNoGo => .Tier1Classical
  | .T1_4SUSY_Petz_Singleton => .Tier1Classical
  | .T1_KMSCumulant_DirectInt_III1 => .Tier1Classical
  | .T1_Carleman_Duhamel_PB => .Tier1Classical
  | .T1_Full9Mat_KMSSDP_ChiralConvex => .Tier1Classical
  | .T1_ScalarFermionCone_SingletObstr => .Tier1Classical
  | .T1_MetastableBall_DuhamelQuasiKMS => .Tier1Classical
  | .T1_AllNge4_Galois_ESA => .Tier1Classical
  | .T1_AllNge3_GaloisClosure => .Tier1Classical
  | .T1_TwoScaleMourre_Euler => .Tier1Classical
  | .T1_MourreThetaCancellationNoGo => .Tier1Classical
  | .T1_Entangled65536_Pieri76Cascade => .Tier1Classical
  | .T1_PlanarLP_KS_Lanczos_ATGNoGo => .Tier1Classical
  | .T1_BandShell_A3Counterexamples => .Tier1Classical
  | .T1_FredholmUV_Rank8_OpenTube => .Tier1Classical
  | .T1_GYMonodromy_DualCaps_NonSeries => .Tier1Classical
  | .T1_Full9D_WeakPoincare_A2_AllM => .Tier1Classical
  | .T1_AllN_RotatingS3_GyroNoGo => .Tier1Classical
  | .TM_IMSY50_0FExclusion_Yuk43 => .Tier1CondModel
  | .TM_HighT_Tm15_PowerCounting => .Tier1CondModel
  | .TM_R27TubularCollar_GeneralAlpha => .Tier1CondModel
  | .TM_StaticS3_HartreeMeanField => .Tier1CondModel
  | .TM_SingleStepEvap_IntegralBregman => .Tier1CondModel
  | .T2_ATG_I_ChevalleyResultantFGR => .Tier2MicroATG
  | .T2_ATG_II_SpinorIdealCodimA2 => .Tier2MicroATG
  | .T3_Res1_UntruncatedGNS_TypeIII1 => .Tier3MathBoundary
  | .T3_Res2_BareOmega0_KMSTightness => .Tier3MathBoundary
  | .T3_Res3_GlobalSigmaSC_EmbeddedEV => .Tier3MathBoundary
  | .T3_Res4_DeepIR_PfaffianReweight => .Tier3MathBoundary
  | .T3_Res5_FullL2_WeakPoincare_NonlinS3 => .Tier3MathBoundary
  | .T3_Res6_Mathlib4_5Pillars => .Tier3MathBoundary
  | .T3_Hyp_Thm3_BFSSModularMixing => .Tier3MathBoundary
  | .T3_Hyp_Thm6b_PartitionBarrier => .Tier3MathBoundary
  | .T3_Hyp_Thm12_GeneralPsiBregman => .Tier3MathBoundary
  | .T4_Core_P1a_PlanarMoments => .Tier4PhysConjecture
  | .T4_Core_P2_0_IMSYLead => .Tier4PhysConjecture
  | .T4_Core_P3b_FreeETH => .Tier4PhysConjecture
  | .T4_Core_P3c_CascadeA2 => .Tier4PhysConjecture
  | .T4_Branch_P1b_SignPhase => .Tier4PhysConjecture
  | .T4_Branch_P2_NLO_Deconf => .Tier4PhysConjecture
  | .T4_Branch_P3a_LanczosHSMI => .Tier4PhysConjecture
  | .T4_Branch_P4_HorizonGluing => .Tier4PhysConjecture
  | .T4_Obs2_ParikhWilczek => .Tier4PhysConjecture
  | .T4M_Branching16_MutexGrayZones => .Tier4MetaConsistency
  | .T4M_StrongP1a_Excludes_P3aAlpha => .Tier4MetaConsistency
  | .T4M_ContinuumGluing_PredicateMeta => .Tier4MetaConsistency
  | .HUB_Sec2_DiamondGluing => .SynthesisHub
  | .HUB_Sec3_KMSSDP_Thermo => .SynthesisHub
  | .HUB_Sec4_Galois_Cascade => .SynthesisHub
  | .HUB_Sec5_Pfaffian_Caps => .SynthesisHub
  | .HUB_Sec6_WeakPoincare_S3 => .SynthesisHub
  | .HUB_Sec7_4TierRoadmap => .SynthesisHub

/-- Strict topological rank certifying acyclicity of both the core subgraph and the full
    56-node, 113-edge registered dependency graph. -/
def topoRank : ClaimNode -> Nat
  | .T1_LivsicFeshbachKTheory => 1
  | .T1_WignerSmithChebyshevBK => 2
  | .T1_GeneralK_RationalWindows => 1
  | .T1_GeneralK_QRF_Telescoping => 2
  | .T1_GeneralK_Hodge_EdgeNoGo => 1
  | .T1_4SUSY_Petz_Singleton => 1
  | .T1_KMSCumulant_DirectInt_III1 => 1
  | .T1_Carleman_Duhamel_PB => 1
  | .T1_Full9Mat_KMSSDP_ChiralConvex => 2
  | .T1_ScalarFermionCone_SingletObstr => 3
  | .T1_MetastableBall_DuhamelQuasiKMS => 2
  | .T1_AllNge4_Galois_ESA => 1
  | .T1_AllNge3_GaloisClosure => 2
  | .T1_TwoScaleMourre_Euler => 1
  | .T1_MourreThetaCancellationNoGo => 2
  | .T1_Entangled65536_Pieri76Cascade => 2
  | .T1_PlanarLP_KS_Lanczos_ATGNoGo => 1
  | .T1_BandShell_A3Counterexamples => 2
  | .T1_FredholmUV_Rank8_OpenTube => 1
  | .T1_GYMonodromy_DualCaps_NonSeries => 2
  | .T1_Full9D_WeakPoincare_A2_AllM => 1
  | .T1_AllN_RotatingS3_GyroNoGo => 1
  | .TM_IMSY50_0FExclusion_Yuk43 => 3
  | .TM_HighT_Tm15_PowerCounting => 3
  | .TM_R27TubularCollar_GeneralAlpha => 2
  | .TM_StaticS3_HartreeMeanField => 2
  | .TM_SingleStepEvap_IntegralBregman => 4
  | .T2_ATG_I_ChevalleyResultantFGR => 4
  | .T2_ATG_II_SpinorIdealCodimA2 => 4
  | .T3_Res1_UntruncatedGNS_TypeIII1 => 4
  | .T3_Res2_BareOmega0_KMSTightness => 4
  | .T3_Res3_GlobalSigmaSC_EmbeddedEV => 4
  | .T3_Res4_DeepIR_PfaffianReweight => 4
  | .T3_Res5_FullL2_WeakPoincare_NonlinS3 => 4
  | .T3_Res6_Mathlib4_5Pillars => 4
  | .T3_Hyp_Thm3_BFSSModularMixing => 3
  | .T3_Hyp_Thm6b_PartitionBarrier => 3
  | .T3_Hyp_Thm12_GeneralPsiBregman => 4
  | .T4_Core_P1a_PlanarMoments => 4
  | .T4_Core_P2_0_IMSYLead => 4
  | .T4_Core_P3b_FreeETH => 4
  | .T4_Core_P3c_CascadeA2 => 4
  | .T4_Branch_P1b_SignPhase => 4
  | .T4_Branch_P2_NLO_Deconf => 5
  | .T4_Branch_P3a_LanczosHSMI => 4
  | .T4_Branch_P4_HorizonGluing => 4
  | .T4_Obs2_ParikhWilczek => 5
  | .T4M_Branching16_MutexGrayZones => 6
  | .T4M_StrongP1a_Excludes_P3aAlpha => 5
  | .T4M_ContinuumGluing_PredicateMeta => 5
  | .HUB_Sec2_DiamondGluing => 6
  | .HUB_Sec3_KMSSDP_Thermo => 6
  | .HUB_Sec4_Galois_Cascade => 6
  | .HUB_Sec5_Pfaffian_Caps => 6
  | .HUB_Sec6_WeakPoincare_S3 => 6
  | .HUB_Sec7_4TierRoadmap => 7

/-- Core 64-edge directed epistemic dependency subgraph (extended to the full 113-edge
    `verify_10` graph in `epistemicEdgesFull`). -/
def epistemicEdges : List (Prod ClaimNode ClaimNode) :=
  [ (.T1_LivsicFeshbachKTheory, .T1_WignerSmithChebyshevBK),
    (.T1_GeneralK_RationalWindows, .T1_GeneralK_QRF_Telescoping),
    (.T1_Carleman_Duhamel_PB, .T1_Full9Mat_KMSSDP_ChiralConvex),
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .TM_IMSY50_0FExclusion_Yuk43),
    (.T1_TwoScaleMourre_Euler, .T1_Entangled65536_Pieri76Cascade),
    (.T1_FredholmUV_Rank8_OpenTube, .T1_GYMonodromy_DualCaps_NonSeries),
    (.T1_Entangled65536_Pieri76Cascade, .T2_ATG_I_ChevalleyResultantFGR),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T2_ATG_I_ChevalleyResultantFGR),
    (.T1_Full9D_WeakPoincare_A2_AllM, .T2_ATG_II_SpinorIdealCodimA2),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T2_ATG_II_SpinorIdealCodimA2),
    (.T1_Carleman_Duhamel_PB, .T4_Core_P1a_PlanarMoments),
    (.TM_IMSY50_0FExclusion_Yuk43, .T4_Core_P2_0_IMSYLead),
    (.T1_KMSCumulant_DirectInt_III1, .T4_Core_P3b_FreeETH),
    (.T1_Entangled65536_Pieri76Cascade, .T4_Core_P3c_CascadeA2),
    (.T1_Full9D_WeakPoincare_A2_AllM, .T4_Core_P3c_CascadeA2),
    (.T1_GYMonodromy_DualCaps_NonSeries, .T4_Branch_P1b_SignPhase),
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .T4_Branch_P2_NLO_Deconf),
    (.T4_Core_P2_0_IMSYLead, .T4_Branch_P2_NLO_Deconf),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T4_Branch_P3a_LanczosHSMI),
    (.T1_GeneralK_RationalWindows, .T4_Branch_P3a_LanczosHSMI),
    (.T1_GeneralK_RationalWindows, .T4_Branch_P4_HorizonGluing),
    (.T1_GeneralK_Hodge_EdgeNoGo, .T4_Branch_P4_HorizonGluing),
    (.T1_4SUSY_Petz_Singleton, .T4_Branch_P4_HorizonGluing),
    (.T4_Core_P2_0_IMSYLead, .T4_Obs2_ParikhWilczek),
    (.T1_LivsicFeshbachKTheory, .HUB_Sec2_DiamondGluing),
    (.T1_WignerSmithChebyshevBK, .HUB_Sec2_DiamondGluing),
    (.T1_GeneralK_RationalWindows, .HUB_Sec2_DiamondGluing),
    (.T1_GeneralK_QRF_Telescoping, .HUB_Sec2_DiamondGluing),
    (.T1_GeneralK_Hodge_EdgeNoGo, .HUB_Sec2_DiamondGluing),
    (.T1_4SUSY_Petz_Singleton, .HUB_Sec2_DiamondGluing),
    (.T1_KMSCumulant_DirectInt_III1, .HUB_Sec2_DiamondGluing),
    (.T1_Carleman_Duhamel_PB, .HUB_Sec3_KMSSDP_Thermo),
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .HUB_Sec3_KMSSDP_Thermo),
    (.TM_IMSY50_0FExclusion_Yuk43, .HUB_Sec3_KMSSDP_Thermo),
    (.T1_AllNge4_Galois_ESA, .HUB_Sec4_Galois_Cascade),
    (.T1_TwoScaleMourre_Euler, .HUB_Sec4_Galois_Cascade),
    (.T1_Entangled65536_Pieri76Cascade, .HUB_Sec4_Galois_Cascade),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .HUB_Sec4_Galois_Cascade),
    (.T1_FredholmUV_Rank8_OpenTube, .HUB_Sec5_Pfaffian_Caps),
    (.T1_GYMonodromy_DualCaps_NonSeries, .HUB_Sec5_Pfaffian_Caps),
    (.T1_Full9D_WeakPoincare_A2_AllM, .HUB_Sec6_WeakPoincare_S3),
    (.T1_AllN_RotatingS3_GyroNoGo, .HUB_Sec6_WeakPoincare_S3),
    (.T2_ATG_I_ChevalleyResultantFGR, .HUB_Sec4_Galois_Cascade),
    (.T2_ATG_II_SpinorIdealCodimA2, .HUB_Sec6_WeakPoincare_S3),
    (.T3_Res1_UntruncatedGNS_TypeIII1, .HUB_Sec2_DiamondGluing),
    (.T3_Res2_BareOmega0_KMSTightness, .HUB_Sec3_KMSSDP_Thermo),
    (.T3_Res3_GlobalSigmaSC_EmbeddedEV, .HUB_Sec4_Galois_Cascade),
    (.T3_Res4_DeepIR_PfaffianReweight, .HUB_Sec5_Pfaffian_Caps),
    (.T3_Res5_FullL2_WeakPoincare_NonlinS3, .HUB_Sec6_WeakPoincare_S3),
    (.T3_Res6_Mathlib4_5Pillars, .HUB_Sec7_4TierRoadmap),
    (.T4_Core_P1a_PlanarMoments, .HUB_Sec3_KMSSDP_Thermo),
    (.T4_Core_P2_0_IMSYLead, .HUB_Sec3_KMSSDP_Thermo),
    (.T4_Core_P3b_FreeETH, .HUB_Sec2_DiamondGluing),
    (.T4_Core_P3c_CascadeA2, .HUB_Sec6_WeakPoincare_S3),
    (.T4_Branch_P1b_SignPhase, .HUB_Sec5_Pfaffian_Caps),
    (.T4_Branch_P2_NLO_Deconf, .HUB_Sec3_KMSSDP_Thermo),
    (.T4_Branch_P3a_LanczosHSMI, .HUB_Sec4_Galois_Cascade),
    (.T4_Branch_P4_HorizonGluing, .HUB_Sec2_DiamondGluing),
    (.T4_Obs2_ParikhWilczek, .HUB_Sec6_WeakPoincare_S3),
    (.HUB_Sec2_DiamondGluing, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec3_KMSSDP_Thermo, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec4_Galois_Cascade, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec5_Pfaffian_Caps, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec6_WeakPoincare_S3, .HUB_Sec7_4TierRoadmap)
  ]

/-- Decidable check that an edge list has zero contamination into unconditional `Tier1Classical`
    (excluding incoming edges from ALL 6 non-`Tier1Classical` tiers: `Tier1CondModel`,
    `Tier2MicroATG`, `Tier3MathBoundary`, `Tier4PhysConjecture`, `Tier4MetaConsistency`,
    and `SynthesisHub`). -/
def isTier1Clean (es : List (Prod ClaimNode ClaimNode)) : Bool :=
  es.all fun (u, v) =>
    if tierOf v == .Tier1Classical then tierOf u == .Tier1Classical else true

/-- Decidable check that every edge strictly increases topological rank (certifying acyclicity). -/
def isRankMonotone (es : List (Prod ClaimNode ClaimNode)) : Bool :=
  es.all fun (u, v) => decide (topoRank u < topoRank v)

/-- Core 64-edge epistemic DAG integrity theorem:
    (i) exact edge count 64 with zero duplicate edges (`Nodup`),
    (ii) 0% contamination into unconditional `Tier1Classical` (`isTier1Clean = true`),
    (iii) strict topological rank monotonicity (`isRankMonotone = true`, proving acyclicity), and
    (iv) 6-pathway contamination negative controls (every non-`Tier1Classical` tier -> `Tier1Classical`)
         plus cycle negative control immediately rejected. -/
theorem epistemic_dag_real_graph_noncontamination_and_acyclicity :
    epistemicEdges.length = 64 /\
      epistemicEdges.Nodup /\
      isTier1Clean epistemicEdges = true /\
      isRankMonotone epistemicEdges = true /\
      isTier1Clean ((.TM_R27TubularCollar_GeneralAlpha, .T1_Full9D_WeakPoincare_A2_AllM) :: epistemicEdges) = false /\
      isTier1Clean ((.T2_ATG_I_ChevalleyResultantFGR, .T1_Entangled65536_Pieri76Cascade) :: epistemicEdges) = false /\
      isTier1Clean ((.T3_Res4_DeepIR_PfaffianReweight, .T1_GYMonodromy_DualCaps_NonSeries) :: epistemicEdges) = false /\
      isTier1Clean ((.T4_Branch_P4_HorizonGluing, .T1_GeneralK_RationalWindows) :: epistemicEdges) = false /\
      isTier1Clean ((.T4M_ContinuumGluing_PredicateMeta, .T1_KMSCumulant_DirectInt_III1) :: epistemicEdges) = false /\
      isTier1Clean ((.HUB_Sec2_DiamondGluing, .T1_LivsicFeshbachKTheory) :: epistemicEdges) = false /\
      isRankMonotone ((.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) :: epistemicEdges) = false := by
  decide

/-! ## Strong P-1a Conditional Exclusion, Continuum Gluing Independence, & Full 113-Edge DAG -/

/-- Strong `P-1a` explicit dynamical moment-envelope hypothesis
    `M_{2n}^{sym} <= C1^2 * C2^(2*n) * (n!)^2` (`n >= 1`, `C1, C2 > 0`).
    Explicitly an independent dynamical moment-envelope hypothesis (NOT deduced from classical
    1-leg Poisson derivations, since quantum planar Liouvillian action produces `O(N^0)` 2-leg
    contractions and non-cyclic trace commutators; see Sec. 4.2, Prop. 3(b) and App. C.11).
    Kept strictly separate from standard `P-1a` so 16-branch coexistence stays intact while
    isolating the conditional exclusion of `P-3a(alpha)`. -/
structure StrongP1aLeibnizCore (M2n : Nat -> Real) (C1 C2 : Real) : Prop where
  C1_pos : 0 < C1
  C2_pos : 0 < C2
  moment_envelope : forall n : Nat, 1 <= n ->
    M2n n <= C1 ^ 2 * C2 ^ (2 * n) * ((Nat.factorial n : Real) ^ 2)

/-- Strong `P-1a` Conditional Exclusion Theorem (Tier 4 Meta-Consistency):
    (i) Via `GaloisMourreAndCascade.planar_leibniz_factorial_and_strong_p1a_excludes_p3a_alpha`,
        any moment sequence `M2n` obeying the explicit dynamical moment-envelope hypothesis
        `StrongP1aLeibnizCore M2n C1 C2` AND any superlinear growth lower bound
        `c * (n!)^(2*d) <= M2n n` (`c > 0`, `n >= 1`) strictly excludes `P3aAlphaHyp d jBare`;
    (ii) `StrongP1aLeibnizCore` is jointly satisfiable with the linear-boundary lower bound
         `c * (n!)^(2*1) <= M2n n` and `P3aBetaHyp d jBand` (at `d = 1`, `jBand = True`);
    (iii) Filtering all 16 branch tuples `(b1, b2, b3, b4)` by `b3 = false` (`P-3a(beta)`) leaves
          EXACTLY 8 surviving branch combinations. -/
theorem strong_p1a_conditional_exclusion_of_p3a_alpha :
    (forall (M2n : Nat -> Real) (C1 C2 c d : Real) (jBare : Prop),
      0 < c ->
      StrongP1aLeibnizCore M2n C1 C2 ->
      (forall n : Nat, 1 <= n -> c * ((Nat.factorial n : Real) ^ (2 * d)) <= M2n n) ->
      Not (P3aAlphaHyp d jBare)) /\
    (exists (M2n : Nat -> Real) (C1 C2 c d : Real) (jBand : Prop),
      0 < c /\
      StrongP1aLeibnizCore M2n C1 C2 /\
      (forall n : Nat, 1 <= n -> c * ((Nat.factorial n : Real) ^ (2 * d)) <= M2n n) /\
      P3aBetaHyp d jBand) /\
    (all16BranchTuples.filter (fun t => !t.2.2.1)).length = 8 := by
  refine And.intro ?_ (And.intro ?_ (by decide))
  . intro M2n C1 C2 c d jBare hc hS hLo hA
    exact OSTQD_P14.GaloisMourreAndCascade.planar_leibniz_factorial_and_strong_p1a_excludes_p3a_alpha.2.2
      M2n C1 C2 c d hS.C1_pos hS.C2_pos hc hA.superlinear hS.moment_envelope hLo
  . refine Exists.intro (fun n => ((Nat.factorial n : Real) ^ 2))
      (Exists.intro 1 (Exists.intro 1 (Exists.intro 1 (Exists.intro 1 (Exists.intro True ?_)))))
    refine And.intro (by norm_num) (And.intro ?_ (And.intro ?_ ?_))
    . refine StrongP1aLeibnizCore.mk (by norm_num) (by norm_num) ?_
      intro n _
      simp
    . intro n _
      have hpow : ((Nat.factorial n : Real) ^ (2 * (1 : Real))) = ((Nat.factorial n : Real) ^ 2) := by
        rw [show (2 : Real) * 1 = ((2 : Nat) : Real) by norm_num, Real.rpow_natCast]
      rw [one_mul, hpow]
    . exact P3aBetaHyp.mk rfl trivial

/-- Jacobi-Projection Bridge Connecting Strong `P-1a` to Asymptotic Lanczos Coefficients
    `b_k >= c_b * k^delta` on the SAME Jacobi Sequence (Sec. 4.2, Prop. 3(b) & Sec. 7.4):
    Takes the projection inequality
      `hProj : forall n >= 1, (Finset.prod (Finset.range n) (fun k => b (k + 1)))^2 <= M2n n`
    as an explicit hypothesis (the finite-dimensional / polynomial tridiagonal Krylov identity
    justifying `hProj` for arbitrary diagonal `a_k` is proved directly in
    `GaloisMourreAndCascade.tridiagonal_jacobi_krylov_projection_lower_bound`, while the
    unbounded self-adjoint GNS domain `v in cap_n Dom(L^n)` is treated analytically in App. C.11),
    and machine-checks that `hProj` together with `b_k >= c_b * k^delta` (`0 < c_b`, `1 < delta`,
    `k >= n0`) yields a strict contradiction with `StrongP1aLeibnizCore M2n C1 C2` for ALL
    `C1, C2 > 0`. -/
theorem strong_p1a_jacobi_projection_bridge_excludes_superlinear_bn
    (b M2n : Nat -> Real) (C1 C2 cb delta : Real) (n0 : Nat)
    (hcb : 0 < cb) (hdel : 1 < delta)
    (hb_pos : forall k : Nat, 1 <= k -> 0 < b k)
    (hProj : forall n : Nat, 1 <= n ->
      (Finset.prod (Finset.range n) (fun k => b (k + 1))) ^ 2 <= M2n n)
    (hAsymp : forall k : Nat, n0 <= k -> 1 <= k -> cb * ((k : Real) ^ delta) <= b k)
    (hStrong : StrongP1aLeibnizCore M2n C1 C2) : False := by
  -- Define ratio r_k = b_k / (cb * k^delta) > 0; for k >= n0, r_k >= 1.
  let r : Nat -> Real := fun k => b (k + 1) / (cb * (((k + 1 : Nat) : Real) ^ delta))
  have hr_pos : forall k : Nat, 0 < r k := by
    intro k
    dsimp [r]
    have hkp : (0 : Real) < ((k + 1 : Nat) : Real) := by positivity
    exact div_pos (hb_pos (k + 1) (by omega)) (mul_pos hcb (Real.rpow_pos_of_pos hkp delta))
  have hr_ge1 : forall k : Nat, n0 <= k + 1 -> 1 <= r k := by
    intro k hk
    dsimp [r]
    have hkp : (0 : Real) < ((k + 1 : Nat) : Real) := by positivity
    have hden : 0 < cb * (((k + 1 : Nat) : Real) ^ delta) := mul_pos hcb (Real.rpow_pos_of_pos hkp delta)
    exact (one_le_div hden).mpr (hAsymp (k + 1) hk (by omega))
  -- Lower bound prod_{k=0}^{n-1} r_k uniformly by c0 := prod_{k < n0} min(1, r_k) > 0.
  let c0 : Real := Finset.prod (Finset.range n0) (fun k => min 1 (r k))
  have hc0_pos : 0 < c0 := by
    dsimp [c0]
    apply Finset.prod_pos
    intro k _
    exact lt_min (by norm_num) (hr_pos k)
  have hProdR_ge : forall n : Nat, c0 <= Finset.prod (Finset.range n) r := by
    intro n
    have hMin_le : forall k : Nat, min 1 (r k) <= r k := fun k => min_le_right _ _
    have hMin_nn : forall k : Nat, 0 <= min 1 (r k) := fun k => le_of_lt (lt_min (by norm_num) (hr_pos k))
    have hStep1 : Finset.prod (Finset.range n) (fun k => min 1 (r k)) <= Finset.prod (Finset.range n) r := by
      induction n with
      | zero => simp
      | succ m ih =>
          rw [Finset.prod_range_succ, Finset.prod_range_succ]
          exact mul_le_mul ih (hMin_le m) (hMin_nn m) (Finset.prod_nonneg (fun k _ => (hr_pos k).le))
    have hStep0 : c0 <= Finset.prod (Finset.range n) (fun k => min 1 (r k)) := by
      dsimp [c0]
      by_cases hle : n <= n0
      . have hsub : Finset.range n <= Finset.range n0 := Finset.range_mono hle
        rw [<- Finset.prod_sdiff hsub]
        have htail_le1 : Finset.prod (Finset.range n0 \ Finset.range n) (fun k => min 1 (r k)) <= 1 := by
          refine Finset.induction_on (Finset.range n0 \ Finset.range n) (by simp) ?_
          intro a s ha ih
          rw [Finset.prod_insert ha]
          have ha1 : min 1 (r a) <= 1 := min_le_left _ _
          have hs0 : 0 <= Finset.prod s (fun k => min 1 (r k)) :=
            Finset.prod_nonneg (fun k _ => hMin_nn k)
          nlinarith
        have hmain_nn : 0 <= Finset.prod (Finset.range n) (fun k => min 1 (r k)) :=
          Finset.prod_nonneg (fun k _ => hMin_nn k)
        nlinarith
      . have hlt : n0 <= n := by omega
        have hsub : Finset.range n0 <= Finset.range n := Finset.range_mono hlt
        rw [<- Finset.prod_sdiff hsub]
        have htail_eq1 : Finset.prod (Finset.range n \ Finset.range n0) (fun k => min 1 (r k)) = 1 := by
          apply Finset.prod_eq_one
          intro k hk
          have hkn0 : Not (k < n0) := by
            have := (Finset.mem_sdiff.mp hk).2
            rwa [Finset.mem_range] at this
          have hge : n0 <= k + 1 := by omega
          exact min_eq_left (hr_ge1 k hge)
        rw [htail_eq1, one_mul]
    linarith
  -- Relate prod_{k=0}^{n-1} (k + 1)^delta to (n!)^delta by induction on n.
  have hFacPow : forall n : Nat,
      Finset.prod (Finset.range n) (fun k => (((k + 1 : Nat) : Real) ^ delta)) =
        ((Nat.factorial n : Real) ^ delta) := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
        rw [Finset.prod_range_succ, ih, Nat.factorial_succ, Nat.cast_mul,
            Real.mul_rpow (by positivity) (by positivity)]
        ring
  -- Combine into M2n n >= c0^2 * cb^(2*n) * (n!)^(2*delta), rescale by cb^(-2*n), apply Thm #50!
  have hScaledUp : forall n : Nat, 1 <= n ->
      M2n n / (cb ^ (2 * n)) <= C1 ^ 2 * (C2 / cb) ^ (2 * n) * ((Nat.factorial n : Real) ^ 2) := by
    intro n hn
    have h1 := hStrong.moment_envelope n hn
    have hcb_pow : 0 < cb ^ (2 * n) := pow_pos hcb (2 * n)
    have hdiv := div_le_div_of_nonneg_right h1 hcb_pow.le
    have hr : C1 ^ 2 * C2 ^ (2 * n) * (Nat.factorial n : Real) ^ 2 / cb ^ (2 * n) =
        C1 ^ 2 * (C2 / cb) ^ (2 * n) * (Nat.factorial n : Real) ^ 2 := by
      rw [div_pow]
      field_simp [hcb_pow.ne']
    linarith
  have hScaledLo : forall n : Nat, 1 <= n ->
      c0 ^ 2 * ((Nat.factorial n : Real) ^ (2 * delta)) <= M2n n / (cb ^ (2 * n)) := by
    intro n hn
    have hSplit :
        Finset.prod (Finset.range n) (fun k => b (k + 1)) =
          (Finset.prod (Finset.range n) r) * (cb ^ n * ((Nat.factorial n : Real) ^ delta)) := by
      rw [<- hFacPow n]
      have hcb_prod : cb ^ n = Finset.prod (Finset.range n) (fun _ => cb) := by simp
      rw [hcb_prod, <- Finset.prod_mul_distrib, <- Finset.prod_mul_distrib]
      apply Finset.prod_congr rfl
      intro k _
      have hkp : (0 : Real) < ((k + 1 : Nat) : Real) := by positivity
      have hden : Ne (cb * (((k + 1 : Nat) : Real) ^ delta)) 0 :=
        (mul_pos hcb (Real.rpow_pos_of_pos hkp delta)).ne'
      change b (k + 1) = (b (k + 1) / (cb * (((k + 1 : Nat) : Real) ^ delta))) *
        (cb * (((k + 1 : Nat) : Real) ^ delta))
      field_simp [hden]
    have hProd_ge : c0 * (cb ^ n * ((Nat.factorial n : Real) ^ delta)) <=
        Finset.prod (Finset.range n) (fun k => b (k + 1)) := by
      rw [hSplit]
      have hfac_nn : 0 <= cb ^ n * ((Nat.factorial n : Real) ^ delta) := by
        positivity [Nat.factorial_pos n]
      exact mul_le_mul_of_nonneg_right (hProdR_ge n) hfac_nn
    have hSq_ge : (c0 * (cb ^ n * ((Nat.factorial n : Real) ^ delta))) ^ 2 <= M2n n := by
      have hl_nn : 0 <= c0 * (cb ^ n * ((Nat.factorial n : Real) ^ delta)) := by
        positivity [Nat.factorial_pos n]
      have hsq := mul_self_le_mul_self hl_nn hProd_ge
      rw [<- sq, <- sq] at hsq
      exact le_trans hsq (hProj n hn)
    have hcb_pow : 0 < cb ^ (2 * n) := pow_pos hcb (2 * n)
    have hSq_eq : (c0 * (cb ^ n * ((Nat.factorial n : Real) ^ delta))) ^ 2 =
        c0 ^ 2 * cb ^ (2 * n) * ((Nat.factorial n : Real) ^ (2 * delta)) := by
      have hfac_nn : (0 : Real) <= (Nat.factorial n : Real) := Nat.cast_nonneg _
      have hpow2 : (((Nat.factorial n : Real) ^ delta) ^ 2) = (Nat.factorial n : Real) ^ (2 * delta) := by
        rw [<- Real.rpow_natCast _ 2, <- Real.rpow_mul hfac_nn]
        congr 1; push_cast; ring
      have hcb2 : (cb ^ n) ^ 2 = cb ^ (2 * n) := by rw [<- pow_mul, mul_comm]
      calc
        (c0 * (cb ^ n * (Nat.factorial n : Real) ^ delta)) ^ 2
            = c0 ^ 2 * (cb ^ n) ^ 2 * ((Nat.factorial n : Real) ^ delta) ^ 2 := by ring
        _ = c0 ^ 2 * cb ^ (2 * n) * (Nat.factorial n : Real) ^ (2 * delta) := by rw [hcb2, hpow2]
    rw [hSq_eq] at hSq_ge
    have hdiv := div_le_div_of_nonneg_right hSq_ge hcb_pow.le
    have hl : c0 ^ 2 * cb ^ (2 * n) * (Nat.factorial n : Real) ^ (2 * delta) / cb ^ (2 * n) =
        c0 ^ 2 * (Nat.factorial n : Real) ^ (2 * delta) := by
      field_simp [hcb_pow.ne']
    linarith
  exact OSTQD_P14.GaloisMourreAndCascade.planar_leibniz_factorial_and_strong_p1a_excludes_p3a_alpha.2.2
    (fun n => M2n n / (cb ^ (2 * n))) C1 (C2 / cb) (c0 ^ 2) delta
    hStrong.C1_pos (div_pos hStrong.C2_pos hcb) (sq_pos_of_pos hc0_pos) hdel hScaledUp hScaledLo

/-- Unified observable gluing discrepancy `Delta_obs := Delta_spat + (1 - F_e)` combining
    the spatial multi-patch holonomy defect `Delta_spat` with the quantum recovery infidelity
    `1 - F_e` (equivalently `Delta_spat + petzInfid` for `petzInfid = 1 - F_e`). -/
def unifiedDeltaObs (deltaSpat fE : Real) : Real :=
  deltaSpat + (1 - fE)

/-- Spatial Multi-Overlap Gluing Input (`H_glue`): for fixed `K >= 3`, the spatial
    multi-patch holonomy / `b_1(K_K)` cocycle gluing defect vanishes as `C1 / N^2`. -/
structure AxiomB1SpatialGluingHyp (spatialDef : Nat -> Real) (C1 : Real) (N1 : Nat) : Prop where
  C1_pos : 0 < C1
  spatial_bound : forall N : Nat, N1 <= N -> 1 <= N -> 0 <= spatialDef N /\ spatialDef N <= C1 / ((N : Real) ^ 2)

/-- Quantum Petz-Recovery Input (`H_Petz`): original-code recovery-loss input bound `1 - F_e <= C2 / N^2`
    (implied by `I(R : A) = I(R : A | B)` for pure isometric encodings, and governed by total Stinespring
    leakage `L = I(R : E) + I(R : A | B) = 2 S(R) - I(R : B)` for general encodings, distinct from
    mixed-state reconstruction loss `1 - F_rec` governed by `I(R : A | B)` alone). -/
structure AxiomB2PetzRecoveryInputHyp (petzInfid : Nat -> Real) (C2 : Real) (N2 : Nat) : Prop where
  C2_pos : 0 < C2
  petz_bound : forall N : Nat, N2 <= N -> 0 <= petzInfid N /\ petzInfid N <= C2 / ((N : Real) ^ 2)

/-- Conditional Continuum Gluing Closure & Independence of Spatial Gluing and Petz Inputs:
    Let the unified observable discrepancy be
      `Delta_obs(N) = unifiedDeltaObs (spatialDef N) (1 - petzInfid N) = spatialDef N + petzInfid N`
    with `petzInfid = 1 - F_e`.
    (i) Independence of `H_glue`: there exists an explicit model satisfying
        `(P-1a /\ P-3a(beta) /\ P-3b)` AND `H_Petz` where `H_glue` FAILS and
        `P-4(beta)` holds (strictly contradicting `P-4(alpha)`);
    (ii) Independence of `H_Petz`: there exists an explicit model satisfying
         `(P-1a /\ P-3a(beta) /\ P-3b)` AND `H_glue` where `H_Petz` FAILS and
         `P-4(beta)` holds (strictly contradicting `P-4(alpha)`);
    (iii) Closure `(H_glue /\ H_Petz) -> P-4(alpha)`: whenever BOTH inputs hold,
          `Delta_obs(N) = unifiedDeltaObs (spatialDef N) (1 - petzInfid N)` unconditionally
          obeys `P4AlphaHyp` with constant `C1 + C2` and threshold `max N1 N2`. -/
theorem continuum_gluing_axiom_b1_b2_independence_and_closure :
    (exists (m : Nat -> Real) (R : Real) (d : Real) (jBand : Prop) (k4 : Nat -> Real) (C : Real)
            (spatialDef petzInfid : Nat -> Real),
      P1aPlanarMomentsCore m R /\
      P3aBetaHyp d jBand /\
      P3bFreeETHCore k4 C /\
      (exists C2 N2, AxiomB2PetzRecoveryInputHyp petzInfid C2 N2) /\
      (forall C1 N1, Not (AxiomB1SpatialGluingHyp spatialDef C1 N1)) /\
      (exists dFW N2, P4BetaHyp (fun N => unifiedDeltaObs (spatialDef N) (1 - petzInfid N)) dFW N2) /\
      (forall Cg N1, Not (P4AlphaHyp (fun N => unifiedDeltaObs (spatialDef N) (1 - petzInfid N)) Cg N1))) /\
    (exists (m : Nat -> Real) (R : Real) (d : Real) (jBand : Prop) (k4 : Nat -> Real) (C : Real)
            (spatialDef petzInfid : Nat -> Real),
      P1aPlanarMomentsCore m R /\
      P3aBetaHyp d jBand /\
      P3bFreeETHCore k4 C /\
      (exists C1 N1, AxiomB1SpatialGluingHyp spatialDef C1 N1) /\
      (forall C2 N2, Not (AxiomB2PetzRecoveryInputHyp petzInfid C2 N2)) /\
      (exists dFW N2, P4BetaHyp (fun N => unifiedDeltaObs (spatialDef N) (1 - petzInfid N)) dFW N2) /\
      (forall Cg N1, Not (P4AlphaHyp (fun N => unifiedDeltaObs (spatialDef N) (1 - petzInfid N)) Cg N1))) /\
    (forall (spatialDef petzInfid : Nat -> Real) (C1 C2 : Real) (N1 N2 : Nat),
      AxiomB1SpatialGluingHyp spatialDef C1 N1 ->
      AxiomB2PetzRecoveryInputHyp petzInfid C2 N2 ->
      P4AlphaHyp (fun N => unifiedDeltaObs (spatialDef N) (1 - petzInfid N)) (C1 + C2) (max N1 N2)) := by
  have hCores := tier4_four_single_cores_nonvacuous
  have hP4Mutex := p4_mutual_exclusion_and_gray_zone.1
  have hDeltaEq : forall a b : Real, unifiedDeltaObs a (1 - b) = a + b := by
    intro a b; dsimp [unifiedDeltaObs]; ring
  have hConstNotInvSq : forall (c0 : Real), 0 < c0 ->
      forall C N0, Not (forall N : Nat, N0 <= N -> 1 <= N -> c0 <= C / ((N : Real) ^ 2)) := by
    intro c0 hc0 C N0 hAll
    cases exists_nat_gt (max 1 (C / c0)) with
    | intro M hM =>
        let N : Nat := max N0 (max M 1)
        have h1 := hAll N (le_max_left _ _) (le_trans (le_max_right _ _) (le_max_right N0 _))
        have hMN : (M : Real) <= (N : Real) := by
          exact_mod_cast (le_trans (le_max_left _ _) (le_max_right N0 _))
        have hN1 : (1 : Real) <= (N : Real) := by
          exact_mod_cast (le_trans (le_max_right _ _) (le_max_right N0 _))
        have hN2 : (N : Real) <= (N : Real) ^ 2 := by nlinarith
        have hN2_pos : 0 < (N : Real) ^ 2 := by nlinarith
        have hC_lt : C < c0 * ((N : Real) ^ 2) := by
          have hgt : C / c0 < (N : Real) := lt_of_le_of_lt (le_max_right _ _) (lt_of_lt_of_le hM hMN)
          have hmul := mul_lt_mul_of_pos_left (lt_of_lt_of_le hgt hN2) hc0
          have hl : c0 * (C / c0) = C := by field_simp [hc0.ne']
          linarith
        have hmul2 := mul_le_mul_of_nonneg_right h1 hN2_pos.le
        have hr : C / ((N : Real) ^ 2) * ((N : Real) ^ 2) = C := by field_simp [hN2_pos.ne']
        linarith
  refine And.intro ?_ (And.intro ?_ ?_)
  . -- Model 1: B1 fails (`spatialDef = 1`, Hodge `b_1(K_K) >= 1` obstruction), B2 holds (`petzInfid = 1/N^2`)
    cases hCores.1 with
    | intro m hm =>
      cases hm with
      | intro R hP1a =>
        cases hCores.2.2.1 with
        | intro k4 hk4 =>
          cases hk4 with
          | intro C hP3b =>
            refine Exists.intro m (Exists.intro R (Exists.intro 1 (Exists.intro True
              (Exists.intro k4 (Exists.intro C (Exists.intro (fun _ => (1 : Real))
                (Exists.intro (fun N => 1 / ((N : Real) ^ 2)) ?_)))))))
            have hB2 : AxiomB2PetzRecoveryInputHyp (fun N => 1 / ((N : Real) ^ 2)) 1 1 :=
              AxiomB2PetzRecoveryInputHyp.mk (by norm_num) (fun N _ => And.intro (by positivity) le_rfl)
            have hNotB1 : forall C1 N1, Not (AxiomB1SpatialGluingHyp (fun _ => (1 : Real)) C1 N1) := by
              intro C1 N1 hB1
              exact hConstNotInvSq 1 (by norm_num) C1 N1 (fun N h1 h2 => (hB1.spatial_bound N h1 h2).2)
            have hP4B : P4BetaHyp (fun N => unifiedDeltaObs (1 : Real) (1 - 1 / ((N : Real) ^ 2))) 1 1 :=
              P4BetaHyp.mk (by norm_num) (fun N _ => by
                rw [hDeltaEq]
                have : 0 <= (1 : Real) / ((N : Real) ^ 2) := by positivity
                linarith)
            have hNotP4A : forall Cg N1, Not (P4AlphaHyp (fun N => unifiedDeltaObs (1 : Real) (1 - 1 / ((N : Real) ^ 2))) Cg N1) :=
              fun Cg N1 hA => hP4Mutex _ Cg 1 N1 1 (And.intro hA hP4B)
            exact And.intro hP1a (And.intro (P3aBetaHyp.mk rfl trivial)
              (And.intro hP3b (And.intro (Exists.intro 1 (Exists.intro 1 hB2))
                (And.intro hNotB1 (And.intro (Exists.intro 1 (Exists.intro 1 hP4B)) hNotP4A)))))
  . -- Model 2: B1 holds (`spatialDef = 1/N^2`), B2 fails (`petzInfid = 3/4`, Bell/Petz infidelity floor)
    cases hCores.1 with
    | intro m hm =>
      cases hm with
      | intro R hP1a =>
        cases hCores.2.2.1 with
        | intro k4 hk4 =>
          cases hk4 with
          | intro C hP3b =>
            refine Exists.intro m (Exists.intro R (Exists.intro 1 (Exists.intro True
              (Exists.intro k4 (Exists.intro C (Exists.intro (fun N => 1 / ((N : Real) ^ 2))
                (Exists.intro (fun _ => (3 / 4 : Real)) ?_)))))))
            have hB1 : AxiomB1SpatialGluingHyp (fun N => 1 / ((N : Real) ^ 2)) 1 1 :=
              AxiomB1SpatialGluingHyp.mk (by norm_num) (fun N _ _ => And.intro (by positivity) le_rfl)
            have hNotB2 : forall C2 N2, Not (AxiomB2PetzRecoveryInputHyp (fun _ => (3 / 4 : Real)) C2 N2) := by
              intro C2 N2 hB2
              exact hConstNotInvSq (3 / 4) (by norm_num) C2 N2 (fun N h1 _ => (hB2.petz_bound N h1).2)
            have hP4B : P4BetaHyp (fun N => unifiedDeltaObs (1 / ((N : Real) ^ 2)) (1 - (3 / 4 : Real))) (3 / 4) 1 :=
              P4BetaHyp.mk (by norm_num) (fun N _ => by
                rw [hDeltaEq]
                have : 0 <= (1 : Real) / ((N : Real) ^ 2) := by positivity
                linarith)
            have hNotP4A : forall Cg N1, Not (P4AlphaHyp (fun N => unifiedDeltaObs (1 / ((N : Real) ^ 2)) (1 - (3 / 4 : Real))) Cg N1) :=
              fun Cg N1 hA => hP4Mutex _ Cg (3 / 4) N1 1 (And.intro hA hP4B)
            exact And.intro hP1a (And.intro (P3aBetaHyp.mk rfl trivial)
              (And.intro hP3b (And.intro (Exists.intro 1 (Exists.intro 1 hB1))
                (And.intro hNotB2 (And.intro (Exists.intro (3 / 4) (Exists.intro 1 hP4B)) hNotP4A)))))
  . -- Closure: (B1 /\ B2) -> P-4(alpha)
    intro spatialDef petzInfid C1 C2 N1 N2 hB1 hB2
    refine P4AlphaHyp.mk (add_pos hB1.C1_pos hB2.C2_pos) ?_
    intro N hN hN1
    rw [hDeltaEq]
    have h1 := (hB1.spatial_bound N (le_trans (le_max_left _ _) hN) hN1).2
    have h2 := (hB2.petz_bound N (le_trans (le_max_right _ _) hN)).2
    have hsum : C1 / ((N : Real) ^ 2) + C2 / ((N : Real) ^ 2) = (C1 + C2) / ((N : Real) ^ 2) := by
      rw [add_div]
    linarith

/-- Real 113-edge directed epistemic dependency list mirroring `verify_10` 1-to-1
    across all 56 registered claim nodes (`22` unconditional `Tier1Classical`,
    `5` `Tier1CondModel`, `2` `Tier2MicroATG`, `9` `Tier3MathBoundary`,
    `9` `Tier4PhysConjecture`, `3` `Tier4MetaConsistency`, `6` `SynthesisHub`). -/
def epistemicEdgesFull : List (Prod ClaimNode ClaimNode) :=
  [ -- Genuine intra-Tier-1 (unconditional -> unconditional) dependencies (10 edges)
    (.T1_LivsicFeshbachKTheory, .T1_WignerSmithChebyshevBK),
    (.T1_GeneralK_RationalWindows, .T1_GeneralK_QRF_Telescoping),
    (.T1_Carleman_Duhamel_PB, .T1_Full9Mat_KMSSDP_ChiralConvex),
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .T1_ScalarFermionCone_SingletObstr),
    (.T1_Carleman_Duhamel_PB, .T1_MetastableBall_DuhamelQuasiKMS),
    (.T1_AllNge4_Galois_ESA, .T1_AllNge3_GaloisClosure),
    (.T1_TwoScaleMourre_Euler, .T1_Entangled65536_Pieri76Cascade),
    (.T1_TwoScaleMourre_Euler, .T1_MourreThetaCancellationNoGo),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T1_BandShell_A3Counterexamples),
    (.T1_FredholmUV_Rank8_OpenTube, .T1_GYMonodromy_DualCaps_NonSeries),
    -- Tier 1 (unconditional) -> Tier 1 Conditional / Model-Measure nodes (6 edges)
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .TM_IMSY50_0FExclusion_Yuk43),
    (.T1_GYMonodromy_DualCaps_NonSeries, .TM_HighT_Tm15_PowerCounting),
    (.T1_Full9D_WeakPoincare_A2_AllM, .TM_R27TubularCollar_GeneralAlpha),
    (.T1_Carleman_Duhamel_PB, .TM_StaticS3_HartreeMeanField),
    (.T1_AllN_RotatingS3_GyroNoGo, .TM_StaticS3_HartreeMeanField),
    (.TM_IMSY50_0FExclusion_Yuk43, .TM_SingleStepEvap_IntegralBregman),
    -- Tier 1 -> Tier 2 (algebraic inputs feeding conditional bridges, 4 edges)
    (.T1_Entangled65536_Pieri76Cascade, .T2_ATG_I_ChevalleyResultantFGR),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T2_ATG_I_ChevalleyResultantFGR),
    (.T1_Full9D_WeakPoincare_A2_AllM, .T2_ATG_II_SpinorIdealCodimA2),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T2_ATG_II_SpinorIdealCodimA2),
    -- Tier 1 / Tier 1B -> Tier 4 Conjectures (22 edges)
    (.T1_Carleman_Duhamel_PB, .T4_Core_P1a_PlanarMoments),
    (.T1_BandShell_A3Counterexamples, .T4_Core_P1a_PlanarMoments),
    (.T1_MetastableBall_DuhamelQuasiKMS, .T4_Core_P1a_PlanarMoments),
    (.TM_IMSY50_0FExclusion_Yuk43, .T4_Core_P2_0_IMSYLead),
    (.T1_MetastableBall_DuhamelQuasiKMS, .T4_Core_P2_0_IMSYLead),
    (.T1_KMSCumulant_DirectInt_III1, .T4_Core_P3b_FreeETH),
    (.T1_Entangled65536_Pieri76Cascade, .T4_Core_P3c_CascadeA2),
    (.T1_Full9D_WeakPoincare_A2_AllM, .T4_Core_P3c_CascadeA2),
    (.TM_R27TubularCollar_GeneralAlpha, .T4_Core_P3c_CascadeA2),
    (.T1_GYMonodromy_DualCaps_NonSeries, .T4_Branch_P1b_SignPhase),
    (.TM_HighT_Tm15_PowerCounting, .T4_Branch_P1b_SignPhase),
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .T4_Branch_P2_NLO_Deconf),
    (.T1_ScalarFermionCone_SingletObstr, .T4_Branch_P2_NLO_Deconf),
    (.T4_Core_P2_0_IMSYLead, .T4_Branch_P2_NLO_Deconf),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .T4_Branch_P3a_LanczosHSMI),
    (.T1_GeneralK_RationalWindows, .T4_Branch_P3a_LanczosHSMI),
    (.T1_BandShell_A3Counterexamples, .T4_Branch_P3a_LanczosHSMI),
    (.T1_GeneralK_RationalWindows, .T4_Branch_P4_HorizonGluing),
    (.T1_GeneralK_Hodge_EdgeNoGo, .T4_Branch_P4_HorizonGluing),
    (.T1_4SUSY_Petz_Singleton, .T4_Branch_P4_HorizonGluing),
    (.T4_Core_P2_0_IMSYLead, .T4_Obs2_ParikhWilczek),
    (.TM_SingleStepEvap_IntegralBregman, .T4_Obs2_ParikhWilczek),
    -- Tier 1 / Tier 4 -> Tier 4 Predicate Meta-Consistency Theorems (13 edges)
    (.T4_Branch_P1b_SignPhase, .T4M_Branching16_MutexGrayZones),
    (.T4_Branch_P2_NLO_Deconf, .T4M_Branching16_MutexGrayZones),
    (.T4_Branch_P3a_LanczosHSMI, .T4M_Branching16_MutexGrayZones),
    (.T4_Branch_P4_HorizonGluing, .T4M_Branching16_MutexGrayZones),
    (.T4_Core_P1a_PlanarMoments, .T4M_StrongP1a_Excludes_P3aAlpha),
    (.T4_Branch_P3a_LanczosHSMI, .T4M_StrongP1a_Excludes_P3aAlpha),
    (.T1_BandShell_A3Counterexamples, .T4M_StrongP1a_Excludes_P3aAlpha),
    (.T1_KMSCumulant_DirectInt_III1, .T4M_ContinuumGluing_PredicateMeta),
    (.T1_4SUSY_Petz_Singleton, .T4M_ContinuumGluing_PredicateMeta),
    (.T4_Core_P1a_PlanarMoments, .T4M_ContinuumGluing_PredicateMeta),
    (.T4_Branch_P3a_LanczosHSMI, .T4M_ContinuumGluing_PredicateMeta),
    (.T4_Core_P3b_FreeETH, .T4M_ContinuumGluing_PredicateMeta),
    (.T4_Branch_P4_HorizonGluing, .T4M_ContinuumGluing_PredicateMeta),
    -- Tier 1 (unconditional, 22 nodes) -> Section Hubs (22 edges)
    (.T1_LivsicFeshbachKTheory, .HUB_Sec2_DiamondGluing),
    (.T1_WignerSmithChebyshevBK, .HUB_Sec2_DiamondGluing),
    (.T1_GeneralK_RationalWindows, .HUB_Sec2_DiamondGluing),
    (.T1_GeneralK_QRF_Telescoping, .HUB_Sec2_DiamondGluing),
    (.T1_GeneralK_Hodge_EdgeNoGo, .HUB_Sec2_DiamondGluing),
    (.T1_4SUSY_Petz_Singleton, .HUB_Sec2_DiamondGluing),
    (.T1_KMSCumulant_DirectInt_III1, .HUB_Sec2_DiamondGluing),
    (.T1_Carleman_Duhamel_PB, .HUB_Sec3_KMSSDP_Thermo),
    (.T1_Full9Mat_KMSSDP_ChiralConvex, .HUB_Sec3_KMSSDP_Thermo),
    (.T1_ScalarFermionCone_SingletObstr, .HUB_Sec3_KMSSDP_Thermo),
    (.T1_MetastableBall_DuhamelQuasiKMS, .HUB_Sec3_KMSSDP_Thermo),
    (.T1_AllNge4_Galois_ESA, .HUB_Sec4_Galois_Cascade),
    (.T1_AllNge3_GaloisClosure, .HUB_Sec4_Galois_Cascade),
    (.T1_TwoScaleMourre_Euler, .HUB_Sec4_Galois_Cascade),
    (.T1_MourreThetaCancellationNoGo, .HUB_Sec4_Galois_Cascade),
    (.T1_Entangled65536_Pieri76Cascade, .HUB_Sec4_Galois_Cascade),
    (.T1_PlanarLP_KS_Lanczos_ATGNoGo, .HUB_Sec4_Galois_Cascade),
    (.T1_BandShell_A3Counterexamples, .HUB_Sec4_Galois_Cascade),
    (.T1_FredholmUV_Rank8_OpenTube, .HUB_Sec5_Pfaffian_Caps),
    (.T1_GYMonodromy_DualCaps_NonSeries, .HUB_Sec5_Pfaffian_Caps),
    (.T1_Full9D_WeakPoincare_A2_AllM, .HUB_Sec6_WeakPoincare_S3),
    (.T1_AllN_RotatingS3_GyroNoGo, .HUB_Sec6_WeakPoincare_S3),
    -- Tier 1B Conditional / Model-Measure (5 nodes) -> Section Hubs (5 edges)
    (.TM_IMSY50_0FExclusion_Yuk43, .HUB_Sec3_KMSSDP_Thermo),
    (.TM_HighT_Tm15_PowerCounting, .HUB_Sec5_Pfaffian_Caps),
    (.TM_R27TubularCollar_GeneralAlpha, .HUB_Sec6_WeakPoincare_S3),
    (.TM_StaticS3_HartreeMeanField, .HUB_Sec6_WeakPoincare_S3),
    (.TM_SingleStepEvap_IntegralBregman, .HUB_Sec6_WeakPoincare_S3),
    -- Tier 2 / Tier 3 / Tier 4 / Tier 4 Meta -> Hubs + bridge hypotheses (26 edges)
    (.T2_ATG_I_ChevalleyResultantFGR, .HUB_Sec4_Galois_Cascade),
    (.T2_ATG_II_SpinorIdealCodimA2, .HUB_Sec6_WeakPoincare_S3),
    (.T3_Res1_UntruncatedGNS_TypeIII1, .HUB_Sec2_DiamondGluing),
    (.T3_Res2_BareOmega0_KMSTightness, .HUB_Sec3_KMSSDP_Thermo),
    (.T3_Res3_GlobalSigmaSC_EmbeddedEV, .HUB_Sec4_Galois_Cascade),
    (.T3_Res4_DeepIR_PfaffianReweight, .HUB_Sec5_Pfaffian_Caps),
    (.T3_Res5_FullL2_WeakPoincare_NonlinS3, .HUB_Sec6_WeakPoincare_S3),
    (.T3_Res6_Mathlib4_5Pillars, .HUB_Sec7_4TierRoadmap),
    (.T3_Hyp_Thm3_BFSSModularMixing, .T4_Branch_P4_HorizonGluing),
    (.T3_Hyp_Thm3_BFSSModularMixing, .HUB_Sec2_DiamondGluing),
    (.T3_Hyp_Thm6b_PartitionBarrier, .T4_Core_P2_0_IMSYLead),
    (.T3_Hyp_Thm6b_PartitionBarrier, .HUB_Sec3_KMSSDP_Thermo),
    (.T3_Hyp_Thm12_GeneralPsiBregman, .T4_Obs2_ParikhWilczek),
    (.T3_Hyp_Thm12_GeneralPsiBregman, .HUB_Sec6_WeakPoincare_S3),
    (.T4_Core_P1a_PlanarMoments, .HUB_Sec3_KMSSDP_Thermo),
    (.T4_Core_P2_0_IMSYLead, .HUB_Sec3_KMSSDP_Thermo),
    (.T4_Core_P3b_FreeETH, .HUB_Sec2_DiamondGluing),
    (.T4_Core_P3c_CascadeA2, .HUB_Sec6_WeakPoincare_S3),
    (.T4_Branch_P1b_SignPhase, .HUB_Sec5_Pfaffian_Caps),
    (.T4_Branch_P2_NLO_Deconf, .HUB_Sec3_KMSSDP_Thermo),
    (.T4_Branch_P3a_LanczosHSMI, .HUB_Sec4_Galois_Cascade),
    (.T4_Branch_P4_HorizonGluing, .HUB_Sec2_DiamondGluing),
    (.T4_Obs2_ParikhWilczek, .HUB_Sec6_WeakPoincare_S3),
    (.T4M_Branching16_MutexGrayZones, .HUB_Sec7_4TierRoadmap),
    (.T4M_StrongP1a_Excludes_P3aAlpha, .HUB_Sec4_Galois_Cascade),
    (.T4M_ContinuumGluing_PredicateMeta, .HUB_Sec2_DiamondGluing),
    -- Section Hubs -> Master Sec 7 Hub (5 edges)
    (.HUB_Sec2_DiamondGluing, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec3_KMSSDP_Thermo, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec4_Galois_Cascade, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec5_Pfaffian_Caps, .HUB_Sec7_4TierRoadmap),
    (.HUB_Sec6_WeakPoincare_S3, .HUB_Sec7_4TierRoadmap)
  ]

/-- Full 56-node, 113-edge 4-tier epistemic DAG integrity theorem (synced 1-to-1 with `verify_10`):
    (i) exact exhaustive 56-node inventory (`allClaimNodes.length = 56`, `Nodup`, every
        `ClaimNode` constructor listed) with exact 7-tier counts (`22, 5, 2, 9, 9, 3, 6`);
    (ii) exact edge count 113 with zero duplicate edges (`Nodup`) and zero self-loops;
    (iii) 0% contamination into unconditional `Tier1Classical` from ALL 6 non-`Tier1Classical`
          tiers (`isTier1Clean = true`);
    (iv) strict topological rank monotonicity (`isRankMonotone = true`, proving acyclicity);
    (v) all 6 non-`Tier1Classical` tier contamination NCs + all 3 bridge-hypothesis upward NCs
        + cycle NC immediately rejected, AND unconditional proof that NO strict topological
        ranking `r : ClaimNode -> Nat` can exist once the back-edge
        `HUB_Sec7_4TierRoadmap -> T1_LivsicFeshbachKTheory` is added (genuine directed 3-cycle). -/
theorem epistemic_dag_56node_noncontamination_and_acyclicity :
    (allClaimNodes.length = 56 /\
      allClaimNodes.Nodup /\
      (forall n : ClaimNode, Membership.mem allClaimNodes n) /\
      (allClaimNodes.filter (fun n => tierOf n == .Tier1Classical)).length = 22 /\
      (allClaimNodes.filter (fun n => tierOf n == .Tier1CondModel)).length = 5 /\
      (allClaimNodes.filter (fun n => tierOf n == .Tier2MicroATG)).length = 2 /\
      (allClaimNodes.filter (fun n => tierOf n == .Tier3MathBoundary)).length = 9 /\
      (allClaimNodes.filter (fun n => tierOf n == .Tier4PhysConjecture)).length = 9 /\
      (allClaimNodes.filter (fun n => tierOf n == .Tier4MetaConsistency)).length = 3 /\
      (allClaimNodes.filter (fun n => tierOf n == .SynthesisHub)).length = 6) /\
    (epistemicEdgesFull.length = 113 /\
      epistemicEdgesFull.Nodup /\
      epistemicEdgesFull.all (fun e => decide (Ne e.1 e.2)) = true /\
      isTier1Clean epistemicEdgesFull = true /\
      isRankMonotone epistemicEdgesFull = true /\
      isTier1Clean ((.TM_R27TubularCollar_GeneralAlpha, .T1_Full9D_WeakPoincare_A2_AllM) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T2_ATG_I_ChevalleyResultantFGR, .T1_Entangled65536_Pieri76Cascade) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T3_Res4_DeepIR_PfaffianReweight, .T1_GYMonodromy_DualCaps_NonSeries) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T4_Branch_P4_HorizonGluing, .T1_4SUSY_Petz_Singleton) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T4M_ContinuumGluing_PredicateMeta, .T1_KMSCumulant_DirectInt_III1) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.HUB_Sec2_DiamondGluing, .T1_LivsicFeshbachKTheory) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T3_Hyp_Thm3_BFSSModularMixing, .T1_KMSCumulant_DirectInt_III1) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T3_Hyp_Thm6b_PartitionBarrier, .T1_MetastableBall_DuhamelQuasiKMS) :: epistemicEdgesFull) = false /\
      isTier1Clean ((.T3_Hyp_Thm12_GeneralPsiBregman, .T1_Full9Mat_KMSSDP_ChiralConvex) :: epistemicEdgesFull) = false /\
      isRankMonotone ((.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) :: epistemicEdgesFull) = false) /\
    (forall r : ClaimNode -> Nat,
      Not (forall e : Prod ClaimNode ClaimNode,
        Membership.mem ((.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) :: epistemicEdgesFull) e ->
        r e.1 < r e.2)) := by
  refine And.intro ?_ (And.intro (by decide) ?_)
  . refine And.intro (by decide) (And.intro (by decide) (And.intro ?_ (by decide)))
    intro n
    cases n <;> simp [allClaimNodes]
  . intro r hr
    have hm1 : Membership.mem ((.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) :: epistemicEdgesFull)
        (.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) := by decide
    have hm2 : Membership.mem ((.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) :: epistemicEdgesFull)
        (.T1_LivsicFeshbachKTheory, .HUB_Sec2_DiamondGluing) := by decide
    have hm3 : Membership.mem ((.HUB_Sec7_4TierRoadmap, .T1_LivsicFeshbachKTheory) :: epistemicEdgesFull)
        (.HUB_Sec2_DiamondGluing, .HUB_Sec7_4TierRoadmap) := by decide
    have h1 := hr _ hm1
    have h2 := hr _ hm2
    have h3 := hr _ hm3
    dsimp only at h1 h2 h3
    omega

/-- Direct Strong `P-1a` Exponential-Moment Ratio Test Without Power-Law `b_n` Assumption
    (Sec. 4.2, Prop. 3(b) & App. C.11):
    Under `M_{2n} <= C1^2 * C2^(2n) * (n!)^2`, the exponential-moment comparison series
    `sum_{n >= 1} (a * C2)^(2n) * (n!)^2 / (2n)!` has exact adjacent-term ratio
    `((a * C2)^2) * (n + 1) / (2 * (2n + 1))`:
    (i) exact factorial step identity `(a * C2)^(2*(n+1)) * ((n+1)!)^2 / (2*(n+1))! =
        ((a * C2)^2 * (n + 1) / (2 * (2n + 1))) * ((a * C2)^(2*n) * (n!)^2 / (2n)!)`;
    (ii) for every `C2 > 0` and every `0 < a < 2 / C2`, the asymptotic ratio `(a * C2)^2 / 4 < 1`,
         and there exists `N0 : Nat` such that for all `n >= N0`, the exact term ratio obeys
         `(a * C2)^2 * (n + 1) / (2 * (2n + 1)) <= ((a * C2)^2 + 4) / 8 < 1`
         (certifying geometric convergence of the exponential-moment majorant directly from
         Strong `P-1a` on that observable, which analytically forces `J(w) = -infinity`
         without assuming power-law Lanczos growth; hence Strong `P-1a` must be scoped strictly
         to the bare observable to preserve `P-3a(beta)` band-shell rescue). -/
theorem strong_p1a_direct_exponential_moment_ratio_lt_one
    (a C2 : Real) (ha : 0 < a) (hC2 : 0 < C2) (hbound : a < 2 / C2) :
    let term : Nat -> Real := fun n =>
      (a * C2) ^ (2 * n) * ((Nat.factorial n : Real) ^ 2) / (Nat.factorial (2 * n) : Real)
    (a * C2) ^ 2 / 4 < 1 /\
    (forall n : Nat,
      term (n + 1) = ((a * C2) ^ 2 * ((n + 1 : Real) / (2 * (2 * (n : Real) + 1)))) * term n) /\
    (exists N0 : Nat, forall n : Nat, N0 <= n ->
      (a * C2) ^ 2 * ((n + 1 : Real) / (2 * (2 * (n : Real) + 1))) <= ((a * C2) ^ 2 + 4) / 8 /\
      ((a * C2) ^ 2 + 4) / 8 < 1) := by
  intro term
  have hac_pos : 0 < a * C2 := mul_pos ha hC2
  have hac_lt2 : a * C2 < 2 := by
    have hmul := mul_lt_mul_of_pos_right hbound hC2
    have hr : (2 / C2) * C2 = 2 := by field_simp [hC2.ne']
    linarith
  have hr_lt4 : (a * C2) ^ 2 < 4 := by nlinarith
  have hmid_lt1 : ((a * C2) ^ 2 + 4) / 8 < 1 := by linarith
  refine And.intro (by linarith) (And.intro ?_ ?_)
  . intro n
    dsimp [term]
    have hfac_n : (Nat.factorial (n + 1) : Real) = ((n : Real) + 1) * (Nat.factorial n : Real) := by
      rw [Nat.factorial_succ]; push_cast; ring
    have hfac_2n : (Nat.factorial (2 * (n + 1)) : Real) =
        (2 * (n : Real) + 2) * (2 * (n : Real) + 1) * (Nat.factorial (2 * n) : Real) := by
      rw [show 2 * (n + 1) = (2 * n + 1) + 1 by omega, Nat.factorial_succ, Nat.factorial_succ]
      push_cast; ring
    have h2n_pos : (0 : Real) < (Nat.factorial (2 * n) : Real) := by
      exact_mod_cast Nat.factorial_pos (2 * n)
    have h2n1_pos : (0 : Real) < 2 * (n : Real) + 1 := by positivity
    have h2n2_pos : (0 : Real) < 2 * (n : Real) + 2 := by positivity
    rw [hfac_n, hfac_2n, show 2 * (n + 1) = 2 * n + 2 by omega, pow_add]
    field_simp [h2n_pos.ne', h2n1_pos.ne', h2n2_pos.ne']
  . have hgap : 0 < 4 - (a * C2) ^ 2 := by linarith
    cases exists_nat_gt ((a * C2) ^ 2 / (4 - (a * C2) ^ 2)) with
    | intro N0 hN0 =>
        refine Exists.intro N0 ?_
        intro n hn
        refine And.intro ?_ hmid_lt1
        have hN0n : (N0 : Real) <= (n : Real) := by exact_mod_cast hn
        have hden : 0 < 2 * (2 * (n : Real) + 1) := by positivity
        have hgt : (a * C2) ^ 2 / (4 - (a * C2) ^ 2) < (n : Real) := lt_of_lt_of_le hN0 hN0n
        have hmul := mul_lt_mul_of_pos_right hgt hgap
        have hgap2 : 0 < 4 - a ^ 2 * C2 ^ 2 := by nlinarith
        have hl : (a * C2) ^ 2 / (4 - (a * C2) ^ 2) * (4 - (a * C2) ^ 2) = (a * C2) ^ 2 := by
          field_simp [hgap2.ne']
        have hkey : (a * C2) ^ 2 < (n : Real) * (4 - (a * C2) ^ 2) := by linarith
        have hnum : (a * C2) ^ 2 * ((n : Real) + 1) <=
            (((a * C2) ^ 2 + 4) / 8) * (2 * (2 * (n : Real) + 1)) := by
          nlinarith [hkey, hr_lt4]
        calc
          (a * C2) ^ 2 * (((n : Real) + 1) / (2 * (2 * (n : Real) + 1)))
              = ((a * C2) ^ 2 * ((n : Real) + 1)) / (2 * (2 * (n : Real) + 1)) := by ring
          _ <= ((((a * C2) ^ 2 + 4) / 8) * (2 * (2 * (n : Real) + 1))) /
                 (2 * (2 * (n : Real) + 1)) := div_le_div_of_nonneg_right hnum hden.le
          _ = ((a * C2) ^ 2 + 4) / 8 := by field_simp [hden.ne']

/-- Explicit Same-Sequence Coupling Predicate Between Strong `P-1a` and `P-3a` (Sec. 7.4, Thm. 15(g)):
    Links the moment envelope `StrongP1aLeibnizCore M2n C1 C2`, the normalized growth lower bound
    `c * (n!)^(2 * d) <= M2n n` (`c > 0`, `n >= 1`), and the branch predicate (`P3aAlphaHyp d j` for
    `b3 = true`, `P3aBetaHyp d j` for `b3 = false`) on the SAME sequence `M2n` and SAME exponent `d`. -/
def LinkedStrongP1aP3a (b3 : Bool) : Prop :=
  exists (M2n : Nat -> Real) (C1 C2 c d : Real) (j : Prop),
    0 < c /\
    StrongP1aLeibnizCore M2n C1 C2 /\
    (forall n : Nat, 1 <= n -> c * ((Nat.factorial n : Real) ^ (2 * d)) <= M2n n) /\
    (if b3 then P3aAlphaHyp d j else P3aBetaHyp d j)

/-- Unlinked Reduced-Predicate Coexistence Counterexample (Sec. 7.4, Thm. 15(g)):
    Because `StrongP1aLeibnizCore` and `P3aAlphaHyp` share no syntactic fields, merely conjoining
    an independent `StrongP1aLeibnizCore` witness (`M2n n = (n!)^2`, `C1 = C2 = 1`) with the
    reduced-predicate branch hypotheses:
    (i) satisfies both `StrongP1aLeibnizCore` and `P3aAlphaHyp (6 / 5) True` simultaneously
        (claiming no physical spectral realization of this pair),
    (ii) leaves all 16 abstract branch combinations simultaneously realizable alongside all 4 cores,
    (iii) necessarily violates the linked normalized lower bound `c * (n!)^(2 * (6/5)) <= (n!)^2`. -/
theorem unlinked_strong_p1a_and_p3a_alpha_coexistence :
    (StrongP1aLeibnizCore (fun n => ((Nat.factorial n : Real) ^ 2)) 1 1 /\
      P3aAlphaHyp (6 / 5) True) /\
    (all16BranchTuples.length = 16 /\ all16BranchTuples.Nodup /\
      (forall b1 b2 b3 b4 : Bool,
        StrongP1aLeibnizCore (fun n => ((Nat.factorial n : Real) ^ 2)) 1 1 /\
        (exists m R, P1aPlanarMomentsCore m R) /\
        (exists k4 C, P3bFreeETHCore k4 C) /\
        (exists g gMin, P3cCascadeA2Core g gMin) /\
        (exists (e : Real -> Real) (c0 : Real),
          let eLead : Real -> Real := fun t => c0 * t ^ (14 / 5 : Real)
          P20IMSYLeadCore e c0 /\
          (if b2 then exists c1 C2 t1, P2AlphaHyp e eLead c1 C2 t1
           else exists p d0 t2, P2BetaHyp e eLead p d0 t2)) /\
        (if b1 then exists f c0 N1, P1bAlphaHyp f c0 N1
         else exists f Cb cs N2, P1bBetaHyp f Cb cs N2) /\
        (if b3 then exists (d : Real) (jBare : Prop), P3aAlphaHyp d jBare
         else exists (d : Real) (jBand : Prop), P3aBetaHyp d jBand) /\
        (if b4 then exists def_ Cg N1, P4AlphaHyp def_ Cg N1
         else exists def_ dFW N2, P4BetaHyp def_ dFW N2))) /\
    Not (exists c : Real, 0 < c /\
      forall n : Nat, 1 <= n ->
        c * ((Nat.factorial n : Real) ^ (2 * (6 / 5 : Real))) <= ((Nat.factorial n : Real) ^ 2)) := by
  have hUnl : StrongP1aLeibnizCore (fun n => ((Nat.factorial n : Real) ^ 2)) 1 1 /\
      P3aAlphaHyp (6 / 5) True := by
    refine And.intro ?_ (P3aAlphaHyp.mk (by norm_num) (by norm_num) trivial)
    refine StrongP1aLeibnizCore.mk (by norm_num) (by norm_num) ?_
    intro n _
    simp
  have h16 := all_16_branch_combinations_and_4_cores_simultaneously_realizable
  refine And.intro hUnl (And.intro ?_ ?_)
  . exact And.intro h16.1 (And.intro h16.2.1 (fun a b c d => And.intro hUnl.1 (h16.2.2 a b c d)))
  . intro hEx
    cases hEx with
    | intro c hRest =>
        cases hRest with
        | intro hc hLo =>
            exact strong_p1a_conditional_exclusion_of_p3a_alpha.1
              (fun n => ((Nat.factorial n : Real) ^ 2)) 1 1 c (6 / 5) True hc hUnl.1 hLo hUnl.2

/-- Linked Same-Sequence Equivalence and 8/16 Filter Theorem (Sec. 7.4, Thm. 15(g)):
    When the Strong `P-1a` envelope and normalized growth lower bound are linked on the SAME
    sequence `M2n` and SAME exponent `d` via `LinkedStrongP1aP3a b3`:
    (i) `LinkedStrongP1aP3a b3 <-> b3 = false` (exclusively the `P-3a(beta)` branch),
    (ii) `LinkedStrongP1aP3a b3 <-> (!b3) = true` matching the tuple filter, and
    (iii) filtering all 16 abstract branch tuples by `!t.2.2.1` yields exact cardinality 8. -/
theorem linked_strong_p1a_p3a_iff_beta_and_eight_tuples :
    (forall b3 : Bool, LinkedStrongP1aP3a b3 <-> b3 = false) /\
    (forall b3 : Bool, LinkedStrongP1aP3a b3 <-> (!b3) = true) /\
    (all16BranchTuples.filter (fun t => !t.2.2.1)).length = 8 := by
  have hIff : forall b3 : Bool, LinkedStrongP1aP3a b3 <-> b3 = false := by
    intro b3
    have h := strong_p1a_conditional_exclusion_of_p3a_alpha
    cases b3
    . exact Iff.intro (fun _ => rfl) (fun _ => h.2.1)
    . refine Iff.intro ?_ (fun htf => by cases htf)
      intro hL
      cases hL with
      | intro M h1 =>
        cases h1 with
        | intro C1 h2 =>
          cases h2 with
          | intro C2 h3 =>
            cases h3 with
            | intro c h4 =>
              cases h4 with
              | intro d h5 =>
                cases h5 with
                | intro j h6 =>
                  cases h6 with
                  | intro hc h7 =>
                    cases h7 with
                    | intro hs h8 =>
                      cases h8 with
                      | intro hl ha =>
                        exact False.elim (h.1 M C1 C2 c d j hc hs hl ha)
  refine And.intro hIff (And.intro ?_ strong_p1a_conditional_exclusion_of_p3a_alpha.2.2)
  intro b3
  rw [hIff b3]
  cases b3 <;> decide

/-- Full 4-Core + 4-Branch Conjunction with Linked Third Branch (Sec. 7.4, Thm. 15(g)):
    Replaces the independent third-branch witness in the 16-case theorem by the
    same-sequence/same-exponent linked predicate `LinkedStrongP1aP3a b3`. -/
def LinkedBranchSystemCompatible (b1 b2 b3 b4 : Bool) : Prop :=
  (exists m R, P1aPlanarMomentsCore m R) /\
  (exists k4 C, P3bFreeETHCore k4 C) /\
  (exists g gMin, P3cCascadeA2Core g gMin) /\
  (exists (e : Real -> Real) (c0 : Real),
    let eLead : Real -> Real := fun t => c0 * t ^ (14 / 5 : Real)
    P20IMSYLeadCore e c0 /\
    (if b2 then exists c1 C2 t1, P2AlphaHyp e eLead c1 C2 t1
     else exists p d0 t2, P2BetaHyp e eLead p d0 t2)) /\
  (if b1 then exists f c0 N1, P1bAlphaHyp f c0 N1
   else exists f Cb cs N2, P1bBetaHyp f Cb cs N2) /\
  LinkedStrongP1aP3a b3 /\
  (if b4 then exists def_ Cg N1, P4AlphaHyp def_ Cg N1
   else exists def_ dFW N2, P4BetaHyp def_ dFW N2)

/-- Full Conjunction Compatibility Equivalence and 8/16 Tuple Filter (Sec. 7.4, Thm. 15(g)):
    Machine-checks on the complete 4-core + 4-branch conjunction `LinkedBranchSystemCompatible`
    that satisfiability holds iff `b3 = false` (`P-3a(beta)`), matching the Boolean filter
    `!t.2.2.1` over `all16BranchTuples` with exact surviving length 8. -/
theorem linked_branch_system_compatible_iff_and_full_filter :
    (forall b1 b2 b3 b4 : Bool, LinkedBranchSystemCompatible b1 b2 b3 b4 <-> b3 = false) /\
    (forall t : Prod Bool (Prod Bool (Prod Bool Bool)),
      LinkedBranchSystemCompatible t.1 t.2.1 t.2.2.1 t.2.2.2 <-> (!t.2.2.1) = true) /\
    (all16BranchTuples.filter (fun t => !t.2.2.1)).length = 8 := by
  have hCompat : forall b1 b2 b3 b4 : Bool,
      LinkedBranchSystemCompatible b1 b2 b3 b4 <-> b3 = false := by
    intro b1 b2 b3 b4
    have h16 := all_16_branch_combinations_and_4_cores_simultaneously_realizable.2.2 b1 b2 b3 b4
    have hLink := linked_strong_p1a_p3a_iff_beta_and_eight_tuples.1 b3
    unfold LinkedBranchSystemCompatible
    refine Iff.intro ?_ ?_
    . intro hSys
      exact hLink.mp hSys.2.2.2.2.2.1
    . intro hb3
      exact And.intro h16.1 (And.intro h16.2.1 (And.intro h16.2.2.1
        (And.intro h16.2.2.2.1 (And.intro h16.2.2.2.2.1
          (And.intro (hLink.mpr hb3) h16.2.2.2.2.2.2)))))
  refine And.intro hCompat (And.intro ?_ linked_strong_p1a_p3a_iff_beta_and_eight_tuples.2.2)
  intro t
  rw [hCompat t.1 t.2.1 t.2.2.1 t.2.2.2]
  cases t.2.2.1 <;> decide

/-- Geometric-Factor Scaled Lower-Bound Exclusion (Sec. 4.2, Prop. 3(b) & Sec. 7.4, Thm. 15(g)):
    Retaining an explicit geometric factor `q ^ (2 * n)` (`q > 0`) in the moment lower bound
    (arising directly from Jacobi lower bounds `b_k >= q * k ^ d` via shortest-path projection
    `M_{2n} >= q^(2n) * (n!)^(2d)`, absorbing finitely many initial positive `b_k` into `c > 0`)
    still strictly excludes `P3aAlphaHyp d j` under `StrongP1aLeibnizCore M C1 C2` by rescaling
    `M'(n) := M(n) / q^(2n)` and `C2' := C2 / q`. -/
theorem strong_p1a_scaled_geometric_lower_bound_exclusion
    (M : Nat -> Real) (C1 C2 c q d : Real) (j : Prop)
    (hc : 0 < c) (hq : 0 < q) (hu : StrongP1aLeibnizCore M C1 C2)
    (hl : forall n : Nat, 1 <= n ->
      c * ((Nat.factorial n : Real) ^ (2 * d)) * q ^ (2 * n) <= M n) :
    Not (P3aAlphaHyp d j) := by
  let M' : Nat -> Real := fun n => M n / q ^ (2 * n)
  apply strong_p1a_conditional_exclusion_of_p3a_alpha.1 M' C1 (C2 / q) c d j hc
  . refine StrongP1aLeibnizCore.mk hu.C1_pos (div_pos hu.C2_pos hq) ?_
    intro n hn
    have hq_pos : (0 : Real) < q ^ (2 * n) := pow_pos hq (2 * n)
    have hq_ne : Not (q ^ (2 * n) = 0) := hq_pos.ne'
    have hEq :
        C1 ^ 2 * (C2 / q) ^ (2 * n) * ((Nat.factorial n : Real) ^ 2) =
        (C1 ^ 2 * C2 ^ (2 * n) * ((Nat.factorial n : Real) ^ 2)) / q ^ (2 * n) := by
      rw [div_pow]
      field_simp [hq_ne]
    dsimp [M']
    rw [hEq]
    exact div_le_div_of_nonneg_right (hu.moment_envelope n hn) hq_pos.le
  . intro n hn
    have hq_pos : (0 : Real) < q ^ (2 * n) := pow_pos hq (2 * n)
    have hq_ne : Not (q ^ (2 * n) = 0) := hq_pos.ne'
    have hEq :
        c * ((Nat.factorial n : Real) ^ (2 * d)) =
        (c * ((Nat.factorial n : Real) ^ (2 * d)) * q ^ (2 * n)) / q ^ (2 * n) := by
      field_simp [hq_ne]
    dsimp [M']
    rw [hEq]
    exact div_le_div_of_nonneg_right (hl n hn) hq_pos.le

/-- Fixed-Scale Geometric-Factor Linked Third Branch (Sec. 7.4, Thm. 15(g)):
    Fixes any positive geometric scale `q > 0` OUTSIDE the existential witnesses `(M, C1, C2, c, d, j)`
    for both the alpha (`b3 = true`) and beta (`b3 = false`) branches. -/
def ScaledLinkedStrongP1aP3a (q : Real) (b3 : Bool) : Prop :=
  exists (M : Nat -> Real) (C1 C2 c d : Real) (j : Prop),
    0 < c /\
    StrongP1aLeibnizCore M C1 C2 /\
    (forall n : Nat, 1 <= n ->
      c * ((Nat.factorial n : Real) ^ (2 * d)) * q ^ (2 * n) <= M n) /\
    (if b3 then P3aAlphaHyp d j else P3aBetaHyp d j)

/-- Full 4-Core + 4-Branch Conjunction at Fixed Positive Scale `q > 0` (Sec. 7.4, Thm. 15(g)):
    Replaces the third branch of the full 4-core + 4-branch system with `ScaledLinkedStrongP1aP3a q b3`
    holding `q > 0` fixed outside all existential witnesses. -/
def ScaledLinkedBranchSystemCompatible (q : Real) (b1 b2 b3 b4 : Bool) : Prop :=
  (exists m R, P1aPlanarMomentsCore m R) /\
  (exists k4 C, P3bFreeETHCore k4 C) /\
  (exists g gMin, P3cCascadeA2Core g gMin) /\
  (exists (e : Real -> Real) (c0 : Real),
    let eLead : Real -> Real := fun t => c0 * t ^ (14 / 5 : Real)
    P20IMSYLeadCore e c0 /\
    (if b2 then exists c1 C2 t1, P2AlphaHyp e eLead c1 C2 t1
     else exists p d0 t2, P2BetaHyp e eLead p d0 t2)) /\
  (if b1 then exists f c0 N1, P1bAlphaHyp f c0 N1
   else exists f Cb cs N2, P1bBetaHyp f Cb cs N2) /\
  ScaledLinkedStrongP1aP3a q b3 /\
  (if b4 then exists def_ Cg N1, P4AlphaHyp def_ Cg N1
   else exists def_ dFW N2, P4BetaHyp def_ dFW N2)

/-- Fixed-Scale Full Conjunction Equivalence and 8/16 Filter (Sec. 7.4, Thm. 15(g)):
    For every fixed `q > 0`, machine-checks that: (1) `ScaledLinkedStrongP1aP3a q b3 <-> b3 = false`,
    (2) `ScaledLinkedBranchSystemCompatible q` is logically equivalent to
    `LinkedBranchSystemCompatible` across all 4-branch tuples, and (3) the resulting Boolean filter
    `!t.2.2.1` selects exactly 8 surviving tuples from `all16BranchTuples`. -/
theorem scaled_linked_branch_system_iff_and_full_filter
    (q : Real) (hq : 0 < q) :
    (forall b3 : Bool, ScaledLinkedStrongP1aP3a q b3 <-> b3 = false) /\
    (forall b1 b2 b3 b4 : Bool,
      ScaledLinkedBranchSystemCompatible q b1 b2 b3 b4 <->
      LinkedBranchSystemCompatible b1 b2 b3 b4) /\
    (forall t : Prod Bool (Prod Bool (Prod Bool Bool)),
      ScaledLinkedBranchSystemCompatible q t.1 t.2.1 t.2.2.1 t.2.2.2 <-> (!t.2.2.1) = true) /\
    (all16BranchTuples.filter (fun t => !t.2.2.1)).length = 8 := by
  have hScaled : forall b3 : Bool, ScaledLinkedStrongP1aP3a q b3 <-> b3 = false := by
    intro b3
    refine Iff.intro ?_ ?_
    . intro hEx
      cases hEx with
      | intro M h1 =>
        cases h1 with
        | intro C1 h2 =>
          cases h2 with
          | intro C2 h3 =>
            cases h3 with
            | intro c h4 =>
              cases h4 with
              | intro d h5 =>
                cases h5 with
                | intro j h6 =>
                  cases h6 with
                  | intro hc h7 =>
                    cases h7 with
                    | intro hu h8 =>
                      cases h8 with
                      | intro hl hb =>
                        cases b3
                        . rfl
                        . exact False.elim
                            (strong_p1a_scaled_geometric_lower_bound_exclusion
                              M C1 C2 c q d j hc hq hu hl hb)
    . intro hb3
      rw [hb3]
      cases strong_p1a_conditional_exclusion_of_p3a_alpha.2.1 with
      | intro M h1 =>
        cases h1 with
        | intro C1 h2 =>
          cases h2 with
          | intro C2 h3 =>
            cases h3 with
            | intro c h4 =>
              cases h4 with
              | intro d h5 =>
                cases h5 with
                | intro j h6 =>
                  cases h6 with
                  | intro hc h7 =>
                    cases h7 with
                    | intro hu h8 =>
                      cases h8 with
                      | intro hl hb =>
                        refine Exists.intro (fun n => M n * q ^ (2 * n))
                          (Exists.intro C1 (Exists.intro (C2 * q) (Exists.intro c
                            (Exists.intro d (Exists.intro j
                              (And.intro hc (And.intro ?_ (And.intro ?_ hb))))))))
                        . refine StrongP1aLeibnizCore.mk hu.C1_pos (mul_pos hu.C2_pos hq) ?_
                          intro n hn
                          calc
                            M n * q ^ (2 * n)
                                <= (C1 ^ 2 * C2 ^ (2 * n) * (Nat.factorial n : Real) ^ 2) * q ^ (2 * n) :=
                              mul_le_mul_of_nonneg_right (hu.moment_envelope n hn) (pow_pos hq (2 * n)).le
                            _ = C1 ^ 2 * (C2 * q) ^ (2 * n) * (Nat.factorial n : Real) ^ 2 := by
                              rw [mul_pow]
                              ring
                        . intro n hn
                          exact mul_le_mul_of_nonneg_right (hl n hn) (pow_pos hq (2 * n)).le
  have hEquiv : forall b1 b2 b3 b4 : Bool,
      ScaledLinkedBranchSystemCompatible q b1 b2 b3 b4 <->
      LinkedBranchSystemCompatible b1 b2 b3 b4 := by
    intro b1 b2 b3 b4
    unfold ScaledLinkedBranchSystemCompatible LinkedBranchSystemCompatible
    rw [hScaled b3, linked_strong_p1a_p3a_iff_beta_and_eight_tuples.1 b3]
  refine And.intro hScaled (And.intro hEquiv (And.intro ?_
    linked_branch_system_compatible_iff_and_full_filter.2.2))
  intro t
  rw [hEquiv t.1 t.2.1 t.2.2.1 t.2.2.2]
  exact linked_branch_system_compatible_iff_and_full_filter.2.1 t

end OSTQD_P14.EpistemicConjecturesAndIntegrity
