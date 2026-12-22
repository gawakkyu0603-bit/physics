module

public import Mathlib.Tactic
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Analysis.Matrix.PosDef
public import Mathlib.Analysis.Normed.Algebra.Exponential
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Data.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

@[expose] public section

open Filter Topology

/-!
# OSTQD_P13.MasterEquivalence

Core formalization of the background-independent equivalence map from the single (0+1)D
16-supercharge SU(N) BFSS action to unlabeled local observer algebras, intrinsic modular
clocks, two-observer Born discrepancy vs same-state flow invariance, multi-patch cocycle
gluing, direct-integral thermal bundles, and BKM thermodynamic length. All declarations use
standard Lean 4.36.0 / Mathlib4 foundations only.
-/

namespace OSTQD_P13.MasterEquivalence

private lemma le_div_of_mul_le_pos {a b c : Real} (hc : 0 < c) (h : a * c <= b) : a <= b / c := by
  have hi : a = (a * c) * (1 / c) := by field_simp [hc.ne']
  have hip : 0 < 1 / c := one_div_pos.mpr hc
  rw [div_eq_mul_one_div, hi]
  exact mul_le_mul_of_nonneg_right h hip.le

private lemma div_le_of_le_mul_pos {a b c : Real} (hc : 0 < c) (h : a <= b * c) : a / c <= b := by
  have hi : b = (b * c) * (1 / c) := by field_simp [hc.ne']
  have hip : 0 < 1 / c := one_div_pos.mpr hc
  rw [div_eq_mul_one_div, hi]
  exact mul_le_mul_of_nonneg_right h hip.le

private lemma div_lt_of_lt_mul_pos {a b c : Real} (hc : 0 < c) (h : a < b * c) : a / c < b := by
  have hi : b = (b * c) * (1 / c) := by field_simp [hc.ne']
  have hip : 0 < 1 / c := one_div_pos.mpr hc
  rw [div_eq_mul_one_div, hi]
  exact mul_lt_mul_of_pos_right h hip

private lemma lt_div_of_mul_lt_pos {a b c : Real} (hc : 0 < c) (h : a * c < b) : a < b / c := by
  have hi : a = (a * c) * (1 / c) := by field_simp [hc.ne']
  have hip : 0 < 1 / c := one_div_pos.mpr hc
  rw [div_eq_mul_one_div, hi]
  exact mul_lt_mul_of_pos_right h hip

private lemma inv_lt_inv_of_pos_lt {a b : Real} (ha : 0 < a) (hab : a < b) : Inv.inv b < Inv.inv a := by
  have hb : 0 < b := lt_trans ha hab
  have h1 : a * Inv.inv a = 1 := by field_simp [ha.ne']
  have h2 : b * Inv.inv b = 1 := by field_simp [hb.ne']
  have ha_inv : 0 < Inv.inv a := inv_pos.mpr ha
  have hb_inv : 0 < Inv.inv b := inv_pos.mpr hb
  nlinarith

private lemma hasDerivAt_sinh_real (t : Real) : HasDerivAt Real.sinh (Real.cosh t) t := by
  have heq : Real.sinh = fun u : Real => (Real.exp u - Real.exp (-u)) / 2 := by
    ext u; exact Real.sinh_eq u
  rw [heq]
  have hd_neg : HasDerivAt (fun u : Real => Real.exp (-u)) (-(Real.exp (-t))) t := by
    have h : HasDerivAt (fun u : Real => Real.exp (-u)) (Real.exp (-t) * (-1)) t :=
      (Real.hasDerivAt_exp (-t)).comp t (hasDerivAt_neg t)
    convert h using 1; ring
  have hd := ((Real.hasDerivAt_exp t).sub hd_neg).div_const 2
  convert hd using 1
  rw [Real.cosh_eq]; ring

private lemma hasDerivAt_sqrt_pos {x : Real} (hx : 0 < x) :
    HasDerivAt Real.sqrt (1 / (2 * Real.sqrt x)) x := by
  have heq : Real.sqrt = fun u : Real => u ^ (1 / 2 : Real) := by
    ext u; exact Real.sqrt_eq_rpow u
  rw [heq]
  have hp := Real.hasDerivAt_rpow_const (p := (1 / 2 : Real)) (Or.inl hx.ne')
  convert hp using 1
  dsimp only
  have hexp : (1 / 2 : Real) - 1 = -(1 / 2 : Real) := by norm_num
  rw [hexp, Real.rpow_neg hx.le]
  field_simp [(Real.rpow_pos_of_pos hx (1 / 2)).ne']

private lemma one_le_cosh_real (x : Real) : 1 <= Real.cosh x := by
  rw [Real.cosh_eq]
  have hp := Real.exp_pos x
  have hinv : Real.exp x * Real.exp (-x) = 1 := by rw [<- Real.exp_add, add_neg_cancel, Real.exp_zero]
  nlinarith [sq_nonneg (Real.exp x - 1)]

/-! ## Part I: Equivalence-Map, Seam-Ablation, Petz, and Non-Autonomous Clock Theorems -/

/-- Complex Frobenius (Hilbert-Schmidt) norm squared `sum_{i,j} norm(A i j)^2`. -/
noncomputable def frobSqC {d : Nat} (A : Matrix (Fin d) (Fin d) Complex) : Real :=
  Finset.sum Finset.univ (fun i : Fin d => Finset.sum Finset.univ (fun j : Fin d => (norm (A i j)) ^ 2))

/-- Rectangular complex Frobenius norm squared `sum_{i,j} norm(W i j)^2`. -/
noncomputable def frobSqRect {m n : Nat} (W : Matrix (Fin m) (Fin n) Complex) : Real :=
  Finset.sum Finset.univ (fun i : Fin m => Finset.sum Finset.univ (fun j : Fin n => (norm (W i j)) ^ 2))

/-- Pairwise modular transition cocycle `u i * uInv j` for a family of invertible unitaries. -/
def pairCocycle {R : Type*} [Ring R] (u uInv : Nat -> R) (i j : Nat) : R :=
  u i * uInv j

/-- Ordered `m`-step cocycle chain product `coc 0 1 * coc 1 2 * ... * coc m (m+1)`. -/
def cocycleChain {R : Type*} [Ring R] (u uInv : Nat -> R) : Nat -> R
  | 0 => pairCocycle u uInv 0 1
  | m + 1 => cocycleChain u uInv m * pairCocycle u uInv (m + 1) (m + 2)

/-- **Master Equivalence Telescoping & Path-Independent Multi-Patch Reconstruction**:
For any faithful family of local modular unitaries `u, uInv : Nat -> R` in a unital ring `R`
(`u k * uInv k = 1`, `uInv k * u k = 1`), the pairwise transitions `coc i j = u i * uInv j`
and local modular automorphisms `sig i x = u i * x * uInv i` satisfy:
1. Exact pairwise modular intertwining `coc i j * sig j x * coc j i = sig i x`;
2. Arbitrary `m`-chain telescoping `cocycleChain u uInv m = pairCocycle u uInv 0 (m + 1)`;
3. Closed `(m + 2)`-loop path independence `cocycleChain u uInv m * pairCocycle u uInv (m + 1) 0 = 1`;
4. Exact trivial Cech 2-cocycle `coc i j * coc j k * coc k i = 1` on every triple `(i, j, k)`. -/
theorem equivalence_map_telescoping_path_independent_reconstruction
    {R : Type*} [Ring R] (u uInv : Nat -> R)
    (hR : forall k : Nat, u k * uInv k = 1)
    (hL : forall k : Nat, uInv k * u k = 1)
    (i j k m : Nat) (x : R) :
    (pairCocycle u uInv i j * (u j * x * uInv j) * pairCocycle u uInv j i = u i * x * uInv i) /\
    (cocycleChain u uInv m = pairCocycle u uInv 0 (m + 1)) /\
    (cocycleChain u uInv m * pairCocycle u uInv (m + 1) 0 = 1) /\
    (pairCocycle u uInv i j * pairCocycle u uInv j k * pairCocycle u uInv k i = 1) := by
  have hinter : pairCocycle u uInv i j * (u j * x * uInv j) * pairCocycle u uInv j i =
      u i * x * uInv i := by
    unfold pairCocycle
    calc
      u i * uInv j * (u j * x * uInv j) * (u j * uInv i)
        = u i * (uInv j * u j) * x * (uInv j * u j) * uInv i := by simp [mul_assoc]
      _ = u i * 1 * x * 1 * uInv i := by rw [hL j]
      _ = u i * x * uInv i := by simp
  have hchain : forall n : Nat, cocycleChain u uInv n = pairCocycle u uInv 0 (n + 1) := by
    intro n
    induction n with
    | zero => rfl
    | succ n ih =>
      unfold cocycleChain
      rw [ih]
      unfold pairCocycle
      calc
        u 0 * uInv (n + 1) * (u (n + 1) * uInv (n + 2))
          = u 0 * (uInv (n + 1) * u (n + 1)) * uInv (n + 2) := by simp [mul_assoc]
        _ = u 0 * 1 * uInv (n + 2) := by rw [hL (n + 1)]
        _ = u 0 * uInv (n + 2) := by simp
  have hloop : cocycleChain u uInv m * pairCocycle u uInv (m + 1) 0 = 1 := by
    rw [hchain m]
    unfold pairCocycle
    calc
      u 0 * uInv (m + 1) * (u (m + 1) * uInv 0)
        = u 0 * (uInv (m + 1) * u (m + 1)) * uInv 0 := by simp [mul_assoc]
      _ = u 0 * 1 * uInv 0 := by rw [hL (m + 1)]
      _ = u 0 * uInv 0 := by simp
      _ = 1 := hR 0
  have hcech : pairCocycle u uInv i j * pairCocycle u uInv j k * pairCocycle u uInv k i = 1 := by
    unfold pairCocycle
    calc
      u i * uInv j * (u j * uInv k) * (u k * uInv i)
        = u i * (uInv j * u j) * (uInv k * u k) * uInv i := by simp [mul_assoc]
      _ = u i * 1 * 1 * uInv i := by rw [hL j, hL k]
      _ = u i * uInv i := by simp
      _ = 1 := hR i
  exact And.intro hinter (And.intro (hchain m) (And.intro hloop hcech))

/-- Block Frobenius norm squared on `Sum (Fin n1) (Fin n2)`. -/
noncomputable def frobSqSum {n1 n2 : Nat}
    (M : Matrix (Sum (Fin n1) (Fin n2)) (Sum (Fin n1) (Fin n2)) Complex) : Real :=
  Finset.sum Finset.univ (fun i : Sum (Fin n1) (Fin n2) =>
    Finset.sum Finset.univ (fun j : Sum (Fin n1) (Fin n2) => (norm (M i j)) ^ 2))

/-- **Seam-A Link-Commutant Collapse Identity**:
For the probe-cluster projector `P = fromBlocks 1 0 0 0` and any block operator
`X = fromBlocks A Wb Wc D` on `Fin n1 (+) Fin n2`:
1. Exact commutator `[X, P] = fromBlocks 0 (-Wb) Wc 0`;
2. Exact commutant criterion `[X, P] = 0 <-> (Wb = 0 /\ Wc = 0)`;
3. For conjugate-paired off-diagonal links (`Wc = Wb^H`), exact Frobenius identity
   `frobSqSum [X, P] = 2 * frobSqRect Wb`, strictly positive if and only if `Ne Wb 0`. -/
theorem seam_a_link_commutant_collapse {n1 n2 : Nat}
    (A : Matrix (Fin n1) (Fin n1) Complex)
    (Wb : Matrix (Fin n1) (Fin n2) Complex)
    (Wc : Matrix (Fin n2) (Fin n1) Complex)
    (D : Matrix (Fin n2) (Fin n2) Complex) :
    let P : Matrix (Sum (Fin n1) (Fin n2)) (Sum (Fin n1) (Fin n2)) Complex :=
      Matrix.fromBlocks (1 : Matrix (Fin n1) (Fin n1) Complex) 0 0 0
    let X : Matrix (Sum (Fin n1) (Fin n2)) (Sum (Fin n1) (Fin n2)) Complex :=
      Matrix.fromBlocks A Wb Wc D
    (X * P - P * X = Matrix.fromBlocks 0 (-Wb) Wc 0) /\
    (X * P - P * X = 0 <-> Wb = 0 /\ Wc = 0) /\
    (Wc = Wb.conjTranspose ->
      frobSqSum (X * P - P * X) = 2 * frobSqRect Wb /\
      (0 < frobSqSum (X * P - P * X) <-> Ne Wb 0)) := by
  dsimp only
  have hcomm : Matrix.fromBlocks A Wb Wc D * Matrix.fromBlocks (1 : Matrix (Fin n1) (Fin n1) Complex) 0 0 0 -
      Matrix.fromBlocks (1 : Matrix (Fin n1) (Fin n1) Complex) 0 0 0 * Matrix.fromBlocks A Wb Wc D =
      Matrix.fromBlocks 0 (-Wb) Wc 0 := by
    rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg,
      Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
    simp
  have hzero_iff : Matrix.fromBlocks A Wb Wc D * Matrix.fromBlocks (1 : Matrix (Fin n1) (Fin n1) Complex) 0 0 0 -
      Matrix.fromBlocks (1 : Matrix (Fin n1) (Fin n1) Complex) 0 0 0 * Matrix.fromBlocks A Wb Wc D = 0 <->
      Wb = 0 /\ Wc = 0 := by
    rw [hcomm, <- Matrix.fromBlocks_zero, Matrix.fromBlocks_inj]
    simp
  refine And.intro hcomm (And.intro hzero_iff ?_)
  intro hWc
  have hfrob : frobSqSum (Matrix.fromBlocks 0 (-Wb) Wb.conjTranspose (0 : Matrix (Fin n2) (Fin n2) Complex)) =
      2 * frobSqRect Wb := by
    unfold frobSqSum frobSqRect
    rw [Fintype.sum_sum_type]
    simp only [Fintype.sum_sum_type, Matrix.fromBlocks, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr,
      Matrix.zero_apply, norm_zero, zero_pow (by norm_num : Ne 2 0), Finset.sum_const_zero,
      zero_add, add_zero, Matrix.neg_apply, norm_neg, Matrix.conjTranspose_apply, norm_star]
    rw [Finset.sum_comm (s := (Finset.univ : Finset (Fin n2))) (t := (Finset.univ : Finset (Fin n1)))]
    ring
  rw [hcomm, hWc, hfrob]
  refine And.intro rfl ?_
  constructor
  { intro hpos h0
    rw [h0] at hpos
    unfold frobSqRect at hpos
    simp at hpos }
  { intro hne
    have hex : Exists fun ij : Prod (Fin n1) (Fin n2) => Ne (Wb ij.1 ij.2) 0 := by
      by_contra hall
      push Not at hall
      apply hne
      ext i j
      exact hall (Prod.mk i j)
    cases hex with
    | intro ij hij =>
      have hterm : 0 < (norm (Wb ij.1 ij.2)) ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr hij)
      have hinner : (norm (Wb ij.1 ij.2)) ^ 2 <=
          Finset.sum Finset.univ (fun j : Fin n2 => (norm (Wb ij.1 j)) ^ 2) :=
        Finset.single_le_sum (f := fun j : Fin n2 => (norm (Wb ij.1 j)) ^ 2)
          (fun _ _ => sq_nonneg _) (Finset.mem_univ ij.2)
      have houter : Finset.sum Finset.univ (fun j : Fin n2 => (norm (Wb ij.1 j)) ^ 2) <=
          frobSqRect Wb :=
        Finset.single_le_sum
          (f := fun i : Fin n1 => Finset.sum Finset.univ (fun j : Fin n2 => (norm (Wb i j)) ^ 2))
          (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)) (Finset.mem_univ ij.1)
      linarith }

/-- **Seam-C Non-Faithful Projection Chain Obstruction**:
1. In any unital ring `R`, if `u1, u3` have two-sided inverses and a middle projection `P` obeys
   `P * P = P` with `Ne P 1`, then `(u1 * P) * (P * u3Inv) * (u3 * u1Inv) = u1 * P * u1Inv != 1`,
   whereas faithful `P = 1` closes identically to `1`;
2. Concrete `2 x 2` rank-1 projection witness `P2 = diag(1, 0)` giving exact defect `frobSqC (P2 * P2 * 1 - 1) = 1`. -/
theorem seam_c_nonfaithful_projection_chain_obstruction
    {R : Type*} [Ring R] (u1 u1Inv u3 u3Inv P : R)
    (h1R : u1 * u1Inv = 1) (h1L : u1Inv * u1 = 1)
    (h3L : u3Inv * u3 = 1) (hPidem : P * P = P) (hPne : Ne P 1) :
    ((u1 * 1) * (1 * u3Inv) * (u3 * u1Inv) = 1) /\
    ((u1 * P) * (P * u3Inv) * (u3 * u1Inv) = u1 * P * u1Inv) /\
    (Ne ((u1 * P) * (P * u3Inv) * (u3 * u1Inv)) 1) /\
    (let P2 : Matrix (Fin 2) (Fin 2) Complex := Matrix.diagonal ![1, 0]
     P2 * P2 * (1 : Matrix (Fin 2) (Fin 2) Complex) = P2 /\
     frobSqC (P2 * P2 * 1 - 1) = 1) := by
  have hfaith : (u1 * 1) * (1 * u3Inv) * (u3 * u1Inv) = 1 := by
    calc
      (u1 * 1) * (1 * u3Inv) * (u3 * u1Inv)
        = u1 * (u3Inv * u3) * u1Inv := by simp [mul_assoc]
      _ = u1 * 1 * u1Inv := by rw [h3L]
      _ = 1 := by simp [h1R]
  have hprod : (u1 * P) * (P * u3Inv) * (u3 * u1Inv) = u1 * P * u1Inv := by
    calc
      (u1 * P) * (P * u3Inv) * (u3 * u1Inv)
        = u1 * (P * P) * (u3Inv * u3) * u1Inv := by simp [mul_assoc]
      _ = u1 * P * 1 * u1Inv := by rw [hPidem, h3L]
      _ = u1 * P * u1Inv := by simp
  have hne : Ne ((u1 * P) * (P * u3Inv) * (u3 * u1Inv)) 1 := by
    rw [hprod]
    intro heq
    apply hPne
    calc
      P = 1 * P * 1 := by simp
      _ = (u1Inv * u1) * P * (u1Inv * u1) := by rw [h1L]
      _ = u1Inv * (u1 * P * u1Inv) * u1 := by simp [mul_assoc]
      _ = u1Inv * 1 * u1 := by rw [heq]
      _ = 1 := by simp [h1L]
  refine And.intro hfaith (And.intro hprod (And.intro hne ?_))
  dsimp only
  refine And.intro ?_ ?_
  { ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two] }
  { unfold frobSqC
    simp [Fin.sum_univ_two, Matrix.mul_apply, Matrix.diagonal] }

/-- **Sharp Petz Infidelity Bound `1 / (d_c * lam_min)` & Constructive Channel Refutation of `1/2` Factor**:
1. Exact orthogonal-variance identity and sharp upper bound `1 - F_Petz <= eps_KL^2 / (dc * lamMin)`;
2. Explicit constructive rank-deficient channel witness `mWit : Fin 33 -> Fin 16 -> Real`
   (`dc = 16`, `K = 1 + 32 = 33`, `lamMin = p = 1/100`) verified to satisfy all channel hypotheses
   (`0 <= mWit`, column sum `1`, row mean `>= p`), with exact `eps_KL^2 = (33/32)(16/15) p^2` and
   `1 - F_Petz(mWit) >= (10/11) * ubTrue > (1/2) * ubTrue`, directly refuting any `1/(2 * dc * lamMin)` bound. -/
theorem petz_infidelity_sharp_dcode_bound
    {k dc : Nat} (hdc : 0 < dc)
    (m : Fin k -> Fin dc -> Real) (lamMin : Real)
    (hlam : 0 < lamMin)
    (hm_nn : forall a j, 0 <= m a j)
    (hcp : forall j, Finset.sum Finset.univ (fun a : Fin k => m a j) = 1)
    (hmin : forall a, lamMin <= (Finset.sum Finset.univ (fun j : Fin dc => m a j)) / (dc : Real)) :
    let c : Fin k -> Real := fun a => (Finset.sum Finset.univ (fun j : Fin dc => m a j)) / (dc : Real)
    let sbar : Fin k -> Real := fun a =>
      (Finset.sum Finset.univ (fun j : Fin dc => Real.sqrt (m a j))) / (dc : Real)
    let fPetz : Real := Finset.sum Finset.univ (fun a : Fin k => (sbar a) ^ 2)
    let epsKLSq : Real :=
      Finset.sum Finset.univ (fun a : Fin k =>
        Finset.sum Finset.univ (fun j : Fin dc => (m a j - c a) ^ 2))
    (1 - fPetz = (1 / (dc : Real)) * Finset.sum Finset.univ (fun a : Fin k =>
      Finset.sum Finset.univ (fun j : Fin dc => (Real.sqrt (m a j) - sbar a) ^ 2))) /\
    (1 - fPetz <= epsKLSq / ((dc : Real) * lamMin)) /\
    (Exists fun mWit : Fin 33 -> Fin 16 -> Real =>
      let p : Real := 1 / 100
      let cW : Fin 33 -> Real := fun a => (Finset.sum Finset.univ (fun j : Fin 16 => mWit a j)) / 16
      let sW : Fin 33 -> Real := fun a => (Finset.sum Finset.univ (fun j : Fin 16 => Real.sqrt (mWit a j))) / 16
      let fW : Real := Finset.sum Finset.univ (fun a : Fin 33 => (sW a) ^ 2)
      let eW : Real := Finset.sum Finset.univ (fun a : Fin 33 =>
        Finset.sum Finset.univ (fun j : Fin 16 => (mWit a j - cW a) ^ 2))
      (forall a j, 0 <= mWit a j) /\
      (forall j, Finset.sum Finset.univ (fun a : Fin 33 => mWit a j) = 1) /\
      (forall a, p <= cW a) /\
      eW = (33 / 32 : Real) * (16 / 15 : Real) * p ^ 2 /\
      (1 / 2 : Real) * (eW / (16 * p)) < 1 - fW /\
      (10 / 11 : Real) * (eW / (16 * p)) <= 1 - fW /\
      1 - fW <= eW / (16 * p)) := by
  dsimp only
  have hgen : forall {kk dd : Nat} (_hdd : 0 < dd) (mm : Fin kk -> Fin dd -> Real) (ll : Real),
      0 < ll -> (forall a j, 0 <= mm a j) ->
      (forall j, Finset.sum Finset.univ (fun a : Fin kk => mm a j) = 1) ->
      (forall a, ll <= (Finset.sum Finset.univ (fun j : Fin dd => mm a j)) / (dd : Real)) ->
      (1 - Finset.sum Finset.univ (fun a : Fin kk =>
          ((Finset.sum Finset.univ (fun j : Fin dd => Real.sqrt (mm a j))) / (dd : Real)) ^ 2) =
        (1 / (dd : Real)) * Finset.sum Finset.univ (fun a : Fin kk =>
          Finset.sum Finset.univ (fun j : Fin dd =>
            (Real.sqrt (mm a j) - (Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)) ^ 2))) /\
      (1 - Finset.sum Finset.univ (fun a : Fin kk =>
          ((Finset.sum Finset.univ (fun j : Fin dd => Real.sqrt (mm a j))) / (dd : Real)) ^ 2) <=
        (Finset.sum Finset.univ (fun a : Fin kk =>
          Finset.sum Finset.univ (fun j : Fin dd =>
            (mm a j - (Finset.sum Finset.univ (fun l : Fin dd => mm a l)) / (dd : Real)) ^ 2))) /
          ((dd : Real) * ll)) := by
    intro kk dd hdd mm ll hll hmm_nn hmcp hmmin
    have hddR : (0 : Real) < (dd : Real) := Nat.cast_pos.mpr hdd
    have hdd_ne : Ne (dd : Real) 0 := ne_of_gt hddR
    have hsum_c : Finset.sum Finset.univ (fun a : Fin kk =>
        (Finset.sum Finset.univ (fun j : Fin dd => mm a j)) / (dd : Real)) = 1 := by
      rw [<- Finset.sum_div, Finset.sum_comm]
      simp_rw [hmcp]
      simp [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, div_self hdd_ne]
    have hblock_id : forall a : Fin kk,
        (Finset.sum Finset.univ (fun j : Fin dd =>
          (Real.sqrt (mm a j) - (Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)) ^ 2)) /
          (dd : Real) =
        (Finset.sum Finset.univ (fun j : Fin dd => mm a j)) / (dd : Real) -
          ((Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)) ^ 2 := by
      intro a
      set S : Real := Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))
      have hexp : forall j : Fin dd,
          (Real.sqrt (mm a j) - S / (dd : Real)) ^ 2 =
            mm a j - 2 * (S / (dd : Real)) * Real.sqrt (mm a j) + (S / (dd : Real)) ^ 2 := by
        intro j
        have hsq : (Real.sqrt (mm a j)) ^ 2 = mm a j := Real.sq_sqrt (hmm_nn a j)
        nlinarith [hsq]
      simp_rw [hexp]
      rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum, Finset.sum_const,
        Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      field_simp [hdd_ne]; ring
    have hinfid_eq : 1 - Finset.sum Finset.univ (fun a : Fin kk =>
        ((Finset.sum Finset.univ (fun j : Fin dd => Real.sqrt (mm a j))) / (dd : Real)) ^ 2) =
        (1 / (dd : Real)) * Finset.sum Finset.univ (fun a : Fin kk =>
          Finset.sum Finset.univ (fun j : Fin dd =>
            (Real.sqrt (mm a j) - (Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)) ^ 2)) := by
      rw [one_div, inv_mul_eq_div, Finset.sum_div]
      simp_rw [hblock_id]
      rw [Finset.sum_sub_distrib, hsum_c]
    have hblock_le : forall a : Fin kk,
        Finset.sum Finset.univ (fun j : Fin dd =>
          (Real.sqrt (mm a j) - (Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)) ^ 2) <=
        (Finset.sum Finset.univ (fun j : Fin dd =>
          (mm a j - (Finset.sum Finset.univ (fun l : Fin dd => mm a l)) / (dd : Real)) ^ 2)) / ll := by
      intro a
      set ca : Real := (Finset.sum Finset.univ (fun l : Fin dd => mm a l)) / (dd : Real)
      set sb : Real := (Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)
      have hca_pos : 0 < ca := lt_of_lt_of_le hll (hmmin a)
      have hvar_min : Finset.sum Finset.univ (fun j : Fin dd => (Real.sqrt (mm a j) - sb) ^ 2) <=
          Finset.sum Finset.univ (fun j : Fin dd => (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2) := by
        have hshift : forall j : Fin dd,
            (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2 =
              (Real.sqrt (mm a j) - sb) ^ 2 + 2 * (sb - Real.sqrt ca) * (Real.sqrt (mm a j) - sb) +
              (sb - Real.sqrt ca) ^ 2 := fun _ => by ring
        simp_rw [hshift]
        rw [Finset.sum_add_distrib, Finset.sum_add_distrib, <- Finset.mul_sum]
        have hzero : Finset.sum Finset.univ (fun j : Fin dd => Real.sqrt (mm a j) - sb) = 0 := by
          rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
          dsimp only [sb]; field_simp [hdd_ne]; ring
        rw [hzero, mul_zero, add_zero]
        have hnn : 0 <= Finset.sum Finset.univ (fun _ : Fin dd => (sb - Real.sqrt ca) ^ 2) :=
          Finset.sum_nonneg (fun _ _ => sq_nonneg _)
        linarith
      have hpt : forall j : Fin dd,
          (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2 <= (mm a j - ca) ^ 2 / ll := by
        intro j
        have hsq1 : (Real.sqrt (mm a j)) ^ 2 = mm a j := Real.sq_sqrt (hmm_nn a j)
        have hsq2 : (Real.sqrt ca) ^ 2 = ca := Real.sq_sqrt hca_pos.le
        have hsum_sq : ca <= (Real.sqrt (mm a j) + Real.sqrt ca) ^ 2 := by
          have hs1 := Real.sqrt_nonneg (mm a j)
          have hs2 := Real.sqrt_nonneg ca
          nlinarith [hsq2]
        have hprod : (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2 * (Real.sqrt (mm a j) + Real.sqrt ca) ^ 2 =
            (mm a j - ca) ^ 2 := by
          have h1 : (Real.sqrt (mm a j) - Real.sqrt ca) * (Real.sqrt (mm a j) + Real.sqrt ca) =
              mm a j - ca := by nlinarith [hsq1, hsq2]
          nlinarith [h1]
        have hlam_le : ll <= (Real.sqrt (mm a j) + Real.sqrt ca) ^ 2 := le_trans (hmmin a) hsum_sq
        refine le_div_of_mul_le_pos hll ?_
        calc
          (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2 * ll
            <= (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2 * (Real.sqrt (mm a j) + Real.sqrt ca) ^ 2 :=
              mul_le_mul_of_nonneg_left hlam_le (sq_nonneg _)
          _ = (mm a j - ca) ^ 2 := hprod
      calc
        Finset.sum Finset.univ (fun j : Fin dd => (Real.sqrt (mm a j) - sb) ^ 2)
          <= Finset.sum Finset.univ (fun j : Fin dd => (Real.sqrt (mm a j) - Real.sqrt ca) ^ 2) := hvar_min
        _ <= Finset.sum Finset.univ (fun j : Fin dd => (mm a j - ca) ^ 2 / ll) :=
              Finset.sum_le_sum (fun j _ => hpt j)
        _ = (Finset.sum Finset.univ (fun j : Fin dd => (mm a j - ca) ^ 2)) / ll := by rw [Finset.sum_div]
    have hub : 1 - Finset.sum Finset.univ (fun a : Fin kk =>
        ((Finset.sum Finset.univ (fun j : Fin dd => Real.sqrt (mm a j))) / (dd : Real)) ^ 2) <=
        (Finset.sum Finset.univ (fun a : Fin kk =>
          Finset.sum Finset.univ (fun j : Fin dd =>
            (mm a j - (Finset.sum Finset.univ (fun l : Fin dd => mm a l)) / (dd : Real)) ^ 2))) /
          ((dd : Real) * ll) := by
      rw [hinfid_eq]
      have hsum_le := Finset.sum_le_sum (s := (Finset.univ : Finset (Fin kk))) (fun a _ => hblock_le a)
      rw [<- Finset.sum_div] at hsum_le
      have hmul := mul_le_mul_of_nonneg_left hsum_le (le_of_lt (one_div_pos.mpr hddR))
      calc
        (1 / (dd : Real)) * Finset.sum Finset.univ (fun a : Fin kk =>
            Finset.sum Finset.univ (fun j : Fin dd =>
              (Real.sqrt (mm a j) - (Finset.sum Finset.univ (fun l : Fin dd => Real.sqrt (mm a l))) / (dd : Real)) ^ 2))
          <= (1 / (dd : Real)) * ((Finset.sum Finset.univ (fun a : Fin kk =>
              Finset.sum Finset.univ (fun j : Fin dd =>
                (mm a j - (Finset.sum Finset.univ (fun l : Fin dd => mm a l)) / (dd : Real)) ^ 2))) / ll) := hmul
        _ = (Finset.sum Finset.univ (fun a : Fin kk =>
              Finset.sum Finset.univ (fun j : Fin dd =>
                (mm a j - (Finset.sum Finset.univ (fun l : Fin dd => mm a l)) / (dd : Real)) ^ 2))) /
              ((dd : Real) * ll) := by ring
    exact And.intro hinfid_eq hub
  have hmain := hgen hdc m lamMin hlam hm_nn hcp hmin
  refine And.intro hmain.1 (And.intro hmain.2 ?_)
  let p : Real := 1 / 100
  let q : Real := (16 / 15 : Real) * p
  let mWit : Fin 33 -> Fin 16 -> Real := fun a j =>
    if a = 0 then (if j = 0 then 0 else q)
    else (if j = 0 then (1 / 32 : Real) else (1 - q) / 32)
  refine Exists.intro mWit ?_
  have hmW_nn : forall a j, 0 <= mWit a j := by
    intro a j; dsimp only [mWit, q, p]
    split_ifs <;> norm_num
  have hmW_cp : forall j : Fin 16, Finset.sum Finset.univ (fun a : Fin 33 => mWit a j) = 1 := by
    intro j
    rw [Fin.sum_univ_succ]
    by_cases hj : j = 0
    { subst hj
      simp only [mWit, ite_true, Fin.succ_ne_zero, ite_false, Finset.sum_const, Finset.card_univ,
        Fintype.card_fin, nsmul_eq_mul]
      norm_num }
    { simp only [mWit, ite_true, hj, Fin.succ_ne_zero, ite_false, Finset.sum_const, Finset.card_univ,
        Fintype.card_fin, nsmul_eq_mul]
      dsimp only [q, p]; norm_num }
  have hcW0 : (Finset.sum Finset.univ (fun j : Fin 16 => mWit 0 j)) / 16 = p := by
    rw [Fin.sum_univ_succ]
    simp only [mWit, ite_true, Fin.succ_ne_zero, ite_false, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, nsmul_eq_mul]
    dsimp only [q, p]; norm_num
  have hcW_succ : forall a' : Fin 32,
      (Finset.sum Finset.univ (fun j : Fin 16 => mWit a'.succ j)) / 16 = (1 - p) / 32 := by
    intro a'
    rw [Fin.sum_univ_succ]
    simp only [mWit, Fin.succ_ne_zero, ite_false, ite_true, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin, nsmul_eq_mul]
    dsimp only [q, p]; norm_num
  have hmW_min : forall a : Fin 33, p <= (Finset.sum Finset.univ (fun j : Fin 16 => mWit a j)) / 16 := by
    refine Fin.cases ?_ ?_
    { rw [hcW0] }
    { intro a'; rw [hcW_succ a']; dsimp only [p]; norm_num }
  have heW_eq : Finset.sum Finset.univ (fun a : Fin 33 =>
      Finset.sum Finset.univ (fun j : Fin 16 =>
        (mWit a j - (Finset.sum Finset.univ (fun l : Fin 16 => mWit a l)) / 16) ^ 2)) =
      (33 / 32 : Real) * (16 / 15 : Real) * p ^ 2 := by
    rw [Fin.sum_univ_succ]
    have hrow0 : Finset.sum Finset.univ (fun j : Fin 16 =>
        (mWit 0 j - (Finset.sum Finset.univ (fun l : Fin 16 => mWit 0 l)) / 16) ^ 2) =
        (16 / 15 : Real) * p ^ 2 := by
      rw [hcW0, Fin.sum_univ_succ]
      simp only [mWit, ite_true, Fin.succ_ne_zero, ite_false, Finset.sum_const, Finset.card_univ,
        Fintype.card_fin, nsmul_eq_mul]
      dsimp only [q, p]; norm_num
    have hrowS : forall a' : Fin 32, Finset.sum Finset.univ (fun j : Fin 16 =>
        (mWit a'.succ j - (Finset.sum Finset.univ (fun l : Fin 16 => mWit a'.succ l)) / 16) ^ 2) =
        (1 / 1024 : Real) * (16 / 15 : Real) * p ^ 2 := by
      intro a'
      rw [hcW_succ a', Fin.sum_univ_succ]
      simp only [mWit, Fin.succ_ne_zero, ite_false, ite_true, Finset.sum_const, Finset.card_univ,
        Fintype.card_fin, nsmul_eq_mul]
      dsimp only [q, p]; norm_num
    rw [hrow0]
    simp_rw [hrowS]
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    dsimp only [p]; norm_num
  have hwit_gen := hgen (by norm_num : 0 < 16) mWit p (by dsimp only [p]; norm_num) hmW_nn hmW_cp hmW_min
  have h16cast : ((16 : Nat) : Real) = 16 := by norm_num
  rw [h16cast] at hwit_gen
  have hinfid_lb : p / 16 <= 1 - Finset.sum Finset.univ (fun a : Fin 33 =>
      ((Finset.sum Finset.univ (fun j : Fin 16 => Real.sqrt (mWit a j))) / 16) ^ 2) := by
    rw [hwit_gen.1, Fin.sum_univ_succ]
    have hrest_nn : 0 <= Finset.sum Finset.univ (fun a' : Fin 32 =>
        Finset.sum Finset.univ (fun j : Fin 16 =>
          (Real.sqrt (mWit a'.succ j) - (Finset.sum Finset.univ (fun l : Fin 16 => Real.sqrt (mWit a'.succ l))) / 16) ^ 2)) :=
      Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _))
    have hvar0 : Finset.sum Finset.univ (fun j : Fin 16 =>
        (Real.sqrt (mWit 0 j) - (Finset.sum Finset.univ (fun l : Fin 16 => Real.sqrt (mWit 0 l))) / 16) ^ 2) = p := by
      have hs0 : (Finset.sum Finset.univ (fun l : Fin 16 => Real.sqrt (mWit 0 l))) / 16 = (15 / 16 : Real) * Real.sqrt q := by
        rw [Fin.sum_univ_succ]
        simp only [mWit, ite_true, Fin.succ_ne_zero, ite_false, Real.sqrt_zero, zero_add,
          Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
        ring
      rw [hs0, Fin.sum_univ_succ]
      simp only [mWit, ite_true, Fin.succ_ne_zero, ite_false, Real.sqrt_zero, zero_sub,
        Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      have hqsq : Real.sqrt q ^ 2 = q := Real.sq_sqrt (by dsimp only [q, p]; norm_num)
      have hcalc : (-(15 / 16 * Real.sqrt q)) ^ 2 + 15 * (Real.sqrt q - 15 / 16 * Real.sqrt q) ^ 2 =
          (15 / 16 : Real) * Real.sqrt q ^ 2 := by ring
      push_cast
      rw [hcalc, hqsq]
      dsimp only [q]; ring
    rw [hvar0]; nlinarith
  have hrat_eq : p / 16 = (10 / 11 : Real) * (((33 / 32 : Real) * (16 / 15 : Real) * p ^ 2) / (16 * p)) := by
    dsimp only [p]; norm_num
  have hub_pos : 0 < ((33 / 32 : Real) * (16 / 15 : Real) * p ^ 2) / (16 * p) := by
    dsimp only [p]; norm_num
  refine And.intro hmW_nn (And.intro hmW_cp (And.intro hmW_min (And.intro heW_eq (And.intro ?_ (And.intro ?_ ?_)))))
  { rw [heW_eq]; linarith }
  { rw [heW_eq]; linarith }
  { exact hwit_gen.2 }

private lemma exp_sub_one_gt_mul_half_exp {x : Real} (hx : 0 < x) :
    Real.exp (x / 2) < (Real.exp x - 1) / x := by
  have hderiv : forall t, Membership.mem (Set.Ioo (0 : Real) (x / 2)) t ->
      HasDerivAt (fun u : Real => Real.sinh u - u) (Real.cosh t - 1) t :=
    fun t _ => (hasDerivAt_sinh_real t).sub (hasDerivAt_id' t)
  have hcont : ContinuousOn (fun u : Real => Real.sinh u - u) (Set.Icc 0 (x / 2)) :=
    (Real.continuous_sinh.sub continuous_id).continuousOn
  have hmv := exists_hasDerivAt_eq_slope (fun u : Real => Real.sinh u - u)
    (fun t : Real => Real.cosh t - 1) (by linarith : (0 : Real) < x / 2) hcont hderiv
  cases hmv with
  | intro c hc =>
    have hc_pos : 0 < c := hc.1.1
    have hcosh_gt : 1 < Real.cosh c := by
      have hexp1 : 1 < Real.exp c := Real.one_lt_exp_iff.mpr hc_pos
      have hsq : 0 < (Real.exp c - 1) ^ 2 := sq_pos_of_pos (by linarith)
      have hprod : Real.exp c * Real.exp (-c) = 1 := by
        rw [<- Real.exp_add, add_neg_cancel, Real.exp_zero]
      rw [Real.cosh_eq]
      nlinarith [Real.exp_pos c, hprod, hsq]
    have h0 : Real.sinh 0 - 0 = 0 := by simp
    have hslope := hc.2
    rw [h0, sub_zero, sub_zero] at hslope
    have hdiv_pos : 0 < (Real.sinh (x / 2) - x / 2) / (x / 2) := by linarith
    have hsinh_gt : x / 2 < Real.sinh (x / 2) := by
      have hsub := (div_pos_iff_of_pos_right (by linarith : (0 : Real) < x / 2)).mp hdiv_pos
      linarith
    have hident : (Real.exp x - 1) / x = Real.exp (x / 2) * (Real.sinh (x / 2) / (x / 2)) := by
      rw [Real.sinh_eq]
      have he1 : Real.exp (x / 2) * Real.exp (x / 2) = Real.exp x := by
        rw [<- Real.exp_add]; congr 1; ring
      have he2 : Real.exp (x / 2) * Real.exp (-(x / 2)) = 1 := by
        rw [<- Real.exp_add, add_neg_cancel, Real.exp_zero]
      field_simp [hx.ne']
      nlinarith [he1, he2]
    rw [hident]
    have hratio : 1 < Real.sinh (x / 2) / (x / 2) := (one_lt_div (by linarith)).mpr hsinh_gt
    nlinarith [Real.exp_pos (x / 2)]

private lemma exp_sub_one_div_lt_half_add_one {x : Real} (hx : 0 < x) :
    (Real.exp x - 1) / x < (Real.exp x + 1) / 2 := by
  set f : Real -> Real := fun u => u * (Real.exp u + 1) - 2 * (Real.exp u - 1)
  have hf' : forall u, HasDerivAt f (u * Real.exp u - Real.exp u + 1) u := by
    intro u
    have h1 := (hasDerivAt_id' u).mul ((Real.hasDerivAt_exp u).add_const 1)
    have h2 := ((Real.hasDerivAt_exp u).sub_const 1).const_mul 2
    convert h1.sub h2 using 1; ring
  have hg' : forall u, HasDerivAt (fun t : Real => t * Real.exp t - Real.exp t + 1) (u * Real.exp u) u := by
    intro u
    have h1 := ((hasDerivAt_id' u).mul (Real.hasDerivAt_exp u)).sub (Real.hasDerivAt_exp u)
    convert h1.add_const 1 using 1; ring
  have hpos_g : forall u, 0 < u -> 0 < u * Real.exp u - Real.exp u + 1 := by
    intro u hu
    have hmv := exists_hasDerivAt_eq_slope (fun t : Real => t * Real.exp t - Real.exp t + 1)
      (fun t : Real => t * Real.exp t) hu
      (((continuous_id.mul Real.continuous_exp).sub Real.continuous_exp).add continuous_const).continuousOn
      (fun t _ => hg' t)
    cases hmv with
    | intro c hc =>
      have hcp : 0 < c * Real.exp c := mul_pos hc.1.1 (Real.exp_pos c)
      have hg0 : (0 : Real) * Real.exp 0 - Real.exp 0 + 1 = 0 := by simp
      have hslope := hc.2
      rw [hg0, sub_zero, sub_zero] at hslope
      exact (div_pos_iff_of_pos_right hu).mp (by linarith)
  have hmv2 := exists_hasDerivAt_eq_slope f (fun u => u * Real.exp u - Real.exp u + 1) hx
    ((continuous_id.mul (Real.continuous_exp.add continuous_const)).sub
      (continuous_const.mul (Real.continuous_exp.sub continuous_const))).continuousOn
    (fun u _ => hf' u)
  cases hmv2 with
  | intro c hc =>
    have hf0 : f 0 = 0 := by dsimp only [f]; simp
    have hslope := hc.2
    rw [hf0, sub_zero, sub_zero] at hslope
    have hcp := hpos_g c hc.1.1
    have hfx : 0 < f x := (div_pos_iff_of_pos_right hx).mp (by linarith)
    dsimp only [f] at hfx
    refine div_lt_of_lt_mul_pos hx ?_
    linarith

/-- **Non-Autonomous Tolman Two-Endpoint Mean Failure & Dimensionless Modular Synchronization**:
For an evaporating profile `beta(tau) = b0 * exp(-alpha * tau)`, evaluates via FTC the exact
dimensionless modular elapsed time `s_exact = int_0^T beta(tau)^(-1) dtau = (exp(alpha T) - 1) / (alpha b0)`,
proves `HM < GM < LogM < AM` for the standard two-endpoint means of `(beta(0), beta(T))`, and proves
`T / AM < T / LogM < T / GM < s_exact < T / HM`, ruling out those static two-endpoint means. -/
theorem nonautonomous_tolman_mean_failure_and_sync_uniqueness
    (b0 alpha T : Real) (hb0 : 0 < b0) (halpha : 0 < alpha) (hT : 0 < T) :
    let x : Real := alpha * T
    let bT : Real := b0 * Real.exp (-x)
    let hm : Real := 2 * b0 * bT / (b0 + bT)
    let gm : Real := Real.sqrt (b0 * bT)
    let logm : Real := (b0 - bT) / Real.log (b0 / bT)
    let am : Real := (b0 + bT) / 2
    let sExact : Real := (Real.exp x - 1) / (alpha * b0)
    (intervalIntegral (fun tau => 1 / (b0 * Real.exp (-alpha * tau))) 0 T MeasureTheory.volume = sExact) /\
    (hm < gm /\ gm < logm /\ logm < am) /\
    (T / am < T / logm /\ T / logm < T / gm /\ T / gm < sExact /\ sExact < T / hm) := by
  dsimp only
  set x : Real := alpha * T
  have hx : 0 < x := mul_pos halpha hT
  have hftc : intervalIntegral (fun tau => 1 / (b0 * Real.exp (-alpha * tau))) 0 T MeasureTheory.volume =
      (Real.exp x - 1) / (alpha * b0) := by
    have hderiv : forall tau, Membership.mem (Set.uIcc (0 : Real) T) tau ->
        HasDerivAt (fun u : Real => Real.exp (alpha * u) / (alpha * b0))
          (1 / (b0 * Real.exp (-alpha * tau))) tau := by
      intro tau _
      have hlin : HasDerivAt (fun u : Real => alpha * u) alpha tau := by
        simpa using (hasDerivAt_id tau).const_mul alpha
      have hexp : HasDerivAt (fun u : Real => Real.exp (alpha * u)) (Real.exp (alpha * tau) * alpha) tau :=
        (Real.hasDerivAt_exp (alpha * tau)).comp tau hlin
      convert hexp.div_const (alpha * b0) using 1
      have hprod : Real.exp (-(alpha * tau)) * Real.exp (alpha * tau) = 1 := by
        rw [<- Real.exp_add]; simp
      have hneg : -alpha * tau = -(alpha * tau) := by ring
      rw [hneg]
      field_simp [halpha.ne', hb0.ne', (Real.exp_pos (-(alpha * tau))).ne']
      linarith [hprod]
    have hcont : ContinuousOn (fun tau : Real => 1 / (b0 * Real.exp (-alpha * tau))) (Set.uIcc 0 T) := by
      refine continuousOn_const.div (continuousOn_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id)).continuousOn) ?_
      intro tau _
      exact mul_ne_zero hb0.ne' (Real.exp_pos _).ne'
    have hint := intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable
    rw [hint]
    dsimp only [x]
    simp only [mul_zero, Real.exp_zero]
    ring
  set bT : Real := b0 * Real.exp (-x)
  have hbT_pos : 0 < bT := mul_pos hb0 (Real.exp_pos _)
  have hexp_lt : Real.exp (-x) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hbT_lt : bT < b0 := by dsimp only [bT]; nlinarith
  have hlog_eq : Real.log (b0 / bT) = x := by
    dsimp only [bT]
    have hdiv : b0 / (b0 * Real.exp (-x)) = Real.exp x := by
      rw [div_mul_eq_div_div, div_self hb0.ne', one_div, Real.exp_neg, inv_inv]
    rw [hdiv, Real.log_exp]
  have hgm_eq : Real.sqrt (b0 * bT) = b0 * Real.exp (-(x / 2)) := by
    dsimp only [bT]
    have hmul : b0 * (b0 * Real.exp (-x)) = (b0 * Real.exp (-(x / 2))) ^ 2 := by
      rw [mul_pow, <- Real.exp_nat_mul]
      have h2 : (2 : Nat) * (-(x / 2)) = -x := by push_cast; ring
      rw [h2]; ring
    rw [hmul, Real.sqrt_sq (mul_nonneg hb0.le (Real.exp_pos _).le)]
  have hgm_pos : 0 < Real.sqrt (b0 * bT) := Real.sqrt_pos.mpr (mul_pos hb0 hbT_pos)
  have hlogm_pos : 0 < (b0 - bT) / Real.log (b0 / bT) := by rw [hlog_eq]; exact div_pos (by linarith) hx
  have h_hm_gm : 2 * b0 * bT / (b0 + bT) < Real.sqrt (b0 * bT) := by
    refine div_lt_of_lt_mul_pos (by linarith : 0 < b0 + bT) ?_
    have hsq : 0 < (Real.sqrt b0 - Real.sqrt bT) ^ 2 := by
      apply sq_pos_of_ne_zero
      intro h0
      have heq : Real.sqrt b0 = Real.sqrt bT := sub_eq_zero.mp h0
      have hsqeq := congrArg (fun y => y ^ 2) heq
      rw [Real.sq_sqrt hb0.le, Real.sq_sqrt hbT_pos.le] at hsqeq
      linarith
    have hprod_sqrt : Real.sqrt (b0 * bT) = Real.sqrt b0 * Real.sqrt bT := Real.sqrt_mul hb0.le bT
    have ham_gm : 2 * Real.sqrt (b0 * bT) < b0 + bT := by
      rw [hprod_sqrt]; nlinarith [Real.sq_sqrt hb0.le, Real.sq_sqrt hbT_pos.le, hsq]
    have hmul := mul_lt_mul_of_pos_right ham_gm hgm_pos
    have hsq_gm : Real.sqrt (b0 * bT) * Real.sqrt (b0 * bT) = b0 * bT :=
      Real.mul_self_sqrt (mul_pos hb0 hbT_pos).le
    nlinarith [hmul, hsq_gm]
  have h_gm_logm : Real.sqrt (b0 * bT) < (b0 - bT) / Real.log (b0 / bT) := by
    rw [hgm_eq, hlog_eq]
    have h1 := exp_sub_one_gt_mul_half_exp hx
    have hscaled : b0 * Real.exp (-(x / 2)) = b0 * Real.exp (-x) * Real.exp (x / 2) := by
      rw [mul_assoc, <- Real.exp_add]; congr 2; ring
    have hdiff : b0 - bT = b0 * Real.exp (-x) * (Real.exp x - 1) := by
      dsimp only [bT]
      have he : Real.exp (-x) * Real.exp x = 1 := by rw [<- Real.exp_add, neg_add_cancel, Real.exp_zero]
      nlinarith [he]
    rw [hscaled, hdiff, mul_div_assoc (b0 * Real.exp (-x)) (Real.exp x - 1) x]
    exact mul_lt_mul_of_pos_left h1 (mul_pos hb0 (Real.exp_pos (-x)))
  have h_logm_am : (b0 - bT) / Real.log (b0 / bT) < (b0 + bT) / 2 := by
    rw [hlog_eq]
    have h1 := exp_sub_one_div_lt_half_add_one hx
    have he : Real.exp (-x) * Real.exp x = 1 := by rw [<- Real.exp_add, neg_add_cancel, Real.exp_zero]
    have hdiff : b0 - bT = b0 * Real.exp (-x) * (Real.exp x - 1) := by dsimp only [bT]; nlinarith [he]
    have hsum : b0 + bT = b0 * Real.exp (-x) * (Real.exp x + 1) := by dsimp only [bT]; nlinarith [he]
    rw [hdiff, hsum, mul_div_assoc, mul_div_assoc]
    exact mul_lt_mul_of_pos_left h1 (mul_pos hb0 (Real.exp_pos _))
  have h_t_am_logm := div_lt_div_of_pos_left hT hlogm_pos h_logm_am
  have h_t_logm_gm := div_lt_div_of_pos_left hT hgm_pos h_gm_logm
  have h_t_gm_exact : T / Real.sqrt (b0 * bT) < (Real.exp x - 1) / (alpha * b0) := by
    rw [hgm_eq]
    have h1 := exp_sub_one_gt_mul_half_exp hx
    have htgm : T / (b0 * Real.exp (-(x / 2))) = (T / b0) * Real.exp (x / 2) := by
      rw [Real.exp_neg]; field_simp [hb0.ne', (Real.exp_pos (x / 2)).ne']
    have hex : (Real.exp x - 1) / (alpha * b0) = (T / b0) * ((Real.exp x - 1) / x) := by
      dsimp only [x]; field_simp [halpha.ne', hb0.ne', hT.ne']
    rw [htgm, hex]
    exact mul_lt_mul_of_pos_left h1 (div_pos hT hb0)
  have h_exact_t_hm : (Real.exp x - 1) / (alpha * b0) < T / (2 * b0 * bT / (b0 + bT)) := by
    have h1 := exp_sub_one_div_lt_half_add_one hx
    have hex : (Real.exp x - 1) / (alpha * b0) = (T / b0) * ((Real.exp x - 1) / x) := by
      dsimp only [x]; field_simp [halpha.ne', hb0.ne', hT.ne']
    have hthm : T / (2 * b0 * bT / (b0 + bT)) = (T / b0) * ((Real.exp x + 1) / 2) := by
      dsimp only [bT]
      have he : Real.exp (-x) * Real.exp x = 1 := by rw [<- Real.exp_add, neg_add_cancel, Real.exp_zero]
      field_simp [hb0.ne', (Real.exp_pos (-x)).ne']
      nlinarith [he]
    rw [hex, hthm]
    exact mul_lt_mul_of_pos_left h1 (div_pos hT hb0)
  exact And.intro hftc (And.intro (And.intro h_hm_gm (And.intro h_gm_logm h_logm_am))
    (And.intro h_t_am_logm (And.intro h_t_logm_gm (And.intro h_t_gm_exact h_exact_t_hm))))

/-! ## Part II: SUSY Positivity No-Go, Pauli Obstructions & Bare Radial Dilation Weyl Clock -/

/-- SUSY Hamiltonian `H = (1/m) sum_a Q_a^2` on a complex inner-product space `E`. -/
noncomputable def susyHam {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    {m : Nat} (Q : Fin m -> Module.End Complex E) : Module.End Complex E :=
  HSMul.hSMul ((1 : Complex) / (m : Complex)) (Finset.sum Finset.univ (fun a : Fin m => (Q a).comp (Q a)))

/-- **SUSY Positivity No-Go on Complex Inner-Product Spaces**:
If `Q_a` are symmetric on `E` (`m >= 1`), `H = (1/m) sum Q_a^2` has nonnegative real
expectation `(1/m) sum norm(Q_a psi)^2`, exact BPS kernel collapse, and strict non-BPS positivity. -/
theorem susy_positivity_nogo_hilbert {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    {m : Nat} (hm : 0 < m) (Q : Fin m -> Module.End Complex E)
    (hSymm : forall a : Fin m, forall x y : E, inner Complex (Q a x) y = inner Complex x (Q a y))
    (psi : E) :
    (inner Complex psi (susyHam Q psi)).re =
      ((1 : Real) / (m : Real)) * Finset.sum Finset.univ (fun a : Fin m => (norm (Q a psi)) ^ 2) /\
    0 <= (inner Complex psi (susyHam Q psi)).re /\
    (susyHam Q psi = 0 <-> forall a : Fin m, Q a psi = 0) /\
    ((Exists fun a : Fin m => Ne (Q a psi) 0) ->
      0 < (inner Complex psi (susyHam Q psi)).re /\ Ne (susyHam Q psi) 0) := by
  have hmR : (0 : Real) < (m : Real) := Nat.cast_pos.mpr hm
  have hre : (inner Complex psi (susyHam Q psi)).re =
      ((1 : Real) / (m : Real)) * Finset.sum Finset.univ (fun a : Fin m => (norm (Q a psi)) ^ 2) := by
    unfold susyHam
    simp only [LinearMap.smul_apply, LinearMap.sum_apply, LinearMap.comp_apply,
      inner_smul_right, inner_sum]
    have hterm : forall a : Fin m, inner Complex psi (Q a (Q a psi)) = (((norm (Q a psi)) ^ 2 : Real) : Complex) := by
      intro a
      rw [<- hSymm a psi (Q a psi), inner_self_eq_norm_sq_to_K]
      simp [Complex.ofReal_pow]
    simp_rw [hterm]
    rw [<- Complex.ofReal_sum]
    have hdiv : ((1 : Complex) / (m : Complex)) = Complex.ofReal ((1 : Real) / (m : Real)) := by simp
    rw [hdiv, <- Complex.ofReal_mul, Complex.ofReal_re]
  have hnonneg : 0 <= (inner Complex psi (susyHam Q psi)).re := by
    rw [hre]; exact mul_nonneg (by positivity) (Finset.sum_nonneg (fun _ _ => sq_nonneg _))
  have hker : susyHam Q psi = 0 <-> forall a : Fin m, Q a psi = 0 := by
    constructor
    { intro hH
      have hzero : (inner Complex psi (susyHam Q psi)).re = 0 := by
        rw [hH, inner_zero_right, Complex.zero_re]
      rw [hre] at hzero
      have hsum0 : Finset.sum Finset.univ (fun a : Fin m => (norm (Q a psi)) ^ 2) = 0 := by
        have hinv : Ne ((1 : Real) / (m : Real)) 0 := by positivity
        exact (mul_eq_zero.mp hzero).resolve_left hinv
      intro a
      have hsq0 : (norm (Q a psi)) ^ 2 = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)).mp hsum0 a (Finset.mem_univ a)
      exact norm_eq_zero.mp (sq_eq_zero_iff.mp hsq0) }
    { intro hQ; unfold susyHam; simp [LinearMap.smul_apply, LinearMap.sum_apply, hQ] }
  refine And.intro hre (And.intro hnonneg (And.intro hker ?_))
  intro hex
  cases hex with
  | intro a0 ha0 =>
    have hpos_term : 0 < (norm (Q a0 psi)) ^ 2 := sq_pos_of_pos (norm_pos_iff.mpr ha0)
    have hpos_sum : 0 < Finset.sum Finset.univ (fun a : Fin m => (norm (Q a psi)) ^ 2) :=
      lt_of_lt_of_le hpos_term
        (Finset.single_le_sum (f := fun a : Fin m => (norm (Q a psi)) ^ 2)
          (fun _ _ => sq_nonneg _) (Finset.mem_univ a0))
    have hpos_re : 0 < (inner Complex psi (susyHam Q psi)).re := by
      rw [hre]; exact mul_pos (by positivity) hpos_sum
    have hne : Ne (susyHam Q psi) 0 := by
      intro h0; rw [h0, inner_zero_right, Complex.zero_re] at hpos_re; exact lt_irrefl 0 hpos_re
    exact And.intro hpos_re hne

/-- **Frozen Heisenberg & Unitary Flow on the BPS Kernel**:
On `ker H`, kernel-preserving operators commute with `H` and `exp(t * 0)` fixes every observable. -/
theorem bps_kernel_freezes_evolution {E : Type*} [AddCommGroup E] [Module Complex E]
    {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    (H A : Module.End Complex E) (hPres : forall psi, H psi = 0 -> H (A psi) = 0)
    (psi : E) (hpsi : H psi = 0) (obs : Alg) (t : Complex) :
    (H (A psi) - A (H psi) = 0) /\
    (NormedSpace.exp (HSMul.hSMul t (0 : Alg)) * obs * NormedSpace.exp (HSMul.hSMul (-t) (0 : Alg)) = obs) := by
  constructor
  { rw [hpsi, map_zero, hPres psi hpsi, sub_self] }
  { simp [NormedSpace.exp_zero] }

/-- **Finite-Dimensional Hilbert-Schmidt Pythagoras Pauli No-Go**:
For any `d >= 1` and `T, H` in `M_d(C)`, `Tr([T,H]) = 0`, `frobSqC([T,H] - i I) = frobSqC([T,H]) + d >= d`. -/
theorem pauli_finite_dim_hs_pythagoras_nogo {d : Nat} (hd : 0 < d)
    (T H : Matrix (Fin d) (Fin d) Complex) :
    Matrix.trace (T * H - H * T) = 0 /\
    frobSqC (T * H - H * T - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) =
      frobSqC (T * H - H * T) + (d : Real) /\
    (d : Real) <= frobSqC (T * H - H * T - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) /\
    Ne (T * H - H * T) (HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) := by
  set C : Matrix (Fin d) (Fin d) Complex := T * H - H * T
  have htr : Matrix.trace C = 0 := by
    dsimp only [C]; rw [Matrix.trace_sub, Matrix.trace_mul_comm, sub_self]
  have hsum_im : Finset.sum Finset.univ (fun i : Fin d => (C i i).im) = 0 := by
    have htr_im : (Matrix.trace C).im = 0 := by rw [htr]; simp
    simpa [Matrix.trace, Matrix.diag] using htr_im
  have hpyth : frobSqC (C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) =
      frobSqC C + (d : Real) := by
    unfold frobSqC
    have hnorm_sq : forall z : Complex, (norm z) ^ 2 = z.re ^ 2 + z.im ^ 2 := by
      intro z; rw [Complex.sq_norm, Complex.normSq_apply]; ring
    simp_rw [hnorm_sq]
    have hrow : forall i : Fin d,
        Finset.sum Finset.univ (fun j : Fin d =>
          (((C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) i j).re ^ 2 +
            ((C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) i j).im ^ 2)) =
        (Finset.sum Finset.univ (fun j : Fin d => ((C i j).re ^ 2 + (C i j).im ^ 2))) -
          2 * (C i i).im + 1 := by
      intro i
      have hdiff : forall j : Fin d,
          (((C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) i j).re ^ 2 +
            ((C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) i j).im ^ 2) =
          ((C i j).re ^ 2 + (C i j).im ^ 2) + if i = j then (-2 * (C i i).im + 1) else 0 := by
        intro j
        by_cases hij : i = j
        { subst hij; simp [Matrix.one_apply_eq]; ring }
        { simp [Matrix.one_apply_ne hij, hij] }
      simp_rw [hdiff]
      rw [Finset.sum_add_distrib]
      simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true]
      ring
    simp_rw [hrow]
    rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum, hsum_im]
    simp
  have hge : (d : Real) <= frobSqC (C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) := by
    rw [hpyth]
    have hnn : 0 <= frobSqC C :=
      Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _))
    linarith
  have hne : Ne C (HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) := by
    intro heq
    have h0 : frobSqC (C - HSMul.hSMul Complex.I (1 : Matrix (Fin d) (Fin d) Complex)) = 0 := by
      rw [heq, sub_self]; simp [frobSqC]
    have hdpos : (0 : Real) < (d : Real) := Nat.cast_pos.mpr hd
    linarith
  exact And.intro htr (And.intro hpyth (And.intro hge hne))

/-- **Bounded-Operator Weyl-Shift Pauli No-Go**:
No isometric family `U s` in a unital real normed algebra satisfies `U s H = H + s * 1` for all `s`. -/
theorem pauli_bounded_weyl_shift_nogo {Alg : Type*} [NormedRing Alg] [NormedAlgebra Real Alg]
    [NormOneClass Alg] (H : Alg) (U : Real -> Alg -> Alg)
    (hIso : forall s : Real, norm (U s H) = norm H)
    (hWeyl : forall s : Real, U s H = H + HSMul.hSMul s (1 : Alg)) : False := by
  set s : Real := 2 * norm H + 1
  have hs_pos : 0 < s := by linarith [norm_nonneg H]
  have h1 : norm (H + HSMul.hSMul s (1 : Alg)) = norm H := by rw [<- hWeyl s, hIso s]
  have htri : norm (HSMul.hSMul s (1 : Alg)) - norm H <= norm (H + HSMul.hSMul s (1 : Alg)) := by
    have h := norm_sub_norm_le (HSMul.hSMul s (1 : Alg)) (-H)
    rw [norm_neg] at h
    have hsimp : HSMul.hSMul s (1 : Alg) - (-H) = H + HSMul.hSMul s (1 : Alg) := by abel
    rw [hsimp] at h
    exact h
  have hsnorm : norm (HSMul.hSMul s (1 : Alg)) = s := by
    rw [norm_smul, norm_one, mul_one, Real.norm_eq_abs, abs_of_pos hs_pos]
  linarith

/-- **Bare Radial Dilation & Log-Energy Weyl Clock Pair**:
For `H_probe > 0`, `K_probe = (1/2) ln(H_probe / E_0)` obeys exact two-sided Weyl shifts,
has full real spectrum, and matches the `d`-dimensional dilation generator derivative. -/
theorem radial_dilation_log_energy_exact_weyl_pair (E E0 s u d r f' : Real)
    (hE : 0 < E) (hE0 : 0 < E0) (f : Real -> Real) (hf : HasDerivAt f f' r) :
    (1 / 2 : Real) * Real.log ((Real.exp (-2 * s) * E) / E0) =
      (1 / 2 : Real) * Real.log (E / E0) - s /\
    (Exists fun Eu : Real => 0 < Eu /\ (1 / 2 : Real) * Real.log (Eu / E0) = u) /\
    HasDerivAt (fun t : Real => Real.exp (d * t / 2) * f (Real.exp t * r))
      (r * f' + (d / 2) * f r) 0 := by
  refine And.intro ?_ (And.intro ?_ ?_)
  { have hexp_pos : 0 < Real.exp (-2 * s) := Real.exp_pos _
    have hdiv_pos : 0 < E / E0 := div_pos hE hE0
    rw [mul_div_assoc, Real.log_mul (ne_of_gt hexp_pos) (ne_of_gt hdiv_pos), Real.log_exp]
    ring }
  { refine Exists.intro (E0 * Real.exp (2 * u)) (And.intro (mul_pos hE0 (Real.exp_pos _)) ?_)
    have hcancel : (E0 * Real.exp (2 * u)) / E0 = Real.exp (2 * u) := by field_simp [hE0.ne']
    rw [hcancel, Real.log_exp]; ring }
  { have h1 : HasDerivAt (fun t : Real => Real.exp (d * t / 2)) (d / 2) 0 := by
      have hlin : HasDerivAt (fun t : Real => d * t / 2) (d / 2) 0 := by
        simpa using ((hasDerivAt_id (0 : Real)).const_mul d).div_const 2
      simpa using hlin.exp
    have h2 : HasDerivAt (fun t : Real => Real.exp t * r) r 0 := by
      simpa using (Real.hasDerivAt_exp (0 : Real)).mul_const r
    have h3 : HasDerivAt (fun t : Real => f (Real.exp t * r)) (f' * r) 0 := by
      have hf0 : HasDerivAt f f' (Real.exp 0 * r) := by simpa using hf
      exact hf0.comp (0 : Real) h2
    convert h1.mul h3 using 1; simp; ring }

/-- **Relational Crossed-Product Constraint Invariance & Internal-Clock Flow**:
Relational dressed elements commute with `H_sys - K`, clock translation reproduces system
Heisenberg phase flow, and undressed off-diagonal elements violate the constraint. -/
theorem relational_crossed_product_invariance_and_flow {B : Type*} [Ring B] [Algebra Complex B]
    [Nontrivial B] [NoZeroSMulDivisors Complex B]
    (K : B) (U : Real -> B)
    (hWeyl : forall dE : Real, K * U dE - U dE * K = HSMul.hSMul (dE : Complex) (U dE))
    (Em En tau s : Real) (a : Complex) :
    (HSMul.hSMul (Em - En : Complex) (HSMul.hSMul a (U (Em - En))) -
      (K * HSMul.hSMul a (U (Em - En)) - HSMul.hSMul a (U (Em - En)) * K) = 0) /\
    (Complex.exp (Complex.I * ((tau + s : Real) : Complex) * ((Em - En : Real) : Complex)) =
      Complex.exp (Complex.I * (tau : Complex) * ((Em - En : Real) : Complex)) *
      Complex.exp (Complex.I * (s : Complex) * ((Em - En : Real) : Complex))) /\
    ((Ne a 0 /\ Ne Em En) ->
      Ne (HSMul.hSMul (Em - En : Complex) (HSMul.hSMul a (1 : B)) -
        (K * HSMul.hSMul a (1 : B) - HSMul.hSMul a (1 : B) * K)) 0) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  { have hw := hWeyl (Em - En)
    have hcomm : K * HSMul.hSMul a (U (Em - En)) - HSMul.hSMul a (U (Em - En)) * K =
        HSMul.hSMul a (K * U (Em - En) - U (Em - En) * K) := by
      rw [mul_smul_comm, smul_mul_assoc, <- smul_sub]
    rw [hcomm, hw, smul_comm]
    have hcast : ((Em - En : Real) : Complex) = (Em : Complex) - (En : Complex) := by push_cast; rfl
    rw [hcast, sub_self] }
  { rw [<- Complex.exp_add]; congr 1; push_cast; ring }
  { intro hne
    have hK1 : K * HSMul.hSMul a (1 : B) - HSMul.hSMul a (1 : B) * K = 0 := by
      rw [mul_smul_comm, smul_mul_assoc, mul_one, one_mul, sub_self]
    rw [hK1, sub_zero, smul_smul]
    intro h0
    have hcoef : ((Em : Complex) - (En : Complex)) * a = 0 :=
      (smul_eq_zero.mp h0).resolve_right one_ne_zero
    have hEdiff : Ne ((Em : Complex) - (En : Complex)) 0 := by
      intro heq; exact hne.2 (Complex.ofReal_injective (sub_eq_zero.mp heq))
    exact (mul_eq_zero.mp hcoef).elim hEdiff hne.1 }

/-- **Bare BFSS WAY vs 1-Loop Gravitational Backreaction Optimal Floor**:
For `A, B, v > 0`, `3 (A^2 B / 4)^{1/3} <= A / v^2 + B v^4`, attained at `v_* = (A / (2 B))^{1/6}`. -/
theorem bfss_way_backreaction_optimal_floor (A B v : Real) (hA : 0 < A) (hB : 0 < B) (hv : 0 < v) :
    3 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) <= A / v ^ 2 + B * v ^ 4 /\
    A / ((A / (2 * B)) ^ ((1 : Real) / 6)) ^ 2 + B * ((A / (2 * B)) ^ ((1 : Real) / 6)) ^ 4 =
      3 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by
  have hx : 0 < A / (2 * v ^ 2) := by positivity
  have hy : 0 < B * v ^ 4 := by positivity
  have hprod : (A / (2 * v ^ 2)) ^ 2 * (B * v ^ 4) = A ^ 2 * B / 4 := by
    field_simp [hv.ne']; ring
  have ham : 3 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) <= A / v ^ 2 + B * v ^ 4 := by
    set u : Real := (A / (2 * v ^ 2)) ^ ((1 : Real) / 3)
    set w : Real := (B * v ^ 4) ^ ((1 : Real) / 3)
    have hu_pos : 0 < u := Real.rpow_pos_of_pos hx _
    have hw_pos : 0 < w := Real.rpow_pos_of_pos hy _
    have hu3 : u ^ 3 = A / (2 * v ^ 2) := by
      dsimp only [u]; rw [<- Real.rpow_natCast, <- Real.rpow_mul hx.le]; norm_num
    have hw3 : w ^ 3 = B * v ^ 4 := by
      dsimp only [w]; rw [<- Real.rpow_natCast, <- Real.rpow_mul hy.le]; norm_num
    have huw : u ^ 2 * w = (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by
      have h1 : (u ^ 2 * w) ^ 3 = A ^ 2 * B / 4 := by
        calc (u ^ 2 * w) ^ 3 = (u ^ 3) ^ 2 * w ^ 3 := by ring
          _ = (A / (2 * v ^ 2)) ^ 2 * (B * v ^ 4) := by rw [hu3, hw3]
          _ = A ^ 2 * B / 4 := hprod
      have hpos_uw : 0 < u ^ 2 * w := by positivity
      calc u ^ 2 * w = ((u ^ 2 * w) ^ 3) ^ ((1 : Real) / 3) := by
            rw [<- Real.rpow_natCast (u ^ 2 * w) 3, <- Real.rpow_mul hpos_uw.le]; norm_num
        _ = (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by rw [h1]
    have hcube : 0 <= (u - w) ^ 2 * (2 * u + w) := mul_nonneg (sq_nonneg _) (by linarith)
    have h2u3 : 2 * u ^ 3 + w ^ 3 = A / v ^ 2 + B * v ^ 4 := by rw [hu3, hw3]; ring
    nlinarith [hcube, h2u3, huw]
  refine And.intro ham ?_
  set r : Real := A / (2 * B)
  have hr_pos : 0 < r := by positivity
  have hp2 : (r ^ ((1 : Real) / 6)) ^ 2 = r ^ ((1 : Real) / 3) := by
    rw [<- Real.rpow_natCast, <- Real.rpow_mul hr_pos.le]; norm_num
  have hp4 : (r ^ ((1 : Real) / 6)) ^ 4 = r ^ ((2 : Real) / 3) := by
    rw [<- Real.rpow_natCast, <- Real.rpow_mul hr_pos.le]; norm_num
  rw [hp2, hp4]
  have h1 : A / r ^ ((1 : Real) / 3) = 2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by
    have hpow3 : (A / r ^ ((1 : Real) / 3)) ^ 3 = (2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 3 := by
      have hr3 : (r ^ ((1 : Real) / 3)) ^ 3 = r := by
        rw [<- Real.rpow_natCast _ 3, <- Real.rpow_mul hr_pos.le]; norm_num
      have hab3 : ((A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 3 = A ^ 2 * B / 4 := by
        rw [<- Real.rpow_natCast _ 3, <- Real.rpow_mul (by positivity : (0 : Real) <= A ^ 2 * B / 4)]; norm_num
      rw [div_pow, mul_pow, hr3, hab3]
      dsimp only [r]; field_simp [hA.ne', hB.ne']; ring
    have hl_nn : 0 <= A / r ^ ((1 : Real) / 3) := by positivity
    have hr_nn : 0 <= 2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by positivity
    have hfac : (A / r ^ ((1 : Real) / 3) - 2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) *
        ((A / r ^ ((1 : Real) / 3)) ^ 2 + (A / r ^ ((1 : Real) / 3)) * (2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) +
          (2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 2) = 0 := by linarith
    have hpos_q : 0 < (A / r ^ ((1 : Real) / 3)) ^ 2 + (A / r ^ ((1 : Real) / 3)) * (2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) +
        (2 * (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 2 := by positivity
    linarith [(mul_eq_zero.mp hfac).resolve_right hpos_q.ne']
  have h2 : B * r ^ ((2 : Real) / 3) = (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by
    have hpow3 : (B * r ^ ((2 : Real) / 3)) ^ 3 = ((A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 3 := by
      have hr3 : (r ^ ((2 : Real) / 3)) ^ 3 = r ^ 2 := by
        rw [<- Real.rpow_natCast _ 3, <- Real.rpow_mul hr_pos.le]; norm_num
      have hab3 : ((A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 3 = A ^ 2 * B / 4 := by
        rw [<- Real.rpow_natCast _ 3, <- Real.rpow_mul (by positivity : (0 : Real) <= A ^ 2 * B / 4)]; norm_num
      rw [mul_pow, hr3, hab3]
      dsimp only [r]; field_simp [hB.ne']; ring
    have hl_nn : 0 <= B * r ^ ((2 : Real) / 3) := by positivity
    have hr_nn : 0 <= (A ^ 2 * B / 4) ^ ((1 : Real) / 3) := by positivity
    have hfac : (B * r ^ ((2 : Real) / 3) - (A ^ 2 * B / 4) ^ ((1 : Real) / 3)) *
        ((B * r ^ ((2 : Real) / 3)) ^ 2 + (B * r ^ ((2 : Real) / 3)) * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) +
          ((A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 2) = 0 := by linarith
    have hpos_q : 0 < (B * r ^ ((2 : Real) / 3)) ^ 2 + (B * r ^ ((2 : Real) / 3)) * (A ^ 2 * B / 4) ^ ((1 : Real) / 3) +
        ((A ^ 2 * B / 4) ^ ((1 : Real) / 3)) ^ 2 := by positivity
    linarith [(mul_eq_zero.mp hfac).resolve_right hpos_q.ne']
  linarith

/-! ## Part III: Unlabeled Fuzzy-Dirac Algebra & Non-Abelian Bundle Gerbe Coherence -/

/-- Unlabeled 3D fuzzy-Dirac operator `D_X(y)` on `C^n (+) C^n`. -/
def fuzzyDirac3D {n : Nat} (X1 X2 X3 : Matrix (Fin n) (Fin n) Complex) (y1 y2 y3 : Complex) :
    Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Complex :=
  Matrix.fromBlocks
    (X3 - HSMul.hSMul y3 (1 : Matrix (Fin n) (Fin n) Complex))
    ((X1 - HSMul.hSMul y1 (1 : Matrix (Fin n) (Fin n) Complex)) -
      HSMul.hSMul Complex.I (X2 - HSMul.hSMul y2 (1 : Matrix (Fin n) (Fin n) Complex)))
    ((X1 - HSMul.hSMul y1 (1 : Matrix (Fin n) (Fin n) Complex)) +
      HSMul.hSMul Complex.I (X2 - HSMul.hSMul y2 (1 : Matrix (Fin n) (Fin n) Complex)))
    (-(X3 - HSMul.hSMul y3 (1 : Matrix (Fin n) (Fin n) Complex)))

/-- Spin-trivial `SU(N)` gauge block matrix `I_2 (x) U = fromBlocks U 0 0 U`. -/
def gaugeBlock {n : Nat} (U : Matrix (Fin n) (Fin n) Complex) :
    Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Complex :=
  Matrix.fromBlocks U 0 0 U

/-- **Unlabeled Fuzzy-Dirac Gauge Covariance & Localized Trace Invariance**:
Under any unitary `U`, `D_{U X U^H}(y)` and all powers `D_X(y)^k` transform covariantly,
and every localized trace `Tr(D_X(y)^k (I_2 (x) W))` is gauge-invariant. -/
theorem fuzzy_dirac_gauge_covariance_and_trace_invariance {n : Nat}
    (U X1 X2 X3 W : Matrix (Fin n) (Fin n) Complex) (y1 y2 y3 : Complex) (k : Nat)
    (hUU : U * U.conjTranspose = 1) (hUU' : U.conjTranspose * U = 1) :
    fuzzyDirac3D (U * X1 * U.conjTranspose) (U * X2 * U.conjTranspose) (U * X3 * U.conjTranspose) y1 y2 y3 =
      gaugeBlock U * fuzzyDirac3D X1 X2 X3 y1 y2 y3 * gaugeBlock U.conjTranspose /\
    (fuzzyDirac3D (U * X1 * U.conjTranspose) (U * X2 * U.conjTranspose) (U * X3 * U.conjTranspose) y1 y2 y3) ^ k =
      gaugeBlock U * (fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ k * gaugeBlock U.conjTranspose /\
    Matrix.trace ((fuzzyDirac3D (U * X1 * U.conjTranspose) (U * X2 * U.conjTranspose) (U * X3 * U.conjTranspose) y1 y2 y3) ^ k *
      gaugeBlock (U * W * U.conjTranspose)) =
      Matrix.trace ((fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ k * gaugeBlock W) := by
  have hGB_mul : forall A B : Matrix (Fin n) (Fin n) Complex,
      gaugeBlock A * gaugeBlock B = gaugeBlock (A * B) := by
    intro A B; simp [gaugeBlock, Matrix.fromBlocks_multiply]
  have hGB_one : gaugeBlock (1 : Matrix (Fin n) (Fin n) Complex) = 1 := Matrix.fromBlocks_one
  have hGB_r : gaugeBlock U * gaugeBlock U.conjTranspose = 1 := by rw [hGB_mul, hUU, hGB_one]
  have hGB_l : gaugeBlock U.conjTranspose * gaugeBlock U = 1 := by rw [hGB_mul, hUU', hGB_one]
  have hconj_shift : forall (X : Matrix (Fin n) (Fin n) Complex) (y : Complex),
      U * X * U.conjTranspose - HSMul.hSMul y (1 : Matrix (Fin n) (Fin n) Complex) =
        U * (X - HSMul.hSMul y (1 : Matrix (Fin n) (Fin n) Complex)) * U.conjTranspose := by
    intro X y; rw [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, mul_one, hUU]
  have hcov : fuzzyDirac3D (U * X1 * U.conjTranspose) (U * X2 * U.conjTranspose) (U * X3 * U.conjTranspose) y1 y2 y3 =
      gaugeBlock U * fuzzyDirac3D X1 X2 X3 y1 y2 y3 * gaugeBlock U.conjTranspose := by
    unfold fuzzyDirac3D gaugeBlock
    rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
    simp only [mul_zero, zero_mul, add_zero, zero_add, Matrix.fromBlocks_inj]
    refine And.intro (hconj_shift X3 y3) (And.intro ?_ (And.intro ?_ ?_))
    { rw [hconj_shift X1 y1, hconj_shift X2 y2]; simp only [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc] }
    { rw [hconj_shift X1 y1, hconj_shift X2 y2]; simp only [mul_add, add_mul, mul_smul_comm, smul_mul_assoc] }
    { rw [hconj_shift X3 y3, mul_neg, neg_mul] }
  have hpow : forall m : Nat,
      (fuzzyDirac3D (U * X1 * U.conjTranspose) (U * X2 * U.conjTranspose) (U * X3 * U.conjTranspose) y1 y2 y3) ^ m =
        gaugeBlock U * (fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ m * gaugeBlock U.conjTranspose := by
    intro m
    induction m with
    | zero => simp [hGB_r]
    | succ m ih =>
      rw [pow_succ, pow_succ, ih, hcov]
      calc
        gaugeBlock U * (fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ m * gaugeBlock U.conjTranspose *
            (gaugeBlock U * fuzzyDirac3D X1 X2 X3 y1 y2 y3 * gaugeBlock U.conjTranspose)
          = gaugeBlock U * (fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ m *
              (gaugeBlock U.conjTranspose * gaugeBlock U) * fuzzyDirac3D X1 X2 X3 y1 y2 y3 *
              gaugeBlock U.conjTranspose := by simp [Matrix.mul_assoc]
        _ = gaugeBlock U * ((fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ m *
              fuzzyDirac3D X1 X2 X3 y1 y2 y3) * gaugeBlock U.conjTranspose := by
            rw [hGB_l]; simp [Matrix.mul_assoc]
  have htr : Matrix.trace ((fuzzyDirac3D (U * X1 * U.conjTranspose) (U * X2 * U.conjTranspose) (U * X3 * U.conjTranspose) y1 y2 y3) ^ k *
      gaugeBlock (U * W * U.conjTranspose)) =
      Matrix.trace ((fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ k * gaugeBlock W) := by
    rw [hpow k, <- hGB_mul, <- hGB_mul]
    set Dk := (fuzzyDirac3D X1 X2 X3 y1 y2 y3) ^ k
    have hprod :
        gaugeBlock U * Dk * gaugeBlock U.conjTranspose * (gaugeBlock U * gaugeBlock W * gaugeBlock U.conjTranspose) =
          gaugeBlock U * (Dk * gaugeBlock W) * gaugeBlock U.conjTranspose := by
      calc
        gaugeBlock U * Dk * gaugeBlock U.conjTranspose * (gaugeBlock U * gaugeBlock W * gaugeBlock U.conjTranspose)
          = gaugeBlock U * Dk * (gaugeBlock U.conjTranspose * gaugeBlock U) * gaugeBlock W *
              gaugeBlock U.conjTranspose := by simp [Matrix.mul_assoc]
        _ = gaugeBlock U * (Dk * gaugeBlock W) * gaugeBlock U.conjTranspose := by
            rw [hGB_l]; simp [Matrix.mul_assoc]
    rw [hprod, Matrix.trace_mul_cycle, hGB_l, one_mul]
  exact And.intro hcov (And.intro (hpow k) htr)

/-- **Universal Fuzzy-Dirac Exact Zero Mode for All Matrix Sizes `n`**:
Any highest-weight vector `(X1 + i X2) v = 0, X3 v = r v` lifts to an exact zero mode of `D_X(0,0,r)`. -/
theorem fuzzy_dirac_exact_zero_mode_all_N {n : Nat}
    (X1 X2 X3 : Matrix (Fin n) (Fin n) Complex) (r : Complex) (v : Fin n -> Complex)
    (hHigh : (X1 + HSMul.hSMul Complex.I X2).mulVec v = 0)
    (hDiag : X3.mulVec v = HSMul.hSMul r v) :
    (fuzzyDirac3D X1 X2 X3 0 0 r).mulVec (Sum.elim v 0) = 0 := by
  unfold fuzzyDirac3D
  rw [Matrix.fromBlocks_mulVec]
  simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, Matrix.mulVec_zero, add_zero, zero_smul, sub_zero]
  ext x
  cases x with
  | inl i =>
    simp only [Sum.elim_inl, Pi.zero_apply]
    have h1 : (X3 - HSMul.hSMul r (1 : Matrix (Fin n) (Fin n) Complex)).mulVec v = 0 := by
      rw [Matrix.sub_mulVec, hDiag, Matrix.smul_mulVec, Matrix.one_mulVec, sub_self]
    exact congrFun h1 i
  | inr i =>
    simp only [Sum.elim_inr, Pi.zero_apply]
    exact congrFun hHigh i

/-- Triple-overlap non-abelian 2-cocycle `u i j * u j k * u k i` in a group `G`. -/
def tripleCocycle {G idx : Type*} [Group G] (u : idx -> idx -> G) (i j k : idx) : G :=
  u i j * u j k * u k i

/-- **Exact Non-Abelian Twisted Cech 3-Cocycle Identity & Center Equivalence**:
Over any group `G` with `u b a = Inv.inv (u a b)`, proves the twisted 3-cocycle identity,
abelian-center commutation equivalence, and 0-cochain gauge covariance. -/
theorem nonabelian_twisted_cech_3cocycle_identity {G idx : Type*} [Group G]
    (u : idx -> idx -> G) (hInv : forall a b : idx, u b a = Inv.inv (u a b))
    (g : idx -> G) (i j k l : idx) :
    (u i j * tripleCocycle u j k l * Inv.inv (u i j) =
      tripleCocycle u i j k * tripleCocycle u i k l * Inv.inv (tripleCocycle u i j l)) /\
    (Inv.inv (tripleCocycle u j k l) * tripleCocycle u i j k * tripleCocycle u i k l *
      Inv.inv (tripleCocycle u i j l) = 1 <-> Commute (u i j) (tripleCocycle u j k l)) /\
    (tripleCocycle (fun a b => g a * u a b * Inv.inv (g b)) i j k =
      g i * tripleCocycle u i j k * Inv.inv (g i)) := by
  have htwist : u i j * tripleCocycle u j k l * Inv.inv (u i j) =
      tripleCocycle u i j k * tripleCocycle u i k l * Inv.inv (tripleCocycle u i j l) := by
    unfold tripleCocycle
    simp only [mul_inv_rev, hInv k i, hInv l j, hInv j i, inv_inv]
    group
  have heq : Inv.inv (tripleCocycle u j k l) * tripleCocycle u i j k * tripleCocycle u i k l *
      Inv.inv (tripleCocycle u i j l) = 1 <-> Commute (u i j) (tripleCocycle u j k l) := by
    have hlhs : Inv.inv (tripleCocycle u j k l) * tripleCocycle u i j k * tripleCocycle u i k l *
        Inv.inv (tripleCocycle u i j l) =
        Inv.inv (tripleCocycle u j k l) * (u i j * tripleCocycle u j k l * Inv.inv (u i j)) := by
      rw [htwist]; group
    rw [hlhs]
    constructor
    { intro h1
      have h2 : u i j * tripleCocycle u j k l * Inv.inv (u i j) = tripleCocycle u j k l := by
        calc u i j * tripleCocycle u j k l * Inv.inv (u i j)
            = tripleCocycle u j k l *
                (Inv.inv (tripleCocycle u j k l) * (u i j * tripleCocycle u j k l * Inv.inv (u i j))) := by group
          _ = tripleCocycle u j k l * 1 := by rw [h1]
          _ = tripleCocycle u j k l := mul_one _
      change u i j * tripleCocycle u j k l = tripleCocycle u j k l * u i j
      calc u i j * tripleCocycle u j k l
          = (u i j * tripleCocycle u j k l * Inv.inv (u i j)) * u i j := by group
        _ = tripleCocycle u j k l * u i j := by rw [h2] }
    { intro hcomm
      change u i j * tripleCocycle u j k l = tripleCocycle u j k l * u i j at hcomm
      rw [hcomm]; group }
  have hgauge : tripleCocycle (fun a b => g a * u a b * Inv.inv (g b)) i j k =
      g i * tripleCocycle u i j k * Inv.inv (g i) := by
    unfold tripleCocycle; group
  exact And.intro htwist (And.intro heq hgauge)

/-- **Central Bundle Gerbe Cech Coherence & Nilpotency `delta^2 = 1`**:
When `tripleCocycle u j k l` and central 1-cochains `c a b` lie in `Subgroup.center G`, proves
abelian 3-cocycle closure, 2-coboundary twisting, and `delta(delta c) = 1`. -/
theorem central_cech_coboundary_and_delta_sq_trivial {G idx : Type*} [Group G]
    (u c : idx -> idx -> G)
    (hInvU : forall a b, u b a = Inv.inv (u a b))
    (hInvC : forall a b, c b a = Inv.inv (c a b))
    (i j k l : idx)
    (hZom : Membership.mem (Subgroup.center G) (tripleCocycle u j k l))
    (hZc : forall a b, Membership.mem (Subgroup.center G) (c a b)) :
    (Inv.inv (tripleCocycle u j k l) * tripleCocycle u i j k * tripleCocycle u i k l *
      Inv.inv (tripleCocycle u i j l) = 1) /\
    (tripleCocycle (fun a b => c a b * u a b) i j k =
      tripleCocycle c i j k * tripleCocycle u i j k) /\
    (Inv.inv (tripleCocycle c j k l) * tripleCocycle c i j k * tripleCocycle c i k l *
      Inv.inv (tripleCocycle c i j l) = 1) := by
  have hcomm_om : Commute (u i j) (tripleCocycle u j k l) := Subgroup.mem_center_iff.mp hZom (u i j)
  have h1 := ((nonabelian_twisted_cech_3cocycle_identity u hInvU (fun _ => 1) i j k l).2.1).mpr hcomm_om
  have h2 : tripleCocycle (fun a b => c a b * u a b) i j k =
      tripleCocycle c i j k * tripleCocycle u i j k := by
    unfold tripleCocycle
    have hcjk : u i j * c j k = c j k * u i j := Subgroup.mem_center_iff.mp (hZc j k) (u i j)
    have hcki1 : u j k * c k i = c k i * u j k := Subgroup.mem_center_iff.mp (hZc k i) (u j k)
    have hcki2 : u i j * c k i = c k i * u i j := Subgroup.mem_center_iff.mp (hZc k i) (u i j)
    calc c i j * u i j * (c j k * u j k) * (c k i * u k i)
        = c i j * (u i j * c j k) * (u j k * c k i) * u k i := by group
      _ = c i j * (c j k * u i j) * (c k i * u j k) * u k i := by rw [hcjk, hcki1]
      _ = c i j * c j k * (u i j * c k i) * u j k * u k i := by group
      _ = c i j * c j k * (c k i * u i j) * u j k * u k i := by rw [hcki2]
      _ = c i j * c j k * c k i * (u i j * u j k * u k i) := by group
  have hZc_tri : Membership.mem (Subgroup.center G) (tripleCocycle c j k l) := by
    unfold tripleCocycle; exact Subgroup.mul_mem _ (Subgroup.mul_mem _ (hZc j k) (hZc k l)) (hZc l j)
  have h3 := ((nonabelian_twisted_cech_3cocycle_identity c hInvC (fun _ => 1) i j k l).2.1).mpr
    (Subgroup.mem_center_iff.mp hZc_tri (c i j))
  exact And.intro h1 (And.intro h2 h3)

/-- Ordered boundary path `u 0 1 * u 1 2 * ... * u k (k+1)`. -/
def chainProd {G : Type*} [Group G] (u : Nat -> Nat -> G) : Nat -> G
  | 0 => u 0 1
  | k + 1 => chainProd u k * u (k + 1) (k + 2)

/-- Closed `m`-diamond loop holonomy for `m = k + 3`. -/
def loopHol {G : Type*} [Group G] (u : Nat -> Nat -> G) (k : Nat) : G :=
  chainProd u (k + 1) * u (k + 2) 0

/-- Fan product of the `(m - 2) = k + 1` triple-overlap 2-cocycles triangulating an `m`-cover. -/
def fanTriProd {G : Type*} [Group G] (u : Nat -> Nat -> G) : Nat -> G
  | 0 => tripleCocycle u 0 1 2
  | k + 1 => fanTriProd u k * tripleCocycle u 0 (k + 2) (k + 3)

/-- **General `m`-Overlap `(m - 2)` Telescoping Factorization & 4-Diamond Coherence**:
Proves `loopHol u k = fanTriProd u k` and exact two-triangulation 4-diamond coherence. -/
theorem m_gon_telescoping_factorization_and_4diamond_coherence {G : Type*} [Group G]
    (u : Nat -> Nat -> G) (hInv : forall a b : Nat, u b a = Inv.inv (u a b)) (k : Nat) :
    loopHol u k = fanTriProd u k /\
    tripleCocycle u 0 1 2 * tripleCocycle u 0 2 3 =
      (u 0 1 * tripleCocycle u 1 2 3 * Inv.inv (u 0 1)) * tripleCocycle u 0 1 3 := by
  have htele : forall n : Nat, loopHol u n = fanTriProd u n := by
    intro n
    induction n with
    | zero => simp [loopHol, fanTriProd, chainProd, tripleCocycle]
    | succ n ih =>
      unfold loopHol fanTriProd
      rw [<- ih]
      simp only [loopHol, chainProd, tripleCocycle, hInv (n + 2) 0]
      group
  have h4 : tripleCocycle u 0 1 2 * tripleCocycle u 0 2 3 =
      (u 0 1 * tripleCocycle u 1 2 3 * Inv.inv (u 0 1)) * tripleCocycle u 0 1 3 := by
    have htw := (nonabelian_twisted_cech_3cocycle_identity u hInv (fun _ => 1) 0 1 2 3).1
    rw [htw]; group
  exact And.intro (htele k) h4

/-- Non-commutative ring commutator `[x, y] = x * y - y * x`. -/
def ringComm {R : Type*} [Ring R] (x y : R) : R := x * y - y * x

/-- **Non-Commutative Order-3 BCH Triple-Overlap & Tetrahedral Gerbe Collapse**:
Over any non-commutative `Rat`-algebra `R`, verifies the exact degree-3 BCH triple-overlap defect
and order-3 tetrahedral abelian Cech 3-cocycle obstruction `(1/2)[A, [B, C]]`. -/
theorem bch_triple_and_tetrahedral_o_eps3_central_collapse {R : Type*} [Ring R] [Algebra Rat R]
    (A B C bchW3 : R) :
    let w1 : R := A + B - (A + B)
    let w2 : R := HSMul.hSMul (1 / 2 : Rat) (A * A + B * B + (A + B) * (A + B)) +
      A * B - (A + B) * (A + B)
    let w3 : R := HSMul.hSMul (1 / 6 : Rat) (A * A * A + B * B * B - (A + B) * (A + B) * (A + B)) +
      HSMul.hSMul (1 / 2 : Rat) (A * A * B + A * B * B - (A * A + B * B) * (A + B) +
        (A + B) * (A + B) * (A + B)) - A * B * (A + B)
    let log3 : R := w3 - HSMul.hSMul (1 / 2 : Rat) (w1 * w2 + w2 * w1) + HSMul.hSMul (1 / 3 : Rat) (w1 * w1 * w1)
    let F : R := HSMul.hSMul (1 / 2 : Rat) (ringComm B C)
    let P1 : R := A
    let P2 : R := HSMul.hSMul (1 / 2 : Rat) (A * A) - F
    let P3 : R := HSMul.hSMul (1 / 6 : Rat) (A * A * A) - F * A - bchW3
    let Q1 : R := -A
    let Q2 : R := HSMul.hSMul (1 / 2 : Rat) (A * A) + F
    let Q3 : R := -(HSMul.hSMul (1 / 6 : Rat) (A * A * A)) - F * A + bchW3
    let tet1 : R := Q1 + P1
    let tet2 : R := Q2 + P1 * Q1 + P2
    let tet3 : R := Q3 + P1 * Q2 + P2 * Q1 + P3
    (log3 = HSMul.hSMul (1 / 3 : Rat) (ringComm A (ringComm A B)) + HSMul.hSMul (1 / 6 : Rat) (ringComm B (ringComm A B))) /\
    ((ringComm A (ringComm A B) = 0 /\ ringComm B (ringComm A B) = 0) -> log3 = 0) /\
    (tet1 = 0 /\ tet2 = 0 /\ tet3 = HSMul.hSMul (1 / 2 : Rat) (ringComm A (ringComm B C))) /\
    (ringComm A (ringComm B C) = 0 -> tet3 = 0) := by
  dsimp only
  have hlog :
      (HSMul.hSMul (1 / 6 : Rat) (A * A * A + B * B * B - (A + B) * (A + B) * (A + B)) +
        HSMul.hSMul (1 / 2 : Rat) (A * A * B + A * B * B - (A * A + B * B) * (A + B) +
          (A + B) * (A + B) * (A + B)) - A * B * (A + B)) -
      HSMul.hSMul (1 / 2 : Rat) ((A + B - (A + B)) *
          (HSMul.hSMul (1 / 2 : Rat) (A * A + B * B + (A + B) * (A + B)) + A * B - (A + B) * (A + B)) +
        (HSMul.hSMul (1 / 2 : Rat) (A * A + B * B + (A + B) * (A + B)) + A * B - (A + B) * (A + B)) *
          (A + B - (A + B))) +
      HSMul.hSMul (1 / 3 : Rat) ((A + B - (A + B)) * (A + B - (A + B)) * (A + B - (A + B))) =
      HSMul.hSMul (1 / 3 : Rat) (ringComm A (ringComm A B)) + HSMul.hSMul (1 / 6 : Rat) (ringComm B (ringComm A B)) := by
    unfold ringComm
    simp only [sub_self, zero_mul, mul_zero, add_zero, smul_zero, sub_zero]
    noncomm_ring; module
  have htet1 : -A + A = 0 := by abel
  have htet2 : (HSMul.hSMul (1 / 2 : Rat) (A * A) + HSMul.hSMul (1 / 2 : Rat) (ringComm B C)) + A * (-A) +
      (HSMul.hSMul (1 / 2 : Rat) (A * A) - HSMul.hSMul (1 / 2 : Rat) (ringComm B C)) = 0 := by
    unfold ringComm; noncomm_ring; module
  have htet3 : (-(HSMul.hSMul (1 / 6 : Rat) (A * A * A)) - HSMul.hSMul (1 / 2 : Rat) (ringComm B C) * A + bchW3) +
      A * (HSMul.hSMul (1 / 2 : Rat) (A * A) + HSMul.hSMul (1 / 2 : Rat) (ringComm B C)) +
      (HSMul.hSMul (1 / 2 : Rat) (A * A) - HSMul.hSMul (1 / 2 : Rat) (ringComm B C)) * (-A) +
      (HSMul.hSMul (1 / 6 : Rat) (A * A * A) - HSMul.hSMul (1 / 2 : Rat) (ringComm B C) * A - bchW3) =
      HSMul.hSMul (1 / 2 : Rat) (ringComm A (ringComm B C)) := by
    unfold ringComm; noncomm_ring; module
  refine And.intro hlog (And.intro ?_ (And.intro (And.intro htet1 (And.intro htet2 htet3)) ?_))
  { intro h; rw [hlog, h.1, h.2, smul_zero, smul_zero, add_zero] }
  { intro h; rw [htet3, h, smul_zero] }

/-! ## Part IV: Schrieffer-Wolff Elimination, Araki-Connes Cocycles & Sharp SOT Telescoping -/

/-- **Exact Order-3 Non-Commutative Schrieffer-Wolff Homological Elimination**:
Over any non-commutative `Rat`-algebra `R`, solving the order 1..3 Bravyi-DiVincenzo-Loss
homological equations eliminates all off-diagonal couplings through cubic order. -/
theorem sw_order3_homological_elimination {R : Type*} [Ring R] [Algebra Rat R]
    (H0 Vd Vod S1 S2 S3 : R)
    (h1 : ringComm S1 H0 = -Vod)
    (h2 : ringComm S2 H0 = -ringComm S1 Vd)
    (h3 : ringComm S3 H0 = -ringComm S2 Vd - HSMul.hSMul (1 / 3 : Rat) (ringComm S1 (ringComm S1 Vod))) :
    let c1 : R := Vd + Vod + ringComm S1 H0
    let c2 : R := ringComm S2 H0 + ringComm S1 Vd + ringComm S1 Vod +
      HSMul.hSMul (1 / 2 : Rat) (ringComm S1 (ringComm S1 H0))
    let c3 : R := ringComm S3 H0 + ringComm S2 Vd + ringComm S2 Vod +
      HSMul.hSMul (1 / 2 : Rat) (ringComm S1 (ringComm S1 Vd)) +
      HSMul.hSMul (1 / 2 : Rat) (ringComm S1 (ringComm S1 Vod)) +
      HSMul.hSMul (1 / 2 : Rat) (ringComm S1 (ringComm S2 H0)) +
      HSMul.hSMul (1 / 2 : Rat) (ringComm S2 (ringComm S1 H0)) +
      HSMul.hSMul (1 / 6 : Rat) (ringComm S1 (ringComm S1 (ringComm S1 H0)))
    c1 = Vd /\
    c2 = HSMul.hSMul (1 / 2 : Rat) (ringComm S1 Vod) /\
    c3 = HSMul.hSMul (1 / 2 : Rat) (ringComm S2 Vod) := by
  dsimp only; rw [h1, h2, h3]
  refine And.intro ?_ (And.intro ?_ ?_)
  { abel }
  { unfold ringComm; noncomm_ring; module }
  { unfold ringComm; noncomm_ring; module }

/-- **Schrieffer-Wolff Dressed Relational Observable Commutator Suppression Bound**:
Unitary dressing `U` block-diagonalizing `H` suppresses the commutator of any bare relational
observable (`[H0, O] = 0`) to `2 * norm O * (norm dH + norm Rod)`. -/
theorem sw_dressed_observable_unitary_commutator_bound {Alg : Type*}
    [NormedRing Alg] [NormedAlgebra Complex Alg]
    (H H0 dH Rod obs U Ustar : Alg)
    (hUU : U * Ustar = 1) (hUU' : Ustar * U = 1)
    (hIso : forall X : Alg, norm (U * X * Ustar) = norm X)
    (hSW : Ustar * H * U = H0 + dH + Rod)
    (hRel : ringComm H0 obs = 0) :
    let obsTilde : Alg := U * obs * Ustar
    ringComm H obsTilde = U * ringComm (dH + Rod) obs * Ustar /\
    norm (ringComm H obsTilde) <= 2 * norm obs * (norm dH + norm Rod) /\
    (ringComm dH obs = 0 -> norm (ringComm H obsTilde) <= 2 * norm obs * norm Rod) := by
  dsimp only
  have hH_rec : H = U * (H0 + dH + Rod) * Ustar := by
    calc H = 1 * H * 1 := by simp
      _ = (U * Ustar) * H * (U * Ustar) := by rw [hUU]
      _ = U * (Ustar * H * U) * Ustar := by simp [mul_assoc]
      _ = U * (H0 + dH + Rod) * Ustar := by rw [hSW]
  have hcomm_add : ringComm (H0 + dH + Rod) obs = ringComm (dH + Rod) obs := by
    have hlin : ringComm (H0 + (dH + Rod)) obs = ringComm H0 obs + ringComm (dH + Rod) obs := by
      unfold ringComm; noncomm_ring
    rw [add_assoc, hlin, hRel, zero_add]
  have hinter : ringComm H (U * obs * Ustar) = U * ringComm (dH + Rod) obs * Ustar := by
    unfold ringComm; rw [hH_rec]
    have h1 : U * (H0 + dH + Rod) * Ustar * (U * obs * Ustar) = U * ((H0 + dH + Rod) * obs) * Ustar := by
      calc U * (H0 + dH + Rod) * Ustar * (U * obs * Ustar)
          = U * (H0 + dH + Rod) * (Ustar * U) * obs * Ustar := by simp [mul_assoc]
        _ = U * ((H0 + dH + Rod) * obs) * Ustar := by rw [hUU']; simp [mul_assoc]
    have h2 : U * obs * Ustar * (U * (H0 + dH + Rod) * Ustar) = U * (obs * (H0 + dH + Rod)) * Ustar := by
      calc U * obs * Ustar * (U * (H0 + dH + Rod) * Ustar)
          = U * obs * (Ustar * U) * (H0 + dH + Rod) * Ustar := by simp [mul_assoc]
        _ = U * (obs * (H0 + dH + Rod)) * Ustar := by rw [hUU']; simp [mul_assoc]
    rw [h1, h2]
    have hsub : U * ((H0 + dH + Rod) * obs) * Ustar - U * (obs * (H0 + dH + Rod)) * Ustar =
        U * ringComm (H0 + dH + Rod) obs * Ustar := by unfold ringComm; noncomm_ring
    rw [hsub, hcomm_add]; rfl
  have hcomm_norm : forall X Y : Alg, norm (ringComm X Y) <= 2 * norm Y * norm X := by
    intro X Y; unfold ringComm
    calc norm (X * Y - Y * X) <= norm (X * Y) + norm (Y * X) := norm_sub_le _ _
      _ <= norm X * norm Y + norm Y * norm X := add_le_add (norm_mul_le _ _) (norm_mul_le _ _)
      _ = 2 * norm Y * norm X := by ring
  have hbound : norm (ringComm H (U * obs * Ustar)) <= 2 * norm obs * (norm dH + norm Rod) := by
    rw [hinter, hIso]
    calc norm (ringComm (dH + Rod) obs) <= 2 * norm obs * norm (dH + Rod) := hcomm_norm (dH + Rod) obs
      _ <= 2 * norm obs * (norm dH + norm Rod) :=
            mul_le_mul_of_nonneg_left (norm_add_le dH Rod) (by positivity)
  refine And.intro hinter (And.intro hbound ?_)
  intro hdiag; rw [hinter, hIso]
  have hsimp : ringComm (dH + Rod) obs = ringComm Rod obs := by
    have hlin : ringComm (dH + Rod) obs = ringComm dH obs + ringComm Rod obs := by unfold ringComm; noncomm_ring
    rw [hlin, hdiag, zero_add]
  rw [hsimp]; exact hcomm_norm Rod obs

/-- **Araki-Dyson Series Convergence & Tail Stability Bound**:
Termwise bounds `norm (D n) <= (|s| * M)^n / n!` yield absolute norm convergence, stability
`norm (tsum D - 1) <= exp(|s| * M) - 1`, and exact truncation tail bounds. -/
theorem araki_dyson_series_convergence_and_stability_bound {Alg : Type*}
    [NormedRing Alg] [CompleteSpace Alg]
    (s M : Real) (_hM : 0 <= M) (D : Nat -> Alg)
    (hD0 : D 0 = 1)
    (hBound : forall n : Nat, norm (D n) <= (abs s * M) ^ n / (n.factorial : Real)) :
    Summable (fun n : Nat => norm (D n)) /\
    Summable D /\
    norm ((tsum (fun n : Nat => D n)) - 1) <= Real.exp (abs s * M) - 1 /\
    (forall K : Nat, norm ((tsum (fun n : Nat => D n)) - Finset.sum (Finset.range (K + 1)) D) <=
      Real.exp (abs s * M) - Finset.sum (Finset.range (K + 1)) (fun n => (abs s * M) ^ n / (n.factorial : Real))) := by
  set x : Real := abs s * M
  have hexp_eq : forall y : Real, Real.exp y = NormedSpace.exp y := by
    intro y
    have hd1 : forall t : Real, HasDerivAt (fun u : Real => NormedSpace.exp (-u)) (-(NormedSpace.exp (-t))) t := by
      intro t
      have h := hasDerivAt_exp_smul_const (-1 : Real) t
      have hfn : (fun u : Real => NormedSpace.exp (HSMul.hSMul u (-1 : Real))) = (fun u : Real => NormedSpace.exp (-u)) := by
        ext u; congr 1; simp
      rw [hfn] at h
      convert h using 1
      simp
    have hd : forall t : Real, HasDerivAt (fun u : Real => Real.exp u * NormedSpace.exp (-u)) 0 t := by
      intro t
      convert (Real.hasDerivAt_exp t).mul (hd1 t) using 1
      ring
    have hconst : Real.exp y * NormedSpace.exp (-y) = Real.exp 0 * NormedSpace.exp (-0) :=
      is_const_of_deriv_eq_zero (fun t => (hd t).differentiableAt) (fun t => (hd t).deriv) y 0
    simp only [Real.exp_zero, neg_zero, NormedSpace.exp_zero, mul_one] at hconst
    have hinv : NormedSpace.exp (-y) * NormedSpace.exp y = 1 := by
      rw [<- NormedSpace.exp_add_of_commute (Commute.all (-y) y), neg_add_cancel, NormedSpace.exp_zero]
    calc
      Real.exp y = Real.exp y * (NormedSpace.exp (-y) * NormedSpace.exp y) := by rw [hinv, mul_one]
      _ = (Real.exp y * NormedSpace.exp (-y)) * NormedSpace.exp y := by ring
      _ = NormedSpace.exp y := by rw [hconst, one_mul]
  have hexp_hasSum : HasSum (fun n : Nat => x ^ n / (n.factorial : Real)) (Real.exp x) := by
    rw [hexp_eq x]
    exact NormedSpace.expSeries_div_hasSum_exp x
  have hexp_summable : Summable (fun n : Nat => x ^ n / (n.factorial : Real)) := hexp_hasSum.summable
  have hnorm_summable : Summable (fun n : Nat => norm (D n)) :=
    Summable.of_nonneg_of_le (fun n => norm_nonneg (D n)) hBound hexp_summable
  have hD_summable : Summable D := hnorm_summable.of_norm
  have htail_bound : forall K : Nat,
      norm ((tsum (fun n : Nat => D n)) - Finset.sum (Finset.range (K + 1)) D) <=
        Real.exp x - Finset.sum (Finset.range (K + 1)) (fun n => x ^ n / (n.factorial : Real)) := by
    intro K
    have hsplit_D : tsum D =
        Finset.sum (Finset.range (K + 1)) D + tsum (fun n : Nat => D (n + (K + 1))) :=
      (hD_summable.sum_add_tsum_nat_add (K + 1)).symm
    have hsplit_exp : Real.exp x =
        Finset.sum (Finset.range (K + 1)) (fun n => x ^ n / (n.factorial : Real)) +
        tsum (fun n : Nat => x ^ (n + (K + 1)) / ((n + (K + 1)).factorial : Real)) := by
      rw [<- hexp_hasSum.tsum_eq]
      exact (hexp_summable.sum_add_tsum_nat_add (K + 1)).symm
    have hdiff_D : tsum D - Finset.sum (Finset.range (K + 1)) D =
        tsum (fun n : Nat => D (n + (K + 1))) := by rw [hsplit_D, add_sub_cancel_left]
    have hdiff_exp : Real.exp x - Finset.sum (Finset.range (K + 1)) (fun n => x ^ n / (n.factorial : Real)) =
        tsum (fun n : Nat => x ^ (n + (K + 1)) / ((n + (K + 1)).factorial : Real)) := by
      rw [hsplit_exp, add_sub_cancel_left]
    rw [hdiff_D, hdiff_exp]
    have hshift_norm : Summable (fun n : Nat => norm (D (n + (K + 1)))) :=
      (summable_nat_add_iff (K + 1)).mpr hnorm_summable
    have hshift_exp : Summable (fun n : Nat => x ^ (n + (K + 1)) / ((n + (K + 1)).factorial : Real)) :=
      (summable_nat_add_iff (K + 1)).mpr hexp_summable
    calc
      norm (tsum (fun n : Nat => D (n + (K + 1)))) <= tsum (fun n : Nat => norm (D (n + (K + 1)))) :=
        norm_tsum_le_tsum_norm hshift_norm
      _ <= tsum (fun n : Nat => x ^ (n + (K + 1)) / ((n + (K + 1)).factorial : Real)) :=
        hshift_norm.tsum_le_tsum (fun n => hBound (n + (K + 1))) hshift_exp
  have hstab : norm ((tsum (fun n : Nat => D n)) - 1) <= Real.exp x - 1 := by
    simpa [Finset.range_one, hD0] using htail_bound 0
  exact And.intro hnorm_summable (And.intro hD_summable (And.intro hstab htail_bound))

/-- Modular automorphism group `exp(-i s K) X exp(i s K)` in a complete normed complex algebra. -/
noncomputable def modFlow {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    (K : Alg) (s : Real) (X : Alg) : Alg :=
  NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) * X *
    NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)

/-- Exact Connes-Araki Radon-Nikodym cocycle `exp(-i s (K - V)) exp(i s K)`. -/
noncomputable def arakiCocycle {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    (K V : Alg) (s : Real) : Alg :=
  NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
    NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)

/-- Reversed-ordering Dyson cocycle `exp(-i s K) exp(i s (K + V))`. -/
noncomputable def arakiRevCocycle {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    (K V : Alg) (s : Real) : Alg :=
  NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
    NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V))

/-- Inverse Connes-Araki Radon-Nikodym cocycle `exp(-i s K) exp(i s (K - V))`. -/
noncomputable def arakiCocycleInv {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    (K V : Alg) (s : Real) : Alg :=
  NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
    NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V))

private lemma exp_smul_add_cancel {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    [CompleteSpace Alg] (a b : Complex) (M : Alg) :
    NormedSpace.exp (HSMul.hSMul a M) * NormedSpace.exp (HSMul.hSMul b M) =
      NormedSpace.exp (HSMul.hSMul (a + b) M) := by
  let _ : NormedAlgebra Rat Alg := NormedAlgebra.restrictScalars Rat Complex Alg
  have hcomm : Commute (HSMul.hSMul a M) (HSMul.hSMul b M) := (Commute.refl M).smul_left a |>.smul_right b
  rw [<- NormedSpace.exp_add_of_commute hcomm, <- add_smul]

private lemma hasDerivAt_exp_real_mul {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    [CompleteSpace Alg] (M : Alg) (s : Real) :
    HasDerivAt (fun t : Real => NormedSpace.exp (HSMul.hSMul (t : Complex) M))
      (NormedSpace.exp (HSMul.hSMul (s : Complex) M) * M) s := by
  let _ : NormedAlgebra Real Alg := NormedAlgebra.restrictScalars Real Complex Alg
  have h_real : HasDerivAt (fun t : Real => NormedSpace.exp (HSMul.hSMul t M))
      (NormedSpace.exp (HSMul.hSMul s M) * M) s := hasDerivAt_exp_smul_const M s
  have heq : (fun t : Real => NormedSpace.exp (HSMul.hSMul (t : Complex) M)) =
      (fun t : Real => NormedSpace.exp (HSMul.hSMul t M)) := by
    ext t; exact congrArg NormedSpace.exp (Complex.coe_smul t M)
  rw [heq, Complex.coe_smul]
  exact h_real

/-- **Exact Connes-Araki Cocycle Identities & Left-Ordered Dyson ODE**:
Proves normalization, invertibility, 1-cocycle law, modular intertwining, 3-state Connes chain rule,
and left-ordered Araki-Dyson ODE `d/ds u_{K,V}(s) = u_{K,V}(s) * (i * modFlow K s V)`. -/
theorem araki_connes_cocycle_exact_identities_and_ode {Alg : Type*}
    [NormedRing Alg] [NormedAlgebra Complex Alg] [CompleteSpace Alg]
    (K V V1 V2 X : Alg) (s t : Real) :
    arakiCocycle K V 0 = 1 /\
    arakiCocycle K V s * arakiCocycleInv K V s = 1 /\
    arakiCocycleInv K V s * arakiCocycle K V s = 1 /\
    arakiCocycle K V (s + t) = arakiCocycle K V s * modFlow K s (arakiCocycle K V t) /\
    arakiCocycle K V s * modFlow K s X * arakiCocycleInv K V s = modFlow (K - V) s X /\
    arakiCocycle (K - V1) V2 s * arakiCocycle K V1 s = arakiCocycle K (V1 + V2) s /\
    HasDerivAt (fun tau : Real => arakiCocycle K V tau)
      (arakiCocycle K V s * HSMul.hSMul Complex.I (modFlow K s V)) s := by
  have h0 : arakiCocycle K V 0 = 1 := by simp [arakiCocycle, NormedSpace.exp_zero]
  have hKmid : NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) = 1 := by
    rw [exp_smul_add_cancel, add_neg_cancel, zero_smul, NormedSpace.exp_zero]
  have hinv_r : arakiCocycle K V s * arakiCocycleInv K V s = 1 := by
    unfold arakiCocycle arakiCocycleInv
    calc
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
          NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
          (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)))
        = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)) := by simp [mul_assoc]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)) := by rw [hKmid, mul_one]
      _ = 1 := by rw [exp_smul_add_cancel, neg_add_cancel, zero_smul, NormedSpace.exp_zero]
  have hinv_l : arakiCocycleInv K V s * arakiCocycle K V s = 1 := by
    unfold arakiCocycle arakiCocycleInv
    calc
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
          NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)) *
          (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K))
        = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V))) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) := by simp [mul_assoc]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) := by
            rw [exp_smul_add_cancel, add_neg_cancel, zero_smul, NormedSpace.exp_zero, mul_one]
      _ = 1 := by rw [exp_smul_add_cancel, neg_add_cancel, zero_smul, NormedSpace.exp_zero]
  have hcocycle : arakiCocycle K V (s + t) = arakiCocycle K V s * modFlow K s (arakiCocycle K V t) := by
    unfold arakiCocycle modFlow
    have hs1 : -(Complex.I * ((s + t : Real) : Complex)) =
        -(Complex.I * (s : Complex)) + -(Complex.I * (t : Complex)) := by push_cast; ring
    have hs2 : Complex.I * ((s + t : Real) : Complex) =
        Complex.I * (t : Complex) + Complex.I * (s : Complex) := by push_cast; ring
    calc
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * ((s + t : Real) : Complex))) (K - V)) *
          NormedSpace.exp (HSMul.hSMul (Complex.I * ((s + t : Real) : Complex)) K)
        = (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            NormedSpace.exp (HSMul.hSMul (-(Complex.I * (t : Complex))) (K - V))) *
          (NormedSpace.exp (HSMul.hSMul (Complex.I * (t : Complex)) K) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)) := by
            rw [exp_smul_add_cancel, exp_smul_add_cancel, hs1, hs2]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)) *
            NormedSpace.exp (HSMul.hSMul (-(Complex.I * (t : Complex))) (K - V)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (t : Complex)) K) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) := by rw [hKmid]; simp [mul_assoc]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
            (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
              (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (t : Complex))) (K - V)) *
                NormedSpace.exp (HSMul.hSMul (Complex.I * (t : Complex)) K)) *
              NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)) := by simp [mul_assoc]
  have hinter : arakiCocycle K V s * modFlow K s X * arakiCocycleInv K V s = modFlow (K - V) s X := by
    unfold arakiCocycle arakiCocycleInv modFlow
    calc
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
          NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
          (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) * X *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)) *
          (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)))
        = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)) *
            X *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)) := by simp [mul_assoc]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) * X *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V)) := by rw [hKmid]; simp [mul_assoc]
  have hchain : arakiCocycle (K - V1) V2 s * arakiCocycle K V1 s = arakiCocycle K (V1 + V2) s := by
    unfold arakiCocycle
    have hsub : K - V1 - V2 = K - (V1 + V2) := by abel
    rw [hsub]
    calc
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - (V1 + V2))) *
          NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V1)) *
          (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V1)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K))
        = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - (V1 + V2))) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K - V1)) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V1))) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) := by simp [mul_assoc]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - (V1 + V2))) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) := by
            rw [exp_smul_add_cancel, add_neg_cancel, zero_smul, NormedSpace.exp_zero, mul_one]
  have hrew : forall (c : Complex) (M : Alg),
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (c * (tau : Complex)) M)) =
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (tau : Complex) (HSMul.hSMul c M))) := by
    intro c M; ext tau; rw [mul_comm c (tau : Complex), mul_smul]
  have hrew_neg : forall (c : Complex) (M : Alg),
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (-(c * (tau : Complex))) M)) =
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (tau : Complex) (-(HSMul.hSMul c M)))) := by
    intro c M; ext tau
    have : HSMul.hSMul (-(c * (tau : Complex))) M = HSMul.hSMul (tau : Complex) (-(HSMul.hSMul c M)) := by
      rw [smul_neg, <- mul_smul, <- neg_smul]; congr 1; ring
    rw [this]
  have hd_u : HasDerivAt (fun tau : Real => arakiCocycle K V tau)
      (arakiCocycle K V s * HSMul.hSMul Complex.I (modFlow K s V)) s := by
    have hf : HasDerivAt (fun tau : Real => NormedSpace.exp (HSMul.hSMul (-(Complex.I * (tau : Complex))) (K - V)))
        (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) * (-(HSMul.hSMul Complex.I (K - V)))) s := by
      rw [hrew_neg Complex.I (K - V)]
      simpa [<- smul_neg, <- mul_smul, mul_comm, neg_smul] using
        hasDerivAt_exp_real_mul (-(HSMul.hSMul Complex.I (K - V))) s
    have hg : HasDerivAt (fun tau : Real => NormedSpace.exp (HSMul.hSMul (Complex.I * (tau : Complex)) K))
        (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) * HSMul.hSMul Complex.I K) s := by
      rw [hrew Complex.I K]
      simpa [<- mul_smul, mul_comm] using hasDerivAt_exp_real_mul (HSMul.hSMul Complex.I K) s
    have hprod := hf.mul hg
    have hEqVal :
        NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) * (-(HSMul.hSMul Complex.I (K - V))) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) +
          NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V)) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) * HSMul.hSMul Complex.I K) =
        arakiCocycle K V s * HSMul.hSMul Complex.I (modFlow K s V) := by
      unfold arakiCocycle modFlow
      set E1 : Alg := NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) (K - V))
      set E2 : Alg := NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)
      have hKcomm : Commute E2 K := ((Commute.refl K).smul_left _).exp_left
      have hKcomm_i : E2 * HSMul.hSMul Complex.I K = HSMul.hSMul Complex.I K * E2 := by
        rw [mul_smul_comm, smul_mul_assoc, hKcomm.eq]
      have hlin : -(HSMul.hSMul Complex.I (K - V)) + HSMul.hSMul Complex.I K = HSMul.hSMul Complex.I V := by
        rw [smul_sub, neg_sub]; abel
      symm
      calc
        E1 * E2 * HSMul.hSMul Complex.I (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) * V * E2)
          = E1 * (E2 * NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)) * HSMul.hSMul Complex.I V * E2 := by
              simp only [mul_smul_comm, smul_mul_assoc, mul_assoc]
        _ = E1 * HSMul.hSMul Complex.I V * E2 := by rw [hKmid, mul_one]
        _ = E1 * (-(HSMul.hSMul Complex.I (K - V)) + HSMul.hSMul Complex.I K) * E2 := by rw [hlin]
        _ = E1 * (-(HSMul.hSMul Complex.I (K - V))) * E2 + E1 * (HSMul.hSMul Complex.I K * E2) := by
              rw [mul_add, add_mul, mul_assoc]; simp only [mul_assoc]
        _ = E1 * (-(HSMul.hSMul Complex.I (K - V))) * E2 + E1 * (E2 * HSMul.hSMul Complex.I K) := by rw [hKcomm_i]
    rw [<- hEqVal]; exact hprod
  exact And.intro h0 (And.intro hinv_r (And.intro hinv_l (And.intro hcocycle (And.intro hinter (And.intro hchain hd_u)))))

/-- **Reversed-Order Araki-Dyson Cocycle & Right-Ordered ODE**:
Proves the right-twisted 1-cocycle law `w(s+t) = modFlow K s (w t) * w s` and right-ordered ODE. -/
theorem araki_reversed_cocycle_and_right_ode {Alg : Type*}
    [NormedRing Alg] [NormedAlgebra Complex Alg] [CompleteSpace Alg]
    (K V : Alg) (s t : Real) :
    arakiRevCocycle K V (s + t) = modFlow K s (arakiRevCocycle K V t) * arakiRevCocycle K V s /\
    HasDerivAt (fun tau : Real => arakiRevCocycle K V tau)
      (HSMul.hSMul Complex.I (modFlow K s V) * arakiRevCocycle K V s) s := by
  have hKmid : NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) = 1 := by
    rw [exp_smul_add_cancel, add_neg_cancel, zero_smul, NormedSpace.exp_zero]
  have hrev : arakiRevCocycle K V (s + t) = modFlow K s (arakiRevCocycle K V t) * arakiRevCocycle K V s := by
    unfold arakiRevCocycle modFlow
    have hs1 : -(Complex.I * ((s + t : Real) : Complex)) =
        -(Complex.I * (s : Complex)) + -(Complex.I * (t : Complex)) := by push_cast; ring
    have hs2 : Complex.I * ((s + t : Real) : Complex) =
        Complex.I * (t : Complex) + Complex.I * (s : Complex) := by push_cast; ring
    calc
      NormedSpace.exp (HSMul.hSMul (-(Complex.I * ((s + t : Real) : Complex))) K) *
          NormedSpace.exp (HSMul.hSMul (Complex.I * ((s + t : Real) : Complex)) (K + V))
        = (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            NormedSpace.exp (HSMul.hSMul (-(Complex.I * (t : Complex))) K)) *
          (NormedSpace.exp (HSMul.hSMul (Complex.I * (t : Complex)) (K + V)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V))) := by
            rw [exp_smul_add_cancel, exp_smul_add_cancel, hs1, hs2]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            NormedSpace.exp (HSMul.hSMul (-(Complex.I * (t : Complex))) K) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (t : Complex)) (K + V)) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
              NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V)) := by rw [hKmid]; simp [mul_assoc]
      _ = NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (t : Complex))) K) *
              NormedSpace.exp (HSMul.hSMul (Complex.I * (t : Complex)) (K + V))) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) *
            (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
              NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V))) := by simp [mul_assoc]
  have hrew : forall (c : Complex) (M : Alg),
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (c * (tau : Complex)) M)) =
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (tau : Complex) (HSMul.hSMul c M))) := by
    intro c M; ext tau; rw [mul_comm c (tau : Complex), mul_smul]
  have hrew_neg : forall (c : Complex) (M : Alg),
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (-(c * (tau : Complex))) M)) =
      (fun tau : Real => NormedSpace.exp (HSMul.hSMul (tau : Complex) (-(HSMul.hSMul c M)))) := by
    intro c M; ext tau
    have : HSMul.hSMul (-(c * (tau : Complex))) M = HSMul.hSMul (tau : Complex) (-(HSMul.hSMul c M)) := by
      rw [smul_neg, <- mul_smul, <- neg_smul]; congr 1; ring
    rw [this]
  have hd_w : HasDerivAt (fun tau : Real => arakiRevCocycle K V tau)
      (HSMul.hSMul Complex.I (modFlow K s V) * arakiRevCocycle K V s) s := by
    have hf : HasDerivAt (fun tau : Real => NormedSpace.exp (HSMul.hSMul (-(Complex.I * (tau : Complex))) K))
        (NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) * (-(HSMul.hSMul Complex.I K))) s := by
      rw [hrew_neg Complex.I K]
      simpa [<- smul_neg, <- mul_smul, mul_comm, neg_smul] using
        hasDerivAt_exp_real_mul (-(HSMul.hSMul Complex.I K)) s
    have hg : HasDerivAt (fun tau : Real => NormedSpace.exp (HSMul.hSMul (Complex.I * (tau : Complex)) (K + V)))
        (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V)) * HSMul.hSMul Complex.I (K + V)) s := by
      rw [hrew Complex.I (K + V)]
      simpa [<- mul_smul, mul_comm] using hasDerivAt_exp_real_mul (HSMul.hSMul Complex.I (K + V)) s
    have hprod := hf.mul hg
    have hEqVal :
        NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) * (-(HSMul.hSMul Complex.I K)) *
            NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V)) +
          NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K) *
            (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V)) * HSMul.hSMul Complex.I (K + V)) =
        HSMul.hSMul Complex.I (modFlow K s V) * arakiRevCocycle K V s := by
      unfold arakiRevCocycle modFlow
      set F1 : Alg := NormedSpace.exp (HSMul.hSMul (-(Complex.I * (s : Complex))) K)
      set F2 : Alg := NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) (K + V))
      have hKVcomm : Commute F2 (K + V) := ((Commute.refl _).smul_left _).exp_left
      have hKVcomm_i : F2 * HSMul.hSMul Complex.I (K + V) = HSMul.hSMul Complex.I (K + V) * F2 := by
        rw [mul_smul_comm, smul_mul_assoc, hKVcomm.eq]
      have hlin : -(HSMul.hSMul Complex.I K) + HSMul.hSMul Complex.I (K + V) = HSMul.hSMul Complex.I V := by
        rw [smul_add]; abel
      symm
      calc
        HSMul.hSMul Complex.I (F1 * V * NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K)) * (F1 * F2)
          = F1 * HSMul.hSMul Complex.I V * (NormedSpace.exp (HSMul.hSMul (Complex.I * (s : Complex)) K) * F1) * F2 := by
              simp only [mul_smul_comm, smul_mul_assoc, mul_assoc]
        _ = F1 * HSMul.hSMul Complex.I V * F2 := by rw [hKmid, mul_one]
        _ = F1 * (-(HSMul.hSMul Complex.I K) + HSMul.hSMul Complex.I (K + V)) * F2 := by rw [hlin]
        _ = F1 * (-(HSMul.hSMul Complex.I K)) * F2 + F1 * (HSMul.hSMul Complex.I (K + V) * F2) := by
              rw [mul_add, add_mul, mul_assoc]; simp only [mul_assoc]
        _ = F1 * (-(HSMul.hSMul Complex.I K)) * F2 + F1 * (F2 * HSMul.hSMul Complex.I (K + V)) := by rw [hKVcomm_i]
    rw [<- hEqVal]; exact hprod
  exact And.intro hrev hd_w

/-- Triple-overlap 2-cocycle `u i j * u j k * u k i` in a normed ring. -/
def tripleOm {Alg idx : Type*} [Ring Alg] (u : idx -> idx -> Alg) (i j k : idx) : Alg :=
  u i j * u j k * u k i

/-- Quadruple-overlap cyclic-conjugate defect `tripleOm u j l k * u i j * tripleOm u j k l * u j i` in a normed ring
(agreeing with the abelian Cech 3-cocycle defect when central). -/
def quadDeltaAb {Alg idx : Type*} [Ring Alg] (u : idx -> idx -> Alg) (i j k l : idx) : Alg :=
  tripleOm u j l k * u i j * tripleOm u j k l * u j i

/-- **Interacting Multi-Diamond Araki Cocycle & Abelian Center Stability Bound**:
Uniform pairwise perturbation `norm (u' a b - u a b) <= delta` yields exact stability constants
`3 * delta` on triple overlaps and `8 * delta` on quadruple-overlap Cech 3-cocycles. -/
theorem interacting_multidiamond_cocycle_center_stability {Alg idx : Type*} [NormedRing Alg]
    (u u' : idx -> idx -> Alg) (delta : Real)
    (hu : forall a b, norm (u a b) <= 1)
    (hu' : forall a b, norm (u' a b) <= 1)
    (hpert : forall a b, norm (u' a b - u a b) <= delta)
    (i j k l : idx) :
    norm (tripleOm u' i j k - tripleOm u i j k) <= 3 * delta /\
    norm (quadDeltaAb u' i j k l - quadDeltaAb u i j k l) <= 8 * delta /\
    norm (quadDeltaAb u' i j k l - 1) <= norm (quadDeltaAb u i j k l - 1) + 8 * delta := by
  have hdelta_nn : 0 <= delta := le_trans (norm_nonneg _) (hpert i j)
  have hmul3 : forall x y z : Alg, norm x <= 1 -> norm y <= 1 -> norm z <= 1 -> norm (x * y * z) <= 1 := by
    intro x y z hx hy hz
    calc norm (x * y * z) <= norm (x * y) * norm z := norm_mul_le _ _
      _ <= (norm x * norm y) * norm z := mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _)
      _ <= (1 * 1) * 1 := by gcongr
      _ = 1 := by ring
  have htriple : forall a b c : idx, norm (tripleOm u' a b c - tripleOm u a b c) <= 3 * delta := by
    intro a b c
    have htele : tripleOm u' a b c - tripleOm u a b c =
        (u' a b - u a b) * (u' b c * u' c a) +
        u a b * ((u' b c - u b c) * u' c a) +
        (u a b * u b c) * (u' c a - u c a) := by
      unfold tripleOm; noncomm_ring
    rw [htele]
    have h1 : norm ((u' a b - u a b) * (u' b c * u' c a)) <= delta := by
      calc norm ((u' a b - u a b) * (u' b c * u' c a))
          <= norm (u' a b - u a b) * (norm (u' b c) * norm (u' c a)) :=
            le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_left (norm_mul_le _ _) (norm_nonneg _))
        _ <= delta * (1 * 1) := by have := hu' b c; have := hu' c a; have := hpert a b; gcongr
        _ = delta := by ring
    have h2 : norm (u a b * ((u' b c - u b c) * u' c a)) <= delta := by
      calc norm (u a b * ((u' b c - u b c) * u' c a))
          <= norm (u a b) * (norm (u' b c - u b c) * norm (u' c a)) :=
            le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_left (norm_mul_le _ _) (norm_nonneg _))
        _ <= 1 * (delta * 1) := by have := hu a b; have := hpert b c; have := hu' c a; gcongr
        _ = delta := by ring
    have h3 : norm ((u a b * u b c) * (u' c a - u c a)) <= delta := by
      calc norm ((u a b * u b c) * (u' c a - u c a))
          <= (norm (u a b) * norm (u b c)) * norm (u' c a - u c a) :=
            le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _))
        _ <= (1 * 1) * delta := by have := hu a b; have := hu b c; have := hpert c a; gcongr
        _ = delta := by ring
    have ht1 := norm_add_le
      ((u' a b - u a b) * (u' b c * u' c a) + u a b * ((u' b c - u b c) * u' c a))
      ((u a b * u b c) * (u' c a - u c a))
    have ht2 := norm_add_le
      ((u' a b - u a b) * (u' b c * u' c a))
      (u a b * ((u' b c - u b c) * u' c a))
    linarith
  have hquad : norm (quadDeltaAb u' i j k l - quadDeltaAb u i j k l) <= 8 * delta := by
    set tA0 := tripleOm u j l k; set tA1 := tripleOm u' j l k
    set tB0 := u i j; set tB1 := u' i j
    set tC0 := tripleOm u j k l; set tC1 := tripleOm u' j k l
    set tD0 := u j i; set tD1 := u' j i
    have hA0 : norm tA0 <= 1 := hmul3 _ _ _ (hu j l) (hu l k) (hu k j)
    have hB0 : norm tB0 <= 1 := hu i j
    have hB1 : norm tB1 <= 1 := hu' i j
    have hC0 : norm tC0 <= 1 := hmul3 _ _ _ (hu j k) (hu k l) (hu l j)
    have hC1 : norm tC1 <= 1 := hmul3 _ _ _ (hu' j k) (hu' k l) (hu' l j)
    have hD1 : norm tD1 <= 1 := hu' j i
    have hdA : norm (tA1 - tA0) <= 3 * delta := htriple j l k
    have hdB : norm (tB1 - tB0) <= delta := hpert i j
    have hdC : norm (tC1 - tC0) <= 3 * delta := htriple j k l
    have hdD : norm (tD1 - tD0) <= delta := hpert j i
    have htele4 : quadDeltaAb u' i j k l - quadDeltaAb u i j k l =
        (tA1 - tA0) * (tB1 * tC1 * tD1) +
        tA0 * ((tB1 - tB0) * (tC1 * tD1)) +
        (tA0 * tB0) * ((tC1 - tC0) * tD1) +
        (tA0 * tB0 * tC0) * (tD1 - tD0) := by
      unfold quadDeltaAb; dsimp only [tA0, tA1, tB0, tB1, tC0, tC1, tD0, tD1]; noncomm_ring
    rw [htele4]
    have ht1 : norm ((tA1 - tA0) * (tB1 * tC1 * tD1)) <= 3 * delta := by
      have hp := hmul3 tB1 tC1 tD1 hB1 hC1 hD1
      calc norm ((tA1 - tA0) * (tB1 * tC1 * tD1)) <= norm (tA1 - tA0) * norm (tB1 * tC1 * tD1) := norm_mul_le _ _
        _ <= (3 * delta) * 1 := by gcongr
        _ = 3 * delta := mul_one _
    have ht2 : norm (tA0 * ((tB1 - tB0) * (tC1 * tD1))) <= delta := by
      have hCD : norm (tC1 * tD1) <= 1 :=
        le_trans (norm_mul_le _ _) (by nlinarith [norm_nonneg tC1, norm_nonneg tD1])
      calc norm (tA0 * ((tB1 - tB0) * (tC1 * tD1)))
          <= norm tA0 * (norm (tB1 - tB0) * norm (tC1 * tD1)) :=
            le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_left (norm_mul_le _ _) (norm_nonneg _))
        _ <= 1 * (delta * 1) := by gcongr
        _ = delta := by ring
    have ht3 : norm ((tA0 * tB0) * ((tC1 - tC0) * tD1)) <= 3 * delta := by
      have hAB : norm (tA0 * tB0) <= 1 :=
        le_trans (norm_mul_le _ _) (by nlinarith [norm_nonneg tA0, norm_nonneg tB0])
      calc norm ((tA0 * tB0) * ((tC1 - tC0) * tD1))
          <= norm (tA0 * tB0) * (norm (tC1 - tC0) * norm tD1) :=
            le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_left (norm_mul_le _ _) (norm_nonneg _))
        _ <= 1 * ((3 * delta) * 1) := by gcongr
        _ = 3 * delta := by ring
    have ht4 : norm ((tA0 * tB0 * tC0) * (tD1 - tD0)) <= delta := by
      have hABC : norm (tA0 * tB0 * tC0) <= 1 := hmul3 tA0 tB0 tC0 hA0 hB0 hC0
      calc norm ((tA0 * tB0 * tC0) * (tD1 - tD0)) <= norm (tA0 * tB0 * tC0) * norm (tD1 - tD0) := norm_mul_le _ _
        _ <= 1 * delta := by gcongr
        _ = delta := one_mul _
    have hs1 := norm_add_le
      ((tA1 - tA0) * (tB1 * tC1 * tD1) + tA0 * ((tB1 - tB0) * (tC1 * tD1)) + (tA0 * tB0) * ((tC1 - tC0) * tD1))
      ((tA0 * tB0 * tC0) * (tD1 - tD0))
    have hs2 := norm_add_le
      ((tA1 - tA0) * (tB1 * tC1 * tD1) + tA0 * ((tB1 - tB0) * (tC1 * tD1)))
      ((tA0 * tB0) * ((tC1 - tC0) * tD1))
    have hs3 := norm_add_le
      ((tA1 - tA0) * (tB1 * tC1 * tD1))
      (tA0 * ((tB1 - tB0) * (tC1 * tD1)))
    linarith
  have hpersist : norm (quadDeltaAb u' i j k l - 1) <= norm (quadDeltaAb u i j k l - 1) + 8 * delta := by
    have hsplit : quadDeltaAb u' i j k l - 1 =
        (quadDeltaAb u i j k l - 1) + (quadDeltaAb u' i j k l - quadDeltaAb u i j k l) := by abel
    rw [hsplit]
    linarith [norm_add_le (quadDeltaAb u i j k l - 1) (quadDeltaAb u' i j k l - quadDeltaAb u i j k l)]
  exact And.intro (htriple i j k) (And.intro hquad hpersist)

/-- General non-flat 3-diamond right-to-left SOT telescoping polynomial `1 + M^2 + M^3`
(for flat reference cocycles `V01 V12 V20 = id`, tightened to `2 + M` in
`flat_transition_three_and_four_diamond_sot_bounds`). -/
def sharpThreeDiamondPoly (M : Real) : Real := 1 + M ^ 2 + M ^ 3

/-- General non-flat 4-diamond right-to-left SOT telescoping polynomial
`1 + M + 2 M^3 + M^4 + M^6 + M^7 + M^8` (for flat reference cocycles, tightened to `4 + 4 M` in
`flat_transition_three_and_four_diamond_sot_bounds`). -/
def sharpFourDiamondPoly (M : Real) : Real :=
  1 + M + 2 * M ^ 3 + M ^ 4 + M ^ 6 + M ^ 7 + M ^ 8

/-- **Affiliated Unbounded-Cocycle Duhamel SOT Interval Bound (Banach Bochner FTC)**:
Uniform derivative norm `norm (f' r) <= CY * sigV` on `uIcc 0 s` yields `norm (f s - f 0) <= |s| * CY * sigV`. -/
theorem affiliated_duhamel_sot_interval_bound
    {E : Type*} [NormedAddCommGroup E] [NormedSpace Real E] [CompleteSpace E]
    (f f' : Real -> E) (s CY sigV : Real)
    (hderiv : forall r, Membership.mem (Set.uIcc (0 : Real) s) r -> HasDerivAt f (f' r) r)
    (hcont : ContinuousOn f' (Set.uIcc (0 : Real) s))
    (hbound : forall r, Membership.mem (Set.uIcc (0 : Real) s) r -> norm (f' r) <= CY * sigV) :
    norm (f s - f 0) <= abs s * CY * sigV := by
  have hint : IntervalIntegrable f' MeasureTheory.volume (0 : Real) s := hcont.intervalIntegrable
  have hftc : intervalIntegral f' (0 : Real) s MeasureTheory.volume = f s - f 0 :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint
  have hnorm : norm (intervalIntegral f' (0 : Real) s MeasureTheory.volume) <= (CY * sigV) * abs (s - 0) :=
    intervalIntegral.norm_integral_le_of_norm_le_const (fun r hr => hbound r (Set.uIoc_subset_uIcc hr))
  rw [hftc, sub_zero] at hnorm
  calc norm (f s - f 0) <= (CY * sigV) * abs s := hnorm
    _ = abs s * CY * sigV := by ring

/-- **Linear-Isometry Right-to-Left 3-Diamond Telescoping Bound**:
Left-multiplied interacting isometries drop out of the SOT norms on a 3-diamond chain. -/
theorem isometry_three_diamond_sot_telescoping
    {K : Type*} {H : Type*} [Ring K] [NormedAddCommGroup H] [Module K H]
    (U01 U12 U20 V01 V12 V20 : LinearIsometryEquiv (RingHom.id K) H H) (x : H) :
    norm (U01.symm x - x) = norm (U01 x - x) /\
    norm (U01 (U12 (U20 x)) - V01 (V12 (V20 x))) <=
      norm (U20 x - V20 x) + norm (U12 (V20 x) - V12 (V20 x)) +
        norm (U01 (V12 (V20 x)) - V01 (V12 (V20 x))) := by
  have hadj : norm (U01.symm x - x) = norm (U01 x - x) := by
    calc norm (U01.symm x - x) = norm (U01 (U01.symm x - x)) := (U01.norm_map _).symm
      _ = norm (U01 (U01.symm x) - U01 x) := by rw [map_sub]
      _ = norm (x - U01 x) := by rw [U01.apply_symm_apply]
      _ = norm (U01 x - x) := norm_sub_rev x (U01 x)
  refine And.intro hadj ?_
  have htel : U01 (U12 (U20 x)) - V01 (V12 (V20 x)) =
      U01 (U12 (U20 x - V20 x)) + U01 (U12 (V20 x) - V12 (V20 x)) +
        (U01 (V12 (V20 x)) - V01 (V12 (V20 x))) := by
    simp only [map_sub]; abel
  rw [htel]
  have htri : norm (U01 (U12 (U20 x - V20 x)) + U01 (U12 (V20 x) - V12 (V20 x)) +
        (U01 (V12 (V20 x)) - V01 (V12 (V20 x)))) <=
      norm (U01 (U12 (U20 x - V20 x))) + norm (U01 (U12 (V20 x) - V12 (V20 x))) +
        norm (U01 (V12 (V20 x)) - V01 (V12 (V20 x))) :=
    le_trans (norm_add_le _ _) (add_le_add_left (norm_add_le _ _) _)
  simp only [U01.norm_map, U12.norm_map] at htri
  exact htri

/-- **General Non-Flat Right-to-Left 3-Diamond & 4-Diamond SOT Polynomial Bounds**:
Establishes strict improvement of the general non-flat telescoping polynomials
`P_3(M) = 1 + M^2 + M^3` and `P_4(M) = 1 + M + 2 M^3 + M^4 + M^6 + M^7 + M^8` over simple geometric
sums for `M > 1`, centralizer collapse `P_3(1) = 3, P_4(1) = 8`, exact gap factorization
`(M^2 - 1)(M^3 + 1)`, monotonicity on `[1, inf)`, and genuine right-to-left linear-isometry
telescoping for both the 3-edge chain `U01 U12 U20` and the 8-edge quadruple-overlap associator
`U01 U12 U23 U31 U01^{-1} U31^{-1} U23^{-1} U12^{-1}` with 8 distinct edge defects under `dW`.
(Note: these bounds are for general non-flat reference transitions; under flat reference transitions,
`flat_transition_three_and_four_diamond_sot_bounds` improves them to `2 + M` and `4 + 4 M`.) -/
theorem three_and_four_diamond_sot_telescoping_sharp_bounds
    {K : Type*} {H : Type*} [Ring K] [NormedAddCommGroup H] [Module K H]
    (M CY dW : Real) (hM : 1 <= M)
    (U01 U12 U20 U23 U31 V01 V12 V20 V23 V31 : LinearIsometryEquiv (RingHom.id K) H H)
    (x : H)
    (h3_0 : norm (U20 x - V20 x) <= CY * dW)
    (h3_1 : norm (U12 (V20 x) - V12 (V20 x)) <= M ^ 2 * CY * dW)
    (h3_2 : norm (U01 (V12 (V20 x)) - V01 (V12 (V20 x))) <= M ^ 3 * CY * dW)
    (h4_0 : norm (U12.symm x - V12.symm x) <= CY * dW)
    (h4_1 : norm (U23.symm (V12.symm x) - V23.symm (V12.symm x)) <= M * CY * dW)
    (h4_2 : norm (U31.symm (V23.symm (V12.symm x)) - V31.symm (V23.symm (V12.symm x))) <= M ^ 3 * CY * dW)
    (h4_3 : norm (U01.symm (V31.symm (V23.symm (V12.symm x))) -
      V01.symm (V31.symm (V23.symm (V12.symm x)))) <= M ^ 3 * CY * dW)
    (h4_4 : norm (U31 (V01.symm (V31.symm (V23.symm (V12.symm x)))) -
      V31 (V01.symm (V31.symm (V23.symm (V12.symm x))))) <= M ^ 4 * CY * dW)
    (h4_5 : norm (U23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x))))) -
      V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x)))))) <= M ^ 6 * CY * dW)
    (h4_6 : norm (U12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x)))))) -
      V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x))))))) <= M ^ 7 * CY * dW)
    (h4_7 : norm (U01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x))))))) -
      V01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x)))))))) <= M ^ 8 * CY * dW) :
    (sharpThreeDiamondPoly M <= M + M ^ 2 + M ^ 3 /\
      (1 < M -> sharpThreeDiamondPoly M < M + M ^ 2 + M ^ 3)) /\
    (M = 1 -> sharpThreeDiamondPoly M = 3 /\ sharpFourDiamondPoly M = 8) /\
    ((M + M ^ 2 + M ^ 3 + M ^ 4 + M ^ 5 + M ^ 6 + M ^ 7 + M ^ 8) - sharpFourDiamondPoly M =
      (M ^ 2 - 1) * (M ^ 3 + 1) /\
      (1 < M -> sharpFourDiamondPoly M < M + M ^ 2 + M ^ 3 + M ^ 4 + M ^ 5 + M ^ 6 + M ^ 7 + M ^ 8)) /\
    (forall Mhi : Real, M <= Mhi ->
      sharpThreeDiamondPoly M <= sharpThreeDiamondPoly Mhi /\
      sharpFourDiamondPoly M <= sharpFourDiamondPoly Mhi) /\
    (norm (U01 (U12 (U20 x)) - V01 (V12 (V20 x))) <= sharpThreeDiamondPoly M * CY * dW) /\
    (norm (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x))))))) -
      V01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x)))))))) <=
      sharpFourDiamondPoly M * CY * dW) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))))
  { unfold sharpThreeDiamondPoly
    exact And.intro (by linarith) (fun hlt => by linarith) }
  { intro h1; unfold sharpThreeDiamondPoly sharpFourDiamondPoly; rw [h1]; norm_num }
  { have hfac : (M + M ^ 2 + M ^ 3 + M ^ 4 + M ^ 5 + M ^ 6 + M ^ 7 + M ^ 8) - sharpFourDiamondPoly M =
        (M ^ 2 - 1) * (M ^ 3 + 1) := by unfold sharpFourDiamondPoly; ring
    refine And.intro hfac ?_
    intro hlt
    have hpos1 : 0 < M ^ 2 - 1 := by nlinarith
    have hpos2 : 0 < M ^ 3 + 1 := by positivity
    have hprod : 0 < (M ^ 2 - 1) * (M ^ 3 + 1) := mul_pos hpos1 hpos2
    linarith }
  { intro Mhi hle
    have hM0 : 0 <= M := by linarith
    have hp : forall k : Nat, M ^ k <= Mhi ^ k := by
      intro k
      induction k with
      | zero => simp
      | succ k ih =>
        rw [pow_succ, pow_succ]
        exact mul_le_mul ih hle hM0 (pow_nonneg (le_trans hM0 hle) k)
    unfold sharpThreeDiamondPoly sharpFourDiamondPoly
    constructor
    { linarith [hp 2, hp 3] }
    { linarith [hp 3, hp 4, hp 6, hp 7, hp 8] } }
  { have h3 := (isometry_three_diamond_sot_telescoping U01 U12 U20 V01 V12 V20 x).2
    unfold sharpThreeDiamondPoly
    linarith }
  { set y7 := V12.symm x
    set y6 := V23.symm y7
    set y5 := V31.symm y6
    set y4 := V01.symm y5
    set y3 := V31 y4
    set y2 := V23 y3
    set y1 := V12 y2
    have htel :
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x))))))) -
          V01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x))))))) =
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))) +
        U01 (U12 (U23 y3 - V23 y3)) +
        U01 (U12 y2 - V12 y2) +
        (U01 y1 - V01 y1) := by
      dsimp only [y1, y2, y3, y4, y5, y6, y7]
      simp only [map_sub]; abel
    rw [htel]
    have ht1 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))) +
        U01 (U12 (U23 y3 - V23 y3)) +
        U01 (U12 y2 - V12 y2))
      (U01 y1 - V01 y1)
    have ht2 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))) +
        U01 (U12 (U23 y3 - V23 y3)))
      (U01 (U12 y2 - V12 y2))
    have ht3 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))))
      (U01 (U12 (U23 y3 - V23 y3)))
    have ht4 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))))
      (U01 (U12 (U23 (U31 y4 - V31 y4))))
    have ht5 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))))
      (U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))))
    have ht6 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))))
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))))
    have ht7 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))))
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))))
    simp only [U01.norm_map, U12.norm_map, U23.norm_map, U31.norm_map,
      U01.symm.norm_map, U31.symm.norm_map, U23.symm.norm_map] at ht1 ht2 ht3 ht4 ht5 ht6 ht7
    unfold sharpFourDiamondPoly
    linarith }

/-- **ETH Frobenius Knill-Laflamme Error Bound from Diagonal & Off-Diagonal Matrix Elements**:
Bounds `frobSqC Delta <= d * dDiag^2 + d(d-1) * dOff^2`. -/
theorem eth_frobenius_kl_error_from_diag_offdiag
    (d : Nat) (Delta : Matrix (Fin d) (Fin d) Complex) (dDiag dOff : Real)
    (hdiag : forall i : Fin d, norm (Delta i i) <= dDiag)
    (hoff : forall i j : Fin d, Ne i j -> norm (Delta i j) <= dOff) :
    frobSqC Delta <= (d : Real) * dDiag ^ 2 + (d : Real) * ((d : Real) - 1) * dOff ^ 2 := by
  unfold frobSqC
  cases d with
  | zero => simp
  | succ m =>
    have hrow : forall i : Fin (m + 1),
        Finset.sum Finset.univ (fun j : Fin (m + 1) => (norm (Delta i j)) ^ 2) <=
          dDiag ^ 2 + (m : Real) * dOff ^ 2 := by
      intro i
      rw [<- Finset.add_sum_erase Finset.univ (fun j => (norm (Delta i j)) ^ 2) (Finset.mem_univ i)]
      have h1 : (norm (Delta i i)) ^ 2 <= dDiag ^ 2 := by
        have hnn := norm_nonneg (Delta i i); have hle := hdiag i; nlinarith
      have h2 : Finset.sum (Finset.univ.erase i) (fun j => (norm (Delta i j)) ^ 2) <=
          Finset.sum (Finset.univ.erase i) (fun _ => dOff ^ 2) := by
        refine Finset.sum_le_sum (fun j hj => ?_)
        have hnn := norm_nonneg (Delta i j)
        have hle := hoff i j (Finset.ne_of_mem_erase hj).symm
        nlinarith
      have hcard : (Finset.univ.erase i).card = m := by
        rw [Finset.card_erase_of_mem (Finset.mem_univ i), Finset.card_fin]; simp
      rw [Finset.sum_const, hcard, nsmul_eq_mul] at h2
      linarith
    have hsum := Finset.sum_le_sum (s := (Finset.univ : Finset (Fin (m + 1)))) (fun i _ => hrow i)
    rw [Finset.sum_const, Finset.card_fin, nsmul_eq_mul] at hsum
    push_cast at hsum
    push_cast
    linarith

/-- **Papadodimas-Raju Microscopic Gram Positive-Definiteness Equivalence**:
`B^H B` is strictly positive definite if and only if `ker B = {0}` (separating state). -/
theorem pr_micro_gram_posdef_iff_separating
    {m n : Nat} (B : Matrix (Fin m) (Fin n) Complex) :
    (forall v : Fin n -> Complex, Ne v 0 ->
      0 < Complex.re (dotProduct (star v) ((B.conjTranspose * B).mulVec v))) <->
    (forall v : Fin n -> Complex, B.mulVec v = 0 -> v = 0) := by
  have hgram : forall v : Fin n -> Complex,
      Complex.re (dotProduct (star v) ((B.conjTranspose * B).mulVec v)) =
        Finset.sum Finset.univ (fun i : Fin m => Complex.normSq (B.mulVec v i)) := by
    intro v
    have hdot : dotProduct (star v) ((B.conjTranspose * B).mulVec v) =
        dotProduct (star (B.mulVec v)) (B.mulVec v) := by
      calc dotProduct (star v) ((B.conjTranspose * B).mulVec v)
          = dotProduct (star v) (B.conjTranspose.mulVec (B.mulVec v)) := by rw [Matrix.mulVec_mulVec]
        _ = dotProduct (Matrix.vecMul (star v) B.conjTranspose) (B.mulVec v) :=
              Matrix.dotProduct_mulVec (star v) B.conjTranspose (B.mulVec v)
        _ = dotProduct (star (B.mulVec v)) (B.mulVec v) := by
              congr 1; ext i
              simp [Matrix.vecMul, dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, mul_comm]
    rw [hdot, dotProduct, Complex.re_sum]
    refine Finset.sum_congr rfl (fun i _ => by simp [Complex.normSq_apply])
  constructor
  { intro hpos v hv
    by_contra hne
    have hgt := hpos v hne
    rw [hgram v, hv] at hgt; simp at hgt }
  { intro hinj v hv
    rw [hgram v]
    have hBv : Ne (B.mulVec v) 0 := fun h0 => hv (hinj v h0)
    have hex : Exists fun i : Fin m => Ne (B.mulVec v i) 0 := by
      by_contra hall; push Not at hall; exact hBv (funext hall)
    cases hex with
    | intro i0 hi0 =>
      exact lt_of_lt_of_le (Complex.normSq_pos.mpr hi0)
        (Finset.single_le_sum (f := fun i => Complex.normSq (B.mulVec v i))
          (fun _ _ => Complex.normSq_nonneg _) (Finset.mem_univ i0)) }

/-! ## Part V: Tolman Holonomy, Non-Autonomous Groupoid Cocycles, Magnus Curvature & Kato Integral -/

private lemma tolman_num_nonneg_of_max (a b c : Real)
    (ha : 0 < a) (hc : 0 < c) (hca : a <= c) (hcb : b <= c) :
    0 <= b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c /\
    (b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c = 0 <-> a = b /\ b = c) := by
  have hid : b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c =
      c * (b - a) ^ 2 + a * (c - b) * (c - a) := by ring
  rw [hid]
  have h1 : 0 <= c * (b - a) ^ 2 := by positivity
  have h2 : 0 <= a * (c - b) * (c - a) :=
    mul_nonneg (mul_nonneg ha.le (sub_nonneg.mpr hcb)) (sub_nonneg.mpr hca)
  refine And.intro (add_nonneg h1 h2) ?_
  constructor
  { intro h0
    have hz1 : c * (b - a) ^ 2 = 0 := by linarith
    have hz2 : a * ((c - b) * (c - a)) = 0 := by linarith
    have hab : a = b := by
      have hsq : (b - a) ^ 2 = 0 := (mul_eq_zero.mp hz1).resolve_left hc.ne'
      linarith [sq_eq_zero_iff.mp hsq]
    have hcb0 : (c - b) * (c - a) = 0 := (mul_eq_zero.mp hz2).resolve_left ha.ne'
    cases mul_eq_zero.mp hcb0 with
    | inl h => exact And.intro hab (by linarith)
    | inr h => exact And.intro hab (by linarith) }
  { intro h; rw [h.1, h.2]; ring }

private lemma tolman_pointwise_nonneg_and_eq_iff (a b c : Real)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    0 <= b / a + c / b + a / c - 3 /\
    (b / a + c / b + a / c - 3 = 0 <-> a = b /\ b = c) := by
  have hprod : 0 < a * b * c := by positivity
  have hfrac : b / a + c / b + a / c - 3 =
      (b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c) / (a * b * c) := by
    field_simp [ha.ne', hb.ne', hc.ne']
  have hnum : 0 <= b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c /\
      (b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c = 0 <-> a = b /\ b = c) := by
    cases le_total a c with
    | inl hac =>
      cases le_total b c with
      | inl hbc => exact tolman_num_nonneg_of_max a b c ha hc hac hbc
      | inr hcb =>
        have h := tolman_num_nonneg_of_max c a b hc hb hcb (le_trans hac hcb)
        have hr : a ^ 2 * b + b ^ 2 * c + c ^ 2 * a - 3 * c * a * b =
            b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c := by ring
        rw [hr] at h
        exact And.intro h.1 (h.2.trans (Iff.intro (fun p => And.intro p.2 (by linarith [p.1, p.2]))
          (fun p => And.intro (by linarith [p.1, p.2]) p.1)))
    | inr hca =>
      cases le_total b a with
      | inl hba =>
        have h := tolman_num_nonneg_of_max b c a hb ha hba hca
        have hr : c ^ 2 * a + a ^ 2 * b + b ^ 2 * c - 3 * b * c * a =
            b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c := by ring
        rw [hr] at h
        exact And.intro h.1 (h.2.trans (Iff.intro (fun p => And.intro (by linarith [p.1, p.2]) p.1)
          (fun p => And.intro p.2 (by linarith [p.1, p.2]))))
      | inr hab =>
        have h := tolman_num_nonneg_of_max c a b hc hb (le_trans hca hab) hab
        have hr : a ^ 2 * b + b ^ 2 * c + c ^ 2 * a - 3 * c * a * b =
            b ^ 2 * c + c ^ 2 * a + a ^ 2 * b - 3 * a * b * c := by ring
        rw [hr] at h
        exact And.intro h.1 (h.2.trans (Iff.intro (fun p => And.intro p.2 (by linarith [p.1, p.2]))
          (fun p => And.intro (by linarith [p.1, p.2]) p.1)))
  rw [hfrac]
  exact And.intro (div_nonneg hnum.1 hprod.le) (by rw [div_eq_zero_iff]; simp [hprod.ne', hnum.2])

/-- Three-clock cyclic Tolman holonomy `b2/b1 + b3/b2 + b1/b3 - 3`. -/
noncomputable def tolmanCyclicHolonomy (b1 b2 b3 : Real) : Real :=
  b2 / b1 + b3 / b2 + b1 / b3 - 3

/-- **Three-Clock Tolman Holonomy Obstruction & Equilibrium Rigidity**:
`tolmanCyclicHolonomy b1 b2 b3 >= 0` with equality iff `b1 = b2 = b3`, and the arithmetic
holonomy equals `-(b1-b2)(b2-b3)(b3-b1) / ((b1+b2)(b2+b3)(b3+b1))`. -/
theorem tolman_three_clock_holonomy_nonneg_and_eq_iff (b1 b2 b3 : Real)
    (h1 : 0 < b1) (h2 : 0 < b2) (h3 : 0 < b3) :
    0 <= tolmanCyclicHolonomy b1 b2 b3 /\
    (tolmanCyclicHolonomy b1 b2 b3 = 0 <-> b1 = b2 /\ b2 = b3) /\
    ((b1 - b2) / (b1 + b2) + (b2 - b3) / (b2 + b3) + (b3 - b1) / (b3 + b1) =
      -((b1 - b2) * (b2 - b3) * (b3 - b1)) / ((b1 + b2) * (b2 + b3) * (b3 + b1))) := by
  have hpt := tolman_pointwise_nonneg_and_eq_iff b1 b2 b3 h1 h2 h3
  have h12 : 0 < b1 + b2 := by linarith
  have h23 : 0 < b2 + b3 := by linarith
  have h31 : 0 < b3 + b1 := by linarith
  refine And.intro hpt.1 (And.intro hpt.2 ?_)
  field_simp [h12.ne', h23.ne', h31.ne']; ring

/-- **Dynamic Tolman Cumulative Holonomy Positivity & Equilibrium Rigidity**:
For continuous positive curves on `[0, T]` (`T > 0`), the cumulative Tolman integral is
nonnegative and vanishes iff `b1 = b2 = b3` identically on `[0, T]`. -/
theorem dynamic_tolman_cumulative_holonomy_nonneg_and_eq_iff
    (T : Real) (hT : 0 < T) (b1 b2 b3 : Real -> Real)
    (hc1 : ContinuousOn b1 (Set.Icc 0 T))
    (hc2 : ContinuousOn b2 (Set.Icc 0 T))
    (hc3 : ContinuousOn b3 (Set.Icc 0 T))
    (hp1 : forall tau, Membership.mem (Set.Icc 0 T) tau -> 0 < b1 tau)
    (hp2 : forall tau, Membership.mem (Set.Icc 0 T) tau -> 0 < b2 tau)
    (hp3 : forall tau, Membership.mem (Set.Icc 0 T) tau -> 0 < b3 tau) :
    0 <= intervalIntegral (fun tau => tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau)) 0 T MeasureTheory.volume /\
    (intervalIntegral (fun tau => tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau)) 0 T MeasureTheory.volume = 0 <->
      forall tau, Membership.mem (Set.Icc 0 T) tau -> b1 tau = b2 tau /\ b2 tau = b3 tau) := by
  have hcont : ContinuousOn (fun tau => tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau)) (Set.Icc 0 T) := by
    unfold tolmanCyclicHolonomy
    refine (((hc2.div hc1 fun tau htau => (hp1 tau htau).ne').add
      (hc3.div hc2 fun tau htau => (hp2 tau htau).ne')).add
      (hc1.div hc3 fun tau htau => (hp3 tau htau).ne')).sub continuousOn_const
  have hnn : forall tau, Membership.mem (Set.Icc 0 T) tau ->
      0 <= tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau) := fun tau htau =>
    (tolman_pointwise_nonneg_and_eq_iff (b1 tau) (b2 tau) (b3 tau)
      (hp1 tau htau) (hp2 tau htau) (hp3 tau htau)).1
  have hint_nn : 0 <= intervalIntegral (fun tau => tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau)) 0 T MeasureTheory.volume :=
    intervalIntegral.integral_nonneg hT.le hnn
  refine And.intro hint_nn ?_
  constructor
  { intro hzero tau htau
    by_contra hne
    have hpt_ne : Ne (tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau)) 0 := fun h0 =>
      hne ((tolman_pointwise_nonneg_and_eq_iff (b1 tau) (b2 tau) (b3 tau)
        (hp1 tau htau) (hp2 tau htau) (hp3 tau htau)).2.mp h0)
    have hpt_pos : 0 < tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau) :=
      lt_of_le_of_ne (hnn tau htau) hpt_ne.symm
    have hpos := intervalIntegral.integral_pos hT hcont
      (fun t ht => hnn t (Set.Ioc_subset_Icc_self ht)) (Exists.intro tau (And.intro htau hpt_pos))
    linarith }
  { intro hall
    have hcongr : intervalIntegral (fun tau => tolmanCyclicHolonomy (b1 tau) (b2 tau) (b3 tau)) 0 T MeasureTheory.volume =
        intervalIntegral (fun _ => (0 : Real)) 0 T MeasureTheory.volume := by
      refine intervalIntegral.integral_congr (fun tau htau => ?_)
      rw [Set.uIcc_of_le hT.le] at htau
      exact (tolman_pointwise_nonneg_and_eq_iff (b1 tau) (b2 tau) (b3 tau)
        (hp1 tau htau) (hp2 tau htau) (hp3 tau htau)).2.mpr (hall tau htau)
    rw [hcongr, intervalIntegral.integral_zero] }

private lemma hasDerivAt_max_zero_sub_one_sq (t : Real) :
    HasDerivAt (fun x : Real => (max (0 : Real) (x - 1)) ^ 2) (2 * max (0 : Real) (t - 1)) t := by
  cases lt_trichotomy t 1 with
  | inl hlt =>
    have hev : Filter.EventuallyEq (nhds t) (fun x : Real => (max (0 : Real) (x - 1)) ^ 2) (fun _ => (0 : Real)) := by
      filter_upwards [gt_mem_nhds hlt] with x hx
      rw [max_eq_left (by linarith : x - 1 <= 0)]; norm_num
    rw [max_eq_left (by linarith : t - 1 <= 0), mul_zero]
    exact (hasDerivAt_const t (0 : Real)).congr_of_eventuallyEq hev
  | inr hge =>
    cases hge with
    | inl heq =>
      subst heq
      rw [sub_self, max_self, mul_zero]
      rw [hasDerivAt_iff_tendsto_slope_zero]
      refine squeeze_zero_norm (a := fun h : Real => abs h) ?_
        (by simpa using (continuous_abs.tendsto (0 : Real)).mono_left nhdsWithin_le_nhds)
      intro h
      simp only [add_sub_cancel_left, sub_self, max_self, zero_pow (by norm_num : Ne 2 0), sub_zero,
        smul_eq_mul, Real.norm_eq_abs, abs_mul, abs_inv]
      by_cases hh : h = 0
      { subst hh; simp }
      { by_cases hpos : 0 <= h
        { rw [max_eq_right hpos, abs_pow, abs_of_nonneg hpos]
          field_simp [hh]; exact le_rfl }
        { push Not at hpos
          rw [max_eq_left hpos.le, zero_pow (by norm_num : Ne 2 0), abs_zero, mul_zero]
          exact abs_nonneg h } }
    | inr hgt =>
      have hev : Filter.EventuallyEq (nhds t) (fun x : Real => (max (0 : Real) (x - 1)) ^ 2) (fun x => (x - 1) ^ 2) := by
        filter_upwards [lt_mem_nhds hgt] with x hx
        rw [max_eq_right (by linarith : (0 : Real) <= x - 1)]
      rw [max_eq_right (by linarith : (0 : Real) <= t - 1)]
      have hd : HasDerivAt (fun x : Real => (x - 1) ^ 2) (2 * (t - 1)) t := by
        have h := ((hasDerivAt_id' t).sub_const (1 : Real)).pow 2
        convert h using 1; ring
      exact hd.congr_of_eventuallyEq hev

/-- **Finite-Time Dynamic Holonomy Sign-Indefinite Control**:
Constructs explicit `C^1` strictly increasing clock maps whose cumulative Tolman holonomy is
strictly positive (`= 2`), while finite-time evaluated holonomy changes sign between `T = 1/4` and `T = 1`. -/
theorem finite_time_dynamic_holonomy_sign_indefinite_control :
    Exists fun s1 : Real -> Real => Exists fun s2 : Real -> Real => Exists fun s3 : Real -> Real =>
    Exists fun s1' : Real -> Real => Exists fun s2' : Real -> Real => Exists fun s3' : Real -> Real =>
    Exists fun t1 : Real -> Real => Exists fun t2 : Real -> Real => Exists fun t3 : Real -> Real =>
      (forall t : Real, HasDerivAt s1 (s1' t) t /\ HasDerivAt s2 (s2' t) t /\ HasDerivAt s3 (s3' t) t) /\
      (Continuous s1' /\ Continuous s2' /\ Continuous s3') /\
      (forall t : Real, 0 < s1' t /\ 0 < s2' t /\ 0 < s3' t) /\
      (forall t : Real, t1 (s1 t) = t /\ t2 (s2 t) = t /\ t3 (s3 t) = t) /\
      (forall s : Real, s1 (t1 s) = s /\ s2 (t2 s) = s /\ s3 (t3 s) = s) /\
      0 < intervalIntegral (fun x => tolmanCyclicHolonomy (1 / s1' x) (1 / s2' x) (1 / s3' x)) 0 1 MeasureTheory.volume /\
      0 < t2 (s1 (1 / 4)) + t3 (s2 (1 / 4)) + t1 (s3 (1 / 4)) - 3 * (1 / 4) /\
      t2 (s1 1) + t3 (s2 1) + t1 (s3 1) - 3 < -(1 / 2) := by
  let s1 : Real -> Real := fun t => t + 20 * (max (0 : Real) (t - 1)) ^ 2
  let s2 : Real -> Real := fun t => 2 * t
  let s3 : Real -> Real := fun t => 4 * t
  let s1' : Real -> Real := fun t => 1 + 40 * max (0 : Real) (t - 1)
  let s2' : Real -> Real := fun _ => 2
  let s3' : Real -> Real := fun _ => 4
  let t1 : Real -> Real := fun s => if s <= 1 then s else 1 + (Real.sqrt (1 + 80 * (s - 1)) - 1) / 40
  let t2 : Real -> Real := fun s => s / 2
  let t3 : Real -> Real := fun s => s / 4
  refine Exists.intro s1 (Exists.intro s2 (Exists.intro s3 (Exists.intro s1' (Exists.intro s2' (Exists.intro s3'
    (Exists.intro t1 (Exists.intro t2 (Exists.intro t3 ?_))))))))
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))))))
  { intro t
    refine And.intro ?_ (And.intro (by simpa [s2, s2'] using (hasDerivAt_id' t).const_mul (2 : Real))
      (by simpa [s3, s3'] using (hasDerivAt_id' t).const_mul (4 : Real)))
    have h := (hasDerivAt_id' t).add ((hasDerivAt_max_zero_sub_one_sq t).const_mul 20)
    convert h using 1; ring }
  { refine And.intro ?_ (And.intro continuous_const continuous_const)
    exact continuous_const.add (continuous_const.mul
      ((continuous_const : Continuous fun _ : Real => (0 : Real)).max (continuous_id.sub continuous_const))) }
  { intro t
    refine And.intro ?_ (And.intro (by norm_num [s2']) (by norm_num [s3']))
    dsimp only [s1']; linarith [le_max_left (0 : Real) (t - 1)] }
  { intro t
    refine And.intro ?_ (And.intro (by dsimp only [t2, s2]; ring) (by dsimp only [t3, s3]; ring))
    dsimp only [t1, s1]
    by_cases ht : t <= 1
    { have hmax : max (0 : Real) (t - 1) = 0 := max_eq_left (by linarith)
      rw [hmax]
      have hsle : t + 20 * (0 : Real) ^ 2 <= 1 := by linarith
      simp only [hsle, ite_true]; ring }
    { push Not at ht
      have hmax : max (0 : Real) (t - 1) = t - 1 := max_eq_right (by linarith)
      rw [hmax]
      have hsgt : Not (t + 20 * (t - 1) ^ 2 <= 1) := by nlinarith [sq_nonneg (t - 1)]
      simp only [hsgt, ite_false]
      have hrad : 1 + 80 * (t + 20 * (t - 1) ^ 2 - 1) = (40 * (t - 1) + 1) ^ 2 := by ring
      rw [hrad, Real.sqrt_sq (by linarith)]; ring } }
  { intro s
    refine And.intro ?_ (And.intro (by dsimp only [s2, t2]; ring) (by dsimp only [s3, t3]; ring))
    dsimp only [s1, t1]
    split_ifs with hs
    { rw [max_eq_left (by linarith : s - 1 <= 0)]; ring }
    { push Not at hs
      have hrad_gt : 1 < Real.sqrt (1 + 80 * (s - 1)) := by
        rw [Real.lt_sqrt (by norm_num : (0 : Real) <= 1)]; linarith
      rw [max_eq_right (by linarith : 0 <= 1 + (Real.sqrt (1 + 80 * (s - 1)) - 1) / 40 - 1)]
      have hsq : Real.sqrt (1 + 80 * (s - 1)) ^ 2 = 1 + 80 * (s - 1) := Real.sq_sqrt (by linarith)
      nlinarith [hsq] } }
  { have hcongr : intervalIntegral (fun x => tolmanCyclicHolonomy (1 / s1' x) (1 / s2' x) (1 / s3' x)) 0 1 MeasureTheory.volume =
        intervalIntegral (fun _ => (2 : Real)) 0 1 MeasureTheory.volume := by
      refine intervalIntegral.integral_congr (fun t ht => ?_)
      rw [Set.uIcc_of_le (by norm_num : (0 : Real) <= 1)] at ht
      unfold tolmanCyclicHolonomy; dsimp only [s1', s2', s3']
      rw [max_eq_left (by linarith [ht.2])]; norm_num
    rw [hcongr, intervalIntegral.integral_const, smul_eq_mul]; norm_num }
  { have hs1_q : s1 (1 / 4) = 1 / 4 := by
      dsimp only [s1]; rw [max_eq_left (by norm_num : (1 / 4 : Real) - 1 <= 0)]; norm_num
    have hs2_q : s2 (1 / 4) = 1 / 2 := by dsimp only [s2]; norm_num
    have hs3_q : s3 (1 / 4) = 1 := by dsimp only [s3]; norm_num
    rw [hs1_q, hs2_q, hs3_q]; dsimp only [t1, t2, t3]; norm_num }
  { have hs1_1 : s1 1 = 1 := by dsimp only [s1]; norm_num
    have hs2_1 : s2 1 = 2 := by dsimp only [s2]; norm_num
    have hs3_1 : s3 1 = 4 := by dsimp only [s3]; norm_num
    rw [hs1_1, hs2_1, hs3_1]; dsimp only [t1, t2, t3]
    simp only [show Not ((4 : Real) <= 1) by norm_num, ite_false]
    have h241 : (1 : Real) + 80 * (4 - 1) = 241 := by norm_num
    rw [h241]
    have hsqrt_lt : Real.sqrt 241 < 16 := by
      rw [Real.sqrt_lt' (by norm_num : (0 : Real) < 16)]; norm_num
    linarith }

/-- Non-autonomous two-parameter groupoid cocycle `Ua(s2, s1) * Ub(s2, s1)^H`. -/
noncomputable def evapGroupoidCocycle {d : Nat}
    (Ua Ub : Real -> Real -> Matrix (Fin d) (Fin d) Complex) (s2 s1 : Real) :
    Matrix (Fin d) (Fin d) Complex :=
  Ua s2 s1 * (Ub s2 s1).conjTranspose

/-- Non-autonomous evolution automorphism `U(s2, s1) * A * U(s2, s1)^H`. -/
noncomputable def evapAutomorphism {d : Nat}
    (U : Real -> Real -> Matrix (Fin d) (Fin d) Complex) (s2 s1 : Real)
    (A : Matrix (Fin d) (Fin d) Complex) : Matrix (Fin d) (Fin d) Complex :=
  U s2 s1 * A * (U s2 s1).conjTranspose

/-- **Non-Autonomous Groupoid Cocycle & Multi-Diamond Cech Closure**:
Proves unitarity, two-parameter groupoid 1-cocycle law, automorphism intertwining,
and exact 3-diamond and 4-diamond Cech closure. -/
theorem nonautonomous_groupoid_cocycle_and_cech_closure {d : Nat}
    (Ua Ub Uc Ud : Real -> Real -> Matrix (Fin d) (Fin d) Complex)
    (hUa_u : forall s2 s1, (Ua s2 s1).conjTranspose * Ua s2 s1 = 1 /\ Ua s2 s1 * (Ua s2 s1).conjTranspose = 1)
    (hUb_u : forall s2 s1, (Ub s2 s1).conjTranspose * Ub s2 s1 = 1 /\ Ub s2 s1 * (Ub s2 s1).conjTranspose = 1)
    (hUc_u : forall s2 s1, (Uc s2 s1).conjTranspose * Uc s2 s1 = 1 /\ Uc s2 s1 * (Uc s2 s1).conjTranspose = 1)
    (hUd_u : forall s2 s1, (Ud s2 s1).conjTranspose * Ud s2 s1 = 1 /\ Ud s2 s1 * (Ud s2 s1).conjTranspose = 1)
    (hUa_g : forall s3 s2 s1, Ua s3 s1 = Ua s3 s2 * Ua s2 s1)
    (hUb_g : forall s3 s2 s1, Ub s3 s1 = Ub s3 s2 * Ub s2 s1)
    (s3 s2 s1 : Real) (A : Matrix (Fin d) (Fin d) Complex) :
    ((evapGroupoidCocycle Ua Ub s2 s1).conjTranspose * evapGroupoidCocycle Ua Ub s2 s1 = 1 /\
      evapGroupoidCocycle Ua Ub s2 s1 * (evapGroupoidCocycle Ua Ub s2 s1).conjTranspose = 1) /\
    evapGroupoidCocycle Ua Ub s3 s1 =
      evapGroupoidCocycle Ua Ub s3 s2 * evapAutomorphism Ub s3 s2 (evapGroupoidCocycle Ua Ub s2 s1) /\
    evapGroupoidCocycle Ua Ub s2 s1 * evapAutomorphism Ub s2 s1 A * (evapGroupoidCocycle Ua Ub s2 s1).conjTranspose =
      evapAutomorphism Ua s2 s1 A /\
    evapGroupoidCocycle Ua Ub s2 s1 * evapGroupoidCocycle Ub Uc s2 s1 * evapGroupoidCocycle Uc Ua s2 s1 = 1 /\
    evapGroupoidCocycle Ua Ub s2 s1 * evapGroupoidCocycle Ub Uc s2 s1 *
      evapGroupoidCocycle Uc Ud s2 s1 * evapGroupoidCocycle Ud Ua s2 s1 = 1 := by
  refine And.intro (And.intro ?_ ?_) (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))
  { unfold evapGroupoidCocycle
    calc (Ua s2 s1 * (Ub s2 s1).conjTranspose).conjTranspose * (Ua s2 s1 * (Ub s2 s1).conjTranspose)
        = Ub s2 s1 * ((Ua s2 s1).conjTranspose * Ua s2 s1) * (Ub s2 s1).conjTranspose := by
            simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      _ = 1 := by rw [(hUa_u s2 s1).1, Matrix.mul_one, (hUb_u s2 s1).2] }
  { unfold evapGroupoidCocycle
    calc (Ua s2 s1 * (Ub s2 s1).conjTranspose) * (Ua s2 s1 * (Ub s2 s1).conjTranspose).conjTranspose
        = Ua s2 s1 * ((Ub s2 s1).conjTranspose * Ub s2 s1) * (Ua s2 s1).conjTranspose := by
            simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      _ = 1 := by rw [(hUb_u s2 s1).1, Matrix.mul_one, (hUa_u s2 s1).2] }
  { unfold evapGroupoidCocycle evapAutomorphism
    calc Ua s3 s1 * (Ub s3 s1).conjTranspose
        = (Ua s3 s2 * Ua s2 s1) * (Ub s3 s2 * Ub s2 s1).conjTranspose := by
            rw [hUa_g s3 s2 s1, hUb_g s3 s2 s1]
      _ = Ua s3 s2 * ((Ub s3 s2).conjTranspose * Ub s3 s2) * Ua s2 s1 *
            (Ub s2 s1).conjTranspose * (Ub s3 s2).conjTranspose := by
            rw [(hUb_u s3 s2).1]; simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      _ = (Ua s3 s2 * (Ub s3 s2).conjTranspose) *
            (Ub s3 s2 * (Ua s2 s1 * (Ub s2 s1).conjTranspose) * (Ub s3 s2).conjTranspose) := by
            simp [Matrix.mul_assoc] }
  { unfold evapGroupoidCocycle evapAutomorphism
    calc (Ua s2 s1 * (Ub s2 s1).conjTranspose) * (Ub s2 s1 * A * (Ub s2 s1).conjTranspose) *
          (Ua s2 s1 * (Ub s2 s1).conjTranspose).conjTranspose
        = Ua s2 s1 * ((Ub s2 s1).conjTranspose * Ub s2 s1) * A *
            ((Ub s2 s1).conjTranspose * Ub s2 s1) * (Ua s2 s1).conjTranspose := by
            simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      _ = Ua s2 s1 * A * (Ua s2 s1).conjTranspose := by rw [(hUb_u s2 s1).1]; simp }
  { unfold evapGroupoidCocycle
    calc (Ua s2 s1 * (Ub s2 s1).conjTranspose) * (Ub s2 s1 * (Uc s2 s1).conjTranspose) *
          (Uc s2 s1 * (Ua s2 s1).conjTranspose)
        = Ua s2 s1 * ((Ub s2 s1).conjTranspose * Ub s2 s1) *
            ((Uc s2 s1).conjTranspose * Uc s2 s1) * (Ua s2 s1).conjTranspose := by
            simp [Matrix.mul_assoc]
      _ = 1 := by rw [(hUb_u s2 s1).1, (hUc_u s2 s1).1, Matrix.mul_one, Matrix.mul_one, (hUa_u s2 s1).2] }
  { unfold evapGroupoidCocycle
    calc (Ua s2 s1 * (Ub s2 s1).conjTranspose) * (Ub s2 s1 * (Uc s2 s1).conjTranspose) *
          (Uc s2 s1 * (Ud s2 s1).conjTranspose) * (Ud s2 s1 * (Ua s2 s1).conjTranspose)
        = Ua s2 s1 * ((Ub s2 s1).conjTranspose * Ub s2 s1) *
            ((Uc s2 s1).conjTranspose * Uc s2 s1) *
            ((Ud s2 s1).conjTranspose * Ud s2 s1) * (Ua s2 s1).conjTranspose := by
            simp [Matrix.mul_assoc]
      _ = 1 := by
            rw [(hUb_u s2 s1).1, (hUc_u s2 s1).1, (hUd_u s2 s1).1,
              Matrix.mul_one, Matrix.mul_one, Matrix.mul_one, (hUa_u s2 s1).2] }

/-- **Adiabatic Mismatch Integration by Parts & Quadratic Bound**:
`int_0^s f(u) du - s f(s) = -int_0^s u f'(u) du` and `|int_0^s f(u) du - s f(s)| <= (1/2) s^2 M`. -/
theorem adiabatic_mismatch_ibp_and_quadratic_bound
    (s M : Real) (hs : 0 <= s) (f f' : Real -> Real)
    (hderiv : forall u, Membership.mem (Set.Icc 0 s) u -> HasDerivAt f (f' u) u)
    (hcont : ContinuousOn f' (Set.Icc 0 s))
    (hbound : forall u, Membership.mem (Set.Icc 0 s) u -> abs (f' u) <= M) :
    ((intervalIntegral f 0 s MeasureTheory.volume) - s * f s =
      -(intervalIntegral (fun u => u * f' u) 0 s MeasureTheory.volume)) /\
    abs (intervalIntegral (fun u => u * f' u) 0 s MeasureTheory.volume) <= (1 / 2) * s ^ 2 * M /\
    abs ((intervalIntegral f 0 s MeasureTheory.volume) - s * f s) <= (1 / 2) * s ^ 2 * M := by
  have hf_cont : ContinuousOn f (Set.Icc 0 s) := fun u hu =>
    (hderiv u hu).continuousAt.continuousWithinAt
  have huf'_cont : ContinuousOn (fun u => u * f' u) (Set.Icc 0 s) := continuousOn_id.mul hcont
  have hf_int : IntervalIntegrable f MeasureTheory.volume 0 s := hf_cont.intervalIntegrable_of_Icc hs
  have huf'_int : IntervalIntegrable (fun u => u * f' u) MeasureTheory.volume 0 s := huf'_cont.intervalIntegrable_of_Icc hs
  have hprod_deriv : forall u, Membership.mem (Set.uIcc (0 : Real) s) u ->
      HasDerivAt (fun x => x * f x) (f u + u * f' u) u := by
    intro u hu; rw [Set.uIcc_of_le hs] at hu
    convert (hasDerivAt_id' u).mul (hderiv u hu) using 1; ring
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hprod_deriv (hf_int.add huf'_int)
  rw [intervalIntegral.integral_add hf_int huf'_int, zero_mul, sub_zero] at hftc
  have hibp : (intervalIntegral f 0 s MeasureTheory.volume) - s * f s =
      -(intervalIntegral (fun u => u * f' u) 0 s MeasureTheory.volume) := by linarith
  have hnorm : abs (intervalIntegral (fun u => u * f' u) 0 s MeasureTheory.volume) <=
      intervalIntegral (fun u => abs (u * f' u)) 0 s MeasureTheory.volume := by
    simpa only [Real.norm_eq_abs] using
      intervalIntegral.norm_integral_le_integral_norm hs (f := fun u => u * f' u)
  have hmono : intervalIntegral (fun u => abs (u * f' u)) 0 s MeasureTheory.volume <=
      intervalIntegral (fun u => u * M) 0 s MeasureTheory.volume := by
    refine intervalIntegral.integral_mono_on hs huf'_int.abs
      ((continuousOn_id.mul continuousOn_const).intervalIntegrable_of_Icc hs) ?_
    intro u hu; rw [abs_mul, abs_of_nonneg hu.1]
    exact mul_le_mul_of_nonneg_left (hbound u hu) hu.1
  have hint_u : intervalIntegral (fun u => u * M) 0 s MeasureTheory.volume = (1 / 2) * s ^ 2 * M := by
    have hd : forall u, Membership.mem (Set.uIcc (0 : Real) s) u ->
        HasDerivAt (fun x => (1 / 2) * x ^ 2 * M) (u * M) u := fun u _ => by
      convert (((hasDerivAt_id' u).pow 2).const_mul (1 / 2 : Real)).mul_const M using 1; ring
    simpa using intervalIntegral.integral_eq_sub_of_hasDerivAt hd
      ((continuousOn_id.mul continuousOn_const).intervalIntegrable_of_Icc hs)
  have hquad : abs (intervalIntegral (fun u => u * f' u) 0 s MeasureTheory.volume) <= (1 / 2) * s ^ 2 * M := by
    linarith
  refine And.intro hibp (And.intro hquad ?_)
  rw [hibp, abs_neg]; exact hquad

/-- Second-order Magnus commutator double-integral coefficient. -/
noncomputable def magnusCommCoeff (beta gamma : Real -> Real) (s : Real) : Real :=
  intervalIntegral (fun u => intervalIntegral (fun v => beta v * gamma u - gamma v * beta u) 0 u MeasureTheory.volume)
    0 s MeasureTheory.volume

/-- **Generalized Equivalence Principle Magnus IBP Identity, Positivity & Tolman Proportionality**:
Establishes the exact double-IBP identity `magnusCommCoeff beta gamma s = int_0^s tau(u)(tau(s)-tau(u)) r'(u) du`,
strict positivity for strictly increasing `gamma/beta`, and identical vanishing when `gamma = c * beta`. -/
theorem magnus_generalized_equivalence_principle_ibp_and_pos
    (s : Real) (hs : 0 < s) (beta gamma r' : Real -> Real)
    (hb_cont : Continuous beta)
    (hb_pos : forall u, Membership.mem (Set.Icc 0 s) u -> 0 < beta u)
    (hr_deriv : forall u, Membership.mem (Set.Icc 0 s) u -> HasDerivAt (fun v => gamma v / beta v) (r' u) u)
    (hr'_cont : Continuous r') :
    let tau : Real -> Real := fun u => intervalIntegral beta 0 u MeasureTheory.volume
    magnusCommCoeff beta gamma s =
      intervalIntegral (fun u => tau u * (tau s - tau u) * r' u) 0 s MeasureTheory.volume /\
    (forall u, Membership.mem (Set.Ioo 0 s) u -> 0 < tau u * (tau s - tau u)) /\
    ((forall u, Membership.mem (Set.Ioo 0 s) u -> 0 < r' u) -> 0 < magnusCommCoeff beta gamma s) /\
    (forall c : Real, (forall u, gamma u = c * beta u) -> magnusCommCoeff beta gamma s = 0) := by
  intro tau
  have htau_deriv : forall u : Real, HasDerivAt tau (beta u) u := fun u =>
    intervalIntegral.integral_hasDerivAt_right (hb_cont.intervalIntegrable 0 u)
      hb_cont.stronglyMeasurable.stronglyMeasurableAtFilter hb_cont.continuousAt
  have htau_cont : Continuous tau := continuous_iff_continuousAt.mpr fun u => (htau_deriv u).continuousAt
  have htau0 : tau 0 = 0 := intervalIntegral.integral_same
  have hg_cont : ContinuousOn gamma (Set.Icc 0 s) := by
    have hr_cont : ContinuousOn (fun v => gamma v / beta v) (Set.Icc 0 s) := fun u hu =>
      (hr_deriv u hu).continuousAt.continuousWithinAt
    refine (hr_cont.mul hb_cont.continuousOn).congr (fun u hu => ?_)
    have hne := (hb_pos u hu).ne'
    exact (div_mul_cancel_of_imp (fun h => absurd h hne)).symm
  let G : Real -> Real := fun u => intervalIntegral (fun v => tau v * r' v) 0 u MeasureTheory.volume
  have htr'_cont : Continuous (fun v => tau v * r' v) := htau_cont.mul hr'_cont
  have hG_deriv : forall u : Real, HasDerivAt G (tau u * r' u) u := fun u =>
    intervalIntegral.integral_hasDerivAt_right (htr'_cont.intervalIntegrable 0 u)
      htr'_cont.stronglyMeasurable.stronglyMeasurableAtFilter htr'_cont.continuousAt
  have hG_cont : Continuous G := continuous_iff_continuousAt.mpr fun u => (hG_deriv u).continuousAt
  have hG0 : G 0 = 0 := intervalIntegral.integral_same
  have hinner : forall u, Membership.mem (Set.Icc 0 s) u ->
      intervalIntegral (fun v => beta v * gamma u - gamma v * beta u) 0 u MeasureTheory.volume =
        beta u * G u := by
    intro u hu
    have hsub : Set.Subset (Set.Icc 0 u) (Set.Icc 0 s) := Set.Icc_subset_Icc_right hu.2
    have hg_int : IntervalIntegrable gamma MeasureTheory.volume 0 u := (hg_cont.mono hsub).intervalIntegrable_of_Icc hu.1
    have hb_int : IntervalIntegrable beta MeasureTheory.volume 0 u := hb_cont.intervalIntegrable 0 u
    have hprod_d : forall v, Membership.mem (Set.uIcc (0 : Real) u) v ->
        HasDerivAt (fun x => tau x * (gamma x / beta x)) (gamma v + tau v * r' v) v := by
      intro v hv; rw [Set.uIcc_of_le hu.1] at hv
      have hv_s := hsub hv
      have hd := (htau_deriv v).mul (hr_deriv v hv_s)
      convert hd using 1
      have hne := (hb_pos v hv_s).ne'
      field_simp [hne]
    have hftc1 := intervalIntegral.integral_eq_sub_of_hasDerivAt hprod_d
      (hg_int.add (htr'_cont.intervalIntegrable 0 u))
    rw [intervalIntegral.integral_add hg_int (htr'_cont.intervalIntegrable 0 u), htau0, zero_mul, sub_zero] at hftc1
    have hGam : intervalIntegral gamma 0 u MeasureTheory.volume = tau u * (gamma u / beta u) - G u := by
      dsimp only [G]; linarith
    have hsplit : intervalIntegral (fun v => beta v * gamma u - gamma v * beta u) 0 u MeasureTheory.volume =
        intervalIntegral (fun v => beta v * gamma u) 0 u MeasureTheory.volume -
        intervalIntegral (fun v => gamma v * beta u) 0 u MeasureTheory.volume :=
      intervalIntegral.integral_sub (hb_int.mul_const (gamma u)) (hg_int.mul_const (beta u))
    rw [hsplit, intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const, hGam]
    have hcancel : tau u * (gamma u / beta u) * beta u = tau u * gamma u := by
      have hne := (hb_pos u hu).ne'; field_simp [hne]
    dsimp only [tau]; linarith [hcancel]
  have houter_congr : magnusCommCoeff beta gamma s =
      intervalIntegral (fun u => beta u * G u) 0 s MeasureTheory.volume := by
    unfold magnusCommCoeff
    refine intervalIntegral.integral_congr (fun u hu => ?_)
    rw [Set.uIcc_of_le hs.le] at hu
    exact hinner u hu
  have houter_ibp : intervalIntegral (fun u => beta u * G u) 0 s MeasureTheory.volume =
      intervalIntegral (fun u => tau u * (tau s - tau u) * r' u) 0 s MeasureTheory.volume := by
    have hd : forall u, Membership.mem (Set.uIcc (0 : Real) s) u ->
        HasDerivAt (fun x => (tau x - tau s) * G x)
          (beta u * G u + (tau u - tau s) * (tau u * r' u)) u := fun u _ => by
      have h := ((htau_deriv u).sub (hasDerivAt_const u (tau s))).mul (hG_deriv u)
      convert h using 1; simp only [Pi.sub_apply, sub_zero]
    have hint1 : IntervalIntegrable (fun u => beta u * G u) MeasureTheory.volume 0 s :=
      (hb_cont.mul hG_cont).intervalIntegrable 0 s
    have hint2 : IntervalIntegrable (fun u => (tau u - tau s) * (tau u * r' u)) MeasureTheory.volume 0 s :=
      ((htau_cont.sub continuous_const).mul htr'_cont).intervalIntegrable 0 s
    have hftc2 := intervalIntegral.integral_eq_sub_of_hasDerivAt hd (hint1.add hint2)
    rw [intervalIntegral.integral_add hint1 hint2, sub_self, zero_mul, hG0, mul_zero, sub_self] at hftc2
    have hneg_eq : intervalIntegral (fun u => tau u * (tau s - tau u) * r' u) 0 s MeasureTheory.volume =
        -(intervalIntegral (fun u => (tau u - tau s) * (tau u * r' u)) 0 s MeasureTheory.volume) := by
      rw [<- intervalIntegral.integral_neg]
      refine intervalIntegral.integral_congr (fun _ _ => by ring)
    linarith
  have hibp_eq := houter_congr.trans houter_ibp
  have hker_pos : forall u, Membership.mem (Set.Ioo 0 s) u -> 0 < tau u * (tau s - tau u) := by
    intro u hu
    have htu : 0 < tau u :=
      intervalIntegral.integral_pos hu.1 hb_cont.continuousOn
        (fun v hv => (hb_pos v (And.intro hv.1.le (le_trans hv.2 hu.2.le))).le)
        (Exists.intro u (And.intro (And.intro hu.1.le le_rfl) (hb_pos u (And.intro hu.1.le hu.2.le))))
    have hdiff_eq : tau s - tau u = intervalIntegral beta u s MeasureTheory.volume := by
      have hi1 : IntervalIntegrable beta MeasureTheory.volume 0 u := hb_cont.intervalIntegrable 0 u
      have hi2 : IntervalIntegrable beta MeasureTheory.volume u s := hb_cont.intervalIntegrable u s
      have hadd := intervalIntegral.integral_add_adjacent_intervals hi1 hi2
      dsimp only [tau]; linarith
    have hdiff_pos : 0 < tau s - tau u := by
      rw [hdiff_eq]
      exact intervalIntegral.integral_pos hu.2 hb_cont.continuousOn
        (fun v hv => (hb_pos v (And.intro (le_trans hu.1.le hv.1.le) hv.2)).le)
        (Exists.intro s (And.intro (And.intro hu.2.le le_rfl) (hb_pos s (And.intro hs.le le_rfl))))
    exact mul_pos htu hdiff_pos
  refine And.intro hibp_eq (And.intro hker_pos (And.intro ?_ ?_))
  { intro hr'_pos; rw [hibp_eq]
    have hcont_f : ContinuousOn (fun u => tau u * (tau s - tau u) * r' u) (Set.Icc 0 s) :=
      ((htau_cont.mul (continuous_const.sub htau_cont)).mul hr'_cont).continuousOn
    have hnn_f : forall u, Membership.mem (Set.Ioc 0 s) u -> 0 <= tau u * (tau s - tau u) * r' u := by
      intro u hu
      cases eq_or_lt_of_le hu.2 with
      | inl heq => rw [heq]; simp
      | inr hlt => exact (mul_pos (hker_pos u (And.intro hu.1 hlt)) (hr'_pos u (And.intro hu.1 hlt))).le
    have hmid : Membership.mem (Set.Ioo 0 s) (s / 2) := And.intro (by linarith) (by linarith)
    exact intervalIntegral.integral_pos hs hcont_f hnn_f
      (Exists.intro (s / 2) (And.intro (Set.Ioo_subset_Icc_self hmid)
        (mul_pos (hker_pos (s / 2) hmid) (hr'_pos (s / 2) hmid)))) }
  { intro c hprop; unfold magnusCommCoeff
    have hzero : forall u, intervalIntegral (fun v => beta v * gamma u - gamma v * beta u) 0 u MeasureTheory.volume = 0 := by
      intro u
      have hcongr : intervalIntegral (fun v => beta v * gamma u - gamma v * beta u) 0 u MeasureTheory.volume =
          intervalIntegral (fun _ => (0 : Real)) 0 u MeasureTheory.volume :=
        intervalIntegral.integral_congr (fun v _ => by rw [hprop u, hprop v]; ring)
      rw [hcongr, intervalIntegral.integral_zero]
    simp only [hzero, intervalIntegral.integral_zero] }

/-- **Two-Sided Proper-Time Duhamel SOT Bound (Zero Extra Amplification)**:
Two-sided unitary triangle inequality with zero extra amplification factor. -/
theorem nonautonomous_proper_time_duhamel_sot_bound
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    (wi wj wjAdj u0 : Module.End Complex E) (xi : E)
    (C s1 s2 : Real) (ti tj gi gj : Real -> Real)
    (hwi_iso : forall x : E, norm (wi x) = norm x)
    (hwj_iso : forall x : E, norm (wj x) = norm x)
    (hwj_inv : forall x : E, wj (wjAdj x) = x)
    (hu0_iso : forall x : E, norm (u0 x) = norm x)
    (hbi : norm (wi (u0 xi) - u0 xi) <= C * intervalIntegral gi (ti s1) (ti s2) MeasureTheory.volume)
    (hbj : norm (wj xi - xi) <= C * intervalIntegral gj (tj s1) (tj s2) MeasureTheory.volume) :
    norm (wi (u0 (wjAdj xi)) - u0 xi) <= norm (wi (u0 xi) - u0 xi) + norm (wj xi - xi) /\
    norm (wi (u0 (wjAdj xi)) - u0 xi) <=
      C * (intervalIntegral gi (ti s1) (ti s2) MeasureTheory.volume +
           intervalIntegral gj (tj s1) (tj s2) MeasureTheory.volume) := by
  have hdecomp : wi (u0 (wjAdj xi)) - u0 xi =
      (wi (u0 xi) - u0 xi) + wi (u0 (wjAdj xi - xi)) := by rw [map_sub, map_sub]; abel
  have hterm2 : norm (wi (u0 (wjAdj xi - xi))) = norm (wj xi - xi) := by
    rw [hwi_iso, hu0_iso, <- hwj_iso (wjAdj xi - xi), map_sub, hwj_inv, norm_sub_rev]
  have htri : norm (wi (u0 (wjAdj xi)) - u0 xi) <= norm (wi (u0 xi) - u0 xi) + norm (wj xi - xi) := by
    rw [hdecomp]
    calc norm ((wi (u0 xi) - u0 xi) + wi (u0 (wjAdj xi - xi)))
        <= norm (wi (u0 xi) - u0 xi) + norm (wi (u0 (wjAdj xi - xi))) := norm_add_le _ _
      _ = norm (wi (u0 xi) - u0 xi) + norm (wj xi - xi) := by rw [hterm2]
  exact And.intro htri (by linarith)

/-- **Kato 1970 Spectral Integral `(1/pi) int_0^inf sqrt(x)/(1+x)^2 dx = 1/2` & `l2` Rate**:
Exact antiderivative, definite integral, improper limit `1/2`, and strict `l2` sharpening. -/
theorem kato_spectral_integral_half_and_l2_nplus_gronwall :
    (forall x : Real, 0 < x ->
      HasDerivAt (fun t : Real => Real.arctan (Real.sqrt t) - Real.sqrt t / (1 + t))
        (Real.sqrt x / (1 + x) ^ 2) x) /\
    (forall R : Real, 0 <= R ->
      intervalIntegral (fun x => Real.sqrt x / (1 + x) ^ 2) 0 R MeasureTheory.volume =
        Real.arctan (Real.sqrt R) - Real.sqrt R / (1 + R)) /\
    Tendsto (fun R : Real => intervalIntegral (fun x => Real.sqrt x / (1 + x) ^ 2) 0 R MeasureTheory.volume)
      atTop (nhds (Real.pi / 2)) /\
    Tendsto (fun R : Real => (1 / Real.pi) *
        intervalIntegral (fun x => Real.sqrt x / (1 + x) ^ 2) 0 R MeasureTheory.volume)
      atTop (nhds (1 / 2)) /\
    (forall bL bR : Real, 0 <= bL -> 0 <= bR ->
      Real.sqrt (bL ^ 2 + bR ^ 2) <= Real.sqrt 2 * max bL bR /\
      (Ne bL bR -> Real.sqrt (bL ^ 2 + bR ^ 2) < Real.sqrt 2 * max bL bR)) := by
  have hderiv : forall x : Real, 0 < x ->
      HasDerivAt (fun t : Real => Real.arctan (Real.sqrt t) - Real.sqrt t / (1 + t))
        (Real.sqrt x / (1 + x) ^ 2) x := by
    intro x hx
    have hsq_pos : 0 < Real.sqrt x := Real.sqrt_pos.mpr hx
    have hsq_sq : Real.sqrt x ^ 2 = x := Real.sq_sqrt hx.le
    have h1x : Ne (1 + x) 0 := by linarith
    have hsqrt_d : HasDerivAt Real.sqrt (1 / (2 * Real.sqrt x)) x := hasDerivAt_sqrt_pos hx
    have harctan_d : HasDerivAt (fun t : Real => Real.arctan (Real.sqrt t))
        (1 / (1 + Real.sqrt x ^ 2) * (1 / (2 * Real.sqrt x))) x :=
      (Real.hasDerivAt_arctan (Real.sqrt x)).comp x hsqrt_d
    have h1x_d : HasDerivAt (fun t : Real => 1 + t) 1 x := (hasDerivAt_id' x).const_add (1 : Real)
    have hfrac_d : HasDerivAt (fun t : Real => Real.sqrt t / (1 + t))
        ((1 / (2 * Real.sqrt x) * (1 + x) - Real.sqrt x * 1) / (1 + x) ^ 2) x :=
      hsqrt_d.div h1x_d h1x
    convert harctan_d.sub hfrac_d using 1
    rw [hsq_sq]; field_simp [hsq_pos.ne', h1x]; nlinarith [hsq_sq]
  have hint_eq : forall R : Real, 0 <= R ->
      intervalIntegral (fun x => Real.sqrt x / (1 + x) ^ 2) 0 R MeasureTheory.volume =
        Real.arctan (Real.sqrt R) - Real.sqrt R / (1 + R) := by
    intro R hR
    have hcontF : ContinuousOn (fun t : Real => Real.arctan (Real.sqrt t) - Real.sqrt t / (1 + t)) (Set.Icc 0 R) :=
      (Real.continuous_arctan.comp Real.continuous_sqrt).continuousOn.sub
        (Real.continuous_sqrt.continuousOn.div (continuousOn_const.add continuousOn_id) (fun t ht => by linarith [ht.1]))
    have hcontf : ContinuousOn (fun t : Real => Real.sqrt t / (1 + t) ^ 2) (Set.Icc 0 R) :=
      Real.continuous_sqrt.continuousOn.div ((continuousOn_const.add continuousOn_id).pow 2)
        (fun t ht => pow_ne_zero 2 (by linarith [ht.1]))
    simpa using intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hR hcontF
      (fun x hx => hderiv x hx.1) (hcontf.intervalIntegrable_of_Icc hR)
  have hsqrt_atTop : Tendsto Real.sqrt atTop atTop := by
    rw [tendsto_atTop_atTop]; intro b
    refine Exists.intro (max 0 (b ^ 2)) (fun x hx => ?_)
    by_cases hb : b <= 0
    { exact le_trans hb (Real.sqrt_nonneg x) }
    { push Not at hb
      calc b = Real.sqrt (b ^ 2) := (Real.sqrt_sq hb.le).symm
        _ <= Real.sqrt x := Real.sqrt_le_sqrt (le_trans (le_max_right _ _) hx) }
  have htend_arctan : Tendsto (fun R : Real => Real.arctan (Real.sqrt R)) atTop (nhds (Real.pi / 2)) :=
    (Real.tendsto_arctan_atTop.mono_right nhdsWithin_le_nhds).comp hsqrt_atTop
  have htend_tail : Tendsto (fun R : Real => Real.sqrt R / (1 + R)) atTop (nhds 0) := by
    refine squeeze_zero_norm' (a := fun R : Real => Inv.inv (Real.sqrt R)) ?_ ?_
    { filter_upwards [eventually_gt_atTop (0 : Real)] with R hR
      rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      have hsq : Real.sqrt R * Real.sqrt R = R := Real.mul_self_sqrt hR.le
      have hsp : 0 < Real.sqrt R := Real.sqrt_pos.mpr hR
      refine div_le_of_le_mul_pos (by linarith : 0 < 1 + R) ?_
      rw [inv_mul_eq_div]
      refine le_div_of_mul_le_pos hsp ?_
      nlinarith [hsq] }
    { exact tendsto_inv_atTop_zero.comp hsqrt_atTop }
  have htend_pi2 : Tendsto (fun R : Real => intervalIntegral (fun x => Real.sqrt x / (1 + x) ^ 2) 0 R MeasureTheory.volume)
      atTop (nhds (Real.pi / 2)) := by
    have hsub : Tendsto (fun R : Real => Real.arctan (Real.sqrt R) - Real.sqrt R / (1 + R))
        atTop (nhds (Real.pi / 2 - 0)) := htend_arctan.sub htend_tail
    rw [sub_zero] at hsub
    refine hsub.congr' ?_
    filter_upwards [eventually_ge_atTop (0 : Real)] with R hR
    exact (hint_eq R hR).symm
  have htend_half : Tendsto (fun R : Real => (1 / Real.pi) *
      intervalIntegral (fun x => Real.sqrt x / (1 + x) ^ 2) 0 R MeasureTheory.volume)
      atTop (nhds (1 / 2)) := by
    have hmul := htend_pi2.const_mul (1 / Real.pi)
    have heq : (1 / Real.pi) * (Real.pi / 2) = (1 / 2 : Real) := by field_simp [Real.pi_pos.ne']
    rwa [heq] at hmul
  have hl2 : forall bL bR : Real, 0 <= bL -> 0 <= bR ->
      Real.sqrt (bL ^ 2 + bR ^ 2) <= Real.sqrt 2 * max bL bR /\
      (Ne bL bR -> Real.sqrt (bL ^ 2 + bR ^ 2) < Real.sqrt 2 * max bL bR) := by
    intro bL bR hL hR
    set m : Real := max bL bR
    have hm_nn : 0 <= m := le_trans hL (le_max_left _ _)
    have hL_le : bL <= m := le_max_left _ _
    have hR_le : bR <= m := le_max_right _ _
    have hrhs : Real.sqrt 2 * m = Real.sqrt (2 * m ^ 2) := by
      rw [Real.sqrt_mul (by norm_num : (0 : Real) <= 2), Real.sqrt_sq hm_nn]
    rw [hrhs]
    refine And.intro (Real.sqrt_le_sqrt (by nlinarith)) ?_
    intro hne
    have hstrict : bL ^ 2 + bR ^ 2 < 2 * m ^ 2 := by
      cases lt_or_gt_of_ne hne with
      | inl hlt => have hm_eq : m = bR := max_eq_right hlt.le; rw [hm_eq]; nlinarith
      | inr hgt => have hm_eq : m = bL := max_eq_left hgt.le; rw [hm_eq]; nlinarith
    exact Real.sqrt_lt_sqrt (by positivity) hstrict
  exact And.intro hderiv (And.intro hint_eq (And.intro htend_pi2 (And.intro htend_half hl2)))

/-! ## Part VI: All-Type-III Heterothermal Obstruction, Direct-Integral Thermal Bundle & BKM Length -/

/-- Inner automorphism `u * x * u^{-1}` induced by a unit `u : Units Alg`. -/
def innerAut {Alg : Type*} [Monoid Alg] (u : Units Alg) (x : Alg) : Alg :=
  (u : Alg) * x * ((Inv.inv u : Units Alg) : Alg)

/-- **Connes Cocycle Flow-Shift Theorem & Algebraic Outer-Flow Obstruction**:
Intertwining distinct-parameter additive flows `alpha (b1 * s)` and `alpha (b2 * s)` (`b1 != b2`)
on a monoid `Alg` forces every `alpha t` to be inner, ruling out any outer `alpha t0` on `Alg`
(Type III outer-modular-flow theory lives outside Lean). -/
theorem connes_cocycle_flow_shift_and_typeIII_obstruction
    {Alg : Type*} [Monoid Alg] (alpha : Real -> Alg -> Alg)
    (ha0 : forall x : Alg, alpha 0 x = x)
    (haadd : forall t1 t2 : Real, forall x : Alg, alpha t1 (alpha t2 x) = alpha (t1 + t2) x)
    (b1 b2 : Real) (_hb1 : Ne b1 0) (_hb2 : Ne b2 0) (hb12 : Ne b1 b2)
    (u : Real -> Units Alg)
    (hintertwine : forall s : Real, forall x : Alg, alpha (b2 * s) x = innerAut (u s) (alpha (b1 * s) x)) :
    (forall s : Real, forall y : Alg, alpha ((b2 - b1) * s) y = innerAut (u s) y) /\
    (forall t : Real, forall y : Alg, alpha t y = innerAut (u (t / (b2 - b1))) y) /\
    Not (Exists fun s0 : Real => forall w : Units Alg, Exists fun y : Alg => Ne (alpha (b1 * s0) y) (innerAut w y)) /\
    Not (Exists fun s0 : Real => forall w : Units Alg, Exists fun y : Alg => Ne (alpha (b2 * s0) y) (innerAut w y)) /\
    Not (Exists fun t0 : Real => forall w : Units Alg, Exists fun y : Alg => Ne (alpha t0 y) (innerAut w y)) := by
  have hshift : forall s : Real, forall y : Alg, alpha ((b2 - b1) * s) y = innerAut (u s) y := by
    intro s y
    have h1 := hintertwine s (alpha (-(b1 * s)) y)
    rw [haadd, haadd] at h1
    have hzero : b1 * s + -(b1 * s) = 0 := by ring
    have hdiff : b2 * s + -(b1 * s) = (b2 - b1) * s := by ring
    rw [hzero, ha0, hdiff] at h1; exact h1
  have hdiff_ne : Ne (b2 - b1) 0 := sub_ne_zero.mpr hb12.symm
  have hall : forall t : Real, forall y : Alg, alpha t y = innerAut (u (t / (b2 - b1))) y := by
    intro t y
    have h1 := hshift (t / (b2 - b1)) y
    have hmul : (b2 - b1) * (t / (b2 - b1)) = t := by field_simp [hdiff_ne]
    rw [hmul] at h1; exact h1
  have hno_t : Not (Exists fun t0 : Real => forall w : Units Alg, Exists fun y : Alg => Ne (alpha t0 y) (innerAut w y)) := by
    intro hex
    cases hex with
    | intro t0 houter =>
      cases houter (u (t0 / (b2 - b1))) with
      | intro y hy => exact hy (hall t0 y)
  exact And.intro hshift (And.intro hall (And.intro
    (fun h => by cases h with | intro s0 hs0 => exact hno_t (Exists.intro (b1 * s0) hs0))
    (And.intro
      (fun h => by cases h with | intro s0 hs0 => exact hno_t (Exists.intro (b2 * s0) hs0))
      hno_t)))

/-- Commuting Gibbs Bures negative log-fidelity `(psi b1 + psi b2)/2 - psi ((b1 + b2)/2)`. -/
noncomputable def buresNegLogFidelity (psi : Real -> Real) (b1 b2 : Real) : Real :=
  (psi b1 + psi b2) / 2 - psi ((b1 + b2) / 2)

/-- Commuting Gibbs Bures fidelity `exp(-buresNegLogFidelity psi b1 b2)`. -/
noncomputable def buresFidelity (psi : Real -> Real) (b1 b2 : Real) : Real :=
  Real.exp (-(buresNegLogFidelity psi b1 b2))

private lemma strong_convex_midpoint_lower_bound
    {a b M : Real} (hab : a <= b) (psi psi' psi'' : Real -> Real)
    (hd1 : forall x, Membership.mem (Set.Icc a b) x -> HasDerivAt psi (psi' x) x)
    (hd2 : forall x, Membership.mem (Set.Icc a b) x -> HasDerivAt psi' (psi'' x) x)
    (hconv : forall x, Membership.mem (Set.Icc a b) x -> M <= psi'' x) :
    (M / 8) * (b - a) ^ 2 <= (psi a + psi b) / 2 - psi ((a + b) / 2) := by
  cases eq_or_lt_of_le hab with
  | inl heq => subst heq; simp
  | inr hlt =>
    set g : Real -> Real := fun x => psi x - (M / 2) * x ^ 2
    set g' : Real -> Real := fun x => psi' x - M * x
    have hg1 : forall x, Membership.mem (Set.Icc a b) x -> HasDerivAt g (g' x) x := fun x hx => by
      have hquad : HasDerivAt (fun y : Real => (M / 2) * y ^ 2) (M * x) x := by
        convert (hasDerivAt_pow 2 x).const_mul (M / 2) using 1; ring
      exact (hd1 x hx).sub hquad
    have hg2 : forall x, Membership.mem (Set.Icc a b) x -> HasDerivAt g' (psi'' x - M) x := fun x hx => by
      have hlin : HasDerivAt (fun y : Real => M * y) M x := by simpa using (hasDerivAt_id x).const_mul M
      exact (hd2 x hx).sub hlin
    have hg'_mono : MonotoneOn g' (Set.Icc a b) := by
      refine monotoneOn_of_deriv_nonneg (convex_Icc a b) ?_ ?_ ?_
      { exact fun x hx => (hg2 x hx).continuousAt.continuousWithinAt }
      { exact fun x hx => (hg2 x (interior_subset hx)).differentiableAt.differentiableWithinAt }
      { intro x hx; have hx' := interior_subset hx; rw [(hg2 x hx').deriv]; linarith [hconv x hx'] }
    set m : Real := (a + b) / 2
    have ham : a < m := by dsimp only [m]; linarith
    have hmb : m < b := by dsimp only [m]; linarith
    have hgl : ContinuousOn g (Set.Icc a m) := fun x hx =>
      (hg1 x (And.intro hx.1 (le_trans hx.2 hmb.le))).continuousAt.continuousWithinAt
    have hgr : ContinuousOn g (Set.Icc m b) := fun x hx =>
      (hg1 x (And.intro (le_trans ham.le hx.1) hx.2)).continuousAt.continuousWithinAt
    have hmv1 := exists_hasDerivAt_eq_slope g g' ham hgl
      (fun x hx => hg1 x (And.intro hx.1.le (le_trans hx.2.le hmb.le)))
    have hmv2 := exists_hasDerivAt_eq_slope g g' hmb hgr
      (fun x hx => hg1 x (And.intro (le_trans ham.le hx.1.le) hx.2.le))
    cases hmv1 with
    | intro c1 hc1 =>
      cases hmv2 with
      | intro c2 hc2 =>
        have hc1_mem : Membership.mem (Set.Icc a b) c1 := And.intro hc1.1.1.le (le_trans hc1.1.2.le hmb.le)
        have hc2_mem : Membership.mem (Set.Icc a b) c2 := And.intro (le_trans ham.le hc2.1.1.le) hc2.1.2.le
        have hcle : g' c1 <= g' c2 := hg'_mono hc1_mem hc2_mem (le_trans hc1.1.2.le hc2.1.1.le)
        have hstep : 0 < (b - a) / 2 := by linarith
        have hma : m - a = (b - a) / 2 := by dsimp only [m]; ring
        have hbm : b - m = (b - a) / 2 := by dsimp only [m]; ring
        have hs1 := hc1.2; rw [hma] at hs1
        have hs2 := hc2.2; rw [hbm] at hs2
        have hdiff_le : (g m - g a) / ((b - a) / 2) <= (g b - g m) / ((b - a) / 2) := by linarith
        have hnum_le : g m - g a <= g b - g m := (div_le_div_iff_of_pos_right hstep).mp hdiff_le
        have hexp : (g a + g b) / 2 - g m =
            (psi a + psi b) / 2 - psi ((a + b) / 2) - (M / 8) * (b - a) ^ 2 := by dsimp only [g, m]; ring
        linarith

/-- **Bures Fidelity Quadratic Lower Bound, `O(1/N)` Window & Finite-Spectrum Identity**:
Strong convexity `psi'' >= cMin * N^2` forces `F <= exp(-(cMin/8) N^2 (b2-b1)^2)`, unique `O(1/N)`
overlap window, and exact finite-spectrum trace fidelity identity. -/
theorem bures_fidelity_quadratic_lower_bound_and_overlap_window
    (b1 b2 cMin N : Real) (hc : 0 < cMin) (hN : 0 < N)
    (psi psi' psi'' : Real -> Real)
    (hd1 : forall b, Membership.mem (Set.Icc (min b1 b2) (max b1 b2)) b -> HasDerivAt psi (psi' b) b)
    (hd2 : forall b, Membership.mem (Set.Icc (min b1 b2) (max b1 b2)) b -> HasDerivAt psi' (psi'' b) b)
    (hcurv : forall b, Membership.mem (Set.Icc (min b1 b2) (max b1 b2)) b -> cMin * N ^ 2 <= psi'' b) :
    (cMin / 8) * N ^ 2 * (b2 - b1) ^ 2 <= buresNegLogFidelity psi b1 b2 /\
    buresFidelity psi b1 b2 <= Real.exp (-((cMin / 8) * N ^ 2 * (b2 - b1) ^ 2)) /\
    (forall eps : Real, 0 < eps -> eps <= 1 -> eps <= buresFidelity psi b1 b2 ->
      abs (b2 - b1) <= Real.sqrt (8 * Real.log (1 / eps) / cMin) / N) /\
    (forall (m : Nat), 0 < m -> forall (E : Fin m -> Real),
      let Z : Real -> Real := fun b => Finset.sum Finset.univ (fun i : Fin m => Real.exp (-b * E i))
      Finset.sum Finset.univ (fun i : Fin m =>
          Real.sqrt ((Real.exp (-b1 * E i) / Z b1) * (Real.exp (-b2 * E i) / Z b2))) =
        buresFidelity (fun b => Real.log (Z b)) b1 b2) := by
  have hneglog : (cMin / 8) * N ^ 2 * (b2 - b1) ^ 2 <= buresNegLogFidelity psi b1 b2 := by
    have hmid := strong_convex_midpoint_lower_bound (min_le_max (a := b1) (b := b2))
      psi psi' psi'' hd1 hd2 hcurv
    have hsum_eq : min b1 b2 + max b1 b2 = b1 + b2 := min_add_max b1 b2
    have hpsi_sum : psi (min b1 b2) + psi (max b1 b2) = psi b1 + psi b2 := by
      cases le_total b1 b2 with
      | inl h => simp [min_eq_left h, max_eq_right h]
      | inr h => simp [min_eq_right h, max_eq_left h, add_comm]
    have hdiff_sq : (max b1 b2 - min b1 b2) ^ 2 = (b2 - b1) ^ 2 := by
      cases le_total b1 b2 with
      | inl h => simp [min_eq_left h, max_eq_right h]
      | inr h => simp [min_eq_right h, max_eq_left h]; ring
    unfold buresNegLogFidelity; rw [hpsi_sum, hsum_eq, hdiff_sq] at hmid; nlinarith
  have hfid : buresFidelity psi b1 b2 <= Real.exp (-((cMin / 8) * N ^ 2 * (b2 - b1) ^ 2)) :=
    Real.exp_le_exp.mpr (by linarith)
  have hwin : forall eps : Real, 0 < eps -> eps <= 1 -> eps <= buresFidelity psi b1 b2 ->
      abs (b2 - b1) <= Real.sqrt (8 * Real.log (1 / eps) / cMin) / N := by
    intro eps heps_pos heps_le hfid_ge
    have hlog_le : Real.log eps <= -((cMin / 8) * N ^ 2 * (b2 - b1) ^ 2) := by
      have h1 := Real.log_le_log heps_pos (le_trans hfid_ge hfid); rwa [Real.log_exp] at h1
    have hlog_inv : Real.log (1 / eps) = -Real.log eps := by rw [one_div, Real.log_inv]
    have hsq_bound : (b2 - b1) ^ 2 <= (8 * Real.log (1 / eps) / cMin) / N ^ 2 := by
      refine le_div_of_mul_le_pos (sq_pos_of_pos hN) ?_
      refine le_div_of_mul_le_pos hc ?_
      nlinarith
    have hlog_nn : 0 <= Real.log (1 / eps) := Real.log_nonneg ((one_le_div heps_pos).mpr heps_le)
    have hsqrt_le := Real.sqrt_le_sqrt hsq_bound
    rw [Real.sqrt_sq_eq_abs, Real.sqrt_div (by positivity), Real.sqrt_sq hN.le] at hsqrt_le
    exact hsqrt_le
  refine And.intro hneglog (And.intro hfid (And.intro hwin ?_))
  intro m hm E Z
  have hZpos : forall b : Real, 0 < Z b := fun b => by
    dsimp only [Z]
    exact Finset.sum_pos (fun _ _ => Real.exp_pos _) (Exists.intro (Fin.mk 0 hm) (Finset.mem_univ _))
  have hterm : forall i : Fin m,
      Real.sqrt ((Real.exp (-b1 * E i) / Z b1) * (Real.exp (-b2 * E i) / Z b2)) =
        Real.exp (-((b1 + b2) / 2) * E i) / Real.sqrt (Z b1 * Z b2) := by
    intro i
    have hmul : (Real.exp (-b1 * E i) / Z b1) * (Real.exp (-b2 * E i) / Z b2) =
        (Real.exp (-((b1 + b2) / 2) * E i)) ^ 2 / (Z b1 * Z b2) := by
      rw [div_mul_div_comm, <- Real.exp_add, sq, <- Real.exp_add]; congr 2; ring
    rw [hmul, Real.sqrt_div (sq_nonneg _), Real.sqrt_sq (Real.exp_pos _).le]
  simp_rw [hterm, <- Finset.sum_div]
  unfold buresFidelity buresNegLogFidelity
  have hprod_pos : 0 < Z b1 * Z b2 := mul_pos (hZpos b1) (hZpos b2)
  have hlog_id : -((Real.log (Z b1) + Real.log (Z b2)) / 2 - Real.log (Z ((b1 + b2) / 2))) =
      Real.log (Z ((b1 + b2) / 2) / Real.sqrt (Z b1 * Z b2)) := by
    rw [Real.log_div (hZpos _).ne' (Real.sqrt_pos.mpr hprod_pos).ne',
      Real.log_sqrt hprod_pos.le, Real.log_mul (hZpos b1).ne' (hZpos b2).ne']
    ring
  rw [hlog_id, Real.exp_log (div_pos (hZpos _) (Real.sqrt_pos.mpr hprod_pos))]

/-- **Heterothermal Single-Factor Exponential Orthogonality Control**:
For any fixed gap `b1 != b2`, Bures fidelity decays exponentially in `N^2` and vanishes as `N -> inf`. -/
theorem hetero_single_factor_exponential_orthogonality_control
    (b1 b2 cMin : Real) (hb : Ne b1 b2) (hc : 0 < cMin)
    (psi psi' psi'' : Nat -> Real -> Real)
    (hd1 : forall N : Nat, forall b, Membership.mem (Set.Icc (min b1 b2) (max b1 b2)) b -> HasDerivAt (psi N) (psi' N b) b)
    (hd2 : forall N : Nat, forall b, Membership.mem (Set.Icc (min b1 b2) (max b1 b2)) b -> HasDerivAt (psi' N) (psi'' N b) b)
    (hcurv : forall N : Nat, forall b, Membership.mem (Set.Icc (min b1 b2) (max b1 b2)) b -> cMin * (N : Real) ^ 2 <= psi'' N b) :
    (forall N : Nat, 0 < buresFidelity (psi N) b1 b2) /\
    (forall N : Nat, buresFidelity (psi N) b1 b2 <=
      Real.exp (-((cMin / 8) * (N : Real) ^ 2 * (b2 - b1) ^ 2))) /\
    Tendsto (fun N : Nat => buresFidelity (psi N) b1 b2) atTop (nhds 0) := by
  have hpos : forall N : Nat, 0 < buresFidelity (psi N) b1 b2 := fun _ => Real.exp_pos _
  have hbound : forall N : Nat, buresFidelity (psi N) b1 b2 <=
      Real.exp (-((cMin / 8) * (N : Real) ^ 2 * (b2 - b1) ^ 2)) := by
    intro N
    cases Nat.eq_zero_or_pos N with
    | inl h0 =>
      subst h0
      have hmid := strong_convex_midpoint_lower_bound (min_le_max (a := b1) (b := b2))
        (psi 0) (psi' 0) (psi'' 0) (hd1 0) (hd2 0) (hcurv 0)
      have hsum_eq : min b1 b2 + max b1 b2 = b1 + b2 := min_add_max b1 b2
      have hpsi_sum : psi 0 (min b1 b2) + psi 0 (max b1 b2) = psi 0 b1 + psi 0 b2 := by
        cases le_total b1 b2 with
        | inl h => simp [min_eq_left h, max_eq_right h]
        | inr h => simp [min_eq_right h, max_eq_left h, add_comm]
      unfold buresFidelity buresNegLogFidelity
      rw [hpsi_sum, hsum_eq] at hmid
      apply Real.exp_le_exp.mpr
      simp only [Nat.cast_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
        mul_zero] at hmid
      simp only [Nat.cast_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow,
        mul_zero, zero_mul, neg_zero]
      linarith
    | inr hNp =>
      exact (bures_fidelity_quadratic_lower_bound_and_overlap_window b1 b2 cMin (N : Real)
        hc (Nat.cast_pos.mpr hNp) (psi N) (psi' N) (psi'' N) (hd1 N) (hd2 N) (hcurv N)).2.1
  refine And.intro hpos (And.intro hbound ?_)
  set alp : Real := (cMin / 8) * (b2 - b1) ^ 2
  have halp : 0 < alp := mul_pos (by linarith) (sq_pos_of_ne_zero (sub_ne_zero.mpr hb.symm))
  have hexp_tend : Tendsto (fun N : Nat => Real.exp (-(alp * (N : Real) ^ 2))) atTop (nhds 0) :=
    Real.tendsto_exp_atBot.comp (tendsto_neg_atTop_atBot.comp
      (Tendsto.const_mul_atTop halp ((tendsto_pow_atTop (by norm_num : Ne (2 : Nat) 0)).comp tendsto_natCast_atTop_atTop)))
  refine squeeze_zero (fun N => (hpos N).le) ?_ hexp_tend
  intro N
  have hring : -((cMin / 8) * (N : Real) ^ 2 * (b2 - b1) ^ 2) = -(alp * (N : Real) ^ 2) := by
    dsimp only [alp]; ring
  rw [<- hring]; exact hbound N

/-- Witten Type II_inf clock dilation unitary `(U_dil(a) xi)(x) = sqrt(a) * xi(a * x)`. -/
noncomputable def wittenClockDil (a : Real) (xi : Real -> Complex) (x : Real) : Complex :=
  ((Real.sqrt a : Real) : Complex) * xi (a * x)

/-- Witten Type II_inf clock translation unitary `(V(b) xi)(x) = xi(x - b)`. -/
def wittenClockTrans (b : Real) (xi : Real -> Complex) (x : Real) : Complex :=
  xi (x - b)

/-- **Witten Type II_inf Clock Dilation-Translation Weyl Commutation & `L2` Isometry**:
Establishes exact Weyl commutation, dilation group homomorphism, and `L2` interval isometry. -/
theorem witten_typeIIinf_clock_dilation_translation_weyl_commutation
    (a a1 a2 b u v : Real) (ha : 0 < a) (ha1 : 0 < a1) (_ha2 : 0 < a2) (xi : Real -> Complex) :
    (forall x : Real, wittenClockDil a (wittenClockTrans b (wittenClockDil (Inv.inv a) xi)) x =
      wittenClockTrans (Inv.inv a * b) xi x) /\
    (forall x : Real, wittenClockDil a1 (wittenClockDil a2 xi) x = wittenClockDil (a1 * a2) xi x) /\
    (forall x : Real, wittenClockDil 1 xi x = xi x) /\
    (forall x : Real, (norm (wittenClockDil a xi x)) ^ 2 = a * (norm (xi (a * x))) ^ 2) /\
    (intervalIntegral (fun x => (norm (wittenClockDil a xi x)) ^ 2) u v MeasureTheory.volume =
      intervalIntegral (fun y => (norm (xi y)) ^ 2) (a * u) (a * v) MeasureTheory.volume) := by
  have hweyl : forall x : Real, wittenClockDil a (wittenClockTrans b (wittenClockDil (Inv.inv a) xi)) x =
      wittenClockTrans (Inv.inv a * b) xi x := by
    intro x; unfold wittenClockDil wittenClockTrans
    have hmul1 : a * Inv.inv a = 1 := by field_simp [ha.ne']
    have hsqrt_prod : Real.sqrt a * Real.sqrt (Inv.inv a) = 1 := by
      rw [<- Real.sqrt_mul ha.le, hmul1, Real.sqrt_one]
    have harg : Inv.inv a * (a * x - b) = x - Inv.inv a * b := by field_simp [ha.ne']
    rw [<- mul_assoc, <- Complex.ofReal_mul, hsqrt_prod, Complex.ofReal_one, one_mul, harg]
  have hhom : forall x : Real, wittenClockDil a1 (wittenClockDil a2 xi) x =
      wittenClockDil (a1 * a2) xi x := by
    intro x; unfold wittenClockDil
    have harg : a2 * (a1 * x) = a1 * a2 * x := by ring
    rw [<- mul_assoc, <- Complex.ofReal_mul, <- Real.sqrt_mul ha1.le, harg]
  have hid : forall x : Real, wittenClockDil 1 xi x = xi x := by
    intro x; unfold wittenClockDil; simp
  have hpt : forall x : Real, (norm (wittenClockDil a xi x)) ^ 2 = a * (norm (xi (a * x))) ^ 2 := by
    intro x; unfold wittenClockDil
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (Real.sqrt_nonneg a), mul_pow, Real.sq_sqrt ha.le]
  have hisom : intervalIntegral (fun x => (norm (wittenClockDil a xi x)) ^ 2) u v MeasureTheory.volume =
      intervalIntegral (fun y => (norm (xi y)) ^ 2) (a * u) (a * v) MeasureTheory.volume := by
    have hfun : (fun x : Real => (norm (wittenClockDil a xi x)) ^ 2) =
        fun x : Real => a * (norm (xi (a * x))) ^ 2 := funext hpt
    have hmul1 : a * Inv.inv a = 1 := by field_simp [ha.ne']
    rw [hfun, intervalIntegral.integral_const_mul,
      intervalIntegral.integral_comp_mul_left (fun y => (norm (xi y)) ^ 2) ha.ne']
    simp only [smul_eq_mul]
    rw [<- mul_assoc, hmul1, one_mul]
  exact And.intro hweyl (And.intro hhom (And.intro hid (And.intro hpt hisom)))

/-- **K-Step Thermodynamic Dissipation Cauchy-Schwarz Optimal Floor**:
Exact variance identity giving `L^2 / (2 K) <= (1/2) sum (dl_j)^2` with equality iff uniform. -/
theorem k_step_dissipation_cauchy_schwarz_optimal_floor
    (K : Nat) (hK : 0 < K) (dl : Fin K -> Real) (L : Real)
    (hsum : Finset.sum Finset.univ dl = L) :
    (1 / 2 : Real) * Finset.sum Finset.univ (fun j : Fin K => (dl j) ^ 2) - L ^ 2 / (2 * (K : Real)) =
      (1 / 2 : Real) * Finset.sum Finset.univ (fun j : Fin K => (dl j - L / (K : Real)) ^ 2) /\
    L ^ 2 / (2 * (K : Real)) <= (1 / 2 : Real) * Finset.sum Finset.univ (fun j : Fin K => (dl j) ^ 2) /\
    ((1 / 2 : Real) * Finset.sum Finset.univ (fun j : Fin K => (dl j) ^ 2) = L ^ 2 / (2 * (K : Real)) <->
      forall j : Fin K, dl j = L / (K : Real)) := by
  have hKr : Ne (K : Real) 0 := Nat.cast_ne_zero.mpr hK.ne'
  have hvar : Finset.sum Finset.univ (fun j : Fin K => (dl j - L / (K : Real)) ^ 2) =
      Finset.sum Finset.univ (fun j : Fin K => (dl j) ^ 2) - L ^ 2 / (K : Real) := by
    have hexp : forall j : Fin K,
        (dl j - L / (K : Real)) ^ 2 = (dl j) ^ 2 - 2 * (L / (K : Real)) * dl j + (L / (K : Real)) ^ 2 :=
      fun _ => by ring
    simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum,
      Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hsum]
    field_simp [hKr]; ring
  have hid : (1 / 2 : Real) * Finset.sum Finset.univ (fun j : Fin K => (dl j) ^ 2) - L ^ 2 / (2 * (K : Real)) =
      (1 / 2 : Real) * Finset.sum Finset.univ (fun j : Fin K => (dl j - L / (K : Real)) ^ 2) := by
    rw [hvar]; field_simp [hKr]
  have hsum_nn : 0 <= Finset.sum Finset.univ (fun j : Fin K => (dl j - L / (K : Real)) ^ 2) :=
    Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  refine And.intro hid (And.intro (by linarith) ?_)
  constructor
  { intro heq j
    have hzero : Finset.sum Finset.univ (fun i : Fin K => (dl i - L / (K : Real)) ^ 2) = 0 := by linarith
    have hterm := (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)).mp hzero j (Finset.mem_univ j)
    linarith [sq_eq_zero_iff.mp hterm] }
  { intro hunif
    have hzero : Finset.sum Finset.univ (fun i : Fin K => (dl i - L / (K : Real)) ^ 2) = 0 :=
      Finset.sum_eq_zero (fun i _ => by rw [hunif i, sub_self, zero_pow (by norm_num)])
    linarith }

/-- Per-`N` (`lambda = 1`) 10D IMSY BKM thermodynamic-length integrand `sqrt((14/5) a0) * beta^(-19/10)`. -/
noncomputable def imsy10DBKMIntegrand (a0 beta : Real) : Real :=
  Real.sqrt ((14 / 5 : Real) * a0) * beta ^ (-(19 / 10 : Real))

/-- **Exact Per-`N` (`lambda = 1`) 10D IMSY BKM Thermodynamic Length via FTC**:
Evaluates `int_{b1}^{b2} imsy10DBKMIntegrand a0 b db = (10/9) sqrt((14/5) a0) (b1^(-9/10) - b2^(-9/10)) > 0`
(representing `L_BKM / N` at `lambda = 1`; full length scales by `N * lambda^(-3/10)`). -/
theorem imsy10D_bkm_thermodynamic_length_exact_ftc
    (a0 b1 b2 : Real) (ha0 : 0 < a0) (hb1 : 0 < b1) (hb12 : b1 < b2) :
    (forall b : Real, 0 < b ->
      HasDerivAt (fun x : Real => -(10 / 9 : Real) * Real.sqrt ((14 / 5 : Real) * a0) * x ^ (-(9 / 10 : Real)))
        (imsy10DBKMIntegrand a0 b) b) /\
    (intervalIntegral (imsy10DBKMIntegrand a0) b1 b2 MeasureTheory.volume =
      (10 / 9 : Real) * Real.sqrt ((14 / 5 : Real) * a0) *
        (b1 ^ (-(9 / 10 : Real)) - b2 ^ (-(9 / 10 : Real)))) /\
    0 < intervalIntegral (imsy10DBKMIntegrand a0) b1 b2 MeasureTheory.volume := by
  have hd : forall b : Real, 0 < b ->
      HasDerivAt (fun x : Real => -(10 / 9 : Real) * Real.sqrt ((14 / 5 : Real) * a0) * x ^ (-(9 / 10 : Real)))
        (imsy10DBKMIntegrand a0 b) b := by
    intro b hb
    have hp := (Real.hasDerivAt_rpow_const (p := -(9 / 10 : Real)) (Or.inl hb.ne')).const_mul
      (-(10 / 9 : Real) * Real.sqrt ((14 / 5 : Real) * a0))
    convert hp using 1
    unfold imsy10DBKMIntegrand
    have hexp : -(9 / 10 : Real) - 1 = -(19 / 10 : Real) := by norm_num
    rw [hexp]; ring
  have hb_pos : forall b, Membership.mem (Set.uIcc b1 b2) b -> 0 < b := by
    intro b hb; rw [Set.uIcc_of_le hb12.le] at hb; exact lt_of_lt_of_le hb1 hb.1
  have hint : IntervalIntegrable (imsy10DBKMIntegrand a0) MeasureTheory.volume b1 b2 :=
    (continuousOn_const.mul (continuousOn_id.rpow_const (fun b hb => Or.inl (hb_pos b hb).ne'))).intervalIntegrable
  have hftc : intervalIntegral (imsy10DBKMIntegrand a0) b1 b2 MeasureTheory.volume =
      (10 / 9 : Real) * Real.sqrt ((14 / 5 : Real) * a0) *
        (b1 ^ (-(9 / 10 : Real)) - b2 ^ (-(9 / 10 : Real))) := by
    have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun b hb => hd b (hb_pos b hb)) hint
    rw [h]; ring
  refine And.intro hd (And.intro hftc ?_)
  rw [hftc]
  have hcoeff : 0 < (10 / 9 : Real) * Real.sqrt ((14 / 5 : Real) * a0) :=
    mul_pos (by norm_num) (Real.sqrt_pos.mpr (by positivity))
  have hpow_lt : b2 ^ (-(9 / 10 : Real)) < b1 ^ (-(9 / 10 : Real)) := by
    rw [Real.rpow_neg (lt_trans hb1 hb12).le, Real.rpow_neg hb1.le]
    exact inv_lt_inv_of_pos_lt (Real.rpow_pos_of_pos hb1 _) (Real.rpow_lt_rpow hb1.le hb12 (by norm_num))
  exact mul_pos hcoeff (sub_pos.mpr hpow_lt)

/-- **Single-Jump vs Optimal `ceil(N)`-Step BKM Thermodynamic Bridge Control**:
A single-jump transition incurs a nonvanishing `Theta(N^2)` BKM dissipation ratio relative to `S_BH`,
whereas an optimal `ceil(N)`-step BKM bridge suppresses the ratio by `O(1/N)`. -/
theorem single_jump_vs_optimal_k_step_bkm_bridge
    (l0 s0 : Real) (hl : 0 < l0) (hs : 0 < s0) :
    (forall N : Real, 0 < N ->
      ((1 / 2 : Real) * (l0 * N) ^ 2) / (s0 * N ^ 2) = l0 ^ 2 / (2 * s0) /\
      0 < l0 ^ 2 / (2 * s0)) /\
    (forall N : Real, 1 <= N ->
      ((l0 * N) ^ 2 / (2 * (Nat.ceil N : Real))) / (s0 * N ^ 2) <= (l0 ^ 2 / (2 * s0)) / N) := by
  refine And.intro ?_ ?_
  { intro N hN; exact And.intro (by field_simp [hN.ne', hs.ne']) (by positivity) }
  { intro N hN
    have hNp : 0 < N := by linarith
    have hceil_ge : N <= (Nat.ceil N : Real) := Nat.le_ceil N
    have hceil_pos : 0 < (Nat.ceil N : Real) := lt_of_lt_of_le hNp hceil_ge
    have hlhs : ((l0 * N) ^ 2 / (2 * (Nat.ceil N : Real))) / (s0 * N ^ 2) =
        (l0 ^ 2 / (2 * s0)) / (Nat.ceil N : Real) := by
      field_simp [hNp.ne', hs.ne', hceil_pos.ne']
    rw [hlhs]
    exact div_le_div_of_nonneg_left (by positivity) hNp hceil_ge }

/-- **Kato Davis-Kahan Gap Radius & Breakdown Dichotomy**:
Spectral gap `Delta > 0` gives strict Kato-Davis-Kahan radius `vNorm < Delta / 2` and contraction
`< 1` below `Delta / 4`. -/
theorem kato_davis_kahan_gap_radius_and_breakdown
    (Delta vNorm : Real) (hD : 0 < Delta) (hv : 0 <= vNorm) :
    (vNorm < Delta / 2 <-> 0 < Delta - 2 * vNorm) /\
    (vNorm < Delta / 2 -> 0 < 2 * vNorm / (Delta - 2 * vNorm) \/ vNorm = 0) /\
    (vNorm < Delta / 4 -> 2 * vNorm / (Delta - 2 * vNorm) < 1) := by
  refine And.intro (by constructor <;> intro h <;> linarith) (And.intro ?_ ?_)
  { intro hlt
    cases eq_or_lt_of_le hv with
    | inl h0 => exact Or.inr h0.symm
    | inr hpos => exact Or.inl (div_pos (by linarith) (by linarith)) }
  { intro hq; rw [div_lt_one (by linarith)]; linarith }

/-- **Heavy-Tail `sqrt(s)` Blowup Control Refuting Linear `O(|s|)` Duhamel Bound**:
Given the closed-form heavy-tail SOT norm `sqrt((6 / pi^2) (pi s - s^2 / 2))`:
1. Proves the uniform `(0, pi]` lower bound `sqrt(3 / pi) * sqrt(s) <= norm(s)`;
2. Constructs `sSmall in (0, pi]` beating every linear bound `C * s`;
3. Proves the sharp `s -> 0^+` asymptotic ratio limit `norm(s) / sqrt(s) -> sqrt(6 / pi)`
   strictly exceeding the uniform `(0, pi]` lower-bound coefficient `sqrt(3 / pi)`. -/
theorem heavytail_fourier_sqrt_blowup_control (s C : Real) (hs0 : 0 < s) (hspi : s <= Real.pi)
    (hC : 0 < C) :
    Real.sqrt (3 / Real.pi) * Real.sqrt s <=
      Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi * s - s ^ 2 / 2)) /\
    (Exists fun sSmall : Real => 0 < sSmall /\ sSmall <= Real.pi /\
      C * sSmall < Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi * sSmall - sSmall ^ 2 / 2))) /\
    Tendsto (fun t : Real => Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi * t - t ^ 2 / 2)) / Real.sqrt t)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds (Real.sqrt (6 / Real.pi))) /\
    Real.sqrt (3 / Real.pi) < Real.sqrt (6 / Real.pi) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hlb_fn : forall t : Real, 0 < t -> t <= Real.pi ->
      Real.sqrt (3 / Real.pi) * Real.sqrt t <= Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi * t - t ^ 2 / 2)) := by
    intro t ht0 htpi
    rw [<- Real.sqrt_mul (by positivity : (0 : Real) <= 3 / Real.pi)]
    apply Real.sqrt_le_sqrt
    have h1 : Real.pi * t / 2 <= Real.pi * t - t ^ 2 / 2 := by nlinarith
    have h2 : (3 / Real.pi) * t = (6 / Real.pi ^ 2) * (Real.pi * t / 2) := by field_simp [hpi.ne']; ring
    rw [h2]; exact mul_le_mul_of_nonneg_left h1 (by positivity)
  have hex : Exists fun sSmall : Real => 0 < sSmall /\ sSmall <= Real.pi /\
      C * sSmall < Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi * sSmall - sSmall ^ 2 / 2)) := by
    set sSmall : Real := min Real.pi (1 / (Real.pi * C ^ 2 + 1))
    have hs_pos : 0 < sSmall := lt_min hpi (by positivity)
    have hs_le : sSmall <= Real.pi := min_le_left _ _
    have hs_le2 : sSmall <= 1 / (Real.pi * C ^ 2 + 1) := min_le_right _ _
    refine Exists.intro sSmall (And.intro hs_pos (And.intro hs_le ?_))
    have hstrict : C * sSmall < Real.sqrt (3 / Real.pi) * Real.sqrt sSmall := by
      have hden_pos : 0 < Real.pi * C ^ 2 + 1 := by positivity
      have hlt1 : sSmall * (Real.pi * C ^ 2) < 1 := by
        have hm := mul_le_mul_of_nonneg_right hs_le2 hden_pos.le
        rw [one_div_mul_cancel hden_pos.ne'] at hm
        nlinarith
      have hsq_lt : (C * sSmall) ^ 2 < (Real.sqrt (3 / Real.pi) * Real.sqrt sSmall) ^ 2 := by
        rw [mul_pow, mul_pow, Real.sq_sqrt (by positivity : (0 : Real) <= 3 / Real.pi), Real.sq_sqrt hs_pos.le]
        rw [div_mul_eq_mul_div]
        refine lt_div_of_mul_lt_pos hpi ?_
        nlinarith
      have hl_nn : 0 <= C * sSmall := by positivity
      have hr_nn : 0 <= Real.sqrt (3 / Real.pi) * Real.sqrt sSmall := by positivity
      nlinarith
    exact lt_of_lt_of_le hstrict (hlb_fn sSmall hs_pos hs_le)
  have hlim : Tendsto (fun t : Real => Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi * t - t ^ 2 / 2)) / Real.sqrt t)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds (Real.sqrt (6 / Real.pi))) := by
    have hcont : Continuous (fun t : Real => Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi - t / 2))) := by
      fun_prop
    have hlim0 : Tendsto (fun t : Real => Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi - t / 2)))
        (nhdsWithin 0 (Set.Ioi 0)) (nhds (Real.sqrt (6 / Real.pi))) := by
      have hval : Real.sqrt ((6 / Real.pi ^ 2) * (Real.pi - (0 : Real) / 2)) = Real.sqrt (6 / Real.pi) := by
        congr 1; field_simp [hpi.ne']; ring
      rw [<- hval]
      exact (hcont.tendsto 0).mono_left nhdsWithin_le_nhds
    refine hlim0.congr' ?_
    filter_upwards [Ioo_mem_nhdsGT (by positivity : (0 : Real) < 2 * Real.pi)] with t ht
    have ht_pos : 0 < t := ht.1
    have hfac_nn : 0 <= (6 / Real.pi ^ 2) * (Real.pi - t / 2) := by
      have hsub : 0 < Real.pi - t / 2 := by linarith [ht.2]
      positivity
    have halg : (6 / Real.pi ^ 2) * (Real.pi * t - t ^ 2 / 2) = ((6 / Real.pi ^ 2) * (Real.pi - t / 2)) * t := by ring
    have hsq_ne : Ne (Real.sqrt t) 0 := (Real.sqrt_pos.mpr ht_pos).ne'
    rw [halg, Real.sqrt_mul hfac_nn, mul_div_assoc, div_self hsq_ne, mul_one]
  have hlt_coeff : Real.sqrt (3 / Real.pi) < Real.sqrt (6 / Real.pi) :=
    Real.sqrt_lt_sqrt (by positivity) (div_lt_div_of_pos_right (by norm_num) hpi)
  exact And.intro (hlb_fn s hs0 hspi) (And.intro hex (And.intro hlim hlt_coeff))

/-- **Non-Constant Lapse Ratio Cannot Be Cancelled by Static Rescaling**:
On `[0, 1]` with `b1(t) = c1 (1 + t)`, `b2 = c2`, `b3 = c3`, the cumulative Tolman holonomy is strictly positive. -/
theorem static_ratio_evap_holonomy_nonzero_control (c1 c2 c3 : Real)
    (hc1 : 0 < c1) (hc2 : 0 < c2) (hc3 : 0 < c3) :
    0 < intervalIntegral (fun tau => tolmanCyclicHolonomy (c1 * (1 + tau)) c2 c3) 0 1 MeasureTheory.volume := by
  have hc1_cont : ContinuousOn (fun tau : Real => c1 * (1 + tau)) (Set.Icc 0 1) :=
    continuousOn_const.mul (continuousOn_const.add continuousOn_id)
  have hp1 : forall tau, Membership.mem (Set.Icc (0 : Real) 1) tau -> 0 < c1 * (1 + tau) :=
    fun tau ht => mul_pos hc1 (by linarith [ht.1])
  have hd := dynamic_tolman_cumulative_holonomy_nonneg_and_eq_iff 1 zero_lt_one
    (fun tau => c1 * (1 + tau)) (fun _ => c2) (fun _ => c3)
    hc1_cont continuousOn_const continuousOn_const hp1 (fun _ _ => hc2) (fun _ _ => hc3)
  refine lt_of_le_of_ne hd.1 ?_
  intro hzero
  have hall := hd.2.mp hzero.symm
  have h0 := (hall 0 (And.intro le_rfl zero_le_one)).1
  have h1 := (hall 1 (And.intro zero_le_one le_rfl)).1
  linarith

/-- **Haag Bulk `N^4` Singularity vs Local Linear Probe `O(1)` Overlap Dichotomy**:
Extensive bulk operators suffer `O(N^4)` variance divergence and `exp(-a N^2) -> 0` orthogonality,
whereas unit-norm linear probes preserve `O(1)` variance and strictly positive overlap uniformly in `N`. -/
theorem haag_bulk_n4_vs_local_linear_probe_o1_dichotomy
    (cBulk cVar aBulk sigLoc dLoc : Real)
    (hcb : 0 < cBulk) (hab : 0 < aBulk) (hsig : 0 < sigLoc) :
    Tendsto (fun N : Nat => cBulk * (N : Real) ^ 4) atTop atTop /\
    Tendsto (fun N : Nat => (cBulk * (N : Real) ^ 4) / sigLoc ^ 2) atTop atTop /\
    Tendsto (fun N : Nat =>
      ((cBulk * ((N : Real) ^ 2 - 1)) ^ 2 + cVar * ((N : Real) ^ 2 - 1)) / (N : Real) ^ 4)
      atTop (nhds (cBulk ^ 2)) /\
    Tendsto (fun N : Nat => Real.exp (-aBulk * (N : Real) ^ 2)) atTop (nhds 0) /\
    (0 < Real.exp (-(1 / 2 : Real) * dLoc ^ 2)) /\
    (forall (n : Nat) (c x : Fin n -> Real), Finset.sum Finset.univ (fun i => c i ^ 2) = 1 ->
      (Finset.sum Finset.univ (fun i => c i * x i)) ^ 2 <= Finset.sum Finset.univ (fun i => x i ^ 2)) /\
    (forall n : Nat, 1 <= n ->
      Finset.sum Finset.univ (fun _ : Fin n => (1 / Real.sqrt (n : Real)) ^ 2 * sigLoc ^ 2) = sigLoc ^ 2) := by
  have hN4 : Tendsto (fun N : Nat => (N : Real) ^ 4) atTop atTop :=
    (tendsto_pow_atTop (by norm_num : Ne (4 : Nat) 0)).comp tendsto_natCast_atTop_atTop
  have hbulk := Tendsto.const_mul_atTop hcb hN4
  have hrat : Tendsto (fun N : Nat => (cBulk * (N : Real) ^ 4) / sigLoc ^ 2) atTop atTop :=
    (Tendsto.const_mul_atTop (by positivity : 0 < cBulk / sigLoc ^ 2) hN4).congr (fun N => by ring)
  have hN2 : Tendsto (fun N : Nat => (N : Real) ^ 2) atTop atTop :=
    (tendsto_pow_atTop (by norm_num : Ne (2 : Nat) 0)).comp tendsto_natCast_atTop_atTop
  have hadj_lim : Tendsto (fun N : Nat =>
      ((cBulk * ((N : Real) ^ 2 - 1)) ^ 2 + cVar * ((N : Real) ^ 2 - 1)) / (N : Real) ^ 4)
      atTop (nhds (cBulk ^ 2)) := by
    have hinv2 := tendsto_inv_atTop_zero.comp hN2
    have hinv4 := tendsto_inv_atTop_zero.comp hN4
    have h1 : Tendsto (fun N : Nat => 1 - Inv.inv ((N : Real) ^ 2)) atTop (nhds 1) := by
      simpa using (tendsto_const_nhds (x := (1 : Real))).sub hinv2
    have hsq : Tendsto (fun N : Nat => cBulk ^ 2 * (1 - Inv.inv ((N : Real) ^ 2)) ^ 2) atTop (nhds (cBulk ^ 2)) := by
      simpa using (h1.pow 2).const_mul (cBulk ^ 2)
    have hsub : Tendsto (fun N : Nat => cVar * (Inv.inv ((N : Real) ^ 2) - Inv.inv ((N : Real) ^ 4))) atTop (nhds 0) := by
      simpa using (hinv2.sub hinv4).const_mul cVar
    have htot : Tendsto (fun N : Nat =>
        cBulk ^ 2 * (1 - Inv.inv ((N : Real) ^ 2)) ^ 2 +
        cVar * (Inv.inv ((N : Real) ^ 2) - Inv.inv ((N : Real) ^ 4))) atTop (nhds (cBulk ^ 2)) := by
      simpa using hsq.add hsub
    refine htot.congr' ?_
    filter_upwards [eventually_ge_atTop 1] with N hN
    have hNp : (0 : Real) < (N : Real) := by exact_mod_cast hN
    field_simp [hNp.ne']
  have hoverlap : Tendsto (fun N : Nat => Real.exp (-aBulk * (N : Real) ^ 2)) atTop (nhds 0) :=
    Real.tendsto_exp_atBot.comp ((tendsto_neg_atTop_atBot.comp (Tendsto.const_mul_atTop hab hN2)).congr (fun N => by simp [Function.comp]))
  refine And.intro hbulk (And.intro hrat (And.intro hadj_lim (And.intro hoverlap (And.intro (Real.exp_pos _) (And.intro ?_ ?_)))))
  { intro n c x hc
    have hcs := Finset.sum_mul_sq_le_sq_mul_sq (s := (Finset.univ : Finset (Fin n))) c x
    rw [hc, one_mul] at hcs; exact hcs }
  { intro n hn
    have hnpos : (0 : Real) < (n : Real) := by exact_mod_cast hn
    rw [Finset.sum_const, Finset.card_fin, nsmul_eq_mul, one_div, inv_pow, Real.sq_sqrt hnpos.le]
    field_simp [hnpos.ne'] }

/-- **Compressed `SU(2)` Gauge-Singlet Local Algebra Non-Commutativity Witness**:
Compressing the single-trace gauge-invariant harmonic-oscillator observables `Tr(X^2)` and
`Tr(P^2)` onto the two-dimensional `SU(2)` singlet subspace `span{|0>, |2>} subset ker(G)` yields
the exact Hermitian `2 x 2` operators `Q = [[3/2, sqrt(3/2)], [sqrt(3/2), 7/2]]` and
`K = [[3/2, -sqrt(3/2)], [-sqrt(3/2), 7/2]]` (with `sqrt(3/2) = sqrt 6 / 2`), whose commutator
`[Q, K] = 2 i sqrt 6 sigma_y = [[0, 2 sqrt 6], [-2 sqrt 6, 0]]` is strictly nonzero
(`||[Q, K]||_F^2 = 48`), proving non-commutativity of the compressed singlet local algebra. -/
theorem su2_singlet_compressed_local_algebra_noncomm :
    let off : Real := Real.sqrt (3 / 2 : Real)
    let Q : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j =>
        if i = 0 /\ j = 0 then (3 / 2 : Complex)
        else if i = 1 /\ j = 1 then (7 / 2 : Complex)
        else ((off : Real) : Complex))
    let K : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j =>
        if i = 0 /\ j = 0 then (3 / 2 : Complex)
        else if i = 1 /\ j = 1 then (7 / 2 : Complex)
        else -((off : Real) : Complex))
    let sigY : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j =>
        if i = 0 /\ j = 1 then -Complex.I
        else if i = 1 /\ j = 0 then Complex.I
        else 0)
    off = Real.sqrt 6 / 2 /\
    Q.conjTranspose = Q /\
    K.conjTranspose = K /\
    Q * K - K * Q = HSMul.hSMul ((2 : Complex) * Complex.I * ((Real.sqrt 6 : Real) : Complex)) sigY /\
    (Q * K - K * Q) 0 1 = ((2 * Real.sqrt 6 : Real) : Complex) /\
    (Q * K - K * Q) 1 0 = -((2 * Real.sqrt 6 : Real) : Complex) /\
    Ne (Q * K - K * Q) 0 /\
    frobSqC (Q * K - K * Q) = 48 := by
  intro off Q K sigY
  have hoff : off = Real.sqrt 6 / 2 := by
    dsimp only [off]
    have h1 : (3 / 2 : Real) = 6 / 2 ^ 2 := by norm_num
    rw [h1, Real.sqrt_div (by norm_num : (0 : Real) <= 6), Real.sqrt_sq (by norm_num : (0 : Real) <= 2)]
  have hsq6 : Real.sqrt 6 * Real.sqrt 6 = 6 := Real.mul_self_sqrt (by norm_num)
  have hQ_herm : Q.conjTranspose = Q := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [Q, Matrix.conjTranspose_apply]
  have hK_herm : K.conjTranspose = K := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [K, Matrix.conjTranspose_apply]
  have hcomm : Q * K - K * Q =
      HSMul.hSMul ((2 : Complex) * Complex.I * ((Real.sqrt 6 : Real) : Complex)) sigY := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Q, K, sigY, Matrix.mul_apply, Fin.sum_univ_two, hoff] <;>
      ring_nf <;> simp [Complex.I_sq]
  have hc01 : (Q * K - K * Q) 0 1 = ((2 * Real.sqrt 6 : Real) : Complex) := by
    rw [hcomm]; simp [sigY]; ring_nf; simp [Complex.I_sq]
  have hc10 : (Q * K - K * Q) 1 0 = -((2 * Real.sqrt 6 : Real) : Complex) := by
    rw [hcomm]; simp [sigY]; ring_nf; simp [Complex.I_sq]
  have hne : Ne (Q * K - K * Q) 0 := by
    intro h0
    have hval := congrArg (fun M : Matrix (Fin 2) (Fin 2) Complex => (M 0 1).re) h0
    rw [hc01] at hval
    simp only [Complex.ofReal_re, Matrix.zero_apply, Complex.zero_re] at hval
    have hpos : (0 : Real) < 2 * Real.sqrt 6 := mul_pos (by norm_num) (Real.sqrt_pos.mpr (by norm_num))
    linarith
  have hfrob : frobSqC (Q * K - K * Q) = 48 := by
    unfold frobSqC
    rw [Fin.sum_univ_two]
    simp only [Fin.sum_univ_two, hcomm, Matrix.smul_apply, smul_eq_mul, sigY]
    norm_num
    rw [abs_of_nonneg (Real.sqrt_nonneg 6)]
    nlinarith [hsq6]
  exact And.intro hoff (And.intro hQ_herm (And.intro hK_herm
    (And.intro hcomm (And.intro hc01 (And.intro hc10 (And.intro hne hfrob))))))

/-- **`M_2(C)` Diagonal Non-Takesaki Modular-Flow Exit Counterexample**:
For the faithful state `rho = (1/2) (I + a sigma_x)` (`0 < a < 1`, eigenvalues `(1 +- a)/2 > 0`)
and the diagonal subalgebra generator `sigma_z`:
1. `[rho, sigma_z] != 0` (`(rho sigma_z - sigma_z rho)_{01} = -a != 0`);
2. The exact modular flow `sigma_s^rho(sigma_z) = rho^(i s) sigma_z rho^(-i s)` equals
   `[[cos theta, -i sin theta], [i sin theta, -cos theta]]` with `theta = s log((1+a)/(1-a))`,
   strictly exiting the diagonal subalgebra whenever `sin theta != 0`;
3. At `s_* = pi / (2 log((1+a)/(1-a)))`, the off-diagonal entry is `-i` with modulus `1`. -/
theorem m2_diagonal_non_takesaki_modular_exit_counterexample
    (a : Real) (ha0 : 0 < a) (ha1 : a < 1) :
    let lamP : Real := (1 + a) / 2
    let lamM : Real := (1 - a) / 2
    let invRt2 : Complex := ((1 / Real.sqrt 2 : Real) : Complex)
    let had : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j => invRt2 * (if i = 1 /\ j = 1 then -1 else 1))
    let rho : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j => if i = j then (1 / 2 : Complex) else ((a / 2 : Real) : Complex))
    let sigZ : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j => if i = 0 /\ j = 0 then 1 else if i = 1 /\ j = 1 then -1 else 0)
    let rhoPow : Real -> Matrix (Fin 2) (Fin 2) Complex := fun s =>
      had * Matrix.diagonal (fun i : Fin 2 =>
        if i = 0 then Complex.exp (Complex.I * ((s * Real.log lamP : Real) : Complex))
        else Complex.exp (Complex.I * ((s * Real.log lamM : Real) : Complex))) * had
    let modZ : Real -> Matrix (Fin 2) (Fin 2) Complex := fun s =>
      rhoPow s * sigZ * rhoPow (-s)
    let sStar : Real := Real.pi / (2 * Real.log ((1 + a) / (1 - a)))
    0 < lamM /\ lamM < lamP /\
    had * had = 1 /\
    rho = had * Matrix.diagonal (fun i : Fin 2 => if i = 0 then (lamP : Complex) else (lamM : Complex)) * had /\
    (rho * sigZ - sigZ * rho) 0 1 = -((a : Real) : Complex) /\
    Ne (rho * sigZ - sigZ * rho) 0 /\
    (forall s : Real,
      let th : Real := s * Real.log ((1 + a) / (1 - a))
      rhoPow s * rhoPow (-s) = 1 /\
      modZ s 0 0 = ((Real.cos th : Real) : Complex) /\
      modZ s 0 1 = -Complex.I * ((Real.sin th : Real) : Complex) /\
      modZ s 1 0 = Complex.I * ((Real.sin th : Real) : Complex) /\
      modZ s 1 1 = -((Real.cos th : Real) : Complex) /\
      (Ne (Real.sin th) 0 -> Ne (modZ s 0 1) 0)) /\
    0 < sStar /\
    modZ sStar 0 1 = -Complex.I /\
    Complex.normSq (modZ sStar 0 1) = 1 := by
  intro lamP lamM invRt2 had rho sigZ rhoPow modZ sStar
  have hlamM : 0 < lamM := by dsimp only [lamM]; linarith
  have hlamP : 0 < lamP := by dsimp only [lamP]; linarith
  have hlt : lamM < lamP := by dsimp only [lamM, lamP]; linarith
  have hinv2 : (1 / Real.sqrt 2 : Real) * (1 / Real.sqrt 2 : Real) = (1 / 2 : Real) := by
    rw [<- sq, div_pow, one_pow, Real.sq_sqrt (by norm_num : (0 : Real) <= 2)]
  have hinv2C : invRt2 * invRt2 = (1 / 2 : Complex) := by
    dsimp only [invRt2]
    rw [<- Complex.ofReal_mul, hinv2]; norm_num
  have hinv2Sq : invRt2 ^ 2 = (1 / 2 : Complex) := by rw [sq]; exact hinv2C
  have hhad2 : had * had = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [had, Matrix.mul_apply, Fin.sum_univ_two] <;>
      ring_nf <;> simp [hinv2Sq]
  have hspec : rho = had * Matrix.diagonal (fun i : Fin 2 => if i = 0 then (lamP : Complex) else (lamM : Complex)) * had := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [rho, had, lamP, lamM, Matrix.mul_apply, Fin.sum_univ_two] <;>
      ring_nf <;> simp [hinv2Sq]
  have hcomm01 : (rho * sigZ - sigZ * rho) 0 1 = -((a : Real) : Complex) := by
    simp [rho, sigZ, Matrix.mul_apply, Fin.sum_univ_two]; ring
  have hcomm_ne : Ne (rho * sigZ - sigZ * rho) 0 := by
    intro h0
    have hre := congrArg (fun M : Matrix (Fin 2) (Fin 2) Complex => (M 0 1).re) h0
    rw [hcomm01] at hre
    simp only [Complex.neg_re, Complex.ofReal_re, Matrix.zero_apply, Complex.zero_re] at hre
    linarith
  have hlog_sub : Real.log lamP - Real.log lamM = Real.log ((1 + a) / (1 - a)) := by
    rw [<- Real.log_div hlamP.ne' hlamM.ne']
    congr 1; dsimp only [lamP, lamM]; field_simp [(by linarith : Ne (1 - a) 0)]
  have hmod : forall s : Real,
      let th : Real := s * Real.log ((1 + a) / (1 - a))
      rhoPow s * rhoPow (-s) = 1 /\
      modZ s 0 0 = ((Real.cos th : Real) : Complex) /\
      modZ s 0 1 = -Complex.I * ((Real.sin th : Real) : Complex) /\
      modZ s 1 0 = Complex.I * ((Real.sin th : Real) : Complex) /\
      modZ s 1 1 = -((Real.cos th : Real) : Complex) /\
      (Ne (Real.sin th) 0 -> Ne (modZ s 0 1) 0) := by
    intro s th
    set Dp := Matrix.diagonal (fun i : Fin 2 =>
      if i = 0 then Complex.exp (Complex.I * ((s * Real.log lamP : Real) : Complex))
      else Complex.exp (Complex.I * ((s * Real.log lamM : Real) : Complex)))
    set Dm := Matrix.diagonal (fun i : Fin 2 =>
      if i = 0 then Complex.exp (Complex.I * ((-s * Real.log lamP : Real) : Complex))
      else Complex.exp (Complex.I * ((-s * Real.log lamM : Real) : Complex)))
    have hDpDm : Dp * Dm = 1 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [Dp, Dm, Matrix.mul_apply, Fin.sum_univ_two, <- Complex.exp_add]
    have hunit : rhoPow s * rhoPow (-s) = 1 := by
      dsimp only [rhoPow]
      calc had * Dp * had * (had * Dm * had) = had * Dp * (had * had) * Dm * had := by simp [Matrix.mul_assoc]
        _ = had * (Dp * Dm) * had := by rw [hhad2, Matrix.mul_one]; simp [Matrix.mul_assoc]
        _ = had * had := by rw [hDpDm, Matrix.mul_one]
        _ = 1 := hhad2
    have hHsigH : had * sigZ * had = Matrix.of (fun i j : Fin 2 => if i = j then (0 : Complex) else 1) := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [had, sigZ, Matrix.mul_apply, Fin.sum_univ_two] <;>
        ring_nf <;> simp [hinv2Sq]
    have hmid : modZ s = had * (Dp * Matrix.of (fun i j : Fin 2 => if i = j then (0 : Complex) else 1) * Dm) * had := by
      dsimp only [modZ, rhoPow]
      calc had * Dp * had * sigZ * (had * Dm * had) = had * (Dp * (had * sigZ * had) * Dm) * had := by
            simp [Matrix.mul_assoc]
        _ = had * (Dp * Matrix.of (fun i j : Fin 2 => if i = j then (0 : Complex) else 1) * Dm) * had := by
            rw [hHsigH]
    have he1 : Complex.exp (Complex.I * ((s : Complex) * (Real.log lamP : Complex))) *
        Complex.exp (-(Complex.I * ((s : Complex) * (Real.log lamM : Complex)))) =
        Complex.exp (Complex.I * (th : Complex)) := by
      rw [<- Complex.exp_add]; congr 1
      dsimp only [th]; rw [<- hlog_sub]; push_cast; ring
    have he2 : Complex.exp (Complex.I * ((s : Complex) * (Real.log lamM : Complex))) *
        Complex.exp (-(Complex.I * ((s : Complex) * (Real.log lamP : Complex)))) =
        Complex.exp (-(Complex.I * (th : Complex))) := by
      rw [<- Complex.exp_add]; congr 1
      dsimp only [th]; rw [<- hlog_sub]; push_cast; ring
    have hecos : (Complex.exp (Complex.I * (th : Complex)) + Complex.exp (-(Complex.I * (th : Complex)))) * (1 / 2 : Complex) =
        Complex.cos (th : Complex) := by
      rw [mul_comm Complex.I (th : Complex), Complex.exp_mul_I, <- neg_mul, Complex.exp_mul_I,
        Complex.cos_neg, Complex.sin_neg]; ring
    have hesin : (Complex.exp (-(Complex.I * (th : Complex))) - Complex.exp (Complex.I * (th : Complex))) * (1 / 2 : Complex) =
        -(Complex.I * Complex.sin (th : Complex)) := by
      rw [mul_comm Complex.I (th : Complex), Complex.exp_mul_I, <- neg_mul, Complex.exp_mul_I,
        Complex.cos_neg, Complex.sin_neg]; ring
    have hm00 : modZ s 0 0 = ((Real.cos th : Real) : Complex) := by
      rw [hmid]; simp [had, Dp, Dm, Matrix.mul_apply, Fin.sum_univ_two]
      rw [he1, he2]
      calc invRt2 * Complex.exp (-(Complex.I * (th : Complex))) * invRt2 +
            invRt2 * Complex.exp (Complex.I * (th : Complex)) * invRt2
          = (Complex.exp (Complex.I * (th : Complex)) + Complex.exp (-(Complex.I * (th : Complex)))) * (invRt2 * invRt2) := by ring
        _ = (Complex.exp (Complex.I * (th : Complex)) + Complex.exp (-(Complex.I * (th : Complex)))) * (1 / 2 : Complex) := by rw [hinv2C]
        _ = Complex.cos (th : Complex) := hecos
    have hm01 : modZ s 0 1 = -Complex.I * ((Real.sin th : Real) : Complex) := by
      rw [hmid]; simp [had, Dp, Dm, Matrix.mul_apply, Fin.sum_univ_two]
      rw [he1, he2]
      calc invRt2 * Complex.exp (-(Complex.I * (th : Complex))) * invRt2 +
            -(invRt2 * Complex.exp (Complex.I * (th : Complex)) * invRt2)
          = (Complex.exp (-(Complex.I * (th : Complex))) - Complex.exp (Complex.I * (th : Complex))) * (invRt2 * invRt2) := by ring
        _ = (Complex.exp (-(Complex.I * (th : Complex))) - Complex.exp (Complex.I * (th : Complex))) * (1 / 2 : Complex) := by rw [hinv2C]
        _ = -(Complex.I * Complex.sin (th : Complex)) := hesin
    have hm10 : modZ s 1 0 = Complex.I * ((Real.sin th : Real) : Complex) := by
      rw [hmid]; simp [had, Dp, Dm, Matrix.mul_apply, Fin.sum_univ_two]
      rw [he1, he2]
      calc -(invRt2 * Complex.exp (-(Complex.I * (th : Complex))) * invRt2) +
            invRt2 * Complex.exp (Complex.I * (th : Complex)) * invRt2
          = -((Complex.exp (-(Complex.I * (th : Complex))) - Complex.exp (Complex.I * (th : Complex))) * (invRt2 * invRt2)) := by ring
        _ = -((Complex.exp (-(Complex.I * (th : Complex))) - Complex.exp (Complex.I * (th : Complex))) * (1 / 2 : Complex)) := by rw [hinv2C]
        _ = Complex.I * Complex.sin (th : Complex) := by rw [hesin]; ring
    have hm11 : modZ s 1 1 = -((Real.cos th : Real) : Complex) := by
      rw [hmid]; simp [had, Dp, Dm, Matrix.mul_apply, Fin.sum_univ_two]
      rw [he1, he2]
      calc -(invRt2 * Complex.exp (-(Complex.I * (th : Complex))) * invRt2) +
            -(invRt2 * Complex.exp (Complex.I * (th : Complex)) * invRt2)
          = -((Complex.exp (Complex.I * (th : Complex)) + Complex.exp (-(Complex.I * (th : Complex)))) * (invRt2 * invRt2)) := by ring
        _ = -((Complex.exp (Complex.I * (th : Complex)) + Complex.exp (-(Complex.I * (th : Complex)))) * (1 / 2 : Complex)) := by rw [hinv2C]
        _ = -Complex.cos (th : Complex) := by rw [hecos]
    have hexit : Ne (Real.sin th) 0 -> Ne (modZ s 0 1) 0 := by
      intro hsin h0
      rw [hm01] at h0
      have him := congrArg Complex.im h0
      simp at him
      exact hsin him
    exact And.intro hunit (And.intro hm00 (And.intro hm01 (And.intro hm10 (And.intro hm11 hexit))))
  have hlog_pos : 0 < Real.log ((1 + a) / (1 - a)) := by
    apply Real.log_pos
    rw [one_lt_div (by linarith : 0 < 1 - a)]; linarith
  have hsStar_pos : 0 < sStar := div_pos Real.pi_pos (by positivity)
  have hth_star : sStar * Real.log ((1 + a) / (1 - a)) = Real.pi / 2 := by
    dsimp only [sStar]; field_simp [hlog_pos.ne']
  have hstar_val : modZ sStar 0 1 = -Complex.I := by
    have h := (hmod sStar).2.2.1
    rw [hth_star, Real.sin_pi_div_two] at h
    simpa using h
  have hstar_norm : Complex.normSq (modZ sStar 0 1) = 1 := by
    rw [hstar_val]; simp [Complex.normSq_apply]
  exact And.intro hlamM (And.intro hlt (And.intro hhad2 (And.intro hspec
    (And.intro hcomm01 (And.intro hcomm_ne (And.intro hmod
      (And.intro hsStar_pos (And.intro hstar_val hstar_norm))))))))

/-- **Flat-Transition Linear-in-`M` 3-Diamond (`2 + M`) and 4-Diamond (`4 + 4 M`) SOT Bounds**:
When the reference transition cocycles `V` are flat (`V01 (V12 (V20 x)) = x`, `V12 (V23 (V31 x)) = x`,
`V12 (V23 (V31 (V01^{-1} x))) = V01^{-1} x`), intermediate cancellations collapse the 3-diamond and
8-edge 4-diamond SOT defects to linear-in-`M` coefficients `2 + M` and `4 + 4 M`, matching
`sharpThreeDiamondPoly 1 = 3` and `sharpFourDiamondPoly 1 = 8` at `M = 1` and strictly beating
`sharpThreeDiamondPoly M` and `sharpFourDiamondPoly M` for every `M > 1`. -/
theorem flat_transition_three_and_four_diamond_sot_bounds
    {K : Type*} {H : Type*} [Ring K] [NormedAddCommGroup H] [Module K H]
    (M CY dW : Real)
    (U01 U12 U20 U23 U31 V01 V12 V20 V23 V31 : LinearIsometryEquiv (RingHom.id K) H H)
    (x : H)
    (hflat3 : V01 (V12 (V20 x)) = x)
    (hflat4 : V12 (V23 (V31 x)) = x)
    (hflat4b : V12 (V23 (V31 (V01.symm x))) = V01.symm x)
    (h3_0 : norm (U20 x - V20 x) <= CY * dW)
    (h3_1 : norm (U12 (V20 x) - V12 (V20 x)) <= M * CY * dW)
    (h3_2 : norm (U01.symm x - V01.symm x) <= CY * dW)
    (h4_0 : norm (U12.symm x - V12.symm x) <= CY * dW)
    (h4_1 : norm (U23.symm (V12.symm x) - V23.symm (V12.symm x)) <= M * CY * dW)
    (h4_2 : norm (U31 x - V31 x) <= CY * dW)
    (h4_3 : norm (U01.symm x - V01.symm x) <= CY * dW)
    (h4_4 : norm (U31 (V01.symm x) - V31 (V01.symm x)) <= M * CY * dW)
    (h4_5 : norm (U23 (V31 (V01.symm x)) - V23 (V31 (V01.symm x))) <= M * CY * dW)
    (h4_6 : norm (U12 (V23 (V31 (V01.symm x))) - V12 (V23 (V31 (V01.symm x)))) <= M * CY * dW) :
    (norm (U01 (U12 (U20 x)) - V01 (V12 (V20 x))) <= (2 + M) * CY * dW) /\
    (norm (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x))))))) -
      V01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x)))))))) <=
      (4 + 4 * M) * CY * dW) /\
    (M = 1 -> 2 + M = sharpThreeDiamondPoly M /\ 4 + 4 * M = sharpFourDiamondPoly M) /\
    (1 < M -> 2 + M < sharpThreeDiamondPoly M /\ 4 + 4 * M < sharpFourDiamondPoly M) := by
  have hinv_eq : forall (U V : LinearIsometryEquiv (RingHom.id K) H H) (z : H),
      norm (U (V.symm z) - V (V.symm z)) = norm (U.symm z - V.symm z) := fun U V z => by
    calc norm (U (V.symm z) - V (V.symm z))
        = norm (U.symm (U (V.symm z) - V (V.symm z))) := (U.symm.norm_map _).symm
      _ = norm (V.symm z - U.symm z) := by rw [map_sub, U.symm_apply_apply, V.apply_symm_apply]
      _ = norm (U.symm z - V.symm z) := norm_sub_rev _ _
  have hinv_eq' : forall (U V : LinearIsometryEquiv (RingHom.id K) H H) (z : H),
      norm (U.symm (V z) - V.symm (V z)) = norm (U z - V z) := fun U V z => by
    calc norm (U.symm (V z) - V.symm (V z))
        = norm (U (U.symm (V z) - V.symm (V z))) := (U.norm_map _).symm
      _ = norm (V z - U z) := by rw [map_sub, U.apply_symm_apply, V.symm_apply_apply]
      _ = norm (U z - V z) := norm_sub_rev _ _
  have h3_bound : norm (U01 (U12 (U20 x)) - V01 (V12 (V20 x))) <= (2 + M) * CY * dW := by
    have htel := (isometry_three_diamond_sot_telescoping U01 U12 U20 V01 V12 V20 x).2
    have hv12 : V12 (V20 x) = V01.symm x := by
      have h := congrArg V01.symm hflat3
      simpa using h
    have hterm2 : norm (U01 (V12 (V20 x)) - V01 (V12 (V20 x))) = norm (U01.symm x - V01.symm x) := by
      rw [hv12, hinv_eq U01 V01 x]
    linarith [htel, hterm2, h3_0, h3_1, h3_2]
  have h4_bound :
      norm (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x))))))) -
        V01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x)))))))) <=
      (4 + 4 * M) * CY * dW := by
    set y7 := V12.symm x
    set y6 := V23.symm y7
    set y5 := V31.symm y6
    set y4 := V01.symm y5
    set y3 := V31 y4
    set y2 := V23 y3
    set y1 := V12 y2
    have hy6 : y6 = V31 x := by
      dsimp only [y6, y7]
      have h1 : V23 (V31 x) = V12.symm x := by simpa using congrArg V12.symm hflat4
      simpa using (congrArg V23.symm h1).symm
    have hy5 : y5 = x := by dsimp only [y5]; rw [hy6]; simp
    have hy4 : y4 = V01.symm x := by dsimp only [y4]; rw [hy5]
    have hy1 : y1 = V01.symm x := by dsimp only [y1, y2, y3]; rw [hy4]; exact hflat4b
    have htel :
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x))))))) -
          V01 (V12 (V23 (V31 (V01.symm (V31.symm (V23.symm (V12.symm x))))))) =
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))) +
        U01 (U12 (U23 y3 - V23 y3)) +
        U01 (U12 y2 - V12 y2) +
        (U01 y1 - V01 y1) := by
      dsimp only [y1, y2, y3, y4, y5, y6, y7]
      simp only [map_sub]; abel
    rw [htel]
    have ht1 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))) +
        U01 (U12 (U23 y3 - V23 y3)) +
        U01 (U12 y2 - V12 y2))
      (U01 y1 - V01 y1)
    have ht2 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))) +
        U01 (U12 (U23 y3 - V23 y3)))
      (U01 (U12 y2 - V12 y2))
    have ht3 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))) +
        U01 (U12 (U23 (U31 y4 - V31 y4))))
      (U01 (U12 (U23 y3 - V23 y3)))
    have ht4 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))) +
        U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))))
      (U01 (U12 (U23 (U31 y4 - V31 y4))))
    have ht5 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))))
      (U01 (U12 (U23 (U31 (U01.symm y5 - V01.symm y5)))))
    have ht6 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))) +
        U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))))
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm y6 - V31.symm y6))))))
    have ht7 := norm_add_le
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm (U12.symm x - V12.symm x))))))))
      (U01 (U12 (U23 (U31 (U01.symm (U31.symm (U23.symm y7 - V23.symm y7)))))))
    simp only [U01.norm_map, U12.norm_map, U23.norm_map, U31.norm_map,
      U01.symm.norm_map, U31.symm.norm_map, U23.symm.norm_map] at ht1 ht2 ht3 ht4 ht5 ht6 ht7
    have hn6 : norm (U31.symm y6 - V31.symm y6) <= CY * dW := by
      rw [hy6, hinv_eq' U31 V31 x]; exact h4_2
    have hn5 : norm (U01.symm y5 - V01.symm y5) <= CY * dW := by rw [hy5]; exact h4_3
    have hn4 : norm (U31 y4 - V31 y4) <= M * CY * dW := by rw [hy4]; exact h4_4
    have hn3 : norm (U23 y3 - V23 y3) <= M * CY * dW := by dsimp only [y3]; rw [hy4]; exact h4_5
    have hn2 : norm (U12 y2 - V12 y2) <= M * CY * dW := by dsimp only [y2, y3]; rw [hy4]; exact h4_6
    have hn1 : norm (U01 y1 - V01 y1) <= CY * dW := by
      rw [hy1, hinv_eq U01 V01 x]; exact h4_3
    linarith
  refine And.intro h3_bound (And.intro h4_bound (And.intro ?_ ?_))
  { intro h1; unfold sharpThreeDiamondPoly sharpFourDiamondPoly; rw [h1]; norm_num }
  { intro hgt
    have hM1 : 0 < M - 1 := by linarith
    have hMpos : 0 < M := by linarith
    constructor
    { unfold sharpThreeDiamondPoly
      have hdiff : 1 + M ^ 2 + M ^ 3 - (2 + M) = (M - 1) * (M + 1) ^ 2 := by ring
      have hpos : 0 < (M - 1) * (M + 1) ^ 2 := by positivity
      linarith }
    { unfold sharpFourDiamondPoly
      have hdiff : (1 + M + 2 * M ^ 3 + M ^ 4 + M ^ 6 + M ^ 7 + M ^ 8) - (4 + 4 * M) =
          (M - 1) * (M ^ 7 + 2 * M ^ 6 + 3 * M ^ 5 + 3 * M ^ 4 + 4 * M ^ 3 + 6 * M ^ 2 + 6 * M + 3) := by ring
      have hpos : 0 < (M - 1) * (M ^ 7 + 2 * M ^ 6 + 3 * M ^ 5 + 3 * M ^ 4 + 4 * M ^ 3 + 6 * M ^ 2 + 6 * M + 3) := by
        positivity
      linarith } }

/-- **Two-Observer Born Discrepancy vs Same-State Modular Flow Conjugation Invariance**:
Separates same-state Connes cocycle flow intertwining from two-state Born-probability comparison:
1. Same-state modular flow conjugation: for any `d x d` matrix `rho1` commuting with unitary flow
   factors `r1pos, r1neg` (`r1pos * r1neg = 1`, `r1pos^H = r1neg`) and ANY invertible unitary flow
   `r2pos, r2neg` (`r2pos * r2neg = 1`, `r2pos^H = r2neg`, arbitrary `rho2`), the cocycle
   `u = r1pos * r2neg` is unitary and obeys `Tr(rho1 * (u * (r2pos * P * r2neg) * u^H)) = Tr(rho1 * P)`
   identically for every matrix `P`;
2. Common state restriction `forall E, phi1 E = phi2 E` yields identically zero Born discrepancy
   (`|phi1 E - phi2 E| = 0` and finite-set supremum `d_obs = 0`);
3. Distinct-spectrum `2 x 2` Hermitian density-matrix obstruction: if two `2 x 2` Hermitian matrices
   `rho1, rho2` satisfy `Tr(rho1^2) != Tr(rho2^2)` (in particular, trace-1 diagonal density matrices
   `diag(p, 1-p)` and `diag(q, 1-q)` with `{p, 1-p} != {q, 1-q}`), then NO unitary `U` can satisfy
   `Tr(rho1 * (U * E * U^H)) = Tr(rho2 * E)` for all `2 x 2` Hermitian projections `E` (`E^H = E`,
   `E * E = E`), because matching all four Bloch projections forces `U^H * rho1 * U = rho2`, which
   preserves `Tr(rho^2)`. -/
theorem two_observer_born_discrepancy_vs_same_state_flow_invariance :
    (forall {d : Nat} (rho1 r1pos r1neg r2pos r2neg P : Matrix (Fin d) (Fin d) Complex),
      r1pos * r1neg = 1 -> r1neg * r1pos = 1 -> r1pos.conjTranspose = r1neg ->
      r1pos * rho1 = rho1 * r1pos -> r1neg * rho1 = rho1 * r1neg ->
      r2pos * r2neg = 1 -> r2neg * r2pos = 1 -> r2pos.conjTranspose = r2neg ->
      let u := r1pos * r2neg
      let sig2P := r2pos * P * r2neg
      (u * u.conjTranspose = 1 /\ u.conjTranspose * u = 1) /\
      u * sig2P * u.conjTranspose = r1pos * P * r1neg /\
      Matrix.trace (rho1 * (u * sig2P * u.conjTranspose)) = Matrix.trace (rho1 * P)) /\
    (forall {Obs : Type*} (phi1 phi2 : Obs -> Real),
      (forall E : Obs, phi1 E = phi2 E) ->
      (forall E : Obs, abs (phi1 E - phi2 E) = 0) /\
      (forall (S : Finset Obs) (hS : S.Nonempty),
        S.sup' hS (fun E => abs (phi1 E - phi2 E)) = 0)) /\
    (forall (rho1 rho2 : Matrix (Fin 2) (Fin 2) Complex),
      rho1.conjTranspose = rho1 -> rho2.conjTranspose = rho2 ->
      Ne (Matrix.trace (rho1 * rho1)) (Matrix.trace (rho2 * rho2)) ->
      Not (Exists fun U : Matrix (Fin 2) (Fin 2) Complex =>
        U * U.conjTranspose = 1 /\ U.conjTranspose * U = 1 /\
        forall E : Matrix (Fin 2) (Fin 2) Complex, E.conjTranspose = E -> E * E = E ->
          Matrix.trace (rho1 * (U * E * U.conjTranspose)) = Matrix.trace (rho2 * E))) /\
    (forall (p q : Real), Ne p q -> Ne p (1 - q) ->
      let rho1 : Matrix (Fin 2) (Fin 2) Complex := Matrix.diagonal ![(p : Complex), ((1 - p : Real) : Complex)]
      let rho2 : Matrix (Fin 2) (Fin 2) Complex := Matrix.diagonal ![(q : Complex), ((1 - q : Real) : Complex)]
      Matrix.trace rho1 = 1 /\ Matrix.trace rho2 = 1 /\
      Ne (Matrix.trace (rho1 * rho1)) (Matrix.trace (rho2 * rho2)) /\
      Not (Exists fun U : Matrix (Fin 2) (Fin 2) Complex =>
        U * U.conjTranspose = 1 /\ U.conjTranspose * U = 1 /\
        forall E : Matrix (Fin 2) (Fin 2) Complex, E.conjTranspose = E -> E * E = E ->
          Matrix.trace (rho1 * (U * E * U.conjTranspose)) = Matrix.trace (rho2 * E))) := by
  have hpart1 : forall {d : Nat} (rho1 r1pos r1neg r2pos r2neg P : Matrix (Fin d) (Fin d) Complex),
      r1pos * r1neg = 1 -> r1neg * r1pos = 1 -> r1pos.conjTranspose = r1neg ->
      r1pos * rho1 = rho1 * r1pos -> r1neg * rho1 = rho1 * r1neg ->
      r2pos * r2neg = 1 -> r2neg * r2pos = 1 -> r2pos.conjTranspose = r2neg ->
      let u := r1pos * r2neg
      let sig2P := r2pos * P * r2neg
      (u * u.conjTranspose = 1 /\ u.conjTranspose * u = 1) /\
      u * sig2P * u.conjTranspose = r1pos * P * r1neg /\
      Matrix.trace (rho1 * (u * sig2P * u.conjTranspose)) = Matrix.trace (rho1 * P) := by
    intro d rho1 r1pos r1neg r2pos r2neg P hr1R hr1L hr1A hr1c1 hr1c2 hr2R hr2L hr2A u sig2P
    have hr2A' : r2neg.conjTranspose = r2pos := by rw [<- hr2A, Matrix.conjTranspose_conjTranspose]
    have huA : u.conjTranspose = r2pos * r1neg := by
      dsimp only [u]; rw [Matrix.conjTranspose_mul, hr2A', hr1A]
    have huR : u * u.conjTranspose = 1 := by
      rw [huA]; dsimp only [u]
      calc (r1pos * r2neg) * (r2pos * r1neg) = r1pos * (r2neg * r2pos) * r1neg := by simp [Matrix.mul_assoc]
        _ = r1pos * 1 * r1neg := by rw [hr2L]
        _ = 1 := by rw [mul_one, hr1R]
    have huL : u.conjTranspose * u = 1 := by
      rw [huA]; dsimp only [u]
      calc (r2pos * r1neg) * (r1pos * r2neg) = r2pos * (r1neg * r1pos) * r2neg := by simp [Matrix.mul_assoc]
        _ = r2pos * 1 * r2neg := by rw [hr1L]
        _ = 1 := by rw [mul_one, hr2R]
    have hconj : u * sig2P * u.conjTranspose = r1pos * P * r1neg := by
      rw [huA]; dsimp only [u, sig2P]
      calc (r1pos * r2neg) * (r2pos * P * r2neg) * (r2pos * r1neg)
          = r1pos * (r2neg * r2pos) * P * (r2neg * r2pos) * r1neg := by simp [Matrix.mul_assoc]
        _ = r1pos * 1 * P * 1 * r1neg := by rw [hr2L]
        _ = r1pos * P * r1neg := by simp [Matrix.mul_assoc]
    have htr : Matrix.trace (rho1 * (u * sig2P * u.conjTranspose)) = Matrix.trace (rho1 * P) := by
      rw [hconj]
      calc Matrix.trace (rho1 * (r1pos * P * r1neg))
          = Matrix.trace ((rho1 * r1pos * P) * r1neg) := by simp [Matrix.mul_assoc]
        _ = Matrix.trace (r1neg * (rho1 * r1pos * P)) := Matrix.trace_mul_comm _ _
        _ = Matrix.trace (((r1neg * rho1) * r1pos) * P) := by simp [Matrix.mul_assoc]
        _ = Matrix.trace (((rho1 * r1neg) * r1pos) * P) := by rw [hr1c2]
        _ = Matrix.trace ((rho1 * (r1neg * r1pos)) * P) := by simp [Matrix.mul_assoc]
        _ = Matrix.trace (rho1 * P) := by rw [hr1L, mul_one]
    exact And.intro (And.intro huR huL) (And.intro hconj htr)
  have hpart3 : forall (rho1 rho2 : Matrix (Fin 2) (Fin 2) Complex),
      rho1.conjTranspose = rho1 -> rho2.conjTranspose = rho2 ->
      Ne (Matrix.trace (rho1 * rho1)) (Matrix.trace (rho2 * rho2)) ->
      Not (Exists fun U : Matrix (Fin 2) (Fin 2) Complex =>
        U * U.conjTranspose = 1 /\ U.conjTranspose * U = 1 /\
        forall E : Matrix (Fin 2) (Fin 2) Complex, E.conjTranspose = E -> E * E = E ->
          Matrix.trace (rho1 * (U * E * U.conjTranspose)) = Matrix.trace (rho2 * E)) := by
    intro rho1 rho2 _ _ htrNe hex
    cases hex with | intro U hU =>
    have hUR := hU.1; have hUL := hU.2.1; have hBorn := hU.2.2
    set A : Matrix (Fin 2) (Fin 2) Complex := U.conjTranspose * rho1 * U - rho2
    have htrA : forall E : Matrix (Fin 2) (Fin 2) Complex,
        E.conjTranspose = E -> E * E = E -> Matrix.trace (A * E) = 0 := by
      intro E hEh hEi
      have h1 : Matrix.trace (U.conjTranspose * rho1 * U * E) = Matrix.trace (rho1 * (U * E * U.conjTranspose)) := by
        calc Matrix.trace (U.conjTranspose * rho1 * U * E)
            = Matrix.trace (U.conjTranspose * (rho1 * (U * E))) := by simp [Matrix.mul_assoc]
          _ = Matrix.trace ((rho1 * (U * E)) * U.conjTranspose) := Matrix.trace_mul_comm _ _
          _ = Matrix.trace (rho1 * (U * E * U.conjTranspose)) := by simp [Matrix.mul_assoc]
      dsimp only [A]
      rw [Matrix.sub_mul, Matrix.trace_sub, h1, hBorn E hEh hEi, sub_self]
    let E0 : Matrix (Fin 2) (Fin 2) Complex := Matrix.of (fun i j : Fin 2 => if i = 0 /\ j = 0 then (1 : Complex) else 0)
    let E1 : Matrix (Fin 2) (Fin 2) Complex := Matrix.of (fun i j : Fin 2 => if i = 1 /\ j = 1 then (1 : Complex) else 0)
    let Ep : Matrix (Fin 2) (Fin 2) Complex := Matrix.of (fun _ _ : Fin 2 => (1 / 2 : Complex))
    let Ey : Matrix (Fin 2) (Fin 2) Complex := Matrix.of (fun i j : Fin 2 =>
      if i = j then (1 / 2 : Complex) else if i = 0 then -(Complex.I / 2) else Complex.I / 2)
    have hE0h : E0.conjTranspose = E0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [E0, Matrix.conjTranspose_apply]
    have hE0i : E0 * E0 = E0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [E0, Matrix.mul_apply]
    have hE1h : E1.conjTranspose = E1 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [E1, Matrix.conjTranspose_apply]
    have hE1i : E1 * E1 = E1 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [E1, Matrix.mul_apply]
    have hEph : Ep.conjTranspose = Ep := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Ep, Matrix.conjTranspose_apply]
    have hEpi : Ep * Ep = Ep := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Ep, Matrix.mul_apply]
    have hEyh : Ey.conjTranspose = Ey := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Ey, Matrix.conjTranspose_apply] <;> ring
    have hEyi : Ey * Ey = Ey := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Ey, Matrix.mul_apply, Fin.sum_univ_two] <;>
        ring_nf <;> simp [Complex.I_sq] <;> norm_num
    have hA00 : A 0 0 = 0 := by
      have h := htrA E0 hE0h hE0i
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, E0] at h
      exact h
    have hA11 : A 1 1 = 0 := by
      have h := htrA E1 hE1h hE1i
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, E1] at h
      exact h
    have hSum : A 0 1 + A 1 0 = 0 := by
      have h := htrA Ep hEph hEpi
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, Ep, hA00, hA11] at h
      linear_combination (2 : Complex) * h
    have hDiff : A 0 1 - A 1 0 = 0 := by
      have h := htrA Ey hEyh hEyi
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, Ey, hA00, hA11] at h
      have h2 : (-(2 : Complex) * Complex.I) * (A 0 1 * (Complex.I / 2) + -(A 1 0 * (Complex.I / 2))) = 0 := by
        rw [h, mul_zero]
      linear_combination h2 + (A 0 1 - A 1 0) * Complex.I_sq
    have hA01 : A 0 1 = 0 := by
      have h2 : (2 : Complex) * A 0 1 = 0 := by linear_combination hSum + hDiff
      exact (mul_eq_zero.mp h2).resolve_left (by norm_num)
    have hA10 : A 1 0 = 0 := by linear_combination hSum - hA01
    have hAzero : A = 0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [hA00, hA01, hA10, hA11]
    have hEq : U.conjTranspose * rho1 * U = rho2 := sub_eq_zero.mp hAzero
    have htrEq : Matrix.trace (rho1 * rho1) = Matrix.trace (rho2 * rho2) := by
      rw [<- hEq]
      calc Matrix.trace (rho1 * rho1)
          = Matrix.trace ((rho1 * (U * U.conjTranspose) * rho1) * (U * U.conjTranspose)) := by
            rw [hUR, mul_one, mul_one]
        _ = Matrix.trace (U.conjTranspose * (rho1 * (U * U.conjTranspose) * rho1 * U)) := by
            rw [<- Matrix.mul_assoc (rho1 * (U * U.conjTranspose) * rho1) U U.conjTranspose, Matrix.trace_mul_comm]
        _ = Matrix.trace ((U.conjTranspose * rho1 * U) * (U.conjTranspose * rho1 * U)) := by
            simp [Matrix.mul_assoc]
    exact htrNe htrEq
  refine And.intro hpart1 (And.intro ?_ (And.intro hpart3 ?_))
  { intro Obs phi1 phi2 hEq
    refine And.intro (fun E => by rw [hEq E, sub_self, abs_zero]) ?_
    intro S hS
    apply le_antisymm
    { exact Finset.sup'_le hS _ (fun E _ => by rw [hEq E, sub_self, abs_zero]) }
    { cases hS with | intro E0 hE0 =>
      have hle := Finset.le_sup' (fun E => abs (phi1 E - phi2 E)) hE0
      rw [hEq E0, sub_self, abs_zero] at hle
      exact hle } }
  intro p q hpq hp1q rho1 rho2
  have htr1 : Matrix.trace rho1 = 1 := by
    dsimp only [rho1]; simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two]
  have htr2 : Matrix.trace rho2 = 1 := by
    dsimp only [rho2]; simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two]
  have hh1 : rho1.conjTranspose = rho1 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [rho1, Matrix.conjTranspose_apply]
  have hh2 : rho2.conjTranspose = rho2 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [rho2, Matrix.conjTranspose_apply]
  have hsq1 : Matrix.trace (rho1 * rho1) = (((p ^ 2 + (1 - p) ^ 2 : Real)) : Complex) := by
    dsimp only [rho1]; simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two]; ring
  have hsq2 : Matrix.trace (rho2 * rho2) = (((q ^ 2 + (1 - q) ^ 2 : Real)) : Complex) := by
    dsimp only [rho2]; simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two]; ring
  have htrNe : Ne (Matrix.trace (rho1 * rho1)) (Matrix.trace (rho2 * rho2)) := by
    rw [hsq1, hsq2]
    intro hC
    have hR : p ^ 2 + (1 - p) ^ 2 = q ^ 2 + (1 - q) ^ 2 := Complex.ofReal_injective hC
    have hfac : 2 * (p - q) * (p - (1 - q)) = 0 := by linarith [show 2 * (p - q) * (p - (1 - q)) = (p ^ 2 + (1 - p) ^ 2) - (q ^ 2 + (1 - q) ^ 2) by ring]
    have hmul : (p - q) * (p - (1 - q)) = 0 := by linarith
    cases mul_eq_zero.mp hmul with
    | inl h => exact hpq (sub_eq_zero.mp h)
    | inr h => exact hp1q (sub_eq_zero.mp h)
  exact And.intro htr1 (And.intro htr2 (And.intro htrNe (hpart3 rho1 rho2 hh1 hh2 htrNe)))

/-- **`2 x 2` Unitary-Conjugation Minimal Trace Distance Equals `|a1 - b1|` & Factorized vs Correlated Modular Flow Invariance**:
Formalizes the exact `2 x 2` unitary trace-distance floor and overlap modular-flow dichotomy:
1. **Exact `2 x 2` Unitary Conjugation Trace Distance Floor**: for `rho1 = diag(a1, 1 - a1)` and
   `rho2 = diag(b1, 1 - b1)` with `a1 >= 1/2`, `b1 >= 1/2`, and ANY `2 x 2` unitary `U`
   (`U * U^H = 1`, `U^H * U = 1`), the traceless Hermitian difference `D := rho1 - U * rho2 * U^H`
   satisfies `D^2 = ((1/2) frobSqC D) I_2` (so its exact trace distance `(1/2) Tr|D|` equals
   `sqrt((1/2) frobSqC D)`), exact unitary identity
   `(1/2) frobSqC D = (a1 - b1)^2 + (1 - ||U_{00}||^2) (2 a1 - 1) (2 b1 - 1)`,
   uniform lower bound `|a1 - b1| <= sqrt((1/2) frobSqC D)`, and exact attainment at `U = 1`;
2. **Heterogeneous Benchmark Witness**: at `a0 = 95103660 / 100000000`, `b0 = 88079708 / 100000000`,
   `|a0 - b0| = 7023952 / 100000000 > 0` uniformly lower-bounds the trace distance over all `U in U(2)`;
3. **Factorized Positive Spectrum Overlap Modular Invariance**: for `p_{ij} = alpha_i * beta_j`
   (`alpha_i > 0`, `beta_j > 0`), both the real ratio `p_{ij} / p_{ik} = beta_j / beta_k` and the
   complex modular phase ratio `p_{ij}^{i s} / p_{ik}^{i s} = (p_{ij} / p_{ik})^{i s} = (beta_j / beta_k)^{i s}`
   are strictly independent of the external label `i`;
4. **Correlated Positive State Breaks Overlap Modular Invariance**: for any strictly positive `2 x 2`
   table `q`, `q 0 0 / q 0 1 = q 1 0 / q 1 1 <-> q 0 0 * q 1 1 = q 0 1 * q 1 0`; whenever
   `q 0 0 * q 1 1 != q 0 1 * q 1 0`, there exists `s : Real` where the modular phase ratios strictly
   differ across `i = 0, 1`, explicitly witnessed by the normalized correlated state `(4/10, 1/10; 1/10, 4/10)`. -/
theorem two_by_two_unitary_min_trace_dist_ge_eig_gap_and_product_flow_invariance :
    (forall (a1 b1 : Real), (1 / 2 : Real) <= a1 -> (1 / 2 : Real) <= b1 ->
      let rho1 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a1 : Complex) else ((1 - a1 : Real) : Complex) else 0)
      let rho2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (b1 : Complex) else ((1 - b1 : Real) : Complex) else 0)
      (forall (U : Matrix (Fin 2) (Fin 2) Complex),
        U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
        let D : Matrix (Fin 2) (Fin 2) Complex := rho1 - U * rho2 * U.conjTranspose
        D.conjTranspose = D /\
        Matrix.trace D = 0 /\
        D * D = Matrix.scalar (Fin 2) (((1 / 2 : Real) * frobSqC D : Real) : Complex) /\
        (1 / 2 : Real) * frobSqC D =
          (a1 - b1) ^ 2 + (1 - (norm (U 0 0)) ^ 2) * (2 * a1 - 1) * (2 * b1 - 1) /\
        abs (a1 - b1) <= Real.sqrt ((1 / 2 : Real) * frobSqC D)) /\
      Real.sqrt ((1 / 2 : Real) * frobSqC (rho1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * rho2 * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose)) =
        abs (a1 - b1)) /\
    (let a0 : Real := 95103660 / 100000000
     let b0 : Real := 88079708 / 100000000
     let rho10 : Matrix (Fin 2) (Fin 2) Complex :=
       Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a0 : Complex) else ((1 - a0 : Real) : Complex) else 0)
     let rho20 : Matrix (Fin 2) (Fin 2) Complex :=
       Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (b0 : Complex) else ((1 - b0 : Real) : Complex) else 0)
     abs (a0 - b0) = 7023952 / 100000000 /\
     (0 : Real) < 7023952 / 100000000 /\
     forall (U : Matrix (Fin 2) (Fin 2) Complex),
       U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
       (7023952 / 100000000 : Real) <= Real.sqrt ((1 / 2 : Real) * frobSqC (rho10 - U * rho20 * U.conjTranspose))) /\
    (forall {I J : Type*} (alpha : I -> Real) (beta : J -> Real),
      (forall i, 0 < alpha i) -> (forall j, 0 < beta j) ->
      let p : I -> J -> Real := fun i j => alpha i * beta j
      forall (i i' : I) (j k : J) (s : Real),
        p i j / p i k = beta j / beta k /\
        p i j / p i k = p i' j / p i' k /\
        (((p i j / p i k : Real) : Complex) ^ (Complex.I * (s : Complex))) =
          (((beta j / beta k : Real) : Complex) ^ (Complex.I * (s : Complex))) /\
        (((p i j : Complex) ^ (Complex.I * (s : Complex))) / ((p i k : Complex) ^ (Complex.I * (s : Complex)))) =
          (((beta j / beta k : Real) : Complex) ^ (Complex.I * (s : Complex)))) /\
    ((forall (q : Fin 2 -> Fin 2 -> Real),
      (forall i j, 0 < q i j) ->
      (q 0 0 / q 0 1 = q 1 0 / q 1 1 <-> q 0 0 * q 1 1 = q 0 1 * q 1 0) /\
      (Ne (q 0 0 * q 1 1) (q 0 1 * q 1 0) ->
        Ne (q 0 0 / q 0 1) (q 1 0 / q 1 1) /\
        Exists fun s : Real =>
          Ne ((((q 0 0 / q 0 1 : Real) : Complex) ^ (Complex.I * (s : Complex))))
             ((((q 1 0 / q 1 1 : Real) : Complex) ^ (Complex.I * (s : Complex)))))) /\
     (let q0 : Fin 2 -> Fin 2 -> Real := fun i j => if i = j then (4 / 10 : Real) else (1 / 10 : Real)
      (forall i j, 0 < q0 i j) /\
      Finset.sum Finset.univ (fun i : Fin 2 => Finset.sum Finset.univ (fun j : Fin 2 => q0 i j)) = 1 /\
      Ne (q0 0 0 * q0 1 1) (q0 0 1 * q0 1 0) /\
      Ne (q0 0 0 / q0 0 1) (q0 1 0 / q0 1 1))) := by
  have hmul_conj_norm : forall z : Complex, z * starRingEnd Complex z = (((norm z) ^ 2 : Real) : Complex) := by
    intro z
    rw [Complex.mul_conj, Complex.sq_norm]
  have hpart1 : forall (a1 b1 : Real), (1 / 2 : Real) <= a1 -> (1 / 2 : Real) <= b1 ->
      let rho1 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a1 : Complex) else ((1 - a1 : Real) : Complex) else 0)
      let rho2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (b1 : Complex) else ((1 - b1 : Real) : Complex) else 0)
      (forall (U : Matrix (Fin 2) (Fin 2) Complex),
        U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
        let D : Matrix (Fin 2) (Fin 2) Complex := rho1 - U * rho2 * U.conjTranspose
        D.conjTranspose = D /\
        Matrix.trace D = 0 /\
        D * D = Matrix.scalar (Fin 2) (((1 / 2 : Real) * frobSqC D : Real) : Complex) /\
        (1 / 2 : Real) * frobSqC D =
          (a1 - b1) ^ 2 + (1 - (norm (U 0 0)) ^ 2) * (2 * a1 - 1) * (2 * b1 - 1) /\
        abs (a1 - b1) <= Real.sqrt ((1 / 2 : Real) * frobSqC D)) /\
      Real.sqrt ((1 / 2 : Real) * frobSqC (rho1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * rho2 * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose)) =
        abs (a1 - b1) := by
    intro a1 b1 ha1 hb1 rho1 rho2
    have hrho1h : rho1.conjTranspose = rho1 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [rho1, Matrix.conjTranspose_apply]
    have hrho2h : rho2.conjTranspose = rho2 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [rho2, Matrix.conjTranspose_apply]
    have htr1 : Matrix.trace rho1 = 1 := by
      dsimp only [rho1]; simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two]
    have htr2 : Matrix.trace rho2 = 1 := by
      dsimp only [rho2]; simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two]
    have hforU : forall (U : Matrix (Fin 2) (Fin 2) Complex),
        U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
        let D : Matrix (Fin 2) (Fin 2) Complex := rho1 - U * rho2 * U.conjTranspose
        D.conjTranspose = D /\
        Matrix.trace D = 0 /\
        D * D = Matrix.scalar (Fin 2) (((1 / 2 : Real) * frobSqC D : Real) : Complex) /\
        (1 / 2 : Real) * frobSqC D =
          (a1 - b1) ^ 2 + (1 - (norm (U 0 0)) ^ 2) * (2 * a1 - 1) * (2 * b1 - 1) /\
        abs (a1 - b1) <= Real.sqrt ((1 / 2 : Real) * frobSqC D) := by
      intro U hUR hUL D
      have hDh : D.conjTranspose = D := by
        dsimp only [D]
        rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
          Matrix.conjTranspose_conjTranspose, hrho1h, hrho2h, Matrix.mul_assoc]
      have htrU2 : Matrix.trace (U * rho2 * U.conjTranspose) = 1 := by
        calc Matrix.trace (U * rho2 * U.conjTranspose)
            = Matrix.trace (U.conjTranspose * (U * rho2)) := Matrix.trace_mul_comm _ _
          _ = Matrix.trace ((U.conjTranspose * U) * rho2) := by rw [Matrix.mul_assoc]
          _ = Matrix.trace rho2 := by rw [hUL, one_mul]
          _ = 1 := htr2
      have htrD : Matrix.trace D = 0 := by
        dsimp only [D]; rw [Matrix.trace_sub, htr1, htrU2, sub_self]
      have hD11 : D 1 1 = -(D 0 0) := by
        have h := htrD
        simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two] at h
        linear_combination h
      have hD00s : starRingEnd Complex (D 0 0) = D 0 0 := by
        have h := congrFun (congrFun hDh 0) 0
        simpa [Matrix.conjTranspose_apply] using h
      have hD10s : D 1 0 = starRingEnd Complex (D 0 1) := by
        have h := congrFun (congrFun hDh 1) 0
        simpa [Matrix.conjTranspose_apply] using h.symm
      have hfrobD : frobSqC D = 2 * ((norm (D 0 0)) ^ 2 + (norm (D 0 1)) ^ 2) := by
        simp only [frobSqC, Fin.sum_univ_two, hD11, hD10s, norm_neg, Complex.norm_conj]
        ring
      have hDD : D * D = Matrix.scalar (Fin 2) (((1 / 2 : Real) * frobSqC D : Real) : Complex) := by
        have hdiag0 : D 0 0 * D 0 0 + D 0 1 * starRingEnd Complex (D 0 1) =
            (((1 / 2 : Real) * frobSqC D : Real) : Complex) := by
          have h00 : D 0 0 * D 0 0 = (((norm (D 0 0)) ^ 2 : Real) : Complex) := by
            calc D 0 0 * D 0 0 = D 0 0 * starRingEnd Complex (D 0 0) := by rw [hD00s]
              _ = (((norm (D 0 0)) ^ 2 : Real) : Complex) := hmul_conj_norm (D 0 0)
          rw [h00, hmul_conj_norm (D 0 1), hfrobD]
          push_cast; ring
        ext i j
        fin_cases i <;> fin_cases j
        { simp [Matrix.mul_apply, Fin.sum_univ_two, hD10s, Matrix.scalar_apply, hdiag0] }
        { simp [Matrix.mul_apply, Fin.sum_univ_two, hD11, Matrix.scalar_apply]; ring }
        { simp [Matrix.mul_apply, Fin.sum_univ_two, hD11, Matrix.scalar_apply]; ring }
        { simp [Matrix.mul_apply, Fin.sum_univ_two, hD11, hD10s, Matrix.scalar_apply]
          rw [mul_comm (starRingEnd Complex (D 0 1)) (D 0 1), add_comm, hdiag0]
          push_cast; ring }
      have htrDD_frob : Matrix.trace (D * D) = ((frobSqC D : Real) : Complex) := by
        rw [hDD]
        simp [Matrix.trace, Matrix.diag, Matrix.scalar_apply]
      have htrDD_expand : Matrix.trace (D * D) =
          Matrix.trace (rho1 * rho1) + Matrix.trace (rho2 * rho2) -
            2 * Matrix.trace (rho1 * (U * rho2 * U.conjTranspose)) := by
        set B : Matrix (Fin 2) (Fin 2) Complex := U * rho2 * U.conjTranspose
        have htrBB : Matrix.trace (B * B) = Matrix.trace (rho2 * rho2) := by
          dsimp only [B]
          calc Matrix.trace ((U * rho2 * U.conjTranspose) * (U * rho2 * U.conjTranspose))
              = Matrix.trace (U * (rho2 * (U.conjTranspose * U) * rho2 * U.conjTranspose)) := by
                  simp [Matrix.mul_assoc]
            _ = Matrix.trace ((rho2 * (U.conjTranspose * U) * rho2 * U.conjTranspose) * U) :=
                  Matrix.trace_mul_comm _ _
            _ = Matrix.trace (rho2 * (U.conjTranspose * U) * rho2 * (U.conjTranspose * U)) := by
                  simp [Matrix.mul_assoc]
            _ = Matrix.trace (rho2 * rho2) := by rw [hUL, mul_one, mul_one]
        have htrB1 : Matrix.trace (B * rho1) = Matrix.trace (rho1 * B) := Matrix.trace_mul_comm B rho1
        have hDDsub : D * D = rho1 * rho1 - rho1 * B - B * rho1 + B * B := by
          dsimp only [D, B]; noncomm_ring
        rw [hDDsub, Matrix.trace_add, Matrix.trace_sub, Matrix.trace_sub, htrBB, htrB1]
        ring
      have hsq1 : Matrix.trace (rho1 * rho1) = (((a1 ^ 2 + (1 - a1) ^ 2 : Real)) : Complex) := by
        dsimp only [rho1]; simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two]; ring
      have hsq2 : Matrix.trace (rho2 * rho2) = (((b1 ^ 2 + (1 - b1) ^ 2 : Real)) : Complex) := by
        dsimp only [rho2]; simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two]; ring
      have hcross : Matrix.trace (rho1 * (U * rho2 * U.conjTranspose)) =
          (((a1 * b1 * (norm (U 0 0)) ^ 2 + a1 * (1 - b1) * (norm (U 0 1)) ^ 2 +
             (1 - a1) * b1 * (norm (U 1 0)) ^ 2 + (1 - a1) * (1 - b1) * (norm (U 1 1)) ^ 2 : Real)) : Complex) := by
        have hstep : Matrix.trace (rho1 * (U * rho2 * U.conjTranspose)) =
            (a1 : Complex) * (b1 : Complex) * (U 0 0 * starRingEnd Complex (U 0 0)) +
            (a1 : Complex) * ((1 - b1 : Real) : Complex) * (U 0 1 * starRingEnd Complex (U 0 1)) +
            ((1 - a1 : Real) : Complex) * (b1 : Complex) * (U 1 0 * starRingEnd Complex (U 1 0)) +
            ((1 - a1 : Real) : Complex) * ((1 - b1 : Real) : Complex) * (U 1 1 * starRingEnd Complex (U 1 1)) := by
          dsimp only [rho1, rho2]
          simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
          ring
        rw [hstep, hmul_conj_norm (U 0 0), hmul_conj_norm (U 0 1), hmul_conj_norm (U 1 0), hmul_conj_norm (U 1 1)]
        push_cast; ring
      have hu0 : (norm (U 0 0)) ^ 2 + (norm (U 0 1)) ^ 2 = 1 := by
        have h := congrFun (congrFun hUR 0) 0
        simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two, hmul_conj_norm] at h
        exact Complex.ofReal_injective (by simpa using h)
      have hu1 : (norm (U 1 0)) ^ 2 + (norm (U 1 1)) ^ 2 = 1 := by
        have h := congrFun (congrFun hUR 1) 1
        simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two, hmul_conj_norm] at h
        exact Complex.ofReal_injective (by simpa using h)
      have huc0 : (norm (U 0 0)) ^ 2 + (norm (U 1 0)) ^ 2 = 1 := by
        have h := congrFun (congrFun hUL 0) 0
        simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two] at h
        rw [mul_comm (starRingEnd Complex (U 0 0)) (U 0 0), mul_comm (starRingEnd Complex (U 1 0)) (U 1 0),
          hmul_conj_norm, hmul_conj_norm] at h
        exact Complex.ofReal_injective (by simpa using h)
      have hfrob_exact : (1 / 2 : Real) * frobSqC D =
          (a1 - b1) ^ 2 + (1 - (norm (U 0 0)) ^ 2) * (2 * a1 - 1) * (2 * b1 - 1) := by
        have hC : ((frobSqC D : Real) : Complex) =
            (((a1 ^ 2 + (1 - a1) ^ 2) + (b1 ^ 2 + (1 - b1) ^ 2) -
              2 * (a1 * b1 * (norm (U 0 0)) ^ 2 + a1 * (1 - b1) * (norm (U 0 1)) ^ 2 +
                   (1 - a1) * b1 * (norm (U 1 0)) ^ 2 + (1 - a1) * (1 - b1) * (norm (U 1 1)) ^ 2) : Real) : Complex) := by
          rw [<- htrDD_frob, htrDD_expand, hsq1, hsq2, hcross]
          push_cast; ring
        have hR := Complex.ofReal_injective hC
        have h01 : (norm (U 0 1)) ^ 2 = 1 - (norm (U 0 0)) ^ 2 := by linarith
        have h10 : (norm (U 1 0)) ^ 2 = 1 - (norm (U 0 0)) ^ 2 := by linarith
        have h11 : (norm (U 1 1)) ^ 2 = (norm (U 0 0)) ^ 2 := by linarith
        rw [h01, h10, h11] at hR
        linarith [show (1 / 2 : Real) * ((a1 ^ 2 + (1 - a1) ^ 2) + (b1 ^ 2 + (1 - b1) ^ 2) -
            2 * (a1 * b1 * (norm (U 0 0)) ^ 2 + a1 * (1 - b1) * (1 - (norm (U 0 0)) ^ 2) +
                 (1 - a1) * b1 * (1 - (norm (U 0 0)) ^ 2) + (1 - a1) * (1 - b1) * (norm (U 0 0)) ^ 2)) =
            (a1 - b1) ^ 2 + (1 - (norm (U 0 0)) ^ 2) * (2 * a1 - 1) * (2 * b1 - 1) by ring]
      have hU00_le : (norm (U 0 0)) ^ 2 <= 1 := by linarith [sq_nonneg (norm (U 0 1))]
      have hsq_lb : (a1 - b1) ^ 2 <= (1 / 2 : Real) * frobSqC D := by
        rw [hfrob_exact]
        have hterm : 0 <= (1 - (norm (U 0 0)) ^ 2) * (2 * a1 - 1) * (2 * b1 - 1) := by
          have h1 : 0 <= 1 - (norm (U 0 0)) ^ 2 := by linarith
          have h2 : 0 <= 2 * a1 - 1 := by linarith
          have h3 : 0 <= 2 * b1 - 1 := by linarith
          positivity
        linarith
      have hdist_lb : abs (a1 - b1) <= Real.sqrt ((1 / 2 : Real) * frobSqC D) := by
        rw [<- Real.sqrt_sq_eq_abs (a1 - b1)]
        exact Real.sqrt_le_sqrt hsq_lb
      exact And.intro hDh (And.intro htrD (And.intro hDD (And.intro hfrob_exact hdist_lb)))
    have hatt : Real.sqrt ((1 / 2 : Real) * frobSqC (rho1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * rho2 * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose)) =
        abs (a1 - b1) := by
      have h1R : (1 : Matrix (Fin 2) (Fin 2) Complex) * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose = 1 := by simp
      have h1L : (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose * (1 : Matrix (Fin 2) (Fin 2) Complex) = 1 := by simp
      have h1 := (hforU 1 h1R h1L).2.2.2.1
      have hn1 : (norm ((1 : Matrix (Fin 2) (Fin 2) Complex) 0 0)) ^ 2 = 1 := by simp
      rw [hn1] at h1
      have h1' : (1 / 2 : Real) * frobSqC (rho1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * rho2 * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose) =
          (a1 - b1) ^ 2 := by linarith
      rw [h1', Real.sqrt_sq_eq_abs]
    exact And.intro hforU hatt
  have hpart2 :
      let a0 : Real := 95103660 / 100000000
      let b0 : Real := 88079708 / 100000000
      let rho10 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a0 : Complex) else ((1 - a0 : Real) : Complex) else 0)
      let rho20 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (b0 : Complex) else ((1 - b0 : Real) : Complex) else 0)
      abs (a0 - b0) = 7023952 / 100000000 /\
      (0 : Real) < 7023952 / 100000000 /\
      forall (U : Matrix (Fin 2) (Fin 2) Complex),
        U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
        (7023952 / 100000000 : Real) <= Real.sqrt ((1 / 2 : Real) * frobSqC (rho10 - U * rho20 * U.conjTranspose)) := by
    intro a0 b0 rho10 rho20
    have hgap : abs (a0 - b0) = 7023952 / 100000000 := by dsimp only [a0, b0]; norm_num
    refine And.intro hgap (And.intro (by norm_num) ?_)
    intro U hUR hUL
    have hlb := ((hpart1 a0 b0 (by dsimp only [a0]; norm_num) (by dsimp only [b0]; norm_num)).1 U hUR hUL).2.2.2.2
    rw [hgap] at hlb
    exact hlb
  have hcpow_pos : forall (x : Real) (z : Complex), 0 < x ->
      ((x : Complex) ^ z) = Complex.exp ((Real.log x : Complex) * z) := by
    intro x z hx
    rw [Complex.cpow_def_of_ne_zero (Complex.ofReal_ne_zero.mpr hx.ne'), Complex.ofReal_log hx.le]
  have hpart4a : forall (q : Fin 2 -> Fin 2 -> Real),
      (forall i j, 0 < q i j) ->
      (q 0 0 / q 0 1 = q 1 0 / q 1 1 <-> q 0 0 * q 1 1 = q 0 1 * q 1 0) /\
      (Ne (q 0 0 * q 1 1) (q 0 1 * q 1 0) ->
        Ne (q 0 0 / q 0 1) (q 1 0 / q 1 1) /\
        Exists fun s : Real =>
          Ne ((((q 0 0 / q 0 1 : Real) : Complex) ^ (Complex.I * (s : Complex))))
             ((((q 1 0 / q 1 1 : Real) : Complex) ^ (Complex.I * (s : Complex))))) := by
    intro q hq
    have hiff : q 0 0 / q 0 1 = q 1 0 / q 1 1 <-> q 0 0 * q 1 1 = q 0 1 * q 1 0 := by
      rw [div_eq_div_iff (hq 0 1).ne' (hq 1 1).ne', mul_comm (q 1 0) (q 0 1)]
    refine And.intro hiff ?_
    intro hne
    have hrat_ne : Ne (q 0 0 / q 0 1) (q 1 0 / q 1 1) := fun h => hne (hiff.mp h)
    refine And.intro hrat_ne ?_
    have hr0 : 0 < q 0 0 / q 0 1 := div_pos (hq 0 0) (hq 0 1)
    have hr1 : 0 < q 1 0 / q 1 1 := div_pos (hq 1 0) (hq 1 1)
    have hlog_ne : Ne (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) 0 := by
      intro hsub
      have hlog_eq : Real.log (q 0 0 / q 0 1) = Real.log (q 1 0 / q 1 1) := sub_eq_zero.mp hsub
      have heq : q 0 0 / q 0 1 = q 1 0 / q 1 1 := by
        rw [<- Real.exp_log hr0, <- Real.exp_log hr1, hlog_eq]
      exact hrat_ne heq
    refine Exists.intro (Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1))) ?_
    intro hphase
    rw [hcpow_pos (q 0 0 / q 0 1) _ hr0, hcpow_pos (q 1 0 / q 1 1) _ hr1] at hphase
    have hdiv1 : Complex.exp ((Real.log (q 0 0 / q 0 1) : Complex) *
          (Complex.I * ((Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) : Real) : Complex))) /
        Complex.exp ((Real.log (q 1 0 / q 1 1) : Complex) *
          (Complex.I * ((Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) : Real) : Complex))) = 1 :=
      div_eq_one_iff_eq (Complex.exp_ne_zero _) |>.mpr hphase
    rw [<- Complex.exp_sub] at hdiv1
    have hexp_arg : (Real.log (q 0 0 / q 0 1) : Complex) *
          (Complex.I * ((Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) : Real) : Complex)) -
        (Real.log (q 1 0 / q 1 1) : Complex) *
          (Complex.I * ((Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) : Real) : Complex)) =
        (Real.pi : Complex) * Complex.I := by
      have hR : (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) *
          (Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1))) = Real.pi := by
        field_simp [hlog_ne]
      calc (Real.log (q 0 0 / q 0 1) : Complex) *
              (Complex.I * ((Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) : Real) : Complex)) -
            (Real.log (q 1 0 / q 1 1) : Complex) *
              (Complex.I * ((Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) : Real) : Complex))
          = ((((Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1)) *
              (Real.pi / (Real.log (q 0 0 / q 0 1) - Real.log (q 1 0 / q 1 1))) : Real)) : Complex) * Complex.I := by
              push_cast; ring
        _ = (Real.pi : Complex) * Complex.I := by rw [hR]
    rw [hexp_arg, Complex.exp_pi_mul_I] at hdiv1
    have hre := congrArg Complex.re hdiv1
    norm_num at hre
  have hpart4b :
      let q0 : Fin 2 -> Fin 2 -> Real := fun i j => if i = j then (4 / 10 : Real) else (1 / 10 : Real)
      (forall i j, 0 < q0 i j) /\
      Finset.sum Finset.univ (fun i : Fin 2 => Finset.sum Finset.univ (fun j : Fin 2 => q0 i j)) = 1 /\
      Ne (q0 0 0 * q0 1 1) (q0 0 1 * q0 1 0) /\
      Ne (q0 0 0 / q0 0 1) (q0 1 0 / q0 1 1) := by
    intro q0
    refine And.intro (fun i j => by fin_cases i <;> fin_cases j <;> dsimp only [q0] <;> norm_num) ?_
    refine And.intro (by simp [q0, Fin.sum_univ_two]; norm_num) ?_
    exact And.intro (by dsimp only [q0]; norm_num) (by dsimp only [q0]; norm_num)
  refine And.intro hpart1 (And.intro hpart2 (And.intro ?_ (And.intro hpart4a hpart4b)))
  intro I J alpha beta halpha hbeta p i i' j k s
  have hrat : p i j / p i k = beta j / beta k := by
    dsimp only [p]; exact mul_div_mul_left (beta j) (beta k) (halpha i).ne'
  have hrat' : p i' j / p i' k = beta j / beta k := by
    dsimp only [p]; exact mul_div_mul_left (beta j) (beta k) (halpha i').ne'
  have hpij : 0 < p i j := mul_pos (halpha i) (hbeta j)
  have hpik : 0 < p i k := mul_pos (halpha i) (hbeta k)
  have hbk : 0 < beta j / beta k := div_pos (hbeta j) (hbeta k)
  have hcpow_rat :
      (((p i j : Complex) ^ (Complex.I * (s : Complex))) / ((p i k : Complex) ^ (Complex.I * (s : Complex)))) =
        (((beta j / beta k : Real) : Complex) ^ (Complex.I * (s : Complex))) := by
    rw [hcpow_pos (p i j) _ hpij, hcpow_pos (p i k) _ hpik, hcpow_pos (beta j / beta k) _ hbk,
      <- Complex.exp_sub]
    congr 1
    have hlog : Real.log (p i j) - Real.log (p i k) = Real.log (beta j / beta k) := by
      rw [<- Real.log_div hpij.ne' hpik.ne', hrat]
    calc (Real.log (p i j) : Complex) * (Complex.I * (s : Complex)) -
          (Real.log (p i k) : Complex) * (Complex.I * (s : Complex))
        = (((Real.log (p i j) - Real.log (p i k) : Real) : Complex)) * (Complex.I * (s : Complex)) := by
            push_cast; ring
      _ = (Real.log (beta j / beta k) : Complex) * (Complex.I * (s : Complex)) := by rw [hlog]
  exact And.intro hrat (And.intro (by rw [hrat, hrat']) (And.intro (by rw [hrat]) hcpow_rat))

/-- **General Eigenbasis `2 x 2` Unitary Hilbert-Schmidt Distance Identity & Non-Commuting Strict Excess**:
Upgrades `two_by_two_unitary_min_trace_dist_ge_eig_gap_and_product_flow_invariance` from simultaneously
diagonal inputs to arbitrary Hermitian `2 x 2` states `rho1 = W1 diag(a1, 1 - a1) W1^H` and
`rho2 = W2 diag(a2, 1 - a2) W2^H` (`1/2 <= a1, a2`) with arbitrary unitaries `W1, W2, U`:
1. Setting `V = W1^H * U * W2`, `V` is unitary, `rho1 - U * rho2 * U^H = W1 * (D1 - V * D2 * V^H) * W1^H`,
   and unitary invariance of `frobSqC` yields the exact Hilbert-Schmidt identity
   `(1/2) * frobSqC (rho1 - U * rho2 * U^H) = (a1 - a2)^2 + (1 - ||V 0 0||^2) * (2 a1 - 1) * (2 a2 - 1)`;
2. The floor `(a1 - a2)^2 <= (1/2) * frobSqC (rho1 - U * rho2 * U^H)` holds for all unitaries, attains
   equality at `U = W1 * W2^H` (i.e. `V = 1`), and holds strictly (`> (a1 - a2)^2`) whenever
   `1/2 < a1`, `1/2 < a2`, and `||V 0 0||^2 < 1`;
3. Explicitly witnesses non-commuting eigenbases at `U = 1` via `W1 = 1` and the Hadamard unitary
   `W2 = (1 / sqrt 2) * [[1, 1], [1, -1]]`, giving `||V 0 0||^2 = 1/2 < 1`, `rho1 * rho2 != rho2 * rho1`,
   and exact excess `(1/2) * frobSqC (rho1 - rho2) = (a1 - a2)^2 + (1/2) * (2 a1 - 1) * (2 a2 - 1) > (a1 - a2)^2`. -/
theorem two_by_two_general_eigenbasis_unitary_distance :
    (forall (a1 a2 : Real), (1 / 2 : Real) <= a1 -> (1 / 2 : Real) <= a2 ->
      let D1 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a1 : Complex) else ((1 - a1 : Real) : Complex) else 0)
      let D2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a2 : Complex) else ((1 - a2 : Real) : Complex) else 0)
      forall (W1 W2 : Matrix (Fin 2) (Fin 2) Complex),
        W1 * W1.conjTranspose = 1 -> W1.conjTranspose * W1 = 1 ->
        W2 * W2.conjTranspose = 1 -> W2.conjTranspose * W2 = 1 ->
        let rho1 : Matrix (Fin 2) (Fin 2) Complex := W1 * D1 * W1.conjTranspose
        let rho2 : Matrix (Fin 2) (Fin 2) Complex := W2 * D2 * W2.conjTranspose
        (forall (U : Matrix (Fin 2) (Fin 2) Complex),
          U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
          let V : Matrix (Fin 2) (Fin 2) Complex := W1.conjTranspose * U * W2
          let Delta : Matrix (Fin 2) (Fin 2) Complex := rho1 - U * rho2 * U.conjTranspose
          let DeltaV : Matrix (Fin 2) (Fin 2) Complex := D1 - V * D2 * V.conjTranspose
          V * V.conjTranspose = 1 /\
          V.conjTranspose * V = 1 /\
          Delta = W1 * DeltaV * W1.conjTranspose /\
          frobSqC Delta = frobSqC DeltaV /\
          (1 / 2 : Real) * frobSqC DeltaV =
            (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) /\
          (1 / 2 : Real) * frobSqC Delta =
            (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) /\
          (a1 - a2) ^ 2 <= (1 / 2 : Real) * frobSqC Delta /\
          abs (a1 - a2) <= Real.sqrt ((1 / 2 : Real) * frobSqC Delta) /\
          ((1 / 2 : Real) < a1 -> (1 / 2 : Real) < a2 -> (norm (V 0 0)) ^ 2 < 1 ->
            (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC Delta /\
            abs (a1 - a2) < Real.sqrt ((1 / 2 : Real) * frobSqC Delta))) /\
        (let Ueq : Matrix (Fin 2) (Fin 2) Complex := W1 * W2.conjTranspose
         Ueq * Ueq.conjTranspose = 1 /\
         Ueq.conjTranspose * Ueq = 1 /\
         W1.conjTranspose * Ueq * W2 = 1 /\
         (1 / 2 : Real) * frobSqC (rho1 - Ueq * rho2 * Ueq.conjTranspose) = (a1 - a2) ^ 2 /\
         (1 / 2 : Real) * frobSqC (D1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * D2 *
           (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose) = (a1 - a2) ^ 2)) /\
    (forall (a1 a2 : Real), (1 / 2 : Real) < a1 -> (1 / 2 : Real) < a2 ->
      let D1 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a1 : Complex) else ((1 - a1 : Real) : Complex) else 0)
      let D2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a2 : Complex) else ((1 - a2 : Real) : Complex) else 0)
      let cH : Complex := ((1 / Real.sqrt 2 : Real) : Complex)
      let H2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = 1 /\ j = 1 then -cH else cH)
      let rho1 : Matrix (Fin 2) (Fin 2) Complex := D1
      let rho2 : Matrix (Fin 2) (Fin 2) Complex := H2 * D2 * H2.conjTranspose
      H2 * H2.conjTranspose = 1 /\
      H2.conjTranspose * H2 = 1 /\
      (norm (H2 0 0)) ^ 2 = (1 / 2 : Real) /\
      Ne (rho1 * rho2) (rho2 * rho1) /\
      (1 / 2 : Real) * frobSqC (rho1 - rho2) =
        (a1 - a2) ^ 2 + (1 / 2 : Real) * (2 * a1 - 1) * (2 * a2 - 1) /\
      (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC (rho1 - rho2)) := by
  have hmul_conj_norm : forall z : Complex, z * starRingEnd Complex z = (((norm z) ^ 2 : Real) : Complex) := by
    intro z; rw [Complex.mul_conj, Complex.sq_norm]
  have hfrob_tr : forall X : Matrix (Fin 2) (Fin 2) Complex,
      ((frobSqC X : Real) : Complex) = Matrix.trace (X * X.conjTranspose) := by
    intro X
    simp only [frobSqC, Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Fin.sum_univ_two, Complex.star_def]
    rw [hmul_conj_norm (X 0 0), hmul_conj_norm (X 0 1), hmul_conj_norm (X 1 0), hmul_conj_norm (X 1 1)]
    push_cast; ring
  have hfrob_unitary : forall (W A : Matrix (Fin 2) (Fin 2) Complex),
      W * W.conjTranspose = 1 -> W.conjTranspose * W = 1 ->
      frobSqC (W * A * W.conjTranspose) = frobSqC A := by
    intro W A _ hWL
    apply Complex.ofReal_injective
    rw [hfrob_tr, hfrob_tr]
    have hconj : (W * A * W.conjTranspose).conjTranspose = W * A.conjTranspose * W.conjTranspose := by
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    rw [hconj]
    calc Matrix.trace ((W * A * W.conjTranspose) * (W * A.conjTranspose * W.conjTranspose))
        = Matrix.trace (W * (A * (W.conjTranspose * W) * A.conjTranspose * W.conjTranspose)) := by
            simp [Matrix.mul_assoc]
      _ = Matrix.trace ((A * (W.conjTranspose * W) * A.conjTranspose * W.conjTranspose) * W) :=
            Matrix.trace_mul_comm _ _
      _ = Matrix.trace (A * (W.conjTranspose * W) * A.conjTranspose * (W.conjTranspose * W)) := by
            simp [Matrix.mul_assoc]
      _ = Matrix.trace (A * A.conjTranspose) := by rw [hWL, mul_one, mul_one]
  have hmain : forall (a1 a2 : Real), (1 / 2 : Real) <= a1 -> (1 / 2 : Real) <= a2 ->
      let D1 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a1 : Complex) else ((1 - a1 : Real) : Complex) else 0)
      let D2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a2 : Complex) else ((1 - a2 : Real) : Complex) else 0)
      forall (W1 W2 : Matrix (Fin 2) (Fin 2) Complex),
        W1 * W1.conjTranspose = 1 -> W1.conjTranspose * W1 = 1 ->
        W2 * W2.conjTranspose = 1 -> W2.conjTranspose * W2 = 1 ->
        let rho1 : Matrix (Fin 2) (Fin 2) Complex := W1 * D1 * W1.conjTranspose
        let rho2 : Matrix (Fin 2) (Fin 2) Complex := W2 * D2 * W2.conjTranspose
        (forall (U : Matrix (Fin 2) (Fin 2) Complex),
          U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
          let V : Matrix (Fin 2) (Fin 2) Complex := W1.conjTranspose * U * W2
          let Delta : Matrix (Fin 2) (Fin 2) Complex := rho1 - U * rho2 * U.conjTranspose
          let DeltaV : Matrix (Fin 2) (Fin 2) Complex := D1 - V * D2 * V.conjTranspose
          V * V.conjTranspose = 1 /\
          V.conjTranspose * V = 1 /\
          Delta = W1 * DeltaV * W1.conjTranspose /\
          frobSqC Delta = frobSqC DeltaV /\
          (1 / 2 : Real) * frobSqC DeltaV =
            (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) /\
          (1 / 2 : Real) * frobSqC Delta =
            (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) /\
          (a1 - a2) ^ 2 <= (1 / 2 : Real) * frobSqC Delta /\
          abs (a1 - a2) <= Real.sqrt ((1 / 2 : Real) * frobSqC Delta) /\
          ((1 / 2 : Real) < a1 -> (1 / 2 : Real) < a2 -> (norm (V 0 0)) ^ 2 < 1 ->
            (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC Delta /\
            abs (a1 - a2) < Real.sqrt ((1 / 2 : Real) * frobSqC Delta))) /\
        (let Ueq : Matrix (Fin 2) (Fin 2) Complex := W1 * W2.conjTranspose
         Ueq * Ueq.conjTranspose = 1 /\
         Ueq.conjTranspose * Ueq = 1 /\
         W1.conjTranspose * Ueq * W2 = 1 /\
         (1 / 2 : Real) * frobSqC (rho1 - Ueq * rho2 * Ueq.conjTranspose) = (a1 - a2) ^ 2 /\
         (1 / 2 : Real) * frobSqC (D1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * D2 *
           (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose) = (a1 - a2) ^ 2) := by
    intro a1 a2 ha1 ha2 D1 D2 W1 W2 hW1R hW1L hW2R hW2L rho1 rho2
    have hbase := (two_by_two_unitary_min_trace_dist_ge_eig_gap_and_product_flow_invariance.{0, 0}.1 a1 a2 ha1 ha2)
    have hforU : forall (U : Matrix (Fin 2) (Fin 2) Complex),
        U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
        let V : Matrix (Fin 2) (Fin 2) Complex := W1.conjTranspose * U * W2
        let Delta : Matrix (Fin 2) (Fin 2) Complex := rho1 - U * rho2 * U.conjTranspose
        let DeltaV : Matrix (Fin 2) (Fin 2) Complex := D1 - V * D2 * V.conjTranspose
        V * V.conjTranspose = 1 /\
        V.conjTranspose * V = 1 /\
        Delta = W1 * DeltaV * W1.conjTranspose /\
        frobSqC Delta = frobSqC DeltaV /\
        (1 / 2 : Real) * frobSqC DeltaV =
          (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) /\
        (1 / 2 : Real) * frobSqC Delta =
          (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) /\
        (a1 - a2) ^ 2 <= (1 / 2 : Real) * frobSqC Delta /\
        abs (a1 - a2) <= Real.sqrt ((1 / 2 : Real) * frobSqC Delta) /\
        ((1 / 2 : Real) < a1 -> (1 / 2 : Real) < a2 -> (norm (V 0 0)) ^ 2 < 1 ->
          (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC Delta /\
          abs (a1 - a2) < Real.sqrt ((1 / 2 : Real) * frobSqC Delta)) := by
      intro U hUR hUL V Delta DeltaV
      have hVh : V.conjTranspose = W2.conjTranspose * U.conjTranspose * W1 := by
        dsimp only [V]
        rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
      have hVR : V * V.conjTranspose = 1 := by
        rw [hVh]
        dsimp only [V]
        calc (W1.conjTranspose * U * W2) * (W2.conjTranspose * U.conjTranspose * W1)
            = W1.conjTranspose * (U * (W2 * W2.conjTranspose) * U.conjTranspose) * W1 := by
                simp [Matrix.mul_assoc]
          _ = W1.conjTranspose * (U * U.conjTranspose) * W1 := by rw [hW2R, mul_one]
          _ = W1.conjTranspose * W1 := by rw [hUR, mul_one]
          _ = 1 := hW1L
      have hVL : V.conjTranspose * V = 1 := by
        rw [hVh]
        dsimp only [V]
        calc (W2.conjTranspose * U.conjTranspose * W1) * (W1.conjTranspose * U * W2)
            = W2.conjTranspose * (U.conjTranspose * (W1 * W1.conjTranspose) * U) * W2 := by
                simp [Matrix.mul_assoc]
          _ = W2.conjTranspose * (U.conjTranspose * U) * W2 := by rw [hW1R, mul_one]
          _ = W2.conjTranspose * W2 := by rw [hUL, mul_one]
          _ = 1 := hW2L
      have hDelta_eq : Delta = W1 * DeltaV * W1.conjTranspose := by
        dsimp only [Delta, DeltaV, rho1, rho2]
        rw [Matrix.mul_sub, Matrix.sub_mul]
        congr 1
        rw [hVh]
        dsimp only [V]
        calc U * (W2 * D2 * W2.conjTranspose) * U.conjTranspose
            = (1 : Matrix (Fin 2) (Fin 2) Complex) * U * W2 * D2 * W2.conjTranspose * U.conjTranspose *
                (1 : Matrix (Fin 2) (Fin 2) Complex) := by simp [Matrix.mul_assoc]
          _ = (W1 * W1.conjTranspose) * U * W2 * D2 * W2.conjTranspose * U.conjTranspose *
                (W1 * W1.conjTranspose) := by rw [hW1R]
          _ = W1 * (W1.conjTranspose * U * W2 * D2 * (W2.conjTranspose * U.conjTranspose * W1)) *
                W1.conjTranspose := by simp [Matrix.mul_assoc]
      have hfrob_eq : frobSqC Delta = frobSqC DeltaV := by
        rw [hDelta_eq]; exact hfrob_unitary W1 DeltaV hW1R hW1L
      have hVres := hbase.1 V hVR hVL
      have hidV : (1 / 2 : Real) * frobSqC DeltaV =
          (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) := hVres.2.2.2.1
      have hidD : (1 / 2 : Real) * frobSqC Delta =
          (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) := by
        rw [hfrob_eq]; exact hidV
      have hdist : abs (a1 - a2) <= Real.sqrt ((1 / 2 : Real) * frobSqC Delta) := by
        rw [hfrob_eq]; exact hVres.2.2.2.2
      have hsq_le : (a1 - a2) ^ 2 <= (1 / 2 : Real) * frobSqC Delta := by
        have hV00_le : (norm (V 0 0)) ^ 2 <= 1 := by
          have h00 := congrFun (congrFun hVR 0) 0
          simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two, hmul_conj_norm] at h00
          have h00R : (norm (V 0 0)) ^ 2 + (norm (V 0 1)) ^ 2 = 1 :=
            Complex.ofReal_injective (by simpa using h00)
          linarith [sq_nonneg (norm (V 0 1))]
        rw [hidD]
        have hterm : 0 <= (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) := by
          have h1 : 0 <= 1 - (norm (V 0 0)) ^ 2 := by linarith
          have h2 : 0 <= 2 * a1 - 1 := by linarith
          have h3 : 0 <= 2 * a2 - 1 := by linarith
          positivity
        linarith
      have hstrict : (1 / 2 : Real) < a1 -> (1 / 2 : Real) < a2 -> (norm (V 0 0)) ^ 2 < 1 ->
          (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC Delta /\
          abs (a1 - a2) < Real.sqrt ((1 / 2 : Real) * frobSqC Delta) := by
        intro ha1s ha2s hV00s
        have hexcess : 0 < (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) := by
          have h1 : 0 < 1 - (norm (V 0 0)) ^ 2 := by linarith
          have h2 : 0 < 2 * a1 - 1 := by linarith
          have h3 : 0 < 2 * a2 - 1 := by linarith
          positivity
        have hsq_lt : (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC Delta := by linarith
        have hdist_lt : abs (a1 - a2) < Real.sqrt ((1 / 2 : Real) * frobSqC Delta) := by
          rw [<- Real.sqrt_sq_eq_abs (a1 - a2)]
          exact Real.sqrt_lt_sqrt (sq_nonneg (a1 - a2)) hsq_lt
        exact And.intro hsq_lt hdist_lt
      exact And.intro hVR (And.intro hVL (And.intro hDelta_eq (And.intro hfrob_eq
        (And.intro hidV (And.intro hidD (And.intro hsq_le (And.intro hdist hstrict)))))))
    refine And.intro hforU ?_
    intro Ueq
    have hUeq_h : Ueq.conjTranspose = W2 * W1.conjTranspose := by
      dsimp only [Ueq]; rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
    have hUeqR : Ueq * Ueq.conjTranspose = 1 := by
      rw [hUeq_h]; dsimp only [Ueq]
      calc (W1 * W2.conjTranspose) * (W2 * W1.conjTranspose)
          = W1 * (W2.conjTranspose * W2) * W1.conjTranspose := by simp [Matrix.mul_assoc]
        _ = W1 * W1.conjTranspose := by rw [hW2L, mul_one]
        _ = 1 := hW1R
    have hUeqL : Ueq.conjTranspose * Ueq = 1 := by
      rw [hUeq_h]; dsimp only [Ueq]
      calc (W2 * W1.conjTranspose) * (W1 * W2.conjTranspose)
          = W2 * (W1.conjTranspose * W1) * W2.conjTranspose := by simp [Matrix.mul_assoc]
        _ = W2 * W2.conjTranspose := by rw [hW1L, mul_one]
        _ = 1 := hW2R
    have hVeq : W1.conjTranspose * Ueq * W2 = 1 := by
      dsimp only [Ueq]
      calc W1.conjTranspose * (W1 * W2.conjTranspose) * W2
          = (W1.conjTranspose * W1) * (W2.conjTranspose * W2) := by simp [Matrix.mul_assoc]
        _ = 1 := by rw [hW1L, hW2L, mul_one]
    have hres_eq := hforU Ueq hUeqR hUeqL
    have hid_eq := hres_eq.2.2.2.2.2.1
    rw [hVeq] at hid_eq
    have hn1 : (norm ((1 : Matrix (Fin 2) (Fin 2) Complex) 0 0)) ^ 2 = 1 := by simp
    rw [hn1] at hid_eq
    have heqD : (1 / 2 : Real) * frobSqC (rho1 - Ueq * rho2 * Ueq.conjTranspose) = (a1 - a2) ^ 2 := by
      linarith
    have heqV : (1 / 2 : Real) * frobSqC (D1 - (1 : Matrix (Fin 2) (Fin 2) Complex) * D2 *
        (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose) = (a1 - a2) ^ 2 := by
      have h1R : (1 : Matrix (Fin 2) (Fin 2) Complex) * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose = 1 := by simp
      have h1L : (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose * (1 : Matrix (Fin 2) (Fin 2) Complex) = 1 := by simp
      have h1 := (hbase.1 1 h1R h1L).2.2.2.1
      rw [hn1] at h1
      linarith
    exact And.intro hUeqR (And.intro hUeqL (And.intro hVeq (And.intro heqD heqV)))
  refine And.intro hmain ?_
  intro a1 a2 ha1s ha2s D1 D2 cH H2 rho1 rho2
  have hrt2_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hrt2_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hcH_sq : cH * cH = ((1 / 2 : Real) : Complex) := by
    dsimp only [cH]
    rw [<- Complex.ofReal_mul]
    congr 1
    field_simp [hrt2_pos.ne']
    rw [hrt2_sq]
  have hH2_herm : H2.conjTranspose = H2 := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [H2, cH, Matrix.conjTranspose_apply]
  have hH2_sq : H2 * H2 = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [H2, Matrix.mul_apply, hcH_sq]
    norm_num
  have hH2R : H2 * H2.conjTranspose = 1 := by rw [hH2_herm, hH2_sq]
  have hH2L : H2.conjTranspose * H2 = 1 := by rw [hH2_herm, hH2_sq]
  have hH2_00 : (norm (H2 0 0)) ^ 2 = (1 / 2 : Real) := by
    change (norm cH) ^ 2 = 1 / 2
    dsimp only [cH]
    rw [Complex.norm_real, Real.norm_of_nonneg (by positivity), div_pow, one_pow, hrt2_sq]
  have hnoncomm : Ne (rho1 * rho2) (rho2 * rho1) := by
    intro hcomm
    have h01 := congrFun (congrFun hcomm 0) 1
    have hre := congrArg Complex.re h01
    have hr2_01 : rho2 0 1 = (((2 * a2 - 1) / 2 : Real) : Complex) := by
      dsimp only [rho2]; rw [hH2_herm]
      simp only [H2, D2, Matrix.mul_apply, Matrix.of_apply, Fin.sum_univ_two]
      have h1 : (a2 : Complex) * (cH * cH) + -(((1 - a2 : Real) : Complex) * (cH * cH)) =
          (((2 * a2 - 1) / 2 : Real) : Complex) := by
        rw [hcH_sq]; push_cast; ring
      simpa [mul_assoc, mul_left_comm, mul_comm] using h1
    have hlhs : (rho1 * rho2) 0 1 = (a1 : Complex) * (((2 * a2 - 1) / 2 : Real) : Complex) := by
      dsimp only [rho1]
      simp [D1, Matrix.mul_apply, hr2_01]
    have hrhs : (rho2 * rho1) 0 1 = (((2 * a2 - 1) / 2 : Real) : Complex) * ((1 - a1 : Real) : Complex) := by
      dsimp only [rho1]
      simp [D1, Matrix.mul_apply, hr2_01]
    rw [hlhs, hrhs] at hre
    simp only [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero] at hre
    nlinarith
  have h1R : (1 : Matrix (Fin 2) (Fin 2) Complex) * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose = 1 := by simp
  have h1L : (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose * (1 : Matrix (Fin 2) (Fin 2) Complex) = 1 := by simp
  have hinst := (hmain a1 a2 ha1s.le ha2s.le 1 H2 h1R h1L hH2R hH2L).1 1 h1R h1L
  have hrho1_eq : (1 : Matrix (Fin 2) (Fin 2) Complex) * D1 * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose = rho1 := by
    simp [rho1]
  have hrho2_eq : (1 : Matrix (Fin 2) (Fin 2) Complex) * rho2 * (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose = rho2 := by
    simp
  have hV_eq : (1 : Matrix (Fin 2) (Fin 2) Complex).conjTranspose * 1 * H2 = H2 := by simp
  have hexact : (1 / 2 : Real) * frobSqC (rho1 - rho2) =
      (a1 - a2) ^ 2 + (1 / 2 : Real) * (2 * a1 - 1) * (2 * a2 - 1) := by
    have h := hinst.2.2.2.2.2.1
    rw [hrho1_eq, hrho2_eq, hV_eq, hH2_00] at h
    linarith
  have hstrict : (a1 - a2) ^ 2 < (1 / 2 : Real) * frobSqC (rho1 - rho2) := by
    have h := (hinst.2.2.2.2.2.2.2.2 ha1s ha2s (by rw [hV_eq, hH2_00]; norm_num)).1
    rw [hrho1_eq, hrho2_eq] at h
    exact h
  exact And.intro hH2R (And.intro hH2L (And.intro hH2_00 (And.intro hnoncomm (And.intro hexact hstrict))))

/-- **Orthogonal-Diagonal Petz Recovery Non-Universal Lower-Bound Counterexample**:
Constructs an explicit valid `d_c = 3`, `k = 2` (`k_r = 1`), `lamMin = p = 1 / 2` orthogonal-diagonal
channel `m_0 = (4/5, 1/2, 1/5)`, `m_1 = (1/5, 1/2, 4/5)` where:
1. All entries are strictly positive, every column sums to `1`, and every row mean equals `p = 1/2`;
2. The Knill-Laflamme squared error is `eps_KL^2 = 9 / 25` and the universal upper bound is
   `UB = eps_KL^2 / (3 * (1/2)) = 6 / 25`;
3. The exact Petz infidelity is `1 - F_Petz = (22 - 6 * sqrt 10) / 45 > 0`, which satisfies
   `1 - F_Petz < (1 / 3) * UB = 2 / 25` and `(1 - F_Petz) / UB < 1 / 3` (via `92^2 = 8464 < 9000`),
   proving that no universal `>= (1 / 3) * UB` lower bound holds for orthogonal-diagonal channels
   (complementing the near-saturation upper-bound witness in `petz_infidelity_sharp_dcode_bound`). -/
theorem petz_orthogonal_diagonal_nonuniversal_lower_bound_counterexample :
    let m : Fin 2 -> Fin 3 -> Real := fun a j =>
      if a = 0 then (if j = 0 then (4 / 5 : Real) else if j = 1 then (1 / 2 : Real) else (1 / 5 : Real))
      else (if j = 0 then (1 / 5 : Real) else if j = 1 then (1 / 2 : Real) else (4 / 5 : Real))
    let p : Real := 1 / 2
    let c : Fin 2 -> Real := fun a => (Finset.sum Finset.univ (fun j : Fin 3 => m a j)) / 3
    let sbar : Fin 2 -> Real := fun a => (Finset.sum Finset.univ (fun j : Fin 3 => Real.sqrt (m a j))) / 3
    let fPetz : Real := Finset.sum Finset.univ (fun a : Fin 2 => (sbar a) ^ 2)
    let epsKLSq : Real :=
      Finset.sum Finset.univ (fun a : Fin 2 =>
        Finset.sum Finset.univ (fun j : Fin 3 => (m a j - c a) ^ 2))
    let ub : Real := epsKLSq / (3 * p)
    (forall a j, 0 < m a j) /\
    (forall j, Finset.sum Finset.univ (fun a : Fin 2 => m a j) = 1) /\
    (forall a, c a = p) /\
    epsKLSq = 9 / 25 /\
    ub = 6 / 25 /\
    1 - fPetz = (22 - 6 * Real.sqrt 10) / 45 /\
    0 < 1 - fPetz /\
    1 - fPetz <= ub /\
    1 - fPetz < (1 / 3 : Real) * ub /\
    (1 - fPetz) / ub < 1 / 3 := by
  intro m p c sbar fPetz epsKLSq ub
  have hm_pos : forall a j, 0 < m a j := by
    intro a j; fin_cases a <;> fin_cases j <;> dsimp only [m] <;> norm_num
  have hcol : forall j, Finset.sum Finset.univ (fun a : Fin 2 => m a j) = 1 := by
    intro j; fin_cases j <;> simp [m, Fin.sum_univ_two] <;> norm_num
  have hc : forall a, c a = p := by
    intro a; fin_cases a <;> simp [c, m, p, Fin.sum_univ_three] <;> norm_num
  have heps : epsKLSq = 9 / 25 := by
    dsimp only [epsKLSq]
    simp only [Fin.sum_univ_two, Fin.sum_univ_three, hc]
    dsimp only [m, p]
    norm_num
  have hub : ub = 6 / 25 := by
    dsimp only [ub, p]; rw [heps]; norm_num
  have hrt45 : Real.sqrt (4 / 5 : Real) = 2 * Real.sqrt (1 / 5 : Real) := by
    rw [show (4 / 5 : Real) = 4 * (1 / 5 : Real) by norm_num, Real.sqrt_mul (by norm_num),
      show Real.sqrt 4 = 2 by rw [show (4 : Real) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
  have hrt10_prod : Real.sqrt (1 / 5 : Real) * Real.sqrt (1 / 2 : Real) = Real.sqrt 10 / 10 := by
    rw [<- Real.sqrt_mul (by norm_num), show (1 / 5 : Real) * (1 / 2 : Real) = 10 * (1 / 10 : Real) ^ 2 by norm_num,
      Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]
    ring
  have hsbar0 : sbar 0 = Real.sqrt (1 / 5 : Real) + Real.sqrt (1 / 2 : Real) / 3 := by
    dsimp only [sbar]
    simp only [Fin.sum_univ_three]
    dsimp only [m]
    simp only [ite_true, Fin.isValue]
    have h01 : Ne (1 : Fin 3) 0 := by decide
    have h02 : Ne (2 : Fin 3) 0 := by decide
    have h12 : Ne (2 : Fin 3) 1 := by decide
    simp only [h01, h02, h12, ite_false]
    rw [hrt45]; ring
  have hsbar1 : sbar 1 = Real.sqrt (1 / 5 : Real) + Real.sqrt (1 / 2 : Real) / 3 := by
    dsimp only [sbar]
    simp only [Fin.sum_univ_three]
    dsimp only [m]
    have ha : Ne (1 : Fin 2) 0 := by decide
    have h01 : Ne (1 : Fin 3) 0 := by decide
    have h02 : Ne (2 : Fin 3) 0 := by decide
    have h12 : Ne (2 : Fin 3) 1 := by decide
    simp only [ha, h01, h02, h12, ite_false, ite_true]
    rw [hrt45]; ring
  have hsq_sbar : (Real.sqrt (1 / 5 : Real) + Real.sqrt (1 / 2 : Real) / 3) ^ 2 =
      (23 + 6 * Real.sqrt 10) / 90 := by
    have h5 : Real.sqrt (1 / 5 : Real) ^ 2 = 1 / 5 := Real.sq_sqrt (by norm_num)
    have h2 : Real.sqrt (1 / 2 : Real) ^ 2 = 1 / 2 := Real.sq_sqrt (by norm_num)
    calc (Real.sqrt (1 / 5 : Real) + Real.sqrt (1 / 2 : Real) / 3) ^ 2
        = Real.sqrt (1 / 5 : Real) ^ 2 + (2 / 3 : Real) * (Real.sqrt (1 / 5 : Real) * Real.sqrt (1 / 2 : Real)) +
            Real.sqrt (1 / 2 : Real) ^ 2 / 9 := by ring
      _ = 1 / 5 + (2 / 3 : Real) * (Real.sqrt 10 / 10) + (1 / 2) / 9 := by rw [h5, h2, hrt10_prod]
      _ = (23 + 6 * Real.sqrt 10) / 90 := by ring
  have hfPetz : fPetz = (23 + 6 * Real.sqrt 10) / 45 := by
    dsimp only [fPetz]
    rw [Fin.sum_univ_two, hsbar0, hsbar1, hsq_sbar]
    ring
  have hinf : 1 - fPetz = (22 - 6 * Real.sqrt 10) / 45 := by
    rw [hfPetz]; ring
  have hsq10 : Real.sqrt 10 ^ 2 = 10 := Real.sq_sqrt (by norm_num)
  have hnn10 : 0 <= Real.sqrt 10 := Real.sqrt_nonneg 10
  have hinf_pos : 0 < 1 - fPetz := by
    rw [hinf]
    have hlt : 6 * Real.sqrt 10 < 22 := by nlinarith
    linarith
  have hinf_lt_third : 1 - fPetz < (1 / 3 : Real) * ub := by
    rw [hinf, hub]
    have hgt : 92 < 30 * Real.sqrt 10 := by nlinarith
    linarith
  have hinf_le_ub : 1 - fPetz <= ub := by
    rw [hub] at hinf_lt_third; rw [hub]; linarith
  have hratio_lt : (1 - fPetz) / ub < 1 / 3 := by
    rw [hub] at hinf_lt_third; rw [hub]; linarith
  exact And.intro hm_pos (And.intro hcol (And.intro hc (And.intro heps
    (And.intro hub (And.intro hinf (And.intro hinf_pos (And.intro hinf_le_ub
      (And.intro hinf_lt_third hratio_lt))))))))

/-- **`2 x 2` Minimizing Unitary `U(1)^2` Torus & Unique Conjugated Density Matrix**:
Builds on `two_by_two_general_eigenbasis_unitary_distance` for Hermitian `2 x 2` states
`rho_i = W_i * diag(a_i, 1 - a_i) * W_i^H` (`1 / 2 < a1, a2`, unitaries `W1, W2`):
1. For EVERY phase pair `(alpha, beta) : Real x Real`, the `U(1)^2` torus member
   `Utor alpha beta := W1 * diag(exp(i alpha), exp(i beta)) * W2^H` is unitary, satisfies
   `V = W1^H * Utor alpha beta * W2 = diag(exp(i alpha), exp(i beta))` with `norm (V 0 0)^2 = 1`,
   attains the exact minimum `(1 / 2) * frobSqC (rho1 - Utor alpha beta * rho2 * (Utor alpha beta)^H) = (a1 - a2)^2`,
   and yields the completely phase-independent conjugated state
   `Utor alpha beta * rho2 * (Utor alpha beta)^H = W1 * diag(a2, 1 - a2) * W1^H`;
2. Conversely, ANY unitary `U` attaining the minimum `(a1 - a2)^2` forces `norm (V 0 0)^2 = 1`,
   `V 0 1 = 0`, `V 1 0 = 0`, `norm (V 1 1)^2 = 1`, and the unique conjugated state
   `U * rho2 * U^H = W1 * diag(a2, 1 - a2) * W1^H`;
3. Distinct phases yield distinct minimizing unitaries:
   `Utor a b = Utor a' b' <-> exp(i a) = exp(i a') /\ exp(i b) = exp(i b')`, witnessed concretely
   by `alpha = Real.pi != 0` (`Utor Real.pi 0 != Utor 0 0`) and every `alpha in (0, 2 * pi)`
   (`Utor alpha 0 != Utor 0 0`). -/
theorem two_by_two_minimizing_unitary_torus_and_unique_conjugated_state
    (a1 a2 : Real) (ha1 : (1 / 2 : Real) < a1) (ha2 : (1 / 2 : Real) < a2)
    (W1 W2 : Matrix (Fin 2) (Fin 2) Complex)
    (hW1R : W1 * W1.conjTranspose = 1) (hW1L : W1.conjTranspose * W1 = 1)
    (hW2R : W2 * W2.conjTranspose = 1) (hW2L : W2.conjTranspose * W2 = 1) :
    let D1 : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a1 : Complex) else ((1 - a1 : Real) : Complex) else 0)
    let D2 : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j : Fin 2 => if i = j then if i = 0 then (a2 : Complex) else ((1 - a2 : Real) : Complex) else 0)
    let rho1 : Matrix (Fin 2) (Fin 2) Complex := W1 * D1 * W1.conjTranspose
    let rho2 : Matrix (Fin 2) (Fin 2) Complex := W2 * D2 * W2.conjTranspose
    let P : Real -> Real -> Matrix (Fin 2) (Fin 2) Complex := fun alpha beta =>
      Matrix.of (fun i j : Fin 2 =>
        if i = j then if i = 0 then Complex.exp (Complex.I * (alpha : Complex))
          else Complex.exp (Complex.I * (beta : Complex)) else 0)
    let Utor : Real -> Real -> Matrix (Fin 2) (Fin 2) Complex := fun alpha beta =>
      W1 * P alpha beta * W2.conjTranspose
    (forall alpha beta : Real,
      Utor alpha beta * (Utor alpha beta).conjTranspose = 1 /\
      (Utor alpha beta).conjTranspose * Utor alpha beta = 1 /\
      W1.conjTranspose * Utor alpha beta * W2 = P alpha beta /\
      (norm ((W1.conjTranspose * Utor alpha beta * W2) 0 0)) ^ 2 = 1 /\
      (1 / 2 : Real) * frobSqC (rho1 - Utor alpha beta * rho2 * (Utor alpha beta).conjTranspose) = (a1 - a2) ^ 2 /\
      Utor alpha beta * rho2 * (Utor alpha beta).conjTranspose = W1 * D2 * W1.conjTranspose) /\
    (forall U : Matrix (Fin 2) (Fin 2) Complex,
      U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
      (1 / 2 : Real) * frobSqC (rho1 - U * rho2 * U.conjTranspose) = (a1 - a2) ^ 2 ->
      let V : Matrix (Fin 2) (Fin 2) Complex := W1.conjTranspose * U * W2
      (norm (V 0 0)) ^ 2 = 1 /\ V 0 1 = 0 /\ V 1 0 = 0 /\ (norm (V 1 1)) ^ 2 = 1 /\
      U * rho2 * U.conjTranspose = W1 * D2 * W1.conjTranspose) /\
    ((forall a b a' b' : Real,
        Utor a b = Utor a' b' <->
          Complex.exp (Complex.I * (a : Complex)) = Complex.exp (Complex.I * (a' : Complex)) /\
          Complex.exp (Complex.I * (b : Complex)) = Complex.exp (Complex.I * (b' : Complex))) /\
     (Ne Real.pi 0 /\ Ne (Utor Real.pi 0) (Utor 0 0)) /\
     (forall alpha : Real, 0 < alpha -> alpha < 2 * Real.pi -> Ne (Utor alpha 0) (Utor 0 0))) := by
  intro D1 D2 rho1 rho2 P Utor
  have hgen := (two_by_two_general_eigenbasis_unitary_distance.1 a1 a2 ha1.le ha2.le W1 W2 hW1R hW1L hW2R hW2L).1
  have hmul_conj_norm : forall z : Complex, z * (starRingEnd Complex) z = ((norm z) ^ 2 : Real) := fun z => by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
  have hconj_mul_norm : forall z : Complex, (starRingEnd Complex) z * z = ((norm z) ^ 2 : Real) := fun z => by
    rw [mul_comm]; exact hmul_conj_norm z
  have hnorm_exp : forall t : Real, norm (Complex.exp (Complex.I * (t : Complex))) = 1 := fun t => by
    rw [mul_comm]; exact Complex.norm_exp_ofReal_mul_I t
  have hexp_mul_conj : forall t : Real,
      Complex.exp (Complex.I * (t : Complex)) * (starRingEnd Complex) (Complex.exp (Complex.I * (t : Complex))) = 1 := fun t => by
    rw [hmul_conj_norm, hnorm_exp t]; norm_num
  have hconj_mul_exp : forall t : Real,
      (starRingEnd Complex) (Complex.exp (Complex.I * (t : Complex))) * Complex.exp (Complex.I * (t : Complex)) = 1 := fun t => by
    rw [mul_comm]; exact hexp_mul_conj t
  have hPR : forall alpha beta : Real, P alpha beta * (P alpha beta).conjTranspose = 1 := fun alpha beta => by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [P, Matrix.mul_apply, Matrix.conjTranspose_apply]
    { exact hexp_mul_conj alpha }
    { exact hexp_mul_conj beta }
  have hPL : forall alpha beta : Real, (P alpha beta).conjTranspose * P alpha beta = 1 := fun alpha beta => by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [P, Matrix.mul_apply, Matrix.conjTranspose_apply]
    { exact hconj_mul_exp alpha }
    { exact hconj_mul_exp beta }
  have hPD2 : forall alpha beta : Real, P alpha beta * D2 * (P alpha beta).conjTranspose = D2 := fun alpha beta => by
    ext i j
    fin_cases i <;> fin_cases j
    { simp [P, D2, Matrix.mul_apply, Matrix.conjTranspose_apply]
      calc Complex.exp (Complex.I * (alpha : Complex)) * (a2 : Complex) *
              (starRingEnd Complex) (Complex.exp (Complex.I * (alpha : Complex)))
          = (Complex.exp (Complex.I * (alpha : Complex)) *
              (starRingEnd Complex) (Complex.exp (Complex.I * (alpha : Complex)))) * (a2 : Complex) := by ring
        _ = (a2 : Complex) := by rw [hexp_mul_conj, one_mul] }
    { simp [P, D2, Matrix.mul_apply, Matrix.conjTranspose_apply] }
    { simp [P, D2, Matrix.mul_apply, Matrix.conjTranspose_apply] }
    { simp [P, D2, Matrix.mul_apply, Matrix.conjTranspose_apply]
      calc Complex.exp (Complex.I * (beta : Complex)) * (1 - (a2 : Complex)) *
              (starRingEnd Complex) (Complex.exp (Complex.I * (beta : Complex)))
          = (Complex.exp (Complex.I * (beta : Complex)) *
              (starRingEnd Complex) (Complex.exp (Complex.I * (beta : Complex)))) * (1 - (a2 : Complex)) := by ring
        _ = 1 - (a2 : Complex) := by rw [hexp_mul_conj, one_mul] }
  have hpart1 : forall alpha beta : Real,
      Utor alpha beta * (Utor alpha beta).conjTranspose = 1 /\
      (Utor alpha beta).conjTranspose * Utor alpha beta = 1 /\
      W1.conjTranspose * Utor alpha beta * W2 = P alpha beta /\
      (norm ((W1.conjTranspose * Utor alpha beta * W2) 0 0)) ^ 2 = 1 /\
      (1 / 2 : Real) * frobSqC (rho1 - Utor alpha beta * rho2 * (Utor alpha beta).conjTranspose) = (a1 - a2) ^ 2 /\
      Utor alpha beta * rho2 * (Utor alpha beta).conjTranspose = W1 * D2 * W1.conjTranspose := by
    intro alpha beta
    have hUh : (Utor alpha beta).conjTranspose = W2 * (P alpha beta).conjTranspose * W1.conjTranspose := by
      dsimp only [Utor]
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    have hUR : Utor alpha beta * (Utor alpha beta).conjTranspose = 1 := by
      rw [hUh]; dsimp only [Utor]
      calc (W1 * P alpha beta * W2.conjTranspose) * (W2 * (P alpha beta).conjTranspose * W1.conjTranspose)
          = W1 * (P alpha beta * (W2.conjTranspose * W2) * (P alpha beta).conjTranspose) * W1.conjTranspose := by
              simp [Matrix.mul_assoc]
        _ = W1 * (P alpha beta * (P alpha beta).conjTranspose) * W1.conjTranspose := by rw [hW2L, mul_one]
        _ = W1 * W1.conjTranspose := by rw [hPR alpha beta, mul_one]
        _ = 1 := hW1R
    have hUL : (Utor alpha beta).conjTranspose * Utor alpha beta = 1 := by
      rw [hUh]; dsimp only [Utor]
      calc (W2 * (P alpha beta).conjTranspose * W1.conjTranspose) * (W1 * P alpha beta * W2.conjTranspose)
          = W2 * ((P alpha beta).conjTranspose * (W1.conjTranspose * W1) * P alpha beta) * W2.conjTranspose := by
              simp [Matrix.mul_assoc]
        _ = W2 * ((P alpha beta).conjTranspose * P alpha beta) * W2.conjTranspose := by rw [hW1L, mul_one]
        _ = W2 * W2.conjTranspose := by rw [hPL alpha beta, mul_one]
        _ = 1 := hW2R
    have hV : W1.conjTranspose * Utor alpha beta * W2 = P alpha beta := by
      dsimp only [Utor]
      calc W1.conjTranspose * (W1 * P alpha beta * W2.conjTranspose) * W2
          = (W1.conjTranspose * W1) * P alpha beta * (W2.conjTranspose * W2) := by simp [Matrix.mul_assoc]
        _ = P alpha beta := by rw [hW1L, hW2L, one_mul, mul_one]
    have hV00 : (norm ((W1.conjTranspose * Utor alpha beta * W2) 0 0)) ^ 2 = 1 := by
      rw [hV]
      change (norm (Complex.exp (Complex.I * (alpha : Complex)))) ^ 2 = 1
      rw [hnorm_exp alpha]; norm_num
    have hmin : (1 / 2 : Real) * frobSqC (rho1 - Utor alpha beta * rho2 * (Utor alpha beta).conjTranspose) =
        (a1 - a2) ^ 2 := by
      have hid := (hgen (Utor alpha beta) hUR hUL).2.2.2.2.2.1
      rw [hV00] at hid
      linarith
    have hconj : Utor alpha beta * rho2 * (Utor alpha beta).conjTranspose = W1 * D2 * W1.conjTranspose := by
      rw [hUh]; dsimp only [Utor, rho2]
      calc (W1 * P alpha beta * W2.conjTranspose) * (W2 * D2 * W2.conjTranspose) *
              (W2 * (P alpha beta).conjTranspose * W1.conjTranspose)
          = W1 * (P alpha beta * (W2.conjTranspose * W2) * D2 * (W2.conjTranspose * W2) *
              (P alpha beta).conjTranspose) * W1.conjTranspose := by simp [Matrix.mul_assoc]
        _ = W1 * (P alpha beta * D2 * (P alpha beta).conjTranspose) * W1.conjTranspose := by
              rw [hW2L, mul_one, mul_one]
        _ = W1 * D2 * W1.conjTranspose := by rw [hPD2 alpha beta]
    exact And.intro hUR (And.intro hUL (And.intro hV (And.intro hV00 (And.intro hmin hconj))))
  have hpart2 : forall U : Matrix (Fin 2) (Fin 2) Complex,
      U * U.conjTranspose = 1 -> U.conjTranspose * U = 1 ->
      (1 / 2 : Real) * frobSqC (rho1 - U * rho2 * U.conjTranspose) = (a1 - a2) ^ 2 ->
      let V : Matrix (Fin 2) (Fin 2) Complex := W1.conjTranspose * U * W2
      (norm (V 0 0)) ^ 2 = 1 /\ V 0 1 = 0 /\ V 1 0 = 0 /\ (norm (V 1 1)) ^ 2 = 1 /\
      U * rho2 * U.conjTranspose = W1 * D2 * W1.conjTranspose := by
    intro U hUR hUL hmin V
    have hres := hgen U hUR hUL
    have hVR : V * V.conjTranspose = 1 := hres.1
    have hVL : V.conjTranspose * V = 1 := hres.2.1
    have hid : (1 / 2 : Real) * frobSqC (rho1 - U * rho2 * U.conjTranspose) =
        (a1 - a2) ^ 2 + (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) := hres.2.2.2.2.2.1
    have hV00 : (norm (V 0 0)) ^ 2 = 1 := by
      have hprod0 : (1 - (norm (V 0 0)) ^ 2) * (2 * a1 - 1) * (2 * a2 - 1) = 0 := by linarith
      have hpos1 : 0 < 2 * a1 - 1 := by linarith
      have hpos2 : 0 < 2 * a2 - 1 := by linarith
      rcases mul_eq_zero.mp hprod0 with h1 | h2
      { rcases mul_eq_zero.mp h1 with h11 | h12
        { linarith }
        { linarith } }
      { linarith }
    have hV01 : V 0 1 = 0 := by
      have h00 := congrFun (congrFun hVR 0) 0
      simp [Matrix.mul_apply, Matrix.conjTranspose_apply, hmul_conj_norm] at h00
      have h00R : (norm (V 0 0)) ^ 2 + (norm (V 0 1)) ^ 2 = 1 := by exact_mod_cast h00
      have hn0 : norm (V 0 1) = 0 := by nlinarith [norm_nonneg (V 0 1)]
      exact norm_eq_zero.mp hn0
    have hV10 : V 1 0 = 0 := by
      have h00 := congrFun (congrFun hVL 0) 0
      simp [Matrix.mul_apply, Matrix.conjTranspose_apply, hconj_mul_norm] at h00
      have h00R : (norm (V 0 0)) ^ 2 + (norm (V 1 0)) ^ 2 = 1 := by exact_mod_cast h00
      have hn0 : norm (V 1 0) = 0 := by nlinarith [norm_nonneg (V 1 0)]
      exact norm_eq_zero.mp hn0
    have hV11 : (norm (V 1 1)) ^ 2 = 1 := by
      have h11 := congrFun (congrFun hVR 1) 1
      simp [Matrix.mul_apply, Matrix.conjTranspose_apply, hV10] at h11
      rw [hmul_conj_norm] at h11
      exact_mod_cast h11
    have hVD2 : V * D2 * V.conjTranspose = D2 := by
      have h00c : V 0 0 * (starRingEnd Complex) (V 0 0) = 1 := by rw [hmul_conj_norm, hV00]; norm_num
      have h11c : V 1 1 * (starRingEnd Complex) (V 1 1) = 1 := by rw [hmul_conj_norm, hV11]; norm_num
      ext i j
      fin_cases i <;> fin_cases j
      { simp [D2, Matrix.mul_apply, Matrix.conjTranspose_apply, hV01]
        calc V 0 0 * (a2 : Complex) * (starRingEnd Complex) (V 0 0)
            = (V 0 0 * (starRingEnd Complex) (V 0 0)) * (a2 : Complex) := by ring
          _ = (a2 : Complex) := by rw [h00c, one_mul] }
      { simp [D2, Matrix.mul_apply, Matrix.conjTranspose_apply, hV01, hV10] }
      { simp [D2, Matrix.mul_apply, Matrix.conjTranspose_apply, hV01, hV10] }
      { simp [D2, Matrix.mul_apply, Matrix.conjTranspose_apply, hV10]
        calc V 1 1 * (1 - (a2 : Complex)) * (starRingEnd Complex) (V 1 1)
            = (V 1 1 * (starRingEnd Complex) (V 1 1)) * (1 - (a2 : Complex)) := by ring
          _ = 1 - (a2 : Complex) := by rw [h11c, one_mul] }
    have hconj : U * rho2 * U.conjTranspose = W1 * D2 * W1.conjTranspose := by
      have hVh : V.conjTranspose = W2.conjTranspose * U.conjTranspose * W1 := by
        dsimp only [V]
        rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
      calc U * rho2 * U.conjTranspose
          = (1 : Matrix (Fin 2) (Fin 2) Complex) * U * (W2 * D2 * W2.conjTranspose) * U.conjTranspose *
              (1 : Matrix (Fin 2) (Fin 2) Complex) := by dsimp only [rho2]; simp [Matrix.mul_assoc]
        _ = (W1 * W1.conjTranspose) * U * (W2 * D2 * W2.conjTranspose) * U.conjTranspose *
              (W1 * W1.conjTranspose) := by rw [hW1R]
        _ = W1 * (V * D2 * V.conjTranspose) * W1.conjTranspose := by rw [hVh]; dsimp only [V]; simp [Matrix.mul_assoc]
        _ = W1 * D2 * W1.conjTranspose := by rw [hVD2]
    exact And.intro hV00 (And.intro hV01 (And.intro hV10 (And.intro hV11 hconj)))
  have hiff : forall a b a' b' : Real,
      Utor a b = Utor a' b' <->
        Complex.exp (Complex.I * (a : Complex)) = Complex.exp (Complex.I * (a' : Complex)) /\
        Complex.exp (Complex.I * (b : Complex)) = Complex.exp (Complex.I * (b' : Complex)) := by
    intro a b a' b'
    constructor
    { intro heq
      have hP : P a b = P a' b' := by
        have h1 := (hpart1 a b).2.2.1
        have h2 := (hpart1 a' b').2.2.1
        rw [<- h1, <- h2, heq]
      have h00 := congrFun (congrFun hP 0) 0
      have h11 := congrFun (congrFun hP 1) 1
      simp only [P, Matrix.of_apply, ite_true, Fin.isValue, show Ne (1 : Fin 2) 0 by decide, ite_false] at h00 h11
      exact And.intro h00 h11 }
    { intro hpair
      have hP : P a b = P a' b' := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [P, hpair.1, hpair.2]
      dsimp only [Utor]; rw [hP] }
  have hpi_ne : Ne (Utor Real.pi 0) (Utor 0 0) := by
    intro heq
    have h0 := ((hiff Real.pi 0 0 0).mp heq).1
    have hpi : Complex.exp (Complex.I * (Real.pi : Complex)) = -1 := by
      rw [mul_comm]; exact Complex.exp_pi_mul_I
    rw [hpi] at h0
    simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero] at h0
    norm_num at h0
  have hopen_ne : forall alpha : Real, 0 < alpha -> alpha < 2 * Real.pi -> Ne (Utor alpha 0) (Utor 0 0) := by
    intro alpha h0 h2pi heq
    have hexp1 : Complex.exp (Complex.I * (alpha : Complex)) = 1 := by
      have h := ((hiff alpha 0 0 0).mp heq).1
      simpa using h
    have hcos1 : Real.cos alpha = 1 := by
      have hre := congrArg Complex.re hexp1
      rw [mul_comm, Complex.exp_ofReal_mul_I_re, Complex.one_re] at hre
      exact hre
    cases le_total alpha Real.pi with
    | inl hle =>
      have hlt : Real.cos alpha < Real.cos 0 :=
        Real.strictAntiOn_cos (Set.left_mem_Icc.mpr Real.pi_pos.le) (Set.mem_Icc.mpr (And.intro h0.le hle)) h0
      rw [Real.cos_zero] at hlt
      linarith
    | inr hge =>
      have hlt : Real.cos (2 * Real.pi - alpha) < Real.cos 0 :=
        Real.strictAntiOn_cos (Set.left_mem_Icc.mpr Real.pi_pos.le)
          (Set.mem_Icc.mpr (And.intro (by linarith) (by linarith))) (by linarith)
      rw [Real.cos_two_pi_sub, Real.cos_zero] at hlt
      linarith
  exact And.intro hpart1 (And.intro hpart2 (And.intro hiff (And.intro (And.intro Real.pi_ne_zero hpi_ne) hopen_ne)))

end OSTQD_P13.MasterEquivalence
end
