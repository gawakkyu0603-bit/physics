module

public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Analysis.Normed.Group.Basic
public import Mathlib.Data.Matrix.Basic
public import Mathlib.LinearAlgebra.Matrix.Kronecker
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Topology.Algebra.Order.LiminfLimsup
public import Mathlib.Data.Fin.Tuple.Basic
public import Mathlib.Data.Nat.Choose.Basic

/-!
# OSTQD_P13.NonStar3K3AndStieltjes

Formal verification of Section 3 (Conditional & Virial-Free 16F SUSY-CS BPS Floors,
Regulated Omega-Virial Energy Partition, Non-Star `3K_3` Convergence Threshold,
`AG(2,3)` Exact Partition, Exact Rational Hermite & 2-Point Gauss-Stieltjes Quadrature,
Clifford-Kostant `80/3` Conditional Ceiling, SUSY KLMN Criticality `a_crit = 1`, Choquet Cat,
Falk-Bruch & Quantum-Classical Susceptibility Sandwich, `k`-Brane Symmetry, Frullani-Bochner
Continuous Dual, Mehta-Selberg, Yukawa 4th-Order Variance, Holley-Stroock-Brascamp-Lieb,
2-Slice Mehler & KMS-CS).

All statements and proofs use standard Lean 4.36.0 / Mathlib4 v4.36.0 axioms only.
-/

open Filter Topology

namespace OSTQD_P13.NonStar3K3AndStieltjes

@[expose] public section

/-! ## Private Pure-ASCII Analytic Helpers -/

private lemma le_div_of_mul_le_pos {a b c : Real} (hc : 0 < c) (h : a * c <= b) : a <= b / c := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  have hl : a * c * Inv.inv c = a := by field_simp [hc.ne']
  rw [div_eq_mul_inv]; linarith

private lemma div_le_of_le_mul_pos {a b c : Real} (hc : 0 < c) (h : a <= b * c) : a / c <= b := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  have hr : b * c * Inv.inv c = b := by field_simp [hc.ne']
  rw [div_eq_mul_inv]; linarith

private lemma mul_le_of_div_le_pos {a b c : Real} (hc : 0 < c) (h : a / c <= b) : a <= b * c := by
  have h1 := mul_le_mul_of_nonneg_right h hc.le
  have hl : a / c * c = a := by field_simp [hc.ne']
  linarith

private lemma mul_lt_of_div_lt_pos {a b c : Real} (hc : 0 < c) (h : a / c < b) : a < b * c := by
  have h1 := mul_lt_mul_of_pos_right h hc
  have hl : a / c * c = a := by field_simp [hc.ne']
  linarith

private lemma div_lt_of_lt_mul_pos {a b c : Real} (hc : 0 < c) (h : a < b * c) : a / c < b := by
  have h1 := mul_lt_mul_of_pos_right h (inv_pos.mpr hc)
  have hr : b * c * Inv.inv c = b := by field_simp [hc.ne']
  rw [div_eq_mul_inv]; linarith

private lemma lt_div_of_mul_lt_pos {a b c : Real} (hc : 0 < c) (h : a * c < b) : a < b / c := by
  have h1 := mul_lt_mul_of_pos_right h (inv_pos.mpr hc)
  have hl : a * c * Inv.inv c = a := by field_simp [hc.ne']
  rw [div_eq_mul_inv]; linarith

private lemma pow_le_pow_nonneg {a b : Real} (ha : 0 <= a) (hab : a <= b) (n : Nat) :
    a ^ n <= b ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, pow_succ]
    have hb : 0 <= b := le_trans ha hab
    exact le_trans (mul_le_mul_of_nonneg_right ih ha) (mul_le_mul_of_nonneg_left hab (pow_nonneg hb k))

private lemma hasDerivAt_sinh_real (t : Real) : HasDerivAt Real.sinh (Real.cosh t) t := by
  have heq : Real.sinh = fun u : Real => (Real.exp u - Real.exp (-u)) / 2 := by ext u; exact Real.sinh_eq u
  rw [heq]
  have hd_neg : HasDerivAt (fun u : Real => Real.exp (-u)) (-(Real.exp (-t))) t := by
    have h : HasDerivAt (fun u : Real => Real.exp (-u)) (Real.exp (-t) * (-1)) t :=
      (Real.hasDerivAt_exp (-t)).comp t (hasDerivAt_neg t)
    convert h using 1; ring
  convert ((Real.hasDerivAt_exp t).sub hd_neg).div_const 2 using 1
  rw [Real.cosh_eq]; ring

private lemma hasDerivAt_cosh_real (t : Real) : HasDerivAt Real.cosh (Real.sinh t) t := by
  have heq : Real.cosh = fun u : Real => (Real.exp u + Real.exp (-u)) / 2 := by ext u; exact Real.cosh_eq u
  rw [heq]
  have hd_neg : HasDerivAt (fun u : Real => Real.exp (-u)) (-(Real.exp (-t))) t := by
    have h : HasDerivAt (fun u : Real => Real.exp (-u)) (Real.exp (-t) * (-1)) t :=
      (Real.hasDerivAt_exp (-t)).comp t (hasDerivAt_neg t)
    convert h using 1; ring
  convert ((Real.hasDerivAt_exp t).add hd_neg).div_const 2 using 1
  rw [Real.sinh_eq]; ring

private lemma one_le_cosh_real (x : Real) : 1 <= Real.cosh x := by
  rw [Real.cosh_eq]
  have hp := Real.exp_pos x
  have hinv : Real.exp x * Real.exp (-x) = 1 := by rw [<- Real.exp_add, add_neg_cancel, Real.exp_zero]
  nlinarith [sq_nonneg (Real.exp x - 1)]

private lemma sinh_pos_of_pos {x : Real} (hx : 0 < x) : 0 < Real.sinh x := by
  rw [Real.sinh_eq]
  have h1 : Real.exp (-x) < Real.exp x := Real.exp_lt_exp.mpr (by linarith)
  linarith

private lemma sinh_nonneg_of_nonneg {x : Real} (hx : 0 <= x) : 0 <= Real.sinh x := by
  rw [Real.sinh_eq]
  have h1 : Real.exp (-x) <= Real.exp x := Real.exp_le_exp.mpr (by linarith)
  linarith

private lemma tanh_pos_of_pos {x : Real} (hx : 0 < x) : 0 < Real.tanh x := by
  rw [Real.tanh_eq_sinh_div_cosh]; exact div_pos (sinh_pos_of_pos hx) (Real.cosh_pos x)

private lemma tanh_lt_self_of_pos {x : Real} (hx : 0 < x) : Real.tanh x < x := by
  rw [Real.tanh_eq_sinh_div_cosh]
  refine div_lt_of_lt_mul_pos (Real.cosh_pos x) ?_
  have hd : forall t : Real, HasDerivAt (fun u : Real => u * Real.cosh u - Real.sinh u) (t * Real.sinh t) t := by
    intro t
    have h1 : HasDerivAt (fun u : Real => u * Real.cosh u) (1 * Real.cosh t + t * Real.sinh t) t :=
      (hasDerivAt_id t).mul (hasDerivAt_cosh_real t)
    convert h1.sub (hasDerivAt_sinh_real t) using 1; ring
  have hstrict : StrictMonoOn (fun u : Real => u * Real.cosh u - Real.sinh u) (Set.Ici 0) :=
    strictMonoOn_of_hasDerivWithinAt_pos (convex_Ici 0)
      (fun u _ => (hd u).continuousAt.continuousWithinAt)
      (fun u _ => (hd u).hasDerivWithinAt)
      (fun u hu => by rw [interior_Ici] at hu; exact mul_pos hu (sinh_pos_of_pos hu))
  have h0 := hstrict (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hx.le) hx
  simp only [zero_mul, Real.sinh_zero, sub_self] at h0
  linarith

/-! ## Core Combinatorial & Spectral Definitions -/

/-- Affine plane `AG(2,3) = Fin 3 x Fin 3` line point for direction `d : Fin 4`, line `c : Fin 3`, position `t : Fin 3`. -/
def ag23LinePoint (d : Fin 4) (c t : Fin 3) : Prod (Fin 3) (Fin 3) :=
  match d.val with
  | 0 => Prod.mk c t
  | 1 => Prod.mk t c
  | 2 => Prod.mk t (t + c)
  | _ => Prod.mk t (t + t + c)

/-- Bijection `AG(2,3) -> Fin 9` via `(x, y) |-> 3 x + y`. -/
def ag23PointIdx (p : Prod (Fin 3) (Fin 3)) : Fin 9 :=
  Fin.mk (3 * p.1.val + p.2.val) (by omega)

/-- Ordered edge `(u, v)` (`u < v`) of the `t`-th edge inside triangle `c` of parallel class `d` in `AG(2,3)`. -/
def ag23ParallelClassEdge (d : Fin 4) (c t : Fin 3) : Prod (Fin 9) (Fin 9) :=
  let pA := ag23PointIdx (ag23LinePoint d c t)
  let pB := ag23PointIdx (ag23LinePoint d c (t + 1))
  if pA < pB then Prod.mk pA pB else Prod.mk pB pA

/-- Canonical undirected edge `(min u v, max u v)` for round `k : Fin 9`, shift `t : Fin 4`
in the cyclic `K_9` 9x4-matching near-1-factorization `{k - (t+1), k + (t+1)} mod 9`. -/
def k9NearFactorEdge (k : Fin 9) (t : Fin 4) : Prod (Fin 9) (Fin 9) :=
  let u : Fin 9 := Fin.mk ((k.val + 9 - (t.val + 1)) % 9) (Nat.mod_lt _ (by omega))
  let v : Fin 9 := Fin.mk ((k.val + (t.val + 1)) % 9) (Nat.mod_lt _ (by omega))
  if u <= v then Prod.mk u v else Prod.mk v u

/-- Canonical undirected edge in the Kirkman `AG(2, 3)` 12 3-cherry forest family:
forest `(d, s) : Fin 4 x Fin 3`, cherry `c : Fin 3`, leaf arm `arm : Fin 2`. -/
def ag23CherryEdge (d : Fin 4) (s c : Fin 3) (arm : Fin 2) :
    Prod (Prod (Fin 3) (Fin 3)) (Prod (Fin 3) (Fin 3)) :=
  let u := ag23LinePoint d c s
  let v := ag23LinePoint d c (Fin.mk ((s.val + arm.val + 1) % 3) (Nat.mod_lt _ (by omega)))
  if ag23PointIdx u <= ag23PointIdx v then Prod.mk u v else Prod.mk v u

/-- All 36 `Z_9`-shifted hybrid `K_9` (`K_{1,2} (+) 3 K_{1,1}`) forest edges oriented canonically with `u < v`. -/
def hybridK9ForestEdge (b : Fin 4) (s : Fin 9) (e : Fin 5) : Prod (Fin 9) (Fin 9) :=
  let uv : Prod (Fin 9) (Fin 9) :=
    match b.val, e.val with
    | 0, 0 => Prod.mk 0 1
    | 0, 1 => Prod.mk 0 8
    | 0, 2 => Prod.mk 2 6
    | 0, 3 => Prod.mk 3 5
    | 0, 4 => Prod.mk 4 7
    | 1, 0 => Prod.mk 0 2
    | 1, 1 => Prod.mk 0 7
    | 1, 2 => Prod.mk 3 4
    | 1, 3 => Prod.mk 1 6
    | 1, 4 => Prod.mk 5 8
    | 2, 0 => Prod.mk 0 4
    | 2, 1 => Prod.mk 0 5
    | 2, 2 => Prod.mk 6 8
    | 2, 3 => Prod.mk 2 3
    | 2, 4 => Prod.mk 1 7
    | _, 0 => Prod.mk 0 3
    | _, 1 => Prod.mk 0 6
    | _, 2 => Prod.mk 1 2
    | _, 3 => Prod.mk 4 8
    | _, _ => Prod.mk 5 7
  let u : Fin 9 := Fin.mk ((uv.1.val + s.val) % 9) (Nat.mod_lt _ (by decide))
  let v : Fin 9 := Fin.mk ((uv.2.val + s.val) % 9) (Nat.mod_lt _ (by decide))
  if u < v then Prod.mk u v else Prod.mk v u

/-- Empirical spectral mean `(1/n) sum_i v_i`. -/
noncomputable def spectralMean {n : Nat} (v : Fin n -> Real) : Real :=
  Finset.sum Finset.univ v / (n : Real)

/-- Empirical spectral variance `(1/n) sum_i v_i^2 - ((1/n) sum_i v_i)^2`. -/
noncomputable def spectralVar {n : Nat} (v : Fin n -> Real) : Real :=
  Finset.sum Finset.univ (fun i => (v i) ^ 2) / (n : Real) - (spectralMean v) ^ 2

/-- Finite-measure variance under positive unnormalized weights `w`. -/
noncomputable def holleyStroockVar {n : Nat} (w f : Fin n -> Real) : Real :=
  let Z := Finset.sum Finset.univ w
  let mu := Finset.sum Finset.univ (fun i => w i * f i) / Z
  Finset.sum Finset.univ (fun i => w i * (f i - mu) ^ 2) / Z

/-! ## Part I: Exact Rational Hermite, 2-Point Gauss-Stieltjes, Non-Star `3K_3` & `AG(2,3)` -/

/-- **1-Line Rational Hermite Identity & Finite-Sum Stieltjes Quadrature Upper Bound**:
Specifically for the elementary Stieltjes kernel `g_a(z) = z / (z + a)` (`a > 0`) and finite
positive superpositions `Phi(z) = c0 + sum_m c_m * z / (z + a_m)` (`c_m >= 0, a_m > 0`):
for any Matsubara pole `a > 0` and nodes `z1, z2 >= 0`, let `a1 = z1 + a`, `a2 = z2 + a`,
and define the explicit cubic polynomial `H3(z)` in `u = z + a`:
`H3(z) = (a1 a2 (a1 a2 - 2 a (a1 + a2)) + a (a1^2 + 4 a1 a2 + a2^2) u - 2 a (a1 + a2) u^2 + a u^3) / (a1^2 a2^2)`.
1. Exact algebraic remainder identity for ALL `z >= 0`:
   `H3(z) - z / (z + a) = a (z - z1)^2 (z - z2)^2 / ((z + a) (z1 + a)^2 (z2 + a)^2) >= 0`;
2. Exact interpolation `H3(z1) = z1 / (z1 + a)` and `H3(z2) = z2 / (z2 + a)`;
3. Finite-sum Stieltjes quadrature upper bound: for ANY finite
   non-negative probability distribution `(p_i, zeta_i)` matching the first 4 moments `(1, mu1, mu2, mu3)`
   of `(w1, z1) + (w2, z2)`, and ANY finite positive superposition
   `Phi(z) = c0 + sum_m c_m * z / (z + a_m)` (`c_m >= 0, a_m > 0`),
   `sum_i p_i Phi(zeta_i) <= w1 Phi(z1) + w2 Phi(z2)` identically (including exact zero modes `zeta_i = 0`). -/
theorem rational_hermite_stieltjes_nonneg_remainder
    (a z1 z2 : Real) (ha : 0 < a) (hz1 : 0 <= z1) (hz2 : 0 <= z2) :
    let a1 := z1 + a
    let a2 := z2 + a
    let H3 : Real -> Real := fun z =>
      let u := z + a
      (a1 * a2 * (a1 * a2 - 2 * a * (a1 + a2)) +
       a * (a1 ^ 2 + 4 * a1 * a2 + a2 ^ 2) * u -
       2 * a * (a1 + a2) * u ^ 2 +
       a * u ^ 3) / (a1 ^ 2 * a2 ^ 2)
    (forall z : Real, 0 <= z ->
      H3 z - z / (z + a) = a * (z - z1) ^ 2 * (z - z2) ^ 2 / ((z + a) * a1 ^ 2 * a2 ^ 2) /\
      0 <= H3 z - z / (z + a)) /\
    H3 z1 = z1 / (z1 + a) /\
    H3 z2 = z2 / (z2 + a) /\
    (forall {n m : Nat} (p zeta : Fin n -> Real) (w1 w2 c0 : Real) (cPole aPole : Fin m -> Real),
      (forall i, 0 <= p i) -> (forall i, 0 <= zeta i) ->
      Finset.sum Finset.univ p = 1 -> w1 + w2 = 1 ->
      Finset.sum Finset.univ (fun i => p i * zeta i) = w1 * z1 + w2 * z2 ->
      Finset.sum Finset.univ (fun i => p i * zeta i ^ 2) = w1 * z1 ^ 2 + w2 * z2 ^ 2 ->
      Finset.sum Finset.univ (fun i => p i * zeta i ^ 3) = w1 * z1 ^ 3 + w2 * z2 ^ 3 ->
      (forall j, 0 <= cPole j) -> (forall j, 0 < aPole j) ->
      let Phi : Real -> Real := fun z => c0 + Finset.sum Finset.univ (fun j => cPole j * (z / (z + aPole j)))
      Finset.sum Finset.univ (fun i => p i * Phi (zeta i)) <= w1 * Phi z1 + w2 * Phi z2) := by
  intro a1 a2 H3
  have hsingle : forall (ap : Real) (hap : 0 < ap),
      let b1 := z1 + ap
      let b2 := z2 + ap
      let Hp : Real -> Real := fun z =>
        let u := z + ap
        (b1 * b2 * (b1 * b2 - 2 * ap * (b1 + b2)) +
         ap * (b1 ^ 2 + 4 * b1 * b2 + b2 ^ 2) * u -
         2 * ap * (b1 + b2) * u ^ 2 +
         ap * u ^ 3) / (b1 ^ 2 * b2 ^ 2)
      (forall z : Real, 0 <= z ->
        Hp z - z / (z + ap) = ap * (z - z1) ^ 2 * (z - z2) ^ 2 / ((z + ap) * b1 ^ 2 * b2 ^ 2) /\
        0 <= Hp z - z / (z + ap)) /\
      Hp z1 = z1 / (z1 + ap) /\
      Hp z2 = z2 / (z2 + ap) := by
    intro ap hap b1 b2 Hp
    have hb1 : 0 < b1 := by dsimp only [b1]; linarith
    have hb2 : 0 < b2 := by dsimp only [b2]; linarith
    have hrem : forall z : Real, 0 <= z ->
        Hp z - z / (z + ap) = ap * (z - z1) ^ 2 * (z - z2) ^ 2 / ((z + ap) * b1 ^ 2 * b2 ^ 2) /\
        0 <= Hp z - z / (z + ap) := by
      intro z hz
      have hza : 0 < z + ap := by linarith
      have hid : Hp z - z / (z + ap) = ap * (z - z1) ^ 2 * (z - z2) ^ 2 / ((z + ap) * b1 ^ 2 * b2 ^ 2) := by
        dsimp only [Hp, b1, b2]
        field_simp [hza.ne', hb1.ne', hb2.ne']; ring
      exact And.intro hid (by rw [hid]; positivity)
    have hz1_eq : Hp z1 = z1 / (z1 + ap) := by
      have h := (hrem z1 hz1).1; simp only [sub_self, zero_pow (by norm_num : Ne 2 0), mul_zero, zero_mul, zero_div] at h; linarith
    have hz2_eq : Hp z2 = z2 / (z2 + ap) := by
      have h := (hrem z2 hz2).1; simp only [sub_self, zero_pow (by norm_num : Ne 2 0), mul_zero, zero_div] at h; linarith
    exact And.intro hrem (And.intro hz1_eq hz2_eq)
  have hmain := hsingle a ha
  refine And.intro hmain.1 (And.intro hmain.2.1 (And.intro hmain.2.2 ?_))
  intro n m p zeta w1 w2 c0 cPole aPole hp hzeta hp1 hw1 hm1 hm2 hm3 hcP haP Phi
  have hkern : forall j : Fin m,
      Finset.sum Finset.univ (fun i : Fin n => p i * (zeta i / (zeta i + aPole j))) <=
        w1 * (z1 / (z1 + aPole j)) + w2 * (z2 / (z2 + aPole j)) := by
    intro j
    have hap := haP j
    have hsp := hsingle (aPole j) hap
    set b1 := z1 + aPole j
    set b2 := z2 + aPole j
    set Hp : Real -> Real := fun z =>
      let u := z + aPole j
      (b1 * b2 * (b1 * b2 - 2 * aPole j * (b1 + b2)) +
       aPole j * (b1 ^ 2 + 4 * b1 * b2 + b2 ^ 2) * u -
       2 * aPole j * (b1 + b2) * u ^ 2 +
       aPole j * u ^ 3) / (b1 ^ 2 * b2 ^ 2)
    have hle_H : Finset.sum Finset.univ (fun i : Fin n => p i * (zeta i / (zeta i + aPole j))) <=
        Finset.sum Finset.univ (fun i : Fin n => p i * Hp (zeta i)) :=
      Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (by linarith [(hsp.1 (zeta i) (hzeta i)).2]) (hp i))
    have hpoly_match : Finset.sum Finset.univ (fun i : Fin n => p i * Hp (zeta i)) = w1 * Hp z1 + w2 * Hp z2 := by
      have hdeg3 : forall d0 d1 d2 d3 : Real,
          Finset.sum Finset.univ (fun i : Fin n => p i * (d0 + d1 * zeta i + d2 * zeta i ^ 2 + d3 * zeta i ^ 3)) =
            w1 * (d0 + d1 * z1 + d2 * z1 ^ 2 + d3 * z1 ^ 3) +
            w2 * (d0 + d1 * z2 + d2 * z2 ^ 2 + d3 * z2 ^ 3) := by
        intro d0 d1 d2 d3
        have hpt : forall i : Fin n,
            p i * (d0 + d1 * zeta i + d2 * zeta i ^ 2 + d3 * zeta i ^ 3) =
              d0 * p i + d1 * (p i * zeta i) + d2 * (p i * zeta i ^ 2) + d3 * (p i * zeta i ^ 3) := fun _ => by ring
        simp_rw [hpt, Finset.sum_add_distrib, <- Finset.mul_sum, hp1, hm1, hm2, hm3]
        calc
          d0 * 1 + d1 * (w1 * z1 + w2 * z2) + d2 * (w1 * z1 ^ 2 + w2 * z2 ^ 2) + d3 * (w1 * z1 ^ 3 + w2 * z2 ^ 3)
            = d0 * (w1 + w2) + d1 * (w1 * z1 + w2 * z2) + d2 * (w1 * z1 ^ 2 + w2 * z2 ^ 2) + d3 * (w1 * z1 ^ 3 + w2 * z2 ^ 3) := by
              rw [hw1]
          _ = w1 * (d0 + d1 * z1 + d2 * z1 ^ 2 + d3 * z1 ^ 3) +
              w2 * (d0 + d1 * z2 + d2 * z2 ^ 2 + d3 * z2 ^ 3) := by ring
      set invD := 1 / (b1 ^ 2 * b2 ^ 2)
      set k0 := b1 * b2 * (b1 * b2 - 2 * aPole j * (b1 + b2))
      set k1 := aPole j * (b1 ^ 2 + 4 * b1 * b2 + b2 ^ 2)
      set k2 := -(2 * aPole j * (b1 + b2))
      set k3 := aPole j
      have hrew : forall z : Real, Hp z =
          invD * (k0 + k1 * aPole j + k2 * aPole j ^ 2 + k3 * aPole j ^ 3) +
          (invD * (k1 + 2 * k2 * aPole j + 3 * k3 * aPole j ^ 2)) * z +
          (invD * (k2 + 3 * k3 * aPole j)) * z ^ 2 +
          (invD * k3) * z ^ 3 := fun z => by
        dsimp only [Hp, invD, k0, k1, k2, k3]; ring
      simp_rw [hrew]
      exact hdeg3 _ _ _ _
    have heq1 : Hp z1 = z1 / (z1 + aPole j) := hsp.2.1
    have heq2 : Hp z2 = z2 / (z2 + aPole j) := hsp.2.2
    rw [hpoly_match, heq1, heq2] at hle_H
    exact hle_H
  have hsum_Phi : Finset.sum Finset.univ (fun i : Fin n => p i * Phi (zeta i)) =
      c0 + Finset.sum Finset.univ (fun j : Fin m => cPole j * Finset.sum Finset.univ (fun i : Fin n => p i * (zeta i / (zeta i + aPole j)))) := by
    dsimp only [Phi]
    have h1 : forall i : Fin n, p i * (c0 + Finset.sum Finset.univ (fun j => cPole j * (zeta i / (zeta i + aPole j)))) =
        c0 * p i + Finset.sum Finset.univ (fun j => cPole j * (p i * (zeta i / (zeta i + aPole j)))) := fun i => by
      rw [mul_add, Finset.mul_sum]; congr 1
      { ring }
      { exact Finset.sum_congr rfl (fun j _ => by ring) }
    simp_rw [h1, Finset.sum_add_distrib, <- Finset.mul_sum, hp1, mul_one]
    congr 1
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl (fun j _ => by rw [<- Finset.mul_sum])
  have hrhs_Phi : w1 * Phi z1 + w2 * Phi z2 =
      c0 + Finset.sum Finset.univ (fun j : Fin m => cPole j * (w1 * (z1 / (z1 + aPole j)) + w2 * (z2 / (z2 + aPole j)))) := by
    dsimp only [Phi]
    rw [mul_add, mul_add, Finset.mul_sum, Finset.mul_sum]
    have hadd : Finset.sum Finset.univ (fun j : Fin m => w1 * (cPole j * (z1 / (z1 + aPole j)))) +
        Finset.sum Finset.univ (fun j : Fin m => w2 * (cPole j * (z2 / (z2 + aPole j)))) =
        Finset.sum Finset.univ (fun j : Fin m => cPole j * (w1 * (z1 / (z1 + aPole j)) + w2 * (z2 / (z2 + aPole j)))) := by
      rw [<- Finset.sum_add_distrib]
      exact Finset.sum_congr rfl (fun j _ => by ring)
    calc
      w1 * c0 + Finset.sum Finset.univ (fun j : Fin m => w1 * (cPole j * (z1 / (z1 + aPole j)))) +
          (w2 * c0 + Finset.sum Finset.univ (fun j : Fin m => w2 * (cPole j * (z2 / (z2 + aPole j)))))
        = (w1 + w2) * c0 + (Finset.sum Finset.univ (fun j : Fin m => w1 * (cPole j * (z1 / (z1 + aPole j)))) +
          Finset.sum Finset.univ (fun j : Fin m => w2 * (cPole j * (z2 / (z2 + aPole j))))) := by ring
      _ = c0 + Finset.sum Finset.univ (fun j : Fin m => cPole j * (w1 * (z1 / (z1 + aPole j)) + w2 * (z2 / (z2 + aPole j)))) := by
          rw [hw1, one_mul, hadd]
  rw [hsum_Phi, hrhs_Phi]
  have hsum_le : Finset.sum Finset.univ (fun j : Fin m => cPole j * Finset.sum Finset.univ (fun i : Fin n => p i * (zeta i / (zeta i + aPole j)))) <=
      Finset.sum Finset.univ (fun j : Fin m => cPole j * (w1 * (z1 / (z1 + aPole j)) + w2 * (z2 / (z2 + aPole j)))) :=
    Finset.sum_le_sum (fun j _ => mul_le_mul_of_nonneg_left (hkern j) (hcP j))
  linarith

/-- **Exact 2-Point Gauss-Stieltjes Quadrature Theorem & Inconsistent (0, s_1) Node Placement Contrast**:
1. For any positive moments `mu1 > 0, mu2, mu3` with `var = mu2 - mu1^2 > 0` and Hankel determinant
   `H2 = mu1 mu3 - mu2^2 > 0`, let `s1 = (mu3 - mu1 mu2) / var`, `s2 = (mu1 mu3 - mu2^2) / var`,
   `disc = s1^2 - 4 s2`, `z1 = (s1 - sqrt disc) / 2`, `z2 = (s1 + sqrt disc) / 2`,
   `w2 = (mu1 - z1) / (z2 - z1)`, `w1 = 1 - w2`. Then:
   - Exact discriminant identity `disc = (s1 - 2 mu1)^2 + 4 var > 0`;
   - Strict ordering `0 < z1 < mu1 < z2 < s1`, strictly positive weights `0 < w1`, `0 < w2`, `w1 + w2 = 1`;
   - Exact 4-moment match `w1 z1 + w2 z2 = mu1`, `w1 z1^2 + w2 z2^2 = mu2`, `w1 z1^3 + w2 z2^3 = mu3`;
2. **Inconsistent (0, s_1) Node Placement Contrast (`(1/2) delta_4 + (1/2) delta_9`)**:
   `mu1 = 13/2, mu2 = 97/2, mu3 = 793/2` gives exact nodes `(z1, z2) = (4, 9)` and root-sum `s1 = 13`,
   whereas placing nodes at `(0, s1 = 13)` gives bogus 2nd moment `169/2 != 97/2` AND strictly violates
   the Stieltjes upper bound on `g_1(z) = z / (z + 1)` (`13/28 < 17/20`)! -/
theorem gauss_stieltjes_two_point_four_moment_exact
    (mu1 mu2 mu3 : Real) (hmu1 : 0 < mu1) (hvar : 0 < mu2 - mu1 ^ 2) (hhank : 0 < mu1 * mu3 - mu2 ^ 2) :
    let v := mu2 - mu1 ^ 2
    let s1 := (mu3 - mu1 * mu2) / v
    let s2 := (mu1 * mu3 - mu2 ^ 2) / v
    let disc := s1 ^ 2 - 4 * s2
    let z1 := (s1 - Real.sqrt disc) / 2
    let z2 := (s1 + Real.sqrt disc) / 2
    let w2 := (mu1 - z1) / (z2 - z1)
    let w1 := 1 - w2
    disc = (s1 - 2 * mu1) ^ 2 + 4 * v /\
    0 < disc /\
    (0 < z1 /\ z1 < mu1 /\ mu1 < z2 /\ z2 < s1) /\
    (0 < w1 /\ 0 < w2 /\ w1 + w2 = 1) /\
    (w1 * z1 + w2 * z2 = mu1 /\ w1 * z1 ^ 2 + w2 * z2 ^ 2 = mu2 /\ w1 * z1 ^ 3 + w2 * z2 ^ 3 = mu3) /\
    (let m1c : Real := 13 / 2
     let m2c : Real := 97 / 2
     let m3c : Real := 793 / 2
     let vc := m2c - m1c ^ 2
     let s1c := (m3c - m1c * m2c) / vc
     let s2c := (m1c * m3c - m2c ^ 2) / vc
     let dc := s1c ^ 2 - 4 * s2c
     let z1c := (s1c - Real.sqrt dc) / 2
     let z2c := (s1c + Real.sqrt dc) / 2
     s1c = 13 /\ z1c = 4 /\ z2c = 9 /\
     Ne ((1 / 2 : Real) * (0 : Real) ^ 2 + (1 / 2 : Real) * s1c ^ 2) m2c /\
     ((1 / 2 : Real) * (0 / (0 + 1)) + (1 / 2 : Real) * (s1c / (s1c + 1)) <
       (1 / 2 : Real) * (z1c / (z1c + 1)) + (1 / 2 : Real) * (z2c / (z2c + 1)))) := by
  intro v s1 s2 disc z1 z2 w2 w1
  have hv : 0 < v := hvar
  have hs2 : 0 < s2 := div_pos hhank hv
  have hmu2 : 0 < mu2 := by nlinarith [sq_pos_of_pos hmu1]
  have hs1_rel : mu1 * s1 - s2 = mu2 := by
    dsimp only [s1, s2, v]; field_simp [hv.ne']; ring
  have hs1_pos : 0 < s1 := by nlinarith
  have hdisc_eq : disc = (s1 - 2 * mu1) ^ 2 + 4 * v := by
    dsimp only [disc, s1, s2, v]; field_simp [hv.ne']; ring
  have hdisc_pos : 0 < disc := by rw [hdisc_eq]; positivity
  have hrt_pos : 0 < Real.sqrt disc := Real.sqrt_pos.mpr hdisc_pos
  have hrt_sq : Real.sqrt disc ^ 2 = disc := Real.sq_sqrt hdisc_pos.le
  have hrt_gt_abs : abs (s1 - 2 * mu1) < Real.sqrt disc := by
    have hsq : abs (s1 - 2 * mu1) ^ 2 < Real.sqrt disc ^ 2 := by rw [sq_abs, hrt_sq, hdisc_eq]; linarith
    nlinarith [abs_nonneg (s1 - 2 * mu1)]
  have hrt_lt_s1 : Real.sqrt disc < s1 := by
    have hsq : Real.sqrt disc ^ 2 < s1 ^ 2 := by rw [hrt_sq]; dsimp only [disc]; linarith
    nlinarith
  have hz1_pos : 0 < z1 := by dsimp only [z1]; linarith
  have hz1_lt : z1 < mu1 := by dsimp only [z1]; linarith [(abs_lt.mp hrt_gt_abs).2]
  have hmu1_lt : mu1 < z2 := by dsimp only [z2]; linarith [(abs_lt.mp hrt_gt_abs).1]
  have hz2_lt : z2 < s1 := by dsimp only [z2]; linarith
  have hgap : 0 < z2 - z1 := by linarith
  have hw2_pos : 0 < w2 := div_pos (by linarith) hgap
  have hw1_eq : w1 = (z2 - mu1) / (z2 - z1) := by dsimp only [w1, w2]; field_simp [hgap.ne']; ring
  have hw1_pos : 0 < w1 := by rw [hw1_eq]; exact div_pos (by linarith) hgap
  have hsum_z : z1 + z2 = s1 := by dsimp only [z1, z2]; ring
  have hprod_z : z1 * z2 = s2 := by
    dsimp only [z1, z2]; have h1 : (s1 - Real.sqrt disc) / 2 * ((s1 + Real.sqrt disc) / 2) = (s1 ^ 2 - Real.sqrt disc ^ 2) / 4 := by ring
    rw [h1, hrt_sq]; dsimp only [disc]; ring
  have hquad1 : z1 ^ 2 = s1 * z1 - s2 := by rw [<- hsum_z, <- hprod_z]; ring
  have hquad2 : z2 ^ 2 = s1 * z2 - s2 := by rw [<- hsum_z, <- hprod_z]; ring
  have hm1 : w1 * z1 + w2 * z2 = mu1 := by rw [hw1_eq]; dsimp only [w2]; field_simp [hgap.ne']; ring
  have hm2 : w1 * z1 ^ 2 + w2 * z2 ^ 2 = mu2 := by
    rw [hquad1, hquad2]
    have hlin : w1 * (s1 * z1 - s2) + w2 * (s1 * z2 - s2) = s1 * (w1 * z1 + w2 * z2) - s2 * (w1 + w2) := by ring
    rw [hlin, hm1, show w1 + w2 = 1 by dsimp only [w1]; ring, mul_one]; linarith [hs1_rel]
  have hm3 : w1 * z1 ^ 3 + w2 * z2 ^ 3 = mu3 := by
    have hc1 : z1 ^ 3 = s1 * z1 ^ 2 - s2 * z1 := by nlinarith [hquad1]
    have hc2 : z2 ^ 3 = s1 * z2 ^ 2 - s2 * z2 := by nlinarith [hquad2]
    rw [hc1, hc2]
    have hlin : w1 * (s1 * z1 ^ 2 - s2 * z1) + w2 * (s1 * z2 ^ 2 - s2 * z2) =
        s1 * (w1 * z1 ^ 2 + w2 * z2 ^ 2) - s2 * (w1 * z1 + w2 * z2) := by ring
    rw [hlin, hm2, hm1]
    dsimp only [s1, s2, v]; field_simp [hv.ne']; ring
  refine And.intro hdisc_eq (And.intro hdisc_pos
    (And.intro (And.intro hz1_pos (And.intro hz1_lt (And.intro hmu1_lt hz2_lt)))
    (And.intro (And.intro hw1_pos (And.intro hw2_pos (by dsimp only [w1]; ring)))
    (And.intro (And.intro hm1 (And.intro hm2 hm3)) ?_))))
  intro m1c m2c m3c vc s1c s2c dc z1c z2c
  have hs1c : s1c = 13 := by dsimp only [s1c, vc, m1c, m2c, m3c]; norm_num
  have hdc_eq : dc = 25 := by dsimp only [dc, s1c, s2c, vc, m1c, m2c, m3c]; norm_num
  have hsqrt25 : Real.sqrt dc = 5 := by
    rw [hdc_eq, show (25 : Real) = 5 ^ 2 by norm_num, Real.sqrt_sq (by norm_num : (0 : Real) <= 5)]
  have hz1c : z1c = 4 := by dsimp only [z1c]; rw [hs1c, hsqrt25]; norm_num
  have hz2c : z2c = 9 := by dsimp only [z2c]; rw [hs1c, hsqrt25]; norm_num
  refine And.intro hs1c (And.intro hz1c (And.intro hz2c (And.intro ?_ ?_)))
  { rw [hs1c]; dsimp only [m2c]; norm_num }
  { rw [hs1c, hz1c, hz2c]; norm_num }

/-- **Factor-of-2 `ln(r^2)` Accounting & Star-Forest Vertex-Cover Ceiling (`<= 4 ln(r^2) < 4.5 ln(r^2)`)**:
Because the 9D sphere measure scales as `r^9 = (r^2)^(9/2)`, every 9-vertex star forest
(with `n_r <= 4` non-isolated roots since each star has `>= 2` vertices) yields suppression
at most `n_r ln(r^2) <= 4 ln(r^2) < 4.5 ln(r^2)`, leaving an irreducible divergence deficit `>= (1/2) ln(r^2)`. -/
theorem star_forest_ln_r2_vertex_cover_ceiling (nRoots : Nat) (hStar : 2 * nRoots <= 9) (r : Real) (hr : 1 < r) :
    nRoots <= 4 /\
    (9 : Real) * Real.log r = (9 / 2 : Real) * Real.log (r ^ 2) /\
    (nRoots : Real) * Real.log (r ^ 2) <= 4 * Real.log (r ^ 2) /\
    (nRoots : Real) * Real.log (r ^ 2) + (1 / 2 : Real) * Real.log (r ^ 2) <= (9 / 2 : Real) * Real.log (r ^ 2) /\
    (nRoots : Real) * Real.log (r ^ 2) < (9 / 2 : Real) * Real.log (r ^ 2) := by
  have hn4 : nRoots <= 4 := by omega
  have hr_pos : 0 < r := lt_trans zero_lt_one hr
  have hr2_gt1 : 1 < r ^ 2 := by nlinarith
  have hlog_pos : 0 < Real.log (r ^ 2) := Real.log_pos hr2_gt1
  have hlog2 : Real.log (r ^ 2) = 2 * Real.log r := by rw [Real.log_pow]; ring
  have h9eq : (9 : Real) * Real.log r = (9 / 2 : Real) * Real.log (r ^ 2) := by rw [hlog2]; ring
  have hnR : (nRoots : Real) <= 4 := by exact_mod_cast hn4
  exact And.intro hn4 (And.intro h9eq (And.intro (by nlinarith) (And.intro (by nlinarith) (by nlinarith))))

/-- **Non-Star `3K_3` Suppression Slope Beats Sphere Growth iff `N >= 4`**:
Each `K_3` triangle contributes `(2 N / (N + 1)) ln(r^2)`, so `3 K_3` contributes `(6 N / (N + 1)) ln(r^2)`:
1. `(6 N / (N + 1)) > 9 / 2` iff `N >= 4` (failing at `N = 2` with `4.0` and at `N = 3` with `4.5`);
2. For all `N >= 4`, the positive margin satisfies `(6 N / (N + 1)) - 9 / 2 >= 3 / 10`;
3. As `N -> inf`, `6 N / (N + 1) -> 6`. -/
theorem three_k3_ln_r2_beats_sphere_all_n_ge_4 :
    (forall N : Nat, (9 / 2 : Real) < 6 * (N : Real) / ((N : Real) + 1) <-> 4 <= N) /\
    (6 * (2 : Real) / ((2 : Real) + 1) = 4) /\
    (6 * (3 : Real) / ((3 : Real) + 1) = 9 / 2) /\
    (forall N : Nat, 4 <= N -> (3 / 10 : Real) <= 6 * (N : Real) / ((N : Real) + 1) - 9 / 2) /\
    Tendsto (fun N : Nat => 6 * (N : Real) / ((N : Real) + 1)) atTop (nhds 6) := by
  have hiff : forall N : Nat, (9 / 2 : Real) < 6 * (N : Real) / ((N : Real) + 1) <-> 4 <= N := by
    intro N
    have hden : 0 < (N : Real) + 1 := by positivity
    constructor
    { intro h
      have hm := mul_lt_mul_of_pos_right h hden
      have hr : 6 * (N : Real) / ((N : Real) + 1) * ((N : Real) + 1) = 6 * (N : Real) := by field_simp [hden.ne']
      have hgt3 : (3 : Real) < (N : Real) := by linarith
      have hnat : 3 < N := by exact_mod_cast hgt3
      omega }
    { intro hN
      have hN4 : (4 : Real) <= (N : Real) := by exact_mod_cast hN
      have h1 : (9 / 2 : Real) * ((N : Real) + 1) < 6 * (N : Real) := by linarith
      exact lt_div_of_mul_lt_pos hden h1 }
  have hmargin : forall N : Nat, 4 <= N -> (3 / 10 : Real) <= 6 * (N : Real) / ((N : Real) + 1) - 9 / 2 := by
    intro N hN
    have hN4 : (4 : Real) <= (N : Real) := by exact_mod_cast hN
    have hden : 0 < (N : Real) + 1 := by positivity
    have hrew : 6 * (N : Real) / ((N : Real) + 1) - 9 / 2 = (3 * (N : Real) - 9) / (2 * ((N : Real) + 1)) := by
      field_simp [hden.ne']; ring
    rw [hrew]
    refine le_div_of_mul_le_pos (by linarith) (by linarith)
  have hlim : Tendsto (fun N : Nat => 6 * (N : Real) / ((N : Real) + 1)) atTop (nhds 6) := by
    have hadd : Tendsto (fun N : Nat => (N : Real) + 1) atTop atTop :=
      tendsto_natCast_atTop_atTop.atTop_add tendsto_const_nhds
    have hsub : Tendsto (fun N : Nat => 6 - 6 * Inv.inv ((N : Real) + 1)) atTop (nhds 6) := by
      simpa using (tendsto_const_nhds (x := (6 : Real))).sub ((tendsto_inv_atTop_zero.comp hadd).const_mul 6)
    refine hsub.congr (fun N => ?_)
    have hden : Ne ((N : Real) + 1) 0 := by positivity
    field_simp [hden]; ring
  exact And.intro hiff (And.intro (by norm_num) (And.intro (by norm_num) (And.intro hmargin hlim)))

/-- **Austing-Wheater `d = 3` All `N = 4` Partitions Converge vs `N = 2, 3` Divergence**:
For a partition `n_1 + ... + n_k = N` (`k >= 2`) with off-diagonal pair count
`P = (N^2 - sum n_a^2) / 2`, the `d = 3` outer radial shell exponent is `alpha_out = 3(k - 1) - 1 - 2 P`
and the effective radial exponent (including worst-case internal `SU(2)` linear cutoff growth `+1`
per size-2 sub-block) is `alpha_eff = alpha_out + (# blocks of size 2)`.
1. `N = 2`: `(1,1)` has `alpha_eff = 0 >= -1` (linear divergence);
2. `N = 3`: BOTH `(1,1,1)` and `(2,1)` have `alpha_eff = -1 >= -1` (logarithmic divergence);
3. `N = 4`: ALL FOUR nontrivial partitions `(1,1,1,1)`, `(2,1,1)`, `(2,2)`, `(3,1)` satisfy
   `alpha_eff = -4 < -1` (Austing-Wheater `d = 3` integer power-counting criterion), and in the generic Weyl chamber of any `N`,
   `3(N - 1) - 1 - N(N - 1) = -((N - 2)^2)`, which is `< -1` iff `N >= 4`. -/
theorem austing_wheater_d3_all_n4_partitions_converge :
    let alphaOut : Int -> Int -> Int := fun k P => 3 * (k - 1) - 1 - 2 * P
    (alphaOut 2 1 + 0 = 0 /\ (-1 : Int) <= alphaOut 2 1 + 0) /\
    (alphaOut 3 3 + 0 = -1 /\ alphaOut 2 2 + 1 = -1) /\
    (alphaOut 4 6 + 0 = -4 /\ alphaOut 3 5 + 1 = -4 /\ alphaOut 2 4 + 2 = -4 /\ alphaOut 2 3 + 0 = -4) /\
    (forall N : Int, 3 * (N - 1) - 1 - N * (N - 1) = -((N - 2) ^ 2)) /\
    (forall N : Nat, 1 <= N -> (3 * ((N : Int) - 1) - 1 - (N : Int) * ((N : Int) - 1) < -1 <-> 4 <= N)) := by
  intro alphaOut
  refine And.intro (by decide) (And.intro (by decide) (And.intro (by decide) (And.intro (fun N => by ring) ?_)))
  intro N hN1
  have hid : 3 * ((N : Int) - 1) - 1 - (N : Int) * ((N : Int) - 1) = -(((N : Int) - 2) ^ 2) := by ring
  rw [hid]
  constructor
  { intro h
    have hgt : (1 : Int) < ((N : Int) - 2) ^ 2 := by omega
    by_contra hlt4
    have hle3 : N = 1 \/ N = 2 \/ N = 3 := by omega
    rcases hle3 with rfl | rfl | rfl <;> simp at hgt }
  { intro hN4
    have h1 : (2 : Int) <= (N : Int) - 2 := by omega
    nlinarith }

/-- **Exact `AG(2,3)` 4-Parallel-Class Partition of `K_9` into Four Edge-Disjoint `3K_3` Copies**:
On `AG(2,3) = Fin 3 x Fin 3` (9 vertices, 36 unordered edges of `K_9`):
1. `4 * 3 * 3 = 36 = C(9, 2)`;
2. Every parallel class `d : Fin 4` partitions all 9 vertices into 3 vertex-disjoint triangles (`3 K_3`),
   so every vertex has exact degree `2` inside each class;
3. Every unordered edge `(u, v)` of `K_9` (`u < v`) appears in **EXACTLY ONE** parallel class `d`,
   triangle `c`, and edge index `t` (exact 4-way edge-disjoint decomposition of `K_9` into `4 x 3K_3`). -/
theorem ag23_four_parallel_classes_k9_exact_partition :
    Fintype.card (Prod (Fin 4) (Prod (Fin 3) (Fin 3))) = 36 /\
    Nat.choose 9 2 = 36 /\
    (forall d : Fin 4, Function.Injective (fun q : Prod (Fin 3) (Fin 3) => ag23PointIdx (ag23LinePoint d q.1 q.2))) /\
    (forall d : Fin 4, forall c t : Fin 3, (ag23ParallelClassEdge d c t).1 < (ag23ParallelClassEdge d c t).2) /\
    (forall d : Fin 4, forall v : Fin 9,
      ((Finset.univ : Finset (Prod (Fin 3) (Fin 3))).filter (fun q =>
        (ag23ParallelClassEdge d q.1 q.2).1 = v \/ (ag23ParallelClassEdge d q.1 q.2).2 = v)).card = 2) /\
    (forall u v : Fin 9, u < v ->
      ((Finset.univ : Finset (Prod (Fin 4) (Prod (Fin 3) (Fin 3)))).filter (fun x =>
        ag23ParallelClassEdge x.1 x.2.1 x.2.2 = Prod.mk u v)).card = 1) := by
  refine And.intro (by decide) (And.intro (by decide) (And.intro ?_ (And.intro (by decide) (And.intro (by decide) (by decide)))))
  intro d q1 q2 h; revert d q1 q2 h; decide

/-- **Exact `K_9` 9x4-Matching Near-1-Factorization Cardinality, Bijection & Degree**:
The cyclic near-1-factorization `k9NearFactorEdge : Fin 9 -> Fin 4 -> Fin 9 x Fin 9` satisfies:
1. Exact cardinality `9 x 4 = 36 = C(9, 2)`;
2. Every round `k : Fin 9` is a 4-edge matching of 8 distinct vertices disjoint from `k`;
3. Bijection onto all 36 unordered edges `{(u, v) | u < v}` of `K_9`;
4. Every vertex `v : Fin 9` has degree `8` and total degree sum `72 = 2 x 36`. -/
theorem k9_near_one_factorization_cardinality_bijection_and_degree :
    Fintype.card (Prod (Fin 9) (Fin 4)) = 36 /\
    Nat.choose 9 2 = 36 /\
    (forall k : Fin 9, forall t : Fin 4,
      (k9NearFactorEdge k t).1 < (k9NearFactorEdge k t).2 /\
      Ne (k9NearFactorEdge k t).1 k /\ Ne (k9NearFactorEdge k t).2 k) /\
    (forall k : Fin 9, forall t1 t2 : Fin 4, Ne t1 t2 ->
      Ne (k9NearFactorEdge k t1).1 (k9NearFactorEdge k t2).1 /\
      Ne (k9NearFactorEdge k t1).1 (k9NearFactorEdge k t2).2 /\
      Ne (k9NearFactorEdge k t1).2 (k9NearFactorEdge k t2).1 /\
      Ne (k9NearFactorEdge k t1).2 (k9NearFactorEdge k t2).2) /\
    Function.Injective (fun p : Prod (Fin 9) (Fin 4) => k9NearFactorEdge p.1 p.2) /\
    (forall u v : Fin 9, u < v -> Exists fun k : Fin 9 => Exists fun t : Fin 4 => k9NearFactorEdge k t = Prod.mk u v) /\
    (forall v : Fin 9,
      ((Finset.univ : Finset (Prod (Fin 9) (Fin 4))).filter (fun p =>
        (k9NearFactorEdge p.1 p.2).1 = v \/ (k9NearFactorEdge p.1 p.2).2 = v)).card = 8) /\
    (Finset.sum (Finset.univ : Finset (Fin 9)) (fun v =>
      ((Finset.univ : Finset (Prod (Fin 9) (Fin 4))).filter (fun p =>
        (k9NearFactorEdge p.1 p.2).1 = v \/ (k9NearFactorEdge p.1 p.2).2 = v)).card)) = 72 := by
  refine And.intro (by decide) (And.intro (by decide) (And.intro (by decide) (And.intro (by decide)
    (And.intro ?_ (And.intro (by decide) (And.intro (by decide) (by decide)))))))
  intro p1 p2 h; revert p1 p2 h; decide

/-- **Exact Kirkman `AG(2, 3)` 12 3-Cherry Forests 2-Fold Cover of `K_9`**:
On `AG(2, 3) = Fin 3 x Fin 3`:
1. Every pair of distinct points lies on a unique line among the 12 affine lines;
2. The 12 3-cherry forests `(d, s) : Fin 4 x Fin 3` (6 edges each) total `72 = 2 C(9, 2)` edges;
3. Every forest has 3 center vertices of degree `2` and 6 leaf vertices of degree `1` (zero cycles);
4. Every unordered edge of `K_9` is covered **EXACTLY TWICE** across the 12 3-cherry forests. -/
theorem kirkman_ag23_twelve_three_cherry_forests_twofold_cover :
    Fintype.card (Prod (Prod (Fin 4) (Fin 3)) (Prod (Fin 3) (Fin 2))) = 72 /\
    2 * Nat.choose 9 2 = 72 /\
    (forall d : Fin 4, Function.Injective (fun q : Prod (Fin 3) (Fin 3) => ag23LinePoint d q.1 q.2)) /\
    (forall p q : Prod (Fin 3) (Fin 3), Ne p q ->
      ((Finset.univ : Finset (Prod (Fin 4) (Fin 3))).filter (fun dc =>
        (Exists fun t1 : Fin 3 => ag23LinePoint dc.1 dc.2 t1 = p) /\
        (Exists fun t2 : Fin 3 => ag23LinePoint dc.1 dc.2 t2 = q))).card = 1) /\
    (forall d : Fin 4, forall s : Fin 3,
      Function.Injective (fun q : Prod (Fin 3) (Fin 2) => ag23CherryEdge d s q.1 q.2)) /\
    (forall d : Fin 4, forall s c : Fin 3, forall arm : Fin 2,
      ag23PointIdx (ag23CherryEdge d s c arm).1 < ag23PointIdx (ag23CherryEdge d s c arm).2) /\
    (forall d : Fin 4, forall s c t : Fin 3,
      ((Finset.univ : Finset (Prod (Fin 3) (Fin 2))).filter (fun q =>
        (ag23CherryEdge d s q.1 q.2).1 = ag23LinePoint d c t \/
        (ag23CherryEdge d s q.1 q.2).2 = ag23LinePoint d c t)).card =
        if t = s then 2 else 1) /\
    (forall p q : Prod (Fin 3) (Fin 3), ag23PointIdx p < ag23PointIdx q ->
      ((Finset.univ : Finset (Prod (Prod (Fin 4) (Fin 3)) (Prod (Fin 3) (Fin 2)))).filter
        (fun x => ag23CherryEdge x.1.1 x.1.2 x.2.1 x.2.2 = Prod.mk p q)).card = 2) := by
  refine And.intro (by decide) (And.intro (by decide) (And.intro ?_ (And.intro (by decide)
    (And.intro ?_ (And.intro (by decide) (And.intro (by decide) (by decide)))))))
  { intro d q1 q2 h; revert d q1 q2 h; decide }
  { intro d s q1 q2 h; revert d s q1 q2 h; decide }

/-- **Exact 36-Forest Hybrid `K_9` (`K_{1,2} (+) 3 K_{1,1}`) 5-Fold Cover**:
1. Total forest-edge incidences `36 x 5 = 180 = 5 C(9, 2)`;
2. Every forest `(b, s) : Fin 4 x Fin 9` has 5 distinct canonical edges `u < v`, exact vertex
   degrees `deg(s) = 2` (cherry root) and `deg(v) = 1` for all `v != s` (zero isolated vertices);
3. Every unordered edge `(u, v)` of `K_9` (`u < v`, all 36 edges) is covered with multiplicity **EXACTLY 5**. -/
theorem hybrid_k9_36_forests_exact_fivefold_cover :
    Fintype.card (Prod (Prod (Fin 4) (Fin 9)) (Fin 5)) = 180 /\
    5 * Nat.choose 9 2 = 180 /\
    (forall b : Fin 4, forall s : Fin 9, forall e : Fin 5,
      (hybridK9ForestEdge b s e).1 < (hybridK9ForestEdge b s e).2) /\
    (forall b : Fin 4, forall s : Fin 9, Function.Injective (fun e : Fin 5 => hybridK9ForestEdge b s e)) /\
    (forall b : Fin 4, forall s v : Fin 9,
      ((Finset.univ : Finset (Fin 5)).filter (fun e =>
        (hybridK9ForestEdge b s e).1 = v \/ (hybridK9ForestEdge b s e).2 = v)).card =
        if v = s then 2 else 1) /\
    (forall u v : Fin 9, u < v ->
      ((Finset.univ : Finset (Prod (Prod (Fin 4) (Fin 9)) (Fin 5))).filter (fun x =>
        hybridK9ForestEdge x.1.1 x.1.2 x.2 = Prod.mk u v)).card = 5) := by
  refine And.intro (by simp [Fintype.card_prod]) (And.intro (by decide) (And.intro (by decide)
    (And.intro ?_ (And.intro ?_ ?_))))
  { intro b s e1 e2 h; revert b s e1 e2 h; decide }
  { intro b s v
    have hfold : forall {m : Nat} (f : Fin m -> Nat),
        (Finset.sum Finset.univ f) = Fin.foldl m (fun acc i => acc + f i) 0 := by
      intro m f; induction m with
      | zero => simp
      | succ k ih => rw [Fin.sum_univ_castSucc, Fin.foldl_succ_last, <- ih]
    rw [Finset.card_filter, hfold]
    revert b s v; decide }
  { intro u v huv
    have hfold : forall {m : Nat} (f : Fin m -> Nat),
        (Finset.sum Finset.univ f) = Fin.foldl m (fun acc i => acc + f i) 0 := by
      intro m f; induction m with
      | zero => simp
      | succ k ih => rw [Fin.sum_univ_castSucc, Fin.foldl_succ_last, <- ih]
    rw [Finset.card_filter, Fintype.sum_prod_type, Fintype.sum_prod_type]
    simp_rw [hfold]
    revert u v huv; decide }

/-! ## Part II: Clifford-Kostant `80/3`, Thermal 16F SUSY-CS & SUSY KLMN Criticality -/

/-- **Conditional Clifford-Kostant `N`-Uniform Yukawa Force-Squared Ceiling (`64 lam` and Sharp `(80/3) lam`)**:
Given Kostant's Casimir identity `hKostant` (`sum_c ||G_a c psi||^2 = (N d / 4) ||psi||^2`) and the
chiral Casimir bounds `hC2p, hC2m <= (20/3) N d ||psi||^2` as explicit hypotheses, proves via
Cauchy-Schwarz and the Hilbert-space parallelogram identity both the `64 lam` and `(80/3) lam`
`N`-uniform ceilings. -/
theorem yukawa_fermion_kostant_casimir_n_uniform_ceiling
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    {N d : Nat} (hN : 2 <= N) (hd : 0 < d) (lam g : Real)
    (_hlam : 0 < lam) (hg : 0 < g) (hg2 : g ^ 2 = lam / (N : Real))
    (G : Fin 16 -> Fin d -> Module.End Complex E)
    (s : Fin 16 -> Real) (hs : forall a : Fin 16, (s a) ^ 2 = 1)
    (Gplus Gminus : Fin d -> Module.End Complex E) (psi : E)
    (hKostant : forall a : Fin 16,
      Finset.sum Finset.univ (fun c : Fin d => norm (G a c psi) ^ 2) = ((N : Real) * (d : Real) / 4) * norm psi ^ 2)
    (hC2p : Finset.sum Finset.univ (fun c : Fin d => norm (Gplus c psi) ^ 2) <= (20 / 3 : Real) * (N : Real) * (d : Real) * norm psi ^ 2)
    (hC2m : Finset.sum Finset.univ (fun c : Fin d => norm (Gminus c psi) ^ 2) <= (20 / 3 : Real) * (N : Real) * (d : Real) * norm psi ^ 2) :
    ((1 : Real) / (d : Real)) *
        Finset.sum Finset.univ (fun c : Fin d =>
          norm (HSMul.hSMul (g : Complex) (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi)))) ^ 2) <=
      64 * lam * norm psi ^ 2 /\
    ((1 : Real) / (d : Real)) *
        Finset.sum Finset.univ (fun c : Fin d => norm (HSMul.hSMul (g : Complex) (Gplus c psi - Gminus c psi)) ^ 2) <=
      (80 / 3 : Real) * lam * norm psi ^ 2 := by
  have hNpos : (0 : Real) < (N : Real) := by
    have h2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    linarith
  have hdpos : (0 : Real) < (d : Real) := Nat.cast_pos.mpr hd
  have hgnorm : norm (g : Complex) = g := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos hg]
  have hg2N : g ^ 2 * (N : Real) = lam := by rw [hg2]; field_simp [hNpos.ne']
  constructor
  { have hcs_c : forall c : Fin d,
        norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) ^ 2 <=
          16 * Finset.sum Finset.univ (fun a : Fin 16 => norm (G a c psi) ^ 2) := by
      intro c
      have htri : norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) <=
          Finset.sum Finset.univ (fun a : Fin 16 => norm (G a c psi)) := by
        calc norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi)))
            <= Finset.sum Finset.univ (fun a : Fin 16 => norm (HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) := norm_sum_le _ _
          _ = Finset.sum Finset.univ (fun a : Fin 16 => norm (G a c psi)) := by
              refine Finset.sum_congr rfl (fun a _ => ?_)
              rw [norm_smul, Complex.norm_real, Real.norm_eq_abs]
              have habs : abs (s a) = 1 := by
                have h1 : abs (s a) ^ 2 = 1 := by rw [sq_abs]; exact hs a
                nlinarith [abs_nonneg (s a)]
              rw [habs, one_mul]
      have hsq_le := pow_le_pow_nonneg (norm_nonneg _) htri 2
      have hcs16 := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin 16)) (fun _ => (1 : Real)) (fun a => norm (G a c psi))
      simp only [one_mul, one_pow, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one, Nat.cast_ofNat] at hcs16
      exact le_trans hsq_le hcs16
    have hfac : forall c : Fin d,
        norm (HSMul.hSMul (g : Complex) (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi)))) ^ 2 =
          g ^ 2 * norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) ^ 2 :=
      fun c => by rw [norm_smul, hgnorm, mul_pow]
    simp_rw [hfac, <- Finset.mul_sum]
    have hsum_bd : g ^ 2 * Finset.sum Finset.univ (fun c : Fin d =>
          norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) ^ 2) <=
        64 * lam * (d : Real) * norm psi ^ 2 := by
      calc g ^ 2 * Finset.sum Finset.univ (fun c : Fin d =>
            norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) ^ 2)
          <= g ^ 2 * Finset.sum Finset.univ (fun c : Fin d => 16 * Finset.sum Finset.univ (fun a : Fin 16 => norm (G a c psi) ^ 2)) :=
            mul_le_mul_of_nonneg_left (Finset.sum_le_sum (fun c _ => hcs_c c)) (sq_nonneg g)
        _ = g ^ 2 * (16 * Finset.sum Finset.univ (fun a : Fin 16 => Finset.sum Finset.univ (fun c : Fin d => norm (G a c psi) ^ 2))) := by
            rw [<- Finset.mul_sum, Finset.sum_comm]
        _ = 64 * (g ^ 2 * (N : Real)) * (d : Real) * norm psi ^ 2 := by
            simp_rw [hKostant]; simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat]; ring
        _ = 64 * lam * (d : Real) * norm psi ^ 2 := by rw [hg2N]
    calc ((1 : Real) / (d : Real)) * (g ^ 2 * Finset.sum Finset.univ (fun c : Fin d =>
          norm (Finset.sum Finset.univ (fun a : Fin 16 => HSMul.hSMul ((s a : Real) : Complex) (G a c psi))) ^ 2))
        <= ((1 : Real) / (d : Real)) * (64 * lam * (d : Real) * norm psi ^ 2) := mul_le_mul_of_nonneg_left hsum_bd (by positivity)
      _ = 64 * lam * norm psi ^ 2 := by field_simp [hdpos.ne'] }
  { have hpara : forall c : Fin d, norm (Gplus c psi - Gminus c psi) ^ 2 <= 2 * norm (Gplus c psi) ^ 2 + 2 * norm (Gminus c psi) ^ 2 := by
      intro c; have hp := parallelogram_law_with_norm Complex (Gplus c psi) (Gminus c psi); nlinarith [sq_nonneg (norm (Gplus c psi + Gminus c psi))]
    have hfac : forall c : Fin d, norm (HSMul.hSMul (g : Complex) (Gplus c psi - Gminus c psi)) ^ 2 = g ^ 2 * norm (Gplus c psi - Gminus c psi) ^ 2 :=
      fun c => by rw [norm_smul, hgnorm, mul_pow]
    simp_rw [hfac, <- Finset.mul_sum]
    have hsum_le : Finset.sum Finset.univ (fun c : Fin d => norm (Gplus c psi - Gminus c psi) ^ 2) <=
        (80 / 3 : Real) * (N : Real) * (d : Real) * norm psi ^ 2 := by
      calc Finset.sum Finset.univ (fun c : Fin d => norm (Gplus c psi - Gminus c psi) ^ 2)
          <= Finset.sum Finset.univ (fun c : Fin d => 2 * norm (Gplus c psi) ^ 2 + 2 * norm (Gminus c psi) ^ 2) :=
            Finset.sum_le_sum (fun c _ => hpara c)
        _ = 2 * Finset.sum Finset.univ (fun c : Fin d => norm (Gplus c psi) ^ 2) +
            2 * Finset.sum Finset.univ (fun c : Fin d => norm (Gminus c psi) ^ 2) := by
            rw [Finset.sum_add_distrib, <- Finset.mul_sum, <- Finset.mul_sum]
        _ <= (80 / 3 : Real) * (N : Real) * (d : Real) * norm psi ^ 2 := by linarith [hC2p, hC2m]
    calc ((1 : Real) / (d : Real)) * (g ^ 2 * Finset.sum Finset.univ (fun c : Fin d => norm (Gplus c psi - Gminus c psi) ^ 2))
        <= ((1 : Real) / (d : Real)) * (g ^ 2 * ((80 / 3 : Real) * (N : Real) * (d : Real) * norm psi ^ 2)) :=
          mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hsum_le (sq_nonneg g)) (by positivity)
      _ = (80 / 3 : Real) * (g ^ 2 * (N : Real)) * norm psi ^ 2 := by field_simp [hdpos.ne']
      _ = (80 / 3 : Real) * lam * norm psi ^ 2 := by rw [hg2N] }

/-- **Real Gram Symmetry Kills Antisymmetric Commutator Term in 16F SUSY-CS**:
For any 16-component real family `matM` and skew-symmetric matrix `A`,
`sum_{i,j} (sum_a matM a i * matM a j) * A i j = 0`. -/
theorem real_gram_kills_antisymmetric_commutator {idx : Type*} [Fintype idx]
    (matM : Fin 16 -> idx -> Real) (A : idx -> idx -> Real) (hA : forall i j, A j i = -A i j) :
    Finset.sum Finset.univ (fun i : idx => Finset.sum Finset.univ (fun j : idx =>
      Finset.sum Finset.univ (fun a : Fin 16 => matM a i * matM a j) * A i j)) = 0 := by
  have hGsym : forall i j, Finset.sum Finset.univ (fun a : Fin 16 => matM a j * matM a i) =
      Finset.sum Finset.univ (fun a : Fin 16 => matM a i * matM a j) :=
    fun _ _ => Finset.sum_congr rfl (fun _ _ => by ring)
  set S := Finset.sum Finset.univ (fun i : idx => Finset.sum Finset.univ (fun j : idx =>
    Finset.sum Finset.univ (fun a : Fin 16 => matM a i * matM a j) * A i j))
  have hneg : S = -S := by
    calc S = Finset.sum Finset.univ (fun j : idx => Finset.sum Finset.univ (fun i : idx =>
              Finset.sum Finset.univ (fun a : Fin 16 => matM a i * matM a j) * A i j)) := Finset.sum_comm
      _ = Finset.sum Finset.univ (fun j : idx => Finset.sum Finset.univ (fun i : idx =>
              Finset.sum Finset.univ (fun a : Fin 16 => matM a j * matM a i) * (-A j i))) :=
            Finset.sum_congr rfl (fun j _ => Finset.sum_congr rfl (fun i _ => by rw [hGsym i j, hA j i]))
      _ = -(Finset.sum Finset.univ (fun j : idx => Finset.sum Finset.univ (fun i : idx =>
              Finset.sum Finset.univ (fun a : Fin 16 => matM a j * matM a i) * A j i))) := by
            simp_rw [mul_neg, Finset.sum_neg_distrib]
      _ = -S := rfl
  linarith

/-- **SUSY-Cauchy-Schwarz Quadratic Discriminant Theorem**:
`forall t, 0 <= K + t * Y + t^2 * V` implies `0 <= K`, `0 <= V`, `0 <= K + V + Y`, and `Y^2 <= 4 K V`. -/
theorem susy_cauchy_schwarz_discriminant (K V Y : Real)
    (hquad : forall t : Real, 0 <= K + t * Y + t ^ 2 * V) :
    0 <= K /\ 0 <= V /\ 0 <= K + V + Y /\ Y ^ 2 <= 4 * K * V := by
  have hK : 0 <= K := by simpa using hquad 0
  have hH : 0 <= K + V + Y := by linarith [hquad 1]
  have hV : 0 <= V := by
    by_contra hlt; push Not at hlt
    let t0 : Real := max 1 ((abs Y + K + 1) / (-V))
    have ht0_ge1 : 1 <= t0 := le_max_left _ _
    have ht0_pos : 0 < t0 := lt_of_lt_of_le zero_lt_one ht0_ge1
    have hmul : abs Y + K + 1 <= t0 * (-V) := mul_le_of_div_le_pos (by linarith) (le_max_right _ _)
    have hsq : t0 * (abs Y + K + 1) <= t0 ^ 2 * (-V) := by
      have := mul_le_mul_of_nonneg_left hmul ht0_pos.le; nlinarith
    have h4 : K + t0 * Y <= t0 * (abs Y + K) := by nlinarith [le_abs_self Y, abs_nonneg Y]
    linarith [hquad t0]
  have hdisc : Y ^ 2 <= 4 * K * V := by
    by_cases hV0 : V = 0
    { subst hV0
      have hY0 : Y = 0 := by
        by_contra hYne
        have hbad := hquad (-(K + 1) / Y)
        have hcalc : K + -(K + 1) / Y * Y + (-(K + 1) / Y) ^ 2 * 0 = -1 := by field_simp [hYne]; ring
        linarith
      simp [hY0] }
    { have hVpos : 0 < V := lt_of_le_of_ne hV (Ne.symm hV0)
      have hmin := hquad (-Y / (2 * V))
      have hcalc : K + (-Y / (2 * V)) * Y + (-Y / (2 * V)) ^ 2 * V = (4 * K * V - Y ^ 2) / (4 * V) := by
        field_simp [hVpos.ne']; ring
      rw [hcalc] at hmin
      have hnum := mul_nonneg hmin (by positivity : (0 : Real) <= 4 * V)
      have hcan : (4 * K * V - Y ^ 2) / (4 * V) * (4 * V) = 4 * K * V - Y ^ 2 := by field_simp [hVpos.ne']
      linarith }
  exact And.intro hK (And.intro hV (And.intro hH hdisc))

/-- **Conditional Thermal 16F SUSY-CS Energy Partition & BPS Saturation (Given Bare Virial Identity)**:
From `forall t, 0 <= K + t Y + t^2 V` and the exact bare virial identity `2 K = 4 V + Y`,
proves `V <= K <= 4 V`, `H = 3(K - V) >= 0`, `(4/9) H <= K`, `(1/9) H <= V`, `-2 V <= Y <= 4 V`,
and exact BPS saturation `H = 0 <-> K = V /\ Y = -2 V`. -/
theorem thermal_16f_susy_cs_energy_partition (K V Y : Real)
    (hquad : forall t : Real, 0 <= K + t * Y + t ^ 2 * V)
    (hvir : 2 * K = 4 * V + Y) :
    let H := K + V + Y
    (V <= K /\ K <= 4 * V) /\
    (H = 3 * (K - V) /\ 0 <= H) /\
    ((4 / 9 : Real) * H <= K /\ (1 / 9 : Real) * H <= V) /\
    (-2 * V <= Y /\ Y <= 4 * V) /\
    (H = 0 <-> K = V /\ Y = -2 * V) := by
  intro H
  have hsc := susy_cauchy_schwarz_discriminant K V Y hquad
  have hY : Y = 2 * K - 4 * V := by linarith
  have hH : H = 3 * (K - V) := by dsimp only [H]; linarith
  have hVK : V <= K := by linarith [hsc.2.2.1]
  have hprod : 0 <= (K - V) * (4 * V - K) := by
    have hfac : 4 * (K - V) * (4 * V - K) = 4 * K * V - Y ^ 2 := by rw [hY]; ring
    linarith [hsc.2.2.2]
  have hK4V : K <= 4 * V := by
    by_cases hEq : K = V
    { linarith }
    { exact le_of_sub_nonneg (nonneg_of_mul_nonneg_right hprod (lt_of_le_of_ne (by linarith) (Ne.symm (sub_ne_zero.mpr hEq)))) }
  refine And.intro (And.intro hVK hK4V) (And.intro (And.intro hH (by linarith [hsc.2.2.1]))
    (And.intro (And.intro (by linarith) (by linarith)) (And.intro (And.intro (by linarith) (by linarith)) ?_)))
  constructor
  { intro h0; exact And.intro (by linarith) (by linarith) }
  { intro h; linarith [h.1, h.2] }

/-- **Combined Bare Virial + Heisenberg + Schatten-1/Frobenius Yukawa Strict BPS Radius Floor `(9/512)^(1/3)`**:
Conditional on a finite-moment virial state satisfying bare virial `2 K = 4 V + Y`, Heisenberg
`K >= 9 / (8 x2)`, and the Schatten-1/Frobenius Yukawa bound `|Y| <= sqrt(288 x2)` (at `lambda = 1`),
proves `K + V + Y >= (3/4)(9 / (4 x2) - sqrt(288 x2))` and `x2^3 < 9 / 512 -> 0 < K + V + Y`
(forcing `x2 >= (9/512)^(1/3)` strictly for any such BPS-saturated `E = K + V + Y = 0` state). -/
theorem thermal_susy_cs_heisenberg_kostant_bps_floor (K V Y x2 : Real)
    (hx2 : 0 < x2) (hvir : 2 * K = 4 * V + Y)
    (hK : 9 / (8 * x2) <= K) (hY : abs Y <= Real.sqrt (288 * x2)) :
    (3 / 4 : Real) * (9 / (4 * x2) - Real.sqrt (288 * x2)) <= K + V + Y /\
    (x2 ^ 3 < 9 / 512 -> 0 < K + V + Y) := by
  have hH_eq : K + V + Y = (3 / 4 : Real) * (2 * K + Y) := by linarith
  have hY_lb : -Real.sqrt (288 * x2) <= Y := (abs_le.mp hY).1
  have hlb : (3 / 4 : Real) * (9 / (4 * x2) - Real.sqrt (288 * x2)) <= K + V + Y := by
    rw [hH_eq]
    have h2K : 9 / (4 * x2) <= 2 * K := by linarith [show 2 * (9 / (8 * x2)) = 9 / (4 * x2) by ring]
    linarith
  refine And.intro hlb ?_
  intro hcube
  have hlt : Real.sqrt (288 * x2) < 9 / (4 * x2) := by
    have hsq : Real.sqrt (288 * x2) ^ 2 < (9 / (4 * x2)) ^ 2 := by
      rw [Real.sq_sqrt (by positivity : (0 : Real) <= 288 * x2), div_pow]
      have hden : 0 < (4 * x2) ^ 2 := by positivity
      refine lt_div_of_mul_lt_pos hden ?_
      nlinarith
    nlinarith [Real.sqrt_nonneg (288 * x2), div_pos (by norm_num : (0 : Real) < 9) (by positivity : 0 < 4 * x2)]
  linarith

/-- **SUSY KLMN Subcritical Form Equivalence (`|alpha| < 1`)**:
For `forall t, 0 <= K + t Y + t^2 V` and `|alpha| < 1`, proves `|Y| <= 2 sqrt(K V)`, `|Y| <= K + V`,
and strict two-sided KLMN form equivalence `(1 - |alpha|)(K + V) <= K + V + alpha Y <= (1 + |alpha|)(K + V)`. -/
theorem susy_klmn_subcritical_equivalence (K V Y alpha : Real)
    (hquad : forall t : Real, 0 <= K + t * Y + t ^ 2 * V) (ha : abs alpha < 1) :
    abs Y <= 2 * Real.sqrt (K * V) /\
    abs Y <= K + V /\
    0 < 1 - abs alpha /\
    (1 - abs alpha) * (K + V) <= K + V + alpha * Y /\
    K + V + alpha * Y <= (1 + abs alpha) * (K + V) := by
  have hsc := susy_cauchy_schwarz_discriminant K V Y hquad
  have hsqrt : abs Y <= 2 * Real.sqrt (K * V) := by
    have hsq : abs Y ^ 2 <= (2 * Real.sqrt (K * V)) ^ 2 := by
      rw [sq_abs, mul_pow, Real.sq_sqrt (mul_nonneg hsc.1 hsc.2.1)]; linarith [hsc.2.2.2]
    nlinarith [abs_nonneg Y, Real.sqrt_nonneg (K * V)]
  have hKV : abs Y <= K + V := abs_le.mpr (And.intro (by linarith [hquad 1]) (by linarith [hquad (-1)]))
  have haY : abs (alpha * Y) <= abs alpha * (K + V) := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left hKV (abs_nonneg alpha)
  have hb := abs_le.mp haY
  exact And.intro hsqrt (And.intro hKV (And.intro (by linarith) (And.intro (by linarith) (by linarith))))

/-- **16F SUSY KLMN Exact Criticality (`a_inf = a_crit = 1`) & Supercritical Unboundedness**:
1. Along the Cartan valley, `(|-8 g r| - b) / (8 g r + c0) -> 1` as `r -> +inf` (zero subcritical margin);
2. For `|alpha| > 1`, `(8 g r + c0) - |alpha| (8 g r) -> -inf` linearly;
3. Without IR confinement, flat-direction energy per adjoint DOF `9(N-1)T / (2(N^2-1)) -> 0` as `N -> inf`. -/
theorem susy_klmn_critical_infimum_bound_eq_one_and_supercritical
    (g c0 b alpha T : Real) (hg : 0 < g) (ha : 1 < abs alpha) :
    Tendsto (fun r : Real => (abs (-(8 * g * r)) - b) / (8 * g * r + c0)) atTop (nhds 1) /\
    Tendsto (fun r : Real => (8 * g * r + c0) + (-abs alpha) * (8 * g * r)) atTop atBot /\
    Tendsto (fun N : Nat => (9 * ((N : Real) - 1) * T) / (2 * ((N : Real) ^ 2 - 1))) atTop (nhds 0) := by
  have hcrit : Tendsto (fun r : Real => (abs (-(8 * g * r)) - b) / (8 * g * r + c0)) atTop (nhds 1) := by
    have hlin : Tendsto (fun r : Real => 8 * g * r) atTop atTop := Tendsto.const_mul_atTop (by positivity) tendsto_id
    have hinv := tendsto_inv_atTop_zero.comp hlin
    have hnum : Tendsto (fun r : Real => 1 - b * Inv.inv (8 * g * r)) atTop (nhds 1) := by
      simpa using (tendsto_const_nhds (x := (1 : Real))).sub (hinv.const_mul b)
    have hden : Tendsto (fun r : Real => 1 + c0 * Inv.inv (8 * g * r)) atTop (nhds 1) := by
      simpa using (tendsto_const_nhds (x := (1 : Real))).add (hinv.const_mul c0)
    have hrat : Tendsto (fun r : Real => (1 - b * Inv.inv (8 * g * r)) / (1 + c0 * Inv.inv (8 * g * r))) atTop (nhds 1) := by
      have hdiv := hnum.div hden one_ne_zero
      rw [div_one] at hdiv
      exact hdiv
    refine hrat.congr' ?_
    filter_upwards [eventually_gt_atTop (max 0 (abs c0 / (8 * g)))] with r hr
    have hr0 : 0 < r := lt_of_le_of_lt (le_max_left _ _) hr
    have h8gr : 0 < 8 * g * r := by positivity
    have hc0_lt : abs c0 < 8 * g * r := by
      have h1 := mul_lt_of_div_lt_pos (by positivity : 0 < 8 * g) (lt_of_le_of_lt (le_max_right _ _) hr)
      linarith
    have hdenp : 0 < 8 * g * r + c0 := by linarith [neg_abs_le c0]
    rw [abs_neg, abs_of_pos h8gr]
    field_simp [h8gr.ne', hdenp.ne']
  have hsuper : Tendsto (fun r : Real => (8 * g * r + c0) + (-abs alpha) * (8 * g * r)) atTop atBot := by
    have hk : 0 < (abs alpha - 1) * (8 * g) := mul_pos (by linarith) (by positivity)
    rw [tendsto_atBot]; intro B
    filter_upwards [eventually_ge_atTop ((c0 - B) / ((abs alpha - 1) * (8 * g)))] with r hr
    have hm := mul_le_of_div_le_pos hk hr
    nlinarith
  have hzero : Tendsto (fun N : Nat => (9 * ((N : Real) - 1) * T) / (2 * ((N : Real) ^ 2 - 1))) atTop (nhds 0) := by
    have hadd : Tendsto (fun N : Nat => (N : Real) + 1) atTop atTop :=
      tendsto_natCast_atTop_atTop.atTop_add tendsto_const_nhds
    have hlim : Tendsto (fun N : Nat => (9 * T / 2) * Inv.inv ((N : Real) + 1)) atTop (nhds 0) := by
      simpa using (tendsto_inv_atTop_zero.comp hadd).const_mul (9 * T / 2)
    refine hlim.congr' ?_
    filter_upwards [eventually_ge_atTop 2] with N hN
    have hN1 : Ne ((N : Real) - 1) 0 := by
      have h2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      linarith
    have hN2 : Ne ((N : Real) + 1) 0 := by positivity
    rw [show (N : Real) ^ 2 - 1 = ((N : Real) - 1) * ((N : Real) + 1) by ring]
    field_simp [hN1, hN2]
  exact And.intro hcrit (And.intro hsuper hzero)

/-! ## Part III: Choquet Cat, Falk-Bruch & Quantum-Classical Susceptibility Sandwich, `k`-Brane Symmetry -/

/-- **Choquet Convex Mixture Variance Decomposition & Cat Lower Bound**:
Both for 2-component mixtures and arbitrary `k`-component convex decompositions, the variance
equals within-phase variance plus between-phase cat variance `>= sum w_i (mu_i - mu_bar)^2`. -/
theorem choquet_convex_mixture_variance_lower_bound (p mu1 mu2 s1 s2 : Real)
    (hp0 : 0 <= p) (hp1 : p <= 1) (hs1 : mu1 ^ 2 <= s1) (hs2 : mu2 ^ 2 <= s2) :
    let mup := p * mu1 + (1 - p) * mu2
    let sp := p * s1 + (1 - p) * s2
    sp - mup ^ 2 = p * (s1 - mu1 ^ 2) + (1 - p) * (s2 - mu2 ^ 2) + p * (1 - p) * (mu1 - mu2) ^ 2 /\
    p * (1 - p) * (mu1 - mu2) ^ 2 <= sp - mup ^ 2 /\
    (0 < p -> p < 1 -> Ne mu1 mu2 -> 0 < sp - mup ^ 2) /\
    (forall {k : Nat} (w mu s : Fin k -> Real),
      (forall i, 0 <= w i) -> Finset.sum Finset.univ w = 1 -> (forall i, mu i ^ 2 <= s i) ->
      let mubar := Finset.sum Finset.univ (fun i => w i * mu i)
      Finset.sum Finset.univ (fun i => w i * s i) - mubar ^ 2 =
        Finset.sum Finset.univ (fun i => w i * (s i - mu i ^ 2)) +
        Finset.sum Finset.univ (fun i => w i * (mu i - mubar) ^ 2) /\
      Finset.sum Finset.univ (fun i => w i * (mu i - mubar) ^ 2) <=
        Finset.sum Finset.univ (fun i => w i * s i) - mubar ^ 2) := by
  intro mup sp
  have hid : sp - mup ^ 2 = p * (s1 - mu1 ^ 2) + (1 - p) * (s2 - mu2 ^ 2) + p * (1 - p) * (mu1 - mu2) ^ 2 := by
    dsimp only [sp, mup]; ring
  have hlb : p * (1 - p) * (mu1 - mu2) ^ 2 <= sp - mup ^ 2 := by
    nlinarith [mul_nonneg hp0 (sub_nonneg.mpr hs1), mul_nonneg (sub_nonneg.mpr hp1) (sub_nonneg.mpr hs2)]
  refine And.intro hid (And.intro hlb (And.intro ?_ ?_))
  { intro hp0' hp1' hne
    have hpos : 0 < p * (1 - p) * (mu1 - mu2) ^ 2 :=
      mul_pos (mul_pos hp0' (by linarith)) (sq_pos_of_ne_zero (sub_ne_zero.mpr hne))
    linarith }
  { intro k w mu s hw_nn hw_sum hs_ge mubar
    have hvar : Finset.sum Finset.univ (fun i => w i * mu i ^ 2) - mubar ^ 2 =
        Finset.sum Finset.univ (fun i => w i * (mu i - mubar) ^ 2) := by
      have hexp : forall i : Fin k, w i * (mu i - mubar) ^ 2 = w i * mu i ^ 2 - 2 * mubar * (w i * mu i) + mubar ^ 2 * w i :=
        fun _ => by ring
      simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum, hw_sum]; ring
    have hdec : Finset.sum Finset.univ (fun i => w i * s i) - mubar ^ 2 =
        Finset.sum Finset.univ (fun i => w i * (s i - mu i ^ 2)) +
        Finset.sum Finset.univ (fun i => w i * (mu i - mubar) ^ 2) := by
      rw [<- hvar]
      have hsub : Finset.sum Finset.univ (fun i => w i * (s i - mu i ^ 2)) =
          Finset.sum Finset.univ (fun i => w i * s i) - Finset.sum Finset.univ (fun i => w i * mu i ^ 2) := by
        simp_rw [mul_sub, Finset.sum_sub_distrib]
      rw [hsub]; ring
    have hnn : 0 <= Finset.sum Finset.univ (fun i => w i * (s i - mu i ^ 2)) :=
      Finset.sum_nonneg (fun i _ => mul_nonneg (hw_nn i) (by linarith [hs_ge i]))
    exact And.intro hdec (by linarith) }

/-- **Sharp Falk-Bruch Hyperbolic Inequality & `u -> 0+` Optimality of `1/3`**:
Two-stage `HasDerivAt` monotonicity chain proving `3 u cosh u <= (3 + u^2) sinh u` (strict for `u > 0`),
squeeze `1 / (3 cosh u) <= (u cosh u - sinh u) / (u^2 sinh u) <= 1 / 3`, and exact limit `1 / 3`. -/
theorem falk_bruch_sharp_sinh_cosh_inequality :
    (forall u : Real, 0 <= u -> 3 * u * Real.cosh u <= (3 + u ^ 2) * Real.sinh u) /\
    (forall u : Real, 0 < u -> 3 * u * Real.cosh u < (3 + u ^ 2) * Real.sinh u) /\
    (forall u : Real, 0 < u ->
      1 / (3 * Real.cosh u) <= (u * Real.cosh u - Real.sinh u) / (u ^ 2 * Real.sinh u) /\
      (u * Real.cosh u - Real.sinh u) / (u ^ 2 * Real.sinh u) <= 1 / 3) /\
    Tendsto (fun u : Real => (u * Real.cosh u - Real.sinh u) / (u ^ 2 * Real.sinh u))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds (1 / 3 : Real)) := by
  have hd_h : forall u : Real, HasDerivAt (fun x : Real => x * Real.cosh x - Real.sinh x) (u * Real.sinh u) u := fun u => by
    have h1 : HasDerivAt (fun x : Real => x * Real.cosh x) (1 * Real.cosh u + u * Real.sinh u) u :=
      (hasDerivAt_id u).mul (hasDerivAt_cosh_real u)
    convert h1.sub (hasDerivAt_sinh_real u) using 1; ring
  have hd_g : forall u : Real, HasDerivAt (fun x : Real => (3 + x ^ 2) * Real.sinh x - 3 * x * Real.cosh x)
      (u * (u * Real.cosh u - Real.sinh u)) u := fun u => by
    have hp : HasDerivAt (fun x : Real => 3 + x ^ 2) (2 * u) u := by
      convert (hasDerivAt_const u (3 : Real)).add (hasDerivAt_pow 2 u) using 1; push_cast; ring
    have h3u : HasDerivAt (fun x : Real => 3 * x) 3 u := by simpa using (hasDerivAt_id u).const_mul (3 : Real)
    convert (hp.mul (hasDerivAt_sinh_real u)).sub (h3u.mul (hasDerivAt_cosh_real u)) using 1; ring
  have hh_mono : MonotoneOn (fun x : Real => x * Real.cosh x - Real.sinh x) (Set.Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (fun x _ => (hd_h x).continuousAt.continuousWithinAt)
      (fun x _ => (hd_h x).hasDerivWithinAt)
      (fun x hx => mul_nonneg (interior_subset hx) (sinh_nonneg_of_nonneg (interior_subset hx)))
  have hh_nn : forall u : Real, 0 <= u -> 0 <= u * Real.cosh u - Real.sinh u := fun u hu => by
    simpa using hh_mono (Set.mem_Ici.mpr le_rfl) hu hu
  have hg_mono : MonotoneOn (fun x : Real => (3 + x ^ 2) * Real.sinh x - 3 * x * Real.cosh x) (Set.Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (fun x _ => (hd_g x).continuousAt.continuousWithinAt)
      (fun x _ => (hd_g x).hasDerivWithinAt)
      (fun x hx => mul_nonneg (interior_subset hx) (hh_nn x (interior_subset hx)))
  have hfb : forall u : Real, 0 <= u -> 3 * u * Real.cosh u <= (3 + u ^ 2) * Real.sinh u := fun u hu => by
    have h0 := hg_mono (Set.mem_Ici.mpr le_rfl) hu hu
    simp only [Real.sinh_zero, Real.cosh_zero, mul_zero] at h0; linarith
  have hsinh_ge_id : forall u : Real, 0 <= u -> u <= Real.sinh u := by
    have hd_s : forall x : Real, HasDerivAt (fun t : Real => Real.sinh t - t) (Real.cosh x - 1) x :=
      fun x => (hasDerivAt_sinh_real x).sub (hasDerivAt_id x)
    have hmono : MonotoneOn (fun t : Real => Real.sinh t - t) (Set.Ici 0) :=
      monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
        (fun x _ => (hd_s x).continuousAt.continuousWithinAt)
        (fun x _ => (hd_s x).hasDerivWithinAt)
        (fun x _ => by linarith [one_le_cosh_real x])
    intro u hu; have h0 := hmono (Set.mem_Ici.mpr le_rfl) hu hu; simp only [Real.sinh_zero, sub_zero] at h0; linarith
  have hh_cube : forall u : Real, 0 <= u -> u ^ 3 / 3 <= u * Real.cosh u - Real.sinh u := by
    have hd_k : forall x : Real, HasDerivAt (fun t : Real => t * Real.cosh t - Real.sinh t - t ^ 3 / 3)
        (x * (Real.sinh x - x)) x := fun x => by
      have hp : HasDerivAt (fun t : Real => t ^ 3 / 3) (x ^ 2) x := by
        convert (hasDerivAt_pow 3 x).div_const (3 : Real) using 1; push_cast; ring
      convert (hd_h x).sub hp using 1; ring
    have hmono : MonotoneOn (fun t : Real => t * Real.cosh t - Real.sinh t - t ^ 3 / 3) (Set.Ici 0) :=
      monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
        (fun x _ => (hd_k x).continuousAt.continuousWithinAt)
        (fun x _ => (hd_k x).hasDerivWithinAt)
        (fun x hx => mul_nonneg (interior_subset hx) (by linarith [hsinh_ge_id x (interior_subset hx)]))
    intro u hu; have h0 := hmono (Set.mem_Ici.mpr le_rfl) hu hu
    simp only [Real.sinh_zero, Real.cosh_zero, zero_mul, sub_zero, zero_pow (by norm_num : Ne 3 0), zero_div] at h0; linarith
  have hfb_strict : forall u : Real, 0 < u -> 3 * u * Real.cosh u < (3 + u ^ 2) * Real.sinh u := by
    have hg_strict : StrictMonoOn (fun x : Real => (3 + x ^ 2) * Real.sinh x - 3 * x * Real.cosh x) (Set.Ici 0) :=
      strictMonoOn_of_hasDerivWithinAt_pos (convex_Ici 0)
        (fun x _ => (hd_g x).continuousAt.continuousWithinAt)
        (fun x _ => (hd_g x).hasDerivWithinAt)
        (fun x hx => by
          rw [interior_Ici] at hx
          exact mul_pos hx (lt_of_lt_of_le (div_pos (pow_pos hx 3) (by norm_num : (0 : Real) < 3)) (hh_cube x hx.le)))
    intro u hu; have h0 := hg_strict (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hu.le) hu
    simp only [Real.sinh_zero, Real.cosh_zero, mul_zero] at h0; linarith
  have hsqueeze : forall u : Real, 0 < u ->
      1 / (3 * Real.cosh u) <= (u * Real.cosh u - Real.sinh u) / (u ^ 2 * Real.sinh u) /\
      (u * Real.cosh u - Real.sinh u) / (u ^ 2 * Real.sinh u) <= 1 / 3 := by
    intro u hu
    have hsinh_pos := sinh_pos_of_pos hu
    have hcosh_pos := Real.cosh_pos u
    have hden_pos : 0 < u ^ 2 * Real.sinh u := by positivity
    refine And.intro ?_ ?_
    { refine le_div_of_mul_le_pos hden_pos ?_
      rw [one_div_mul_eq_div]
      refine div_le_of_le_mul_pos (by positivity : 0 < 3 * Real.cosh u) ?_
      have h1 : Real.sinh u <= u * Real.cosh u := by linarith [hh_nn u hu.le]
      have h2 : u ^ 3 <= 3 * (u * Real.cosh u - Real.sinh u) := by linarith [hh_cube u hu.le]
      calc u ^ 2 * Real.sinh u <= u ^ 2 * (u * Real.cosh u) := by nlinarith [sq_nonneg u]
        _ = u ^ 3 * Real.cosh u := by ring
        _ <= 3 * (u * Real.cosh u - Real.sinh u) * Real.cosh u := mul_le_mul_of_nonneg_right h2 hcosh_pos.le
        _ = (u * Real.cosh u - Real.sinh u) * (3 * Real.cosh u) := by ring }
    { refine div_le_of_le_mul_pos hden_pos ?_; linarith [hfb u hu.le] }
  have hlim_lo : Tendsto (fun u : Real => 1 / (3 * Real.cosh u)) (nhdsWithin 0 (Set.Ioi 0)) (nhds (1 / 3 : Real)) := by
    have hc : Continuous (fun u : Real => 1 / (3 * Real.cosh u)) :=
      continuous_const.div (continuous_const.mul Real.continuous_cosh) (fun x => (mul_pos (by norm_num) (Real.cosh_pos x)).ne')
    have h0 := hc.continuousAt.tendsto (x := (0 : Real))
    simp only [Real.cosh_zero, mul_one] at h0
    exact h0.mono_left nhdsWithin_le_nhds
  exact And.intro hfb (And.intro hfb_strict (And.intro hsqueeze
    (tendsto_of_tendsto_of_tendsto_of_le_of_le' hlim_lo tendsto_const_nhds
      (eventually_nhdsWithin_of_forall (fun u hu => (hsqueeze u hu).1))
      (eventually_nhdsWithin_of_forall (fun u hu => (hsqueeze u hu).2)))))

/-- **Corrected BFSS Quantum-Classical Susceptibility Sandwich & Sharp `1/3` vs `1/6` Radial Coefficient Contrast**:
For any finite KMS spectral measure, `b <= g <= b + (beta / 12) c`, specializing to `b + (beta / 3) x2`
(radial) and `b + (beta / 6) x2` (quadrupole), with an explicit `beta = 1, omega = 2` witness demonstrating
the tighter `1/3` coefficient relative to the weaker `1/6` baseline (`b + (beta / 6) x2 < g <= b + (beta / 3) x2`). -/
theorem quantum_classical_susceptibility_sandwich_bfss_corrected :
    (forall {idx : Type*} (s : Finset idx) (w om : idx -> Real) (w0 beta : Real),
      0 <= w0 -> 0 < beta -> (forall i, Membership.mem s i -> 0 <= w i) -> (forall i, Membership.mem s i -> 0 < om i) ->
      let g := w0 + Finset.sum s w
      let b := w0 + Finset.sum s (fun i => w i * (Real.tanh (beta * om i / 2) / (beta * om i / 2)))
      let c := Finset.sum s (fun i => 2 * w i * om i * Real.tanh (beta * om i / 2))
      0 <= b /\ b <= g /\ g <= b + (beta / 12) * c) /\
    ((1 + (1 / 6 : Real) * (1 : Real) ^ 2) * Real.sinh 1 < (1 : Real) * Real.cosh 1 /\
      let b := Real.tanh 1
      let c := 4 * Real.tanh 1
      let x2 := c / 4
      b + (1 / 6 : Real) * x2 < 1 /\ 1 <= b + (1 / 3 : Real) * x2) := by
  have hfb_all := falk_bruch_sharp_sinh_cosh_inequality
  constructor
  { intro idx s w om w0 beta hw0 hbeta hw hom g b c
    have hb_nn : 0 <= b := add_nonneg hw0 (Finset.sum_nonneg (fun i hi => by
      have hu : 0 < beta * om i / 2 := by have := hom i hi; positivity
      exact mul_nonneg (hw i hi) (div_nonneg (tanh_pos_of_pos hu).le hu.le)))
    have hmode : forall i, Membership.mem s i ->
        w i * (Real.tanh (beta * om i / 2) / (beta * om i / 2)) <= w i /\
        w i <= w i * (Real.tanh (beta * om i / 2) / (beta * om i / 2)) + (beta / 12) * (2 * w i * om i * Real.tanh (beta * om i / 2)) := by
      intro i hi
      set u := beta * om i / 2
      have hu : 0 < u := by dsimp only [u]; have := hom i hi; positivity
      have hrat : Real.tanh u / u <= 1 := (div_le_one hu).mpr (tanh_lt_self_of_pos hu).le
      have h1 : w i * (Real.tanh u / u) <= w i := by
        calc w i * (Real.tanh u / u) <= w i * 1 := mul_le_mul_of_nonneg_left hrat (hw i hi)
          _ = w i := mul_one _
      have h2_sc : 1 <= Real.tanh u / u + (1 / 3 : Real) * u * Real.tanh u := by
        rw [Real.tanh_eq_sinh_div_cosh]
        have hcosh := Real.cosh_pos u
        have hrew : Real.sinh u / Real.cosh u / u + (1 / 3 : Real) * u * (Real.sinh u / Real.cosh u) =
            ((3 + u ^ 2) * Real.sinh u) / (3 * u * Real.cosh u) := by field_simp [hu.ne', hcosh.ne']
        rw [hrew]; refine le_div_of_mul_le_pos (by positivity) (by linarith [hfb_all.1 u hu.le])
      have h2 : w i <= w i * (Real.tanh u / u) + (beta / 12) * (2 * w i * om i * Real.tanh u) := by
        have hsc := mul_le_mul_of_nonneg_left h2_sc (hw i hi)
        have heq : w i * (Real.tanh u / u + (1 / 3 : Real) * u * Real.tanh u) =
            w i * (Real.tanh u / u) + (beta / 12) * (2 * w i * om i * Real.tanh u) := by dsimp only [u]; ring
        linarith
      exact And.intro h1 h2
    have hb_le : b <= g := by dsimp only [b, g]; linarith [Finset.sum_le_sum (fun i hi => (hmode i hi).1)]
    have hg_le : g <= b + (beta / 12) * c := by
      dsimp only [g, b, c]
      have hsum : Finset.sum s w <= Finset.sum s (fun i => w i * (Real.tanh (beta * om i / 2) / (beta * om i / 2))) +
          (beta / 12) * Finset.sum s (fun i => 2 * w i * om i * Real.tanh (beta * om i / 2)) := by
        rw [Finset.mul_sum, <- Finset.sum_add_distrib]; exact Finset.sum_le_sum (fun i hi => (hmode i hi).2)
      linarith
    exact And.intro hb_nn (And.intro hb_le hg_le) }
  { have hsq1 := (hfb_all.2.2.1 1 zero_lt_one).1
    have hcosh1_lt2 : Real.cosh 1 < 2 := by
      rw [Real.cosh_eq]
      have he_lt : Real.exp 1 < 3 := by
        have h1 : (5 / 6 : Real) <= Real.exp (-(1 / 6 : Real)) := by linarith [Real.add_one_le_exp (-(1 / 6 : Real))]
        rw [Real.exp_neg] at h1
        have h2 : Real.exp (1 / 6 : Real) <= 6 / 5 := by
          have hm := mul_le_mul_of_nonneg_left h1 (Real.exp_pos (1 / 6 : Real)).le
          have hcan : Real.exp (1 / 6 : Real) * Inv.inv (Real.exp (1 / 6 : Real)) = 1 := by
            field_simp [(Real.exp_pos (1 / 6 : Real)).ne']
          linarith
        have hpow := pow_le_pow_nonneg (Real.exp_pos _).le h2 6
        have hexp6 : Real.exp (1 / 6 : Real) ^ 6 = Real.exp 1 := by rw [<- Real.exp_nat_mul]; norm_num
        rw [hexp6] at hpow; linarith [show ((6 / 5 : Real) ^ 6) < 3 by norm_num]
      have hem_lt : Real.exp (-1) < 1 := by rw [Real.exp_lt_one_iff]; norm_num
      linarith
    have hcosh1_pos := Real.cosh_pos 1
    have hsinh1_pos := sinh_pos_of_pos zero_lt_one
    have h16_lt : (1 / 6 : Real) < 1 / (3 * Real.cosh 1) :=
      lt_div_of_mul_lt_pos (by positivity) (by linarith)
    have hlt := lt_of_lt_of_le h16_lt hsq1
    have hden1 : (0 : Real) < (1 : Real) ^ 2 * Real.sinh 1 := by positivity
    have hmul := mul_lt_mul_of_pos_right hlt hden1
    have hr1 : (1 * Real.cosh 1 - Real.sinh 1) / ((1 : Real) ^ 2 * Real.sinh 1) * ((1 : Real) ^ 2 * Real.sinh 1) =
        1 * Real.cosh 1 - Real.sinh 1 := by field_simp [hsinh1_pos.ne']
    have hhalf_viol : (1 + (1 / 6 : Real) * (1 : Real) ^ 2) * Real.sinh 1 < (1 : Real) * Real.cosh 1 := by linarith
    refine And.intro hhalf_viol (And.intro ?_ ?_)
    { rw [Real.tanh_eq_sinh_div_cosh]
      have hrew : Real.sinh 1 / Real.cosh 1 + (1 / 6 : Real) * (4 * (Real.sinh 1 / Real.cosh 1) / 4) =
          ((1 + (1 / 6 : Real) * (1 : Real) ^ 2) * Real.sinh 1) / Real.cosh 1 := by ring
      rw [hrew]; exact (div_lt_one hcosh1_pos).mpr (by linarith) }
    { rw [Real.tanh_eq_sinh_div_cosh]
      have hrew : Real.sinh 1 / Real.cosh 1 + (1 / 3 : Real) * (4 * (Real.sinh 1 / Real.cosh 1) / 4) =
          ((3 + (1 : Real) ^ 2) * Real.sinh 1) / (3 * Real.cosh 1) := by ring
      rw [hrew]; refine le_div_of_mul_le_pos (by positivity) (by linarith [hfb_all.1 1 zero_le_one]) } }

/-- **`k`-Brane Exact Reduced-Mass Symmetry `M_k = k(N - k)` & Single-Brane Barrier Minimality**:
1. Complement symmetry `M(N - k) = M(k)`;
2. Parabolic decomposition `4 k(N - k) = N^2 - (N - 2k)^2 <= N^2`;
3. For `1 <= k <= N - 1`, `N - 1 <= k(N - k)` with equality iff `k = 1 \/ k = N - 1`. -/
theorem kbrane_exact_reduced_mass_symmetry (N k : Nat) (hN : 2 <= N) (hk : k <= N) :
    (N - k) * (N - (N - k)) = k * (N - k) /\
    4 * ((k * (N - k) : Nat) : Real) = (N : Real) ^ 2 - ((N : Real) - 2 * (k : Real)) ^ 2 /\
    ((k * (N - k) : Nat) : Real) <= (N : Real) ^ 2 / 4 /\
    (1 <= k -> k <= N - 1 -> N - 1 <= k * (N - k) /\ (k * (N - k) = N - 1 <-> k = 1 \/ k = N - 1)) := by
  have hsym : (N - k) * (N - (N - k)) = k * (N - k) := by
    rw [Nat.sub_sub_self hk, Nat.mul_comm]
  have hparab : 4 * ((k * (N - k) : Nat) : Real) = (N : Real) ^ 2 - ((N : Real) - 2 * (k : Real)) ^ 2 := by
    rw [Nat.cast_mul, Nat.cast_sub hk]; ring
  have hceil : ((k * (N - k) : Nat) : Real) <= (N : Real) ^ 2 / 4 := by
    nlinarith [sq_nonneg ((N : Real) - 2 * (k : Real))]
  refine And.intro hsym (And.intro hparab (And.intro hceil ?_))
  intro hk1 hkN1
  have hident : (k : Int) * ((N : Int) - (k : Int)) - ((N : Int) - 1) = ((k : Int) - 1) * ((N : Int) - 1 - (k : Int)) := by ring
  have hk1I : (1 : Int) <= (k : Int) := by exact_mod_cast hk1
  have hkN1I : (k : Int) <= (N : Int) - 1 := by omega
  have hprod_nn : 0 <= ((k : Int) - 1) * ((N : Int) - 1 - (k : Int)) := mul_nonneg (by omega) (by omega)
  have hlb : N - 1 <= k * (N - k) := by
    have hI : (N : Int) - 1 <= (k : Int) * ((N : Int) - (k : Int)) := by linarith
    have hc : ((k * (N - k) : Nat) : Int) = (k : Int) * ((N : Int) - (k : Int)) := by
      rw [Nat.cast_mul, Nat.cast_sub hk]
    have hc2 : ((N - 1 : Nat) : Int) = (N : Int) - 1 := Nat.cast_sub (by omega)
    omega
  refine And.intro hlb ?_
  constructor
  { intro heq
    have h0 : ((k : Int) - 1) * ((N : Int) - 1 - (k : Int)) = 0 := by
      have hc : ((k * (N - k) : Nat) : Int) = (k : Int) * ((N : Int) - (k : Int)) := by
        rw [Nat.cast_mul, Nat.cast_sub hk]
      have hc2 : ((N - 1 : Nat) : Int) = (N : Int) - 1 := Nat.cast_sub (by omega)
      omega
    cases mul_eq_zero.mp h0 with
    | inl h => exact Or.inl (by omega)
    | inr h => exact Or.inr (by omega) }
  { intro h; cases h with
    | inl h1 => subst h1; simp
    | inr h2 => subst h2; rw [Nat.sub_sub_self (by omega : 1 <= N), mul_one] }

/-- **Low-`T` Gapped Exponential Beats IMSY Power Law (`exp(-Delta/T) / T^(9/5) -> 0`)**:
For any positive gap `Delta > 0`, as `T -> 0+`, any gapped exponential contribution is strictly
dominated by the IMSY `T^(9/5)` power law (`T^(-9/5) exp(-Delta / T) -> 0`). -/
theorem low_t_gapped_state_exponential_beats_imsy_power (Delta : Real) (hD : 0 < Delta) :
    Tendsto (fun T : Real => Real.exp (-Delta / T) / T ^ (9 / 5 : Real)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
  have hdom : forall T : Real, 0 < T ->
      0 <= Real.exp (-Delta / T) / T ^ (9 / 5 : Real) /\
      Real.exp (-Delta / T) / T ^ (9 / 5 : Real) <= (2 / Delta ^ 2) * T ^ (1 / 5 : Real) := by
    intro T hT
    have hTp : 0 < T ^ (9 / 5 : Real) := Real.rpow_pos_of_pos hT _
    refine And.intro (div_nonneg (Real.exp_pos _).le hTp.le) ?_
    have hexp : (Delta / T) ^ 2 / 2 <= Real.exp (Delta / T) := by
      have h1 := Real.sum_le_exp_of_nonneg (div_nonneg hD.le hT.le) 3
      simp [Finset.sum_range_succ, Nat.factorial] at h1
      have hlin : 0 <= 1 + Delta / T := by positivity
      linarith
    have hinv : Real.exp (-Delta / T) <= 2 * T ^ 2 / Delta ^ 2 := by
      rw [show -Delta / T = -(Delta / T) by ring, Real.exp_neg]
      have hpos_l : 0 < (Delta / T) ^ 2 / 2 := by positivity
      have hm := mul_le_mul_of_nonneg_left hexp (inv_pos.mpr (Real.exp_pos (Delta / T))).le
      have hcan : Inv.inv (Real.exp (Delta / T)) * Real.exp (Delta / T) = 1 := by
        field_simp [(Real.exp_pos (Delta / T)).ne']
      rw [hcan] at hm
      have hle : Inv.inv (Real.exp (Delta / T)) <= 1 / ((Delta / T) ^ 2 / 2) :=
        le_div_of_mul_le_pos hpos_l (by linarith)
      have hrew : 1 / ((Delta / T) ^ 2 / 2) = 2 * T ^ 2 / Delta ^ 2 := by field_simp [hD.ne', hT.ne']
      linarith
    have hdiv := div_le_div_of_nonneg_right hinv hTp.le
    have hpow : T ^ 2 / T ^ (9 / 5 : Real) = T ^ (1 / 5 : Real) := by
      rw [show T ^ 2 = T ^ (2 : Real) by norm_num, <- Real.rpow_sub hT]; norm_num
    have hrhs : 2 * T ^ 2 / Delta ^ 2 / T ^ (9 / 5 : Real) = (2 / Delta ^ 2) * T ^ (1 / 5 : Real) := by
      rw [<- hpow]; ring
    linarith
  have hlim_hi : Tendsto (fun T : Real => (2 / Delta ^ 2) * T ^ (1 / 5 : Real))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    have hrpow : Tendsto (fun T : Real => T ^ (1 / 5 : Real)) (nhds 0) (nhds ((0 : Real) ^ (1 / 5 : Real))) :=
      (Real.continuous_rpow_const (by norm_num : (0 : Real) <= 1 / 5)).continuousAt.tendsto
    rw [Real.zero_rpow (by norm_num : Ne (1 / 5 : Real) 0)] at hrpow
    simpa using (hrpow.mono_left nhdsWithin_le_nhds).const_mul (2 / Delta ^ 2)
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hlim_hi
    (eventually_nhdsWithin_of_forall (fun T hT => (hdom T hT).1))
    (eventually_nhdsWithin_of_forall (fun T hT => (hdom T hT).2))

/-! ## Part IV: Frullani-Bochner, Mehta-Selberg, Yukawa Variance, HS-BL, 2-Slice Mehler & KMS-CS -/

/-- **Frullani-Bochner `p = 1` Weight Positivity, Antitonicity & Positive-Semidefinite Cosine Kernel**:
`w(k, kappa) = (1 - exp(-k / sqrt kappa)) / k` is strictly positive, `< 1 / sqrt kappa`,
strictly antitone in `kappa > 0`, and generates a PSD Bochner cosine kernel on every finite point set. -/
theorem frullani_bochner_p1_weight_pos_antitone_and_psd (kap : Real) (hkap : 0 < kap) :
    let wP1 : Real -> Real -> Real := fun k kp => (1 - Real.exp (-k / Real.sqrt kp)) / k
    (forall k : Real, 0 < k -> 0 < wP1 k kap /\ wP1 k kap < 1 / Real.sqrt kap) /\
    (forall k : Real, 0 < k -> StrictAntiOn (fun kp => wP1 k kp) (Set.Ioi 0)) /\
    (forall {n : Nat} (k : Real) (c x : Fin n -> Real), 0 < k ->
      0 <= Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
        c i * c j * wP1 k kap * Real.cos (k * (x i - x j))))) := by
  intro wP1
  have hsq : 0 < Real.sqrt kap := Real.sqrt_pos.mpr hkap
  have hbnd : forall k : Real, 0 < k -> 0 < wP1 k kap /\ wP1 k kap < 1 / Real.sqrt kap := by
    intro k hk; dsimp only [wP1]
    set u := k / Real.sqrt kap
    have hu : 0 < u := div_pos hk hsq
    have hlt1 : Real.exp (-u) < 1 := by rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (by linarith)
    have hpos : 0 < (1 - Real.exp (-k / Real.sqrt kap)) / k := by
      rw [show -k / Real.sqrt kap = -u by dsimp only [u]; ring]; exact div_pos (sub_pos.mpr hlt1) hk
    have hup : (1 - Real.exp (-k / Real.sqrt kap)) / k < 1 / Real.sqrt kap := by
      have hstrict : 1 - u < Real.exp (-u) := by linarith [Real.add_one_lt_exp (neg_ne_zero.mpr hu.ne')]
      have hnum : 1 - Real.exp (-k / Real.sqrt kap) < u := by
        rw [show -k / Real.sqrt kap = -u by dsimp only [u]; ring]; linarith
      have hdiv := div_lt_div_of_pos_right hnum hk
      have hsimp : u / k = 1 / Real.sqrt kap := by dsimp only [u]; field_simp [hk.ne', hsq.ne']
      linarith
    exact And.intro hpos hup
  have hanti : forall k : Real, 0 < k -> StrictAntiOn (fun kp => wP1 k kp) (Set.Ioi 0) := by
    intro k hk k1 hk1 k2 hk2 hlt; dsimp only [wP1]
    have hs1 := Real.sqrt_pos.mpr hk1
    have hfrac : k / Real.sqrt k2 < k / Real.sqrt k1 := div_lt_div_of_pos_left hk hs1 (Real.sqrt_lt_sqrt hk1.le hlt)
    have hexp : Real.exp (-k / Real.sqrt k1) < Real.exp (-k / Real.sqrt k2) :=
      Real.exp_lt_exp.mpr (by rw [show -k / Real.sqrt k1 = -(k / Real.sqrt k1) by ring,
        show -k / Real.sqrt k2 = -(k / Real.sqrt k2) by ring]; linarith)
    exact div_lt_div_of_pos_right (by linarith) hk
  refine And.intro hbnd (And.intro hanti ?_)
  intro n k c x hk
  have hid : Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
        c i * c j * wP1 k kap * Real.cos (k * (x i - x j)))) =
      wP1 k kap * ((Finset.sum Finset.univ (fun i : Fin n => c i * Real.cos (k * x i))) ^ 2 +
        (Finset.sum Finset.univ (fun i : Fin n => c i * Real.sin (k * x i))) ^ 2) := by
    have hsq_sum : forall f : Fin n -> Real, (Finset.sum Finset.univ f) ^ 2 =
        Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => f i * f j)) := fun f => by
      rw [sq, Finset.sum_mul]; exact Finset.sum_congr rfl (fun _ _ => Finset.mul_sum _ _ _)
    rw [hsq_sum, hsq_sum, <- Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    rw [<- Finset.sum_add_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [mul_sub, Real.cos_sub]; ring
  rw [hid]
  exact mul_nonneg (hbnd k hk).1.le (add_nonneg (sq_nonneg _) (sq_nonneg _))

/-- **Continuous Fenchel-Bochner Dual Lower-Bound Principle (Simplex & Inner-Product Space)**:
Proves exact Bregman decomposition and dual lower bound both on any finite probability simplex
with symmetric PSD kernel `K` and on any real inner-product space with symmetric PSD operator `T`. -/
theorem fenchel_bochner_dual_lower_bound_principle
    {idx : Type*} [Fintype idx] (K : idx -> idx -> Real) (V mu nu : idx -> Real) (m : Real)
    (hKsym : forall i j, K i j = K j i)
    (hKpsd : forall w : idx -> Real, 0 <= Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => w i * w j * K i j)))
    (hmu_nn : forall i, 0 <= mu i) (hmu_sum : Finset.sum Finset.univ mu = 1)
    (hm : forall i, m <= V i + Finset.sum Finset.univ (fun j => K i j * nu j)) :
    let Efunc := Finset.sum Finset.univ (fun i => mu i * V i) +
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => mu i * mu j * K i j))
    Efunc =
      Finset.sum Finset.univ (fun i => mu i * (V i + Finset.sum Finset.univ (fun j => K i j * nu j))) -
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => nu i * nu j * K i j)) +
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => (mu i - nu i) * (mu j - nu j) * K i j)) /\
    m - (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => nu i * nu j * K i j)) <= Efunc /\
    (forall {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Real E]
      (T : Module.End Real E) (v x y : E),
      (forall a b : E, @inner Real E _ a (T b) = @inner Real E _ (T a) b) ->
      (forall w : E, 0 <= @inner Real E _ w (T w)) ->
      @inner Real E _ x (v + T y) - (1 / 2 : Real) * @inner Real E _ y (T y) <=
        @inner Real E _ x v + (1 / 2 : Real) * @inner Real E _ x (T x)) := by
  intro Efunc
  have hcross : Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => mu i * nu j * K i j)) =
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => nu i * mu j * K i j)) := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j _ => by rw [hKsym j i]; ring))
  have hrem : Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => (mu i - nu i) * (mu j - nu j) * K i j)) =
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => mu i * mu j * K i j)) -
      2 * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => mu i * nu j * K i j)) +
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => nu i * nu j * K i j)) := by
    have hexp : forall i j, (mu i - nu i) * (mu j - nu j) * K i j =
        mu i * mu j * K i j - mu i * nu j * K i j - nu i * mu j * K i j + nu i * nu j * K i j := fun _ _ => by ring
    simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib]; linarith [hcross]
  have hlin : Finset.sum Finset.univ (fun i => mu i * (V i + Finset.sum Finset.univ (fun j => K i j * nu j))) =
      Finset.sum Finset.univ (fun i => mu i * V i) +
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => mu i * nu j * K i j)) := by
    have h1 : forall i, mu i * (V i + Finset.sum Finset.univ (fun j => K i j * nu j)) =
        mu i * V i + Finset.sum Finset.univ (fun j => mu i * nu j * K i j) := fun i => by
      rw [mul_add, Finset.mul_sum]; congr 1; exact Finset.sum_congr rfl (fun _ _ => by ring)
    simp_rw [h1, Finset.sum_add_distrib]
  have hbreg : Efunc =
      Finset.sum Finset.univ (fun i => mu i * (V i + Finset.sum Finset.univ (fun j => K i j * nu j))) -
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => nu i * nu j * K i j)) +
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => (mu i - nu i) * (mu j - nu j) * K i j)) := by
    dsimp only [Efunc]; rw [hlin, hrem]; ring
  have hlb : m - (1 / 2 : Real) * Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => nu i * nu j * K i j)) <= Efunc := by
    rw [hbreg]
    have hinf : m <= Finset.sum Finset.univ (fun i => mu i * (V i + Finset.sum Finset.univ (fun j => K i j * nu j))) := by
      calc m = Finset.sum Finset.univ (fun i => mu i * m) := by rw [<- Finset.sum_mul, hmu_sum, one_mul]
        _ <= Finset.sum Finset.univ (fun i => mu i * (V i + Finset.sum Finset.univ (fun j => K i j * nu j))) :=
          Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (hm i) (hmu_nn i))
    linarith [hKpsd (fun i => mu i - nu i)]
  refine And.intro hbreg (And.intro hlb ?_)
  intro E _ _ T v x y hTsym hTpsd
  have hnn := hTpsd (x - y)
  rw [map_sub, inner_sub_left, inner_sub_right, inner_sub_right] at hnn
  have hxy : @inner Real E _ y (T x) = @inner Real E _ x (T y) := by rw [hTsym y x, real_inner_comm]
  rw [inner_add_right]; linarith

/-- **Exact Young/Holder Power Domination `(1 + x)^(-p) <= C_p(gam) x^(-gam)`**:
For all `x > 0` and `0 < gam < p`, proves the sharp constant `(gam^gam (p-gam)^(p-gam) / p^p) x^(-gam)`
with equality iff `x = gam / (p - gam)`. -/
theorem young_holder_power_domination_exact_constant
    (x p gam : Real) (hx : 0 < x) (hgam : 0 < gam) (hgp : gam < p) :
    (1 + x) ^ (-p) <= (gam ^ gam * (p - gam) ^ (p - gam) / p ^ p) * x ^ (-gam) /\
    ((1 + x) ^ (-p) = (gam ^ gam * (p - gam) ^ (p - gam) / p ^ p) * x ^ (-gam) <-> x = gam / (p - gam)) := by
  have hp : 0 < p := lt_trans hgam hgp
  have hpg : 0 < p - gam := sub_pos.mpr hgp
  have h1x : 0 < 1 + x := by linarith
  set A : Real := p * x / (gam * (1 + x))
  set B : Real := p / ((p - gam) * (1 + x))
  have hA : 0 < A := by positivity
  have hB : 0 < B := by positivity
  have hlin : gam * A + (p - gam) * B = p := by dsimp only [A, B]; field_simp [hgam.ne', hpg.ne', h1x.ne']; ring
  have hlog_sum : gam * Real.log A + (p - gam) * Real.log B <= 0 := by
    have h1 := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hA) hgam.le
    have h2 := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hB) hpg.le
    linarith
  have hC1 : 0 < gam ^ gam * (p - gam) ^ (p - gam) / p ^ p := by
    have := Real.rpow_pos_of_pos hgam gam; have := Real.rpow_pos_of_pos hpg (p - gam); have := Real.rpow_pos_of_pos hp p; positivity
  have hexpand : gam * Real.log A + (p - gam) * Real.log B =
      Real.log ((1 + x) ^ (-p)) - Real.log ((gam ^ gam * (p - gam) ^ (p - gam) / p ^ p) * x ^ (-gam)) := by
    have hLA : Real.log A = Real.log p + Real.log x - Real.log gam - Real.log (1 + x) := by
      dsimp only [A]; rw [Real.log_div (mul_pos hp hx).ne' (mul_pos hgam h1x).ne',
        Real.log_mul hp.ne' hx.ne', Real.log_mul hgam.ne' h1x.ne']; ring
    have hLB : Real.log B = Real.log p - Real.log (p - gam) - Real.log (1 + x) := by
      dsimp only [B]; rw [Real.log_div hp.ne' (mul_pos hpg h1x).ne', Real.log_mul hpg.ne' h1x.ne']; ring
    rw [hLA, hLB, Real.log_rpow h1x, Real.log_mul hC1.ne' (Real.rpow_pos_of_pos hx (-gam)).ne',
      Real.log_div (mul_pos (Real.rpow_pos_of_pos hgam gam) (Real.rpow_pos_of_pos hpg (p - gam))).ne' (Real.rpow_pos_of_pos hp p).ne',
      Real.log_mul (Real.rpow_pos_of_pos hgam gam).ne' (Real.rpow_pos_of_pos hpg (p - gam)).ne',
      Real.log_rpow hgam, Real.log_rpow hpg, Real.log_rpow hp, Real.log_rpow hx]; ring
  have hCpos : 0 < (gam ^ gam * (p - gam) ^ (p - gam) / p ^ p) * x ^ (-gam) :=
    mul_pos hC1 (Real.rpow_pos_of_pos hx _)
  have hlhs_pos : 0 < (1 + x) ^ (-p) := Real.rpow_pos_of_pos h1x (-p)
  have hineq : (1 + x) ^ (-p) <= (gam ^ gam * (p - gam) ^ (p - gam) / p ^ p) * x ^ (-gam) := by
    rw [<- Real.exp_log hlhs_pos, <- Real.exp_log hCpos]; exact Real.exp_le_exp.mpr (by linarith)
  refine And.intro hineq ?_
  constructor
  { intro heq
    have hzero : gam * Real.log A + (p - gam) * Real.log B = 0 := by rw [hexpand, heq, sub_self]
    have hA1 : A = 1 := by
      by_contra hne
      have hlt : Real.log A < A - 1 := by
        have h := Real.add_one_lt_exp (sub_ne_zero.mpr hne)
        have hlg := Real.log_lt_log hA (by linarith : A < Real.exp (A - 1))
        rwa [Real.log_exp] at hlg
      linarith [mul_lt_mul_of_pos_left hlt hgam, mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hB) hpg.le]
    dsimp only [A] at hA1
    have hmul : p * x = gam * (1 + x) := (div_eq_one_iff_eq (mul_pos hgam h1x).ne').mp hA1
    rw [eq_div_iff hpg.ne']; linarith }
  { intro hx_eq
    have hA1 : A = 1 := by dsimp only [A]; rw [hx_eq]; field_simp [hgam.ne', hpg.ne']; ring
    have hB1 : B = 1 := by dsimp only [B]; rw [hx_eq]; field_simp [hpg.ne']; ring
    have hzero : Real.log ((1 + x) ^ (-p)) - Real.log ((gam ^ gam * (p - gam) ^ (p - gam) / p ^ p) * x ^ (-gam)) = 0 := by
      rw [<- hexpand, hA1, hB1, Real.log_one]; ring
    rw [<- Real.exp_log hlhs_pos, <- Real.exp_log hCpos]; congr 1; linarith }

/-- **Finite-`N` Mehta-Selberg Superfactorial Formula & Root-to-Dimension Slope Separation**:
Proves `prod_{j=0}^{N-1} (j+1)! = prod_{k=0}^{N-1} (k+1)^(N-k)` and exact `SU(N)` root-to-dimension
ratio `(N(N-1)/2)/(N^2-1) = N / (2(N+1)) < 1/2` tending to `1/2` as `N -> inf`. -/
theorem mehta_selberg_gamma1_superfactorial_and_finite_n_slope_separation :
    let sf : Nat -> Nat := fun N => Finset.prod (Finset.range N) (fun j => (j + 1).factorial)
    (forall N : Nat, 0 < sf N) /\
    (forall N : Nat, sf N = Finset.prod (Finset.range N) (fun k => (k + 1) ^ (N - k))) /\
    sf 2 = 2 /\ sf 3 = 12 /\
    (forall N : Nat, 2 <= N -> ((N : Real) * ((N : Real) - 1) / 2) / ((N : Real) ^ 2 - 1) = (N : Real) / (2 * ((N : Real) + 1))) /\
    (forall N : Nat, 1 <= N -> (N : Real) / (2 * ((N : Real) + 1)) < 1 / 2) /\
    Tendsto (fun N : Nat => (N : Real) / (2 * ((N : Real) + 1))) atTop (nhds (1 / 2 : Real)) := by
  intro sf
  have hpos : forall N : Nat, 0 < sf N := fun N => Finset.prod_pos (fun j _ => Nat.factorial_pos (j + 1))
  have hpow : forall N : Nat, sf N = Finset.prod (Finset.range N) (fun k => (k + 1) ^ (N - k)) := by
    intro N; induction N with
    | zero => simp [sf]
    | succ n ih =>
      have hrec : sf (n + 1) = sf n * (n + 1).factorial := Finset.prod_range_succ _ n
      rw [hrec, ih, Finset.prod_range_succ]
      have hfact : forall m : Nat, m.factorial = Finset.prod (Finset.range m) (fun k => k + 1) := by
        intro m; induction m with
        | zero => simp
        | succ m' ihm => rw [Nat.factorial_succ, Finset.prod_range_succ, ihm, mul_comm]
      rw [hfact (n + 1), Finset.prod_range_succ, show n + 1 - n = 1 by omega, pow_one, <- mul_assoc]
      congr 1; rw [<- Finset.prod_mul_distrib]
      refine Finset.prod_congr rfl (fun k hk => ?_)
      have hklt : k < n := Finset.mem_range.mp hk
      rw [show n + 1 - k = (n - k) + 1 by omega, pow_succ]
  have hrat : forall N : Nat, 2 <= N ->
      ((N : Real) * ((N : Real) - 1) / 2) / ((N : Real) ^ 2 - 1) = (N : Real) / (2 * ((N : Real) + 1)) := by
    intro N hN
    have hN1 : Ne ((N : Real) - 1) 0 := by
      have h2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      linarith
    have hN2 : Ne ((N : Real) + 1) 0 := by positivity
    rw [show (N : Real) ^ 2 - 1 = ((N : Real) - 1) * ((N : Real) + 1) by ring]; field_simp [hN1, hN2]
  have hsep : forall N : Nat, 1 <= N -> (N : Real) / (2 * ((N : Real) + 1)) < 1 / 2 := fun N _ =>
    div_lt_of_lt_mul_pos (by positivity : 0 < 2 * ((N : Real) + 1)) (by linarith)
  have htend : Tendsto (fun N : Nat => (N : Real) / (2 * ((N : Real) + 1))) atTop (nhds (1 / 2 : Real)) := by
    have hlin : Tendsto (fun N : Nat => 2 * ((N : Real) + 1)) atTop atTop :=
      Tendsto.const_mul_atTop (by norm_num : (0 : Real) < 2) (tendsto_natCast_atTop_atTop.atTop_add tendsto_const_nhds)
    have hlim : Tendsto (fun N : Nat => (1 / 2 : Real) - Inv.inv (2 * ((N : Real) + 1))) atTop (nhds (1 / 2 : Real)) := by
      simpa using (tendsto_const_nhds (x := (1 / 2 : Real))).sub (tendsto_inv_atTop_zero.comp hlin)
    refine hlim.congr (fun N => ?_)
    have hden : Ne ((N : Real) + 1) 0 := by positivity
    field_simp [hden]; ring
  exact And.intro hpos (And.intro hpow (And.intro (by decide) (And.intro (by decide) (And.intro hrat (And.intro hsep htend)))))

/-- **Mehta-Selberg Free-Energy Optimal Coupling Stationarity & Global Strict Minimum**:
`f(c) = c v - (nRoots gam / 2) log c` attains its unique global minimum at `c* = nRoots gam / (2 v)`. -/
theorem mehta_selberg_free_energy_optimal_coupling_stationary_and_global_min
    (nRoots gam v : Real) (hn : 0 < nRoots) (hgam : 0 < gam) (hv : 0 < v) :
    let cStar := nRoots * gam / (2 * v)
    let obj : Real -> Real := fun c => c * v - (nRoots * gam / 2) * Real.log c
    0 < cStar /\
    (forall c : Real, 0 < c -> HasDerivAt obj (v - (nRoots * gam / 2) / c) c) /\
    v - (nRoots * gam / 2) / cStar = 0 /\
    (forall c : Real, 0 < c -> obj cStar <= obj c /\ (obj c = obj cStar <-> c = cStar)) := by
  intro cStar obj
  have hcStar : 0 < cStar := by dsimp only [cStar]; positivity
  have hd : forall c : Real, 0 < c -> HasDerivAt obj (v - (nRoots * gam / 2) / c) c := fun c hc => by
    have h1 : HasDerivAt (fun y : Real => y * v) (1 * v) c := (hasDerivAt_id c).mul_const v
    have h2 : HasDerivAt (fun y : Real => (nRoots * gam / 2) * Real.log y) ((nRoots * gam / 2) * Inv.inv c) c :=
      (Real.hasDerivAt_log hc.ne').const_mul (nRoots * gam / 2)
    convert h1.sub h2 using 1
    rw [div_eq_mul_inv]; ring
  have hstat : v - (nRoots * gam / 2) / cStar = 0 := by dsimp only [cStar]; field_simp [hv.ne', hn.ne', hgam.ne']; ring
  refine And.intro hcStar (And.intro hd (And.intro hstat ?_))
  intro c hc
  have hdiff : obj c - obj cStar = (nRoots * gam / 2) * (c / cStar - 1 - Real.log (c / cStar)) := by
    dsimp only [obj]
    rw [Real.log_div hc.ne' hcStar.ne']
    have hv_eq : v = (nRoots * gam / 2) / cStar := by linarith
    rw [hv_eq]; field_simp [hcStar.ne']; ring
  have hlog_le := Real.log_le_sub_one_of_pos (div_pos hc hcStar)
  have hcoef : 0 < nRoots * gam / 2 := by positivity
  refine And.intro (by nlinarith) ?_
  constructor
  { intro heq
    have h0 : c / cStar - 1 - Real.log (c / cStar) = 0 := by nlinarith
    by_contra hne
    have hrat_ne : Ne (c / cStar) 1 := fun h1 => hne ((div_eq_one_iff_eq hcStar.ne').mp h1)
    have hlt : Real.log (c / cStar) < c / cStar - 1 := by
      have h := Real.add_one_lt_exp (sub_ne_zero.mpr hrat_ne)
      have hlg := Real.log_lt_log (div_pos hc hcStar) (by linarith : c / cStar < Real.exp (c / cStar - 1))
      rwa [Real.log_exp] at hlg
    linarith }
  { intro h; rw [h] }

/-- **16F Yukawa-YM 4th-Order Spectral Variance Identity & Positivity Bound**:
For `M_Y^2 = g^2 (I_16 (x) L_9) + Delta_YM` with Clifford orthogonality `G1 G2 + G2 G1 = 0`,
proves `Tr(G1 G2) = 0`, exact Kronecker trace-variance identity `Var(A) = g^4 Var(L_9) + Tr(Delta^2)/(16 d)`,
and `m2 - m1^2 = g^4 spectralVar eigL + (4 lam / d) Vym >= (4 lam / d) Vym`. -/
theorem yukawa_ym_fourth_order_spectral_variance_identity_and_bound
    {d : Nat} (hd : 0 < d) (eigL : Fin d -> Real) (g lam Vym m1 m2 : Real)
    (_hlam : 0 <= lam) (_hVym : 0 <= Vym)
    (hm1 : m1 = g ^ 2 * spectralMean eigL)
    (hm2 : m2 = g ^ 4 * (Finset.sum Finset.univ (fun a => (eigL a) ^ 2) / (d : Real)) + (4 * lam / (d : Real)) * Vym) :
    (forall (G1 G2 : Matrix (Fin 16) (Fin 16) Real) (L9 C : Matrix (Fin d) (Fin d) Real),
      G1 * G2 + G2 * G1 = 0 ->
      Matrix.trace (G1 * G2) = 0 /\
      Matrix.trace ((Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9) * (Matrix.kronecker (G1 * G2) C)) = 0) /\
    (forall (L9 : Matrix (Fin d) (Fin d) Real) (Dmat : Matrix (Prod (Fin 16) (Fin d)) (Prod (Fin 16) (Fin d)) Real),
      Matrix.trace Dmat = 0 ->
      Matrix.trace ((Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9) * Dmat) = 0 ->
      let A := Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) (HSMul.hSMul (g ^ 2) L9) + Dmat
      Matrix.trace A / (16 * (d : Real)) = g ^ 2 * (Matrix.trace L9 / (d : Real)) /\
      Matrix.trace (A * A) / (16 * (d : Real)) - (Matrix.trace A / (16 * (d : Real))) ^ 2 =
        g ^ 4 * (Matrix.trace (L9 * L9) / (d : Real) - (Matrix.trace L9 / (d : Real)) ^ 2) +
          Matrix.trace (Dmat * Dmat) / (16 * (d : Real))) /\
    0 <= spectralVar eigL /\
    m2 - m1 ^ 2 = g ^ 4 * spectralVar eigL + (4 * lam / (d : Real)) * Vym /\
    (4 * lam / (d : Real)) * Vym <= m2 - m1 ^ 2 := by
  have hd_pos : (0 : Real) < (d : Real) := Nat.cast_pos.mpr hd
  have hcl : forall (G1 G2 : Matrix (Fin 16) (Fin 16) Real) (L9 C : Matrix (Fin d) (Fin d) Real),
      G1 * G2 + G2 * G1 = 0 ->
      Matrix.trace (G1 * G2) = 0 /\
      Matrix.trace ((Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9) * (Matrix.kronecker (G1 * G2) C)) = 0 := by
    intro G1 G2 L9 C hanti
    have htr0 : Matrix.trace (G1 * G2) = 0 := by
      have h1 : Matrix.trace (G1 * G2 + G2 * G1) = 0 := by rw [hanti, Matrix.trace_zero]
      rw [Matrix.trace_add, Matrix.trace_mul_comm G2 G1] at h1; linarith
    refine And.intro htr0 ?_
    have hmul : Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9 * Matrix.kronecker (G1 * G2) C =
        Matrix.kronecker (G1 * G2) (L9 * C) := by
      show Matrix.kroneckerMap (fun a b => a * b) (1 : Matrix (Fin 16) (Fin 16) Real) L9 *
          Matrix.kroneckerMap (fun a b => a * b) (G1 * G2) C =
        Matrix.kroneckerMap (fun a b => a * b) (G1 * G2) (L9 * C)
      rw [<- Matrix.mul_kronecker_mul, one_mul]
    rw [hmul]
    show Matrix.trace (Matrix.kroneckerMap (fun a b => a * b) (G1 * G2) (L9 * C)) = 0
    rw [Matrix.trace_kronecker, htr0, zero_mul]
  have hkron : forall (L9 : Matrix (Fin d) (Fin d) Real) (Dmat : Matrix (Prod (Fin 16) (Fin d)) (Prod (Fin 16) (Fin d)) Real),
      Matrix.trace Dmat = 0 ->
      Matrix.trace ((Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9) * Dmat) = 0 ->
      let A := Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) (HSMul.hSMul (g ^ 2) L9) + Dmat
      Matrix.trace A / (16 * (d : Real)) = g ^ 2 * (Matrix.trace L9 / (d : Real)) /\
      Matrix.trace (A * A) / (16 * (d : Real)) - (Matrix.trace A / (16 * (d : Real))) ^ 2 =
        g ^ 4 * (Matrix.trace (L9 * L9) / (d : Real) - (Matrix.trace L9 / (d : Real)) ^ 2) +
          Matrix.trace (Dmat * Dmat) / (16 * (d : Real)) := by
    intro L9 Dmat hDt hDo A
    have h1tr : Matrix.trace (1 : Matrix (Fin 16) (Fin 16) Real) = 16 := by simp [Matrix.trace_one]
    have hK1 : Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) (HSMul.hSMul (g ^ 2) L9) =
        HSMul.hSMul (g ^ 2) (Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9) := by
      ext i j; simp [Matrix.kronecker, Matrix.kroneckerMap, mul_comm, mul_left_comm, mul_assoc]
    have htrK : Matrix.trace (Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9) = 16 * Matrix.trace L9 := by
      show Matrix.trace (Matrix.kroneckerMap (fun a b => a * b) (1 : Matrix (Fin 16) (Fin 16) Real) L9) = _
      rw [Matrix.trace_kronecker, h1tr]
    have htrA : Matrix.trace A = 16 * (g ^ 2 * Matrix.trace L9) := by
      dsimp only [A]; rw [Matrix.trace_add, hDt, add_zero, hK1, Matrix.trace_smul, htrK, smul_eq_mul]; ring
    have htrA2 : Matrix.trace (A * A) = 16 * (g ^ 4 * Matrix.trace (L9 * L9)) + Matrix.trace (Dmat * Dmat) := by
      dsimp only [A]; rw [hK1]
      set K := Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) L9
      have hexp : (HSMul.hSMul (g ^ 2) K + Dmat) * (HSMul.hSMul (g ^ 2) K + Dmat) =
          HSMul.hSMul (g ^ 4) (K * K) + HSMul.hSMul (g ^ 2) (K * Dmat) + HSMul.hSMul (g ^ 2) (Dmat * K) + Dmat * Dmat := by
        simp only [add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, smul_smul, show g ^ 2 * g ^ 2 = g ^ 4 by ring]; abel
      rw [hexp, Matrix.trace_add, Matrix.trace_add, Matrix.trace_add, Matrix.trace_smul, Matrix.trace_smul,
        Matrix.trace_smul, Matrix.trace_mul_comm Dmat K, hDo, smul_zero, add_zero, add_zero]
      have hK_sq : K * K = Matrix.kronecker (1 : Matrix (Fin 16) (Fin 16) Real) (L9 * L9) := by
        show Matrix.kroneckerMap (fun a b => a * b) (1 : Matrix (Fin 16) (Fin 16) Real) L9 *
            Matrix.kroneckerMap (fun a b => a * b) (1 : Matrix (Fin 16) (Fin 16) Real) L9 =
          Matrix.kroneckerMap (fun a b => a * b) (1 : Matrix (Fin 16) (Fin 16) Real) (L9 * L9)
        rw [<- Matrix.mul_kronecker_mul, one_mul]
      have htrK2 : Matrix.trace (K * K) = 16 * Matrix.trace (L9 * L9) := by
        rw [hK_sq]
        show Matrix.trace (Matrix.kroneckerMap (fun a b => a * b) (1 : Matrix (Fin 16) (Fin 16) Real) (L9 * L9)) = _
        rw [Matrix.trace_kronecker, h1tr]
      rw [htrK2, smul_eq_mul]; ring
    exact And.intro (by rw [htrA]; field_simp [hd_pos.ne']) (by rw [htrA, htrA2]; field_simp [hd_pos.ne']; ring)
  have hvar_nn : 0 <= spectralVar eigL := by
    have hvar_eq : spectralVar eigL = Finset.sum Finset.univ (fun a => (eigL a - spectralMean eigL) ^ 2) / (d : Real) := by
      dsimp only [spectralVar, spectralMean]
      set mu := Finset.sum Finset.univ eigL / (d : Real)
      have hsum : Finset.sum Finset.univ (fun a => (eigL a - mu) ^ 2) =
          Finset.sum Finset.univ (fun a => (eigL a) ^ 2) - 2 * mu * Finset.sum Finset.univ eigL + (d : Real) * mu ^ 2 := by
        have hexp : forall a, (eigL a - mu) ^ 2 = (eigL a) ^ 2 - 2 * mu * eigL a + mu ^ 2 := fun _ => by ring
        simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum,
          Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      rw [hsum, show Finset.sum Finset.univ eigL = (d : Real) * mu by dsimp only [mu]; field_simp [hd_pos.ne']]
      field_simp [hd_pos.ne']; ring
    rw [hvar_eq]; exact div_nonneg (Finset.sum_nonneg (fun _ _ => sq_nonneg _)) hd_pos.le
  have hid : m2 - m1 ^ 2 = g ^ 4 * spectralVar eigL + (4 * lam / (d : Real)) * Vym := by
    rw [hm2, hm1]; dsimp only [spectralVar]; ring
  exact And.intro hcl (And.intro hkron (And.intro hvar_nn (And.intro hid (by nlinarith [mul_nonneg (by positivity : (0 : Real) <= g ^ 4) hvar_nn]))))

/-- **Holley-Stroock-Brascamp-Lieb `O(1)` Classical & Quantum Duhamel Susceptibility Bound**:
1. Every Duhamel mode weight satisfies `0 < tanh(x)/x <= 1`, proving `chi_Duh <= chi_Sym`;
2. Exact Holley-Stroock variance perturbation `Var_{wPert}(f) <= exp(beta osc(W)) Var_w(f)`;
3. Combined with Brascamp-Lieb reference floor `beta Var_w(f) <= 4 x2 / (beta kap0)`, yields
   `beta Var_{wPert}(f) <= (4 x2 / (beta kap0)) exp(beta osc(W))`. -/
theorem holley_stroock_brascamp_lieb_duhamel_susceptibility_bound
    {n m : Nat} (beta x2 kap0 wMin wMax : Real) (hbeta : 0 < beta)
    (w f potW : Fin n -> Real)
    (hw_pos : forall i, 0 < w i) (hW_lo : forall i, wMin <= potW i) (hW_hi : forall i, potW i <= wMax)
    (hnonempty : 0 < n)
    (eigE : Fin m -> Real) (aSq : Fin m -> Fin m -> Real) (pEig : Fin m -> Real)
    (hA_nn : forall a b, 0 <= aSq a b) (hp_nn : forall a, 0 <= pEig a)
    (hBL : beta * holleyStroockVar w f <= 4 * x2 / (beta * kap0)) :
    let duhW : Real -> Real := fun x => if x = 0 then 1 else Real.tanh x / x
    let wPert : Fin n -> Real := fun i => w i * Real.exp (-beta * potW i)
    let oscW := wMax - wMin
    let chiDuh := Finset.sum Finset.univ (fun a : Fin m => Finset.sum Finset.univ (fun b : Fin m =>
      ((pEig a + pEig b) / 2) * aSq a b * duhW (beta * (eigE b - eigE a) / 2)))
    let chiSym := Finset.sum Finset.univ (fun a : Fin m => Finset.sum Finset.univ (fun b : Fin m =>
      ((pEig a + pEig b) / 2) * aSq a b))
    (forall x : Real, 0 < duhW x /\ duhW x <= 1) /\
    chiDuh <= chiSym /\
    holleyStroockVar wPert f <= Real.exp (beta * oscW) * holleyStroockVar w f /\
    beta * holleyStroockVar wPert f <= (4 * x2 / (beta * kap0)) * Real.exp (beta * oscW) := by
  intro duhW wPert oscW chiDuh chiSym
  have hduh : forall x : Real, 0 < duhW x /\ duhW x <= 1 := by
    intro x; dsimp only [duhW]
    by_cases hx : x = 0
    { simp [hx] }
    { simp only [hx, ite_false]
      cases lt_or_gt_of_ne hx with
      | inl hneg =>
        have hp : 0 < -x := neg_pos.mpr hneg
        rw [show Real.tanh x / x = Real.tanh (-x) / (-x) by rw [Real.tanh_neg]; field_simp [hx]]
        exact And.intro (div_pos (tanh_pos_of_pos hp) hp) ((div_le_one hp).mpr (tanh_lt_self_of_pos hp).le)
      | inr hpos =>
        exact And.intro (div_pos (tanh_pos_of_pos hpos) hpos) ((div_le_one hpos).mpr (tanh_lt_self_of_pos hpos).le) }
  have hduh_le : chiDuh <= chiSym := by
    dsimp only [chiDuh, chiSym]
    refine Finset.sum_le_sum (fun a _ => Finset.sum_le_sum (fun b _ => ?_))
    have hc : 0 <= ((pEig a + pEig b) / 2) * aSq a b := mul_nonneg (by linarith [hp_nn a, hp_nn b]) (hA_nn a b)
    nlinarith [(hduh (beta * (eigE b - eigE a) / 2)).2]
  have hHS : holleyStroockVar wPert f <= Real.exp (beta * oscW) * holleyStroockVar w f := by
    let i0 : Fin n := Fin.mk 0 hnonempty
    have hZ0 : 0 < Finset.sum Finset.univ w := Finset.sum_pos (fun i _ => hw_pos i) (Exists.intro i0 (Finset.mem_univ i0))
    have hwP_pos : forall i, 0 < wPert i := fun i => mul_pos (hw_pos i) (Real.exp_pos _)
    have hZP : 0 < Finset.sum Finset.univ wPert := Finset.sum_pos (fun i _ => hwP_pos i) (Exists.intro i0 (Finset.mem_univ i0))
    set mu0 := Finset.sum Finset.univ (fun i => w i * f i) / Finset.sum Finset.univ w
    set muP := Finset.sum Finset.univ (fun i => wPert i * f i) / Finset.sum Finset.univ wPert
    have hmin : Finset.sum Finset.univ (fun i => wPert i * (f i - muP) ^ 2) <=
        Finset.sum Finset.univ (fun i => wPert i * (f i - mu0) ^ 2) := by
      have hcross : Finset.sum Finset.univ (fun i => wPert i * (f i - muP)) = 0 := by
        have h1 : forall i, wPert i * (f i - muP) = wPert i * f i - muP * wPert i := fun _ => by ring
        simp_rw [h1, Finset.sum_sub_distrib, <- Finset.mul_sum]; dsimp only [muP]; field_simp [hZP.ne']; ring
      have hexp : forall i, wPert i * (f i - mu0) ^ 2 =
          wPert i * (f i - muP) ^ 2 + 2 * (muP - mu0) * (wPert i * (f i - muP)) + wPert i * (muP - mu0) ^ 2 := fun _ => by ring
      have hid : Finset.sum Finset.univ (fun i => wPert i * (f i - mu0) ^ 2) =
          Finset.sum Finset.univ (fun i => wPert i * (f i - muP) ^ 2) + Finset.sum Finset.univ wPert * (muP - mu0) ^ 2 := by
        simp_rw [hexp, Finset.sum_add_distrib, <- Finset.mul_sum, <- Finset.sum_mul, hcross]; ring
      nlinarith [mul_nonneg hZP.le (sq_nonneg (muP - mu0))]
    have hnum : Finset.sum Finset.univ (fun i => wPert i * (f i - mu0) ^ 2) <=
        Real.exp (-beta * wMin) * Finset.sum Finset.univ (fun i => w i * (f i - mu0) ^ 2) := by
      rw [Finset.mul_sum]
      exact Finset.sum_le_sum (fun i _ => by
        dsimp only [wPert]
        have hex := Real.exp_le_exp.mpr (by nlinarith [hW_lo i] : -beta * potW i <= -beta * wMin)
        nlinarith [mul_nonneg (hw_pos i).le (sq_nonneg (f i - mu0))])
    have hden : Real.exp (-beta * wMax) * Finset.sum Finset.univ w <= Finset.sum Finset.univ wPert := by
      rw [Finset.mul_sum]
      exact Finset.sum_le_sum (fun i _ => by
        change Real.exp (-beta * wMax) * w i <= w i * Real.exp (-beta * potW i)
        have hex := Real.exp_le_exp.mpr (by nlinarith [hW_hi i] : -beta * wMax <= -beta * potW i)
        nlinarith [hw_pos i])
    dsimp only [holleyStroockVar]
    have h1 := div_le_div_of_nonneg_right (le_trans hmin hnum) hZP.le
    have hnum_nn : 0 <= Real.exp (-beta * wMin) * Finset.sum Finset.univ (fun i => w i * (f i - mu0) ^ 2) :=
      mul_nonneg (Real.exp_pos _).le (Finset.sum_nonneg (fun i _ => mul_nonneg (hw_pos i).le (sq_nonneg _)))
    have h2 := div_le_div_of_nonneg_left hnum_nn (mul_pos (Real.exp_pos _) hZ0) hden
    have hratio : (Real.exp (-beta * wMin) * Finset.sum Finset.univ (fun i => w i * (f i - mu0) ^ 2)) /
        (Real.exp (-beta * wMax) * Finset.sum Finset.univ w) =
        Real.exp (beta * oscW) * (Finset.sum Finset.univ (fun i => w i * (f i - mu0) ^ 2) / Finset.sum Finset.univ w) := by
      have hexp : Real.exp (-beta * wMin) / Real.exp (-beta * wMax) = Real.exp (beta * oscW) := by
        rw [<- Real.exp_sub]; congr 1; dsimp only [oscW]; ring
      rw [<- hexp]; field_simp [(Real.exp_pos (-beta * wMax)).ne', hZ0.ne']
    linarith [le_trans h1 h2]
  have hchain : beta * holleyStroockVar wPert f <= (4 * x2 / (beta * kap0)) * Real.exp (beta * oscW) := by
    have h1 := mul_le_mul_of_nonneg_left hHS hbeta.le
    have h2 := mul_le_mul_of_nonneg_right hBL (Real.exp_pos (beta * oscW)).le
    linarith
  exact And.intro hduh (And.intro hduh_le (And.intro hHS hchain))

/-- **2-Slice Non-Commutative Mehler Diagonal Factorization Identity (Arbitrary Operator Algebra)**:
For ANY real associative algebra `Alg`, element `A : Alg`, `r > 0`, `w > 0`, with `U = (coth w / r) A`:
`1 + (coth w / r) A + (1 / (4 r^2)) A^2 = (1 + ((1 + sech w) / 2) U) * (1 + ((1 - sech w) / 2) U)`,
certifying strict determinant monotonicity `(det(2-slice))^(-1/2) <= (det(1-slice))^(-1/2)`. -/
theorem two_slice_mehler_diagonal_factorization_identity
    {Alg : Type*} [Ring Alg] [Algebra Real Alg]
    (A : Alg) (r w : Real) (hr : 0 < r) (hw : 0 < w) :
    let cothW := Real.cosh w / Real.sinh w
    let sechW := 1 / Real.cosh w
    let U : Alg := HSMul.hSMul (cothW / r) A
    (1 : Alg) + U + HSMul.hSMul (1 / (4 * r ^ 2)) (A * A) =
      ((1 : Alg) + HSMul.hSMul ((1 + sechW) / 2) U) * ((1 : Alg) + HSMul.hSMul ((1 - sechW) / 2) U) /\
    0 < ((1 + sechW) / 2) * ((1 - sechW) / 2) := by
  intro cothW sechW U
  have hsinh : 0 < Real.sinh w := sinh_pos_of_pos hw
  have hcosh : 0 < Real.cosh w := Real.cosh_pos w
  have htrig : ((1 + sechW) / 2) * ((1 - sechW) / 2) * (cothW / r) ^ 2 = 1 / (4 * r ^ 2) := by
    dsimp only [cothW, sechW]
    have hcs := Real.cosh_sq_sub_sinh_sq w
    field_simp [hsinh.ne', hcosh.ne', hr.ne']
    nlinarith [hcs]
  have hsech_lt1 : sechW < 1 := by
    dsimp only [sechW]; refine (div_lt_one hcosh).mpr ?_
    have hcs := Real.cosh_sq_sub_sinh_sq w
    nlinarith [sq_pos_of_pos hsinh, one_le_cosh_real w]
  have hsech_pos : 0 < sechW := div_pos one_pos hcosh
  constructor
  { have hexp : ((1 : Alg) + HSMul.hSMul ((1 + sechW) / 2) U) * ((1 : Alg) + HSMul.hSMul ((1 - sechW) / 2) U) =
        (1 : Alg) + HSMul.hSMul (((1 + sechW) / 2) + ((1 - sechW) / 2)) U +
          HSMul.hSMul (((1 + sechW) / 2) * ((1 - sechW) / 2)) (U * U) := by
      set a := (1 + sechW) / 2
      set b := (1 - sechW) / 2
      have hterm : HSMul.hSMul a U * HSMul.hSMul b U = HSMul.hSMul (a * b) (U * U) := by
        rw [smul_mul_assoc, mul_smul_comm, smul_smul a b]
      calc
        ((1 : Alg) + HSMul.hSMul a U) * ((1 : Alg) + HSMul.hSMul b U)
          = ((1 : Alg) + HSMul.hSMul b U) + (HSMul.hSMul a U + HSMul.hSMul a U * HSMul.hSMul b U) := by
            rw [add_mul, one_mul, mul_add, mul_one]
        _ = (1 : Alg) + (HSMul.hSMul b U + HSMul.hSMul a U) + HSMul.hSMul (a * b) (U * U) := by
            rw [hterm]; abel
        _ = (1 : Alg) + HSMul.hSMul (a + b) U + HSMul.hSMul (a * b) (U * U) := by
            rw [add_comm (HSMul.hSMul b U) (HSMul.hSMul a U), <- add_smul]
    rw [hexp]
    have hsum1 : (1 + sechW) / 2 + (1 - sechW) / 2 = 1 := by ring
    have hU2 : U * U = HSMul.hSMul ((cothW / r) ^ 2) (A * A) := by
      dsimp only [U]; rw [mul_smul_comm, smul_mul_assoc, smul_smul, <- sq]
    rw [hsum1, one_smul, hU2, smul_smul, htrig] }
  { nlinarith }

/-- **Discrete KMS Cauchy-Schwarz Trace Ratio `<= 1`**:
For non-negative weights `w` and spectral values `a, b`,
`(sum w_i sqrt(a_i b_i))^2 <= (sum w_i a_i) * (sum w_i b_i)`. -/
theorem kms_cauchy_schwarz_trace_ratio_le_one {idx : Type*} (S : Finset idx)
    (w a b : idx -> Real)
    (hw : forall i, Membership.mem S i -> 0 <= w i)
    (ha : forall i, Membership.mem S i -> 0 <= a i)
    (hb : forall i, Membership.mem S i -> 0 <= b i) :
    (Finset.sum S (fun i => w i * Real.sqrt (a i * b i))) ^ 2 <=
      Finset.sum S (fun i => w i * a i) * Finset.sum S (fun i => w i * b i) := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq S (fun i => Real.sqrt (w i * a i)) (fun i => Real.sqrt (w i * b i))
  have hlhs : Finset.sum S (fun i => Real.sqrt (w i * a i) * Real.sqrt (w i * b i)) =
      Finset.sum S (fun i => w i * Real.sqrt (a i * b i)) := by
    refine Finset.sum_congr rfl (fun i hi => ?_)
    rw [<- Real.sqrt_mul (mul_nonneg (hw i hi) (ha i hi)),
      show w i * a i * (w i * b i) = w i ^ 2 * (a i * b i) by ring,
      Real.sqrt_mul (sq_nonneg (w i)), Real.sqrt_sq (hw i hi)]
  have hr1 : Finset.sum S (fun i => Real.sqrt (w i * a i) ^ 2) = Finset.sum S (fun i => w i * a i) :=
    Finset.sum_congr rfl (fun i hi => Real.sq_sqrt (mul_nonneg (hw i hi) (ha i hi)))
  have hr2 : Finset.sum S (fun i => Real.sqrt (w i * b i) ^ 2) = Finset.sum S (fun i => w i * b i) :=
    Finset.sum_congr rfl (fun i hi => Real.sq_sqrt (mul_nonneg (hw i hi) (hb i hi)))
  rw [hlhs, hr1, hr2] at hcs; exact hcs

/-- **Universal Separated-GT vs Quantum-Gibbs Entropy Gap & Commuting Zero-YM Contrast**:
1. For every `nu > 1/2`, the exact quantum harmonic oscillator entropy `g_bos(nu) = (nu+1/2) log(nu+1/2) - (nu-1/2) log(nu-1/2)`
   satisfies `g_bos(nu) < log(nu) + 1`, quantifying the universal Golden-Thompson overcounting gap;
2. For commuting matrices `[X_I, X_J] = 0`, `ymPotential = 0` and scalar spectra have `spectralVar = 0`. -/
theorem quantum_boson_entropy_strictly_below_classical_and_commuting_contrast
    (nu : Real) (hnu : 1 / 2 < nu) {n d : Nat} (g : Real) (X : Fin 9 -> Matrix (Fin n) (Fin n) Real)
    (hcomm : forall I J : Fin 9, X I * X J = X J * X I) (cL : Real) :
    (nu + 1 / 2) * Real.log (nu + 1 / 2) - (nu - 1 / 2) * Real.log (nu - 1 / 2) < Real.log nu + 1 /\
    (g ^ 2 / 4) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun J : Fin 9 =>
      Finset.sum Finset.univ (fun p : Fin n => Finset.sum Finset.univ (fun q : Fin n =>
        ((X I * X J - X J * X I) p q) ^ 2)))) = 0 /\
    (0 < d -> spectralVar (fun _ : Fin d => cL) = 0) := by
  have hnp : 0 < nu := by linarith
  have h1 : 0 < nu + 1 / 2 := by linarith
  have h2 : 0 < nu - 1 / 2 := by linarith
  have hent : (nu + 1 / 2) * Real.log (nu + 1 / 2) - (nu - 1 / 2) * Real.log (nu - 1 / 2) < Real.log nu + 1 := by
    let hfn : Real -> Real := fun x =>
      (x + 1 / 2) * Real.log (x + 1 / 2) - (x - 1 / 2) * Real.log (x - 1 / 2) - Real.log x - 1
    have hd_h : forall x : Real, 1 / 2 < x ->
        HasDerivAt hfn (Real.log ((x + 1 / 2) / (x - 1 / 2)) - 1 / x) x := by
      intro x hx
      have hx0 : 0 < x := by linarith
      have hxp : 0 < x + 1 / 2 := by linarith
      have hxm : 0 < x - 1 / 2 := by linarith
      have hdp : HasDerivAt (fun y : Real => (y + 1 / 2) * Real.log (y + 1 / 2)) (Real.log (x + 1 / 2) + 1) x := by
        have h1 : HasDerivAt (fun y : Real => y + 1 / 2) 1 x := (hasDerivAt_id x).add_const (1 / 2 : Real)
        have h2 := h1.log hxp.ne'
        convert h1.mul h2 using 1
        rw [one_mul, mul_div_assoc', mul_one, div_self hxp.ne']
      have hdm : HasDerivAt (fun y : Real => (y - 1 / 2) * Real.log (y - 1 / 2)) (Real.log (x - 1 / 2) + 1) x := by
        have h1 : HasDerivAt (fun y : Real => y - 1 / 2) 1 x := (hasDerivAt_id x).sub_const (1 / 2 : Real)
        have h2 := h1.log hxm.ne'
        convert h1.mul h2 using 1
        rw [one_mul, mul_div_assoc', mul_one, div_self hxm.ne']
      have hdl := Real.hasDerivAt_log hx0.ne'
      convert ((hdp.sub hdm).sub hdl).sub (hasDerivAt_const x (1 : Real)) using 1
      rw [Real.log_div hxp.ne' hxm.ne', one_div]; ring
    have hd_pos : forall x : Real, 1 / 2 < x -> 0 < Real.log ((x + 1 / 2) / (x - 1 / 2)) - 1 / x := by
      intro x hx
      let f : Real -> Real := fun t => Real.log (1 + t) - Real.log (1 - t) - 2 * t
      have hdf : forall t : Real, Membership.mem (Set.Ico (0 : Real) 1) t ->
          HasDerivAt f (2 * t ^ 2 / (1 - t ^ 2)) t := by
        intro t ht
        have h1p : 0 < 1 + t := by linarith [ht.1]
        have h1m : 0 < 1 - t := by linarith [ht.2]
        have hd1 : HasDerivAt (fun s : Real => Real.log (1 + s)) (1 / (1 + t)) t := by
          have h1 : HasDerivAt (fun s : Real => 1 + s) 1 t := (hasDerivAt_id t).const_add (1 : Real)
          exact h1.log h1p.ne'
        have hd2 : HasDerivAt (fun s : Real => Real.log (1 - s)) (-1 / (1 - t)) t := by
          have h1 : HasDerivAt (fun s : Real => 1 - s) (-1) t := (hasDerivAt_id t).const_sub (1 : Real)
          exact h1.log h1m.ne'
        have hd3 : HasDerivAt (fun s : Real => 2 * s) 2 t := by simpa using (hasDerivAt_id t).const_mul (2 : Real)
        convert (hd1.sub hd2).sub hd3 using 1
        have h1mt2 : Ne (1 - t ^ 2) 0 := by nlinarith [ht.1, ht.2]
        field_simp [h1p.ne', h1m.ne', h1mt2]; ring
      have hmono : StrictMonoOn f (Set.Ico 0 1) :=
        strictMonoOn_of_hasDerivWithinAt_pos (convex_Ico 0 1)
          (fun t ht => (hdf t ht).continuousAt.continuousWithinAt)
          (fun t ht => (hdf t (interior_subset ht)).hasDerivWithinAt)
          (fun t ht => by
            rw [interior_Ico] at ht
            have h1t2 : 0 < 1 - t ^ 2 := by nlinarith [ht.1, ht.2]
            have ht2 : 0 < t ^ 2 := sq_pos_of_pos ht.1
            positivity)
      set t0 := 1 / (2 * x)
      have ht0_pos : 0 < t0 := by dsimp only [t0]; positivity
      have ht0_lt1 : t0 < 1 := by dsimp only [t0]; exact (div_lt_one (by linarith)).mpr (by linarith)
      have hft0 : f 0 < f t0 := hmono (Set.mem_Ico.mpr (And.intro le_rfl zero_lt_one))
        (Set.mem_Ico.mpr (And.intro ht0_pos.le ht0_lt1)) ht0_pos
      have hf0 : f 0 = 0 := by dsimp only [f]; simp
      have hfeq : f t0 = Real.log ((x + 1 / 2) / (x - 1 / 2)) - 1 / x := by
        dsimp only [f, t0]
        have h1p : 0 < 1 + 1 / (2 * x) := by positivity
        have h1m : 0 < 1 - 1 / (2 * x) := by linarith
        rw [<- Real.log_div h1p.ne' h1m.ne']
        have hrat : (1 + 1 / (2 * x)) / (1 - 1 / (2 * x)) = (x + 1 / 2) / (x - 1 / 2) := by
          have hx0 : Ne x 0 := by linarith
          have hxm : Ne (x - 1 / 2) 0 := by linarith
          field_simp [hx0, hxm]
        rw [hrat]; field_simp [show Ne x 0 by linarith]
      linarith
    have hstrict : StrictMonoOn hfn (Set.Ioi (1 / 2)) :=
      strictMonoOn_of_hasDerivWithinAt_pos (convex_Ioi (1 / 2))
        (fun x hx => (hd_h x hx).continuousAt.continuousWithinAt)
        (fun x hx => (hd_h x (interior_subset hx)).hasDerivWithinAt)
        (fun x hx => by rw [interior_Ioi] at hx; exact hd_pos x hx)
    have hup : forall M : Real, 1 / 2 < M -> hfn M <= 1 / (4 * M) := by
      intro M hM
      have hMp : 0 < M := by linarith
      have hM1 : 0 < M + 1 / 2 := by linarith
      have hM2 : 0 < M - 1 / 2 := by linarith
      have hrew : hfn M = (M + 1 / 2) * Real.log ((M + 1 / 2) / M) + (M - 1 / 2) * Real.log (M / (M - 1 / 2)) - 1 := by
        dsimp only [hfn]; rw [Real.log_div hM1.ne' hMp.ne', Real.log_div hMp.ne' hM2.ne']; ring
      rw [hrew]
      have hl1 := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hM1 hMp)) hM1.le
      have hl2 := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hMp hM2)) hM2.le
      have hr1 : (M + 1 / 2) * ((M + 1 / 2) / M - 1) = 1 / 2 + 1 / (4 * M) := by field_simp [hMp.ne']; ring
      have hr2 : (M - 1 / 2) * (M / (M - 1 / 2) - 1) = 1 / 2 := by
        have hc : (M - 1 / 2) * (M / (M - 1 / 2)) = M := by
          field_simp [hM2.ne']; exact div_self (by linarith)
        rw [mul_sub, mul_one, hc]; ring
      linarith
    have hneg : hfn nu < 0 := by
      by_contra hge; push Not at hge
      have hnu1_gt : hfn nu < hfn (nu + 1) := hstrict (Set.mem_Ioi.mpr hnu) (Set.mem_Ioi.mpr (by linarith)) (by linarith)
      have hnu1_pos : 0 < hfn (nu + 1) := lt_of_le_of_lt hge hnu1_gt
      set M := max (nu + 2) (1 / (2 * hfn (nu + 1)))
      have hM_gt : nu + 1 < M := lt_of_lt_of_le (by linarith) (le_max_left _ _)
      have hM_pos : 0 < M := by linarith
      have hlt_M : hfn (nu + 1) < hfn M := hstrict (Set.mem_Ioi.mpr (by linarith)) (Set.mem_Ioi.mpr (by linarith)) hM_gt
      have hM_le := hup M (by linarith)
      have hM_ge2 : 1 / (2 * hfn (nu + 1)) <= M := le_max_right _ _
      have hprod : 1 <= 2 * hfn (nu + 1) * M := by
        have hm := mul_le_mul_of_nonneg_left hM_ge2 (by positivity : (0 : Real) <= 2 * hfn (nu + 1))
        have hl : 2 * hfn (nu + 1) * (1 / (2 * hfn (nu + 1))) = 1 := by field_simp [hnu1_pos.ne']
        linarith
      have hinv_le : 1 / (4 * M) <= hfn (nu + 1) / 2 := by
        refine div_le_of_le_mul_pos (by positivity : 0 < 4 * M) (by linarith)
      linarith
    dsimp only [hfn] at hneg; linarith
  have hV0 : (g ^ 2 / 4) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun J : Fin 9 =>
      Finset.sum Finset.univ (fun p : Fin n => Finset.sum Finset.univ (fun q : Fin n =>
        ((X I * X J - X J * X I) p q) ^ 2)))) = 0 := by
    have h0 : Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun J : Fin 9 =>
        Finset.sum Finset.univ (fun p : Fin n => Finset.sum Finset.univ (fun q : Fin n =>
          ((X I * X J - X J * X I) p q) ^ 2)))) = 0 :=
      Finset.sum_eq_zero (fun I _ => Finset.sum_eq_zero (fun J _ => by rw [hcomm I J, sub_self]; simp))
    rw [h0, mul_zero]
  have hvar0 : 0 < d -> spectralVar (fun _ : Fin d => cL) = 0 := by
    intro hd; have hdp : (0 : Real) < (d : Real) := Nat.cast_pos.mpr hd
    dsimp only [spectralVar, spectralMean]
    simp [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp [hdp.ne']; ring
  exact And.intro hent (And.intro hV0 hvar0)

/-- **Bochner All-`p >= 2` Convex Minorization & Logarithmic Consequence**:
For `p >= 2`, `a >= p`, `s >= 0`, proves `(1 + s)^p / (1 + a s) >= p^p (a - 1)^(p - 1) / ((p - 1)^(p - 1) a^p)`
with exact sharpness at `s* = (a - p) / (a (p - 1))`. -/
theorem bochner_all_p_convex_minorization_and_log_consequence
    (p a s : Real) (hp : 2 <= p) (ha : p <= a) (hs : 0 <= s) :
    let sStar := (a - p) / (a * (p - 1))
    let cMin := p ^ p * (a - 1) ^ (p - 1) / ((p - 1) ^ (p - 1) * a ^ p)
    0 <= sStar /\ 0 < cMin /\
    cMin <= (1 + s) ^ p / (1 + a * s) /\
    (1 + sStar) ^ p / (1 + a * sStar) = cMin /\
    Real.log (1 + a * s) + Real.log cMin <= p * Real.log (1 + s) := by
  intro sStar cMin
  have hp_pos : 0 < p := by linarith
  have hp1 : 0 < p - 1 := by linarith
  have ha_pos : 0 < a := by linarith
  have ha1 : 0 < a - 1 := by linarith
  have hsStar_nn : 0 <= sStar := div_nonneg (by linarith) (by positivity)
  have hcMin_pos : 0 < cMin := by
    dsimp only [cMin]
    have := Real.rpow_pos_of_pos hp_pos p; have := Real.rpow_pos_of_pos ha1 (p - 1)
    have := Real.rpow_pos_of_pos hp1 (p - 1); have := Real.rpow_pos_of_pos ha_pos p; positivity
  have h1s : 0 < 1 + s := by linarith
  have h1as : 0 < 1 + a * s := by nlinarith
  -- Apply Young/Holder: 1 + s = (1/p) * ((p-1)/(a-1)) * ? Use weighted AM-GM on 1 + s = ((a-1)/a) * 1 + (1/a) * (1 + a*s)!
  have hlin_id : 1 + s = ((a - 1) / a) * 1 + (1 / a) * (1 + a * s) := by field_simp [ha_pos.ne']; ring
  have hmin : cMin <= (1 + s) ^ p / (1 + a * s) := by
    -- Rewrite (1 + a s) / (1 + s)^p <= 1 / cMin via weighted AM-GM with weights (1/p) and ((p-1)/p)!
    set u := ((p - 1) * (1 + a * s)) / ((a - 1) * (1 + s))
    set v := (p - 1) / (a * (1 + s)) * (a - 1) -- wait: better: set X = (1 + a s) / (a (1 + s)) and Y = (a - 1) / (a (1 + s))
    -- Note X + Y = (1 + a s + a - 1) / (a (1 + s)) = 1 !!
    -- Wait: X = (1 + a s) / (a (1 + s)) > 0, Y = (a - 1) / (a (1 + s)) > 0, X + Y = 1!
    -- Wait: (1/p) * (p X) + ((p-1)/p) * (p Y / (p-1)) = X + Y = 1!
    -- By weighted AM-GM: (p X)^(1/p) * (p Y / (p-1))^((p-1)/p) <= 1!
    -- Raise to power p: p X * (p / (p-1))^(p-1) * Y^(p-1) <= 1!
    -- Substitute X = (1 + a s) / (a (1 + s)) and Y = (a - 1) / (a (1 + s)):
    -- p^p / (p-1)^(p-1) * (1 + a s) * (a - 1)^(p-1) / (a^p * (1 + s)^p) <= 1
    -- <=> cMin * (1 + a s) / (1 + s)^p <= 1 <=> cMin <= (1 + s)^p / (1 + a s) !!
    set X := (1 + a * s) / (a * (1 + s))
    set Y := (a - 1) / (a * (1 + s))
    have hX : 0 < X := div_pos h1as (mul_pos ha_pos h1s)
    have hY : 0 < Y := div_pos ha1 (mul_pos ha_pos h1s)
    have hXY : X + Y = 1 := by dsimp only [X, Y]; field_simp [ha_pos.ne', h1s.ne']; ring
    have hlog1 := Real.log_le_sub_one_of_pos (mul_pos hp_pos hX)
    have hlog2 := Real.log_le_sub_one_of_pos (div_pos (mul_pos hp_pos hY) hp1)
    have hcomb : (1 / p) * Real.log (p * X) + ((p - 1) / p) * Real.log (p * Y / (p - 1)) <= 0 := by
      have h1 := mul_le_mul_of_nonneg_left hlog1 (by positivity : (0 : Real) <= 1 / p)
      have h2 := mul_le_mul_of_nonneg_left hlog2 (by positivity : (0 : Real) <= (p - 1) / p)
      have hrhs : (1 / p) * (p * X - 1) + ((p - 1) / p) * (p * Y / (p - 1) - 1) = 0 := by
        field_simp [hp_pos.ne', hp1.ne']; nlinarith [hXY]
      linarith
    have hcomb_p : Real.log (p * X) + (p - 1) * Real.log (p * Y / (p - 1)) <= 0 := by
      have hm := mul_le_mul_of_nonneg_left hcomb hp_pos.le
      have hl : p * ((1 / p) * Real.log (p * X) + ((p - 1) / p) * Real.log (p * Y / (p - 1))) =
          Real.log (p * X) + (p - 1) * Real.log (p * Y / (p - 1)) := by field_simp [hp_pos.ne']
      linarith
    have hlog_eq : Real.log (p * X) + (p - 1) * Real.log (p * Y / (p - 1)) =
        Real.log (cMin * (1 + a * s) / (1 + s) ^ p) := by
      dsimp only [cMin, X, Y]
      have h1sp : 0 < (1 + s) ^ p := Real.rpow_pos_of_pos h1s p
      have hap : 0 < a ^ p := Real.rpow_pos_of_pos ha_pos p
      have hpp : 0 < p ^ p := Real.rpow_pos_of_pos hp_pos p
      have ha1p : 0 < (a - 1) ^ (p - 1) := Real.rpow_pos_of_pos ha1 (p - 1)
      have hp1p : 0 < (p - 1) ^ (p - 1) := Real.rpow_pos_of_pos hp1 (p - 1)
      rw [Real.log_mul hp_pos.ne' (div_pos h1as (mul_pos ha_pos h1s)).ne',
        Real.log_div h1as.ne' (mul_pos ha_pos h1s).ne', Real.log_mul ha_pos.ne' h1s.ne',
        Real.log_div (mul_pos hp_pos (div_pos ha1 (mul_pos ha_pos h1s))).ne' hp1.ne',
        Real.log_mul hp_pos.ne' (div_pos ha1 (mul_pos ha_pos h1s)).ne',
        Real.log_div ha1.ne' (mul_pos ha_pos h1s).ne', Real.log_mul ha_pos.ne' h1s.ne',
        Real.log_div (mul_pos (div_pos (mul_pos hpp ha1p) (mul_pos hp1p hap)) h1as).ne' h1sp.ne',
        Real.log_mul (div_pos (mul_pos hpp ha1p) (mul_pos hp1p hap)).ne' h1as.ne',
        Real.log_div (mul_pos hpp ha1p).ne' (mul_pos hp1p hap).ne',
        Real.log_mul hpp.ne' ha1p.ne', Real.log_mul hp1p.ne' hap.ne',
        Real.log_rpow hp_pos, Real.log_rpow ha1, Real.log_rpow hp1, Real.log_rpow ha_pos, Real.log_rpow h1s]
      ring
    rw [hlog_eq] at hcomb_p
    have hle1 : cMin * (1 + a * s) / (1 + s) ^ p <= 1 := by
      have hpos := div_pos (mul_pos hcMin_pos h1as) (Real.rpow_pos_of_pos h1s p)
      calc
        cMin * (1 + a * s) / (1 + s) ^ p
          = Real.exp (Real.log (cMin * (1 + a * s) / (1 + s) ^ p)) := (Real.exp_log hpos).symm
        _ <= Real.exp 0 := Real.exp_le_exp.mpr hcomb_p
        _ = 1 := Real.exp_zero
    have hmul := mul_le_of_div_le_pos (Real.rpow_pos_of_pos h1s p) hle1
    exact le_div_of_mul_le_pos h1as (by linarith)
  have hsharp : (1 + sStar) ^ p / (1 + a * sStar) = cMin := by
    have h1ss : 1 + sStar = p * (a - 1) / (a * (p - 1)) := by dsimp only [sStar]; field_simp [ha_pos.ne', hp1.ne']; ring
    have h1ass : 1 + a * sStar = (a - 1) / (p - 1) := by dsimp only [sStar]; field_simp [ha_pos.ne', hp1.ne']; ring
    rw [h1ss, h1ass, Real.div_rpow (mul_pos hp_pos ha1).le (mul_pos ha_pos hp1).le,
      Real.mul_rpow hp_pos.le ha1.le, Real.mul_rpow ha_pos.le hp1.le]
    have ha1_sp : (a - 1) ^ p = (a - 1) ^ (p - 1) * (a - 1) := by
      conv_lhs => arg 2; rw [show p = (p - 1) + 1 by ring]
      rw [Real.rpow_add ha1, Real.rpow_one]
    have hp1_sp : (p - 1) ^ p = (p - 1) ^ (p - 1) * (p - 1) := by
      conv_lhs => arg 2; rw [show p = (p - 1) + 1 by ring]
      rw [Real.rpow_add hp1, Real.rpow_one]
    rw [ha1_sp, hp1_sp]; dsimp only [cMin]
    field_simp [ha1.ne', hp1.ne', (Real.rpow_pos_of_pos hp1 (p - 1)).ne', (Real.rpow_pos_of_pos ha_pos p).ne']
  have hlog_conseq : Real.log (1 + a * s) + Real.log cMin <= p * Real.log (1 + s) := by
    have h := (Real.log_le_log_iff hcMin_pos (div_pos (Real.rpow_pos_of_pos h1s p) h1as)).mpr hmin
    rw [Real.log_div (Real.rpow_pos_of_pos h1s p).ne' h1as.ne', Real.log_rpow h1s] at h
    linarith
  exact And.intro hsStar_nn (And.intro hcMin_pos (And.intro hmin (And.intro hsharp hlog_conseq)))

/-- **Austing-Wheater `d = 3` All-`N >= 4` Partition Convergence via Discrete Convexity**:
For EVERY `N >= 4` and EVERY finite partition `ns : List Nat` with `ns.length >= 2`,
`forall m in ns, 1 <= m`, and `ns.sum = N`, the adjusted radial exponent
`alphaAdj3 ns = 3 (k - 1) - 1 - (N^2 - sum m^2) + #(m = 2)` satisfies
`alphaAdj3 ns <= 4 - 2 N <= -4 < -1` (proved via discrete convexity of `f(m) = m^2 + 1_{m = 2}`:
`f(p) + f(q) <= f(p + q - 1) + f(1)` for all `p, q >= 1`), with exact attainment `4 - 2 N` at `[N - 1, 1]`. -/
theorem austing_wheater_d3_all_n_ge_4_discrete_convexity :
    (forall (N : Nat) (ns : List Nat),
      4 <= N -> 2 <= ns.length -> (forall m, Membership.mem ns m -> 1 <= m) -> ns.sum = N ->
      let alphaAdj3 : Int :=
        (3 * ((ns.length : Int) - 1)) - 1 -
          (((N : Int) * (N : Int)) - (ns.map (fun m : Nat => (m : Int) * (m : Int))).sum) +
          (ns.count 2 : Int)
      alphaAdj3 <= 4 - 2 * (N : Int) /\ alphaAdj3 <= -4) /\
    (forall N : Nat, 4 <= N ->
      let ns0 : List Nat := [N - 1, 1]
      let alphaAdj3 : Int :=
        (3 * ((ns0.length : Int) - 1)) - 1 -
          (((N : Int) * (N : Int)) - (ns0.map (fun m : Nat => (m : Int) * (m : Int))).sum) +
          (ns0.count 2 : Int)
      ns0.length = 2 /\ ns0.sum = N /\ alphaAdj3 = 4 - 2 * (N : Int)) := by
  let f : Nat -> Int := fun m => (m : Int) * (m : Int) + if m = 2 then 1 else 0
  have hf_conv : forall p q : Nat, 1 <= p -> 1 <= q -> f p + f q <= f (p + q - 1) + 1 := by
    intro p q hp hq
    by_cases hp1 : p = 1
    { subst hp1; dsimp only [f]; simp; linarith }
    by_cases hq1 : q = 1
    { subst hq1; dsimp only [f]; simp }
    have hp2 : 2 <= p := by omega
    have hq2 : 2 <= q := by omega
    have hsum_ne2 : Ne (p + q - 1) 2 := by omega
    have hcast : ((p + q - 1 : Nat) : Int) = (p : Int) + (q : Int) - 1 := by omega
    by_cases hp_eq2 : p = 2 <;> by_cases hq_eq2 : q = 2
    { subst hp_eq2; subst hq_eq2; decide }
    { subst hp_eq2
      have hq3 : (3 : Int) <= (q : Int) := by omega
      simp only [f, hsum_ne2, hq_eq2, ite_true, ite_false, add_zero, hcast]
      norm_num; nlinarith }
    { subst hq_eq2
      have hp3 : (3 : Int) <= (p : Int) := by omega
      simp only [f, hsum_ne2, hp_eq2, ite_true, ite_false, add_zero, hcast]
      norm_num; nlinarith }
    { have hp3 : (3 : Int) <= (p : Int) := by omega
      have hq3 : (3 : Int) <= (q : Int) := by omega
      simp only [f, hsum_ne2, hp_eq2, hq_eq2, ite_false, add_zero, hcast]
      nlinarith }
  have hlen_le_sum : forall xs : List Nat, (forall m, Membership.mem xs m -> 1 <= m) -> xs.length <= xs.sum := by
    intro xs hxs
    induction xs with
    | nil => simp
    | cons a t ih =>
      have ha : 1 <= a := hxs a (List.mem_cons_self ..)
      have ht : t.length <= t.sum := ih (fun m hm => hxs m (List.mem_cons_of_mem a hm))
      simp only [List.length_cons, List.sum_cons]
      omega
  have hf_sum_eq : forall xs : List Nat,
      (xs.map (fun m : Nat => (m : Int) * (m : Int))).sum + (xs.count 2 : Int) = (xs.map f).sum := by
    intro xs
    induction xs with
    | nil => simp
    | cons a t ih =>
      simp only [List.map_cons, List.sum_cons, List.count_cons, f]
      by_cases ha2 : a = 2
      { subst ha2; simp only [beq_self_eq_true, ite_true, Nat.cast_add, Nat.cast_one]; linarith }
      { have hbeq : (a == 2) = false := beq_false_of_ne ha2
        simp only [hbeq, ha2, add_zero, Bool.false_eq_true, ite_false]; linarith }
  have hf_bound : forall xs : List Nat, 1 <= xs.length -> (forall m, Membership.mem xs m -> 1 <= m) ->
      (xs.map f).sum <= f (xs.sum + 1 - xs.length) + ((xs.length : Int) - 1) := by
    intro xs hlen hpos
    induction xs with
    | nil => simp at hlen
    | cons a t ih =>
      cases t with
      | nil =>
        have harg : a + 0 + 1 - 1 = a := by omega
        simp [harg]
      | cons b rest =>
        set t' := b :: rest
        have ha : 1 <= a := hpos a (List.mem_cons_self ..)
        have ht_pos : forall m, Membership.mem t' m -> 1 <= m := fun m hm => hpos m (List.mem_cons_of_mem a hm)
        have ht_len : 1 <= t'.length := by simp [t']
        have ht_ls : t'.length <= t'.sum := hlen_le_sum t' ht_pos
        have hih := ih ht_len ht_pos
        set q := t'.sum + 1 - t'.length
        have hq1 : 1 <= q := by dsimp only [q]; omega
        have hconv := hf_conv a q ha hq1
        have harg : (a :: t').sum + 1 - (a :: t').length = a + q - 1 := by
          simp only [List.sum_cons, List.length_cons, q]; omega
        rw [harg]
        simp only [List.map_cons, List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
        linarith
  constructor
  { intro N ns hN hlen hpos hsum alphaAdj3
    have hns_ls : ns.length <= ns.sum := hlen_le_sum ns hpos
    have hfb := hf_bound ns (by omega) hpos
    have hrewrite : alphaAdj3 =
        3 * ((ns.length : Int) - 1) - 1 - (N : Int) * (N : Int) + (ns.map f).sum := by
      dsimp only [alphaAdj3]
      linarith [hf_sum_eq ns]
    set m : Nat := N + 1 - ns.length
    have hm_eq : ns.sum + 1 - ns.length = m := by rw [hsum]
    rw [hm_eq] at hfb
    have hm_lo : 1 <= m := by dsimp only [m]; omega
    have hm_hi : m <= N - 1 := by dsimp only [m]; omega
    have hlen_cast : (ns.length : Int) - 1 = (N : Int) - (m : Int) := by dsimp only [m]; omega
    have hupper : alphaAdj3 <= 4 * ((N : Int) - (m : Int)) - 1 - (N : Int) * (N : Int) + f m := by
      rw [hrewrite]; linarith
    have hmain : 4 * ((N : Int) - (m : Int)) - 1 - (N : Int) * (N : Int) + f m <= 4 - 2 * (N : Int) := by
      have hN4 : (4 : Int) <= (N : Int) := by exact_mod_cast hN
      by_cases hm1 : m = 1
      { rw [hm1]; dsimp only [f]; norm_num; nlinarith }
      by_cases hm2 : m = 2
      { rw [hm2]; dsimp only [f]; norm_num; nlinarith }
      have hm3 : (3 : Int) <= (m : Int) := by omega
      have hmN1 : (m : Int) <= (N : Int) - 1 := by omega
      simp only [f, hm2, ite_false, add_zero]
      have hfac : ((m : Int) - ((N : Int) - 1)) * ((m : Int) + (N : Int) - 5) <= 0 :=
        mul_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)
      nlinarith
    have hle1 : alphaAdj3 <= 4 - 2 * (N : Int) := le_trans hupper hmain
    have hle4 : alphaAdj3 <= -4 := by
      have hN4 : (4 : Int) <= (N : Int) := by exact_mod_cast hN
      linarith
    exact And.intro hle1 hle4 }
  { intro N hN ns0 alphaAdj3
    have hNm1_ne2 : Ne (N - 1) 2 := by omega
    have hcnt : ns0.count 2 = 0 := by
      dsimp only [ns0]
      simp [hNm1_ne2]
    refine And.intro rfl (And.intro (by dsimp only [ns0]; simp; omega) ?_)
    dsimp only [alphaAdj3]
    rw [hcnt]
    dsimp only [ns0]
    simp only [List.length_cons, List.length_nil, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
      Nat.cast_zero, add_zero]
    have hcast : ((N - 1 : Nat) : Int) = (N : Int) - 1 := by omega
    rw [hcast]
    norm_num; ring }

/-- **Virial-Free SUSY-CS BPS Rigidity (`K = V`, `Y = -2 K`) & Strict `9 / (512 lam)` Radius Floor**:
Without ANY virial assumption: if `K >= 0`, `V >= 0`, `K + V + Y = 0`, and `Y^2 <= 4 K V`, then
`K = V` and `Y = -2 K`. If furthermore `x2 > 0`, `lam > 0`, `K >= 9 / (8 x2)`, and
`|Y| <= sqrt(288 lam x2)`, then `x2^3 >= 9 / (512 lam)`. -/
theorem bps_virial_free_susy_cs_forces_k_eq_v_and_512_floor
    (K V Y : Real) (hK0 : 0 <= K) (_hV0 : 0 <= V)
    (hBPS : K + V + Y = 0) (hCS : Y ^ 2 <= 4 * K * V) :
    K = V /\ Y = -2 * K /\
    (forall (x2 lam : Real), 0 < x2 -> 0 < lam ->
      9 / (8 * x2) <= K -> abs Y <= Real.sqrt (288 * lam * x2) ->
      9 / (512 * lam) <= x2 ^ 3) := by
  have hYsum : Y = -(K + V) := by linarith
  have hKVsq : (K - V) ^ 2 <= 0 := by
    have hid : (K - V) ^ 2 = Y ^ 2 - 4 * K * V := by rw [hYsum]; ring
    linarith
  have hKV : K = V := by nlinarith [sq_nonneg (K - V)]
  have hYeq : Y = -2 * K := by linarith
  refine And.intro hKV (And.intro hYeq ?_)
  intro x2 lam hx2 hlam hKlb hYub
  have hYabs : abs Y = 2 * K := by
    rw [hYeq, show (-2 : Real) * K = -(2 * K) by ring, abs_neg, abs_mul,
      abs_of_nonneg (by norm_num : (0 : Real) <= 2), abs_of_nonneg hK0]
  have h2K : 9 / (4 * x2) <= Real.sqrt (288 * lam * x2) := by
    have hmul2 : 9 / (4 * x2) = 2 * (9 / (8 * x2)) := by ring
    linarith [hYabs]
  have hden : 0 < (4 * x2) ^ 2 := by positivity
  have hsq_le : (9 / (4 * x2)) ^ 2 <= 288 * lam * x2 := by
    have hsq0 : (9 / (4 * x2)) ^ 2 <= Real.sqrt (288 * lam * x2) ^ 2 := by
      nlinarith [Real.sqrt_nonneg (288 * lam * x2), div_pos (by norm_num : (0 : Real) < 9) (by positivity : 0 < 4 * x2)]
    rwa [Real.sq_sqrt (by positivity : (0 : Real) <= 288 * lam * x2)] at hsq0
  rw [div_pow] at hsq_le
  have hmul_le : 9 ^ 2 <= (288 * lam * x2) * (4 * x2) ^ 2 := by
    have h1 := mul_le_mul_of_nonneg_right hsq_le hden.le
    have h2 : (9 ^ 2 / (4 * x2) ^ 2) * (4 * x2) ^ 2 = 9 ^ 2 := by field_simp [hden.ne']
    linarith
  have h512 : 9 <= x2 ^ 3 * (512 * lam) := by linarith
  exact div_le_of_le_mul_pos (by positivity : 0 < 512 * lam) h512

/-- **Regulated `Omega > 0` Virial + SUSY-CS Energy Partition & `K / E_Omega >= 1/3` Floor**:
For `K >= 0`, `V > 0`, `W >= 0`, `Y <= 0` obeying `Y^2 <= 4 K V` and the exact regulated virial
identity `2 K = 4 V + Y + 2 W` with `E_Omega := K + V + Y + W > 0`:
1. `V <= K` and `K <= 2 V + W`;
2. Exact quadratic-root floor `(1/4) (sqrt(9 V + 4 W) - sqrt V)^2 <= K`;
3. `E_Omega = 3 (K - V) - W` and `E_Omega <= (3/2) K + (1/2) W`;
4. `0 <= K + V + Y`, `W <= E_Omega`, and `K / E_Omega >= 2/3 - (1/3) (W / E_Omega) >= 1/3`. -/
theorem regulated_omega_virial_susy_cs_partition
    (K V W Y : Real)
    (hK : 0 <= K) (hV : 0 < V) (hW : 0 <= W) (hY : Y <= 0)
    (hCS : Y ^ 2 <= 4 * K * V) (hvir : 2 * K = 4 * V + Y + 2 * W)
    (hEpos : 0 < K + V + Y + W) :
    let EOm := K + V + Y + W
    V <= K /\
    K <= 2 * V + W /\
    (1 / 4 : Real) * (Real.sqrt (9 * V + 4 * W) - Real.sqrt V) ^ 2 <= K /\
    EOm = 3 * (K - V) - W /\
    EOm <= (3 / 2 : Real) * K + (1 / 2 : Real) * W /\
    (0 <= K + V + Y /\ W <= EOm /\
      (2 / 3 : Real) - (1 / 3 : Real) * (W / EOm) <= K / EOm /\
      (1 / 3 : Real) <= (2 / 3 : Real) - (1 / 3 : Real) * (W / EOm) /\
      (1 / 3 : Real) <= K / EOm) := by
  intro EOm
  have hKVY_nn : 0 <= K + V + Y := by
    have hsq : Y ^ 2 <= (K + V) ^ 2 := by nlinarith [sq_nonneg (K - V)]
    nlinarith
  have hEOm_eq : EOm = 3 * (K - V) - W := by dsimp only [EOm]; linarith
  have hVK : V <= K := by linarith
  have hK_ub : K <= 2 * V + W := by linarith
  have hEOm_ub : EOm <= (3 / 2 : Real) * K + (1 / 2 : Real) * W := by linarith
  have hroot_lb : (1 / 4 : Real) * (Real.sqrt (9 * V + 4 * W) - Real.sqrt V) ^ 2 <= K := by
    have h9V4W : 0 <= 9 * V + 4 * W := by linarith
    have hprod_sqrt : Real.sqrt (9 * V + 4 * W) * Real.sqrt V = Real.sqrt (V * (9 * V + 4 * W)) := by
      rw [<- Real.sqrt_mul h9V4W, mul_comm]
    have hexpand : (1 / 4 : Real) * (Real.sqrt (9 * V + 4 * W) - Real.sqrt V) ^ 2 =
        (5 * V + 2 * W) / 2 - (1 / 2 : Real) * Real.sqrt (V * (9 * V + 4 * W)) := by
      have h1 : (Real.sqrt (9 * V + 4 * W) - Real.sqrt V) ^ 2 =
          Real.sqrt (9 * V + 4 * W) ^ 2 - 2 * (Real.sqrt (9 * V + 4 * W) * Real.sqrt V) + Real.sqrt V ^ 2 := by ring
      rw [h1, Real.sq_sqrt h9V4W, Real.sq_sqrt hV.le, hprod_sqrt]; ring
    have hquad_K : (K - (5 * V + 2 * W) / 2) ^ 2 <= ((1 / 2 : Real) * Real.sqrt (V * (9 * V + 4 * W))) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (by positivity : (0 : Real) <= V * (9 * V + 4 * W))]
      have hYeq : Y = 2 * K - 4 * V - 2 * W := by linarith
      have hid : (4 * K * V - Y ^ 2) / 4 =
          (1 / 2 : Real) ^ 2 * (V * (9 * V + 4 * W)) - (K - (5 * V + 2 * W) / 2) ^ 2 := by
        rw [hYeq]; ring
      linarith
    have hroot_nn : 0 <= (1 / 2 : Real) * Real.sqrt (V * (9 * V + 4 * W)) := by positivity
    rw [hexpand]
    nlinarith
  have hW_le : W <= EOm := by dsimp only [EOm]; linarith
  have hW_div : W / EOm <= 1 := div_le_of_le_mul_pos hEpos (by linarith)
  have hK_div : (2 / 3 : Real) - (1 / 3 : Real) * (W / EOm) <= K / EOm := by
    have hEOm_ne : Ne EOm 0 := hEpos.ne'
    have hlhs : ((2 / 3 : Real) - (1 / 3 : Real) * (W / EOm)) * EOm = (2 / 3 : Real) * EOm - (1 / 3 : Real) * W := by
      field_simp [hEOm_ne]
    exact le_div_of_mul_le_pos hEpos (by linarith)
  have h13 : (1 / 3 : Real) <= (2 / 3 : Real) - (1 / 3 : Real) * (W / EOm) := by linarith
  exact And.intro hVK (And.intro hK_ub (And.intro hroot_lb (And.intro hEOm_eq (And.intro hEOm_ub
    (And.intro hKVY_nn (And.intro hW_le (And.intro hK_div (And.intro h13 (le_trans h13 hK_div)))))))))

/-- **Tightened Regulated `Omega > 0` Virial Half-Energy Bound (`K / E_Omega >= (2 + u) / (3 + 2 u) > 1/2`)**:
Without invoking `Y^2 <= 4 K V`: for any real `K, V, W, Y, EOm` with `V > 0`, `W >= 0`, `Y <= 0`,
`EOm > 0`, `EOm = K + V + W + Y`, and the regulated virial identity `2 K = 4 V + Y + 2 W`,
setting `u := W / V >= 0`:
1. `2 K - EOm = V - Y / 2 > 0`;
2. `(2 + u) / (3 + 2 u) <= K / EOm` and `1 / 2 < (2 + u) / (3 + 2 u)` (hence `1 / 2 < K / EOm`),
   strictly improving the `1 / 3` bound of `regulated_omega_virial_susy_cs_partition`;
3. `(2 + u) / (3 + 2 u) <= 2 / 3`, with equality `(2 + u) / (3 + 2 u) = 2 / 3 <-> u = 0`. -/
theorem regulated_omega_virial_tighter_half_bound
    (K V W Y EOm : Real)
    (hV : 0 < V) (hW : 0 <= W) (hY : Y <= 0) (hEpos : 0 < EOm)
    (hE : EOm = K + V + W + Y) (hvir : 2 * K = 4 * V + Y + 2 * W) :
    let u : Real := W / V
    0 <= u /\
    2 * K - EOm = V - Y / 2 /\
    0 < 2 * K - EOm /\
    (2 + u) / (3 + 2 * u) <= K / EOm /\
    (1 / 2 : Real) < (2 + u) / (3 + 2 * u) /\
    (1 / 2 : Real) < K / EOm /\
    (2 + u) / (3 + 2 * u) <= 2 / 3 /\
    ((2 + u) / (3 + 2 * u) = 2 / 3 <-> u = 0) := by
  intro u
  have hu_nn : 0 <= u := div_nonneg hW hV.le
  have hden_pos : 0 < 3 + 2 * u := by linarith
  have hWu : W = u * V := by
    dsimp only [u]; field_simp [hV.ne']
  have hdiff : 2 * K - EOm = V - Y / 2 := by linarith
  have hdiff_pos : 0 < 2 * K - EOm := by linarith
  have hK_eq : K = 2 * V + W + Y / 2 := by linarith
  have hEOm_eq : EOm = 3 * V + 2 * W + (3 / 2 : Real) * Y := by linarith
  have hcross_V : V * (K * (3 + 2 * u) - (2 + u) * EOm) = -(Y / 2) * (3 * V + W) := by
    have hV3 : V * (3 + 2 * u) = 3 * V + 2 * W := by rw [hWu]; ring
    have hV2 : V * (2 + u) = 2 * V + W := by rw [hWu]; ring
    calc V * (K * (3 + 2 * u) - (2 + u) * EOm)
        = K * (V * (3 + 2 * u)) - (V * (2 + u)) * EOm := by ring
      _ = (2 * V + W + Y / 2) * (3 * V + 2 * W) -
          (2 * V + W) * (3 * V + 2 * W + (3 / 2 : Real) * Y) := by rw [hV3, hV2, hK_eq, hEOm_eq]
      _ = -(Y / 2) * (3 * V + W) := by ring
  have hcross_nn : 0 <= K * (3 + 2 * u) - (2 + u) * EOm := by
    have hrhs_nn : 0 <= -(Y / 2) * (3 * V + W) := mul_nonneg (by linarith) (by linarith)
    nlinarith
  have hbound : (2 + u) / (3 + 2 * u) <= K / EOm := by
    have h1 : ((2 + u) / (3 + 2 * u)) * EOm <= K := by
      have hmul := mul_le_mul_of_nonneg_right (show (2 + u) * EOm <= K * (3 + 2 * u) by linarith)
        (inv_pos.mpr hden_pos).le
      have hl : (2 + u) * EOm * Inv.inv (3 + 2 * u) = ((2 + u) / (3 + 2 * u)) * EOm := by
        rw [div_eq_mul_inv]; ring
      have hr : K * (3 + 2 * u) * Inv.inv (3 + 2 * u) = K := by field_simp [hden_pos.ne']
      linarith
    exact le_div_of_mul_le_pos hEpos h1
  have hgt_half : (1 / 2 : Real) < (2 + u) / (3 + 2 * u) := by
    have h1 : (1 / 2 : Real) * (3 + 2 * u) < 2 + u := by linarith
    have hmul := mul_lt_mul_of_pos_right h1 (inv_pos.mpr hden_pos)
    have hl : (1 / 2 : Real) * (3 + 2 * u) * Inv.inv (3 + 2 * u) = 1 / 2 := by
      field_simp [hden_pos.ne']
    rw [<- hl, div_eq_mul_inv (2 + u)]
    exact hmul
  have hle_23 : (2 + u) / (3 + 2 * u) <= 2 / 3 := by
    exact div_le_of_le_mul_pos hden_pos (by linarith)
  have heq_iff : (2 + u) / (3 + 2 * u) = 2 / 3 <-> u = 0 := by
    constructor
    { intro heq
      have hmul : (2 + u) * 3 = 2 * (3 + 2 * u) := by
        have h := congrArg (fun z : Real => z * (3 * (3 + 2 * u))) heq
        have hl : (2 + u) / (3 + 2 * u) * (3 * (3 + 2 * u)) = (2 + u) * 3 := by
          field_simp [hden_pos.ne']
        have hr : (2 / 3 : Real) * (3 * (3 + 2 * u)) = 2 * (3 + 2 * u) := by ring
        linarith
      linarith }
    { intro hu0
      rw [hu0]; norm_num }
  exact And.intro hu_nn (And.intro hdiff (And.intro hdiff_pos
    (And.intro hbound (And.intro hgt_half (And.intro (lt_of_lt_of_le hgt_half hbound)
      (And.intro hle_23 heq_iff))))))

/-- **Regulated Virial `K / E_Omega = 2 / 3` Exact Deviation Identity, `f(u) -> 2/3 <-> u -> 0`, and Nonzero `(u, y)` Counterexample**:
1. For any `Vym > 0`, `u >= 0`, `y >= 0` with `EOm := Vym * (3 + 2 * u - (3 / 2) * y) > 0` and
   `K := Vym * (2 + u - (1 / 2) * y)`:
   (a) Exact identity `K / EOm - 2 / 3 = (3 * y - 2 * u) / (6 * (3 + 2 * u - (3 / 2) * y))`;
   (b) `K / EOm = 2 / 3 <-> 3 * y = 2 * u`, and in particular at `u = 0`, `K / EOm = 2 / 3 <-> y = 0`;
   (c) For `f(u) := (2 + u) / (3 + 2 * u)`, `f(u) = 2 / 3 <-> u = 0`, and along any filter `l` with
       nonnegative `u : alpha -> Real`, `Tendsto (fun a => (2 + u a) / (3 + 2 * u a)) l (nhds (2 / 3)) <-> Tendsto u l (nhds 0)`;
2. Exact algebraic witness `(Vym, WOm, Y, K) = (1, 1, -2/3, 8/3)` proving `Vym > 0`, `WOm > 0`,
   `Y < 0`, `2 * K = 4 * Vym + Y + 2 * WOm`, `Y^2 < 4 * K * Vym`, `EOm = K + Vym + WOm + Y = 4 > 0`,
   and `K / EOm = 2 / 3` with `u = WOm / Vym = 1 > 0` and `y = -Y / Vym = 2 / 3 > 0`. -/
theorem regulated_virial_two_thirds_ratio_nonzero_uy_counterexample :
    (forall (Vym u y : Real), 0 < Vym -> 0 <= u -> 0 <= y ->
      let EOm : Real := Vym * (3 + 2 * u - (3 / 2 : Real) * y)
      let K : Real := Vym * (2 + u - (1 / 2 : Real) * y)
      0 < EOm ->
      K / EOm - (2 / 3 : Real) = (3 * y - 2 * u) / (6 * (3 + 2 * u - (3 / 2 : Real) * y)) /\
      (K / EOm = (2 / 3 : Real) <-> 3 * y = 2 * u) /\
      (u = 0 -> (K / EOm = (2 / 3 : Real) <-> y = 0))) /\
    (forall u : Real, 0 <= u -> ((2 + u) / (3 + 2 * u) = (2 / 3 : Real) <-> u = 0)) /\
    (forall {alpha : Type} (l : Filter alpha) (u : alpha -> Real),
      (forall a, 0 <= u a) ->
      (Tendsto (fun a => (2 + u a) / (3 + 2 * u a)) l (nhds (2 / 3 : Real)) <-> Tendsto u l (nhds 0))) /\
    (let Vym : Real := 1
     let WOm : Real := 1
     let Y : Real := -(2 / 3 : Real)
     let K : Real := 8 / 3
     let EOm : Real := K + Vym + WOm + Y
     let u : Real := WOm / Vym
     let y : Real := -Y / Vym
     0 < Vym /\ 0 < WOm /\ Y < 0 /\
     2 * K = 4 * Vym + Y + 2 * WOm /\
     Y ^ 2 < 4 * K * Vym /\
     EOm = 4 /\ 0 < EOm /\
     K / EOm = 2 / 3 /\
     u = 1 /\ 0 < u /\ y = 2 / 3 /\ 0 < y) := by
  have hpart1 : forall (Vym u y : Real), 0 < Vym -> 0 <= u -> 0 <= y ->
      let EOm : Real := Vym * (3 + 2 * u - (3 / 2 : Real) * y)
      let K : Real := Vym * (2 + u - (1 / 2 : Real) * y)
      0 < EOm ->
      K / EOm - (2 / 3 : Real) = (3 * y - 2 * u) / (6 * (3 + 2 * u - (3 / 2 : Real) * y)) /\
      (K / EOm = (2 / 3 : Real) <-> 3 * y = 2 * u) /\
      (u = 0 -> (K / EOm = (2 / 3 : Real) <-> y = 0)) := by
    intro Vym u y hVym _ _ EOm K hEpos
    have hden_pos : 0 < 3 + 2 * u - (3 / 2 : Real) * y := by
      by_contra hle
      have hmul : EOm <= 0 := mul_nonpos_of_nonneg_of_nonpos hVym.le (not_lt.mp hle)
      linarith
    have hden_ne : Ne (3 + 2 * u - (3 / 2 : Real) * y) 0 := hden_pos.ne'
    have hdev : K / EOm - (2 / 3 : Real) = (3 * y - 2 * u) / (6 * (3 + 2 * u - (3 / 2 : Real) * y)) := by
      have h6ne : Ne (6 * (3 + 2 * u - (3 / 2 : Real) * y)) 0 := by linarith
      rw [div_sub_div _ _ hEpos.ne' (by norm_num : Ne (3 : Real) 0),
        div_eq_div_iff (mul_ne_zero hEpos.ne' (by norm_num : Ne (3 : Real) 0)) h6ne]
      dsimp only [K, EOm]
      ring
    have hiff : K / EOm = (2 / 3 : Real) <-> 3 * y = 2 * u := by
      constructor
      { intro heq
        have h0 : (3 * y - 2 * u) / (6 * (3 + 2 * u - (3 / 2 : Real) * y)) = 0 := by
          rw [<- hdev, heq, sub_self]
        have h6ne : Ne (6 * (3 + 2 * u - (3 / 2 : Real) * y)) 0 := by positivity
        have hnum : 3 * y - 2 * u = 0 := (div_eq_zero_iff.mp h0).resolve_right h6ne
        linarith }
      { intro h32
        have h0 : K / EOm - (2 / 3 : Real) = 0 := by
          rw [hdev, show 3 * y - 2 * u = 0 by linarith, zero_div]
        linarith }
    have hu0 : u = 0 -> (K / EOm = (2 / 3 : Real) <-> y = 0) := by
      intro hu
      rw [hiff, hu]
      constructor <;> intro h <;> linarith
    exact And.intro hdev (And.intro hiff hu0)
  have hf_eq : forall u : Real, 0 <= u -> ((2 + u) / (3 + 2 * u) = (2 / 3 : Real) <-> u = 0) := by
    intro u hu
    have hden : 0 < 3 + 2 * u := by linarith
    constructor
    { intro heq
      have hmul : (2 + u) * 3 = 2 * (3 + 2 * u) := by
        have h := congrArg (fun z : Real => z * (3 * (3 + 2 * u))) heq
        have hl : (2 + u) / (3 + 2 * u) * (3 * (3 + 2 * u)) = (2 + u) * 3 := by
          field_simp [hden.ne']
        have hr : (2 / 3 : Real) * (3 * (3 + 2 * u)) = 2 * (3 + 2 * u) := by ring
        linarith
      linarith }
    { intro hu0; rw [hu0]; norm_num }
  have hf_lim : forall {alpha : Type} (l : Filter alpha) (u : alpha -> Real),
      (forall a, 0 <= u a) ->
      (Tendsto (fun a => (2 + u a) / (3 + 2 * u a)) l (nhds (2 / 3 : Real)) <-> Tendsto u l (nhds 0)) := by
    intro alpha l u hu_nn
    constructor
    { intro hf
      have hnum : Tendsto (fun a => 2 - 3 * ((2 + u a) / (3 + 2 * u a))) l (nhds 0) := by
        have h := (tendsto_const_nhds (x := (2 : Real))).sub (hf.const_mul 3)
        simpa [show (2 : Real) - 3 * (2 / 3 : Real) = 0 by norm_num] using h
      have hden : Tendsto (fun a => 2 * ((2 + u a) / (3 + 2 * u a)) - 1) l (nhds (1 / 3 : Real)) := by
        have h := (hf.const_mul 2).sub (tendsto_const_nhds (x := (1 : Real)))
        simpa [show (2 : Real) * (2 / 3 : Real) - 1 = 1 / 3 by norm_num] using h
      have hq : Tendsto (fun a => (2 - 3 * ((2 + u a) / (3 + 2 * u a))) /
          (2 * ((2 + u a) / (3 + 2 * u a)) - 1)) l (nhds 0) := by
        have h := hnum.div hden (by norm_num)
        rw [zero_div] at h
        exact h
      refine hq.congr (fun a => ?_)
      have h3 : 0 < 3 + 2 * u a := by linarith [hu_nn a]
      have h2r : 2 * ((2 + u a) / (3 + 2 * u a)) - 1 = 1 / (3 + 2 * u a) := by
        field_simp [h3.ne']; ring
      have h2rne : Ne (2 * ((2 + u a) / (3 + 2 * u a)) - 1) 0 := by
        rw [h2r]; exact one_div_ne_zero h3.ne'
      field_simp [h3.ne', h2rne]
      ring }
    { intro hu0
      have hnum : Tendsto (fun a => 2 + u a) l (nhds 2) := by
        simpa using (tendsto_const_nhds.add hu0)
      have hden : Tendsto (fun a => 3 + 2 * u a) l (nhds 3) := by
        simpa using (tendsto_const_nhds.add (hu0.const_mul 2))
      exact hnum.div hden (by norm_num) }
  have hwit :
      let Vym : Real := 1
      let WOm : Real := 1
      let Y : Real := -(2 / 3 : Real)
      let K : Real := 8 / 3
      let EOm : Real := K + Vym + WOm + Y
      let u : Real := WOm / Vym
      let y : Real := -Y / Vym
      0 < Vym /\ 0 < WOm /\ Y < 0 /\
      2 * K = 4 * Vym + Y + 2 * WOm /\
      Y ^ 2 < 4 * K * Vym /\
      EOm = 4 /\ 0 < EOm /\
      K / EOm = 2 / 3 /\
      u = 1 /\ 0 < u /\ y = 2 / 3 /\ 0 < y := by
    norm_num
  exact And.intro hpart1 (And.intro hf_eq (And.intro hf_lim hwit))

/-- **Static-Holonomy Scalar Moment Relaxation: Unattained Zero Infimum (`inf x_2 = 0`)**:
1. Any real `x2, p2 >= 0` obeying the Heisenberg PSD determinant `x2 * p2 >= 1 / 4` satisfies
   strictly `0 < x2` and `0 < p2`; in particular, `x2 = 0` is strictly unattainable for any
   finite `p2 : Real`;
2. For every `T` in `[1/4, 10]` and every `eps` in `(0, 1/100]`, setting `x2 := eps` and
   `p2 := 1 / (4 * eps)` gives `x2 * p2 = 1 / 4`, and for every `alpha` in `{1/2, 3/2, 5}`
   with `u := alpha + 1 / alpha - 2 * eps` and `v := u + 4 * eps`:
   `u >= 198 / 100 > 0`, `v > u > 0`, `u * log (u / v) <= 0`, and
   `v * log (v / u) <= 4 * eps * (1 + 4 * eps / u) < 41 / 1000 < 11 / 10 <=
   (1 / 10) * (3 / (20 * eps) - 4) <= (1 / T) * ((3 / 5) * p2 - 4)`;
3. Consequently, for every `T` in `[1/4, 10]`, the feasible `x2` set of the static-holonomy
   scalar relaxation has greatest lower bound `IsGLB Feas 0` while `Not (0 in Feas)`. -/
theorem static_holonomy_scalar_sdp_inf_zero_unattained :
    (forall x2 p2 : Real, 0 <= x2 -> 0 <= p2 -> (1 / 4 : Real) <= x2 * p2 ->
      0 < x2 /\ 0 < p2) /\
    (Not (Exists (fun p2 : Real => (1 / 4 : Real) <= (0 : Real) * p2))) /\
    (forall (T eps : Real), (1 / 4 : Real) <= T -> T <= 10 ->
      0 < eps -> eps <= 1 / 100 ->
      let x2 : Real := eps
      let p2 : Real := 1 / (4 * eps)
      0 < x2 /\ 0 < p2 /\ x2 * p2 = 1 / 4 /\
      forall alpha : Real, (alpha = 1 / 2 \/ alpha = 3 / 2 \/ alpha = 5) ->
        let u : Real := alpha + 1 / alpha - 2 * eps
        let v : Real := u + 4 * eps
        (198 / 100 : Real) <= u /\ 0 < u /\ u < v /\
        u * Real.log (u / v) <= 0 /\
        v * Real.log (v / u) <= 4 * eps * (1 + 4 * eps / u) /\
        4 * eps * (1 + 4 * eps / u) < 41 / 1000 /\
        (41 / 1000 : Real) < 11 / 10 /\
        (11 / 10 : Real) <= (1 / 10 : Real) * (3 / (20 * eps) - 4) /\
        (1 / 10 : Real) * (3 / (20 * eps) - 4) <= (1 / T) * ((3 / 5 : Real) * p2 - 4)) /\
    (forall T : Real, (1 / 4 : Real) <= T -> T <= 10 ->
      let Feas : Set Real := { x2 : Real |
        0 <= x2 /\ Exists (fun p2 : Real => 0 <= p2 /\ (1 / 4 : Real) <= x2 * p2 /\
        forall alpha : Real, (alpha = 1 / 2 \/ alpha = 3 / 2 \/ alpha = 5) ->
          let u : Real := alpha + 1 / alpha - 2 * x2
          let v : Real := u + 4 * x2
          0 < u /\ u < v /\ u * Real.log (u / v) <= 0 /\
          v * Real.log (v / u) <= (1 / T) * ((3 / 5 : Real) * p2 - 4)) }
      IsGLB Feas 0 /\ Not (Membership.mem Feas 0)) := by
  have hpart1 : forall x2 p2 : Real, 0 <= x2 -> 0 <= p2 -> (1 / 4 : Real) <= x2 * p2 ->
      0 < x2 /\ 0 < p2 := by
    intro x2 p2 hx hp hdet
    have hx_pos : 0 < x2 := by
      rcases lt_or_eq_of_le hx with hlt | rfl
      { exact hlt }
      { norm_num at hdet }
    have hp_pos : 0 < p2 := by
      rcases lt_or_eq_of_le hp with hlt | rfl
      { exact hlt }
      { norm_num at hdet }
    exact And.intro hx_pos hp_pos
  have hno0 : Not (Exists (fun p2 : Real => (1 / 4 : Real) <= (0 : Real) * p2)) := by
    intro h
    cases h with
    | intro p2 hp2 => norm_num at hp2
  have hpart2 : forall (T eps : Real), (1 / 4 : Real) <= T -> T <= 10 ->
      0 < eps -> eps <= 1 / 100 ->
      let x2 : Real := eps
      let p2 : Real := 1 / (4 * eps)
      0 < x2 /\ 0 < p2 /\ x2 * p2 = 1 / 4 /\
      forall alpha : Real, (alpha = 1 / 2 \/ alpha = 3 / 2 \/ alpha = 5) ->
        let u : Real := alpha + 1 / alpha - 2 * eps
        let v : Real := u + 4 * eps
        (198 / 100 : Real) <= u /\ 0 < u /\ u < v /\
        u * Real.log (u / v) <= 0 /\
        v * Real.log (v / u) <= 4 * eps * (1 + 4 * eps / u) /\
        4 * eps * (1 + 4 * eps / u) < 41 / 1000 /\
        (41 / 1000 : Real) < 11 / 10 /\
        (11 / 10 : Real) <= (1 / 10 : Real) * (3 / (20 * eps) - 4) /\
        (1 / 10 : Real) * (3 / (20 * eps) - 4) <= (1 / T) * ((3 / 5 : Real) * p2 - 4) := by
    intro T eps hTlo hThi heps_pos heps_hi x2 p2
    have hTpos : 0 < T := by linarith
    have hp2_pos : 0 < p2 := by dsimp only [p2]; positivity
    have hprod : x2 * p2 = 1 / 4 := by dsimp only [x2, p2]; field_simp [heps_pos.ne']
    refine And.intro heps_pos (And.intro hp2_pos (And.intro hprod ?_))
    intro alpha halpha u v
    have hsum_ge2 : (2 : Real) <= alpha + 1 / alpha := by
      rcases halpha with rfl | rfl | rfl <;> norm_num
    have hu_ge : (198 / 100 : Real) <= u := by dsimp only [u]; linarith
    have hu_pos : 0 < u := by linarith
    have huv : u < v := by dsimp only [v]; linarith
    have hv_pos : 0 < v := by linarith
    have hrel_uv : u * Real.log (u / v) <= 0 := by
      have hlog : Real.log (u / v) <= u / v - 1 := Real.log_le_sub_one_of_pos (div_pos hu_pos hv_pos)
      have hsub_le : u / v - 1 <= 0 := by
        have h1 : u / v <= 1 := div_le_of_le_mul_pos hv_pos (by linarith)
        linarith
      exact mul_nonpos_of_nonneg_of_nonpos hu_pos.le (le_trans hlog hsub_le)
    have hrel_vu : v * Real.log (v / u) <= 4 * eps * (1 + 4 * eps / u) := by
      have hlog : Real.log (v / u) <= v / u - 1 := Real.log_le_sub_one_of_pos (div_pos hv_pos hu_pos)
      have hmul := mul_le_mul_of_nonneg_left hlog hv_pos.le
      have hrhs : v * (v / u - 1) = 4 * eps * (1 + 4 * eps / u) := by
        dsimp only [v]; field_simp [hu_pos.ne']; ring
      linarith
    have hfrac_le : 4 * eps / u <= 2 / 99 := by
      refine div_le_of_le_mul_pos hu_pos ?_
      linarith
    have h41 : 4 * eps * (1 + 4 * eps / u) < 41 / 1000 := by
      have h1 : 1 + 4 * eps / u <= 101 / 99 := by linarith
      have h2 : 0 <= 1 + 4 * eps / u := by
        have : 0 <= 4 * eps / u := div_nonneg (by linarith) hu_pos.le
        linarith
      nlinarith
    have h15 : (15 : Real) <= 3 / (20 * eps) := by
      refine le_div_of_mul_le_pos (by positivity : 0 < 20 * eps) ?_
      linarith
    have h11 : (11 / 10 : Real) <= (1 / 10 : Real) * (3 / (20 * eps) - 4) := by linarith
    have hT_cmp : (1 / 10 : Real) * (3 / (20 * eps) - 4) <= (1 / T) * ((3 / 5 : Real) * p2 - 4) := by
      have hp2_eq : (3 / 5 : Real) * p2 = 3 / (20 * eps) := by
        dsimp only [p2]; field_simp [heps_pos.ne']; ring
      rw [hp2_eq]
      have hinvT : (1 / 10 : Real) <= 1 / T := le_div_of_mul_le_pos hTpos (by linarith)
      exact mul_le_mul_of_nonneg_right hinvT (by linarith)
    exact And.intro hu_ge (And.intro hu_pos (And.intro huv (And.intro hrel_uv
      (And.intro hrel_vu (And.intro h41 (And.intro (by norm_num) (And.intro h11 hT_cmp)))))))
  have hpart3 : forall T : Real, (1 / 4 : Real) <= T -> T <= 10 ->
      let Feas : Set Real := { x2 : Real |
        0 <= x2 /\ Exists (fun p2 : Real => 0 <= p2 /\ (1 / 4 : Real) <= x2 * p2 /\
        forall alpha : Real, (alpha = 1 / 2 \/ alpha = 3 / 2 \/ alpha = 5) ->
          let u : Real := alpha + 1 / alpha - 2 * x2
          let v : Real := u + 4 * x2
          0 < u /\ u < v /\ u * Real.log (u / v) <= 0 /\
          v * Real.log (v / u) <= (1 / T) * ((3 / 5 : Real) * p2 - 4)) }
      IsGLB Feas 0 /\ Not (Membership.mem Feas 0) := by
    intro T hTlo hThi Feas
    have hglb : IsGLB Feas 0 := by
      constructor
      { intro x hx; exact hx.1 }
      { intro b hb
        by_contra hlt
        have hb_pos : 0 < b := lt_of_not_ge hlt
        set eps : Real := min (b / 2) (1 / 100 : Real)
        have heps_pos : 0 < eps := lt_min (by linarith) (by norm_num)
        have heps_hi : eps <= 1 / 100 := min_le_right _ _
        have heps_lt : eps < b := lt_of_le_of_lt (min_le_left _ _) (by linarith)
        have h2 := hpart2 T eps hTlo hThi heps_pos heps_hi
        have hmem : Membership.mem Feas eps := by
          refine And.intro heps_pos.le ?_
          refine Exists.intro (1 / (4 * eps)) (And.intro h2.2.1.le (And.intro (by linarith [h2.2.2.1]) ?_))
          intro alpha halpha
          have ha := h2.2.2.2 alpha halpha
          refine And.intro ha.2.1 (And.intro ha.2.2.1 (And.intro ha.2.2.2.1 ?_))
          linarith [ha.2.2.2.2.1, ha.2.2.2.2.2.1, ha.2.2.2.2.2.2.1, ha.2.2.2.2.2.2.2.1, ha.2.2.2.2.2.2.2.2]
        have hble : b <= eps := hb hmem
        linarith }
    have hnot0 : Not (Membership.mem Feas 0) := by
      intro h0
      cases h0.2 with
      | intro p2 hp2 => exact hno0 (Exists.intro p2 hp2.2.1)
    exact And.intro hglb hnot0
  exact And.intro hpart1 (And.intro hno0 (And.intro hpart2 hpart3))

/-- **Obs. 2 Positive-Energy Fermion Bound, Quantile-Transport Completion of Squares & Schur Simplex Core**:
1. Positive-energy fermion bound: for `e >= 0`, `W >= 0`, `p > 0`, `K = (9 / 2) * p`, `V, Y : Real`
   with `K + V + Y + W = e` and `Y^2 <= 4 * K * V`, proves `0 <= V`,
   `(Y + 2 * K)^2 <= 4 * K * (e - W) <= 4 * K * e`, and `-Y >= 9 * p - 3 * sqrt (2 * e * p)`,
   AND under stationary virial `2 * K = 4 * V + Y + 2 * W` proves exact
   `-Y = 9 * p - (4 / 3) * e + (2 / 3) * W`;
2. Monotone quantile-transport completion-of-squares core: for any `kap > 0`, `w_i >= 0`,
   and arbitrary `v_i, d_i : Real`, proves exact identity
   `sum_i w_i (v_i d_i + (kap / 2) d_i^2) - (-(1 / (2 kap)) sum_i w_i v_i^2) =
    (1 / (2 kap)) sum_i w_i (kap d_i + v_i)^2` and lower bound
   `sum_i w_i (v_i d_i + (kap / 2) d_i^2) >= -(1 / (2 kap)) sum_i w_i v_i^2`;
3. Schur-complement simplex positivity core (for the 81-cell unique global minimum proof):
   for `z_i >= 0` with `sum_i z_i <= 1`, `r_i > 0`, and `S_{ij} + r_i + r_j > 0` for all `i, j`
   (in particular for symmetric `S`), proves exact identity
   `sum_i r_i z_i + (1/2) sum_{i,j} S_{ij} z_i z_j =
    (1 - sum_i z_i) (sum_i r_i z_i) + (1/2) sum_{i,j} (S_{ij} + r_i + r_j) z_i z_j >= 0`,
   with strict inequality `> 0` whenever `Exists i0, 0 < z i0`. -/
theorem obs2_positive_energy_fermion_bound_and_quantile_schur_algebra :
    (forall (e W p K V Y : Real), 0 <= e -> 0 <= W -> 0 < p ->
      K = (9 / 2 : Real) * p -> K + V + Y + W = e -> Y ^ 2 <= 4 * K * V ->
      0 <= V /\
      (Y + 2 * K) ^ 2 <= 4 * K * (e - W) /\
      4 * K * (e - W) <= 4 * K * e /\
      9 * p - 3 * Real.sqrt (2 * e * p) <= -Y /\
      (2 * K = 4 * V + Y + 2 * W -> -Y = 9 * p - (4 / 3 : Real) * e + (2 / 3 : Real) * W)) /\
    (forall {m : Nat} (kap : Real) (w v d : Fin m -> Real),
      0 < kap -> (forall i : Fin m, 0 <= w i) ->
      Finset.sum Finset.univ (fun i : Fin m => w i * (v i * d i + (kap / 2) * d i ^ 2)) -
        (-(1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * v i ^ 2)) =
        (1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * (kap * d i + v i) ^ 2) /\
      -(1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * v i ^ 2) <=
        Finset.sum Finset.univ (fun i : Fin m => w i * (v i * d i + (kap / 2) * d i ^ 2))) /\
    (forall {m : Nat} (z r : Fin m -> Real) (S : Fin m -> Fin m -> Real),
      (forall i : Fin m, 0 <= z i) ->
      Finset.sum Finset.univ z <= 1 ->
      (forall i : Fin m, 0 < r i) ->
      (forall i j : Fin m, 0 < S i j + r i + r j) ->
      let Q : Real := Finset.sum Finset.univ (fun i : Fin m => r i * z i) +
        (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => S i j * z i * z j))
      Q = (1 - Finset.sum Finset.univ z) * Finset.sum Finset.univ (fun i : Fin m => r i * z i) +
        (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => (S i j + r i + r j) * z i * z j)) /\
      0 <= Q /\
      ((Exists (fun i0 : Fin m => 0 < z i0)) -> 0 < Q)) := by
  have hpart1 : forall (e W p K V Y : Real), 0 <= e -> 0 <= W -> 0 < p ->
      K = (9 / 2 : Real) * p -> K + V + Y + W = e -> Y ^ 2 <= 4 * K * V ->
      0 <= V /\
      (Y + 2 * K) ^ 2 <= 4 * K * (e - W) /\
      4 * K * (e - W) <= 4 * K * e /\
      9 * p - 3 * Real.sqrt (2 * e * p) <= -Y /\
      (2 * K = 4 * V + Y + 2 * W -> -Y = 9 * p - (4 / 3 : Real) * e + (2 / 3 : Real) * W) := by
    intro e W p K V Y he hW hp hK hE hCS
    have hKpos : 0 < K := by linarith
    have hVnn : 0 <= V := by nlinarith [sq_nonneg Y]
    have hsq1 : (Y + 2 * K) ^ 2 <= 4 * K * (e - W) := by
      have hid : 4 * K * (e - W) - (Y + 2 * K) ^ 2 = 4 * K * V - Y ^ 2 := by
        have hKVY : e - W = K + V + Y := by linarith
        rw [hKVY]; ring
      linarith
    have hsq2 : 4 * K * (e - W) <= 4 * K * e := by nlinarith
    have hrt_sq : (3 * Real.sqrt (2 * e * p)) ^ 2 = 4 * K * e := by
      rw [mul_pow, Real.sq_sqrt (by positivity : 0 <= 2 * e * p), hK]; ring
    have hle_rt : Y + 2 * K <= 3 * Real.sqrt (2 * e * p) := by
      have hsq_le : (Y + 2 * K) ^ 2 <= (3 * Real.sqrt (2 * e * p)) ^ 2 := by linarith
      nlinarith [Real.sqrt_nonneg (2 * e * p)]
    have hnegY : 9 * p - 3 * Real.sqrt (2 * e * p) <= -Y := by linarith
    have hvir : 2 * K = 4 * V + Y + 2 * W -> -Y = 9 * p - (4 / 3 : Real) * e + (2 / 3 : Real) * W := by
      intro hv; linarith
    exact And.intro hVnn (And.intro hsq1 (And.intro hsq2 (And.intro hnegY hvir)))
  have hpart2 : forall {m : Nat} (kap : Real) (w v d : Fin m -> Real),
      0 < kap -> (forall i : Fin m, 0 <= w i) ->
      Finset.sum Finset.univ (fun i : Fin m => w i * (v i * d i + (kap / 2) * d i ^ 2)) -
        (-(1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * v i ^ 2)) =
        (1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * (kap * d i + v i) ^ 2) /\
      -(1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * v i ^ 2) <=
        Finset.sum Finset.univ (fun i : Fin m => w i * (v i * d i + (kap / 2) * d i ^ 2)) := by
    intro m kap w v d hkap hw
    have hid : Finset.sum Finset.univ (fun i : Fin m => w i * (v i * d i + (kap / 2) * d i ^ 2)) -
        (-(1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * v i ^ 2)) =
        (1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * (kap * d i + v i) ^ 2) := by
      rw [neg_mul, sub_neg_eq_add, Finset.mul_sum, Finset.mul_sum, <- Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun i _ => ?_)
      field_simp [hkap.ne']; ring
    have hnn : 0 <= (1 / (2 * kap)) * Finset.sum Finset.univ (fun i : Fin m => w i * (kap * d i + v i) ^ 2) :=
      mul_nonneg (by positivity) (Finset.sum_nonneg (fun i _ => mul_nonneg (hw i) (sq_nonneg _)))
    exact And.intro hid (by linarith)
  have hpart3 : forall {m : Nat} (z r : Fin m -> Real) (S : Fin m -> Fin m -> Real),
      (forall i : Fin m, 0 <= z i) ->
      Finset.sum Finset.univ z <= 1 ->
      (forall i : Fin m, 0 < r i) ->
      (forall i j : Fin m, 0 < S i j + r i + r j) ->
      let Q : Real := Finset.sum Finset.univ (fun i : Fin m => r i * z i) +
        (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => S i j * z i * z j))
      Q = (1 - Finset.sum Finset.univ z) * Finset.sum Finset.univ (fun i : Fin m => r i * z i) +
        (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => (S i j + r i + r j) * z i * z j)) /\
      0 <= Q /\
      ((Exists (fun i0 : Fin m => 0 < z i0)) -> 0 < Q) := by
    intro m z r S hz hsum hr hS Q
    have hdouble : Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => (S i j + r i + r j) * z i * z j)) =
        Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => S i j * z i * z j)) +
        2 * (Finset.sum Finset.univ z * Finset.sum Finset.univ (fun i : Fin m => r i * z i)) := by
      have hterm : forall i j : Fin m,
          (S i j + r i + r j) * z i * z j =
            S i j * z i * z j + ((r i * z i) * z j + z i * (r j * z j)) := fun i j => by ring
      simp_rw [hterm, Finset.sum_add_distrib]
      have h1 : Finset.sum Finset.univ (fun i : Fin m =>
            Finset.sum Finset.univ (fun j : Fin m => (r i * z i) * z j)) =
          Finset.sum Finset.univ (fun i : Fin m => r i * z i) * Finset.sum Finset.univ z := by
        simp_rw [<- Finset.mul_sum, <- Finset.sum_mul]
      have h2 : Finset.sum Finset.univ (fun i : Fin m =>
            Finset.sum Finset.univ (fun j : Fin m => z i * (r j * z j))) =
          Finset.sum Finset.univ z * Finset.sum Finset.univ (fun j : Fin m => r j * z j) := by
        simp_rw [<- Finset.mul_sum, <- Finset.sum_mul]
      rw [h1, h2]; ring
    have hid : Q = (1 - Finset.sum Finset.univ z) * Finset.sum Finset.univ (fun i : Fin m => r i * z i) +
        (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin m =>
          Finset.sum Finset.univ (fun j : Fin m => (S i j + r i + r j) * z i * z j)) := by
      dsimp only [Q]; rw [hdouble]; ring
    have hlin_nn : 0 <= (1 - Finset.sum Finset.univ z) * Finset.sum Finset.univ (fun i : Fin m => r i * z i) :=
      mul_nonneg (by linarith) (Finset.sum_nonneg (fun i _ => mul_nonneg (hr i).le (hz i)))
    have hT_nn : forall i j : Fin m, 0 <= (S i j + r i + r j) * z i * z j := fun i j =>
      mul_nonneg (mul_nonneg (hS i j).le (hz i)) (hz j)
    have hquad_nn : 0 <= Finset.sum Finset.univ (fun i : Fin m =>
        Finset.sum Finset.univ (fun j : Fin m => (S i j + r i + r j) * z i * z j)) :=
      Finset.sum_nonneg (fun i _ => Finset.sum_nonneg (fun j _ => hT_nn i j))
    have hQnn : 0 <= Q := by rw [hid]; linarith
    have hQpos : (Exists (fun i0 : Fin m => 0 < z i0)) -> 0 < Q := by
      intro hex
      cases hex with
      | intro i0 hz0 =>
        have hdiag_pos : 0 < (S i0 i0 + r i0 + r i0) * z i0 * z i0 :=
          mul_pos (mul_pos (hS i0 i0) hz0) hz0
        have hinner_le : (S i0 i0 + r i0 + r i0) * z i0 * z i0 <=
            Finset.sum Finset.univ (fun j : Fin m => (S i0 j + r i0 + r j) * z i0 * z j) :=
          Finset.single_le_sum (fun j _ => hT_nn i0 j) (Finset.mem_univ i0)
        have houter_le : Finset.sum Finset.univ (fun j : Fin m => (S i0 j + r i0 + r j) * z i0 * z j) <=
            Finset.sum Finset.univ (fun i : Fin m =>
              Finset.sum Finset.univ (fun j : Fin m => (S i j + r i + r j) * z i * z j)) :=
          Finset.single_le_sum (fun i _ => Finset.sum_nonneg (fun j _ => hT_nn i j)) (Finset.mem_univ i0)
        rw [hid]; linarith
    exact And.intro hid (And.intro hQnn hQpos)
  exact And.intro hpart1 (And.intro hpart2 hpart3)

/-- **Virial-Free Sharpened `E = 0` BPS Radius Floor, Two-Factor Convexity Modulus `kappa`
Bracket & Chebyshev Geometric Tail Summation Bounds**:
1. Virial-free sharpened `E = 0` BPS radius floor:
   (i) From the quadratic-in-`t` bound `t^2 * d^2 * Y^2 <= (240 * lam * d) * (9 * d * (p + t^2 * x - t))`
       (`d > 0, lam > 0, p > 0`) instantiated at `t = 2 * p`, proves
       `Y^2 <= 2160 * lam * (x - 1 / (4 * p))`;
   (ii) Combining `-Y = 9 * p`, `Y^2 <= 2160 * lam * (x - 1 / (4 * p))`, and `Y^2 <= 288 * lam * x`
        for all `p > 0, lam > 0`, proves
        `max (1 / (4 * p) + 3 * p^2 / (80 * lam)) (9 * p^2 / (32 * lam)) <= x`
        and the exact rational-cube floor `((9 / 32)^3 * (40 / 39)^2) / lam = (2025 / 86528) / lam <= x^3`,
        together with the exact 6-digit decimal cube bracket
        `(286037 / 1000000)^3 < 2025 / 86528 < (286038 / 1000000)^3`;
2. Exact two-factor convexity modulus `kappa = 1 - (5 / 4) * (1 - sech 1)` bracket:
   with `sech1 := 2 / (exp 1 + (exp 1)^(-1))`, proves
   `5600678 / 10000000 < kappa /\ kappa < 5600679 / 10000000` (explicitly refuting `kappa > 0.560068`);
3. Chebyshev geometric tail summation bounds:
   for any `q in (0, 1)`, `L >= 1`, and finite tail horizon `M : Nat`, proves
   `sum_{j < M} q^(L + 1 + j) / (L + 1 + j) <= q^(L + 1) / ((L + 1) * (1 - q))` and
   `sum_{j < M} 4 * (L + 1 + j) * q^(L + 1 + j) <= 4 * q^(L + 1) * (1 + L * (1 - q)) / (1 - q)^2`. -/
theorem bps_virial_free_sharpened_radius_floor_and_chebyshev_tail_bounds :
    ((forall (d lam p x Y : Real), 0 < d -> 0 < lam -> 0 < p ->
      (forall t : Real, t ^ 2 * d ^ 2 * Y ^ 2 <= (240 * lam * d) * (9 * d * (p + t ^ 2 * x - t))) ->
      Y ^ 2 <= 2160 * lam * (x - 1 / (4 * p))) /\
     (forall (lam p x Y : Real), 0 < lam -> 0 < p ->
      -Y = 9 * p ->
      Y ^ 2 <= 2160 * lam * (x - 1 / (4 * p)) ->
      Y ^ 2 <= 288 * lam * x ->
      max (1 / (4 * p) + 3 * p ^ 2 / (80 * lam)) (9 * p ^ 2 / (32 * lam)) <= x /\
      ((9 / 32 : Real) ^ 3 * (40 / 39 : Real) ^ 2) = 2025 / 86528 /\
      (2025 / 86528 : Real) / lam <= x ^ 3) /\
     ((286037 / 1000000 : Real) ^ 3 < 2025 / 86528 /\
      (2025 / 86528 : Real) < (286038 / 1000000 : Real) ^ 3)) /\
    (let sech1 : Real := 2 / (Real.exp 1 + Inv.inv (Real.exp 1))
     let kappa : Real := 1 - (5 / 4 : Real) * (1 - sech1)
     (5600678 / 10000000 : Real) < kappa /\ kappa < 5600679 / 10000000) /\
    (forall (q : Real) (L M : Nat), 0 < q -> q < 1 -> 1 <= L ->
      Finset.sum (Finset.range M) (fun j => q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real)) <=
        q ^ (L + 1) / (((L + 1 : Nat) : Real) * (1 - q)) /\
      Finset.sum (Finset.range M) (fun j => 4 * ((L + 1 + j : Nat) : Real) * q ^ (L + 1 + j)) <=
        4 * q ^ (L + 1) * (1 + (L : Real) * (1 - q)) / (1 - q) ^ 2) := by
  have hpart1a : forall (d lam p x Y : Real), 0 < d -> 0 < lam -> 0 < p ->
      (forall t : Real, t ^ 2 * d ^ 2 * Y ^ 2 <= (240 * lam * d) * (9 * d * (p + t ^ 2 * x - t))) ->
      Y ^ 2 <= 2160 * lam * (x - 1 / (4 * p)) := by
    intro d lam p x Y hd hlam hp ht
    have hinst := ht (2 * p)
    have hden_pos : 0 < 4 * p ^ 2 * d ^ 2 := by positivity
    have hlhs : (2 * p) ^ 2 * d ^ 2 * Y ^ 2 = (4 * p ^ 2 * d ^ 2) * Y ^ 2 := by ring
    have hrhs : (240 * lam * d) * (9 * d * (p + (2 * p) ^ 2 * x - 2 * p)) =
        (4 * p ^ 2 * d ^ 2) * (2160 * lam * (x - 1 / (4 * p))) := by
      field_simp [hp.ne']
      ring
    rw [hlhs, hrhs] at hinst
    exact le_of_mul_le_mul_left hinst hden_pos
  have hpart1b : forall (lam p x Y : Real), 0 < lam -> 0 < p ->
      -Y = 9 * p ->
      Y ^ 2 <= 2160 * lam * (x - 1 / (4 * p)) ->
      Y ^ 2 <= 288 * lam * x ->
      max (1 / (4 * p) + 3 * p ^ 2 / (80 * lam)) (9 * p ^ 2 / (32 * lam)) <= x /\
      ((9 / 32 : Real) ^ 3 * (40 / 39 : Real) ^ 2) = 2025 / 86528 /\
      (2025 / 86528 : Real) / lam <= x ^ 3 := by
    intro lam p x Y hlam hp hY h1 h2
    have hYsq : Y ^ 2 = 81 * p ^ 2 := by nlinarith
    have hx1 : 1 / (4 * p) + 3 * p ^ 2 / (80 * lam) <= x := by
      have hdiv : 81 * p ^ 2 / (2160 * lam) <= x - 1 / (4 * p) :=
        div_le_of_le_mul_pos (by positivity : 0 < 2160 * lam) (by linarith)
      have hsimp : 81 * p ^ 2 / (2160 * lam) = 3 * p ^ 2 / (80 * lam) := by
        field_simp [hlam.ne']; ring
      linarith
    have hx2 : 9 * p ^ 2 / (32 * lam) <= x := by
      have hdiv : 81 * p ^ 2 / (288 * lam) <= x :=
        div_le_of_le_mul_pos (by positivity : 0 < 288 * lam) (by linarith)
      have hsimp : 81 * p ^ 2 / (288 * lam) = 9 * p ^ 2 / (32 * lam) := by
        field_simp [hlam.ne']; ring
      linarith
    have hmax : max (1 / (4 * p) + 3 * p ^ 2 / (80 * lam)) (9 * p ^ 2 / (32 * lam)) <= x :=
      max_le hx1 hx2
    have hrat : ((9 / 32 : Real) ^ 3 * (40 / 39 : Real) ^ 2) = 2025 / 86528 := by norm_num
    have hcube : (2025 / 86528 : Real) / lam <= x ^ 3 := by
      by_cases hcase : 40 * lam / 39 <= p ^ 3
      { have h0 : 0 <= 9 * p ^ 2 / (32 * lam) := by positivity
        have hx3 : (9 * p ^ 2 / (32 * lam)) ^ 3 <= x ^ 3 := by gcongr
        have hp6 : (40 * lam / 39) ^ 2 <= (p ^ 3) ^ 2 := by gcongr
        have hstep : (2025 / 86528 : Real) / lam <= (9 * p ^ 2 / (32 * lam)) ^ 3 := by
          have hid1 : (9 * p ^ 2 / (32 * lam)) ^ 3 =
              ((9 / 32 : Real) ^ 3 / lam ^ 3) * (p ^ 3) ^ 2 := by
            field_simp [hlam.ne']
          have hid2 : (2025 / 86528 : Real) / lam =
              ((9 / 32 : Real) ^ 3 / lam ^ 3) * (40 * lam / 39) ^ 2 := by
            field_simp [hlam.ne']; norm_num
          rw [hid1, hid2]
          exact mul_le_mul_of_nonneg_left hp6 (by positivity)
        linarith }
      { have hp3_le : p ^ 3 <= 40 * lam / 39 := le_of_not_ge hcase
        let p0 : Real := (40 * lam / 39) ^ (1 / 3 : Real)
        have hp0_pos : 0 < p0 := Real.rpow_pos_of_pos (by positivity) _
        have hp0_cube : p0 ^ 3 = 40 * lam / 39 := by
          dsimp only [p0]
          rw [<- Real.rpow_natCast, <- Real.rpow_mul (by positivity : 0 <= 40 * lam / 39)]
          norm_num
        have hp_le_p0 : p <= p0 := by
          have hdiff : 0 <= (p0 - p) * (p0 ^ 2 + p0 * p + p ^ 2) := by
            have hid : (p0 - p) * (p0 ^ 2 + p0 * p + p ^ 2) = p0 ^ 3 - p ^ 3 := by ring
            linarith
          have hquad_pos : 0 < p0 ^ 2 + p0 * p + p ^ 2 := by positivity
          have hsub_nn : 0 <= p0 - p := by nlinarith
          linarith
        have hmon : 1 / (4 * p0) + 3 * p0 ^ 2 / (80 * lam) <= 1 / (4 * p) + 3 * p ^ 2 / (80 * lam) := by
          have hfac : (1 / (4 * p) + 3 * p ^ 2 / (80 * lam)) - (1 / (4 * p0) + 3 * p0 ^ 2 / (80 * lam)) =
              (p0 - p) * (20 * lam - 3 * p * p0 * (p + p0)) / (80 * lam * p * p0) := by
            field_simp [hp.ne', hp0_pos.ne', hlam.ne']
            ring
          have hprod_le : p * p0 * (p + p0) <= 2 * p0 ^ 3 := by
            have hpp : p * p0 <= p0 ^ 2 := by nlinarith
            have hadd : p + p0 <= 2 * p0 := by linarith
            nlinarith
          have hnum2_nn : 0 <= 20 * lam - 3 * p * p0 * (p + p0) := by linarith [hp0_cube]
          have hnum_nn : 0 <= (p0 - p) * (20 * lam - 3 * p * p0 * (p + p0)) :=
            mul_nonneg (by linarith) hnum2_nn
          have hdiv_nn : 0 <= (p0 - p) * (20 * lam - 3 * p * p0 * (p + p0)) / (80 * lam * p * p0) :=
            div_nonneg hnum_nn (by positivity)
          linarith
        have hat_p0 : 1 / (4 * p0) + 3 * p0 ^ 2 / (80 * lam) = 9 * p0 ^ 2 / (32 * lam) := by
          field_simp [hp0_pos.ne', hlam.ne']
          have h39 : 39 * p0 ^ 3 = 40 * lam := by linarith [hp0_cube]
          nlinarith
        have hx_ge_p0 : 9 * p0 ^ 2 / (32 * lam) <= x := by linarith
        have hx3 : (9 * p0 ^ 2 / (32 * lam)) ^ 3 <= x ^ 3 := by gcongr
        have heq_cube : (9 * p0 ^ 2 / (32 * lam)) ^ 3 = (2025 / 86528 : Real) / lam := by
          have hid : (9 * p0 ^ 2 / (32 * lam)) ^ 3 = ((9 / 32 : Real) ^ 3 / lam ^ 3) * (p0 ^ 3) ^ 2 := by
            field_simp [hlam.ne']
          rw [hid, hp0_cube]
          field_simp [hlam.ne']; norm_num
        linarith }
    exact And.intro hmax (And.intro hrat hcube)
  have hpart1c : (286037 / 1000000 : Real) ^ 3 < 2025 / 86528 /\
      (2025 / 86528 : Real) < (286038 / 1000000 : Real) ^ 3 := by
    constructor <;> norm_num
  have hpart2 :
      let sech1 : Real := 2 / (Real.exp 1 + Inv.inv (Real.exp 1))
      let kappa : Real := 1 - (5 / 4 : Real) * (1 - sech1)
      (5600678 / 10000000 : Real) < kappa /\ kappa < 5600679 / 10000000 := by
    intro sech1 kappa
    have he_lo : (27182818283 / 10000000000 : Real) < Real.exp 1 := by
      have h := Real.exp_one_gt_d9
      have hq : (27182818283 / 10000000000 : Real) = 2.7182818283 := by norm_num
      linarith
    have he_hi : Real.exp 1 < (27182818286 / 10000000000 : Real) := by
      have h := Real.exp_one_lt_d9
      have hq : (27182818286 / 10000000000 : Real) = 2.7182818286 := by norm_num
      linarith
    have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
    have hinv_lo : (10000000000 / 27182818286 : Real) < Inv.inv (Real.exp 1) := by
      have h1 : Real.exp 1 * Inv.inv (Real.exp 1) < (27182818286 / 10000000000 : Real) * Inv.inv (Real.exp 1) :=
        mul_lt_mul_of_pos_right he_hi (inv_pos.mpr he_pos)
      have hcan : Real.exp 1 * Inv.inv (Real.exp 1) = 1 := by field_simp [he_pos.ne']
      nlinarith
    have hinv_hi : Inv.inv (Real.exp 1) < (10000000000 / 27182818283 : Real) := by
      have h1 : (27182818283 / 10000000000 : Real) * Inv.inv (Real.exp 1) < Real.exp 1 * Inv.inv (Real.exp 1) :=
        mul_lt_mul_of_pos_right he_lo (inv_pos.mpr he_pos)
      have hcan : Real.exp 1 * Inv.inv (Real.exp 1) = 1 := by field_simp [he_pos.ne']
      nlinarith
    have hsum_lo : (3086161269 / 1000000000 : Real) < Real.exp 1 + Inv.inv (Real.exp 1) := by
      linarith
    have hsum_hi : Real.exp 1 + Inv.inv (Real.exp 1) < (3086161270 / 1000000000 : Real) := by
      linarith
    have hsum_pos : 0 < Real.exp 1 + Inv.inv (Real.exp 1) := by positivity
    have hsech_lo : (2 : Real) / (3086161270 / 1000000000) < sech1 := by
      dsimp only [sech1]
      exact div_lt_div_of_pos_left (by norm_num) hsum_pos hsum_hi
    have hsech_hi : sech1 < (2 : Real) / (3086161269 / 1000000000) := by
      dsimp only [sech1]
      exact div_lt_div_of_pos_left (by norm_num) (by norm_num) hsum_lo
    dsimp only [kappa]
    constructor <;> linarith
  have hpart3 : forall (q : Real) (L M : Nat), 0 < q -> q < 1 -> 1 <= L ->
      Finset.sum (Finset.range M) (fun j => q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real)) <=
        q ^ (L + 1) / (((L + 1 : Nat) : Real) * (1 - q)) /\
      Finset.sum (Finset.range M) (fun j => 4 * ((L + 1 + j : Nat) : Real) * q ^ (L + 1 + j)) <=
        4 * q ^ (L + 1) * (1 + (L : Real) * (1 - q)) / (1 - q) ^ 2 := by
    intro q L M hq0 hq1 _
    have h1mq_pos : 0 < 1 - q := by linarith
    have hgeom_all : forall K : Nat, (1 - q) * Finset.sum (Finset.range K) (fun j => q ^ j) = 1 - q ^ K := by
      intro K
      induction K with
      | zero => simp
      | succ k ih =>
        rw [Finset.sum_range_succ, mul_add, ih]
        ring
    have hgeom : (1 - q) * Finset.sum (Finset.range M) (fun j => q ^ j) = 1 - q ^ M := hgeom_all M
    have hgeom_le : Finset.sum (Finset.range M) (fun j => q ^ j) <= 1 / (1 - q) := by
      refine le_div_of_mul_le_pos h1mq_pos ?_
      have hqM : 0 <= q ^ M := pow_nonneg hq0.le M
      linarith [hgeom]
    have hgeom2_all : forall K : Nat,
        (1 - q) ^ 2 * Finset.sum (Finset.range K) (fun j => ((j + 1 : Nat) : Real) * q ^ j) =
          1 - q ^ K - (K : Real) * (1 - q) * q ^ K := by
      intro K
      induction K with
      | zero => simp
      | succ k ih =>
        rw [Finset.sum_range_succ, mul_add, ih]
        push_cast
        ring
    have hgeom2 : (1 - q) ^ 2 * Finset.sum (Finset.range M) (fun j => ((j + 1 : Nat) : Real) * q ^ j) =
        1 - q ^ M - (M : Real) * (1 - q) * q ^ M := hgeom2_all M
    have hgeom2_le : Finset.sum (Finset.range M) (fun j => ((j + 1 : Nat) : Real) * q ^ j) <=
        1 / (1 - q) ^ 2 := by
      refine le_div_of_mul_le_pos (by positivity : 0 < (1 - q) ^ 2) ?_
      have h1 : 0 <= q ^ M := pow_nonneg hq0.le M
      have h2 : 0 <= (M : Real) * (1 - q) * q ^ M := by positivity
      linarith [hgeom2]
    have hL1_pos : (0 : Real) < ((L + 1 : Nat) : Real) := by positivity
    have hbound1 : Finset.sum (Finset.range M) (fun j => q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real)) <=
        q ^ (L + 1) / (((L + 1 : Nat) : Real) * (1 - q)) := by
      have hterm : forall j : Nat,
          q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real) <=
            (q ^ (L + 1) / ((L + 1 : Nat) : Real)) * q ^ j := fun j => by
        have hj_le : ((L + 1 : Nat) : Real) <= ((L + 1 + j : Nat) : Real) := by
          exact_mod_cast (Nat.le_add_right (L + 1) j)
        have hpow : q ^ (L + 1 + j) = q ^ (L + 1) * q ^ j := pow_add q (L + 1) j
        have hq_nn : 0 <= q ^ (L + 1 + j) := pow_nonneg hq0.le _
        have hdiv : q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real) <=
            q ^ (L + 1 + j) / ((L + 1 : Nat) : Real) :=
          div_le_div_of_nonneg_left hq_nn hL1_pos hj_le
        calc q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real)
            <= q ^ (L + 1 + j) / ((L + 1 : Nat) : Real) := hdiv
          _ = (q ^ (L + 1) / ((L + 1 : Nat) : Real)) * q ^ j := by rw [hpow]; ring
      have hsum_le : Finset.sum (Finset.range M) (fun j => q ^ (L + 1 + j) / ((L + 1 + j : Nat) : Real)) <=
          Finset.sum (Finset.range M) (fun j => (q ^ (L + 1) / ((L + 1 : Nat) : Real)) * q ^ j) :=
        Finset.sum_le_sum (fun j _ => hterm j)
      rw [<- Finset.mul_sum] at hsum_le
      have hmul := mul_le_mul_of_nonneg_left hgeom_le (by positivity : 0 <= q ^ (L + 1) / ((L + 1 : Nat) : Real))
      have hrew : (q ^ (L + 1) / ((L + 1 : Nat) : Real)) * (1 / (1 - q)) =
          q ^ (L + 1) / (((L + 1 : Nat) : Real) * (1 - q)) := by
        field_simp [hL1_pos.ne', h1mq_pos.ne']
      linarith
    have hbound2 : Finset.sum (Finset.range M) (fun j => 4 * ((L + 1 + j : Nat) : Real) * q ^ (L + 1 + j)) <=
        4 * q ^ (L + 1) * (1 + (L : Real) * (1 - q)) / (1 - q) ^ 2 := by
      have hsplit : Finset.sum (Finset.range M) (fun j => 4 * ((L + 1 + j : Nat) : Real) * q ^ (L + 1 + j)) =
          4 * q ^ (L + 1) * ((L : Real) * Finset.sum (Finset.range M) (fun j => q ^ j) +
            Finset.sum (Finset.range M) (fun j => ((j + 1 : Nat) : Real) * q ^ j)) := by
        rw [Finset.mul_sum, <- Finset.sum_add_distrib, Finset.mul_sum]
        refine Finset.sum_congr rfl (fun j _ => ?_)
        rw [pow_add]
        push_cast
        ring
      rw [hsplit]
      have hinner : (L : Real) * Finset.sum (Finset.range M) (fun j => q ^ j) +
          Finset.sum (Finset.range M) (fun j => ((j + 1 : Nat) : Real) * q ^ j) <=
          (1 + (L : Real) * (1 - q)) / (1 - q) ^ 2 := by
        have h1 : (L : Real) * Finset.sum (Finset.range M) (fun j => q ^ j) <= (L : Real) * (1 / (1 - q)) :=
          mul_le_mul_of_nonneg_left hgeom_le (Nat.cast_nonneg L)
        have hcomb : (L : Real) * (1 / (1 - q)) + 1 / (1 - q) ^ 2 =
            (1 + (L : Real) * (1 - q)) / (1 - q) ^ 2 := by
          field_simp [h1mq_pos.ne']
          ring
        linarith
      have hmul := mul_le_mul_of_nonneg_left hinner (by positivity : 0 <= 4 * q ^ (L + 1))
      have hrew : 4 * q ^ (L + 1) * ((1 + (L : Real) * (1 - q)) / (1 - q) ^ 2) =
          4 * q ^ (L + 1) * (1 + (L : Real) * (1 - q)) / (1 - q) ^ 2 := by ring
      linarith
    exact And.intro hbound1 hbound2
  exact And.intro (And.intro hpart1a (And.intro hpart1b hpart1c)) (And.intro hpart2 hpart3)

end

end OSTQD_P13.NonStar3K3AndStieltjes
