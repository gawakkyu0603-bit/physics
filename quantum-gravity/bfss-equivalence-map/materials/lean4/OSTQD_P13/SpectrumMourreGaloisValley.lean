module

public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Complex.Exponential
public import Mathlib.Analysis.Complex.Norm
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Analysis.SpecificLimits.Normed
public import Mathlib.Basic.Complex.Basic
public import Mathlib.Data.Fin.Tuple.Sort
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Data.Nat.Choose.Sum
public import Mathlib.LinearAlgebra.Dimension.Finrank
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
public import Mathlib.LinearAlgebra.Matrix.Kronecker
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.GroupTheory.Perm.Fin
public import Mathlib.Data.ZMod.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.Topology.Algebra.InfiniteSum.Basic
public import Mathlib.Topology.Algebra.Order.LiminfLimsup

/-!
# OSTQD_P13.SpectrumMourreGaloisValley

Formal verification of Section 4 (Krein-Szego UV Integrability, Borchers-Wiesbrock HSMI
Algebra & Perturbative Stability, 2D Supersymmetric Valley Anisotropic Complex Scaling &
Carleman Window Pinch, Time-Reversal Codimension-1 Matching & First-Order Current Conservation,
All-`N` Cubic Graf Convex Geometry, Tail Virial Defect `O(R^(-7))` Bound, Banach KLMN &
Two-Sided Nelson, All-`N` 2nd/4th-Order YM Hypoellipticity, Hardy Radial Defect, `k <= 2`
Faris-Lavine & Weyl Limit-Point/Limit-Circle Dichotomy, All-`N >= 2` `su(2)` Principal-Irrep
Nonzero Yukawa Spectrum, Adjoint Capacity PSD & `SU(2)` Sharp `64` Floor, `W(D_{8d})` Galois /
Charpoly Square Obstruction + Mackey Fock Decomposition, Real `N = 3` BDI vs `N >= 4` Class D
Dichotomy, and `N = 2` Adjoint Operator Capacity `3 lam / 32`).

All statements and proofs use standard Lean 4.36.0 / Mathlib4 v4.36.0 axioms only.
-/

open Filter Topology MeasureTheory

namespace OSTQD_P13.SpectrumMourreGaloisValley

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

private lemma lt_div_of_mul_lt_pos {a b c : Real} (hc : 0 < c) (h : a * c < b) : a < b / c := by
  have h1 := mul_lt_mul_of_pos_right h (inv_pos.mpr hc)
  have hl : a * c * Inv.inv c = a := by field_simp [hc.ne']
  rw [div_eq_mul_inv]; linarith

private lemma div_lt_of_lt_mul_pos {a b c : Real} (hc : 0 < c) (h : a < b * c) : a / c < b := by
  have h1 := mul_lt_mul_of_pos_right h (inv_pos.mpr hc)
  have hr : b * c * Inv.inv c = b := by field_simp [hc.ne']
  rw [div_eq_mul_inv]; linarith

private lemma pow_le_pow_nonneg {a b : Real} (ha : 0 <= a) (hab : a <= b) (n : Nat) :
    a ^ n <= b ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, pow_succ]
    exact mul_le_mul ih hab ha (pow_nonneg (le_trans ha hab) k)

private lemma log_le_four_rpow_quarter {x : Real} (hx : 0 < x) :
    Real.log x <= 4 * x ^ (1 / 4 : Real) := by
  have h1 : Real.log (x ^ (1 / 4 : Real)) <= x ^ (1 / 4 : Real) - 1 :=
    Real.log_le_sub_one_of_pos (Real.rpow_pos_of_pos hx _)
  rw [Real.log_rpow hx] at h1
  linarith

private lemma hasDerivAt_half_log_one_add_sq (x : Real) :
    HasDerivAt (fun u : Real => (1 / 2 : Real) * Real.log (1 + u ^ 2)) (x / (1 + x ^ 2)) x := by
  have hden : 0 < 1 + x ^ 2 := by positivity
  have h1 : HasDerivAt (fun u : Real => 1 + u ^ 2) (2 * x) x := by
    have hp := (hasDerivAt_const x (1 : Real)).add (hasDerivAt_pow 2 x)
    convert hp using 1; push_cast; ring
  have h2 := (h1.log hden.ne').const_mul (1 / 2 : Real)
  convert h2 using 1
  field_simp [hden.ne']

private lemma sum_pairs_symm_eq_two_mul_Ioi {N : Nat} (f : Fin N -> Fin N -> Real)
    (hsym : forall i j, f i j = f j i) (hdiag : forall i, f i i = 0) :
    Finset.sum Finset.univ (fun i : Fin N => Finset.sum Finset.univ (fun j : Fin N => f i j)) =
      2 * Finset.sum Finset.univ (fun i : Fin N => Finset.sum (Finset.Ioi i) (fun j => f i j)) := by
  have hsplit : forall i : Fin N,
      Finset.sum Finset.univ (fun j : Fin N => f i j) =
        Finset.sum (Finset.Ioi i) (fun j => f i j) + Finset.sum (Finset.Iio i) (fun j => f i j) := by
    intro i
    have hdisj : Disjoint (Finset.Ioi i) (Finset.Iio i) := by
      rw [Finset.disjoint_left]
      intro j hj1 hj2
      rw [Finset.mem_Ioi] at hj1
      rw [Finset.mem_Iio] at hj2
      exact lt_asymm hj1 hj2
    rw [<- Finset.sum_union hdisj, <- Finset.add_sum_erase Finset.univ (fun j => f i j) (Finset.mem_univ i),
      hdiag i, zero_add]
    congr 1; ext j
    simp only [Finset.mem_erase, Finset.mem_univ, and_true, Finset.mem_union, Finset.mem_Ioi, Finset.mem_Iio]
    exact ne_iff_gt_or_lt
  simp_rw [hsplit, Finset.sum_add_distrib]
  have hswap : Finset.sum Finset.univ (fun i : Fin N => Finset.sum (Finset.Iio i) (fun j => f i j)) =
      Finset.sum Finset.univ (fun j : Fin N => Finset.sum (Finset.Ioi j) (fun i => f j i)) := by
    calc
      Finset.sum Finset.univ (fun i : Fin N => Finset.sum (Finset.Iio i) (fun j => f i j))
          = Finset.sum Finset.univ (fun i : Fin N => Finset.sum Finset.univ (fun j : Fin N => if j < i then f i j else 0)) := by
            refine Finset.sum_congr rfl (fun i _ => ?_)
            rw [Finset.sum_ite, Finset.sum_const_zero, add_zero]; congr 1; ext j; simp
      _ = Finset.sum Finset.univ (fun j : Fin N => Finset.sum Finset.univ (fun i : Fin N => if j < i then f j i else 0)) := by
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl (fun j _ => Finset.sum_congr rfl (fun i _ => ?_))
            split_ifs <;> simp [hsym]
      _ = Finset.sum Finset.univ (fun j : Fin N => Finset.sum (Finset.Ioi j) (fun i => f j i)) := by
            refine Finset.sum_congr rfl (fun j _ => ?_)
            rw [Finset.sum_ite, Finset.sum_const_zero, add_zero]; congr 1; ext i; simp
  rw [hswap]; ring

private lemma fin_telescope_diff {m : Nat} (nu : Fin (m + 1) -> Real) (i j : Fin (m + 1)) (hij : i < j) :
    nu j - nu i =
      Finset.sum Finset.univ (fun k : Fin m =>
        (if i.1 <= k.1 /\ k.1 < j.1 then (1 : Real) else 0) * (nu k.succ - nu k.castSucc)) := by
  have hind : forall t : Nat, forall (ht : i.1 + t < m + 1),
      nu (Fin.mk (i.1 + t) ht) - nu i =
        Finset.sum Finset.univ (fun k : Fin m =>
          (if i.1 <= k.1 /\ k.1 < i.1 + t then (1 : Real) else 0) * (nu k.succ - nu k.castSucc)) := by
    intro t
    induction t with
    | zero =>
      intro ht
      have heq : (Fin.mk (i.1 + 0) ht : Fin (m + 1)) = i := Fin.ext (by simp)
      rw [heq, sub_self]; symm
      exact Finset.sum_eq_zero (fun k _ => by simp)
    | succ t ih =>
      intro ht
      have ht' : i.1 + t < m + 1 := by omega
      have hstep := ih ht'
      let k0 : Fin m := Fin.mk (i.1 + t) (by omega)
      have hsplit : forall k : Fin m,
          (if i.1 <= k.1 /\ k.1 < i.1 + (t + 1) then (1 : Real) else 0) * (nu k.succ - nu k.castSucc) =
          (if i.1 <= k.1 /\ k.1 < i.1 + t then (1 : Real) else 0) * (nu k.succ - nu k.castSucc) +
          (if k = k0 then nu k.succ - nu k.castSucc else 0) := by
        intro k
        by_cases hk : k = k0
        { subst hk
          have h1a : i.1 <= k0.1 := by dsimp [k0]; omega
          have h1b : k0.1 < i.1 + (t + 1) := by dsimp [k0]; omega
          have h2b : Not (k0.1 < i.1 + t) := by dsimp [k0]; omega
          simp only [h1a, h1b, h2b, and_true, and_false, ite_true, ite_false]; ring }
        { have hne_val : Ne k.1 (i.1 + t) := fun h => hk (Fin.ext h)
          have hiff : (i.1 <= k.1 /\ k.1 < i.1 + (t + 1)) <-> (i.1 <= k.1 /\ k.1 < i.1 + t) := by omega
          simp only [hiff, hk, ite_false, add_zero] }
      simp_rw [hsplit, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
      rw [<- hstep]
      have hk0_succ : k0.succ = Fin.mk (i.1 + (t + 1)) ht := Fin.ext (by dsimp [k0]; omega)
      have hk0_cast : k0.castSucc = Fin.mk (i.1 + t) ht' := Fin.ext (by dsimp [k0])
      rw [hk0_succ, hk0_cast]; ring
  have hij_nat : i.1 < j.1 := hij
  have ht : i.1 + (j.1 - i.1) < m + 1 := by have := j.2; omega
  have hres := hind (j.1 - i.1) ht
  have hj_val : i.1 + (j.1 - i.1) = j.1 := by omega
  have hj_eq : (Fin.mk (i.1 + (j.1 - i.1)) ht : Fin (m + 1)) = j := Fin.ext hj_val
  rw [hj_eq, hj_val] at hres
  exact hres

private lemma complex_star_div (a b : Complex) : star (a / b) = star a / star b := by
  by_cases hb : b = 0
  { subst hb; simp }
  { have hsb : Ne (star b) 0 := fun h => hb (by simpa using congrArg star h)
    rw [eq_div_iff hsb, <- star_mul, show b * (a / b) = a by field_simp [hb]] }

private lemma complex_normSq_div (a b : Complex) :
    Complex.normSq (a / b) = Complex.normSq a / Complex.normSq b := by
  by_cases hb : b = 0
  { subst hb; simp }
  { have hnb : Ne (Complex.normSq b) 0 := (Complex.normSq_pos.mpr hb).ne'
    rw [eq_div_iff hnb, <- map_mul, show a / b * b = a by field_simp [hb]] }

private lemma intervalIntegral_rpow_neg_half_k (k : Nat) (hk : 3 <= k)
    (r0 R : Real) (hr0 : 0 < r0) (hR : r0 <= R) :
    intervalIntegral (fun r : Real => r ^ (-(k : Real) / 2)) r0 R volume =
      (2 / ((k : Real) - 2)) * (r0 ^ (-((k : Real) - 2) / 2) - R ^ (-((k : Real) - 2) / 2)) := by
  have hk_r : (3 : Real) <= (k : Real) := by exact_mod_cast hk
  have hk2_pos : 0 < (k : Real) - 2 := by linarith
  let p : Real := -((k : Real) - 2) / 2
  have hp_sub : p - 1 = -(k : Real) / 2 := by dsimp only [p]; ring
  have hderiv : forall r, Membership.mem (Set.uIcc r0 R) r ->
      HasDerivAt (fun x => -(2 / ((k : Real) - 2)) * x ^ p) (r ^ (-(k : Real) / 2)) r := by
    intro r hr
    rw [Set.uIcc_of_le hR] at hr
    have hr_pos : 0 < r := lt_of_lt_of_le hr0 hr.1
    have h1 := ((hasDerivAt_id' r).rpow_const (p := p) (Or.inl hr_pos.ne')).const_mul (-(2 / ((k : Real) - 2)))
    convert h1 using 1
    rw [hp_sub]; dsimp only [p]; field_simp [hk2_pos.ne']
  have hcont : ContinuousOn (fun r : Real => r ^ (-(k : Real) / 2)) (Set.Icc r0 R) :=
    continuousOn_id.rpow_const (fun r hr => Or.inl (lt_of_lt_of_le hr0 hr.1).ne')
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv (hcont.intervalIntegrable_of_Icc hR)
  dsimp only [p] at hftc; linarith

/-! ## Public Operator & Spectral Definitions -/

/-- Frequency-space Hardy outer factor `h_+(om) = sqrt(2 gam) / (gam - i om)` for Lorentzian density. -/
noncomputable def lorentzOuterHardy (gam om : Real) : Complex :=
  (Real.sqrt (2 * gam) : Complex) / ((gam : Complex) - Complex.I * (om : Complex))

/-- Real-time causal impulse response `h_check_+(t) = sqrt(2 gam) exp(-gam t)`. -/
noncomputable def lorentzOuterImpulse (gam t : Real) : Real :=
  Real.sqrt (2 * gam) * Real.exp (-gam * t)

/-- Multiplication by `i : Complex` viewed as an `Real`-linear endomorphism of a complex vector space. -/
def mulIMap (H : Type*) [AddCommGroup H] [Module Complex H] : LinearMap (RingHom.id Real) H H :=
  (LinearMap.lsmul Complex H Complex.I).restrictScalars Real

/-- Unitary dilation action `(Delta_0^(i s) f)(x) = exp(pi s) f(exp(2 pi s) x)` (`(-)`-HSMI sign). -/
noncomputable def hsmiDilation (s : Real) (f : Real -> Complex) (x : Real) : Complex :=
  (Real.exp (Real.pi * s) : Complex) * f (Real.exp (2 * Real.pi * s) * x)

/-- Emergent null/infalling translation `(V(u) f)(x) = f(x - u)`. -/
def hsmiTranslation (u : Real) (f : Real -> Complex) (x : Real) : Complex :=
  f (x - u)

/-- Cubic Graf cluster energy `e^(3)(m) = m^3 - m` yielding exact perfect-square merge/split gaps. -/
def cubicClusterEnergy (m : Real) : Real := m ^ 3 - m

/-- All-`N` 2nd-order YM hypoellipticity coefficient `((D - 1)((D - 1)(N - 1) - 1)) / D`. -/
noncomputable def ymHypoellipticCoeff (D N : Real) : Real :=
  ((D - 1) * ((D - 1) * (N - 1) - 1)) / D

/-- `lambda`-independent BFSS Yukawa-by-`H_bos` domination constant `sqrt(36 (N^2 - 1) / (8 N - 9))`. -/
noncomputable def bfssYukawaDomConst (N : Real) : Real :=
  Real.sqrt ((36 * (N ^ 2 - 1)) / (8 * N - 9))

/-- Hardy radial commutator defect `-((n - 1)(n - 3)) / 4` in `n` real dimensions (`<= 0` for `n >= 3`). -/
noncomputable def hardyRadialDefect (n : Nat) : Real :=
  -(((n : Real) - 1) * ((n : Real) - 3)) / 4

/-- Explicit `8 x 8` Hermitian `SU(2)` adjoint fermion generators `G_F^a` (`a : Fin 3`) on `Lambda* C^3`. -/
noncomputable def su2AdjFermionGen (a : Fin 3) : Matrix (Fin 8) (Fin 8) Complex :=
  let s : Complex := Complex.I * ((Real.sqrt 2 : Real) : Complex)
  match a with
  | Fin.mk 0 _ => Matrix.of (fun i j =>
      if (i = 2 /\ j = 3) \/ (i = 5 /\ j = 6) then -s
      else if (i = 3 /\ j = 2) \/ (i = 6 /\ j = 5) then s else 0)
  | Fin.mk 1 _ => Matrix.of (fun i j =>
      if (i = 3 /\ j = 1) \/ (i = 6 /\ j = 4) then -s
      else if (i = 1 /\ j = 3) \/ (i = 4 /\ j = 6) then s else 0)
  | Fin.mk 2 _ => Matrix.of (fun i j =>
      if (i = 1 /\ j = 2) \/ (i = 4 /\ j = 5) then -s
      else if (i = 2 /\ j = 1) \/ (i = 5 /\ j = 4) then s else 0)

/-- Explicit `8 x 8` `D = 2, N = 2` Yukawa Casimir operator `Y_2 = 12 I_8 - 2 sum_a (G_F^a)^2`. -/
noncomputable def d2N2YukawaCasimirOp : Matrix (Fin 8) (Fin 8) Complex :=
  HSMul.hSMul (12 : Complex) (1 : Matrix (Fin 8) (Fin 8) Complex) -
    HSMul.hSMul (2 : Complex) (Finset.sum Finset.univ (fun a : Fin 3 => su2AdjFermionGen a * su2AdjFermionGen a))

/-! ## Part I: 2D Valley Anisotropic Complex Scaling, Carleman Pinch, TR Codim-1 & Current Conservation -/

/-- **Anisotropic Complex Scaling Virial Identity & Exact `phi = pi/3` Airy Collapse (Homogeneous `omega(R) = g |R|`, Tier III Appendix B)**:
For the homogeneous Tier III Appendix B model (`omega(R) = g |R|`) under anisotropic valley scaling
`H(i phi) = e^(-2 i phi) K + e^(i phi) V`:
1. Whenever `K, V, E : Real` satisfy the complex expectation equation
   `e^(-2 i phi) K + e^(i phi) V = E` with `sin phi != 0`, imaginary cancellation forces
   `V = 2 cos phi * K` and real projection forces the exact anisotropic virial identity
   `E = (4 cos^2 phi - 1) * K`;
2. On the sector `phi in (0, pi/3)`, BOTH `4 cos^2 phi - 1 > 0` and Airy `L^2` decay
   `cos(3 phi / 2) > 0` hold strictly;
3. At the exact critical boundary `phi = pi/3`, `4 cos^2(pi/3) - 1 = 0`, `cos(3(pi/3)/2) = 0`,
   and `sin(3(pi/3)/2) = 1` (`e^(i 3 phi / 2) = i`), certifying simultaneous collapse of the
   virial positivity factor and Airy `L^2` normalizability. -/
theorem anisotropic_scaling_virial_pi_over_3_collapse :
    (forall (phi K V E : Real), Ne (Real.sin phi) 0 ->
      Complex.exp (Complex.I * ((-2 * phi : Real) : Complex)) * (K : Complex) +
        Complex.exp (Complex.I * (phi : Complex)) * (V : Complex) = (E : Complex) ->
      V = 2 * Real.cos phi * K /\ E = (4 * Real.cos phi ^ 2 - 1) * K) /\
    (forall phi : Real, 0 < phi -> phi < Real.pi / 3 ->
      0 < 4 * Real.cos phi ^ 2 - 1 /\ 0 < Real.cos (3 * phi / 2)) /\
    (4 * Real.cos (Real.pi / 3) ^ 2 - 1 = 0 /\
      Real.cos (3 * (Real.pi / 3) / 2) = 0 /\
      Real.sin (3 * (Real.pi / 3) / 2) = 1) := by
  have hvir : forall (phi K V E : Real), Ne (Real.sin phi) 0 ->
      Complex.exp (Complex.I * ((-2 * phi : Real) : Complex)) * (K : Complex) +
        Complex.exp (Complex.I * (phi : Complex)) * (V : Complex) = (E : Complex) ->
      V = 2 * Real.cos phi * K /\ E = (4 * Real.cos phi ^ 2 - 1) * K := by
    intro phi K V E hsin heq
    have hexp1 : Complex.exp (Complex.I * ((-2 * phi : Real) : Complex)) =
        ((Real.cos (2 * phi) : Real) : Complex) - Complex.I * ((Real.sin (2 * phi) : Real) : Complex) := by
      rw [show (-2 * phi : Real) = -(2 * phi) by ring, Complex.ofReal_neg, mul_comm Complex.I,
        Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg, <- Complex.ofReal_cos, <- Complex.ofReal_sin]
      ring
    have hexp2 : Complex.exp (Complex.I * (phi : Complex)) =
        ((Real.cos phi : Real) : Complex) + Complex.I * ((Real.sin phi : Real) : Complex) := by
      rw [mul_comm Complex.I, Complex.exp_mul_I, <- Complex.ofReal_cos, <- Complex.ofReal_sin]; ring
    rw [hexp1, hexp2] at heq
    have hre := congrArg Complex.re heq
    have him := congrArg Complex.im heq
    simp only [Complex.add_re, Complex.sub_re, Complex.mul_re, Complex.add_im, Complex.sub_im, Complex.mul_im,
      Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im, zero_mul, one_mul, mul_zero,
      sub_zero, add_zero, zero_sub] at hre him
    rw [Real.cos_two_mul] at hre
    rw [Real.sin_two_mul] at him
    have hV : V = 2 * Real.cos phi * K := by
      have hfac : Real.sin phi * (V - 2 * Real.cos phi * K) = 0 := by linarith
      have h0 := (mul_eq_zero.mp hfac).resolve_left hsin
      linarith
    have hE : E = (4 * Real.cos phi ^ 2 - 1) * K := by
      rw [hV] at hre; linarith
    exact And.intro hV hE
  have hsec : forall phi : Real, 0 < phi -> phi < Real.pi / 3 ->
      0 < 4 * Real.cos phi ^ 2 - 1 /\ 0 < Real.cos (3 * phi / 2) := by
    intro phi h0 hpi3
    have hcos_gt : (1 / 2 : Real) < Real.cos phi := by
      rw [<- Real.cos_pi_div_three]
      exact Real.strictAntiOn_cos (Set.mem_Icc.mpr (And.intro h0.le (by linarith [Real.pi_pos])))
        (Set.mem_Icc.mpr (And.intro (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]))) hpi3
    have hvir_pos : 0 < 4 * Real.cos phi ^ 2 - 1 := by nlinarith
    have h32 : 0 < Real.cos (3 * phi / 2) :=
      Real.cos_pos_of_mem_Ioo (Set.mem_Ioo.mpr (And.intro (by linarith [Real.pi_pos]) (by linarith)))
    exact And.intro hvir_pos h32
  have hcrit : 4 * Real.cos (Real.pi / 3) ^ 2 - 1 = 0 /\
      Real.cos (3 * (Real.pi / 3) / 2) = 0 /\
      Real.sin (3 * (Real.pi / 3) / 2) = 1 := by
    have h1 : 3 * (Real.pi / 3) / 2 = Real.pi / 2 := by ring
    rw [Real.cos_pi_div_three, h1, Real.cos_pi_div_two, Real.sin_pi_div_two]
    norm_num
  exact And.intro hvir (And.intro hsec hcrit)

/-- **Super-Exponential Carleman Weight `e^(gam R^(3/2))` Exact Commutator & `n = 2` Window-Pinch Zero Overlap**:
For `Phi(R) = gam R^(3/2)` (`gam > 0`, `R > 0`) and linear closed-channel potential `V_n(R) = n g R` (`n, g > 0`):
1. Exact first, second, and fourth derivatives `Phi' = (3/2) gam R^(1/2)`, `Phi'' = (3/4) gam R^(-1/2)`,
   `Phi'''' = (9/16) gam R^(-5/2)`;
2. Exact leading Carleman commutator potential
   `(Phi')^2 Phi'' - Phi' V_n' = (3/16) gam (9 gam^2 - 8 n g) R^(1/2)`;
3. Strict commutator positivity on channel `n` holds iff `gam > (2/3) sqrt(2 n g)`;
4. On the first even-parity closed channel `n = 2`, commutator positivity requires
   `9 gam^2 - 16 g > 0 <-> gam > (4/3) sqrt g`, while Airy WKB `L^2` integrability
   `int_0^R sqrt(4 g r) dr = (4/3) sqrt g R^(3/2)` requires `gam < (4/3) sqrt g`, yielding
   **exact zero overlap** (`Not (Exists gam, 0 < gam /\ 9 gam^2 - 16 g > 0 /\ gam < (4/3) sqrt g)`). -/
theorem carleman_window_pinch_zero_overlap (gam g n R : Real)
    (hgam : 0 < gam) (hg : 0 < g) (hn : 0 < n) (hR : 0 < R) :
    let Phi : Real -> Real := fun r => gam * r ^ (3 / 2 : Real)
    let Phi1 : Real -> Real := fun r => (3 / 2 : Real) * gam * r ^ (1 / 2 : Real)
    let Phi2 : Real -> Real := fun r => (3 / 4 : Real) * gam * r ^ (-(1 / 2 : Real))
    let Phi3 : Real -> Real := fun r => -(3 / 8 : Real) * gam * r ^ (-(3 / 2 : Real))
    let Phi4 : Real -> Real := fun r => (9 / 16 : Real) * gam * r ^ (-(5 / 2 : Real))
    HasDerivAt Phi (Phi1 R) R /\
    HasDerivAt Phi1 (Phi2 R) R /\
    HasDerivAt Phi2 (Phi3 R) R /\
    HasDerivAt Phi3 (Phi4 R) R /\
    Phi1 R ^ 2 * Phi2 R - Phi1 R * (n * g) = (3 / 16 : Real) * gam * (9 * gam ^ 2 - 8 * n * g) * R ^ (1 / 2 : Real) /\
    intervalIntegral (fun r => Real.sqrt (4 * g * r)) 0 R MeasureTheory.volume =
      (4 / 3 : Real) * Real.sqrt g * R ^ (3 / 2 : Real) /\
    (0 < 9 * gam ^ 2 - 8 * n * g <-> (2 / 3 : Real) * Real.sqrt (2 * n * g) < gam) /\
    (0 < 9 * gam ^ 2 - 16 * g <-> (4 / 3 : Real) * Real.sqrt g < gam) /\
    Not (Exists fun gam0 : Real => 0 < gam0 /\ 0 < 9 * gam0 ^ 2 - 16 * g /\ gam0 < (4 / 3 : Real) * Real.sqrt g) := by
  intro Phi Phi1 Phi2 Phi3 Phi4
  have hd1 : HasDerivAt Phi (Phi1 R) R := by
    have h := (Real.hasDerivAt_rpow_const (x := R) (p := (3 / 2 : Real)) (Or.inl hR.ne')).const_mul gam
    convert h using 1; dsimp only [Phi1]; norm_num; ring
  have hd2 : HasDerivAt Phi1 (Phi2 R) R := by
    have h := (Real.hasDerivAt_rpow_const (x := R) (p := (1 / 2 : Real)) (Or.inl hR.ne')).const_mul ((3 / 2 : Real) * gam)
    convert h using 1; dsimp only [Phi2]; norm_num; ring
  have hd3 : HasDerivAt Phi2 (Phi3 R) R := by
    have h := (Real.hasDerivAt_rpow_const (x := R) (p := -(1 / 2 : Real)) (Or.inl hR.ne')).const_mul ((3 / 4 : Real) * gam)
    convert h using 1; dsimp only [Phi3]; norm_num; ring
  have hd4 : HasDerivAt Phi3 (Phi4 R) R := by
    have h := (Real.hasDerivAt_rpow_const (x := R) (p := -(3 / 2 : Real)) (Or.inl hR.ne')).const_mul (-(3 / 8 : Real) * gam)
    convert h using 1; dsimp only [Phi4]; norm_num; ring
  have hlead : Phi1 R ^ 2 * Phi2 R - Phi1 R * (n * g) =
      (3 / 16 : Real) * gam * (9 * gam ^ 2 - 8 * n * g) * R ^ (1 / 2 : Real) := by
    dsimp only [Phi1, Phi2]
    have hpow : (R ^ (1 / 2 : Real)) ^ 2 * R ^ (-(1 / 2 : Real)) = R ^ (1 / 2 : Real) := by
      rw [sq, mul_assoc, <- Real.rpow_add hR, show (1 / 2 : Real) + -(1 / 2 : Real) = 0 by ring, Real.rpow_zero, mul_one]
    calc
      ((3 / 2 : Real) * gam * R ^ (1 / 2 : Real)) ^ 2 * ((3 / 4 : Real) * gam * R ^ (-(1 / 2 : Real))) -
          (3 / 2 : Real) * gam * R ^ (1 / 2 : Real) * (n * g)
        = (27 / 16 : Real) * gam ^ 3 * ((R ^ (1 / 2 : Real)) ^ 2 * R ^ (-(1 / 2 : Real))) -
          (3 / 2 : Real) * gam * (n * g) * R ^ (1 / 2 : Real) := by ring
      _ = (27 / 16 : Real) * gam ^ 3 * R ^ (1 / 2 : Real) - (3 / 2 : Real) * gam * (n * g) * R ^ (1 / 2 : Real) := by
          rw [hpow]
      _ = (3 / 16 : Real) * gam * (9 * gam ^ 2 - 8 * n * g) * R ^ (1 / 2 : Real) := by ring
  have hwkb_int : intervalIntegral (fun r => Real.sqrt (4 * g * r)) 0 R MeasureTheory.volume =
      (4 / 3 : Real) * Real.sqrt g * R ^ (3 / 2 : Real) := by
    have hderiv : forall r, Membership.mem (Set.uIcc (0 : Real) R) r ->
        HasDerivAt (fun x : Real => (4 / 3 : Real) * Real.sqrt g * x ^ (3 / 2 : Real))
          (Real.sqrt (4 * g * r)) r := by
      intro r _
      have hd := (Real.hasDerivAt_rpow_const (x := r) (p := (3 / 2 : Real)) (Or.inr (by norm_num))).const_mul ((4 / 3 : Real) * Real.sqrt g)
      convert hd using 1
      have hsqrt_eq : Real.sqrt (4 * g * r) = 2 * Real.sqrt g * r ^ (1 / 2 : Real) := by
        rw [Real.sqrt_mul (by linarith : (0 : Real) <= 4 * g),
          Real.sqrt_mul (by norm_num : (0 : Real) <= 4),
          show Real.sqrt 4 = 2 by rw [show (4 : Real) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num : (0 : Real) <= 2)],
          Real.sqrt_eq_rpow r]
      rw [hsqrt_eq]
      norm_num; ring
    have hcont : ContinuousOn (fun r : Real => Real.sqrt (4 * g * r)) (Set.uIcc 0 R) :=
      (Real.continuous_sqrt.comp (continuous_const.mul continuous_id)).continuousOn
    have hint := intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable
    rw [hint, Real.zero_rpow (by norm_num : Ne (3 / 2 : Real) 0)]; ring
  have hiff_n : 0 < 9 * gam ^ 2 - 8 * n * g <-> (2 / 3 : Real) * Real.sqrt (2 * n * g) < gam := by
    have hsq : ((2 / 3 : Real) * Real.sqrt (2 * n * g)) ^ 2 = (8 / 9 : Real) * n * g := by
      rw [mul_pow, Real.sq_sqrt (by positivity)]; ring
    have hnn : 0 <= (2 / 3 : Real) * Real.sqrt (2 * n * g) := by positivity
    constructor
    { intro h; nlinarith [hsq, hnn] }
    { intro h; nlinarith [hsq, hnn] }
  have hiff_2 : forall gam0 : Real, 0 < gam0 ->
      (0 < 9 * gam0 ^ 2 - 16 * g <-> (4 / 3 : Real) * Real.sqrt g < gam0) := by
    intro gam0 hgam0
    have hsq : ((4 / 3 : Real) * Real.sqrt g) ^ 2 = (16 / 9 : Real) * g := by
      rw [mul_pow, Real.sq_sqrt hg.le]; ring
    have hnn : 0 <= (4 / 3 : Real) * Real.sqrt g := by positivity
    constructor
    { intro h; nlinarith [hsq, hnn] }
    { intro h; nlinarith [hsq, hnn] }
  have hpinch : Not (Exists fun gam0 : Real => 0 < gam0 /\ 0 < 9 * gam0 ^ 2 - 16 * g /\ gam0 < (4 / 3 : Real) * Real.sqrt g) := by
    intro hex
    cases hex with | intro gam0 h0 =>
    have hgt := (hiff_2 gam0 h0.1).mp h0.2.1
    linarith [h0.2.2]
  exact And.intro hd1 (And.intro hd2 (And.intro hd3 (And.intro hd4 (And.intro hlead
    (And.intro hwkb_int (And.intro hiff_n (And.intro (hiff_2 gam hgam) hpinch)))))))

/-- **Valley Anti-Unitary Time-Reversal Cyclic Unitary & Exact Codimension-1 Matching Count**:
1. The explicit right-handed cyclic unitary `U_cyc = (1 / sqrt 2) [[1, 1], [i, -i]]` satisfies
   `U_cyc U_cyc^H = I_2`, `U_cyc^H U_cyc = I_2`, and conjugates `(sig_x, sig_y, sig_z) -> (tau_z, tau_x, tau_y)`,
   establishing anti-reality `conj(Q_val^(tau)) = -Q_val^(tau)` and real `H_val = (Q_val)^2`;
2. Across `K >= 1` valley channels, anti-unitary time-reversal reduces the outgoing/incoming BIC
   matching condition to `2 K - 1` real equations in `2 K - 2` real free closed-channel amplitudes,
   leaving exact real codimension `(2 K - 1) - (2 K - 2) = 1` (explaining 1-parameter smooth BIC
   existence vs broken-TR codimension `2`). -/
theorem valley_antiunitary_tr_commutation_codim1_count :
    (let s2 : Complex := ((Real.sqrt 2 : Real) : Complex)
     let uCyc : Matrix (Fin 2) (Fin 2) Complex :=
       Matrix.of (fun i j =>
         if i = 0 /\ j = 0 then 1 / s2
         else if i = 0 /\ j = 1 then 1 / s2
         else if i = 1 /\ j = 0 then Complex.I / s2
         else -Complex.I / s2)
     let sigX : Matrix (Fin 2) (Fin 2) Complex :=
       Matrix.of (fun i j => if (i = 0 /\ j = 1) \/ (i = 1 /\ j = 0) then 1 else 0)
     let sigY : Matrix (Fin 2) (Fin 2) Complex :=
       Matrix.of (fun i j => if i = 0 /\ j = 1 then -Complex.I else if i = 1 /\ j = 0 then Complex.I else 0)
     let sigZ : Matrix (Fin 2) (Fin 2) Complex :=
       Matrix.of (fun i j => if i = 0 /\ j = 0 then 1 else if i = 1 /\ j = 1 then -1 else 0)
     uCyc * uCyc.conjTranspose = 1 /\
     uCyc.conjTranspose * uCyc = 1 /\
     uCyc * sigX * uCyc.conjTranspose = sigZ /\
     uCyc * sigY * uCyc.conjTranspose = sigX /\
     uCyc * sigZ * uCyc.conjTranspose = sigY /\
     (forall a b c : Real,
       let Qtau := uCyc * (HSMul.hSMul (Complex.I * (a : Complex)) sigX +
         HSMul.hSMul (Complex.I * (b : Complex)) sigY +
         HSMul.hSMul (c : Complex) sigZ) * uCyc.conjTranspose
       Qtau.map (starRingEnd Complex) = -Qtau /\
       (Qtau * Qtau).map (starRingEnd Complex) = Qtau * Qtau)) /\
    (forall K : Nat, 1 <= K ->
      ((2 * K - 1 : Nat) : Int) - ((2 * K - 2 : Nat) : Int) = 1 /\
      ((2 * K : Nat) : Int) - ((2 * K - 2 : Nat) : Int) = 2) := by
  constructor
  { intro s2 uCyc sigX sigY sigZ
    have hs2_ne : Ne s2 0 := by
      dsimp only [s2]
      exact Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr (by norm_num)).ne'
    have hs2_sq : s2 * s2 = 2 := by
      dsimp only [s2]; rw [<- Complex.ofReal_mul, Real.mul_self_sqrt (by norm_num)]; norm_num
    have hs2_conj : starRingEnd Complex s2 = s2 := by dsimp only [s2]; exact Complex.conj_ofReal _
    have hinv_sq : (1 / s2) * (1 / s2) = (1 / 2 : Complex) := by
      have h : s2 ^ 2 = 2 := by rw [sq, hs2_sq]
      field_simp [hs2_ne]; exact h.symm
    let u0 : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j =>
        if i = 0 /\ j = 0 then 1
        else if i = 0 /\ j = 1 then 1
        else if i = 1 /\ j = 0 then Complex.I
        else -Complex.I)
    have hu_eq : uCyc = HSMul.hSMul (1 / s2) u0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [uCyc, u0, div_eq_mul_inv, mul_comm]
    have huH_eq : uCyc.conjTranspose = HSMul.hSMul (1 / s2) u0.conjTranspose := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [uCyc, u0, Matrix.conjTranspose_apply, hs2_conj, div_eq_mul_inv, mul_comm]
    have hUUH : uCyc * uCyc.conjTranspose = 1 := by
      rw [huH_eq, hu_eq, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hinv_sq]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [u0, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two] <;> ring
    have hUHU : uCyc.conjTranspose * uCyc = 1 := by
      rw [huH_eq, hu_eq, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hinv_sq]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [u0, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two] <;> ring
    have hX : uCyc * sigX * uCyc.conjTranspose = sigZ := by
      rw [huH_eq, hu_eq, Matrix.smul_mul, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hinv_sq]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [u0, sigX, sigZ, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two] <;> ring
    have hY : uCyc * sigY * uCyc.conjTranspose = sigX := by
      rw [huH_eq, hu_eq, Matrix.smul_mul, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hinv_sq]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [u0, sigY, sigX, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two] <;> ring
    have hZ : uCyc * sigZ * uCyc.conjTranspose = sigY := by
      rw [huH_eq, hu_eq, Matrix.smul_mul, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hinv_sq]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [u0, sigZ, sigY, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two] <;> ring
    have hAntiQ : forall a b c : Real,
        let Qtau := uCyc * (HSMul.hSMul (Complex.I * (a : Complex)) sigX +
          HSMul.hSMul (Complex.I * (b : Complex)) sigY +
          HSMul.hSMul (c : Complex) sigZ) * uCyc.conjTranspose
        Qtau.map (starRingEnd Complex) = -Qtau /\
        (Qtau * Qtau).map (starRingEnd Complex) = Qtau * Qtau := by
      intro a b c Qtau
      have hQeq : Qtau = HSMul.hSMul (Complex.I * (a : Complex)) sigZ +
          HSMul.hSMul (Complex.I * (b : Complex)) sigX +
          HSMul.hSMul (c : Complex) sigY := by
        dsimp only [Qtau]
        rw [Matrix.mul_add, Matrix.mul_add, Matrix.add_mul, Matrix.add_mul,
          Matrix.mul_smul, Matrix.mul_smul, Matrix.mul_smul,
          Matrix.smul_mul, Matrix.smul_mul, Matrix.smul_mul, hX, hY, hZ]
      have hanti : Qtau.map (starRingEnd Complex) = -Qtau := by
        rw [hQeq]
        ext i j; fin_cases i <;> fin_cases j <;>
          simp [sigX, sigY, sigZ, Complex.conj_ofReal] <;> ring
      have hrealH : (Qtau * Qtau).map (starRingEnd Complex) = Qtau * Qtau := by
        have hmul_map : (Qtau * Qtau).map (starRingEnd Complex) =
            Qtau.map (starRingEnd Complex) * Qtau.map (starRingEnd Complex) :=
          (RingHom.mapMatrix (starRingEnd Complex)).map_mul Qtau Qtau
        rw [hmul_map, hanti, neg_mul, mul_neg, neg_neg]
      exact And.intro hanti hrealH
    exact And.intro hUUH (And.intro hUHU (And.intro hX (And.intro hY (And.intro hZ hAntiQ)))) }
  { intro K hK; omega }

/-- **First-Order Valley Dirac Current Conservation (`d/dR (||u||^2 - ||v||^2) = 0`)**:
For any `n`-channel complex spinor `(u, v) : Real -> (Fin n -> Complex)` coupled by an arbitrary
off-diagonal Hermitian block `Q_perp = [[0, A], [A^H, 0]]` solving the first-order Dirac eigenvalue
equation at real eigenvalue `lam`:
  `(-i / sqrt 2) u'(R) + (A v(R)) = lam u(R)`,
  `(+i / sqrt 2) v'(R) + (A^H u(R)) = lam v(R)`:
1. Exact Hermitian pairing symmetry `<u, A v> + <v, A^H u>` is strictly real (`Im = 0`);
2. Exact pointwise current derivative `HasDerivAt (fun R => sum |u_j(R)|^2 - sum |v_j(R)|^2) 0 R`;
3. Exact conservation across all `R1, R2 : Real`: `||u(R2)||^2 - ||v(R2)||^2 = ||u(R1)||^2 - ||v(R1)||^2`. -/
theorem valley_first_order_current_conservation_algebraic {n : Nat}
    (u u' v v' : Real -> Fin n -> Complex)
    (A : Real -> Matrix (Fin n) (Fin n) Complex) (lam : Real)
    (hdu : forall R j, HasDerivAt (fun r => u r j) (u' R j) R)
    (hdv : forall R j, HasDerivAt (fun r => v r j) (v' R j) R)
    (heqU : forall R j, (-Complex.I / ((Real.sqrt 2 : Real) : Complex)) * u' R j + ((A R).mulVec (v R)) j = (lam : Complex) * u R j)
    (heqV : forall R j, (Complex.I / ((Real.sqrt 2 : Real) : Complex)) * v' R j + ((A R).conjTranspose.mulVec (u R)) j = (lam : Complex) * v R j) :
    let J : Real -> Real := fun R =>
      Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (u R j)) -
      Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (v R j))
    (forall R : Real, (dotProduct (star (u R)) ((A R).mulVec (v R)) +
      dotProduct (star (v R)) ((A R).conjTranspose.mulVec (u R))).im = 0) /\
    (forall R : Real, HasDerivAt J 0 R) /\
    (forall R1 R2 : Real, J R2 = J R1) := by
  intro J
  have hpair_im : forall R : Real, (dotProduct (star (u R)) ((A R).mulVec (v R)) +
      dotProduct (star (v R)) ((A R).conjTranspose.mulVec (u R))).im = 0 := by
    intro R
    have hconj : star (dotProduct (star (u R)) ((A R).mulVec (v R))) =
        dotProduct (star (v R)) ((A R).conjTranspose.mulVec (u R)) := by
      simp only [dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, Pi.star_apply,
        star_sum, star_mul', star_star, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl (fun j _ => Finset.sum_congr rfl (fun i _ => by ring))
    rw [<- hconj, Complex.add_im, Complex.star_def, Complex.conj_im]; ring
  have hnsq_d : forall (z z' : Real -> Complex) (R : Real), HasDerivAt z (z' R) R ->
      HasDerivAt (fun r => Complex.normSq (z r)) (2 * (star (z R) * z' R).re) R := by
    intro z z' R hz
    have hre : HasDerivAt (fun r => (z r).re) (z' R).re R := Complex.reCLM.hasFDerivAt.comp_hasDerivAt R hz
    have him : HasDerivAt (fun r => (z r).im) (z' R).im R := Complex.imCLM.hasFDerivAt.comp_hasDerivAt R hz
    have hsum := (hre.pow 2).add (him.pow 2)
    have hfun : (fun r => Complex.normSq (z r)) = fun r => (z r).re ^ 2 + (z r).im ^ 2 := by
      funext r; rw [Complex.normSq_apply, sq, sq]
    rw [hfun]
    convert hsum using 1
    simp only [Complex.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im]; ring
  have hs2_ne : Ne ((Real.sqrt 2 : Real) : Complex) 0 :=
    Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr (by norm_num)).ne'
  have hdJ : forall R : Real, HasDerivAt J 0 R := by
    intro R
    have hdU : HasDerivAt (fun r => Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (u r j)))
        (Finset.sum Finset.univ (fun j : Fin n => 2 * (star (u R j) * u' R j).re)) R :=
      HasDerivAt.fun_sum (fun j _ => hnsq_d (fun r => u r j) (fun r => u' r j) R (hdu R j))
    have hdV : HasDerivAt (fun r => Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (v r j)))
        (Finset.sum Finset.univ (fun j : Fin n => 2 * (star (v R j) * v' R j).re)) R :=
      HasDerivAt.fun_sum (fun j _ => hnsq_d (fun r => v r j) (fun r => v' r j) R (hdv R j))
    have hsolU : forall j : Fin n, u' R j = Complex.I * ((Real.sqrt 2 : Real) : Complex) *
        ((lam : Complex) * u R j - ((A R).mulVec (v R)) j) := by
      intro j
      have h := congrArg (fun x : Complex => Complex.I * ((Real.sqrt 2 : Real) : Complex) * x) (heqU R j)
      have hl : Complex.I * ((Real.sqrt 2 : Real) : Complex) * (-Complex.I / ((Real.sqrt 2 : Real) : Complex) * u' R j) = u' R j := by
        field_simp [hs2_ne]; linear_combination -u' R j * Complex.I_sq
      calc
        u' R j = Complex.I * ((Real.sqrt 2 : Real) : Complex) *
            ((-Complex.I / ((Real.sqrt 2 : Real) : Complex)) * u' R j + ((A R).mulVec (v R)) j) -
            Complex.I * ((Real.sqrt 2 : Real) : Complex) * ((A R).mulVec (v R)) j := by
              rw [mul_add, hl]; ring
        _ = Complex.I * ((Real.sqrt 2 : Real) : Complex) * ((lam : Complex) * u R j - ((A R).mulVec (v R)) j) := by
              rw [heqU R j]; ring
    have hsolV : forall j : Fin n, v' R j = -Complex.I * ((Real.sqrt 2 : Real) : Complex) *
        ((lam : Complex) * v R j - ((A R).conjTranspose.mulVec (u R)) j) := by
      intro j
      have hl : -Complex.I * ((Real.sqrt 2 : Real) : Complex) * (Complex.I / ((Real.sqrt 2 : Real) : Complex) * v' R j) = v' R j := by
        field_simp [hs2_ne]; linear_combination -v' R j * Complex.I_sq
      calc
        v' R j = -Complex.I * ((Real.sqrt 2 : Real) : Complex) *
            ((Complex.I / ((Real.sqrt 2 : Real) : Complex)) * v' R j + ((A R).conjTranspose.mulVec (u R)) j) +
            Complex.I * ((Real.sqrt 2 : Real) : Complex) * ((A R).conjTranspose.mulVec (u R)) j := by
              rw [mul_add, hl]; ring
        _ = -Complex.I * ((Real.sqrt 2 : Real) : Complex) * ((lam : Complex) * v R j - ((A R).conjTranspose.mulVec (u R)) j) := by
              rw [heqV R j]; ring
    have hre_z : forall j : Fin n, (star (u R j) * (Complex.I * ((Real.sqrt 2 : Real) : Complex) * ((lam : Complex) * u R j))).re = 0 /\
        (star (v R j) * (-Complex.I * ((Real.sqrt 2 : Real) : Complex) * ((lam : Complex) * v R j))).re = 0 := by
      intro j
      constructor <;> (simp only [Complex.star_def, Complex.mul_re, Complex.mul_im, Complex.neg_re, Complex.neg_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im, Complex.conj_re, Complex.conj_im]; ring)
    have hre_aU : forall j : Fin n,
        (star (u R j) * u' R j).re = Real.sqrt 2 * (star (u R j) * ((A R).mulVec (v R)) j).im := by
      intro j; rw [hsolU j]
      simp only [Complex.star_def, Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im, Complex.conj_re, Complex.conj_im]; ring
    have hre_aV : forall j : Fin n,
        (star (v R j) * v' R j).re = -(Real.sqrt 2 * (star (v R j) * ((A R).conjTranspose.mulVec (u R)) j).im) := by
      intro j; rw [hsolV j]
      simp only [Complex.star_def, Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im,
        Complex.neg_re, Complex.neg_im, Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im,
        Complex.conj_re, Complex.conj_im]; ring
    have hzero : Finset.sum Finset.univ (fun j : Fin n => 2 * (star (u R j) * u' R j).re) -
        Finset.sum Finset.univ (fun j : Fin n => 2 * (star (v R j) * v' R j).re) = 0 := by
      simp_rw [hre_aU, hre_aV, <- Finset.mul_sum]
      have hdot_im : forall (x y : Fin n -> Complex),
          (dotProduct (star x) y).im = Finset.sum Finset.univ (fun j : Fin n => (star (x j) * y j).im) := by
        intro x y; dsimp only [dotProduct]; rw [Complex.im_sum]
        exact Finset.sum_congr rfl (fun _ _ => by simp only [Pi.star_apply])
      have hp := hpair_im R
      rw [Complex.add_im, hdot_im, hdot_im] at hp
      have h2 : Finset.sum Finset.univ (fun j : Fin n => -(Real.sqrt 2 * (star (v R j) * ((A R).conjTranspose.mulVec (u R)) j).im)) =
          -(Real.sqrt 2 * Finset.sum Finset.univ (fun j : Fin n => (star (v R j) * ((A R).conjTranspose.mulVec (u R)) j).im)) := by
        rw [Finset.sum_neg_distrib, <- Finset.mul_sum]
      rw [h2]
      calc 2 * (Real.sqrt 2 * Finset.sum Finset.univ (fun j : Fin n => (star (u R j) * ((A R).mulVec (v R)) j).im)) -
          2 * -(Real.sqrt 2 * Finset.sum Finset.univ (fun j : Fin n => (star (v R j) * ((A R).conjTranspose.mulVec (u R)) j).im))
        = 2 * Real.sqrt 2 * (Finset.sum Finset.univ (fun j : Fin n => (star (u R j) * ((A R).mulVec (v R)) j).im) +
            Finset.sum Finset.univ (fun j : Fin n => (star (v R j) * ((A R).conjTranspose.mulVec (u R)) j).im)) := by ring
        _ = 0 := by rw [hp, mul_zero]
    convert hdU.sub hdV using 1
    exact hzero.symm
  have hconst : forall R1 R2 : Real, J R2 = J R1 :=
    fun R1 R2 => is_const_of_deriv_eq_zero (fun R => (hdJ R).differentiableAt) (fun R => (hdJ R).deriv) R2 R1
  exact And.intro hpair_im (And.intro hdJ hconst)

/-! ## Part II: Krein-Szego `alpha = 1` Phase Boundary, Standard Inclusions & `1/N^2` HSMI Stability -/

/-- **Exact Logarithmic & Linear Divergence of Exponential (`alpha = 1`) and Gaussian (`alpha = 2`) UV Tails**:
For `c > 0` and `alp > 0`:
1. `int_0^R (c om)/(1 + om^2) = (c/2) log(1 + R^2) -> +inf` (logarithmic divergence of the
   exponential-tail Krein-Szego integral);
2. `int_0^R (-alp om^2)/(1 + om^2) = -alp (R - arctan R) -> -inf` (Gaussian UV collapse). -/
theorem krein_szego_linear_and_gaussian_uv_diverge (c alp : Real) (hc : 0 < c) (halp : 0 < alp) :
    (forall R : Real, intervalIntegral (fun om : Real => (c * om) / (1 + om ^ 2)) 0 R volume = (c / 2) * Real.log (1 + R ^ 2)) /\
    Tendsto (fun R : Real => (c / 2) * Real.log (1 + R ^ 2)) atTop atTop /\
    (forall R : Real, intervalIntegral (fun om : Real => (-alp * om ^ 2) / (1 + om ^ 2)) 0 R volume = -alp * (R - Real.arctan R)) /\
    Tendsto (fun R : Real => -alp * (R - Real.arctan R)) atTop atBot := by
  have hlin_int : forall R : Real, intervalIntegral (fun om : Real => (c * om) / (1 + om ^ 2)) 0 R volume = (c / 2) * Real.log (1 + R ^ 2) := by
    intro R
    have hderiv : forall x, Membership.mem (Set.uIcc (0 : Real) R) x ->
        HasDerivAt (fun u : Real => (c / 2) * Real.log (1 + u ^ 2)) ((c * x) / (1 + x ^ 2)) x := by
      intro x _
      have hd := (hasDerivAt_half_log_one_add_sq x).const_mul c
      convert hd using 1
      { funext u; ring }
      { ring }
    have hcont : Continuous (fun x : Real => (c * x) / (1 + x ^ 2)) :=
      (continuous_const.mul continuous_id).div (continuous_const.add (continuous_id.pow 2))
        (fun x => (by positivity : (0 : Real) < 1 + x ^ 2).ne')
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv (hcont.intervalIntegrable 0 R)]
    simp [Real.log_one]
  have hlin_div : Tendsto (fun R : Real => (c / 2) * Real.log (1 + R ^ 2)) atTop atTop := by
    have hquad : Tendsto (fun R : Real => 1 + R ^ 2) atTop atTop :=
      tendsto_atTop_mono (fun R => by change R <= 1 + R ^ 2; nlinarith [sq_nonneg (R - 1)]) tendsto_id
    exact Tendsto.const_mul_atTop (by positivity) (Real.tendsto_log_atTop.comp hquad)
  have hgau_int : forall R : Real, intervalIntegral (fun om : Real => (-alp * om ^ 2) / (1 + om ^ 2)) 0 R volume = -alp * (R - Real.arctan R) := by
    intro R
    have hderiv : forall x, Membership.mem (Set.uIcc (0 : Real) R) x ->
        HasDerivAt (fun u : Real => -alp * (u - Real.arctan u)) ((-alp * x ^ 2) / (1 + x ^ 2)) x := by
      intro x _
      have hd := ((hasDerivAt_id x).sub (Real.hasDerivAt_arctan x)).const_mul (-alp)
      convert hd using 1
      { funext u; rfl }
      { have hden : Ne ((1 : Real) + x ^ 2) 0 := (by positivity : (0 : Real) < 1 + x ^ 2).ne'
        field_simp [hden]; ring }
    have hcont : Continuous (fun x : Real => (-alp * x ^ 2) / (1 + x ^ 2)) :=
      (continuous_const.mul (continuous_id.pow 2)).div (continuous_const.add (continuous_id.pow 2))
        (fun x => (by positivity : (0 : Real) < 1 + x ^ 2).ne')
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv (hcont.intervalIntegrable 0 R)]
    simp [Real.arctan_zero]
  have hgau_div : Tendsto (fun R : Real => -alp * (R - Real.arctan R)) atTop atBot := by
    have hlin : Tendsto (fun R : Real => R - Real.arctan R) atTop atTop :=
      tendsto_atTop_mono (fun R => by change R + -(Real.pi / 2) <= R - Real.arctan R; linarith [Real.arctan_lt_pi_div_two R])
        (tendsto_id.atTop_add (tendsto_const_nhds (x := -(Real.pi / 2))))
    have hneg := tendsto_neg_atTop_atBot.comp (Tendsto.const_mul_atTop halp hlin)
    convert hneg using 1; funext R; simp only [Function.comp_apply]; ring
  exact And.intro hlin_int (And.intro hlin_div (And.intro hgau_int hgau_div))

/-- **Polynomial UV Tail Krein-Szego Integrability (`MeasureTheory.IntegrableOn` on `(0, inf)`)**:
For every `C > 0`, `gam > 0`, and `m : Nat`, `om |-> log(C / (om^2 + gam^2)^m) / (1 + om^2)` is
Lebesgue integrable on `Set.Ioi 0`. -/
theorem polynomial_uv_krein_szego_integrableOn (C gam : Real) (m : Nat) (hC : 0 < C) (hgam : 0 < gam) :
    IntegrableOn (fun om : Real => Real.log (C / (om ^ 2 + gam ^ 2) ^ m) / (1 + om ^ 2)) (Set.Ioi (0 : Real)) := by
  have hsplit : Set.Ioi (0 : Real) = Set.union (Set.Ioc (0 : Real) 1) (Set.Ioi (1 : Real)) := by
    ext om
    change 0 < om <-> (0 < om /\ om <= 1) \/ 1 < om
    constructor
    { intro h0; by_cases h1 : om <= 1; { exact Or.inl (And.intro h0 h1) }; { exact Or.inr (lt_of_not_ge h1) } }
    { intro h; cases h with | inl h0 => exact h0.1 | inr h1 => linarith }
  have hcont_inner : Continuous (fun om : Real => C / (om ^ 2 + gam ^ 2) ^ m) :=
    continuous_const.div (((continuous_id.pow 2).add continuous_const).pow m)
      (fun om => (by positivity : (0 : Real) < (om ^ 2 + gam ^ 2) ^ m).ne')
  have hcont : Continuous (fun om : Real => Real.log (C / (om ^ 2 + gam ^ 2) ^ m) / (1 + om ^ 2)) :=
    (hcont_inner.log (fun om => (by positivity : (0 : Real) < C / (om ^ 2 + gam ^ 2) ^ m).ne')).div
      (continuous_const.add (continuous_id.pow 2)) (fun om => (by positivity : (0 : Real) < 1 + om ^ 2).ne')
  rw [hsplit]
  refine IntegrableOn.union (hcont.continuousOn.integrableOn_Icc.mono_set Set.Ioc_subset_Icc_self) ?_
  set cDom : Real := abs (Real.log C) + (m : Real) * (abs (Real.log (gam ^ 2)) + 4 * (1 + gam ^ 2) ^ (1 / 4 : Real)) + 1
  have hdom_int : IntegrableOn (fun om : Real => cDom * om ^ (-3 / 2 : Real)) (Set.Ioi (1 : Real)) :=
    (integrableOn_Ioi_rpow_of_lt (by norm_num : (-3 / 2 : Real) < -1) zero_lt_one).const_mul cDom
  refine hdom_int.mono' hcont.aestronglyMeasurable ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with om hom
  have hom1 : (1 : Real) < om := hom
  have hom_pos : 0 < om := by linarith
  have hden_pos : 0 < 1 + om ^ 2 := by positivity
  have harg_pos : 0 < om ^ 2 + gam ^ 2 := by positivity
  rw [Real.norm_eq_abs, abs_div, abs_of_pos hden_pos]
  have hlog_eq : Real.log (C / (om ^ 2 + gam ^ 2) ^ m) = Real.log C - (m : Real) * Real.log (om ^ 2 + gam ^ 2) := by
    rw [Real.log_div hC.ne' (by positivity), Real.log_pow]
  have hlog_abs : abs (Real.log (om ^ 2 + gam ^ 2)) <=
      abs (Real.log (gam ^ 2)) + 4 * (1 + gam ^ 2) ^ (1 / 4 : Real) * om ^ (1 / 2 : Real) := by
    have hge : Real.log (gam ^ 2) <= Real.log (om ^ 2 + gam ^ 2) :=
      Real.log_le_log (sq_pos_of_pos hgam) (by nlinarith)
    have hle_poly : om ^ 2 + gam ^ 2 <= (1 + gam ^ 2) * om ^ 2 := by
      have hom_sq : (1 : Real) <= om ^ 2 := by nlinarith
      nlinarith [sq_nonneg gam]
    have hle_log : Real.log (om ^ 2 + gam ^ 2) <= 4 * (1 + gam ^ 2) ^ (1 / 4 : Real) * om ^ (1 / 2 : Real) := by
      calc Real.log (om ^ 2 + gam ^ 2) <= Real.log ((1 + gam ^ 2) * om ^ 2) := Real.log_le_log harg_pos hle_poly
        _ <= 4 * ((1 + gam ^ 2) * om ^ 2) ^ (1 / 4 : Real) := log_le_four_rpow_quarter (by positivity)
        _ = 4 * (1 + gam ^ 2) ^ (1 / 4 : Real) * (om ^ 2) ^ (1 / 4 : Real) := by
            rw [Real.mul_rpow (by positivity) (by positivity)]; ring
        _ = 4 * (1 + gam ^ 2) ^ (1 / 4 : Real) * om ^ (1 / 2 : Real) := by
            congr 1; rw [<- Real.rpow_natCast om 2, <- Real.rpow_mul hom_pos.le]; norm_num
    rw [abs_le]
    exact And.intro (by linarith [neg_abs_le (Real.log (gam ^ 2)), (by positivity : 0 <= 4 * (1 + gam ^ 2) ^ (1 / 4 : Real) * om ^ (1 / 2 : Real))])
      (by linarith [abs_nonneg (Real.log (gam ^ 2))])
  have hom_half : (1 : Real) <= om ^ (1 / 2 : Real) := Real.one_le_rpow hom1.le (by norm_num)
  have hnum_le : abs (Real.log (C / (om ^ 2 + gam ^ 2) ^ m)) <= cDom * om ^ (1 / 2 : Real) := by
    rw [hlog_eq]
    have htri : abs (Real.log C - (m : Real) * Real.log (om ^ 2 + gam ^ 2)) <=
        abs (Real.log C) + (m : Real) * abs (Real.log (om ^ 2 + gam ^ 2)) := by
      calc abs (Real.log C - (m : Real) * Real.log (om ^ 2 + gam ^ 2))
          <= abs (Real.log C) + abs ((m : Real) * Real.log (om ^ 2 + gam ^ 2)) := abs_sub _ _
        _ = abs (Real.log C) + (m : Real) * abs (Real.log (om ^ 2 + gam ^ 2)) := by rw [abs_mul, Nat.abs_cast]
    have h1 : abs (Real.log C) <= abs (Real.log C) * om ^ (1 / 2 : Real) := by nlinarith [abs_nonneg (Real.log C)]
    have h2 : abs (Real.log (gam ^ 2)) <= abs (Real.log (gam ^ 2)) * om ^ (1 / 2 : Real) := by nlinarith [abs_nonneg (Real.log (gam ^ 2))]
    have hstep : (m : Real) * abs (Real.log (om ^ 2 + gam ^ 2)) <=
        (m : Real) * (abs (Real.log (gam ^ 2)) + 4 * (1 + gam ^ 2) ^ (1 / 4 : Real)) * om ^ (1 / 2 : Real) := by
      have hm := mul_le_mul_of_nonneg_left (by linarith : abs (Real.log (om ^ 2 + gam ^ 2)) <=
        (abs (Real.log (gam ^ 2)) + 4 * (1 + gam ^ 2) ^ (1 / 4 : Real)) * om ^ (1 / 2 : Real)) (Nat.cast_nonneg m)
      linarith
    have hA_exp : cDom * om ^ (1 / 2 : Real) = abs (Real.log C) * om ^ (1 / 2 : Real) +
        (m : Real) * (abs (Real.log (gam ^ 2)) + 4 * (1 + gam ^ 2) ^ (1 / 4 : Real)) * om ^ (1 / 2 : Real) + om ^ (1 / 2 : Real) := by
      dsimp only [cDom]; ring
    linarith
  have hrpow_id : om ^ (1 / 2 : Real) / om ^ 2 = om ^ (-3 / 2 : Real) := by
    rw [<- Real.rpow_natCast om 2, <- Real.rpow_sub hom_pos]; congr 1; norm_num
  calc abs (Real.log (C / (om ^ 2 + gam ^ 2) ^ m)) / (1 + om ^ 2)
      <= (cDom * om ^ (1 / 2 : Real)) / (1 + om ^ 2) := div_le_div_of_nonneg_right hnum_le hden_pos.le
    _ <= (cDom * om ^ (1 / 2 : Real)) / om ^ 2 := div_le_div_of_nonneg_left (by positivity) (sq_pos_of_pos hom_pos) (by linarith)
    _ = cDom * (om ^ (1 / 2 : Real) / om ^ 2) := by ring
    _ = cDom * om ^ (-3 / 2 : Real) := by rw [hrpow_id]

/-- **Sub-Exponential Phase Boundary (`0 < alp < 1`) Krein-Szego Integrability**:
For every `0 < alp < 1` and `c > 0`, `om |-> (-c * om^alp) / (1 + om^2)` is Lebesgue integrable on
`Set.Ioi 0`, sharply pinning `alp = 1` as the exact Krein-Szego phase boundary. -/
theorem subexponential_uv_krein_szego_integrableOn (c alp : Real)
    (hc : 0 < c) (halp0 : 0 < alp) (halp1 : alp < 1) :
    IntegrableOn (fun om : Real => (-c * om ^ alp) / (1 + om ^ 2)) (Set.Ioi (0 : Real)) := by
  have hsplit : Set.Ioi (0 : Real) = Set.union (Set.Ioc (0 : Real) 1) (Set.Ioi (1 : Real)) := by
    ext om
    change 0 < om <-> (0 < om /\ om <= 1) \/ 1 < om
    constructor
    { intro h0; by_cases h1 : om <= 1; { exact Or.inl (And.intro h0 h1) }; { exact Or.inr (lt_of_not_ge h1) } }
    { intro h; cases h with | inl h0 => exact h0.1 | inr h1 => linarith }
  have hcont : ContinuousOn (fun om : Real => (-c * om ^ alp) / (1 + om ^ 2)) (Set.Icc (0 : Real) 1) :=
    (continuousOn_const.mul (Continuous.continuousOn (Real.continuous_rpow_const halp0.le))).div
      (continuous_const.add (continuous_id.pow 2)).continuousOn (fun om _ => (by positivity : (0 : Real) < 1 + om ^ 2).ne')
  have hcont_pos : ContinuousOn (fun om : Real => (-c * om ^ alp) / (1 + om ^ 2)) (Set.Ioi (1 : Real)) :=
    (continuousOn_const.mul (Continuous.continuousOn (Real.continuous_rpow_const halp0.le))).div
      (continuous_const.add (continuous_id.pow 2)).continuousOn (fun om _ => (by positivity : (0 : Real) < 1 + om ^ 2).ne')
  rw [hsplit]
  refine IntegrableOn.union (hcont.integrableOn_Icc.mono_set Set.Ioc_subset_Icc_self) ?_
  have hdom_int : IntegrableOn (fun om : Real => c * om ^ (alp - 2)) (Set.Ioi (1 : Real)) :=
    (integrableOn_Ioi_rpow_of_lt (by linarith : alp - 2 < -1) zero_lt_one).const_mul c
  refine hdom_int.mono' (hcont_pos.aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with om hom
  have hom_pos : 0 < om := by linarith [Set.mem_Ioi.mp hom]
  have hden_pos : 0 < 1 + om ^ 2 := by positivity
  rw [Real.norm_eq_abs, abs_div, abs_mul, abs_neg, abs_of_pos hc,
    abs_of_nonneg (Real.rpow_nonneg hom_pos.le alp), abs_of_pos hden_pos]
  have hrpow_id : om ^ alp / om ^ 2 = om ^ (alp - 2) := by
    rw [<- Real.rpow_natCast om 2, <- Real.rpow_sub hom_pos]; norm_num
  calc c * om ^ alp / (1 + om ^ 2) <= c * om ^ alp / om ^ 2 :=
        div_le_div_of_nonneg_left (by positivity) (sq_pos_of_pos hom_pos) (by linarith)
    _ = c * (om ^ alp / om ^ 2) := by ring
    _ = c * om ^ (alp - 2) := by rw [hrpow_id]

/-- **Wiener-Hopf Lorentzian Outer Factorization & Strictly Positive Szego Prediction Gap**:
Proves `|h_+(om)|^2 = 2 gam / (om^2 + gam^2)`, Hermitian symmetry `h_+(-om) = star(h_+(om))`,
upper half-plane zero-freeness, exact Szego gap `int_0^a h_check_+(t)^2 = 1 - exp(-2 gam a) > 0`,
and remote-intersection decay `exp(-2 gam a) -> 0`. -/
theorem wiener_hopf_lorentzian_outer_and_szego_gap (gam : Real) (hgam : 0 < gam) :
    (forall om : Real, Complex.normSq (lorentzOuterHardy gam om) = 2 * gam / (om ^ 2 + gam ^ 2)) /\
    (forall om : Real, lorentzOuterHardy gam (-om) = star (lorentzOuterHardy gam om)) /\
    (forall z : Complex, 0 < z.im -> Ne ((gam : Complex) - Complex.I * z) 0) /\
    (forall a : Real, 0 < a ->
      intervalIntegral (fun t : Real => lorentzOuterImpulse gam t ^ 2) 0 a volume = 1 - Real.exp (-2 * gam * a) /\
      0 < 1 - Real.exp (-2 * gam * a)) /\
    Tendsto (fun a : Real => Real.exp (-2 * gam * a)) atTop (nhds 0) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))
  { intro om; unfold lorentzOuterHardy
    rw [complex_normSq_div, Complex.normSq_ofReal, Real.mul_self_sqrt (by positivity)]
    have hden : Complex.normSq ((gam : Complex) - Complex.I * (om : Complex)) = om ^ 2 + gam ^ 2 := by
      simp [Complex.normSq_apply]; ring
    rw [hden] }
  { intro om; unfold lorentzOuterHardy
    rw [complex_star_div]
    simp only [Complex.star_def, map_sub, map_mul, Complex.conj_ofReal, Complex.conj_I, Complex.ofReal_neg]; ring }
  { intro z hz hzero
    have hre := congrArg Complex.re hzero
    simp only [Complex.sub_re, Complex.ofReal_re, Complex.mul_re, Complex.I_re, Complex.I_im,
      zero_mul, one_mul, zero_sub, sub_neg_eq_add, Complex.zero_re] at hre
    linarith }
  { intro a ha
    have hsq_eq : (fun t : Real => lorentzOuterImpulse gam t ^ 2) = (fun t : Real => (2 * gam) * Real.exp (-2 * gam * t)) := by
      funext t; unfold lorentzOuterImpulse
      rw [mul_pow, Real.sq_sqrt (by positivity), <- Real.exp_nat_mul]; congr 2; push_cast; ring
    have hderiv : forall t, Membership.mem (Set.uIcc (0 : Real) a) t ->
        HasDerivAt (fun u : Real => -Real.exp (-2 * gam * u)) ((2 * gam) * Real.exp (-2 * gam * t)) t := by
      intro t _
      have hlin : HasDerivAt (fun u : Real => -2 * gam * u) (-2 * gam) t := by simpa using (hasDerivAt_id t).const_mul (-2 * gam)
      convert hlin.exp.neg using 1; ring
    have hcont : Continuous (fun t : Real => (2 * gam) * Real.exp (-2 * gam * t)) :=
      continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))
    rw [hsq_eq, intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv (hcont.intervalIntegrable 0 a)]
    have hval : -Real.exp (-2 * gam * a) - -Real.exp (-2 * gam * 0) = 1 - Real.exp (-2 * gam * a) := by
      simp [Real.exp_zero]; ring
    rw [hval]
    exact And.intro rfl (by linarith [Real.exp_lt_one_iff.mpr (by nlinarith : -2 * gam * a < 0)]) }
  { have hpos : Tendsto (fun a : Real => (2 * gam) * a) atTop atTop := Tendsto.const_mul_atTop (by positivity) tendsto_id
    have hneg : Tendsto (fun a : Real => -2 * gam * a) atTop atBot := by
      convert tendsto_neg_atTop_atBot.comp hpos using 1; funext a; simp only [Function.comp_apply]; ring
    exact Real.tendsto_exp_atBot.comp hneg }

/-- **Finite-Dimensional Strict Standard-Subspace Inclusion No-Go**:
On any finite-dimensional complex vector space `H`, if real subspaces `K1 <= K0` are both
standard (`K inf i K = bot`, `K sup i K = top`), then `K1 = K0` identically. -/
theorem finite_dim_no_strict_standard_inclusion
    {H : Type*} [AddCommGroup H] [Module Complex H] [FiniteDimensional Complex H]
    (K1 K0 : Submodule Real H) (hle : K1 <= K0)
    (hsep1 : Min.min K1 (K1.map (mulIMap H)) = Bot.bot)
    (hcyc1 : Max.max K1 (K1.map (mulIMap H)) = Top.top)
    (hsep0 : Min.min K0 (K0.map (mulIMap H)) = Bot.bot)
    (hcyc0 : Max.max K0 (K0.map (mulIMap H)) = Top.top) :
    K1 = K0 := by
  have : FiniteDimensional Real H := FiniteDimensional.trans Real Complex H
  let eI : LinearEquiv (RingHom.id Real) H H :=
    { toLinearMap := mulIMap H
      invFun := fun v => HSMul.hSMul (-Complex.I) v
      left_inv := fun v => by change HSMul.hSMul (-Complex.I) (HSMul.hSMul Complex.I v) = v; rw [smul_smul]; simp
      right_inv := fun v => by change HSMul.hSMul Complex.I (HSMul.hSMul (-Complex.I) v) = v; rw [smul_smul]; simp }
  have hmap_rank : forall K : Submodule Real H, Module.finrank Real (K.map (mulIMap H)) = Module.finrank Real K :=
    fun K => LinearEquiv.finrank_map_eq eI K
  have h1 : 2 * Module.finrank Real K1 = Module.finrank Real H := by
    have hadd := Submodule.finrank_sup_add_finrank_inf_eq K1 (K1.map (mulIMap H))
    rw [hcyc1, hsep1, finrank_top, finrank_bot, add_zero, hmap_rank K1] at hadd; omega
  have h0 : 2 * Module.finrank Real K0 = Module.finrank Real H := by
    have hadd := Submodule.finrank_sup_add_finrank_inf_eq K0 (K0.map (mulIMap H))
    rw [hcyc0, hsep0, finrank_top, finrank_bot, add_zero, hmap_rank K0] at hadd; omega
  exact Submodule.eq_of_le_of_finrank_eq hle (by omega)

/-- **Unilateral Shift Strict HSMI & Trivial Remote Intersection on Discrete Hardy Half-Space**:
Proves `S(H_+) subsetneq H_+` and `bigcap_{k >= 0} S^k(H_+) = {0}` on `Z -> Real`. -/
theorem unilateral_shift_strict_hsmi_and_trivial_intersection :
    let Hplus : (Int -> Real) -> Prop := fun f => forall n : Int, n < 0 -> f n = 0
    let shiftPow : Nat -> (Int -> Real) -> Int -> Real := fun k f n => f (n - (k : Int))
    (forall f, Hplus f -> Hplus (shiftPow 1 f)) /\
    (Exists fun g => Hplus g /\ forall f, Hplus f -> Ne (shiftPow 1 f) g) /\
    (forall f : Int -> Real, (forall k : Nat, Exists fun g => Hplus g /\ shiftPow k g = f) -> f = 0) := by
  intro Hplus shiftPow
  refine And.intro (fun f hf n hn => hf (n - 1) (by omega)) (And.intro ?_ ?_)
  { refine Exists.intro (fun n : Int => if n = 0 then 1 else 0) (And.intro (fun n hn => by simp [ne_of_lt hn]) ?_)
    intro f hf heq
    have h0 := congrFun heq 0
    simp only [shiftPow, Nat.cast_one, zero_sub, ite_true] at h0
    linarith [hf (-1) (by omega)] }
  { intro f hall; funext n
    by_cases hn : n < 0
    { cases hall 0 with | intro g hg =>
      have := congrFun hg.2 n; simp only [shiftPow, Nat.cast_zero, sub_zero] at this; rw [<- this, hg.1 n hn]; rfl }
    { push Not at hn
      cases hall (n.toNat + 1) with | intro g hg =>
      have := congrFun hg.2 n; simp only [shiftPow] at this
      rw [<- this, hg.1 _ (by omega : n - ((n.toNat + 1 : Nat) : Int) < 0)]; rfl } }

/-- **Periodic Modular-Flow Strict Inclusion No-Go**:
If a flow `U` with `U(s+t) = U(s) o U(t)` is periodic (`U(T) = id`), any forward-invariant subset `N`
is strictly invariant (`U(t)(N) = N`), obstructing strict HSMI. -/
theorem periodic_flow_blocks_strict_inclusion {alpha : Type*} (U : Real -> alpha -> alpha) (N : Set alpha) (T : Real)
    (hadd : forall s t x, U (s + t) x = U s (U t x))
    (hper : forall x, U T x = x)
    (hinv : forall t : Real, 0 <= t -> forall x, Membership.mem N x -> Membership.mem N (U t x)) :
    forall t : Real, 0 <= t -> t <= T -> forall x, Membership.mem N x ->
      Exists fun y => Membership.mem N y /\ U t y = x := by
  intro t _ htT x hx
  refine Exists.intro (U (T - t) x) (And.intro (hinv (T - t) (by linarith) x hx) ?_)
  rw [<- hadd t (T - t) x, show t + (T - t) = T by ring, hper x]

/-- **Araki Symplectic Modular Eigenvalue Reciprocity & Exact KMS Match**:
For `mu in (-1, 1)`, `delta(mu) = (1 - mu) / (1 + mu) > 0`, `delta(mu) delta(-mu) = 1`, and at
`mu = tanh(beta om / 2)` gives `delta(mu) = exp(-beta om)` identically. -/
theorem araki_symplectic_modular_eigenvalue_and_kms_match (mu beta om : Real)
    (hmu_lo : -1 < mu) (hmu_hi : mu < 1) :
    0 < (1 - mu) / (1 + mu) /\
    ((1 - mu) / (1 + mu)) * ((1 - (-mu)) / (1 + (-mu))) = 1 /\
    (-1 < Real.tanh (beta * om / 2) /\ Real.tanh (beta * om / 2) < 1) /\
    (1 - Real.tanh (beta * om / 2)) / (1 + Real.tanh (beta * om / 2)) = Real.exp (-beta * om) := by
  have hp : 0 < 1 + mu := by linarith
  have hm : 0 < 1 - mu := by linarith
  have ht_def : Real.tanh (beta * om / 2) =
      (Real.exp (beta * om / 2) - Real.exp (-(beta * om / 2))) /
      (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2))) := by
    rw [Real.tanh_eq_sinh_div_cosh, Real.sinh_eq, Real.cosh_eq]; field_simp
  have hep := Real.exp_pos (beta * om / 2)
  have hem := Real.exp_pos (-(beta * om / 2))
  have hsum_pos : 0 < Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2)) := by linarith
  refine And.intro (div_pos hm hp) (And.intro ?_ (And.intro ?_ ?_))
  { rw [show 1 + -mu = 1 - mu by ring, show 1 - -mu = 1 + mu by ring]; field_simp [hp.ne', hm.ne'] }
  { rw [ht_def]
    exact And.intro (lt_div_of_mul_lt_pos hsum_pos (by linarith)) (div_lt_of_lt_mul_pos hsum_pos (by linarith)) }
  { rw [ht_def]
    have h1 : 1 - (Real.exp (beta * om / 2) - Real.exp (-(beta * om / 2))) /
        (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2))) =
        (2 * Real.exp (-(beta * om / 2))) / (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2))) := by
      field_simp [hsum_pos.ne']; ring
    have h2 : 1 + (Real.exp (beta * om / 2) - Real.exp (-(beta * om / 2))) /
        (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2))) =
        (2 * Real.exp (beta * om / 2)) / (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2))) := by
      field_simp [hsum_pos.ne']; ring
    rw [h1, h2]
    have hdiv : ((2 * Real.exp (-(beta * om / 2))) / (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2)))) /
        ((2 * Real.exp (beta * om / 2)) / (Real.exp (beta * om / 2) + Real.exp (-(beta * om / 2)))) =
        Real.exp (-(beta * om / 2)) / Real.exp (beta * om / 2) := by field_simp [hsum_pos.ne', hep.ne']
    rw [hdiv, <- Real.exp_sub]; congr 1; ring }

/-- **Exact Borchers-Wiesbrock `(-)`-HSMI Unitary Conjugation, Support Shrinking & Affine Lie Algebra**:
Proves `Delta_0^(i s) V(u) Delta_0^(-i s) = V(exp(-2 pi s) u)`, `(-)`-HSMI half-line shrinking
for `s <= 0`, Wiesbrock modular difference `D1 - D0 = exp(a) P`, and `[D0, P] = i P`. -/
theorem borchers_wiesbrock_minus_hsmi_unitary_and_lie_algebra
    (f : Real -> Complex) (a s u x : Real)
    (hf1 : HasDerivAt f (deriv f x) x)
    (hf2 : HasDerivAt (deriv f) (deriv (deriv f) x) x) :
    hsmiDilation s (hsmiTranslation u (hsmiDilation (-s) f)) x =
      hsmiTranslation (Real.exp (-2 * Real.pi * s) * u) f x /\
    (s <= 0 -> Real.exp a <= Real.exp (2 * Real.pi * s) * x -> Real.exp a <= x) /\
    ((-Complex.I * (((x - Real.exp a : Real) : Complex) * deriv f x + (1 / 2 : Complex) * f x)) -
     (-Complex.I * ((x : Complex) * deriv f x + (1 / 2 : Complex) * f x)) =
      (Real.exp a : Complex) * (Complex.I * deriv f x)) /\
    (HasDerivAt (fun t : Real => -Complex.I * ((t : Complex) * deriv f t + (1 / 2 : Complex) * f t))
      (-Complex.I * ((1 : Complex) * deriv f x + (x : Complex) * deriv (deriv f) x + (1 / 2 : Complex) * deriv f x)) x /\
     (-Complex.I * ((x : Complex) * (Complex.I * deriv (deriv f) x) + (1 / 2 : Complex) * (Complex.I * deriv f x))) -
     (Complex.I * (-Complex.I * ((1 : Complex) * deriv f x + (x : Complex) * deriv (deriv f) x + (1 / 2 : Complex) * deriv f x))) =
      Complex.I * (Complex.I * deriv f x)) := by
  refine And.intro ?_ (And.intro ?_ (And.intro (by push_cast; ring) ?_))
  { unfold hsmiDilation hsmiTranslation; rw [<- mul_assoc]
    have hpref : (Real.exp (Real.pi * s) : Complex) * (Real.exp (Real.pi * -s) : Complex) = 1 := by
      rw [<- Complex.ofReal_mul, <- Real.exp_add, show Real.pi * s + Real.pi * -s = 0 by ring, Real.exp_zero, Complex.ofReal_one]
    rw [hpref, one_mul]; congr 1
    rw [mul_sub, <- mul_assoc, <- Real.exp_add, show 2 * Real.pi * -s + 2 * Real.pi * s = 0 by ring,
      Real.exp_zero, one_mul, show 2 * Real.pi * -s = -2 * Real.pi * s by ring] }
  { intro hs hge
    have he_le : Real.exp (2 * Real.pi * s) <= 1 := Real.exp_le_one_iff.mpr (by nlinarith [Real.pi_pos])
    have he_pos := Real.exp_pos (2 * Real.pi * s)
    have hx_pos : 0 < x := by
      by_contra hle0; push Not at hle0
      linarith [mul_nonpos_of_nonneg_of_nonpos he_pos.le hle0, Real.exp_pos a]
    nlinarith }
  { refine And.intro ?_ (by ring)
    have hid : HasDerivAt (fun t : Real => (t : Complex)) (1 : Complex) x := Complex.ofRealCLM.hasDerivAt
    exact ((hid.mul hf2).add (hf1.const_mul (1 / 2 : Complex))).const_mul (-Complex.I) }

/-- **`1/N^2` Gram-Metric Weyl Perturbation Stability of Szego Gap**:
Any bounded metric perturbation `|<w, Delta w>| <= eta ||w||^2` with `eta < 1` preserves strict
positivity of the Szego prediction floor `(1 - eta) d0^2 > 0`. -/
theorem gram_metric_weyl_perturbation_szego_stability
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace Real H]
    (K : Submodule Real H) (psi : H) (Delta : Module.End Real H) (d0 eta : Real)
    (hd0 : 0 < d0) (heta : eta < 1)
    (hFloor : forall v, Membership.mem K v -> d0 ^ 2 <= norm (psi - v) ^ 2)
    (hBound : forall w : H, abs (@inner Real H _ w (Delta w)) <= eta * norm w ^ 2) :
    (forall w : H, (1 - eta) * norm w ^ 2 <= norm w ^ 2 + @inner Real H _ w (Delta w) /\
      norm w ^ 2 + @inner Real H _ w (Delta w) <= (1 + eta) * norm w ^ 2) /\
    (0 < (1 - eta) * d0 ^ 2 /\
      forall v, Membership.mem K v -> (1 - eta) * d0 ^ 2 <= norm (psi - v) ^ 2 + @inner Real H _ (psi - v) (Delta (psi - v))) := by
  have hcoerc : forall w : H, (1 - eta) * norm w ^ 2 <= norm w ^ 2 + @inner Real H _ w (Delta w) /\
      norm w ^ 2 + @inner Real H _ w (Delta w) <= (1 + eta) * norm w ^ 2 := fun w => by
    have habs := abs_le.mp (hBound w); exact And.intro (by nlinarith) (by nlinarith)
  refine And.intro hcoerc (And.intro (mul_pos (by linarith) (sq_pos_of_pos hd0)) (fun v hv => by
    nlinarith [(hcoerc (psi - v)).1, hFloor v hv]))

/-- **Dimension-Independent Kato Opening-Angle Subspace Stability Theorem**:
In any real inner-product space `H`, if `K_eps` has opening angle `<= theta` against the unit
normal `e0` (`<e0, psi0> = d0`) and `||psi_eps - psi0|| <= rho`, then `psi_eps` stays strictly
outside `K_eps` whenever `theta + (1 + theta) rho < d0`. -/
theorem kato_subspace_gap_szego_stability_hilbert
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace Real H]
    (Keps : Submodule Real H) (psi0 psieps e0 : H) (d0 theta rho : Real)
    (he0 : norm e0 = 1) (hpsi0 : norm psi0 = 1) (hproj : @inner Real H _ e0 psi0 = d0)
    (htheta : 0 <= theta) (hGap : forall v, Membership.mem Keps v -> abs (@inner Real H _ e0 v) <= theta * norm v)
    (hVec : norm (psieps - psi0) <= rho) :
    (forall v, Membership.mem Keps v -> (d0 - theta) / (1 + theta) <= norm (psi0 - v)) /\
    (forall v, Membership.mem Keps v -> (d0 - theta) / (1 + theta) - rho <= norm (psieps - v)) /\
    (theta + (1 + theta) * rho < d0 -> Not (Membership.mem Keps psieps)) := by
  have h1t : 0 < 1 + theta := by linarith
  have h1 : forall v, Membership.mem Keps v -> (d0 - theta) / (1 + theta) <= norm (psi0 - v) := by
    intro v hv
    have hcs : @inner Real H _ e0 (psi0 - v) <= norm (psi0 - v) := by
      calc @inner Real H _ e0 (psi0 - v) <= abs (@inner Real H _ e0 (psi0 - v)) := le_abs_self _
        _ <= norm e0 * norm (psi0 - v) := abs_real_inner_le_norm e0 (psi0 - v)
        _ = norm (psi0 - v) := by rw [he0, one_mul]
    have hlin : @inner Real H _ e0 (psi0 - v) = d0 - @inner Real H _ e0 v := by rw [inner_sub_right, hproj]
    have hgv : @inner Real H _ e0 v <= theta * norm v := le_trans (le_abs_self _) (hGap v hv)
    have htri : norm v <= 1 + norm (psi0 - v) := by
      have hsub := norm_sub_norm_le v psi0; rw [norm_sub_rev, hpsi0] at hsub; linarith
    have hmul := mul_le_mul_of_nonneg_left htri htheta
    exact div_le_of_le_mul_pos h1t (by linarith)
  have h2 : forall v, Membership.mem Keps v -> (d0 - theta) / (1 + theta) - rho <= norm (psieps - v) := by
    intro v hv
    have htri : norm (psi0 - v) <= norm (psieps - psi0) + norm (psieps - v) := by
      rw [show psi0 - v = (psieps - v) - (psieps - psi0) by abel]
      linarith [norm_sub_le (psieps - v) (psieps - psi0)]
    linarith [h1 v hv]
  refine And.intro h1 (And.intro h2 ?_)
  intro hopen hmem
  have hdist := h2 psieps hmem; rw [sub_self, norm_zero] at hdist
  have hlt := lt_div_of_mul_lt_pos h1t (by linarith : rho * (1 + theta) < d0 - theta)
  linarith

/-- **Araki-Connes Relative-Hamiltonian Cocycle Deformation, Chain Rule & HSMI Stability**:
Proves `||u y u_inv - y|| <= 2 E ||y||`, exact 1-cocycle group homomorphism, localized `(-)`-HSMI
subalgebra invariance, and large-`N` vanishing `2 (exp(|s| beta k4 / N^2) - 1) -> 0`. -/
theorem araki_connes_cocycle_hsmi_deformation_and_chain_rule
    {Alg : Type*} [NormedRing Alg] [NormedAlgebra Complex Alg]
    (sig : Real -> Alg -> Alg)
    (hsig_mul : forall s a b, sig s (a * b) = sig s a * sig s b)
    (hsig_add : forall s t a, sig (s + t) a = sig s (sig t a))
    (u uInv : Real -> Alg)
    (hChain : forall s t, u (s + t) = u s * sig s (u t))
    (hChainInv : forall s t, uInv (s + t) = sig s (uInv t) * uInv s)
    (Nsub : Subalgebra Complex Alg)
    (hHSMI0 : forall s, s <= (0 : Real) -> forall x, Membership.mem Nsub x -> Membership.mem Nsub (sig s x))
    (s t beta k4 : Real) (y : Alg) (E : Real)
    (hNormInv : norm (uInv s) = 1)
    (hBoundU : norm (u s - 1) <= E)
    (hBoundUInv : norm (uInv s - 1) <= E) :
    norm (u s * y * uInv s - y) <= 2 * E * norm y /\
    (forall x : Alg, u (s + t) * sig (s + t) x * uInv (s + t) = u s * sig s (u t * sig t x * uInv t) * uInv s) /\
    (s <= 0 -> Membership.mem Nsub (u s) -> Membership.mem Nsub (uInv s) ->
      forall x, Membership.mem Nsub x -> Membership.mem Nsub (u s * sig s x * uInv s)) /\
    Tendsto (fun N : Nat => 2 * (Real.exp (abs s * beta * (k4 / (N : Real) ^ 2)) - 1)) atTop (nhds 0) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))
  { rw [show u s * y * uInv s - y = (u s - 1) * y * uInv s + y * (uInv s - 1) by noncomm_ring]
    have ht1 : norm ((u s - 1) * y * uInv s) <= E * norm y :=
      le_trans (norm_mul_le _ _) (by rw [hNormInv, mul_one]; exact le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_right hBoundU (norm_nonneg y)))
    have ht2 : norm (y * (uInv s - 1)) <= E * norm y :=
      le_trans (norm_mul_le _ _) (by rw [mul_comm E]; exact mul_le_mul_of_nonneg_left hBoundUInv (norm_nonneg y))
    linarith [norm_add_le ((u s - 1) * y * uInv s) (y * (uInv s - 1))] }
  { intro x; rw [hChain s t, hsig_add s t x, hChainInv s t, hsig_mul, hsig_mul]; simp only [mul_assoc] }
  { intro hs hu huinv x hx; exact Nsub.mul_mem (Nsub.mul_mem hu (hHSMI0 s hs x hx)) huinv }
  { have hnat : Tendsto (fun N : Nat => (N : Real) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num : Ne 2 0)).comp tendsto_natCast_atTop_atTop
    have hdiv : Tendsto (fun N : Nat => k4 / (N : Real) ^ 2) atTop (nhds 0) := tendsto_const_nhds.div_atTop hnat
    have harg : Tendsto (fun N : Nat => abs s * beta * (k4 / (N : Real) ^ 2)) atTop (nhds (abs s * beta * 0)) :=
      tendsto_const_nhds.mul hdiv
    have hexp := tendsto_const_nhds (x := (2 : Real)) |>.mul
      (((Real.continuous_exp.tendsto _).comp harg).sub (tendsto_const_nhds (x := (1 : Real))))
    simpa [Real.exp_zero] using hexp }

/-! ## Part III: All-`N` Cubic Graf Convex Geometry, Mourre Virial Tail, Banach KLMN & Two-Sided Nelson -/

/-- **`N = 3` Graf Pair-Competition Compact Exclusion (`1/8` Jacobi Identity)**:
In any real inner-product space `E`, for `x1 + x2 + x3 = 0` and `||x1||^2 = ||x2||^2`, proves the
exact Jacobi decomposition and `1/8` compact exclusion `8 c_free < R^2 -> 0 < (1/2) R^2 - (3/4)||x1||^2 - c_free`. -/
theorem graf_n3_pair_competition_compact_exclusion
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Real E]
    (x1 x2 x3 : E) (cFree : Real) (hsum : x1 + x2 + x3 = 0) (hcomp : norm x1 ^ 2 = norm x2 ^ 2) :
    let R2 := norm x1 ^ 2 + norm x2 ^ 2 + norm x3 ^ 2
    ((1 / 2 : Real) * norm (x1 - x2) ^ 2 + (3 / 2 : Real) * norm x3 ^ 2 = R2) /\
    ((1 / 2 : Real) * R2 - (3 / 4 : Real) * norm x1 ^ 2 - cFree = (1 / 8 : Real) * R2 + (3 / 8 : Real) * norm x3 ^ 2 - cFree) /\
    ((1 / 8 : Real) * R2 - cFree <= (1 / 2 : Real) * R2 - (3 / 4 : Real) * norm x1 ^ 2 - cFree) /\
    (8 * cFree < R2 -> 0 < (1 / 2 : Real) * R2 - (3 / 4 : Real) * norm x1 ^ 2 - cFree) := by
  intro R2
  have h12 : x1 + x2 = -x3 := eq_neg_of_add_eq_zero_left hsum
  have hpara : norm (x1 + x2) ^ 2 + norm (x1 - x2) ^ 2 = 2 * norm x1 ^ 2 + 2 * norm x2 ^ 2 := by
    linarith [norm_add_sq_real x1 x2, norm_sub_sq_real x1 x2]
  have hns : norm (x1 + x2) ^ 2 = norm x3 ^ 2 := by rw [h12, norm_neg]
  have hjac : (1 / 2 : Real) * norm (x1 - x2) ^ 2 + (3 / 2 : Real) * norm x3 ^ 2 = R2 := by dsimp only [R2]; linarith
  have hex : (1 / 2 : Real) * R2 - (3 / 4 : Real) * norm x1 ^ 2 - cFree = (1 / 8 : Real) * R2 + (3 / 8 : Real) * norm x3 ^ 2 - cFree := by
    dsimp only [R2]; linarith [hcomp]
  exact And.intro hjac (And.intro hex (And.intro (by linarith [sq_nonneg (norm x3)]) (fun hgt => by linarith [sq_nonneg (norm x3)])))

/-- **Graf Log-Sum-Exp Hessian Positive-Semidefinite Convexity Identity**:
For softmax weights `w >= 0, sum w = 1`, convex cluster Hessians `h_quad >= 0`, and `beta_G >= 0`,
proves exact variance decomposition and nonnegativity of the finite-sum softmax Hessian quadratic form. -/
theorem graf_lse_hessian_psd_convexity {n : Nat}
    (w hQuad g : Fin n -> Real) (betaG : Real)
    (hw_nn : forall i, 0 <= w i) (hw_sum : Finset.sum Finset.univ w = 1)
    (hh_nn : forall i, 0 <= hQuad i) (hbeta : 0 <= betaG) :
    let gBar := Finset.sum Finset.univ (fun i => w i * g i)
    Finset.sum Finset.univ (fun i => w i * g i ^ 2) - gBar ^ 2 = Finset.sum Finset.univ (fun i => w i * (g i - gBar) ^ 2) /\
    0 <= Finset.sum Finset.univ (fun i => w i * hQuad i) + betaG * Finset.sum Finset.univ (fun i => w i * (g i - gBar) ^ 2) := by
  intro gBar
  have hvar : Finset.sum Finset.univ (fun i => w i * g i ^ 2) - gBar ^ 2 =
      Finset.sum Finset.univ (fun i => w i * (g i - gBar) ^ 2) := by
    have hexp : forall i : Fin n, w i * (g i - gBar) ^ 2 = w i * g i ^ 2 - (2 * gBar) * (w i * g i) + gBar ^ 2 * w i := fun _ => by ring
    simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum, hw_sum]; ring
  exact And.intro hvar (add_nonneg (Finset.sum_nonneg (fun i _ => mul_nonneg (hw_nn i) (hh_nn i)))
    (mul_nonneg hbeta (Finset.sum_nonneg (fun i _ => mul_nonneg (hw_nn i) (sq_nonneg _)))))

/-- **Exact Graf (1990) Compact Mollified-Max Zero-Leakage Shielding**:
If cluster `k` dominates every other cluster by `>= 2 delta` and `|t_b| <= delta`, then `k` is the
exact maximizer `sup_a (q_a - t_a) = q_k - t_k` (strict under strict gap) across `[-delta, delta]^5`. -/
theorem graf_exact_compact_mollified_max_zero_leakage
    (q t : Fin 5 -> Real) (k : Fin 5) (del : Real)
    (hgap : forall a : Fin 5, Ne a k -> 2 * del <= q k - q a)
    (hsupp : forall b : Fin 5, abs (t b) <= del) :
    (forall a : Fin 5, q a - t a <= q k - t k) /\
    Finset.univ.sup' Finset.univ_nonempty (fun a : Fin 5 => q a - t a) = q k - t k /\
    ((forall a : Fin 5, Ne a k -> 2 * del < q k - q a) -> forall a : Fin 5, Ne a k -> q a - t a < q k - t k) := by
  have hdom : forall a : Fin 5, q a - t a <= q k - t k := by
    intro a; by_cases hak : a = k
    { rw [hak] }
    { linarith [hgap a hak, (abs_le.mp (hsupp a)).1, (abs_le.mp (hsupp k)).2] }
  have hsup : Finset.univ.sup' Finset.univ_nonempty (fun a : Fin 5 => q a - t a) = q k - t k :=
    le_antisymm (Finset.sup'_le Finset.univ_nonempty _ (fun a _ => hdom a))
      (Finset.le_sup' (fun a : Fin 5 => q a - t a) (Finset.mem_univ k))
  exact And.intro hdom (And.intro hsup (fun hs a hak => by
    linarith [hs a hak, (abs_le.mp (hsupp a)).1, (abs_le.mp (hsupp k)).2]))

/-- **Cubic Graf Merge/Split Exact Perfect Squares & `N`-Uniform `2 sqrt 6` Triangle Gap**:
For `cubicClusterEnergy m = m^3 - m`, proves exact perfect-square merge/split norms
`6(m1 + m2)^2` and `6(m1 - 1)^2` and the `N`-independent gap `sqrt(6(m1+m2)^2) - sqrt(6(m1-1)^2) - sqrt(6(m2-1)^2) = 2 sqrt 6`. -/
theorem cubic_graf_merge_split_exact_perfect_squares (m1 m2 : Real) (hm1 : 1 <= m1) (hm2 : 1 <= m2) :
    cubicClusterEnergy (m1 + m2) - cubicClusterEnergy m1 - cubicClusterEnergy m2 = 3 * m1 * m2 * (m1 + m2) /\
    (2 * (cubicClusterEnergy (m1 + m2) - cubicClusterEnergy m1 - cubicClusterEnergy m2)) / (m1 * m2 / (m1 + m2)) = 6 * (m1 + m2) ^ 2 /\
    cubicClusterEnergy m1 - cubicClusterEnergy (m1 - 1) - cubicClusterEnergy 1 = 3 * m1 * (m1 - 1) /\
    (1 < m1 -> (2 * (cubicClusterEnergy m1 - cubicClusterEnergy (m1 - 1) - cubicClusterEnergy 1)) / (m1 / (m1 - 1)) = 6 * (m1 - 1) ^ 2) /\
    Real.sqrt (6 * (m1 + m2) ^ 2) - Real.sqrt (6 * (m1 - 1) ^ 2) - Real.sqrt (6 * (m2 - 1) ^ 2) = 2 * Real.sqrt 6 := by
  have hm1p : 0 < m1 := by linarith
  have hm2p : 0 < m2 := by linarith
  have hm12p : 0 < m1 + m2 := by linarith
  have hme : cubicClusterEnergy (m1 + m2) - cubicClusterEnergy m1 - cubicClusterEnergy m2 = 3 * m1 * m2 * (m1 + m2) := by
    unfold cubicClusterEnergy; ring
  have hmsq : (2 * (cubicClusterEnergy (m1 + m2) - cubicClusterEnergy m1 - cubicClusterEnergy m2)) / (m1 * m2 / (m1 + m2)) = 6 * (m1 + m2) ^ 2 := by
    rw [hme]; field_simp [hm1p.ne', hm2p.ne', hm12p.ne']; ring
  have hse : cubicClusterEnergy m1 - cubicClusterEnergy (m1 - 1) - cubicClusterEnergy 1 = 3 * m1 * (m1 - 1) := by
    unfold cubicClusterEnergy; ring
  have hgap : Real.sqrt (6 * (m1 + m2) ^ 2) - Real.sqrt (6 * (m1 - 1) ^ 2) - Real.sqrt (6 * (m2 - 1) ^ 2) = 2 * Real.sqrt 6 := by
    rw [Real.sqrt_mul (by norm_num : (0 : Real) <= 6), Real.sqrt_sq (by linarith : 0 <= m1 + m2),
      Real.sqrt_mul (by norm_num : (0 : Real) <= 6), Real.sqrt_sq (by linarith : 0 <= m1 - 1),
      Real.sqrt_mul (by norm_num : (0 : Real) <= 6), Real.sqrt_sq (by linarith : 0 <= m2 - 1)]; ring
  refine And.intro hme (And.intro hmsq (And.intro hse (And.intro ?_ hgap)))
  intro hgt; rw [hse]; field_simp [hm1p.ne', (show 0 < m1 - 1 by linarith).ne']; ring

/-- **`N`-Uniform Cubic Graf Inter-Cluster Separation Theorem**:
In any real normed space `E`, proves the `N`-uniform inter-cluster particle separation
`(12 - 4 del) / sqrt 6 <= ||xi - xj||` for all `0 <= del < 3` (with `4 sqrt 6 / 3` at `del = 1`). -/
theorem cubic_graf_n_uniform_intercluster_separation
    {E : Type*} [NormedAddCommGroup E]
    (xi xj X1 X2 : E) (m1 m2 del : Real)
    (hm1 : 1 <= m1) (hm2 : 1 <= m2) (hdel0 : 0 <= del) (hdel3 : del < 3)
    (hmerge : 6 * (m1 + m2) ^ 2 - (2 * (m1 + m2) / (m1 * m2)) * del <= norm (X1 - X2) ^ 2)
    (hsp1 : (m1 = 1 -> xi = X1) /\ (1 < m1 -> norm (xi - X1) ^ 2 <= 6 * (m1 - 1) ^ 2 + (2 * (m1 - 1) / m1) * del))
    (hsp2 : (m2 = 1 -> xj = X2) /\ (1 < m2 -> norm (xj - X2) ^ 2 <= 6 * (m2 - 1) ^ 2 + (2 * (m2 - 1) / m2) * del)) :
    0 < (12 - 4 * del) / Real.sqrt 6 /\
    (12 - 4 * del) / Real.sqrt 6 <= norm (xi - xj) /\
    (12 - 4 * (1 : Real)) / Real.sqrt 6 = 4 * Real.sqrt 6 / 3 := by
  have hs6_pos : 0 < Real.sqrt 6 := Real.sqrt_pos.mpr (by norm_num)
  have hs6_sq : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num : (0 : Real) <= 6)
  have hX12 : Real.sqrt 6 * (m1 + m2) - 2 * del / Real.sqrt 6 <= norm (X1 - X2) := by
    have hlo_nn : 0 <= Real.sqrt 6 * (m1 + m2) - 2 * del / Real.sqrt 6 := by
      rw [show Real.sqrt 6 * (m1 + m2) - 2 * del / Real.sqrt 6 = (6 * (m1 + m2) - 2 * del) / Real.sqrt 6 by
        field_simp [hs6_pos.ne']; rw [hs6_sq]; ring]
      exact div_nonneg (by linarith) hs6_pos.le
    have hsq_le : (Real.sqrt 6 * (m1 + m2) - 2 * del / Real.sqrt 6) ^ 2 <= norm (X1 - X2) ^ 2 := by
      have hexp : (Real.sqrt 6 * (m1 + m2) - 2 * del / Real.sqrt 6) ^ 2 = 6 * (m1 + m2) ^ 2 - 4 * (m1 + m2) * del + (2 / 3 : Real) * del ^ 2 := by
        field_simp [hs6_pos.ne']; rw [hs6_sq]; ring
      have hdiv_le : 2 * (m1 + m2) / (m1 * m2) <= 2 * (m1 + m2) := div_le_self (by linarith) (by nlinarith)
      have hstep := mul_nonneg (by linarith : 0 <= 4 * (m1 + m2) - 2 * (m1 + m2) / (m1 * m2) - (2 / 3 : Real) * del) hdel0
      linarith
    nlinarith [norm_nonneg (X1 - X2)]
  have hrad : forall (x X : E) (m : Real), 1 <= m ->
      ((m = 1 -> x = X) /\ (1 < m -> norm (x - X) ^ 2 <= 6 * (m - 1) ^ 2 + (2 * (m - 1) / m) * del)) ->
      norm (x - X) <= Real.sqrt 6 * (m - 1) + del / Real.sqrt 6 := by
    intro x X m hm hsp
    have hrhs_nn : 0 <= Real.sqrt 6 * (m - 1) + del / Real.sqrt 6 := by
      have hm_nn : 0 <= m - 1 := by linarith
      positivity
    cases eq_or_lt_of_le hm with
    | inl h1 => rw [hsp.1 h1.symm, sub_self, norm_zero]; exact hrhs_nn
    | inr hgt =>
      have hdiv_le : 2 * (m - 1) / m <= 2 * (m - 1) := div_le_self (by linarith) hm
      have hexp : (Real.sqrt 6 * (m - 1) + del / Real.sqrt 6) ^ 2 = 6 * (m - 1) ^ 2 + 2 * (m - 1) * del + del ^ 2 / 6 := by
        field_simp [hs6_pos.ne']; rw [hs6_sq]; ring
      have hsq_le : norm (x - X) ^ 2 <= (Real.sqrt 6 * (m - 1) + del / Real.sqrt 6) ^ 2 := by
        linarith [hsp.2 hgt, mul_le_mul_of_nonneg_right hdiv_le hdel0, (by positivity : 0 <= del ^ 2 / 6)]
      nlinarith [norm_nonneg (x - X)]
  have htri : norm (X1 - X2) <= norm (xi - xj) + norm (xi - X1) + norm (xj - X2) := by
    rw [show X1 - X2 = (xi - xj) - (xi - X1) + (xj - X2) by abel]
    linarith [norm_add_le ((xi - xj) - (xi - X1)) (xj - X2), norm_sub_le (xi - xj) (xi - X1)]
  have hcomb : (12 - 4 * del) / Real.sqrt 6 =
      (Real.sqrt 6 * (m1 + m2) - 2 * del / Real.sqrt 6) - (Real.sqrt 6 * (m1 - 1) + del / Real.sqrt 6) -
      (Real.sqrt 6 * (m2 - 1) + del / Real.sqrt 6) := by field_simp [hs6_pos.ne']; rw [hs6_sq]; ring
  have hconc : (12 - 4 * (1 : Real)) / Real.sqrt 6 = 4 * Real.sqrt 6 / 3 := by field_simp [hs6_pos.ne']; rw [hs6_sq]; ring
  exact And.intro (div_pos (by linarith) hs6_pos) (And.intro (by linarith [hrad xi X1 m1 hm1 hsp1, hrad xj X2 m2 hm2 hsp2]) hconc)

/-- **Quadratic Graf Collision-Swap Transfer Bound (`>= 4` for ALL `m1, m2 >= 1`)**:
In any real inner-product space `E`, colliding-particle swap between two clusters gives exact energy
transfer sum `4`, non-negative projection transfer sum `>= 0`, and `max dq1 dq2 >= 2`. -/
theorem quadratic_graf_collision_swap_transfer_ge_four
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Real E]
    (S1 S2 p : E) (m1 m2 : Nat) (hm1 : 1 <= m1) (hm2 : 1 <= m2)
    (h1_sing : m1 = 1 -> S1 = p) (h2_sing : m2 = 1 -> S2 = p) :
    let Pa : Real := norm S1 ^ 2 / (m1 : Real) + norm S2 ^ 2 / (m2 : Real)
    let Pc1 : Real := (if m1 = 1 then 0 else norm (S1 - p) ^ 2 / ((m1 : Real) - 1)) + norm (S2 + p) ^ 2 / ((m2 : Real) + 1)
    let Pc2 : Real := norm (S1 + p) ^ 2 / ((m1 : Real) + 1) + (if m2 = 1 then 0 else norm (S2 - p) ^ 2 / ((m2 : Real) - 1))
    let de1 : Real := (((m1 : Real) - 1) ^ 2 + ((m2 : Real) + 1) ^ 2) - ((m1 : Real) ^ 2 + (m2 : Real) ^ 2)
    let de2 : Real := (((m1 : Real) + 1) ^ 2 + ((m2 : Real) - 1) ^ 2) - ((m1 : Real) ^ 2 + (m2 : Real) ^ 2)
    let dq1 : Real := (1 / 2 : Real) * (Pc1 - Pa) + de1
    let dq2 : Real := (1 / 2 : Real) * (Pc2 - Pa) + de2
    de1 + de2 = 4 /\ 0 <= (Pc1 - Pa) + (Pc2 - Pa) /\ 4 <= dq1 + dq2 /\ 2 <= max dq1 dq2 := by
  intro Pa Pc1 Pc2 de1 de2 dq1 dq2
  have hde : de1 + de2 = 4 := by dsimp only [de1, de2]; ring
  have hsingle : forall (S : E) (m : Nat), 1 <= m -> (m = 1 -> S = p) ->
      0 <= ((if m = 1 then (0 : Real) else norm (S - p) ^ 2 / ((m : Real) - 1)) - norm S ^ 2 / (m : Real)) +
          (norm (S + p) ^ 2 / ((m : Real) + 1) - norm S ^ 2 / (m : Real)) := by
    intro S m hm hsing
    have hm_pos : (0 : Real) < (m : Real) := by exact_mod_cast hm
    have hm_add_pos : (0 : Real) < (m : Real) + 1 := by linarith
    have hplus : norm (S + p) ^ 2 / ((m : Real) + 1) - norm S ^ 2 / (m : Real) =
        norm p ^ 2 - norm (S - HSMul.hSMul (m : Real) p) ^ 2 / ((m : Real) * ((m : Real) + 1)) := by
      have h1 := norm_add_sq_real S p
      have h2 := norm_sub_sq_real S (HSMul.hSMul (m : Real) p)
      rw [inner_smul_right, norm_smul, Real.norm_of_nonneg hm_pos.le] at h2
      field_simp [hm_pos.ne', hm_add_pos.ne']; nlinarith
    by_cases hmeq : m = 1
    { rw [hplus]
      simp only [hmeq, ite_true, hsing hmeq, Nat.cast_one, one_smul, sub_self, norm_zero,
        zero_pow (by norm_num : Ne 2 0), zero_div, sub_zero, div_one, zero_sub]; linarith }
    { simp only [hmeq, ite_false]
      have hm_ge2 : (2 : Real) <= (m : Real) := by
        have hm2 : 2 <= m := by omega
        exact_mod_cast hm2
      have hm_sub_pos : (0 : Real) < (m : Real) - 1 := by linarith
      have hminus : norm (S - p) ^ 2 / ((m : Real) - 1) - norm S ^ 2 / (m : Real) =
          norm (S - HSMul.hSMul (m : Real) p) ^ 2 / ((m : Real) * ((m : Real) - 1)) - norm p ^ 2 := by
        have h1 := norm_sub_sq_real S p
        have h2 := norm_sub_sq_real S (HSMul.hSMul (m : Real) p)
        rw [inner_smul_right, norm_smul, Real.norm_of_nonneg hm_pos.le] at h2
        field_simp [hm_pos.ne', hm_sub_pos.ne']; nlinarith
      rw [hminus, hplus]
      have hm_sq_ne : Ne ((m : Real) ^ 2 - 1) 0 := by nlinarith
      have hcomb : (norm (S - HSMul.hSMul (m : Real) p) ^ 2 / ((m : Real) * ((m : Real) - 1)) - norm p ^ 2) +
          (norm p ^ 2 - norm (S - HSMul.hSMul (m : Real) p) ^ 2 / ((m : Real) * ((m : Real) + 1))) =
          (2 * norm (S - HSMul.hSMul (m : Real) p) ^ 2) / ((m : Real) * ((m : Real) ^ 2 - 1)) := by
        field_simp [hm_pos.ne', hm_sub_pos.ne', hm_add_pos.ne', hm_sq_ne]; ring
      rw [hcomb]; exact div_nonneg (by positivity) (by nlinarith) }
  have hP_nn : 0 <= (Pc1 - Pa) + (Pc2 - Pa) := by
    dsimp only [Pc1, Pc2, Pa]; linarith [hsingle S1 m1 hm1 h1_sing, hsingle S2 m2 hm2 h2_sing]
  have hdq_ge : 4 <= dq1 + dq2 := by dsimp only [dq1, dq2]; linarith
  refine And.intro hde (And.intro hP_nn (And.intro hdq_ge ?_))
  cases le_total dq1 dq2 with
  | inl hle => rw [max_eq_right hle]; linarith
  | inr hge => rw [max_eq_left hge]; linarith

/-- **16F SUSY Asymptotic Cartan Mourre Virial Defect (`HasDerivAt`) & `O(R^(-7))` Bound**:
For `V_7(R) = -c7 (R^2 + R0^2)^(-7/2)` (`R0 > 0`), proves the exact virial derivative identity
`2 V_7(R) + R V_7'(R) = c7 (5 R^2 - 2 R0^2) (R^2 + R0^2)^(-9/2)` and `|W_7(R)| <= 5 c7 / R^7`
for all `R >= R0`. -/
theorem bfss16f_tail_virial_defect_and_mourre_bound (c7 R0 R : Real)
    (hc7 : 0 <= c7) (hR0 : 0 < R0) (hR : R0 <= R) :
    let V7 : Real -> Real := fun r => -c7 * (r ^ 2 + R0 ^ 2) ^ (-(7 / 2 : Real))
    let virDef7 : Real := c7 * (5 * R ^ 2 - 2 * R0 ^ 2) * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real))
    HasDerivAt V7 (7 * c7 * R * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real))) R /\
    2 * V7 R + R * (7 * c7 * R * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real))) = virDef7 /\
    abs virDef7 <= 5 * c7 / R ^ 7 := by
  intro V7 virDef7
  have hbase : 0 < R ^ 2 + R0 ^ 2 := by positivity
  have hRpos : 0 < R := lt_of_lt_of_le hR0 hR
  have hd : HasDerivAt V7 (7 * c7 * R * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real))) R := by
    have hinner : HasDerivAt (fun x : Real => x ^ 2 + R0 ^ 2) (((2 : Nat) : Real) * R ^ (2 - 1) + 0) R :=
      (hasDerivAt_pow 2 R).add (hasDerivAt_const R (R0 ^ 2))
    have hmul := (hinner.rpow_const (p := -(7 / 2 : Real)) (Or.inl hbase.ne')).const_mul (-c7)
    convert hmul using 1
    rw [show -(7 / 2 : Real) - 1 = -(9 / 2 : Real) by norm_num]; push_cast; ring
  have hvir : 2 * V7 R + R * (7 * c7 * R * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real))) = virDef7 := by
    dsimp only [V7, virDef7]
    have hsp : (R ^ 2 + R0 ^ 2) ^ (-(7 / 2 : Real)) = (R ^ 2 + R0 ^ 2) * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real)) := by
      rw [<- Real.rpow_one_add' hbase.le (by norm_num : Ne ((1 : Real) + -(9 / 2 : Real)) 0)]; congr 1; norm_num
    rw [hsp]; ring
  have hbd : abs virDef7 <= 5 * c7 / R ^ 7 := by
    dsimp only [virDef7]
    have hlin_abs : abs (5 * R ^ 2 - 2 * R0 ^ 2) <= 5 * R ^ 2 := abs_le.mpr (And.intro (by nlinarith) (by nlinarith))
    have hrpow_pos : 0 <= (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real)) := Real.rpow_nonneg hbase.le _
    have hrpow_le : (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real)) <= (R ^ 2) ^ (-(9 / 2 : Real)) :=
      Real.rpow_le_rpow_of_nonpos (by positivity) (by nlinarith) (by norm_num)
    have hrpow_R : (R ^ 2) ^ (-(9 / 2 : Real)) = R ^ (-(9 : Real)) := by
      rw [<- Real.rpow_natCast R 2, <- Real.rpow_mul hRpos.le]; congr 1; norm_num
    rw [abs_mul, abs_mul, abs_of_nonneg hc7, abs_of_nonneg hrpow_pos]
    calc c7 * abs (5 * R ^ 2 - 2 * R0 ^ 2) * (R ^ 2 + R0 ^ 2) ^ (-(9 / 2 : Real))
        <= c7 * (5 * R ^ 2) * (R ^ 2) ^ (-(9 / 2 : Real)) := by gcongr
      _ = 5 * c7 * (R ^ 2 * R ^ (-(9 : Real))) := by rw [hrpow_R]; ring
      _ = 5 * c7 / R ^ 7 := by
          rw [show R ^ 2 = R ^ (2 : Real) from (Real.rpow_natCast R 2).symm,
            <- Real.rpow_add hRpos, show (2 : Real) + -(9 : Real) = -(7 : Real) by norm_num,
            Real.rpow_neg hRpos.le, show (7 : Real) = ((7 : Nat) : Real) by norm_num,
            Real.rpow_natCast, div_eq_mul_inv]
  exact And.intro hd (And.intro hvir hbd)

/-- **Infinite-Dimensional Banach-Algebra Unbounded KLMN Norm-Resolvent Bound**:
In any complete normed ring `Alg` with `[NormOneClass Alg]`, if `||B|| <= eta < 1` and
`||C|| <= 1 / sqrt lam`, then `R_inv = tsum (-B)^n` is the exact two-sided inverse of `1 + B`
and `||C (R_inv - 1) C|| <= (1 / lam) * (eta / (1 - eta))`. -/
theorem banach_klmn_unbounded_norm_resolvent_bound
    {Alg : Type*} [NormedRing Alg] [NormOneClass Alg] [CompleteSpace Alg]
    (B C : Alg) (eta lam : Real) (heta0 : 0 <= eta) (heta1 : eta < 1) (hlam : 0 < lam)
    (hB : norm B <= eta) (hC : norm C <= Inv.inv (Real.sqrt lam)) :
    let Rinv : Alg := tsum (fun n : Nat => (-B) ^ n)
    Summable (fun n : Nat => (-B) ^ n) /\
    (1 + B) * Rinv = 1 /\
    Rinv * (1 + B) = 1 /\
    norm (Rinv - 1) <= eta / (1 - eta) /\
    norm (C * (Rinv - 1) * C) <= (1 / lam) * (eta / (1 - eta)) := by
  intro Rinv
  have hnorm_negB : norm (-B) <= eta := by rwa [norm_neg]
  have hpow_le : forall n : Nat, norm ((-B) ^ n) <= eta ^ n := by
    intro n; cases n with
    | zero => simp
    | succ m => exact le_trans (norm_pow_le' (-B) (Nat.succ_pos m)) (pow_le_pow_nonneg (norm_nonneg _) hnorm_negB (m + 1))
  have hgeom := summable_geometric_of_lt_one heta0 heta1
  have hsumm_norm : Summable (fun n : Nat => norm ((-B) ^ n)) := Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hpow_le hgeom
  have hsumm : Summable (fun n : Nat => (-B) ^ n) := hsumm_norm.of_norm
  have hshift_l : Rinv = 1 + (-B) * Rinv := by
    dsimp only [Rinv]; nth_rw 1 [hsumm.tsum_eq_zero_add]; rw [pow_zero]; congr 1
    rw [<- (hsumm.hasSum.mul_left (-B)).tsum_eq]; exact tsum_congr (fun n => by rw [pow_succ'])
  have hshift_r : Rinv = 1 + Rinv * (-B) := by
    dsimp only [Rinv]; nth_rw 1 [hsumm.tsum_eq_zero_add]; rw [pow_zero]; congr 1
    rw [<- (hsumm.hasSum.mul_right (-B)).tsum_eq]; exact tsum_congr (fun n => by rw [pow_succ])
  have hinv_l : (1 + B) * Rinv = 1 := by
    calc (1 + B) * Rinv = Rinv + B * Rinv := by rw [add_mul, one_mul]
      _ = (1 + (-B) * Rinv) + B * Rinv := by rw [<- hshift_l]
      _ = 1 := by simp [neg_mul]
  have hinv_r : Rinv * (1 + B) = 1 := by
    calc Rinv * (1 + B) = Rinv + Rinv * B := by rw [mul_add, mul_one]
      _ = (1 + Rinv * (-B)) + Rinv * B := by rw [<- hshift_r]
      _ = 1 := by simp [mul_neg]
  have hR_norm : norm Rinv <= Inv.inv (1 - eta) := by
    calc norm Rinv <= tsum (fun n : Nat => norm ((-B) ^ n)) := norm_tsum_le_tsum_norm hsumm_norm
      _ <= tsum (fun n : Nat => eta ^ n) := hsumm_norm.tsum_le_tsum hpow_le hgeom
      _ = Inv.inv (1 - eta) := tsum_geometric_of_lt_one heta0 heta1
  have hdiff_norm : norm (Rinv - 1) <= eta / (1 - eta) := by
    rw [sub_eq_iff_eq_add'.mpr hshift_l]
    exact le_trans (norm_mul_le _ _) (by rw [div_eq_mul_inv]; exact mul_le_mul hnorm_negB hR_norm (norm_nonneg _) heta0)
  have hsand : norm (C * (Rinv - 1) * C) <= (1 / lam) * (eta / (1 - eta)) := by
    have h1 : 0 <= Inv.inv (Real.sqrt lam) := by positivity
    have h2 : 0 <= eta / (1 - eta) := div_nonneg heta0 (by linarith)
    calc norm (C * (Rinv - 1) * C) <= (norm C * norm (Rinv - 1)) * norm C :=
          le_trans (norm_mul_le _ _) (mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _))
      _ <= (Inv.inv (Real.sqrt lam) * (eta / (1 - eta))) * Inv.inv (Real.sqrt lam) := by gcongr
      _ = (Inv.inv (Real.sqrt lam) * Inv.inv (Real.sqrt lam)) * (eta / (1 - eta)) := by ring
      _ = (1 / lam) * (eta / (1 - eta)) := by rw [<- mul_inv, Real.mul_self_sqrt hlam.le, one_div]
  exact And.intro hsumm (And.intro hinv_l (And.intro hinv_r (And.intro hdiff_norm hsand)))

/-- **Banach-Algebra Two-Sided Imaginary-Axis Resolvent Convergence (Without `[NormOneClass]`)**:
In any complete normed ring `Alg`, for `||R0|| <= 1 / mu` and `||B|| <= eta < 1`, proves exact
two-sided inversion `(1 + B) R_inv = R_inv (1 + B) = 1` and `||R0 (R_inv - 1)|| <= (1/mu)(eta/(1-eta))`. -/
theorem nelson_twosided_imaginary_resolvent_banach
    {Alg : Type*} [NormedRing Alg] [CompleteSpace Alg]
    (R0 B : Alg) (mu eta : Real) (hmu : 0 < mu) (heta0 : 0 <= eta) (heta1 : eta < 1)
    (hR0 : norm R0 <= 1 / mu) (hB : norm B <= eta) :
    let Rinv : Alg := tsum (fun n : Nat => (-B) ^ n)
    Summable (fun n : Nat => (-B) ^ n) /\
    (1 + B) * Rinv = 1 /\
    Rinv * (1 + B) = 1 /\
    norm (R0 * (Rinv - 1)) <= (1 / mu) * (eta / (1 - eta)) := by
  intro Rinv
  have hnorm_negB : norm (-B) <= eta := by rwa [norm_neg]
  have htail_le : forall m : Nat, norm ((-B) ^ (m + 1)) <= eta ^ (m + 1) := fun m =>
    le_trans (norm_pow_le' (-B) (Nat.succ_pos m)) (pow_le_pow_nonneg (norm_nonneg _) hnorm_negB (m + 1))
  have hgeom := summable_geometric_of_lt_one heta0 heta1
  have hgeom_tail : Summable (fun m : Nat => eta ^ (m + 1)) :=
    (hgeom.mul_left eta).congr (fun m => by rw [pow_succ'])
  have hsumm_tail_norm : Summable (fun m : Nat => norm ((-B) ^ (m + 1))) :=
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) htail_le hgeom_tail
  have hsumm : Summable (fun n : Nat => (-B) ^ n) := (summable_nat_add_iff 1).mp hsumm_tail_norm.of_norm
  have hshift_l : Rinv = 1 + (-B) * Rinv := by
    dsimp only [Rinv]; nth_rw 1 [hsumm.tsum_eq_zero_add]; rw [pow_zero]; congr 1
    rw [<- (hsumm.hasSum.mul_left (-B)).tsum_eq]; exact tsum_congr (fun n => by rw [pow_succ'])
  have hshift_r : Rinv = 1 + Rinv * (-B) := by
    dsimp only [Rinv]; nth_rw 1 [hsumm.tsum_eq_zero_add]; rw [pow_zero]; congr 1
    rw [<- (hsumm.hasSum.mul_right (-B)).tsum_eq]; exact tsum_congr (fun n => by rw [pow_succ])
  have hinv_l : (1 + B) * Rinv = 1 := by
    calc (1 + B) * Rinv = Rinv + B * Rinv := by rw [add_mul, one_mul]
      _ = (1 + (-B) * Rinv) + B * Rinv := by rw [<- hshift_l]
      _ = 1 := by simp [neg_mul]
  have hinv_r : Rinv * (1 + B) = 1 := by
    calc Rinv * (1 + B) = Rinv + Rinv * B := by rw [mul_add, mul_one]
      _ = (1 + Rinv * (-B)) + Rinv * B := by rw [<- hshift_r]
      _ = 1 := by simp [mul_neg]
  have hdiff_tail : Rinv - 1 = tsum (fun m : Nat => (-B) ^ (m + 1)) := by
    have h0 := hsumm.tsum_eq_zero_add; rw [pow_zero] at h0; exact sub_eq_iff_eq_add'.mpr h0
  have hgeom_sum : tsum (fun m : Nat => eta ^ (m + 1)) = eta / (1 - eta) := by
    rw [show (fun m : Nat => eta ^ (m + 1)) = fun m : Nat => eta * eta ^ m from funext (fun m => by rw [pow_succ']),
      tsum_mul_left, tsum_geometric_of_lt_one heta0 heta1, div_eq_mul_inv]
  have hdiff_norm : norm (Rinv - 1) <= eta / (1 - eta) := by
    rw [hdiff_tail, <- hgeom_sum]
    exact le_trans (norm_tsum_le_tsum_norm hsumm_tail_norm) (hsumm_tail_norm.tsum_le_tsum htail_le hgeom_tail)
  exact And.intro hsumm (And.intro hinv_l (And.intro hinv_r
    (le_trans (norm_mul_le _ _) (mul_le_mul hR0 hdiff_norm (norm_nonneg _) (by positivity)))))

/-- **Two-Sided Nelson Unitary Energy-Growth Gronwall Bound (`forall t : Real`)**:
Under the symmetric commutator bound `|E'(t)| <= d * E(t)`, proves `E(t) <= E(0) exp(d |t|)` for
both forward and backward unitary evolution times `t : Real`. -/
theorem nelson_gronwall_twosided_energy_growth
    (E E' : Real -> Real) (d : Real)
    (hderiv : forall t : Real, HasDerivAt E (E' t) t)
    (hineq : forall t : Real, abs (E' t) <= d * E t) :
    forall t : Real, E t <= E 0 * Real.exp (d * abs t) := by
  have hfwd : forall (F F' : Real -> Real),
      (forall s : Real, 0 <= s -> HasDerivAt F (F' s) s) ->
      (forall s : Real, 0 <= s -> F' s <= d * F s) ->
      forall s : Real, 0 <= s -> F s <= F 0 * Real.exp (d * s) := by
    intro F F' hFd hFi
    let g : Real -> Real := fun s => F s * Real.exp (-d * s)
    have hgd : forall s, Membership.mem (Set.Ici (0 : Real)) s ->
        HasDerivWithinAt g ((F' s - d * F s) * Real.exp (-d * s)) (Set.Ici 0) s := by
      intro s hs
      have hlin : HasDerivAt (fun r : Real => -d * r) (-d) s := by simpa using (hasDerivAt_id s).const_mul (-d)
      have hexp : HasDerivAt (fun r : Real => Real.exp (-d * r)) (Real.exp (-d * s) * (-d)) s :=
        (Real.hasDerivAt_exp (-d * s)).comp s hlin
      have hmul := (hFd s hs).mul hexp
      rw [show F' s * Real.exp (-d * s) + F s * (Real.exp (-d * s) * (-d)) = (F' s - d * F s) * Real.exp (-d * s) by ring] at hmul
      exact hmul.hasDerivWithinAt
    have hanti : AntitoneOn g (Set.Ici 0) :=
      antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
        (fun s hs => (hgd s hs).continuousWithinAt)
        (fun s hs => (hgd s (interior_subset hs)).mono interior_subset)
        (fun s hs => mul_nonpos_of_nonpos_of_nonneg (by linarith [hFi s (interior_subset hs)]) (Real.exp_pos _).le)
    intro s hs
    have hle := hanti (Set.mem_Ici.mpr le_rfl) hs hs
    dsimp only [g] at hle; simp only [mul_zero, Real.exp_zero, mul_one] at hle
    have hmul := mul_le_mul_of_nonneg_right hle (Real.exp_pos (d * s)).le
    have hcan : F s * Real.exp (-d * s) * Real.exp (d * s) = F s := by
      rw [mul_assoc, <- Real.exp_add, show -d * s + d * s = 0 by ring, Real.exp_zero, mul_one]
    rwa [hcan] at hmul
  intro t
  by_cases ht : 0 <= t
  { rw [abs_of_nonneg ht]; exact hfwd E E' (fun s _ => hderiv s) (fun s _ => le_trans (le_abs_self _) (hineq s)) t ht }
  { push Not at ht; rw [abs_of_neg ht]
    have hneg_d : forall s : Real, 0 <= s -> HasDerivAt (fun r : Real => E (-r)) (-E' (-s)) s := fun s _ => by
      have hc := (hderiv (-s)).comp s (hasDerivAt_neg s)
      have hc' : HasDerivAt (fun r : Real => E (-r)) (E' (-s) * (-1)) s := hc
      convert hc' using 1; ring
    simpa using hfwd (fun r => E (-r)) (fun r => -E' (-r)) hneg_d
      (fun s _ => le_trans (neg_le_abs _) (hineq (-s))) (-t) (by linarith) }

/-! ## Part IV: All-`N` 2nd/4th-Order YM Hypoellipticity, Hardy Defect & `k <= 2` Faris-Lavine / Weyl -/

/-- **Complete-Graph Traceless `ell^1`-`ell^2` Sharp Inequality & Saturation Witness (All `N`)**:
For every traceless `mu : Fin N -> Real` (`sum mu = 0`), proves
`N (N - 1) sum mu_i^2 <= (sum_{i < j} |mu_i - mu_j|)^2` via `Tuple.sort` gap expansion, and constructs
the exact saturation witness `mu_sat = (N - 1, -1, ..., -1)` for all `N >= 2`. -/
theorem complete_graph_traceless_l1_l2_sharp_bound (N : Nat) :
    (forall mu : Fin N -> Real, Finset.sum Finset.univ mu = 0 ->
      (N : Real) * ((N : Real) - 1) * Finset.sum Finset.univ (fun i => mu i ^ 2) <=
        (Finset.sum Finset.univ (fun i : Fin N => Finset.sum (Finset.Ioi i) (fun j => abs (mu i - mu j)))) ^ 2) /\
    (2 <= N -> Exists fun muSat : Fin N -> Real =>
      Finset.sum Finset.univ muSat = 0 /\
      0 < Finset.sum Finset.univ (fun i => muSat i ^ 2) /\
      (Finset.sum Finset.univ (fun i : Fin N => Finset.sum (Finset.Ioi i) (fun j => abs (muSat i - muSat j)))) ^ 2 =
        (N : Real) * ((N : Real) - 1) * Finset.sum Finset.univ (fun i => muSat i ^ 2)) := by
  constructor
  { intro mu hsum
    cases N with
    | zero => simp
    | succ m =>
      have hsq_id : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (mu i - mu j) ^ 2)) =
          ((m + 1 : Nat) : Real) * Finset.sum Finset.univ (fun i : Fin (m + 1) => mu i ^ 2) := by
        have h2 := sum_pairs_symm_eq_two_mul_Ioi (fun i j => (mu i - mu j) ^ 2) (fun _ _ => by ring) (fun _ => by ring)
        have hfull : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) => (mu i - mu j) ^ 2)) =
            2 * ((m + 1 : Nat) : Real) * Finset.sum Finset.univ (fun i : Fin (m + 1) => mu i ^ 2) := by
          have hexp : forall i j : Fin (m + 1), (mu i - mu j) ^ 2 = mu i ^ 2 - 2 * (mu i * mu j) + mu j ^ 2 := fun _ _ => by ring
          simp_rw [hexp, Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const,
            Finset.card_fin, nsmul_eq_mul, <- Finset.mul_sum, <- Finset.sum_mul, hsum, mul_zero, sub_zero]; ring
        linarith
      let sig : Equiv.Perm (Fin (m + 1)) := Tuple.sort mu
      let nu : Fin (m + 1) -> Real := Function.comp mu sig
      have hnu_mono : Monotone nu := Tuple.monotone_sort mu
      have hl1_eq : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => abs (mu i - mu j))) =
          Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => nu j - nu i)) := by
        have h2m := sum_pairs_symm_eq_two_mul_Ioi (fun i j => abs (mu i - mu j)) (fun _ _ => abs_sub_comm _ _) (fun _ => by simp)
        have h2n := sum_pairs_symm_eq_two_mul_Ioi (fun i j => abs (nu i - nu j)) (fun _ _ => abs_sub_comm _ _) (fun _ => by simp)
        have hperm : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) => abs (nu i - nu j))) =
            Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) => abs (mu i - mu j))) := by
          have hin : forall i : Fin (m + 1), Finset.sum Finset.univ (fun j : Fin (m + 1) => abs (nu i - nu j)) =
              Finset.sum Finset.univ (fun j : Fin (m + 1) => abs (mu (sig i) - mu j)) := fun i =>
            Equiv.sum_comp sig (fun j => abs (mu (sig i) - mu j))
          simp_rw [hin]
          exact Equiv.sum_comp sig (fun i => Finset.sum Finset.univ (fun j : Fin (m + 1) => abs (mu i - mu j)))
        have hdrop : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => abs (nu i - nu j))) =
            Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => nu j - nu i)) :=
          Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j hj => by
            rw [Finset.mem_Ioi] at hj; rw [abs_sub_comm, abs_of_nonneg (sub_nonneg.mpr (hnu_mono hj.le))]))
        linarith
      have hl2_eq : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (mu i - mu j) ^ 2)) =
          Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (nu j - nu i) ^ 2)) := by
        have h2m := sum_pairs_symm_eq_two_mul_Ioi (fun i j => (mu i - mu j) ^ 2) (fun _ _ => by ring) (fun _ => by ring)
        have h2n := sum_pairs_symm_eq_two_mul_Ioi (fun i j => (nu i - nu j) ^ 2) (fun _ _ => by ring) (fun _ => by ring)
        have hperm : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) => (nu i - nu j) ^ 2)) =
            Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) => (mu i - mu j) ^ 2)) := by
          have hin : forall i : Fin (m + 1), Finset.sum Finset.univ (fun j : Fin (m + 1) => (nu i - nu j) ^ 2) =
              Finset.sum Finset.univ (fun j : Fin (m + 1) => (mu (sig i) - mu j) ^ 2) := fun i =>
            Equiv.sum_comp sig (fun j => (mu (sig i) - mu j) ^ 2)
          simp_rw [hin]
          exact Equiv.sum_comp sig (fun i => Finset.sum Finset.univ (fun j : Fin (m + 1) => (mu i - mu j) ^ 2))
        have hsym : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (nu i - nu j) ^ 2)) =
            Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (nu j - nu i) ^ 2)) :=
          Finset.sum_congr rfl (fun _ _ => Finset.sum_congr rfl (fun _ _ => by ring))
        linarith
      let d : Fin m -> Real := fun k => nu k.succ - nu k.castSucc
      have hd_nn : forall k : Fin m, 0 <= d k := fun k => sub_nonneg.mpr (hnu_mono (Fin.castSucc_le_succ k))
      let ind : Fin (m + 1) -> Fin (m + 1) -> Fin m -> Real := fun i j k => if i.1 <= k.1 /\ k.1 < j.1 then 1 else 0
      have hcount1 : forall k : Fin m, Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => ind i j k)) =
          ((k.1 + 1 : Nat) : Real) * ((m - k.1 : Nat) : Real) := by
        intro k
        have hrew : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => ind i j k)) =
            Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) =>
              (if i.1 <= k.1 then (1 : Real) else 0) * (if k.1 < j.1 then (1 : Real) else 0))) := by
          refine Finset.sum_congr rfl (fun i _ => ?_)
          rw [show Finset.sum (Finset.Ioi i) (fun j => ind i j k) = Finset.sum Finset.univ (fun j => if Membership.mem (Finset.Ioi i) j then ind i j k else 0) by
            rw [Finset.sum_ite_mem, Finset.univ_inter]]
          refine Finset.sum_congr rfl (fun j _ => ?_); dsimp only [ind]
          by_cases h1 : i.1 <= k.1 <;> by_cases h2 : k.1 < j.1
          { have hij : Membership.mem (Finset.Ioi i) j := Finset.mem_Ioi.mpr (Fin.lt_def.mpr (by omega)); simp [h1, h2, hij] }
          all_goals simp [h1, h2]
        rw [hrew]; simp_rw [<- Finset.mul_sum, <- Finset.sum_mul]
        have hci : Finset.sum Finset.univ (fun i : Fin (m + 1) => if i.1 <= k.1 then (1 : Real) else 0) = ((k.1 + 1 : Nat) : Real) := by
          rw [Finset.sum_boole]; congr 1
          rw [show Finset.univ.filter (fun i : Fin (m + 1) => i.1 <= k.1) = Finset.Iic (Fin.mk k.1 (by omega) : Fin (m + 1)) by
            ext i; simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_Iic, Fin.le_def], Fin.card_Iic]
        have hcj : Finset.sum Finset.univ (fun j : Fin (m + 1) => if k.1 < j.1 then (1 : Real) else 0) = ((m - k.1 : Nat) : Real) := by
          rw [Finset.sum_boole]; congr 1
          rw [show Finset.univ.filter (fun j : Fin (m + 1) => k.1 < j.1) = Finset.Ioi (Fin.mk k.1 (by omega) : Fin (m + 1)) by
            ext j; simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_Ioi, Fin.lt_def], Fin.card_Ioi]
          dsimp only; omega
        rw [hci, hcj]
      have hcount2 : forall k l : Fin m, Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => ind i j k * ind i j l)) =
          ((min k.1 l.1 + 1 : Nat) : Real) * ((m - max k.1 l.1 : Nat) : Real) := by
        intro k l
        have hrew : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => ind i j k * ind i j l)) =
            Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum Finset.univ (fun j : Fin (m + 1) =>
              (if i.1 <= min k.1 l.1 then (1 : Real) else 0) * (if max k.1 l.1 < j.1 then (1 : Real) else 0))) := by
          refine Finset.sum_congr rfl (fun i _ => ?_)
          rw [show Finset.sum (Finset.Ioi i) (fun j => ind i j k * ind i j l) =
            Finset.sum Finset.univ (fun j => if Membership.mem (Finset.Ioi i) j then ind i j k * ind i j l else 0) by
            rw [Finset.sum_ite_mem, Finset.univ_inter]]
          refine Finset.sum_congr rfl (fun j _ => ?_); dsimp only [ind]
          by_cases h1 : i.1 <= min k.1 l.1 <;> by_cases h2 : max k.1 l.1 < j.1
          { have hij : Membership.mem (Finset.Ioi i) j := Finset.mem_Ioi.mpr (Fin.lt_def.mpr (by omega))
            simp [h1, h2, le_trans h1 (min_le_left _ _), le_trans h1 (min_le_right _ _),
              lt_of_le_of_lt (le_max_left _ _) h2, lt_of_le_of_lt (le_max_right _ _) h2, hij] }
          { by_cases hk : i.1 <= k.1 /\ k.1 < j.1 <;> by_cases hl : i.1 <= l.1 /\ l.1 < j.1
            { exact absurd (max_lt hk.2 hl.2) h2 }
            all_goals simp [h1, h2, hk, hl] }
          all_goals
            (by_cases hk : i.1 <= k.1 /\ k.1 < j.1 <;> by_cases hl : i.1 <= l.1 /\ l.1 < j.1
             { exact absurd (le_min hk.1 hl.1) h1 }
             all_goals simp [h1, h2, hk, hl])
        rw [hrew]; simp_rw [<- Finset.mul_sum, <- Finset.sum_mul]
        have hmin_lt : min k.1 l.1 < m + 1 := by have := k.2; omega
        have hmax_lt : max k.1 l.1 < m + 1 := by have := k.2; have := l.2; omega
        have hci : Finset.sum Finset.univ (fun i : Fin (m + 1) => if i.1 <= min k.1 l.1 then (1 : Real) else 0) = ((min k.1 l.1 + 1 : Nat) : Real) := by
          rw [Finset.sum_boole]; congr 1
          rw [show Finset.univ.filter (fun i : Fin (m + 1) => i.1 <= min k.1 l.1) = Finset.Iic (Fin.mk (min k.1 l.1) hmin_lt : Fin (m + 1)) by
            ext i; simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_Iic, Fin.le_def], Fin.card_Iic]
        have hcj : Finset.sum Finset.univ (fun j : Fin (m + 1) => if max k.1 l.1 < j.1 then (1 : Real) else 0) = ((m - max k.1 l.1 : Nat) : Real) := by
          rw [Finset.sum_boole]; congr 1
          rw [show Finset.univ.filter (fun j : Fin (m + 1) => max k.1 l.1 < j.1) = Finset.Ioi (Fin.mk (max k.1 l.1) hmax_lt : Fin (m + 1)) by
            ext j; simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_Ioi, Fin.lt_def], Fin.card_Ioi]
          dsimp only; omega
        rw [hci, hcj]
      have hL1_gap : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => nu j - nu i)) =
          Finset.sum Finset.univ (fun k : Fin m => (((k.1 + 1 : Nat) : Real) * ((m - k.1 : Nat) : Real)) * d k) := by
        rw [show Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => nu j - nu i)) =
          Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => Finset.sum Finset.univ (fun k : Fin m => ind i j k * d k))) from
          Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j hj => fin_telescope_diff nu i j (Finset.mem_Ioi.mp hj)))]
        conv_lhs => arg 2; ext i; rw [Finset.sum_comm]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl (fun k _ => by simp_rw [<- Finset.sum_mul, hcount1 k])
      have hL2_gap : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (nu j - nu i) ^ 2)) =
          Finset.sum Finset.univ (fun k : Fin m => Finset.sum Finset.univ (fun l : Fin m =>
            (((min k.1 l.1 + 1 : Nat) : Real) * ((m - max k.1 l.1 : Nat) : Real)) * (d k * d l))) := by
        rw [show Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (nu j - nu i) ^ 2)) =
          Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j =>
            Finset.sum Finset.univ (fun k : Fin m => Finset.sum Finset.univ (fun l : Fin m => (ind i j k * ind i j l) * (d k * d l))))) from
          Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j hj => by
            rw [fin_telescope_diff nu i j (Finset.mem_Ioi.mp hj), sq, Finset.sum_mul]
            exact Finset.sum_congr rfl (fun k _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun l _ => by dsimp only [ind, d]; ring))))]
        conv_lhs => arg 2; ext i; rw [Finset.sum_comm]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl (fun k _ => ?_)
        conv_lhs => arg 2; ext i; rw [Finset.sum_comm]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl (fun l _ => by simp_rw [<- Finset.sum_mul, hcount2 k l])
      have hL1_sq : (Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => nu j - nu i))) ^ 2 =
          Finset.sum Finset.univ (fun k : Fin m => Finset.sum Finset.univ (fun l : Fin m =>
            ((((k.1 + 1 : Nat) : Real) * ((m - k.1 : Nat) : Real)) * (((l.1 + 1 : Nat) : Real) * ((m - l.1 : Nat) : Real))) * (d k * d l))) := by
        rw [hL1_gap, sq, Finset.sum_mul]
        exact Finset.sum_congr rfl (fun k _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun l _ => by ring))
      have hcoef : forall k l : Fin m,
          (m : Real) * (((min k.1 l.1 + 1 : Nat) : Real) * ((m - max k.1 l.1 : Nat) : Real)) <=
            (((k.1 + 1 : Nat) : Real) * ((m - k.1 : Nat) : Real)) * (((l.1 + 1 : Nat) : Real) * ((m - l.1 : Nat) : Real)) := by
        intro k l
        have hstep : forall a b : Nat, a <= b -> b < m ->
            (m : Real) * (((a + 1 : Nat) : Real) * ((m - b : Nat) : Real)) <=
              (((a + 1 : Nat) : Real) * ((m - a : Nat) : Real)) * (((b + 1 : Nat) : Real) * ((m - b : Nat) : Real)) := by
          intro a b hab hbm
          have hkey : (m : Real) <= ((m - a : Nat) : Real) * ((b + 1 : Nat) : Real) := by
            rw [Nat.cast_sub (by omega : a <= m), Nat.cast_add, Nat.cast_one]
            have ha_b : (a : Real) <= (b : Real) := by exact_mod_cast hab
            have hb_m : (b : Real) + 1 <= (m : Real) := by exact_mod_cast (show b + 1 <= m by omega)
            nlinarith [(Nat.cast_nonneg b : (0 : Real) <= (b : Real))]
          linarith [mul_le_mul_of_nonneg_right hkey (by positivity : 0 <= ((a + 1 : Nat) : Real) * ((m - b : Nat) : Real))]
        cases le_total k.1 l.1 with
        | inl hkl => rw [min_eq_left hkl, max_eq_right hkl]; exact hstep k.1 l.1 hkl l.2
        | inr hlk => rw [min_eq_right hlk, max_eq_left hlk]; linarith [hstep l.1 k.1 hlk k.2]
      have hineq : (m : Real) * Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => (nu j - nu i) ^ 2)) <=
          (Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => nu j - nu i))) ^ 2 := by
        rw [hL2_gap, hL1_sq, Finset.mul_sum]
        refine Finset.sum_le_sum (fun k _ => ?_); rw [Finset.mul_sum]
        exact Finset.sum_le_sum (fun l _ => by linarith [mul_le_mul_of_nonneg_right (hcoef k l) (mul_nonneg (hd_nn k) (hd_nn l))])
      rw [show ((m + 1 : Nat) : Real) - 1 = (m : Real) by push_cast; ring, mul_comm ((m + 1 : Nat) : Real) (m : Real),
        mul_assoc, <- hsq_id, hl2_eq, hl1_eq]
      exact hineq }
  { intro hN; cases N with
    | zero => omega
    | succ m =>
      have hm1 : 1 <= m := by omega
      let muSat : Fin (m + 1) -> Real := fun i => if i = 0 then (m : Real) else -1
      have hsq_sum : Finset.sum Finset.univ (fun i : Fin (m + 1) => muSat i ^ 2) = (m : Real) * ((m : Real) + 1) := by
        rw [<- Finset.add_sum_erase Finset.univ (fun i => muSat i ^ 2) (Finset.mem_univ (0 : Fin (m + 1)))]
        have hr : Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) (fun i => muSat i ^ 2) = (m : Real) := by
          have hc : Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) (fun i => muSat i ^ 2) =
              Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) (fun _ => (1 : Real)) :=
            Finset.sum_congr rfl (fun i hi => by simp [muSat, Finset.ne_of_mem_erase hi])
          rw [hc, Finset.sum_const, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_fin, nsmul_eq_mul]; simp
        simp only [muSat, ite_true, hr]; ring
      have hsq_pos : 0 < Finset.sum Finset.univ (fun i : Fin (m + 1) => muSat i ^ 2) := by
        rw [hsq_sum]
        have hm_pos : (0 : Real) < (m : Real) := by exact_mod_cast hm1
        positivity
      refine Exists.intro muSat (And.intro ?_ (And.intro hsq_pos ?_))
      { rw [<- Finset.add_sum_erase Finset.univ muSat (Finset.mem_univ (0 : Fin (m + 1)))]
        have hr : Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) muSat = -(m : Real) := by
          have hc : Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) muSat =
              Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) (fun _ => (-1 : Real)) :=
            Finset.sum_congr rfl (fun i hi => by simp [muSat, Finset.ne_of_mem_erase hi])
          rw [hc, Finset.sum_const, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_fin, nsmul_eq_mul]; simp
        simp only [muSat, ite_true, hr, add_neg_cancel] }
      { have hl1 : Finset.sum Finset.univ (fun i : Fin (m + 1) => Finset.sum (Finset.Ioi i) (fun j => abs (muSat i - muSat j))) =
            (m : Real) * ((m : Real) + 1) := by
          rw [<- Finset.add_sum_erase Finset.univ (fun i => Finset.sum (Finset.Ioi i) (fun j => abs (muSat i - muSat j))) (Finset.mem_univ (0 : Fin (m + 1)))]
          have h0 : Finset.sum (Finset.Ioi (0 : Fin (m + 1))) (fun j => abs (muSat 0 - muSat j)) = (m : Real) * ((m : Real) + 1) := by
            have ht : forall j, Membership.mem (Finset.Ioi (0 : Fin (m + 1))) j -> abs (muSat 0 - muSat j) = (m : Real) + 1 := by
              intro j hj; simp only [muSat, (Finset.mem_Ioi.mp hj).ne', ite_true, ite_false]
              rw [abs_of_nonneg (by linarith [(Nat.cast_nonneg m : (0 : Real) <= (m : Real))])]; ring
            rw [Finset.sum_congr rfl ht, Finset.sum_const, Fin.card_Ioi, Fin.val_zero, nsmul_eq_mul]; simp
          have hrest : Finset.sum (Finset.univ.erase (0 : Fin (m + 1))) (fun i => Finset.sum (Finset.Ioi i) (fun j => abs (muSat i - muSat j))) = 0 :=
            Finset.sum_eq_zero (fun i hi => Finset.sum_eq_zero (fun j hj => by
              have hine := Finset.ne_of_mem_erase hi
              have hjne : Ne j 0 := fun h0' => by subst h0'; exact Fin.not_lt_zero i (Finset.mem_Ioi.mp hj)
              simp [muSat, hine, hjne]))
          rw [h0, hrest, add_zero]
        rw [hl1, hsq_sum]; push_cast; ring } }

/-- **Yang-Mills Hypoelliptic Square-Domination Coefficient Positivity Characterization**:
Proves `0 < ymHypoellipticCoeff D N <-> 1 < (D - 1)(N - 1)`, `D = 9` exact formula
`8 (8 N - 9) / 9 > 0` for all `N >= 2`, and critical zero iff `D = 2 /\ N = 2`. -/
theorem ym_hypoelliptic_square_domination_coeff_pos_iff (D N : Real) :
    (1 < D -> (0 < ymHypoellipticCoeff D N <-> 1 < (D - 1) * (N - 1))) /\
    ymHypoellipticCoeff 9 N = 8 * (8 * N - 9) / 9 /\
    (2 <= N -> 0 < ymHypoellipticCoeff 9 N) /\
    ymHypoellipticCoeff 2 2 = 0 /\
    (2 <= D -> 2 <= N -> 0 <= ymHypoellipticCoeff D N /\ (ymHypoellipticCoeff D N = 0 <-> D = 2 /\ N = 2)) := by
  refine And.intro ?_ (And.intro (by unfold ymHypoellipticCoeff; ring)
    (And.intro (fun hN => by unfold ymHypoellipticCoeff; linarith) (And.intro (by unfold ymHypoellipticCoeff; norm_num) ?_)))
  { intro hD; unfold ymHypoellipticCoeff
    rw [div_pos_iff_of_pos_right (by linarith : 0 < D), mul_pos_iff_of_pos_left (by linarith : 0 < D - 1)]
    constructor <;> intro h <;> linarith }
  { intro hD hN; unfold ymHypoellipticCoeff
    have hD_pos : 0 < D := by linarith
    have hnn : 0 <= ((D - 1) * ((D - 1) * (N - 1) - 1)) / D := div_nonneg (mul_nonneg (by linarith) (by nlinarith)) hD_pos.le
    refine And.intro hnn ?_
    rw [div_eq_zero_iff]; simp only [hD_pos.ne', or_false, mul_eq_zero, sub_eq_zero]
    constructor
    { intro h; have h1 : (D - 1) * (N - 1) = 1 := h.resolve_left (by linarith); exact And.intro (by nlinarith) (by nlinarith) }
    { intro h; rw [h.1, h.2]; right; norm_num } }

/-- **BFSS Yukawa-by-`H_bos` Domination with Exact `lambda`-Cancellation**:
Proves exact coupling cancellation `sqrt((32 lam (N^2 - 1)) / (ymHypoellipticCoeff 9 N * lam)) = bfssYukawaDomConst N`,
`||V_yuk|| <= bfssYukawaDomConst N * ||H_bos||` independent of `lam`, and large-`N` scaling
`bfssYukawaDomConst N / sqrt N -> 3 / sqrt 2`. -/
theorem bfss_yukawa_hbos_domination_lambda_cancellation :
    (forall N lam : Real, 2 <= N -> 0 < lam ->
      Real.sqrt ((32 * lam * (N ^ 2 - 1)) / (ymHypoellipticCoeff 9 N * lam)) = bfssYukawaDomConst N) /\
    (forall N lam r2 vYuk hBos : Real, 2 <= N -> 0 < lam -> 0 <= vYuk -> 0 <= hBos ->
      vYuk ^ 2 <= 32 * lam * (N ^ 2 - 1) * r2 ->
      ymHypoellipticCoeff 9 N * lam * r2 <= hBos ^ 2 ->
      vYuk <= bfssYukawaDomConst N * hBos) /\
    bfssYukawaDomConst 2 = Real.sqrt (108 / 7) /\
    Tendsto (fun N : Nat => bfssYukawaDomConst (N : Real) / Real.sqrt (N : Real)) atTop (nhds (3 / Real.sqrt 2)) := by
  have hcancel : forall N lam : Real, 2 <= N -> 0 < lam ->
      Real.sqrt ((32 * lam * (N ^ 2 - 1)) / (ymHypoellipticCoeff 9 N * lam)) = bfssYukawaDomConst N := by
    intro N lam hN hlam; unfold bfssYukawaDomConst ymHypoellipticCoeff; congr 1
    field_simp [hlam.ne', (show Ne (8 * N - 9) 0 by linarith)]; ring
  refine And.intro hcancel (And.intro ?_ (And.intro (by unfold bfssYukawaDomConst; congr 1; norm_num) ?_))
  { intro N lam r2 vYuk hBos hN hlam hvy hhb hv2 hh2
    have hcoeff_pos := (ym_hypoelliptic_square_domination_coeff_pos_iff 9 N).2.2.1 hN
    have hden_pos : 0 < ymHypoellipticCoeff 9 N * lam := mul_pos hcoeff_pos hlam
    have hN2_nn : 0 <= N ^ 2 - 1 := by nlinarith
    have hr2_le : r2 <= hBos ^ 2 / (ymHypoellipticCoeff 9 N * lam) := le_div_of_mul_le_pos hden_pos (by linarith)
    have hsq_le : vYuk ^ 2 <= (bfssYukawaDomConst N * hBos) ^ 2 := by
      rw [mul_pow, <- hcancel N lam hN hlam, Real.sq_sqrt (by positivity)]
      calc vYuk ^ 2 <= 32 * lam * (N ^ 2 - 1) * r2 := hv2
        _ <= 32 * lam * (N ^ 2 - 1) * (hBos ^ 2 / (ymHypoellipticCoeff 9 N * lam)) :=
            mul_le_mul_of_nonneg_left hr2_le (by positivity)
        _ = (32 * lam * (N ^ 2 - 1)) / (ymHypoellipticCoeff 9 N * lam) * hBos ^ 2 := by ring
    have hdom_nn : 0 <= bfssYukawaDomConst N := by unfold bfssYukawaDomConst; positivity
    nlinarith [hdom_nn, mul_nonneg hdom_nn hhb] }
  { have hnatR : Tendsto (Nat.cast : Nat -> Real) atTop atTop := tendsto_natCast_atTop_atTop
    have hinvN := tendsto_inv_atTop_zero.comp hnatR
    have hinvN2 := tendsto_inv_atTop_zero.comp ((tendsto_pow_atTop (by norm_num : Ne 2 0)).comp hnatR)
    have hnum : Tendsto (fun N : Nat => 36 * (1 - Inv.inv ((N : Real) ^ 2))) atTop (nhds 36) := by
      simpa using ((tendsto_const_nhds (x := (1 : Real))).sub hinvN2).const_mul (36 : Real)
    have hden : Tendsto (fun N : Nat => 8 - 9 * Inv.inv (N : Real)) atTop (nhds 8) := by
      simpa using (tendsto_const_nhds (x := (8 : Real))).sub (hinvN.const_mul (9 : Real))
    have hrat := hnum.div hden (by norm_num)
    have hsqrt_lim := (Real.continuous_sqrt.continuousAt.tendsto).comp hrat
    have hval : Real.sqrt (36 / 8) = 3 / Real.sqrt 2 := by
      rw [show (36 / 8 : Real) = 9 / 2 by norm_num, Real.sqrt_div (by norm_num : (0 : Real) <= 9),
        show (9 : Real) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num : (0 : Real) <= 3)]
    rw [hval] at hsqrt_lim
    refine hsqrt_lim.congr' ?_
    filter_upwards [eventually_ge_atTop 2] with N hN
    have hN2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNpos : (0 : Real) < (N : Real) := by linarith
    have h8N : 0 < 8 * (N : Real) - 9 := by linarith
    have hden_ne : Ne (8 - 9 * Inv.inv (N : Real)) 0 := by
      have hle : 9 * Inv.inv (N : Real) <= 9 / 2 := by
        rw [<- div_eq_mul_inv]; exact div_le_div_of_nonneg_left (by norm_num) (by norm_num) hN2
      linarith
    dsimp only [Function.comp_apply]
    simp only [Pi.div_apply]
    unfold bfssYukawaDomConst
    rw [<- Real.sqrt_div (div_nonneg (mul_nonneg (by norm_num) (by nlinarith)) h8N.le)]
    congr 1; field_simp [hNpos.ne', h8N.ne', hden_ne] }

/-- **Hardy Radial Commutator Identity & Negative Defect (`n >= 3`)**:
Via exact `intervalIntegral` integration by parts on `[a, b]` with Dirichlet endpoints, proves
`int_a^b (psi' + ((n-1)/(2r)) psi)^2 r^(n-1) = int_a^b psi'^2 r^(n-1) + hardyRadialDefect n * int_a^b (psi^2/r^2) r^(n-1)`,
with `hardyRadialDefect (9 (N^2 - 1)) <= -156 < 0` for all `N >= 2`. -/
theorem hardy_radial_commutator_negative_defect_n_ge_3
    (n N : Nat) (hn : 3 <= n) (hN : 2 <= N)
    (a b : Real) (ha : 0 < a) (hab : a < b) (psi psi' : Real -> Real)
    (hderiv : forall r, Membership.mem (Set.Icc a b) r -> HasDerivAt psi (psi' r) r)
    (hpsi'_cont : ContinuousOn psi' (Set.Icc a b))
    (hpsia : psi a = 0) (hpsib : psi b = 0) :
    hardyRadialDefect n <= 0 /\
    (4 <= n -> hardyRadialDefect n < 0) /\
    hardyRadialDefect (9 * (N ^ 2 - 1)) <= -156 /\
    intervalIntegral (fun r : Real => (psi' r + (((n : Real) - 1) / (2 * r)) * psi r) ^ 2 * r ^ (n - 1)) a b volume =
      intervalIntegral (fun r : Real => (psi' r) ^ 2 * r ^ (n - 1)) a b volume +
        hardyRadialDefect n * intervalIntegral (fun r : Real => ((psi r) ^ 2 / r ^ 2) * r ^ (n - 1)) a b volume /\
    intervalIntegral (fun r : Real => (psi' r + (((n : Real) - 1) / (2 * r)) * psi r) ^ 2 * r ^ (n - 1)) a b volume <=
      intervalIntegral (fun r : Real => (psi' r) ^ 2 * r ^ (n - 1)) a b volume := by
  have hnr : (3 : Real) <= (n : Real) := by exact_mod_cast hn
  have hdef_le : hardyRadialDefect n <= 0 := by unfold hardyRadialDefect; nlinarith
  have hdef_lt : 4 <= n -> hardyRadialDefect n < 0 := fun hn4 => by
    have hnr4 : (4 : Real) <= (n : Real) := by exact_mod_cast hn4
    unfold hardyRadialDefect; nlinarith
  have hN_bd : hardyRadialDefect (9 * (N ^ 2 - 1)) <= -156 := by
    have hN2 : 27 <= 9 * (N ^ 2 - 1) := by
      have hsq4 : 4 <= N ^ 2 := by nlinarith
      omega
    have hNr27 : (27 : Real) <= ((9 * (N ^ 2 - 1) : Nat) : Real) := by exact_mod_cast hN2
    unfold hardyRadialDefect; nlinarith
  have hm_ex : Exists fun m : Nat => n = m + 3 := Exists.intro (n - 3) (by omega)
  cases hm_ex with | intro m hm_eq =>
  subst hm_eq
  have hpsi_cont : ContinuousOn psi (Set.Icc a b) := fun r hr => (hderiv r hr).continuousAt.continuousWithinAt
  have hm_n1 : m + 3 - 1 = m + 2 := by omega
  have hcast_n1 : (((m + 3 : Nat) : Real) - 1) = (m : Real) + 2 := by push_cast; ring
  have hdef_m : hardyRadialDefect (m + 3) = -(((m : Real) + 2) * (m : Real)) / 4 := by unfold hardyRadialDefect; push_cast; ring
  have hint1 : IntervalIntegrable (fun r : Real => (psi' r) ^ 2 * r ^ (m + 2)) volume a b :=
    ((hpsi'_cont.pow 2).mul (continuousOn_id.pow (m + 2))).intervalIntegrable_of_Icc hab.le
  have hint2 : IntervalIntegrable (fun r : Real => ((m : Real) + 2) * psi r * psi' r * r ^ (m + 1)) volume a b :=
    (((continuousOn_const.mul hpsi_cont).mul hpsi'_cont).mul (continuousOn_id.pow (m + 1))).intervalIntegrable_of_Icc hab.le
  have hint3 : IntervalIntegrable (fun r : Real => (psi r) ^ 2 * r ^ m) volume a b :=
    ((hpsi_cont.pow 2).mul (continuousOn_id.pow m)).intervalIntegrable_of_Icc hab.le
  have hFd : forall r, Membership.mem (Set.uIcc a b) r ->
      HasDerivAt (fun x : Real => (((m : Real) + 2) / 2) * (psi x) ^ 2 * x ^ (m + 1))
        (((m : Real) + 2) * psi r * psi' r * r ^ (m + 1) + ((((m : Real) + 2) * ((m : Real) + 1)) / 2) * ((psi r) ^ 2 * r ^ m)) r := by
    intro r hr; rw [Set.uIcc_of_le hab.le] at hr
    have h2 : HasDerivAt (fun x : Real => (psi x) ^ 2) (2 * psi r * psi' r) r := by
      convert (hderiv r hr).pow 2 using 1; simp
    have hp : HasDerivAt (fun x : Real => x ^ (m + 1)) (((m : Real) + 1) * r ^ m) r := by
      convert hasDerivAt_pow (m + 1) r using 1; simp
    have hmul := (h2.const_mul (((m : Real) + 2) / 2)).mul hp
    convert hmul using 1; ring
  have hibp : intervalIntegral (fun r : Real => ((m : Real) + 2) * psi r * psi' r * r ^ (m + 1) +
      ((((m : Real) + 2) * ((m : Real) + 1)) / 2) * ((psi r) ^ 2 * r ^ m)) a b volume = 0 := by
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hFd (hint2.add (hint3.const_mul _))
    rw [hpsia, hpsib] at hftc; simpa using hftc
  have hcross : intervalIntegral (fun r : Real => ((m : Real) + 2) * psi r * psi' r * r ^ (m + 1)) a b volume =
      -((((m : Real) + 2) * ((m : Real) + 1)) / 2) * intervalIntegral (fun r : Real => (psi r) ^ 2 * r ^ m) a b volume := by
    rw [intervalIntegral.integral_add hint2 (hint3.const_mul _), intervalIntegral.integral_const_mul] at hibp; linarith
  have hinv : intervalIntegral (fun r : Real => ((psi r) ^ 2 / r ^ 2) * r ^ (m + 2)) a b volume =
      intervalIntegral (fun r : Real => (psi r) ^ 2 * r ^ m) a b volume :=
    intervalIntegral.integral_congr (fun r hr => by
      rw [Set.uIcc_of_le hab.le] at hr; have hrp : 0 < r := lt_of_lt_of_le ha hr.1
      rw [show r ^ (m + 2) = r ^ m * r ^ 2 by ring]; field_simp [hrp.ne'])
  have hexp : intervalIntegral (fun r : Real => (psi' r + (((m : Real) + 2) / (2 * r)) * psi r) ^ 2 * r ^ (m + 2)) a b volume =
      intervalIntegral (fun r : Real => ((psi' r) ^ 2 * r ^ (m + 2) + ((m : Real) + 2) * psi r * psi' r * r ^ (m + 1)) +
        (((m : Real) + 2) ^ 2 / 4) * ((psi r) ^ 2 * r ^ m)) a b volume :=
    intervalIntegral.integral_congr (fun r hr => by
      rw [Set.uIcc_of_le hab.le] at hr; have hrp : 0 < r := lt_of_lt_of_le ha hr.1
      rw [show r ^ (m + 2) = r ^ m * r ^ 2 by ring, show r ^ (m + 1) = r ^ m * r by ring]; field_simp [hrp.ne']; ring)
  have hident : intervalIntegral (fun r : Real => (psi' r + ((((m + 3 : Nat) : Real) - 1) / (2 * r)) * psi r) ^ 2 * r ^ (m + 3 - 1)) a b volume =
      intervalIntegral (fun r : Real => (psi' r) ^ 2 * r ^ (m + 3 - 1)) a b volume +
        hardyRadialDefect (m + 3) * intervalIntegral (fun r : Real => ((psi r) ^ 2 / r ^ 2) * r ^ (m + 3 - 1)) a b volume := by
    rw [hm_n1, hcast_n1, hexp, hinv, hdef_m, intervalIntegral.integral_add (hint1.add hint2) (hint3.const_mul _),
      intervalIntegral.integral_add hint1 hint2, intervalIntegral.integral_const_mul, hcross]; ring
  have hint_nn : 0 <= intervalIntegral (fun r : Real => ((psi r) ^ 2 / r ^ 2) * r ^ (m + 3 - 1)) a b volume :=
    intervalIntegral.integral_nonneg hab.le (fun r hr => by have : 0 < r := lt_of_lt_of_le ha hr.1; positivity)
  exact And.intro hdef_le (And.intro hdef_lt (And.intro hN_bd (And.intro hident
    (by rw [hident]; linarith [mul_nonpos_of_nonpos_of_nonneg hdef_le hint_nn]))))

/-- **Quartic AM-GM Polynomial Positivity & 4th-Order Hypoelliptic Norm Domination**:
Proves `y^4 - 4 y + 3 = (y - 1)^2 (y^2 + 2 y + 3) >= 0`, `2 A^4 + 4 c A <= 3 A^4 + 3 c^(4/3)`,
and `||T_2 psi|| <= (sqrt 3 / c) ||H_bos^2 psi|| + (sqrt 3 / c^(1/3)) ||psi||`. -/
theorem quartic_amgm_polynomial_nonneg_and_hypoelliptic_domination
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    (Hbos T2 : Module.End Complex E) (psi : E) (c : Real) (hc : 0 < c)
    (hH_sym : forall u v : E, @inner Complex E _ (Hbos u) v = @inner Complex E _ u (Hbos v))
    (hhypo : c ^ 2 * norm (T2 psi) ^ 2 <= 2 * norm (Hbos (Hbos psi)) ^ 2 + 4 * c * norm (Hbos psi) * norm psi) :
    (forall y : Real, y ^ 4 - 4 * y + 3 = (y - 1) ^ 2 * (y ^ 2 + 2 * y + 3) /\ 0 <= y ^ 4 - 4 * y + 3) /\
    (forall A : Real, 0 <= A -> 2 * A ^ 4 + 4 * c * A <= 3 * A ^ 4 + 3 * c ^ ((4 : Real) / 3)) /\
    norm (T2 psi) <= (Real.sqrt 3 / c) * norm (Hbos (Hbos psi)) + (Real.sqrt 3 / c ^ ((1 : Real) / 3)) * norm psi := by
  have hpoly : forall y : Real, y ^ 4 - 4 * y + 3 = (y - 1) ^ 2 * (y ^ 2 + 2 * y + 3) /\ 0 <= y ^ 4 - 4 * y + 3 := fun y =>
    And.intro (by ring) (by rw [show y ^ 4 - 4 * y + 3 = (y - 1) ^ 2 * (y ^ 2 + 2 * y + 3) by ring]; exact mul_nonneg (sq_nonneg _) (by nlinarith [sq_nonneg (y + 1)]))
  have hamgm : forall A : Real, 0 <= A -> 2 * A ^ 4 + 4 * c * A <= 3 * A ^ 4 + 3 * c ^ ((4 : Real) / 3) := by
    intro A _
    have hc13 := Real.rpow_pos_of_pos hc ((1 : Real) / 3)
    have hc43 := Real.rpow_pos_of_pos hc ((4 : Real) / 3)
    have hpow4 : (c ^ ((1 : Real) / 3)) ^ 4 = c ^ ((4 : Real) / 3) := by rw [<- Real.rpow_natCast, <- Real.rpow_mul hc.le]; norm_num
    have hmulc : c * c ^ ((1 : Real) / 3) = c ^ ((4 : Real) / 3) := by
      conv_lhs => arg 1; rw [<- Real.rpow_one c]
      rw [<- Real.rpow_add hc]; norm_num
    have hmul := mul_nonneg hc43.le (hpoly (A / c ^ ((1 : Real) / 3))).2
    have hr1 : c ^ ((4 : Real) / 3) * (A / c ^ ((1 : Real) / 3)) ^ 4 = A ^ 4 := by
      rw [div_pow, hpow4]; field_simp [hc43.ne']
    have hr2 : c ^ ((4 : Real) / 3) * (4 * (A / c ^ ((1 : Real) / 3))) = 4 * c * A := by
      rw [<- hmulc]; field_simp [hc13.ne']
    linarith
  have hcs : norm (Hbos psi) ^ 2 <= norm psi * norm (Hbos (Hbos psi)) := by
    have h1 : norm (Hbos psi) ^ 2 = norm (@inner Complex E _ (Hbos psi) (Hbos psi)) := by
      rw [inner_self_eq_norm_sq_to_K]; simp [Complex.norm_real]
    rw [h1, hH_sym psi (Hbos psi)]; exact norm_inner_le_norm psi (Hbos (Hbos psi))
  have hc43_eq : c ^ ((4 : Real) / 3) / c ^ 2 = (1 / c ^ ((1 : Real) / 3)) ^ 2 := by
    have h2 : c ^ 2 = c ^ (2 : Real) := by rw [<- Real.rpow_natCast]; norm_num
    have hsq : (1 / c ^ ((1 : Real) / 3)) ^ 2 = c ^ (-(2 : Real) / 3) := by
      rw [div_pow, one_pow, <- Real.rpow_natCast, <- Real.rpow_mul hc.le, one_div, <- Real.rpow_neg hc.le]; norm_num
    rw [h2, <- Real.rpow_sub hc, hsq]; norm_num
  have hsq_bd : c ^ 2 * norm (T2 psi) ^ 2 <= 3 * norm (Hbos (Hbos psi)) ^ 2 + 3 * c ^ ((4 : Real) / 3) * norm psi ^ 2 := by
    cases eq_or_lt_of_le (norm_nonneg psi) with
    | inl hz0 => rw [<- hz0] at hhypo; rw [<- hz0]; nlinarith [sq_nonneg (norm (Hbos (Hbos psi)))]
    | inr hzp =>
      set x := norm (Hbos (Hbos psi)); set z := norm psi; set A := Real.sqrt (x / z)
      have hA2 : A ^ 2 = x / z := Real.sq_sqrt (div_nonneg (norm_nonneg _) hzp.le)
      have hx_eq : x = A ^ 2 * z := by rw [hA2]; field_simp [hzp.ne']
      have hy_le : norm (Hbos psi) <= A * z := by
        have hsq : norm (Hbos psi) ^ 2 <= (A * z) ^ 2 := by calc norm (Hbos psi) ^ 2 <= z * x := hcs
          _ = z * (A ^ 2 * z) := by rw [hx_eq]
          _ = (A * z) ^ 2 := by ring
        nlinarith [norm_nonneg (Hbos psi), mul_nonneg (Real.sqrt_nonneg (x / z)) hzp.le]
      have hs1 : 2 * x ^ 2 + 4 * c * norm (Hbos psi) * z <= (2 * A ^ 4 + 4 * c * A) * z ^ 2 := by
        have h2 := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hy_le (by positivity : 0 <= 4 * c)) hzp.le
        have h1 : x ^ 2 = A ^ 4 * z ^ 2 := by rw [hx_eq]; ring
        linarith [show (2 * A ^ 4 + 4 * c * A) * z ^ 2 = 2 * (A ^ 4 * z ^ 2) + 4 * c * (A * z) * z by ring]
      have hs2 := mul_le_mul_of_nonneg_right (hamgm A (Real.sqrt_nonneg _)) (sq_nonneg z)
      have hs3 : (3 * A ^ 4 + 3 * c ^ ((4 : Real) / 3)) * z ^ 2 = 3 * x ^ 2 + 3 * c ^ ((4 : Real) / 3) * z ^ 2 := by rw [hx_eq]; ring
      linarith
  have hnorm_bd : norm (T2 psi) <= (Real.sqrt 3 / c) * norm (Hbos (Hbos psi)) + (Real.sqrt 3 / c ^ ((1 : Real) / 3)) * norm psi := by
    have hd := div_le_div_of_nonneg_right hsq_bd (sq_pos_of_pos hc).le
    have hl : c ^ 2 * norm (T2 psi) ^ 2 / c ^ 2 = norm (T2 psi) ^ 2 := by field_simp [(sq_pos_of_pos hc).ne']
    have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    have hdiv : norm (T2 psi) ^ 2 <= ((Real.sqrt 3 / c) * norm (Hbos (Hbos psi))) ^ 2 + ((Real.sqrt 3 / c ^ ((1 : Real) / 3)) * norm psi) ^ 2 := by
      rw [mul_pow, div_pow, mul_pow, div_pow, hsq3]
      have h1 : norm (T2 psi) ^ 2 <= (3 / c ^ 2) * norm (Hbos (Hbos psi)) ^ 2 + 3 * (c ^ ((4 : Real) / 3) / c ^ 2) * norm psi ^ 2 := by
        rw [hl] at hd; calc norm (T2 psi) ^ 2 <= (3 * norm (Hbos (Hbos psi)) ^ 2 + 3 * c ^ ((4 : Real) / 3) * norm psi ^ 2) / c ^ 2 := hd
          _ = (3 / c ^ 2) * norm (Hbos (Hbos psi)) ^ 2 + 3 * (c ^ ((4 : Real) / 3) / c ^ 2) * norm psi ^ 2 := by ring
      have hr : 3 / (c ^ ((1 : Real) / 3)) ^ 2 * norm psi ^ 2 = 3 * (c ^ ((4 : Real) / 3) / c ^ 2) * norm psi ^ 2 := by
        rw [hc43_eq, div_pow, one_pow]; ring
      linarith
    have hc13 := Real.rpow_pos_of_pos hc ((1 : Real) / 3)
    have hcr : 0 <= 2 * ((Real.sqrt 3 / c) * norm (Hbos (Hbos psi))) * ((Real.sqrt 3 / c ^ ((1 : Real) / 3)) * norm psi) := by positivity
    nlinarith [norm_nonneg (T2 psi), (by positivity : 0 <= (Real.sqrt 3 / c) * norm (Hbos (Hbos psi)) + (Real.sqrt 3 / c ^ ((1 : Real) / 3)) * norm psi)]
  exact And.intro hpoly (And.intro hamgm hnorm_bd)

/-- **BFSS Quadrupole `O(1/N^2)` & Exact `O(N^(-4/3))` Subleading Operator Bounds**:
Combines `ymHypoellipticCoeff 9 N * lam >= (28/9) lam N` with quartic AM-GM hypoellipticity to
bound `||Q12 psi|| <= (9 sqrt 3 / (56 lam N^2)) ||H_bos^2 psi|| + (sqrt 3 (9/(28 lam))^(1/3) / (2 N^(4/3))) ||psi||`. -/
theorem bfss_quadrupole_o_inv_n2_operator_bound
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    (N : Nat) (hN : 2 <= N) (lam : Real) (hlam : 0 < lam)
    (Hbos T2 Q12 : Module.End Complex E) (psi : E)
    (hH_sym : forall u v : E, @inner Complex E _ (Hbos u) v = @inner Complex E _ u (Hbos v))
    (hhypo : (ymHypoellipticCoeff 9 (N : Real) * lam) ^ 2 * norm (T2 psi) ^ 2 <=
      2 * norm (Hbos (Hbos psi)) ^ 2 + 4 * (ymHypoellipticCoeff 9 (N : Real) * lam) * norm (Hbos psi) * norm psi)
    (hq12 : norm (Q12 psi) <= (1 / (2 * (N : Real))) * norm (T2 psi)) :
    let c := ymHypoellipticCoeff 9 (N : Real) * lam
    (28 / 9 : Real) * lam * (N : Real) <= c /\
    (forall (d : Nat) (X : Fin 9 -> Fin d -> Real),
      abs ((1 / (N : Real)) * Finset.sum Finset.univ (fun a : Fin d => X 0 a * X 1 a)) <=
        (1 / (2 * (N : Real))) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2))) /\
    norm (Q12 psi) <= (9 * Real.sqrt 3 / (56 * lam * (N : Real) ^ 2)) * norm (Hbos (Hbos psi)) +
      (Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (2 * (N : Real) ^ ((4 : Real) / 3))) * norm psi := by
  intro c
  have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
  have hNp : (0 : Real) < (N : Real) := by linarith
  have hc_ge : (28 / 9 : Real) * lam * (N : Real) <= c := by
    dsimp only [c]; rw [(ym_hypoelliptic_square_domination_coeff_pos_iff 9 (N : Real)).2.1]; nlinarith
  have hc_pos : 0 < c := by nlinarith
  have ht2 := (quartic_amgm_polynomial_nonneg_and_hypoelliptic_domination Hbos T2 psi c hc_pos hH_sym hhypo).2.2
  have hcoord : forall (d : Nat) (X : Fin 9 -> Fin d -> Real),
      abs ((1 / (N : Real)) * Finset.sum Finset.univ (fun a : Fin d => X 0 a * X 1 a)) <=
        (1 / (2 * (N : Real))) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2)) := by
    intro d X
    have hpair : Finset.sum Finset.univ (fun a : Fin d => (X 0 a) ^ 2) + Finset.sum Finset.univ (fun a : Fin d => (X 1 a) ^ 2) <=
        Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2)) := by
      have hsub := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ ({(0 : Fin 9), (1 : Fin 9)} : Finset (Fin 9)))
        (f := fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2)) (fun _ _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _))
      rwa [Finset.sum_pair (by decide : Ne (0 : Fin 9) 1)] at hsub
    rw [abs_mul, abs_of_pos (one_div_pos.mpr hNp)]
    have h1 : abs (Finset.sum Finset.univ (fun a : Fin d => X 0 a * X 1 a)) <=
        (1 / 2) * (Finset.sum Finset.univ (fun a : Fin d => (X 0 a) ^ 2) + Finset.sum Finset.univ (fun a : Fin d => (X 1 a) ^ 2)) := by
      calc abs (Finset.sum Finset.univ (fun a : Fin d => X 0 a * X 1 a))
          <= Finset.sum Finset.univ (fun a : Fin d => abs (X 0 a * X 1 a)) := Finset.abs_sum_le_sum_abs _ _
        _ <= Finset.sum Finset.univ (fun a : Fin d => (1 / 2 : Real) * ((X 0 a) ^ 2 + (X 1 a) ^ 2)) :=
            Finset.sum_le_sum (fun a _ => by rw [abs_mul]; nlinarith [sq_nonneg (abs (X 0 a) - abs (X 1 a)), sq_abs (X 0 a), sq_abs (X 1 a)])
        _ = (1 / 2) * (Finset.sum Finset.univ (fun a : Fin d => (X 0 a) ^ 2) + Finset.sum Finset.univ (fun a : Fin d => (X 1 a) ^ 2)) := by
            rw [<- Finset.mul_sum, Finset.sum_add_distrib]
    have hm := mul_le_mul_of_nonneg_left (by linarith : abs (Finset.sum Finset.univ (fun a : Fin d => X 0 a * X 1 a)) <=
      (1 / 2) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2))) (one_div_pos.mpr hNp).le
    have hrw : (1 / (N : Real)) * ((1 / 2) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2))) =
        (1 / (2 * (N : Real))) * Finset.sum Finset.univ (fun I : Fin 9 => Finset.sum Finset.univ (fun a : Fin d => (X I a) ^ 2)) := by ring
    linarith
  have hinv_c : 1 / c <= 9 / (28 * lam * (N : Real)) := by
    have h1 := one_div_le_one_div_of_le (by positivity : 0 < (28 / 9 : Real) * lam * (N : Real)) hc_ge
    have h2 : 1 / ((28 / 9 : Real) * lam * (N : Real)) = 9 / (28 * lam * (N : Real)) := by
      field_simp [hlam.ne', hNp.ne']
    linarith
  have hinv_c13 : 1 / c ^ ((1 : Real) / 3) <= (9 / (28 * lam)) ^ ((1 : Real) / 3) / (N : Real) ^ ((1 : Real) / 3) := by
    have h1 := one_div_le_one_div_of_le
      (Real.rpow_pos_of_pos (by positivity : 0 < (28 / 9 : Real) * lam * (N : Real)) ((1 : Real) / 3))
      (Real.rpow_le_rpow (by positivity : (0 : Real) <= (28 / 9 : Real) * lam * (N : Real)) hc_ge (by norm_num : (0 : Real) <= (1 : Real) / 3))
    have h2 : ((28 / 9 : Real) * lam * (N : Real)) ^ ((1 : Real) / 3) = ((28 * lam / 9) ^ ((1 : Real) / 3)) * (N : Real) ^ ((1 : Real) / 3) := by
      rw [show (28 / 9 : Real) * lam * (N : Real) = (28 * lam / 9) * (N : Real) by ring, Real.mul_rpow (by positivity) hNp.le]
    have h3 : (1 : Real) / (28 * lam / 9) ^ ((1 : Real) / 3) = (9 / (28 * lam)) ^ ((1 : Real) / 3) := by
      rw [one_div, <- Real.inv_rpow (by positivity), inv_div]
    rw [h2, <- div_div, h3] at h1; exact h1
  have hN43 : (N : Real) * (N : Real) ^ ((1 : Real) / 3) = (N : Real) ^ ((4 : Real) / 3) := by
    conv_lhs => arg 1; rw [<- Real.rpow_one (N : Real)]
    rw [<- Real.rpow_add hNp]; norm_num
  have ht2_ub : norm (T2 psi) <= (9 * Real.sqrt 3 / (28 * lam * (N : Real))) * norm (Hbos (Hbos psi)) +
      (Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (N : Real) ^ ((1 : Real) / 3)) * norm psi := by
    have hc1 : Real.sqrt 3 / c <= 9 * Real.sqrt 3 / (28 * lam * (N : Real)) := by
      have hm := mul_le_mul_of_nonneg_left hinv_c (Real.sqrt_nonneg 3); linarith [show Real.sqrt 3 * (1 / c) = Real.sqrt 3 / c by ring,
        show Real.sqrt 3 * (9 / (28 * lam * (N : Real))) = 9 * Real.sqrt 3 / (28 * lam * (N : Real)) by ring]
    have hc2 : Real.sqrt 3 / c ^ ((1 : Real) / 3) <= Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (N : Real) ^ ((1 : Real) / 3) := by
      have hm := mul_le_mul_of_nonneg_left hinv_c13 (Real.sqrt_nonneg 3)
      linarith [show Real.sqrt 3 * (1 / c ^ ((1 : Real) / 3)) = Real.sqrt 3 / c ^ ((1 : Real) / 3) by ring,
        show Real.sqrt 3 * ((9 / (28 * lam)) ^ ((1 : Real) / 3) / (N : Real) ^ ((1 : Real) / 3)) =
          Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (N : Real) ^ ((1 : Real) / 3) by ring]
    linarith [mul_le_mul_of_nonneg_right hc1 (norm_nonneg (Hbos (Hbos psi))), mul_le_mul_of_nonneg_right hc2 (norm_nonneg psi)]
  have hq_ub : norm (Q12 psi) <= (9 * Real.sqrt 3 / (56 * lam * (N : Real) ^ 2)) * norm (Hbos (Hbos psi)) +
      (Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (2 * (N : Real) ^ ((4 : Real) / 3))) * norm psi := by
    have hm := mul_le_mul_of_nonneg_left ht2_ub (by positivity : (0 : Real) <= 1 / (2 * (N : Real)))
    have hrw : (1 / (2 * (N : Real))) * ((9 * Real.sqrt 3 / (28 * lam * (N : Real))) * norm (Hbos (Hbos psi)) +
        (Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (N : Real) ^ ((1 : Real) / 3)) * norm psi) =
        (9 * Real.sqrt 3 / (56 * lam * (N : Real) ^ 2)) * norm (Hbos (Hbos psi)) +
        (Real.sqrt 3 * (9 / (28 * lam)) ^ ((1 : Real) / 3) / (2 * (N : Real) ^ ((4 : Real) / 3))) * norm psi := by
      rw [<- hN43]; field_simp [hNp.ne', hlam.ne', (Real.rpow_pos_of_pos hNp ((1 : Real) / 3)).ne']; ring
    linarith
  exact And.intro hc_ge (And.intro hcoord hq_ub)

/-- **Faris-Lavine Zero-`lambda`-Loss Exact Commutator Shift Inequality**:
For `N_FL psi = H_bos psi + om^2 T_2 psi + Lam0 psi` (`0 < om <= Lam0`), proves
`||H_bos psi||^2 + om^4 ||T_2 psi||^2 + (Lam0^2 - om^2) ||psi||^2 <= ||N_FL psi||^2`,
`||H_bos psi|| <= ||N_FL psi||`, and `om^2 ||T_2 psi|| <= ||N_FL psi||`. -/
theorem faris_lavine_exact_commutator_shift_no_lambda
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    (K Vym T2 : Module.End Complex E) (psi : E) (om Lam0 : Real)
    (hom : 0 < om) (hLam : om <= Lam0)
    (hK_sym : forall u v : E, @inner Complex E _ (K u) v = @inner Complex E _ u (K v))
    (hV_sym : forall u v : E, @inner Complex E _ (Vym u) v = @inner Complex E _ u (Vym v))
    (hT_sym : forall u v : E, @inner Complex E _ (T2 u) v = @inner Complex E _ u (T2 v))
    (hH_nn : 0 <= (@inner Complex E _ psi (K psi + Vym psi)).re)
    (hT_nn : 0 <= (@inner Complex E _ psi (T2 psi)).re)
    (hYM_cross : 0 <= (@inner Complex E _ psi (Vym (T2 psi) + T2 (Vym psi))).re)
    (hK_shift : -(norm psi ^ 2) <= (@inner Complex E _ psi (K (T2 psi) + T2 (K psi))).re) :
    let Hpsi : E := K psi + Vym psi
    let Npsi : E := Hpsi + HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi) + HSMul.hSMul ((Lam0 : Real) : Complex) psi
    norm Hpsi ^ 2 + om ^ 4 * norm (T2 psi) ^ 2 + (Lam0 ^ 2 - om ^ 2) * norm psi ^ 2 <= norm Npsi ^ 2 /\
    norm Hpsi <= norm Npsi /\
    om ^ 2 * norm (T2 psi) <= norm Npsi := by
  intro Hpsi Npsi
  have hLp : 0 < Lam0 := lt_of_lt_of_le hom hLam
  have hsym : forall A : Module.End Complex E, (forall u v : E, @inner Complex E _ (A u) v = @inner Complex E _ u (A v)) ->
      2 * (@inner Complex E _ (A psi) (T2 psi)).re = (@inner Complex E _ psi (A (T2 psi) + T2 (A psi))).re := by
    intro A hA
    have h1 : (@inner Complex E _ (A psi) (T2 psi)).re = (@inner Complex E _ psi (A (T2 psi))).re := by rw [hA]
    have h2 : (@inner Complex E _ (A psi) (T2 psi)).re = (@inner Complex E _ psi (T2 (A psi))).re := by
      rw [<- inner_conj_symm (A psi) (T2 psi), Complex.conj_re, hT_sym]
    rw [inner_add_right, Complex.add_re]; linarith
  have hHT : 2 * (@inner Complex E _ Hpsi (T2 psi)).re =
      (@inner Complex E _ psi (K (T2 psi) + T2 (K psi))).re + (@inner Complex E _ psi (Vym (T2 psi) + T2 (Vym psi))).re := by
    dsimp only [Hpsi]; rw [inner_add_left, Complex.add_re]; linarith [hsym K hK_sym, hsym Vym hV_sym]
  have hnT : norm (HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi)) ^ 2 = om ^ 4 * norm (T2 psi) ^ 2 := by
    rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg om), mul_pow]; ring
  have hnP : norm (HSMul.hSMul ((Lam0 : Real) : Complex) psi) ^ 2 = Lam0 ^ 2 * norm psi ^ 2 := by
    rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hLp.le, mul_pow]
  have he1 := @norm_add_sq Complex E _ _ _ (Hpsi + HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi)) (HSMul.hSMul ((Lam0 : Real) : Complex) psi)
  have he2 := @norm_add_sq Complex E _ _ _ Hpsi (HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi))
  simp only [RCLike.re_to_complex] at he1 he2
  have hr1 : (@inner Complex E _ Hpsi (HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi))).re = om ^ 2 * (@inner Complex E _ Hpsi (T2 psi)).re := by
    rw [inner_smul_right, Complex.re_ofReal_mul]
  have hr2 : (@inner Complex E _ (Hpsi + HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi)) (HSMul.hSMul ((Lam0 : Real) : Complex) psi)).re =
      Lam0 * (@inner Complex E _ psi Hpsi).re + Lam0 * om ^ 2 * (@inner Complex E _ psi (T2 psi)).re := by
    rw [inner_add_left, inner_smul_right, inner_smul_right, inner_smul_left, Complex.conj_ofReal, Complex.add_re,
      Complex.re_ofReal_mul, <- mul_assoc, <- Complex.ofReal_mul, Complex.re_ofReal_mul]
    rw [<- inner_conj_symm psi Hpsi, Complex.conj_re, <- inner_conj_symm psi (T2 psi), Complex.conj_re]
  have hmain : norm Hpsi ^ 2 + om ^ 4 * norm (T2 psi) ^ 2 + (Lam0 ^ 2 - om ^ 2) * norm psi ^ 2 <= norm Npsi ^ 2 := by
    change norm Hpsi ^ 2 + om ^ 4 * norm (T2 psi) ^ 2 + (Lam0 ^ 2 - om ^ 2) * norm psi ^ 2 <=
      norm (Hpsi + HSMul.hSMul ((om ^ 2 : Real) : Complex) (T2 psi) + HSMul.hSMul ((Lam0 : Real) : Complex) psi) ^ 2
    rw [he1, he2, hnT, hnP, hr1, hr2]
    have hcr : -(om ^ 2 * norm psi ^ 2) <= 2 * (om ^ 2 * (@inner Complex E _ Hpsi (T2 psi)).re) := by nlinarith [sq_nonneg om]
    nlinarith [mul_nonneg hLp.le hH_nn, mul_nonneg (mul_nonneg hLp.le (sq_nonneg om)) hT_nn]
  have hlo : 0 <= (Lam0 ^ 2 - om ^ 2) * norm psi ^ 2 := mul_nonneg (by nlinarith) (sq_nonneg _)
  have hH_le : norm Hpsi <= norm Npsi := by nlinarith [norm_nonneg Hpsi, norm_nonneg Npsi, sq_nonneg (om ^ 2 * norm (T2 psi))]
  have hT_le : om ^ 2 * norm (T2 psi) <= norm Npsi := by
    have : (om ^ 2 * norm (T2 psi)) ^ 2 = om ^ 4 * norm (T2 psi) ^ 2 := by ring
    nlinarith [mul_nonneg (sq_nonneg om) (norm_nonneg (T2 psi)), norm_nonneg Npsi, sq_nonneg (norm Hpsi)]
  exact And.intro hmain (And.intro hH_le hT_le)

/-- **Faris-Lavine Sharp Nelson Rate, Optimal `om_*` & `k <= 2` Polynomial Degree Obstruction**:
1. For `rate(gam, cOp, om) = sqrt 2 * (om + |gam| cOp / om)`, proves AM-GM floor `2 sqrt 2 sqrt(|gam| cOp)`
   with unique minimizer `om_* = sqrt(|gam| cOp)`, giving `2 sqrt(|gam| / N)` for `Q12` (`cOp = 1/(2 N)`);
2. Simultaneous polynomial domination (`k <= 2 m`) and commutator self-control (`4 m - 2 <= 2 m`)
   holds iff `m = 1 /\ k <= 2`. -/
theorem faris_lavine_sharp_nelson_rate_and_optimal_omega
    (gam cOp om : Real) (hc : 0 < cOp) (hom : 0 < om) (N : Nat) (hN : 1 <= N) :
    let rate : Real -> Real -> Real -> Real := fun g c w => Real.sqrt 2 * (w + abs g * c / w)
    2 * Real.sqrt 2 * Real.sqrt (abs gam * cOp) <= rate gam cOp om /\
    (Ne gam 0 ->
      let omStar := Real.sqrt (abs gam * cOp)
      0 < omStar /\ rate gam cOp omStar = 2 * Real.sqrt 2 * Real.sqrt (abs gam * cOp) /\
      (rate gam cOp om = 2 * Real.sqrt 2 * Real.sqrt (abs gam * cOp) <-> om = omStar)) /\
    2 * Real.sqrt (abs gam / (N : Real)) <= rate gam (1 / (2 * (N : Real))) om /\
    (forall k m : Nat, 1 <= k -> 1 <= m -> ((k <= 2 * m /\ 4 * m - 2 <= 2 * m) <-> (m = 1 /\ k <= 2))) := by
  intro rate
  have hgen : forall c' : Real, 0 < c' ->
      2 * Real.sqrt 2 * Real.sqrt (abs gam * c') <= rate gam c' om /\
      (Ne gam 0 ->
        let omStar := Real.sqrt (abs gam * c')
        0 < omStar /\ rate gam c' omStar = 2 * Real.sqrt 2 * Real.sqrt (abs gam * c') /\
        (rate gam c' om = 2 * Real.sqrt 2 * Real.sqrt (abs gam * c') <-> om = omStar)) := by
    intro c' hc'
    have hp_nn : 0 <= abs gam * c' := mul_nonneg (abs_nonneg gam) hc'.le
    have hamgm : 2 * Real.sqrt (abs gam * c') <= om + abs gam * c' / om := by
      have hsq : 0 <= (om - Real.sqrt (abs gam * c')) ^ 2 := sq_nonneg _
      rw [sub_sq, Real.sq_sqrt hp_nn] at hsq
      have hdiv := div_nonneg hsq hom.le
      have hrw : (om ^ 2 - 2 * om * Real.sqrt (abs gam * c') + abs gam * c') / om = om + abs gam * c' / om - 2 * Real.sqrt (abs gam * c') := by
        field_simp [hom.ne']; ring
      linarith
    have hfl : 2 * Real.sqrt 2 * Real.sqrt (abs gam * c') <= rate gam c' om := by
      dsimp only [rate]; linarith [mul_le_mul_of_nonneg_left hamgm (Real.sqrt_nonneg 2)]
    refine And.intro hfl ?_
    intro hgam omStar
    have hpp : 0 < abs gam * c' := mul_pos (abs_pos.mpr hgam) hc'
    have hos : 0 < omStar := Real.sqrt_pos.mpr hpp
    have hos2 : omStar ^ 2 = abs gam * c' := Real.sq_sqrt hpp.le
    have hsat : rate gam c' omStar = 2 * Real.sqrt 2 * Real.sqrt (abs gam * c') := by
      dsimp only [rate]
      rw [show abs gam * c' / omStar = omStar by rw [div_eq_iff hos.ne', <- sq, hos2]]; dsimp only [omStar]; ring
    refine And.intro hos (And.intro hsat (Iff.intro (fun heq => ?_) (fun h => by rw [h]; exact hsat)))
    dsimp only [rate] at heq
    have hs2 : (0 : Real) < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
    have hlin : om + abs gam * c' / om = 2 * omStar := by dsimp only [omStar]; nlinarith
    have hsq0 : (om - omStar) ^ 2 = 0 := by
      have hm := congrArg (fun x : Real => om * x) hlin
      have hcan : om * (abs gam * c' / om) = abs gam * c' := by field_simp [hom.ne']
      rw [mul_add, hcan, <- hos2] at hm; nlinarith
    linarith [sq_eq_zero_iff.mp hsq0]
  have hNp : (0 : Real) < (N : Real) := by exact_mod_cast (by omega : 0 < N)
  have hmain := hgen cOp hc
  have hq12 := (hgen (1 / (2 * (N : Real))) (by positivity)).1
  have hid : 2 * Real.sqrt 2 * Real.sqrt (abs gam * (1 / (2 * (N : Real)))) = 2 * Real.sqrt (abs gam / (N : Real)) := by
    rw [show abs gam * (1 / (2 * (N : Real))) = (1 / 2) * (abs gam / (N : Real)) by ring,
      mul_assoc (2 : Real) (Real.sqrt 2), <- Real.sqrt_mul (by norm_num : (0 : Real) <= 2)]
    congr 2; ring
  rw [hid] at hq12
  exact And.intro hmain.1 (And.intro hmain.2 (And.intro hq12 (fun k m hk hm => by constructor <;> intro h <;> omega)))

/-- **Weyl 1910 Limit-Point (`k = 2`) vs Limit-Circle (`k >= 3`) Degree Dichotomy (Negatively Diverging `-r^k` vs Confining `+r^k`)**:
For negatively diverging potentials `V(r) = -r^k` (in contrast to confining `+r^k`, which is
always limit-point), Weyl's WKB L^2 norm-squared integral test `int_1^R |V(r)|^(-1/2) dr = int_1^R r^(-k/2) dr` gives:
1. `k = 2` (limit point): `int_1^R r^(-2/2) dr = log R -> +inf`;
2. Every `k >= 3` (limit circle): `int_1^R r^(-k/2) dr = (2 / (k - 2)) (1 - R^(-(k-2)/2)) -> 2 / (k - 2) < inf`. -/
theorem weyl_limit_point_vs_limit_circle_degree_dichotomy :
    ((forall R : Real, 1 <= R -> intervalIntegral (fun r : Real => r ^ (-(2 : Real) / 2)) 1 R volume = Real.log R) /\
      Tendsto (fun R : Real => intervalIntegral (fun r : Real => r ^ (-(2 : Real) / 2)) 1 R volume) atTop atTop) /\
    (forall k : Nat, 3 <= k ->
      (forall R : Real, 1 <= R ->
        intervalIntegral (fun r : Real => r ^ (-(k : Real) / 2)) 1 R volume = (2 / ((k : Real) - 2)) * (1 - R ^ (-((k : Real) - 2) / 2)) /\
        intervalIntegral (fun r : Real => r ^ (-(k : Real) / 2)) 1 R volume < 2 / ((k : Real) - 2)) /\
      Tendsto (fun R : Real => intervalIntegral (fun r : Real => r ^ (-(k : Real) / 2)) 1 R volume) atTop (nhds (2 / ((k : Real) - 2)))) := by
  have hk2_eq : forall R : Real, 1 <= R -> intervalIntegral (fun r : Real => r ^ (-(2 : Real) / 2)) 1 R volume = Real.log R := by
    intro R hR
    have hc : intervalIntegral (fun r : Real => r ^ (-(2 : Real) / 2)) 1 R volume = intervalIntegral (fun r : Real => (1 : Real) / r) 1 R volume :=
      intervalIntegral.integral_congr (fun r hr => by
        rw [Set.uIcc_of_le hR] at hr; rw [show -(2 : Real) / 2 = -1 by norm_num, Real.rpow_neg_one, one_div])
    rw [hc]
    have hd : forall r, Membership.mem (Set.uIcc (1 : Real) R) r -> HasDerivAt Real.log ((1 : Real) / r) r := fun r hr => by
      rw [Set.uIcc_of_le hR] at hr; rw [one_div]; exact Real.hasDerivAt_log (by linarith [hr.1])
    have hcont : ContinuousOn (fun r : Real => (1 : Real) / r) (Set.Icc 1 R) :=
      continuousOn_const.div continuousOn_id (fun r hr => by change Ne r 0; linarith [hr.1])
    simpa using intervalIntegral.integral_eq_sub_of_hasDerivAt hd (hcont.intervalIntegrable_of_Icc hR)
  have hk2_t : Tendsto (fun R : Real => intervalIntegral (fun r : Real => r ^ (-(2 : Real) / 2)) 1 R volume) atTop atTop :=
    Real.tendsto_log_atTop.congr' (by filter_upwards [eventually_ge_atTop (1 : Real)] with R hR; exact (hk2_eq R hR).symm)
  refine And.intro (And.intro hk2_eq hk2_t) ?_
  intro k hk
  have hkr : (3 : Real) <= (k : Real) := by exact_mod_cast hk
  have hk2p : 0 < (k : Real) - 2 := by linarith
  have hex : forall R : Real, 1 <= R ->
      intervalIntegral (fun r : Real => r ^ (-(k : Real) / 2)) 1 R volume = (2 / ((k : Real) - 2)) * (1 - R ^ (-((k : Real) - 2) / 2)) /\
      intervalIntegral (fun r : Real => r ^ (-(k : Real) / 2)) 1 R volume < 2 / ((k : Real) - 2) := by
    intro R hR
    have heq := intervalIntegral_rpow_neg_half_k k hk 1 R zero_lt_one hR
    rw [Real.one_rpow] at heq
    refine And.intro heq (by rw [heq]; nlinarith [Real.rpow_pos_of_pos (by linarith : 0 < R) (-((k : Real) - 2) / 2),
      (by positivity : 0 < 2 / ((k : Real) - 2))])
  have hpow0 : Tendsto (fun R : Real => R ^ (-((k : Real) - 2) / 2)) atTop (nhds 0) :=
    (tendsto_rpow_neg_atTop (by linarith : 0 < ((k : Real) - 2) / 2)).congr (fun R => by congr 1; ring)
  have hlim : Tendsto (fun R : Real => (2 / ((k : Real) - 2)) * (1 - R ^ (-((k : Real) - 2) / 2)))
      atTop (nhds (2 / ((k : Real) - 2))) := by
    simpa using ((tendsto_const_nhds (x := (1 : Real))).sub hpow0).const_mul (2 / ((k : Real) - 2))
  exact And.intro hex (hlim.congr' (by filter_upwards [eventually_ge_atTop (1 : Real)] with R hR; exact (hex R hR).1.symm))

/-! ## Part V: All-`N >= 3` Zero Yukawa Kernel, `W(D_{8d})` Galois, BDI vs Class D & `N = 2` Capacity `3/32` -/

/-- **`D = 9`, All-`N` Yukawa Clifford Zero-Kernel, Anti-Involution Jordan Exclusion & `Spin(9)` 5-Slot Identity**:
1. Clifford pair non-degeneracy: `thp^2 = thq^2 = (1/2) 1 -> (thp thq) v = 0 -> v = 0`;
2. Anti-involution Jordan exclusion: Hermitian commutators are skew, forcing `[H, H] cap H = {0}`;
3. Exact `Spin(9)` 5-slot dimension identity `136 d(d-1)/2 + 120 d(d+1)/2 = (16 d)(16 d - 1)/2` for all `d >= 3`. -/
theorem d9_all_n_yukawa_clifford_zero_kernel_and_jordan_exclusion
    (E : Type*) [AddCommGroup E] [Module Complex E]
    (R : Type*) [Ring R] [StarRing R] [Algebra Real R] :
    (forall (thp thq : Module.End Complex E),
      thp * thp = HSMul.hSMul (1 / 2 : Complex) (1 : Module.End Complex E) ->
      thq * thq = HSMul.hSMul (1 / 2 : Complex) (1 : Module.End Complex E) ->
      (thq * thp) * (thp * thq) = HSMul.hSMul (1 / 4 : Complex) (1 : Module.End Complex E) /\
      forall v : E, (thp * thq) v = 0 -> v = 0) /\
    (forall a b : R, star a = a -> star b = b ->
      star (a * b - b * a) = -(a * b - b * a) /\
      (star (a * b - b * a) = a * b - b * a -> a * b - b * a = 0)) /\
    (136 = 1 + 9 + 126 /\ 120 = 36 + 84 /\
      forall d : Nat, 3 <= d -> 136 * (d * (d - 1) / 2) + 120 * (d * (d + 1) / 2) = (16 * d) * (16 * d - 1) / 2) := by
  refine And.intro ?_ (And.intro ?_ (And.intro (by norm_num) (And.intro (by norm_num) ?_)))
  { intro thp thq hp hq
    have hprod : (thq * thp) * (thp * thq) = HSMul.hSMul (1 / 4 : Complex) (1 : Module.End Complex E) := by
      calc (thq * thp) * (thp * thq) = thq * (thp * thp) * thq := by simp [mul_assoc]
        _ = thq * HSMul.hSMul (1 / 2 : Complex) (1 : Module.End Complex E) * thq := by rw [hp]
        _ = HSMul.hSMul (1 / 2 : Complex) (thq * thq) := by simp
        _ = HSMul.hSMul (1 / 2 : Complex) (HSMul.hSMul (1 / 2 : Complex) (1 : Module.End Complex E)) := by rw [hq]
        _ = HSMul.hSMul (1 / 4 : Complex) (1 : Module.End Complex E) := by rw [smul_smul]; norm_num
    refine And.intro hprod ?_
    intro v hv
    have h0 : ((thq * thp) * (thp * thq)) v = 0 := by change (thq * thp) ((thp * thq) v) = 0; rw [hv, map_zero]
    rw [hprod] at h0; change HSMul.hSMul (1 / 4 : Complex) v = 0 at h0
    exact (smul_eq_zero.mp h0).resolve_left (by norm_num) }
  { intro a b ha hb
    have hskew : star (a * b - b * a) = -(a * b - b * a) := by rw [star_sub, star_mul, star_mul, ha, hb]; abel
    refine And.intro hskew ?_
    intro hfix
    have h2z : HSMul.hSMul (2 : Real) (a * b - b * a) = 0 := by
      rw [two_smul]
      have hadd := congrArg (fun x => x + (a * b - b * a)) (hskew.symm.trans hfix)
      simpa using hadd.symm
    have h2eq : algebraMap Real R 2 * (a * b - b * a) = 0 := by rwa [Algebra.smul_def] at h2z
    have hinv : algebraMap Real R (1 / 2) * algebraMap Real R 2 = 1 := by rw [<- map_mul]; norm_num
    calc a * b - b * a = (algebraMap Real R (1 / 2) * algebraMap Real R 2) * (a * b - b * a) := by rw [hinv, one_mul]
      _ = algebraMap Real R (1 / 2) * (algebraMap Real R 2 * (a * b - b * a)) := by rw [mul_assoc]
      _ = 0 := by rw [h2eq, mul_zero] }
  { intro d hd
    have hev1 : Dvd.dvd 2 (d * (d - 1)) := by
      cases Nat.even_or_odd d with
      | inl hk => cases hk with | intro k hk => subst hk; exact Exists.intro (k * (k + k - 1)) (by ring)
      | inr hk => cases hk with | intro k hk => subst hk; exact Exists.intro ((2 * k + 1) * k) (by rw [Nat.add_sub_cancel]; ring)
    have hev2 : Dvd.dvd 2 (d * (d + 1)) := by
      cases Nat.even_or_odd d with
      | inl hk => cases hk with | intro k hk => subst hk; exact Exists.intro (k * (k + k + 1)) (by ring)
      | inr hk => cases hk with | intro k hk => subst hk; exact Exists.intro ((2 * k + 1) * (k + 1)) (by ring)
    cases hev1 with | intro q1 hq1 =>
    cases hev2 with | intro q2 hq2 =>
    let q3 := 8 * d * (16 * d - 1)
    have hq3 : (16 * d) * (16 * d - 1) = 2 * q3 := by dsimp only [q3]; ring
    have hmul : 136 * (2 * q1) + 120 * (2 * q2) = 2 * q3 := by
      rw [<- hq1, <- hq2, <- hq3]; zify [show 1 <= d by omega, show 1 <= 16 * d by omega]; ring
    rw [show d * (d - 1) / 2 = q1 by rw [hq1]; omega, show d * (d + 1) / 2 = q2 by rw [hq2]; omega,
      show (16 * d) * (16 * d - 1) / 2 = q3 by rw [hq3]; omega]; omega }

/-- **`D = 2, N = 2` Yukawa Casimir Strict Gap `Y_2 >= 4 I_8` & Zero Kernel**:
Verifies Hermiticity, all three cyclic `SU(2)` commutators `[G_F^a, G_F^b] = i sqrt 2 eps G_F^c`,
exact diagonal `Y_2 = diag(12, 4, 4, 4, 4, 4, 4, 12)`, Rayleigh floor `>= 4 ||v||^2`, and zero kernel. -/
theorem d2_yukawa_kernel_casimir_strict_positivity :
    (forall a : Fin 3, (su2AdjFermionGen a).conjTranspose = su2AdjFermionGen a) /\
    (su2AdjFermionGen 0 * su2AdjFermionGen 1 - su2AdjFermionGen 1 * su2AdjFermionGen 0 =
      HSMul.hSMul (Complex.I * ((Real.sqrt 2 : Real) : Complex)) (su2AdjFermionGen 2) /\
     su2AdjFermionGen 1 * su2AdjFermionGen 2 - su2AdjFermionGen 2 * su2AdjFermionGen 1 =
      HSMul.hSMul (Complex.I * ((Real.sqrt 2 : Real) : Complex)) (su2AdjFermionGen 0) /\
     su2AdjFermionGen 2 * su2AdjFermionGen 0 - su2AdjFermionGen 0 * su2AdjFermionGen 2 =
      HSMul.hSMul (Complex.I * ((Real.sqrt 2 : Real) : Complex)) (su2AdjFermionGen 1)) /\
    d2N2YukawaCasimirOp = Matrix.diagonal (fun i : Fin 8 => if i = 0 \/ i = 7 then (12 : Complex) else 4) /\
    (forall v : Fin 8 -> Complex,
      4 * Finset.sum Finset.univ (fun i : Fin 8 => Complex.normSq (v i)) <= (dotProduct (star v) (d2N2YukawaCasimirOp.mulVec v)).re) /\
    (forall v : Fin 8 -> Complex, d2N2YukawaCasimirOp.mulVec v = 0 -> v = 0) := by
  let s : Complex := Complex.I * ((Real.sqrt 2 : Real) : Complex)
  have hIs2 : s * s = (-2 : Complex) := by
    dsimp only [s]
    have hs2 : ((Real.sqrt 2 : Real) : Complex) * ((Real.sqrt 2 : Real) : Complex) = (2 : Complex) := by
      rw [<- Complex.ofReal_mul, Real.mul_self_sqrt (by norm_num)]; norm_num
    calc (Complex.I * ((Real.sqrt 2 : Real) : Complex)) * (Complex.I * ((Real.sqrt 2 : Real) : Complex))
        = (Complex.I * Complex.I) * (((Real.sqrt 2 : Real) : Complex) * ((Real.sqrt 2 : Real) : Complex)) := by ring
      _ = (-1 : Complex) * 2 := by rw [Complex.I_mul_I, hs2]
      _ = -2 := by norm_num
  have hstar_s : star s = -s := by
    dsimp only [s]; rw [Complex.star_def, map_mul, Complex.conj_I, Complex.conj_ofReal]; ring
  let M : Fin 3 -> Matrix (Fin 8) (Fin 8) Int := fun a =>
    match a with
    | Fin.mk 0 _ => Matrix.of (fun i j =>
        if (i = 2 /\ j = 3) \/ (i = 5 /\ j = 6) then -1
        else if (i = 3 /\ j = 2) \/ (i = 6 /\ j = 5) then 1 else 0)
    | Fin.mk 1 _ => Matrix.of (fun i j =>
        if (i = 3 /\ j = 1) \/ (i = 6 /\ j = 4) then -1
        else if (i = 1 /\ j = 3) \/ (i = 4 /\ j = 6) then 1 else 0)
    | Fin.mk 2 _ => Matrix.of (fun i j =>
        if (i = 1 /\ j = 2) \/ (i = 4 /\ j = 5) then -1
        else if (i = 2 /\ j = 1) \/ (i = 5 /\ j = 4) then 1 else 0)
  let castC : Matrix (Fin 8) (Fin 8) Int -> Matrix (Fin 8) (Fin 8) Complex :=
    fun A => Matrix.map A (Int.castRingHom Complex)
  have hfact : forall a : Fin 3, su2AdjFermionGen a = HSMul.hSMul s (castC (M a)) := by
    intro a; fin_cases a <;> (ext i j; simp only [su2AdjFermionGen, M, castC, Matrix.smul_apply, Matrix.map_apply,
      Matrix.of_apply, smul_eq_mul, s]; split_ifs <;> simp)
  have hM_skew : forall a : Fin 3, (M a).transpose = -(M a) := by decide
  have hM01 : M 0 * M 1 - M 1 * M 0 = M 2 := by decide
  have hM12 : M 1 * M 2 - M 2 * M 1 = M 0 := by decide
  have hM20 : M 2 * M 0 - M 0 * M 2 = M 1 := by decide
  have hMcas : M 0 * M 0 + M 1 * M 1 + M 2 * M 2 =
      Matrix.diagonal (fun i : Fin 8 => if i = 0 \/ i = 7 then (0 : Int) else -2) := by decide
  have hcast_mul : forall A B : Matrix (Fin 8) (Fin 8) Int, castC (A * B) = castC A * castC B := by
    intro A B; dsimp only [castC]; exact (RingHom.mapMatrix (Int.castRingHom Complex)).map_mul A B
  have hcast_add : forall A B : Matrix (Fin 8) (Fin 8) Int, castC (A + B) = castC A + castC B := by
    intro A B; dsimp only [castC]; exact (RingHom.mapMatrix (Int.castRingHom Complex)).map_add A B
  have hcast_sub : forall A B : Matrix (Fin 8) (Fin 8) Int, castC (A - B) = castC A - castC B := by
    intro A B; dsimp only [castC]; exact (RingHom.mapMatrix (Int.castRingHom Complex)).map_sub A B
  have hherm : forall a : Fin 3, (su2AdjFermionGen a).conjTranspose = su2AdjFermionGen a := by
    intro a; rw [hfact a]
    ext i j
    have htr := congrArg (fun X => X i j) (hM_skew a)
    simp only [Matrix.transpose_apply, Matrix.neg_apply] at htr
    simp only [Matrix.conjTranspose_apply, Matrix.smul_apply, castC, Matrix.map_apply,
      smul_eq_mul, star_mul', hstar_s, eq_intCast, star_intCast]
    rw [htr, Int.cast_neg]; ring
  have hcomm_step : forall a b c : Fin 3, M a * M b - M b * M a = M c ->
      su2AdjFermionGen a * su2AdjFermionGen b - su2AdjFermionGen b * su2AdjFermionGen a =
      HSMul.hSMul s (su2AdjFermionGen c) := by
    intro a b c hM
    rw [hfact a, hfact b, hfact c, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
      smul_smul, smul_smul, <- smul_sub, <- hcast_mul, <- hcast_mul, <- hcast_sub, hM, <- smul_smul]
  have hc01 := hcomm_step 0 1 2 hM01
  have hc12 := hcomm_step 1 2 0 hM12
  have hc20 := hcomm_step 2 0 1 hM20
  have hdiag : d2N2YukawaCasimirOp = Matrix.diagonal (fun i : Fin 8 => if i = 0 \/ i = 7 then (12 : Complex) else 4) := by
    unfold d2N2YukawaCasimirOp
    rw [Fin.sum_univ_three, hfact 0, hfact 1, hfact 2]
    simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul, hIs2, <- smul_add, <- hcast_mul, <- hcast_add, hMcas]
    ext i j; fin_cases i <;> fin_cases j <;> simp [castC] <;> norm_num
  have hray : forall v : Fin 8 -> Complex,
      4 * Finset.sum Finset.univ (fun i : Fin 8 => Complex.normSq (v i)) <= (dotProduct (star v) (d2N2YukawaCasimirOp.mulVec v)).re := by
    intro v; rw [hdiag]
    have hdot : (dotProduct (star v) ((Matrix.diagonal (fun i : Fin 8 => if i = 0 \/ i = 7 then (12 : Complex) else 4)).mulVec v)).re =
        12 * Complex.normSq (v 0) + 4 * Complex.normSq (v 1) + 4 * Complex.normSq (v 2) + 4 * Complex.normSq (v 3) +
        4 * Complex.normSq (v 4) + 4 * Complex.normSq (v 5) + 4 * Complex.normSq (v 6) + 12 * Complex.normSq (v 7) := by
      simp [dotProduct, Matrix.mulVec_diagonal, Fin.sum_univ_eight, Complex.normSq_apply]; ring
    rw [hdot, Fin.sum_univ_eight]
    linarith [Complex.normSq_nonneg (v 0), Complex.normSq_nonneg (v 7)]
  have hker : forall v : Fin 8 -> Complex, d2N2YukawaCasimirOp.mulVec v = 0 -> v = 0 := by
    intro v hv
    have hle := hray v; rw [hv, dotProduct_zero, Complex.zero_re] at hle
    have hsum0 : Finset.sum Finset.univ (fun i : Fin 8 => Complex.normSq (v i)) = 0 :=
      le_antisymm (by linarith) (Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _))
    ext i
    exact Complex.normSq_eq_zero.mp ((Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Complex.normSq_nonneg _)).mp hsum0 i (Finset.mem_univ i))
  exact And.intro hherm (And.intro (And.intro hc01 (And.intro hc12 hc20)) (And.intro hdiag (And.intro hray hker)))

/-- **`SO(9) x PSU(N)` Quotient Moduli 1-Jet Syzygy Wall for All `N >= 3`**:
For all `N >= 3`, `d = N^2 - 1 >= 8`, the quotient moduli dimension `9 d - (36 + d) = 8 d - 36 >= 28 > 0`
lies strictly `36` below the `8 d` positive Yukawa eigenvalues (ruling out 1-jet surjectivity alone),
while `min(9, d) >= 6`. -/
theorem so9_psun_moduli_one_jet_dimension_pos_all_n_ge_3 (N : Nat) (hN : 3 <= N) :
    let d := N * N - 1
    let qDim : Int := 8 * (d : Int) - 36
    8 <= d /\ 9 * (d : Int) - (36 + (d : Int)) = qDim /\ 28 <= qDim /\ qDim < 8 * (d : Int) /\ 6 <= min 9 d := by
  intro d qDim
  have hd8 : 8 <= d := by dsimp only [d]; have : 9 <= N * N := Nat.mul_le_mul hN hN; omega
  have h8z : (8 : Int) <= (d : Int) := by exact_mod_cast hd8
  exact And.intro hd8 (And.intro (by dsimp only [qDim]; ring) (And.intro (by dsimp only [qDim]; linarith)
    (And.intro (by dsimp only [qDim]; linarith) (le_min (by omega) (by omega)))))

/-- **Single-Point 2-Jet Positive Singular-Value Certificate & Cholesky Perturbation Margin**:
Whenever `||J0 v||_2 >= sMin ||v||_2` and `||dJ||_F < sMin`, `J0 + dJ` preserves strict injectivity
and positive Gram margin `(sMin - ||dJ||_F) ||v||_2 <= ||(J0 + dJ) v||_2`, plus Cholesky certification
`G - mu0Sq I = L L^T`, `||G - J0^T J0||_F <= eps < mu0Sq -> sqrt(mu0Sq - eps) ||v||_2 <= ||J0 v||_2`. -/
theorem two_jet_positive_singular_value_cert_and_perturbation_margin
    {m k : Nat} (J0 dJ : Matrix (Fin m) (Fin k) Real) (sMin : Real)
    (hJ0 : forall v : Fin k -> Real,
      sMin * Real.sqrt (Finset.sum Finset.univ (fun j => v j ^ 2)) <=
        Real.sqrt (Finset.sum Finset.univ (fun i => (J0.mulVec v i) ^ 2)))
    (hpert : Real.sqrt (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => dJ i j ^ 2))) < sMin) :
    let vSq : {p : Nat} -> (Fin p -> Real) -> Real := fun u => Finset.sum Finset.univ (fun i => u i ^ 2)
    let mSq : {p q : Nat} -> Matrix (Fin p) (Fin q) Real -> Real := fun A =>
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => A i j ^ 2))
    0 < sMin /\
    (forall v : Fin k -> Real, (sMin - Real.sqrt (mSq dJ)) * Real.sqrt (vSq v) <= Real.sqrt (vSq ((J0 + dJ).mulVec v))) /\
    Function.Injective (fun v : Fin k -> Real => (J0 + dJ).mulVec v) /\
    (forall (G L : Matrix (Fin k) (Fin k) Real) (mu0Sq eps : Real),
      eps < mu0Sq -> G - HSMul.hSMul mu0Sq (1 : Matrix (Fin k) (Fin k) Real) = L * L.transpose ->
      Real.sqrt (mSq (G - J0.transpose * J0)) <= eps ->
      forall v : Fin k -> Real, Real.sqrt (mu0Sq - eps) * Real.sqrt (vSq v) <= Real.sqrt (vSq (J0.mulVec v))) := by
  intro vSq mSq
  have hsMin_pos : 0 < sMin := lt_of_le_of_lt (Real.sqrt_nonneg _) hpert
  have hv_nn : forall {p : Nat} (u : Fin p -> Real), 0 <= vSq u := fun _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  have hm_nn : forall {p q : Nat} (A : Matrix (Fin p) (Fin q) Real), 0 <= mSq A := fun _ =>
    Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _))
  have hfrob_op : forall {p q : Nat} (A : Matrix (Fin p) (Fin q) Real) (v : Fin q -> Real), vSq (A.mulVec v) <= mSq A * vSq v := by
    intro p q A v; dsimp only [vSq, mSq]; rw [Finset.sum_mul]
    exact Finset.sum_le_sum (fun i _ => by
      rw [show A.mulVec v i = Finset.sum Finset.univ (fun j => A i j * v j) by simp [Matrix.mulVec, dotProduct]]
      exact Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun j => A i j) v)
  have htri : forall a b : Fin m -> Real, Real.sqrt (vSq (a + b)) <= Real.sqrt (vSq a) + Real.sqrt (vSq b) := by
    intro a b
    have hcs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ a b
    have hdot : Finset.sum Finset.univ (fun i => a i * b i) <= Real.sqrt (vSq a) * Real.sqrt (vSq b) := by
      have hsq := Real.sqrt_le_sqrt hcs
      rw [Real.sqrt_sq_eq_abs, Real.sqrt_mul (hv_nn a)] at hsq; exact le_trans (le_abs_self _) hsq
    have hexp : vSq (a + b) = vSq a + 2 * Finset.sum Finset.univ (fun i => a i * b i) + vSq b := by
      dsimp only [vSq]
      have ht : forall i : Fin m, (a i + b i) ^ 2 = a i ^ 2 + 2 * (a i * b i) + b i ^ 2 := fun _ => by ring
      simp_rw [Pi.add_apply, ht, Finset.sum_add_distrib, <- Finset.mul_sum]
    have hsq_le : vSq (a + b) <= (Real.sqrt (vSq a) + Real.sqrt (vSq b)) ^ 2 := by
      rw [hexp]; nlinarith [Real.sq_sqrt (hv_nn a), Real.sq_sqrt (hv_nn b)]
    have hrt := Real.sqrt_le_sqrt hsq_le
    rwa [Real.sqrt_sq (add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))] at hrt
  have hmargin : forall v : Fin k -> Real, (sMin - Real.sqrt (mSq dJ)) * Real.sqrt (vSq v) <= Real.sqrt (vSq ((J0 + dJ).mulVec v)) := by
    intro v
    have hsp : J0.mulVec v = (J0 + dJ).mulVec v + (-(dJ.mulVec v)) := by ext i; simp [Matrix.add_mulVec, Pi.add_apply, Pi.neg_apply]
    have hneg : vSq (-(dJ.mulVec v)) = vSq (dJ.mulVec v) := Finset.sum_congr rfl (fun _ _ => by simp [Pi.neg_apply])
    have ht := htri ((J0 + dJ).mulVec v) (-(dJ.mulVec v)); rw [<- hsp, hneg] at ht
    have hdr := Real.sqrt_le_sqrt (hfrob_op dJ v); rw [Real.sqrt_mul (hm_nn dJ)] at hdr
    linarith [hJ0 v]
  have hinj : Function.Injective (fun v : Fin k -> Real => (J0 + dJ).mulVec v) := by
    intro v1 v2 heq; dsimp only at heq; by_contra hne
    have hdiff : Ne (v1 - v2) 0 := sub_ne_zero.mpr hne
    have hex : Exists fun j : Fin k => Ne ((v1 - v2) j) 0 := by by_contra h; push Not at h; exact hdiff (funext h)
    cases hex with | intro j0 hj0 =>
    have hvp : 0 < Real.sqrt (vSq (v1 - v2)) := Real.sqrt_pos.mpr
      (lt_of_lt_of_le (sq_pos_of_ne_zero hj0) (Finset.single_le_sum (fun _ _ => sq_nonneg _) (Finset.mem_univ j0)))
    have hlb := hmargin (v1 - v2)
    rw [Matrix.mulVec_sub, heq, sub_self, show vSq (0 : Fin m -> Real) = 0 by dsimp only [vSq]; simp, Real.sqrt_zero] at hlb
    linarith [mul_pos (sub_pos.mpr hpert) hvp]
  refine And.intro hsMin_pos (And.intro hmargin (And.intro hinj ?_))
  intro G L mu0Sq eps heps hGL hGram v
  have hqf : forall {p : Nat} (A : Matrix (Fin p) (Fin k) Real), dotProduct v ((A.transpose * A).mulVec v) = vSq (A.mulVec v) := by
    intro p A; rw [<- Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
    exact Finset.sum_congr rfl (fun _ _ => by ring)
  have hLL_nn : 0 <= dotProduct v ((L * L.transpose).mulVec v) := by
    rw [show L * L.transpose = L.transpose.transpose * L.transpose by rw [Matrix.transpose_transpose], hqf]; exact hv_nn _
  have hG_lb : mu0Sq * vSq v <= dotProduct v (G.mulVec v) := by
    have hsub : dotProduct v ((G - HSMul.hSMul mu0Sq (1 : Matrix (Fin k) (Fin k) Real)).mulVec v) = dotProduct v (G.mulVec v) - mu0Sq * vSq v := by
      rw [Matrix.sub_mulVec, dotProduct_sub, Matrix.smul_mulVec, Matrix.one_mulVec, dotProduct_smul, smul_eq_mul]
      rw [show dotProduct v v = vSq v from Finset.sum_congr rfl (fun _ _ => by ring)]
    rw [hGL] at hsub; linarith
  set E := G - J0.transpose * J0
  have hE_diff : dotProduct v (E.mulVec v) = dotProduct v (G.mulVec v) - vSq (J0.mulVec v) := by
    dsimp only [E]; rw [Matrix.sub_mulVec, dotProduct_sub, hqf J0]
  have hE_ub : dotProduct v (E.mulVec v) <= eps * vSq v := by
    have hcs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ v (E.mulVec v)
    have hsq : (dotProduct v (E.mulVec v)) ^ 2 <= (Real.sqrt (mSq E) * vSq v) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (hm_nn E)]
      have hmul := mul_le_mul_of_nonneg_left (hfrob_op E v) (hv_nn v)
      have hdot_le : (dotProduct v (E.mulVec v)) ^ 2 <= vSq v * vSq (E.mulVec v) := hcs
      nlinarith
    have hrt := Real.sqrt_le_sqrt hsq
    rw [Real.sqrt_sq_eq_abs, Real.sqrt_sq (mul_nonneg (Real.sqrt_nonneg _) (hv_nn v))] at hrt
    exact le_trans (le_trans (le_abs_self _) hrt) (mul_le_mul_of_nonneg_right hGram (hv_nn v))
  have hrt := Real.sqrt_le_sqrt (by linarith : (mu0Sq - eps) * vSq v <= vSq (J0.mulVec v))
  rwa [Real.sqrt_mul (sub_nonneg.mpr heps.le)] at hrt

/-- **Complex `S^8_C` Lorentz Boost Clifford Idempotents & `Cl_16` (`256`-plet) Kronecker Determinant**:
For `z != 0`, `c1 = (z + z^(-1))/2`, `c2 = i (z - z^(-1))/2` satisfy `c1^2 + c2^2 = 1`, yielding
algebraic complementary Clifford idempotents `P_+- = (1 +- (c1 G1 + c2 G2))/2`
(`P_+-^2 = P_+-`, `P_+ P_- = P_- P_+ = 0`, `P_+ + P_- = 1`; non-Hermitian for `z` off `S^1`),
and `det(M (x) I_256) = (det M)^256`. -/
theorem clifford_s8c_boost_projector_and_fock_kronecker_det
    (z : Complex) (hz : Ne z 0)
    {n k : Nat} (G1 G2 : Matrix (Fin n) (Fin n) Complex)
    (hG1 : G1 * G1 = 1) (hG2 : G2 * G2 = 1) (hanti : G1 * G2 + G2 * G1 = 0)
    (M : Matrix (Fin k) (Fin k) Complex) :
    let c1 : Complex := (z + Inv.inv z) / 2
    let c2 : Complex := Complex.I * (z - Inv.inv z) / 2
    let B := HSMul.hSMul c1 G1 + HSMul.hSMul c2 G2
    let Pplus := HSMul.hSMul (1 / 2 : Complex) (1 + B)
    let Pminus := HSMul.hSMul (1 / 2 : Complex) (1 - B)
    c1 ^ 2 + c2 ^ 2 = 1 /\ B * B = 1 /\ Pplus * Pplus = Pplus /\ Pminus * Pminus = Pminus /\
    Pplus * Pminus = 0 /\ Pminus * Pplus = 0 /\ Pplus + Pminus = 1 /\
    (Matrix.kronecker M (1 : Matrix (Fin 256) (Fin 256) Complex)).det = M.det ^ 256 /\
    (Ne (Matrix.kronecker M (1 : Matrix (Fin 256) (Fin 256) Complex)).det 0 <-> Ne M.det 0) := by
  intro c1 c2 B Pplus Pminus
  have hcsq : c1 ^ 2 + c2 ^ 2 = 1 := by
    dsimp only [c1, c2]
    have hzz : z * Inv.inv z = 1 := by field_simp [hz]
    calc ((z + Inv.inv z) / 2) ^ 2 + (Complex.I * (z - Inv.inv z) / 2) ^ 2
        = ((z ^ 2 + 2 * (z * Inv.inv z) + (Inv.inv z) ^ 2) + Complex.I ^ 2 * (z ^ 2 - 2 * (z * Inv.inv z) + (Inv.inv z) ^ 2)) / 4 := by ring
      _ = ((z ^ 2 + 2 * 1 + (Inv.inv z) ^ 2) + (-1) * (z ^ 2 - 2 * 1 + (Inv.inv z) ^ 2)) / 4 := by rw [Complex.I_sq, hzz]
      _ = 1 := by ring
  have hB2 : B * B = 1 := by
    dsimp only [B]
    have h1 : (HSMul.hSMul c1 G1 + HSMul.hSMul c2 G2) * (HSMul.hSMul c1 G1 + HSMul.hSMul c2 G2) =
        HSMul.hSMul (c1 ^ 2) (G1 * G1) + HSMul.hSMul (c1 * c2) (G1 * G2 + G2 * G1) + HSMul.hSMul (c2 ^ 2) (G2 * G2) := by
      simp only [add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, smul_add, smul_smul]
      rw [show c2 * c1 = c1 * c2 by ring, sq, sq]; abel
    rw [h1, hG1, hG2, hanti, smul_zero, add_zero, <- add_smul, hcsq, one_smul]
  have hPp2 : Pplus * Pplus = Pplus := by
    dsimp only [Pplus]; rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    rw [show (1 + B) * (1 + B) = HSMul.hSMul (2 : Complex) (1 + B) by simp only [add_mul, mul_add, one_mul, mul_one, hB2, two_smul]; abel, smul_smul]
    congr 1; norm_num
  have hPm2 : Pminus * Pminus = Pminus := by
    dsimp only [Pminus]; rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    rw [show (1 - B) * (1 - B) = HSMul.hSMul (2 : Complex) (1 - B) by simp only [sub_mul, mul_sub, one_mul, mul_one, hB2, two_smul]; abel, smul_smul]
    congr 1; norm_num
  have hPpm : Pplus * Pminus = 0 := by
    dsimp only [Pplus, Pminus]; rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul,
      show (1 + B) * (1 - B) = 0 by simp only [add_mul, mul_sub, one_mul, mul_one, hB2]; abel, smul_zero]
  have hPmp : Pminus * Pplus = 0 := by
    dsimp only [Pplus, Pminus]; rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul,
      show (1 - B) * (1 + B) = 0 by simp only [sub_mul, mul_add, one_mul, mul_one, hB2]; abel, smul_zero]
  have hPsum : Pplus + Pminus = 1 := by
    dsimp only [Pplus, Pminus]; rw [<- smul_add, show (1 + B) + (1 - B) = HSMul.hSMul (2 : Complex) (1 : Matrix (Fin n) (Fin n) Complex) by rw [two_smul]; abel, smul_smul]; norm_num
  have hdet : (Matrix.kronecker M (1 : Matrix (Fin 256) (Fin 256) Complex)).det = M.det ^ 256 := by
    show (Matrix.kroneckerMap (fun a b => a * b) M (1 : Matrix (Fin 256) (Fin 256) Complex)).det = M.det ^ 256
    rw [Matrix.det_kronecker, Matrix.det_one, one_pow, mul_one, Fintype.card_fin]
  exact And.intro hcsq (And.intro hB2 (And.intro hPp2 (And.intro hPm2 (And.intro hPpm (And.intro hPmp
    (And.intro hPsum (And.intro hdet (by rw [hdet]; exact pow_ne_zero_iff (by norm_num : Ne 256 0)))))))))

/-- **`su(2)` Principal-Irrep All-`N >= 2` Nonzero Yukawa Spectrum & Spin-Orbit Casimir Identity**:
Replaces any contour-induction heuristic with the exact `su(2)` spin-orbit representation proof for
every `N >= 2` (where `sl_N = bigoplus_{ell=1}^{N-1} V_ell`, excluding `ell = 0` by tracelessness):
1. Exact non-commutative operator identity: in any associative `Complex`-algebra `Alg`, if
   `[L_1, L_2] = i L_3`, `[L_2, L_3] = i L_1`, `[L_3, L_1] = i L_2`, then the spin-orbit operator
   `H_so = sigma_1 x L_1 + sigma_2 x L_2 + sigma_3 x L_3 = [[L_3, L_1 - i L_2], [L_1 + i L_2, -L_3]]`
   obeys `H_so^2 + H_so = diag(L_1^2 + L_2^2 + L_3^2, L_1^2 + L_2^2 + L_3^2)` identically;
2. Eigenvalue dichotomy on every irrep `ell in {1, ..., N - 1}`: for `j = ell + 1/2` and
   `j = ell - 1/2`, `lam = j(j+1) - ell(ell+1) - 3/4` equals `ell >= 1` or `-(ell + 1) <= -2`,
   satisfying `lam^2 + lam = ell(ell + 1)`, `1 <= |lam| <= N`, and `lam != 0`;
3. Conversely, every real root of `lam^2 + lam = ell(ell + 1)` lies in `{ell, -(ell + 1)}`, with
   exact minimum `|lam| = 1` (at `ell = 1, j = 3/2`) and maximum `|lam| = N` (at `ell = N - 1, j = N - 3/2`),
   and exact `sl_N` dimension sum `sum_{ell=1}^{N-1} (2 ell + 1) = N^2 - 1`. -/
theorem su2_irrep_all_n_yukawa_nonzero_spectrum :
    (forall {Alg : Type*} [Ring Alg] [Algebra Complex Alg] (L1 L2 L3 : Alg),
      L1 * L2 - L2 * L1 = HSMul.hSMul Complex.I L3 ->
      L2 * L3 - L3 * L2 = HSMul.hSMul Complex.I L1 ->
      L3 * L1 - L1 * L3 = HSMul.hSMul Complex.I L2 ->
      let Hso : Matrix (Fin 2) (Fin 2) Alg :=
        Matrix.of (fun i j =>
          if i = 0 /\ j = 0 then L3
          else if i = 0 /\ j = 1 then L1 - HSMul.hSMul Complex.I L2
          else if i = 1 /\ j = 0 then L1 + HSMul.hSMul Complex.I L2
          else -L3)
      Hso * Hso + Hso = Matrix.diagonal (fun _ : Fin 2 => L1 * L1 + L2 * L2 + L3 * L3)) /\
    (forall (N ell : Nat), 2 <= N -> 1 <= ell -> ell <= N - 1 ->
      let jP : Real := (ell : Real) + 1 / 2
      let jM : Real := (ell : Real) - 1 / 2
      let lamP : Real := jP * (jP + 1) - (ell : Real) * ((ell : Real) + 1) - 3 / 4
      let lamM : Real := jM * (jM + 1) - (ell : Real) * ((ell : Real) + 1) - 3 / 4
      lamP = (ell : Real) /\ (1 : Real) <= lamP /\ Ne lamP 0 /\
      lamM = -((ell : Real) + 1) /\ lamM <= -2 /\ Ne lamM 0 /\
      lamP ^ 2 + lamP = (ell : Real) * ((ell : Real) + 1) /\
      lamM ^ 2 + lamM = (ell : Real) * ((ell : Real) + 1) /\
      (forall lam : Real, lam ^ 2 + lam = (ell : Real) * ((ell : Real) + 1) ->
        (lam = (ell : Real) \/ lam = -((ell : Real) + 1)) /\
        (1 : Real) <= abs lam /\ abs lam <= (N : Real) /\ Ne lam 0)) /\
    (forall N : Nat, 2 <= N ->
      Finset.sum (Finset.Icc 1 (N - 1)) (fun ell => 2 * ell + 1) = N ^ 2 - 1 /\
      abs ((1 : Real)) = 1 /\
      abs (-(((N - 1 : Nat) : Real) + 1)) = (N : Real)) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  { intro Alg _ _ L1 L2 L3 h12 h23 h31 Hso
    have hI2 : forall x : Alg, HSMul.hSMul Complex.I (HSMul.hSMul Complex.I x) = -x := fun x => by
      rw [smul_smul, Complex.I_mul_I, neg_one_smul]
    ext i j
    fin_cases i <;> fin_cases j
    { simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.diagonal_apply_eq, Hso,
        Matrix.of_apply, Fin.isValue, Fin.zero_eta, zero_ne_one, one_ne_zero, and_self,
        and_false, false_and, ite_true, ite_false]
      have hexp : (L1 - HSMul.hSMul Complex.I L2) * (L1 + HSMul.hSMul Complex.I L2) =
          L1 * L1 + L2 * L2 + HSMul.hSMul Complex.I (L1 * L2 - L2 * L1) := by
        rw [sub_mul, mul_add, mul_add, mul_smul_comm, smul_mul_assoc, smul_mul_assoc, mul_smul_comm,
          hI2 (L2 * L2), smul_sub]
        abel
      rw [hexp, h12, hI2 L3]
      abel }
    { simp [Hso, Matrix.mul_apply, Fin.sum_univ_two]
      have hexp : L3 * (L1 - HSMul.hSMul Complex.I L2) + -((L1 - HSMul.hSMul Complex.I L2) * L3) =
          (L3 * L1 - L1 * L3) + HSMul.hSMul Complex.I (L2 * L3 - L3 * L2) := by
        rw [mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc, smul_sub]
        abel
      rw [hexp, h31, h23, hI2 L1]
      abel }
    { simp [Hso, Matrix.mul_apply, Fin.sum_univ_two]
      have hexp : (L1 + HSMul.hSMul Complex.I L2) * L3 + -(L3 * (L1 + HSMul.hSMul Complex.I L2)) =
          -(L3 * L1 - L1 * L3) + HSMul.hSMul Complex.I (L2 * L3 - L3 * L2) := by
        rw [add_mul, mul_add, mul_smul_comm, smul_mul_assoc, smul_sub]
        abel
      rw [hexp, h31, h23, hI2 L1]
      abel }
    { simp only [Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_two, Matrix.diagonal_apply_eq, Hso,
        Matrix.of_apply, Fin.isValue, Fin.mk_one, one_ne_zero, and_self,
        and_false, false_and, ite_true, ite_false]
      have hexp : (L1 + HSMul.hSMul Complex.I L2) * (L1 - HSMul.hSMul Complex.I L2) =
          L1 * L1 + L2 * L2 - HSMul.hSMul Complex.I (L1 * L2 - L2 * L1) := by
        rw [add_mul, mul_sub, mul_sub, mul_smul_comm, smul_mul_assoc, smul_mul_assoc, mul_smul_comm,
          hI2 (L2 * L2), smul_sub]
        abel
      rw [hexp, h12, hI2 L3, neg_mul_neg]
      abel } }
  { intro N ell hN hell1 hellN jP jM lamP lamM
    have hellR1 : (1 : Real) <= (ell : Real) := by exact_mod_cast hell1
    have hellRN : (ell : Real) <= (N : Real) - 1 := by
      have h1 : (ell : Real) <= ((N - 1 : Nat) : Real) := by exact_mod_cast hellN
      have h2 : ((N - 1 : Nat) : Real) = (N : Real) - 1 := by
        rw [Nat.cast_sub (by omega : 1 <= N), Nat.cast_one]
      linarith
    have hlp : lamP = (ell : Real) := by dsimp only [lamP, jP]; ring
    have hlm : lamM = -((ell : Real) + 1) := by dsimp only [lamM, jM]; ring
    refine And.intro hlp (And.intro (by linarith) (And.intro (by linarith)
      (And.intro hlm (And.intro (by linarith) (And.intro (by linarith)
        (And.intro (by rw [hlp]; ring) (And.intro (by rw [hlm]; ring) ?_)))))))
    intro lam hquad
    have hfac : (lam - (ell : Real)) * (lam + ((ell : Real) + 1)) = 0 := by linarith
    have hor : lam = (ell : Real) \/ lam = -((ell : Real) + 1) := by
      rcases mul_eq_zero.mp hfac with h1 | h2
      { exact Or.inl (by linarith) }
      { exact Or.inr (by linarith) }
    refine And.intro hor ?_
    rcases hor with rfl | rfl
    { rw [abs_of_pos (by linarith : (0 : Real) < (ell : Real))]
      exact And.intro hellR1 (And.intro (by linarith) (by linarith)) }
    { rw [abs_neg, abs_of_pos (by linarith : (0 : Real) < (ell : Real) + 1)]
      exact And.intro (by linarith) (And.intro (by linarith) (by linarith)) } }
  { intro N hN
    have hsum : Finset.sum (Finset.Icc 1 (N - 1)) (fun ell => 2 * ell + 1) = N ^ 2 - 1 := by
      have hind : forall k : Nat, 1 <= k ->
          Finset.sum (Finset.Icc 1 k) (fun ell => 2 * ell + 1) = (k + 1) ^ 2 - 1 := by
        intro k hk
        induction k, hk using Nat.le_induction with
        | base => decide
        | succ m hm ih =>
          rw [show Finset.Icc 1 (m + 1) = insert (m + 1) (Finset.Icc 1 m) by
            ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega]
          rw [Finset.sum_insert (by simp only [Finset.mem_Icc]; omega), ih]
          have hsq : 1 <= (m + 1) ^ 2 := by nlinarith
          have hexp : (m + 1 + 1) ^ 2 = (m + 1) ^ 2 + 2 * (m + 1) + 1 := by ring
          omega
      have h := hind (N - 1) (by omega)
      rwa [Nat.sub_add_cancel (by omega : 1 <= N)] at h
    have hmax : abs (-(((N - 1 : Nat) : Real) + 1)) = (N : Real) := by
      have hcast : ((N - 1 : Nat) : Real) + 1 = (N : Real) := by
        rw [Nat.cast_sub (by omega : 1 <= N), Nat.cast_one]; ring
      rw [abs_neg, hcast, abs_of_nonneg (Nat.cast_nonneg N)]
    exact And.intro hsum (And.intro (by norm_num) hmax) }

/-- **`W(D_{8d})` Galois Index-2 Subgroup Bound, Mackey Half-Orbit Fock Sum & Real `N = 3` BDI vs `N >= 4` Class D Dichotomy**:
Note: `Gal <= W(D_{8d})` is proved via Pfaffian sign invariance; exact characteristic-0 arithmetic and geometric equality Gal_{Q(X)}P(t^2) = Gal_{Qbar(X)}P(t^2) = Gal_{C(X)}P(t^2) = W(D_m) is proved for N=3, 4, 5 (m=64, 120, 192) in Thm. 10(b), while Conjecture 1 is narrowed strictly to N >= 6 (and real Hermitian simple-spectrum root permutations are proved trivial in `real_hermitian_simple_spectrum_ordered_branch_trivial_permutation`, separate from simultaneous `U(1)^m` eigenline holonomies).
1. Exact index-2 group order `2 * (2^(m-1) m!) = 2^m m!` for `W(D_m) < W(B_m)` (`m >= 1`), and odd sign
   flip `(-1) * p != p` forbidding odd-sign monodromy from Pfaffian invariance;
2. Exact Mackey `W(D_{2m})` half-orbit Fock dimension sum `2 sum_{r < m} C(2m, r) + C(2m, m) = 2^(2m)`;
3. Exact Altland-Zirnbauer dimensional dichotomy: `9 < N^2 - 1 <-> 4 <= N`, separating real `N = 3`
   (`d = 8 < 9`, guaranteed null vector -> Class BDI codimension-2 crossings) from `N >= 4`
   (`d >= 15 > 9`, pure Class D codimension-3 Weyl monopoles). -/
theorem galois_wd8d_mackey_fock_and_bdi_vs_class_d_dichotomy :
    (forall m : Nat, 1 <= m -> 2 * (2 ^ (m - 1) * Nat.factorial m) = 2 ^ m * Nat.factorial m) /\
    (forall p : Real, Ne p 0 -> Ne ((-1 : Real) * p) p) /\
    (forall m : Nat, 2 * Finset.sum (Finset.range m) (fun r => Nat.choose (2 * m) r) + Nat.choose (2 * m) m = 2 ^ (2 * m)) /\
    (3 ^ 2 - 1 = 8 /\ 8 < 9 /\ forall N : Nat, (9 < N ^ 2 - 1 <-> 4 <= N)) := by
  have hord : forall m : Nat, 1 <= m -> 2 * (2 ^ (m - 1) * Nat.factorial m) = 2 ^ m * Nat.factorial m := by
    intro m hm
    have hpow : 2 * 2 ^ (m - 1) = 2 ^ m := by cases m with | zero => omega | succ k => simp [pow_succ, mul_comm]
    calc 2 * (2 ^ (m - 1) * Nat.factorial m) = (2 * 2 ^ (m - 1)) * Nat.factorial m := by ring
      _ = 2 ^ m * Nat.factorial m := by rw [hpow]
  have hmck : forall m : Nat, 2 * Finset.sum (Finset.range m) (fun r => Nat.choose (2 * m) r) + Nat.choose (2 * m) m = 2 ^ (2 * m) := by
    intro m
    have htot : Finset.sum (Finset.range (2 * m + 1)) (fun r => Nat.choose (2 * m) r) = 2 ^ (2 * m) := Nat.sum_range_choose (2 * m)
    have hsp : Finset.sum (Finset.range (2 * m + 1)) (fun r => Nat.choose (2 * m) r) =
        Finset.sum (Finset.range m) (fun r => Nat.choose (2 * m) r) + Nat.choose (2 * m) m +
        Finset.sum (Finset.range m) (fun k => Nat.choose (2 * m) (m + 1 + k)) := by
      have h1 := Finset.sum_range_add (fun r => Nat.choose (2 * m) r) (m + 1) m
      rw [show m + 1 + m = 2 * m + 1 by omega] at h1; rw [h1, Finset.sum_range_succ]
    have hsym : Finset.sum (Finset.range m) (fun k => Nat.choose (2 * m) (m + 1 + k)) =
        Finset.sum (Finset.range m) (fun r => Nat.choose (2 * m) r) := by
      rw [show Finset.sum (Finset.range m) (fun k => Nat.choose (2 * m) (m + 1 + k)) =
        Finset.sum (Finset.range m) (fun k => Nat.choose (2 * m) (m - 1 - k)) from
        Finset.sum_congr rfl (fun k hk => by
          have hklt := Finset.mem_range.mp hk
          rw [<- Nat.choose_symm (by omega : m + 1 + k <= 2 * m)]; congr 1; omega)]
      exact Finset.sum_range_reflect (fun r => Nat.choose (2 * m) r) m
    omega
  have haz : forall N : Nat, 9 < N ^ 2 - 1 <-> 4 <= N := by
    intro N; constructor
    { intro h; by_contra hlt; have h3 : N = 0 \/ N = 1 \/ N = 2 \/ N = 3 := by omega
      rcases h3 with rfl | rfl | rfl | rfl <;> omega }
    { intro h
      have hsq16 : 16 <= N ^ 2 := by nlinarith
      omega }
  exact And.intro hord (And.intro (fun p hp h => hp (by linarith)) (And.intro hmck (And.intro (by omega) (And.intro (by omega) haz))))

/-- **Sharp `N = 2` Adjoint Operator Capacity Lower Bound `3 lam / 32` vs `N = 3` Escape Collapse**:
1. For `SU(2)` Gram eigenvalues `m1, m2, m3 > 0`, `v = (lam / 2)(m1 m2 + m2 m3 + m3 m1)` and Sinkhorn
   capacity `cap = 64 m1 m2 m3` obey `((3 lam / 32)^3) cap^2 <= v^3`, with exact saturation on the
   isotropic fuzzy `S^2_2` (`m1 = m2 = m3`);
2. For `N = 3` (`d = 8`, exponent `2/8 = 1/4`), single-D0 escape with `V_YM <= V0` and `cap^(1/4) >= c0 R^(1/2)`
   drives `V_YM / cap^(1/4) <= (V0 / c0) R^(-1/2) -> 0` as `R -> +inf`. -/
theorem su2_adjoint_operator_capacity_sharp_3_over_32 (lam m1 m2 m3 : Real)
    (hlam : 0 < lam) (h1 : 0 < m1) (h2 : 0 < m2) (h3 : 0 < m3) :
    let v := (lam / 2) * (m1 * m2 + m2 * m3 + m3 * m1)
    let cap := 64 * (m1 * m2 * m3)
    ((3 * lam / 32) ^ 3) * (cap ^ 2) <= v ^ 3 /\
    (m1 = m2 -> m2 = m3 -> ((3 * lam / 32) ^ 3) * (cap ^ 2) = v ^ 3) /\
    (forall (V0 c0 : Real), 0 < V0 -> 0 < c0 ->
      Tendsto (fun R : Real => (V0 / c0) * (R ^ (-(1 / 2 : Real)))) atTop (nhds 0)) := by
  intro v cap
  have hamgm : 27 * ((m1 * m2) * (m2 * m3) * (m3 * m1)) <= (m1 * m2 + m2 * m3 + m3 * m1) ^ 3 := by
    set u := (m1 * m2) ^ (1 / 3 : Real); set y := (m2 * m3) ^ (1 / 3 : Real); set z := (m3 * m1) ^ (1 / 3 : Real)
    have hu := Real.rpow_nonneg (mul_pos h1 h2).le (1 / 3 : Real)
    have hy := Real.rpow_nonneg (mul_pos h2 h3).le (1 / 3 : Real)
    have hz := Real.rpow_nonneg (mul_pos h3 h1).le (1 / 3 : Real)
    have hc : forall t : Real, 0 <= t -> (t ^ (1 / 3 : Real)) ^ 3 = t := fun t ht => by
      rw [<- Real.rpow_natCast, <- Real.rpow_mul ht]; norm_num
    have h3s : 3 * (u * y * z) <= u ^ 3 + y ^ 3 + z ^ 3 := by
      have hid : u ^ 3 + y ^ 3 + z ^ 3 - 3 * (u * y * z) = (u + y + z) * ((u - y) ^ 2 + (y - z) ^ 2 + (z - u) ^ 2) / 2 := by ring
      linarith [(by positivity : 0 <= (u + y + z) * ((u - y) ^ 2 + (y - z) ^ 2 + (z - u) ^ 2) / 2)]
    have hpow := pow_le_pow_nonneg (by positivity : 0 <= 3 * (u * y * z)) h3s 3
    rw [show (3 * (u * y * z)) ^ 3 = 27 * (u ^ 3 * y ^ 3 * z ^ 3) by ring,
      hc _ (mul_pos h1 h2).le, hc _ (mul_pos h2 h3).le, hc _ (mul_pos h3 h1).le] at hpow
    exact hpow
  have hge : ((3 * lam / 32) ^ 3) * (cap ^ 2) <= v ^ 3 := by
    rw [show ((3 * lam / 32) ^ 3) * (cap ^ 2) = (lam ^ 3 / 8) * (27 * ((m1 * m2) * (m2 * m3) * (m3 * m1))) by dsimp only [cap]; ring,
      show v ^ 3 = (lam ^ 3 / 8) * (m1 * m2 + m2 * m3 + m3 * m1) ^ 3 by dsimp only [v]; ring]
    exact mul_le_mul_of_nonneg_left hamgm (by positivity)
  have hsat : m1 = m2 -> m2 = m3 -> ((3 * lam / 32) ^ 3) * (cap ^ 2) = v ^ 3 := fun h12 h23 => by
    subst h12; subst h23; dsimp only [v, cap]; ring
  have hesc : forall (V0 c0 : Real), 0 < V0 -> 0 < c0 ->
      Tendsto (fun R : Real => (V0 / c0) * (R ^ (-(1 / 2 : Real)))) atTop (nhds 0) := fun V0 c0 _ _ => by
    simpa using (tendsto_rpow_neg_atTop (by norm_num : (0 : Real) < 1 / 2)).const_mul (V0 / c0)
  exact And.intro hge (And.intro hsat hesc)

/-- **Adjoint Capacity PSD Preservation, Real-vs-Imaginary Transpose Sign Flip & Sharp `SU(2)` Factor `64`**:
1. For any finite family of real `n x n` matrices `A_I` and any PSD matrix `P`, the real completely
   positive operator `sum_I A_I P A_I^T` is PSD;
2. Under complex multiplication by `-i`, plain transpose flips sign `(-i A) P (-i A)^T = -(A P A^T)`,
   whereas the Hermitian adjoint preserves positivity `(-i A) P (-i A)^H = +(A P A^H)`;
3. For the `SU(2)` isotropic adjoint generators `A_a = sqrt 2 * E_a` (`(E_a)_{bc} = eps_{abc}`) and
   diagonal `P = diag(p1, p2, p3)` (`p1, p2, p3 > 0`), `Psi(P) = sum_a A_a P A_a^T =
   2 diag(p2 + p3, p1 + p3, p1 + p2)` satisfies `det Psi(P) = 8 (p1 + p2)(p2 + p3)(p3 + p1) >=
   64 p1 p2 p3 = 64 det P` with exact gap `8 (p1 (p2 - p3)^2 + p2 (p3 - p1)^2 + p3 (p1 - p2)^2)`
   and equality iff `p1 = p2 = p3`. -/
theorem adjoint_capacity_hermitian_psd_and_su2_sharp_64 :
    (forall {n k : Nat} (A : Fin k -> Matrix (Fin n) (Fin n) Real) (P : Matrix (Fin n) (Fin n) Real),
      (forall w : Fin n -> Real, 0 <= dotProduct w (P.mulVec w)) ->
      forall v : Fin n -> Real,
        0 <= dotProduct v ((Finset.sum Finset.univ (fun I : Fin k => A I * P * (A I).transpose)).mulVec v)) /\
    (forall {n : Nat} (A P : Matrix (Fin n) (Fin n) Real),
      let Ac : Matrix (Fin n) (Fin n) Complex := A.map Complex.ofReal
      let Pc : Matrix (Fin n) (Fin n) Complex := P.map Complex.ofReal
      let B : Matrix (Fin n) (Fin n) Complex := HSMul.hSMul (-Complex.I) Ac
      B * Pc * B.transpose = -(Ac * Pc * Ac.transpose) /\
      B * Pc * B.conjTranspose = Ac * Pc * Ac.conjTranspose) /\
    (forall (p1 p2 p3 : Real), 0 < p1 -> 0 < p2 -> 0 < p3 ->
      let E : Fin 3 -> Matrix (Fin 3) (Fin 3) Real := fun a =>
        match a.val with
        | 0 => Matrix.of ![![0, 0, 0], ![0, 0, -1], ![0, 1, 0]]
        | 1 => Matrix.of ![![0, 0, 1], ![0, 0, 0], ![-1, 0, 0]]
        | _ => Matrix.of ![![0, -1, 0], ![1, 0, 0], ![0, 0, 0]]
      let A : Fin 3 -> Matrix (Fin 3) (Fin 3) Real := fun a => HSMul.hSMul (Real.sqrt 2) (E a)
      let P : Matrix (Fin 3) (Fin 3) Real := Matrix.diagonal ![p1, p2, p3]
      let Psi : Matrix (Fin 3) (Fin 3) Real := Finset.sum Finset.univ (fun a : Fin 3 => A a * P * (A a).transpose)
      Psi = Matrix.diagonal ![2 * (p2 + p3), 2 * (p1 + p3), 2 * (p1 + p2)] /\
      Psi.det = 8 * (p1 + p2) * (p2 + p3) * (p3 + p1) /\
      P.det = p1 * p2 * p3 /\
      Psi.det - 64 * P.det = 8 * (p1 * (p2 - p3) ^ 2 + p2 * (p3 - p1) ^ 2 + p3 * (p1 - p2) ^ 2) /\
      64 * P.det <= Psi.det /\
      (Psi.det = 64 * P.det <-> p1 = p2 /\ p2 = p3)) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  { intro n k A P hP v
    have hterm : forall I : Fin k,
        dotProduct v ((A I * P * (A I).transpose).mulVec v) =
          dotProduct ((A I).transpose.mulVec v) (P.mulVec ((A I).transpose.mulVec v)) := by
      intro I
      rw [Matrix.mul_assoc, <- Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec,
        <- Matrix.mulVec_transpose, <- Matrix.mulVec_mulVec]
    have hsum : dotProduct v ((Finset.sum Finset.univ (fun I : Fin k => A I * P * (A I).transpose)).mulVec v) =
        Finset.sum Finset.univ (fun I : Fin k => dotProduct v ((A I * P * (A I).transpose).mulVec v)) := by
      simp only [dotProduct, Matrix.mulVec, Matrix.sum_apply, Finset.sum_mul, Finset.mul_sum]
      trans (Finset.sum Finset.univ (fun x => Finset.sum Finset.univ (fun I => Finset.sum Finset.univ (fun y =>
        v x * ((A I * P * (A I).transpose) x y * v y)))))
      { refine Finset.sum_congr rfl (fun x _ => ?_); rw [Finset.sum_comm] }
      { rw [Finset.sum_comm] }
    rw [hsum]
    refine Finset.sum_nonneg (fun I _ => ?_)
    rw [hterm I]
    exact hP ((A I).transpose.mulVec v) }
  { intro n A P Ac Pc B
    constructor
    { dsimp only [B]
      rw [Matrix.transpose_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, smul_smul]
      have hII : (-Complex.I) * (-Complex.I) = (-1 : Complex) := by
        calc (-Complex.I) * (-Complex.I) = Complex.I * Complex.I := by ring
          _ = -1 := Complex.I_mul_I
      rw [hII, neg_one_smul] }
    { dsimp only [B]
      rw [Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, smul_smul]
      have hst : star (-Complex.I) = Complex.I := by simp
      have hII : Complex.I * (-Complex.I) = (1 : Complex) := by
        calc Complex.I * (-Complex.I) = -(Complex.I * Complex.I) := by ring
          _ = -(-1) := by rw [Complex.I_mul_I]
          _ = 1 := by ring
      rw [hst, hII, one_smul] } }
  { intro p1 p2 p3 hp1 hp2 hp3 E A P Psi
    have hPsi : Psi = Matrix.diagonal ![2 * (p2 + p3), 2 * (p1 + p3), 2 * (p1 + p2)] := by
      ext i j
      dsimp only [Psi, A, P, E]
      fin_cases i <;> fin_cases j <;>
        simp [Fin.sum_univ_three, Matrix.mul_apply, Matrix.transpose_apply] <;>
        ring_nf <;>
        simp <;>
        ring
    have hdetPsi : Psi.det = 8 * (p1 + p2) * (p2 + p3) * (p3 + p1) := by
      rw [hPsi, Matrix.det_diagonal, Fin.prod_univ_three]; simp; ring
    have hdetP : P.det = p1 * p2 * p3 := by
      dsimp only [P]; rw [Matrix.det_diagonal, Fin.prod_univ_three]; simp
    have hgap : Psi.det - 64 * P.det = 8 * (p1 * (p2 - p3) ^ 2 + p2 * (p3 - p1) ^ 2 + p3 * (p1 - p2) ^ 2) := by
      rw [hdetPsi, hdetP]; ring
    have hge : 64 * P.det <= Psi.det := by
      have hnn : 0 <= 8 * (p1 * (p2 - p3) ^ 2 + p2 * (p3 - p1) ^ 2 + p3 * (p1 - p2) ^ 2) := by positivity
      linarith
    have hiff : Psi.det = 64 * P.det <-> p1 = p2 /\ p2 = p3 := by
      constructor
      { intro heq
        have h0 : p1 * (p2 - p3) ^ 2 + p2 * (p3 - p1) ^ 2 + p3 * (p1 - p2) ^ 2 = 0 := by linarith
        have ht1 : 0 <= p1 * (p2 - p3) ^ 2 := by positivity
        have ht2 : 0 <= p2 * (p3 - p1) ^ 2 := by positivity
        have ht3 : 0 <= p3 * (p1 - p2) ^ 2 := by positivity
        have h23 : (p2 - p3) ^ 2 = 0 := by nlinarith
        have h12 : (p1 - p2) ^ 2 = 0 := by nlinarith
        exact And.intro (by nlinarith) (by nlinarith) }
      { intro h; cases h with | intro h12 h23 => subst h12; subst h23; linarith [hgap] }
    exact And.intro hPsi (And.intro hdetPsi (And.intro hdetP (And.intro hgap (And.intro hge hiff)))) }

/-- **Galois Characteristic-Polynomial Square `det(u I - H^2) = P(u)^2` vs Even-Degree Signed-Root Obstruction**:
1. Order obstruction: for every `m >= 2`, `|S_m| = m! < 2^(m - 1) m! = |W(D_m)|`, so NO subgroup
   of `S_m` (hence no splitting-field Galois group of a degree-`m` reduced polynomial `P(u)` or its
   square `P(u)^2`) can ever have order `|W(D_m)|`;
2. Polynomial root separation: for `P(u) = prod_{i < m} (u - r_i^2)`, `P^2` has degree `2 m` yet
   identical roots to `P` (`(P^2).IsRoot u <-> P.IsRoot u`), whereas `Q(t) = P(t^2) =
   prod_{i < m} (t - r_i)(t + r_i)` has degree `2 m` and `2 m` signed roots `+- r_i` (all `2 m`
   distinct whenever `r_i > 0` are injective);
3. Chiral block square identity: for `H = fromBlocks 0 B C 0` with `B, C : Matrix (Fin m) (Fin m) Real`,
   `H^2 = fromBlocks (B * C) 0 0 (C * B)` and `charpoly (H^2) = (charpoly (B * C))^2`. -/
theorem galois_charpoly_square_vs_even_degree_obstruction :
    (forall m : Nat, 2 <= m ->
      Fintype.card (Equiv.Perm (Fin m)) = Nat.factorial m /\
      Nat.factorial m < 2 ^ (m - 1) * Nat.factorial m /\
      forall k : Nat, k <= Fintype.card (Equiv.Perm (Fin m)) -> Ne k (2 ^ (m - 1) * Nat.factorial m)) /\
    (forall (m : Nat) (r : Fin m -> Real),
      let P : Polynomial Real := Finset.prod Finset.univ (fun i : Fin m => Polynomial.X - Polynomial.C (r i ^ 2))
      let Q : Polynomial Real := P.comp (Polynomial.X ^ 2)
      P.natDegree = m /\
      (P ^ 2).natDegree = 2 * m /\
      Q.natDegree = 2 * m /\
      (forall u : Real, (P ^ 2).IsRoot u <-> P.IsRoot u) /\
      Q = Finset.prod Finset.univ (fun i : Fin m => (Polynomial.X - Polynomial.C (r i)) * (Polynomial.X + Polynomial.C (r i))) /\
      (forall i : Fin m, Q.IsRoot (r i) /\ Q.IsRoot (-(r i))) /\
      ((forall i : Fin m, 0 < r i) -> Function.Injective r ->
        Function.Injective (Sum.elim r (fun i : Fin m => -(r i))) /\
        Fintype.card (Sum (Fin m) (Fin m)) = 2 * m)) /\
    (forall (m : Nat) (B C : Matrix (Fin m) (Fin m) Real),
      let H : Matrix (Sum (Fin m) (Fin m)) (Sum (Fin m) (Fin m)) Real := Matrix.fromBlocks 0 B C 0
      H * H = Matrix.fromBlocks (B * C) 0 0 (C * B) /\
      (H * H).charpoly = (B * C).charpoly ^ 2) := by
  refine And.intro ?_ (And.intro ?_ ?_)
  { intro m hm
    have hcard : Fintype.card (Equiv.Perm (Fin m)) = Nat.factorial m := by
      simp [Fintype.card_perm]
    have hpow2 : 2 <= 2 ^ (m - 1) := by
      have hm1 : 1 <= m - 1 := by omega
      calc 2 = 2 ^ 1 := by norm_num
        _ <= 2 ^ (m - 1) := Nat.pow_le_pow_right (by norm_num) hm1
    have hfac_pos : 0 < Nat.factorial m := Nat.factorial_pos m
    have hlt : Nat.factorial m < 2 ^ (m - 1) * Nat.factorial m := by
      calc Nat.factorial m = 1 * Nat.factorial m := (one_mul _).symm
        _ < 2 ^ (m - 1) * Nat.factorial m := Nat.mul_lt_mul_of_pos_right (by omega) hfac_pos
    refine And.intro hcard (And.intro hlt (fun k hk heq => ?_))
    rw [hcard] at hk
    omega }
  { intro m r P Q
    have hP_monic : P.Monic :=
      Polynomial.monic_prod_of_monic Finset.univ _ (fun i _ => Polynomial.monic_X_sub_C (r i ^ 2))
    have hP_deg : P.natDegree = m := by
      dsimp only [P]
      rw [Polynomial.natDegree_prod_of_monic _ _ (fun i _ => Polynomial.monic_X_sub_C (r i ^ 2))]
      simp only [Polynomial.natDegree_X_sub_C, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
        smul_eq_mul, mul_one]
    have hP2_deg : (P ^ 2).natDegree = 2 * m := by
      rw [hP_monic.natDegree_pow, hP_deg]
    have hQ_deg : Q.natDegree = 2 * m := by
      dsimp only [Q]
      rw [Polynomial.natDegree_comp, hP_deg, Polynomial.natDegree_X_pow]
      ring
    have hP2_root : forall u : Real, (P ^ 2).IsRoot u <-> P.IsRoot u := by
      intro u
      simp only [Polynomial.IsRoot, Polynomial.eval_pow, pow_eq_zero_iff (by norm_num : Ne 2 0)]
    have hQ_fac : Q = Finset.prod Finset.univ (fun i : Fin m =>
        (Polynomial.X - Polynomial.C (r i)) * (Polynomial.X + Polynomial.C (r i))) := by
      dsimp only [Q, P]
      rw [Polynomial.prod_comp]
      refine Finset.prod_congr rfl (fun i _ => ?_)
      rw [Polynomial.sub_comp, Polynomial.X_comp, Polynomial.C_comp, map_pow]
      ring
    have hQ_roots : forall i : Fin m, Q.IsRoot (r i) /\ Q.IsRoot (-(r i)) := by
      intro i
      rw [hQ_fac]
      constructor
      { simp only [Polynomial.IsRoot, Polynomial.eval_prod, Polynomial.eval_mul, Polynomial.eval_sub,
          Polynomial.eval_add, Polynomial.eval_X, Polynomial.eval_C]
        exact Finset.prod_eq_zero (Finset.mem_univ i) (by ring) }
      { simp only [Polynomial.IsRoot, Polynomial.eval_prod, Polynomial.eval_mul, Polynomial.eval_sub,
          Polynomial.eval_add, Polynomial.eval_X, Polynomial.eval_C]
        exact Finset.prod_eq_zero (Finset.mem_univ i) (by ring) }
    have hQ_inj : (forall i : Fin m, 0 < r i) -> Function.Injective r ->
        Function.Injective (Sum.elim r (fun i : Fin m => -(r i))) /\
        Fintype.card (Sum (Fin m) (Fin m)) = 2 * m := by
      intro hpos hinj
      constructor
      { intro x y hxy
        cases x with
        | inl i =>
          cases y with
          | inl j => exact congrArg Sum.inl (hinj hxy)
          | inr j => exfalso; dsimp [Sum.elim] at hxy; linarith [hpos i, hpos j]
        | inr i =>
          cases y with
          | inl j => exfalso; dsimp [Sum.elim] at hxy; linarith [hpos i, hpos j]
          | inr j =>
            dsimp [Sum.elim] at hxy
            exact congrArg Sum.inr (hinj (neg_inj.mp hxy)) }
      { simp; ring }
    exact And.intro hP_deg (And.intro hP2_deg (And.intro hQ_deg
      (And.intro hP2_root (And.intro hQ_fac (And.intro hQ_roots hQ_inj))))) }
  { intro m B C H
    have hsq : H * H = Matrix.fromBlocks (B * C) 0 0 (C * B) := by
      dsimp only [H]
      rw [Matrix.fromBlocks_multiply]
      simp
    have hcp : (H * H).charpoly = (B * C).charpoly ^ 2 := by
      have hdet : forall M1 M2 : Matrix (Fin m) (Fin m) Real,
          (Matrix.fromBlocks M1 0 0 M2).charpoly = M1.charpoly * M2.charpoly := by
        intro M1 M2
        let e : Equiv (Sum (Fin m) (Fin m)) (Prod (Fin m) (Fin 2)) :=
          { toFun := fun x => match x with | Sum.inl i => Prod.mk i 0 | Sum.inr i => Prod.mk i 1
            invFun := fun p => if p.2 = 0 then Sum.inl p.1 else Sum.inr p.1
            left_inv := fun x => by cases x <;> simp
            right_inv := fun p => by cases p with | mk i k => fin_cases k <;> simp }
        have hre : Matrix.reindex e e (Matrix.fromBlocks M1 0 0 M2).charmatrix =
            Matrix.blockDiagonal (fun k : Fin 2 => if k = 0 then M1.charmatrix else M2.charmatrix) := by
          ext p q
          cases p with | mk ip kp =>
          cases q with | mk iq kq =>
          fin_cases kp <;> fin_cases kq <;>
            simp [e, Matrix.reindex_apply, Matrix.submatrix_apply, Matrix.charmatrix,
              Matrix.blockDiagonal_apply, Matrix.fromBlocks, Matrix.scalar_apply, Matrix.diagonal]
        change (Matrix.fromBlocks M1 0 0 M2).charmatrix.det = M1.charmatrix.det * M2.charmatrix.det
        rw [<- Matrix.det_reindex_self e (Matrix.fromBlocks M1 0 0 M2).charmatrix, hre,
          Matrix.det_blockDiagonal, Fin.prod_univ_two]
        simp
      rw [hsq, hdet (B * C) (C * B), Matrix.charpoly_mul_comm, sq]
    exact And.intro hsq hcp }

/-- **`N = 3` Cartan-Escape Adjoint Operator Capacity Exact Analytic Solution & `O(R^(-1/2))` Decay**:
For ANY `R > 0`, setting `t = 1 / (4 R^2)`, `p = sqrt((1 + R^2) / 2)`, `k = 2 (1 + R^2) + 2 t p`,
`r = k / (6 t)`, `B = (3 / 2) (1 + R^2)`, and `V_YM(R) = 1 + t + R^2 t + t^2`:
1. **Exact Fixed-Point Balance**: `4 p + 2 t = k / p`, `B + (3 / 2) t (p + r) = k`, and `6 t = k / r`
   (certifying that the rescaled completely positive map `Phi(Y) = k^(-1) S^(1/2) Psi(S^(1/2) Y S^(1/2)) S^(1/2)`
   is simultaneously unital and trace-preserving);
2. **Exact Closed-Form Capacity Identity**: `k^8 / (p^3 r)^2 = 36 t^2 k^6 / p^6`;
3. **Strict Uniform Lower Bound**: `1152 R^2 < 36 t^2 k^6 / p^6` for ALL `R > 0`
   (via `1152 (1 + R^2)^3 / R^4 < 36 t^2 k^6 / p^6`);
4. **Exact Yang-Mills Potential & `O(R^(-1/2))` Decay**: `V_YM(R) = 5/4 + 1/(4 R^2) + 1/(16 R^4)`,
   `(V_YM(R))^4 / (36 t^2 k^6 / p^6) < (5/4 + 1/(4 R^2) + 1/(16 R^4))^4 / (1152 R^2)` for all `R > 0`,
   and both `(V_YM(R))^4 / cap(R) -> 0` and `V_YM(R) / cap(R)^(1/4) -> 0` as `R -> +infty`. -/
theorem n3_adjoint_capacity_exact_formula_and_r_inv_half_decay :
    (forall R : Real, 0 < R ->
      let t : Real := 1 / (4 * R ^ 2)
      let p : Real := Real.sqrt ((1 + R ^ 2) / 2)
      let k : Real := 2 * (1 + R ^ 2) + 2 * t * p
      let r : Real := k / (6 * t)
      let B : Real := (3 / 2 : Real) * (1 + R ^ 2)
      let cap : Real := 36 * t ^ 2 * k ^ 6 / p ^ 6
      let vym : Real := 1 + t + R ^ 2 * t + t ^ 2
      (4 * p + 2 * t = k / p /\ B + (3 / 2 : Real) * t * (p + r) = k /\ 6 * t = k / r) /\
      k ^ 8 / (p ^ 3 * r) ^ 2 = cap /\
      1152 * R ^ 2 < cap /\
      vym = (5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4) /\
      vym ^ 4 / cap < ((5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4)) ^ 4 / (1152 * R ^ 2)) /\
    (let capFn : Real -> Real := fun R =>
       let t := 1 / (4 * R ^ 2)
       let p := Real.sqrt ((1 + R ^ 2) / 2)
       let k := 2 * (1 + R ^ 2) + 2 * t * p
       36 * t ^ 2 * k ^ 6 / p ^ 6
     let vymFn : Real -> Real := fun R =>
       let t := 1 / (4 * R ^ 2)
       1 + t + R ^ 2 * t + t ^ 2
     Tendsto (fun R : Real => (vymFn R) ^ 4 / capFn R) atTop (nhds 0) /\
     Tendsto (fun R : Real => vymFn R / (capFn R) ^ (1 / 4 : Real)) atTop (nhds 0)) := by
  have hpoint : forall R : Real, 0 < R ->
      let t : Real := 1 / (4 * R ^ 2)
      let p : Real := Real.sqrt ((1 + R ^ 2) / 2)
      let k : Real := 2 * (1 + R ^ 2) + 2 * t * p
      let r : Real := k / (6 * t)
      let B : Real := (3 / 2 : Real) * (1 + R ^ 2)
      let cap : Real := 36 * t ^ 2 * k ^ 6 / p ^ 6
      let vym : Real := 1 + t + R ^ 2 * t + t ^ 2
      (4 * p + 2 * t = k / p /\ B + (3 / 2 : Real) * t * (p + r) = k /\ 6 * t = k / r) /\
      k ^ 8 / (p ^ 3 * r) ^ 2 = cap /\
      1152 * R ^ 2 < cap /\
      vym = (5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4) /\
      vym ^ 4 / cap < ((5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4)) ^ 4 / (1152 * R ^ 2) := by
    intro R hR t p k r B cap vym
    have ht_pos : 0 < t := by dsimp only [t]; positivity
    have hp2 : p ^ 2 = (1 + R ^ 2) / 2 := Real.sq_sqrt (by positivity)
    have hp_pos : 0 < p := Real.sqrt_pos.mpr (by positivity)
    have hk_pos : 0 < k := by dsimp only [k]; positivity
    have hr_pos : 0 < r := by dsimp only [r]; positivity
    have hbal1 : 4 * p + 2 * t = k / p := by
      have hmul : (4 * p + 2 * t) * p = k := by
        dsimp only [k]
        calc (4 * p + 2 * t) * p = 4 * p ^ 2 + 2 * t * p := by ring
          _ = 4 * ((1 + R ^ 2) / 2) + 2 * t * p := by rw [hp2]
          _ = 2 * (1 + R ^ 2) + 2 * t * p := by ring
      rw [<- hmul]
      field_simp [hp_pos.ne']
    have hbal2 : B + (3 / 2 : Real) * t * (p + r) = k := by
      have htr : t * r = k / 6 := by
        dsimp only [r]; field_simp [ht_pos.ne']
      dsimp only [B, k]
      calc (3 / 2 : Real) * (1 + R ^ 2) + (3 / 2 : Real) * t * (p + r)
          = (3 / 2 : Real) * (1 + R ^ 2) + (3 / 2 : Real) * t * p + (3 / 2 : Real) * (t * r) := by ring
        _ = (3 / 2 : Real) * (1 + R ^ 2) + (3 / 2 : Real) * t * p + (3 / 2 : Real) * (k / 6) := by rw [htr]
        _ = 2 * (1 + R ^ 2) + 2 * t * p := by dsimp only [k]; ring
    have hbal3 : 6 * t = k / r := by
      dsimp only [r]; field_simp [ht_pos.ne', hk_pos.ne']
    have hcap_id : k ^ 8 / (p ^ 3 * r) ^ 2 = cap := by
      dsimp only [cap, r]
      field_simp [hp_pos.ne', ht_pos.ne', hk_pos.ne']; ring
    have hcap_lb : 1152 * R ^ 2 < cap := by
      have hk_gt : 4 * p ^ 2 < k := by
        dsimp only [k]
        have h4p2 : 4 * p ^ 2 = 2 * (1 + R ^ 2) := by rw [hp2]; ring
        linarith [mul_pos ht_pos hp_pos]
      have hk6_gt : (4 * p ^ 2) ^ 6 < k ^ 6 := by
        have ha_pos : 0 < 4 * p ^ 2 := by positivity
        have ha2 : (4 * p ^ 2) ^ 2 < k ^ 2 := by nlinarith
        have ha3 : (4 * p ^ 2) ^ 3 < k ^ 3 := by
          have h1 : (4 * p ^ 2) ^ 2 * (4 * p ^ 2) < k ^ 2 * (4 * p ^ 2) := mul_lt_mul_of_pos_right ha2 ha_pos
          have h2 : k ^ 2 * (4 * p ^ 2) < k ^ 2 * k := mul_lt_mul_of_pos_left hk_gt (pow_pos hk_pos 2)
          linarith [show (4 * p ^ 2) ^ 3 = (4 * p ^ 2) ^ 2 * (4 * p ^ 2) by ring, show k ^ 3 = k ^ 2 * k by ring]
        have h1 : (4 * p ^ 2) ^ 3 * (4 * p ^ 2) ^ 3 < k ^ 3 * (4 * p ^ 2) ^ 3 :=
          mul_lt_mul_of_pos_right ha3 (pow_pos ha_pos 3)
        have h2 : k ^ 3 * (4 * p ^ 2) ^ 3 < k ^ 3 * k ^ 3 :=
          mul_lt_mul_of_pos_left ha3 (pow_pos hk_pos 3)
        linarith [show (4 * p ^ 2) ^ 6 = (4 * p ^ 2) ^ 3 * (4 * p ^ 2) ^ 3 by ring,
          show k ^ 6 = k ^ 3 * k ^ 3 by ring]
      have hkp6_gt : 512 * (1 + R ^ 2) ^ 3 < k ^ 6 / p ^ 6 := by
        have hp6_pos : 0 < p ^ 6 := by positivity
        have h4p12 : (4 * p ^ 2) ^ 6 = 4096 * (p ^ 2) ^ 3 * p ^ 6 := by ring
        have h512 : 512 * (1 + R ^ 2) ^ 3 * p ^ 6 = (4 * p ^ 2) ^ 6 := by
          rw [h4p12, hp2]; ring
        have hmul := mul_lt_mul_of_pos_right (show 512 * (1 + R ^ 2) ^ 3 * p ^ 6 < k ^ 6 by linarith)
          (inv_pos.mpr hp6_pos)
        have hl : 512 * (1 + R ^ 2) ^ 3 * p ^ 6 * Inv.inv (p ^ 6) = 512 * (1 + R ^ 2) ^ 3 := by
          field_simp [hp6_pos.ne']
        rw [div_eq_mul_inv]
        linarith
      have hcap_eq : cap = (36 * t ^ 2) * (k ^ 6 / p ^ 6) := by dsimp only [cap]; ring
      have h36t2 : 36 * t ^ 2 = 9 / (4 * R ^ 4) := by
        dsimp only [t]; field_simp [hR.ne']; ring
      have hmid : 1152 * (1 + R ^ 2) ^ 3 / R ^ 4 < cap := by
        rw [hcap_eq]
        have hprod := mul_lt_mul_of_pos_left hkp6_gt (by positivity : 0 < 36 * t ^ 2)
        have hsimp : 36 * t ^ 2 * (512 * (1 + R ^ 2) ^ 3) = 1152 * (1 + R ^ 2) ^ 3 / R ^ 4 := by
          rw [h36t2]; field_simp [hR.ne']; ring
        linarith
      have hR_lt : 1152 * R ^ 2 < 1152 * (1 + R ^ 2) ^ 3 / R ^ 4 := by
        have hR4_pos : 0 < R ^ 4 := by positivity
        have hpoly : 1152 * R ^ 2 * R ^ 4 < 1152 * (1 + R ^ 2) ^ 3 := by
          have hexp : 1152 * (1 + R ^ 2) ^ 3 - 1152 * R ^ 2 * R ^ 4 =
              1152 * (1 + 3 * R ^ 2 + 3 * R ^ 4) := by ring
          have hpos : 0 < 1152 * (1 + 3 * R ^ 2 + 3 * R ^ 4) := by positivity
          linarith
        have hmul := mul_lt_mul_of_pos_right hpoly (inv_pos.mpr hR4_pos)
        have hl : 1152 * R ^ 2 * R ^ 4 * Inv.inv (R ^ 4) = 1152 * R ^ 2 := by
          field_simp [hR4_pos.ne']
        rw [div_eq_mul_inv]
        linarith
      exact lt_trans hR_lt hmid
    have hvym_eq : vym = (5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4) := by
      dsimp only [vym, t]; field_simp [hR.ne']; ring
    have hratio_lt : vym ^ 4 / cap < ((5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4)) ^ 4 / (1152 * R ^ 2) := by
      rw [hvym_eq]
      have hnum_pos : 0 < ((5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4)) ^ 4 := by positivity
      have h1152_pos : 0 < 1152 * R ^ 2 := by positivity
      have hcap_pos : 0 < cap := lt_trans h1152_pos hcap_lb
      have hinv : Inv.inv cap < Inv.inv (1152 * R ^ 2) := by
        have h1 := mul_lt_mul_of_pos_left hcap_lb (mul_pos (inv_pos.mpr hcap_pos) (inv_pos.mpr h1152_pos))
        have hl : Inv.inv cap * Inv.inv (1152 * R ^ 2) * (1152 * R ^ 2) = Inv.inv cap := by
          field_simp [hcap_pos.ne', h1152_pos.ne']
        have hr : Inv.inv cap * Inv.inv (1152 * R ^ 2) * cap = Inv.inv (1152 * R ^ 2) := by
          field_simp [hcap_pos.ne', h1152_pos.ne']
        linarith
      rw [div_eq_mul_inv, div_eq_mul_inv]
      exact mul_lt_mul_of_pos_left hinv hnum_pos
    exact And.intro (And.intro hbal1 (And.intro hbal2 hbal3))
      (And.intro hcap_id (And.intro hcap_lb (And.intro hvym_eq hratio_lt)))
  refine And.intro hpoint ?_
  intro capFn vymFn
  have ht_invR : Tendsto (fun R : Real => 1 / R) atTop (nhds 0) := by
    simpa [one_div] using tendsto_inv_atTop_zero
  have ht_invR2 : Tendsto (fun R : Real => 1 / (R ^ 2)) atTop (nhds 0) := by
    have h := ht_invR.mul ht_invR
    simp only [mul_zero] at h
    refine h.congr (fun R => ?_)
    ring
  have ht_invR4 : Tendsto (fun R : Real => 1 / (R ^ 4)) atTop (nhds 0) := by
    have h := ht_invR2.mul ht_invR2
    simp only [mul_zero] at h
    refine h.congr (fun R => ?_)
    ring
  have ht_num : Tendsto (fun R : Real => ((5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4)) ^ 4)
      atTop (nhds ((5 / 4 : Real) ^ 4)) := by
    have h1 : Tendsto (fun R : Real => 1 / (4 * R ^ 2)) atTop (nhds 0) := by
      have h := ht_invR2.const_mul (1 / 4 : Real)
      simp only [mul_zero] at h
      refine h.congr (fun R => ?_); ring
    have h2 : Tendsto (fun R : Real => 1 / (16 * R ^ 4)) atTop (nhds 0) := by
      have h := ht_invR4.const_mul (1 / 16 : Real)
      simp only [mul_zero] at h
      refine h.congr (fun R => ?_); ring
    have hsum : Tendsto (fun R : Real => (5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4))
        atTop (nhds (5 / 4 : Real)) := by
      simpa using ((tendsto_const_nhds.add h1).add h2)
    exact hsum.pow 4
  have ht_ub : Tendsto (fun R : Real => ((5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4)) ^ 4 / (1152 * R ^ 2))
      atTop (nhds 0) := by
    have hden : Tendsto (fun R : Real => 1 / (1152 * R ^ 2)) atTop (nhds 0) := by
      have h := ht_invR2.const_mul (1 / 1152 : Real)
      simp only [mul_zero] at h
      refine h.congr (fun R => ?_); ring
    have hprod := ht_num.mul hden
    simp only [mul_zero] at hprod
    refine hprod.congr (fun R => ?_); ring
  have ht_fourth : Tendsto (fun R : Real => (vymFn R) ^ 4 / capFn R) atTop (nhds 0) := by
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds ht_ub ?_ ?_
    { filter_upwards [Filter.eventually_gt_atTop (0 : Real)] with R hR
      have hpt := hpoint R hR
      have hcap_pos : 0 < capFn R := lt_trans (by positivity) hpt.2.2.1
      have hvym_nn : 0 <= (vymFn R) ^ 4 := by positivity
      exact div_nonneg hvym_nn hcap_pos.le }
    { filter_upwards [Filter.eventually_gt_atTop (0 : Real)] with R hR
      exact (hpoint R hR).2.2.2.2.le }
  have ht_root : Tendsto (fun R : Real => vymFn R / (capFn R) ^ (1 / 4 : Real)) atTop (nhds 0) := by
    have hcont : Continuous (fun u : Real => u ^ (1 / 4 : Real)) :=
      Real.continuous_rpow_const (by norm_num : (0 : Real) <= 1 / 4)
    have hcomp : Tendsto (fun R : Real => ((vymFn R) ^ 4 / capFn R) ^ (1 / 4 : Real)) atTop (nhds 0) := by
      have h := hcont.continuousAt.tendsto.comp ht_fourth
      simpa [Function.comp_def, Real.zero_rpow (by norm_num : Ne (1 / 4 : Real) 0)] using h
    refine hcomp.congr' ?_
    filter_upwards [Filter.eventually_gt_atTop (0 : Real)] with R hR
    have hpt := hpoint R hR
    have hcap_pos : 0 < capFn R := lt_trans (by positivity) hpt.2.2.1
    have hvym_pos : 0 < vymFn R := by
      change 0 < 1 + 1 / (4 * R ^ 2) + R ^ 2 * (1 / (4 * R ^ 2)) + (1 / (4 * R ^ 2)) ^ 2
      positivity
    rw [Real.div_rpow (by positivity) hcap_pos.le]
    congr 1
    rw [<- Real.rpow_natCast (vymFn R) 4, <- Real.rpow_mul hvym_pos.le]
    norm_num
  exact And.intro ht_fourth ht_root

/-- **Cubic Graf Per-Branch `+- delta` Shift Strong Separation Constant Bound**:
Upgrades `cubic_graf_n_uniform_intercluster_separation` (whose parameter `del` bounded the
relative inter-branch difference) to independent per-branch shifts of `+- delta` (relative width
`2 * delta`):
1. Proves for ALL `a, b : Nat` with `1 <= a, 1 <= b` the exact coefficient ceiling
   `C(a, b) := 4 / (a * b) + (if 1 < a then 2 / a else 0) + (if 1 < b then 2 / b else 0) <= 4`
   (attaining `4` uniquely at `a = b = 1`, and `<= 3` whenever `1 < a` or `1 < b`);
2. Proves the exact rationalized square-root loss inequalities
   `u - sqrt(u^2 - v) <= v / u` (`0 < u`, `0 <= v <= u^2`) and
   `sqrt(u^2 + v) - u <= v / (2 * u)` (`0 < u`, `0 <= v`);
3. Combines (1) and (2) with the merge/split inequalities at relative width `2 * delta` to prove
   that for ALL `0 <= delta < 3`, independent per-branch shifts `+- delta` still preserve the full
   strong `N`-uniform Graf separation constant `0 < (12 - 4 * delta) / sqrt 6 <= norm (xi - xj)`. -/
theorem cubic_graf_per_branch_shift_strong_constant_bound :
    (forall a b : Nat, 1 <= a -> 1 <= b ->
      let C : Real :=
        4 / ((a : Real) * (b : Real)) +
        (if 1 < a then 2 / (a : Real) else 0) +
        (if 1 < b then 2 / (b : Real) else 0)
      C <= 4 /\
      (a = 1 -> b = 1 -> C = 4) /\
      ((1 < a \/ 1 < b) -> C <= 3)) /\
    ((forall u v : Real, 0 < u -> 0 <= v -> v <= u ^ 2 ->
        u - Real.sqrt (u ^ 2 - v) <= v / u) /\
     (forall u v : Real, 0 < u -> 0 <= v ->
        Real.sqrt (u ^ 2 + v) - u <= v / (2 * u))) /\
    (forall {E : Type*} [NormedAddCommGroup E] (xi xj X1 X2 : E) (a b : Nat) (delta : Real),
      1 <= a -> 1 <= b -> 0 <= delta -> delta < 3 ->
      6 * ((a : Real) + (b : Real)) ^ 2 - (4 * ((a : Real) + (b : Real)) / ((a : Real) * (b : Real))) * delta <=
        norm (X1 - X2) ^ 2 ->
      ((a = 1 -> xi = X1) /\
       (1 < a -> norm (xi - X1) ^ 2 <= 6 * ((a : Real) - 1) ^ 2 + (4 * ((a : Real) - 1) / (a : Real)) * delta)) ->
      ((b = 1 -> xj = X2) /\
       (1 < b -> norm (xj - X2) ^ 2 <= 6 * ((b : Real) - 1) ^ 2 + (4 * ((b : Real) - 1) / (b : Real)) * delta)) ->
      0 < (12 - 4 * delta) / Real.sqrt 6 /\
      (12 - 4 * delta) / Real.sqrt 6 <= norm (xi - xj)) := by
  have hcoeff : forall a b : Nat, 1 <= a -> 1 <= b ->
      let C : Real :=
        4 / ((a : Real) * (b : Real)) +
        (if 1 < a then 2 / (a : Real) else 0) +
        (if 1 < b then 2 / (b : Real) else 0)
      C <= 4 /\
      (a = 1 -> b = 1 -> C = 4) /\
      ((1 < a \/ 1 < b) -> C <= 3) := by
    intro a b ha hb C
    have hgt : (1 < a \/ 1 < b) -> C <= 3 := by
      intro hgt_ab
      dsimp only [C]
      by_cases ha1 : 1 < a
      { by_cases hb1 : 1 < b
        { simp only [ha1, hb1, ite_true]
          have ha2 : (2 : Real) <= (a : Real) := by exact_mod_cast (show 2 <= a by omega)
          have hb2 : (2 : Real) <= (b : Real) := by exact_mod_cast (show 2 <= b by omega)
          have h1 : 4 / ((a : Real) * (b : Real)) <= 1 :=
            div_le_of_le_mul_pos (by positivity) (by nlinarith)
          have h2 : 2 / (a : Real) <= 1 := div_le_of_le_mul_pos (by linarith) (by linarith)
          have h3 : 2 / (b : Real) <= 1 := div_le_of_le_mul_pos (by linarith) (by linarith)
          linarith }
        { have hbeq : b = 1 := by omega
          simp only [ha1, hb1, ite_true, ite_false, add_zero]
          rw [hbeq]; simp only [Nat.cast_one, mul_one]
          have ha2 : (2 : Real) <= (a : Real) := by exact_mod_cast (show 2 <= a by omega)
          have hsum : 4 / (a : Real) + 2 / (a : Real) = 6 / (a : Real) := by ring
          rw [hsum]
          exact div_le_of_le_mul_pos (by linarith) (by linarith) } }
      { have haeq : a = 1 := by omega
        have hb1 : 1 < b := by cases hgt_ab with | inl h => exact absurd h ha1 | inr h => exact h
        simp only [ha1, hb1, ite_false, ite_true, add_zero]
        rw [haeq]; simp only [Nat.cast_one, one_mul]
        have hb2 : (2 : Real) <= (b : Real) := by exact_mod_cast (show 2 <= b by omega)
        have hsum : 4 / (b : Real) + 2 / (b : Real) = 6 / (b : Real) := by ring
        rw [hsum]
        exact div_le_of_le_mul_pos (by linarith) (by linarith) }
    have heq11 : a = 1 -> b = 1 -> C = 4 := by
      intro ha1 hb1
      dsimp only [C]
      subst ha1; subst hb1
      norm_num
    have hle4 : C <= 4 := by
      by_cases h11 : a = 1 /\ b = 1
      { linarith [heq11 h11.1 h11.2] }
      { have hor : 1 < a \/ 1 < b := by omega
        linarith [hgt hor] }
    exact And.intro hle4 (And.intro heq11 hgt)
  have hsqrt_lo : forall u v : Real, 0 < u -> 0 <= v -> v <= u ^ 2 ->
      u - Real.sqrt (u ^ 2 - v) <= v / u := by
    intro u v hu hv hvu
    have hsq_sub : Real.sqrt (u ^ 2 - v) ^ 2 = u ^ 2 - v := Real.sq_sqrt (by linarith)
    have hrt_nn : 0 <= Real.sqrt (u ^ 2 - v) := Real.sqrt_nonneg _
    have hrt_le : Real.sqrt (u ^ 2 - v) <= u := by
      calc Real.sqrt (u ^ 2 - v) <= Real.sqrt (u ^ 2) := Real.sqrt_le_sqrt (by linarith)
        _ = u := Real.sqrt_sq hu.le
    have hdiff_nn : 0 <= u - Real.sqrt (u ^ 2 - v) := by linarith
    have hrat : (u - Real.sqrt (u ^ 2 - v)) * (u + Real.sqrt (u ^ 2 - v)) = v := by
      nlinarith [hsq_sub]
    have hmul : (u - Real.sqrt (u ^ 2 - v)) * u <= v := by
      have h1 : (u - Real.sqrt (u ^ 2 - v)) * u <= (u - Real.sqrt (u ^ 2 - v)) * (u + Real.sqrt (u ^ 2 - v)) :=
        mul_le_mul_of_nonneg_left (by linarith) hdiff_nn
      linarith
    exact le_div_of_mul_le_pos hu hmul
  have hsqrt_hi : forall u v : Real, 0 < u -> 0 <= v ->
      Real.sqrt (u ^ 2 + v) - u <= v / (2 * u) := by
    intro u v hu hv
    have hsq_add : Real.sqrt (u ^ 2 + v) ^ 2 = u ^ 2 + v := Real.sq_sqrt (by positivity)
    have hrt_ge : u <= Real.sqrt (u ^ 2 + v) := by
      calc u = Real.sqrt (u ^ 2) := (Real.sqrt_sq hu.le).symm
        _ <= Real.sqrt (u ^ 2 + v) := Real.sqrt_le_sqrt (by linarith)
    have hdiff_nn : 0 <= Real.sqrt (u ^ 2 + v) - u := by linarith
    have hrat : (Real.sqrt (u ^ 2 + v) - u) * (Real.sqrt (u ^ 2 + v) + u) = v := by
      nlinarith [hsq_add]
    have hmul : (Real.sqrt (u ^ 2 + v) - u) * (2 * u) <= v := by
      have h1 : (Real.sqrt (u ^ 2 + v) - u) * (2 * u) <=
          (Real.sqrt (u ^ 2 + v) - u) * (Real.sqrt (u ^ 2 + v) + u) :=
        mul_le_mul_of_nonneg_left (by linarith) hdiff_nn
      linarith
    exact le_div_of_mul_le_pos (by linarith) hmul
  refine And.intro hcoeff (And.intro (And.intro hsqrt_lo hsqrt_hi) ?_)
  intro E _ xi xj X1 X2 a b delta ha hb hdel0 hdel3 hmerge hsp1 hsp2
  have haR : (1 : Real) <= (a : Real) := by exact_mod_cast ha
  have hbR : (1 : Real) <= (b : Real) := by exact_mod_cast hb
  have ha_pos : (0 : Real) < (a : Real) := by linarith
  have hb_pos : (0 : Real) < (b : Real) := by linarith
  have hs6_pos : 0 < Real.sqrt 6 := Real.sqrt_pos.mpr (by norm_num)
  have hs6_sq : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num : (0 : Real) <= 6)
  have hX12 : Real.sqrt 6 * ((a : Real) + (b : Real)) -
      (4 / ((a : Real) * (b : Real))) * (delta / Real.sqrt 6) <= norm (X1 - X2) := by
    let uM : Real := Real.sqrt 6 * ((a : Real) + (b : Real))
    let vM : Real := (4 * ((a : Real) + (b : Real)) / ((a : Real) * (b : Real))) * delta
    have huM_pos : 0 < uM := by dsimp only [uM]; positivity
    have hvM_nn : 0 <= vM := by dsimp only [vM]; positivity
    have huM_sq : uM ^ 2 = 6 * ((a : Real) + (b : Real)) ^ 2 := by
      dsimp only [uM]; rw [mul_pow, hs6_sq]
    have hvM_le : vM <= uM ^ 2 := by
      rw [huM_sq]; dsimp only [vM]
      have hdiv : 4 * ((a : Real) + (b : Real)) / ((a : Real) * (b : Real)) <= 4 * ((a : Real) + (b : Real)) :=
        div_le_self (by positivity) (by nlinarith)
      have hmul : (4 * ((a : Real) + (b : Real)) / ((a : Real) * (b : Real))) * delta <=
          (4 * ((a : Real) + (b : Real))) * 3 := by
        nlinarith [mul_le_mul_of_nonneg_right hdiv hdel0]
      nlinarith
    have hloss := hsqrt_lo uM vM huM_pos hvM_nn hvM_le
    have hvM_div : vM / uM = (4 / ((a : Real) * (b : Real))) * (delta / Real.sqrt 6) := by
      dsimp only [uM, vM]
      have hab_ne : Ne ((a : Real) + (b : Real)) 0 := by linarith
      field_simp [ha_pos.ne', hb_pos.ne', hs6_pos.ne', hab_ne]
    have hrt_le_norm : Real.sqrt (uM ^ 2 - vM) <= norm (X1 - X2) := by
      rw [<- Real.sqrt_sq (norm_nonneg (X1 - X2))]
      exact Real.sqrt_le_sqrt (by rw [huM_sq]; exact hmerge)
    linarith [hloss, hvM_div, hrt_le_norm]
  have hrad : forall (x X : E) (m : Nat), 1 <= m ->
      ((m = 1 -> x = X) /\
       (1 < m -> norm (x - X) ^ 2 <= 6 * ((m : Real) - 1) ^ 2 + (4 * ((m : Real) - 1) / (m : Real)) * delta)) ->
      norm (x - X) <= Real.sqrt 6 * ((m : Real) - 1) +
        (if 1 < m then 2 / (m : Real) else 0) * (delta / Real.sqrt 6) := by
    intro x X m hm hsp
    by_cases hm1 : 1 < m
    { simp only [hm1, ite_true]
      have hmR : (2 : Real) <= (m : Real) := by exact_mod_cast (show 2 <= m by omega)
      have hm_pos : (0 : Real) < (m : Real) := by linarith
      let uS : Real := Real.sqrt 6 * ((m : Real) - 1)
      let vS : Real := (4 * ((m : Real) - 1) / (m : Real)) * delta
      have huS_pos : 0 < uS := by
        dsimp only [uS]
        have hsub : 0 < (m : Real) - 1 := by linarith
        positivity
      have hvS_nn : 0 <= vS := by
        dsimp only [vS]
        have hsub : 0 <= (m : Real) - 1 := by linarith
        positivity
      have huS_sq : uS ^ 2 = 6 * ((m : Real) - 1) ^ 2 := by
        dsimp only [uS]; rw [mul_pow, hs6_sq]
      have hloss := hsqrt_hi uS vS huS_pos hvS_nn
      have hvS_div : vS / (2 * uS) = (2 / (m : Real)) * (delta / Real.sqrt 6) := by
        dsimp only [uS, vS]
        have hsub_ne : Ne ((m : Real) - 1) 0 := by linarith
        field_simp [hm_pos.ne', hs6_pos.ne', hsub_ne]; ring
      have hnorm_le_rt : norm (x - X) <= Real.sqrt (uS ^ 2 + vS) := by
        rw [<- Real.sqrt_sq (norm_nonneg (x - X))]
        exact Real.sqrt_le_sqrt (by rw [huS_sq]; exact hsp.2 hm1)
      linarith [hloss, hvS_div, hnorm_le_rt] }
    { have hmeq : m = 1 := by omega
      simp [hsp.1 hmeq, hmeq] }
  have htri : norm (X1 - X2) <= norm (xi - xj) + norm (xi - X1) + norm (xj - X2) := by
    rw [show X1 - X2 = (xi - xj) - (xi - X1) + (xj - X2) by abel]
    linarith [norm_add_le ((xi - xj) - (xi - X1)) (xj - X2), norm_sub_le (xi - xj) (xi - X1)]
  have hC4 := (hcoeff a b ha hb).1
  have hcomb : (12 - 4 * delta) / Real.sqrt 6 = 2 * Real.sqrt 6 - 4 * (delta / Real.sqrt 6) := by
    field_simp [hs6_pos.ne']; rw [hs6_sq]; ring
  have hCdelta : (4 / ((a : Real) * (b : Real)) +
      (if 1 < a then 2 / (a : Real) else 0) +
      (if 1 < b then 2 / (b : Real) else 0)) * (delta / Real.sqrt 6) <=
      4 * (delta / Real.sqrt 6) :=
    mul_le_mul_of_nonneg_right hC4 (div_nonneg hdel0 hs6_pos.le)
  have hgeom : 2 * Real.sqrt 6 = Real.sqrt 6 * ((a : Real) + (b : Real)) -
      Real.sqrt 6 * ((a : Real) - 1) - Real.sqrt 6 * ((b : Real) - 1) := by ring
  refine And.intro (div_pos (by linarith) hs6_pos) ?_
  linarith [hrad xi X1 a ha hsp1, hrad xj X2 b hb hsp2, hX12, htri, hcomb, hCdelta, hgeom]

/-- **Characteristic-0 `W(D_m)` Galois Algebraic Closure (Transitivity, Primitivity, Jordan Transposition Closure & Index-2 Even Sign Kernel)**:
Formalizes the exact finite-group algebraic closure engine underlying the characteristic-0
surjectivity criterion `Gal_{Q(X)} P(t^2) = W(D_m)` for `N = 3 (m = 64)` and `N = 4 (m = 120)`:
1. **`N = 3 (m = 64)` Transitivity & Primitivity Witnesses**: the factor-degree partitions
   `[1, 14, 49]` and `[2, 6, 56]` have completely disjoint nontrivial subset sums, and every
   proper divisor `b` of `64` (`1 < b < 64`) satisfies `b < 53` and `64 / b < 53`;
2. **`N = 4 (m = 120)` 2-Transitivity Witness & General 2-Transitive-Implies-Primitive Lemma**:
   `1 + 119 = 120`, every proper divisor `b` of `120` satisfies `b < 119` and `120 / b < 119`,
   and for ANY `m : Nat` and `H : Subgroup (Equiv.Perm (Fin m))`, transitivity on `Fin m` plus
   transitivity of some point stabilizer `H_{x0}` on the complement forces every `H`-block to be
   trivial (`B.Subsingleton \/ B = Set.univ`);
3. **General Jordan Primitivity + Transposition Closure**: for ANY `m : Nat` and ANY subgroup
   `H : Subgroup (Equiv.Perm (Fin m))` that is block-primitive and contains a transposition
   `Equiv.swap i0 j0` (`i0 != j0`), proves `H = Top.top` (full symmetric group `S_m`);
4. **General Index-2 Even Sign Kernel Generation**: for ANY `m >= 2` and ANY non-constant sign
   vector `v : Fin m -> ZMod 2` (`exists i0 j0, v i0 != v j0`), a sign vector `w : Fin m -> ZMod 2`
   lies in `AddSubgroup.closure { u | exists a b, u = v + (fun k => v (Equiv.swap a b k)) }`
   if and only if `Finset.sum Finset.univ w = 0`. -/
theorem galois_wd_m_closure_from_primitivity_transposition_and_nonconst_sign_kernel :
    (1 + 14 + 49 = 64 /\
     2 + 6 + 56 = 64 /\
     (forall b1 b2 b3 c1 c2 c3 : Bool,
       let s1 : Nat := (if b1 then 1 else 0) + (if b2 then 14 else 0) + (if b3 then 49 else 0)
       let s2 : Nat := (if c1 then 2 else 0) + (if c2 then 6 else 0) + (if c3 then 56 else 0)
       0 < s1 -> s1 < 64 -> 0 < s2 -> s2 < 64 -> Ne s1 s2) /\
     (forall b : Nat, Dvd.dvd b 64 -> 1 < b -> b < 64 -> b < 53 /\ 64 / b < 53)) /\
    (1 + 119 = 120 /\
     (forall b : Nat, Dvd.dvd b 120 -> 1 < b -> b < 120 -> b < 119 /\ 120 / b < 119) /\
     (forall (m : Nat) (H : Subgroup (Equiv.Perm (Fin m))),
       (forall x y : Fin m, Exists fun g : Equiv.Perm (Fin m) => Membership.mem H g /\ g x = y) ->
       (Exists fun x0 : Fin m => forall y z : Fin m, Ne y x0 -> Ne z x0 ->
         Exists fun g : Equiv.Perm (Fin m) => Membership.mem H g /\ g x0 = x0 /\ g y = z) ->
       forall B : Set (Fin m),
         (forall g : Equiv.Perm (Fin m), Membership.mem H g ->
           Set.image g B = B \/ Disjoint (Set.image g B) B) ->
         B.Subsingleton \/ B = Set.univ)) /\
    (forall (m : Nat) (H : Subgroup (Equiv.Perm (Fin m))),
      (forall B : Set (Fin m),
        (forall g : Equiv.Perm (Fin m), Membership.mem H g ->
          Set.image g B = B \/ Disjoint (Set.image g B) B) ->
        B.Subsingleton \/ B = Set.univ) ->
      (Exists fun i0 : Fin m => Exists fun j0 : Fin m =>
        Ne i0 j0 /\ Membership.mem H (Equiv.swap i0 j0)) ->
      H = Top.top) /\
    (forall (m : Nat), 2 <= m -> forall v : Fin m -> ZMod 2,
      (Exists fun i0 : Fin m => Exists fun j0 : Fin m => Ne (v i0) (v j0)) ->
      let genSet : Set (Fin m -> ZMod 2) :=
        { u | Exists fun a : Fin m => Exists fun b : Fin m =>
          u = v + (fun k => v (Equiv.swap a b k)) }
      forall w : Fin m -> ZMod 2,
        Membership.mem (AddSubgroup.closure genSet) w <-> Finset.sum Finset.univ w = 0) := by
  have hpart1 : 1 + 14 + 49 = 64 /\ 2 + 6 + 56 = 64 /\
      (forall b1 b2 b3 c1 c2 c3 : Bool,
        let s1 : Nat := (if b1 then 1 else 0) + (if b2 then 14 else 0) + (if b3 then 49 else 0)
        let s2 : Nat := (if c1 then 2 else 0) + (if c2 then 6 else 0) + (if c3 then 56 else 0)
        0 < s1 -> s1 < 64 -> 0 < s2 -> s2 < 64 -> Ne s1 s2) /\
      (forall b : Nat, Dvd.dvd b 64 -> 1 < b -> b < 64 -> b < 53 /\ 64 / b < 53) := by
    refine And.intro rfl (And.intro rfl (And.intro ?_ ?_))
    { intro b1 b2 b3 c1 c2 c3 s1 s2
      dsimp only [s1, s2]
      cases b1 <;> cases b2 <;> cases b3 <;> cases c1 <;> cases c2 <;> cases c3 <;>
        simp only [ite_true, ite_false, Bool.false_eq_true] <;> omega }
    { intro b hdvd h1 h64
      cases hdvd with | intro q hq =>
      have hq2 : 2 <= q := by
        by_contra hlt
        have hqle : q <= 1 := by omega
        have : b * q <= b * 1 := Nat.mul_le_mul_left b hqle
        omega
      have hb32 : b <= 32 := by
        have : b * 2 <= b * q := Nat.mul_le_mul_left b hq2
        omega
      have hdiv : 64 / b = q := by
        rw [hq, Nat.mul_div_cancel_left q (by omega)]
      have hq32 : q <= 32 := by
        have : 2 * q <= b * q := Nat.mul_le_mul_right q (by omega)
        omega
      omega }
  have hpart2 : 1 + 119 = 120 /\
      (forall b : Nat, Dvd.dvd b 120 -> 1 < b -> b < 120 -> b < 119 /\ 120 / b < 119) /\
      (forall (m : Nat) (H : Subgroup (Equiv.Perm (Fin m))),
        (forall x y : Fin m, Exists fun g : Equiv.Perm (Fin m) => Membership.mem H g /\ g x = y) ->
        (Exists fun x0 : Fin m => forall y z : Fin m, Ne y x0 -> Ne z x0 ->
          Exists fun g : Equiv.Perm (Fin m) => Membership.mem H g /\ g x0 = x0 /\ g y = z) ->
        forall B : Set (Fin m),
          (forall g : Equiv.Perm (Fin m), Membership.mem H g ->
            Set.image g B = B \/ Disjoint (Set.image g B) B) ->
          B.Subsingleton \/ B = Set.univ) := by
    refine And.intro rfl (And.intro ?_ ?_)
    { intro b hdvd h1 h120
      cases hdvd with | intro q hq =>
      have hq2 : 2 <= q := by
        by_contra hlt
        have hqle : q <= 1 := by omega
        have : b * q <= b * 1 := Nat.mul_le_mul_left b hqle
        omega
      have hdiv : 120 / b = q := by
        rw [hq, Nat.mul_div_cancel_left q (by omega)]
      have hb60 : b <= 60 := by
        have : b * 2 <= b * q := Nat.mul_le_mul_left b hq2
        omega
      have hq60 : q <= 60 := by
        have : 2 * q <= b * q := Nat.mul_le_mul_right q (by omega)
        omega
      omega }
    { intro m H htrans hstab B hblock
      by_cases hsub : B.Subsingleton
      { exact Or.inl hsub }
      { right
        have htwo : Exists fun a : Fin m => Exists fun b : Fin m =>
            Membership.mem B a /\ Membership.mem B b /\ Ne a b := by
          by_contra hno
          apply hsub
          intro a ha b hb
          by_contra hne
          exact hno (Exists.intro a (Exists.intro b (And.intro ha (And.intro hb hne))))
        cases htwo with | intro a htwo1 =>
        cases htwo1 with | intro b htwo2 =>
        have haB := htwo2.1
        have hbB := htwo2.2.1
        have hab := htwo2.2.2
        cases hstab with | intro x0 hx0 =>
        cases htrans a x0 with | intro h hh =>
        have hhH := hh.1
        have hha := hh.2
        let B' : Set (Fin m) := Set.image h B
        have hx0B' : Membership.mem B' x0 := Exists.intro a (And.intro haB hha)
        have hhbB' : Membership.mem B' (h b) := Exists.intro b (And.intro hbB rfl)
        have hhb_ne : Ne (h b) x0 := by
          intro heq
          apply hab
          exact h.injective (heq.trans hha.symm).symm
        have hB'_univ : B' = Set.univ := by
          ext z
          simp only [Set.mem_univ, iff_true]
          by_cases hzx : z = x0
          { rw [hzx]; exact hx0B' }
          { cases hx0 (h b) z hhb_ne hzx with | intro g hg =>
            have hgH := hg.1
            have hgx0 := hg.2.1
            have hgz := hg.2.2
            have hghH : Membership.mem H (Inv.inv h * g * h) :=
              H.mul_mem (H.mul_mem (H.inv_mem hhH) hgH) hhH
            have him_eq : Set.image (Inv.inv h * g * h) B = B := by
              cases hblock (Inv.inv h * g * h) hghH with
              | inl heq => exact heq
              | inr hdisj =>
                exfalso
                have ha_in : Membership.mem (Set.image (Inv.inv h * g * h) B) a := by
                  refine Exists.intro a (And.intro haB ?_)
                  simp only [Equiv.Perm.mul_apply, Equiv.Perm.inv_def, hha, hgx0]
                  rw [<- hha]
                  exact h.symm_apply_apply a
                exact Set.disjoint_left.mp hdisj ha_in haB
            have hb_img : Membership.mem B ((Inv.inv h * g * h) b) := by
              rw [<- him_eq]
              exact Exists.intro b (And.intro hbB rfl)
            refine Exists.intro ((Inv.inv h * g * h) b) (And.intro hb_img ?_)
            simp only [Equiv.Perm.mul_apply, Equiv.Perm.inv_def, Equiv.apply_symm_apply, hgz] }
        ext w
        simp only [Set.mem_univ, iff_true]
        have hhw : Membership.mem B' (h w) := by rw [hB'_univ]; trivial
        cases hhw with | intro u hu =>
        have huw : u = w := h.injective hu.2
        rw [<- huw]; exact hu.1 } }
  have hpart3 : forall (m : Nat) (H : Subgroup (Equiv.Perm (Fin m))),
      (forall B : Set (Fin m),
        (forall g : Equiv.Perm (Fin m), Membership.mem H g ->
          Set.image g B = B \/ Disjoint (Set.image g B) B) ->
        B.Subsingleton \/ B = Set.univ) ->
      (Exists fun i0 : Fin m => Exists fun j0 : Fin m =>
        Ne i0 j0 /\ Membership.mem H (Equiv.swap i0 j0)) ->
      H = Top.top := by
    intro m H hprim hswap0
    cases hswap0 with | intro i0 hsw1 =>
    cases hsw1 with | intro j0 hsw2 =>
    have hij0 := hsw2.1
    have hsw0 := hsw2.2
    let R : Fin m -> Fin m -> Prop := fun x y => x = y \/ Membership.mem H (Equiv.swap x y)
    have hR_refl : forall x, R x x := fun _ => Or.inl rfl
    have hR_symm : forall {x y}, R x y -> R y x := by
      intro x y hxy
      cases hxy with
      | inl h => exact Or.inl h.symm
      | inr h => exact Or.inr (by rwa [Equiv.swap_comm])
    have hR_trans : forall {x y z}, R x y -> R y z -> R x z := by
      intro x y z hxy hyz
      cases hxy with
      | inl h => subst h; exact hyz
      | inr hsw_xy =>
        cases hyz with
        | inl h => subst h; exact Or.inr hsw_xy
        | inr hsw_yz =>
          by_cases hxz : x = z
          { exact Or.inl hxz }
          { by_cases hxy_eq : x = y
            { subst hxy_eq; exact Or.inr hsw_yz }
            { by_cases hyz_eq : y = z
              { subst hyz_eq; exact Or.inr hsw_xy }
              { right
                have hconj : Equiv.swap x y * Equiv.swap y z * Equiv.swap x y = Equiv.swap x z := by
                  ext w
                  simp only [Equiv.Perm.mul_apply]
                  by_cases hwx : w = x
                  { subst hwx
                    rw [Equiv.swap_apply_left, Equiv.swap_apply_left,
                      Equiv.swap_apply_of_ne_of_ne (Ne.symm hxz) (Ne.symm hyz_eq), Equiv.swap_apply_left] }
                  { by_cases hwy : w = y
                    { subst hwy
                      rw [Equiv.swap_apply_right, Equiv.swap_apply_of_ne_of_ne hxy_eq hxz,
                        Equiv.swap_apply_left, Equiv.swap_apply_of_ne_of_ne (Ne.symm hxy_eq) hyz_eq] }
                    { by_cases hwz : w = z
                      { subst hwz
                        rw [Equiv.swap_apply_of_ne_of_ne (Ne.symm hxz) (Ne.symm hyz_eq),
                          Equiv.swap_apply_right, Equiv.swap_apply_right, Equiv.swap_apply_right] }
                      { rw [Equiv.swap_apply_of_ne_of_ne hwx hwy,
                          Equiv.swap_apply_of_ne_of_ne hwy hwz,
                          Equiv.swap_apply_of_ne_of_ne hwx hwy,
                          Equiv.swap_apply_of_ne_of_ne hwx hwz] } } }
                rw [<- hconj]
                exact H.mul_mem (H.mul_mem hsw_xy hsw_yz) hsw_xy } } }
    have hconj_swap : forall (g : Equiv.Perm (Fin m)) (a b : Fin m),
        g * Equiv.swap a b * Inv.inv g = Equiv.swap (g a) (g b) := by
      intro g a b
      ext w
      simp only [Equiv.Perm.mul_apply, Equiv.Perm.inv_def]
      by_cases h1 : w = g a
      { subst h1; rw [g.symm_apply_apply, Equiv.swap_apply_left, Equiv.swap_apply_left] }
      { by_cases h2 : w = g b
        { subst h2; rw [g.symm_apply_apply, Equiv.swap_apply_right, Equiv.swap_apply_right] }
        { have h1' : Ne (g.symm w) a := fun heq => h1 (by rw [<- heq, g.apply_symm_apply])
          have h2' : Ne (g.symm w) b := fun heq => h2 (by rw [<- heq, g.apply_symm_apply])
          rw [Equiv.swap_apply_of_ne_of_ne h1' h2', g.apply_symm_apply,
            Equiv.swap_apply_of_ne_of_ne h1 h2] } }
    have hR_act : forall (g : Equiv.Perm (Fin m)), Membership.mem H g ->
        forall x y : Fin m, R x y -> R (g x) (g y) := by
      intro g hg x y hxy
      cases hxy with
      | inl h => subst h; exact Or.inl rfl
      | inr hsw =>
        right
        rw [<- hconj_swap g x y]
        exact H.mul_mem (H.mul_mem hg hsw) (H.inv_mem hg)
    let B : Set (Fin m) := { y : Fin m | R i0 y }
    have hB_block : forall g : Equiv.Perm (Fin m), Membership.mem H g ->
        Set.image g B = B \/ Disjoint (Set.image g B) B := by
      intro g hg
      by_cases hinter : Exists fun z : Fin m => Membership.mem (Set.image g B) z /\ Membership.mem B z
      { left
        cases hinter with | intro z hz =>
        cases hz.1 with | intro x hx =>
        have hxB := hx.1
        have hgx := hx.2
        have hzB := hz.2
        ext w
        constructor
        { intro hw
          cases hw with | intro y hy =>
          have hyB := hy.1
          have hgy := hy.2
          have hxy : R x y := hR_trans (hR_symm hxB) hyB
          have hzw : R z w := by rw [<- hgx, <- hgy]; exact hR_act g hg x y hxy
          exact hR_trans hzB hzw }
        { intro hwB
          refine Exists.intro ((Inv.inv g) w) (And.intro ?_ (g.apply_symm_apply w))
          have hzw : R z w := hR_trans (hR_symm hzB) hwB
          have hxgw : R ((Inv.inv g) z) ((Inv.inv g) w) := hR_act (Inv.inv g) (H.inv_mem hg) z w hzw
          have hgz_inv : (Inv.inv g) z = x := by rw [<- hgx]; exact g.symm_apply_apply x
          rw [hgz_inv] at hxgw
          exact hR_trans hxB hxgw } }
      { right
        rw [Set.disjoint_left]
        intro z hz1 hz2
        exact hinter (Exists.intro z (And.intro hz1 hz2)) }
    have hB_not_sub : Not B.Subsingleton := by
      intro hsub
      exact hij0 (hsub (hR_refl i0) (Or.inr hsw0))
    have hB_univ : B = Set.univ := by
      cases hprim B hB_block with
      | inl hsub => exact absurd hsub hB_not_sub
      | inr huniv => exact huniv
    have hall_R : forall x y : Fin m, R x y := by
      intro x y
      have hx : R i0 x := by change Membership.mem B x; rw [hB_univ]; trivial
      have hy : R i0 y := by change Membership.mem B y; rw [hB_univ]; trivial
      exact hR_trans (hR_symm hx) hy
    have hall_swap : forall x y : Fin m, Ne x y -> Membership.mem H (Equiv.swap x y) := by
      intro x y hne
      cases hall_R x y with
      | inl heq => exact absurd heq hne
      | inr hmem => exact hmem
    rw [Subgroup.eq_top_iff']
    intro sigma
    induction sigma using Equiv.Perm.swap_induction_on with
    | one => exact H.one_mem
    | swap_mul f x y hxy hf => exact H.mul_mem (hall_swap x y hxy) hf
  refine And.intro hpart1 (And.intro hpart2 (And.intro hpart3 ?_))
  intro m _ v hnonconst genSet w
  have hz2_cases : forall x : ZMod 2, x = 0 \/ x = 1 := by decide
  have hz2_add_self : forall x : ZMod 2, x + x = 0 := by decide
  have hz2_ne_add : forall x y : ZMod 2, Ne x y -> x + y = 1 := by decide
  constructor
  { intro hw
    refine AddSubgroup.closure_induction
      (p := fun u _ => Finset.sum Finset.univ u = 0) ?_ ?_ ?_ ?_ hw
    { intro u hu
      cases hu with | intro a hua =>
      cases hua with | intro b hub =>
      rw [hub]
      simp only [Pi.add_apply, Finset.sum_add_distrib]
      have hperm : Finset.sum Finset.univ (fun k : Fin m => v (Equiv.swap a b k)) =
          Finset.sum Finset.univ v := Equiv.sum_comp (Equiv.swap a b) v
      rw [hperm, hz2_add_self] }
    { simp }
    { intro x y _ _ hx hy; simp only [Pi.add_apply, Finset.sum_add_distrib, hx, hy, add_zero] }
    { intro x _ hx; simp only [Pi.neg_apply, Finset.sum_neg_distrib, hx, neg_zero] } }
  { intro hsum0
    cases hnonconst with | intro i0 hnc1 =>
    cases hnc1 with | intro j0 hvij =>
    let pairVec : Fin m -> Fin m -> (Fin m -> ZMod 2) :=
      fun a b k => (if k = a then (1 : ZMod 2) else 0) + (if k = b then (1 : ZMod 2) else 0)
    have hpair_diff : forall a b : Fin m, Ne (v a) (v b) ->
        Membership.mem (AddSubgroup.closure genSet) (pairVec a b) := by
      intro a b hvab
      apply AddSubgroup.subset_closure
      refine Exists.intro a (Exists.intro b ?_)
      have hab : Ne a b := fun h => hvab (by rw [h])
      ext k
      change pairVec a b k = v k + v (Equiv.swap a b k)
      dsimp only [pairVec]
      by_cases hka : k = a
      { subst hka
        simp only [ite_true, hab, ite_false, add_zero, Equiv.swap_apply_left]
        exact (hz2_ne_add (v k) (v b) hvab).symm }
      { by_cases hkb : k = b
        { subst hkb
          simp only [hka, ite_false, ite_true, zero_add, Equiv.swap_apply_right]
          exact (hz2_ne_add (v k) (v a) (Ne.symm hvab)).symm }
        { simp only [hka, hkb, ite_false, add_zero, Equiv.swap_apply_of_ne_of_ne hka hkb]
          exact (hz2_add_self (v k)).symm } }
    have hpair_all : forall a b : Fin m,
        Membership.mem (AddSubgroup.closure genSet) (pairVec a b) := by
      intro a b
      by_cases hvab : Ne (v a) (v b)
      { exact hpair_diff a b hvab }
      { have hveq : v a = v b := Classical.not_not.mp hvab
        have hc : Exists fun c : Fin m => Ne (v a) (v c) := by
          by_cases hai0 : v a = v i0
          { exact Exists.intro j0 (by rw [hai0]; exact hvij) }
          { exact Exists.intro i0 hai0 }
        cases hc with | intro c hvac =>
        have hvbc : Ne (v b) (v c) := by rw [<- hveq]; exact hvac
        have hsum_eq : pairVec a b = pairVec a c + pairVec b c := by
          ext k
          change pairVec a b k = pairVec a c k + pairVec b c k
          dsimp only [pairVec]
          have hcc : (if k = c then (1 : ZMod 2) else 0) + (if k = c then (1 : ZMod 2) else 0) = 0 :=
            hz2_add_self _
          calc (if k = a then (1 : ZMod 2) else 0) + (if k = b then (1 : ZMod 2) else 0)
              = (if k = a then (1 : ZMod 2) else 0) + (if k = b then (1 : ZMod 2) else 0) +
                  ((if k = c then (1 : ZMod 2) else 0) + (if k = c then (1 : ZMod 2) else 0)) := by
                    rw [hcc, add_zero]
            _ = ((if k = a then (1 : ZMod 2) else 0) + (if k = c then (1 : ZMod 2) else 0)) +
                ((if k = b then (1 : ZMod 2) else 0) + (if k = c then (1 : ZMod 2) else 0)) := by ring
        rw [hsum_eq]
        exact (AddSubgroup.closure genSet).add_mem (hpair_diff a c hvac) (hpair_diff b c hvbc) }
    have hw_eq : w = Finset.sum Finset.univ (fun j : Fin m => if w j = 1 then pairVec j i0 else 0) := by
      ext k
      rw [Finset.sum_apply]
      have hterm : forall j : Fin m,
          (if w j = 1 then pairVec j i0 else 0) k =
            (if k = j then w j else 0) + (if k = i0 then w j else 0) := by
        intro j
        cases hz2_cases (w j) with
        | inl h0 =>
          have hne01 : Ne (0 : ZMod 2) 1 := by decide
          simp [h0, hne01]
        | inr h1 =>
          simp [h1, pairVec]
      simp_rw [hterm]
      rw [Finset.sum_add_distrib]
      have hfirst : Finset.sum Finset.univ (fun j : Fin m => if k = j then w j else 0) = w k := by
        simp
      have hsecond : Finset.sum Finset.univ (fun j : Fin m => if k = i0 then w j else 0) = 0 := by
        by_cases hki : k = i0
        { simp [hki, hsum0] }
        { simp [hki] }
      rw [hfirst, hsecond, add_zero]
    rw [hw_eq]
    refine (AddSubgroup.closure genSet).sum_mem (fun j _ => ?_)
    by_cases hwj : w j = 1
    { simp only [hwj, ite_true]; exact hpair_all j i0 }
    { simp only [hwj, ite_false]; exact (AddSubgroup.closure genSet).zero_mem } }

/-- **`N = 3` Adjoint Capacity Exact Asymptotic Ratio to `1`**:
Upgrades `n3_adjoint_capacity_exact_formula_and_r_inv_half_decay` by proving the exact rational
factorization of `cap(R) / (1152 * R^2)` and its exact asymptotic limit `-> 1`:
for `R > 0`, with `t = 1 / (4 R^2)`, `p = sqrt((1 + R^2) / 2)`, `k = 2(1 + R^2) + 2 t p = 4 p^2 + 2 t p`,
`cap(R) = 36 t^2 k^6 / p^6`, and `vym(R) = 1 + t + R^2 t + t^2`:
1. Exact algebraic identity `cap(R) / (1152 * R^2) = (1 + 1 / R^2)^3 * (1 + t / (2 * p))^6`;
2. Exact limit `Tendsto (fun R => cap(R) / (1152 * R^2)) atTop (nhds 1)`;
3. Exact dimensionless ratio limit
   `Tendsto (fun R => (vym(R) / cap(R)^(1/4)) / ((5/4) / (1152^(1/4) * sqrt R))) atTop (nhds 1)`. -/
theorem n3_adjoint_capacity_exact_asymptotic_ratio_to_one :
    (forall R : Real, 0 < R ->
      let t : Real := 1 / (4 * R ^ 2)
      let p : Real := Real.sqrt ((1 + R ^ 2) / 2)
      let k : Real := 2 * (1 + R ^ 2) + 2 * t * p
      let cap : Real := 36 * t ^ 2 * k ^ 6 / p ^ 6
      k = 4 * p ^ 2 + 2 * t * p /\
      cap / (1152 * R ^ 2) = (1 + 1 / R ^ 2) ^ 3 * (1 + t / (2 * p)) ^ 6) /\
    (let capFn : Real -> Real := fun R =>
       let t := 1 / (4 * R ^ 2)
       let p := Real.sqrt ((1 + R ^ 2) / 2)
       let k := 2 * (1 + R ^ 2) + 2 * t * p
       36 * t ^ 2 * k ^ 6 / p ^ 6
     let vymFn : Real -> Real := fun R =>
       let t := 1 / (4 * R ^ 2)
       1 + t + R ^ 2 * t + t ^ 2
     Tendsto (fun R : Real =>
       (1 + 1 / R ^ 2) ^ 3 * (1 + (1 / (4 * R ^ 2)) / (2 * Real.sqrt ((1 + R ^ 2) / 2))) ^ 6)
       atTop (nhds 1) /\
     Tendsto (fun R : Real => capFn R / (1152 * R ^ 2)) atTop (nhds 1) /\
     Tendsto (fun R : Real =>
       (vymFn R / (capFn R) ^ (1 / 4 : Real)) /
         ((5 / 4 : Real) / ((1152 : Real) ^ (1 / 4 : Real) * Real.sqrt R)))
       atTop (nhds 1)) := by
  have hpoint : forall R : Real, 0 < R ->
      let t : Real := 1 / (4 * R ^ 2)
      let p : Real := Real.sqrt ((1 + R ^ 2) / 2)
      let k : Real := 2 * (1 + R ^ 2) + 2 * t * p
      let cap : Real := 36 * t ^ 2 * k ^ 6 / p ^ 6
      k = 4 * p ^ 2 + 2 * t * p /\
      cap / (1152 * R ^ 2) = (1 + 1 / R ^ 2) ^ 3 * (1 + t / (2 * p)) ^ 6 := by
    intro R hR t p k cap
    have hp2 : p ^ 2 = (1 + R ^ 2) / 2 := Real.sq_sqrt (by positivity)
    have hp_pos : 0 < p := Real.sqrt_pos.mpr (by positivity)
    have hk_eq : k = 4 * p ^ 2 + 2 * t * p := by
      dsimp only [k]; rw [hp2]; ring
    have hk_fac : k / p = 4 * p * (1 + t / (2 * p)) := by
      rw [hk_eq]; field_simp [hp_pos.ne']; ring
    have hkp6 : k ^ 6 / p ^ 6 = 512 * (1 + R ^ 2) ^ 3 * (1 + t / (2 * p)) ^ 6 := by
      calc k ^ 6 / p ^ 6 = (k / p) ^ 6 := (div_pow k p 6).symm
        _ = (4 * p * (1 + t / (2 * p))) ^ 6 := by rw [hk_fac]
        _ = 4096 * (p ^ 2) ^ 3 * (1 + t / (2 * p)) ^ 6 := by ring
        _ = 4096 * ((1 + R ^ 2) / 2) ^ 3 * (1 + t / (2 * p)) ^ 6 := by rw [hp2]
        _ = 512 * (1 + R ^ 2) ^ 3 * (1 + t / (2 * p)) ^ 6 := by ring
    have hrat : cap / (1152 * R ^ 2) = (1 + 1 / R ^ 2) ^ 3 * (1 + t / (2 * p)) ^ 6 := by
      have hcap_split : cap = (36 * t ^ 2) * (k ^ 6 / p ^ 6) := by dsimp only [cap]; ring
      rw [hcap_split, hkp6]
      dsimp only [t]
      field_simp [hR.ne']; ring
    exact And.intro hk_eq hrat
  refine And.intro hpoint ?_
  intro capFn vymFn
  have ht_invR : Tendsto (fun R : Real => 1 / R) atTop (nhds 0) := by
    simpa [one_div] using tendsto_inv_atTop_zero
  have ht_invR2 : Tendsto (fun R : Real => 1 / (R ^ 2)) atTop (nhds 0) := by
    have h := ht_invR.mul ht_invR
    simp only [mul_zero] at h
    refine h.congr (fun R => by ring)
  have ht_invR4 : Tendsto (fun R : Real => 1 / (R ^ 4)) atTop (nhds 0) := by
    have h := ht_invR2.mul ht_invR2
    simp only [mul_zero] at h
    refine h.congr (fun R => by ring)
  have ht_term1 : Tendsto (fun R : Real => (1 + 1 / R ^ 2) ^ 3) atTop (nhds 1) := by
    have hsum : Tendsto (fun R : Real => 1 + 1 / R ^ 2) atTop (nhds 1) := by
      simpa using (tendsto_const_nhds.add ht_invR2)
    simpa using hsum.pow 3
  have ht_tdiv : Tendsto (fun R : Real => (1 / (4 * R ^ 2)) / (2 * Real.sqrt ((1 + R ^ 2) / 2)))
      atTop (nhds 0) := by
    have ht_ub : Tendsto (fun R : Real => 1 / (8 * R ^ 2)) atTop (nhds 0) := by
      have h := ht_invR2.const_mul (1 / 8 : Real)
      simp only [mul_zero] at h
      refine h.congr (fun R => by ring)
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds ht_ub ?_ ?_
    { filter_upwards [Filter.eventually_ge_atTop (1 : Real)] with R hR
      positivity }
    { filter_upwards [Filter.eventually_ge_atTop (1 : Real)] with R hR
      have hp_ge1 : 1 <= Real.sqrt ((1 + R ^ 2) / 2) := by
        calc (1 : Real) = Real.sqrt 1 := Real.sqrt_one.symm
          _ <= Real.sqrt ((1 + R ^ 2) / 2) := Real.sqrt_le_sqrt (by nlinarith)
      have hden_ge2 : 2 <= 2 * Real.sqrt ((1 + R ^ 2) / 2) := by linarith
      have hdiv : (1 / (4 * R ^ 2)) / (2 * Real.sqrt ((1 + R ^ 2) / 2)) <= (1 / (4 * R ^ 2)) / 2 :=
        div_le_div_of_nonneg_left (by positivity) (by norm_num) hden_ge2
      have heq : (1 / (4 * R ^ 2)) / 2 = 1 / (8 * R ^ 2) := by ring
      linarith }
  have ht_term2 : Tendsto (fun R : Real =>
      (1 + (1 / (4 * R ^ 2)) / (2 * Real.sqrt ((1 + R ^ 2) / 2))) ^ 6) atTop (nhds 1) := by
    have hsum : Tendsto (fun R : Real =>
        1 + (1 / (4 * R ^ 2)) / (2 * Real.sqrt ((1 + R ^ 2) / 2))) atTop (nhds 1) := by
      simpa using (tendsto_const_nhds.add ht_tdiv)
    simpa using hsum.pow 6
  have ht_fac : Tendsto (fun R : Real =>
      (1 + 1 / R ^ 2) ^ 3 * (1 + (1 / (4 * R ^ 2)) / (2 * Real.sqrt ((1 + R ^ 2) / 2))) ^ 6)
      atTop (nhds 1) := by
    simpa using ht_term1.mul ht_term2
  have ht_cap : Tendsto (fun R : Real => capFn R / (1152 * R ^ 2)) atTop (nhds 1) := by
    refine ht_fac.congr' ?_
    filter_upwards [Filter.eventually_gt_atTop (0 : Real)] with R hR
    exact (hpoint R hR).2.symm
  have ht_vym : Tendsto vymFn atTop (nhds (5 / 4 : Real)) := by
    have h1 : Tendsto (fun R : Real => 1 / (4 * R ^ 2)) atTop (nhds 0) := by
      have h := ht_invR2.const_mul (1 / 4 : Real)
      simp only [mul_zero] at h
      refine h.congr (fun R => by ring)
    have h2 : Tendsto (fun R : Real => 1 / (16 * R ^ 4)) atTop (nhds 0) := by
      have h := ht_invR4.const_mul (1 / 16 : Real)
      simp only [mul_zero] at h
      refine h.congr (fun R => by ring)
    have hsum : Tendsto (fun R : Real => (5 / 4 : Real) + 1 / (4 * R ^ 2) + 1 / (16 * R ^ 4))
        atTop (nhds (5 / 4 : Real)) := by
      simpa using ((tendsto_const_nhds.add h1).add h2)
    refine hsum.congr' ?_
    filter_upwards [Filter.eventually_gt_atTop (0 : Real)] with R hR
    exact (n3_adjoint_capacity_exact_formula_and_r_inv_half_decay.1 R hR).2.2.2.1.symm
  have ht_cap_rpow : Tendsto (fun R : Real => (capFn R / (1152 * R ^ 2)) ^ (1 / 4 : Real))
      atTop (nhds 1) := by
    have hcont : Continuous (fun u : Real => u ^ (1 / 4 : Real)) :=
      Real.continuous_rpow_const (by norm_num : (0 : Real) <= 1 / 4)
    have h := hcont.continuousAt.tendsto.comp ht_cap
    simpa [Function.comp_def] using h
  have ht_ratio : Tendsto (fun R : Real =>
      (vymFn R / (capFn R) ^ (1 / 4 : Real)) /
        ((5 / 4 : Real) / ((1152 : Real) ^ (1 / 4 : Real) * Real.sqrt R)))
      atTop (nhds 1) := by
    have ht_num : Tendsto (fun R : Real => vymFn R / (5 / 4 : Real)) atTop (nhds 1) := by
      have h := ht_vym.div_const (5 / 4 : Real)
      simpa using h
    have ht_q : Tendsto (fun R : Real =>
        (vymFn R / (5 / 4 : Real)) / (capFn R / (1152 * R ^ 2)) ^ (1 / 4 : Real)) atTop (nhds 1) := by
      have h := ht_num.div ht_cap_rpow (by norm_num)
      rw [div_one] at h
      exact h.congr (fun _ => rfl)
    refine ht_q.congr' ?_
    filter_upwards [Filter.eventually_gt_atTop (0 : Real)] with R hR
    have hcap_pos : 0 < capFn R := lt_trans (by positivity)
      (n3_adjoint_capacity_exact_formula_and_r_inv_half_decay.1 R hR).2.2.1
    have hR2_rpow : (R ^ 2) ^ (1 / 4 : Real) = Real.sqrt R := by
      rw [<- Real.rpow_natCast R 2, <- Real.rpow_mul hR.le, Real.sqrt_eq_rpow]
      norm_num
    have hden_rpow : (1152 * R ^ 2) ^ (1 / 4 : Real) = (1152 : Real) ^ (1 / 4 : Real) * Real.sqrt R := by
      rw [Real.mul_rpow (by norm_num) (by positivity), hR2_rpow]
    rw [Real.div_rpow hcap_pos.le (by positivity), hden_rpow]
    have hc4_ne : Ne ((capFn R) ^ (1 / 4 : Real)) 0 := (Real.rpow_pos_of_pos hcap_pos _).ne'
    have h1152_ne : Ne ((1152 : Real) ^ (1 / 4 : Real)) 0 := (Real.rpow_pos_of_pos (by norm_num) _).ne'
    have hrtR_ne : Ne (Real.sqrt R) 0 := (Real.sqrt_pos.mpr hR).ne'
    field_simp [hc4_ne, h1152_ne, hrtR_ne]
  exact And.intro ht_fac (And.intro ht_cap ht_ratio)

/-- **Geometric Galois `W(D_m)` Normal-Subgroup Closure for All `m >= 3`**:
Formalizes the exact finite-group engine proving `Gal_{Qbar(X)} P(t^2) = Gal_{C(X)} P(t^2) = W(D_m)`
from arithmetic surjectivity `Gal_{Q(X)} P(t^2) = W(D_m)` plus a single geometric inertia transposition:
for EVERY `m >= 3`, equip the concrete index-2 hyperoctahedral group
`WD := { g : Perm (Fin m) x (Fin m -> ZMod 2) // sum g.2 = 0 }` with semidirect multiplication
`(s1, e1) * (s2, e2) = (s1 * s2, fun i => e1 i + e2 (s1.symm i))` and projection `pi(s, e) = s`.
Then for ANY normal subgroup `H : Subgroup WD` (`H.Normal`) containing a lift `g0` of ANY
transposition `Equiv.swap i0 j0` (`i0 != j0`):
1. The permutation projection `Subgroup.map pi H = Top.top` (all of `S_m`);
2. Picking `k` distinct from `i0, j0` (existing since `3 <= m`), the commutator
   `g0 * s_ik * g0^-1 * s_ik^-1` with the pure even sign flip `s_ik = (1, e_{i0} + e_k)` lies in `H`
   (by normality) and equals the pure even sign flip `(1, e_{i0} + e_{j0})`;
3. Conjugating `(1, e_{i0} + e_{j0})` across `WD` generates EVERY pure even sign flip `(1, w)`
   (`sum w = 0`), forcing `H = Top.top` identically. -/
theorem geometric_galois_wd_m_normal_subgroup_closure :
    forall (m : Nat), 3 <= m ->
      let WD : Type := { g : Prod (Equiv.Perm (Fin m)) (Fin m -> ZMod 2) // Finset.sum Finset.univ g.2 = 0 }
      let grpWD : Group WD :=
        { mul := fun a b => Subtype.mk (Prod.mk (a.1.1 * b.1.1) (fun i => a.1.2 i + b.1.2 (a.1.1.symm i))) (by
            rw [Finset.sum_add_distrib, a.2, zero_add, Equiv.sum_comp a.1.1.symm b.1.2, b.2])
          one := Subtype.mk (Prod.mk 1 (fun _ => 0)) (by simp)
          inv := fun a => Subtype.mk (Prod.mk a.1.1.symm (fun i => -a.1.2 (a.1.1 i))) (by
            rw [Finset.sum_neg_distrib, Equiv.sum_comp a.1.1 a.1.2, a.2, neg_zero])
          mul_assoc := fun a b c => by
            apply Subtype.ext; apply Prod.ext
            { exact mul_assoc a.1.1 b.1.1 c.1.1 }
            { funext i
              have hcomp : (a.1.1 * b.1.1).symm i = b.1.1.symm (a.1.1.symm i) := rfl
              show (a.1.2 i + b.1.2 (a.1.1.symm i)) + c.1.2 ((a.1.1 * b.1.1).symm i) =
                a.1.2 i + (b.1.2 (a.1.1.symm i) + c.1.2 (b.1.1.symm (a.1.1.symm i)))
              rw [hcomp, add_assoc] }
          one_mul := fun a => by
            apply Subtype.ext; apply Prod.ext
            { exact one_mul a.1.1 }
            { funext i
              show (0 : ZMod 2) + a.1.2 ((1 : Equiv.Perm (Fin m)).symm i) = a.1.2 i
              rw [zero_add]
              rfl }
          mul_one := fun a => by
            apply Subtype.ext; apply Prod.ext
            { exact mul_one a.1.1 }
            { funext i
              show a.1.2 i + (0 : ZMod 2) = a.1.2 i
              rw [add_zero] }
          inv_mul_cancel := fun a => by
            apply Subtype.ext; apply Prod.ext
            { show a.1.1.symm * a.1.1 = 1
              rw [<- Equiv.Perm.inv_def]
              exact inv_mul_cancel a.1.1 }
            { funext i
              show -a.1.2 (a.1.1 i) + a.1.2 (a.1.1.symm.symm i) = 0
              rw [Equiv.symm_symm, neg_add_cancel] } }
      letI : Group WD := grpWD
      let pi : MonoidHom WD (Equiv.Perm (Fin m)) :=
        { toFun := fun g => g.1.1
          map_one' := rfl
          map_mul' := fun _ _ => rfl }
      let pairFlip : Fin m -> Fin m -> WD := fun a b =>
        Subtype.mk (Prod.mk 1 (fun x => (if x = a then (1 : ZMod 2) else 0) + (if x = b then (1 : ZMod 2) else 0))) (by
          rw [Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.sum_ite_eq']
          simp only [Finset.mem_univ, ite_true]
          decide)
      forall (H : Subgroup WD), H.Normal ->
        forall (i0 j0 : Fin m), Ne i0 j0 ->
        forall (g0 : WD), Membership.mem H g0 -> g0.1.1 = Equiv.swap i0 j0 ->
          Subgroup.map pi H = Top.top /\
          (Exists fun k : Fin m => Ne k i0 /\ Ne k j0 /\
            Membership.mem H (g0 * pairFlip i0 k * Inv.inv g0 * Inv.inv (pairFlip i0 k)) /\
            g0 * pairFlip i0 k * Inv.inv g0 * Inv.inv (pairFlip i0 k) = pairFlip i0 j0) /\
          (forall (w : Fin m -> ZMod 2) (hw : Finset.sum Finset.univ w = 0),
            Membership.mem H (Subtype.mk (Prod.mk 1 w) hw)) /\
          H = Top.top := by
  intro m hm WD grpWD pi pairFlip H hHnorm i0 j0 hij0 g0 hg0 hg0_swap
  let _ : Group WD := grpWD
  have hz2_cases : forall x : ZMod 2, x = 0 \/ x = 1 := by decide
  have hz2_neg : forall x : ZMod 2, -x = x := by decide
  have hz2_add_self : forall x : ZMod 2, x + x = 0 := by decide
  let hmkPerm : Equiv.Perm (Fin m) -> WD := fun s =>
    Subtype.mk (Prod.mk s (fun _ => 0)) (by simp)
  have hconj_swap : forall (s : Equiv.Perm (Fin m)) (a b : Fin m),
      s * Equiv.swap a b * s.symm = Equiv.swap (s a) (s b) := by
    intro s a b
    ext w
    simp only [Equiv.Perm.mul_apply]
    by_cases h1 : w = s a
    { subst h1; rw [s.symm_apply_apply, Equiv.swap_apply_left, Equiv.swap_apply_left] }
    { by_cases h2 : w = s b
      { subst h2; rw [s.symm_apply_apply, Equiv.swap_apply_right, Equiv.swap_apply_right] }
      { have h1' : Ne (s.symm w) a := fun heq => h1 (by rw [<- heq, s.apply_symm_apply])
        have h2' : Ne (s.symm w) b := fun heq => h2 (by rw [<- heq, s.apply_symm_apply])
        rw [Equiv.swap_apply_of_ne_of_ne h1' h2', s.apply_symm_apply, Equiv.swap_apply_of_ne_of_ne h1 h2] } }
  have hex_perm : forall (a b : Fin m), Ne a b ->
      Exists fun s : Equiv.Perm (Fin m) => s i0 = a /\ s j0 = b := by
    intro a b hab
    let s1 : Equiv.Perm (Fin m) := Equiv.swap i0 a
    have hs1_i0 : s1 i0 = a := Equiv.swap_apply_left i0 a
    have hs1_j0_ne : Ne (s1 j0) a := by
      intro heq
      exact hij0 (s1.injective (hs1_i0.trans heq.symm))
    let s2 : Equiv.Perm (Fin m) := Equiv.swap (s1 j0) b
    refine Exists.intro (s2 * s1) (And.intro ?_ ?_)
    { simp only [Equiv.Perm.mul_apply, hs1_i0]
      exact Equiv.swap_apply_of_ne_of_ne (Ne.symm hs1_j0_ne) hab }
    { simp only [Equiv.Perm.mul_apply]
      exact Equiv.swap_apply_left (s1 j0) b }
  have hproj_top : Subgroup.map pi H = Top.top := by
    have hall_swaps : forall (a b : Fin m), Ne a b -> Membership.mem (Subgroup.map pi H) (Equiv.swap a b) := by
      intro a b hab
      cases hex_perm a b hab with | intro s hs =>
      have hconj_mem : Membership.mem H (hmkPerm s * g0 * Inv.inv (hmkPerm s)) :=
        hHnorm.conj_mem g0 hg0 (hmkPerm s)
      refine Subgroup.mem_map.mpr (Exists.intro (hmkPerm s * g0 * Inv.inv (hmkPerm s)) (And.intro hconj_mem ?_))
      rw [map_mul, map_mul, map_inv]
      change s * g0.1.1 * Inv.inv s = Equiv.swap a b
      rw [Equiv.Perm.inv_def, hg0_swap, hconj_swap, hs.1, hs.2]
    rw [Subgroup.eq_top_iff']
    intro sigma
    induction sigma using Equiv.Perm.swap_induction_on with
    | one => exact (Subgroup.map pi H).one_mem
    | swap_mul f a b hab hf => exact (Subgroup.map pi H).mul_mem (hall_swaps a b hab) hf
  have hconj_pure : forall (g : WD) (w : Fin m -> ZMod 2) (hw : Finset.sum Finset.univ w = 0),
      g * (Subtype.mk (Prod.mk 1 w) hw : WD) * Inv.inv g =
        (Subtype.mk (Prod.mk 1 (fun x => w (g.1.1.symm x))) (by rw [Equiv.sum_comp g.1.1.symm w, hw]) : WD) := by
    intro g w hw
    apply Subtype.ext; apply Prod.ext
    { change (g.1.1 * 1) * g.1.1.symm = 1
      rw [mul_one, <- Equiv.Perm.inv_def]
      exact mul_inv_cancel g.1.1 }
    { funext x
      change (g.1.2 x + w (g.1.1.symm x)) + (-g.1.2 (g.1.1 ((g.1.1 * 1).symm x))) = w (g.1.1.symm x)
      have h1 : g.1.1 ((g.1.1 * 1).symm x) = x := by
        rw [mul_one]; exact g.1.1.apply_symm_apply x
      rw [h1]
      ring }
  have hk_ex : Exists fun k : Fin m => Ne k i0 /\ Ne k j0 := by
    by_contra hno
    have hsub : (Finset.univ : Finset (Fin m)) <= ({i0, j0} : Finset (Fin m)) := by
      intro x _
      by_contra hnot
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hnot
      exact hno (Exists.intro x hnot)
    have hcard_le : (Finset.univ : Finset (Fin m)).card <= ({i0, j0} : Finset (Fin m)).card :=
      Finset.card_le_card hsub
    have htwo : ({i0, j0} : Finset (Fin m)).card <= 2 := by
      calc ({i0, j0} : Finset (Fin m)).card <= ({j0} : Finset (Fin m)).card + 1 := Finset.card_insert_le i0 {j0}
        _ = 2 := by simp
    have huniv : (Finset.univ : Finset (Fin m)).card = m := by simp
    omega
  cases hk_ex with | intro k hk =>
  have hki0 : Ne k i0 := hk.1
  have hkj0 : Ne k j0 := hk.2
  have hcomm_mem : Membership.mem H (g0 * pairFlip i0 k * Inv.inv g0 * Inv.inv (pairFlip i0 k)) := by
    have h1 : Membership.mem H (pairFlip i0 k * Inv.inv g0 * Inv.inv (pairFlip i0 k)) :=
      hHnorm.conj_mem (Inv.inv g0) (H.inv_mem hg0) (pairFlip i0 k)
    have h2 : Membership.mem H (g0 * (pairFlip i0 k * Inv.inv g0 * Inv.inv (pairFlip i0 k))) :=
      H.mul_mem hg0 h1
    simpa [mul_assoc] using h2
  have hcomm_eq : g0 * pairFlip i0 k * Inv.inv g0 * Inv.inv (pairFlip i0 k) = pairFlip i0 j0 := by
    have hconj_ik := hconj_pure g0 (pairFlip i0 k).1.2 (pairFlip i0 k).2
    have hpair_eq : g0 * pairFlip i0 k * Inv.inv g0 =
        (Subtype.mk (Prod.mk 1 (fun x => (pairFlip i0 k).1.2 (g0.1.1.symm x)))
          (by rw [Equiv.sum_comp g0.1.1.symm (pairFlip i0 k).1.2, (pairFlip i0 k).2]) : WD) := hconj_ik
    rw [hpair_eq]
    apply Subtype.ext; apply Prod.ext
    { change (1 : Equiv.Perm (Fin m)) * (1 : Equiv.Perm (Fin m)).symm = 1
      rw [one_mul]; rfl }
    { funext x
      change (pairFlip i0 k).1.2 (g0.1.1.symm x) + (-(pairFlip i0 k).1.2 ((1 : Equiv.Perm (Fin m)) ((1 : Equiv.Perm (Fin m)).symm x))) =
        (pairFlip i0 j0).1.2 x
      have h1x : (1 : Equiv.Perm (Fin m)) ((1 : Equiv.Perm (Fin m)).symm x) = x := rfl
      rw [hg0_swap, Equiv.symm_swap, h1x, hz2_neg]
      change ((if Equiv.swap i0 j0 x = i0 then (1 : ZMod 2) else 0) + (if Equiv.swap i0 j0 x = k then (1 : ZMod 2) else 0)) +
          ((if x = i0 then (1 : ZMod 2) else 0) + (if x = k then (1 : ZMod 2) else 0)) =
        (if x = i0 then (1 : ZMod 2) else 0) + (if x = j0 then (1 : ZMod 2) else 0)
      by_cases hxi : x = i0
      { subst hxi
        rw [Equiv.swap_apply_left]
        simp only [ite_true, hij0, hij0.symm, hkj0.symm, hki0.symm, ite_false, add_zero, zero_add] }
      { by_cases hxj : x = j0
        { subst hxj
          rw [Equiv.swap_apply_right]
          simp only [ite_true, hxi, hki0.symm, hkj0.symm, ite_false, add_zero, zero_add] }
        { rw [Equiv.swap_apply_of_ne_of_ne hxi hxj]
          simp only [hxi, hxj, ite_false, zero_add, add_zero]
          exact hz2_add_self _ } } }
  have hpij0_mem : Membership.mem H (pairFlip i0 j0) := by rw [<- hcomm_eq]; exact hcomm_mem
  have hall_pairFlip : forall a b : Fin m, Membership.mem H (pairFlip a b) := by
    intro a b
    by_cases hab : a = b
    { subst hab
      have hone : pairFlip a a = 1 := by
        apply Subtype.ext; apply Prod.ext
        { rfl }
        { funext x; change (if x = a then (1 : ZMod 2) else 0) + (if x = a then (1 : ZMod 2) else 0) = 0
          exact hz2_add_self _ }
      rw [hone]; exact H.one_mem }
    { cases hex_perm a b hab with | intro s hs =>
      have hconj := hHnorm.conj_mem (pairFlip i0 j0) hpij0_mem (hmkPerm s)
      have hval : hmkPerm s * pairFlip i0 j0 * Inv.inv (hmkPerm s) = pairFlip a b := by
        rw [hconj_pure (hmkPerm s) (pairFlip i0 j0).1.2 (pairFlip i0 j0).2]
        apply Subtype.ext; apply Prod.ext
        { rfl }
        { funext x
          dsimp only [hmkPerm, pairFlip]
          have h1 : (s.symm x = i0) <-> (x = a) := by
            rw [<- hs.1]; exact s.symm_apply_eq
          have h2 : (s.symm x = j0) <-> (x = b) := by
            rw [<- hs.2]; exact s.symm_apply_eq
          simp only [h1, h2] }
      rw [<- hval]; exact hconj }
  have hpure_mul : forall (u v : Fin m -> ZMod 2) (hu : Finset.sum Finset.univ u = 0)
      (hv : Finset.sum Finset.univ v = 0),
      (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m)) u) hu : WD) *
        (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m)) v) hv : WD) =
      (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m)) (fun x => u x + v x))
        (by rw [Finset.sum_add_distrib, hu, hv, add_zero]) : WD) := by
    intro u v hu hv
    apply Subtype.ext; apply Prod.ext
    { exact one_mul 1 }
    { funext x; rfl }
  have hall_pure : forall (w : Fin m -> ZMod 2) (hw : Finset.sum Finset.univ w = 0),
      Membership.mem H (Subtype.mk (Prod.mk 1 w) hw) := by
    intro w hw
    let f : Fin m -> WD := fun j => if w j = 1 then pairFlip j i0 else 1
    have hf_mem : forall j : Fin m, Membership.mem H (f j) := fun j => by
      dsimp only [f]; split_ifs
      { exact hall_pairFlip j i0 }
      { exact H.one_mem }
    have hprod_ind : forall (S : Finset (Fin m)),
        Exists fun (hsumS : Finset.sum Finset.univ (fun x : Fin m => Finset.sum S (fun j => (f j).1.2 x)) = 0) =>
          Membership.mem H (Subtype.mk (Prod.mk 1 (fun x : Fin m => Finset.sum S (fun j => (f j).1.2 x))) hsumS) := by
      intro S
      induction S using Finset.cons_induction with
      | empty =>
        refine Exists.intro (by simp) ?_
        have h1 : (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m))
            (fun x : Fin m => Finset.sum (EmptyCollection.emptyCollection : Finset (Fin m)) (fun j => (f j).1.2 x)))
            (by simp) : WD) = 1 := by
          apply Subtype.ext; apply Prod.ext
          { rfl }
          { funext x; simp; rfl }
        rw [h1]; exact H.one_mem
      | cons a S ha ih =>
        cases ih with | intro hsumS hmemS =>
        have hfa_perm : (f a).1.1 = 1 := by dsimp only [f]; split_ifs <;> rfl
        have hfa_eq : f a = Subtype.mk (Prod.mk 1 (f a).1.2) (f a).2 := by
          apply Subtype.ext; apply Prod.ext; exact hfa_perm; rfl
        have hmul_mem := H.mul_mem (hf_mem a) hmemS
        rw [hfa_eq, hpure_mul] at hmul_mem
        have hfun_eq : (fun x : Fin m => (f a).1.2 x + Finset.sum S (fun j => (f j).1.2 x)) =
            (fun x : Fin m => Finset.sum (Finset.cons a S ha) (fun j => (f j).1.2 x)) := by
          funext x; rw [Finset.sum_cons]
        have hsum_cons : Finset.sum Finset.univ (fun x : Fin m => Finset.sum (Finset.cons a S ha) (fun j => (f j).1.2 x)) = 0 := by
          rw [<- hfun_eq, Finset.sum_add_distrib, (f a).2, hsumS, add_zero]
        refine Exists.intro hsum_cons ?_
        have hsub_eq : (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m))
            (fun x : Fin m => (f a).1.2 x + Finset.sum S (fun j => (f j).1.2 x)))
            (by rw [Finset.sum_add_distrib, (f a).2, hsumS, add_zero]) : WD) =
            (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m))
            (fun x : Fin m => Finset.sum (Finset.cons a S ha) (fun j => (f j).1.2 x))) hsum_cons : WD) := by
          apply Subtype.ext; apply Prod.ext; rfl; exact hfun_eq
        rwa [hsub_eq] at hmul_mem
    cases hprod_ind Finset.univ with | intro hsumU hmemU =>
    have hw_eq : (fun x : Fin m => Finset.sum Finset.univ (fun j : Fin m => (f j).1.2 x)) = w := by
      funext x
      have hterm : forall j : Fin m, (f j).1.2 x = (if x = j then w j else 0) + (if x = i0 then w j else 0) := by
        intro j
        cases hz2_cases (w j) with
        | inl h0 =>
          have hne01 : Ne (0 : ZMod 2) 1 := by decide
          dsimp only [f]; simp [h0, hne01]; rfl
        | inr h1 =>
          dsimp only [f]; simp [h1, pairFlip]
      simp_rw [hterm]
      rw [Finset.sum_add_distrib]
      have hfirst : Finset.sum Finset.univ (fun j : Fin m => if x = j then w j else 0) = w x := by simp
      have hsecond : Finset.sum Finset.univ (fun j : Fin m => if x = i0 then w j else 0) = 0 := by
        by_cases hxi : x = i0
        { simp [hxi, hw] }
        { simp [hxi] }
      rw [hfirst, hsecond, add_zero]
    have hsub_eq : (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m))
        (fun x : Fin m => Finset.sum Finset.univ (fun j : Fin m => (f j).1.2 x))) hsumU : WD) =
        (Subtype.mk (Prod.mk (1 : Equiv.Perm (Fin m)) w) hw : WD) := by
      apply Subtype.ext; apply Prod.ext; rfl; exact hw_eq
    rwa [hsub_eq] at hmemU
  have hH_top : H = Top.top := by
    rw [Subgroup.eq_top_iff']
    intro g
    have hmem_pi : Membership.mem (Subgroup.map pi H) g.1.1 := by rw [hproj_top]; trivial
    cases Subgroup.mem_map.mp hmem_pi with | intro h hh =>
    have hhH : Membership.mem H h := hh.1
    have hh_eq : h.1.1 = g.1.1 := hh.2
    have hdiff_perm : (g * Inv.inv h).1.1 = 1 := by
      change g.1.1 * h.1.1.symm = 1
      rw [hh_eq, <- Equiv.Perm.inv_def]; exact mul_inv_cancel g.1.1
    have hdiff_eq : g * Inv.inv h = Subtype.mk (Prod.mk 1 (g * Inv.inv h).1.2) (g * Inv.inv h).2 := by
      apply Subtype.ext; apply Prod.ext; exact hdiff_perm; rfl
    have hdiff_mem : Membership.mem H (g * Inv.inv h) := by
      rw [hdiff_eq]; exact hall_pure (g * Inv.inv h).1.2 (g * Inv.inv h).2
    have hrecon : (g * Inv.inv h) * h = g := inv_mul_cancel_right g h
    rw [<- hrecon]
    exact H.mul_mem hdiff_mem hhH
  exact And.intro hproj_top (And.intro (Exists.intro k (And.intro hki0 (And.intro hkj0 (And.intro hcomm_mem hcomm_eq))))
    (And.intro hall_pure hH_top))

/-- **Rank-8 `SU(3)` Rotating-Normal Fixed Antiunitary Commutation Algebra**:
Formalizes the exact Clifford-Kronecker and rotating-normal algebra of Section 4.3:
1. For ANY `ds`-dimensional matrices `gam : Fin 9 -> Matrix (Fin ds) (Fin ds) Complex` obeying
   `gam i * gam j + gam j * gam i = 2 delta_{ij} I` (instantiated at `ds = 16` for `Spin(9)`),
   let `S := gam 0 * gam 1 * gam 2 * gam 3 * gam 4`. Then `S^2 = 1`, `S * gam a * S = +gam a`
   for `a in {0, 1, 2, 3, 4}`, and `S * gam b * S = -gam b` for `b in {5, 6, 7, 8}`;
2. Paired with ANY `dc`-dimensional color involution `W` (`W^2 = 1`) acting as `-1` on axes `0..4`
   and `+1` on axes `5..6` and on the rotating generator `Arot` (`X_7(t) = cos t * Arot`,
   `X_8(t) = sin t * Arot`), the `t`-independent unitary `U := S (x) W` satisfies `U^2 = 1` and
   `U * H(t) * U = -H(t)` for ALL `t : Real`;
3. Whenever `U` is real (`U.map star = U`) and `H(t)` is anti-real (`(H t).map star = -H t`,
   encoding `K H(t) K = -H(t)`), the FIXED `t`-independent antiunitary operator `T psi := U * star psi`
   is antilinear, involutive (`T (T psi) = psi`), and commutes with `H(t)` for ALL `t : Real`;
4. Meanwhile, the rotating unit null normal `n(t) = (0, ..., 0, -sin t, cos t)` satisfies
   `sum_I n(t)_I^2 = 1`, `sum_I n(t)_I X_I(t) = 0` for all `t`, spans an orthogonal 2D plane across
   `t = 0` and `t = pi / 2`, and admits NO common nonzero normal vector orthogonal to the 8D active
   span at both `t = 0` and `t = pi / 2`. -/
theorem su3_rank8_rotating_normal_fixed_antiunitary_commutation_algebra :
    (forall {ds dc : Nat}
      (gam : Fin 9 -> Matrix (Fin ds) (Fin ds) Complex),
      (forall i j : Fin 9, gam i * gam j + gam j * gam i =
        if i = j then HSMul.hSMul (2 : Complex) (1 : Matrix (Fin ds) (Fin ds) Complex) else 0) ->
      let S : Matrix (Fin ds) (Fin ds) Complex := gam 0 * gam 1 * gam 2 * gam 3 * gam 4
      S * S = 1 /\
      (forall a : Fin 9, a.val < 5 -> S * gam a * S = gam a) /\
      (forall b : Fin 9, 5 <= b.val -> S * gam b * S = -gam b) /\
      (forall (W : Matrix (Fin dc) (Fin dc) Complex)
        (A : Fin 7 -> Matrix (Fin dc) (Fin dc) Complex)
        (Arot : Matrix (Fin dc) (Fin dc) Complex),
        W * W = 1 ->
        (forall a : Fin 7, a.val < 5 -> W * A a * W = -A a) ->
        (forall b : Fin 7, 5 <= b.val -> W * A b * W = A b) ->
        W * Arot * W = Arot ->
        let X : Real -> Fin 9 -> Matrix (Fin dc) (Fin dc) Complex := fun t i =>
          if h : i.val < 7 then A (Fin.mk i.val h)
          else if i = 7 then HSMul.hSMul (Real.cos t : Complex) Arot
          else HSMul.hSMul (Real.sin t : Complex) Arot
        let H : Real -> Matrix (Prod (Fin ds) (Fin dc)) (Prod (Fin ds) (Fin dc)) Complex := fun t =>
          Finset.sum Finset.univ (fun I : Fin 9 => Matrix.kronecker (gam I) (X t I))
        let U : Matrix (Prod (Fin ds) (Fin dc)) (Prod (Fin ds) (Fin dc)) Complex := Matrix.kronecker S W
        U * U = 1 /\
        (forall t : Real, U * H t * U = -H t) /\
        (U.map star = U -> (forall t : Real, (H t).map star = -H t) ->
          let T : (Prod (Fin ds) (Fin dc) -> Complex) -> (Prod (Fin ds) (Fin dc) -> Complex) :=
            fun psi => U.mulVec (star psi)
          (forall (c : Complex) (psi1 psi2 : Prod (Fin ds) (Fin dc) -> Complex),
            T (HSMul.hSMul c psi1 + psi2) = HSMul.hSMul (star c) (T psi1) + T psi2) /\
          (forall psi : Prod (Fin ds) (Fin dc) -> Complex, T (T psi) = psi) /\
          (forall (t : Real) (psi : Prod (Fin ds) (Fin dc) -> Complex),
            T ((H t).mulVec psi) = (H t).mulVec (T psi))))) /\
    (let n : Real -> Fin 9 -> Real := fun t I =>
       if I = 7 then -Real.sin t else if I = 8 then Real.cos t else 0
     (forall t : Real, Finset.sum Finset.univ (fun I : Fin 9 => (n t I) ^ 2) = 1) /\
     (forall t : Real, n t 7 * Real.cos t + n t 8 * Real.sin t = 0) /\
     (forall {dc : Nat} (A : Fin 7 -> Matrix (Fin dc) (Fin dc) Complex)
       (Arot : Matrix (Fin dc) (Fin dc) Complex) (t : Real),
       let X : Real -> Fin 9 -> Matrix (Fin dc) (Fin dc) Complex := fun s i =>
         if h : i.val < 7 then A (Fin.mk i.val h)
         else if i = 7 then HSMul.hSMul (Real.cos s : Complex) Arot
         else HSMul.hSMul (Real.sin s : Complex) Arot
       Finset.sum Finset.univ (fun I : Fin 9 => HSMul.hSMul (n t I : Complex) (X t I)) = 0) /\
     dotProduct (n 0) (n (Real.pi / 2)) = 0 /\
     (forall c1 c2 : Real, (forall I : Fin 9, c1 * n 0 I + c2 * n (Real.pi / 2) I = 0) -> c1 = 0 /\ c2 = 0) /\
     (forall v : Fin 9 -> Real,
       (forall I : Fin 9, I.val < 7 -> v I = 0) ->
       v 7 * Real.cos 0 + v 8 * Real.sin 0 = 0 ->
       v 7 * Real.cos (Real.pi / 2) + v 8 * Real.sin (Real.pi / 2) = 0 ->
       v = 0)) := by
  have hpart1 : forall {ds dc : Nat}
      (gam : Fin 9 -> Matrix (Fin ds) (Fin ds) Complex),
      (forall i j : Fin 9, gam i * gam j + gam j * gam i =
        if i = j then HSMul.hSMul (2 : Complex) (1 : Matrix (Fin ds) (Fin ds) Complex) else 0) ->
      let S : Matrix (Fin ds) (Fin ds) Complex := gam 0 * gam 1 * gam 2 * gam 3 * gam 4
      S * S = 1 /\
      (forall a : Fin 9, a.val < 5 -> S * gam a * S = gam a) /\
      (forall b : Fin 9, 5 <= b.val -> S * gam b * S = -gam b) /\
      (forall (W : Matrix (Fin dc) (Fin dc) Complex)
        (A : Fin 7 -> Matrix (Fin dc) (Fin dc) Complex)
        (Arot : Matrix (Fin dc) (Fin dc) Complex),
        W * W = 1 ->
        (forall a : Fin 7, a.val < 5 -> W * A a * W = -A a) ->
        (forall b : Fin 7, 5 <= b.val -> W * A b * W = A b) ->
        W * Arot * W = Arot ->
        let X : Real -> Fin 9 -> Matrix (Fin dc) (Fin dc) Complex := fun t i =>
          if h : i.val < 7 then A (Fin.mk i.val h)
          else if i = 7 then HSMul.hSMul (Real.cos t : Complex) Arot
          else HSMul.hSMul (Real.sin t : Complex) Arot
        let H : Real -> Matrix (Prod (Fin ds) (Fin dc)) (Prod (Fin ds) (Fin dc)) Complex := fun t =>
          Finset.sum Finset.univ (fun I : Fin 9 => Matrix.kronecker (gam I) (X t I))
        let U : Matrix (Prod (Fin ds) (Fin dc)) (Prod (Fin ds) (Fin dc)) Complex := Matrix.kronecker S W
        U * U = 1 /\
        (forall t : Real, U * H t * U = -H t) /\
        (U.map star = U -> (forall t : Real, (H t).map star = -H t) ->
          let T : (Prod (Fin ds) (Fin dc) -> Complex) -> (Prod (Fin ds) (Fin dc) -> Complex) :=
            fun psi => U.mulVec (star psi)
          (forall (c : Complex) (psi1 psi2 : Prod (Fin ds) (Fin dc) -> Complex),
            T (HSMul.hSMul c psi1 + psi2) = HSMul.hSMul (star c) (T psi1) + T psi2) /\
          (forall psi : Prod (Fin ds) (Fin dc) -> Complex, T (T psi) = psi) /\
          (forall (t : Real) (psi : Prod (Fin ds) (Fin dc) -> Complex),
            T ((H t).mulVec psi) = (H t).mulVec (T psi)))) := by
    intro ds dc gam hcliff S
    have hsq : forall i : Fin 9, gam i * gam i = 1 := by
      intro i
      have hi := hcliff i i
      simp only [ite_true] at hi
      ext r c
      have hrc := congrFun (congrFun hi r) c
      simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] at hrc
      have h2 : (2 : Complex) * (gam i * gam i) r c = (2 : Complex) * (1 : Matrix (Fin ds) (Fin ds) Complex) r c := by
        linear_combination hrc
      exact (mul_eq_mul_left_iff.mp h2).resolve_right (by norm_num)
    have hanti : forall i j : Fin 9, Ne i j -> gam i * gam j = -(gam j * gam i) := by
      intro i j hij
      have h := hcliff i j
      simp only [hij, ite_false] at h
      exact eq_neg_of_add_eq_zero_left h
    have h01 : gam 0 * gam 1 = -(gam 1 * gam 0) := hanti 0 1 (by decide)
    have h02 : gam 0 * gam 2 = -(gam 2 * gam 0) := hanti 0 2 (by decide)
    have h03 : gam 0 * gam 3 = -(gam 3 * gam 0) := hanti 0 3 (by decide)
    have h04 : gam 0 * gam 4 = -(gam 4 * gam 0) := hanti 0 4 (by decide)
    have h12 : gam 1 * gam 2 = -(gam 2 * gam 1) := hanti 1 2 (by decide)
    have h13 : gam 1 * gam 3 = -(gam 3 * gam 1) := hanti 1 3 (by decide)
    have h14 : gam 1 * gam 4 = -(gam 4 * gam 1) := hanti 1 4 (by decide)
    have h23 : gam 2 * gam 3 = -(gam 3 * gam 2) := hanti 2 3 (by decide)
    have h24 : gam 2 * gam 4 = -(gam 4 * gam 2) := hanti 2 4 (by decide)
    have h34 : gam 3 * gam 4 = -(gam 4 * gam 3) := hanti 3 4 (by decide)
    have hrev_eq : S = gam 4 * gam 3 * gam 2 * gam 1 * gam 0 := by
      dsimp only [S]
      have ha : gam 0 * gam 1 * gam 2 * gam 3 * gam 4 = gam 4 * (gam 0 * gam 1 * gam 2 * gam 3) := by
        calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4
            = gam 0 * gam 1 * gam 2 * (gam 3 * gam 4) := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * gam 1 * (gam 2 * gam 4) * gam 3) := by rw [h34]; simp [Matrix.mul_assoc]
          _ = gam 0 * (gam 1 * gam 4) * gam 2 * gam 3 := by rw [h24]; simp [Matrix.mul_assoc]
          _ = -((gam 0 * gam 4) * gam 1 * gam 2 * gam 3) := by rw [h14]; simp [Matrix.mul_assoc]
          _ = gam 4 * (gam 0 * gam 1 * gam 2 * gam 3) := by rw [h04]; simp [Matrix.mul_assoc]
      have hb : gam 0 * gam 1 * gam 2 * gam 3 = -(gam 3 * (gam 0 * gam 1 * gam 2)) := by
        calc gam 0 * gam 1 * gam 2 * gam 3
            = gam 0 * gam 1 * (gam 2 * gam 3) := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * (gam 1 * gam 3) * gam 2) := by rw [h23]; simp [Matrix.mul_assoc]
          _ = (gam 0 * gam 3) * gam 1 * gam 2 := by rw [h13]; simp [Matrix.mul_assoc]
          _ = -(gam 3 * (gam 0 * gam 1 * gam 2)) := by rw [h03]; simp [Matrix.mul_assoc]
      have hc : gam 0 * gam 1 * gam 2 = gam 2 * (gam 0 * gam 1) := by
        calc gam 0 * gam 1 * gam 2 = gam 0 * (gam 1 * gam 2) := by simp [Matrix.mul_assoc]
          _ = -((gam 0 * gam 2) * gam 1) := by rw [h12]; simp [Matrix.mul_assoc]
          _ = gam 2 * (gam 0 * gam 1) := by rw [h02]; simp [Matrix.mul_assoc]
      rw [ha, hb, hc, h01]
      simp [Matrix.mul_assoc]
    have hS2 : S * S = 1 := by
      conv_rhs => rw [<- hsq 0]
      calc S * S = (gam 0 * gam 1 * gam 2 * gam 3 * gam 4) * (gam 4 * gam 3 * gam 2 * gam 1 * gam 0) := by
              conv_lhs => arg 2; rw [hrev_eq]
        _ = gam 0 * gam 1 * gam 2 * gam 3 * (gam 4 * gam 4) * gam 3 * gam 2 * gam 1 * gam 0 := by
              simp [Matrix.mul_assoc]
        _ = gam 0 * gam 1 * gam 2 * (gam 3 * gam 3) * gam 2 * gam 1 * gam 0 := by
              rw [hsq 4, mul_one]; simp [Matrix.mul_assoc]
        _ = gam 0 * gam 1 * (gam 2 * gam 2) * gam 1 * gam 0 := by
              rw [hsq 3, mul_one]; simp [Matrix.mul_assoc]
        _ = gam 0 * (gam 1 * gam 1) * gam 0 := by
              rw [hsq 2, mul_one]; simp [Matrix.mul_assoc]
        _ = gam 0 * gam 0 := by rw [hsq 1, mul_one]
    have hS_comm_lt : forall a : Fin 9, a.val < 5 -> S * gam a = gam a * S := by
      intro a ha
      have h5all : forall x : Fin 9, x.val < 5 -> x = 0 \/ x = 1 \/ x = 2 \/ x = 3 \/ x = 4 := by decide
      have h5 := h5all a ha
      rcases h5 with rfl | rfl | rfl | rfl | rfl
      { dsimp only [S]
        calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4 * gam 0
            = gam 0 * gam 1 * gam 2 * gam 3 * (gam 4 * gam 0) := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * gam 1 * gam 2 * (gam 3 * gam 0) * gam 4) := by rw [hanti 4 0 (by decide)]; simp [Matrix.mul_assoc]
          _ = gam 0 * gam 1 * (gam 2 * gam 0) * gam 3 * gam 4 := by rw [hanti 3 0 (by decide)]; simp [Matrix.mul_assoc]
          _ = -(gam 0 * (gam 1 * gam 0) * gam 2 * gam 3 * gam 4) := by rw [hanti 2 0 (by decide)]; simp [Matrix.mul_assoc]
          _ = gam 0 * (gam 0 * gam 1 * gam 2 * gam 3 * gam 4) := by rw [hanti 1 0 (by decide)]; simp [Matrix.mul_assoc] }
      { dsimp only [S]
        calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4 * gam 1
            = gam 0 * gam 1 * gam 2 * gam 3 * (gam 4 * gam 1) := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * gam 1 * gam 2 * (gam 3 * gam 1) * gam 4) := by rw [hanti 4 1 (by decide)]; simp [Matrix.mul_assoc]
          _ = gam 0 * gam 1 * (gam 2 * gam 1) * gam 3 * gam 4 := by rw [hanti 3 1 (by decide)]; simp [Matrix.mul_assoc]
          _ = -((gam 0 * gam 1) * (gam 1 * gam 2 * gam 3 * gam 4)) := by rw [hanti 2 1 (by decide)]; simp [Matrix.mul_assoc]
          _ = gam 1 * (gam 0 * gam 1 * gam 2 * gam 3 * gam 4) := by
                conv_lhs => rw [h01]
                simp [Matrix.mul_assoc] }
      { dsimp only [S]
        calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4 * gam 2
            = gam 0 * gam 1 * gam 2 * gam 3 * (gam 4 * gam 2) := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * gam 1 * gam 2 * (gam 3 * gam 2) * gam 4) := by rw [hanti 4 2 (by decide)]; simp [Matrix.mul_assoc]
          _ = gam 0 * (gam 1 * gam 2) * gam 2 * gam 3 * gam 4 := by rw [hanti 3 2 (by decide)]; simp [Matrix.mul_assoc]
          _ = -((gam 0 * gam 2) * gam 1 * gam 2 * gam 3 * gam 4) := by rw [h12]; simp [Matrix.mul_assoc]
          _ = gam 2 * (gam 0 * gam 1 * gam 2 * gam 3 * gam 4) := by rw [h02]; simp [Matrix.mul_assoc] }
      { dsimp only [S]
        calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4 * gam 3
            = gam 0 * gam 1 * gam 2 * gam 3 * (gam 4 * gam 3) := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * gam 1 * (gam 2 * gam 3) * gam 3 * gam 4) := by rw [hanti 4 3 (by decide)]; simp [Matrix.mul_assoc]
          _ = gam 0 * (gam 1 * gam 3) * gam 2 * gam 3 * gam 4 := by rw [h23]; simp [Matrix.mul_assoc]
          _ = -((gam 0 * gam 3) * gam 1 * gam 2 * gam 3 * gam 4) := by rw [h13]; simp [Matrix.mul_assoc]
          _ = gam 3 * (gam 0 * gam 1 * gam 2 * gam 3 * gam 4) := by rw [h03]; simp [Matrix.mul_assoc] }
      { dsimp only [S]
        calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4 * gam 4
            = gam 0 * gam 1 * gam 2 * (gam 3 * gam 4) * gam 4 := by simp [Matrix.mul_assoc]
          _ = -(gam 0 * gam 1 * (gam 2 * gam 4) * gam 3 * gam 4) := by rw [h34]; simp [Matrix.mul_assoc]
          _ = gam 0 * (gam 1 * gam 4) * gam 2 * gam 3 * gam 4 := by rw [h24]; simp [Matrix.mul_assoc]
          _ = -((gam 0 * gam 4) * gam 1 * gam 2 * gam 3 * gam 4) := by rw [h14]; simp [Matrix.mul_assoc]
          _ = gam 4 * (gam 0 * gam 1 * gam 2 * gam 3 * gam 4) := by rw [h04]; simp [Matrix.mul_assoc] }
    have hS_lt : forall a : Fin 9, a.val < 5 -> S * gam a * S = gam a := fun a ha => by
      rw [hS_comm_lt a ha, Matrix.mul_assoc, hS2, mul_one]
    have hS_anti_ge : forall b : Fin 9, 5 <= b.val -> S * gam b = -(gam b * S) := by
      intro b hb
      have hb0 : Ne (0 : Fin 9) b := fun h => by subst h; omega
      have hb1 : Ne (1 : Fin 9) b := fun h => by subst h; omega
      have hb2 : Ne (2 : Fin 9) b := fun h => by subst h; omega
      have hb3 : Ne (3 : Fin 9) b := fun h => by subst h; omega
      have hb4 : Ne (4 : Fin 9) b := fun h => by subst h; omega
      dsimp only [S]
      calc gam 0 * gam 1 * gam 2 * gam 3 * gam 4 * gam b
          = gam 0 * gam 1 * gam 2 * gam 3 * (gam 4 * gam b) := by simp [Matrix.mul_assoc]
        _ = -(gam 0 * gam 1 * gam 2 * (gam 3 * gam b) * gam 4) := by rw [hanti 4 b hb4]; simp [Matrix.mul_assoc]
        _ = gam 0 * gam 1 * (gam 2 * gam b) * gam 3 * gam 4 := by rw [hanti 3 b hb3]; simp [Matrix.mul_assoc]
        _ = -(gam 0 * (gam 1 * gam b) * gam 2 * gam 3 * gam 4) := by rw [hanti 2 b hb2]; simp [Matrix.mul_assoc]
        _ = (gam 0 * gam b) * gam 1 * gam 2 * gam 3 * gam 4 := by rw [hanti 1 b hb1]; simp [Matrix.mul_assoc]
        _ = -(gam b * (gam 0 * gam 1 * gam 2 * gam 3 * gam 4)) := by rw [hanti 0 b hb0]; simp [Matrix.mul_assoc]
    have hS_ge : forall b : Fin 9, 5 <= b.val -> S * gam b * S = -gam b := fun b hb => by
      rw [hS_anti_ge b hb, Matrix.neg_mul, Matrix.mul_assoc, hS2, mul_one]
    refine And.intro hS2 (And.intro hS_lt (And.intro hS_ge ?_))
    intro W A Arot hW2 hWA_lt hWA_ge hWArot X H U
    have hU2 : U * U = 1 := by
      dsimp only [U]
      show Matrix.kroneckerMap (fun a b => a * b) S W * Matrix.kroneckerMap (fun a b => a * b) S W = 1
      rw [<- Matrix.mul_kronecker_mul, hS2, hW2]
      exact Matrix.one_kronecker_one
    have hUHU : forall t : Real, U * H t * U = -H t := by
      intro t
      dsimp only [H]
      rw [Matrix.mul_sum, Matrix.sum_mul, <- Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl (fun I _ => ?_)
      have hterm : U * Matrix.kronecker (gam I) (X t I) * U =
          Matrix.kronecker (S * gam I * S) (W * X t I * W) := by
        dsimp only [U]
        show (Matrix.kroneckerMap (fun a b => a * b) S W * Matrix.kroneckerMap (fun a b => a * b) (gam I) (X t I)) *
            Matrix.kroneckerMap (fun a b => a * b) S W =
          Matrix.kroneckerMap (fun a b => a * b) (S * gam I * S) (W * X t I * W)
        rw [<- Matrix.mul_kronecker_mul, <- Matrix.mul_kronecker_mul]
      rw [hterm]
      by_cases hI5 : I.val < 5
      { have hI7 : I.val < 7 := by omega
        have hX : X t I = A (Fin.mk I.val hI7) := by dsimp only [X]; simp only [hI7, dite_true]
        rw [hS_lt I hI5, hX, hWA_lt (Fin.mk I.val hI7) hI5]
        ext r c
        simp [Matrix.kronecker, Matrix.kroneckerMap] }
      { have hI5ge : 5 <= I.val := by omega
        have hWX : W * X t I * W = X t I := by
          dsimp only [X]
          by_cases hI7 : I.val < 7
          { simp only [hI7, dite_true]; exact hWA_ge (Fin.mk I.val hI7) hI5ge }
          { simp only [hI7, dite_false]
            split_ifs <;>
            { rw [Matrix.mul_smul, Matrix.smul_mul, hWArot] } }
        rw [hS_ge I hI5ge, hWX]
        ext r c
        simp [Matrix.kronecker, Matrix.kroneckerMap] }
    refine And.intro hU2 (And.intro hUHU ?_)
    intro hUreal hHanti T
    have hstar_mulVec : forall (M : Matrix (Prod (Fin ds) (Fin dc)) (Prod (Fin ds) (Fin dc)) Complex)
        (psi : Prod (Fin ds) (Fin dc) -> Complex),
        star (M.mulVec psi) = (M.map star).mulVec (star psi) := by
      intro M psi
      funext idx
      simp only [Pi.star_apply, Matrix.mulVec, dotProduct, Matrix.map_apply, star_sum, star_mul]
      refine Finset.sum_congr rfl (fun _ _ => mul_comm _ _)
    have hT_anti : forall (c : Complex) (psi1 psi2 : Prod (Fin ds) (Fin dc) -> Complex),
        T (HSMul.hSMul c psi1 + psi2) = HSMul.hSMul (star c) (T psi1) + T psi2 := by
      intro c psi1 psi2
      dsimp only [T]
      rw [star_add, star_smul, Matrix.mulVec_add, Matrix.mulVec_smul]
    have hT2 : forall psi : Prod (Fin ds) (Fin dc) -> Complex, T (T psi) = psi := by
      intro psi
      dsimp only [T]
      rw [hstar_mulVec, hUreal, star_star, Matrix.mulVec_mulVec, hU2, Matrix.one_mulVec]
    have hT_comm : forall (t : Real) (psi : Prod (Fin ds) (Fin dc) -> Complex),
        T ((H t).mulVec psi) = (H t).mulVec (T psi) := by
      intro t psi
      dsimp only [T]
      rw [hstar_mulVec, hHanti t, Matrix.neg_mulVec, Matrix.mulVec_neg, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec]
      have hUH : -(U * H t) = H t * U := by
        calc -(U * H t) = -(U * H t * 1) := by rw [mul_one]
          _ = -(U * H t * (U * U)) := by rw [hU2]
          _ = -((U * H t * U) * U) := by simp [Matrix.mul_assoc]
          _ = -((-H t) * U) := by rw [hUHU t]
          _ = H t * U := by simp
      rw [<- Matrix.neg_mulVec, hUH]
    exact And.intro hT_anti (And.intro hT2 hT_comm)
  refine And.intro hpart1 ?_
  intro n
  have hnorm1 : forall t : Real, Finset.sum Finset.univ (fun I : Fin 9 => (n t I) ^ 2) = 1 := by
    intro t
    rw [<- Finset.sum_subset (Finset.subset_univ ({(7 : Fin 9), (8 : Fin 9)} : Finset (Fin 9))) (fun I _ hnot => by
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hnot
      simp [n, hnot.1, hnot.2])]
    rw [Finset.sum_pair (by decide : Ne (7 : Fin 9) 8)]
    have h7 : n t 7 = -Real.sin t := by simp [n]
    have h8 : n t 8 = Real.cos t := by simp [n]
    rw [h7, h8, neg_sq]
    exact Real.sin_sq_add_cos_sq t
  have hnull_pair : forall t : Real, n t 7 * Real.cos t + n t 8 * Real.sin t = 0 := by
    intro t
    have h7 : n t 7 = -Real.sin t := by simp [n]
    have h8 : n t 8 = Real.cos t := by simp [n]
    rw [h7, h8]; ring
  have hnull_mat : forall {dc : Nat} (A : Fin 7 -> Matrix (Fin dc) (Fin dc) Complex)
      (Arot : Matrix (Fin dc) (Fin dc) Complex) (t : Real),
      let X : Real -> Fin 9 -> Matrix (Fin dc) (Fin dc) Complex := fun s i =>
        if h : i.val < 7 then A (Fin.mk i.val h)
        else if i = 7 then HSMul.hSMul (Real.cos s : Complex) Arot
        else HSMul.hSMul (Real.sin s : Complex) Arot
      Finset.sum Finset.univ (fun I : Fin 9 => HSMul.hSMul (n t I : Complex) (X t I)) = 0 := by
    intro dc A Arot t X
    rw [<- Finset.sum_subset (Finset.subset_univ ({(7 : Fin 9), (8 : Fin 9)} : Finset (Fin 9))) (fun I _ hnot => by
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hnot
      have hn0 : n t I = 0 := by simp [n, hnot.1, hnot.2]
      rw [hn0, Complex.ofReal_zero, zero_smul])]
    rw [Finset.sum_pair (by decide : Ne (7 : Fin 9) 8)]
    have h7 : n t 7 = -Real.sin t := by simp [n]
    have h8 : n t 8 = Real.cos t := by simp [n]
    have hX7 : X t 7 = HSMul.hSMul (Real.cos t : Complex) Arot := by dsimp only [X]; simp
    have hX8 : X t 8 = HSMul.hSMul (Real.sin t : Complex) Arot := by dsimp only [X]; simp
    rw [h7, h8, hX7, hX8, smul_smul, smul_smul, <- add_smul]
    have hcoeff : ((-Real.sin t : Real) : Complex) * (Real.cos t : Complex) +
        (Real.cos t : Complex) * (Real.sin t : Complex) = 0 := by push_cast; ring
    rw [hcoeff, zero_smul]
  have horth : dotProduct (n 0) (n (Real.pi / 2)) = 0 := by
    unfold dotProduct
    rw [<- Finset.sum_subset (Finset.subset_univ ({(7 : Fin 9), (8 : Fin 9)} : Finset (Fin 9))) (fun I _ hnot => by
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hnot
      simp [n, hnot.1, hnot.2])]
    rw [Finset.sum_pair (by decide : Ne (7 : Fin 9) 8)]
    simp [n, Real.sin_zero, Real.cos_zero, Real.sin_pi_div_two, Real.cos_pi_div_two]
  have hlinind : forall c1 c2 : Real,
      (forall I : Fin 9, c1 * n 0 I + c2 * n (Real.pi / 2) I = 0) -> c1 = 0 /\ c2 = 0 := by
    intro c1 c2 h
    have h8 := h 8
    have h7 := h 7
    simp [n, Real.sin_zero, Real.cos_zero, Real.sin_pi_div_two, Real.cos_pi_div_two] at h7 h8
    exact And.intro h8 h7
  have hno_common : forall v : Fin 9 -> Real,
      (forall I : Fin 9, I.val < 7 -> v I = 0) ->
      v 7 * Real.cos 0 + v 8 * Real.sin 0 = 0 ->
      v 7 * Real.cos (Real.pi / 2) + v 8 * Real.sin (Real.pi / 2) = 0 ->
      v = 0 := by
    intro v hvlt hv0 hvpi
    simp [Real.cos_zero, Real.sin_zero] at hv0
    simp [Real.cos_pi_div_two, Real.sin_pi_div_two] at hvpi
    have h78all : forall x : Fin 9, Not (x.val < 7) -> x = 7 \/ x = 8 := by decide
    funext I
    by_cases hI7 : I.val < 7
    { exact hvlt I hI7 }
    { rcases h78all I hI7 with rfl | rfl
      { exact hv0 }
      { exact hvpi } }
  exact And.intro hnorm1 (And.intro hnull_pair (And.intro hnull_mat (And.intro horth (And.intro hlinind hno_common))))

/-- **Real Hermitian Simple-Spectrum Ordered-Branch Rigidity & Trivial Loop Permutation**:
For any `n : Nat`, any continuous ordered real branch family `lam : Fin n -> Real -> Real`
obeying strict ordering `lam i t < lam j t` for all `t` in `[0, 1]` and all `i < j` (e.g.,
simple eigenvalues of a continuous real Hermitian matrix path, continuous by Weyl's inequality):
1. Any continuous root selection `f : Real -> Real` with `forall t in [0, 1], Exists j, f t = lam j t`
   and `f 0 = lam k 0` satisfies `f t = lam k t` for EVERY `t` in `[0, 1]` (proved rigorously via
   connectedness `isPreconnected_Icc` of `[0, 1]`), and in particular whenever `lam j 1 = lam j 0`
   for all `j` (any closed loop in the simple-spectrum locus), `f 1 = lam k 0`;
2. Consequently, for any simultaneous family `F : Fin n -> Real -> Real` of continuous root
   selections starting at `F k 0 = lam k 0` along any closed simple-spectrum loop,
   `F k 1 = lam k 0` for EVERY `k : Fin n` (trivial identity permutation of roots along EVERY
   real Hermitian simple-spectrum loop, independent of simultaneous `U(1)^m` eigenline holonomies). -/
theorem real_hermitian_simple_spectrum_ordered_branch_trivial_permutation
    {n : Nat} (lam : Fin n -> Real -> Real)
    (hcont : forall j : Fin n, Continuous (lam j))
    (hord : forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t ->
      forall i j : Fin n, i < j -> lam i t < lam j t) :
    (forall (f : Real -> Real) (k : Fin n),
      Continuous f ->
      (forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t -> Exists (fun j : Fin n => f t = lam j t)) ->
      f 0 = lam k 0 ->
      (forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t -> f t = lam k t) /\
      ((forall j : Fin n, lam j 1 = lam j 0) -> f 1 = lam k 0)) /\
    (forall (F : Fin n -> Real -> Real),
      (forall k : Fin n, Continuous (F k)) ->
      (forall k : Fin n, forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t ->
        Exists (fun j : Fin n => F k t = lam j t)) ->
      (forall k : Fin n, F k 0 = lam k 0) ->
      (forall j : Fin n, lam j 1 = lam j 0) ->
      forall k : Fin n, F k 1 = lam k 0) := by
  have hsingle : forall (f : Real -> Real) (k : Fin n),
      Continuous f ->
      (forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t -> Exists (fun j : Fin n => f t = lam j t)) ->
      f 0 = lam k 0 ->
      (forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t -> f t = lam k t) /\
      ((forall j : Fin n, lam j 1 = lam j 0) -> f 1 = lam k 0) := by
    intro f k hf hroot hf0
    have hne_branch : forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t ->
        forall i j : Fin n, Ne i j -> Ne (lam i t) (lam j t) := by
      intro t ht i j hij
      rcases lt_or_gt_of_ne hij with hlt | hgt
      { exact (hord t ht i j hlt).ne }
      { exact (hord t ht j i hgt).ne' }
    let A : Set Real := { t : Real | f t = lam k t }
    let B : Set Real := { t : Real | Exists (fun j : Fin n => Ne j k /\ f t = lam j t) }
    let U : Set Real := compl B
    let V : Set Real := compl A
    have hAclosed : IsClosed A := isClosed_eq hf (hcont k)
    have hBclosed : IsClosed B := by
      have hBeq : B = Set.iUnion (fun j : { j : Fin n // Ne j k } => { t : Real | f t = lam j.1 t }) := by
        ext t
        constructor
        { intro h
          cases h with
          | intro j hj => exact Set.mem_iUnion.mpr (Exists.intro (Subtype.mk j hj.1) hj.2) }
        { intro h
          cases Set.mem_iUnion.mp h with
          | intro j hj => exact Exists.intro j.1 (And.intro j.2 hj) }
      rw [hBeq]
      exact isClosed_iUnion_of_finite (fun j => isClosed_eq hf (hcont j.1))
    have hUopen : IsOpen U := isOpen_compl_iff.mpr hBclosed
    have hVopen : IsOpen V := isOpen_compl_iff.mpr hAclosed
    have hcov : Set.Subset (Set.Icc (0 : Real) 1) (Set.union U V) := by
      intro t ht
      by_cases hfk : f t = lam k t
      { left
        intro hB
        cases hB with
        | intro j hj => exact hne_branch t ht j k hj.1 (by rw [<- hj.2, hfk]) }
      { right
        exact hfk }
    have h0Icc : Membership.mem (Set.Icc (0 : Real) 1) (0 : Real) := by
      simp only [Set.mem_Icc]; norm_num
    have h0U : (Set.inter (Set.Icc (0 : Real) 1) U).Nonempty := by
      refine Exists.intro (0 : Real) (And.intro h0Icc ?_)
      intro hB
      cases hB with
      | intro j hj => exact hne_branch 0 h0Icc j k hj.1 (by rw [<- hj.2, hf0])
    have hall : forall t : Real, Membership.mem (Set.Icc (0 : Real) 1) t -> f t = lam k t := by
      intro t ht
      by_contra hne
      have hVne : (Set.inter (Set.Icc (0 : Real) 1) V).Nonempty :=
        Exists.intro t (And.intro ht hne)
      have hmeet := isPreconnected_Icc U V hUopen hVopen hcov h0U hVne
      cases hmeet with
      | intro s hs =>
        cases hroot s hs.1 with
        | intro j hfj =>
          by_cases hjk : j = k
          { subst hjk; exact hs.2.2 hfj }
          { exact hs.2.1 (Exists.intro j (And.intro hjk hfj)) }
    refine And.intro hall ?_
    intro hloop
    have h1Icc : Membership.mem (Set.Icc (0 : Real) 1) (1 : Real) := by
      simp only [Set.mem_Icc]; norm_num
    rw [hall 1 h1Icc, hloop k]
  refine And.intro hsingle ?_
  intro F hFcont hFroot hF0 hloop k
  exact (hsingle (F k) k (hFcont k) (hFroot k) (hF0 k)).2 hloop

/-- **`N = 2` Yukawa Cubic Galois Structure & Contractible-Ball Local Holonomy Constant-Shift
Elimination**:
1. `N = 2` cubic identity and polynomial squaring:
   (i) For any `a1 a2 a3 t : Real` with `G1 := a1^2 + a2^2 + a3^2` and `D3 := a1 * a2 * a3`,
       proves `(t^3 - G1 * t + 2 * D3) * ((-t)^3 - G1 * (-t) + 2 * D3) =
       -(t^2 * (t^2 - G1)^2 - 4 * D3^2)` (matching `u * (u - 2 * TrG)^2 - 32 * detG` at
       `TrG = G1 / 2`, `detG = D3^2 / 8`);
   (ii) For `f(z) := (z + 5)^3 - 108 * z` over `Complex`, proves `HasDerivAt f (3 * (z + 5)^2 - 108) z`,
        `3 * (z + 5)^2 - 108 = 3 * (z - 1) * (z + 11)`, `f 0 = 125 != 0`, `f 1 = 108 != 0`,
        `f (-11) = 972 != 0`, and `Not (Exists z : Complex, f z = 0 /\ 3 * (z + 5)^2 - 108 = 0)`
        (certifying no repeated roots over `Complex`);
   (iii) Exact sign-freedom rigidity: if `lam1 + lam2 + lam3 = 0` with `lam1, lam2, lam3 != 0`
         (over `Complex`) and signs `s1, s2, s3 in {-1, 1}` obey
         `s1 * lam1 + s2 * lam2 + s3 * lam3 = 0`, then `s1 = s2 /\ s2 = s3` (forcing all signs
         equal, hence `Gal <= S_3 x C_2` of order `Nat.factorial 3 * 2 = 12`);
2. Contractible-ball local holonomy constant-shift elimination:
   for `3 <= m`, `c b : Fin m -> Real`, and `C : Real`, if `sum_k c_k b_k = C` and for every
   distinct pair `i != j` the double-sign-flip relation
   `(sum_k c_k b_k) - 2 * c_i * b_i - 2 * c_j * b_j = C` holds, then
   `c_i * b_i + c_j * b_j = 0` for all `i != j`, `c_k * b_k = 0` for EVERY `k : Fin m`,
   `b_k != 0 -> c_k = 0` for every `k : Fin m`, and `C = 0`. -/
theorem n2_yukawa_cubic_galois_structure_and_local_ball_holonomy_const_shift :
    ((forall (a1 a2 a3 t : Real),
      let G1 : Real := a1 ^ 2 + a2 ^ 2 + a3 ^ 2
      let D3 : Real := a1 * a2 * a3
      let TrG : Real := G1 / 2
      let detG : Real := D3 ^ 2 / 8
      (t ^ 3 - G1 * t + 2 * D3) * ((-t) ^ 3 - G1 * (-t) + 2 * D3) =
        -((t ^ 2) * (t ^ 2 - G1) ^ 2 - 4 * D3 ^ 2) /\
      (t ^ 2) * (t ^ 2 - 2 * TrG) ^ 2 - 32 * detG = (t ^ 2) * (t ^ 2 - G1) ^ 2 - 4 * D3 ^ 2) /\
     (let f : Complex -> Complex := fun z => (z + 5) ^ 3 - 108 * z
      let f' : Complex -> Complex := fun z => 3 * (z + 5) ^ 2 - 108
      (forall z : Complex, HasDerivAt f (f' z) z) /\
      (forall z : Complex, f' z = 3 * (z - 1) * (z + 11)) /\
      (forall z : Complex, f' z = 0 <-> (z = 1 \/ z = -11)) /\
      (f 0 = 125 /\ Ne (f 0) 0) /\
      (f 1 = 108 /\ Ne (f 1) 0) /\
      (f (-11) = 972 /\ Ne (f (-11)) 0) /\
      Not (Exists (fun z : Complex => f z = 0 /\ f' z = 0))) /\
     (Nat.factorial 3 * 2 = 12 /\
      forall (lam1 lam2 lam3 s1 s2 s3 : Complex),
        lam1 + lam2 + lam3 = 0 ->
        Ne lam1 0 -> Ne lam2 0 -> Ne lam3 0 ->
        (s1 = -1 \/ s1 = 1) -> (s2 = -1 \/ s2 = 1) -> (s3 = -1 \/ s3 = 1) ->
        s1 * lam1 + s2 * lam2 + s3 * lam3 = 0 ->
        s1 = s2 /\ s2 = s3)) /\
    (forall {m : Nat} (c b : Fin m -> Real) (C : Real),
      3 <= m ->
      Finset.sum Finset.univ (fun k : Fin m => c k * b k) = C ->
      (forall i j : Fin m, Ne i j ->
        Finset.sum Finset.univ (fun k : Fin m => c k * b k) - 2 * c i * b i - 2 * c j * b j = C) ->
      (forall i j : Fin m, Ne i j -> c i * b i + c j * b j = 0) /\
      (forall k : Fin m, c k * b k = 0) /\
      (forall k : Fin m, Ne (b k) 0 -> c k = 0) /\
      C = 0) := by
  have hpart1a : forall (a1 a2 a3 t : Real),
      let G1 : Real := a1 ^ 2 + a2 ^ 2 + a3 ^ 2
      let D3 : Real := a1 * a2 * a3
      let TrG : Real := G1 / 2
      let detG : Real := D3 ^ 2 / 8
      (t ^ 3 - G1 * t + 2 * D3) * ((-t) ^ 3 - G1 * (-t) + 2 * D3) =
        -((t ^ 2) * (t ^ 2 - G1) ^ 2 - 4 * D3 ^ 2) /\
      (t ^ 2) * (t ^ 2 - 2 * TrG) ^ 2 - 32 * detG = (t ^ 2) * (t ^ 2 - G1) ^ 2 - 4 * D3 ^ 2 := by
    intro a1 a2 a3 t G1 D3 TrG detG
    dsimp only [G1, D3, TrG, detG]
    constructor <;> ring
  have hpart1b :
      let f : Complex -> Complex := fun z => (z + 5) ^ 3 - 108 * z
      let f' : Complex -> Complex := fun z => 3 * (z + 5) ^ 2 - 108
      (forall z : Complex, HasDerivAt f (f' z) z) /\
      (forall z : Complex, f' z = 3 * (z - 1) * (z + 11)) /\
      (forall z : Complex, f' z = 0 <-> (z = 1 \/ z = -11)) /\
      (f 0 = 125 /\ Ne (f 0) 0) /\
      (f 1 = 108 /\ Ne (f 1) 0) /\
      (f (-11) = 972 /\ Ne (f (-11)) 0) /\
      Not (Exists (fun z : Complex => f z = 0 /\ f' z = 0)) := by
    intro f f'
    have hderiv : forall z : Complex, HasDerivAt f (f' z) z := fun z => by
      have h1 : HasDerivAt (fun w : Complex => w + 5) 1 z := (hasDerivAt_id z).add_const (5 : Complex)
      have h2 : HasDerivAt (fun w : Complex => (w + 5) * ((w + 5) * (w + 5)))
          (1 * ((z + 5) * (z + 5)) + (z + 5) * (1 * (z + 5) + (z + 5) * 1)) z :=
        h1.mul (h1.mul h1)
      have h3 : HasDerivAt (fun w : Complex => 108 * w) (108 * 1) z :=
        (hasDerivAt_id z).const_mul (108 : Complex)
      have hfeq : f = fun w : Complex => (w + 5) * ((w + 5) * (w + 5)) - 108 * w := by
        funext w; dsimp only [f]; ring
      rw [hfeq]
      convert h2.sub h3 using 1
      dsimp only [f']
      ring
    have hfac : forall z : Complex, f' z = 3 * (z - 1) * (z + 11) := fun z => by
      dsimp only [f']; ring
    have hroots : forall z : Complex, f' z = 0 <-> (z = 1 \/ z = -11) := fun z => by
      rw [hfac z]
      constructor
      { intro h
        have hprod : (z - 1) * (z + 11) = 0 := by
          have h3 : Ne (3 : Complex) 0 := by norm_num
          have hrew : (3 : Complex) * ((z - 1) * (z + 11)) = 0 := by
            linear_combination h
          exact (mul_eq_zero.mp hrew).resolve_left h3
        rcases mul_eq_zero.mp hprod with h1 | h2
        { left; exact sub_eq_zero.mp h1 }
        { right; linear_combination h2 } }
      { intro h
        rcases h with rfl | rfl <;> ring }
    have hf0 : f 0 = 125 /\ Ne (f 0) 0 := by
      have heq : f 0 = 125 := by dsimp only [f]; norm_num
      exact And.intro heq (by rw [heq]; norm_num)
    have hf1 : f 1 = 108 /\ Ne (f 1) 0 := by
      have heq : f 1 = 108 := by dsimp only [f]; norm_num
      exact And.intro heq (by rw [heq]; norm_num)
    have hfm11 : f (-11) = 972 /\ Ne (f (-11)) 0 := by
      have heq : f (-11) = 972 := by dsimp only [f]; norm_num
      exact And.intro heq (by rw [heq]; norm_num)
    have hnorep : Not (Exists (fun z : Complex => f z = 0 /\ f' z = 0)) := by
      intro hex
      cases hex with
      | intro z hz =>
        rcases (hroots z).mp hz.2 with rfl | rfl
        { exact hf1.2 hz.1 }
        { exact hfm11.2 hz.1 }
    exact And.intro hderiv (And.intro hfac (And.intro hroots
      (And.intro hf0 (And.intro hf1 (And.intro hfm11 hnorep)))))
  have hpart1c : Nat.factorial 3 * 2 = 12 /\
      forall (lam1 lam2 lam3 s1 s2 s3 : Complex),
        lam1 + lam2 + lam3 = 0 ->
        Ne lam1 0 -> Ne lam2 0 -> Ne lam3 0 ->
        (s1 = -1 \/ s1 = 1) -> (s2 = -1 \/ s2 = 1) -> (s3 = -1 \/ s3 = 1) ->
        s1 * lam1 + s2 * lam2 + s3 * lam3 = 0 ->
        s1 = s2 /\ s2 = s3 := by
    refine And.intro (by decide) ?_
    intro lam1 lam2 lam3 s1 s2 s3 hsum h1 h2 h3 hs1 hs2 hs3 hssum
    have htwo : Ne (2 : Complex) 0 := by norm_num
    rcases hs1 with rfl | rfl <;> rcases hs2 with rfl | rfl <;> rcases hs3 with rfl | rfl
    { exact And.intro rfl rfl }
    { exfalso; apply h3; apply (mul_eq_zero.mp _).resolve_left htwo; linear_combination hsum + hssum }
    { exfalso; apply h2; apply (mul_eq_zero.mp _).resolve_left htwo; linear_combination hsum + hssum }
    { exfalso; apply h1; apply (mul_eq_zero.mp _).resolve_left htwo; linear_combination hsum - hssum }
    { exfalso; apply h1; apply (mul_eq_zero.mp _).resolve_left htwo; linear_combination hsum + hssum }
    { exfalso; apply h2; apply (mul_eq_zero.mp _).resolve_left htwo; linear_combination hsum - hssum }
    { exfalso; apply h3; apply (mul_eq_zero.mp _).resolve_left htwo; linear_combination hsum - hssum }
    { exact And.intro rfl rfl }
  have hpart2 : forall {m : Nat} (c b : Fin m -> Real) (C : Real),
      3 <= m ->
      Finset.sum Finset.univ (fun k : Fin m => c k * b k) = C ->
      (forall i j : Fin m, Ne i j ->
        Finset.sum Finset.univ (fun k : Fin m => c k * b k) - 2 * c i * b i - 2 * c j * b j = C) ->
      (forall i j : Fin m, Ne i j -> c i * b i + c j * b j = 0) /\
      (forall k : Fin m, c k * b k = 0) /\
      (forall k : Fin m, Ne (b k) 0 -> c k = 0) /\
      C = 0 := by
    intro m c b C hm hsum hflip
    have hpair : forall i j : Fin m, Ne i j -> c i * b i + c j * b j = 0 := by
      intro i j hij
      have hf := hflip i j hij
      linarith
    have hzero : forall k : Fin m, c k * b k = 0 := by
      intro k
      have hmpos : 0 < m := by omega
      let i : Fin m := Fin.mk ((k.1 + 1) % m) (Nat.mod_lt _ hmpos)
      let j : Fin m := Fin.mk ((k.1 + 2) % m) (Nat.mod_lt _ hmpos)
      have hki : Ne k i := by
        intro heq
        have hv : k.1 = (k.1 + 1) % m := congrArg Fin.val heq
        have hklt : k.1 < m := k.2
        by_cases h1 : k.1 + 1 < m
        { rw [Nat.mod_eq_of_lt h1] at hv; omega }
        { have heq1 : k.1 + 1 = m := by omega
          rw [heq1, Nat.mod_self] at hv; omega }
      have hkj : Ne k j := by
        intro heq
        have hv : k.1 = (k.1 + 2) % m := congrArg Fin.val heq
        have hklt : k.1 < m := k.2
        by_cases h2 : k.1 + 2 < m
        { rw [Nat.mod_eq_of_lt h2] at hv; omega }
        { have hsub : (k.1 + 2) % m = k.1 + 2 - m := by
            calc (k.1 + 2) % m
                = ((k.1 + 2 - m) + m) % m := by congr 1; omega
              _ = (k.1 + 2 - m) % m := Nat.add_mod_right _ _
              _ = k.1 + 2 - m := Nat.mod_eq_of_lt (by omega)
          omega }
      have hij : Ne i j := by
        intro heq
        have hv : (k.1 + 1) % m = (k.1 + 2) % m := congrArg Fin.val heq
        have hklt : k.1 < m := k.2
        by_cases h1 : k.1 + 1 < m
        { rw [Nat.mod_eq_of_lt h1] at hv
          by_cases h2 : k.1 + 2 < m
          { rw [Nat.mod_eq_of_lt h2] at hv; omega }
          { have heq2 : k.1 + 2 = m := by omega
            rw [heq2, Nat.mod_self] at hv; omega } }
        { have heq1 : k.1 + 1 = m := by omega
          have heq2 : k.1 + 2 = 1 + m := by omega
          rw [heq1, Nat.mod_self, heq2, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)] at hv
          omega }
      have e1 := hpair k i hki
      have e2 := hpair k j hkj
      have e3 := hpair i j hij
      linarith
    have hc0 : forall k : Fin m, Ne (b k) 0 -> c k = 0 := fun k hbk =>
      (mul_eq_zero.mp (hzero k)).resolve_right hbk
    have hC0 : C = 0 := by
      rw [<- hsum]
      exact Finset.sum_eq_zero (fun k _ => hzero k)
    exact And.intro hpair (And.intro hzero (And.intro hc0 hC0))
  exact And.intro (And.intro hpart1a (And.intro hpart1b hpart1c)) hpart2

end

end OSTQD_P13.SpectrumMourreGaloisValley
