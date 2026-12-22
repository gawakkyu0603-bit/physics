module

public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.Real.Pi.Bounds
public import Mathlib.Analysis.Calculus.Deriv.Basic
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.ContDiff.Basic
public import Mathlib.Analysis.Calculus.ContDiff.Operations
public import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
public import Mathlib.Analysis.Normed.Module.FiniteDimension
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Topology.MetricSpace.Contracting
public import Mathlib.Topology.Algebra.InfiniteSum.Basic
public import Mathlib.Topology.Algebra.InfiniteSum.Real
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Basic.Complex.Basic
public import Mathlib.Tactic

/-!
# Section 6: Dynamic Evaporation, Non-Autonomous MLSI, Rotating KMS, Fuzzy `S^3_n` & `Spin(4)` Berezin Foliation

Formalizes the dynamical evaporation, stability, rotating-KMS, fuzzy-sphere, and Berezin-foliation
lemmas in five cleanly separated parts:

1. **All-`N` Yang-Mills Hyperbolic Squeezing, Dynamic `H(t)` MLSI & Dissolution Thresholds**:
   Universal negative squeezing curvature `V''(0) = -4 V(0)` for any two-matrix non-commuting
   pair `(X_1, X_2)` (isolated pair potential `V_12`), positive transverse curvature on separated
   clusters, anisotropic ellipsoid dual squeezing, strict Kubo-Mori logarithmic-mean inequality
   `H < Lambda < A`, non-autonomous square-root Gronwall tracking, constant-rate Talagrand
   ceiling, single-term Type II dissolution threshold `r_diss`, and two-term pair-dissolution
   `N^(1/5)` asymptotic scaling (`r / (2 N)^(1/5) -> 1`).
2. **Herbst Heavy-Tail Integrability Obstruction & Tier III Radial `t^(-9/2)` Rockner-Wang Decay**:
   Proves exponential/sub-Gaussian blowup of `exp(del r) mu_16F(r)` and `exp(eps r^2) mu_16F(r)`
   for `mu_16F(r) = r^8 / (1 + r^2)^9`, proves unbounded partial Herbst integrals, and derives the
   Rockner-Wang nonlinear ODE decay `(u_0^(-1/nu) + (c/nu) t)^(-nu)` specializing to `t^(-9/2)` at `nu = 9/2`.
3. **Rotating KMS Greybody Identities, Endpoint-Zero Counterexample, Kabat-Taylor & Kubo Limit**:
   Universal `[H, J] = 0` rotating-KMS bosonic superradiance and Kay-Wald pole cancellation
   (conditional on `S(om) > 0` and continuity; bare `Omega_reg = 0` rotating BFSS is unbounded
   without IR confinement), explicit `S(om) = (om - a)^2 exp(-om^2)` counterexample proving
   `S(a) > 0` is necessary for positive threshold flux, fermionic Pauli positivity, broken-KMS
   pole blowup contrast, 3D `S^2` and 9D `S^8` super-exponential multipole summability with sharp
   `l = 5` failure threshold, and Kubo zero-frequency transport limit.
4. **Rotating Fuzzy `S^3_n` Krein Corner Supremum, Extremal 16F Zero Modes & Fuzzy `S^2_N` Connes Step**:
   Exact `SO(5)` Casimir `n(n+4)` to 4-coordinate trace average `(4/5) n(n+4)` derivation,
   Hilbert dimension `C(n+3, 3)`, `8(2n+2)` chain zero-mode count in the extremal sector
   `|m_{1,t}| = n + 1/2`, longitudinal zero-rotation tachyon `-4n`, all-`n` `quad_over_lin`
   corner supremum, and pure fuzzy `S^2_N` Connes spectral distance step positivity.
5. **`Spin(4)` Fuzzy `S^3` Berezin Symbol, Rank-2 Kernel Counterexample & Global `C^inf` Diffeomorphism**:
   Canonical `C^inf` smoothness of Berezin symbols, exact `Spin(4)` coordinate symbols and
   exponential overlap decay, single-irrep antipodal blindness No-Go, rank-2 identically-vanishing
   Berezin symbol with nonzero square (`<w, A^2 w> = 1`), set-bijection metric-pullback isometry
   and radial collar untwisting (`Equiv`), general topological nested-interior exhaustion gluing,
   and Banach-contraction + IFT global `C^inf` diffeomorphism (`ContDiff Real Top.top Phi` and
   `ContDiff Real Top.top Phi.symm`) on `EuclideanSpace Real (Fin 4)`.
-/

namespace OSTQD_P13.DynamicEvapRotKMSFuzzyS3

open Filter Topology MeasureTheory

public section

/-! ## Private Pure-ASCII Analytic Helpers -/

private lemma div_le_of_le_mul_pos {a b c : Real} (hc : 0 < c) (h : a <= b * c) : a / c <= b := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  have hc' : b * c * Inv.inv c = b := by field_simp [hc.ne']
  rw [hc', <- div_eq_mul_inv] at h1; exact h1

private lemma div_lt_div_of_cross_lt {a b c d : Real} (hb : 0 < b) (hd : 0 < d) (h : a * d < c * b) :
    a / b < c / d := by
  have h1 := mul_lt_mul_of_pos_right h (inv_pos.mpr (mul_pos hb hd))
  have hl : a * d * Inv.inv (b * d) = a / b := by field_simp [hb.ne', hd.ne']
  have hr : c * b * Inv.inv (b * d) = c / d := by field_simp [hb.ne', hd.ne']
  linarith

private lemma div_le_div_of_cross_le {a b c d : Real} (hb : 0 < b) (hd : 0 < d) (h : a * d <= c * b) :
    a / b <= c / d := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr (mul_pos hb hd)).le
  have hl : a * d * Inv.inv (b * d) = a / b := by field_simp [hb.ne', hd.ne']
  have hr : c * b * Inv.inv (b * d) = c / d := by field_simp [hb.ne', hd.ne']
  linarith

private lemma pow_le_pow_nonneg {a b : Real} (ha : 0 <= a) (hab : a <= b) :
    forall n : Nat, a ^ n <= b ^ n
  | 0 => by simp
  | n + 1 => by
    rw [pow_succ, pow_succ]
    exact mul_le_mul (pow_le_pow_nonneg ha hab n) hab ha (pow_nonneg (le_trans ha hab) n)

private lemma exp_sub_neg_gt_two_mul {v : Real} (hv : 0 < v) : 2 * v < Real.exp v - Real.exp (-v) := by
  let g : Real -> Real := fun t => Real.exp t - Real.exp (-t) - 2 * t
  have hderiv : forall t : Real, HasDerivAt g (Real.exp t + Real.exp (-t) - 2) t := fun t => by
    have h2 : HasDerivAt (fun s : Real => Real.exp (-s)) (-Real.exp (-t)) t := by simpa using (hasDerivAt_neg t).exp
    have h3 : HasDerivAt (fun s : Real => 2 * s) 2 t := by simpa using (hasDerivAt_id t).const_mul (2 : Real)
    convert ((Real.hasDerivAt_exp t).sub h2).sub h3 using 1; ring
  have hstrict : StrictMonoOn g (Set.Ici 0) :=
    strictMonoOn_of_deriv_pos (convex_Ici 0) (fun t _ => (hderiv t).continuousAt.continuousWithinAt) (fun t ht => by
      have ht_pos : 0 < t := by rwa [interior_Ici] at ht
      rw [(hderiv t).deriv, Real.exp_neg t]
      have hpos := Real.exp_pos t
      have hsq : 0 < (Real.exp t - 1) ^ 2 := sq_pos_of_pos (by linarith [Real.one_lt_exp_iff.mpr ht_pos])
      rw [show Real.exp t + Inv.inv (Real.exp t) - 2 = (Real.exp t - 1) ^ 2 / Real.exp t by field_simp [hpos.ne']; ring]
      exact div_pos hsq hpos)
  have hlt := hstrict (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hv.le) hv
  simp only [g, Real.exp_zero, neg_zero, mul_zero, sub_self] at hlt; linarith

private lemma tanh_mul_denom_lt {u : Real} (hu : 0 < u) : Real.exp (2 * u) - 1 < u * (Real.exp (2 * u) + 1) := by
  let f : Real -> Real := fun t => (t - 1) * Real.exp (2 * t) + (t + 1)
  let f' : Real -> Real := fun t => (2 * t - 1) * Real.exp (2 * t) + 1
  have hderiv_f' : forall t : Real, HasDerivAt f' (4 * t * Real.exp (2 * t)) t := fun t => by
    have hlin : HasDerivAt (fun s : Real => 2 * s - 1) 2 t := by simpa using ((hasDerivAt_id t).const_mul (2 : Real)).sub_const 1
    have hexp : HasDerivAt (fun s : Real => Real.exp (2 * s)) (Real.exp (2 * t) * 2) t :=
      (by simpa using (hasDerivAt_id t).const_mul (2 : Real) : HasDerivAt (fun s : Real => 2 * s) 2 t).exp
    convert (hlin.mul hexp).add_const (1 : Real) using 1; ring
  have hderiv_f : forall t : Real, HasDerivAt f (f' t) t := fun t => by
    have hexp : HasDerivAt (fun s : Real => Real.exp (2 * s)) (Real.exp (2 * t) * 2) t :=
      (by simpa using (hasDerivAt_id t).const_mul (2 : Real) : HasDerivAt (fun s : Real => 2 * s) 2 t).exp
    convert (((hasDerivAt_id' t).sub_const 1).mul hexp).add ((hasDerivAt_id' t).add_const 1) using 1
    dsimp only [f']; ring
  have hf'_strict : StrictMonoOn f' (Set.Ici 0) :=
    strictMonoOn_of_deriv_pos (convex_Ici 0) (fun t _ => (hderiv_f' t).continuousAt.continuousWithinAt) (fun t ht => by
      have ht_pos : 0 < t := by rwa [interior_Ici] at ht
      rw [(hderiv_f' t).deriv]; positivity)
  have hf_strict : StrictMonoOn f (Set.Ici 0) :=
    strictMonoOn_of_deriv_pos (convex_Ici 0) (fun t _ => (hderiv_f t).continuousAt.continuousWithinAt) (fun t ht => by
      have ht_pos : 0 < t := by rwa [interior_Ici] at ht
      rw [(hderiv_f t).deriv]
      have h0 := hf'_strict (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht_pos.le) ht_pos
      simp only [f', mul_zero, zero_sub, Real.exp_zero, mul_one, neg_add_cancel] at h0; linarith)
  have hlt := hf_strict (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hu.le) hu
  simp only [f, zero_sub, mul_zero, Real.exp_zero, mul_one, zero_add, neg_add_cancel] at hlt; linarith

private lemma exp_linear_dominates_pow10 (del : Real) (hdel : 0 < del) :
    Tendsto (fun r : Real => Real.exp (del * r) / r ^ 10) atTop atTop := by
  have hcomp : Tendsto (fun r : Real => Real.exp (del * r) / (del * r) ^ 10) atTop atTop :=
    (Real.tendsto_exp_div_pow_atTop 10).comp (Tendsto.const_mul_atTop hdel tendsto_id)
  have hscale := Tendsto.const_mul_atTop (pow_pos hdel 10) hcomp
  refine hscale.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : Real)] with r hr
  rw [mul_pow]; field_simp [(pow_pos hdel 10).ne', (pow_pos hr 10).ne']

private lemma frobSqC_real_smul {n : Nat} (c : Real) (M : Matrix (Fin n) (Fin n) Complex) :
    Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => Complex.normSq ((HSMul.hSMul (c : Complex) M) i j))) =
      c ^ 2 * Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (M i j))) := by
  rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun i _ => ?_)
  rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun j _ => ?_)
  simp only [Matrix.smul_apply, smul_eq_mul, map_mul, Complex.normSq_ofReal]; ring

/-! ## Public Operator, Thermodynamic & `Spin(4)` Definitions -/

/-- Real matrix commutator `[A, B] = A * B - B * A`. -/
def matComm {n : Nat} (A B : Matrix (Fin n) (Fin n) Real) : Matrix (Fin n) (Fin n) Real :=
  A * B - B * A

/-- Real matrix Frobenius norm squared `||M||_F^2 = sum_{i,j} M_{ij}^2`. -/
def frobSq {n : Nat} (M : Matrix (Fin n) (Fin n) Real) : Real :=
  Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => (M i j) ^ 2))

/-- Complex matrix commutator `[A, B] = A * B - B * A`. -/
def matCommC {n : Nat} (A B : Matrix (Fin n) (Fin n) Complex) : Matrix (Fin n) (Fin n) Complex :=
  A * B - B * A

/-- Complex matrix Frobenius norm squared `||M||_F^2 = sum_{i,j} |M_{ij}|^2`. -/
def ymFrobSqC {n : Nat} (M : Matrix (Fin n) (Fin n) Complex) : Real :=
  Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (M i j)))

/-- Harmonic mean `H(x, y) = 2 x y / (x + y)`. -/
noncomputable def harmMean (x y : Real) : Real := 2 * x * y / (x + y)

/-- Kubo-Mori logarithmic mean `Lambda(x, y) = (y - x) / (log y - log x)`. -/
noncomputable def logMean (x y : Real) : Real := (y - x) / (Real.log y - Real.log x)

/-- Arithmetic mean `A(x, y) = (x + y) / 2`. -/
noncomputable def arithMean (x y : Real) : Real := (x + y) / 2

/-- Bare 16F BFSS threshold radial density `mu_16F(r) = r^8 / (1 + r^2)^9`. -/
noncomputable def mu16FDensity (r : Real) : Real := r ^ 8 / (1 + r ^ 2) ^ 9

/-- Bare 1D rotating KMS bosonic greybody factor `gSq * (1 - exp(-beta * (om - m * Om))) * S`. -/
noncomputable def bfssBosonGreybody (gSq beta m Om S om : Real) : Real :=
  gSq * (1 - Real.exp (-beta * (om - m * Om))) * S

/-- Bare 1D rotating KMS fermionic greybody factor `gSq * (1 + exp(-beta * (om - mf * Om))) * SF`. -/
noncomputable def bfssFermionGreybody (gSq beta mf Om SF om : Real) : Real :=
  gSq * (1 + Real.exp (-beta * (om - mf * Om))) * SF

/-- Odd double factorial `(2 k + 1)!!` (`oddDoubleFact 0 = 1`, `oddDoubleFact (k + 1) = (2 k + 3) * oddDoubleFact k`). -/
def oddDoubleFact : Nat -> Nat
  | 0 => 1
  | k + 1 => (2 * k + 3) * oddDoubleFact k

/-- Real Berezin symbol `sigma(A)(x) = Re <psi(x), A psi(x)>` of `A : Matrix (Fin d) (Fin d) Complex`. -/
def berezinSymbol {d : Nat} (A : Matrix (Fin d) (Fin d) Complex)
    (psi : (Fin 4 -> Real) -> (Fin d -> Complex)) (x : Fin 4 -> Real) : Real :=
  (Finset.sum Finset.univ (fun i : Fin d => Finset.sum Finset.univ (fun j : Fin d => star (psi x i) * A i j * psi x j))).re

/-- Fundamental `Spin(4) = SU(2)_L x SU(2)_R` `S^3` coherent spinor in `C^4`. -/
noncomputable def spin4Spinor (x : Fin 4 -> Real) (i : Fin 4) : Complex :=
  match i.val with
  | 0 => ((1 / Real.sqrt 2 : Real) : Complex) * ((x 0 : Complex) + Complex.I * (x 3 : Complex))
  | 1 => ((1 / Real.sqrt 2 : Real) : Complex) * (-(x 2 : Complex) + Complex.I * (x 1 : Complex))
  | 2 => ((1 / Real.sqrt 2 : Real) : Complex)
  | _ => 0

/-- 4D chiral Euclidean Dirac matrices `Gamma_mu` (`mu : Fin 4`) generating the fuzzy `S^3` algebra. -/
def diracGamma (mu : Fin 4) : Matrix (Fin 4) (Fin 4) Complex :=
  fun i j =>
    match mu.val, i.val, j.val with
    | 0, 0, 2 => 1 | 0, 1, 3 => 1 | 0, 2, 0 => 1 | 0, 3, 1 => 1
    | 1, 0, 3 => Complex.I | 1, 1, 2 => Complex.I | 1, 2, 1 => -Complex.I | 1, 3, 0 => -Complex.I
    | 2, 0, 3 => 1 | 2, 1, 2 => -1 | 2, 2, 1 => -1 | 2, 3, 0 => 1
    | 3, 0, 2 => Complex.I | 3, 1, 3 => -Complex.I | 3, 2, 0 => -Complex.I | 3, 3, 1 => Complex.I
    | _, _, _ => 0

/-- Fifth chiral matrix `Gamma_5 = diag(1, 1, -1, -1)` normal to the fuzzy `S^3 subset S^4` equator. -/
def diracGamma5 : Matrix (Fin 4) (Fin 4) Complex :=
  fun i j =>
    match i.val, j.val with
    | 0, 0 => 1 | 1, 1 => 1 | 2, 2 => -1 | 3, 3 => -1 | _, _ => 0

private lemma spin4Spinor_0 (x : Fin 4 -> Real) :
    spin4Spinor x 0 = ((1 / Real.sqrt 2 : Real) : Complex) * ((x 0 : Complex) + Complex.I * (x 3 : Complex)) := rfl
private lemma spin4Spinor_1 (x : Fin 4 -> Real) :
    spin4Spinor x 1 = ((1 / Real.sqrt 2 : Real) : Complex) * (-(x 2 : Complex) + Complex.I * (x 1 : Complex)) := rfl
private lemma spin4Spinor_2 (x : Fin 4 -> Real) : spin4Spinor x 2 = ((1 / Real.sqrt 2 : Real) : Complex) := rfl
private lemma spin4Spinor_3 (x : Fin 4 -> Real) : spin4Spinor x 3 = 0 := rfl

private lemma berezin_spin4_expand (A : Matrix (Fin 4) (Fin 4) Complex) (x : Fin 4 -> Real) :
    berezinSymbol A spin4Spinor x =
      (star (spin4Spinor x 0) * A 0 0 * spin4Spinor x 0 + star (spin4Spinor x 0) * A 0 1 * spin4Spinor x 1 +
       star (spin4Spinor x 0) * A 0 2 * spin4Spinor x 2 + star (spin4Spinor x 1) * A 1 0 * spin4Spinor x 0 +
       star (spin4Spinor x 1) * A 1 1 * spin4Spinor x 1 + star (spin4Spinor x 1) * A 1 2 * spin4Spinor x 2 +
       star (spin4Spinor x 2) * A 2 0 * spin4Spinor x 0 + star (spin4Spinor x 2) * A 2 1 * spin4Spinor x 1 +
       star (spin4Spinor x 2) * A 2 2 * spin4Spinor x 2).re := by
  unfold berezinSymbol
  simp only [Fin.sum_univ_four, spin4Spinor_3, star_zero, zero_mul, mul_zero, add_zero]
  congr 1; ring

/-! ## Part I: All-`N` YM Hyperbolic Squeezing, Dynamic `H(t)` MLSI-Gronwall & Type II Dissolution -/

/-- **Universal `N >= 2` Two-Matrix Hyperbolic Squeezing Negative Curvature (`V''(0) = -4 V(0) < 0`)**:
For any two-matrix non-commuting pair `[X1, X2] != 0` (isolated pair potential `V_12`), along
`X1(eps) = (1 + eps) X1`, `X2(eps) = (1 - eps) X2`, `V(eps) = (1 - eps^2)^2 V(0)`, forcing
strictly negative Hessian curvature `-4 V(0) < 0`. -/
theorem universal_ym_hyperbolic_squeezing_negative_curvature {n : Nat}
    (X1 X2 : Matrix (Fin n) (Fin n) Real) (hnc : Ne (matComm X1 X2) 0) :
    (forall eps : Real,
      (1 / 2 : Real) * frobSq (matComm (HSMul.hSMul (1 + eps) X1) (HSMul.hSMul (1 - eps) X2)) =
      (1 - eps ^ 2) ^ 2 * ((1 / 2 : Real) * frobSq (matComm X1 X2))) /\
    0 < (1 / 2 : Real) * frobSq (matComm X1 X2) /\
    HasDerivAt (fun eps : Real => -4 * eps * (1 - eps ^ 2) * ((1 / 2 : Real) * frobSq (matComm X1 X2)))
      (-4 * ((1 / 2 : Real) * frobSq (matComm X1 X2))) 0 := by
  have hcomm : forall eps : Real, matComm (HSMul.hSMul (1 + eps) X1) (HSMul.hSMul (1 - eps) X2) =
      HSMul.hSMul (1 - eps ^ 2) (matComm X1 X2) := fun eps => by
    unfold matComm
    rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
      show (1 + eps) * (1 - eps) = 1 - eps ^ 2 by ring, show (1 - eps) * (1 + eps) = 1 - eps ^ 2 by ring, <- smul_sub]
  have hV_eq : forall eps : Real,
      (1 / 2 : Real) * frobSq (matComm (HSMul.hSMul (1 + eps) X1) (HSMul.hSMul (1 - eps) X2)) =
      (1 - eps ^ 2) ^ 2 * ((1 / 2 : Real) * frobSq (matComm X1 X2)) := fun eps => by
    rw [hcomm eps]; unfold frobSq
    have hfsq : Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => ((1 - eps ^ 2) * matComm X1 X2 i j) ^ 2)) =
        (1 - eps ^ 2) ^ 2 * Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => (matComm X1 X2 i j) ^ 2)) := by
      rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun i _ => ?_)
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun j _ => by ring)
    simp only [Matrix.smul_apply, smul_eq_mul]; rw [hfsq]; ring
  have hV_pos : 0 < (1 / 2 : Real) * frobSq (matComm X1 X2) := by
    have hex : Exists fun i : Fin n => Exists fun j : Fin n => Ne (matComm X1 X2 i j) 0 := by
      by_contra hall; push Not at hall; exact hnc (Matrix.ext (fun i j => hall i j))
    cases hex with | intro i0 hi0 =>
    cases hi0 with | intro j0 hne =>
    have h1 : (matComm X1 X2 i0 j0) ^ 2 <= Finset.sum Finset.univ (fun j : Fin n => (matComm X1 X2 i0 j) ^ 2) :=
      Finset.single_le_sum (fun _ _ => sq_nonneg _) (Finset.mem_univ j0)
    have h2 : Finset.sum Finset.univ (fun j : Fin n => (matComm X1 X2 i0 j) ^ 2) <= frobSq (matComm X1 X2) :=
      Finset.single_le_sum (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)) (Finset.mem_univ i0)
    linarith [sq_pos_of_ne_zero hne]
  refine And.intro hV_eq (And.intro hV_pos ?_)
  set V0 := (1 / 2 : Real) * frobSq (matComm X1 X2)
  have h1 : HasDerivAt (fun eps : Real => -4 * eps) (-4 * 1) 0 := (hasDerivAt_id 0).const_mul (-4)
  have h2 : HasDerivAt (fun eps : Real => 1 - eps ^ 2) (0 - (2 * (0 : Real) ^ 1)) 0 :=
    (hasDerivAt_const 0 (1 : Real)).sub (hasDerivAt_pow 2 0)
  convert (h1.mul (by simpa using h2)).mul_const V0 using 1; ring

/-- **Separated Diagonal Cluster Positive Transverse Yang-Mills Curvature**:
For separated diagonal clusters `D_I = diag(x_I)` with minimum pairwise separation `r_min^2`,
any off-diagonal fluctuation `del` satisfies `sum_I ||[D_I, del]||_F^2 >= r_min^2 ||del||_F^2`. -/
theorem separated_cluster_transverse_positive_curvature {n d : Nat}
    (x : Fin d -> Fin n -> Real) (del : Matrix (Fin n) (Fin n) Real) (rMinSq : Real)
    (hoff : forall a : Fin n, del a a = 0)
    (hsep : forall a b : Fin n, Ne a b -> rMinSq <= Finset.sum Finset.univ (fun I : Fin d => (x I a - x I b) ^ 2)) :
    rMinSq * frobSq del <= Finset.sum Finset.univ (fun I : Fin d => frobSq (matComm (Matrix.diagonal (x I)) del)) := by
  have hent : forall (I : Fin d) (a b : Fin n), matComm (Matrix.diagonal (x I)) del a b = (x I a - x I b) * del a b := fun I a b => by
    simp [matComm, Matrix.diagonal_mul, Matrix.mul_diagonal]; ring
  have hswap : Finset.sum Finset.univ (fun I : Fin d => frobSq (matComm (Matrix.diagonal (x I)) del)) =
      Finset.sum Finset.univ (fun a : Fin n => Finset.sum Finset.univ (fun b : Fin n =>
        (Finset.sum Finset.univ (fun I : Fin d => (x I a - x I b) ^ 2)) * (del a b) ^ 2)) := by
    unfold frobSq; simp_rw [hent, mul_pow]; rw [Finset.sum_comm]
    refine Finset.sum_congr rfl (fun a _ => ?_); rw [Finset.sum_comm]
    exact Finset.sum_congr rfl (fun b _ => by rw [Finset.sum_mul])
  rw [hswap]; unfold frobSq; rw [Finset.mul_sum]
  refine Finset.sum_le_sum (fun a _ => ?_); rw [Finset.mul_sum]
  refine Finset.sum_le_sum (fun b _ => ?_)
  by_cases hab : a = b
  { subst hab; simp [hoff a] }
  { exact mul_le_mul_of_nonneg_right (hsep a b hab) (sq_nonneg _) }

/-- **All-`N` Anisotropic Fuzzy-Ellipsoid Dual Squeezing Theorem**:
For any three complex matrices with equal nonzero commutator norm squared `C > 0`, transverse
`(X2, X3)` squeezing has curvature `2 g^2 C a^2 (r^2 - a^2)` while dual `(X1, X2)` squeezing has
opposite-sign curvature `g^2 C a^2 (a^2 - r^2)`, vanishing simultaneously iff isotropic `r = a`. -/
theorem anisotropic_ellipsoid_dual_squeezing_theorem {n : Nat}
    (gen1 gen2 gen3 : Matrix (Fin n) (Fin n) Complex) (C g r a : Real)
    (h12 : ymFrobSqC (matCommC gen1 gen2) = C) (h13 : ymFrobSqC (matCommC gen1 gen3) = C) (h23 : ymFrobSqC (matCommC gen2 gen3) = C)
    (hC : 0 < C) (hg : 0 < g) (hr : 0 <= r) (ha : 0 < a) :
    let V23 : Real -> Real := fun eps => (g ^ 2 / 2) * (
      ymFrobSqC (matCommC (HSMul.hSMul (r : Complex) gen1) (HSMul.hSMul (((1 + eps) * a : Real) : Complex) gen2)) +
      ymFrobSqC (matCommC (HSMul.hSMul (r : Complex) gen1) (HSMul.hSMul (((1 - eps) * a : Real) : Complex) gen3)) +
      ymFrobSqC (matCommC (HSMul.hSMul (((1 + eps) * a : Real) : Complex) gen2) (HSMul.hSMul (((1 - eps) * a : Real) : Complex) gen3)))
    let V12 : Real -> Real := fun eps => (g ^ 2 / 2) * (
      ymFrobSqC (matCommC (HSMul.hSMul (((1 + eps) * r : Real) : Complex) gen1) (HSMul.hSMul (((1 - eps) * a : Real) : Complex) gen2)) +
      ymFrobSqC (matCommC (HSMul.hSMul (((1 + eps) * r : Real) : Complex) gen1) (HSMul.hSMul (a : Complex) gen3)) +
      ymFrobSqC (matCommC (HSMul.hSMul (((1 - eps) * a : Real) : Complex) gen2) (HSMul.hSMul (a : Complex) gen3)))
    let V23' : Real -> Real := fun eps => (g ^ 2 * C / 2) * (4 * a ^ 2 * (r ^ 2 - a ^ 2) * eps + 4 * a ^ 4 * eps ^ 3)
    let V12' : Real -> Real := fun eps => (g ^ 2 * C / 2) * (2 * a ^ 2 * (r ^ 2 - a ^ 2) + 2 * a ^ 2 * (a ^ 2 - r ^ 2) * eps + 4 * r ^ 2 * a ^ 2 * eps ^ 3)
    (forall eps : Real, HasDerivAt V23 (V23' eps) eps) /\
    HasDerivAt V23' (2 * g ^ 2 * C * a ^ 2 * (r ^ 2 - a ^ 2)) 0 /\
    (forall eps : Real, HasDerivAt V12 (V12' eps) eps) /\
    HasDerivAt V12' (g ^ 2 * C * a ^ 2 * (a ^ 2 - r ^ 2)) 0 /\
    (0 < 2 * g ^ 2 * C * a ^ 2 * (r ^ 2 - a ^ 2) <-> a < r) /\
    ((2 * g ^ 2 * C * a ^ 2 * (r ^ 2 - a ^ 2)) * (g ^ 2 * C * a ^ 2 * (a ^ 2 - r ^ 2)) = 0 <-> r = a) := by
  intro V23 V12 V23' V12'
  have hmc : forall (c1 c2 : Real) (X Y : Matrix (Fin n) (Fin n) Complex),
      matCommC (HSMul.hSMul (c1 : Complex) X) (HSMul.hSMul (c2 : Complex) Y) = HSMul.hSMul ((c1 * c2 : Real) : Complex) (matCommC X Y) := fun c1 c2 X Y => by
    unfold matCommC; rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
      show (c1 : Complex) * (c2 : Complex) = ((c1 * c2 : Real) : Complex) by push_cast; ring,
      show (c2 : Complex) * (c1 : Complex) = ((c1 * c2 : Real) : Complex) by push_cast; ring, <- smul_sub]
  have hV23_eq : forall eps : Real, V23 eps = (g ^ 2 * C / 2) * ((2 * r ^ 2 * a ^ 2 + a ^ 4) + 2 * a ^ 2 * (r ^ 2 - a ^ 2) * eps ^ 2 + a ^ 4 * eps ^ 4) := fun eps => by
    dsimp only [V23]; rw [hmc, hmc, hmc]; unfold ymFrobSqC at h12 h13 h23; unfold ymFrobSqC
    rw [frobSqC_real_smul, frobSqC_real_smul, frobSqC_real_smul, h12, h13, h23]; ring
  have hV12_eq : forall eps : Real, V12 eps = (g ^ 2 * C / 2) * ((2 * r ^ 2 * a ^ 2 + a ^ 4) + 2 * a ^ 2 * (r ^ 2 - a ^ 2) * eps + a ^ 2 * (a ^ 2 - r ^ 2) * eps ^ 2 + r ^ 2 * a ^ 2 * eps ^ 4) := fun eps => by
    dsimp only [V12]; rw [hmc, hmc, hmc]; unfold ymFrobSqC at h12 h13 h23; unfold ymFrobSqC
    rw [frobSqC_real_smul, frobSqC_real_smul, frobSqC_real_smul, h12, h13, h23]; ring
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))))
  { intro eps; rw [funext hV23_eq]
    have h0 := hasDerivAt_const eps (2 * r ^ 2 * a ^ 2 + a ^ 4)
    have h2 : HasDerivAt (fun x : Real => 2 * a ^ 2 * (r ^ 2 - a ^ 2) * x ^ 2) (2 * a ^ 2 * (r ^ 2 - a ^ 2) * (2 * eps ^ 1)) eps := by
      simpa using (hasDerivAt_pow 2 eps).const_mul (2 * a ^ 2 * (r ^ 2 - a ^ 2))
    have h4 : HasDerivAt (fun x : Real => a ^ 4 * x ^ 4) (a ^ 4 * (4 * eps ^ 3)) eps := by simpa using (hasDerivAt_pow 4 eps).const_mul (a ^ 4)
    convert ((h0.add h2).add h4).const_mul (g ^ 2 * C / 2) using 1; dsimp only [V23']; ring }
  { have h1 : HasDerivAt (fun eps : Real => 4 * a ^ 2 * (r ^ 2 - a ^ 2) * eps) (4 * a ^ 2 * (r ^ 2 - a ^ 2)) 0 := by
      simpa using (hasDerivAt_id (0 : Real)).const_mul (4 * a ^ 2 * (r ^ 2 - a ^ 2))
    have h2 : HasDerivAt (fun eps : Real => 4 * a ^ 4 * eps ^ 3) (4 * a ^ 4 * (3 * (0 : Real) ^ 2)) 0 := by
      simpa using (hasDerivAt_pow 3 (0 : Real)).const_mul (4 * a ^ 4)
    convert (h1.add h2).const_mul (g ^ 2 * C / 2) using 1; ring }
  { intro eps; rw [funext hV12_eq]
    have h0 := hasDerivAt_const eps (2 * r ^ 2 * a ^ 2 + a ^ 4)
    have h1 : HasDerivAt (fun x : Real => 2 * a ^ 2 * (r ^ 2 - a ^ 2) * x) (2 * a ^ 2 * (r ^ 2 - a ^ 2)) eps := by
      simpa using (hasDerivAt_id eps).const_mul (2 * a ^ 2 * (r ^ 2 - a ^ 2))
    have h2 : HasDerivAt (fun x : Real => a ^ 2 * (a ^ 2 - r ^ 2) * x ^ 2) (a ^ 2 * (a ^ 2 - r ^ 2) * (2 * eps ^ 1)) eps := by
      simpa using (hasDerivAt_pow 2 eps).const_mul (a ^ 2 * (a ^ 2 - r ^ 2))
    have h4 : HasDerivAt (fun x : Real => r ^ 2 * a ^ 2 * x ^ 4) (r ^ 2 * a ^ 2 * (4 * eps ^ 3)) eps := by
      simpa using (hasDerivAt_pow 4 eps).const_mul (r ^ 2 * a ^ 2)
    convert (((h0.add h1).add h2).add h4).const_mul (g ^ 2 * C / 2) using 1; dsimp only [V12']; ring }
  { have h0 := hasDerivAt_const (0 : Real) (2 * a ^ 2 * (r ^ 2 - a ^ 2))
    have h1 : HasDerivAt (fun eps : Real => 2 * a ^ 2 * (a ^ 2 - r ^ 2) * eps) (2 * a ^ 2 * (a ^ 2 - r ^ 2)) 0 := by
      simpa using (hasDerivAt_id (0 : Real)).const_mul (2 * a ^ 2 * (a ^ 2 - r ^ 2))
    have h2 : HasDerivAt (fun eps : Real => 4 * r ^ 2 * a ^ 2 * eps ^ 3) (4 * r ^ 2 * a ^ 2 * (3 * (0 : Real) ^ 2)) 0 := by
      simpa using (hasDerivAt_pow 3 (0 : Real)).const_mul (4 * r ^ 2 * a ^ 2)
    convert ((h0.add h1).add h2).const_mul (g ^ 2 * C / 2) using 1; ring }
  { have hfac : 0 < 2 * g ^ 2 * C * a ^ 2 := by positivity
    constructor
    { intro h; have h1 : 0 < r ^ 2 - a ^ 2 := pos_of_mul_pos_right h hfac.le; nlinarith }
    { intro h; exact mul_pos hfac (by nlinarith) } }
  { rw [show (2 * g ^ 2 * C * a ^ 2 * (r ^ 2 - a ^ 2)) * (g ^ 2 * C * a ^ 2 * (a ^ 2 - r ^ 2)) =
      -(2 * g ^ 4 * C ^ 2 * a ^ 4) * (r ^ 2 - a ^ 2) ^ 2 by ring]
    have hneg_ne : Ne (-(2 * g ^ 4 * C ^ 2 * a ^ 4)) 0 := by linarith [(by positivity : 0 < 2 * g ^ 4 * C ^ 2 * a ^ 4)]
    constructor
    { intro hz; have hsq0 := (mul_eq_zero.mp hz).resolve_left hneg_ne; have hd0 := sq_eq_zero_iff.mp hsq0; nlinarith }
    { intro heq; subst heq; ring } }

/-- **Noncommutative Kubo-Mori Logarithmic Mean Strict Sandwich (`H < Lambda < A`)**:
For every `0 < x < y`, `harmMean x y < logMean x y < arithMean x y` and `1 / logMean x y < 1 / harmMean x y`. -/
theorem logMean_strict_between_harmMean_and_arithMean {x y : Real} (hx : 0 < x) (hxy : x < y) :
    harmMean x y < logMean x y /\ logMean x y < arithMean x y /\ 1 / logMean x y < 1 / harmMean x y := by
  have hy : 0 < y := lt_trans hx hxy
  have hlog_pos : 0 < Real.log (y / x) := Real.log_pos ((one_lt_div hx).mpr hxy)
  have hlog_eq : Real.log y - Real.log x = Real.log (y / x) := (Real.log_div hy.ne' hx.ne').symm
  set u := Real.log (y / x) / 2 with hu_def
  have hu : 0 < u := by rw [hu_def]; linarith
  have hy_eq : y = x * Real.exp (2 * u) := by
    have heq : Real.exp (2 * u) = y / x := by rw [show 2 * u = Real.log (y / x) by rw [hu_def]; ring, Real.exp_log (div_pos hy hx)]
    rw [heq]; field_simp [hx.ne']
  have hlog_sub : Real.log y - Real.log x = 2 * u := by rw [hlog_eq, hu_def]; ring
  have hH_pos : 0 < harmMean x y := by unfold harmMean; positivity
  have hL_pos : 0 < logMean x y := by unfold logMean; exact div_pos (by linarith) (by linarith)
  have h1 : harmMean x y < logMean x y := by
    unfold harmMean logMean; rw [hlog_sub]
    refine div_lt_div_of_cross_lt (by linarith) (by linarith) ?_
    have hmul : 4 * u * Real.exp (2 * u) < Real.exp (2 * u) ^ 2 - 1 := by
      have hs := mul_lt_mul_of_pos_right (exp_sub_neg_gt_two_mul (by linarith : 0 < 2 * u)) (Real.exp_pos (2 * u))
      have hr : (Real.exp (2 * u) - Real.exp (-(2 * u))) * Real.exp (2 * u) = Real.exp (2 * u) ^ 2 - 1 := by
        rw [sub_mul, <- sq, <- Real.exp_add, show -(2 * u) + 2 * u = 0 by ring, Real.exp_zero]
      linarith
    have hsc := mul_lt_mul_of_pos_left hmul (sq_pos_of_pos hx)
    rw [hy_eq]; nlinarith
  have h2 : logMean x y < arithMean x y := by
    unfold logMean arithMean; rw [hlog_sub]
    refine div_lt_div_of_cross_lt (by linarith) (by norm_num) ?_
    have hsc := mul_lt_mul_of_pos_left (tanh_mul_denom_lt hu) hx
    rw [hy_eq]; nlinarith
  exact And.intro h1 (And.intro h2 (div_lt_div_of_cross_lt hL_pos hH_pos (by linarith)))

/-- **Non-Autonomous Dynamic `H(t)` MLSI Square-Root Gronwall Tracking Bound**:
For any smooth `D(t) >= 0` on `[0, T]` with nonnegative driving `om(t) >= 0` obeying
`D'(t) <= -alp(t) D(t) + sqrt 2 om(t) sqrt(D(t))`, integrated (possibly sign-changing) MLSI rate
`A(t)` (`A' = alp`, `|alp(t)| exp(A(t)/2) <= M`), and cumulative driving `W(t)`
(`W' = exp(A(t)/2) om(t) / sqrt 2`), proves `sqrt(D(t)) <= exp(-A(t)/2) (sqrt(D(0)) + W(t))` on `[0, T]`. -/
theorem dynamic_mlsi_sqrt_gronwall_tracking_bound
    (T M : Real) (hT : 0 <= T) (hM : 0 <= M)
    (D D' A W alp om : Real -> Real)
    (hD_nn : forall t, Membership.mem (Set.Icc 0 T) t -> 0 <= D t)
    (hD_d : forall t, Membership.mem (Set.Icc 0 T) t -> HasDerivAt D (D' t) t)
    (hA0 : A 0 = 0)
    (hA_d : forall t, Membership.mem (Set.Icc 0 T) t -> HasDerivAt A (alp t) t)
    (hW0 : W 0 = 0)
    (hW_d : forall t, Membership.mem (Set.Icc 0 T) t -> HasDerivAt W (Real.exp (A t / 2) * om t / Real.sqrt 2) t)
    (hom_nn : forall t, Membership.mem (Set.Icc 0 T) t -> 0 <= om t)
    (hbdM : forall t, Membership.mem (Set.Icc 0 T) t -> abs (alp t) * Real.exp (A t / 2) <= M)
    (hode : forall t, Membership.mem (Set.Icc 0 T) t -> D' t <= -(alp t) * D t + Real.sqrt 2 * om t * Real.sqrt (D t)) :
    forall t, Membership.mem (Set.Icc 0 T) t ->
      Real.sqrt (D t) <= Real.exp (-(A t) / 2) * (Real.sqrt (D 0) + W t) := by
  intro t ht
  have heps : forall eps : Real, 0 < eps ->
      Real.exp (A t / 2) * Real.sqrt (D t) <= Real.sqrt (D 0) + W t + Real.sqrt eps * (1 + M * t / 2) := by
    intro eps hEps
    let f : Real -> Real := fun s => Real.exp (A s / 2) * Real.sqrt (D s + eps) - W s - (Real.sqrt eps / 2) * M * s
    have hfd : forall s, Membership.mem (Set.Icc 0 T) s ->
        HasDerivAt f (Real.exp (A s / 2) * (alp s / 2) * Real.sqrt (D s + eps) +
          Real.exp (A s / 2) * (D' s / (2 * Real.sqrt (D s + eps))) -
          Real.exp (A s / 2) * om s / Real.sqrt 2 - (Real.sqrt eps / 2) * M) s := by
      intro s hs
      have hDs : 0 < D s + eps := by linarith [hD_nn s hs]
      have hExp := ((hA_d s hs).div_const 2).exp
      have hSqrt : HasDerivAt (fun x => Real.sqrt (D x + eps)) (D' s / (2 * Real.sqrt (D s + eps))) s := by
        have hpow : HasDerivAt (fun x => (D x + eps) ^ ((1 : Real) / 2))
            (D' s * ((1 : Real) / 2) * (D s + eps) ^ (((1 : Real) / 2) - 1)) s :=
          ((hD_d s hs).add_const eps).rpow_const (Or.inl hDs.ne')
        convert hpow using 1
        { funext x; exact Real.sqrt_eq_rpow (D x + eps) }
        { rw [show ((1 : Real) / 2) - 1 = -((1 : Real) / 2) by ring, Real.rpow_neg hDs.le, <- Real.sqrt_eq_rpow,
            div_eq_mul_inv, mul_inv]; ring }
      have hLin : HasDerivAt (fun u => (Real.sqrt eps / 2) * M * u) ((Real.sqrt eps / 2) * M) s := by
        simpa using (hasDerivAt_id s).const_mul ((Real.sqrt eps / 2) * M)
      convert ((hExp.mul hSqrt).sub (hW_d s hs)).sub hLin using 1
    have hanti : AntitoneOn f (Set.Icc 0 T) :=
      antitoneOn_of_deriv_nonpos (convex_Icc 0 T) (fun s hs => (hfd s hs).continuousAt.continuousWithinAt)
        (fun s hs => (hfd s (interior_subset hs)).differentiableAt.differentiableWithinAt) (fun s hs => by
          have hs' : Membership.mem (Set.Icc 0 T) s := interior_subset hs
          rw [(hfd s hs').deriv]
          have hDs : 0 < D s + eps := by linarith [hD_nn s hs']
          have hrt : 0 < Real.sqrt (D s + eps) := Real.sqrt_pos.mpr hDs
          have hcomb : (alp s / 2) * Real.sqrt (D s + eps) + D' s / (2 * Real.sqrt (D s + eps)) =
              (alp s * (D s + eps) + D' s) / (2 * Real.sqrt (D s + eps)) := by
            field_simp [hrt.ne']; rw [Real.sq_sqrt hDs.le]
          have hnum : alp s * (D s + eps) + D' s <= abs (alp s) * eps + Real.sqrt 2 * om s * Real.sqrt (D s) := by
            linarith [hode s hs', mul_le_mul_of_nonneg_right (le_abs_self (alp s)) hEps.le]
          have ht1 : (abs (alp s) * eps) / (2 * Real.sqrt (D s + eps)) <= (abs (alp s) * Real.sqrt eps) / 2 := by
            refine div_le_div_of_cross_le (by positivity) (by norm_num) ?_
            have hl : abs (alp s) * eps * 2 = (2 * abs (alp s) * Real.sqrt eps) * Real.sqrt eps := by
              calc abs (alp s) * eps * 2 = abs (alp s) * (Real.sqrt eps ^ 2) * 2 := by rw [Real.sq_sqrt hEps.le]
                _ = (2 * abs (alp s) * Real.sqrt eps) * Real.sqrt eps := by ring
            have hr : abs (alp s) * Real.sqrt eps * (2 * Real.sqrt (D s + eps)) =
                (2 * abs (alp s) * Real.sqrt eps) * Real.sqrt (D s + eps) := by ring
            rw [hl, hr]; exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (by linarith [hD_nn s hs'])) (by positivity)
          have ht2 : (Real.sqrt 2 * om s * Real.sqrt (D s)) / (2 * Real.sqrt (D s + eps)) <= om s / Real.sqrt 2 := by
            refine div_le_div_of_cross_le (by positivity) (Real.sqrt_pos.mpr (by norm_num)) ?_
            have hp : Real.sqrt 2 * om s * Real.sqrt (D s) * Real.sqrt 2 = 2 * om s * Real.sqrt (D s) := by
              rw [show Real.sqrt 2 * om s * Real.sqrt (D s) * Real.sqrt 2 = (Real.sqrt 2 ^ 2) * om s * Real.sqrt (D s) by ring,
                Real.sq_sqrt (by norm_num)]
            rw [hp]; linarith [mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (by linarith : D s <= D s + eps)) (by linarith [hom_nn s hs'] : 0 <= 2 * om s)]
          have hdiv : (alp s * (D s + eps) + D' s) / (2 * Real.sqrt (D s + eps)) <= (abs (alp s) * Real.sqrt eps) / 2 + om s / Real.sqrt 2 := by
            calc (alp s * (D s + eps) + D' s) / (2 * Real.sqrt (D s + eps))
                <= (abs (alp s) * eps + Real.sqrt 2 * om s * Real.sqrt (D s)) / (2 * Real.sqrt (D s + eps)) :=
                  div_le_div_of_nonneg_right hnum (by positivity)
              _ = (abs (alp s) * eps) / (2 * Real.sqrt (D s + eps)) +
                  (Real.sqrt 2 * om s * Real.sqrt (D s)) / (2 * Real.sqrt (D s + eps)) := add_div _ _ _
              _ <= (abs (alp s) * Real.sqrt eps) / 2 + om s / Real.sqrt 2 := add_le_add ht1 ht2
          have hme := mul_le_mul_of_nonneg_left hdiv (Real.exp_pos (A s / 2)).le
          have hMu : Real.exp (A s / 2) * ((abs (alp s) * Real.sqrt eps) / 2) <= (Real.sqrt eps / 2) * M := by
            nlinarith [hbdM s hs', Real.sqrt_nonneg eps]
          have hfac : Real.exp (A s / 2) * (alp s / 2) * Real.sqrt (D s + eps) + Real.exp (A s / 2) * (D' s / (2 * Real.sqrt (D s + eps))) =
              Real.exp (A s / 2) * ((alp s / 2) * Real.sqrt (D s + eps) + D' s / (2 * Real.sqrt (D s + eps))) := by ring
          rw [hfac, hcomb]
          linarith [hme, hMu, show Real.exp (A s / 2) * (abs (alp s) * Real.sqrt eps / 2 + om s / Real.sqrt 2) =
            Real.exp (A s / 2) * (abs (alp s) * Real.sqrt eps / 2) + Real.exp (A s / 2) * om s / Real.sqrt 2 by ring])
    have hle := hanti (Set.mem_Icc.mpr (And.intro le_rfl hT)) ht ht.1
    have hf0 : f 0 = Real.sqrt (D 0 + eps) := by simp [f, hA0, hW0]
    have hsub : Real.sqrt (D 0 + eps) <= Real.sqrt (D 0) + Real.sqrt eps := by
      have hsq : D 0 + eps <= (Real.sqrt (D 0) + Real.sqrt eps) ^ 2 := by
        nlinarith [Real.sq_sqrt (hD_nn 0 (Set.mem_Icc.mpr (And.intro le_rfl hT))), Real.sq_sqrt hEps.le,
          mul_nonneg (Real.sqrt_nonneg (D 0)) (Real.sqrt_nonneg eps)]
      calc Real.sqrt (D 0 + eps) <= Real.sqrt ((Real.sqrt (D 0) + Real.sqrt eps) ^ 2) := Real.sqrt_le_sqrt hsq
        _ = Real.sqrt (D 0) + Real.sqrt eps := Real.sqrt_sq (add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))
    have hDt := mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (by linarith : D t <= D t + eps)) (Real.exp_pos (A t / 2)).le
    dsimp only [f] at hle; linarith
  have hmain : Real.exp (A t / 2) * Real.sqrt (D t) <= Real.sqrt (D 0) + W t := by
    by_contra hgt; push Not at hgt
    set del := Real.exp (A t / 2) * Real.sqrt (D t) - (Real.sqrt (D 0) + W t)
    set Ct := 1 + M * t / 2
    have hCt : 0 < Ct := by dsimp only [Ct]; linarith [mul_nonneg hM ht.1]
    have hb := heps ((del / (2 * Ct)) ^ 2) (sq_pos_of_pos (div_pos (by linarith) (by linarith)))
    rw [Real.sqrt_sq (div_pos (by linarith : 0 < del) (by linarith : 0 < 2 * Ct)).le] at hb
    have hcan : del / (2 * Ct) * Ct = del / 2 := by field_simp [hCt.ne']
    linarith
  have hm := mul_le_mul_of_nonneg_left hmain (Real.exp_pos (-(A t) / 2)).le
  have hcan : Real.exp (-(A t) / 2) * (Real.exp (A t / 2) * Real.sqrt (D t)) = Real.sqrt (D t) := by
    rw [<- mul_assoc, <- Real.exp_add, show -(A t) / 2 + A t / 2 = 0 by ring, Real.exp_zero, one_mul]
  linarith

/-- **Constant-Rate Dynamic MLSI Tracking Ceiling & Conditional Quantum Talagrand Bound**:
Under constant-rate inequality `D'(t) <= -alp0 D(t) + sqrt 2 omMax sqrt(D(t))` (`alp0 > 0, omMax >= 0`),
proves the exponential steady-state ceiling and, assuming `wDist <= (2 / sqrt alp0) sqrt(D(t))`,
the corresponding quantum Wasserstein tracking envelope. -/
theorem dynamic_mlsi_constant_rate_ceiling_and_talagrand
    (T alp0 omMax : Real) (hT : 0 <= T) (halp : 0 < alp0) (hom : 0 <= omMax)
    (D D' : Real -> Real)
    (hD_nn : forall t, Membership.mem (Set.Icc 0 T) t -> 0 <= D t)
    (hD_d : forall t, Membership.mem (Set.Icc 0 T) t -> HasDerivAt D (D' t) t)
    (hode : forall t, Membership.mem (Set.Icc 0 T) t -> D' t <= -alp0 * D t + Real.sqrt 2 * omMax * Real.sqrt (D t)) :
    forall t, Membership.mem (Set.Icc 0 T) t ->
      Real.sqrt (D t) <= Real.exp (-alp0 * t / 2) * Real.sqrt (D 0) + (Real.sqrt 2 * omMax / alp0) * (1 - Real.exp (-alp0 * t / 2)) /\
      (forall wDist : Real, wDist <= (2 / Real.sqrt alp0) * Real.sqrt (D t) ->
        wDist <= (2 / Real.sqrt alp0) * Real.exp (-alp0 * t / 2) * Real.sqrt (D 0) +
          (2 * Real.sqrt 2 * omMax / (alp0 * Real.sqrt alp0)) * (1 - Real.exp (-alp0 * t / 2))) := by
  let A : Real -> Real := fun s => alp0 * s
  let W : Real -> Real := fun s => (Real.sqrt 2 * omMax / alp0) * (Real.exp (alp0 * s / 2) - 1)
  have hgron := dynamic_mlsi_sqrt_gronwall_tracking_bound T (alp0 * Real.exp (alp0 * T / 2)) hT (by positivity)
    D D' A W (fun _ => alp0) (fun _ => omMax) hD_nn hD_d (by simp [A])
    (fun s _ => by simpa [A] using (hasDerivAt_id s).const_mul alp0) (by simp [W])
    (fun s _ => by
      have h1 : HasDerivAt (fun u => alp0 * u / 2) (alp0 / 2) s := (by simpa using (hasDerivAt_id s).const_mul alp0 : HasDerivAt (fun u => alp0 * u) alp0 s).div_const 2
      convert (h1.exp.sub_const 1).const_mul (Real.sqrt 2 * omMax / alp0) using 1
      dsimp only [A]; field_simp [halp.ne', (Real.sqrt_pos.mpr (by norm_num : (0 : Real) < 2)).ne']; rw [Real.sq_sqrt (by norm_num)]; ring)
    (fun _ _ => hom)
    (fun s hs => by rw [abs_of_pos halp]; exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (by nlinarith [hs.2])) halp.le)
    hode
  intro t ht
  have hsimp : Real.exp (-(A t) / 2) * (Real.sqrt (D 0) + W t) =
      Real.exp (-alp0 * t / 2) * Real.sqrt (D 0) + (Real.sqrt 2 * omMax / alp0) * (1 - Real.exp (-alp0 * t / 2)) := by
    dsimp only [A, W]; rw [show -(alp0 * t) / 2 = -alp0 * t / 2 by ring]
    have hm : Real.exp (-alp0 * t / 2) * Real.exp (alp0 * t / 2) = 1 := by
      rw [<- Real.exp_add, show -alp0 * t / 2 + alp0 * t / 2 = 0 by ring, Real.exp_zero]
    set e1 := Real.exp (-alp0 * t / 2); set e2 := Real.exp (alp0 * t / 2); set c := Real.sqrt 2 * omMax / alp0
    calc e1 * (Real.sqrt (D 0) + c * (e2 - 1)) = e1 * Real.sqrt (D 0) + c * (e1 * e2 - e1) := by ring
      _ = e1 * Real.sqrt (D 0) + c * (1 - e1) := by rw [hm]
  have hDb : Real.sqrt (D t) <= Real.exp (-alp0 * t / 2) * Real.sqrt (D 0) + (Real.sqrt 2 * omMax / alp0) * (1 - Real.exp (-alp0 * t / 2)) := by
    linarith [hgron t ht, hsimp]
  refine And.intro hDb (fun wDist hw => ?_)
  have hm := mul_le_mul_of_nonneg_left hDb (div_pos (by norm_num : (0 : Real) < 2) (Real.sqrt_pos.mpr halp)).le
  have heq : (2 / Real.sqrt alp0) * (Real.exp (-alp0 * t / 2) * Real.sqrt (D 0) + (Real.sqrt 2 * omMax / alp0) * (1 - Real.exp (-alp0 * t / 2))) =
      (2 / Real.sqrt alp0) * Real.exp (-alp0 * t / 2) * Real.sqrt (D 0) + (2 * Real.sqrt 2 * omMax / (alp0 * Real.sqrt alp0)) * (1 - Real.exp (-alp0 * t / 2)) := by
    field_simp [halp.ne', (Real.sqrt_pos.mpr halp).ne']
  linarith

/-- **Microscopic Type II String-Scale Dissolution Threshold Uniqueness (`r_diss = (c_N / g)^(1/3)`)**:
Effective transverse stiffness `g^2 (r^2 - c_N / (g r))` is strictly positive iff `r > r_diss`
and strictly negative iff `0 < r < r_diss`. -/
theorem type_ii_bfss_dissolution_threshold_uniqueness (g cN : Real) (hg : 0 < g) (hcN : 0 < cN) :
    let rDiss := (cN / g) ^ ((1 : Real) / 3)
    0 < rDiss /\ g * rDiss ^ 3 = cN /\
    (forall r : Real, 0 < r -> (rDiss < r <-> 0 < g ^ 2 * (r ^ 2 - cN / (g * r)))) /\
    (forall r : Real, 0 < r -> (r < rDiss <-> g ^ 2 * (r ^ 2 - cN / (g * r)) < 0)) := by
  intro rDiss
  have hrat : 0 < cN / g := div_pos hcN hg
  have hrd : 0 < rDiss := Real.rpow_pos_of_pos hrat _
  have hcube : rDiss ^ 3 = cN / g := by rw [<- Real.rpow_natCast rDiss 3, <- Real.rpow_mul hrat.le]; norm_num
  have hgrd : g * rDiss ^ 3 = cN := by rw [hcube]; field_simp [hg.ne']
  have hsign : forall r : Real, 0 < r -> g ^ 2 * (r ^ 2 - cN / (g * r)) = (g ^ 2 / r) * ((r - rDiss) * (r ^ 2 + r * rDiss + rDiss ^ 2)) := fun r hr => by
    rw [<- hgrd]; field_simp [hg.ne', hr.ne']; ring
  refine And.intro hrd (And.intro hgrd (And.intro (fun r hr => ?_) (fun r hr => ?_)))
  { rw [hsign r hr]; have h1 : 0 < g ^ 2 / r := by positivity
    have h2 : 0 < r ^ 2 + r * rDiss + rDiss ^ 2 := by positivity
    rw [show (g ^ 2 / r) * ((r - rDiss) * (r ^ 2 + r * rDiss + rDiss ^ 2)) =
      ((g ^ 2 / r) * (r ^ 2 + r * rDiss + rDiss ^ 2)) * (r - rDiss) by ring]
    have h12 : 0 < (g ^ 2 / r) * (r ^ 2 + r * rDiss + rDiss ^ 2) := mul_pos h1 h2
    constructor
    { intro h; exact mul_pos h12 (sub_pos.mpr h) }
    { intro h; linarith [pos_of_mul_pos_right h h12.le] } }
  { rw [hsign r hr]; have h1 : 0 < g ^ 2 / r := by positivity
    have h2 : 0 < r ^ 2 + r * rDiss + rDiss ^ 2 := by positivity
    rw [show (g ^ 2 / r) * ((r - rDiss) * (r ^ 2 + r * rDiss + rDiss ^ 2)) =
      ((g ^ 2 / r) * (r ^ 2 + r * rDiss + rDiss ^ 2)) * (r - rDiss) by ring]
    have h12 : 0 < (g ^ 2 / r) * (r ^ 2 + r * rDiss + rDiss ^ 2) := mul_pos h1 h2
    constructor
    { intro h; exact mul_neg_of_pos_of_neg h12 (sub_neg.mpr h) }
    { intro h; have hneg : r - rDiss < 0 := by by_contra hge; push Not at hge; linarith [mul_nonneg h12.le hge]
      linarith } }

/-! ## Part II: Herbst Heavy-Tail Integrability Obstruction & Tier III Radial `t^(-9/2)` Rockner-Wang Decay -/

/-- **Herbst Heavy-Tail Exponential & Sub-Gaussian Blowup for `mu_16F(r) = r^8 / (1 + r^2)^9`**:
For every `del > 0` and `eps > 0`, BOTH `exp(del r) mu_16F(r) -> +inf` AND `exp(eps r^2) mu_16F(r) -> +inf`. -/
theorem herbst_exponential_and_subgaussian_blowup_nogo (del eps : Real) (hdel : 0 < del) (heps : 0 < eps) :
    Tendsto (fun r : Real => Real.exp (del * r) * mu16FDensity r) atTop atTop /\
    Tendsto (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) atTop atTop := by
  have hexp : forall c : Real, 0 < c -> Tendsto (fun r : Real => Real.exp (c * r) * mu16FDensity r) atTop atTop := by
    intro c hc
    have hsc := Tendsto.const_mul_atTop (by norm_num : (0 : Real) < 1 / 512) (exp_linear_dominates_pow10 c hc)
    refine tendsto_atTop_mono' atTop ?_ hsc
    filter_upwards [eventually_ge_atTop (1 : Real)] with r hr
    unfold mu16FDensity
    have hrp : 0 < r := lt_of_lt_of_le zero_lt_one hr
    have hpow9 : (1 + r ^ 2) ^ 9 <= 512 * r ^ 18 := by
      have h1 := pow_le_pow_nonneg (by positivity) (by nlinarith : 1 + r ^ 2 <= 2 * r ^ 2) 9
      linarith [show (2 * r ^ 2) ^ 9 = 512 * r ^ 18 by ring]
    have hfrac : 1 / (512 * r ^ 10) <= r ^ 8 / (1 + r ^ 2) ^ 9 :=
      div_le_div_of_cross_le (by positivity) (by positivity) (by linarith [show r ^ 8 * (512 * r ^ 10) = 512 * r ^ 18 by ring])
    calc (1 / 512 : Real) * (Real.exp (c * r) / r ^ 10) = Real.exp (c * r) * (1 / (512 * r ^ 10)) := by ring
      _ <= Real.exp (c * r) * (r ^ 8 / (1 + r ^ 2) ^ 9) := mul_le_mul_of_nonneg_left hfrac (Real.exp_pos _).le
  refine And.intro (hexp del hdel) ?_
  refine tendsto_atTop_mono' atTop ?_ (hexp eps heps)
  filter_upwards [eventually_ge_atTop (1 : Real)] with r hr
  exact mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left (by nlinarith : r <= r ^ 2) heps.le))
    (by unfold mu16FDensity; positivity)

/-- **Divergence of Partial Herbst Sub-Gaussian Integral**:
For every `eps > 0` and finite `M : Real`, there exists `R >= 1` with `int_1^R exp(eps r^2) mu_16F(r) > M`. -/
theorem herbst_partial_integral_unbounded (eps M : Real) (heps : 0 < eps) :
    Exists fun R : Real => 1 <= R /\ M < intervalIntegral (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) 1 R volume := by
  have htend := (herbst_exponential_and_subgaussian_blowup_nogo eps eps heps heps).2
  rw [tendsto_atTop_atTop] at htend
  cases htend 1 with | intro R0 hR0 =>
  let a : Real := max 1 R0
  let R : Real := a + max 1 (M + 1)
  have ha1 : 1 <= a := le_max_left 1 R0
  have haR : a <= R := by dsimp only [R]; linarith [le_trans zero_le_one (le_max_left 1 (M + 1))]
  have hcont : Continuous (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) := by
    unfold mu16FDensity
    exact (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2))).mul
      ((continuous_pow 8).div ((continuous_const.add (continuous_pow 2)).pow 9)
        (fun r => pow_ne_zero 9 (by positivity : (0 : Real) < 1 + r ^ 2).ne'))
  have hint1 : IntervalIntegrable (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) volume 1 a :=
    hcont.intervalIntegrable 1 a
  have hint2 : IntervalIntegrable (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) volume a R :=
    hcont.intervalIntegrable a R
  have hnn1 : 0 <= intervalIntegral (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) 1 a volume :=
    intervalIntegral.integral_nonneg ha1 (fun r _ => by unfold mu16FDensity; positivity)
  have hge2 : R - a <= intervalIntegral (fun r : Real => Real.exp (eps * r ^ 2) * mu16FDensity r) a R volume := by
    have h1 := intervalIntegral.integral_mono_on haR intervalIntegrable_const hint2 (fun r hr => hR0 r (le_trans (le_max_right 1 R0) hr.1))
    simpa [intervalIntegral.integral_const] using h1
  refine Exists.intro R (And.intro (le_trans ha1 haR) ?_)
  rw [<- intervalIntegral.integral_add_adjacent_intervals hint1 hint2]
  have hRa : M < R - a := by dsimp only [R]; linarith [le_max_right 1 (M + 1)]
  linarith

/-- **Rockner-Wang Weak-Poincare Nonlinear ODE Algebraic Decay & Bare 16F `t^(-9/2)` Law**:
For any positive `u` obeying `u'(t) <= -c u(t)^(1 + 1/nu)` (`nu, c > 0`), proves
`u(t) <= (u(0)^(-1/nu) + (c / nu) t)^(-nu)` for all `t >= 0`, specializing at `nu = 9/2` to
`(u(0)^(-2/9) + (2 c / 9) t)^(-9/2)`. -/
theorem rockner_wang_weak_poincare_algebraic_decay
    (u u' : Real -> Real) (nu c : Real) (hnu : 0 < nu) (hc : 0 < c)
    (hpos : forall t, 0 <= t -> 0 < u t)
    (hderiv : forall t, 0 <= t -> HasDerivAt u (u' t) t)
    (hineq : forall t, 0 <= t -> u' t <= -c * (u t) ^ (1 + 1 / nu)) :
    (forall t, 0 <= t -> u t <= ((u 0) ^ (-(1 / nu)) + (c / nu) * t) ^ (-nu)) /\
    (nu = 9 / 2 -> forall t, 0 <= t -> u t <= ((u 0) ^ (-(2 / 9 : Real)) + (2 * c / 9) * t) ^ (-(9 / 2 : Real))) := by
  let g : Real -> Real := fun t => (u t) ^ (-(1 / nu)) - (c / nu) * t
  have hgd : forall t, Membership.mem (Set.Ici (0 : Real)) t ->
      HasDerivWithinAt g (u' t * (-(1 / nu)) * (u t) ^ (-(1 / nu) - 1) - c / nu) (Set.Ici 0) t := fun t ht => by
    have h1 := (hderiv t ht).rpow_const (p := -(1 / nu)) (Or.inl (hpos t ht).ne')
    have h2 : HasDerivAt (fun s => (c / nu) * s) (c / nu) t := by simpa using (hasDerivAt_id t).const_mul (c / nu)
    exact (h1.sub h2).hasDerivWithinAt
  have hgnn : forall t, Membership.mem (Set.Ici (0 : Real)) t -> 0 <= u' t * (-(1 / nu)) * (u t) ^ (-(1 / nu) - 1) - c / nu := fun t ht => by
    have hu := hpos t ht
    have hfac : 0 < (1 / nu) * (u t) ^ (-(1 / nu) - 1) := mul_pos (one_div_pos.mpr hnu) (Real.rpow_pos_of_pos hu _)
    have hm := mul_le_mul_of_nonneg_left (by linarith [hineq t ht] : c * (u t) ^ (1 + 1 / nu) <= -u' t) hfac.le
    have hcan : (u t) ^ (-(1 / nu) - 1) * (u t) ^ (1 + 1 / nu) = 1 := by
      rw [<- Real.rpow_add hu, show -(1 / nu) - 1 + (1 + 1 / nu) = 0 by ring, Real.rpow_zero]
    have hl : (1 / nu) * (u t) ^ (-(1 / nu) - 1) * (c * (u t) ^ (1 + 1 / nu)) = c / nu := by
      calc (1 / nu) * (u t) ^ (-(1 / nu) - 1) * (c * (u t) ^ (1 + 1 / nu))
          = (c / nu) * ((u t) ^ (-(1 / nu) - 1) * (u t) ^ (1 + 1 / nu)) := by ring
        _ = c / nu := by rw [hcan, mul_one]
    rw [hl] at hm
    rw [show u' t * (-(1 / nu)) * (u t) ^ (-(1 / nu) - 1) = (1 / nu) * (u t) ^ (-(1 / nu) - 1) * (-u' t) by ring]
    exact sub_nonneg.mpr hm
  have hmono : MonotoneOn g (Set.Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (fun t ht => (hgd t ht).continuousWithinAt)
      (fun t ht => (hgd t (interior_subset ht)).mono interior_subset)
      (fun t ht => hgnn t (interior_subset ht))
  have hgen : forall t, 0 <= t -> u t <= ((u 0) ^ (-(1 / nu)) + (c / nu) * t) ^ (-nu) := by
    intro t ht
    have hge := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht) ht
    dsimp only [g] at hge
    rw [mul_zero, sub_zero] at hge
    have hbp : 0 < (u 0) ^ (-(1 / nu)) + (c / nu) * t :=
      add_pos_of_pos_of_nonneg (Real.rpow_pos_of_pos (hpos 0 le_rfl) _) (by positivity)
    have hr := Real.rpow_le_rpow_of_nonpos hbp (le_sub_iff_add_le.mp hge) (neg_nonpos.mpr hnu.le)
    have hinv : ((u t) ^ (-(1 / nu))) ^ (-nu) = u t := by
      rw [<- Real.rpow_mul (hpos t ht).le, show -(1 / nu) * -nu = 1 by field_simp [hnu.ne'], Real.rpow_one]
    rwa [hinv] at hr
  refine And.intro hgen (fun h92 t ht => ?_)
  have h := hgen t ht; subst h92
  rw [show -(1 / (9 / 2 : Real)) = -(2 / 9 : Real) by norm_num, show c / (9 / 2 : Real) = 2 * c / 9 by ring] at h
  exact h

/-! ## Part III: Universal `[H, J] = 0` Rotating KMS Greybody, Kabat-Taylor Multipoles & Kubo Limit -/

/-- **Universal `[H, J] = 0` Rotating-KMS Bosonic Superradiance & Kay-Wald Pole Cancellation**:
Universal identity for any rotating KMS system with `[H, J] = 0`, conditional on spectral density
positivity `S(om) > 0` and continuity at `om = m Om` (note: bare `Omega_reg = 0` rotating BFSS has
unbounded `H - Om J` without IR confinement/regularization). Proves rotating KMS ratio
`exp(-beta(dE - m Om))`, superradiant negativity `Gamma^(B) < 0` on `(0, m Om)`, exact zero at
`om = m Om`, and smooth strictly positive Kay-Wald flux limit `gSq S(m Om) > 0`. -/
theorem bfss_rotating_kms_bosonic_superradiance_and_pole_cancellation
    (gSq beta m Om : Real) (hg : 0 < gSq) (hbeta : 0 < beta) :
    (forall Ea Eb Ja Jb Z ovSq : Real, 0 < Z -> 0 < ovSq -> Jb - Ja = m ->
      (Real.exp (-beta * (Eb - Om * Jb)) / Z * ovSq) / (Real.exp (-beta * (Ea - Om * Ja)) / Z * ovSq) =
        Real.exp (-beta * ((Eb - Ea) - m * Om))) /\
    (forall S om : Real, 0 < S -> 0 < om -> om < m * Om -> bfssBosonGreybody gSq beta m Om S om < 0) /\
    (forall S om : Real, 0 < S -> m * Om < om -> 0 < bfssBosonGreybody gSq beta m Om S om) /\
    (forall S : Real, bfssBosonGreybody gSq beta m Om S (m * Om) = 0) /\
    (forall S : Real -> Real, ContinuousAt S (m * Om) -> 0 < S (m * Om) ->
      (forall om : Real, Ne om (m * Om) ->
        bfssBosonGreybody gSq beta m Om (S om) om / (Real.exp (beta * (om - m * Om)) - 1) =
          gSq * Real.exp (-beta * (om - m * Om)) * S om) /\
      Tendsto (fun om => bfssBosonGreybody gSq beta m Om (S om) om / (Real.exp (beta * (om - m * Om)) - 1))
        (nhdsWithin (m * Om) (Set.compl {m * Om})) (nhds (gSq * S (m * Om))) /\
      0 < gSq * S (m * Om)) := by
  have hdisc : forall Ea Eb Ja Jb Z ovSq : Real, 0 < Z -> 0 < ovSq -> Jb - Ja = m ->
      (Real.exp (-beta * (Eb - Om * Jb)) / Z * ovSq) / (Real.exp (-beta * (Ea - Om * Ja)) / Z * ovSq) =
        Real.exp (-beta * ((Eb - Ea) - m * Om)) := fun Ea Eb Ja Jb Z ovSq hZ hov hJ => by
    calc (Real.exp (-beta * (Eb - Om * Jb)) / Z * ovSq) / (Real.exp (-beta * (Ea - Om * Ja)) / Z * ovSq)
        = Real.exp (-beta * (Eb - Om * Jb)) / Real.exp (-beta * (Ea - Om * Ja)) := by
            field_simp [hZ.ne', hov.ne', (Real.exp_pos (-beta * (Ea - Om * Ja))).ne']
      _ = Real.exp (-beta * (Eb - Om * Jb) - -beta * (Ea - Om * Ja)) := (Real.exp_sub _ _).symm
      _ = Real.exp (-beta * ((Eb - Ea) - m * Om)) := by congr 1; rw [<- hJ]; ring
  have hsr : forall S om : Real, 0 < S -> 0 < om -> om < m * Om -> bfssBosonGreybody gSq beta m Om S om < 0 := fun S om hS _ hlt => by
    dsimp only [bfssBosonGreybody]
    have hexp : 1 < Real.exp (-beta * (om - m * Om)) := by rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (by nlinarith)
    exact mul_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hg (by linarith)) hS
  have hnorm : forall S om : Real, 0 < S -> m * Om < om -> 0 < bfssBosonGreybody gSq beta m Om S om := fun S om hS hgt => by
    dsimp only [bfssBosonGreybody]
    have hexp : Real.exp (-beta * (om - m * Om)) < 1 := by rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (by nlinarith)
    have h1m : 0 < 1 - Real.exp (-beta * (om - m * Om)) := sub_pos.mpr hexp
    positivity
  have hzero : forall S : Real, bfssBosonGreybody gSq beta m Om S (m * Om) = 0 := fun S => by simp [bfssBosonGreybody]
  have hpole : forall x : Real, Ne x 0 -> (1 - Real.exp (-x)) / (Real.exp x - 1) = Real.exp (-x) := fun x hx => by
    have hdn : Ne (Real.exp x - 1) 0 := fun h => hx (Real.exp_injective (by rw [Real.exp_zero]; linarith))
    exact (div_eq_iff hdn).mpr (by rw [mul_sub, <- Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one])
  refine And.intro hdisc (And.intro hsr (And.intro hnorm (And.intro hzero ?_)))
  intro S hSc hSp
  have hcan : forall om : Real, Ne om (m * Om) ->
      bfssBosonGreybody gSq beta m Om (S om) om / (Real.exp (beta * (om - m * Om)) - 1) =
        gSq * Real.exp (-beta * (om - m * Om)) * S om := fun om hne => by
    have hx : Ne (beta * (om - m * Om)) 0 := mul_ne_zero hbeta.ne' (sub_ne_zero.mpr hne)
    dsimp only [bfssBosonGreybody]
    rw [show -beta * (om - m * Om) = -(beta * (om - m * Om)) by ring,
      show gSq * (1 - Real.exp (-(beta * (om - m * Om)))) * S om / (Real.exp (beta * (om - m * Om)) - 1) =
        gSq * ((1 - Real.exp (-(beta * (om - m * Om)))) / (Real.exp (beta * (om - m * Om)) - 1)) * S om by ring,
      hpole _ hx]
  have hcont_rhs : ContinuousAt (fun om => gSq * Real.exp (-beta * (om - m * Om)) * S om) (m * Om) :=
    ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul (continuous_id.sub continuous_const)))).continuousAt).mul hSc
  have hlim_rhs : Tendsto (fun om => gSq * Real.exp (-beta * (om - m * Om)) * S om)
      (nhdsWithin (m * Om) (Set.compl {m * Om})) (nhds (gSq * S (m * Om))) := by
    simpa using hcont_rhs.tendsto.mono_left (nhdsWithin_le_nhds (s := Set.compl {m * Om}))
  exact And.intro hcan (And.intro (hlim_rhs.congr' (by filter_upwards [self_mem_nhdsWithin] with om hom; exact (hcan om hom).symm)) (mul_pos hg hSp))

/-- **Universal `[H, J] = 0` Rotating-KMS Fermionic Pauli Positivity & Pole-Free Fermi-Dirac Flux**:
Conditional on `SF > 0` (with bare `Omega_reg = 0` unboundedness disclosed for unregularized BFSS),
for ALL real frequencies `om` (including the bosonic superradiant band), `Gamma^(F)(om) > 0`
and `Gamma^(F)(om) / (exp(beta (om - mf Om)) + 1) = gSq exp(-beta (om - mf Om)) SF > 0`. -/
theorem bfss_rotating_kms_fermionic_pauli_positivity_and_flux
    (gSq beta mf Om SF om : Real) (hg : 0 < gSq) (hSF : 0 < SF) :
    0 < bfssFermionGreybody gSq beta mf Om SF om /\
    (1 + Real.exp (-beta * (om - mf * Om))) / (Real.exp (beta * (om - mf * Om)) + 1) = Real.exp (-beta * (om - mf * Om)) /\
    bfssFermionGreybody gSq beta mf Om SF om / (Real.exp (beta * (om - mf * Om)) + 1) =
      gSq * Real.exp (-beta * (om - mf * Om)) * SF /\
    0 < bfssFermionGreybody gSq beta mf Om SF om / (Real.exp (beta * (om - mf * Om)) + 1) := by
  have hden : 0 < Real.exp (beta * (om - mf * Om)) + 1 := by positivity
  have hposF : 0 < bfssFermionGreybody gSq beta mf Om SF om := by dsimp only [bfssFermionGreybody]; positivity
  have hrat : (1 + Real.exp (-beta * (om - mf * Om))) / (Real.exp (beta * (om - mf * Om)) + 1) = Real.exp (-beta * (om - mf * Om)) := by
    refine (div_eq_iff hden.ne').mpr ?_
    have hm : Real.exp (-beta * (om - mf * Om)) * Real.exp (beta * (om - mf * Om)) = 1 := by
      rw [<- Real.exp_add, show -beta * (om - mf * Om) + beta * (om - mf * Om) = 0 by ring, Real.exp_zero]
    linarith [mul_add (Real.exp (-beta * (om - mf * Om))) (Real.exp (beta * (om - mf * Om))) 1]
  have hfeq : bfssFermionGreybody gSq beta mf Om SF om / (Real.exp (beta * (om - mf * Om)) + 1) =
      gSq * Real.exp (-beta * (om - mf * Om)) * SF := by
    dsimp only [bfssFermionGreybody]
    rw [show gSq * (1 + Real.exp (-beta * (om - mf * Om))) * SF / (Real.exp (beta * (om - mf * Om)) + 1) =
      gSq * ((1 + Real.exp (-beta * (om - mf * Om))) / (Real.exp (beta * (om - mf * Om)) + 1)) * SF by ring, hrat]
  exact And.intro hposF (And.intro hrat (And.intro hfeq (by rw [hfeq]; positivity)))

/-- **Non-Rotating Zero-Superradiance & Broken-KMS Pole-Blowup Contrasts**:
1. At `Om = 0`, `Gamma^(B)(om) > 0` for all `om > 0` (superradiance vanishes);
2. If `Gbad(om) -> c != 0` at `m Om_bath` (e.g., `Om_state != Om_bath`), Kay-Wald flux blows up to `+inf`. -/
theorem rotating_kms_broken_and_nonrotating_contrasts
    (beta m OmBath c : Real) (hbeta : 0 < beta) (hc : Ne c 0) (Gbad : Real -> Real)
    (hG : Tendsto Gbad (nhdsWithin (m * OmBath) (Set.Ioi (m * OmBath))) (nhds c)) :
    (forall gSq S om : Real, 0 < gSq -> 0 < S -> 0 < om -> 0 < bfssBosonGreybody gSq beta m 0 S om) /\
    Tendsto (fun om => abs (Gbad om / (Real.exp (beta * (om - m * OmBath)) - 1)))
      (nhdsWithin (m * OmBath) (Set.Ioi (m * OmBath))) atTop /\
    (forall gSq S OmState : Real, 0 < gSq -> 0 < S -> Ne m 0 -> Ne OmState OmBath ->
      Ne (bfssBosonGreybody gSq beta m OmState S (m * OmBath)) 0) := by
  have hnonrot : forall gSq S om : Real, 0 < gSq -> 0 < S -> 0 < om -> 0 < bfssBosonGreybody gSq beta m 0 S om := by
    intro gSq S om hg hS hom
    rw [show bfssBosonGreybody gSq beta m 0 S om = gSq * (1 - Real.exp (-beta * om)) * S by dsimp only [bfssBosonGreybody]; ring_nf]
    have h1m : 0 < 1 - Real.exp (-beta * om) := sub_pos.mpr (by rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (by nlinarith))
    positivity
  have hblow : Tendsto (fun om => abs (Gbad om / (Real.exp (beta * (om - m * OmBath)) - 1)))
      (nhdsWithin (m * OmBath) (Set.Ioi (m * OmBath))) atTop := by
    rw [Filter.tendsto_atTop]; intro M
    set M' := max M 1
    have hM'p : 0 < M' := lt_of_lt_of_le zero_lt_one (le_max_right M 1)
    have hhp : 0 < abs c / 2 := half_pos (abs_pos.mpr hc)
    have hevG := hG.abs.eventually (Ioi_mem_nhds (half_lt_self (abs_pos.mpr hc)))
    have hdl : Tendsto (fun om => Real.exp (beta * (om - m * OmBath)) - 1)
        (nhdsWithin (m * OmBath) (Set.Ioi (m * OmBath))) (nhds 0) := by
      have hc0 : Continuous (fun om : Real => Real.exp (beta * (om - m * OmBath)) - 1) :=
        (Real.continuous_exp.comp (continuous_const.mul (continuous_id.sub continuous_const))).sub continuous_const
      simpa using (hc0.continuousAt (x := m * OmBath)).tendsto.mono_left (nhdsWithin_le_nhds (s := Set.Ioi (m * OmBath)))
    have hevD := hdl.eventually (Iio_mem_nhds (div_pos hhp hM'p))
    filter_upwards [self_mem_nhdsWithin, hevG, hevD] with om hom hGgt hDlt
    have hdp : 0 < Real.exp (beta * (om - m * OmBath)) - 1 := by
      have : 1 < Real.exp (beta * (om - m * OmBath)) := by rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (mul_pos hbeta (sub_pos.mpr hom))
      linarith
    rw [abs_div, abs_of_pos hdp]
    have hs1 : M' = (abs c / 2) / ((abs c / 2) / M') := by field_simp [hhp.ne', hM'p.ne']
    have hs2 := le_trans (div_le_div_of_nonneg_left hhp.le hdp hDlt.le) (div_le_div_of_nonneg_right hGgt.le hdp.le)
    linarith [le_max_left M 1]
  have hwit : forall gSq S OmState : Real, 0 < gSq -> 0 < S -> Ne m 0 -> Ne OmState OmBath ->
      Ne (bfssBosonGreybody gSq beta m OmState S (m * OmBath)) 0 := by
    intro gSq S OmState hg hS hm hOm h0; dsimp only [bfssBosonGreybody] at h0
    have h1m : 1 - Real.exp (-beta * (m * OmBath - m * OmState)) = 0 :=
      ((mul_eq_zero.mp ((mul_eq_zero.mp h0).resolve_right hS.ne')).resolve_left hg.ne')
    have harg := Real.exp_injective (by rw [Real.exp_zero]; linarith : Real.exp (-beta * (m * OmBath - m * OmState)) = Real.exp 0)
    have hfac : -beta * m * (OmBath - OmState) = 0 := by linarith
    have hdiff := (mul_eq_zero.mp hfac).resolve_left (mul_ne_zero (by linarith) hm)
    exact hOm (sub_eq_zero.mp hdiff).symm
  exact And.intro hnonrot (And.intro hblow hwit)

/-- **Kabat-Taylor 3D `S^2` & 9D `S^8` Super-Exponential Multipole Summability & `l = 5` Threshold**:
Proves `l! <= (2l+1)!!`, `7!! (2l+1)!! <= (2l+7)!!`, pointwise ordering `B_9D <= B_3D <= B_raw`,
`Summable` for all three multipole series, and sharp naive-bound crossing at `l = 5`. -/
theorem kabat_taylor_superexponential_multipole_summable (z : Real) (hz : 0 <= z) :
    let B_raw : Nat -> Real := fun l => z ^ (2 * l) / (Nat.factorial l : Real) ^ 2
    let B_3d : Nat -> Real := fun l => z ^ (2 * l) / (oddDoubleFact l : Real) ^ 2
    let B_9d : Nat -> Real := fun l => ((oddDoubleFact 3 : Real) * z ^ l / (oddDoubleFact (l + 3) : Real)) ^ 2
    (forall l : Nat, Nat.factorial l <= oddDoubleFact l /\ oddDoubleFact 3 * oddDoubleFact l <= oddDoubleFact (l + 3)) /\
    (forall l : Nat, 0 <= B_9d l /\ B_9d l <= B_3d l /\ B_3d l <= B_raw l) /\
    Summable B_raw /\ Summable B_3d /\ Summable B_9d /\
    (forall l : Nat, l < 5 -> (Nat.factorial l) ^ 2 <= oddDoubleFact l) /\
    (forall l : Nat, 5 <= l -> oddDoubleFact l < (Nat.factorial l) ^ 2) := by
  intro B_raw B_3d B_9d
  have hodd_pos : forall k : Nat, 0 < oddDoubleFact k := fun k => by
    induction k with | zero => decide | succ m ih => exact Nat.mul_pos (by omega) ih
  have hfac_le : forall l : Nat, Nat.factorial l <= oddDoubleFact l := fun l => by
    induction l with | zero => decide | succ m ih => rw [Nat.factorial_succ]; exact Nat.mul_le_mul (by omega) ih
  have h7_le : forall l : Nat, oddDoubleFact 3 * oddDoubleFact l <= oddDoubleFact (l + 3) := fun l => by
    induction l with
    | zero => decide
    | succ m ih =>
      rw [show m + 1 + 3 = (m + 3) + 1 by omega]
      change oddDoubleFact 3 * ((2 * m + 3) * oddDoubleFact m) <= (2 * (m + 3) + 3) * oddDoubleFact (m + 3)
      rw [show oddDoubleFact 3 * ((2 * m + 3) * oddDoubleFact m) = (2 * m + 3) * (oddDoubleFact 3 * oddDoubleFact m) by ring]
      exact Nat.mul_le_mul (by omega) ih
  have hord : forall l : Nat, 0 <= B_9d l /\ B_9d l <= B_3d l /\ B_3d l <= B_raw l := fun l => by
    have h93 : B_9d l <= B_3d l := by
      dsimp only [B_9d, B_3d]; rw [div_pow, mul_pow, <- pow_mul, mul_comm l 2]
      have hl : (oddDoubleFact 3 : Real) * (oddDoubleFact l : Real) <= (oddDoubleFact (l + 3) : Real) := by exact_mod_cast h7_le l
      have hdiv : (oddDoubleFact 3 : Real) / (oddDoubleFact (l + 3) : Real) <= 1 / (oddDoubleFact l : Real) :=
        div_le_div_of_cross_le (Nat.cast_pos.mpr (hodd_pos (l + 3))) (Nat.cast_pos.mpr (hodd_pos l)) (by linarith)
      have hsq := pow_le_pow_nonneg (by positivity) hdiv 2
      rw [show (oddDoubleFact 3 : Real) ^ 2 * z ^ (2 * l) / (oddDoubleFact (l + 3) : Real) ^ 2 =
        ((oddDoubleFact 3 : Real) / (oddDoubleFact (l + 3) : Real)) ^ 2 * z ^ (2 * l) by rw [div_pow]; ring,
        show z ^ (2 * l) / (oddDoubleFact l : Real) ^ 2 = (1 / (oddDoubleFact l : Real)) ^ 2 * z ^ (2 * l) by rw [div_pow]; ring]
      exact mul_le_mul_of_nonneg_right hsq (pow_nonneg hz (2 * l))
    have h3r : B_3d l <= B_raw l := by
      dsimp only [B_3d, B_raw]
      have hfp : (0 : Real) < (Nat.factorial l : Real) := Nat.cast_pos.mpr (Nat.factorial_pos l)
      have hle : (Nat.factorial l : Real) <= (oddDoubleFact l : Real) := by exact_mod_cast hfac_le l
      exact div_le_div_of_nonneg_left (pow_nonneg hz (2 * l)) (sq_pos_of_pos hfp) (pow_le_pow_nonneg hfp.le hle 2)
    exact And.intro (sq_nonneg _) (And.intro h93 h3r)
  have hsum_raw : Summable B_raw := by
    let M : Nat := Nat.ceil (2 * z ^ 2) + 1
    have hMge : 2 * z ^ 2 <= (M : Real) := by
      have h1 := Nat.le_ceil (2 * z ^ 2); dsimp only [M]; push_cast; linarith
    have htail : forall k : Nat, (z ^ 2) ^ (M + k) / (Nat.factorial (M + k) : Real) <=
        ((z ^ 2) ^ M / (Nat.factorial M : Real)) * (1 / 2 : Real) ^ k := fun k => by
      induction k with
      | zero => simp
      | succ m ih =>
        rw [show M + (m + 1) = (M + m) + 1 by omega, pow_succ (z ^ 2), Nat.factorial_succ, Nat.cast_mul, pow_succ (1 / 2 : Real)]
        have hd_pos : (0 : Real) < ((M + m + 1 : Nat) : Real) := Nat.cast_pos.mpr (by omega)
        have hstep : z ^ 2 / ((M + m + 1 : Nat) : Real) <= 1 / 2 := by
          have hMle : (M : Real) <= ((M + m + 1 : Nat) : Real) := by exact_mod_cast (by omega : M <= M + m + 1)
          exact div_le_of_le_mul_pos hd_pos (by linarith)
        have hfac_ne : Ne (Nat.factorial (M + m) : Real) 0 := (Nat.cast_pos.mpr (Nat.factorial_pos (M + m))).ne'
        rw [show (z ^ 2) ^ (M + m) * z ^ 2 / (((M + m + 1 : Nat) : Real) * (Nat.factorial (M + m) : Real)) =
          ((z ^ 2) ^ (M + m) / (Nat.factorial (M + m) : Real)) * (z ^ 2 / ((M + m + 1 : Nat) : Real)) by field_simp [hfac_ne, hd_pos.ne']]
        calc ((z ^ 2) ^ (M + m) / (Nat.factorial (M + m) : Real)) * (z ^ 2 / ((M + m + 1 : Nat) : Real))
            <= (((z ^ 2) ^ M / (Nat.factorial M : Real)) * (1 / 2 : Real) ^ m) * (1 / 2 : Real) := mul_le_mul ih hstep (by positivity) (by positivity)
          _ = ((z ^ 2) ^ M / (Nat.factorial M : Real)) * ((1 / 2 : Real) ^ m * (1 / 2 : Real)) := by ring
    have hshift := Summable.of_nonneg_of_le (fun _ => by positivity) htail
      ((summable_geometric_of_lt_one (by norm_num) (by norm_num)).mul_left ((z ^ 2) ^ M / (Nat.factorial M : Real)))
    have hexp : Summable (fun l : Nat => (z ^ 2) ^ l / (Nat.factorial l : Real)) :=
      (summable_nat_add_iff (f := fun l : Nat => (z ^ 2) ^ l / (Nat.factorial l : Real)) M).mp (by simpa [add_comm] using hshift)
    refine Summable.of_nonneg_of_le (fun _ => by dsimp only [B_raw]; positivity) (fun l => ?_) hexp
    dsimp only [B_raw]; rw [(pow_mul z 2 l).symm]
    have h1 : (1 : Real) <= (Nat.factorial l : Real) := by exact_mod_cast Nat.factorial_pos l
    exact div_le_div_of_nonneg_left (pow_nonneg hz (2 * l)) (by linarith) (by nlinarith)
  have hsum_3d : Summable B_3d := Summable.of_nonneg_of_le (fun l => le_trans (hord l).1 (hord l).2.1) (fun l => (hord l).2.2) hsum_raw
  have hsum_9d : Summable B_9d := Summable.of_nonneg_of_le (fun l => (hord l).1) (fun l => (hord l).2.1) hsum_3d
  have hlt5 : forall l : Nat, l < 5 -> (Nat.factorial l) ^ 2 <= oddDoubleFact l := fun l hl => by
    have hc : l = 0 \/ l = 1 \/ l = 2 \/ l = 3 \/ l = 4 := by omega
    rcases hc with rfl | rfl | rfl | rfl | rfl <;> decide
  have hge5 : forall l : Nat, 5 <= l -> oddDoubleFact l < (Nat.factorial l) ^ 2 := fun l hl =>
    Nat.le_induction (by decide) (fun k hk ih => by
      rw [Nat.factorial_succ, mul_pow]; exact Nat.mul_lt_mul_of_lt_of_lt (by nlinarith : 2 * k + 3 < (k + 1) ^ 2) ih) l hl
  exact And.intro (fun l => And.intro (hfac_le l) (h7_le l))
    (And.intro hord (And.intro hsum_raw (And.intro hsum_3d (And.intro hsum_9d (And.intro hlt5 hge5)))))

/-- **Kubo Zero-Frequency Transport Limit (`m * Om = 0`) & Das-Gibbons-Mathur 10D Area Bridge**:
At zero rotation/detuning (`m * Om = 0`), proves `lim_{om -> 0^+} gSq(om) (1 - exp(-beta om)) S(om) / om = beta gSq(0) S(0)`
and exact area-bridge equivalence `8 pi G_10 beta S(0) = 4 G_10 S_BH <-> beta S(0) = S_BH / (2 pi)`. -/
theorem kubo_zero_frequency_transport_limit
    (beta gNewton10 SBH : Real) (hgN10 : 0 < gNewton10)
    (gSq S : Real -> Real) (hg : ContinuousAt gSq 0) (hS : ContinuousAt S 0) :
    HasDerivAt (fun om : Real => gSq 0 * (1 - Real.exp (-beta * om)) * S 0) (beta * gSq 0 * S 0) 0 /\
    Tendsto (fun om : Real => gSq om * (1 - Real.exp (-beta * om)) * S om / om)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds (beta * gSq 0 * S 0)) /\
    (8 * Real.pi * gNewton10 * beta * S 0 = 4 * gNewton10 * SBH <-> beta * S 0 = SBH / (2 * Real.pi)) := by
  have hcore : HasDerivAt (fun om : Real => 1 - Real.exp (-beta * om)) beta 0 := by
    have hlin : HasDerivAt (fun om : Real => -beta * om) (-beta) 0 := by simpa using (hasDerivAt_id (0 : Real)).const_mul (-beta)
    have hs := hlin.exp.const_sub (1 : Real); rwa [show -(Real.exp (-beta * 0) * -beta) = beta by simp] at hs
  have hfull : HasDerivAt (fun om : Real => gSq 0 * (1 - Real.exp (-beta * om)) * S 0) (beta * gSq 0 * S 0) 0 := by
    have h := (hcore.const_mul (gSq 0)).mul_const (S 0); rwa [show gSq 0 * beta * S 0 = beta * gSq 0 * S 0 by ring] at h
  have hslope : Tendsto (fun om : Real => (1 - Real.exp (-beta * om)) / om) (nhdsWithin 0 (Set.Ioi 0)) (nhds beta) :=
    ((hasDerivAt_iff_tendsto_slope_zero.mp hcore).mono_left
      (nhdsWithin_mono (0 : Real) (fun _ hom => ne_of_gt hom))).congr (fun om => by simp [div_eq_inv_mul, smul_eq_mul])
  have hlim : Tendsto (fun om : Real => gSq om * (1 - Real.exp (-beta * om)) * S om / om)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds (beta * gSq 0 * S 0)) := by
    have hp := ((hg.tendsto.mono_left nhdsWithin_le_nhds).mul hslope).mul (hS.tendsto.mono_left nhdsWithin_le_nhds)
    rw [show gSq 0 * beta * S 0 = beta * gSq 0 * S 0 by ring] at hp
    exact hp.congr (fun om => by ring)
  have hdgm : 8 * Real.pi * gNewton10 * beta * S 0 = 4 * gNewton10 * SBH <-> beta * S 0 = SBH / (2 * Real.pi) := by
    have h2pi : Ne (2 * Real.pi) 0 := mul_ne_zero (by norm_num) Real.pi_pos.ne'
    constructor
    { intro h; refine (eq_div_iff h2pi).mpr ?_; nlinarith }
    { intro h; have h1 := (eq_div_iff h2pi).mp h; calc 8 * Real.pi * gNewton10 * beta * S 0 = 4 * gNewton10 * (beta * S 0 * (2 * Real.pi)) := by ring
        _ = 4 * gNewton10 * SBH := by rw [h1] }
  exact And.intro hfull (And.intro hlim hdgm)

/-! ## Part IV: Rotating Fuzzy `S^3_n` Krein/CG & Fuzzy `S^2_N` Connes Spectral Distance Positivity -/

/-- **Fuzzy `S^3_n` `SO(5)` Casimir, 4-Coordinate Trace Average, Hilbert Dimension, Extremal-Sector `8(2n+2)` Zero Modes & Longitudinal Tachyon `-4n`**:
Universally quantified over all `n : Nat`:
1. Exact Hilbert dimension of `Sym^n(C^4)`: `Nat.choose (n + 3) 3 = (n + 1)(n + 2)(n + 3) / 6`
   (`6 * Nat.choose (n + 3) 3 = (n + 1)(n + 2)(n + 3) > 0`), recovering `4, 10, 20` at `n = 1, 2, 3`;
2. Exact derivation of the 4-coordinate normalized trace average `(4/5) n(n + 4)` from the `SO(5)`
   Casimir `n(n + 4)` under 5-axis rotational symmetry, plus explicit `n = 1` `4 x 4` Dirac matrix
   verification (`sum_{a<4} Gamma_a^2 = 4 I_4`, `sum_{a<4} Gamma_a^2 + Gamma_5^2 = 5 I_4`) and
   `n = 1, 2, 3` Casimir (`5, 12, 21`) and trace-average (`4, 48/5, 84/5`) corollaries;
3. Exact 16F chain zero-mode count `8(2n + 2) = 16(n + 1)` specifically in the extremal sector
   `|m_{1,t}| = n + 1/2` (disclosed distinct from the full adjoint kernel, which at `n = 1` `SU(4)`
   has dimension `80`), strictly positive CG gap `2 g r34 sqrt(2 |m2t| + 1) > 0`, and longitudinal
   BFG tachyon `-4 n < 0` for all `n >= 1`. -/
theorem fuzzy_s3_casimir_hilbert_dim_and_bfg_tachyon (g r34 m2t : Real)
    (hg : 0 < g) (hr34 : 0 < r34) :
    (forall n : Nat,
      6 * Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) /\
      Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) / 6 /\
      0 < Nat.choose (n + 3) 3 /\
      (forall trG : Fin 5 -> Real,
        (forall a b : Fin 5, trG a = trG b) ->
        Finset.sum Finset.univ trG = (Nat.choose (n + 3) 3 : Real) * ((n : Real) * ((n : Real) + 4)) ->
        Finset.sum (Finset.univ : Finset (Fin 4)) (fun i => trG i.castSucc) / (Nat.choose (n + 3) 3 : Real) =
          (4 / 5 : Real) * (n : Real) * ((n : Real) + 4)) /\
      8 * (2 * n + 2) = 16 * (n + 1) /\
      (1 <= n -> -(4 : Real) * (n : Real) < 0)) /\
    (Finset.sum (Finset.univ : Finset (Fin 4)) (fun mu => diracGamma mu * diracGamma mu) =
      HSMul.hSMul (4 : Complex) (1 : Matrix (Fin 4) (Fin 4) Complex) /\
     Finset.sum (Finset.univ : Finset (Fin 4)) (fun mu => diracGamma mu * diracGamma mu) + diracGamma5 * diracGamma5 =
      HSMul.hSMul (5 : Complex) (1 : Matrix (Fin 4) (Fin 4) Complex)) /\
    (Nat.choose (1 + 3) 3 = 4 /\ Nat.choose (2 + 3) 3 = 10 /\ Nat.choose (3 + 3) 3 = 20) /\
    ((1 : Real) * (1 + 4) = 5 /\ (2 : Real) * (2 + 4) = 12 /\ (3 : Real) * (3 + 4) = 21) /\
    ((4 / 5 : Real) * 1 * (1 + 4) = 4 /\ (4 / 5 : Real) * 2 * (2 + 4) = 48 / 5 /\ (4 / 5 : Real) * 3 * (3 + 4) = 84 / 5) /\
    0 < 2 * g * r34 * Real.sqrt (2 * abs m2t + 1) := by
  have hall : forall n : Nat,
      6 * Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) /\
      Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) / 6 /\
      0 < Nat.choose (n + 3) 3 /\
      (forall trG : Fin 5 -> Real,
        (forall a b : Fin 5, trG a = trG b) ->
        Finset.sum Finset.univ trG = (Nat.choose (n + 3) 3 : Real) * ((n : Real) * ((n : Real) + 4)) ->
        Finset.sum (Finset.univ : Finset (Fin 4)) (fun i => trG i.castSucc) / (Nat.choose (n + 3) 3 : Real) =
          (4 / 5 : Real) * (n : Real) * ((n : Real) + 4)) /\
      8 * (2 * n + 2) = 16 * (n + 1) /\
      (1 <= n -> -(4 : Real) * (n : Real) < 0) := by
    intro n
    have hdim : 6 * Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) := by
      have h := Nat.choose_mul_factorial_mul_factorial (show 3 <= n + 3 by omega)
      rw [show n + 3 - 3 = n by omega, show Nat.factorial (n + 3) = (n + 3) * (n + 2) * (n + 1) * Nat.factorial n by
        simp only [Nat.factorial_succ]; ring, show Nat.factorial 3 = 6 by decide] at h
      nlinarith [Nat.factorial_pos n]
    have hdiv : Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) / 6 := by omega
    have hpos : 0 < Nat.choose (n + 3) 3 := Nat.choose_pos (by omega)
    have havg : forall trG : Fin 5 -> Real,
        (forall a b : Fin 5, trG a = trG b) ->
        Finset.sum Finset.univ trG = (Nat.choose (n + 3) 3 : Real) * ((n : Real) * ((n : Real) + 4)) ->
        Finset.sum (Finset.univ : Finset (Fin 4)) (fun i => trG i.castSucc) / (Nat.choose (n + 3) 3 : Real) =
          (4 / 5 : Real) * (n : Real) * ((n : Real) + 4) := by
      intro trG hsym hcas
      have hdim_ne : Ne (Nat.choose (n + 3) 3 : Real) 0 := (Nat.cast_pos.mpr hpos).ne'
      have h5 : Finset.sum Finset.univ trG = 5 * trG 0 := by
        have hc : Finset.sum Finset.univ trG = Finset.sum (Finset.univ : Finset (Fin 5)) (fun _ => trG 0) :=
          Finset.sum_congr rfl (fun a _ => hsym a 0)
        rw [hc, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num
      have h4 : Finset.sum (Finset.univ : Finset (Fin 4)) (fun i => trG i.castSucc) = 4 * trG 0 := by
        have hc : Finset.sum (Finset.univ : Finset (Fin 4)) (fun i => trG i.castSucc) =
            Finset.sum (Finset.univ : Finset (Fin 4)) (fun _ => trG 0) :=
          Finset.sum_congr rfl (fun i _ => hsym i.castSucc 0)
        rw [hc, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; norm_num
      rw [h4]
      have ht0 : trG 0 = ((Nat.choose (n + 3) 3 : Real) * ((n : Real) * ((n : Real) + 4))) / 5 := by linarith
      rw [ht0]; field_simp [hdim_ne]
    have htach : 1 <= n -> -(4 : Real) * (n : Real) < 0 := fun hn => by
      have hnp : (0 : Real) < (n : Real) := Nat.cast_pos.mpr (by omega); linarith
    exact And.intro hdim (And.intro hdiv (And.intro hpos (And.intro havg (And.intro (by ring) htach))))
  let castC : Matrix (Fin 4) (Fin 4) Int -> Matrix (Fin 4) (Fin 4) Complex :=
    fun A => Matrix.map A (Int.castRingHom Complex)
  let gamInt : Fin 4 -> Matrix (Fin 4) (Fin 4) Int := fun mu i j =>
    match mu.val, i.val, j.val with
    | 0, 0, 2 => 1 | 0, 1, 3 => 1 | 0, 2, 0 => 1 | 0, 3, 1 => 1
    | 1, 0, 3 => 1 | 1, 1, 2 => 1 | 1, 2, 1 => -1 | 1, 3, 0 => -1
    | 2, 0, 3 => 1 | 2, 1, 2 => -1 | 2, 2, 1 => -1 | 2, 3, 0 => 1
    | 3, 0, 2 => 1 | 3, 1, 3 => -1 | 3, 2, 0 => -1 | 3, 3, 1 => 1
    | _, _, _ => 0
  let gam5Int : Matrix (Fin 4) (Fin 4) Int := fun i j =>
    match i.val, j.val with
    | 0, 0 => 1 | 1, 1 => 1 | 2, 2 => -1 | 3, 3 => -1 | _, _ => 0
  have hcast_mul : forall A B : Matrix (Fin 4) (Fin 4) Int, castC (A * B) = castC A * castC B :=
    fun A B => (RingHom.mapMatrix (Int.castRingHom Complex)).map_mul A B
  have hcast_one : castC (1 : Matrix (Fin 4) (Fin 4) Int) = (1 : Matrix (Fin 4) (Fin 4) Complex) :=
    (RingHom.mapMatrix (Int.castRingHom Complex)).map_one
  have hcast_neg : forall A : Matrix (Fin 4) (Fin 4) Int, castC (-A) = -castC A :=
    fun A => (RingHom.mapMatrix (Int.castRingHom Complex)).map_neg A
  have hsq_int : forall mu : Fin 4, gamInt mu * gamInt mu = if mu.val = 0 \/ mu.val = 2 then 1 else -1 := by decide
  have hsq5_int : gam5Int * gam5Int = 1 := by decide
  have hfact : forall mu : Fin 4, diracGamma mu =
      HSMul.hSMul (if mu.val = 0 \/ mu.val = 2 then (1 : Complex) else Complex.I) (castC (gamInt mu)) := by
    intro mu; ext i j
    change diracGamma mu i j =
      (if mu.val = 0 \/ mu.val = 2 then (1 : Complex) else Complex.I) * ((gamInt mu i j : Int) : Complex)
    unfold diracGamma gamInt
    split <;> simp [*]
  have hfact5 : diracGamma5 = castC gam5Int := by
    ext i j
    change diracGamma5 i j = ((gam5Int i j : Int) : Complex)
    unfold diracGamma5 gam5Int
    split <;> simp
  have hsq : forall mu : Fin 4, diracGamma mu * diracGamma mu = (1 : Matrix (Fin 4) (Fin 4) Complex) := by
    intro mu
    rw [hfact mu]
    by_cases h02 : mu.val = 0 \/ mu.val = 2
    { simp only [h02, ite_true, one_smul]
      rw [<- hcast_mul, hsq_int mu]
      simp only [h02, ite_true, hcast_one] }
    { simp only [h02, ite_false]
      rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Complex.I_mul_I, <- hcast_mul, hsq_int mu]
      simp only [h02, ite_false, hcast_neg, hcast_one, neg_one_smul, neg_neg] }
  have hmat4 : Finset.sum (Finset.univ : Finset (Fin 4)) (fun mu => diracGamma mu * diracGamma mu) =
      HSMul.hSMul (4 : Complex) (1 : Matrix (Fin 4) (Fin 4) Complex) := by
    simp_rw [hsq]
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin]
    ext i j
    simp [Matrix.smul_apply]
  have hmat5 : Finset.sum (Finset.univ : Finset (Fin 4)) (fun mu => diracGamma mu * diracGamma mu) + diracGamma5 * diracGamma5 =
      HSMul.hSMul (5 : Complex) (1 : Matrix (Fin 4) (Fin 4) Complex) := by
    rw [hmat4, hfact5, <- hcast_mul, hsq5_int, hcast_one]
    ext i j
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
    ring
  have hcg : 0 < 2 * g * r34 * Real.sqrt (2 * abs m2t + 1) :=
    mul_pos (by positivity) (Real.sqrt_pos.mpr (by linarith [abs_nonneg m2t]))
  exact And.intro hall (And.intro (And.intro hmat4 hmat5)
    (And.intro (by decide) (And.intro (by norm_num) (And.intro (by norm_num) hcg))))

/-- **Fuzzy `S^3_n` `quad_over_lin` Corner Supremum Theorem (All-`n` Krein Threshold)**:
For `r1, r2 > 0`, `m1, m2 in [0, n]` with `m1 + m2 > 0`,
`(m1 w1 + m2 w2)^2 / (r1^2 m1 + r2^2 m2) <= n max(w1^2/r1^2, w2^2/r2^2, (w1+w2)^2/(r1^2+r2^2))`. -/
theorem fuzzy_s3_quad_over_lin_corner_supremum (n r1 r2 w1 w2 m1 m2 : Real)
    (hr1 : 0 < r1) (hr2 : 0 < r2) (hm10 : 0 <= m1) (hm20 : 0 <= m2) (hm1n : m1 <= n) (hm2n : m2 <= n) (hsum : 0 < m1 + m2) :
    (m1 * w1 + m2 * w2) ^ 2 / (r1 ^ 2 * m1 + r2 ^ 2 * m2) <=
      n * max (w1 ^ 2 / r1 ^ 2) (max (w2 ^ 2 / r2 ^ 2) ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) := by
  set M := max (w1 ^ 2 / r1 ^ 2) (max (w2 ^ 2 / r2 ^ 2) ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2)))
  have hM1 : w1 ^ 2 / r1 ^ 2 <= M := le_max_left _ _
  have hM2 : w2 ^ 2 / r2 ^ 2 <= M := le_trans (le_max_left _ _) (le_max_right _ _)
  have hM12 : (w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2) <= M := le_trans (le_max_right _ _) (le_max_right _ _)
  have hden : 0 < r1 ^ 2 * m1 + r2 ^ 2 * m2 := by
    cases lt_or_eq_of_le hm10 with
    | inl h1p => linarith [mul_pos (sq_pos_of_pos hr1) h1p, mul_nonneg (sq_pos_of_pos hr2).le hm20]
    | inr h1z => rw [<- h1z]; linarith [mul_pos (sq_pos_of_pos hr2) (by linarith : 0 < m2)]
  refine div_le_of_le_mul_pos hden ?_
  have hr12 : 0 < r1 ^ 2 + r2 ^ 2 := by positivity
  cases le_total m2 m1 with
  | inl h21 =>
    set a := m1 - m2
    have ha : 0 <= a := sub_nonneg.mpr h21
    have hM0 : 0 <= M := le_trans (by positivity) hM1
    have hcs : (a * w1 + m2 * (w1 + w2)) ^ 2 <= (a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2)) * (a * (w1 ^ 2 / r1 ^ 2) + m2 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) := by
      have hid : (a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2)) * (a * (w1 ^ 2 / r1 ^ 2) + m2 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) - (a * w1 + m2 * (w1 + w2)) ^ 2 =
          a * m2 * (w1 * (r1 ^ 2 + r2 ^ 2) - (w1 + w2) * r1 ^ 2) ^ 2 / (r1 ^ 2 * (r1 ^ 2 + r2 ^ 2)) := by
        field_simp [(sq_pos_of_pos hr1).ne', hr12.ne']; ring
      linarith [(by positivity : 0 <= a * m2 * (w1 * (r1 ^ 2 + r2 ^ 2) - (w1 + w2) * r1 ^ 2) ^ 2 / (r1 ^ 2 * (r1 ^ 2 + r2 ^ 2)))]
    have hmid : a * (w1 ^ 2 / r1 ^ 2) + m2 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2)) <= n * M := by
      have h1 : a * (w1 ^ 2 / r1 ^ 2) + m2 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2)) <= (a + m2) * M := by nlinarith
      rw [show a + m2 = m1 by dsimp only [a]; ring] at h1; nlinarith
    rw [show m1 * w1 + m2 * w2 = a * w1 + m2 * (w1 + w2) by dsimp only [a]; ring,
      show r1 ^ 2 * m1 + r2 ^ 2 * m2 = a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2) by dsimp only [a]; ring]
    calc (a * w1 + m2 * (w1 + w2)) ^ 2 <= (a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2)) * (a * (w1 ^ 2 / r1 ^ 2) + m2 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) := hcs
      _ <= (a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2)) * (n * M) := mul_le_mul_of_nonneg_left hmid (by linarith [show a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2) = r1 ^ 2 * m1 + r2 ^ 2 * m2 by dsimp only [a]; ring])
      _ = n * M * (a * r1 ^ 2 + m2 * (r1 ^ 2 + r2 ^ 2)) := by ring
  | inr h12 =>
    set b := m2 - m1
    have hb : 0 <= b := sub_nonneg.mpr h12
    have hM0 : 0 <= M := le_trans (by positivity) hM2
    have hcs : (b * w2 + m1 * (w1 + w2)) ^ 2 <= (b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2)) * (b * (w2 ^ 2 / r2 ^ 2) + m1 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) := by
      have hid : (b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2)) * (b * (w2 ^ 2 / r2 ^ 2) + m1 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) - (b * w2 + m1 * (w1 + w2)) ^ 2 =
          b * m1 * (w2 * (r1 ^ 2 + r2 ^ 2) - (w1 + w2) * r2 ^ 2) ^ 2 / (r2 ^ 2 * (r1 ^ 2 + r2 ^ 2)) := by
        field_simp [(sq_pos_of_pos hr2).ne', hr12.ne']; ring
      linarith [(by positivity : 0 <= b * m1 * (w2 * (r1 ^ 2 + r2 ^ 2) - (w1 + w2) * r2 ^ 2) ^ 2 / (r2 ^ 2 * (r1 ^ 2 + r2 ^ 2)))]
    have hmid : b * (w2 ^ 2 / r2 ^ 2) + m1 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2)) <= n * M := by
      have h1 : b * (w2 ^ 2 / r2 ^ 2) + m1 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2)) <= (b + m1) * M := by nlinarith
      rw [show b + m1 = m2 by dsimp only [b]; ring] at h1; nlinarith
    rw [show m1 * w1 + m2 * w2 = b * w2 + m1 * (w1 + w2) by dsimp only [b]; ring,
      show r1 ^ 2 * m1 + r2 ^ 2 * m2 = b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2) by dsimp only [b]; ring]
    calc (b * w2 + m1 * (w1 + w2)) ^ 2 <= (b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2)) * (b * (w2 ^ 2 / r2 ^ 2) + m1 * ((w1 + w2) ^ 2 / (r1 ^ 2 + r2 ^ 2))) := hcs
      _ <= (b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2)) * (n * M) := mul_le_mul_of_nonneg_left hmid (by linarith [show b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2) = r1 ^ 2 * m1 + r2 ^ 2 * m2 by dsimp only [b]; ring])
      _ = n * M * (b * r2 ^ 2 + m1 * (r1 ^ 2 + r2 ^ 2)) := by ring

/-- **Fuzzy `S^2_N` Connes Spectral Distance Step Positivity & Oblate Threshold**:
Pure noncommutative-geometry spectral step positivity on fuzzy `S^2_N` (with zero classical 4D GR formulas):
1. For `-j <= m <= j - 1`, `j(j + 1) - m(m + 1) = (j - m)(j + m + 1) > 0`, yielding strictly positive
   Connes spectral distance step `1 / sqrt(j(j + 1) - m(m + 1)) > 0`;
2. Exact equatorial reflection symmetry `j(j + 1) - (-m - 1)((-m - 1) + 1) = j(j + 1) - m(m + 1)`;
3. Oblate fuzzy-sphere threshold positivity `re^2 / (Om^2 - rp^2) > 0` for `re > 0, 0 <= rp < Om`. -/
theorem fuzzy_s2_connes_spectral_distance_positivity
    (j m re rp Om : Real) (hm1 : -j <= m) (hm2 : m <= j - 1)
    (hre : 0 < re) (hrp : 0 <= rp) (hOm : rp < Om) :
    j * (j + 1) - m * (m + 1) = (j - m) * (j + m + 1) /\
    0 < j * (j + 1) - m * (m + 1) /\
    0 < 1 / Real.sqrt (j * (j + 1) - m * (m + 1)) /\
    j * (j + 1) - (-m - 1) * ((-m - 1) + 1) = j * (j + 1) - m * (m + 1) /\
    0 < re ^ 2 / (Om ^ 2 - rp ^ 2) := by
  have hfac : j * (j + 1) - m * (m + 1) = (j - m) * (j + m + 1) := by ring
  have hstep : 0 < j * (j + 1) - m * (m + 1) := by
    rw [hfac]; exact mul_pos (by linarith) (by linarith)
  have hinv : 0 < 1 / Real.sqrt (j * (j + 1) - m * (m + 1)) :=
    one_div_pos.mpr (Real.sqrt_pos.mpr hstep)
  have hsym : j * (j + 1) - (-m - 1) * ((-m - 1) + 1) = j * (j + 1) - m * (m + 1) := by ring
  have hmcrit : 0 < re ^ 2 / (Om ^ 2 - rp ^ 2) := div_pos (sq_pos_of_pos hre) (by nlinarith)
  exact And.intro hfac (And.intro hstep (And.intro hinv (And.intro hsym hmcrit)))

/-! ## Part V: `Spin(4)` Fuzzy `S^3` Coherent-State Symbol, Antipodal Blindness & Global `C^inf` Diffeomorphism -/

/-- **Canonical `C^inf` Smoothness of Finite-Dimensional Berezin Symbols**:
For any finite dimension `d`, matrix `A`, and `C^inf` coherent-state family `psi`, the Berezin
symbol `berezinSymbol A psi` is `ContDiff Real Top.top`. -/
theorem berezin_symbol_c_infinity_smoothness {d : Nat}
    (A : Matrix (Fin d) (Fin d) Complex) (psi : (Fin 4 -> Real) -> (Fin d -> Complex))
    (hpsi : forall i : Fin d, ContDiff Real Top.top (fun x => psi x i)) :
    ContDiff Real Top.top (berezinSymbol A psi) := by
  unfold berezinSymbol
  exact Complex.reCLM.contDiff.comp (ContDiff.sum (fun i _ => ContDiff.sum (fun j _ =>
    ((Complex.conjCLE.contDiff.comp (hpsi i)).mul contDiff_const).mul (hpsi j))))

/-- **`Spin(4)` Fuzzy-`S^3` Coherent Spinor Exact Coordinate Symbol, Equator Localization & Overlap Decay**:
Proves `C^inf` smoothness of `spin4Spinor`, exact normalization, exact coordinate symbol
`sigma(Gamma_mu)(x) = x_mu`, equator localization `sigma(Gamma_5)(x) = 0`, exponential `n`-level
overlap decay `<= ((1 + x.y)/2)^n < 1` (`x != y`), and exact `O(1/n)` star-product error identity. -/
theorem spin4_fuzzy_s3_coherent_state_exact_symbol_and_overlap_decay :
    (forall i : Fin 4, ContDiff Real Top.top (fun x : Fin 4 -> Real => spin4Spinor x i)) /\
    (forall x : Fin 4 -> Real, Finset.sum Finset.univ (fun mu : Fin 4 => x mu ^ 2) = 1 ->
      Finset.sum Finset.univ (fun i : Fin 4 => Complex.normSq (spin4Spinor x i)) = 1 /\
      (forall mu : Fin 4, berezinSymbol (diracGamma mu) spin4Spinor x = x mu) /\
      berezinSymbol diracGamma5 spin4Spinor x = 0) /\
    (forall (x y : Fin 4 -> Real) (n : Nat),
      Finset.sum Finset.univ (fun mu : Fin 4 => x mu ^ 2) = 1 ->
      Finset.sum Finset.univ (fun mu : Fin 4 => y mu ^ 2) = 1 ->
      Complex.normSq (Finset.sum Finset.univ (fun i : Fin 4 => star (spin4Spinor x i) * spin4Spinor y i)) ^ n <=
        ((1 + Finset.sum Finset.univ (fun mu : Fin 4 => x mu * y mu)) / 2) ^ n /\
      (Ne x y -> 1 <= n -> Complex.normSq (Finset.sum Finset.univ (fun i : Fin 4 => star (spin4Spinor x i) * spin4Spinor y i)) ^ n < 1)) /\
    (forall (n : Nat) (a b c : Real), 1 <= n ->
      abs ((((n : Real) - 1) / (n : Real)) * (a * b) + c / (n : Real) - a * b) = abs (c - a * b) / (n : Real)) := by
  have hrt2_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hrt2_ne : Ne (Real.sqrt 2) 0 := (Real.sqrt_pos.mpr (by norm_num)).ne'
  have hinv2 : (1 / Real.sqrt 2 : Real) * (1 / Real.sqrt 2 : Real) = (1 / 2 : Real) := by
    rw [<- sq, div_pow, one_pow, hrt2_sq]
  have hsmooth : forall i : Fin 4, ContDiff Real Top.top (fun x : Fin 4 -> Real => spin4Spinor x i) := fun i => by
    fin_cases i
    { exact contDiff_const.mul ((Complex.ofRealCLM.contDiff.comp (contDiff_apply Real (fun _ : Fin 4 => Real) (0 : Fin 4))).add
        (contDiff_const.mul (Complex.ofRealCLM.contDiff.comp (contDiff_apply Real (fun _ : Fin 4 => Real) (3 : Fin 4))))) }
    { exact contDiff_const.mul (((Complex.ofRealCLM.contDiff.comp (contDiff_apply Real (fun _ : Fin 4 => Real) (2 : Fin 4))).neg).add
        (contDiff_const.mul (Complex.ofRealCLM.contDiff.comp (contDiff_apply Real (fun _ : Fin 4 => Real) (1 : Fin 4))))) }
    { exact contDiff_const }
    { exact contDiff_const }
  refine And.intro hsmooth (And.intro ?_ (And.intro ?_ ?_))
  { intro x hx; rw [Fin.sum_univ_four] at hx
    have hnorm : Finset.sum Finset.univ (fun i : Fin 4 => Complex.normSq (spin4Spinor x i)) = 1 := by
      rw [Fin.sum_univ_four, spin4Spinor_0, spin4Spinor_1, spin4Spinor_2, spin4Spinor_3]
      simp only [Complex.normSq_apply, Complex.mul_re, Complex.mul_im, Complex.add_re, Complex.add_im,
        Complex.neg_re, Complex.neg_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im,
        Complex.zero_re, Complex.zero_im]
      nlinarith [hinv2, hx]
    have hsym : forall mu : Fin 4, berezinSymbol (diracGamma mu) spin4Spinor x = x mu := fun mu => by
      fin_cases mu
      { change berezinSymbol (diracGamma 0) spin4Spinor x = x 0; rw [berezin_spin4_expand]
        change (star (spin4Spinor x 0) * 0 * spin4Spinor x 0 + star (spin4Spinor x 0) * 0 * spin4Spinor x 1 +
          star (spin4Spinor x 0) * 1 * spin4Spinor x 2 + star (spin4Spinor x 1) * 0 * spin4Spinor x 0 +
          star (spin4Spinor x 1) * 0 * spin4Spinor x 1 + star (spin4Spinor x 1) * 0 * spin4Spinor x 2 +
          star (spin4Spinor x 2) * 1 * spin4Spinor x 0 + star (spin4Spinor x 2) * 0 * spin4Spinor x 1 +
          star (spin4Spinor x 2) * 0 * spin4Spinor x 2).re = x 0
        rw [spin4Spinor_0, spin4Spinor_2]
        simp only [mul_zero, zero_mul, mul_one, add_zero, zero_add, Complex.star_def, Complex.add_re, Complex.mul_re,
          Complex.mul_im, Complex.add_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
        field_simp [hrt2_ne]; rw [hrt2_sq]; ring }
      { change berezinSymbol (diracGamma 1) spin4Spinor x = x 1; rw [berezin_spin4_expand]
        change (star (spin4Spinor x 0) * 0 * spin4Spinor x 0 + star (spin4Spinor x 0) * 0 * spin4Spinor x 1 +
          star (spin4Spinor x 0) * 0 * spin4Spinor x 2 + star (spin4Spinor x 1) * 0 * spin4Spinor x 0 +
          star (spin4Spinor x 1) * 0 * spin4Spinor x 1 + star (spin4Spinor x 1) * Complex.I * spin4Spinor x 2 +
          star (spin4Spinor x 2) * 0 * spin4Spinor x 0 + star (spin4Spinor x 2) * (-Complex.I) * spin4Spinor x 1 +
          star (spin4Spinor x 2) * 0 * spin4Spinor x 2).re = x 1
        rw [spin4Spinor_1, spin4Spinor_2]
        simp only [mul_zero, zero_mul, add_zero, zero_add, Complex.star_def, Complex.add_re, Complex.mul_re,
          Complex.mul_im, Complex.add_im, Complex.neg_re, Complex.neg_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
        field_simp [hrt2_ne]; rw [hrt2_sq]; ring }
      { change berezinSymbol (diracGamma 2) spin4Spinor x = x 2; rw [berezin_spin4_expand]
        change (star (spin4Spinor x 0) * 0 * spin4Spinor x 0 + star (spin4Spinor x 0) * 0 * spin4Spinor x 1 +
          star (spin4Spinor x 0) * 0 * spin4Spinor x 2 + star (spin4Spinor x 1) * 0 * spin4Spinor x 0 +
          star (spin4Spinor x 1) * 0 * spin4Spinor x 1 + star (spin4Spinor x 1) * (-1) * spin4Spinor x 2 +
          star (spin4Spinor x 2) * 0 * spin4Spinor x 0 + star (spin4Spinor x 2) * (-1) * spin4Spinor x 1 +
          star (spin4Spinor x 2) * 0 * spin4Spinor x 2).re = x 2
        rw [spin4Spinor_1, spin4Spinor_2]
        simp only [mul_zero, zero_mul, mul_neg, mul_one, add_zero, zero_add, Complex.star_def, Complex.add_re, Complex.mul_re,
          Complex.mul_im, Complex.add_im, Complex.neg_re, Complex.neg_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
        field_simp [hrt2_ne]; rw [hrt2_sq]; ring }
      { change berezinSymbol (diracGamma 3) spin4Spinor x = x 3; rw [berezin_spin4_expand]
        change (star (spin4Spinor x 0) * 0 * spin4Spinor x 0 + star (spin4Spinor x 0) * 0 * spin4Spinor x 1 +
          star (spin4Spinor x 0) * Complex.I * spin4Spinor x 2 + star (spin4Spinor x 1) * 0 * spin4Spinor x 0 +
          star (spin4Spinor x 1) * 0 * spin4Spinor x 1 + star (spin4Spinor x 1) * 0 * spin4Spinor x 2 +
          star (spin4Spinor x 2) * (-Complex.I) * spin4Spinor x 0 + star (spin4Spinor x 2) * 0 * spin4Spinor x 1 +
          star (spin4Spinor x 2) * 0 * spin4Spinor x 2).re = x 3
        rw [spin4Spinor_0, spin4Spinor_2]
        simp only [mul_zero, zero_mul, add_zero, zero_add, Complex.star_def, Complex.add_re, Complex.mul_re,
          Complex.mul_im, Complex.add_im, Complex.neg_re, Complex.neg_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
        field_simp [hrt2_ne]; rw [hrt2_sq]; ring }
    have hsym5 : berezinSymbol diracGamma5 spin4Spinor x = 0 := by
      rw [berezin_spin4_expand]
      change (star (spin4Spinor x 0) * 1 * spin4Spinor x 0 + star (spin4Spinor x 0) * 0 * spin4Spinor x 1 +
        star (spin4Spinor x 0) * 0 * spin4Spinor x 2 + star (spin4Spinor x 1) * 0 * spin4Spinor x 0 +
        star (spin4Spinor x 1) * 1 * spin4Spinor x 1 + star (spin4Spinor x 1) * 0 * spin4Spinor x 2 +
        star (spin4Spinor x 2) * 0 * spin4Spinor x 0 + star (spin4Spinor x 2) * 0 * spin4Spinor x 1 +
        star (spin4Spinor x 2) * (-1) * spin4Spinor x 2).re = 0
      rw [spin4Spinor_0, spin4Spinor_1, spin4Spinor_2]
      simp only [mul_zero, zero_mul, mul_neg, mul_one, add_zero, zero_add, Complex.star_def, Complex.add_re, Complex.mul_re,
        Complex.mul_im, Complex.add_im, Complex.neg_re, Complex.neg_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
      nlinarith [hinv2, hx]
    exact And.intro hnorm (And.intro hsym hsym5) }
  { intro x y n hx hy; rw [Fin.sum_univ_four] at hx hy
    have hbase : Complex.normSq (Finset.sum Finset.univ (fun i : Fin 4 => star (spin4Spinor x i) * spin4Spinor y i)) <=
        (1 + Finset.sum Finset.univ (fun mu : Fin 4 => x mu * y mu)) / 2 := by
      set z : Complex := Finset.sum Finset.univ (fun i : Fin 4 => star (spin4Spinor x i) * spin4Spinor y i)
      have hzre : z.re = (1 + (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3)) / 2 := by
        dsimp only [z]; rw [Fin.sum_univ_four, spin4Spinor_0, spin4Spinor_1, spin4Spinor_2, spin4Spinor_3, spin4Spinor_0, spin4Spinor_1, spin4Spinor_2, spin4Spinor_3]
        simp only [star_zero, zero_mul, add_zero, Complex.star_def, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
          Complex.neg_re, Complex.neg_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
        field_simp [hrt2_ne]; rw [hrt2_sq]; ring
      have hzim : z.im = (x 0 * y 3 - x 3 * y 0 + x 1 * y 2 - x 2 * y 1) / 2 := by
        dsimp only [z]; rw [Fin.sum_univ_four, spin4Spinor_0, spin4Spinor_1, spin4Spinor_2, spin4Spinor_3, spin4Spinor_0, spin4Spinor_1, spin4Spinor_2, spin4Spinor_3]
        simp only [star_zero, zero_mul, add_zero, Complex.star_def, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
          Complex.neg_re, Complex.neg_im, Complex.conj_re, Complex.conj_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
        field_simp [hrt2_ne]; rw [hrt2_sq]; ring
      have hqid : (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3) ^ 2 + (x 0 * y 3 - x 3 * y 0 + x 1 * y 2 - x 2 * y 1) ^ 2 +
          (x 0 * y 1 - x 1 * y 0 + x 2 * y 3 - x 3 * y 2) ^ 2 + (x 0 * y 2 - x 2 * y 0 + x 3 * y 1 - x 1 * y 3) ^ 2 =
          (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) * (y 0 ^ 2 + y 1 ^ 2 + y 2 ^ 2 + y 3 ^ 2) := by ring
      have hqle : (x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3) ^ 2 + (x 0 * y 3 - x 3 * y 0 + x 1 * y 2 - x 2 * y 1) ^ 2 <= 1 := by
        nlinarith [hqid, hx, hy, sq_nonneg (x 0 * y 1 - x 1 * y 0 + x 2 * y 3 - x 3 * y 2), sq_nonneg (x 0 * y 2 - x 2 * y 0 + x 3 * y 1 - x 1 * y 3)]
      change Complex.normSq z <= (1 + Finset.sum Finset.univ (fun mu : Fin 4 => x mu * y mu)) / 2
      rw [Complex.normSq_apply, hzre, hzim, Fin.sum_univ_four]; nlinarith [hqle]
    have hpow := pow_le_pow_nonneg (Complex.normSq_nonneg _) hbase n
    refine And.intro hpow (fun hne hn => ?_)
    have hdot_lt : Finset.sum Finset.univ (fun mu : Fin 4 => x mu * y mu) < 1 := by
      have hex : Exists fun mu : Fin 4 => Ne (x mu) (y mu) := by by_contra h; push Not at h; exact hne (funext h)
      cases hex with | intro m0 hm0 =>
      have hdp : 0 < Finset.sum Finset.univ (fun mu : Fin 4 => (x mu - y mu) ^ 2) :=
        lt_of_lt_of_le (sq_pos_of_ne_zero (sub_ne_zero.mpr hm0))
          (Finset.single_le_sum (f := fun mu : Fin 4 => (x mu - y mu) ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ m0))
      rw [Fin.sum_univ_four] at hdp; rw [Fin.sum_univ_four]; nlinarith [hx, hy, hdp]
    exact lt_of_le_of_lt hpow (lt_of_le_of_lt (pow_le_pow_of_le_one (le_trans (Complex.normSq_nonneg _) hbase) (by linarith) hn) (by simpa using (by linarith : (1 + Finset.sum Finset.univ (fun mu : Fin 4 => x mu * y mu)) / 2 < 1))) }
  { intro n a b c hn
    have hnp : (0 : Real) < (n : Real) := Nat.cast_pos.mpr hn
    rw [show (((n : Real) - 1) / (n : Real)) * (a * b) + c / (n : Real) - a * b = (c - a * b) / (n : Real) by field_simp [hnp.ne']; ring,
      abs_div, abs_of_pos hnp] }

/-- **Single-Irrep Antipodal `Z_2`-Blindness No-Go**:
If `psi(-x) = s * psi(x)` with `s in {+1, -1}`, then `berezinSymbol A psi (-x) = berezinSymbol A psi x`
for every matrix `A`, resolving only `RP^3 = S^3 / Z_2`. -/
theorem single_irrep_antipodal_blindness_nogo {d : Nat}
    (A : Matrix (Fin d) (Fin d) Complex) (psi : (Fin 4 -> Real) -> (Fin d -> Complex))
    (s : Real) (hs : s = 1 \/ s = -1) (hPar : forall x i, psi (-x) i = (s : Complex) * psi x i) (x : Fin 4 -> Real) :
    berezinSymbol A psi (-x) = berezinSymbol A psi x := by
  unfold berezinSymbol
  have hs2 : (s : Complex) * (s : Complex) = 1 := by rcases hs with rfl | rfl <;> norm_num
  have hterm : forall i j : Fin d, star (psi (-x) i) * A i j * psi (-x) j = star (psi x i) * A i j * psi x j := fun i j => by
    rw [hPar x i, hPar x j, star_mul, Complex.star_def, Complex.conj_ofReal]
    calc (star (psi x i) * (s : Complex)) * A i j * ((s : Complex) * psi x j)
        = ((s : Complex) * (s : Complex)) * (star (psi x i) * A i j * psi x j) := by ring
      _ = star (psi x i) * A i j * psi x j := by rw [hs2, one_mul]
  simp_rw [hterm]

/-- **Set-Bijection Metric-Pullback Isometry & Radial Collar Untwisting (`Equiv`)**:
1. Pulling back a metric on `Y` along any set bijection `Phi : Equiv X Y` equips `X` with the
   induced metric making `Phi` a bijective isometry preserving all open metric balls;
2. On `S x {r : Real // r0 <= r}`, the set bijection `U(u, r) = (phi.symm u, r)` preserves every
   radial slice and cancels `phi : Equiv S S` identically on `S x {r0}`. -/
theorem metric_pullback_isometry_and_collar_untwisting
    {X Y S : Type*} [MetricSpace Y] (Phi : Equiv X Y) (phi : Equiv S S) (r0 : Real) :
    (letI : MetricSpace X := MetricSpace.induced Phi Phi.injective inferInstance
     Isometry Phi /\ Function.Bijective Phi /\
     (forall (x : X) (r : Real), Set.image Phi (Metric.ball x r) = Metric.ball (Phi x) r)) /\
    (let R := { r : Real // r0 <= r }
     let U : Equiv (Prod S R) (Prod S R) :=
       { toFun := fun p => Prod.mk (phi.symm p.1) p.2
         invFun := fun p => Prod.mk (phi p.1) p.2
         left_inv := fun p => by ext <;> simp
         right_inv := fun p => by ext <;> simp }
     (forall p : Prod S R, (U p).2 = p.2) /\
     (forall u : S, U (Prod.mk (phi u) (Subtype.mk r0 le_rfl)) = Prod.mk u (Subtype.mk r0 le_rfl))) := by
  constructor
  { let _ : MetricSpace X := MetricSpace.induced Phi Phi.injective inferInstance
    have hisom : Isometry Phi := by rw [isometry_iff_dist_eq]; intro _ _; rfl
    refine And.intro hisom (And.intro Phi.bijective (fun x r => ?_))
    ext y; constructor
    { intro hy; cases hy with | intro z hz => rw [<- hz.2]; simpa [Metric.mem_ball, hisom.dist_eq] using hz.1 }
    { intro hy; refine Exists.intro (Phi.symm y) (And.intro ?_ (Phi.apply_symm_apply y))
      have hd : dist (Phi.symm y) x = dist y (Phi x) := by simpa [Phi.apply_symm_apply] using (hisom.dist_eq (Phi.symm y) x).symm
      simpa [Metric.mem_ball, hd] using hy } }
  { intro R U; exact And.intro (fun _ => rfl) (fun u => by ext <;> simp [U]) }

/-- **Inductive Nested-Ball Exhaustion Gluing & Nested-Interior Homeomorphism Pasting**:
1. Compatible bijections `Psi n : Equiv (B n) (T n)` on an increasing cover uniquely glue to a
   global bijection `Phi : Equiv M Y`;
2. Under strictly nested interiors `B n subset interior (B (n+1))` and `T n subset interior (T (n+1))`,
   local homeomorphisms `Psi n` paste to a genuine global homeomorphism (`Continuous Phi /\ Continuous Phi.symm`). -/
theorem inductive_exhaustion_global_bijection_and_homeomorphism
    {M Y : Type*} [TopologicalSpace M] [TopologicalSpace Y]
    (B : Nat -> Set M) (T : Nat -> Set Y)
    (hB_int : forall n, Set.Subset (B n) (interior (B (n + 1))))
    (hT_int : forall n, Set.Subset (T n) (interior (T (n + 1))))
    (hB_cov : forall x : M, Exists fun n => Membership.mem (B n) x)
    (hT_cov : forall y : Y, Exists fun n => Membership.mem (T n) y)
    (Psi : forall n, Equiv (B n) (T n))
    (hcompat : forall n (x : M) (hx : Membership.mem (B n) x),
      (Psi (n + 1) (Subtype.mk x (interior_subset (hB_int n hx))) : Y) = (Psi n (Subtype.mk x hx) : Y)) :
    (ExistsUnique fun Phi : Equiv M Y => forall n (x : M) (hx : Membership.mem (B n) x), Phi x = (Psi n (Subtype.mk x hx) : Y)) /\
    ((forall n, Continuous (Psi n) /\ Continuous (Psi n).symm) ->
      forall Phi : Equiv M Y, (forall n (x : M) (hx : Membership.mem (B n) x), Phi x = (Psi n (Subtype.mk x hx) : Y)) ->
        Continuous Phi /\ Continuous Phi.symm) := by
  have hBm : forall {m n : Nat}, m <= n -> Set.Subset (B m) (B n) := fun hmn => by
    induction hmn with | refl => exact Set.Subset.rfl | step _ ih => exact Set.Subset.trans ih (Set.Subset.trans (hB_int _) interior_subset)
  have hcl : forall {m n : Nat} (hmn : m <= n) (x : M) (hx : Membership.mem (B m) x),
      (Psi n (Subtype.mk x (hBm hmn hx)) : Y) = (Psi m (Subtype.mk x hx) : Y) := by
    intro m n hmn x hx; induction hmn with | refl => rfl | @step k hmk ih => exact (hcompat k x (hBm hmk hx)).trans ih
  have hca : forall {m n : Nat} (x : M) (hm : Membership.mem (B m) x) (hn : Membership.mem (B n) x),
      (Psi m (Subtype.mk x hm) : Y) = (Psi n (Subtype.mk x hn) : Y) := fun {m n} x hm hn => by
    cases le_total m n with | inl h => exact (hcl h x hm).symm | inr h => exact hcl h x hn
  have hci : forall {m n : Nat} (y : Y) (hm : Membership.mem (T m) y) (hn : Membership.mem (T n) y),
      ((Psi m).symm (Subtype.mk y hm) : M) = ((Psi n).symm (Subtype.mk y hn) : M) := by
    intro m n y hm hn; set k := max m n
    have him : (Psi k (Subtype.mk ((Psi m).symm (Subtype.mk y hm) : M) (hBm (le_max_left m n) ((Psi m).symm (Subtype.mk y hm)).2)) : Y) = y := by
      rw [hcl (le_max_left m n)]; exact congrArg Subtype.val ((Psi m).apply_symm_apply (Subtype.mk y hm))
    have hin : (Psi k (Subtype.mk ((Psi n).symm (Subtype.mk y hn) : M) (hBm (le_max_right m n) ((Psi n).symm (Subtype.mk y hn)).2)) : Y) = y := by
      rw [hcl (le_max_right m n)]; exact congrArg Subtype.val ((Psi n).apply_symm_apply (Subtype.mk y hn))
    exact congrArg Subtype.val ((Psi k).injective (Subtype.ext (him.trans hin.symm)))
  let toF : M -> Y := fun x => (Psi (Classical.choose (hB_cov x)) (Subtype.mk x (Classical.choose_spec (hB_cov x))) : Y)
  let invF : Y -> M := fun y => ((Psi (Classical.choose (hT_cov y))).symm (Subtype.mk y (Classical.choose_spec (hT_cov y))) : M)
  have hto : forall n (x : M) (hx : Membership.mem (B n) x), toF x = (Psi n (Subtype.mk x hx) : Y) :=
    fun _ x hx => hca x (Classical.choose_spec (hB_cov x)) hx
  have hinv : forall n (y : Y) (hy : Membership.mem (T n) y), invF y = ((Psi n).symm (Subtype.mk y hy) : M) :=
    fun _ y hy => hci y (Classical.choose_spec (hT_cov y)) hy
  let Phi : Equiv M Y :=
    { toFun := toF, invFun := invF
      left_inv := fun x => by
        cases hB_cov x with | intro n hx =>
        have hy : Membership.mem (T n) (toF x) := by rw [hto n x hx]; exact (Psi n (Subtype.mk x hx)).2
        rw [hinv n (toF x) hy, show (Subtype.mk (toF x) hy : T n) = Psi n (Subtype.mk x hx) from Subtype.ext (hto n x hx)]
        exact congrArg Subtype.val ((Psi n).symm_apply_apply (Subtype.mk x hx))
      right_inv := fun y => by
        cases hT_cov y with | intro n hy =>
        have hx : Membership.mem (B n) (invF y) := by rw [hinv n y hy]; exact ((Psi n).symm (Subtype.mk y hy)).2
        rw [hto n (invF y) hx, show (Subtype.mk (invF y) hx : B n) = (Psi n).symm (Subtype.mk y hy) from Subtype.ext (hinv n y hy)]
        exact congrArg Subtype.val ((Psi n).apply_symm_apply (Subtype.mk y hy)) }
  constructor
  { refine Exists.intro Phi (And.intro hto (fun Phi' hPhi' => ?_))
    ext x; cases hB_cov x with | intro n hx => rw [hPhi' n x hx]; exact (hto n x hx).symm }
  { intro hCont Phi' hPhi'
    constructor
    { rw [continuous_iff_continuousAt]; intro x
      cases hB_cov x with | intro n hx =>
      have hxint := hB_int n hx
      have hcw : ContinuousWithinAt Phi' (B (n + 1)) x := by
        have hcomp : Continuous (fun z : B (n + 1) => ((Psi (n + 1) z : T (n + 1)) : Y)) := continuous_subtype_val.comp (hCont (n + 1)).1
        rw [continuousWithinAt_iff_continuousAt_domRestrict Phi' (interior_subset hxint)]
        rw [show Set.domRestrict (B (n + 1)) Phi' = fun z : B (n + 1) => ((Psi (n + 1) z : T (n + 1)) : Y) from funext (fun z => hPhi' (n + 1) z.1 z.2)]
        exact hcomp.continuousAt
      exact hcw.continuousAt (mem_interior_iff_mem_nhds.mp hxint) }
    { rw [continuous_iff_continuousAt]; intro y
      cases hT_cov y with | intro n hy =>
      have hyint := hT_int n hy
      have hinv' : forall z : T (n + 1), Phi'.symm z.1 = ((Psi (n + 1)).symm z : M) := fun z => by
        have himg : Phi' ((Psi (n + 1)).symm z : M) = z.1 := by
          rw [hPhi' (n + 1) _ ((Psi (n + 1)).symm z).2]; exact congrArg Subtype.val ((Psi (n + 1)).apply_symm_apply z)
        simpa using (congrArg Phi'.symm himg).symm
      have hcw : ContinuousWithinAt Phi'.symm (T (n + 1)) y := by
        have hcomp : Continuous (fun z : T (n + 1) => (((Psi (n + 1)).symm z : B (n + 1)) : M)) := continuous_subtype_val.comp (hCont (n + 1)).2
        rw [continuousWithinAt_iff_continuousAt_domRestrict Phi'.symm (interior_subset hyint)]
        rw [show Set.domRestrict (T (n + 1)) Phi'.symm = fun z : T (n + 1) => (((Psi (n + 1)).symm z : B (n + 1)) : M) from funext hinv']
        exact hcomp.continuousAt
      exact hcw.continuousAt (mem_interior_iff_mem_nhds.mp hyint) } }

/-- **Berezin Radial-Foliation Global `C^inf` Diffeomorphism on `R^4_std`**:
For any `C^inf` contraction perturbation `h` (`LipschitzWith L h`, `L < 1`) on `EuclideanSpace Real (Fin 4)`,
`F(x) = x + h(x)` is a bi-Lipschitz global `C^inf` diffeomorphism (`ContDiff Real Top.top Phi` and
`ContDiff Real Top.top Phi.symm`, proved via Banach's fixed-point theorem and Mathlib4's `ContDiff`
inverse function theorem) producing a compatible nested-interior `D^4` ball exhaustion on `R^4_std`,
contrasted against radial folding `r |-> r - 3 sin r` when `L < 1` fails. -/
theorem berezin_radial_foliation_global_cinf_diffeomorphism
    (h : EuclideanSpace Real (Fin 4) -> EuclideanSpace Real (Fin 4))
    (L : NNReal) (hL : L < 1) (hSmooth : ContDiff Real Top.top h) (hLip : LipschitzWith L h) :
    let E := EuclideanSpace Real (Fin 4)
    let F : E -> E := fun x => x + h x
    ContDiff Real Top.top F /\
    (forall x y : E, (1 - (L : Real)) * dist x y <= dist (F x) (F y) /\ dist (F x) (F y) <= (1 + (L : Real)) * dist x y) /\
    (Exists fun Phi : Equiv E E => (forall x, Phi x = F x) /\
      Continuous Phi /\ Continuous Phi.symm /\
      ContDiff Real Top.top Phi /\ ContDiff Real Top.top Phi.symm /\
      (let T : Nat -> Set E := fun n => Metric.closedBall 0 ((n : Real) + 1)
       let B : Nat -> Set E := fun n => Set.preimage Phi (T n)
       (forall n, Set.Subset (B n) (interior (B (n + 1)))) /\
       (forall n, Set.Subset (T n) (interior (T (n + 1)))) /\
       (forall x : E, Exists fun n => Membership.mem (B n) x) /\
       (forall y : E, Exists fun n => Membership.mem (T n) y))) /\
    Not (Function.Injective (fun r : Real => r - 3 * Real.sin r)) := by
  intro E F
  have hFs : ContDiff Real Top.top F := contDiff_id.add hSmooth
  have hLr : (L : Real) < 1 := by exact_mod_cast hL
  have h1mL : 0 < 1 - (L : Real) := by linarith
  have hbilip : forall x y : E, (1 - (L : Real)) * dist x y <= dist (F x) (F y) /\ dist (F x) (F y) <= (1 + (L : Real)) * dist x y := fun x y => by
    have hnh : norm (h x - h y) <= (L : Real) * norm (x - y) := by simpa [dist_eq_norm] using hLip.dist_le_mul x y
    have hFd : F x - F y = (x - y) + (h x - h y) := by dsimp only [F]; abel
    rw [dist_eq_norm, dist_eq_norm, hFd]
    have ht1 := norm_sub_norm_le (x - y) (-(h x - h y)); rw [norm_neg, sub_neg_eq_add] at ht1
    exact And.intro (by linarith) (by linarith [norm_add_le (x - y) (h x - h y)])
  have hcontr : forall y : E, ContractingWith L (fun x : E => y - h x) := fun y =>
    And.intro hL (lipschitzWith_iff_dist_le_mul.mpr (fun x1 x2 => by
      rw [dist_eq_norm, show (y - h x1) - (y - h x2) = -(h x1 - h x2) by abel, norm_neg, <- dist_eq_norm]; exact hLip.dist_le_mul x1 x2))
  let invF : E -> E := fun y => (hcontr y).fixedPoint (fun x : E => y - h x)
  have hright : forall y : E, F (invF y) = y := fun y => by
    have hfp : y - h (invF y) = invF y := (hcontr y).fixedPoint_isFixedPt
    calc F (invF y) = invF y + h (invF y) := rfl
      _ = (y - h (invF y)) + h (invF y) := congrArg (fun z : E => z + h (invF y)) hfp.symm
      _ = y := sub_add_cancel y (h (invF y))
  have hleft : forall x : E, invF (F x) = x := fun x =>
    ((hcontr (F x)).fixedPoint_unique (by dsimp only [F]; exact add_sub_cancel_right x (h x))).symm
  let Phi : Equiv E E := { toFun := F, invFun := invF, left_inv := hleft, right_inv := hright }
  have hPhi_c : Continuous Phi := hFs.continuous
  have hPhi_ic : Continuous Phi.symm := by
    rw [Metric.continuous_iff]; intro y eps heps
    refine Exists.intro (eps * (1 - (L : Real))) (And.intro (mul_pos heps h1mL) (fun z hz => ?_))
    have hlo := (hbilip (Phi.symm z) (Phi.symm y)).1
    rw [show F (Phi.symm z) = z from hright z, show F (Phi.symm y) = y from hright y] at hlo
    have hle : dist (Phi.symm z) (Phi.symm y) <= (1 / (1 - (L : Real))) * dist z y := by
      have hm := mul_le_mul_of_nonneg_left hlo (div_pos one_pos h1mL).le
      have hc : 1 / (1 - (L : Real)) * ((1 - (L : Real)) * dist (Phi.symm z) (Phi.symm y)) = dist (Phi.symm z) (Phi.symm y) := by field_simp [h1mL.ne']
      linarith
    have hlt : (1 / (1 - (L : Real))) * dist z y < eps := by
      have hm := mul_lt_mul_of_pos_left hz (div_pos one_pos h1mL)
      have hc : 1 / (1 - (L : Real)) * (eps * (1 - (L : Real))) = eps := by field_simp [h1mL.ne']
      linarith
    exact lt_of_le_of_lt hle hlt
  have hPhi_is : ContDiff Real Top.top Phi.symm := by
    rw [contDiff_iff_contDiffAt]
    intro y
    set a : E := Phi.symm y
    have hFa : F a = y := hright y
    have hF_at : ContDiffAt Real Top.top F a := hFs.contDiffAt
    have hF_diff : DifferentiableAt Real F a := (hFs.differentiable (by simp)).differentiableAt
    let dF : ContinuousLinearMap (RingHom.id Real) E E := fderiv Real F a
    have hdF : HasFDerivAt F dF a := hF_diff.hasFDerivAt
    have hdF_lb : forall v : E, (1 - (L : Real)) * norm v <= norm (dF v) := by
      intro v
      have hcurve : HasDerivAt (fun t : Real => a + HSMul.hSMul t v) v 0 := by
        simpa [one_smul] using ((hasDerivAt_id (0 : Real)).smul_const v).const_add a
      have hdF0 : HasFDerivAt F dF (a + HSMul.hSMul (0 : Real) v) := by
        simpa using hdF
      have hcomp : HasDerivAt (fun t : Real => F (a + HSMul.hSMul t v)) (dF v) 0 := by
        change HasDerivAt (Function.comp F (fun t : Real => a + HSMul.hSMul t v)) (dF v) 0
        exact hdF0.comp_hasDerivAt (0 : Real) hcurve
      have htend : Tendsto (fun t : Real => norm (HSMul.hSMul (Inv.inv t) (F (a + HSMul.hSMul t v) - F a)))
          (nhdsWithin 0 (Set.Ioi 0)) (nhds (norm (dF v))) := by
        have hsub : Set.Subset (Set.Ioi (0 : Real)) (Set.compl ({(0 : Real)} : Set Real)) :=
          fun _ ht => ne_of_gt ht
        have hs := (hasDerivAt_iff_tendsto_slope_zero.mp hcomp).mono_left (nhdsWithin_mono (0 : Real) hsub)
        simpa [sub_zero] using hs.norm
      have hev : Filter.Eventually (fun t : Real => (1 - (L : Real)) * norm v <=
          norm (HSMul.hSMul (Inv.inv t) (F (a + HSMul.hSMul t v) - F a))) (nhdsWithin 0 (Set.Ioi 0)) := by
        filter_upwards [self_mem_nhdsWithin] with t ht
        have htpos : 0 < t := ht
        have hlo := (hbilip (a + HSMul.hSMul t v) a).1
        rw [dist_eq_norm, dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs, abs_of_pos htpos] at hlo
        rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr htpos)]
        have hm := mul_le_mul_of_nonneg_left hlo (inv_pos.mpr htpos).le
        have hrew : Inv.inv t * ((1 - (L : Real)) * (t * norm v)) = (1 - (L : Real)) * norm v := by
          field_simp [htpos.ne']
        linarith
      exact ge_of_tendsto htend hev
    have hdF_inj : Function.Injective dF.toLinearMap := by
      intro v1 v2 hveq
      have h0 : dF (v1 - v2) = 0 := by
        change dF.toLinearMap (v1 - v2) = 0
        rw [map_sub, hveq, sub_self]
      have hlb := hdF_lb (v1 - v2)
      rw [h0, norm_zero] at hlb
      have hnv : norm (v1 - v2) = 0 := by nlinarith [norm_nonneg (v1 - v2)]
      exact sub_eq_zero.mp (norm_eq_zero.mp hnv)
    have hdF_bij : Function.Bijective dF.toLinearMap :=
      And.intro hdF_inj (LinearMap.injective_iff_surjective.mp hdF_inj)
    let dfCle : ContinuousLinearEquiv (RingHom.id Real) E E :=
      (LinearEquiv.ofBijective dF.toLinearMap hdF_bij).toContinuousLinearEquiv
    have hdf_eq : (dfCle : ContinuousLinearMap (RingHom.id Real) E E) = dF := by
      ext v; rfl
    have hdf_deriv : HasFDerivAt F (dfCle : ContinuousLinearMap (RingHom.id Real) E E) a := by
      rw [hdf_eq]; exact hdF
    have hn : Ne (Top.top : WithTop ENat) 0 := by simp
    have hloc_cd : ContDiffAt Real Top.top (hF_at.localInverse hdf_deriv hn) (F a) :=
      hF_at.to_localInverse hdf_deriv hn
    have hloc_rinv : Filter.Eventually (fun z : E => F (hF_at.localInverse hdf_deriv hn z) = z) (nhds (F a)) :=
      (hF_at.hasStrictFDerivAt hdf_deriv hn).eventually_right_inverse
    have heq_nhds : Filter.EventuallyEq (nhds y) Phi.symm (hF_at.localInverse hdf_deriv hn) := by
      rw [<- hFa]
      filter_upwards [hloc_rinv] with z hz
      calc Phi.symm z = invF z := rfl
        _ = invF (F (hF_at.localInverse hdf_deriv hn z)) := congrArg invF hz.symm
        _ = hF_at.localInverse hdf_deriv hn z := hleft _
    rw [<- hFa]
    exact hloc_cd.congr_of_eventuallyEq (by rwa [hFa])
  refine And.intro hFs (And.intro hbilip (And.intro ?_ ?_))
  { refine Exists.intro Phi (And.intro (fun _ => rfl) (And.intro hPhi_c (And.intro hPhi_ic (And.intro hFs (And.intro hPhi_is ?_)))))
    intro T B
    have hTint : forall n, Set.Subset (T n) (interior (T (n + 1))) := fun n y hy => by
      have hsub : Set.Subset (Metric.ball (0 : E) ((n : Real) + 2)) (T (n + 1)) := fun z hz => by
        simp only [T, Metric.mem_closedBall, Nat.cast_add, Nat.cast_one]; simp only [Metric.mem_ball] at hz; linarith
      exact interior_maximal hsub Metric.isOpen_ball (by simp only [T, Metric.mem_closedBall] at hy; simp only [Metric.mem_ball]; linarith)
    have hBint : forall n, Set.Subset (B n) (interior (B (n + 1))) := fun n x hx =>
      interior_maximal (Set.preimage_mono interior_subset) (isOpen_interior.preimage hPhi_c) (hTint n hx)
    have hTcov : forall y : E, Exists fun n => Membership.mem (T n) y := fun y => by
      cases exists_nat_gt (dist y 0) with | intro n hn => exact Exists.intro n (by simp only [T, Metric.mem_closedBall]; linarith)
    exact And.intro hBint (And.intro hTint (And.intro (fun x => hTcov (Phi x)) hTcov)) }
  { intro hinj
    set g : Real -> Real := fun r => r - 3 * Real.sin r
    have hmem : Membership.mem (Set.Icc (g (Real.pi / 2)) (g Real.pi)) (0 : Real) := Set.mem_Icc.mpr (And.intro
      (by simp only [g, Real.sin_pi_div_two]; linarith [Real.pi_le_four])
      (by simp only [g, Real.sin_pi]; linarith [Real.pi_pos]))
    cases intermediate_value_Icc (by linarith [Real.pi_pos] : Real.pi / 2 <= Real.pi)
      (continuous_id.sub (continuous_const.mul Real.continuous_sin)).continuousOn hmem with
    | intro rs hrs =>
    have hr0 : rs = 0 := hinj (hrs.2.trans (by simp [g]))
    linarith [hrs.1.1, Real.pi_pos] }

/-- **Berezin Rank-2 Identically-Vanishing Symbol with Nonzero Square Counterexample**:
Refutes Berezin-symbol injectivity on `M_4(C)` (showing `sigma(A) = 0` everywhere on `S^3` does NOT
force `A = 0` or `sigma(A^2) = 0`):
1. In the `(e_1, q^H e_1) / sqrt 2` spinor basis `psi1(x) = (1, 0, x_0 - i x_3, x_2 - i x_1)^T / sqrt 2`
   with `e2 = (0, 1, 0, 0)^T`, `w = psi1(1, 0, 0, 0) = (1, 0, 1, 0)^T / sqrt 2`, and Hermitian rank-2
   operator `A = |e2><w| + |w><e2|`: `<psi1(x), A psi1(x)> = 0` (and `berezinSymbol A psi1 x = 0`)
   for EVERY `x : Fin 4 -> Real` (hence every unit `x in S^3`), while `<w, (A * A) w> = 1`
   (`berezinSymbol (A * A) psi1 ![1, 0, 0, 0] = 1 != 0`) and `A != 0`;
2. Equivalently, for the module's own `spin4Spinor` (whose 4th component vanishes identically) with
   `e3 = (0, 0, 0, 1)^T`, `wSpin = spin4Spinor ![1, 0, 0, 0]`, and `A_spin = |e3><wSpin| + |wSpin><e3|`:
   `A_spin` is Hermitian, `berezinSymbol A_spin spin4Spinor x = 0` for all `x`, and
   `berezinSymbol (A_spin * A_spin) spin4Spinor ![1, 0, 0, 0] = 1 != 0`. -/
theorem berezin_rank2_zero_symbol_nonzero_square_counterexample :
    (let invRt2 : Complex := ((1 / Real.sqrt 2 : Real) : Complex)
     let psi1 : (Fin 4 -> Real) -> (Fin 4 -> Complex) := fun x i =>
       match i.val with
       | 0 => invRt2
       | 1 => 0
       | 2 => invRt2 * ((x 0 : Complex) - Complex.I * (x 3 : Complex))
       | _ => invRt2 * ((x 2 : Complex) - Complex.I * (x 1 : Complex))
     let e2 : Fin 4 -> Complex := fun i => if i = 1 then 1 else 0
     let x0 : Fin 4 -> Real := ![1, 0, 0, 0]
     let w : Fin 4 -> Complex := psi1 x0
     let A : Matrix (Fin 4) (Fin 4) Complex := Matrix.of (fun i j => e2 i * star (w j) + w i * star (e2 j))
     A.conjTranspose = A /\
     Ne A 0 /\
     (forall x : Fin 4 -> Real,
       Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
         star (psi1 x i) * A i j * psi1 x j)) = 0 /\
       berezinSymbol A psi1 x = 0) /\
     Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
       star (w i) * (A * A) i j * w j)) = 1 /\
     berezinSymbol (A * A) psi1 x0 = 1 /\
     Ne (berezinSymbol (A * A) psi1 x0) 0) /\
    (let e3 : Fin 4 -> Complex := fun i => if i = 3 then 1 else 0
     let x0 : Fin 4 -> Real := ![1, 0, 0, 0]
     let wSpin : Fin 4 -> Complex := spin4Spinor x0
     let Asp : Matrix (Fin 4) (Fin 4) Complex := Matrix.of (fun i j => e3 i * star (wSpin j) + wSpin i * star (e3 j))
     Asp.conjTranspose = Asp /\
     Ne Asp 0 /\
     (forall x : Fin 4 -> Real, berezinSymbol Asp spin4Spinor x = 0) /\
     berezinSymbol (Asp * Asp) spin4Spinor x0 = 1 /\
     Ne (berezinSymbol (Asp * Asp) spin4Spinor x0) 0) := by
  have hinv2R : (1 / Real.sqrt 2 : Real) * (1 / Real.sqrt 2 : Real) = (1 / 2 : Real) := by
    rw [<- sq, div_pow, one_pow, Real.sq_sqrt (by norm_num : (0 : Real) <= 2)]
  have hinv2C : ((1 / Real.sqrt 2 : Real) : Complex) * ((1 / Real.sqrt 2 : Real) : Complex) = (1 / 2 : Complex) := by
    rw [<- Complex.ofReal_mul, hinv2R]; norm_num
  have hrt2_ne : Ne ((1 / Real.sqrt 2 : Real) : Complex) 0 := by
    exact Complex.ofReal_ne_zero.mpr (div_ne_zero one_ne_zero (Real.sqrt_pos.mpr (by norm_num)).ne')
  constructor
  { intro invRt2 psi1 e2 x0 w A
    have hpsi1_1 : forall x : Fin 4 -> Real, psi1 x 1 = 0 := fun _ => rfl
    have hw0 : w 0 = invRt2 := rfl
    have hw1 : w 1 = 0 := rfl
    have hw2 : w 2 = invRt2 := by simp [w, psi1, x0]
    have hw3 : w 3 = 0 := by simp [w, psi1, x0]
    have hstar_inv : star invRt2 = invRt2 := Complex.conj_ofReal _
    have hAherm : A.conjTranspose = A := by
      ext i j
      simp only [Matrix.conjTranspose_apply, A, Matrix.of_apply, star_add, star_mul, star_star]
      ring
    have hAne : Ne A 0 := by
      intro h0
      have h10 := congrArg (fun M : Matrix (Fin 4) (Fin 4) Complex => M 1 0) h0
      simp only [A, Matrix.of_apply, e2, hw0, hstar_inv, Matrix.zero_apply] at h10
      norm_num at h10
      exact hrt2_ne h10
    have hsym0 : forall x : Fin 4 -> Real,
        Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
          star (psi1 x i) * A i j * psi1 x j)) = 0 /\
        berezinSymbol A psi1 x = 0 := by
      intro x
      have hC : Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
          star (psi1 x i) * A i j * psi1 x j)) = 0 := by
        simp only [Fin.sum_univ_four, A, Matrix.of_apply, e2, hpsi1_1, star_zero, zero_mul, mul_zero,
          add_zero, ite_true]
        norm_num
      refine And.intro hC ?_
      unfold berezinSymbol
      rw [hC]; simp
    have hsq_val : Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
        star (w i) * (A * A) i j * w j)) = 1 := by
      simp only [Fin.sum_univ_four, Matrix.mul_apply, A, Matrix.of_apply, e2, hw0, hw1, hw2, hw3, hstar_inv]
      norm_num
      calc invRt2 * (invRt2 * invRt2) * invRt2 + invRt2 * (invRt2 * invRt2) * invRt2 +
            (invRt2 * (invRt2 * invRt2) * invRt2 + invRt2 * (invRt2 * invRt2) * invRt2)
          = 4 * ((invRt2 * invRt2) * (invRt2 * invRt2)) := by ring
        _ = 4 * ((1 / 2 : Complex) * (1 / 2 : Complex)) := by rw [hinv2C]
        _ = 1 := by norm_num
    have hber_sq : berezinSymbol (A * A) psi1 x0 = 1 := by
      unfold berezinSymbol
      change (Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
        star (w i) * (A * A) i j * w j))).re = 1
      rw [hsq_val]; simp
    exact And.intro hAherm (And.intro hAne (And.intro hsym0 (And.intro hsq_val (And.intro hber_sq (by rw [hber_sq]; norm_num))))) }
  { intro e3 x0 wSpin Asp
    have hw0 : wSpin 0 = ((1 / Real.sqrt 2 : Real) : Complex) := by simp [wSpin, spin4Spinor, x0]
    have hw1 : wSpin 1 = 0 := by simp [wSpin, spin4Spinor, x0]
    have hw2 : wSpin 2 = ((1 / Real.sqrt 2 : Real) : Complex) := rfl
    have hw3 : wSpin 3 = 0 := rfl
    have hstar_inv : star ((1 / Real.sqrt 2 : Real) : Complex) = ((1 / Real.sqrt 2 : Real) : Complex) :=
      Complex.conj_ofReal _
    have hAherm : Asp.conjTranspose = Asp := by
      ext i j
      simp only [Matrix.conjTranspose_apply, Asp, Matrix.of_apply, star_add, star_mul, star_star]
      ring
    have hAne : Ne Asp 0 := by
      intro h0
      have h30 := congrArg (fun M : Matrix (Fin 4) (Fin 4) Complex => M 3 0) h0
      simp only [Asp, Matrix.of_apply, e3, hw0, hstar_inv, Matrix.zero_apply] at h30
      norm_num at h30
    have hsym0 : forall x : Fin 4 -> Real, berezinSymbol Asp spin4Spinor x = 0 := by
      intro x
      rw [berezin_spin4_expand]
      simp [Asp, e3]
    have hber_sq : berezinSymbol (Asp * Asp) spin4Spinor x0 = 1 := by
      unfold berezinSymbol
      change (Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
        star (wSpin i) * (Asp * Asp) i j * wSpin j))).re = 1
      have hC : Finset.sum Finset.univ (fun i : Fin 4 => Finset.sum Finset.univ (fun j : Fin 4 =>
          star (wSpin i) * (Asp * Asp) i j * wSpin j)) = 1 := by
        simp only [Fin.sum_univ_four, Matrix.mul_apply, Asp, Matrix.of_apply, e3, hw0, hw1, hw2, hw3, hstar_inv]
        norm_num
        have hsq2 : Inv.inv ((Real.sqrt 2 : Real) : Complex) * Inv.inv ((Real.sqrt 2 : Real) : Complex) = (1 / 2 : Complex) := by
          simpa [one_div] using hinv2C
        have h4 : Inv.inv ((Real.sqrt 2 : Real) : Complex) * (Inv.inv ((Real.sqrt 2 : Real) : Complex) *
              Inv.inv ((Real.sqrt 2 : Real) : Complex)) * Inv.inv ((Real.sqrt 2 : Real) : Complex) = (1 / 4 : Complex) := by
          calc Inv.inv ((Real.sqrt 2 : Real) : Complex) * (Inv.inv ((Real.sqrt 2 : Real) : Complex) *
                Inv.inv ((Real.sqrt 2 : Real) : Complex)) * Inv.inv ((Real.sqrt 2 : Real) : Complex)
              = (Inv.inv ((Real.sqrt 2 : Real) : Complex) * Inv.inv ((Real.sqrt 2 : Real) : Complex)) *
                (Inv.inv ((Real.sqrt 2 : Real) : Complex) * Inv.inv ((Real.sqrt 2 : Real) : Complex)) := by ring
            _ = (1 / 2 : Complex) * (1 / 2 : Complex) := by rw [hsq2]
            _ = 1 / 4 := by norm_num
        rw [h4]; norm_num
      rw [hC]; simp
    exact And.intro hAherm (And.intro hAne (And.intro hsym0 (And.intro hber_sq (by rw [hber_sq]; norm_num)))) }

/-- **Two-Term Pair-Dissolution Root `N^(1/5)` Asymptotic Scaling (`r / (2 N)^(1/5) -> 1`)**:
For any `N >= 1` and `r > 0` solving `sqrt N / r^3 + N / r^5 = 1 / 2`, setting
`y := r / (2 N)^(1/5)` proves:
1. Exact rescaled equation `y^(-5) = 1 - 2^(2/5) N^(-1/10) y^(-3)`, forcing `1 < y`;
2. Strict lower bound `1 - 2^(2/5) N^(-1/10) < y^(-5)`;
3. For all `N > 16`, `0 < 1 - 2^(2/5) N^(-1/10)` and `1 < y <= (1 - 2^(2/5) N^(-1/10))^(-1/5)`;
4. For any solution sequence `rSeq : Nat -> Real` (`N >= 1`), `rSeq N / (2 N)^(1/5) -> 1` as `N -> inf`
   (proving `N^(1/5)` scaling rather than `N^(1/6)`). -/
theorem two_term_pair_dissolution_root_n_one_fifth_asymptotic :
    (forall (N r : Real), 1 <= N -> 0 < r ->
      Real.sqrt N / r ^ 3 + N / r ^ 5 = 1 / 2 ->
      let y : Real := r / (2 * N) ^ (1 / 5 : Real)
      1 < y /\
      y ^ (-(5 : Real)) = 1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * y ^ (-(3 : Real)) /\
      1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) < y ^ (-(5 : Real)) /\
      (16 < N ->
        0 < 1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) /\
        y <= (1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real))) ^ (-(1 / 5 : Real)))) /\
    (forall rSeq : Nat -> Real,
      (forall N : Nat, 1 <= N ->
        0 < rSeq N /\ Real.sqrt (N : Real) / (rSeq N) ^ 3 + (N : Real) / (rSeq N) ^ 5 = 1 / 2) ->
      Tendsto (fun N : Nat => rSeq N / (2 * (N : Real)) ^ (1 / 5 : Real)) atTop (nhds 1)) := by
  have hpoint : forall (N r : Real), 1 <= N -> 0 < r ->
      Real.sqrt N / r ^ 3 + N / r ^ 5 = 1 / 2 ->
      let y : Real := r / (2 * N) ^ (1 / 5 : Real)
      1 < y /\
      y ^ (-(5 : Real)) = 1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * y ^ (-(3 : Real)) /\
      1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) < y ^ (-(5 : Real)) /\
      (16 < N ->
        0 < 1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) /\
        y <= (1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real))) ^ (-(1 / 5 : Real))) := by
    intro N r hN1 hr hroot y
    have hN0 : 0 < N := by linarith
    have h2N : 0 < 2 * N := by linarith
    set a : Real := (2 * N) ^ (1 / 5 : Real)
    have ha_pos : 0 < a := Real.rpow_pos_of_pos h2N _
    have hy_pos : 0 < y := div_pos hr ha_pos
    have hr_eq : r = y * a := by
      dsimp only [y, a]; field_simp [ha_pos.ne']
    have ha5 : a ^ 5 = 2 * N := by
      dsimp only [a]
      rw [<- Real.rpow_natCast, <- Real.rpow_mul h2N.le]
      norm_num
    have ha3 : a ^ 3 = (2 : Real) ^ (3 / 5 : Real) * N ^ (3 / 5 : Real) := by
      dsimp only [a]
      rw [<- Real.rpow_natCast, <- Real.rpow_mul h2N.le,
        show (1 / 5 : Real) * ((3 : Nat) : Real) = (3 / 5 : Real) by norm_num,
        Real.mul_rpow (by norm_num : (0 : Real) <= 2) hN0.le]
    have hterm5 : 2 * (N / r ^ 5) = y ^ (-(5 : Real)) := by
      rw [hr_eq, mul_pow, ha5]
      have h1 : 2 * (N / (y ^ 5 * (2 * N))) = Inv.inv (y ^ 5) := by
        field_simp [hN0.ne', (pow_pos hy_pos 5).ne']
      rw [h1, Real.rpow_neg hy_pos.le, show (5 : Real) = ((5 : Nat) : Real) by norm_num, Real.rpow_natCast]
    have hterm3 : 2 * (Real.sqrt N / r ^ 3) =
        (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * y ^ (-(3 : Real)) := by
      rw [hr_eq, mul_pow, ha3, Real.sqrt_eq_rpow]
      have h2f : (2 : Real) / (2 : Real) ^ (3 / 5 : Real) = (2 : Real) ^ (2 / 5 : Real) := by
        calc (2 : Real) / (2 : Real) ^ (3 / 5 : Real)
            = (2 : Real) ^ (1 : Real) / (2 : Real) ^ (3 / 5 : Real) := by rw [Real.rpow_one]
          _ = (2 : Real) ^ ((1 : Real) - (3 / 5 : Real)) := (Real.rpow_sub (by norm_num : (0 : Real) < 2) _ _).symm
          _ = (2 : Real) ^ (2 / 5 : Real) := by congr 1; norm_num
      have hNf : N ^ (1 / 2 : Real) / N ^ (3 / 5 : Real) = N ^ (-(1 / 10 : Real)) := by
        rw [<- Real.rpow_sub hN0]; congr 1; norm_num
      have hyf : Inv.inv (y ^ 3) = y ^ (-(3 : Real)) := by
        rw [Real.rpow_neg hy_pos.le, show (3 : Real) = ((3 : Nat) : Real) by norm_num, Real.rpow_natCast]
      have hre : 2 * (N ^ (1 / 2 : Real) / (y ^ 3 * ((2 : Real) ^ (3 / 5 : Real) * N ^ (3 / 5 : Real)))) =
          ((2 : Real) / (2 : Real) ^ (3 / 5 : Real)) * (N ^ (1 / 2 : Real) / N ^ (3 / 5 : Real)) * Inv.inv (y ^ 3) := by
        have hp2 : Ne ((2 : Real) ^ (3 / 5 : Real)) 0 := (Real.rpow_pos_of_pos (by norm_num) _).ne'
        have hpN : Ne (N ^ (3 / 5 : Real)) 0 := (Real.rpow_pos_of_pos hN0 _).ne'
        have hpy : Ne (y ^ 3) 0 := (pow_pos hy_pos 3).ne'
        field_simp [hp2, hpN, hpy]
      rw [hre, h2f, hNf, hyf]
    have hscaled : y ^ (-(5 : Real)) =
        1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * y ^ (-(3 : Real)) := by
      have hmul2 : 2 * (Real.sqrt N / r ^ 3) + 2 * (N / r ^ 5) = 1 := by linarith
      rw [hterm3, hterm5] at hmul2
      linarith
    have hcorr_pos : 0 < (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * y ^ (-(3 : Real)) := by
      exact mul_pos (mul_pos (Real.rpow_pos_of_pos (by norm_num) _) (Real.rpow_pos_of_pos hN0 _))
        (Real.rpow_pos_of_pos hy_pos _)
    have hym5_lt1 : y ^ (-(5 : Real)) < 1 := by linarith
    have hy_gt1 : 1 < y := by
      by_contra hle
      push Not at hle
      have hy2_le : y ^ 2 <= 1 := by nlinarith
      have hy4_le : y ^ 4 <= 1 := by nlinarith
      have hy5_le : y ^ 5 <= 1 := by nlinarith
      have hge1 : 1 <= y ^ (-(5 : Real)) := by
        rw [Real.rpow_neg hy_pos.le, show (5 : Real) = ((5 : Nat) : Real) by norm_num, Real.rpow_natCast, <- one_div]
        exact (one_le_div (pow_pos hy_pos 5)).mpr hy5_le
      linarith
    have hym3_lt1 : y ^ (-(3 : Real)) < 1 := by
      rw [Real.rpow_neg hy_pos.le, show (3 : Real) = ((3 : Nat) : Real) by norm_num, Real.rpow_natCast, <- one_div]
      have hy2_gt1 : 1 < y ^ 2 := by nlinarith
      have hy3_gt1 : 1 < y ^ 3 := by nlinarith
      exact (div_lt_one (pow_pos hy_pos 3)).mpr hy3_gt1
    have hcoeff_pos : 0 < (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) :=
      mul_pos (Real.rpow_pos_of_pos (by norm_num) _) (Real.rpow_pos_of_pos hN0 _)
    have hstrict_lb : 1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) < y ^ (-(5 : Real)) := by
      have hprod_lt : (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * y ^ (-(3 : Real)) <
          (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) * 1 :=
        mul_lt_mul_of_pos_left hym3_lt1 hcoeff_pos
      linarith
    refine And.intro hy_gt1 (And.intro hscaled (And.intro hstrict_lb ?_))
    intro hN16
    have h16pow : (16 : Real) ^ (1 / 10 : Real) = (2 : Real) ^ (2 / 5 : Real) := by
      rw [show (16 : Real) = (2 : Real) ^ (4 : Real) by norm_num,
        <- Real.rpow_mul (by norm_num : (0 : Real) <= 2)]
      congr 1; norm_num
    have hlt_pow : (2 : Real) ^ (2 / 5 : Real) < N ^ (1 / 10 : Real) := by
      rw [<- h16pow]
      exact Real.rpow_lt_rpow (by norm_num) hN16 (by norm_num)
    have hfrac_lt1 : (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) < 1 := by
      rw [Real.rpow_neg hN0.le, <- div_eq_mul_inv]
      exact (div_lt_one (Real.rpow_pos_of_pos hN0 _)).mpr hlt_pow
    have hbase_pos : 0 < 1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real)) := by linarith
    have hy_ub : y <= (1 - (2 : Real) ^ (2 / 5 : Real) * N ^ (-(1 / 10 : Real))) ^ (-(1 / 5 : Real)) := by
      have hrev := Real.rpow_le_rpow_of_nonpos hbase_pos hstrict_lb.le (by norm_num : -(1 / 5 : Real) <= 0)
      have hy_id : (y ^ (-(5 : Real))) ^ (-(1 / 5 : Real)) = y := by
        rw [<- Real.rpow_mul hy_pos.le]; norm_num
      rwa [hy_id] at hrev
    exact And.intro hbase_pos hy_ub
  refine And.intro hpoint ?_
  intro rSeq hrSeq
  have ht_pow : Tendsto (fun N : Nat => (N : Real) ^ (-(1 / 10 : Real))) atTop (nhds 0) :=
    (tendsto_rpow_neg_atTop (by norm_num : (0 : Real) < 1 / 10)).comp tendsto_natCast_atTop_atTop
  have ht_base : Tendsto (fun N : Nat => 1 - (2 : Real) ^ (2 / 5 : Real) * (N : Real) ^ (-(1 / 10 : Real)))
      atTop (nhds 1) := by
    have hmul := ht_pow.const_mul ((2 : Real) ^ (2 / 5 : Real))
    have hsub := hmul.const_sub (1 : Real)
    simpa using hsub
  have ht_upper : Tendsto
      (fun N : Nat => (1 - (2 : Real) ^ (2 / 5 : Real) * (N : Real) ^ (-(1 / 10 : Real))) ^ (-(1 / 5 : Real)))
      atTop (nhds 1) := by
    have hcont : ContinuousAt (fun u : Real => u ^ (-(1 / 5 : Real))) 1 :=
      Real.continuousAt_rpow_const 1 (-(1 / 5 : Real)) (Or.inl one_ne_zero)
    have hcomp := hcont.tendsto.comp ht_base
    simpa [Function.comp_def, Real.one_rpow] using hcomp
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds ht_upper ?_ ?_
  { filter_upwards [Filter.eventually_ge_atTop (1 : Nat)] with N hN
    have hpt := hpoint (N : Real) (rSeq N) (by exact_mod_cast hN) (hrSeq N hN).1 (hrSeq N hN).2
    exact hpt.1.le }
  { filter_upwards [Filter.eventually_ge_atTop (17 : Nat)] with N hN
    have hN1 : (1 : Nat) <= N := by omega
    have hN16 : (16 : Real) < (N : Real) := by exact_mod_cast (show 16 < N by omega)
    have hpt := hpoint (N : Real) (rSeq N) (by exact_mod_cast hN1) (hrSeq N hN1).1 (hrSeq N hN1).2
    exact (hpt.2.2.2 hN16).2 }

/-- **Rotating-KMS Endpoint-Zero Spectral Density Counterexample (`S(om) = (om - a)^2 exp(-om^2)`)**:
Demonstrates that positivity of the spectral density AT the threshold `S(m Om_rot) > 0` is strictly
necessary for a positive threshold flux: `S(om) = (om - a)^2 exp(-om^2)` is strictly positive on
`(0, a)` and continuous at `a`, yet `S(a) = 0` forces
`lim_{om -> a} gSq (1 - exp(-beta (om - a))) S(om) / (exp(beta (om - a)) - 1) = 0`. -/
theorem rotating_kms_endpoint_zero_counterexample
    (gSq beta a : Real) (_hg : 0 < gSq) (hbeta : 0 < beta) :
    let S : Real -> Real := fun om => (om - a) ^ 2 * Real.exp (-(om ^ 2))
    (forall om : Real, 0 < om -> om < a -> 0 < S om) /\
    ContinuousAt S a /\
    S a = 0 /\
    (forall om : Real, Ne om a ->
      gSq * (1 - Real.exp (-beta * (om - a))) * S om / (Real.exp (beta * (om - a)) - 1) =
        gSq * Real.exp (-beta * (om - a)) * S om) /\
    Tendsto
      (fun om : Real => gSq * (1 - Real.exp (-beta * (om - a))) * S om / (Real.exp (beta * (om - a)) - 1))
      (nhdsWithin a (Set.compl {a})) (nhds 0) := by
  intro S
  have hpos : forall om : Real, 0 < om -> om < a -> 0 < S om := by
    intro om _ hlt
    dsimp only [S]
    exact mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr hlt.ne)) (Real.exp_pos _)
  have hScont : Continuous S :=
    ((continuous_id.sub continuous_const).pow 2).mul (Real.continuous_exp.comp (continuous_id.pow 2).neg)
  have hSa : S a = 0 := by dsimp only [S]; simp
  have hcancel : forall om : Real, Ne om a ->
      gSq * (1 - Real.exp (-beta * (om - a))) * S om / (Real.exp (beta * (om - a)) - 1) =
        gSq * Real.exp (-beta * (om - a)) * S om := by
    intro om hne
    have hx : Ne (beta * (om - a)) 0 := mul_ne_zero hbeta.ne' (sub_ne_zero.mpr hne)
    have hden : Ne (Real.exp (beta * (om - a)) - 1) 0 :=
      sub_ne_zero.mpr (fun h => hx (Real.exp_injective (by simpa using h)))
    have hfac : 1 - Real.exp (-beta * (om - a)) =
        Real.exp (-beta * (om - a)) * (Real.exp (beta * (om - a)) - 1) := by
      have hexp : Real.exp (-beta * (om - a)) * Real.exp (beta * (om - a)) = 1 := by
        rw [<- Real.exp_add]; ring_nf; exact Real.exp_zero
      linarith
    rw [hfac]
    field_simp [hden]
  have ht0 : Tendsto
      (fun om : Real => gSq * (1 - Real.exp (-beta * (om - a))) * S om / (Real.exp (beta * (om - a)) - 1))
      (nhdsWithin a (Set.compl {a})) (nhds 0) := by
    have hcont_rhs : Continuous (fun om : Real => gSq * Real.exp (-beta * (om - a)) * S om) :=
      (continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul (continuous_id.sub continuous_const)))).mul hScont
    have ht_rhs : Tendsto (fun om : Real => gSq * Real.exp (-beta * (om - a)) * S om)
        (nhdsWithin a (Set.compl {a})) (nhds 0) := by
      have hval : gSq * Real.exp (-beta * (a - a)) * S a = 0 := by rw [hSa, mul_zero]
      rw [<- hval]
      exact hcont_rhs.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
    refine ht_rhs.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with om hom
    exact (hcancel om hom).symm
  exact And.intro hpos (And.intro hScont.continuousAt (And.intro hSa (And.intro hcancel ht0)))

/-- **All-`n` Fuzzy `S^3_n` Berezin Symbol Non-Uniqueness Family (`A_n = (n I - G_5^2) / n^2`)**:
Formalizes the universal all-`n` fuzzy `S^3` Berezin non-injectivity witness `A_n = (n I - G_5^2) / n^2`:
1. **Exact Equatorial Binomial Moments (All `N : Nat`)**: under the equatorial `Binomial(N, 1/2)`
   weight `choose(N, k) / 2^N` on `G_5` eigenvalues `lam_k = 2 k - N`, proves from first principles
   `m_2(N) = N`, `m_4(N) = 3 N^2 - 2 N`, and for all `N >= 2`, exact vanishing Berezin symbol
   `sigma_N(A_N) = 0` with strictly positive squared symbol `sigma_N(A_N^2) = 2 (N - 1) / N^3 > 0`;
2. **Real-Parameter Algebra & Sharp Bounds (All Real `n >= 2`)**: with `m_2 = n`, `m_4 = 3 n^2 - 2 n`:
   (a) `(n - m_2) / n^2 = 0`;
   (b) `(n^2 - 2 n m_2 + m_4) / n^4 = 2 (n - 1) / n^3`, with `0 < 2 (n - 1) / n^3 <= 1 / 4`;
   (c) Operator norm `(n^2 - n) / n^2 = 1 - 1 / n >= 1 / 2`, bounding `|(n - x^2) / n^2| <= 1 - 1 / n`
       uniformly for all `x in [-n, n]` and attained at `x = +- n`. -/
theorem fuzzy_s3_berezin_all_n_nonuniqueness_witness :
    (forall n : Real, 2 <= n ->
      let m2 : Real := n
      let m4 : Real := 3 * n ^ 2 - 2 * n
      let sig1 : Real := (n - m2) / n ^ 2
      let sig2 : Real := (n ^ 2 - 2 * n * m2 + m4) / n ^ 4
      let opNorm : Real := (n ^ 2 - n) / n ^ 2
      sig1 = 0 /\
      sig2 = 2 * (n - 1) / n ^ 3 /\
      0 < sig2 /\
      sig2 <= 1 / 4 /\
      opNorm = 1 - 1 / n /\
      (1 / 2 : Real) <= opNorm /\
      (forall x : Real, -n <= x -> x <= n -> abs ((n - x ^ 2) / n ^ 2) <= opNorm) /\
      abs ((n - n ^ 2) / n ^ 2) = opNorm) /\
    (forall N : Nat,
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 2) = (N : Real) /\
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 4) =
          3 * (N : Real) ^ 2 - 2 * (N : Real)) /\
    (forall N : Nat, 2 <= N ->
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * (((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2)) = 0 /\
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * ((((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2) ^ 2)) =
            2 * ((N : Real) - 1) / (N : Real) ^ 3 /\
      0 < 2 * ((N : Real) - 1) / (N : Real) ^ 3) := by
  have hreal : forall n : Real, 2 <= n ->
      let m2 : Real := n
      let m4 : Real := 3 * n ^ 2 - 2 * n
      let sig1 : Real := (n - m2) / n ^ 2
      let sig2 : Real := (n ^ 2 - 2 * n * m2 + m4) / n ^ 4
      let opNorm : Real := (n ^ 2 - n) / n ^ 2
      sig1 = 0 /\
      sig2 = 2 * (n - 1) / n ^ 3 /\
      0 < sig2 /\
      sig2 <= 1 / 4 /\
      opNorm = 1 - 1 / n /\
      (1 / 2 : Real) <= opNorm /\
      (forall x : Real, -n <= x -> x <= n -> abs ((n - x ^ 2) / n ^ 2) <= opNorm) /\
      abs ((n - n ^ 2) / n ^ 2) = opNorm := by
    intro n hn m2 m4 sig1 sig2 opNorm
    have hn_pos : 0 < n := by linarith
    have hn_ne : Ne n 0 := hn_pos.ne'
    have hsig1 : sig1 = 0 := by dsimp only [sig1, m2]; simp
    have hsig2 : sig2 = 2 * (n - 1) / n ^ 3 := by
      dsimp only [sig2, m2, m4]; field_simp [hn_ne]; ring
    have hsig2_pos : 0 < sig2 := by
      rw [hsig2]; exact div_pos (by linarith) (pow_pos hn_pos 3)
    have hsig2_le : sig2 <= 1 / 4 := by
      rw [hsig2]
      have hdiff : (1 / 4 : Real) - 2 * (n - 1) / n ^ 3 = (n - 2) * (n ^ 2 + 2 * n - 4) / (4 * n ^ 3) := by
        field_simp [hn_ne]; ring
      have hnum_nn : 0 <= (n - 2) * (n ^ 2 + 2 * n - 4) := by
        have h1 : 0 <= n - 2 := by linarith
        have h2 : 0 <= n ^ 2 + 2 * n - 4 := by nlinarith
        exact mul_nonneg h1 h2
      have hfrac_nn : 0 <= (n - 2) * (n ^ 2 + 2 * n - 4) / (4 * n ^ 3) :=
        div_nonneg hnum_nn (by positivity)
      linarith
    have hop_eq : opNorm = 1 - 1 / n := by
      dsimp only [opNorm]; field_simp [hn_ne]
    have hop_ge : (1 / 2 : Real) <= opNorm := by
      rw [hop_eq]
      have hinv : 1 / n <= 1 / 2 := by
        have hmul := mul_le_mul_of_nonneg_right hn (inv_pos.mpr (mul_pos hn_pos (by norm_num : (0 : Real) < 2))).le
        have hl : 2 * Inv.inv (n * 2) = 1 / n := by field_simp [hn_ne]
        have hr : n * Inv.inv (n * 2) = 1 / 2 := by field_simp [hn_ne]
        linarith
      linarith
    have hspec_bound : forall x : Real, -n <= x -> x <= n -> abs ((n - x ^ 2) / n ^ 2) <= opNorm := by
      intro x hx1 hx2
      have hx2_le : x ^ 2 <= n ^ 2 := by nlinarith
      rw [abs_le]
      constructor
      { have hdiff : (n - x ^ 2) / n ^ 2 - (-opNorm) = (n ^ 2 - x ^ 2) / n ^ 2 := by
          dsimp only [opNorm]; field_simp [hn_ne]; ring
        have hnn : 0 <= (n ^ 2 - x ^ 2) / n ^ 2 := div_nonneg (by linarith) (by positivity)
        linarith }
      { have hdiff : opNorm - (n - x ^ 2) / n ^ 2 = (n * (n - 2) + x ^ 2) / n ^ 2 := by
          dsimp only [opNorm]; field_simp [hn_ne]; ring
        have hnn : 0 <= (n * (n - 2) + x ^ 2) / n ^ 2 :=
          div_nonneg (by nlinarith [sq_nonneg x]) (by positivity)
        linarith }
    have hatt : abs ((n - n ^ 2) / n ^ 2) = opNorm := by
      have hneg : (n - n ^ 2) / n ^ 2 = -opNorm := by dsimp only [opNorm]; ring
      have hop_nn : 0 <= opNorm := by linarith
      rw [hneg, abs_neg, abs_of_nonneg hop_nn]
    exact And.intro hsig1 (And.intro hsig2 (And.intro hsig2_pos (And.intro hsig2_le
      (And.intro hop_eq (And.intro hop_ge (And.intro hspec_bound hatt))))))
  have hpascal : forall (n : Nat) (f : Real -> Real),
      Finset.sum (Finset.range (n + 2))
        (fun k => (Nat.choose (n + 1) k : Real) * f (2 * (k : Real) - ((n + 1 : Nat) : Real))) =
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n k : Real) *
          (f ((2 * (k : Real) - (n : Real)) - 1) + f ((2 * (k : Real) - (n : Real)) + 1))) := by
    intro n f
    rw [Finset.sum_range_succ']
    have hsplit : Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose (n + 1) (k + 1) : Real) * f (2 * ((k + 1 : Nat) : Real) - ((n + 1 : Nat) : Real))) =
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n k : Real) * f ((2 * (k : Real) - (n : Real)) + 1)) +
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n (k + 1) : Real) * f (2 * ((k + 1 : Nat) : Real) - ((n + 1 : Nat) : Real))) := by
      rw [<- Finset.sum_add_distrib]
      refine Finset.sum_congr rfl (fun k _ => ?_)
      have hch : (Nat.choose (n + 1) (k + 1) : Real) = (Nat.choose n k : Real) + (Nat.choose n (k + 1) : Real) := by
        exact_mod_cast Nat.choose_succ_succ n k
      have harg : 2 * ((k + 1 : Nat) : Real) - ((n + 1 : Nat) : Real) = (2 * (k : Real) - (n : Real)) + 1 := by
        push_cast; ring
      rw [hch, add_mul, harg]
    rw [hsplit]
    have htail : Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n (k + 1) : Real) * f (2 * ((k + 1 : Nat) : Real) - ((n + 1 : Nat) : Real))) +
      (Nat.choose (n + 1) 0 : Real) * f (2 * ((0 : Nat) : Real) - ((n + 1 : Nat) : Real)) =
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n k : Real) * f ((2 * (k : Real) - (n : Real)) - 1)) := by
      rw [Finset.sum_range_succ (fun k => (Nat.choose n (k + 1) : Real) * f (2 * ((k + 1 : Nat) : Real) - ((n + 1 : Nat) : Real))) n]
      have hzero : Nat.choose n (n + 1) = 0 := Nat.choose_eq_zero_of_lt (Nat.lt_succ_self n)
      simp only [hzero, Nat.cast_zero, zero_mul, add_zero]
      rw [Finset.sum_range_succ' (fun k => (Nat.choose n k : Real) * f ((2 * (k : Real) - (n : Real)) - 1)) n]
      congr 1
      { refine Finset.sum_congr rfl (fun k _ => ?_)
        exact congrArg (fun u => (Nat.choose n (k + 1) : Real) * f u) (by push_cast; ring) }
      { simp only [Nat.choose_zero_right, Nat.cast_one, Nat.cast_zero]
        exact congrArg (fun u => 1 * f u) (by push_cast; ring) }
    have hrearr : Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n k : Real) * f ((2 * (k : Real) - (n : Real)) + 1)) +
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n (k + 1) : Real) * f (2 * ((k + 1 : Nat) : Real) - ((n + 1 : Nat) : Real))) +
      (Nat.choose (n + 1) 0 : Real) * f (2 * ((0 : Nat) : Real) - ((n + 1 : Nat) : Real)) =
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n k : Real) * f ((2 * (k : Real) - (n : Real)) - 1)) +
      Finset.sum (Finset.range (n + 1))
        (fun k => (Nat.choose n k : Real) * f ((2 * (k : Real) - (n : Real)) + 1)) := by
      linarith [htail]
    rw [hrearr, <- Finset.sum_add_distrib]
    refine Finset.sum_congr rfl (fun k _ => ?_)
    ring
  have hraw : forall N : Nat,
      Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real)) = (2 : Real) ^ N /\
      Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 2) =
        (N : Real) * (2 : Real) ^ N /\
      Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 4) =
        (3 * (N : Real) ^ 2 - 2 * (N : Real)) * (2 : Real) ^ N := by
    intro N
    induction N with
    | zero =>
      simp
    | succ n ih =>
      have h0 : Finset.sum (Finset.range (n + 2)) (fun k => (Nat.choose (n + 1) k : Real)) = (2 : Real) ^ (n + 1) := by
        have hp := hpascal n (fun _ => (1 : Real))
        simp only [mul_one] at hp
        rw [hp]
        calc Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real) * ((1 : Real) + 1))
            = (2 : Real) * Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real)) := by
                rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun k _ => by ring)
          _ = (2 : Real) * (2 : Real) ^ n := by rw [ih.1]
          _ = (2 : Real) ^ (n + 1) := by ring
      have h2 : Finset.sum (Finset.range (n + 2))
          (fun k => (Nat.choose (n + 1) k : Real) * (2 * (k : Real) - ((n + 1 : Nat) : Real)) ^ 2) =
          ((n + 1 : Nat) : Real) * (2 : Real) ^ (n + 1) := by
        have hp := hpascal n (fun u => u ^ 2)
        rw [hp]
        have hexp : Finset.sum (Finset.range (n + 1))
            (fun k => (Nat.choose n k : Real) * (((2 * (k : Real) - (n : Real)) - 1) ^ 2 + ((2 * (k : Real) - (n : Real)) + 1) ^ 2)) =
            2 * Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real) * (2 * (k : Real) - (n : Real)) ^ 2) +
            2 * Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real)) := by
          rw [Finset.mul_sum, Finset.mul_sum, <- Finset.sum_add_distrib]
          refine Finset.sum_congr rfl (fun k _ => by ring)
        rw [hexp, ih.2.1, ih.1]
        push_cast; ring
      have h4 : Finset.sum (Finset.range (n + 2))
          (fun k => (Nat.choose (n + 1) k : Real) * (2 * (k : Real) - ((n + 1 : Nat) : Real)) ^ 4) =
          (3 * ((n + 1 : Nat) : Real) ^ 2 - 2 * ((n + 1 : Nat) : Real)) * (2 : Real) ^ (n + 1) := by
        have hp := hpascal n (fun u => u ^ 4)
        rw [hp]
        have hexp : Finset.sum (Finset.range (n + 1))
            (fun k => (Nat.choose n k : Real) * (((2 * (k : Real) - (n : Real)) - 1) ^ 4 + ((2 * (k : Real) - (n : Real)) + 1) ^ 4)) =
            2 * Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real) * (2 * (k : Real) - (n : Real)) ^ 4) +
            12 * Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real) * (2 * (k : Real) - (n : Real)) ^ 2) +
            2 * Finset.sum (Finset.range (n + 1)) (fun k => (Nat.choose n k : Real)) := by
          rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, <- Finset.sum_add_distrib, <- Finset.sum_add_distrib]
          refine Finset.sum_congr rfl (fun k _ => by ring)
        rw [hexp, ih.2.2, ih.2.1, ih.1]
        push_cast; ring
      exact And.intro h0 (And.intro h2 h4)
  have hmom : forall N : Nat,
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 2) = (N : Real) /\
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 4) =
          3 * (N : Real) ^ 2 - 2 * (N : Real) := by
    intro N
    have h2N : Ne ((2 : Real) ^ N) 0 := pow_ne_zero N (by norm_num)
    exact And.intro (by rw [(hraw N).2.1]; field_simp [h2N]) (by rw [(hraw N).2.2]; field_simp [h2N])
  have hnat_wit : forall N : Nat, 2 <= N ->
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * (((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2)) = 0 /\
      (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * ((((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2) ^ 2)) =
            2 * ((N : Real) - 1) / (N : Real) ^ 3 /\
      0 < 2 * ((N : Real) - 1) / (N : Real) ^ 3 := by
    intro N hN
    have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    have hN_pos : (0 : Real) < (N : Real) := by linarith
    have hN_ne : Ne (N : Real) 0 := hN_pos.ne'
    have h2N : Ne ((2 : Real) ^ N) 0 := pow_ne_zero N (by norm_num)
    have hr := hraw N
    have hs1 : (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * (((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2)) = 0 := by
      have hdecomp : Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * (((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2)) =
          ((N : Real) / (N : Real) ^ 2) * Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real)) -
          (1 / (N : Real) ^ 2) * Finset.sum (Finset.range (N + 1))
            (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 2) := by
        rw [Finset.mul_sum, Finset.mul_sum, <- Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl (fun k _ => by ring)
      rw [hdecomp, hr.1, hr.2.1]
      ring
    have hs2 : (1 / (2 : Real) ^ N) *
        Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * ((((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2) ^ 2)) =
          2 * ((N : Real) - 1) / (N : Real) ^ 3 := by
      have hdecomp : Finset.sum (Finset.range (N + 1))
          (fun k => (Nat.choose N k : Real) * ((((N : Real) - (2 * (k : Real) - (N : Real)) ^ 2) / (N : Real) ^ 2) ^ 2)) =
          ((N : Real) ^ 2 / (N : Real) ^ 4) * Finset.sum (Finset.range (N + 1)) (fun k => (Nat.choose N k : Real)) -
          (2 * (N : Real) / (N : Real) ^ 4) * Finset.sum (Finset.range (N + 1))
            (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 2) +
          (1 / (N : Real) ^ 4) * Finset.sum (Finset.range (N + 1))
            (fun k => (Nat.choose N k : Real) * (2 * (k : Real) - (N : Real)) ^ 4) := by
        rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, <- Finset.sum_sub_distrib, <- Finset.sum_add_distrib]
        refine Finset.sum_congr rfl (fun k _ => by ring)
      rw [hdecomp, hr.1, hr.2.1, hr.2.2]
      field_simp [hN_ne, h2N]; ring
    have hs2_pos : 0 < 2 * ((N : Real) - 1) / (N : Real) ^ 3 :=
      div_pos (by linarith) (pow_pos hN_pos 3)
    exact And.intro hs1 (And.intro hs2 hs2_pos)
  exact And.intro hreal (And.intro hmom hnat_wit)

/-- **Two-Bit Trajectory MLSI vs. Maas Slow-Edge Transport Counterexample**:
Constructs an explicit two-bit classical Markov product trajectory with fast rate `r1 = 1 - eps`
and slow rate `r2 = eps` (`eps = 1 / 1000`), starting from `q(r, 0) = 3 / 4` along
`q(r, t) = 1 / 2 + exp(-2 r t) / 4`, relative entropy `D(t) = h(q(r1, t)) + h(q(r2, t))`, and
exact entropy production `ep(t) = -D'(t)`:
1. Certifies exact derivative `HasDerivAt D (-ep t) t` for all `t >= 0`, monotonicity
   `0 < D t <= D 0` and `ep (1 / 10) <= ep t` for all `t in [0, 1 / 10]`;
2. Proves strictly `D 0 < ep (1 / 10)` (via `D 0 = (1 / 2) log(27 / 16) < 3 / 10` and
   `ep (1 / 10) > 3996 / 12500 > 3 / 10`), hence `D t <= ep t` (equivalently `D'(t) <= -1 * D(t)`)
   on `[0, 1 / 10]` (single-trajectory MLSI with `alpha0 = 1, omega = 0`);
3. Yet the Maas slow-edge transport lower bound `wLb = (1 / 4) * sqrt (2 / eps)` obeys
   `wLb^2 = 125 > 4 * D 0` and strictly `2 * sqrt (D 0) < wLb`, refuting any implication from a
   single-trajectory MLSI inequality to the global Talagrand transport bound
   `W <= (2 / sqrt alpha0) * sqrt (D 0)`. -/
theorem two_bit_trajectory_mlsi_vs_slow_transport_counterexample :
    let eps : Real := 1 / 1000
    let r1 : Real := 1 - eps
    let r2 : Real := eps
    let q : Real -> Real -> Real := fun r t => (1 / 2 : Real) + Real.exp (-2 * r * t) / 4
    let h : Real -> Real := fun x => x * Real.log (2 * x) + (1 - x) * Real.log (2 - 2 * x)
    let D : Real -> Real := fun t => h (q r1 t) + h (q r2 t)
    let ep : Real -> Real := fun t =>
      2 * r1 * (q r1 t - 1 / 2) * Real.log (q r1 t / (1 - q r1 t)) +
      2 * r2 * (q r2 t - 1 / 2) * Real.log (q r2 t / (1 - q r2 t))
    let wLb : Real := (1 / 4 : Real) * Real.sqrt (2 / eps)
    (forall t : Real, 0 <= t -> HasDerivAt D (-ep t) t) /\
    (forall t : Real, Membership.mem (Set.Icc (0 : Real) (1 / 10 : Real)) t ->
      0 < D t /\ D t <= D 0 /\ ep (1 / 10) <= ep t /\ D t <= ep t) /\
    D 0 < ep (1 / 10) /\
    wLb ^ 2 = 125 /\
    4 * D 0 < 125 /\
    2 * Real.sqrt (D 0) < wLb := by
  intro eps r1 r2 q h D ep wLb
  have hr1_pos : 0 < r1 := by dsimp only [r1, eps]; norm_num
  have hr2_pos : 0 < r2 := by dsimp only [r2, eps]; norm_num
  have hq_bounds : forall (r t : Real), 0 < r -> 0 <= t ->
      (1 / 2 : Real) < q r t /\ q r t <= 3 / 4 := by
    intro r t hr ht
    dsimp only [q]
    have hexp_pos : 0 < Real.exp (-2 * r * t) := Real.exp_pos _
    have hexp_le : Real.exp (-2 * r * t) <= 1 := Real.exp_le_one_iff.mpr (by nlinarith)
    exact And.intro (by linarith) (by linarith)
  have hh_deriv : forall x : Real, (0 : Real) < x -> x < 1 ->
      HasDerivAt h (Real.log (x / (1 - x))) x := by
    intro x hx0 hx1
    have h2x_pos : 0 < 2 * x := by linarith
    have h2m_pos : 0 < 2 - 2 * x := by linarith
    have hd1 : HasDerivAt (fun u : Real => 2 * u) 2 x := by
      simpa using (hasDerivAt_id x).const_mul (2 : Real)
    have hd2 : HasDerivAt (fun u : Real => 2 - 2 * u) (-2) x := by
      convert (hasDerivAt_const x (2 : Real)).sub hd1 using 1; ring
    have hlog1 : HasDerivAt (fun u : Real => Real.log (2 * u)) (2 / (2 * x)) x := by
      simpa [div_eq_mul_inv, mul_comm] using hd1.log h2x_pos.ne'
    have hlog2 : HasDerivAt (fun u : Real => Real.log (2 - 2 * u)) ((-2) / (2 - 2 * x)) x := by
      simpa [div_eq_mul_inv, mul_comm] using hd2.log h2m_pos.ne'
    have hterm1 : HasDerivAt (fun u : Real => u * Real.log (2 * u))
        (1 * Real.log (2 * x) + x * (2 / (2 * x))) x := (hasDerivAt_id x).mul hlog1
    have hd1m : HasDerivAt (fun u : Real => 1 - u) (-1) x := by
      have hsub := (hasDerivAt_const x (1 : Real)).sub (hasDerivAt_id x)
      have hf : ((fun _ : Real => (1 : Real)) - id) = (fun u : Real => 1 - u) := by ext u; rfl
      rw [hf, show (0 : Real) - 1 = -1 by ring] at hsub
      exact hsub
    have hterm2 : HasDerivAt (fun u : Real => (1 - u) * Real.log (2 - 2 * u))
        ((-1) * Real.log (2 - 2 * x) + (1 - x) * ((-2) / (2 - 2 * x))) x := hd1m.mul hlog2
    have hsum := hterm1.add hterm2
    have heq : 1 * Real.log (2 * x) + x * (2 / (2 * x)) +
        ((-1) * Real.log (2 - 2 * x) + (1 - x) * ((-2) / (2 - 2 * x))) =
        Real.log (x / (1 - x)) := by
      have hx1_ne : Ne (1 - x) 0 := by linarith
      have hc1 : x * (2 / (2 * x)) = 1 := by field_simp [hx0.ne']
      have hc2 : (1 - x) * ((-2) / (2 - 2 * x)) = -1 := by field_simp [h2m_pos.ne']
      rw [hc1, hc2]
      have hlogdiv : Real.log (2 * x) - Real.log (2 - 2 * x) = Real.log (x / (1 - x)) := by
        rw [<- Real.log_div h2x_pos.ne' h2m_pos.ne']
        congr 1
        field_simp [h2m_pos.ne', hx1_ne]
      linarith
    rw [heq] at hsum
    exact hsum
  have hh_strict : StrictMonoOn h (Set.Icc (1 / 2 : Real) (3 / 4 : Real)) := by
    refine strictMonoOn_of_deriv_pos (convex_Icc (1 / 2 : Real) (3 / 4 : Real))
      (fun x hx => (hh_deriv x (by linarith [hx.1]) (by linarith [hx.2])).continuousAt.continuousWithinAt)
      (fun x hx => ?_)
    rw [interior_Icc] at hx
    rw [(hh_deriv x (by linarith [hx.1]) (by linarith [hx.2])).deriv]
    refine Real.log_pos ?_
    have h1x_pos : 0 < 1 - x := by linarith [hx.2]
    exact (one_lt_div h1x_pos).mpr (by linarith [hx.1])
  have hh_pos : forall x : Real, (1 / 2 : Real) < x -> x <= 3 / 4 -> 0 < h x := by
    intro x hx1 hx2
    have h0 : h (1 / 2 : Real) = 0 := by dsimp only [h]; norm_num
    have hlt := hh_strict (Set.mem_Icc.mpr (And.intro le_rfl (by norm_num)))
      (Set.mem_Icc.mpr (And.intro hx1.le hx2)) hx1
    linarith
  have hcomp_deriv : forall (r t : Real), 0 < r -> 0 <= t ->
      HasDerivAt (fun s : Real => h (q r s))
        (-(2 * r * (q r t - 1 / 2) * Real.log (q r t / (1 - q r t)))) t := by
    intro r t hr ht
    have hqb := hq_bounds r t hr ht
    have hh_at := hh_deriv (q r t) (by linarith [hqb.1]) (by linarith [hqb.2])
    have hlin : HasDerivAt (fun s : Real => -2 * r * s) (-2 * r) t := by
      simpa using (hasDerivAt_id t).const_mul (-2 * r)
    have hqd : HasDerivAt (fun s : Real => q r s) (Real.exp (-2 * r * t) * (-2 * r) / 4) t := by
      simpa [q] using (hlin.exp.div_const 4).const_add (1 / 2 : Real)
    have hchain := hh_at.comp t hqd
    have hmul_eq : Real.log (q r t / (1 - q r t)) * (Real.exp (-2 * r * t) * (-2 * r) / 4) =
        -(2 * r * (q r t - 1 / 2) * Real.log (q r t / (1 - q r t))) := by
      dsimp only [q]; ring
    rw [hmul_eq] at hchain
    exact hchain
  have hD_deriv : forall t : Real, 0 <= t -> HasDerivAt D (-ep t) t := by
    intro t ht
    have h1 := hcomp_deriv r1 t hr1_pos ht
    have h2 := hcomp_deriv r2 t hr2_pos ht
    have hsum := h1.add h2
    have heq : -(2 * r1 * (q r1 t - 1 / 2) * Real.log (q r1 t / (1 - q r1 t))) +
        -(2 * r2 * (q r2 t - 1 / 2) * Real.log (q r2 t / (1 - q r2 t))) = -ep t := by
      dsimp only [ep]; ring
    rw [heq] at hsum
    exact hsum
  have hterm_mono : forall (r : Real), 0 < r ->
      forall x y : Real, (1 / 2 : Real) < x -> x <= y -> y < 1 ->
        2 * r * (x - 1 / 2) * Real.log (x / (1 - x)) <=
          2 * r * (y - 1 / 2) * Real.log (y / (1 - y)) := by
    intro r hr x y hx1 hxy hy1
    have h1x : 0 < 1 - x := by linarith
    have h1y : 0 < 1 - y := by linarith
    have hrat_ge1 : 1 < x / (1 - x) := (one_lt_div h1x).mpr (by linarith)
    have hrat_le : x / (1 - x) <= y / (1 - y) :=
      div_le_div_of_cross_le h1x h1y (by nlinarith)
    have hlog_pos : 0 < Real.log (x / (1 - x)) := Real.log_pos hrat_ge1
    have hlog_le : Real.log (x / (1 - x)) <= Real.log (y / (1 - y)) :=
      Real.log_le_log (by linarith) hrat_le
    have hfac_nn : 0 <= 2 * r * (x - 1 / 2) := by nlinarith
    have hfac_le : 2 * r * (x - 1 / 2) <= 2 * r * (y - 1 / 2) := by nlinarith
    exact mul_le_mul hfac_le hlog_le hlog_pos.le (le_trans hfac_nn hfac_le)
  have hD0_exact : D 0 = (1 / 2 : Real) * Real.log (27 / 16 : Real) := by
    have hq0 : forall r : Real, q r 0 = 3 / 4 := fun r => by dsimp only [q]; norm_num
    have hh34 : h (3 / 4 : Real) = (1 / 4 : Real) * Real.log (27 / 16 : Real) := by
      dsimp only [h]
      have hl1 : Real.log (2 * (3 / 4 : Real)) = Real.log 3 - Real.log 2 := by
        rw [show (2 : Real) * (3 / 4 : Real) = 3 / 2 by norm_num, Real.log_div (by norm_num) (by norm_num)]
      have hl2 : Real.log (2 - 2 * (3 / 4 : Real)) = -Real.log 2 := by
        rw [show (2 : Real) - 2 * (3 / 4 : Real) = Inv.inv (2 : Real) by norm_num, Real.log_inv]
      have hl27 : Real.log (27 / 16 : Real) = 3 * Real.log 3 - 4 * Real.log 2 := by
        rw [Real.log_div (by norm_num) (by norm_num),
          show (27 : Real) = 3 ^ 3 by norm_num, show (16 : Real) = 2 ^ 4 by norm_num,
          Real.log_pow, Real.log_pow]
        push_cast; ring
      rw [hl1, hl2, hl27]; ring
    dsimp only [D]
    rw [hq0 r1, hq0 r2, hh34]; ring
  have hD0_lt : D 0 < 3 / 10 := by
    rw [hD0_exact]
    have h1 : Real.log (27 / 16 : Real) < Real.log ((13 / 10 : Real) ^ 2) :=
      Real.log_lt_log (by norm_num) (by norm_num)
    have h2 : Real.log ((13 / 10 : Real) ^ 2) = 2 * Real.log (13 / 10 : Real) := by
      rw [Real.log_pow]; push_cast; ring
    have h3 : Real.log (13 / 10 : Real) <= (13 / 10 : Real) - 1 :=
      Real.log_le_sub_one_of_pos (by norm_num)
    linarith
  have hep10_gt : (3 / 10 : Real) < ep (1 / 10) := by
    have hq1_ge : (7 / 10 : Real) <= q r1 (1 / 10) := by
      dsimp only [q, r1, eps]
      have hexp := Real.add_one_le_exp (-2 * (1 - (1 / 1000 : Real)) * (1 / 10 : Real))
      linarith
    have hq1_le : q r1 (1 / 10) <= 3 / 4 := (hq_bounds r1 (1 / 10) hr1_pos (by norm_num)).2
    have hq2_b := hq_bounds r2 (1 / 10) hr2_pos (by norm_num)
    have hterm2_pos : 0 < 2 * r2 * (q r2 (1 / 10) - 1 / 2) *
        Real.log (q r2 (1 / 10) / (1 - q r2 (1 / 10))) := by
      have h12 : 0 < 1 - q r2 (1 / 10) := by linarith [hq2_b.2]
      have hlog2 : 0 < Real.log (q r2 (1 / 10) / (1 - q r2 (1 / 10))) :=
        Real.log_pos ((one_lt_div h12).mpr (by linarith [hq2_b.1]))
      have hd2 : 0 < q r2 (1 / 10) - 1 / 2 := by linarith [hq2_b.1]
      positivity
    have hterm1_ge : 2 * r1 * ((7 / 10 : Real) - 1 / 2) * Real.log ((7 / 10 : Real) / (1 - 7 / 10)) <=
        2 * r1 * (q r1 (1 / 10) - 1 / 2) * Real.log (q r1 (1 / 10) / (1 - q r1 (1 / 10))) :=
      hterm_mono r1 hr1_pos (7 / 10) (q r1 (1 / 10)) (by norm_num) hq1_ge (by linarith)
    have hlog73 : (4 / 5 : Real) < Real.log (7 / 3 : Real) := by
      have hu_pos : 0 < Real.log (7 / 3 : Real) / 2 :=
        div_pos (Real.log_pos (by norm_num)) (by norm_num)
      have hth := tanh_mul_denom_lt hu_pos
      have hexp2 : Real.exp (2 * (Real.log (7 / 3 : Real) / 2)) = 7 / 3 := by
        rw [show 2 * (Real.log (7 / 3 : Real) / 2) = Real.log (7 / 3 : Real) by ring,
          Real.exp_log (by norm_num)]
      rw [hexp2] at hth
      linarith
    have hrat73 : (7 / 10 : Real) / (1 - 7 / 10) = 7 / 3 := by norm_num
    rw [hrat73] at hterm1_ge
    have hr1_val : r1 = 999 / 1000 := by dsimp only [r1, eps]; norm_num
    have hlb : (3 / 10 : Real) < 2 * r1 * ((7 / 10 : Real) - 1 / 2) * Real.log (7 / 3 : Real) := by
      rw [hr1_val]; linarith
    dsimp only [ep]
    linarith
  have hD0_lt_ep10 : D 0 < ep (1 / 10) := lt_trans hD0_lt hep10_gt
  have hIcc : forall t : Real, Membership.mem (Set.Icc (0 : Real) (1 / 10 : Real)) t ->
      0 < D t /\ D t <= D 0 /\ ep (1 / 10) <= ep t /\ D t <= ep t := by
    intro t ht
    have hq1_b := hq_bounds r1 t hr1_pos ht.1
    have hq2_b := hq_bounds r2 t hr2_pos ht.1
    have hDt_pos : 0 < D t := add_pos (hh_pos _ hq1_b.1 hq1_b.2) (hh_pos _ hq2_b.1 hq2_b.2)
    have hDt_le : D t <= D 0 := by
      have h1 : h (q r1 t) <= h (3 / 4 : Real) :=
        hh_strict.monotoneOn (Set.mem_Icc.mpr (And.intro hq1_b.1.le hq1_b.2))
          (Set.mem_Icc.mpr (And.intro (by norm_num) le_rfl)) hq1_b.2
      have h2 : h (q r2 t) <= h (3 / 4 : Real) :=
        hh_strict.monotoneOn (Set.mem_Icc.mpr (And.intro hq2_b.1.le hq2_b.2))
          (Set.mem_Icc.mpr (And.intro (by norm_num) le_rfl)) hq2_b.2
      have hq0_1 : q r1 0 = 3 / 4 := by dsimp only [q]; norm_num
      have hq0_2 : q r2 0 = 3 / 4 := by dsimp only [q]; norm_num
      dsimp only [D]; rw [hq0_1, hq0_2]; linarith
    have hep_ge : ep (1 / 10) <= ep t := by
      have hq1_ge : q r1 (1 / 10) <= q r1 t := by
        dsimp only [q]
        have hexp : Real.exp (-2 * r1 * (1 / 10)) <= Real.exp (-2 * r1 * t) :=
          Real.exp_le_exp.mpr (by nlinarith [ht.2])
        linarith
      have hq2_ge : q r2 (1 / 10) <= q r2 t := by
        dsimp only [q]
        have hexp : Real.exp (-2 * r2 * (1 / 10)) <= Real.exp (-2 * r2 * t) :=
          Real.exp_le_exp.mpr (by nlinarith [ht.2])
        linarith
      have ht1 := hterm_mono r1 hr1_pos (q r1 (1 / 10)) (q r1 t)
        (hq_bounds r1 (1 / 10) hr1_pos (by norm_num)).1 hq1_ge (lt_of_le_of_lt hq1_b.2 (by norm_num))
      have ht2 := hterm_mono r2 hr2_pos (q r2 (1 / 10)) (q r2 t)
        (hq_bounds r2 (1 / 10) hr2_pos (by norm_num)).1 hq2_ge (lt_of_le_of_lt hq2_b.2 (by norm_num))
      dsimp only [ep]; linarith
    exact And.intro hDt_pos (And.intro hDt_le (And.intro hep_ge (by linarith)))
  have hwLb_sq : wLb ^ 2 = 125 := by
    dsimp only [wLb, eps]
    rw [mul_pow, Real.sq_sqrt (by norm_num)]
    norm_num
  have h4D0_lt : 4 * D 0 < 125 := by linarith
  have hwLb_pos : 0 < wLb := by dsimp only [wLb, eps]; positivity
  have h2rt_lt : 2 * Real.sqrt (D 0) < wLb := by
    have hD0_nn : 0 <= D 0 := (hIcc 0 (Set.mem_Icc.mpr (And.intro le_rfl (by norm_num)))).1.le
    have hsq_lt : (2 * Real.sqrt (D 0)) ^ 2 < wLb ^ 2 := by
      rw [mul_pow, Real.sq_sqrt hD0_nn, hwLb_sq]; linarith
    nlinarith [Real.sqrt_nonneg (D 0)]
  exact And.intro hD_deriv (And.intro hIcc (And.intro hD0_lt_ep10
    (And.intro hwLb_sq (And.intro h4D0_lt h2rt_lt))))

/-- **Berezin Real-Part Star Product Exact `1 / (2 n)` Error Bound & Anticommuting Hermitian Zero Real Part**:
1. For any unit vector `x : Fin 4 -> Real` (`sum_mu x_mu^2 = 1`), any `n : Nat` (`1 <= n`), and
   any `i != j : Fin 4`, proves the exact error identity
   `|(1 - 1 / n) * (x i * x j) - x i * x j| = |x i * x j| / n`, sharp uniform bound
   `|x i * x j| / n <= 1 / (2 * n)` (strictly `< 5627 / (10000 * n)`), and exact attainment
   `|x_0 * x_1| / n = 1 / (2 * n)` at `(1 / sqrt 2, 1 / sqrt 2, 0, 0)`;
2. For any finite dimension `d : Nat` and any Hermitian anticommuting matrices
   `Gi, Gj : Matrix (Fin d) (Fin d) Complex` (`Gi^H = Gi`, `Gj^H = Gj`, `Gi * Gj + Gj * Gi = 0`),
   proves `Gi * Gj` is skew-Hermitian and for EVERY vector `psi : Fin d -> Complex`, the
   expectation value `star psi dotProduct ((Gi * Gj).mulVec psi)` has identically ZERO real part;
3. Instantiates (2) on the explicit `4 x 4` `Spin(4)` Dirac generators `diracGamma`, proving
   `berezinSymbol (diracGamma i * diracGamma j) spin4Spinor x = 0` for all `i != j` and all `x`. -/
theorem berezin_real_part_star_product_exact_half_over_n_bound :
    (forall (x : Fin 4 -> Real), Finset.sum Finset.univ (fun mu : Fin 4 => x mu ^ 2) = 1 ->
      forall (n : Nat), 1 <= n -> forall (i j : Fin 4), Ne i j ->
        abs ((1 - 1 / (n : Real)) * (x i * x j) - x i * x j) = abs (x i * x j) / (n : Real) /\
        abs (x i * x j) / (n : Real) <= 1 / (2 * (n : Real)) /\
        abs (x i * x j) / (n : Real) < 5627 / (10000 * (n : Real))) /\
    (let xWit : Fin 4 -> Real := fun mu => if mu = 0 \/ mu = 1 then 1 / Real.sqrt 2 else 0
     Finset.sum Finset.univ (fun mu : Fin 4 => xWit mu ^ 2) = 1 /\
     forall (n : Nat), 1 <= n -> abs (xWit 0 * xWit 1) / (n : Real) = 1 / (2 * (n : Real))) /\
    (forall {d : Nat} (Gi Gj : Matrix (Fin d) (Fin d) Complex),
      Gi.conjTranspose = Gi -> Gj.conjTranspose = Gj -> Gi * Gj + Gj * Gi = 0 ->
      (Gi * Gj).conjTranspose = -(Gi * Gj) /\
      forall psi : Fin d -> Complex, (dotProduct (star psi) ((Gi * Gj).mulVec psi)).re = 0) /\
    ((forall i : Fin 4, (diracGamma i).conjTranspose = diracGamma i) /\
     (forall i j : Fin 4, Ne i j -> diracGamma i * diracGamma j + diracGamma j * diracGamma i = 0) /\
     (forall i j : Fin 4, Ne i j -> forall psi : Fin 4 -> Complex,
       (dotProduct (star psi) ((diracGamma i * diracGamma j).mulVec psi)).re = 0) /\
     (forall i j : Fin 4, Ne i j -> forall x : Fin 4 -> Real,
       berezinSymbol (diracGamma i * diracGamma j) spin4Spinor x = 0)) := by
  have hpart1 : forall (x : Fin 4 -> Real), Finset.sum Finset.univ (fun mu : Fin 4 => x mu ^ 2) = 1 ->
      forall (n : Nat), 1 <= n -> forall (i j : Fin 4), Ne i j ->
        abs ((1 - 1 / (n : Real)) * (x i * x j) - x i * x j) = abs (x i * x j) / (n : Real) /\
        abs (x i * x j) / (n : Real) <= 1 / (2 * (n : Real)) /\
        abs (x i * x j) / (n : Real) < 5627 / (10000 * (n : Real)) := by
    intro x hx n hn i j hij
    have hn_pos : (0 : Real) < (n : Real) := by exact_mod_cast hn
    have herr : abs ((1 - 1 / (n : Real)) * (x i * x j) - x i * x j) = abs (x i * x j) / (n : Real) := by
      have hsimp : (1 - 1 / (n : Real)) * (x i * x j) - x i * x j = -(x i * x j / (n : Real)) := by ring
      rw [hsimp, abs_neg, abs_div, abs_of_pos hn_pos]
    have hsum_pair : x i ^ 2 + x j ^ 2 <= 1 := by
      have hle_sum : Finset.sum ({i, j} : Finset (Fin 4)) (fun mu : Fin 4 => x mu ^ 2) <=
          Finset.sum Finset.univ (fun mu : Fin 4 => x mu ^ 2) :=
        Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) (fun mu _ _ => sq_nonneg (x mu))
      rw [Finset.sum_pair hij, hx] at hle_sum
      exact hle_sum
    have hprod_le : abs (x i * x j) <= 1 / 2 := by
      rw [abs_mul]
      have hsq : 0 <= (abs (x i) - abs (x j)) ^ 2 := sq_nonneg _
      have h1 : abs (x i) ^ 2 = x i ^ 2 := sq_abs (x i)
      have h2 : abs (x j) ^ 2 = x j ^ 2 := sq_abs (x j)
      nlinarith
    have hle : abs (x i * x j) / (n : Real) <= 1 / (2 * (n : Real)) := by
      have h := div_le_div_of_nonneg_right hprod_le hn_pos.le
      have heq : (1 / 2 : Real) / (n : Real) = 1 / (2 * (n : Real)) := by ring
      linarith
    have hlt : abs (x i * x j) / (n : Real) < 5627 / (10000 * (n : Real)) := by
      have hgap : (1 / (2 * (n : Real))) < 5627 / (10000 * (n : Real)) := by
        have hdiff : 5627 / (10000 * (n : Real)) - 1 / (2 * (n : Real)) = 627 / (10000 * (n : Real)) := by
          field_simp [hn_pos.ne']; ring
        have hpos : 0 < 627 / (10000 * (n : Real)) := by positivity
        linarith
      exact lt_of_le_of_lt hle hgap
    exact And.intro herr (And.intro hle hlt)
  have hpart2 :
      let xWit : Fin 4 -> Real := fun mu => if mu = 0 \/ mu = 1 then 1 / Real.sqrt 2 else 0
      Finset.sum Finset.univ (fun mu : Fin 4 => xWit mu ^ 2) = 1 /\
      forall (n : Nat), 1 <= n -> abs (xWit 0 * xWit 1) / (n : Real) = 1 / (2 * (n : Real)) := by
    intro xWit
    have hrt2_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    have hsq_half : (1 / Real.sqrt 2 : Real) ^ 2 = 1 / 2 := by rw [div_pow, one_pow, hrt2_sq]
    have hsum1 : Finset.sum Finset.univ (fun mu : Fin 4 => xWit mu ^ 2) = 1 := by
      rw [Fin.sum_univ_four]
      have h0 : xWit 0 = 1 / Real.sqrt 2 := by simp [xWit]
      have h1 : xWit 1 = 1 / Real.sqrt 2 := by simp [xWit]
      have h2 : xWit 2 = 0 := by simp [xWit]
      have h3 : xWit 3 = 0 := by simp [xWit]
      rw [h0, h1, h2, h3, hsq_half]; norm_num
    refine And.intro hsum1 ?_
    intro n hn
    have h0 : xWit 0 = 1 / Real.sqrt 2 := by simp [xWit]
    have h1 : xWit 1 = 1 / Real.sqrt 2 := by simp [xWit]
    rw [h0, h1, <- sq, hsq_half, abs_of_pos (by norm_num : (0 : Real) < 1 / 2)]
    ring
  have hpart3 : forall {d : Nat} (Gi Gj : Matrix (Fin d) (Fin d) Complex),
      Gi.conjTranspose = Gi -> Gj.conjTranspose = Gj -> Gi * Gj + Gj * Gi = 0 ->
      (Gi * Gj).conjTranspose = -(Gi * Gj) /\
      forall psi : Fin d -> Complex, (dotProduct (star psi) ((Gi * Gj).mulVec psi)).re = 0 := by
    intro d Gi Gj hGi hGj hanti
    have hskew : (Gi * Gj).conjTranspose = -(Gi * Gj) := by
      rw [Matrix.conjTranspose_mul, hGi, hGj]
      exact eq_neg_of_add_eq_zero_right hanti
    refine And.intro hskew ?_
    intro psi
    set M : Matrix (Fin d) (Fin d) Complex := Gi * Gj
    have hstar : star (dotProduct (star psi) (M.mulVec psi)) =
        dotProduct (star psi) (M.conjTranspose.mulVec psi) := by
      have hL : dotProduct (star psi) (M.mulVec psi) =
          Finset.sum Finset.univ (fun a : Fin d => Finset.sum Finset.univ (fun b : Fin d =>
            star (psi a) * (M a b * psi b))) := by
        simp only [Matrix.mulVec, dotProduct, Pi.star_apply]
        refine Finset.sum_congr rfl (fun a _ => ?_)
        rw [Finset.mul_sum]
      have hR : dotProduct (star psi) (M.conjTranspose.mulVec psi) =
          Finset.sum Finset.univ (fun b : Fin d => Finset.sum Finset.univ (fun a : Fin d =>
            star (psi b) * (star (M a b) * psi a))) := by
        simp only [Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, Pi.star_apply]
        refine Finset.sum_congr rfl (fun b _ => ?_)
        rw [Finset.mul_sum]
      rw [hL, hR, star_sum]
      simp_rw [star_sum, star_mul, star_star]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl (fun b _ => Finset.sum_congr rfl (fun a _ => by ring))
    have hneg : star (dotProduct (star psi) (M.mulVec psi)) = -(dotProduct (star psi) (M.mulVec psi)) := by
      rw [hstar, hskew, Matrix.neg_mulVec, dotProduct_neg]
    have hre := congrArg Complex.re hneg
    simp only [Complex.star_def, Complex.conj_re, Complex.neg_re] at hre
    linarith
  have hgamma_herm : forall i : Fin 4, (diracGamma i).conjTranspose = diracGamma i := by
    intro i; ext a b
    fin_cases i <;> fin_cases a <;> fin_cases b <;> simp [diracGamma, Matrix.conjTranspose_apply]
  have hgamma_anti : forall i j : Fin 4, Ne i j ->
      diracGamma i * diracGamma j + diracGamma j * diracGamma i = 0 := by
    let castC : Matrix (Fin 4) (Fin 4) Int -> Matrix (Fin 4) (Fin 4) Complex :=
      fun A => RingHom.mapMatrix (Int.castRingHom Complex) A
    let gamInt : Fin 4 -> Matrix (Fin 4) (Fin 4) Int := fun mu i j =>
      match mu.val, i.val, j.val with
      | 0, 0, 2 => 1 | 0, 1, 3 => 1 | 0, 2, 0 => 1 | 0, 3, 1 => 1
      | 1, 0, 3 => 1 | 1, 1, 2 => 1 | 1, 2, 1 => -1 | 1, 3, 0 => -1
      | 2, 0, 3 => 1 | 2, 1, 2 => -1 | 2, 2, 1 => -1 | 2, 3, 0 => 1
      | 3, 0, 2 => 1 | 3, 1, 3 => -1 | 3, 2, 0 => -1 | 3, 3, 1 => 1
      | _, _, _ => 0
    have hanti_int : forall i j : Fin 4, Ne i j -> gamInt i * gamInt j + gamInt j * gamInt i = 0 := by decide
    have hfact : forall mu : Fin 4, diracGamma mu =
        HSMul.hSMul (if mu.val = 0 \/ mu.val = 2 then (1 : Complex) else Complex.I) (castC (gamInt mu)) := by
      intro mu; ext a b
      change diracGamma mu a b =
        (if mu.val = 0 \/ mu.val = 2 then (1 : Complex) else Complex.I) * ((gamInt mu a b : Int) : Complex)
      unfold diracGamma gamInt
      split <;> simp [*]
    intro i j hij
    rw [hfact i, hfact j, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
      smul_smul, smul_smul]
    set ci : Complex := if i.val = 0 \/ i.val = 2 then (1 : Complex) else Complex.I
    set cj : Complex := if j.val = 0 \/ j.val = 2 then (1 : Complex) else Complex.I
    rw [mul_comm cj ci, <- smul_add]
    have hmap : castC (gamInt i) * castC (gamInt j) + castC (gamInt j) * castC (gamInt i) =
        castC (gamInt i * gamInt j + gamInt j * gamInt i) := by
      dsimp only [castC]
      rw [<- map_mul, <- map_mul, <- map_add]
    rw [hmap, hanti_int i j hij]
    dsimp only [castC]
    rw [map_zero, smul_zero]
  have hgamma_re : forall i j : Fin 4, Ne i j -> forall psi : Fin 4 -> Complex,
      (dotProduct (star psi) ((diracGamma i * diracGamma j).mulVec psi)).re = 0 :=
    fun i j hij psi => (hpart3 (diracGamma i) (diracGamma j) (hgamma_herm i) (hgamma_herm j) (hgamma_anti i j hij)).2 psi
  have hgamma_ber : forall i j : Fin 4, Ne i j -> forall x : Fin 4 -> Real,
      berezinSymbol (diracGamma i * diracGamma j) spin4Spinor x = 0 := by
    intro i j hij x
    have hEq : berezinSymbol (diracGamma i * diracGamma j) spin4Spinor x =
        (dotProduct (star (spin4Spinor x)) ((diracGamma i * diracGamma j).mulVec (spin4Spinor x))).re := by
      unfold berezinSymbol
      congr 1
      simp only [Matrix.mulVec, dotProduct, Pi.star_apply]
      refine Finset.sum_congr rfl (fun a _ => ?_)
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl (fun b _ => by ring)
    rw [hEq]
    exact hgamma_re i j hij (spin4Spinor x)
  exact And.intro hpart1 (And.intro hpart2 (And.intro hpart3
    (And.intro hgamma_herm (And.intro hgamma_anti (And.intro hgamma_re hgamma_ber)))))

/-- **All-`n` Static Equal-Radius Fuzzy `S^3_n` Background-Field-Gauge Eigenvalue Floor `-4 n`**:
For all `n : Nat` (`1 <= n`) and doubled half-integer `SO(4)` spins `p, q : Nat` with `p + q <= 2 * n`,
setting `jp := (p : Real) / 2`, `jm := (q : Real) / 2`, `c := ((p : Real) + (q : Real)) / 2`,
`d := ((p : Real) - (q : Real)) / 2`, and quadratic `SO(4)` Casimir
`C4(x, y) := 2 * (x * (x + 1) + y * (y + 1))`:
1. `C4 jp jm = c * (c + 2) + d^2`, and across all four vector-product channels `(sp, sm) in {+1, -1}^2`,
   the half-shift `(1 / 2) * (C4(jp + sp / 2, jm + sm / 2) - C4(jp, jm) - 3) <= c`, with exact
   equality on `(sp, sm) = (+1, +1)`;
2. Therefore, for EVERY `L >= 4 * (c + abs d)` and all four channels `(sp, sm) in {+1, -1}^2`,
   `L - 4 * (C4(jp + sp / 2, jm + sm / 2) - C4(jp, jm) - 3) >= 4 * (abs d - c) >= -4 * c >= -4 * n`;
3. Exact attainment `-4 * n` holds at `p = q = n` (`c = n, d = 0`), `L = 4 * n`, channel `(+1, +1)`. -/
theorem fuzzy_s3_static_equal_radius_lambda_min_minus_4n_bound :
    let C4 : Real -> Real -> Real := fun jp jm => 2 * (jp * (jp + 1) + jm * (jm + 1))
    (forall (n p q : Nat), 1 <= n -> p + q <= 2 * n ->
      let jp : Real := (p : Real) / 2
      let jm : Real := (q : Real) / 2
      let c : Real := ((p : Real) + (q : Real)) / 2
      let d : Real := ((p : Real) - (q : Real)) / 2
      C4 jp jm = c * (c + 2) + d ^ 2 /\
      (forall sp sm : Real, (sp = 1 \/ sp = -1) -> (sm = 1 \/ sm = -1) ->
        (1 / 2 : Real) * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3) <= c) /\
      (1 / 2 : Real) * (C4 (jp + 1 / 2) (jm + 1 / 2) - C4 jp jm - 3) = c /\
      (forall (L sp sm : Real), 4 * (c + abs d) <= L ->
        (sp = 1 \/ sp = -1) -> (sm = 1 \/ sm = -1) ->
        -(4 : Real) * (n : Real) <= -(4 : Real) * c /\
        -(4 : Real) * c <= 4 * (abs d - c) /\
        4 * (abs d - c) <= L - 4 * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3) /\
        -(4 : Real) * (n : Real) <= L - 4 * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3))) /\
    (forall n : Nat, 1 <= n ->
      let jp : Real := (n : Real) / 2
      let jm : Real := (n : Real) / 2
      let c : Real := ((n : Real) + (n : Real)) / 2
      let d : Real := ((n : Real) - (n : Real)) / 2
      let L : Real := 4 * (n : Real)
      n + n <= 2 * n /\ c = (n : Real) /\ d = 0 /\ L = 4 * (c + abs d) /\
      L - 4 * (C4 (jp + 1 / 2) (jm + 1 / 2) - C4 jp jm - 3) = -(4 : Real) * (n : Real)) := by
  intro C4
  constructor
  { intro n p q _ hpq jp jm c d
    have hp_nn : (0 : Real) <= (p : Real) := Nat.cast_nonneg p
    have hq_nn : (0 : Real) <= (q : Real) := Nat.cast_nonneg q
    have hcn : c <= (n : Real) := by
      have hpqR : (p : Real) + (q : Real) <= 2 * (n : Real) := by exact_mod_cast hpq
      dsimp only [c]; linarith
    have hc4_cd : C4 jp jm = c * (c + 2) + d ^ 2 := by
      dsimp only [C4, jp, jm, c, d]; ring
    have hshift_ub : forall sp sm : Real, (sp = 1 \/ sp = -1) -> (sm = 1 \/ sm = -1) ->
        (1 / 2 : Real) * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3) <= c := by
      intro sp sm hsp hsm
      rcases hsp with rfl | rfl <;> rcases hsm with rfl | rfl <;>
        (dsimp only [C4, jp, jm, c]; linarith)
    have hshift_eq : (1 / 2 : Real) * (C4 (jp + 1 / 2) (jm + 1 / 2) - C4 jp jm - 3) = c := by
      dsimp only [C4, jp, jm, c]; ring
    have hbfg : forall (L sp sm : Real), 4 * (c + abs d) <= L ->
        (sp = 1 \/ sp = -1) -> (sm = 1 \/ sm = -1) ->
        -(4 : Real) * (n : Real) <= -(4 : Real) * c /\
        -(4 : Real) * c <= 4 * (abs d - c) /\
        4 * (abs d - c) <= L - 4 * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3) /\
        -(4 : Real) * (n : Real) <= L - 4 * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3) := by
      intro L sp sm hL hsp hsm
      have hsh := hshift_ub sp sm hsp hsm
      have h1 : -(4 : Real) * (n : Real) <= -(4 : Real) * c := by linarith
      have h2 : -(4 : Real) * c <= 4 * (abs d - c) := by linarith [abs_nonneg d]
      have h3 : 4 * (abs d - c) <= L - 4 * (C4 (jp + sp / 2) (jm + sm / 2) - C4 jp jm - 3) := by linarith
      exact And.intro h1 (And.intro h2 (And.intro h3 (by linarith)))
    exact And.intro hc4_cd (And.intro hshift_ub (And.intro hshift_eq hbfg)) }
  { intro n _ jp jm c d L
    have hc : c = (n : Real) := by dsimp only [c]; ring
    have hd : d = 0 := by dsimp only [d]; ring
    have hL : L = 4 * (c + abs d) := by rw [hc, hd, abs_zero]; dsimp only [L]; ring
    have hatt : L - 4 * (C4 (jp + 1 / 2) (jm + 1 / 2) - C4 jp jm - 3) = -(4 : Real) * (n : Real) := by
      dsimp only [L, C4, jp, jm]; ring
    exact And.intro (by omega) (And.intro hc (And.intro hd (And.intro hL hatt))) }

/-- **All-`n` `so(5)` Branching, Casimir Saturation Bound, Alternating Chirality Trace & Full-Adjoint 16F `SU(N)` Yukawa Nullity Formula**:
Proves all four exact all-`n` (`n : Nat`) algebraic identities of fuzzy `S^3_n`:
1. Cleared-denominator `so(5)` `End(Sym^n C^4)` dimension sum (in `Nat`):
   `6 * sum_{a=0}^n sum_{b=0}^a (a - b + 1)(a + b + 2)(2 a + 3)(2 b + 1) = ((n + 1)(n + 2)(n + 3))^2`
   and exact quotient `sum_{a=0}^n sum_{b=0}^a ((a - b + 1)(a + b + 2)(2 a + 3)(2 b + 1) / 6) = (Nat.choose (n + 3) 3)^2`;
2. Exact `so(5) downarrow so(4)` Casimir saturation bound (in `Real`):
   for `0 <= b <= a`, `b <= c <= a`, `abs d <= b`, and chiral spinor shifts `s1, s2 in {+1/2, -1/2}`,
   `C4(c + s1, d + s2) <= C5(a, b) + 3 / 2` where `C5(a, b) = a(a + 3) + b(b + 1)` and
   `C4(x, y) = x(x + 2) + y^2`, with exact attainment at `(a + 1/2, +(b + 1/2))` and `(a + 1/2, -(b + 1/2))`;
3. Exact alternating chirality trace identity (in `Int`):
   for all `a, b : Nat` with `b <= a`,
   `2 * sum_{c in Icc b a} sum_{d in Icc (-(b : Int)) (b : Int)} (-1)^(((c : Int) + d).natAbs) * (((c : Int) + 1)^2 - d^2) = (-1)^(a + b) * ((a : Int) + (b : Int) + 2) * ((a : Int) - (b : Int) + 1)`;
4. Exact all-`n` full-adjoint 16F `SU(N)` Yukawa nullity closed form (in `Nat`, cleared factor `3`):
   `3 * (8 * sum_{a=0}^n sum_{b=0}^a (a + b + 2)(a - b + 1) - 16) = 4 * (n + 1) * (n + 2)^2 * (n + 3) - 48`,
   exact quotient form `8 * sum_{a=0}^n sum_{b=0}^a (a + b + 2)(a - b + 1) - 16 = (4 * (n + 1) * (n + 2)^2 * (n + 3) - 48) / 3`,
   and concrete values `80, 304, 784, 1664, 3120` at `n = 1, 2, 3, 4, 5`. -/
theorem fuzzy_s3_so5_branching_and_all_n_16f_yukawa_nullity_formula :
    (forall n : Nat,
      6 * Finset.sum (Finset.range (n + 1)) (fun a =>
        Finset.sum (Finset.range (a + 1)) (fun b =>
          (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1))) =
        ((n + 1) * (n + 2) * (n + 3)) ^ 2 /\
      Finset.sum (Finset.range (n + 1)) (fun a =>
        Finset.sum (Finset.range (a + 1)) (fun b =>
          (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1) / 6)) =
        (Nat.choose (n + 3) 3) ^ 2) /\
    (let C5 : Real -> Real -> Real := fun a b => a * (a + 3) + b * (b + 1)
     let C4 : Real -> Real -> Real := fun x y => x * (x + 2) + y ^ 2
     forall (a b c d s1 s2 : Real),
       0 <= b -> b <= a -> b <= c -> c <= a -> abs d <= b ->
       (s1 = (1 / 2 : Real) \/ s1 = -(1 / 2 : Real)) ->
       (s2 = (1 / 2 : Real) \/ s2 = -(1 / 2 : Real)) ->
       C4 (c + s1) (d + s2) <= C5 a b + (3 / 2 : Real) /\
       C4 (a + (1 / 2 : Real)) (b + (1 / 2 : Real)) = C5 a b + (3 / 2 : Real) /\
       C4 (a + (1 / 2 : Real)) (-(b + (1 / 2 : Real))) = C5 a b + (3 / 2 : Real)) /\
    (forall (a b : Nat), b <= a ->
      2 * Finset.sum (Finset.Icc b a) (fun c =>
        Finset.sum (Finset.Icc (-(b : Int)) (b : Int)) (fun d =>
          (-1 : Int) ^ ((c : Int) + d).natAbs * (((c : Int) + 1) ^ 2 - d ^ 2))) =
        (-1 : Int) ^ (a + b) * ((a : Int) + (b : Int) + 2) * ((a : Int) - (b : Int) + 1)) /\
    ((forall n : Nat,
        16 <= 8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) /\
        3 * (8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16) =
          4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48 /\
        8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16 =
          (4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48) / 3) /\
     (let nullity : Nat -> Nat := fun n =>
        8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16
      nullity 1 = 80 /\ nullity 2 = 304 /\ nullity 3 = 784 /\ nullity 4 = 1664 /\ nullity 5 = 3120)) := by
  have hpart1 : forall n : Nat,
      6 * Finset.sum (Finset.range (n + 1)) (fun a =>
        Finset.sum (Finset.range (a + 1)) (fun b =>
          (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1))) =
        ((n + 1) * (n + 2) * (n + 3)) ^ 2 /\
      Finset.sum (Finset.range (n + 1)) (fun a =>
        Finset.sum (Finset.range (a + 1)) (fun b =>
          (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1) / 6)) =
        (Nat.choose (n + 3) 3) ^ 2 := by
    have hinnerZ : forall (a k : Nat),
        2 * Finset.sum (Finset.range (k + 1)) (fun b : Nat =>
          ((a : Int) - (b : Int) + 1) * ((a : Int) + (b : Int) + 2) * (2 * (b : Int) + 1)) =
          ((k : Int) + 1) ^ 2 * (2 * ((a : Int) + 1) * ((a : Int) + 2) - (k : Int) * ((k : Int) + 2)) := by
      intro a k
      induction k with
      | zero => simp; ring
      | succ m ih =>
        rw [Finset.sum_range_succ, mul_add, ih]
        push_cast; ring
    have hinnerN : forall a : Nat,
        2 * Finset.sum (Finset.range (a + 1)) (fun b =>
          (a - b + 1) * (a + b + 2) * (2 * b + 1)) = (a + 1) ^ 2 * (a + 2) ^ 2 := by
      intro a
      have hZ : ((2 * Finset.sum (Finset.range (a + 1)) (fun b =>
            (a - b + 1) * (a + b + 2) * (2 * b + 1)) : Nat) : Int) =
          (((a + 1) ^ 2 * (a + 2) ^ 2 : Nat) : Int) := by
        push_cast
        have hcongr : Finset.sum (Finset.range (a + 1)) (fun b : Nat =>
              (((a - b : Nat) : Int) + 1) * ((a : Int) + (b : Int) + 2) * (2 * (b : Int) + 1)) =
            Finset.sum (Finset.range (a + 1)) (fun b : Nat =>
              ((a : Int) - (b : Int) + 1) * ((a : Int) + (b : Int) + 2) * (2 * (b : Int) + 1)) := by
          refine Finset.sum_congr rfl (fun b hb => ?_)
          have hba : b <= a := Nat.lt_succ_iff.mp (Finset.mem_range.mp hb)
          rw [Int.ofNat_sub hba]
        rw [hcongr, hinnerZ a a]
        ring
      exact_mod_cast hZ
    have h6_sum : forall n : Nat,
        6 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b =>
            (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1))) =
          ((n + 1) * (n + 2) * (n + 3)) ^ 2 := by
      intro n
      induction n with
      | zero => decide
      | succ m ih =>
        rw [Finset.sum_range_succ, mul_add, ih]
        have hrow : 6 * Finset.sum (Finset.range (m + 1 + 1)) (fun b =>
              (m + 1 - b + 1) * (m + 1 + b + 2) * (2 * (m + 1) + 3) * (2 * b + 1)) =
            3 * (2 * (m + 1) + 3) * (2 * Finset.sum (Finset.range (m + 1 + 1)) (fun b =>
              (m + 1 - b + 1) * (m + 1 + b + 2) * (2 * b + 1))) := by
          rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
          refine Finset.sum_congr rfl (fun b _ => by ring)
        rw [hrow, hinnerN (m + 1)]
        ring
    have h6dvd : forall a b : Nat, b <= a ->
        Dvd.dvd 6 ((a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1)) := by
      intro a b hba
      have hdvd2 : Dvd.dvd 2 ((a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1)) := by
        by_cases h1 : (a - b + 1) % 2 = 0
        { exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (Nat.dvd_of_mod_eq_zero h1) _) _) _ }
        { have h2 : (a + b + 2) % 2 = 0 := by omega
          exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (dvd_mul_of_dvd_right (Nat.dvd_of_mod_eq_zero h2) _) _) _ }
      have hdvd3 : Dvd.dvd 3 ((a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1)) := by
        have ha3 : a % 3 = 0 \/ a % 3 = 1 \/ a % 3 = 2 := by omega
        have hb3 : b % 3 = 0 \/ b % 3 = 1 \/ b % 3 = 2 := by omega
        rcases ha3 with hA | hA | hA
        { have h : (2 * a + 3) % 3 = 0 := by omega
          exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_right (Nat.dvd_of_mod_eq_zero h) _) _ }
        { rcases hb3 with hB | hB | hB
          { have h : (a + b + 2) % 3 = 0 := by omega
            exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (dvd_mul_of_dvd_right (Nat.dvd_of_mod_eq_zero h) _) _) _ }
          { have h : (2 * b + 1) % 3 = 0 := by omega
            exact dvd_mul_of_dvd_right (Nat.dvd_of_mod_eq_zero h) _ }
          { have h : (a - b + 1) % 3 = 0 := by omega
            exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (Nat.dvd_of_mod_eq_zero h) _) _) _ } }
        { rcases hb3 with hB | hB | hB
          { have h : (a - b + 1) % 3 = 0 := by omega
            exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (Nat.dvd_of_mod_eq_zero h) _) _) _ }
          { have h : (2 * b + 1) % 3 = 0 := by omega
            exact dvd_mul_of_dvd_right (Nat.dvd_of_mod_eq_zero h) _ }
          { have h : (a + b + 2) % 3 = 0 := by omega
            exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_left (dvd_mul_of_dvd_right (Nat.dvd_of_mod_eq_zero h) _) _) _ } }
      exact (show Nat.Coprime 2 3 by decide).mul_dvd_of_dvd_of_dvd hdvd2 hdvd3
    intro n
    refine And.intro (h6_sum n) ?_
    have hmul6 : 6 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b =>
            (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1) / 6)) =
        Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b =>
            (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1))) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl (fun a _ => ?_)
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl (fun b hb => ?_)
      have hba : b <= a := Nat.lt_succ_iff.mp (Finset.mem_range.mp hb)
      exact Nat.mul_div_cancel' (h6dvd a b hba)
    have hch : 6 * Nat.choose (n + 3) 3 = (n + 1) * (n + 2) * (n + 3) :=
      (fuzzy_s3_casimir_hilbert_dim_and_bfg_tachyon 1 1 0 (by norm_num) (by norm_num)).1 n |>.1
    have h36 : 36 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b =>
            (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1) / 6)) =
        36 * (Nat.choose (n + 3) 3) ^ 2 := by
      calc 36 * Finset.sum (Finset.range (n + 1)) (fun a =>
              Finset.sum (Finset.range (a + 1)) (fun b =>
                (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1) / 6))
          = 6 * (6 * Finset.sum (Finset.range (n + 1)) (fun a =>
              Finset.sum (Finset.range (a + 1)) (fun b =>
                (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1) / 6))) := by ring
        _ = 6 * Finset.sum (Finset.range (n + 1)) (fun a =>
              Finset.sum (Finset.range (a + 1)) (fun b =>
                (a - b + 1) * (a + b + 2) * (2 * a + 3) * (2 * b + 1))) := by rw [hmul6]
        _ = ((n + 1) * (n + 2) * (n + 3)) ^ 2 := h6_sum n
        _ = (6 * Nat.choose (n + 3) 3) ^ 2 := by rw [<- hch]
        _ = 36 * (Nat.choose (n + 3) 3) ^ 2 := by ring
    omega
  have hpart2 :
      let C5 : Real -> Real -> Real := fun a b => a * (a + 3) + b * (b + 1)
      let C4 : Real -> Real -> Real := fun x y => x * (x + 2) + y ^ 2
      forall (a b c d s1 s2 : Real),
        0 <= b -> b <= a -> b <= c -> c <= a -> abs d <= b ->
        (s1 = (1 / 2 : Real) \/ s1 = -(1 / 2 : Real)) ->
        (s2 = (1 / 2 : Real) \/ s2 = -(1 / 2 : Real)) ->
        C4 (c + s1) (d + s2) <= C5 a b + (3 / 2 : Real) /\
        C4 (a + (1 / 2 : Real)) (b + (1 / 2 : Real)) = C5 a b + (3 / 2 : Real) /\
        C4 (a + (1 / 2 : Real)) (-(b + (1 / 2 : Real))) = C5 a b + (3 / 2 : Real) := by
    intro C5 C4 a b c d s1 s2 hb0 hba hbc hca hd hs1 hs2
    have hdb : -b <= d /\ d <= b := abs_le.mp hd
    have hbound : C4 (c + s1) (d + s2) <= C5 a b + (3 / 2 : Real) := by
      rcases hs1 with rfl | rfl <;> rcases hs2 with rfl | rfl <;>
        (dsimp only [C4, C5]; nlinarith)
    have heq1 : C4 (a + (1 / 2 : Real)) (b + (1 / 2 : Real)) = C5 a b + (3 / 2 : Real) := by
      dsimp only [C4, C5]; ring
    have heq2 : C4 (a + (1 / 2 : Real)) (-(b + (1 / 2 : Real))) = C5 a b + (3 / 2 : Real) := by
      dsimp only [C4, C5]; ring
    exact And.intro hbound (And.intro heq1 heq2)
  have hpart3 : forall (a b : Nat), b <= a ->
      2 * Finset.sum (Finset.Icc b a) (fun c =>
        Finset.sum (Finset.Icc (-(b : Int)) (b : Int)) (fun d =>
          (-1 : Int) ^ ((c : Int) + d).natAbs * (((c : Int) + 1) ^ 2 - d ^ 2))) =
        (-1 : Int) ^ (a + b) * ((a : Int) + (b : Int) + 2) * ((a : Int) - (b : Int) + 1) := by
    have hneg1_mod : forall k : Nat, (-1 : Int) ^ k = if k % 2 = 0 then 1 else -1 := by
      intro k
      induction k with
      | zero => simp
      | succ m ih =>
        rw [pow_succ, ih]
        split_ifs <;> omega
    have hneg1_add : forall x y : Int,
        (-1 : Int) ^ (x + y).natAbs = (-1 : Int) ^ x.natAbs * (-1 : Int) ^ y.natAbs := by
      intro x y
      rw [hneg1_mod, hneg1_mod, hneg1_mod]
      split_ifs <;> omega
    have hinner_d : forall b : Nat,
        Finset.sum (Finset.Icc (-(b : Int)) (b : Int)) (fun d => (-1 : Int) ^ d.natAbs) = (-1 : Int) ^ b /\
        Finset.sum (Finset.Icc (-(b : Int)) (b : Int)) (fun d => (-1 : Int) ^ d.natAbs * d ^ 2) =
          (-1 : Int) ^ b * (b : Int) * ((b : Int) + 1) := by
      intro b
      induction b with
      | zero => simp
      | succ m ih =>
        have hsplit : Finset.Icc (-((m + 1 : Nat) : Int)) ((m + 1 : Nat) : Int) =
            insert (-((m + 1 : Nat) : Int)) (insert ((m + 1 : Nat) : Int) (Finset.Icc (-(m : Int)) (m : Int))) := by
          ext x
          simp only [Finset.mem_Icc, Finset.mem_insert]
          omega
        have hnot1 : Not (Membership.mem (insert ((m + 1 : Nat) : Int) (Finset.Icc (-(m : Int)) (m : Int))) (-((m + 1 : Nat) : Int))) := by
          simp only [Finset.mem_insert, Finset.mem_Icc]; omega
        have hnot2 : Not (Membership.mem (Finset.Icc (-(m : Int)) (m : Int)) ((m + 1 : Nat) : Int)) := by
          simp only [Finset.mem_Icc]; omega
        have h1 : Finset.sum (Finset.Icc (-((m + 1 : Nat) : Int)) ((m + 1 : Nat) : Int))
            (fun d => (-1 : Int) ^ d.natAbs) = (-1 : Int) ^ (m + 1) := by
          rw [hsplit, Finset.sum_insert hnot1, Finset.sum_insert hnot2, ih.1,
            Int.natAbs_neg, Int.natAbs_natCast, pow_succ]
          ring
        have h2 : Finset.sum (Finset.Icc (-((m + 1 : Nat) : Int)) ((m + 1 : Nat) : Int))
            (fun d => (-1 : Int) ^ d.natAbs * d ^ 2) =
            (-1 : Int) ^ (m + 1) * ((m + 1 : Nat) : Int) * (((m + 1 : Nat) : Int) + 1) := by
          rw [hsplit, Finset.sum_insert hnot1, Finset.sum_insert hnot2, ih.2,
            Int.natAbs_neg, Int.natAbs_natCast, pow_succ]
          push_cast; ring
        exact And.intro h1 h2
    have hinner_c : forall (c b : Nat),
        Finset.sum (Finset.Icc (-(b : Int)) (b : Int)) (fun d =>
          (-1 : Int) ^ ((c : Int) + d).natAbs * (((c : Int) + 1) ^ 2 - d ^ 2)) =
          (-1 : Int) ^ (c + b) * (((c : Int) + 1) ^ 2 - (b : Int) * ((b : Int) + 1)) := by
      intro c b
      have hterm : forall d : Int,
          (-1 : Int) ^ ((c : Int) + d).natAbs * (((c : Int) + 1) ^ 2 - d ^ 2) =
          (-1 : Int) ^ c * (((c : Int) + 1) ^ 2 * (-1 : Int) ^ d.natAbs - (-1 : Int) ^ d.natAbs * d ^ 2) := by
        intro d
        rw [hneg1_add, Int.natAbs_natCast]; ring
      simp_rw [hterm]
      rw [<- Finset.mul_sum, Finset.sum_sub_distrib, <- Finset.mul_sum, (hinner_d b).1, (hinner_d b).2, pow_add]
      ring
    intro a b hba
    induction a, hba using Nat.le_induction with
    | base =>
      simp only [Finset.Icc_self, Finset.sum_singleton]
      rw [hinner_c b b]
      ring
    | succ m hm ih =>
      have hsplit : Finset.Icc b (m + 1) = insert (m + 1) (Finset.Icc b m) := by
        ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
      have hnot : Not (Membership.mem (Finset.Icc b m) (m + 1)) := by
        simp only [Finset.mem_Icc]; omega
      rw [hsplit, Finset.sum_insert hnot, mul_add, ih, hinner_c (m + 1) b]
      have hpow : (-1 : Int) ^ (m + 1 + b) = -((-1 : Int) ^ (m + b)) := by
        rw [show m + 1 + b = (m + b) + 1 by omega, pow_succ]; ring
      rw [hpow]
      push_cast; ring
  have hpart4 :
      (forall n : Nat,
        16 <= 8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) /\
        3 * (8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16) =
          4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48 /\
        8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16 =
          (4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48) / 3) /\
      (let nullity : Nat -> Nat := fun n =>
         8 * Finset.sum (Finset.range (n + 1)) (fun a =>
           Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16
       nullity 1 = 80 /\ nullity 2 = 304 /\ nullity 3 = 784 /\ nullity 4 = 1664 /\ nullity 5 = 3120) := by
    have hrowZ : forall (a k : Nat),
        3 * Finset.sum (Finset.range (k + 1)) (fun b : Nat =>
          ((a : Int) + (b : Int) + 2) * ((a : Int) - (b : Int) + 1)) =
          ((k : Int) + 1) * (3 * ((a : Int) + 1) * ((a : Int) + 2) - (k : Int) * ((k : Int) + 2)) := by
      intro a k
      induction k with
      | zero => simp; ring
      | succ m ih =>
        rw [Finset.sum_range_succ, mul_add, ih]
        push_cast; ring
    have hrowN : forall a : Nat,
        3 * Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1)) =
          (a + 1) * (a + 2) * (2 * a + 3) := by
      intro a
      have hZ : ((3 * Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1)) : Nat) : Int) =
          (((a + 1) * (a + 2) * (2 * a + 3) : Nat) : Int) := by
        push_cast
        have hcongr : Finset.sum (Finset.range (a + 1)) (fun b : Nat =>
              ((a : Int) + (b : Int) + 2) * (((a - b : Nat) : Int) + 1)) =
            Finset.sum (Finset.range (a + 1)) (fun b : Nat =>
              ((a : Int) + (b : Int) + 2) * ((a : Int) - (b : Int) + 1)) := by
          refine Finset.sum_congr rfl (fun b hb => ?_)
          have hba : b <= a := Nat.lt_succ_iff.mp (Finset.mem_range.mp hb)
          rw [Int.ofNat_sub hba]
        rw [hcongr, hrowZ a a]
        ring
      exact_mod_cast hZ
    have h24 : forall n : Nat,
        24 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) =
          4 * (n + 1) * (n + 2) ^ 2 * (n + 3) := by
      intro n
      induction n with
      | zero => decide
      | succ m ih =>
        rw [Finset.sum_range_succ, mul_add, ih]
        have hstep : 24 * Finset.sum (Finset.range (m + 1 + 1)) (fun b => (m + 1 + b + 2) * (m + 1 - b + 1)) =
            8 * (3 * Finset.sum (Finset.range (m + 1 + 1)) (fun b => (m + 1 + b + 2) * (m + 1 - b + 1))) := by ring
        rw [hstep, hrowN (m + 1)]
        ring
    constructor
    { intro n
      have hsum24 := h24 n
      have hge48 : 48 <= 4 * (n + 1) * (n + 2) ^ 2 * (n + 3) := by
        have h1 : 1 <= n + 1 := by omega
        have h2 : 4 <= (n + 2) ^ 2 := by nlinarith
        have h3 : 3 <= n + 3 := by omega
        nlinarith
      have hge16 : 16 <= 8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) := by omega
      have h3eq : 3 * (8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16) =
          4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48 := by omega
      have hdiv : 8 * Finset.sum (Finset.range (n + 1)) (fun a =>
          Finset.sum (Finset.range (a + 1)) (fun b => (a + b + 2) * (a - b + 1))) - 16 =
          (4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48) / 3 := by omega
      exact And.intro hge16 (And.intro h3eq hdiv) }
    { intro nullity
      have hval : forall n : Nat, nullity n = (4 * (n + 1) * (n + 2) ^ 2 * (n + 3) - 48) / 3 := fun n => by
        dsimp only [nullity]
        have hsum24 := h24 n
        omega
      rw [hval 1, hval 2, hval 3, hval 4, hval 5]
      decide }
  exact And.intro hpart1 (And.intro hpart2 (And.intro hpart3 hpart4))

/-- **Anisotropic Static Fuzzy `S^3_n` BFG Floor, Rotating Gauss/EOM Non-Vanishing & Two-Bit Fast Trajectory Bound**:
1. Anisotropic static fuzzy `S^3_n` BFG lower bound: for `n >= 1`, `p >= q > 0`, and real scalars
   `Lr, Kquad, R2` obeying `2 * Lr - 8 * Kquad >= 0` (from `H_r^2|_+ (+) H_r^2|_- >= 0`),
   `Kquad <= n * R2`, and `0 <= R2 <= p^2`, proves
   `Lr - 8 * Kquad = (1/2) (2 * Lr - 8 * Kquad) - 4 * Kquad >= -4 n R2 >= -4 n p^2`
   (with `-4 n p^2 <= -4 n q^2`, `-4 n p^2 < 0`, and exact attainment `-4 n p^2` when
   `2 * Lr - 8 * Kquad = 0`, `Kquad = n p^2`, `R2 = p^2`);
2. Same-plane rotating fuzzy `S^3_n` Gauss-constraint & sourceless static-EOM non-vanishing core:
   for `p > 0, q > 0`, `p^4 om1^2 + q^4 om2^2 > 0` whenever `(om1, om2) != (0, 0)` (and vanishes
   iff `om1 = 0 /\ om2 = 0`), while both `4 (p^2 + 2 q^2) > 0` and `4 (2 p^2 + q^2) > 0`;
3. Two-bit fast-bit-only non-stationary trajectory bound: for `Dbin(q) := q log(2 q) + (1 - q) log(2 (1 - q))`,
   proves the Pinsker lower bound `Dbin(1/2 + del) >= 2 del^2` for all `0 <= del < 1/2`, hence
   `4 del^2 / r <= 4 Dbin(1/2 + del)` whenever `r >= 1/2` and `0 < del <= 1/4`, and preserves this
   single-trajectory Talagrand inequality along the entire non-stationary fast-bit trajectory
   `delt = del * exp(-2 * r * t)` for all `t >= 0`. -/
theorem fuzzy_s3_anisotropic_static_bfg_floor_and_two_bit_fast_trajectory_bound :
    (forall (n : Nat) (p q Lr Kquad R2 : Real),
      1 <= n -> 0 < q -> q <= p ->
      0 <= 2 * Lr - 8 * Kquad ->
      Kquad <= (n : Real) * R2 ->
      0 <= R2 -> R2 <= p ^ 2 ->
      Lr - 8 * Kquad = (1 / 2 : Real) * (2 * Lr - 8 * Kquad) - 4 * Kquad /\
      -4 * (n : Real) * p ^ 2 <= -4 * (n : Real) * R2 /\
      -4 * (n : Real) * R2 <= 0 /\
      -4 * (n : Real) * R2 <= Lr - 8 * Kquad /\
      -4 * (n : Real) * p ^ 2 <= -4 * (n : Real) * q ^ 2 /\
      -4 * (n : Real) * p ^ 2 < 0 /\
      (2 * Lr - 8 * Kquad = 0 -> Kquad = (n : Real) * p ^ 2 -> R2 = p ^ 2 ->
        Lr - 8 * Kquad = -4 * (n : Real) * p ^ 2)) /\
    (forall (p q om1 om2 : Real), 0 < p -> 0 < q ->
      ((Ne om1 0 \/ Ne om2 0) -> 0 < p ^ 4 * om1 ^ 2 + q ^ 4 * om2 ^ 2) /\
      (p ^ 4 * om1 ^ 2 + q ^ 4 * om2 ^ 2 = 0 <-> om1 = 0 /\ om2 = 0) /\
      0 < 4 * (p ^ 2 + 2 * q ^ 2) /\
      0 < 4 * (2 * p ^ 2 + q ^ 2)) /\
    (let Dbin : Real -> Real := fun q => q * Real.log (2 * q) + (1 - q) * Real.log (2 * (1 - q))
     (forall del : Real, 0 <= del -> del < 1 / 2 ->
       2 * del ^ 2 <= Dbin (1 / 2 + del)) /\
     (forall (r del : Real), (1 / 2 : Real) <= r -> 0 < del -> del <= 1 / 4 ->
       2 * del ^ 2 <= Dbin (1 / 2 + del) /\
       4 * del ^ 2 / r <= 4 * Dbin (1 / 2 + del) /\
       forall t : Real, 0 <= t ->
         let delt : Real := del * Real.exp (-2 * r * t)
         0 < delt /\ delt <= 1 / 4 /\
         4 * delt ^ 2 / r <= 4 * Dbin (1 / 2 + delt))) := by
  have hpart1 : forall (n : Nat) (p q Lr Kquad R2 : Real),
      1 <= n -> 0 < q -> q <= p ->
      0 <= 2 * Lr - 8 * Kquad ->
      Kquad <= (n : Real) * R2 ->
      0 <= R2 -> R2 <= p ^ 2 ->
      Lr - 8 * Kquad = (1 / 2 : Real) * (2 * Lr - 8 * Kquad) - 4 * Kquad /\
      -4 * (n : Real) * p ^ 2 <= -4 * (n : Real) * R2 /\
      -4 * (n : Real) * R2 <= 0 /\
      -4 * (n : Real) * R2 <= Lr - 8 * Kquad /\
      -4 * (n : Real) * p ^ 2 <= -4 * (n : Real) * q ^ 2 /\
      -4 * (n : Real) * p ^ 2 < 0 /\
      (2 * Lr - 8 * Kquad = 0 -> Kquad = (n : Real) * p ^ 2 -> R2 = p ^ 2 ->
        Lr - 8 * Kquad = -4 * (n : Real) * p ^ 2) := by
    intro n p q Lr Kquad R2 hn hq hqp hH2 hKle hR2nn hR2le
    have hnR : (1 : Real) <= (n : Real) := by exact_mod_cast hn
    have hp : 0 < p := lt_of_lt_of_le hq hqp
    have hq2p2 : q ^ 2 <= p ^ 2 := by nlinarith
    have hid : Lr - 8 * Kquad = (1 / 2 : Real) * (2 * Lr - 8 * Kquad) - 4 * Kquad := by ring
    have h1 : -4 * (n : Real) * p ^ 2 <= -4 * (n : Real) * R2 := by nlinarith
    have h2 : -4 * (n : Real) * R2 <= 0 := by nlinarith
    have h3 : -4 * (n : Real) * R2 <= Lr - 8 * Kquad := by linarith
    have h4 : -4 * (n : Real) * p ^ 2 <= -4 * (n : Real) * q ^ 2 := by nlinarith
    have h5 : -4 * (n : Real) * p ^ 2 < 0 := by nlinarith [sq_pos_of_pos hp]
    have h6 : 2 * Lr - 8 * Kquad = 0 -> Kquad = (n : Real) * p ^ 2 -> R2 = p ^ 2 ->
        Lr - 8 * Kquad = -4 * (n : Real) * p ^ 2 := fun hA hB _ => by linarith
    exact And.intro hid (And.intro h1 (And.intro h2 (And.intro h3 (And.intro h4 (And.intro h5 h6)))))
  have hpart2 : forall (p q om1 om2 : Real), 0 < p -> 0 < q ->
      ((Ne om1 0 \/ Ne om2 0) -> 0 < p ^ 4 * om1 ^ 2 + q ^ 4 * om2 ^ 2) /\
      (p ^ 4 * om1 ^ 2 + q ^ 4 * om2 ^ 2 = 0 <-> om1 = 0 /\ om2 = 0) /\
      0 < 4 * (p ^ 2 + 2 * q ^ 2) /\
      0 < 4 * (2 * p ^ 2 + q ^ 2) := by
    intro p q om1 om2 hp hq
    have hp4 : 0 < p ^ 4 := pow_pos hp 4
    have hq4 : 0 < q ^ 4 := pow_pos hq 4
    have hpos : (Ne om1 0 \/ Ne om2 0) -> 0 < p ^ 4 * om1 ^ 2 + q ^ 4 * om2 ^ 2 := by
      intro hne
      rcases hne with h1 | h2
      { have hsq1 : 0 < om1 ^ 2 := sq_pos_of_ne_zero h1
        nlinarith [sq_nonneg om2] }
      { have hsq2 : 0 < om2 ^ 2 := sq_pos_of_ne_zero h2
        nlinarith [sq_nonneg om1] }
    have hiff : p ^ 4 * om1 ^ 2 + q ^ 4 * om2 ^ 2 = 0 <-> om1 = 0 /\ om2 = 0 := by
      constructor
      { intro heq
        constructor
        { by_contra h1; linarith [hpos (Or.inl h1)] }
        { by_contra h2; linarith [hpos (Or.inr h2)] } }
      { intro h0; rw [h0.1, h0.2]; ring }
    exact And.intro hpos (And.intro hiff (And.intro (by nlinarith [sq_pos_of_pos hp, sq_pos_of_pos hq])
      (by nlinarith [sq_pos_of_pos hp, sq_pos_of_pos hq])))
  have hpart3 :
      let Dbin : Real -> Real := fun q => q * Real.log (2 * q) + (1 - q) * Real.log (2 * (1 - q))
      (forall del : Real, 0 <= del -> del < 1 / 2 ->
        2 * del ^ 2 <= Dbin (1 / 2 + del)) /\
      (forall (r del : Real), (1 / 2 : Real) <= r -> 0 < del -> del <= 1 / 4 ->
        2 * del ^ 2 <= Dbin (1 / 2 + del) /\
        4 * del ^ 2 / r <= 4 * Dbin (1 / 2 + del) /\
        forall t : Real, 0 <= t ->
          let delt : Real := del * Real.exp (-2 * r * t)
          0 < delt /\ delt <= 1 / 4 /\
          4 * delt ^ 2 / r <= 4 * Dbin (1 / 2 + delt)) := by
    intro Dbin
    let g : Real -> Real := fun u => Dbin (1 / 2 + u) - 2 * u ^ 2
    let g' : Real -> Real := fun u => Real.log (1 + 2 * u) - Real.log (1 - 2 * u) - 4 * u
    have hdg' : forall u : Real, 0 <= u -> u < 1 / 2 ->
        HasDerivAt g' (16 * u ^ 2 / (1 - 4 * u ^ 2)) u := fun u hu0 hu1 => by
      have hp : 0 < 1 + 2 * u := by linarith
      have hm : 0 < 1 - 2 * u := by linarith
      have hdp : HasDerivAt (fun x : Real => Real.log (1 + 2 * x)) (2 / (1 + 2 * u)) u := by
        have hlin : HasDerivAt (fun x : Real => 1 + 2 * x) 2 u := by
          simpa using ((hasDerivAt_id u).const_mul (2 : Real)).const_add (1 : Real)
        exact hlin.log hp.ne'
      have hdm : HasDerivAt (fun x : Real => Real.log (1 - 2 * x)) (-2 / (1 - 2 * u)) u := by
        have hlin : HasDerivAt (fun x : Real => 1 - 2 * x) (-2) u := by
          simpa using ((hasDerivAt_id u).const_mul (2 : Real)).const_sub (1 : Real)
        exact hlin.log hm.ne'
      have hd4 : HasDerivAt (fun x : Real => 4 * x) 4 u := by
        simpa using (hasDerivAt_id u).const_mul (4 : Real)
      convert (hdp.sub hdm).sub hd4 using 1
      have hprod_ne : Ne ((1 + 2 * u) * (1 - 2 * u)) 0 := mul_ne_zero hp.ne' hm.ne'
      rw [show (1 : Real) - 4 * u ^ 2 = (1 + 2 * u) * (1 - 2 * u) by ring]
      refine (div_eq_iff hprod_ne).mpr ?_
      have hA : (2 / (1 + 2 * u)) * (1 + 2 * u) = 2 := by field_simp [hp.ne']
      have hB : (-2 / (1 - 2 * u)) * (1 - 2 * u) = -2 := by field_simp [hm.ne']
      symm
      calc (2 / (1 + 2 * u) - -2 / (1 - 2 * u) - 4) * ((1 + 2 * u) * (1 - 2 * u))
          = ((2 / (1 + 2 * u)) * (1 + 2 * u)) * (1 - 2 * u) -
            ((-2 / (1 - 2 * u)) * (1 - 2 * u)) * (1 + 2 * u) -
            4 * ((1 + 2 * u) * (1 - 2 * u)) := by ring
        _ = 2 * (1 - 2 * u) - (-2) * (1 + 2 * u) - 4 * ((1 + 2 * u) * (1 - 2 * u)) := by rw [hA, hB]
        _ = 16 * u ^ 2 := by ring
    have hdg : forall u : Real, 0 <= u -> u < 1 / 2 -> HasDerivAt g (g' u) u := fun u hu0 hu1 => by
      have hp : 0 < 1 + 2 * u := by linarith
      have hm : 0 < 1 - 2 * u := by linarith
      have hrewrite : g = fun x : Real =>
          (1 / 2 + x) * Real.log (1 + 2 * x) + (1 / 2 - x) * Real.log (1 - 2 * x) - 2 * x ^ 2 := by
        funext x; dsimp only [g, Dbin]
        have h1 : 2 * (1 / 2 + x) = 1 + 2 * x := by ring
        have h2 : 1 - (1 / 2 + x) = 1 / 2 - x := by ring
        have h3 : 2 * (1 - (1 / 2 + x)) = 1 - 2 * x := by ring
        rw [h1, h3, h2]
      rw [hrewrite]
      have hd_lp : HasDerivAt (fun x : Real => Real.log (1 + 2 * x)) (2 / (1 + 2 * u)) u := by
        have hlin : HasDerivAt (fun x : Real => 1 + 2 * x) 2 u := by
          simpa using ((hasDerivAt_id u).const_mul (2 : Real)).const_add (1 : Real)
        exact hlin.log hp.ne'
      have hd_lm : HasDerivAt (fun x : Real => Real.log (1 - 2 * x)) (-2 / (1 - 2 * u)) u := by
        have hlin : HasDerivAt (fun x : Real => 1 - 2 * x) (-2) u := by
          simpa using ((hasDerivAt_id u).const_mul (2 : Real)).const_sub (1 : Real)
        exact hlin.log hm.ne'
      have ht1 : HasDerivAt (fun x : Real => (1 / 2 + x) * Real.log (1 + 2 * x))
          (1 * Real.log (1 + 2 * u) + (1 / 2 + u) * (2 / (1 + 2 * u))) u :=
        ((hasDerivAt_id u).const_add (1 / 2 : Real)).mul hd_lp
      have ht2 : HasDerivAt (fun x : Real => (1 / 2 - x) * Real.log (1 - 2 * x))
          ((-1) * Real.log (1 - 2 * u) + (1 / 2 - u) * (-2 / (1 - 2 * u))) u :=
        ((hasDerivAt_id u).const_sub (1 / 2 : Real)).mul hd_lm
      have ht3 : HasDerivAt (fun x : Real => 2 * x ^ 2) (4 * u) u := by
        convert (hasDerivAt_pow 2 u).const_mul (2 : Real) using 1; push_cast; ring
      convert (ht1.add ht2).sub ht3 using 1
      dsimp only [g']
      field_simp [hp.ne', hm.ne']; ring
    have hmono_g' : MonotoneOn g' (Set.Ico (0 : Real) (1 / 2)) :=
      monotoneOn_of_deriv_nonneg (convex_Ico 0 (1 / 2))
        (fun u hu => (hdg' u hu.1 hu.2).continuousAt.continuousWithinAt)
        (fun u hu => (hdg' u (interior_subset hu).1 (interior_subset hu).2).differentiableAt.differentiableWithinAt)
        (fun u hu => by
          have hmem : Membership.mem (Set.Ico (0 : Real) (1 / 2)) u := interior_subset hu
          rw [(hdg' u hmem.1 hmem.2).deriv]
          have h1m4 : 0 < 1 - 4 * u ^ 2 := by nlinarith [hmem.1, hmem.2]
          positivity)
    have hg'_nn : forall u : Real, 0 <= u -> u < 1 / 2 -> 0 <= g' u := fun u hu0 hu1 => by
      have h0mem : Membership.mem (Set.Ico (0 : Real) (1 / 2)) (0 : Real) :=
        Set.mem_Ico.mpr (And.intro le_rfl (by norm_num))
      have humem : Membership.mem (Set.Ico (0 : Real) (1 / 2)) u :=
        Set.mem_Ico.mpr (And.intro hu0 hu1)
      have hle := hmono_g' h0mem humem hu0
      have hg'0 : g' 0 = 0 := by simp [g']
      linarith
    have hmono_g : MonotoneOn g (Set.Ico (0 : Real) (1 / 2)) :=
      monotoneOn_of_deriv_nonneg (convex_Ico 0 (1 / 2))
        (fun u hu => (hdg u hu.1 hu.2).continuousAt.continuousWithinAt)
        (fun u hu => (hdg u (interior_subset hu).1 (interior_subset hu).2).differentiableAt.differentiableWithinAt)
        (fun u hu => by
          have hmem : Membership.mem (Set.Ico (0 : Real) (1 / 2)) u := interior_subset hu
          rw [(hdg u hmem.1 hmem.2).deriv]
          exact hg'_nn u hmem.1 hmem.2)
    have hpinsker : forall del : Real, 0 <= del -> del < 1 / 2 -> 2 * del ^ 2 <= Dbin (1 / 2 + del) := by
      intro del hdel0 hdel1
      have h0mem : Membership.mem (Set.Ico (0 : Real) (1 / 2)) (0 : Real) :=
        Set.mem_Ico.mpr (And.intro le_rfl (by norm_num))
      have hdmem : Membership.mem (Set.Ico (0 : Real) (1 / 2)) del :=
        Set.mem_Ico.mpr (And.intro hdel0 hdel1)
      have hle := hmono_g h0mem hdmem hdel0
      have hg0 : g 0 = 0 := by
        dsimp only [g, Dbin]
        norm_num
      dsimp only [g] at hle hg0
      linarith
    refine And.intro hpinsker ?_
    intro r del hr hdel_pos hdel_hi
    have hr_pos : 0 < r := by linarith
    have hp_del : 2 * del ^ 2 <= Dbin (1 / 2 + del) := hpinsker del hdel_pos.le (by linarith)
    have htal : 4 * del ^ 2 / r <= 4 * Dbin (1 / 2 + del) := by
      have hle8 : 4 * del ^ 2 / r <= 8 * del ^ 2 :=
        div_le_of_le_mul_pos hr_pos (by nlinarith [sq_nonneg del])
      linarith
    refine And.intro hp_del (And.intro htal ?_)
    intro t ht delt
    have hexp_pos : 0 < Real.exp (-2 * r * t) := Real.exp_pos _
    have hexp_le1 : Real.exp (-2 * r * t) <= 1 := Real.exp_le_one_iff.mpr (by nlinarith)
    have hdelt_pos : 0 < delt := mul_pos hdel_pos hexp_pos
    have hdelt_hi : delt <= 1 / 4 := by
      have h1 : delt <= del := by dsimp only [delt]; nlinarith
      linarith
    have hp_dt : 2 * delt ^ 2 <= Dbin (1 / 2 + delt) := hpinsker delt hdelt_pos.le (by linarith)
    have htal_dt : 4 * delt ^ 2 / r <= 4 * Dbin (1 / 2 + delt) := by
      have hle8 : 4 * delt ^ 2 / r <= 8 * delt ^ 2 :=
        div_le_of_le_mul_pos hr_pos (by nlinarith [sq_nonneg delt])
      linarith
    exact And.intro hdelt_pos (And.intro hdelt_hi htal_dt)
  exact And.intro hpart1 (And.intro hpart2 hpart3)

/-- **Four-Plane Rotating Fuzzy `S^3_n` Stability Threshold, Necessary & Sufficient Same-Plane
Vertex Condition, Arbitrary-`A_0` Gauss Obstruction & Commuting Oblate `S^2` Real-Frequency Proof**:
1. Arbitrary-`A_0` same-plane Gauss obstruction core:
   for nonnegative commutator norm-squares `c1, c2, c3, c4 >= 0`, proves
   `c1 + c2 + c3 + c4 = 0 <-> (c1 = 0 /\ c2 = 0 /\ c3 = 0 /\ c4 = 0)` and strict positivity
   `0 < 4 * (p^2 + 2 * q^2)` and `0 < 4 * (2 * p^2 + q^2)` for all `p > 0, q > 0`;
2. Necessary and sufficient vertex condition for same-plane rotating `Q >= 0`:
   for `0 < n`, `0 < p`, `0 < q`, `g != 0`, and arbitrary `om1, om2 : Real`, proves
   `(forall m1 m2 : Real, abs m1 <= n -> abs m2 <= n ->
      (om1 * m1 + om2 * m2)^2 <= 4 * g^2 * (p^2 * abs m1 + q^2 * abs m2)) <->
    n * max (om1^2 / p^2) (max (om2^2 / q^2) ((abs om1 + abs om2)^2 / (p^2 + q^2))) <= 4 * g^2`;
3. Four-plane sourceless rotating fuzzy `S^3_n` exact dispersion and growth threshold:
   with `om2 := 4 * g^2 * (p^2 + 2 * q^2)` (`g != 0, p > 0, q > 0`), proves
   `(s2 + om2)^2 - (4 * n * g^2 * p^2)^2 = (s2 + om2 - 4 * n * g^2 * p^2) * (s2 + om2 + 4 * n * g^2 * p^2)`,
   positive-branch root `s2_pos := 4 * n * g^2 * p^2 - om2 = 4 * g^2 * ((n - 1) * p^2 - 2 * q^2)`
   obeying exact trichotomy `s2_pos > 0 <-> n > 1 + 2 * (q / p)^2`,
   `s2_pos = 0 <-> n = 1 + 2 * (q / p)^2`, `s2_pos < 0 <-> n < 1 + 2 * (q / p)^2`,
   and negative-branch root `s2_neg := -om2 - 4 * n * g^2 * p^2 < 0` for all `n >= 0`;
4. Commuting oblate `S^2` real-frequency proof:
   for any `L > 0` and `Om, m : Real`, proves `-(w - Om * m)^2 + L = 0 <->
   (w = Om * m + sqrt L \/ w = Om * m - sqrt L)` with strictly distinct real roots regardless of
   the sign of `Q = L - (Om * m)^2`, witnessed at `L = 656 / 100`, `Om * m = 28 / 10` where
   `Q = -128 / 100 < 0`. -/
theorem fuzzy_s3_four_plane_rotating_stability_and_same_plane_necessary_sufficient :
    ((forall (c1 c2 c3 c4 : Real), 0 <= c1 -> 0 <= c2 -> 0 <= c3 -> 0 <= c4 ->
      (c1 + c2 + c3 + c4 = 0 <-> (c1 = 0 /\ c2 = 0 /\ c3 = 0 /\ c4 = 0))) /\
     (forall (p q : Real), 0 < p -> 0 < q ->
      0 < 4 * (p ^ 2 + 2 * q ^ 2) /\ 0 < 4 * (2 * p ^ 2 + q ^ 2))) /\
    (forall (n p q g om1 om2 : Real), 0 < n -> 0 < p -> 0 < q -> Ne g 0 ->
      ((forall (m1 m2 : Real), abs m1 <= n -> abs m2 <= n ->
        (om1 * m1 + om2 * m2) ^ 2 <= 4 * g ^ 2 * (p ^ 2 * abs m1 + q ^ 2 * abs m2)) <->
       n * max (om1 ^ 2 / p ^ 2) (max (om2 ^ 2 / q ^ 2) ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2))) <=
         4 * g ^ 2)) /\
    (forall (g p q n s2 : Real), Ne g 0 -> 0 < p -> 0 < q ->
      let om2 : Real := 4 * g ^ 2 * (p ^ 2 + 2 * q ^ 2)
      let s2_pos : Real := 4 * n * g ^ 2 * p ^ 2 - om2
      let s2_neg : Real := -om2 - 4 * n * g ^ 2 * p ^ 2
      (s2 + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 =
        (s2 + om2 - 4 * n * g ^ 2 * p ^ 2) * (s2 + om2 + 4 * n * g ^ 2 * p ^ 2) /\
      s2_pos = 4 * g ^ 2 * ((n - 1) * p ^ 2 - 2 * q ^ 2) /\
      (s2_pos + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 = 0 /\
      (0 < s2_pos <-> 1 + 2 * (q / p) ^ 2 < n) /\
      (s2_pos = 0 <-> n = 1 + 2 * (q / p) ^ 2) /\
      (s2_pos < 0 <-> n < 1 + 2 * (q / p) ^ 2) /\
      (s2_neg + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 = 0 /\
      (0 <= n -> s2_neg < 0)) /\
    ((forall (L Om m : Real), 0 < L ->
      (forall w : Real, -(w - Om * m) ^ 2 + L = 0 <->
        (w = Om * m + Real.sqrt L \/ w = Om * m - Real.sqrt L)) /\
      Om * m - Real.sqrt L < Om * m + Real.sqrt L) /\
     (let L0 : Real := 656 / 100
      let s0 : Real := 28 / 10
      0 < L0 /\
      L0 - s0 ^ 2 = -(128 / 100 : Real) /\
      L0 - s0 ^ 2 < 0 /\
      -((s0 + Real.sqrt L0) - s0) ^ 2 + L0 = 0 /\
      -((s0 - Real.sqrt L0) - s0) ^ 2 + L0 = 0)) := by
  have hpart1 :
      (forall (c1 c2 c3 c4 : Real), 0 <= c1 -> 0 <= c2 -> 0 <= c3 -> 0 <= c4 ->
        (c1 + c2 + c3 + c4 = 0 <-> (c1 = 0 /\ c2 = 0 /\ c3 = 0 /\ c4 = 0))) /\
      (forall (p q : Real), 0 < p -> 0 < q ->
        0 < 4 * (p ^ 2 + 2 * q ^ 2) /\ 0 < 4 * (2 * p ^ 2 + q ^ 2)) := by
    constructor
    { intro c1 c2 c3 c4 h1 h2 h3 h4
      constructor
      { intro hsum
        refine And.intro (by linarith) (And.intro (by linarith) (And.intro (by linarith) (by linarith))) }
      { intro hz
        linarith [hz.1, hz.2.1, hz.2.2.1, hz.2.2.2] } }
    { intro p q hp hq
      constructor <;> positivity }
  have hpart2 : forall (n p q g om1 om2 : Real), 0 < n -> 0 < p -> 0 < q -> Ne g 0 ->
      ((forall (m1 m2 : Real), abs m1 <= n -> abs m2 <= n ->
        (om1 * m1 + om2 * m2) ^ 2 <= 4 * g ^ 2 * (p ^ 2 * abs m1 + q ^ 2 * abs m2)) <->
       n * max (om1 ^ 2 / p ^ 2) (max (om2 ^ 2 / q ^ 2) ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2))) <=
         4 * g ^ 2) := by
    intro n p q g om1 om2 hn hp hq _
    have hp2_pos : 0 < p ^ 2 := by positivity
    have hq2_pos : 0 < q ^ 2 := by positivity
    have hpq2_pos : 0 < p ^ 2 + q ^ 2 := by positivity
    constructor
    { intro hall
      have h1 : om1 ^ 2 / p ^ 2 <= 4 * g ^ 2 / n := by
        have hinst := hall n 0 (by rw [abs_of_pos hn]) (by rw [abs_zero]; exact hn.le)
        rw [abs_of_pos hn, abs_zero] at hinst
        have hcle : n * om1 ^ 2 <= 4 * g ^ 2 * p ^ 2 := by nlinarith
        have hmul := mul_le_mul_of_nonneg_right hcle (by positivity : 0 <= Inv.inv (n * p ^ 2))
        have hl : n * om1 ^ 2 * Inv.inv (n * p ^ 2) = om1 ^ 2 / p ^ 2 := by
          field_simp [hn.ne', hp.ne']
        have hr : 4 * g ^ 2 * p ^ 2 * Inv.inv (n * p ^ 2) = 4 * g ^ 2 / n := by
          field_simp [hn.ne', hp.ne']
        linarith
      have h2 : om2 ^ 2 / q ^ 2 <= 4 * g ^ 2 / n := by
        have hinst := hall 0 n (by rw [abs_zero]; exact hn.le) (by rw [abs_of_pos hn])
        rw [abs_of_pos hn, abs_zero] at hinst
        have hcle : n * om2 ^ 2 <= 4 * g ^ 2 * q ^ 2 := by nlinarith
        have hmul := mul_le_mul_of_nonneg_right hcle (by positivity : 0 <= Inv.inv (n * q ^ 2))
        have hl : n * om2 ^ 2 * Inv.inv (n * q ^ 2) = om2 ^ 2 / q ^ 2 := by
          field_simp [hn.ne', hq.ne']
        have hr : 4 * g ^ 2 * q ^ 2 * Inv.inv (n * q ^ 2) = 4 * g ^ 2 / n := by
          field_simp [hn.ne', hq.ne']
        linarith
      have h3 : (abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2) <= 4 * g ^ 2 / n := by
        let s1 : Real := if 0 <= om1 then 1 else -1
        let s2 : Real := if 0 <= om2 then 1 else -1
        have hs1_abs : abs (s1 * n) = n := by
          dsimp only [s1]; split_ifs
          { simp [abs_of_pos hn] }
          { simp [abs_of_pos hn] }
        have hs2_abs : abs (s2 * n) = n := by
          dsimp only [s2]; split_ifs
          { simp [abs_of_pos hn] }
          { simp [abs_of_pos hn] }
        have hs1_mul : om1 * (s1 * n) = abs om1 * n := by
          dsimp only [s1]; split_ifs with h
          { rw [abs_of_nonneg h]; ring }
          { rw [abs_of_neg (lt_of_not_ge h)]; ring }
        have hs2_mul : om2 * (s2 * n) = abs om2 * n := by
          dsimp only [s2]; split_ifs with h
          { rw [abs_of_nonneg h]; ring }
          { rw [abs_of_neg (lt_of_not_ge h)]; ring }
        have hinst := hall (s1 * n) (s2 * n) (by rw [hs1_abs]) (by rw [hs2_abs])
        rw [hs1_abs, hs2_abs, hs1_mul, hs2_mul] at hinst
        have hcle : n * (abs om1 + abs om2) ^ 2 <= 4 * g ^ 2 * (p ^ 2 + q ^ 2) := by nlinarith
        have hmul := mul_le_mul_of_nonneg_right hcle (by positivity : 0 <= Inv.inv (n * (p ^ 2 + q ^ 2)))
        have hl : n * (abs om1 + abs om2) ^ 2 * Inv.inv (n * (p ^ 2 + q ^ 2)) =
            (abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2) := by
          field_simp [hn.ne', hpq2_pos.ne']
        have hr : 4 * g ^ 2 * (p ^ 2 + q ^ 2) * Inv.inv (n * (p ^ 2 + q ^ 2)) = 4 * g ^ 2 / n := by
          field_simp [hn.ne', hpq2_pos.ne']
        linarith
      have hmax_le : max (om1 ^ 2 / p ^ 2)
          (max (om2 ^ 2 / q ^ 2) ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2))) <= 4 * g ^ 2 / n :=
        max_le h1 (max_le h2 h3)
      have hmul := mul_le_mul_of_nonneg_left hmax_le hn.le
      have hrew : n * (4 * g ^ 2 / n) = 4 * g ^ 2 := by field_simp [hn.ne']
      linarith }
    { intro hmax m1 m2 hm1 hm2
      have hmax_div : max (om1 ^ 2 / p ^ 2)
          (max (om2 ^ 2 / q ^ 2) ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2))) <= 4 * g ^ 2 / n := by
        have hmul := mul_le_mul_of_nonneg_left hmax (inv_pos.mpr hn).le
        have hl : Inv.inv n * (n * max (om1 ^ 2 / p ^ 2)
            (max (om2 ^ 2 / q ^ 2) ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2)))) =
            max (om1 ^ 2 / p ^ 2)
              (max (om2 ^ 2 / q ^ 2) ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2))) := by
          field_simp [hn.ne']
        have hr : Inv.inv n * (4 * g ^ 2) = 4 * g ^ 2 / n := by rw [div_eq_mul_inv]; ring
        linarith
      have h1_div : om1 ^ 2 / p ^ 2 <= 4 * g ^ 2 / n := le_trans (le_max_left _ _) hmax_div
      have h2_div : om2 ^ 2 / q ^ 2 <= 4 * g ^ 2 / n :=
        le_trans (le_trans (le_max_left _ _) (le_max_right _ _)) hmax_div
      have h3_div : (abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2) <= 4 * g ^ 2 / n :=
        le_trans (le_trans (le_max_right _ _) (le_max_right _ _)) hmax_div
      have hb1 : n * (abs om1) ^ 2 <= 4 * g ^ 2 * p ^ 2 := by
        rw [sq_abs]
        have hmul := mul_le_mul_of_nonneg_left h1_div (by positivity : 0 <= n * p ^ 2)
        have hl : n * p ^ 2 * (om1 ^ 2 / p ^ 2) = n * om1 ^ 2 := by field_simp [hp2_pos.ne']
        have hr : n * p ^ 2 * (4 * g ^ 2 / n) = 4 * g ^ 2 * p ^ 2 := by field_simp [hn.ne']
        linarith
      have hb2 : n * (abs om2) ^ 2 <= 4 * g ^ 2 * q ^ 2 := by
        rw [sq_abs]
        have hmul := mul_le_mul_of_nonneg_left h2_div (by positivity : 0 <= n * q ^ 2)
        have hl : n * q ^ 2 * (om2 ^ 2 / q ^ 2) = n * om2 ^ 2 := by field_simp [hq2_pos.ne']
        have hr : n * q ^ 2 * (4 * g ^ 2 / n) = 4 * g ^ 2 * q ^ 2 := by field_simp [hn.ne']
        linarith
      have hb3 : n * (abs om1 + abs om2) ^ 2 <= 4 * g ^ 2 * (p ^ 2 + q ^ 2) := by
        have hmul := mul_le_mul_of_nonneg_left h3_div (by positivity : 0 <= n * (p ^ 2 + q ^ 2))
        have hl : n * (p ^ 2 + q ^ 2) * ((abs om1 + abs om2) ^ 2 / (p ^ 2 + q ^ 2)) =
            n * (abs om1 + abs om2) ^ 2 := by field_simp [hpq2_pos.ne']
        have hr : n * (p ^ 2 + q ^ 2) * (4 * g ^ 2 / n) = 4 * g ^ 2 * (p ^ 2 + q ^ 2) := by
          field_simp [hn.ne']
        linarith
      set a : Real := abs m1
      set b : Real := abs m2
      set u : Real := abs om1
      set v : Real := abs om2
      have ha_nn : 0 <= a := abs_nonneg m1
      have hb_nn : 0 <= b := abs_nonneg m2
      have hu_nn : 0 <= u := abs_nonneg om1
      have hv_nn : 0 <= v := abs_nonneg om2
      have htri : (om1 * m1 + om2 * m2) ^ 2 <= (u * a + v * b) ^ 2 := by
        have habs : abs (om1 * m1 + om2 * m2) <= u * a + v * b := by
          calc abs (om1 * m1 + om2 * m2)
              <= abs (om1 * m1) + abs (om2 * m2) := abs_add_le _ _
            _ = u * a + v * b := by rw [abs_mul, abs_mul]
        have hsq : (abs (om1 * m1 + om2 * m2)) ^ 2 <= (u * a + v * b) ^ 2 := by
          nlinarith [abs_nonneg (om1 * m1 + om2 * m2)]
        rwa [sq_abs] at hsq
      have hmain : (u * a + v * b) ^ 2 <= 4 * g ^ 2 * (p ^ 2 * a + q ^ 2 * b) := by
        by_cases hab : b <= a
        { set d : Real := a - b
          have hd_nn : 0 <= d := by linarith
          have ha_eq : a = d + b := by dsimp only [d]; ring
          have hid : (p ^ 2 * a + q ^ 2 * b) * (u ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * b * p ^ 2) -
              p ^ 2 * (p ^ 2 + q ^ 2) * (u * a + v * b) ^ 2 =
              d * b * (u * (p ^ 2 + q ^ 2) - (u + v) * p ^ 2) ^ 2 := by
            rw [ha_eq]; ring
          have htitu : p ^ 2 * (p ^ 2 + q ^ 2) * (u * a + v * b) ^ 2 <=
              (p ^ 2 * a + q ^ 2 * b) * (u ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * b * p ^ 2) := by
            have hrhs_nn : 0 <= d * b * (u * (p ^ 2 + q ^ 2) - (u + v) * p ^ 2) ^ 2 := by positivity
            linarith
          have hlin_bd : n * (u ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * b * p ^ 2) <=
              4 * g ^ 2 * p ^ 2 * (p ^ 2 + q ^ 2) * a := by
            have h1' : n * (u ^ 2 * d * (p ^ 2 + q ^ 2)) <= 4 * g ^ 2 * p ^ 2 * d * (p ^ 2 + q ^ 2) := by
              have hm := mul_le_mul_of_nonneg_right hb1 (by positivity : 0 <= d * (p ^ 2 + q ^ 2))
              have hl : n * (u ^ 2 * d * (p ^ 2 + q ^ 2)) = (n * u ^ 2) * (d * (p ^ 2 + q ^ 2)) := by ring
              have hr : 4 * g ^ 2 * p ^ 2 * d * (p ^ 2 + q ^ 2) =
                  (4 * g ^ 2 * p ^ 2) * (d * (p ^ 2 + q ^ 2)) := by ring
              linarith
            have h2' : n * ((u + v) ^ 2 * b * p ^ 2) <= 4 * g ^ 2 * (p ^ 2 + q ^ 2) * b * p ^ 2 := by
              have hm := mul_le_mul_of_nonneg_right hb3 (by positivity : 0 <= b * p ^ 2)
              have hl : n * ((u + v) ^ 2 * b * p ^ 2) = (n * (u + v) ^ 2) * (b * p ^ 2) := by ring
              have hr : 4 * g ^ 2 * (p ^ 2 + q ^ 2) * b * p ^ 2 =
                  (4 * g ^ 2 * (p ^ 2 + q ^ 2)) * (b * p ^ 2) := by ring
              linarith
            have hsum_eq : 4 * g ^ 2 * p ^ 2 * d * (p ^ 2 + q ^ 2) +
                4 * g ^ 2 * (p ^ 2 + q ^ 2) * b * p ^ 2 =
                4 * g ^ 2 * p ^ 2 * (p ^ 2 + q ^ 2) * a := by
              rw [ha_eq]; ring
            have hdist : n * (u ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * b * p ^ 2) =
                n * (u ^ 2 * d * (p ^ 2 + q ^ 2)) + n * ((u + v) ^ 2 * b * p ^ 2) := by ring
            linarith
          have hcomb : (n * (p ^ 2 * (p ^ 2 + q ^ 2))) * (u * a + v * b) ^ 2 <=
              (n * (p ^ 2 * (p ^ 2 + q ^ 2))) * (4 * g ^ 2 * (p ^ 2 * a + q ^ 2 * b)) := by
            have hstep1 := mul_le_mul_of_nonneg_left htitu hn.le
            have hstep2 := mul_le_mul_of_nonneg_left hlin_bd (by positivity : 0 <= p ^ 2 * a + q ^ 2 * b)
            have hstep3 : 4 * g ^ 2 * p ^ 2 * (p ^ 2 + q ^ 2) * a <=
                4 * g ^ 2 * p ^ 2 * (p ^ 2 + q ^ 2) * n :=
              mul_le_mul_of_nonneg_left hm1 (by positivity)
            have hstep4 := mul_le_mul_of_nonneg_left hstep3 (by positivity : 0 <= p ^ 2 * a + q ^ 2 * b)
            calc (n * (p ^ 2 * (p ^ 2 + q ^ 2))) * (u * a + v * b) ^ 2
                = n * (p ^ 2 * (p ^ 2 + q ^ 2) * (u * a + v * b) ^ 2) := by ring
              _ <= n * ((p ^ 2 * a + q ^ 2 * b) * (u ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * b * p ^ 2)) := hstep1
              _ = (p ^ 2 * a + q ^ 2 * b) * (n * (u ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * b * p ^ 2)) := by ring
              _ <= (p ^ 2 * a + q ^ 2 * b) * (4 * g ^ 2 * p ^ 2 * (p ^ 2 + q ^ 2) * a) := hstep2
              _ <= (p ^ 2 * a + q ^ 2 * b) * (4 * g ^ 2 * p ^ 2 * (p ^ 2 + q ^ 2) * n) := hstep4
              _ = (n * (p ^ 2 * (p ^ 2 + q ^ 2))) * (4 * g ^ 2 * (p ^ 2 * a + q ^ 2 * b)) := by ring
          exact le_of_mul_le_mul_left hcomb (by positivity : 0 < n * (p ^ 2 * (p ^ 2 + q ^ 2))) }
        { have hba : a <= b := le_of_not_ge hab
          set d : Real := b - a
          have hd_nn : 0 <= d := by linarith
          have hb_eq : b = d + a := by dsimp only [d]; ring
          have hid : (p ^ 2 * a + q ^ 2 * b) * (v ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * a * q ^ 2) -
              q ^ 2 * (p ^ 2 + q ^ 2) * (u * a + v * b) ^ 2 =
              d * a * (v * (p ^ 2 + q ^ 2) - (u + v) * q ^ 2) ^ 2 := by
            rw [hb_eq]; ring
          have htitu : q ^ 2 * (p ^ 2 + q ^ 2) * (u * a + v * b) ^ 2 <=
              (p ^ 2 * a + q ^ 2 * b) * (v ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * a * q ^ 2) := by
            have hrhs_nn : 0 <= d * a * (v * (p ^ 2 + q ^ 2) - (u + v) * q ^ 2) ^ 2 := by positivity
            linarith
          have hlin_bd : n * (v ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * a * q ^ 2) <=
              4 * g ^ 2 * q ^ 2 * (p ^ 2 + q ^ 2) * b := by
            have h1' : n * (v ^ 2 * d * (p ^ 2 + q ^ 2)) <= 4 * g ^ 2 * q ^ 2 * d * (p ^ 2 + q ^ 2) := by
              have hm := mul_le_mul_of_nonneg_right hb2 (by positivity : 0 <= d * (p ^ 2 + q ^ 2))
              have hl : n * (v ^ 2 * d * (p ^ 2 + q ^ 2)) = (n * v ^ 2) * (d * (p ^ 2 + q ^ 2)) := by ring
              have hr : 4 * g ^ 2 * q ^ 2 * d * (p ^ 2 + q ^ 2) =
                  (4 * g ^ 2 * q ^ 2) * (d * (p ^ 2 + q ^ 2)) := by ring
              linarith
            have h2' : n * ((u + v) ^ 2 * a * q ^ 2) <= 4 * g ^ 2 * (p ^ 2 + q ^ 2) * a * q ^ 2 := by
              have hm := mul_le_mul_of_nonneg_right hb3 (by positivity : 0 <= a * q ^ 2)
              have hl : n * ((u + v) ^ 2 * a * q ^ 2) = (n * (u + v) ^ 2) * (a * q ^ 2) := by ring
              have hr : 4 * g ^ 2 * (p ^ 2 + q ^ 2) * a * q ^ 2 =
                  (4 * g ^ 2 * (p ^ 2 + q ^ 2)) * (a * q ^ 2) := by ring
              linarith
            have hsum_eq : 4 * g ^ 2 * q ^ 2 * d * (p ^ 2 + q ^ 2) +
                4 * g ^ 2 * (p ^ 2 + q ^ 2) * a * q ^ 2 =
                4 * g ^ 2 * q ^ 2 * (p ^ 2 + q ^ 2) * b := by
              rw [hb_eq]; ring
            have hdist : n * (v ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * a * q ^ 2) =
                n * (v ^ 2 * d * (p ^ 2 + q ^ 2)) + n * ((u + v) ^ 2 * a * q ^ 2) := by ring
            linarith
          have hcomb : (n * (q ^ 2 * (p ^ 2 + q ^ 2))) * (u * a + v * b) ^ 2 <=
              (n * (q ^ 2 * (p ^ 2 + q ^ 2))) * (4 * g ^ 2 * (p ^ 2 * a + q ^ 2 * b)) := by
            have hstep1 := mul_le_mul_of_nonneg_left htitu hn.le
            have hstep2 := mul_le_mul_of_nonneg_left hlin_bd (by positivity : 0 <= p ^ 2 * a + q ^ 2 * b)
            have hstep3 : 4 * g ^ 2 * q ^ 2 * (p ^ 2 + q ^ 2) * b <=
                4 * g ^ 2 * q ^ 2 * (p ^ 2 + q ^ 2) * n :=
              mul_le_mul_of_nonneg_left hm2 (by positivity)
            have hstep4 := mul_le_mul_of_nonneg_left hstep3 (by positivity : 0 <= p ^ 2 * a + q ^ 2 * b)
            calc (n * (q ^ 2 * (p ^ 2 + q ^ 2))) * (u * a + v * b) ^ 2
                = n * (q ^ 2 * (p ^ 2 + q ^ 2) * (u * a + v * b) ^ 2) := by ring
              _ <= n * ((p ^ 2 * a + q ^ 2 * b) * (v ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * a * q ^ 2)) := hstep1
              _ = (p ^ 2 * a + q ^ 2 * b) * (n * (v ^ 2 * d * (p ^ 2 + q ^ 2) + (u + v) ^ 2 * a * q ^ 2)) := by ring
              _ <= (p ^ 2 * a + q ^ 2 * b) * (4 * g ^ 2 * q ^ 2 * (p ^ 2 + q ^ 2) * b) := hstep2
              _ <= (p ^ 2 * a + q ^ 2 * b) * (4 * g ^ 2 * q ^ 2 * (p ^ 2 + q ^ 2) * n) := hstep4
              _ = (n * (q ^ 2 * (p ^ 2 + q ^ 2))) * (4 * g ^ 2 * (p ^ 2 * a + q ^ 2 * b)) := by ring
          exact le_of_mul_le_mul_left hcomb (by positivity : 0 < n * (q ^ 2 * (p ^ 2 + q ^ 2))) }
      exact le_trans htri hmain }
  have hpart3 : forall (g p q n s2 : Real), Ne g 0 -> 0 < p -> 0 < q ->
      let om2 : Real := 4 * g ^ 2 * (p ^ 2 + 2 * q ^ 2)
      let s2_pos : Real := 4 * n * g ^ 2 * p ^ 2 - om2
      let s2_neg : Real := -om2 - 4 * n * g ^ 2 * p ^ 2
      (s2 + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 =
        (s2 + om2 - 4 * n * g ^ 2 * p ^ 2) * (s2 + om2 + 4 * n * g ^ 2 * p ^ 2) /\
      s2_pos = 4 * g ^ 2 * ((n - 1) * p ^ 2 - 2 * q ^ 2) /\
      (s2_pos + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 = 0 /\
      (0 < s2_pos <-> 1 + 2 * (q / p) ^ 2 < n) /\
      (s2_pos = 0 <-> n = 1 + 2 * (q / p) ^ 2) /\
      (s2_pos < 0 <-> n < 1 + 2 * (q / p) ^ 2) /\
      (s2_neg + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 = 0 /\
      (0 <= n -> s2_neg < 0) := by
    intro g p q n s2 hg hp hq om2 s2_pos s2_neg
    have hg2_pos : 0 < g ^ 2 := sq_pos_of_ne_zero hg
    have hp2_pos : 0 < p ^ 2 := by positivity
    have hfac_pos : 0 < 4 * g ^ 2 * p ^ 2 := by positivity
    have hdisp : (s2 + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 =
        (s2 + om2 - 4 * n * g ^ 2 * p ^ 2) * (s2 + om2 + 4 * n * g ^ 2 * p ^ 2) := by
      ring
    have hs2_eq : s2_pos = 4 * g ^ 2 * ((n - 1) * p ^ 2 - 2 * q ^ 2) := by
      dsimp only [s2_pos, om2]; ring
    have hs2_fact : s2_pos = (4 * g ^ 2 * p ^ 2) * (n - (1 + 2 * (q / p) ^ 2)) := by
      rw [hs2_eq]
      field_simp [hp.ne']
      ring
    have hroot_pos : (s2_pos + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 = 0 := by
      dsimp only [s2_pos]; ring
    have hroot_neg : (s2_neg + om2) ^ 2 - (4 * n * g ^ 2 * p ^ 2) ^ 2 = 0 := by
      dsimp only [s2_neg]; ring
    have hgt : 0 < s2_pos <-> 1 + 2 * (q / p) ^ 2 < n := by
      rw [hs2_fact, mul_pos_iff_of_pos_left hfac_pos]
      constructor <;> intro h <;> linarith
    have heq0 : s2_pos = 0 <-> n = 1 + 2 * (q / p) ^ 2 := by
      rw [hs2_fact, mul_eq_zero]
      constructor
      { intro h
        have hr := h.resolve_left hfac_pos.ne'
        linarith }
      { intro h; right; linarith }
    have hlt : s2_pos < 0 <-> n < 1 + 2 * (q / p) ^ 2 := by
      rw [hs2_fact, mul_neg_iff]
      constructor
      { intro h
        rcases h with h1 | h2
        { linarith [h1.2] }
        { linarith [h2.1] } }
      { intro h; left; exact And.intro hfac_pos (by linarith) }
    have hneg_lt : 0 <= n -> s2_neg < 0 := by
      intro hn
      dsimp only [s2_neg, om2]
      have hom_pos : 0 < 4 * g ^ 2 * (p ^ 2 + 2 * q ^ 2) := by positivity
      have hterm_nn : 0 <= 4 * n * g ^ 2 * p ^ 2 := by positivity
      linarith
    exact And.intro hdisp (And.intro hs2_eq (And.intro hroot_pos
      (And.intro hgt (And.intro heq0 (And.intro hlt (And.intro hroot_neg hneg_lt))))))
  have hpart4 :
      (forall (L Om m : Real), 0 < L ->
        (forall w : Real, -(w - Om * m) ^ 2 + L = 0 <->
          (w = Om * m + Real.sqrt L \/ w = Om * m - Real.sqrt L)) /\
        Om * m - Real.sqrt L < Om * m + Real.sqrt L) /\
      (let L0 : Real := 656 / 100
       let s0 : Real := 28 / 10
       0 < L0 /\
       L0 - s0 ^ 2 = -(128 / 100 : Real) /\
       L0 - s0 ^ 2 < 0 /\
       -((s0 + Real.sqrt L0) - s0) ^ 2 + L0 = 0 /\
       -((s0 - Real.sqrt L0) - s0) ^ 2 + L0 = 0) := by
    constructor
    { intro L Om m hL
      have hsq : (Real.sqrt L) ^ 2 = L := Real.sq_sqrt hL.le
      have hrt_pos : 0 < Real.sqrt L := Real.sqrt_pos.mpr hL
      refine And.intro ?_ (by linarith)
      intro w
      constructor
      { intro heq
        have hfac : (w - Om * m - Real.sqrt L) * (w - Om * m + Real.sqrt L) = 0 := by
          nlinarith [hsq]
        rcases mul_eq_zero.mp hfac with h1 | h2
        { left; linarith }
        { right; linarith } }
      { intro h
        rcases h with rfl | rfl <;> nlinarith [hsq] } }
    { intro L0 s0
      have hL0_pos : 0 < L0 := by dsimp only [L0]; norm_num
      have hsq : (Real.sqrt L0) ^ 2 = L0 := Real.sq_sqrt hL0_pos.le
      refine And.intro hL0_pos (And.intro (by dsimp only [L0, s0]; norm_num)
        (And.intro (by dsimp only [L0, s0]; norm_num) (And.intro ?_ ?_)))
      { nlinarith [hsq] }
      { nlinarith [hsq] } }
  exact And.intro hpart1 (And.intro hpart2 (And.intro hpart3 hpart4))

end

end OSTQD_P13.DynamicEvapRotKMSFuzzyS3
