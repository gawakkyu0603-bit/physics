module

public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.Calculus.Deriv.Basic
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Convex.Deriv
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Analysis.Real.Pi.Bounds
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.MvPolynomial.Basic
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Basic.Complex.Basic
public import Mathlib.Tactic

/-!
# Section 5: Finite-Temperature 16F Pfaffian Structure, Non-Normal Fredholm Phase Envelopes,
  Curved-Sphere Supertraces, and 1-Loop Polyakov Pair-Potential Convexity

Formalizes the finite-temperature Euclidean 16-supercharge BFSS Pfaffian hierarchy,
non-normal spectral-radius Fredholm phase envelopes, curved `S^3` supertrace cancellations,
and 1-loop Polyakov pair-potential convexity & Helly-triple exclusion:

1. **Corrected `d <= 5` Quaternionic Kramers vs `d = 6` Real Structure (`Spin(9)` Clifford)**:
   From 9 Clifford generators `gam_0..gam_8`, constructs `J78 = gam_6 gam_7` (`J78^2 = -1`,
   commuting with `gam_0..gam_5`), `Q5 = gam_5 gam_6 gam_8` (`Q5^2 = -1`, anticommuting with
   `gam_0..gam_4` and `J78` -- quaternionic Kramers forcing real non-negative Pfaffian for `d <= 5`,
   yet commuting with `gam_5`!), and `T6 = gam_6` (`T6^2 = +1`, anticommuting with `gam_0..gam_5`
   and `J78` -- real structure permitting real `+-1` sign flips already at minimal `d = 6`).
2. **Matsubara Anti-Reality Odd-Parity Lattice & Non-Normal Fredholm Phase `L^9` Envelope**:
   Invertible similarity `U T = -(conj T) U` enforces `Im Tr(T^(2m)) = 0` for all `m`,
   strictly improving the geometric envelope from `L9 / (18 (1 - r))` to `L9 / (18 (1 - r^2))`
   and certifying non-normal matrices where `r < 1 < ||T||_op`.
3. **Curved `S^3_n` 16F Supertrace Cancellation**:
   For arbitrary 4-eigenvalue `SO(8)` curvature `(f1, f2, f3, f4)` and shift `M0`,
   `STr(M^0) = STr(M^2) = STr(M^4) = STr(M^6) = 0` identically, with exact `STr(M^8)`
   specializing to `24 (f1^2 - f2^2)^2 >= 0` on 4D curved `S^3`.
4. **Complex vs Octonionic `d = 6` Block Reduction, Multilinear Divisibility, 4-Tier High-`T`
   Scaling (`N^(8/27)`), Phase-Penalty Lower Bounds, and 1-Loop Polyakov Pair-Potential Convexity**.
-/

namespace OSTQD_P13.PfaffianLeeYangAndHaar

public section

/-! ## Private Pure-ASCII Helpers -/

private lemma le_div_of_mul_le_pos {a b c : Real} (hc : 0 < c) (h : a * c <= b) : a <= b / c := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  have hcan : a * c * Inv.inv c = a := by field_simp [hc.ne']
  rw [hcan, <- div_eq_mul_inv] at h1
  exact h1

private lemma div_le_of_le_mul_pos {a b c : Real} (hc : 0 < c) (h : a <= b * c) : a / c <= b := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  have hcan : b * c * Inv.inv c = b := by field_simp [hc.ne']
  rw [hcan, <- div_eq_mul_inv] at h1
  exact h1

private lemma pow_le_pow_nonneg {a b : Real} (ha : 0 <= a) (hab : a <= b) :
    forall n : Nat, a ^ n <= b ^ n
  | 0 => by simp
  | n + 1 => by
    rw [pow_succ, pow_succ]
    exact mul_le_mul (pow_le_pow_nonneg ha hab n) hab ha (pow_nonneg (le_trans ha hab) n)

private lemma pow_lt_pow_pos {a b : Real} (ha : 0 <= a) (hab : a < b) :
    forall n : Nat, 0 < n -> a ^ n < b ^ n
  | 0, h => absurd h (Nat.lt_irrefl 0)
  | 1, _ => by simpa using hab
  | n + 2, _ => by
    have ih := pow_lt_pow_pos ha hab (n + 1) (Nat.succ_pos n)
    have hb : 0 < b := lt_of_le_of_lt ha hab
    rw [pow_succ, pow_succ]
    have h1 : a ^ (n + 1) * a <= b ^ (n + 1) * a := mul_le_mul_of_nonneg_right ih.le ha
    have h2 : b ^ (n + 1) * a < b ^ (n + 1) * b := mul_lt_mul_of_pos_left hab (pow_pos hb (n + 1))
    exact lt_of_le_of_lt h1 h2

private lemma sin_half_pos {th : Real} (hth : Membership.mem (Set.Ioo (0 : Real) Real.pi) th) :
    0 < Real.sin (th / 2) :=
  Real.sin_pos_of_pos_of_lt_pi (by linarith [hth.1]) (by linarith [hth.2, Real.pi_pos])

private lemma cos_half_pos {th : Real} (hth : Membership.mem (Set.Ioo (0 : Real) Real.pi) th) :
    0 < Real.cos (th / 2) :=
  Real.cos_pos_of_mem_Ioo (And.intro (by linarith [hth.1, Real.pi_pos]) (by linarith [hth.2]))

/-! ## Public Operator, Pfaffian, Supertrace & Haar Definitions -/

/-- Real `2n x 2n` block representation `[[X, -Y], [Y, X]]` of a complex `n x n` operator `X + i Y`. -/
def realComplexBlockMat {n : Nat} (X Y : Matrix (Fin n) (Fin n) Real) :
    Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Real :=
  Matrix.fromBlocks X (-Y) Y X

/-- Real `2n x 2n` symmetric block reduction `[[X, Y], [Y, X]]`. -/
def realSymBlockMat {n : Nat} (X Y : Matrix (Fin n) (Fin n) Real) :
    Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Real :=
  Matrix.fromBlocks X Y Y X

/-- Exact `2 x 2` off-diagonal Matsubara block `B_r = -i om_r I_2 - i g r K_2`
for a static Cartan background `X_9 = r T^3` at antiperiodic frequency `om_r`. -/
noncomputable def matsubaraStaticBlock (omr g r : Real) : Matrix (Fin 2) (Fin 2) Complex :=
  Matrix.of (fun i j =>
    if i = 0 /\ j = 0 then -Complex.I * (omr : Complex)
    else if i = 0 /\ j = 1 then -Complex.I * ((g * r : Real) : Complex)
    else if i = 1 /\ j = 0 then Complex.I * ((g * r : Real) : Complex)
    else -Complex.I * (omr : Complex))

/-- Full phase-reweighted 9D free energy `F_{9D} - T ln c` with `c = <cos th_Pf> > 0`. -/
noncomputable def pfaffianFreeEnergy9D (F9D T c : Real) : Real :=
  F9D - T * Real.log c

/-- Exact 16-supercharge BFSS stretched-string Schwinger heat-kernel supertrace
`K_16F(x) = 6 + 2 cosh(2x) - 8 cosh(x)`. -/
noncomputable def supertrace16F (x : Real) : Real :=
  6 + 2 * Real.cosh (2 * x) - 8 * Real.cosh x

/-- Pure-bosonic supertrace `K_bos(x) = 6 + 2 cosh(2x)` (0 fermions). -/
noncomputable def supertraceBos (x : Real) : Real :=
  6 + 2 * Real.cosh (2 * x)

/-- 8-supercharge supertrace `K_8F(x) = 2 + 2 cosh(2x) - 4 cosh(x)`. -/
noncomputable def supertrace8F (x : Real) : Real :=
  2 + 2 * Real.cosh (2 * x) - 4 * Real.cosh x

/-- Exact 16F BFSS Haar pair interaction potential on `(0, pi)`:
`V(th) = -2 log(2 sin(th/2)) - 16 log(cos(th/2))`. -/
noncomputable def bfssPairV (th : Real) : Real :=
  -2 * Real.log (2 * Real.sin (th / 2)) - 16 * Real.log (Real.cos (th / 2))

/-- Analytic first derivative `V'(th)` on `(0, pi)`. -/
noncomputable def bfssPairV' (th : Real) : Real :=
  -Real.cos (th / 2) / Real.sin (th / 2) + 8 * Real.sin (th / 2) / Real.cos (th / 2)

/-- Analytic second derivative `V''(th)` on `(0, pi)`. -/
noncomputable def bfssPairV'' (th : Real) : Real :=
  1 / (2 * Real.sin (th / 2) ^ 2) + 4 / Real.cos (th / 2) ^ 2

/-- Gross-Witten-Wadia ungapped nonnegative Haar rate-function (negative entropy `-S_Haar`) branch
`I_ungapped(u) = u^2` (`0 <= u <= 1/2`). -/
def gwwHaarUngapped (u : Real) : Real := u ^ 2

/-- Gross-Witten-Wadia gapped nonnegative Haar rate-function (negative entropy `-S_Haar`) branch
`I_gapped(u) = 1/4 - (1/2) log(2(1-u))` (`1/2 <= u < 1`). -/
noncomputable def gwwHaarGapped (u : Real) : Real :=
  (1 / 4 : Real) - (1 / 2 : Real) * Real.log (2 * (1 - u))

/-! ## Part I: Corrected `d <= 5` Quaternionic Kramers vs `d = 6` Real Structure,
  Anti-Reality Odd Lattice, Non-Normal Fredholm Phase `L^9` Envelope & Curved `S^3` Supertraces -/

/-- **`d <= 5` Quaternionic Kramers vs `d = 6` Real Structure Algebraic Dichotomy (`Spin(9)` Clifford)**:
In ANY associative unital ring `Alg` equipped with 9 Clifford generators `gam : Fin 9 -> Alg`
satisfying `gam i * gam i = 1` and `gam i * gam j + gam j * gam i = 0` (`i != j`):
1. `J78 := gam 6 * gam 7` obeys `J78^2 = -1` and commutes with `gam 0..gam 5` (defining the
   commuting complex structure across `d <= 6`);
2. `Q5 := gam 5 * gam 6 * gam 8` obeys `Q5^2 = -1`, anticommutes with `J78` and with `gam 0..gam 4`
   (quaternionic Kramers involution forcing real non-negative Pfaffian for `d <= 5`), while
   COMMUTING with `gam 5` (`Q5 * gam 5 = gam 5 * Q5`, breaking Kramers on the 6th spatial axis);
3. `T6 := gam 6` obeys `T6^2 = +1` and anticommutes with `J78` and all `gam 0..gam 5`
   (real structure permitting real `+-1` Pfaffian sign flips already at minimal `d = 6`). -/
theorem d5_quaternionic_kramers_vs_d6_real_structure_algebraic
    {Alg : Type*} [Ring Alg] (gam : Fin 9 -> Alg)
    (hsq : forall i : Fin 9, gam i * gam i = 1)
    (hanti : forall i j : Fin 9, Ne i j -> gam i * gam j + gam j * gam i = 0) :
    let J78 : Alg := gam 6 * gam 7
    let Q5 : Alg := gam 5 * gam 6 * gam 8
    let T6 : Alg := gam 6
    (J78 * J78 = -1 /\ forall i : Fin 9, i.1 < 6 -> J78 * gam i = gam i * J78) /\
    (Q5 * Q5 = -1 /\ Q5 * J78 + J78 * Q5 = 0 /\
      (forall i : Fin 9, i.1 < 5 -> Q5 * gam i + gam i * Q5 = 0) /\
      Q5 * gam 5 = gam 5 * Q5) /\
    (T6 * T6 = 1 /\ T6 * J78 + J78 * T6 = 0 /\
      forall i : Fin 9, i.1 < 6 -> T6 * gam i + gam i * T6 = 0) := by
  intro J78 Q5 T6
  have hswap : forall i j : Fin 9, Ne i j -> gam i * gam j = -(gam j * gam i) := fun i j hne =>
    eq_neg_of_add_eq_zero_left (hanti i j hne)
  have hJ2 : J78 * J78 = -1 := by
    dsimp only [J78]
    calc (gam 6 * gam 7) * (gam 6 * gam 7)
        = gam 6 * (gam 7 * gam 6) * gam 7 := by simp only [mul_assoc]
      _ = gam 6 * (-(gam 6 * gam 7)) * gam 7 := by rw [hswap 7 6 (by decide)]
      _ = -((gam 6 * gam 6) * (gam 7 * gam 7)) := by simp only [mul_neg, neg_mul, mul_assoc]
      _ = -1 := by rw [hsq 6, hsq 7, mul_one]
  have hJcomm : forall i : Fin 9, i.1 < 6 -> J78 * gam i = gam i * J78 := by
    intro i hi
    have h6i : Ne (6 : Fin 9) i := fun h => by subst h; omega
    have h7i : Ne (7 : Fin 9) i := fun h => by subst h; omega
    dsimp only [J78]
    calc (gam 6 * gam 7) * gam i = gam 6 * (gam 7 * gam i) := by rw [mul_assoc]
      _ = gam 6 * (-(gam i * gam 7)) := by rw [hswap 7 i h7i]
      _ = -((gam 6 * gam i) * gam 7) := by simp only [mul_neg, mul_assoc]
      _ = -((-(gam i * gam 6)) * gam 7) := by rw [hswap 6 i h6i]
      _ = gam i * (gam 6 * gam 7) := by simp only [neg_mul, neg_neg, mul_assoc]
  have hQ2 : Q5 * Q5 = -1 := by
    dsimp only [Q5]
    calc (gam 5 * gam 6 * gam 8) * (gam 5 * gam 6 * gam 8)
        = gam 5 * gam 6 * (gam 8 * gam 5) * gam 6 * gam 8 := by simp only [mul_assoc]
      _ = gam 5 * gam 6 * (-(gam 5 * gam 8)) * gam 6 * gam 8 := by rw [hswap 8 5 (by decide)]
      _ = -(gam 5 * (gam 6 * gam 5) * (gam 8 * gam 6) * gam 8) := by simp only [mul_neg, neg_mul, mul_assoc]
      _ = -(gam 5 * (-(gam 5 * gam 6)) * (-(gam 6 * gam 8)) * gam 8) := by
          rw [hswap 6 5 (by decide), hswap 8 6 (by decide)]
      _ = -((gam 5 * gam 5) * (gam 6 * gam 6) * (gam 8 * gam 8)) := by
          simp only [mul_neg, neg_mul, neg_neg, mul_assoc]
      _ = -1 := by rw [hsq 5, hsq 6, hsq 8, mul_one, mul_one]
  have hQJ : Q5 * J78 + J78 * Q5 = 0 := by
    dsimp only [Q5, J78]
    have h1 : (gam 5 * gam 6 * gam 8) * (gam 6 * gam 7) = -(gam 6 * gam 7 * (gam 5 * gam 6 * gam 8)) := by
      calc (gam 5 * gam 6 * gam 8) * (gam 6 * gam 7)
          = gam 5 * gam 6 * (gam 8 * gam 6) * gam 7 := by simp only [mul_assoc]
        _ = gam 5 * gam 6 * (-(gam 6 * gam 8)) * gam 7 := by rw [hswap 8 6 (by decide)]
        _ = -(gam 5 * (gam 6 * gam 6) * (gam 8 * gam 7)) := by simp only [mul_neg, neg_mul, mul_assoc]
        _ = -(gam 5 * (-(gam 7 * gam 8))) := by rw [hsq 6, mul_one, hswap 8 7 (by decide)]
        _ = (gam 5 * gam 7) * gam 8 := by simp only [mul_neg, neg_neg, mul_assoc]
        _ = (-(gam 7 * gam 5)) * gam 8 := by rw [hswap 5 7 (by decide)]
        _ = -(gam 7 * gam 5 * gam 8) := by simp only [neg_mul, mul_assoc]
        _ = -((gam 6 * gam 6) * (gam 7 * gam 5 * gam 8)) := by rw [hsq 6, one_mul]
        _ = -(gam 6 * (gam 6 * gam 7) * gam 5 * gam 8) := by simp only [mul_assoc]
        _ = -(gam 6 * (-(gam 7 * gam 6)) * gam 5 * gam 8) := by rw [hswap 6 7 (by decide)]
        _ = gam 6 * gam 7 * (gam 6 * gam 5) * gam 8 := by simp only [mul_neg, neg_mul, neg_neg, mul_assoc]
        _ = gam 6 * gam 7 * (-(gam 5 * gam 6)) * gam 8 := by rw [hswap 6 5 (by decide)]
        _ = -(gam 6 * gam 7 * (gam 5 * gam 6 * gam 8)) := by simp only [mul_neg, neg_mul, mul_assoc]
    rw [h1, neg_add_cancel]
  have hQanti : forall i : Fin 9, i.1 < 5 -> Q5 * gam i + gam i * Q5 = 0 := by
    intro i hi
    have h5i : Ne (5 : Fin 9) i := fun h => by subst h; omega
    have h6i : Ne (6 : Fin 9) i := fun h => by subst h; omega
    have h8i : Ne (8 : Fin 9) i := fun h => by subst h; omega
    dsimp only [Q5]
    have h1 : (gam 5 * gam 6 * gam 8) * gam i = -(gam i * (gam 5 * gam 6 * gam 8)) := by
      calc (gam 5 * gam 6 * gam 8) * gam i = gam 5 * gam 6 * (gam 8 * gam i) := by simp only [mul_assoc]
        _ = gam 5 * gam 6 * (-(gam i * gam 8)) := by rw [hswap 8 i h8i]
        _ = -(gam 5 * (gam 6 * gam i) * gam 8) := by simp only [mul_neg, mul_assoc]
        _ = -(gam 5 * (-(gam i * gam 6)) * gam 8) := by rw [hswap 6 i h6i]
        _ = (gam 5 * gam i) * gam 6 * gam 8 := by simp only [mul_neg, neg_mul, neg_neg, mul_assoc]
        _ = (-(gam i * gam 5)) * gam 6 * gam 8 := by rw [hswap 5 i h5i]
        _ = -(gam i * (gam 5 * gam 6 * gam 8)) := by simp only [neg_mul, mul_assoc]
    rw [h1, neg_add_cancel]
  have hQcomm5 : Q5 * gam 5 = gam 5 * Q5 := by
    dsimp only [Q5]
    calc (gam 5 * gam 6 * gam 8) * gam 5 = gam 5 * gam 6 * (gam 8 * gam 5) := by simp only [mul_assoc]
      _ = gam 5 * gam 6 * (-(gam 5 * gam 8)) := by rw [hswap 8 5 (by decide)]
      _ = -(gam 5 * (gam 6 * gam 5) * gam 8) := by simp only [mul_neg, mul_assoc]
      _ = -(gam 5 * (-(gam 5 * gam 6)) * gam 8) := by rw [hswap 6 5 (by decide)]
      _ = gam 5 * (gam 5 * gam 6 * gam 8) := by simp only [mul_neg, neg_mul, neg_neg, mul_assoc]
  have hT2 : T6 * T6 = 1 := hsq 6
  have hTJ : T6 * J78 + J78 * T6 = 0 := by
    dsimp only [T6, J78]
    have h1 : gam 6 * (gam 6 * gam 7) = -((gam 6 * gam 7) * gam 6) := by
      calc gam 6 * (gam 6 * gam 7) = (gam 6 * gam 6) * gam 7 := by rw [mul_assoc]
        _ = gam 7 := by rw [hsq 6, one_mul]
        _ = -(-(gam 6 * gam 6 * gam 7)) := by rw [hsq 6, one_mul, neg_neg]
        _ = -(gam 6 * (-(gam 6 * gam 7))) := by simp only [mul_neg, mul_assoc]
        _ = -(gam 6 * (gam 7 * gam 6)) := by rw [hswap 7 6 (by decide)]
        _ = -((gam 6 * gam 7) * gam 6) := by rw [mul_assoc]
    rw [h1, neg_add_cancel]
  have hTanti : forall i : Fin 9, i.1 < 6 -> T6 * gam i + gam i * T6 = 0 := by
    intro i hi
    have h6i : Ne (6 : Fin 9) i := fun h => by subst h; omega
    exact hanti 6 i h6i
  exact And.intro (And.intro hJ2 hJcomm)
    (And.intro (And.intro hQ2 (And.intro hQJ (And.intro hQanti hQcomm5)))
      (And.intro hT2 (And.intro hTJ hTanti)))

/-- **Matsubara Anti-Reality Exact Even-Trace Reality & Odd-Only Imaginary Parity Lattice**:
If an `n x n` complex operator `T` satisfies similarity anti-reality
`U * T = -(T.map (starRingEnd Complex)) * U` with invertible `U` (`U * Uinv = 1`, `Uinv * U = 1`,
in particular strict anti-reality `conj(T) = -T` when `U = 1`), then:
1. For ALL `k : Nat`, `conj(Tr(T^k)) = (-1)^k Tr(T^k)`;
2. Every even power has strictly real trace: `(Tr(T^(2 m))).im = 0` for ALL `m : Nat`;
3. Every odd power has purely imaginary trace: `(Tr(T^(2 m + 1))).re = 0` for ALL `m : Nat`. -/
theorem matsubara_anti_reality_even_trace_imag_zero {n : Nat}
    (T U Uinv : Matrix (Fin n) (Fin n) Complex)
    (hUl : Uinv * U = 1) (hUr : U * Uinv = 1)
    (hanti : U * T = -(T.map (starRingEnd Complex)) * U) :
    (forall k : Nat, starRingEnd Complex (Matrix.trace (T ^ k)) = (-1 : Complex) ^ k * Matrix.trace (T ^ k)) /\
    (forall m : Nat, (Matrix.trace (T ^ (2 * m))).im = 0) /\
    (forall m : Nat, (Matrix.trace (T ^ (2 * m + 1))).re = 0) := by
  have hmap_pow : forall k : Nat, (T ^ k).map (starRingEnd Complex) = (T.map (starRingEnd Complex)) ^ k := by
    intro k
    induction k with
    | zero =>
      ext i j; simp only [pow_zero, Matrix.map_apply, Matrix.one_apply]
      split_ifs <;> simp
    | succ k ih =>
      rw [pow_succ, pow_succ, <- ih]
      exact (RingHom.mapMatrix (starRingEnd Complex)).map_mul (T ^ k) T
  have hpow_conj : forall k : Nat, U * T ^ k = (HSMul.hSMul ((-1 : Complex) ^ k) ((T ^ k).map (starRingEnd Complex))) * U := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      have hmul_map : (T ^ k * T).map (starRingEnd Complex) =
          (T ^ k).map (starRingEnd Complex) * T.map (starRingEnd Complex) :=
        (RingHom.mapMatrix (starRingEnd Complex)).map_mul (T ^ k) T
      rw [pow_succ, <- mul_assoc, ih, mul_assoc, hanti, hmul_map]
      simp only [Matrix.smul_mul, Matrix.neg_mul, Matrix.mul_neg, mul_assoc, pow_succ]
      ext i j; simp only [Matrix.smul_apply, Matrix.neg_apply, smul_eq_mul]; ring
  have htr_all : forall k : Nat, starRingEnd Complex (Matrix.trace (T ^ k)) = (-1 : Complex) ^ k * Matrix.trace (T ^ k) := by
    intro k
    have h1 : T ^ k = Uinv * (U * T ^ k) := by rw [<- mul_assoc, hUl, one_mul]
    have htr1 : Matrix.trace (T ^ k) = (-1 : Complex) ^ k * Matrix.trace ((T ^ k).map (starRingEnd Complex)) := by
      conv_lhs => rw [h1, hpow_conj k]
      rw [Matrix.trace_mul_comm, mul_assoc, hUr, mul_one, Matrix.trace_smul, smul_eq_mul]
    have htr_conj : Matrix.trace ((T ^ k).map (starRingEnd Complex)) = starRingEnd Complex (Matrix.trace (T ^ k)) := by
      simp only [Matrix.trace, Matrix.diag, Matrix.map_apply, map_sum]
    rw [htr_conj] at htr1
    have hmul := congrArg (fun z : Complex => (-1 : Complex) ^ k * z) htr1
    have hsq1 : (-1 : Complex) ^ k * (-1 : Complex) ^ k = 1 := by
      rw [<- mul_pow]; norm_num
    rw [<- mul_assoc, hsq1, one_mul] at hmul
    exact hmul.symm
  refine And.intro htr_all (And.intro ?_ ?_)
  { intro m
    have h := htr_all (2 * m)
    have hev : (-1 : Complex) ^ (2 * m) = 1 := by rw [pow_mul]; norm_num
    rw [hev, one_mul] at h
    have him := congrArg Complex.im h
    simp only [Complex.conj_im] at him; linarith }
  { intro m
    have h := htr_all (2 * m + 1)
    have hodd : (-1 : Complex) ^ (2 * m + 1) = -1 := by rw [pow_succ, pow_mul]; norm_num
    rw [hodd, neg_one_mul] at h
    have hre := congrArg Complex.re h
    simp only [Complex.conj_re, Complex.neg_re] at hre; linarith }

/-- **Non-Normal Odd-Lattice Fredholm `L^9` Phase Envelope & Strict Improvement Over `1/(1-r)`**:
1. For spectral radius `0 <= r < 1`, `L9 >= 0`, and every truncation order `M : Nat`,
   the odd-lattice partial sum satisfies
   `sum_{m=0}^{M-1} (L9 r^(2m)) / (2 (9 + 2 m)) <= L9 / (18 (1 - r^2))`;
2. Whenever `0 < L9` and `0 < r < 1`, the odd-lattice envelope strictly beats the `1 - r` bound:
   `L9 / (18 (1 - r^2)) = (1 / (1 + r)) * (L9 / (18 (1 - r))) < L9 / (18 (1 - r))`;
3. **Non-Normal Weyl Window Witness**: for the upper-triangular `2 x 2` matrix `T = [[r, a], [0, r]]`
   with `0 < r < 1 <= a`, every eigenvalue equals `r < 1` (`det(z I - T) = (z - r)^2`) so the
   spectral-radius Fredholm `L^9` phase envelope converges while `||T e_2||^2 = r^2 + a^2 > 1` breaks
   `||T||_op < 1`. -/
theorem odd_lattice_leeyang_envelope_strictly_improves_one_minus_r
    (L9 r : Real) (M : Nat) (hL9 : 0 <= L9) (hr0 : 0 <= r) (hr1 : r < 1) :
    Finset.sum (Finset.range M) (fun m => (L9 * r ^ (2 * m)) / (2 * (9 + 2 * (m : Real)))) <=
      L9 / (18 * (1 - r ^ 2)) /\
    (0 < L9 -> 0 < r ->
      L9 / (18 * (1 - r ^ 2)) = (1 / (1 + r)) * (L9 / (18 * (1 - r))) /\
      L9 / (18 * (1 - r ^ 2)) < L9 / (18 * (1 - r))) /\
    (forall a : Real, 0 < r -> 1 <= a ->
      let T : Matrix (Fin 2) (Fin 2) Real :=
        Matrix.of (fun i j => if i = j then r else if i = 0 /\ j = 1 then a else 0)
      (forall z : Real, (HSMul.hSMul z (1 : Matrix (Fin 2) (Fin 2) Real) - T).det = (z - r) ^ 2) /\
      (let e2 : Fin 2 -> Real := fun i => if i = 1 then 1 else 0
       Finset.sum Finset.univ (fun i => (e2 i) ^ 2) = 1 /\
       1 < Finset.sum Finset.univ (fun i => (T.mulVec e2 i) ^ 2))) := by
  have hr2_lt1 : r ^ 2 < 1 := by nlinarith
  have h1mr2 : 0 < 1 - r ^ 2 := by linarith
  have h1mr : 0 < 1 - r := by linarith
  have hsum_le : Finset.sum (Finset.range M) (fun m => (L9 * r ^ (2 * m)) / (2 * (9 + 2 * (m : Real)))) <=
      L9 / (18 * (1 - r ^ 2)) := by
    have hterm : forall m, Membership.mem (Finset.range M) m ->
        (L9 * r ^ (2 * m)) / (2 * (9 + 2 * (m : Real))) <= (L9 / 18) * (r ^ 2) ^ m := by
      intro m _
      have hden : (18 : Real) <= 2 * (9 + 2 * (m : Real)) := by
        linarith [(Nat.cast_nonneg m : (0 : Real) <= (m : Real))]
      rw [pow_mul]
      calc (L9 * (r ^ 2) ^ m) / (2 * (9 + 2 * (m : Real)))
          <= (L9 * (r ^ 2) ^ m) / 18 := div_le_div_of_nonneg_left (by positivity) (by norm_num) hden
        _ = (L9 / 18) * (r ^ 2) ^ m := by ring
    have hgeom : Finset.sum (Finset.range M) (fun m => (r ^ 2) ^ m) <= 1 / (1 - r ^ 2) := by
      rw [geom_sum_eq hr2_lt1.ne]
      have h1 : ((r ^ 2) ^ M - 1) / (r ^ 2 - 1) = (1 - (r ^ 2) ^ M) / (1 - r ^ 2) := by
        field_simp [h1mr2.ne', (sub_ne_zero.mpr hr2_lt1.ne)]
        ring
      rw [h1]
      exact div_le_div_of_nonneg_right (by linarith [pow_nonneg (sq_nonneg r) M]) h1mr2.le
    calc Finset.sum (Finset.range M) (fun m => (L9 * r ^ (2 * m)) / (2 * (9 + 2 * (m : Real))))
        <= Finset.sum (Finset.range M) (fun m => (L9 / 18) * (r ^ 2) ^ m) := Finset.sum_le_sum hterm
      _ = (L9 / 18) * Finset.sum (Finset.range M) (fun m => (r ^ 2) ^ m) := by rw [<- Finset.mul_sum]
      _ <= (L9 / 18) * (1 / (1 - r ^ 2)) := mul_le_mul_of_nonneg_left hgeom (by positivity)
      _ = L9 / (18 * (1 - r ^ 2)) := by field_simp [h1mr2.ne']
  have hstrict : 0 < L9 -> 0 < r ->
      L9 / (18 * (1 - r ^ 2)) = (1 / (1 + r)) * (L9 / (18 * (1 - r))) /\
      L9 / (18 * (1 - r ^ 2)) < L9 / (18 * (1 - r)) := by
    intro hLp hrp
    have h1pr : 0 < 1 + r := by linarith
    have hfac : L9 / (18 * (1 - r ^ 2)) = (1 / (1 + r)) * (L9 / (18 * (1 - r))) := by
      have hdiff : 1 - r ^ 2 = (1 + r) * (1 - r) := by ring
      rw [hdiff]; field_simp [h1pr.ne', h1mr.ne']
    have hlt : L9 / (18 * (1 - r ^ 2)) < L9 / (18 * (1 - r)) := by
      rw [hfac]
      have hinv_lt1 : 1 / (1 + r) < 1 := (div_lt_one h1pr).mpr (by linarith)
      have hbase_pos : 0 < L9 / (18 * (1 - r)) := div_pos hLp (by linarith)
      nlinarith
    exact And.intro hfac hlt
  have hweyl : forall a : Real, 0 < r -> 1 <= a ->
      let T : Matrix (Fin 2) (Fin 2) Real :=
        Matrix.of (fun i j => if i = j then r else if i = 0 /\ j = 1 then a else 0)
      (forall z : Real, (HSMul.hSMul z (1 : Matrix (Fin 2) (Fin 2) Real) - T).det = (z - r) ^ 2) /\
      (let e2 : Fin 2 -> Real := fun i => if i = 1 then 1 else 0
       Finset.sum Finset.univ (fun i => (e2 i) ^ 2) = 1 /\
       1 < Finset.sum Finset.univ (fun i => (T.mulVec e2 i) ^ 2)) := by
    intro a hrp ha1 T
    have hdet : forall z : Real, (HSMul.hSMul z (1 : Matrix (Fin 2) (Fin 2) Real) - T).det = (z - r) ^ 2 := by
      intro z
      rw [Matrix.det_fin_two]
      simp [T]; ring
    refine And.intro hdet ?_
    intro e2
    have he2 : Finset.sum Finset.univ (fun i : Fin 2 => (e2 i) ^ 2) = 1 := by
      simp [e2]
    have hTe2 : Finset.sum Finset.univ (fun i : Fin 2 => (T.mulVec e2 i) ^ 2) = a ^ 2 + r ^ 2 := by
      simp [T, e2, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    exact And.intro he2 (by rw [hTe2]; nlinarith [sq_pos_of_pos hrp])
  exact And.intro hsum_le (And.intro hstrict hweyl)

/-- **Curved `S^3_n` & General `SO(8)` 16F Supertrace Vanishing `STr(M^{0,2,4,6}) = 0` & Exact `STr(M^8)`**:
For ANY 4 skew curvature eigenvalues `(f1, f2, f3, f4)` and arbitrary background mass shift `M0`:
with the 8 bosonic eigenvalues `M0 +- 2 f_a` (`a = 1..4`) and 8 chiral-spinor fermionic eigenvalues
`M0 + e1 f1 + e2 f2 + e3 f3 + e4 f4` (`e1 e2 e3 e4 = +1`):
1. `STr(M^0) = 0`, `STr(M^2) = 0`, `STr(M^4) = 0`, `STr(M^6) = 0` identically;
2. `STr(M^8) = 24 ((f1^4 + f2^4 + f3^4 + f4^4) - 2 sum_{a<b} f_a^2 f_b^2 - 8 f1 f2 f3 f4)`;
3. On 4D curved `S^3` backgrounds (`f3 = f4 = 0`), `STr(M^8) = 24 (f1^2 - f2^2)^2 >= 0`,
   vanishing iff self-dual `|f1| = |f2|`. -/
theorem curved_s3_16f_supertrace_m0_to_m6_vanish_and_m8_formula
    (M0 f1 f2 f3 f4 : Real) :
    let b : Fin 8 -> Real := fun i =>
      match i with
      | Fin.mk 0 _ => M0 + 2 * f1 | Fin.mk 1 _ => M0 - 2 * f1
      | Fin.mk 2 _ => M0 + 2 * f2 | Fin.mk 3 _ => M0 - 2 * f2
      | Fin.mk 4 _ => M0 + 2 * f3 | Fin.mk 5 _ => M0 - 2 * f3
      | Fin.mk 6 _ => M0 + 2 * f4 | Fin.mk 7 _ => M0 - 2 * f4
    let f : Fin 8 -> Real := fun j =>
      match j with
      | Fin.mk 0 _ => M0 + f1 + f2 + f3 + f4 | Fin.mk 1 _ => M0 + f1 + f2 - f3 - f4
      | Fin.mk 2 _ => M0 + f1 - f2 + f3 - f4 | Fin.mk 3 _ => M0 + f1 - f2 - f3 + f4
      | Fin.mk 4 _ => M0 - f1 + f2 + f3 - f4 | Fin.mk 5 _ => M0 - f1 + f2 - f3 + f4
      | Fin.mk 6 _ => M0 - f1 - f2 + f3 + f4 | Fin.mk 7 _ => M0 - f1 - f2 - f3 - f4
    let STr : Nat -> Real := fun k =>
      Finset.sum Finset.univ (fun i : Fin 8 => (b i) ^ k) -
      Finset.sum Finset.univ (fun j : Fin 8 => (f j) ^ k)
    STr 0 = 0 /\ STr 1 = 0 /\ STr 2 = 0 /\ STr 3 = 0 /\
    STr 4 = 24 * ((f1 ^ 4 + f2 ^ 4 + f3 ^ 4 + f4 ^ 4) -
      2 * (f1 ^ 2 * f2 ^ 2 + f1 ^ 2 * f3 ^ 2 + f1 ^ 2 * f4 ^ 2 +
           f2 ^ 2 * f3 ^ 2 + f2 ^ 2 * f4 ^ 2 + f3 ^ 2 * f4 ^ 2) -
      8 * f1 * f2 * f3 * f4) /\
    (f3 = 0 -> f4 = 0 -> STr 4 = 24 * (f1 ^ 2 - f2 ^ 2) ^ 2 /\ 0 <= STr 4) := by
  intro b f STr
  have h0 : STr 0 = 0 := by simp [STr, b, f, Fin.sum_univ_eight]
  have h1 : STr 1 = 0 := by simp [STr, b, f, Fin.sum_univ_eight]; ring
  have h2 : STr 2 = 0 := by simp [STr, b, f, Fin.sum_univ_eight]; ring
  have h3 : STr 3 = 0 := by simp [STr, b, f, Fin.sum_univ_eight]; ring
  have h4 : STr 4 = 24 * ((f1 ^ 4 + f2 ^ 4 + f3 ^ 4 + f4 ^ 4) -
      2 * (f1 ^ 2 * f2 ^ 2 + f1 ^ 2 * f3 ^ 2 + f1 ^ 2 * f4 ^ 2 +
           f2 ^ 2 * f3 ^ 2 + f2 ^ 2 * f4 ^ 2 + f3 ^ 2 * f4 ^ 2) -
      8 * f1 * f2 * f3 * f4) := by
    simp [STr, b, f, Fin.sum_univ_eight]; ring
  have hs3 : f3 = 0 -> f4 = 0 -> STr 4 = 24 * (f1 ^ 2 - f2 ^ 2) ^ 2 /\ 0 <= STr 4 := by
    intro hf3 hf4; subst hf3; subst hf4; rw [h4]
    have heq : 24 * ((f1 ^ 4 + f2 ^ 4 + 0 ^ 4 + 0 ^ 4) -
        2 * (f1 ^ 2 * f2 ^ 2 + f1 ^ 2 * 0 ^ 2 + f1 ^ 2 * 0 ^ 2 +
             f2 ^ 2 * 0 ^ 2 + f2 ^ 2 * 0 ^ 2 + 0 ^ 2 * 0 ^ 2) -
        8 * f1 * f2 * 0 * 0) = 24 * (f1 ^ 2 - f2 ^ 2) ^ 2 := by ring
    rw [heq]; exact And.intro rfl (by positivity)
  exact And.intro h0 (And.intro h1 (And.intro h2 (And.intro h3 (And.intro h4 hs3))))

/-! ## Part II: Complex vs Octonionic `d = 6` Block Reduction, Reflection Reality & Fredholm Zero Gap -/

/-- **Complex-Structure Real Block Determinant Positivity (`d <= 4` Zero Sign Problem)**:
For ANY `n : Nat` and ANY real matrices `X, Y : Matrix (Fin n) (Fin n) Real`:
1. `(Matrix.fromBlocks X (-Y) Y X).det = Complex.normSq ((X.map Complex.ofReal + I * Y.map Complex.ofReal).det)`;
2. `0 <= (Matrix.fromBlocks X (-Y) Y X).det`. -/
theorem complex_structure_real_block_det_nonneg {n : Nat}
    (X Y : Matrix (Fin n) (Fin n) Real) :
    (realComplexBlockMat X Y).det =
      Complex.normSq ((X.map Complex.ofReal + HSMul.hSMul Complex.I (Y.map Complex.ofReal)).det) /\
    0 <= (realComplexBlockMat X Y).det := by
  set XC : Matrix (Fin n) (Fin n) Complex := X.map Complex.ofReal
  set YC : Matrix (Fin n) (Fin n) Complex := Y.map Complex.ofReal
  set MC : Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Complex := Matrix.fromBlocks XC (-YC) YC XC
  have hmap : (realComplexBlockMat X Y).map Complex.ofReal = MC := by
    ext i j; cases i <;> cases j <;> simp [realComplexBlockMat, MC, XC, YC]
  set P : Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Complex :=
    Matrix.fromBlocks 1 0 (HSMul.hSMul Complex.I (1 : Matrix (Fin n) (Fin n) Complex)) 1
  set Q : Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Complex :=
    Matrix.fromBlocks 1 0 (HSMul.hSMul (-Complex.I) (1 : Matrix (Fin n) (Fin n) Complex)) 1
  have hPMQ : P * MC * Q =
      Matrix.fromBlocks (XC + HSMul.hSMul Complex.I YC) (-YC) 0 (XC - HSMul.hSMul Complex.I YC) := by
    dsimp only [P, MC, Q]
    rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
    congr 1 <;> ext i j <;> simp [smul_smul, Complex.I_mul_I] <;> ring
  have hdetP : P.det = 1 := by dsimp only [P]; simp
  have hdetQ : Q.det = 1 := by dsimp only [Q]; simp
  have hdet_MC : MC.det = (XC + HSMul.hSMul Complex.I YC).det * (XC - HSMul.hSMul Complex.I YC).det := by
    have h1 : (P * MC * Q).det = MC.det := by rw [Matrix.det_mul, Matrix.det_mul, hdetP, hdetQ, one_mul, mul_one]
    rw [<- h1, hPMQ]; simp
  have hconj_mat : XC - HSMul.hSMul Complex.I YC = (XC + HSMul.hSMul Complex.I YC).map (starRingEnd Complex) := by
    ext i j; simp [XC, YC, sub_eq_add_neg]
  have hconj_det : (XC - HSMul.hSMul Complex.I YC).det = starRingEnd Complex ((XC + HSMul.hSMul Complex.I YC).det) := by
    rw [hconj_mat]
    simpa [RingHom.mapMatrix_apply] using (RingHom.map_det (starRingEnd Complex) (XC + HSMul.hSMul Complex.I YC)).symm
  have hdet_C : ((realComplexBlockMat X Y).det : Complex) =
      (Complex.normSq ((XC + HSMul.hSMul Complex.I YC).det) : Complex) := by
    have hmap_det : ((realComplexBlockMat X Y).det : Complex) = ((realComplexBlockMat X Y).map Complex.ofReal).det := by
      have hfn : (realComplexBlockMat X Y).map Complex.ofRealHom = (realComplexBlockMat X Y).map Complex.ofReal := rfl
      rw [<- hfn]; simpa [RingHom.mapMatrix_apply] using (RingHom.map_det Complex.ofRealHom (realComplexBlockMat X Y))
    calc ((realComplexBlockMat X Y).det : Complex)
        = ((realComplexBlockMat X Y).map Complex.ofReal).det := hmap_det
      _ = MC.det := by rw [hmap]
      _ = (XC + HSMul.hSMul Complex.I YC).det * starRingEnd Complex ((XC + HSMul.hSMul Complex.I YC).det) := by
            rw [hdet_MC, hconj_det]
      _ = (Complex.normSq ((XC + HSMul.hSMul Complex.I YC).det) : Complex) := Complex.mul_conj _
  have hdet_eq : (realComplexBlockMat X Y).det = Complex.normSq ((XC + HSMul.hSMul Complex.I YC).det) :=
    Complex.ofReal_injective hdet_C
  exact And.intro hdet_eq (by rw [hdet_eq]; exact Complex.normSq_nonneg _)

/-- **Octonionic / `d = 6` Real Symmetric Block Reduction & Exact Sign-Flip Witness**:
In contrast to the complex-structure block `[[X, -Y], [Y, X]]` (`det >= 0` always):
1. For ANY real `n x n` matrices `X, Y`, `(Matrix.fromBlocks X Y Y X).det = (X - Y).det * (X + Y).det`;
2. For ANY real `n x n` matrix `A`, the skew-block `(Matrix.fromBlocks 0 A (-A^T) 0).det = A.det ^ 2`;
3. Concrete `n = 2` continuous real symmetric family `X = I_2, Y(t) = diag(2t, 0)` obeys
   `det [[X, Y(t)], [Y(t), X]] = 1 - 4 t^2`, flipping strictly from `+1 > 0` at `t = 0` to `-3 < 0`
   at `t = 1` (confirming real sign flips already at `d = 6`). -/
theorem octonionic_d6_symmetric_reduction_real_det :
    (forall {n : Nat} (X Y : Matrix (Fin n) (Fin n) Real),
      (realSymBlockMat X Y).det = (X - Y).det * (X + Y).det) /\
    (forall {n : Nat} (A : Matrix (Fin n) (Fin n) Real),
      (Matrix.fromBlocks (0 : Matrix (Fin n) (Fin n) Real) A (-A.transpose) 0).det = A.det ^ 2) /\
    (Exists fun X : Matrix (Fin 2) (Fin 2) Real => Exists fun Y : Real -> Matrix (Fin 2) (Fin 2) Real =>
      (forall t : Real, (realSymBlockMat X (Y t)).det = 1 - 4 * t ^ 2) /\
      0 < (realSymBlockMat X (Y 0)).det /\
      (realSymBlockMat X (Y 1)).det < 0) /\
    (Exists fun A : Matrix (Fin 2) (Fin 2) Real => A.det < 0 /\
      0 < (Matrix.fromBlocks (0 : Matrix (Fin 2) (Fin 2) Real) A (-A.transpose) 0).det) := by
  have hsym : forall {n : Nat} (X Y : Matrix (Fin n) (Fin n) Real),
      (realSymBlockMat X Y).det = (X - Y).det * (X + Y).det := by
    intro n X Y
    set P : Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Real := Matrix.fromBlocks 1 0 1 1
    set Q : Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Real := Matrix.fromBlocks 1 0 (-1) 1
    have hPMQ : P * realSymBlockMat X Y * Q = Matrix.fromBlocks (X - Y) Y 0 (X + Y) := by
      dsimp only [P, Q, realSymBlockMat]
      rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
      congr 1 <;> ext i j <;> simp <;> ring
    have hdetP : P.det = 1 := by dsimp only [P]; simp
    have hdetQ : Q.det = 1 := by dsimp only [Q]; simp
    have h1 : (P * realSymBlockMat X Y * Q).det = (realSymBlockMat X Y).det := by
      rw [Matrix.det_mul, Matrix.det_mul, hdetP, hdetQ, one_mul, mul_one]
    rw [<- h1, hPMQ]; simp
  have hskew : forall {n : Nat} (A : Matrix (Fin n) (Fin n) Real),
      (Matrix.fromBlocks (0 : Matrix (Fin n) (Fin n) Real) A (-A.transpose) 0).det = A.det ^ 2 := by
    intro n A
    set J : Matrix (Sum (Fin n) (Fin n)) (Sum (Fin n) (Fin n)) Real := Matrix.fromBlocks 0 1 (-1) 0
    have hJeq : J = realComplexBlockMat (0 : Matrix (Fin n) (Fin n) Real) (-1) := by
      dsimp only [J, realComplexBlockMat]; simp
    have hdetJ : J.det = 1 := by
      rw [hJeq, (complex_structure_real_block_det_nonneg (0 : Matrix (Fin n) (Fin n) Real) (-1)).1]
      have hmat : ((0 : Matrix (Fin n) (Fin n) Real).map Complex.ofReal +
          HSMul.hSMul Complex.I ((-1 : Matrix (Fin n) (Fin n) Real).map Complex.ofReal)) =
          HSMul.hSMul (-Complex.I) (1 : Matrix (Fin n) (Fin n) Complex) := by
        ext i j; by_cases hij : i = j <;> simp [hij]
      rw [hmat, Matrix.det_smul, Matrix.det_one, mul_one, Fintype.card_fin,
        map_pow, Complex.normSq_neg, Complex.normSq_I, one_pow]
    have hfac : Matrix.fromBlocks (0 : Matrix (Fin n) (Fin n) Real) A (-A.transpose) 0 =
        J * Matrix.fromBlocks A.transpose 0 0 A := by
      dsimp only [J]; rw [Matrix.fromBlocks_multiply]; simp
    rw [hfac, Matrix.det_mul, hdetJ, one_mul]; simp [Matrix.det_transpose, sq]
  refine And.intro hsym (And.intro hskew (And.intro ?_ ?_))
  { refine Exists.intro (1 : Matrix (Fin 2) (Fin 2) Real)
      (Exists.intro (fun t => Matrix.diagonal (fun i : Fin 2 => if i = 0 then 2 * t else 0)) (And.intro ?_ (And.intro ?_ ?_)))
    { intro t; rw [hsym]
      have h1 : (1 : Matrix (Fin 2) (Fin 2) Real) - Matrix.diagonal (fun i : Fin 2 => if i = 0 then 2 * t else 0) =
          Matrix.diagonal (fun i : Fin 2 => if i = 0 then 1 - 2 * t else 1) := by
        ext i j; fin_cases i <;> fin_cases j <;> simp
      have h2 : (1 : Matrix (Fin 2) (Fin 2) Real) + Matrix.diagonal (fun i : Fin 2 => if i = 0 then 2 * t else 0) =
          Matrix.diagonal (fun i : Fin 2 => if i = 0 then 1 + 2 * t else 1) := by
        ext i j; fin_cases i <;> fin_cases j <;> simp
      rw [h1, h2, Matrix.det_diagonal, Matrix.det_diagonal]; simp; ring }
    { rw [hsym]; dsimp only
      have h0 : Matrix.diagonal (fun i : Fin 2 => if i = 0 then 2 * (0 : Real) else 0) = 0 := by
        ext i j; fin_cases i <;> fin_cases j <;> simp
      rw [h0, sub_zero, add_zero, Matrix.det_one]; norm_num }
    { rw [hsym]; dsimp only
      have h1 : (1 : Matrix (Fin 2) (Fin 2) Real) - Matrix.diagonal (fun i : Fin 2 => if i = 0 then 2 * (1 : Real) else 0) =
          Matrix.diagonal (fun i : Fin 2 => if i = 0 then (-1 : Real) else 1) := by
        ext i j; fin_cases i <;> fin_cases j <;> norm_num
      have h2 : (1 : Matrix (Fin 2) (Fin 2) Real) + Matrix.diagonal (fun i : Fin 2 => if i = 0 then 2 * (1 : Real) else 0) =
          Matrix.diagonal (fun i : Fin 2 => if i = 0 then (3 : Real) else 1) := by
        ext i j; fin_cases i <;> fin_cases j <;> norm_num
      rw [h1, h2, Matrix.det_diagonal, Matrix.det_diagonal]; simp } }
  { refine Exists.intro (Matrix.diagonal (fun i : Fin 2 => if i = 0 then (-1 : Real) else 1)) (And.intro ?_ ?_)
    { rw [Matrix.det_diagonal]; simp }
    { rw [hskew, Matrix.det_diagonal]; simp } }

/-- **Reflection-Conjugation Real Pfaffian & Multivariate Polynomial Divisibility (`O(eps^(9-k))`)**:
1. Invertible conjugation `P * D = conj(D) * P` forces `D.det.im = 0`;
2. Any `p : MvPolynomial (Fin m) Real` odd under each reflection `X_i |-> -X_i` vanishes on all
   coordinate hyperplanes `X_i = 0`;
3. Any `p` vanishing on all hyperplanes `X_i = 0` is divisible by `prod_i X_i`, yielding exact
   `eps^m` amplitude and `eps^(2m)` variance suppression (`S^3`: `eps^5 / eps^10`, `S^2`: `eps^6 / eps^12`). -/
theorem reflection_conjugation_real_pfaffian_and_multilinear_divisibility :
    (forall {n : Nat} (D P : Matrix (Fin n) (Fin n) Complex),
      Ne P.det 0 -> P * D = D.map (starRingEnd Complex) * P -> D.det.im = 0) /\
    (forall {m : Nat} (p : MvPolynomial (Fin m) Real),
      (forall i : Fin m,
        MvPolynomial.aeval (R := Real) (Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i (-MvPolynomial.X i)) p = -p) ->
      forall i : Fin m,
        MvPolynomial.aeval (R := Real) (Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i 0) p = 0) /\
    (forall {m : Nat} (p : MvPolynomial (Fin m) Real),
      (forall i : Fin m,
        MvPolynomial.aeval (R := Real) (Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i 0) p = 0) ->
      Exists fun q : MvPolynomial (Fin m) Real =>
        p = (Finset.prod Finset.univ (fun i : Fin m => MvPolynomial.X i)) * q /\
        (forall (eps : Real) (v : Fin m -> Real),
          MvPolynomial.eval (fun i => eps * v i) p =
            eps ^ m * (Finset.prod Finset.univ (fun i : Fin m => v i)) * MvPolynomial.eval (fun i => eps * v i) q /\
          (MvPolynomial.eval (fun i => eps * v i) p) ^ 2 =
            eps ^ (2 * m) * ((Finset.prod Finset.univ (fun i : Fin m => v i)) * MvPolynomial.eval (fun i => eps * v i) q) ^ 2)) /\
    ((9 - 4 = 5 /\ 2 * (9 - 4) = 10) /\ (9 - 3 = 6 /\ 2 * (9 - 3) = 12)) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (by norm_num)))
  { intro n D P hP hconj
    have hdet := congrArg Matrix.det hconj
    have hmap_det : (D.map (starRingEnd Complex)).det = starRingEnd Complex D.det := by
      simpa [RingHom.mapMatrix_apply] using (RingHom.map_det (starRingEnd Complex) D).symm
    rw [Matrix.det_mul, Matrix.det_mul, hmap_det] at hdet
    have heq : D.det = starRingEnd Complex D.det := by
      have hsub : P.det * (D.det - starRingEnd Complex D.det) = 0 := by
        rw [mul_sub, hdet, mul_comm, sub_self]
      exact sub_eq_zero.mp ((mul_eq_zero.mp hsub).resolve_left hP)
    have him := congrArg Complex.im heq
    simp only [Complex.conj_im] at him; linarith }
  { intro m p hodd i
    let psi := MvPolynomial.aeval (R := Real) (Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i 0)
    let rho := MvPolynomial.aeval (R := Real) (Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i (-MvPolynomial.X i))
    have hcomp : psi.comp rho = psi := by
      apply MvPolynomial.algHom_ext
      intro j; by_cases hji : j = i
      { subst hji; simp [psi, rho] }
      { simp [psi, rho, Function.update_of_ne hji] }
    have hneg : psi p = -(psi p) := by
      calc psi p = (psi.comp rho) p := by rw [hcomp]
        _ = psi (rho p) := rfl
        _ = psi (-p) := by rw [hodd i]
        _ = -(psi p) := map_neg psi p
    ext s
    have hcoeff := congrArg (fun q : MvPolynomial (Fin m) Real => q.coeff s) hneg
    rw [MvPolynomial.coeff_neg] at hcoeff
    have hcz : (0 : MvPolynomial (Fin m) Real).coeff s = 0 := rfl
    rw [hcz]; linarith }
  { intro m p hvan
    have hsupp_pos : forall s, Membership.mem p.support s -> forall i : Fin m, 1 <= s i := by
      intro s hs i; by_contra hlt
      have hsi0 : s i = 0 := by omega
      let phi := MvPolynomial.aeval (R := Real) (Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i 0)
      have hphi_mon : forall (d : Finsupp (Fin m) Nat) (c : Real),
          phi (MvPolynomial.monomial d c) = if d i = 0 then MvPolynomial.monomial d c else 0 := by
        intro d c; dsimp only [phi]; rw [MvPolynomial.aeval_monomial]
        by_cases hdi : d i = 0
        { simp only [hdi, ite_true]; rw [MvPolynomial.monomial_eq, MvPolynomial.algebraMap_eq]; congr 1
          rw [Finsupp.prod_of_support_subset _ (Finset.subset_univ d.support) _ (by simp)]
          rw [Finsupp.prod_of_support_subset _ (Finset.subset_univ d.support) _ (by simp)]
          refine Finset.prod_congr rfl (fun j _ => ?_)
          by_cases hji : j = i
          { subst hji; simp [hdi] }
          { simp [Function.update_of_ne hji] } }
        { simp only [hdi, ite_false]
          have hzero : (d.prod (fun j k => Function.update (MvPolynomial.X : Fin m -> MvPolynomial (Fin m) Real) i 0 j ^ k)) = 0 := by
            rw [Finsupp.prod]
            refine Finset.prod_eq_zero (Finsupp.mem_support_iff.mpr hdi) ?_
            simp [zero_pow hdi]
          rw [hzero, mul_zero] }
      have hcoeff : (phi p).coeff s = p.coeff s := by
        conv_lhs => rw [p.as_sum]
        rw [map_sum, MvPolynomial.coeff_sum]
        have hterm : forall d, Membership.mem p.support d ->
            (phi (MvPolynomial.monomial d (p.coeff d))).coeff s = if d = s then p.coeff s else 0 := by
          intro d _; rw [hphi_mon]
          by_cases hdi : d i = 0
          { simp only [hdi, ite_true, MvPolynomial.coeff_monomial]
            by_cases hds : d = s; { subst hds; simp }; { simp [hds] } }
          { simp only [hdi, ite_false]
            have hcz : (0 : MvPolynomial (Fin m) Real).coeff s = 0 := rfl
            rw [hcz]; have hds : Ne d s := fun h => hdi (by rw [h]; exact hsi0)
            simp [hds] }
        rw [Finset.sum_congr rfl hterm, Finset.sum_ite_eq' p.support s]; simp [hs]
      have h0 : phi p = 0 := hvan i
      have hcz : (0 : MvPolynomial (Fin m) Real).coeff s = 0 := rfl
      rw [h0, hcz] at hcoeff
      exact MvPolynomial.mem_support_iff.mp hs hcoeff.symm
    let e : Finsupp (Fin m) Nat := Finset.sum Finset.univ (fun i : Fin m => Finsupp.single i 1)
    have he_apply : forall i : Fin m, e i = 1 := fun i => by simp [e]
    have hprod_aux : forall t : Finset (Fin m),
        Finset.prod t (fun i => (MvPolynomial.X i : MvPolynomial (Fin m) Real)) =
          MvPolynomial.monomial (Finset.sum t (fun i => Finsupp.single i 1)) 1 := by
      intro t
      induction t using Finset.induction_on with
      | empty => simp [MvPolynomial.monomial_zero']
      | insert a t ha ih =>
        rw [Finset.prod_insert ha, Finset.sum_insert ha, ih, MvPolynomial.X, MvPolynomial.monomial_mul_monomial, mul_one]
    have hprod_eq : Finset.prod Finset.univ (fun i : Fin m => (MvPolynomial.X i : MvPolynomial (Fin m) Real)) =
        MvPolynomial.monomial e 1 := hprod_aux Finset.univ
    let q : MvPolynomial (Fin m) Real := Finset.sum p.support (fun s => MvPolynomial.monomial (s - e) (p.coeff s))
    have hdiv : p = (Finset.prod Finset.univ (fun i : Fin m => MvPolynomial.X i)) * q := by
      rw [hprod_eq]; dsimp only [q]; rw [Finset.mul_sum]
      conv_lhs => rw [p.as_sum]
      refine Finset.sum_congr rfl (fun s hs => ?_)
      rw [MvPolynomial.monomial_mul_monomial, one_mul]
      have hexp : e + (s - e) = s := by
        ext j; have h1 : 1 <= s j := hsupp_pos s hs j; simp [he_apply j]; omega
      rw [hexp]
    refine Exists.intro q (And.intro hdiv ?_)
    intro eps v
    have heval : MvPolynomial.eval (fun i => eps * v i) p =
        eps ^ m * (Finset.prod Finset.univ (fun i : Fin m => v i)) * MvPolynomial.eval (fun i => eps * v i) q := by
      conv_lhs => rw [hdiv]
      rw [map_mul, map_prod]
      simp only [MvPolynomial.eval_X, Finset.prod_mul_distrib, Finset.prod_const, Finset.card_fin]
    exact And.intro heval (by rw [heval]; ring) }

/-- **Commuting Cartan Matsubara Determinant Strict Positivity**:
For any finite family of Matsubara frequencies `om_k` and Cartan Yukawa eigenvalues `y_k`,
`prod_k (om_k^2 + y_k^2) > 0` whenever every mode has `om_k != 0 \/ y_k != 0`. -/
theorem commuting_cartan_matsubara_det_pos {idx : Type*} [Fintype idx]
    (om y : idx -> Real) (hnz : forall k, Ne (om k) 0 \/ Ne (y k) 0) :
    0 < Finset.prod Finset.univ (fun k : idx => om k ^ 2 + y k ^ 2) := by
  refine Finset.prod_pos (fun k _ => ?_)
  cases hnz k with
  | inl hom => linarith [sq_pos_of_ne_zero hom, sq_nonneg (y k)]
  | inr hy => linarith [sq_nonneg (om k), sq_pos_of_ne_zero hy]

/-- **Fredholm-Phase Complex-Zero Disk Gap Non-Vanishing**:
If every complex zero satisfies `r0 <= ||z_k||` (`r0 > 0`), then `prod_k (1 - z / z_k) != 0`
throughout the entire open disk `||z|| < r0`. -/
theorem leeyang_zero_gap_nonvanishing {idx : Type*} [Fintype idx]
    (zeros : idx -> Complex) (r0 : Real) (hr0 : 0 < r0)
    (hgap : forall k, r0 <= norm (zeros k)) (z : Complex) (hz : norm z < r0) :
    Ne (Finset.prod Finset.univ (fun k : idx => (1 : Complex) - z / zeros k)) 0 := by
  rw [Finset.prod_ne_zero_iff]
  intro k _
  have hzk_pos : 0 < norm (zeros k) := lt_of_lt_of_le hr0 (hgap k)
  intro hzero
  have heq : z / zeros k = 1 := (sub_eq_zero.mp hzero).symm
  have hnorm1 : norm (z / zeros k) = 1 := by rw [heq, norm_one]
  rw [norm_div] at hnorm1
  have hlt1 : norm z / norm (zeros k) < 1 := (div_lt_one hzk_pos).2 (lt_of_lt_of_le hz (hgap k))
  linarith

/-! ## Part III: Matsubara Static Block, 4-Tier High-`T` Exponents, `S_9` Envelope & Phase Penalty -/

/-- **Static Matsubara Dirac Block Exact Determinant Positivity**:
For `omr > 0` and real `(g, r)`, `det(B_r) = -(omr^2 + (g r)^2)` and
`det(B_r) / det(B_r|_{r=0}) = 1 + (g r / omr)^2 >= 1` (zero complex phase). -/
theorem matsubara_static_block_exact_det_positivity (omr g r : Real) (hom : 0 < omr) :
    (matsubaraStaticBlock omr g r).det = -(((omr ^ 2 + (g * r) ^ 2 : Real) : Complex)) /\
    (matsubaraStaticBlock omr g r).det / (matsubaraStaticBlock omr 0 0).det =
      ((1 + (g * r / omr) ^ 2 : Real) : Complex) := by
  have hdet : forall a b c : Real, (matsubaraStaticBlock a b c).det = -(((a ^ 2 + (b * c) ^ 2 : Real) : Complex)) := by
    intro a b c; unfold matsubaraStaticBlock
    rw [Matrix.det_fin_two]; simp only [Matrix.of_apply, Fin.isValue, show Ne (0 : Fin 2) 1 by decide,
      show Ne (1 : Fin 2) 0 by decide, ite_false, and_false, false_and]
    push_cast
    calc -Complex.I * (a : Complex) * (-Complex.I * (a : Complex)) -
          -Complex.I * ((b : Complex) * (c : Complex)) * (Complex.I * ((b : Complex) * (c : Complex)))
        = Complex.I ^ 2 * ((a : Complex) ^ 2 + ((b : Complex) * (c : Complex)) ^ 2) := by ring
      _ = -((a : Complex) ^ 2 + ((b : Complex) * (c : Complex)) ^ 2) := by rw [Complex.I_sq]; ring
  have h1 := hdet omr g r
  have h0 := hdet omr 0 0
  refine And.intro h1 ?_
  rw [h1, h0]
  have hom_ne : Ne (omr : Complex) 0 := Complex.ofReal_ne_zero.mpr hom.ne'
  push_cast; field_simp [hom_ne]; ring

/-- **Ensemble Pfaffian Phase-Reweighting Cosine Variance Bound**:
1. Pointwise bound `1 - x^2 / 2 <= cos x <= 1` for all `x : Real`;
2. For any discrete probability distribution `p_i >= 0`, `sum p_i = 1`,
   `1 - (1/2) sum p_i th_i^2 <= sum p_i cos(th_i) <= 1`. -/
theorem pfaffian_phase_reweighting_cosine_variance_bound {idx : Type*} (s : Finset idx)
    (p th : idx -> Real) (hp : forall i, Membership.mem s i -> 0 <= p i) (hsum : Finset.sum s p = 1) :
    (forall x : Real, 1 - x ^ 2 / 2 <= Real.cos x /\ Real.cos x <= 1) /\
    (1 - (1 / 2 : Real) * Finset.sum s (fun i => p i * (th i) ^ 2) <= Finset.sum s (fun i => p i * Real.cos (th i)) /\
      Finset.sum s (fun i => p i * Real.cos (th i)) <= 1) := by
  have hcos_lb_nonneg : forall x : Real, 0 <= x -> 1 - x ^ 2 / 2 <= Real.cos x := by
    intro x hx
    have hsin_le : forall u : Real, 0 <= u -> Real.sin u <= u := by
      intro u hu
      have hdg : forall t : Real, HasDerivAt (fun r : Real => r - Real.sin r) (1 - Real.cos t) t :=
        fun t => (hasDerivAt_id t).sub (Real.hasDerivAt_sin t)
      have hmono : MonotoneOn (fun r : Real => r - Real.sin r) (Set.Ici 0) :=
        monotoneOn_of_deriv_nonneg (convex_Ici 0)
          (fun t _ => (hdg t).continuousAt.continuousWithinAt)
          (fun t _ => (hdg t).differentiableAt.differentiableWithinAt)
          (fun t _ => by rw [(hdg t).deriv]; linarith [Real.cos_le_one t])
      have h0 := hmono (le_refl (0 : Real)) hu hu
      simp only [sub_zero, Real.sin_zero] at h0; linarith
    have hdf : forall t : Real, HasDerivAt (fun r : Real => Real.cos r - (1 - r ^ 2 / 2)) (t - Real.sin t) t := by
      intro t
      have h1 := Real.hasDerivAt_cos t
      have h2 : HasDerivAt (fun r : Real => 1 - r ^ 2 / 2) (-t) t := by
        have hp2 := (hasDerivAt_pow 2 t).div_const (2 : Real)
        convert (hasDerivAt_const t (1 : Real)).sub hp2 using 1; push_cast; ring
      convert h1.sub h2 using 1; ring
    have hmono_f : MonotoneOn (fun r : Real => Real.cos r - (1 - r ^ 2 / 2)) (Set.Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0)
        (fun t _ => (hdf t).continuousAt.continuousWithinAt)
        (fun t _ => (hdf t).differentiableAt.differentiableWithinAt)
        (fun t ht => by rw [interior_Ici] at ht; rw [(hdf t).deriv]; linarith [hsin_le t ht.le])
    have h0 := hmono_f (le_refl (0 : Real)) hx hx
    simp only [Real.cos_zero, zero_pow (by norm_num : Ne 2 0), zero_div, sub_zero, sub_self] at h0; linarith
  have hpt : forall x : Real, 1 - x ^ 2 / 2 <= Real.cos x /\ Real.cos x <= 1 := fun x =>
    And.intro (by
      by_cases hx : 0 <= x; { exact hcos_lb_nonneg x hx }
      { push Not at hx; have hn := hcos_lb_nonneg (-x) (by linarith); rwa [Real.cos_neg, neg_sq] at hn })
      (Real.cos_le_one x)
  refine And.intro hpt (And.intro ?_ ?_)
  { calc 1 - (1 / 2 : Real) * Finset.sum s (fun i => p i * (th i) ^ 2)
        = Finset.sum s p - Finset.sum s (fun i => (1 / 2 : Real) * (p i * (th i) ^ 2)) := by rw [hsum, Finset.mul_sum]
      _ = Finset.sum s (fun i => p i * (1 - (th i) ^ 2 / 2)) := by
            rw [<- Finset.sum_sub_distrib]; exact Finset.sum_congr rfl (fun _ _ => by ring)
      _ <= Finset.sum s (fun i => p i * Real.cos (th i)) :=
            Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hpt (th i)).1 (hp i hi)) }
  { calc Finset.sum s (fun i => p i * Real.cos (th i))
        <= Finset.sum s (fun i => p i * 1) :=
          Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hpt (th i)).2 (hp i hi))
      _ = 1 := by simpa using hsum }

/-- **All-Order Fredholm-Schatten `S_9` Geometric-Tail Envelope**:
For `u = ||T||_op in [0, 1)` and `s9 >= 0`, every odd-lattice finite partial sum satisfies
`sum_{m < M} (s9^9 u^(2m)) / (2 (9 + 2 m)) <= s9^9 / (18 (1 - u))`. -/
theorem fredholm_schatten_s9_phase_envelope_bound (s9 u : Real) (M : Nat)
    (hs9 : 0 <= s9) (hu0 : 0 <= u) (hu1 : u < 1) :
    Finset.sum (Finset.range M) (fun m => (s9 ^ 9 * u ^ (2 * m)) / (2 * (9 + 2 * (m : Real)))) <=
      s9 ^ 9 / (18 * (1 - u)) := by
  have h1mu : 0 < 1 - u := sub_pos.mpr hu1
  have hterm : forall m, Membership.mem (Finset.range M) m ->
      (s9 ^ 9 * u ^ (2 * m)) / (2 * (9 + 2 * (m : Real))) <= (s9 ^ 9 / 18) * u ^ m := by
    intro m _
    have hden : (18 : Real) <= 2 * (9 + 2 * (m : Real)) := by
      linarith [(Nat.cast_nonneg m : (0 : Real) <= (m : Real))]
    have hup : u ^ (2 * m) <= u ^ m := pow_le_pow_of_le_one hu0 hu1.le (by omega : m <= 2 * m)
    calc (s9 ^ 9 * u ^ (2 * m)) / (2 * (9 + 2 * (m : Real)))
        <= (s9 ^ 9 * u ^ (2 * m)) / 18 := div_le_div_of_nonneg_left (by positivity) (by norm_num) hden
      _ = (s9 ^ 9 / 18) * u ^ (2 * m) := by ring
      _ <= (s9 ^ 9 / 18) * u ^ m := mul_le_mul_of_nonneg_left hup (by positivity)
  have hgeom : Finset.sum (Finset.range M) (fun m => u ^ m) <= 1 / (1 - u) := by
    rw [geom_sum_eq hu1.ne]
    have h1 : (u ^ M - 1) / (u - 1) = (1 - u ^ M) / (1 - u) := by
      field_simp [h1mu.ne', sub_ne_zero.mpr hu1.ne]; ring
    rw [h1]; exact div_le_div_of_nonneg_right (by linarith [pow_nonneg hu0 M]) h1mu.le
  calc Finset.sum (Finset.range M) (fun m => (s9 ^ 9 * u ^ (2 * m)) / (2 * (9 + 2 * (m : Real))))
      <= Finset.sum (Finset.range M) (fun m => (s9 ^ 9 / 18) * u ^ m) := Finset.sum_le_sum hterm
    _ = (s9 ^ 9 / 18) * Finset.sum (Finset.range M) (fun m => u ^ m) := by rw [<- Finset.mul_sum]
    _ <= (s9 ^ 9 / 18) * (1 / (1 - u)) := mul_le_mul_of_nonneg_left hgeom (by positivity)
    _ = s9 ^ 9 / (18 * (1 - u)) := by field_simp [h1mu.ne']

/-- **4-Tier High-`T` Pfaffian Exponent Hierarchy, Exact `N^(8/27)` Threshold & Non-Crossing Gap**:
1. Strict 4-tier scaling order: `-45/4 < -33/4 < -15/2 < -27/4`;
2. Exact large-`N` Fredholm-Schatten `S_9` threshold root `N^2 * ((N^(8/27))^(-3/4))^9 = 1`
   strictly dominating `N^(4/27)` for all `N > 1`;
3. Non-crossing criterion `exp(-bdF) < (1 - eps)(1 - Theta^2 / 2) - eps` implies strict 9D
   free-energy gap `0 < bdF + log((1 - eps)(1 - Theta^2 / 2) - eps)`. -/
theorem pfaffian_four_tier_highT_and_largeN_8_over_27_threshold
    (N eps Theta bdF : Real) (hN : 1 < N) :
    ((-(45 / 4 : Real)) < -(33 / 4 : Real) /\ -(33 / 4 : Real) < -(15 / 2 : Real) /\ -(15 / 2 : Real) < -(27 / 4 : Real)) /\
    (N ^ 2 * ((N ^ (8 / 27 : Real)) ^ (-(3 / 4 : Real))) ^ 9 = 1 /\ N ^ (4 / 27 : Real) < N ^ (8 / 27 : Real)) /\
    (Real.exp (-bdF) < (1 - eps) * (1 - Theta ^ 2 / 2) - eps ->
      0 < bdF + Real.log ((1 - eps) * (1 - Theta ^ 2 / 2) - eps)) := by
  have hNpos : 0 < N := by linarith
  have hroot : N ^ 2 * ((N ^ (8 / 27 : Real)) ^ (-(3 / 4 : Real))) ^ 9 = 1 := by
    rw [<- Real.rpow_mul hNpos.le, <- Real.rpow_natCast _ 9, <- Real.rpow_mul hNpos.le]
    have hexp : (8 / 27 : Real) * -(3 / 4 : Real) * ((9 : Nat) : Real) = -2 := by norm_num
    rw [hexp, <- Real.rpow_natCast N 2, <- Real.rpow_add hNpos]; norm_num
  have hgap : Real.exp (-bdF) < (1 - eps) * (1 - Theta ^ 2 / 2) - eps ->
      0 < bdF + Real.log ((1 - eps) * (1 - Theta ^ 2 / 2) - eps) := by
    intro hcrit
    have hlog := Real.log_lt_log (Real.exp_pos (-bdF)) hcrit
    rw [Real.log_exp] at hlog; linarith
  exact And.intro (by norm_num) (And.intro (And.intro hroot (Real.rpow_lt_rpow_of_exponent_lt hN (by norm_num))) hgap)

/-- **`beta`-Weighted 9D-vs-`S^3` Pfaffian Crossing Criterion & Low-`T` Counterexample**:
1. `exp(-beta F_9D^full) = c exp(-beta F_9D)`, and `F_9D^full > F_S3 <-> -T log c > F_S3 - F_9D <-> -log c > beta (F_S3 - F_9D)`;
2. At `T < 1` (`beta > 1`), whenever `dF < -log c < beta dF`, 9D remains strictly favored (explicit
   witness `T = 1/5, dF = 1/2, c = exp(-6/5)`). -/
theorem pfaffian_beta_weighted_9d_vs_s3_crossing_iff
    (F9D FS3 T c : Real) (hT : 0 < T) (hc : 0 < c) :
    let beta := Inv.inv T
    Real.exp (-beta * pfaffianFreeEnergy9D F9D T c) = c * Real.exp (-beta * F9D) /\
    (c * Real.exp (-beta * F9D) < Real.exp (-beta * FS3) <-> pfaffianFreeEnergy9D F9D T c > FS3) /\
    (pfaffianFreeEnergy9D F9D T c > FS3 <-> -T * Real.log c > FS3 - F9D) /\
    (-T * Real.log c > FS3 - F9D <-> -Real.log c > beta * (FS3 - F9D)) /\
    (T < 1 -> 0 < FS3 - F9D -> FS3 - F9D < -Real.log c -> -Real.log c < beta * (FS3 - F9D) ->
      pfaffianFreeEnergy9D F9D T c < FS3) /\
    (let Tw : Real := 1 / 5
     let betaw := Inv.inv Tw
     let dFw : Real := 1 / 2
     let cw := Real.exp (-(6 / 5 : Real))
     dFw < -Real.log cw /\ -Real.log cw < betaw * dFw /\ pfaffianFreeEnergy9D 0 Tw cw < dFw) := by
  intro beta
  have hbeta_pos : 0 < beta := inv_pos.mpr hT
  have hz_rew : Real.exp (-beta * pfaffianFreeEnergy9D F9D T c) = c * Real.exp (-beta * F9D) := by
    dsimp only [pfaffianFreeEnergy9D, beta]
    have harg : -Inv.inv T * (F9D - T * Real.log c) = Real.log c + (-Inv.inv T * F9D) := by
      field_simp [hT.ne']; ring
    rw [harg, Real.exp_add, Real.exp_log hc]
  have hz_iff : c * Real.exp (-beta * F9D) < Real.exp (-beta * FS3) <-> pfaffianFreeEnergy9D F9D T c > FS3 := by
    rw [<- hz_rew, Real.exp_lt_exp]
    constructor
    { intro h; nlinarith }
    { intro h; have h1 : beta * FS3 < beta * pfaffianFreeEnergy9D F9D T c := mul_lt_mul_of_pos_left h hbeta_pos; linarith }
  have h1 : pfaffianFreeEnergy9D F9D T c > FS3 <-> -T * Real.log c > FS3 - F9D := by
    dsimp only [pfaffianFreeEnergy9D]; constructor <;> intro h <;> linarith
  have h2 : -T * Real.log c > FS3 - F9D <-> -Real.log c > beta * (FS3 - F9D) := by
    dsimp only [beta]; constructor
    { intro h; have hm := mul_lt_mul_of_pos_left h hbeta_pos
      have hl : Inv.inv T * (-T * Real.log c) = -Real.log c := by field_simp [hT.ne']
      linarith }
    { intro h; have hm := mul_lt_mul_of_pos_left h hT
      have hr : T * (Inv.inv T * (FS3 - F9D)) = FS3 - F9D := by field_simp [hT.ne']
      linarith }
  have hlowT : T < 1 -> 0 < FS3 - F9D -> FS3 - F9D < -Real.log c -> -Real.log c < beta * (FS3 - F9D) ->
      pfaffianFreeEnergy9D F9D T c < FS3 := by
    intro _ _ _ hlt
    have hm := mul_lt_mul_of_pos_left hlt hT
    have hr : T * (beta * (FS3 - F9D)) = FS3 - F9D := by dsimp only [beta]; field_simp [hT.ne']
    dsimp only [pfaffianFreeEnergy9D]; linarith
  have hwit : let Tw : Real := 1 / 5; let betaw := Inv.inv Tw; let dFw : Real := 1 / 2
      let cw := Real.exp (-(6 / 5 : Real))
      dFw < -Real.log cw /\ -Real.log cw < betaw * dFw /\ pfaffianFreeEnergy9D 0 Tw cw < dFw := by
    intro Tw betaw dFw cw; dsimp only [Tw, betaw, dFw, cw, pfaffianFreeEnergy9D]
    rw [Real.log_exp]; norm_num
  exact And.intro hz_rew (And.intro hz_iff (And.intro h1 (And.intro h2 (And.intro hlowT hwit))))

/-- **Pfaffian Phase-Penalty Lower-Bound Chain (on `|th_i| <= pi`) & `d <= 5` Zero-Phase Vanishing**:
Proves `1 - c <= -log c`, `1 - cos th = 2 sin^2(th/2)`, Jordan's inequality `(th / pi)^2 <= sin^2(th/2)`
on `|th| <= pi`, the ensemble chain `(2 / pi^2) sum w_i th_i^2 <= 2 sum w_i sin^2(th_i/2) = 1 - <cos th> <= -log <cos th>`,
and exact zero-phase vanishing when `th_i = 0`. -/
theorem pfaffian_phase_penalty_lower_bound_and_low_dim_vanishing :
    (forall c : Real, 0 < c -> 1 - c <= -Real.log c) /\
    (forall th : Real, 1 - Real.cos th = 2 * (Real.sin (th / 2)) ^ 2 /\ 0 <= 1 - Real.cos th) /\
    (forall th : Real, abs th <= Real.pi -> (th / Real.pi) ^ 2 <= (Real.sin (th / 2)) ^ 2) /\
    (forall {m : Nat} (w th : Fin m -> Real),
      (forall i, 0 <= w i) -> Finset.sum Finset.univ w = 1 -> (forall i, abs (th i) <= Real.pi) ->
      let c := Finset.sum Finset.univ (fun i => w i * Real.cos (th i))
      0 < c ->
      (2 / Real.pi ^ 2) * Finset.sum Finset.univ (fun i => w i * (th i) ^ 2) <=
        2 * Finset.sum Finset.univ (fun i => w i * (Real.sin (th i / 2)) ^ 2) /\
      2 * Finset.sum Finset.univ (fun i => w i * (Real.sin (th i / 2)) ^ 2) = 1 - c /\
      1 - c <= -Real.log c) /\
    (forall {m : Nat} (w : Fin m -> Real), Finset.sum Finset.univ w = 1 ->
      Finset.sum Finset.univ (fun i => w i * Real.cos 0) = 1 /\
      -Real.log (Finset.sum Finset.univ (fun i => w i * Real.cos 0)) = 0 /\
      1 - Finset.sum Finset.univ (fun i => w i * Real.cos 0) = 0) := by
  have hlog_lb : forall c : Real, 0 < c -> 1 - c <= -Real.log c := fun c hc => by linarith [Real.log_le_sub_one_of_pos hc]
  have htrig : forall th : Real, 1 - Real.cos th = 2 * (Real.sin (th / 2)) ^ 2 /\ 0 <= 1 - Real.cos th := by
    intro th
    have hcos : Real.cos th = 1 - 2 * (Real.sin (th / 2)) ^ 2 := by
      have h1 := Real.cos_two_mul (th / 2)
      rw [show 2 * (th / 2) = th by ring] at h1
      nlinarith [Real.sin_sq_add_cos_sq (th / 2)]
    exact And.intro (by linarith) (by rw [show 1 - Real.cos th = 2 * (Real.sin (th / 2)) ^ 2 by linarith]; positivity)
  have hjordan_pos : forall x : Real, 0 <= x -> x <= Real.pi / 2 -> (2 / Real.pi) * x <= Real.sin x := by
    intro x hx0 hxpi
    cases eq_or_lt_of_le hx0 with
    | inl hx => subst hx; simp
    | inr hx_pos =>
      cases eq_or_lt_of_le hxpi with
      | inl hx =>
        subst hx; rw [Real.sin_pi_div_two]
        have h1 : (2 / Real.pi) * (Real.pi / 2) = 1 := by field_simp [Real.pi_pos.ne']
        linarith
      | inr hx_lt =>
        by_contra hlt; push Not at hlt
        let f : Real -> Real := fun t => Real.sin t - (2 / Real.pi) * t
        have hf0 : f 0 = 0 := by dsimp only [f]; simp
        have hfpi : f (Real.pi / 2) = 0 := by dsimp only [f]; rw [Real.sin_pi_div_two]; field_simp [Real.pi_pos.ne']; ring
        have hfx : f x < 0 := by dsimp only [f]; linarith
        have hderiv : forall t : Real, HasDerivAt f (Real.cos t - 2 / Real.pi) t := fun t =>
          (Real.hasDerivAt_sin t).fun_sub (by simpa using (hasDerivAt_id t).const_mul (2 / Real.pi))
        have hcont : Continuous f := Real.continuous_sin.sub (continuous_const.mul continuous_id)
        cases exists_hasDerivAt_eq_slope f (fun t => Real.cos t - 2 / Real.pi) hx_pos hcont.continuousOn (fun t _ => hderiv t) with
        | intro c1 hc1 =>
        cases exists_hasDerivAt_eq_slope f (fun t => Real.cos t - 2 / Real.pi) hx_lt hcont.continuousOn (fun t _ => hderiv t) with
        | intro c2 hc2 =>
        have hmv1 := hc1.2; rw [hf0, sub_zero, sub_zero] at hmv1
        have hmv2 := hc2.2; rw [hfpi, zero_sub] at hmv2
        have hcos1_lt : Real.cos c1 < 2 / Real.pi := by have : f x / x < 0 := div_neg_of_neg_of_pos hfx hx_pos; linarith
        have hcos2_gt : 2 / Real.pi < Real.cos c2 := by have : 0 < -f x / (Real.pi / 2 - x) := div_pos (neg_pos.mpr hfx) (sub_pos.mpr hx_lt); linarith
        have hanti : Real.cos c2 < Real.cos c1 :=
          Real.strictAntiOn_cos (Set.mem_Icc.mpr (And.intro hc1.1.1.le (by linarith [hc1.1.2, hx_lt, Real.pi_pos])))
            (Set.mem_Icc.mpr (And.intro (by linarith [hc2.1.1, hx_pos]) (by linarith [hc2.1.2, Real.pi_pos]))) (lt_trans hc1.1.2 hc2.1.1)
        linarith
  have hjordan : forall th : Real, abs th <= Real.pi -> (th / Real.pi) ^ 2 <= (Real.sin (th / 2)) ^ 2 := by
    intro th hth
    have h1 := hjordan_pos (abs th / 2) (by positivity) (by linarith)
    have hsin_abs : Real.sin (abs th / 2) = abs (Real.sin (th / 2)) := by
      cases le_total 0 th with
      | inl hnn => rw [abs_of_nonneg hnn, abs_of_nonneg (Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith [abs_of_nonneg hnn]))]
      | inr hnp =>
        rw [abs_of_nonpos hnp]
        have hneg : -th / 2 = -(th / 2) := by ring
        rw [hneg, Real.sin_neg]
        have hnn_s : 0 <= Real.sin (-th / 2) := Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith [abs_of_nonpos hnp])
        rw [hneg, Real.sin_neg] at hnn_s; rw [abs_of_nonpos (by linarith)]
    rw [hsin_abs] at h1
    have hlin : abs th / Real.pi <= abs (Real.sin (th / 2)) := by linarith [show (2 / Real.pi) * (abs th / 2) = abs th / Real.pi by ring]
    have hsq := pow_le_pow_nonneg (div_nonneg (abs_nonneg th) Real.pi_pos.le) hlin 2
    rwa [div_pow, sq_abs, sq_abs, <- div_pow] at hsq
  have hens : forall {m : Nat} (w th : Fin m -> Real),
      (forall i, 0 <= w i) -> Finset.sum Finset.univ w = 1 -> (forall i, abs (th i) <= Real.pi) ->
      let c := Finset.sum Finset.univ (fun i => w i * Real.cos (th i))
      0 < c ->
      (2 / Real.pi ^ 2) * Finset.sum Finset.univ (fun i => w i * (th i) ^ 2) <=
        2 * Finset.sum Finset.univ (fun i => w i * (Real.sin (th i / 2)) ^ 2) /\
      2 * Finset.sum Finset.univ (fun i => w i * (Real.sin (th i / 2)) ^ 2) = 1 - c /\
      1 - c <= -Real.log c := by
    intro m w th hw hw1 hth c hc
    have h1 : (2 / Real.pi ^ 2) * Finset.sum Finset.univ (fun i => w i * (th i) ^ 2) <=
        2 * Finset.sum Finset.univ (fun i => w i * (Real.sin (th i / 2)) ^ 2) := by
      rw [Finset.mul_sum, Finset.mul_sum]
      refine Finset.sum_le_sum (fun i _ => ?_)
      have hj := hjordan (th i) (hth i); rw [div_pow] at hj
      have hm := mul_le_mul_of_nonneg_left hj (mul_nonneg (by norm_num : (0 : Real) <= 2) (hw i))
      linarith [show 2 * w i * ((th i) ^ 2 / Real.pi ^ 2) = (2 / Real.pi ^ 2) * (w i * (th i) ^ 2) by ring,
        show 2 * w i * (Real.sin (th i / 2)) ^ 2 = 2 * (w i * (Real.sin (th i / 2)) ^ 2) by ring]
    have h2 : 2 * Finset.sum Finset.univ (fun i => w i * (Real.sin (th i / 2)) ^ 2) = 1 - c := by
      dsimp only [c]; rw [Finset.mul_sum, <- hw1, <- Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl (fun i _ => ?_)
      have ht := (htrig (th i)).1
      calc 2 * (w i * (Real.sin (th i / 2)) ^ 2) = w i * (2 * (Real.sin (th i / 2)) ^ 2) := by ring
        _ = w i * (1 - Real.cos (th i)) := by rw [<- ht]
        _ = w i - w i * Real.cos (th i) := by ring
    exact And.intro h1 (And.intro h2 (hlog_lb c hc))
  have hzero : forall {m : Nat} (w : Fin m -> Real), Finset.sum Finset.univ w = 1 ->
      Finset.sum Finset.univ (fun i => w i * Real.cos 0) = 1 /\
      -Real.log (Finset.sum Finset.univ (fun i => w i * Real.cos 0)) = 0 /\
      1 - Finset.sum Finset.univ (fun i => w i * Real.cos 0) = 0 := by
    intro m w hw1
    have hc1 : Finset.sum Finset.univ (fun i => w i * Real.cos 0) = 1 := by simp [hw1]
    rw [hc1]; simp
  exact And.intro hlog_lb (And.intro htrig (And.intro hjordan (And.intro hens hzero)))

/-- **16F SUSY Heat-Kernel Supertrace Exact Cancellation, Positivity & Bosonic/8F Contrasts**:
Proves `K_16F(x) = 4 (cosh x - 1)^2 = 16 sinh^4(x/2) >= 0`, exact zero characterization
`K_16F(x) = 0 <-> x = 0`, exact vanishing of derivatives orders `0, 1, 2, 3` at `x = 0`,
4th derivative `24`, and strict non-vanishing for pure bosons (`K_bos(x) >= 8`, `K_bos(0) = 8`)
and 8-supercharge (`K_8F''(0) = 4`). -/
theorem sw_susy_16f_supertrace_cancellation_and_neg_ctrl (x : Real) :
    supertrace16F x = 4 * (Real.cosh x - 1) ^ 2 /\
    supertrace16F x = 16 * (Real.sinh (x / 2)) ^ 4 /\
    0 <= supertrace16F x /\
    (supertrace16F x = 0 <-> x = 0) /\
    supertrace16F 0 = 0 /\
    deriv supertrace16F 0 = 0 /\
    deriv (deriv supertrace16F) 0 = 0 /\
    deriv (deriv (deriv supertrace16F)) 0 = 0 /\
    deriv (deriv (deriv (deriv supertrace16F))) 0 = 24 /\
    8 <= supertraceBos x /\
    supertraceBos 0 = 8 /\
    deriv (deriv supertrace8F) 0 = 4 := by
  have hcosh2 : forall t : Real, Real.cosh (2 * t) = 2 * (Real.cosh t) ^ 2 - 1 := fun t => by
    have h := Real.cosh_add t t; rw [show t + t = 2 * t by ring] at h; nlinarith [Real.cosh_sq_sub_sinh_sq t]
  have hcosh_half : forall t : Real, Real.cosh t - 1 = 2 * (Real.sinh (t / 2)) ^ 2 := fun t => by
    have h := Real.cosh_add (t / 2) (t / 2); rw [show t / 2 + t / 2 = t by ring] at h; nlinarith [Real.cosh_sq_sub_sinh_sq (t / 2)]
  have hfac1 : supertrace16F x = 4 * (Real.cosh x - 1) ^ 2 := by unfold supertrace16F; rw [hcosh2 x]; ring
  have hfac2 : supertrace16F x = 16 * (Real.sinh (x / 2)) ^ 4 := by rw [hfac1, hcosh_half x]; ring
  have hnn : 0 <= supertrace16F x := by rw [hfac1]; positivity
  have hzero_iff : supertrace16F x = 0 <-> x = 0 := by
    rw [hfac1]
    constructor
    { intro h
      have hc1 : Real.cosh x = 1 := by linarith [sq_eq_zero_iff.mp (by linarith : (Real.cosh x - 1) ^ 2 = 0)]
      by_contra hne
      have hgt : 1 < Real.cosh x := by
        rw [Real.cosh_eq]
        have hpos := Real.exp_pos x
        have hinv : Real.exp x * Real.exp (-x) = 1 := by rw [<- Real.exp_add, add_neg_cancel, Real.exp_zero]
        have hne1 : Ne (Real.exp x) 1 := fun he1 => hne (Real.exp_injective (by simpa [Real.exp_zero] using he1))
        nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne1)]
      linarith }
    { intro hx; subst hx; simp }
  have hbos_ge8 : 8 <= supertraceBos x := by
    unfold supertraceBos
    have hc1 : 1 <= Real.cosh (2 * x) := by
      rw [Real.cosh_eq]
      have hpos := Real.exp_pos (2 * x)
      have hinv : Real.exp (2 * x) * Real.exp (-(2 * x)) = 1 := by rw [<- Real.exp_add, add_neg_cancel, Real.exp_zero]
      nlinarith [sq_nonneg (Real.exp (2 * x) - 1)]
    linarith
  have hd_cosh : forall t : Real, HasDerivAt Real.cosh (Real.sinh t) t := by
    intro t
    have heq : Real.cosh = fun u : Real => (Real.exp u + Real.exp (-u)) / 2 := funext Real.cosh_eq
    rw [heq, Real.sinh_eq]
    have h2 : HasDerivAt (fun u : Real => Real.exp (-u)) (-Real.exp (-t)) t := by simpa using (hasDerivAt_neg t).exp
    simpa [sub_eq_add_neg] using ((Real.hasDerivAt_exp t).add h2).div_const (2 : Real)
  have hd_sinh : forall t : Real, HasDerivAt Real.sinh (Real.cosh t) t := by
    intro t
    have heq : Real.sinh = fun u : Real => (Real.exp u - Real.exp (-u)) / 2 := funext Real.sinh_eq
    rw [heq, Real.cosh_eq]
    have h2 : HasDerivAt (fun u : Real => Real.exp (-u)) (-Real.exp (-t)) t := by simpa using (hasDerivAt_neg t).exp
    simpa [sub_neg_eq_add] using ((Real.hasDerivAt_exp t).sub h2).div_const (2 : Real)
  have hd_cosh2 : forall t : Real, HasDerivAt (fun u => Real.cosh (2 * u)) (2 * Real.sinh (2 * t)) t := fun t => by
    have hlin : HasDerivAt (fun u : Real => 2 * u) 2 t := by simpa using (hasDerivAt_id t).const_mul (2 : Real)
    simpa [Function.comp_def, mul_comm] using (hd_cosh (2 * t)).comp t hlin
  have hd_sinh2 : forall t : Real, HasDerivAt (fun u => Real.sinh (2 * u)) (2 * Real.cosh (2 * t)) t := fun t => by
    have hlin : HasDerivAt (fun u : Real => 2 * u) 2 t := by simpa using (hasDerivAt_id t).const_mul (2 : Real)
    simpa [Function.comp_def, mul_comm] using (hd_sinh (2 * t)).comp t hlin
  have hd1 : deriv supertrace16F = fun t => 4 * Real.sinh (2 * t) - 8 * Real.sinh t := by
    ext t; exact (by unfold supertrace16F; convert ((hasDerivAt_const t (6 : Real)).add ((hd_cosh2 t).const_mul 2)).sub ((hd_cosh t).const_mul 8) using 1; ring : HasDerivAt supertrace16F _ t).deriv
  have hd2 : deriv (deriv supertrace16F) = fun t => 8 * Real.cosh (2 * t) - 8 * Real.cosh t := by
    rw [hd1]; ext t; exact (by convert ((hd_sinh2 t).const_mul 4).sub ((hd_sinh t).const_mul 8) using 1; ring : HasDerivAt (fun u => 4 * Real.sinh (2 * u) - 8 * Real.sinh u) _ t).deriv
  have hd3 : deriv (deriv (deriv supertrace16F)) = fun t => 16 * Real.sinh (2 * t) - 8 * Real.sinh t := by
    rw [hd2]; ext t; exact (by convert ((hd_cosh2 t).const_mul 8).sub ((hd_cosh t).const_mul 8) using 1; ring : HasDerivAt (fun u => 8 * Real.cosh (2 * u) - 8 * Real.cosh u) _ t).deriv
  have hd4 : deriv (deriv (deriv (deriv supertrace16F))) = fun t => 32 * Real.cosh (2 * t) - 8 * Real.cosh t := by
    rw [hd3]; ext t; exact (by convert ((hd_sinh2 t).const_mul 16).sub ((hd_sinh t).const_mul 8) using 1; ring : HasDerivAt (fun u => 16 * Real.sinh (2 * u) - 8 * Real.sinh u) _ t).deriv
  have hd1_8f : deriv supertrace8F = fun t => 4 * Real.sinh (2 * t) - 4 * Real.sinh t := by
    ext t; exact (by unfold supertrace8F; convert ((hasDerivAt_const t (2 : Real)).add ((hd_cosh2 t).const_mul 2)).sub ((hd_cosh t).const_mul 4) using 1; ring : HasDerivAt supertrace8F _ t).deriv
  have hd2_8f : deriv (deriv supertrace8F) = fun t => 8 * Real.cosh (2 * t) - 4 * Real.cosh t := by
    rw [hd1_8f]; ext t; exact (by convert ((hd_sinh2 t).const_mul 4).sub ((hd_sinh t).const_mul 4) using 1; ring : HasDerivAt (fun u => 4 * Real.sinh (2 * u) - 4 * Real.sinh u) _ t).deriv
  refine And.intro hfac1 (And.intro hfac2 (And.intro hnn (And.intro hzero_iff (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro hbos_ge8 (And.intro ?_ ?_))))))))))
  { simp [supertrace16F]; norm_num }
  { rw [hd1]; simp }
  { rw [hd2]; simp }
  { rw [hd3]; simp }
  { rw [hd4]; simp; norm_num }
  { simp [supertraceBos]; norm_num }
  { rw [hd2_8f]; simp; norm_num }

/-- **Matsubara Finite-Measure Markov Tail Tightness**:
If weights `w_i >= 0` have finite second Matsubara moment `secMom = sum w_i k_i^2`, then the tail
mass on `|k_i| >= K` (`K > 0`) is bounded above by `secMom / K^2`. -/
theorem matsubara_markov_tail_bound {idx : Type*} (s : Finset idx) (w k : idx -> Real) (K : Real)
    (hw : forall i, Membership.mem s i -> 0 <= w i) (hK : 0 < K) :
    Finset.sum (s.filter (fun i => K <= abs (k i))) w <= (Finset.sum s (fun i => w i * (k i) ^ 2)) / K ^ 2 := by
  have hK2 : 0 < K ^ 2 := sq_pos_of_pos hK
  refine le_div_of_mul_le_pos hK2 ?_
  rw [Finset.sum_mul]
  calc Finset.sum (s.filter (fun i => K <= abs (k i))) (fun i => w i * K ^ 2)
      <= Finset.sum (s.filter (fun i => K <= abs (k i))) (fun i => w i * (k i) ^ 2) := by
          refine Finset.sum_le_sum (fun i hi => ?_)
          rw [Finset.mem_filter] at hi
          have hsq : K ^ 2 <= (k i) ^ 2 := by rw [<- sq_abs (k i)]; nlinarith [hi.2]
          exact mul_le_mul_of_nonneg_left hsq (hw i hi.1)
    _ <= Finset.sum s (fun i => w i * (k i) ^ 2) :=
          Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) (fun i hi _ => mul_nonneg (hw i hi) (sq_nonneg _))

/-! ## Part IV: 1-Loop 16F Polyakov Pair-Potential Convexity, Helly-Triple Exclusion & Gross-Witten-Wadia Transition -/

/-- Exact first derivative `HasDerivAt bfssPairV (bfssPairV' th) th` on `(0, pi)`. -/
theorem bfssPairV_hasDerivAt {th : Real} (hth : Membership.mem (Set.Ioo (0 : Real) Real.pi) th) :
    HasDerivAt bfssPairV (bfssPairV' th) th := by
  have hs : Ne (Real.sin (th / 2)) 0 := (sin_half_pos hth).ne'
  have hc : Ne (Real.cos (th / 2)) 0 := (cos_half_pos hth).ne'
  have hhalf : HasDerivAt (fun t : Real => t / 2) (1 / 2) th := by simpa using (hasDerivAt_id th).div_const (2 : Real)
  have hsin := hhalf.sin
  have hcos := hhalf.cos
  have hlog1 := (hsin.const_mul 2).log (by positivity : Ne (2 * Real.sin (th / 2)) 0)
  have hlog2 := hcos.log hc
  have hcomb := (hlog1.const_mul (-2)).sub (hlog2.const_mul 16)
  convert hcomb using 1
  { funext t; rfl }
  { unfold bfssPairV'; field_simp [hs, hc]; ring }

/-- Exact second derivative `HasDerivAt bfssPairV' (bfssPairV'' th) th` on `(0, pi)`. -/
theorem bfssPairV'_hasDerivAt {th : Real} (hth : Membership.mem (Set.Ioo (0 : Real) Real.pi) th) :
    HasDerivAt bfssPairV' (bfssPairV'' th) th := by
  have hs : Ne (Real.sin (th / 2)) 0 := (sin_half_pos hth).ne'
  have hc : Ne (Real.cos (th / 2)) 0 := (cos_half_pos hth).ne'
  have hhalf : HasDerivAt (fun t : Real => t / 2) (1 / 2) th := by simpa using (hasDerivAt_id th).div_const (2 : Real)
  have hsin := hhalf.sin
  have hcos := hhalf.cos
  have ht1 := hcos.neg.div hsin hs
  have ht2 := (hsin.const_mul 8).div hcos hc
  have hcomb := ht1.add ht2
  convert hcomb using 1
  { funext t; rfl }
  { unfold bfssPairV''
    simp only [Pi.neg_apply]
    have hsc := Real.sin_sq_add_cos_sq (th / 2)
    field_simp [hs, hc]
    have hsc' : Real.sin (th / 2) ^ 2 + Real.cos (th / 2) ^ 2 = 1 := hsc
    linear_combination -(Real.cos (th / 2) ^ 2 + 8 * Real.sin (th / 2) ^ 2) * hsc' }

/-- **McCann `W_2` Uniform Displacement Convexity Bound on `(0, pi)`**:
`V''(th) = 1 / (2 sin^2(th/2)) + 4 / cos^2(th/2) >= 9/2 + 2 sqrt 2`. -/
theorem bfssPairV_second_deriv_uniform_lb {th : Real} (hth : Membership.mem (Set.Ioo (0 : Real) Real.pi) th) :
    (9 / 2 : Real) + 2 * Real.sqrt 2 <= bfssPairV'' th := by
  unfold bfssPairV''
  set s := Real.sin (th / 2) ^ 2; set c := Real.cos (th / 2) ^ 2
  have hs : 0 < s := sq_pos_of_pos (sin_half_pos hth)
  have hc : 0 < c := sq_pos_of_pos (cos_half_pos hth)
  have hsc : s + c = 1 := Real.sin_sq_add_cos_sq (th / 2)
  have hsq : 0 <= (Real.sqrt (c / (2 * s)) - Real.sqrt (4 * s / c)) ^ 2 := sq_nonneg _
  have hprod : Real.sqrt (c / (2 * s)) * Real.sqrt (4 * s / c) = Real.sqrt 2 := by
    rw [<- Real.sqrt_mul (by positivity)]; congr 1; field_simp [hs.ne', hc.ne']; ring
  have hdecomp : 1 / (2 * s) + 4 / c = 9 / 2 + (c / (2 * s) + 4 * s / c) := by
    field_simp [hs.ne', hc.ne']; nlinarith [hsc]
  have hsq_exp : (Real.sqrt (c / (2 * s)) - Real.sqrt (4 * s / c)) ^ 2 = c / (2 * s) + 4 * s / c - 2 * Real.sqrt 2 := by
    have h1 := Real.sq_sqrt (by positivity : 0 <= c / (2 * s))
    have h2 := Real.sq_sqrt (by positivity : 0 <= 4 * s / c)
    calc (Real.sqrt (c / (2 * s)) - Real.sqrt (4 * s / c)) ^ 2
        = Real.sqrt (c / (2 * s)) ^ 2 + Real.sqrt (4 * s / c) ^ 2 -
          2 * (Real.sqrt (c / (2 * s)) * Real.sqrt (4 * s / c)) := by ring
      _ = c / (2 * s) + 4 * s / c - 2 * Real.sqrt 2 := by rw [h1, h2, hprod]
  linarith

/-- Convexity of `bfssPairV` on `(0, pi)`. -/
theorem bfssPairV_convex_on_Ioo : ConvexOn Real (Set.Ioo 0 Real.pi) bfssPairV := by
  have hd1 : forall x, Membership.mem (Set.Ioo (0 : Real) Real.pi) x -> deriv bfssPairV x = bfssPairV' x :=
    fun x hx => (bfssPairV_hasDerivAt hx).deriv
  have hd2 : forall x, Membership.mem (Set.Ioo (0 : Real) Real.pi) x -> 0 <= deriv bfssPairV' x := fun x hx => by
    rw [(bfssPairV'_hasDerivAt hx).deriv]
    linarith [bfssPairV_second_deriv_uniform_lb hx, Real.sqrt_nonneg 2]
  have hmono' : MonotoneOn bfssPairV' (Set.Ioo 0 Real.pi) :=
    monotoneOn_of_deriv_nonneg (convex_Ioo 0 Real.pi)
      (fun x hx => (bfssPairV'_hasDerivAt hx).continuousAt.continuousWithinAt)
      (fun x hx => (bfssPairV'_hasDerivAt (interior_subset hx)).differentiableAt.differentiableWithinAt)
      (fun x hx => hd2 x (interior_subset hx))
  refine MonotoneOn.convexOn_of_deriv (convex_Ioo 0 Real.pi)
    (fun x hx => (bfssPairV_hasDerivAt hx).continuousAt.continuousWithinAt)
    (fun x hx => (bfssPairV_hasDerivAt (interior_subset hx)).differentiableAt.differentiableWithinAt)
    (fun x hx y hy hxy => ?_)
  rw [hd1 x (interior_subset hx), hd1 y (interior_subset hy)]
  exact hmono' (interior_subset hx) (interior_subset hy) hxy

/-- Exact global minimum lower bound of `bfssPairV` on `(0, pi)`:
`18 log 3 - 26 log 2 <= bfssPairV th` for all `th in (0, pi)`. -/
theorem bfssPairV_global_min_lb {th : Real} (hth : Membership.mem (Set.Ioo (0 : Real) Real.pi) th) :
    18 * Real.log 3 - 26 * Real.log 2 <= bfssPairV th := by
  set s := Real.sin (th / 2) ^ 2; set c := Real.cos (th / 2) ^ 2
  have hs : 0 < s := sq_pos_of_pos (sin_half_pos hth)
  have hc : 0 < c := sq_pos_of_pos (cos_half_pos hth)
  have hsc : s + c = 1 := Real.sin_sq_add_cos_sq (th / 2)
  set t := 9 * s - 1
  have h1 : 9 * s <= Real.exp t := by linarith [Real.add_one_le_exp t]
  have h2 : 9 * c / 8 <= Real.exp (-t / 8) := by
    have heq : 9 * c / 8 = -t / 8 + 1 := by linarith
    linarith [Real.add_one_le_exp (-t / 8)]
  have h2pow : (9 * c / 8) ^ 8 <= Real.exp (-t) := by
    calc (9 * c / 8) ^ 8 <= (Real.exp (-t / 8)) ^ 8 := pow_le_pow_nonneg (by positivity) h2 8
      _ = Real.exp (8 * (-t / 8)) := by rw [<- Real.exp_nat_mul]; norm_num
      _ = Real.exp (-t) := by congr 1; ring
  have hprod : (9 * s) * (9 * c / 8) ^ 8 <= 1 := by
    calc (9 * s) * (9 * c / 8) ^ 8 <= Real.exp t * Real.exp (-t) := mul_le_mul h1 h2pow (by positivity) (Real.exp_pos t).le
      _ = Real.exp (t + -t) := (Real.exp_add t (-t)).symm
      _ = 1 := by simp
  have hlog_le : Real.log ((9 * s) * (9 * c / 8) ^ 8) <= 0 := by
    simpa [Real.log_one] using Real.log_le_log (by positivity) hprod
  have hlog_exp : Real.log ((9 * s) * (9 * c / 8) ^ 8) = 18 * Real.log 3 - 24 * Real.log 2 + Real.log s + 8 * Real.log c := by
    have h9 : (9 : Real) = 3 ^ 2 := by norm_num
    have h8 : (8 : Real) = 2 ^ 3 := by norm_num
    rw [Real.log_mul (by positivity) (by positivity), Real.log_pow (9 * c / 8) 8,
      Real.log_mul (by norm_num) hs.ne', Real.log_div (by positivity) (by norm_num),
      Real.log_mul (by norm_num) hc.ne', h9, h8, Real.log_pow (3 : Real) 2, Real.log_pow (2 : Real) 3]
    push_cast; ring
  have hV_eq : bfssPairV th = -2 * Real.log 2 - Real.log s - 8 * Real.log c := by
    unfold bfssPairV
    rw [Real.log_mul (by norm_num) (sin_half_pos hth).ne']
    have hls : Real.log s = 2 * Real.log (Real.sin (th / 2)) := by simp [s]
    have hlc : Real.log c = 2 * Real.log (Real.cos (th / 2)) := by simp [c]
    linarith
  linarith

/-- Monotonicity of `bfssPairV` on `[pi/2, pi)` and exact midpoint value `V(pi/2) = 7 log 2`. -/
theorem bfssPairV_ge_half_pi_on_Ico {th : Real} (hlo : Real.pi / 2 <= th) (hhi : th < Real.pi) :
    bfssPairV (Real.pi / 2) = 7 * Real.log 2 /\ bfssPairV (Real.pi / 2) <= bfssPairV th := by
  have hat : bfssPairV (Real.pi / 2) = 7 * Real.log 2 := by
    unfold bfssPairV
    rw [show Real.pi / 2 / 2 = Real.pi / 4 by ring, Real.sin_pi_div_four, Real.cos_pi_div_four,
      show 2 * (Real.sqrt 2 / 2) = Real.sqrt 2 by ring,
      Real.log_div (Real.sqrt_pos.mpr (by norm_num)).ne' (by norm_num), Real.log_sqrt (by norm_num)]; ring
  have hmono : MonotoneOn bfssPairV (Set.Ico (Real.pi / 2) Real.pi) :=
    monotoneOn_of_deriv_nonneg (convex_Ico (Real.pi / 2) Real.pi)
      (fun x hx => (bfssPairV_hasDerivAt (Set.mem_Ioo.mpr (And.intro (by linarith [hx.1, Real.pi_pos]) hx.2))).continuousAt.continuousWithinAt)
      (fun x hx => by
        rw [interior_Ico] at hx
        exact (bfssPairV_hasDerivAt (Set.mem_Ioo.mpr (And.intro (by linarith [hx.1, Real.pi_pos]) hx.2))).differentiableAt.differentiableWithinAt)
      (fun x hx => by
        rw [interior_Ico] at hx
        have hmem : Membership.mem (Set.Ioo (0 : Real) Real.pi) x := Set.mem_Ioo.mpr (And.intro (by linarith [hx.1, Real.pi_pos]) hx.2)
        rw [(bfssPairV_hasDerivAt hmem).deriv]; unfold bfssPairV'
        have hs := sin_half_pos hmem; have hc := cos_half_pos hmem
        have hge : Real.cos (x / 2) <= Real.sin (x / 2) := by
          have hsge : Real.sin (Real.pi / 4) <= Real.sin (x / 2) :=
            Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [Real.pi_pos]) (by linarith [hx.2]) (by linarith [hx.1])
          have hcle : Real.cos (x / 2) <= Real.cos (Real.pi / 4) :=
            Real.cos_le_cos_of_nonneg_of_le_pi (by linarith [Real.pi_pos]) (by linarith [hx.2]) (by linarith [hx.1])
          rw [Real.sin_pi_div_four] at hsge; rw [Real.cos_pi_div_four] at hcle; linarith
        rw [div_add_div _ _ hs.ne' hc.ne']; exact div_nonneg (by nlinarith) (by positivity))
  exact And.intro hat (hmono (Set.mem_Ico.mpr (And.intro le_rfl (by linarith [Real.pi_pos]))) (Set.mem_Ico.mpr (And.intro hlo hhi)) hlo)

/-- **Pure-Analytic Helly-Jensen Triple Inequality for `bfssPairV`**:
For any pairwise circular distances `d1, d2, d3 in (0, pi)` with `d2 + d3 >= pi`,
`(V(d1) + V(d2) + V(d3)) / 3 >= 6 log 3 - 4 log 2 > 3.8`. -/
theorem bfssPairV_helly_triple_analytic_exclusion {d1 d2 d3 : Real}
    (hd1 : Membership.mem (Set.Ioo (0 : Real) Real.pi) d1)
    (hd2 : Membership.mem (Set.Ioo (0 : Real) Real.pi) d2)
    (hd3 : Membership.mem (Set.Ioo (0 : Real) Real.pi) d3)
    (hsum : Real.pi <= d2 + d3) :
    6 * Real.log 3 - 4 * Real.log 2 <= (bfssPairV d1 + bfssPairV d2 + bfssPairV d3) / 3 /\
    (38 / 10 : Real) < 6 * Real.log 3 - 4 * Real.log 2 := by
  have h1 := bfssPairV_global_min_lb hd1
  have hmid : bfssPairV ((d2 + d3) / 2) <= (bfssPairV d2 + bfssPairV d3) / 2 := by
    have hconv := bfssPairV_convex_on_Ioo.2 hd2 hd3 (by norm_num : (0 : Real) <= 1 / 2) (by norm_num : (0 : Real) <= 1 / 2) (by norm_num)
    simp only [smul_eq_mul] at hconv
    rw [show (1 / 2 : Real) * d2 + (1 / 2 : Real) * d3 = (d2 + d3) / 2 by ring] at hconv; linarith
  have hge := bfssPairV_ge_half_pi_on_Ico (by linarith : Real.pi / 2 <= (d2 + d3) / 2) (by linarith [hd2.2, hd3.2])
  constructor
  { linarith }
  { have hlog_eq : 6 * Real.log 3 - 4 * Real.log 2 = Real.log (729 / 16) := by
      rw [Real.log_div (by norm_num) (by norm_num), show (729 : Real) = 3 ^ 6 by norm_num,
        show (16 : Real) = 2 ^ 4 by norm_num, Real.log_pow, Real.log_pow]; push_cast; ring
    rw [hlog_eq, Real.lt_log_iff_exp_lt (by norm_num)]
    have he : Real.exp 1 < 272 / 100 := by
      have hb := Real.exp_bound (x := (1 : Real)) (by norm_num) (n := 6) (by norm_num)
      rw [abs_le] at hb; simp [Finset.sum_range_succ, Nat.factorial] at hb; linarith
    have hpow : Real.exp (38 / 10 : Real) ^ 5 < (729 / 16 : Real) ^ 5 := by
      have hexp5 : Real.exp (38 / 10 : Real) ^ 5 = Real.exp 1 ^ 19 := by
        rw [<- Real.exp_nat_mul, <- Real.exp_nat_mul]; congr 1; norm_num
      rw [hexp5]
      calc Real.exp 1 ^ 19 < (272 / 100 : Real) ^ 19 := pow_lt_pow_pos (Real.exp_pos 1).le he 19 (by norm_num)
        _ < (729 / 16 : Real) ^ 5 := by norm_num
    by_contra hge_exp; push Not at hge_exp
    linarith [pow_le_pow_nonneg (by norm_num : (0 : Real) <= 729 / 16) hge_exp 5] }

/-- **16F Polyakov Even-Harmonic Cancellation, Odd-Harmonic Reinforcement & `tanh` Free-Energy Identity**:
Even Polyakov harmonics cancel (`1 - (-1)^(2k) = 0`), odd harmonics reinforce (`1 - (-1)^(2k+1) = 2`),
and `8 T log tanh(R / (2 T)) = -8 T log((1 + exp(-R/T)) / (1 - exp(-R/T)))`. -/
theorem polyakov_16f_even_harmonic_cancellation :
    (forall k : Nat, (1 : Real) - (-1 : Real) ^ (2 * k) = 0 /\ (1 : Real) - (-1 : Real) ^ (2 * k + 1) = 2) /\
    (forall R T : Real, 0 < R -> 0 < T ->
      8 * T * Real.log (Real.tanh (R / (2 * T))) =
        -8 * T * Real.log ((1 + Real.exp (-R / T)) / (1 - Real.exp (-R / T)))) := by
  constructor
  { intro k
    have hev : (-1 : Real) ^ (2 * k) = 1 := by rw [pow_mul]; norm_num
    have hodd : (-1 : Real) ^ (2 * k + 1) = -1 := by rw [pow_succ, hev]; norm_num
    exact And.intro (by linarith) (by linarith) }
  { intro R T hR hT
    set u : Real := R / (2 * T)
    have h2u : -2 * u = -R / T := by dsimp only [u]; field_simp [hT.ne']
    have he_lt1 : Real.exp (-R / T) < 1 := Real.exp_lt_one_iff.mpr (div_neg_of_neg_of_pos (neg_lt_zero.mpr hR) hT)
    have h1m : 0 < 1 - Real.exp (-R / T) := by linarith
    have h1p : 0 < 1 + Real.exp (-R / T) := by positivity
    have htanh_eq : Real.tanh u = (1 - Real.exp (-R / T)) / (1 + Real.exp (-R / T)) := by
      rw [Real.tanh_eq_sinh_div_cosh, Real.sinh_eq, Real.cosh_eq]
      have hms : Real.exp (-u) * (Real.exp u - Real.exp (-u)) = 1 - Real.exp (-R / T) := by
        rw [mul_sub, <- Real.exp_add, <- Real.exp_add, show -u + u = 0 by ring, Real.exp_zero, show -u + -u = -R / T by linarith]
      have hma : Real.exp (-u) * (Real.exp u + Real.exp (-u)) = 1 + Real.exp (-R / T) := by
        rw [mul_add, <- Real.exp_add, <- Real.exp_add, show -u + u = 0 by ring, Real.exp_zero, show -u + -u = -R / T by linarith]
      have hden_ne : Ne (Real.exp u + Real.exp (-u)) 0 := by positivity
      calc (Real.exp u - Real.exp (-u)) / 2 / ((Real.exp u + Real.exp (-u)) / 2)
          = (Real.exp u - Real.exp (-u)) / (Real.exp u + Real.exp (-u)) := by field_simp [hden_ne]
        _ = (Real.exp (-u) * (Real.exp u - Real.exp (-u))) / (Real.exp (-u) * (Real.exp u + Real.exp (-u))) := by
              rw [mul_div_mul_left _ _ (Real.exp_pos (-u)).ne']
        _ = (1 - Real.exp (-R / T)) / (1 + Real.exp (-R / T)) := by rw [hms, hma]
    rw [htanh_eq, Real.log_div h1m.ne' h1p.ne', Real.log_div h1p.ne' h1m.ne']; ring }

/-- **Gross-Witten-Wadia Nonnegative Haar Rate Function (`-S_Haar`) `C^2` Third-Order Transition & 16F Hagedorn Line**:
At `u = 1/2`: value `1/4`, 1st derivative `1`, 2nd derivative `2` match across `gwwHaarUngapped` and
`gwwHaarGapped`, while the 3rd derivative jumps by exactly `8 - 0 = 8 != 0`; and the 16F Hagedorn
deconfinement line `1 - 16 exp(-R/T) = 0` holds iff `R = (4 log 2) T`. -/
theorem gww_haar_entropy_c2_transition_and_hagedorn_line :
    (gwwHaarUngapped (1 / 2) = 1 / 4 /\ gwwHaarGapped (1 / 2) = 1 / 4) /\
    (HasDerivAt gwwHaarUngapped 1 (1 / 2) /\ HasDerivAt gwwHaarGapped 1 (1 / 2)) /\
    (HasDerivAt (deriv gwwHaarUngapped) 2 (1 / 2) /\ HasDerivAt (deriv gwwHaarGapped) 2 (1 / 2)) /\
    (HasDerivAt (deriv (deriv gwwHaarUngapped)) 0 (1 / 2) /\
      HasDerivAt (deriv (deriv gwwHaarGapped)) 8 (1 / 2) /\
      deriv (deriv (deriv gwwHaarGapped)) (1 / 2) - deriv (deriv (deriv gwwHaarUngapped)) (1 / 2) = 8) /\
    (forall R T : Real, 0 < R -> 0 < T -> (1 - 16 * Real.exp (-R / T) = 0 <-> R = (4 * Real.log 2) * T)) := by
  have hvu : gwwHaarUngapped (1 / 2) = 1 / 4 := by unfold gwwHaarUngapped; norm_num
  have hvg : gwwHaarGapped (1 / 2) = 1 / 4 := by unfold gwwHaarGapped; norm_num [Real.log_one]
  have hd1u_all : forall u : Real, HasDerivAt gwwHaarUngapped (2 * u) u := fun u => by
    unfold gwwHaarUngapped; convert hasDerivAt_pow 2 u using 1; push_cast; ring
  have hd1u : HasDerivAt gwwHaarUngapped 1 (1 / 2) := by convert hd1u_all (1 / 2) using 1; norm_num
  have hd2u_all : forall u : Real, HasDerivAt (deriv gwwHaarUngapped) 2 u := fun u => by
    rw [show deriv gwwHaarUngapped = fun x => 2 * x from funext (fun x => (hd1u_all x).deriv)]
    simpa using (hasDerivAt_id u).const_mul (2 : Real)
  have hd3u : HasDerivAt (deriv (deriv gwwHaarUngapped)) 0 (1 / 2) := by
    rw [show deriv (deriv gwwHaarUngapped) = fun _ => (2 : Real) from funext (fun x => (hd2u_all x).deriv)]
    exact hasDerivAt_const (1 / 2 : Real) (2 : Real)
  have hd1g_all : forall u : Real, u < 1 -> HasDerivAt gwwHaarGapped (1 / (2 * (1 - u))) u := by
    intro u hu; unfold gwwHaarGapped
    have h1u : 0 < 1 - u := by linarith
    have hlin : HasDerivAt (fun x : Real => 2 * (1 - x)) (-2) u := by
      convert ((hasDerivAt_id' u).const_sub (1 : Real)).const_mul 2 using 1; norm_num
    have hsub := (hasDerivAt_const u (1 / 4 : Real)).sub ((hlin.log (by positivity : Ne (2 * (1 - u)) 0)).const_mul (1 / 2 : Real))
    convert hsub using 1; field_simp [h1u.ne']; ring
  have hd1g : HasDerivAt gwwHaarGapped 1 (1 / 2) := by convert hd1g_all (1 / 2) (by norm_num) using 1; norm_num
  have hd2g_all : forall u : Real, u < 1 -> HasDerivAt (deriv gwwHaarGapped) (1 / (2 * (1 - u) ^ 2)) u := by
    intro u hu
    have h1u : 0 < 1 - u := by linarith
    have hev : Filter.EventuallyEq (nhds u) (deriv gwwHaarGapped) (fun x : Real => 1 / (2 * (1 - x))) := by
      filter_upwards [Iio_mem_nhds hu] with x hx; exact (hd1g_all x hx).deriv
    have hlin : HasDerivAt (fun x : Real => 2 * (1 - x)) (-2) u := by
      convert ((hasDerivAt_id' u).const_sub (1 : Real)).const_mul 2 using 1; norm_num
    have hform : HasDerivAt (fun x : Real => 1 / (2 * (1 - x))) (1 / (2 * (1 - u) ^ 2)) u := by
      convert hlin.inv (by positivity : Ne (2 * (1 - u)) 0) using 1
      { funext x; exact one_div (2 * (1 - x)) }
      { field_simp [h1u.ne'] }
    exact hform.congr_of_eventuallyEq hev
  have hd2g : HasDerivAt (deriv gwwHaarGapped) 2 (1 / 2) := by convert hd2g_all (1 / 2) (by norm_num) using 1; norm_num
  have hd3g : HasDerivAt (deriv (deriv gwwHaarGapped)) 8 (1 / 2) := by
    have hev : Filter.EventuallyEq (nhds (1 / 2 : Real)) (deriv (deriv gwwHaarGapped)) (fun x : Real => 1 / (2 * (1 - x) ^ 2)) := by
      filter_upwards [Iio_mem_nhds (by norm_num : (1 / 2 : Real) < 1)] with x hx; exact (hd2g_all x hx).deriv
    have hden : HasDerivAt (fun u : Real => 2 * (1 - u) ^ 2) (-2) (1 / 2) := by
      convert (((hasDerivAt_id' (1 / 2 : Real)).const_sub (1 : Real)).pow 2).const_mul (2 : Real) using 1; norm_num
    have hform : HasDerivAt (fun u : Real => 1 / (2 * (1 - u) ^ 2)) 8 (1 / 2) := by
      convert hden.inv (by norm_num : Ne (2 * (1 - (1 / 2 : Real)) ^ 2) 0) using 1
      { funext u; exact one_div (2 * (1 - u) ^ 2) }
      { norm_num }
    exact hform.congr_of_eventuallyEq hev
  have hjump : deriv (deriv (deriv gwwHaarGapped)) (1 / 2) - deriv (deriv (deriv gwwHaarUngapped)) (1 / 2) = 8 := by
    rw [hd3g.deriv, hd3u.deriv]; norm_num
  have hhag : forall R T : Real, 0 < R -> 0 < T -> (1 - 16 * Real.exp (-R / T) = 0 <-> R = (4 * Real.log 2) * T) := by
    intro R T _ hT
    have hl16 : Real.log (16 : Real) = 4 * Real.log 2 := by
      rw [show (16 : Real) = 2 ^ 4 by norm_num, Real.log_pow]; norm_num
    constructor
    { intro h0
      have hlog := congrArg Real.log (by linarith : Real.exp (-R / T) = Inv.inv (16 : Real))
      rw [Real.log_exp, Real.log_inv, hl16, neg_div] at hlog
      exact (div_eq_iff hT.ne').mp (by linarith) }
    { intro hR
      rw [show -R / T = -Real.log (16 : Real) by rw [hR, hl16]; field_simp [hT.ne'],
        Real.exp_neg, Real.exp_log (by norm_num : (0 : Real) < 16)]; norm_num }
  exact And.intro (And.intro hvu hvg) (And.intro (And.intro hd1u hd1g)
    (And.intro (And.intro (hd2u_all (1 / 2)) hd2g) (And.intro (And.intro hd3u (And.intro hd3g hjump)) hhag)))

/-- **Confined-Phase Shell No-Go vs Pure-Bosonic `0F` Confining Global Minimum & Hagedorn Contrast**:
1. In the strictly confined 16F phase, the Heisenberg potential `9 / (8 r^2)` has strictly negative
   derivative `-9 / (4 r^3) < 0` for all `r > 0` (no confined shell minimum);
2. Without 16F SUSY ZPE cancellation, the pure-bosonic `0F` potential `9 / (8 r^2) + 4 r` possesses
   a unique strictly convex global minimum at `R_* = (9/16)^(1/3)` with exact cubic excess
   `(2 / r^2)(r - R_*)^2 (2 r + R_*) > 0` (`r != R_*`);
3. The pure-bosonic `0F` Hagedorn line `1 - 8 exp(-R/T) = 0` sits strictly below 16F:
   `(3 log 2) T < (4 log 2) T`. -/
theorem bosonic_0f_confining_global_minimum_and_hagedorn_contrast :
    let Vconf : Real -> Real := fun r => 9 / (8 * r ^ 2)
    let V0F : Real -> Real := fun r => 9 / (8 * r ^ 2) + 4 * r
    let Rstar : Real := (9 / 16 : Real) ^ ((1 : Real) / 3)
    (forall R : Real, 0 < R -> HasDerivAt Vconf (-9 / (4 * R ^ 3)) R /\ -9 / (4 * R ^ 3) < 0) /\
    (Rstar ^ 3 = 9 / 16 /\ HasDerivAt V0F 0 Rstar /\
      (forall r : Real, 0 < r -> HasDerivAt (deriv V0F) (27 / (4 * r ^ 4)) r /\ 0 < 27 / (4 * r ^ 4)) /\
      (forall r : Real, 0 < r -> V0F Rstar <= V0F r /\ (Ne r Rstar -> V0F Rstar < V0F r))) /\
    (forall R T : Real, 0 < T ->
      (1 - 8 * Real.exp (-R / T) = 0 <-> R = (3 * Real.log 2) * T) /\
      (3 * Real.log 2) * T < (4 * Real.log 2) * T) := by
  intro Vconf V0F Rstar
  have hconf : forall R : Real, 0 < R -> HasDerivAt Vconf (-9 / (4 * R ^ 3)) R /\ -9 / (4 * R ^ 3) < 0 := by
    intro R hR; constructor
    { dsimp only [Vconf]
      have hden : HasDerivAt (fun r : Real => 8 * r ^ 2) (16 * R) R := by
        convert (hasDerivAt_pow 2 R).const_mul (8 : Real) using 1; push_cast; ring
      have hinv := (hden.inv (by positivity : Ne (8 * R ^ 2) 0)).const_mul (9 : Real)
      convert hinv using 1
      { funext r; exact div_eq_mul_inv 9 (8 * r ^ 2) }
      { field_simp [hR.ne']; ring } }
    { exact div_neg_of_neg_of_pos (by norm_num) (by positivity) }
  have hRs_pos : 0 < Rstar := Real.rpow_pos_of_pos (by norm_num : (0 : Real) < 9 / 16) _
  have hRs_cube : Rstar ^ 3 = 9 / 16 := by
    dsimp only [Rstar]; rw [<- Real.rpow_natCast, <- Real.rpow_mul (by norm_num : (0 : Real) <= 9 / 16)]; norm_num
  have hd1 : forall r : Real, 0 < r -> HasDerivAt V0F (-9 / (4 * r ^ 3) + 4) r := fun r hr =>
    (hconf r hr).1.add (by simpa using (hasDerivAt_id r).const_mul (4 : Real))
  have hd1_star : HasDerivAt V0F 0 Rstar := by
    have h := hd1 Rstar hRs_pos
    rw [show -9 / (4 * Rstar ^ 3) + 4 = 0 by rw [hRs_cube]; norm_num] at h; exact h
  have hd2 : forall r : Real, 0 < r -> HasDerivAt (deriv V0F) (27 / (4 * r ^ 4)) r /\ 0 < 27 / (4 * r ^ 4) := by
    intro r hr; refine And.intro ?_ (by positivity)
    have hev : Filter.EventuallyEq (nhds r) (deriv V0F) (fun x : Real => -9 / (4 * x ^ 3) + 4) := by
      filter_upwards [Ioi_mem_nhds hr] with x hx; exact (hd1 x hx).deriv
    have hden : HasDerivAt (fun x : Real => 4 * x ^ 3) (12 * r ^ 2) r := by
      convert (hasDerivAt_pow 3 r).const_mul (4 : Real) using 1; push_cast; ring
    have hadd := ((hden.inv (by positivity : Ne (4 * r ^ 3) 0)).const_mul (-9 : Real)).add (hasDerivAt_const r (4 : Real))
    have hform : HasDerivAt (fun x : Real => -9 / (4 * x ^ 3) + 4) (27 / (4 * r ^ 4)) r := by
      convert hadd using 1
      { funext x; simp [div_eq_mul_inv] }
      { field_simp [hr.ne']; ring }
    exact hform.congr_of_eventuallyEq hev
  have hmin : forall r : Real, 0 < r -> V0F Rstar <= V0F r /\ (Ne r Rstar -> V0F Rstar < V0F r) := by
    intro r hr
    have hdiff : V0F r - V0F Rstar = (2 / r ^ 2) * (r - Rstar) ^ 2 * (2 * r + Rstar) := by
      dsimp only [V0F]; rw [show (9 : Real) = 16 * Rstar ^ 3 by linarith [hRs_cube]]
      field_simp [hr.ne', hRs_pos.ne']; ring
    exact And.intro (by linarith [(by positivity : 0 <= (2 / r ^ 2) * (r - Rstar) ^ 2 * (2 * r + Rstar))])
      (fun hne => by
        have hsq : 0 < (r - Rstar) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
        linarith [(by positivity : 0 < (2 / r ^ 2) * (r - Rstar) ^ 2 * (2 * r + Rstar))])
  have hhag0 : forall R T : Real, 0 < T ->
      (1 - 8 * Real.exp (-R / T) = 0 <-> R = (3 * Real.log 2) * T) /\
      (3 * Real.log 2) * T < (4 * Real.log 2) * T := by
    intro R T hT
    have hl8 : Real.log (8 : Real) = 3 * Real.log 2 := by rw [show (8 : Real) = 2 ^ 3 by norm_num, Real.log_pow]; norm_num
    have hl2 : 0 < Real.log 2 := Real.log_pos (by norm_num : (1 : Real) < 2)
    refine And.intro (Iff.intro ?_ ?_) (by nlinarith)
    { intro h0
      have hlog := congrArg Real.log (by linarith : Real.exp (-R / T) = Inv.inv (8 : Real))
      rw [Real.log_exp, Real.log_inv, hl8, neg_div] at hlog
      exact (div_eq_iff hT.ne').mp (by linarith) }
    { intro hR
      rw [show -R / T = -Real.log (8 : Real) by rw [hR, hl8]; field_simp [hT.ne'],
        Real.exp_neg, Real.exp_log (by norm_num : (0 : Real) < 8)]; norm_num }
  exact And.intro hconf (And.intro (And.intro hRs_cube (And.intro hd1_star (And.intro hd2 hmin))) hhag0)

/-- **Exact `SU(2)`, `d = 6`, `M_cut = 1` Real Pfaffian Ratio Sign-Flip Polynomial**:
For `P(t) = (1 - 4 t^2)^8 (1 - 8 t^2)^6 (1 - 16 t^2)`:
1. Normalization `P(0) = 1`;
2. Exact negative value at `t = 1`: `P(1) = (-3)^8 (-7)^6 (-15) = -11578426335 < 0`;
3. Exact positive zeros at `t = 1/4 < 1/(2 sqrt 2) < 1/2`, complete root characterization
   `P(t) = 0 <-> t^2 = 1/4 \/ t^2 = 1/8 \/ t^2 = 1/16`, and positivity `P(t) > 0` for `|t| < 1/4`. -/
theorem su2_d6_mcut1_exact_pfaffian_ratio_negative :
    let P : Real -> Real := fun t => (1 - 4 * t ^ 2) ^ 8 * (1 - 8 * t ^ 2) ^ 6 * (1 - 16 * t ^ 2)
    P 0 = 1 /\
    P 1 = -11578426335 /\
    P 1 < 0 /\
    P (1 / 4) = 0 /\
    P (1 / (2 * Real.sqrt 2)) = 0 /\
    P (1 / 2) = 0 /\
    ((0 : Real) < 1 / 4 /\ (1 / 4 : Real) < 1 / (2 * Real.sqrt 2) /\ 1 / (2 * Real.sqrt 2) < 1 / 2) /\
    (forall t : Real, P t = 0 <-> t ^ 2 = 1 / 4 \/ t ^ 2 = 1 / 8 \/ t ^ 2 = 1 / 16) /\
    (forall t : Real, abs t < 1 / 4 -> 0 < P t) := by
  intro P
  have hrt2_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hrt2_sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hz_mid : P (1 / (2 * Real.sqrt 2)) = 0 := by
    dsimp only [P]
    have hsq : (1 / (2 * Real.sqrt 2)) ^ 2 = 1 / 8 := by
      rw [div_pow, one_pow, mul_pow, hrt2_sq]; norm_num
    rw [hsq]; norm_num
  have hord : (0 : Real) < 1 / 4 /\ (1 / 4 : Real) < 1 / (2 * Real.sqrt 2) /\ 1 / (2 * Real.sqrt 2) < 1 / 2 := by
    have h1 : 1 < Real.sqrt 2 := by nlinarith
    have h2 : Real.sqrt 2 < 2 := by nlinarith
    refine And.intro (by norm_num) (And.intro ?_ ?_)
    { rw [one_div_lt_one_div (by norm_num) (by positivity)]; linarith }
    { rw [one_div_lt_one_div (by positivity) (by norm_num)]; linarith }
  have hroots : forall t : Real, P t = 0 <-> t ^ 2 = 1 / 4 \/ t ^ 2 = 1 / 8 \/ t ^ 2 = 1 / 16 := by
    intro t
    dsimp only [P]
    simp only [mul_eq_zero, pow_eq_zero_iff (by norm_num : Ne 8 0), pow_eq_zero_iff (by norm_num : Ne 6 0)]
    constructor
    { intro h
      rcases h with (h1 | h2) | h3
      { exact Or.inl (by linarith) }
      { exact Or.inr (Or.inl (by linarith)) }
      { exact Or.inr (Or.inr (by linarith)) } }
    { intro h
      rcases h with h1 | h2 | h3
      { exact Or.inl (Or.inl (by linarith)) }
      { exact Or.inl (Or.inr (by linarith)) }
      { exact Or.inr (by linarith) } }
  have hpos : forall t : Real, abs t < 1 / 4 -> 0 < P t := by
    intro t ht
    have ht2 : t ^ 2 < 1 / 16 := by
      have h1 := abs_lt.mp ht
      nlinarith
    dsimp only [P]
    have hf1 : 0 < 1 - 4 * t ^ 2 := by linarith
    have hf2 : 0 < 1 - 8 * t ^ 2 := by linarith
    have hf3 : 0 < 1 - 16 * t ^ 2 := by linarith
    positivity
  exact And.intro (by dsimp only [P]; norm_num) (And.intro (by dsimp only [P]; norm_num)
    (And.intro (by dsimp only [P]; norm_num) (And.intro (by dsimp only [P]; norm_num)
      (And.intro hz_mid (And.intro (by dsimp only [P]; norm_num)
        (And.intro hord (And.intro hroots hpos)))))))

/-- **Spectrum-Dependent Fredholm-Phase `r = 9/10` Counterexample (`B_eig > pi / 2`)**:
Refutes any spectrum-independent phase-lock claim of the form `r < 0.981425 -> |arg Pf| < pi / 2`:
for `64` eigenvalues of magnitude `r = 9/10 < 981425/1000000`, the exact `artanh`-tail phase bound
`B_eig = 32 * ((1/2) log((1 + r)/(1 - r)) - r - r^3/3 - r^5/5 - r^7/7)` satisfies:
1. Exact derivative `d/dt [(1/2) log((1+t)/(1-t)) - (t + t^3/3 + t^5/5 + t^7/7)] = t^8 / (1 - t^2)` on `[0, 1)`;
2. Strict numerical enclosure `45 / 10 < B_eig < 46 / 10` (matching `B_eig = 4.569388...`);
3. Strict violation `Real.pi / 2 < B_eig`, and `B_eig < (64 * r^9) / (18 * (1 - r^2))`. -/
theorem leeyang_r09_spectrum_dependent_counterexample :
    let r : Real := 9 / 10
    let h9 : Real -> Real := fun t =>
      (1 / 2 : Real) * Real.log ((1 + t) / (1 - t)) - (t + t ^ 3 / 3 + t ^ 5 / 5 + t ^ 7 / 7)
    let Beig : Real := 32 * h9 r
    r < 981425 / 1000000 /\
    (forall t : Real, 0 <= t -> t < 1 -> HasDerivAt h9 (t ^ 8 / (1 - t ^ 2)) t) /\
    (45 / 10 : Real) < Beig /\
    Beig < (46 / 10 : Real) /\
    Real.pi / 2 < Beig /\
    Beig < (64 * r ^ 9) / (18 * (1 - r ^ 2)) := by
  intro r h9 Beig
  have hderiv : forall t : Real, 0 <= t -> t < 1 -> HasDerivAt h9 (t ^ 8 / (1 - t ^ 2)) t := by
    intro t ht0 ht1
    have h1p : 0 < 1 + t := by linarith
    have h1m : 0 < 1 - t := by linarith
    have hq : HasDerivAt (fun x : Real => (1 + x) / (1 - x)) (2 / (1 - t) ^ 2) t := by
      have hd1 : HasDerivAt (fun x : Real => 1 + x) 1 t := by simpa using (hasDerivAt_id t).const_add (1 : Real)
      have hd2 : HasDerivAt (fun x : Real => 1 - x) (-1) t := by simpa using (hasDerivAt_id t).const_sub (1 : Real)
      convert hd1.div hd2 h1m.ne' using 1; ring
    have hlog : HasDerivAt (fun x : Real => (1 / 2 : Real) * Real.log ((1 + x) / (1 - x))) (1 / (1 - t ^ 2)) t := by
      have hcomp := (hq.log (div_pos h1p h1m).ne').const_mul (1 / 2 : Real)
      convert hcomp using 1
      have h1mt2 : Ne (1 - t ^ 2) 0 := by nlinarith
      field_simp [h1p.ne', h1m.ne', h1mt2]; ring
    have hpoly : HasDerivAt (fun x : Real => x + x ^ 3 / 3 + x ^ 5 / 5 + x ^ 7 / 7)
        (1 + t ^ 2 + t ^ 4 + t ^ 6) t := by
      have h3 : HasDerivAt (fun x : Real => x ^ 3 / 3) (t ^ 2) t := by
        convert (hasDerivAt_pow 3 t).div_const (3 : Real) using 1; push_cast; ring
      have h5 : HasDerivAt (fun x : Real => x ^ 5 / 5) (t ^ 4) t := by
        convert (hasDerivAt_pow 5 t).div_const (5 : Real) using 1; push_cast; ring
      have h7 : HasDerivAt (fun x : Real => x ^ 7 / 7) (t ^ 6) t := by
        convert (hasDerivAt_pow 7 t).div_const (7 : Real) using 1; push_cast; ring
      exact (((hasDerivAt_id t).add h3).add h5).add h7
    convert hlog.sub hpoly using 1
    have h1mt2 : Ne (1 - t ^ 2) 0 := by nlinarith
    field_simp [h1mt2]; ring
  have hlog19_split : Real.log 19 = 4 * Real.log 2 + Real.log (1 + (3 / 16 : Real)) := by
    have h19 : (19 : Real) = (2 : Real) ^ 4 * (1 + (3 / 16 : Real)) := by norm_num
    rw [h19, Real.log_mul (by norm_num) (by norm_num), Real.log_pow]; norm_num
  have hlog_lo : (87 / 512 : Real) <= Real.log (1 + (3 / 16 : Real)) := by
    let g : Real -> Real := fun u => Real.log (1 + u) - (u - u ^ 2 / 2)
    have hdg : forall u : Real, 0 <= u -> HasDerivAt g (u ^ 2 / (1 + u)) u := fun u hu => by
      have h1u : 0 < 1 + u := by linarith
      have hd1 : HasDerivAt (fun x : Real => Real.log (1 + x)) (1 / (1 + u)) u := by
        have hlin : HasDerivAt (fun x : Real => 1 + x) 1 u := by simpa using (hasDerivAt_id u).const_add (1 : Real)
        exact hlin.log h1u.ne'
      have hd2 : HasDerivAt (fun x : Real => x - x ^ 2 / 2) (1 - u) u := by
        have hsq : HasDerivAt (fun x : Real => x ^ 2 / 2) u u := by
          convert (hasDerivAt_pow 2 u).div_const (2 : Real) using 1; push_cast; ring
        exact (hasDerivAt_id u).sub hsq
      convert hd1.sub hd2 using 1; field_simp [h1u.ne']; ring
    have hmono : MonotoneOn g (Set.Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0)
        (fun u hu => (hdg u hu).continuousAt.continuousWithinAt)
        (fun u hu => (hdg u (interior_subset hu)).differentiableAt.differentiableWithinAt)
        (fun u hu => by
          have hu0 : 0 <= u := interior_subset hu
          rw [(hdg u hu0).deriv]; positivity)
    have hle := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr (by norm_num : (0 : Real) <= 3 / 16)) (by norm_num)
    simp only [g, add_zero, Real.log_one, zero_pow (by norm_num : Ne 2 0), zero_div, sub_self] at hle
    linarith
  have hlog_hi : Real.log (1 + (3 / 16 : Real)) <= (705 / 4096 : Real) := by
    let g : Real -> Real := fun u => (u - u ^ 2 / 2 + u ^ 3 / 3) - Real.log (1 + u)
    have hdg : forall u : Real, 0 <= u -> HasDerivAt g (u ^ 3 / (1 + u)) u := fun u hu => by
      have h1u : 0 < 1 + u := by linarith
      have hd1 : HasDerivAt (fun x : Real => x - x ^ 2 / 2 + x ^ 3 / 3) (1 - u + u ^ 2) u := by
        have hsq : HasDerivAt (fun x : Real => x ^ 2 / 2) u u := by
          convert (hasDerivAt_pow 2 u).div_const (2 : Real) using 1; push_cast; ring
        have hcu : HasDerivAt (fun x : Real => x ^ 3 / 3) (u ^ 2) u := by
          convert (hasDerivAt_pow 3 u).div_const (3 : Real) using 1; push_cast; ring
        exact ((hasDerivAt_id u).sub hsq).add hcu
      have hd2 : HasDerivAt (fun x : Real => Real.log (1 + x)) (1 / (1 + u)) u := by
        have hlin : HasDerivAt (fun x : Real => 1 + x) 1 u := by simpa using (hasDerivAt_id u).const_add (1 : Real)
        exact hlin.log h1u.ne'
      convert hd1.sub hd2 using 1; field_simp [h1u.ne']; ring
    have hmono : MonotoneOn g (Set.Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0)
        (fun u hu => (hdg u hu).continuousAt.continuousWithinAt)
        (fun u hu => (hdg u (interior_subset hu)).differentiableAt.differentiableWithinAt)
        (fun u hu => by
          have hu0 : 0 <= u := interior_subset hu
          rw [(hdg u hu0).deriv]; positivity)
    have hle := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr (by norm_num : (0 : Real) <= 3 / 16)) (by norm_num)
    simp only [g, add_zero, Real.log_one, zero_pow (by norm_num : Ne 2 0), zero_pow (by norm_num : Ne 3 0),
      zero_div, sub_self, add_zero] at hle
    linarith
  have hratio : (1 + r) / (1 - r) = 19 := by dsimp only [r]; norm_num
  have hBeig_eq : Beig = 16 * Real.log 19 - 32 * (r + r ^ 3 / 3 + r ^ 5 / 5 + r ^ 7 / 7) := by
    dsimp only [Beig, h9]; rw [hratio]; ring
  have hlog2_lo : (6931471803 / 10000000000 : Real) < Real.log 2 := by
    have h := Real.log_two_gt_d9; linarith
  have hlog2_hi : Real.log 2 < (6931471808 / 10000000000 : Real) := by
    have h := Real.log_two_lt_d9; linarith
  have hBeig_lo : (45 / 10 : Real) < Beig := by
    rw [hBeig_eq, hlog19_split]; dsimp only [r]; linarith
  have hBeig_hi : Beig < (46 / 10 : Real) := by
    rw [hBeig_eq, hlog19_split]; dsimp only [r]; linarith
  have hgt_pi2 : Real.pi / 2 < Beig := by linarith [Real.pi_lt_four]
  have hlt_env : Beig < (64 * r ^ 9) / (18 * (1 - r ^ 2)) := by
    have hnum : (46 / 10 : Real) < (64 * r ^ 9) / (18 * (1 - r ^ 2)) := by dsimp only [r]; norm_num
    linarith
  exact And.intro (by dsimp only [r]; norm_num)
    (And.intro hderiv (And.intro hBeig_lo (And.intro hBeig_hi (And.intro hgt_pi2 hlt_env))))

/-- **Pfaffian Cutoff Worst-Case Radius `Theta(N^(-2/9))` Analytic & Algebraic Cores**:
1. Exact rational `arctan` two-sided bracket: for every `z >= 0` (in particular all `z` in `[0, 1]`),
   `z - z^3 / 3 <= Real.arctan z <= z - z^3 / 3 + z^5 / 5` (via nonnegative derivatives
   `z^4 / (1 + z^2)` and `z^6 / (1 + z^2)`);
2. Lower-bound `N^(-2/9)` scaling core: for `h9(r) := (1/2) log((1+r)/(1-r)) - (r + r^3/3 + r^5/5 + r^7/7)`:
   (a) Two-sided sandwich `r^9 / 9 <= h9(r) <= r^9 / (9 (1 - r^2))` on `(0, 1)`;
   (b) For any `N >= 2` and `r` in `(0, 1)`, `16 (N^2 - 1) h9(r) < pi / 2` forces
       `(N^2 - 1) r^9 < 9 pi / 32`;
   (c) Conversely, `16 (N^2 - 1) (r^9 / (9 (1 - r^2))) >= pi / 2` forces
       `(9 pi / 32) (1 - r^2) <= (N^2 - 1) r^9` and
       `(9 pi / 32)^(1/9) (1 - r^2)^(1/9) < N^(2/9) r`;
   (d) For any threshold sequence `rSeq : Nat -> Real` solving `16 (N^2 - 1) h9(rSeq N) = pi / 2`
       in `(0, 1)` for all `N >= 2`, proves exact asymptotic limit
       `N^(2/9) * rSeq N -> (9 pi / 32)^(1/9)` as `N -> +inf`;
3. Exact upper-bound scaling identity: with `c := 4613203125 / 4398046511104 > 0`, `N = 2 k` (`k >= 1`),
   and `s := (pi / c)^(1/9) k^(-2/9)`, proves `k^2 c s^9 = pi` and
   `(2 k)^(2/9) s = (4 pi / c)^(1/9)`. -/
theorem pfaffian_cutoff_worst_case_radius_theta_n_minus_two_ninths :
    (forall z : Real, 0 <= z ->
      z - z ^ 3 / 3 <= Real.arctan z /\
      Real.arctan z <= z - z ^ 3 / 3 + z ^ 5 / 5) /\
    (let h9 : Real -> Real := fun t =>
       (1 / 2 : Real) * Real.log ((1 + t) / (1 - t)) -
         (t + t ^ 3 / 3 + t ^ 5 / 5 + t ^ 7 / 7)
     (forall r : Real, 0 < r -> r < 1 ->
       r ^ 9 / 9 <= h9 r /\ h9 r <= r ^ 9 / (9 * (1 - r ^ 2))) /\
     (forall (N : Nat) (r : Real), 2 <= N -> 0 < r -> r < 1 ->
       16 * ((N : Real) ^ 2 - 1) * h9 r < Real.pi / 2 ->
       ((N : Real) ^ 2 - 1) * r ^ 9 < 9 * Real.pi / 32) /\
     (forall (N : Nat) (r : Real), 2 <= N -> 0 < r -> r < 1 ->
       Real.pi / 2 <= 16 * ((N : Real) ^ 2 - 1) * (r ^ 9 / (9 * (1 - r ^ 2))) ->
       (9 * Real.pi / 32) * (1 - r ^ 2) <= ((N : Real) ^ 2 - 1) * r ^ 9 /\
       (9 * Real.pi / 32) ^ (1 / 9 : Real) * (1 - r ^ 2) ^ (1 / 9 : Real) <
         (N : Real) ^ (2 / 9 : Real) * r) /\
     (forall rSeq : Nat -> Real,
       (forall N : Nat, 2 <= N ->
         0 < rSeq N /\ rSeq N < 1 /\
         16 * ((N : Real) ^ 2 - 1) * h9 (rSeq N) = Real.pi / 2) ->
       Filter.Tendsto (fun N : Nat => (N : Real) ^ (2 / 9 : Real) * rSeq N)
         Filter.atTop (nhds ((9 * Real.pi / 32) ^ (1 / 9 : Real))))) /\
    (let c : Real := 4613203125 / 4398046511104
     0 < c /\
     forall k : Nat, 1 <= k ->
       let s : Real := (Real.pi / c) ^ (1 / 9 : Real) * (k : Real) ^ (-(2 / 9 : Real))
       0 < s /\
       (k : Real) ^ 2 * c * s ^ 9 = Real.pi /\
       ((2 * k : Nat) : Real) ^ (2 / 9 : Real) * s = (4 * Real.pi / c) ^ (1 / 9 : Real)) := by
  have hpart1 : forall z : Real, 0 <= z ->
      z - z ^ 3 / 3 <= Real.arctan z /\
      Real.arctan z <= z - z ^ 3 / 3 + z ^ 5 / 5 := by
    let g1 : Real -> Real := fun u => Real.arctan u - (u - u ^ 3 / 3)
    let g2 : Real -> Real := fun u => (u - u ^ 3 / 3 + u ^ 5 / 5) - Real.arctan u
    have hdg1 : forall u : Real, HasDerivAt g1 (u ^ 4 / (1 + u ^ 2)) u := fun u => by
      have hden : Ne (1 + u ^ 2) 0 := by positivity
      have h3 : HasDerivAt (fun x : Real => x ^ 3 / 3) (u ^ 2) u := by
        convert (hasDerivAt_pow 3 u).div_const (3 : Real) using 1; push_cast; ring
      have hpoly : HasDerivAt (fun x : Real => x - x ^ 3 / 3) (1 - u ^ 2) u :=
        (hasDerivAt_id u).sub h3
      convert (Real.hasDerivAt_arctan u).sub hpoly using 1
      field_simp [hden]; ring
    have hdg2 : forall u : Real, HasDerivAt g2 (u ^ 6 / (1 + u ^ 2)) u := fun u => by
      have hden : Ne (1 + u ^ 2) 0 := by positivity
      have h3 : HasDerivAt (fun x : Real => x ^ 3 / 3) (u ^ 2) u := by
        convert (hasDerivAt_pow 3 u).div_const (3 : Real) using 1; push_cast; ring
      have h5 : HasDerivAt (fun x : Real => x ^ 5 / 5) (u ^ 4) u := by
        convert (hasDerivAt_pow 5 u).div_const (5 : Real) using 1; push_cast; ring
      have hpoly : HasDerivAt (fun x : Real => x - x ^ 3 / 3 + x ^ 5 / 5) (1 - u ^ 2 + u ^ 4) u :=
        ((hasDerivAt_id u).sub h3).add h5
      convert hpoly.sub (Real.hasDerivAt_arctan u) using 1
      field_simp [hden]; ring
    have hmono1 : MonotoneOn g1 (Set.Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0)
        (fun u _ => (hdg1 u).continuousAt.continuousWithinAt)
        (fun u _ => (hdg1 u).differentiableAt.differentiableWithinAt)
        (fun u _ => by rw [(hdg1 u).deriv]; positivity)
    have hmono2 : MonotoneOn g2 (Set.Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0)
        (fun u _ => (hdg2 u).continuousAt.continuousWithinAt)
        (fun u _ => (hdg2 u).differentiableAt.differentiableWithinAt)
        (fun u _ => by rw [(hdg2 u).deriv]; positivity)
    intro z hz
    have h1 := hmono1 (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hz) hz
    have h2 := hmono2 (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hz) hz
    have hg10 : g1 0 = 0 := by simp [g1]
    have hg20 : g2 0 = 0 := by simp [g2]
    dsimp only [g1, g2] at h1 h2 hg10 hg20
    exact And.intro (by linarith) (by linarith)
  have hpart2 :
      let h9 : Real -> Real := fun t =>
        (1 / 2 : Real) * Real.log ((1 + t) / (1 - t)) -
          (t + t ^ 3 / 3 + t ^ 5 / 5 + t ^ 7 / 7)
      (forall r : Real, 0 < r -> r < 1 ->
        r ^ 9 / 9 <= h9 r /\ h9 r <= r ^ 9 / (9 * (1 - r ^ 2))) /\
      (forall (N : Nat) (r : Real), 2 <= N -> 0 < r -> r < 1 ->
        16 * ((N : Real) ^ 2 - 1) * h9 r < Real.pi / 2 ->
        ((N : Real) ^ 2 - 1) * r ^ 9 < 9 * Real.pi / 32) /\
      (forall (N : Nat) (r : Real), 2 <= N -> 0 < r -> r < 1 ->
        Real.pi / 2 <= 16 * ((N : Real) ^ 2 - 1) * (r ^ 9 / (9 * (1 - r ^ 2))) ->
        (9 * Real.pi / 32) * (1 - r ^ 2) <= ((N : Real) ^ 2 - 1) * r ^ 9 /\
        (9 * Real.pi / 32) ^ (1 / 9 : Real) * (1 - r ^ 2) ^ (1 / 9 : Real) <
          (N : Real) ^ (2 / 9 : Real) * r) /\
      (forall rSeq : Nat -> Real,
        (forall N : Nat, 2 <= N ->
          0 < rSeq N /\ rSeq N < 1 /\
          16 * ((N : Real) ^ 2 - 1) * h9 (rSeq N) = Real.pi / 2) ->
        Filter.Tendsto (fun N : Nat => (N : Real) ^ (2 / 9 : Real) * rSeq N)
          Filter.atTop (nhds ((9 * Real.pi / 32) ^ (1 / 9 : Real)))) := by
    intro h9
    have hderiv_h9 : forall t : Real, 0 <= t -> t < 1 -> HasDerivAt h9 (t ^ 8 / (1 - t ^ 2)) t :=
      leeyang_r09_spectrum_dependent_counterexample.2.1
    have hsand : forall r : Real, 0 < r -> r < 1 ->
        r ^ 9 / 9 <= h9 r /\ h9 r <= r ^ 9 / (9 * (1 - r ^ 2)) := by
      let fLo : Real -> Real := fun t => h9 t - t ^ 9 / 9
      let fHi : Real -> Real := fun t => t ^ 9 / (9 * (1 - t ^ 2)) - h9 t
      have hdLo : forall t : Real, 0 <= t -> t < 1 ->
          HasDerivAt fLo (t ^ 10 / (1 - t ^ 2)) t := fun t ht0 ht1 => by
        have h1mt2 : Ne (1 - t ^ 2) 0 := by nlinarith
        have h9p : HasDerivAt (fun x : Real => x ^ 9 / 9) (t ^ 8) t := by
          convert (hasDerivAt_pow 9 t).div_const (9 : Real) using 1; push_cast; ring
        convert (hderiv_h9 t ht0 ht1).sub h9p using 1
        field_simp [h1mt2]; ring
      have hdHi : forall t : Real, 0 <= t -> t < 1 ->
          HasDerivAt fHi (2 * t ^ 10 / (9 * (1 - t ^ 2) ^ 2)) t := fun t ht0 ht1 => by
        have h1mt2 : Ne (1 - t ^ 2) 0 := by nlinarith
        have hden : HasDerivAt (fun x : Real => 9 * (1 - x ^ 2)) (-18 * t) t := by
          have hsq : HasDerivAt (fun x : Real => 1 - x ^ 2) (-2 * t) t := by
            convert (hasDerivAt_const t (1 : Real)).sub (hasDerivAt_pow 2 t) using 1; push_cast; ring
          convert hsq.const_mul (9 : Real) using 1; ring
        have hq : HasDerivAt (fun x : Real => x ^ 9 / (9 * (1 - x ^ 2)))
            ((9 * t ^ 8 * (9 * (1 - t ^ 2)) - t ^ 9 * (-18 * t)) / (9 * (1 - t ^ 2)) ^ 2) t := by
          have hnum : HasDerivAt (fun x : Real => x ^ 9) (9 * t ^ 8) t := by
            convert hasDerivAt_pow 9 t using 1
          exact hnum.div hden (mul_ne_zero (by norm_num) h1mt2)
        convert hq.sub (hderiv_h9 t ht0 ht1) using 1
        field_simp [h1mt2]; ring
      have hmonoLo : MonotoneOn fLo (Set.Ico (0 : Real) 1) :=
        monotoneOn_of_deriv_nonneg (convex_Ico 0 1)
          (fun t ht => (hdLo t ht.1 ht.2).continuousAt.continuousWithinAt)
          (fun t ht => (hdLo t (interior_subset ht).1 (interior_subset ht).2).differentiableAt.differentiableWithinAt)
          (fun t ht => by
            have hmem : Membership.mem (Set.Ico (0 : Real) 1) t := interior_subset ht
            rw [(hdLo t hmem.1 hmem.2).deriv]
            have h1mt2 : 0 < 1 - t ^ 2 := by nlinarith [hmem.1, hmem.2]
            positivity)
      have hmonoHi : MonotoneOn fHi (Set.Ico (0 : Real) 1) :=
        monotoneOn_of_deriv_nonneg (convex_Ico 0 1)
          (fun t ht => (hdHi t ht.1 ht.2).continuousAt.continuousWithinAt)
          (fun t ht => (hdHi t (interior_subset ht).1 (interior_subset ht).2).differentiableAt.differentiableWithinAt)
          (fun t ht => by
            have hmem : Membership.mem (Set.Ico (0 : Real) 1) t := interior_subset ht
            rw [(hdHi t hmem.1 hmem.2).deriv]
            have h1mt2 : 0 < 1 - t ^ 2 := by nlinarith [hmem.1, hmem.2]
            positivity)
      intro r hr0 hr1
      have h0mem : Membership.mem (Set.Ico (0 : Real) 1) (0 : Real) :=
        Set.mem_Ico.mpr (And.intro le_rfl (by norm_num))
      have hrmem : Membership.mem (Set.Ico (0 : Real) 1) r :=
        Set.mem_Ico.mpr (And.intro hr0.le hr1)
      have hL := hmonoLo h0mem hrmem hr0.le
      have hH := hmonoHi h0mem hrmem hr0.le
      have hfLo0 : fLo 0 = 0 := by simp [fLo, h9]
      have hfHi0 : fHi 0 = 0 := by simp [fHi, h9]
      dsimp only [fLo, fHi] at hL hH hfLo0 hfHi0
      exact And.intro (by linarith) (by linarith)
    have hupper : forall (N : Nat) (r : Real), 2 <= N -> 0 < r -> r < 1 ->
        16 * ((N : Real) ^ 2 - 1) * h9 r < Real.pi / 2 ->
        ((N : Real) ^ 2 - 1) * r ^ 9 < 9 * Real.pi / 32 := by
      intro N r hN hr0 hr1 hlt
      have hN2 : (4 : Real) <= (N : Real) ^ 2 := by
        have hNR : (2 : Real) <= (N : Real) := by exact_mod_cast hN
        nlinarith
      have hNsub_pos : 0 < (N : Real) ^ 2 - 1 := by linarith
      have hr9_le : r ^ 9 / 9 <= h9 r := (hsand r hr0 hr1).1
      have hmul : 16 * ((N : Real) ^ 2 - 1) * (r ^ 9 / 9) <= 16 * ((N : Real) ^ 2 - 1) * h9 r :=
        mul_le_mul_of_nonneg_left hr9_le (by linarith)
      linarith
    have hlower : forall (N : Nat) (r : Real), 2 <= N -> 0 < r -> r < 1 ->
        Real.pi / 2 <= 16 * ((N : Real) ^ 2 - 1) * (r ^ 9 / (9 * (1 - r ^ 2))) ->
        (9 * Real.pi / 32) * (1 - r ^ 2) <= ((N : Real) ^ 2 - 1) * r ^ 9 /\
        (9 * Real.pi / 32) ^ (1 / 9 : Real) * (1 - r ^ 2) ^ (1 / 9 : Real) <
          (N : Real) ^ (2 / 9 : Real) * r := by
      intro N r hN hr0 hr1 hge
      have hNR : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      have hNpos : (0 : Real) < (N : Real) := by linarith
      have h1mr2 : 0 < 1 - r ^ 2 := by nlinarith
      have hstep1 : (9 * Real.pi / 32) * (1 - r ^ 2) <= ((N : Real) ^ 2 - 1) * r ^ 9 := by
        have hmul := mul_le_mul_of_nonneg_right hge h1mr2.le
        have hrhs : 16 * ((N : Real) ^ 2 - 1) * (r ^ 9 / (9 * (1 - r ^ 2))) * (1 - r ^ 2) =
            (16 / 9 : Real) * (((N : Real) ^ 2 - 1) * r ^ 9) := by
          field_simp [h1mr2.ne']
        linarith
      have hr9pos : 0 < r ^ 9 := pow_pos hr0 9
      have hstrict_pow9 : (9 * Real.pi / 32) * (1 - r ^ 2) < (N : Real) ^ 2 * r ^ 9 := by
        linarith
      have hpow9_lhs : ((9 * Real.pi / 32) ^ (1 / 9 : Real) * (1 - r ^ 2) ^ (1 / 9 : Real)) ^ 9 =
          (9 * Real.pi / 32) * (1 - r ^ 2) := by
        rw [mul_pow, <- Real.rpow_natCast, <- Real.rpow_natCast,
          <- Real.rpow_mul (by positivity : 0 <= 9 * Real.pi / 32),
          <- Real.rpow_mul h1mr2.le]
        norm_num
      have hpow9_rhs : ((N : Real) ^ (2 / 9 : Real) * r) ^ 9 = (N : Real) ^ 2 * r ^ 9 := by
        rw [mul_pow, <- Real.rpow_natCast, <- Real.rpow_mul hNpos.le]
        norm_num
      have hroot_lt : (9 * Real.pi / 32) ^ (1 / 9 : Real) * (1 - r ^ 2) ^ (1 / 9 : Real) <
          (N : Real) ^ (2 / 9 : Real) * r := by
        by_contra hnot
        have hle : (N : Real) ^ (2 / 9 : Real) * r <=
            (9 * Real.pi / 32) ^ (1 / 9 : Real) * (1 - r ^ 2) ^ (1 / 9 : Real) := not_lt.mp hnot
        have h9le := pow_le_pow_nonneg (by positivity) hle 9
        rw [hpow9_lhs, hpow9_rhs] at h9le
        linarith
      exact And.intro hstep1 hroot_lt
    have hlim : forall rSeq : Nat -> Real,
        (forall N : Nat, 2 <= N ->
          0 < rSeq N /\ rSeq N < 1 /\
          16 * ((N : Real) ^ 2 - 1) * h9 (rSeq N) = Real.pi / 2) ->
        Filter.Tendsto (fun N : Nat => (N : Real) ^ (2 / 9 : Real) * rSeq N)
          Filter.atTop (nhds ((9 * Real.pi / 32) ^ (1 / 9 : Real))) := by
      intro rSeq hrSeq
      have hN2_top : Filter.Tendsto (fun N : Nat => (N : Real) ^ 2) Filter.atTop Filter.atTop := by
        refine Filter.tendsto_atTop_mono' Filter.atTop ?_ tendsto_natCast_atTop_atTop
        filter_upwards [Filter.eventually_ge_atTop 1] with N hN
        have hNR : (1 : Real) <= (N : Real) := by exact_mod_cast hN
        nlinarith
      have hinvN2 : Filter.Tendsto (fun N : Nat => (1 : Real) / ((N : Real) ^ 2)) Filter.atTop (nhds 0) :=
        tendsto_const_nhds.div_atTop hN2_top
      have h1m_invN2 : Filter.Tendsto (fun N : Nat => 1 - (1 : Real) / ((N : Real) ^ 2)) Filter.atTop (nhds 1) := by
        simpa using (tendsto_const_nhds (x := (1 : Real))).sub hinvN2
      have hupper_r9 : Filter.Tendsto (fun N : Nat => (9 * Real.pi / 32) / ((N : Real) ^ 2 - 1))
          Filter.atTop (nhds 0) := by
        have hsub_top : Filter.Tendsto (fun N : Nat => (N : Real) ^ 2 - 1) Filter.atTop Filter.atTop :=
          Filter.Tendsto.atTop_add hN2_top tendsto_const_nhds
        exact tendsto_const_nhds.div_atTop hsub_top
      have hr9_zero : Filter.Tendsto (fun N : Nat => (rSeq N) ^ 9) Filter.atTop (nhds 0) := by
        refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hupper_r9 ?_ ?_
        { filter_upwards [Filter.eventually_ge_atTop 2] with N hN
          exact (pow_pos (hrSeq N hN).1 9).le }
        { filter_upwards [Filter.eventually_ge_atTop 2] with N hN
          have hN2 : (4 : Real) <= (N : Real) ^ 2 := by
            have hNR : (2 : Real) <= (N : Real) := by exact_mod_cast hN
            nlinarith
          have hNsub : 0 < (N : Real) ^ 2 - 1 := by linarith
          have hr := hrSeq N hN
          have hlo := (hsand (rSeq N) hr.1 hr.2.1).1
          have hmul : 16 * ((N : Real) ^ 2 - 1) * ((rSeq N) ^ 9 / 9) <= Real.pi / 2 := by
            have h1 := mul_le_mul_of_nonneg_left hlo (by linarith : 0 <= 16 * ((N : Real) ^ 2 - 1))
            linarith [hr.2.2]
          exact le_div_of_mul_le_pos hNsub (by linarith) }
      have hr_zero : Filter.Tendsto rSeq Filter.atTop (nhds 0) := by
        have hcont9 : ContinuousAt (fun x : Real => x ^ (1 / 9 : Real)) 0 :=
          Real.continuousAt_rpow_const (0 : Real) (1 / 9 : Real) (Or.inr (by norm_num))
        have hcomp := hcont9.tendsto.comp hr9_zero
        have h0eq : (0 : Real) ^ (1 / 9 : Real) = 0 := Real.zero_rpow (by norm_num)
        rw [h0eq] at hcomp
        refine hcomp.congr' ?_
        filter_upwards [Filter.eventually_ge_atTop 2] with N hN
        dsimp only [Function.comp_apply]
        rw [<- Real.rpow_natCast, <- Real.rpow_mul (hrSeq N hN).1.le]
        norm_num
      have h1mr2 : Filter.Tendsto (fun N : Nat => 1 - (rSeq N) ^ 2) Filter.atTop (nhds 1) := by
        have hr2 : Filter.Tendsto (fun N : Nat => (rSeq N) ^ 2) Filter.atTop (nhds 0) := by
          simpa [sq] using hr_zero.mul hr_zero
        simpa using (tendsto_const_nhds (x := (1 : Real))).sub hr2
      have hlo_lim : Filter.Tendsto
          (fun N : Nat => ((9 * Real.pi / 32) * (1 - (rSeq N) ^ 2)) / (1 - (1 : Real) / ((N : Real) ^ 2)))
          Filter.atTop (nhds (9 * Real.pi / 32)) := by
        have hnum : Filter.Tendsto (fun N : Nat => (9 * Real.pi / 32) * (1 - (rSeq N) ^ 2))
            Filter.atTop (nhds (9 * Real.pi / 32)) := by
          simpa [mul_one] using h1mr2.const_mul (9 * Real.pi / 32)
        have h := hnum.div h1m_invN2 (by norm_num)
        rw [div_one] at h
        exact h.congr (fun N => Pi.div_apply _ _ N)
      have hhi_lim : Filter.Tendsto
          (fun N : Nat => (9 * Real.pi / 32) / (1 - (1 : Real) / ((N : Real) ^ 2)))
          Filter.atTop (nhds (9 * Real.pi / 32)) := by
        have h := (tendsto_const_nhds (x := 9 * Real.pi / 32)).div h1m_invN2 (by norm_num)
        rw [div_one] at h
        exact h.congr (fun N => Pi.div_apply _ _ N)
      have hN2r9 : Filter.Tendsto (fun N : Nat => (N : Real) ^ 2 * (rSeq N) ^ 9)
          Filter.atTop (nhds (9 * Real.pi / 32)) := by
        refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlo_lim hhi_lim ?_ ?_
        { filter_upwards [Filter.eventually_ge_atTop 2] with N hN
          have hr := hrSeq N hN
          have hNR : (2 : Real) <= (N : Real) := by exact_mod_cast hN
          have hN2pos : 0 < (N : Real) ^ 2 := by positivity
          have hden_pos : 0 < 1 - (1 : Real) / ((N : Real) ^ 2) := by
            have : (1 : Real) / ((N : Real) ^ 2) <= 1 / 4 := div_le_of_le_mul_pos hN2pos (by nlinarith)
            linarith
          have hge_hi : Real.pi / 2 <= 16 * ((N : Real) ^ 2 - 1) * ((rSeq N) ^ 9 / (9 * (1 - (rSeq N) ^ 2))) := by
            have hhi := (hsand (rSeq N) hr.1 hr.2.1).2
            have h1 := mul_le_mul_of_nonneg_left hhi (by nlinarith : 0 <= 16 * ((N : Real) ^ 2 - 1))
            linarith [hr.2.2]
          have hlow := (hlower N (rSeq N) hN hr.1 hr.2.1 hge_hi).1
          refine div_le_of_le_mul_pos hden_pos ?_
          have hid : (N : Real) ^ 2 * (rSeq N) ^ 9 * (1 - 1 / (N : Real) ^ 2) =
              ((N : Real) ^ 2 - 1) * (rSeq N) ^ 9 := by
            field_simp [hN2pos.ne']
          linarith }
        { filter_upwards [Filter.eventually_ge_atTop 2] with N hN
          have hr := hrSeq N hN
          have hNR : (2 : Real) <= (N : Real) := by exact_mod_cast hN
          have hN2pos : 0 < (N : Real) ^ 2 := by positivity
          have hden_pos : 0 < 1 - (1 : Real) / ((N : Real) ^ 2) := by
            have : (1 : Real) / ((N : Real) ^ 2) <= 1 / 4 := div_le_of_le_mul_pos hN2pos (by nlinarith)
            linarith
          have hlo := (hsand (rSeq N) hr.1 hr.2.1).1
          have h1 := mul_le_mul_of_nonneg_left hlo (by nlinarith : 0 <= 16 * ((N : Real) ^ 2 - 1))
          have hub : ((N : Real) ^ 2 - 1) * (rSeq N) ^ 9 <= 9 * Real.pi / 32 := by linarith [hr.2.2]
          refine le_div_of_mul_le_pos hden_pos ?_
          have hid : (N : Real) ^ 2 * (rSeq N) ^ 9 * (1 - 1 / (N : Real) ^ 2) =
              ((N : Real) ^ 2 - 1) * (rSeq N) ^ 9 := by
            field_simp [hN2pos.ne']
          linarith }
      have hcont9 : ContinuousAt (fun x : Real => x ^ (1 / 9 : Real)) (9 * Real.pi / 32) :=
        Real.continuousAt_rpow_const (9 * Real.pi / 32) (1 / 9 : Real) (Or.inl (by positivity))
      have hcomp := hcont9.tendsto.comp hN2r9
      refine hcomp.congr' ?_
      filter_upwards [Filter.eventually_ge_atTop 2] with N hN
      have hr := hrSeq N hN
      have hNpos : (0 : Real) < (N : Real) := by
        have hNR : (2 : Real) <= (N : Real) := by exact_mod_cast hN
        linarith
      dsimp only [Function.comp_apply]
      rw [Real.mul_rpow (by positivity : 0 <= (N : Real) ^ 2) (pow_nonneg hr.1.le 9),
        <- Real.rpow_natCast (N : Real) 2, <- Real.rpow_natCast (rSeq N) 9,
        <- Real.rpow_mul hNpos.le, <- Real.rpow_mul hr.1.le]
      norm_num
    exact And.intro hsand (And.intro hupper (And.intro hlower hlim))
  have hpart3 :
      let c : Real := 4613203125 / 4398046511104
      0 < c /\
      forall k : Nat, 1 <= k ->
        let s : Real := (Real.pi / c) ^ (1 / 9 : Real) * (k : Real) ^ (-(2 / 9 : Real))
        0 < s /\
        (k : Real) ^ 2 * c * s ^ 9 = Real.pi /\
        ((2 * k : Nat) : Real) ^ (2 / 9 : Real) * s = (4 * Real.pi / c) ^ (1 / 9 : Real) := by
    intro c
    have hc_pos : 0 < c := by dsimp only [c]; norm_num
    refine And.intro hc_pos ?_
    intro k hk s
    have hk_pos : (0 : Real) < (k : Real) := by exact_mod_cast hk
    have hpic_pos : 0 < Real.pi / c := div_pos Real.pi_pos hc_pos
    have hs_pos : 0 < s := by
      dsimp only [s]
      exact mul_pos (Real.rpow_pos_of_pos hpic_pos _) (Real.rpow_pos_of_pos hk_pos _)
    have hs9 : s ^ 9 = (Real.pi / c) * Inv.inv ((k : Real) ^ 2) := by
      dsimp only [s]
      rw [mul_pow, <- Real.rpow_natCast, <- Real.rpow_natCast,
        <- Real.rpow_mul hpic_pos.le, <- Real.rpow_mul hk_pos.le]
      have h1 : (1 / 9 : Real) * ((9 : Nat) : Real) = 1 := by norm_num
      have h2 : (-(2 / 9 : Real)) * ((9 : Nat) : Real) = (-2 : Real) := by norm_num
      rw [h1, h2, Real.rpow_one, Real.rpow_neg hk_pos.le, Real.rpow_two]
    have hprod_pi : (k : Real) ^ 2 * c * s ^ 9 = Real.pi := by
      rw [hs9]
      field_simp [hc_pos.ne', hk_pos.ne']
    have hscale : ((2 * k : Nat) : Real) ^ (2 / 9 : Real) * s = (4 * Real.pi / c) ^ (1 / 9 : Real) := by
      have hcast : ((2 * k : Nat) : Real) = 2 * (k : Real) := by push_cast; ring
      dsimp only [s]
      rw [hcast, Real.mul_rpow (by norm_num : (0 : Real) <= 2) hk_pos.le]
      have hk_cancel : (k : Real) ^ (2 / 9 : Real) * (k : Real) ^ (-(2 / 9 : Real)) = 1 := by
        rw [<- Real.rpow_add hk_pos]
        norm_num
      have h2_eq : (2 : Real) ^ (2 / 9 : Real) = (4 : Real) ^ (1 / 9 : Real) := by
        have h4 : (4 : Real) = (2 : Real) ^ (2 : Real) := by norm_num
        rw [h4, <- Real.rpow_mul (by norm_num : (0 : Real) <= 2)]
        norm_num
      calc (2 : Real) ^ (2 / 9 : Real) * (k : Real) ^ (2 / 9 : Real) *
              ((Real.pi / c) ^ (1 / 9 : Real) * (k : Real) ^ (-(2 / 9 : Real)))
          = ((2 : Real) ^ (2 / 9 : Real) * (Real.pi / c) ^ (1 / 9 : Real)) *
              ((k : Real) ^ (2 / 9 : Real) * (k : Real) ^ (-(2 / 9 : Real))) := by ring
        _ = (4 : Real) ^ (1 / 9 : Real) * (Real.pi / c) ^ (1 / 9 : Real) := by rw [hk_cancel, mul_one, h2_eq]
        _ = (4 * (Real.pi / c)) ^ (1 / 9 : Real) := by
            rw [<- Real.mul_rpow (by norm_num : (0 : Real) <= 4) hpic_pos.le]
        _ = (4 * Real.pi / c) ^ (1 / 9 : Real) := by congr 1; ring
    exact And.intro hs_pos (And.intro hprod_pi hscale)
  exact And.intro hpart1 (And.intro hpart2 hpart3)

/-- **Pfaffian Sharpened `W_{20,13}` Upper Constant (`< 1.477`), Odd-`N` Extra Block Norm &
Even/Odd Asymptotic Upper Bound Filter**:
1. Odd-`N` extra block norm inequality:
   proves `(3 * 3 + 3 * 15) / 64 = 27 / 32 < 899273 / 1000000`, so for every `s > 0`,
   `max ((899273 / 1000000) * s) ((27 / 32) * s) = (899273 / 1000000) * s`;
2. Exact 9th-power certification of `71 * (2 * pi / c')^(1 / 9) < 1477 / 1000`:
   with `c' := 8638955520000000`, proves `71^9 * (2 * pi) < (1477 / 1000)^9 * c'` and
   `71 * (2 * pi / c')^(1 / 9) < 1477 / 1000`;
3. Even and odd asymptotic upper bound filter (unified via integer division `N / 2`):
   (i) for any `phi > pi / 2`, proves
       `Filter.Tendsto (fun N : Nat => (N : Real)^(2/9) * (71 * (phi / c')^(1/9) * ((N / 2 : Nat) : Real)^(-2/9))) Filter.atTop (nhds (71 * (4 * phi / c')^(1/9)))`;
   (ii) as `phi -> pi / 2`, proves
        `Filter.Tendsto (fun phi : Real => 71 * (4 * phi / c')^(1/9)) (nhds (pi / 2)) (nhds (71 * (2 * pi / c')^(1/9)))`;
   (iii) proves there exists `phi > pi / 2` with `71 * (4 * phi / c')^(1/9) < 1477 / 1000`, and for
         any such `phi` and any sequence `R : Nat -> Real` satisfying
         `R N <= 71 * (phi / c')^(1/9) * ((N / 2 : Nat) : Real)^(-2/9)` for all large `N`,
         proves `Filter.Eventually (fun N : Nat => (N : Real)^(2/9) * R N < 1477 / 1000) Filter.atTop`. -/
theorem pfaffian_sharpened_w20_13_upper_constant_and_odd_block_norm :
    let c' : Real := 8638955520000000
    ((((3 * 3 + 3 * 15 : Real) / 64) = 27 / 32 /\ (27 / 32 : Real) < 899273 / 1000000) /\
     (forall s : Real, 0 < s ->
       max ((899273 / 1000000 : Real) * s) ((27 / 32 : Real) * s) = (899273 / 1000000 : Real) * s)) /\
    (0 < c' /\
     (71 : Real) ^ 9 * (2 * Real.pi) < (1477 / 1000 : Real) ^ 9 * c' /\
     71 * (2 * Real.pi / c') ^ (1 / 9 : Real) < 1477 / 1000) /\
    ((forall phi : Real, Real.pi / 2 < phi ->
      Filter.Tendsto
        (fun N : Nat => (N : Real) ^ (2 / 9 : Real) *
          (71 * (phi / c') ^ (1 / 9 : Real) * (((N / 2 : Nat) : Real) ^ (-(2 / 9 : Real)))))
        Filter.atTop (nhds (71 * (4 * phi / c') ^ (1 / 9 : Real)))) /\
     Filter.Tendsto (fun phi : Real => 71 * (4 * phi / c') ^ (1 / 9 : Real))
       (nhds (Real.pi / 2)) (nhds (71 * (2 * Real.pi / c') ^ (1 / 9 : Real))) /\
     Exists (fun phi : Real => Real.pi / 2 < phi /\ 71 * (4 * phi / c') ^ (1 / 9 : Real) < 1477 / 1000) /\
     (forall (phi : Real) (R : Nat -> Real),
      Real.pi / 2 < phi ->
      71 * (4 * phi / c') ^ (1 / 9 : Real) < 1477 / 1000 ->
      Filter.Eventually
        (fun N : Nat => R N <= 71 * (phi / c') ^ (1 / 9 : Real) * (((N / 2 : Nat) : Real) ^ (-(2 / 9 : Real))))
        Filter.atTop ->
      Filter.Eventually (fun N : Nat => (N : Real) ^ (2 / 9 : Real) * R N < 1477 / 1000) Filter.atTop)) := by
  intro c'
  have hc'_pos : 0 < c' := by dsimp only [c']; norm_num
  have hpart1 :
      (((3 * 3 + 3 * 15 : Real) / 64) = 27 / 32 /\ (27 / 32 : Real) < 899273 / 1000000) /\
      (forall s : Real, 0 < s ->
        max ((899273 / 1000000 : Real) * s) ((27 / 32 : Real) * s) = (899273 / 1000000 : Real) * s) := by
    refine And.intro (And.intro (by norm_num) (by norm_num)) ?_
    intro s hs
    exact max_eq_left (by nlinarith)
  have hpi_ub : Real.pi < 31416 / 10000 := by
    have h := Real.pi_lt_d4
    have hq : (31416 / 10000 : Real) = 3.1416 := by norm_num
    linarith
  have hpow9_lt : (71 : Real) ^ 9 * (2 * Real.pi) < (1477 / 1000 : Real) ^ 9 * c' := by
    have hstep1 : (71 : Real) ^ 9 * (2 * Real.pi) < (71 : Real) ^ 9 * (2 * (31416 / 10000 : Real)) := by
      nlinarith [hpi_ub]
    have hstep2 : (71 : Real) ^ 9 * (2 * (31416 / 10000 : Real)) < (1477 / 1000 : Real) ^ 9 * c' := by
      dsimp only [c']; norm_num
    linarith
  have hrpow_lt : 71 * (2 * Real.pi / c') ^ (1 / 9 : Real) < 1477 / 1000 := by
    have harg_pos : 0 < 2 * Real.pi / c' := div_pos (by positivity [Real.pi_pos]) hc'_pos
    have hlhs9 : (71 * (2 * Real.pi / c') ^ (1 / 9 : Real)) ^ 9 = 71 ^ 9 * (2 * Real.pi / c') := by
      rw [mul_pow, <- Real.rpow_natCast ((2 * Real.pi / c') ^ (1 / 9 : Real)) 9, <- Real.rpow_mul harg_pos.le]
      norm_num
    have hdiv_lt : 71 ^ 9 * (2 * Real.pi / c') < (1477 / 1000 : Real) ^ 9 := by
      have hmul := mul_lt_mul_of_pos_right hpow9_lt (inv_pos.mpr hc'_pos)
      have hl : (71 : Real) ^ 9 * (2 * Real.pi) * Inv.inv c' = 71 ^ 9 * (2 * Real.pi / c') := by
        rw [div_eq_mul_inv]; ring
      have hr : (1477 / 1000 : Real) ^ 9 * c' * Inv.inv c' = (1477 / 1000 : Real) ^ 9 := by
        field_simp [hc'_pos.ne']
      linarith
    have h9 : (71 * (2 * Real.pi / c') ^ (1 / 9 : Real)) ^ 9 < (1477 / 1000 : Real) ^ 9 := by
      linarith
    by_contra hge
    have hle : (1477 / 1000 : Real) <= 71 * (2 * Real.pi / c') ^ (1 / 9 : Real) := le_of_not_gt hge
    have hpow_ge : (1477 / 1000 : Real) ^ 9 <= (71 * (2 * Real.pi / c') ^ (1 / 9 : Real)) ^ 9 := by
      gcongr
    linarith
  have hpart2 : 0 < c' /\
      (71 : Real) ^ 9 * (2 * Real.pi) < (1477 / 1000 : Real) ^ 9 * c' /\
      71 * (2 * Real.pi / c') ^ (1 / 9 : Real) < 1477 / 1000 :=
    And.intro hc'_pos (And.intro hpow9_lt hrpow_lt)
  have hlim_N : forall phi : Real, Real.pi / 2 < phi ->
      Filter.Tendsto
        (fun N : Nat => (N : Real) ^ (2 / 9 : Real) *
          (71 * (phi / c') ^ (1 / 9 : Real) * (((N / 2 : Nat) : Real) ^ (-(2 / 9 : Real)))))
        Filter.atTop (nhds (71 * (4 * phi / c') ^ (1 / 9 : Real))) := by
    intro phi hphi
    have hphi_pos : 0 < phi := lt_trans (by positivity [Real.pi_pos]) hphi
    have hphic_pos : 0 < phi / c' := div_pos hphi_pos hc'_pos
    have hhalf_atTop : Filter.Tendsto (fun N : Nat => ((N / 2 : Nat) : Real)) Filter.atTop Filter.atTop := by
      rw [Filter.tendsto_atTop_atTop]
      intro b
      cases exists_nat_gt b with
      | intro k hk =>
        refine Exists.intro (2 * k) ?_
        intro N hN
        have hdiv : k <= N / 2 := by omega
        have hcast : (k : Real) <= ((N / 2 : Nat) : Real) := by exact_mod_cast hdiv
        linarith
    have hinv_zero : Filter.Tendsto (fun N : Nat => (1 : Real) / ((N / 2 : Nat) : Real))
        Filter.atTop (nhds 0) :=
      tendsto_const_nhds.div_atTop hhalf_atTop
    have hhi_lim : Filter.Tendsto (fun N : Nat => (2 : Real) + 1 / ((N / 2 : Nat) : Real))
        Filter.atTop (nhds 2) := by
      simpa using (tendsto_const_nhds (x := (2 : Real))).add hinv_zero
    have hratio_lim : Filter.Tendsto (fun N : Nat => (N : Real) / ((N / 2 : Nat) : Real))
        Filter.atTop (nhds 2) := by
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hhi_lim ?_ ?_
      { filter_upwards [Filter.eventually_ge_atTop 2] with N hN
        have hpos : (0 : Real) < ((N / 2 : Nat) : Real) := by
          have h1 : 1 <= N / 2 := by omega
          exact_mod_cast h1
        have hle_nat : 2 * (N / 2) <= N := by omega
        have hle_R : 2 * ((N / 2 : Nat) : Real) <= (N : Real) := by exact_mod_cast hle_nat
        exact le_div_of_mul_le_pos hpos hle_R }
      { filter_upwards [Filter.eventually_ge_atTop 2] with N hN
        have hpos : (0 : Real) < ((N / 2 : Nat) : Real) := by
          have h1 : 1 <= N / 2 := by omega
          exact_mod_cast h1
        have hle_nat : N <= 2 * (N / 2) + 1 := by omega
        have hle_R : (N : Real) <= 2 * ((N / 2 : Nat) : Real) + 1 := by exact_mod_cast hle_nat
        refine div_le_of_le_mul_pos hpos ?_
        have hid : (2 + 1 / ((N / 2 : Nat) : Real)) * ((N / 2 : Nat) : Real) =
            2 * ((N / 2 : Nat) : Real) + 1 := by
          field_simp [hpos.ne']
        linarith }
    have hcont : ContinuousAt (fun x : Real => x ^ (2 / 9 : Real)) 2 :=
      Real.continuousAt_rpow_const 2 (2 / 9 : Real) (Or.inl (by norm_num))
    have hrpow_ratio : Filter.Tendsto
        (fun N : Nat => ((N : Real) / ((N / 2 : Nat) : Real)) ^ (2 / 9 : Real))
        Filter.atTop (nhds ((2 : Real) ^ (2 / 9 : Real))) :=
      hcont.tendsto.comp hratio_lim
    have hmul_lim : Filter.Tendsto
        (fun N : Nat => (71 * (phi / c') ^ (1 / 9 : Real)) *
          (((N : Real) / ((N / 2 : Nat) : Real)) ^ (2 / 9 : Real)))
        Filter.atTop (nhds ((71 * (phi / c') ^ (1 / 9 : Real)) * (2 : Real) ^ (2 / 9 : Real))) :=
      hrpow_ratio.const_mul (71 * (phi / c') ^ (1 / 9 : Real))
    have htarget : (71 * (phi / c') ^ (1 / 9 : Real)) * (2 : Real) ^ (2 / 9 : Real) =
        71 * (4 * phi / c') ^ (1 / 9 : Real) := by
      have h2_eq : (2 : Real) ^ (2 / 9 : Real) = (4 : Real) ^ (1 / 9 : Real) := by
        have h4 : (4 : Real) = (2 : Real) ^ (2 : Real) := by norm_num
        rw [h4, <- Real.rpow_mul (by norm_num : (0 : Real) <= 2)]
        norm_num
      rw [h2_eq, mul_assoc, <- Real.mul_rpow hphic_pos.le (by norm_num : (0 : Real) <= 4)]
      congr 2
      ring
    rw [htarget] at hmul_lim
    refine hmul_lim.congr' ?_
    filter_upwards [Filter.eventually_ge_atTop 2] with N hN
    have hN_pos : (0 : Real) < (N : Real) := by exact_mod_cast (by omega : 0 < N)
    have hhalf_pos : (0 : Real) < ((N / 2 : Nat) : Real) := by exact_mod_cast (by omega : 0 < N / 2)
    rw [Real.div_rpow hN_pos.le hhalf_pos.le,
      div_eq_mul_inv ((N : Real) ^ (2 / 9 : Real)) (((N / 2 : Nat) : Real) ^ (2 / 9 : Real)),
      <- Real.rpow_neg hhalf_pos.le]
    ring
  have hlim_phi : Filter.Tendsto (fun phi : Real => 71 * (4 * phi / c') ^ (1 / 9 : Real))
      (nhds (Real.pi / 2)) (nhds (71 * (2 * Real.pi / c') ^ (1 / 9 : Real))) := by
    have hlin : ContinuousAt (fun phi : Real => 4 * phi / c') (Real.pi / 2) :=
      (continuousAt_id.const_mul 4).div_const c'
    have hval : 4 * (Real.pi / 2) / c' = 2 * Real.pi / c' := by ring
    have hrp : ContinuousAt (fun x : Real => x ^ (1 / 9 : Real)) ((fun phi : Real => 4 * phi / c') (Real.pi / 2)) :=
      Real.continuousAt_rpow_const _ (1 / 9 : Real)
        (Or.inl (by dsimp only; rw [hval]; exact (div_pos (by positivity [Real.pi_pos]) hc'_pos).ne'))
    have hcomp : ContinuousAt (fun phi : Real => 71 * (4 * phi / c') ^ (1 / 9 : Real)) (Real.pi / 2) :=
      (ContinuousAt.comp (g := fun x : Real => x ^ (1 / 9 : Real))
        (f := fun phi : Real => 4 * phi / c') hrp hlin).const_mul 71
    have ht := hcomp.tendsto
    rwa [hval] at ht
  have hex_phi : Exists (fun phi : Real => Real.pi / 2 < phi /\ 71 * (4 * phi / c') ^ (1 / 9 : Real) < 1477 / 1000) := by
    have hev : Filter.Eventually (fun phi : Real => 71 * (4 * phi / c') ^ (1 / 9 : Real) < 1477 / 1000)
        (nhds (Real.pi / 2)) :=
      hlim_phi.eventually (Iio_mem_nhds hrpow_lt)
    rw [Metric.eventually_nhds_iff] at hev
    cases hev with
    | intro eps heps =>
      refine Exists.intro (Real.pi / 2 + eps / 2) (And.intro (by linarith [heps.1]) ?_)
      apply heps.2
      rw [Real.dist_eq]
      have hsub : Real.pi / 2 + eps / 2 - Real.pi / 2 = eps / 2 := by ring
      rw [hsub, abs_of_pos (by linarith [heps.1])]
      linarith [heps.1]
  have hev_R : forall (phi : Real) (R : Nat -> Real),
      Real.pi / 2 < phi ->
      71 * (4 * phi / c') ^ (1 / 9 : Real) < 1477 / 1000 ->
      Filter.Eventually
        (fun N : Nat => R N <= 71 * (phi / c') ^ (1 / 9 : Real) * (((N / 2 : Nat) : Real) ^ (-(2 / 9 : Real))))
        Filter.atTop ->
      Filter.Eventually (fun N : Nat => (N : Real) ^ (2 / 9 : Real) * R N < 1477 / 1000) Filter.atTop := by
    intro phi R hphi hlt hR
    have hU_lt : Filter.Eventually
        (fun N : Nat => (N : Real) ^ (2 / 9 : Real) *
          (71 * (phi / c') ^ (1 / 9 : Real) * (((N / 2 : Nat) : Real) ^ (-(2 / 9 : Real)))) < 1477 / 1000)
        Filter.atTop :=
      (hlim_N phi hphi).eventually (Iio_mem_nhds hlt)
    filter_upwards [hR, hU_lt] with N hRN hUN
    have hN_nn : 0 <= (N : Real) ^ (2 / 9 : Real) := Real.rpow_nonneg (Nat.cast_nonneg N) _
    have hmul := mul_le_mul_of_nonneg_left hRN hN_nn
    linarith
  exact And.intro hpart1 (And.intro hpart2 (And.intro hlim_N (And.intro hlim_phi (And.intro hex_phi hev_R))))

end

end OSTQD_P13.PfaffianLeeYangAndHaar
