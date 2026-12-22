module

public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.MeanInequalities
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Data.Matrix.Block
public import Mathlib.Data.Matrix.Mul
public import Mathlib.Basic.Complex.Basic
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.LinearAlgebra.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.Dimension.Finrank
public import Mathlib.LinearAlgebra.Dimension.Constructions
public import Mathlib.LinearAlgebra.Dimension.StrongRankCondition
public import Mathlib.LinearAlgebra.Matrix.ToLin
public import Mathlib.Topology.Algebra.Order.LiminfLimsup

/-!
# OSTQD_P13.Z2LocalLPAndEvaporation

Formal verification of Section 2 (Bare `m = 0` Z2-Graded Operator-Norm Local Lumer-Phillips
Bounds, Bare `lambda^(1/3)` Symplectic Evaporation, 2-Channel Heating, Ruppeiner Flatness,
Davies-Spohn KMS Detailed Balance, Singlet `SO(9)` Quadrupole Annihilation, Free-ETH
Capacity Thresholds, Haag Modular Orthogonality, and Nilpotent SUSY Pairing).

All statements and proofs use standard Lean 4.36.0 / Mathlib4 v4.36.0 axioms only.
-/

open Filter Topology

namespace OSTQD_P13.Z2LocalLPAndEvaporation

@[expose] public section

/-! ## Private Pure-ASCII Analytic Helpers -/

private lemma le_div_of_mul_le_pos {a b c : Real} (hc : 0 < c) (h : a * c <= b) : a <= b / c := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  have hl : a * c * Inv.inv c = a := by field_simp [hc.ne']
  rw [div_eq_mul_inv]
  linarith

private lemma div_le_of_le_mul_pos {a b c : Real} (hc : 0 < c) (h : a <= b * c) : a / c <= b := by
  have h1 := mul_le_mul_of_nonneg_right h (inv_pos.mpr hc).le
  rw [div_eq_mul_inv]
  have hr : b * c * Inv.inv c = b := by field_simp [hc.ne']
  linarith

private lemma mul_le_of_div_le_pos {a b c : Real} (hc : 0 < c) (h : a / c <= b) : a <= b * c := by
  have h1 := mul_le_mul_of_nonneg_right h hc.le
  have hl : a / c * c = a := by field_simp [hc.ne']
  linarith

private lemma mul_lt_of_div_lt_pos {a b c : Real} (hc : 0 < c) (h : a / c < b) : a < b * c := by
  have h1 := mul_lt_mul_of_pos_right h hc
  have hl : a / c * c = a := by field_simp [hc.ne']
  linarith

private lemma weighted_am_gm_two {u v a b : Real} (hu : 0 < u) (hv : 0 < v)
    (ha : 0 < a) (hb : 0 < b) (hab : a + b = 1) :
    u ^ a * v ^ b <= a * u + b * v := by
  have hsum_pos : 0 < a * u + b * v := by positivity
  have hlog : Real.log (u ^ a * v ^ b) <= Real.log (a * u + b * v) := by
    rw [Real.log_mul (Real.rpow_pos_of_pos hu a).ne' (Real.rpow_pos_of_pos hv b).ne',
      Real.log_rpow hu, Real.log_rpow hv]
    have h1 := Real.log_le_sub_one_of_pos (div_pos hu hsum_pos)
    have h2 := Real.log_le_sub_one_of_pos (div_pos hv hsum_pos)
    rw [Real.log_div hu.ne' hsum_pos.ne'] at h1
    rw [Real.log_div hv.ne' hsum_pos.ne'] at h2
    have hcomb := add_le_add (mul_le_mul_of_nonneg_left h1 ha.le) (mul_le_mul_of_nonneg_left h2 hb.le)
    have hrhs : a * (u / (a * u + b * v) - 1) + b * (v / (a * u + b * v) - 1) = 0 := by
      field_simp [hsum_pos.ne']
      nlinarith [hab]
    have hcomb2 : a * Real.log u + b * Real.log v - (a + b) * Real.log (a * u + b * v) <= 0 := by
      linarith [hcomb, hrhs]
    rw [hab, one_mul] at hcomb2
    linarith
  exact (Real.log_le_log_iff (mul_pos (Real.rpow_pos_of_pos hu a) (Real.rpow_pos_of_pos hv b)) hsum_pos).mp hlog

private lemma pow_le_pow_nonneg {a b : Real} (ha : 0 <= a) (hab : a <= b) (n : Nat) :
    a ^ n <= b ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, pow_succ]
    have hb : 0 <= b := le_trans ha hab
    have h1 : a ^ k * a <= b ^ k * a := mul_le_mul_of_nonneg_right ih ha
    have h2 : b ^ k * a <= b ^ k * b := mul_le_mul_of_nonneg_left hab (pow_nonneg hb k)
    exact le_trans h1 h2

/-! ## Core Matrix & Operator Definitions -/

/-- Matrix commutator `[A, B] = A * B - B * A`. -/
def ymComm {n : Nat} (A B : Matrix (Fin n) (Fin n) Complex) : Matrix (Fin n) (Fin n) Complex :=
  A * B - B * A

/-- Squared Frobenius norm `sum_{i,j} |A_{ij}|^2` of a complex matrix. -/
def ymFrobSq {n : Nat} (A : Matrix (Fin n) (Fin n) Complex) : Real :=
  Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n => Complex.normSq (A i j)))

/-- Real Frobenius inner product `Re Tr(A^H B) = sum_{i,j} Re(conj(A_{ij}) B_{ij})`. -/
def ymInnerRe {n : Nat} (A B : Matrix (Fin n) (Fin n) Complex) : Real :=
  Finset.sum Finset.univ (fun i : Fin n =>
    Finset.sum Finset.univ (fun j : Fin n => (star (A i j) * B i j).re))

/-- Z2 block involution `J = diag(I_k, -I_k)` on `Fin k (+) Fin k`. -/
def z2Involution (k : Nat) : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex :=
  Matrix.fromBlocks 1 0 0 (-1)

/-- Finite-level Davies-Spohn master-equation rate generator `(L_DS^H p)_i = sum_j (W_ij p_j - W_ji p_i)`. -/
def daviesSpohnRateOp {n : Nat} (rateW : Fin n -> Fin n -> Real) (p : Fin n -> Real) : Fin n -> Real :=
  fun i => Finset.sum Finset.univ (fun j : Fin n => rateW i j * p j - rateW j i * p i)

/-- Spohn entropy production functional `-sum_i (L_DS^H p)_i log(p_i / piEq_i)`. -/
noncomputable def spohnEntropyProd {n : Nat} (rateW : Fin n -> Fin n -> Real) (piEq p : Fin n -> Real) : Real :=
  -(Finset.sum Finset.univ (fun i : Fin n => daviesSpohnRateOp rateW p i * Real.log (p i / piEq i)))

/-- Traceless `SO(9)` fundamental spin-2 quadrupole matrix `diag(8/9, -1/9, ..., -1/9)`. -/
noncomputable def so9QuadrupoleMat : Matrix (Fin 9) (Fin 9) Real :=
  Matrix.diagonal (fun i : Fin 9 => if i.val = 0 then (8 / 9 : Real) else -(1 / 9 : Real))

/-- Supersymmetric Hamiltonian `H = (1/2) (Q^H Q + Q Q^H)` generated by a supercharge matrix `Q`. -/
noncomputable def susyNilpotentHam {n : Nat} (Q : Matrix (Fin n) (Fin n) Complex) :
    Matrix (Fin n) (Fin n) Complex :=
  HSMul.hSMul (1 / 2 : Complex) (Q.conjTranspose * Q + Q * Q.conjTranspose)

private lemma ymFrobSq_nonneg {n : Nat} (A : Matrix (Fin n) (Fin n) Complex) : 0 <= ymFrobSq A :=
  Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _))

private lemma ymFrobSq_add {n : Nat} (A B : Matrix (Fin n) (Fin n) Complex) :
    ymFrobSq (A + B) = ymFrobSq A + 2 * ymInnerRe A B + ymFrobSq B := by
  unfold ymFrobSq ymInnerRe
  have hpt : forall i j : Fin n,
      Complex.normSq ((A + B) i j) =
        Complex.normSq (A i j) + 2 * (star (A i j) * B i j).re + Complex.normSq (B i j) := by
    intro i j
    simp only [Matrix.add_apply, Complex.normSq_apply, Complex.add_re, Complex.add_im,
      Complex.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im]
    ring
  simp_rw [hpt, Finset.sum_add_distrib, <- Finset.mul_sum]

private lemma ymInnerRe_sq_le {n D : Nat} (L Q : Fin D -> Fin D -> Matrix (Fin n) (Fin n) Complex) :
    (Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymInnerRe (L I J) (Q I J)))) ^ 2 <=
    (Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (L I J)))) *
    (Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (Q I J)))) := by
  set S_LL := Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (L I J)))
  set S_LQ := Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymInnerRe (L I J) (Q I J)))
  set S_QQ := Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (Q I J)))
  have hpoly : forall t : Real, 0 <= t ^ 2 * S_LL + 2 * t * S_LQ + S_QQ := by
    intro t
    have hsum : t ^ 2 * S_LL + 2 * t * S_LQ + S_QQ =
        Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D =>
          ymFrobSq (HSMul.hSMul (t : Complex) (L I J) + Q I J))) := by
      have hterm : forall I J : Fin D,
          ymFrobSq (HSMul.hSMul (t : Complex) (L I J) + Q I J) =
            t ^ 2 * ymFrobSq (L I J) + 2 * t * ymInnerRe (L I J) (Q I J) + ymFrobSq (Q I J) := by
        intro I J
        rw [ymFrobSq_add]
        have h1 : ymFrobSq (HSMul.hSMul (t : Complex) (L I J)) = t ^ 2 * ymFrobSq (L I J) := by
          unfold ymFrobSq
          simp only [Matrix.smul_apply, smul_eq_mul, map_mul, Complex.normSq_ofReal, <- Finset.mul_sum]
          congr 1; ring
        have h2 : ymInnerRe (HSMul.hSMul (t : Complex) (L I J)) (Q I J) = t * ymInnerRe (L I J) (Q I J) := by
          unfold ymInnerRe
          have hpt : forall i j : Fin n,
              (star ((t : Complex) * L I J i j) * Q I J i j).re = t * (star (L I J i j) * Q I J i j).re := by
            intro i j
            simp only [Complex.star_def, map_mul, Complex.conj_ofReal, Complex.mul_re, Complex.mul_im,
              Complex.ofReal_re, Complex.ofReal_im]
            ring
          simp only [Matrix.smul_apply, smul_eq_mul, hpt, <- Finset.mul_sum]
        rw [h1, h2]; ring
      simp_rw [hterm, Finset.sum_add_distrib, <- Finset.mul_sum]
      dsimp only [S_LL, S_LQ, S_QQ]
    rw [hsum]
    exact Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => ymFrobSq_nonneg _))
  by_cases hL0 : S_LL = 0
  { have hlin : forall t : Real, 0 <= 2 * t * S_LQ + S_QQ := fun t => by
      have h := hpoly t; rw [hL0, mul_zero, zero_add] at h; exact h
    have hLQ0 : S_LQ = 0 := by
      by_contra hne
      have h := hlin (-(S_QQ + 1) / (2 * S_LQ))
      have h2ne : Ne (2 * S_LQ) 0 := mul_ne_zero (by norm_num) hne
      have hval : 2 * (-(S_QQ + 1) / (2 * S_LQ)) * S_LQ + S_QQ = -1 := by field_simp [h2ne]; ring
      linarith
    rw [hLQ0, hL0]; simp }
  { have hLpos : 0 < S_LL := lt_of_le_of_ne
      (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => ymFrobSq_nonneg _))) (Ne.symm hL0)
    have h := hpoly (-S_LQ / S_LL)
    have hsimp : (-S_LQ / S_LL) ^ 2 * S_LL + 2 * (-S_LQ / S_LL) * S_LQ + S_QQ =
        (S_LL * S_QQ - S_LQ ^ 2) / S_LL := by field_simp [hLpos.ne']; ring
    rw [hsimp] at h
    have hmul := mul_nonneg h hLpos.le
    have hcan : (S_LL * S_QQ - S_LQ ^ 2) / S_LL * S_LL = S_LL * S_QQ - S_LQ ^ 2 := by field_simp [hLpos.ne']
    linarith }

private lemma gram_re_eq_sum_normSq {n : Nat} (A : Matrix (Fin n) (Fin n) Complex) (v : Fin n -> Complex) :
    (dotProduct (star v) ((A.conjTranspose * A).mulVec v)).re =
      Finset.sum Finset.univ (fun i : Fin n => Complex.normSq (A.mulVec v i)) := by
  have h1 : dotProduct (star v) ((A.conjTranspose * A).mulVec v) =
      dotProduct (star (A.mulVec v)) (A.mulVec v) := by
    rw [<- Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
    congr 1; ext i
    simp [Matrix.vecMul, dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, mul_comm]
  rw [h1, dotProduct, Complex.re_sum]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  simp [Pi.star_apply, Complex.normSq_apply, Complex.mul_re,
    Complex.conj_re, Complex.conj_im]

/-! ## Part I: Bare `m = 0` Z2-Graded Operator-Norm Local Lumer-Phillips & Exit Thresholds -/

/-- **Z2-Graded Yang-Mills Exact Cubic Vanishing (`V_3 === 0` for Odd Perturbations `Y in g_1`)**:
For the involution `J = diag(I_k, -I_k)` on `Fin k (+) Fin k`, even backgrounds `X0_I in g_0`
(`J X0_I J = X0_I`, mutually commuting) and odd perturbations `Y_I in g_1` (`J Y_I J = -Y_I`) satisfy:
1. `J * J = 1`, `J^H = J`, linear commutator `L_{IJ} in g_1`, and quadratic commutator `Q_{IJ} in g_0`;
2. Exact Frobenius orthogonality `Re Tr(L_{IJ}^H Q_{IJ}) = 0`;
3. Exact cubic YM cross-term vanishing `V_3(Y) = 0` identically on `g_1` and `V(X0 + Y) = V(X0 - Y) = V_2 + V_4`. -/
theorem z2_graded_ym_cubic_vanishing_exact {k D : Nat}
    (X0 Y : Fin D -> Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex)
    (hX0_even : forall I : Fin D, z2Involution k * X0 I * z2Involution k = X0 I)
    (hY_odd : forall I : Fin D, z2Involution k * Y I * z2Involution k = -(Y I))
    (hComm : forall I J : Fin D, X0 I * X0 J - X0 J * X0 I = 0) :
    let J := z2Involution k
    let commB : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex ->
        Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex ->
        Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex := fun A B => A * B - B * A
    let frobB : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex -> Real := fun A =>
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => Complex.normSq (A i j)))
    let innB : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex ->
        Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex -> Real := fun A B =>
      Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => (star (A i j) * B i j).re))
    let L : Fin D -> Fin D -> Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex :=
      fun I J => commB (X0 I) (Y J) - commB (X0 J) (Y I)
    let Q : Fin D -> Fin D -> Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex :=
      fun I J => commB (Y I) (Y J)
    J * J = 1 /\
    J.conjTranspose = J /\
    (forall I J1 : Fin D, J * L I J1 * J = -(L I J1)) /\
    (forall I J1 : Fin D, J * Q I J1 * J = Q I J1) /\
    (forall I J1 : Fin D, innB (L I J1) (Q I J1) = 0) /\
    (forall I J1 : Fin D, frobB (commB (X0 I + Y I) (X0 J1 + Y J1)) = frobB (L I J1) + frobB (Q I J1)) /\
    (forall I J1 : Fin D, frobB (commB (X0 I + Y I) (X0 J1 + Y J1)) = frobB (commB (X0 I - Y I) (X0 J1 - Y J1))) := by
  intro J commB frobB innB L Q
  have hJ2 : J * J = 1 := by
    dsimp only [J, z2Involution]
    rw [Matrix.fromBlocks_multiply]
    simp [Matrix.fromBlocks_one]
  have hJH : J.conjTranspose = J := by
    dsimp only [J, z2Involution]
    rw [Matrix.fromBlocks_conjTranspose]
    simp
  have hJmul : forall A B : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex,
      J * (A * B) * J = (J * A * J) * (J * B * J) := by
    intro A B
    calc
      J * (A * B) * J = J * A * (1 * B) * J := by simp [Matrix.mul_assoc]
      _ = J * A * ((J * J) * B) * J := by rw [hJ2]
      _ = (J * A * J) * (J * B * J) := by simp [Matrix.mul_assoc]
  have hL_odd : forall I J_ax : Fin D, J * L I J_ax * J = -(L I J_ax) := by
    intro I J_ax
    dsimp only [L, commB]
    have h1 : J * (X0 I * Y J_ax - Y J_ax * X0 I) * J = -(X0 I * Y J_ax - Y J_ax * X0 I) := by
      rw [mul_sub, sub_mul, hJmul, hJmul, hX0_even I, hY_odd J_ax]; noncomm_ring
    have h2 : J * (X0 J_ax * Y I - Y I * X0 J_ax) * J = -(X0 J_ax * Y I - Y I * X0 J_ax) := by
      rw [mul_sub, sub_mul, hJmul, hJmul, hX0_even J_ax, hY_odd I]; noncomm_ring
    rw [mul_sub, sub_mul, h1, h2]; abel
  have hQ_even : forall I J_ax : Fin D, J * Q I J_ax * J = Q I J_ax := by
    intro I J_ax
    dsimp only [Q, commB]
    rw [mul_sub, sub_mul, hJmul, hJmul, hY_odd I, hY_odd J_ax]; noncomm_ring
  have horth : forall A B : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex,
      J * A * J = -A -> J * B * J = B -> innB A B = 0 := by
    intro A B hA hB
    have htr_eq : Matrix.trace (A.conjTranspose * B) = -Matrix.trace (A.conjTranspose * B) := by
      have hAH : J * A.conjTranspose * J = -A.conjTranspose := by
        calc
          J * A.conjTranspose * J = (J * A * J).conjTranspose := by
            rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hJH, Matrix.mul_assoc]
          _ = (-A).conjTranspose := by rw [hA]
          _ = -A.conjTranspose := Matrix.conjTranspose_neg A
      calc
        Matrix.trace (A.conjTranspose * B)
            = Matrix.trace (J * (A.conjTranspose * B) * J) := by
              rw [Matrix.trace_mul_cycle, hJ2, one_mul]
        _ = Matrix.trace ((J * A.conjTranspose * J) * (J * B * J)) := by rw [hJmul]
        _ = Matrix.trace ((-A.conjTranspose) * B) := by rw [hAH, hB]
        _ = -Matrix.trace (A.conjTranspose * B) := by rw [neg_mul, Matrix.trace_neg]
    have htr0 : Matrix.trace (A.conjTranspose * B) = 0 := by
      have h2 : (2 : Complex) * Matrix.trace (A.conjTranspose * B) = 0 := by
        calc (2 : Complex) * Matrix.trace (A.conjTranspose * B)
            = Matrix.trace (A.conjTranspose * B) + Matrix.trace (A.conjTranspose * B) := by ring
          _ = Matrix.trace (A.conjTranspose * B) + (-Matrix.trace (A.conjTranspose * B)) := by
              conv_lhs => rhs; rw [htr_eq]
          _ = 0 := add_neg_cancel _
      exact (mul_eq_zero.mp h2).resolve_left (by norm_num)
    have hinn_tr : innB A B = (Matrix.trace (A.conjTranspose * B)).re := by
      dsimp only [innB]
      rw [Matrix.trace]
      simp only [Matrix.diag_apply, Complex.re_sum]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl (fun j _ => ?_)
      rw [Matrix.mul_apply, Complex.re_sum]
      refine Finset.sum_congr rfl (fun i _ => ?_)
      simp [Matrix.conjTranspose_apply]
    rw [hinn_tr, htr0, Complex.zero_re]
  have hinn0 : forall I J_ax : Fin D, innB (L I J_ax) (Q I J_ax) = 0 :=
    fun I J_ax => horth (L I J_ax) (Q I J_ax) (hL_odd I J_ax) (hQ_even I J_ax)
  have hfrob_add : forall A B : Matrix (Sum (Fin k) (Fin k)) (Sum (Fin k) (Fin k)) Complex,
      frobB (A + B) = frobB A + 2 * innB A B + frobB B := by
    intro A B; dsimp only [frobB, innB]
    have hpt : forall i j,
        Complex.normSq ((A + B) i j) = Complex.normSq (A i j) + 2 * (star (A i j) * B i j).re + Complex.normSq (B i j) := by
      intro i j
      simp only [Matrix.add_apply, Complex.normSq_apply, Complex.add_re, Complex.add_im,
        Complex.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im]; ring
    simp_rw [hpt, Finset.sum_add_distrib, <- Finset.mul_sum]
  have hsplit_p : forall I J_ax : Fin D, commB (X0 I + Y I) (X0 J_ax + Y J_ax) = L I J_ax + Q I J_ax := by
    intro I J_ax; dsimp only [commB, L, Q]
    have h0 := hComm I J_ax
    have hexp : (X0 I + Y I) * (X0 J_ax + Y J_ax) - (X0 J_ax + Y J_ax) * (X0 I + Y I) =
        (X0 I * X0 J_ax - X0 J_ax * X0 I) +
        ((X0 I * Y J_ax - Y J_ax * X0 I) - (X0 J_ax * Y I - Y I * X0 J_ax)) +
        (Y I * Y J_ax - Y J_ax * Y I) := by simp only [Matrix.add_mul, Matrix.mul_add]; abel
    rw [hexp, h0, zero_add]
  have hsplit_m : forall I J_ax : Fin D, commB (X0 I - Y I) (X0 J_ax - Y J_ax) = -(L I J_ax) + Q I J_ax := by
    intro I J_ax; dsimp only [commB, L, Q]
    have h0 := hComm I J_ax
    have hexp : (X0 I - Y I) * (X0 J_ax - Y J_ax) - (X0 J_ax - Y J_ax) * (X0 I - Y I) =
        (X0 I * X0 J_ax - X0 J_ax * X0 I) -
        ((X0 I * Y J_ax - Y J_ax * X0 I) - (X0 J_ax * Y I - Y I * X0 J_ax)) +
        (Y I * Y J_ax - Y J_ax * Y I) := by simp only [Matrix.sub_mul, Matrix.mul_sub]; abel
    rw [hexp, h0, zero_sub]
  have hfrob_p : forall I J_ax : Fin D, frobB (commB (X0 I + Y I) (X0 J_ax + Y J_ax)) = frobB (L I J_ax) + frobB (Q I J_ax) := by
    intro I J_ax; rw [hsplit_p I J_ax, hfrob_add, hinn0 I J_ax]; ring
  have hfrob_sym : forall I J_ax : Fin D,
      frobB (commB (X0 I + Y I) (X0 J_ax + Y J_ax)) = frobB (commB (X0 I - Y I) (X0 J_ax - Y J_ax)) := by
    intro I J_ax
    rw [hfrob_p I J_ax, hsplit_m I J_ax, hfrob_add]
    have hneg_f : frobB (-(L I J_ax)) = frobB (L I J_ax) := by
      dsimp only [frobB]; simp [Matrix.neg_apply, Complex.normSq_neg]
    have hneg_inn : innB (-(L I J_ax)) (Q I J_ax) = 0 := by
      have h1 : J * (-(L I J_ax)) * J = -(-(L I J_ax)) := by
        rw [mul_neg, neg_mul, hL_odd I J_ax]
      exact horth (-(L I J_ax)) (Q I J_ax) h1 (hQ_even I J_ax)
    rw [hneg_f, hneg_inn]; ring
  exact And.intro hJ2 (And.intro hJH (And.intro hL_odd (And.intro hQ_even (And.intro hinn0 (And.intro hfrob_p hfrob_sym)))))

/-- **General Two-Cluster Z2-Graded Operator-Norm LP Bound (`-8(D-2)(u * rho)^2`) & Sharp Pauli Witness**:
1. With inter-cluster gap spread `0 < rMin <= rMax`, gap ratio `rho = rMax / rMin >= 1`,
   and dimensionless odd perturbation `u >= 0`, the exact Banach Lumer-Phillips curvature factor
   `(lam / N) rMin^2 (1 - 8 (D - 2) (u * rho)^2)` is strictly positive for all
   `u < 1 / (rho * sqrt(8 (D - 2)))`, whereas the unrescaled `rho = 1` criterion fails whenever `rho > 1`
   on `(1 / (rho * sqrt(8 (D - 2))), 1 / sqrt(8 (D - 2)))`;
2. Exact `SU(4)` (`k = 2`) odd-subspace Pauli saturation witness: for `D = 3` (`D - 2 = 1`),
   `X1 = (r/2) diag(1,1,-1,-1) in g_0`, `Y2 = u r lift(sigma_3) in g_1`, `Y3 = u r lift(sigma_2) in g_1`,
   `V2 = lift(-I_2) in g_1`, `V3 = lift(sigma_2) in g_1`, the exact Yang-Mills Hessian pairing
   `Re <u_sv, (Hess V)_2(V) v_sv>` equals `r^2 (1 - 8 u^2)` identically! -/
theorem general_two_cluster_lp_sharp_minus_eight
    (D : Nat) (hD : 3 <= D) (lam N rMin rMax u : Real)
    (hlam : 0 < lam) (hN : 0 < N) (hrMin : 0 < rMin) (hgap : rMin <= rMax) (hu : 0 <= u) :
    let rho := rMax / rMin
    let cD := (8 : Real) * ((D : Real) - 2)
    1 <= rho /\
    0 < cD /\
    (u < 1 / (rho * Real.sqrt cD) -> 0 < (lam / N) * rMin ^ 2 * (1 - cD * (u * rho) ^ 2)) /\
    (rMin < rMax -> Exists fun uBad : Real =>
      0 < uBad /\ uBad < 1 / Real.sqrt cD /\ (lam / N) * rMin ^ 2 * (1 - cD * (uBad * rho) ^ 2) < 0) /\
    (forall r uW : Real,
      let sig3 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j => if i = 0 /\ j = 0 then 1 else if i = 1 /\ j = 1 then -1 else 0)
      let sig2 : Matrix (Fin 2) (Fin 2) Complex :=
        Matrix.of (fun i j => if i = 0 /\ j = 1 then -Complex.I else if i = 1 /\ j = 0 then Complex.I else 0)
      let liftG1 : Matrix (Fin 2) (Fin 2) Complex ->
          Matrix (Sum (Fin 2) (Fin 2)) (Sum (Fin 2) (Fin 2)) Complex :=
        fun blkW => Matrix.fromBlocks 0 blkW blkW.conjTranspose 0
      let X1 : Matrix (Sum (Fin 2) (Fin 2)) (Sum (Fin 2) (Fin 2)) Complex :=
        Matrix.fromBlocks (HSMul.hSMul ((r / 2 : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) 0 0
          (HSMul.hSMul ((-(r / 2) : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex))
      let Y2 := liftG1 (HSMul.hSMul ((uW * r : Real) : Complex) sig3)
      let Y3 := liftG1 (HSMul.hSMul ((uW * r : Real) : Complex) sig2)
      let V2 := liftG1 (-(1 : Matrix (Fin 2) (Fin 2) Complex))
      let V3 := liftG1 sig2
      let hess2 :=
        (X1 * (X1 * V2 - V2 * X1) - (X1 * V2 - V2 * X1) * X1) +
        (Y3 * (Y3 * V2 - V2 * Y3) - (Y3 * V2 - V2 * Y3) * Y3) +
        (Y3 * (V3 * Y2 - Y2 * V3) - (V3 * Y2 - Y2 * V3) * Y3) +
        (V3 * (Y3 * Y2 - Y2 * Y3) - (Y3 * Y2 - Y2 * Y3) * V3)
      let uVec : Sum (Fin 2) (Fin 2) -> Complex := Sum.elim (fun i => if i = 0 then 1 else 0) 0
      let vVec := V2.conjTranspose.mulVec uVec
      (dotProduct (star uVec) (hess2.mulVec vVec)).re = r ^ 2 * (1 - 8 * uW ^ 2)) := by
  intro rho cD
  have hD_ge3 : (3 : Real) <= (D : Real) := by exact_mod_cast hD
  have hcD_pos : 0 < cD := by dsimp only [cD]; linarith
  have hrho_ge1 : 1 <= rho := by
    dsimp only [rho]
    exact (one_le_div hrMin).mpr hgap
  have hrho_pos : 0 < rho := lt_of_lt_of_le zero_lt_one hrho_ge1
  have hpos_lp : u < 1 / (rho * Real.sqrt cD) -> 0 < (lam / N) * rMin ^ 2 * (1 - cD * (u * rho) ^ 2) := by
    intro hlt
    have hden_pos : 0 < rho * Real.sqrt cD := mul_pos hrho_pos (Real.sqrt_pos.mpr hcD_pos)
    have hmul : u * (rho * Real.sqrt cD) < 1 := by
      have h1 := mul_lt_mul_of_pos_right hlt hden_pos
      rwa [one_div_mul_cancel hden_pos.ne'] at h1
    have hsq : (u * (rho * Real.sqrt cD)) ^ 2 < 1 := by
      have hnn : 0 <= u * (rho * Real.sqrt cD) := mul_nonneg hu hden_pos.le
      nlinarith
    have hrew : (u * (rho * Real.sqrt cD)) ^ 2 = cD * (u * rho) ^ 2 := by
      rw [mul_pow, mul_pow, Real.sq_sqrt hcD_pos.le]; ring
    rw [hrew] at hsq
    have hfac : 0 < 1 - cD * (u * rho) ^ 2 := by linarith
    positivity
  have hfail_rho : rMin < rMax -> Exists fun uBad : Real =>
      0 < uBad /\ uBad < 1 / Real.sqrt cD /\ (lam / N) * rMin ^ 2 * (1 - cD * (uBad * rho) ^ 2) < 0 := by
    intro hlt
    have hrho_gt1 : 1 < rho := (one_lt_div hrMin).mpr hlt
    set uBad : Real := (1 + rho) / (2 * rho * Real.sqrt cD)
    have huBad_pos : 0 < uBad := by dsimp only [uBad]; positivity
    have hrt_pos : 0 < Real.sqrt cD := Real.sqrt_pos.mpr hcD_pos
    have huBad_lt : uBad < 1 / Real.sqrt cD := by
      dsimp only [uBad]
      have h1 : (1 + rho) / (2 * rho * Real.sqrt cD) = ((1 + rho) / (2 * rho)) * (1 / Real.sqrt cD) := by
        field_simp [hrho_pos.ne', hrt_pos.ne']
      rw [h1]
      have hfrac : (1 + rho) / (2 * rho) < 1 := (div_lt_one (by linarith)).mpr (by linarith)
      nlinarith [div_pos one_pos hrt_pos]
    have hprod_gt1 : 1 < uBad * (rho * Real.sqrt cD) := by
      dsimp only [uBad]
      have hsimp : (1 + rho) / (2 * rho * Real.sqrt cD) * (rho * Real.sqrt cD) = (1 + rho) / 2 := by
        field_simp [hrho_pos.ne', hrt_pos.ne']
      rw [hsimp]; linarith
    have hsq_gt1 : 1 < cD * (uBad * rho) ^ 2 := by
      have hrew : (uBad * (rho * Real.sqrt cD)) ^ 2 = cD * (uBad * rho) ^ 2 := by
        rw [mul_pow, mul_pow, Real.sq_sqrt hcD_pos.le]; ring
      nlinarith
    refine Exists.intro uBad (And.intro huBad_pos (And.intro huBad_lt ?_))
    have hpref : 0 < (lam / N) * rMin ^ 2 := by positivity
    nlinarith
  refine And.intro hrho_ge1 (And.intro hcD_pos (And.intro hpos_lp (And.intro hfail_rho ?_)))
  intro r uW sig3 sig2 liftG1 X1 Y2 Y3 V2 V3 hess2 uVec vVec
  have hsig3H : sig3.conjTranspose = sig3 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [sig3]
  have hsig2H : sig2.conjTranspose = sig2 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [sig2]
  have hsig2_sq : sig2 * sig2 = 1 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [sig2, Matrix.mul_apply]
  have hanti : sig2 * sig3 = -(sig3 * sig2) := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [sig3, sig2, Matrix.mul_apply]
  have h3_comm : sig2 * (sig2 * sig3 - sig3 * sig2) - (sig2 * sig3 - sig3 * sig2) * sig2 =
      HSMul.hSMul (4 : Complex) sig3 := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [sig2, sig3, Matrix.mul_apply] <;>
      (ring_nf; simp [Complex.I_sq])
  have hX1_V2 : X1 * (X1 * V2 - V2 * X1) - (X1 * V2 - V2 * X1) * X1 =
      liftG1 (HSMul.hSMul (-(r ^ 2 : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) := by
    dsimp only [X1, V2, liftG1]
    have h1 : Matrix.fromBlocks (HSMul.hSMul ((r / 2 : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) 0 0
          (HSMul.hSMul ((-(r / 2) : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) *
        Matrix.fromBlocks 0 (-(1 : Matrix (Fin 2) (Fin 2) Complex)) (-(1 : Matrix (Fin 2) (Fin 2) Complex)).conjTranspose 0 -
        Matrix.fromBlocks 0 (-(1 : Matrix (Fin 2) (Fin 2) Complex)) (-(1 : Matrix (Fin 2) (Fin 2) Complex)).conjTranspose 0 *
        Matrix.fromBlocks (HSMul.hSMul ((r / 2 : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) 0 0
          (HSMul.hSMul ((-(r / 2) : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) =
        Matrix.fromBlocks 0 (HSMul.hSMul ((-(r : Real)) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex))
          (HSMul.hSMul ((r : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex)) 0 := by
      rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg,
        Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
      ext x y
      cases x with
      | inl i => cases y with
        | inl j => simp
        | inr j => fin_cases i <;> fin_cases j <;> simp <;> ring
      | inr i => cases y with
        | inl j => fin_cases i <;> fin_cases j <;> simp
        | inr j => simp
    rw [h1, Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg,
      Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
    ext x y
    cases x with
    | inl i => cases y with
      | inl j => simp
      | inr j => fin_cases i <;> fin_cases j <;> simp <;> ring
    | inr i => cases y with
      | inl j => fin_cases i <;> fin_cases j <;> simp <;> ring
      | inr j => simp
  have hY3_V2 : Y3 * (Y3 * V2 - V2 * Y3) - (Y3 * V2 - V2 * Y3) * Y3 = 0 := by
    have hcomm : Y3 * V2 = V2 * Y3 := by
      dsimp only [Y3, V2, liftG1]
      rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
      simp [hsig2H, Matrix.conjTranspose_smul]
    rw [hcomm, sub_self, mul_zero, zero_mul, sub_self]
  have hY2H : (HSMul.hSMul ((uW * r : Real) : Complex) sig3).conjTranspose =
      HSMul.hSMul ((uW * r : Real) : Complex) sig3 := by
    rw [Matrix.conjTranspose_smul, hsig3H, Complex.star_def, Complex.conj_ofReal]
  have hY3H : (HSMul.hSMul ((uW * r : Real) : Complex) sig2).conjTranspose =
      HSMul.hSMul ((uW * r : Real) : Complex) sig2 := by
    rw [Matrix.conjTranspose_smul, hsig2H, Complex.star_def, Complex.conj_ofReal]
  have hY3_V3 : Y3 * (V3 * Y2 - Y2 * V3) - (V3 * Y2 - Y2 * V3) * Y3 =
      liftG1 (HSMul.hSMul ((4 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3) := by
    dsimp only [Y2, Y3, V3, liftG1]
    rw [hY2H, hY3H, hsig2H]
    have hmid :
        Matrix.fromBlocks 0 sig2 sig2 0 * Matrix.fromBlocks 0 (HSMul.hSMul ((uW * r : Real) : Complex) sig3)
          (HSMul.hSMul ((uW * r : Real) : Complex) sig3) 0 -
        Matrix.fromBlocks 0 (HSMul.hSMul ((uW * r : Real) : Complex) sig3)
          (HSMul.hSMul ((uW * r : Real) : Complex) sig3) 0 * Matrix.fromBlocks 0 sig2 sig2 0 =
        Matrix.fromBlocks
          (sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 - HSMul.hSMul ((uW * r : Real) : Complex) sig3 * sig2)
          0 0
          (sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 - HSMul.hSMul ((uW * r : Real) : Complex) sig3 * sig2) := by
      rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg, Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
      simp [sub_eq_add_neg]
    rw [hmid, Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg, Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
    have hinner :
        HSMul.hSMul ((uW * r : Real) : Complex) sig2 *
            (sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
             HSMul.hSMul ((uW * r : Real) : Complex) sig3 * sig2) +
          -((sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
            HSMul.hSMul ((uW * r : Real) : Complex) sig3 * sig2) *
            HSMul.hSMul ((uW * r : Real) : Complex) sig2) =
          HSMul.hSMul ((4 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3 := by
      rw [<- sub_eq_add_neg]
      calc
        HSMul.hSMul ((uW * r : Real) : Complex) sig2 *
            (sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
             HSMul.hSMul ((uW * r : Real) : Complex) sig3 * sig2) -
          (sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
           HSMul.hSMul ((uW * r : Real) : Complex) sig3 * sig2) *
            HSMul.hSMul ((uW * r : Real) : Complex) sig2
          = HSMul.hSMul (((uW * r : Real) : Complex) * ((uW * r : Real) : Complex))
              (sig2 * (sig2 * sig3 - sig3 * sig2) - (sig2 * sig3 - sig3 * sig2) * sig2) := by
              ext i j; simp [Matrix.mul_apply, Fin.sum_univ_two]; ring
        _ = HSMul.hSMul ((4 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3 := by
              rw [h3_comm]; ext i j; simp; ring
    simp only [mul_zero, zero_mul, add_zero, zero_add, neg_zero,
      Matrix.conjTranspose_smul, hsig3H, Complex.star_def, Complex.conj_ofReal, hinner]
  have hV3_Y3 : V3 * (Y3 * Y2 - Y2 * Y3) - (Y3 * Y2 - Y2 * Y3) * V3 =
      liftG1 (HSMul.hSMul ((4 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3) := by
    dsimp only [Y2, Y3, V3, liftG1]
    rw [hY2H, hY3H, hsig2H]
    have hmid :
        Matrix.fromBlocks 0 (HSMul.hSMul ((uW * r : Real) : Complex) sig2)
          (HSMul.hSMul ((uW * r : Real) : Complex) sig2) 0 *
        Matrix.fromBlocks 0 (HSMul.hSMul ((uW * r : Real) : Complex) sig3)
          (HSMul.hSMul ((uW * r : Real) : Complex) sig3) 0 -
        Matrix.fromBlocks 0 (HSMul.hSMul ((uW * r : Real) : Complex) sig3)
          (HSMul.hSMul ((uW * r : Real) : Complex) sig3) 0 *
        Matrix.fromBlocks 0 (HSMul.hSMul ((uW * r : Real) : Complex) sig2)
          (HSMul.hSMul ((uW * r : Real) : Complex) sig2) 0 =
        Matrix.fromBlocks
          (HSMul.hSMul ((uW * r : Real) : Complex) sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
           HSMul.hSMul ((uW * r : Real) : Complex) sig3 * HSMul.hSMul ((uW * r : Real) : Complex) sig2)
          0 0
          (HSMul.hSMul ((uW * r : Real) : Complex) sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
           HSMul.hSMul ((uW * r : Real) : Complex) sig3 * HSMul.hSMul ((uW * r : Real) : Complex) sig2) := by
      rw [Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg, Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
      simp [sub_eq_add_neg]
    rw [hmid, Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply, sub_eq_add_neg, Matrix.fromBlocks_neg, Matrix.fromBlocks_add]
    have hinner :
        sig2 * (HSMul.hSMul ((uW * r : Real) : Complex) sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
                HSMul.hSMul ((uW * r : Real) : Complex) sig3 * HSMul.hSMul ((uW * r : Real) : Complex) sig2) +
          -((HSMul.hSMul ((uW * r : Real) : Complex) sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
            HSMul.hSMul ((uW * r : Real) : Complex) sig3 * HSMul.hSMul ((uW * r : Real) : Complex) sig2) * sig2) =
          HSMul.hSMul ((4 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3 := by
      rw [<- sub_eq_add_neg]
      calc
        sig2 * (HSMul.hSMul ((uW * r : Real) : Complex) sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
                HSMul.hSMul ((uW * r : Real) : Complex) sig3 * HSMul.hSMul ((uW * r : Real) : Complex) sig2) -
          (HSMul.hSMul ((uW * r : Real) : Complex) sig2 * HSMul.hSMul ((uW * r : Real) : Complex) sig3 -
           HSMul.hSMul ((uW * r : Real) : Complex) sig3 * HSMul.hSMul ((uW * r : Real) : Complex) sig2) * sig2
          = HSMul.hSMul (((uW * r : Real) : Complex) * ((uW * r : Real) : Complex))
              (sig2 * (sig2 * sig3 - sig3 * sig2) - (sig2 * sig3 - sig3 * sig2) * sig2) := by
              ext i j; simp [Matrix.mul_apply, Fin.sum_univ_two]; ring
        _ = HSMul.hSMul ((4 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3 := by
              rw [h3_comm]; ext i j; simp; ring
    simp only [mul_zero, zero_mul, add_zero, zero_add, neg_zero,
      Matrix.conjTranspose_smul, hsig3H, Complex.star_def, Complex.conj_ofReal, hinner]
  have hhess_eq : hess2 = liftG1 (HSMul.hSMul (-(r ^ 2 : Real) : Complex) (1 : Matrix (Fin 2) (Fin 2) Complex) +
      HSMul.hSMul ((8 * uW ^ 2 * r ^ 2 : Real) : Complex) sig3) := by
    dsimp only [hess2]
    rw [hX1_V2, hY3_V2, hY3_V3, hV3_Y3, add_zero]
    dsimp only [liftG1]
    rw [Matrix.fromBlocks_add, Matrix.fromBlocks_add]
    ext x y
    cases x with
    | inl i => cases y with
      | inl j => simp
      | inr j => simp [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, hsig3H]; ring
    | inr i => cases y with
      | inl j => simp [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, hsig3H]; ring
      | inr j => simp
  have hv_eq : vVec = Sum.elim (0 : Fin 2 -> Complex) (fun i : Fin 2 => if i = 0 then (-1 : Complex) else 0) := by
    dsimp only [vVec, V2, liftG1, uVec]
    rw [Matrix.fromBlocks_conjTranspose, Matrix.fromBlocks_mulVec]
    ext x; cases x with
    | inl i => simp
    | inr i => fin_cases i <;> simp [Matrix.mulVec, dotProduct]
  rw [hhess_eq, hv_eq]
  dsimp only [liftG1, uVec]
  rw [Matrix.fromBlocks_mulVec]
  simp [sig3, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
  simp only [<- Complex.ofReal_pow, Complex.ofReal_re, Complex.ofReal_im]
  ring

/-- **Single-Probe (`N_2 = 1`) 1D LP Exact Factorization & Sharp `-9/2` Witness**:
1. For any `a2, b2 : Real` with `a2^2 + b2^2 = 1`, define the `2 x 2` Gram block
   `M(b2) = [[4 b2^2, -2 a2 b2], [-2 a2 b2, 1]]` and scalar `S = 4 b2^2 + 9/2`.
   Then `det(S^2 I_2 - 16 M(b2)) = (1/16) (8 b2^2 - 3)^2 (64 b2^4 + 80 b2^2 + 153) >= 0`
   and `tr(S^2 I_2 - 16 M(b2)) > 0` for all `a2^2 + b2^2 = 1`, certifying `S^2 I_2 - 16 M(b2) >= 0`;
2. Equality `det = 0` holds iff `b2^2 = 3/8`;
3. Explicit rank-1 single-probe (`2 x 2` / `N = 2` embedding) saturation witness:
   with `w1 = -sqrt(5/8) - i sqrt(3/8)`, `w2 = sqrt(5/8) - i sqrt(3/8)`, `z1 = 1`,
   `z2 = 1/4 - i sqrt(15)/4`, the lifted probe matrices `Y1, Y2, V1, V2` have `|w1| = |w2| = |z1| = |z2| = 1`
   and exact Hessian pairing `Re <z1, (Hess V)_1(V)_{01}> = -9/2`. -/
theorem single_probe_lp_1d_exact_factorization (a2 b2 : Real) (hunit : a2 ^ 2 + b2 ^ 2 = 1) :
    let matG : Matrix (Fin 2) (Fin 2) Real :=
      Matrix.of (fun i j =>
        if i = 0 /\ j = 0 then 4 * b2 ^ 2
        else if i = 1 /\ j = 1 then 1
        else -(2 * a2 * b2))
    let S := 4 * b2 ^ 2 + (9 / 2 : Real)
    let matD : Matrix (Fin 2) (Fin 2) Real :=
      HSMul.hSMul (S ^ 2) (1 : Matrix (Fin 2) (Fin 2) Real) - HSMul.hSMul (16 : Real) matG
    Matrix.det matD = (1 / 16 : Real) * (8 * b2 ^ 2 - 3) ^ 2 * (64 * b2 ^ 4 + 80 * b2 ^ 2 + 153) /\
    0 <= Matrix.det matD /\
    0 < Matrix.trace matD /\
    (Matrix.det matD = 0 <-> b2 ^ 2 = 3 / 8) /\
    (let aStar := Real.sqrt (5 / 8 : Real)
     let bStar := Real.sqrt (3 / 8 : Real)
     let w1 : Complex := Complex.mk (-aStar) (-bStar)
     let w2 : Complex := Complex.mk aStar (-bStar)
     let z1 : Complex := 1
     let z2 : Complex := Complex.mk (1 / 4 : Real) (-(Real.sqrt 15 / 4))
     let liftP : Complex -> Matrix (Fin 2) (Fin 2) Complex := fun w =>
       Matrix.of (fun i j => if i = 0 /\ j = 1 then w else if i = 1 /\ j = 0 then star w else 0)
     let Y1 := liftP w1
     let Y2 := liftP w2
     let V1 := liftP z1
     let V2 := liftP z2
     let hess1 :=
       (Y2 * (Y2 * V1 - V1 * Y2) - (Y2 * V1 - V1 * Y2) * Y2) +
       (Y2 * (V2 * Y1 - Y1 * V2) - (V2 * Y1 - Y1 * V2) * Y2) +
       (V2 * (Y2 * Y1 - Y1 * Y2) - (Y2 * Y1 - Y1 * Y2) * V2)
     Complex.normSq w1 = 1 /\
     Complex.normSq w2 = 1 /\
     Complex.normSq z1 = 1 /\
     Complex.normSq z2 = 1 /\
     (star z1 * hess1 0 1).re = -(9 / 2 : Real)) := by
  intro matG S matD
  have hdet : Matrix.det matD =
      (1 / 16 : Real) * (8 * b2 ^ 2 - 3) ^ 2 * (64 * b2 ^ 4 + 80 * b2 ^ 2 + 153) := by
    rw [Matrix.det_fin_two]
    simp only [matD, matG, S, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq,
      Matrix.of_apply, smul_eq_mul, ite_true, ite_false, show Ne (0 : Fin 2) 1 by decide,
      show Ne (1 : Fin 2) 0 by decide, and_true, and_false]
    have ha2 : a2 ^ 2 = 1 - b2 ^ 2 := by linarith
    calc
      ((4 * b2 ^ 2 + 9 / 2) ^ 2 * 1 - 16 * (4 * b2 ^ 2)) *
          ((4 * b2 ^ 2 + 9 / 2) ^ 2 * 1 - 16 * 1) -
        ((4 * b2 ^ 2 + 9 / 2) ^ 2 * 0 - 16 * -(2 * a2 * b2)) *
          ((4 * b2 ^ 2 + 9 / 2) ^ 2 * 0 - 16 * -(2 * a2 * b2))
        = ((4 * b2 ^ 2 + 9 / 2) ^ 2 - 64 * b2 ^ 2) * ((4 * b2 ^ 2 + 9 / 2) ^ 2 - 16) -
          1024 * a2 ^ 2 * b2 ^ 2 := by ring
      _ = ((4 * b2 ^ 2 + 9 / 2) ^ 2 - 64 * b2 ^ 2) * ((4 * b2 ^ 2 + 9 / 2) ^ 2 - 16) -
          1024 * (1 - b2 ^ 2) * b2 ^ 2 := by rw [ha2]
      _ = (1 / 16 : Real) * (8 * b2 ^ 2 - 3) ^ 2 * (64 * b2 ^ 4 + 80 * b2 ^ 2 + 153) := by ring
  have hfac_pos : 0 < 64 * b2 ^ 4 + 80 * b2 ^ 2 + 153 := by positivity
  have hdet_nn : 0 <= Matrix.det matD := by rw [hdet]; positivity
  have htr_pos : 0 < Matrix.trace matD := by
    rw [Matrix.trace_fin_two]
    simp only [matD, matG, S, Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, Matrix.of_apply,
      smul_eq_mul, ite_true, ite_false, show Ne (1 : Fin 2) 0 by decide, and_self]
    nlinarith [sq_nonneg b2, sq_nonneg (b2 ^ 2)]
  have hdet_zero : Matrix.det matD = 0 <-> b2 ^ 2 = 3 / 8 := by
    rw [hdet]
    constructor
    { intro h
      have hsq : (8 * b2 ^ 2 - 3) ^ 2 = 0 := by nlinarith [hfac_pos]
      have h0 := sq_eq_zero_iff.mp hsq
      linarith }
    { intro hb; rw [hb]; norm_num }
  refine And.intro hdet (And.intro hdet_nn (And.intro htr_pos (And.intro hdet_zero ?_)))
  intro aStar bStar w1 w2 z1 z2 liftP Y1 Y2 V1 V2 hess1
  have ha2 : aStar ^ 2 = 5 / 8 := Real.sq_sqrt (by norm_num)
  have hb2 : bStar ^ 2 = 3 / 8 := Real.sq_sqrt (by norm_num)
  have hs15 : Real.sqrt 15 ^ 2 = 15 := Real.sq_sqrt (by norm_num)
  have hab_s15 : 4 * (aStar * bStar) = Real.sqrt 15 / 2 := by
    have hnn1 : 0 <= 4 * (aStar * bStar) := by positivity
    have hnn2 : 0 <= Real.sqrt 15 / 2 := by positivity
    have hsq : (4 * (aStar * bStar)) ^ 2 = (Real.sqrt 15 / 2) ^ 2 := by
      rw [mul_pow, mul_pow, div_pow, ha2, hb2, hs15]; norm_num
    nlinarith
  have hnw1 : Complex.normSq w1 = 1 := by
    dsimp only [w1]; rw [Complex.normSq_mk]; nlinarith [ha2, hb2]
  have hnw2 : Complex.normSq w2 = 1 := by
    dsimp only [w2]; rw [Complex.normSq_mk]; nlinarith [ha2, hb2]
  have hnz1 : Complex.normSq z1 = 1 := by simp [z1]
  have hnz2 : Complex.normSq z2 = 1 := by
    dsimp only [z2]; rw [Complex.normSq_mk]; nlinarith [hs15]
  have hpair : (star z1 * hess1 0 1).re = -(9 / 2 : Real) := by
    have hab15 : aStar * bStar * Real.sqrt 15 = 15 / 8 := by
      have h1 := congrArg (fun x : Real => x * Real.sqrt 15) hab_s15
      nlinarith [hs15]
    simp only [z1, star_one, one_mul, hess1, Y1, Y2, V1, V2, liftP,
      Matrix.add_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.of_apply,
      Fin.sum_univ_two, Fin.isValue, show Ne (0 : Fin 2) 1 by decide,
      show Ne (1 : Fin 2) 0 by decide, ite_true, ite_false, and_true, true_and, and_false, false_and,
      mul_zero, zero_mul, add_zero, zero_add, sub_zero]
    simp only [w1, w2, z2, Complex.star_def, Complex.add_re, Complex.sub_re, Complex.sub_im,
      Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im, Complex.one_re, Complex.one_im]
    nlinarith [ha2, hb2, hs15, hab_s15, hab15]
  exact And.intro hnw1 (And.intro hnw2 (And.intro hnz1 (And.intro hnz2 hpair)))

/-- **Radon-Nikodym Exit Threshold Scaling (`r_NG^op ~ N^(1/3)` vs `r_NG^Frob ~ N^(2/3)`) & Single-Probe vs Equal-Split**:
Exact scaling identities and limits:
1. Operator-norm Gordon/Chevet radius scales as `r_NG^op(N) = uCrit^(-2/3) r_diss(N)`, keeping
   `r_NG^op / r_diss` constant (`O(1)`), whereas Frobenius radius scales as `O(N^(2/3))` with
   `r_NG^Frob / r_NG^op ~ N^(1/3) -> inf`;
2. Exact free-Gaussian quartic expectation `E_free[V_4](N1, N2, r) = 7 N1 N2 (N1 + N2) / r^2`
   gives `(7/4) N^3 / r^2` for equal split `(N/2, N/2)` vs `7 N (N - 1) / r^2` for single probe
   `(N - 1, 1)`, with ratio `N^2 / (4 (N - 1)) -> inf`;
3. Solving the 6th-power Radon-Nikodym exit balance `r_RN(N1, N2) = (N1 N2 (N1 + N2))^(1/6)`:
   single probe obeys `r_RN(N - 1, 1) / r_diss(N) -> 1` (`r >> r_diss`), whereas equal split obeys
   `r_RN(N/2, N/2) / r_diss(N) = (1/4)^(1/6) N^(1/6) -> inf` (`r >> N^(1/6) r_diss`). -/
theorem radon_nikodym_exit_threshold_single_vs_equal_split
    (uCrit : Real) (hu : 0 < uCrit) :
    let rOp : Nat -> Real := fun N => (Real.sqrt (2 * (N : Real)) / (Real.sqrt 2 * uCrit)) ^ (2 / 3 : Real)
    let rFrob : Nat -> Real := fun N => (((N : Real) / 2) / (Real.sqrt 2 * uCrit)) ^ (2 / 3 : Real)
    let rDiss : Nat -> Real := fun N => (N : Real) ^ (1 / 3 : Real)
    let eFreeV4 : Real -> Real -> Real -> Real := fun N1 N2 r => 7 * N1 * N2 * (N1 + N2) / r ^ 2
    let rRNProbe : Nat -> Real := fun N => (((N : Real) - 1) * 1 * (N : Real)) ^ (1 / 6 : Real)
    let rRNEqual : Nat -> Real := fun N => (((N : Real) / 2) * ((N : Real) / 2) * (N : Real)) ^ (1 / 6 : Real)
    (forall N : Nat, 1 <= N -> rOp N = uCrit ^ (-(2 / 3 : Real)) * rDiss N) /\
    (forall N : Nat, 1 <= N -> rFrob N = (2 * Real.sqrt 2 * uCrit) ^ (-(2 / 3 : Real)) * (N : Real) ^ (2 / 3 : Real)) /\
    Tendsto (fun N : Nat => rFrob N / rOp N) atTop atTop /\
    (forall N : Nat, forall r : Real,
      eFreeV4 ((N : Real) / 2) ((N : Real) / 2) r = (7 / 4 : Real) * (N : Real) ^ 3 / r ^ 2 /\
      eFreeV4 ((N : Real) - 1) 1 r = 7 * (N : Real) * ((N : Real) - 1) / r ^ 2) /\
    (forall r : Real, 0 < r ->
      Tendsto (fun N : Nat => eFreeV4 ((N : Real) / 2) ((N : Real) / 2) r / eFreeV4 ((N : Real) - 1) 1 r) atTop atTop) /\
    Tendsto (fun N : Nat => rRNProbe N / rDiss N) atTop (nhds 1) /\
    (forall N : Nat, 1 <= N -> rRNEqual N / rDiss N = (1 / 4 : Real) ^ (1 / 6 : Real) * (N : Real) ^ (1 / 6 : Real)) /\
    Tendsto (fun N : Nat => rRNEqual N / rDiss N) atTop atTop := by
  intro rOp rFrob rDiss eFreeV4 rRNProbe rRNEqual
  have hrt2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hOp_eq : forall N : Nat, 1 <= N -> rOp N = uCrit ^ (-(2 / 3 : Real)) * rDiss N := by
    intro N hN
    have hNp : (0 : Real) < (N : Real) := by exact_mod_cast hN
    dsimp only [rOp, rDiss]
    rw [Real.sqrt_mul (by norm_num : (0 : Real) <= 2)]
    have hfrac : Real.sqrt 2 * Real.sqrt (N : Real) / (Real.sqrt 2 * uCrit) =
        Inv.inv uCrit * Real.sqrt (N : Real) := by field_simp [hrt2.ne', hu.ne']
    rw [hfrac, Real.mul_rpow (inv_pos.mpr hu).le (Real.sqrt_nonneg _), Real.inv_rpow hu.le,
      <- Real.rpow_neg hu.le, Real.sqrt_eq_rpow, <- Real.rpow_mul hNp.le]
    norm_num
  have hFr_eq : forall N : Nat, 1 <= N ->
      rFrob N = (2 * Real.sqrt 2 * uCrit) ^ (-(2 / 3 : Real)) * (N : Real) ^ (2 / 3 : Real) := by
    intro N hN
    have hNp : (0 : Real) < (N : Real) := by exact_mod_cast hN
    have hcpos : 0 < 2 * Real.sqrt 2 * uCrit := by positivity
    dsimp only [rFrob]
    have hfrac : (N : Real) / 2 / (Real.sqrt 2 * uCrit) = Inv.inv (2 * Real.sqrt 2 * uCrit) * (N : Real) := by
      field_simp [hrt2.ne', hu.ne']
    rw [hfrac, Real.mul_rpow (inv_pos.mpr hcpos).le hNp.le, Real.inv_rpow hcpos.le, <- Real.rpow_neg hcpos.le]
  have hratio_top : Tendsto (fun N : Nat => rFrob N / rOp N) atTop atTop := by
    have hc_pos : 0 < (2 * Real.sqrt 2 * uCrit) ^ (-(2 / 3 : Real)) / uCrit ^ (-(2 / 3 : Real)) := by
      have h1 := Real.rpow_pos_of_pos (by positivity : 0 < 2 * Real.sqrt 2 * uCrit) (-(2 / 3 : Real))
      have h2 := Real.rpow_pos_of_pos hu (-(2 / 3 : Real))
      positivity
    have hN13 : Tendsto (fun N : Nat => (N : Real) ^ (1 / 3 : Real)) atTop atTop :=
      (tendsto_rpow_atTop (by norm_num : (0 : Real) < 1 / 3)).comp tendsto_natCast_atTop_atTop
    refine (Tendsto.const_mul_atTop hc_pos hN13).congr' ?_
    filter_upwards [eventually_ge_atTop 1] with N hN
    have hNp : (0 : Real) < (N : Real) := by exact_mod_cast hN
    rw [hOp_eq N hN, hFr_eq N hN]
    dsimp only [rDiss]
    have hsplit : (N : Real) ^ (2 / 3 : Real) = (N : Real) ^ (1 / 3 : Real) * (N : Real) ^ (1 / 3 : Real) := by
      rw [<- Real.rpow_add hNp]; norm_num
    rw [hsplit]
    have hN13ne : Ne ((N : Real) ^ (1 / 3 : Real)) 0 := (Real.rpow_pos_of_pos hNp _).ne'
    have hune : Ne (uCrit ^ (-(2 / 3 : Real))) 0 := (Real.rpow_pos_of_pos hu _).ne'
    field_simp [hN13ne, hune]
  have heFree_id : forall N : Nat, forall r : Real,
      eFreeV4 ((N : Real) / 2) ((N : Real) / 2) r = (7 / 4 : Real) * (N : Real) ^ 3 / r ^ 2 /\
      eFreeV4 ((N : Real) - 1) 1 r = 7 * (N : Real) * ((N : Real) - 1) / r ^ 2 := by
    intro N r; dsimp only [eFreeV4]; constructor <;> ring
  have heFree_ratio : forall r : Real, 0 < r ->
      Tendsto (fun N : Nat => eFreeV4 ((N : Real) / 2) ((N : Real) / 2) r / eFreeV4 ((N : Real) - 1) 1 r) atTop atTop := by
    intro r hr
    have hlin : Tendsto (fun N : Nat => (1 / 4 : Real) * (N : Real)) atTop atTop :=
      Tendsto.const_mul_atTop (by norm_num : (0 : Real) < 1 / 4) tendsto_natCast_atTop_atTop
    refine tendsto_atTop_mono' atTop ?_ hlin
    filter_upwards [eventually_ge_atTop 2] with N hN
    have hN2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNp : (0 : Real) < (N : Real) := by linarith
    have hNm1 : (0 : Real) < (N : Real) - 1 := by linarith
    rw [(heFree_id N r).1, (heFree_id N r).2]
    have hr2 : Ne (r ^ 2) 0 := (sq_pos_of_pos hr).ne'
    have heq : (7 / 4 : Real) * (N : Real) ^ 3 / r ^ 2 / (7 * (N : Real) * ((N : Real) - 1) / r ^ 2) =
        (N : Real) ^ 2 / (4 * ((N : Real) - 1)) := by
      field_simp [hr2, hNp.ne', hNm1.ne']
    rw [heq]
    refine le_div_of_mul_le_pos (by linarith) (by nlinarith)
  have hprobe_lim : Tendsto (fun N : Nat => rRNProbe N / rDiss N) atTop (nhds 1) := by
    have hinv : Tendsto (fun N : Nat => 1 - Inv.inv (N : Real)) atTop (nhds 1) := by
      simpa using (tendsto_const_nhds (x := (1 : Real))).sub (tendsto_inv_atTop_zero.comp tendsto_natCast_atTop_atTop)
    have hrpow : Tendsto (fun N : Nat => (1 - Inv.inv (N : Real)) ^ (1 / 6 : Real)) atTop (nhds ((1 : Real) ^ (1 / 6 : Real))) :=
      (Real.continuousAt_rpow_const (x := (1 : Real)) (q := (1 / 6 : Real)) (Or.inl one_ne_zero)).tendsto.comp hinv
    rw [Real.one_rpow] at hrpow
    refine hrpow.congr' ?_
    filter_upwards [eventually_ge_atTop 2] with N hN
    have hN2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNp : (0 : Real) < (N : Real) := by linarith
    have hNm1 : (0 : Real) < (N : Real) - 1 := by linarith
    dsimp only [rRNProbe, rDiss]
    have hN2eq : (N : Real) ^ (1 / 3 : Real) = ((N : Real) ^ 2) ^ (1 / 6 : Real) := by
      rw [<- Real.rpow_natCast (N : Real) 2, <- Real.rpow_mul hNp.le]; norm_num
    rw [hN2eq, <- Real.div_rpow (by positivity) (by positivity)]
    congr 1
    field_simp [hNp.ne']
  have hequal_eq : forall N : Nat, 1 <= N ->
      rRNEqual N / rDiss N = (1 / 4 : Real) ^ (1 / 6 : Real) * (N : Real) ^ (1 / 6 : Real) := by
    intro N hN
    have hNp : (0 : Real) < (N : Real) := by exact_mod_cast hN
    dsimp only [rRNEqual, rDiss]
    have hmul : ((N : Real) / 2) * ((N : Real) / 2) * (N : Real) = (1 / 4 : Real) * (N : Real) ^ 3 := by ring
    rw [hmul, Real.mul_rpow (by norm_num) (by positivity), <- Real.rpow_natCast (N : Real) 3,
      <- Real.rpow_mul hNp.le]
    have hhalf : (N : Real) ^ (((3 : Nat) : Real) * (1 / 6 : Real)) =
        (N : Real) ^ (1 / 6 : Real) * (N : Real) ^ (1 / 3 : Real) := by
      rw [<- Real.rpow_add hNp]; norm_num
    rw [hhalf]
    have hN13ne : Ne ((N : Real) ^ (1 / 3 : Real)) 0 := (Real.rpow_pos_of_pos hNp _).ne'
    field_simp [hN13ne]
  have hequal_top : Tendsto (fun N : Nat => rRNEqual N / rDiss N) atTop atTop := by
    have hN16 : Tendsto (fun N : Nat => (N : Real) ^ (1 / 6 : Real)) atTop atTop :=
      (tendsto_rpow_atTop (by norm_num : (0 : Real) < 1 / 6)).comp tendsto_natCast_atTop_atTop
    have hc4 : 0 < (1 / 4 : Real) ^ (1 / 6 : Real) := Real.rpow_pos_of_pos (by norm_num) _
    refine (Tendsto.const_mul_atTop hc4 hN16).congr' ?_
    filter_upwards [eventually_ge_atTop 1] with N hN
    exact (hequal_eq N hN).symm
  exact And.intro hOp_eq (And.intro hFr_eq (And.intro hratio_top
    (And.intro heFree_id (And.intro heFree_ratio (And.intro hprobe_lim (And.intro hequal_eq hequal_top))))))

/-- **Exact Non-Gaussian Quartic-YM Completion-of-Squares & Optimal Young Family**:
For any commuting separated-cluster background `X0` and perturbation `Y`:
`V_YM(X0 + Y) = V2 + V3 + V4`, `0 <= V2`, `0 <= V4`, `|V3| <= 2 sqrt(V2 V4)`,
and `|V3| <= eta V2 + (1 / eta) V4` for all `eta > 0`. -/
theorem ym_nongaussian_completion_of_squares_and_young_bound {n D : Nat}
    (g : Real) (_hg : 0 < g)
    (X0 Y : Fin D -> Matrix (Fin n) (Fin n) Complex)
    (hComm : forall I J : Fin D, ymComm (X0 I) (X0 J) = 0) :
    let L : Fin D -> Fin D -> Matrix (Fin n) (Fin n) Complex :=
      fun I J => ymComm (X0 I) (Y J) - ymComm (X0 J) (Y I)
    let Q : Fin D -> Fin D -> Matrix (Fin n) (Fin n) Complex :=
      fun I J => ymComm (Y I) (Y J)
    let Vtot : Real := (g ^ 2 / 4) * Finset.sum Finset.univ (fun I => Finset.sum Finset.univ (fun J => ymFrobSq (ymComm (X0 I + Y I) (X0 J + Y J))))
    let V2 : Real := (g ^ 2 / 4) * Finset.sum Finset.univ (fun I => Finset.sum Finset.univ (fun J => ymFrobSq (L I J)))
    let V3 : Real := (g ^ 2 / 2) * Finset.sum Finset.univ (fun I => Finset.sum Finset.univ (fun J => ymInnerRe (L I J) (Q I J)))
    let V4 : Real := (g ^ 2 / 4) * Finset.sum Finset.univ (fun I => Finset.sum Finset.univ (fun J => ymFrobSq (Q I J)))
    Vtot = V2 + V3 + V4 /\
    0 <= V2 /\ 0 <= V4 /\ 0 <= Vtot /\
    abs V3 <= 2 * Real.sqrt (V2 * V4) /\
    (forall eta : Real, 0 < eta -> abs V3 <= eta * V2 + (1 / eta) * V4) := by
  intro L Q Vtot V2 V3 V4
  have hcomm_split : forall I J : Fin D, ymComm (X0 I + Y I) (X0 J + Y J) = L I J + Q I J := by
    intro I J
    have h0 := hComm I J
    simp only [ymComm] at h0
    simp only [L, Q, ymComm]
    have hexp : (X0 I + Y I) * (X0 J + Y J) - (X0 J + Y J) * (X0 I + Y I) =
        (X0 I * X0 J - X0 J * X0 I) +
        ((X0 I * Y J - Y J * X0 I) - (X0 J * Y I - Y I * X0 J)) +
        (Y I * Y J - Y J * Y I) := by simp only [Matrix.add_mul, Matrix.mul_add]; abel
    rw [hexp, h0, zero_add]
  have hdecomp : Vtot = V2 + V3 + V4 := by
    simp only [Vtot, V2, V3, V4]
    have hterm : forall I J : Fin D,
        ymFrobSq (ymComm (X0 I + Y I) (X0 J + Y J)) = ymFrobSq (L I J) + 2 * ymInnerRe (L I J) (Q I J) + ymFrobSq (Q I J) :=
      fun I J => by rw [hcomm_split I J, ymFrobSq_add]
    simp_rw [hterm, Finset.sum_add_distrib, <- Finset.mul_sum]; ring
  have hV2_nn : 0 <= V2 := mul_nonneg (by positivity) (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => ymFrobSq_nonneg _)))
  have hV4_nn : 0 <= V4 := mul_nonneg (by positivity) (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => ymFrobSq_nonneg _)))
  have hVtot_nn : 0 <= Vtot := mul_nonneg (by positivity) (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => ymFrobSq_nonneg _)))
  have hV3_sq : V3 ^ 2 <= 4 * (V2 * V4) := by
    simp only [V2, V3, V4]
    have hcs := ymInnerRe_sq_le L Q
    have hmul := mul_le_mul_of_nonneg_left hcs (by positivity : (0 : Real) <= g ^ 4 / 4)
    linarith [hmul]
  have hcs_abs : abs V3 <= 2 * Real.sqrt (V2 * V4) := by
    have hsq_rhs : (2 * Real.sqrt (V2 * V4)) ^ 2 = 4 * (V2 * V4) := by
      rw [mul_pow, Real.sq_sqrt (mul_nonneg hV2_nn hV4_nn)]; ring
    have hsq_le : abs V3 ^ 2 <= (2 * Real.sqrt (V2 * V4)) ^ 2 := by rw [sq_abs, hsq_rhs]; exact hV3_sq
    nlinarith [abs_nonneg V3, Real.sqrt_nonneg (V2 * V4), hsq_le]
  refine And.intro hdecomp (And.intro hV2_nn (And.intro hV4_nn (And.intro hVtot_nn (And.intro hcs_abs ?_))))
  intro eta heta
  have hsq : 0 <= (Real.sqrt eta * Real.sqrt V2 - (1 / Real.sqrt eta) * Real.sqrt V4) ^ 2 := sq_nonneg _
  have hrt_eta : Real.sqrt eta ^ 2 = eta := Real.sq_sqrt heta.le
  have hrt_V2 : Real.sqrt V2 ^ 2 = V2 := Real.sq_sqrt hV2_nn
  have hrt_V4 : Real.sqrt V4 ^ 2 = V4 := Real.sq_sqrt hV4_nn
  have hrt_prod : Real.sqrt V2 * Real.sqrt V4 = Real.sqrt (V2 * V4) := (Real.sqrt_mul hV2_nn V4).symm
  have hrt_ne : Ne (Real.sqrt eta) 0 := (Real.sqrt_pos.mpr heta).ne'
  have hcancel : Real.sqrt eta * Real.sqrt V2 * ((1 / Real.sqrt eta) * Real.sqrt V4) = Real.sqrt (V2 * V4) := by
    rw [<- hrt_prod]; field_simp [hrt_ne]
  have hquad : (Real.sqrt eta * Real.sqrt V2 - (1 / Real.sqrt eta) * Real.sqrt V4) ^ 2 =
      eta * V2 - 2 * Real.sqrt (V2 * V4) + (1 / eta) * V4 := by
    have h1 : (Real.sqrt eta * Real.sqrt V2) ^ 2 = eta * V2 := by rw [mul_pow, hrt_eta, hrt_V2]
    have h2 : ((1 / Real.sqrt eta) * Real.sqrt V4) ^ 2 = (1 / eta) * V4 := by
      rw [mul_pow, div_pow, one_pow, hrt_eta, hrt_V4]
    calc
      (Real.sqrt eta * Real.sqrt V2 - (1 / Real.sqrt eta) * Real.sqrt V4) ^ 2
        = (Real.sqrt eta * Real.sqrt V2) ^ 2 -
          2 * (Real.sqrt eta * Real.sqrt V2 * ((1 / Real.sqrt eta) * Real.sqrt V4)) +
          ((1 / Real.sqrt eta) * Real.sqrt V4) ^ 2 := by ring
      _ = eta * V2 - 2 * Real.sqrt (V2 * V4) + (1 / eta) * V4 := by rw [h1, h2, hcancel]
  linarith

/-- **Yang-Mills Potential Non-Negativity & Exact `SU(N)` Unitary Gauge Invariance**:
For any `n, D` and unitary `U` (`U U^H = U^H U = I`), `V_YM(U X U^H) = V_YM(X) >= 0`. -/
theorem ym_potential_nonneg_and_unitary_invariance {n D : Nat}
    (X : Fin D -> Matrix (Fin n) (Fin n) Complex)
    (U : Matrix (Fin n) (Fin n) Complex)
    (_hUU : U * U.conjTranspose = 1) (hUU' : U.conjTranspose * U = 1) :
    0 <= Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (ymComm (X I) (X J)))) /\
    Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D =>
      ymFrobSq (ymComm (U * X I * U.conjTranspose) (U * X J * U.conjTranspose)))) =
    Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (ymComm (X I) (X J)))) := by
  have hnn : 0 <= Finset.sum Finset.univ (fun I : Fin D => Finset.sum Finset.univ (fun J : Fin D => ymFrobSq (ymComm (X I) (X J)))) :=
    Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => ymFrobSq_nonneg _))
  have hfrob_tr : forall A : Matrix (Fin n) (Fin n) Complex, ymFrobSq A = (Matrix.trace (A.conjTranspose * A)).re := by
    intro A
    unfold ymFrobSq
    rw [Matrix.trace]
    simp only [Matrix.diag_apply, Complex.re_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [Matrix.mul_apply, Complex.re_sum]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    simp [Matrix.conjTranspose_apply, Complex.normSq_apply, Complex.mul_re, Complex.conj_re, Complex.conj_im]
  have hfrob_unit : forall A : Matrix (Fin n) (Fin n) Complex,
      ymFrobSq (U * A * U.conjTranspose) = ymFrobSq A := by
    intro A
    rw [hfrob_tr, hfrob_tr]
    congr 1
    have hprod : (U * A * U.conjTranspose).conjTranspose * (U * A * U.conjTranspose) =
        U * (A.conjTranspose * A) * U.conjTranspose := by
      simp only [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
      calc
        U * (A.conjTranspose * U.conjTranspose) * (U * A * U.conjTranspose)
          = U * A.conjTranspose * (U.conjTranspose * U) * A * U.conjTranspose := by simp [Matrix.mul_assoc]
        _ = U * (A.conjTranspose * A) * U.conjTranspose := by rw [hUU']; simp [Matrix.mul_assoc]
    rw [hprod, Matrix.trace_mul_cycle, hUU', one_mul]
  refine And.intro hnn ?_
  refine Finset.sum_congr rfl (fun I _ => Finset.sum_congr rfl (fun J _ => ?_))
  have hcomm_conj : ymComm (U * X I * U.conjTranspose) (U * X J * U.conjTranspose) =
      U * ymComm (X I) (X J) * U.conjTranspose := by
    unfold ymComm
    have h1 : (U * X I * U.conjTranspose) * (U * X J * U.conjTranspose) = U * (X I * X J) * U.conjTranspose := by
      calc (U * X I * U.conjTranspose) * (U * X J * U.conjTranspose)
          = U * X I * (U.conjTranspose * U) * X J * U.conjTranspose := by simp [Matrix.mul_assoc]
        _ = U * (X I * X J) * U.conjTranspose := by rw [hUU']; simp [Matrix.mul_assoc]
    have h2 : (U * X J * U.conjTranspose) * (U * X I * U.conjTranspose) = U * (X J * X I) * U.conjTranspose := by
      calc (U * X J * U.conjTranspose) * (U * X I * U.conjTranspose)
          = U * X J * (U.conjTranspose * U) * X I * U.conjTranspose := by simp [Matrix.mul_assoc]
        _ = U * (X J * X I) * U.conjTranspose := by rw [hUU']; simp [Matrix.mul_assoc]
    rw [h1, h2, mul_sub, sub_mul]
  rw [hcomm_conj, hfrob_unit]

/-- **Bare YM Banach Dissipativity Scalar Constant Checks (`8(D-1)`, `9/2`, Bipartite Magnitude `(4/3) D`)**:
Five scalar arithmetic checks of the bare Yang-Mills Banach constant expressions:
1. Positivity of `8(D-1) (lam / N) R^2` for `D >= 2`;
2. Quadratic upper bound `4 ((9 - (r - 2)^2) / 8) <= 9/2`, attained at `r = 2`;
3. Bipartite witness magnitude identity `2 k (sqrt(4 (3 k) / k - 3) - 1) = (4/3)(3 k)` (bounding the
   negative LP infimum `<= -(4/3) D`) and strict dominance `8 sqrt 299 < (4/3) * 300` at `D = 300`. -/
theorem bare_ym_banach_constants_and_bipartite_linear_lb
    (D k : Nat) (hD : 2 <= D) (hk : 1 <= k) (r lam N R : Real)
    (hlam : 0 < lam) (hN : 0 < N) (hR : 0 < R) :
    0 < (8 : Real) * ((D : Real) - 1) * (lam / N) * R ^ 2 /\
    4 * ((9 - (r - 2) ^ 2) / 8) <= (9 / 2 : Real) /\
    4 * ((9 - ((2 : Real) - 2) ^ 2) / 8) = (9 / 2 : Real) /\
    2 * (k : Real) * (Real.sqrt (4 * (3 * (k : Real)) / (k : Real) - 3) - 1) = (4 / 3 : Real) * (3 * (k : Real)) /\
    (8 : Real) * Real.sqrt 299 < (4 / 3 : Real) * 300 := by
  have hD1 : (1 : Real) <= (D : Real) - 1 := by
    have : (2 : Real) <= (D : Real) := by exact_mod_cast hD
    linarith
  have hkpos : (0 : Real) < (k : Real) := by exact_mod_cast hk
  refine And.intro (by positivity) (And.intro (by nlinarith [sq_nonneg (r - 2)]) (And.intro (by norm_num) (And.intro ?_ ?_)))
  { have hsimp : 4 * (3 * (k : Real)) / (k : Real) - 3 = 9 := by field_simp [hkpos.ne']; ring
    rw [hsimp]
    have h9 : Real.sqrt 9 = 3 := by
      rw [show (9 : Real) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num : (0 : Real) <= 3)]
    rw [h9]; ring }
  { have hsq : ((8 : Real) * Real.sqrt 299) ^ 2 < ((4 / 3 : Real) * 300) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (by norm_num : (0 : Real) <= 299)]; norm_num
    nlinarith [Real.sqrt_nonneg 299] }

/-- **Rotated Quartic Lumer-Phillips Operator Quadratic Form Bound (Explicit Maximal Singular-Vector Hypothesis)**:
On ANY complex inner-product space `E`, for any symmetric operator `P` (`<P x, y> = <x, P y>`),
linear operator `V` with adjoint `Vh` (`<V x, y> = <x, Vh y>`), operator-norm ceiling `||V w|| <= s ||w||`
(`s >= 0`), and maximal singular vector pair `(u, v)` satisfying `V v = s u` and `Vh u = s v`:
1. Exact rotated quartic Hessian pairing identity:
   `Re <u, (P^2 V + V P^2 + P V P) v> = s ||P u||^2 + s ||P v||^2 + Re <P u, V (P v)>`;
2. Sharp uniform Lumer-Phillips quadratic form lower bound:
   `(s / 2) (||P u||^2 + ||P v||^2) <= Re <u, (P^2 V + V P^2 + P V P) v>` and `0 <= ...`;
3. **Unrotated `ell^infty` Negative Control**: for the unrotated quartic Hessian
   `H = [[x2^2, 2 x1 x2], [2 x1 x2, x1^2]]` at `(x1, x2) = (1, 10)` and `v = (1, -1)`,
   `v_2 (H v)_2 = -19 < 0`, causing strict `ell^infty` expansion `|v_2 - dt (H v)_2| = 1 + 19 dt > 1` for all `dt > 0`. -/
theorem rotated_quartic_lp_quadratic_form_lb
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace Complex E]
    (P V Vh : Module.End Complex E) (s : Real) (hs : 0 <= s)
    (hPsymm : forall x y : E, inner Complex (P x) y = inner Complex x (P y))
    (hVadj : forall x y : E, inner Complex (V x) y = inner Complex x (Vh y))
    (hVop : forall w : E, norm (V w) <= s * norm w)
    (u v : E)
    (hSV1 : V v = HSMul.hSMul (s : Complex) u)
    (hSV2 : Vh u = HSMul.hSMul (s : Complex) v) :
    (inner Complex u (P (P (V v)) + V (P (P v)) + P (V (P v)))).re =
      s * norm (P u) ^ 2 + s * norm (P v) ^ 2 + (inner Complex (P u) (V (P v))).re /\
    (s / 2) * (norm (P u) ^ 2 + norm (P v) ^ 2) <=
      (inner Complex u (P (P (V v)) + V (P (P v)) + P (V (P v)))).re /\
    0 <= (inner Complex u (P (P (V v)) + V (P (P v)) + P (V (P v)))).re /\
    (let H : Matrix (Fin 2) (Fin 2) Real :=
       Matrix.of (fun i j => if i = 0 /\ j = 0 then 100 else if i = 1 /\ j = 1 then 1 else 20)
     let vec : Fin 2 -> Real := fun i => if i = 0 then 1 else -1
     vec 1 * (H.mulVec vec 1) = -19 /\
     (forall dt : Real, 0 < dt -> 1 < abs (vec 1 - dt * (H.mulVec vec 1)))) := by
  have ht1 : (inner Complex u (P (P (V v)))).re = s * norm (P u) ^ 2 := by
    have h1 : inner Complex u (P (P (V v))) = inner Complex (P u) (P (V v)) := (hPsymm u (P (V v))).symm
    have h2 : P (V v) = HSMul.hSMul (s : Complex) (P u) := by rw [hSV1, map_smul]
    rw [h1, h2, inner_smul_right, inner_self_eq_norm_sq_to_K]
    simp [sq]
  have ht2 : (inner Complex u (V (P (P v)))).re = s * norm (P v) ^ 2 := by
    have h1 : inner Complex u (V (P (P v))) = inner Complex (Vh u) (P (P v)) := by
      have hsym := hVadj (P (P v)) u
      have hconj := congrArg (starRingEnd Complex) hsym
      simpa [inner_conj_symm] using hconj
    have h2 : inner Complex (Vh u) (P (P v)) = inner Complex (HSMul.hSMul (s : Complex) (P v)) (P v) := by
      rw [hSV2, <- hPsymm, map_smul]
    rw [h1, h2, inner_smul_left, inner_self_eq_norm_sq_to_K]
    simp [sq]
  have ht3 : inner Complex u (P (V (P v))) = inner Complex (P u) (V (P v)) := (hPsymm u (V (P v))).symm
  have hid : (inner Complex u (P (P (V v)) + V (P (P v)) + P (V (P v)))).re =
      s * norm (P u) ^ 2 + s * norm (P v) ^ 2 + (inner Complex (P u) (V (P v))).re := by
    rw [inner_add_right, inner_add_right, Complex.add_re, Complex.add_re, ht1, ht2, ht3]
  have hcs : abs (inner Complex (P u) (V (P v))).re <= s * norm (P u) * norm (P v) := by
    calc abs (inner Complex (P u) (V (P v))).re
        <= norm (inner Complex (P u) (V (P v))) := Complex.abs_re_le_norm _
      _ <= norm (P u) * norm (V (P v)) := norm_inner_le_norm (P u) (V (P v))
      _ <= norm (P u) * (s * norm (P v)) := mul_le_mul_of_nonneg_left (hVop (P v)) (norm_nonneg _)
      _ = s * norm (P u) * norm (P v) := by ring
  have hlb : (s / 2) * (norm (P u) ^ 2 + norm (P v) ^ 2) <=
      (inner Complex u (P (P (V v)) + V (P (P v)) + P (V (P v)))).re := by
    rw [hid]
    have hre_ge : -(s * norm (P u) * norm (P v)) <= (inner Complex (P u) (V (P v))).re := (abs_le.mp hcs).1
    have hsq : 0 <= s * (norm (P u) - norm (P v)) ^ 2 := mul_nonneg hs (sq_nonneg _)
    nlinarith
  have hnn : 0 <= (inner Complex u (P (P (V v)) + V (P (P v)) + P (V (P v)))).re := by
    have h1 : 0 <= (s / 2) * (norm (P u) ^ 2 + norm (P v) ^ 2) := by positivity
    linarith
  refine And.intro hid (And.intro hlb (And.intro hnn ?_))
  intro H vec
  have hmv : H.mulVec vec 1 = 19 := by
    simp [H, vec, Matrix.mulVec, dotProduct, Fin.sum_univ_two]; norm_num
  have hprod : vec 1 * H.mulVec vec 1 = -19 := by rw [hmv]; simp [vec]
  refine And.intro hprod ?_
  intro dt hdt
  rw [hmv]; simp only [vec, show Ne (1 : Fin 2) 0 by decide, ite_false]
  rw [abs_of_neg (by linarith : (-1 : Real) - dt * 19 < 0)]
  linarith

/-- **Trotter Heat-Kernel Contraction Preservation Across Convex Slices**:
Any convex combination of bounded observables preserves the uniform `exp(-m^2 s)` decay ceiling. -/
theorem trotter_heat_kernel_contraction_preservation {idx : Type*} (S : Finset idx)
    (p v : idx -> Real) (m s C : Real)
    (hp : forall i, Membership.mem S i -> 0 <= p i)
    (hsum : Finset.sum S p = 1)
    (hv : forall i, Membership.mem S i -> v i <= C) :
    Real.exp (-(m ^ 2) * s) * Finset.sum S (fun i => p i * v i) <= Real.exp (-(m ^ 2) * s) * C := by
  have hle : Finset.sum S (fun i => p i * v i) <= C := by
    calc Finset.sum S (fun i => p i * v i)
        <= Finset.sum S (fun i => p i * C) :=
          Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hv i hi) (hp i hi))
      _ = (Finset.sum S p) * C := by rw [<- Finset.sum_mul]
      _ = C := by rw [hsum, one_mul]
  exact mul_le_mul_of_nonneg_left hle (Real.exp_pos _).le

/-- **Helffer-Sjostrand Continuous-Time (`M -> inf`) Singular-Kernel Two-Regime Domination**:
For all `s > 0`, `exp(-2 m^2 s) s^(-3/4)` is dominated by `s^(-3/4)` near `0` and by `exp(-2 m^2 s)` on `[1, inf)`. -/
theorem hs_integral_convergence_two_gamma_bounds (m s : Real) (hs : 0 < s) :
    Real.exp (-2 * m ^ 2 * s) * s ^ (-(3 / 4 : Real)) <= s ^ (-(3 / 4 : Real)) /\
    (1 <= s -> Real.exp (-2 * m ^ 2 * s) * s ^ (-(3 / 4 : Real)) <= Real.exp (-2 * m ^ 2 * s)) := by
  have hexp_le : Real.exp (-2 * m ^ 2 * s) <= 1 := by
    rw [Real.exp_le_one_iff]; nlinarith [sq_nonneg m]
  have hrpow_pos : 0 < s ^ (-(3 / 4 : Real)) := Real.rpow_pos_of_pos hs _
  constructor
  { calc Real.exp (-2 * m ^ 2 * s) * s ^ (-(3 / 4 : Real))
        <= 1 * s ^ (-(3 / 4 : Real)) := mul_le_mul_of_nonneg_right hexp_le hrpow_pos.le
      _ = s ^ (-(3 / 4 : Real)) := one_mul _ }
  { intro hs1
    have hpow_le : s ^ (-(3 / 4 : Real)) <= 1 := Real.rpow_le_one_of_one_le_of_nonpos hs1 (by norm_num)
    calc Real.exp (-2 * m ^ 2 * s) * s ^ (-(3 / 4 : Real))
        <= Real.exp (-2 * m ^ 2 * s) * 1 := mul_le_mul_of_nonneg_left hpow_le (Real.exp_pos _).le
      _ = Real.exp (-2 * m ^ 2 * s) := mul_one _ }

/-- **16F Yukawa Fermion Effective Free Energy Uniform `1/2`-Lipschitz Bound**:
`F_beta(sigma) = -(1/beta) log(2 cosh(beta sigma / 2))` has derivative `-(1/2) tanh(beta sigma / 2)`,
bounded slope `<= 1/2`, and uniform-in-`beta` `1/2`-Lipschitz multi-mode difference bound on `Real`. -/
theorem yukawa_fermion_effective_potential_lipschitz_bound (beta : Real) (hbeta : 0 < beta) :
    let fermF : Real -> Real := fun sig => -(1 / beta) * Real.log (2 * Real.cosh (beta * sig / 2))
    (forall sig : Real, HasDerivAt fermF (-(1 / 2) * Real.tanh (beta * sig / 2)) sig) /\
    (forall sig : Real, abs (-(1 / 2 : Real) * Real.tanh (beta * sig / 2)) <= 1 / 2) /\
    (forall s1 s2 : Real, abs (fermF s1 - fermF s2) <= (1 / 2) * abs (s1 - s2)) /\
    (forall {m : Nat} (s0 s1 : Fin m -> Real),
      abs (Finset.sum Finset.univ (fun k : Fin m => fermF (s1 k) - fermF (s0 k))) <=
        (1 / 2) * Finset.sum Finset.univ (fun k : Fin m => abs (s1 k - s0 k))) := by
  intro fermF
  have hcosh_d : forall u : Real, HasDerivAt Real.cosh (Real.sinh u) u := by
    intro u
    have he1 : HasDerivAt Real.exp (Real.exp u) u := Real.hasDerivAt_exp u
    have he2 : HasDerivAt (fun x : Real => Real.exp (-x)) (-Real.exp (-u)) u := by
      have hc : HasDerivAt (fun x : Real => Real.exp (-x)) (Real.exp (-u) * (-1)) u :=
        (Real.hasDerivAt_exp (-u)).comp u (hasDerivAt_neg u)
      convert hc using 1; ring
    have hdiv := (he1.add he2).div_const 2
    have hfun : Real.cosh = fun x : Real => (Real.exp x + Real.exp (-x)) / 2 := by
      ext x; exact Real.cosh_eq x
    rw [hfun]
    convert hdiv using 1
    rw [Real.sinh_eq]; ring
  have hderiv : forall sig : Real, HasDerivAt fermF (-(1 / 2) * Real.tanh (beta * sig / 2)) sig := by
    intro sig
    have hlin : HasDerivAt (fun x : Real => beta * x / 2) (beta / 2) sig := by
      simpa using ((hasDerivAt_id sig).const_mul beta).div_const 2
    have hcosh : HasDerivAt (fun x : Real => 2 * Real.cosh (beta * x / 2))
        (2 * (Real.sinh (beta * sig / 2) * (beta / 2))) sig := by
      have hc := (hcosh_d (beta * sig / 2)).comp sig hlin
      exact hc.const_mul 2
    have hcosh_pos : 0 < 2 * Real.cosh (beta * sig / 2) := mul_pos (by norm_num) (Real.cosh_pos _)
    have hlog := (hcosh.log hcosh_pos.ne').const_mul (-(1 / beta))
    dsimp only [fermF]
    convert hlog using 1
    rw [Real.tanh_eq_sinh_div_cosh]
    have hc_ne : Ne (Real.cosh (beta * sig / 2)) 0 := (Real.cosh_pos _).ne'
    field_simp [hbeta.ne', hc_ne]
  have htanh_le : forall x : Real, abs (Real.tanh x) <= 1 := by
    intro x
    rw [Real.tanh_eq_sinh_div_cosh, abs_div, abs_of_pos (Real.cosh_pos x), div_le_one (Real.cosh_pos x)]
    have h1 : Real.sinh x <= Real.cosh x := by rw [Real.sinh_eq, Real.cosh_eq]; linarith [Real.exp_pos (-x)]
    have h2 : -Real.cosh x <= Real.sinh x := by rw [Real.sinh_eq, Real.cosh_eq]; linarith [Real.exp_pos x]
    exact abs_le.mpr (And.intro h2 h1)
  have hslope : forall sig : Real, abs (-(1 / 2 : Real) * Real.tanh (beta * sig / 2)) <= 1 / 2 := by
    intro sig
    rw [abs_mul, abs_neg, abs_of_pos (by norm_num : (0 : Real) < 1 / 2)]
    linarith [htanh_le (beta * sig / 2)]
  have hlip : forall s1 s2 : Real, abs (fermF s1 - fermF s2) <= (1 / 2) * abs (s1 - s2) := by
    intro s1 s2
    have hbound : forall x : Real, norm (deriv fermF x) <= (1 / 2 : Real) := fun x => by
      rw [(hderiv x).deriv, Real.norm_eq_abs]; exact hslope x
    have hdiff : Differentiable Real fermF := fun x => (hderiv x).differentiableAt
    have hmv := Convex.norm_image_sub_le_of_norm_deriv_le (s := (Set.univ : Set Real))
      (fun x _ => hdiff x) (fun x _ => hbound x) convex_univ (Set.mem_univ s2) (Set.mem_univ s1)
    simpa only [Real.norm_eq_abs] using hmv
  refine And.intro hderiv (And.intro hslope (And.intro hlip ?_))
  intro m s0 s1
  calc
    abs (Finset.sum Finset.univ (fun k : Fin m => fermF (s1 k) - fermF (s0 k)))
        <= Finset.sum Finset.univ (fun k : Fin m => abs (fermF (s1 k) - fermF (s0 k))) :=
          Finset.abs_sum_le_sum_abs _ _
    _ <= Finset.sum Finset.univ (fun k : Fin m => (1 / 2 : Real) * abs (s1 k - s0 k)) :=
          Finset.sum_le_sum (fun k _ => hlip (s1 k) (s0 k))
    _ = (1 / 2 : Real) * Finset.sum Finset.univ (fun k : Fin m => abs (s1 k - s0 k)) := by rw [<- Finset.mul_sum]

/-- **From-First-Principles Holley-Stroock Non-Gaussian MLSI Perturbation Theorem**:
On any finite state space `idx` with reference measure `mu0` and bounded perturbation
`m <= dV i <= M`, proves Rothaus variational entropy characterization and both sharp
`exp(-beta (M - m)) alpha0` and conservative `exp(-2 beta (M - m)) alpha0` LSI bounds. -/
theorem holley_stroock_nongaussian_mlsi_perturbation_bound {idx : Type*} [Fintype idx] [Nonempty idx]
    (mu0 dV : idx -> Real) (beta m M : Real)
    (hbeta : 0 < beta) (hmu0_pos : forall i, 0 < mu0 i) (hmu0_sum : Finset.sum Finset.univ mu0 = 1)
    (hdV_lo : forall i, m <= dV i) (hdV_hi : forall i, dV i <= M) :
    let finEnt : (idx -> Real) -> (idx -> Real) -> Real := fun nu f =>
      Finset.sum Finset.univ (fun i => nu i * (f i * Real.log (f i / Finset.sum Finset.univ (fun j => nu j * f j))))
    let Z := Finset.sum Finset.univ (fun j => Real.exp (-beta * dV j) * mu0 j)
    let mu : idx -> Real := fun i => Real.exp (-beta * dV i) * mu0 i / Z
    0 < Z /\
    Finset.sum Finset.univ mu = 1 /\
    (forall (f : idx -> Real), (forall i, 0 < f i) -> forall c : Real, 0 < c ->
      (forall i, 0 <= f i * Real.log (f i / c) - f i + c) /\
      finEnt mu f <= Finset.sum Finset.univ (fun i => mu i * (f i * Real.log (f i / c) - f i + c))) /\
    (forall (f gam : idx -> Real) (alpha0 : Real),
      (forall i, 0 < f i) -> (forall i, 0 <= gam i) -> 0 < alpha0 ->
      alpha0 * finEnt mu0 f <= Finset.sum Finset.univ (fun i => mu0 i * gam i) ->
      0 < Real.exp (-2 * beta * (M - m)) * alpha0 /\
      (Real.exp (-beta * (M - m)) * alpha0) * finEnt mu f <= Finset.sum Finset.univ (fun i => mu i * gam i) /\
      (Real.exp (-2 * beta * (M - m)) * alpha0) * finEnt mu f <= Finset.sum Finset.univ (fun i => mu i * gam i)) := by
  intro finEnt Z mu
  have hphi_nn : forall x c : Real, 0 < x -> 0 < c -> 0 <= x * Real.log (x / c) - x + c := by
    intro x c hx hc
    have hlog := Real.log_le_sub_one_of_pos (div_pos hc hx)
    have hinv : Real.log (c / x) = -Real.log (x / c) := by
      rw [Real.log_div hc.ne' hx.ne', Real.log_div hx.ne' hc.ne']; ring
    rw [hinv] at hlog
    have hmul := mul_le_mul_of_nonneg_left hlog hx.le
    have hcan : x * (c / x - 1) = c - x := by field_simp [hx.ne']
    linarith
  have hroth : forall (nu f : idx -> Real), (forall i, 0 < nu i) -> Finset.sum Finset.univ nu = 1 ->
      (forall i, 0 < f i) -> forall c : Real, 0 < c ->
      finEnt nu f <= Finset.sum Finset.univ (fun i => nu i * (f i * Real.log (f i / c) - f i + c)) := by
    intro nu f hnu hnus hf c hc
    set E := Finset.sum Finset.univ (fun j => nu j * f j)
    have hE_pos : 0 < E := by
      cases (inferInstance : Nonempty idx) with | intro i0 =>
      exact lt_of_lt_of_le (mul_pos (hnu i0) (hf i0))
        (Finset.single_le_sum (fun j _ => mul_nonneg (hnu j).le (hf j).le) (Finset.mem_univ i0))
    have hdiff : Finset.sum Finset.univ (fun i => nu i * (f i * Real.log (f i / c) - f i + c)) - finEnt nu f =
        E * Real.log (E / c) - E + c := by
      dsimp only [finEnt]
      rw [<- Finset.sum_sub_distrib]
      have hterm : forall i : idx,
          nu i * (f i * Real.log (f i / c) - f i + c) - nu i * (f i * Real.log (f i / E)) =
            (nu i * f i) * Real.log (E / c) - nu i * f i + c * nu i := by
        intro i
        have hls : Real.log (f i / c) - Real.log (f i / E) = Real.log (E / c) := by
          rw [Real.log_div (hf i).ne' hc.ne', Real.log_div (hf i).ne' hE_pos.ne', Real.log_div hE_pos.ne' hc.ne']; ring
        calc
          nu i * (f i * Real.log (f i / c) - f i + c) - nu i * (f i * Real.log (f i / E))
            = (nu i * f i) * (Real.log (f i / c) - Real.log (f i / E)) - nu i * f i + c * nu i := by ring
          _ = (nu i * f i) * Real.log (E / c) - nu i * f i + c * nu i := by rw [hls]
      have hcongr : Finset.sum Finset.univ (fun i : idx =>
            nu i * (f i * Real.log (f i / c) - f i + c) - nu i * (f i * Real.log (f i / E))) =
          Finset.sum Finset.univ (fun i : idx => (nu i * f i) * Real.log (E / c) - nu i * f i + c * nu i) :=
        Finset.sum_congr rfl (fun i _ => hterm i)
      rw [hcongr, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.sum_mul, <- Finset.mul_sum, hnus, mul_one]
    linarith [hphi_nn E c hE_pos hc]
  have hent_phi : forall (nu f : idx -> Real), Finset.sum Finset.univ nu = 1 ->
      finEnt nu f = Finset.sum Finset.univ (fun i =>
        nu i * (f i * Real.log (f i / Finset.sum Finset.univ (fun j => nu j * f j)) - f i + Finset.sum Finset.univ (fun j => nu j * f j))) := by
    intro nu f hnus
    set E := Finset.sum Finset.univ (fun j => nu j * f j)
    dsimp only [finEnt]
    have hsp : forall i, nu i * (f i * Real.log (f i / E) - f i + E) = nu i * (f i * Real.log (f i / E)) - nu i * f i + E * nu i :=
      fun _ => by ring
    simp_rw [hsp, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum, hnus, mul_one]
    dsimp only [E]; ring
  have hZ_pos : 0 < Z := by
    cases (inferInstance : Nonempty idx) with | intro i0 =>
    exact lt_of_lt_of_le (mul_pos (Real.exp_pos _) (hmu0_pos i0))
      (Finset.single_le_sum (fun j _ => mul_nonneg (Real.exp_pos _).le (hmu0_pos j).le) (Finset.mem_univ i0))
  have hmu_pos : forall i, 0 < mu i := fun i => div_pos (mul_pos (Real.exp_pos _) (hmu0_pos i)) hZ_pos
  have hmu_sum : Finset.sum Finset.univ mu = 1 := by
    dsimp only [mu]; rw [<- Finset.sum_div]; exact div_self hZ_pos.ne'
  refine And.intro hZ_pos (And.intro hmu_sum (And.intro (fun f hf c hc =>
    And.intro (fun i => hphi_nn (f i) c (hf i) hc) (hroth mu f hmu_pos hmu_sum hf c hc)) ?_))
  intro f gam alpha0 hf hgam halpha0 hlsi
  cases (inferInstance : Nonempty idx) with | intro i0 =>
  have hmM : m <= M := le_trans (hdV_lo i0) (hdV_hi i0)
  have hrate_pos : 0 < Real.exp (-2 * beta * (M - m)) * alpha0 := mul_pos (Real.exp_pos _) halpha0
  set E0 := Finset.sum Finset.univ (fun j => mu0 j * f j)
  have hE0_pos : 0 < E0 := lt_of_lt_of_le (mul_pos (hmu0_pos i0) (hf i0))
    (Finset.single_le_sum (fun j _ => mul_nonneg (hmu0_pos j).le (hf j).le) (Finset.mem_univ i0))
  have hmu_le : forall i, mu i <= (Real.exp (-beta * m) / Z) * mu0 i := by
    intro i
    have h1 : Real.exp (-beta * dV i) * mu0 i <= Real.exp (-beta * m) * mu0 i :=
      mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr (by nlinarith [hdV_lo i])) (hmu0_pos i).le
    have h2 := div_le_div_of_nonneg_right h1 hZ_pos.le
    calc mu i = Real.exp (-beta * dV i) * mu0 i / Z := rfl
      _ <= Real.exp (-beta * m) * mu0 i / Z := h2
      _ = (Real.exp (-beta * m) / Z) * mu0 i := by ring
  have hmu_ge : forall i, (Real.exp (-beta * M) / Z) * mu0 i <= mu i := by
    intro i
    have h1 : Real.exp (-beta * M) * mu0 i <= Real.exp (-beta * dV i) * mu0 i :=
      mul_le_mul_of_nonneg_right (Real.exp_le_exp.mpr (by nlinarith [hdV_hi i])) (hmu0_pos i).le
    have h2 := div_le_div_of_nonneg_right h1 hZ_pos.le
    calc (Real.exp (-beta * M) / Z) * mu0 i = Real.exp (-beta * M) * mu0 i / Z := by ring
      _ <= Real.exp (-beta * dV i) * mu0 i / Z := h2
      _ = mu i := rfl
  have hent_le : finEnt mu f <= (Real.exp (-beta * m) / Z) * finEnt mu0 f := by
    have hv := hroth mu f hmu_pos hmu_sum hf E0 hE0_pos
    have hsum_le : Finset.sum Finset.univ (fun i => mu i * (f i * Real.log (f i / E0) - f i + E0)) <=
        Finset.sum Finset.univ (fun i => (Real.exp (-beta * m) / Z) * (mu0 i * (f i * Real.log (f i / E0) - f i + E0))) :=
      Finset.sum_le_sum (fun i _ => by
        have h := mul_le_mul_of_nonneg_right (hmu_le i) (hphi_nn (f i) E0 (hf i) hE0_pos)
        linarith [mul_assoc (Real.exp (-beta * m) / Z) (mu0 i) (f i * Real.log (f i / E0) - f i + E0)])
    rw [<- Finset.mul_sum, <- hent_phi mu0 f hmu0_sum] at hsum_le
    exact le_trans hv hsum_le
  have hdir_ge : (Real.exp (-beta * M) / Z) * Finset.sum Finset.univ (fun i => mu0 i * gam i) <=
      Finset.sum Finset.univ (fun i => mu i * gam i) := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum (fun i _ => by
      have h := mul_le_mul_of_nonneg_right (hmu_ge i) (hgam i)
      linarith [mul_assoc (Real.exp (-beta * M) / Z) (mu0 i) (gam i)])
  have hsharp : (Real.exp (-beta * (M - m)) * alpha0) * finEnt mu f <= Finset.sum Finset.univ (fun i => mu i * gam i) := by
    have hstep1 := mul_le_mul_of_nonneg_left hent_le (by positivity : (0 : Real) <= Real.exp (-beta * (M - m)) * alpha0)
    have he : Real.exp (-beta * (M - m)) * Real.exp (-beta * m) = Real.exp (-beta * M) := by
      rw [<- Real.exp_add]; congr 1; ring
    have hcomb : (Real.exp (-beta * (M - m)) * alpha0) * ((Real.exp (-beta * m) / Z) * finEnt mu0 f) =
        (Real.exp (-beta * M) / Z) * (alpha0 * finEnt mu0 f) := by
      calc (Real.exp (-beta * (M - m)) * alpha0) * ((Real.exp (-beta * m) / Z) * finEnt mu0 f)
          = (Real.exp (-beta * (M - m)) * Real.exp (-beta * m)) / Z * (alpha0 * finEnt mu0 f) := by ring
        _ = (Real.exp (-beta * M) / Z) * (alpha0 * finEnt mu0 f) := by rw [he]
    have hstep2 := mul_le_mul_of_nonneg_left hlsi (div_nonneg (Real.exp_pos (-beta * M)).le hZ_pos.le)
    exact le_trans (le_trans hstep1 (by rw [hcomb]; exact hstep2)) hdir_ge
  have hent_nn : 0 <= finEnt mu f := by
    rw [hent_phi mu f hmu_sum]
    set Emu := Finset.sum Finset.univ (fun j => mu j * f j)
    have hEmu_pos : 0 < Emu := lt_of_lt_of_le (mul_pos (hmu_pos i0) (hf i0))
      (Finset.single_le_sum (fun j _ => mul_nonneg (hmu_pos j).le (hf j).le) (Finset.mem_univ i0))
    exact Finset.sum_nonneg (fun i _ => mul_nonneg (hmu_pos i).le (hphi_nn (f i) Emu (hf i) hEmu_pos))
  have hcons : (Real.exp (-2 * beta * (M - m)) * alpha0) * finEnt mu f <= Finset.sum Finset.univ (fun i => mu i * gam i) :=
    le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (Real.exp_le_exp.mpr (by nlinarith)) halpha0.le) hent_nn) hsharp
  exact And.intro hrate_pos (And.intro hsharp hcons)

/-! ## Part II: Bare `lambda^(1/3)` Symplectic Evaporation, 2-Channel Heating & Davies-Spohn GKSL -/

/-- **Bare BFSS Symplectic `lambda^(1/3)` Differential `d ln beta` Law (Planar 't Hooft `N^2` EOS Ansatz)**:
From the planar 't Hooft `N^2` equation-of-state scaling ansatz `E(N, beta) = N^2 (g2 N)^(1/3) f(u)`
with `u = beta (g2 N)^(1/3)` and dimensionless effective heat capacity `cEff = -u f'(u) / f(u) > 0`:
1. Exact chain-rule `HasDerivAt` yields `dE / E = ((7 - cEff) / 3) (dN / N) - cEff (dbeta / beta)`;
2. Equivalently `dbeta / beta = -(1 / cEff) (dE / E - ((7 - cEff) / 3) (dN / N))`;
3. For pure D0-loss (`dE = 0, dN < 0`), heating (`dbeta / beta < 0`) holds iff
   `cEff < 7`, and cooling reversal (`dbeta / beta > 0`) holds iff `7 < cEff`. -/
theorem bare_bfss_symplectic_dlnbeta_law
    (g2 : Real) (hg2 : 0 < g2)
    (f : Real -> Real) (N beta : Real -> Real) (t dN dbeta dfu : Real)
    (hNt : 0 < N t) (hbt : 0 < beta t)
    (hdN : HasDerivAt N dN t) (hdbeta : HasDerivAt beta dbeta t)
    (hfu_pos : 0 < f (beta t * (g2 * N t) ^ (1 / 3 : Real)))
    (hdf : HasDerivAt f dfu (beta t * (g2 * N t) ^ (1 / 3 : Real)))
    (hcEff_pos : 0 < -(beta t * (g2 * N t) ^ (1 / 3 : Real)) * dfu / f (beta t * (g2 * N t) ^ (1 / 3 : Real))) :
    let uFn : Real -> Real := fun tau => beta tau * (g2 * N tau) ^ (1 / 3 : Real)
    let EFn : Real -> Real := fun tau => (N tau) ^ 2 * (g2 * N tau) ^ (1 / 3 : Real) * f (uFn tau)
    let cEff := -(uFn t) * dfu / f (uFn t)
    let dE := EFn t * (((7 - cEff) / 3) * (dN / N t) - cEff * (dbeta / beta t))
    HasDerivAt EFn dE t /\
    dbeta / beta t = -(1 / cEff) * (dE / EFn t - ((7 - cEff) / 3) * (dN / N t)) /\
    (dE = 0 -> dN < 0 -> (dbeta / beta t < 0 <-> cEff < 7)) /\
    (dE = 0 -> dN < 0 -> (0 < dbeta / beta t <-> 7 < cEff)) := by
  intro uFn EFn cEff dE
  have hgN_pos : 0 < g2 * N t := mul_pos hg2 hNt
  have hlam13_pos : 0 < (g2 * N t) ^ (1 / 3 : Real) := Real.rpow_pos_of_pos hgN_pos _
  have hu_pos : 0 < uFn t := mul_pos hbt hlam13_pos
  have hE_pos : 0 < EFn t := by dsimp only [EFn]; positivity
  have hd_lam13 : HasDerivAt (fun tau => (g2 * N tau) ^ (1 / 3 : Real))
      ((1 / 3 : Real) * (g2 * N t) ^ (1 / 3 : Real) * (dN / N t)) t := by
    have h1 := (Real.hasDerivAt_rpow_const (x := g2 * N t) (p := (1 / 3 : Real)) (Or.inl hgN_pos.ne')).comp t
      (hdN.const_mul g2)
    have h1' : HasDerivAt (fun tau => (g2 * N tau) ^ (1 / 3 : Real))
        ((1 / 3 : Real) * (g2 * N t) ^ ((1 / 3 : Real) - 1) * (g2 * dN)) t := h1
    convert h1' using 1
    have hsp : (g2 * N t) ^ (1 / 3 : Real) = (g2 * N t) ^ ((1 / 3 : Real) - 1) * (g2 * N t) := by
      conv_lhs => rw [show (1 / 3 : Real) = ((1 / 3 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hgN_pos, Real.rpow_one]
    rw [hsp]; field_simp [hg2.ne', hNt.ne']
  have hd_u : HasDerivAt uFn (uFn t * (dbeta / beta t + (1 / 3 : Real) * (dN / N t))) t := by
    have hprod := hdbeta.mul hd_lam13
    dsimp only [uFn]
    convert hprod using 1
    field_simp [hbt.ne', hNt.ne']
  have hd_fu : HasDerivAt (fun tau => f (uFn tau))
      (dfu * (uFn t * (dbeta / beta t + (1 / 3 : Real) * (dN / N t)))) t := hdf.comp t hd_u
  have hd_N2 : HasDerivAt (fun tau => (N tau) ^ 2) (2 * N t * dN) t := by
    have h := (hasDerivAt_pow 2 (N t)).comp t hdN
    have h' : HasDerivAt (fun tau => (N tau) ^ 2) (((2 : Nat) : Real) * (N t) ^ (2 - 1) * dN) t := h
    convert h' using 1; norm_num
  have hd_pref : HasDerivAt (fun tau => (N tau) ^ 2 * (g2 * N tau) ^ (1 / 3 : Real))
      ((7 / 3 : Real) * ((N t) ^ 2 * (g2 * N t) ^ (1 / 3 : Real)) * (dN / N t)) t := by
    convert hd_N2.mul hd_lam13 using 1
    field_simp [hNt.ne']; ring
  have hd_E : HasDerivAt EFn dE t := by
    convert hd_pref.mul hd_fu using 1
    dsimp only [dE, EFn, cEff]
    set fu := f (uFn t)
    have hfu_ne : Ne fu 0 := hfu_pos.ne'
    dsimp only [uFn]
    field_simp [hNt.ne', hbt.ne', hfu_ne]; ring
  have hcEff_pos' : 0 < cEff := hcEff_pos
  have hinv_law : dbeta / beta t = -(1 / cEff) * (dE / EFn t - ((7 - cEff) / 3) * (dN / N t)) := by
    dsimp only [dE]
    field_simp [hE_pos.ne', hcEff_pos'.ne']; ring
  refine And.intro hd_E (And.intro hinv_law (And.intro ?_ ?_))
  { intro hdE0 hdNn
    rw [hinv_law, hdE0, zero_div, zero_sub]
    have hsimp : -(1 / cEff) * -((7 - cEff) / 3 * (dN / N t)) = ((7 - cEff) / (3 * cEff)) * (dN / N t) := by ring
    rw [hsimp]
    have hdn_neg : dN / N t < 0 := div_neg_of_neg_of_pos hdNn hNt
    constructor
    { intro hlt
      have hpos : 0 < (7 - cEff) / (3 * cEff) := by nlinarith
      have hm := mul_pos hpos (by positivity : 0 < 3 * cEff)
      have hcan : (7 - cEff) / (3 * cEff) * (3 * cEff) = 7 - cEff := by field_simp [hcEff_pos'.ne']
      linarith }
    { intro hc7
      have hpos : 0 < (7 - cEff) / (3 * cEff) := div_pos (by linarith) (by positivity)
      exact mul_neg_of_pos_of_neg hpos hdn_neg } }
  { intro hdE0 hdNn
    rw [hinv_law, hdE0, zero_div, zero_sub]
    have hsimp : -(1 / cEff) * -((7 - cEff) / 3 * (dN / N t)) = ((7 - cEff) / (3 * cEff)) * (dN / N t) := by ring
    rw [hsimp]
    have hdn_neg : dN / N t < 0 := div_neg_of_neg_of_pos hdNn hNt
    constructor
    { intro hgt
      have hneg : (7 - cEff) / (3 * cEff) < 0 := by nlinarith
      have hm := mul_neg_of_neg_of_pos hneg (by positivity : 0 < 3 * cEff)
      have hcan : (7 - cEff) / (3 * cEff) * (3 * cEff) = 7 - cEff := by field_simp [hcEff_pos'.ne']
      linarith }
    { intro hc7
      have hneg : (7 - cEff) / (3 * cEff) < 0 := div_neg_of_neg_of_pos (by linarith) (by positivity)
      exact mul_pos_of_neg_of_neg hneg hdn_neg } }

/-- **Bare BFSS D0-Brane Chemical Potential Exact Scaling Identity `mu_D0 = (7 E - 6 T S) / (3 N)`**:
From Helmholtz free energy `F(N, T) = N^2 (g2 N)^(1/3) Phi(beta (g2 N)^(1/3))` (`beta = 1/T`),
internal energy `E = (d(beta F)/dbeta)_N`, and entropy `S = beta (E - F)`, exact `HasDerivAt`
proves `(dF/dN)_T = (7 E - 6 T S) / (3 N)`, recovering `-(7/9) E/N` for 10D IMSY (`T S = (14/9) E`). -/
theorem bare_bfss_chempot_identity
    (g2 N T : Real) (hg2 : 0 < g2) (hN : 0 < N) (hT : 0 < T)
    (Phi : Real -> Real) (dPhi : Real)
    (hPhi : HasDerivAt Phi dPhi ((g2 * N) ^ (1 / 3 : Real) / T)) :
    let lam13 := (g2 * N) ^ (1 / 3 : Real)
    let u0 := lam13 / T
    let Ffn : Real -> Real := fun n => n ^ 2 * (g2 * n) ^ (1 / 3 : Real) * Phi ((g2 * n) ^ (1 / 3 : Real) / T)
    let F := Ffn N
    let E := N ^ 2 * lam13 * (Phi u0 + u0 * dPhi)
    let TS := E - F
    HasDerivAt Ffn ((7 * E - 6 * TS) / (3 * N)) N /\
    (TS = (14 / 9 : Real) * E -> (7 * E - 6 * TS) / (3 * N) = -(7 / 9 : Real) * (E / N)) := by
  intro lam13 u0 Ffn F E TS
  have hgN : 0 < g2 * N := mul_pos hg2 hN
  have hd_lam : HasDerivAt (fun n => (g2 * n) ^ (1 / 3 : Real)) ((1 / 3 : Real) * lam13 / N) N := by
    have h1 : HasDerivAt (fun n => (g2 * n) ^ (1 / 3 : Real))
        ((1 / 3 : Real) * (g2 * N) ^ ((1 / 3 : Real) - 1) * (g2 * 1)) N :=
      (Real.hasDerivAt_rpow_const (x := g2 * N) (p := (1 / 3 : Real)) (Or.inl hgN.ne')).comp N
        ((hasDerivAt_id N).const_mul g2)
    convert h1 using 1
    dsimp only [lam13]
    have hsp : (g2 * N) ^ (1 / 3 : Real) = (g2 * N) ^ ((1 / 3 : Real) - 1) * (g2 * N) := by
      conv_lhs => rw [show (1 / 3 : Real) = ((1 / 3 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hgN, Real.rpow_one]
    rw [hsp]; field_simp [hg2.ne', hN.ne']
  have hd_Phi : HasDerivAt (fun n => Phi ((g2 * n) ^ (1 / 3 : Real) / T)) (dPhi * (u0 / (3 * N))) N := by
    have h : HasDerivAt (fun n => Phi ((g2 * n) ^ (1 / 3 : Real) / T))
        (dPhi * ((1 / 3 : Real) * lam13 / N / T)) N := hPhi.comp N (hd_lam.div_const T)
    convert h using 1; dsimp only [u0]; field_simp [hN.ne', hT.ne']
  have hd_pref : HasDerivAt (fun n => n ^ 2 * (g2 * n) ^ (1 / 3 : Real)) ((7 / 3 : Real) * (N ^ 2 * lam13) / N) N := by
    have hN2 : HasDerivAt (fun n : Real => n ^ 2) (2 * N) N := by
      simpa using hasDerivAt_pow 2 N
    convert hN2.mul hd_lam using 1
    dsimp only [lam13]; field_simp [hN.ne']; ring
  have hd_F : HasDerivAt Ffn ((7 * E - 6 * TS) / (3 * N)) N := by
    convert hd_pref.mul hd_Phi using 1
    dsimp only [TS, E, F, Ffn, lam13, u0]
    field_simp [hN.ne']; ring
  refine And.intro hd_F ?_
  intro hTS; rw [hTS]; field_simp [hN.ne']; ring

/-- **Bare BFSS Power-Law Negative Compressibility Turning-Point Criterion (`p < 4` vs `p in (4, 7)`)**:
For any bare scaling power-law branch `E(N, T) = c0 N^((7-p)/3) T^p` (`c0 > 0, 1 < p < 7`) derived
from Helmholtz free energy `F(N, T) = -(c0 / (p - 1)) N^((7-p)/3) T^p`:
1. Exact `HasDerivAt` yields entropy `S = -(dF/dT)_N = (p / (p - 1)) E / T > 0` and Legendre identity `F + T S = E`;
2. Exact `HasDerivAt` yields `mu_D0(N, T) = (dF/dN)_T = -c0 ((7 - p) / (3 (p - 1))) N^((4 - p) / 3) T^p < 0`,
   matching `(7 E - 6 T S) / (3 N)` identically (and recovering `-(7/9) E / N` at 10D IMSY `p = 14/5`);
3. Exact `(d mu_D0 / dN)_T = ((4 - p) / 3) (mu_D0 / N)`: negative compressibility `(d mu_D0 / dN)_T < 0`
   holds iff `p < 4`, vanishes at `p = 4`, and turns strictly positive for `p in (4, 7)`. -/
theorem bare_bfss_powerlaw_neg_compressibility_iff_p_lt_4
    (c0 N T p : Real) (hc0 : 0 < c0) (hN : 0 < N) (hT : 0 < T) (hp1 : 1 < p) (hp7 : p < 7) :
    let Ffn : Real -> Real -> Real := fun n tau => -(c0 / (p - 1)) * n ^ ((7 - p) / 3) * tau ^ p
    let E := c0 * N ^ ((7 - p) / 3) * T ^ p
    let S := (p / (p - 1)) * c0 * N ^ ((7 - p) / 3) * T ^ (p - 1)
    let muFn : Real -> Real := fun n => -c0 * ((7 - p) / (3 * (p - 1))) * n ^ ((4 - p) / 3) * T ^ p
    HasDerivAt (fun tau => Ffn N tau) (-S) T /\
    Ffn N T + T * S = E /\
    HasDerivAt (fun n => Ffn n T) (muFn N) N /\
    muFn N = (7 * E - 6 * (T * S)) / (3 * N) /\
    muFn N < 0 /\
    HasDerivAt muFn (((4 - p) / 3) * muFn N / N) N /\
    (((4 - p) / 3) * muFn N / N < 0 <-> p < 4) /\
    (0 < ((4 - p) / 3) * muFn N / N <-> 4 < p) := by
  intro Ffn E S muFn
  have hpm1 : 0 < p - 1 := by linarith
  have hNp4 : 0 < N ^ ((4 - p) / 3) := Real.rpow_pos_of_pos hN _
  have hNp7 : 0 < N ^ ((7 - p) / 3) := Real.rpow_pos_of_pos hN _
  have hTp : 0 < T ^ p := Real.rpow_pos_of_pos hT _
  have hd_F_T : HasDerivAt (fun tau => Ffn N tau) (-S) T := by
    have hpow := Real.hasDerivAt_rpow_const (x := T) (p := p) (Or.inl hT.ne')
    have hmul := hpow.const_mul (-(c0 / (p - 1)) * N ^ ((7 - p) / 3))
    convert hmul using 1
    dsimp only [S]; ring
  have hTS_eq : T * S = (p / (p - 1)) * E := by
    dsimp only [S, E]
    have hTsp : T * T ^ (p - 1) = T ^ p := by
      conv_rhs => rw [show p = 1 + (p - 1) by ring]
      rw [Real.rpow_add hT, Real.rpow_one]
    calc T * (p / (p - 1) * c0 * N ^ ((7 - p) / 3) * T ^ (p - 1))
        = (p / (p - 1)) * c0 * N ^ ((7 - p) / 3) * (T * T ^ (p - 1)) := by ring
      _ = (p / (p - 1)) * (c0 * N ^ ((7 - p) / 3) * T ^ p) := by rw [hTsp]; ring
  have hleg : Ffn N T + T * S = E := by
    rw [hTS_eq]; dsimp only [Ffn, E]; field_simp [hpm1.ne']; ring
  have hd_F_N : HasDerivAt (fun n => Ffn n T) (muFn N) N := by
    have hpow := Real.hasDerivAt_rpow_const (x := N) (p := (7 - p) / 3) (Or.inl hN.ne')
    have hmul := (hpow.const_mul (-(c0 / (p - 1)))).mul_const (T ^ p)
    convert hmul using 1
    dsimp only [muFn]
    rw [show (7 - p) / 3 - 1 = (4 - p) / 3 by ring]
    field_simp [hpm1.ne']
  have hmu_match : muFn N = (7 * E - 6 * (T * S)) / (3 * N) := by
    rw [hTS_eq]; dsimp only [muFn, E]
    have hNsp : N ^ ((7 - p) / 3) = N ^ ((4 - p) / 3) * N := by
      conv_lhs => rw [show (7 - p) / 3 = (4 - p) / 3 + 1 by ring]
      rw [Real.rpow_add hN, Real.rpow_one]
    rw [hNsp]; field_simp [hpm1.ne', hN.ne']; ring
  have hcoef_pos : 0 < c0 * ((7 - p) / (3 * (p - 1))) := mul_pos hc0 (div_pos (by linarith) (by linarith))
  have hmu_neg : muFn N < 0 := by
    dsimp only [muFn]
    have hpos : 0 < c0 * ((7 - p) / (3 * (p - 1))) * N ^ ((4 - p) / 3) * T ^ p := by positivity
    linarith
  have hd : HasDerivAt muFn (((4 - p) / 3) * muFn N / N) N := by
    have hpow := Real.hasDerivAt_rpow_const (x := N) (p := (4 - p) / 3) (Or.inl hN.ne')
    have hmul := (hpow.const_mul (-c0 * ((7 - p) / (3 * (p - 1))))).mul_const (T ^ p)
    convert hmul using 1
    dsimp only [muFn]
    have hsp : N ^ ((4 - p) / 3) = N ^ (((4 - p) / 3) - 1) * N := by
      conv_lhs => rw [show (4 - p) / 3 = (((4 - p) / 3) - 1) + 1 by ring]
      rw [Real.rpow_add hN, Real.rpow_one]
    rw [hsp]; field_simp [hN.ne']
  have hmuN_neg : muFn N / N < 0 := div_neg_of_neg_of_pos hmu_neg hN
  have hmul_eq : ((4 - p) / 3) * muFn N / N = ((4 - p) / 3) * (muFn N / N) := by ring
  refine And.intro hd_F_T (And.intro hleg (And.intro hd_F_N (And.intro hmu_match
    (And.intro hmu_neg (And.intro hd (And.intro ?_ ?_))))))
  { rw [hmul_eq]
    constructor
    { intro hlt
      have hpos : 0 < (4 - p) / 3 := by nlinarith
      linarith }
    { intro hp4; exact mul_neg_of_pos_of_neg (by linarith) hmuN_neg } }
  { rw [hmul_eq]
    constructor
    { intro hgt
      have hneg : (4 - p) / 3 < 0 := by nlinarith
      linarith }
    { intro hp4; exact mul_pos_of_neg_of_neg (by linarith) hmuN_neg } }

/-- **Bare BFSS Three-Way Evaporation Trichotomy (Heating / Isothermal / Cooling)**:
Under the planar 't Hooft `lambda^(1/3)` differential law with `E > 0`, `N > 0`, `beta > 0`,
`0 < cEff < 7`, `dN < 0`, and emitted energy `dE_out = -eps * dN` (so `dE = -dE_out = eps * dN`),
define the critical escape energy per D0-brane `epsStar = ((7 - cEff) / 3) * (E / N) > 0`. Then:
1. Exact identity `cEff * (dbeta / beta) = (-dN / E) * (eps - epsStar)`;
2. `eps < epsStar <-> dbeta / beta < 0` (heating);
3. `eps = epsStar <-> dbeta / beta = 0` (exact isothermal evaporation consistent with energy conservation);
4. `epsStar < eps <-> 0 < dbeta / beta` (cooling). -/
theorem bare_bfss_three_way_evaporation_trichotomy
    (N E dN dE dbeta beta cEff eps : Real)
    (hN : 0 < N) (hE : 0 < E) (hbeta : 0 < beta) (hc0 : 0 < cEff) (hc7 : cEff < 7)
    (hLaw : dE / E = ((7 - cEff) / 3) * (dN / N) - cEff * (dbeta / beta))
    (hdN : dN < 0) (hCons : dE = eps * dN) :
    let epsStar : Real := ((7 - cEff) / 3) * (E / N)
    0 < epsStar /\
    (0 < eps -> 0 < -eps * dN) /\
    cEff * (dbeta / beta) = (-dN / E) * (eps - epsStar) /\
    (eps < epsStar <-> dbeta / beta < 0) /\
    (eps = epsStar <-> dbeta / beta = 0) /\
    (epsStar < eps <-> 0 < dbeta / beta) /\
    (dbeta / beta < 0 <-> dbeta < 0) /\
    (dbeta / beta = 0 <-> dbeta = 0) /\
    (0 < dbeta / beta <-> 0 < dbeta) := by
  intro epsStar
  have hepsStar_pos : 0 < epsStar := mul_pos (by linarith) (div_pos hE hN)
  have hpref_pos : 0 < -dN / E := div_pos (by linarith) hE
  have hid : cEff * (dbeta / beta) = (-dN / E) * (eps - epsStar) := by
    have h1 : cEff * (dbeta / beta) = ((7 - cEff) / 3) * (dN / N) - dE / E := by linarith
    rw [h1, hCons]
    dsimp only [epsStar]
    field_simp [hN.ne', hE.ne']; ring
  have hheat : eps < epsStar <-> dbeta / beta < 0 := by
    constructor
    { intro hlt
      have hneg : cEff * (dbeta / beta) < 0 := by rw [hid]; exact mul_neg_of_pos_of_neg hpref_pos (by linarith)
      nlinarith }
    { intro hdb
      have hneg : (-dN / E) * (eps - epsStar) < 0 := by rw [<- hid]; exact mul_neg_of_pos_of_neg hc0 hdb
      nlinarith }
  have hiso : eps = epsStar <-> dbeta / beta = 0 := by
    constructor
    { intro heq
      have h0 : cEff * (dbeta / beta) = 0 := by rw [hid, heq, sub_self, mul_zero]
      exact (mul_eq_zero.mp h0).resolve_left hc0.ne' }
    { intro hdb
      have h0 : (-dN / E) * (eps - epsStar) = 0 := by rw [<- hid, hdb, mul_zero]
      have hsub := (mul_eq_zero.mp h0).resolve_left hpref_pos.ne'
      linarith }
  have hcool : epsStar < eps <-> 0 < dbeta / beta := by
    constructor
    { intro hgt
      have hpos : 0 < cEff * (dbeta / beta) := by rw [hid]; exact mul_pos hpref_pos (by linarith)
      nlinarith }
    { intro hdb
      have hpos : 0 < (-dN / E) * (eps - epsStar) := by rw [<- hid]; exact mul_pos hc0 hdb
      nlinarith }
  have hsign_lt : dbeta / beta < 0 <-> dbeta < 0 := by
    constructor
    { intro h; have h1 := mul_neg_of_neg_of_pos h hbeta
      have hc : dbeta / beta * beta = dbeta := by field_simp [hbeta.ne']
      linarith }
    { intro h; exact div_neg_of_neg_of_pos h hbeta }
  have hsign_eq : dbeta / beta = 0 <-> dbeta = 0 := by
    constructor
    { intro h; exact (div_eq_zero_iff.mp h).resolve_right hbeta.ne' }
    { intro h; rw [h, zero_div] }
  have hsign_gt : 0 < dbeta / beta <-> 0 < dbeta := by
    constructor
    { intro h; have h1 := mul_pos h hbeta
      have hc : dbeta / beta * beta = dbeta := by field_simp [hbeta.ne']
      linarith }
    { intro h; exact div_pos h hbeta }
  exact And.intro hepsStar_pos (And.intro (fun heps => by nlinarith)
    (And.intro hid (And.intro hheat (And.intro hiso (And.intro hcool
      (And.intro hsign_lt (And.intro hsign_eq hsign_gt)))))))

/-- **Fixed-`g_YM^2` 10D IMSY Grand-Canonical Thermodynamics & Negative D0 Chemical Potential**:
Exact `HasDerivAt` proofs of `dS/dE = 1/T`, `dS/dN = (1/2) S/N > 0`, `mu_D0 = -(7/9) E/N < 0`,
and Helmholtz match `(dF/dN)_T = mu_D0`. -/
theorem imsy10d_grand_canonical_thermo_and_d0_chempot
    (cE N T : Real) (hcE : 0 < cE) (hN : 0 < N) (hT : 0 < T) :
    let cS := (14 / 9 : Real) * cE ^ (5 / 14 : Real)
    let E := cE * N ^ (7 / 5 : Real) * T ^ (14 / 5 : Real)
    let Sfn : Real -> Real -> Real := fun n e => cS * n ^ (1 / 2 : Real) * e ^ (9 / 14 : Real)
    let S := Sfn N E
    let mu := -(7 / 9 : Real) * (E / N)
    HasDerivAt (fun E' => Sfn N E') ((9 / 14 : Real) * S / E) E /\
    HasDerivAt (fun N' => Sfn N' E) ((1 / 2 : Real) * S / N) N /\
    (9 / 14 : Real) * cS * N ^ (1 / 2 : Real) * E ^ (-5 / 14 : Real) = Inv.inv T /\
    -((1 / 2 : Real) * S / N) / ((9 / 14 : Real) * S / E) = mu /\
    mu < 0 /\
    HasDerivAt (fun N' => -(5 / 9 : Real) * cE * N' ^ (7 / 5 : Real) * T ^ (14 / 5 : Real)) mu N := by
  intro cS E Sfn S mu
  have hcS_pos : 0 < cS := mul_pos (by norm_num) (Real.rpow_pos_of_pos hcE _)
  have hE_pos : 0 < E := by
    dsimp only [E]; have := Real.rpow_pos_of_pos hN (7 / 5 : Real); have := Real.rpow_pos_of_pos hT (14 / 5 : Real); positivity
  have hS_pos : 0 < S := by
    dsimp only [S, Sfn]; have := Real.rpow_pos_of_pos hN (1 / 2 : Real); have := Real.rpow_pos_of_pos hE_pos (9 / 14 : Real); positivity
  have hdE : HasDerivAt (fun E' => Sfn N E') ((9 / 14 : Real) * S / E) E := by
    have hmul := (Real.hasDerivAt_rpow_const (x := E) (p := (9 / 14 : Real)) (Or.inl hE_pos.ne')).const_mul (cS * N ^ (1 / 2 : Real))
    convert hmul using 1
    dsimp only [S, Sfn]
    have hsp : E ^ (9 / 14 : Real) = E ^ ((9 / 14 : Real) - 1) * E := by
      conv_lhs => rw [show (9 / 14 : Real) = ((9 / 14 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hE_pos, Real.rpow_one]
    rw [hsp]; field_simp [hE_pos.ne']
  have hdN : HasDerivAt (fun N' => Sfn N' E) ((1 / 2 : Real) * S / N) N := by
    have hmul := ((Real.hasDerivAt_rpow_const (x := N) (p := (1 / 2 : Real)) (Or.inl hN.ne')).const_mul cS).mul_const (E ^ (9 / 14 : Real))
    convert hmul using 1
    dsimp only [S, Sfn]
    have hsp : N ^ (1 / 2 : Real) = N ^ ((1 / 2 : Real) - 1) * N := by
      conv_lhs => rw [show (1 / 2 : Real) = ((1 / 2 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hN, Real.rpow_one]
    rw [hsp]; field_simp [hN.ne']
  have hbeta : (9 / 14 : Real) * cS * N ^ (1 / 2 : Real) * E ^ (-5 / 14 : Real) = Inv.inv T := by
    dsimp only [cS, E]
    have hNpow : 0 < N ^ (7 / 5 : Real) := Real.rpow_pos_of_pos hN _
    have hTpow : 0 < T ^ (14 / 5 : Real) := Real.rpow_pos_of_pos hT _
    rw [Real.mul_rpow (mul_pos hcE hNpow).le hTpow.le, Real.mul_rpow hcE.le hNpow.le,
      <- Real.rpow_mul hN.le, <- Real.rpow_mul hT.le]
    have he1 : (7 / 5 : Real) * (-5 / 14 : Real) = -(1 / 2 : Real) := by norm_num
    have he2 : (14 / 5 : Real) * (-5 / 14 : Real) = -1 := by norm_num
    rw [he1, he2, Real.rpow_neg_one]
    have hc1 : cE ^ (5 / 14 : Real) * cE ^ (-5 / 14 : Real) = 1 := by rw [<- Real.rpow_add hcE]; norm_num
    have hN1 : N ^ (1 / 2 : Real) * N ^ (-(1 / 2 : Real)) = 1 := by rw [<- Real.rpow_add hN]; norm_num
    calc (9 / 14 : Real) * ((14 / 9 : Real) * cE ^ (5 / 14 : Real)) * N ^ (1 / 2 : Real) *
          (cE ^ (-5 / 14 : Real) * N ^ (-(1 / 2 : Real)) * Inv.inv T)
        = (cE ^ (5 / 14 : Real) * cE ^ (-5 / 14 : Real)) * (N ^ (1 / 2 : Real) * N ^ (-(1 / 2 : Real))) * Inv.inv T := by ring
      _ = Inv.inv T := by rw [hc1, hN1, one_mul, one_mul]
  have hmu_eq : -((1 / 2 : Real) * S / N) / ((9 / 14 : Real) * S / E) = mu := by
    dsimp only [mu]; field_simp [hS_pos.ne', hN.ne', hE_pos.ne']; ring
  have hmu_neg : mu < 0 := by dsimp only [mu]; linarith [div_pos hE_pos hN]
  have hdF : HasDerivAt (fun N' => -(5 / 9 : Real) * cE * N' ^ (7 / 5 : Real) * T ^ (14 / 5 : Real)) mu N := by
    have hmul := ((Real.hasDerivAt_rpow_const (x := N) (p := (7 / 5 : Real)) (Or.inl hN.ne')).const_mul (-(5 / 9 : Real) * cE)).mul_const (T ^ (14 / 5 : Real))
    convert hmul using 1
    dsimp only [mu, E]
    have hsp : N ^ (7 / 5 : Real) = N ^ ((7 / 5 : Real) - 1) * N := by
      conv_lhs => rw [show (7 / 5 : Real) = ((7 / 5 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hN, Real.rpow_one]
    rw [hsp]; field_simp [hN.ne']
  exact And.intro hdE (And.intro hdN (And.intro hbeta (And.intro hmu_eq (And.intro hmu_neg hdF))))

/-- **2-Channel Inverse-Temperature Inversion Law & Critical Ratio `rCrit = (7/5) E/N`**:
Exact `HasDerivAt` proves `dbeta / beta = -(5/14) dE/E + (1/2) dN/N`, separating evaporative cooling
(`dE/dN > (7/5) E/N`) from D0-driven heating (`dE/dN < (7/5) E/N`). -/
theorem imsy10d_two_channel_beta_inversion_and_critical_ratio
    (cS : Real) (hcS : 0 < cS) (N E : Real -> Real) (t dN dE : Real)
    (hNt : 0 < N t) (hEt : 0 < E t)
    (hdN : HasDerivAt N dN t) (hdE : HasDerivAt E dE t) :
    let betaFn : Real -> Real := fun tau => (9 / 14 : Real) * cS * (N tau) ^ (1 / 2 : Real) * (E tau) ^ (-5 / 14 : Real)
    let beta := betaFn t
    let logRate := -(5 / 14 : Real) * (dE / E t) + (1 / 2 : Real) * (dN / N t)
    let rCrit := (7 / 5 : Real) * (E t / N t)
    0 < beta /\
    HasDerivAt betaFn (beta * logRate) t /\
    rCrit = (9 / 5 : Real) * abs (-(7 / 9 : Real) * (E t / N t)) /\
    (dN < 0 -> (logRate < 0 <-> dE / dN < rCrit)) /\
    (dN < 0 -> (0 < logRate <-> rCrit < dE / dN)) /\
    (dN < 0 -> (logRate = 0 <-> dE / dN = rCrit)) := by
  intro betaFn beta logRate rCrit
  have hb_pos : 0 < beta := by
    dsimp only [beta, betaFn]; have := Real.rpow_pos_of_pos hNt (1 / 2 : Real); have := Real.rpow_pos_of_pos hEt (-5 / 14 : Real); positivity
  have hd_Npow : HasDerivAt (fun tau => (N tau) ^ (1 / 2 : Real))
      ((1 / 2 : Real) * (N t) ^ ((1 / 2 : Real) - 1) * dN) t :=
    (Real.hasDerivAt_rpow_const (x := N t) (p := (1 / 2 : Real)) (Or.inl hNt.ne')).comp t hdN
  have hd_Epow : HasDerivAt (fun tau => (E tau) ^ (-5 / 14 : Real))
      ((-5 / 14 : Real) * (E t) ^ ((-5 / 14 : Real) - 1) * dE) t :=
    (Real.hasDerivAt_rpow_const (x := E t) (p := (-5 / 14 : Real)) (Or.inl hEt.ne')).comp t hdE
  have hd_beta : HasDerivAt betaFn (beta * logRate) t := by
    convert (hd_Npow.const_mul ((9 / 14 : Real) * cS)).mul hd_Epow using 1
    dsimp only [beta, betaFn, logRate]
    have hNs : (N t) ^ (1 / 2 : Real) = (N t) ^ ((1 / 2 : Real) - 1) * N t := by
      conv_lhs => rw [show (1 / 2 : Real) = ((1 / 2 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hNt, Real.rpow_one]
    have hEs : (E t) ^ (-5 / 14 : Real) = (E t) ^ ((-5 / 14 : Real) - 1) * E t := by
      conv_lhs => rw [show (-5 / 14 : Real) = ((-5 / 14 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hEt, Real.rpow_one]
    rw [hNs, hEs]; field_simp [hNt.ne', hEt.ne']; ring
  have hrcrit : rCrit = (9 / 5 : Real) * abs (-(7 / 9 : Real) * (E t / N t)) := by
    dsimp only [rCrit]
    have hneg : -(7 / 9 : Real) * (E t / N t) < 0 := by linarith [div_pos hEt hNt]
    rw [abs_of_neg hneg]; ring
  have hfac : forall _ : dN < 0, logRate = (5 * dN / (14 * E t)) * (rCrit - dE / dN) := fun hdNn => by
    dsimp only [logRate, rCrit]; field_simp [hEt.ne', hNt.ne', hdNn.ne]; ring
  refine And.intro hb_pos (And.intro hd_beta (And.intro hrcrit (And.intro ?_ (And.intro ?_ ?_))))
  { intro hdNn; rw [hfac hdNn]
    have hc : 5 * dN / (14 * E t) < 0 := div_neg_of_neg_of_pos (by linarith) (by positivity)
    constructor <;> intro h <;> nlinarith }
  { intro hdNn; rw [hfac hdNn]
    have hc : 5 * dN / (14 * E t) < 0 := div_neg_of_neg_of_pos (by linarith) (by positivity)
    constructor <;> intro h <;> nlinarith }
  { intro hdNn; rw [hfac hdNn]
    have hc : Ne (5 * dN / (14 * E t)) 0 := (div_neg_of_neg_of_pos (by linarith) (by positivity)).ne
    constructor
    { intro h; cases mul_eq_zero.mp h with | inl h0 => exact absurd h0 hc | inr h0 => linarith }
    { intro h; rw [h, sub_self, mul_zero] } }

/-- **Fixed-`N` Truncation Blindness Contrast**:
Setting `dN = 0` forces `dbeta/beta > 0` (cooling) for every `dE < 0`, whereas D0-brane emission
`dN < 0` with `-(7/5)(E/N)(-dN) < dE` strictly heats (`dbeta/beta < 0`). -/
theorem fixed_n_blind_to_d0_heating_contrast
    (N E dE dN : Real) (hN : 0 < N) (hE : 0 < E) :
    (dE < 0 -> 0 < -(5 / 14 : Real) * (dE / E) + (1 / 2 : Real) * ((0 : Real) / N)) /\
    (dN < 0 -> -(7 / 5 : Real) * (E / N) * (-dN) < dE ->
      -(5 / 14 : Real) * (dE / E) + (1 / 2 : Real) * (dN / N) < 0) := by
  constructor
  { intro hdE; simp only [zero_div, mul_zero, add_zero]; linarith [div_neg_of_neg_of_pos hdE hE] }
  { intro _ hdE
    have h1 : -(5 / 14 : Real) * (dE / E) < -(5 / 14 : Real) * (-(7 / 5 : Real) * (E / N) * (-dN) / E) := by
      linarith [div_lt_div_of_pos_right hdE hE]
    have h2 : -(5 / 14 : Real) * (-(7 / 5 : Real) * (E / N) * (-dN) / E) + (1 / 2 : Real) * (dN / N) = 0 := by
      field_simp [hE.ne', hN.ne']; ring
    linarith }

/-- **Homogeneous Power-Law Entropy Hessian Determinant & Exact 2D Ruppeiner Flatness**:
For `S(N, E) = C N^a E^b` (`a != 0, b != 0, 1 - a - b != 0`), exact `HasDerivAt` through 3rd order,
Levi-Civita connection equations, Riemann components `R^0_{101} = R^1_{101} = 0`, and Ruppeiner 3x3
curvature determinant `R(N, E) = 0`. -/
theorem homogeneous_powerlaw_hessian_det_and_ruppeiner_flatness
    (C a b N E : Real) (hC : 0 < C) (hN : 0 < N) (hE : 0 < E)
    (ha : Ne a 0) (hb : Ne b 0) (hnonext : Ne (1 - a - b) 0) :
    let Sfn : Real -> Real -> Real := fun n e => C * n ^ a * e ^ b
    let S := Sfn N E
    let g11 := -a * (a - 1) * S / N ^ 2
    let g12 := -a * b * S / (N * E)
    let g22 := -b * (b - 1) * S / E ^ 2
    let s111 := a * (a - 1) * (a - 2) * S / N ^ 3
    let s112 := a * (a - 1) * b * S / (N ^ 2 * E)
    let s122 := a * b * (b - 1) * S / (N * E ^ 2)
    let s222 := b * (b - 1) * (b - 2) * S / E ^ 3
    let detG := g11 * g22 - g12 ^ 2
    let a1 := a + b - 1
    let gam0_00 : Real -> Real -> Real := fun n _ => (a - 1) * (a * b - (a - 2) * (b - 1)) / (2 * n * a1)
    let gam0_01 : Real -> Real -> Real := fun _ e => b * (b - 1) / (2 * e * a1)
    let gam0_11 : Real -> Real -> Real := fun n e => n * b * (1 - b) / (2 * e ^ 2 * a1)
    let gam1_00 : Real -> Real -> Real := fun n e => e * a * (1 - a) / (2 * n ^ 2 * a1)
    let gam1_01 : Real -> Real -> Real := fun n _ => a * (a - 1) / (2 * n * a1)
    let gam1_11 : Real -> Real -> Real := fun _ e => (b - 1) * (a * b - (a - 1) * (b - 2)) / (2 * e * a1)
    HasDerivAt (fun n => Sfn n E) (a * S / N) N /\
    HasDerivAt (fun e => Sfn N e) (b * S / E) E /\
    detG = a * b * (1 - a - b) * S ^ 2 / (N ^ 2 * E ^ 2) /\
    Ne detG 0 /\
    (g11 * gam0_00 N E + g12 * gam1_00 N E = -(1 / 2 : Real) * s111 /\
     g12 * gam0_00 N E + g22 * gam1_00 N E = -(1 / 2 : Real) * s112 /\
     g11 * gam0_01 N E + g12 * gam1_01 N E = -(1 / 2 : Real) * s112 /\
     g12 * gam0_01 N E + g22 * gam1_01 N E = -(1 / 2 : Real) * s122 /\
     g11 * gam0_11 N E + g12 * gam1_11 N E = -(1 / 2 : Real) * s122 /\
     g12 * gam0_11 N E + g22 * gam1_11 N E = -(1 / 2 : Real) * s222) /\
    HasDerivAt (fun n => gam0_11 n E) (b * (1 - b) / (2 * E ^ 2 * a1)) N /\
    HasDerivAt (fun e => gam0_01 N e) (-(b * (b - 1) / (2 * E ^ 2 * a1))) E /\
    (b * (1 - b) / (2 * E ^ 2 * a1) - (-(b * (b - 1) / (2 * E ^ 2 * a1))) +
      (gam0_00 N E * gam0_11 N E + gam0_01 N E * gam1_11 N E -
       gam0_01 N E * gam0_01 N E - gam0_11 N E * gam1_01 N E)) = 0 /\
    (gam1_00 N E * gam0_11 N E + gam1_01 N E * gam1_11 N E -
     gam1_01 N E * gam0_01 N E - gam1_11 N E * gam1_01 N E) = 0 /\
    (-g11 * (s112 * s222 - s122 ^ 2) - (-g12) * (s111 * s222 - s112 * s122) +
     (-g22) * (s111 * s122 - s112 ^ 2)) = 0 := by
  intro Sfn S g11 g12 g22 s111 s112 s122 s222 detG a1 gam0_00 gam0_01 gam0_11 gam1_00 gam1_01 gam1_11
  have hS_pos : 0 < S := by
    dsimp only [S, Sfn]; have := Real.rpow_pos_of_pos hN a; have := Real.rpow_pos_of_pos hE b; positivity
  have ha1_ne : Ne a1 0 := fun h => hnonext (by dsimp only [a1] at h; linarith)
  have hdN : HasDerivAt (fun n => Sfn n E) (a * S / N) N := by
    have hmul := ((Real.hasDerivAt_rpow_const (x := N) (p := a) (Or.inl hN.ne')).const_mul C).mul_const (E ^ b)
    convert hmul using 1
    dsimp only [S, Sfn]
    have hsp : N ^ a = N ^ (a - 1) * N := by
      conv_lhs => rw [show a = (a - 1) + 1 by ring]; rw [Real.rpow_add hN, Real.rpow_one]
    rw [hsp]; field_simp [hN.ne']
  have hdE : HasDerivAt (fun e => Sfn N e) (b * S / E) E := by
    have hmul := (Real.hasDerivAt_rpow_const (x := E) (p := b) (Or.inl hE.ne')).const_mul (C * N ^ a)
    convert hmul using 1
    dsimp only [S, Sfn]
    have hsp : E ^ b = E ^ (b - 1) * E := by
      conv_lhs => rw [show b = (b - 1) + 1 by ring]; rw [Real.rpow_add hE, Real.rpow_one]
    rw [hsp]; field_simp [hE.ne']
  have hdet : detG = a * b * (1 - a - b) * S ^ 2 / (N ^ 2 * E ^ 2) := by
    dsimp only [detG, g11, g12, g22]; field_simp [hN.ne', hE.ne']; ring
  have hdet_ne : Ne detG 0 := by
    rw [hdet]
    exact div_ne_zero (mul_ne_zero (mul_ne_zero (mul_ne_zero ha hb) hnonext) (pow_ne_zero 2 hS_pos.ne'))
      (mul_ne_zero (pow_ne_zero 2 hN.ne') (pow_ne_zero 2 hE.ne'))
  have hLC :
      g11 * gam0_00 N E + g12 * gam1_00 N E = -(1 / 2 : Real) * s111 /\
      g12 * gam0_00 N E + g22 * gam1_00 N E = -(1 / 2 : Real) * s112 /\
      g11 * gam0_01 N E + g12 * gam1_01 N E = -(1 / 2 : Real) * s112 /\
      g12 * gam0_01 N E + g22 * gam1_01 N E = -(1 / 2 : Real) * s122 /\
      g11 * gam0_11 N E + g12 * gam1_11 N E = -(1 / 2 : Real) * s122 /\
      g12 * gam0_11 N E + g22 * gam1_11 N E = -(1 / 2 : Real) * s222 := by
    refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))) <;>
    { dsimp only [g11, g12, g22, s111, s112, s122, s222, gam0_00, gam0_01, gam0_11, gam1_00, gam1_01, gam1_11]
      field_simp [hN.ne', hE.ne', ha1_ne]; dsimp only [a1]; ring }
  have hd_g011 : HasDerivAt (fun n => gam0_11 n E) (b * (1 - b) / (2 * E ^ 2 * a1)) N := by
    dsimp only [gam0_11]
    have hlin : HasDerivAt (fun n : Real => n * (b * (1 - b) / (2 * E ^ 2 * a1)))
        (1 * (b * (1 - b) / (2 * E ^ 2 * a1))) N := (hasDerivAt_id N).mul_const _
    convert hlin using 1
    { ext n; ring }
    { ring }
  have hd_g001 : HasDerivAt (fun e => gam0_01 N e) (-(b * (b - 1) / (2 * E ^ 2 * a1))) E := by
    dsimp only [gam0_01]
    have hmul := (hasDerivAt_inv hE.ne').const_mul (b * (b - 1) / (2 * a1))
    convert hmul using 1
    { ext e; rw [div_eq_mul_inv, div_eq_mul_inv, mul_inv, mul_inv, mul_inv]; ring }
    { field_simp [hE.ne', ha1_ne] }
  have hR0 :
      (b * (1 - b) / (2 * E ^ 2 * a1) - (-(b * (b - 1) / (2 * E ^ 2 * a1))) +
        (gam0_00 N E * gam0_11 N E + gam0_01 N E * gam1_11 N E -
         gam0_01 N E * gam0_01 N E - gam0_11 N E * gam1_01 N E)) = 0 := by
    dsimp only [gam0_00, gam0_01, gam0_11, gam1_01, gam1_11, a1]
    field_simp [hN.ne', hE.ne', ha1_ne]; ring
  have hR1 :
      (gam1_00 N E * gam0_11 N E + gam1_01 N E * gam1_11 N E -
       gam1_01 N E * gam0_01 N E - gam1_11 N E * gam1_01 N E) = 0 := by
    dsimp only [gam0_01, gam0_11, gam1_00, gam1_01, gam1_11, a1]
    field_simp [hN.ne', hE.ne', ha1_ne]; ring
  have hdet3 :
      (-g11 * (s112 * s222 - s122 ^ 2) - (-g12) * (s111 * s222 - s112 * s122) +
       (-g22) * (s111 * s122 - s112 ^ 2)) = 0 := by
    dsimp only [g11, g12, g22, s111, s112, s122, s222]; field_simp [hN.ne', hE.ne']; ring
  exact And.intro hdN (And.intro hdE (And.intro hdet (And.intro hdet_ne
    (And.intro hLC (And.intro hd_g011 (And.intro hd_g001 (And.intro hR0 (And.intro hR1 hdet3))))))))

/-- **10D IMSY Negative Compressibility, Strict Superadditivity & Fission Deficit**:
Proves `(d mu_D0 / dN)_T < 0`, strict superadditivity `S(N1, E1) + S(N2, E2) < S(N1 + N2, E1 + E2)`,
and symmetric fission entropy deficit `1 - 2^(-1/7) > 1/11`. -/
theorem imsy10d_neg_compressibility_superadditivity_and_fission_deficit
    (cE cS N T N1 N2 E1 E2 : Real)
    (hcE : 0 < cE) (hcS : 0 < cS) (hN : 0 < N) (hT : 0 < T)
    (hN1 : 0 < N1) (hN2 : 0 < N2) (hE1 : 0 < E1) (hE2 : 0 < E2) :
    let Sfn : Real -> Real -> Real := fun n e => cS * n ^ (1 / 2 : Real) * e ^ (9 / 14 : Real)
    let muT : Real -> Real := fun n => -(7 / 9 : Real) * cE * n ^ (2 / 5 : Real) * T ^ (14 / 5 : Real)
    HasDerivAt muT ((2 / 5 : Real) * muT N / N) N /\
    (2 / 5 : Real) * muT N / N < 0 /\
    Sfn N1 E1 + Sfn N2 E2 < Sfn (N1 + N2) (E1 + E2) /\
    (Sfn N E1 - 2 * Sfn (N / 2) (E1 / 2)) / Sfn N E1 = 1 - (2 : Real) ^ (-(1 / 7 : Real)) /\
    (1 / 11 : Real) < 1 - (2 : Real) ^ (-(1 / 7 : Real)) := by
  intro Sfn muT
  have hd_mu : HasDerivAt muT ((2 / 5 : Real) * muT N / N) N := by
    have hmul := ((Real.hasDerivAt_rpow_const (x := N) (p := (2 / 5 : Real)) (Or.inl hN.ne')).const_mul (-(7 / 9 : Real) * cE)).mul_const (T ^ (14 / 5 : Real))
    convert hmul using 1
    dsimp only [muT]
    have hsp : N ^ (2 / 5 : Real) = N ^ ((2 / 5 : Real) - 1) * N := by
      conv_lhs => rw [show (2 / 5 : Real) = ((2 / 5 : Real) - 1) + 1 by ring]
      rw [Real.rpow_add hN, Real.rpow_one]
    rw [hsp]; field_simp [hN.ne']
  have hcomp_neg : (2 / 5 : Real) * muT N / N < 0 := by
    dsimp only [muT]
    have := Real.rpow_pos_of_pos hN (2 / 5 : Real)
    have := Real.rpow_pos_of_pos hT (14 / 5 : Real)
    have hpos : 0 < (7 / 9 : Real) * cE * N ^ (2 / 5 : Real) * T ^ (14 / 5 : Real) := by positivity
    exact div_neg_of_neg_of_pos (by linarith) hN
  have hsuper : Sfn N1 E1 + Sfn N2 E2 < Sfn (N1 + N2) (E1 + E2) := by
    have hNsum : 0 < N1 + N2 := add_pos hN1 hN2
    have hEsum : 0 < E1 + E2 := add_pos hE1 hE2
    let u1 := N1 / (N1 + N2); let u2 := N2 / (N1 + N2)
    let v1 := E1 / (E1 + E2); let v2 := E2 / (E1 + E2)
    have hstep : forall {u v : Real}, 0 < u -> u < 1 -> 0 < v -> v < 1 ->
        u ^ (1 / 2 : Real) * v ^ (9 / 14 : Real) < (7 / 16 : Real) * u + (9 / 16 : Real) * v := by
      intro u v hu hu1 hv hv1
      let x := u ^ (7 / 16 : Real) * v ^ (9 / 16 : Real)
      have hx_pos : 0 < x := mul_pos (Real.rpow_pos_of_pos hu _) (Real.rpow_pos_of_pos hv _)
      have hx_le : x <= (7 / 16 : Real) * u + (9 / 16 : Real) * v :=
        weighted_am_gm_two hu hv (by norm_num) (by norm_num) (by norm_num)
      have hx_pow_lt : x ^ (8 / 7 : Real) < x := by
        simpa using Real.rpow_lt_rpow_of_exponent_gt hx_pos (by linarith : x < 1) (by norm_num : (1 : Real) < 8 / 7)
      have hx_eq : x ^ (8 / 7 : Real) = u ^ (1 / 2 : Real) * v ^ (9 / 14 : Real) := by
        dsimp only [x]
        rw [Real.mul_rpow (Real.rpow_pos_of_pos hu _).le (Real.rpow_pos_of_pos hv _).le,
          <- Real.rpow_mul hu.le, <- Real.rpow_mul hv.le]; norm_num
      linarith
    have h1 := hstep (div_pos hN1 hNsum) ((div_lt_one hNsum).mpr (by linarith))
      (div_pos hE1 hEsum) ((div_lt_one hEsum).mpr (by linarith))
    have h2 := hstep (div_pos hN2 hNsum) ((div_lt_one hNsum).mpr (by linarith))
      (div_pos hE2 hEsum) ((div_lt_one hEsum).mpr (by linarith))
    have hu_sum : u1 + u2 = 1 := by dsimp only [u1, u2]; rw [<- add_div, div_self hNsum.ne']
    have hv_sum : v1 + v2 = 1 := by dsimp only [v1, v2]; rw [<- add_div, div_self hEsum.ne']
    have hSsum_pos : 0 < Sfn (N1 + N2) (E1 + E2) := by
      dsimp only [Sfn]; have := Real.rpow_pos_of_pos hNsum (1 / 2 : Real); have := Real.rpow_pos_of_pos hEsum (9 / 14 : Real); positivity
    have hmul := mul_lt_mul_of_pos_left (by linarith : u1 ^ (1 / 2 : Real) * v1 ^ (9 / 14 : Real) + u2 ^ (1 / 2 : Real) * v2 ^ (9 / 14 : Real) < 1) hSsum_pos
    rw [mul_one] at hmul
    have hterm : forall {n e : Real}, 0 < n -> 0 < e ->
        Sfn (N1 + N2) (E1 + E2) * ((n / (N1 + N2)) ^ (1 / 2 : Real) * (e / (E1 + E2)) ^ (9 / 14 : Real)) = Sfn n e := by
      intro n e hn he; dsimp only [Sfn]
      rw [Real.div_rpow hn.le hNsum.le, Real.div_rpow he.le hEsum.le]
      field_simp [(Real.rpow_pos_of_pos hNsum (1 / 2 : Real)).ne', (Real.rpow_pos_of_pos hEsum (9 / 14 : Real)).ne']
    rw [mul_add, hterm hN1 hE1, hterm hN2 hE2] at hmul
    exact hmul
  have hfission_eq : (Sfn N E1 - 2 * Sfn (N / 2) (E1 / 2)) / Sfn N E1 = 1 - (2 : Real) ^ (-(1 / 7 : Real)) := by
    have hS_pos : 0 < Sfn N E1 := by
      dsimp only [Sfn]; have := Real.rpow_pos_of_pos hN (1 / 2 : Real); have := Real.rpow_pos_of_pos hE1 (9 / 14 : Real); positivity
    have hhalf : 2 * Sfn (N / 2) (E1 / 2) = (2 : Real) ^ (-(1 / 7 : Real)) * Sfn N E1 := by
      dsimp only [Sfn]
      rw [Real.div_rpow hN.le (by norm_num), Real.div_rpow hE1.le (by norm_num)]
      have h2a : (2 : Real) ^ (1 / 2 : Real) * (2 : Real) ^ (9 / 14 : Real) = (2 : Real) ^ (8 / 7 : Real) := by
        rw [<- Real.rpow_add (by norm_num : (0 : Real) < 2)]; norm_num
      have h2b : (2 : Real) / (2 : Real) ^ (8 / 7 : Real) = (2 : Real) ^ (-(1 / 7 : Real)) := by
        rw [show (2 : Real) / (2 : Real) ^ (8 / 7 : Real) = (2 : Real) ^ (1 : Real) / (2 : Real) ^ (8 / 7 : Real) by rw [Real.rpow_one],
          <- Real.rpow_sub (by norm_num : (0 : Real) < 2)]; norm_num
      have hne1 : Ne ((2 : Real) ^ (1 / 2 : Real)) 0 := (Real.rpow_pos_of_pos (by norm_num) _).ne'
      have hne2 : Ne ((2 : Real) ^ (9 / 14 : Real)) 0 := (Real.rpow_pos_of_pos (by norm_num) _).ne'
      calc 2 * (cS * (N ^ (1 / 2 : Real) / 2 ^ (1 / 2 : Real)) * (E1 ^ (9 / 14 : Real) / 2 ^ (9 / 14 : Real)))
          = (2 / (2 ^ (1 / 2 : Real) * 2 ^ (9 / 14 : Real))) * (cS * N ^ (1 / 2 : Real) * E1 ^ (9 / 14 : Real)) := by field_simp [hne1, hne2]
        _ = (2 : Real) ^ (-(1 / 7 : Real)) * (cS * N ^ (1 / 2 : Real) * E1 ^ (9 / 14 : Real)) := by rw [h2a, h2b]
    rw [hhalf]; field_simp [hS_pos.ne']
  have hfission_lb : (1 / 11 : Real) < 1 - (2 : Real) ^ (-(1 / 7 : Real)) := by
    have hpow : ((2 : Real) ^ (-(1 / 7 : Real))) ^ (7 : Nat) < (10 / 11 : Real) ^ (7 : Nat) := by
      have hl : ((2 : Real) ^ (-(1 / 7 : Real))) ^ (7 : Nat) = 1 / 2 := by
        rw [<- Real.rpow_natCast, <- Real.rpow_mul (by norm_num : (0 : Real) <= 2)]; norm_num
      rw [hl]; norm_num
    have hlt : (2 : Real) ^ (-(1 / 7 : Real)) < 10 / 11 := by
      by_contra hge; push Not at hge
      have hle := pow_le_pow_nonneg (by norm_num : (0 : Real) <= 10 / 11) hge 7
      linarith
    linarith
  exact And.intro hd_mu (And.intro hcomp_neg (And.intro hsuper (And.intro hfission_eq hfission_lb)))

/-- **Extensive Ideal-Gas Flat Additive Contrast (`a + b = 1`)**:
Extensive entropy has vanishing Hessian determinant, exact degree-1 homogeneity, zero fission deficit,
and exact additivity on proportional subsystems. -/
theorem extensive_ideal_gas_flat_additive_contrast
    (C a b N E lam k : Real) (hN : 0 < N) (hE : 0 < E) (hlam : 0 < lam) (hk : 0 < k)
    (hext : a + b = 1) :
    let Sfn : Real -> Real -> Real := fun n e => C * n ^ a * e ^ b
    a * b * (1 - a - b) * (Sfn N E) ^ 2 / (N ^ 2 * E ^ 2) = 0 /\
    Sfn (lam * N) (lam * E) = lam * Sfn N E /\
    2 * Sfn (N / 2) (E / 2) = Sfn N E /\
    Sfn N E + Sfn (k * N) (k * E) = Sfn (N + k * N) (E + k * E) := by
  intro Sfn
  have hdet0 : a * b * (1 - a - b) * (Sfn N E) ^ 2 / (N ^ 2 * E ^ 2) = 0 := by
    rw [show 1 - a - b = 0 by linarith]; simp
  have hhom : forall {m : Real}, 0 < m -> Sfn (m * N) (m * E) = m * Sfn N E := by
    intro m hm; dsimp only [Sfn]
    rw [Real.mul_rpow hm.le hN.le, Real.mul_rpow hm.le hE.le]
    have hm1 : m ^ a * m ^ b = m := by rw [<- Real.rpow_add hm, hext, Real.rpow_one]
    calc C * (m ^ a * N ^ a) * (m ^ b * E ^ b) = (m ^ a * m ^ b) * (C * N ^ a * E ^ b) := by ring
      _ = m * (C * N ^ a * E ^ b) := by rw [hm1]
  have hfiss : 2 * Sfn (N / 2) (E / 2) = Sfn N E := by
    rw [show N / 2 = (1 / 2 : Real) * N by ring, show E / 2 = (1 / 2 : Real) * E by ring,
      hhom (by norm_num : (0 : Real) < 1 / 2)]; ring
  have hadd : Sfn N E + Sfn (k * N) (k * E) = Sfn (N + k * N) (E + k * E) := by
    rw [show N + k * N = (1 + k) * N by ring, show E + k * E = (1 + k) * E by ring,
      hhom hk, hhom (by linarith : 0 < 1 + k)]; ring
  exact And.intro hdet0 (And.intro (hhom hlam) (And.intro hfiss hadd))

/-- **KMS Detailed Balance Implies Exact Trace Preservation & Gibbs Stationarity**:
Both for general `n`-level Davies-Spohn generators and the explicit `2 x 2` matrix Lindblad dissipator. -/
theorem kms_detailed_balance_implies_gibbs_stationarity
    {n : Nat} (rateW : Fin n -> Fin n -> Real) (E : Fin n -> Real) (beta Z omega rDown : Real)
    (hZ : 0 < Z)
    (hKMS : forall i j : Fin n, rateW j i = Real.exp (-beta * (E j - E i)) * rateW i j) :
    let piEq : Fin n -> Real := fun i => Real.exp (-beta * E i) / Z
    let Ldown : Matrix (Fin 2) (Fin 2) Real := Matrix.of (fun i j => if i = 0 /\ j = 1 then 1 else 0)
    let Lup : Matrix (Fin 2) (Fin 2) Real := Matrix.of (fun i j => if i = 1 /\ j = 0 then 1 else 0)
    let rUp := Real.exp (-beta * omega) * rDown
    let Z2 := 1 + Real.exp (-beta * omega)
    let rhoB : Matrix (Fin 2) (Fin 2) Real :=
      Matrix.of (fun i j => if i = 0 /\ j = 0 then 1 / Z2 else if i = 1 /\ j = 1 then Real.exp (-beta * omega) / Z2 else 0)
    let lindblad : Matrix (Fin 2) (Fin 2) Real -> Matrix (Fin 2) (Fin 2) Real := fun rho =>
      HSMul.hSMul rDown (Ldown * rho * Ldown.transpose - HSMul.hSMul (1 / 2 : Real) (Ldown.transpose * Ldown * rho + rho * (Ldown.transpose * Ldown))) +
      HSMul.hSMul rUp (Lup * rho * Lup.transpose - HSMul.hSMul (1 / 2 : Real) (Lup.transpose * Lup * rho + rho * (Lup.transpose * Lup)))
    (forall i : Fin n, 0 < piEq i) /\
    (forall p : Fin n -> Real, Finset.sum Finset.univ (fun i => daviesSpohnRateOp rateW p i) = 0) /\
    (forall i : Fin n, daviesSpohnRateOp rateW piEq i = 0) /\
    (forall rho : Matrix (Fin 2) (Fin 2) Real, Matrix.trace (lindblad rho) = 0) /\
    lindblad rhoB = 0 := by
  intro piEq Ldown Lup rUp Z2 rhoB lindblad
  have hpi_pos : forall i : Fin n, 0 < piEq i := fun i => div_pos (Real.exp_pos _) hZ
  have htrace_n : forall p : Fin n -> Real, Finset.sum Finset.univ (fun i => daviesSpohnRateOp rateW p i) = 0 := by
    intro p; dsimp only [daviesSpohnRateOp]; simp_rw [Finset.sum_sub_distrib]; rw [Finset.sum_comm]; exact sub_self _
  have hstat_n : forall i : Fin n, daviesSpohnRateOp rateW piEq i = 0 := by
    intro i; dsimp only [daviesSpohnRateOp, piEq]
    apply Finset.sum_eq_zero; intro j _
    rw [hKMS i j]
    have hexp : Real.exp (-beta * (E j - E i)) * Real.exp (-beta * E i) = Real.exp (-beta * E j) := by
      rw [<- Real.exp_add]; congr 1; ring
    have hmul : Real.exp (-beta * (E j - E i)) * rateW i j * (Real.exp (-beta * E i) / Z) =
        rateW i j * (Real.exp (-beta * E j) / Z) := by
      calc Real.exp (-beta * (E j - E i)) * rateW i j * (Real.exp (-beta * E i) / Z)
          = rateW i j * ((Real.exp (-beta * (E j - E i)) * Real.exp (-beta * E i)) / Z) := by ring
        _ = rateW i j * (Real.exp (-beta * E j) / Z) := by rw [hexp]
    linarith
  have hmat_tr : forall rho : Matrix (Fin 2) (Fin 2) Real, Matrix.trace (lindblad rho) = 0 := by
    have htr_l : forall L rho : Matrix (Fin 2) (Fin 2) Real,
        Matrix.trace (L * rho * L.transpose - HSMul.hSMul (1 / 2 : Real) (L.transpose * L * rho + rho * (L.transpose * L))) = 0 := by
      intro L rho
      rw [Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_add, smul_eq_mul,
        Matrix.mul_assoc L rho L.transpose, Matrix.trace_mul_comm L (rho * L.transpose),
        Matrix.mul_assoc rho L.transpose L, Matrix.trace_mul_comm (L.transpose * L) rho]; ring
    intro rho; dsimp only [lindblad]
    rw [Matrix.trace_add, Matrix.trace_smul, Matrix.trace_smul, htr_l Ldown rho, htr_l Lup rho, smul_zero, smul_zero, add_zero]
  have hmat0 : lindblad rhoB = 0 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [lindblad, Ldown, Lup, rhoB, rUp, Matrix.mul_apply, Fin.sum_univ_two] <;> ring
  exact And.intro hpi_pos (And.intro htrace_n (And.intro hstat_n (And.intro hmat_tr hmat0)))

/-- **Spohn Entropy Production Non-Negativity & Gibbs Equilibrium Vanishing**:
Under KMS detailed balance, `spohnEntropyProd rateW piEq p` equals a non-negative Schnakenberg sum
`>= 0` and vanishes at `p = piEq`. -/
theorem spohn_entropy_production_nonneg_and_gibbs_zero
    {n : Nat} (rateW : Fin n -> Fin n -> Real) (piEq p : Fin n -> Real)
    (hW : forall i j, 0 <= rateW i j) (hpi : forall i, 0 < piEq i) (hp : forall i, 0 < p i)
    (hDB : forall i j, rateW i j * piEq j = rateW j i * piEq i) :
    (forall a b : Real, 0 < a -> 0 < b ->
      0 <= (a - b) * (Real.log a - Real.log b) /\ ((a - b) * (Real.log a - Real.log b) = 0 <-> a = b)) /\
    spohnEntropyProd rateW piEq p =
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
        rateW i j * piEq j * (p j / piEq j - p i / piEq i) * (Real.log (p j / piEq j) - Real.log (p i / piEq i)))) /\
    0 <= spohnEntropyProd rateW piEq p /\
    spohnEntropyProd rateW piEq piEq = 0 := by
  have hmono : forall a b : Real, 0 < a -> 0 < b ->
      0 <= (a - b) * (Real.log a - Real.log b) /\ ((a - b) * (Real.log a - Real.log b) = 0 <-> a = b) := by
    intro a b ha hb
    constructor
    { cases le_total a b with
      | inl hab => exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr hab) (sub_nonpos.mpr (Real.log_le_log ha hab))
      | inr hba => exact mul_nonneg (sub_nonneg.mpr hba) (sub_nonneg.mpr (Real.log_le_log hb hba)) }
    { constructor
      { intro h0; cases mul_eq_zero.mp h0 with
        | inl hsub => linarith
        | inr hlog => exact Real.log_injOn_pos ha hb (sub_eq_zero.mp hlog) }
      { intro hab; rw [hab, sub_self, zero_mul] } }
  have hsym : spohnEntropyProd rateW piEq p =
      (1 / 2 : Real) * Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
        rateW i j * piEq j * (p j / piEq j - p i / piEq i) * (Real.log (p j / piEq j) - Real.log (p i / piEq i)))) := by
    have hA : spohnEntropyProd rateW piEq p =
        -(Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
          rateW i j * piEq j * (p j / piEq j - p i / piEq i) * Real.log (p i / piEq i)))) := by
      dsimp only [spohnEntropyProd, daviesSpohnRateOp]; congr 1
      refine Finset.sum_congr rfl (fun i _ => ?_)
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl (fun j _ => ?_)
      have hrew : rateW i j * p j - rateW j i * p i = rateW i j * piEq j * (p j / piEq j - p i / piEq i) := by
        have h1 : rateW i j * piEq j * (p j / piEq j) = rateW i j * p j := by field_simp [(hpi j).ne']
        have h2 : rateW i j * piEq j * (p i / piEq i) = rateW j i * p i := by rw [hDB i j]; field_simp [(hpi i).ne']
        linarith
      rw [hrew]
    have hB : spohnEntropyProd rateW piEq p =
        Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
          rateW i j * piEq j * (p j / piEq j - p i / piEq i) * Real.log (p j / piEq j))) := by
      rw [hA, Finset.sum_comm, <- Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl (fun i _ => ?_)
      rw [<- Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl (fun j _ => by rw [hDB j i]; ring)
    have h2 : 2 * spohnEntropyProd rateW piEq p =
        Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
          rateW i j * piEq j * (p j / piEq j - p i / piEq i) * (Real.log (p j / piEq j) - Real.log (p i / piEq i)))) := by
      calc 2 * spohnEntropyProd rateW piEq p
          = spohnEntropyProd rateW piEq p + spohnEntropyProd rateW piEq p := by ring
        _ = (Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
              rateW i j * piEq j * (p j / piEq j - p i / piEq i) * Real.log (p j / piEq j)))) -
            (Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
              rateW i j * piEq j * (p j / piEq j - p i / piEq i) * Real.log (p i / piEq i)))) := by
            rw [sub_eq_add_neg, <- hB, <- hA]
        _ = Finset.sum Finset.univ (fun i : Fin n => Finset.sum Finset.univ (fun j : Fin n =>
              rateW i j * piEq j * (p j / piEq j - p i / piEq i) * (Real.log (p j / piEq j) - Real.log (p i / piEq i)))) := by
            rw [<- Finset.sum_sub_distrib]
            refine Finset.sum_congr rfl (fun i _ => ?_)
            rw [<- Finset.sum_sub_distrib]
            refine Finset.sum_congr rfl (fun j _ => by ring)
    linarith
  have hnn : 0 <= spohnEntropyProd rateW piEq p := by
    rw [hsym]
    refine mul_nonneg (by norm_num) (Finset.sum_nonneg (fun i _ => Finset.sum_nonneg (fun j _ => ?_)))
    have h1 := mul_nonneg (hW i j) (hpi j).le
    have h2 := (hmono (p j / piEq j) (p i / piEq i) (div_pos (hp j) (hpi j)) (div_pos (hp i) (hpi i))).1
    have hassoc : rateW i j * piEq j * (p j / piEq j - p i / piEq i) * (Real.log (p j / piEq j) - Real.log (p i / piEq i)) =
        (rateW i j * piEq j) * ((p j / piEq j - p i / piEq i) * (Real.log (p j / piEq j) - Real.log (p i / piEq i))) := by ring
    rw [hassoc]; exact mul_nonneg h1 h2
  have hzero : spohnEntropyProd rateW piEq piEq = 0 := by
    dsimp only [spohnEntropyProd]
    have h0 : Finset.sum Finset.univ (fun i : Fin n => daviesSpohnRateOp rateW piEq i * Real.log (piEq i / piEq i)) = 0 :=
      Finset.sum_eq_zero (fun i _ => by rw [div_self (hpi i).ne', Real.log_one, mul_zero])
    rw [h0, neg_zero]
  exact And.intro hmono (And.intro hsym (And.intro hnn hzero))

/-- **Broken KMS Detailed Balance Strictly Negative Spohn Production Contrast**:
Whenever `rUp != exp(-beta omega) rDown`, there exists a strictly positive normalized 2-level state
with strictly negative Spohn entropy production. -/
theorem non_kms_detailed_balance_neg_sigma_contrast
    (beta omega rDown rUp : Real) (hrDown : 0 < rDown) (hrUp : 0 < rUp)
    (hbroken : Ne rUp (Real.exp (-beta * omega) * rDown)) :
    let rateW : Fin 2 -> Fin 2 -> Real := fun i j =>
      if i = 0 /\ j = 1 then rDown else if i = 1 /\ j = 0 then rUp else 0
    let Z2 := 1 + Real.exp (-beta * omega)
    let piEq : Fin 2 -> Real := fun i => if i = 0 then 1 / Z2 else Real.exp (-beta * omega) / Z2
    Exists fun p : Fin 2 -> Real =>
      (forall i, 0 < p i) /\ Finset.sum Finset.univ p = 1 /\ spohnEntropyProd rateW piEq p < 0 := by
  intro rateW Z2 piEq
  set rKMS : Real := Real.exp (-beta * omega)
  set rStat : Real := rUp / rDown
  have hrKMS_pos : 0 < rKMS := Real.exp_pos _
  have hrStat_pos : 0 < rStat := div_pos hrUp hrDown
  have hne : Ne rStat rKMS := fun heq => hbroken ((div_eq_iff hrDown.ne').mp heq)
  let rMid : Real := (rKMS + rStat) / 2
  have hrMid_pos : 0 < rMid := by positivity
  have h1pr : 0 < 1 + rMid := by linarith
  let p : Fin 2 -> Real := fun i => if i = 0 then 1 / (1 + rMid) else rMid / (1 + rMid)
  refine Exists.intro p (And.intro ?_ (And.intro ?_ ?_))
  { intro i; fin_cases i
    { change 0 < (if (0 : Fin 2) = 0 then 1 / (1 + rMid) else rMid / (1 + rMid)); simp only [ite_true]; exact div_pos one_pos h1pr }
    { change 0 < (if (1 : Fin 2) = 0 then 1 / (1 + rMid) else rMid / (1 + rMid))
      simp only [show Ne (1 : Fin 2) 0 by decide, ite_false]; exact div_pos hrMid_pos h1pr } }
  { simp [p, Fin.sum_univ_two]; field_simp [h1pr.ne'] }
  { have hZ2_pos : 0 < Z2 := by dsimp only [Z2]; linarith
    have hspohn : spohnEntropyProd rateW piEq p =
        rDown * (1 / (1 + rMid)) * (rMid - rStat) * Real.log (rMid / rKMS) := by
      dsimp only [spohnEntropyProd, daviesSpohnRateOp, rateW, piEq, p]
      simp only [Fin.sum_univ_two, Fin.isValue, show Ne (1 : Fin 2) 0 by decide, show Ne (0 : Fin 2) 1 by decide,
        true_and, false_and, and_true, and_false, ite_true, ite_false, zero_mul, sub_zero, zero_add, add_zero]
      have hlog1 : Real.log (1 / (1 + rMid) / (1 / Z2)) - Real.log (rMid / (1 + rMid) / (rKMS / Z2)) = -Real.log (rMid / rKMS) := by
        have hpA : 0 < 1 / (1 + rMid) / (1 / Z2) := by positivity
        have hpB : 0 < rMid / (1 + rMid) / (rKMS / Z2) := by positivity
        rw [<- Real.log_div hpA.ne' hpB.ne']
        have hrat : (1 / (1 + rMid) / (1 / Z2)) / (rMid / (1 + rMid) / (rKMS / Z2)) = Inv.inv (rMid / rKMS) := by
          field_simp [h1pr.ne', hZ2_pos.ne', hrMid_pos.ne', hrKMS_pos.ne']
        rw [hrat, Real.log_inv]
      have hrUp_eq : rUp = rStat * rDown := by dsimp only [rStat]; field_simp [hrDown.ne']
      have hKMS_def : Real.exp (-beta * omega) = rKMS := rfl
      rw [hKMS_def]
      calc -((rDown * (rMid / (1 + rMid)) - rUp * (1 / (1 + rMid))) * Real.log (1 / (1 + rMid) / (1 / Z2)) +
            (rUp * (1 / (1 + rMid)) - rDown * (rMid / (1 + rMid))) * Real.log (rMid / (1 + rMid) / (rKMS / Z2)))
          = -(rDown * (rMid / (1 + rMid)) - rUp * (1 / (1 + rMid))) *
            (Real.log (1 / (1 + rMid) / (1 / Z2)) - Real.log (rMid / (1 + rMid) / (rKMS / Z2))) := by ring
        _ = -(rDown * (rMid / (1 + rMid)) - rUp * (1 / (1 + rMid))) * (-Real.log (rMid / rKMS)) := by rw [hlog1]
        _ = rDown * (1 / (1 + rMid)) * (rMid - rStat) * Real.log (rMid / rKMS) := by rw [hrUp_eq]; field_simp [h1pr.ne']
    rw [hspohn]
    have hpref : 0 < rDown * (1 / (1 + rMid)) := by positivity
    cases lt_or_gt_of_ne hne with
    | inl hlt =>
      have h1 : 0 < rMid - rStat := by dsimp only [rMid]; linarith
      have h2 : rMid / rKMS < 1 := (div_lt_one hrKMS_pos).mpr (by dsimp only [rMid]; linarith)
      nlinarith [mul_pos hpref h1, Real.log_neg (div_pos hrMid_pos hrKMS_pos) h2]
    | inr hgt =>
      have h1 : rMid - rStat < 0 := by dsimp only [rMid]; linarith
      have h2 : 1 < rMid / rKMS := (one_lt_div hrKMS_pos).mpr (by dsimp only [rMid]; linarith)
      nlinarith [mul_neg_of_pos_of_neg hpref h1, Real.log_pos h2] }

/-! ## Part III: Singlet `SO(9)` Quadrupole Vanishing, Free-ETH Capacity, Haag & SUSY Pairing -/

/-- **Exact `SO(9)` Singlet Wigner-Eckart Quadrupole Annihilation (`Pi_{J=0} Q_{12} Pi_{J=0} = 0`)**:
For the `SO(9)` traceless symmetric `44`-plet (`44`-dimensional irreducible representation) quadrupole
generator `Q_{12} = E_{01} + E_{10}`:
1. Construct the explicit `9 x 9` rotation `R12(pi/2)` in the `(0, 1)` plane (`e0 |-> e1, e1 |-> -e0`):
   `R12 * R12^T = I_9`, `R12^T * R12 = I_9`, and `R12 * Q12 * R12^T = -Q12`;
2. Abstract Wigner-Eckart singlet annihilation: for ANY complex `n x n` observable `Q`, unitary `U`,
   and `U`-invariant singlet projector `Pi` (`U * Pi = Pi` and `Pi * U^H = Pi`),
   if `U * Q * U^H = -Q` then `Pi * Q * Pi = 0` identically. -/
theorem singlet_quadrupole_wigner_eckart_vanishing :
    let rot12 : Matrix (Fin 9) (Fin 9) Real := Matrix.of (fun i j =>
      if i = 0 /\ j = 1 then -1
      else if i = 1 /\ j = 0 then 1
      else if i = j /\ Ne i 0 /\ Ne i 1 then 1
      else 0)
    let quad12 : Matrix (Fin 9) (Fin 9) Real := Matrix.of (fun i j =>
      if (i = 0 /\ j = 1) \/ (i = 1 /\ j = 0) then 1 else 0)
    rot12 * rot12.transpose = 1 /\
    rot12.transpose * rot12 = 1 /\
    rot12.det = 1 /\
    rot12 * quad12 * rot12.transpose = -quad12 /\
    (forall {n : Nat} (U Q Pi : Matrix (Fin n) (Fin n) Complex),
      U.conjTranspose * U = 1 ->
      U * Q * U.conjTranspose = -Q ->
      U * Pi = Pi ->
      Pi * U.conjTranspose = Pi ->
      Pi * Q * Pi = 0) := by
  intro rot12 quad12
  have hrrT : rot12 * rot12.transpose = 1 := by
    ext i j
    rw [Matrix.mul_apply, Matrix.one_apply]
    have hterm : forall k : Fin 9, rot12 i k * rot12.transpose k j =
        if (i = 0 /\ k = 1) then (if j = 0 then 1 else 0)
        else if (i = 1 /\ k = 0) then (if j = 1 then 1 else 0)
        else if (Ne i 0 /\ Ne i 1 /\ k = i) then (if j = i then 1 else 0)
        else 0 := by
      intro k
      simp only [Matrix.transpose_apply, rot12, Matrix.of_apply]
      by_cases hi0 : i = 0
      { subst hi0; by_cases hk1 : k = 1
        { subst hk1; by_cases hj0 : j = 0 <;> simp [hj0] }
        { simp [hk1] } }
      { by_cases hi1 : i = 1
        { subst hi1; by_cases hk0 : k = 0
          { subst hk0; by_cases hj1 : j = 1 <;> simp [hj1] }
          { simp [hk0] } }
        { by_cases hki : k = i
          { subst hki; by_cases hji : j = k
            { subst hji; simp [hi0, hi1] }
            { have hkj : Ne k j := Ne.symm hji
              by_cases hj0 : j = 0
              { subst hj0; simp [hi0, hi1, hji] }
              { by_cases hj1 : j = 1
                { subst hj1; simp [hi0, hi1, hji] }
                { simp [hi0, hi1, hj0, hj1, hji] } } } }
          { have hik : Ne i k := Ne.symm hki; simp [hi0, hi1, hki, hik] } } }
    simp_rw [hterm]
    by_cases hi0 : i = 0
    { subst hi0; rw [Finset.sum_eq_single (1 : Fin 9)]
      { by_cases hj0 : j = 0 <;> simp [hj0, eq_comm] }
      { intro k _ hk1; simp [hk1] }
      { intro h; exact absurd (Finset.mem_univ _) h } }
    { by_cases hi1 : i = 1
      { subst hi1; rw [Finset.sum_eq_single (0 : Fin 9)]
        { by_cases hj1 : j = 1 <;> simp [hj1, eq_comm] }
        { intro k _ hk0; simp [hk0] }
        { intro h; exact absurd (Finset.mem_univ _) h } }
      { rw [Finset.sum_eq_single i]
        { by_cases hji : j = i <;> simp [hi0, hi1, hji, Ne.symm] }
        { intro k _ hki; simp [hi0, hi1, hki] }
        { intro h; exact absurd (Finset.mem_univ _) h } } }
  have hrTr : rot12.transpose * rot12 = 1 := by
    ext i j
    rw [Matrix.mul_apply, Matrix.one_apply]
    have hterm : forall k : Fin 9, rot12.transpose i k * rot12 k j =
        if (i = 0 /\ k = 1) then (if j = 0 then 1 else 0)
        else if (i = 1 /\ k = 0) then (if j = 1 then 1 else 0)
        else if (Ne i 0 /\ Ne i 1 /\ k = i) then (if j = i then 1 else 0)
        else 0 := by
      intro k
      simp only [Matrix.transpose_apply, rot12, Matrix.of_apply]
      by_cases hi0 : i = 0
      { subst hi0; by_cases hk1 : k = 1
        { subst hk1; by_cases hj0 : j = 0 <;> simp [hj0] }
        { by_cases hk0 : k = 0 <;> simp [hk0, hk1] } }
      { by_cases hi1 : i = 1
        { subst hi1; by_cases hk0 : k = 0
          { subst hk0; by_cases hj1 : j = 1 <;> simp [hj1] }
          { by_cases hk1 : k = 1 <;> simp [hk0, hk1] } }
        { by_cases hki : k = i
          { subst hki; by_cases hji : j = k
            { subst hji; simp [hi0, hi1] }
            { have hkj : Ne k j := Ne.symm hji; simp [hi0, hi1, hkj, hji] } }
          { simp [hi0, hi1, hki] } } }
    simp_rw [hterm]
    by_cases hi0 : i = 0
    { subst hi0; rw [Finset.sum_eq_single (1 : Fin 9)]
      { by_cases hj0 : j = 0 <;> simp [hj0, eq_comm] }
      { intro k _ hk1; simp [hk1] }
      { intro h; exact absurd (Finset.mem_univ _) h } }
    { by_cases hi1 : i = 1
      { subst hi1; rw [Finset.sum_eq_single (0 : Fin 9)]
        { by_cases hj1 : j = 1 <;> simp [hj1, eq_comm] }
        { intro k _ hk0; simp [hk0] }
        { intro h; exact absurd (Finset.mem_univ _) h } }
      { rw [Finset.sum_eq_single i]
        { by_cases hji : j = i <;> simp [hi0, hi1, hji, Ne.symm] }
        { intro k _ hki; simp [hi0, hi1, hki] }
        { intro h; exact absurd (Finset.mem_univ _) h } } }
  have hflip : rot12 * quad12 * rot12.transpose = -quad12 := by
    have hrq : rot12 * quad12 = Matrix.of (fun i j : Fin 9 =>
        if i = 0 /\ j = 0 then (-1 : Real) else if i = 1 /\ j = 1 then 1 else 0) := by
      ext i j; rw [Matrix.mul_apply, Matrix.of_apply]
      have hterm : forall k : Fin 9, rot12 i k * quad12 k j =
          if i = 0 /\ k = 1 /\ j = 0 then (-1 : Real) else if i = 1 /\ k = 0 /\ j = 1 then 1 else 0 := by
        intro k; simp only [rot12, quad12, Matrix.of_apply]
        by_cases hi0 : i = 0
        { subst hi0; by_cases hk1 : k = 1
          { subst hk1; by_cases hj0 : j = 0 <;> simp [hj0] }
          { simp [hk1] } }
        { by_cases hi1 : i = 1
          { subst hi1; by_cases hk0 : k = 0
            { subst hk0; by_cases hj1 : j = 1 <;> simp [hj1] }
            { simp [hk0] } }
          { by_cases hki : k = i
            { subst hki; simp [hi0, hi1] }
            { have hik : Ne i k := Ne.symm hki; simp [hi0, hi1, hik] } } }
      simp_rw [hterm]
      by_cases hi0 : i = 0
      { subst hi0; rw [Finset.sum_eq_single (1 : Fin 9)]
        { by_cases hj0 : j = 0 <;> simp [hj0] }
        { intro k _ hk1; simp [hk1] }
        { intro h; exact absurd (Finset.mem_univ _) h } }
      { by_cases hi1 : i = 1
        { subst hi1; rw [Finset.sum_eq_single (0 : Fin 9)]
          { by_cases hj1 : j = 1 <;> simp [hj1] }
          { intro k _ hk0; simp [hk0] }
          { intro h; exact absurd (Finset.mem_univ _) h } }
        { simp [hi0, hi1] } }
    rw [hrq]
    ext i j; rw [Matrix.mul_apply, Matrix.neg_apply]; simp only [Matrix.of_apply]
    have hterm : forall k : Fin 9,
        (if i = 0 /\ k = 0 then (-1 : Real) else if i = 1 /\ k = 1 then 1 else 0) * rot12.transpose k j =
        if (i = 0 /\ k = 0 /\ j = 1) \/ (i = 1 /\ k = 1 /\ j = 0) then (-1 : Real) else 0 := by
      intro k; simp only [Matrix.transpose_apply, rot12, Matrix.of_apply]
      by_cases hi0 : i = 0
      { subst hi0; by_cases hk0 : k = 0
        { subst hk0; by_cases hj1 : j = 1
          { subst hj1; simp }
          { by_cases hj0 : j = 0 <;> simp [hj0, hj1] } }
        { simp [hk0] } }
      { by_cases hi1 : i = 1
        { subst hi1; by_cases hk1 : k = 1
          { subst hk1; by_cases hj0 : j = 0
            { subst hj0; simp }
            { by_cases hj1 : j = 1 <;> simp [hj0, hj1] } }
          { simp [hk1] } }
        { simp [hi0, hi1] } }
    simp_rw [hterm]
    by_cases hi0 : i = 0
    { subst hi0; rw [Finset.sum_eq_single (0 : Fin 9)]
      { by_cases hj1 : j = 1 <;> simp [quad12, hj1] }
      { intro k _ hk0; simp [hk0] }
      { intro h; exact absurd (Finset.mem_univ _) h } }
    { by_cases hi1 : i = 1
      { subst hi1; rw [Finset.sum_eq_single (1 : Fin 9)]
        { by_cases hj0 : j = 0 <;> simp [quad12, hj0] }
        { intro k _ hk1; simp [hk1] }
        { intro h; exact absurd (Finset.mem_univ _) h } }
      { simp [quad12, hi0, hi1] } }
  have hdet1 : rot12.det = 1 := by
    let e : Equiv (Sum (Fin 2) (Fin 7)) (Fin 9) :=
      { toFun := Sum.elim (fun i => Fin.mk i.1 (by omega)) (fun j => Fin.mk (j.1 + 2) (by omega))
        invFun := fun k => if h : k.1 < 2 then Sum.inl (Fin.mk k.1 h) else Sum.inr (Fin.mk (k.1 - 2) (by omega))
        left_inv := by
          intro x; cases x with
          | inl i => simp [i.2]
          | inr j => simp [show Not (j.1 + 2 < 2) by omega]
        right_inv := by
          intro k; by_cases h : k.1 < 2
          { simp [h] }
          { simp [h]; ext; dsimp only; omega } }
    let r2 : Matrix (Fin 2) (Fin 2) Real :=
      Matrix.of (fun i j => if i = 0 /\ j = 1 then -1 else if i = 1 /\ j = 0 then 1 else 0)
    let blk : Matrix (Sum (Fin 2) (Fin 7)) (Sum (Fin 2) (Fin 7)) Real :=
      Matrix.fromBlocks r2 0 0 (1 : Matrix (Fin 7) (Fin 7) Real)
    have hreidx : rot12 = Matrix.reindex e e blk := by
      ext i j
      rw [Matrix.reindex_apply, Matrix.submatrix_apply]
      dsimp only [rot12, blk, r2, e]
      fin_cases i <;> fin_cases j <;> simp
    rw [hreidx, Matrix.det_reindex_self]
    dsimp only [blk]
    simp [Matrix.det_fin_two, r2]
  refine And.intro hrrT (And.intro hrTr (And.intro hdet1 (And.intro hflip ?_)))
  intro n U Q Pi hUHU hQ hUPi hPiUH
  have hPiU : Pi * U = Pi := by
    calc Pi * U = (Pi * U.conjTranspose) * U := by rw [hPiUH]
      _ = Pi * (U.conjTranspose * U) := Matrix.mul_assoc Pi U.conjTranspose U
      _ = Pi := by rw [hUHU, Matrix.mul_one]
  have hUHPi : U.conjTranspose * Pi = Pi := by
    calc U.conjTranspose * Pi = U.conjTranspose * (U * Pi) := by rw [hUPi]
      _ = (U.conjTranspose * U) * Pi := (Matrix.mul_assoc U.conjTranspose U Pi).symm
      _ = Pi := by rw [hUHU, Matrix.one_mul]
  have hneg : Pi * Q * Pi = -(Pi * Q * Pi) := by
    calc Pi * Q * Pi = (Pi * U) * Q * (U.conjTranspose * Pi) := by rw [hPiU, hUHPi]
      _ = Pi * (U * Q * U.conjTranspose) * Pi := by simp [Matrix.mul_assoc]
      _ = Pi * (-Q) * Pi := by rw [hQ]
      _ = -(Pi * Q * Pi) := by simp
  ext i j
  have hij : (Pi * Q * Pi) i j = -((Pi * Q * Pi) i j) := by
    have h := congrFun (congrFun hneg i) j
    simpa [Matrix.neg_apply] using h
  have h2 : (2 : Complex) * (Pi * Q * Pi) i j = 0 := by
    calc (2 : Complex) * (Pi * Q * Pi) i j = (Pi * Q * Pi) i j + (Pi * Q * Pi) i j := by ring
      _ = (Pi * Q * Pi) i j + -((Pi * Q * Pi) i j) := by conv_rhs => rw [<- hij]
      _ = 0 := add_neg_cancel _
  exact (mul_eq_zero.mp h2).resolve_left (by norm_num)

/-- **Quadrupole Normalization Conversion Exact Factor `(1 - N^(-2))` & Traceless Projection Pythagoras**:
1. For any `N >= 1` and `A : Matrix (Fin N) (Fin N) Complex`, subtracting the trace part
   `Atr = A - (Tr(A) / N) I_N` obeys exact Frobenius Pythagoras `||Atr||_F^2 = ||A||_F^2 - |Tr(A)|^2 / N`;
2. Converting between full `U(N)` trace normalization `N^2` and traceless `SU(N)` adjoint dimension
   `N^2 - 1` multiplies variances by `(N^2 - 1) / N^2 = 1 - 1 / N^2 in [3/4, 1)` for all `N >= 2`,
   tending to `1` as `N -> inf`. -/
theorem quadrupole_normalization_conversion_exact :
    (forall {N : Nat}, 1 <= N -> forall A : Matrix (Fin N) (Fin N) Complex,
      let mu : Complex := A.trace / (N : Complex)
      let Atr : Matrix (Fin N) (Fin N) Complex := A - HSMul.hSMul mu (1 : Matrix (Fin N) (Fin N) Complex)
      Atr.trace = 0 /\
      ymFrobSq Atr = ymFrobSq A - Complex.normSq A.trace / (N : Real)) /\
    (forall N : Nat, 2 <= N ->
      (((N : Real) ^ 2 - 1) / (N : Real) ^ 2 = 1 - 1 / (N : Real) ^ 2) /\
      (3 / 4 : Real) <= ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 /\
      ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 < 1) /\
    Tendsto (fun N : Nat => ((N : Real) ^ 2 - 1) / (N : Real) ^ 2) atTop (nhds 1) := by
  have hproj : forall {N : Nat}, 1 <= N -> forall A : Matrix (Fin N) (Fin N) Complex,
      let mu : Complex := A.trace / (N : Complex)
      let Atr : Matrix (Fin N) (Fin N) Complex := A - HSMul.hSMul mu (1 : Matrix (Fin N) (Fin N) Complex)
      Atr.trace = 0 /\
      ymFrobSq Atr = ymFrobSq A - Complex.normSq A.trace / (N : Real) := by
    intro N hN A mu Atr
    have hNR : (0 : Real) < (N : Real) := by exact_mod_cast hN
    have hNC : Ne (N : Complex) 0 := by exact_mod_cast hNR.ne'
    have htr0 : Atr.trace = 0 := by
      dsimp only [Atr, mu]
      rw [Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_one, Fintype.card_fin, smul_eq_mul]
      field_simp [hNC]; ring
    have hpyth : ymFrobSq Atr = ymFrobSq A - Complex.normSq A.trace / (N : Real) := by
      dsimp only [ymFrobSq, Atr]
      have hdiag : forall i j : Fin N,
          Complex.normSq ((A - HSMul.hSMul mu (1 : Matrix (Fin N) (Fin N) Complex)) i j) =
            Complex.normSq (A i j) +
            if i = j then (-2 * (star (A i i) * mu).re + Complex.normSq mu) else 0 := by
        intro i j
        by_cases hij : i = j
        { subst hij
          simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one,
            ite_true, Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.star_def,
            Complex.mul_re, Complex.conj_re, Complex.conj_im]; ring }
        { simp [Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_ne hij, hij] }
      simp_rw [hdiag, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
      rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      have hsum_re : Finset.sum Finset.univ (fun i : Fin N => -2 * (star (A i i) * mu).re) =
          -2 * (star A.trace * mu).re := by
        rw [<- Finset.mul_sum]
        congr 1
        rw [Matrix.trace, star_sum, Finset.sum_mul, Complex.re_sum]
        rfl
      rw [hsum_re]
      have hmu_prod : (star A.trace * mu).re = Complex.normSq A.trace / (N : Real) := by
        dsimp only [mu]
        have h1 : star A.trace * (A.trace / (N : Complex)) = ((Complex.normSq A.trace / (N : Real) : Real) : Complex) := by
          rw [mul_div_assoc', Complex.star_def, Complex.conj_mul', Complex.ofReal_div, Complex.ofReal_natCast,
            <- Complex.ofReal_pow, Complex.normSq_eq_norm_sq]
        rw [h1, Complex.ofReal_re]
      have hmu_nsq : Complex.normSq mu = Complex.normSq A.trace / (N : Real) ^ 2 := by
        dsimp only [mu]
        rw [Complex.normSq_div, Complex.normSq_natCast, <- sq]
      rw [hmu_prod, hmu_nsq]
      field_simp [hNR.ne']; ring
    exact And.intro htr0 hpyth
  have hall : forall N : Nat, 2 <= N ->
      (((N : Real) ^ 2 - 1) / (N : Real) ^ 2 = 1 - 1 / (N : Real) ^ 2) /\
      (3 / 4 : Real) <= ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 /\
      ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 < 1 := by
    intro N hN
    have hN2 : (2 : Real) <= (N : Real) := by exact_mod_cast hN
    have hNsq : (4 : Real) <= (N : Real) ^ 2 := by nlinarith
    have hNpos : (0 : Real) < (N : Real) ^ 2 := by linarith
    have heq : ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 = 1 - 1 / (N : Real) ^ 2 := by
      field_simp [hNpos.ne']
    have hlo : (3 / 4 : Real) <= ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 := by
      rw [heq]
      have hinv : 1 / (N : Real) ^ 2 <= 1 / 4 := one_div_le_one_div_of_le (by norm_num) hNsq
      linarith
    have hhi : ((N : Real) ^ 2 - 1) / (N : Real) ^ 2 < 1 := by
      rw [heq]; linarith [div_pos one_pos hNpos]
    exact And.intro heq (And.intro hlo hhi)
  refine And.intro hproj (And.intro hall ?_)
  have hN2 : Tendsto (fun N : Nat => (N : Real) ^ 2) atTop atTop :=
    (tendsto_pow_atTop (by norm_num : Ne (2 : Nat) 0)).comp tendsto_natCast_atTop_atTop
  have h1 : Tendsto (fun N : Nat => 1 - Inv.inv ((N : Real) ^ 2)) atTop (nhds 1) := by
    simpa using (tendsto_const_nhds (x := (1 : Real))).sub (tendsto_inv_atTop_zero.comp hN2)
  refine h1.congr' ?_
  filter_upwards [eventually_ge_atTop 2] with N hN
  rw [(hall N hN).1, one_div]

/-- **Thermal Gaussian Zero Classical Cumulant Does Not Imply Free ETH (Constructive Moment Separation)**:
Distinguishes classical/quantum Gaussian fourth cumulant `kappa4_QM = m4 - 3 m2^2` from the free-probability
fourth cumulant `kappa4_free = m4 - 2 m2^2` (algebraic separation rather than a no-go theorem):
1. For any centered observable with variance `m2 > 0`, classical/quantum Gaussianity
   `kappa4_QM = m4 - 3 m2^2 = 0` forces strictly positive free 4th cumulant
   `kappa4_free = m4 - 2 m2^2 = +m2^2 > 0`, whereas Free ETH (`kappa4_free = 0`) forces
   `kappa4_QM = -m2^2 < 0` (exact separation `m2^2`);
2. Explicit 3-point Gauss-Hermite probability witness `(1/6, 2/3, 1/6)` at `(-sqrt 3, 0, sqrt 3)`
   has exact moments `(m0, m1, m2, m4) = (1, 0, 1, 3)` (`kappa4_QM = 0`, `kappa4_free = +1 > 0`),
   contrasted with the 3-point semicircle witness `(1/4, 1/2, 1/4)` at `(-sqrt 2, 0, sqrt 2)`
   with `(1, 0, 1, 2)` (`kappa4_free = 0`, `kappa4_QM = -1 < 0`). -/
theorem thermal_gaussian_zero_cumulant_not_free_eth (m2 m4 : Real) (hm2 : 0 < m2) :
    let kappaQM := m4 - 3 * m2 ^ 2
    let kappaFree := m4 - 2 * m2 ^ 2
    kappaFree - kappaQM = m2 ^ 2 /\
    (kappaQM = 0 -> kappaFree = m2 ^ 2 /\ 0 < kappaFree) /\
    (kappaFree = 0 -> kappaQM = -(m2 ^ 2) /\ kappaQM < 0) /\
    Not (kappaQM = 0 /\ kappaFree = 0) /\
    (let wG : Fin 3 -> Real := ![1 / 6, 2 / 3, 1 / 6]
     let xG : Fin 3 -> Real := ![-Real.sqrt 3, 0, Real.sqrt 3]
     Finset.sum Finset.univ wG = 1 /\
     Finset.sum Finset.univ (fun i => wG i * xG i) = 0 /\
     Finset.sum Finset.univ (fun i => wG i * xG i ^ 2) = 1 /\
     Finset.sum Finset.univ (fun i => wG i * xG i ^ 4) = 3) /\
    (let wS : Fin 3 -> Real := ![1 / 4, 1 / 2, 1 / 4]
     let xS : Fin 3 -> Real := ![-Real.sqrt 2, 0, Real.sqrt 2]
     Finset.sum Finset.univ wS = 1 /\
     Finset.sum Finset.univ (fun i => wS i * xS i) = 0 /\
     Finset.sum Finset.univ (fun i => wS i * xS i ^ 2) = 1 /\
     Finset.sum Finset.univ (fun i => wS i * xS i ^ 4) = 2) := by
  intro kappaQM kappaFree
  have hdiff : kappaFree - kappaQM = m2 ^ 2 := by dsimp only [kappaQM, kappaFree]; ring
  have hsq : 0 < m2 ^ 2 := sq_pos_of_pos hm2
  have hG : let wG : Fin 3 -> Real := ![1 / 6, 2 / 3, 1 / 6]
      let xG : Fin 3 -> Real := ![-Real.sqrt 3, 0, Real.sqrt 3]
      Finset.sum Finset.univ wG = 1 /\
      Finset.sum Finset.univ (fun i => wG i * xG i) = 0 /\
      Finset.sum Finset.univ (fun i => wG i * xG i ^ 2) = 1 /\
      Finset.sum Finset.univ (fun i => wG i * xG i ^ 4) = 3 := by
    intro wG xG
    have hs3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    have hs34 : Real.sqrt 3 ^ 4 = 9 := by nlinarith [hs3]
    refine And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))
    { simp [wG, Fin.sum_univ_three]; norm_num }
    { simp [wG, xG, Fin.sum_univ_three] }
    { simp [wG, xG, Fin.sum_univ_three, hs3]; norm_num }
    { simp only [wG, xG, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.head_cons,
        Matrix.cons_val_two, Matrix.tail_cons, even_two, Even.neg_pow, show (4 : Nat) = 2 * 2 by norm_num,
        pow_mul, hs3]; norm_num }
  have hS : let wS : Fin 3 -> Real := ![1 / 4, 1 / 2, 1 / 4]
      let xS : Fin 3 -> Real := ![-Real.sqrt 2, 0, Real.sqrt 2]
      Finset.sum Finset.univ wS = 1 /\
      Finset.sum Finset.univ (fun i => wS i * xS i) = 0 /\
      Finset.sum Finset.univ (fun i => wS i * xS i ^ 2) = 1 /\
      Finset.sum Finset.univ (fun i => wS i * xS i ^ 4) = 2 := by
    intro wS xS
    have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    refine And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))
    { simp [wS, Fin.sum_univ_three]; norm_num }
    { simp [wS, xS, Fin.sum_univ_three] }
    { simp [wS, xS, Fin.sum_univ_three, hs2]; norm_num }
    { simp only [wS, xS, Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.head_cons,
        Matrix.cons_val_two, Matrix.tail_cons, show (4 : Nat) = 2 * 2 by norm_num,
        pow_mul, neg_sq, hs2]; norm_num }
  refine And.intro hdiff (And.intro (fun h => And.intro (by linarith) (by linarith))
    (And.intro (fun h => And.intro (by linarith) (by linarith))
      (And.intro (fun hboth => by linarith [hboth.1, hboth.2]) (And.intro hG hS))))

/-- **Unprojected `SO(9)` ETH Obstruction Contrast**:
Inside the degenerate fundamental irrep, `so9QuadrupoleMat` has trace `0`, weight spread `1`,
and uniform variance `8/81`; across distinct Casimir sectors `l1 != l2`, `|C2(l2) - C2(l1)| >= 8`
yields irreducible variance `>= 64 p1 p2 > 0`. -/
theorem unprojected_so9_eth_spread_contrast
    (l1 l2 : Nat) (hl : Ne l1 l2) (p1 p2 : Real)
    (hp1 : 0 < p1) (hp2 : 0 < p2) (hsum : p1 + p2 = 1) :
    let cas : Nat -> Nat := fun l => l * (l + 7)
    Matrix.trace so9QuadrupoleMat = 0 /\
    so9QuadrupoleMat 0 0 - so9QuadrupoleMat 1 1 = 1 /\
    (1 / 9 : Real) * Finset.sum Finset.univ (fun i : Fin 9 => (so9QuadrupoleMat i i) ^ 2) = 8 / 81 /\
    (8 : Real) <= abs ((cas l2 : Real) - (cas l1 : Real)) /\
    let meanC := p1 * (cas l1 : Real) + p2 * (cas l2 : Real)
    64 * p1 * p2 <= p1 * ((cas l1 : Real) - meanC) ^ 2 + p2 * ((cas l2 : Real) - meanC) ^ 2 := by
  intro cas
  have htr : Matrix.trace so9QuadrupoleMat = 0 := by
    simp [so9QuadrupoleMat, Matrix.trace_diagonal, Fin.sum_univ_succ]; norm_num
  have hspread : so9QuadrupoleMat 0 0 - so9QuadrupoleMat 1 1 = 1 := by
    simp [so9QuadrupoleMat]; norm_num
  have hvarQ : (1 / 9 : Real) * Finset.sum Finset.univ (fun i : Fin 9 => (so9QuadrupoleMat i i) ^ 2) = 8 / 81 := by
    simp [so9QuadrupoleMat, Fin.sum_univ_succ]; norm_num
  have hcas_gap : (8 : Real) <= abs ((cas l2 : Real) - (cas l1 : Real)) := by
    have hnat : forall a b : Nat, a < b -> 8 <= cas b - cas a := by
      intro a b hab; dsimp only [cas]
      have h1 : 1 <= b - a := Nat.sub_pos_of_lt hab
      have hdiff : b * (b + 7) - a * (a + 7) = (b - a) * (b + a + 7) := by
        have hle_ab : a * (a + 7) <= b * (b + 7) := Nat.mul_le_mul hab.le (by omega)
        zify [hab.le, hle_ab]; ring
      rw [hdiff]
      exact le_trans (by omega : 8 <= 1 * 8) (Nat.mul_le_mul h1 (by omega))
    cases lt_or_gt_of_ne hl with
    | inl hlt =>
      have hle : cas l1 <= cas l2 := Nat.mul_le_mul hlt.le (by omega)
      have hgap : (8 : Real) <= (cas l2 : Real) - (cas l1 : Real) := by
        rw [<- Nat.cast_sub hle]; exact_mod_cast hnat l1 l2 hlt
      rw [abs_of_nonneg (by linarith)]; exact hgap
    | inr hgt =>
      have hle : cas l2 <= cas l1 := Nat.mul_le_mul hgt.le (by omega)
      have hgap : (8 : Real) <= (cas l1 : Real) - (cas l2 : Real) := by
        rw [<- Nat.cast_sub hle]; exact_mod_cast hnat l2 l1 hgt
      rw [abs_sub_comm, abs_of_nonneg (by linarith)]; exact hgap
  refine And.intro htr (And.intro hspread (And.intro hvarQ (And.intro hcas_gap ?_)))
  intro meanC
  have hvar_eq : p1 * ((cas l1 : Real) - meanC) ^ 2 + p2 * ((cas l2 : Real) - meanC) ^ 2 =
      p1 * p2 * ((cas l2 : Real) - (cas l1 : Real)) ^ 2 := by
    dsimp only [meanC]
    have h1 : (cas l1 : Real) - (p1 * cas l1 + p2 * cas l2) = p2 * ((cas l1 : Real) - (cas l2 : Real)) := by nlinarith [hsum]
    have h2 : (cas l2 : Real) - (p1 * cas l1 + p2 * cas l2) = p1 * ((cas l2 : Real) - (cas l1 : Real)) := by nlinarith [hsum]
    rw [h1, h2]
    calc p1 * (p2 * ((cas l1 : Real) - (cas l2 : Real))) ^ 2 + p2 * (p1 * ((cas l2 : Real) - (cas l1 : Real))) ^ 2
        = (p1 + p2) * (p1 * p2 * ((cas l2 : Real) - (cas l1 : Real)) ^ 2) := by ring
      _ = p1 * p2 * ((cas l2 : Real) - (cas l1 : Real)) ^ 2 := by rw [hsum, one_mul]
  rw [hvar_eq]
  have hsq : (64 : Real) <= ((cas l2 : Real) - (cas l1 : Real)) ^ 2 := by
    have h1 := pow_le_pow_nonneg (by norm_num : (0 : Real) <= 8) hcas_gap 2
    rw [sq_abs] at h1; linarith
  nlinarith [mul_pos hp1 hp2]

/-- **Free-ETH Complex Gram Matrix Frobenius-to-Rayleigh Weyl Lower Bound**:
Any complex Gram perturbation with Frobenius defect `<= dGram` shifts the Rayleigh lower bound
by at most `dGram`, preserving strict positive definiteness whenever `dGram < lamMin`. -/
theorem free_eth_gram_weyl_lower_bound {d : Nat}
    (Gk Gmic : Matrix (Fin d) (Fin d) Complex)
    (lamMin dGram : Real) (hdg : 0 <= dGram)
    (hkms : forall v : Fin d -> Complex,
      lamMin * Finset.sum Finset.univ (fun i => norm (v i) ^ 2) <= (dotProduct (star v) (Gk.mulVec v)).re)
    (hfrob : Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm ((Gmic - Gk) i j) ^ 2)) <= dGram ^ 2) :
    (forall v : Fin d -> Complex,
      abs ((dotProduct (star v) ((Gmic - Gk).mulVec v)).re) <=
        Real.sqrt (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm ((Gmic - Gk) i j) ^ 2))) *
          Finset.sum Finset.univ (fun i => norm (v i) ^ 2)) /\
    (forall v : Fin d -> Complex,
      (lamMin - dGram) * Finset.sum Finset.univ (fun i => norm (v i) ^ 2) <= (dotProduct (star v) (Gmic.mulVec v)).re) /\
    (dGram < lamMin -> forall v : Fin d -> Complex, Ne v 0 -> 0 < (dotProduct (star v) (Gmic.mulVec v)).re) := by
  set E : Matrix (Fin d) (Fin d) Complex := Gmic - Gk
  have hray : forall v : Fin d -> Complex,
      abs ((dotProduct (star v) (E.mulVec v)).re) <=
        Real.sqrt (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm (E i j) ^ 2))) *
          Finset.sum Finset.univ (fun i => norm (v i) ^ 2) := by
    intro v
    have hre_le : abs ((dotProduct (star v) (E.mulVec v)).re) <= norm (dotProduct (star v) (E.mulVec v)) :=
      Complex.abs_re_le_norm _
    have hsum_norm : norm (dotProduct (star v) (E.mulVec v)) <=
        Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => norm (E p.1 p.2) * (norm (v p.1) * norm (v p.2))) := by
      have hexp : dotProduct (star v) (E.mulVec v) =
          Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => star (v p.1) * (E p.1 p.2 * v p.2)) := by
        rw [Fintype.sum_prod_type]
        simp only [dotProduct, Matrix.mulVec, Finset.mul_sum]
        exact Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j _ => by simp [Pi.star_apply]))
      rw [hexp]
      calc norm (Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => star (v p.1) * (E p.1 p.2 * v p.2)))
          <= Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => norm (star (v p.1) * (E p.1 p.2 * v p.2))) := norm_sum_le _ _
        _ = Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => norm (E p.1 p.2) * (norm (v p.1) * norm (v p.2))) :=
          Finset.sum_congr rfl (fun p _ => by rw [norm_mul, norm_mul, norm_star]; ring)
    have hcs := Finset.sum_mul_sq_le_sq_mul_sq (s := (Finset.univ : Finset (Prod (Fin d) (Fin d))))
      (f := fun p : Prod (Fin d) (Fin d) => norm (E p.1 p.2))
      (g := fun p : Prod (Fin d) (Fin d) => norm (v p.1) * norm (v p.2))
    have hEsq : Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => norm (E p.1 p.2) ^ 2) =
        Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm (E i j) ^ 2)) := Fintype.sum_prod_type _
    have hvsq : Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => (norm (v p.1) * norm (v p.2)) ^ 2) =
        (Finset.sum Finset.univ (fun i => norm (v i) ^ 2)) ^ 2 := by
      rw [Fintype.sum_prod_type]
      have hrew : forall i j : Fin d, (norm (v i) * norm (v j)) ^ 2 = norm (v i) ^ 2 * norm (v j) ^ 2 := fun _ _ => by ring
      simp_rw [hrew, <- Finset.mul_sum, <- Finset.sum_mul, sq]
    rw [hEsq, hvsq] at hcs
    have hS_nn : 0 <= Finset.sum Finset.univ (fun p : Prod (Fin d) (Fin d) => norm (E p.1 p.2) * (norm (v p.1) * norm (v p.2))) :=
      Finset.sum_nonneg (fun _ _ => by positivity)
    have hR_nn : 0 <= Real.sqrt (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm (E i j) ^ 2))) *
        Finset.sum Finset.univ (fun i => norm (v i) ^ 2) :=
      mul_nonneg (Real.sqrt_nonneg _) (Finset.sum_nonneg (fun _ _ => sq_nonneg _))
    have hsq_rhs : (Real.sqrt (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm (E i j) ^ 2))) *
        Finset.sum Finset.univ (fun i => norm (v i) ^ 2)) ^ 2 =
        (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm (E i j) ^ 2))) *
        (Finset.sum Finset.univ (fun i => norm (v i) ^ 2)) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (Finset.sum_nonneg (fun _ _ => Finset.sum_nonneg (fun _ _ => sq_nonneg _)))]
    exact le_trans hre_le (le_trans hsum_norm (by nlinarith))
  have hfrob_sqrt : Real.sqrt (Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm (E i j) ^ 2))) <= dGram :=
    le_trans (Real.sqrt_le_sqrt hfrob) (le_of_eq (Real.sqrt_sq hdg))
  have hweyl : forall v : Fin d -> Complex,
      (lamMin - dGram) * Finset.sum Finset.univ (fun i => norm (v i) ^ 2) <= (dotProduct (star v) (Gmic.mulVec v)).re := by
    intro v
    have hsplit : (dotProduct (star v) (Gmic.mulVec v)).re =
        (dotProduct (star v) (Gk.mulVec v)).re + (dotProduct (star v) (E.mulVec v)).re := by
      have hmat : Gmic = Gk + E := by dsimp only [E]; abel
      conv_lhs => rw [hmat, Matrix.add_mulVec, dotProduct_add, Complex.add_re]
    have hv_nn : 0 <= Finset.sum Finset.univ (fun i => norm (v i) ^ 2) := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
    have hE_lb := (abs_le.mp (le_trans (hray v) (mul_le_mul_of_nonneg_right hfrob_sqrt hv_nn))).1
    linarith [hkms v]
  refine And.intro hray (And.intro hweyl ?_)
  intro hlt v hv
  have hex : Exists fun i : Fin d => Ne (v i) 0 := by
    by_contra hall; push Not at hall; exact hv (funext hall)
  cases hex with | intro i0 hi0 =>
  have hnp : 0 < Finset.sum Finset.univ (fun i => norm (v i) ^ 2) :=
    lt_of_lt_of_le (sq_pos_of_pos (norm_pos_iff.mpr hi0))
      (Finset.single_le_sum (fun i _ => sq_nonneg (norm (v i))) (Finset.mem_univ i0))
  exact lt_of_lt_of_le (mul_pos (by linarith) hnp) (hweyl v)

/-- **Free-ETH Capacity Threshold with Sharp Quarter-Margin Denominator `4`**:
With `dWin <= lamMin / 4` and `dOps <= (lamMin / (4 * cEth)) * exp(sBH / 2)`, guarantees
`Re <v, Gmic v> >= (1/2) lamMin sum |v_i|^2` AND constructs an explicit `1 x 1` witness
showing denominator `2` violates the `(1/2) lamMin` floor. -/
theorem free_eth_capacity_threshold_quarter_margin {d : Nat}
    (Gk Gmic : Matrix (Fin d) (Fin d) Complex)
    (lamMin cEth sBH dOps dWin : Real)
    (hlam : 0 < lamMin) (hC : 0 < cEth) (hdops : 0 < dOps)
    (hwin_nn : 0 <= dWin) (hwin : dWin <= lamMin / 4)
    (hcap : dOps <= (lamMin / (4 * cEth)) * Real.exp (sBH / 2))
    (hkms : forall v : Fin d -> Complex,
      lamMin * Finset.sum Finset.univ (fun i => norm (v i) ^ 2) <= (dotProduct (star v) (Gk.mulVec v)).re)
    (hfrob : Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm ((Gmic - Gk) i j) ^ 2)) <=
      (dWin + dOps * cEth * Real.exp (-sBH / 2)) ^ 2) :
    (forall d' : Real, 0 < d' ->
      (d' <= (lamMin / (4 * cEth)) * Real.exp (sBH / 2) <-> Real.log d' <= sBH / 2 - Real.log (4 * cEth / lamMin))) /\
    dWin + dOps * cEth * Real.exp (-sBH / 2) <= lamMin / 2 /\
    (forall v : Fin d -> Complex,
      ((1 / 2 : Real) * lamMin) * Finset.sum Finset.univ (fun i => norm (v i) ^ 2) <= (dotProduct (star v) (Gmic.mulVec v)).re) /\
    (Exists fun G0 : Matrix (Fin 1) (Fin 1) Complex => Exists fun Gbad : Matrix (Fin 1) (Fin 1) Complex =>
      Exists fun dBad : Real => Exists fun nBad : Real => Exists fun v : Fin 1 -> Complex =>
        0 < nBad /\ 0 <= dBad /\ dBad < lamMin / 2 /\ nBad < (lamMin / (2 * cEth)) * Real.exp (sBH / 2) /\
        (forall w : Fin 1 -> Complex, lamMin * Finset.sum Finset.univ (fun i => norm (w i) ^ 2) <= (dotProduct (star w) (G0.mulVec w)).re) /\
        Finset.sum Finset.univ (fun i => Finset.sum Finset.univ (fun j => norm ((Gbad - G0) i j) ^ 2)) <=
          (dBad + nBad * cEth * Real.exp (-sBH / 2)) ^ 2 /\
        (dotProduct (star v) (Gbad.mulVec v)).re < ((1 / 2 : Real) * lamMin) * Finset.sum Finset.univ (fun i => norm (v i) ^ 2)) := by
  have hlog_iff : forall d' : Real, 0 < d' ->
      (d' <= (lamMin / (4 * cEth)) * Real.exp (sBH / 2) <-> Real.log d' <= sBH / 2 - Real.log (4 * cEth / lamMin)) := by
    intro d' hd'
    have hrhs_pos : 0 < (lamMin / (4 * cEth)) * Real.exp (sBH / 2) := by positivity
    rw [<- Real.log_le_log_iff hd' hrhs_pos, Real.log_mul (by positivity) (Real.exp_pos _).ne',
      Real.log_exp, Real.log_div hlam.ne' (by positivity : Ne (4 * cEth) 0),
      Real.log_div (by positivity : Ne (4 * cEth) 0) hlam.ne']
    constructor <;> intro h <;> linarith
  have hexp_mul : Real.exp (sBH / 2) * Real.exp (-sBH / 2) = 1 := by
    rw [<- Real.exp_add, show sBH / 2 + -sBH / 2 = 0 by ring, Real.exp_zero]
  have heth_q : dOps * cEth * Real.exp (-sBH / 2) <= lamMin / 4 := by
    have h1 := mul_le_mul_of_nonneg_right hcap (by positivity : (0 : Real) <= cEth * Real.exp (-sBH / 2))
    have hrhs : ((lamMin / (4 * cEth)) * Real.exp (sBH / 2)) * (cEth * Real.exp (-sBH / 2)) = lamMin / 4 := by
      calc ((lamMin / (4 * cEth)) * Real.exp (sBH / 2)) * (cEth * Real.exp (-sBH / 2))
          = (lamMin / (4 * cEth) * cEth) * (Real.exp (sBH / 2) * Real.exp (-sBH / 2)) := by ring
        _ = lamMin / 4 := by rw [hexp_mul, mul_one]; field_simp [hC.ne']
    linarith
  have hsum_le : dWin + dOps * cEth * Real.exp (-sBH / 2) <= lamMin / 2 := by linarith
  have hweyl := (free_eth_gram_weyl_lower_bound Gk Gmic lamMin (dWin + dOps * cEth * Real.exp (-sBH / 2))
    (by positivity) hkms hfrob).2.1
  have hfloor : forall v : Fin d -> Complex,
      ((1 / 2 : Real) * lamMin) * Finset.sum Finset.univ (fun i => norm (v i) ^ 2) <= (dotProduct (star v) (Gmic.mulVec v)).re := by
    intro v
    exact le_trans (mul_le_mul_of_nonneg_right (by linarith) (Finset.sum_nonneg (fun _ _ => sq_nonneg _))) (hweyl v)
  refine And.intro hlog_iff (And.intro hsum_le (And.intro hfloor ?_))
  let G0 : Matrix (Fin 1) (Fin 1) Complex := Matrix.of (fun _ _ => (lamMin : Complex))
  let Gbad : Matrix (Fin 1) (Fin 1) Complex := Matrix.of (fun _ _ => (((3 / 10 : Real) * lamMin : Real) : Complex))
  let dBad : Real := (7 / 20 : Real) * lamMin
  let nBad : Real := ((7 / 20 : Real) * lamMin / cEth) * Real.exp (sBH / 2)
  let v : Fin 1 -> Complex := fun _ => 1
  have hnBad_lt : nBad < (lamMin / (2 * cEth)) * Real.exp (sBH / 2) := by
    dsimp only [nBad]
    have hcoef : (7 / 20 : Real) * lamMin / cEth < lamMin / (2 * cEth) := by
      have hdiff : lamMin / (2 * cEth) - (7 / 20 : Real) * lamMin / cEth = (3 / 20 : Real) * lamMin / cEth := by
        field_simp [hC.ne']; ring
      linarith [div_pos (mul_pos (by norm_num : (0 : Real) < 3 / 20) hlam) hC]
    exact mul_lt_mul_of_pos_right hcoef (Real.exp_pos _)
  have hbud_eq : dBad + nBad * cEth * Real.exp (-sBH / 2) = (7 / 10 : Real) * lamMin := by
    dsimp only [dBad, nBad]
    have ht : ((7 / 20 : Real) * lamMin / cEth) * Real.exp (sBH / 2) * cEth * Real.exp (-sBH / 2) = (7 / 20 : Real) * lamMin := by
      calc ((7 / 20 : Real) * lamMin / cEth) * Real.exp (sBH / 2) * cEth * Real.exp (-sBH / 2)
          = ((7 / 20 : Real) * lamMin / cEth * cEth) * (Real.exp (sBH / 2) * Real.exp (-sBH / 2)) := by ring
        _ = (7 / 20 : Real) * lamMin := by rw [hexp_mul, mul_one]; field_simp [hC.ne']
    linarith
  refine Exists.intro G0 (Exists.intro Gbad (Exists.intro dBad (Exists.intro nBad (Exists.intro v
    (And.intro (by dsimp only [nBad]; positivity) (And.intro (by dsimp only [dBad]; positivity)
    (And.intro (by dsimp only [dBad]; linarith) (And.intro hnBad_lt (And.intro ?_ (And.intro ?_ ?_))))))))))
  { intro w
    simp only [G0, Fin.sum_univ_one, dotProduct, Matrix.mulVec, Matrix.of_apply, Pi.star_apply,
      Complex.star_def, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im,
      Complex.ofReal_re, Complex.ofReal_im]
    have hsq : norm (w 0) ^ 2 = (w 0).re * (w 0).re + (w 0).im * (w 0).im := by
      rw [<- Complex.normSq_eq_norm_sq, Complex.normSq_apply]
    rw [hsq]; nlinarith }
  { rw [hbud_eq]
    simp only [Gbad, G0, Fin.sum_univ_one, Matrix.sub_apply, Matrix.of_apply]
    have hsub : (((3 / 10 : Real) * lamMin : Real) : Complex) - (lamMin : Complex) =
        ((-(7 / 10 : Real) * lamMin : Real) : Complex) := by push_cast; ring
    rw [hsub, Complex.norm_real, Real.norm_eq_abs, sq_abs]; nlinarith }
  { simp only [Gbad, v, Fin.sum_univ_one, dotProduct, Matrix.mulVec, Matrix.of_apply,
      Pi.star_apply, star_one, one_mul, mul_one, norm_one, one_pow, Complex.ofReal_re]; linarith }

/-- **Page Capacity Violation & Rank-Nullity Gram Collapse Contrast**:
Whenever `m < n`, every `m x n` evaluation matrix `B` has a nonzero null vector killing `B^H B`,
and exceeding `(lamMin / cEth) exp(sBH / 2)` collapses the Weyl floor `<= 0`. -/
theorem free_eth_page_capacity_violation_contrast {m n : Nat}
    (B : Matrix (Fin m) (Fin n) Complex) (hmn : m < n)
    (lamMin cEth sBH dOps : Real) (hC : 0 < cEth)
    (hviol : (lamMin / cEth) * Real.exp (sBH / 2) <= dOps) :
    (Exists fun v : Fin n -> Complex => Ne v 0 /\ B.mulVec v = 0 /\
      (B.conjTranspose * B).mulVec v = 0 /\ (dotProduct (star v) ((B.conjTranspose * B).mulVec v)).re = 0) /\
    lamMin - dOps * cEth * Real.exp (-sBH / 2) <= 0 := by
  have hker : Exists fun v : Fin n -> Complex => Ne v 0 /\ B.mulVec v = 0 := by
    by_contra hall; push Not at hall
    have hinj : Function.Injective (Matrix.mulVecLin B) := by
      intro x y hxy
      have hdiff : B.mulVec (x - y) = 0 := by rw [Matrix.mulVec_sub]; exact sub_eq_zero.mpr hxy
      by_contra hne; exact hall (x - y) (sub_ne_zero.mpr hne) hdiff
    have hle := LinearMap.finrank_le_finrank_of_injective hinj
    rw [Module.finrank_fin_fun Complex, Module.finrank_fin_fun Complex] at hle
    omega
  cases hker with | intro v hv =>
  have hg0 : (B.conjTranspose * B).mulVec v = 0 := by rw [<- Matrix.mulVec_mulVec, hv.2, Matrix.mulVec_zero]
  have hr0 : (dotProduct (star v) ((B.conjTranspose * B).mulVec v)).re = 0 := by rw [hg0, dotProduct_zero, Complex.zero_re]
  have hweyl_fail : lamMin - dOps * cEth * Real.exp (-sBH / 2) <= 0 := by
    have hexp : Real.exp (sBH / 2) * Real.exp (-sBH / 2) = 1 := by
      rw [<- Real.exp_add, show sBH / 2 + -sBH / 2 = 0 by ring, Real.exp_zero]
    have hm := mul_le_mul_of_nonneg_right hviol (by positivity : (0 : Real) <= cEth * Real.exp (-sBH / 2))
    have hlhs : (lamMin / cEth) * Real.exp (sBH / 2) * (cEth * Real.exp (-sBH / 2)) = lamMin := by
      calc (lamMin / cEth) * Real.exp (sBH / 2) * (cEth * Real.exp (-sBH / 2))
          = (lamMin / cEth * cEth) * (Real.exp (sBH / 2) * Real.exp (-sBH / 2)) := by ring
        _ = lamMin := by rw [hexp, mul_one]; field_simp [hC.ne']
    linarith
  exact And.intro (Exists.intro v (And.intro hv.1 (And.intro hv.2 (And.intro hg0 hr0)))) hweyl_fail

/-- **Cartan-Valley Quadrupole `Q_12` Non-Domination No-Go**:
Quadratic growth `cQ r^2` outpaces linear growth `cH r + c0`, ruling out any real affine bound
`cQ r^2 <= a (cH r + c0) + b` holding for all `r > 0`. -/
theorem cartan_valley_quadrupole_nondomination_nogo
    (cQ cH c0 : Real) (hQ : 0 < cQ) (hH : 0 < cH) :
    Tendsto (fun r : Real => (cQ * r ^ 2) / (cH * r + c0)) atTop atTop /\
    (forall a b : Real, Exists fun r : Real => 0 < r /\ a * (cH * r + c0) + b < cQ * r ^ 2) := by
  have hmain : Tendsto (fun r : Real => (cQ * r ^ 2) / (cH * r + c0)) atTop atTop := by
    have hlin : Tendsto (fun r : Real => (cQ / (2 * cH)) * r) atTop atTop :=
      Tendsto.const_mul_atTop (by positivity) tendsto_id
    refine tendsto_atTop_mono' atTop ?_ hlin
    filter_upwards [eventually_gt_atTop (max 0 (abs c0 / cH))] with r hr
    have hr0 : 0 < r := lt_of_le_of_lt (le_max_left _ _) hr
    have hc0_lt : abs c0 < cH * r := by
      have h1 := mul_lt_of_div_lt_pos hH (lt_of_le_of_lt (le_max_right _ _) hr)
      linarith
    have hden_pos : 0 < cH * r + c0 := by linarith [neg_abs_le c0]
    have hden_le : cH * r + c0 <= 2 * cH * r := by linarith [le_abs_self c0]
    refine le_div_of_mul_le_pos hden_pos ?_
    have hmul := mul_le_mul_of_nonneg_left hden_le (by positivity : (0 : Real) <= (cQ / (2 * cH)) * r)
    have hrhs : (cQ / (2 * cH)) * r * (2 * cH * r) = cQ * r ^ 2 := by field_simp [hH.ne']
    linarith
  refine And.intro hmain ?_
  intro a b
  let r : Real := max 1 ((abs a * cH + abs (a * c0 + b) + 1) / cQ)
  have hr1 : 1 <= r := le_max_left _ _
  have hr0 : 0 < r := lt_of_lt_of_le zero_lt_one hr1
  have hmul : abs a * cH + abs (a * c0 + b) + 1 <= r * cQ := mul_le_of_div_le_pos hQ (le_max_right _ _)
  have hsq : r * (abs a * cH + abs (a * c0 + b) + 1) <= cQ * r ^ 2 := by
    have := mul_le_mul_of_nonneg_left hmul hr0.le; nlinarith
  have h1 : a * cH * r <= abs a * cH * r := by nlinarith [le_abs_self a, mul_nonneg hH.le hr0.le]
  have h2 : a * c0 + b <= r * abs (a * c0 + b) := by nlinarith [le_abs_self (a * c0 + b), abs_nonneg (a * c0 + b)]
  exact Exists.intro r (And.intro hr0 (by nlinarith))

/-- **Haag Extensive Bulk Modular Orthogonality No-Go (`N^2 - 1` Bosonic Modes)**:
Any distinct thermal mode frequencies `w0 != w1` yield strictly positive per-mode relative entropy
`S1 > 0` and fidelity `F1 < 1`, causing bulk relative entropy `(N^2 - 1) S1 -> +inf` and
bulk fidelity `F1^(N^2 - 1) <= exp(-(c/2) N^2) -> 0`. -/
theorem haag_bulk_extensive_modular_orthogonality_nogo
    (beta w0 w1 : Real) (hbeta : 0 < beta) (hw0 : 0 < w0) (hw1 : 0 < w1) (hne : Ne w0 w1) :
    let a := Real.exp (-beta * w0)
    let b := Real.exp (-beta * w1)
    let S1 := beta * (w1 - w0) * (a / (1 - a)) + Real.log ((1 - a) / (1 - b))
    let F1 := Real.sqrt ((1 - a) * (1 - b)) / (1 - Real.exp (-beta * (w0 + w1) / 2))
    let cDec := -Real.log F1
    0 < S1 /\ 0 < F1 /\ F1 < 1 /\ 0 < cDec /\
    (forall N : Nat, 2 <= N ->
      ((1 / 2 : Real) * S1) * (N : Real) ^ 2 <= ((N * N - 1 : Nat) : Real) * S1 /\
      F1 ^ (N * N - 1) <= Real.exp (-(cDec / 2) * (N : Real) ^ 2)) /\
    Tendsto (fun N : Nat => ((N * N - 1 : Nat) : Real) * S1) atTop atTop /\
    Tendsto (fun N : Nat => F1 ^ (N * N - 1)) atTop (nhds 0) := by
  intro a b S1 F1 cDec
  have ha0 : 0 < a := Real.exp_pos _
  have hb0 : 0 < b := Real.exp_pos _
  have ha1 : a < 1 := by dsimp only [a]; rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (by nlinarith)
  have hb1 : b < 1 := by dsimp only [b]; rw [<- Real.exp_zero]; exact Real.exp_lt_exp.mpr (by nlinarith)
  have h1ma : 0 < 1 - a := sub_pos.mpr ha1
  have h1mb : 0 < 1 - b := sub_pos.mpr hb1
  have hab_ne : Ne a b := fun h => by
    have hinj := Real.exp_injective h
    have : beta * (w0 - w1) = 0 := by linarith
    cases mul_eq_zero.mp this with | inl h0 => linarith | inr hw => exact hne (sub_eq_zero.mp hw)
  have hS1_pos : 0 < S1 := by
    have hlog_ba : Real.log (b / a) = -beta * (w1 - w0) := by
      dsimp only [a, b]; rw [Real.log_div (Real.exp_pos _).ne' (Real.exp_pos _).ne', Real.log_exp, Real.log_exp]; ring
    have hba_ne : Ne (b / a) 1 := fun h => hab_ne ((div_eq_one_iff_eq ha0.ne').mp h).symm
    have hstrict : Real.log (b / a) < b / a - 1 := by
      have h := Real.add_one_lt_exp (sub_ne_zero.mpr hba_ne)
      have hlg := Real.log_lt_log (div_pos hb0 ha0) (by linarith : b / a < Real.exp (b / a - 1))
      rwa [Real.log_exp] at hlg
    have h2 := Real.log_le_sub_one_of_pos (div_pos h1mb h1ma)
    have hcomb : a * Real.log (b / a) + (1 - a) * Real.log ((1 - b) / (1 - a)) < 0 := by
      have hrhs : a * (b / a - 1) + (1 - a) * ((1 - b) / (1 - a) - 1) = 0 := by field_simp [ha0.ne', h1ma.ne']; ring
      nlinarith
    have hlog_inv : Real.log ((1 - b) / (1 - a)) = -Real.log ((1 - a) / (1 - b)) := by
      rw [Real.log_div h1mb.ne' h1ma.ne', Real.log_div h1ma.ne' h1mb.ne']; ring
    rw [hlog_ba, hlog_inv] at hcomb
    have hrew : S1 = -(a * (-beta * (w1 - w0)) + (1 - a) * (-Real.log ((1 - a) / (1 - b)))) / (1 - a) := by
      dsimp only [S1]; field_simp [h1ma.ne']; ring
    rw [hrew]; exact div_pos (neg_pos.mpr hcomb) h1ma
  have hmid_eq : Real.exp (-beta * (w0 + w1) / 2) = Real.sqrt (a * b) := by
    dsimp only [a, b]; rw [<- Real.exp_add, Real.sqrt_eq_rpow, <- Real.exp_mul]; congr 1; ring
  have hsq_ab_lt1 : Real.sqrt (a * b) < 1 := by
    simpa [Real.sqrt_one] using Real.sqrt_lt_sqrt (mul_pos ha0 hb0).le (by nlinarith : a * b < 1)
  have h1mab : 0 < 1 - Real.sqrt (a * b) := sub_pos.mpr hsq_ab_lt1
  have hF1_pos : 0 < F1 := by dsimp only [F1]; rw [hmid_eq]; exact div_pos (Real.sqrt_pos.mpr (mul_pos h1ma h1mb)) h1mab
  have hF1_lt1 : F1 < 1 := by
    dsimp only [F1]; rw [hmid_eq]; refine (div_lt_one h1mab).mpr ?_
    have hsq_ne : Ne (Real.sqrt a) (Real.sqrt b) := fun h =>
      hab_ne (by have := congrArg (fun x => x ^ 2) h; rwa [Real.sq_sqrt ha0.le, Real.sq_sqrt hb0.le] at this)
    have hlt_sq : (1 - a) * (1 - b) < (1 - Real.sqrt (a * b)) ^ 2 := by
      rw [Real.sqrt_mul ha0.le]
      nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hsq_ne), Real.sq_sqrt ha0.le, Real.sq_sqrt hb0.le]
    simpa [Real.sqrt_sq h1mab.le] using Real.sqrt_lt_sqrt (mul_pos h1ma h1mb).le hlt_sq
  have hcDec_pos : 0 < cDec := by dsimp only [cDec]; linarith [Real.log_neg hF1_pos hF1_lt1]
  have hFpow : forall N : Nat, F1 ^ (N * N - 1) = Real.exp (-cDec * ((N * N - 1 : Nat) : Real)) := fun N => by
    dsimp only [cDec]
    rw [neg_neg, mul_comm (Real.log F1), Real.exp_nat_mul, Real.exp_log hF1_pos]
  have hd_top : Tendsto (fun N : Nat => ((N * N - 1 : Nat) : Real)) atTop atTop := by
    refine tendsto_atTop_mono' atTop ?_ tendsto_natCast_atTop_atTop
    filter_upwards [eventually_ge_atTop (2 : Nat)] with N hN
    have hge : N <= N * N - 1 := by have h2 : 2 * N <= N * N := Nat.mul_le_mul_right N hN; omega
    exact_mod_cast hge
  have hN2_bulk : forall N : Nat, 2 <= N ->
      ((1 / 2 : Real) * S1) * (N : Real) ^ 2 <= ((N * N - 1 : Nat) : Real) * S1 /\
      F1 ^ (N * N - 1) <= Real.exp (-(cDec / 2) * (N : Real) ^ 2) := by
    intro N hN
    have hd_ge : (N : Real) ^ 2 / 2 <= ((N * N - 1 : Nat) : Real) := by
      have hnat : N * N <= 2 * (N * N - 1) := by have h4 : 4 <= N * N := Nat.mul_le_mul hN hN; omega
      have hr : ((N * N : Nat) : Real) <= ((2 * (N * N - 1) : Nat) : Real) := by exact_mod_cast hnat
      push_cast at hr; nlinarith
    refine And.intro (by nlinarith [hS1_pos]) ?_
    rw [hFpow N]; exact Real.exp_le_exp.mpr (by nlinarith [hcDec_pos])
  exact And.intro hS1_pos (And.intro hF1_pos (And.intro hF1_lt1 (And.intro hcDec_pos (And.intro hN2_bulk
    (And.intro (Tendsto.atTop_mul_const hS1_pos hd_top)
      ((Real.tendsto_exp_atBot.comp (Tendsto.const_mul_atTop_of_neg (neg_lt_zero.mpr hcDec_pos) hd_top)).congr (fun N => (hFpow N).symm)))))))

/-- **Nilpotent Supercharge SUSY Positivity & Exact BPS Kernel Characterization**:
For `Q * Q = 0` and `H = (1/2) (Q^H Q + Q Q^H)`: `[H, Q] = [H, Q^H] = 0`, `H^H = H`,
`Re <v, H v> = (1/2)(||Q v||^2 + ||Q^H v||^2) >= 0`, and `H v = 0 <-> Q v = 0 /\ Q^H v = 0`. -/
theorem susy_qm_nilpotent_supercharge_positivity_and_bps_kernel {n : Nat}
    (Q : Matrix (Fin n) (Fin n) Complex) (hQ2 : Q * Q = 0) :
    let H := susyNilpotentHam Q
    H * Q = Q * H /\
    H * Q.conjTranspose = Q.conjTranspose * H /\
    H.conjTranspose = H /\
    (forall v : Fin n -> Complex,
      (dotProduct (star v) (H.mulVec v)).re =
        (1 / 2 : Real) * (Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) +
          Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i))) /\
      0 <= (dotProduct (star v) (H.mulVec v)).re) /\
    (forall v : Fin n -> Complex, H.mulVec v = 0 <-> Q.mulVec v = 0 /\ Q.conjTranspose.mulVec v = 0) := by
  intro H
  have hQH2 : Q.conjTranspose * Q.conjTranspose = 0 := by
    calc Q.conjTranspose * Q.conjTranspose = (Q * Q).conjTranspose := (Matrix.conjTranspose_mul Q Q).symm
      _ = 0 := by rw [hQ2, Matrix.conjTranspose_zero]
  have hHQ : H * Q = Q * H := by
    dsimp only [H, susyNilpotentHam]
    rw [Matrix.smul_mul, Matrix.mul_smul, add_mul, mul_add, Matrix.mul_assoc, hQ2, Matrix.mul_zero, zero_add,
      <- Matrix.mul_assoc Q Q Q.conjTranspose, hQ2, Matrix.zero_mul, add_zero, Matrix.mul_assoc]
  have hHQH : H * Q.conjTranspose = Q.conjTranspose * H := by
    dsimp only [H, susyNilpotentHam]
    rw [Matrix.smul_mul, Matrix.mul_smul, add_mul, mul_add, Matrix.mul_assoc Q Q.conjTranspose Q.conjTranspose,
      hQH2, Matrix.mul_zero, add_zero, <- Matrix.mul_assoc Q.conjTranspose Q.conjTranspose Q, hQH2,
      Matrix.zero_mul, zero_add, Matrix.mul_assoc]
  have hHh : H.conjTranspose = H := by
    dsimp only [H, susyNilpotentHam]
    rw [Matrix.conjTranspose_smul, Matrix.conjTranspose_add, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
      Matrix.conjTranspose_conjTranspose]
    have hhalf : star (1 / 2 : Complex) = (1 / 2 : Complex) := by norm_num
    rw [hhalf]
  have hquad : forall v : Fin n -> Complex,
      (dotProduct (star v) (H.mulVec v)).re =
        (1 / 2 : Real) * (Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) +
          Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i))) /\
      0 <= (dotProduct (star v) (H.mulVec v)).re := by
    intro v
    have hdot : dotProduct (star v) (H.mulVec v) =
        (1 / 2 : Complex) * (dotProduct (star v) ((Q.conjTranspose * Q).mulVec v) +
          dotProduct (star v) ((Q * Q.conjTranspose).mulVec v)) := by
      dsimp only [H, susyNilpotentHam]
      rw [Matrix.smul_mulVec, Matrix.add_mulVec, dotProduct_smul, smul_eq_mul, dotProduct_add]
    have hr1 := gram_re_eq_sum_normSq Q v
    have hr2 : (dotProduct (star v) ((Q * Q.conjTranspose).mulVec v)).re =
        Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i)) := by
      have hrew : Q * Q.conjTranspose = Q.conjTranspose.conjTranspose * Q.conjTranspose := by
        rw [Matrix.conjTranspose_conjTranspose]
      rw [hrew]; exact gram_re_eq_sum_normSq Q.conjTranspose v
    have hre : (dotProduct (star v) (H.mulVec v)).re =
        (1 / 2 : Real) * (Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) +
          Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i))) := by
      rw [hdot, Complex.mul_re, Complex.add_re, hr1, hr2]; norm_num
    have hnn : 0 <= (dotProduct (star v) (H.mulVec v)).re := by
      rw [hre]
      have s1 : 0 <= Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) :=
        Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _)
      have s2 : 0 <= Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i)) :=
        Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _)
      linarith
    exact And.intro hre hnn
  refine And.intro hHQ (And.intro hHQH (And.intro hHh (And.intro hquad ?_)))
  intro v
  constructor
  { intro hHv
    have h0 := (hquad v).1
    rw [hHv, dotProduct_zero, Complex.zero_re] at h0
    have s1 : 0 <= Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) :=
      Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _)
    have s2 : 0 <= Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i)) :=
      Finset.sum_nonneg (fun _ _ => Complex.normSq_nonneg _)
    have hz1 : Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) = 0 := by linarith
    have hz2 : Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i)) = 0 := by linarith
    refine And.intro ?_ ?_
    { ext i; exact Complex.normSq_eq_zero.mp ((Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Complex.normSq_nonneg _)).mp hz1 i (Finset.mem_univ i)) }
    { ext i; exact Complex.normSq_eq_zero.mp ((Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Complex.normSq_nonneg _)).mp hz2 i (Finset.mem_univ i)) } }
  { intro hboth
    dsimp only [H, susyNilpotentHam]
    rw [Matrix.smul_mulVec, Matrix.add_mulVec, <- Matrix.mulVec_mulVec, <- Matrix.mulVec_mulVec,
      hboth.1, hboth.2, Matrix.mulVec_zero, Matrix.mulVec_zero, add_zero, smul_zero] }

/-- **SUSY Isospectral Fermion Pairing Theorem (Finite-Dimensional `Matrix`)**:
Every nonzero eigenstate `H v = E v` (`E != 0`, `Q v != 0`) has strictly positive real energy `E.re > 0`,
isospectral superpartners `Q v, Q^H v`, cross-orthogonality, and invertible chiral norm scaling `2 E.re`. -/
theorem susy_isospectral_fermion_pairing {n : Nat}
    (Q : Matrix (Fin n) (Fin n) Complex) (hQ2 : Q * Q = 0)
    (v : Fin n -> Complex) (E : Complex)
    (heig : (susyNilpotentHam Q).mulVec v = HSMul.hSMul E v)
    (hE : Ne E 0) (hQv : Ne (Q.mulVec v) 0) :
    let H := susyNilpotentHam Q
    H.mulVec (Q.mulVec v) = HSMul.hSMul E (Q.mulVec v) /\
    H.mulVec (Q.conjTranspose.mulVec v) = HSMul.hSMul E (Q.conjTranspose.mulVec v) /\
    (E.im = 0 /\ 0 < E.re) /\
    Q.mulVec (Q.mulVec v) = 0 /\
    dotProduct (star (Q.mulVec v)) (Q.conjTranspose.mulVec v) = 0 /\
    (Q.conjTranspose.mulVec v = 0 ->
      Q.conjTranspose.mulVec (Q.mulVec v) = HSMul.hSMul (2 * E) v /\
      dotProduct (star v) (Q.mulVec v) = 0 /\
      Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) =
        2 * E.re * Finset.sum Finset.univ (fun i => Complex.normSq (v i))) := by
  intro H
  have hbase := susy_qm_nilpotent_supercharge_positivity_and_bps_kernel Q hQ2
  have hHQ := hbase.1
  have hHQH := hbase.2.1
  have hHh := hbase.2.2.1
  have hquad := hbase.2.2.2.1
  have hv_ne : Ne v 0 := fun hv0 => hQv (by rw [hv0, Matrix.mulVec_zero])
  have hv_norm_pos : 0 < Finset.sum Finset.univ (fun i => Complex.normSq (v i)) := by
    have hex : Exists fun i : Fin n => Ne (v i) 0 := by by_contra h; push Not at h; exact hv_ne (funext h)
    cases hex with | intro i0 hi0 =>
    exact lt_of_lt_of_le (Complex.normSq_pos.mpr hi0)
      (Finset.single_le_sum (fun i _ => Complex.normSq_nonneg (v i)) (Finset.mem_univ i0))
  have hvv : dotProduct (star v) v = ((Finset.sum Finset.univ (fun i => Complex.normSq (v i)) : Real) : Complex) := by
    rw [dotProduct, Complex.ofReal_sum]
    exact Finset.sum_congr rfl (fun i _ => by simp [Pi.star_apply, mul_comm, Complex.mul_conj])
  have hdot_eig : dotProduct (star v) (H.mulVec v) = E * ((Finset.sum Finset.univ (fun i => Complex.normSq (v i)) : Real) : Complex) := by
    rw [heig, dotProduct_smul, smul_eq_mul, hvv]
  have hdot_real : (dotProduct (star v) (H.mulVec v)).im = 0 := by
    have hconj : star (dotProduct (star v) (H.mulVec v)) = dotProduct (star v) (H.mulVec v) := by
      calc star (dotProduct (star v) (H.mulVec v))
          = dotProduct (star (H.mulVec v)) v := by simp [dotProduct, mul_comm]
        _ = dotProduct (Matrix.vecMul (star v) H.conjTranspose) v := by
            congr 1; ext i; simp [Matrix.vecMul, dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, mul_comm]
        _ = dotProduct (star v) (H.conjTranspose.mulVec v) := (Matrix.dotProduct_mulVec _ _ _).symm
        _ = dotProduct (star v) (H.mulVec v) := by rw [hHh]
    have him := congrArg Complex.im hconj
    simp only [Complex.star_def, Complex.conj_im] at him
    linarith
  have hE_rp : E.im = 0 /\ 0 < E.re := by
    have him_eq : E.im * Finset.sum Finset.univ (fun i => Complex.normSq (v i)) = 0 := by
      have h := congrArg Complex.im hdot_eig
      rw [hdot_real, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, mul_zero, zero_add] at h; exact h.symm
    have hEim : E.im = 0 := (mul_eq_zero.mp him_eq).resolve_right hv_norm_pos.ne'
    have hre_eq : (dotProduct (star v) (H.mulVec v)).re = E.re * Finset.sum Finset.univ (fun i => Complex.normSq (v i)) := by
      have h := congrArg Complex.re hdot_eig
      rw [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero] at h; exact h
    have hre_nn : 0 <= E.re := nonneg_of_mul_nonneg_left (by rw [<- hre_eq]; exact (hquad v).2) hv_norm_pos
    have hEre_ne : Ne E.re 0 := fun h0 => hE (Complex.ext h0 hEim)
    exact And.intro hEim (lt_of_le_of_ne hre_nn hEre_ne.symm)
  have heigQ : H.mulVec (Q.mulVec v) = HSMul.hSMul E (Q.mulVec v) := by
    calc H.mulVec (Q.mulVec v) = (H * Q).mulVec v := Matrix.mulVec_mulVec v H Q
      _ = (Q * H).mulVec v := by rw [hHQ]
      _ = Q.mulVec (H.mulVec v) := (Matrix.mulVec_mulVec v Q H).symm
      _ = HSMul.hSMul E (Q.mulVec v) := by rw [heig, Matrix.mulVec_smul]
  have heigQH : H.mulVec (Q.conjTranspose.mulVec v) = HSMul.hSMul E (Q.conjTranspose.mulVec v) := by
    calc H.mulVec (Q.conjTranspose.mulVec v) = (H * Q.conjTranspose).mulVec v := Matrix.mulVec_mulVec v H Q.conjTranspose
      _ = (Q.conjTranspose * H).mulVec v := by rw [hHQH]
      _ = Q.conjTranspose.mulVec (H.mulVec v) := (Matrix.mulVec_mulVec v Q.conjTranspose H).symm
      _ = HSMul.hSMul E (Q.conjTranspose.mulVec v) := by rw [heig, Matrix.mulVec_smul]
  have hQQv : Q.mulVec (Q.mulVec v) = 0 := by rw [Matrix.mulVec_mulVec, hQ2, Matrix.zero_mulVec]
  have horth : dotProduct (star (Q.mulVec v)) (Q.conjTranspose.mulVec v) = 0 := by
    have hQH2 : Q.conjTranspose * Q.conjTranspose = 0 := by
      rw [<- Matrix.conjTranspose_mul, hQ2, Matrix.conjTranspose_zero]
    calc dotProduct (star (Q.mulVec v)) (Q.conjTranspose.mulVec v)
        = dotProduct (Matrix.vecMul (star v) Q.conjTranspose) (Q.conjTranspose.mulVec v) := by
          congr 1; ext i; simp [Matrix.vecMul, dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, mul_comm]
      _ = dotProduct (star v) ((Q.conjTranspose * Q.conjTranspose).mulVec v) := by
          rw [<- Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec]
      _ = 0 := by rw [hQH2, Matrix.zero_mulVec, dotProduct_zero]
  refine And.intro heigQ (And.intro heigQH (And.intro hE_rp (And.intro hQQv (And.intro horth ?_))))
  intro hQhv
  have hlhs : HSMul.hSMul (2 : Complex) (H.mulVec v) = Q.conjTranspose.mulVec (Q.mulVec v) := by
    dsimp only [H, susyNilpotentHam]
    rw [Matrix.smul_mulVec, smul_smul]; norm_num
    rw [Matrix.add_mulVec, <- Matrix.mulVec_mulVec, <- Matrix.mulVec_mulVec, hQhv, Matrix.mulVec_zero, add_zero]
  have hchiral : Q.conjTranspose.mulVec (Q.mulVec v) = HSMul.hSMul (2 * E) v := by
    rw [<- hlhs, heig, smul_smul]
  have hvQ_orth : dotProduct (star v) (Q.mulVec v) = 0 := by
    calc dotProduct (star v) (Q.mulVec v) = dotProduct (star (Q.conjTranspose.mulVec v)) v := by
          rw [Matrix.dotProduct_mulVec]; congr 1; ext i
          simp [Matrix.vecMul, dotProduct, Matrix.mulVec, Matrix.conjTranspose_apply, mul_comm]
      _ = 0 := by rw [hQhv, star_zero, zero_dotProduct]
  have hnorm_sc : Finset.sum Finset.univ (fun i => Complex.normSq (Q.mulVec v i)) =
      2 * E.re * Finset.sum Finset.univ (fun i => Complex.normSq (v i)) := by
    have hq := (hquad v).1
    have hre_eq : (dotProduct (star v) (H.mulVec v)).re = E.re * Finset.sum Finset.univ (fun i => Complex.normSq (v i)) := by
      have h := congrArg Complex.re hdot_eig
      rw [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero] at h; exact h
    have hz : Finset.sum Finset.univ (fun i => Complex.normSq (Q.conjTranspose.mulVec v i)) = 0 := by simp [hQhv]
    rw [hre_eq, hz, add_zero] at hq; linarith
  exact And.intro hchiral (And.intro hvQ_orth hnorm_sc)

/-- **`SU(5)` Interleaved-Eigenvalue Operator-Norm LP Counterexample & Interval-Separation Repair**:
1. Explicit `SU(5)` counterexample: `A = diag(-1, 1)`, `B = diag(-2, 0, 2)` obey pairwise spectral
   separation `|A_ii - B_jj| >= 1` for all `(i, j)`, yet with unit vectors `u = (1, 1)^T / sqrt 2`,
   `v = (1, sqrt 6, 1)^T / sqrt 8` (`u perp A u`, `v perp B v`, `||A u|| = ||B v|| = 1`) and
   `V = u v^T + (3/4) (A u)(B v)^T` (`||V||_op <= 1`, `V v = u`), the operator-norm LP pairing
   evaluates to `u^T (A^2 V - 2 A V B + V B^2) v = 1/2 < 1`;
2. Interval-separation repair: whenever `|a - b| >= rMin >= 0` and `sA, sB >= 0`,
   `(a^2 + sA^2) - 2(a b + sA sB) + (b^2 + sB^2) = (a - b)^2 + (sA - sB)^2 >= rMin^2`. -/
theorem su5_interleaved_eigenvalues_opnorm_counterexample_and_interval_repair :
    (let A : Matrix (Fin 2) (Fin 2) Real := Matrix.diagonal ![-1, 1]
     let B : Matrix (Fin 3) (Fin 3) Real := Matrix.diagonal ![-2, 0, 2]
     let u : Fin 2 -> Real := ![1 / Real.sqrt 2, 1 / Real.sqrt 2]
     let v : Fin 3 -> Real := ![1 / Real.sqrt 8, Real.sqrt 6 / Real.sqrt 8, 1 / Real.sqrt 8]
     let Au : Fin 2 -> Real := A.mulVec u
     let Bv : Fin 3 -> Real := B.mulVec v
     let V : Matrix (Fin 2) (Fin 3) Real :=
       Matrix.of (fun i j => u i * v j + (3 / 4 : Real) * Au i * Bv j)
     (forall (i : Fin 2) (j : Fin 3), (1 : Real) <= abs (A i i - B j j)) /\
     dotProduct u u = 1 /\ dotProduct v v = 1 /\
     dotProduct u Au = 0 /\ dotProduct v Bv = 0 /\
     dotProduct Au Au = 1 /\ dotProduct Bv Bv = 1 /\
     V.mulVec v = u /\
     (forall x : Fin 3 -> Real, dotProduct (V.mulVec x) (V.mulVec x) <= dotProduct x x) /\
     dotProduct u ((A * A * V - HSMul.hSMul (2 : Real) (A * V * B) + V * B * B).mulVec v) = (1 / 2 : Real) /\
     dotProduct u ((A * A * V - HSMul.hSMul (2 : Real) (A * V * B) + V * B * B).mulVec v) < 1) /\
    (forall a b sA sB rMin : Real, 0 <= rMin -> rMin <= abs (a - b) -> 0 <= sA -> 0 <= sB ->
      (a ^ 2 + sA ^ 2) - 2 * (a * b + sA * sB) + (b ^ 2 + sB ^ 2) = (a - b) ^ 2 + (sA - sB) ^ 2 /\
      rMin ^ 2 <= (a ^ 2 + sA ^ 2) - 2 * (a * b + sA * sB) + (b ^ 2 + sB ^ 2)) := by
  constructor
  { intro A B u v Au Bv V
    have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    have hs6 : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num)
    have hs8 : Real.sqrt 8 ^ 2 = 8 := Real.sq_sqrt (by norm_num)
    have hgap : forall (i : Fin 2) (j : Fin 3), (1 : Real) <= abs (A i i - B j j) := by
      intro i j; fin_cases i <;> fin_cases j <;> simp [A, B] <;> norm_num
    have huu : dotProduct u u = 1 := by
      simp [dotProduct, Fin.sum_univ_two, u]; rw [<- sq, inv_pow, hs2]; norm_num
    have hvv : dotProduct v v = 1 := by
      simp [dotProduct, Fin.sum_univ_three, v]
      rw [<- sq, <- sq, inv_pow, div_pow, hs6, hs8]; norm_num
    have huAu : dotProduct u Au = 0 := by
      simp [dotProduct, Fin.sum_univ_two, Au, A, u, Matrix.mulVec]
    have hvBv : dotProduct v Bv = 0 := by
      simp [dotProduct, Fin.sum_univ_three, Bv, B, v, Matrix.mulVec]
    have hAuAu : dotProduct Au Au = 1 := by
      simp [dotProduct, Fin.sum_univ_two, Au, A, u, Matrix.mulVec]
      rw [<- sq, inv_pow, hs2]; norm_num
    have hBvBv : dotProduct Bv Bv = 1 := by
      simp [dotProduct, Fin.sum_univ_three, Bv, B, v, Matrix.mulVec]
      have h8 : Inv.inv (Real.sqrt 8) ^ 2 = (1 / 8 : Real) := by rw [inv_pow, hs8]; norm_num
      calc 2 * Inv.inv (Real.sqrt 8) * (2 * Inv.inv (Real.sqrt 8)) +
            2 * Inv.inv (Real.sqrt 8) * (2 * Inv.inv (Real.sqrt 8))
          = 8 * Inv.inv (Real.sqrt 8) ^ 2 := by ring
        _ = 1 := by rw [h8]; norm_num
    have hVx : forall x : Fin 3 -> Real,
        V.mulVec x = fun i => dotProduct v x * u i + (3 / 4 : Real) * dotProduct Bv x * Au i := by
      intro x; ext i
      simp [V, Matrix.mulVec, dotProduct, Fin.sum_univ_three]; ring
    have hVv : V.mulVec v = u := by
      rw [hVx v, hvv, dotProduct_comm Bv v, hvBv]; ext i; ring
    have hVop : forall x : Fin 3 -> Real, dotProduct (V.mulVec x) (V.mulVec x) <= dotProduct x x := by
      intro x
      set c1 : Real := dotProduct v x
      set c2 : Real := dotProduct Bv x
      have hnormV : dotProduct (V.mulVec x) (V.mulVec x) = c1 ^ 2 + (9 / 16 : Real) * c2 ^ 2 := by
        rw [hVx x]
        have hexp : dotProduct (fun i => c1 * u i + (3 / 4 : Real) * c2 * Au i)
            (fun i => c1 * u i + (3 / 4 : Real) * c2 * Au i) =
            c1 ^ 2 * dotProduct u u + (3 / 2 : Real) * c1 * c2 * dotProduct u Au +
            (9 / 16 : Real) * c2 ^ 2 * dotProduct Au Au := by
          simp [dotProduct, Fin.sum_univ_two]; ring
        rw [hexp, huu, huAu, hAuAu]; ring
      have hbessel : 0 <= dotProduct x x - c1 ^ 2 - c2 ^ 2 := by
        let w : Fin 3 -> Real := fun j => x j - c1 * v j - c2 * Bv j
        have hwnn : 0 <= dotProduct w w := by
          simp only [dotProduct, Fin.sum_univ_three]
          nlinarith [sq_nonneg (w 0), sq_nonneg (w 1), sq_nonneg (w 2)]
        have hwid : dotProduct w w =
            dotProduct x x - 2 * c1 * dotProduct v x - 2 * c2 * dotProduct Bv x +
            c1 ^ 2 * dotProduct v v + 2 * c1 * c2 * dotProduct v Bv + c2 ^ 2 * dotProduct Bv Bv := by
          simp [dotProduct, Fin.sum_univ_three, w]; ring
        rw [hvv, hvBv, hBvBv] at hwid
        dsimp only [c1, c2] at hwid
        change 0 <= dotProduct x x - dotProduct v x ^ 2 - dotProduct Bv x ^ 2
        linarith
      rw [hnormV]
      nlinarith
    have heval : dotProduct u ((A * A * V - HSMul.hSMul (2 : Real) (A * V * B) + V * B * B).mulVec v) = (1 / 2 : Real) := by
      have hAA : A * A = 1 := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [A, Matrix.mul_apply, Fin.sum_univ_two]
      have h1 : dotProduct u ((A * A * V).mulVec v) = 1 := by
        rw [hAA, Matrix.one_mul, hVv, huu]
      have h2 : dotProduct u ((A * V * B).mulVec v) = (3 / 4 : Real) := by
        rw [Matrix.mul_assoc, <- Matrix.mulVec_mulVec, <- Matrix.mulVec_mulVec]
        change dotProduct u (A.mulVec (V.mulVec Bv)) = 3 / 4
        rw [hVx Bv, hvBv, hBvBv]
        have hVbv : (fun i => 0 * u i + (3 / 4 : Real) * 1 * Au i) = fun i => (3 / 4 : Real) * Au i := by
          ext i; ring
        rw [hVbv]
        have hAu_step : dotProduct u (A.mulVec (fun i => (3 / 4 : Real) * Au i)) =
            (3 / 4 : Real) * dotProduct Au Au := by
          simp [dotProduct, Fin.sum_univ_two, A, Au, Matrix.mulVec]; ring
        rw [hAu_step, hAuAu]; ring
      have h3 : dotProduct u ((V * B * B).mulVec v) = 1 := by
        rw [Matrix.mul_assoc, <- Matrix.mulVec_mulVec, <- Matrix.mulVec_mulVec]
        change dotProduct u (V.mulVec (B.mulVec Bv)) = 1
        rw [hVx (B.mulVec Bv)]
        have hdot : dotProduct u (fun i => dotProduct v (B.mulVec Bv) * u i +
            (3 / 4 : Real) * dotProduct Bv (B.mulVec Bv) * Au i) =
            dotProduct v (B.mulVec Bv) * dotProduct u u +
            (3 / 4 : Real) * dotProduct Bv (B.mulVec Bv) * dotProduct u Au := by
          simp [dotProduct, Fin.sum_univ_two]; ring
        rw [hdot, huu, huAu, mul_one, mul_zero, add_zero]
        have hvBBv : dotProduct v (B.mulVec Bv) = dotProduct Bv Bv := by
          simp [dotProduct, Fin.sum_univ_three, B, Bv, Matrix.mulVec]; ring
        rw [hvBBv, hBvBv]
      have hlin : dotProduct u ((A * A * V - HSMul.hSMul (2 : Real) (A * V * B) + V * B * B).mulVec v) =
          dotProduct u ((A * A * V).mulVec v) - 2 * dotProduct u ((A * V * B).mulVec v) +
          dotProduct u ((V * B * B).mulVec v) := by
        simp [Matrix.add_mulVec, Matrix.sub_mulVec, Matrix.smul_mulVec, dotProduct, Fin.sum_univ_two]; ring
      rw [hlin, h1, h2, h3]; norm_num
    exact And.intro hgap (And.intro huu (And.intro hvv (And.intro huAu (And.intro hvBv
      (And.intro hAuAu (And.intro hBvBv (And.intro hVv (And.intro hVop
        (And.intro heval (by rw [heval]; norm_num)))))))))) }
  { intro a b sA sB rMin hrMin hgap _ _
    have hid : (a ^ 2 + sA ^ 2) - 2 * (a * b + sA * sB) + (b ^ 2 + sB ^ 2) =
        (a - b) ^ 2 + (sA - sB) ^ 2 := by ring
    refine And.intro hid ?_
    rw [hid]
    have hsq : rMin ^ 2 <= (a - b) ^ 2 := by
      have h1 := pow_le_pow_nonneg hrMin hgap 2
      rwa [sq_abs] at h1
    nlinarith [sq_nonneg (sA - sB)] }

/-- **Single-Probe Non-Collinear All-`N` Sharp `-9/2` Local LP Bound**:
For ALL real `(a, b, r)` in the unit ball `a^2 + b^2 + r^2 <= 1`, with `x = sqrt(a^2 + b^2)`,
`h = sqrt(a^2 + 9 b^2)`, `L = 2 (x + h)`, and `S = 9/2 + 4 b^2 + r^2`:
1. Exact identity `S - L = (1/2)(h - 2)^2 + (1/2)(1 - x)(5 + x) + r^2 >= (1/2)(h - 2)^2 + (5/2) r^2 >= 0`;
2. Exact identity `S - h = 4 - (1/2) x^2 + (1/2)(h - 1)^2 + r^2 >= 7/2 + (1/2)(h - 1)^2 > 0`;
3. Exact `h >= 3/2` vs `h <= 3/2` split (`145/16 >= 9` and `147/16 >= 9`) proving `(S - L)(S - h) >= 9 r^2`,
   hence `lamMax([[L, 3 |r|], [3 |r|, h]]) <= S`, i.e., `-(9/2) <= 4 b^2 + r^2 - lamMax`;
4. Exact saturation at `a = sqrt(5/8)`, `b = sqrt(3/8)`, `r = 0`, where `4 b^2 + r^2 - L = -9/2`. -/
theorem single_probe_noncollinear_all_n_sharp_nine_halves_bound
    (a b r : Real) (hunit : a ^ 2 + b ^ 2 + r ^ 2 <= 1) :
    let x : Real := Real.sqrt (a ^ 2 + b ^ 2)
    let h : Real := Real.sqrt (a ^ 2 + 9 * b ^ 2)
    let L : Real := 2 * (x + h)
    let S : Real := 9 / 2 + 4 * b ^ 2 + r ^ 2
    let lamMax : Real := ((L + h) + Real.sqrt ((L - h) ^ 2 + 36 * r ^ 2)) / 2
    (S - L = (1 / 2 : Real) * (h - 2) ^ 2 + (1 / 2 : Real) * (1 - x) * (5 + x) + r ^ 2 /\
      (1 / 2 : Real) * (h - 2) ^ 2 + (5 / 2 : Real) * r ^ 2 <= S - L /\
      0 <= S - L) /\
    (S - h = 4 - (1 / 2 : Real) * x ^ 2 + (1 / 2 : Real) * (h - 1) ^ 2 + r ^ 2 /\
      (7 / 2 : Real) + (1 / 2 : Real) * (h - 1) ^ 2 <= S - h /\
      0 < S - h) /\
    (9 * r ^ 2 <= (S - L) * (S - h) /\
      lamMax <= S /\
      -(9 / 2 : Real) <= 4 * b ^ 2 + r ^ 2 - lamMax) /\
    (let a0 : Real := Real.sqrt (5 / 8 : Real)
     let b0 : Real := Real.sqrt (3 / 8 : Real)
     let x0 : Real := Real.sqrt (a0 ^ 2 + b0 ^ 2)
     let h0 : Real := Real.sqrt (a0 ^ 2 + 9 * b0 ^ 2)
     a0 ^ 2 + b0 ^ 2 + (0 : Real) ^ 2 = 1 /\
     4 * b0 ^ 2 + (0 : Real) ^ 2 - 2 * (x0 + h0) = -(9 / 2 : Real)) := by
  intro x h L S lamMax
  have hx2 : x ^ 2 = a ^ 2 + b ^ 2 := Real.sq_sqrt (by positivity)
  have hh2 : h ^ 2 = a ^ 2 + 9 * b ^ 2 := Real.sq_sqrt (by positivity)
  have h4b2 : 4 * b ^ 2 = (h ^ 2 - x ^ 2) / 2 := by linarith
  have hx2_le : x ^ 2 <= 1 - r ^ 2 := by linarith
  have hx_le1 : x <= 1 := Real.sqrt_le_one.mpr (by linarith [sq_nonneg r])
  have hr2_le1 : r ^ 2 <= 1 := by linarith [sq_nonneg a, sq_nonneg b]
  have hr2_nn : 0 <= r ^ 2 := sq_nonneg r
  have hSL_id : S - L = (1 / 2 : Real) * (h - 2) ^ 2 + (1 / 2 : Real) * (1 - x) * (5 + x) + r ^ 2 := by
    have hS : S = 9 / 2 + 4 * b ^ 2 + r ^ 2 := rfl
    have hL : L = 2 * (x + h) := rfl
    linarith [hS, hL, h4b2]
  have hSL_lb : (1 / 2 : Real) * (h - 2) ^ 2 + (5 / 2 : Real) * r ^ 2 <= S - L := by
    have h1 : (3 / 2 : Real) * (1 - x ^ 2) <= (1 / 2 : Real) * (1 - x) * (5 + x) := by
      have hd : (1 / 2 : Real) * (1 - x) * (5 + x) - (3 / 2 : Real) * (1 - x ^ 2) = (1 - x) ^ 2 := by ring
      linarith [sq_nonneg (1 - x)]
    linarith [hSL_id, h1, hx2_le]
  have hSL_nn : 0 <= S - L := by linarith [hSL_lb, sq_nonneg (h - 2), hr2_nn]
  have hSh_id : S - h = 4 - (1 / 2 : Real) * x ^ 2 + (1 / 2 : Real) * (h - 1) ^ 2 + r ^ 2 := by
    have hS : S = 9 / 2 + 4 * b ^ 2 + r ^ 2 := rfl
    linarith [hS, h4b2]
  have hSh_lb : (7 / 2 : Real) + (1 / 2 : Real) * (h - 1) ^ 2 <= S - h := by
    linarith [hSh_id, hx2_le, hr2_nn]
  have hSh_pos : 0 < S - h := by linarith [hSh_lb, sq_nonneg (h - 1)]
  have hprod : 9 * r ^ 2 <= (S - L) * (S - h) := by
    by_cases hh32 : (3 / 2 : Real) <= h
    { have hh1_sq : (1 / 4 : Real) <= (h - 1) ^ 2 := by
        have hd : (h - 1) ^ 2 - 1 / 4 = (h - 3 / 2) ^ 2 + (h - 3 / 2) := by ring
        linarith [sq_nonneg (h - 3 / 2)]
      have hSh_29 : (29 / 8 : Real) <= S - h := by linarith [hSh_lb, hh1_sq]
      have hSL_52 : (5 / 2 : Real) * r ^ 2 <= S - L := by linarith [hSL_lb, sq_nonneg (h - 2)]
      have h145 : (145 / 16 : Real) * r ^ 2 <= (S - L) * (S - h) := by
        calc (145 / 16 : Real) * r ^ 2 = ((5 / 2 : Real) * r ^ 2) * (29 / 8 : Real) := by ring
          _ <= (S - L) * (S - h) := mul_le_mul hSL_52 hSh_29 (by norm_num) hSL_nn
      linarith [h145, hr2_nn] }
    { have hh_le : h <= 3 / 2 := le_of_not_ge hh32
      have hsq_ge : (1 / 4 : Real) <= (h - 2) ^ 2 := by
        have hd : (h - 2) ^ 2 - 1 / 4 = (3 / 2 - h) ^ 2 + (3 / 2 - h) := by ring
        linarith [sq_nonneg (3 / 2 - h)]
      have hSL_21 : (21 / 8 : Real) * r ^ 2 <= S - L := by linarith [hSL_lb, hsq_ge, hr2_le1]
      have hSh_72 : (7 / 2 : Real) <= S - h := by linarith [hSh_lb, sq_nonneg (h - 1)]
      have h147 : (147 / 16 : Real) * r ^ 2 <= (S - L) * (S - h) := by
        calc (147 / 16 : Real) * r ^ 2 = ((21 / 8 : Real) * r ^ 2) * (7 / 2 : Real) := by ring
          _ <= (S - L) * (S - h) := mul_le_mul hSL_21 hSh_72 (by norm_num) hSL_nn
      linarith [h147, hr2_nn] }
  have hlam_le : lamMax <= S := by
    have hdiff_pos : 0 < 2 * S - (L + h) := by linarith [hSL_nn, hSh_pos]
    have hrad_le : (L - h) ^ 2 + 36 * r ^ 2 <= (2 * S - (L + h)) ^ 2 := by
      have hid : (2 * S - (L + h)) ^ 2 - ((L - h) ^ 2 + 36 * r ^ 2) = 4 * ((S - L) * (S - h) - 9 * r ^ 2) := by ring
      linarith [hid, hprod]
    have hrt_le : Real.sqrt ((L - h) ^ 2 + 36 * r ^ 2) <= 2 * S - (L + h) :=
      Real.sqrt_le_iff.mpr (And.intro hdiff_pos.le hrad_le)
    have hlam_eq : lamMax = ((L + h) + Real.sqrt ((L - h) ^ 2 + 36 * r ^ 2)) / 2 := rfl
    linarith [hlam_eq, hrt_le]
  have hlp_ge : -(9 / 2 : Real) <= 4 * b ^ 2 + r ^ 2 - lamMax := by
    have hS : S = 9 / 2 + 4 * b ^ 2 + r ^ 2 := rfl
    linarith [hS, hlam_le]
  have hsat :
      let a0 : Real := Real.sqrt (5 / 8 : Real)
      let b0 : Real := Real.sqrt (3 / 8 : Real)
      let x0 : Real := Real.sqrt (a0 ^ 2 + b0 ^ 2)
      let h0 : Real := Real.sqrt (a0 ^ 2 + 9 * b0 ^ 2)
      a0 ^ 2 + b0 ^ 2 + (0 : Real) ^ 2 = 1 /\
      4 * b0 ^ 2 + (0 : Real) ^ 2 - 2 * (x0 + h0) = -(9 / 2 : Real) := by
    intro a0 b0 x0 h0
    have ha0 : a0 ^ 2 = 5 / 8 := Real.sq_sqrt (by norm_num)
    have hb0 : b0 ^ 2 = 3 / 8 := Real.sq_sqrt (by norm_num)
    have hx0 : x0 = 1 := by dsimp only [x0]; rw [ha0, hb0]; norm_num
    have hh0 : h0 = 2 := by
      dsimp only [h0]; rw [ha0, hb0]
      rw [show (5 / 8 : Real) + 9 * (3 / 8) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    exact And.intro (by linarith) (by rw [hb0, hx0, hh0]; norm_num)
  exact And.intro (And.intro hSL_id (And.intro hSL_lb hSL_nn))
    (And.intro (And.intro hSh_id (And.intro hSh_lb hSh_pos))
      (And.intro (And.intro hprod (And.intro hlam_le hlp_ge)) hsat))

/-- **Local LP Maximum-Support `q -> 1^-` Limiting Optimality (`2 - 10 q -> -8` and `3/2 - 6 q -> -9/2`)**:
Proves strict finite-`q` separation above the sharp constants `-8` (two-cluster) and `-9/2`
(single-probe) for every `q in (0, 1)`, exact left-limit convergence `Tendsto ... (nhdsWithin 1 (Set.Iio 1))`
as `q -> 1^-`, and explicit `eps`-sharp attainment in `(0, 1)`. -/
theorem lp_max_support_q_limit_optimality :
    (forall q : Real, 0 < q -> q < 1 ->
      -(8 : Real) < 2 - 10 * q /\ -(9 / 2 : Real) < (3 / 2 : Real) - 6 * q) /\
    Tendsto (fun q : Real => (2 : Real) - 10 * q) (nhdsWithin 1 (Set.Iio 1)) (nhds (-(8 : Real))) /\
    Tendsto (fun q : Real => (3 / 2 : Real) - 6 * q) (nhdsWithin 1 (Set.Iio 1)) (nhds (-(9 / 2 : Real))) /\
    (forall eps : Real, 0 < eps -> Exists fun q : Real =>
      0 < q /\ q < 1 /\
      2 - 10 * q < -(8 : Real) + eps /\
      (3 / 2 : Real) - 6 * q < -(9 / 2 : Real) + eps) := by
  have hstrict : forall q : Real, 0 < q -> q < 1 ->
      -(8 : Real) < 2 - 10 * q /\ -(9 / 2 : Real) < (3 / 2 : Real) - 6 * q := by
    intro q _ hq1; exact And.intro (by linarith) (by linarith)
  have ht1 : Tendsto (fun q : Real => (2 : Real) - 10 * q) (nhdsWithin 1 (Set.Iio 1)) (nhds (-(8 : Real))) := by
    have hc : Continuous (fun q : Real => (2 : Real) - 10 * q) := continuous_const.sub (continuous_const.mul continuous_id)
    have hval : (2 : Real) - 10 * (1 : Real) = -(8 : Real) := by norm_num
    rw [<- hval]
    exact hc.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  have ht2 : Tendsto (fun q : Real => (3 / 2 : Real) - 6 * q) (nhdsWithin 1 (Set.Iio 1)) (nhds (-(9 / 2 : Real))) := by
    have hc : Continuous (fun q : Real => (3 / 2 : Real) - 6 * q) := continuous_const.sub (continuous_const.mul continuous_id)
    have hval : (3 / 2 : Real) - 6 * (1 : Real) = -(9 / 2 : Real) := by norm_num
    rw [<- hval]
    exact hc.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
  have hsharp : forall eps : Real, 0 < eps -> Exists fun q : Real =>
      0 < q /\ q < 1 /\
      2 - 10 * q < -(8 : Real) + eps /\
      (3 / 2 : Real) - 6 * q < -(9 / 2 : Real) + eps := by
    intro eps heps
    refine Exists.intro (max (1 / 2 : Real) (1 - eps / 20)) ?_
    have hq_lo1 : (1 / 2 : Real) <= max (1 / 2 : Real) (1 - eps / 20) := le_max_left _ _
    have hq_lo2 : 1 - eps / 20 <= max (1 / 2 : Real) (1 - eps / 20) := le_max_right _ _
    have hq_lt1 : max (1 / 2 : Real) (1 - eps / 20) < 1 := max_lt (by norm_num) (by linarith)
    exact And.intro (by linarith) (And.intro hq_lt1 (And.intro (by linarith) (by linarith)))
  exact And.intro hstrict (And.intro ht1 (And.intro ht2 hsharp))

/-- **3-State Cyclic Non-Detailed-Balance Stationary Generator & Universal Spohn Nonnegativity**:
For ANY strictly positive vector `pi : Fin 3 -> Real` (`forall i, 0 < pi i`), the cyclic 3-state
Markov generator `q i (i + 1) = 2 / pi i`, `q i (i - 1) = 1 / pi i`, `q i i = -3 / pi i`
(indices modulo 3) satisfies:
1. Valid generator: every row sums to `0` and all off-diagonal rates are strictly positive;
2. Strict violation of detailed balance: `pi 0 * q 0 1 = 2 != 1 = pi 1 * q 1 0`;
3. Exact stationarity: `forall j : Fin 3, sum_i pi i * q i j = 0`;
4. Universal Spohn entropy-production nonnegativity: for EVERY strictly positive vector
   `p : Fin 3 -> Real` (`forall i, 0 < p i`),
   `sigma(p) = - sum_i sum_j p i * q i j * log(p j / pi j) >= 0`,
   with equality `sigma(p) = 0 <-> p 0 / pi 0 = p 1 / pi 1 /\ p 1 / pi 1 = p 2 / pi 2`.
Proves unconditionally that detailed balance is NOT necessary for Spohn entropy production
nonnegativity; stationarity alone suffices. -/
theorem three_state_cyclic_non_db_stationary_spohn_nonneg
    (pi : Fin 3 -> Real) (hpi : forall i : Fin 3, 0 < pi i) :
    let q : Fin 3 -> Fin 3 -> Real := fun i j =>
      if j = i then -(3 : Real) / pi i
      else if j = i + 1 then (2 : Real) / pi i
      else (1 : Real) / pi i
    (forall i : Fin 3, Finset.sum Finset.univ (fun j : Fin 3 => q i j) = 0) /\
    (forall i j : Fin 3, Ne i j -> 0 < q i j) /\
    (pi 0 * q 0 1 = 2 /\ pi 1 * q 1 0 = 1 /\ Ne (pi 0 * q 0 1) (pi 1 * q 1 0)) /\
    (forall j : Fin 3, Finset.sum Finset.univ (fun i : Fin 3 => pi i * q i j) = 0) /\
    (forall (p : Fin 3 -> Real), (forall i : Fin 3, 0 < p i) ->
      let sigma : Real :=
        -(Finset.sum Finset.univ (fun i : Fin 3 =>
            Finset.sum Finset.univ (fun j : Fin 3 => p i * q i j * Real.log (p j / pi j))))
      0 <= sigma /\
      (sigma = 0 <-> p 0 / pi 0 = p 1 / pi 1 /\ p 1 / pi 1 = p 2 / pi 2)) := by
  intro q
  have hpi0 : Ne (pi 0) 0 := (hpi 0).ne'
  have hpi1 : Ne (pi 1) 0 := (hpi 1).ne'
  have hpi2 : Ne (pi 2) 0 := (hpi 2).ne'
  have hrow : forall i : Fin 3, Finset.sum Finset.univ (fun j : Fin 3 => q i j) = 0 := by
    intro i
    fin_cases i
    { simp only [Fin.sum_univ_three, q]; norm_num; field_simp [hpi0]; ring }
    { simp only [Fin.sum_univ_three, q]; norm_num; field_simp [hpi1]; ring }
    { simp only [Fin.sum_univ_three, q]; norm_num; field_simp [hpi2]; ring }
  have hoff : forall i j : Fin 3, Ne i j -> 0 < q i j := by
    intro i j hne
    fin_cases i <;> fin_cases j <;> simp only [q] at *
    { exact absurd rfl hne }
    { exact div_pos (by norm_num) (hpi 0) }
    { exact div_pos (by norm_num) (hpi 0) }
    { exact div_pos (by norm_num) (hpi 1) }
    { exact absurd rfl hne }
    { exact div_pos (by norm_num) (hpi 1) }
    { exact div_pos (by norm_num) (hpi 2) }
    { exact div_pos (by norm_num) (hpi 2) }
    { exact absurd rfl hne }
  have hdb : pi 0 * q 0 1 = 2 /\ pi 1 * q 1 0 = 1 /\ Ne (pi 0 * q 0 1) (pi 1 * q 1 0) := by
    have h01 : pi 0 * q 0 1 = 2 := by
      simp only [q]; norm_num; field_simp [hpi0]
    have h10 : pi 1 * q 1 0 = 1 := by
      simp only [q]; norm_num; field_simp [hpi1]
    exact And.intro h01 (And.intro h10 (by rw [h01, h10]; norm_num))
  have hstat : forall j : Fin 3, Finset.sum Finset.univ (fun i : Fin 3 => pi i * q i j) = 0 := by
    intro j
    fin_cases j
    { simp only [Fin.sum_univ_three, q]; norm_num; field_simp [hpi0, hpi1, hpi2]; ring }
    { simp only [Fin.sum_univ_three, q]; norm_num; field_simp [hpi0, hpi1, hpi2]; ring }
    { simp only [Fin.sum_univ_three, q]; norm_num; field_simp [hpi0, hpi1, hpi2]; ring }
  have hkl_nn : forall a b : Real, 0 < a -> 0 < b -> 0 <= a * (Real.log a - Real.log b) - a + b := by
    intro a b ha hb
    have hlog := Real.log_le_sub_one_of_pos (div_pos hb ha)
    rw [Real.log_div hb.ne' ha.ne'] at hlog
    have hmul := mul_le_mul_of_nonneg_left hlog ha.le
    have hrhs : a * (b / a - 1) = b - a := by field_simp [ha.ne']
    linarith
  have hkl_pos : forall a b : Real, 0 < a -> 0 < b -> Ne a b -> 0 < a * (Real.log a - Real.log b) - a + b := by
    intro a b ha hb hne
    have hrat_ne : Ne (b / a) 1 := by
      intro h1
      have hba : b = a := (div_eq_one_iff_eq ha.ne').mp h1
      exact hne hba.symm
    have hlog_ne : Ne (Real.log (b / a)) 0 := Real.log_ne_zero_of_pos_of_ne_one (div_pos hb ha) hrat_ne
    have hlt := Real.add_one_lt_exp hlog_ne
    rw [Real.exp_log (div_pos hb ha), Real.log_div hb.ne' ha.ne'] at hlt
    have hmul := mul_lt_mul_of_pos_left hlt ha
    have hrhs : a * (b / a) = b := by field_simp [ha.ne']
    linarith
  have hspohn : forall (p : Fin 3 -> Real), (forall i : Fin 3, 0 < p i) ->
      let sigma : Real :=
        -(Finset.sum Finset.univ (fun i : Fin 3 =>
            Finset.sum Finset.univ (fun j : Fin 3 => p i * q i j * Real.log (p j / pi j))))
      0 <= sigma /\
      (sigma = 0 <-> p 0 / pi 0 = p 1 / pi 1 /\ p 1 / pi 1 = p 2 / pi 2) := by
    intro p hp sigma
    set r0 : Real := p 0 / pi 0
    set r1 : Real := p 1 / pi 1
    set r2 : Real := p 2 / pi 2
    have hr0 : 0 < r0 := div_pos (hp 0) (hpi 0)
    have hr1 : 0 < r1 := div_pos (hp 1) (hpi 1)
    have hr2 : 0 < r2 := div_pos (hp 2) (hpi 2)
    have hsig_id : sigma =
        2 * ((r0 * (Real.log r0 - Real.log r1) - r0 + r1) +
             (r1 * (Real.log r1 - Real.log r2) - r1 + r2) +
             (r2 * (Real.log r2 - Real.log r0) - r2 + r0)) +
            ((r0 * (Real.log r0 - Real.log r2) - r0 + r2) +
             (r1 * (Real.log r1 - Real.log r0) - r1 + r0) +
             (r2 * (Real.log r2 - Real.log r1) - r2 + r1)) := by
      dsimp only [sigma, r0, r1, r2]
      simp only [Fin.sum_univ_three, q]
      norm_num
      ring
    have t01 := hkl_nn r0 r1 hr0 hr1
    have t12 := hkl_nn r1 r2 hr1 hr2
    have t20 := hkl_nn r2 r0 hr2 hr0
    have t02 := hkl_nn r0 r2 hr0 hr2
    have t10 := hkl_nn r1 r0 hr1 hr0
    have t21 := hkl_nn r2 r1 hr2 hr1
    have hnn : 0 <= sigma := by rw [hsig_id]; linarith
    refine And.intro hnn ?_
    constructor
    { intro hzero
      have h01_eq : r0 = r1 := by
        by_contra hne
        have hp01 := hkl_pos r0 r1 hr0 hr1 hne
        linarith
      have h12_eq : r1 = r2 := by
        by_contra hne
        have hp12 := hkl_pos r1 r2 hr1 hr2 hne
        linarith
      exact And.intro h01_eq h12_eq }
    { intro heq
      rw [hsig_id, heq.1, heq.2]
      ring }
  exact And.intro hrow (And.intro hoff (And.intro hdb (And.intro hstat hspohn)))

end

end OSTQD_P13.Z2LocalLPAndEvaporation
