import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_BGIND_IKKT_COSMO.IKKTScaleAnomalyAndSKObstruction

Machine-checked algebraic cores for the single-contour Lorentzian scale anomaly,
doubled-contour Schwinger-Keldysh virial and Berezin top-form obstructions, and
eigenbasis diagonal dropout and response symmetry in zero-dimensional IKKT matrix models:

1. **Boost Faddeev-Popov Scaling Cancellation**:
   Exact cancellation of the gauge-fixing Faddeev-Popov determinant degree `2 (D - 1)`
   against the delta-constraint degree `-2 (D - 1)` for arbitrary `D ≥ 2`, together with the
   explicit `N = 2` scaling laws for the boost-gauge determinant and quartic Lorentzian action.
2. **Single-Contour Lorentzian Schwinger-Dyson Scale Anomaly**:
   Exact derivation from the radial Ward identity `(Δ + 4 i s) Z = 0` (`Z ≠ 0`, `Δ > 0`) that
   `s = i Δ / 4` has strictly positive imaginary part; specialization to
   `⟨S_B⟩_L = (i / 4) (D + N_F / 2) (N² - 1)` (giving `(9 / 2) (N² - 1)` at `D = 10, N_F = 16`),
   and strict incompatibility with any real-expectation Hermitian state functional.
3. **Doubled Schwinger-Keldysh Virial Scaling Weight Lower Bound**:
   For arbitrary gluing fractions `f_B, f_Ψ ∈ [0, 1]`, the combined bosonic-fermionic scaling weight
   `W = ((2 - f_B) D + (1 - f_Ψ / 2) N_F) (N² - 1)` obeys `W ≥ (D + N_F / 2) (N² - 1) > 0`
   (specializing to `W ≥ 18 (N² - 1) > 0` at `D = 10, N_F = 16`), forcing `⟨S_B^+ - S_B^-⟩ ≠ 0`
   under any scale-invariant gluing kernel (since `S_F` is degree-0 invariant under
   `(A^±, Ψ^±) ↦ (λ A^±, λ^{-1/2} Ψ^±)`).
4. **Pure Fermionic Berezin Top-Form Dichotomy**:
   For homogeneous Grassmann degree `p ≤ 2 M_F`, either `p < 2 M_F` (yielding a strictly nonzero
   imaginary Ward ratio `-i (2 M_F - p) / 2`) or `p = 2 M_F` (top degree), where exterior
   multiplication by any positive-degree Grassmann element vanishes identically by nilpotency.
5. **Eigenbasis Diagonal Dropout, Double Commutator, and Single-Contour Response Symmetry**:
   For any diagonal matrix `A_0 = diag(α)` and any matrix `B`, `([A_0, B])_{kk} = 0`,
   `([A_0, [A_0, B]])_{kl} = (α_k - α_l)² B_{kl}`, the kinetic trace is independent of all diagonal
   entries `B_{kk}`, and any single-contour finite-sum covariance satisfies exact symmetry
   `Cov(O_b, O_a) = Cov(O_a, O_b)`.
-/

open scoped BigOperators Matrix
open Complex Matrix

namespace OSTQD_BGIND_IKKT_COSMO

/-! ### Part 1: Boost Faddeev-Popov Scaling Cancellation -/

/-- Exact Faddeev-Popov boost-gauge scaling degree cancellation `2(D - 1) + (-2(D - 1)) = 0`
    and exact matrix-determinant cancellation
    `det((λ^2) • M) * (λ^{2(D-1)})⁻¹ = det M` for arbitrary `D ≥ 2`, `λ > 0`, and any
    `(D - 1) × (D - 1)` Faddeev-Popov matrix `M` over `ℝ`. -/
theorem boost_fp_scaling_cancellation (D : ℕ) (hD : 2 ≤ D) (lam : ℝ) (hlam : 0 < lam)
    (M : Matrix (Fin (D - 1)) (Fin (D - 1)) ℝ) :
    ((2 * (D - 1) : ℕ) : ℤ) - ((2 * (D - 1) : ℕ) : ℤ) = 0 ∧
    Matrix.det ((lam ^ 2) • M) = lam ^ (2 * (D - 1)) * Matrix.det M ∧
    Matrix.det ((lam ^ 2) • M) * (lam ^ (2 * (D - 1)))⁻¹ = Matrix.det M := by
  have hpos : 0 < lam ^ (2 * (D - 1)) := pow_pos hlam _
  have hne : lam ^ (2 * (D - 1)) ≠ 0 := ne_of_gt hpos
  have _ := hD
  have hdet : Matrix.det ((lam ^ 2) • M) = lam ^ (2 * (D - 1)) * Matrix.det M := by
    rw [Matrix.det_smul, Fintype.card_fin, ← pow_mul]
  refine ⟨sub_self _, hdet, ?_⟩
  rw [hdet, mul_comm (lam ^ (2 * (D - 1))), mul_assoc, mul_inv_cancel₀ hne, mul_one]

/-- Exact `N = 2` boost-gauge Faddeev-Popov determinant scaling `Δ_FP(λ A) = λ^{2(D-1)} Δ_FP(A)`
    and quartic Lorentzian action scaling `S_L(λ A) = λ^4 S_L(A)` for `D ≥ 3`. -/
theorem n2_boost_gauge_homogeneity (D : ℕ) (hD : 3 ≤ D) (lam r0 s1 s2 : ℝ) :
    let fpDet (x0 y1 y2 : ℝ) : ℝ :=
      (2 : ℝ)⁻¹ ^ (D - 1) * (x0 ^ 2 + y1 ^ 2) * (x0 ^ 2 + y2 ^ 2) * x0 ^ (2 * (D - 3))
    let actionL (x0 y1 y2 : ℝ) : ℝ :=
      (1 / 4 : ℝ) * (x0 ^ 2 * (y1 ^ 2 + y2 ^ 2) - y1 ^ 2 * y2 ^ 2)
    fpDet (lam * r0) (lam * s1) (lam * s2) = lam ^ (2 * (D - 1)) * fpDet r0 s1 s2 ∧
    actionL (lam * r0) (lam * s1) (lam * s2) = lam ^ 4 * actionL r0 s1 s2 := by
  intro fpDet actionL
  have hexp : 2 * (D - 1) = 4 + 2 * (D - 3) := by omega
  constructor
  · dsimp only [fpDet]
    rw [mul_pow, hexp, pow_add]
    ring
  · dsimp only [actionL]
    ring

/-! ### Part 2: Single-Contour Lorentzian Schwinger-Dyson Scale Anomaly -/

/-- Exact single-contour Lorentzian action expectation forced by the radial Schwinger-Dyson
    Ward identity for `D` bosonic matrices, `N` colors (`SU(N)`), and `N_F` fermionic components. -/
noncomputable def lorentzianActionExpectation (D N NF : ℕ) : ℂ :=
  ((((D : ℝ) + (NF : ℝ) / 2) * ((N : ℝ) ^ 2 - 1) / 4 : ℝ) : ℂ) * Complex.I

/-- Radial Schwinger-Dyson Ward identity algebraic solver:
    if `(Δ + 4 i s) Z = 0` with `Z ≠ 0` and real weight `Δ > 0`, then `s = i (Δ / 4)`,
    so `s.re = 0` and `s.im = Δ / 4 > 0`. -/
theorem single_contour_ward_identity_solves_anomaly (Delta : ℝ) (hDelta : 0 < Delta)
    (s Z : ℂ) (hZ : Z ≠ 0) (hWard : ((Delta : ℂ) + 4 * Complex.I * s) * Z = 0) :
    s = ((Delta / 4 : ℝ) : ℂ) * Complex.I ∧ s.re = 0 ∧ s.im = Delta / 4 ∧ 0 < s.im := by
  have hfac : (Delta : ℂ) + 4 * Complex.I * s = 0 := (mul_eq_zero.mp hWard).resolve_right hZ
  have hs : s = ((Delta / 4 : ℝ) : ℂ) * Complex.I := by
    have h1 : 4 * Complex.I * s = -(Delta : ℂ) := eq_neg_of_add_eq_zero_right hfac
    have h4i : (4 * Complex.I : ℂ) ≠ 0 := by simp [Complex.I_ne_zero]
    have h2 : s = -(Delta : ℂ) / (4 * Complex.I) := eq_div_of_mul_eq h4i (by rw [mul_comm]; exact h1)
    rw [h2]
    apply Complex.ext <;> simp [div_eq_mul_inv]
  refine ⟨hs, ?_, ?_, ?_⟩
  · rw [hs]; simp
  · rw [hs]; simp
  · rw [hs]; simp; linarith

/-- Strict positivity of the imaginary part of the single-contour Lorentzian scale anomaly
    for all `D ≥ 1`, `N ≥ 2`, `N_F ≥ 0`, exact specialization `(9 / 2)(N² - 1)` at
    `D = 10, N_F = 16`, and strict incompatibility with any real-valued Hermitian expectation. -/
theorem single_contour_scale_anomaly_pos (D N NF : ℕ) (hD : 1 ≤ D) (hN : 2 ≤ N) :
    (lorentzianActionExpectation D N NF).re = 0 ∧
    (lorentzianActionExpectation D N NF).im =
      ((D : ℝ) + (NF : ℝ) / 2) * ((N : ℝ) ^ 2 - 1) / 4 ∧
    0 < (lorentzianActionExpectation D N NF).im ∧
    (lorentzianActionExpectation 10 N 16).im = (9 / 2 : ℝ) * ((N : ℝ) ^ 2 - 1) ∧
    (∀ r : ℝ, lorentzianActionExpectation D N NF ≠ (r : ℂ)) := by
  have hDr : (1 : ℝ) ≤ (D : ℝ) := by exact_mod_cast hD
  have hNr : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
  have hNFr : (0 : ℝ) ≤ (NF : ℝ) := Nat.cast_nonneg NF
  have hNsq : (0 : ℝ) < (N : ℝ) ^ 2 - 1 := by nlinarith
  have hDNF : (0 : ℝ) < (D : ℝ) + (NF : ℝ) / 2 := by linarith
  have hre : (lorentzianActionExpectation D N NF).re = 0 := by
    rw [lorentzianActionExpectation, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
        Complex.I_re, Complex.I_im]
    ring
  have him : (lorentzianActionExpectation D N NF).im =
      ((D : ℝ) + (NF : ℝ) / 2) * ((N : ℝ) ^ 2 - 1) / 4 := by
    rw [lorentzianActionExpectation, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
        Complex.I_re, Complex.I_im]
    ring
  have him_pos : 0 < (lorentzianActionExpectation D N NF).im := by
    rw [him]
    positivity
  refine ⟨hre, him, him_pos, ?_, ?_⟩
  · rw [lorentzianActionExpectation, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
        Complex.I_re, Complex.I_im]
    norm_num
    ring
  · intro r hr
    have hcontra : (lorentzianActionExpectation D N NF).im = 0 := by
      rw [hr]
      simp
    linarith

/-! ### Part 3: Doubled Schwinger-Keldysh Virial Scaling Weight Obstruction -/

/-- Combined bosonic-fermionic virial scaling weight for a doubled zero-dimensional
    Schwinger-Keldysh contour with gluing fractions `f_B, f_Ψ ∈ [0, 1]`. -/
noncomputable def skVirialWeight (D N NF : ℕ) (fB fPsi : ℝ) : ℝ :=
  ((2 - fB) * (D : ℝ) + (1 - fPsi / 2) * (NF : ℝ)) * ((N : ℝ) ^ 2 - 1)

/-- Strict positive lower bound on the doubled Schwinger-Keldysh virial scaling weight for
    all gluing fractions `f_B, f_Ψ ∈ [0, 1]`, specializing to `≥ 18 (N² - 1) > 0` at
    `D = 10, N_F = 16`, and forcing strict violation of closed-contour bosonic normalization
    `⟨S_B^+ - S_B^-⟩ = 0` under any scale-invariant gluing kernel (since `S_F` is degree-0
    invariant under `(A^±, Ψ^±) ↦ (λ A^±, λ^{-1/2} Ψ^±)`). -/
theorem doubled_sk_virial_weight_lower_bound (D N NF : ℕ) (hD : 1 ≤ D) (hN : 2 ≤ N)
    (fB fPsi : ℝ) (hfB0 : 0 ≤ fB) (hfB1 : fB ≤ 1) (hfP0 : 0 ≤ fPsi) (hfP1 : fPsi ≤ 1) :
    ((D : ℝ) + (NF : ℝ) / 2) * ((N : ℝ) ^ 2 - 1) ≤ skVirialWeight D N NF fB fPsi ∧
    0 < skVirialWeight D N NF fB fPsi ∧
    18 * ((N : ℝ) ^ 2 - 1) ≤ skVirialWeight 10 N 16 fB fPsi ∧
    (∀ (gB : ℝ) (dS : ℂ),
      4 * Complex.I * (gB : ℂ) * dS = -(skVirialWeight D N NF fB fPsi : ℂ) →
      gB ≠ 0 ∧ dS ≠ 0) := by
  have _ := hfB0
  have _ := hfP0
  have hDr : (1 : ℝ) ≤ (D : ℝ) := by exact_mod_cast hD
  have hNr : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
  have hNFr : (0 : ℝ) ≤ (NF : ℝ) := Nat.cast_nonneg NF
  have hNsq : (0 : ℝ) < (N : ℝ) ^ 2 - 1 := by nlinarith
  have h1 : (D : ℝ) + (NF : ℝ) / 2 ≤ (2 - fB) * (D : ℝ) + (1 - fPsi / 2) * (NF : ℝ) := by
    nlinarith
  have hlb : ((D : ℝ) + (NF : ℝ) / 2) * ((N : ℝ) ^ 2 - 1) ≤ skVirialWeight D N NF fB fPsi := by
    unfold skVirialWeight
    exact mul_le_mul_of_nonneg_right h1 (le_of_lt hNsq)
  have hpos : 0 < skVirialWeight D N NF fB fPsi := by
    have hbase : 0 < ((D : ℝ) + (NF : ℝ) / 2) * ((N : ℝ) ^ 2 - 1) := by nlinarith
    linarith
  have h10 : 18 * ((N : ℝ) ^ 2 - 1) ≤ skVirialWeight 10 N 16 fB fPsi := by
    unfold skVirialWeight
    have hcoef : (18 : ℝ) ≤ (2 - fB) * (10 : ℝ) + (1 - fPsi / 2) * (16 : ℝ) := by linarith
    have hcast : ((10 : ℕ) : ℝ) = 10 ∧ ((16 : ℕ) : ℝ) = 16 := by norm_num
    rw [hcast.1, hcast.2]
    exact mul_le_mul_of_nonneg_right hcoef (le_of_lt hNsq)
  refine ⟨hlb, hpos, h10, ?_⟩
  intro gB dS hdS
  have hW_ne : -(skVirialWeight D N NF fB fPsi : ℂ) ≠ 0 := by
    intro h0
    have hW0 : skVirialWeight D N NF fB fPsi = 0 :=
      Complex.ofReal_eq_zero.mp (neg_eq_zero.mp h0)
    linarith
  constructor
  · intro hg0
    apply hW_ne
    rw [← hdS, hg0]
    simp
  · intro hzero
    apply hW_ne
    rw [← hdS, hzero]
    simp

/-! ### Part 4: Pure Fermionic Berezin Top-Form Dichotomy -/

/-- Exact disjoint-union exterior multiplication on a Grassmann algebra over `m` generators
    indexed by `Finset (Fin m)` with arbitrary sign factor `sgn : Finset (Fin m) → Finset (Fin m) → ℂ`. -/
def grassmannProd {m : ℕ} (sgn : Finset (Fin m) → Finset (Fin m) → ℂ)
    (a b : Finset (Fin m) → ℂ) (u : Finset (Fin m)) : ℂ :=
  ∑ s : Finset (Fin m), ∑ t : Finset (Fin m),
    if s ∪ t = u ∧ Disjoint s t then sgn s t * a s * b t else 0

/-- Pure fermionic Berezin top-form dichotomy:
    1. For any `M_F ≥ 1` and homogeneous Grassmann gluing degree `p ≤ 2 M_F`, either
       `p < 2 M_F` (forcing the Berezin Ward ratio `-i (2 M_F - p) / 2` to be strictly nonzero
       with strictly negative imaginary part) or `p = 2 M_F` (top degree).
    2. For any top-degree Grassmann element `a` (`∀ s ≠ univ, a s = 0`) and any positive-degree
       Grassmann element `b` (`b ∅ = 0`), their Grassmann product `grassmannProd sgn a b`
       vanishes identically on every basis component `u` (nilpotency kills all fermion dynamics). -/
theorem berezin_top_form_dichotomy (MF p : ℕ) (hMF : 1 ≤ MF) (hp : p ≤ 2 * MF) :
    ((p < 2 * MF ∧
      let ratio : ℂ := -(((2 * MF - p : ℝ) / 2 : ℝ) : ℂ) * Complex.I
      ratio ≠ 0 ∧ ratio.im < 0) ∨ p = 2 * MF) ∧
    (∀ (sgn : Finset (Fin (2 * MF)) → Finset (Fin (2 * MF)) → ℂ)
       (a b : Finset (Fin (2 * MF)) → ℂ),
       (∀ s : Finset (Fin (2 * MF)), s ≠ Finset.univ → a s = 0) →
       b ∅ = 0 →
       ∀ u : Finset (Fin (2 * MF)), grassmannProd sgn a b u = 0) := by
  have _ := hMF
  constructor
  · rcases lt_or_eq_of_le hp with hlt | heq
    · left
      refine ⟨hlt, ?_, ?_⟩
      · intro hzero
        have him : (-(((2 * MF - p : ℝ) / 2 : ℝ) : ℂ) * Complex.I).im = 0 := by
          rw [hzero]; simp
        simp at him
        have hlt_r : (p : ℝ) < (2 * MF : ℝ) := by exact_mod_cast hlt
        linarith
      · simp
        have hlt_r : (p : ℝ) < (2 * MF : ℝ) := by exact_mod_cast hlt
        linarith
    · right
      exact heq
  · intro sgn a b ha hb u
    unfold grassmannProd
    refine Finset.sum_eq_zero fun s _ => Finset.sum_eq_zero fun t _ => ?_
    split_ifs with hst
    · by_cases hs : s = Finset.univ
      · subst hs
        have ht : t = ∅ := by
          rw [Finset.disjoint_iff_inter_eq_empty, Finset.univ_inter] at hst
          exact hst.2
        rw [ht, hb, mul_zero]
      · rw [ha s hs, mul_zero, zero_mul]
    · rfl

/-! ### Part 5: Eigenbasis Diagonal Dropout, Double Commutator, and Response Symmetry -/

/-- Exact eigenbasis commutator formula `([diag(α), B])_{kl} = (α_k - α_l) B_{kl}`,
    exact diagonal dropout `([diag(α), B])_{kk} = 0`, and exact double-commutator entry
    `([diag(α), [diag(α), B]])_{kl} = (α_k - α_l)² B_{kl}` for any finite matrix `B`. -/
theorem knt_diagonal_commutator_dropout {ι : Type*} [Fintype ι] [DecidableEq ι]
    (α : ι → ℂ) (B : Matrix ι ι ℂ) :
    let A0 : Matrix ι ι ℂ := Matrix.diagonal α
    let C1 : Matrix ι ι ℂ := A0 * B - B * A0
    let C2 : Matrix ι ι ℂ := A0 * C1 - C1 * A0
    (∀ k l, C1 k l = (α k - α l) * B k l) ∧
    (∀ k, C1 k k = 0) ∧
    (∀ k l, C2 k l = (α k - α l) ^ 2 * B k l) ∧
    (Matrix.trace (C1 * C1ᴴ) =
      ∑ k : ι, ∑ l : ι, (α k - α l) * star (α k - α l) * (B k l * star (B k l))) := by
  intro A0 C1 C2
  have hC1 : ∀ k l, C1 k l = (α k - α l) * B k l := by
    intro k l
    simp only [C1, A0, Matrix.sub_apply, Matrix.diagonal_mul, Matrix.mul_diagonal]
    ring
  have hdiag : ∀ k, C1 k k = 0 := by
    intro k
    rw [hC1 k k, sub_self, zero_mul]
  have hC2 : ∀ k l, C2 k l = (α k - α l) ^ 2 * B k l := by
    intro k l
    simp only [C2, A0, Matrix.sub_apply, Matrix.diagonal_mul, Matrix.mul_diagonal]
    rw [hC1 k l]
    ring
  refine ⟨hC1, hdiag, hC2, ?_⟩
  rw [Matrix.trace]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Matrix.diag_apply, Matrix.mul_apply]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [Matrix.conjTranspose_apply, hC1 k l, star_mul']
  ring

/-- Single-contour finite-sum covariance response symmetry:
    for any weight function `w : Ω → ℂ` and scalar observables `O_a, O_b : Ω → ℂ`,
    the single-contour covariance `Cov_w(O_b, O_a)` is identically symmetric (`χ_{ba} = χ_{ab}`),
    admitting zero retarded causal arrow without contour doubling. -/
theorem single_contour_symmetric_response {Ω : Type*} [Fintype Ω]
    (w : Ω → ℂ) (O : ℕ → Ω → ℂ) (a b : ℕ) :
    let cov (i j : ℕ) : ℂ :=
      (∑ x : Ω, w x * O i x * O j x) - (∑ x : Ω, w x * O i x) * (∑ x : Ω, w x * O j x)
    cov b a = cov a b := by
  intro cov
  dsimp only [cov]
  have h1 : (∑ x : Ω, w x * O b x * O a x) = ∑ x : Ω, w x * O a x * O b x := by
    refine Finset.sum_congr rfl fun x _ => by ring
  rw [h1, mul_comm (∑ x : Ω, w x * O b x)]

end OSTQD_BGIND_IKKT_COSMO
