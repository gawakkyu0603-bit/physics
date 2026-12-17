import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Topology.MetricSpace.Cauchy
import Mathlib.Tactic

/-!
# OSTQD_P12.KMSPassivityDiscreteKruskal

Machine-checked operator-algebraic and analytic cores for abstract C*-algebra GNS
Hermitian Cauchy-Schwarz kernels, Hilbert-space Cayley isometries, KMS Pusz-Woronowicz
global passivity and modular identities, and exact real discrete Kruskal Green's identities.
-/

namespace OSTQD_P12.KMSPassivityDiscreteKruskal

open scoped BigOperators Matrix ComplexOrder InnerProductSpace
open Complex Matrix

/-! ============================================================================
    SECTION (a): INFINITE-DIMENSIONAL C*-ALGEBRA / GNS KERNEL & CAYLEY ISOMETRY
    ============================================================================ -/

/-- Unital positive linear functional (state) on an arbitrary complex `*-algebra` `A`
    (no finite-dimensionality assumption). -/
structure CStarState (A : Type*) [Ring A] [StarRing A] [Algebra ℂ A] where
  toLinearMap : A →ₗ[ℂ] ℂ
  map_one : toLinearMap 1 = 1
  pos_re : ∀ a : A, 0 ≤ (toLinearMap (star a * a)).re
  pos_im : ∀ a : A, (toLinearMap (star a * a)).im = 0

private instance {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] :
    CoeFun (CStarState A) (fun _ => A → ℂ) :=
  ⟨fun φ => φ.toLinearMap⟩

/-- Infinite-dimensional abstract C*-algebra GNS sesquilinear kernel and null left ideal.
    For EVERY complex unital `*-algebra` `A` and EVERY `CStarState A` `φ`:
    1. **Sesquilinear Hermiticity** via 4-term complex polarization:
       `φ(star b * a) = star (φ(star a * b))`.
    2. **GNS Cauchy-Schwarz inequality**:
       `Complex.normSq (φ(star a * b)) ≤ (φ(star a * a)).re * (φ(star b * b)).re`.
    3. **GNS Null Left-Ideal Theorem**: if `φ(star a * a) = 0`, then for EVERY `b : A`,
       `φ(star b * a) = 0` AND `φ(star (b * a) * (b * a)) = 0` (so the left-multiplication
       GNS representation descends cleanly to the quotient `A / N_φ`). -/
theorem cstar_gns_hermitian_cauchy_schwarz_and_left_ideal
    {A : Type*} [Ring A] [StarRing A] [Algebra ℂ A] [StarModule ℂ A]
    (φ : CStarState A) :
    (∀ a b : A, φ (star b * a) = star (φ (star a * b))) ∧
    (∀ a b : A, Complex.normSq (φ (star a * b)) ≤
      (φ (star a * a)).re * (φ (star b * b)).re) ∧
    (∀ a : A, φ (star a * a) = 0 →
      ∀ b : A, φ (star b * a) = 0 ∧ φ (star (b * a) * (b * a)) = 0) := by
  have hlin_add : ∀ x y : A, φ (x + y) = φ x + φ y := fun x y => φ.toLinearMap.map_add x y
  have hlin_smul : ∀ (c : ℂ) (x : A), φ (c • x) = c * φ x := fun c x => φ.toLinearMap.map_smul c x
  -- Step 1: Complex polarization for Hermiticity `φ(b* a) = star(φ(a* b))`
  have hherm : ∀ a b : A, φ (star b * a) = star (φ (star a * b)) := by
    intro a b
    have h1 : (φ (star (a + b) * (a + b))).im = 0 := φ.pos_im (a + b)
    have h2 : (φ (star (a + Complex.I • b) * (a + Complex.I • b))).im = 0 :=
      φ.pos_im (a + Complex.I • b)
    have hexp1 : star (a + b) * (a + b) =
        star a * a + star a * b + star b * a + star b * b := by
      rw [star_add, add_mul, mul_add, mul_add]; abel
    have hexp2 : star (a + Complex.I • b) * (a + Complex.I • b) =
        star a * a + Complex.I • (star a * b) + (-Complex.I) • (star b * a) + star b * b := by
      rw [star_add, star_smul, Complex.star_def, Complex.conj_I, add_mul, mul_add, mul_add,
        mul_smul_comm, smul_mul_assoc, smul_mul_assoc, mul_smul_comm, smul_smul]
      have hI : (-Complex.I) * Complex.I = 1 := by
        rw [neg_mul, Complex.I_mul_I, neg_neg]
      rw [hI, one_smul]
      abel
    rw [hexp1, hlin_add, hlin_add, hlin_add] at h1
    rw [hexp2, hlin_add, hlin_add, hlin_add, hlin_smul, hlin_smul] at h2
    simp only [Complex.add_im, φ.pos_im a, φ.pos_im b, zero_add, add_zero,
      Complex.mul_im, Complex.I_re, Complex.I_im, Complex.neg_re, Complex.neg_im,
      zero_mul, one_mul, neg_zero, neg_one_mul] at h1 h2
    apply Complex.ext
    · simp only [Complex.star_def, Complex.conj_re]; linarith
    · simp only [Complex.star_def, Complex.conj_im]; linarith
  -- Step 2: GNS Cauchy-Schwarz via rotated real-t quadratic nonnegativity
  have hcs : ∀ a b : A,
      Complex.normSq (φ (star a * b)) ≤ (φ (star a * a)).re * (φ (star b * b)).re := by
    intro a b
    set u : ℂ := φ (star a * b)
    set aa : ℝ := (φ (star a * a)).re
    set bb : ℝ := (φ (star b * b)).re
    have haa : 0 ≤ aa := φ.pos_re a
    have hbb : 0 ≤ bb := φ.pos_re b
    have hquad : ∀ t : ℝ, 0 ≤ t ^ 2 * Complex.normSq u * aa +
        2 * t * Complex.normSq u + bb := by
      intro t
      let x : A := ((t : ℂ) * u) • a + b
      have hpos : 0 ≤ (φ (star x * x)).re := φ.pos_re x
      have hexp : star x * x =
          (star ((t : ℂ) * u) * ((t : ℂ) * u)) • (star a * a) +
          star ((t : ℂ) * u) • (star a * b) +
          ((t : ℂ) * u) • (star b * a) +
          star b * b := by
        dsimp only [x]
        rw [star_add, star_smul, add_mul, mul_add, mul_add,
          smul_mul_assoc, mul_smul_comm, smul_smul, smul_mul_assoc, mul_smul_comm]
        abel
      rw [hexp, hlin_add, hlin_add, hlin_add, hlin_smul, hlin_smul, hlin_smul, hherm a b] at hpos
      have hre1 : (star ((t : ℂ) * u) * ((t : ℂ) * u) * φ (star a * a)).re =
          t ^ 2 * Complex.normSq u * aa := by
        have hns : star ((t : ℂ) * u) * ((t : ℂ) * u) =
            ((t ^ 2 * Complex.normSq u : ℝ) : ℂ) := by
          rw [star_mul, Complex.star_def, Complex.conj_ofReal]
          have h1 : (starRingEnd ℂ u) * u = ((Complex.normSq u : ℝ) : ℂ) := by
            rw [mul_comm, Complex.mul_conj]
          push_cast
          calc (starRingEnd ℂ u) * (t : ℂ) * ((t : ℂ) * u)
              = (t : ℂ) ^ 2 * ((starRingEnd ℂ u) * u) := by ring
            _ = (t : ℂ) ^ 2 * ((Complex.normSq u : ℝ) : ℂ) := by rw [h1]
        rw [hns, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
      have hre2 : (star ((t : ℂ) * u) * u).re = t * Complex.normSq u := by
        have h1 : star ((t : ℂ) * u) * u = ((t * Complex.normSq u : ℝ) : ℂ) := by
          rw [star_mul, Complex.star_def, Complex.conj_ofReal]
          have h2 : (starRingEnd ℂ u) * u = ((Complex.normSq u : ℝ) : ℂ) := by
            rw [mul_comm, Complex.mul_conj]
          push_cast
          calc (starRingEnd ℂ u) * (t : ℂ) * u
              = (t : ℂ) * ((starRingEnd ℂ u) * u) := by ring
            _ = (t : ℂ) * ((Complex.normSq u : ℝ) : ℂ) := by rw [h2]
        rw [h1, Complex.ofReal_re]
      have hre3 : (((t : ℂ) * u) * star u).re = t * Complex.normSq u := by
        have h1 : ((t : ℂ) * u) * star u = ((t * Complex.normSq u : ℝ) : ℂ) := by
          rw [Complex.star_def, mul_assoc, Complex.mul_conj]
          push_cast; rfl
        rw [h1, Complex.ofReal_re]
      simp only [Complex.add_re] at hpos
      change 0 ≤ (star ((t : ℂ) * u) * ((t : ℂ) * u) * φ (star a * a)).re +
        (star ((t : ℂ) * u) * u).re + ((t : ℂ) * u * star u).re + bb at hpos
      rw [hre1, hre2, hre3] at hpos
      linarith
    by_cases hu0 : Complex.normSq u = 0
    · rw [hu0]; exact mul_nonneg haa hbb
    · have hu_pos : 0 < Complex.normSq u :=
        lt_of_le_of_ne (Complex.normSq_nonneg u) (Ne.symm hu0)
      by_cases haa0 : aa = 0
      · have hlin : ∀ t : ℝ, 0 ≤ 2 * t * Complex.normSq u + bb := by
          intro t; have := hquad t; rw [haa0] at this; linarith
        have hbad := hlin (-(bb + 1) / (2 * Complex.normSq u))
        have hcancel :
            2 * (-(bb + 1) / (2 * Complex.normSq u)) * Complex.normSq u = -(bb + 1) := by
          field_simp [ne_of_gt hu_pos]
        rw [hcancel] at hbad
        linarith
      · have haa_pos : 0 < aa := lt_of_le_of_ne haa (Ne.symm haa0)
        have hmin := hquad (-1 / aa)
        have hsimp :
            (-1 / aa) ^ 2 * Complex.normSq u * aa + 2 * (-1 / aa) * Complex.normSq u =
            -Complex.normSq u / aa := by
          field_simp [ne_of_gt haa_pos]; ring
        rw [hsimp] at hmin
        have hdiv : Complex.normSq u / aa ≤ bb := by rw [neg_div] at hmin; linarith
        rw [mul_comm]
        exact (div_le_iff₀ haa_pos).mp hdiv
  -- Step 3: Left-ideal closure of GNS null space `N_φ`
  refine ⟨hherm, hcs, ?_⟩
  intro a ha0 b
  have haa0 : (φ (star a * a)).re = 0 := by rw [ha0, Complex.zero_re]
  have hba0 : φ (star b * a) = 0 := by
    have h1 := hcs a b
    rw [haa0, zero_mul] at h1
    have hns0 : Complex.normSq (φ (star a * b)) = 0 :=
      le_antisymm h1 (Complex.normSq_nonneg _)
    have hab0 : φ (star a * b) = 0 := Complex.normSq_eq_zero.mp hns0
    rw [hherm a b, hab0, star_zero]
  refine ⟨hba0, ?_⟩
  have hstar_ba : star (b * a) * (b * a) = star ((star b * b) * a) * a := by
    rw [star_mul, star_mul, star_mul, star_star, mul_assoc, mul_assoc, mul_assoc]
  have hba_eq : φ (star (b * a) * (b * a)) = φ (star (star b * b * a) * a) := by
    rw [hstar_ba]
  have hnull : φ (star (star b * b * a) * a) = 0 := by
    have h1 := hcs a (star b * b * a)
    rw [haa0, zero_mul] at h1
    have hns0 : Complex.normSq (φ (star a * (star b * b * a))) = 0 :=
      le_antisymm h1 (Complex.normSq_nonneg _)
    have hzero := Complex.normSq_eq_zero.mp hns0
    rw [hherm a (star b * b * a), hzero, star_zero]
  rw [hba_eq, hnull]

/-- Vector state `T ↦ ⟪Ω, T Ω⟫_ℂ` on `B(H) = H →L[ℂ] H` for an ARBITRARY (possibly infinite-
    dimensional!) complex Hilbert space `H` and unit vector `Ω : H`. -/
noncomputable def hilbertVectorState
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (Ω : H) (hΩ : ‖Ω‖ = 1) : CStarState (H →L[ℂ] H) where
  toLinearMap :=
    { toFun := fun T => ⟪Ω, T Ω⟫_ℂ
      map_add' := fun T S => by simp [inner_add_right]
      map_smul' := fun c T => by simp [inner_smul_right] }
  map_one := by
    simp [inner_self_eq_norm_sq_to_K, hΩ]
  pos_re := fun T => by
    change 0 ≤ (⟪Ω, (ContinuousLinearMap.adjoint T ∘L T) Ω⟫_ℂ).re
    rw [ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_right,
      inner_self_eq_norm_sq_to_K]
    norm_cast
    exact sq_nonneg _
  pos_im := fun T => by
    change (⟪Ω, (ContinuousLinearMap.adjoint T ∘L T) Ω⟫_ℂ).im = 0
    rw [ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_right,
      inner_self_eq_norm_sq_to_K, ← map_pow]
    exact Complex.ofReal_im _

/-- Infinite-dimensional Hilbert operator C*-identity and Cayley transform
    isometry (using real Mathlib4 `ContinuousLinearMap.adjoint` on arbitrary `H`).
    For ANY complete complex Hilbert space `H`, unit vector `Ω`, bounded operator `T : H →L[ℂ] H`,
    bounded self-adjoint operator `A : H →L[ℂ] H` (`adjoint A = A`), and `y > 0`:
    1. Vector-state GNS norm equals `‖T Ω‖²` and `B(H)` obeys the C*-norm identity
       `‖adjoint T ∘L T‖ = ‖T‖ * ‖T‖`.
    2. Exact Hilbert-space Pythagoras resolvent coercivity:
       `‖(A + iy I) x‖² = ‖A x‖² + y² ‖x‖² = ‖(A - iy I) x‖²` and `y * ‖x‖ ≤ ‖(A + iy I) x‖`.
    3. Given any bounded right inverse `R : H →L[ℂ] H` (`(A + iy I) ∘L R = 1`), `‖R‖ ≤ y⁻¹` and
       the Cayley transform `U = (A - iy I) ∘L R` is an exact Hilbert-space isometry (`Isometry U`).
       Trust boundary: existence/surjectivity of `R` from self-adjointness of `A` on infinite-dim
       `H` is accepted as an input hypothesis (not proved in this file). -/
theorem hilbert_vector_state_cstar_and_cayley_isometry
    {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℂ H] [CompleteSpace H]
    (Ω : H) (hΩ : ‖Ω‖ = 1) (T : H →L[ℂ] H)
    (A : H →L[ℂ] H) (hA : ContinuousLinearMap.adjoint A = A) (y : ℝ) (hy : 0 < y) :
    ((hilbertVectorState Ω hΩ (ContinuousLinearMap.adjoint T ∘L T)).re = ‖T Ω‖ ^ 2 ∧
      ‖ContinuousLinearMap.adjoint T ∘L T‖ = ‖T‖ * ‖T‖) ∧
    (∀ x : H,
      ‖(A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖ ^ 2 = ‖A x‖ ^ 2 + y ^ 2 * ‖x‖ ^ 2 ∧
      ‖(A - (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖ ^ 2 = ‖A x‖ ^ 2 + y ^ 2 * ‖x‖ ^ 2 ∧
      y * ‖x‖ ≤ ‖(A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖) ∧
    (∀ R : H →L[ℂ] H,
      (A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) ∘L R = 1 →
      ‖R‖ ≤ y⁻¹ ∧
      Isometry ((A - (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) ∘L R)) := by
  have hinner_real : ∀ x : H, (⟪A x, x⟫_ℂ).im = 0 := by
    intro x
    have h1 : ⟪A x, x⟫_ℂ = ⟪x, A x⟫_ℂ := by
      conv_lhs => rw [← hA]
      exact ContinuousLinearMap.adjoint_inner_left A x x
    have h2 := congr_arg Complex.im h1
    have hsym := inner_im_symm (𝕜 := ℂ) (A x) x
    simp only [RCLike.im_to_complex] at hsym
    linarith
  have hpyth_plus : ∀ x : H,
      ‖(A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖ ^ 2 = ‖A x‖ ^ 2 + y ^ 2 * ‖x‖ ^ 2 := by
    intro x
    have h1 : (A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x = A x + (Complex.I * (y : ℂ)) • x := by
      simp
    rw [h1, @norm_add_sq ℂ]
    have hcross : (⟪A x, (Complex.I * (y : ℂ)) • x⟫_ℂ).re = 0 := by
      rw [inner_smul_right, Complex.mul_re, Complex.mul_re, Complex.mul_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im, hinner_real x]
      ring
    have hnorm_iy : ‖(Complex.I * (y : ℂ)) • x‖ ^ 2 = y ^ 2 * ‖x‖ ^ 2 := by
      rw [norm_smul, norm_mul, Complex.norm_I, one_mul, Complex.norm_real,
        Real.norm_eq_abs, abs_of_pos hy, mul_pow]
    rw [RCLike.re_to_complex, hcross, hnorm_iy]
    ring
  have hpyth_minus : ∀ x : H,
      ‖(A - (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖ ^ 2 = ‖A x‖ ^ 2 + y ^ 2 * ‖x‖ ^ 2 := by
    intro x
    have h1 : (A - (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x = A x - (Complex.I * (y : ℂ)) • x := by
      simp
    rw [h1, @norm_sub_sq ℂ]
    have hcross : (⟪A x, (Complex.I * (y : ℂ)) • x⟫_ℂ).re = 0 := by
      rw [inner_smul_right, Complex.mul_re, Complex.mul_re, Complex.mul_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im, hinner_real x]
      ring
    have hnorm_iy : ‖(Complex.I * (y : ℂ)) • x‖ ^ 2 = y ^ 2 * ‖x‖ ^ 2 := by
      rw [norm_smul, norm_mul, Complex.norm_I, one_mul, Complex.norm_real,
        Real.norm_eq_abs, abs_of_pos hy, mul_pow]
    rw [RCLike.re_to_complex, hcross, hnorm_iy]
    ring
  have hcoerc : ∀ x : H, y * ‖x‖ ≤ ‖(A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖ := by
    intro x
    have hsq : (y * ‖x‖) ^ 2 ≤ ‖(A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) x‖ ^ 2 := by
      rw [hpyth_plus x, mul_pow]
      linarith [sq_nonneg ‖A x‖]
    exact nonneg_le_nonneg_of_sq_le_sq (norm_nonneg _) (by simpa [sq] using hsq)
  refine ⟨⟨?_, ContinuousLinearMap.norm_adjoint_comp_self T⟩, fun x => ⟨hpyth_plus x, hpyth_minus x, hcoerc x⟩, ?_⟩
  · change (⟪Ω, (ContinuousLinearMap.adjoint T ∘L T) Ω⟫_ℂ).re = ‖T Ω‖ ^ 2
    rw [ContinuousLinearMap.comp_apply, ContinuousLinearMap.adjoint_inner_right,
      inner_self_eq_norm_sq_to_K]
    norm_cast
  · intro R hR
    have hRx : ∀ x : H, (A + (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) (R x) = x := by
      intro x
      have := congr_arg (fun L : H →L[ℂ] H => L x) hR
      simpa using this
    refine ⟨?_, ?_⟩
    · refine ContinuousLinearMap.opNorm_le_bound R (inv_nonneg.mpr (le_of_lt hy)) fun x => ?_
      have hc := hcoerc (R x)
      rw [hRx x] at hc
      have hmul : ‖R x‖ ≤ y⁻¹ * ‖x‖ := by
        rw [inv_mul_eq_div]
        exact (le_div_iff₀' hy).mpr hc
      exact hmul
    · rw [AddMonoidHomClass.isometry_iff_norm]
      intro x
      have hsq : ‖((A - (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) ∘L R) x‖ ^ 2 = ‖x‖ ^ 2 := by
        rw [ContinuousLinearMap.comp_apply, hpyth_minus (R x), ← hpyth_plus (R x), hRx x]
      have hnonneg1 : 0 ≤ ‖((A - (Complex.I * (y : ℂ)) • (1 : H →L[ℂ] H)) ∘L R) x‖ := norm_nonneg _
      have hnonneg2 : 0 ≤ ‖x‖ := norm_nonneg _
      nlinarith

/-- Spectral-theorem Gibbs operator `exp(-β H) = U diag(exp(-β E_i)) Uᴴ` for Hermitian `H`. -/
noncomputable def matGibbs {n : ℕ} (H : Matrix (Fin n) (Fin n) ℂ) (hH : H.IsHermitian) (β : ℝ) :
    Matrix (Fin n) (Fin n) ℂ :=
  Unitary.conjStarAlgAut ℂ _ hH.eigenvectorUnitary
    (Matrix.diagonal fun i => (Real.exp (-β * hH.eigenvalues i) : ℂ))

private lemma trace_conj_diagonal_mul_conj_diagonal {n : ℕ}
    (U V : unitaryGroup (Fin n) ℂ) (a b : Fin n → ℝ) :
    (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (a i : ℂ)) *
     Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun j => (b j : ℂ))).trace.re =
    ∑ i : Fin n, ∑ j : Fin n,
      Complex.normSq (((star (U : Matrix (Fin n) (Fin n) ℂ) * (V : Matrix (Fin n) (Fin n) ℂ)) i j)) *
        (a i * b j) := by
  let Um : Matrix (Fin n) (Fin n) ℂ := U
  let Vm : Matrix (Fin n) (Fin n) ℂ := V
  let W : Matrix (Fin n) (Fin n) ℂ := Umᴴ * Vm
  have hcyc :
      (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (a i : ℂ)) *
       Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun j => (b j : ℂ))).trace =
      (Matrix.diagonal (fun i => (a i : ℂ)) * W * Matrix.diagonal (fun j => (b j : ℂ)) * Wᴴ).trace := by
    simp only [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
    have h1 :
        Um * Matrix.diagonal (fun i => (a i : ℂ)) * Umᴴ * (Vm * Matrix.diagonal (fun j => (b j : ℂ)) * Vmᴴ) =
        Um * (Matrix.diagonal (fun i => (a i : ℂ)) * W * Matrix.diagonal (fun j => (b j : ℂ)) * Vmᴴ) := by
      dsimp only [W]; simp only [Matrix.mul_assoc]
    rw [h1, Matrix.trace_mul_comm]
    have h2 :
        Matrix.diagonal (fun i => (a i : ℂ)) * W * Matrix.diagonal (fun j => (b j : ℂ)) * Vmᴴ * Um =
        Matrix.diagonal (fun i => (a i : ℂ)) * W * Matrix.diagonal (fun j => (b j : ℂ)) * Wᴴ := by
      dsimp only [W]
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
      simp only [Matrix.mul_assoc]
    rw [h2]
  rw [hcyc]
  have hent : ∀ i j : Fin n,
      (Matrix.diagonal (fun r => (a r : ℂ)) * W * Matrix.diagonal (fun s => (b s : ℂ))) i j =
      (a i : ℂ) * W i j * (b j : ℂ) := by
    intro i j
    rw [Matrix.mul_diagonal, Matrix.diagonal_mul]
  rw [Matrix.trace, Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Matrix.diag_apply, Matrix.mul_apply, Complex.re_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [hent i j, Matrix.conjTranspose_apply]
  have heq : (a i : ℂ) * W i j * (b j : ℂ) * star (W i j) =
      ((Complex.normSq (W i j) * (a i * b j) : ℝ) : ℂ) := by
    push_cast
    have hmul : W i j * star (W i j) = ((Complex.normSq (W i j) : ℝ) : ℂ) := by
      rw [Complex.star_def, Complex.mul_conj]
    calc (a i : ℂ) * W i j * (b j : ℂ) * star (W i j)
        = (W i j * star (W i j)) * ((a i : ℂ) * (b j : ℂ)) := by ring
      _ = ((Complex.normSq (W i j) : ℝ) : ℂ) * ((a i : ℂ) * (b j : ℂ)) := by rw [hmul]
  rw [heq, Complex.ofReal_re]
  rfl

private lemma unitary_doubly_stochastic_rows {n : ℕ} (U V : unitaryGroup (Fin n) ℂ) :
    (∀ i : Fin n, ∑ j : Fin n,
      Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * (V : Matrix (Fin n) (Fin n) ℂ)) i j) = 1) ∧
    (∀ j : Fin n, ∑ i : Fin n,
      Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * (V : Matrix (Fin n) (Fin n) ℂ)) i j) = 1) := by
  let W : Matrix (Fin n) (Fin n) ℂ := star (U : Matrix (Fin n) (Fin n) ℂ) * (V : Matrix (Fin n) (Fin n) ℂ)
  have hWW : W * Wᴴ = 1 := by
    dsimp only [W]
    rw [Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_conjTranspose]
    have hV : (V : Matrix (Fin n) (Fin n) ℂ) * (V : Matrix (Fin n) (Fin n) ℂ)ᴴ = 1 :=
      Unitary.coe_mul_star_self V
    have hU : (U : Matrix (Fin n) (Fin n) ℂ)ᴴ * (U : Matrix (Fin n) (Fin n) ℂ) = 1 :=
      Unitary.coe_star_mul_self U
    calc (U : Matrix (Fin n) (Fin n) ℂ)ᴴ * (V : Matrix (Fin n) (Fin n) ℂ) *
            ((V : Matrix (Fin n) (Fin n) ℂ)ᴴ * (U : Matrix (Fin n) (Fin n) ℂ))
        = (U : Matrix (Fin n) (Fin n) ℂ)ᴴ *
            ((V : Matrix (Fin n) (Fin n) ℂ) * (V : Matrix (Fin n) (Fin n) ℂ)ᴴ) *
            (U : Matrix (Fin n) (Fin n) ℂ) := by simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hV, Matrix.mul_one, hU]
  have hWhW : Wᴴ * W = 1 := by
    dsimp only [W]
    rw [Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_conjTranspose]
    have hU : (U : Matrix (Fin n) (Fin n) ℂ) * (U : Matrix (Fin n) (Fin n) ℂ)ᴴ = 1 :=
      Unitary.coe_mul_star_self U
    have hV : (V : Matrix (Fin n) (Fin n) ℂ)ᴴ * (V : Matrix (Fin n) (Fin n) ℂ) = 1 :=
      Unitary.coe_star_mul_self V
    calc (V : Matrix (Fin n) (Fin n) ℂ)ᴴ * (U : Matrix (Fin n) (Fin n) ℂ) *
            ((U : Matrix (Fin n) (Fin n) ℂ)ᴴ * (V : Matrix (Fin n) (Fin n) ℂ))
        = (V : Matrix (Fin n) (Fin n) ℂ)ᴴ *
            ((U : Matrix (Fin n) (Fin n) ℂ) * (U : Matrix (Fin n) (Fin n) ℂ)ᴴ) *
            (V : Matrix (Fin n) (Fin n) ℂ) := by simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hU, Matrix.mul_one, hV]
  constructor
  · intro i
    have h := congr_arg Complex.re (congr_fun (congr_fun hWW i) i)
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq,
      Complex.one_re, Complex.re_sum] at h
    rw [← h]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Complex.star_def, Complex.mul_conj, Complex.ofReal_re]
  · intro j
    have h := congr_arg Complex.re (congr_fun (congr_fun hWhW j) j)
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq,
      Complex.one_re, Complex.re_sum] at h
    rw [← h]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Complex.star_def, mul_comm, Complex.mul_conj, Complex.ofReal_re]

/-- **Finite-Dimensional KMS Modular Identity and Pusz-Woronowicz
    Global Nonlinear + Infinitesimal Double-Commutator Passivity Theorem**.
    For EVERY Hermitian `H : Matrix (Fin n) (Fin n) ℂ` and `β > 0`, letting `ρ = exp(-β H)` and
    `ρInv = exp(β H)`:
    1. `ρ.PosDef`, `ρ * ρInv = 1`, `ρInv * ρ = 1`, and exact KMS modular identity
       `Tr(ρ A B) = Tr(ρ B (ρ A ρ⁻¹))` for ALL `A, B`.
    2. **Global Nonlinear Pusz-Woronowicz Passivity**: for EVERY unitary `V` (`Vᴴ V = 1 ∧ V Vᴴ = 1`),
       `Re Tr(ρ H) ≤ Re Tr((V ρ Vᴴ) H)` (zero work extractable by ANY unitary kick!).
    3. **Infinitesimal KMS Passivity**: for EVERY operator `A`,
       `0 ≤ Re Tr(ρ (Aᴴ [H, A] + A [H, Aᴴ]))`, and for EVERY Hermitian `B`,
       `0 ≤ Re Tr(ρ B [H, B])`. -/
theorem kms_pusz_woronowicz_passivity_and_modular_identity {n : ℕ}
    (H : Matrix (Fin n) (Fin n) ℂ) (hH : H.IsHermitian) (β : ℝ) (hβ : 0 < β) :
    let ρ : Matrix (Fin n) (Fin n) ℂ := matGibbs H hH β
    let ρInv : Matrix (Fin n) (Fin n) ℂ := matGibbs H hH (-β)
    (ρ.PosDef ∧ ρ * ρInv = 1 ∧ ρInv * ρ = 1) ∧
    (∀ A B : Matrix (Fin n) (Fin n) ℂ, (ρ * A * B).trace = (ρ * B * (ρ * A * ρInv)).trace) ∧
    (∀ V : unitaryGroup (Fin n) ℂ,
      (ρ * H).trace.re ≤ ((V : Matrix (Fin n) (Fin n) ℂ) * ρ * star (V : Matrix (Fin n) (Fin n) ℂ) * H).trace.re) ∧
    (∀ A : Matrix (Fin n) (Fin n) ℂ,
      0 ≤ (ρ * (Aᴴ * (H * A - A * H) + A * (H * Aᴴ - Aᴴ * H))).trace.re) ∧
    (∀ B : Matrix (Fin n) (Fin n) ℂ, B.IsHermitian →
      0 ≤ (ρ * B * (H * B - B * H)).trace.re) := by
  intro ρ ρInv
  let U := hH.eigenvectorUnitary
  let E : Fin n → ℝ := hH.eigenvalues
  have hH_spec : H = Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (E i : ℂ)) :=
    hH.spectral_theorem
  have hUU : (U : Matrix (Fin n) (Fin n) ℂ) * star (U : Matrix (Fin n) (Fin n) ℂ) = 1 := by
    simp
  have hUstarU : star (U : Matrix (Fin n) (Fin n) ℂ) * (U : Matrix (Fin n) (Fin n) ℂ) = 1 := by
    simp
  have hρ_inv : ρ * ρInv = 1 := by
    dsimp only [ρ, ρInv, matGibbs]
    rw [← map_mul, Matrix.diagonal_mul_diagonal]
    have h1 : (fun i => (Real.exp (-β * E i) : ℂ) * (Real.exp (- -β * E i) : ℂ)) = fun _ => 1 := by
      funext i; rw [← Complex.ofReal_mul, ← Real.exp_add]
      have : -β * E i + - -β * E i = 0 := by ring
      rw [this, Real.exp_zero, Complex.ofReal_one]
    rw [h1, Matrix.diagonal_one, map_one]
  have hinv_ρ : ρInv * ρ = 1 := by
    dsimp only [ρ, ρInv, matGibbs]
    rw [← map_mul, Matrix.diagonal_mul_diagonal]
    have h1 : (fun i => (Real.exp (- -β * E i) : ℂ) * (Real.exp (-β * E i) : ℂ)) = fun _ => 1 := by
      funext i; rw [← Complex.ofReal_mul, ← Real.exp_add]
      have : - -β * E i + -β * E i = 0 := by ring
      rw [this, Real.exp_zero, Complex.ofReal_one]
    rw [h1, Matrix.diagonal_one, map_one]
  have hρ_pos : ρ.PosDef := by
    dsimp only [ρ, matGibbs]
    rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
    have hdiag_pos : (Matrix.diagonal fun i : Fin n => (Real.exp (-β * E i) : ℂ)).PosDef := by
      rw [Matrix.posDef_diagonal_iff]
      intro i
      rw [Complex.lt_def, Complex.zero_re, Complex.zero_im, Complex.ofReal_re, Complex.ofReal_im]
      exact ⟨Real.exp_pos _, rfl⟩
    have hUinj : Function.Injective (star (U : Matrix (Fin n) (Fin n) ℂ)).mulVec := by
      intro x y hxy
      have h1 := congr_arg (U : Matrix (Fin n) (Fin n) ℂ).mulVec hxy
      simp only [Matrix.mulVec_mulVec] at h1
      rw [hUU, Matrix.one_mulVec, Matrix.one_mulVec] at h1
      exact h1
    have hpd := hdiag_pos.conjTranspose_mul_mul_same hUinj
    simpa [Matrix.star_eq_conjTranspose, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc] using hpd
  have hpass_inf : ∀ A : Matrix (Fin n) (Fin n) ℂ,
      (ρ * Aᴴ * (H * A - A * H)).trace.re =
      ∑ i : Fin n, ∑ j : Fin n,
        Real.exp (-β * E i) * (E j - E i) *
          Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)) j i) := by
    intro A
    let At : Matrix (Fin n) (Fin n) ℂ :=
      star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)
    let Dρ : Matrix (Fin n) (Fin n) ℂ := Matrix.diagonal fun i => (Real.exp (-β * E i) : ℂ)
    let DH : Matrix (Fin n) (Fin n) ℂ := Matrix.diagonal fun i => (E i : ℂ)
    have hA_eq : A = (U : Matrix (Fin n) (Fin n) ℂ) * At * star (U : Matrix (Fin n) (Fin n) ℂ) := by
      dsimp only [At]
      calc A = 1 * A * 1 := by simp
        _ = ((U : Matrix (Fin n) (Fin n) ℂ) * star (U : Matrix (Fin n) (Fin n) ℂ)) * A *
              ((U : Matrix (Fin n) (Fin n) ℂ) * star (U : Matrix (Fin n) (Fin n) ℂ)) := by
              rw [hUU]
        _ = _ := by simp only [Matrix.mul_assoc]
    have hAt_dag : Aᴴ = (U : Matrix (Fin n) (Fin n) ℂ) * Atᴴ * star (U : Matrix (Fin n) (Fin n) ℂ) := by
      conv_lhs => rw [hA_eq]
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose,
        Matrix.conjTranspose_conjTranspose]
      simp only [Matrix.mul_assoc]
    have htr_eq :
        (ρ * Aᴴ * (H * A - A * H)).trace =
        (Dρ * Atᴴ * (DH * At - At * DH)).trace := by
      have hρ_eq : ρ = (U : Matrix (Fin n) (Fin n) ℂ) * Dρ * star (U : Matrix (Fin n) (Fin n) ℂ) := by
        dsimp only [ρ, matGibbs, Dρ]; rw [Unitary.conjStarAlgAut_apply]
      have hH_eq : H = (U : Matrix (Fin n) (Fin n) ℂ) * DH * star (U : Matrix (Fin n) (Fin n) ℂ) := by
        dsimp only [DH]; rw [hH_spec, Unitary.conjStarAlgAut_apply]
      have hinner :
          ρ * Aᴴ * (H * A - A * H) =
          (U : Matrix (Fin n) (Fin n) ℂ) * (Dρ * Atᴴ * (DH * At - At * DH)) *
            star (U : Matrix (Fin n) (Fin n) ℂ) := by
        have hconj_mul : ∀ X Y : Matrix (Fin n) (Fin n) ℂ,
            ((U : Matrix (Fin n) (Fin n) ℂ) * X * star (U : Matrix (Fin n) (Fin n) ℂ)) *
            ((U : Matrix (Fin n) (Fin n) ℂ) * Y * star (U : Matrix (Fin n) (Fin n) ℂ)) =
            (U : Matrix (Fin n) (Fin n) ℂ) * (X * Y) * star (U : Matrix (Fin n) (Fin n) ℂ) := by
          intro X Y
          calc ((U : Matrix (Fin n) (Fin n) ℂ) * X * star (U : Matrix (Fin n) (Fin n) ℂ)) *
                  ((U : Matrix (Fin n) (Fin n) ℂ) * Y * star (U : Matrix (Fin n) (Fin n) ℂ))
              = (U : Matrix (Fin n) (Fin n) ℂ) * X *
                  (star (U : Matrix (Fin n) (Fin n) ℂ) * (U : Matrix (Fin n) (Fin n) ℂ)) *
                  Y * star (U : Matrix (Fin n) (Fin n) ℂ) := by simp only [Matrix.mul_assoc]
            _ = (U : Matrix (Fin n) (Fin n) ℂ) * (X * Y) *
                  star (U : Matrix (Fin n) (Fin n) ℂ) := by
                  rw [hUstarU, Matrix.mul_one]; simp only [Matrix.mul_assoc]
        have hconj_sub : ∀ X Y : Matrix (Fin n) (Fin n) ℂ,
            ((U : Matrix (Fin n) (Fin n) ℂ) * X * star (U : Matrix (Fin n) (Fin n) ℂ)) -
            ((U : Matrix (Fin n) (Fin n) ℂ) * Y * star (U : Matrix (Fin n) (Fin n) ℂ)) =
            (U : Matrix (Fin n) (Fin n) ℂ) * (X - Y) * star (U : Matrix (Fin n) (Fin n) ℂ) := by
          intro X Y
          rw [Matrix.mul_sub, Matrix.sub_mul]
        rw [hρ_eq, hAt_dag, hH_eq, hA_eq, hconj_mul Dρ Atᴴ, hconj_mul DH At, hconj_mul At DH,
          hconj_sub (DH * At) (At * DH), hconj_mul (Dρ * Atᴴ) (DH * At - At * DH)]
      rw [hinner, Matrix.trace_mul_cycle, hUstarU, Matrix.one_mul]
    rw [htr_eq]
    have hL : ∀ i j : Fin n, (Dρ * Atᴴ) i j = (Real.exp (-β * E i) : ℂ) * star (At j i) := by
      intro i j; dsimp only [Dρ]; rw [Matrix.diagonal_mul, Matrix.conjTranspose_apply]
    have hR : ∀ j i : Fin n, (DH * At - At * DH) j i = ((E j : ℂ) - (E i : ℂ)) * At j i := by
      intro j i
      dsimp only [DH]
      rw [Matrix.sub_apply, Matrix.diagonal_mul, Matrix.mul_diagonal]
      generalize At j i = z
      ring
    rw [Matrix.trace, Complex.re_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Matrix.diag_apply, Matrix.mul_apply, Complex.re_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hL i j, hR j i]
    have hre_pt : ∀ (r d : ℝ) (z : ℂ),
        ((r : ℂ) * star z * ((d : ℂ) * z)).re = r * d * Complex.normSq z := by
      intro r d z
      have h1 : (r : ℂ) * star z * ((d : ℂ) * z) = ((r * d * Complex.normSq z : ℝ) : ℂ) := by
        have hns : star z * z = ((Complex.normSq z : ℝ) : ℂ) := by
          rw [Complex.star_def, mul_comm, Complex.mul_conj]
        push_cast
        calc (r : ℂ) * star z * ((d : ℂ) * z)
            = (r : ℂ) * (d : ℂ) * (star z * z) := by ring
          _ = (r : ℂ) * (d : ℂ) * ((Complex.normSq z : ℝ) : ℂ) := by rw [hns]
      rw [h1, Complex.ofReal_re]
    have hsubC : ((E j : ℂ) - (E i : ℂ)) = ((E j - E i : ℝ) : ℂ) := by push_cast; rfl
    rw [hsubC]
    exact hre_pt (Real.exp (-β * E i)) (E j - E i) (At j i)
  refine ⟨⟨hρ_pos, hρ_inv, hinv_ρ⟩, ?_, ?_, ?_, ?_⟩
  · -- KMS modular identity
    intro A B
    calc (ρ * A * B).trace = (B * (ρ * A)).trace := Matrix.trace_mul_comm (ρ * A) B
      _ = (B * (ρ * A * 1)).trace := by rw [Matrix.mul_one]
      _ = (B * (ρ * A * (ρInv * ρ))).trace := by rw [hinv_ρ]
      _ = ((B * (ρ * A * ρInv)) * ρ).trace := by simp only [Matrix.mul_assoc]
      _ = (ρ * (B * (ρ * A * ρInv))).trace := Matrix.trace_mul_comm _ ρ
      _ = (ρ * B * (ρ * A * ρInv)).trace := by simp only [Matrix.mul_assoc]
  · -- Global nonlinear Pusz-Woronowicz passivity: Re Tr(ρ H) ≤ Re Tr((V ρ Vᴴ) H)
    intro V
    let UV : unitaryGroup (Fin n) ℂ := V * U
    have hVρ :
        (V : Matrix (Fin n) (Fin n) ℂ) * ρ * star (V : Matrix (Fin n) (Fin n) ℂ) =
        Unitary.conjStarAlgAut ℂ _ UV (Matrix.diagonal fun i => (Real.exp (-β * E i) : ℂ)) := by
      dsimp only [ρ, matGibbs, UV]
      simp only [Unitary.conjStarAlgAut_apply, Submonoid.coe_mul, star_mul, Matrix.mul_assoc]
      rfl
    have htr_kicked :
        ((V : Matrix (Fin n) (Fin n) ℂ) * ρ * star (V : Matrix (Fin n) (Fin n) ℂ) * H).trace.re =
        ∑ i : Fin n, ∑ j : Fin n,
          Complex.normSq ((star (UV : Matrix (Fin n) (Fin n) ℂ) * (U : Matrix (Fin n) (Fin n) ℂ)) i j) *
            (Real.exp (-β * E i) * E j) := by
      rw [hVρ, hH_spec]
      exact trace_conj_diagonal_mul_conj_diagonal UV U (fun i => Real.exp (-β * E i)) E
    have htr_orig : (ρ * H).trace.re = ∑ i : Fin n, Real.exp (-β * E i) * E i := by
      have hmul : ρ * H =
          Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => ((Real.exp (-β * E i) * E i : ℝ) : ℂ)) := by
        dsimp only [ρ, matGibbs]
        conv_lhs => arg 2; rw [hH_spec]
        rw [← map_mul, Matrix.diagonal_mul_diagonal]
        congr 1; funext i; push_cast; rfl
      rw [hmul, Unitary.conjStarAlgAut_apply, Matrix.trace_mul_cycle, Unitary.coe_star_mul_self,
        Matrix.one_mul, Matrix.trace_diagonal, Complex.re_sum]
      refine Finset.sum_congr rfl fun i _ => Complex.ofReal_re _
    have hds := unitary_doubly_stochastic_rows UV U
    set T : Fin n → Fin n → ℝ := fun i j =>
      Complex.normSq ((star (UV : Matrix (Fin n) (Fin n) ℂ) * (U : Matrix (Fin n) (Fin n) ℂ)) i j)
    have hbeta_diff :
        β * (((V : Matrix (Fin n) (Fin n) ℂ) * ρ * star (V : Matrix (Fin n) (Fin n) ℂ) * H).trace.re -
          (ρ * H).trace.re) =
        ∑ i : Fin n, ∑ j : Fin n,
          T i j * Real.exp (-β * E j) *
            (Real.exp (β * (E j - E i)) * Real.log (Real.exp (β * (E j - E i))) -
              (Real.exp (β * (E j - E i)) - 1)) := by
      rw [htr_kicked, htr_orig]
      have hrow : ∑ i : Fin n, Real.exp (-β * E i) * E i =
          ∑ i : Fin n, ∑ j : Fin n, T i j * (Real.exp (-β * E i) * E i) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_mul, hds.1 i, one_mul]
      have htr_inv : ∑ i : Fin n, ∑ j : Fin n, T i j * Real.exp (-β * E i) =
          ∑ i : Fin n, ∑ j : Fin n, T i j * Real.exp (-β * E j) := by
        have h1 : ∑ i : Fin n, ∑ j : Fin n, T i j * Real.exp (-β * E i) =
            ∑ i : Fin n, Real.exp (-β * E i) := by
          refine Finset.sum_congr rfl fun i _ => by rw [← Finset.sum_mul, hds.1 i, one_mul]
        have h2 : ∑ i : Fin n, ∑ j : Fin n, T i j * Real.exp (-β * E j) =
            ∑ j : Fin n, Real.exp (-β * E j) := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun j _ => by rw [← Finset.sum_mul, hds.2 j, one_mul]
        rw [h1, h2]
      have hterm_id : ∀ i j : Fin n,
          T i j * Real.exp (-β * E j) *
            (Real.exp (β * (E j - E i)) * Real.log (Real.exp (β * (E j - E i))) -
              (Real.exp (β * (E j - E i)) - 1)) =
          β * (T i j * (Real.exp (-β * E i) * E j) - T i j * (Real.exp (-β * E i) * E i)) -
            T i j * Real.exp (-β * E i) + T i j * Real.exp (-β * E j) := by
        intro i j
        rw [Real.log_exp]
        have hexp : Real.exp (-β * E j) * Real.exp (β * (E j - E i)) = Real.exp (-β * E i) := by
          rw [← Real.exp_add]; congr 1; ring
        linear_combination (T i j * (β * (E j - E i) - 1)) * hexp
      simp_rw [hterm_id]
      have hsum_split :
          ∑ i : Fin n, ∑ j : Fin n,
            (β * (T i j * (Real.exp (-β * E i) * E j) - T i j * (Real.exp (-β * E i) * E i)) -
              T i j * Real.exp (-β * E i) + T i j * Real.exp (-β * E j)) =
          β * ((∑ i : Fin n, ∑ j : Fin n, T i j * (Real.exp (-β * E i) * E j)) -
               (∑ i : Fin n, ∑ j : Fin n, T i j * (Real.exp (-β * E i) * E i))) -
            (∑ i : Fin n, ∑ j : Fin n, T i j * Real.exp (-β * E i)) +
            (∑ i : Fin n, ∑ j : Fin n, T i j * Real.exp (-β * E j)) := by
        simp_rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
          Finset.sum_sub_distrib]
      rw [hsum_split, htr_inv, ← hrow]
      ring
    have hnn : 0 ≤ β * (((V : Matrix (Fin n) (Fin n) ℂ) * ρ * star (V : Matrix (Fin n) (Fin n) ℂ) * H).trace.re -
        (ρ * H).trace.re) := by
      rw [hbeta_diff]
      refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
      have hkl : 0 ≤ Real.exp (β * (E j - E i)) * Real.log (Real.exp (β * (E j - E i))) -
          (Real.exp (β * (E j - E i)) - 1) := by
        linarith [Real.self_sub_one_le_mul_log (le_of_lt (Real.exp_pos (β * (E j - E i))))]
      exact mul_nonneg (mul_nonneg (Complex.normSq_nonneg _) (le_of_lt (Real.exp_pos _))) hkl
    have hdiff_nn : 0 ≤ ((V : Matrix (Fin n) (Fin n) ℂ) * ρ * star (V : Matrix (Fin n) (Fin n) ℂ) * H).trace.re -
        (ρ * H).trace.re := nonneg_of_mul_nonneg_right hnn hβ
    linarith
  · -- Infinitesimal Pusz-Woronowicz KMS passivity for arbitrary A
    intro A
    have hsplit :
        (ρ * (Aᴴ * (H * A - A * H) + A * (H * Aᴴ - Aᴴ * H))).trace.re =
        (ρ * Aᴴ * (H * A - A * H)).trace.re + (ρ * Aᴴᴴ * (H * Aᴴ - Aᴴ * H)).trace.re := by
      rw [Matrix.mul_add, Matrix.trace_add, Complex.add_re, Matrix.conjTranspose_conjTranspose,
        ← Matrix.mul_assoc, ← Matrix.mul_assoc]
    rw [hsplit, hpass_inf A, hpass_inf Aᴴ]
    have hdag_ns : ∀ i j : Fin n,
        Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * Aᴴ * (U : Matrix (Fin n) (Fin n) ℂ)) j i) =
        Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)) i j) := by
      intro i j
      have h1 :
          (star (U : Matrix (Fin n) (Fin n) ℂ) * Aᴴ * (U : Matrix (Fin n) (Fin n) ℂ)) j i =
          star ((star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)) i j) := by
        have hM :
            star (U : Matrix (Fin n) (Fin n) ℂ) * Aᴴ * (U : Matrix (Fin n) (Fin n) ℂ) =
            (star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ))ᴴ := by
          rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose,
            Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
        rw [hM, Matrix.conjTranspose_apply]
      rw [h1, Complex.star_def, Complex.normSq_conj]
    simp_rw [hdag_ns]
    conv_rhs => arg 2; rw [Finset.sum_comm]
    simp_rw [← Finset.sum_add_distrib]
    refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
    have hfac :
        Real.exp (-β * E i) * (E j - E i) *
          Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)) j i) +
        Real.exp (-β * E j) * (E i - E j) *
          Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)) j i) =
        (Real.exp (-β * E i) - Real.exp (-β * E j)) * (E j - E i) *
          Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * A * (U : Matrix (Fin n) (Fin n) ℂ)) j i) := by
      ring
    rw [hfac]
    have hmono : 0 ≤ (Real.exp (-β * E i) - Real.exp (-β * E j)) * (E j - E i) := by
      rcases le_total (E i) (E j) with hij | hji
      · have h1 : -β * E j ≤ -β * E i := by nlinarith
        have h2 : Real.exp (-β * E j) ≤ Real.exp (-β * E i) := Real.exp_le_exp.mpr h1
        exact mul_nonneg (by linarith) (by linarith)
      · have h1 : -β * E i ≤ -β * E j := by nlinarith
        have h2 : Real.exp (-β * E i) ≤ Real.exp (-β * E j) := Real.exp_le_exp.mpr h1
        exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
    exact mul_nonneg hmono (Complex.normSq_nonneg _)
  · -- Hermitian specialization `0 ≤ Re Tr(ρ B [H, B])`
    intro B hB
    have h2 :
        (ρ * (Bᴴ * (H * B - B * H) + B * (H * Bᴴ - Bᴴ * H))).trace.re =
        2 * (ρ * B * (H * B - B * H)).trace.re := by
      rw [hB.eq, Matrix.mul_add, Matrix.trace_add, Complex.add_re, ← Matrix.mul_assoc]
      ring
    have hnn : 0 ≤ (ρ * (Bᴴ * (H * B - B * H) + B * (H * Bᴴ - Bᴴ * H))).trace.re := by
      have hsplit :
          (ρ * (Bᴴ * (H * B - B * H) + B * (H * Bᴴ - Bᴴ * H))).trace.re =
          (ρ * Bᴴ * (H * B - B * H)).trace.re + (ρ * Bᴴᴴ * (H * Bᴴ - Bᴴ * H)).trace.re := by
        rw [Matrix.mul_add, Matrix.trace_add, Complex.add_re, Matrix.conjTranspose_conjTranspose,
          ← Matrix.mul_assoc, ← Matrix.mul_assoc]
      rw [hsplit, hpass_inf B, hpass_inf Bᴴ, hB.eq]
      conv_rhs => arg 2; rw [Finset.sum_comm]
      have hdag_ns : ∀ i j : Fin n,
          Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ)) i j) =
          Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ)) j i) := by
        intro i j
        have hM : (star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ))ᴴ =
            star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ) := by
          rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose,
            Matrix.conjTranspose_conjTranspose, hB.eq, Matrix.mul_assoc]
        have hij := congr_fun (congr_fun hM i) j
        rw [Matrix.conjTranspose_apply] at hij
        rw [← hij, Complex.star_def, Complex.normSq_conj]
      simp_rw [← Finset.sum_add_distrib]
      refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
      rw [hdag_ns i j]
      have hfac :
          Real.exp (-β * E i) * (E j - E i) *
            Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ)) j i) +
          Real.exp (-β * E j) * (E i - E j) *
            Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ)) j i) =
          (Real.exp (-β * E i) - Real.exp (-β * E j)) * (E j - E i) *
            Complex.normSq ((star (U : Matrix (Fin n) (Fin n) ℂ) * B * (U : Matrix (Fin n) (Fin n) ℂ)) j i) := by
        ring
      rw [hfac]
      have hmono : 0 ≤ (Real.exp (-β * E i) - Real.exp (-β * E j)) * (E j - E i) := by
        rcases le_total (E i) (E j) with hij | hji
        · exact mul_nonneg (by linarith [Real.exp_le_exp.mpr (show -β * E j ≤ -β * E i by nlinarith)])
            (by linarith)
        · exact mul_nonneg_of_nonpos_of_nonpos
            (by linarith [Real.exp_le_exp.mpr (show -β * E i ≤ -β * E j by nlinarith)])
            (by linarith)
      exact mul_nonneg hmono (Complex.normSq_nonneg _)
    linarith

/-- Real-valued Green-normalized discrete Kruskal QFC/QNEC operator over `ℤ → ℝ`
    with exact real-valued `Real.tanh` normalization. -/
noncomputable def discreteKruskalReal (κ : ℝ) (f : ℤ → ℝ) (m : ℤ) : ℝ :=
  (κ / (2 * Real.tanh (κ / 2))) *
    ((f (m + 1) - 2 * f m + f (m - 1)) - Real.tanh (κ / 2) * (f (m + 1) - f (m - 1)))

/-- Exact discrete Kruskal Green's function `G_κ(m) = (e^{κ m} - 1)/κ` for `m ≥ 0`, `0` for `m < 0`. -/
noncomputable def kruskalGreenReal (κ : ℝ) (m : ℤ) : ℝ :=
  if 0 ≤ m then (Real.exp (κ * (m : ℝ)) - 1) / κ else 0

/-- Exact Real Discrete Kruskal Affine-Exponential Annihilation and
    Kronecker-Delta Green's Identity (`D_κ[G_κ](m) = δ_{m,0}`) over `ℝ` with `Real.exp` and
    `Real.tanh`. -/
theorem discrete_kruskal_greens_identity_real (κ : ℝ) (hκ : 0 < κ) :
    (∀ c₁ c₂ : ℝ, ∀ m : ℤ,
      discreteKruskalReal κ (fun k => c₁ + c₂ * Real.exp (κ * (k : ℝ))) m = 0) ∧
    (∀ m : ℤ, discreteKruskalReal κ (kruskalGreenReal κ) m = if m = 0 then 1 else 0) := by
  have he_gt1 : 1 < Real.exp κ := Real.one_lt_exp_iff.mpr hκ
  have hsh_pos : 0 < Real.sinh (κ / 2) := by
    rw [Real.sinh_eq]
    have h1 : 1 < Real.exp (κ / 2) := Real.one_lt_exp_iff.mpr (by linarith)
    have h2 : Real.exp (-(κ / 2)) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
    linarith
  have hch_pos : 0 < Real.cosh (κ / 2) := Real.cosh_pos _
  have htanh_eq : Real.tanh (κ / 2) = (Real.exp κ - 1) / (Real.exp κ + 1) := by
    rw [Real.tanh_eq_sinh_div_cosh, Real.sinh_eq, Real.cosh_eq]
    have hsq : Real.exp (κ / 2) * Real.exp (κ / 2) = Real.exp κ := by
      rw [← Real.exp_add]; congr 1; ring
    have hinv : Real.exp (κ / 2) * Real.exp (-(κ / 2)) = 1 := by
      rw [← Real.exp_add]; simp
    have hd1 : Real.exp (κ / 2) + Real.exp (-(κ / 2)) ≠ 0 := by positivity
    have hd2 : Real.exp κ + 1 ≠ 0 := by positivity
    field_simp [hd1, hd2]
    rw [← hsq]
    have hmul_inv : Real.exp (-(κ / 2)) * (Real.exp (κ / 2) * Real.exp (κ / 2)) =
        Real.exp (κ / 2) := by
      calc Real.exp (-(κ / 2)) * (Real.exp (κ / 2) * Real.exp (κ / 2))
          = (Real.exp (κ / 2) * Real.exp (-(κ / 2))) * Real.exp (κ / 2) := by ring
        _ = Real.exp (κ / 2) := by rw [hinv, one_mul]
    linear_combination -2 * hmul_inv
  have htanh_ne : Real.tanh (κ / 2) ≠ 0 := by
    rw [Real.tanh_eq_sinh_div_cosh]
    exact div_ne_zero (ne_of_gt hsh_pos) (ne_of_gt hch_pos)
  have hker : ∀ c₁ c₂ : ℝ, ∀ m : ℤ,
      discreteKruskalReal κ (fun k => c₁ + c₂ * Real.exp (κ * (k : ℝ))) m = 0 := by
    intro c₁ c₂ m
    unfold discreteKruskalReal
    rw [htanh_eq]
    have hmp1 : Real.exp (κ * ((m + 1 : ℤ) : ℝ)) = Real.exp (κ * (m : ℝ)) * Real.exp κ := by
      rw [← Real.exp_add]; congr 1; push_cast; ring
    have hmm1 : Real.exp (κ * ((m - 1 : ℤ) : ℝ)) * Real.exp κ = Real.exp (κ * (m : ℝ)) := by
      rw [← Real.exp_add]; congr 1; push_cast; ring
    have he_ne : Real.exp κ ≠ 0 := ne_of_gt (Real.exp_pos κ)
    have hden : Real.exp κ + 1 ≠ 0 := by positivity
    have hmm1_div : Real.exp (κ * ((m - 1 : ℤ) : ℝ)) = Real.exp (κ * (m : ℝ)) / Real.exp κ :=
      eq_div_of_mul_eq he_ne hmm1
    dsimp only
    rw [hmp1, hmm1_div]
    have hinner :
        (c₁ + c₂ * (Real.exp (κ * (m : ℝ)) * Real.exp κ) -
          2 * (c₁ + c₂ * Real.exp (κ * (m : ℝ))) +
          (c₁ + c₂ * (Real.exp (κ * (m : ℝ)) / Real.exp κ))) -
        (Real.exp κ - 1) / (Real.exp κ + 1) *
          (c₁ + c₂ * (Real.exp (κ * (m : ℝ)) * Real.exp κ) -
            (c₁ + c₂ * (Real.exp (κ * (m : ℝ)) / Real.exp κ))) = 0 := by
      field_simp [he_ne, hden]
      ring
    rw [hinner, mul_zero]
  refine ⟨hker, ?_⟩
  intro m
  rcases lt_trichotomy m 0 with hneg | rfl | hpos
  · have hne : m ≠ 0 := ne_of_lt hneg
    simp only [hne, ↓reduceIte]
    have hg1 : kruskalGreenReal κ (m + 1) = 0 := by
      unfold kruskalGreenReal
      by_cases h0 : 0 ≤ m + 1
      · have hm0 : m + 1 = 0 := by omega
        rw [hm0]; simp
      · simp only [h0, ↓reduceIte]
    have hg0 : kruskalGreenReal κ m = 0 := by
      unfold kruskalGreenReal
      have h : ¬ (0 ≤ m) := by omega
      simp only [h, ↓reduceIte]
    have hgm1 : kruskalGreenReal κ (m - 1) = 0 := by
      unfold kruskalGreenReal
      have h : ¬ (0 ≤ m - 1) := by omega
      simp only [h, ↓reduceIte]
    unfold discreteKruskalReal
    rw [hg1, hg0, hgm1]
    ring
  · simp only [↓reduceIte]
    have hg1 : kruskalGreenReal κ (0 + 1) = (Real.exp κ - 1) / κ := by
      unfold kruskalGreenReal
      simp
    have hg0 : kruskalGreenReal κ 0 = 0 := by
      unfold kruskalGreenReal; simp
    have hgm1 : kruskalGreenReal κ (0 - 1) = 0 := by
      unfold kruskalGreenReal
      simp
    unfold discreteKruskalReal
    rw [hg1, hg0, hgm1, htanh_eq]
    have he1_ne : Real.exp κ - 1 ≠ 0 := by linarith
    have he_p1_ne : Real.exp κ + 1 ≠ 0 := by positivity
    have hκ_ne : κ ≠ 0 := ne_of_gt hκ
    field_simp [he1_ne, he_p1_ne, hκ_ne]
    ring
  · have hne : m ≠ 0 := ne_of_gt hpos
    simp only [hne, ↓reduceIte]
    have h1 : 0 ≤ m + 1 := by omega
    have h0 : 0 ≤ m := by omega
    have hm1 : 0 ≤ m - 1 := by omega
    have hsame :
        discreteKruskalReal κ (kruskalGreenReal κ) m =
        discreteKruskalReal κ (fun k => -(1 / κ) + (1 / κ) * Real.exp (κ * (k : ℝ))) m := by
      unfold discreteKruskalReal kruskalGreenReal
      simp only [h1, h0, hm1, ↓reduceIte]
      have hrew : ∀ x : ℝ, (x - 1) / κ = -(1 / κ) + 1 / κ * x := fun x => by ring
      rw [hrew, hrew, hrew]
    rw [hsame, hker]

end OSTQD_P12.KMSPassivityDiscreteKruskal
