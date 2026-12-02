import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic

/-!
# OSTQD_SUSY_RCPL.SpectralTraceNorm

Self-contained finite-dimensional spectral functional calculus, spectral indicator projections,
Schatten-1 trace norm duality, and multi-Kraus gentle measurement lemma on `M_d(ℂ)`.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_SUSY_RCPL

/-- Frobenius norm squared on `M_d(ℂ)`. -/
noncomputable def frobSq {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) : ℝ :=
  ∑ i : Fin d, ∑ j : Fin d, ‖A i j‖ ^ 2

theorem frobSq_nonneg {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) : 0 ≤ frobSq A :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem trace_conjTranspose_mul_re_eq_frobSq {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) :
    ((Aᴴ * A).trace).re = frobSq A := by
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Complex.re_sum, frobSq]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  rw [Complex.star_def, Complex.conj_mul']
  norm_cast

theorem trace_mul_conjTranspose_re_eq_frobSq {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) :
    ((A * Aᴴ).trace).re = frobSq A := by
  rw [Matrix.trace_mul_comm, trace_conjTranspose_mul_re_eq_frobSq]

theorem frobSq_conjTranspose {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) :
    frobSq Aᴴ = frobSq A := by
  rw [← trace_conjTranspose_mul_re_eq_frobSq, Matrix.conjTranspose_conjTranspose,
    trace_mul_conjTranspose_re_eq_frobSq]

/-- Left contraction predicate on `M_d(ℂ)` (equivalent to `‖X‖_op ≤ 1`). -/
def IsLeftContraction {d : ℕ} (X : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  ∀ B : Matrix (Fin d) (Fin d) ℂ, frobSq (X * B) ≤ frobSq B

theorem frobSq_unitary_mul {d : ℕ} (U B : Matrix (Fin d) (Fin d) ℂ) (hU : Uᴴ * U = 1) :
    frobSq (U * B) = frobSq B := by
  rw [← trace_conjTranspose_mul_re_eq_frobSq, Matrix.conjTranspose_mul,
    Matrix.mul_assoc, ← Matrix.mul_assoc Uᴴ U B, hU, Matrix.one_mul,
    trace_conjTranspose_mul_re_eq_frobSq]

theorem isLeftContraction_of_unitary {d : ℕ} (U : Matrix (Fin d) (Fin d) ℂ) (hU : Uᴴ * U = 1) :
    IsLeftContraction U := fun B => (frobSq_unitary_mul U B hU).le

/-- Exact matrix Hilbert–Schmidt Cauchy–Schwarz inequality:
`‖(Aᴴ * B).trace‖ ≤ √(frobSq A) * √(frobSq B)`. -/
theorem hs_cauchy_schwarz {d : ℕ} (A B : Matrix (Fin d) (Fin d) ℂ) :
    ‖(Aᴴ * B).trace‖ ≤ Real.sqrt (frobSq A) * Real.sqrt (frobSq B) := by
  have htr : (Aᴴ * B).trace =
      ∑ i : Fin d, ∑ j : Fin d, star (A i j) * B i j := by
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply]
    rw [Finset.sum_comm]
  rw [htr]
  have htri : ‖∑ i : Fin d, ∑ j : Fin d, star (A i j) * B i j‖ ≤
      ∑ i : Fin d, ∑ j : Fin d, ‖A i j‖ * ‖B i j‖ := by
    refine le_trans (norm_sum_le _ _) (Finset.sum_le_sum fun i _ => ?_)
    refine le_trans (norm_sum_le _ _) (Finset.sum_le_sum fun j _ => ?_)
    rw [norm_mul, norm_star]
  -- Row-by-row CS then outer CS (zero Fintype product unfolding!)
  have hrow : ∀ i : Fin d,
      (∑ j : Fin d, ‖A i j‖ * ‖B i j‖) ≤
        Real.sqrt (∑ j : Fin d, ‖A i j‖ ^ 2) * Real.sqrt (∑ j : Fin d, ‖B i j‖ ^ 2) := by
    intro i
    have hsq := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun j => ‖A i j‖) (fun j => ‖B i j‖)
    rw [← Real.sqrt_mul (Finset.sum_nonneg fun _ _ => sq_nonneg _)]
    exact Real.le_sqrt_of_sq_le hsq
  have hsum_row : (∑ i : Fin d, ∑ j : Fin d, ‖A i j‖ * ‖B i j‖) ≤
      ∑ i : Fin d, Real.sqrt (∑ j : Fin d, ‖A i j‖ ^ 2) * Real.sqrt (∑ j : Fin d, ‖B i j‖ ^ 2) :=
    Finset.sum_le_sum fun i _ => hrow i
  have houter_sq :
      (∑ i : Fin d, Real.sqrt (∑ j : Fin d, ‖A i j‖ ^ 2) * Real.sqrt (∑ j : Fin d, ‖B i j‖ ^ 2)) ^ 2 ≤
        (∑ i : Fin d, (Real.sqrt (∑ j : Fin d, ‖A i j‖ ^ 2)) ^ 2) *
        (∑ i : Fin d, (Real.sqrt (∑ j : Fin d, ‖B i j‖ ^ 2)) ^ 2) :=
    Finset.sum_mul_sq_le_sq_mul_sq Finset.univ _ _
  have hsqA : (∑ i : Fin d, (Real.sqrt (∑ j : Fin d, ‖A i j‖ ^ 2)) ^ 2) = frobSq A :=
    Finset.sum_congr rfl fun i _ => Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  have hsqB : (∑ i : Fin d, (Real.sqrt (∑ j : Fin d, ‖B i j‖ ^ 2)) ^ 2) = frobSq B :=
    Finset.sum_congr rfl fun i _ => Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  rw [hsqA, hsqB] at houter_sq
  have houter :
      (∑ i : Fin d, Real.sqrt (∑ j : Fin d, ‖A i j‖ ^ 2) * Real.sqrt (∑ j : Fin d, ‖B i j‖ ^ 2)) ≤
        Real.sqrt (frobSq A) * Real.sqrt (frobSq B) := by
    rw [← Real.sqrt_mul (frobSq_nonneg A)]
    exact Real.le_sqrt_of_sq_le houter_sq
  exact le_trans htri (le_trans hsum_row houter)

/-- Pythagorean decomposition for any Hermitian orthogonal projector `P` (`Pᴴ = P, P * P = P`). -/
theorem frobSq_projector_pythagoras {d : ℕ} (P A : Matrix (Fin d) (Fin d) ℂ)
    (hPh : P.IsHermitian) (hPid : P * P = P) :
    frobSq (P * A) + frobSq ((1 - P) * A) = frobSq A := by
  have h1Ph : (1 - P).IsHermitian := by
    unfold Matrix.IsHermitian
    rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh.eq]
  have h1Pid : (1 - P) * (1 - P) = 1 - P := by
    calc
      (1 - P) * (1 - P) = 1 - P - P + P * P := by noncomm_ring
      _ = 1 - P := by rw [hPid]; abel
  rw [← trace_conjTranspose_mul_re_eq_frobSq, ← trace_conjTranspose_mul_re_eq_frobSq,
    ← trace_conjTranspose_mul_re_eq_frobSq]
  have h1 : (P * A)ᴴ * (P * A) = Aᴴ * (P * A) := by
    rw [Matrix.conjTranspose_mul, hPh.eq, Matrix.mul_assoc, ← Matrix.mul_assoc P P A, hPid]
  have h2 : ((1 - P) * A)ᴴ * ((1 - P) * A) = Aᴴ * ((1 - P) * A) := by
    rw [Matrix.conjTranspose_mul, h1Ph.eq, Matrix.mul_assoc,
      ← Matrix.mul_assoc (1 - P) (1 - P) A, h1Pid]
  rw [h1, h2, ← Complex.add_re, ← Matrix.trace_add]
  congr 2
  calc
    Aᴴ * (P * A) + Aᴴ * ((1 - P) * A) = Aᴴ * ((P + (1 - P)) * A) := by noncomm_ring
    _ = Aᴴ * A := by simp

/-- Loewner positive semidefinite predicate on `M_d(ℂ)`. -/
def MatPSD {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v) (A.mulVec v)).re

/-- Loewner matrix order `A ≤ B` (`B - A` is PSD). -/
def MatLE {d : ℕ} (A B : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  MatPSD (B - A)

theorem matPSD_add {d : ℕ} {A B : Matrix (Fin d) (Fin d) ℂ}
    (hA : MatPSD A) (hB : MatPSD B) : MatPSD (A + B) := by
  intro v
  rw [Matrix.add_mulVec, dotProduct_add, Complex.add_re]
  exact add_nonneg (hA v) (hB v)

theorem matPSD_smul {d : ℕ} {c : ℝ} (hc : 0 ≤ c) {A : Matrix (Fin d) (Fin d) ℂ}
    (hA : MatPSD A) : MatPSD ((c : ℂ) • A) := by
  intro v
  rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul]
  exact mul_nonneg hc (hA v)

theorem matLE_iff_quad {d : ℕ} (A B : Matrix (Fin d) (Fin d) ℂ) :
    MatLE A B ↔ ∀ v : Fin d → ℂ,
      (dotProduct (star v) (A.mulVec v)).re ≤ (dotProduct (star v) (B.mulVec v)).re := by
  constructor
  · intro h v
    have hv := h v
    rw [Matrix.sub_mulVec, dotProduct_sub, Complex.sub_re] at hv
    linarith
  · intro h v
    rw [Matrix.sub_mulVec, dotProduct_sub, Complex.sub_re]
    linarith [h v]

theorem matLE_trans {d : ℕ} {A B C : Matrix (Fin d) (Fin d) ℂ}
    (hAB : MatLE A B) (hBC : MatLE B C) : MatLE A C := by
  rw [matLE_iff_quad] at hAB hBC ⊢
  intro v; exact le_trans (hAB v) (hBC v)

/-- Conjugating a diagonal matrix with nonnegative real entries by any matrix `U` gives a PSD matrix. -/
theorem matPSD_conj_diagonal {d : ℕ} (U : Matrix (Fin d) (Fin d) ℂ)
    (f : Fin d → ℝ) (hf : ∀ i, 0 ≤ f i) :
    MatPSD (U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ) := by
  intro v
  set w : Fin d → ℂ := Uᴴ.mulVec v
  have hquad : dotProduct (star v) ((U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ).mulVec v) =
      ∑ i : Fin d, (f i : ℂ) * (star (w i) * w i) := by
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
    have hstar : star v ᵥ* U = star w := by
      ext i
      simp [w, Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    rw [hstar]
    simp only [dotProduct, Matrix.mulVec_diagonal, Pi.star_apply]
    refine Finset.sum_congr rfl fun i _ => by ring
  rw [hquad, Complex.re_sum]
  refine Finset.sum_nonneg fun i _ => ?_
  rw [Complex.re_ofReal_mul, Complex.star_def, Complex.conj_mul']
  exact mul_nonneg (hf i) (by exact_mod_cast sq_nonneg ‖w i‖)

/-- Unitary matrix coercion helper for `hA.eigenvectorUnitary`. -/
noncomputable def eigU {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ} (hA : A.IsHermitian) :
    Matrix (Fin d) (Fin d) ℂ :=
  (hA.eigenvectorUnitary : Matrix (Fin d) (Fin d) ℂ)

theorem eigU_mul_conjTranspose {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ} (hA : A.IsHermitian) :
    eigU hA * (eigU hA)ᴴ = 1 :=
  (Matrix.mem_unitaryGroup_iff.mp hA.eigenvectorUnitary.property)

theorem eigU_conjTranspose_mul {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ} (hA : A.IsHermitian) :
    (eigU hA)ᴴ * eigU hA = 1 :=
  (Matrix.mem_unitaryGroup_iff'.mp hA.eigenvectorUnitary.property)

/-- Explicit matrix spectral decomposition `A = eigU hA * diagonal (eigenvalues) * (eigU hA)ᴴ`. -/
theorem spectral_decomp {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ} (hA : A.IsHermitian) :
    A = eigU hA * Matrix.diagonal (fun i => (hA.eigenvalues i : ℂ)) * (eigU hA)ᴴ := by
  have h := hA.spectral_theorem
  rw [Unitary.conjStarAlgAut_apply] at h
  change A = eigU hA * Matrix.diagonal (RCLike.ofReal ∘ hA.eigenvalues) * (eigU hA)ᴴ at h
  exact h

/-- Entrywise inequality on eigenvalues implies Loewner order on conjugated diagonal matrices. -/
theorem matLE_conj_diagonal {d : ℕ} (U : Matrix (Fin d) (Fin d) ℂ)
    (f g : Fin d → ℝ) (hfg : ∀ i, f i ≤ g i) :
    MatLE (U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ)
          (U * Matrix.diagonal (fun i => (g i : ℂ)) * Uᴴ) := by
  unfold MatLE
  have hsub : U * Matrix.diagonal (fun i => (g i : ℂ)) * Uᴴ -
      U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ =
      U * Matrix.diagonal (fun i => ((g i - f i : ℝ) : ℂ)) * Uᴴ := by
    rw [← Matrix.sub_mul, ← Matrix.mul_sub]
    congr 2
    ext i j
    by_cases hij : i = j <;> simp [Matrix.diagonal, hij]
  rw [hsub]
  exact matPSD_conj_diagonal U (fun i => g i - f i) (fun i => sub_nonneg.mpr (hfg i))

/-- Eigenvalues of a Hermitian `MatPSD` matrix are all nonnegative. -/
theorem eigenvalues_nonneg_of_matPSD {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ}
    (hA : A.IsHermitian) (hPSD : MatPSD A) (i : Fin d) :
    0 ≤ hA.eigenvalues i := by
  rw [hA.eigenvalues_eq i]
  simpa only [RCLike.re_to_complex] using hPSD (hA.eigenvectorBasis i)

/-- Eigenvalues of a Hermitian matrix with `MatLE A 1` are all `≤ 1`. -/
theorem eigenvalues_le_one_of_matLE_one {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ}
    (hA : A.IsHermitian) (hLE : MatLE A 1) (i : Fin d) :
    hA.eigenvalues i ≤ 1 := by
  rw [hA.eigenvalues_eq i]
  simp only [RCLike.re_to_complex]
  have h1 := (matLE_iff_quad A 1).mp hLE (hA.eigenvectorBasis i)
  have hnorm : (dotProduct (star ⇑(hA.eigenvectorBasis i))
      ((1 : Matrix (Fin d) (Fin d) ℂ).mulVec ⇑(hA.eigenvectorBasis i))).re = 1 := by
    rw [Matrix.one_mulVec]
    have hinner : dotProduct (star ⇑(hA.eigenvectorBasis i)) ⇑(hA.eigenvectorBasis i) = 1 := by
      rw [dotProduct_comm, ← EuclideanSpace.inner_eq_star_dotProduct,
        inner_self_eq_norm_sq_to_K, hA.eigenvectorBasis.orthonormal.1 i]
      simp
    rw [hinner]; simp
  linarith

/-- **Explicit Spectral Indicator Projection `P_τ = 1_{(τ, ∞)}(E)`** constructed directly
via Mathlib's finite-dimensional spectral theorem. -/
noncomputable def spectralIndicator {d : ℕ} {E : Matrix (Fin d) (Fin d) ℂ}
    (hE : E.IsHermitian) (τ : ℝ) : Matrix (Fin d) (Fin d) ℂ :=
  eigU hE * Matrix.diagonal (fun i => if τ < hE.eigenvalues i then (1 : ℂ) else 0) * (eigU hE)ᴴ

theorem spectralIndicator_isHermitian {d : ℕ} {E : Matrix (Fin d) (Fin d) ℂ}
    (hE : E.IsHermitian) (τ : ℝ) : (spectralIndicator hE τ).IsHermitian := by
  unfold Matrix.IsHermitian spectralIndicator
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
    Matrix.diagonal_conjTranspose, Matrix.mul_assoc]
  congr 2
  ext i j
  by_cases hij : i = j
  · subst hij
    simp only [Matrix.diagonal_apply_eq, Pi.star_apply]
    split_ifs <;> simp
  · simp [Matrix.diagonal, hij]

theorem spectralIndicator_idempotent {d : ℕ} {E : Matrix (Fin d) (Fin d) ℂ}
    (hE : E.IsHermitian) (τ : ℝ) :
    spectralIndicator hE τ * spectralIndicator hE τ = spectralIndicator hE τ := by
  unfold spectralIndicator
  set D : Matrix (Fin d) (Fin d) ℂ :=
    Matrix.diagonal (fun i => if τ < hE.eigenvalues i then (1 : ℂ) else 0)
  calc
    (eigU hE * D * (eigU hE)ᴴ) * (eigU hE * D * (eigU hE)ᴴ)
        = eigU hE * D * ((eigU hE)ᴴ * eigU hE) * D * (eigU hE)ᴴ := by
            simp only [Matrix.mul_assoc]
    _ = eigU hE * (D * D) * (eigU hE)ᴴ := by
            rw [eigU_conjTranspose_mul, Matrix.mul_one]
            simp only [Matrix.mul_assoc]
    _ = eigU hE * D * (eigU hE)ᴴ := by
            congr 2
            ext i j
            by_cases hij : i = j
            · subst hij
              simp only [D, Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq]
              split_ifs <;> simp
            · simp [D, Matrix.diagonal_apply_ne _ hij]

/-- **Spectral Indicator Lower Bound**: for `E ≥ 0` and `τ ≥ 0`, `τ • P_τ ≤ E` in Loewner order! -/
theorem spectralIndicator_le_effect {d : ℕ} {E : Matrix (Fin d) (Fin d) ℂ}
    (hE : E.IsHermitian) (hPSD : MatPSD E) {τ : ℝ} (_hτ : 0 ≤ τ) :
    MatLE ((τ : ℂ) • spectralIndicator hE τ) E := by
  have hlhs : (τ : ℂ) • spectralIndicator hE τ =
      eigU hE * Matrix.diagonal (fun i => ((if τ < hE.eigenvalues i then τ else 0 : ℝ) : ℂ)) * (eigU hE)ᴴ := by
    unfold spectralIndicator
    rw [← Matrix.smul_mul, ← Matrix.mul_smul]
    congr 2
    ext i j
    by_cases hij : i = j
    · subst hij; simp only [Matrix.smul_apply, Matrix.diagonal_apply_eq, smul_eq_mul]
      split_ifs <;> simp
    · simp [Matrix.diagonal, hij]
  rw [hlhs]
  have hE_eq := spectral_decomp hE
  conv_rhs => rw [hE_eq]
  refine matLE_conj_diagonal (eigU hE) _ _ fun i => ?_
  split_ifs with h
  · exact h.le
  · exact eigenvalues_nonneg_of_matPSD hE hPSD i

/-- **Spectral Indicator Complement Bound**: for `E ≤ 1` and `τ ≤ 1`,
`(1 - τ) • (1 - P_τ) ≤ 1 - E` in Loewner order! -/
theorem one_sub_spectralIndicator_le {d : ℕ} {E : Matrix (Fin d) (Fin d) ℂ}
    (hE : E.IsHermitian) (hLE1 : MatLE E 1) {τ : ℝ} (_hτ : τ ≤ 1) :
    MatLE (((1 - τ : ℝ) : ℂ) • (1 - spectralIndicator hE τ)) (1 - E) := by
  set U := eigU hE
  set f : Fin d → ℝ := fun i => if τ < hE.eigenvalues i then 0 else 1 - τ
  set g : Fin d → ℝ := fun i => 1 - hE.eigenvalues i
  have h1 : (1 : Matrix (Fin d) (Fin d) ℂ) =
      U * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * Uᴴ := by
    rw [Matrix.diagonal_one, Matrix.mul_one, eigU_mul_conjTranspose]
  have hlhs : ((1 - τ : ℝ) : ℂ) • (1 - spectralIndicator hE τ) =
      U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ := by
    calc
      ((1 - τ : ℝ) : ℂ) • (1 - spectralIndicator hE τ)
          = ((1 - τ : ℝ) : ℂ) • (U * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * Uᴴ -
              U * Matrix.diagonal (fun i => if τ < hE.eigenvalues i then (1 : ℂ) else 0) * Uᴴ) := by
              unfold spectralIndicator; rw [← h1]
      _ = U * (((1 - τ : ℝ) : ℂ) • (Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) -
            Matrix.diagonal (fun i => if τ < hE.eigenvalues i then (1 : ℂ) else 0))) * Uᴴ := by
              rw [← Matrix.sub_mul, ← Matrix.mul_sub, ← Matrix.smul_mul, ← Matrix.mul_smul]
      _ = U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ := by
              congr 2
              ext i j
              by_cases hij : i = j
              · subst hij
                simp only [f, Matrix.smul_apply, Matrix.sub_apply, Matrix.diagonal_apply_eq, smul_eq_mul]
                split_ifs <;> simp
              · simp [Matrix.diagonal, hij]
  have hrhs : (1 : Matrix (Fin d) (Fin d) ℂ) - E =
      U * Matrix.diagonal (fun i => (g i : ℂ)) * Uᴴ := by
    calc
      (1 : Matrix (Fin d) (Fin d) ℂ) - E
          = U * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * Uᴴ -
              U * Matrix.diagonal (fun i => (hE.eigenvalues i : ℂ)) * Uᴴ := by
              rw [← h1, ← spectral_decomp hE]
      _ = U * (Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) -
            Matrix.diagonal (fun i => (hE.eigenvalues i : ℂ))) * Uᴴ := by
              rw [← Matrix.sub_mul, ← Matrix.mul_sub]
      _ = U * Matrix.diagonal (fun i => (g i : ℂ)) * Uᴴ := by
              congr 2
              ext i j
              by_cases hij : i = j
              · subst hij; simp [g, Matrix.diagonal]
              · simp [Matrix.diagonal, hij]
  rw [hlhs, hrhs]
  exact matLE_conj_diagonal U f g fun i => by
    have hle1 := eigenvalues_le_one_of_matLE_one hE hLE1 i
    simp only [f, g]
    split_ifs with h
    · linarith
    · push Not at h; linarith

/-- **Self-Contained Finite-Dimensional Schatten-1 Trace Norm** for arbitrary Hermitian `H ∈ M_d(ℂ)`. -/
noncomputable def hermTraceNorm {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ}
    (hH : H.IsHermitian) : ℝ :=
  ∑ i : Fin d, |hH.eigenvalues i|

theorem hermTraceNorm_nonneg {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ} (hH : H.IsHermitian) :
    0 ≤ hermTraceNorm hH :=
  Finset.sum_nonneg fun _ _ => abs_nonneg _

/-- Explicit unitary sign contraction `S = U * diag(sgn(λ_i)) * Uᴴ`. -/
noncomputable def hermSign {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ}
    (hH : H.IsHermitian) : Matrix (Fin d) (Fin d) ℂ :=
  eigU hH * Matrix.diagonal (fun i => if 0 ≤ hH.eigenvalues i then (1 : ℂ) else -1) * (eigU hH)ᴴ

theorem hermSign_unitary {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ} (hH : H.IsHermitian) :
    (hermSign hH)ᴴ * hermSign hH = 1 := by
  unfold hermSign
  set D : Matrix (Fin d) (Fin d) ℂ :=
    Matrix.diagonal (fun i => if 0 ≤ hH.eigenvalues i then (1 : ℂ) else -1)
  have hDh : Dᴴ = D := by
    rw [Matrix.diagonal_conjTranspose]
    ext i j
    by_cases hij : i = j
    · subst hij
      simp only [D, Matrix.diagonal_apply_eq, Pi.star_apply]
      split_ifs <;> simp
    · simp [D, hij]
  have hD2 : D * D = 1 := by
    ext i j
    by_cases hij : i = j
    · subst hij
      simp only [D, Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq, Matrix.one_apply_eq]
      split_ifs <;> norm_num
    · simp [D, Matrix.diagonal_apply_ne _ hij, Matrix.one_apply_ne hij]
  calc
    (eigU hH * D * (eigU hH)ᴴ)ᴴ * (eigU hH * D * (eigU hH)ᴴ)
        = eigU hH * Dᴴ * ((eigU hH)ᴴ * eigU hH) * D * (eigU hH)ᴴ := by
            simp only [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    _ = eigU hH * (D * D) * (eigU hH)ᴴ := by
            rw [hDh, eigU_conjTranspose_mul, Matrix.mul_one]
            simp only [Matrix.mul_assoc]
    _ = 1 := by rw [hD2, Matrix.mul_one, eigU_mul_conjTranspose]

theorem hermSign_isLeftContraction {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ} (hH : H.IsHermitian) :
    IsLeftContraction (hermSign hH) :=
  isLeftContraction_of_unitary (hermSign hH) (hermSign_unitary hH)

/-- Exact saturation: `‖(hermSign hH * H).trace‖ = hermTraceNorm hH`. -/
theorem norm_trace_hermSign_mul {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ} (hH : H.IsHermitian) :
    ‖(hermSign hH * H).trace‖ = hermTraceNorm hH := by
  have hprod : hermSign hH * H =
      eigU hH * Matrix.diagonal (fun i => ((|hH.eigenvalues i| : ℝ) : ℂ)) * (eigU hH)ᴴ := by
    calc
      hermSign hH * H
          = (eigU hH * Matrix.diagonal (fun i => if 0 ≤ hH.eigenvalues i then (1 : ℂ) else -1) *
              (eigU hH)ᴴ) * (eigU hH * Matrix.diagonal (fun i => (hH.eigenvalues i : ℂ)) * (eigU hH)ᴴ) := by
              unfold hermSign; rw [← spectral_decomp hH]
      _ = eigU hH * Matrix.diagonal (fun i => if 0 ≤ hH.eigenvalues i then (1 : ℂ) else -1) *
              ((eigU hH)ᴴ * eigU hH) * Matrix.diagonal (fun i => (hH.eigenvalues i : ℂ)) * (eigU hH)ᴴ := by
                simp only [Matrix.mul_assoc]
      _ = eigU hH * (Matrix.diagonal (fun i => if 0 ≤ hH.eigenvalues i then (1 : ℂ) else -1) *
            Matrix.diagonal (fun i => (hH.eigenvalues i : ℂ))) * (eigU hH)ᴴ := by
              rw [eigU_conjTranspose_mul, Matrix.mul_one]
              simp only [Matrix.mul_assoc]
      _ = eigU hH * Matrix.diagonal (fun i => ((|hH.eigenvalues i| : ℝ) : ℂ)) * (eigU hH)ᴴ := by
              congr 2
              ext i j
              by_cases hij : i = j
              · subst hij
                simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq]
                split_ifs with h
                · rw [one_mul, abs_of_nonneg h]
                · push Not at h; rw [abs_of_neg h]; push_cast; ring
              · simp [Matrix.diagonal_apply_ne _ hij]
  rw [hprod, Matrix.trace_mul_comm, ← Matrix.mul_assoc, eigU_conjTranspose_mul, Matrix.one_mul,
    Matrix.trace_diagonal]
  have hcast : (∑ i : Fin d, ((|hH.eigenvalues i| : ℝ) : ℂ)) = ((hermTraceNorm hH : ℝ) : ℂ) := by
    unfold hermTraceNorm; push_cast; rfl
  rw [hcast, Complex.norm_real, Real.norm_of_nonneg (hermTraceNorm_nonneg hH)]

/-- **Universal Dual Contraction Upper Bound (Schatten-1 Duality, Upper Direction)**:
For EVERY left contraction `X` and EVERY Hermitian matrix `H`,
`‖(X * H).trace‖ ≤ hermTraceNorm hH`. -/
theorem dual_contraction_le_hermTraceNorm {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ}
    (hH : H.IsHermitian) {X : Matrix (Fin d) (Fin d) ℂ} (hX : IsLeftContraction X) :
    ‖(X * H).trace‖ ≤ hermTraceNorm hH := by
  set sgn : Fin d → ℝ := fun i => if 0 ≤ hH.eigenvalues i then 1 else -1
  set A : Matrix (Fin d) (Fin d) ℂ :=
    eigU hH * Matrix.diagonal (fun i => ((Real.sqrt |hH.eigenvalues i| : ℝ) : ℂ))
  set B : Matrix (Fin d) (Fin d) ℂ :=
    eigU hH * Matrix.diagonal (fun i => ((sgn i * Real.sqrt |hH.eigenvalues i| : ℝ) : ℂ))
  have hAB : A * Bᴴ = H := by
    calc
      A * Bᴴ = eigU hH * (Matrix.diagonal (fun i => ((Real.sqrt |hH.eigenvalues i| : ℝ) : ℂ)) *
          Matrix.diagonal (star fun i => ((sgn i * Real.sqrt |hH.eigenvalues i| : ℝ) : ℂ))) *
          (eigU hH)ᴴ := by
            simp only [A, B, Matrix.conjTranspose_mul, Matrix.diagonal_conjTranspose, Matrix.mul_assoc]
      _ = eigU hH * Matrix.diagonal (fun i => (hH.eigenvalues i : ℂ)) * (eigU hH)ᴴ := by
            congr 2
            ext i j
            by_cases hij : i = j
            · subst hij
              simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq, Pi.star_apply,
                Complex.star_def, Complex.conj_ofReal]
              have hreal : Real.sqrt |hH.eigenvalues i| * (sgn i * Real.sqrt |hH.eigenvalues i|) =
                  hH.eigenvalues i := by
                have hsq : Real.sqrt |hH.eigenvalues i| * Real.sqrt |hH.eigenvalues i| = |hH.eigenvalues i| :=
                  Real.mul_self_sqrt (abs_nonneg _)
                calc
                  Real.sqrt |hH.eigenvalues i| * (sgn i * Real.sqrt |hH.eigenvalues i|)
                      = sgn i * (Real.sqrt |hH.eigenvalues i| * Real.sqrt |hH.eigenvalues i|) := by ring
                  _ = sgn i * |hH.eigenvalues i| := by rw [hsq]
                  _ = hH.eigenvalues i := by
                        simp only [sgn]
                        split_ifs with h
                        · rw [one_mul, abs_of_nonneg h]
                        · push Not at h; rw [abs_of_neg h]; ring
              exact_mod_cast hreal
            · simp [Matrix.diagonal_apply_ne _ hij]
      _ = H := (spectral_decomp hH).symm
  have hfA : frobSq A = hermTraceNorm hH := by
    rw [← trace_conjTranspose_mul_re_eq_frobSq]
    have hAA : Aᴴ * A = Matrix.diagonal (fun i => ((|hH.eigenvalues i| : ℝ) : ℂ)) := by
      simp only [A, Matrix.conjTranspose_mul, Matrix.diagonal_conjTranspose]
      rw [Matrix.mul_assoc, ← Matrix.mul_assoc (eigU hH)ᴴ (eigU hH), eigU_conjTranspose_mul,
        Matrix.one_mul]
      ext i j
      by_cases hij : i = j
      · subst hij
        simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq, Pi.star_apply,
          Complex.star_def, Complex.conj_ofReal]
        exact_mod_cast Real.mul_self_sqrt (abs_nonneg (hH.eigenvalues i))
      · simp [hij]
    rw [hAA, Matrix.trace_diagonal, Complex.re_sum]
    simp [hermTraceNorm]
  have hfB : frobSq B = hermTraceNorm hH := by
    rw [← trace_conjTranspose_mul_re_eq_frobSq]
    have hBB : Bᴴ * B = Matrix.diagonal (fun i => ((|hH.eigenvalues i| : ℝ) : ℂ)) := by
      simp only [B, Matrix.conjTranspose_mul, Matrix.diagonal_conjTranspose]
      rw [Matrix.mul_assoc, ← Matrix.mul_assoc (eigU hH)ᴴ (eigU hH), eigU_conjTranspose_mul,
        Matrix.one_mul]
      ext i j
      by_cases hij : i = j
      · subst hij
        simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq, Pi.star_apply,
          Complex.star_def, Complex.conj_ofReal]
        have hreal : (sgn i * Real.sqrt |hH.eigenvalues i|) * (sgn i * Real.sqrt |hH.eigenvalues i|) =
            |hH.eigenvalues i| := by
          have hs2 : sgn i * sgn i = 1 := by simp only [sgn]; split_ifs <;> norm_num
          calc
            _ = (sgn i * sgn i) * (Real.sqrt |hH.eigenvalues i| * Real.sqrt |hH.eigenvalues i|) := by ring
            _ = |hH.eigenvalues i| := by rw [hs2, one_mul, Real.mul_self_sqrt (abs_nonneg _)]
        exact_mod_cast hreal
      · simp [hij]
    rw [hBB, Matrix.trace_diagonal, Complex.re_sum]
    simp [hermTraceNorm]
  have htr : (X * H).trace = (Bᴴ * (X * A)).trace := by
    rw [← hAB, ← Matrix.mul_assoc, Matrix.trace_mul_comm]
  rw [htr]
  calc
    ‖(Bᴴ * (X * A)).trace‖ ≤ Real.sqrt (frobSq B) * Real.sqrt (frobSq (X * A)) :=
      hs_cauchy_schwarz B (X * A)
    _ ≤ Real.sqrt (frobSq B) * Real.sqrt (frobSq A) :=
      mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hX A)) (Real.sqrt_nonneg _)
    _ = hermTraceNorm hH := by
      rw [hfA, hfB, Real.mul_self_sqrt (hermTraceNorm_nonneg hH)]

/-- **Exact Schatten-1 Trace-Norm Bridge Theorem**:
Any uniform bound `B` over left contractions `X` immediately bounds the literal spectral
Schatten-1 trace norm `hermTraceNorm hH ≤ B`! -/
theorem hermTraceNorm_le_of_contraction_bound {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ}
    (hH : H.IsHermitian) {B : ℝ}
    (hB : ∀ X : Matrix (Fin d) (Fin d) ℂ, IsLeftContraction X → ‖(X * H).trace‖ ≤ B) :
    hermTraceNorm hH ≤ B := by
  rw [← norm_trace_hermSign_mul hH]
  exact hB (hermSign hH) (hermSign_isLeftContraction hH)

/-- **Triangle Inequality for `hermTraceNorm`**. -/
theorem hermTraceNorm_add_le {d : ℕ} {A B : Matrix (Fin d) (Fin d) ℂ}
    (hA : A.IsHermitian) (hB : B.IsHermitian) (hAB : (A + B).IsHermitian) :
    hermTraceNorm hAB ≤ hermTraceNorm hA + hermTraceNorm hB := by
  refine hermTraceNorm_le_of_contraction_bound hAB fun X hX => ?_
  rw [Matrix.mul_add, Matrix.trace_add]
  exact le_trans (norm_add_le _ _)
    (add_le_add (dual_contraction_le_hermTraceNorm hA hX) (dual_contraction_le_hermTraceNorm hB hX))

/-- **Multi-Kraus Gentle Measurement Lemma in Literal Schatten-1 Trace Norm**. -/
theorem multi_kraus_gentle_measurement_traceNorm {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (R P : Matrix (Fin d) (Fin d) ℂ)
    (hPh : P.IsHermitian) (hPid : P * P = P)
    (hDiff : ((∑ α : Fin r, (K α * R) * (K α * R)ᴴ) -
      P * (∑ α : Fin r, (K α * R) * (K α * R)ᴴ) * P).IsHermitian) :
    hermTraceNorm hDiff ≤
      2 * Real.sqrt ((∑ α : Fin r, frobSq (K α * R)) *
        (∑ α : Fin r, frobSq ((1 - P) * (K α * R)))) := by
  refine hermTraceNorm_le_of_contraction_bound hDiff fun X hX => ?_
  set A : Fin r → Matrix (Fin d) (Fin d) ℂ := fun α => K α * R
  have hdecomp : (∑ α : Fin r, A α * (A α)ᴴ) - P * (∑ α : Fin r, A α * (A α)ᴴ) * P =
      ∑ α : Fin r, (((1 - P) * A α) * (A α)ᴴ + (P * A α) * ((1 - P) * A α)ᴴ) := by
    rw [Matrix.mul_sum, Matrix.sum_mul, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun α _ => ?_
    have h1Ph : (1 - P)ᴴ = 1 - P := by
      rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh.eq]
    rw [Matrix.conjTranspose_mul (1 - P) (A α), h1Ph]
    noncomm_ring
  rw [hdecomp, Matrix.mul_sum, Matrix.trace_sum]
  have hstep : ‖∑ α : Fin r, (X * (((1 - P) * A α) * (A α)ᴴ + (P * A α) * ((1 - P) * A α)ᴴ)).trace‖ ≤
      ∑ α : Fin r, 2 * (Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α))) := by
    refine le_trans (norm_sum_le _ _) (Finset.sum_le_sum fun α _ => ?_)
    rw [Matrix.mul_add, Matrix.trace_add]
    have ht1 : ‖(X * (((1 - P) * A α) * (A α)ᴴ)).trace‖ ≤
        Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α)) := by
      have hrw : (X * (((1 - P) * A α) * (A α)ᴴ)).trace = ((A α)ᴴ * (X * ((1 - P) * A α))).trace := by
        rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
      rw [hrw]
      calc
        ‖((A α)ᴴ * (X * ((1 - P) * A α))).trace‖
            ≤ Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq (X * ((1 - P) * A α))) :=
              hs_cauchy_schwarz (A α) (X * ((1 - P) * A α))
        _ ≤ Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α)) :=
              mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hX ((1 - P) * A α))) (Real.sqrt_nonneg _)
    have ht2 : ‖(X * ((P * A α) * ((1 - P) * A α)ᴴ)).trace‖ ≤
        Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α)) := by
      have hrw : (X * ((P * A α) * ((1 - P) * A α)ᴴ)).trace =
          (((1 - P) * A α)ᴴ * (X * (P * A α))).trace := by
        rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
      rw [hrw]
      have hpyth : frobSq (P * A α) ≤ frobSq (A α) := by
        linarith [frobSq_projector_pythagoras P (A α) hPh hPid, frobSq_nonneg ((1 - P) * A α)]
      calc
        ‖(((1 - P) * A α)ᴴ * (X * (P * A α))).trace‖
            ≤ Real.sqrt (frobSq ((1 - P) * A α)) * Real.sqrt (frobSq (X * (P * A α))) :=
              hs_cauchy_schwarz ((1 - P) * A α) (X * (P * A α))
        _ ≤ Real.sqrt (frobSq ((1 - P) * A α)) * Real.sqrt (frobSq (P * A α)) :=
              mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hX (P * A α))) (Real.sqrt_nonneg _)
        _ ≤ Real.sqrt (frobSq ((1 - P) * A α)) * Real.sqrt (frobSq (A α)) :=
              mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hpyth) (Real.sqrt_nonneg _)
        _ = Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α)) := mul_comm _ _
    linarith [norm_add_le (X * (((1 - P) * A α) * (A α)ᴴ)).trace
      (X * ((P * A α) * ((1 - P) * A α)ᴴ)).trace]
  have hcs_sq : (∑ α : Fin r, Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α))) ^ 2 ≤
      (∑ α : Fin r, (Real.sqrt (frobSq (A α))) ^ 2) *
      (∑ α : Fin r, (Real.sqrt (frobSq ((1 - P) * A α))) ^ 2) :=
    Finset.sum_mul_sq_le_sq_mul_sq Finset.univ _ _
  have hsq1 : (∑ α : Fin r, (Real.sqrt (frobSq (A α))) ^ 2) = ∑ α : Fin r, frobSq (A α) :=
    Finset.sum_congr rfl fun α _ => Real.sq_sqrt (frobSq_nonneg (A α))
  have hsq2 : (∑ α : Fin r, (Real.sqrt (frobSq ((1 - P) * A α))) ^ 2) =
      ∑ α : Fin r, frobSq ((1 - P) * A α) :=
    Finset.sum_congr rfl fun α _ => Real.sq_sqrt (frobSq_nonneg ((1 - P) * A α))
  rw [hsq1, hsq2] at hcs_sq
  have hcs : ∑ α : Fin r, Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α)) ≤
      Real.sqrt ((∑ α : Fin r, frobSq (A α)) * (∑ α : Fin r, frobSq ((1 - P) * A α))) :=
    Real.le_sqrt_of_sq_le hcs_sq
  calc
    ‖∑ α : Fin r, (X * (((1 - P) * A α) * (A α)ᴴ + (P * A α) * ((1 - P) * A α)ᴴ)).trace‖
        ≤ ∑ α : Fin r, 2 * (Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α))) := hstep
    _ = 2 * ∑ α : Fin r, Real.sqrt (frobSq (A α)) * Real.sqrt (frobSq ((1 - P) * A α)) := by
          rw [← Finset.mul_sum]
    _ ≤ 2 * Real.sqrt ((∑ α : Fin r, frobSq (A α)) * (∑ α : Fin r, frobSq ((1 - P) * A α))) := by
          linarith

end OSTQD_SUSY_RCPL
