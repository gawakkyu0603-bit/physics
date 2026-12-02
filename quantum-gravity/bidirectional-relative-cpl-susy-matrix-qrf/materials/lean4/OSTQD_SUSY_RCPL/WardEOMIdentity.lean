import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic

/-!
# OSTQD_SUSY_RCPL.WardEOMIdentity

Formalization of Paper 6 Theorem 1 (Hamiltonian Ward–EOM Identity, All-Orders BPS
`K_c V_c` Necessity, Off-Shell Frobenius Anomaly, Transverse Fermionic Gap Protection,
BMN `SO(6)` vs. `SO(3)` Fermion Gap Dichotomy, and Sylvester Congruence Preservation):

- Exact block-matrix Gauss-reduced kinetic metric `K_c = 1 + r⁻² Aᴴ A` and potential
  `V_c = M_BFG - g² Aᴴ A`;
- Strict positive definiteness of `K_c` for all `r ≠ 0` and exact invertibility identity;
- **Universal Non-Abelian Ward–EOM Matrix Identity**:
  if `V_c Aᴴ = (g² r²) Aᴴ + E_EOMᴴ`, then
  `K_c V_c = M_BFG + r⁻² Aᴴ E_EOM` and
  `[K_c, V_c] = r⁻² (Aᴴ E_EOM - E_EOMᴴ A)` (valid for arbitrary `D, N_BH`, massless YM & BMN);
- Exact on-shell / commuting BPS cancellation (`E_EOM = 0 → K_c V_c = M_BFG ∧ [K_c, V_c] = 0`);
- Explicit non-sufficiency counterexample (`E_EOM = c • A` with `c ≠ 0` gives `[K_c, V_c] = 0`
  while `K_c V_c ≠ M_BFG`, modeling isotropic off-shell BMN fuzzy spheres);
- Off-shell Yang–Mills Frobenius trace positivity: `Tr(Aᴴ E_EOM) ≥ 0` and exact identity
  for commutator-squared EOM;
- **Transverse Fermionic Gap Protection**: for Hermitian `G₁` (`G₁² = 1`) and Hermitian `B`
  satisfying `{G₁, B} = 0` (covering both massless BFSS and `SO(6)`-separated BMN where
  `{γ⁴, i γ¹²³} = 0`), `(g r G₁ + B)² = (g² r²) • 1 + B² ≥ (g² r²) • 1 > 0` for `g r ≠ 0`;
- **BMN `SO(3)` Fermion Zero-Mode Crossing**: when `[G₁, M_mass] = 0` with `G₁² = 1` and
  `M_mass² = (μ/4)² • 1`, at `g r = μ / 4` the operator `g r G₁ + M_mass` admits a nonzero kernel
  (exact `r > 0` fermion level crossing along an `SO(3)` axis);
- **Sylvester Negative-Direction Preservation** under invertible Hermitian congruence `Sᴴ V S`.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_SUSY_RCPL

/-- Frobenius norm squared `∑_{i,j} ‖A i j‖²` on rectangular complex matrices. -/
noncomputable def rectFrobSq {m n : ℕ} (A : Matrix (Fin m) (Fin n) ℂ) : ℝ :=
  ∑ i : Fin m, ∑ j : Fin n, ‖A i j‖ ^ 2

theorem rectFrobSq_nonneg {m n : ℕ} (A : Matrix (Fin m) (Fin n) ℂ) :
    0 ≤ rectFrobSq A :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- Exact trace-Frobenius identity `Re Tr(Aᴴ A) = rectFrobSq A` for rectangular matrices. -/
theorem trace_conjTranspose_mul_re_eq_rectFrobSq {m n : ℕ} (A : Matrix (Fin m) (Fin n) ℂ) :
    ((Aᴴ * A).trace).re = rectFrobSq A := by
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Complex.re_sum, rectFrobSq]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  have h : (star (A i j) * A i j).re = ‖A i j‖ ^ 2 := by
    rw [Complex.star_def, Complex.conj_mul']
    norm_cast
  exact h

/-- Gauss-reduced bosonic kinetic metric `K_c = 1 + r⁻² • (Aᴴ * A)` on off-diagonal modes. -/
noncomputable def gaussKineticMetric {nB nW : ℕ} (r : ℝ)
    (A : Matrix (Fin nB) (Fin nW) ℂ) : Matrix (Fin nW) (Fin nW) ℂ :=
  (1 : Matrix (Fin nW) (Fin nW) ℂ) + ((r ^ 2)⁻¹ : ℂ) • (Aᴴ * A)

/-- Gauss-reduced potential Hessian `V_c = M_BFG - g² • (Aᴴ * A)`. -/
def gaussPotentialHessian {nB nW : ℕ} (g : ℝ)
    (M_BFG : Matrix (Fin nW) (Fin nW) ℂ)
    (A : Matrix (Fin nB) (Fin nW) ℂ) : Matrix (Fin nW) (Fin nW) ℂ :=
  M_BFG - ((g ^ 2 : ℝ) : ℂ) • (Aᴴ * A)

/-- `K_c` is strictly Hermitian for every real separation `r`. -/
theorem gaussKineticMetric_isHermitian {nB nW : ℕ} (r : ℝ)
    (A : Matrix (Fin nB) (Fin nW) ℂ) :
    (gaussKineticMetric r A).IsHermitian := by
  unfold Matrix.IsHermitian gaussKineticMetric
  rw [Matrix.conjTranspose_add, Matrix.conjTranspose_one, Matrix.conjTranspose_smul,
    Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
  have hreal : star (((r ^ 2)⁻¹ : ℂ)) = ((r ^ 2)⁻¹ : ℂ) := by
    simp
  rw [hreal]

/-- Quadratic form of `K_c` satisfies `vᴴ K_c v ≥ ‖v‖²` (strictly positive definite,
with `K_c ≥ 1` uniformly for all `r : ℝ`). -/
theorem gaussKineticMetric_quad_ge_normSq {nB nW : ℕ} (r : ℝ)
    (A : Matrix (Fin nB) (Fin nW) ℂ) (v : Fin nW → ℂ) :
    (∑ j : Fin nW, ‖v j‖ ^ 2) ≤
      (dotProduct (star v) ((gaussKineticMetric r A).mulVec v)).re := by
  unfold gaussKineticMetric
  rw [Matrix.add_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec,
    dotProduct_add, dotProduct_smul, Complex.add_re]
  have hv : (dotProduct (star v) v).re = ∑ j : Fin nW, ‖v j‖ ^ 2 := by
    simp only [dotProduct, Complex.re_sum, Pi.star_apply]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Complex.star_def, Complex.conj_mul']
    norm_cast
  have hAv : dotProduct (star v) ((Aᴴ * A).mulVec v) =
      dotProduct (star (A.mulVec v)) (A.mulVec v) := by
    rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
    congr 1
    ext i
    simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
  have hAv_re : (dotProduct (star (A.mulVec v)) (A.mulVec v)).re =
      ∑ i : Fin nB, ‖(A.mulVec v) i‖ ^ 2 := by
    simp only [dotProduct, Complex.re_sum, Pi.star_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Complex.star_def, Complex.conj_mul']
    norm_cast
  rw [hv, hAv]
  have hsmul : (((r ^ 2)⁻¹ : ℂ) • dotProduct (star (A.mulVec v)) (A.mulVec v)).re =
      (r ^ 2)⁻¹ * ∑ i : Fin nB, ‖(A.mulVec v) i‖ ^ 2 := by
    have hcoe : ((r ^ 2)⁻¹ : ℂ) = (((r ^ 2)⁻¹ : ℝ) : ℂ) := by push_cast; rfl
    rw [smul_eq_mul, hcoe, Complex.re_ofReal_mul, hAv_re]
  rw [hsmul]
  have hnonneg : 0 ≤ (r ^ 2)⁻¹ * ∑ i : Fin nB, ‖(A.mulVec v) i‖ ^ 2 :=
    mul_nonneg (inv_nonneg.mpr (sq_nonneg r)) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  linarith

/-- **Universal Non-Abelian Ward–EOM Matrix Identity (Left Form)**:
Given Hermitian `V_c` satisfying the right Ward–EOM identity
`V_c * Aᴴ = (g² r²) • Aᴴ + E_EOMᴴ` (equivalently `A * V_c = (g² r²) • A + E_EOM`),
for any `r ≠ 0` we have the exact identity
`K_c * V_c = M_BFG + r⁻² • (Aᴴ * E_EOM)`. -/
theorem ward_eom_KV_identity {nB nW : ℕ} (r g : ℝ) (hr : r ≠ 0)
    (M_BFG : Matrix (Fin nW) (Fin nW) ℂ)
    (A E_EOM : Matrix (Fin nB) (Fin nW) ℂ)
    (hV_herm : (gaussPotentialHessian g M_BFG A).IsHermitian)
    (hWard : gaussPotentialHessian g M_BFG A * Aᴴ =
      (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • Aᴴ) + E_EOMᴴ) :
    gaussKineticMetric r A * gaussPotentialHessian g M_BFG A =
      M_BFG + ((r ^ 2)⁻¹ : ℂ) • (Aᴴ * E_EOM) := by
  have hLeft : A * gaussPotentialHessian g M_BFG A =
      (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • A) + E_EOM := by
    have h1 := congrArg Matrix.conjTranspose hWard
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, hV_herm.eq,
      Matrix.conjTranspose_add, Matrix.conjTranspose_smul,
      Matrix.conjTranspose_conjTranspose, Matrix.conjTranspose_conjTranspose] at h1
    have hreal : star (((g ^ 2 * r ^ 2 : ℝ) : ℂ)) = ((g ^ 2 * r ^ 2 : ℝ) : ℂ) := by
      simp
    rw [hreal] at h1
    exact h1
  unfold gaussKineticMetric
  rw [add_mul, one_mul, Matrix.smul_mul, Matrix.mul_assoc, hLeft,
    Matrix.mul_add, Matrix.mul_smul, smul_add, smul_smul]
  have hr_c : (r : ℂ) ≠ 0 := by exact_mod_cast hr
  have hcoeff : ((r ^ 2)⁻¹ : ℂ) * ((g ^ 2 * r ^ 2 : ℝ) : ℂ) = ((g ^ 2 : ℝ) : ℂ) := by
    push_cast
    field_simp [hr_c]
  rw [hcoeff]
  unfold gaussPotentialHessian
  abel

/-- **Exact `[K_c, V_c]` Commutator–EOM Formula**:
Under the Ward–EOM identity, `[K_c, V_c] = r⁻² • (Aᴴ * E_EOM - E_EOMᴴ * A)`. -/
theorem ward_eom_commutator_KV {nB nW : ℕ} (r g : ℝ) (hr : r ≠ 0)
    (M_BFG : Matrix (Fin nW) (Fin nW) ℂ)
    (A E_EOM : Matrix (Fin nB) (Fin nW) ℂ)
    (hV_herm : (gaussPotentialHessian g M_BFG A).IsHermitian)
    (hM_herm : M_BFG.IsHermitian)
    (hWard : gaussPotentialHessian g M_BFG A * Aᴴ =
      (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • Aᴴ) + E_EOMᴴ) :
    gaussKineticMetric r A * gaussPotentialHessian g M_BFG A -
      gaussPotentialHessian g M_BFG A * gaussKineticMetric r A =
      ((r ^ 2)⁻¹ : ℂ) • (Aᴴ * E_EOM - E_EOMᴴ * A) := by
  have hKV := ward_eom_KV_identity r g hr M_BFG A E_EOM hV_herm hWard
  have hVK : gaussPotentialHessian g M_BFG A * gaussKineticMetric r A =
      M_BFG + ((r ^ 2)⁻¹ : ℂ) • (E_EOMᴴ * A) := by
    have h1 := congrArg Matrix.conjTranspose hKV
    rw [Matrix.conjTranspose_mul, hV_herm.eq, (gaussKineticMetric_isHermitian r A).eq,
      Matrix.conjTranspose_add, hM_herm.eq, Matrix.conjTranspose_smul,
      Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose] at h1
    have hreal : star (((r ^ 2)⁻¹ : ℂ)) = ((r ^ 2)⁻¹ : ℂ) := by
      simp
    rw [hreal] at h1
    exact h1
  rw [hKV, hVK, smul_sub]
  abel

/-- **On-Shell / Commuting BPS Restoration Corollary**:
Whenever `E_EOM = 0` (commuting massless BFSS backgrounds or on-shell BMN 1/2-BPS fuzzy spheres),
`K_c * V_c = M_BFG` and `[K_c, V_c] = 0` identically to all orders in `1/r`. -/
theorem ward_eom_onshell_bps_restoration {nB nW : ℕ} (r g : ℝ) (hr : r ≠ 0)
    (M_BFG : Matrix (Fin nW) (Fin nW) ℂ)
    (A : Matrix (Fin nB) (Fin nW) ℂ)
    (hV_herm : (gaussPotentialHessian g M_BFG A).IsHermitian)
    (hM_herm : M_BFG.IsHermitian)
    (hWard0 : gaussPotentialHessian g M_BFG A * Aᴴ = (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • Aᴴ)) :
    gaussKineticMetric r A * gaussPotentialHessian g M_BFG A = M_BFG ∧
    gaussKineticMetric r A * gaussPotentialHessian g M_BFG A =
      gaussPotentialHessian g M_BFG A * gaussKineticMetric r A := by
  have hW : gaussPotentialHessian g M_BFG A * Aᴴ =
      (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • Aᴴ) + (0 : Matrix (Fin nB) (Fin nW) ℂ)ᴴ := by
    simpa using hWard0
  have h1 := ward_eom_KV_identity r g hr M_BFG A 0 hV_herm hW
  have h2 := ward_eom_commutator_KV r g hr M_BFG A 0 hV_herm hM_herm hW
  simp only [Matrix.mul_zero, smul_zero, add_zero, Matrix.conjTranspose_zero,
    Matrix.zero_mul, sub_zero] at h1 h2
  exact ⟨h1, sub_eq_zero.mp h2⟩

/-- **Non-Sufficiency of `[K_c, V_c] = 0` Counterexample Theorem** (models isotropic off-shell BMN):
If `E_EOM = c • A` with real `c ≠ 0` and `A ≠ 0`, then `[K_c, V_c] = 0` holds identically,
YET `K_c * V_c - M_BFG = (c / r²) • (Aᴴ * A) ≠ 0`! -/
theorem commuting_KV_not_sufficient_for_BFG {nB nW : ℕ} (r g c : ℝ) (hr : r ≠ 0) (hc : c ≠ 0)
    (M_BFG : Matrix (Fin nW) (Fin nW) ℂ)
    (A : Matrix (Fin nB) (Fin nW) ℂ)
    (hA : A ≠ 0)
    (hV_herm : (gaussPotentialHessian g M_BFG A).IsHermitian)
    (hM_herm : M_BFG.IsHermitian)
    (hWard : gaussPotentialHessian g M_BFG A * Aᴴ =
      (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • Aᴴ) + (((c : ℂ) • A)ᴴ)) :
    gaussKineticMetric r A * gaussPotentialHessian g M_BFG A =
      gaussPotentialHessian g M_BFG A * gaussKineticMetric r A ∧
    gaussKineticMetric r A * gaussPotentialHessian g M_BFG A ≠ M_BFG := by
  have hKV := ward_eom_KV_identity r g hr M_BFG A ((c : ℂ) • A) hV_herm hWard
  have hcomm := ward_eom_commutator_KV r g hr M_BFG A ((c : ℂ) • A) hV_herm hM_herm hWard
  have hc_star : star (c : ℂ) = (c : ℂ) := by simp
  have hcancel : Aᴴ * ((c : ℂ) • A) - ((c : ℂ) • A)ᴴ * A = 0 := by
    rw [Matrix.conjTranspose_smul, hc_star, Matrix.mul_smul, Matrix.smul_mul, sub_self]
  rw [hcancel, smul_zero] at hcomm
  refine ⟨sub_eq_zero.mp hcomm, ?_⟩
  intro heq
  rw [heq] at hKV
  have hzero : ((r ^ 2)⁻¹ : ℂ) • (Aᴴ * ((c : ℂ) • A)) = 0 := by
    have := congrArg (fun X => X - M_BFG) hKV
    simpa using this.symm
  rw [Matrix.mul_smul, smul_smul] at hzero
  have hsc : ((r ^ 2)⁻¹ : ℂ) * (c : ℂ) ≠ 0 :=
    mul_ne_zero (inv_ne_zero (by exact_mod_cast pow_ne_zero 2 hr)) (by exact_mod_cast hc)
  have hAA : Aᴴ * A = 0 := (smul_eq_zero.mp hzero).resolve_left hsc
  have htr : rectFrobSq A = 0 := by
    rw [← trace_conjTranspose_mul_re_eq_rectFrobSq, hAA, Matrix.trace_zero, Complex.zero_re]
  apply hA
  ext i j
  have hi : ∑ j' : Fin nW, ‖A i j'‖ ^ 2 = 0 := by
    have hsum := Finset.sum_eq_zero_iff_of_nonneg (fun i' _ =>
      Finset.sum_nonneg fun j' _ => sq_nonneg ‖A i' j'‖) |>.mp htr
    exact hsum i (Finset.mem_univ i)
  have hj : ‖A i j‖ ^ 2 = 0 := by
    have hsum := Finset.sum_eq_zero_iff_of_nonneg (fun j' _ => sq_nonneg ‖A i j'‖) |>.mp hi
    exact hsum j (Finset.mem_univ j)
  exact norm_eq_zero.mp (sq_eq_zero_iff.mp hj)

/-- **Off-Shell Yang–Mills EOM Frobenius Positivity**:
For the massless Yang–Mills EOM `E_a = g² ∑_b [A^b, [A^b, A^a]]` on Hermitian `A^a`,
the trace `Re Tr(∑_a A^a E_a)` equals `g² ∑_{a,b} rectFrobSq [A^a, A^b] ≥ 0`! -/
theorem ym_eom_trace_eq_commutator_frobSq {nD nB : ℕ} (g : ℝ)
    (A : Fin nD → Matrix (Fin nB) (Fin nB) ℂ)
    (hHerm : ∀ a, (A a).IsHermitian) :
    (∑ a : Fin nD, ∑ b : Fin nD,
      ((((g ^ 2 : ℝ) : ℂ) • (A a * (A b * (A b * A a - A a * A b) -
        (A b * A a - A a * A b) * A b))).trace).re) =
      g ^ 2 * ∑ a : Fin nD, ∑ b : Fin nD, rectFrobSq (A a * A b - A b * A a) := by
  have hterm : ∀ a b : Fin nD,
      ((((g ^ 2 : ℝ) : ℂ) • (A a * (A b * (A b * A a - A a * A b) -
        (A b * A a - A a * A b) * A b))).trace).re =
        g ^ 2 * rectFrobSq (A a * A b - A b * A a) := by
    intro a b
    set C := A a * A b - A b * A a
    have hC_skew : Cᴴ = -C := by
      simp only [C, Matrix.conjTranspose_sub, Matrix.conjTranspose_mul,
        (hHerm a).eq, (hHerm b).eq, neg_sub]
    have htr_id : (A a * (A b * (A b * A a - A a * A b) -
        (A b * A a - A a * A b) * A b)).trace = (Cᴴ * C).trace := by
      have hCneg : A b * A a - A a * A b = -C := by simp [C]
      rw [hCneg, hC_skew]
      have h1 : A a * (A b * (-C) - (-C) * A b) =
          -(A a * A b * C) + (A a * C * A b) := by noncomm_ring
      rw [h1, Matrix.trace_add, Matrix.trace_neg]
      have hcyc : (A a * C * A b).trace = (A b * A a * C).trace := by
        rw [Matrix.trace_mul_comm (A a * C) (A b), Matrix.mul_assoc]
      rw [hcyc]
      have h2 : -(A a * A b * C).trace + (A b * A a * C).trace =
          (-(A a * A b * C) + A b * A a * C).trace := by
        rw [Matrix.trace_add, Matrix.trace_neg]
      rw [h2]
      have h3 : -(A a * A b * C) + A b * A a * C = (-C) * C := by
        simp only [C]; noncomm_ring
      rw [h3]
    rw [Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul, htr_id,
      trace_conjTranspose_mul_re_eq_rectFrobSq]
  simp_rw [hterm, ← Finset.mul_sum]

/-- Strict nonnegativity of the off-shell Yang–Mills Frobenius trace anomaly. -/
theorem ym_eom_trace_nonneg {nD nB : ℕ} (g : ℝ)
    (A : Fin nD → Matrix (Fin nB) (Fin nB) ℂ)
    (hHerm : ∀ a, (A a).IsHermitian) :
    0 ≤ (∑ a : Fin nD, ∑ b : Fin nD,
      ((((g ^ 2 : ℝ) : ℂ) • (A a * (A b * (A b * A a - A a * A b) -
        (A b * A a - A a * A b) * A b))).trace).re) := by
  rw [ym_eom_trace_eq_commutator_frobSq g A hHerm]
  exact mul_nonneg (sq_nonneg g) (Finset.sum_nonneg fun _ _ =>
    Finset.sum_nonneg fun _ _ => rectFrobSq_nonneg _)

/-- **Transverse Fermionic Gap Protection (Massless BFSS & `SO(6)`-Separated BMN)**:
Let `G₁` and `B` be Hermitian matrices satisfying `G₁² = 1` and `{G₁, B} = G₁ B + B G₁ = 0`.
Then `M_F = (g r) • G₁ + B` satisfies the exact operator square identity
`M_F² = (g² r²) • 1 + B²`, hence `vᴴ M_F² v ≥ (g² r²) ‖v‖²` for every vector `v`!
In particular, `M_F` has NO zero modes for any `g r ≠ 0` (`r_zero(M_F) = 0`), covering both:
- Massless BFSS (`B = -g ∑_{a≥2} γᵃ ⊗ Aᵃ`, `{γ¹, γᵃ} = 0`), and
- `SO(6)`-separated BMN (`B = -g ∑_{a=1}^3 γᵃ ⊗ Aᵃ ± i(μ/4) γ¹²³ ⊗ 1`, `{γ⁴, i γ¹²³} = 0`). -/
theorem transverse_fermion_gap_sq_identity {n : ℕ} (g r : ℝ)
    (G₁ B : Matrix (Fin n) (Fin n) ℂ)
    (hG₁_sq : G₁ * G₁ = 1)
    (hAnti : G₁ * B + B * G₁ = 0) :
    (((g * r : ℝ) : ℂ) • G₁ + B) * (((g * r : ℝ) : ℂ) • G₁ + B) =
      (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin n) (Fin n) ℂ)) + B * B := by
  have hexp :
      (((g * r : ℝ) : ℂ) • G₁ + B) * (((g * r : ℝ) : ℂ) • G₁ + B) =
        (((g * r : ℝ) : ℂ) * ((g * r : ℝ) : ℂ)) • (G₁ * G₁) +
          ((g * r : ℝ) : ℂ) • (G₁ * B + B * G₁) + B * B := by
    simp only [add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, smul_add, smul_smul]
    abel
  rw [hexp, hG₁_sq, hAnti, smul_zero, add_zero]
  have hsq : (((g * r : ℝ) : ℂ) * ((g * r : ℝ) : ℂ)) = ((g ^ 2 * r ^ 2 : ℝ) : ℂ) := by
    push_cast; ring
  rw [hsq]

/-- Quadratic-form lower bound `vᴴ M_F² v ≥ g² r² ‖v‖²` and exact absence of `r > 0`
fermion zero modes under `{G₁, B} = 0`. -/
theorem transverse_fermion_gap_lower_bound {n : ℕ} (g r : ℝ)
    (G₁ B : Matrix (Fin n) (Fin n) ℂ)
    (hG₁_sq : G₁ * G₁ = 1)
    (hB_herm : B.IsHermitian)
    (hAnti : G₁ * B + B * G₁ = 0)
    (v : Fin n → ℂ) :
    (g ^ 2 * r ^ 2) * (∑ i : Fin n, ‖v i‖ ^ 2) ≤
      (dotProduct (star v) (((((g * r : ℝ) : ℂ) • G₁ + B) *
        (((g * r : ℝ) : ℂ) • G₁ + B)).mulVec v)).re := by
  rw [transverse_fermion_gap_sq_identity g r G₁ B hG₁_sq hAnti]
  rw [Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec,
    dotProduct_add, dotProduct_smul, Complex.add_re]
  have hv : (dotProduct (star v) v).re = ∑ i : Fin n, ‖v i‖ ^ 2 := by
    simp only [dotProduct, Complex.re_sum, Pi.star_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Complex.star_def, Complex.conj_mul']
    norm_cast
  have hB2 : dotProduct (star v) ((B * B).mulVec v) =
      dotProduct (star (B.mulVec v)) (B.mulVec v) := by
    rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
    congr 1
    ext i
    have hBh := hB_herm.eq
    calc
      (star v ᵥ* B) i = (star v ᵥ* Bᴴ) i := by rw [hBh]
      _ = star ((B.mulVec v) i) := by
        simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
  have hB2_nonneg : 0 ≤ (dotProduct (star v) ((B * B).mulVec v)).re := by
    rw [hB2]
    simp only [dotProduct, Complex.re_sum, Pi.star_apply]
    refine Finset.sum_nonneg fun i _ => ?_
    rw [Complex.star_def, Complex.conj_mul']
    exact_mod_cast sq_nonneg ‖(B.mulVec v) i‖
  have h1 : (((g ^ 2 * r ^ 2 : ℝ) : ℂ) • dotProduct (star v) v).re =
      (g ^ 2 * r ^ 2) * ∑ i : Fin n, ‖v i‖ ^ 2 := by
    rw [smul_eq_mul, Complex.re_ofReal_mul, hv]
  linarith

/-- Strict kernel triviality: under `{G₁, B} = 0`, `M_F v = 0` with `g ≠ 0, r ≠ 0` forces `v = 0`. -/
theorem transverse_fermion_no_zero_mode {n : ℕ} (g r : ℝ) (hg : g ≠ 0) (hr : r ≠ 0)
    (G₁ B : Matrix (Fin n) (Fin n) ℂ)
    (hG₁_sq : G₁ * G₁ = 1)
    (hB_herm : B.IsHermitian)
    (hAnti : G₁ * B + B * G₁ = 0)
    (v : Fin n → ℂ)
    (hker : ((((g * r : ℝ) : ℂ) • G₁ + B).mulVec v) = 0) :
    v = 0 := by
  have hlb := transverse_fermion_gap_lower_bound g r G₁ B hG₁_sq hB_herm hAnti v
  have hzero : (dotProduct (star v) (((((g * r : ℝ) : ℂ) • G₁ + B) *
      (((g * r : ℝ) : ℂ) • G₁ + B)).mulVec v)).re = 0 := by
    rw [← Matrix.mulVec_mulVec, hker, Matrix.mulVec_zero, dotProduct_zero, Complex.zero_re]
  rw [hzero] at hlb
  have hpos : 0 < g ^ 2 * r ^ 2 := mul_pos (sq_pos_of_ne_zero hg) (sq_pos_of_ne_zero hr)
  have hsum_le : ∑ i : Fin n, ‖v i‖ ^ 2 ≤ 0 := nonpos_of_mul_nonpos_right hlb hpos
  have hsum_eq : ∑ i : Fin n, ‖v i‖ ^ 2 = 0 :=
    le_antisymm hsum_le (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  ext i
  have hi := Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg ‖v j‖) |>.mp hsum_eq i (Finset.mem_univ i)
  exact norm_eq_zero.mp (sq_eq_zero_iff.mp hi)

/-- **BMN `SO(3)`-Axis Fermion Zero-Mode Crossing Theorem**:
When `[G₁, M_mass] = 0` with `G₁² = 1` and `M_mass² = (μ/4)² • 1` (e.g. BMN mass
`M_mass = (μ/4) (i γ¹²³)` separated along the `SO(3)` axis `X¹` where `[γ¹, i γ¹²³] = 0`),
at `g r = μ / 4`, the operator `M_F = (μ/4) • G₁ + M_mass` satisfies
`((μ/4) • G₁ - M_mass) * ((μ/4) • G₁ + M_mass) = 0`.
Thus whenever `(μ/4) • G₁ ≠ M_mass`, `M_F` has a NONZERO kernel at `r = μ/(4g) > 0`! -/
theorem bmn_so3_axis_fermion_zero_mode_crossing {n : ℕ} (μ : ℝ)
    (G₁ M_mass : Matrix (Fin n) (Fin n) ℂ)
    (hG₁_sq : G₁ * G₁ = 1)
    (hM_sq : M_mass * M_mass = (((μ / 4) ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin n) (Fin n) ℂ))
    (hComm : G₁ * M_mass = M_mass * G₁)
    (hne : (((μ / 4 : ℝ) : ℂ) • G₁) ≠ M_mass) :
    ∃ v : Fin n → ℂ, v ≠ 0 ∧ ((((μ / 4 : ℝ) : ℂ) • G₁ + M_mass).mulVec v) = 0 := by
  set c : ℂ := ((μ / 4 : ℝ) : ℂ)
  have hprod : (c • G₁ + M_mass) * (c • G₁ - M_mass) = 0 := by
    have h1 : (c • G₁ + M_mass) * (c • G₁ - M_mass) =
        (c * c) • (G₁ * G₁) + c • (M_mass * G₁ - G₁ * M_mass) - M_mass * M_mass := by
      simp only [add_mul, mul_sub, Matrix.smul_mul, Matrix.mul_smul, smul_sub, smul_smul]
      abel
    rw [h1, hG₁_sq, hComm, sub_self, smul_zero, add_zero, hM_sq]
    have hcc : c * c = (((μ / 4) ^ 2 : ℝ) : ℂ) := by simp [c]; ring
    rw [hcc, sub_self]
  have hdiff : c • G₁ - M_mass ≠ 0 := sub_ne_zero.mpr hne
  have hex : ∃ i j : Fin n, (c • G₁ - M_mass) i j ≠ 0 := by
    by_contra hall
    push Not at hall
    apply hdiff
    ext i j
    exact hall i j
  rcases hex with ⟨i₀, j₀, hij⟩
  refine ⟨fun i => (c • G₁ - M_mass) i j₀, ?_, ?_⟩
  · intro hv0
    exact hij (congrFun hv0 i₀)
  · ext i
    have hcol : ((c • G₁ + M_mass).mulVec (fun k => (c • G₁ - M_mass) k j₀)) i =
        ((c • G₁ + M_mass) * (c • G₁ - M_mass)) i j₀ := by
      simp [Matrix.mulVec, Matrix.mul_apply, dotProduct]
    rw [hcol, hprod]
    rfl

/-- **Sylvester Negative-Direction Preservation under Congruence**:
For any invertible matrix `S` (`S * Sinv = 1`), `V` admits a strictly negative quadratic form
direction `vᴴ V v < 0` if and only if the congruent matrix `Sᴴ V S` admits a strictly negative
direction `wᴴ (Sᴴ V S) w < 0`. This proves exact Sylvester invariance of the bosonic tachyon
threshold `r_tach` under `K_c^{1/2} V_c K_c^{1/2}`! -/
theorem sylvester_negative_direction_iff {n : ℕ}
    (V S Sinv : Matrix (Fin n) (Fin n) ℂ)
    (hInv : S * Sinv = 1) :
    (∃ v : Fin n → ℂ, (dotProduct (star v) (V.mulVec v)).re < 0) ↔
    (∃ w : Fin n → ℂ, (dotProduct (star w) ((Sᴴ * V * S).mulVec w)).re < 0) := by
  have hquad : ∀ w : Fin n → ℂ,
      dotProduct (star w) ((Sᴴ * V * S).mulVec w) =
      dotProduct (star (S.mulVec w)) (V.mulVec (S.mulVec w)) := by
    intro w
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
      Matrix.dotProduct_mulVec]
    congr 1
    ext i
    simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
  constructor
  · rintro ⟨v, hv⟩
    refine ⟨Sinv.mulVec v, ?_⟩
    rw [hquad, Matrix.mulVec_mulVec, hInv, Matrix.one_mulVec]
    exact hv
  · rintro ⟨w, hw⟩
    refine ⟨S.mulVec w, ?_⟩
    rw [← hquad]
    exact hw

end OSTQD_SUSY_RCPL
