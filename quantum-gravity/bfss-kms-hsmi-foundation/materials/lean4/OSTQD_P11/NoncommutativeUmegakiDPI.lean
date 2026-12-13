import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic

/-!
# OSTQD_P11.NoncommutativeUmegakiDPI

Machine-checked finite-dimensional noncommutative matrix-analysis and quantum-information cores
on `Matrix ι ι ℂ` (zero commutativity assumptions, strictly positive-definite inputs):
1. Basis-independent spectral matrix logarithm `matLog` and unitary equivariance.
2. Continuous resolvent integral representation `lim_{R → ∞} ∫_0^R ((1 + t)⁻¹ I - (A + t I)⁻¹) dt = matLog A`,
   noncommutative resolvent operator monotonicity, and Kiefer-Schur perspective joint convexity.
3. Löwner operator monotonicity, operator concavity, and unital CP operator Jensen inequality
   for `matLog`, plus unital CP Kadison-Schwarz inequality.
4. Full noncommutative operator convexity of `A ↦ A * matLog A`, unital CP operator Jensen
   inequality, concavity of von Neumann entropy, and entropy increase under unital CPTP maps.
5. Generalized Klein inequality `Re Tr(ρ - σ) ≤ D(ρ ‖ σ)`, unit-trace non-negativity and exact
   equality characterization `D(ρ ‖ σ) = 0 ↔ ρ = σ`, and unitary invariance.
6. Full noncommutative CPTP Umegaki quantum relative entropy Data Processing Inequality
   `D(Φ(ρ) ‖ Φ(σ)) ≤ D(ρ ‖ σ)` (Petz Hilbert-Schmidt contraction + Kadison-Schwarz + relative
   modular resolvent variational inequality + `R → ∞` integral limit), together with joint
   convexity, projective pinching DPI, and partial-trace DPI.

Honest boundary: all theorems hold on arbitrary finite-dimensional complex matrix algebras
`Matrix ι ι ℂ` with strictly positive-definite (`PosDef`) inputs; infinite-dimensional Type II/III
von Neumann algebras and Araki relative entropy lie outside the current Mathlib4 v4.36.0 scope.
-/

open scoped BigOperators Matrix ComplexOrder
open Complex Matrix Filter Topology

namespace OSTQD_P11.NoncommutativeUmegakiDPI

/-! ### 1. Core Definitions -/

/-- Spectral-theorem matrix logarithm `log A = U diag(log λ_i) Uᴴ` on Hermitian matrices. -/
noncomputable def matLog {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.IsHermitian) : Matrix ι ι ℂ :=
  Unitary.conjStarAlgAut ℂ _ hA.eigenvectorUnitary
    (Matrix.diagonal fun i => (Real.log (hA.eigenvalues i) : ℂ))

/-- Spectral-theorem positive square root `A^{1/2} = U diag(√λ_i) Uᴴ` on Hermitian matrices. -/
noncomputable def matSqrt {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.IsHermitian) : Matrix ι ι ℂ :=
  Unitary.conjStarAlgAut ℂ _ hA.eigenvectorUnitary
    (Matrix.diagonal fun i => (Real.sqrt (hA.eigenvalues i) : ℂ))

/-- Resolvent integrand `(1 + t)⁻¹ I - (A + t I)⁻¹` generating `matLog A` over `t ∈ [0, ∞)`. -/
noncomputable def logIntegrand {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (t : ℝ) : Matrix ι ι ℂ :=
  (((1 + t)⁻¹ : ℝ) : ℂ) • (1 : Matrix ι ι ℂ) - (A + (t : ℂ) • (1 : Matrix ι ι ℂ))⁻¹

/-- Entrywise truncated resolvent integral `∫_0^R ((1 + t)⁻¹ I - (A + t I)⁻¹) dt`. -/
noncomputable def matLogApprox {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (R : ℝ) : Matrix ι ι ℂ :=
  Matrix.of fun i j => ∫ t in (0 : ℝ)..R, logIntegrand A t i j

/-- General finite-dimensional completely positive Kraus channel `Φ(M) = ∑ k, K k * M * (K k)ᴴ`. -/
def krausChannel {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ] {r : ℕ}
    (K : Fin r → Matrix κ ι ℂ) (M : Matrix ι ι ℂ) : Matrix κ κ ℂ :=
  ∑ k : Fin r, K k * M * (K k)ᴴ

/-- Umegaki quantum relative entropy `D(ρ ‖ σ) = Re Tr(ρ (log ρ - log σ))`. -/
noncomputable def quantumRelEnt {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ρ σ : Matrix ι ι ℂ) (hρ : ρ.IsHermitian) (hσ : σ.IsHermitian) : ℝ :=
  (ρ * (matLog ρ hρ - matLog σ hσ)).trace.re

/-- Finite-dimensional von Neumann entropy `S(ρ) = -Re Tr(ρ log ρ)`. -/
noncomputable def vonNeumannEnt {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ρ : Matrix ι ι ℂ) (hρ : ρ.IsHermitian) : ℝ :=
  -((ρ * matLog ρ hρ).trace.re)

/-- Partial trace over the right subsystem `κ` on bipartite matrices `Matrix (ι × κ) (ι × κ) ℂ`. -/
def partialTraceRight {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]
    (M : Matrix (ι × κ) (ι × κ) ℂ) : Matrix ι ι ℂ :=
  Matrix.of fun i i' => ∑ j : κ, M (i, j) (i', j)

/-! ### 2. Private Spectral, Integral, and Block-Positivity Helpers -/

private lemma continuousOn_finset_sum_local {α β E : Type*} [DecidableEq α]
    [TopologicalSpace β] [AddCommMonoid E] [TopologicalSpace E] [ContinuousAdd E]
    (s : Finset α) {S : Set β} (f : α → β → E)
    (hf : ∀ i ∈ s, ContinuousOn (f i) S) :
    ContinuousOn (fun x => ∑ i ∈ s, f i x) S := by
  induction s using Finset.induction_on with
  | empty => simp [continuousOn_const]
  | insert a s ha ih =>
      have h1 := hf a (Finset.mem_insert_self a s)
      have h2 := ih fun i hi => hf i (Finset.mem_insert_of_mem hi)
      have hadd : ContinuousOn (fun x => f a x + ∑ i ∈ s, f i x) S := h1.add h2
      simpa only [Finset.sum_insert ha] using hadd

private lemma tendsto_finset_sum_local {α β E : Type*} [DecidableEq α]
    [AddCommMonoid E] [TopologicalSpace E] [ContinuousAdd E]
    (s : Finset α) {l : Filter β} (f : α → β → E) (c : α → E)
    (hf : ∀ i ∈ s, Tendsto (f i) l (𝓝 (c i))) :
    Tendsto (fun x => ∑ i ∈ s, f i x) l (𝓝 (∑ i ∈ s, c i)) := by
  induction s using Finset.induction_on with
  | empty => simp [tendsto_const_nhds]
  | insert a s ha ih =>
      have h1 := hf a (Finset.mem_insert_self a s)
      have h2 := ih fun i hi => hf i (Finset.mem_insert_of_mem hi)
      simpa only [Finset.sum_insert ha] using h1.add h2

private lemma intervalIntegrable_finset_sum_local {α E : Type*} [DecidableEq α]
    [NormedAddCommGroup E] [NormedSpace ℝ E]
    (s : Finset α) (a b : ℝ) (f : α → ℝ → E)
    (hf : ∀ i ∈ s, IntervalIntegrable (f i) MeasureTheory.volume a b) :
    IntervalIntegrable (fun t => ∑ i ∈ s, f i t) MeasureTheory.volume a b := by
  induction s using Finset.induction_on with
  | empty => simp
  | insert x s hx ih =>
      have h1 := hf x (Finset.mem_insert_self x s)
      have h2 := ih fun i hi => hf i (Finset.mem_insert_of_mem hi)
      simpa only [Finset.sum_insert hx] using h1.add h2

private lemma intervalIntegral_finset_sum_local {α E : Type*} [DecidableEq α]
    [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    (s : Finset α) (a b : ℝ) (f : α → ℝ → E)
    (hf : ∀ i ∈ s, IntervalIntegrable (f i) MeasureTheory.volume a b) :
    (∫ t in a..b, ∑ i ∈ s, f i t) = ∑ i ∈ s, ∫ t in a..b, f i t := by
  induction s using Finset.induction_on with
  | empty => simp
  | insert x s hx ih =>
      have h1 := hf x (Finset.mem_insert_self x s)
      have h2 := intervalIntegrable_finset_sum_local s a b f
        fun i hi => hf i (Finset.mem_insert_of_mem hi)
      simp only [Finset.sum_insert hx]
      rw [intervalIntegral.integral_add h1 h2, ih fun i hi => hf i (Finset.mem_insert_of_mem hi)]

private lemma unitary_mul_conjTranspose {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) : (U : Matrix ι ι ℂ) * (U : Matrix ι ι ℂ)ᴴ = 1 := by
  simpa [Matrix.star_eq_conjTranspose] using Unitary.coe_mul_star_self U

private lemma unitary_conjTranspose_mul {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) : (U : Matrix ι ι ℂ)ᴴ * (U : Matrix ι ι ℂ) = 1 := by
  simpa [Matrix.star_eq_conjTranspose] using Unitary.coe_star_mul_self U

private lemma quantumRelEnt_congr {ι : Type*} [Fintype ι] [DecidableEq ι]
    {ρ₁ ρ₂ σ₁ σ₂ : Matrix ι ι ℂ}
    (hρ₁ : ρ₁.IsHermitian) (hρ₂ : ρ₂.IsHermitian)
    (hσ₁ : σ₁.IsHermitian) (hσ₂ : σ₂.IsHermitian)
    (hρ : ρ₁ = ρ₂) (hσ : σ₁ = σ₂) :
    quantumRelEnt ρ₁ σ₁ hρ₁ hσ₁ = quantumRelEnt ρ₂ σ₂ hρ₂ hσ₂ := by
  subst hρ; subst hσ; rfl

private lemma trace_fromBlocks_local {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A B C D : Matrix ι ι ℂ) :
    (Matrix.fromBlocks A B C D).trace = A.trace + D.trace := by
  simp [Matrix.trace, Matrix.diag_apply, Fintype.sum_sum_type]

private lemma scalar_log_integral (a R : ℝ) (ha : 0 < a) (hR : 0 ≤ R) :
    ∫ t in (0 : ℝ)..R, ((1 + t)⁻¹ - (a + t)⁻¹) =
      Real.log ((1 + R) / (a + R)) + Real.log a := by
  let F : ℝ → ℝ := fun t => Real.log (1 + t) - Real.log (a + t)
  have hderiv : ∀ t ∈ Set.uIcc (0 : ℝ) R, HasDerivAt F ((1 + t)⁻¹ - (a + t)⁻¹) t := by
    intro t ht
    rw [Set.uIcc_of_le hR] at ht
    have h1 : (1 + t) ≠ 0 := by linarith [ht.1]
    have h2 : (a + t) ≠ 0 := by linarith [ht.1]
    have hd1 : HasDerivAt (fun s : ℝ => 1 + s) 1 t := (hasDerivAt_id t).const_add 1
    have hd2 : HasDerivAt (fun s : ℝ => a + s) 1 t := (hasDerivAt_id t).const_add a
    have hl1 : HasDerivAt (fun s : ℝ => Real.log (1 + s)) (1 + t)⁻¹ t := by
      simpa [one_div] using hd1.log h1
    have hl2 : HasDerivAt (fun s : ℝ => Real.log (a + s)) (a + t)⁻¹ t := by
      simpa [one_div] using hd2.log h2
    exact hl1.sub hl2
  have hcont : ContinuousOn (fun t : ℝ => (1 + t)⁻¹ - (a + t)⁻¹) (Set.uIcc 0 R) := by
    intro t ht
    rw [Set.uIcc_of_le hR] at ht
    have h1 : (1 + t) ≠ 0 := by linarith [ht.1]
    have h2 : (a + t) ≠ 0 := by linarith [ht.1]
    exact (((continuousAt_const.add continuousAt_id).inv₀ h1).sub
      ((continuousAt_const.add continuousAt_id).inv₀ h2)).continuousWithinAt
  have hint : IntervalIntegrable (fun t : ℝ => (1 + t)⁻¹ - (a + t)⁻¹) MeasureTheory.volume 0 R :=
    hcont.intervalIntegrable
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  dsimp only [F]
  rw [add_zero, add_zero, Real.log_one, zero_sub, sub_neg_eq_add]
  rw [Real.log_div (by linarith) (by linarith)]

private lemma scalar_log_integral_tendsto (a : ℝ) (ha : 0 < a) :
    Tendsto (fun R : ℝ => ∫ t in (0 : ℝ)..R, ((1 + t)⁻¹ - (a + t)⁻¹)) atTop (𝓝 (Real.log a)) := by
  have hev : (fun R : ℝ => ∫ t in (0 : ℝ)..R, ((1 + t)⁻¹ - (a + t)⁻¹)) =ᶠ[atTop]
      (fun R : ℝ => Real.log ((1 + R) / (a + R)) + Real.log a) := by
    filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
    exact scalar_log_integral a R ha hR
  rw [tendsto_congr' hev]
  have hdiv : Tendsto (fun R : ℝ => (1 + R) / (a + R)) atTop (𝓝 1) := by
    have hev2 : (fun R : ℝ => (1 + R) / (a + R)) =ᶠ[atTop]
        (fun R : ℝ => (R⁻¹ + 1) / (a * R⁻¹ + 1)) := by
      filter_upwards [Filter.eventually_gt_atTop (0 : ℝ)] with R hR
      have hRne : R ≠ 0 := ne_of_gt hR
      have haR : a + R ≠ 0 := by linarith
      have haR' : a * R⁻¹ + 1 ≠ 0 := by positivity
      field_simp [hRne, haR, haR']
    rw [tendsto_congr' hev2]
    have hinv : Tendsto (fun R : ℝ => R⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero
    have hnum : Tendsto (fun R : ℝ => R⁻¹ + 1) atTop (𝓝 (0 + 1)) := hinv.add tendsto_const_nhds
    have hden : Tendsto (fun R : ℝ => a * R⁻¹ + 1) atTop (𝓝 (a * 0 + 1)) :=
      (tendsto_const_nhds.mul hinv).add tendsto_const_nhds
    have h : Tendsto (fun R : ℝ => (R⁻¹ + 1) / (a * R⁻¹ + 1)) atTop
        (𝓝 ((0 + 1) / (a * 0 + 1))) := hnum.div hden (by norm_num)
    simpa using h
  have hlog : Tendsto (fun R : ℝ => Real.log ((1 + R) / (a + R))) atTop (𝓝 (Real.log 1)) :=
    (Real.continuousAt_log one_ne_zero).tendsto.comp hdiv
  simpa [Real.log_one] using hlog.add tendsto_const_nhds

private lemma smul_posSemidef_real {ι : Type*} [Fintype ι] [DecidableEq ι]
    (c : ℝ) (hc : 0 ≤ c) (M : Matrix ι ι ℂ) (hM : M.PosSemidef) :
    ((c : ℂ) • M).PosSemidef := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec] at hM ⊢
  refine ⟨?_, fun x => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, Complex.star_def,
      Complex.conj_ofReal, hM.1.eq]
  · rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    have hcC : (0 : ℂ) ≤ (c : ℂ) := by rw [Complex.le_def]; exact ⟨hc, rfl⟩
    exact mul_nonneg hcC (hM.2 x)

private lemma posDef_add_posDef {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosDef) : (A + B).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hA hB ⊢
  refine ⟨hA.1.add hB.1, fun x hx => ?_⟩
  rw [Matrix.add_mulVec, dotProduct_add]
  exact add_pos (hA.2 hx) (hB.2 hx)

private lemma posDef_add_posSemidef {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosSemidef) : (A + B).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hA ⊢
  rw [Matrix.posSemidef_iff_dotProduct_mulVec] at hB
  refine ⟨hA.1.add hB.1, fun x hx => ?_⟩
  rw [Matrix.add_mulVec, dotProduct_add]
  exact add_pos_of_pos_of_nonneg (hA.2 hx) (hB.2 x)

private lemma posDef_shift_nonneg {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) {t : ℝ} (ht : 0 ≤ t) :
    (A + (t : ℂ) • (1 : Matrix ι ι ℂ)).PosDef :=
  posDef_add_posSemidef hA (smul_posSemidef_real t ht 1 Matrix.PosSemidef.one)

private lemma posDef_smul_pos {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) {c : ℝ} (hc : 0 < c) :
    ((c : ℂ) • A).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hA ⊢
  refine ⟨?_, fun x hx => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.conjTranspose_smul, Complex.star_def,
      Complex.conj_ofReal, hA.1.eq]
  · rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    have hcC : (0 : ℂ) < (c : ℂ) := by
      rw [Complex.lt_def, Complex.zero_re, Complex.zero_im, Complex.ofReal_re, Complex.ofReal_im]
      exact ⟨hc, rfl⟩
    exact mul_pos hcC (hA.2 hx)

private lemma posDef_convex_comb {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosDef)
    {s : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    (((1 - s : ℝ) : ℂ) • A + (s : ℂ) • B).PosDef := by
  by_cases h0 : s = 0
  · subst h0; simpa using hA
  · by_cases h1 : s = 1
    · subst h1; simpa using hB
    · have hs_pos : 0 < s := lt_of_le_of_ne hs0 (Ne.symm h0)
      have h1ms_pos : 0 < 1 - s := sub_pos.mpr (lt_of_le_of_ne hs1 h1)
      exact posDef_add_posDef (posDef_smul_pos hA h1ms_pos) (posDef_smul_pos hB hs_pos)

private lemma posDef_conj_unitary {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) {A : Matrix ι ι ℂ} (hA : A.PosDef) :
    ((U : Matrix ι ι ℂ) * A * (U : Matrix ι ι ℂ)ᴴ).PosDef := by
  have hUinj : Function.Injective (U : Matrix ι ι ℂ)ᴴ.mulVec := by
    intro x y hxy
    have h1 := congr_arg (U : Matrix ι ι ℂ).mulVec hxy
    simp only [Matrix.mulVec_mulVec] at h1
    rw [unitary_mul_conjTranspose U, Matrix.one_mulVec, Matrix.one_mulVec] at h1
    exact h1
  have hpd := hA.conjTranspose_mul_mul_same hUinj
  simpa [Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc] using hpd

private lemma unitary_conj_diagonal_herm {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) (d : ι → ℝ) :
    (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ))).IsHermitian := by
  rw [Matrix.IsHermitian, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose,
    Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
    Matrix.diagonal_conjTranspose, Matrix.mul_assoc]
  have hstar : star (fun k : ι => (d k : ℂ)) = fun k => (d k : ℂ) := by
    funext k; simp
  rw [hstar]

private lemma unitary_conj_diagonal_inv {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) (d : ι → ℝ) (hd : ∀ k, d k ≠ 0) :
    (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ)))⁻¹ =
      Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (((d k)⁻¹ : ℝ) : ℂ)) := by
  refine Matrix.inv_eq_right_inv ?_
  rw [← map_mul, Matrix.diagonal_mul_diagonal]
  have h1 : (fun k : ι => (d k : ℂ) * (((d k)⁻¹ : ℝ) : ℂ)) = fun _ => (1 : ℂ) := by
    funext k
    rw [← Complex.ofReal_mul, mul_inv_cancel₀ (hd k), Complex.ofReal_one]
  rw [h1, Matrix.diagonal_one, map_one]

private lemma posDef_inv_posDef {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) : A⁻¹.PosDef := by
  have hspec := hA.1.spectral_theorem
  have hinv : A⁻¹ = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
      (Matrix.diagonal fun k => (((hA.1.eigenvalues k)⁻¹ : ℝ) : ℂ)) := by
    conv_lhs => rw [hspec]
    simpa [Function.comp_def] using
      unitary_conj_diagonal_inv hA.1.eigenvectorUnitary hA.1.eigenvalues
        (fun k => ne_of_gt (hA.eigenvalues_pos k))
  rw [hinv, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
  have hdiag : (Matrix.diagonal fun k : ι => (((hA.1.eigenvalues k)⁻¹ : ℝ) : ℂ)).PosDef := by
    rw [Matrix.posDef_diagonal_iff]
    intro k
    rw [Complex.lt_def, Complex.zero_re, Complex.zero_im, Complex.ofReal_re, Complex.ofReal_im]
    exact ⟨inv_pos.mpr (hA.eigenvalues_pos k), rfl⟩
  exact posDef_conj_unitary hA.1.eigenvectorUnitary hdiag

private lemma logIntegrand_of_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) (d : ι → ℝ) (hd : ∀ k, 0 < d k) {t : ℝ} (ht : 0 ≤ t) :
    logIntegrand (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ))) t =
      Unitary.conjStarAlgAut ℂ _ U
        (Matrix.diagonal fun k => (((1 + t)⁻¹ - (d k + t)⁻¹ : ℝ) : ℂ)) := by
  unfold logIntegrand
  have hshift :
      Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ)) +
        (t : ℂ) • (1 : Matrix ι ι ℂ) =
      Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => ((d k + t : ℝ) : ℂ)) := by
    have h1 : (t : ℂ) • (1 : Matrix ι ι ℂ) =
        Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun _ : ι => (t : ℂ)) := by
      rw [← Matrix.smul_one_eq_diagonal, map_smul, map_one]
    rw [h1, ← map_add]
    congr 1; ext i j
    simp only [Matrix.add_apply, Matrix.diagonal_apply]
    split_ifs <;> simp
  have hinv := unitary_conj_diagonal_inv U (fun k => d k + t) (fun k => by linarith [hd k])
  have hfirst : (((1 + t)⁻¹ : ℝ) : ℂ) • (1 : Matrix ι ι ℂ) =
      Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun _ : ι => (((1 + t)⁻¹ : ℝ) : ℂ)) := by
    rw [← Matrix.smul_one_eq_diagonal, map_smul, map_one]
  rw [hshift, hinv, hfirst, ← map_sub]
  congr 1; ext i j
  simp only [Matrix.sub_apply, Matrix.diagonal_apply]
  split_ifs
  · push_cast; rfl
  · simp

private lemma conj_diagonal_apply {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) (f : ι → ℂ) (i j : ι) :
    (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal f)) i j =
      ∑ k : ι, (U : Matrix ι ι ℂ) i k * star ((U : Matrix ι ι ℂ) j k) * f k := by
  rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose, Matrix.mul_apply]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Matrix.mul_diagonal, Matrix.conjTranspose_apply]
  ring

private lemma continuousOn_logIntegrand_entry {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) (R : ℝ) (_hR : 0 ≤ R) (i j : ι) :
    ContinuousOn (fun t : ℝ => logIntegrand A t i j) (Set.Icc 0 R) := by
  let U := hA.1.eigenvectorUnitary
  let d := hA.1.eigenvalues
  have hspec : A = Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ)) := by
    simpa [Function.comp_def] using hA.1.spectral_theorem
  have heq : Set.EqOn (fun t : ℝ => logIntegrand A t i j)
      (fun t : ℝ => ∑ k : ι, (U : Matrix ι ι ℂ) i k * star ((U : Matrix ι ι ℂ) j k) *
        (((1 + t)⁻¹ - (d k + t)⁻¹ : ℝ) : ℂ)) (Set.Icc 0 R) := by
    intro t ht
    dsimp only
    rw [hspec, logIntegrand_of_unitary_diag U d hA.eigenvalues_pos ht.1, conj_diagonal_apply]
  refine ContinuousOn.congr ?_ heq
  refine continuousOn_finset_sum_local Finset.univ _ fun k _ => ?_
  refine continuousOn_const.mul ?_
  refine Complex.continuous_ofReal.comp_continuousOn ?_
  intro t ht
  have h1 : (1 + t) ≠ 0 := by linarith [ht.1]
  have h2 : (d k + t) ≠ 0 := by linarith [ht.1, hA.eigenvalues_pos k]
  exact (((continuousAt_const.add continuousAt_id).inv₀ h1).sub
    ((continuousAt_const.add continuousAt_id).inv₀ h2)).continuousWithinAt

private lemma matLogApprox_of_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) (d : ι → ℝ) (hd : ∀ k, 0 < d k) {R : ℝ} (hR : 0 ≤ R) :
    matLogApprox (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ))) R =
      Unitary.conjStarAlgAut ℂ _ U
        (Matrix.diagonal fun k => ((Real.log ((1 + R) / (d k + R)) + Real.log (d k) : ℝ) : ℂ)) := by
  ext i j
  dsimp only [matLogApprox, Matrix.of_apply]
  rw [conj_diagonal_apply]
  have hcongr : ∀ t ∈ Set.uIcc (0 : ℝ) R,
      logIntegrand (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ))) t i j =
      ∑ k : ι, (U : Matrix ι ι ℂ) i k * star ((U : Matrix ι ι ℂ) j k) *
        (((1 + t)⁻¹ - (d k + t)⁻¹ : ℝ) : ℂ) := by
    intro t ht
    rw [Set.uIcc_of_le hR] at ht
    rw [logIntegrand_of_unitary_diag U d hd ht.1, conj_diagonal_apply]
  rw [intervalIntegral.integral_congr hcongr]
  have hcont_real : ∀ k : ι,
      ContinuousOn (fun t : ℝ => (1 + t)⁻¹ - (d k + t)⁻¹) (Set.uIcc 0 R) := by
    intro k t ht
    rw [Set.uIcc_of_le hR] at ht
    have h1 : (1 + t) ≠ 0 := by linarith [ht.1]
    have h2 : (d k + t) ≠ 0 := by linarith [ht.1, hd k]
    exact (((continuousAt_const.add continuousAt_id).inv₀ h1).sub
      ((continuousAt_const.add continuousAt_id).inv₀ h2)).continuousWithinAt
  have hint_real : ∀ k : ι,
      IntervalIntegrable (fun t : ℝ => (1 + t)⁻¹ - (d k + t)⁻¹) MeasureTheory.volume 0 R :=
    fun k => (hcont_real k).intervalIntegrable
  have hint_term : ∀ k ∈ (Finset.univ : Finset ι),
      IntervalIntegrable (fun t : ℝ => (U : Matrix ι ι ℂ) i k * star ((U : Matrix ι ι ℂ) j k) *
        (((1 + t)⁻¹ - (d k + t)⁻¹ : ℝ) : ℂ)) MeasureTheory.volume 0 R := by
    intro k _
    have hcomp : IntervalIntegrable (fun t : ℝ => (((1 + t)⁻¹ - (d k + t)⁻¹ : ℝ) : ℂ))
        MeasureTheory.volume 0 R :=
      (Complex.continuous_ofReal.comp_continuousOn (hcont_real k)).intervalIntegrable
    exact hcomp.const_mul _
  rw [intervalIntegral_finset_sum_local Finset.univ 0 R _ hint_term]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [intervalIntegral.integral_const_mul]
  congr 1
  have hcomm := Complex.ofRealCLM.intervalIntegral_comp_comm (hint_real k)
  simpa [Complex.ofRealCLM_apply, scalar_log_integral (d k) R (hd k) hR] using hcomm

private lemma matLogApprox_tendsto_of_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : unitaryGroup ι ℂ) (d : ι → ℝ) (hd : ∀ k, 0 < d k) (i j : ι) :
    Tendsto
      (fun R : ℝ =>
        matLogApprox (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ))) R i j)
      atTop
      (𝓝 ((Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (Real.log (d k) : ℂ))) i j)) := by
  have hev : (fun R : ℝ =>
      matLogApprox (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun k => (d k : ℂ))) R i j) =ᶠ[atTop]
      (fun R : ℝ => ∑ k : ι, (U : Matrix ι ι ℂ) i k * star ((U : Matrix ι ι ℂ) j k) *
        ((∫ t in (0 : ℝ)..R, ((1 + t)⁻¹ - (d k + t)⁻¹) : ℝ) : ℂ)) := by
    filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
    rw [matLogApprox_of_unitary_diag U d hd hR, conj_diagonal_apply]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [scalar_log_integral (d k) R (hd k) hR]
  rw [tendsto_congr' hev, conj_diagonal_apply]
  refine tendsto_finset_sum_local Finset.univ _ _ fun k _ => ?_
  exact tendsto_const_nhds.mul
    ((Complex.continuous_ofReal.tendsto (Real.log (d k))).comp
      (scalar_log_integral_tendsto (d k) (hd k)))

private lemma matLog_eq_of_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef)
    (V : unitaryGroup ι ℂ) (d : ι → ℝ) (hd : ∀ k, 0 < d k)
    (hAV : A = Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun k => (d k : ℂ))) :
    matLog A hA.1 = Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun k => (Real.log (d k) : ℂ)) := by
  ext i j
  have hspec : A = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
      (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ)) := by
    simpa [Function.comp_def] using hA.1.spectral_theorem
  have h1 : Tendsto (fun R => matLogApprox A R i j) atTop (𝓝 (matLog A hA.1 i j)) := by
    have hfun : (fun R => matLogApprox A R i j) =
        (fun R => matLogApprox (Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
          (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ))) R i j) :=
      funext fun R => congr_fun (congr_fun (congr_arg (fun M => matLogApprox M R) hspec) i) j
    rw [hfun]
    exact matLogApprox_tendsto_of_unitary_diag hA.1.eigenvectorUnitary hA.1.eigenvalues
      hA.eigenvalues_pos i j
  have h2 : Tendsto (fun R => matLogApprox A R i j) atTop
      (𝓝 ((Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun k => (Real.log (d k) : ℂ))) i j)) := by
    have hfun : (fun R => matLogApprox A R i j) =
        (fun R => matLogApprox (Unitary.conjStarAlgAut ℂ _ V
          (Matrix.diagonal fun k => (d k : ℂ))) R i j) :=
      funext fun R => congr_fun (congr_fun (congr_arg (fun M => matLogApprox M R) hAV) i) j
    rw [hfun]
    exact matLogApprox_tendsto_of_unitary_diag V d hd i j
  exact tendsto_nhds_unique h1 h2

private lemma posSemidef_of_tendsto {ι : Type*} [Fintype ι] [DecidableEq ι]
    (F : ℝ → Matrix ι ι ℂ) (L : Matrix ι ι ℂ)
    (hPSD : ∀ᶠ R in atTop, (F R).PosSemidef)
    (htend : ∀ i j : ι, Tendsto (fun R => F R i j) atTop (𝓝 (L i j))) :
    L.PosSemidef := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨?_, fun x => ?_⟩
  · ext i j
    rw [Matrix.conjTranspose_apply]
    have hstar : Tendsto (fun R => star (F R j i)) atTop (𝓝 (star (L j i))) :=
      (continuous_star.tendsto (L j i)).comp (htend j i)
    have hev : (fun R => star (F R j i)) =ᶠ[atTop] (fun R => F R i j) := by
      filter_upwards [hPSD] with R hR
      have h := congr_fun (congr_fun hR.isHermitian.eq i) j
      simpa [Matrix.conjTranspose_apply] using h
    rw [tendsto_congr' hev] at hstar
    exact tendsto_nhds_unique hstar (htend i j)
  · have hquad_eq : ∀ M : Matrix ι ι ℂ,
        star x ⬝ᵥ M *ᵥ x = ∑ i : ι, ∑ j : ι, star (x i) * M i j * x j := by
      intro M
      simp only [dotProduct, Matrix.mulVec, Pi.star_apply, Finset.mul_sum, mul_assoc]
    have hq_tend : Tendsto (fun R => star x ⬝ᵥ F R *ᵥ x) atTop (𝓝 (star x ⬝ᵥ L *ᵥ x)) := by
      simp_rw [hquad_eq]
      refine tendsto_finset_sum_local Finset.univ _ _ fun i _ =>
        tendsto_finset_sum_local Finset.univ _ _ fun j _ => ?_
      exact (tendsto_const_nhds.mul (htend i j)).mul tendsto_const_nhds
    have hre_tend : Tendsto (fun R => (star x ⬝ᵥ F R *ᵥ x).re) atTop (𝓝 (star x ⬝ᵥ L *ᵥ x).re) :=
      (Complex.continuous_re.tendsto _).comp hq_tend
    have him_tend : Tendsto (fun R => (star x ⬝ᵥ F R *ᵥ x).im) atTop (𝓝 (star x ⬝ᵥ L *ᵥ x).im) :=
      (Complex.continuous_im.tendsto _).comp hq_tend
    have hre_nn : 0 ≤ (star x ⬝ᵥ L *ᵥ x).re := by
      refine ge_of_tendsto hre_tend ?_
      filter_upwards [hPSD] with R hR
      exact (Complex.le_def.mp ((Matrix.posSemidef_iff_dotProduct_mulVec.mp hR).2 x)).1
    have him_0 : (star x ⬝ᵥ L *ᵥ x).im = 0 := by
      have hev0 : (fun R => (star x ⬝ᵥ F R *ᵥ x).im) =ᶠ[atTop] (fun _ => (0 : ℝ)) := by
        filter_upwards [hPSD] with R hR
        exact ((Complex.le_def.mp ((Matrix.posSemidef_iff_dotProduct_mulVec.mp hR).2 x)).2).symm
      rw [tendsto_congr' hev0] at him_tend
      exact tendsto_nhds_unique him_tend tendsto_const_nhds
    rw [Complex.le_def, Complex.zero_re, Complex.zero_im]
    exact ⟨hre_nn, him_0.symm⟩

private lemma posSemidef_of_intervalIntegral {ι : Type*} [Fintype ι] [DecidableEq ι]
    (M : ℝ → Matrix ι ι ℂ) (R : ℝ) (hR : 0 ≤ R)
    (hcont : ∀ i j : ι, ContinuousOn (fun t => M t i j) (Set.Icc 0 R))
    (hPSD : ∀ t ∈ Set.Icc 0 R, (M t).PosSemidef) :
    (Matrix.of fun i j => ∫ t in (0 : ℝ)..R, M t i j).PosSemidef := by
  have hint : ∀ i j : ι, IntervalIntegrable (fun t => M t i j) MeasureTheory.volume 0 R := fun i j =>
    (Set.uIcc_of_le hR ▸ hcont i j).intervalIntegrable
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨?_, fun x => ?_⟩
  · ext i j
    simp only [Matrix.conjTranspose_apply, Matrix.of_apply]
    have hcomm : star (∫ t in (0 : ℝ)..R, M t j i) = ∫ t in (0 : ℝ)..R, star (M t j i) := by
      simpa [Complex.star_def, ContinuousLinearEquiv.coe_coe, Complex.conjCLE_apply] using
        (Complex.conjCLE.toContinuousLinearMap.intervalIntegral_comp_comm (hint j i)).symm
    rw [hcomm]
    refine intervalIntegral.integral_congr fun t ht => ?_
    rw [Set.uIcc_of_le hR] at ht
    have h := congr_fun (congr_fun (hPSD t ht).isHermitian.eq i) j
    simpa [Matrix.conjTranspose_apply] using h
  · have hterm_int : ∀ i j : ι,
        IntervalIntegrable (fun t => star (x i) * M t i j * x j) MeasureTheory.volume 0 R :=
      fun i j => ((hint i j).const_mul (star (x i))).mul_const (x j)
    have hinner_int : ∀ i ∈ (Finset.univ : Finset ι),
        IntervalIntegrable (fun t => ∑ j : ι, star (x i) * M t i j * x j) MeasureTheory.volume 0 R :=
      fun i _ => intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun j _ => hterm_int i j
    have hquad :
        star x ⬝ᵥ (Matrix.of fun i j => ∫ t in (0 : ℝ)..R, M t i j) *ᵥ x =
        ∫ t in (0 : ℝ)..R, star x ⬝ᵥ M t *ᵥ x := by
      calc star x ⬝ᵥ (Matrix.of fun i j => ∫ t in (0 : ℝ)..R, M t i j) *ᵥ x
          = ∑ i : ι, ∑ j : ι, star (x i) * (∫ t in (0 : ℝ)..R, M t i j) * x j := by
              simp [dotProduct, Matrix.mulVec, Matrix.of_apply, Finset.mul_sum, mul_assoc]
        _ = ∑ i : ι, ∑ j : ι, ∫ t in (0 : ℝ)..R, star (x i) * M t i j * x j := by
              refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
              rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_mul_const]
        _ = ∑ i : ι, ∫ t in (0 : ℝ)..R, ∑ j : ι, star (x i) * M t i j * x j := by
              refine Finset.sum_congr rfl fun i _ =>
                (intervalIntegral_finset_sum_local Finset.univ 0 R _ fun j _ => hterm_int i j).symm
        _ = ∫ t in (0 : ℝ)..R, ∑ i : ι, ∑ j : ι, star (x i) * M t i j * x j :=
              (intervalIntegral_finset_sum_local Finset.univ 0 R _ hinner_int).symm
        _ = ∫ t in (0 : ℝ)..R, star x ⬝ᵥ M t *ᵥ x := by
              congr 1; funext t
              simp [dotProduct, Matrix.mulVec, Finset.mul_sum, mul_assoc]
    have hq_int : IntervalIntegrable (fun t => star x ⬝ᵥ M t *ᵥ x) MeasureTheory.volume 0 R := by
      have hrew : (fun t => star x ⬝ᵥ M t *ᵥ x) =
          fun t => ∑ i : ι, ∑ j : ι, star (x i) * M t i j * x j := by
        funext t; simp [dotProduct, Matrix.mulVec, Finset.mul_sum, mul_assoc]
      rw [hrew]
      exact intervalIntegrable_finset_sum_local Finset.univ 0 R _ hinner_int
    rw [hquad, Complex.le_def, Complex.zero_re, Complex.zero_im]
    have hre : (∫ t in (0 : ℝ)..R, star x ⬝ᵥ M t *ᵥ x).re =
        ∫ t in (0 : ℝ)..R, (star x ⬝ᵥ M t *ᵥ x).re := by
      simpa [Complex.reCLM_apply] using (Complex.reCLM.intervalIntegral_comp_comm hq_int).symm
    have him : (∫ t in (0 : ℝ)..R, star x ⬝ᵥ M t *ᵥ x).im =
        ∫ t in (0 : ℝ)..R, (star x ⬝ᵥ M t *ᵥ x).im := by
      simpa [Complex.imCLM_apply] using (Complex.imCLM.intervalIntegral_comp_comm hq_int).symm
    refine ⟨?_, ?_⟩
    · rw [hre]
      refine intervalIntegral.integral_nonneg hR fun t ht => ?_
      exact (Complex.le_def.mp ((Matrix.posSemidef_iff_dotProduct_mulVec.mp (hPSD t ht)).2 x)).1
    · rw [him]
      have h0 : ∫ t in (0 : ℝ)..R, (star x ⬝ᵥ M t *ᵥ x).im = ∫ _ in (0 : ℝ)..R, (0 : ℝ) := by
        refine intervalIntegral.integral_congr fun t ht => ?_
        rw [Set.uIcc_of_le hR] at ht
        exact ((Complex.le_def.mp ((Matrix.posSemidef_iff_dotProduct_mulVec.mp (hPSD t ht)).2 x)).2).symm
      rw [h0, intervalIntegral.integral_zero]

/-! ### 3. Private Schur Complement, Perspective, and Kraus Channel Helpers -/

private lemma perspective_schur_block_psd {ι : Type*} [Fintype ι] [DecidableEq ι]
    (X Y : Matrix ι ι ℂ) (hY : Y.PosDef) :
    (Matrix.fromBlocks Y X Xᴴ (Xᴴ * Y⁻¹ * X)).PosSemidef := by
  let _ : Invertible Y := hY.isUnit.invertible
  rw [Matrix.PosDef.fromBlocks₁₁ X (Xᴴ * Y⁻¹ * X) hY]
  have hzero : Xᴴ * Y⁻¹ * X - Xᴴ * Y⁻¹ * X = 0 := sub_self _
  rw [hzero]
  exact Matrix.PosSemidef.zero

private lemma perspective_joint_convex_aux {ι : Type*} [Fintype ι] [DecidableEq ι]
    (X₁ X₂ Y₁ Y₂ : Matrix ι ι ℂ) (hY₁ : Y₁.PosDef) (hY₂ : Y₂.PosDef)
    (s : ℝ) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    (((1 - s : ℝ) : ℂ) • (X₁ᴴ * Y₁⁻¹ * X₁) + (s : ℂ) • (X₂ᴴ * Y₂⁻¹ * X₂) -
      (((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)ᴴ *
        (((1 - s : ℝ) : ℂ) • Y₁ + (s : ℂ) • Y₂)⁻¹ *
        (((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)).PosSemidef := by
  have hY : (((1 - s : ℝ) : ℂ) • Y₁ + (s : ℂ) • Y₂).PosDef :=
    posDef_convex_comb hY₁ hY₂ hs0 hs1
  have h1 := smul_posSemidef_real (1 - s) (by linarith) _ (perspective_schur_block_psd X₁ Y₁ hY₁)
  have h2 := smul_posSemidef_real s hs0 _ (perspective_schur_block_psd X₂ Y₂ hY₂)
  have hsum := h1.add h2
  have hblk_eq :
      ((1 - s : ℝ) : ℂ) • Matrix.fromBlocks Y₁ X₁ X₁ᴴ (X₁ᴴ * Y₁⁻¹ * X₁) +
      (s : ℂ) • Matrix.fromBlocks Y₂ X₂ X₂ᴴ (X₂ᴴ * Y₂⁻¹ * X₂) =
      Matrix.fromBlocks
        (((1 - s : ℝ) : ℂ) • Y₁ + (s : ℂ) • Y₂)
        (((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)
        ((((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)ᴴ)
        (((1 - s : ℝ) : ℂ) • (X₁ᴴ * Y₁⁻¹ * X₁) + (s : ℂ) • (X₂ᴴ * Y₂⁻¹ * X₂)) := by
    rw [Matrix.fromBlocks_smul, Matrix.fromBlocks_smul, Matrix.fromBlocks_add]
    congr 1
    rw [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, Matrix.conjTranspose_smul,
      Complex.star_def, Complex.conj_ofReal, Complex.conj_ofReal]
  rw [hblk_eq] at hsum
  let _ : Invertible (((1 - s : ℝ) : ℂ) • Y₁ + (s : ℂ) • Y₂) := hY.isUnit.invertible
  exact (Matrix.PosDef.fromBlocks₁₁
    (((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)
    (((1 - s : ℝ) : ℂ) • (X₁ᴴ * Y₁⁻¹ * X₁) + (s : ℂ) • (X₂ᴴ * Y₂⁻¹ * X₂)) hY).mp hsum

private lemma inv_operator_antitone_aux {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosDef) (hBA : (B - A).PosSemidef) :
    (A⁻¹ - B⁻¹).PosSemidef := by
  have hAblk := perspective_schur_block_psd (1 : Matrix ι ι ℂ) A hA
  have hdiff_blk : (Matrix.fromBlocks (B - A) (0 : Matrix ι ι ℂ) 0 0).PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨?_, fun z => ?_⟩
    · rw [Matrix.IsHermitian, Matrix.fromBlocks_conjTranspose, hBA.isHermitian.eq,
        Matrix.conjTranspose_zero]
    · have hq := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hBA).2 (fun i => z (Sum.inl i))
      simpa only [dotProduct, Matrix.mulVec, Fintype.sum_sum_type, Pi.star_apply,
        Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₁,
        Matrix.fromBlocks_apply₂₂, Matrix.zero_apply, zero_mul, Finset.sum_const_zero,
        add_zero, mul_zero] using hq
  have hsum_blk : (Matrix.fromBlocks B (1 : Matrix ι ι ℂ) 1 A⁻¹).PosSemidef := by
    have heq : Matrix.fromBlocks B (1 : Matrix ι ι ℂ) 1 A⁻¹ =
        Matrix.fromBlocks A 1 1 A⁻¹ + Matrix.fromBlocks (B - A) 0 0 0 := by
      rw [Matrix.fromBlocks_add]; simp
    rw [heq]
    have hA1 : Matrix.fromBlocks A (1 : Matrix ι ι ℂ) 1 A⁻¹ =
        Matrix.fromBlocks A 1 (1 : Matrix ι ι ℂ)ᴴ ((1 : Matrix ι ι ℂ)ᴴ * A⁻¹ * 1) := by
      simp [Matrix.conjTranspose_one]
    rw [hA1]
    exact hAblk.add hdiff_blk
  let _ : Invertible B := hB.isUnit.invertible
  have hschur := (Matrix.PosDef.fromBlocks₁₁ (1 : Matrix ι ι ℂ) A⁻¹ hB).mp
    (by simpa [Matrix.conjTranspose_one] using hsum_blk)
  simpa [Matrix.conjTranspose_one] using hschur

private lemma inv_operator_convex_aux {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosDef)
    {s : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    (((1 - s : ℝ) : ℂ) • A⁻¹ + (s : ℂ) • B⁻¹ -
      (((1 - s : ℝ) : ℂ) • A + (s : ℂ) • B)⁻¹).PosSemidef := by
  have hp := perspective_joint_convex_aux (1 : Matrix ι ι ℂ) 1 A B hA hB s hs0 hs1
  have hone : ((1 - s : ℝ) : ℂ) • (1 : Matrix ι ι ℂ) + (s : ℂ) • 1 = 1 := by
    rw [← add_smul]; push_cast; simp
  rw [hone, Matrix.conjTranspose_one, Matrix.one_mul, Matrix.mul_one] at hp
  simpa only [Matrix.conjTranspose_one, Matrix.one_mul, Matrix.mul_one] using hp

private lemma block_diag_kraus_psd {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (P Q R S : Matrix ι ι ℂ) (hM : (Matrix.fromBlocks P Q R S).PosSemidef) :
    (Matrix.fromBlocks (krausChannel K P) (krausChannel K Q)
      (krausChannel K R) (krausChannel K S)).PosSemidef := by
  have hsum_eq :
      Matrix.fromBlocks (krausChannel K P) (krausChannel K Q)
        (krausChannel K R) (krausChannel K S) =
      ∑ k : Fin r,
        Matrix.fromBlocks (K k) 0 0 (K k) *
        Matrix.fromBlocks P Q R S *
        (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ := by
    dsimp only [krausChannel]
    have hstep : ∀ k : Fin r,
        Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
          (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ =
        Matrix.fromBlocks (K k * P * (K k)ᴴ) (K k * Q * (K k)ᴴ)
          (K k * R * (K k)ᴴ) (K k * S * (K k)ᴴ) := by
      intro k
      rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
        Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
      simp [Matrix.mul_assoc]
    simp_rw [hstep]
    ext (i | i) (j | j) <;> simp [Matrix.sum_apply]
  rw [hsum_eq]
  have hterm : ∀ k : Fin r,
      (Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
        (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ).PosSemidef := by
    intro k
    let Bk : Matrix (κ ⊕ κ) (ι ⊕ ι) ℂ := Matrix.fromBlocks (K k) 0 0 (K k)
    let M : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ := Matrix.fromBlocks P Q R S
    change (Bk * M * Bkᴴ).PosSemidef
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨?_, fun z => ?_⟩
    · rw [Matrix.IsHermitian, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
        Matrix.conjTranspose_conjTranspose, hM.isHermitian.eq, Matrix.mul_assoc]
    · have hvec : star z ⬝ᵥ (Bk * M * Bkᴴ) *ᵥ z = star (Bkᴴ *ᵥ z) ⬝ᵥ M *ᵥ (Bkᴴ *ᵥ z) := by
        rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
          Matrix.dotProduct_mulVec]
        congr 1; ext i
        simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
      rw [hvec]
      exact (Matrix.posSemidef_iff_dotProduct_mulVec.mp hM).2 (Bkᴴ *ᵥ z)
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨?_, fun z => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.conjTranspose_sum]
    refine Finset.sum_congr rfl fun k _ => (hterm k).isHermitian.eq
  · have hlin :
        star z ⬝ᵥ (∑ k : Fin r,
          Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
            (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) *ᵥ z =
        ∑ k : Fin r,
          star z ⬝ᵥ (Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
            (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) *ᵥ z := by
      simp only [dotProduct, Matrix.mulVec, Matrix.sum_apply, Finset.sum_mul, Finset.mul_sum]
      have hswap1 : ∀ x,
          ∑ y, ∑ k : Fin r, star z x *
            ((Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
              (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) x y * z y) =
          ∑ k : Fin r, ∑ y, star z x *
            ((Matrix.fromBlocks (K k) 0 0 (K k) * Matrix.fromBlocks P Q R S *
              (Matrix.fromBlocks (K k) 0 0 (K k))ᴴ) x y * z y) := fun x => Finset.sum_comm
      simp_rw [hswap1]
      exact Finset.sum_comm
    rw [hlin]
    exact Finset.sum_nonneg fun k _ => (Matrix.posSemidef_iff_dotProduct_mulVec.mp (hterm k)).2 z

private lemma krausChannel_conjTranspose {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ) (X : Matrix ι ι ℂ) :
    (krausChannel K X)ᴴ = krausChannel K Xᴴ := by
  dsimp only [krausChannel]
  rw [Matrix.conjTranspose_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
    Matrix.mul_assoc]

private lemma krausChannel_add {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ) (A B : Matrix ι ι ℂ) :
    krausChannel K (A + B) = krausChannel K A + krausChannel K B := by
  dsimp only [krausChannel]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => by rw [Matrix.mul_add, Matrix.add_mul]

private lemma krausChannel_sub {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ) (A B : Matrix ι ι ℂ) :
    krausChannel K (A - B) = krausChannel K A - krausChannel K B := by
  dsimp only [krausChannel]
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun k _ => by rw [Matrix.mul_sub, Matrix.sub_mul]

private lemma krausChannel_smul {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (c : ℂ) (A : Matrix ι ι ℂ) :
    krausChannel K (c • A) = c • krausChannel K A := by
  dsimp only [krausChannel]
  rw [Finset.smul_sum]
  refine Finset.sum_congr rfl fun k _ => by simp [Matrix.mul_smul, Matrix.smul_mul]

private lemma krausChannel_trace_preserving {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (hTP : ∑ k : Fin r, (K k)ᴴ * K k = 1) (M : Matrix ι ι ℂ) :
    (krausChannel K M).trace = M.trace := by
  dsimp only [krausChannel]
  rw [Matrix.trace_sum]
  have hstep : ∀ k : Fin r, (K k * M * (K k)ᴴ).trace = ((K k)ᴴ * K k * M).trace := by
    intro k; rw [Matrix.trace_mul_comm (K k * M) (K k)ᴴ, Matrix.mul_assoc]
  simp_rw [hstep]
  rw [← Matrix.trace_sum, ← Finset.sum_mul, hTP, Matrix.one_mul]

private lemma krausChannel_adjoint_trace {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (A : Matrix ι ι ℂ) (B : Matrix κ κ ℂ) :
    (A * krausChannel (fun k => (K k)ᴴ) B).trace = (krausChannel K A * B).trace := by
  dsimp only [krausChannel]
  rw [Matrix.mul_sum, Matrix.sum_mul, Matrix.trace_sum, Matrix.trace_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Matrix.conjTranspose_conjTranspose]
  calc (A * ((K k)ᴴ * B * K k)).trace
      = (K k * (A * ((K k)ᴴ * B))).trace := by
          rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
    _ = (K k * A * (K k)ᴴ * B).trace := by simp only [Matrix.mul_assoc]

private lemma kraus_perspective_mono {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (X Y : Matrix ι ι ℂ) (hY : Y.PosDef) (hΦY : (krausChannel K Y).PosDef) :
    (krausChannel K (Xᴴ * Y⁻¹ * X) -
      (krausChannel K X)ᴴ * (krausChannel K Y)⁻¹ * krausChannel K X).PosSemidef := by
  have hblk := block_diag_kraus_psd K Y X Xᴴ (Xᴴ * Y⁻¹ * X) (perspective_schur_block_psd X Y hY)
  rw [← krausChannel_conjTranspose] at hblk
  let _ : Invertible (krausChannel K Y) := hΦY.isUnit.invertible
  exact (Matrix.PosDef.fromBlocks₁₁ (krausChannel K X)
    (krausChannel K (Xᴴ * Y⁻¹ * X)) hΦY).mp hblk

private lemma krausChannel_posSemidef {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    {M : Matrix ι ι ℂ} (hM : M.PosSemidef) :
    (krausChannel K M).PosSemidef := by
  have hterm : ∀ k : Fin r, (K k * M * (K k)ᴴ).PosSemidef := fun k => by
    have h := hM.mul_mul_conjTranspose_same (K k)
    simpa [Matrix.mul_assoc] using h
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  refine ⟨?_, fun x => ?_⟩
  · unfold krausChannel
    rw [Matrix.IsHermitian, Matrix.conjTranspose_sum]
    exact Finset.sum_congr rfl fun k _ => (hterm k).isHermitian.eq
  · unfold krausChannel
    simp only [Matrix.sum_mulVec, dotProduct_sum]
    exact Finset.sum_nonneg fun k _ => (Matrix.posSemidef_iff_dotProduct_mulVec.mp (hterm k)).2 x

private lemma unital_kraus_posDef {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (hU : krausChannel K 1 = 1) {A : Matrix ι ι ℂ} (hA : A.PosDef) :
    (krausChannel K A).PosDef := by
  by_cases hne : Nonempty ι
  · have huniv : (Finset.univ : Finset ι).Nonempty := Finset.univ_nonempty
    let lam : ℝ := Finset.inf' Finset.univ huniv hA.1.eigenvalues
    have hlam_pos : 0 < lam := (Finset.lt_inf'_iff huniv).mpr fun i _ => hA.eigenvalues_pos i
    have hlam_le : ∀ i : ι, lam ≤ hA.1.eigenvalues i := fun i =>
      Finset.inf'_le hA.1.eigenvalues (Finset.mem_univ i)
    have hdiff_psd : (A - (lam : ℂ) • (1 : Matrix ι ι ℂ)).PosSemidef := by
      let U := hA.1.eigenvectorUnitary
      have hspec : A = Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (hA.1.eigenvalues i : ℂ)) := by
        simpa [Function.comp_def] using hA.1.spectral_theorem
      have hconst : (lam : ℂ) • (1 : Matrix ι ι ℂ) =
          Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun _ : ι => (lam : ℂ)) := by
        rw [← Matrix.smul_one_eq_diagonal, map_smul, map_one]
      have hsub : A - (lam : ℂ) • (1 : Matrix ι ι ℂ) =
          (U : Matrix ι ι ℂ) * Matrix.diagonal (fun i => ((hA.1.eigenvalues i - lam : ℝ) : ℂ)) *
            (U : Matrix ι ι ℂ)ᴴ := by
        calc A - (lam : ℂ) • (1 : Matrix ι ι ℂ)
            = Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (hA.1.eigenvalues i : ℂ)) -
              Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun _ : ι => (lam : ℂ)) := by
                rw [← hspec, ← hconst]
          _ = Unitary.conjStarAlgAut ℂ _ U
                ((Matrix.diagonal fun i => (hA.1.eigenvalues i : ℂ)) -
                 Matrix.diagonal fun _ : ι => (lam : ℂ)) := (map_sub _ _ _).symm
          _ = (U : Matrix ι ι ℂ) * Matrix.diagonal (fun i => ((hA.1.eigenvalues i - lam : ℝ) : ℂ)) *
                (U : Matrix ι ι ℂ)ᴴ := by
                rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
                congr 1; congr 1; ext i j
                simp only [Matrix.sub_apply, Matrix.diagonal_apply]
                split_ifs
                · push_cast; rfl
                · simp
      rw [hsub]
      have hdiag : (Matrix.diagonal fun i : ι => ((hA.1.eigenvalues i - lam : ℝ) : ℂ)).PosSemidef := by
        rw [Matrix.posSemidef_diagonal_iff]
        intro i
        rw [Complex.le_def, Complex.zero_re, Complex.zero_im, Complex.ofReal_re, Complex.ofReal_im]
        exact ⟨sub_nonneg.mpr (hlam_le i), rfl⟩
      simpa [Matrix.mul_assoc] using hdiag.mul_mul_conjTranspose_same (U : Matrix ι ι ℂ)
    have hΦdiff : (krausChannel K A - (lam : ℂ) • (1 : Matrix κ κ ℂ)).PosSemidef := by
      have h := krausChannel_posSemidef K hdiff_psd
      rwa [krausChannel_sub, krausChannel_smul, hU] at h
    have hsplit : krausChannel K A =
        (lam : ℂ) • (1 : Matrix κ κ ℂ) + (krausChannel K A - (lam : ℂ) • 1) := by abel
    rw [hsplit]
    exact posDef_add_posSemidef (posDef_smul_pos Matrix.PosDef.one hlam_pos) hΦdiff
  · have hemp : IsEmpty ι := not_nonempty_iff.mp hne
    rw [Matrix.posDef_iff_dotProduct_mulVec]
    refine ⟨?_, fun x hx => ?_⟩
    · rw [Matrix.IsHermitian, krausChannel_conjTranspose, hA.1.eq]
    · have hzero : krausChannel K 1 = 0 := by
        ext i j
        unfold krausChannel
        simp only [Matrix.sum_apply, Matrix.mul_apply, Matrix.zero_apply]
        refine Finset.sum_eq_zero fun k _ => Finset.sum_eq_zero fun a _ => ?_
        exact hemp.elim a
      have hex : ∃ i : κ, x i ≠ 0 := by
        by_contra h; push Not at h; exact hx (funext h)
      rcases hex with ⟨i₀, _⟩
      have hbad := congr_fun (congr_fun (hzero.symm.trans hU) i₀) i₀
      simp at hbad

private lemma pinching_posDef {ι : Type*} [Fintype ι] [DecidableEq ι] {r : ℕ}
    (P : Fin r → Matrix ι ι ℂ)
    (hPherm : ∀ k, (P k)ᴴ = P k) (hPidem : ∀ k, P k * P k = P k) (hPsum : ∑ k : Fin r, P k = 1)
    {A : Matrix ι ι ℂ} (hA : A.PosDef) :
    (∑ k : Fin r, P k * A * P k).PosDef := by
  have hU : krausChannel P 1 = 1 := by
    unfold krausChannel
    have h1 : ∀ k : Fin r, P k * (1 : Matrix ι ι ℂ) * (P k)ᴴ = P k := fun k => by
      rw [Matrix.mul_one, hPherm k, hPidem k]
    simp_rw [h1]; exact hPsum
  have hEq : krausChannel P A = ∑ k : Fin r, P k * A * P k := by
    unfold krausChannel
    exact Finset.sum_congr rfl fun k _ => by rw [hPherm k]
  rw [← hEq]
  exact unital_kraus_posDef P hU hA

private lemma kraus_kadison_choi_inv {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (hU : krausChannel K 1 = 1) (Y : Matrix ι ι ℂ)
    (hY : Y.PosDef) (hΦY : (krausChannel K Y).PosDef) :
    (krausChannel K Y⁻¹ - (krausChannel K Y)⁻¹).PosSemidef := by
  have hp := kraus_perspective_mono K 1 Y hY hΦY
  simpa [hU, Matrix.conjTranspose_one] using hp

/-- Noncommutative Kadison-Schwarz Inequality for Unital Completely Positive Kraus Maps:
for EVERY unital Kraus map `Φ(M) = ∑ k, K k * M * (K k)ᴴ` (`Φ(1) = 1`) and EVERY matrix
`A : Matrix ι ι ℂ`, `Φ(A)ᴴ * Φ(A) ⪯ Φ(Aᴴ * A)`. -/
theorem kadison_schwarz_unital_cp {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
    (hU : krausChannel K 1 = 1) (A : Matrix ι ι ℂ) :
    (krausChannel K (Aᴴ * A) - (krausChannel K A)ᴴ * krausChannel K A).PosSemidef := by
  have h1 : (1 : Matrix ι ι ℂ).PosDef := Matrix.PosDef.one
  have hΦ1 : (krausChannel K 1).PosDef := by rw [hU]; exact Matrix.PosDef.one
  have hp := kraus_perspective_mono K A 1 h1 hΦ1
  simpa [hU, inv_one] using hp

private lemma posSemidef_trace_re_nonneg {ι : Type*} [Fintype ι] [DecidableEq ι]
    {M : Matrix ι ι ℂ} (hM : M.PosSemidef) : 0 ≤ M.trace.re := by
  rw [Matrix.trace, Complex.re_sum]
  refine Finset.sum_nonneg fun i _ => ?_
  have hq := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hM).2 (Pi.single i 1)
  have hdiag : (0 : ℂ) ≤ M i i := by simpa [dotProduct, Matrix.mulVec, Pi.single_apply] using hq
  exact (Complex.le_def.mp hdiag).1

private lemma matSqrt_herm {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.IsHermitian) : (matSqrt A hA).IsHermitian :=
  unitary_conj_diagonal_herm hA.eigenvectorUnitary (fun i => Real.sqrt (hA.eigenvalues i))

private lemma matSqrt_mul_self {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) :
    matSqrt A hA.1 * matSqrt A hA.1 = A := by
  unfold matSqrt
  rw [← map_mul, Matrix.diagonal_mul_diagonal]
  have hsq : (fun i : ι => (Real.sqrt (hA.1.eigenvalues i) : ℂ) *
      (Real.sqrt (hA.1.eigenvalues i) : ℂ)) =
      (RCLike.ofReal ∘ hA.1.eigenvalues) := by
    funext i
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt (le_of_lt (hA.eigenvalues_pos i))]
    rfl
  rw [hsq, ← hA.1.spectral_theorem]

private noncomputable def matInvSqrt {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.IsHermitian) : Matrix ι ι ℂ :=
  Unitary.conjStarAlgAut ℂ _ hA.eigenvectorUnitary
    (Matrix.diagonal fun i => (((Real.sqrt (hA.eigenvalues i))⁻¹ : ℝ) : ℂ))

private lemma matInvSqrt_herm {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.IsHermitian) : (matInvSqrt A hA).IsHermitian :=
  unitary_conj_diagonal_herm hA.eigenvectorUnitary (fun i => (Real.sqrt (hA.eigenvalues i))⁻¹)

private lemma matSqrt_mul_invSqrt {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) :
    matSqrt A hA.1 * matInvSqrt A hA.1 = 1 ∧ matInvSqrt A hA.1 * matSqrt A hA.1 = 1 := by
  have hne : ∀ i : ι, Real.sqrt (hA.1.eigenvalues i) ≠ 0 := fun i =>
    ne_of_gt (Real.sqrt_pos.mpr (hA.eigenvalues_pos i))
  constructor
  · unfold matSqrt matInvSqrt
    rw [← map_mul, Matrix.diagonal_mul_diagonal]
    have h1 : (fun i : ι => (Real.sqrt (hA.1.eigenvalues i) : ℂ) *
        (((Real.sqrt (hA.1.eigenvalues i))⁻¹ : ℝ) : ℂ)) = fun _ => (1 : ℂ) := by
      funext i
      rw [← Complex.ofReal_mul, mul_inv_cancel₀ (hne i), Complex.ofReal_one]
    rw [h1, Matrix.diagonal_one, map_one]
  · unfold matSqrt matInvSqrt
    rw [← map_mul, Matrix.diagonal_mul_diagonal]
    have h2 : (fun i : ι => (((Real.sqrt (hA.1.eigenvalues i))⁻¹ : ℝ) : ℂ) *
        (Real.sqrt (hA.1.eigenvalues i) : ℂ)) = fun _ => (1 : ℂ) := by
      funext i
      rw [← Complex.ofReal_mul, inv_mul_cancel₀ (hne i), Complex.ofReal_one]
    rw [h2, Matrix.diagonal_one, map_one]

private lemma matInvSqrt_mul_self {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) :
    matInvSqrt A hA.1 * matInvSqrt A hA.1 = A⁻¹ := by
  unfold matInvSqrt
  rw [← map_mul, Matrix.diagonal_mul_diagonal]
  have hsq : (fun i : ι => (((Real.sqrt (hA.1.eigenvalues i))⁻¹ : ℝ) : ℂ) *
      (((Real.sqrt (hA.1.eigenvalues i))⁻¹ : ℝ) : ℂ)) =
      fun i => (((hA.1.eigenvalues i)⁻¹ : ℝ) : ℂ) := by
    funext i
    rw [← Complex.ofReal_mul, ← mul_inv, Real.mul_self_sqrt (le_of_lt (hA.eigenvalues_pos i))]
  rw [hsq]
  have hinv := unitary_conj_diagonal_inv hA.1.eigenvectorUnitary hA.1.eigenvalues
    (fun i => ne_of_gt (hA.eigenvalues_pos i))
  rw [← hinv]
  congr 1
  simpa [Function.comp_def] using hA.1.spectral_theorem.symm

private lemma posDef_mul_posSemidef_trace_re_nonneg {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A P : Matrix ι ι ℂ} (hA : A.PosDef) (hP : P.PosSemidef) :
    0 ≤ (A * P).trace.re := by
  let S : Matrix ι ι ℂ := matSqrt A hA.1
  have hsq : S * S = A := matSqrt_mul_self hA
  have hSh : Sᴴ = S := (matSqrt_herm A hA.1).eq
  have htr : (A * P).trace = (Sᴴ * P * S).trace := by
    calc (A * P).trace = ((S * S) * P).trace := by rw [hsq]
      _ = (S * (S * P)).trace := by rw [Matrix.mul_assoc]
      _ = (S * P * S).trace := Matrix.trace_mul_comm S (S * P)
      _ = (Sᴴ * P * S).trace := by rw [hSh]
  rw [htr]
  have hcong : (Sᴴ * P * S).PosSemidef := by
    simpa [Matrix.mul_assoc] using hP.conjTranspose_mul_mul_same S
  exact posSemidef_trace_re_nonneg hcong

private lemma trace_conj_diagonal_mul_conj_diagonal {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U V : unitaryGroup ι ℂ) (a b : ι → ℝ) :
    (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (a i : ℂ)) *
     Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun j => (b j : ℂ))).trace.re =
    ∑ i : ι, ∑ j : ι,
      Complex.normSq (((star (U : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)) i j)) * (a i * b j) := by
  let Um : Matrix ι ι ℂ := U
  let Vm : Matrix ι ι ℂ := V
  let W : Matrix ι ι ℂ := Umᴴ * Vm
  have hcyc :
      (Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (a i : ℂ)) *
       Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun j => (b j : ℂ))).trace =
      (Matrix.diagonal (fun i => (a i : ℂ)) * W * Matrix.diagonal (fun j => (b j : ℂ)) * Wᴴ).trace := by
    simp only [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
    have h1 :
        Um * Matrix.diagonal (fun i => (a i : ℂ)) * Umᴴ *
          (Vm * Matrix.diagonal (fun j => (b j : ℂ)) * Vmᴴ) =
        Um * (Matrix.diagonal (fun i => (a i : ℂ)) * W *
          Matrix.diagonal (fun j => (b j : ℂ)) * Vmᴴ) := by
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
  have hent : ∀ i j : ι,
      (Matrix.diagonal (fun r => (a r : ℂ)) * W * Matrix.diagonal (fun s => (b s : ℂ))) i j =
      (a i : ℂ) * W i j * (b j : ℂ) := fun i j => by rw [Matrix.mul_diagonal, Matrix.diagonal_mul]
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

private lemma unitary_doubly_stochastic {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U V : unitaryGroup ι ℂ) :
    (∀ i : ι, ∑ j : ι, Complex.normSq ((star (U : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)) i j) = 1) ∧
    (∀ j : ι, ∑ i : ι, Complex.normSq ((star (U : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)) i j) = 1) := by
  let W : Matrix ι ι ℂ := star (U : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)
  have hWW : W * Wᴴ = 1 := by
    dsimp only [W]
    rw [Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_conjTranspose]
    calc (U : Matrix ι ι ℂ)ᴴ * (V : Matrix ι ι ℂ) * ((V : Matrix ι ι ℂ)ᴴ * (U : Matrix ι ι ℂ))
        = (U : Matrix ι ι ℂ)ᴴ * ((V : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)ᴴ) * (U : Matrix ι ι ℂ) := by
            simp only [Matrix.mul_assoc]
      _ = 1 := by rw [unitary_mul_conjTranspose V, Matrix.mul_one, unitary_conjTranspose_mul U]
  have hWhW : Wᴴ * W = 1 := by
    dsimp only [W]
    rw [Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose, Matrix.conjTranspose_conjTranspose]
    calc (V : Matrix ι ι ℂ)ᴴ * (U : Matrix ι ι ℂ) * ((U : Matrix ι ι ℂ)ᴴ * (V : Matrix ι ι ℂ))
        = (V : Matrix ι ι ℂ)ᴴ * ((U : Matrix ι ι ℂ) * (U : Matrix ι ι ℂ)ᴴ) * (V : Matrix ι ι ℂ) := by
            simp only [Matrix.mul_assoc]
      _ = 1 := by rw [unitary_mul_conjTranspose U, Matrix.mul_one, unitary_conjTranspose_mul V]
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

/-! ### 4. Spectral Functoriality, Integral Representation, and Löwner Operator Inequalities -/

/-- Basis-independent spectral functoriality of `matLog` on positive-definite complex matrices:
Hermiticity, unitary equivariance `matLog (U A Uᴴ) = U (matLog A) Uᴴ`, diagonal evaluation,
`matLog 1 = 0`, `matLog A⁻¹ = -matLog A`, trace formula, and scalar scaling `matLog (c • A)`. -/
theorem matLog_spectral_functoriality {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (hA : A.PosDef) :
    (matLog A hA.1).IsHermitian ∧
    (∀ (V : unitaryGroup ι ℂ) (d : ι → ℝ), (∀ k, 0 < d k) →
      A = Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun k => (d k : ℂ)) →
      matLog A hA.1 = Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun k => (Real.log (d k) : ℂ))) ∧
    (∀ (U : unitaryGroup ι ℂ),
      matLog ((U : Matrix ι ι ℂ) * A * (U : Matrix ι ι ℂ)ᴴ) (posDef_conj_unitary U hA).1 =
        (U : Matrix ι ι ℂ) * matLog A hA.1 * (U : Matrix ι ι ℂ)ᴴ) ∧
    (matLog (1 : Matrix ι ι ℂ) Matrix.PosDef.one.1 = 0) ∧
    (matLog A⁻¹ (posDef_inv_posDef hA).1 = -matLog A hA.1) ∧
    ((matLog A hA.1).trace = ∑ k : ι, (Real.log (hA.1.eigenvalues k) : ℂ)) ∧
    (∀ (c : ℝ) (hc : 0 < c),
      matLog ((c : ℂ) • A) (posDef_smul_pos hA hc).1 =
        (Real.log c : ℂ) • (1 : Matrix ι ι ℂ) + matLog A hA.1) := by
  refine ⟨unitary_conj_diagonal_herm hA.1.eigenvectorUnitary _,
    fun V d hd hAV => matLog_eq_of_unitary_diag hA V d hd hAV, ?_, ?_, ?_, ?_, ?_⟩
  · intro U
    let V : unitaryGroup ι ℂ := U * hA.1.eigenvectorUnitary
    have hconj :
        (U : Matrix ι ι ℂ) * A * (U : Matrix ι ι ℂ)ᴴ =
        Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ)) := by
      have hspec : A = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
          (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ)) := by
        simpa [Function.comp_def] using hA.1.spectral_theorem
      conv_lhs => rw [hspec]
      dsimp only [V]
      simp only [Unitary.conjStarAlgAut_apply, Submonoid.coe_mul, star_mul,
        Matrix.star_eq_conjTranspose, Matrix.mul_assoc]
    rw [matLog_eq_of_unitary_diag (posDef_conj_unitary U hA) V hA.1.eigenvalues
      hA.eigenvalues_pos hconj]
    unfold matLog
    dsimp only [V]
    simp only [Unitary.conjStarAlgAut_apply, Submonoid.coe_mul, star_mul,
      Matrix.star_eq_conjTranspose, Matrix.mul_assoc]
  · have h1 : (1 : Matrix ι ι ℂ) =
        Unitary.conjStarAlgAut ℂ _ (1 : unitaryGroup ι ℂ)
          (Matrix.diagonal fun _ : ι => ((1 : ℝ) : ℂ)) := by
      simp
    rw [matLog_eq_of_unitary_diag Matrix.PosDef.one (1 : unitaryGroup ι ℂ) (fun _ => 1)
      (fun _ => zero_lt_one) h1]
    simp [Real.log_one]
  · have hinv : A⁻¹ = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
        (Matrix.diagonal fun k => (((hA.1.eigenvalues k)⁻¹ : ℝ) : ℂ)) := by
      have hspec : A = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
          (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ)) := by
        simpa [Function.comp_def] using hA.1.spectral_theorem
      conv_lhs => rw [hspec]
      exact unitary_conj_diagonal_inv hA.1.eigenvectorUnitary hA.1.eigenvalues
        (fun k => ne_of_gt (hA.eigenvalues_pos k))
    rw [matLog_eq_of_unitary_diag (posDef_inv_posDef hA) hA.1.eigenvectorUnitary
      (fun k => (hA.1.eigenvalues k)⁻¹) (fun k => inv_pos.mpr (hA.eigenvalues_pos k)) hinv]
    unfold matLog
    rw [← map_neg]
    congr 1; ext i j
    simp only [Matrix.diagonal_apply, Matrix.neg_apply, Real.log_inv]
    split_ifs <;> simp
  · unfold matLog
    rw [Unitary.conjStarAlgAut_apply, Matrix.trace_mul_cycle, Unitary.coe_star_mul_self,
      Matrix.one_mul, Matrix.trace_diagonal]
  · intro c hc
    have hsm : (c : ℂ) • A = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
        (Matrix.diagonal fun k => ((c * hA.1.eigenvalues k : ℝ) : ℂ)) := by
      have hspec : A = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
          (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ)) := by
        simpa [Function.comp_def] using hA.1.spectral_theorem
      conv_lhs => rw [hspec]
      rw [← map_smul]
      congr 1; ext i j
      simp only [Matrix.smul_apply, Matrix.diagonal_apply, smul_eq_mul]
      split_ifs <;> simp
    rw [matLog_eq_of_unitary_diag (posDef_smul_pos hA hc) hA.1.eigenvectorUnitary
      (fun k => c * hA.1.eigenvalues k) (fun k => mul_pos hc (hA.eigenvalues_pos k)) hsm]
    unfold matLog
    have hconst : (Real.log c : ℂ) • (1 : Matrix ι ι ℂ) =
        Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
          (Matrix.diagonal fun _ : ι => (Real.log c : ℂ)) := by
      rw [← Matrix.smul_one_eq_diagonal, map_smul, map_one]
    rw [hconst, ← map_add]
    congr 1; ext i j
    simp only [Matrix.add_apply, Matrix.diagonal_apply]
    split_ifs
    · rw [Real.log_mul (ne_of_gt hc) (ne_of_gt (hA.eigenvalues_pos i))]; push_cast; rfl
    · simp

/-- Continuous resolvent integral representation of `matLog`, noncommutative resolvent operator
monotonicity, and Kiefer-Schur perspective joint operator convexity on `Matrix ι ι ℂ`. -/
theorem matLog_integral_representation {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A B : Matrix ι ι ℂ) (hA : A.PosDef) (hB : B.PosDef) :
    (∀ i j : ι, Tendsto (fun R : ℝ => matLogApprox A R i j) atTop (𝓝 (matLog A hA.1 i j))) ∧
    (∀ t : ℝ, 0 ≤ t → (B - A).PosSemidef →
      ((A + (t : ℂ) • 1)⁻¹ - (B + (t : ℂ) • 1)⁻¹).PosSemidef ∧
      (logIntegrand B t - logIntegrand A t).PosSemidef) ∧
    (∀ (X₁ X₂ Y₁ Y₂ : Matrix ι ι ℂ), Y₁.PosDef → Y₂.PosDef →
      ∀ s : ℝ, 0 ≤ s → s ≤ 1 →
        (((1 - s : ℝ) : ℂ) • (X₁ᴴ * Y₁⁻¹ * X₁) + (s : ℂ) • (X₂ᴴ * Y₂⁻¹ * X₂) -
          (((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)ᴴ *
            (((1 - s : ℝ) : ℂ) • Y₁ + (s : ℂ) • Y₂)⁻¹ *
            (((1 - s : ℝ) : ℂ) • X₁ + (s : ℂ) • X₂)).PosSemidef) := by
  have hres_mono : ∀ t : ℝ, 0 ≤ t → (B - A).PosSemidef →
      ((A + (t : ℂ) • 1)⁻¹ - (B + (t : ℂ) • 1)⁻¹).PosSemidef := by
    intro t ht hBA
    have hdiff : (B + (t : ℂ) • (1 : Matrix ι ι ℂ)) - (A + (t : ℂ) • 1) = B - A := by abel
    exact inv_operator_antitone_aux (posDef_shift_nonneg hA ht) (posDef_shift_nonneg hB ht)
      (hdiff.symm ▸ hBA)
  have hlog_mono_pt : ∀ t : ℝ, 0 ≤ t → (B - A).PosSemidef →
      (logIntegrand B t - logIntegrand A t).PosSemidef := by
    intro t ht hBA
    have heq : logIntegrand B t - logIntegrand A t = (A + (t : ℂ) • 1)⁻¹ - (B + (t : ℂ) • 1)⁻¹ := by
      unfold logIntegrand; abel
    rw [heq]; exact hres_mono t ht hBA
  refine ⟨?_, fun t ht hBA => ⟨hres_mono t ht hBA, hlog_mono_pt t ht hBA⟩,
    fun X₁ X₂ Y₁ Y₂ hY₁ hY₂ s hs0 hs1 => perspective_joint_convex_aux X₁ X₂ Y₁ Y₂ hY₁ hY₂ s hs0 hs1⟩
  intro i j
  have hspec : A = Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
      (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ)) := by
    simpa [Function.comp_def] using hA.1.spectral_theorem
  have hfun : (fun R => matLogApprox A R i j) =
      (fun R => matLogApprox (Unitary.conjStarAlgAut ℂ _ hA.1.eigenvectorUnitary
        (Matrix.diagonal fun k => (hA.1.eigenvalues k : ℂ))) R i j) :=
    funext fun R => congr_fun (congr_fun (congr_arg (fun M => matLogApprox M R) hspec) i) j
  rw [hfun]
  exact matLogApprox_tendsto_of_unitary_diag hA.1.eigenvectorUnitary hA.1.eigenvalues
    hA.eigenvalues_pos i j

/-- Noncommutative Löwner operator monotonicity, operator concavity, and unital CP operator
Jensen inequality for `matLog` on `Matrix ι ι ℂ`. -/
theorem matLog_operator_monotone_concave_and_jensen {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A B : Matrix ι ι ℂ) (hA : A.PosDef) (hB : B.PosDef) :
    ((B - A).PosSemidef → (matLog B hB.1 - matLog A hA.1).PosSemidef) ∧
    (∀ (s : ℝ) (hs0 : 0 ≤ s) (hs1 : s ≤ 1),
      (matLog (((1 - s : ℝ) : ℂ) • A + (s : ℂ) • B) (posDef_convex_comb hA hB hs0 hs1).1 -
        (((1 - s : ℝ) : ℂ) • matLog A hA.1 + (s : ℂ) • matLog B hB.1)).PosSemidef) ∧
    (∀ {κ : Type*} [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
      (hU : krausChannel K 1 = 1),
      (krausChannel K A).PosDef ∧
      (matLog (krausChannel K A) (unital_kraus_posDef K hU hA).1 -
        krausChannel K (matLog A hA.1)).PosSemidef) := by
  have htA := (matLog_integral_representation A B hA hB).1
  have htB := (matLog_integral_representation B A hB hA).1
  refine ⟨?_, ?_, ?_⟩
  · intro hBA
    refine posSemidef_of_tendsto (fun R => matLogApprox B R - matLogApprox A R)
      (matLog B hB.1 - matLog A hA.1) ?_ ?_
    · filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
      have hmat : matLogApprox B R - matLogApprox A R =
          Matrix.of fun i j => ∫ t in (0 : ℝ)..R, (logIntegrand B t - logIntegrand A t) i j := by
        ext i j
        simp only [Matrix.sub_apply, matLogApprox, Matrix.of_apply]
        have hiA : IntervalIntegrable (fun t => logIntegrand A t i j) MeasureTheory.volume 0 R :=
          (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hA R hR i j).intervalIntegrable
        have hiB : IntervalIntegrable (fun t => logIntegrand B t i j) MeasureTheory.volume 0 R :=
          (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hB R hR i j).intervalIntegrable
        exact (intervalIntegral.integral_sub hiB hiA).symm
      rw [hmat]
      exact posSemidef_of_intervalIntegral (fun t => logIntegrand B t - logIntegrand A t) R hR
        (fun i j => (continuousOn_logIntegrand_entry hB R hR i j).sub
          (continuousOn_logIntegrand_entry hA R hR i j))
        (fun t ht => ((matLog_integral_representation A B hA hB).2.1 t ht.1 hBA).2)
    · intro i j; exact (htB i j).sub (htA i j)
  · intro s hs0 hs1
    set C : Matrix ι ι ℂ := ((1 - s : ℝ) : ℂ) • A + (s : ℂ) • B
    have hC : C.PosDef := posDef_convex_comb hA hB hs0 hs1
    have htC := (matLog_integral_representation C A hC hA).1
    refine posSemidef_of_tendsto
      (fun R => matLogApprox C R - (((1 - s : ℝ) : ℂ) • matLogApprox A R + (s : ℂ) • matLogApprox B R))
      (matLog C hC.1 - (((1 - s : ℝ) : ℂ) • matLog A hA.1 + (s : ℂ) • matLog B hB.1)) ?_ ?_
    · filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
      have hmat :
          matLogApprox C R - (((1 - s : ℝ) : ℂ) • matLogApprox A R + (s : ℂ) • matLogApprox B R) =
          Matrix.of fun i j => ∫ t in (0 : ℝ)..R,
            (logIntegrand C t - (((1 - s : ℝ) : ℂ) • logIntegrand A t + (s : ℂ) • logIntegrand B t)) i j := by
        ext i j
        simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
          matLogApprox, Matrix.of_apply]
        have hiA : IntervalIntegrable (fun t => logIntegrand A t i j) MeasureTheory.volume 0 R :=
          (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hA R hR i j).intervalIntegrable
        have hiB : IntervalIntegrable (fun t => logIntegrand B t i j) MeasureTheory.volume 0 R :=
          (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hB R hR i j).intervalIntegrable
        have hiC : IntervalIntegrable (fun t => logIntegrand C t i j) MeasureTheory.volume 0 R :=
          (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hC R hR i j).intervalIntegrable
        rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
          ← intervalIntegral.integral_add (hiA.const_mul _) (hiB.const_mul _),
          ← intervalIntegral.integral_sub hiC ((hiA.const_mul _).add (hiB.const_mul _))]
      rw [hmat]
      refine posSemidef_of_intervalIntegral
        (fun t => logIntegrand C t - (((1 - s : ℝ) : ℂ) • logIntegrand A t + (s : ℂ) • logIntegrand B t))
        R hR ?_ ?_
      · intro i j
        exact (continuousOn_logIntegrand_entry hC R hR i j).sub
          ((continuousOn_const.mul (continuousOn_logIntegrand_entry hA R hR i j)).add
            (continuousOn_const.mul (continuousOn_logIntegrand_entry hB R hR i j)))
      · intro t ht
        have hcomb :
            ((1 - s : ℝ) : ℂ) • (A + (t : ℂ) • (1 : Matrix ι ι ℂ)) + (s : ℂ) • (B + (t : ℂ) • 1) =
            C + (t : ℂ) • 1 := by
          dsimp only [C]; ext i j
          simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; push_cast; ring
        have heq :
            logIntegrand C t - (((1 - s : ℝ) : ℂ) • logIntegrand A t + (s : ℂ) • logIntegrand B t) =
            ((1 - s : ℝ) : ℂ) • (A + (t : ℂ) • 1)⁻¹ + (s : ℂ) • (B + (t : ℂ) • 1)⁻¹ -
              (C + (t : ℂ) • 1)⁻¹ := by
          unfold logIntegrand
          ext i j; simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
          push_cast; ring
        rw [heq, ← hcomb]
        exact inv_operator_convex_aux (posDef_shift_nonneg hA ht.1) (posDef_shift_nonneg hB ht.1)
          hs0 hs1
    · intro i j
      exact (htC i j).sub ((tendsto_const_nhds.mul (htA i j)).add (tendsto_const_nhds.mul (htB i j)))
  · intro κ _ _ r K hUnital
    have hΦA : (krausChannel K A).PosDef := unital_kraus_posDef K hUnital hA
    refine ⟨hΦA, ?_⟩
    have htΦA := (matLog_integral_representation (krausChannel K A) (krausChannel K A) hΦA hΦA).1
    have hkraus_ent : ∀ (M : Matrix ι ι ℂ) (i j : κ),
        krausChannel K M i j =
          ∑ k : Fin r, ∑ a : ι, ∑ b : ι, K k i a * M a b * star (K k j b) := by
      intro M i j
      unfold krausChannel
      simp only [Matrix.sum_apply, Matrix.mul_apply, Matrix.conjTranspose_apply]
      refine Finset.sum_congr rfl fun k _ => ?_
      simp_rw [Finset.sum_mul]; rw [Finset.sum_comm]
    refine posSemidef_of_tendsto
      (fun R => matLogApprox (krausChannel K A) R - krausChannel K (matLogApprox A R))
      (matLog (krausChannel K A) hΦA.1 - krausChannel K (matLog A hA.1)) ?_ ?_
    · filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
      have hmat :
          matLogApprox (krausChannel K A) R - krausChannel K (matLogApprox A R) =
          Matrix.of fun i j => ∫ t in (0 : ℝ)..R,
            (logIntegrand (krausChannel K A) t - krausChannel K (logIntegrand A t)) i j := by
        ext i j
        have hiA : ∀ a b : ι,
            IntervalIntegrable (fun t => logIntegrand A t a b) MeasureTheory.volume 0 R :=
          fun a b => (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hA R hR a b).intervalIntegrable
        have hiΦA : IntervalIntegrable (fun t => logIntegrand (krausChannel K A) t i j)
            MeasureTheory.volume 0 R :=
          (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hΦA R hR i j).intervalIntegrable
        have hi_term : ∀ k a b,
            IntervalIntegrable (fun t => K k i a * logIntegrand A t a b * star (K k j b))
              MeasureTheory.volume 0 R :=
          fun k a b => ((hiA a b).const_mul _).mul_const _
        have hi_b : ∀ k a,
            IntervalIntegrable (fun t => ∑ b : ι, K k i a * logIntegrand A t a b * star (K k j b))
              MeasureTheory.volume 0 R :=
          fun k a => intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun b _ => hi_term k a b
        have hi_a : ∀ k,
            IntervalIntegrable (fun t => ∑ a : ι, ∑ b : ι, K k i a * logIntegrand A t a b * star (K k j b))
              MeasureTheory.volume 0 R :=
          fun k => intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun a _ => hi_b k a
        have hkraus_int :
            krausChannel K (matLogApprox A R) i j =
            ∫ t in (0 : ℝ)..R, krausChannel K (logIntegrand A t) i j := by
          rw [hkraus_ent]
          simp only [matLogApprox, Matrix.of_apply]
          have h1 :
              ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                K k i a * (∫ t in (0 : ℝ)..R, logIntegrand A t a b) * star (K k j b) =
              ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                ∫ t in (0 : ℝ)..R, K k i a * logIntegrand A t a b * star (K k j b) := by
            refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun a _ =>
              Finset.sum_congr rfl fun b _ => ?_
            rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_mul_const]
          rw [h1]
          have hsum_b : ∀ k a,
              ∑ b : ι, ∫ t in (0 : ℝ)..R, K k i a * logIntegrand A t a b * star (K k j b) =
              ∫ t in (0 : ℝ)..R, ∑ b : ι, K k i a * logIntegrand A t a b * star (K k j b) :=
            fun k a => (intervalIntegral_finset_sum_local Finset.univ 0 R _ fun b _ => hi_term k a b).symm
          have hsum_a : ∀ k,
              ∑ a : ι, ∫ t in (0 : ℝ)..R, ∑ b : ι, K k i a * logIntegrand A t a b * star (K k j b) =
              ∫ t in (0 : ℝ)..R, ∑ a : ι, ∑ b : ι, K k i a * logIntegrand A t a b * star (K k j b) :=
            fun k => (intervalIntegral_finset_sum_local Finset.univ 0 R _ fun a _ => hi_b k a).symm
          simp_rw [hsum_b, hsum_a]
          rw [← intervalIntegral_finset_sum_local Finset.univ 0 R _ fun k _ => hi_a k]
          congr 1; funext t; exact (hkraus_ent (logIntegrand A t) i j).symm
        have hiK : IntervalIntegrable (fun t => krausChannel K (logIntegrand A t) i j)
            MeasureTheory.volume 0 R := by
          have heq : (fun t => krausChannel K (logIntegrand A t) i j) =
              fun t => ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                K k i a * logIntegrand A t a b * star (K k j b) := by
            funext t; exact hkraus_ent (logIntegrand A t) i j
          rw [heq]
          exact intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun k _ => hi_a k
        simp only [Matrix.sub_apply, Matrix.of_apply]
        rw [hkraus_int]
        exact (intervalIntegral.integral_sub hiΦA hiK).symm
      rw [hmat]
      refine posSemidef_of_intervalIntegral
        (fun t => logIntegrand (krausChannel K A) t - krausChannel K (logIntegrand A t)) R hR ?_ ?_
      · intro i j
        have hcontK : ContinuousOn (fun t => krausChannel K (logIntegrand A t) i j) (Set.Icc 0 R) := by
          have heq : (fun t => krausChannel K (logIntegrand A t) i j) =
              fun t => ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                K k i a * logIntegrand A t a b * star (K k j b) := by
            funext t; exact hkraus_ent (logIntegrand A t) i j
          rw [heq]
          exact continuousOn_finset_sum_local Finset.univ _ fun k _ =>
            continuousOn_finset_sum_local Finset.univ _ fun a _ =>
              continuousOn_finset_sum_local Finset.univ _ fun b _ =>
                (continuousOn_const.mul (continuousOn_logIntegrand_entry hA R hR a b)).mul
                  continuousOn_const
        exact (continuousOn_logIntegrand_entry hΦA R hR i j).sub hcontK
      · intro t ht
        have hshift_eq : krausChannel K (A + (t : ℂ) • (1 : Matrix ι ι ℂ)) =
            krausChannel K A + (t : ℂ) • (1 : Matrix κ κ ℂ) := by
          rw [krausChannel_add, krausChannel_smul, hUnital]
        have heq :
            logIntegrand (krausChannel K A) t - krausChannel K (logIntegrand A t) =
            krausChannel K (A + (t : ℂ) • 1)⁻¹ - (krausChannel K (A + (t : ℂ) • 1))⁻¹ := by
          unfold logIntegrand
          rw [krausChannel_sub, krausChannel_smul, hUnital, hshift_eq]
          abel
        rw [heq]
        exact kraus_kadison_choi_inv K hUnital (A + (t : ℂ) • 1) (posDef_shift_nonneg hA ht.1)
          (hshift_eq.symm ▸ posDef_shift_nonneg hΦA ht.1)
    · intro i j
      refine (htΦA i j).sub ?_
      simp_rw [hkraus_ent]
      exact tendsto_finset_sum_local Finset.univ _ _ fun k _ =>
        tendsto_finset_sum_local Finset.univ _ _ fun a _ =>
          tendsto_finset_sum_local Finset.univ _ _ fun b _ =>
            (tendsto_const_nhds.mul (htA a b)).mul tendsto_const_nhds


/-! ### 5. Operator Convexity of `A ↦ A log A`, von Neumann Entropy Concavity, & Klein Inequality -/

private noncomputable def mulLogIntegrand {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (t : ℝ) : Matrix ι ι ℂ :=
  (((1 + t)⁻¹ : ℝ) : ℂ) • A - (1 : Matrix ι ι ℂ) +
    (t : ℂ) • (A + (t : ℂ) • (1 : Matrix ι ι ℂ))⁻¹

private lemma mul_logIntegrand_eq {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.PosDef) {t : ℝ} (ht : 0 ≤ t) :
    A * logIntegrand A t = mulLogIntegrand A t := by
  have hAt : (A + (t : ℂ) • (1 : Matrix ι ι ℂ)).PosDef := posDef_shift_nonneg hA ht
  let _ : Invertible (A + (t : ℂ) • (1 : Matrix ι ι ℂ)) := hAt.isUnit.invertible
  have hmul_inv : (A + (t : ℂ) • (1 : Matrix ι ι ℂ)) * (A + (t : ℂ) • 1)⁻¹ = 1 := by
    rw [← invOf_eq_nonsing_inv]; exact mul_invOf_self _
  have hAinv : A * (A + (t : ℂ) • (1 : Matrix ι ι ℂ))⁻¹ =
      (1 : Matrix ι ι ℂ) - (t : ℂ) • (A + (t : ℂ) • 1)⁻¹ := by
    calc A * (A + (t : ℂ) • (1 : Matrix ι ι ℂ))⁻¹
        = ((A + (t : ℂ) • (1 : Matrix ι ι ℂ)) - (t : ℂ) • 1) * (A + (t : ℂ) • 1)⁻¹ := by
            congr 1; abel
      _ = (A + (t : ℂ) • 1) * (A + (t : ℂ) • 1)⁻¹ - ((t : ℂ) • 1) * (A + (t : ℂ) • 1)⁻¹ :=
            sub_mul _ _ _
      _ = 1 - (t : ℂ) • (A + (t : ℂ) • 1)⁻¹ := by
            rw [hmul_inv, Matrix.smul_mul, Matrix.one_mul]
  unfold logIntegrand mulLogIntegrand
  rw [Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one, hAinv]
  abel

private lemma mul_matLogApprox_eq_integral {α : Type*} [Fintype α] [DecidableEq α]
    {X : Matrix α α ℂ} (hX : X.PosDef) (R : ℝ) (hR : 0 ≤ R) (i j : α) :
    (X * matLogApprox X R) i j = ∫ t in (0 : ℝ)..R, mulLogIntegrand X t i j := by
  rw [Matrix.mul_apply]
  simp only [matLogApprox, Matrix.of_apply]
  have hiX : ∀ k : α,
      IntervalIntegrable (fun t => logIntegrand X t k j) MeasureTheory.volume 0 R := fun k =>
    (Set.uIcc_of_le hR ▸ continuousOn_logIntegrand_entry hX R hR k j).intervalIntegrable
  have h1 : ∑ k : α, X i k * ∫ t in (0 : ℝ)..R, logIntegrand X t k j =
      ∫ t in (0 : ℝ)..R, ∑ k : α, X i k * logIntegrand X t k j := by
    simp_rw [← intervalIntegral.integral_const_mul]
    exact (intervalIntegral_finset_sum_local Finset.univ 0 R _ fun k _ => (hiX k).const_mul (X i k)).symm
  rw [h1]
  refine intervalIntegral.integral_congr fun t ht => ?_
  rw [Set.uIcc_of_le hR] at ht
  have h := congr_fun (congr_fun (mul_logIntegrand_eq hX ht.1) i) j
  simpa [Matrix.mul_apply] using h

private lemma continuousOn_mulLogIntegrand_entry {α : Type*} [Fintype α] [DecidableEq α]
    {X : Matrix α α ℂ} (hX : X.PosDef) (R : ℝ) (hR : 0 ≤ R) (i j : α) :
    ContinuousOn (fun t : ℝ => mulLogIntegrand X t i j) (Set.Icc 0 R) := by
  have heq : Set.EqOn (fun t : ℝ => mulLogIntegrand X t i j)
      (fun t : ℝ => ∑ k : α, X i k * logIntegrand X t k j) (Set.Icc 0 R) := by
    intro t ht
    dsimp only
    have h := congr_fun (congr_fun (mul_logIntegrand_eq hX ht.1) i) j
    simpa [Matrix.mul_apply] using h.symm
  refine ContinuousOn.congr ?_ heq
  exact continuousOn_finset_sum_local Finset.univ _ fun k _ =>
    continuousOn_const.mul (continuousOn_logIntegrand_entry hX R hR k j)

private lemma tendsto_mul_matLogApprox {α : Type*} [Fintype α] [DecidableEq α]
    {X : Matrix α α ℂ} (hX : X.PosDef) (i j : α) :
    Tendsto (fun R : ℝ => (X * matLogApprox X R) i j) atTop (𝓝 ((X * matLog X hX.1) i j)) := by
  have htX := (matLog_integral_representation X X hX hX).1
  simp only [Matrix.mul_apply]
  exact tendsto_finset_sum_local Finset.univ _ _ fun k _ => tendsto_const_nhds.mul (htX k j)

/-- Noncommutative operator convexity and unital CP operator Jensen inequality for
`A ↦ A * matLog A`, together with concavity of von Neumann entropy and entropy monotonicity
under unital CPTP channels. -/
theorem matMulLog_operator_convex_and_jensen {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A B : Matrix ι ι ℂ) (hA : A.PosDef) (hB : B.PosDef) :
    (∀ (s : ℝ) (hs0 : 0 ≤ s) (hs1 : s ≤ 1),
      let C : Matrix ι ι ℂ := ((1 - s : ℝ) : ℂ) • A + (s : ℂ) • B
      let hC : C.PosDef := posDef_convex_comb hA hB hs0 hs1
      (((1 - s : ℝ) : ℂ) • (A * matLog A hA.1) + (s : ℂ) • (B * matLog B hB.1) -
        C * matLog C hC.1).PosSemidef ∧
      ((1 - s) * vonNeumannEnt A hA.1 + s * vonNeumannEnt B hB.1 ≤ vonNeumannEnt C hC.1)) ∧
    (∀ {κ : Type*} [Fintype κ] [DecidableEq κ] {r : ℕ} (K : Fin r → Matrix κ ι ℂ)
      (hU : krausChannel K 1 = 1),
      (krausChannel K A).PosDef ∧
      (krausChannel K (A * matLog A hA.1) -
        krausChannel K A * matLog (krausChannel K A) (unital_kraus_posDef K hU hA).1).PosSemidef ∧
      ((∑ k : Fin r, (K k)ᴴ * K k = 1) →
        vonNeumannEnt A hA.1 ≤
          vonNeumannEnt (krausChannel K A) (unital_kraus_posDef K hU hA).1)) := by
  refine ⟨?_, ?_⟩
  · intro s hs0 hs1 C hC
    have hconv : (((1 - s : ℝ) : ℂ) • (A * matLog A hA.1) + (s : ℂ) • (B * matLog B hB.1) -
        C * matLog C hC.1).PosSemidef := by
      refine posSemidef_of_tendsto
        (fun R => ((1 - s : ℝ) : ℂ) • (A * matLogApprox A R) + (s : ℂ) • (B * matLogApprox B R) -
          C * matLogApprox C R)
        (((1 - s : ℝ) : ℂ) • (A * matLog A hA.1) + (s : ℂ) • (B * matLog B hB.1) -
          C * matLog C hC.1) ?_ ?_
      · filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
        have hmat :
            ((1 - s : ℝ) : ℂ) • (A * matLogApprox A R) + (s : ℂ) • (B * matLogApprox B R) -
              C * matLogApprox C R =
            Matrix.of fun i j => ∫ t in (0 : ℝ)..R,
              (((1 - s : ℝ) : ℂ) • mulLogIntegrand A t + (s : ℂ) • mulLogIntegrand B t -
                mulLogIntegrand C t) i j := by
          ext i j
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
            Matrix.of_apply, mul_matLogApprox_eq_integral hA R hR,
            mul_matLogApprox_eq_integral hB R hR, mul_matLogApprox_eq_integral hC R hR]
          have hiA : IntervalIntegrable (fun t => mulLogIntegrand A t i j) MeasureTheory.volume 0 R :=
            (Set.uIcc_of_le hR ▸ continuousOn_mulLogIntegrand_entry hA R hR i j).intervalIntegrable
          have hiB : IntervalIntegrable (fun t => mulLogIntegrand B t i j) MeasureTheory.volume 0 R :=
            (Set.uIcc_of_le hR ▸ continuousOn_mulLogIntegrand_entry hB R hR i j).intervalIntegrable
          have hiC : IntervalIntegrable (fun t => mulLogIntegrand C t i j) MeasureTheory.volume 0 R :=
            (Set.uIcc_of_le hR ▸ continuousOn_mulLogIntegrand_entry hC R hR i j).intervalIntegrable
          rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
            ← intervalIntegral.integral_add (hiA.const_mul _) (hiB.const_mul _),
            ← intervalIntegral.integral_sub ((hiA.const_mul _).add (hiB.const_mul _)) hiC]
        rw [hmat]
        refine posSemidef_of_intervalIntegral
          (fun t => ((1 - s : ℝ) : ℂ) • mulLogIntegrand A t + (s : ℂ) • mulLogIntegrand B t -
            mulLogIntegrand C t) R hR ?_ ?_
        · intro i j
          exact ((continuousOn_const.mul (continuousOn_mulLogIntegrand_entry hA R hR i j)).add
            (continuousOn_const.mul (continuousOn_mulLogIntegrand_entry hB R hR i j))).sub
              (continuousOn_mulLogIntegrand_entry hC R hR i j)
        · intro t ht
          have hcomb :
              ((1 - s : ℝ) : ℂ) • (A + (t : ℂ) • (1 : Matrix ι ι ℂ)) + (s : ℂ) • (B + (t : ℂ) • 1) =
              C + (t : ℂ) • 1 := by
            dsimp only [C]; ext i j
            simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; push_cast; ring
          have heq :
              ((1 - s : ℝ) : ℂ) • mulLogIntegrand A t + (s : ℂ) • mulLogIntegrand B t -
                mulLogIntegrand C t =
              (t : ℂ) • (((1 - s : ℝ) : ℂ) • (A + (t : ℂ) • 1)⁻¹ + (s : ℂ) • (B + (t : ℂ) • 1)⁻¹ -
                (C + (t : ℂ) • 1)⁻¹) := by
            unfold mulLogIntegrand
            dsimp only [C]
            ext i j
            simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
            push_cast; ring
          rw [heq, ← hcomb]
          exact smul_posSemidef_real t ht.1 _
            (inv_operator_convex_aux (posDef_shift_nonneg hA ht.1) (posDef_shift_nonneg hB ht.1)
              hs0 hs1)
      · intro i j
        exact ((tendsto_const_nhds.mul (tendsto_mul_matLogApprox hA i j)).add
          (tendsto_const_nhds.mul (tendsto_mul_matLogApprox hB i j))).sub
            (tendsto_mul_matLogApprox hC i j)
    refine ⟨hconv, ?_⟩
    have htr := posSemidef_trace_re_nonneg hconv
    rw [Matrix.trace_sub, Matrix.trace_add, Matrix.trace_smul, Matrix.trace_smul, smul_eq_mul,
      smul_eq_mul, Complex.sub_re, Complex.add_re, Complex.mul_re, Complex.mul_re,
      Complex.ofReal_re, Complex.ofReal_im, Complex.ofReal_re, Complex.ofReal_im] at htr
    unfold vonNeumannEnt
    linarith
  · intro κ _ _ r K hUnital
    have hΦA : (krausChannel K A).PosDef := unital_kraus_posDef K hUnital hA
    refine ⟨hΦA, ?_⟩
    have hkraus_ent : ∀ (M : Matrix ι ι ℂ) (i j : κ),
        krausChannel K M i j =
          ∑ k : Fin r, ∑ a : ι, ∑ b : ι, K k i a * M a b * star (K k j b) := by
      intro M i j
      unfold krausChannel
      simp only [Matrix.sum_apply, Matrix.mul_apply, Matrix.conjTranspose_apply]
      refine Finset.sum_congr rfl fun k _ => ?_
      simp_rw [Finset.sum_mul]; rw [Finset.sum_comm]
    have hjensen : (krausChannel K (A * matLog A hA.1) -
        krausChannel K A * matLog (krausChannel K A) hΦA.1).PosSemidef := by
      refine posSemidef_of_tendsto
        (fun R => krausChannel K (A * matLogApprox A R) -
          krausChannel K A * matLogApprox (krausChannel K A) R)
        (krausChannel K (A * matLog A hA.1) -
          krausChannel K A * matLog (krausChannel K A) hΦA.1) ?_ ?_
      · filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
        have hmat :
            krausChannel K (A * matLogApprox A R) -
              krausChannel K A * matLogApprox (krausChannel K A) R =
            Matrix.of fun i j => ∫ t in (0 : ℝ)..R,
              (krausChannel K (mulLogIntegrand A t) - mulLogIntegrand (krausChannel K A) t) i j := by
          ext i j
          have hiA : ∀ a b : ι,
              IntervalIntegrable (fun t => mulLogIntegrand A t a b) MeasureTheory.volume 0 R :=
            fun a b => (Set.uIcc_of_le hR ▸ continuousOn_mulLogIntegrand_entry hA R hR a b).intervalIntegrable
          have hiΦA : IntervalIntegrable (fun t => mulLogIntegrand (krausChannel K A) t i j)
              MeasureTheory.volume 0 R :=
            (Set.uIcc_of_le hR ▸ continuousOn_mulLogIntegrand_entry hΦA R hR i j).intervalIntegrable
          have hi_term : ∀ k a b,
              IntervalIntegrable (fun t => K k i a * mulLogIntegrand A t a b * star (K k j b))
                MeasureTheory.volume 0 R :=
            fun k a b => ((hiA a b).const_mul _).mul_const _
          have hi_b : ∀ k a,
              IntervalIntegrable (fun t => ∑ b : ι, K k i a * mulLogIntegrand A t a b * star (K k j b))
                MeasureTheory.volume 0 R :=
            fun k a => intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun b _ => hi_term k a b
          have hi_a : ∀ k,
              IntervalIntegrable (fun t => ∑ a : ι, ∑ b : ι, K k i a * mulLogIntegrand A t a b * star (K k j b))
                MeasureTheory.volume 0 R :=
            fun k => intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun a _ => hi_b k a
          have hkraus_int :
              krausChannel K (A * matLogApprox A R) i j =
              ∫ t in (0 : ℝ)..R, krausChannel K (mulLogIntegrand A t) i j := by
            rw [hkraus_ent]
            simp_rw [mul_matLogApprox_eq_integral hA R hR]
            have h1 :
                ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                  K k i a * (∫ t in (0 : ℝ)..R, mulLogIntegrand A t a b) * star (K k j b) =
                ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                  ∫ t in (0 : ℝ)..R, K k i a * mulLogIntegrand A t a b * star (K k j b) := by
              refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun a _ =>
                Finset.sum_congr rfl fun b _ => ?_
              rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_mul_const]
            rw [h1]
            have hsum_b : ∀ k a,
                ∑ b : ι, ∫ t in (0 : ℝ)..R, K k i a * mulLogIntegrand A t a b * star (K k j b) =
                ∫ t in (0 : ℝ)..R, ∑ b : ι, K k i a * mulLogIntegrand A t a b * star (K k j b) :=
              fun k a => (intervalIntegral_finset_sum_local Finset.univ 0 R _ fun b _ => hi_term k a b).symm
            have hsum_a : ∀ k,
                ∑ a : ι, ∫ t in (0 : ℝ)..R, ∑ b : ι, K k i a * mulLogIntegrand A t a b * star (K k j b) =
                ∫ t in (0 : ℝ)..R, ∑ a : ι, ∑ b : ι, K k i a * mulLogIntegrand A t a b * star (K k j b) :=
              fun k => (intervalIntegral_finset_sum_local Finset.univ 0 R _ fun a _ => hi_b k a).symm
            simp_rw [hsum_b, hsum_a]
            rw [← intervalIntegral_finset_sum_local Finset.univ 0 R _ fun k _ => hi_a k]
            congr 1; funext t; exact (hkraus_ent (mulLogIntegrand A t) i j).symm
          have hiK : IntervalIntegrable (fun t => krausChannel K (mulLogIntegrand A t) i j)
              MeasureTheory.volume 0 R := by
            have heq : (fun t => krausChannel K (mulLogIntegrand A t) i j) =
                fun t => ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                  K k i a * mulLogIntegrand A t a b * star (K k j b) := by
              funext t; exact hkraus_ent (mulLogIntegrand A t) i j
            rw [heq]
            exact intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun k _ => hi_a k
          simp only [Matrix.sub_apply, Matrix.of_apply]
          rw [hkraus_int, mul_matLogApprox_eq_integral hΦA R hR]
          exact (intervalIntegral.integral_sub hiK hiΦA).symm
        rw [hmat]
        refine posSemidef_of_intervalIntegral
          (fun t => krausChannel K (mulLogIntegrand A t) - mulLogIntegrand (krausChannel K A) t)
          R hR ?_ ?_
        · intro i j
          have hcontK : ContinuousOn (fun t => krausChannel K (mulLogIntegrand A t) i j) (Set.Icc 0 R) := by
            have heq : (fun t => krausChannel K (mulLogIntegrand A t) i j) =
                fun t => ∑ k : Fin r, ∑ a : ι, ∑ b : ι,
                  K k i a * mulLogIntegrand A t a b * star (K k j b) := by
              funext t; exact hkraus_ent (mulLogIntegrand A t) i j
            rw [heq]
            exact continuousOn_finset_sum_local Finset.univ _ fun k _ =>
              continuousOn_finset_sum_local Finset.univ _ fun a _ =>
                continuousOn_finset_sum_local Finset.univ _ fun b _ =>
                  (continuousOn_const.mul (continuousOn_mulLogIntegrand_entry hA R hR a b)).mul
                    continuousOn_const
          exact hcontK.sub (continuousOn_mulLogIntegrand_entry hΦA R hR i j)
        · intro t ht
          have hshift_eq : krausChannel K (A + (t : ℂ) • (1 : Matrix ι ι ℂ)) =
              krausChannel K A + (t : ℂ) • (1 : Matrix κ κ ℂ) := by
            rw [krausChannel_add, krausChannel_smul, hUnital]
          have heq :
              krausChannel K (mulLogIntegrand A t) - mulLogIntegrand (krausChannel K A) t =
              (t : ℂ) • (krausChannel K (A + (t : ℂ) • 1)⁻¹ -
                (krausChannel K (A + (t : ℂ) • 1))⁻¹) := by
            unfold mulLogIntegrand
            rw [krausChannel_add, krausChannel_sub, krausChannel_smul, krausChannel_smul,
              hUnital, hshift_eq, smul_sub]
            abel
          rw [heq]
          exact smul_posSemidef_real t ht.1 _
            (kraus_kadison_choi_inv K hUnital (A + (t : ℂ) • 1) (posDef_shift_nonneg hA ht.1)
              (hshift_eq.symm ▸ posDef_shift_nonneg hΦA ht.1))
      · intro i j
        refine (?_ : Tendsto (fun R => krausChannel K (A * matLogApprox A R) i j) atTop
          (𝓝 (krausChannel K (A * matLog A hA.1) i j))).sub (tendsto_mul_matLogApprox hΦA i j)
        simp_rw [hkraus_ent]
        exact tendsto_finset_sum_local Finset.univ _ _ fun k _ =>
          tendsto_finset_sum_local Finset.univ _ _ fun a _ =>
            tendsto_finset_sum_local Finset.univ _ _ fun b _ =>
              (tendsto_const_nhds.mul (tendsto_mul_matLogApprox hA a b)).mul tendsto_const_nhds
    refine ⟨hjensen, ?_⟩
    intro hTP
    have htr := posSemidef_trace_re_nonneg hjensen
    rw [Matrix.trace_sub, Complex.sub_re, krausChannel_trace_preserving K hTP] at htr
    unfold vonNeumannEnt
    linarith

/-- Umegaki quantum relative entropy Klein inequality, strict equality characterization
(`D(ρ ‖ σ) = 0 ↔ ρ = σ` for unit-trace states), and exact unitary invariance on `Matrix ι ι ℂ`. -/
theorem quantumRelEnt_klein_nonneg_eq_iff_and_unitary_inv {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ρ σ : Matrix ι ι ℂ) (hρ : ρ.PosDef) (hσ : σ.PosDef) :
    ((ρ - σ).trace.re ≤ quantumRelEnt ρ σ hρ.1 hσ.1) ∧
    (ρ.trace = 1 → σ.trace = 1 →
      0 ≤ quantumRelEnt ρ σ hρ.1 hσ.1 ∧ (quantumRelEnt ρ σ hρ.1 hσ.1 = 0 ↔ ρ = σ)) ∧
    (∀ U : unitaryGroup ι ℂ,
      quantumRelEnt ((U : Matrix ι ι ℂ) * ρ * (U : Matrix ι ι ℂ)ᴴ)
        ((U : Matrix ι ι ℂ) * σ * (U : Matrix ι ι ℂ)ᴴ)
        (posDef_conj_unitary U hρ).1 (posDef_conj_unitary U hσ).1 =
      quantumRelEnt ρ σ hρ.1 hσ.1) := by
  let U := hρ.1.eigenvectorUnitary
  let V := hσ.1.eigenvectorUnitary
  let p : ι → ℝ := hρ.1.eigenvalues
  let q : ι → ℝ := hσ.1.eigenvalues
  let W : Matrix ι ι ℂ := star (U : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)
  have hp_pos : ∀ i, 0 < p i := hρ.eigenvalues_pos
  have hq_pos : ∀ j, 0 < q j := hσ.eigenvalues_pos
  have hds := unitary_doubly_stochastic U V
  have hspec_ρ : ρ = Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => (p i : ℂ)) := by
    simpa [Function.comp_def] using hρ.1.spectral_theorem
  have hspec_σ : σ = Unitary.conjStarAlgAut ℂ _ V (Matrix.diagonal fun j => (q j : ℂ)) := by
    simpa [Function.comp_def] using hσ.1.spectral_theorem
  have htr_ρlogρ : (ρ * matLog ρ hρ.1).trace.re = ∑ i : ι, p i * Real.log (p i) := by
    have hmul : ρ * matLog ρ hρ.1 =
        Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun i => ((p i * Real.log (p i) : ℝ) : ℂ)) := by
      conv_lhs => arg 1; rw [hspec_ρ]
      unfold matLog
      rw [← map_mul, Matrix.diagonal_mul_diagonal]
      congr 1; funext i; push_cast; rfl
    rw [hmul, Unitary.conjStarAlgAut_apply, Matrix.trace_mul_cycle, Unitary.coe_star_mul_self,
      Matrix.one_mul, Matrix.trace_diagonal, Complex.re_sum]
    exact Finset.sum_congr rfl fun i _ => Complex.ofReal_re _
  have htr_ρlogσ : (ρ * matLog σ hσ.1).trace.re =
      ∑ i : ι, ∑ j : ι, Complex.normSq (W i j) * (p i * Real.log (q j)) := by
    conv_lhs => arg 1; arg 1; arg 1; rw [hspec_ρ]
    unfold matLog
    exact trace_conj_diagonal_mul_conj_diagonal U V p (fun j => Real.log (q j))
  have htr_ρ : ρ.trace.re = ∑ i : ι, p i := by
    rw [hρ.1.trace_eq_sum_eigenvalues, Complex.re_sum]
    exact Finset.sum_congr rfl fun i _ => Complex.ofReal_re _
  have htr_σ : σ.trace.re = ∑ j : ι, q j := by
    rw [hσ.1.trace_eq_sum_eigenvalues, Complex.re_sum]
    exact Finset.sum_congr rfl fun j _ => Complex.ofReal_re _
  have hklein_id :
      quantumRelEnt ρ σ hρ.1 hσ.1 - (ρ - σ).trace.re =
      ∑ i : ι, ∑ j : ι,
        Complex.normSq (W i j) * q j *
          ((p i / q j) * Real.log (p i / q j) - (p i / q j - 1)) := by
    unfold quantumRelEnt
    rw [Matrix.mul_sub, Matrix.trace_sub, Matrix.trace_sub, Complex.sub_re, Complex.sub_re,
      htr_ρlogρ, htr_ρlogσ, htr_ρ, htr_σ]
    have hsum_p : ∑ i : ι, p i * Real.log (p i) =
        ∑ i : ι, ∑ j : ι, Complex.normSq (W i j) * (p i * Real.log (p i)) :=
      Finset.sum_congr rfl fun i _ => by rw [← Finset.sum_mul, hds.1 i, one_mul]
    have hsum_pi : ∑ i : ι, p i = ∑ i : ι, ∑ j : ι, Complex.normSq (W i j) * p i :=
      Finset.sum_congr rfl fun i _ => by rw [← Finset.sum_mul, hds.1 i, one_mul]
    have hsum_qj : ∑ j : ι, q j = ∑ i : ι, ∑ j : ι, Complex.normSq (W i j) * q j := by
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun j _ => by rw [← Finset.sum_mul, hds.2 j, one_mul]
    rw [hsum_p, hsum_pi, hsum_qj]
    simp_rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [Real.log_div (ne_of_gt (hp_pos i)) (ne_of_gt (hq_pos j))]
    field_simp [ne_of_gt (hq_pos j)]
  have hterm_nn : ∀ i j : ι,
      0 ≤ Complex.normSq (W i j) * q j *
        ((p i / q j) * Real.log (p i / q j) - (p i / q j - 1)) := by
    intro i j
    have hr_nn : 0 ≤ p i / q j := div_nonneg (le_of_lt (hp_pos i)) (le_of_lt (hq_pos j))
    have hkl : 0 ≤ (p i / q j) * Real.log (p i / q j) - (p i / q j - 1) := by
      linarith [Real.self_sub_one_le_mul_log hr_nn]
    exact mul_nonneg (mul_nonneg (Complex.normSq_nonneg _) (le_of_lt (hq_pos j))) hkl
  have hdiff_nn : 0 ≤ quantumRelEnt ρ σ hρ.1 hσ.1 - (ρ - σ).trace.re := by
    rw [hklein_id]
    exact Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => hterm_nn i j
  refine ⟨by linarith, ?_, ?_⟩
  · intro htr1 htr2
    have htr0 : (ρ - σ).trace.re = 0 := by
      rw [Matrix.trace_sub, htr1, htr2, sub_self, Complex.zero_re]
    refine ⟨by linarith, ?_⟩
    constructor
    · intro hzero
      have hsum0 : ∑ i : ι, ∑ j : ι,
          Complex.normSq (W i j) * q j *
            ((p i / q j) * Real.log (p i / q j) - (p i / q j - 1)) = 0 := by
        linarith [hklein_id]
      have hall_i : ∀ i ∈ (Finset.univ : Finset ι),
          ∑ j : ι, Complex.normSq (W i j) * q j *
            ((p i / q j) * Real.log (p i / q j) - (p i / q j - 1)) = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg fun i _ =>
          Finset.sum_nonneg fun j _ => hterm_nn i j).mp hsum0
      have hall_ij : ∀ i j : ι, W i j = 0 ∨ p i = q j := by
        intro i j
        have hterm0 :
            Complex.normSq (W i j) * q j *
              ((p i / q j) * Real.log (p i / q j) - (p i / q j - 1)) = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg fun k _ => hterm_nn i k).mp
            (hall_i i (Finset.mem_univ i)) j (Finset.mem_univ j)
        rcases mul_eq_zero.mp hterm0 with h1 | h2
        · rcases mul_eq_zero.mp h1 with hW0 | hq0
          · exact Or.inl (Complex.normSq_eq_zero.mp hW0)
          · exact absurd hq0 (ne_of_gt (hq_pos j))
        · right
          by_contra hne
          have hr_ne1 : p i / q j ≠ 1 := fun h1 =>
            hne ((div_eq_one_iff_eq (ne_of_gt (hq_pos j))).mp h1)
          have hlt := Real.self_sub_one_lt_mul_log
            (div_nonneg (le_of_lt (hp_pos i)) (le_of_lt (hq_pos j))) hr_ne1
          linarith
      have hcomm : Matrix.diagonal (fun i => (p i : ℂ)) * W =
          W * Matrix.diagonal (fun j => (q j : ℂ)) := by
        ext i j
        simp only [Matrix.diagonal_mul, Matrix.mul_diagonal]
        rcases hall_ij i j with hW0 | hpq
        · simp [hW0]
        · rw [hpq]; ring
      rw [hspec_ρ, hspec_σ]
      simp only [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
      calc (U : Matrix ι ι ℂ) * Matrix.diagonal (fun i => (p i : ℂ)) * (U : Matrix ι ι ℂ)ᴴ
          = (U : Matrix ι ι ℂ) * (Matrix.diagonal (fun i => (p i : ℂ)) * W) *
              (V : Matrix ι ι ℂ)ᴴ := by
              dsimp only [W]; rw [Matrix.star_eq_conjTranspose]
              calc (U : Matrix ι ι ℂ) * Matrix.diagonal (fun i => (p i : ℂ)) * (U : Matrix ι ι ℂ)ᴴ
                  = (U : Matrix ι ι ℂ) * Matrix.diagonal (fun i => (p i : ℂ)) * (U : Matrix ι ι ℂ)ᴴ *
                      ((V : Matrix ι ι ℂ) * (V : Matrix ι ι ℂ)ᴴ) := by
                      rw [unitary_mul_conjTranspose V, Matrix.mul_one]
                _ = _ := by simp only [Matrix.mul_assoc]
        _ = (U : Matrix ι ι ℂ) * (W * Matrix.diagonal (fun j => (q j : ℂ))) *
              (V : Matrix ι ι ℂ)ᴴ := by rw [hcomm]
        _ = (V : Matrix ι ι ℂ) * Matrix.diagonal (fun j => (q j : ℂ)) * (V : Matrix ι ι ℂ)ᴴ := by
              dsimp only [W]; rw [Matrix.star_eq_conjTranspose]
              calc (U : Matrix ι ι ℂ) *
                      ((U : Matrix ι ι ℂ)ᴴ * (V : Matrix ι ι ℂ) *
                        Matrix.diagonal (fun j => (q j : ℂ))) * (V : Matrix ι ι ℂ)ᴴ
                  = ((U : Matrix ι ι ℂ) * (U : Matrix ι ι ℂ)ᴴ) * (V : Matrix ι ι ℂ) *
                      Matrix.diagonal (fun j => (q j : ℂ)) * (V : Matrix ι ι ℂ)ᴴ := by
                      simp only [Matrix.mul_assoc]
                _ = _ := by rw [unitary_mul_conjTranspose U, Matrix.one_mul]
    · intro heq; subst heq; unfold quantumRelEnt; simp
  · intro Q
    unfold quantumRelEnt
    have hlogρ := (matLog_spectral_functoriality ρ hρ).2.2.1 Q
    have hlogσ := (matLog_spectral_functoriality σ hσ).2.2.1 Q
    rw [hlogρ, hlogσ]
    have hsub : (Q : Matrix ι ι ℂ) * matLog ρ hρ.1 * (Q : Matrix ι ι ℂ)ᴴ -
        (Q : Matrix ι ι ℂ) * matLog σ hσ.1 * (Q : Matrix ι ι ℂ)ᴴ =
        (Q : Matrix ι ι ℂ) * (matLog ρ hρ.1 - matLog σ hσ.1) * (Q : Matrix ι ι ℂ)ᴴ := by
      rw [Matrix.mul_sub, Matrix.sub_mul]
    rw [hsub]
    have hQdagQ : (Q : Matrix ι ι ℂ)ᴴ * (Q : Matrix ι ι ℂ) = 1 := unitary_conjTranspose_mul Q
    have hmul :
        (Q : Matrix ι ι ℂ) * ρ * (Q : Matrix ι ι ℂ)ᴴ *
          ((Q : Matrix ι ι ℂ) * (matLog ρ hρ.1 - matLog σ hσ.1) * (Q : Matrix ι ι ℂ)ᴴ) =
        (Q : Matrix ι ι ℂ) * (ρ * (matLog ρ hρ.1 - matLog σ hσ.1)) * (Q : Matrix ι ι ℂ)ᴴ := by
      calc (Q : Matrix ι ι ℂ) * ρ * (Q : Matrix ι ι ℂ)ᴴ *
              ((Q : Matrix ι ι ℂ) * (matLog ρ hρ.1 - matLog σ hσ.1) * (Q : Matrix ι ι ℂ)ᴴ)
          = (Q : Matrix ι ι ℂ) * ρ * ((Q : Matrix ι ι ℂ)ᴴ * (Q : Matrix ι ι ℂ)) *
              (matLog ρ hρ.1 - matLog σ hσ.1) * (Q : Matrix ι ι ℂ)ᴴ := by simp only [Matrix.mul_assoc]
        _ = (Q : Matrix ι ι ℂ) * (ρ * (matLog ρ hρ.1 - matLog σ hσ.1)) * (Q : Matrix ι ι ℂ)ᴴ := by
              rw [hQdagQ, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    rw [hmul, Matrix.trace_mul_cycle, hQdagQ, Matrix.one_mul]

/-! ### 6. Full Noncommutative CPTP Umegaki Data Processing Inequality (Petz Contraction) -/

private noncomputable def relModRes {α : Type*} [Fintype α] [DecidableEq α]
    (σ ρ : Matrix α α ℂ) (hσ : σ.IsHermitian) (hρ : ρ.IsHermitian) (t : ℝ) (Z : Matrix α α ℂ) :
    Matrix α α ℂ :=
  let Uσ : Matrix α α ℂ := hσ.eigenvectorUnitary
  let Uρ : Matrix α α ℂ := hρ.eigenvectorUnitary
  Uσ * (Matrix.of fun i j =>
    ((hρ.eigenvalues j / (hσ.eigenvalues i + t * hρ.eigenvalues j) : ℝ) : ℂ) *
      (Uσᴴ * Z * Uρ) i j) * Uρᴴ

private lemma relModRes_eq_inv {α : Type*} [Fintype α] [DecidableEq α]
    {σ ρ : Matrix α α ℂ} (hσ : σ.PosDef) (hρ : ρ.PosDef) {t : ℝ} (ht : 0 ≤ t)
    (Z : Matrix α α ℂ) :
    σ * relModRes σ ρ hσ.1 hρ.1 t Z * ρ⁻¹ + (t : ℂ) • relModRes σ ρ hσ.1 hρ.1 t Z = Z := by
  let Uσ : Matrix α α ℂ := hσ.1.eigenvectorUnitary
  let Uρ : Matrix α α ℂ := hρ.1.eigenvectorUnitary
  let μ : α → ℝ := hσ.1.eigenvalues
  let l : α → ℝ := hρ.1.eigenvalues
  let M : Matrix α α ℂ := Matrix.of fun i j =>
    ((l j / (μ i + t * l j) : ℝ) : ℂ) * (Uσᴴ * Z * Uρ) i j
  have hUσ1 : Uσᴴ * Uσ = 1 := unitary_conjTranspose_mul hσ.1.eigenvectorUnitary
  have hUσ2 : Uσ * Uσᴴ = 1 := unitary_mul_conjTranspose hσ.1.eigenvectorUnitary
  have hUρ1 : Uρᴴ * Uρ = 1 := unitary_conjTranspose_mul hρ.1.eigenvectorUnitary
  have hUρ2 : Uρ * Uρᴴ = 1 := unitary_mul_conjTranspose hρ.1.eigenvectorUnitary
  have hσ_spec : σ = Uσ * Matrix.diagonal (fun i => (μ i : ℂ)) * Uσᴴ := by
    have h := hσ.1.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose] at h
    exact h
  have hρ_inv : ρ⁻¹ = Uρ * Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ)) * Uρᴴ := by
    have h := hρ.1.spectral_theorem
    have hi := unitary_conj_diagonal_inv hρ.1.eigenvectorUnitary l
      (fun j => ne_of_gt (hρ.eigenvalues_pos j))
    conv_lhs => rw [h]
    simpa [Function.comp_def, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose] using hi
  have hres : relModRes σ ρ hσ.1 hρ.1 t Z = Uσ * M * Uρᴴ := rfl
  have hterm1 : σ * (Uσ * M * Uρᴴ) * ρ⁻¹ =
      Uσ * (Matrix.diagonal (fun i => (μ i : ℂ)) * M *
        Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ))) * Uρᴴ := by
    rw [hσ_spec, hρ_inv]
    calc Uσ * Matrix.diagonal (fun i => (μ i : ℂ)) * Uσᴴ * (Uσ * M * Uρᴴ) *
            (Uρ * Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ)) * Uρᴴ)
        = Uσ * Matrix.diagonal (fun i => (μ i : ℂ)) * (Uσᴴ * Uσ) * M * (Uρᴴ * Uρ) *
            Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ)) * Uρᴴ := by simp only [Matrix.mul_assoc]
      _ = Uσ * (Matrix.diagonal (fun i => (μ i : ℂ)) * M *
            Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ))) * Uρᴴ := by
            rw [hUσ1, hUρ1, Matrix.mul_one, Matrix.mul_one]; simp only [Matrix.mul_assoc]
  have hinner :
      Matrix.diagonal (fun i => (μ i : ℂ)) * M * Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ)) +
        (t : ℂ) • M = Uσᴴ * Z * Uρ := by
    ext i j
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Matrix.mul_diagonal,
      Matrix.diagonal_mul, M, Matrix.of_apply]
    have hl_pos : 0 < l j := hρ.eigenvalues_pos j
    have hμ_pos : 0 < μ i := hσ.eigenvalues_pos i
    have hden_pos : 0 < μ i + t * l j := by nlinarith
    have hcoef :
        (μ i : ℂ) * ((l j / (μ i + t * l j) : ℝ) : ℂ) * (((l j)⁻¹ : ℝ) : ℂ) +
        (t : ℂ) * ((l j / (μ i + t * l j) : ℝ) : ℂ) = 1 := by
      have hreal : μ i * (l j / (μ i + t * l j)) * (l j)⁻¹ + t * (l j / (μ i + t * l j)) = 1 := by
        have hl_ne : l j ≠ 0 := ne_of_gt hl_pos
        have hden_ne : μ i + t * l j ≠ 0 := ne_of_gt hden_pos
        field_simp [hl_ne, hden_ne]
      have hcast := congr_arg Complex.ofReal hreal
      simpa using hcast
    calc (μ i : ℂ) * (((l j / (μ i + t * l j) : ℝ) : ℂ) * (Uσᴴ * Z * Uρ) i j) * (((l j)⁻¹ : ℝ) : ℂ) +
            (t : ℂ) * (((l j / (μ i + t * l j) : ℝ) : ℂ) * (Uσᴴ * Z * Uρ) i j)
        = ((μ i : ℂ) * ((l j / (μ i + t * l j) : ℝ) : ℂ) * (((l j)⁻¹ : ℝ) : ℂ) +
            (t : ℂ) * ((l j / (μ i + t * l j) : ℝ) : ℂ)) * (Uσᴴ * Z * Uρ) i j := by ring
      _ = (Uσᴴ * Z * Uρ) i j := by rw [hcoef, one_mul]
  rw [hres, hterm1]
  calc Uσ * (Matrix.diagonal (fun i => (μ i : ℂ)) * M *
          Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ))) * Uρᴴ + (t : ℂ) • (Uσ * M * Uρᴴ)
      = Uσ * (Matrix.diagonal (fun i => (μ i : ℂ)) * M *
          Matrix.diagonal (fun j => (((l j)⁻¹ : ℝ) : ℂ)) + (t : ℂ) • M) * Uρᴴ := by
          rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul]
    _ = Uσ * (Uσᴴ * Z * Uρ) * Uρᴴ := by rw [hinner]
    _ = (Uσ * Uσᴴ) * Z * (Uρ * Uρᴴ) := by simp only [Matrix.mul_assoc]
    _ = Z := by rw [hUσ2, hUρ2, Matrix.one_mul, Matrix.mul_one]

private lemma relModRes_quad_formula {α : Type*} [Fintype α] [DecidableEq α]
    {σ ρ : Matrix α α ℂ} (hσ : σ.PosDef) (hρ : ρ.PosDef) {t : ℝ} (ht : 0 ≤ t) :
    ((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace.re =
      ∑ i : α, ∑ j : α,
        Complex.normSq ((star (hσ.1.eigenvectorUnitary : Matrix α α ℂ) *
          (hρ.1.eigenvectorUnitary : Matrix α α ℂ)) i j) *
          hρ.1.eigenvalues j * (hσ.1.eigenvalues i / hρ.1.eigenvalues j + t)⁻¹ := by
  let Uσ : Matrix α α ℂ := hσ.1.eigenvectorUnitary
  let Uρ : Matrix α α ℂ := hρ.1.eigenvectorUnitary
  let W : Matrix α α ℂ := Uσᴴ * Uρ
  let μ : α → ℝ := hσ.1.eigenvalues
  let l : α → ℝ := hρ.1.eigenvalues
  have hUρ1 : Uρᴴ * Uρ = 1 := unitary_conjTranspose_mul hρ.1.eigenvectorUnitary
  have hsq_coord : Uσᴴ * matSqrt ρ hρ.1 * Uρ =
      W * Matrix.diagonal (fun j => (Real.sqrt (l j) : ℂ)) := by
    unfold matSqrt
    rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
    dsimp only [W]
    calc Uσᴴ * (Uρ * Matrix.diagonal (fun j => (Real.sqrt (l j) : ℂ)) * Uρᴴ) * Uρ
        = (Uσᴴ * Uρ) * Matrix.diagonal (fun j => (Real.sqrt (l j) : ℂ)) * (Uρᴴ * Uρ) := by
            simp only [Matrix.mul_assoc]
      _ = (Uσᴴ * Uρ) * Matrix.diagonal (fun j => (Real.sqrt (l j) : ℂ)) := by
            rw [hUρ1, Matrix.mul_one]
  let A : Matrix α α ℂ := W * Matrix.diagonal (fun j => (Real.sqrt (l j) : ℂ))
  let M : Matrix α α ℂ := Matrix.of fun i j => ((l j / (μ i + t * l j) : ℝ) : ℂ) * A i j
  have hM_eq : relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1) = Uσ * M * Uρᴴ := by
    unfold relModRes; dsimp only [M, A]; rw [hsq_coord]
  have htr : ((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace =
      (Aᴴ * M).trace := by
    rw [hM_eq]
    have hdag : Aᴴ = Uρᴴ * (matSqrt ρ hρ.1)ᴴ * Uσ := by
      dsimp only [A]; rw [← hsq_coord, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
        Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    rw [hdag]
    calc ((matSqrt ρ hρ.1)ᴴ * (Uσ * M * Uρᴴ)).trace
        = (Uρᴴ * ((matSqrt ρ hρ.1)ᴴ * (Uσ * M))).trace := by
            rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
      _ = (Uρᴴ * (matSqrt ρ hρ.1)ᴴ * Uσ * M).trace := by simp only [Matrix.mul_assoc]
  rw [htr, Matrix.trace, Complex.re_sum]
  simp only [Matrix.diag_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.re_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  dsimp only [M, Matrix.of_apply, A]
  rw [Matrix.mul_diagonal]
  have hl_pos : 0 < l j := hρ.eigenvalues_pos j
  have hμ_pos : 0 < μ i := hσ.eigenvalues_pos i
  have hden_pos : 0 < μ i + t * l j := by nlinarith
  have hnorm_sq : star (W i j * (Real.sqrt (l j) : ℂ)) * (W i j * (Real.sqrt (l j) : ℂ)) =
      ((Complex.normSq (W i j) * l j : ℝ) : ℂ) := by
    rw [star_mul, Complex.star_def, Complex.conj_ofReal]
    have hW : starRingEnd ℂ (W i j) * W i j = ((Complex.normSq (W i j) : ℝ) : ℂ) := by
      rw [mul_comm, Complex.mul_conj]
    have hsq : (Real.sqrt (l j) : ℂ) * (Real.sqrt (l j) : ℂ) = (l j : ℂ) := by
      rw [← Complex.ofReal_mul, Real.mul_self_sqrt (le_of_lt hl_pos)]
    push_cast
    calc (Real.sqrt (l j) : ℂ) * starRingEnd ℂ (W i j) * (W i j * (Real.sqrt (l j) : ℂ))
        = (starRingEnd ℂ (W i j) * W i j) * ((Real.sqrt (l j) : ℂ) * (Real.sqrt (l j) : ℂ)) := by ring
      _ = ((Complex.normSq (W i j) : ℝ) : ℂ) * (l j : ℂ) := by rw [hW, hsq]
  have hre :
      (star (W i j * (Real.sqrt (l j) : ℂ)) *
        (((l j / (μ i + t * l j) : ℝ) : ℂ) * (W i j * (Real.sqrt (l j) : ℂ)))).re =
      Complex.normSq (W i j) * l j * (l j / (μ i + t * l j)) := by
    have h1 :
        star (W i j * (Real.sqrt (l j) : ℂ)) *
          (((l j / (μ i + t * l j) : ℝ) : ℂ) * (W i j * (Real.sqrt (l j) : ℂ))) =
        ((Complex.normSq (W i j) * l j * (l j / (μ i + t * l j)) : ℝ) : ℂ) := by
      calc star (W i j * (Real.sqrt (l j) : ℂ)) *
              (((l j / (μ i + t * l j) : ℝ) : ℂ) * (W i j * (Real.sqrt (l j) : ℂ)))
          = (star (W i j * (Real.sqrt (l j) : ℂ)) * (W i j * (Real.sqrt (l j) : ℂ))) *
              ((l j / (μ i + t * l j) : ℝ) : ℂ) := by ring
        _ = ((Complex.normSq (W i j) * l j : ℝ) : ℂ) * ((l j / (μ i + t * l j) : ℝ) : ℂ) := by
              rw [hnorm_sq]
        _ = ((Complex.normSq (W i j) * l j * (l j / (μ i + t * l j)) : ℝ) : ℂ) := by
              rw [← Complex.ofReal_mul]
    rw [h1, Complex.ofReal_re]
  rw [hre]
  have hfrac : l j / (μ i + t * l j) = (μ i / l j + t)⁻¹ := by
    have hl_ne : l j ≠ 0 := ne_of_gt hl_pos
    have hden_ne : μ i + t * l j ≠ 0 := ne_of_gt hden_pos
    field_simp [hl_ne, hden_ne]
  rw [hfrac]; rfl

private lemma trace_star_mul_re_comm {α : Type*} [Fintype α] [DecidableEq α]
    (A B : Matrix α α ℂ) : (Aᴴ * B).trace.re = (Bᴴ * A).trace.re := by
  have h : (Aᴴ * B)ᴴ = Bᴴ * A := by
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
  have htr : (Bᴴ * A).trace = star (Aᴴ * B).trace := by
    rw [← h, Matrix.trace_conjTranspose]
  rw [htr, Complex.star_def, Complex.conj_re]

private lemma trace_conj_sq_mul_eq {α : Type*} [Fintype α] [DecidableEq α]
    (Sσ IR B : Matrix α α ℂ) (hSσ : Sσᴴ = Sσ) (hIR : IRᴴ = IR) :
    (Bᴴ * ((Sσ * Sσ) * B * (IR * IR))).trace = ((Sσ * B * IR)ᴴ * (Sσ * B * IR)).trace := by
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hIR, hSσ]
  calc (Bᴴ * ((Sσ * Sσ) * B * (IR * IR))).trace
      = ((Bᴴ * Sσ * Sσ * B * IR) * IR).trace := by simp only [Matrix.mul_assoc]
    _ = (IR * (Bᴴ * Sσ * Sσ * B * IR)).trace := Matrix.trace_mul_comm _ IR
    _ = (IR * (Bᴴ * Sσ) * (Sσ * B * IR)).trace := by simp only [Matrix.mul_assoc]

private lemma relMod_trace_nonneg {α : Type*} [Fintype α] [DecidableEq α]
    {σ ρ : Matrix α α ℂ} (hσ : σ.PosDef) (hρ : ρ.PosDef) {t : ℝ} (ht : 0 ≤ t)
    (B : Matrix α α ℂ) :
    0 ≤ (Bᴴ * (σ * B * ρ⁻¹ + (t : ℂ) • B)).trace.re := by
  rw [Matrix.mul_add, Matrix.trace_add, Complex.add_re, Matrix.mul_smul, Matrix.trace_smul,
    smul_eq_mul, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
  have h1 : 0 ≤ (Bᴴ * (σ * B * ρ⁻¹)).trace.re := by
    have hY : (Bᴴ * (σ * B * ρ⁻¹)).trace =
        ((matSqrt σ hσ.1 * B * matInvSqrt ρ hρ.1)ᴴ * (matSqrt σ hσ.1 * B * matInvSqrt ρ hρ.1)).trace := by
      rw [← trace_conj_sq_mul_eq (matSqrt σ hσ.1) (matInvSqrt ρ hρ.1) B
        (matSqrt_herm σ hσ.1).eq (matInvSqrt_herm ρ hρ.1).eq,
        matSqrt_mul_self hσ, matInvSqrt_mul_self hρ]
    rw [hY]
    exact posSemidef_trace_re_nonneg
      (Matrix.posSemidef_conjTranspose_mul_self (matSqrt σ hσ.1 * B * matInvSqrt ρ hρ.1))
  have h2 : 0 ≤ t * (Bᴴ * B).trace.re :=
    mul_nonneg ht (posSemidef_trace_re_nonneg (Matrix.posSemidef_conjTranspose_mul_self B))
  linarith

private lemma relMod_selfadjoint_re {α : Type*} [Fintype α] [DecidableEq α]
    {σ ρ : Matrix α α ℂ} (hσ : σ.PosDef) (hρ : ρ.PosDef) (t : ℝ) (A B : Matrix α α ℂ) :
    (Aᴴ * (σ * B * ρ⁻¹ + (t : ℂ) • B)).trace.re =
      (Bᴴ * (σ * A * ρ⁻¹ + (t : ℂ) • A)).trace.re := by
  have hρinvH : ρ⁻¹ᴴ = ρ⁻¹ := (posDef_inv_posDef hρ).1.eq
  have h1 : (Aᴴ * (σ * B * ρ⁻¹)).trace.re = (Bᴴ * (σ * A * ρ⁻¹)).trace.re := by
    have hdag : (Aᴴ * (σ * B * ρ⁻¹))ᴴ = ρ⁻¹ * Bᴴ * σ * A := by
      rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
        Matrix.conjTranspose_conjTranspose, hσ.1.eq, hρinvH]
      simp only [Matrix.mul_assoc]
    have hcyc : (ρ⁻¹ * Bᴴ * σ * A).trace = (Bᴴ * (σ * A * ρ⁻¹)).trace := by
      calc (ρ⁻¹ * Bᴴ * σ * A).trace
          = (ρ⁻¹ * (Bᴴ * (σ * A))).trace := by simp only [Matrix.mul_assoc]
        _ = ((Bᴴ * (σ * A)) * ρ⁻¹).trace := Matrix.trace_mul_comm _ _
        _ = (Bᴴ * (σ * A * ρ⁻¹)).trace := by simp only [Matrix.mul_assoc]
    have htr : (Bᴴ * (σ * A * ρ⁻¹)).trace = star (Aᴴ * (σ * B * ρ⁻¹)).trace := by
      rw [← hcyc, ← hdag, Matrix.trace_conjTranspose]
    rw [htr, Complex.star_def, Complex.conj_re]
  have h2 : (Aᴴ * ((t : ℂ) • B)).trace.re = (Bᴴ * ((t : ℂ) • A)).trace.re := by
    simp only [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.mul_re,
      Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
    rw [trace_star_mul_re_comm A B]
  rw [Matrix.mul_add, Matrix.mul_add, Matrix.trace_add, Matrix.trace_add,
    Complex.add_re, Complex.add_re, h1, h2]

private lemma quantumRelEnt_integral_limit {α : Type*} [Fintype α] [DecidableEq α]
    {σ ρ : Matrix α α ℂ} (hσ : σ.PosDef) (hρ : ρ.PosDef) :
    Tendsto
      (fun R : ℝ =>
        ∫ t in (0 : ℝ)..R,
          (((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace.re -
            (1 + t)⁻¹ * ρ.trace.re))
      atTop (𝓝 (quantumRelEnt ρ σ hρ.1 hσ.1)) := by
  let Uσ := hσ.1.eigenvectorUnitary
  let Uρ := hρ.1.eigenvectorUnitary
  let W : Matrix α α ℂ := star (Uσ : Matrix α α ℂ) * (Uρ : Matrix α α ℂ)
  let μ : α → ℝ := hσ.1.eigenvalues
  let l : α → ℝ := hρ.1.eigenvalues
  have hds := unitary_doubly_stochastic Uσ Uρ
  have htr_ρ : ρ.trace.re = ∑ j : α, l j := by
    rw [hρ.1.trace_eq_sum_eigenvalues, Complex.re_sum]
    exact Finset.sum_congr rfl fun j _ => Complex.ofReal_re _
  have hpt : ∀ t : ℝ, 0 ≤ t →
      ((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace.re -
        (1 + t)⁻¹ * ρ.trace.re =
      ∑ i : α, ∑ j : α,
        Complex.normSq (W i j) * l j * (-((1 + t)⁻¹ - (μ i / l j + t)⁻¹)) := by
    intro t ht
    rw [relModRes_quad_formula hσ hρ ht, htr_ρ]
    have hsum_tr : (1 + t)⁻¹ * ∑ j : α, l j =
        ∑ i : α, ∑ j : α, Complex.normSq (W i j) * l j * (1 + t)⁻¹ := by
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      have hcol : ∑ i : α, Complex.normSq (W i j) * l j * (1 + t)⁻¹ =
          (∑ i : α, Complex.normSq (W i j)) * (l j * (1 + t)⁻¹) := by
        rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun i _ => by ring
      rw [hcol, hds.2 j, one_mul]; ring
    rw [hsum_tr]
    simp_rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have hev : (fun R : ℝ =>
      ∫ t in (0 : ℝ)..R,
        (((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace.re -
          (1 + t)⁻¹ * ρ.trace.re)) =ᶠ[atTop]
      (fun R : ℝ =>
        ∑ i : α, ∑ j : α,
          -(Complex.normSq (W i j) * l j) *
            ∫ t in (0 : ℝ)..R, ((1 + t)⁻¹ - (μ i / l j + t)⁻¹)) := by
    filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
    have hcongr : ∀ t ∈ Set.uIcc (0 : ℝ) R,
        ((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace.re -
          (1 + t)⁻¹ * ρ.trace.re =
        ∑ i : α, ∑ j : α,
          -(Complex.normSq (W i j) * l j) * ((1 + t)⁻¹ - (μ i / l j + t)⁻¹) := by
      intro t ht
      rw [Set.uIcc_of_le hR] at ht
      rw [hpt t ht.1]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
    rw [intervalIntegral.integral_congr hcongr]
    have hint : ∀ i j : α,
        IntervalIntegrable (fun t : ℝ => (1 + t)⁻¹ - (μ i / l j + t)⁻¹)
          MeasureTheory.volume 0 R := by
      intro i j
      refine ContinuousOn.intervalIntegrable ?_
      intro t ht
      rw [Set.uIcc_of_le hR] at ht
      have h1 : (1 + t) ≠ 0 := by linarith [ht.1]
      have ha : 0 < μ i / l j := div_pos (hσ.eigenvalues_pos i) (hρ.eigenvalues_pos j)
      have h2 : μ i / l j + t ≠ 0 := by linarith [ht.1]
      exact (((continuousAt_const.add continuousAt_id).inv₀ h1).sub
        ((continuousAt_const.add continuousAt_id).inv₀ h2)).continuousWithinAt
    rw [intervalIntegral_finset_sum_local Finset.univ 0 R _ fun i _ =>
      intervalIntegrable_finset_sum_local Finset.univ 0 R _ fun j _ => (hint i j).const_mul _]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [intervalIntegral_finset_sum_local Finset.univ 0 R _ fun j _ => (hint i j).const_mul _]
    refine Finset.sum_congr rfl fun j _ => intervalIntegral.integral_const_mul _ _
  have htarget :
      ∑ i : α, ∑ j : α, -(Complex.normSq (W i j) * l j) * Real.log (μ i / l j) =
      quantumRelEnt ρ σ hρ.1 hσ.1 := by
    have hspec_ρ : ρ = Unitary.conjStarAlgAut ℂ _ Uρ (Matrix.diagonal fun j => (l j : ℂ)) := by
      simpa [Function.comp_def] using hρ.1.spectral_theorem
    have htr_ρlogρ : (ρ * matLog ρ hρ.1).trace.re = ∑ j : α, l j * Real.log (l j) := by
      have hmul : ρ * matLog ρ hρ.1 =
          Unitary.conjStarAlgAut ℂ _ Uρ (Matrix.diagonal fun j => ((l j * Real.log (l j) : ℝ) : ℂ)) := by
        conv_lhs => arg 1; rw [hspec_ρ]
        unfold matLog
        rw [← map_mul, Matrix.diagonal_mul_diagonal]
        congr 1; funext j; push_cast; rfl
      rw [hmul, Unitary.conjStarAlgAut_apply, Matrix.trace_mul_cycle, Unitary.coe_star_mul_self,
        Matrix.one_mul, Matrix.trace_diagonal, Complex.re_sum]
      exact Finset.sum_congr rfl fun j _ => Complex.ofReal_re _
    have htr_ρlogσ : (ρ * matLog σ hσ.1).trace.re =
        ∑ i : α, ∑ j : α, Complex.normSq (W i j) * (l j * Real.log (μ i)) := by
      have hcomm : (ρ * matLog σ hσ.1).trace.re = (matLog σ hσ.1 * ρ).trace.re := by
        rw [Matrix.trace_mul_comm]
      rw [hcomm]
      conv_lhs => arg 1; arg 1; arg 2; rw [hspec_ρ]
      unfold matLog
      have h := trace_conj_diagonal_mul_conj_diagonal Uσ Uρ (fun i => Real.log (μ i)) l
      rw [h]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
    unfold quantumRelEnt
    rw [Matrix.mul_sub, Matrix.trace_sub, Complex.sub_re, htr_ρlogρ, htr_ρlogσ]
    have hsum_l : ∑ j : α, l j * Real.log (l j) =
        ∑ i : α, ∑ j : α, Complex.normSq (W i j) * (l j * Real.log (l j)) := by
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun j _ => by rw [← Finset.sum_mul, hds.2 j, one_mul]
    rw [hsum_l]
    simp_rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [Real.log_div (ne_of_gt (hσ.eigenvalues_pos i)) (ne_of_gt (hρ.eigenvalues_pos j))]
    ring
  rw [tendsto_congr' hev, ← htarget]
  refine tendsto_finset_sum_local Finset.univ _ _ fun i _ =>
    tendsto_finset_sum_local Finset.univ _ _ fun j _ => ?_
  exact tendsto_const_nhds.mul
    (scalar_log_integral_tendsto (μ i / l j)
      (div_pos (hσ.eigenvalues_pos i) (hρ.eigenvalues_pos j)))

private lemma continuousOn_relMod_integrand {α : Type*} [Fintype α] [DecidableEq α]
    {σ₀ ρ₀ : Matrix α α ℂ} (hσ₀ : σ₀.PosDef) (hρ₀ : ρ₀.PosDef) (R : ℝ) (_hR : 0 ≤ R) :
    ContinuousOn
      (fun t : ℝ =>
        ((matSqrt ρ₀ hρ₀.1)ᴴ * relModRes σ₀ ρ₀ hσ₀.1 hρ₀.1 t (matSqrt ρ₀ hρ₀.1)).trace.re -
          (1 + t)⁻¹ * ρ₀.trace.re)
      (Set.Icc 0 R) := by
  have heq : Set.EqOn
      (fun t : ℝ =>
        ((matSqrt ρ₀ hρ₀.1)ᴴ * relModRes σ₀ ρ₀ hσ₀.1 hρ₀.1 t (matSqrt ρ₀ hρ₀.1)).trace.re -
          (1 + t)⁻¹ * ρ₀.trace.re)
      (fun t : ℝ =>
        (∑ i : α, ∑ j : α,
          Complex.normSq ((star (hσ₀.1.eigenvectorUnitary : Matrix α α ℂ) *
            (hρ₀.1.eigenvectorUnitary : Matrix α α ℂ)) i j) *
            hρ₀.1.eigenvalues j * (hσ₀.1.eigenvalues i / hρ₀.1.eigenvalues j + t)⁻¹) -
        (1 + t)⁻¹ * ρ₀.trace.re)
      (Set.Icc 0 R) := by
    intro t ht
    dsimp only
    rw [relModRes_quad_formula hσ₀ hρ₀ ht.1]
  refine ContinuousOn.congr ?_ heq
  refine (continuousOn_finset_sum_local Finset.univ _ fun i _ =>
    continuousOn_finset_sum_local Finset.univ _ fun j _ => ?_).sub ?_
  · refine continuousOn_const.mul ?_
    intro t ht
    have ha : 0 < hσ₀.1.eigenvalues i / hρ₀.1.eigenvalues j :=
      div_pos (hσ₀.eigenvalues_pos i) (hρ₀.eigenvalues_pos j)
    have hne : hσ₀.1.eigenvalues i / hρ₀.1.eigenvalues j + t ≠ 0 := by linarith [ht.1]
    exact ((continuousAt_const.add continuousAt_id).inv₀ hne).continuousWithinAt
  · refine ContinuousOn.mul ?_ continuousOn_const
    intro t ht
    have hne : (1 : ℝ) + t ≠ 0 := by linarith [ht.1]
    exact ((continuousAt_const.add continuousAt_id).inv₀ hne).continuousWithinAt

/-- Full noncommutative Umegaki quantum relative entropy data processing inequality
(Petz contraction / Lindblad–Uhlmann monotonicity): for every finite-dimensional CPTP
Kraus channel `Φ(M) = ∑ k, K k * M * (K k)ᴴ` (`∑ k, (K k)ᴴ * K k = 1`) and every
positive-definite pair `ρ, σ : Matrix ι ι ℂ` with `Φ(ρ), Φ(σ)` positive-definite,
`D(Φ(ρ) ‖ Φ(σ)) ≤ D(ρ ‖ σ)`. Note: complete positivity is sufficient for this Petz-contraction
proof, not claimed necessary or sharp for DPI (Müller-Hermes & Reeb 2017 extends DPI to all
positive trace-preserving linear maps). -/
theorem quantumRelEnt_cptp_dpi
    {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ] {r : ℕ}
    (K : Fin r → Matrix κ ι ℂ) (hTP : ∑ k : Fin r, (K k)ᴴ * K k = 1)
    (ρ σ : Matrix ι ι ℂ) (hρ : ρ.PosDef) (hσ : σ.PosDef)
    (hΦρ : (krausChannel K ρ).PosDef) (hΦσ : (krausChannel K σ).PosDef) :
    quantumRelEnt (krausChannel K ρ) (krausChannel K σ) hΦρ.1 hΦσ.1 ≤
      quantumRelEnt ρ σ hρ.1 hσ.1 := by
  let ρ' : Matrix κ κ ℂ := krausChannel K ρ
  let σ' : Matrix κ κ ℂ := krausChannel K σ
  let Sρ : Matrix ι ι ℂ := matSqrt ρ hρ.1
  let ISρ : Matrix ι ι ℂ := matInvSqrt ρ hρ.1
  let Sρ' : Matrix κ κ ℂ := matSqrt ρ' hΦρ.1
  let ISρ' : Matrix κ κ ℂ := matInvSqrt ρ' hΦρ.1
  have hSρ2 : Sρ * Sρ = ρ := matSqrt_mul_self hρ
  have hISρ2 : ISρ * ISρ = ρ⁻¹ := matInvSqrt_mul_self hρ
  have hSρH : Sρᴴ = Sρ := (matSqrt_herm ρ hρ.1).eq
  have hSρ'2 : Sρ' * Sρ' = ρ' := matSqrt_mul_self hΦρ
  have hISρ'2 : ISρ' * ISρ' = ρ'⁻¹ := matInvSqrt_mul_self hΦρ
  have hSρ'H : Sρ'ᴴ = Sρ' := (matSqrt_herm ρ' hΦρ.1).eq
  have hISρ'H : ISρ'ᴴ = ISρ' := (matInvSqrt_herm ρ' hΦρ.1).eq
  have hSρ_inv : Sρ * ISρ = 1 ∧ ISρ * Sρ = 1 := matSqrt_mul_invSqrt hρ
  have hSρ'_inv : Sρ' * ISρ' = 1 ∧ ISρ' * Sρ' = 1 := matSqrt_mul_invSqrt hΦρ
  let Kdag : Fin r → Matrix ι κ ℂ := fun k => (K k)ᴴ
  have hKdag_unital : krausChannel Kdag 1 = 1 := by
    dsimp only [krausChannel, Kdag]
    simp only [Matrix.mul_one, Matrix.conjTranspose_conjTranspose]
    exact hTP
  let V : Matrix κ κ ℂ → Matrix ι ι ℂ := fun X => krausChannel Kdag (X * ISρ') * Sρ
  have hV_contract : ∀ X : Matrix κ κ ℂ, ((V X)ᴴ * V X).trace.re ≤ (Xᴴ * X).trace.re := by
    intro X
    let A : Matrix κ κ ℂ := X * ISρ'
    have hks := kadison_schwarz_unital_cp Kdag hKdag_unital A
    have htr_nn := posDef_mul_posSemidef_trace_re_nonneg hρ hks
    rw [Matrix.mul_sub, Matrix.trace_sub, Complex.sub_re] at htr_nn
    have hL : (ρ * ((krausChannel Kdag A)ᴴ * krausChannel Kdag A)).trace =
        ((V X)ᴴ * V X).trace := by
      dsimp only [V, A]
      rw [Matrix.conjTranspose_mul, hSρH]
      calc (ρ * ((krausChannel Kdag (X * ISρ'))ᴴ * krausChannel Kdag (X * ISρ'))).trace
          = (Sρ * Sρ * ((krausChannel Kdag (X * ISρ'))ᴴ * krausChannel Kdag (X * ISρ'))).trace := by
              rw [hSρ2]
        _ = (Sρ * ((krausChannel Kdag (X * ISρ'))ᴴ * krausChannel Kdag (X * ISρ') * Sρ)).trace := by
              rw [Matrix.mul_assoc, Matrix.trace_mul_comm]; simp only [Matrix.mul_assoc]
        _ = (Sρ * (krausChannel Kdag (X * ISρ'))ᴴ * (krausChannel Kdag (X * ISρ') * Sρ)).trace := by
              simp only [Matrix.mul_assoc]
    have hR : (ρ * krausChannel Kdag (Aᴴ * A)).trace = (Xᴴ * X).trace := by
      rw [krausChannel_adjoint_trace K ρ (Aᴴ * A)]
      dsimp only [A]
      rw [Matrix.conjTranspose_mul, hISρ'H]
      change (ρ' * (ISρ' * Xᴴ * (X * ISρ'))).trace = (Xᴴ * X).trace
      have hcancel : ISρ' * ρ' * ISρ' = 1 := by
        calc ISρ' * ρ' * ISρ' = ISρ' * (Sρ' * Sρ') * ISρ' := by rw [hSρ'2]
          _ = (ISρ' * Sρ') * (Sρ' * ISρ') := by simp only [Matrix.mul_assoc]
          _ = 1 := by rw [hSρ'_inv.2, hSρ'_inv.1, Matrix.mul_one]
      calc (ρ' * (ISρ' * Xᴴ * (X * ISρ'))).trace
          = ((ρ' * ISρ' * (Xᴴ * X)) * ISρ').trace := by simp only [Matrix.mul_assoc]
        _ = (ISρ' * (ρ' * ISρ' * (Xᴴ * X))).trace := Matrix.trace_mul_comm _ ISρ'
        _ = ((ISρ' * ρ' * ISρ') * (Xᴴ * X)).trace := by simp only [Matrix.mul_assoc]
        _ = (Xᴴ * X).trace := by rw [hcancel, Matrix.one_mul]
    rw [hL, hR] at htr_nn
    linarith
  have hV_inner_xi : ∀ X : Matrix κ κ ℂ, (Sρᴴ * V X).trace = (Sρ'ᴴ * X).trace := by
    intro X
    dsimp only [V]
    rw [hSρH, hSρ'H]
    calc (Sρ * (krausChannel Kdag (X * ISρ') * Sρ)).trace
        = ((Sρ * krausChannel Kdag (X * ISρ')) * Sρ).trace := by simp only [Matrix.mul_assoc]
      _ = (Sρ * (Sρ * krausChannel Kdag (X * ISρ'))).trace := Matrix.trace_mul_comm _ Sρ
      _ = ((Sρ * Sρ) * krausChannel Kdag (X * ISρ')).trace := by simp only [Matrix.mul_assoc]
      _ = (ρ * krausChannel Kdag (X * ISρ')).trace := by rw [hSρ2]
      _ = (ρ' * (X * ISρ')).trace := krausChannel_adjoint_trace K ρ _
      _ = ((ρ' * X) * ISρ').trace := by simp only [Matrix.mul_assoc]
      _ = (ISρ' * (ρ' * X)).trace := Matrix.trace_mul_comm _ ISρ'
      _ = (ISρ' * (Sρ' * Sρ' * X)).trace := by rw [hSρ'2]
      _ = ((ISρ' * Sρ') * Sρ' * X).trace := by simp only [Matrix.mul_assoc]
      _ = (Sρ' * X).trace := by rw [hSρ'_inv.2, Matrix.one_mul]
  have hV_mod : ∀ X : Matrix κ κ ℂ,
      ((V X)ᴴ * σ * V X * ρ⁻¹).trace.re ≤ (Xᴴ * σ' * X * ρ'⁻¹).trace.re := by
    intro X
    let A : Matrix κ κ ℂ := X * ISρ'
    have hks := kadison_schwarz_unital_cp Kdag hKdag_unital Aᴴ
    rw [Matrix.conjTranspose_conjTranspose] at hks
    have htr_nn := posDef_mul_posSemidef_trace_re_nonneg hσ hks
    rw [Matrix.mul_sub, Matrix.trace_sub, Complex.sub_re] at htr_nn
    have hL : (σ * ((krausChannel Kdag Aᴴ)ᴴ * krausChannel Kdag Aᴴ)).trace =
        ((V X)ᴴ * σ * V X * ρ⁻¹).trace := by
      rw [krausChannel_conjTranspose Kdag Aᴴ, Matrix.conjTranspose_conjTranspose,
        ← krausChannel_conjTranspose Kdag A]
      dsimp only [V, A]
      rw [Matrix.conjTranspose_mul, hSρH]
      have hcancel : Sρ * ρ⁻¹ * Sρ = 1 := by
        calc Sρ * ρ⁻¹ * Sρ = Sρ * (ISρ * ISρ) * Sρ := by rw [hISρ2]
          _ = (Sρ * ISρ) * (ISρ * Sρ) := by simp only [Matrix.mul_assoc]
          _ = 1 := by rw [hSρ_inv.1, hSρ_inv.2, Matrix.mul_one]
      calc (σ * (krausChannel Kdag (X * ISρ') * (krausChannel Kdag (X * ISρ'))ᴴ)).trace
          = ((σ * krausChannel Kdag (X * ISρ')) * (krausChannel Kdag (X * ISρ'))ᴴ).trace := by
              simp only [Matrix.mul_assoc]
        _ = ((krausChannel Kdag (X * ISρ'))ᴴ * (σ * krausChannel Kdag (X * ISρ'))).trace :=
              Matrix.trace_mul_comm _ _
        _ = ((krausChannel Kdag (X * ISρ'))ᴴ * σ * krausChannel Kdag (X * ISρ') *
              (Sρ * ρ⁻¹ * Sρ)).trace := by rw [hcancel, Matrix.mul_one]; simp only [Matrix.mul_assoc]
        _ = (((krausChannel Kdag (X * ISρ'))ᴴ * σ * krausChannel Kdag (X * ISρ') * Sρ * ρ⁻¹) *
              Sρ).trace := by simp only [Matrix.mul_assoc]
        _ = (Sρ * ((krausChannel Kdag (X * ISρ'))ᴴ * σ * krausChannel Kdag (X * ISρ') *
              Sρ * ρ⁻¹)).trace := Matrix.trace_mul_comm _ Sρ
        _ = (Sρ * (krausChannel Kdag (X * ISρ'))ᴴ * σ * (krausChannel Kdag (X * ISρ') * Sρ) *
              ρ⁻¹).trace := by simp only [Matrix.mul_assoc]
    have hR : (σ * krausChannel Kdag (A * Aᴴ)).trace = (Xᴴ * σ' * X * ρ'⁻¹).trace := by
      rw [krausChannel_adjoint_trace K σ (A * Aᴴ)]
      dsimp only [A]
      rw [Matrix.conjTranspose_mul, hISρ'H]
      change (σ' * (X * ISρ' * (ISρ' * Xᴴ))).trace = (Xᴴ * σ' * X * ρ'⁻¹).trace
      calc (σ' * (X * ISρ' * (ISρ' * Xᴴ))).trace
          = (σ' * X * (ISρ' * ISρ') * Xᴴ).trace := by simp only [Matrix.mul_assoc]
        _ = ((σ' * X * ρ'⁻¹) * Xᴴ).trace := by rw [hISρ'2]
        _ = (Xᴴ * (σ' * X * ρ'⁻¹)).trace := Matrix.trace_mul_comm _ Xᴴ
        _ = (Xᴴ * σ' * X * ρ'⁻¹).trace := by simp only [Matrix.mul_assoc]
    rw [hL, hR] at htr_nn
    linarith
  have hpt_le : ∀ t : ℝ, 0 ≤ t →
      (Sρ'ᴴ * relModRes σ' ρ' hΦσ.1 hΦρ.1 t Sρ').trace.re ≤
      (Sρᴴ * relModRes σ ρ hσ.1 hρ.1 t Sρ).trace.re := by
    intro t ht
    let x : Matrix κ κ ℂ := relModRes σ' ρ' hΦσ.1 hΦρ.1 t Sρ'
    let z : Matrix ι ι ℂ := relModRes σ ρ hσ.1 hρ.1 t Sρ
    let Dt : Matrix ι ι ℂ → Matrix ι ι ℂ := fun M => σ * M * ρ⁻¹ + (t : ℂ) • M
    have hx_eq : σ' * x * ρ'⁻¹ + (t : ℂ) • x = Sρ' := relModRes_eq_inv hΦσ hΦρ ht Sρ'
    have hz_eq : Dt z = Sρ := relModRes_eq_inv hσ hρ ht Sρ
    have hnn := relMod_trace_nonneg hσ hρ ht (V x - z)
    have hDt_sub : Dt (V x - z) = Dt (V x) - Dt z := by
      dsimp only [Dt]; rw [Matrix.mul_sub, Matrix.sub_mul, smul_sub]; abel
    have hexp :
        ((V x - z)ᴴ * Dt (V x - z)).trace.re =
        ((V x)ᴴ * Dt (V x)).trace.re - 2 * ((V x)ᴴ * Dt z).trace.re + (zᴴ * Dt z).trace.re := by
      rw [Matrix.conjTranspose_sub, hDt_sub, sub_mul, Matrix.mul_sub, Matrix.mul_sub,
        Matrix.trace_sub, Matrix.trace_sub, Matrix.trace_sub,
        Complex.sub_re, Complex.sub_re, Complex.sub_re]
      have hsym := relMod_selfadjoint_re hσ hρ t (V x) z
      dsimp only [Dt] at hsym ⊢
      linarith
    have h1 : ((V x)ᴴ * Dt (V x)).trace.re ≤ (Sρ'ᴴ * x).trace.re := by
      dsimp only [Dt]
      rw [Matrix.mul_add, Matrix.trace_add, Complex.add_re, Matrix.mul_smul, Matrix.trace_smul,
        smul_eq_mul, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero,
        ← Matrix.mul_assoc, ← Matrix.mul_assoc]
      have hm := hV_mod x
      have hc := mul_le_mul_of_nonneg_left (hV_contract x) ht
      have hrhs : (xᴴ * σ' * x * ρ'⁻¹).trace.re + t * (xᴴ * x).trace.re = (Sρ'ᴴ * x).trace.re := by
        have hstep : (xᴴ * (σ' * x * ρ'⁻¹ + (t : ℂ) • x)).trace.re =
            (xᴴ * σ' * x * ρ'⁻¹).trace.re + t * (xᴴ * x).trace.re := by
          rw [Matrix.mul_add, Matrix.trace_add, Complex.add_re, Matrix.mul_smul, Matrix.trace_smul,
            smul_eq_mul, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero,
            ← Matrix.mul_assoc, ← Matrix.mul_assoc]
        rw [← hstep, hx_eq, trace_star_mul_re_comm]
      linarith
    have h2 : ((V x)ᴴ * Dt z).trace.re = (Sρ'ᴴ * x).trace.re := by
      rw [hz_eq, trace_star_mul_re_comm, hV_inner_xi x]
    have h3 : (zᴴ * Dt z).trace.re = (Sρᴴ * z).trace.re := by
      rw [hz_eq, trace_star_mul_re_comm]
    change 0 ≤ ((V x - z)ᴴ * Dt (V x - z)).trace.re at hnn
    rw [hexp, h2, h3] at hnn
    linarith
  have htr_eq : ρ'.trace.re = ρ.trace.re := by
    dsimp only [ρ']; rw [krausChannel_trace_preserving K hTP]
  have hint_le : ∀ᶠ R : ℝ in atTop,
      (∫ t in (0 : ℝ)..R,
        (((matSqrt ρ' hΦρ.1)ᴴ * relModRes σ' ρ' hΦσ.1 hΦρ.1 t (matSqrt ρ' hΦρ.1)).trace.re -
          (1 + t)⁻¹ * ρ'.trace.re)) ≤
      (∫ t in (0 : ℝ)..R,
        (((matSqrt ρ hρ.1)ᴴ * relModRes σ ρ hσ.1 hρ.1 t (matSqrt ρ hρ.1)).trace.re -
          (1 + t)⁻¹ * ρ.trace.re)) := by
    filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with R hR
    refine intervalIntegral.integral_mono_on hR
      ((Set.uIcc_of_le hR ▸ continuousOn_relMod_integrand hΦσ hΦρ R hR).intervalIntegrable)
      ((Set.uIcc_of_le hR ▸ continuousOn_relMod_integrand hσ hρ R hR).intervalIntegrable)
      fun t ht => ?_
    rw [htr_eq]
    linarith [hpt_le t ht.1]
  exact le_of_tendsto_of_tendsto (quantumRelEnt_integral_limit hΦσ hΦρ)
    (quantumRelEnt_integral_limit hσ hρ) hint_le

/-! ### 7. Joint Convexity, Projective Pinching DPI, & Partial Trace DPI -/

private lemma posDef_fromBlocks_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosDef) :
    (Matrix.fromBlocks A (0 : Matrix ι ι ℂ) 0 B).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hA hB ⊢
  refine ⟨?_, fun z hz => ?_⟩
  · rw [Matrix.IsHermitian, Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
      hA.1.eq, hB.1.eq]
  · let zL : ι → ℂ := fun i => z (Sum.inl i)
    let zR : ι → ℂ := fun i => z (Sum.inr i)
    have hsplit :
        star z ⬝ᵥ (Matrix.fromBlocks A (0 : Matrix ι ι ℂ) 0 B) *ᵥ z =
        star zL ⬝ᵥ A *ᵥ zL + star zR ⬝ᵥ B *ᵥ zR := by
      simp [dotProduct, Matrix.mulVec, Fintype.sum_sum_type, zL, zR]
    rw [hsplit]
    have hne : zL ≠ 0 ∨ zR ≠ 0 := by
      by_contra h; push Not at h
      apply hz; funext x; cases x with
      | inl i => exact congr_fun h.1 i
      | inr i => exact congr_fun h.2 i
    rcases hne with hL | hR
    · by_cases hR0 : zR = 0
      · rw [hR0, Matrix.mulVec_zero, dotProduct_zero, add_zero]; exact hA.2 hL
      · exact add_pos (hA.2 hL) (hB.2 hR0)
    · by_cases hL0 : zL = 0
      · rw [hL0, Matrix.mulVec_zero, dotProduct_zero, zero_add]; exact hB.2 hR
      · exact add_pos (hA.2 hL0) (hB.2 hR)

private lemma matLog_fromBlocks_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A B : Matrix ι ι ℂ} (hA : A.PosDef) (hB : B.PosDef) :
    matLog (Matrix.fromBlocks A (0 : Matrix ι ι ℂ) 0 B) (posDef_fromBlocks_diag hA hB).1 =
      Matrix.fromBlocks (matLog A hA.1) 0 0 (matLog B hB.1) := by
  let UA : Matrix ι ι ℂ := hA.1.eigenvectorUnitary
  let UB : Matrix ι ι ℂ := hB.1.eigenvectorUnitary
  let Ublk : Matrix (ι ⊕ ι) (ι ⊕ ι) ℂ := Matrix.fromBlocks UA 0 0 UB
  have hUmem : Ublk ∈ Matrix.unitaryGroup (ι ⊕ ι) ℂ := by
    rw [Matrix.mem_unitaryGroup_iff]
    dsimp only [Ublk]
    rw [Matrix.star_eq_conjTranspose, Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
      Matrix.fromBlocks_multiply]
    simp only [Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add]
    have h1 : UA * UAᴴ = 1 := unitary_mul_conjTranspose hA.1.eigenvectorUnitary
    have h2 : UB * UBᴴ = 1 := unitary_mul_conjTranspose hB.1.eigenvectorUnitary
    rw [h1, h2, Matrix.fromBlocks_one]
  let U : unitaryGroup (ι ⊕ ι) ℂ := ⟨Ublk, hUmem⟩
  let d : ι ⊕ ι → ℝ := Sum.elim hA.1.eigenvalues hB.1.eigenvalues
  have hd : ∀ x : ι ⊕ ι, 0 < d x := fun x => by
    cases x with
    | inl i => exact hA.eigenvalues_pos i
    | inr i => exact hB.eigenvalues_pos i
  have hspecA : UA * Matrix.diagonal (fun i => (hA.1.eigenvalues i : ℂ)) * UAᴴ = A := by
    have h := hA.1.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose] at h
    exact h.symm
  have hspecB : UB * Matrix.diagonal (fun i => (hB.1.eigenvalues i : ℂ)) * UBᴴ = B := by
    have h := hB.1.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose] at h
    exact h.symm
  have hdiag_blk : ∀ (f g : ι → ℂ),
      Matrix.diagonal (Sum.elim f g) = Matrix.fromBlocks (Matrix.diagonal f) 0 0 (Matrix.diagonal g) := by
    intro f g; ext (i | i) (j | j) <;> simp [Matrix.diagonal_apply]
  have hblk_spec :
      Matrix.fromBlocks A (0 : Matrix ι ι ℂ) 0 B =
      Unitary.conjStarAlgAut ℂ _ U (Matrix.diagonal fun x => (d x : ℂ)) := by
    rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
    change Matrix.fromBlocks A 0 0 B = Ublk * Matrix.diagonal (fun x => (d x : ℂ)) * Ublkᴴ
    have hd_eq : (fun x : ι ⊕ ι => (d x : ℂ)) =
        Sum.elim (fun i => (hA.1.eigenvalues i : ℂ)) (fun i => (hB.1.eigenvalues i : ℂ)) := by
      funext x; cases x <;> rfl
    rw [hd_eq, hdiag_blk]
    dsimp only [Ublk]
    rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
      Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
    simp only [Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add]
    rw [hspecA, hspecB]
  rw [matLog_eq_of_unitary_diag (posDef_fromBlocks_diag hA hB) U d hd hblk_spec]
  rw [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose]
  change Ublk * Matrix.diagonal (fun x => (Real.log (d x) : ℂ)) * Ublkᴴ =
    Matrix.fromBlocks (matLog A hA.1) 0 0 (matLog B hB.1)
  have hlog_eq : (fun x : ι ⊕ ι => (Real.log (d x) : ℂ)) =
      Sum.elim (fun i => (Real.log (hA.1.eigenvalues i) : ℂ))
        (fun i => (Real.log (hB.1.eigenvalues i) : ℂ)) := by
    funext x; cases x <;> rfl
  rw [hlog_eq, hdiag_blk]
  dsimp only [Ublk]
  rw [Matrix.fromBlocks_conjTranspose, Matrix.conjTranspose_zero,
    Matrix.fromBlocks_multiply, Matrix.fromBlocks_multiply]
  simp only [matLog, Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose,
    Matrix.zero_mul, Matrix.mul_zero, add_zero, zero_add]
  rfl

private lemma partialTraceRight_posDef {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] [Nonempty κ]
    {M : Matrix (ι × κ) (ι × κ) ℂ} (hM : M.PosDef) :
    (partialTraceRight M).PosDef := by
  rw [Matrix.posDef_iff_dotProduct_mulVec] at hM ⊢
  refine ⟨?_, fun v hv => ?_⟩
  · ext i i'
    simp only [Matrix.conjTranspose_apply, partialTraceRight, Matrix.of_apply, star_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    have hh := congr_fun (congr_fun hM.1.eq (i, j)) (i', j)
    simpa [Matrix.conjTranspose_apply] using hh
  · let embed : κ → (ι × κ → ℂ) := fun j p => if p.2 = j then v p.1 else 0
    have hsum :
        star v ⬝ᵥ (partialTraceRight M) *ᵥ v =
        ∑ j : κ, star (embed j) ⬝ᵥ M *ᵥ (embed j) := by
      have hterm : ∀ j : κ,
          star (embed j) ⬝ᵥ M *ᵥ (embed j) =
          ∑ i : ι, ∑ i' : ι, star (v i) * M (i, j) (i', j) * v i' := by
        intro j
        simp only [dotProduct, Matrix.mulVec, Fintype.sum_prod_type_right, Pi.star_apply, embed]
        rw [Finset.sum_eq_single j]
        · refine Finset.sum_congr rfl fun i _ => ?_
          simp only [↓reduceIte, Finset.mul_sum]
          rw [Finset.sum_eq_single j]
          · refine Finset.sum_congr rfl fun i' _ => by simp [mul_assoc]
          · intro j' _ hj'; refine Finset.sum_eq_zero fun i' _ => by simp [hj']
          · intro hj; exact absurd (Finset.mem_univ j) hj
        · intro j' _ hj'; refine Finset.sum_eq_zero fun i _ => by simp [hj']
        · intro hj; exact absurd (Finset.mem_univ j) hj
      simp_rw [hterm]
      rw [Finset.sum_comm]
      conv_lhs =>
        simp only [dotProduct, Matrix.mulVec, partialTraceRight, Matrix.of_apply, Pi.star_apply,
          Finset.sum_mul, Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i' _ => Finset.sum_congr rfl fun j _ => by ring
    rw [hsum]
    obtain ⟨j₀⟩ := ‹Nonempty κ›
    have hpos : ∀ j : κ, (0 : ℂ) < star (embed j) ⬝ᵥ M *ᵥ (embed j) := by
      intro j
      refine hM.2 ?_
      intro h0
      apply hv; funext i
      have h := congr_fun h0 (i, j)
      simpa [embed] using h
    have hrest : (0 : ℂ) ≤ ∑ j ∈ Finset.univ.erase j₀, star (embed j) ⬝ᵥ M *ᵥ (embed j) :=
      Finset.sum_nonneg fun j _ => le_of_lt (hpos j)
    rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ j₀)]
    exact add_pos_of_pos_of_nonneg (hpos j₀) hrest

/-- Joint convexity of finite-dimensional Umegaki quantum relative entropy:
`D((1 - s) ρ₁ + s ρ₂ ‖ (1 - s) σ₁ + s σ₂) ≤ (1 - s) D(ρ₁ ‖ σ₁) + s D(ρ₂ ‖ σ₂)`. -/
theorem quantumRelEnt_joint_convexity {ι : Type*} [Fintype ι] [DecidableEq ι]
    (ρ₁ ρ₂ σ₁ σ₂ : Matrix ι ι ℂ) (hρ₁ : ρ₁.PosDef) (hρ₂ : ρ₂.PosDef)
    (hσ₁ : σ₁.PosDef) (hσ₂ : σ₂.PosDef) (s : ℝ) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    quantumRelEnt (((1 - s : ℝ) : ℂ) • ρ₁ + (s : ℂ) • ρ₂)
      (((1 - s : ℝ) : ℂ) • σ₁ + (s : ℂ) • σ₂)
      (posDef_convex_comb hρ₁ hρ₂ hs0 hs1).1 (posDef_convex_comb hσ₁ hσ₂ hs0 hs1).1 ≤
    (1 - s) * quantumRelEnt ρ₁ σ₁ hρ₁.1 hσ₁.1 + s * quantumRelEnt ρ₂ σ₂ hρ₂.1 hσ₂.1 := by
  by_cases h0 : s = 0
  · subst h0
    have h1 : ((1 - (0 : ℝ) : ℝ) : ℂ) • ρ₁ + ((0 : ℝ) : ℂ) • ρ₂ = ρ₁ := by simp
    have h2 : ((1 - (0 : ℝ) : ℝ) : ℂ) • σ₁ + ((0 : ℝ) : ℂ) • σ₂ = σ₁ := by simp
    rw [quantumRelEnt_congr _ hρ₁.1 _ hσ₁.1 h1 h2]; linarith
  · by_cases h1 : s = 1
    · subst h1
      have h1' : ((1 - (1 : ℝ) : ℝ) : ℂ) • ρ₁ + ((1 : ℝ) : ℂ) • ρ₂ = ρ₂ := by simp
      have h2' : ((1 - (1 : ℝ) : ℝ) : ℂ) • σ₁ + ((1 : ℝ) : ℂ) • σ₂ = σ₂ := by simp
      rw [quantumRelEnt_congr _ hρ₂.1 _ hσ₂.1 h1' h2']; linarith
    · have hs_pos : 0 < s := lt_of_le_of_ne hs0 (Ne.symm h0)
      have h1ms_pos : 0 < 1 - s := sub_pos.mpr (lt_of_le_of_ne hs1 h1)
      let K : Fin 2 → Matrix ι (ι ⊕ ι) ℂ := fun k =>
        if k = 0 then Matrix.of fun i x => match x with | Sum.inl j => if i = j then 1 else 0 | Sum.inr _ => 0
        else Matrix.of fun i x => match x with | Sum.inl _ => 0 | Sum.inr j => if i = j then 1 else 0
      have hTP : ∑ k : Fin 2, (K k)ᴴ * K k = 1 := by
        rw [Fin.sum_univ_two]
        ext (a | a) (b | b) <;>
          simp [K, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply, eq_comm]
      have hkraus_blk : ∀ (A B : Matrix ι ι ℂ),
          krausChannel K (Matrix.fromBlocks A 0 0 B) = A + B := by
        intro A B
        unfold krausChannel
        rw [Fin.sum_univ_two]
        ext i j
        simp only [Matrix.add_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, K,
          Fintype.sum_sum_type, ↓reduceIte, Fin.one_eq_zero_iff,
          Matrix.of_apply, Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₁₂,
          Matrix.fromBlocks_apply₂₁, Matrix.fromBlocks_apply₂₂, Matrix.zero_apply]
        simp
      let R1 : Matrix ι ι ℂ := ((1 - s : ℝ) : ℂ) • ρ₁
      let R2 : Matrix ι ι ℂ := (s : ℂ) • ρ₂
      let S1 : Matrix ι ι ℂ := ((1 - s : ℝ) : ℂ) • σ₁
      let S2 : Matrix ι ι ℂ := (s : ℂ) • σ₂
      have hR1 : R1.PosDef := posDef_smul_pos hρ₁ h1ms_pos
      have hR2 : R2.PosDef := posDef_smul_pos hρ₂ hs_pos
      have hS1 : S1.PosDef := posDef_smul_pos hσ₁ h1ms_pos
      have hS2 : S2.PosDef := posDef_smul_pos hσ₂ hs_pos
      let Rblk := Matrix.fromBlocks R1 0 0 R2
      let Sblk := Matrix.fromBlocks S1 0 0 S2
      have hRblk : Rblk.PosDef := posDef_fromBlocks_diag hR1 hR2
      have hSblk : Sblk.PosDef := posDef_fromBlocks_diag hS1 hS2
      have hΦR : (krausChannel K Rblk).PosDef := by
        rw [hkraus_blk]; exact posDef_convex_comb hρ₁ hρ₂ hs0 hs1
      have hΦS : (krausChannel K Sblk).PosDef := by
        rw [hkraus_blk]; exact posDef_convex_comb hσ₁ hσ₂ hs0 hs1
      have hdpi := quantumRelEnt_cptp_dpi K hTP Rblk Sblk hRblk hSblk hΦR hΦS
      have hblk_val :
          quantumRelEnt Rblk Sblk hRblk.1 hSblk.1 =
          (1 - s) * quantumRelEnt ρ₁ σ₁ hρ₁.1 hσ₁.1 + s * quantumRelEnt ρ₂ σ₂ hρ₂.1 hσ₂.1 := by
        unfold quantumRelEnt
        dsimp only [Rblk, Sblk]
        rw [matLog_fromBlocks_diag hR1 hR2, matLog_fromBlocks_diag hS1 hS2]
        have hsub :
            Matrix.fromBlocks (matLog R1 hR1.1) 0 0 (matLog R2 hR2.1) -
              Matrix.fromBlocks (matLog S1 hS1.1) 0 0 (matLog S2 hS2.1) =
            Matrix.fromBlocks (matLog R1 hR1.1 - matLog S1 hS1.1) 0 0
              (matLog R2 hR2.1 - matLog S2 hS2.1) := by
          ext (i | i) (j | j) <;> simp
        rw [hsub, Matrix.fromBlocks_multiply]
        simp only [Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add]
        rw [trace_fromBlocks_local, Complex.add_re]
        have hlogR1 := (matLog_spectral_functoriality ρ₁ hρ₁).2.2.2.2.2.2 (1 - s) h1ms_pos
        have hlogS1 := (matLog_spectral_functoriality σ₁ hσ₁).2.2.2.2.2.2 (1 - s) h1ms_pos
        have hlogR2 := (matLog_spectral_functoriality ρ₂ hρ₂).2.2.2.2.2.2 s hs_pos
        have hlogS2 := (matLog_spectral_functoriality σ₂ hσ₂).2.2.2.2.2.2 s hs_pos
        have hdiff1 : matLog R1 hR1.1 - matLog S1 hS1.1 = matLog ρ₁ hρ₁.1 - matLog σ₁ hσ₁.1 := by
          dsimp only [R1, S1]; rw [hlogR1, hlogS1]; abel
        have hdiff2 : matLog R2 hR2.1 - matLog S2 hS2.1 = matLog ρ₂ hρ₂.1 - matLog σ₂ hσ₂.1 := by
          dsimp only [R2, S2]; rw [hlogR2, hlogS2]; abel
        rw [hdiff1, hdiff2]
        dsimp only [R1, R2]
        rw [Matrix.smul_mul, Matrix.smul_mul, Matrix.trace_smul, Matrix.trace_smul,
          smul_eq_mul, smul_eq_mul, Complex.mul_re, Complex.mul_re,
          Complex.ofReal_re, Complex.ofReal_im, Complex.ofReal_re, Complex.ofReal_im]
        ring
      have hLHS :
          quantumRelEnt (krausChannel K Rblk) (krausChannel K Sblk) hΦR.1 hΦS.1 =
          quantumRelEnt (((1 - s : ℝ) : ℂ) • ρ₁ + (s : ℂ) • ρ₂)
            (((1 - s : ℝ) : ℂ) • σ₁ + (s : ℂ) • σ₂)
            (posDef_convex_comb hρ₁ hρ₂ hs0 hs1).1 (posDef_convex_comb hσ₁ hσ₂ hs0 hs1).1 :=
        quantumRelEnt_congr _ _ _ _ (hkraus_blk R1 R2) (hkraus_blk S1 S2)
      rw [hLHS, hblk_val] at hdpi
      exact hdpi

/-- Projective pinching data processing inequality for Umegaki relative entropy:
for any orthogonal projection resolution `{P k}`, pinching preserves strict positivity and
contracts relative entropy `D(∑ k, P k ρ P k ‖ ∑ k, P k σ P k) ≤ D(ρ ‖ σ)`. -/
theorem quantumRelEnt_pinching_dpi {ι : Type*} [Fintype ι] [DecidableEq ι] {r : ℕ}
    (P : Fin r → Matrix ι ι ℂ)
    (hPherm : ∀ k, (P k)ᴴ = P k) (hPidem : ∀ k, P k * P k = P k) (hPsum : ∑ k : Fin r, P k = 1)
    (ρ σ : Matrix ι ι ℂ) (hρ : ρ.PosDef) (hσ : σ.PosDef) :
    (∑ k : Fin r, P k * ρ * P k).PosDef ∧
    (∑ k : Fin r, P k * σ * P k).PosDef ∧
    quantumRelEnt (∑ k : Fin r, P k * ρ * P k) (∑ k : Fin r, P k * σ * P k)
      (pinching_posDef P hPherm hPidem hPsum hρ).1
      (pinching_posDef P hPherm hPidem hPsum hσ).1 ≤
    quantumRelEnt ρ σ hρ.1 hσ.1 := by
  have hPρ : (∑ k : Fin r, P k * ρ * P k).PosDef := pinching_posDef P hPherm hPidem hPsum hρ
  have hPσ : (∑ k : Fin r, P k * σ * P k).PosDef := pinching_posDef P hPherm hPidem hPsum hσ
  refine ⟨hPρ, hPσ, ?_⟩
  have hTP : ∑ k : Fin r, (P k)ᴴ * P k = 1 := by
    have h1 : ∀ k : Fin r, (P k)ᴴ * P k = P k := fun k => by rw [hPherm k, hPidem k]
    simp_rw [h1]; exact hPsum
  have hkraus : ∀ M : Matrix ι ι ℂ, krausChannel P M = ∑ k : Fin r, P k * M * P k := by
    intro M; unfold krausChannel
    refine Finset.sum_congr rfl fun k _ => by rw [hPherm k]
  have hΦρ : (krausChannel P ρ).PosDef := by rw [hkraus]; exact hPρ
  have hΦσ : (krausChannel P σ).PosDef := by rw [hkraus]; exact hPσ
  have hdpi := quantumRelEnt_cptp_dpi P hTP ρ σ hρ hσ hΦρ hΦσ
  have hLHS : quantumRelEnt (krausChannel P ρ) (krausChannel P σ) hΦρ.1 hΦσ.1 =
      quantumRelEnt (∑ k : Fin r, P k * ρ * P k) (∑ k : Fin r, P k * σ * P k) hPρ.1 hPσ.1 :=
    quantumRelEnt_congr _ _ _ _ (hkraus ρ) (hkraus σ)
  rwa [hLHS] at hdpi

/-- Partial trace data processing inequality (monotonicity under discarding subsystem `κ`):
for any nonempty `κ` and positive-definite bipartite matrices `ρ, σ : Matrix (ι × κ) (ι × κ) ℂ`,
`D(Tr_κ ρ ‖ Tr_κ σ) ≤ D(ρ ‖ σ)`. -/
theorem quantumRelEnt_partial_trace_dpi {ι κ : Type*} [Fintype ι] [DecidableEq ι]
    [Fintype κ] [DecidableEq κ] [Nonempty κ]
    (ρ σ : Matrix (ι × κ) (ι × κ) ℂ) (hρ : ρ.PosDef) (hσ : σ.PosDef) :
    (partialTraceRight ρ).PosDef ∧ (partialTraceRight σ).PosDef ∧
    quantumRelEnt (partialTraceRight ρ) (partialTraceRight σ)
      (partialTraceRight_posDef hρ).1 (partialTraceRight_posDef hσ).1 ≤
    quantumRelEnt ρ σ hρ.1 hσ.1 := by
  have hptr_ρ : (partialTraceRight ρ).PosDef := partialTraceRight_posDef hρ
  have hptr_σ : (partialTraceRight σ).PosDef := partialTraceRight_posDef hσ
  refine ⟨hptr_ρ, hptr_σ, ?_⟩
  let e : κ ≃ Fin (Fintype.card κ) := Fintype.equivFin κ
  let K : Fin (Fintype.card κ) → Matrix ι (ι × κ) ℂ := fun k =>
    Matrix.of fun i p => if i = p.1 ∧ e.symm k = p.2 then 1 else 0
  have hTP : ∑ k : Fin (Fintype.card κ), (K k)ᴴ * K k = 1 := by
    ext ⟨i₁, j₁⟩ ⟨i₂, j₂⟩
    simp only [Matrix.sum_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, K,
      Matrix.of_apply, Matrix.one_apply]
    have hreidx :
        ∑ k : Fin (Fintype.card κ),
          ∑ i : ι, star (if i = i₁ ∧ e.symm k = j₁ then (1 : ℂ) else 0) *
            (if i = i₂ ∧ e.symm k = j₂ then (1 : ℂ) else 0) =
        ∑ j : κ,
          ∑ i : ι, star (if i = i₁ ∧ j = j₁ then (1 : ℂ) else 0) *
            (if i = i₂ ∧ j = j₂ then (1 : ℂ) else 0) :=
      Fintype.sum_equiv e.symm _ _ fun _ => rfl
    rw [hreidx]
    have hterm : ∀ j : κ,
        ∑ i : ι, star (if i = i₁ ∧ j = j₁ then (1 : ℂ) else 0) *
          (if i = i₂ ∧ j = j₂ then (1 : ℂ) else 0) =
        if j = j₁ ∧ j = j₂ ∧ i₁ = i₂ then 1 else 0 := by
      intro j
      by_cases hj : j = j₁ ∧ j = j₂
      · rcases hj with ⟨rfl, rfl⟩
        simp only [true_and, and_true]
        rw [Finset.sum_eq_single i₁]
        · by_cases hi : i₁ = i₂ <;> simp [hi]
        · intro i _ hi; simp [hi]
        · intro hi; exact absurd (Finset.mem_univ i₁) hi
      · have hj' : ¬ (j = j₁ ∧ j = j₂ ∧ i₁ = i₂) := fun ⟨h1, h2, _⟩ => hj ⟨h1, h2⟩
        simp only [hj', ↓reduceIte]
        refine Finset.sum_eq_zero fun i _ => ?_
        by_cases h1 : j = j₁
        · have h2 : j ≠ j₂ := fun h2 => hj ⟨h1, h2⟩
          simp [h2]
        · simp [h1]
    simp_rw [hterm]
    rw [Finset.sum_eq_single j₁]
    · by_cases hij : (i₁, j₁) = (i₂, j₂)
      · cases hij; simp
      · have hne : ¬ (j₁ = j₂ ∧ i₁ = i₂) := fun ⟨h1, h2⟩ => hij (Prod.ext h2 h1)
        simp [hij, hne]
    · intro j _ hj; simp [hj]
    · intro hj; exact absurd (Finset.mem_univ j₁) hj
  have hkraus : ∀ M : Matrix (ι × κ) (ι × κ) ℂ, krausChannel K M = partialTraceRight M := by
    intro M
    ext i i'
    unfold krausChannel partialTraceRight
    simp only [Matrix.sum_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, K,
      Matrix.of_apply]
    have hreidx :
        ∑ k : Fin (Fintype.card κ),
          ∑ p : ι × κ, (∑ q : ι × κ, (if i = q.1 ∧ e.symm k = q.2 then (1 : ℂ) else 0) * M q p) *
            star (if i' = p.1 ∧ e.symm k = p.2 then (1 : ℂ) else 0) =
        ∑ j : κ,
          ∑ p : ι × κ, (∑ q : ι × κ, (if i = q.1 ∧ j = q.2 then (1 : ℂ) else 0) * M q p) *
            star (if i' = p.1 ∧ j = p.2 then (1 : ℂ) else 0) :=
      Fintype.sum_equiv e.symm _ _ fun _ => rfl
    rw [hreidx]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Finset.sum_eq_single (i', j)]
    · simp only [and_self, ↓reduceIte, star_one, mul_one]
      rw [Finset.sum_eq_single (i, j)]
      · simp
      · intro ⟨a, b⟩ _ hab
        have hne : ¬ (i = a ∧ j = b) := fun ⟨h1, h2⟩ => hab (Prod.ext h1.symm h2.symm)
        simp [hne]
      · intro hi; exact absurd (Finset.mem_univ (i, j)) hi
    · intro ⟨a, b⟩ _ hab
      have hne : ¬ (i' = a ∧ j = b) := fun ⟨h1, h2⟩ => hab (Prod.ext h1.symm h2.symm)
      simp [hne]
    · intro hi; exact absurd (Finset.mem_univ (i', j)) hi
  have hΦρ : (krausChannel K ρ).PosDef := by rw [hkraus]; exact hptr_ρ
  have hΦσ : (krausChannel K σ).PosDef := by rw [hkraus]; exact hptr_σ
  have hdpi := quantumRelEnt_cptp_dpi K hTP ρ σ hρ hσ hΦρ hΦσ
  have hLHS : quantumRelEnt (krausChannel K ρ) (krausChannel K σ) hΦρ.1 hΦσ.1 =
      quantumRelEnt (partialTraceRight ρ) (partialTraceRight σ) hptr_ρ.1 hptr_σ.1 :=
    quantumRelEnt_congr _ _ _ _ (hkraus ρ) (hkraus σ)
  rwa [hLHS] at hdpi

end OSTQD_P11.NoncommutativeUmegakiDPI
