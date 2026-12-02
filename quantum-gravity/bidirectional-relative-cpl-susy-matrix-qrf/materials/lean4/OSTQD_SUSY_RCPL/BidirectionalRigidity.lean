import OSTQD_SUSY_RCPL.ForwardRelativeCPL

/-!
# OSTQD_SUSY_RCPL.BidirectionalRigidity

Formalization of Paper 6 Theorem 4 (Uniform Normalized Bidirectional Relative-CPL Rigidity
in Literal Schatten-1 Trace Norm, Floor-Protected Normalized Rigidity, Universal Full-Rank
Effect Obstruction for Arbitrary `(d, M)`, **Universal `d = M` Bidirectional Collapse
Theorem** for ALL `M ≥ 2`, `ℂ²` Collapse Corollary, and Concrete `3 × 3` Matrix Exact `2√2`
Constant-Sharp Saturation Witness on `ℂ³` for `d = M + 1 = 3, M = 2`):

- `hermTraceNorm_smul` and `hermTraceNorm_eq_trace_re_of_matPSD`: exact homogeneity and
  `‖B‖₁ = Re Tr(B)` for PSD matrices;
- **Normalized-State Perturbation Lemma**: for PSD `A, B` with traces `p, q > 0`,
  `‖p⁻¹ A - q⁻¹ B‖₁ ≤ p⁻¹ ‖A - B‖₁ + |q - p| / p`;
- **Uniform Normalized Bidirectional Rigidity Theorem (Literal `hermTraceNorm` on `spectralIndicator`)**:
  under forward (`δ_F`) and backward (`δ_B`) relative CPL, for EVERY PSD `ρ = R Rᴴ` with `p_x > 0`
  (even as `p_x → 0`!) and every `0 < τ < 1`:
  `‖σ̂_x - φ̂_x‖₁ ≤ 2 √(δ_F / (1 - τ)) + δ_B / τ + max (δ_F / (1 - τ)) (δ_B / τ)`
  (and `τ = 1/2` specialization `2 √(2 δ_F) + 2 δ_B + 2 max δ_F δ_B`);
- **Floor-Protected Normalized Rigidity Theorem** for physical full-rank channels (`p_x ≥ p_min > 0`);
- **Universal Full-Rank Effect Obstruction (Arbitrary `d, M ≥ 2`)**:
  if ANY effect `E_x` has `0 < λ ≤ E_x` with eigenvalue `λ < 1` and some `E_y ≠ 0` (`y ≠ x`), then
  `λ ≤ δ_F`, `1 - λ ≤ δ_B`, `1 ≤ δ_F + δ_B`, and Bayesian retrodiction error obeys
  `(1 - δ_F) / (2 - δ_F) ≤ (1 - λ) / (2 - λ) ≤ η_B`;
- **Universal `d = M` Bidirectional Collapse Theorem (ALL `M ≥ 2`)**:
  if an `M`-outcome CP instrument on `ℂ^M` has all nonzero effects summing to `1_M` and at least
  one effect of rank `≥ 2` (i.e., not a sharp rank-1 PVM), then:
  - `1 ≤ M * δ_F + δ_B` ALWAYS, and
  - whenever `δ_F < 1 / (M - 1)`, `(1 - δ_F) * (1 - (M - 1) * δ_F) ≤ δ_B`!
  Together with explicit continuous `d = M + 1` families, this proves `d = M + 1` is the exact
  sharp dimension threshold across ALL `M ≥ 2`!
- **Exact `2√2` Constant-Sharp Saturation Witness on `ℂ³` (`d = M + 1 = 3, M = 2`)** achieving
  `δ_F = δ_B = (1/2) sin² θ` and exact trace distance `2 sin θ = 2 √(2 δ_F)` for all `θ ∈ (0, π/2)`.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_SUSY_RCPL

/-- For any PSD Hermitian matrix `B`, its literal Schatten-1 trace norm equals `Re Tr(B)`. -/
theorem hermTraceNorm_eq_trace_re_of_matPSD {d : ℕ} {B : Matrix (Fin d) (Fin d) ℂ}
    (hB : B.IsHermitian) (hPSD : MatPSD B) :
    hermTraceNorm hB = (B.trace).re := by
  unfold hermTraceNorm
  rw [hB.trace_eq_sum_eigenvalues]
  simp only [Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => abs_of_nonneg (eigenvalues_nonneg_of_matPSD hB hPSD i)

/-- Real scalar homogeneity of `hermTraceNorm`: `‖(c : ℂ) • H‖₁ = |c| * ‖H‖₁`. -/
theorem hermTraceNorm_smul {d : ℕ} (c : ℝ) {H : Matrix (Fin d) (Fin d) ℂ}
    (hH : H.IsHermitian) (hcH : ((c : ℂ) • H).IsHermitian) :
    hermTraceNorm hcH = |c| * hermTraceNorm hH := by
  apply le_antisymm
  · refine hermTraceNorm_le_of_contraction_bound hcH fun X hX => ?_
    rw [Matrix.mul_smul, Matrix.trace_smul, norm_smul, Complex.norm_real, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_left (dual_contraction_le_hermTraceNorm hH hX) (abs_nonneg c)
  · have hsign := dual_contraction_le_hermTraceNorm hcH (hermSign_isLeftContraction hH)
    rw [Matrix.mul_smul, Matrix.trace_smul, norm_smul, Complex.norm_real, Real.norm_eq_abs,
      norm_trace_hermSign_mul hH] at hsign
    exact hsign

/-- `hermTraceNorm` is invariant under negation `‖-H‖₁ = ‖H‖₁`. -/
theorem hermTraceNorm_neg {d : ℕ} {H : Matrix (Fin d) (Fin d) ℂ}
    (hH : H.IsHermitian) (hnH : (-H).IsHermitian) :
    hermTraceNorm hnH = hermTraceNorm hH := by
  have heq : (-H) = ((-1 : ℝ) : ℂ) • H := by simp
  have h1 : (((-1 : ℝ) : ℂ) • H).IsHermitian := by rw [← heq]; exact hnH
  have h2 := hermTraceNorm_smul (-1) hH h1
  have h3 : hermTraceNorm hnH = hermTraceNorm h1 := hermTraceNorm_congr heq hnH h1
  rw [h3, h2]; norm_num

/-- **Normalized-State Trace-Norm Perturbation Lemma**:
For PSD Hermitian matrices `A, B` with traces `p = Re Tr(A) > 0` and `q = Re Tr(B) > 0`,
`‖p⁻¹ A - q⁻¹ B‖₁ ≤ p⁻¹ ‖A - B‖₁ + |q - p| / p`. -/
theorem normalized_state_traceNorm_diff_le {d : ℕ}
    {A B : Matrix (Fin d) (Fin d) ℂ}
    (_hA : A.IsHermitian) (hB : B.IsHermitian) (hB_psd : MatPSD B)
    (hp : 0 < (A.trace).re) (hq : 0 < (B.trace).re)
    (hSub : (A - B).IsHermitian)
    (hNormDiff : ((((A.trace).re⁻¹ : ℝ) : ℂ) • A - (((B.trace).re⁻¹ : ℝ) : ℂ) • B).IsHermitian) :
    hermTraceNorm hNormDiff ≤
      ((A.trace).re)⁻¹ * hermTraceNorm hSub + |(B.trace).re - (A.trace).re| / (A.trace).re := by
  let p := (A.trace).re
  let q := (B.trace).re
  have hT1 : (((p⁻¹ : ℝ) : ℂ) • (A - B)).IsHermitian := by
    unfold Matrix.IsHermitian; rw [Matrix.conjTranspose_smul, hSub.eq]; simp
  have hT2 : ((((p⁻¹ - q⁻¹ : ℝ) : ℂ)) • B).IsHermitian := by
    unfold Matrix.IsHermitian; rw [Matrix.conjTranspose_smul, hB.eq]; simp
  have hdecomp : (((p⁻¹ : ℝ) : ℂ) • A - ((q⁻¹ : ℝ) : ℂ) • B) =
      (((p⁻¹ : ℝ) : ℂ) • (A - B)) + ((((p⁻¹ - q⁻¹ : ℝ) : ℂ)) • B) := by
    push_cast; rw [smul_sub, sub_smul]; abel
  have hsumH : ((((p⁻¹ : ℝ) : ℂ) • (A - B)) + ((((p⁻¹ - q⁻¹ : ℝ) : ℂ)) • B)).IsHermitian := by
    rw [← hdecomp]; exact hNormDiff
  have hnorm_eq : hermTraceNorm hNormDiff = hermTraceNorm hsumH :=
    hermTraceNorm_congr hdecomp hNormDiff hsumH
  rw [hnorm_eq]
  refine le_trans (hermTraceNorm_add_le hT1 hT2 hsumH) ?_
  rw [hermTraceNorm_smul p⁻¹ hSub hT1, hermTraceNorm_smul (p⁻¹ - q⁻¹) hB hT2,
    abs_of_pos (inv_pos.mpr hp), hermTraceNorm_eq_trace_re_of_matPSD hB hB_psd]
  have hcoeff : |p⁻¹ - q⁻¹| * q = |q - p| / p := by
    have hp' : p ≠ 0 := hp.ne'
    have hq' : q ≠ 0 := hq.ne'
    have hdiff : p⁻¹ - q⁻¹ = (q - p) / (p * q) := by
      field_simp [hp', hq']
    rw [hdiff, abs_div, abs_of_pos (mul_pos hp hq)]
    field_simp [hp', hq']
    ring
  rw [hcoeff]

/-- Abstract bidirectional Schatten-1 rigidity lemma for ANY orthogonal projector `P`,
given explicit relative forward leakage `α` (`Re Tr((1 - P) σ_x) ≤ α * p`) and relative
backward cross-branch leakage `β` (`Re Tr(∑_{y≠x} P σ_y P) ≤ β * p`). -/
theorem bidirectional_proj_rigidity_of_leakage {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x : Fin M) (R P : Matrix (Fin d) (Fin d) ℂ)
    (hPh : P.IsHermitian) (hPid : P * P = P)
    {α β : ℝ}
    (hp_pos : 0 < ((cpApply (K x) (R * Rᴴ)).trace).re)
    (hq_pos : 0 < ((P * (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) * P).trace).re)
    (h1mP_tr_le : (((1 - P) * cpApply (K x) (R * Rᴴ)).trace).re ≤
      α * ((cpApply (K x) (R * Rᴴ)).trace).re)
    (hC_tr_le : ((∑ y ∈ Finset.univ.erase x, P * cpApply (K y) (R * Rᴴ) * P).trace).re ≤
      β * ((cpApply (K x) (R * Rᴴ)).trace).re)
    (hSigH : (cpApply (K x) (R * Rᴴ)).IsHermitian)
    (hCompH : (P * (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) * P).IsHermitian)
    (hSubH : (cpApply (K x) (R * Rᴴ) -
      P * (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) * P).IsHermitian)
    (hNormDiffH :
      (((((cpApply (K x) (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply (K x) (R * Rᴴ) -
      ((((P * (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) * P).trace).re⁻¹ : ℝ) : ℂ) •
      (P * (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) * P)).IsHermitian) :
    (((cpApply (K x) (R * Rᴴ)).trace).re)⁻¹ * hermTraceNorm hSubH ≤
      2 * Real.sqrt α + β ∧
    hermTraceNorm hNormDiffH ≤
      2 * Real.sqrt α + β + max α β := by
  let σ : Fin M → Matrix (Fin d) (Fin d) ℂ := fun y => cpApply (K y) (R * Rᴴ)
  let Φ := ∑ y : Fin M, σ y
  let comp := P * Φ * P
  let p := ((σ x).trace).re
  let q := (comp.trace).re
  let C := ∑ y ∈ Finset.univ.erase x, P * σ y * P
  have h1Ph : (1 - P).IsHermitian := one_sub_proj_isHermitian hPh
  have h1Pid : (1 - P) * (1 - P) = 1 - P := one_sub_proj_idempotent hPid
  have hΦ_split : Φ = σ x + ∑ y ∈ Finset.univ.erase x, σ y :=
    (Finset.add_sum_erase Finset.univ σ (Finset.mem_univ x)).symm
  have hcomp_split : comp = P * σ x * P + C := by
    simp only [comp, hΦ_split, Matrix.mul_add, Matrix.add_mul, Matrix.mul_sum, Matrix.sum_mul, C]
  have hbranch_psd : ∀ y : Fin M, MatPSD (P * σ y * P) := by
    intro y v
    simp only [σ, cpApply, Matrix.mul_sum, Matrix.sum_mul, Matrix.sum_mulVec, dotProduct_sum,
      Complex.re_sum]
    refine Finset.sum_nonneg fun γ _ => ?_
    let w := (P * K y γ * R)ᴴ.mulVec v
    have hq1 : dotProduct (star v) ((P * (K y γ * (R * Rᴴ) * (K y γ)ᴴ) * P).mulVec v) =
        dotProduct (star w) w := by
      have hmat : P * (K y γ * (R * Rᴴ) * (K y γ)ᴴ) * P =
          (P * K y γ * R) * (P * K y γ * R)ᴴ := by
        rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hPh.eq]
        simp only [Matrix.mul_assoc]
      rw [hmat, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
      congr 1; ext i
      simp only [w, Matrix.vecMul, Matrix.mulVec, dotProduct, Pi.star_apply,
        Matrix.conjTranspose_apply, star_sum, star_mul', star_star]
      refine Finset.sum_congr rfl fun j _ => by ring
    rw [hq1]
    simp only [dotProduct, Complex.re_sum, Pi.star_apply]
    refine Finset.sum_nonneg fun i _ => ?_
    rw [Complex.star_def, Complex.conj_mul']
    exact_mod_cast sq_nonneg ‖w i‖
  have hC_psd : MatPSD C := by
    intro v
    simp only [C, Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
    exact Finset.sum_nonneg fun y _ => hbranch_psd y v
  have hcomp_psd : MatPSD comp := by
    rw [hcomp_split]
    exact matPSD_add (hbranch_psd x) hC_psd
  have hCH : C.IsHermitian := by
    unfold Matrix.IsHermitian
    simp only [C, Matrix.conjTranspose_sum]
    refine Finset.sum_congr rfl fun y _ => ?_
    have hσyH : (σ y).IsHermitian := by
      unfold Matrix.IsHermitian; simp only [σ, cpApply, Matrix.conjTranspose_sum]
      refine Finset.sum_congr rfl fun γ _ => ?_
      simp [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hPh.eq, hσyH.eq, Matrix.mul_assoc]
  -- Bound ‖σ_x - comp‖₁ ≤ ‖σ_x - P σ_x P‖₁ + Tr(C)
  have hLocH : (σ x - P * σ x * P).IsHermitian := by
    unfold Matrix.IsHermitian
    rw [Matrix.conjTranspose_sub, hSigH.eq, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
      hPh.eq, hSigH.eq, Matrix.mul_assoc]
  have hnCH : (-C).IsHermitian := by
    unfold Matrix.IsHermitian; rw [Matrix.conjTranspose_neg, hCH.eq]
  have hsub_split : σ x - comp = (σ x - P * σ x * P) + (-C) := by
    rw [hcomp_split]; abel
  have hsub_addH : ((σ x - P * σ x * P) + (-C)).IsHermitian := by
    rw [← hsub_split]; exact hSubH
  have hsub_norm_le : hermTraceNorm hSubH ≤ hermTraceNorm hLocH + (C.trace).re := by
    have heq : hermTraceNorm hSubH = hermTraceNorm hsub_addH :=
      hermTraceNorm_congr hsub_split hSubH hsub_addH
    rw [heq]
    refine le_trans (hermTraceNorm_add_le hLocH hnCH hsub_addH) ?_
    rw [hermTraceNorm_neg hCH hnCH, hermTraceNorm_eq_trace_re_of_matPSD hCH hC_psd]
  -- Gentle measurement on scaled R_hat = (1/√p) • R: p⁻¹ ‖σ_x - P σ_x P‖₁ ≤ 2 √α!
  let R_hat : Matrix (Fin d) (Fin d) ℂ := (((Real.sqrt p)⁻¹ : ℝ) : ℂ) • R
  have hRhat : R_hat * R_hatᴴ = ((p⁻¹ : ℝ) : ℂ) • (R * Rᴴ) := by
    simp only [R_hat, Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    have hstar : star ((((Real.sqrt p)⁻¹ : ℝ) : ℂ)) = (((Real.sqrt p)⁻¹ : ℝ) : ℂ) := by simp
    rw [hstar]
    have hsq : (((Real.sqrt p)⁻¹ : ℝ) : ℂ) * (((Real.sqrt p)⁻¹ : ℝ) : ℂ) = ((p⁻¹ : ℝ) : ℂ) := by
      have hr : (Real.sqrt p)⁻¹ * (Real.sqrt p)⁻¹ = p⁻¹ := by
        rw [← mul_inv, Real.mul_self_sqrt hp_pos.le]
      exact_mod_cast hr
    rw [hsq]
  have hcp_smul : cpApply (K x) (((p⁻¹ : ℝ) : ℂ) • (R * Rᴴ)) = ((p⁻¹ : ℝ) : ℂ) • σ x := by
    unfold σ cpApply; rw [Finset.smul_sum]
    refine Finset.sum_congr rfl fun γ _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
  have hsig_eq : (∑ γ : Fin r, (K x γ * R_hat) * (K x γ * R_hat)ᴴ) = ((p⁻¹ : ℝ) : ℂ) • σ x := by
    have h1 : (∑ γ : Fin r, (K x γ * R_hat) * (K x γ * R_hat)ᴴ) = cpApply (K x) (R_hat * R_hatᴴ) := by
      unfold cpApply; refine Finset.sum_congr rfl fun γ _ => ?_
      rw [Matrix.conjTranspose_mul]; simp only [Matrix.mul_assoc]
    rw [h1, hRhat, hcp_smul]
  have hloc_mat : ((p⁻¹ : ℝ) : ℂ) • (σ x - P * σ x * P) =
      (∑ γ : Fin r, (K x γ * R_hat) * (K x γ * R_hat)ᴴ) -
        P * (∑ γ : Fin r, (K x γ * R_hat) * (K x γ * R_hat)ᴴ) * P := by
    rw [hsig_eq, smul_sub, Matrix.mul_smul, Matrix.smul_mul]
  have hLocScaledH : (((p⁻¹ : ℝ) : ℂ) • (σ x - P * σ x * P)).IsHermitian := by
    unfold Matrix.IsHermitian; rw [Matrix.conjTranspose_smul, hLocH.eq]; simp
  have hDiff_hat : ((∑ γ : Fin r, (K x γ * R_hat) * (K x γ * R_hat)ᴴ) -
      P * (∑ γ : Fin r, (K x γ * R_hat) * (K x γ * R_hat)ᴴ) * P).IsHermitian := by
    rw [← hloc_mat]; exact hLocScaledH
  have hgml := multi_kraus_gentle_measurement_traceNorm (K x) R_hat P hPh hPid hDiff_hat
  have hsum1 : (∑ γ : Fin r, frobSq (K x γ * R_hat)) = 1 := by
    rw [← cpApply_trace_re_eq_sum_frobSq (K x) R_hat, hRhat, hcp_smul, Matrix.trace_smul,
      smul_eq_mul, Complex.re_ofReal_mul]
    exact inv_mul_cancel₀ hp_pos.ne'
  have hsum2 : (∑ γ : Fin r, frobSq ((1 - P) * (K x γ * R_hat))) =
      p⁻¹ * (((1 - P) * σ x).trace).re := by
    rw [← cpApply_psd_mul_re_eq_sum_frobSq (K x) R_hat (1 - P) h1Ph h1Pid, hRhat, hcp_smul,
      Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul,
      Matrix.trace_mul_comm (σ x) (1 - P)]
  have hloc_bnd : p⁻¹ * hermTraceNorm hLocH ≤ 2 * Real.sqrt α := by
    have hnorm_sc : p⁻¹ * hermTraceNorm hLocH = hermTraceNorm hDiff_hat := by
      rw [← abs_of_pos (inv_pos.mpr hp_pos), ← hermTraceNorm_smul p⁻¹ hLocH hLocScaledH,
        hermTraceNorm_congr hloc_mat hLocScaledH hDiff_hat]
    rw [hnorm_sc]
    refine le_trans hgml ?_
    rw [hsum1, one_mul, hsum2]
    have hle : p⁻¹ * (((1 - P) * σ x).trace).re ≤ α := by
      have h1 := mul_le_mul_of_nonneg_left h1mP_tr_le (inv_nonneg.mpr hp_pos.le)
      have h2 : p⁻¹ * (α * p) = α := by rw [mul_left_comm, inv_mul_cancel₀ hp_pos.ne', mul_one]
      linarith
    exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hle) (by norm_num)
  have hC_bnd : p⁻¹ * (C.trace).re ≤ β := by
    have h1 := mul_le_mul_of_nonneg_left hC_tr_le (inv_nonneg.mpr hp_pos.le)
    have h2 : p⁻¹ * (β * p) = β := by rw [mul_left_comm, inv_mul_cancel₀ hp_pos.ne', mul_one]
    linarith
  -- Part 1: Unnormalized relative bound
  have hpart1 : p⁻¹ * hermTraceNorm hSubH ≤ 2 * Real.sqrt α + β := by
    have h1 := mul_le_mul_of_nonneg_left hsub_norm_le (inv_nonneg.mpr hp_pos.le)
    rw [mul_add] at h1
    linarith
  -- Part 2: |q - p| / p ≤ max α β
  have hq_minus_p : q - p = (C.trace).re - (((1 - P) * σ x).trace).re := by
    have h1 : q = ((P * σ x * P).trace).re + (C.trace).re := by
      simp only [q, hcomp_split, Matrix.trace_add, Complex.add_re]
    have h2 : ((P * σ x * P).trace).re = p - (((1 - P) * σ x).trace).re := by
      have h3 : (P * σ x * P).trace = (P * σ x).trace := by
        rw [Matrix.trace_mul_comm (P * σ x) P, ← Matrix.mul_assoc, hPid]
      have h4 : (P * σ x).trace + ((1 - P) * σ x).trace = (σ x).trace := by
        rw [← Matrix.trace_add, ← Matrix.add_mul, add_sub_cancel, Matrix.one_mul]
      have h5 := congrArg Complex.re h4
      rw [Complex.add_re] at h5
      rw [h3]; linarith
    linarith
  have hC_tr_nonneg : 0 ≤ (C.trace).re := by
    rw [← hermTraceNorm_eq_trace_re_of_matPSD hCH hC_psd]; exact hermTraceNorm_nonneg hCH
  have h1mP_tr_nonneg : 0 ≤ (((1 - P) * σ x).trace).re := by
    rw [Matrix.trace_mul_comm, cpApply_psd_mul_re_eq_sum_frobSq (K x) R (1 - P) h1Ph h1Pid]
    exact Finset.sum_nonneg fun _ _ => frobSq_nonneg _
  have habs_qp : |q - p| / p ≤ max α β := by
    rw [hq_minus_p, div_le_iff₀ hp_pos, abs_le]
    constructor
    · have hle : (((1 - P) * σ x).trace).re ≤ max α β * p :=
        le_trans h1mP_tr_le (mul_le_mul_of_nonneg_right (le_max_left _ _) hp_pos.le)
      linarith
    · have hle : (C.trace).re ≤ max α β * p :=
        le_trans hC_tr_le (mul_le_mul_of_nonneg_right (le_max_right _ _) hp_pos.le)
      linarith
  refine ⟨hpart1, ?_⟩
  have hpert := normalized_state_traceNorm_diff_le hSigH hCompH hcomp_psd hp_pos hq_pos hSubH hNormDiffH
  linarith

/-- **Uniform Normalized Bidirectional Relative-CPL Rigidity Theorem (Theorem 4(a))**:
For ANY finite `d, M, r`, ANY `0 < τ < 1`, ANY `δ_F, δ_B ≥ 0`, and ANY PSD state `ρ = R Rᴴ`
with `p_x = Re Tr(I_x(ρ)) > 0` (EVEN AS `p_x → 0`!) and compressed trace `q_x = Re Tr(P_τ Φ(ρ) P_τ) > 0`:
under forward (`I_x†(1 - E_x) ≤ δ_F E_x`) and backward (`∑_{y≠x} I_y†(E_x) ≤ δ_B E_x`) relative CPL,
letting `P_τ = spectralIndicator hE_x τ`, the literal Schatten-1 trace distance satisfies:
- Unnormalized relative error: `p_x⁻¹ ‖σ_x - P_τ Φ(ρ) P_τ‖₁ ≤ 2 √(δ_F / (1 - τ)) + δ_B / τ`,
- Normalized state error: `‖σ̂_x - φ̂_x‖₁ ≤ 2 √(δ_F / (1 - τ)) + δ_B / τ + max (δ_F / (1 - τ)) (δ_B / τ)`. -/
theorem bidirectional_relative_cpl_uniform_rigidity {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x : Fin M) (R : Matrix (Fin d) (Fin d) ℂ)
    {δ_F δ_B τ : ℝ} (_hδF : 0 ≤ δ_F) (_hδB : 0 ≤ δ_B) (hτ0 : 0 < τ) (hτ1 : τ < 1)
    (hE_le1 : MatLE (branchEffect (K x)) 1)
    (hFwd : MatLE (cpDual (K x) (1 - branchEffect (K x))) ((δ_F : ℂ) • branchEffect (K x)))
    (hBwd : MatLE (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x)))
      ((δ_B : ℂ) • branchEffect (K x)))
    (hp_pos : 0 < ((cpApply (K x) (R * Rᴴ)).trace).re)
    (hq_pos : 0 < ((spectralIndicator (branchEffect_isHermitian (K x)) τ *
      (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re)
    (hSigH : (cpApply (K x) (R * Rᴴ)).IsHermitian)
    (hCompH : (spectralIndicator (branchEffect_isHermitian (K x)) τ *
      (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).IsHermitian)
    (hSubH : (cpApply (K x) (R * Rᴴ) -
      spectralIndicator (branchEffect_isHermitian (K x)) τ *
      (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).IsHermitian)
    (hNormDiffH :
      (((((cpApply (K x) (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply (K x) (R * Rᴴ) -
      ((((spectralIndicator (branchEffect_isHermitian (K x)) τ *
        (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re⁻¹ : ℝ) : ℂ) •
      (spectralIndicator (branchEffect_isHermitian (K x)) τ *
        (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ)).IsHermitian) :
    (((cpApply (K x) (R * Rᴴ)).trace).re)⁻¹ * hermTraceNorm hSubH ≤
      2 * Real.sqrt (δ_F / (1 - τ)) + δ_B / τ ∧
    hermTraceNorm hNormDiffH ≤
      2 * Real.sqrt (δ_F / (1 - τ)) + δ_B / τ + max (δ_F / (1 - τ)) (δ_B / τ) := by
  have hPh := spectralIndicator_isHermitian (branchEffect_isHermitian (K x)) τ
  have hPid := spectralIndicator_idempotent (branchEffect_isHermitian (K x)) τ
  have hpeq : ((R * Rᴴ * branchEffect (K x)).trace).re = ((cpApply (K x) (R * Rᴴ)).trace).re := by
    have := trace_cpApply_eq_trace_cpDual (K x) (R * Rᴴ) 1
    simp only [Matrix.mul_one] at this; exact congrArg Complex.re this.symm
  have h1mP_tr_le : (((1 - spectralIndicator (branchEffect_isHermitian (K x)) τ) *
      cpApply (K x) (R * Rᴴ)).trace).re ≤
      (δ_F / (1 - τ)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
    have hcomp1 := one_sub_spectralIndicator_le (branchEffect_isHermitian (K x)) hE_le1 hτ1.le
    have htr := trace_mul_psd_le_of_matLE (matLE_trans (cpDual_mono (K x) hcomp1) hFwd) R
    rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul,
      Complex.re_ofReal_mul, Matrix.trace_mul_comm (cpApply (K x) (R * Rᴴ)),
      Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul, hpeq] at htr
    have h1mτ : 0 < 1 - τ := by linarith
    rw [div_mul_eq_mul_div, le_div_iff₀ h1mτ]; linarith
  have hC_tr_le : ((∑ y ∈ Finset.univ.erase x,
      spectralIndicator (branchEffect_isHermitian (K x)) τ * cpApply (K y) (R * Rᴴ) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re ≤
      (δ_B / τ) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
    have hτP := spectralIndicator_le_effect (branchEffect_isHermitian (K x))
      (branchEffect_matPSD (K x)) hτ0.le
    have hsum_mono : MatLE
        (∑ y ∈ Finset.univ.erase x,
          cpDual (K y) ((τ : ℂ) • spectralIndicator (branchEffect_isHermitian (K x)) τ))
        (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x))) := by
      intro v; rw [← Finset.sum_sub_distrib, Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
      exact Finset.sum_nonneg fun y _ => cpDual_mono (K y) hτP v
    have htr := trace_mul_psd_le_of_matLE (matLE_trans hsum_mono hBwd) R
    have hpull : (∑ y ∈ Finset.univ.erase x,
        cpDual (K y) ((τ : ℂ) • spectralIndicator (branchEffect_isHermitian (K x)) τ)) =
        (τ : ℂ) • (∑ y ∈ Finset.univ.erase x,
          cpDual (K y) (spectralIndicator (branchEffect_isHermitian (K x)) τ)) := by
      rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun y _ => ?_
      unfold cpDual; rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun γ _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
    have hC_eq : ((∑ y ∈ Finset.univ.erase x,
        spectralIndicator (branchEffect_isHermitian (K x)) τ * cpApply (K y) (R * Rᴴ) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ).trace) =
        (R * Rᴴ * ∑ y ∈ Finset.univ.erase x,
          cpDual (K y) (spectralIndicator (branchEffect_isHermitian (K x)) τ)).trace := by
      rw [Matrix.trace_sum, Matrix.mul_sum, Matrix.trace_sum]
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [Matrix.trace_mul_comm (_ * cpApply (K y) (R * Rᴴ)), ← Matrix.mul_assoc, hPid,
        Matrix.trace_mul_comm _ (cpApply (K y) (R * Rᴴ)), trace_cpApply_eq_trace_cpDual]
    rw [hpull, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul,
      Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul, hpeq, ← hC_eq] at htr
    rw [div_mul_eq_mul_div, le_div_iff₀ hτ0]; linarith
  exact bidirectional_proj_rigidity_of_leakage K x R
    (spectralIndicator (branchEffect_isHermitian (K x)) τ) hPh hPid
    hp_pos hq_pos h1mP_tr_le hC_tr_le hSigH hCompH hSubH hNormDiffH

/-- **Floor-Protected Normalized Rigidity Theorem (Theorem 4(e))**:
For physical channels whose effects are strictly full-rank (hence obstructed from vanishing all-input
relative CPL by Theorem 4(b)) yet satisfy additive operator bounds `I_x†(1 - E_x) ≤ ε_F • 1` and
`∑_{y≠x} I_y†(E_x) ≤ ε_B • 1`, on EVERY normalized input `ρ = R Rᴴ` (`Re Tr(ρ) = 1`) exceeding the
probability floor `p_x = Re Tr(I_x(ρ)) ≥ p_min > 0`, the literal Schatten-1 trace distance obeys:
`‖σ̂_x - φ̂_x‖₁ ≤ 2 √(ε_F / ((1 - τ) p_min)) + ε_B / (τ p_min) + max (ε_F / ((1 - τ) p_min)) (ε_B / (τ p_min))`. -/
theorem floor_protected_normalized_rigidity {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x : Fin M) (R : Matrix (Fin d) (Fin d) ℂ)
    {ε_F ε_B τ p_min : ℝ} (hεF : 0 ≤ ε_F) (hεB : 0 ≤ ε_B)
    (hτ0 : 0 < τ) (hτ1 : τ < 1) (hpmin_pos : 0 < p_min)
    (hTr_one : ((R * Rᴴ).trace).re = 1)
    (hFloor : p_min ≤ ((cpApply (K x) (R * Rᴴ)).trace).re)
    (hE_le1 : MatLE (branchEffect (K x)) 1)
    (hFwd_add : MatLE (cpDual (K x) (1 - branchEffect (K x))) ((ε_F : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)))
    (hBwd_add : MatLE (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x)))
      ((ε_B : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)))
    (hq_pos : 0 < ((spectralIndicator (branchEffect_isHermitian (K x)) τ *
      (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re)
    (hSigH : (cpApply (K x) (R * Rᴴ)).IsHermitian)
    (hCompH : (spectralIndicator (branchEffect_isHermitian (K x)) τ *
      (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).IsHermitian)
    (hSubH : (cpApply (K x) (R * Rᴴ) -
      spectralIndicator (branchEffect_isHermitian (K x)) τ *
      (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).IsHermitian)
    (hNormDiffH :
      (((((cpApply (K x) (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply (K x) (R * Rᴴ) -
      ((((spectralIndicator (branchEffect_isHermitian (K x)) τ *
        (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re⁻¹ : ℝ) : ℂ) •
      (spectralIndicator (branchEffect_isHermitian (K x)) τ *
        (∑ y : Fin M, cpApply (K y) (R * Rᴴ)) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ)).IsHermitian) :
    hermTraceNorm hNormDiffH ≤
      2 * Real.sqrt (ε_F / ((1 - τ) * p_min)) + ε_B / (τ * p_min) +
        max (ε_F / ((1 - τ) * p_min)) (ε_B / (τ * p_min)) := by
  have hp_pos : 0 < ((cpApply (K x) (R * Rᴴ)).trace).re := lt_of_lt_of_le hpmin_pos hFloor
  have hPh := spectralIndicator_isHermitian (branchEffect_isHermitian (K x)) τ
  have hPid := spectralIndicator_idempotent (branchEffect_isHermitian (K x)) τ
  have h1mP_tr_le : (((1 - spectralIndicator (branchEffect_isHermitian (K x)) τ) *
      cpApply (K x) (R * Rᴴ)).trace).re ≤
      (ε_F / ((1 - τ) * p_min)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
    have hcomp1 := one_sub_spectralIndicator_le (branchEffect_isHermitian (K x)) hE_le1 hτ1.le
    have htr := trace_mul_psd_le_of_matLE (matLE_trans (cpDual_mono (K x) hcomp1) hFwd_add) R
    rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul,
      Complex.re_ofReal_mul, Matrix.trace_mul_comm (cpApply (K x) (R * Rᴴ)),
      Matrix.mul_smul, Matrix.mul_one, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul,
      hTr_one, mul_one] at htr
    have h1mτ : 0 < 1 - τ := by linarith
    have h1 : (((1 - spectralIndicator (branchEffect_isHermitian (K x)) τ) *
        cpApply (K x) (R * Rᴴ)).trace).re ≤ ε_F / (1 - τ) := by
      rw [le_div_iff₀ h1mτ]; linarith
    have h2 : ε_F / (1 - τ) ≤ (ε_F / ((1 - τ) * p_min)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
      have hratio : 1 ≤ ((cpApply (K x) (R * Rᴴ)).trace).re / p_min := by
        rw [one_le_div hpmin_pos]; exact hFloor
      have hnn : 0 ≤ ε_F / (1 - τ) := div_nonneg hεF h1mτ.le
      calc
        ε_F / (1 - τ) = (ε_F / (1 - τ)) * 1 := (mul_one _).symm
        _ ≤ (ε_F / (1 - τ)) * (((cpApply (K x) (R * Rᴴ)).trace).re / p_min) :=
              mul_le_mul_of_nonneg_left hratio hnn
        _ = (ε_F / ((1 - τ) * p_min)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
              field_simp [h1mτ.ne', hpmin_pos.ne']
    exact le_trans h1 h2
  have hC_tr_le : ((∑ y ∈ Finset.univ.erase x,
      spectralIndicator (branchEffect_isHermitian (K x)) τ * cpApply (K y) (R * Rᴴ) *
      spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re ≤
      (ε_B / (τ * p_min)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
    have hτP := spectralIndicator_le_effect (branchEffect_isHermitian (K x))
      (branchEffect_matPSD (K x)) hτ0.le
    have hsum_mono : MatLE
        (∑ y ∈ Finset.univ.erase x,
          cpDual (K y) ((τ : ℂ) • spectralIndicator (branchEffect_isHermitian (K x)) τ))
        (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x))) := by
      intro v; rw [← Finset.sum_sub_distrib, Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
      exact Finset.sum_nonneg fun y _ => cpDual_mono (K y) hτP v
    have htr := trace_mul_psd_le_of_matLE (matLE_trans hsum_mono hBwd_add) R
    have hpull : (∑ y ∈ Finset.univ.erase x,
        cpDual (K y) ((τ : ℂ) • spectralIndicator (branchEffect_isHermitian (K x)) τ)) =
        (τ : ℂ) • (∑ y ∈ Finset.univ.erase x,
          cpDual (K y) (spectralIndicator (branchEffect_isHermitian (K x)) τ)) := by
      rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun y _ => ?_
      unfold cpDual; rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun γ _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
    have hC_eq : ((∑ y ∈ Finset.univ.erase x,
        spectralIndicator (branchEffect_isHermitian (K x)) τ * cpApply (K y) (R * Rᴴ) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ).trace) =
        (R * Rᴴ * ∑ y ∈ Finset.univ.erase x,
          cpDual (K y) (spectralIndicator (branchEffect_isHermitian (K x)) τ)).trace := by
      rw [Matrix.trace_sum, Matrix.mul_sum, Matrix.trace_sum]
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [Matrix.trace_mul_comm (_ * cpApply (K y) (R * Rᴴ)), ← Matrix.mul_assoc, hPid,
        Matrix.trace_mul_comm _ (cpApply (K y) (R * Rᴴ)), trace_cpApply_eq_trace_cpDual]
    rw [hpull, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul,
      Matrix.mul_smul, Matrix.mul_one, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul,
      hTr_one, mul_one, ← hC_eq] at htr
    have h1 : ((∑ y ∈ Finset.univ.erase x,
        spectralIndicator (branchEffect_isHermitian (K x)) τ * cpApply (K y) (R * Rᴴ) *
        spectralIndicator (branchEffect_isHermitian (K x)) τ).trace).re ≤ ε_B / τ := by
      rw [le_div_iff₀ hτ0]; linarith
    have h2 : ε_B / τ ≤ (ε_B / (τ * p_min)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
      have hratio : 1 ≤ ((cpApply (K x) (R * Rᴴ)).trace).re / p_min := by
        rw [one_le_div hpmin_pos]; exact hFloor
      have hnn : 0 ≤ ε_B / τ := div_nonneg hεB hτ0.le
      calc
        ε_B / τ = (ε_B / τ) * 1 := (mul_one _).symm
        _ ≤ (ε_B / τ) * (((cpApply (K x) (R * Rᴴ)).trace).re / p_min) :=
              mul_le_mul_of_nonneg_left hratio hnn
        _ = (ε_B / (τ * p_min)) * ((cpApply (K x) (R * Rᴴ)).trace).re := by
              field_simp [hτ0.ne', hpmin_pos.ne']
    exact le_trans h1 h2
  exact (bidirectional_proj_rigidity_of_leakage K x R
    (spectralIndicator (branchEffect_isHermitian (K x)) τ) hPh hPid
    hp_pos hq_pos h1mP_tr_le hC_tr_le hSigH hCompH hSubH hNormDiffH).2

theorem exists_ne_of_two_le {M : ℕ} (hM : 2 ≤ M) (x₀ : Fin M) : ∃ y : Fin M, y ≠ x₀ := by
  by_cases hx0 : x₀ = ⟨0, by omega⟩
  · refine ⟨⟨1, by omega⟩, ?_⟩
    rw [hx0]; intro h; injection h with h'; omega
  · exact ⟨⟨0, by omega⟩, Ne.symm hx0⟩

theorem one_sub_branchEffect_eq_sum_erase {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hSum : (∑ z : Fin M, branchEffect (K z)) = 1) (x : Fin M) :
    (1 : Matrix (Fin d) (Fin d) ℂ) - branchEffect (K x) =
      ∑ z ∈ Finset.univ.erase x, branchEffect (K z) := by
  have h := Finset.add_sum_erase Finset.univ (fun z => branchEffect (K z)) (Finset.mem_univ x)
  rw [hSum] at h
  exact (eq_sub_of_add_eq' h).symm

theorem branchEffect_le_one_of_sum {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hSum : (∑ z : Fin M, branchEffect (K z)) = 1) (x : Fin M) :
    MatLE (branchEffect (K x)) 1 := by
  unfold MatLE
  rw [one_sub_branchEffect_eq_sum_erase K hSum x]
  intro v; rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
  exact Finset.sum_nonneg fun z _ => branchEffect_matPSD (K z) v

theorem isHermitian_conj_herm {d : ℕ} {P A : Matrix (Fin d) (Fin d) ℂ}
    (hPh : P.IsHermitian) (hAh : A.IsHermitian) : (P * A * P).IsHermitian := by
  unfold Matrix.IsHermitian
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hPh.eq, hAh.eq, Matrix.mul_assoc]

theorem matPSD_conj_herm {d : ℕ} {P A : Matrix (Fin d) (Fin d) ℂ}
    (hPh : P.IsHermitian) (hA : MatPSD A) : MatPSD (P * A * P) := by
  intro v
  have hstar : star v ᵥ* P = star (P.mulVec v) := by
    ext i
    have hji : ∀ j, P j i = star (P i j) := fun j => by
      have := congrFun (congrFun hPh.eq j) i
      simpa [Matrix.conjTranspose_apply] using this.symm
    simp only [Matrix.vecMul, Matrix.mulVec, dotProduct, Pi.star_apply, star_sum, star_mul']
    refine Finset.sum_congr rfl fun j _ => by rw [hji j]; ring
  rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
    Matrix.dotProduct_mulVec, hstar]
  exact hA (P.mulVec v)

theorem matLE_smul_one_of_eig_le {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ}
    (hA : A.IsHermitian) {μ : ℝ} (hmax : ∀ i : Fin d, hA.eigenvalues i ≤ μ) :
    MatLE A ((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) := by
  have hI : (1 : Matrix (Fin d) (Fin d) ℂ) =
      eigU hA * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * (eigU hA)ᴴ := by
    rw [Matrix.diagonal_one, Matrix.mul_one, eigU_mul_conjTranspose]
  have h1 : (μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ) =
      eigU hA * Matrix.diagonal (fun _ : Fin d => (μ : ℂ)) * (eigU hA)ᴴ := by
    nth_rw 1 [hI]; rw [← Matrix.smul_mul, ← Matrix.mul_smul]
    congr 2; ext i j; by_cases hij : i = j <;> simp [Matrix.diagonal, hij]
  have hA_eq := spectral_decomp hA
  rw [h1]
  conv_lhs => rw [hA_eq]
  exact matLE_conj_diagonal (eigU hA) hA.eigenvalues (fun _ => μ) hmax

theorem quad_eq_conj_of_fix {d : ℕ} {P B : Matrix (Fin d) (Fin d) ℂ}
    (hPh : P.IsHermitian) {u : Fin d → ℂ} (hfix : P.mulVec u = u) :
    dotProduct (star u) (B.mulVec u) = dotProduct (star u) ((P * B * P).mulVec u) := by
  have hstar : star u ᵥ* P = star u := by
    ext i
    have hji : ∀ j, P j i = star (P i j) := fun j => by
      have := congrFun (congrFun hPh.eq j) i
      simpa [Matrix.conjTranspose_apply] using this.symm
    have h1 : (star u ᵥ* P) i = star ((P.mulVec u) i) := by
      simp only [Matrix.vecMul, Matrix.mulVec, dotProduct, Pi.star_apply, star_sum, star_mul']
      refine Finset.sum_congr rfl fun j _ => by rw [hji j]; ring
    rw [h1, hfix]; rfl
  symm
  rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hfix,
    Matrix.dotProduct_mulVec, hstar]

theorem quad_le_trace_re_of_matPSD {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ}
    (hAH : A.IsHermitian) (hAPSD : MatPSD A)
    {u : Fin d → ℂ} (hu_norm : (dotProduct (star u) u).re = 1) :
    (dotProduct (star u) (A.mulVec u)).re ≤ (A.trace).re := by
  let v := (eigU hAH)ᴴ.mulVec u
  have hstar_u : star u ᵥ* eigU hAH = star v := by
    ext i
    simp only [v, Matrix.vecMul, Matrix.mulVec, dotProduct, Pi.star_apply,
      Matrix.conjTranspose_apply, star_sum, star_mul', star_star]
    refine Finset.sum_congr rfl fun j _ => by ring
  have hv_norm : ∑ i : Fin d, ‖v i‖ ^ 2 = 1 := by
    have hv1 : dotProduct (star v) v = dotProduct (star u) u := by
      rw [← hstar_u, ← Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec, eigU_mul_conjTranspose,
        Matrix.one_mulVec]
    have hv2 : (dotProduct (star v) v).re = ∑ i : Fin d, ‖v i‖ ^ 2 := by
      simp only [dotProduct, Complex.re_sum, Pi.star_apply]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Complex.star_def, Complex.conj_mul']; norm_cast
    rw [← hv2, hv1, hu_norm]
  have hqA : (dotProduct (star u) (A.mulVec u)).re =
      ∑ i : Fin d, hAH.eigenvalues i * ‖v i‖ ^ 2 := by
    have hA_eq := spectral_decomp hAH
    conv_lhs => rw [hA_eq]
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
      Matrix.dotProduct_mulVec, hstar_u]
    simp only [dotProduct, Matrix.mulVec_diagonal, Complex.re_sum, Pi.star_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    have h1 : (star (v i) * ((hAH.eigenvalues i : ℂ) * v i)).re =
        hAH.eigenvalues i * (star (v i) * v i).re := by
      rw [← mul_assoc, mul_comm (star (v i)), mul_assoc, Complex.re_ofReal_mul]
    rw [h1, Complex.star_def, Complex.conj_mul']; norm_cast
  rw [hqA, hAH.trace_eq_sum_eigenvalues, Complex.re_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  have hvi_le1 : ‖v i‖ ^ 2 ≤ 1 := by
    rw [← hv_norm]
    exact Finset.single_le_sum (fun j _ => sq_nonneg ‖v j‖) (Finset.mem_univ i)
  have hLi : 0 ≤ hAH.eigenvalues i := eigenvalues_nonneg_of_matPSD hAH hAPSD i
  refine le_trans (mul_le_of_le_one_right hLi hvi_le1) ?_
  simp

/-- **Universal Full-Rank Effect Obstruction (Theorem 4(b), Arbitrary Finite `d, M ≥ 2`)**:
If ANY effect `E_x` of an `M`-outcome CP instrument (`∑ E_z = 1_d`) has full rank with
`0 < λ • 1 ≤ E_x` attained at a unit vector `u` (`⟨u, E_x u⟩ = λ < 1`), AND some `y ≠ x`
is nonzero (`∃ R_y, Re Tr(E_y R_y R_yᴴ) > 0`), then:
1. `λ ≤ δ_F`,
2. `1 - λ ≤ δ_B`,
3. `1 ≤ δ_F + δ_B`,
4. Bayesian retrodiction error obeys `(1 - λ) / (2 - λ) ≤ η_B(u)` (and `(1 - δ_F) / (2 - δ_F) ≤ (1 - λ) / (2 - λ)`
   whenever `δ_F < 1`). -/
theorem universal_full_rank_effect_obstruction {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x y : Fin M) (hxy : y ≠ x)
    {lam δ_F δ_B : ℝ} (hL0 : 0 < lam) (hL1 : lam < 1)
    (hSum : (∑ z : Fin M, branchEffect (K z)) = 1)
    (hLB : MatLE ((lam : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) (branchEffect (K x)))
    (u : Fin d → ℂ) (hu_norm : (dotProduct (star u) u).re = 1)
    (hu_eig : (dotProduct (star u) ((branchEffect (K x)).mulVec u)).re = lam)
    (R_y : Matrix (Fin d) (Fin d) ℂ) (hy_pos : 0 < ((cpApply (K y) (R_y * R_yᴴ)).trace).re)
    (hFwd_y : MatLE (cpDual (K y) (1 - branchEffect (K y))) ((δ_F : ℂ) • branchEffect (K y)))
    (hBwd_x : MatLE (∑ z ∈ Finset.univ.erase x, cpDual (K z) (branchEffect (K x)))
      ((δ_B : ℂ) • branchEffect (K x))) :
    lam ≤ δ_F ∧
    1 - lam ≤ δ_B ∧
    1 ≤ δ_F + δ_B ∧
    (1 - lam) / (2 - lam) ≤
      ((dotProduct (star u) ((∑ z ∈ Finset.univ.erase x, cpDual (K z) (branchEffect (K x))).mulVec u)).re) /
      ((dotProduct (star u) ((∑ z : Fin M, cpDual (K z) (branchEffect (K x))).mulVec u)).re) := by
  -- Step 1: 1 - E_y = ∑_{z ≠ y} E_z ≥ E_x ≥ lam • 1  =>  δ_F ≥ lam
  have hEx_le_1mEy : MatLE (branchEffect (K x)) (1 - branchEffect (K y)) := by
    rw [one_sub_branchEffect_eq_sum_erase K hSum y]
    have hx_mem : x ∈ Finset.univ.erase y := Finset.mem_erase.mpr ⟨hxy.symm, Finset.mem_univ x⟩
    have hsplit2 := (Finset.add_sum_erase (Finset.univ.erase y) (fun z => branchEffect (K z)) hx_mem).symm
    rw [hsplit2]
    unfold MatLE
    have hsub : (branchEffect (K x) + ∑ z ∈ (Finset.univ.erase y).erase x, branchEffect (K z)) -
        branchEffect (K x) = ∑ z ∈ (Finset.univ.erase y).erase x, branchEffect (K z) := by abel
    rw [hsub]
    intro v
    rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
    exact Finset.sum_nonneg fun z _ => branchEffect_matPSD (K z) v
  have hL_le_1mEy : MatLE ((lam : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) (1 - branchEffect (K y)) :=
    matLE_trans hLB hEx_le_1mEy
  have htr_y := trace_mul_psd_le_of_matLE (matLE_trans (cpDual_mono (K y) hL_le_1mEy) hFwd_y) R_y
  have hl_y : ((R_y * R_yᴴ * cpDual (K y) ((lam : ℂ) • 1)).trace).re =
      lam * ((cpApply (K y) (R_y * R_yᴴ)).trace).re := by
    rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.mul_one, Matrix.trace_smul,
      smul_eq_mul, Complex.re_ofReal_mul]
  have hr_y : ((R_y * R_yᴴ * ((δ_F : ℂ) • branchEffect (K y))).trace).re =
      δ_F * ((cpApply (K y) (R_y * R_yᴴ)).trace).re := by
    rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
    have hpeq : ((R_y * R_yᴴ * branchEffect (K y)).trace).re =
        ((cpApply (K y) (R_y * R_yᴴ)).trace).re := by
      have := trace_cpApply_eq_trace_cpDual (K y) (R_y * R_yᴴ) 1
      simp only [Matrix.mul_one] at this
      exact congrArg Complex.re this.symm
    rw [hpeq]
  rw [hl_y, hr_y] at htr_y
  have hL_le_dF : lam ≤ δ_F := le_of_mul_le_mul_right htr_y hy_pos
  -- Step 2: ∑_{z≠x} I_z†(E_x) ≥ lam ∑_{z≠x} E_z = lam (1 - E_x)
  have hbwd_lb : MatLE ((lam : ℂ) • (1 - branchEffect (K x)))
      (∑ z ∈ Finset.univ.erase x, cpDual (K z) (branchEffect (K x))) := by
    rw [one_sub_branchEffect_eq_sum_erase K hSum x, Finset.smul_sum]
    intro v
    rw [← Finset.sum_sub_distrib, Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
    refine Finset.sum_nonneg fun z _ => ?_
    have hmono := cpDual_mono (K z) hLB v
    have hsm : cpDual (K z) ((lam : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) =
        (lam : ℂ) • branchEffect (K z) := by
      unfold branchEffect cpDual; rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun γ _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
    rw [← hsm]
    exact hmono
  set num : ℝ := (dotProduct (star u)
    ((∑ z ∈ Finset.univ.erase x, cpDual (K z) (branchEffect (K x))).mulVec u)).re
  set self_term : ℝ := (dotProduct (star u) ((cpDual (K x) (branchEffect (K x))).mulVec u)).re
  have hnum_ge : lam * (1 - lam) ≤ num := by
    have hq := (matLE_iff_quad _ _).mp hbwd_lb u
    have hql : (dotProduct (star u) (((lam : ℂ) • (1 - branchEffect (K x))).mulVec u)).re =
        lam * (1 - lam) := by
      rw [Matrix.smul_mulVec, Matrix.sub_mulVec, Matrix.one_mulVec, dotProduct_smul,
        dotProduct_sub, smul_eq_mul, Complex.re_ofReal_mul, Complex.sub_re, hu_norm, hu_eig]
    linarith
  have hnum_le : num ≤ δ_B * lam := by
    have hq := (matLE_iff_quad _ _).mp hBwd_x u
    have hqr : (dotProduct (star u) (((δ_B : ℂ) • branchEffect (K x)).mulVec u)).re = δ_B * lam := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hu_eig]
    linarith
  have h1mL_le_dB : 1 - lam ≤ δ_B := by nlinarith
  -- Step 3: Bayesian retrodiction floor (1 - lam)/(2 - lam) ≤ num / (self_term + num)
  have hEx_le_1 : MatLE (branchEffect (K x)) 1 := branchEffect_le_one_of_sum K hSum x
  have hself_le : self_term ≤ lam := by
    have hq := (matLE_iff_quad _ _).mp (cpDual_mono (K x) hEx_le_1) u
    change self_term ≤ (dotProduct (star u) ((branchEffect (K x)).mulVec u)).re at hq
    linarith
  have hself_nonneg : 0 ≤ self_term := by
    have h0 : MatLE (0 : Matrix (Fin d) (Fin d) ℂ) (branchEffect (K x)) := by
      intro v; simpa using branchEffect_matPSD (K x) v
    have hq := (matLE_iff_quad _ _).mp (cpDual_mono (K x) h0) u
    have hzero : cpDual (K x) 0 = 0 := by unfold cpDual; simp
    simpa [hzero] using hq
  have hdenom_eq : (dotProduct (star u) ((∑ z : Fin M, cpDual (K z) (branchEffect (K x))).mulVec u)).re =
      self_term + num := by
    have hsplit := (Finset.add_sum_erase Finset.univ (fun z => cpDual (K z) (branchEffect (K x)))
      (Finset.mem_univ x)).symm
    rw [hsplit, Matrix.add_mulVec, dotProduct_add, Complex.add_re]
  have hnum_pos : 0 < num := lt_of_lt_of_le (mul_pos hL0 (by linarith)) hnum_ge
  have hden_pos : 0 < self_term + num := by linarith
  have h2mL_pos : 0 < 2 - lam := by linarith
  refine ⟨hL_le_dF, h1mL_le_dB, by linarith, ?_⟩
  rw [hdenom_eq, div_le_div_iff₀ h2mL_pos hden_pos]
  nlinarith

/-- Monotonicity of the Bayesian retrodiction floor `lam ↦ (1 - lam) / (2 - lam)`:
`lam ≤ δ_F < 1 → (1 - δ_F) / (2 - δ_F) ≤ (1 - lam) / (2 - lam)`. -/
theorem retrodiction_floor_antitone {lam δ_F : ℝ} (hL : lam ≤ δ_F) (hδ1 : δ_F < 1) :
    (1 - δ_F) / (2 - δ_F) ≤ (1 - lam) / (2 - lam) := by
  have h1 : 0 < 2 - δ_F := by linarith
  have h2 : 0 < 2 - lam := by linarith
  rw [div_le_div_iff₀ h1 h2]
  nlinarith

/-- **Kernel-Invariant Branch Trace Lower Bound**:
If a CP branch `K` obeying forward relative `δ_F`-CPL leaves an orthogonal projector `P_K` invariant
(`K α * P_K = P_K * (K α * P_K)` for all `α`) and is nonzero on `P_K` (`Re Tr(P_K E P_K) > 0`),
then `1 - δ_F ≤ Re Tr(P_K E P_K)`. -/
theorem kernel_invariant_branch_trace_lb {d rK : ℕ} [Nonempty (Fin d)]
    (K : Fin rK → Matrix (Fin d) (Fin d) ℂ)
    (P_K : Matrix (Fin d) (Fin d) ℂ)
    (hPK_herm : P_K.IsHermitian) (hPK_id : P_K * P_K = P_K)
    {δ_F : ℝ}
    (hFwd : MatLE (cpDual K (1 - branchEffect K)) ((δ_F : ℂ) • branchEffect K))
    (hproj : ∀ α : Fin rK, K α * P_K = P_K * (K α * P_K))
    (hw_pos : 0 < ((P_K * branchEffect K * P_K).trace).re) :
    1 - δ_F ≤ ((P_K * branchEffect K * P_K).trace).re := by
  let E := branchEffect K
  let EwK := P_K * E * P_K
  have hEwK_herm : EwK.IsHermitian :=
    isHermitian_conj_herm hPK_herm (branchEffect_isHermitian K)
  have hEwK_psd : MatPSD EwK :=
    matPSD_conj_herm hPK_herm (branchEffect_matPSD K)
  have htr_EwK : (EwK.trace).re = ∑ i : Fin d, hEwK_herm.eigenvalues i := by
    rw [hEwK_herm.trace_eq_sum_eigenvalues]; simp [Complex.re_sum]
  have hnonneg_EwK : ∀ i : Fin d, 0 ≤ hEwK_herm.eigenvalues i :=
    eigenvalues_nonneg_of_matPSD hEwK_herm hEwK_psd
  obtain ⟨im, _, hmax⟩ := Finset.exists_max_image Finset.univ hEwK_herm.eigenvalues Finset.univ_nonempty
  set μ := hEwK_herm.eigenvalues im
  suffices h1m : 1 - δ_F ≤ μ by
    rw [htr_EwK]
    exact le_trans h1m (Finset.single_le_sum (fun i _ => hnonneg_EwK i) (Finset.mem_univ im))
  have hEwK_le_μ : MatLE EwK ((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) :=
    matLE_smul_one_of_eig_le hEwK_herm fun i => hmax i (Finset.mem_univ i)
  have htr_f := trace_mul_psd_le_of_matLE hFwd P_K
  have hpK_eq : ((P_K * P_Kᴴ * E).trace).re = (EwK.trace).re := by
    rw [hPK_herm.eq, Matrix.mul_assoc, Matrix.trace_mul_comm P_K (P_K * E)]
  have hrhs_f : ((P_K * P_Kᴴ * ((δ_F : ℂ) • E)).trace).re = δ_F * (EwK.trace).re := by
    rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul, hpK_eq]
  have hcp_PK : cpApply K (P_K * P_Kᴴ) = P_K * cpApply K (P_K * P_Kᴴ) * P_K := by
    unfold cpApply
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun α _ => ?_
    have hL : K α * (P_K * P_Kᴴ) * (K α)ᴴ = (K α * P_K) * (K α * P_K)ᴴ := by
      rw [Matrix.conjTranspose_mul (K α) P_K]; simp only [Matrix.mul_assoc]
    rw [hL]
    calc
      (K α * P_K) * (K α * P_K)ᴴ
          = (P_K * (K α * P_K)) * (P_K * (K α * P_K))ᴴ := by rw [← hproj α]
      _ = P_K * ((K α * P_K) * (K α * P_K)ᴴ) * P_K := by
            rw [Matrix.conjTranspose_mul P_K (K α * P_K), hPK_herm.eq]
            simp only [Matrix.mul_assoc]
  have htr_rew : ((P_K * P_Kᴴ * cpDual K (1 - E)).trace).re =
      ((cpApply K (P_K * P_Kᴴ) * (P_K - EwK)).trace).re := by
    rw [← trace_cpApply_eq_trace_cpDual]
    nth_rw 1 [hcp_PK]
    congr 1
    calc
      (P_K * cpApply K (P_K * P_Kᴴ) * P_K * (1 - E)).trace
          = (cpApply K (P_K * P_Kᴴ) * (P_K * (1 - E) * P_K)).trace := by
              rw [Matrix.mul_assoc P_K (cpApply K (P_K * P_Kᴴ)) P_K,
                Matrix.mul_assoc P_K, Matrix.trace_mul_comm P_K]; simp only [Matrix.mul_assoc]
      _ = (cpApply K (P_K * P_Kᴴ) * (P_K - EwK)).trace := by
              congr 2
              change P_K * (1 - E) * P_K = P_K - P_K * E * P_K
              rw [Matrix.mul_sub, Matrix.mul_one, Matrix.sub_mul, hPK_id]
  have hge : MatLE (((1 - μ : ℝ) : ℂ) • P_K) (P_K - EwK) := by
    have h1 : (P_K - EwK) - ((1 - μ : ℝ) : ℂ) • P_K = P_K * ((μ : ℂ) • 1 - EwK) * P_K := by
      have hEwK_PK : P_K * EwK * P_K = EwK := by
        change P_K * (P_K * E * P_K) * P_K = P_K * E * P_K
        calc
          P_K * (P_K * E * P_K) * P_K = (P_K * P_K) * E * (P_K * P_K) := by
            simp only [Matrix.mul_assoc]
          _ = P_K * E * P_K := by rw [hPK_id]
      symm
      calc
        P_K * ((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ) - EwK) * P_K
            = (μ : ℂ) • (P_K * P_K) - P_K * EwK * P_K := by
                rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.mul_one,
                  Matrix.smul_mul]
        _ = (μ : ℂ) • P_K - EwK := by rw [hPK_id, hEwK_PK]
        _ = (P_K - EwK) - ((1 - μ : ℝ) : ℂ) • P_K := by
              push_cast; rw [sub_smul, one_smul]; abel
    unfold MatLE; rw [h1]
    exact matPSD_conj_herm hPK_herm hEwK_le_μ
  have hsum_le : ((cpApply K (P_K * P_Kᴴ) * (((1 - μ : ℝ) : ℂ) • P_K)).trace).re ≤
      ((cpApply K (P_K * P_Kᴴ) * (P_K - EwK)).trace).re := by
    unfold cpApply
    rw [Matrix.sum_mul, Matrix.sum_mul, Matrix.trace_sum, Matrix.trace_sum,
      Complex.re_sum, Complex.re_sum]
    refine Finset.sum_le_sum fun α _ => ?_
    have hfac : K α * (P_K * P_Kᴴ) * (K α)ᴴ = (K α * P_K) * (K α * P_K)ᴴ := by
      rw [Matrix.conjTranspose_mul (K α) P_K]; simp only [Matrix.mul_assoc]
    rw [hfac]
    exact trace_mul_psd_le_of_matLE hge (K α * P_K)
  have hl_eval : ((cpApply K (P_K * P_Kᴴ) * (((1 - μ : ℝ) : ℂ) • P_K)).trace).re =
      (1 - μ) * (EwK.trace).re := by
    rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
    have h1 : (cpApply K (P_K * P_Kᴴ) * P_K).trace = (cpApply K (P_K * P_Kᴴ)).trace := by
      nth_rw 1 [hcp_PK]
      rw [Matrix.mul_assoc, hPK_id, ← hcp_PK]
    rw [h1]
    have h2 := trace_cpApply_eq_trace_cpDual K (P_K * P_Kᴴ) 1
    simp only [Matrix.mul_one] at h2
    rw [congrArg Complex.re h2]
    change (1 - μ) * ((P_K * P_Kᴴ * E).trace).re = (1 - μ) * (EwK.trace).re
    rw [hpK_eq]
  rw [htr_rew, hrhs_f] at htr_f
  nlinarith

/-- **Universal `d = M` Bidirectional Collapse Theorem (ALL `M ≥ 2`)**:
Let `d = M ≥ 2` and let `{K_x}_{x : Fin M}` be ANY `M`-outcome CP instrument on `ℂ^M` with
nonzero effects summing to `1_M`, obeying forward (`δ_F`) and backward (`δ_B`) relative CPL.
If at least one effect `E_{x₀}` has rank `≥ 2` (equivalently, `{E_x}` is NOT a sharp rank-1 PVM!),
then:
1. **`1 ≤ M * δ_F + δ_B`** ALWAYS, and
2. Whenever `δ_F < 1 / (M - 1)`, **`(1 - δ_F) * (1 - (M - 1) * δ_F) ≤ δ_B`**!

*Proof outline*: Let `hE₀` be the spectral decomposition of `E_{x₀}` with `k = card {i | λ_i = 0}`
and `r_rank = M - k ≥ 2`, `P_K` the orthogonal projector onto `K₁ = ker E_{x₀}` and `P_S = 1 - P_K`
onto `S₁ = ran E_{x₀}`. Partition `Fin M` by `Z₁ = {z | P_K E_z P_K = 0}` (`r = |Z₁|`).
- If `k = 0` (`E_{x₀}` full rank): Universal Full-Rank Obstruction gives `1 ≤ δ_F + δ_B`.
- If `k < M - r`: Backward kernel invariance on `K₁` gives `1 - δ_F ≤ Tr(P_K E_w P_K)` for all
  `w ∉ Z₁`, so `k = ∑_{w ∉ Z₁} Tr(P_K E_w P_K) ≥ (M - r)(1 - δ_F) ⟹ δ_F ≥ 1/(M - r) ≥ 1/(M - 1)`.
- If `k > M - r`: Every `z ∈ Z₁` satisfies `E_z = P_S E_z P_S`, so `M - k = Tr(P_S) ≥ ∑_{z ∈ Z₁} Tr(E_z) ≥ r(1 - δ_F) ⟹ δ_F ≥ 1/r ≥ 1/(M - 1)`.
- If `k = M - r` (`2 ≤ r ≤ M - 1`): Let `λ = min_{i ∈ S₁} λ_i(E_{x₀}) > 0` attained at unit eigenvector
  `u ∈ S₁`. Then `E_{x₀} ≥ λ P_S ≥ λ E_w` for all `w ∈ Z₁ \ {x₀}`, while trace counting on `S₁` gives
  `∑_{w ∉ Z₁} Tr(P_S E_w P_S) ≤ r δ_F - (r - 1) λ`, whence
  `∑_{w ∈ Z₁ \ {x₀}} ⟨u, E_w u⟩ ≥ 1 - r δ_F + (r - 2) λ ≥ 1 - r δ_F`, and backward CPL on `u`
  cancels `λ > 0` identically to yield `δ_B ≥ (1 - δ_F)(1 - r δ_F) ≥ (1 - δ_F)(1 - (M - 1) δ_F)`! -/
theorem universal_d_eq_M_bidirectional_collapse {M rK : ℕ} (hM2 : 2 ≤ M)
    (K : Fin M → Fin rK → Matrix (Fin M) (Fin M) ℂ)
    (x₀ : Fin M)
    {δ_F δ_B : ℝ} (hδF : 0 ≤ δ_F) (hδB : 0 ≤ δ_B)
    (hSum : (∑ z : Fin M, branchEffect (K z)) = 1)
    (hNonzero : ∀ z : Fin M, ∃ R : Matrix (Fin M) (Fin M) ℂ,
      0 < ((cpApply (K z) (R * Rᴴ)).trace).re)
    (hFwd : ∀ z : Fin M, MatLE (cpDual (K z) (1 - branchEffect (K z)))
      ((δ_F : ℂ) • branchEffect (K z)))
    (hBwd : ∀ z : Fin M, MatLE (∑ y ∈ Finset.univ.erase z, cpDual (K y) (branchEffect (K z)))
      ((δ_B : ℂ) • branchEffect (K z)))
    (hRank2 : 2 ≤ (Finset.univ.filter (fun i : Fin M =>
      0 < (branchEffect_isHermitian (K x₀)).eigenvalues i)).card) :
    (1 : ℝ) ≤ (M : ℝ) * δ_F + δ_B ∧
    (δ_F < 1 / ((M : ℝ) - 1) → (1 - δ_F) * (1 - ((M : ℝ) - 1) * δ_F) ≤ δ_B) := by
  set E : Fin M → Matrix (Fin M) (Fin M) ℂ := fun z => branchEffect (K z)
  set hE₀ := branchEffect_isHermitian (K x₀)
  set U := eigU hE₀
  set S_idx : Finset (Fin M) := Finset.univ.filter (fun i : Fin M => 0 < hE₀.eigenvalues i)
  set K_idx : Finset (Fin M) := Finset.univ.filter (fun i : Fin M => ¬ (0 < hE₀.eigenvalues i))
  have hS_pos : ∀ i ∈ S_idx, 0 < hE₀.eigenvalues i := fun i hi => (Finset.mem_filter.mp hi).2
  have hK_zero : ∀ i ∈ K_idx, hE₀.eigenvalues i = 0 := by
    intro i hi
    have hle : hE₀.eigenvalues i ≤ 0 := not_lt.mp (Finset.mem_filter.mp hi).2
    exact le_antisymm hle (eigenvalues_nonneg_of_matPSD hE₀ (branchEffect_matPSD (K x₀)) i)
  have hcard_sum : S_idx.card + K_idx.card = M := by
    have h := Finset.card_filter_add_card_filter_not (s := Finset.univ)
      (p := fun i : Fin M => 0 < hE₀.eigenvalues i)
    simpa [S_idx, K_idx] using h
  -- Define orthogonal spectral projectors P_S (onto ran E_{x₀}) and P_K (onto ker E_{x₀}):
  set P_S : Matrix (Fin M) (Fin M) ℂ :=
    U * Matrix.diagonal (fun i => if i ∈ S_idx then (1 : ℂ) else 0) * Uᴴ
  set P_K : Matrix (Fin M) (Fin M) ℂ :=
    U * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * Uᴴ
  have hPS_add_PK : P_S + P_K = 1 := by
    simp only [P_S, P_K]
    rw [← Matrix.add_mul, ← Matrix.mul_add]
    have hdiag : Matrix.diagonal (fun i => if i ∈ S_idx then (1 : ℂ) else 0) +
        Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) = 1 := by
      ext i j
      by_cases hij : i = j
      · subst hij
        by_cases hpos : 0 < hE₀.eigenvalues i
        · simp [S_idx, K_idx, hpos]
        · simp [S_idx, K_idx, hpos]
      · simp [Matrix.diagonal, hij]
    rw [hdiag, Matrix.mul_one, eigU_mul_conjTranspose]
  have hPS_herm : P_S.IsHermitian := by
    unfold Matrix.IsHermitian; simp only [P_S, Matrix.conjTranspose_mul, Matrix.diagonal_conjTranspose,
      Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    congr 2; ext i j; by_cases hij : i = j
    · subst hij; simp only [Matrix.diagonal_apply_eq, Pi.star_apply]; split_ifs <;> simp
    · simp [Matrix.diagonal, hij]
  have hPK_herm : P_K.IsHermitian := by
    unfold Matrix.IsHermitian; simp only [P_K, Matrix.conjTranspose_mul, Matrix.diagonal_conjTranspose,
      Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    congr 2; ext i j; by_cases hij : i = j
    · subst hij; simp only [Matrix.diagonal_apply_eq, Pi.star_apply]; split_ifs <;> simp
    · simp [Matrix.diagonal, hij]
  have hPK_id : P_K * P_K = P_K := by
    simp only [P_K]
    calc
      (U * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * Uᴴ) *
          (U * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * Uᴴ)
          = U * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * (Uᴴ * U) *
              Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * Uᴴ := by
                simp only [Matrix.mul_assoc]
      _ = U * (Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) *
            Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0)) * Uᴴ := by
              rw [eigU_conjTranspose_mul, Matrix.mul_one]
              simp only [Matrix.mul_assoc]
      _ = U * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * Uᴴ := by
              congr 2; ext i j; by_cases hij : i = j
              · subst hij; simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq]
                split_ifs <;> simp
              · simp [hij]
  have hPS_id : P_S * P_S = P_S := by
    have h1 : P_S = 1 - P_K := eq_sub_of_add_eq hPS_add_PK
    rw [h1]; calc (1 - P_K) * (1 - P_K) = 1 - P_K - P_K + P_K * P_K := by noncomm_ring
    _ = 1 - P_K := by rw [hPK_id]; abel
  have hPS_tr : (P_S.trace).re = (S_idx.card : ℝ) := by
    simp only [P_S]
    rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, eigU_conjTranspose_mul, Matrix.one_mul,
      Matrix.trace_diagonal, Complex.re_sum]
    have : ∑ i : Fin M, (if i ∈ S_idx then (1 : ℂ) else 0).re = ∑ i : Fin M, if i ∈ S_idx then (1 : ℝ) else 0 := by
      refine Finset.sum_congr rfl fun i _ => by split_ifs <;> simp
    rw [this]; simp
  have hPK_tr : (P_K.trace).re = (K_idx.card : ℝ) := by
    simp only [P_K]
    rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, eigU_conjTranspose_mul, Matrix.one_mul,
      Matrix.trace_diagonal, Complex.re_sum]
    have : ∑ i : Fin M, (if i ∈ K_idx then (1 : ℂ) else 0).re = ∑ i : Fin M, if i ∈ K_idx then (1 : ℝ) else 0 := by
      refine Finset.sum_congr rfl fun i _ => by split_ifs <;> simp
    rw [this]; simp
  -- Minimum positive eigenvalue lam = min_{i ∈ S_idx} hE₀.eigenvalues i > 0!
  have hS_ne : S_idx.Nonempty := Finset.card_pos.mp (by omega)
  obtain ⟨i_min, hi_min_mem, hi_min_le⟩ := Finset.exists_min_image S_idx hE₀.eigenvalues hS_ne
  set lam := hE₀.eigenvalues i_min
  have hL_pos : 0 < lam := hS_pos i_min hi_min_mem
  have hE0_ge_LPS : MatLE ((lam : ℂ) • P_S) (E x₀) := by
    have hlhs : (lam : ℂ) • P_S =
        U * Matrix.diagonal (fun i => ((if i ∈ S_idx then lam else 0 : ℝ) : ℂ)) * Uᴴ := by
      dsimp only [P_S]
      rw [← Matrix.smul_mul, ← Matrix.mul_smul]
      congr 2; ext i j; by_cases hij : i = j
      · subst hij; simp only [Matrix.smul_apply, Matrix.diagonal_apply_eq, smul_eq_mul]
        split_ifs <;> simp
      · simp [Matrix.diagonal, hij]
    change MatLE ((lam : ℂ) • P_S) (branchEffect (K x₀))
    rw [hlhs, spectral_decomp hE₀]
    set f : Fin M → ℝ := fun i => if i ∈ S_idx then lam else 0
    set g : Fin M → ℝ := hE₀.eigenvalues
    refine matLE_conj_diagonal U f g fun i => ?_
    dsimp only [f, g]
    split_ifs with hi
    · exact hi_min_le i hi
    · exact eigenvalues_nonneg_of_matPSD hE₀ (branchEffect_matPSD (K x₀)) i
  -- Notice helper: from any lower bound of the form `(1 - δ_F) * (1 - (M - 1) * δ_F) ≤ δ_B`
  -- (or `1 / (M - 1) ≤ δ_F`), BOTH conclusions follow cleanly!
  have hM1_pos : (0 : ℝ) < (M : ℝ) - 1 := by
    have : (2 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hM2
    linarith
  -- Case 0: K_idx = ∅ (E_{x₀} has FULL RANK M!)
  by_cases hK_empty : K_idx.card = 0
  · have hS_full : S_idx = Finset.univ := by
      have hc : S_idx.card = (Finset.univ : Finset (Fin M)).card := by
        simp; omega
      exact Finset.eq_univ_of_card S_idx hc
    have hPS_one : P_S = 1 := by
      have hPK_zero : P_K = 0 := by
        have hKe : K_idx = ∅ := Finset.card_eq_zero.mp hK_empty
        simp [P_K, hKe]
      rw [hPK_zero, add_zero] at hPS_add_PK
      exact hPS_add_PK
    have hLB : MatLE ((lam : ℂ) • (1 : Matrix (Fin M) (Fin M) ℂ)) (E x₀) := by
      simpa [hPS_one] using hE0_ge_LPS
    -- Pick y ≠ x₀ (exists since M ≥ 2)
    obtain ⟨y, hxy⟩ := exists_ne_of_two_le hM2 x₀
    rcases hNonzero y with ⟨R_y, hRy⟩
    have hL_lt1 : lam < 1 := by
      have hE₀_le1 : MatLE (E x₀) 1 := branchEffect_le_one_of_sum K hSum x₀
      have hle1 : lam ≤ 1 := eigenvalues_le_one_of_matLE_one hE₀ hE₀_le1 i_min
      rcases lt_or_eq_of_le hle1 with hlt | heq1
      · exact hlt
      · exfalso
        have hEy_le0 : MatLE (E y) 0 := by
          have h1 : MatLE (E y) (1 - E x₀) := by
            change MatLE (branchEffect (K y)) (1 - branchEffect (K x₀))
            rw [one_sub_branchEffect_eq_sum_erase K hSum x₀]
            have hym : y ∈ Finset.univ.erase x₀ := Finset.mem_erase.mpr ⟨hxy, Finset.mem_univ y⟩
            rw [(Finset.add_sum_erase (Finset.univ.erase x₀) (fun z => branchEffect (K z)) hym).symm]
            unfold MatLE
            have hsub : (branchEffect (K y) + ∑ z ∈ (Finset.univ.erase x₀).erase y, branchEffect (K z)) -
                branchEffect (K y) = ∑ z ∈ (Finset.univ.erase x₀).erase y, branchEffect (K z) := by abel
            rw [hsub]; intro v; rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
            exact Finset.sum_nonneg fun z _ => branchEffect_matPSD (K z) v
          have h2 : MatLE (1 - E x₀) 0 := by
            intro v
            have hv := (matLE_iff_quad _ _).mp hLB v
            rw [heq1] at hv
            simp only [Complex.ofReal_one, one_smul] at hv
            rw [Matrix.sub_mulVec, Matrix.zero_mulVec, Matrix.sub_mulVec, dotProduct_sub,
              dotProduct_zero, dotProduct_sub, Complex.sub_re, Complex.zero_re, Complex.sub_re]
            linarith
          exact matLE_trans h1 h2
        have htr0 := trace_mul_psd_le_of_matLE hEy_le0 R_y
        have hpeq : ((R_y * R_yᴴ * E y).trace).re = ((cpApply (K y) (R_y * R_yᴴ)).trace).re := by
          have := trace_cpApply_eq_trace_cpDual (K y) (R_y * R_yᴴ) 1
          simp only [Matrix.mul_one] at this; exact congrArg Complex.re this.symm
        rw [hpeq, Matrix.mul_zero, Matrix.trace_zero, Complex.zero_re] at htr0
        linarith
    set u : Fin M → ℂ := ⇑(hE₀.eigenvectorBasis i_min)
    have hu_norm : (dotProduct (star u) u).re = 1 := by
      have hi : dotProduct (star u) u = 1 := by
        rw [dotProduct_comm, ← EuclideanSpace.inner_eq_star_dotProduct,
          inner_self_eq_norm_sq_to_K, hE₀.eigenvectorBasis.orthonormal.1 i_min]; simp
      rw [hi]; simp
    have hu_eig : (dotProduct (star u) ((E x₀).mulVec u)).re = lam := by
      have h := hE₀.eigenvalues_eq i_min
      simpa [u, RCLike.re_to_complex] using h.symm
    have hobs := universal_full_rank_effect_obstruction K x₀ y hxy hL_pos hL_lt1 hSum hLB u hu_norm
      hu_eig R_y hRy (hFwd y) (hBwd x₀)
    have hsum1 : 1 ≤ δ_F + δ_B := hobs.2.2.1
    refine ⟨?_, ?_⟩
    · have hM_ge1 : (1 : ℝ) ≤ (M : ℝ) := by exact_mod_cast (show 1 ≤ M by omega)
      nlinarith
    · intro hlt
      have : (1 - δ_F) * (1 - ((M : ℝ) - 1) * δ_F) ≤ 1 - δ_F := by
        have h1 : 0 ≤ 1 - δ_F := by
          have hM2' : (2 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hM2
          have : 1 / ((M : ℝ) - 1) ≤ 1 := by rw [div_le_one hM1_pos]; linarith
          linarith
        have h2 : 1 - ((M : ℝ) - 1) * δ_F ≤ 1 := by nlinarith
        nlinarith
      linarith
  -- Otherwise 1 ≤ K_idx.card ≤ M - 2 (since S_idx.card ≥ 2)!
  -- Define Z₁ := {z : Fin M | ((P_K * E z * P_K).trace).re = 0}
  have hPK_Ez_nonneg : ∀ z : Fin M, 0 ≤ ((P_K * E z * P_K).trace).re := by
    intro z
    have hEq : ((P_K * E z * P_K).trace).re = ((P_K * P_Kᴴ * E z).trace).re := by
      rw [hPK_herm.eq, Matrix.trace_mul_comm (P_K * E z) P_K, ← Matrix.mul_assoc]
    rw [hEq]
    have h0 : MatLE (0 : Matrix (Fin M) (Fin M) ℂ) (E z) := by
      intro v; simpa using branchEffect_matPSD (K z) v
    have h := trace_mul_psd_le_of_matLE h0 P_K
    simpa using h
  have hPS_Ez_nonneg : ∀ z : Fin M, 0 ≤ ((P_S * E z * P_S).trace).re := by
    intro z
    have hEq : ((P_S * E z * P_S).trace).re = ((P_S * P_Sᴴ * E z).trace).re := by
      rw [hPS_herm.eq, Matrix.trace_mul_comm (P_S * E z) P_S, ← Matrix.mul_assoc]
    rw [hEq]
    have h0 : MatLE (0 : Matrix (Fin M) (Fin M) ℂ) (E z) := by
      intro v; simpa using branchEffect_matPSD (K z) v
    have h := trace_mul_psd_le_of_matLE h0 P_S
    simpa using h
  set Z₁ : Finset (Fin M) := Finset.univ.filter (fun z : Fin M => ((P_K * E z * P_K).trace).re = 0)
  set W₁ : Finset (Fin M) := Finset.univ.filter (fun z : Fin M => ¬ (((P_K * E z * P_K).trace).re = 0))
  have hZW_card : Z₁.card + W₁.card = M := by
    have h := Finset.card_filter_add_card_filter_not (s := Finset.univ)
      (p := fun z : Fin M => ((P_K * E z * P_K).trace).re = 0)
    simpa [Z₁, W₁] using h
  have hx0_in_Z1 : x₀ ∈ Z₁ := by
    rw [Finset.mem_filter]
    refine ⟨Finset.mem_univ x₀, ?_⟩
    have h0 : P_K * E x₀ * P_K = 0 := by
      change P_K * branchEffect (K x₀) * P_K = 0
      rw [spectral_decomp hE₀]
      dsimp only [P_K, U]
      calc
        (eigU hE₀ * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * (eigU hE₀)ᴴ) *
            (eigU hE₀ * Matrix.diagonal (fun i => (hE₀.eigenvalues i : ℂ)) * (eigU hE₀)ᴴ) *
            (eigU hE₀ * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * (eigU hE₀)ᴴ)
            = eigU hE₀ * Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * ((eigU hE₀)ᴴ * eigU hE₀) *
                Matrix.diagonal (fun i => (hE₀.eigenvalues i : ℂ)) * ((eigU hE₀)ᴴ * eigU hE₀) *
                Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) * (eigU hE₀)ᴴ := by
                  simp only [Matrix.mul_assoc]
        _ = eigU hE₀ * (Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) *
              Matrix.diagonal (fun i => (hE₀.eigenvalues i : ℂ)) *
              Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0)) * (eigU hE₀)ᴴ := by
                simp only [eigU_conjTranspose_mul, Matrix.mul_one, Matrix.mul_assoc]
        _ = 0 := by
                have hd : Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) *
                    Matrix.diagonal (fun i => (hE₀.eigenvalues i : ℂ)) *
                    Matrix.diagonal (fun i => if i ∈ K_idx then (1 : ℂ) else 0) = 0 := by
                  ext i j
                  by_cases hij : i = j
                  · subst hij
                    simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq, Matrix.zero_apply]
                    by_cases hi : i ∈ K_idx
                    · simp [hi, hK_zero i hi]
                    · simp [hi]
                  · simp [hij]
                rw [hd, Matrix.mul_zero, Matrix.zero_mul]
    rw [h0, Matrix.trace_zero, Complex.zero_re]
  -- Key Property 1: For every z ∈ Z₁, E z = P_S * E z * P_S (hence E z ≤ P_S)!
  have hZ1_support : ∀ z ∈ Z₁, E z = P_S * E z * P_S ∧ MatLE (E z) P_S := by
    intro z hz
    have htr0 : ((P_K * E z * P_K).trace).re = 0 := (Finset.mem_filter.mp hz).2
    -- Since E z = ∑ α, (K z α)ᴴ (K z α), Tr(P_K E z P_K) = ∑ α frobSq (K z α * P_K) = 0 => K z α * P_K = 0!
    have hKP_zero : ∀ α : Fin rK, K z α * P_K = 0 := by
      have hfsum : (∑ α : Fin rK, frobSq (K z α * P_K)) = 0 := by
        have hEq : ((P_K * E z * P_K).trace).re = ∑ α : Fin rK, frobSq (K z α * P_K) := by
          simp only [E, branchEffect, cpDual, Matrix.mul_sum, Matrix.sum_mul, Matrix.trace_sum,
            Complex.re_sum]
          refine Finset.sum_congr rfl fun α _ => ?_
          have h1 : P_K * ((K z α)ᴴ * 1 * K z α) * P_K = (K z α * P_K)ᴴ * (K z α * P_K) := by
            rw [Matrix.mul_one, Matrix.conjTranspose_mul, hPK_herm.eq]; simp only [Matrix.mul_assoc]
          rw [h1, trace_conjTranspose_mul_re_eq_frobSq]
        linarith
      intro α
      have hα := Finset.sum_eq_zero_iff_of_nonneg (fun β _ => frobSq_nonneg (K z β * P_K)) |>.mp
        hfsum α (Finset.mem_univ α)
      ext i j
      have hi := Finset.sum_eq_zero_iff_of_nonneg (fun i' _ =>
        Finset.sum_nonneg fun j' _ => sq_nonneg ‖(K z α * P_K) i' j'‖) |>.mp hα i (Finset.mem_univ i)
      have hj := Finset.sum_eq_zero_iff_of_nonneg (fun j' _ => sq_nonneg ‖(K z α * P_K) i j'‖) |>.mp
        hi j (Finset.mem_univ j)
      exact norm_eq_zero.mp (sq_eq_zero_iff.mp hj)
    have hEz_PK : E z * P_K = 0 := by
      simp only [E, branchEffect, cpDual, Matrix.sum_mul]
      refine Finset.sum_eq_zero fun α _ => ?_
      rw [Matrix.mul_one, Matrix.mul_assoc, hKP_zero α, Matrix.mul_zero]
    have hPK_Ez : P_K * E z = 0 := by
      have h := congrArg Matrix.conjTranspose hEz_PK
      rw [Matrix.conjTranspose_mul, hPK_herm.eq, (branchEffect_isHermitian (K z)).eq,
        Matrix.conjTranspose_zero] at h
      exact h
    have hPS_eq : P_S = 1 - P_K := eq_sub_of_add_eq hPS_add_PK
    have hEq : E z = P_S * E z * P_S := by
      rw [hPS_eq]
      calc E z = (1 - P_K) * E z * (1 - P_K) := by
            have : (1 - P_K) * E z * (1 - P_K) = E z - P_K * E z - E z * P_K + P_K * (E z * P_K) := by
              noncomm_ring
            rw [this, hPK_Ez, hEz_PK, Matrix.mul_zero]; abel
      _ = (1 - P_K) * E z * (1 - P_K) := rfl
    refine ⟨hEq, ?_⟩
    -- E z ≤ 1 and E z = P_S E z P_S => E z ≤ P_S * 1 * P_S = P_S!
    have hEz_le1 : MatLE (E z) 1 := branchEffect_le_one_of_sum K hSum z
    rw [hEq]
    have h1 : P_S - P_S * E z * P_S = P_S * (1 - E z) * P_S := by
      calc P_S - P_S * E z * P_S = P_S * P_S - P_S * E z * P_S := by rw [hPS_id]
      _ = P_S * (1 - E z) * P_S := by noncomm_ring
    unfold MatLE; rw [h1]
    exact matPSD_conj_herm hPS_herm hEz_le1
  -- Key Property 2 (Kernel Invariance): For EVERY w ∈ W₁ (so w ≠ x₀ and Tr(P_K E_w P_K) > 0),
  --   1 - δ_F ≤ Re Tr(P_K E_w P_K)!
  have hW1_tr_lb : ∀ w ∈ W₁, 1 - δ_F ≤ ((P_K * E w * P_K).trace).re := by
    intro w hw
    have hw_pos : 0 < ((P_K * E w * P_K).trace).re :=
      lt_of_le_of_ne (hPK_Ez_nonneg w) (Ne.symm (Finset.mem_filter.mp hw).2)
    have hwx : w ≠ x₀ := by
      intro heq; subst heq
      exact (Finset.mem_filter.mp hw).2 (Finset.mem_filter.mp hx0_in_Z1).2
    -- Backward CPL on x₀ implies P_S * K_w α * P_K = 0 for all α (since K_w leaves ker E_{x₀} invariant)!
    have hKw_inv : ∀ α : Fin rK, P_S * (K w α * P_K) = 0 := by
      have htr_bwd := trace_mul_psd_le_of_matLE (hBwd x₀) P_K
      have hrhs0 : ((P_K * P_Kᴴ * ((δ_B : ℂ) • E x₀)).trace).re = 0 := by
        rw [hPK_herm.eq, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
        have h0 : ((P_K * P_K * E x₀).trace).re = ((P_K * E x₀ * P_K).trace).re := by
          rw [Matrix.mul_assoc, Matrix.trace_mul_comm P_K (P_K * E x₀), Matrix.mul_assoc]
        rw [h0, (Finset.mem_filter.mp hx0_in_Z1).2, mul_zero]
      rw [hrhs0] at htr_bwd
      -- Extract the single y = w term (all terms are ≥ 0):
      have hw_mem : w ∈ Finset.univ.erase x₀ := Finset.mem_erase.mpr ⟨hwx, Finset.mem_univ w⟩
      have hterm_nonneg : ∀ y ∈ Finset.univ.erase x₀,
          0 ≤ ((P_K * P_Kᴴ * cpDual (K y) (E x₀)).trace).re := by
        intro y _
        have h0 : MatLE (0 : Matrix (Fin M) (Fin M) ℂ) (E x₀) := by
          intro v; simpa using branchEffect_matPSD (K x₀) v
        have h := trace_mul_psd_le_of_matLE (cpDual_mono (K y) h0) P_K
        have hz : cpDual (K y) 0 = 0 := by unfold cpDual; simp
        simpa [hz] using h
      have hsum_eq : ((P_K * P_Kᴴ * ∑ y ∈ Finset.univ.erase x₀, cpDual (K y) (E x₀)).trace).re =
          ∑ y ∈ Finset.univ.erase x₀, ((P_K * P_Kᴴ * cpDual (K y) (E x₀)).trace).re := by
        rw [Matrix.mul_sum, Matrix.trace_sum, Complex.re_sum]
      rw [hsum_eq] at htr_bwd
      have hw_le0 : ((P_K * P_Kᴴ * cpDual (K w) (E x₀)).trace).re ≤ 0 :=
        le_trans (Finset.single_le_sum hterm_nonneg hw_mem) htr_bwd
      -- Use lam • P_S ≤ E x₀ => lam * ∑ α frobSq (P_S * K w α * P_K) ≤ Re Tr(P_K P_Kᴴ cpDual (K w) E x₀) ≤ 0!
      have hL_le := trace_mul_psd_le_of_matLE (cpDual_mono (K w) hE0_ge_LPS) P_K
      have hlhs_frob : ((P_K * P_Kᴴ * cpDual (K w) ((lam : ℂ) • P_S)).trace).re =
          lam * ∑ α : Fin rK, frobSq (P_S * (K w α * P_K)) := by
        rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul,
          Complex.re_ofReal_mul, cpApply_psd_mul_re_eq_sum_frobSq (K w) P_K P_S hPS_herm hPS_id]
      rw [hlhs_frob] at hL_le
      have hfsum0 : ∑ α : Fin rK, frobSq (P_S * (K w α * P_K)) = 0 :=
        le_antisymm (by nlinarith) (Finset.sum_nonneg fun _ _ => frobSq_nonneg _)
      intro α
      have hα := Finset.sum_eq_zero_iff_of_nonneg (fun β _ => frobSq_nonneg _) |>.mp hfsum0 α
        (Finset.mem_univ α)
      ext i j
      have hi := Finset.sum_eq_zero_iff_of_nonneg (fun i' _ =>
        Finset.sum_nonneg fun j' _ => sq_nonneg ‖(P_S * (K w α * P_K)) i' j'‖) |>.mp hα i
        (Finset.mem_univ i)
      have hj := Finset.sum_eq_zero_iff_of_nonneg (fun j' _ => sq_nonneg ‖(P_S * (K w α * P_K)) i j'‖) |>.mp
        hi j (Finset.mem_univ j)
      exact norm_eq_zero.mp (sq_eq_zero_iff.mp hj)
    -- Therefore K w α * P_K = P_K * (K w α * P_K); apply kernel_invariant_branch_trace_lb!
    have hproj : ∀ α : Fin rK, K w α * P_K = P_K * (K w α * P_K) := by
      intro α
      have h1 : (P_S + P_K) * (K w α * P_K) = K w α * P_K := by rw [hPS_add_PK, Matrix.one_mul]
      rw [Matrix.add_mul, hKw_inv α, zero_add] at h1
      exact h1.symm
    have : Nonempty (Fin M) := ⟨x₀⟩
    exact kernel_invariant_branch_trace_lb (K w) P_K hPK_herm hPK_id (hFwd w) hproj hw_pos
  -- Now compare K_idx.card vs W₁.card (= M - Z₁.card)!
  -- Subcase A: K_idx.card < W₁.card (so K_idx.card ≤ W₁.card - 1, giving δ_F ≥ 1 / W₁.card ≥ 1 / (M - 1)!)
  by_cases hlt_KW : K_idx.card < W₁.card
  · have hsum_PK : (K_idx.card : ℝ) = ∑ w ∈ W₁, ((P_K * E w * P_K).trace).re := by
      have h1 : P_K = ∑ z : Fin M, P_K * E z * P_K := by
        rw [← Matrix.sum_mul, ← Matrix.mul_sum, hSum, Matrix.mul_one, hPK_id]
      have h2 : (K_idx.card : ℝ) = ∑ z : Fin M, ((P_K * E z * P_K).trace).re := by
        rw [← hPK_tr]; nth_rw 1 [h1]; rw [Matrix.trace_sum, Complex.re_sum]
      rw [h2]
      symm
      refine Finset.sum_subset (Finset.subset_univ W₁) fun z _ hz => ?_
      simp only [W₁, Finset.mem_filter, Finset.mem_univ, true_and, not_not] at hz
      exact hz
    have hlb : (W₁.card : ℝ) * (1 - δ_F) ≤ (K_idx.card : ℝ) := by
      rw [hsum_PK]
      calc
        (W₁.card : ℝ) * (1 - δ_F) = ∑ _w ∈ W₁, (1 - δ_F) := by
          rw [Finset.sum_const, nsmul_eq_mul]
        _ ≤ ∑ w ∈ W₁, ((P_K * E w * P_K).trace).re := Finset.sum_le_sum fun w hw => hW1_tr_lb w hw
    have hW_le_M1 : W₁.card ≤ M - 1 := by
      have hZ1_ge1 : 1 ≤ Z₁.card := Finset.card_pos.mpr ⟨x₀, hx0_in_Z1⟩
      omega
    have hdiff1 : (1 : ℝ) ≤ (W₁.card : ℝ) - (K_idx.card : ℝ) := by
      have : K_idx.card + 1 ≤ W₁.card := hlt_KW
      have hcast : (K_idx.card : ℝ) + 1 ≤ (W₁.card : ℝ) := by exact_mod_cast this
      linarith
    have hdF_ge : 1 / ((M : ℝ) - 1) ≤ δ_F := by
      have hW_pos : (0 : ℝ) < (W₁.card : ℝ) := by exact_mod_cast (show 0 < W₁.card by omega)
      have hW_le : (W₁.card : ℝ) ≤ (M : ℝ) - 1 := by
        have h1 : (W₁.card : ℝ) ≤ ((M - 1 : ℕ) : ℝ) := by exact_mod_cast hW_le_M1
        have h2 : ((M - 1 : ℕ) : ℝ) = (M : ℝ) - 1 := Nat.cast_sub (by omega)
        linarith
      rw [div_le_iff₀ hM1_pos]
      nlinarith
    refine ⟨?_, fun hlt => absurd hlt (not_lt.mpr hdF_ge)⟩
    have h1 : (1 : ℝ) ≤ δ_F * ((M : ℝ) - 1) := (div_le_iff₀ hM1_pos).mp hdF_ge
    nlinarith
  -- Subcase B: W₁.card < K_idx.card, i.e., S_idx.card < Z₁.card!
  by_cases hgt_KW : W₁.card < K_idx.card
  · have hSZ : S_idx.card < Z₁.card := by omega
    -- Every z ∈ Z₁ has E z = P_S E z P_S, so ∑_{z ∈ Z₁} Tr(E z) ≤ Tr(P_S) = S_idx.card!
    have hsum_Z1_le : (∑ z ∈ Z₁, ((E z).trace).re) ≤ (S_idx.card : ℝ) := by
      have h1 : (∑ z ∈ Z₁, ((E z).trace).re) = ∑ z ∈ Z₁, ((P_S * E z * P_S).trace).re :=
        Finset.sum_congr rfl fun z hz => by rw [← (hZ1_support z hz).1]
      rw [h1, ← hPS_tr]
      have h2 : P_S = ∑ z : Fin M, P_S * E z * P_S := by
        rw [← Matrix.sum_mul, ← Matrix.mul_sum, hSum, Matrix.mul_one, hPS_id]
      conv_rhs => rw [h2, Matrix.trace_sum, Complex.re_sum]
      exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ Z₁) fun z _ _ => hPS_Ez_nonneg z
    have hlb : (Z₁.card : ℝ) * (1 - δ_F) ≤ ∑ z ∈ Z₁, ((E z).trace).re := by
      calc
        (Z₁.card : ℝ) * (1 - δ_F) = ∑ _z ∈ Z₁, (1 - δ_F) := by
          rw [Finset.sum_const, nsmul_eq_mul]
        _ ≤ ∑ z ∈ Z₁, ((E z).trace).re := Finset.sum_le_sum fun z _ => by
              rcases hNonzero z with ⟨Rz, hRz⟩
              exact forward_rcpl_trace_ge_one_sub (K z) (hFwd z) Rz hRz
    have hZ_le_M1 : Z₁.card ≤ M - 1 := by
      -- Since K_idx.card ≥ 1, at least one z has Tr(P_K E_z P_K) > 0, so W₁.card ≥ 1!
      have hW_ge1 : 1 ≤ W₁.card := by
        by_contra hW0
        have hW_eq0 : W₁.card = 0 := by omega
        have hK_eq0 : (K_idx.card : ℝ) = 0 := by
          have h1 : P_K = ∑ z : Fin M, P_K * E z * P_K := by
            rw [← Matrix.sum_mul, ← Matrix.mul_sum, hSum, Matrix.mul_one, hPK_id]
          rw [← hPK_tr, h1, Matrix.trace_sum, Complex.re_sum]
          refine Finset.sum_eq_zero fun z _ => ?_
          have hz_notW : z ∉ W₁ := by rw [Finset.card_eq_zero.mp hW_eq0]; exact Finset.notMem_empty z
          simp only [W₁, Finset.mem_filter, Finset.mem_univ, true_and, not_not] at hz_notW
          exact hz_notW
        have : K_idx.card = 0 := Nat.cast_eq_zero.mp hK_eq0
        exact hK_empty this
      omega
    have hdF_ge : 1 / ((M : ℝ) - 1) ≤ δ_F := by
      have hdiff1 : (1 : ℝ) ≤ (Z₁.card : ℝ) - (S_idx.card : ℝ) := by
        have : S_idx.card + 1 ≤ Z₁.card := hSZ
        have hcast : (S_idx.card : ℝ) + 1 ≤ (Z₁.card : ℝ) := by exact_mod_cast this
        linarith
      have hZ_le : (Z₁.card : ℝ) ≤ (M : ℝ) - 1 := by
        have h1 : (Z₁.card : ℝ) ≤ ((M - 1 : ℕ) : ℝ) := by exact_mod_cast hZ_le_M1
        have h2 : ((M - 1 : ℕ) : ℝ) = (M : ℝ) - 1 := Nat.cast_sub (by omega)
        linarith
      rw [div_le_iff₀ hM1_pos]
      nlinarith
    refine ⟨?_, fun hlt => absurd hlt (not_lt.mpr hdF_ge)⟩
    have h1 : (1 : ℝ) ≤ δ_F * ((M : ℝ) - 1) := (div_le_iff₀ hM1_pos).mp hdF_ge
    nlinarith
  -- Subcase C: K_idx.card = W₁.card, hence S_idx.card = Z₁.card := r ∈ [2, M - 1]!
  have hKW_eq : K_idx.card = W₁.card := le_antisymm (not_lt.mp hgt_KW) (not_lt.mp hlt_KW)
  have hSZ_eq : S_idx.card = Z₁.card := by omega
  set r_sz : ℕ := Z₁.card
  have hr_ge2 : 2 ≤ r_sz := by omega
  have hr_le_M1 : r_sz ≤ M - 1 := by omega
  -- 1. Lower bound on Tr(E_{x₀}) ≥ (1 - δ_F) + (r_sz - 1) * lam!
  have hTr_E0_lb : (1 - δ_F) + ((r_sz : ℝ) - 1) * lam ≤ ((E x₀).trace).re := by
    have htr_eq : ((E x₀).trace).re = ∑ i ∈ S_idx, hE₀.eigenvalues i := by
      rw [hE₀.trace_eq_sum_eigenvalues, Complex.re_sum]
      symm
      refine Finset.sum_subset (Finset.subset_univ S_idx) fun i _ hi => ?_
      have hiK : i ∈ K_idx := by
        simp only [S_idx, K_idx, Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢; exact hi
      simp [hK_zero i hiK]
    -- Show max eigenvalue of E_{x₀} on S_idx is ≥ 1 - δ_F!
    obtain ⟨i_top, hi_top_mem, hi_top_max⟩ := Finset.exists_max_image S_idx hE₀.eigenvalues hS_ne
    have htop_ge : 1 - δ_F ≤ hE₀.eigenvalues i_top := by
      by_contra hlt
      push Not at hlt
      set M_eig := hE₀.eigenvalues i_top
      have hall_le : ∀ i : Fin M, hE₀.eigenvalues i ≤ M_eig := by
        intro i
        by_cases hi : i ∈ S_idx
        · exact hi_top_max i hi
        · have hiK : i ∈ K_idx := by
            simp only [S_idx, K_idx, Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢; exact hi
          rw [hK_zero i hiK]; exact (hS_pos i_top hi_top_mem).le
      have h1 : MatLE (((1 - M_eig : ℝ) : ℂ) • (1 : Matrix (Fin M) (Fin M) ℂ)) (1 - E x₀) := by
        have hle := matLE_smul_one_of_eig_le hE₀ hall_le
        unfold MatLE at hle ⊢
        have hrew : (1 - E x₀) - (((1 - M_eig : ℝ) : ℂ) • (1 : Matrix (Fin M) (Fin M) ℂ)) =
            (M_eig : ℂ) • (1 : Matrix (Fin M) (Fin M) ℂ) - branchEffect (K x₀) := by
          push_cast; rw [sub_smul, one_smul]; change (1 - branchEffect (K x₀)) - _ = _; abel
        rw [hrew]; exact hle
      rcases hNonzero x₀ with ⟨R₀, hR₀⟩
      have htr := trace_mul_psd_le_of_matLE (matLE_trans (cpDual_mono (K x₀) h1) (hFwd x₀)) R₀
      have hl : ((R₀ * R₀ᴴ * cpDual (K x₀) (((1 - M_eig : ℝ) : ℂ) • 1)).trace).re =
          (1 - M_eig) * ((cpApply (K x₀) (R₀ * R₀ᴴ)).trace).re := by
        rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.mul_one, Matrix.trace_smul,
          smul_eq_mul, Complex.re_ofReal_mul]
      have hr : ((R₀ * R₀ᴴ * ((δ_F : ℂ) • E x₀)).trace).re =
          δ_F * ((cpApply (K x₀) (R₀ * R₀ᴴ)).trace).re := by
        rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
        have hpeq : ((R₀ * R₀ᴴ * E x₀).trace).re = ((cpApply (K x₀) (R₀ * R₀ᴴ)).trace).re := by
          have := trace_cpApply_eq_trace_cpDual (K x₀) (R₀ * R₀ᴴ) 1
          simp only [Matrix.mul_one] at this; exact congrArg Complex.re this.symm
        rw [hpeq]
      rw [hl, hr] at htr
      nlinarith
    rw [htr_eq, ← Finset.add_sum_erase S_idx hE₀.eigenvalues hi_top_mem]
    have hrest : ((r_sz : ℝ) - 1) * lam ≤ ∑ i ∈ S_idx.erase i_top, hE₀.eigenvalues i := by
      have hcard_er : ((S_idx.erase i_top).card : ℝ) = (r_sz : ℝ) - 1 := by
        rw [Finset.card_erase_of_mem hi_top_mem, hSZ_eq, Nat.cast_sub (by omega)]; simp
      calc
        ((r_sz : ℝ) - 1) * lam = ∑ _i ∈ S_idx.erase i_top, lam := by
          rw [← hcard_er, Finset.sum_const, nsmul_eq_mul]
        _ ≤ ∑ i ∈ S_idx.erase i_top, hE₀.eigenvalues i :=
              Finset.sum_le_sum fun i hi => hi_min_le i (Finset.mem_of_mem_erase hi)
    linarith
  -- 2. Trace bound on W₁ restricted to S₁: ∑_{w ∈ W₁} Tr(P_S E_w P_S) ≤ r_sz * δ_F - (r_sz - 1) * lam!
  have hsum_Z1_tr_lb : (r_sz : ℝ) * (1 - δ_F) + ((r_sz : ℝ) - 1) * lam ≤
      ∑ z ∈ Z₁, ((P_S * E z * P_S).trace).re := by
    have h1 : ∑ z ∈ Z₁, ((P_S * E z * P_S).trace).re = ∑ z ∈ Z₁, ((E z).trace).re :=
      Finset.sum_congr rfl fun z hz => by rw [← (hZ1_support z hz).1]
    rw [h1, ← Finset.add_sum_erase Z₁ (fun z => ((E z).trace).re) hx0_in_Z1]
    have hrest : ((r_sz : ℝ) - 1) * (1 - δ_F) ≤ ∑ z ∈ Z₁.erase x₀, ((E z).trace).re := by
      have hc : ((Z₁.erase x₀).card : ℝ) = (r_sz : ℝ) - 1 := by
        rw [Finset.card_erase_of_mem hx0_in_Z1, Nat.cast_sub (by omega)]; rfl
      calc
        ((r_sz : ℝ) - 1) * (1 - δ_F) = ∑ _z ∈ Z₁.erase x₀, (1 - δ_F) := by
          rw [← hc, Finset.sum_const, nsmul_eq_mul]
        _ ≤ ∑ z ∈ Z₁.erase x₀, ((E z).trace).re := Finset.sum_le_sum fun z _ => by
              rcases hNonzero z with ⟨Rz, hRz⟩
              exact forward_rcpl_trace_ge_one_sub (K z) (hFwd z) Rz hRz
    linarith
  have hsum_W1_S_ub : (∑ w ∈ W₁, ((P_S * E w * P_S).trace).re) ≤
      (r_sz : ℝ) * δ_F - ((r_sz : ℝ) - 1) * lam := by
    have htot : (∑ z ∈ Z₁, ((P_S * E z * P_S).trace).re) +
        (∑ w ∈ W₁, ((P_S * E w * P_S).trace).re) = (r_sz : ℝ) := by
      have h1 := Finset.sum_filter_add_sum_filter_not Finset.univ
        (fun z : Fin M => ((P_K * E z * P_K).trace).re = 0) (fun z => ((P_S * E z * P_S).trace).re)
      change (∑ z ∈ Z₁, ((P_S * E z * P_S).trace).re) +
        (∑ w ∈ W₁, ((P_S * E w * P_S).trace).re) = ∑ z : Fin M, ((P_S * E z * P_S).trace).re at h1
      rw [h1]
      have h2 : P_S = ∑ z : Fin M, P_S * E z * P_S := by
        rw [← Matrix.sum_mul, ← Matrix.mul_sum, hSum, Matrix.mul_one, hPS_id]
      rw [← Complex.re_sum, ← Matrix.trace_sum, ← h2, hPS_tr, hSZ_eq]
    linarith
  -- 3. Evaluate on unit eigenvector u of E_{x₀} with eigenvalue lam (u ∈ S₁, so P_S u = u)!
  set u : Fin M → ℂ := ⇑(hE₀.eigenvectorBasis i_min)
  have hu_norm : (dotProduct (star u) u).re = 1 := by
    have hi : dotProduct (star u) u = 1 := by
      rw [dotProduct_comm, ← EuclideanSpace.inner_eq_star_dotProduct,
        inner_self_eq_norm_sq_to_K, hE₀.eigenvectorBasis.orthonormal.1 i_min]; simp
    rw [hi]; simp
  have hu_eig : (dotProduct (star u) ((E x₀).mulVec u)).re = lam := by
    have h := hE₀.eigenvalues_eq i_min
    simpa [u, RCLike.re_to_complex] using h.symm
  have hu_PS : P_S.mulVec u = u := by
    have h3 : U.mulVec (Pi.single i_min (1 : ℂ)) = u := by
      ext j
      simp [U, eigU, u, Matrix.mulVec, dotProduct, Matrix.IsHermitian.eigenvectorUnitary_apply,
        Pi.single_apply]
    have h1 : Uᴴ.mulVec u = Pi.single i_min (1 : ℂ) := by
      rw [← h3, Matrix.mulVec_mulVec, eigU_conjTranspose_mul, Matrix.one_mulVec]
    have h2 : (Matrix.diagonal (fun i => if i ∈ S_idx then (1 : ℂ) else 0)).mulVec (Pi.single i_min 1) =
        Pi.single i_min 1 := by
      ext i
      simp [Matrix.mulVec_diagonal, Pi.single_apply]
      by_cases hi : i = i_min
      · subst hi; simp [hi_min_mem]
      · simp [hi]
    simp only [P_S, Matrix.mul_assoc, ← Matrix.mulVec_mulVec, h1, h2, h3]
  -- For every w ∈ W₁, ⟨u, E_w u⟩ = ⟨u, P_S E_w P_S u⟩ ≤ Tr(P_S E_w P_S)!
  have hu_W1_le : ∀ w ∈ W₁,
      (dotProduct (star u) ((E w).mulVec u)).re ≤ ((P_S * E w * P_S).trace).re := by
    intro w _
    rw [quad_eq_conj_of_fix hPS_herm hu_PS]
    exact quad_le_trace_re_of_matPSD
      (isHermitian_conj_herm hPS_herm (branchEffect_isHermitian (K w)))
      (matPSD_conj_herm hPS_herm (branchEffect_matPSD (K w))) hu_norm
  -- Therefore ∑_{z ∈ Z₁ \ {x₀}} ⟨u, E_z u⟩ ≥ 1 - r_sz * δ_F!
  have hu_Z1_lb : 1 - (r_sz : ℝ) * δ_F ≤
      ∑ z ∈ Z₁.erase x₀, (dotProduct (star u) ((E z).mulVec u)).re := by
    have htot : (dotProduct (star u) ((E x₀).mulVec u)).re +
        (∑ z ∈ Z₁.erase x₀, (dotProduct (star u) ((E z).mulVec u)).re) +
        (∑ w ∈ W₁, (dotProduct (star u) ((E w).mulVec u)).re) = 1 := by
      have h1 := Finset.sum_filter_add_sum_filter_not Finset.univ
        (fun z : Fin M => ((P_K * E z * P_K).trace).re = 0)
        (fun z => (dotProduct (star u) ((E z).mulVec u)).re)
      change (∑ z ∈ Z₁, (dotProduct (star u) ((E z).mulVec u)).re) +
        (∑ w ∈ W₁, (dotProduct (star u) ((E w).mulVec u)).re) =
        ∑ z : Fin M, (dotProduct (star u) ((E z).mulVec u)).re at h1
      rw [Finset.add_sum_erase Z₁ (fun z => (dotProduct (star u) ((E z).mulVec u)).re) hx0_in_Z1, h1,
        ← Complex.re_sum, ← dotProduct_sum, ← Matrix.sum_mulVec, hSum, Matrix.one_mulVec, hu_norm]
    have hW_le : (∑ w ∈ W₁, (dotProduct (star u) ((E w).mulVec u)).re) ≤
        (r_sz : ℝ) * δ_F - ((r_sz : ℝ) - 1) * lam :=
      le_trans (Finset.sum_le_sum fun w hw => hu_W1_le w hw) hsum_W1_S_ub
    have hr2 : (2 : ℝ) ≤ (r_sz : ℝ) := by exact_mod_cast hr_ge2
    nlinarith
  -- 4. Apply backward CPL on x₀ evaluated at u:
  have hbwd_quad : lam * (1 - δ_F) * (∑ z ∈ Z₁.erase x₀, (dotProduct (star u) ((E z).mulVec u)).re) ≤
      δ_B * lam := by
    have hsub_er : Z₁.erase x₀ ⊆ Finset.univ.erase x₀ :=
      Finset.erase_subset_erase x₀ (Finset.subset_univ Z₁)
    have hbwd_u := (matLE_iff_quad _ _).mp (hBwd x₀) u
    have hrhs_u : (dotProduct (star u) (((δ_B : ℂ) • E x₀).mulVec u)).re = δ_B * lam := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hu_eig]
    rw [hrhs_u] at hbwd_u
    have hterm_nonneg : ∀ y ∈ Finset.univ.erase x₀,
        0 ≤ (dotProduct (star u) ((cpDual (K y) (E x₀)).mulVec u)).re := by
      intro y _
      have h0 : MatLE (0 : Matrix (Fin M) (Fin M) ℂ) (E x₀) := by
        intro v; simpa using branchEffect_matPSD (K x₀) v
      have hq := (matLE_iff_quad _ _).mp (cpDual_mono (K y) h0) u
      have hz : cpDual (K y) 0 = 0 := by unfold cpDual; simp
      simpa [hz] using hq
    have hsum_ge : ∑ z ∈ Z₁.erase x₀, (dotProduct (star u) ((cpDual (K z) (E x₀)).mulVec u)).re ≤
        δ_B * lam := by
      refine le_trans (Finset.sum_le_sum_of_subset_of_nonneg hsub_er fun y hy _ => hterm_nonneg y hy) ?_
      rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum] at hbwd_u
      exact hbwd_u
    refine le_trans ?_ hsum_ge
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun z hz => ?_
    have hzZ1 : z ∈ Z₁ := Finset.mem_of_mem_erase hz
    have hLEz_le_E0 : MatLE ((lam : ℂ) • E z) (E x₀) := by
      have h1 : MatLE ((lam : ℂ) • E z) ((lam : ℂ) • P_S) := by
        intro v
        have hv := (hZ1_support z hzZ1).2 v
        rw [← smul_sub, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul]
        exact mul_nonneg hL_pos.le hv
      exact matLE_trans h1 hE0_ge_LPS
    have hfwd_Ez : MatLE (((1 - δ_F : ℝ) : ℂ) • E z) (cpDual (K z) (E z)) := by
      intro v
      have hf := (matLE_iff_quad _ _).mp (hFwd z) v
      have hcp_sub : cpDual (K z) (1 - E z) = E z - cpDual (K z) (E z) := by
        unfold E branchEffect cpDual
        rw [← Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl fun α _ => by noncomm_ring
      rw [hcp_sub, Matrix.sub_mulVec, dotProduct_sub, Complex.sub_re,
        Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul] at hf
      rw [Matrix.sub_mulVec, Matrix.smul_mulVec, dotProduct_sub, dotProduct_smul,
        Complex.sub_re, smul_eq_mul, Complex.re_ofReal_mul]
      linarith
    have h1 := cpDual_mono (K z) hLEz_le_E0
    have hsm : cpDual (K z) ((lam : ℂ) • E z) = (lam : ℂ) • cpDual (K z) (E z) := by
      unfold cpDual; rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun γ _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
    rw [hsm] at h1
    have hq1 := (matLE_iff_quad _ _).mp h1 u
    have hq2 := (matLE_iff_quad _ _).mp hfwd_Ez u
    rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul] at hq1 hq2
    nlinarith
  -- Cancel lam > 0 cleanly by splitting on δ_F < 1 / (M - 1) vs 1 / (M - 1) ≤ δ_F!
  have hr_le : (r_sz : ℝ) ≤ (M : ℝ) - 1 := by
    have h1 : (r_sz : ℝ) ≤ ((M - 1 : ℕ) : ℝ) := by exact_mod_cast hr_le_M1
    have h2 : ((M - 1 : ℕ) : ℝ) = (M : ℝ) - 1 := Nat.cast_sub (by omega)
    linarith
  have hM1_ge1 : (1 : ℝ) ≤ (M : ℝ) - 1 := by
    have hM2' : (2 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hM2
    linarith
  by_cases hlt : δ_F < 1 / ((M : ℝ) - 1)
  · have hdF_lt1 : δ_F < 1 := by
      have : 1 / ((M : ℝ) - 1) ≤ 1 := by rw [div_le_one hM1_pos]; exact hM1_ge1
      linarith
    have h1 : (1 - δ_F) * (1 - (r_sz : ℝ) * δ_F) ≤ δ_B := by
      have hprod : lam * ((1 - δ_F) * (1 - (r_sz : ℝ) * δ_F)) ≤ lam * δ_B := by
        have hstep : lam * (1 - δ_F) * (1 - (r_sz : ℝ) * δ_F) ≤
            lam * (1 - δ_F) * (∑ z ∈ Z₁.erase x₀, (dotProduct (star u) ((E z).mulVec u)).re) :=
          mul_le_mul_of_nonneg_left hu_Z1_lb (mul_nonneg hL_pos.le (by linarith))
        linarith
      exact le_of_mul_le_mul_left hprod hL_pos
    have hfac : 1 - ((M : ℝ) - 1) * δ_F ≤ 1 - (r_sz : ℝ) * δ_F := by
      have := mul_le_mul_of_nonneg_right hr_le hδF
      linarith
    have hquad : (1 - δ_F) * (1 - ((M : ℝ) - 1) * δ_F) ≤ δ_B :=
      le_trans (mul_le_mul_of_nonneg_left hfac (by linarith)) h1
    refine ⟨?_, fun _ => hquad⟩
    have hsq_nonneg : 0 ≤ ((M : ℝ) - 1) * δ_F ^ 2 := mul_nonneg hM1_pos.le (sq_nonneg δ_F)
    have hid : (1 - δ_F) * (1 - ((M : ℝ) - 1) * δ_F) - (1 - (M : ℝ) * δ_F) =
        ((M : ℝ) - 1) * δ_F ^ 2 := by ring
    linarith
  · push Not at hlt
    have h1 : (1 : ℝ) ≤ δ_F * ((M : ℝ) - 1) := (div_le_iff₀ hM1_pos).mp hlt
    refine ⟨?_, fun hcontra => absurd hcontra (not_lt.mpr hlt)⟩
    have h2 : δ_F * ((M : ℝ) - 1) ≤ (M : ℝ) * δ_F := by linarith
    linarith

/-- **`ℂ²` Collapse Corollary (`d = M = 2`)**:
Any non-PVM 2-outcome CP instrument on `ℂ²` (i.e., with some effect of rank 2) satisfies
`1 ≤ 2 * δ_F + δ_B`, and `(1 - δ_F)^2 ≤ δ_B` whenever `δ_F < 1`. -/
theorem c2_collapse_corollary {rK : ℕ}
    (K : Fin 2 → Fin rK → Matrix (Fin 2) (Fin 2) ℂ)
    (x₀ : Fin 2)
    {δ_F δ_B : ℝ} (hδF : 0 ≤ δ_F) (hδB : 0 ≤ δ_B)
    (hSum : (∑ z : Fin 2, branchEffect (K z)) = 1)
    (hNonzero : ∀ z : Fin 2, ∃ R : Matrix (Fin 2) (Fin 2) ℂ,
      0 < ((cpApply (K z) (R * Rᴴ)).trace).re)
    (hFwd : ∀ z : Fin 2, MatLE (cpDual (K z) (1 - branchEffect (K z)))
      ((δ_F : ℂ) • branchEffect (K z)))
    (hBwd : ∀ z : Fin 2, MatLE (∑ y ∈ Finset.univ.erase z, cpDual (K y) (branchEffect (K z)))
      ((δ_B : ℂ) • branchEffect (K z)))
    (hRank2 : 2 ≤ (Finset.univ.filter (fun i : Fin 2 =>
      0 < (branchEffect_isHermitian (K x₀)).eigenvalues i)).card) :
    (1 : ℝ) ≤ 2 * δ_F + δ_B ∧ (δ_F < 1 → (1 - δ_F) ^ 2 ≤ δ_B) := by
  have h := universal_d_eq_M_bidirectional_collapse (M := 2) (by omega) K x₀ hδF hδB
    hSum hNonzero hFwd hBwd hRank2
  refine ⟨by simpa using h.1, fun hlt => ?_⟩
  have h2 := h.2 (by norm_num; exact hlt)
  norm_num at h2
  nlinarith

/-- Clean diagonal 3×3 helper avoiding `![...]` `whnf` blowup. -/
private def bdiag3 (a b c : ℂ) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.diagonal fun i => match i.val with | 0 => a | 1 => b | _ => c

private lemma bdiag3_matLE {a0 a1 a2 b0 b1 b2 : ℝ} (h0 : a0 ≤ b0) (h1 : a1 ≤ b1) (h2 : a2 ≤ b2) :
    MatLE (bdiag3 a0 a1 a2) (bdiag3 b0 b1 b2) := by
  intro v
  have hre : ∀ c : ℝ, ∀ z : ℂ, (star z * ((c : ℂ) * z)).re = c * ‖z‖ ^ 2 := by
    intro c z
    have : star z * ((c : ℂ) * z) = (c : ℂ) * (star z * z) := by ring
    rw [this, Complex.re_ofReal_mul, Complex.star_def, Complex.conj_mul']; norm_cast
  have hsub : bdiag3 (b0 : ℂ) b1 b2 - bdiag3 (a0 : ℂ) a1 a2 =
      bdiag3 ((b0 - a0 : ℝ) : ℂ) ((b1 - a1 : ℝ) : ℂ) ((b2 - a2 : ℝ) : ℂ) := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [bdiag3]
  rw [hsub]
  simp only [bdiag3, Matrix.mulVec_diagonal, dotProduct, Pi.star_apply, Fin.sum_univ_three,
    Complex.add_re, Fin.val_zero, Fin.val_one, Fin.val_two]
  rw [hre (b0 - a0) (v 0), hre (b1 - a1) (v 1), hre (b2 - a2) (v 2)]
  nlinarith [sq_nonneg ‖v 0‖, sq_nonneg ‖v 1‖, sq_nonneg ‖v 2‖]

private lemma mul_bdiag3_mul_apply (A B : Matrix (Fin 3) (Fin 3) ℂ) (d0 d1 d2 : ℂ) (i j : Fin 3) :
    (A * bdiag3 d0 d1 d2 * B) i j = A i 0 * d0 * B 0 j + A i 1 * d1 * B 1 j + A i 2 * d2 * B 2 j := by
  simp [bdiag3, Matrix.mul_apply, Matrix.diagonal_apply, Fin.sum_univ_three]

/-- Concrete `3 × 3` Kraus operators for the continuous `d = M + 1 = 3, M = 2` non-PVM
bidirectional relative-CPL family (`E_0 = diag(1, 0, 1/2)`, `E_1 = diag(0, 1, 1/2)`):
`K_{x,0} = |x⟩⟨x|`, `K_{x,1} = (1 / √2) (cos θ |x⟩ + sin θ |2⟩) ⟨2|` for `x ∈ {0, 1}`. -/
noncomputable def c3SatKraus (θ : ℝ) (x γ : Fin 2) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.of fun i j =>
    match x.val, γ.val, i.val, j.val with
    | 0, 0, 0, 0 => 1
    | 0, 1, 0, 2 => (((Real.cos θ / Real.sqrt 2 : ℝ)) : ℂ)
    | 0, 1, 2, 2 => (((Real.sin θ / Real.sqrt 2 : ℝ)) : ℂ)
    | 1, 0, 1, 1 => 1
    | 1, 1, 1, 2 => (((Real.cos θ / Real.sqrt 2 : ℝ)) : ℂ)
    | 1, 1, 2, 2 => (((Real.sin θ / Real.sqrt 2 : ℝ)) : ℂ)
    | _, _, _, _ => 0

private lemma c3Sat_div2 (a b : ℝ) : a / Real.sqrt 2 * (b / Real.sqrt 2) = a * b / 2 := by
  have hsq2 : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
  calc
    a / Real.sqrt 2 * (b / Real.sqrt 2) = a * b / (Real.sqrt 2 * Real.sqrt 2) := by ring
    _ = a * b / 2 := by rw [hsq2]

private lemma c3Sat_div2_c (a b : ℝ) :
    ((a / Real.sqrt 2 : ℝ) : ℂ) * ((b / Real.sqrt 2 : ℝ) : ℂ) = ((a * b / 2 : ℝ) : ℂ) := by
  exact_mod_cast c3Sat_div2 a b

private lemma c3Sat_E0 (θ : ℝ) :
    branchEffect (c3SatKraus θ 0) = bdiag3 1 0 ((1 / 2 : ℝ) : ℂ) := by
  have hcomb : (Real.cos θ / Real.sqrt 2) * (Real.cos θ / Real.sqrt 2) +
      (Real.sin θ / Real.sqrt 2) * (Real.sin θ / Real.sqrt 2) = 1 / 2 := by
    rw [c3Sat_div2, c3Sat_div2]
    have hpyth := Real.cos_sq_add_sin_sq θ
    nlinarith
  have hc : ((Real.cos θ / Real.sqrt 2 : ℝ) : ℂ) * ((Real.cos θ / Real.sqrt 2 : ℝ) : ℂ) +
      ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) * ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) =
      ((1 / 2 : ℝ) : ℂ) := by exact_mod_cast hcomb
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [branchEffect, cpDual, c3SatKraus, bdiag3, Fin.sum_univ_two, Fin.sum_univ_three,
      Matrix.mul_apply, -Complex.ofReal_sin, -Complex.ofReal_cos]
  push_cast at hc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hc

private lemma c3Sat_E1 (θ : ℝ) :
    branchEffect (c3SatKraus θ 1) = bdiag3 0 1 ((1 / 2 : ℝ) : ℂ) := by
  have hcomb : (Real.cos θ / Real.sqrt 2) * (Real.cos θ / Real.sqrt 2) +
      (Real.sin θ / Real.sqrt 2) * (Real.sin θ / Real.sqrt 2) = 1 / 2 := by
    rw [c3Sat_div2, c3Sat_div2]
    have hpyth := Real.cos_sq_add_sin_sq θ
    nlinarith
  have hc : ((Real.cos θ / Real.sqrt 2 : ℝ) : ℂ) * ((Real.cos θ / Real.sqrt 2 : ℝ) : ℂ) +
      ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) * ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) =
      ((1 / 2 : ℝ) : ℂ) := by exact_mod_cast hcomb
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [branchEffect, cpDual, c3SatKraus, bdiag3, Fin.sum_univ_two, Fin.sum_univ_three,
      Matrix.mul_apply, -Complex.ofReal_sin, -Complex.ofReal_cos]
  push_cast at hc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hc

private lemma c3Sat_dual01 (θ : ℝ) :
    cpDual (c3SatKraus θ 0) (bdiag3 0 1 ((1 / 2 : ℝ) : ℂ)) =
      bdiag3 0 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
  have hcomb : (Real.sin θ / Real.sqrt 2) * (1 / 2) * (Real.sin θ / Real.sqrt 2) =
      (Real.sin θ) ^ 2 / 4 := by
    have : (Real.sin θ / Real.sqrt 2) * (1 / 2) * (Real.sin θ / Real.sqrt 2) =
        (1 / 2) * ((Real.sin θ / Real.sqrt 2) * (Real.sin θ / Real.sqrt 2)) := by ring
    rw [this, c3Sat_div2]; ring
  have hc : ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) * ((1 / 2 : ℝ) : ℂ) *
      ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) = (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
    exact_mod_cast hcomb
  ext i j
  simp only [cpDual, Matrix.sum_apply, Fin.sum_univ_two, mul_bdiag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3SatKraus, bdiag3, -Complex.ofReal_sin, -Complex.ofReal_cos]
  push_cast at hc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hc

private lemma c3Sat_dual10 (θ : ℝ) :
    cpDual (c3SatKraus θ 1) (bdiag3 1 0 ((1 / 2 : ℝ) : ℂ)) =
      bdiag3 0 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
  have hcomb : (Real.sin θ / Real.sqrt 2) * (1 / 2) * (Real.sin θ / Real.sqrt 2) =
      (Real.sin θ) ^ 2 / 4 := by
    have : (Real.sin θ / Real.sqrt 2) * (1 / 2) * (Real.sin θ / Real.sqrt 2) =
        (1 / 2) * ((Real.sin θ / Real.sqrt 2) * (Real.sin θ / Real.sqrt 2)) := by ring
    rw [this, c3Sat_div2]; ring
  have hc : ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) * ((1 / 2 : ℝ) : ℂ) *
      ((Real.sin θ / Real.sqrt 2 : ℝ) : ℂ) = (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
    exact_mod_cast hcomb
  ext i j
  simp only [cpDual, Matrix.sum_apply, Fin.sum_univ_two, mul_bdiag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3SatKraus, bdiag3, -Complex.ofReal_sin, -Complex.ofReal_cos]
  push_cast at hc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hc

private lemma c3Sat_apply0 (θ : ℝ) :
    cpApply (c3SatKraus θ 0) (bdiag3 0 0 1) = Matrix.of fun i j =>
      match i.val, j.val with
      | 0, 0 => (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ)
      | 0, 2 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 0 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 2 => (((Real.sin θ) ^ 2 / 2 : ℝ) : ℂ)
      | _, _ => 0 := by
  have hcc := c3Sat_div2_c (Real.cos θ) (Real.cos θ)
  have hcs := c3Sat_div2_c (Real.cos θ) (Real.sin θ)
  have hsc := c3Sat_div2_c (Real.sin θ) (Real.cos θ)
  have hss := c3Sat_div2_c (Real.sin θ) (Real.sin θ)
  ext i j
  simp only [cpApply, Matrix.sum_apply, Fin.sum_univ_two, mul_bdiag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3SatKraus, -Complex.ofReal_sin, -Complex.ofReal_cos]
  · rw [sq]; push_cast at hcc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hcc
  · push_cast at hcs ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hcs
  · rw [mul_comm (Real.cos θ : ℂ)]; push_cast at hsc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hsc
  · rw [sq]; push_cast at hss ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hss

private lemma c3Sat_apply1 (θ : ℝ) :
    cpApply (c3SatKraus θ 1) (bdiag3 0 0 1) = Matrix.of fun i j =>
      match i.val, j.val with
      | 1, 1 => (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ)
      | 1, 2 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 1 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 2 => (((Real.sin θ) ^ 2 / 2 : ℝ) : ℂ)
      | _, _ => 0 := by
  have hcc := c3Sat_div2_c (Real.cos θ) (Real.cos θ)
  have hcs := c3Sat_div2_c (Real.cos θ) (Real.sin θ)
  have hsc := c3Sat_div2_c (Real.sin θ) (Real.cos θ)
  have hss := c3Sat_div2_c (Real.sin θ) (Real.sin θ)
  ext i j
  simp only [cpApply, Matrix.sum_apply, Fin.sum_univ_two, mul_bdiag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3SatKraus, -Complex.ofReal_sin, -Complex.ofReal_cos]
  · rw [sq]; push_cast at hcc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hcc
  · push_cast at hcs ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hcs
  · rw [mul_comm (Real.cos θ : ℂ)]; push_cast at hsc ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hsc
  · rw [sq]; push_cast at hss ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using hss

private noncomputable def c3SatD (θ : ℝ) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.of fun i j =>
    match i.val, j.val with
    | 0, 0 => ((-(Real.sin θ) ^ 2 : ℝ) : ℂ)
    | 0, 2 => (((Real.cos θ * Real.sin θ : ℝ)) : ℂ)
    | 2, 0 => (((Real.cos θ * Real.sin θ : ℝ)) : ℂ)
    | 2, 2 => (((Real.sin θ) ^ 2 : ℝ) : ℂ)
    | _, _ => 0

private noncomputable def c3SatW (θ : ℝ) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.of fun i j =>
    match i.val, j.val with
    | 0, 0 => ((-(Real.sin θ) : ℝ) : ℂ)
    | 0, 2 => ((Real.cos θ : ℝ) : ℂ)
    | 1, 1 => 1
    | 2, 0 => ((Real.cos θ : ℝ) : ℂ)
    | 2, 2 => ((Real.sin θ : ℝ) : ℂ)
    | _, _ => 0

private lemma c3SatW_unitL (θ : ℝ) : (c3SatW θ)ᴴ * c3SatW θ = 1 := by
  have hpyth_c : ((Real.sin θ : ℂ) * (Real.sin θ : ℂ)) + ((Real.cos θ : ℂ) * (Real.cos θ : ℂ)) = 1 := by
    have : Real.sin θ * Real.sin θ + Real.cos θ * Real.cos θ = 1 := by
      have := Real.cos_sq_add_sin_sq θ; nlinarith
    exact_mod_cast this
  have hpyth_c2 : ((Real.cos θ : ℂ) * (Real.cos θ : ℂ)) + ((Real.sin θ : ℂ) * (Real.sin θ : ℂ)) = 1 := by
    rw [add_comm]; exact hpyth_c
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [c3SatW, Matrix.mul_apply, Fin.sum_univ_three, -Complex.ofReal_sin, -Complex.ofReal_cos]
  · simpa [mul_neg, neg_mul, -Complex.ofReal_sin, -Complex.ofReal_cos] using hpyth_c
  · ring
  · ring
  · exact hpyth_c2

private lemma c3SatW_unitR (θ : ℝ) : c3SatW θ * (c3SatW θ)ᴴ = 1 := by
  have hW_sym : (c3SatW θ)ᴴ = c3SatW θ := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [c3SatW, -Complex.ofReal_sin, -Complex.ofReal_cos]
  rw [hW_sym]; simpa [hW_sym] using c3SatW_unitL θ

private lemma c3SatW_mul_D (θ : ℝ) :
    c3SatW θ * c3SatD θ = bdiag3 (Real.sin θ : ℂ) 0 (Real.sin θ : ℂ) := by
  have hpyth := Real.cos_sq_add_sin_sq θ
  have h00r : -Real.sin θ * -(Real.sin θ ^ 2) + Real.cos θ * (Real.cos θ * Real.sin θ) = Real.sin θ := by
    have : -Real.sin θ * -(Real.sin θ ^ 2) + Real.cos θ * (Real.cos θ * Real.sin θ) =
        Real.sin θ * ((Real.cos θ) ^ 2 + (Real.sin θ) ^ 2) := by ring
    rw [this, hpyth, mul_one]
  have h00c : ((-(Real.sin θ) : ℝ) : ℂ) * ((-(Real.sin θ) ^ 2 : ℝ) : ℂ) +
      ((Real.cos θ : ℝ) : ℂ) * (((Real.cos θ * Real.sin θ : ℝ)) : ℂ) = (Real.sin θ : ℂ) := by
    exact_mod_cast h00r
  have h22r : Real.cos θ * (Real.cos θ * Real.sin θ) + Real.sin θ * (Real.sin θ ^ 2) = Real.sin θ := by
    have : Real.cos θ * (Real.cos θ * Real.sin θ) + Real.sin θ * (Real.sin θ ^ 2) =
        Real.sin θ * ((Real.cos θ) ^ 2 + (Real.sin θ) ^ 2) := by ring
    rw [this, hpyth, mul_one]
  have h22c : ((Real.cos θ : ℝ) : ℂ) * (((Real.cos θ * Real.sin θ : ℝ)) : ℂ) +
      ((Real.sin θ : ℝ) : ℂ) * (((Real.sin θ) ^ 2 : ℝ) : ℂ) = (Real.sin θ : ℂ) := by
    exact_mod_cast h22r
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [c3SatW, c3SatD, bdiag3, Matrix.mul_apply, Fin.sum_univ_three,
      -Complex.ofReal_sin, -Complex.ofReal_cos]
  · push_cast at h00c ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using h00c
  · ring
  · ring
  · push_cast at h22c ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using h22c

private lemma c3SatD_isHermitian (θ : ℝ) : (c3SatD θ).IsHermitian := by
  unfold Matrix.IsHermitian
  ext i j; fin_cases i <;> fin_cases j <;>
    simp only [Matrix.conjTranspose_apply, c3SatD, Matrix.of_apply,
      star_zero, Complex.star_def, Complex.conj_ofReal]

private lemma c3SatD_hermTraceNorm {θ : ℝ} (hsin_pos : 0 < Real.sin θ) :
    hermTraceNorm (c3SatD_isHermitian θ) = 2 * Real.sin θ := by
  have hDH := c3SatD_isHermitian θ
  let W := c3SatW θ
  have hW_unitL : Wᴴ * W = 1 := c3SatW_unitL θ
  have hW_unitR : W * Wᴴ = 1 := c3SatW_unitR θ
  have hWD : W * c3SatD θ = bdiag3 (Real.sin θ : ℂ) 0 (Real.sin θ : ℂ) := c3SatW_mul_D θ
  have hlb : 2 * Real.sin θ ≤ hermTraceNorm hDH := by
    have h1 := dual_contraction_le_hermTraceNorm hDH (isLeftContraction_of_unitary W hW_unitL)
    have htr : (W * c3SatD θ).trace = (((2 * Real.sin θ : ℝ) : ℂ)) := by
      rw [hWD]
      simp only [bdiag3, Matrix.trace_diagonal, Fin.sum_univ_three, Fin.val_zero, Fin.val_one,
        Fin.val_two, add_zero]
      push_cast; ring
    rw [htr, Complex.norm_real, Real.norm_of_nonneg (by positivity)] at h1
    exact h1
  have hub : hermTraceNorm hDH ≤ 2 * Real.sin θ := by
    refine hermTraceNorm_le_of_contraction_bound hDH fun V hV => ?_
    set M := V * Wᴴ
    have hM_con : IsLeftContraction M := by
      intro B
      have h1 : frobSq (Wᴴ * B) = frobSq B :=
        frobSq_unitary_mul Wᴴ B (by simpa using hW_unitR)
      calc
        frobSq (M * B) = frobSq (V * (Wᴴ * B)) := by rw [Matrix.mul_assoc]
        _ ≤ frobSq (Wᴴ * B) := hV (Wᴴ * B)
        _ = frobSq B := h1
    have hM_diag : ∀ k : Fin 3, ‖M k k‖ ≤ 1 := by
      intro k
      let Ek : Matrix (Fin 3) (Fin 3) ℂ := Matrix.of fun i j => if i = k ∧ j = k then 1 else 0
      have hEk : frobSq Ek = 1 := by
        unfold frobSq
        fin_cases k <;> simp [Ek, Fin.sum_univ_three]
      have hMEk : (M * Ek) k k = M k k := by
        simp [Matrix.mul_apply, Ek]
      have hle1 : ‖(M * Ek) k k‖ ^ 2 ≤ frobSq (M * Ek) := by
        unfold frobSq
        refine le_trans ?_ (Finset.single_le_sum (f := fun i => ∑ j : Fin 3, ‖(M * Ek) i j‖ ^ 2)
          (fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _) (Finset.mem_univ k))
        exact Finset.single_le_sum (f := fun j => ‖(M * Ek) k j‖ ^ 2)
          (fun _ _ => sq_nonneg _) (Finset.mem_univ k)
      have hsq1 : ‖M k k‖ ^ 2 ≤ 1 := by
        rw [← hMEk]; exact le_trans hle1 (le_trans (hM_con Ek) hEk.le)
      nlinarith [norm_nonneg (M k k)]
    have hVD : V * c3SatD θ = M * (W * c3SatD θ) := by
      simp only [M, Matrix.mul_assoc, ← Matrix.mul_assoc Wᴴ W (c3SatD θ), hW_unitL, Matrix.one_mul]
    rw [hVD, hWD]
    have htr : (M * bdiag3 (Real.sin θ : ℂ) 0 (Real.sin θ : ℂ)).trace =
        M 0 0 * (Real.sin θ : ℂ) + M 2 2 * (Real.sin θ : ℂ) := by
      simp only [bdiag3, Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.diagonal_apply,
        Fin.sum_univ_three, Fin.val_zero, Fin.val_one, Fin.val_two]
      simp
    rw [htr]
    calc
      ‖M 0 0 * (Real.sin θ : ℂ) + M 2 2 * (Real.sin θ : ℂ)‖
          ≤ ‖M 0 0 * (Real.sin θ : ℂ)‖ + ‖M 2 2 * (Real.sin θ : ℂ)‖ := norm_add_le _ _
      _ = ‖M 0 0‖ * |Real.sin θ| + ‖M 2 2‖ * |Real.sin θ| := by
            rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs]
      _ = ‖M 0 0‖ * Real.sin θ + ‖M 2 2‖ * Real.sin θ := by rw [abs_of_pos hsin_pos]
      _ ≤ 1 * Real.sin θ + 1 * Real.sin θ := by gcongr <;> exact hM_diag _
      _ = 2 * Real.sin θ := by ring
  exact le_antisymm hub hlb

/-- **Concrete `3 × 3` Matrix Exact `2√2` Constant-Sharp Saturation & `d = M + 1` Family Witness
(Theorem 4(a), (d) for `M = 2`)**:
For every `θ ∈ (0, π/2)` with `δ = (sin θ)² / 2`, the concrete 2-outcome non-PVM CP instrument
`c3SatKraus θ` on `ℂ³` (both effects rank 2: `E_0 = diag(1, 0, 1/2)`, `E_1 = diag(0, 1, 1/2)`) obeys:
1. Exact TP normalization `branchEffect (K 0) + branchEffect (K 1) = 1`,
2. Exact all-input matrix forward AND backward relative `δ`-CPL (`MatLE`) on BOTH branches `x = 0, 1`,
3. `P_0 = |0⟩⟨0|` obeys `(1/2) P_0 ≤ E_0` and `(1/2)(1 - P_0) ≤ 1 - E_0`,
4. On `ρ = |2⟩⟨2|`, `p_0 = 1/2`, `q_0 = (cos² θ) / 2 > 0`, and the literal Schatten-1 trace norm
   of `σ̂_0 - φ̂_0` equals **`2 sin θ = 2 √(2 δ)`** identically for ALL `θ ∈ (0, π/2)`! -/
theorem c3_bidirectional_two_sqrt_two_saturation {θ : ℝ}
    (hθ0 : 0 < θ) (hθ1 : θ < Real.pi / 2) :
    let K := c3SatKraus θ
    let δ : ℝ := (Real.sin θ) ^ 2 / 2
    let ρ : Matrix (Fin 3) (Fin 3) ℂ := bdiag3 0 0 1
    let P₀ : Matrix (Fin 3) (Fin 3) ℂ := bdiag3 1 0 0
    let σ₀ := cpApply (K 0) ρ
    let φ₀ := P₀ * (cpApply (K 0) ρ + cpApply (K 1) ρ) * P₀
    let p₀ := (σ₀.trace).re
    let q₀ := (φ₀.trace).re
    (branchEffect (K 0) + branchEffect (K 1) = 1) ∧
    (∀ x : Fin 2, MatLE (cpDual (K x) (1 - branchEffect (K x))) ((δ : ℂ) • branchEffect (K x))) ∧
    (∀ x : Fin 2, MatLE (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x)))
      ((δ : ℂ) • branchEffect (K x))) ∧
    (MatLE ((1 / 2 : ℂ) • P₀) (branchEffect (K 0)) ∧
      MatLE ((1 / 2 : ℂ) • (1 - P₀)) (1 - branchEffect (K 0))) ∧
    (∃ (hNorm : (((p₀⁻¹ : ℝ) : ℂ) • σ₀ - ((q₀⁻¹ : ℝ) : ℂ) • φ₀).IsHermitian),
      hermTraceNorm hNorm = 2 * Real.sin θ ∧ hermTraceNorm hNorm = 2 * Real.sqrt (2 * δ)) := by
  intro K δ ρ P₀ σ₀ φ₀ p₀ q₀
  have hsin_pos : 0 < Real.sin θ := Real.sin_pos_of_pos_of_lt_pi hθ0 (by linarith [Real.pi_pos])
  have hcos_pos : 0 < Real.cos θ := Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], hθ1⟩
  have hpyth : (Real.cos θ) ^ 2 + (Real.sin θ) ^ 2 = 1 := Real.cos_sq_add_sin_sq θ
  have hE0 : branchEffect (K 0) = bdiag3 1 0 ((1 / 2 : ℝ) : ℂ) := c3Sat_E0 θ
  have hE1 : branchEffect (K 1) = bdiag3 0 1 ((1 / 2 : ℝ) : ℂ) := c3Sat_E1 θ
  have hSum : branchEffect (K 0) + branchEffect (K 1) = 1 := by
    rw [hE0, hE1]; ext i j; fin_cases i <;> fin_cases j <;> simp [bdiag3]; norm_num
  have h1mE0 : 1 - branchEffect (K 0) = branchEffect (K 1) := by rw [← hSum]; abel
  have h1mE1 : 1 - branchEffect (K 1) = branchEffect (K 0) := by rw [← hSum]; abel
  have hdual01 : cpDual (K 0) (branchEffect (K 1)) = bdiag3 0 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
    rw [hE1]; exact c3Sat_dual01 θ
  have hdual10 : cpDual (K 1) (branchEffect (K 0)) = bdiag3 0 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
    rw [hE0]; exact c3Sat_dual10 θ
  have hle_E0 : MatLE (bdiag3 0 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ)) ((δ : ℂ) • branchEffect (K 0)) := by
    have hr : ((δ : ℂ) • branchEffect (K 0)) = bdiag3 (δ : ℂ) 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
      rw [hE0]; ext i j; fin_cases i <;> fin_cases j <;> simp [bdiag3, δ]; ring
    rw [hr]; exact bdiag3_matLE (by positivity) le_rfl le_rfl
  have hle_E1 : MatLE (bdiag3 0 0 (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ)) ((δ : ℂ) • branchEffect (K 1)) := by
    have hr : ((δ : ℂ) • branchEffect (K 1)) = bdiag3 0 (δ : ℂ) (((Real.sin θ) ^ 2 / 4 : ℝ) : ℂ) := by
      rw [hE1]; ext i j; fin_cases i <;> fin_cases j <;> simp [bdiag3, δ]; ring
    rw [hr]; exact bdiag3_matLE le_rfl (by positivity) le_rfl
  have hFwd : ∀ x : Fin 2, MatLE (cpDual (K x) (1 - branchEffect (K x))) ((δ : ℂ) • branchEffect (K x)) := by
    intro x; fin_cases x
    · change MatLE (cpDual (K 0) (1 - branchEffect (K 0))) ((δ : ℂ) • branchEffect (K 0))
      rw [h1mE0, hdual01]; exact hle_E0
    · change MatLE (cpDual (K 1) (1 - branchEffect (K 1))) ((δ : ℂ) • branchEffect (K 1))
      rw [h1mE1, hdual10]; exact hle_E1
  have hBwd : ∀ x : Fin 2, MatLE (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x)))
      ((δ : ℂ) • branchEffect (K x)) := by
    intro x; fin_cases x
    · change MatLE (∑ y ∈ Finset.univ.erase (0 : Fin 2), cpDual (K y) (branchEffect (K 0)))
        ((δ : ℂ) • branchEffect (K 0))
      have her : (Finset.univ.erase (0 : Fin 2)) = {1} := by decide
      rw [her, Finset.sum_singleton, hdual10]; exact hle_E0
    · change MatLE (∑ y ∈ Finset.univ.erase (1 : Fin 2), cpDual (K y) (branchEffect (K 1)))
        ((δ : ℂ) • branchEffect (K 1))
      have her : (Finset.univ.erase (1 : Fin 2)) = {0} := by decide
      rw [her, Finset.sum_singleton, hdual01]; exact hle_E1
  have hP0_ind : MatLE ((1 / 2 : ℂ) • P₀) (branchEffect (K 0)) ∧
      MatLE ((1 / 2 : ℂ) • (1 - P₀)) (1 - branchEffect (K 0)) := by
    constructor
    · have hl : ((1 / 2 : ℂ) • P₀) = bdiag3 ((1 / 2 : ℝ) : ℂ) 0 0 := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [P₀, bdiag3]
      rw [hl, hE0]; exact bdiag3_matLE (by norm_num) le_rfl (by norm_num)
    · have hl : ((1 / 2 : ℂ) • (1 - P₀)) = bdiag3 0 ((1 / 2 : ℝ) : ℂ) ((1 / 2 : ℝ) : ℂ) := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [P₀, bdiag3]
      rw [hl, h1mE0, hE1]; exact bdiag3_matLE le_rfl (by norm_num) le_rfl
  have hσ0 : σ₀ = Matrix.of fun i j =>
      match i.val, j.val with
      | 0, 0 => (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ)
      | 0, 2 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 0 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 2 => (((Real.sin θ) ^ 2 / 2 : ℝ) : ℂ)
      | _, _ => 0 := c3Sat_apply0 θ
  have hσ1 : cpApply (K 1) ρ = Matrix.of fun i j =>
      match i.val, j.val with
      | 1, 1 => (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ)
      | 1, 2 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 1 => (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ)
      | 2, 2 => (((Real.sin θ) ^ 2 / 2 : ℝ) : ℂ)
      | _, _ => 0 := c3Sat_apply1 θ
  have hφ0 : φ₀ = bdiag3 (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ) 0 0 := by
    change P₀ * (σ₀ + cpApply (K 1) ρ) * P₀ = bdiag3 (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ) 0 0
    rw [hσ0, hσ1]
    ext i j; fin_cases i <;> fin_cases j <;> simp [P₀, bdiag3, Matrix.mul_apply, Fin.sum_univ_three]
  have hp0 : p₀ = 1 / 2 := by
    simp only [p₀, hσ0, Matrix.trace, Matrix.diag, Fin.sum_univ_three, Matrix.of_apply,
      Fin.val_zero, Fin.val_one, Fin.val_two, add_zero, Complex.add_re, Complex.ofReal_re]
    linarith
  have hq0 : q₀ = (Real.cos θ) ^ 2 / 2 := by
    simp only [q₀, hφ0, bdiag3, Matrix.trace_diagonal, Fin.sum_univ_three, Fin.val_zero,
      Fin.val_one, Fin.val_two, add_zero, Complex.ofReal_re]
  let D : Matrix (Fin 3) (Fin 3) ℂ := c3SatD θ
  have hD_eq : (((p₀⁻¹ : ℝ) : ℂ) • σ₀ - ((q₀⁻¹ : ℝ) : ℂ) • φ₀) = D := by
    rw [hσ0, hφ0, hp0, hq0]
    have hc2_ne : (Real.cos θ) ^ 2 ≠ 0 := pow_ne_zero 2 hcos_pos.ne'
    have h00r : (1 / 2 : ℝ)⁻¹ * (Real.cos θ ^ 2 / 2) - (Real.cos θ ^ 2 / 2)⁻¹ * (Real.cos θ ^ 2 / 2) =
        -(Real.sin θ) ^ 2 := by
      have : (1 / 2 : ℝ)⁻¹ * (Real.cos θ ^ 2 / 2) - (Real.cos θ ^ 2 / 2)⁻¹ * (Real.cos θ ^ 2 / 2) =
          Real.cos θ ^ 2 - 1 := by field_simp [hc2_ne]
      linarith
    have h00c : (((1 / 2 : ℝ)⁻¹ : ℝ) : ℂ) * (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ) -
        ((((Real.cos θ) ^ 2 / 2)⁻¹ : ℝ) : ℂ) * (((Real.cos θ) ^ 2 / 2 : ℝ) : ℂ) =
        ((-(Real.sin θ) ^ 2 : ℝ) : ℂ) := by exact_mod_cast h00r
    have h02r : (1 / 2 : ℝ)⁻¹ * (Real.cos θ * Real.sin θ / 2) = Real.cos θ * Real.sin θ := by ring
    have h02c : (((1 / 2 : ℝ)⁻¹ : ℝ) : ℂ) * (((Real.cos θ * Real.sin θ / 2 : ℝ)) : ℂ) =
        (((Real.cos θ * Real.sin θ : ℝ)) : ℂ) := by exact_mod_cast h02r
    have h22r : (1 / 2 : ℝ)⁻¹ * (Real.sin θ ^ 2 / 2) = Real.sin θ ^ 2 := by ring
    have h22c : (((1 / 2 : ℝ)⁻¹ : ℝ) : ℂ) * (((Real.sin θ) ^ 2 / 2 : ℝ) : ℂ) =
        (((Real.sin θ) ^ 2 : ℝ) : ℂ) := by exact_mod_cast h22r
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [D, c3SatD, bdiag3, -Complex.ofReal_sin, -Complex.ofReal_cos]
    · push_cast at h00c ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using h00c
    · push_cast at h02c ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using h02c
    · push_cast at h02c ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using h02c
    · push_cast at h22c ⊢; simpa [-Complex.ofReal_sin, -Complex.ofReal_cos] using h22c
  have hDH : D.IsHermitian := c3SatD_isHermitian θ
  have hNormH : (((p₀⁻¹ : ℝ) : ℂ) • σ₀ - ((q₀⁻¹ : ℝ) : ℂ) • φ₀).IsHermitian := by
    rw [hD_eq]; exact hDH
  have hnorm_val : hermTraceNorm hNormH = 2 * Real.sin θ := by
    rw [hermTraceNorm_congr hD_eq hNormH hDH]
    exact c3SatD_hermTraceNorm hsin_pos
  have hsqrt_eq : 2 * Real.sin θ = 2 * Real.sqrt (2 * δ) := by
    simp only [δ]
    have h2δ : 2 * (Real.sin θ ^ 2 / 2) = (Real.sin θ) ^ 2 := by ring
    rw [h2δ, Real.sqrt_sq hsin_pos.le]
  exact ⟨hSum, hFwd, hBwd, hP0_ind, ⟨hNormH, hnorm_val, hnorm_val.trans hsqrt_eq⟩⟩

/-- **Universal Norm-Subunit Effect Obstruction**:
For ANY finite-dimensional CP instrument `K` on `ℂ^d` (`∑ E_z = 1_d`) satisfying forward (`δ_F`)
and backward (`δ_B`) relative CPL, if ANY effect `E_{x₁}` has operator norm strictly below `1`,
i.e., `E_{x₁} ≤ μ • 1` attained at a unit vector `u` (`⟨u, E_{x₁} u⟩ = μ ∈ (0, 1)`), then:
1. `1 - μ ≤ δ_F`,
2. `μ ≤ δ_B` (summing `I_{x₁}†(E_y) ≤ δ_B E_y` over `y ≠ x₁` gives `I_{x₁}†(1 - E_{x₁}) ≤ δ_B (1 - E_{x₁})`),
3. **`1 ≤ δ_F + δ_B`** unconditionally!

This provides the exact quantitative stability counterpart to the classical exact-repeatability
criterion (`‖E_x‖ = 1` for every nonzero effect). -/
theorem norm_subunit_effect_obstruction {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x₁ : Fin M) {μ δ_F δ_B : ℝ} (hμ0 : 0 < μ) (hμ1 : μ < 1)
    (hSum : (∑ z : Fin M, branchEffect (K z)) = 1)
    (hUB : MatLE (branchEffect (K x₁)) ((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)))
    (u : Fin d → ℂ) (hu_norm : (dotProduct (star u) u).re = 1)
    (hu_eig : (dotProduct (star u) ((branchEffect (K x₁)).mulVec u)).re = μ)
    (hFwd_x1 : MatLE (cpDual (K x₁) (1 - branchEffect (K x₁))) ((δ_F : ℂ) • branchEffect (K x₁)))
    (hBwd : ∀ y : Fin M, y ≠ x₁ →
      MatLE (∑ z ∈ Finset.univ.erase y, cpDual (K z) (branchEffect (K y)))
        ((δ_B : ℂ) • branchEffect (K y))) :
    1 - μ ≤ δ_F ∧ μ ≤ δ_B ∧ 1 ≤ δ_F + δ_B := by
  -- Step 1: (1 - μ) • 1 ≤ 1 - E_{x₁}  =>  (1 - μ) • E_{x₁} ≤ I_{x₁}†(1 - E_{x₁})
  have h1mμ_le : MatLE (((1 - μ : ℝ) : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ))
      (1 - branchEffect (K x₁)) := by
    intro v
    have hEq : (1 - branchEffect (K x₁)) - (((1 - μ : ℝ) : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) =
        ((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) - branchEffect (K x₁) := by
      ext i j; by_cases hij : i = j
      · simp [hij]
      · simp [hij]
    rw [hEq]
    exact hUB v
  have hDual_lb : MatLE (((1 - μ : ℝ) : ℂ) • branchEffect (K x₁))
      (cpDual (K x₁) (1 - branchEffect (K x₁))) := by
    have hsm : cpDual (K x₁) (((1 - μ : ℝ) : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) =
        (((1 - μ : ℝ) : ℂ) • branchEffect (K x₁)) := by
      unfold branchEffect cpDual; rw [Finset.smul_sum]
      refine Finset.sum_congr rfl fun γ _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
    rw [← hsm]
    exact cpDual_mono (K x₁) h1mμ_le
  -- Forward bound: (1 - μ) μ ≤ δ_F μ  =>  1 - μ ≤ δ_F
  have h1mμ_le_dF : 1 - μ ≤ δ_F := by
    have hq := (matLE_iff_quad _ _).mp (matLE_trans hDual_lb hFwd_x1) u
    have hql : (dotProduct (star u) ((((1 - μ : ℝ) : ℂ) • branchEffect (K x₁)).mulVec u)).re =
        (1 - μ) * μ := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hu_eig]
    have hqr : (dotProduct (star u) (((δ_F : ℂ) • branchEffect (K x₁)).mulVec u)).re = δ_F * μ := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hu_eig]
    nlinarith
  -- Step 2: For every y ≠ x₁, I_{x₁}†(E_y) ≤ ∑_{z ≠ y} I_z†(E_y) ≤ δ_B E_y
  have hBwd_single : ∀ y ∈ Finset.univ.erase x₁,
      MatLE (cpDual (K x₁) (branchEffect (K y))) ((δ_B : ℂ) • branchEffect (K y)) := by
    intro y hy
    have hyx : y ≠ x₁ := (Finset.mem_erase.mp hy).1
    have hx_mem : x₁ ∈ Finset.univ.erase y := Finset.mem_erase.mpr ⟨hyx.symm, Finset.mem_univ x₁⟩
    have hsingle : MatLE (cpDual (K x₁) (branchEffect (K y)))
        (∑ z ∈ Finset.univ.erase y, cpDual (K z) (branchEffect (K y))) := by
      have hsplit := (Finset.add_sum_erase (Finset.univ.erase y)
        (fun z => cpDual (K z) (branchEffect (K y))) hx_mem).symm
      rw [hsplit]
      unfold MatLE
      have hsub : (cpDual (K x₁) (branchEffect (K y)) +
          ∑ z ∈ (Finset.univ.erase y).erase x₁, cpDual (K z) (branchEffect (K y))) -
          cpDual (K x₁) (branchEffect (K y)) =
          ∑ z ∈ (Finset.univ.erase y).erase x₁, cpDual (K z) (branchEffect (K y)) := by abel
      rw [hsub]
      intro v
      rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
      refine Finset.sum_nonneg fun z _ => ?_
      have h0 : MatLE (0 : Matrix (Fin d) (Fin d) ℂ) (branchEffect (K y)) := by
        intro w; simpa using branchEffect_matPSD (K y) w
      have hz0 := cpDual_mono (K z) h0 v
      have hcz : cpDual (K z) 0 = 0 := by unfold cpDual; simp
      simpa [hcz] using hz0
    exact matLE_trans hsingle (hBwd y hyx)
  -- Sum over y ≠ x₁: I_{x₁}†(1 - E_{x₁}) ≤ δ_B (1 - E_{x₁})
  have hDual_ub : MatLE (cpDual (K x₁) (1 - branchEffect (K x₁)))
      ((δ_B : ℂ) • (1 - branchEffect (K x₁))) := by
    rw [one_sub_branchEffect_eq_sum_erase K hSum x₁]
    have hlin : cpDual (K x₁) (∑ y ∈ Finset.univ.erase x₁, branchEffect (K y)) =
        ∑ y ∈ Finset.univ.erase x₁, cpDual (K x₁) (branchEffect (K y)) := by
      unfold cpDual
      have h1 : ∀ γ : Fin r, (K x₁ γ)ᴴ * (∑ y ∈ Finset.univ.erase x₁, branchEffect (K y)) * K x₁ γ =
          ∑ y ∈ Finset.univ.erase x₁, (K x₁ γ)ᴴ * branchEffect (K y) * K x₁ γ := by
        intro γ; rw [Matrix.mul_sum, Matrix.sum_mul]
      simp_rw [h1]
      exact Finset.sum_comm
    rw [hlin, Finset.smul_sum]
    intro v
    rw [← Finset.sum_sub_distrib, Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
    exact Finset.sum_nonneg fun y hy => hBwd_single y hy v
  -- Evaluate (1 - μ) • E_{x₁} ≤ δ_B • (1 - E_{x₁}) at u  =>  μ ≤ δ_B
  have hμ_le_dB : μ ≤ δ_B := by
    have hq := (matLE_iff_quad _ _).mp (matLE_trans hDual_lb hDual_ub) u
    have hql : (dotProduct (star u) ((((1 - μ : ℝ) : ℂ) • branchEffect (K x₁)).mulVec u)).re =
        (1 - μ) * μ := by
      rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hu_eig]
    have hqr : (dotProduct (star u) (((δ_B : ℂ) • (1 - branchEffect (K x₁))).mulVec u)).re =
        δ_B * (1 - μ) := by
      rw [Matrix.smul_mulVec, Matrix.sub_mulVec, Matrix.one_mulVec, dotProduct_smul,
        dotProduct_sub, smul_eq_mul, Complex.re_ofReal_mul, Complex.sub_re, hu_norm, hu_eig]
    nlinarith
  exact ⟨h1mμ_le_dF, hμ_le_dB, by linarith⟩

private lemma herm_col_unit_and_eig {d : ℕ} {A : Matrix (Fin d) (Fin d) ℂ} (hA : A.IsHermitian)
    (i : Fin d) :
    dotProduct (star (fun k : Fin d => eigU hA k i)) (fun k : Fin d => eigU hA k i) = 1 ∧
    A.mulVec (fun k : Fin d => eigU hA k i) =
      ((hA.eigenvalues i : ℂ)) • (fun k : Fin d => eigU hA k i) := by
  let u : Fin d → ℂ := fun k => eigU hA k i
  have hunit : dotProduct (star u) u = 1 := by
    have hU := eigU_conjTranspose_mul hA
    have hii := congrFun (congrFun hU i) i
    simpa [u, Matrix.mul_apply, Matrix.conjTranspose_apply, dotProduct, Pi.star_apply,
      Matrix.one_apply_eq] using hii
  refine ⟨hunit, ?_⟩
  have hU_u : (eigU hA)ᴴ.mulVec u = Pi.single i (1 : ℂ) := by
    ext j
    have hU := eigU_conjTranspose_mul hA
    have hji := congrFun (congrFun hU j) i
    simpa [u, Matrix.mulVec, Matrix.mul_apply, Matrix.conjTranspose_apply, dotProduct,
      Matrix.one_apply, Pi.single_apply, eq_comm] using hji
  have hD_u : (Matrix.diagonal (fun j => (hA.eigenvalues j : ℂ))).mulVec (Pi.single i (1 : ℂ)) =
      (hA.eigenvalues i : ℂ) • Pi.single i (1 : ℂ) := by
    ext j; by_cases hji : j = i
    · subst hji; simp [Matrix.mulVec_diagonal]
    · simp [Matrix.mulVec_diagonal, Pi.single_eq_of_ne hji]
  have hUe : (eigU hA).mulVec (Pi.single i (1 : ℂ)) = u := by
    ext k
    simp only [u, Matrix.mulVec, dotProduct, Pi.single_apply, mul_ite, mul_one, mul_zero,
      Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
  have hspec := spectral_decomp hA
  calc
    A.mulVec u
        = (eigU hA * Matrix.diagonal (fun j => (hA.eigenvalues j : ℂ)) * (eigU hA)ᴴ).mulVec u := by
          rw [← hspec]
    _ = (eigU hA).mulVec ((Matrix.diagonal (fun j => (hA.eigenvalues j : ℂ))).mulVec
          ((eigU hA)ᴴ.mulVec u)) := by
          rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
    _ = (eigU hA).mulVec ((hA.eigenvalues i : ℂ) • Pi.single i (1 : ℂ)) := by
          rw [hU_u, hD_u]
    _ = (hA.eigenvalues i : ℂ) • (eigU hA).mulVec (Pi.single i (1 : ℂ)) := by
          rw [Matrix.mulVec_smul]
    _ = (hA.eigenvalues i : ℂ) • u := by rw [hUe]

/-- **Exact Sharp Additive Obstruction for ALL `1 ≤ d ≤ M` (`δ_F + δ_B ≥ 1`)**:
For ANY finite-dimensional `M`-outcome CP instrument on `ℂ^d` with `1 ≤ d ≤ M`, all nonzero effects
summing to `1_d`, and not a sharp rank-1 PVM (`¬ ∀ x, E_x² = E_x`; automatic whenever `d < M`):
there MUST exist an effect with operator norm `μ < 1`, and therefore
**`1 ≤ δ_F + δ_B`** unconditionally!
This resolves the exact sharpness boundary for `d = M` (saturated by `δ_F = λ, δ_B = 1 - λ`)
and strictly strengthens both `1 ≤ M δ_F + δ_B` and the quadratic `d = M` bound. -/
theorem exact_d_le_M_additive_collapse {d M r : ℕ} (hd : 1 ≤ d) (hdM : d ≤ M)
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    {δ_F δ_B : ℝ}
    (hSum : (∑ z : Fin M, branchEffect (K z)) = 1)
    (hNonzero : ∀ x : Fin M, ∃ v : Fin d → ℂ,
      0 < (dotProduct (star v) ((branchEffect (K x)).mulVec v)).re)
    (hNotPVM : ¬ ∀ x : Fin M, branchEffect (K x) * branchEffect (K x) = branchEffect (K x))
    (hFwd : ∀ x : Fin M, MatLE (cpDual (K x) (1 - branchEffect (K x))) ((δ_F : ℂ) • branchEffect (K x)))
    (hBwd : ∀ x : Fin M, MatLE (∑ y ∈ Finset.univ.erase x, cpDual (K y) (branchEffect (K x)))
      ((δ_B : ℂ) • branchEffect (K x))) :
    1 ≤ δ_F + δ_B := by
  have hNonempty : (Finset.univ : Finset (Fin d)).Nonempty := ⟨⟨0, by omega⟩, Finset.mem_univ _⟩
  have hH : ∀ x : Fin M, (branchEffect (K x)).IsHermitian := fun x => branchEffect_isHermitian (K x)
  have hLe1 : ∀ x : Fin M, MatLE (branchEffect (K x)) 1 := fun x => branchEffect_le_one_of_sum K hSum x
  have hEigLe1 : ∀ x : Fin M, ∀ i : Fin d, (hH x).eigenvalues i ≤ 1 := fun x i =>
    eigenvalues_le_one_of_matLE_one (hH x) (hLe1 x) i
  have hColUnit : ∀ (x : Fin M) (i : Fin d),
      dotProduct (star (fun k : Fin d => eigU (hH x) k i)) (fun k : Fin d => eigU (hH x) k i) = 1 :=
    fun x i => (herm_col_unit_and_eig (hH x) i).1
  have hColEig : ∀ (x : Fin M) (i : Fin d),
      (branchEffect (K x)).mulVec (fun k : Fin d => eigU (hH x) k i) =
        ((hH x).eigenvalues i : ℂ) • (fun k : Fin d => eigU (hH x) k i) :=
    fun x i => (herm_col_unit_and_eig (hH x) i).2
  -- Case split: does there exist an effect with all eigenvalues < 1?
  by_cases hSub : ∃ x₁ : Fin M, ∀ i : Fin d, (hH x₁).eigenvalues i < 1
  · rcases hSub with ⟨x₁, hx₁_lt1⟩
    rcases Finset.exists_max_image (Finset.univ : Finset (Fin d)) (hH x₁).eigenvalues
      hNonempty with ⟨i₁, _, hi₁_max⟩
    set μ : ℝ := (hH x₁).eigenvalues i₁
    have hμ1 : μ < 1 := hx₁_lt1 i₁
    have hUB : MatLE (branchEffect (K x₁)) ((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) :=
      matLE_smul_one_of_eig_le (hH x₁) (fun i => hi₁_max i (Finset.mem_univ i))
    have hμ0 : 0 < μ := by
      rcases hNonzero x₁ with ⟨v, hv_pos⟩
      have hq := (matLE_iff_quad _ _).mp hUB v
      have hqr : (dotProduct (star v) (((μ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)).mulVec v)).re =
          μ * (dotProduct (star v) v).re := by
        rw [Matrix.smul_mulVec, Matrix.one_mulVec, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul]
      have hv_nn : 0 ≤ (dotProduct (star v) v).re := by
        simp only [dotProduct, Complex.re_sum, Pi.star_apply]
        refine Finset.sum_nonneg fun k _ => ?_
        rw [Complex.star_def, Complex.conj_mul']; norm_cast; positivity
      by_contra hle
      have hμ_le0 : μ ≤ 0 := le_of_not_gt hle
      have hprod_le0 : μ * (dotProduct (star v) v).re ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hμ_le0 hv_nn
      linarith
    let u : Fin d → ℂ := fun k => eigU (hH x₁) k i₁
    have hu_norm : (dotProduct (star u) u).re = 1 := by
      rw [hColUnit x₁ i₁]; simp
    have hu_eig : (dotProduct (star u) ((branchEffect (K x₁)).mulVec u)).re = μ := by
      rw [hColEig x₁ i₁, dotProduct_smul, smul_eq_mul, Complex.re_ofReal_mul, hu_norm, mul_one]
    exact (norm_subunit_effect_obstruction K x₁ hμ0 hμ1 hSum hUB u hu_norm hu_eig
      (hFwd x₁) (fun y _ => hBwd y)).2.2
  · -- Contradiction: if EVERY E_x has an eigenvalue = 1, the eigenvectors form M orthonormal vectors in ℂ^d,
    -- forcing d = M and E_x * E_x = E_x for all x!
    exfalso
    have hAllOne : ∀ x : Fin M, ∃ i : Fin d, (hH x).eigenvalues i = 1 := by
      intro x
      by_contra hnone
      apply hSub
      refine ⟨x, fun i => ?_⟩
      have hne : (hH x).eigenvalues i ≠ 1 := fun h => hnone ⟨i, h⟩
      exact lt_of_le_of_ne (hEigLe1 x i) hne
    choose iOf hiOf using hAllOne
    let v : Fin M → Fin d → ℂ := fun x k => eigU (hH x) k (iOf x)
    have hv_unit : ∀ x : Fin M, dotProduct (star (v x)) (v x) = 1 := fun x => hColUnit x (iOf x)
    have hv_fix : ∀ x : Fin M, (branchEffect (K x)).mulVec (v x) = v x := fun x => by
      have h := hColEig x (iOf x)
      rw [hiOf x] at h
      simpa [v] using h
    -- For y ≠ x, E_y (v x) = 0
    have hv_ker : ∀ x y : Fin M, y ≠ x → (branchEffect (K y)).mulVec (v x) = 0 := by
      intro x y hyx
      have hquad0 : (dotProduct (star (v x)) ((branchEffect (K y)).mulVec (v x))).re = 0 := by
        have hge : 0 ≤ (dotProduct (star (v x)) ((branchEffect (K y)).mulVec (v x))).re :=
          branchEffect_matPSD (K y) (v x)
        have hy_mem : y ∈ Finset.univ.erase x := Finset.mem_erase.mpr ⟨hyx, Finset.mem_univ y⟩
        have hle_sum : (dotProduct (star (v x)) ((branchEffect (K y)).mulVec (v x))).re ≤
            (dotProduct (star (v x)) ((1 - branchEffect (K x)).mulVec (v x))).re := by
          rw [one_sub_branchEffect_eq_sum_erase K hSum x, Matrix.sum_mulVec, dotProduct_sum,
            Complex.re_sum]
          exact Finset.single_le_sum (f := fun z => (dotProduct (star (v x)) ((branchEffect (K z)).mulVec (v x))).re)
            (fun z _ => branchEffect_matPSD (K z) (v x)) hy_mem
        have h1mE : (dotProduct (star (v x)) ((1 - branchEffect (K x)).mulVec (v x))).re = 0 := by
          rw [Matrix.sub_mulVec, Matrix.one_mulVec, hv_fix x, sub_self, dotProduct_zero, Complex.zero_re]
        linarith
      -- Rewrite quad form as ∑ γ, ∑ k, ‖(K y γ).mulVec (v x) k‖² = 0
      have hsum_norm : (∑ γ : Fin r, ∑ k : Fin d, ‖(K y γ).mulVec (v x) k‖ ^ 2) = 0 := by
        have hterm : ∀ γ : Fin r,
            (dotProduct (star (v x)) (((K y γ)ᴴ * K y γ).mulVec (v x))).re =
              ∑ k : Fin d, ‖(K y γ).mulVec (v x) k‖ ^ 2 := by
          intro γ
          have hst : star (v x) ᵥ* (K y γ)ᴴ = star ((K y γ).mulVec (v x)) := by
            ext k
            simp only [Matrix.vecMul, Matrix.mulVec, dotProduct, Pi.star_apply,
              Matrix.conjTranspose_apply, star_sum, star_mul']
            refine Finset.sum_congr rfl fun j _ => by ring
          rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, hst]
          simp only [dotProduct, Complex.re_sum, Pi.star_apply]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Complex.star_def, Complex.conj_mul']; norm_cast
        have hE_sum : (dotProduct (star (v x)) ((branchEffect (K y)).mulVec (v x))).re =
            ∑ γ : Fin r, ∑ k : Fin d, ‖(K y γ).mulVec (v x) k‖ ^ 2 := by
          unfold branchEffect cpDual
          simp only [Matrix.mul_one]
          rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
          exact Finset.sum_congr rfl fun γ _ => hterm γ
        linarith
      have hK0 : ∀ γ : Fin r, (K y γ).mulVec (v x) = 0 := by
        intro γ
        have hγ0 : ∑ k : Fin d, ‖(K y γ).mulVec (v x) k‖ ^ 2 = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg (fun γ' _ => Finset.sum_nonneg fun k _ => sq_nonneg _)).mp
            hsum_norm γ (Finset.mem_univ γ)
        ext k
        have hk0 : ‖(K y γ).mulVec (v x) k‖ ^ 2 = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg (fun k' _ => sq_nonneg _)).mp hγ0 k (Finset.mem_univ k)
        exact norm_eq_zero.mp (sq_eq_zero_iff.mp hk0)
      unfold branchEffect cpDual
      simp only [Matrix.mul_one]
      rw [Matrix.sum_mulVec]
      exact Finset.sum_eq_zero fun γ _ => by rw [← Matrix.mulVec_mulVec, hK0 γ, Matrix.mulVec_zero]
    -- Orthogonality: ⟨v x, v y⟩ = δ_{xy}
    have hv_orth : ∀ x y : Fin M, dotProduct (star (v x)) (v y) = if x = y then 1 else 0 := by
      intro x y
      by_cases hxy : x = y
      · subst hxy; simp [hv_unit x]
      · simp only [hxy, ↓reduceIte]
        have hst : star (v x) ᵥ* branchEffect (K y) = star ((branchEffect (K y)).mulVec (v x)) := by
          ext k
          have hji : ∀ j, branchEffect (K y) j k = star (branchEffect (K y) k j) := fun j => by
            have := congrFun (congrFun (hH y).eq j) k
            simpa [Matrix.conjTranspose_apply] using this.symm
          simp only [Matrix.vecMul, Matrix.mulVec, dotProduct, Pi.star_apply, star_sum, star_mul']
          refine Finset.sum_congr rfl fun j _ => by rw [hji j]; ring
        calc
          dotProduct (star (v x)) (v y)
              = dotProduct (star (v x)) ((branchEffect (K y)).mulVec (v y)) := by rw [hv_fix y]
          _ = dotProduct (star (v x) ᵥ* branchEffect (K y)) (v y) := Matrix.dotProduct_mulVec _ _ _
          _ = dotProduct (star ((branchEffect (K y)).mulVec (v x))) (v y) := by rw [hst]
          _ = 0 := by rw [hv_ker x y (Ne.symm hxy), star_zero, zero_dotProduct]
    -- Build d × M isometric matrix W with columns v x: Wᴴ W = 1_M
    let W : Matrix (Fin d) (Fin M) ℂ := Matrix.of fun k x => v x k
    have hWhW : Wᴴ * W = (1 : Matrix (Fin M) (Fin M) ℂ) := by
      ext x y
      have h1 : (Wᴴ * W) x y = dotProduct (star (v x)) (v y) := by
        simp [W, Matrix.mul_apply, Matrix.conjTranspose_apply, dotProduct, Pi.star_apply]
      rw [h1, hv_orth x y, Matrix.one_apply]
    -- Projector P = W Wᴴ satisfies (1 - P)ᴴ (1 - P) = 1 - P and frobSq (1 - P) = d - M ≤ 0
    let P : Matrix (Fin d) (Fin d) ℂ := W * Wᴴ
    have hPh : Pᴴ = P := by simp [P, Matrix.conjTranspose_mul]
    have hPid : P * P = P := by
      calc
        P * P = W * (Wᴴ * W) * Wᴴ := by simp [P, Matrix.mul_assoc]
        _ = W * Wᴴ := by rw [hWhW, Matrix.mul_one]
    have h1mP_sq : (1 - P)ᴴ * (1 - P) = 1 - P := by
      rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh]
      calc
        (1 - P) * (1 - P) = 1 - P - P + P * P := by noncomm_ring
        _ = 1 - P := by rw [hPid]; abel
    have htr_P : (P.trace).re = (M : ℝ) := by
      have h1 : P.trace = (Wᴴ * W).trace := Matrix.trace_mul_comm W Wᴴ
      rw [h1, hWhW, Matrix.trace_one, Fintype.card_fin]
      simp
    have hfrob0 : frobSq (1 - P) = 0 := by
      have h1 : frobSq (1 - P) = (((1 - P)ᴴ * (1 - P)).trace).re :=
        (trace_conjTranspose_mul_re_eq_frobSq (1 - P)).symm
      rw [h1mP_sq, Matrix.trace_sub, Matrix.trace_one, Fintype.card_fin, Complex.sub_re,
        Complex.natCast_re, htr_P] at h1
      have hnn : 0 ≤ frobSq (1 - P) := frobSq_nonneg (1 - P)
      have hdM_real : (d : ℝ) ≤ (M : ℝ) := by exact_mod_cast hdM
      linarith
    have hWWh : W * Wᴴ = (1 : Matrix (Fin d) (Fin d) ℂ) := by
      have hzero : 1 - P = 0 := by
        ext i j
        have hi : ∑ j' : Fin d, ‖(1 - P) i j'‖ ^ 2 = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _)).mp
            hfrob0 i (Finset.mem_univ i)
        have hij : ‖(1 - P) i j‖ ^ 2 = 0 :=
          (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => sq_nonneg _)).mp hi j (Finset.mem_univ j)
        exact norm_eq_zero.mp (sq_eq_zero_iff.mp hij)
      exact (sub_eq_zero.mp hzero).symm
    -- Now every E_x = W D_x Wᴴ is a projector, contradicting hNotPVM!
    apply hNotPVM
    intro x
    let Dx : Matrix (Fin M) (Fin M) ℂ := Matrix.diagonal fun y => if y = x then (1 : ℂ) else 0
    have hEW : branchEffect (K x) * W = W * Dx := by
      ext k y
      have hl : (branchEffect (K x) * W) k y = ((branchEffect (K x)).mulVec (v y)) k := by
        simp [W, Matrix.mul_apply, Matrix.mulVec, dotProduct]
      have hr : (W * Dx) k y = if y = x then v x k else 0 := by
        simp [W, Dx, Matrix.mul_diagonal]
        split_ifs with hyx
        · subst hyx; ring
        · ring
      rw [hl, hr]
      by_cases hyx : y = x
      · subst hyx; simp only [↓reduceIte, hv_fix y]
      · simp only [hyx, ↓reduceIte, hv_ker y x (Ne.symm hyx)]; rfl
    have hE_eq : branchEffect (K x) = W * Dx * Wᴴ := by
      calc
        branchEffect (K x) = branchEffect (K x) * (W * Wᴴ) := by rw [hWWh, Matrix.mul_one]
        _ = (branchEffect (K x) * W) * Wᴴ := by rw [Matrix.mul_assoc]
        _ = W * Dx * Wᴴ := by rw [hEW]
    have hDx_sq : Dx * Dx = Dx := by
      ext a b; by_cases hab : a = b
      · subst hab; by_cases hax : a = x <;> simp [Dx, hax]
      · simp [Dx, hab]
    calc
      branchEffect (K x) * branchEffect (K x)
          = (W * Dx * Wᴴ) * (W * Dx * Wᴴ) := by rw [hE_eq]
      _ = W * Dx * (Wᴴ * W) * Dx * Wᴴ := by simp only [Matrix.mul_assoc]
      _ = W * (Dx * Dx) * Wᴴ := by rw [hWhW, Matrix.mul_one]; simp only [Matrix.mul_assoc]
      _ = branchEffect (K x) := by rw [hDx_sq, ← hE_eq]

end OSTQD_SUSY_RCPL
