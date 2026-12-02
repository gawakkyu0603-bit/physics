import OSTQD_SUSY_RCPL.SpectralTraceNorm

/-!
# OSTQD_SUSY_RCPL.ForwardRelativeCPL

Formalization of Paper 6 Theorem 3 (Forward Relative `ε`-CPL Structural Dichotomy:
Uniform Normalized Localization in Literal Schatten-1 Trace Norm on the Constructed
Spectral Indicator Projector `spectralIndicator hE τ`, Sharp `d < M` Dimension Lower Bound,
Weight-Independent Rank-1 Replacer Floor, and Explicit `ℂ³` Cross-Branch Flooding No-Go):

- CP branch action `cpApply K ρ = ∑ α, K α * ρ * (K α)ᴴ`, Heisenberg dual
  `cpDual K A = ∑ α, (K α)ᴴ * A * K α`, POVM effect `branchEffect K = cpDual K 1`,
  and exact duality / monotonicity;
- **Uniform Normalized Forward Localization Theorem (Literal `hermTraceNorm` on `spectralIndicator`)**:
  under `cpDual K_x (1 - E_x) ≤ δ_F • E_x`, for EVERY PSD input `ρ = R * Rᴴ` with `p_x = Re Tr(E_x ρ) > 0`
  (even as `p_x → 0`!) and every `0 ≤ τ < 1`, the normalized post-measurement state `σ̂_x = p_x⁻¹ • I_x(ρ)`
  and the constructed spectral projector `P_τ = spectralIndicator hE τ` obey:
  `hermTraceNorm (σ̂_x - P_τ * σ̂_x * P_τ) ≤ 2 √(δ_F / (1 - τ))`;
- **Forward Relative-CPL Eigenvalue & `d < M` Dimension Lower Bound**:
  every nonzero branch obeys `∃ i, 1 - δ_F ≤ (hE x).eigenvalues i`, so any `M`-outcome
  instrument on `ℂ^d` obeys `1 - d / M ≤ δ_F` (saturated at `1/3` by the trine POVM `d=2, M=3`);
- **Weight-Independent Rank-1 Replacer Floor**:
  any `M`-outcome rank-1 replacer into a common pure state `|ψ⟩⟨ψ|` obeys `1 - 1 / M ≤ δ_F`
  independently of branch weights;
- **Explicit `ℂ³` Cross-Branch Flooding Counterexample** (for all `ε ∈ (0, 1/2)`):
  satisfies exact all-input forward relative `ε`-CPL (`δ_F ≤ ε`), yet on rare input `|2⟩⟨2|`
  drives unnormalized relative error to `2 / ε` and literal normalized Schatten-1 trace distance
  to `4 / (2 + ε) → 2`!
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_SUSY_RCPL

/-- Kraus-representation CP branch `I(ρ) = ∑ α, K α * ρ * (K α)ᴴ`. -/
def cpApply {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ α : Fin r, K α * ρ * (K α)ᴴ

/-- Heisenberg dual CP map `I†(A) = ∑ α, (K α)ᴴ * A * K α`. -/
def cpDual {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (A : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ α : Fin r, (K α)ᴴ * A * K α

/-- POVM effect `E = I†(1) = ∑ α, (K α)ᴴ * K α`. -/
def branchEffect {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ) :
    Matrix (Fin d) (Fin d) ℂ :=
  cpDual K 1

/-- Proof-irrelevant congruence for `hermTraceNorm` (zero unfolding!). -/
theorem hermTraceNorm_congr {d : ℕ} {A B : Matrix (Fin d) (Fin d) ℂ}
    (h : A = B) (hA : A.IsHermitian) (hB : B.IsHermitian) :
    hermTraceNorm hA = hermTraceNorm hB := by
  subst h; rfl

theorem branchEffect_isHermitian {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ) :
    (branchEffect K).IsHermitian := by
  unfold Matrix.IsHermitian branchEffect cpDual
  rw [Matrix.conjTranspose_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  simp [Matrix.conjTranspose_mul]

theorem branchEffect_matPSD {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ) :
    MatPSD (branchEffect K) := by
  intro v
  unfold branchEffect cpDual
  rw [Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
  refine Finset.sum_nonneg fun α _ => ?_
  have h1 : dotProduct (star v) (((K α)ᴴ * 1 * K α).mulVec v) =
      dotProduct (star ((K α).mulVec v)) ((K α).mulVec v) := by
    rw [Matrix.mul_one, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
    congr 1
    ext i
    simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
  rw [h1]
  simp only [dotProduct, Complex.re_sum, Pi.star_apply]
  refine Finset.sum_nonneg fun i _ => ?_
  rw [Complex.star_def, Complex.conj_mul']
  exact_mod_cast sq_nonneg ‖((K α).mulVec v) i‖

theorem trace_cpApply_eq_trace_cpDual {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ) (ρ A : Matrix (Fin d) (Fin d) ℂ) :
    (cpApply K ρ * A).trace = (ρ * cpDual K A).trace := by
  unfold cpApply cpDual
  rw [Matrix.sum_mul, Matrix.mul_sum, Matrix.trace_sum, Matrix.trace_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  calc
    (K α * ρ * (K α)ᴴ * A).trace = ((K α)ᴴ * A * (K α * ρ)).trace := by
      rw [Matrix.mul_assoc (K α * ρ) (K α)ᴴ A, Matrix.trace_mul_comm]
    _ = ((K α)ᴴ * A * K α * ρ).trace := by simp only [Matrix.mul_assoc]
    _ = (ρ * ((K α)ᴴ * A * K α)).trace := Matrix.trace_mul_comm _ _

theorem cpApply_trace_re_eq_sum_frobSq {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ) (R : Matrix (Fin d) (Fin d) ℂ) :
    ((cpApply K (R * Rᴴ)).trace).re = ∑ α : Fin r, frobSq (K α * R) := by
  unfold cpApply
  rw [Matrix.trace_sum, Complex.re_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  have h : K α * (R * Rᴴ) * (K α)ᴴ = (K α * R) * (K α * R)ᴴ := by
    rw [Matrix.conjTranspose_mul]; simp only [Matrix.mul_assoc]
  rw [h, trace_mul_conjTranspose_re_eq_frobSq]

theorem cpApply_psd_mul_re_eq_sum_frobSq {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ) (R P : Matrix (Fin d) (Fin d) ℂ)
    (hPh : P.IsHermitian) (hPid : P * P = P) :
    ((cpApply K (R * Rᴴ) * P).trace).re = ∑ α : Fin r, frobSq (P * (K α * R)) := by
  unfold cpApply
  rw [Matrix.sum_mul, Matrix.trace_sum, Complex.re_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  have h1 : (K α * (R * Rᴴ) * (K α)ᴴ * P).trace = ((P * (K α * R)) * (P * (K α * R))ᴴ).trace := by
    have hP2 : P = Pᴴ * P := by rw [hPh.eq, hPid]
    calc
      (K α * (R * Rᴴ) * (K α)ᴴ * P).trace
          = ((K α * R) * (K α * R)ᴴ * (Pᴴ * P)).trace := by
              rw [Matrix.conjTranspose_mul, ← hP2]; simp only [Matrix.mul_assoc]
      _ = (P * ((K α * R) * (K α * R)ᴴ * Pᴴ)).trace := by
              rw [← Matrix.mul_assoc ((K α * R) * (K α * R)ᴴ) Pᴴ P, Matrix.trace_mul_comm]
      _ = ((P * (K α * R)) * (P * (K α * R))ᴴ).trace := by
              rw [Matrix.conjTranspose_mul P (K α * R), Matrix.conjTranspose_mul (K α) R]
              simp only [Matrix.mul_assoc]
  rw [h1, trace_mul_conjTranspose_re_eq_frobSq]

/-- Loewner inequality `MatLE A B` implies `Re Tr(A * (R Rᴴ)) ≤ Re Tr(B * (R Rᴴ))` for any PSD state `R Rᴴ`. -/
theorem trace_mul_psd_le_of_matLE {d : ℕ} {A B : Matrix (Fin d) (Fin d) ℂ}
    (hLE : MatLE A B) (R : Matrix (Fin d) (Fin d) ℂ) :
    ((R * Rᴴ * A).trace).re ≤ ((R * Rᴴ * B).trace).re := by
  have hsub : ((R * Rᴴ * (B - A)).trace).re = ∑ j : Fin d,
      (dotProduct (star (fun i => R i j)) ((B - A).mulVec (fun i => R i j))).re := by
    have hcyc : (R * Rᴴ * (B - A)).trace = (Rᴴ * (B - A) * R).trace := by
      rw [Matrix.mul_assoc R Rᴴ (B - A), Matrix.trace_mul_comm]
    rw [hcyc]
    simp only [Matrix.trace, Matrix.diag, Complex.re_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    congr 1
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, dotProduct, Matrix.mulVec,
      Pi.star_apply, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => by ring
  have hnonneg : 0 ≤ ((R * Rᴴ * (B - A)).trace).re := by
    rw [hsub]
    exact Finset.sum_nonneg fun j _ => hLE (fun i => R i j)
  have hlin : ((R * Rᴴ * (B - A)).trace).re =
      ((R * Rᴴ * B).trace).re - ((R * Rᴴ * A).trace).re := by
    rw [Matrix.mul_sub, Matrix.trace_sub, Complex.sub_re]
  linarith

/-- CP Heisenberg dual preserves Loewner order `MatLE A B → MatLE (cpDual K A) (cpDual K B)`. -/
theorem cpDual_mono {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    {A B : Matrix (Fin d) (Fin d) ℂ} (hLE : MatLE A B) :
    MatLE (cpDual K A) (cpDual K B) := by
  intro v
  unfold cpDual
  rw [← Finset.sum_sub_distrib, Matrix.sum_mulVec, dotProduct_sum, Complex.re_sum]
  refine Finset.sum_nonneg fun α _ => ?_
  have h1 : (K α)ᴴ * B * K α - (K α)ᴴ * A * K α = (K α)ᴴ * (B - A) * K α := by noncomm_ring
  rw [h1, Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
    Matrix.dotProduct_mulVec]
  have hstar : star v ᵥ* (K α)ᴴ = star ((K α).mulVec v) := by
    ext i
    simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
  rw [hstar]
  exact hLE ((K α).mulVec v)

/-- Complementary orthogonal projector `(1 - P)` is Hermitian and idempotent. -/
theorem one_sub_proj_isHermitian {d : ℕ} {P : Matrix (Fin d) (Fin d) ℂ}
    (hPh : P.IsHermitian) : (1 - P).IsHermitian := by
  unfold Matrix.IsHermitian
  rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh.eq]

theorem one_sub_proj_idempotent {d : ℕ} {P : Matrix (Fin d) (Fin d) ℂ}
    (hPid : P * P = P) : (1 - P) * (1 - P) = 1 - P := by
  calc
    (1 - P) * (1 - P) = 1 - P - P + P * P := by noncomm_ring
    _ = 1 - P := by rw [hPid]; abel

/-- Abstract normalized gentle-measurement bound for ANY orthogonal projector `P` obeying
`(1 - τ) • (1 - P) ≤ 1 - E` under forward relative `δ_F`-CPL. -/
theorem forward_relative_cpl_proj_localization {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (R P : Matrix (Fin d) (Fin d) ℂ)
    (hPh : P.IsHermitian) (hPid : P * P = P)
    {δ_F τ : ℝ} (hτ1 : τ < 1)
    (hcomp : MatLE (((1 - τ : ℝ) : ℂ) • (1 - P)) (1 - branchEffect K))
    (hFwd : MatLE (cpDual K (1 - branchEffect K)) ((δ_F : ℂ) • branchEffect K))
    (hp_pos : 0 < ((cpApply K (R * Rᴴ)).trace).re)
    (hDiffHerm : (((((cpApply K (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ) -
      P * (((((cpApply K (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ)) * P).IsHermitian) :
    hermTraceNorm hDiffHerm ≤ 2 * Real.sqrt (δ_F / (1 - τ)) := by
  have h1Ph : (1 - P).IsHermitian := one_sub_proj_isHermitian hPh
  have h1Pid : (1 - P) * (1 - P) = 1 - P := one_sub_proj_idempotent hPid
  -- Step 1: (1 - τ) • (1 - P) ≤ 1 - E  =>  (1 - τ) * Tr(σ (1 - P)) ≤ δ_F * p
  have hdual_le : MatLE (cpDual K (((1 - τ : ℝ) : ℂ) • (1 - P))) ((δ_F : ℂ) • branchEffect K) :=
    matLE_trans (cpDual_mono K hcomp) hFwd
  have htr_le := trace_mul_psd_le_of_matLE hdual_le R
  have hlhs_tr : ((R * Rᴴ * cpDual K (((1 - τ : ℝ) : ℂ) • (1 - P))).trace).re =
      (1 - τ) * ∑ α : Fin r, frobSq ((1 - P) * (K α * R)) := by
    rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul,
      Complex.re_ofReal_mul, cpApply_psd_mul_re_eq_sum_frobSq K R (1 - P) h1Ph h1Pid]
  have hpeq : ((R * Rᴴ * branchEffect K).trace).re = ((cpApply K (R * Rᴴ)).trace).re := by
    have := trace_cpApply_eq_trace_cpDual K (R * Rᴴ) 1
    simp only [Matrix.mul_one] at this
    exact congrArg Complex.re this.symm
  have hrhs_tr : ((R * Rᴴ * ((δ_F : ℂ) • branchEffect K)).trace).re =
      δ_F * ((cpApply K (R * Rᴴ)).trace).re := by
    rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul, hpeq]
  rw [hlhs_tr, hrhs_tr] at htr_le
  have h1mτ : 0 < 1 - τ := by linarith
  have hleak : (∑ α : Fin r, frobSq ((1 - P) * (K α * R))) ≤
      (δ_F / (1 - τ)) * ((cpApply K (R * Rᴴ)).trace).re := by
    rw [div_mul_eq_mul_div, le_div_iff₀ h1mτ]
    linarith
  -- Step 2: Apply multi_kraus_gentle_measurement_traceNorm to scaled R_hat = (1/√p) • R!
  let p : ℝ := ((cpApply K (R * Rᴴ)).trace).re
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
  have hcp_smul : cpApply K (((p⁻¹ : ℝ) : ℂ) • (R * Rᴴ)) = ((p⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ) := by
    unfold cpApply
    rw [Finset.smul_sum]
    refine Finset.sum_congr rfl fun α _ => by rw [Matrix.mul_smul, Matrix.smul_mul]
  have hsig_eq : (∑ α : Fin r, (K α * R_hat) * (K α * R_hat)ᴴ) =
      ((p⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ) := by
    have h1 : (∑ α : Fin r, (K α * R_hat) * (K α * R_hat)ᴴ) = cpApply K (R_hat * R_hatᴴ) := by
      unfold cpApply
      refine Finset.sum_congr rfl fun α _ => ?_
      rw [Matrix.conjTranspose_mul]; simp only [Matrix.mul_assoc]
    rw [h1, hRhat, hcp_smul]
  have hmat_eq : ((((p⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ)) -
      P * (((p⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ)) * P) =
      ((∑ α : Fin r, (K α * R_hat) * (K α * R_hat)ᴴ) -
        P * (∑ α : Fin r, (K α * R_hat) * (K α * R_hat)ᴴ) * P) := by
    rw [hsig_eq]
  have hDiff_hat : ((∑ α : Fin r, (K α * R_hat) * (K α * R_hat)ᴴ) -
      P * (∑ α : Fin r, (K α * R_hat) * (K α * R_hat)ᴴ) * P).IsHermitian := by
    rw [← hmat_eq]
    exact hDiffHerm
  have hgml := multi_kraus_gentle_measurement_traceNorm K R_hat P hPh hPid hDiff_hat
  have hnorm_eq : hermTraceNorm hDiffHerm = hermTraceNorm hDiff_hat :=
    hermTraceNorm_congr hmat_eq hDiffHerm hDiff_hat
  have hsum1 : (∑ α : Fin r, frobSq (K α * R_hat)) = 1 := by
    rw [← cpApply_trace_re_eq_sum_frobSq K R_hat, hRhat, hcp_smul, Matrix.trace_smul,
      smul_eq_mul, Complex.re_ofReal_mul]
    exact inv_mul_cancel₀ hp_pos.ne'
  have hsum2 : (∑ α : Fin r, frobSq ((1 - P) * (K α * R_hat))) =
      p⁻¹ * ∑ α : Fin r, frobSq ((1 - P) * (K α * R)) := by
    rw [← cpApply_psd_mul_re_eq_sum_frobSq K R_hat (1 - P) h1Ph h1Pid, hRhat, hcp_smul,
      Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul,
      cpApply_psd_mul_re_eq_sum_frobSq K R (1 - P) h1Ph h1Pid]
  rw [hnorm_eq]
  refine le_trans hgml ?_
  rw [hsum1, one_mul, hsum2]
  have hle_final : p⁻¹ * ∑ α : Fin r, frobSq ((1 - P) * (K α * R)) ≤ δ_F / (1 - τ) := by
    have h1 := mul_le_mul_of_nonneg_left hleak (inv_nonneg.mpr hp_pos.le)
    have h2 : p⁻¹ * ((δ_F / (1 - τ)) * p) = δ_F / (1 - τ) := by
      rw [mul_left_comm, inv_mul_cancel₀ hp_pos.ne', mul_one]
    linarith
  exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hle_final) (by norm_num)

/-- **Uniform Normalized Forward Localization Theorem (Literal `hermTraceNorm` on Constructed `spectralIndicator`)**:
Under forward relative `δ_F`-CPL (`cpDual K (1 - E) ≤ δ_F • E` where `E = branchEffect K`),
for EVERY PSD input `ρ = R * Rᴴ` with `p = Re Tr(E ρ) > 0` (even as `p → 0`!) and every `0 ≤ τ < 1`,
the normalized post-measurement state `σ̂ = p⁻¹ • cpApply K ρ` and the constructed spectral projector
`P_τ = spectralIndicator hE τ` obey:
`hermTraceNorm (σ̂ - P_τ * σ̂ * P_τ) ≤ 2 * √(δ_F / (1 - τ))`. -/
theorem forward_relative_cpl_uniform_localization {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (R : Matrix (Fin d) (Fin d) ℂ)
    {δ_F τ : ℝ} (_hδ : 0 ≤ δ_F) (_hτ0 : 0 ≤ τ) (hτ1 : τ < 1)
    (hE_le1 : MatLE (branchEffect K) 1)
    (hFwd : MatLE (cpDual K (1 - branchEffect K)) ((δ_F : ℂ) • branchEffect K))
    (hp_pos : 0 < ((cpApply K (R * Rᴴ)).trace).re)
    (hDiffHerm : (((((cpApply K (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ) -
      spectralIndicator (branchEffect_isHermitian K) τ *
        (((((cpApply K (R * Rᴴ)).trace).re⁻¹ : ℝ) : ℂ) • cpApply K (R * Rᴴ)) *
        spectralIndicator (branchEffect_isHermitian K) τ).IsHermitian) :
    hermTraceNorm hDiffHerm ≤ 2 * Real.sqrt (δ_F / (1 - τ)) :=
  forward_relative_cpl_proj_localization K R
    (spectralIndicator (branchEffect_isHermitian K) τ)
    (spectralIndicator_isHermitian (branchEffect_isHermitian K) τ)
    (spectralIndicator_idempotent (branchEffect_isHermitian K) τ)
    hτ1
    (one_sub_spectralIndicator_le (branchEffect_isHermitian K) hE_le1 hτ1.le)
    hFwd hp_pos hDiffHerm

/-- **Forward Relative-CPL Eigenvalue Lower Bound**:
Any nonzero branch (`∃ R, Re Tr(E (R Rᴴ)) > 0`) obeying forward relative `δ_F`-CPL must have
at least one eigenvalue `≥ 1 - δ_F`, hence `Re Tr(E) ≥ 1 - δ_F`. -/
theorem forward_rcpl_trace_ge_one_sub {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    {δ_F : ℝ}
    (hFwd : MatLE (cpDual K (1 - branchEffect K)) ((δ_F : ℂ) • branchEffect K))
    (R : Matrix (Fin d) (Fin d) ℂ)
    (hp_pos : 0 < ((cpApply K (R * Rᴴ)).trace).re) :
    1 - δ_F ≤ ((branchEffect K).trace).re := by
  set E := branchEffect K
  set hE := branchEffect_isHermitian K
  set p := ((cpApply K (R * Rᴴ)).trace).re
  -- Suppose for contradiction all eigenvalues of E are < 1 - δ_F, or directly prove max_eig ≥ 1 - δ_F:
  have htrace_eq : (E.trace).re = ∑ i : Fin d, hE.eigenvalues i := by
    rw [hE.trace_eq_sum_eigenvalues]
    simp [Complex.re_sum]
  have hnonneg : ∀ i : Fin d, 0 ≤ hE.eigenvalues i :=
    eigenvalues_nonneg_of_matPSD hE (branchEffect_matPSD K)
  suffices hex : ∃ i : Fin d, 1 - δ_F ≤ hE.eigenvalues i by
    rcases hex with ⟨i₀, hi₀⟩
    rw [htrace_eq]
    have hle : hE.eigenvalues i₀ ≤ ∑ i : Fin d, hE.eigenvalues i :=
      Finset.single_le_sum (fun i _ => hnonneg i) (Finset.mem_univ i₀)
    linarith
  by_contra hnone
  push Not at hnone
  -- Then 1 - E > δ_F • 1, wait: for every i, hE.eigenvalues i < 1 - δ_F, so ∃ c < 1 - δ_F with E ≤ c • 1
  -- Even simpler: MatLE ((δ_F • 1)) (1 - E) is strict on every vector!
  -- Actually: since ∀ i, hE.eigenvalues i < 1 - δ_F and Fin d is finite & nonempty (since p > 0):
  have hne : Nonempty (Fin d) := by
    by_contra hempty
    have hd0 : d = 0 := by
      cases d with
      | zero => rfl
      | succ k => exact absurd ⟨⟨0, Nat.zero_lt_succ k⟩⟩ hempty
    subst hd0
    simp [p, Matrix.trace] at hp_pos
  have : Nonempty (Fin d) := hne
  obtain ⟨i_max, _, hmax⟩ := Finset.exists_max_image Finset.univ hE.eigenvalues Finset.univ_nonempty
  set M_eig := hE.eigenvalues i_max
  have hM_lt : M_eig < 1 - δ_F := hnone i_max
  -- E ≤ M_eig • 1  =>  (1 - M_eig) • 1 ≤ 1 - E
  have h1 : MatLE (((1 - M_eig : ℝ) : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) (1 - E) := by
    set U := eigU hE
    set f : Fin d → ℝ := fun _ => 1 - M_eig
    set g : Fin d → ℝ := fun i => 1 - hE.eigenvalues i
    have hI : (1 : Matrix (Fin d) (Fin d) ℂ) =
        U * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * Uᴴ := by
      rw [Matrix.diagonal_one, Matrix.mul_one, eigU_mul_conjTranspose]
    have hlhs : (((1 - M_eig : ℝ) : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) =
        U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ := by
      calc
        (((1 - M_eig : ℝ) : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ))
            = (((1 - M_eig : ℝ) : ℂ) • (U * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * Uᴴ)) := by
                rw [← hI]
        _ = U * (((1 - M_eig : ℝ) : ℂ) • Matrix.diagonal (fun _ : Fin d => (1 : ℂ))) * Uᴴ := by
                rw [← Matrix.smul_mul, ← Matrix.mul_smul]
        _ = U * Matrix.diagonal (fun i => (f i : ℂ)) * Uᴴ := by
                congr 2; ext i j; by_cases hij : i = j <;> simp [f, Matrix.diagonal, hij]
    have hrhs : (1 : Matrix (Fin d) (Fin d) ℂ) - E =
        U * Matrix.diagonal (fun i => (g i : ℂ)) * Uᴴ := by
      calc
        (1 : Matrix (Fin d) (Fin d) ℂ) - E
            = U * Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) * Uᴴ -
                U * Matrix.diagonal (fun i => (hE.eigenvalues i : ℂ)) * Uᴴ := by
                rw [← hI, ← spectral_decomp hE]
        _ = U * (Matrix.diagonal (fun _ : Fin d => (1 : ℂ)) -
              Matrix.diagonal (fun i => (hE.eigenvalues i : ℂ))) * Uᴴ := by
                rw [← Matrix.sub_mul, ← Matrix.mul_sub]
        _ = U * Matrix.diagonal (fun i => (g i : ℂ)) * Uᴴ := by
                congr 2; ext i j; by_cases hij : i = j <;> simp [g, Matrix.diagonal, hij]
    rw [hlhs, hrhs]
    exact matLE_conj_diagonal U f g fun i => by
      simp only [f, g]; linarith [hmax i (Finset.mem_univ i)]
  have h2 := matLE_trans (cpDual_mono K h1) hFwd
  have htr := trace_mul_psd_le_of_matLE h2 R
  have hl : ((R * Rᴴ * cpDual K (((1 - M_eig : ℝ) : ℂ) • 1)).trace).re = (1 - M_eig) * p := by
    rw [← trace_cpApply_eq_trace_cpDual, Matrix.mul_smul, Matrix.mul_one, Matrix.trace_smul,
      smul_eq_mul, Complex.re_ofReal_mul]
  have hr : ((R * Rᴴ * ((δ_F : ℂ) • E)).trace).re = δ_F * p := by
    rw [Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, Complex.re_ofReal_mul]
    have hpeq : ((R * Rᴴ * E).trace).re = p := by
      have := trace_cpApply_eq_trace_cpDual K (R * Rᴴ) 1
      simp only [Matrix.mul_one] at this
      exact congrArg Complex.re this.symm
    rw [hpeq]
  rw [hl, hr] at htr
  nlinarith

/-- **Sharp `d < M` Forward Relative-CPL Dimension Lower Bound**:
Any `M`-outcome CP instrument on `ℂ^d` (`M ≥ 1`) with all nonzero branches obeying
forward relative `δ_F`-CPL satisfies `1 - d / M ≤ δ_F` (saturated at `1/3` by the trine POVM!). -/
theorem forward_rcpl_dimension_lower_bound {d M r : ℕ} (hM : 0 < M)
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    {δ_F : ℝ}
    (hSum : (∑ x : Fin M, branchEffect (K x)) = 1)
    (hFwd : ∀ x : Fin M, MatLE (cpDual (K x) (1 - branchEffect (K x))) ((δ_F : ℂ) • branchEffect (K x)))
    (hNonzero : ∀ x : Fin M, ∃ R : Matrix (Fin d) (Fin d) ℂ, 0 < ((cpApply (K x) (R * Rᴴ)).trace).re) :
    1 - (d : ℝ) / (M : ℝ) ≤ δ_F := by
  have hsum_tr : (∑ x : Fin M, ((branchEffect (K x)).trace).re) = (d : ℝ) := by
    rw [← Complex.re_sum, ← Matrix.trace_sum, hSum, Matrix.trace_one]
    simp
  have hlb : ∑ x : Fin M, (1 - δ_F) ≤ ∑ x : Fin M, ((branchEffect (K x)).trace).re := by
    refine Finset.sum_le_sum fun x _ => ?_
    rcases hNonzero x with ⟨R, hR⟩
    exact forward_rcpl_trace_ge_one_sub (K x) (hFwd x) R hR
  rw [hsum_tr, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hlb
  have hMpos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr hM
  have hdiv : 1 - (d : ℝ) / (M : ℝ) = ((M : ℝ) - (d : ℝ)) / (M : ℝ) := by
    field_simp [hMpos.ne']
  rw [hdiv, div_le_iff₀ hMpos]
  nlinarith

/-- **Weight-Independent Rank-1 Replacer Floor**:
If an `M`-outcome POVM (`∑ E_x = 1`) maps every branch to a common pure state `|ψ⟩⟨ψ|`
(`‖ψ‖ = 1`), then forward relative `δ_F`-CPL forces `1 - 1 / M ≤ δ_F` completely
independent of the branch weights! -/
theorem rank1_replacer_weight_independent_floor {d M : ℕ} (hM : 0 < M)
    (E : Fin M → Matrix (Fin d) (Fin d) ℂ)
    (ψ : Fin d → ℂ)
    (hSum : (∑ x : Fin M, E x) = 1)
    (hNorm : (dotProduct (star ψ) ψ).re = 1)
    {δ_F : ℝ}
    (hRep : ∀ x : Fin M, (dotProduct (star ψ) (((1 : Matrix (Fin d) (Fin d) ℂ) - E x).mulVec ψ)).re ≤ δ_F) :
    1 - 1 / (M : ℝ) ≤ δ_F := by
  have hsum : (∑ x : Fin M, (dotProduct (star ψ) (((1 : Matrix (Fin d) (Fin d) ℂ) - E x).mulVec ψ)).re) =
      (M : ℝ) - 1 := by
    simp only [Matrix.sub_mulVec, Matrix.one_mulVec, dotProduct_sub, Complex.sub_re, hNorm,
      Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
      mul_one]
    have hEsum : (∑ x : Fin M, (dotProduct (star ψ) ((E x).mulVec ψ)).re) = 1 := by
      rw [← Complex.re_sum, ← dotProduct_sum, ← Matrix.sum_mulVec, hSum, Matrix.one_mulVec, hNorm]
    rw [hEsum]
  have hle : (M : ℝ) - 1 ≤ (M : ℝ) * δ_F := by
    calc
      (M : ℝ) - 1 = ∑ x : Fin M,
          (dotProduct (star ψ) (((1 : Matrix (Fin d) (Fin d) ℂ) - E x).mulVec ψ)).re := hsum.symm
      _ ≤ ∑ _x : Fin M, δ_F := Finset.sum_le_sum fun x _ => hRep x
      _ = (M : ℝ) * δ_F := by simp
  have hMpos : (0 : ℝ) < (M : ℝ) := Nat.cast_pos.mpr hM
  have hdiv : 1 - 1 / (M : ℝ) = ((M : ℝ) - 1) / (M : ℝ) := by
    field_simp [hMpos.ne']
  rw [hdiv, div_le_iff₀ hMpos]
  nlinarith

/-- Clean diagonal 3×3 helper avoiding `![...]` `whnf` blowup. -/
private def diag3 (a b c : ℂ) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.diagonal fun i => match i.val with | 0 => a | 1 => b | _ => c

private lemma diag3_isHermitian (d0 d1 d2 : ℝ) : (diag3 d0 d1 d2).IsHermitian := by
  unfold Matrix.IsHermitian diag3
  ext i j; fin_cases i <;> fin_cases j <;> simp

private lemma diag3_matLE {a0 a1 a2 b0 b1 b2 : ℝ} (h0 : a0 ≤ b0) (h1 : a1 ≤ b1) (h2 : a2 ≤ b2) :
    MatLE (diag3 a0 a1 a2) (diag3 b0 b1 b2) := by
  intro v
  have hre : ∀ c : ℝ, ∀ z : ℂ, (star z * ((c : ℂ) * z)).re = c * ‖z‖ ^ 2 := by
    intro c z
    have : star z * ((c : ℂ) * z) = (c : ℂ) * (star z * z) := by ring
    rw [this, Complex.re_ofReal_mul, Complex.star_def, Complex.conj_mul']; norm_cast
  have hsub : diag3 (b0 : ℂ) b1 b2 - diag3 (a0 : ℂ) a1 a2 =
      diag3 ((b0 - a0 : ℝ) : ℂ) ((b1 - a1 : ℝ) : ℂ) ((b2 - a2 : ℝ) : ℂ) := by
    ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]
  rw [hsub]
  simp only [diag3, Matrix.mulVec_diagonal, dotProduct, Pi.star_apply, Fin.sum_univ_three,
    Complex.add_re, Fin.val_zero, Fin.val_one, Fin.val_two]
  rw [hre (b0 - a0) (v 0), hre (b1 - a1) (v 1), hre (b2 - a2) (v 2)]
  nlinarith [sq_nonneg ‖v 0‖, sq_nonneg ‖v 1‖, sq_nonneg ‖v 2‖]

private lemma mul_diag3_mul_apply (A B : Matrix (Fin 3) (Fin 3) ℂ) (d0 d1 d2 : ℂ) (i j : Fin 3) :
    (A * diag3 d0 d1 d2 * B) i j = A i 0 * d0 * B 0 j + A i 1 * d1 * B 1 j + A i 2 * d2 * B 2 j := by
  simp [diag3, Matrix.mul_apply, Matrix.diagonal_apply, Fin.sum_univ_three]

private lemma diag3_hermTraceNorm (d0 d1 d2 : ℝ) :
    hermTraceNorm (diag3_isHermitian d0 d1 d2) = |d0| + |d1| + |d2| := by
  set D := diag3 (d0 : ℂ) d1 d2
  let sgn : ℝ → ℝ := fun x => if 0 ≤ x then 1 else -1
  let U := diag3 (sgn d0 : ℂ) (sgn d1) (sgn d2)
  have hU_unit : Uᴴ * U = 1 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [U, diag3, sgn] <;> split_ifs <;> norm_num
  have hlb : |d0| + |d1| + |d2| ≤ hermTraceNorm (diag3_isHermitian d0 d1 d2) := by
    have h1 := dual_contraction_le_hermTraceNorm (diag3_isHermitian d0 d1 d2)
      (isLeftContraction_of_unitary U hU_unit)
    have htr : (U * D).trace = (((|d0| + |d1| + |d2| : ℝ) : ℂ)) := by
      simp only [U, D, diag3, Matrix.diagonal_mul_diagonal, Matrix.trace_diagonal, Fin.sum_univ_three,
        Fin.val_zero, Fin.val_one, Fin.val_two]
      have hs : ∀ x : ℝ, (sgn x : ℂ) * (x : ℂ) = ((|x| : ℝ) : ℂ) := by
        intro x
        suffices h : sgn x * x = |x| by exact_mod_cast h
        simp only [sgn]
        split_ifs with hx
        · rw [one_mul, abs_of_nonneg hx]
        · rw [neg_one_mul, abs_of_neg (not_le.mp hx)]
      rw [hs d0, hs d1, hs d2]; push_cast; ring
    rw [htr, Complex.norm_real, Real.norm_of_nonneg (by positivity)] at h1
    exact h1
  have hub : hermTraceNorm (diag3_isHermitian d0 d1 d2) ≤ |d0| + |d1| + |d2| := by
    refine hermTraceNorm_le_of_contraction_bound (diag3_isHermitian d0 d1 d2) fun V hV => ?_
    have htr : (V * D).trace = V 0 0 * (d0 : ℂ) + V 1 1 * (d1 : ℂ) + V 2 2 * (d2 : ℂ) := by
      simp only [D, diag3, Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.diagonal_apply,
        Fin.sum_univ_three, Fin.val_zero, Fin.val_one, Fin.val_two]
      simp [add_assoc]
    have hV_diag : ∀ k : Fin 3, ‖V k k‖ ≤ 1 := by
      intro k
      let Ek : Matrix (Fin 3) (Fin 3) ℂ := Matrix.of fun i j => if i = k ∧ j = k then 1 else 0
      have hEk : frobSq Ek = 1 := by
        unfold frobSq
        fin_cases k <;> simp [Ek, Fin.sum_univ_three]
      have hVEk : (V * Ek) k k = V k k := by
        simp [Matrix.mul_apply, Ek]
      have hle1 : ‖(V * Ek) k k‖ ^ 2 ≤ frobSq (V * Ek) := by
        unfold frobSq
        refine le_trans ?_ (Finset.single_le_sum (f := fun i => ∑ j : Fin 3, ‖(V * Ek) i j‖ ^ 2)
          (fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _) (Finset.mem_univ k))
        exact Finset.single_le_sum (f := fun j => ‖(V * Ek) k j‖ ^ 2)
          (fun _ _ => sq_nonneg _) (Finset.mem_univ k)
      have hsq1 : ‖V k k‖ ^ 2 ≤ 1 := by
        rw [← hVEk]; exact le_trans hle1 (le_trans (hV Ek) hEk.le)
      nlinarith [norm_nonneg (V k k)]
    rw [htr]
    calc
      ‖V 0 0 * (d0 : ℂ) + V 1 1 * (d1 : ℂ) + V 2 2 * (d2 : ℂ)‖
          ≤ ‖V 0 0 * (d0 : ℂ) + V 1 1 * (d1 : ℂ)‖ + ‖V 2 2 * (d2 : ℂ)‖ := norm_add_le _ _
      _ ≤ ‖V 0 0 * (d0 : ℂ)‖ + ‖V 1 1 * (d1 : ℂ)‖ + ‖V 2 2 * (d2 : ℂ)‖ := by
            linarith [norm_add_le (V 0 0 * (d0 : ℂ)) (V 1 1 * (d1 : ℂ))]
      _ = ‖V 0 0‖ * |d0| + ‖V 1 1‖ * |d1| + ‖V 2 2‖ * |d2| := by simp [Complex.norm_real]
      _ ≤ 1 * |d0| + 1 * |d1| + 1 * |d2| := by gcongr <;> exact hV_diag _
      _ = |d0| + |d1| + |d2| := by ring
  exact le_antisymm hub hlb

/-- Concrete `3 × 3` Kraus operators for the `ℂ³` cross-branch flooding no-go instrument:
`K_0 = { |0⟩⟨0| + |1⟩⟨1|, √(ε²/4) |0⟩⟨2| }`,
`K_1 = { √(1 - ε/2 - ε²/4) |2⟩⟨2|, √(ε/2) |1⟩⟨2| }`. -/
noncomputable def c3FloodKraus (ε : ℝ) (x γ : Fin 2) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.of fun i j =>
    match x.val, γ.val, i.val, j.val with
    | 0, 0, 0, 0 => 1
    | 0, 0, 1, 1 => 1
    | 0, 1, 0, 2 => ((ε / 2 : ℝ) : ℂ)
    | 1, 0, 2, 2 => ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ)
    | 1, 1, 1, 2 => ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ)
    | _, _, _, _ => 0

private lemma diag3_add (a0 a1 a2 b0 b1 b2 : ℂ) :
    diag3 a0 a1 a2 + diag3 b0 b1 b2 = diag3 (a0 + b0) (a1 + b1) (a2 + b2) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]

private lemma diag3_sub (a0 a1 a2 b0 b1 b2 : ℂ) :
    diag3 a0 a1 a2 - diag3 b0 b1 b2 = diag3 (a0 - b0) (a1 - b1) (a2 - b2) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]

private lemma diag3_smul (c a0 a1 a2 : ℂ) :
    c • diag3 a0 a1 a2 = diag3 (c * a0) (c * a1) (c * a2) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]

private lemma diag3_mul (a0 a1 a2 b0 b1 b2 : ℂ) :
    diag3 a0 a1 a2 * diag3 b0 b1 b2 = diag3 (a0 * b0) (a1 * b1) (a2 * b2) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]

private lemma c3Flood_E0 {ε : ℝ} :
    branchEffect (c3FloodKraus ε 0) = diag3 1 1 (((ε ^ 2 / 4 : ℝ) : ℂ)) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [branchEffect, cpDual, c3FloodKraus, diag3, Fin.sum_univ_two, Fin.sum_univ_three,
      Matrix.mul_apply, map_ofNat]
  ring

private lemma c3Flood_E1 {ε : ℝ} (hε0 : 0 < ε) (hε1 : ε < 1 / 2) :
    branchEffect (c3FloodKraus ε 1) = diag3 0 0 (((1 - ε ^ 2 / 4 : ℝ) : ℂ)) := by
  have hsqε : Real.sqrt ε * Real.sqrt ε = ε := Real.mul_self_sqrt hε0.le
  have hsq2 : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
  have hsq_β : (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2) = ε / 2 := by
    calc
      (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2)
          = (Real.sqrt ε * Real.sqrt ε) / (Real.sqrt 2 * Real.sqrt 2) := by ring
      _ = ε / 2 := by rw [hsqε, hsq2]
  have hrem_nn : 0 ≤ 1 - ε / 2 - ε ^ 2 / 4 := by nlinarith
  have hsq_rem : Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) =
      1 - ε / 2 - ε ^ 2 / 4 := Real.mul_self_sqrt hrem_nn
  have hcomb : Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) +
      (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2) = 1 - ε ^ 2 / 4 := by
    rw [hsq_rem, hsq_β]; ring
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [branchEffect, cpDual, c3FloodKraus, diag3, Fin.sum_univ_two, Fin.sum_univ_three,
      Matrix.mul_apply]
  have hc : ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ) * ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ) +
      ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ) * ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ) =
      ((1 - ε ^ 2 / 4 : ℝ) : ℂ) := by exact_mod_cast hcomb
  push_cast at hc ⊢
  simpa using hc

private lemma c3Flood_dual0 {ε : ℝ} :
    cpDual (c3FloodKraus ε 0) (diag3 0 0 (((1 - ε ^ 2 / 4 : ℝ) : ℂ))) = diag3 0 0 0 := by
  ext i j
  simp only [cpDual, Matrix.sum_apply, Fin.sum_univ_two, mul_diag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3FloodKraus, diag3]

private lemma c3Flood_dual1 {ε : ℝ} (hε0 : 0 < ε) (hε1 : ε < 1 / 2) :
    cpDual (c3FloodKraus ε 1) (diag3 1 1 (((ε ^ 2 / 4 : ℝ) : ℂ))) =
      diag3 0 0 ((((1 - ε / 2 - ε ^ 2 / 4) * (ε ^ 2 / 4) + ε / 2 : ℝ)) : ℂ) := by
  have hsqε : Real.sqrt ε * Real.sqrt ε = ε := Real.mul_self_sqrt hε0.le
  have hsq2 : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
  have hsq_β : (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2) = ε / 2 := by
    calc
      (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2)
          = (Real.sqrt ε * Real.sqrt ε) / (Real.sqrt 2 * Real.sqrt 2) := by ring
      _ = ε / 2 := by rw [hsqε, hsq2]
  have hrem_nn : 0 ≤ 1 - ε / 2 - ε ^ 2 / 4 := by nlinarith
  have hsq_rem : Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) =
      1 - ε / 2 - ε ^ 2 / 4 := Real.mul_self_sqrt hrem_nn
  have hcomb : Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * (ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) +
      (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2) =
      (1 - ε / 2 - ε ^ 2 / 4) * (ε ^ 2 / 4) + ε / 2 := by
    have : Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * (ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) =
        (Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4)) * (ε ^ 2 / 4) := by ring
    rw [this, hsq_rem, hsq_β]
  ext i j
  simp only [cpDual, Matrix.sum_apply, Fin.sum_univ_two, mul_diag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3FloodKraus, diag3]
  have hc : ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ) * (((ε ^ 2 / 4 : ℝ) : ℂ)) *
      ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ) +
      ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ) * ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ) =
      (((1 - ε / 2 - ε ^ 2 / 4) * (ε ^ 2 / 4) + ε / 2 : ℝ) : ℂ) := by exact_mod_cast hcomb
  push_cast at hc ⊢
  simpa using hc

private lemma c3Flood_apply0 {ε : ℝ} :
    cpApply (c3FloodKraus ε 0) (diag3 0 0 1) = diag3 (((ε ^ 2 / 4 : ℝ) : ℂ)) 0 0 := by
  ext i j
  simp only [cpApply, Matrix.sum_apply, Fin.sum_univ_two, mul_diag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3FloodKraus, diag3]
  ring

private lemma c3Flood_apply1 {ε : ℝ} (hε0 : 0 < ε) (hε1 : ε < 1 / 2) :
    cpApply (c3FloodKraus ε 1) (diag3 0 0 1) =
      diag3 0 (((ε / 2 : ℝ) : ℂ)) (((1 - ε / 2 - ε ^ 2 / 4 : ℝ) : ℂ)) := by
  have hsqε : Real.sqrt ε * Real.sqrt ε = ε := Real.mul_self_sqrt hε0.le
  have hsq2 : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
  have hsq_β : (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2) = ε / 2 := by
    calc
      (Real.sqrt ε / Real.sqrt 2) * (Real.sqrt ε / Real.sqrt 2)
          = (Real.sqrt ε * Real.sqrt ε) / (Real.sqrt 2 * Real.sqrt 2) := by ring
      _ = ε / 2 := by rw [hsqε, hsq2]
  have hrem_nn : 0 ≤ 1 - ε / 2 - ε ^ 2 / 4 := by nlinarith
  have hsq_rem : Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) * Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) =
      1 - ε / 2 - ε ^ 2 / 4 := Real.mul_self_sqrt hrem_nn
  ext i j
  simp only [cpApply, Matrix.sum_apply, Fin.sum_univ_two, mul_diag3_mul_apply]
  fin_cases i <;> fin_cases j <;> simp [c3FloodKraus, diag3]
  · have hc : ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ) * ((Real.sqrt ε / Real.sqrt 2 : ℝ) : ℂ) =
        ((ε / 2 : ℝ) : ℂ) := by exact_mod_cast hsq_β
    push_cast at hc ⊢; simpa using hc
  · have hc : ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ) *
        ((Real.sqrt (1 - ε / 2 - ε ^ 2 / 4) : ℝ) : ℂ) =
        ((1 - ε / 2 - ε ^ 2 / 4 : ℝ) : ℂ) := by exact_mod_cast hsq_rem
    push_cast at hc ⊢; simpa using hc

/-- **Explicit Concrete `3 × 3` Matrix `ℂ³` Cross-Branch Flooding No-Go Witness (Theorem 3(d))**:
For EVERY `ε ∈ (0, 1/2)`, the concrete `2`-outcome CP instrument `c3FloodKraus ε` on `ℂ³`
(with `α = ε²/4, β = ε/2`, effects `E_0 = diag(1, 1, α)`, `E_1 = diag(0, 0, 1 - α)`,
and `τ = 1/2` spectral projector `P_0 = diag(1, 1, 0)`) satisfies:
1. Exact TP normalization `branchEffect (K 0) + branchEffect (K 1) = 1`,
2. Exact all-input matrix forward relative `ε`-CPL (`MatLE`) on BOTH branches `x = 0, 1`,
3. `P_0` satisfies `(1/2) P_0 ≤ E_0` and `(1/2)(1 - P_0) ≤ 1 - E_0`,
4. On the rare input `ρ = |2⟩⟨2|`, `p_0 = Re Tr(I_0(ρ)) = ε²/4`, the literal Schatten-1
   unnormalized relative error `p_0⁻¹ ‖σ_0 - P_0 Φ(ρ) P_0‖₁ = 2 / ε`, and the literal
   Schatten-1 normalized trace distance `‖σ̂_0 - φ̂_0‖₁ = 4 / (2 + ε)`! -/
theorem c3_cross_branch_flooding_nogo {ε : ℝ} (hε0 : 0 < ε) (hε1 : ε < 1 / 2) :
    let K := c3FloodKraus ε
    let ρ : Matrix (Fin 3) (Fin 3) ℂ := diag3 0 0 1
    let P₀ : Matrix (Fin 3) (Fin 3) ℂ := diag3 1 1 0
    let σ₀ := cpApply (K 0) ρ
    let φ₀ := P₀ * (cpApply (K 0) ρ + cpApply (K 1) ρ) * P₀
    let p₀ := (σ₀.trace).re
    let q₀ := (φ₀.trace).re
    (branchEffect (K 0) + branchEffect (K 1) = 1) ∧
    (∀ x : Fin 2, MatLE (cpDual (K x) (1 - branchEffect (K x))) ((ε : ℂ) • branchEffect (K x))) ∧
    (MatLE ((1 / 2 : ℂ) • P₀) (branchEffect (K 0)) ∧
      MatLE ((1 / 2 : ℂ) • (1 - P₀)) (1 - branchEffect (K 0))) ∧
    p₀ = ε ^ 2 / 4 ∧
    (∃ (hSub : (σ₀ - φ₀).IsHermitian), p₀⁻¹ * hermTraceNorm hSub = 2 / ε) ∧
    (∃ (hNorm : (((p₀⁻¹ : ℝ) : ℂ) • σ₀ - ((q₀⁻¹ : ℝ) : ℂ) • φ₀).IsHermitian),
      hermTraceNorm hNorm = 4 / (2 + ε)) := by
  intro K ρ P₀ σ₀ φ₀ p₀ q₀
  set α : ℝ := ε ^ 2 / 4
  set β : ℝ := ε / 2
  have hα_pos : 0 < α := by positivity
  have hβ_pos : 0 < β := by positivity
  have hE0 : branchEffect (K 0) = diag3 1 1 α := c3Flood_E0
  have hE1 : branchEffect (K 1) = diag3 0 0 ((1 - α : ℝ) : ℂ) := c3Flood_E1 hε0 hε1
  have hSum : branchEffect (K 0) + branchEffect (K 1) = 1 := by
    rw [hE0, hE1]; ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]
  have h1mE0 : 1 - branchEffect (K 0) = branchEffect (K 1) := by rw [← hSum]; abel
  have h1mE1 : 1 - branchEffect (K 1) = branchEffect (K 0) := by rw [← hSum]; abel
  have hFwd : ∀ x : Fin 2, MatLE (cpDual (K x) (1 - branchEffect (K x))) ((ε : ℂ) • branchEffect (K x)) := by
    intro x; fin_cases x
    · change MatLE (cpDual (K 0) (1 - branchEffect (K 0))) ((ε : ℂ) • branchEffect (K 0))
      have h0 : cpDual (K 0) (1 - branchEffect (K 0)) = diag3 0 0 0 := by
        rw [h1mE0, hE1]; exact c3Flood_dual0
      have hr : ((ε : ℂ) • branchEffect (K 0)) = diag3 (ε : ℂ) ε ((ε * α : ℝ) : ℂ) := by
        rw [hE0]; ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]
      rw [h0, hr]; exact diag3_matLE hε0.le hε0.le (by positivity)
    · change MatLE (cpDual (K 1) (1 - branchEffect (K 1))) ((ε : ℂ) • branchEffect (K 1))
      have h1 : cpDual (K 1) (1 - branchEffect (K 1)) =
          diag3 0 0 (((1 - β - α) * α + β : ℝ) : ℂ) := by
        rw [h1mE1, hE0]; exact c3Flood_dual1 hε0 hε1
      have hr : ((ε : ℂ) • branchEffect (K 1)) = diag3 0 0 ((ε * (1 - α) : ℝ) : ℂ) := by
        rw [hE1]; ext i j; fin_cases i <;> fin_cases j <;> simp [diag3]
      rw [h1, hr]
      exact diag3_matLE le_rfl le_rfl (by simp only [α, β]; nlinarith [sq_nonneg ε, sq_nonneg (ε ^ 2)])
  have hP0_ind : MatLE ((1 / 2 : ℂ) • P₀) (branchEffect (K 0)) ∧
      MatLE ((1 / 2 : ℂ) • (1 - P₀)) (1 - branchEffect (K 0)) := by
    have hα_lt_half : α < 1 / 2 := by simp only [α]; nlinarith
    constructor
    · have hl : ((1 / 2 : ℂ) • P₀) = diag3 ((1 / 2 : ℝ) : ℂ) ((1 / 2 : ℝ) : ℂ) 0 := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [P₀, diag3]
      rw [hl, hE0]; exact diag3_matLE (by norm_num) (by norm_num) hα_pos.le
    · have hl : ((1 / 2 : ℂ) • (1 - P₀)) = diag3 0 0 ((1 / 2 : ℝ) : ℂ) := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [P₀, diag3]
      rw [hl, h1mE0, hE1]; exact diag3_matLE le_rfl le_rfl (by linarith)
  have hσ0 : σ₀ = diag3 α 0 0 := c3Flood_apply0
  have hσ1 : cpApply (K 1) ρ = diag3 0 β ((1 - β - α : ℝ) : ℂ) := c3Flood_apply1 hε0 hε1
  have hφ0 : φ₀ = diag3 α β 0 := by
    change P₀ * (σ₀ + cpApply (K 1) ρ) * P₀ = diag3 α β 0
    rw [hσ0, hσ1]; simp only [P₀, diag3_add, diag3_mul, one_mul, mul_one, zero_mul, mul_zero,
      add_zero, zero_add]
  have hp0 : p₀ = α := by
    simp [p₀, hσ0, diag3, Matrix.trace_diagonal, Fin.sum_univ_three]
  have hq0 : q₀ = α + β := by
    simp [q₀, hφ0, diag3, Matrix.trace_diagonal, Fin.sum_univ_three]
  have hαβ_pos : 0 < α + β := add_pos hα_pos hβ_pos
  have hsub_eq : σ₀ - φ₀ = diag3 ((0 : ℝ) : ℂ) ((-β : ℝ) : ℂ) ((0 : ℝ) : ℂ) := by
    rw [hσ0, hφ0, diag3_sub]; simp
  have hSubH : (σ₀ - φ₀).IsHermitian := by
    rw [hsub_eq]; exact diag3_isHermitian 0 (-β) 0
  have hsub_val : p₀⁻¹ * hermTraceNorm hSubH = 2 / ε := by
    rw [hermTraceNorm_congr hsub_eq hSubH (diag3_isHermitian 0 (-β) 0),
      diag3_hermTraceNorm 0 (-β) 0, hp0, abs_zero, abs_neg, abs_of_pos hβ_pos, zero_add, add_zero]
    simp only [α, β]; field_simp [hε0.ne']; ring
  have hnorm_eq : (((p₀⁻¹ : ℝ) : ℂ) • σ₀ - ((q₀⁻¹ : ℝ) : ℂ) • φ₀) =
      diag3 ((β / (α + β) : ℝ) : ℂ) ((-(β / (α + β)) : ℝ) : ℂ) ((0 : ℝ) : ℂ) := by
    rw [hσ0, hφ0, hp0, hq0, diag3_smul, diag3_smul, diag3_sub]
    have h0r : α⁻¹ * α - (α + β)⁻¹ * α = β / (α + β) := by
      field_simp [hα_pos.ne', hαβ_pos.ne']; ring
    have h1r : -( (α + β)⁻¹ * β ) = -(β / (α + β)) := by
      field_simp [hαβ_pos.ne']
    have h0c : ((α⁻¹ : ℝ) : ℂ) * (α : ℂ) - (((α + β)⁻¹ : ℝ) : ℂ) * (α : ℂ) =
        ((β / (α + β) : ℝ) : ℂ) := by exact_mod_cast h0r
    have h1c : ((α⁻¹ : ℝ) : ℂ) * 0 - (((α + β)⁻¹ : ℝ) : ℂ) * (β : ℂ) =
        ((-(β / (α + β)) : ℝ) : ℂ) := by
      rw [mul_zero, zero_sub]; exact_mod_cast h1r
    rw [h0c, h1c]; simp
  have hNormH : (((p₀⁻¹ : ℝ) : ℂ) • σ₀ - ((q₀⁻¹ : ℝ) : ℂ) • φ₀).IsHermitian := by
    rw [hnorm_eq]; exact diag3_isHermitian (β / (α + β)) (-(β / (α + β))) 0
  have hnorm_val : hermTraceNorm hNormH = 4 / (2 + ε) := by
    rw [hermTraceNorm_congr hnorm_eq hNormH (diag3_isHermitian (β / (α + β)) (-(β / (α + β))) 0),
      diag3_hermTraceNorm (β / (α + β)) (-(β / (α + β))) 0]
    rw [abs_of_pos (div_pos hβ_pos hαβ_pos), abs_neg, abs_of_pos (div_pos hβ_pos hαβ_pos),
      abs_zero, add_zero]
    simp only [α, β]
    have h2ε : 2 + ε ≠ 0 := by linarith
    field_simp [hε0.ne', h2ε]; ring
  exact ⟨hSum, hFwd, hP0_ind, hp0, ⟨hSubH, hsub_val⟩, ⟨hNormH, hnorm_val⟩⟩

end OSTQD_SUSY_RCPL
