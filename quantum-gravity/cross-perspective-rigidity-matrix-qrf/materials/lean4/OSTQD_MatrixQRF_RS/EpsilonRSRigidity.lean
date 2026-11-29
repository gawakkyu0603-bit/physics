import OSTQD_MatrixQRF_RS.ExactRSRigidity

/-!
# OSTQD_MatrixQRF_RS.EpsilonRSRigidity

Theorem 1(b) — Universal Dimension-Independent and Spectral-Gap-Independent
Quantitative `ε`-RS Rigidity Theorem (Exact Dual `ℓ¹` Trace-Norm Form):

- Exact Matrix Hilbert–Schmidt Cauchy–Schwarz inequality
  `‖(Aᴴ * B).trace‖ ≤ √(frobSq A) * √(frobSq B)`;
- Exact Pythagorean decomposition for any Hermitian orthogonal projector `P`:
  `frobSq (P * A) + frobSq ((1 - P) * A) = frobSq A`;
- Exact Contraction Gentle Measurement Lemma in dual `ℓ¹` trace norm: for any
  contraction `X` (`∀ B, frobSq (X * B) ≤ frobSq B`), any PSD matrix `σ = A * Aᴴ`,
  and any Hermitian projector `P`, the two-term decomposition
  `σ - P σ P = ((1 - P) A) Aᴴ + (P A)((1 - P) A)ᴴ` yields
  `‖(X * (σ - P * σ * P)).trace‖ ≤ 2 √(frobSq A * frobSq ((1 - P) * A))`;
- Multi-Kraus CP Branch Gentle Measurement Bound using finite Cauchy–Schwarz over Kraus index `α`;
- **Universal Quantitative `ε`-RS Rigidity Theorem**: for ANY finite dimension `d`,
  ANY number of branches `M`, ANY Kraus rank `r`, ANY contraction `X`, and ANY state
  `ρ = R * Rᴴ` with `Tr(ρ) ≤ 1`, if `(I_x)` satisfies `ε`-CPL (`Tr(E_y I_x(ρ)) ≤ ε`
  for `y ≠ x`) and `P_x` is the `τ = 1/2` spectral projector (`1 - E_x ≥ (1/2)(1 - P_x)`
  and `P_x ≤ 2 E_x`), then
  `‖(X * (I_x(ρ) - P_x * Φ(ρ) * P_x)).trace‖ ≤ 2 √(2 (M - 1) ε) + 2 (M - 1) ε`;
- **Exact `√ε` Sharpness Witness on `ℂ²`**: explicit continuous rotated-Kraus family
  `K₁(θ) = cos θ P₀ + sin θ P₁` achieving `ε = (1/4) sin²(2θ)` and
  `‖(σ_x * (I₁(θ)(|+⟩⟨+|) - I₁(0)(|+⟩⟨+|))).trace‖ = √ε` (proving the `√ε` exponent is unimprovable!).
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixQRF_RS

/-- Contraction predicate on `M_d(ℂ)`: `X` does not increase Frobenius norm on left multiplication
(equivalent to operator norm `‖X‖_op ≤ 1`, i.e., `1 - Xᴴ X ≥ 0`). -/
def IsLeftContraction {d : ℕ} (X : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  ∀ B : Matrix (Fin d) (Fin d) ℂ, frobSq (X * B) ≤ frobSq B

/-- PSD operator-norm condition `1 - Xᴴ X ≥ 0` implies `IsLeftContraction X`. -/
theorem isLeftContraction_of_psd {d : ℕ} (X : Matrix (Fin d) (Fin d) ℂ)
    (hPSD : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v) ((1 - Xᴴ * X).mulVec v)).re) :
    IsLeftContraction X := by
  intro B
  have hcol : ∀ j : Fin d,
      (dotProduct (star (fun i => B i j)) ((1 - Xᴴ * X).mulVec (fun i => B i j))).re =
      (∑ i : Fin d, ‖B i j‖ ^ 2) - (∑ i : Fin d, ‖(X * B) i j‖ ^ 2) := by
    intro j
    set v : Fin d → ℂ := fun i => B i j
    have hXv : X.mulVec v = fun i => (X * B) i j := by
      ext i
      simp [v, Matrix.mulVec, Matrix.mul_apply, dotProduct]
    have h1 : dotProduct (star v) ((1 - Xᴴ * X).mulVec v) =
        dotProduct (star v) v - dotProduct (star (X.mulVec v)) (X.mulVec v) := by
      rw [Matrix.sub_mulVec, Matrix.one_mulVec, dotProduct_sub]
      congr 1
      rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
      congr 1
      ext k
      simp [Matrix.mulVec, Matrix.vecMul, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    rw [h1, hXv, Complex.sub_re]
    congr 1
    · simp only [dotProduct, Complex.re_sum, Pi.star_apply, Complex.star_def]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [mul_comm, Complex.mul_conj, Complex.ofReal_re, Complex.normSq_eq_norm_sq]
    · simp only [dotProduct, Complex.re_sum, Pi.star_apply, Complex.star_def]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [mul_comm, Complex.mul_conj, Complex.ofReal_re, Complex.normSq_eq_norm_sq]
  have hsum : 0 ≤ ∑ j : Fin d,
      (dotProduct (star (fun i => B i j)) ((1 - Xᴴ * X).mulVec (fun i => B i j))).re :=
    Finset.sum_nonneg fun j _ => hPSD _
  simp_rw [hcol, Finset.sum_sub_distrib] at hsum
  unfold frobSq
  rw [Finset.sum_comm (s := Finset.univ) (t := Finset.univ) (f := fun i j => ‖(X * B) i j‖ ^ 2)]
  rw [Finset.sum_comm (s := Finset.univ) (t := Finset.univ) (f := fun i j => ‖B i j‖ ^ 2)]
  linarith

/-- **Lemma 1(b.0) — PSD Markov Bound & Approximate Projector Overlap Bound**:
If `M - η N` is positive semidefinite (`∀ v, 0 ≤ ⟨v|(M - η N)|v⟩.re`) with `η > 0`,
then for any PSD state `σ = A * Aᴴ`, `η · Tr(N σ).re ≤ Tr(M σ).re`; in particular,
if `E_x + E_y ≤ 1`, `E_x ≥ τ P_x`, `E_y ≥ τ P_y` (`0 < τ < 1`) with `P_x² = P_x`, then
`⟨P_x v | P_y | P_x v⟩ ≤ ((1 - τ) / τ) ‖P_x v‖²` (giving `O(ε^{1/4})` overlap at `τ = 1 - √δ`). -/
theorem markov_psd_trace_bound {d : ℕ} (M N A : Matrix (Fin d) (Fin d) ℂ) {η : ℝ}
    (hPSD : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v) ((M - (η : ℂ) • N).mulVec v)).re) :
    η * (N * (A * Aᴴ)).trace.re ≤ (M * (A * Aᴴ)).trace.re := by
  have htr : ∀ Q : Matrix (Fin d) (Fin d) ℂ,
      (Q * (A * Aᴴ)).trace.re =
      ∑ j : Fin d, (dotProduct (star (fun i => A i j)) (Q.mulVec (fun i => A i j))).re := by
    intro Q
    suffices hC : (Q * (A * Aᴴ)).trace =
        ∑ j : Fin d, dotProduct (star (fun i => A i j)) (Q.mulVec (fun i => A i j)) by
      rw [hC, Complex.re_sum]
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
      dotProduct, Matrix.mulVec, Pi.star_apply]
    calc ∑ i : Fin d, ∑ k : Fin d, Q i k * ∑ j : Fin d, A k j * star (A i j)
        = ∑ i : Fin d, ∑ k : Fin d, ∑ j : Fin d, star (A i j) * (Q i k * A k j) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun j _ => by ring
      _ = ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d, star (A i j) * (Q i k * A k j) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_comm
      _ = ∑ j : Fin d, ∑ i : Fin d, ∑ k : Fin d, star (A i j) * (Q i k * A k j) := Finset.sum_comm
      _ = ∑ j : Fin d, ∑ i : Fin d, star (A i j) * ∑ k : Fin d, Q i k * A k j := by
            refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]
  have hsum : 0 ≤ ∑ j : Fin d,
      (dotProduct (star (fun i => A i j)) ((M - (η : ℂ) • N).mulVec (fun i => A i j))).re :=
    Finset.sum_nonneg fun j _ => hPSD _
  have hsub : ((M - (η : ℂ) • N) * (A * Aᴴ)).trace.re =
      (M * (A * Aᴴ)).trace.re - η * (N * (A * Aᴴ)).trace.re := by
    rw [Matrix.sub_mul, Matrix.smul_mul, Matrix.trace_sub, Matrix.trace_smul,
      Complex.sub_re, smul_eq_mul, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im]
    ring
  rw [← htr (M - (η : ℂ) • N), hsub] at hsum
  linarith

theorem approximate_projector_overlap_bound {d : ℕ}
    (Ex Ey Px Py : Matrix (Fin d) (Fin d) ℂ) {τ : ℝ} (hτ : 0 < τ)
    (hSum : ∀ v : Fin d → ℂ, (dotProduct (star v) (Ex.mulVec v)).re +
      (dotProduct (star v) (Ey.mulVec v)).re ≤ (dotProduct (star v) v).re)
    (hEx : ∀ v : Fin d → ℂ, τ * (dotProduct (star v) (Px.mulVec v)).re ≤
      (dotProduct (star v) (Ex.mulVec v)).re)
    (hEy : ∀ v : Fin d → ℂ, τ * (dotProduct (star v) (Py.mulVec v)).re ≤
      (dotProduct (star v) (Ey.mulVec v)).re)
    (hPxid : Px * Px = Px) (v : Fin d → ℂ) :
    (dotProduct (star (Px.mulVec v)) (Py.mulVec (Px.mulVec v))).re ≤
      ((1 - τ) / τ) * (dotProduct (star (Px.mulVec v)) (Px.mulVec v)).re := by
  set u := Px.mulVec v
  have hPxu : Px.mulVec u = u := by
    simp only [u, Matrix.mulVec_mulVec, hPxid]
  have h1 := hEx u
  rw [hPxu] at h1
  have h2 := hEy u
  have h3 := hSum u
  have h4 : τ * (dotProduct (star u) (Py.mulVec u)).re ≤ (1 - τ) * (dotProduct (star u) u).re := by
    linarith
  rw [div_mul_eq_mul_div, le_div_iff₀ hτ]
  linarith

/-- **Lemma 1(b.1) — Exact Hilbert–Schmidt Cauchy–Schwarz Inequality**:
`‖(Aᴴ * B).trace‖ ≤ √(frobSq A) * √(frobSq B)` for all `A, B ∈ M_d(ℂ)`. -/
theorem norm_trace_conjTranspose_mul_le {d : ℕ} (A B : Matrix (Fin d) (Fin d) ℂ) :
    ‖(Aᴴ * B).trace‖ ≤ Real.sqrt (frobSq A) * Real.sqrt (frobSq B) := by
  have htr : (Aᴴ * B).trace = ∑ p : Fin d × Fin d, star (A p.2 p.1) * B p.2 p.1 := by
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply]
    rw [Fintype.sum_prod_type]
  rw [htr]
  have htri : ‖∑ p : Fin d × Fin d, star (A p.2 p.1) * B p.2 p.1‖ ≤
      ∑ p : Fin d × Fin d, ‖A p.2 p.1‖ * ‖B p.2 p.1‖ := by
    calc ‖∑ p : Fin d × Fin d, star (A p.2 p.1) * B p.2 p.1‖
        ≤ ∑ p : Fin d × Fin d, ‖star (A p.2 p.1) * B p.2 p.1‖ := norm_sum_le _ _
      _ = ∑ p : Fin d × Fin d, ‖A p.2 p.1‖ * ‖B p.2 p.1‖ := by
            refine Finset.sum_congr rfl fun p _ => ?_
            rw [norm_mul, norm_star]
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin d × Fin d))
      (fun p => ‖A p.2 p.1‖) (fun p => ‖B p.2 p.1‖)
  have hfA : ∑ p : Fin d × Fin d, ‖A p.2 p.1‖ ^ 2 = frobSq A := by
    unfold frobSq
    rw [Fintype.sum_prod_type, Finset.sum_comm]
  have hfB : ∑ p : Fin d × Fin d, ‖B p.2 p.1‖ ^ 2 = frobSq B := by
    unfold frobSq
    rw [Fintype.sum_prod_type, Finset.sum_comm]
  rw [hfA, hfB] at hcs
  have hsum_nn : 0 ≤ ∑ p : Fin d × Fin d, ‖A p.2 p.1‖ * ‖B p.2 p.1‖ :=
    Finset.sum_nonneg fun p _ => mul_nonneg (norm_nonneg _) (norm_nonneg _)
  have hle : ∑ p : Fin d × Fin d, ‖A p.2 p.1‖ * ‖B p.2 p.1‖ ≤
      Real.sqrt (frobSq A) * Real.sqrt (frobSq B) := by
    rw [← Real.sqrt_mul (frobSq_nonneg A)]
    exact Real.le_sqrt_of_sq_le hcs
  exact le_trans htri hle

/-- **Lemma 1(b.2) — Orthogonal Projector Frobenius Pythagoras Identity**:
For any Hermitian idempotent `P` (`Pᴴ = P`, `P * P = P`) and any `A ∈ M_d(ℂ)`,
`frobSq (P * A) + frobSq ((1 - P) * A) = frobSq A`. -/
theorem frobSq_projector_pythagoras {d : ℕ} (P A : Matrix (Fin d) (Fin d) ℂ)
    (hPh : Pᴴ = P) (hPid : P * P = P) :
    frobSq (P * A) + frobSq ((1 - P) * A) = frobSq A := by
  rw [← trace_conjTranspose_mul_re_eq_frobSq, ← trace_conjTranspose_mul_re_eq_frobSq,
    ← trace_conjTranspose_mul_re_eq_frobSq]
  rw [← Complex.add_re, ← Matrix.trace_add]
  congr 2
  have hQ : (1 - P)ᴴ = 1 - P := by rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh]
  have hQid : (1 - P) * (1 - P) = 1 - P := by
    simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, hPid]
    abel
  calc (P * A)ᴴ * (P * A) + ((1 - P) * A)ᴴ * ((1 - P) * A)
      = Aᴴ * (P * P) * A + Aᴴ * ((1 - P) * (1 - P)) * A := by
          simp only [Matrix.conjTranspose_mul, hPh, hQ, Matrix.mul_assoc]
    _ = Aᴴ * P * A + Aᴴ * (1 - P) * A := by rw [hPid, hQid]
    _ = Aᴴ * (P + (1 - P)) * A := by rw [Matrix.mul_add, Matrix.add_mul]
    _ = Aᴴ * A := by simp

/-- **Lemma 1(b.3) — Exact Two-Term Dual `ℓ¹` Gentle Measurement Lemma for Rank-Decomposed PSD Matrix**:
For any contraction `X`, Hermitian projector `P`, and `A ∈ M_d(ℂ)` (with `σ = A * Aᴴ`),
using the exact two-term identity `A Aᴴ - P (A Aᴴ) P = ((1 - P) A) Aᴴ + (P A)((1 - P) A)ᴴ`,
`‖(X * (A * Aᴴ - P * (A * Aᴴ) * P)).trace‖ ≤ 2 √(frobSq A * frobSq ((1 - P) * A))`. -/
theorem gentle_measurement_dual_trace_norm {d : ℕ}
    (X P A : Matrix (Fin d) (Fin d) ℂ)
    (hX : IsLeftContraction X) (hPh : Pᴴ = P) (hPid : P * P = P) :
    ‖(X * (A * Aᴴ - P * (A * Aᴴ) * P)).trace‖ ≤
      2 * Real.sqrt (frobSq A * frobSq ((1 - P) * A)) := by
  have hQ : (1 - P)ᴴ = 1 - P := by rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh]
  have hdecomp : A * Aᴴ - P * (A * Aᴴ) * P =
      ((1 - P) * A) * Aᴴ + (P * A) * ((1 - P) * A)ᴴ := by
    rw [Matrix.conjTranspose_mul, hQ]
    simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.mul_assoc]
    abel
  rw [hdecomp, Matrix.mul_add, Matrix.trace_add]
  have hPA_le : frobSq (P * A) ≤ frobSq A := by
    have hp := frobSq_projector_pythagoras P A hPh hPid
    have hnn := frobSq_nonneg ((1 - P) * A)
    linarith
  have hterm1 : ‖(X * (((1 - P) * A) * Aᴴ)).trace‖ ≤
      Real.sqrt (frobSq A * frobSq ((1 - P) * A)) := by
    have hcyc : (X * (((1 - P) * A) * Aᴴ)).trace = (Aᴴ * (X * ((1 - P) * A))).trace := by
      rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
    rw [hcyc]
    calc ‖(Aᴴ * (X * ((1 - P) * A))).trace‖
        ≤ Real.sqrt (frobSq A) * Real.sqrt (frobSq (X * ((1 - P) * A))) :=
            norm_trace_conjTranspose_mul_le _ _
      _ ≤ Real.sqrt (frobSq A) * Real.sqrt (frobSq ((1 - P) * A)) :=
            mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hX _)) (Real.sqrt_nonneg _)
      _ = Real.sqrt (frobSq A * frobSq ((1 - P) * A)) := (Real.sqrt_mul (frobSq_nonneg A) _).symm
  have hterm2 : ‖(X * ((P * A) * ((1 - P) * A)ᴴ)).trace‖ ≤
      Real.sqrt (frobSq A * frobSq ((1 - P) * A)) := by
    have hcyc : (X * ((P * A) * ((1 - P) * A)ᴴ)).trace = (((1 - P) * A)ᴴ * (X * (P * A))).trace := by
      rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
    rw [hcyc]
    calc ‖(((1 - P) * A)ᴴ * (X * (P * A))).trace‖
        ≤ Real.sqrt (frobSq ((1 - P) * A)) * Real.sqrt (frobSq (X * (P * A))) :=
            norm_trace_conjTranspose_mul_le _ _
      _ ≤ Real.sqrt (frobSq ((1 - P) * A)) * Real.sqrt (frobSq (P * A)) :=
            mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hX _)) (Real.sqrt_nonneg _)
      _ ≤ Real.sqrt (frobSq ((1 - P) * A)) * Real.sqrt (frobSq A) :=
            mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hPA_le) (Real.sqrt_nonneg _)
      _ = Real.sqrt (frobSq A * frobSq ((1 - P) * A)) := by
            rw [mul_comm, ← Real.sqrt_mul (frobSq_nonneg A)]
  have htri := norm_add_le (X * (((1 - P) * A) * Aᴴ)).trace (X * ((P * A) * ((1 - P) * A)ᴴ)).trace
  linarith

/-- **Lemma 1(b.4) — Multi-Kraus CP Branch Gentle Measurement Bound (Tightened Two-Term Form)**:
For any CP branch `I(ρ) = ∑_α K_α ρ K_αᴴ` acting on any PSD state `ρ = R * Rᴴ`
with `Tr(I(ρ)).re ≤ 1` and `Tr((1 - P) * I(ρ)).re ≤ δ_P`,
`‖(X * (I(ρ) - P * I(ρ) * P)).trace‖ ≤ 2 √δ_P`. -/
theorem cpApply_gentle_measurement_bound {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ) (X P R : Matrix (Fin d) (Fin d) ℂ)
    (δ_P : ℝ) (hX : IsLeftContraction X) (hPh : Pᴴ = P) (hPid : P * P = P)
    (hTr : (cpApply K (R * Rᴴ)).trace.re ≤ 1)
    (hLeak : ((1 - P) * cpApply K (R * Rᴴ)).trace.re ≤ δ_P) :
    ‖(X * (cpApply K (R * Rᴴ) - P * cpApply K (R * Rᴴ) * P)).trace‖ ≤
      2 * Real.sqrt δ_P := by
  have hQ : (1 - P)ᴴ = 1 - P := by rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hPh]
  have hQid : (1 - P) * (1 - P) = 1 - P := by
    simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, hPid]; abel
  have hrew : cpApply K (R * Rᴴ) - P * cpApply K (R * Rᴴ) * P =
      ∑ α : Fin r, ((K α * R) * (K α * R)ᴴ - P * ((K α * R) * (K α * R)ᴴ) * P) := by
    unfold cpApply
    rw [Matrix.mul_sum, Matrix.sum_mul, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun α _ => ?_
    simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  rw [hrew, Matrix.mul_sum, Matrix.trace_sum]
  have htri : ‖∑ α : Fin r, (X * ((K α * R) * (K α * R)ᴴ - P * ((K α * R) * (K α * R)ᴴ) * P)).trace‖ ≤
      ∑ α : Fin r, (2 * Real.sqrt (frobSq (K α * R) * frobSq ((1 - P) * (K α * R)))) := by
    refine le_trans (norm_sum_le _ _) (Finset.sum_le_sum fun α _ => ?_)
    exact gentle_measurement_dual_trace_norm X P (K α * R) hX hPh hPid
  have hsum_t : ∑ α : Fin r, frobSq (K α * R) = (cpApply K (R * Rᴴ)).trace.re := by
    unfold cpApply
    simp only [Matrix.trace_sum, Complex.re_sum]
    refine Finset.sum_congr rfl fun α _ => ?_
    rw [← trace_mul_conjTranspose_re_eq_frobSq]
    simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
  have hsum_d : ∑ α : Fin r, frobSq ((1 - P) * (K α * R)) = ((1 - P) * cpApply K (R * Rᴴ)).trace.re := by
    unfold cpApply
    simp only [Matrix.mul_sum, Matrix.trace_sum, Complex.re_sum]
    refine Finset.sum_congr rfl fun α _ => ?_
    rw [← trace_mul_conjTranspose_re_eq_frobSq]
    have hcyc : (((1 - P) * (K α * R)) * ((1 - P) * (K α * R))ᴴ).trace =
        ((1 - P) * (K α * (R * Rᴴ) * (K α)ᴴ)).trace := by
      calc (((1 - P) * (K α * R)) * ((1 - P) * (K α * R))ᴴ).trace
          = (((1 - P) * (K α * R * Rᴴ * (K α)ᴴ)) * (1 - P)).trace := by
              simp only [Matrix.conjTranspose_mul, hQ, Matrix.mul_assoc]
        _ = ((1 - P) * ((1 - P) * (K α * R * Rᴴ * (K α)ᴴ))).trace := Matrix.trace_mul_comm _ _
        _ = (((1 - P) * (1 - P)) * (K α * R * Rᴴ * (K α)ᴴ)).trace := by simp only [Matrix.mul_assoc]
        _ = ((1 - P) * (K α * (R * Rᴴ) * (K α)ᴴ)).trace := by rw [hQid]; simp only [Matrix.mul_assoc]
    rw [hcyc]
  have hcs_sum : ∑ α : Fin r, Real.sqrt (frobSq (K α * R) * frobSq ((1 - P) * (K α * R))) ≤
      Real.sqrt ((∑ α : Fin r, frobSq (K α * R)) * (∑ α : Fin r, frobSq ((1 - P) * (K α * R)))) := by
    have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin r))
        (fun α => Real.sqrt (frobSq (K α * R)))
        (fun α => Real.sqrt (frobSq ((1 - P) * (K α * R))))
    have hlhs : ∑ α : Fin r, Real.sqrt (frobSq (K α * R)) * Real.sqrt (frobSq ((1 - P) * (K α * R))) =
        ∑ α : Fin r, Real.sqrt (frobSq (K α * R) * frobSq ((1 - P) * (K α * R))) :=
      Finset.sum_congr rfl fun α _ => (Real.sqrt_mul (frobSq_nonneg _) _).symm
    have hr1 : ∑ α : Fin r, (Real.sqrt (frobSq (K α * R))) ^ 2 = ∑ α : Fin r, frobSq (K α * R) :=
      Finset.sum_congr rfl fun α _ => Real.sq_sqrt (frobSq_nonneg _)
    have hr2 : ∑ α : Fin r, (Real.sqrt (frobSq ((1 - P) * (K α * R)))) ^ 2 =
        ∑ α : Fin r, frobSq ((1 - P) * (K α * R)) :=
      Finset.sum_congr rfl fun α _ => Real.sq_sqrt (frobSq_nonneg _)
    rw [hlhs, hr1, hr2] at hcs
    exact Real.le_sqrt_of_sq_le hcs
  have hδ_nn : 0 ≤ ((1 - P) * cpApply K (R * Rᴴ)).trace.re := by
    rw [← hsum_d]; exact Finset.sum_nonneg fun _ _ => frobSq_nonneg _
  have hprod_le : (cpApply K (R * Rᴴ)).trace.re * ((1 - P) * cpApply K (R * Rᴴ)).trace.re ≤ δ_P := by
    have h1 : (cpApply K (R * Rᴴ)).trace.re * ((1 - P) * cpApply K (R * Rᴴ)).trace.re ≤
        1 * ((1 - P) * cpApply K (R * Rᴴ)).trace.re :=
      mul_le_mul_of_nonneg_right hTr hδ_nn
    linarith
  rw [← Finset.mul_sum] at htri
  rw [hsum_t, hsum_d] at hcs_sum
  have hsqrt_le : Real.sqrt ((cpApply K (R * Rᴴ)).trace.re * ((1 - P) * cpApply K (R * Rᴴ)).trace.re) ≤
      Real.sqrt δ_P := Real.sqrt_le_sqrt hprod_le
  linarith

/-- **Lemma 1(b.5) — Dual Trace-Norm Bound for Off-Branch PSD Leakage `P * I_y(ρ) * P`**:
For any contraction `X`, Hermitian projector `P`, and CP branch `I_y(R * Rᴴ)`,
`‖(X * (P * I_y(R * Rᴴ) * P)).trace‖ ≤ (P * I_y(R * Rᴴ)).trace.re`. -/
theorem cpApply_projected_leak_bound {d r : ℕ}
    (Ky : Fin r → Matrix (Fin d) (Fin d) ℂ) (X P R : Matrix (Fin d) (Fin d) ℂ)
    (hX : IsLeftContraction X) (hPh : Pᴴ = P) (hPid : P * P = P) :
    ‖(X * (P * cpApply Ky (R * Rᴴ) * P)).trace‖ ≤ (P * cpApply Ky (R * Rᴴ)).trace.re := by
  have hrew : P * cpApply Ky (R * Rᴴ) * P = ∑ α : Fin r, (P * (Ky α * R)) * (P * (Ky α * R))ᴴ := by
    unfold cpApply
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun α _ => ?_
    simp only [Matrix.conjTranspose_mul, hPh, Matrix.mul_assoc]
  rw [hrew, Matrix.mul_sum, Matrix.trace_sum]
  have h1 : ‖∑ α : Fin r, (X * ((P * (Ky α * R)) * (P * (Ky α * R))ᴴ)).trace‖ ≤
      ∑ α : Fin r, frobSq (P * (Ky α * R)) := by
    refine le_trans (norm_sum_le _ _) (Finset.sum_le_sum fun α _ => ?_)
    have hcyc : (X * ((P * (Ky α * R)) * (P * (Ky α * R))ᴴ)).trace =
        ((P * (Ky α * R))ᴴ * (X * (P * (Ky α * R)))).trace := by
      rw [← Matrix.mul_assoc, Matrix.trace_mul_comm]
    rw [hcyc]
    calc ‖((P * (Ky α * R))ᴴ * (X * (P * (Ky α * R)))).trace‖
        ≤ Real.sqrt (frobSq (P * (Ky α * R))) * Real.sqrt (frobSq (X * (P * (Ky α * R)))) :=
            norm_trace_conjTranspose_mul_le _ _
      _ ≤ Real.sqrt (frobSq (P * (Ky α * R))) * Real.sqrt (frobSq (P * (Ky α * R))) :=
            mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hX _)) (Real.sqrt_nonneg _)
      _ = frobSq (P * (Ky α * R)) := Real.mul_self_sqrt (frobSq_nonneg _)
  have h2 : ∑ α : Fin r, frobSq (P * (Ky α * R)) = (P * cpApply Ky (R * Rᴴ)).trace.re := by
    unfold cpApply
    simp only [Matrix.mul_sum, Matrix.trace_sum, Complex.re_sum]
    refine Finset.sum_congr rfl fun α _ => ?_
    rw [← trace_mul_conjTranspose_re_eq_frobSq]
    have hcyc : ((P * (Ky α * R)) * (P * (Ky α * R))ᴴ).trace =
        (P * (Ky α * (R * Rᴴ) * (Ky α)ᴴ)).trace := by
      calc ((P * (Ky α * R)) * (P * (Ky α * R))ᴴ).trace
          = ((P * (Ky α * R * Rᴴ * (Ky α)ᴴ)) * P).trace := by
              simp only [Matrix.conjTranspose_mul, hPh, Matrix.mul_assoc]
        _ = (P * (P * (Ky α * R * Rᴴ * (Ky α)ᴴ))).trace := Matrix.trace_mul_comm _ _
        _ = ((P * P) * (Ky α * R * Rᴴ * (Ky α)ᴴ)).trace := by simp only [Matrix.mul_assoc]
        _ = (P * (Ky α * (R * Rᴴ) * (Ky α)ᴴ)).trace := by rw [hPid]; simp only [Matrix.mul_assoc]
    rw [hcyc]
  linarith

/-- **Theorem 1(b.1) — Universal Quantitative `ε`-RS Rigidity Theorem (General Threshold `τ ∈ (0,1)`)**:
Directly connects `ε`-CPL (`Tr(E_y I_x(ρ)) ≤ ε` and `Tr(E_x I_y(ρ)) ≤ ε` for all `y ≠ x`),
trace preservation (`∑_z E_z = 1`), and the spectral-threshold operator inequalities
`1 - E_x ≥ (1 - τ)(1 - P_x)` and `E_x ≥ τ P_x` via `markov_psd_trace_bound`, proving
independently of Hilbert-space dimension `d` and spectral gap (with `δ := (M - 1) ε`):
`‖(X * (I_x(ρ) - P_x * Φ(ρ) * P_x)).trace‖ ≤ 2 √(δ / (1 - τ)) + δ / τ`.
This exhibits the exact `τ`-tradeoff: `τ = 1/2` achieves the optimal `O(√ε)` rate,
whereas `τ = 1 - √δ` trades rigidity rate to `O(ε^{1/4})` for `O(ε^{1/4})` projector orthogonality. -/
theorem universal_epsilon_rs_rigidity_general_tau {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x : Fin M) (P_x X R : Matrix (Fin d) (Fin d) ℂ) (ε τ : ℝ)
    (hX : IsLeftContraction X) (hPh : P_xᴴ = P_x) (hPid : P_x * P_x = P_x)
    (hτ0 : 0 < τ) (hτ1 : τ < 1)
    (hTP : instDualSum K 1 = 1)
    (hTr : (cpApply (K x) (R * Rᴴ)).trace.re ≤ 1)
    (hCPL_self : ∀ y ∈ Finset.univ.erase x,
      (cpDual (K y) 1 * cpApply (K x) (R * Rᴴ)).trace.re ≤ ε)
    (hCPL_cross : ∀ y ∈ Finset.univ.erase x,
      (cpDual (K x) 1 * cpApply (K y) (R * Rᴴ)).trace.re ≤ ε)
    (hLower : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v)
      (((1 - cpDual (K x) 1) - ((1 - τ : ℝ) : ℂ) • (1 - P_x)).mulVec v)).re)
    (hUpper : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v)
      ((cpDual (K x) 1 - (τ : ℂ) • P_x).mulVec v)).re) :
    let δ : ℝ := ((M - 1 : ℕ) : ℝ) * ε
    ‖(X * (cpApply (K x) (R * Rᴴ) - P_x * instSum K (R * Rᴴ) * P_x)).trace‖ ≤
      2 * Real.sqrt (δ / (1 - τ)) + δ / τ := by
  dsimp only
  set δ : ℝ := ((M - 1 : ℕ) : ℝ) * ε
  have h1mτ : 0 < 1 - τ := by linarith
  have hcard : ((Finset.univ.erase x).card : ℝ) = ((M - 1 : ℕ) : ℝ) := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ x), Finset.card_fin]
  -- Helper: lift markov_psd_trace_bound from rank-1 A*Aᴴ to any multi-Kraus CP output cpApply K_z (R*Rᴴ)
  have hMarkovCP : ∀ (A_op B_op : Matrix (Fin d) (Fin d) ℂ) (η : ℝ)
      (hPSD : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v) ((A_op - (η : ℂ) • B_op).mulVec v)).re)
      (Kz : Fin r → Matrix (Fin d) (Fin d) ℂ),
      η * (B_op * cpApply Kz (R * Rᴴ)).trace.re ≤ (A_op * cpApply Kz (R * Rᴴ)).trace.re := by
    intro A_op B_op η hPSD Kz
    have hsum_op : ∀ Q : Matrix (Fin d) (Fin d) ℂ,
        (Q * cpApply Kz (R * Rᴴ)).trace.re =
        ∑ α : Fin r, (Q * ((Kz α * R) * (Kz α * R)ᴴ)).trace.re := by
      intro Q
      unfold cpApply
      rw [Matrix.mul_sum, Matrix.trace_sum, Complex.re_sum]
      refine Finset.sum_congr rfl fun α _ => ?_
      simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [hsum_op B_op, hsum_op A_op, Finset.mul_sum]
    exact Finset.sum_le_sum fun α _ => markov_psd_trace_bound A_op B_op (Kz α * R) hPSD
  -- Step 1: Derive Tr((1 - P_x) I_x(ρ)) ≤ δ / (1 - τ) from hTP, hCPL_self, and hLower
  have hOneSubEx : 1 - cpDual (K x) 1 = ∑ y ∈ Finset.univ.erase x, cpDual (K y) 1 := by
    have hsum : cpDual (K x) 1 + ∑ y ∈ Finset.univ.erase x, cpDual (K y) 1 = 1 := by
      rw [Finset.add_sum_erase Finset.univ (fun y => cpDual (K y) 1) (Finset.mem_univ x)]
      exact hTP
    exact (eq_sub_of_add_eq' hsum).symm
  have hExSelf : ((1 - cpDual (K x) 1) * cpApply (K x) (R * Rᴴ)).trace.re ≤ δ := by
    rw [hOneSubEx, Matrix.sum_mul, Matrix.trace_sum, Complex.re_sum]
    calc ∑ y ∈ Finset.univ.erase x, (cpDual (K y) 1 * cpApply (K x) (R * Rᴴ)).trace.re
        ≤ ∑ _y ∈ Finset.univ.erase x, ε := Finset.sum_le_sum hCPL_self
      _ = ((Finset.univ.erase x).card : ℝ) * ε := by simp
      _ = δ := by rw [hcard]
  have hLeakSelf : ((1 - P_x) * cpApply (K x) (R * Rᴴ)).trace.re ≤ δ / (1 - τ) := by
    have hm := hMarkovCP (1 - cpDual (K x) 1) (1 - P_x) (1 - τ) hLower (K x)
    rw [le_div_iff₀ h1mτ]
    linarith
  -- Step 2: Derive ∑_{y ≠ x} Tr(P_x I_y(ρ)) ≤ δ / τ from hCPL_cross and hUpper
  have hLeakCross : ∑ y ∈ Finset.univ.erase x, (P_x * cpApply (K y) (R * Rᴴ)).trace.re ≤ δ / τ := by
    have hterm : ∀ y ∈ Finset.univ.erase x,
        (P_x * cpApply (K y) (R * Rᴴ)).trace.re ≤ ε / τ := by
      intro y hy
      have hm := hMarkovCP (cpDual (K x) 1) P_x τ hUpper (K y)
      have hc := hCPL_cross y hy
      rw [le_div_iff₀ hτ0]
      linarith
    calc ∑ y ∈ Finset.univ.erase x, (P_x * cpApply (K y) (R * Rᴴ)).trace.re
        ≤ ∑ _y ∈ Finset.univ.erase x, (ε / τ) := Finset.sum_le_sum hterm
      _ = ((Finset.univ.erase x).card : ℝ) * (ε / τ) := by simp
      _ = δ / τ := by rw [hcard]; ring
  -- Step 3: Combine gentle measurement bound and off-branch cross leakage via triangle inequality
  have hsplit : P_x * instSum K (R * Rᴴ) * P_x =
      P_x * cpApply (K x) (R * Rᴴ) * P_x +
      ∑ y ∈ Finset.univ.erase x, P_x * cpApply (K y) (R * Rᴴ) * P_x := by
    unfold instSum
    rw [Matrix.mul_sum, Matrix.sum_mul, ← Finset.add_sum_erase _ _ (Finset.mem_univ x)]
  have hdiff : cpApply (K x) (R * Rᴴ) - P_x * instSum K (R * Rᴴ) * P_x =
      (cpApply (K x) (R * Rᴴ) - P_x * cpApply (K x) (R * Rᴴ) * P_x) -
      ∑ y ∈ Finset.univ.erase x, P_x * cpApply (K y) (R * Rᴴ) * P_x := by
    rw [hsplit]; abel
  rw [hdiff, Matrix.mul_sub, Matrix.trace_sub]
  have h1 := cpApply_gentle_measurement_bound (K x) X P_x R (δ / (1 - τ)) hX hPh hPid hTr hLeakSelf
  have h2 : ‖(X * ∑ y ∈ Finset.univ.erase x, P_x * cpApply (K y) (R * Rᴴ) * P_x).trace‖ ≤ δ / τ := by
    rw [Matrix.mul_sum, Matrix.trace_sum]
    calc ‖∑ y ∈ Finset.univ.erase x, (X * (P_x * cpApply (K y) (R * Rᴴ) * P_x)).trace‖
        ≤ ∑ y ∈ Finset.univ.erase x, ‖(X * (P_x * cpApply (K y) (R * Rᴴ) * P_x)).trace‖ :=
            norm_sum_le _ _
      _ ≤ ∑ y ∈ Finset.univ.erase x, (P_x * cpApply (K y) (R * Rᴴ)).trace.re :=
            Finset.sum_le_sum fun y _ => cpApply_projected_leak_bound (K y) X P_x R hX hPh hPid
      _ ≤ δ / τ := hLeakCross
  have htri := norm_sub_le (X * (cpApply (K x) (R * Rᴴ) - P_x * cpApply (K x) (R * Rᴴ) * P_x)).trace
    (X * ∑ y ∈ Finset.univ.erase x, P_x * cpApply (K y) (R * Rᴴ) * P_x).trace
  linarith

/-- **Theorem 1(b.2) — Universal Quantitative `ε`-RS Rigidity Theorem (`τ = 1/2`, Arbitrary `d, M, r`)**:
Specializing `universal_epsilon_rs_rigidity_general_tau` at `τ = 1/2` (for the canonical
half-open spectral projector `P_x = 1_{(1/2, 1]}(E_x)`, obeying `1 - E_x ≥ (1/2)(1 - P_x)` and
`E_x ≥ (1/2) P_x`), **independently of dimension `d` and spectral gap**:
`‖(X * (I_x(ρ) - P_x * Φ(ρ) * P_x)).trace‖ ≤ 2 √(2 (M - 1) ε) + 2 (M - 1) ε`. -/
theorem universal_epsilon_rs_rigidity {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (x : Fin M) (P_x X R : Matrix (Fin d) (Fin d) ℂ) (ε : ℝ)
    (hX : IsLeftContraction X) (hPh : P_xᴴ = P_x) (hPid : P_x * P_x = P_x)
    (hTP : instDualSum K 1 = 1)
    (hTr : (cpApply (K x) (R * Rᴴ)).trace.re ≤ 1)
    (hCPL_self : ∀ y ∈ Finset.univ.erase x,
      (cpDual (K y) 1 * cpApply (K x) (R * Rᴴ)).trace.re ≤ ε)
    (hCPL_cross : ∀ y ∈ Finset.univ.erase x,
      (cpDual (K x) 1 * cpApply (K y) (R * Rᴴ)).trace.re ≤ ε)
    (hLower : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v)
      (((1 - cpDual (K x) 1) - ((1 / 2 : ℝ) : ℂ) • (1 - P_x)).mulVec v)).re)
    (hUpper : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v)
      ((cpDual (K x) 1 - ((1 / 2 : ℝ) : ℂ) • P_x).mulVec v)).re) :
    let δ : ℝ := ((M - 1 : ℕ) : ℝ) * ε
    ‖(X * (cpApply (K x) (R * Rᴴ) - P_x * instSum K (R * Rᴴ) * P_x)).trace‖ ≤
      2 * Real.sqrt (2 * δ) + 2 * δ := by
  dsimp only
  have hLower' : ∀ v : Fin d → ℂ, 0 ≤ (dotProduct (star v)
      (((1 - cpDual (K x) 1) - ((1 - (1 / 2 : ℝ) : ℝ) : ℂ) • (1 - P_x)).mulVec v)).re := by
    intro v
    rw [show (1 - (1 / 2 : ℝ) : ℝ) = 1 / 2 by norm_num]
    exact hLower v
  have hgen := universal_epsilon_rs_rigidity_general_tau K x P_x X R ε (1 / 2)
    hX hPh hPid (by norm_num) (by norm_num) hTP hTr hCPL_self hCPL_cross hLower' hUpper
  have h1 : ((M - 1 : ℕ) : ℝ) * ε / (1 - (1 / 2 : ℝ)) = 2 * (((M - 1 : ℕ) : ℝ) * ε) := by ring
  have h2 : ((M - 1 : ℕ) : ℝ) * ε / (1 / 2 : ℝ) = 2 * (((M - 1 : ℕ) : ℝ) * ε) := by ring
  dsimp only at hgen
  rw [h1, h2] at hgen
  linarith

/-- **Theorem 1(b.6) — Exact `√ε` Exponent Sharpness Witness on `ℂ²`**:
For the rotated dephasing Kraus operators `K₁(θ) = diag(cos θ, sin θ)` and
`K₂(θ) = diag(-sin θ, cos θ)` (`0 ≤ θ < π/4`, so `1_{(1/2, 1]}(E₁) = P₀`):
1. Cross-branch CPL contradiction probability is exact `ε(θ) = (1/4) sin²(2θ)`;
2. On the coherent probe `|+⟩⟨+|` and unitary test operator `σ_x`, the exact dual
   trace-norm deviation is `|sin(2θ)| / 2 = √(ε(θ))`, proving the `√ε` exponent in
   `universal_epsilon_rs_rigidity` is unimprovable. -/
theorem epsilon_rs_sqrt_sharpness_witness (θ : ℝ) :
    let K1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![(Real.cos θ : ℂ), (Real.sin θ : ℂ)]
    let K2 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![-(Real.sin θ : ℂ), (Real.cos θ : ℂ)]
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let sx : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
    let Pp : Matrix (Fin 2) (Fin 2) ℂ := !![(1/2 : ℂ), (1/2 : ℂ); (1/2 : ℂ), (1/2 : ℂ)]
    ((K2 * K1) * (K2 * K1)ᴴ).trace.re / 2 = (Real.sin (2 * θ)) ^ 2 / 4 ∧
    ‖(sx * (K1 * Pp * K1ᴴ - P0 * Pp * P0ᴴ)).trace‖ = |Real.sin (2 * θ)| / 2 := by
  dsimp only
  set c : ℝ := Real.cos θ
  set s : ℝ := Real.sin θ
  have h2 : Real.sin (2 * θ) = 2 * s * c := Real.sin_two_mul θ
  constructor
  · rw [trace_mul_conjTranspose_re_eq_frobSq]
    unfold frobSq
    simp [Matrix.mul_apply, Matrix.diagonal_apply, Fin.sum_univ_two, Complex.norm_real]
    rw [h2, mul_pow, mul_pow, sq_abs, sq_abs]; ring
  · have htr : (!![(0 : ℂ), 1; 1, 0] *
        (Matrix.diagonal ![(c : ℂ), (s : ℂ)] *
         !![(1/2 : ℂ), (1/2 : ℂ); (1/2 : ℂ), (1/2 : ℂ)] *
         (Matrix.diagonal ![(c : ℂ), (s : ℂ)])ᴴ -
         Matrix.diagonal ![(1 : ℂ), 0] *
         !![(1/2 : ℂ), (1/2 : ℂ); (1/2 : ℂ), (1/2 : ℂ)] *
         (Matrix.diagonal ![(1 : ℂ), 0])ᴴ)).trace =
        (((Real.sin (2 * θ) / 2 : ℝ) : ℂ)) := by
      rw [h2]
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.diagonal_apply,
        Fin.sum_univ_two, Complex.conj_ofReal]
      ring
    rw [htr, Complex.norm_real, Real.norm_eq_abs, abs_div, abs_two]

end OSTQD_MatrixQRF_RS
