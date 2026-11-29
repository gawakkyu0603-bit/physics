import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

/-!
# OSTQD_MatrixQRF_RS.ModularKraus

Theorem 2 — Bohr-Frequency Factorization of Branch-Wise Modular-Covariant Kraus Freedom
(`β ≠ 0`), Non-Degenerate-Gap Annihilation (`ω ≠ 0`) for Minimal Bohr-Adapted Kraus
Representations, Non-Minimal Probability-Splitting Counterexample, and Exact Survival in the
Zero-Frequency Centralizer (`ω = 0`) and Finite-Dimensional Tracial Analogue (`β = 0`):

- Exact diagonal modular unitary `modUnitary E t = diag(e^{-i E_k t})` and
  conjugation `Ad_{U(t)}(X) = U(t) * X * U(t)ᴴ`;
- **Bohr-Eigenoperator Covariance**: any matrix `K` supported solely on pairs `(a, b)`
  with `E a - E b = ω` transforms as `U(t) * K * U(t)ᴴ = e^{-i ω t} • K`, hence the
  rank-1 CP map `ρ ↦ K ρ Kᴴ` is strictly modular-covariant for all `t ∈ ℝ`;
- **Non-Degenerate-Gap `ω ≠ 0` Collapse (Minimal Bohr-Adapted Representations)**: when nonzero
  energy gaps are non-degenerate (`E a - E b = E c - E d ≠ 0 → a = c ∧ b = d`), every Bohr
  eigenoperator in `E_ω` (`ω ≠ 0`) is a scalar multiple of the unique matrix unit `E_{ab}`
  (reducing fixed-label `∏_ω U(r_ω)` freedom on minimal Bohr-adapted representations with
  `m_ω = r_ω = rank J_Φ^{(ω)}` linearly independent Kraus operators per sector to a `U(1)` phase);
- **Non-Minimal Probability-Splitting Freedom**: dropping minimality allows coefficient isometries
  `V_ω ∈ ℂ^{m_ω × r_ω}` (`V_ωᴴ V_ω = 1_{r_ω}`), witnessed by the 3-branch amplitude-damping
  refinement `{K₀, √p K₁, √(1-p) K₁}` at fixed labels `(0, -1, -1)` and `r_{-1} = 1`;
- **Zero-Frequency Centralizer (`ω = 0`) Immunity**: for any
  non-degenerate energy spectrum `E` on `d = 2`, the continuous `U(2)` Kraus rotation
  `K₁(θ) = cos θ P₀ + sin θ P₁`, `K₂(θ) = -sin θ P₀ + cos θ P₁` is strictly
  modular-covariant for all `t ∈ ℝ`, preserves the exact Layer-1 energy-dephasing
  channel identically, and continuously alters branch probabilities `cos² θ`;
- **Finite-Dimensional Tracial Analogue (`β = 0`, flat spectrum)**: when `E` is constant,
  `Ad_{U(t)} = id` for every matrix `K`, leaving the full `U(r)` Kraus orbit completely unrestricted.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixQRF_RS

/-- Diagonal modular unitary `U_E(t) = diag(exp(-i E_k t))`. -/
noncomputable def modUnitary {d : ℕ} (E : Fin d → ℝ) (t : ℝ) :
    Matrix (Fin d) (Fin d) ℂ :=
  Matrix.diagonal (fun k => Complex.exp (-(Complex.I * ((E k * t : ℝ) : ℂ))))

/-- Predicate asserting that `K` is a Bohr eigenoperator at frequency `ω`:
every nonzero entry `(a, b)` satisfies `E a - E b = ω`. -/
def IsBohrEigenOp {d : ℕ} (E : Fin d → ℝ) (ω : ℝ) (K : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  ∀ a b : Fin d, K a b ≠ 0 → E a - E b = ω

/-- Predicate asserting non-degenerate nonzero Bohr gaps for spectrum `E`. -/
def HasNonDegenerateGaps {d : ℕ} (E : Fin d → ℝ) : Prop :=
  ∀ a b c e : Fin d, E a - E b ≠ 0 → E a - E b = E c - E e → a = c ∧ b = e

/-- **Theorem 2(a)**: `modUnitary E t` is unitary (`Uᴴ U = 1`, `U Uᴴ = 1`). -/
theorem modUnitary_conjTranspose_mul {d : ℕ} (E : Fin d → ℝ) (t : ℝ) :
    (modUnitary E t)ᴴ * modUnitary E t = 1 := by
  ext i j
  simp only [modUnitary, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.diagonal_apply,
    Matrix.one_apply]
  rw [Finset.sum_eq_single i]
  · simp only [↓reduceIte]
    by_cases hij : i = j
    · subst hij
      simp only [↓reduceIte, Complex.star_def, ← Complex.exp_conj, ← Complex.exp_add]
      have harg : (starRingEnd ℂ) (-(Complex.I * ((E i * t : ℝ) : ℂ))) +
          -(Complex.I * ((E i * t : ℝ) : ℂ)) = 0 := by
        simp [Complex.conj_ofReal]
      rw [harg, Complex.exp_zero]
    · simp [hij]
  · intro k _ hki
    simp [hki]
  · intro hi
    exact absurd (Finset.mem_univ i) hi

/-- **Theorem 2(b) — Bohr-Eigenoperator Modular Action**:
If `K` is a Bohr eigenoperator at frequency `ω`, then
`U_E(t) * K * U_E(t)ᴴ = exp(-i ω t) • K` for all `t ∈ ℝ`. -/
theorem modUnitary_conj_bohrEigenOp {d : ℕ} (E : Fin d → ℝ) (ω t : ℝ)
    (K : Matrix (Fin d) (Fin d) ℂ) (hK : IsBohrEigenOp E ω K) :
    modUnitary E t * K * (modUnitary E t)ᴴ =
      Complex.exp (-(Complex.I * ((ω * t : ℝ) : ℂ))) • K := by
  ext a b
  simp only [modUnitary, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.diagonal_apply,
    Matrix.smul_apply, smul_eq_mul]
  -- Simplify double sum over diagonal matrices
  have hsum1 : ∑ k : Fin d, (∑ l : Fin d, (if a = l then Complex.exp (-(Complex.I * ((E a * t : ℝ) : ℂ))) else 0) * K l k) *
      star (if b = k then Complex.exp (-(Complex.I * ((E b * t : ℝ) : ℂ))) else 0) =
      Complex.exp (-(Complex.I * ((E a * t : ℝ) : ℂ))) * K a b *
        star (Complex.exp (-(Complex.I * ((E b * t : ℝ) : ℂ)))) := by
    rw [Finset.sum_eq_single b]
    · simp only [↓reduceIte]
      rw [Finset.sum_eq_single a]
      · simp
      · intro l _ hla; simp [Ne.symm hla]
      · intro ha; exact absurd (Finset.mem_univ a) ha
    · intro k _ hkb; simp [Ne.symm hkb]
    · intro hb; exact absurd (Finset.mem_univ b) hb
  rw [hsum1]
  by_cases hKab : K a b = 0
  · simp [hKab]
  · have hgap : E a - E b = ω := hK a b hKab
    rw [Complex.star_def, ← Complex.exp_conj]
    have hmul : Complex.exp (-(Complex.I * ((E a * t : ℝ) : ℂ))) * K a b *
        Complex.exp ((starRingEnd ℂ) (-(Complex.I * ((E b * t : ℝ) : ℂ)))) =
        Complex.exp (-(Complex.I * ((E a * t : ℝ) : ℂ)) +
          (starRingEnd ℂ) (-(Complex.I * ((E b * t : ℝ) : ℂ)))) * K a b := by
      rw [Complex.exp_add]; ring
    rw [hmul]
    congr 1
    congr 1
    simp only [map_neg, map_mul, Complex.conj_I, Complex.conj_ofReal]
    have hcast : ((ω * t : ℝ) : ℂ) = ((E a * t : ℝ) : ℂ) - ((E b * t : ℝ) : ℂ) := by
      rw [← hgap]; push_cast; ring
    rw [hcast]; ring

/-- **Theorem 2(c) — Modular Covariance of Bohr-Eigenoperator CP Branches**:
Every single-Kraus CP map `ρ ↦ K ρ Kᴴ` with `IsBohrEigenOp E ω K` commutes strictly
with modular flow `Ad_{U_E(t)}` for all `t ∈ ℝ` (the phase `e^{-i ω t}` cancels with its conjugate). -/
theorem bohrEigenOp_branch_modular_covariant {d : ℕ} (E : Fin d → ℝ) (ω t : ℝ)
    (K ρ : Matrix (Fin d) (Fin d) ℂ) (hK : IsBohrEigenOp E ω K) :
    K * (modUnitary E t * ρ * (modUnitary E t)ᴴ) * Kᴴ =
      modUnitary E t * (K * ρ * Kᴴ) * (modUnitary E t)ᴴ := by
  have hU : (modUnitary E t)ᴴ * modUnitary E t = 1 := modUnitary_conjTranspose_mul E t
  have hU' : modUnitary E t * (modUnitary E t)ᴴ = 1 := by
    ext i j
    simp only [modUnitary, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.diagonal_apply,
      Matrix.one_apply]
    rw [Finset.sum_eq_single i]
    · simp only [↓reduceIte]
      by_cases hij : i = j
      · subst hij
        simp only [↓reduceIte, Complex.star_def, ← Complex.exp_conj, ← Complex.exp_add]
        have harg : -(Complex.I * ((E i * t : ℝ) : ℂ)) +
            (starRingEnd ℂ) (-(Complex.I * ((E i * t : ℝ) : ℂ))) = 0 := by
          simp [Complex.conj_ofReal]
        rw [harg, Complex.exp_zero]
      · simp [hij, Ne.symm hij]
    · intro k _ hki; simp [Ne.symm hki]
    · intro hi; exact absurd (Finset.mem_univ i) hi
  have hconj := modUnitary_conj_bohrEigenOp E ω t K hK
  have hconjH : modUnitary E t * Kᴴ * (modUnitary E t)ᴴ =
      star (Complex.exp (-(Complex.I * ((ω * t : ℝ) : ℂ)))) • Kᴴ := by
    have h := congrArg Matrix.conjTranspose hconj
    simp only [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
      Matrix.conjTranspose_smul, Matrix.mul_assoc] at h
    simpa [Matrix.mul_assoc] using h
  have hphase : star (Complex.exp (-(Complex.I * ((ω * t : ℝ) : ℂ)))) *
      Complex.exp (-(Complex.I * ((ω * t : ℝ) : ℂ))) = 1 := by
    rw [Complex.star_def, ← Complex.exp_conj, ← Complex.exp_add]
    have harg : (starRingEnd ℂ) (-(Complex.I * ((ω * t : ℝ) : ℂ))) +
        -(Complex.I * ((ω * t : ℝ) : ℂ)) = 0 := by
      simp [Complex.conj_ofReal]
    rw [harg, Complex.exp_zero]
  -- Rewrite RHS = (U K Uᴴ) (U ρ Uᴴ) (U Kᴴ Uᴴ) = |c|² K (U ρ Uᴴ) Kᴴ!
  have hRHS : modUnitary E t * (K * ρ * Kᴴ) * (modUnitary E t)ᴴ =
      (modUnitary E t * K * (modUnitary E t)ᴴ) *
      (modUnitary E t * ρ * (modUnitary E t)ᴴ) *
      (modUnitary E t * Kᴴ * (modUnitary E t)ᴴ) := by
    simp only [Matrix.mul_assoc]
    have h1 : (modUnitary E t)ᴴ * (modUnitary E t * (ρ * ((modUnitary E t)ᴴ * (modUnitary E t * (Kᴴ * (modUnitary E t)ᴴ))))) =
        ρ * (Kᴴ * (modUnitary E t)ᴴ) := by
      rw [← Matrix.mul_assoc (modUnitary E t)ᴴ, hU, Matrix.one_mul]
      rw [← Matrix.mul_assoc (modUnitary E t)ᴴ, hU, Matrix.one_mul]
    rw [h1]
  rw [hRHS, hconj, hconjH, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, smul_smul,
    hphase, one_smul]

/-- **Theorem 2(d) — Chaotic Non-Degenerate-Gap `ω ≠ 0` One-Dimensionality**:
If `E` has non-degenerate nonzero gaps and `ω = E a₀ - E b₀ ≠ 0`, then EVERY Bohr
eigenoperator `K ∈ E_ω` vanishes away from the single entry `(a₀, b₀)` (so `dim E_ω = 1`,
killing all continuous `U(r_ω)` mixing freedom on inelastic jumps). -/
theorem nondeg_gap_bohr_space_one_dim {d : ℕ} (E : Fin d → ℝ)
    (hND : HasNonDegenerateGaps E) (a0 b0 : Fin d) (hω : E a0 - E b0 ≠ 0)
    (K : Matrix (Fin d) (Fin d) ℂ) (hK : IsBohrEigenOp E (E a0 - E b0) K) :
    ∀ a b : Fin d, (a ≠ a0 ∨ b ≠ b0) → K a b = 0 := by
  intro a b hne
  by_contra hnz
  have heq : E a - E b = E a0 - E b0 := hK a b hnz
  have hpair := hND a0 b0 a b hω heq.symm
  rcases hne with ha | hb
  · exact ha hpair.1.symm
  · exact hb hpair.2.symm

/-- **Theorem 2(e) — Zero-Frequency Centralizer (`ω = 0`) Continuous `U(2)` Freedom**:
For ANY two-level spectrum `E : Fin 2 → ℝ` (even strictly non-degenerate `E 0 ≠ E 1`),
the continuous Kraus rotation `K₁(θ) = diag(cos θ, sin θ)`, `K₂(θ) = diag(-sin θ, cos θ)`
lies strictly in the `ω = 0` modular centralizer (strictly modular-covariant for all `t`),
preserves the exact Layer-1 energy-dephasing channel identically, and yields continuously
varying single-trial Born weight `cos² θ` on `|0⟩⟨0|`. -/
theorem centralizer_zero_freq_continuous_freedom (E : Fin 2 → ℝ) (θ t : ℝ)
    (ρ : Matrix (Fin 2) (Fin 2) ℂ) :
    let K1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![(Real.cos θ : ℂ), (Real.sin θ : ℂ)]
    let K2 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![-(Real.sin θ : ℂ), (Real.cos θ : ℂ)]
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    IsBohrEigenOp E 0 K1 ∧
    IsBohrEigenOp E 0 K2 ∧
    (K1 * ρ * K1ᴴ + K2 * ρ * K2ᴴ = P0 * ρ * P0ᴴ + P1 * ρ * P1ᴴ) ∧
    (K1 * (modUnitary E t * ρ * (modUnitary E t)ᴴ) * K1ᴴ =
      modUnitary E t * (K1 * ρ * K1ᴴ) * (modUnitary E t)ᴴ) ∧
    ((K1ᴴ * K1 * P0).trace = ((Real.cos θ) ^ 2 : ℂ)) := by
  dsimp only
  set c : ℝ := Real.cos θ
  set s : ℝ := Real.sin θ
  have hcs_r : c ^ 2 + s ^ 2 = 1 := Real.cos_sq_add_sin_sq θ
  have hcs : ((c : ℂ) ^ 2) + ((s : ℂ) ^ 2) = 1 := by exact_mod_cast hcs_r
  have hB1 : IsBohrEigenOp E 0 (Matrix.diagonal ![(c : ℂ), (s : ℂ)]) := by
    intro a b hne
    by_cases hab : a = b
    · subst hab; simp
    · simp [hab] at hne
  have hB2 : IsBohrEigenOp E 0 (Matrix.diagonal ![-(s : ℂ), (c : ℂ)]) := by
    intro a b hne
    by_cases hab : a = b
    · subst hab; simp
    · simp [hab] at hne
  refine ⟨hB1, hB2, ?_, bohrEigenOp_branch_modular_covariant E 0 t _ ρ hB1, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two, Complex.conj_ofReal]
    · linear_combination (ρ 0 0) * hcs
    · ring
    · ring
    · linear_combination (ρ 1 1) * hcs
  · simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, Complex.conj_ofReal]
    ring

/-- **Theorem 2(f) — Finite-Dimensional Tracial Analogue (`β = 0`, Flat Spectrum)**:
When the spectrum `E` is flat (`∀ k, E k = E₀`), every operator `K` is a `ω = 0` Bohr
eigenoperator and modular conjugation acts as the identity on all of `M_d(ℂ)`. -/
theorem tracial_limit_trivial_modular_flow {d : ℕ} (E0 t : ℝ)
    (K : Matrix (Fin d) (Fin d) ℂ) :
    IsBohrEigenOp (fun _ : Fin d => E0) 0 K ∧
    modUnitary (fun _ : Fin d => E0) t * K * (modUnitary (fun _ : Fin d => E0) t)ᴴ = K := by
  have hB : IsBohrEigenOp (fun _ : Fin d => E0) 0 K := by
    intro a b _; ring
  refine ⟨hB, ?_⟩
  rw [modUnitary_conj_bohrEigenOp (fun _ => E0) 0 t K hB]
  simp

/-- **Theorem 2(g) — Non-Minimal Bohr-Covariant Probability-Splitting Counterexample**:
For the 2-level amplitude-damping channel with `E = ![0, 1]` and `γ ∈ [0, 1]`,
`K₀ = diag(1, √(1 - γ))` (`ω = 0`) and `K₁ = √γ |0⟩⟨1|` (`ω = -1`, sector Choi rank `r_{-1} = 1`),
the non-minimal 3-branch family `{K₀, √p K₁, √(1 - p) K₁}` (`0 ≤ p ≤ 1`) preserves branch count `3`,
fixed Bohr labels `(0, -1, -1)`, branch-wise modular covariance for all `t ∈ ℝ`, and the exact
total channel, while continuously varying the second-branch probability `⟨1|L₁ᴴ L₁|1⟩ = γ p` on
`|1⟩⟨1|`. Hence the `∏_ω U(r_ω)` and phase-only `ω ≠ 0` classification of Theorem 2(a,b) strictly
requires minimal Bohr-adapted Kraus representations (`m_ω = r_ω`). -/
theorem nonminimal_bohr_kraus_prob_split_freedom
    (γ p t : ℝ) (hγ0 : 0 ≤ γ) (hp0 : 0 ≤ p) (hp1 : p ≤ 1)
    (ρ : Matrix (Fin 2) (Fin 2) ℂ) :
    let E : Fin 2 → ℝ := ![0, 1]
    let K0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![(1 : ℂ), (Real.sqrt (1 - γ) : ℂ)]
    let K1 : Matrix (Fin 2) (Fin 2) ℂ := !![(0 : ℂ), (Real.sqrt γ : ℂ); 0, 0]
    let L1 : Matrix (Fin 2) (Fin 2) ℂ := (Real.sqrt p : ℂ) • K1
    let L2 : Matrix (Fin 2) (Fin 2) ℂ := (Real.sqrt (1 - p) : ℂ) • K1
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    IsBohrEigenOp E 0 K0 ∧
    IsBohrEigenOp E (-1) L1 ∧
    IsBohrEigenOp E (-1) L2 ∧
    (L1 * (modUnitary E t * ρ * (modUnitary E t)ᴴ) * L1ᴴ =
      modUnitary E t * (L1 * ρ * L1ᴴ) * (modUnitary E t)ᴴ) ∧
    (K0 * ρ * K0ᴴ + L1 * ρ * L1ᴴ + L2 * ρ * L2ᴴ = K0 * ρ * K0ᴴ + K1 * ρ * K1ᴴ) ∧
    ((L1ᴴ * L1 * P1).trace = ((γ * p : ℝ) : ℂ)) := by
  dsimp only
  have h1mp : 0 ≤ 1 - p := by linarith
  have hB0 : IsBohrEigenOp (![0, 1] : Fin 2 → ℝ) 0
      (Matrix.diagonal ![(1 : ℂ), (Real.sqrt (1 - γ) : ℂ)]) := by
    intro a b hne
    by_cases hab : a = b
    · subst hab; simp
    · simp [hab] at hne
  have hB1 : IsBohrEigenOp (![0, 1] : Fin 2 → ℝ) (-1)
      ((Real.sqrt p : ℂ) • (!![(0 : ℂ), (Real.sqrt γ : ℂ); 0, 0])) := by
    intro a b hne
    fin_cases a <;> fin_cases b <;> simp at hne ⊢
  have hB2 : IsBohrEigenOp (![0, 1] : Fin 2 → ℝ) (-1)
      ((Real.sqrt (1 - p) : ℂ) • (!![(0 : ℂ), (Real.sqrt γ : ℂ); 0, 0])) := by
    intro a b hne
    fin_cases a <;> fin_cases b <;> simp at hne ⊢
  have hp_sq : ((Real.sqrt p : ℂ) * (Real.sqrt p : ℂ)) = (p : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt hp0
  have h1mp_sq : ((Real.sqrt (1 - p) : ℂ) * (Real.sqrt (1 - p) : ℂ)) = ((1 - p : ℝ) : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt h1mp
  have hγ_sq : ((Real.sqrt γ : ℂ) * (Real.sqrt γ : ℂ)) = (γ : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt hγ0
  refine ⟨hB0, hB1, hB2, bohrEigenOp_branch_modular_covariant _ (-1) t _ ρ hB1, ?_, ?_⟩
  · set K1 : Matrix (Fin 2) (Fin 2) ℂ := !![(0 : ℂ), (Real.sqrt γ : ℂ); 0, 0]
    have hsplit : ((Real.sqrt p : ℂ) • K1) * ρ * ((Real.sqrt p : ℂ) • K1)ᴴ +
        ((Real.sqrt (1 - p) : ℂ) • K1) * ρ * ((Real.sqrt (1 - p) : ℂ) • K1)ᴴ =
        K1 * ρ * K1ᴴ := by
      simp only [Matrix.conjTranspose_smul, Complex.star_def, Complex.conj_ofReal,
        Matrix.smul_mul, Matrix.mul_smul, smul_smul, ← add_smul, hp_sq, h1mp_sq]
      rw [show (p : ℂ) + ((1 - p : ℝ) : ℂ) = 1 by push_cast; ring, one_smul]
    rw [add_assoc, hsplit]
  · simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_two, Complex.conj_ofReal]
    calc (Real.sqrt p : ℂ) * (Real.sqrt γ : ℂ) * ((Real.sqrt p : ℂ) * (Real.sqrt γ : ℂ))
        = ((Real.sqrt γ : ℂ) * (Real.sqrt γ : ℂ)) * ((Real.sqrt p : ℂ) * (Real.sqrt p : ℂ)) := by ring
      _ = (γ : ℂ) * (p : ℂ) := by rw [hγ_sq, hp_sq]

/-- **Theorem 2(h) — Branch-Local `U(1)` Phase Invariance of Rank-1 CP Branches**:
Multiplying any Kraus operator `K` by an independent phase `e^{i θ}` leaves the rank-1 CP branch
map `ρ ↦ K ρ Kᴴ` identically invariant for every `ρ`. Consequently, on a minimal Bohr-adapted
Kraus list of size `r_ω` in sector `ω`, the subgroup `U(1)^{r_ω}` of branch-local phases preserves
every fixed-label CP branch, so the operationally distinguishable fixed-label CP-branch orbit is
`U(r_ω) / U(1)^{r_ω}` of real dimension `r_ω² - r_ω` (distinct from the Kraus-list group `U(r_ω)`
of dimension `r_ω²` and `PU(r_ω)` of dimension `r_ω² - 1`). -/
theorem branch_phase_leaves_cp_branch_invariant {d : ℕ}
    (θ : ℝ) (K ρ : Matrix (Fin d) (Fin d) ℂ) :
    let K' : Matrix (Fin d) (Fin d) ℂ := Complex.exp (Complex.I * (θ : ℂ)) • K
    K' * ρ * K'ᴴ = K * ρ * Kᴴ := by
  dsimp only
  have hphase : star (Complex.exp (Complex.I * (θ : ℂ))) * Complex.exp (Complex.I * (θ : ℂ)) = 1 := by
    rw [Complex.star_def, ← Complex.exp_conj, ← Complex.exp_add]
    have harg : (starRingEnd ℂ) (Complex.I * (θ : ℂ)) + Complex.I * (θ : ℂ) = 0 := by
      simp [Complex.conj_ofReal]
    rw [harg, Complex.exp_zero]
  simp only [Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hphase, one_smul]

/-- **Theorem 2(i) — Energy-Spectrum Non-Degeneracy vs. Degenerate Zero-Frequency Commutant `E_0`**:
1. If `E` has a strictly non-degenerate energy spectrum (`Function.Injective E`), every `ω = 0`
   Bohr eigenoperator `K` is strictly diagonal (`a ≠ b → K a b = 0`), giving `dim E_0 = d`.
2. Conversely, if `E a = E b` for some `a ≠ b`, the off-diagonal matrix unit `E_{ab}` lies in `E_0`
   (raising `dim E_0 = ∑_E m_E² > d`).
3. Moreover, a flat spectrum `E k = E0` vacuously satisfies `HasNonDegenerateGaps E` while having
   `E_0 = M_d(ℂ)` (`dim E_0 = d²`), showing non-degenerate nonzero Bohr gaps alone do not imply
   `dim E_0 = d` without energy-level non-degeneracy. -/
theorem zero_freq_commutant_nondeg_iff_diagonal {d : ℕ} (E : Fin d → ℝ) :
    (Function.Injective E → ∀ K : Matrix (Fin d) (Fin d) ℂ, IsBohrEigenOp E 0 K →
      ∀ a b : Fin d, a ≠ b → K a b = 0) ∧
    (∀ a b : Fin d, a ≠ b → E a = E b →
      let Eab : Matrix (Fin d) (Fin d) ℂ := fun i j => if i = a ∧ j = b then 1 else 0
      IsBohrEigenOp E 0 Eab ∧ Eab a b ≠ 0) ∧
    (∀ E0 : ℝ, HasNonDegenerateGaps (fun _ : Fin d => E0)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro hinj K hK a b hne
    by_contra hnz
    have hsub : E a - E b = 0 := hK a b hnz
    exact hne (hinj (sub_eq_zero.mp hsub))
  · intro a b _ hab
    dsimp only
    refine ⟨?_, by simp⟩
    intro i j hne
    by_cases h : i = a ∧ j = b
    · rw [h.1, h.2, hab, sub_self]
    · simp [h] at hne
  · intro E0 a b c e hne
    exact absurd (sub_self E0) hne

end OSTQD_MatrixQRF_RS
