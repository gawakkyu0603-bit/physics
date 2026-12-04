import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic

/-!
# OSTQD_TYPEIII_COMB.ModularCPLTradeoff

Formalization of the algebraic and finite-dimensional cores of Theorem 2
(Type `III_1` Tripartite Modular–CPL Dichotomy and Exact Centralizer Obstruction):

1. **Exact Tight Uniform Modular–CPL Trade-Off** (Theorem 2(c)):
   If a state `φ` assigns probabilities `p_x ≥ 0` summing to `1` across `M ≥ 1` outcomes,
   each effect obeys the norm-subunit bound `1 - μ_x ≤ δ_F`, and Banach-limit / group
   averaging onto the trivial centralizer `ℂ·1` gives `μ_x - p_x ≤ Δ_mod`, then
   unconditionally:
     `1 - 1 / M ≤ Δ_mod + δ_F`
   (saturated identically at `(Δ_mod, δ_F) = (0, 1 - 1 / M)` by the uniform replacer
   `E_x = (1 / M) • 1`).
2. **Exact Finite-Dimensional Centralizer Theorem** (Theorem 2(a) finite-dim prototype):
   For any sharp PVM `{P_x}` (`∑_x P_x = 1`) and any matrix `ρ` (representing a state
   `φ(A) = Tr(ρ A)`), if the unselective channel obeys `Φ*(P_x A P_y) = 0` for `x ≠ y`
   and `Tr(ρ Φ*(B)) = Tr(ρ B)` for all `B`, then `Tr(ρ P_x A) = Tr(ρ A P_x)` for all `A`
   and therefore `P_x ρ = ρ P_x` (i.e., `P_x` lies in the centralizer of `ρ`!).
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_TYPEIII_COMB

/-- Pigeonhole lemma: if `M ≥ 1` real numbers sum to `1`, at least one is `≤ 1 / M`. -/
theorem exists_prob_le_inv_M {M : ℕ} (hM : 0 < M) (p : Fin M → ℝ)
    (hsum : ∑ x : Fin M, p x = 1) :
    ∃ x : Fin M, p x ≤ 1 / (M : ℝ) := by
  by_contra hall
  push Not at hall
  have hlt : ∑ _x : Fin M, (1 / (M : ℝ)) < ∑ x : Fin M, p x := by
    apply Finset.sum_lt_sum_of_nonempty
    · exact Finset.univ_nonempty_iff.mpr ⟨⟨0, hM⟩⟩
    · intro x _
      exact hall x
  have hconst : ∑ _x : Fin M, (1 / (M : ℝ)) = 1 := by
    simp [Finset.sum_const]
    have hMne : (M : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.pos_iff_ne_zero.mp hM)
    field_simp [hMne]
  linarith

/-- **Tight Uniform Modular–CPL Trade-Off** (Theorem 2(c)):
    Under trivial centralizer `M_φ = ℂ·1`, Banach-limit averaging gives `μ_x - φ(E_x) ≤ Δ_mod`,
    while forward relative CPL gives `1 - μ_x ≤ δ_F`, forcing `1 - 1 / M ≤ Δ_mod + δ_F`. -/
theorem modular_cpl_uniform_tradeoff {M : ℕ} (hM : 0 < M)
    (p μ : Fin M → ℝ) (Δ_mod δ_F : ℝ)
    (hsum : ∑ x : Fin M, p x = 1)
    (hmod : ∀ x, μ x - p x ≤ Δ_mod)
    (hfwd : ∀ x, 1 - μ x ≤ δ_F) :
    1 - 1 / (M : ℝ) ≤ Δ_mod + δ_F := by
  obtain ⟨x, hx⟩ := exists_prob_le_inv_M hM p hsum
  have h1 := hmod x
  have h2 := hfwd x
  linarith

/-- Exact saturation of `modular_cpl_uniform_tradeoff` at `(Δ_mod, δ_F) = (0, 1 - 1 / M)`
    by the uniform constant effect `E_x = (1 / M) • 1`. -/
theorem modular_cpl_tradeoff_saturated {M : ℕ} (hM : 0 < M) :
    let p : Fin M → ℝ := fun _ => 1 / (M : ℝ)
    let μ : Fin M → ℝ := fun _ => 1 / (M : ℝ)
    let Δ_mod : ℝ := 0
    let δ_F : ℝ := 1 - 1 / (M : ℝ)
    (∑ x : Fin M, p x = 1) ∧
    (∀ x, μ x - p x ≤ Δ_mod) ∧
    (∀ x, 1 - μ x ≤ δ_F) ∧
    Δ_mod + δ_F = 1 - 1 / (M : ℝ) := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [Finset.sum_const]
    have hMne : (M : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.pos_iff_ne_zero.mp hM)
    field_simp [hMne]
  · intro _; linarith
  · intro _; linarith
  · ring

/-- **Exact Centralizer Identity for `φ`-Stationary Repeatable PVMs** (Theorem 2(a) core):
    If `{P_x}` is a resolution of the identity (`∑_x P_x = 1`), `Φ*` annihilates off-diagonal
    blocks `P_x A P_y` (`x ≠ y`), and `Tr(ρ Φ*(B)) = Tr(ρ B)` for all `B`, then
    `Tr(ρ (P_x A)) = Tr(ρ (A P_x))` for every `x` and every matrix `A`! -/
theorem stationary_repeatable_trace_centralizer {d M : ℕ}
    (P : Fin M → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ)
    (Φstar : Matrix (Fin d) (Fin d) ℂ → Matrix (Fin d) (Fin d) ℂ)
    (hsum : ∑ x : Fin M, P x = 1)
    (hoff : ∀ x y : Fin M, x ≠ y → ∀ A, Φstar (P x * A * P y) = 0)
    (hstat : ∀ B, (ρ * Φstar B).trace = (ρ * B).trace) :
    ∀ (x : Fin M) (A : Matrix (Fin d) (Fin d) ℂ),
      (ρ * (P x * A)).trace = (ρ * (A * P x)).trace := by
  intro x A
  have hkill : ∀ y : Fin M, x ≠ y → (ρ * (P x * A * P y)).trace = 0 := by
    intro y hne
    have h1 := hstat (P x * A * P y)
    rw [hoff x y hne A, mul_zero, Matrix.trace_zero] at h1
    exact h1.symm
  have hkill' : ∀ y : Fin M, y ≠ x → (ρ * (P y * A * P x)).trace = 0 := by
    intro y hne
    have h1 := hstat (P y * A * P x)
    rw [hoff y x hne A, mul_zero, Matrix.trace_zero] at h1
    exact h1.symm
  have hL : (ρ * (P x * A)).trace = (ρ * (P x * A * P x)).trace := by
    calc (ρ * (P x * A)).trace
        = (ρ * (P x * A * (∑ y : Fin M, P y))).trace := by rw [hsum, mul_one]
      _ = ∑ y : Fin M, (ρ * (P x * A * P y)).trace := by
          rw [Matrix.mul_sum, Matrix.mul_sum, Matrix.trace_sum]
      _ = (ρ * (P x * A * P x)).trace := by
          rw [Finset.sum_eq_single x]
          · intro y _ hyx; exact hkill y hyx.symm
          · intro hx; exact absurd (Finset.mem_univ x) hx
  have hR : (ρ * (A * P x)).trace = (ρ * (P x * A * P x)).trace := by
    calc (ρ * (A * P x)).trace
        = (ρ * ((∑ y : Fin M, P y) * A * P x)).trace := by rw [hsum, one_mul]
      _ = ∑ y : Fin M, (ρ * (P y * A * P x)).trace := by
          rw [Matrix.sum_mul, Matrix.sum_mul, Matrix.mul_sum, Matrix.trace_sum]
      _ = (ρ * (P x * A * P x)).trace := by
          rw [Finset.sum_eq_single x]
          · intro y _ hyx; exact hkill' y hyx
          · intro hx; exact absurd (Finset.mem_univ x) hx
  rw [hL, hR]

/-- From the trace centralizer identity `Tr(ρ P_x A) = Tr(ρ A P_x)` for all `A`,
    deduce the exact matrix commutation `P_x * ρ = ρ * P_x`! -/
theorem trace_centralizer_imp_commute {d : ℕ}
    (P ρ : Matrix (Fin d) (Fin d) ℂ)
    (htr : ∀ A : Matrix (Fin d) (Fin d) ℂ, (ρ * (P * A)).trace = (ρ * (A * P)).trace) :
    P * ρ = ρ * P := by
  ext i j
  let A : Matrix (Fin d) (Fin d) ℂ := Matrix.single j i (1 : ℂ)
  have h := htr A
  have h1 : (ρ * (P * A)).trace = (ρ * P) i j := by
    rw [← Matrix.mul_assoc]
    simp only [A, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Matrix.single_apply]
    rw [Finset.sum_eq_single i]
    · rw [Finset.sum_eq_single j]
      · simp
      · intro k _ hkj
        simp [hkj.symm]
      · intro hj; exact absurd (Finset.mem_univ j) hj
    · intro k _ hki
      apply Finset.sum_eq_zero
      intro l _
      simp [hki.symm]
    · intro hi; exact absurd (Finset.mem_univ i) hi
  have h2 : (ρ * (A * P)).trace = (P * ρ) i j := by
    rw [Matrix.trace_mul_comm ρ (A * P), Matrix.mul_assoc]
    simp only [A, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Matrix.single_apply]
    rw [Finset.sum_eq_single j]
    · rw [Finset.sum_eq_single i]
      · simp
      · intro k _ hki
        simp [hki.symm]
      · intro hi; exact absurd (Finset.mem_univ i) hi
    · intro k _ hkj
      apply Finset.sum_eq_zero
      intro l _
      simp [hkj.symm]
    · intro hj; exact absurd (Finset.mem_univ j) hj
  rw [h1, h2] at h
  exact h.symm

/-- Combined exact centralizer theorem: `P_x * ρ = ρ * P_x` for every outcome `x`. -/
theorem stationary_repeatable_pvm_commutes_with_state {d M : ℕ}
    (P : Fin M → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ)
    (Φstar : Matrix (Fin d) (Fin d) ℂ → Matrix (Fin d) (Fin d) ℂ)
    (hsum : ∑ x : Fin M, P x = 1)
    (hoff : ∀ x y : Fin M, x ≠ y → ∀ A, Φstar (P x * A * P y) = 0)
    (hstat : ∀ B, (ρ * Φstar B).trace = (ρ * B).trace) :
    ∀ x : Fin M, P x * ρ = ρ * P x := fun x =>
  trace_centralizer_imp_commute (P x) ρ (stationary_repeatable_trace_centralizer P ρ Φstar hsum hoff hstat x)

end OSTQD_TYPEIII_COMB
