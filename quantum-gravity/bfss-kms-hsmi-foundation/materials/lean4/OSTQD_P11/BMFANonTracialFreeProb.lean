import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_P11.BMFANonTracialFreeProb

Machine-checked algebraic, combinatorial, matrix-analytic, and free-probabilistic cores for
Theorem 2 and the non-tracial KMS / static `(L0)` obstruction theorem:
1. 16-supercharge fermion-inclusive degree conservation law (`q + 2p + f ≤ n + 1`,
   `q + p + f ≤ 2⌊n/2⌋ + 1`) and commutator-tree factorial bound `W₁(n) ≤ ((d-1) C_H)^n n!`.
2. Monotone-majorized Dyck Carleman-Berezanskii comparison, sub-Gaussian MGF convergence, and
   entire (`k!`) alongside finite-radius (`(2k)!`) Nelson analytic-vector summability.
3. Exact Speicher symmetric free-cumulant inversion (`κ₄, κ₆, κ₈`): Wigner semicircle vanishing,
   standard Gaussian linked-chord values (`κ₆ = 4`), all-finite-`N` Harer-Zagier `(L0)` No-Go,
   and two-sided Speicher constants.
4. Noncommutative spectral-theorem proof of quartic trace convexity `Re Tr(4 X² Y² + 2 X Y X Y) ≥ 0`
   contrasted with the explicit `2 × 2` complex Pauli non-convexity witness (`λ_min = -8`) for
   Yang-Mills commutator potentials and Austing-Wheater Jacobian divergence thresholds.
5. All-`N` Kostant spinor Majorana operator norm `√(2 - 3/(2N) - 1/(2N²))` (`SU(N)` vs `U(N)`),
   positive analytic-strip convergence & Carleman obstruction under static `(L0)`, and loop-space
   contraction moment dominance.
-/

open scoped BigOperators Matrix
open Filter Topology

namespace OSTQD_P11.BMFANonTracialFreeProb

/-! ### 1. 16-Supercharge Fermion-Inclusive Degree Law and Commutator Tree Bound -/

/-- Exact single-step degree transition `(q, p, f) → (q', p', f')` produced by `ad_{H_BFSS}`
acting by derivation on bosonic coordinates `X` (`q`), momenta `P` (`p`), and 16 Majorana
fermions `Θ` (`f`). -/
inductive BFSSCommutatorStep : ℕ × ℕ × ℕ → ℕ × ℕ × ℕ → Prop
  | kin (q p f : ℕ) : BFSSCommutatorStep (q + 1, p, f) (q, p + 1, f)
  | ym (q p f : ℕ) : BFSSCommutatorStep (q, p + 1, f) (q + 3, p, f)
  | yukP (q p f : ℕ) : BFSSCommutatorStep (q, p + 1, f) (q, p, f + 2)
  | yukF (q p f : ℕ) : BFSSCommutatorStep (q, p, f + 1) (q + 1, p, f + 1)

/-- Reachability of degree triple `(q, p, f)` in `ad_{H_BFSS}^n(X_I)` after `n` derivation steps
and `k` canonical Weyl (`[P, X] = -i`) or Clifford (`{Θ, Θ} = 1`) contractions starting from
the initial bosonic coordinate `(1, 0, 0)`. Setting `k = 0` recovers the uncontracted free
derivation tree; arbitrary `k : ℕ` covers the full canonical operator algebra (and Gauss-law
generators `G_a ~ XP + Θ²` preserve `(q, p, f)` identically). -/
inductive BFSSReachable : ℕ → ℕ → ℕ × ℕ × ℕ → Prop
  | base : BFSSReachable 0 0 (1, 0, 0)
  | step {n k : ℕ} {s t : ℕ × ℕ × ℕ} :
      BFSSReachable n k s → BFSSCommutatorStep s t → BFSSReachable (n + 1) k t
  | contractXP {n k q p f : ℕ} :
      BFSSReachable n k (q + 1, p + 1, f) → BFSSReachable n (k + 1) (q, p, f)
  | contractFF {n k q p f : ℕ} :
      BFSSReachable n k (q, p, f + 2) → BFSSReachable n (k + 1) (q, p, f)

/-- 16-Supercharge fermion-inclusive exact weighted degree conservation law (valid across both
uncontracted derivation trees `k = 0` and arbitrary interleaved canonical Weyl `[P, X] = -i` /
Clifford `{Θ, Θ} = 1` contractions `k : ℕ`): every monomial occurring in `ad_{H_BFSS}^n(X_I)`
obeys `2q + 4p + 3f + 6k = 2n + 2`, even fermion parity `f % 2 = 0`, and consequently
`2q + 4p + 3f ≤ 2n + 2`, `q + 2p + f ≤ n + 1`, and `q + 2p ≤ n + 1`. -/
theorem bfss_16f_fermion_inclusive_degree_law {n k q p f : ℕ}
    (h : BFSSReachable n k (q, p, f)) :
    2 * q + 4 * p + 3 * f + 6 * k = 2 * n + 2 ∧
    f % 2 = 0 ∧
    q + 2 * p + f ≤ n + 1 ∧
    q + 2 * p ≤ n + 1 := by
  have hgen : ∀ m c : ℕ, ∀ s : ℕ × ℕ × ℕ, BFSSReachable m c s →
      2 * s.1 + 4 * s.2.1 + 3 * s.2.2 + 6 * c = 2 * m + 2 ∧ s.2.2 % 2 = 0 := by
    intro m c s hs
    induction hs with
    | base =>
        dsimp
        omega
    | step _ hstep ih =>
        cases hstep <;> dsimp at ih ⊢ <;> omega
    | contractXP _ ih =>
        dsimp at ih ⊢
        omega
    | contractFF _ ih =>
        dsimp at ih ⊢
        omega
  obtain ⟨hdeg, hfeven⟩ := hgen n k (q, p, f) h
  dsimp at hdeg hfeven
  exact ⟨hdeg, hfeven, by omega, by omega⟩

/-- Parity-refined total word-length bound for `ad_{H_BFSS}^n(X_I)` under arbitrary canonical
Weyl-Clifford contractions `k : ℕ`: every reachable triple satisfies `q + p + f ≤ 2 * (n / 2) + 1`
(combining the exact contracted grading `2q + 4p + 3f + 6k = 2n + 2`, `f % 2 = 0`, and uncontracted
bosonic momentum parity `k = 0 → f = 0 → p % 2 = n % 2`). -/
theorem bfss_16f_total_degree_parity_bound {n k q p f : ℕ}
    (h : BFSSReachable n k (q, p, f)) :
    q + p + f ≤ 2 * (n / 2) + 1 := by
  have hgen : ∀ m c : ℕ, ∀ s : ℕ × ℕ × ℕ, BFSSReachable m c s →
      2 * s.1 + 4 * s.2.1 + 3 * s.2.2 + 6 * c = 2 * m + 2 ∧
      s.2.2 % 2 = 0 ∧
      (c = 0 → s.2.2 = 0 → s.2.1 % 2 = m % 2) := by
    intro m c s hs
    induction hs with
    | base =>
        dsimp
        refine ⟨by omega, by omega, fun _ _ => by omega⟩
    | step _ hstep ih =>
        cases hstep <;> dsimp at ih ⊢ <;>
          exact ⟨by omega, by omega, fun hc hf => by have := ih.2.2 hc; omega⟩
    | contractXP _ ih =>
        dsimp at ih ⊢
        exact ⟨by omega, by omega, fun hc => by omega⟩
    | contractFF _ ih =>
        dsimp at ih ⊢
        exact ⟨by omega, by omega, fun hc => by omega⟩
  obtain ⟨hdeg, hfeven, hp⟩ := hgen n k (q, p, f) h
  dsimp at hdeg hfeven hp
  by_cases hk : k = 0
  · by_cases hf : f = 0
    · have hpm := hp hk hf
      omega
    · omega
  · omega

/-- Commutator-tree `ℓ¹` factorial upper bound (abstract recurrence core): taking the step bound
`hW_step : ∀ n, W (n + 1) ≤ C_H * ((d - 1) * n + 1) * W n` as an input hypothesis (the
matrix-algebra derivation of `C = 48` on un-reordered BFSS products is analytical), `W 0 = 1`
and `W n ≥ 0` imply `W n ≤ ((d - 1) * C_H) ^ n * n!` for every `n ∈ ℕ` (`δ_tree = 1`). -/
theorem commutator_tree_factorial_bound (d : ℕ) (hd : 2 ≤ d) (C_H : ℝ) (hC : 0 ≤ C_H)
    (W : ℕ → ℝ) (hW0 : W 0 = 1)
    (hW_nonneg : ∀ n, 0 ≤ W n)
    (hW_step : ∀ n, W (n + 1) ≤ C_H * (((d - 1 : ℕ) : ℝ) * (n : ℝ) + 1) * W n) :
    ∀ n : ℕ, W n ≤ (((d - 1 : ℕ) : ℝ) * C_H) ^ n * (Nat.factorial n : ℝ) := by
  intro n
  induction n with
  | zero => simp [hW0]
  | succ k ih =>
      have hd1 : (1 : ℝ) ≤ ((d - 1 : ℕ) : ℝ) := by
        have : 1 ≤ d - 1 := by omega
        exact_mod_cast this
      have hfac : ((d - 1 : ℕ) : ℝ) * (k : ℝ) + 1 ≤ ((d - 1 : ℕ) : ℝ) * ((k : ℝ) + 1) := by
        nlinarith
      have hstep1 : W (k + 1) ≤
          (C_H * (((d - 1 : ℕ) : ℝ) * ((k : ℝ) + 1))) * W k := by
        calc W (k + 1)
            ≤ C_H * (((d - 1 : ℕ) : ℝ) * (k : ℝ) + 1) * W k := hW_step k
          _ ≤ C_H * (((d - 1 : ℕ) : ℝ) * ((k : ℝ) + 1)) * W k := by
              have h1 : C_H * (((d - 1 : ℕ) : ℝ) * (k : ℝ) + 1) ≤
                  C_H * (((d - 1 : ℕ) : ℝ) * ((k : ℝ) + 1)) :=
                mul_le_mul_of_nonneg_left hfac hC
              exact mul_le_mul_of_nonneg_right h1 (hW_nonneg k)
      calc W (k + 1)
          ≤ C_H * (((d - 1 : ℕ) : ℝ) * ((k : ℝ) + 1)) * W k := hstep1
        _ ≤ C_H * (((d - 1 : ℕ) : ℝ) * ((k : ℝ) + 1)) *
              ((((d - 1 : ℕ) : ℝ) * C_H) ^ k * (Nat.factorial k : ℝ)) := by
              exact mul_le_mul_of_nonneg_left ih (by positivity)
        _ = (((d - 1 : ℕ) : ℝ) * C_H) ^ (k + 1) * (Nat.factorial (k + 1) : ℝ) := by
              rw [pow_succ, Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one]
              ring

/-! ### 2. Dyck-Path Carleman-Berezanskii Comparison, Sub-Gaussian MGF, and Nelson Vectors -/

/-- Dyck-path Carleman-Berezanskii scalar comparison: directly assuming the pointwise bound
`hdyck : ∀ n, m (n + 1) ^ (1 / (2 * (n + 1))) ≤ 2 * b (n + 1)` (note that the weaker prefix-max
bound `max_{j ≤ n} b_j` alone is refuted by oscillating sequences such as
`b_{2j-1} = exp(j²), b_{2j} = 1`), the Carleman partial sums dominate half the Berezanskii
partial sums. -/
theorem dyck_carleman_berezanskii_comparison (m b : ℕ → ℝ)
    (hm : ∀ n, 0 < m (n + 1)) (hb : ∀ n, 0 < b (n + 1))
    (hdyck : ∀ n, (m (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹) ≤ 2 * b (n + 1)) :
    ∀ N : ℕ, (1 / 2 : ℝ) * ∑ n ∈ Finset.range N, (b (n + 1))⁻¹ ≤
      ∑ n ∈ Finset.range N, ((m (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹))⁻¹ := by
  intro N
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro n _
  have hmp : 0 < (m (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹) := Real.rpow_pos_of_pos (hm n) _
  have hinv : (2 * b (n + 1))⁻¹ ≤ ((m (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹))⁻¹ :=
    (inv_le_inv₀ (by linarith [hb n]) hmp).mpr (hdyck n)
  calc (1 / 2 : ℝ) * (b (n + 1))⁻¹
      = (2 * b (n + 1))⁻¹ := by ring
    _ ≤ ((m (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹))⁻¹ := hinv

/-- Sub-Gaussian moment-generating-function bound from factorial moment control:
if `0 ≤ p k ≤ A ^ (2 * k) * k!` for all `k`, then for every `0 ≤ c < A⁻²`, the series
`∑' k, c^k * p k / k!` is summable and bounded by `(1 - c * A²)⁻¹`. -/
theorem subgaussian_mgf_from_factorial_moments (p : ℕ → ℝ) (A c : ℝ)
    (hA : 0 < A) (hc0 : 0 ≤ c) (hc : c * A ^ 2 < 1)
    (hp0 : ∀ k, 0 ≤ p k) (hp : ∀ k, p k ≤ A ^ (2 * k) * (Nat.factorial k : ℝ)) :
    Summable (fun k : ℕ => c ^ k * p k / (Nat.factorial k : ℝ)) ∧
    (∑' k : ℕ, c ^ k * p k / (Nat.factorial k : ℝ)) ≤ (1 - c * A ^ 2)⁻¹ := by
  set r := c * A ^ 2
  have hr0 : 0 ≤ r := by positivity
  have hgeom : Summable (fun k : ℕ => r ^ k) := summable_geometric_of_lt_one hr0 hc
  have hterm : ∀ k : ℕ, c ^ k * p k / (Nat.factorial k : ℝ) ≤ r ^ k := by
    intro k
    have hfk : (0 : ℝ) < (Nat.factorial k : ℝ) := by exact_mod_cast Nat.factorial_pos k
    rw [div_le_iff₀ hfk]
    have hrk : r ^ k = c ^ k * A ^ (2 * k) := by
      dsimp [r]; rw [mul_pow, ← pow_mul, mul_comm 2 k]
    rw [hrk]
    have hmul : c ^ k * p k ≤ c ^ k * (A ^ (2 * k) * (Nat.factorial k : ℝ)) :=
      mul_le_mul_of_nonneg_left (hp k) (pow_nonneg hc0 k)
    linarith
  have hnonneg : ∀ k : ℕ, 0 ≤ c ^ k * p k / (Nat.factorial k : ℝ) := by
    intro k
    have hfk : (0 : ℝ) < (Nat.factorial k : ℝ) := by exact_mod_cast Nat.factorial_pos k
    exact div_nonneg (mul_nonneg (pow_nonneg hc0 k) (hp0 k)) hfk.le
  have hsum : Summable (fun k : ℕ => c ^ k * p k / (Nat.factorial k : ℝ)) :=
    Summable.of_nonneg_of_le hnonneg hterm hgeom
  refine ⟨hsum, ?_⟩
  calc ∑' k : ℕ, c ^ k * p k / (Nat.factorial k : ℝ)
      ≤ ∑' k : ℕ, r ^ k := hsum.tsum_le_tsum hterm hgeom
    _ = (1 - r)⁻¹ := tsum_geometric_of_lt_one hr0 hc

/-- Nelson entire analytic-vector convergence from factorial moment control:
if `p k ≤ A ^ (2 * k) * k!`, then for EVERY `t ∈ ℝ`, the analytic-vector series
`∑' k, |t|^k * √(p k) / k!` converges (infinite radius of convergence). -/
theorem nelson_entire_analytic_vector_from_factorial_moments (p : ℕ → ℝ) (A t : ℝ)
    (hA : 0 < A)
    (hp : ∀ k, p k ≤ A ^ (2 * k) * (Nat.factorial k : ℝ)) :
    Summable (fun k : ℕ => |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ)) := by
  -- Show |t|^k * sqrt(p k) / k! ≤ M * (1/2)^k using (2|t|A)^{2k} / k! → 0!
  set R := 2 * |t| * A
  have hR0 : 0 ≤ R := by positivity
  have hsum_exp : Summable (fun k : ℕ => (R ^ 2) ^ k / (Nat.factorial k : ℝ)) :=
    Real.summable_pow_div_factorial (R ^ 2)
  have htend : Tendsto (fun k : ℕ => (R ^ 2) ^ k / (Nat.factorial k : ℝ)) atTop (nhds 0) :=
    hsum_exp.tendsto_atTop_zero
  -- Hence (R^2)^k / k! is eventually ≤ 1, so for all k sufficiently large, |t|^k sqrt(p k) / k! ≤ (1/2)^k!
  have hev : ∀ᶠ k : ℕ in atTop, (R ^ 2) ^ k / (Nat.factorial k : ℝ) ≤ 1 := by
    have hmem : Set.Iic (1 : ℝ) ∈ nhds (0 : ℝ) := Iic_mem_nhds (by norm_num)
    exact htend.eventually hmem
  rw [Filter.eventually_atTop] at hev
  obtain ⟨K, hK⟩ := hev
  have hgeom : Summable (fun k : ℕ => ((1 / 2 : ℝ) ^ k)) :=
    summable_geometric_of_lt_one (by norm_num) (by norm_num)
  refine (summable_nat_add_iff K).mp ?_
  refine Summable.of_nonneg_of_le (fun k => ?_) (fun k => ?_) ((summable_nat_add_iff K).mpr hgeom)
  · have hfk : (0 : ℝ) < (Nat.factorial (k + K) : ℝ) := by exact_mod_cast Nat.factorial_pos (k + K)
    exact div_nonneg (mul_nonneg (pow_nonneg (abs_nonneg t) _) (Real.sqrt_nonneg _)) hfk.le
  · set m := k + K
    have hmK : K ≤ m := Nat.le_add_left K k
    have hbd : (R ^ 2) ^ m / (Nat.factorial m : ℝ) ≤ 1 := hK m hmK
    have hfk : (0 : ℝ) < (Nat.factorial m : ℝ) := by exact_mod_cast Nat.factorial_pos m
    have hR2m : (R ^ 2) ^ m ≤ (Nat.factorial m : ℝ) := (div_le_one hfk).mp hbd
    have hsqrt_le : Real.sqrt (p m) ≤ A ^ m * Real.sqrt (Nat.factorial m : ℝ) := by
      have h1 : Real.sqrt (p m) ≤ Real.sqrt (A ^ (2 * m) * (Nat.factorial m : ℝ)) :=
        Real.sqrt_le_sqrt (hp m)
      rw [Real.sqrt_mul (by positivity)] at h1
      have hA2 : A ^ (2 * m) = (A ^ m) ^ 2 := by rw [← pow_mul, mul_comm 2 m]
      rw [hA2, Real.sqrt_sq (pow_nonneg hA.le m)] at h1
      exact h1
    have hRm : R ^ m ≤ Real.sqrt (Nat.factorial m : ℝ) := by
      have hsq : (R ^ m) ^ 2 = (R ^ 2) ^ m := by rw [← pow_mul, ← pow_mul, mul_comm m 2]
      rw [← Real.sqrt_sq (pow_nonneg hR0 m), hsq]
      exact Real.sqrt_le_sqrt hR2m
    have hpow_split : |t| ^ m * A ^ m = (1 / 2 : ℝ) ^ m * R ^ m := by
      dsimp [R]
      rw [← mul_pow, ← mul_pow]
      congr 1
      ring
    have hnum_le : |t| ^ m * Real.sqrt (p m) ≤ (1 / 2 : ℝ) ^ m * (Nat.factorial m : ℝ) := by
      calc |t| ^ m * Real.sqrt (p m)
          ≤ |t| ^ m * (A ^ m * Real.sqrt (Nat.factorial m : ℝ)) :=
              mul_le_mul_of_nonneg_left hsqrt_le (pow_nonneg (abs_nonneg t) m)
        _ = (1 / 2 : ℝ) ^ m * R ^ m * Real.sqrt (Nat.factorial m : ℝ) := by
              rw [← mul_assoc, hpow_split]
        _ ≤ (1 / 2 : ℝ) ^ m * Real.sqrt (Nat.factorial m : ℝ) * Real.sqrt (Nat.factorial m : ℝ) := by
              have : (1 / 2 : ℝ) ^ m * R ^ m ≤ (1 / 2 : ℝ) ^ m * Real.sqrt (Nat.factorial m : ℝ) :=
                mul_le_mul_of_nonneg_left hRm (by positivity)
              exact mul_le_mul_of_nonneg_right this (Real.sqrt_nonneg _)
        _ = (1 / 2 : ℝ) ^ m * (Nat.factorial m : ℝ) := by
              rw [mul_assoc, Real.mul_self_sqrt hfk.le]
    exact (div_le_iff₀ hfk).mpr hnum_le

/-- Nelson finite-radius analytic-vector convergence from double-factorial moment control:
if `p k ≤ A ^ (2 * k) * (2 * k)!` (`A > 0`), then using `(2k)! ≤ 4^k * (k!)^2`, the
analytic-vector series `∑' k, |t|^k * √(p k) / k!` converges geometrically for every
`|t| < 1 / (2 * A)` with explicit sum bound `(1 - 2 * A * |t|)⁻¹` (finite radius of
convergence, strictly separated from the entire `k!` regime above). -/
theorem nelson_finite_radius_analytic_from_double_factorial (p : ℕ → ℝ) (A t : ℝ)
    (hA : 0 < A) (ht : 2 * A * |t| < 1)
    (hp : ∀ k, p k ≤ A ^ (2 * k) * (Nat.factorial (2 * k) : ℝ)) :
    Summable (fun k : ℕ => |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ)) ∧
    (∑' k : ℕ, |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ)) ≤
      (1 - 2 * A * |t|)⁻¹ := by
  have h2fact : ∀ k : ℕ, (Nat.factorial (2 * k) : ℝ) ≤ 4 ^ k * (Nat.factorial k : ℝ) ^ 2 := by
    intro k
    induction k with
    | zero => norm_num
    | succ n ih =>
        have hstep_nat : Nat.factorial (2 * (n + 1)) =
            (2 * n + 2) * (2 * n + 1) * Nat.factorial (2 * n) := by
          have heq : 2 * (n + 1) = (2 * n + 1) + 1 := by omega
          rw [heq, Nat.factorial_succ, Nat.factorial_succ]
          ring
        have hfac_succ : (Nat.factorial (n + 1) : ℝ) = ((n : ℝ) + 1) * (Nat.factorial n : ℝ) := by
          rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one]
        have hquad : ((2 * n + 2 : ℕ) : ℝ) * ((2 * n + 1 : ℕ) : ℝ) ≤ 4 * ((n : ℝ) + 1) ^ 2 := by
          push_cast
          nlinarith
        rw [hstep_nat, Nat.cast_mul, Nat.cast_mul]
        calc ((2 * n + 2 : ℕ) : ℝ) * ((2 * n + 1 : ℕ) : ℝ) * (Nat.factorial (2 * n) : ℝ)
            ≤ (4 * ((n : ℝ) + 1) ^ 2) * (4 ^ n * (Nat.factorial n : ℝ) ^ 2) := by
                exact mul_le_mul hquad ih (by positivity) (by positivity)
          _ = 4 ^ (n + 1) * (Nat.factorial (n + 1) : ℝ) ^ 2 := by
                rw [pow_succ, hfac_succ]
                ring
  set r := 2 * A * |t|
  have hr0 : 0 ≤ r := by positivity
  have hgeom : Summable (fun k : ℕ => r ^ k) := summable_geometric_of_lt_one hr0 ht
  have hterm : ∀ k : ℕ, |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ) ≤ r ^ k := by
    intro k
    have hfk : (0 : ℝ) < (Nat.factorial k : ℝ) := by exact_mod_cast Nat.factorial_pos k
    have hp_sq : p k ≤ ((2 * A) ^ k * (Nat.factorial k : ℝ)) ^ 2 := by
      calc p k
          ≤ A ^ (2 * k) * (Nat.factorial (2 * k) : ℝ) := hp k
        _ ≤ A ^ (2 * k) * (4 ^ k * (Nat.factorial k : ℝ) ^ 2) :=
              mul_le_mul_of_nonneg_left (h2fact k) (by positivity)
        _ = ((2 * A) ^ k * (Nat.factorial k : ℝ)) ^ 2 := by
              have h4 : (4 : ℝ) ^ k = (2 : ℝ) ^ (2 * k) := by
                rw [pow_mul]; norm_num
              rw [h4, mul_pow, mul_pow, mul_pow, ← pow_mul, ← pow_mul, mul_comm k 2]
              ring
    have hsqrt : Real.sqrt (p k) ≤ (2 * A) ^ k * (Nat.factorial k : ℝ) := by
      calc Real.sqrt (p k)
          ≤ Real.sqrt (((2 * A) ^ k * (Nat.factorial k : ℝ)) ^ 2) := Real.sqrt_le_sqrt hp_sq
        _ = (2 * A) ^ k * (Nat.factorial k : ℝ) := Real.sqrt_sq (by positivity)
    rw [div_le_iff₀ hfk]
    calc |t| ^ k * Real.sqrt (p k)
        ≤ |t| ^ k * ((2 * A) ^ k * (Nat.factorial k : ℝ)) :=
            mul_le_mul_of_nonneg_left hsqrt (pow_nonneg (abs_nonneg t) k)
      _ = r ^ k * (Nat.factorial k : ℝ) := by
            dsimp [r]
            rw [mul_pow, mul_pow]
            ring
  have hnonneg : ∀ k : ℕ, 0 ≤ |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ) := by
    intro k
    have hfk : (0 : ℝ) < (Nat.factorial k : ℝ) := by exact_mod_cast Nat.factorial_pos k
    exact div_nonneg (mul_nonneg (pow_nonneg (abs_nonneg t) k) (Real.sqrt_nonneg _)) hfk.le
  have hsum : Summable (fun k : ℕ => |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ)) :=
    Summable.of_nonneg_of_le hnonneg hterm hgeom
  refine ⟨hsum, ?_⟩
  calc ∑' k : ℕ, |t| ^ k * Real.sqrt (p k) / (Nat.factorial k : ℝ)
      ≤ ∑' k : ℕ, r ^ k := hsum.tsum_le_tsum hterm hgeom
    _ = (1 - r)⁻¹ := tsum_geometric_of_lt_one hr0 ht

/-! ### 3. Speicher Free-Cumulant Inversion and All-Finite-`N` Harer-Zagier `(L0)` No-Go -/

/-- Fourth symmetric free cumulant `κ₄ = m₄ - 2 m₂²` from Speicher's moment-cumulant inversion. -/
def evenFreeKappa4 (m₂ m₄ : ℝ) : ℝ :=
  m₄ - 2 * m₂ ^ 2

/-- Sixth symmetric free cumulant `κ₆ = m₆ - 6 m₂ m₄ + 7 m₂³` from `M(z) = 1 + ∑ κ_{2k} z^k M(z)^{2k}`. -/
def evenFreeKappa6 (m₂ m₄ m₆ : ℝ) : ℝ :=
  m₆ - (2 * m₄ + m₂ ^ 2) * m₂ - 4 * m₂ * evenFreeKappa4 m₂ m₄

/-- Eighth symmetric free cumulant `κ₈` from exact symmetric moment-cumulant inversion. -/
def evenFreeKappa8 (m₂ m₄ m₆ m₈ : ℝ) : ℝ :=
  let k4 := evenFreeKappa4 m₂ m₄
  let k6 := evenFreeKappa6 m₂ m₄ m₆
  m₈ - (2 * m₆ + 2 * m₂ * m₄) * m₂ - (4 * m₄ + 6 * m₂ ^ 2) * k4 - 6 * m₂ * k6

/-- Exact Speicher symmetric moment-cumulant inversion up to order `z⁴`: for arbitrary even
moments `m₂, m₄, m₆, m₈`, the coefficients of `M(z) = 1 + ∑_{k≥1} κ_{2k} z^k M(z)^{2k}`
recover `m₄, m₆, m₈` identically; evaluating on the Wigner semicircle `(1, 2, 5, 14)` yields
`κ₄ = κ₆ = κ₈ = 0`, while the standard Gaussian `(1, 3, 15, 105)` yields the linked-chord
values `κ₄ = 1, κ₆ = 4 ≠ 5, κ₈ = 27`. -/
theorem speicher_inversion_semicircle_and_gaussian (m₂ m₄ m₆ m₈ : ℝ) :
    (evenFreeKappa4 m₂ m₄ + 2 * m₂ ^ 2 = m₄ ∧
     evenFreeKappa6 m₂ m₄ m₆ + 4 * m₂ * evenFreeKappa4 m₂ m₄ + (2 * m₄ + m₂ ^ 2) * m₂ = m₆ ∧
     evenFreeKappa8 m₂ m₄ m₆ m₈ + 6 * m₂ * evenFreeKappa6 m₂ m₄ m₆ +
       (4 * m₄ + 6 * m₂ ^ 2) * evenFreeKappa4 m₂ m₄ + (2 * m₆ + 2 * m₂ * m₄) * m₂ = m₈) ∧
    (evenFreeKappa4 1 2 = 0 ∧ evenFreeKappa6 1 2 5 = 0 ∧ evenFreeKappa8 1 2 5 14 = 0) ∧
    (evenFreeKappa4 1 3 = 1 ∧ evenFreeKappa6 1 3 15 = 4 ∧ evenFreeKappa8 1 3 15 105 = 27) := by
  unfold evenFreeKappa8 evenFreeKappa6 evenFreeKappa4
  refine ⟨⟨by ring, by ring, by ring⟩, ⟨by norm_num, by norm_num, by norm_num⟩,
    ⟨by norm_num, by norm_num, by norm_num⟩⟩

/-- All-finite-`N` Harer-Zagier `(L0)` obstruction core: for every finite `N ≥ 1` and variance
`σ > 0`, the exact finite-`N` GUE moments `m₂ = σ`, `m₄ = (2 + 1/N²) σ²`, `m₆ = (5 + 10/N²) σ³`
yield strictly positive free cumulants `κ₄^{(N)} = σ² / N²` and `κ₆^{(N)} = 4 σ³ / N²`. -/
theorem harer_zagier_finiteN_cumulants_exact (N : ℕ) (hN : 1 ≤ N) (σ : ℝ) (hσ : 0 < σ) :
    let m₂ := σ
    let m₄ := (2 + 1 / (N : ℝ) ^ 2) * σ ^ 2
    let m₆ := (5 + 10 / (N : ℝ) ^ 2) * σ ^ 3
    evenFreeKappa4 m₂ m₄ = σ ^ 2 / (N : ℝ) ^ 2 ∧
    evenFreeKappa6 m₂ m₄ m₆ = 4 * σ ^ 3 / (N : ℝ) ^ 2 ∧
    0 < evenFreeKappa4 m₂ m₄ ∧
    0 < evenFreeKappa6 m₂ m₄ m₆ := by
  have hNpos : (0 : ℝ) < (N : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hN)
  intro m₂ m₄ m₆
  have hk4 : evenFreeKappa4 m₂ m₄ = σ ^ 2 / (N : ℝ) ^ 2 := by
    unfold evenFreeKappa4; dsimp [m₂, m₄]; ring
  have hk6 : evenFreeKappa6 m₂ m₄ m₆ = 4 * σ ^ 3 / (N : ℝ) ^ 2 := by
    unfold evenFreeKappa6 evenFreeKappa4; dsimp [m₂, m₄, m₆]; ring
  exact ⟨hk4, hk6, by rw [hk4]; positivity, by rw [hk6]; positivity⟩

/-- Speicher's `(L0)` Majorant Fixed-Point & Two-Sided Equivalence Core (real scalar algebraic
core; Cauchy-majorant power-series analyticity on `|z|² < 4 / (27 K²)` / `|z| < 2 / (3 √3 · K)`
for `K > 0` is the analytical complement in Lemma 2(i)):
1. Exact cubic maximum `y (1 - y)² ≤ 4 / 27` on `[0, 1]` with equality at `y = 1/3` and
   `√(4 / 27) = 2 / (3 √3)`.
2. For any `0 ≤ y ≤ 1/3` with `u = y (1 - y)²`, `M := (1 - y)⁻¹ ∈ [1, 3/2]` solves the exact
   real scalar algebraic fixed-point identity `M = 1 + (u M²) / (1 - u M²)` with `u M² = y`.
3. Reciprocal constant identity `(3 + 2 √2)(3 - 2 √2) = 1` and exact two-sided quantitative
   equivalence: `(2 / (3 √3)) B ≤ K_sup ≤ (3 + 2 √2) B` implies
   `(3 - 2 √2) K_sup ≤ B ≤ (3 √3 / 2) K_sup`. -/
theorem speicher_l0_twosided_constants :
    (∀ y : ℝ, 0 ≤ y → y ≤ 1 → y * (1 - y) ^ 2 ≤ 4 / 27) ∧
    ((1 / 3 : ℝ) * (1 - 1 / 3) ^ 2 = 4 / 27 ∧ Real.sqrt (4 / 27) = 2 / (3 * Real.sqrt 3)) ∧
    (∀ y : ℝ, 0 ≤ y → y ≤ 1 / 3 →
      let u := y * (1 - y) ^ 2
      let M := (1 - y)⁻¹
      1 ≤ M ∧ M ≤ 3 / 2 ∧ u * M ^ 2 = y ∧ M = 1 + (u * M ^ 2) / (1 - u * M ^ 2)) ∧
    ((3 + 2 * Real.sqrt 2) * (3 - 2 * Real.sqrt 2) = 1 ∧
      ∀ B K_sup : ℝ, (2 / (3 * Real.sqrt 3)) * B ≤ K_sup → K_sup ≤ (3 + 2 * Real.sqrt 2) * B →
        (3 - 2 * Real.sqrt 2) * K_sup ≤ B ∧ B ≤ (3 * Real.sqrt 3 / 2) * K_sup) := by
  have hs3 : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hs2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have h3sq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h2sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hrec2 : (3 + 2 * Real.sqrt 2) * (3 - 2 * Real.sqrt 2) = 1 := by nlinarith [h2sq]
  refine ⟨?_, ?_, ?_, hrec2, ?_⟩
  · intro y hy0 hy1
    have hfact : (4 / 27 : ℝ) - y * (1 - y) ^ 2 = (1 / 27 : ℝ) * (3 * y - 1) ^ 2 * (4 - 3 * y) := by ring
    have h4 : 0 ≤ 4 - 3 * y := by linarith
    have hnn : 0 ≤ (1 / 27 : ℝ) * (3 * y - 1) ^ 2 * (4 - 3 * y) := by positivity
    linarith
  · refine ⟨by norm_num, ?_⟩
    have hsq_rhs : (2 / (3 * Real.sqrt 3)) ^ 2 = 4 / 27 := by
      field_simp [hs3.ne']
      nlinarith [h3sq]
    rw [← hsq_rhs, Real.sqrt_sq (by positivity)]
  · intro y hy0 hy13 u M
    have h1my_pos : 0 < 1 - y := by linarith
    have hM1 : 1 ≤ M := (one_le_inv₀ h1my_pos).mpr (by linarith)
    have hM32 : M ≤ 3 / 2 := by
      dsimp [M]
      rw [inv_le_comm₀ h1my_pos (by norm_num)]
      linarith
    have huM2 : u * M ^ 2 = y := by
      dsimp [u, M]
      field_simp [h1my_pos.ne']
    have hfp : M = 1 + (u * M ^ 2) / (1 - u * M ^ 2) := by
      rw [huM2]
      dsimp [M]
      field_simp [h1my_pos.ne']
      ring
    exact ⟨hM1, hM32, huM2, hfp⟩
  · intro B K_sup hlb hub
    have hpos32 : 0 < 3 - 2 * Real.sqrt 2 := by
      have : Real.sqrt 2 < 3 / 2 := by nlinarith [h2sq, hs2]
      linarith
    refine ⟨?_, ?_⟩
    · have hmul := mul_le_mul_of_nonneg_left hub hpos32.le
      have hrhs : (3 - 2 * Real.sqrt 2) * ((3 + 2 * Real.sqrt 2) * B) = B := by
        calc (3 - 2 * Real.sqrt 2) * ((3 + 2 * Real.sqrt 2) * B)
            = ((3 + 2 * Real.sqrt 2) * (3 - 2 * Real.sqrt 2)) * B := by ring
          _ = 1 * B := by rw [hrec2]
          _ = B := one_mul B
      linarith
    · have hmul := mul_le_mul_of_nonneg_left hlb (by positivity : (0 : ℝ) ≤ 3 * Real.sqrt 3 / 2)
      have hlhs : (3 * Real.sqrt 3 / 2) * ((2 / (3 * Real.sqrt 3)) * B) = B := by
        field_simp [hs3.ne']
      linarith

/-! ### 4. Quartic Trace Convexity vs Yang-Mills Non-Convexity and Austing-Wheater Thresholds -/

/-- Exact noncommutative second-variation convexity of `Tr(X⁴)` on arbitrary finite-dimensional
Hermitian matrices `X, Y ∈ M_n(ℂ)`: via the spectral theorem for `X`,
`Re Tr(4 X² Y² + 2 X Y X Y) ≥ 0` (the convexity core enabling Hargé contraction in 1-MQM). -/
theorem quartic_trace_second_variation_nonneg {ι : Type*} [Fintype ι] [DecidableEq ι]
    (X Y : Matrix ι ι ℂ) (hX : X.IsHermitian) (hY : Y.IsHermitian) :
    0 ≤ (4 * X * X * Y * Y + 2 * X * Y * X * Y).trace.re := by
  -- Diagonalize X = U D Uᴴ with real diagonal eigenvalues λ_i = hX.eigenvalues i
  set U : Matrix ι ι ℂ := (hX.eigenvectorUnitary : Matrix ι ι ℂ)
  set Ustar : Matrix ι ι ℂ := star U
  have hU_mul : U * Ustar = 1 := Unitary.coe_mul_star_self hX.eigenvectorUnitary
  have hUstar_mul : Ustar * U = 1 := Unitary.coe_star_mul_self hX.eigenvectorUnitary
  set D : Matrix ι ι ℂ := Matrix.diagonal (fun i => (hX.eigenvalues i : ℂ))
  have hspec : X = U * D * Ustar := by
    have h := hX.spectral_theorem
    simpa [U, Ustar, D, Unitary.conjStarAlgAut_apply, Function.comp_def, RCLike.ofReal_eq_complex_ofReal] using h
  set Z : Matrix ι ι ℂ := Ustar * Y * U
  have hZ : Z.IsHermitian := by
    rw [Matrix.IsHermitian]
    dsimp [Z, Ustar]
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.star_eq_conjTranspose,
      Matrix.conjTranspose_conjTranspose, hY.eq, Matrix.mul_assoc]
  have htr1 : (X * X * Y * Y).trace = (D * D * Z * Z).trace := by
    rw [hspec]
    have hstep : U * D * Ustar * (U * D * Ustar) * Y * Y = U * (D * D * Z * Z) * Ustar := by
      dsimp [Z]
      calc U * D * Ustar * (U * D * Ustar) * Y * Y
          = U * D * (Ustar * U) * D * Ustar * Y * (U * Ustar) * Y * (U * Ustar) := by
              simp only [hU_mul, Matrix.mul_one, Matrix.mul_assoc]
        _ = U * (D * D * (Ustar * Y * U) * (Ustar * Y * U)) * Ustar := by
              rw [hUstar_mul]
              simp only [Matrix.mul_one, Matrix.mul_assoc]
    rw [hstep, Matrix.trace_mul_cycle, hUstar_mul, Matrix.one_mul]
  have htr2 : (X * Y * X * Y).trace = (D * Z * D * Z).trace := by
    rw [hspec]
    have hstep : U * D * Ustar * Y * (U * D * Ustar) * Y = U * (D * Z * D * Z) * Ustar := by
      dsimp [Z]
      calc U * D * Ustar * Y * (U * D * Ustar) * Y
          = U * D * Ustar * Y * U * D * Ustar * Y * (U * Ustar) := by
              rw [hU_mul, Matrix.mul_one]; simp only [Matrix.mul_assoc]
        _ = U * (D * (Ustar * Y * U) * D * (Ustar * Y * U)) * Ustar := by
              simp only [Matrix.mul_assoc]
    rw [hstep, Matrix.trace_mul_cycle, hUstar_mul, Matrix.one_mul]
  have htr_tot : (4 * X * X * Y * Y + 2 * X * Y * X * Y).trace =
      4 * (D * D * Z * Z).trace + 2 * (D * Z * D * Z).trace := by
    have h4one : (4 : Matrix ι ι ℂ) = (4 : ℂ) • (1 : Matrix ι ι ℂ) := by
      have hnat : (4 : Matrix ι ι ℂ) = (4 : ℕ) • (1 : Matrix ι ι ℂ) := by simp
      rw [hnat, ← Nat.cast_smul_eq_nsmul ℂ]; norm_num
    have h2one : (2 : Matrix ι ι ℂ) = (2 : ℂ) • (1 : Matrix ι ι ℂ) := by
      have hnat : (2 : Matrix ι ι ℂ) = (2 : ℕ) • (1 : Matrix ι ι ℂ) := by simp
      rw [hnat, ← Nat.cast_smul_eq_nsmul ℂ]; norm_num
    have h4 : (4 * X * X * Y * Y : Matrix ι ι ℂ) = (4 : ℂ) • (X * X * Y * Y) := by
      rw [h4one]; simp [Matrix.mul_assoc]
    have h2 : (2 * X * Y * X * Y : Matrix ι ι ℂ) = (2 : ℂ) • (X * Y * X * Y) := by
      rw [h2one]; simp [Matrix.mul_assoc]
    rw [Matrix.trace_add, h4, h2, Matrix.trace_smul, Matrix.trace_smul, smul_eq_mul, smul_eq_mul,
      htr1, htr2]
  rw [htr_tot]
  -- Expand diagonal traces explicitly in terms of |Z_{ij}|² = (Z i j * Z j i).re ≥ 0!
  have hZ_sym : ∀ i j : ι, Z j i = starRingEnd ℂ (Z i j) := fun i j => by
    have h := congr_fun (congr_fun hZ.eq j) i
    simpa [Matrix.conjTranspose_apply, Complex.star_def] using h.symm
  have hmul_re : ∀ i j : ι, (Z i j * Z j i).re = Complex.normSq (Z i j) := fun i j => by
    rw [hZ_sym i j, Complex.mul_conj]
    simp
  have hDDZZ : ((D * D * Z * Z).trace).re =
      ∑ i : ι, ∑ j : ι, (hX.eigenvalues i) ^ 2 * Complex.normSq (Z i j) := by
    have hD2 : D * D = Matrix.diagonal (fun i => ((hX.eigenvalues i : ℂ) * (hX.eigenvalues i : ℂ))) := by
      dsimp [D]; rw [Matrix.diagonal_mul_diagonal]
    rw [hD2, Matrix.trace, Complex.re_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Matrix.diag_apply, Matrix.mul_apply, Complex.re_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Matrix.diagonal_mul]
    have hsq : ((hX.eigenvalues i : ℂ) * (hX.eigenvalues i : ℂ)) * Z i j * Z j i =
        (((hX.eigenvalues i) ^ 2 : ℝ) : ℂ) * (Z i j * Z j i) := by push_cast; ring
    rw [hsq, Complex.re_ofReal_mul, hmul_re]
  have hDZDZ : ((D * Z * D * Z).trace).re =
      ∑ i : ι, ∑ j : ι, (hX.eigenvalues i * hX.eigenvalues j) * Complex.normSq (Z i j) := by
    rw [Matrix.trace, Complex.re_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Matrix.diag_apply, Matrix.mul_apply, Complex.re_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [Matrix.mul_diagonal, Matrix.diagonal_mul]
    have hrearr : (hX.eigenvalues i : ℂ) * Z i j * (hX.eigenvalues j : ℂ) * Z j i =
        (((hX.eigenvalues i * hX.eigenvalues j : ℝ) : ℂ)) * (Z i j * Z j i) := by
      push_cast; ring
    rw [hrearr, Complex.re_ofReal_mul, hmul_re]
  have hsym_swap :
      ∑ i : ι, ∑ j : ι, (hX.eigenvalues i) ^ 2 * Complex.normSq (Z i j) =
      ∑ i : ι, ∑ j : ι, (hX.eigenvalues j) ^ 2 * Complex.normSq (Z i j) := by
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [hZ_sym j i, Complex.normSq_conj]
  have hre_comb : (4 * (D * D * Z * Z).trace + 2 * (D * Z * D * Z).trace).re =
      ∑ i : ι, ∑ j : ι,
        ((hX.eigenvalues i) ^ 2 + (hX.eigenvalues j) ^ 2 +
          (hX.eigenvalues i + hX.eigenvalues j) ^ 2) * Complex.normSq (Z i j) := by
    have h4re : (4 * (D * D * Z * Z).trace + 2 * (D * Z * D * Z).trace).re =
        4 * ((D * D * Z * Z).trace).re + 2 * ((D * Z * D * Z).trace).re := by
      simp
    rw [h4re, hDDZZ, hDZDZ]
    have hsplit : 4 * ∑ i : ι, ∑ j : ι, (hX.eigenvalues i) ^ 2 * Complex.normSq (Z i j) =
        2 * (∑ i : ι, ∑ j : ι, (hX.eigenvalues i) ^ 2 * Complex.normSq (Z i j)) +
        2 * (∑ i : ι, ∑ j : ι, (hX.eigenvalues j) ^ 2 * Complex.normSq (Z i j)) := by
      rw [← hsym_swap]; ring
    rw [hsplit, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib,
      ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib,
      ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => by ring
  rw [hre_comb]
  refine Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_
  have hns : 0 ≤ Complex.normSq (Z i j) := Complex.normSq_nonneg _
  positivity

/-- Explicit `2 × 2` complex Pauli matrix Yang-Mills commutator path
`V(s) = -Re Tr([σ₁ + s σ₂, σ₂ + s σ₁]²)`. -/
def pauliYMPath (s : ℝ) : ℝ :=
  let σ₁ : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
  let σ₂ : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]
  let X₁ := σ₁ + (s : ℂ) • σ₂
  let X₂ := σ₂ + (s : ℂ) • σ₁
  let C := X₁ * X₂ - X₂ * X₁;
  -((C * C).trace).re

/-- Explicit `2 × 2` complex Pauli matrix `σ₁` and `σ₂` path `X₁(s) = σ₁ + s σ₂`,
`X₂(s) = σ₂ + s σ₁` witnessing strict non-convexity of the Yang-Mills commutator potential
`V(s) = -Re Tr([X₁(s), X₂(s)]²) = 8(1 - s²)²`: midpoint convexity fails strictly (`8 > 0`),
and the normalized Frobenius Hessian eigenvalue along `(σ₂, σ₁)` (`‖v‖_F² = 4`) is `λ = -8 < 0`. -/
theorem ym_commutator_nonconvex_witness_pauli :
    (∀ s : ℝ, pauliYMPath s = 8 * (1 - s ^ 2) ^ 2) ∧
    pauliYMPath 0 > (pauliYMPath 1 + pauliYMPath (-1)) / 2 ∧
    deriv (deriv pauliYMPath) 0 = -32 ∧
    deriv (deriv pauliYMPath) 0 / 4 = -8 := by
  have hV : ∀ s : ℝ, pauliYMPath s = 8 * (1 - s ^ 2) ^ 2 := by
    intro s
    unfold pauliYMPath
    set σ₁ : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
    set σ₂ : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]
    set X₁ : Matrix (Fin 2) (Fin 2) ℂ := σ₁ + (s : ℂ) • σ₂
    set X₂ : Matrix (Fin 2) (Fin 2) ℂ := σ₂ + (s : ℂ) • σ₁
    set C : Matrix (Fin 2) (Fin 2) ℂ := X₁ * X₂ - X₂ * X₁
    have hC : C = Matrix.diagonal ![(2 * Complex.I * (1 - (s : ℂ) ^ 2)), -(2 * Complex.I * (1 - (s : ℂ) ^ 2))] := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [C, X₁, X₂, σ₁, σ₂, Matrix.diagonal] <;>
        ring
    change -((C * C).trace).re = 8 * (1 - s ^ 2) ^ 2
    rw [hC, Matrix.diagonal_mul_diagonal]
    simp [Matrix.trace, Fin.sum_univ_two, ← Complex.ofReal_pow]
    ring
  have hmid : pauliYMPath 0 > (pauliYMPath 1 + pauliYMPath (-1)) / 2 := by
    rw [hV 0, hV 1, hV (-1)]
    norm_num
  have hVfun : pauliYMPath = fun s : ℝ => 8 * (1 - s ^ 2) ^ 2 := funext hV
  have hd1 : ∀ s : ℝ, HasDerivAt pauliYMPath (-32 * s * (1 - s ^ 2)) s := by
    intro s
    rw [hVfun]
    have h1 : HasDerivAt (fun x : ℝ => 1 - x ^ 2) (-(2 * s)) s := by
      have hsub := (hasDerivAt_const s (1 : ℝ)).sub (hasDerivAt_pow 2 s)
      convert hsub using 1
      ring
    have h2 : HasDerivAt (fun x : ℝ => (1 - x ^ 2) ^ 2) (2 * (1 - s ^ 2) ^ (2 - 1) * (-(2 * s))) s :=
      h1.pow 2
    convert h2.const_mul 8 using 1
    ring
  have hd1_eq : deriv pauliYMPath = fun s : ℝ => -32 * s * (1 - s ^ 2) := by
    funext s; exact (hd1 s).deriv
  have hd2 : HasDerivAt (deriv pauliYMPath) (-32) 0 := by
    rw [hd1_eq]
    have hrew : (fun s : ℝ => -32 * s * (1 - s ^ 2)) = fun s : ℝ => -32 * s + 32 * s ^ 3 := by
      funext s; ring
    rw [hrew]
    have h1 : HasDerivAt (fun s : ℝ => -32 * s) (-32) 0 := by
      simpa using (hasDerivAt_id' (0 : ℝ)).const_mul (-32 : ℝ)
    have h2 : HasDerivAt (fun s : ℝ => 32 * s ^ 3) 0 0 := by
      simpa using ((hasDerivAt_pow 3 (0 : ℝ)).const_mul (32 : ℝ))
    simpa using h1.fun_add h2
  have hd2_val : deriv (deriv pauliYMPath) 0 = -32 := hd2.deriv
  refine ⟨hV, hmid, hd2_val, ?_⟩
  rw [hd2_val]; norm_num

/-- Austing-Wheater bosonic Jacobian convergence thresholds:
full-Cartan convergence `(N - 1) * D > 2 * N` yields `D_c(2) = 5`, `D_c(3) = 4`, `D_c(N ≥ 4) = 3`,
and at `D = 9` the first even moment satisfying `2k ≥ 2(N-1)(D-2) - D` is `m₆, m₂₀, m₃₄` for
`N = 2, 3, 4`. -/
theorem austing_wheater_jacobian_thresholds :
    (∀ D : ℕ, (2 - 1) * D > 2 * 2 ↔ 5 ≤ D) ∧
    (∀ D : ℕ, (3 - 1) * D > 2 * 3 ↔ 4 ≤ D) ∧
    (∀ N D : ℕ, 4 ≤ N → ((N - 1) * D > 2 * N ↔ 3 ≤ D)) ∧
    (2 * (2 - 1) * (9 - 2) - 9 = 5) ∧
    (2 * (3 - 1) * (9 - 2) - 9 = 19) ∧
    (2 * (4 - 1) * (9 - 2) - 9 = 33) := by
  refine ⟨fun D => by omega, fun D => by omega, ?_, by norm_num, by norm_num, by norm_num⟩
  intro N D hN
  constructor
  · intro h
    by_contra hlt
    have hD2 : D ≤ 2 := by omega
    have : (N - 1) * D ≤ (N - 1) * 2 := Nat.mul_le_mul_left (N - 1) hD2
    omega
  · intro hD
    have : (N - 1) * 3 ≤ (N - 1) * D := Nat.mul_le_mul_left (N - 1) hD
    omega

/-! ### 5. All-`N` Kostant Spinor Majorana Norm and Static `(L0)` Analytic-Strip Obstruction -/

/-- Exact squared operator norm of the `SU(N)` normalized Majorana generator `Θ̃_α^{SU(N)}`
derived via Kostant's spinor decomposition `S ≅ 2^{⌊(N-1)/2⌋} V_ρ`. -/
noncomputable def kostantMajoranaNormSqSU (N : ℕ) : ℝ :=
  2 - 3 / (2 * (N : ℝ)) - 1 / (2 * (N : ℝ) ^ 2)

/-- Exact squared operator norm of the `U(N)` normalized Majorana generator `Θ̃_α^{U(N)}`. -/
noncomputable def kostantMajoranaNormSqU (N : ℕ) : ℝ :=
  2 - 3 / (2 * (N : ℝ))

/-- All-`N` Kostant Spinor Majorana Norm Theorem: for EVERY `N ≥ 2`:
1. Exact algebraic factorization `2 - 3/(2N) - 1/(2N²) = (4N + 1)(N - 1) / (2 N²) > 0`,
2. Exact trace-decoupling relation `‖Θ̃_α^{U(N)}‖² = 1/(2N²) + ‖Θ̃_α^{SU(N)}‖²`,
3. Strict semicircle hierarchy `‖Θ̃_α^{SU(N)}‖ < ‖Θ̃_α^{U(N)}‖ < √2`,
4. Strict monotonicity in `N`, and convergence `‖Θ̃_α^{SU(N)}‖ → √2` as `N → ∞`. -/
theorem kostant_spinor_majorana_norm_all_N :
    (∀ N : ℕ, 2 ≤ N →
      kostantMajoranaNormSqSU N = ((4 * (N : ℝ) + 1) * ((N : ℝ) - 1)) / (2 * (N : ℝ) ^ 2) ∧
      kostantMajoranaNormSqU N = 1 / (2 * (N : ℝ) ^ 2) + kostantMajoranaNormSqSU N ∧
      0 < kostantMajoranaNormSqSU N ∧
      Real.sqrt (kostantMajoranaNormSqSU N) < Real.sqrt (kostantMajoranaNormSqU N) ∧
      Real.sqrt (kostantMajoranaNormSqU N) < Real.sqrt 2) ∧
    (∀ N : ℕ, 2 ≤ N → kostantMajoranaNormSqSU N < kostantMajoranaNormSqSU (N + 1)) ∧
    Tendsto (fun N : ℕ => Real.sqrt (kostantMajoranaNormSqSU N)) atTop (nhds (Real.sqrt 2)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro N hN
    have hN2 : (2 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
    have hNpos : (0 : ℝ) < (N : ℝ) := by linarith
    have hfac : kostantMajoranaNormSqSU N = ((4 * (N : ℝ) + 1) * ((N : ℝ) - 1)) / (2 * (N : ℝ) ^ 2) := by
      unfold kostantMajoranaNormSqSU
      field_simp [hNpos.ne']
      ring
    have hdec : kostantMajoranaNormSqU N = 1 / (2 * (N : ℝ) ^ 2) + kostantMajoranaNormSqSU N := by
      unfold kostantMajoranaNormSqU kostantMajoranaNormSqSU
      ring
    have hpos_su : 0 < kostantMajoranaNormSqSU N := by
      rw [hfac]
      have h1 : 0 < 4 * (N : ℝ) + 1 := by linarith
      have h2 : 0 < (N : ℝ) - 1 := by linarith
      positivity
    have hlt_u : kostantMajoranaNormSqSU N < kostantMajoranaNormSqU N := by
      rw [hdec]
      have : 0 < 1 / (2 * (N : ℝ) ^ 2) := by positivity
      linarith
    have hlt_2 : kostantMajoranaNormSqU N < 2 := by
      unfold kostantMajoranaNormSqU
      have : 0 < 3 / (2 * (N : ℝ)) := by positivity
      linarith
    exact ⟨hfac, hdec, hpos_su, Real.sqrt_lt_sqrt hpos_su.le hlt_u,
      Real.sqrt_lt_sqrt (by linarith) hlt_2⟩
  · intro N hN
    unfold kostantMajoranaNormSqSU
    have hNpos : (0 : ℝ) < (N : ℝ) := by exact_mod_cast (by omega : 0 < N)
    have hN1pos : (0 : ℝ) < ((N + 1 : ℕ) : ℝ) := by exact_mod_cast (Nat.succ_pos N)
    have hlt1 : 3 / (2 * ((N + 1 : ℕ) : ℝ)) < 3 / (2 * (N : ℝ)) := by
      apply div_lt_div_of_pos_left (by norm_num) (by positivity)
      have : (N : ℝ) < ((N + 1 : ℕ) : ℝ) := by exact_mod_cast Nat.lt_succ_self N
      linarith
    have hlt2 : 1 / (2 * ((N + 1 : ℕ) : ℝ) ^ 2) < 1 / (2 * (N : ℝ) ^ 2) := by
      apply div_lt_div_of_pos_left (by norm_num) (by positivity)
      have : (N : ℝ) < ((N + 1 : ℕ) : ℝ) := by exact_mod_cast Nat.lt_succ_self N
      nlinarith
    linarith
  · have hlim_sq : Tendsto kostantMajoranaNormSqSU atTop (nhds (2 : ℝ)) := by
      unfold kostantMajoranaNormSqSU
      have h1 : Tendsto (fun N : ℕ => 3 / (2 * (N : ℝ))) atTop (nhds 0) := by
        have hrew : (fun N : ℕ => 3 / (2 * (N : ℝ))) = fun N : ℕ => (3 / 2 : ℝ) * ((N : ℝ)⁻¹) := by
          funext N; ring
        rw [hrew]
        simpa using (tendsto_inv_atTop_zero.comp tendsto_natCast_atTop_atTop).const_mul (3 / 2 : ℝ)
      have h2 : Tendsto (fun N : ℕ => 1 / (2 * (N : ℝ) ^ 2)) atTop (nhds 0) := by
        have hrew : (fun N : ℕ => 1 / (2 * (N : ℝ) ^ 2)) = fun N : ℕ => (1 / 2 : ℝ) * (((N : ℝ) ^ 2)⁻¹) := by
          funext N; ring
        rw [hrew]
        have hsq : Tendsto (fun N : ℕ => (N : ℝ) ^ 2) atTop atTop :=
          (tendsto_pow_atTop (by norm_num : 2 ≠ 0)).comp tendsto_natCast_atTop_atTop
        simpa using (tendsto_inv_atTop_zero.comp hsq).const_mul (1 / 2 : ℝ)
      simpa using (tendsto_const_nhds.sub h1).sub h2
    exact (Real.continuous_sqrt.tendsto 2).comp hlim_sq

/-- Static `(L0)` Analytic-Strip & Carleman Divergence Core:
taking the double-factorial moment upper bound
`hM : ∀ n, M n ≤ (C_H * B_max) ^ (2 * n) * (2 * n)!` (`C_H > 0, B_max > 0`, `M n ≥ 0`) as an
input hypothesis (the factor-2 strip refinement and Kreĭn logarithmic integral sit in the
analytical proof of Theorem 2(e)):
1. The real series `∑' n, |τ|^{2n} M n / (2n)!` converges for EVERY `|τ| < (C_H * B_max)⁻¹`
   with explicit geometric bound `(1 - (|τ| C_H B_max)²)⁻¹`, AND
2. Each Carleman term dominates `(C_H B_max (2n+2))⁻¹`, and whenever `∀ n, 0 < M (n + 1)`, the
   Carleman partial sums diverge strictly to `+∞` (`Tendsto ... atTop atTop`). -/
theorem static_l0_positive_analytic_strip_obstruction (M : ℕ → ℝ) (C_H B_max : ℝ)
    (hCH : 0 < C_H) (hB : 0 < B_max)
    (hM0 : ∀ n, 0 ≤ M n)
    (hM : ∀ n, M n ≤ (C_H * B_max) ^ (2 * n) * (Nat.factorial (2 * n) : ℝ)) :
    (∀ τ : ℝ, |τ| < (C_H * B_max)⁻¹ →
      Summable (fun n : ℕ => |τ| ^ (2 * n) * M n / (Nat.factorial (2 * n) : ℝ)) ∧
      (∑' n : ℕ, |τ| ^ (2 * n) * M n / (Nat.factorial (2 * n) : ℝ)) ≤
        (1 - (|τ| * C_H * B_max) ^ 2)⁻¹) ∧
    (∀ n : ℕ, 0 < M (n + 1) →
      (C_H * B_max * (2 * (n + 1 : ℕ) : ℝ))⁻¹ ≤
        ((M (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹))⁻¹) ∧
    ((∀ n : ℕ, 0 < M (n + 1)) →
      Tendsto (fun N : ℕ => ∑ n ∈ Finset.range N, ((M (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹))⁻¹)
        atTop atTop) := by
  have hCB : 0 < C_H * B_max := mul_pos hCH hB
  have hterm_carl : ∀ n : ℕ, 0 < M (n + 1) →
      (C_H * B_max * (2 * (n + 1 : ℕ) : ℝ))⁻¹ ≤
        ((M (n + 1)) ^ ((2 * (n + 1 : ℕ) : ℝ)⁻¹))⁻¹ := by
    intro n hMp
    set m : ℕ := 2 * (n + 1)
    have hm_cast : (2 * (n + 1 : ℕ) : ℝ) = (m : ℝ) := by
      dsimp [m]; push_cast; ring
    rw [hm_cast]
    have hm_pos : (0 : ℝ) < (m : ℝ) := by exact_mod_cast (show 0 < m by omega)
    have hfact_le : (Nat.factorial m : ℝ) ≤ (m : ℝ) ^ m := by
      exact_mod_cast Nat.factorial_le_pow m
    have hM_le : M (n + 1) ≤ (C_H * B_max * (m : ℝ)) ^ m := by
      calc M (n + 1)
          ≤ (C_H * B_max) ^ m * (Nat.factorial m : ℝ) := hM (n + 1)
        _ ≤ (C_H * B_max) ^ m * (m : ℝ) ^ m :=
            mul_le_mul_of_nonneg_left hfact_le (pow_nonneg hCB.le m)
        _ = (C_H * B_max * (m : ℝ)) ^ m := (mul_pow _ _ m).symm
    have hrpow_le : (M (n + 1)) ^ ((m : ℝ)⁻¹) ≤ C_H * B_max * (m : ℝ) := by
      have h1 : (M (n + 1)) ^ ((m : ℝ)⁻¹) ≤ ((C_H * B_max * (m : ℝ)) ^ m) ^ ((m : ℝ)⁻¹) :=
        Real.rpow_le_rpow hMp.le hM_le (inv_nonneg.mpr hm_pos.le)
      have h2 : ((C_H * B_max * (m : ℝ)) ^ m) ^ ((m : ℝ)⁻¹) = C_H * B_max * (m : ℝ) := by
        rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity), mul_inv_cancel₀ hm_pos.ne',
          Real.rpow_one]
      rwa [h2] at h1
    have hLHS_pos : 0 < (M (n + 1)) ^ ((m : ℝ)⁻¹) := Real.rpow_pos_of_pos hMp _
    exact (inv_le_inv₀ (by positivity) hLHS_pos).mpr hrpow_le
  refine ⟨?_, hterm_carl, ?_⟩
  · intro τ hτ
    set r := (|τ| * C_H * B_max) ^ 2
    have hr0 : 0 ≤ r := sq_nonneg _
    have hmul_lt1 : |τ| * C_H * B_max < 1 := by
      have := mul_lt_mul_of_pos_right hτ hCB
      rw [inv_mul_cancel₀ hCB.ne'] at this
      linarith
    have hr1 : r < 1 := by
      dsimp [r]
      have hnn : 0 ≤ |τ| * C_H * B_max := by positivity
      nlinarith
    have hgeom : Summable (fun n : ℕ => r ^ n) := summable_geometric_of_lt_one hr0 hr1
    have hterm : ∀ n : ℕ, |τ| ^ (2 * n) * M n / (Nat.factorial (2 * n) : ℝ) ≤ r ^ n := by
      intro n
      have hfn : (0 : ℝ) < (Nat.factorial (2 * n) : ℝ) := by
        exact_mod_cast Nat.factorial_pos (2 * n)
      rw [div_le_iff₀ hfn]
      have hrn : r ^ n = |τ| ^ (2 * n) * (C_H * B_max) ^ (2 * n) := by
        dsimp [r]
        rw [← pow_mul, mul_pow, mul_pow, mul_assoc]
        ring
      rw [hrn]
      have hle := mul_le_mul_of_nonneg_left (hM n) (pow_nonneg (abs_nonneg τ) (2 * n))
      linarith
    have hnn_term : ∀ n : ℕ, 0 ≤ |τ| ^ (2 * n) * M n / (Nat.factorial (2 * n) : ℝ) := by
      intro n
      have hfn : (0 : ℝ) < (Nat.factorial (2 * n) : ℝ) := by
        exact_mod_cast Nat.factorial_pos (2 * n)
      exact div_nonneg (mul_nonneg (pow_nonneg (abs_nonneg τ) _) (hM0 n)) hfn.le
    have hsum : Summable (fun n : ℕ => |τ| ^ (2 * n) * M n / (Nat.factorial (2 * n) : ℝ)) :=
      Summable.of_nonneg_of_le hnn_term hterm hgeom
    refine ⟨hsum, ?_⟩
    calc ∑' n : ℕ, |τ| ^ (2 * n) * M n / (Nat.factorial (2 * n) : ℝ)
        ≤ ∑' n : ℕ, r ^ n := hsum.tsum_le_tsum hterm hgeom
      _ = (1 - r)⁻¹ := tsum_geometric_of_lt_one hr0 hr1
  · intro hMpos
    -- Elementary dyadic harmonic lower bound: ∑_{n < 2^k} 1 / (n + 1) ≥ 1 + k / 2
    have hharm_dyad : ∀ k : ℕ, 1 + (k : ℝ) / 2 ≤
        ∑ n ∈ Finset.range (2 ^ k), ((n + 1 : ℕ) : ℝ)⁻¹ := by
      intro k
      induction k with
      | zero => simp
      | succ k ih =>
          have hpow : 2 ^ (k + 1) = 2 ^ k + 2 ^ k := by ring
          rw [hpow, Finset.sum_range_add]
          have htail : (1 / 2 : ℝ) ≤ ∑ i ∈ Finset.range (2 ^ k), (((2 ^ k + i) + 1 : ℕ) : ℝ)⁻¹ := by
            have hterm_ge : ∀ i ∈ Finset.range (2 ^ k),
                ((2 ^ (k + 1) : ℕ) : ℝ)⁻¹ ≤ (((2 ^ k + i) + 1 : ℕ) : ℝ)⁻¹ := by
              intro i hi
              have hi_lt : i < 2 ^ k := Finset.mem_range.mp hi
              have hle : (2 ^ k + i) + 1 ≤ 2 ^ (k + 1) := by omega
              have hpos_i : (0 : ℝ) < (((2 ^ k + i) + 1 : ℕ) : ℝ) := by positivity
              exact (inv_le_inv₀ (by positivity) hpos_i).mpr (by exact_mod_cast hle)
            calc (1 / 2 : ℝ)
                = ((2 ^ k : ℕ) : ℝ) * ((2 ^ (k + 1) : ℕ) : ℝ)⁻¹ := by
                    push_cast; field_simp; ring
              _ = ∑ _i ∈ Finset.range (2 ^ k), ((2 ^ (k + 1) : ℕ) : ℝ)⁻¹ := by
                    simp [Finset.sum_const, nsmul_eq_mul]
              _ ≤ ∑ i ∈ Finset.range (2 ^ k), (((2 ^ k + i) + 1 : ℕ) : ℝ)⁻¹ :=
                    Finset.sum_le_sum hterm_ge
          push_cast at ih htail ⊢
          linarith
    have hharm_top : Tendsto (fun N : ℕ => ∑ n ∈ Finset.range N, ((n + 1 : ℕ) : ℝ)⁻¹) atTop atTop := by
      rw [Filter.tendsto_atTop_atTop]
      intro b
      obtain ⟨k, hk⟩ := exists_nat_gt (2 * b)
      refine ⟨2 ^ k, fun N hN => ?_⟩
      have hsub : Finset.range (2 ^ k) ⊆ Finset.range N := Finset.range_mono hN
      have hmono : ∑ n ∈ Finset.range (2 ^ k), ((n + 1 : ℕ) : ℝ)⁻¹ ≤
          ∑ n ∈ Finset.range N, ((n + 1 : ℕ) : ℝ)⁻¹ :=
        Finset.sum_le_sum_of_subset_of_nonneg hsub fun _ _ _ => by positivity
      linarith [hharm_dyad k]
    have hscaled : Tendsto (fun N : ℕ => (2 * C_H * B_max)⁻¹ *
        ∑ n ∈ Finset.range N, ((n + 1 : ℕ) : ℝ)⁻¹) atTop atTop :=
      hharm_top.const_mul_atTop (by positivity)
    refine tendsto_atTop_mono (fun N => ?_) hscaled
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun n _ => ?_
    have heq : (2 * C_H * B_max)⁻¹ * ((n + 1 : ℕ) : ℝ)⁻¹ =
        (C_H * B_max * (2 * (n + 1 : ℕ) : ℝ))⁻¹ := by
      have hnpos : (0 : ℝ) < ((n + 1 : ℕ) : ℝ) := by positivity
      field_simp [hCH.ne', hB.ne', hnpos.ne']
    rw [heq]
    exact hterm_carl n (hMpos n)

/-- Scalar moment-root dominance lemma (underpinning loop-space Hargé contraction):
taking `hdom : ∀ k ≥ 1, φ_g k ≤ φ_0 k` and `hfree : ∀ k ≥ 1, φ_0 k ≤ B^{2k}` as input
hypotheses (the Trotter-limit Hargé contraction establishing `hdom` in 1-MQM is analytical/numerical),
every root moment `(φ_g k)^{1/(2k)}` is uniformly bounded by `B` for all `k ≥ 1`. -/
theorem loop_space_contraction_moment_dominance (φ_g φ_0 : ℕ → ℝ) (B : ℝ) (hB : 0 < B)
    (h0 : ∀ k, 1 ≤ k → 0 ≤ φ_g k)
    (hdom : ∀ k, 1 ≤ k → φ_g k ≤ φ_0 k)
    (hfree : ∀ k, 1 ≤ k → φ_0 k ≤ B ^ (2 * k)) :
    ∀ k : ℕ, 1 ≤ k → (φ_g k) ^ ((2 * (k : ℝ))⁻¹) ≤ B := by
  intro k hk
  have hk_pos : (0 : ℝ) < 2 * (k : ℝ) := by
    have : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hk)
    linarith
  have hle : φ_g k ≤ B ^ (2 * k) := le_trans (hdom k hk) (hfree k hk)
  have h1 : (φ_g k) ^ ((2 * (k : ℝ))⁻¹) ≤ (B ^ (2 * k)) ^ ((2 * (k : ℝ))⁻¹) :=
    Real.rpow_le_rpow (h0 k hk) hle (inv_nonneg.mpr hk_pos.le)
  have h2 : (B ^ (2 * k)) ^ ((2 * (k : ℝ))⁻¹) = B := by
    rw [← Real.rpow_natCast, Nat.cast_mul, Nat.cast_ofNat, ← Real.rpow_mul hB.le,
      mul_inv_cancel₀ hk_pos.ne', Real.rpow_one]
  rwa [h2] at h1

end OSTQD_P11.BMFANonTracialFreeProb
