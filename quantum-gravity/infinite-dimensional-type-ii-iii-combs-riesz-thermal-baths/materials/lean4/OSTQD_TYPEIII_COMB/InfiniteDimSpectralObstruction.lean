import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# OSTQD_TYPEIII_COMB.InfiniteDimSpectralObstruction

Formalization of the core quantitative and counterexample inequalities for Theorem 1
(Universal Predual Bidirectional Relative-CPL Rigidity, Eigenvector-Free Spectral-Gap
Obstructions, and Infinite-Dimensional Faithful / Eigenvalue-1-Free Counterexamples):

1. **Optimal & Sharpened GNS Gentle-Measurement Predual Bounds**:
   - Optimal rank-2 spectral trace-norm bound `√(ε (4 - 3ε))` (strictly sharper than
     `√ε (1 + √(1 - ε))` for `ε ∈ (0, 1)`), with exact maximum over `u ∈ [0, α]` attained at
     `α̃ = min α (2/3)` (`max_{0 ≤ u ≤ α} √(u (4 - 3u)) = √(α̃ (4 - 3α̃))`, peak `2/√3`).
   - Prior Cauchy--Schwarz bound `√ε (1 + √(1 - ε)) ≤ 2 √ε` and its `α ≶ 3/4` case split
     are retained for backward compatibility.
2. **Eigenvector-Free Spectral-Gap Obstructions** (via approximate spectral-projection
   state sequences `ω_ε` with no finite-dimensional eigenvector hypothesis):
   - Norm-subunit obstruction (`μ = ‖E‖ < 1`): if `(1 - μ) * (μ - ε) ≤ δ_B * (1 - μ + ε)`
     for all `ε > 0`, then `μ ≤ δ_B`, yielding `1 ≤ δ_F + δ_B`.
   - Strictly-invertible obstruction (`λ = inf spec(E) > 0`): if `λ * (1 - λ - ε) ≤ δ_B * (λ + ε)`
     for all `ε > 0`, then `1 - λ ≤ δ_B`, yielding `1 ≤ δ_F + δ_B`.
3. **Properly Infinite Single-Kraus Injective-Shift Counterexample** (valid in every
   Type `I_∞`, `II_∞`, `III_λ` factor):
   - Logistic weights `λ_n = (1 + 2^{-n})^{-1} ∈ (0, 1)` (strictly faithful, zero kernel,
     zero eigenvalue `1`!).
   - Explicit injective map `φ_0(k, n) : ℤ → ℤ` (injectivity proved in Lean!).
   - Exact tight suprema attained at `n = 0`:
     `δ_F = δ_B = (2^k + 1)^{-1}` (sum `2 / (2^k + 1) → 0`), strictly refining the earlier
     `2^{-k}`, `2^{1-k}` upper bounds.
4. **Type `II_1` Diffuse Abelian Subalgebra Linear Diffeomorphism Counterexample**:
   - On `s ∈ [0, 1]`, `φ_0(s) = 1 - ε (1 - s)` and `φ_1(s) = ε s` (`ε ∈ (0, 1)`) give exact
     `s * (1 - φ_0(s)) = ε * s * (1 - s) ≤ ε * s` and `≤ ε * (1 - s)`,
     achieving `δ_F = δ_B = ε` (`δ_F + δ_B = 2ε → 0`) with purely continuous spectrum `[0, 1]`.
-/

namespace OSTQD_TYPEIII_COMB

/-- Sharpened GNS predual gentle-measurement constant: `√ε (1 + √(1 - ε)) ≤ 2 √ε`. -/
theorem sharpened_gns_gentle_bound {ε : ℝ} (h0 : 0 ≤ ε) :
    Real.sqrt ε * (1 + Real.sqrt (1 - ε)) ≤ 2 * Real.sqrt ε := by
  have hsq : Real.sqrt (1 - ε) ≤ 1 := by
    rw [Real.sqrt_le_one]
    linarith
  have hge : 0 ≤ Real.sqrt ε := Real.sqrt_nonneg ε
  nlinarith

/-- Strict sharpening of the GNS predual gentle-measurement constant for `0 < ε`. -/
theorem sharpened_gns_gentle_strict {ε : ℝ} (h0 : 0 < ε) :
    Real.sqrt ε * (1 + Real.sqrt (1 - ε)) < 2 * Real.sqrt ε := by
  have hsq : Real.sqrt (1 - ε) < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have hpos : 0 < Real.sqrt ε := Real.sqrt_pos.mpr h0
  nlinarith

/-- Monotonicity of `f(ε) = √ε (1 + √(1 - ε))` on `[0, 3/4]` (Theorem 1(a), Case 1). -/
theorem gns_gentle_monotone_le_three_quarters {ε α : ℝ} (hε0 : 0 ≤ ε) (hεα : ε ≤ α)
    (hα : α ≤ 3 / 4) :
    Real.sqrt ε * (1 + Real.sqrt (1 - ε)) ≤ Real.sqrt α * (1 + Real.sqrt (1 - α)) := by
  set e := Real.sqrt ε
  set a := Real.sqrt α
  set E := Real.sqrt (1 - ε)
  set A := Real.sqrt (1 - α)
  have he0 : 0 ≤ e := Real.sqrt_nonneg ε
  have ha0 : 0 ≤ a := Real.sqrt_nonneg α
  have hea : e ≤ a := Real.sqrt_le_sqrt hεα
  have h1α : (1 / 4 : ℝ) ≤ 1 - α := by linarith
  have h1ε : (1 / 4 : ℝ) ≤ 1 - ε := by linarith
  have hA_ge : (1 / 2 : ℝ) ≤ A := by
    have : Real.sqrt (1 / 4 : ℝ) ≤ Real.sqrt (1 - α) := Real.sqrt_le_sqrt h1α
    have hq : Real.sqrt (1 / 4 : ℝ) = 1 / 2 := by
      rw [show (1 / 4 : ℝ) = (1 / 2 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    linarith
  have hE_ge : (1 / 2 : ℝ) ≤ E := by
    have : Real.sqrt (1 / 4 : ℝ) ≤ Real.sqrt (1 - ε) := Real.sqrt_le_sqrt h1ε
    have hq : Real.sqrt (1 / 4 : ℝ) = 1 / 2 := by
      rw [show (1 / 4 : ℝ) = (1 / 2 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    linarith
  have he2 : e ^ 2 = ε := Real.sq_sqrt hε0
  have ha2 : a ^ 2 = α := Real.sq_sqrt (le_trans hε0 hεα)
  have hE2 : E ^ 2 = 1 - ε := Real.sq_sqrt (by linarith)
  have hA2 : A ^ 2 = 1 - α := Real.sq_sqrt (by linarith)
  by_cases hcase : e * E ≤ a * A
  · nlinarith
  · push Not at hcase
    have hsum_pos : 0 < e * E + a * A := by nlinarith
    have hprod_id : (e * E - a * A) * (e * E + a * A) = (a - e) * (a + e) * (α + ε - 1) := by
      calc (e * E - a * A) * (e * E + a * A)
          = e ^ 2 * E ^ 2 - a ^ 2 * A ^ 2 := by ring
        _ = ε * (1 - ε) - α * (1 - α) := by rw [he2, hE2, ha2, hA2]
        _ = (α - ε) * (α + ε - 1) := by ring
        _ = (a ^ 2 - e ^ 2) * (α + ε - 1) := by rw [ha2, he2]
        _ = (a - e) * (a + e) * (α + ε - 1) := by ring
    have hmid : (a + e) * (α + ε - 1) ≤ e * E + a * A := by nlinarith
    have hmul : (e * E - a * A) * (e * E + a * A) ≤ (a - e) * (e * E + a * A) := by
      rw [hprod_id]
      have hdiff_nn : 0 ≤ a - e := by linarith
      nlinarith
    nlinarith

/-- Diameter rescue on `[3/4, 1]`: `2 ≤ √α (1 + √(1 - α)) + α` (Theorem 1(a), Case 2),
    showing Eq. (4) holds unconditionally even where `f` is decreasing on `(3/4, 1]`. -/
theorem gns_gentle_above_three_quarters_ge_two {α : ℝ} (hlo : 3 / 4 ≤ α) (hhi : α ≤ 1) :
    2 ≤ Real.sqrt α * (1 + Real.sqrt (1 - α)) + α := by
  set t := Real.sqrt (1 - α)
  have ht0 : 0 ≤ t := Real.sqrt_nonneg (1 - α)
  have ht2 : t ^ 2 = 1 - α := Real.sq_sqrt (by linarith)
  have ht_le : t ≤ 1 / 2 := by
    have : Real.sqrt (1 - α) ≤ Real.sqrt (1 / 4 : ℝ) := Real.sqrt_le_sqrt (by linarith)
    have hq : Real.sqrt (1 / 4 : ℝ) = 1 / 2 := by
      rw [show (1 / 4 : ℝ) = (1 / 2 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    linarith
  have hα_eq : α = 1 - t ^ 2 := by linarith
  have hsq_pos : 0 ≤ Real.sqrt α * (1 + t) := mul_nonneg (Real.sqrt_nonneg α) (by linarith)
  have hsq_diff : (1 + t ^ 2) ^ 2 ≤ (Real.sqrt α * (1 + t)) ^ 2 := by
    have hα2 : Real.sqrt α ^ 2 = α := Real.sq_sqrt (by linarith)
    have hrhs : (Real.sqrt α * (1 + t)) ^ 2 = (1 - t ^ 2) * (1 + t) ^ 2 := by
      calc (Real.sqrt α * (1 + t)) ^ 2 = Real.sqrt α ^ 2 * (1 + t) ^ 2 := by ring
        _ = α * (1 + t) ^ 2 := by rw [hα2]
        _ = (1 - t ^ 2) * (1 + t) ^ 2 := by rw [hα_eq]
    rw [hrhs]
    have hfac : (1 - t ^ 2) * (1 + t) ^ 2 - (1 + t ^ 2) ^ 2 = 2 * t * (1 - t - t ^ 2 - t ^ 3) := by
      ring
    have ht3 : t ^ 3 ≤ 1 / 8 := by nlinarith
    have hpoly : 0 ≤ 1 - t - t ^ 2 - t ^ 3 := by nlinarith
    nlinarith
  have hmain : 1 + t ^ 2 ≤ Real.sqrt α * (1 + t) := by
    nlinarith
  linarith

/-- Exact `2×2` trace-norm eigenvalue identity for the rank-2 Hermitian operator
    `|ξ⟩⟨ξ| - |Qξ⟩⟨Qξ|` with `u = ‖Qξ‖` and `v = ‖Q⊥ξ‖`:
    its eigenvalues `λ_± = (v² ± √(v⁴ + 4 u² v²)) / 2` satisfy `λ_+ ≥ 0`, `λ_- ≤ 0`,
    and `|λ_+| + |λ_-| = √(v² (v² + 4 u²))` (equaling `√(ε (4 - 3ε))` when `u² = 1 - ε, v² = ε`). -/
theorem optimal_gns_gentle_two_by_two_trace_norm (u v : ℝ) :
    let D := Real.sqrt (v ^ 4 + 4 * u ^ 2 * v ^ 2)
    let lam_p := (v ^ 2 + D) / 2
    let lam_m := (v ^ 2 - D) / 2
    0 ≤ lam_p ∧ lam_m ≤ 0 ∧
    |lam_p| + |lam_m| = Real.sqrt (v ^ 2 * (v ^ 2 + 4 * u ^ 2)) := by
  dsimp only
  have hsq : v ^ 4 ≤ v ^ 4 + 4 * u ^ 2 * v ^ 2 := by nlinarith [sq_nonneg (u * v)]
  have hD_ge : v ^ 2 ≤ Real.sqrt (v ^ 4 + 4 * u ^ 2 * v ^ 2) := by
    have h1 : Real.sqrt (v ^ 4) ≤ Real.sqrt (v ^ 4 + 4 * u ^ 2 * v ^ 2) := Real.sqrt_le_sqrt hsq
    have h2 : Real.sqrt (v ^ 4) = v ^ 2 := by
      rw [show v ^ 4 = (v ^ 2) ^ 2 by ring, Real.sqrt_sq (sq_nonneg v)]
    linarith
  have hD_nn : 0 ≤ Real.sqrt (v ^ 4 + 4 * u ^ 2 * v ^ 2) := Real.sqrt_nonneg _
  have hp : 0 ≤ (v ^ 2 + Real.sqrt (v ^ 4 + 4 * u ^ 2 * v ^ 2)) / 2 := by nlinarith [sq_nonneg v]
  have hm : (v ^ 2 - Real.sqrt (v ^ 4 + 4 * u ^ 2 * v ^ 2)) / 2 ≤ 0 := by linarith
  refine ⟨hp, hm, ?_⟩
  rw [abs_of_nonneg hp, abs_of_nonpos hm]
  have hring : v ^ 4 + 4 * u ^ 2 * v ^ 2 = v ^ 2 * (v ^ 2 + 4 * u ^ 2) := by ring
  rw [← hring]
  ring

/-- Optimal GNS projection gentle-measurement constant improves the Cauchy--Schwarz bound:
    `√(ε (4 - 3ε)) ≤ √ε (1 + √(1 - ε))` for all `ε ∈ [0, 1]`. -/
theorem optimal_gns_gentle_le_sharpened {ε : ℝ} (h0 : 0 ≤ ε) (h1 : ε ≤ 1) :
    Real.sqrt (ε * (4 - 3 * ε)) ≤ Real.sqrt ε * (1 + Real.sqrt (1 - ε)) := by
  set r := Real.sqrt (1 - ε)
  have hr0 : 0 ≤ r := Real.sqrt_nonneg (1 - ε)
  have hr1 : r ≤ 1 := Real.sqrt_le_one.mpr (by linarith)
  have hr2 : r ^ 2 = 1 - ε := Real.sq_sqrt (by linarith)
  have hε2 : Real.sqrt ε ^ 2 = ε := Real.sq_sqrt h0
  have hrhs_nn : 0 ≤ Real.sqrt ε * (1 + r) := mul_nonneg (Real.sqrt_nonneg ε) (by linarith)
  have hsq_le : ε * (4 - 3 * ε) ≤ (Real.sqrt ε * (1 + r)) ^ 2 := by
    have hexp : (Real.sqrt ε * (1 + r)) ^ 2 = ε * (2 - ε + 2 * r) := by
      calc (Real.sqrt ε * (1 + r)) ^ 2
          = Real.sqrt ε ^ 2 * (1 + 2 * r + r ^ 2) := by ring
        _ = ε * (1 + 2 * r + (1 - ε)) := by rw [hε2, hr2]
        _ = ε * (2 - ε + 2 * r) := by ring
    rw [hexp]
    have hdiff : ε * (2 - ε + 2 * r) - ε * (4 - 3 * ε) = 2 * ε * (r - r ^ 2) := by
      nlinarith [hr2]
    have hrr : 0 ≤ r - r ^ 2 := by nlinarith
    nlinarith
  calc Real.sqrt (ε * (4 - 3 * ε))
      ≤ Real.sqrt ((Real.sqrt ε * (1 + r)) ^ 2) := Real.sqrt_le_sqrt hsq_le
    _ = Real.sqrt ε * (1 + r) := Real.sqrt_sq hrhs_nn

/-- Strict superiority of the optimal GNS projection gentle-measurement constant for `ε ∈ (0, 1)`:
    `√(ε (4 - 3ε)) < √ε (1 + √(1 - ε))`. -/
theorem optimal_gns_gentle_lt_sharpened {ε : ℝ} (h0 : 0 < ε) (h1 : ε < 1) :
    Real.sqrt (ε * (4 - 3 * ε)) < Real.sqrt ε * (1 + Real.sqrt (1 - ε)) := by
  set r := Real.sqrt (1 - ε)
  have hr0 : 0 < r := Real.sqrt_pos.mpr (by linarith)
  have hr1 : r < 1 := (Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)).mpr (by linarith)
  have hr2 : r ^ 2 = 1 - ε := Real.sq_sqrt (by linarith)
  have hε2 : Real.sqrt ε ^ 2 = ε := Real.sq_sqrt (le_of_lt h0)
  have hrhs_nn : 0 ≤ Real.sqrt ε * (1 + r) := mul_nonneg (Real.sqrt_nonneg ε) (by linarith)
  have hsq_lt : ε * (4 - 3 * ε) < (Real.sqrt ε * (1 + r)) ^ 2 := by
    have hexp : (Real.sqrt ε * (1 + r)) ^ 2 = ε * (2 - ε + 2 * r) := by
      calc (Real.sqrt ε * (1 + r)) ^ 2
          = Real.sqrt ε ^ 2 * (1 + 2 * r + r ^ 2) := by ring
        _ = ε * (1 + 2 * r + (1 - ε)) := by rw [hε2, hr2]
        _ = ε * (2 - ε + 2 * r) := by ring
    rw [hexp]
    have hdiff : ε * (2 - ε + 2 * r) - ε * (4 - 3 * ε) = 2 * ε * (r - r ^ 2) := by
      nlinarith [hr2]
    have hrr : 0 < r * (1 - r) := mul_pos hr0 (by linarith)
    nlinarith
  calc Real.sqrt (ε * (4 - 3 * ε))
      < Real.sqrt ((Real.sqrt ε * (1 + r)) ^ 2) := Real.sqrt_lt_sqrt (by nlinarith) hsq_lt
    _ = Real.sqrt ε * (1 + r) := Real.sqrt_sq hrhs_nn

/-- Exact monotonicity and maximum upper bound for `g(u) = √(u (4 - 3u))` over `u ∈ [0, α]`:
    with `α̃ = min α (2/3)`, `g(u) ≤ g(α̃)` for every `0 ≤ u ≤ α`,
    and `u = α̃ ∈ [0, α]` attains this maximum (`max_{0 ≤ u ≤ α} g(u) = g(α̃)`). -/
theorem optimal_gns_gentle_max_bound {α : ℝ} (hα0 : 0 ≤ α) :
    let aTilde := min α (2 / 3 : ℝ)
    0 ≤ aTilde ∧ aTilde ≤ α ∧
    ∀ u : ℝ, 0 ≤ u → u ≤ α →
      Real.sqrt (u * (4 - 3 * u)) ≤ Real.sqrt (aTilde * (4 - 3 * aTilde)) := by
  dsimp only
  refine ⟨le_min hα0 (by norm_num), min_le_left α (2 / 3), ?_⟩
  intro u hu0 huα
  apply Real.sqrt_le_sqrt
  by_cases h : α ≤ 2 / 3
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right (le_of_not_ge h)]
    nlinarith [sq_nonneg (u - 2 / 3)]

/-- Eigenvector-free norm-subunit backward bound: approximate spectral-projection
    states `ω_ε` yield `μ ≤ δ_B` without assuming `μ` is an eigenvalue of `E`. -/
theorem approx_state_norm_subunit_backward {μ δ_B : ℝ} (hμ0 : 0 < μ) (hμ1 : μ < 1)
    (happrox : ∀ ε > 0, (1 - μ) * (μ - ε) ≤ δ_B * (1 - μ + ε)) :
    μ ≤ δ_B := by
  by_contra hlt
  push Not at hlt
  have hgap : 0 < 1 - μ := by linarith
  have hdiff : 0 < (1 - μ) * (μ - δ_B) := mul_pos hgap (by linarith)
  have hdenom : 0 < 1 - μ + |δ_B| + 1 := by
    have := abs_nonneg δ_B
    linarith
  let ε : ℝ := (1 - μ) * (μ - δ_B) / (2 * (1 - μ + |δ_B| + 1))
  have hε : 0 < ε := div_pos hdiff (by positivity)
  have hbound := happrox ε hε
  have hδB_le : δ_B ≤ |δ_B| := le_abs_self δ_B
  have h1 : (1 - μ) * (μ - δ_B) ≤ (1 - μ + δ_B) * ε := by linarith
  have h2 : (1 - μ + δ_B) * ε ≤ (1 - μ + |δ_B| + 1) * ε := by
    apply mul_le_mul_of_nonneg_right _ (le_of_lt hε)
    linarith
  have h3 : (1 - μ + |δ_B| + 1) * ε = (1 - μ) * (μ - δ_B) / 2 := by
    dsimp [ε]
    field_simp [ne_of_gt hdenom]
  linarith

/-- Eigenvector-free norm-subunit additive obstruction `1 ≤ δ_F + δ_B`. -/
theorem approx_state_norm_subunit_additive {μ δ_F δ_B : ℝ} (hμ0 : 0 < μ) (hμ1 : μ < 1)
    (hF : 1 - μ ≤ δ_F)
    (happrox : ∀ ε > 0, (1 - μ) * (μ - ε) ≤ δ_B * (1 - μ + ε)) :
    1 ≤ δ_F + δ_B := by
  have hB : μ ≤ δ_B := approx_state_norm_subunit_backward hμ0 hμ1 happrox
  linarith

/-- Eigenvector-free strictly-invertible backward bound (`λ = inf spec(E) ∈ (0, 1)`):
    approximate spectral states yield `1 - λ ≤ δ_B` without eigenvectors. -/
theorem approx_state_invertible_backward {lam δ_B : ℝ} (h0 : 0 < lam) (h1 : lam < 1)
    (happrox : ∀ ε > 0, lam * (1 - lam - ε) ≤ δ_B * (lam + ε)) :
    1 - lam ≤ δ_B := by
  by_contra hlt
  push Not at hlt
  have hdiff : 0 < lam * (1 - lam - δ_B) := mul_pos h0 (by linarith)
  have hdenom : 0 < lam + |δ_B| + 1 := by
    have := abs_nonneg δ_B
    linarith
  let ε : ℝ := lam * (1 - lam - δ_B) / (2 * (lam + |δ_B| + 1))
  have hε : 0 < ε := div_pos hdiff (by positivity)
  have hbound := happrox ε hε
  have hδB_le : δ_B ≤ |δ_B| := le_abs_self δ_B
  have h1 : lam * (1 - lam - δ_B) ≤ (lam + δ_B) * ε := by linarith
  have h2 : (lam + δ_B) * ε ≤ (lam + |δ_B| + 1) * ε := by
    apply mul_le_mul_of_nonneg_right _ (le_of_lt hε)
    linarith
  have h3 : (lam + |δ_B| + 1) * ε = lam * (1 - lam - δ_B) / 2 := by
    dsimp [ε]
    field_simp [ne_of_gt hdenom]
  linarith

/-- Eigenvector-free strictly-invertible additive obstruction `1 ≤ δ_F + δ_B`. -/
theorem approx_state_invertible_additive {lam δ_F δ_B : ℝ} (h0 : 0 < lam) (h1 : lam < 1)
    (hF : lam ≤ δ_F)
    (happrox : ∀ ε > 0, lam * (1 - lam - ε) ≤ δ_B * (lam + ε)) :
    1 ≤ δ_F + δ_B := by
  have hB : 1 - lam ≤ δ_B := approx_state_invertible_backward h0 h1 happrox
  linarith

/-- Logistic spectrum `λ_n = (1 + 2^{-n})^{-1}` on `n ∈ ℤ` for the properly infinite
    single-Kraus counterexample (strictly faithful, no eigenvalue `0` or `1`). -/
noncomputable def logisticWeight (n : ℤ) : ℝ :=
  (1 + (2 : ℝ) ^ (-n))⁻¹

theorem logisticWeight_pos (n : ℤ) : 0 < logisticWeight n := by
  unfold logisticWeight
  have hpow : (0 : ℝ) < (2 : ℝ) ^ (-n) := zpow_pos (by norm_num : (0 : ℝ) < 2) (-n)
  positivity

theorem logisticWeight_lt_one (n : ℤ) : logisticWeight n < 1 := by
  unfold logisticWeight
  have hpow : (0 : ℝ) < (2 : ℝ) ^ (-n) := zpow_pos (by norm_num : (0 : ℝ) < 2) (-n)
  rw [inv_lt_one_iff₀]
  right
  linarith

theorem one_sub_logisticWeight (n : ℤ) :
    1 - logisticWeight n = (2 : ℝ) ^ (-n) * logisticWeight n := by
  unfold logisticWeight
  have hpow : (0 : ℝ) < (2 : ℝ) ^ (-n) := zpow_pos (by norm_num : (0 : ℝ) < 2) (-n)
  have hne : (1 + (2 : ℝ) ^ (-n)) ≠ 0 := by linarith
  field_simp [hne]
  ring

theorem logisticWeight_neg (n : ℤ) :
    logisticWeight (-n) = 1 - logisticWeight n := by
  rw [one_sub_logisticWeight]
  unfold logisticWeight
  have h1 : (0 : ℝ) < (2 : ℝ) ^ n := zpow_pos (by norm_num : (0 : ℝ) < 2) n
  have h2 : (0 : ℝ) < (2 : ℝ) ^ (-n) := zpow_pos (by norm_num : (0 : ℝ) < 2) (-n)
  have hmul : (2 : ℝ) ^ (-n) * (2 : ℝ) ^ n = 1 := by
    rw [← zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0)]
    simp
  have hne1 : 1 + (2 : ℝ) ^ (- -n) ≠ 0 := by
    rw [neg_neg]
    linarith
  have hne2 : 1 + (2 : ℝ) ^ (-n) ≠ 0 := by linarith
  rw [neg_neg]
  field_simp [hne1, hne2]
  nlinarith

/-- Explicit injective shift map `φ_0(k, n) : ℤ → ℤ` sending `ℤ` injectively into `ℤ_{\ge k}`:
    even offsets `2n + k` for `n ≥ 0`, odd offsets `2(-n) - 1 + k` for `n < 0`. -/
def shiftMap0 (k : ℕ) (n : ℤ) : ℤ :=
  if 0 ≤ n then 2 * n + (k : ℤ) else 2 * (-n) - 1 + (k : ℤ)

/-- `shiftMap0 k` is strictly injective on `ℤ` (ensuring pairwise orthogonality of target
    projections `Q_{φ_0(n)}` and single-Kraus structure `K_0^* K_0 = E_0`). -/
theorem shiftMap0_injective (k : ℕ) : Function.Injective (shiftMap0 k) := by
  intro a b h
  unfold shiftMap0 at h
  split_ifs at h with ha hb hb <;> omega

/-- Every target index satisfies `φ_0(k, n) ≥ k` AND `φ_0(k, n) ≥ n + k`. -/
theorem shiftMap0_ge_k (k : ℕ) (n : ℤ) : (k : ℤ) ≤ shiftMap0 k n := by
  unfold shiftMap0
  split_ifs with h <;> omega

theorem shiftMap0_ge_add_k (k : ℕ) (n : ℤ) : n + (k : ℤ) ≤ shiftMap0 k n := by
  unfold shiftMap0
  split_ifs with h <;> omega

/-- Forward relative-CPL bound for the properly infinite single-Kraus shift counterexample:
    `1 - λ_{φ_0(k, n)} ≤ 2^{-k}` uniformly for all `n : ℤ`. -/
theorem properly_infinite_shift_forward_bound (k : ℕ) (n : ℤ) :
    1 - logisticWeight (shiftMap0 k n) ≤ (2 : ℝ) ^ (-(k : ℤ)) := by
  rw [one_sub_logisticWeight]
  have hlt : logisticWeight (shiftMap0 k n) < 1 := logisticWeight_lt_one _
  have hge : (k : ℤ) ≤ shiftMap0 k n := shiftMap0_ge_k k n
  have hpow : (2 : ℝ) ^ (-(shiftMap0 k n)) ≤ (2 : ℝ) ^ (-(k : ℤ)) := by
    exact zpow_le_zpow_right₀ (by norm_num : (1 : ℝ) ≤ 2) (by omega)
  have hpos : (0 : ℝ) < (2 : ℝ) ^ (-(shiftMap0 k n)) := zpow_pos (by norm_num : (0 : ℝ) < 2) _
  nlinarith

/-- Backward relative-CPL bound for the properly infinite single-Kraus shift counterexample:
    `λ_n * (1 - λ_{φ_0(k, n)}) ≤ 2 * 2^{-k} * (1 - λ_n)` uniformly for all `n : ℤ`. -/
theorem properly_infinite_shift_backward_bound (k : ℕ) (n : ℤ) :
    logisticWeight n * (1 - logisticWeight (shiftMap0 k n))
      ≤ 2 * (2 : ℝ) ^ (-(k : ℤ)) * (1 - logisticWeight n) := by
  by_cases hn : 0 ≤ n
  · -- Case n ≥ 0: φ_0(k, n) ≥ n + k implies 2^{-φ_0(k,n)} ≤ 2^{-k} * 2^{-n}
    rw [one_sub_logisticWeight (shiftMap0 k n), one_sub_logisticWeight n]
    have hge : n + (k : ℤ) ≤ shiftMap0 k n := shiftMap0_ge_add_k k n
    have hpow : (2 : ℝ) ^ (-(shiftMap0 k n)) ≤ (2 : ℝ) ^ (-(n + (k : ℤ))) :=
      zpow_le_zpow_right₀ (by norm_num : (1 : ℝ) ≤ 2) (by omega)
    have hsplit : (2 : ℝ) ^ (-(n + (k : ℤ))) = (2 : ℝ) ^ (-(k : ℤ)) * (2 : ℝ) ^ (-n) := by
      rw [← zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0)]
      congr 1; omega
    have hlam_pos : 0 < logisticWeight n := logisticWeight_pos n
    have hlam_phi_lt : logisticWeight (shiftMap0 k n) < 1 := logisticWeight_lt_one _
    have hpow_pos : (0 : ℝ) < (2 : ℝ) ^ (-(shiftMap0 k n)) := zpow_pos (by norm_num : (0 : ℝ) < 2) _
    have h2n_pos : (0 : ℝ) < (2 : ℝ) ^ (-n) := zpow_pos (by norm_num : (0 : ℝ) < 2) _
    have h2k_pos : (0 : ℝ) < (2 : ℝ) ^ (-(k : ℤ)) := zpow_pos (by norm_num : (0 : ℝ) < 2) _
    have hstep1 : (2 : ℝ) ^ (-(shiftMap0 k n)) * logisticWeight (shiftMap0 k n)
        ≤ (2 : ℝ) ^ (-(k : ℤ)) * (2 : ℝ) ^ (-n) := by
      nlinarith
    nlinarith
  · -- Case n < 0: 2^{-n} ≥ 2 > 1, so 1 - λ_n > 1/2, while λ_n < 1 and 1 - λ_{φ_0} ≤ 2^{-k}
    push Not at hn
    have hfwd := properly_infinite_shift_forward_bound k n
    have hlam_lt : logisticWeight n < 1 := logisticWeight_lt_one n
    have hlam_pos : 0 < logisticWeight n := logisticWeight_pos n
    have h2n_ge1 : (1 : ℝ) ≤ (2 : ℝ) ^ (-n) := by
      have : (0 : ℤ) ≤ -n := by omega
      exact one_le_zpow₀ (by norm_num : (1 : ℝ) ≤ 2) this
    have h1sub_ge_half : (1 : ℝ) / 2 ≤ 1 - logisticWeight n := by
      rw [one_sub_logisticWeight]
      unfold logisticWeight
      have hpos : (0 : ℝ) < 1 + (2 : ℝ) ^ (-n) := by linarith
      rw [← div_eq_mul_inv, div_le_div_iff₀ (by norm_num : (0 : ℝ) < 2) hpos]
      linarith
    have h2k_pos : (0 : ℝ) < (2 : ℝ) ^ (-(k : ℤ)) := zpow_pos (by norm_num : (0 : ℝ) < 2) _
    have h1sub_phi_pos : 0 < 1 - logisticWeight (shiftMap0 k n) := by
      linarith [logisticWeight_lt_one (shiftMap0 k n)]
    nlinarith

/-- Exact identity `1 - λ_m = (2^m + 1)⁻¹` for the logistic spectrum `λ_m = (1 + 2^{-m})^{-1}`. -/
theorem one_sub_logisticWeight_eq_inv (m : ℤ) :
    1 - logisticWeight m = ((2 : ℝ) ^ m + 1)⁻¹ := by
  unfold logisticWeight
  have h1 : (0 : ℝ) < (2 : ℝ) ^ m := zpow_pos (by norm_num : (0 : ℝ) < 2) m
  have h2 : (0 : ℝ) < (2 : ℝ) ^ (-m) := zpow_pos (by norm_num : (0 : ℝ) < 2) (-m)
  have hmul : (2 : ℝ) ^ (-m) * (2 : ℝ) ^ m = 1 := by
    rw [← zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0)]
    simp
  have hne1 : 1 + (2 : ℝ) ^ (-m) ≠ 0 := by linarith
  have hne2 : (2 : ℝ) ^ m + 1 ≠ 0 := by linarith
  field_simp [hne1, hne2]
  nlinarith

/-- Exact tight forward value for the properly infinite single-Kraus shift counterexample:
    `1 - λ_{φ_0(k, n)} ≤ (2^k + 1)⁻¹` for all `n : ℤ`, with exact equality at `n = 0`. -/
theorem properly_infinite_shift_forward_exact (k : ℕ) :
    (∀ n : ℤ, 1 - logisticWeight (shiftMap0 k n) ≤ ((2 : ℝ) ^ k + 1)⁻¹) ∧
    1 - logisticWeight (shiftMap0 k 0) = ((2 : ℝ) ^ k + 1)⁻¹ := by
  constructor
  · intro n
    rw [one_sub_logisticWeight_eq_inv]
    have hge : (k : ℤ) ≤ shiftMap0 k n := shiftMap0_ge_k k n
    have hpow : (2 : ℝ) ^ (k : ℤ) ≤ (2 : ℝ) ^ (shiftMap0 k n) :=
      zpow_le_zpow_right₀ (by norm_num : (1 : ℝ) ≤ 2) hge
    have hpow_nat : (2 : ℝ) ^ (k : ℤ) = (2 : ℝ) ^ k := zpow_natCast (2 : ℝ) k
    have hpos : (0 : ℝ) < (2 : ℝ) ^ k + 1 := by positivity
    exact inv_anti₀ hpos (by linarith)
  · rw [one_sub_logisticWeight_eq_inv]
    have h0 : shiftMap0 k 0 = (k : ℤ) := by
      unfold shiftMap0
      simp
    rw [h0, zpow_natCast]

/-- Exact tight backward value for the properly infinite single-Kraus shift counterexample:
    `λ_n * (1 - λ_{φ_0(k, n)}) ≤ (2^k + 1)⁻¹ * (1 - λ_n)` for all `n : ℤ`,
    with exact equality at `n = 0` (yielding exact `δ_F = δ_B = (2^k + 1)⁻¹` and sum `2 / (2^k + 1)`). -/
theorem properly_infinite_shift_backward_exact (k : ℕ) :
    (∀ n : ℤ, logisticWeight n * (1 - logisticWeight (shiftMap0 k n))
      ≤ ((2 : ℝ) ^ k + 1)⁻¹ * (1 - logisticWeight n)) ∧
    logisticWeight 0 * (1 - logisticWeight (shiftMap0 k 0))
      = ((2 : ℝ) ^ k + 1)⁻¹ * (1 - logisticWeight 0) := by
  constructor
  · intro n
    rw [one_sub_logisticWeight_eq_inv (shiftMap0 k n), one_sub_logisticWeight n]
    have hlam_pos : 0 < logisticWeight n := logisticWeight_pos n
    have h2n_pos : (0 : ℝ) < (2 : ℝ) ^ n := zpow_pos (by norm_num : (0 : ℝ) < 2) n
    have h2mn_pos : (0 : ℝ) < (2 : ℝ) ^ (-n) := zpow_pos (by norm_num : (0 : ℝ) < 2) (-n)
    have h2k_pos : (0 : ℝ) < (2 : ℝ) ^ k := by positivity
    have h2phi_pos : (0 : ℝ) < (2 : ℝ) ^ (shiftMap0 k n) :=
      zpow_pos (by norm_num : (0 : ℝ) < 2) (shiftMap0 k n)
    have hmul_n : (2 : ℝ) ^ n * (2 : ℝ) ^ (-n) = 1 := by
      rw [← zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0)]
      simp
    have hkey : (2 : ℝ) ^ n * ((2 : ℝ) ^ k + 1) ≤ (2 : ℝ) ^ (shiftMap0 k n) + 1 := by
      by_cases hn0 : n = 0
      · subst hn0
        have h0 : shiftMap0 k 0 = (k : ℤ) := by unfold shiftMap0; simp
        rw [h0, zpow_natCast]
        simp
      · by_cases hnpos : 1 ≤ n
        · have hphi : shiftMap0 k n = 2 * n + (k : ℤ) := by
            unfold shiftMap0
            exact ite_eq_left_iff.mpr (fun h => absurd (by omega : 0 ≤ n) h)
          rw [hphi]
          have hsplit : (2 : ℝ) ^ (2 * n + (k : ℤ)) = ((2 : ℝ) ^ n) ^ 2 * (2 : ℝ) ^ k := by
            rw [zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0), zpow_natCast]
            have h2n : (2 : ℝ) ^ (2 * n) = ((2 : ℝ) ^ n) ^ 2 := by
              rw [show 2 * n = n + n by ring, zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0)]
              ring
            rw [h2n]
          rw [hsplit]
          have h2n_ge2 : (2 : ℝ) ≤ (2 : ℝ) ^ n := by
            have := zpow_le_zpow_right₀ (by norm_num : (1 : ℝ) ≤ 2) hnpos
            simpa using this
          have h2k_ge1 : (1 : ℝ) ≤ (2 : ℝ) ^ k := one_le_pow₀ (by norm_num : (1 : ℝ) ≤ 2)
          have hfact : ((2 : ℝ) ^ n) ^ 2 * (2 : ℝ) ^ k + 1 - (2 : ℝ) ^ n * ((2 : ℝ) ^ k + 1)
              = ((2 : ℝ) ^ n - 1) * ((2 : ℝ) ^ n * (2 : ℝ) ^ k - 1) := by ring
          have hterm1 : (0 : ℝ) ≤ (2 : ℝ) ^ n - 1 := by linarith
          have hterm2 : (0 : ℝ) ≤ (2 : ℝ) ^ n * (2 : ℝ) ^ k - 1 := by nlinarith
          have hprod_nn : 0 ≤ ((2 : ℝ) ^ n - 1) * ((2 : ℝ) ^ n * (2 : ℝ) ^ k - 1) :=
            mul_nonneg hterm1 hterm2
          linarith
        · have hnneg : n ≤ -1 := by omega
          have h2n_le1 : (2 : ℝ) ^ n ≤ 1 := by
            have := zpow_le_zpow_right₀ (by norm_num : (1 : ℝ) ≤ 2) (by omega : n ≤ 0)
            simpa using this
          have hge_k : (k : ℤ) ≤ shiftMap0 k n := shiftMap0_ge_k k n
          have hnk_le_phi : n + (k : ℤ) ≤ shiftMap0 k n := by omega
          have hpow1 : (2 : ℝ) ^ (n + (k : ℤ)) ≤ (2 : ℝ) ^ (shiftMap0 k n) :=
            zpow_le_zpow_right₀ (by norm_num : (1 : ℝ) ≤ 2) hnk_le_phi
          have hprod : (2 : ℝ) ^ n * (2 : ℝ) ^ k = (2 : ℝ) ^ (n + (k : ℤ)) := by
            rw [← zpow_natCast (2 : ℝ) k, ← zpow_add₀ (by norm_num : (2 : ℝ) ≠ 0)]
          nlinarith
    have hinv : ((2 : ℝ) ^ (shiftMap0 k n) + 1)⁻¹ ≤ ((2 : ℝ) ^ k + 1)⁻¹ * (2 : ℝ) ^ (-n) := by
      have hd1 : (0 : ℝ) < (2 : ℝ) ^ (shiftMap0 k n) + 1 := by linarith
      have hd2 : (0 : ℝ) < (2 : ℝ) ^ k + 1 := by linarith
      rw [← one_div, show ((2 : ℝ) ^ k + 1)⁻¹ * (2 : ℝ) ^ (-n) = (2 : ℝ) ^ (-n) / ((2 : ℝ) ^ k + 1) by ring]
      rw [div_le_div_iff₀ hd1 hd2]
      have hmul2 : ((2 : ℝ) ^ k + 1) * ((2 : ℝ) ^ n * (2 : ℝ) ^ (-n))
          ≤ ((2 : ℝ) ^ (shiftMap0 k n) + 1) * (2 : ℝ) ^ (-n) := by
        have hstep : ((2 : ℝ) ^ k + 1) * (2 : ℝ) ^ n ≤ (2 : ℝ) ^ (shiftMap0 k n) + 1 := by linarith
        have := mul_le_mul_of_nonneg_right hstep (le_of_lt h2mn_pos)
        linarith
      rw [hmul_n] at hmul2
      linarith
    nlinarith
  · rw [one_sub_logisticWeight_eq_inv (shiftMap0 k 0), one_sub_logisticWeight 0]
    have h0 : shiftMap0 k 0 = (k : ℤ) := by unfold shiftMap0; simp
    rw [h0, zpow_natCast]
    simp [mul_comm]

/-- Type `II_1` diffuse abelian subalgebra linear diffeomorphism counterexample on `[0, 1]`:
    for `E_0(s) = s`, `E_1(s) = 1 - s`, `φ_0(s) = 1 - ε (1 - s)`,
    both forward and backward inequalities hold identically with constant `ε`. -/
theorem diffuse_masa_diffeomorphism_bounds {ε s : ℝ} (hε : 0 ≤ ε) (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    s * (1 - (1 - ε * (1 - s))) ≤ ε * s ∧
    s * (1 - (1 - ε * (1 - s))) ≤ ε * (1 - s) := by
  have heq : s * (1 - (1 - ε * (1 - s))) = ε * s * (1 - s) := by ring
  rw [heq]
  have h1 : 0 ≤ ε * s := mul_nonneg hε hs0
  have h2 : 0 ≤ ε * (1 - s) := mul_nonneg hε (by linarith)
  constructor <;> nlinarith

end OSTQD_TYPEIII_COMB
