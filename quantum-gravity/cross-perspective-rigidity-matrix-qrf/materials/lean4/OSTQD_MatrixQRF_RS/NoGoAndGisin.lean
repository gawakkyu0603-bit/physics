import OSTQD_MatrixQRF_RS.ExactRSRigidity

/-!
# OSTQD_MatrixQRF_RS.NoGoAndGisin

Theorem 1(c) & Proposition 1 — Exact RS No-Go Theorems (Observer-Free Rank-1 Replacers,
Positivity-Improving & Arbitrary-Power Primitive Channels, General Arbitrary-Dimension Unitary
Channels, Bit-Flip, Completely Depolarizing), Partial-Dephasing `δ_c² / 4` Exact Optimum & Lower
Bound, Ensemble-Dependent Gisin Signaling Witness, Rare-Branch Joint-vs-Conditional Separation,
and Algebraic `M_3(ℂ)` Commutant Multiplicity Contrast (`m_q = 1` vs `m_q = 2`):

- **Observer-Free Rank-1 Replacer Exact & 2-Branch Quantitative No-Go (plus `M = 3` Witness)**:
  on any rank-1 replacer `Φ(ρ) = Tr(ρ) |ψ₀⟩⟨ψ₀|`, exact RS forces `E₁ = 0 ∨ E₂ = 0`, any
  nontrivial 2-branch (`M = 2` or bipartition) split with operator weights `w₁, w₂ > 0` obeys
  the sharp universal floor `max (w₁ (1 - p)) (w₂ p) ≥ w₁ w₂ / (w₁ + w₂)`, while an explicit
  3-branch (`M = 3`) counterexample `K_j = |0⟩⟨j|` shows `M = 2` / bipartition is essential;
- **Positivity-Improving & Arbitrary-Power Primitive Channel No-Go (Arbitrary Dimension `d`)**:
  if `Φ` is positivity-improving (`Φ(P) > 0` for nonzero `P ≥ 0`) or more generally primitive
  (`∃ n, Φ^[n](P) > 0`), no two nonzero orthogonal projectors can be `Φ`-absorbing;
- **Exact Bit-Flip (`σ_x`) & Completely Depolarizing No-Go Witnesses**;
- **Partial Dephasing Exact Optimal CPL Defect, `M = 2` Sharp Floor, General-`M` Safe Floor,
  and `M = 3` Counterexample**: `Φ_{δ_c} = δ_c id + (1 - δ_c) Φ_deph` is unraveled by
  `K₁ = cos θ P₀ + sin θ P₁`, `K₂ = sin θ P₀ + cos θ P₁` (`sin 2θ = δ_c`) with exact
  cross-branch defect `δ_c² / 4`; for any two-branch (`M = 2`) sector-separated CP split,
  `ε ≥ δ_c² / 4` holds sharply, while for general `M ≥ 2` coarse-graining gives the safe floor
  `ε ≥ δ_c² / (4(M - 1))`, and an explicit 3-branch (`M = 3`) witness at `δ_c = 24/25`
  strictly violates `δ_c² / 4` (`72/625 < 144/625`) while obeying `a = 16/25 > 1/2 > 9/25 = b`;
- **Ensemble-Dependent Gisin Wall for State-Dependent `P_x(ρ)`**: exact zero EPR signaling for
  linear RS (`α = 0`) contrasted with strictly positive superluminal trace difference whenever
  pointer basis angle shifts nonlinearly with `⟨σ_x⟩_ρ²`;
- **Algebraic `M_3(ℂ)` Commutant Multiplicity Contrast (`m_q = 1` vs `m_q = 2`)**: on `M_3(ℂ)`,
  non-degenerate `diag(0, 1, 2)` has strictly diagonal (Abelian) commutant, whereas degenerate
  `diag(0, 1, 1)` admits non-commuting elements `X, Z` in its commutant (purely algebraic;
  RS-instrument existence additionally requires channel output block-diagonality and absorption).
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixQRF_RS

/-- **Theorem 1(c.1) — Observer-Free Rank-1 Replacer Exact No-Go (Scalar Reduction)**:
If a rank-1 replacer `Φ(ρ) = Tr(ρ) |ψ₀⟩⟨ψ₀|` is split into `I₁(ρ) = Tr(E₁ ρ) |ψ₀⟩⟨ψ₀|`
and `I₂(ρ) = Tr(E₂ ρ) |ψ₀⟩⟨ψ₀|` with `⟨ψ₀|E₁|ψ₀⟩ + ⟨ψ₀|E₂|ψ₀⟩ = 1` (`p + (1-p) = 1`),
then `w₁ (1 - p) = 0 ∧ w₂ p = 0` forces `w₁ = 0 ∨ w₂ = 0` (no nontrivial `M ≥ 2` RS split). -/
theorem rank1_replacer_exact_nogo {w1 w2 p : ℝ}
    (h12 : w1 * (1 - p) = 0) (h21 : w2 * p = 0) :
    w1 = 0 ∨ w2 = 0 := by
  rcases mul_eq_zero.mp h12 with hw1 | hp1
  · exact Or.inl hw1
  · rcases mul_eq_zero.mp h21 with hw2 | hp0
    · exact Or.inr hw2
    · linarith

/-- **Theorem 1(c.2) — Observer-Free Rank-1 Replacer Sharp 2-Branch (`M = 2` / Bipartition) Floor**:
For ANY positive branch weights `w₁, w₂ > 0` and ANY `p ∈ ℝ`,
`max (w₁ * (1 - p)) (w₂ * p) ≥ w₁ * w₂ / (w₁ + w₂)`. -/
theorem rank1_replacer_quantitative_lower_bound {w1 w2 p : ℝ}
    (hw1 : 0 < w1) (hw2 : 0 < w2) :
    w1 * w2 / (w1 + w2) ≤ max (w1 * (1 - p)) (w2 * p) := by
  have hsum : 0 < w1 + w2 := by linarith
  by_cases hp : p ≤ w1 / (w1 + w2)
  · refine le_trans ?_ (le_max_left _ _)
    have h1mp : w2 / (w1 + w2) ≤ 1 - p := by
      have : w1 / (w1 + w2) + w2 / (w1 + w2) = 1 := by field_simp [ne_of_gt hsum]
      linarith
    have := mul_le_mul_of_nonneg_left h1mp (le_of_lt hw1)
    linarith [show w1 * (w2 / (w1 + w2)) = w1 * w2 / (w1 + w2) by ring]
  · push Not at hp
    refine le_trans ?_ (le_max_right _ _)
    have := mul_le_mul_of_nonneg_left (le_of_lt hp) (le_of_lt hw2)
    linarith [show w2 * (w1 / (w1 + w2)) = w1 * w2 / (w1 + w2) by ring]

/-- **Theorem 1(c.3) — Positivity-Improving Full-Rank Channel No-Go (Arbitrary Dimension `d`)**:
If `Φ` is positivity-improving (mapping a nonzero projector `P₁` to a strictly positive-definite
matrix `ΦP1`, i.e., `∀ v ≠ 0, 0 < (dotProduct (star v) (ΦP1 *ᵥ v)).re`), then for EVERY nonzero
Hermitian projector `P₂`, `P₂ * ΦP1 * P₂ ≠ 0` — forbidding orthogonal `Φ`-absorbing splits.
(Extended to arbitrary-power primitive channels `∃ n, Φ^[n] P₁ > 0` by
`primitive_power_no_absorbing_split` below.) -/
theorem primitive_full_rank_no_absorbing_split {d : ℕ}
    (ΦP1 P2 : Matrix (Fin d) (Fin d) ℂ)
    (hPos : ∀ v : Fin d → ℂ, v ≠ 0 → 0 < (dotProduct (star v) (ΦP1.mulVec v)).re)
    (hP2h : P2ᴴ = P2) (hP2nz : ∃ u : Fin d → ℂ, P2.mulVec u ≠ 0) :
    P2 * ΦP1 * P2 ≠ 0 := by
  rcases hP2nz with ⟨u, hu⟩
  intro hZero
  have hv := hPos (P2.mulVec u) hu
  have hval : dotProduct (star (P2.mulVec u)) (ΦP1.mulVec (P2.mulVec u)) = 0 := by
    have h1 : dotProduct (star (P2.mulVec u)) (ΦP1.mulVec (P2.mulVec u)) =
        dotProduct (star u) ((P2ᴴ * ΦP1 * P2).mulVec u) := by
      simp only [Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec]
      have hvec : star (P2.mulVec u) = (star u) ᵥ* P2ᴴ := by
        ext j
        simp [Matrix.mulVec, Matrix.vecMul, dotProduct, Matrix.conjTranspose_apply, mul_comm]
      rw [hvec, Matrix.vecMul_vecMul, Matrix.mul_assoc]
    rw [h1, hP2h, hZero, Matrix.zero_mulVec, dotProduct_zero]
  rw [hval] at hv
  simp at hv

/-- **Theorem 1(c.3b) — General Arbitrary-Dimension Unitary Channel No-Go (Any Basis)**:
For ANY finite dimension `d`, ANY unitary `U` (`Uᴴ U = 1`, `U Uᴴ = 1`), and ANY two nonzero
orthogonal Hermitian projectors `P₁, P₂` (`P₁ᴴ = P₁`, `P₂ᴴ = P₂`, `P₁ P₂ = 0`, `P₂ P₁ = 0`,
with nonzero eigenvectors `P₁ v₁ = v₁`, `P₂ v₂ = v₂`), NO output block-diagonalization
`∀ ρ, U ρ Uᴴ = P₁ (U ρ Uᴴ) P₁ + P₂ (U ρ Uᴴ) P₂` can hold (proving that NO unitary channel—
including bit-flip `σ_x` in ANY basis, even its `X`-eigenbasis—admits a nontrivial `M ≥ 2`
exact RS-instrument). -/
theorem unitary_channel_no_nontrivial_rs_split {d : ℕ}
    (U P1 P2 : Matrix (Fin d) (Fin d) ℂ)
    (hU' : U * Uᴴ = 1)
    (hP2h : P2ᴴ = P2)
    (hP12 : P1 * P2 = 0) (hP21 : P2 * P1 = 0)
    (v1 v2 : Fin d → ℂ) (hv1 : P1.mulVec v1 = v1) (hv2 : P2.mulVec v2 = v2)
    (hnz1 : v1 ≠ 0) (hnz2 : v2 ≠ 0) :
    ¬ (∀ ρ : Matrix (Fin d) (Fin d) ℂ,
      U * ρ * Uᴴ = P1 * (U * ρ * Uᴴ) * P1 + P2 * (U * ρ * Uᴴ) * P2) := by
  intro hBlk
  let w : Fin d → ℂ := v1 + v2
  let σ : Matrix (Fin d) (Fin d) ℂ := Matrix.of (fun i j => w i * star (w j))
  let ρ : Matrix (Fin d) (Fin d) ℂ := Uᴴ * σ * U
  have hUσ : U * ρ * Uᴴ = σ := by
    calc U * (Uᴴ * σ * U) * Uᴴ
        = (U * Uᴴ) * σ * (U * Uᴴ) := by simp only [Matrix.mul_assoc]
      _ = σ := by rw [hU', Matrix.one_mul, Matrix.mul_one]
  have hEq : σ = P1 * σ * P1 + P2 * σ * P2 := by
    have h := hBlk ρ
    rw [hUσ] at h
    exact h
  have hZero : P1 * σ * P2 = 0 := by
    calc P1 * σ * P2
        = P1 * (P1 * σ * P1 + P2 * σ * P2) * P2 := by rw [← hEq]
      _ = P1 * P1 * σ * (P1 * P2) + (P1 * P2) * σ * P2 * P2 := by
            rw [Matrix.mul_add, Matrix.add_mul]
            simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hP12]; simp
  have hP1w : P1.mulVec w = v1 := by
    have h12v2 : P1.mulVec v2 = 0 := by
      rw [← hv2, Matrix.mulVec_mulVec, hP12, Matrix.zero_mulVec]
    simp only [w, Matrix.mulVec_add, hv1, h12v2, add_zero]
  have hP2w : P2.mulVec w = v2 := by
    have h21v1 : P2.mulVec v1 = 0 := by
      rw [← hv1, Matrix.mulVec_mulVec, hP21, Matrix.zero_mulVec]
    simp only [w, Matrix.mulVec_add, h21v1, hv2, zero_add]
  have hentry : ∀ i j : Fin d, (P1 * σ * P2) i j = v1 i * star (v2 j) := by
    intro i j
    have h1 : ∀ k : Fin d, (P1 * σ) i k = v1 i * star (w k) := by
      intro k
      simp only [Matrix.mul_apply, σ, Matrix.of_apply]
      simp_rw [← mul_assoc]
      rw [← Finset.sum_mul]
      have hi : (∑ a : Fin d, P1 i a * w a) = v1 i := by
        simpa [Matrix.mulVec, dotProduct] using congrFun hP1w i
      rw [hi]
    rw [Matrix.mul_apply]
    simp_rw [h1, mul_assoc]
    rw [← Finset.mul_sum]
    have hj : (∑ k : Fin d, star (w k) * P2 k j) = star (v2 j) := by
      have hconj := congrArg star (congrFun hP2w j)
      simp only [Matrix.mulVec, dotProduct, star_sum, star_mul'] at hconj
      rw [← hconj]
      refine Finset.sum_congr rfl fun k _ => ?_
      have hP2jk : star (P2 j k) = P2 k j := by
        simpa [Matrix.conjTranspose_apply] using congrFun (congrFun hP2h k) j
      rw [hP2jk, mul_comm]
    rw [hj]
  have hi_ex : ∃ i : Fin d, v1 i ≠ 0 := by
    by_contra h
    push Not at h
    exact hnz1 (funext h)
  have hj_ex : ∃ j : Fin d, v2 j ≠ 0 := by
    by_contra h
    push Not at h
    exact hnz2 (funext h)
  rcases hi_ex with ⟨i, hi⟩
  rcases hj_ex with ⟨j, hj⟩
  have h0ij : (P1 * σ * P2) i j = 0 := by rw [hZero]; rfl
  rw [hentry i j] at h0ij
  exact mul_ne_zero hi (star_ne_zero.mpr hj) h0ij

/-- **Theorem 1(c.4) — Bit-Flip (`σ_x`) Computational-Basis Absorbing Failure**:
On `ℂ²`, the unitary bit-flip channel `Φ(ρ) = σ_x ρ σ_x` maps `P₀` into `P₁` (`P₁ Φ(P₀) P₁ = P₁ ≠ 0`),
violating the `Φ`-absorbing condition even though `P₀, P₁` are orthogonal projectors. -/
theorem bitflip_violates_absorption :
    let sx : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    P1 * (sx * P0 * sx) * P1 = P1 ∧ P1 ≠ 0 := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.diagonal_apply, Matrix.vecMul, dotProduct]
  · intro h
    have h11 := congrFun (congrFun h 1) 1
    simp at h11

/-- **Theorem 1(c.5) — Completely Depolarizing Channel Absorbing Failure**:
On `ℂ²`, `Φ_depol(ρ) = (Tr ρ / 2) 1` satisfies `P₁ * Φ_depol(P₀) * P₁ = (1/2) P₁ ≠ 0`,
confirming output commutant non-triviality alone does NOT yield an RS split. -/
theorem depolarizing_violates_absorption :
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    let PhiP0 : Matrix (Fin 2) (Fin 2) ℂ := ((1 / 2 : ℂ) * P0.trace) • (1 : Matrix (Fin 2) (Fin 2) ℂ)
    P1 * PhiP0 * P1 = (1 / 2 : ℂ) • P1 ∧ (1 / 2 : ℂ) • P1 ≠ 0 := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.diagonal_apply, Fin.sum_univ_two]
  · intro h
    have h11 := congrFun (congrFun h 1) 1
    simp at h11

/-- **Theorem 1(c.6) — Partial Dephasing Exact Optimal CPL Defect `δ_c² / 4`**:
For `Φ_{δ_c}(ρ) = δ_c ρ + (1 - δ_c)(P₀ ρ P₀ + P₁ ρ P₁)` with `δ_c = sin(2θ)`, the symmetric
Kraus split `K₁ = diag(cos θ, sin θ)`, `K₂ = diag(sin θ, cos θ)` realizes `Φ_{δ_c}` exactly
and has exact cross-branch CPL contradiction probability `δ_c² / 4`. -/
theorem partial_dephasing_exact_cpl_defect (θ : ℝ) (ρ : Matrix (Fin 2) (Fin 2) ℂ) :
    let K1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![(Real.cos θ : ℂ), (Real.sin θ : ℂ)]
    let K2 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![(Real.sin θ : ℂ), (Real.cos θ : ℂ)]
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    let dc : ℂ := (Real.sin (2 * θ) : ℂ)
    (K1 * ρ * K1ᴴ + K2 * ρ * K2ᴴ = dc • ρ + (1 - dc) • (P0 * ρ * P0ᴴ + P1 * ρ * P1ᴴ)) ∧
    ((K2 * K1) * (K2 * K1)ᴴ).trace.re / 2 = (Real.sin (2 * θ)) ^ 2 / 4 := by
  dsimp only
  set c : ℝ := Real.cos θ
  set s : ℝ := Real.sin θ
  have h2 : Real.sin (2 * θ) = 2 * s * c := Real.sin_two_mul θ
  have hcs : ((c : ℂ) ^ 2) + ((s : ℂ) ^ 2) = 1 := by
    exact_mod_cast Real.cos_sq_add_sin_sq θ
  constructor
  · ext i j
    rw [h2]
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.diagonal_apply, Complex.conj_ofReal]
    · linear_combination (ρ 0 0) * hcs
    · ring
    · ring
    · linear_combination (ρ 1 1) * hcs
  · rw [trace_mul_conjTranspose_re_eq_frobSq]
    unfold frobSq
    simp [Matrix.mul_apply, Matrix.diagonal_apply, Fin.sum_univ_two, Complex.norm_real]
    rw [h2, mul_pow, mul_pow, sq_abs, sq_abs]; ring

/-- **Theorem 1(c.6b) — Partial Dephasing Sharp Two-Branch (`M = 2`) Sector-Separated Lower Bound (`ε ≥ δ_c² / 4`)**:
For ANY two-branch (`M = 2`) CP unraveling of `Φ_{δ_c} = δ_c id + (1 - δ_c) Φ_deph` (`0 ≤ δ_c ≤ 1`)
obeying sector separation (`a := ⟨0|E₁|0⟩ ∈ [1/2, 1]`, `b := ⟨1|E₁|1⟩ ∈ [0, 1/2]`),
`E₂ = 1 - E₁` together with Choi positivity forces `δ_c ≤ √(ab) + √((1-a)(1-b))` while
two-branch CPL on `|0⟩⟨0|, |1⟩⟨1|` forces `a(1-a) ≤ ε` and `b(1-b) ≤ ε`. Together these prove
the exact universal two-branch lower bound `δ_c² / 4 ≤ ε` (matching `partial_dephasing_exact_cpl_defect`
identically). The `M = 2` restriction is essential (see `partial_dephasing_three_branch_counterexample`). -/
theorem partial_dephasing_cpl_lower_bound {a b dc ε : ℝ}
    (ha_lo : 1 / 2 ≤ a) (ha_hi : a ≤ 1) (hb_lo : 0 ≤ b) (hb_hi : b ≤ 1 / 2)
    (hεa : a * (1 - a) ≤ ε) (hεb : b * (1 - b) ≤ ε)
    (hdc0 : 0 ≤ dc)
    (hchoi : dc ≤ Real.sqrt (a * b) + Real.sqrt ((1 - a) * (1 - b))) :
    dc ^ 2 / 4 ≤ ε := by
  set u : ℝ := 1 - a
  set v : ℝ := b
  have hu0 : 0 ≤ u := by linarith
  have hu_half : u ≤ 1 / 2 := by linarith
  have hv0 : 0 ≤ v := hb_lo
  have hv_half : v ≤ 1 / 2 := hb_hi
  have h1mu : 0 ≤ 1 - u := by linarith
  have h1mv : 0 ≤ 1 - v := by linarith
  have hεu : u * (1 - u) ≤ ε := by
    have : u * (1 - u) = a * (1 - a) := by simp only [u]; ring
    linarith
  have hεv : v * (1 - v) ≤ ε := hεb
  have hε0 : 0 ≤ ε := le_trans (mul_nonneg hu0 h1mu) hεu
  have hsum_nn : 0 ≤ Real.sqrt ((1 - u) * v) + Real.sqrt (u * (1 - v)) :=
    add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  have hchoi' : dc ≤ Real.sqrt ((1 - u) * v) + Real.sqrt (u * (1 - v)) := by
    have ha_eq : a = 1 - u := by simp only [u]; ring
    simpa only [ha_eq] using hchoi
  have hsq_dc : dc ^ 2 ≤ (Real.sqrt ((1 - u) * v) + Real.sqrt (u * (1 - v))) ^ 2 :=
    pow_le_pow_left₀ hdc0 hchoi' 2
  have hexp : (Real.sqrt ((1 - u) * v) + Real.sqrt (u * (1 - v))) ^ 2 =
      (1 - u) * v + u * (1 - v) + 2 * Real.sqrt ((u * (1 - u)) * (v * (1 - v))) := by
    have h1 : Real.sqrt ((1 - u) * v) ^ 2 = (1 - u) * v := Real.sq_sqrt (mul_nonneg h1mu hv0)
    have h2 : Real.sqrt (u * (1 - v)) ^ 2 = u * (1 - v) := Real.sq_sqrt (mul_nonneg hu0 h1mv)
    have h3 : Real.sqrt ((1 - u) * v) * Real.sqrt (u * (1 - v)) =
        Real.sqrt ((u * (1 - u)) * (v * (1 - v))) := by
      rw [← Real.sqrt_mul (mul_nonneg h1mu hv0)]
      congr 1; ring
    nlinarith [h1, h2, h3]
  have hsqrt_le : Real.sqrt ((u * (1 - u)) * (v * (1 - v))) ≤ ε := by
    have hprod : (u * (1 - u)) * (v * (1 - v)) ≤ ε ^ 2 := by
      rw [sq]
      exact mul_le_mul hεu hεv (mul_nonneg hv0 h1mv) hε0
    calc Real.sqrt ((u * (1 - u)) * (v * (1 - v)))
        ≤ Real.sqrt (ε ^ 2) := Real.sqrt_le_sqrt hprod
      _ = ε := Real.sqrt_sq hε0
  have hlin_le : (1 - u) * v + u * (1 - v) ≤ 2 * ε := by
    by_cases huv : v ≤ u
    · have hpoly : (u - v) * (1 - 2 * u) ≥ 0 := mul_nonneg (by linarith) (by linarith)
      nlinarith [hεu, hpoly]
    · push Not at huv
      have hpoly : (v - u) * (1 - 2 * v) ≥ 0 := mul_nonneg (by linarith) (by linarith)
      nlinarith [hεv, hpoly]
  linarith

/-- **Theorem 1(c.6c) — Partial Dephasing Safe General-`M` Coarse-Grained Lower Bound (`ε ≥ δ_c² / (4(M-1))`)**:
For an arbitrary `M`-branch (`M ≥ 2`) CP unraveling of `Φ_{δ_c}` with pairwise CPL defect `ε`
and branch-1 sector separation `a = ⟨0|E₁|0⟩ ≥ 1/2 ≥ ⟨1|E₁|1⟩ = b`, coarse-graining the
remaining `M - 1` branches into `I_rest = ∑_{y ≠ 1} I_y` gives a two-branch split with cross-defect
at most `(M - 1) ε`, yielding the safe lower bound `δ_c² / (4(M - 1)) ≤ ε` (not claimed sharp
for general `M ≥ 3`). -/
theorem partial_dephasing_general_M_lower_bound {M : ℕ} {a b dc ε : ℝ}
    (hM : 2 ≤ M)
    (ha_lo : 1 / 2 ≤ a) (ha_hi : a ≤ 1) (hb_lo : 0 ≤ b) (hb_hi : b ≤ 1 / 2)
    (hεa : a * (1 - a) ≤ ((M - 1 : ℕ) : ℝ) * ε)
    (hεb : b * (1 - b) ≤ ((M - 1 : ℕ) : ℝ) * ε)
    (hdc0 : 0 ≤ dc)
    (hchoi : dc ≤ Real.sqrt (a * b) + Real.sqrt ((1 - a) * (1 - b))) :
    dc ^ 2 / (4 * ((M - 1 : ℕ) : ℝ)) ≤ ε := by
  have hM1_pos : (0 : ℝ) < ((M - 1 : ℕ) : ℝ) := by
    have : 0 < M - 1 := by omega
    exact_mod_cast this
  have hbase := partial_dephasing_cpl_lower_bound ha_lo ha_hi hb_lo hb_hi hεa hεb hdc0 hchoi
  rw [div_le_iff₀ (mul_pos (by norm_num : (0 : ℝ) < 4) hM1_pos)]
  have hbase' : dc ^ 2 ≤ 4 * (((M - 1 : ℕ) : ℝ) * ε) := by linarith
  linarith

/-- **Theorem 1(c.6d) — Partial Dephasing Three-Branch (`M = 3`) Counterexample to Pairwise `δ_c² / 4`**:
At `δ_c = 24/25`, `a = 16/25 > 1/2 > 9/25 = b` (`√a = 4/5`, `√b = 3/5`), splitting the second
branch equally into two copies `K₁ = diag(4/5, 3/5)`, `K₂ = K₃ = (1/√2) diag(3/5, 4/5)`
unravels `Φ_{24/25}` identically for every `ρ ∈ M_2(ℂ)` and satisfies strict sector separation,
yet EVERY cross-branch effect `(K_y K_x)ᴴ (K_y K_x)` has maximum eigenvalue at most `72/625 = 0.1152`,
strictly below the two-branch floor `δ_c² / 4 = 144/625 = 0.2304` (while meeting the safe
coarse-grained `M = 3` floor `δ_c² / (4(3-1)) = 72/625`). -/
theorem partial_dephasing_three_branch_counterexample (ρ : Matrix (Fin 2) (Fin 2) ℂ) :
    let K1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![((4 / 5 : ℝ) : ℂ), ((3 / 5 : ℝ) : ℂ)]
    let K2 : Matrix (Fin 2) (Fin 2) ℂ :=
      (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) • Matrix.diagonal ![((3 / 5 : ℝ) : ℂ), ((4 / 5 : ℝ) : ℂ)]
    let K3 : Matrix (Fin 2) (Fin 2) ℂ := K2
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    (K1 * ρ * K1ᴴ + K2 * ρ * K2ᴴ + K3 * ρ * K3ᴴ =
      (24 / 25 : ℂ) • ρ + (1 - (24 / 25 : ℂ)) • (P0 * ρ * P0ᴴ + P1 * ρ * P1ᴴ)) ∧
    (K1ᴴ * K1 = Matrix.diagonal ![(16 / 25 : ℂ), (9 / 25 : ℂ)]) ∧
    ((K2 * K1)ᴴ * (K2 * K1) = Matrix.diagonal ![(72 / 625 : ℂ), (72 / 625 : ℂ)]) ∧
    ((K1 * K2)ᴴ * (K1 * K2) = Matrix.diagonal ![(72 / 625 : ℂ), (72 / 625 : ℂ)]) ∧
    ((K3 * K2)ᴴ * (K3 * K2) = Matrix.diagonal ![(81 / 2500 : ℂ), (64 / 625 : ℂ)]) ∧
    ((1 / 2 : ℝ) < 16 / 25 ∧ (9 / 25 : ℝ) < 1 / 2 ∧
     max (72 / 625 : ℝ) (64 / 625 : ℝ) < (24 / 25 : ℝ) ^ 2 / 4 ∧
     (24 / 25 : ℝ) ^ 2 / (4 * ((3 - 1 : ℕ) : ℝ)) ≤ max (72 / 625 : ℝ) (64 / 625 : ℝ)) := by
  dsimp only
  set s : ℂ := (((Real.sqrt 2)⁻¹ : ℝ) : ℂ)
  set D1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![((4 / 5 : ℝ) : ℂ), ((3 / 5 : ℝ) : ℂ)]
  set D2 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![((3 / 5 : ℝ) : ℂ), ((4 / 5 : ℝ) : ℂ)]
  have hs_conj : star s = s := by
    change (starRingEnd ℂ) (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) = (((Real.sqrt 2)⁻¹ : ℝ) : ℂ)
    exact Complex.conj_ofReal _
  have hs_sq : s * s = (1 / 2 : ℂ) := by
    have hr : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = (1 / 2 : ℝ) := by
      rw [← mul_inv, Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
      norm_num
    have hmul : s * s = (((Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ : ℝ) : ℂ) := by
      simp only [s, Complex.ofReal_mul]
    rw [hmul, hr]
    norm_num
  have hs_4 : s * s * (s * s) = (1 / 4 : ℂ) := by rw [hs_sq]; norm_num
  have hD1H : D1ᴴ = D1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [D1]
  have hD2H : D2ᴴ = D2 := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [D2]
  have hD2_pair : (s • D2) * ρ * (s • D2)ᴴ + (s • D2) * ρ * (s • D2)ᴴ = D2 * ρ * D2ᴴ := by
    simp only [Matrix.conjTranspose_smul, hs_conj, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
      ← add_smul, hs_sq]
    norm_num
  refine ⟨?_, ?_, ?_, ?_, ?_, by norm_num⟩
  · rw [add_assoc, hD2_pair, hD1H, hD2H]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [D1, D2, Matrix.mul_apply, Matrix.diagonal_apply] <;> ring
  · rw [hD1H]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [D1] <;> norm_num
  · have hmul : ((s • D2) * D1)ᴴ * ((s • D2) * D1) = (s * s) • ((D2 * D1)ᴴ * (D2 * D1)) := by
      simp only [Matrix.smul_mul, Matrix.conjTranspose_smul, hs_conj, Matrix.mul_smul, smul_smul]
    rw [hmul, hs_sq, Matrix.conjTranspose_mul, hD1H, hD2H]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [D1, D2] <;> norm_num
  · have hmul : (D1 * (s • D2))ᴴ * (D1 * (s • D2)) = (s * s) • ((D1 * D2)ᴴ * (D1 * D2)) := by
      simp only [Matrix.mul_smul, Matrix.conjTranspose_smul, hs_conj, Matrix.smul_mul, smul_smul]
    rw [hmul, hs_sq, Matrix.conjTranspose_mul, hD1H, hD2H]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [D1, D2] <;> norm_num
  · have hmul : ((s • D2) * (s • D2))ᴴ * ((s • D2) * (s • D2)) =
        (s * s * (s * s)) • ((D2 * D2)ᴴ * (D2 * D2)) := by
      have h1 : (s • D2) * (s • D2) = (s * s) • (D2 * D2) := by
        simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul]
      rw [h1, Matrix.conjTranspose_smul, star_mul', hs_conj, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    rw [hmul, hs_4, Matrix.conjTranspose_mul, hD2H]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [D2] <;> norm_num

/-- **Theorem 1(c.7) — Gisin Superluminal Signaling Witness for State-Dependent `P_x(ρ)`**:
Comparing two EPR-steered ensembles with identical average `ρ_A = I/2`
(`Z`-ensemble `{|0⟩⟨0|, |1⟩⟨1|}` vs `X`-ensemble `{|+⟩⟨+|, |-⟩⟨-|}`) under the CPTP map
`Φ_0(ρ) = (4/5) ρ + (1/5) (Tr ρ) P_0` (evaluated below on unit-trace states via `f0`):
if the pointer basis stays fixed (`θ = 0`, linear RS), both ensembles yield the exact same
output `(0.6, 0.4)` on `diag`; if the pointer basis tilts by any `θ` with `sin(2θ) ≠ 0` on
the `X`-ensemble (state-dependent backreaction `⟨σ_x⟩_ρ² = 1` vs `0`), the `(0, 0)` output
entry shifts strictly by `(1/10) sin²(2θ) ≠ 0`, enabling superluminal signaling. -/
theorem gisin_state_dependent_projector_signaling (θ : ℝ) :
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    let Pp : Matrix (Fin 2) (Fin 2) ℂ := !![(1/2 : ℂ), (1/2 : ℂ); (1/2 : ℂ), (1/2 : ℂ)]
    let Pm : Matrix (Fin 2) (Fin 2) ℂ := !![(1/2 : ℂ), -(1/2 : ℂ); -(1/2 : ℂ), (1/2 : ℂ)]
    let U : Matrix (Fin 2) (Fin 2) ℂ :=
      !![(Real.cos θ : ℂ), -(Real.sin θ : ℂ); (Real.sin θ : ℂ), (Real.cos θ : ℂ)]
    let Q0 := U * P0 * Uᴴ
    let Q1 := U * P1 * Uᴴ
    let f0 := fun ρ : Matrix (Fin 2) (Fin 2) ℂ => (4/5 : ℂ) • ρ + (1/5 : ℂ) • P0
    let outZ := (1/2 : ℂ) • (P0 * f0 P0 * P0 + P1 * f0 P0 * P1) +
                (1/2 : ℂ) • (P0 * f0 P1 * P0 + P1 * f0 P1 * P1)
    let outX := (1/2 : ℂ) • (Q0 * f0 Pp * Q0 + Q1 * f0 Pp * Q1) +
                (1/2 : ℂ) • (Q0 * f0 Pm * Q0 + Q1 * f0 Pm * Q1)
    (outZ - outX) 0 0 = ((1 / 10 : ℝ) * (Real.sin (2 * θ)) ^ 2 : ℂ) := by
  dsimp only
  set c : ℝ := Real.cos θ
  set s : ℝ := Real.sin θ
  have h2 : Real.sin (2 * θ) = 2 * s * c := Real.sin_two_mul θ
  have hcs : ((c : ℂ) ^ 2) + ((s : ℂ) ^ 2) = 1 := by
    exact_mod_cast Real.cos_sq_add_sin_sq θ
  have hQ0 : (!![(c : ℂ), -(s : ℂ); (s : ℂ), (c : ℂ)] * Matrix.diagonal ![1, 0] *
      !![(c : ℂ), -(s : ℂ); (s : ℂ), (c : ℂ)]ᴴ) =
      !![(c : ℂ) * (c : ℂ), (c : ℂ) * (s : ℂ);
         (s : ℂ) * (c : ℂ), (s : ℂ) * (s : ℂ)] := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.vecMul, dotProduct,
        Fin.sum_univ_two]
  have hQ1 : (!![(c : ℂ), -(s : ℂ); (s : ℂ), (c : ℂ)] * Matrix.diagonal ![0, 1] *
      !![(c : ℂ), -(s : ℂ); (s : ℂ), (c : ℂ)]ᴴ) =
      !![(s : ℂ) * (s : ℂ), -((s : ℂ) * (c : ℂ));
         -((c : ℂ) * (s : ℂ)), (c : ℂ) * (c : ℂ)] := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.vecMul, dotProduct,
        Fin.sum_univ_two]
  rw [hQ0, hQ1, h2]
  simp [Matrix.mul_apply, Matrix.diagonal_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two]
  linear_combination -(3 / 5 : ℂ) * ((c : ℂ) ^ 2 + (s : ℂ) ^ 2 + 1) * hcs

/-- **Proposition 1 — Algebraic Commutant Multiplicity Contrast (`m_q = 1` vs `m_q = 2` on `M_3(ℂ)`)**:
1. Non-degenerate `H_aniso = diag(0, 1, 2)` has strictly diagonal (Abelian) commutant.
2. Degenerate `H_iso = diag(0, 1, 1)` admits non-commuting elements `X, Z` in its commutant.
(Strictly algebraic; RS-instrument existence additionally requires channel output block-diagonality
and absorption, as noted in Remark 2 of the manuscript.) -/
theorem multiplicity_one_abelian_commutant (A : Matrix (Fin 3) (Fin 3) ℂ) :
    let H : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![0, 1, 2]
    H * A = A * H → ∀ i j : Fin 3, i ≠ j → A i j = 0 := by
  dsimp only
  intro hComm i j hij
  have h := congrFun (congrFun hComm i) j
  simp only [Matrix.mul_apply, Matrix.diagonal_apply] at h
  rw [Finset.sum_eq_single i, Finset.sum_eq_single j] at h
  · simp only [↓reduceIte] at h
    fin_cases i <;> fin_cases j <;> simp at h ⊢
    · exact absurd rfl hij
    · exact h.symm
    · exact h
    · exact h
    · exact absurd rfl hij
    · linear_combination -h
    · exact h
    · linear_combination h
    · exact absurd rfl hij
  · intro k _ hkj; simp [hkj]
  · intro hj; exact absurd (Finset.mem_univ j) hj
  · intro k _ hki; simp [Ne.symm hki]
  · intro hi; exact absurd (Finset.mem_univ i) hi

theorem multiplicity_two_nonabelian_commutant :
    let H : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![0, 1, 1]
    let X : Matrix (Fin 3) (Fin 3) ℂ := !![0, 0, 0; 0, 0, 1; 0, 1, 0]
    let Z : Matrix (Fin 3) (Fin 3) ℂ := !![0, 0, 0; 0, 1, 0; 0, 0, -1]
    H * X = X * H ∧ H * Z = Z * H ∧ X * Z ≠ Z * X := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.diagonal_apply]
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.diagonal_apply]
  · intro h
    have h12 := congrFun (congrFun h 1) 2
    simp [Matrix.mul_apply, Fin.sum_univ_three] at h12
    norm_num at h12

/-- **Theorem 1(c.2b) — Three-Branch Rank-1 Replacer Pairwise Counterexample (`M = 3`)**:
On `ℂ³`, `K_j = |0⟩⟨j|` (`j = 0, 1, 2`) defines a valid 3-branch CP unraveling of the rank-1
replacer `Φ(ρ) = (Tr ρ) |0⟩⟨0|`. Branches `1` and `2` each have unit operator weight (`E₁ = P₁`,
`E₂ = P₂`) yet zero pairwise composition (`K₂ K₁ = 0 ∧ K₁ K₂ = 0`), proving that the pairwise
floor `w₁ w₂ / (w₁ + w₂)` requires a 2-branch split (`M = 2`, or a bipartition `(S, Sᶜ)`), while
global exact CPL remains impossible since `K₀ K₁ ≠ 0`. -/
theorem rank1_replacer_three_branch_pair_counterexample :
    let K0 : Matrix (Fin 3) (Fin 3) ℂ := !![1, 0, 0; 0, 0, 0; 0, 0, 0]
    let K1 : Matrix (Fin 3) (Fin 3) ℂ := !![0, 1, 0; 0, 0, 0; 0, 0, 0]
    let K2 : Matrix (Fin 3) (Fin 3) ℂ := !![0, 0, 1; 0, 0, 0; 0, 0, 0]
    let P0 : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![1, 0, 0]
    (∀ ρ : Matrix (Fin 3) (Fin 3) ℂ,
      K0 * ρ * K0ᴴ + K1 * ρ * K1ᴴ + K2 * ρ * K2ᴴ = ρ.trace • P0) ∧
    (K2 * K1 = 0 ∧ K1 * K2 = 0) ∧
    K0 * K1 ≠ 0 := by
  dsimp only
  refine ⟨?_, ⟨?_, ?_⟩, ?_⟩
  · intro ρ
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.trace, Matrix.diag, Matrix.vecMul, dotProduct,
        Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_three]
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_three]
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_three]
  · intro h
    have h01 := congrFun (congrFun h 0) 1
    simp [Matrix.mul_apply, Fin.sum_univ_three] at h01

/-- **Theorem 1(c.3c) — Iteration Bridge from Positivity-Improving to Primitive Channels**:
If a channel `Φ` satisfies sector absorption `∀ A, Φ(P₁ A P₁) = P₁ Φ(P₁ A P₁) P₁` for an
idempotent projector `P₁`, then every iterate `Φ^[n]` preserves `P₁`-support
(`Φ^[n] P₁ = P₁ Φ^[n] P₁ P₁`). Hence if `Φ` is *primitive* (i.e., `∃ n, Φ^[n] P₁` is strictly
positive definite), NO nonzero orthogonal Hermitian projector `P₂` (`P₂ P₁ = 0`) can coexist
in an exact `Φ`-absorbing split. -/
theorem primitive_power_no_absorbing_split {d : ℕ}
    (Φ : Matrix (Fin d) (Fin d) ℂ → Matrix (Fin d) (Fin d) ℂ)
    (P1 P2 : Matrix (Fin d) (Fin d) ℂ)
    (hP1id : P1 * P1 = P1)
    (hAbsorb : ∀ A : Matrix (Fin d) (Fin d) ℂ, Φ (P1 * A * P1) = P1 * Φ (P1 * A * P1) * P1)
    (hP2h : P2ᴴ = P2) (hP21 : P2 * P1 = 0)
    (hP2nz : ∃ u : Fin d → ℂ, P2.mulVec u ≠ 0)
    (n : ℕ)
    (hPrim : ∀ v : Fin d → ℂ, v ≠ 0 → 0 < (dotProduct (star v) ((Φ^[n] P1).mulVec v)).re) :
    False := by
  have hIter : ∀ k : ℕ, Φ^[k] P1 = P1 * Φ^[k] P1 * P1 := by
    intro k
    induction k with
    | zero =>
      simp only [Function.iterate_zero, id_eq]
      rw [hP1id, hP1id]
    | succ m ih =>
      rw [Function.iterate_succ_apply']
      conv_lhs => rw [ih]
      rw [hAbsorb (Φ^[m] P1), ← ih]
  have hZero : P2 * (Φ^[n] P1) * P2 = 0 := by
    calc P2 * (Φ^[n] P1) * P2
        = P2 * (P1 * Φ^[n] P1 * P1) * P2 := by rw [← hIter n]
      _ = (P2 * P1) * (Φ^[n] P1 * P1 * P2) := by simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hP21, Matrix.zero_mul]
  exact primitive_full_rank_no_absorbing_split (Φ^[n] P1) P2 hPrim hP2h hP2nz hZero

/-- **Theorem 1(b.scope) — Rare-Branch Joint vs. Conditional Contradiction Witness**:
For the scalar split `I₁ = p id`, `I₂ = (1 - p) id` with `0 < p < 1/2`, the joint CPL defect
`ε = p (1 - p)` vanishes linearly as `p → 0⁺`, yet the conditional contradiction probability
`Pr(2 | 1) = p (1 - p) / p = 1 - p` stays strictly above `1/2` (approaching `1`). Thus
joint-probability `ε`-CPL bounds unnormalized branch errors and requires a probability floor
or relative CPL to guarantee conditional stability of rare outcomes. -/
theorem rare_branch_small_joint_cpl_large_conditional_error {p : ℝ}
    (hp0 : 0 < p) (hp_half : p < 1 / 2) :
    p * (1 - p) < p ∧ (p * (1 - p)) / p = 1 - p ∧ 1 / 2 < 1 - p := by
  refine ⟨?_, ?_, ?_⟩
  · nlinarith
  · field_simp [ne_of_gt hp0]
  · linarith

end OSTQD_MatrixQRF_RS
