import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

/-!
# OSTQD_TYPEIII_COMB.GFFCombClosedForm

Formalization of the exact closed-form 2-step Gaussian / large-`N_BH → ∞` GFF thermal-bath
comb eigenvalues, Markov factorization, quantum KMS backaction positivity, and exact
floor-regularized operational constraint-activation threshold inequalities (Theorem 5):

For a probe (`ω_0 = 0`) coupled via `H_int = g_c E_0 σ_z ⊗ B(t)` to a stationary large-`N_BH → ∞`
thermal KMS bath with integrated noise `g_0 = Γ_{00} > 0`, cross-interval correlation `g_1 = Γ_{01}`
(`|g_1| ≤ g_0`), and quantum KMS dissipation/backaction `p_1 = Φ_{10}`:
- `D_1 = exp(-2 g_0)`, `D_+ = exp(-4 (g_0 + g_1))`, `D_- = exp(-4 (g_0 - g_1))`,
- Minority branch probability `p_-(g_0) = (1 - D_1) / 2 ∈ (0, 1/2)`,
- Fresh-bath 2-step error rate `δ_F^{fresh} = (1 - D_1) / 2 = p_-`,
- Retained-bath 2-step eigenvalues in the `P_±` basis:
    `a_++ = (1/4) (1 + D_1 - D_1 cos(4 p_1) - (D_+ + D_-) / 2)`,
    `a_-- = (1/4) (1 - D_1 - D_1 cos(4 p_1) + (D_+ + D_-) / 2)`.

We formally prove:
1. **Exact Markov Reduction**: at `g_1 = 0, p_1 = 0`, `a_++ / p_+ = a_-- / p_- = δ_F^{fresh}`
   (ratio identically `1` on BOTH branches!).
2. **Exact Non-Markovian Minority-Branch Enhancement & Dominance**: for ALL `g_0 > 0`, `g_1 ∈ ℝ`,
   `p_1 ∈ ℝ`, `(D_+ + D_-) / 2 ≥ D_1²`, `1 - cos(4 p_1) ≥ 0`, `a_-- ≥ p_-²` (strict whenever
   `g_1 ≠ 0` or `cos(4 p_1) < 1`), and `a_++ / p_+ ≤ a_-- / p_-`.
3. **Exact Majority-Branch Trade-Off & Sum Conservation**:
   `a_++ + a_-- = (1 - D_1 cos(4 p_1)) / 2`, isolating the pure quantum KMS backaction shift
   `D_1 (1 - cos(4 p_1)) / 2 ≥ 0`!
4. **Exact Unconstrained & Constrained Floor Threshold Optimality** (`h = p_min`):
   For `h ≤ p_-(g_0)`, the floor-regularized ratio attains `a_-- / p_-²`; for `p_-(g_0) < h ≤ p_+(g_0)`,
   the unique optimal feasible mixture achieves the exact closed-form ratio
   `R(h) = ((h - p_-) a_++ + (p_+ - h) a_--) / ((p_+ - p_-) h p_-)`.
5. **Algebraic Ring-Level `D = 8` Transverse `SO(8)` Clifford 4-Form Identities**
   (`Γ = γ_0 γ_1 γ_2 γ_3`; algebraic ring identities, distinct from thermal-ensemble construction):
   `Γ² = 1`, exact anticommutation/commutation signs, Baym–Kadanoff 2PI Bethe–Salpeter ladder
   cancellation `∑_{I : Fin 8} γ_I Γ γ_I = 0` (contrasted with `∑_I γ_I · 1 · γ_I = 8`), and
   non-conservation Yukawa commutator `∑_I (γ_I Γ - Γ γ_I) X_I = 2 ∑_{I < 4} (γ_I Γ) X_I`.
-/

open scoped BigOperators

namespace OSTQD_TYPEIII_COMB

noncomputable def gffD1 (g0 : ℝ) : ℝ := Real.exp (-2 * g0)
noncomputable def gffDplus (g0 g1 : ℝ) : ℝ := Real.exp (-4 * (g0 + g1))
noncomputable def gffDminus (g0 g1 : ℝ) : ℝ := Real.exp (-4 * (g0 - g1))

noncomputable def gffPplus (g0 : ℝ) : ℝ := (1 + gffD1 g0) / 2
noncomputable def gffPminus (g0 : ℝ) : ℝ := (1 - gffD1 g0) / 2

noncomputable def gffApp (g0 g1 p1 : ℝ) : ℝ :=
  (1 + gffD1 g0 - gffD1 g0 * Real.cos (4 * p1) - (gffDplus g0 g1 + gffDminus g0 g1) / 2) / 4

noncomputable def gffAmm (g0 g1 p1 : ℝ) : ℝ :=
  (1 - gffD1 g0 - gffD1 g0 * Real.cos (4 * p1) + (gffDplus g0 g1 + gffDminus g0 g1) / 2) / 4

/-- `gffD1 g0 ∈ (0, 1)` for all `g0 > 0`. -/
theorem gffD1_bounds {g0 : ℝ} (hg0 : 0 < g0) : 0 < gffD1 g0 ∧ gffD1 g0 < 1 := by
  unfold gffD1
  constructor
  · exact Real.exp_pos _
  · rw [Real.exp_lt_one_iff]
    linarith

/-- Minority branch probability `p_-(g0) ∈ (0, 1/2)` and `p_+(g0) + p_-(g0) = 1`. -/
theorem gff_branch_probs {g0 : ℝ} (hg0 : 0 < g0) :
    0 < gffPminus g0 ∧ gffPminus g0 < 1 / 2 ∧ gffPplus g0 + gffPminus g0 = 1 := by
  obtain ⟨hpos, hlt⟩ := gffD1_bounds hg0
  unfold gffPplus gffPminus
  refine ⟨by linarith, by linarith, by ring⟩

/-- Exact AM–GM identity: `(D_+ + D_-) / 2 = D_1² * (exp(-4 g_1) + exp(4 g_1)) / 2 ≥ D_1²`,
    with equality iff `g_1 = 0`. -/
theorem gff_avg_Dpm_ge_D1_sq (g0 g1 : ℝ) :
    gffD1 g0 ^ 2 ≤ (gffDplus g0 g1 + gffDminus g0 g1) / 2 := by
  unfold gffD1 gffDplus gffDminus
  have h1 : Real.exp (-4 * (g0 + g1)) = Real.exp (-4 * g0) * Real.exp (-4 * g1) := by
    rw [← Real.exp_add]; congr 1; ring
  have h2 : Real.exp (-4 * (g0 - g1)) = Real.exp (-4 * g0) * Real.exp (4 * g1) := by
    rw [← Real.exp_add]; congr 1; ring
  have h3 : Real.exp (-2 * g0) ^ 2 = Real.exp (-4 * g0) := by
    rw [sq, ← Real.exp_add]; congr 1; ring
  rw [h1, h2, h3]
  have hpos : 0 < Real.exp (-4 * g0) := Real.exp_pos _
  have hprod : Real.exp (-4 * g1) * Real.exp (4 * g1) = 1 := by
    rw [← Real.exp_add]; simp
  have hsq : 0 ≤ (Real.exp (-4 * g1) - 1) ^ 2 := sq_nonneg _
  have hexp_pos : 0 < Real.exp (-4 * g1) := Real.exp_pos _
  have hamgm : 2 ≤ Real.exp (-4 * g1) + Real.exp (4 * g1) := by
    have hmul : (Real.exp (-4 * g1) + Real.exp (4 * g1)) * Real.exp (-4 * g1)
        = Real.exp (-4 * g1) ^ 2 + 1 := by
      calc (Real.exp (-4 * g1) + Real.exp (4 * g1)) * Real.exp (-4 * g1)
          = Real.exp (-4 * g1) ^ 2 + Real.exp (-4 * g1) * Real.exp (4 * g1) := by ring
        _ = Real.exp (-4 * g1) ^ 2 + 1 := by rw [hprod]
    nlinarith
  nlinarith

/-- Strict inequality `D_1² < (D_+ + D_-) / 2` whenever `g_1 ≠ 0`. -/
theorem gff_avg_Dpm_gt_D1_sq {g0 g1 : ℝ} (hg1 : g1 ≠ 0) :
    gffD1 g0 ^ 2 < (gffDplus g0 g1 + gffDminus g0 g1) / 2 := by
  unfold gffD1 gffDplus gffDminus
  have h1 : Real.exp (-4 * (g0 + g1)) = Real.exp (-4 * g0) * Real.exp (-4 * g1) := by
    rw [← Real.exp_add]; congr 1; ring
  have h2 : Real.exp (-4 * (g0 - g1)) = Real.exp (-4 * g0) * Real.exp (4 * g1) := by
    rw [← Real.exp_add]; congr 1; ring
  have h3 : Real.exp (-2 * g0) ^ 2 = Real.exp (-4 * g0) := by
    rw [sq, ← Real.exp_add]; congr 1; ring
  rw [h1, h2, h3]
  have hpos : 0 < Real.exp (-4 * g0) := Real.exp_pos _
  have hprod : Real.exp (-4 * g1) * Real.exp (4 * g1) = 1 := by
    rw [← Real.exp_add]; simp
  have hne1 : Real.exp (-4 * g1) ≠ 1 := by
    intro heq
    have hzero : -4 * g1 = 0 := Real.exp_injective (by simpa using heq)
    apply hg1
    linarith
  have hsq : 0 < (Real.exp (-4 * g1) - 1) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne1)
  have hexp_pos : 0 < Real.exp (-4 * g1) := Real.exp_pos _
  have hamgm : 2 < Real.exp (-4 * g1) + Real.exp (4 * g1) := by
    have hmul : (Real.exp (-4 * g1) + Real.exp (4 * g1)) * Real.exp (-4 * g1)
        = Real.exp (-4 * g1) ^ 2 + 1 := by
      calc (Real.exp (-4 * g1) + Real.exp (4 * g1)) * Real.exp (-4 * g1)
          = Real.exp (-4 * g1) ^ 2 + Real.exp (-4 * g1) * Real.exp (4 * g1) := by ring
        _ = Real.exp (-4 * g1) ^ 2 + 1 := by rw [hprod]
    nlinarith
  nlinarith

/-- **Exact Markovian Reduction** (`g_1 = 0, p_1 = 0`): both branch eigenvalues reduce
    identically to fresh-bath factorization `a_++ = p_- * p_+` and `a_-- = p_-²`. -/
theorem gff_markov_exact_reduction (g0 : ℝ) :
    gffApp g0 0 0 = gffPminus g0 * gffPplus g0 ∧
    gffAmm g0 0 0 = gffPminus g0 ^ 2 := by
  unfold gffApp gffAmm gffPplus gffPminus gffDplus gffDminus gffD1
  have hsq : Real.exp (-4 * g0) = Real.exp (-2 * g0) ^ 2 := by
    rw [sq, ← Real.exp_add]; congr 1; ring
  simp only [add_zero, sub_zero, mul_zero, Real.cos_zero, mul_one, hsq]
  constructor <;> ring

/-- **Exact Trace-Sum Identity** isolating the quantum KMS backaction shift `1 - cos(4 p_1) ≥ 0`. -/
theorem gff_eigenvalue_sum_kms_shift (g0 g1 p1 : ℝ) :
    gffApp g0 g1 p1 + gffAmm g0 g1 p1 =
      (1 - gffD1 g0) / 2 + gffD1 g0 * (1 - Real.cos (4 * p1)) / 2 := by
  unfold gffApp gffAmm
  ring

/-- **Universal Minority-Branch Non-Markovian Enhancement**:
    For ALL `g_0 > 0, g_1, p_1 ∈ ℝ`, both thermal correlation (`g_1`) and quantum KMS
    backaction (`1 - cos(4 p_1) ≥ 0`) additively boost `a_--` above the fresh-bath baseline `p_-²`! -/
theorem gff_minority_branch_ge_fresh (g0 g1 p1 : ℝ) :
    gffPminus g0 ^ 2 ≤ gffAmm g0 g1 p1 := by
  have ham := gff_avg_Dpm_ge_D1_sq g0 g1
  have hcos : Real.cos (4 * p1) ≤ 1 := Real.cos_le_one (4 * p1)
  have hD1 : 0 < gffD1 g0 := Real.exp_pos _
  unfold gffAmm gffPminus
  nlinarith

/-- **Strict Non-Markovian Separation**: whenever either thermal correlation (`g_1 ≠ 0`) OR
    quantum KMS backaction (`cos(4 p_1) < 1`) is active, `a_-- > p_-²` strictly, hence
    the minority-branch comb/fresh ratio `a_-- / p_-² > 1` strictly! -/
theorem gff_minority_branch_strict_enhancement {g0 g1 p1 : ℝ} (hg0 : 0 < g0)
    (hact : g1 ≠ 0 ∨ Real.cos (4 * p1) < 1) :
    1 < gffAmm g0 g1 p1 / (gffPminus g0 ^ 2) := by
  have hpm_pos : 0 < gffPminus g0 := (gff_branch_probs hg0).1
  have hsq_pos : 0 < gffPminus g0 ^ 2 := sq_pos_of_pos hpm_pos
  rw [one_lt_div hsq_pos]
  have hD1 : 0 < gffD1 g0 := Real.exp_pos _
  rcases hact with hg1 | hcos
  · have ham := gff_avg_Dpm_gt_D1_sq (g0 := g0) hg1
    have hcos_le : Real.cos (4 * p1) ≤ 1 := Real.cos_le_one (4 * p1)
    unfold gffAmm gffPminus
    nlinarith
  · have ham := gff_avg_Dpm_ge_D1_sq g0 g1
    unfold gffAmm gffPminus
    nlinarith

/-- **Pure Quantum KMS Backaction Enhancement** (even at ZERO symmetric noise correlation `g_1 = 0`!):
    Whenever `cos(4 p_1) < 1`, the quantum KMS phase `p_1` ALONE strictly separates the retained-bath
    comb from the fresh-bath protocol on BOTH the minority branch (`a_-- > p_-²`) AND the
    majority branch (`a_++ > p_- p_+`)! -/
theorem gff_pure_kms_backaction_boost {g0 p1 : ℝ} (hcos : Real.cos (4 * p1) < 1) :
    gffPminus g0 * gffPplus g0 < gffApp g0 0 p1 ∧
    gffPminus g0 ^ 2 < gffAmm g0 0 p1 := by
  have hD1 : 0 < gffD1 g0 := Real.exp_pos _
  have hmk := gff_markov_exact_reduction g0
  have hdiff_pp : gffApp g0 0 p1 - gffApp g0 0 0 = gffD1 g0 * (1 - Real.cos (4 * p1)) / 4 := by
    unfold gffApp; simp [Real.cos_zero]; ring
  have hdiff_mm : gffAmm g0 0 p1 - gffAmm g0 0 0 = gffD1 g0 * (1 - Real.cos (4 * p1)) / 4 := by
    unfold gffAmm; simp [Real.cos_zero]; ring
  constructor <;> nlinarith

/-- **Minority-Branch Dominance** (Theorem 5(a)–(b)):
    For ALL `g0 > 0, g1, p1 ∈ ℝ`, the minority-branch Rayleigh quotient `a_-- / p_-`
    dominates the majority-branch quotient `a_++ / p_+`, establishing that the unrestricted
    worst-case 2-step comb defect equals `a_-- / p_-` (and comb/fresh ratio equals `a_-- / p_-²`). -/
theorem gff_minority_dominates_majority {g0 : ℝ} (hg0 : 0 < g0) (g1 p1 : ℝ) :
    gffApp g0 g1 p1 / gffPplus g0 ≤ gffAmm g0 g1 p1 / gffPminus g0 := by
  obtain ⟨hpm_pos, hpm_lt, hsum⟩ := gff_branch_probs hg0
  have hpp_pos : 0 < gffPplus g0 := by linarith
  rw [div_le_div_iff₀ hpp_pos hpm_pos]
  have ham := gff_avg_Dpm_ge_D1_sq g0 g1
  have hcos : Real.cos (4 * p1) ≤ 1 := Real.cos_le_one (4 * p1)
  have hD1_sq : 0 ≤ gffD1 g0 ^ 2 := sq_nonneg _
  have hid : gffAmm g0 g1 p1 * gffPplus g0 - gffApp g0 g1 p1 * gffPminus g0 =
      (gffD1 g0 ^ 2 * (1 - Real.cos (4 * p1)) +
        ((gffDplus g0 g1 + gffDminus g0 g1) / 2 - gffD1 g0 ^ 2)) / 4 := by
    unfold gffApp gffAmm gffPplus gffPminus
    ring
  nlinarith

/-- **Exact Operational Constraint-Activation Threshold Criterion** (Theorem 5(c)):
    Whenever `0 < p_min ≤ p_-(g_0)`, the pure minority branch `(w_+, w_-) = (0, 1)` is feasible
    for the probability floor `ω(E_+) ≥ p_min`, and EVERY state mixture `(w_+, w_-)` with
    `w_+ ≥ 0, w_- ≥ 0, w_+ + w_- = 1` satisfies
      `(w_+ a_++ + w_- a_--) / (w_+ p_+ + w_- p_-) ≤ a_-- / p_-`,
    attained identically by `(0, 1)`. Thus the floor-regularized comb defect equals the exact
    unrestricted minority-branch defect `a_-- / p_-` throughout `p_min ≤ p_-(g_0)`. -/
theorem gff_floor_phase_boundary_exact {g0 g1 p1 p_min : ℝ} (hg0 : 0 < g0)
    (hp_floor : p_min ≤ gffPminus g0) :
    (p_min ≤ 0 * gffPplus g0 + 1 * gffPminus g0) ∧
    ((0 * gffApp g0 g1 p1 + 1 * gffAmm g0 g1 p1) /
      (0 * gffPplus g0 + 1 * gffPminus g0) = gffAmm g0 g1 p1 / gffPminus g0) ∧
    (∀ w_p w_m : ℝ, 0 ≤ w_p → 0 ≤ w_m → w_p + w_m = 1 →
      (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) /
        (w_p * gffPplus g0 + w_m * gffPminus g0) ≤ gffAmm g0 g1 p1 / gffPminus g0) := by
  obtain ⟨hpm_pos, _, hsum⟩ := gff_branch_probs hg0
  have hpp_pos : 0 < gffPplus g0 := by linarith
  have hdom := gff_minority_dominates_majority hg0 g1 p1
  have hcross : gffApp g0 g1 p1 * gffPminus g0 ≤ gffAmm g0 g1 p1 * gffPplus g0 :=
    (div_le_div_iff₀ hpp_pos hpm_pos).mp hdom
  refine ⟨by linarith, by simp, ?_⟩
  intro w_p w_m hwp hwm hwsum
  have hden_pos : 0 < w_p * gffPplus g0 + w_m * gffPminus g0 := by
    by_cases hw : w_p = 0
    · have : w_m = 1 := by linarith
      rw [hw, this]; linarith
    · have hwp_pos : 0 < w_p := lt_of_le_of_ne hwp (Ne.symm hw)
      nlinarith
  rw [div_le_div_iff₀ hden_pos hpm_pos]
  nlinarith

/-- Closed-form floor-regularized 2-step GFF comb/fresh ratio `R(h)` in the constrained
    regime `p_- < h ≤ p_+`:
      `R(h) = ((h - p_-) a_++ + (p_+ - h) a_--) / ((p_+ - p_-) h p_-)`. -/
noncomputable def gffFloorRatioConstrained (g0 g1 p1 h : ℝ) : ℝ :=
  ((h - gffPminus g0) * gffApp g0 g1 p1 + (gffPplus g0 - h) * gffAmm g0 g1 p1) /
    ((gffPplus g0 - gffPminus g0) * h * gffPminus g0)

/-- **Exact Closed-Form Constrained Floor Optimum** (Theorem 5(c)):
    For ALL `g0 > 0, g1, p1 ∈ ℝ` and ANY probability floor `h ∈ (p_-(g0), p_+(g0)]`,
    the unique boundary mixture `w_+* = (h - p_-)/(p_+ - p_-)`, `w_-* = (p_+ - h)/(p_+ - p_-)`
    is feasible (`w_+* ≥ 0, w_-* ≥ 0, w_+* + w_-* = 1, w_+* p_+ + w_-* p_- = h`), achieves the
    exact comb/fresh ratio `R(h)`, and dominates EVERY feasible mixture `(w_+, w_-)` with
    `w_+ p_+ + w_- p_- ≥ h`! -/
theorem gff_floor_constrained_exact_optimum {g0 g1 p1 h : ℝ} (hg0 : 0 < g0)
    (hh_gt : gffPminus g0 < h) (hh_le : h ≤ gffPplus g0) :
    let dp : ℝ := gffPplus g0 - gffPminus g0
    let wp_star : ℝ := (h - gffPminus g0) / dp
    let wm_star : ℝ := (gffPplus g0 - h) / dp
    0 ≤ wp_star ∧ 0 ≤ wm_star ∧ wp_star + wm_star = 1 ∧
    wp_star * gffPplus g0 + wm_star * gffPminus g0 = h ∧
    (wp_star * gffApp g0 g1 p1 + wm_star * gffAmm g0 g1 p1) / (h * gffPminus g0) =
      gffFloorRatioConstrained g0 g1 p1 h ∧
    (∀ w_p w_m : ℝ, 0 ≤ w_p → 0 ≤ w_m → w_p + w_m = 1 →
      h ≤ w_p * gffPplus g0 + w_m * gffPminus g0 →
      (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) /
        ((w_p * gffPplus g0 + w_m * gffPminus g0) * gffPminus g0) ≤
        gffFloorRatioConstrained g0 g1 p1 h) := by
  dsimp only
  obtain ⟨hpm_pos, hpm_lt, hsum⟩ := gff_branch_probs hg0
  have hpp_pos : 0 < gffPplus g0 := by linarith
  have hdp_pos : 0 < gffPplus g0 - gffPminus g0 := by linarith
  have hdp_ne : gffPplus g0 - gffPminus g0 ≠ 0 := ne_of_gt hdp_pos
  have hh_pos : 0 < h := by linarith
  have hpm_ne : gffPminus g0 ≠ 0 := ne_of_gt hpm_pos
  have hh_ne : h ≠ 0 := ne_of_gt hh_pos
  have hdom := gff_minority_dominates_majority hg0 g1 p1
  have hcross : gffApp g0 g1 p1 * gffPminus g0 ≤ gffAmm g0 g1 p1 * gffPplus g0 :=
    (div_le_div_iff₀ hpp_pos hpm_pos).mp hdom
  refine ⟨div_nonneg (by linarith) (le_of_lt hdp_pos),
          div_nonneg (by linarith) (le_of_lt hdp_pos), ?_, ?_, ?_, ?_⟩
  · field_simp; ring
  · field_simp; ring
  · unfold gffFloorRatioConstrained
    field_simp
  · intro w_p w_m hwp hwm hwsum hfeas
    set p_in := w_p * gffPplus g0 + w_m * gffPminus g0 with hp_in_def
    have hp_in_pos : 0 < p_in := by linarith
    have hw_m_eq : w_m = 1 - w_p := by linarith
    have hw_p_eq : w_p * (gffPplus g0 - gffPminus g0) = p_in - gffPminus g0 := by
      rw [hp_in_def, hw_m_eq]; ring
    have hw_m_mul : w_m * (gffPplus g0 - gffPminus g0) = gffPplus g0 - p_in := by
      rw [hp_in_def, hw_m_eq]; ring
    unfold gffFloorRatioConstrained
    rw [div_le_div_iff₀ (mul_pos hp_in_pos hpm_pos) (mul_pos (mul_pos hdp_pos hh_pos) hpm_pos)]
    have hnum_eq : (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) *
        (gffPplus g0 - gffPminus g0) =
        (p_in - gffPminus g0) * gffApp g0 g1 p1 + (gffPplus g0 - p_in) * gffAmm g0 g1 p1 := by
      calc (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) * (gffPplus g0 - gffPminus g0)
          = (w_p * (gffPplus g0 - gffPminus g0)) * gffApp g0 g1 p1 +
            (w_m * (gffPplus g0 - gffPminus g0)) * gffAmm g0 g1 p1 := by ring
        _ = (p_in - gffPminus g0) * gffApp g0 g1 p1 +
            (gffPplus g0 - p_in) * gffAmm g0 g1 p1 := by rw [hw_p_eq, hw_m_mul]
    have hdiff :
        ((h - gffPminus g0) * gffApp g0 g1 p1 + (gffPplus g0 - h) * gffAmm g0 g1 p1) *
          (p_in * gffPminus g0) -
        (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) *
          ((gffPplus g0 - gffPminus g0) * h * gffPminus g0) =
        (p_in - h) * gffPminus g0 *
          (gffAmm g0 g1 p1 * gffPplus g0 - gffApp g0 g1 p1 * gffPminus g0) := by
      have hsub : (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) *
          ((gffPplus g0 - gffPminus g0) * h * gffPminus g0) =
          ((p_in - gffPminus g0) * gffApp g0 g1 p1 +
            (gffPplus g0 - p_in) * gffAmm g0 g1 p1) * (h * gffPminus g0) := by
        calc (w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) *
              ((gffPplus g0 - gffPminus g0) * h * gffPminus g0)
            = ((w_p * gffApp g0 g1 p1 + w_m * gffAmm g0 g1 p1) *
                (gffPplus g0 - gffPminus g0)) * (h * gffPminus g0) := by ring
          _ = ((p_in - gffPminus g0) * gffApp g0 g1 p1 +
                (gffPplus g0 - p_in) * gffAmm g0 g1 p1) * (h * gffPminus g0) := by rw [hnum_eq]
      rw [hsub]
      ring
    have hnonneg : 0 ≤ (p_in - h) * gffPminus g0 *
        (gffAmm g0 g1 p1 * gffPplus g0 - gffApp g0 g1 p1 * gffPminus g0) := by
      apply mul_nonneg (mul_nonneg (by linarith) (le_of_lt hpm_pos)) (by linarith)
    linarith

/-! ### Exact `D = 8` Transverse `SO(8)` Clifford 4-Form Vertex Cancellation (Section 6.1) -/

/-- The 4-form spinor operator `Γ = γ_0 γ_1 γ_2 γ_3` in an 8-generator Clifford algebra. -/
def cliffordGamma4 {R : Type*} [Ring R] (γ : Fin 8 → R) : R :=
  γ 0 * γ 1 * γ 2 * γ 3

/-- Helper: `γ_i` anticommutes with `Γ = γ_0 γ_1 γ_2 γ_3` for `i ∈ {0,1,2,3}` and commutes
    with `Γ` for `i ∈ {4,5,6,7}`, under `γ_i^2 = 1` and `γ_i γ_j = -γ_j γ_i` (`i ≠ j`). -/
theorem clifford8_gamma4_signs {R : Type*} [Ring R] (γ : Fin 8 → R)
    (hsq : ∀ i : Fin 8, γ i * γ i = 1)
    (hanti : ∀ i j : Fin 8, i ≠ j → γ i * γ j = -(γ j * γ i)) :
    (∀ i : Fin 8, i.val < 4 → γ i * cliffordGamma4 γ = -(cliffordGamma4 γ * γ i)) ∧
    (∀ i : Fin 8, 4 ≤ i.val → γ i * cliffordGamma4 γ = cliffordGamma4 γ * γ i) := by
  unfold cliffordGamma4
  have ha : ∀ i j : Fin 8, i ≠ j → γ i * γ j = -(γ j * γ i) := hanti
  constructor
  · intro i hi
    fin_cases i
    · -- i = 0
      calc γ 0 * (γ 0 * γ 1 * γ 2 * γ 3)
          = (γ 0 * γ 0) * γ 1 * γ 2 * γ 3 := by simp [mul_assoc]
        _ = γ 1 * γ 2 * γ 3 := by rw [hsq 0, one_mul]
        _ = γ 1 * γ 2 * γ 3 * (γ 0 * γ 0) := by rw [hsq 0, mul_one]
        _ = γ 1 * γ 2 * (γ 3 * γ 0) * γ 0 := by simp [mul_assoc]
        _ = -(γ 1 * γ 2 * (γ 0 * γ 3) * γ 0) := by rw [ha 3 0 (by decide)]; simp [mul_assoc]
        _ = -(γ 1 * (γ 2 * γ 0) * γ 3 * γ 0) := by simp [mul_assoc]
        _ = γ 1 * (γ 0 * γ 2) * γ 3 * γ 0 := by rw [ha 2 0 (by decide)]; simp [mul_assoc]
        _ = (γ 1 * γ 0) * γ 2 * γ 3 * γ 0 := by simp [mul_assoc]
        _ = -(γ 0 * γ 1 * γ 2 * γ 3 * γ 0) := by rw [ha 1 0 (by decide)]; simp [mul_assoc]
    · -- i = 1
      calc γ 1 * (γ 0 * γ 1 * γ 2 * γ 3)
          = (γ 1 * γ 0) * γ 1 * γ 2 * γ 3 := by simp [mul_assoc]
        _ = -(γ 0 * (γ 1 * γ 1) * γ 2 * γ 3) := by rw [ha 1 0 (by decide)]; simp [mul_assoc]
        _ = -(γ 0 * γ 2 * γ 3) := by rw [hsq 1, mul_one]
        _ = -(γ 0 * γ 2 * γ 3 * (γ 1 * γ 1)) := by rw [hsq 1, mul_one]
        _ = -(γ 0 * γ 2 * (γ 3 * γ 1) * γ 1) := by simp [mul_assoc]
        _ = γ 0 * γ 2 * (γ 1 * γ 3) * γ 1 := by rw [ha 3 1 (by decide)]; simp [mul_assoc]
        _ = γ 0 * (γ 2 * γ 1) * γ 3 * γ 1 := by simp [mul_assoc]
        _ = -(γ 0 * γ 1 * γ 2 * γ 3 * γ 1) := by rw [ha 2 1 (by decide)]; simp [mul_assoc]
    · -- i = 2
      calc γ 2 * (γ 0 * γ 1 * γ 2 * γ 3)
          = (γ 2 * γ 0) * γ 1 * γ 2 * γ 3 := by simp [mul_assoc]
        _ = -(γ 0 * (γ 2 * γ 1) * γ 2 * γ 3) := by rw [ha 2 0 (by decide)]; simp [mul_assoc]
        _ = γ 0 * γ 1 * (γ 2 * γ 2) * γ 3 := by rw [ha 2 1 (by decide)]; simp [mul_assoc]
        _ = γ 0 * γ 1 * γ 3 := by rw [hsq 2, mul_one]
        _ = γ 0 * γ 1 * γ 3 * (γ 2 * γ 2) := by rw [hsq 2, mul_one]
        _ = γ 0 * γ 1 * (γ 3 * γ 2) * γ 2 := by simp [mul_assoc]
        _ = -(γ 0 * γ 1 * γ 2 * γ 3 * γ 2) := by rw [ha 3 2 (by decide)]; simp [mul_assoc]
    · -- i = 3
      calc γ 3 * (γ 0 * γ 1 * γ 2 * γ 3)
          = (γ 3 * γ 0) * γ 1 * γ 2 * γ 3 := by simp [mul_assoc]
        _ = -(γ 0 * (γ 3 * γ 1) * γ 2 * γ 3) := by rw [ha 3 0 (by decide)]; simp [mul_assoc]
        _ = γ 0 * γ 1 * (γ 3 * γ 2) * γ 3 := by rw [ha 3 1 (by decide)]; simp [mul_assoc]
        _ = -(γ 0 * γ 1 * γ 2 * γ 3 * γ 3) := by rw [ha 3 2 (by decide)]; simp [mul_assoc]
    all_goals simp at hi
  · intro i hi
    have h0 : i ≠ 0 := by intro h; subst h; omega
    have h1 : i ≠ 1 := by intro h; subst h; omega
    have h2 : i ≠ 2 := by intro h; subst h; omega
    have h3 : i ≠ 3 := by intro h; subst h; omega
    calc γ i * (γ 0 * γ 1 * γ 2 * γ 3)
        = (γ i * γ 0) * γ 1 * γ 2 * γ 3 := by simp [mul_assoc]
      _ = -(γ 0 * (γ i * γ 1) * γ 2 * γ 3) := by rw [ha i 0 h0]; simp [mul_assoc]
      _ = γ 0 * γ 1 * (γ i * γ 2) * γ 3 := by rw [ha i 1 h1]; simp [mul_assoc]
      _ = -(γ 0 * γ 1 * γ 2 * (γ i * γ 3)) := by rw [ha i 2 h2]; simp [mul_assoc]
      _ = γ 0 * γ 1 * γ 2 * γ 3 * γ i := by rw [ha i 3 h3]; simp [mul_assoc]

/-- `Γ² = 1` for the 4-form `Γ = γ_0 γ_1 γ_2 γ_3`. -/
theorem clifford8_gamma4_sq_one {R : Type*} [Ring R] (γ : Fin 8 → R)
    (hsq : ∀ i : Fin 8, γ i * γ i = 1)
    (hanti : ∀ i j : Fin 8, i ≠ j → γ i * γ j = -(γ j * γ i)) :
    cliffordGamma4 γ * cliffordGamma4 γ = 1 := by
  unfold cliffordGamma4
  calc γ 0 * γ 1 * γ 2 * γ 3 * (γ 0 * γ 1 * γ 2 * γ 3)
      = γ 0 * γ 1 * γ 2 * (γ 3 * γ 0) * γ 1 * γ 2 * γ 3 := by simp [mul_assoc]
    _ = -(γ 0 * γ 1 * (γ 2 * γ 0) * γ 3 * γ 1 * γ 2 * γ 3) := by
          rw [hanti 3 0 (by decide)]; simp [mul_assoc]
    _ = γ 0 * (γ 1 * γ 0) * γ 2 * γ 3 * γ 1 * γ 2 * γ 3 := by
          rw [hanti 2 0 (by decide)]; simp [mul_assoc]
    _ = -((γ 0 * γ 0) * γ 1 * γ 2 * γ 3 * γ 1 * γ 2 * γ 3) := by
          rw [hanti 1 0 (by decide)]; simp [mul_assoc]
    _ = -(γ 1 * γ 2 * (γ 3 * γ 1) * γ 2 * γ 3) := by
          rw [hsq 0, one_mul]; simp [mul_assoc]
    _ = γ 1 * (γ 2 * γ 1) * γ 3 * γ 2 * γ 3 := by
          rw [hanti 3 1 (by decide)]; simp [mul_assoc]
    _ = -((γ 1 * γ 1) * γ 2 * γ 3 * γ 2 * γ 3) := by
          rw [hanti 2 1 (by decide)]; simp [mul_assoc]
    _ = -(γ 2 * (γ 3 * γ 2) * γ 3) := by
          rw [hsq 1, one_mul]; simp [mul_assoc]
    _ = (γ 2 * γ 2) * (γ 3 * γ 3) := by
          rw [hanti 3 2 (by decide)]; simp [mul_assoc]
    _ = 1 := by rw [hsq 2, hsq 3, one_mul]

/-- **Algebraic Ring-Level Baym–Kadanoff 2PI Bethe–Salpeter Ladder Cancellation** (Section 6.1):
    For `Γ = γ_0 γ_1 γ_2 γ_3` in an abstract 8-generator Clifford ring `R`, the spinor sum
    `∑_{I : Fin 8} γ_I Γ γ_I` vanishes IDENTICALLY (`-4 Γ + 4 Γ = 0`) while
    `∑_I γ_I · 1 · γ_I = 8 · 1` (algebraic ring-level Clifford identities, distinct from
    thermal-ensemble construction and physical operator representation). -/
theorem clifford8_bethe_salpeter_ladder_zero {R : Type*} [Ring R] (γ : Fin 8 → R)
    (hsq : ∀ i : Fin 8, γ i * γ i = 1)
    (hanti : ∀ i j : Fin 8, i ≠ j → γ i * γ j = -(γ j * γ i)) :
    (∑ i : Fin 8, γ i * cliffordGamma4 γ * γ i) = 0 ∧
    (∑ i : Fin 8, γ i * (1 : R) * γ i) = (8 : R) := by
  obtain ⟨hneg, hpos⟩ := clifford8_gamma4_signs γ hsq hanti
  have hterm_neg : ∀ i : Fin 8, i.val < 4 → γ i * cliffordGamma4 γ * γ i = -cliffordGamma4 γ := by
    intro i hi
    calc γ i * cliffordGamma4 γ * γ i
        = (-(cliffordGamma4 γ * γ i)) * γ i := by rw [hneg i hi]
      _ = -(cliffordGamma4 γ * (γ i * γ i)) := by simp [mul_assoc]
      _ = -cliffordGamma4 γ := by rw [hsq i, mul_one]
  have hterm_pos : ∀ i : Fin 8, 4 ≤ i.val → γ i * cliffordGamma4 γ * γ i = cliffordGamma4 γ := by
    intro i hi
    calc γ i * cliffordGamma4 γ * γ i
        = (cliffordGamma4 γ * γ i) * γ i := by rw [hpos i hi]
      _ = cliffordGamma4 γ * (γ i * γ i) := by simp [mul_assoc]
      _ = cliffordGamma4 γ := by rw [hsq i, mul_one]
  constructor
  · rw [Fin.sum_univ_eight]
    rw [hterm_neg 0 (by decide), hterm_neg 1 (by decide),
        hterm_neg 2 (by decide), hterm_neg 3 (by decide),
        hterm_pos 4 (by decide), hterm_pos 5 (by decide),
        hterm_pos 6 (by decide), hterm_pos 7 (by decide)]
    abel
  · rw [Fin.sum_univ_eight]
    simp only [mul_one, hsq]
    norm_num

/-- **Exact Non-Conservation Commutator Identity** (Section 6.1):
    For any bosonic coefficients `X : Fin 8 → R` in the Yukawa vertex `∑_I (γ_I X_I)`,
    the commutator with `Γ = γ_0 γ_1 γ_2 γ_3` reduces identically to
    `∑_{I : Fin 8} (γ_I Γ - Γ γ_I) X_I = 2 * ∑_{I < 4} (γ_I Γ) X_I`, isolating the exact
    non-zero `[H, B]` commutator (in sharp contrast to `∑_I (γ_I · 1 - 1 · γ_I) X_I = 0`)! -/
theorem clifford8_yukawa_nonconserved_commutator {R : Type*} [Ring R] (γ X : Fin 8 → R)
    (hsq : ∀ i : Fin 8, γ i * γ i = 1)
    (hanti : ∀ i j : Fin 8, i ≠ j → γ i * γ j = -(γ j * γ i)) :
    (∑ i : Fin 8, (γ i * cliffordGamma4 γ - cliffordGamma4 γ * γ i) * X i) =
      2 * ((γ 0 * cliffordGamma4 γ) * X 0 + (γ 1 * cliffordGamma4 γ) * X 1 +
           (γ 2 * cliffordGamma4 γ) * X 2 + (γ 3 * cliffordGamma4 γ) * X 3) := by
  obtain ⟨hneg, hpos⟩ := clifford8_gamma4_signs γ hsq hanti
  have hc_neg : ∀ i : Fin 8, i.val < 4 →
      γ i * cliffordGamma4 γ - cliffordGamma4 γ * γ i = 2 * (γ i * cliffordGamma4 γ) := by
    intro i hi
    have h := hneg i hi
    have h' : cliffordGamma4 γ * γ i = -(γ i * cliffordGamma4 γ) := by
      rw [h, neg_neg]
    rw [h', sub_neg_eq_add, two_mul]
  have hc_pos : ∀ i : Fin 8, 4 ≤ i.val →
      γ i * cliffordGamma4 γ - cliffordGamma4 γ * γ i = 0 := by
    intro i hi
    rw [hpos i hi, sub_self]
  rw [Fin.sum_univ_eight]
  rw [hc_neg 0 (by decide), hc_neg 1 (by decide),
      hc_neg 2 (by decide), hc_neg 3 (by decide),
      hc_pos 4 (by decide), hc_pos 5 (by decide),
      hc_pos 6 (by decide), hc_pos 7 (by decide)]
  simp only [zero_mul, add_zero, mul_add, mul_assoc]

end OSTQD_TYPEIII_COMB
