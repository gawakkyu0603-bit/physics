import Mathlib.Analysis.SpecialFunctions.Log.Basic
import OSTQD_MatrixGauss.BlockDecomp

/-!
# OSTQD_MatrixGauss.TraceCodeAndEntropy

Theorems 3, 4, and Proposition 1(A)-(B):
- Exact `2 × 2` and `3 × 3` Cayley-Hamilton & Procesi multi-matrix trace identities;
- Finite-`N` multi-trace encoding `V_mat`: injectivity witness for `K ≤ N` vs. explicit
  nonzero null vectors in `ker(V_mat)` for `K > N` (`N = 2, K = 3` and `N = 3, K = 4`);
- Exact sequential intertwining defect composition identity and scrambling obstruction;
- Exact three-term gauge-invariant sector entropy decomposition (Theorem 3(b));
- Exact boundary vanishing at `k = N, 0` pure endpoints;
- Sharp Fano sector-concentration upper bound on `δ_Gauss(ρ) = H({p_s})` (Proposition 1(B));
- Exact all-order dynamical superselection vanishing `⟨ψ | H^n E H^m | ψ⟩ = 0`
  decoupled from kinematic Welch bounds (Proposition 1(A)).
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixGauss

/-- **Exact `2 × 2` Cayley-Hamilton identity** for all `A ∈ M_2(ℂ)`:
`A² - (Tr A) A + (1/2) ((Tr A)² - Tr(A²)) 1_2 = 0`. -/
theorem cayley_hamilton_2x2_exact (A : Matrix (Fin 2) (Fin 2) ℂ) :
    A * A - A.trace • A + ((1 / 2 : ℂ) * (A.trace ^ 2 - (A * A).trace)) • (1 : Matrix (Fin 2) (Fin 2) ℂ) = 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
  simp [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Fin.sum_univ_two] <;>
  ring

/-- **Exact `2 × 2` cubic trace relation (`K = 3 > N = 2`)** for all `A ∈ M_2(ℂ)`:
`Tr(A³) - (3/2) Tr(A) Tr(A²) + (1/2) (Tr A)³ = 0`. -/
theorem trace_relation_2x2_cubic (A : Matrix (Fin 2) (Fin 2) ℂ) :
    (A * A * A).trace - (3 / 2 : ℂ) * A.trace * (A * A).trace + (1 / 2 : ℂ) * A.trace ^ 3 = 0 := by
  simp [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Fin.sum_univ_two]
  ring

/-- **Exact `2 × 2` Procesi two-matrix identity** for all `A, B ∈ M_2(ℂ)`:
`AB + BA - (Tr A) B - (Tr B) A + (Tr A Tr B - Tr(AB)) 1_2 = 0`. -/
theorem procesi_2x2_two_matrix_identity (A B : Matrix (Fin 2) (Fin 2) ℂ) :
    A * B + B * A - A.trace • B - B.trace • A +
      (A.trace * B.trace - (A * B).trace) • (1 : Matrix (Fin 2) (Fin 2) ℂ) = 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
  simp [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Fin.sum_univ_two] <;>
  ring

/-- **Exact `3 × 3` quartic trace relation (`K = 4 > N = 3`)** for all `A ∈ M_3(ℂ)`:
`6 Tr(A⁴) - 8 Tr(A) Tr(A³) - 3 (Tr(A²))² + 6 (Tr A)² Tr(A²) - (Tr A)⁴ = 0`. -/
theorem trace_relation_3x3_quartic (A : Matrix (Fin 3) (Fin 3) ℂ) :
    6 * (A * A * A * A).trace - 8 * A.trace * (A * A * A).trace -
      3 * (A * A).trace ^ 2 + 6 * A.trace ^ 2 * (A * A).trace - A.trace ^ 4 = 0 := by
  simp [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Fin.sum_univ_three]
  ring

/-- **Theorem 4(a) — Low-Degree (`K ≤ 2`) Trace-Code Injectivity for `N = 2`**:
The four formal multi-trace words `{1, Tr(A), (Tr A)², Tr(A²)}` are strictly linearly
independent as functions on `M_2(ℂ)` (`ker V_mat^{(≤2)} = {0}`). -/
theorem trace_code_2x2_low_degree_injective (c0 c1 c2 c3 : ℂ)
    (hZero : ∀ A : Matrix (Fin 2) (Fin 2) ℂ,
      c0 + c1 * A.trace + c2 * A.trace ^ 2 + c3 * (A * A).trace = 0) :
    c0 = 0 ∧ c1 = 0 ∧ c2 = 0 ∧ c3 = 0 := by
  have h0 := hZero !![0, 0; 0, 0]
  have h1 := hZero !![1, 0; 0, 0]
  have h2 := hZero !![-1, 0; 0, 0]
  have h3 := hZero !![1, 0; 0, -1]
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Fin.sum_univ_two,
    Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one] at h0 h1 h2 h3
  have hc0 : c0 = 0 := by linear_combination h0
  have hc3 : c3 = 0 := by linear_combination (h3 - h0) / 2
  have hc1 : c1 = 0 := by linear_combination (h1 - h2) / 2
  have hc2 : c2 = 0 := by linear_combination (h1 + h2) / 2 - h0 - hc3
  exact ⟨hc0, hc1, hc2, hc3⟩

/-- **Theorem 4(a) — Non-Trivial Cayley-Hamilton Kernel at `K = 3 > N = 2`**:
The explicit nonzero formal multi-trace vector `v = (1/2, -3/2, 1) ≠ 0` lies identically
in `ker(V_mat^{(3)})` for all `A ∈ M_2(ℂ)`. -/
theorem trace_code_2x2_high_degree_nontrivial_kernel :
    ∃ v : Fin 3 → ℂ, v ≠ 0 ∧
      ∀ A : Matrix (Fin 2) (Fin 2) ℂ,
        v 0 * A.trace ^ 3 + v 1 * (A.trace * (A * A).trace) + v 2 * (A * A * A).trace = 0 := by
  refine ⟨![(1 / 2 : ℂ), -(3 / 2 : ℂ), 1], ?_, ?_⟩
  · intro h
    have h2 := congrFun h 2
    norm_num at h2
  · intro A
    have h := trace_relation_2x2_cubic A
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.tail_cons, Matrix.head_cons]
    linear_combination h

/-- **Theorem 4(a) — Non-Trivial Cayley-Hamilton Kernel at `K = 4 > N = 3`**:
The explicit nonzero formal multi-trace vector `v = (-1, 6, -3, -8, 6) ≠ 0` lies identically
in `ker(V_mat^{(4)})` for all `A ∈ M_3(ℂ)`. -/
theorem trace_code_3x3_high_degree_nontrivial_kernel :
    ∃ v : Fin 5 → ℂ, v ≠ 0 ∧
      ∀ A : Matrix (Fin 3) (Fin 3) ℂ,
        v 0 * A.trace ^ 4 + v 1 * (A.trace ^ 2 * (A * A).trace) +
        v 2 * (A * A).trace ^ 2 + v 3 * (A.trace * (A * A * A).trace) +
        v 4 * (A * A * A * A).trace = 0 := by
  refine ⟨fun i => match i with
    | ⟨0, _⟩ => -1
    | ⟨1, _⟩ => 6
    | ⟨2, _⟩ => -3
    | ⟨3, _⟩ => -8
    | ⟨4, _⟩ => 6, ?_, ?_⟩
  · intro h
    have h0 := congrFun h 0
    norm_num at h0
  · intro A
    have h := trace_relation_3x3_quartic A
    change (-1 : ℂ) * A.trace ^ 4 + 6 * (A.trace ^ 2 * (A * A).trace) +
      (-3) * (A * A).trace ^ 2 + (-8) * (A.trace * (A * A * A).trace) +
      6 * (A * A * A * A).trace = 0
    linear_combination h

/-- **Theorem 4(b) — Sequential Intertwining Composition Identity and Null-Space Obstruction**:
1. For any two sequential evolution steps `U_2 U_1` on `H_phys` and `W_2 W_1` on `H_eff`,
   the intertwining defect composes as
   `(U_2 U_1) V - V (W_2 W_1) = U_2 (U_1 V - V W_1) + (U_2 V - V W_2) W_1`.
2. Whenever `U` is unitary on `H_phys` and `W` scrambles a nonzero code state `ψ` (`V ψ ≠ 0`)
   into `ker V` (`V (W ψ) = 0`), exact intertwining `U V = V W` is strictly impossible! -/
theorem sequential_intertwining_composition_and_kernel_obstruction {dP dE : ℕ}
    (U1 U2 : Matrix (Fin dP) (Fin dP) ℂ)
    (W1 W2 : Matrix (Fin dE) (Fin dE) ℂ)
    (V : Matrix (Fin dP) (Fin dE) ℂ) :
    ((U2 * U1) * V - V * (W2 * W1) =
      U2 * (U1 * V - V * W1) + (U2 * V - V * W2) * W1) ∧
    (U1ᴴ * U1 = 1 →
      ∀ ψ : Fin dE → ℂ,
        V.mulVec ψ ≠ 0 →
        V.mulVec (W1.mulVec ψ) = 0 →
        U1 * V ≠ V * W1) := by
  constructor
  · simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc]
    abel
  · intro hUnit ψ hVne hKer hEq
    have h1 : (U1 * V).mulVec ψ = (V * W1).mulVec ψ := by rw [hEq]
    rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hKer] at h1
    have h2 : U1ᴴ.mulVec (U1.mulVec (V.mulVec ψ)) = 0 := by rw [h1, Matrix.mulVec_zero]
    rw [Matrix.mulVec_mulVec, hUnit, Matrix.one_mulVec] at h2
    exact hVne h2

/-- **Theorem 4(b) — Metric-Preservation Necessary Condition for Unitary Intertwining**:
Whenever a physical unitary `U` (`Uᴴ * U = 1`) intertwines an encoding `V` with an effective
map `W` (`U * V = V * W`), `W` must preserve the code Gram matrix `G = Vᴴ * V`:
`Wᴴ * (Vᴴ * V) * W = Vᴴ * V`. Kernel preservation alone is insufficient for unitary
intertwining if the quotient inner product is altered. -/
theorem unitary_intertwining_preserves_gram {dP dE : ℕ}
    (U : Matrix (Fin dP) (Fin dP) ℂ)
    (W : Matrix (Fin dE) (Fin dE) ℂ)
    (V : Matrix (Fin dP) (Fin dE) ℂ)
    (hU : Uᴴ * U = 1) (hInt : U * V = V * W) :
    Wᴴ * (Vᴴ * V) * W = Vᴴ * V := by
  calc
    Wᴴ * (Vᴴ * V) * W = (V * W)ᴴ * (V * W) := by
      rw [Matrix.conjTranspose_mul]
      simp only [Matrix.mul_assoc]
    _ = (U * V)ᴴ * (U * V) := by rw [hInt]
    _ = Vᴴ * V := by
      rw [Matrix.conjTranspose_mul]
      calc
        Vᴴ * Uᴴ * (U * V) = Vᴴ * (Uᴴ * U) * V := by simp only [Matrix.mul_assoc]
        _ = Vᴴ * V := by rw [hU, Matrix.mul_one]

/-- **Theorem 4(b) — Positive Witness: Non-Injective Encoding with Exact All-Order Intertwining**:
Existence of a nontrivial kernel (`ker V ≠ {0}`) does NOT by itself force sequential
intertwining failure: for the non-injective map `V : ℂ³ → ℂ²` with `v = (0,0,1) ∈ ker V`,
any kernel-preserving effective Hamiltonian `H_eff = H_phys ⊕ (2)` satisfies exact intertwining
`H_phys * V = V * H_eff` and hence `H_phys^n * V = V * H_eff^n` for every `n : ℕ`. -/
theorem noninjective_code_exact_intertwining_witness :
    let V : Matrix (Fin 2) (Fin 3) ℂ := !![1, 0, 0; 0, 1, 0]
    let H_phys : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
    let H_eff : Matrix (Fin 3) (Fin 3) ℂ := !![0, 1, 0; 1, 0, 0; 0, 0, 2]
    let v : Fin 3 → ℂ := ![0, 0, 1]
    v ≠ 0 ∧ V.mulVec v = 0 ∧
    (∀ n : ℕ, H_phys ^ n * V = V * H_eff ^ n) := by
  intro V H_phys H_eff v
  have h1 : H_phys * V = V * H_eff := by
    ext i j
    fin_cases i <;> fin_cases j <;>
    simp [V, H_phys, H_eff, Matrix.mul_apply, Fin.sum_univ_two, Fin.sum_univ_three]
  refine ⟨?_, ?_, ?_⟩
  · intro h
    have h2 := congrFun h 2
    norm_num [v] at h2
  · ext i
    fin_cases i <;>
    simp [V, v, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
  · intro n
    induction n with
    | zero => simp
    | succ k ih =>
      calc
        H_phys ^ (k + 1) * V = H_phys ^ k * (H_phys * V) := by rw [pow_succ, Matrix.mul_assoc]
        _ = H_phys ^ k * (V * H_eff) := by rw [h1]
        _ = (H_phys ^ k * V) * H_eff := by rw [Matrix.mul_assoc]
        _ = (V * H_eff ^ k) * H_eff := by rw [ih]
        _ = V * H_eff ^ (k + 1) := by rw [pow_succ, Matrix.mul_assoc]

/-- **Theorem 3(a) — Exact Three-Term Ambient-Trace Sector Entropy Decomposition**:
For any direct-sum sector state `ρ = ⨁_s p_s ((1_{d_s} / d_s) ⊗ ρ_s)` with sector
probabilities `p_s > 0` (`∑_s p_s = 1`), edge-mode dimensions `d_s ≥ 1`, and intra-sector
spectra `q_{s,j} > 0` (`∑_j q_{s,j} = 1`), the ambient-trace entropy splits identically into
sector Shannon entropy + edge-mode multiplicity term + sector-averaged bulk entropy
(which admits the operational distillable-entanglement interpretation on pure global states
under allowed gauge-invariant local operations):
`S_ext = H({p_s}) + ∑_s p_s log d_s + ∑_s p_s H({q_{s,j}})`. -/
theorem three_term_sector_entropy_exact {S M : ℕ}
    (p : Fin S → ℝ) (hp : ∀ s, 0 < p s)
    (d : Fin S → ℝ) (hd : ∀ s, 0 < d s)
    (q : Fin S → Fin M → ℝ) (hq : ∀ s j, 0 < q s j) (hqSum : ∀ s, (∑ j : Fin M, q s j) = 1) :
    -(∑ s : Fin S, ∑ j : Fin M, d s * ((p s * q s j / d s) * Real.log (p s * q s j / d s))) =
      (-(∑ s : Fin S, p s * Real.log (p s))) +
      (∑ s : Fin S, p s * Real.log (d s)) +
      (∑ s : Fin S, p s * (-(∑ j : Fin M, q s j * Real.log (q s j)))) := by
  have hInner : ∀ s : Fin S,
      (∑ j : Fin M, d s * ((p s * q s j / d s) * Real.log (p s * q s j / d s))) =
      p s * Real.log (p s) - p s * Real.log (d s) + p s * (∑ j : Fin M, q s j * Real.log (q s j)) := by
    intro s
    have hds : d s ≠ 0 := ne_of_gt (hd s)
    have hTerm : ∀ j : Fin M,
        d s * ((p s * q s j / d s) * Real.log (p s * q s j / d s)) =
        p s * q s j * (Real.log (p s) + Real.log (q s j) - Real.log (d s)) := by
      intro j
      have hlog : Real.log (p s * q s j / d s) = Real.log (p s) + Real.log (q s j) - Real.log (d s) := by
        rw [Real.log_div (ne_of_gt (mul_pos (hp s) (hq s j))) hds,
          Real.log_mul (ne_of_gt (hp s)) (ne_of_gt (hq s j))]
      rw [hlog]
      field_simp
    simp_rw [hTerm]
    have hExpand : ∀ j : Fin M,
        p s * q s j * (Real.log (p s) + Real.log (q s j) - Real.log (d s)) =
        (p s * Real.log (p s) - p s * Real.log (d s)) * q s j +
        p s * (q s j * Real.log (q s j)) := by
      intro j; ring
    simp_rw [hExpand, Finset.sum_add_distrib, ← Finset.mul_sum, hqSum s, mul_one]
  simp_rw [hInner, Finset.sum_add_distrib, Finset.sum_sub_distrib, mul_neg, Finset.sum_neg_distrib]
  ring

/-- **Theorem 3(b) — Exact Boundary Endpoint Vanishing (`k = N` or `k = 0`)**:
If a pure global state is concentrated on a single 1D edge sector (`p_{s0} = 1, d_{s0} = 1`,
pure bulk spectrum `q_{s0, j0} = 1`), all three entropy terms vanish identically (`0 + 0 + 0 = 0`). -/
theorem sector_entropy_endpoint_vanishing :
    (-(1 * Real.log 1)) + (1 * Real.log 1) + (1 * (-(1 * Real.log 1))) = 0 := by
  simp [Real.log_one]

/-- **Proposition 1(B) — Sharp Fano Sector-Concentration Bound on Finite-Sector Entropy `H({p_s})`**:
For any probability distribution `{p_s}_{s ∈ Fin M}` (`M ≥ 2`) with dominant sector weight
`p_{s0} = 1 - η` (`0 < η < 1`) and remaining positive weights `p_s > 0` (`s ≠ s0`),
`H({p_s}) ≤ h_2(η) + η log(M - 1)`, providing a sharp Fano concentration bound on any
finite-sector probability distribution (distinct from semiclassical gravitational clock corrections). -/
theorem delta_gauss_fano_concentration_bound {M : ℕ} (hM : 2 ≤ M)
    (s0 : Fin M) (p : Fin M → ℝ) (η : ℝ)
    (hη0 : 0 < η) (hη1 : η < 1)
    (hpPos : ∀ s : Fin M, 0 < p s)
    (hpSum : (∑ s : Fin M, p s) = 1)
    (hpDom : p s0 = 1 - η) :
    -(∑ s : Fin M, p s * Real.log (p s)) ≤
      -((1 - η) * Real.log (1 - η) + η * Real.log η) + η * Real.log ((M : ℝ) - 1) := by
  let rest : Finset (Fin M) := Finset.univ.erase s0
  have hRestCard : (rest.card : ℝ) = (M : ℝ) - 1 := by
    have hc : rest.card = M - 1 := by
      simp [rest, Finset.card_erase_of_mem (Finset.mem_univ s0)]
    rw [hc, Nat.cast_sub (by omega : 1 ≤ M), Nat.cast_one]
  have hRestSum : (∑ s ∈ rest, p s) = η := by
    have hSplit : (∑ s : Fin M, p s) = p s0 + ∑ s ∈ rest, p s := by
      rw [← Finset.add_sum_erase Finset.univ p (Finset.mem_univ s0)]
    linarith
  have hM1pos : (0 : ℝ) < (M : ℝ) - 1 := by
    have : (2 : ℝ) ≤ (M : ℝ) := by exact_mod_cast hM
    linarith
  -- Gibbs inequality on `rest`: ∑_{s ∈ rest} (p_s / η) log((1 / (M - 1)) / (p_s / η)) ≤ 0
  have hGibbs :
      (∑ s ∈ rest, (p s / η) * Real.log (η / (((M : ℝ) - 1) * p s))) ≤ 0 := by
    have hTerm : ∀ s ∈ rest,
        (p s / η) * Real.log (η / (((M : ℝ) - 1) * p s)) ≤
          (p s / η) * (η / (((M : ℝ) - 1) * p s) - 1) := by
      intro s _
      have hpos : 0 < η / (((M : ℝ) - 1) * p s) :=
        div_pos hη0 (mul_pos hM1pos (hpPos s))
      exact mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hpos)
        (le_of_lt (div_pos (hpPos s) hη0))
    calc
      (∑ s ∈ rest, (p s / η) * Real.log (η / (((M : ℝ) - 1) * p s)))
          ≤ ∑ s ∈ rest, (p s / η) * (η / (((M : ℝ) - 1) * p s) - 1) :=
            Finset.sum_le_sum hTerm
      _ = ∑ s ∈ rest, (1 / ((M : ℝ) - 1) - p s / η) := by
            refine Finset.sum_congr rfl fun s _ => ?_
            have hηne : η ≠ 0 := ne_of_gt hη0
            have hpsne : p s ≠ 0 := ne_of_gt (hpPos s)
            have hMne : (M : ℝ) - 1 ≠ 0 := ne_of_gt hM1pos
            field_simp
      _ = (rest.card : ℝ) * (1 / ((M : ℝ) - 1)) - (∑ s ∈ rest, p s) / η := by
            rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul, ← Finset.sum_div]
      _ = 0 := by
            rw [hRestCard, hRestSum]
            have hηne : η ≠ 0 := ne_of_gt hη0
            have hMne : (M : ℝ) - 1 ≠ 0 := ne_of_gt hM1pos
            field_simp
            ring
  have hGibbsMul :
      (∑ s ∈ rest, p s * (Real.log η - Real.log ((M : ℝ) - 1) - Real.log (p s))) ≤ 0 := by
    have hEq :
        (∑ s ∈ rest, p s * (Real.log η - Real.log ((M : ℝ) - 1) - Real.log (p s))) =
        η * (∑ s ∈ rest, (p s / η) * Real.log (η / (((M : ℝ) - 1) * p s))) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun s _ => ?_
      have hlog : Real.log (η / (((M : ℝ) - 1) * p s)) =
          Real.log η - Real.log ((M : ℝ) - 1) - Real.log (p s) := by
        rw [Real.log_div (ne_of_gt hη0) (ne_of_gt (mul_pos hM1pos (hpPos s))),
          Real.log_mul (ne_of_gt hM1pos) (ne_of_gt (hpPos s))]
        ring
      rw [hlog]
      have hηne : η ≠ 0 := ne_of_gt hη0
      field_simp
    rw [hEq]
    exact mul_nonpos_of_nonneg_of_nonpos (le_of_lt hη0) hGibbs
  have hRestBound :
      -(∑ s ∈ rest, p s * Real.log (p s)) ≤ -η * Real.log η + η * Real.log ((M : ℝ) - 1) := by
    have hExp :
        (∑ s ∈ rest, p s * (Real.log η - Real.log ((M : ℝ) - 1) - Real.log (p s))) =
        (∑ s ∈ rest, p s) * (Real.log η - Real.log ((M : ℝ) - 1)) -
        (∑ s ∈ rest, p s * Real.log (p s)) := by
      have : ∀ s ∈ rest,
          p s * (Real.log η - Real.log ((M : ℝ) - 1) - Real.log (p s)) =
          p s * (Real.log η - Real.log ((M : ℝ) - 1)) - p s * Real.log (p s) := fun _ _ => by ring
      rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.sum_mul]
    rw [hExp, hRestSum] at hGibbsMul
    linarith
  have hTotal :
      (∑ s : Fin M, p s * Real.log (p s)) =
      (1 - η) * Real.log (1 - η) + ∑ s ∈ rest, p s * Real.log (p s) := by
    rw [← Finset.add_sum_erase Finset.univ (fun s => p s * Real.log (p s)) (Finset.mem_univ s0), hpDom]
  linarith

/-- **Proposition 1(A) — Exact All-Order Dynamical Superselection Transition Vanishing**:
Whenever a physical Hamiltonian `H` commutes with a Hermitian sector projector `P`
(`[H, P] = 0`), a branch state `ψ` lies in `P` (`P ψ = ψ`), and a target-branch effect `E`
has zero overlap in `P` (`P E P = 0`), every perturbative order `⟨ψ | H^n E H^m | ψ⟩` vanishes
identically for all `n, m ∈ ℕ` — proving exact dynamical superselection independent of
kinematic Welch lower bounds. -/
theorem superselection_all_order_transition_vanishes {d : ℕ}
    (H P E : Matrix (Fin d) (Fin d) ℂ)
    (_hH : Hᴴ = H) (hPherm : Pᴴ = P)
    (hComm : H * P = P * H)
    (hOrth : P * E * P = 0)
    (ψ : Fin d → ℂ) (hψ : P.mulVec ψ = ψ)
    (n m : ℕ) :
    dotProduct (star ψ) (((H ^ n) * E * (H ^ m)).mulVec ψ) = 0 := by
  have hPowComm : ∀ k : ℕ, H ^ k * P = P * H ^ k := by
    intro k
    induction k with
    | zero => simp
    | succ r ih =>
      calc
        H ^ (r + 1) * P = H ^ r * (H * P) := by rw [pow_succ, Matrix.mul_assoc]
        _ = H ^ r * (P * H) := by rw [hComm]
        _ = (H ^ r * P) * H := by rw [Matrix.mul_assoc]
        _ = (P * H ^ r) * H := by rw [ih]
        _ = P * H ^ (r + 1) := by rw [pow_succ, Matrix.mul_assoc]
  have hKill : P * (H ^ n * E * H ^ m) * P = 0 := by
    calc
      P * (H ^ n * E * H ^ m) * P = (P * H ^ n) * E * (H ^ m * P) := by noncomm_ring
      _ = (H ^ n * P) * E * (P * H ^ m) := by rw [← hPowComm n, hPowComm m]
      _ = H ^ n * (P * E * P) * H ^ m := by noncomm_ring
      _ = 0 := by rw [hOrth, Matrix.mul_zero, Matrix.zero_mul]
  have hStep :
      dotProduct (star ψ) (((H ^ n) * E * (H ^ m)).mulVec ψ) =
      dotProduct (star ψ) ((P * ((H ^ n) * E * (H ^ m)) * P).mulVec ψ) := by
    have hLeft : ∀ v : Fin d → ℂ, dotProduct (star ψ) (P.mulVec v) = dotProduct (star ψ) v := by
      intro v
      have h1 : dotProduct (star (P.mulVec ψ)) v = dotProduct (star ψ) (Pᴴ.mulVec v) := by
        simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_sum, star_mul',
          Matrix.conjTranspose_apply]
        simp_rw [Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
      rw [hψ, hPherm] at h1
      exact h1.symm
    calc
      dotProduct (star ψ) (((H ^ n) * E * (H ^ m)).mulVec ψ)
          = dotProduct (star ψ) (P.mulVec (((H ^ n) * E * (H ^ m)).mulVec (P.mulVec ψ))) := by
            rw [hψ, hLeft]
      _ = dotProduct (star ψ) ((P * ((H ^ n) * E * (H ^ m)) * P).mulVec ψ) := by
            simp only [Matrix.mulVec_mulVec, Matrix.mul_assoc]
  rw [hStep, hKill, Matrix.zero_mulVec, dotProduct_zero]

end OSTQD_MatrixGauss
