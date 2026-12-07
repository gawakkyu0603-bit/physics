import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic

/-!
# OSTQD_BFSS_HOLONOMY_QRF.MultiProbeCPLRigidity

Machine-checked proofs of multi-probe intersubjective CPL rigidity, universal `K ≥ 3`
Kruskal broadcasting rigidity and diagonal Hessian curvature, and exact moduli obstructions:

1. **Unitary Normalization & Total Probability**:
   For arbitrary finite `d`, `K ≥ 1`, Kraus factor `L : Fin m → Fin d → ℂ` with PSD Gram matrix
   `G a b = ∑ r, star (L r a) * L r b` (`∑ a, (G a a).re = 1`), and probe unitaries `U_j ∈ U(d)`,
   the agreement probability obeys `multiprobeAgreeProb L U ≤ 1` with exact defect sum of squares
   `1 - multiprobeAgreeProb L U = ∑_{non-const x} ∑_r |A_r(x)|²`.
2. **`K = 2` Identical-Kraus Continuous Moduli & `d = 2` Exact Curvature**:
   - Unconstrained `U(d)/T^d` (`U_2 = conj(U_1)`) and `S_2`-symmetric `O(d)/(ℤ_2)^d` (`U_1 = U_2 = O`)
     yield `P_agree^(2) ≡ 1` identically.
   - For `d = 2, K = 2` with Gram coherence `γ` (`‖γ‖ ≤ 1`), exact closed form
     `P_agree^(2)(θ, φ) = 1 - (1/2)(1 - Re(γ e^{-2iφ})) sin²(θ)` gives Taylor quadratic coefficient
     `(1/2) δ''(0) = lim_{θ → 0} δ(θ)/θ² = (1/2)(1 - Re(γ e^{-2iφ})) ≥ (1 - ‖γ‖)/2`,
     corresponding to Hessian second derivative `δ''(0) = 1 - Re(γ e^{-2iφ}) ≥ 1 - ‖γ‖`
     (attaining equality `1 - ‖γ‖` at `φ = +arg(γ)/2`).
3. **Universal `K ≥ 3` Kruskal Broadcasting Rigidity** (arbitrary finite `d ≥ 2`, `K ≥ 3`, PSD `G` with `G_{aa} > 0`):
   `P_agree^(K) = 1` iff there exists a SINGLE common permutation `π ∈ S_d` such that EVERY `U_j`
   is monomial with permutation `π` (`U_j a y = 0` for `y ≠ π a`, `|U_j a (π a)|² = 1`).
4. **Universal `K ≥ 3` Diagonal Quadratic-Form / Hessian Theorem**:
   Along ANY differentiable unitary curves `U_j(t)` with `U_j(0) = 1`, `U_j'(0) = i H_j` (`H_j` Hermitian),
   ALL off-diagonal Gram entries `G_{ab}` (`a ≠ b`) vanish identically at `O(t²)`,
   yielding exact second-order Taylor coefficient
   `(1/2) δ''(0) = lim_{t → 0} (1 - P_agree^(K)(U(t))) / t² = ∑_j ∑_{a<b} (G_{aa} + G_{bb}) |(H_j)_{ab}|²`
   (i.e. Hessian second derivative `δ''(0) = 2 ∑_j ∑_{a<b} (G_{aa} + G_{bb}) |(H_j)_{ab}|²`,
   whose eigenvalues in an orthonormal `u(d)/t^d` basis with `|(H_j)_{ab}|² = 1/2` are `G_{aa} + G_{bb}`),
   strictly positive whenever `G_{aa} > 0` and some off-diagonal `(H_j)_{ab} ≠ 0`,
   plus exact `d = 2, K = 3` GHZ closed form `P_agree^(3)(θ) = 1 - (3/4) sin²(2θ)`.
5. **Continuous Obstructions**:
   `G`-equivariant `K`-probe moduli invariance (under symmetry of the input-contracted output
   amplitude tensor), micro-shell `U(d_micro)` refinement invariance, and trivial constant-POVM
   zero-defect collapse with zero state discrimination.
-/

open scoped BigOperators Matrix
open Complex Matrix Filter Topology

namespace OSTQD_BFSS_HOLONOMY_QRF

/-- Unitary `d × d` complex matrix predicate. -/
def IsUnitaryMat {d : ℕ} (U : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  Uᴴ * U = 1 ∧ U * Uᴴ = 1

/-- Real orthogonal `d × d` matrix predicate. -/
def IsOrthogonalMat {d : ℕ} (O : Matrix (Fin d) (Fin d) ℝ) : Prop :=
  Oᵀ * O = 1 ∧ O * Oᵀ = 1

/-- Row orthonormality of a unitary matrix. -/
lemma isUnitaryMat_row_ortho {d : ℕ} {U : Matrix (Fin d) (Fin d) ℂ} (hU : IsUnitaryMat U)
    (a b : Fin d) : ∑ x : Fin d, star (U a x) * U b x = if a = b then 1 else 0 := by
  have h1 := congr_fun (congr_fun hU.2 b) a
  simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] at h1
  convert h1 using 1
  · refine Finset.sum_congr rfl fun x _ => ?_
    ring
  · by_cases hab : a = b
    · subst hab; simp
    · simp [hab, Ne.symm hab]

/-- Column orthonormality of a unitary matrix. -/
lemma isUnitaryMat_col_ortho {d : ℕ} {U : Matrix (Fin d) (Fin d) ℂ} (hU : IsUnitaryMat U)
    (x y : Fin d) : ∑ a : Fin d, star (U a x) * U a y = if x = y then 1 else 0 := by
  have h1 := congr_fun (congr_fun hU.1 x) y
  simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] at h1
  exact h1

/-- Row squared-norm equals 1 for a unitary matrix. -/
lemma isUnitaryMat_row_normSq {d : ℕ} {U : Matrix (Fin d) (Fin d) ℂ} (hU : IsUnitaryMat U)
    (a : Fin d) : ∑ x : Fin d, Complex.normSq (U a x) = 1 := by
  have h := congr_arg Complex.re (isUnitaryMat_row_ortho hU a a)
  simp only [↓reduceIte, Complex.one_re, Complex.re_sum] at h
  rw [← h]
  refine Finset.sum_congr rfl fun x _ => ?_
  simp [Complex.normSq_apply]

/-- Column squared-norm equals 1 for a unitary matrix. -/
lemma isUnitaryMat_col_normSq {d : ℕ} {U : Matrix (Fin d) (Fin d) ℂ} (hU : IsUnitaryMat U)
    (x : Fin d) : ∑ a : Fin d, Complex.normSq (U a x) = 1 := by
  have h := congr_arg Complex.re (isUnitaryMat_col_ortho hU x x)
  simp only [↓reduceIte, Complex.one_re, Complex.re_sum] at h
  rw [← h]
  refine Finset.sum_congr rfl fun a _ => ?_
  simp [Complex.normSq_apply]

/-- PSD Kraus Gram matrix `G_{ab} = ∑_r L_{ra}^* L_{rb}`. -/
def krausGram {m d : ℕ} (L : Fin m → Fin d → ℂ) (a b : Fin d) : ℂ :=
  ∑ r : Fin m, star (L r a) * L r b

/-- Physical Born broadcast amplitude `A_r(x) = ∑_a L_{ra} ∏_j star ((U_j)_{a, x(j)})`
    for rank-1 probe PVMs `{U_j |x⟩⟨x| U_j†}`. -/
def broadcastAmp {m K d : ℕ} (L : Fin m → Fin d → ℂ)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) (r : Fin m) (x : Fin K → Fin d) : ℂ :=
  ∑ a : Fin d, L r a * ∏ j : Fin K, star (U j a (x j))

/-- Average `K`-probe all-agree probability `P_agree^(K)(U_1, ..., U_K; L)`. -/
def multiprobeAgreeProb {m K d : ℕ} (L : Fin m → Fin d → ℂ)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) : ℝ :=
  ∑ x : Fin d, ∑ r : Fin m, Complex.normSq (broadcastAmp L U r (fun _ => x))

private lemma re_star_mul_self (z : ℂ) : (star z * z).re = Complex.normSq z := by
  simp [Complex.normSq_apply]

/-- Exact diagonal Gram real part equals sum of squared moduli of Kraus factors. -/
lemma krausGram_diag_re {m d : ℕ} (L : Fin m → Fin d → ℂ) (a : Fin d) :
    (krausGram L a a).re = ∑ r : Fin m, Complex.normSq (L r a) := by
  unfold krausGram
  rw [Complex.re_sum]
  refine Finset.sum_congr rfl fun r _ => re_star_mul_self (L r a)

/-- Exact Gram-matrix expansion of the `K`-probe agreement probability for physical PVMs `{U_j |x⟩⟨x| U_j†}`. -/
theorem multiprobeAgreeProb_eq_gram {m K d : ℕ} (L : Fin m → Fin d → ℂ)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) :
    multiprobeAgreeProb L U =
      (∑ x : Fin d, ∑ a : Fin d, ∑ b : Fin d,
        krausGram L a b * ∏ j : Fin K, (U j a x * star (U j b x))).re := by
  unfold multiprobeAgreeProb broadcastAmp krausGram
  simp only [Complex.re_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  calc ∑ r : Fin m, Complex.normSq (∑ a : Fin d, L r a * ∏ j : Fin K, star (U j a x))
      = ∑ r : Fin m, (star (∑ a : Fin d, L r a * ∏ j : Fin K, star (U j a x)) *
          (∑ b : Fin d, L r b * ∏ j : Fin K, star (U j b x))).re := by
        refine Finset.sum_congr rfl fun r _ => (re_star_mul_self _).symm
    _ = ∑ r : Fin m, ∑ a : Fin d, ∑ b : Fin d,
          (star (L r a) * L r b * ∏ j : Fin K, (U j a x * star (U j b x))).re := by
        refine Finset.sum_congr rfl fun r _ => ?_
        rw [star_sum, Finset.sum_mul, Complex.re_sum]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.mul_sum, Complex.re_sum]
        refine Finset.sum_congr rfl fun b _ => ?_
        congr 1
        rw [star_mul, star_prod, Finset.prod_mul_distrib]
        simp_rw [star_star]
        ring
    _ = ∑ a : Fin d, ∑ b : Fin d,
          ((∑ r : Fin m, star (L r a) * L r b) * ∏ j : Fin K, (U j a x * star (U j b x))).re := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun b _ => ?_
        rw [Finset.sum_mul, Complex.re_sum]

/-- Exact unitarity sum rule over all `d^K` outcome tuples `x : Fin K → Fin d`. -/
theorem multiprobe_total_prob_eq_trace {m K d : ℕ} (hK : 1 ≤ K)
    (L : Fin m → Fin d → ℂ) (U : Fin K → Matrix (Fin d) (Fin d) ℂ)
    (hU : ∀ j, IsUnitaryMat (U j)) :
    ∑ x : Fin K → Fin d, ∑ r : Fin m, Complex.normSq (broadcastAmp L U r x) =
      ∑ a : Fin d, (krausGram L a a).re := by
  have hK0 : K ≠ 0 := by omega
  have hterm : ∀ r : Fin m,
      ∑ x : Fin K → Fin d, Complex.normSq (broadcastAmp L U r x) =
        ∑ a : Fin d, Complex.normSq (L r a) := by
    intro r
    have h1 : ∑ x : Fin K → Fin d, Complex.normSq (broadcastAmp L U r x) =
        (∑ x : Fin K → Fin d, star (broadcastAmp L U r x) * broadcastAmp L U r x).re := by
      rw [Complex.re_sum]
      refine Finset.sum_congr rfl fun x _ => (re_star_mul_self _).symm
    rw [h1]
    have h2 : ∑ x : Fin K → Fin d, star (broadcastAmp L U r x) * broadcastAmp L U r x =
        ∑ a : Fin d, star (L r a) * L r a := by
      calc ∑ x : Fin K → Fin d, star (broadcastAmp L U r x) * broadcastAmp L U r x
          = ∑ x : Fin K → Fin d, ∑ a : Fin d, ∑ b : Fin d,
              star (L r a) * L r b * ∏ j : Fin K, (U j a (x j) * star (U j b (x j))) := by
            refine Finset.sum_congr rfl fun x _ => ?_
            unfold broadcastAmp
            rw [star_sum, Finset.sum_mul]
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun b _ => ?_
            rw [star_mul, star_prod, Finset.prod_mul_distrib]
            simp_rw [star_star]
            ring
        _ = ∑ a : Fin d, ∑ b : Fin d, star (L r a) * L r b *
              ∑ x : Fin K → Fin d, ∏ j : Fin K, (U j a (x j) * star (U j b (x j))) := by
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun b _ => ?_
            rw [← Finset.mul_sum]
        _ = ∑ a : Fin d, ∑ b : Fin d, star (L r a) * L r b *
              ∏ j : Fin K, ∑ y : Fin d, (U j a y * star (U j b y)) := by
            refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
            congr 1
            exact (Fintype.prod_sum (fun j y => U j a y * star (U j b y))).symm
        _ = ∑ a : Fin d, ∑ b : Fin d, star (L r a) * L r b * (if a = b then (1 : ℂ) else 0) := by
            refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
            congr 1
            have hprod : ∏ j : Fin K, ∑ y : Fin d, (U j a y * star (U j b y)) =
                ∏ _j : Fin K, (if a = b then (1 : ℂ) else 0) := by
              refine Finset.prod_congr rfl fun j _ => ?_
              have horth := isUnitaryMat_row_ortho (hU j) b a
              have hcomm : ∑ y : Fin d, (U j a y * star (U j b y)) =
                  ∑ y : Fin d, (star (U j b y) * U j a y) :=
                Finset.sum_congr rfl fun y _ => mul_comm _ _
              rw [hcomm, horth]
              by_cases hab : a = b <;> simp [hab, eq_comm]
            rw [hprod]
            by_cases hab : a = b <;> simp [hab, hK0]
        _ = ∑ a : Fin d, star (L r a) * L r a := by
            refine Finset.sum_congr rfl fun a _ => ?_
            simp
    rw [h2, Complex.re_sum]
    refine Finset.sum_congr rfl fun a _ => re_star_mul_self (L r a)
  rw [Finset.sum_comm]
  calc ∑ r : Fin m, ∑ x : Fin K → Fin d, Complex.normSq (broadcastAmp L U r x)
      = ∑ r : Fin m, ∑ a : Fin d, Complex.normSq (L r a) :=
        Finset.sum_congr rfl fun r _ => hterm r
    _ = ∑ a : Fin d, ∑ r : Fin m, Complex.normSq (L r a) := Finset.sum_comm
    _ = ∑ a : Fin d, (krausGram L a a).re :=
        Finset.sum_congr rfl fun a _ => (krausGram_diag_re L a).symm

/-- Predicate for constant outcome tuples `x(j) ≡ c`. -/
def IsConstTuple {K d : ℕ} (x : Fin K → Fin d) : Prop :=
  ∃ c : Fin d, ∀ j : Fin K, x j = c

instance instDecidableIsConstTuple {K d : ℕ} (x : Fin K → Fin d) : Decidable (IsConstTuple x) := by
  unfold IsConstTuple
  infer_instance

/-- Exact decomposition of the `K`-probe disagreement defect as a sum of squared amplitudes
    over all non-constant outcome tuples. -/
theorem multiprobe_defect_eq_nonconst_sum {m K d : ℕ} (hK : 1 ≤ K)
    (L : Fin m → Fin d → ℂ) (hnorm : ∑ a : Fin d, (krausGram L a a).re = 1)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) (hU : ∀ j, IsUnitaryMat (U j)) :
    1 - multiprobeAgreeProb L U =
      ∑ x ∈ Finset.univ.filter (fun x : Fin K → Fin d => ¬ IsConstTuple x),
        ∑ r : Fin m, Complex.normSq (broadcastAmp L U r x) := by
  have htot := multiprobe_total_prob_eq_trace hK L U hU
  rw [hnorm] at htot
  have hsplit := (Finset.sum_filter_add_sum_filter_not Finset.univ IsConstTuple
    (fun x : Fin K → Fin d => ∑ r : Fin m, Complex.normSq (broadcastAmp L U r x))).symm
  have hconst : (∑ x ∈ Finset.univ.filter (fun x : Fin K → Fin d => IsConstTuple x),
      ∑ r : Fin m, Complex.normSq (broadcastAmp L U r x)) = multiprobeAgreeProb L U := by
    unfold multiprobeAgreeProb
    symm
    refine Finset.sum_bij (fun (c : Fin d) _ => (fun _ : Fin K => c)) ?_ ?_ ?_ ?_
    · intro c _; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, ⟨c, fun _ => rfl⟩⟩
    · intro c₁ _ c₂ _ h
      exact congr_fun h ⟨0, by omega⟩
    · intro x hx
      obtain ⟨_, c, hc⟩ := Finset.mem_filter.mp hx
      exact ⟨c, Finset.mem_univ c, funext fun j => (hc j).symm⟩
    · intro c _; rfl
  linarith

/-- Universal upper bound `P_agree^(K) ≤ 1` for arbitrary `K ≥ 1`, finite `d`, and PSD Gram matrix. -/
theorem multiprobeAgreeProb_le_one {m K d : ℕ} (hK : 1 ≤ K)
    (L : Fin m → Fin d → ℂ) (hnorm : ∑ a : Fin d, (krausGram L a a).re = 1)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) (hU : ∀ j, IsUnitaryMat (U j)) :
    multiprobeAgreeProb L U ≤ 1 := by
  have hdef := multiprobe_defect_eq_nonconst_sum hK L hnorm U hU
  have hnn : 0 ≤ ∑ x ∈ Finset.univ.filter (fun x : Fin K → Fin d => ¬ IsConstTuple x),
      ∑ r : Fin m, Complex.normSq (broadcastAmp L U r x) :=
    Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
  linarith

/-- **`K = 2` Identical-Kraus Unconstrained Continuous Moduli (`U(d)/T^d`)**:
    For identical Kraus operators `L 0 a = 1 / √d`, choosing `U_1 = U` and `U_2 = conj(U)`
    achieves `P_agree^(2) = 1` identically for EVERY `U ∈ U(d)`. -/
theorem k2_identical_kraus_unitary_moduli {d : ℕ} (hd : 1 ≤ d)
    (U : Matrix (Fin d) (Fin d) ℂ) (hU : IsUnitaryMat U) :
    let L : Fin 1 → Fin d → ℂ := fun _ _ => ((Real.sqrt (d : ℝ))⁻¹ : ℝ)
    let Upair : Fin 2 → Matrix (Fin d) (Fin d) ℂ := ![U, U.map star]
    multiprobeAgreeProb L Upair = 1 := by
  intro L Upair
  have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr (by omega)
  have hinv_sq : ((Real.sqrt (d : ℝ))⁻¹) ^ 2 = ((d : ℝ))⁻¹ := by
    rw [inv_pow, Real.sq_sqrt (le_of_lt hd_pos)]
  unfold multiprobeAgreeProb broadcastAmp
  simp only [Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, Fin.prod_univ_two]
  have hterm : ∀ x : Fin d,
      Complex.normSq (∑ a : Fin d, L 0 a * (star (Upair 0 a x) * star (Upair 1 a x))) = (d : ℝ)⁻¹ := by
    intro x
    have hsum : ∑ a : Fin d, L 0 a * (star (Upair 0 a x) * star (Upair 1 a x)) =
        (((Real.sqrt (d : ℝ))⁻¹ : ℝ) : ℂ) := by
      rw [← Finset.mul_sum]
      have hcol := isUnitaryMat_col_ortho hU x x
      simp only [↓reduceIte] at hcol
      have hcol' : ∑ a : Fin d, star (Upair 0 a x) * star (Upair 1 a x) = 1 := by
        rw [← hcol]
        refine Finset.sum_congr rfl fun a _ => ?_
        simp only [Upair, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.map_apply, star_star]
      rw [hcol', mul_one]
    rw [hsum, Complex.normSq_ofReal, ← sq, hinv_sq]
  calc ∑ x : Fin d, Complex.normSq (∑ a : Fin d, L 0 a * (star (Upair 0 a x) * star (Upair 1 a x)))
      = ∑ _x : Fin d, ((d : ℝ))⁻¹ := Finset.sum_congr rfl fun x _ => hterm x
    _ = (d : ℝ) * ((d : ℝ))⁻¹ := by simp
    _ = 1 := mul_inv_cancel₀ (ne_of_gt hd_pos)

/-- **`K = 2` Identical-Kraus `S_2`-Symmetric Continuous Moduli (`O(d)/(ℤ_2)^d`)**:
    For identical Kraus operators `L 0 a = 1 / √d`, choosing `U_1 = U_2 = O` achieves
    `P_agree^(2) = 1` identically for EVERY real orthogonal matrix `O ∈ O(d)`. -/
theorem k2_identical_kraus_s2_orthogonal_moduli {d : ℕ} (hd : 1 ≤ d)
    (O : Matrix (Fin d) (Fin d) ℝ) (hO : IsOrthogonalMat O) :
    let L : Fin 1 → Fin d → ℂ := fun _ _ => ((Real.sqrt (d : ℝ))⁻¹ : ℝ)
    let Uc : Matrix (Fin d) (Fin d) ℂ := O.map Complex.ofReal
    multiprobeAgreeProb L (fun _ : Fin 2 => Uc) = 1 := by
  intro L Uc
  have hUc_star : Uc.map star = Uc := by
    ext i j; simp [Uc]
  have hUc_unit : IsUnitaryMat Uc := by
    constructor
    · ext i j
      have h := congr_fun (congr_fun hO.1 i) j
      simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] at h
      simp only [Uc, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.map_apply,
        Complex.star_def, Complex.conj_ofReal, Matrix.one_apply, ← Complex.ofReal_mul,
        ← Complex.ofReal_sum]
      by_cases hij : i = j
      · simp only [hij, ↓reduceIte] at h ⊢; rw [h]; norm_num
      · simp only [hij, ↓reduceIte] at h ⊢; rw [h]; norm_num
    · ext i j
      have h := congr_fun (congr_fun hO.2 i) j
      simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] at h
      simp only [Uc, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.map_apply,
        Complex.star_def, Complex.conj_ofReal, Matrix.one_apply, ← Complex.ofReal_mul,
        ← Complex.ofReal_sum]
      by_cases hij : i = j
      · simp only [hij, ↓reduceIte] at h ⊢; rw [h]; norm_num
      · simp only [hij, ↓reduceIte] at h ⊢; rw [h]; norm_num
  have h := k2_identical_kraus_unitary_moduli hd Uc hUc_unit
  convert h using 2
  ext j i k
  fin_cases j
  · rfl
  · exact (congr_fun (congr_fun hUc_star i) k).symm

/-- Closed-form `K = 2, d = 2` agreement probability with Gram coherence `γ` for physical PVMs `{U(θ,φ) |x⟩⟨x| U(θ,φ)†}`. -/
noncomputable def k2d2AgreeClosedForm (γ : ℂ) (θ φ : ℝ) : ℝ :=
  1 - (1 / 2 : ℝ) * (1 - (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))).re) * (Real.sin θ) ^ 2

/-- Qubit unitary rotation `U(θ, φ) = exp(i (θ/2) (sin φ σ_x - cos φ σ_y))`. -/
noncomputable def qubitRotMat (θ φ : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(Real.cos (θ / 2) : ℂ), -(Complex.exp (-(Complex.I * (φ : ℂ))) * (Real.sin (θ / 2) : ℂ));
     Complex.exp (Complex.I * (φ : ℂ)) * (Real.sin (θ / 2) : ℂ), (Real.cos (θ / 2) : ℂ)]

/-- Exact `K = 2, d = 2` Gram agreement formula `P_agree^(2)(θ, φ) = 1 - (1/2)(1 - Re(γ e^{-2iφ})) sin²(θ)`. -/
theorem k2_d2_exact_gram_agreement {m : ℕ} (L : Fin m → Fin 2 → ℂ) (γ : ℂ)
    (hG00 : krausGram L 0 0 = (1 / 2 : ℂ)) (hG11 : krausGram L 1 1 = (1 / 2 : ℂ))
    (hG01 : krausGram L 0 1 = γ / 2) (hG10 : krausGram L 1 0 = star γ / 2)
    (θ φ : ℝ) :
    multiprobeAgreeProb L (fun _ : Fin 2 => qubitRotMat θ φ) = k2d2AgreeClosedForm γ θ φ := by
  rw [multiprobeAgreeProb_eq_gram]
  simp only [Fin.sum_univ_two, Fin.prod_univ_two, hG00, hG11, hG01, hG10, qubitRotMat,
    Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_fin_one]
  set c : ℝ := Real.cos (θ / 2)
  set s : ℝ := Real.sin (θ / 2)
  set e : ℂ := Complex.exp (Complex.I * (φ : ℂ))
  set em : ℂ := Complex.exp (-(Complex.I * (φ : ℂ)))
  have he_star : star e = em := by
    simp [e, em, ← Complex.exp_conj]
  have hem_star : star em = e := by
    simp [e, em, ← Complex.exp_conj]
  have he_mul : e * em = 1 := by
    simp [e, em, ← Complex.exp_add]
  have hem_mul : em * e = 1 := by
    rw [mul_comm]; exact he_mul
  have he_sq : e * e = Complex.exp (2 * Complex.I * (φ : ℂ)) := by
    simp only [e, ← Complex.exp_add]; congr 1; ring
  have hem_sq : em * em = Complex.exp (-(2 * Complex.I * (φ : ℂ))) := by
    simp only [em, ← Complex.exp_add]; congr 1; ring
  have hc_star : star (c : ℂ) = (c : ℂ) := by simp
  have hs_star : star (s : ℂ) = (s : ℂ) := by simp
  have hsin : Real.sin θ = 2 * s * c := by
    have h2 := Real.sin_two_mul (θ / 2)
    have harg : 2 * (θ / 2) = θ := by ring
    rw [harg] at h2
    simpa [s, c] using h2
  have hpyth : c ^ 2 + s ^ 2 = 1 := by simp [c, s]
  have hcs_id : c ^ 4 + s ^ 4 = 1 - (1 / 2 : ℝ) * (Real.sin θ) ^ 2 := by
    rw [hsin]
    nlinarith [sq (c ^ 2 + s ^ 2 - 1)]
  have hcs_sq : 4 * (c ^ 2 * s ^ 2) = (Real.sin θ) ^ 2 := by
    rw [hsin]; ring
  simp only [star_mul', star_neg, hc_star, hs_star, he_star, hem_star]
  have h1 : e * (s : ℂ) * (em * (s : ℂ)) = (s : ℂ) * (s : ℂ) := by
    calc e * (s : ℂ) * (em * (s : ℂ)) = (e * em) * ((s : ℂ) * (s : ℂ)) := by ring
      _ = (s : ℂ) * (s : ℂ) := by rw [he_mul, one_mul]
  have h2 : -(em * (s : ℂ)) * -(e * (s : ℂ)) = (s : ℂ) * (s : ℂ) := by
    calc -(em * (s : ℂ)) * -(e * (s : ℂ)) = (em * e) * ((s : ℂ) * (s : ℂ)) := by ring
      _ = (s : ℂ) * (s : ℂ) := by rw [hem_mul, one_mul]
  have h3 : (c : ℂ) * (em * (s : ℂ)) * ((c : ℂ) * (em * (s : ℂ))) =
      ((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (-(2 * Complex.I * (φ : ℂ))) := by
    rw [← hem_sq]; push_cast; ring
  have h4 : e * (s : ℂ) * (c : ℂ) * (e * (s : ℂ) * (c : ℂ)) =
      ((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (2 * Complex.I * (φ : ℂ)) := by
    rw [← he_sq]; push_cast; ring
  have h5 : -(em * (s : ℂ)) * (c : ℂ) * (-(em * (s : ℂ)) * (c : ℂ)) =
      ((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (-(2 * Complex.I * (φ : ℂ))) := by
    rw [← hem_sq]; push_cast; ring
  have h6 : (c : ℂ) * -(e * (s : ℂ)) * ((c : ℂ) * -(e * (s : ℂ))) =
      ((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (2 * Complex.I * (φ : ℂ)) := by
    rw [← he_sq]; push_cast; ring
  rw [h1, h2, h3, h4, h5, h6]
  have hsum_c :
      (1 / 2 : ℂ) * ((c : ℂ) * (c : ℂ) * ((c : ℂ) * (c : ℂ))) +
      γ / 2 * (((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (-(2 * Complex.I * (φ : ℂ)))) +
      (star γ / 2 * (((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (2 * Complex.I * (φ : ℂ))) +
        (1 / 2 : ℂ) * ((s : ℂ) * (s : ℂ) * ((s : ℂ) * (s : ℂ)))) +
      ((1 / 2 : ℂ) * ((s : ℂ) * (s : ℂ) * ((s : ℂ) * (s : ℂ))) +
       γ / 2 * (((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (-(2 * Complex.I * (φ : ℂ)))) +
       (star γ / 2 * (((c ^ 2 * s ^ 2 : ℝ) : ℂ) * Complex.exp (2 * Complex.I * (φ : ℂ))) +
        (1 / 2 : ℂ) * ((c : ℂ) * (c : ℂ) * ((c : ℂ) * (c : ℂ)))))
      = ((c ^ 4 + s ^ 4 : ℝ) : ℂ) +
        ((c ^ 2 * s ^ 2 : ℝ) : ℂ) *
          (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ))) +
           star γ * Complex.exp (2 * Complex.I * (φ : ℂ))) := by
    push_cast; ring
  rw [hsum_c]
  have hconj2 : (star γ * Complex.exp (2 * Complex.I * (φ : ℂ))).re =
      (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))).re := by
    have hst : star (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))) =
        star γ * Complex.exp (2 * Complex.I * (φ : ℂ)) := by
      rw [star_mul', Complex.star_def, ← Complex.exp_conj]
      congr 1; simp [Complex.conj_ofReal, map_ofNat]
    rw [← hst]; simp
  rw [Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
    zero_mul, sub_zero, Complex.add_re, hconj2]
  unfold k2d2AgreeClosedForm
  rw [hcs_id, ← hcs_sq]; ring

/-- Exact `K = 2, d = 2` second-order Taylor coefficient `(1/2) δ''(0)` and Hessian eigenvalue `δ''(0) ≥ 1 - ‖γ‖`:
    For `δ(θ) = 1 - k2d2AgreeClosedForm γ θ φ = (1/2)(1 - Re(γ e^{-2iφ})) sin²(θ)`,
    (i) the Taylor quadratic coefficient satisfies
        `(1/2) δ''(0) = lim_{θ → 0} δ(θ)/θ² = (1/2)(1 - Re(γ e^{-2iφ})) ≥ (1 - ‖γ‖)/2`,
    (ii) the Hessian second derivative `δ''(0) = 1 - Re(γ e^{-2iφ})` is bounded below by `1 - ‖γ‖`
        for all `φ ∈ ℝ` and attains `1 - ‖γ‖` at `φ = +arg(γ)/2` (vanishing iff `‖γ‖ = 1`). -/
theorem k2_d2_hessian_eigenvalue_exact (γ : ℂ) :
    (∀ φ : ℝ,
      Tendsto (fun θ : ℝ => (1 - k2d2AgreeClosedForm γ θ φ) / θ ^ 2) (nhdsWithin 0 {0}ᶜ)
        (nhds ((1 / 2 : ℝ) * (1 - (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))).re)))) ∧
    (∀ φ : ℝ, 1 - ‖γ‖ ≤ 1 - (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))).re) ∧
    (∃ φ₀ : ℝ, 1 - (γ * Complex.exp (-(2 * Complex.I * (φ₀ : ℂ)))).re = 1 - ‖γ‖) := by
  refine ⟨?_, ?_, ?_⟩
  · intro φ
    have hsin_lim : Tendsto (fun θ : ℝ => Real.sin θ / θ) (nhdsWithin 0 {0}ᶜ) (nhds 1) := by
      have hd : HasDerivAt Real.sin (Real.cos 0) 0 := Real.hasDerivAt_sin 0
      rw [Real.cos_zero] at hd
      have hs := hasDerivAt_iff_tendsto_slope_zero.mp hd
      simpa [smul_eq_mul, div_eq_inv_mul] using hs
    have hsq : Tendsto (fun θ : ℝ => (Real.sin θ / θ) ^ 2) (nhdsWithin 0 {0}ᶜ) (nhds (1 ^ 2)) :=
      hsin_lim.pow 2
    have hmul := hsq.const_mul ((1 / 2 : ℝ) * (1 - (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))).re))
    simp only [one_pow, mul_one] at hmul
    refine hmul.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with θ hθ
    unfold k2d2AgreeClosedForm
    rw [sub_sub_cancel, div_pow]
    ring
  · intro φ
    have hre_le : (γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))).re ≤
        ‖γ * Complex.exp (-(2 * Complex.I * (φ : ℂ)))‖ := Complex.re_le_norm _
    have hnorm_exp : ‖Complex.exp (-(2 * Complex.I * (φ : ℂ)))‖ = 1 := by
      have harg : -(2 * Complex.I * (φ : ℂ)) = ((-(2 * φ) : ℝ) : ℂ) * Complex.I := by push_cast; ring
      rw [harg, Complex.norm_exp_ofReal_mul_I]
    rw [norm_mul, hnorm_exp, mul_one] at hre_le
    linarith
  · refine ⟨(Complex.arg γ) / 2, ?_⟩
    have harg_eq : -(2 * Complex.I * (((Complex.arg γ) / 2 : ℝ) : ℂ)) = -((Complex.arg γ : ℂ) * Complex.I) := by
      push_cast; ring
    rw [harg_eq]
    have hpolar := Complex.norm_mul_exp_arg_mul_I γ
    have hprod : γ * Complex.exp (-((Complex.arg γ : ℂ) * Complex.I)) = (‖γ‖ : ℂ) := by
      calc γ * Complex.exp (-((Complex.arg γ : ℂ) * Complex.I))
          = ((‖γ‖ : ℂ) * Complex.exp ((Complex.arg γ : ℂ) * Complex.I)) *
              Complex.exp (-((Complex.arg γ : ℂ) * Complex.I)) := by rw [hpolar]
        _ = (‖γ‖ : ℂ) * (Complex.exp ((Complex.arg γ : ℂ) * Complex.I) *
              Complex.exp (-((Complex.arg γ : ℂ) * Complex.I))) := by ring
        _ = (‖γ‖ : ℂ) := by rw [← Complex.exp_add]; simp
    rw [hprod, Complex.ofReal_re]

/-- **Universal `K ≥ 3` Kruskal Broadcasting Rigidity Theorem** (arbitrary finite `d ≥ 2`, `K ≥ 3`,
    and PSD Kraus Gram matrix `G` with strictly positive diagonals `G_{aa} > 0`):
    `P_agree^(K) = 1` iff there exists a SINGLE common permutation `π : Equiv.Perm (Fin d)` such that
    EVERY probe unitary `U_j` is monomial with permutation `π` (`U_j a y = 0` for `y ≠ π a`,
    `Complex.normSq (U_j a (π a)) = 1`). -/
theorem kruskal_broadcasting_rigidity_iff {m K d : ℕ} (hK : 3 ≤ K) (_hd : 2 ≤ d)
    (L : Fin m → Fin d → ℂ) (hnorm : ∑ a : Fin d, (krausGram L a a).re = 1)
    (hGpos : ∀ a : Fin d, 0 < (krausGram L a a).re)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) (hU : ∀ j, IsUnitaryMat (U j)) :
    multiprobeAgreeProb L U = 1 ↔
      ∃ π : Equiv.Perm (Fin d),
        ∀ j : Fin K, ∀ a y : Fin d,
          (y ≠ π a → U j a y = 0) ∧ Complex.normSq (U j a (π a)) = 1 := by
  have hK1 : 1 ≤ K := by omega
  constructor
  · intro hEq
    have hdef := multiprobe_defect_eq_nonconst_sum hK1 L hnorm U hU
    rw [hEq, sub_self] at hdef
    have hall_zero : ∀ x : Fin K → Fin d, ¬ IsConstTuple x → ∀ r : Fin m, broadcastAmp L U r x = 0 := by
      intro x hx r
      have hx_mem : x ∈ Finset.univ.filter (fun x : Fin K → Fin d => ¬ IsConstTuple x) := by
        simp [hx]
      have hsum0 : ∑ r' : Fin m, Complex.normSq (broadcastAmp L U r' x) = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ =>
          Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _)).mp hdef.symm x hx_mem
      have hr0 : Complex.normSq (broadcastAmp L U r x) = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => Complex.normSq_nonneg _)).mp hsum0 r (Finset.mem_univ r)
      exact Complex.normSq_eq_zero.mp hr0
    -- Key pair-vanishing lemma via unitarity inversion over the remaining K - 2 ≥ 1 indices!
    have hpair_zero : ∀ j₁ j₂ : Fin K, j₁ ≠ j₂ → ∀ b y₁ y₂ : Fin d, y₁ ≠ y₂ →
        U j₁ b y₁ * U j₂ b y₂ = 0 := by
      intro j₁ j₂ hj12 b y₁ y₂ hy12
      -- Obtain some r with L r b ≠ 0 from G_{bb} > 0
      have hGb := hGpos b
      rw [krausGram_diag_re] at hGb
      have hex_r : ∃ r : Fin m, L r b ≠ 0 := by
        by_contra hno
        push Not at hno
        have hz : ∑ r : Fin m, Complex.normSq (L r b) = 0 :=
          Finset.sum_eq_zero fun r _ => by simp [hno r]
        linarith
      obtain ⟨r, hr⟩ := hex_r
      -- Define subtype S = {j : Fin K // j ≠ j₁ ∧ j ≠ j₂} (nonempty since K ≥ 3)
      let S := {j : Fin K // j ≠ j₁ ∧ j ≠ j₂}
      have hS_ne : Nonempty S := by
        have hcard : (Finset.univ.erase j₁ |>.erase j₂).card ≥ 1 := by
          have h1 : (Finset.univ : Finset (Fin K)).card = K := Fintype.card_fin K
          have h2 : (Finset.univ.erase j₁).card = K - 1 := by
            rw [Finset.card_erase_of_mem (Finset.mem_univ j₁), h1]
          have h3 : (Finset.univ.erase j₁ |>.erase j₂).card = K - 2 := by
            rw [Finset.card_erase_of_mem (Finset.mem_erase.mpr ⟨hj12.symm, Finset.mem_univ j₂⟩), h2]
            omega
          omega
        obtain ⟨j₃, hj₃⟩ := Finset.card_pos.mp (by omega : 0 < (Finset.univ.erase j₁ |>.erase j₂).card)
        simp only [Finset.mem_erase, Finset.mem_univ, and_true] at hj₃
        exact ⟨⟨j₃, hj₃.2, hj₃.1⟩⟩
      let buildX (g : S → Fin d) : Fin K → Fin d := fun j =>
        if h1 : j = j₁ then y₁
        else if h2 : j = j₂ then y₂
        else g ⟨j, h1, h2⟩
      have hbuild_nc : ∀ g : S → Fin d, ¬ IsConstTuple (buildX g) := by
        intro g ⟨c, hc⟩
        have h1 : y₁ = c := by simpa [buildX] using hc j₁
        have h2 : y₂ = c := by simpa [buildX, hj12.symm] using hc j₂
        exact hy12 (h1.trans h2.symm)
      -- Multiply broadcastAmp L U r (buildX g) = 0 by ∏_{j ∈ S} U j b (g j) and sum over g
      have hsum_zero : ∑ g : S → Fin d,
          (∏ s : S, U s.1 b (g s)) * broadcastAmp L U r (buildX g) = 0 :=
        Finset.sum_eq_zero fun g _ => by rw [hall_zero (buildX g) (hbuild_nc g) r, mul_zero]
      -- Factor ∏_{j : Fin K} star (U j a (buildX g j)) = star (U j₁ a y₁) * star (U j₂ a y₂) * ∏_{s : S} star (U s.1 a (g s))
      have hprod_split : ∀ (a : Fin d) (g : S → Fin d),
          ∏ j : Fin K, star (U j a (buildX g j)) =
            star (U j₁ a y₁) * star (U j₂ a y₂) * ∏ s : S, star (U s.1 a (g s)) := by
        intro a g
        rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ j₁)]
        have hj2_mem : j₂ ∈ Finset.univ.erase j₁ :=
          Finset.mem_erase.mpr ⟨hj12.symm, Finset.mem_univ j₂⟩
        rw [← Finset.mul_prod_erase (Finset.univ.erase j₁) _ hj2_mem]
        have h1v : star (U j₁ a (buildX g j₁)) = star (U j₁ a y₁) := by simp [buildX]
        have h2v : star (U j₂ a (buildX g j₂)) = star (U j₂ a y₂) := by simp [buildX, hj12.symm]
        rw [h1v, h2v, ← mul_assoc]
        congr 1
        refine Finset.prod_bij (fun j hj => ⟨j, (Finset.mem_erase.mp (Finset.mem_erase.mp hj).2).1,
          (Finset.mem_erase.mp hj).1⟩) ?_ ?_ ?_ ?_
        · intro j _; exact Finset.mem_univ _
        · intro a₁ _ a₂ _ h; exact congr_arg Subtype.val h
        · intro s _
          refine ⟨s.1, ?_, by ext; rfl⟩
          exact Finset.mem_erase.mpr ⟨s.2.2, Finset.mem_erase.mpr ⟨s.2.1, Finset.mem_univ _⟩⟩
        · intro j hj
          have hne2 : j ≠ j₂ := (Finset.mem_erase.mp hj).1
          have hne1 : j ≠ j₁ := (Finset.mem_erase.mp (Finset.mem_erase.mp hj).2).1
          simp [buildX, hne1, hne2]
      have heval : ∑ g : S → Fin d,
          (∏ s : S, U s.1 b (g s)) * broadcastAmp L U r (buildX g) =
            L r b * star (U j₁ b y₁) * star (U j₂ b y₂) := by
        calc ∑ g : S → Fin d, (∏ s : S, U s.1 b (g s)) * broadcastAmp L U r (buildX g)
            = ∑ g : S → Fin d, ∑ a : Fin d,
                (L r a * star (U j₁ a y₁) * star (U j₂ a y₂)) * ∏ s : S, (star (U s.1 a (g s)) * U s.1 b (g s)) := by
              refine Finset.sum_congr rfl fun g _ => ?_
              unfold broadcastAmp
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [hprod_split a g, Finset.prod_mul_distrib]
              ring
          _ = ∑ a : Fin d, (L r a * star (U j₁ a y₁) * star (U j₂ a y₂)) *
                ∑ g : S → Fin d, ∏ s : S, (star (U s.1 a (g s)) * U s.1 b (g s)) := by
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [← Finset.mul_sum]
          _ = ∑ a : Fin d, (L r a * star (U j₁ a y₁) * star (U j₂ a y₂)) *
                ∏ s : S, ∑ y : Fin d, (star (U s.1 a y) * U s.1 b y) := by
              refine Finset.sum_congr rfl fun a _ => ?_
              congr 1
              exact (Fintype.prod_sum (fun (s : S) (y : Fin d) => star (U s.1 a y) * U s.1 b y)).symm
          _ = ∑ a : Fin d, (L r a * star (U j₁ a y₁) * star (U j₂ a y₂)) * (if a = b then (1 : ℂ) else 0) := by
              refine Finset.sum_congr rfl fun a _ => ?_
              congr 1
              have hpr : ∏ s : S, ∑ y : Fin d, (star (U s.1 a y) * U s.1 b y) =
                  ∏ _s : S, (if a = b then (1 : ℂ) else 0) :=
                Finset.prod_congr rfl fun s _ => isUnitaryMat_row_ortho (hU s.1) a b
              rw [hpr]
              by_cases hab : a = b <;> simp [hab]
          _ = L r b * star (U j₁ b y₁) * star (U j₂ b y₂) := by simp
      rw [heval] at hsum_zero
      have hmul : L r b * (star (U j₁ b y₁) * star (U j₂ b y₂)) = 0 := by linear_combination hsum_zero
      have hst : star (U j₁ b y₁) * star (U j₂ b y₂) = 0 := (mul_eq_zero.mp hmul).resolve_left hr
      rcases mul_eq_zero.mp hst with h1 | h2
      · rw [star_eq_zero.mp h1, zero_mul]
      · rw [star_eq_zero.mp h2, mul_zero]
    -- Extract the unique nonzero support column f(a) of row a of U 0, then show ALL U j share f!
    let j0 : Fin K := ⟨0, by omega⟩
    let j1 : Fin K := ⟨1, by omega⟩
    have hj01 : j0 ≠ j1 := by simp [j0, j1, Fin.ext_iff]
    have hex_col : ∀ a : Fin d, ∃ x : Fin d, U j0 a x ≠ 0 := by
      intro a
      by_contra hno
      push Not at hno
      have h1 := isUnitaryMat_row_normSq (hU j0) a
      have hz : ∑ x : Fin d, Complex.normSq (U j0 a x) = 0 :=
        Finset.sum_eq_zero fun x _ => by simp [hno x]
      linarith
    choose f hf using hex_col
    -- For every j ≠ j0, U j a y = 0 for all y ≠ f a, hence normSq (U j a (f a)) = 1
    have hother_zero : ∀ j : Fin K, j ≠ j0 → ∀ a y : Fin d, y ≠ f a → U j a y = 0 := by
      intro j hj a y hy
      have hmul := hpair_zero j0 j hj.symm a (f a) y hy.symm
      exact (mul_eq_zero.mp hmul).resolve_left (hf a)
    have hother_norm : ∀ j : Fin K, j ≠ j0 → ∀ a : Fin d, Complex.normSq (U j a (f a)) = 1 := by
      intro j hj a
      have hrow := isUnitaryMat_row_normSq (hU j) a
      rw [← hrow, Finset.sum_eq_single (f a)]
      · intro y _ hy; simp [hother_zero j hj a y hy]
      · intro h; exact absurd (Finset.mem_univ _) h
    -- Now use j1 (≠ j0) with U j1 a (f a) ≠ 0 to force U j0 a y = 0 for all y ≠ f a!
    have hj0_zero : ∀ a y : Fin d, y ≠ f a → U j0 a y = 0 := by
      intro a y hy
      have hj1_nz : U j1 a (f a) ≠ 0 := by
        intro h0
        have hn := hother_norm j1 hj01.symm a
        simp [h0] at hn
      have hmul := hpair_zero j0 j1 hj01 a y (f a) hy
      exact (mul_eq_zero.mp hmul).resolve_right hj1_nz
    have hj0_norm : ∀ a : Fin d, Complex.normSq (U j0 a (f a)) = 1 := by
      intro a
      have hrow := isUnitaryMat_row_normSq (hU j0) a
      rw [← hrow, Finset.sum_eq_single (f a)]
      · intro y _ hy; simp [hj0_zero a y hy]
      · intro h; exact absurd (Finset.mem_univ _) h
    have hall_mono : ∀ j : Fin K, ∀ a y : Fin d,
        (y ≠ f a → U j a y = 0) ∧ Complex.normSq (U j a (f a)) = 1 := by
      intro j a y
      by_cases hj : j = j0
      · subst hj; exact ⟨hj0_zero a y, hj0_norm a⟩
      · exact ⟨hother_zero j hj a y, hother_norm j hj a⟩
    -- Prove f is injective via column unitarity of U j0
    have hf_inj : Function.Injective f := by
      intro a₁ a₂ heq
      by_contra hne
      have hcol := isUnitaryMat_col_normSq (hU j0) (f a₁)
      have hge : Complex.normSq (U j0 a₁ (f a₁)) + Complex.normSq (U j0 a₂ (f a₁)) ≤
          ∑ a : Fin d, Complex.normSq (U j0 a (f a₁)) := by
        have hpair_sub : ({a₁, a₂} : Finset (Fin d)) ⊆ Finset.univ := Finset.subset_univ _
        have hle := Finset.sum_le_sum_of_subset_of_nonneg hpair_sub
          (fun a _ _ => Complex.normSq_nonneg (U j0 a (f a₁)))
        rw [Finset.sum_pair hne] at hle
        exact hle
      have h1 : Complex.normSq (U j0 a₁ (f a₁)) = 1 := hj0_norm a₁
      have h2 : Complex.normSq (U j0 a₂ (f a₁)) = 1 := by rw [heq]; exact hj0_norm a₂
      linarith
    exact ⟨Equiv.ofBijective f (Finite.injective_iff_bijective.mp hf_inj), hall_mono⟩
  · -- Converse: common permutation π implies every non-constant amplitude vanishes identically!
    rintro ⟨π, hπ⟩
    have hdef := multiprobe_defect_eq_nonconst_sum hK1 L hnorm U hU
    have hzero : ∑ x ∈ Finset.univ.filter (fun x : Fin K → Fin d => ¬ IsConstTuple x),
        ∑ r : Fin m, Complex.normSq (broadcastAmp L U r x) = 0 := by
      refine Finset.sum_eq_zero fun x hx => Finset.sum_eq_zero fun r _ => ?_
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx
      have hamp : broadcastAmp L U r x = 0 := by
        unfold broadcastAmp
        refine Finset.sum_eq_zero fun a _ => ?_
        have hex_j : ∃ j : Fin K, x j ≠ π a := by
          by_contra hall
          push Not at hall
          exact hx ⟨π a, hall⟩
        obtain ⟨j, hj⟩ := hex_j
        have hprod0 : ∏ k : Fin K, star (U k a (x k)) = 0 :=
          Finset.prod_eq_zero (Finset.mem_univ j) (by rw [(hπ j a (x j)).1 hj, star_zero])
        rw [hprod0, mul_zero]
      simp [hamp]
    linarith

/-- Single-flip outcome tuple `flip(j₀, a, b)` equal to `b` at slot `j₀` and `a` at all `j ≠ j₀`. -/
def singleFlip {K d : ℕ} (j₀ : Fin K) (a b : Fin d) : Fin K → Fin d :=
  fun j => if j = j₀ then b else a

/-- Algebraic sum evaluation for the `K ≥ 3` diagonal Hessian limit:
    ONLY single-flip tuples survive the `O(t)` derivative, killing all off-diagonal `G_{ab}` (`a ≠ b`). -/
private lemma universal_kge3_derivVal_sum_eq {m K d : ℕ} (hK : 3 ≤ K)
    (L : Fin m → Fin d → ℂ)
    (H : Fin K → Matrix (Fin d) (Fin d) ℂ) (hH_herm : ∀ j, (H j)ᴴ = H j) :
    let nonConst := Finset.univ.filter (fun x : Fin K → Fin d => ¬ IsConstTuple x)
    let derivVal (r : Fin m) (x : Fin K → Fin d) : ℂ :=
      ∑ a : Fin d, L r a *
        ∑ j₀ : Fin K, (∏ j ∈ Finset.univ.erase j₀, (1 : Matrix (Fin d) (Fin d) ℂ) a (x j)) *
          star (Complex.I * H j₀ a (x j₀))
    (∑ x ∈ nonConst, ∑ r : Fin m, Complex.normSq (derivVal r x)) =
      ∑ j : Fin K, ∑ a : Fin d, ∑ b : Fin d,
        if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j a b)
        else 0 := by
  intro nonConst derivVal
  have hpair_prod : ∀ (x : Fin K → Fin d) (a : Fin d) (j₀ : Fin K),
      (∏ j ∈ Finset.univ.erase j₀, (1 : Matrix (Fin d) (Fin d) ℂ) a (x j)) =
        if ∀ j : Fin K, j ≠ j₀ → x j = a then 1 else 0 := by
    intro x a j₀
    split_ifs with hall
    · refine Finset.prod_eq_one fun j hj => ?_
      rw [Matrix.one_apply]
      simp [(hall j (Finset.mem_erase.mp hj).1).symm]
    · push Not at hall
      obtain ⟨j, hjne, hjx⟩ := hall
      refine Finset.prod_eq_zero (Finset.mem_erase.mpr ⟨hjne, Finset.mem_univ j⟩) ?_
      rw [Matrix.one_apply]
      exact ite_eq_right_iff.mpr fun h => absurd h (Ne.symm hjx)
  have huniq : ∀ x : Fin K → Fin d, ¬ IsConstTuple x →
      ∀ (a₁ a₂ : Fin d) (j₁ j₂ : Fin K),
        (∀ j, j ≠ j₁ → x j = a₁) → (∀ j, j ≠ j₂ → x j = a₂) → a₁ = a₂ ∧ j₁ = j₂ := by
    intro x hx a₁ a₂ j₁ j₂ h₁ h₂
    by_cases hj : j₁ = j₂
    · subst hj
      have hc : (Finset.univ.erase j₁).card ≥ 1 := by
        rw [Finset.card_erase_of_mem (Finset.mem_univ j₁), Finset.card_univ, Fintype.card_fin]; omega
      obtain ⟨j₃, hj₃⟩ := Finset.card_pos.mp (by omega : 0 < (Finset.univ.erase j₁).card)
      have hj3 := (Finset.mem_erase.mp hj₃).1
      exact ⟨(h₁ j₃ hj3).symm.trans (h₂ j₃ hj3), rfl⟩
    · have hc : (Finset.univ.erase j₁ |>.erase j₂).card ≥ 1 := by
        rw [Finset.card_erase_of_mem (Finset.mem_erase.mpr ⟨Ne.symm hj, Finset.mem_univ j₂⟩),
            Finset.card_erase_of_mem (Finset.mem_univ j₁), Finset.card_univ, Fintype.card_fin]
        omega
      obtain ⟨j₃, hj₃⟩ := Finset.card_pos.mp (by omega : 0 < (Finset.univ.erase j₁ |>.erase j₂).card)
      simp only [Finset.mem_erase, Finset.mem_univ, and_true] at hj₃
      have ha : a₁ = a₂ := (h₁ j₃ hj₃.2).symm.trans (h₂ j₃ hj₃.1)
      exfalso
      apply hx
      refine ⟨a₁, fun j => ?_⟩
      by_cases hjj : j = j₁
      · rw [hjj, h₂ j₁ hj, ha]
      · exact h₁ j hjj
  have hflip_nc : ∀ (j₀ : Fin K) (a b : Fin d), a ≠ b → ¬ IsConstTuple (singleFlip j₀ a b) := by
    intro j₀ a b hab ⟨c, hc⟩
    have hc_er : (Finset.univ.erase j₀).card ≥ 1 := by
      rw [Finset.card_erase_of_mem (Finset.mem_univ j₀), Finset.card_univ, Fintype.card_fin]; omega
    obtain ⟨j₁, hj₁⟩ := Finset.card_pos.mp (by omega : 0 < (Finset.univ.erase j₀).card)
    have h1 : b = c := by simpa [singleFlip] using hc j₀
    have h2 : a = c := by simpa [singleFlip, (Finset.mem_erase.mp hj₁).1] using hc j₁
    exact hab (h2.trans h1.symm)
  have hderiv_flip : ∀ (j₀ : Fin K) (a b : Fin d), a ≠ b → ∀ r : Fin m,
      derivVal r (singleFlip j₀ a b) = L r a * star (Complex.I * H j₀ a b) := by
    intro j₀ a b hab r
    have hnc := hflip_nc j₀ a b hab
    have hfl : ∀ j : Fin K, j ≠ j₀ → singleFlip j₀ a b j = a := fun j hj => by simp [singleFlip, hj]
    dsimp only [derivVal]
    rw [Finset.sum_eq_single a]
    · congr 1
      rw [Finset.sum_eq_single j₀]
      · rw [hpair_prod]; simp [singleFlip]
      · intro j₁ _ hj₁
        rw [hpair_prod]
        by_cases hcond : ∀ j : Fin K, j ≠ j₁ → singleFlip j₀ a b j = a
        · exact absurd (huniq _ hnc a a j₀ j₁ hfl hcond).2 (Ne.symm hj₁)
        · simp [hcond]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro a' _ ha'
      have hzero_in : ∑ j₁ : Fin K,
          (∏ j ∈ Finset.univ.erase j₁, (1 : Matrix (Fin d) (Fin d) ℂ) a' (singleFlip j₀ a b j)) *
            star (Complex.I * H j₁ a' (singleFlip j₀ a b j₁)) = 0 := by
        refine Finset.sum_eq_zero fun j₁ _ => ?_
        rw [hpair_prod]
        by_cases hcond : ∀ j : Fin K, j ≠ j₁ → singleFlip j₀ a b j = a'
        · exact absurd (huniq _ hnc a a' j₀ j₁ hfl hcond).1 (Ne.symm ha')
        · simp [hcond]
      rw [hzero_in, mul_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  let flipTriples := (Finset.univ : Finset (Fin K × Fin d × Fin d)).filter (fun p => p.2.1 ≠ p.2.2)
  let flipMap : Fin K × Fin d × Fin d → (Fin K → Fin d) := fun p => singleFlip p.1 p.2.1 p.2.2
  let flipImg : Finset (Fin K → Fin d) := flipTriples.image flipMap
  have hflip_inj : ∀ p₁ ∈ flipTriples, ∀ p₂ ∈ flipTriples, flipMap p₁ = flipMap p₂ → p₁ = p₂ := by
    intro ⟨j₁, a₁, b₁⟩ hp₁ ⟨j₂, a₂, b₂⟩ hp₂ heq
    simp only [flipTriples, Finset.mem_filter, Finset.mem_univ, true_and] at hp₁ hp₂
    have hnc := hflip_nc j₁ a₁ b₁ hp₁
    have h1 : ∀ j, j ≠ j₁ → singleFlip j₁ a₁ b₁ j = a₁ := fun j hj => by simp [singleFlip, hj]
    have h2 : ∀ j, j ≠ j₂ → singleFlip j₁ a₁ b₁ j = a₂ := by
      intro j hj; change flipMap (j₁, a₁, b₁) j = a₂; rw [heq]; simp [flipMap, singleFlip, hj]
    obtain ⟨ha, hj⟩ := huniq _ hnc a₁ a₂ j₁ j₂ h1 h2
    subst ha; subst hj
    have hb : b₁ = b₂ := by
      have hv := congr_fun heq j₁
      simpa [flipMap, singleFlip] using hv
    subst hb; rfl
  have hsub : flipImg ⊆ nonConst := by
    intro x hx
    obtain ⟨⟨j₀, a, b⟩, hp, rfl⟩ := Finset.mem_image.mp hx
    simp only [flipTriples, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hflip_nc j₀ a b hp⟩
  have hzero_out : ∀ x ∈ nonConst, x ∉ flipImg →
      ∑ r : Fin m, Complex.normSq (derivVal r x) = 0 := by
    intro x hx hnot
    obtain ⟨_, hx_nc⟩ := Finset.mem_filter.mp hx
    refine Finset.sum_eq_zero fun r _ => ?_
    have hd0 : derivVal r x = 0 := by
      dsimp only [derivVal]
      refine Finset.sum_eq_zero fun a _ => ?_
      have hin0 : ∑ j₀ : Fin K,
          (∏ j ∈ Finset.univ.erase j₀, (1 : Matrix (Fin d) (Fin d) ℂ) a (x j)) *
            star (Complex.I * H j₀ a (x j₀)) = 0 := by
        refine Finset.sum_eq_zero fun j₀ _ => ?_
        rw [hpair_prod]
        by_cases hall : ∀ j : Fin K, j ≠ j₀ → x j = a
        · exfalso
          have hab : a ≠ x j₀ := by
            intro heq; apply hx_nc
            refine ⟨a, fun j => ?_⟩
            by_cases hjj : j = j₀
            · subst hjj; exact heq.symm
            · exact hall j hjj
          apply hnot
          refine Finset.mem_image.mpr ⟨⟨j₀, a, x j₀⟩, ?_, ?_⟩
          · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hab⟩
          · ext j
            by_cases hjj : j = j₀
            · subst hjj; simp [flipMap, singleFlip]
            · simp [flipMap, singleFlip, hjj, hall j hjj]
        · simp [hall]
      rw [hin0, mul_zero]
    simp [hd0]
  have hstep1 :
      (∑ x ∈ nonConst, ∑ r : Fin m, Complex.normSq (derivVal r x)) =
      ∑ p ∈ flipTriples, ∑ r : Fin m, Complex.normSq (derivVal r (flipMap p)) := by
    rw [← Finset.sum_subset hsub hzero_out]
    exact Finset.sum_image (fun p₁ hp₁ p₂ hp₂ heq => hflip_inj p₁ hp₁ p₂ hp₂ heq)
  rw [hstep1]
  have hstep2 :
      (∑ p ∈ flipTriples, ∑ r : Fin m, Complex.normSq (derivVal r (flipMap p))) =
      ∑ p ∈ flipTriples, (krausGram L p.2.1 p.2.1).re * Complex.normSq (H p.1 p.2.1 p.2.2) := by
    refine Finset.sum_congr rfl fun ⟨j₀, a, b⟩ hp => ?_
    simp only [flipTriples, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    calc ∑ r : Fin m, Complex.normSq (derivVal r (singleFlip j₀ a b))
        = ∑ r : Fin m, Complex.normSq (L r a * star (Complex.I * H j₀ a b)) :=
          Finset.sum_congr rfl fun r _ => by rw [hderiv_flip j₀ a b hp r]
      _ = ∑ r : Fin m, Complex.normSq (L r a) * Complex.normSq (H j₀ a b) :=
          Finset.sum_congr rfl fun r _ => by
            rw [Complex.normSq_mul, Complex.star_def, Complex.normSq_conj, Complex.normSq_mul,
              Complex.normSq_I, one_mul]
      _ = (∑ r : Fin m, Complex.normSq (L r a)) * Complex.normSq (H j₀ a b) := by
          rw [← Finset.sum_mul]
      _ = (krausGram L a a).re * Complex.normSq (H j₀ a b) := by rw [krausGram_diag_re]
  rw [hstep2]
  have hstep3 :
      (∑ p ∈ flipTriples, (krausGram L p.2.1 p.2.1).re * Complex.normSq (H p.1 p.2.1 p.2.2)) =
      ∑ j : Fin K, ∑ a : Fin d, ∑ b : Fin d,
        if a ≠ b then (krausGram L a a).re * Complex.normSq (H j a b) else 0 := by
    simp only [flipTriples, Finset.sum_filter]
    rw [Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun j _ => Fintype.sum_prod_type _
  rw [hstep3]
  refine Finset.sum_congr rfl fun j _ => ?_
  have hH_sym : ∀ a b : Fin d, Complex.normSq (H j b a) = Complex.normSq (H j a b) := by
    intro a b
    have hba : H j b a = star (H j a b) := by
      have hh := congr_fun (congr_fun (hH_herm j) b) a
      simpa [Matrix.conjTranspose_apply] using hh.symm
    rw [hba, Complex.star_def, Complex.normSq_conj]
  have hsplit_ab : ∀ a b : Fin d,
      (if a ≠ b then (krausGram L a a).re * Complex.normSq (H j a b) else 0) =
      (if a < b then (krausGram L a a).re * Complex.normSq (H j a b) else 0) +
      (if b < a then (krausGram L a a).re * Complex.normSq (H j a b) else 0) := by
    intro a b
    rcases lt_trichotomy a b with hlt | heq | hgt
    · simp [ne_of_lt hlt, hlt, not_lt.mpr (le_of_lt hlt)]
    · subst heq; simp
    · simp [ne_of_gt hgt, hgt, not_lt.mpr (le_of_lt hgt)]
  calc ∑ a : Fin d, ∑ b : Fin d,
          (if a ≠ b then (krausGram L a a).re * Complex.normSq (H j a b) else 0)
      = (∑ a : Fin d, ∑ b : Fin d,
          if a < b then (krausGram L a a).re * Complex.normSq (H j a b) else 0) +
        (∑ a : Fin d, ∑ b : Fin d,
          if b < a then (krausGram L a a).re * Complex.normSq (H j a b) else 0) := by
        simp_rw [hsplit_ab, Finset.sum_add_distrib]
    _ = (∑ a : Fin d, ∑ b : Fin d,
          if a < b then (krausGram L a a).re * Complex.normSq (H j a b) else 0) +
        (∑ a : Fin d, ∑ b : Fin d,
          if a < b then (krausGram L b b).re * Complex.normSq (H j a b) else 0) := by
        congr 1
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
        by_cases hab : a < b <;> simp [hab, hH_sym]
    _ = ∑ a : Fin d, ∑ b : Fin d,
          if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j a b)
          else 0 := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun a _ => ?_
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun b _ => ?_
        by_cases hab : a < b <;> simp [hab, add_mul]

private lemma hasDerivAt_finset_prod_zero {K : ℕ} (s : Finset (Fin K)) (g : Fin K → ℝ → ℂ)
    (g' : Fin K → ℂ) (hg : ∀ j ∈ s, HasDerivAt (g j) (g' j) 0) :
    HasDerivAt (fun t => ∏ j ∈ s, g j t)
      (∑ j₀ ∈ s, (∏ j ∈ s.erase j₀, g j 0) * g' j₀) 0 := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.prod_empty, Finset.sum_empty]
    exact hasDerivAt_const 0 1
  | @insert k s hks ih =>
    have hgk : HasDerivAt (g k) (g' k) 0 := hg k (Finset.mem_insert_self k s)
    have hgs : HasDerivAt (fun t => ∏ j ∈ s, g j t)
        (∑ j₀ ∈ s, (∏ j ∈ s.erase j₀, g j 0) * g' j₀) 0 :=
      ih (fun j hj => hg j (Finset.mem_insert_of_mem hj))
    have hmul := hgk.mul hgs
    have heq_fun : (fun t => ∏ j ∈ insert k s, g j t) = fun t => g k t * ∏ j ∈ s, g j t := by
      ext t; exact Finset.prod_insert hks
    rw [heq_fun]
    refine hmul.congr_deriv ?_
    rw [Finset.sum_insert hks, Finset.erase_insert hks, mul_comm (g' k)]
    congr 1
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j₀ hj₀ => ?_
    have hkj : k ≠ j₀ := fun h => hks (h ▸ hj₀)
    have hmem : k ∉ s.erase j₀ := fun h => hks (Finset.mem_of_mem_erase h)
    rw [Finset.erase_insert_of_ne hkj, Finset.prod_insert hmem]
    ring

private lemma tendsto_finset_sum_nhdsWithin {α : Type*} (s : Finset α) (F : α → ℝ → ℝ) (l : α → ℝ)
    (hF : ∀ a ∈ s, Tendsto (F a) (nhdsWithin 0 {0}ᶜ) (nhds (l a))) :
    Tendsto (fun t => ∑ a ∈ s, F a t) (nhdsWithin 0 {0}ᶜ) (nhds (∑ a ∈ s, l a)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp only [Finset.sum_empty]; exact tendsto_const_nhds
  | @insert a s has ih =>
    simp_rw [Finset.sum_insert has]
    exact (hF a (Finset.mem_insert_self a s)).add
      (ih (fun b hb => hF b (Finset.mem_insert_of_mem hb)))

/-- **Universal `K ≥ 3` Diagonal Quadratic-Form / Hessian Theorem**:
    For ANY `K ≥ 3`, finite `d`, normalized Kraus factors `L`, Hermitian generators `H_j`,
    and differentiable unitary curves `U_j(t)` with `U_j(0) = 1` and `U_j'(0) = i H_j`,
    ALL off-diagonal Gram entries `G_{ab}` (`a ≠ b`) vanish identically at second order `O(t²)`,
    yielding the exact diagonal Taylor quadratic coefficient
    `(1/2) δ''(0) = lim_{t → 0} (1 - P_agree^(K)(U(t))) / t² = ∑_j ∑_{a < b} (G_{aa} + G_{bb}) |(H_j)_{ab}|²`
    (equivalently, Hessian second derivative `δ''(0) = 2 ∑_j ∑_{a < b} (G_{aa} + G_{bb}) |(H_j)_{ab}|²`). -/
theorem universal_kge3_diagonal_hessian_limit {m K d : ℕ} (hK : 3 ≤ K)
    (L : Fin m → Fin d → ℂ) (hnorm : ∑ a : Fin d, (krausGram L a a).re = 1)
    (H : Fin K → Matrix (Fin d) (Fin d) ℂ) (hH_herm : ∀ j, (H j)ᴴ = H j)
    (U : Fin K → ℝ → Matrix (Fin d) (Fin d) ℂ)
    (hU_unit : ∀ j t, IsUnitaryMat (U j t))
    (hU0 : ∀ j, U j 0 = 1)
    (hU_deriv : ∀ j a b, HasDerivAt (fun t => U j t a b) (Complex.I * H j a b) 0) :
    Tendsto (fun t : ℝ => (1 - multiprobeAgreeProb L (fun j => U j t)) / t ^ 2)
      (nhdsWithin 0 {0}ᶜ)
      (nhds (∑ j : Fin K, ∑ a : Fin d, ∑ b : Fin d,
        if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j a b)
        else 0)) := by
  have hK1 : 1 ≤ K := by omega
  let nonConst := Finset.univ.filter (fun x : Fin K → Fin d => ¬ IsConstTuple x)
  let derivVal (r : Fin m) (x : Fin K → Fin d) : ℂ :=
    ∑ a : Fin d, L r a *
      ∑ j₀ : Fin K, (∏ j ∈ Finset.univ.erase j₀, (1 : Matrix (Fin d) (Fin d) ℂ) a (x j)) *
        star (Complex.I * H j₀ a (x j₀))
  have hamp_zero : ∀ x ∈ nonConst, ∀ r : Fin m, broadcastAmp L (fun j => U j 0) r x = 0 := by
    intro x hx r
    obtain ⟨_, hx_nc⟩ := Finset.mem_filter.mp hx
    unfold broadcastAmp
    refine Finset.sum_eq_zero fun a _ => ?_
    have hex : ∃ j : Fin K, x j ≠ a := by
      by_contra h; push Not at h; exact hx_nc ⟨a, h⟩
    obtain ⟨j, hj⟩ := hex
    have hp0 : ∏ k : Fin K, star (U k 0 a (x k)) = 0 := by
      refine Finset.prod_eq_zero (Finset.mem_univ j) ?_
      rw [hU0 j, Matrix.one_apply]
      simp only [hj.symm, ↓reduceIte, star_zero]
    rw [hp0, mul_zero]
  have hamp_deriv : ∀ r : Fin m, ∀ x : Fin K → Fin d,
      HasDerivAt (fun t => broadcastAmp L (fun j => U j t) r x) (derivVal r x) 0 := by
    intro r x
    unfold broadcastAmp
    dsimp only [derivVal]
    refine HasDerivAt.fun_sum fun a _ => ?_
    have hstar_deriv : ∀ j : Fin K,
        HasDerivAt (fun t => star (U j t a (x j))) (star (Complex.I * H j a (x j))) 0 := by
      intro j
      simpa only [Function.comp_def, ContinuousLinearEquiv.coe_coe, Complex.conjCLE_apply, Complex.star_def] using
        (Complex.conjCLE.hasFDerivAt.comp_hasDerivAt 0 (hU_deriv j a (x j)))
    refine ((hasDerivAt_finset_prod_zero Finset.univ (fun j t => star (U j t a (x j)))
      (fun j => star (Complex.I * H j a (x j))) (fun j _ => hstar_deriv j)).const_mul (L r a)).congr_deriv ?_
    congr 1
    refine Finset.sum_congr rfl fun j₀ _ => ?_
    congr 1
    refine Finset.prod_congr rfl fun j _ => ?_
    rw [hU0 j]
    by_cases h : a = x j <;> simp [Matrix.one_apply, h]
  have hterm_lim : ∀ x ∈ nonConst, ∀ r : Fin m,
      Tendsto (fun t : ℝ => Complex.normSq (broadcastAmp L (fun j => U j t) r x) / t ^ 2)
        (nhdsWithin 0 {0}ᶜ) (nhds (Complex.normSq (derivVal r x))) := by
    intro x hx r
    have hd0 := hamp_deriv r x
    have hf0 := hamp_zero x hx r
    have hslope := hasDerivAt_iff_tendsto_slope_zero.mp hd0
    have hns := (Complex.continuous_normSq.continuousAt.tendsto).comp hslope
    refine hns.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with t _
    simp only [Function.comp_apply, zero_add, hf0, sub_zero, Complex.real_smul]
    rw [Complex.normSq_mul, Complex.normSq_ofReal, ← sq, inv_pow, div_eq_inv_mul]
  have hsum_lim : Tendsto (fun t : ℝ =>
      ∑ x ∈ nonConst, ∑ r : Fin m, Complex.normSq (broadcastAmp L (fun j => U j t) r x) / t ^ 2)
      (nhdsWithin 0 {0}ᶜ) (nhds (∑ x ∈ nonConst, ∑ r : Fin m, Complex.normSq (derivVal r x))) :=
    tendsto_finset_sum_nhdsWithin nonConst _ _ fun x hx =>
      tendsto_finset_sum_nhdsWithin Finset.univ _ _ fun r _ => hterm_lim x hx r
  have hfun_eq : Tendsto (fun t : ℝ => (1 - multiprobeAgreeProb L (fun j => U j t)) / t ^ 2)
      (nhdsWithin 0 {0}ᶜ)
      (nhds (∑ x ∈ nonConst, ∑ r : Fin m, Complex.normSq (derivVal r x))) := by
    refine hsum_lim.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with t _
    rw [multiprobe_defect_eq_nonconst_sum hK1 L hnorm (fun j => U j t) (fun j => hU_unit j t)]
    simp only [nonConst, Finset.sum_div]
  rw [← universal_kge3_derivVal_sum_eq hK L H hH_herm]
  exact hfun_eq

/-- Strict positivity of the universal `K ≥ 3` diagonal Hessian quadratic form whenever
    `G_{aa} > 0` for all `a` and at least one generator `H_j` has a nonzero off-diagonal entry. -/
theorem universal_kge3_diagonal_hessian_pos {m K d : ℕ}
    (L : Fin m → Fin d → ℂ) (hGpos : ∀ a : Fin d, 0 < (krausGram L a a).re)
    (H : Fin K → Matrix (Fin d) (Fin d) ℂ)
    (hnonzero : ∃ j : Fin K, ∃ a b : Fin d, a < b ∧ H j a b ≠ 0) :
    0 < ∑ j : Fin K, ∑ a : Fin d, ∑ b : Fin d,
      if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j a b)
      else 0 := by
  obtain ⟨j₀, a₀, b₀, hab₀, hne₀⟩ := hnonzero
  have hnn : ∀ j : Fin K, ∀ a b : Fin d,
      0 ≤ if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j a b)
          else 0 := by
    intro j a b
    by_cases hab : a < b
    · simp only [hab, ↓reduceIte]
      exact mul_nonneg (by linarith [hGpos a, hGpos b]) (Complex.normSq_nonneg _)
    · simp only [hab, ↓reduceIte, le_refl]
  have hpos_term :
      0 < (if a₀ < b₀ then ((krausGram L a₀ a₀).re + (krausGram L b₀ b₀).re) * Complex.normSq (H j₀ a₀ b₀)
           else 0) := by
    simp only [hab₀, ↓reduceIte]
    exact mul_pos (by linarith [hGpos a₀, hGpos b₀]) (Complex.normSq_pos.mpr hne₀)
  have hle_b : (if a₀ < b₀ then ((krausGram L a₀ a₀).re + (krausGram L b₀ b₀).re) * Complex.normSq (H j₀ a₀ b₀)
      else 0) ≤ ∑ b : Fin d,
      if a₀ < b then ((krausGram L a₀ a₀).re + (krausGram L b b).re) * Complex.normSq (H j₀ a₀ b) else 0 :=
    Finset.single_le_sum (fun b _ => hnn j₀ a₀ b) (Finset.mem_univ b₀)
  have hle_a : (∑ b : Fin d,
      if a₀ < b then ((krausGram L a₀ a₀).re + (krausGram L b b).re) * Complex.normSq (H j₀ a₀ b) else 0) ≤
      ∑ a : Fin d, ∑ b : Fin d,
      if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j₀ a b) else 0 :=
    Finset.single_le_sum (fun a _ => Finset.sum_nonneg fun b _ => hnn j₀ a b) (Finset.mem_univ a₀)
  have hle_j : (∑ a : Fin d, ∑ b : Fin d,
      if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j₀ a b) else 0) ≤
      ∑ j : Fin K, ∑ a : Fin d, ∑ b : Fin d,
      if a < b then ((krausGram L a a).re + (krausGram L b b).re) * Complex.normSq (H j a b) else 0 :=
    Finset.single_le_sum (fun j _ => Finset.sum_nonneg fun a _ => Finset.sum_nonneg fun b _ => hnn j a b)
      (Finset.mem_univ j₀)
  linarith

/-- **Exact `d = 2, K = 3` GHZ Closed Form**:
    For identical Kraus `L 0 a = 1 / √2` and `O(2)` rotation `U(θ) = [[cos θ, -sin θ], [sin θ, cos θ]]`,
    `P_agree^(3)(θ) = cos⁶(θ) + sin⁶(θ) = 1 - (3/4) sin²(2θ)`. -/
noncomputable def o2RotMat (θ : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(Real.cos θ : ℂ), -(Real.sin θ : ℂ); (Real.sin θ : ℂ), (Real.cos θ : ℂ)]

theorem k3_d2_ghz_exact_closed_form (θ : ℝ) :
    let L : Fin 1 → Fin 2 → ℂ := fun _ _ => ((Real.sqrt 2)⁻¹ : ℝ)
    multiprobeAgreeProb L (fun _ : Fin 3 => o2RotMat θ) =
      1 - (3 / 4 : ℝ) * (Real.sin (2 * θ)) ^ 2 := by
  intro L
  unfold multiprobeAgreeProb broadcastAmp
  simp only [Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, Fin.sum_univ_two,
    Fin.prod_univ_three, o2RotMat, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_fin_one]
  set c : ℝ := Real.cos θ
  set s : ℝ := Real.sin θ
  simp only [star_neg, Complex.star_def, Complex.conj_ofReal]
  have hsq2 : ((Real.sqrt 2)⁻¹ : ℝ) ^ 2 = (1 / 2 : ℝ) := by
    rw [inv_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]; norm_num
  have h1 : (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * ((c : ℂ) * (c : ℂ) * (c : ℂ)) +
      (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * ((s : ℂ) * (s : ℂ) * (s : ℂ)) =
      (((Real.sqrt 2)⁻¹ * (c ^ 3 + s ^ 3) : ℝ) : ℂ) := by push_cast; ring
  have h2 : (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * (-(s : ℂ) * -(s : ℂ) * -(s : ℂ)) +
      (((Real.sqrt 2)⁻¹ : ℝ) : ℂ) * ((c : ℂ) * (c : ℂ) * (c : ℂ)) =
      (((Real.sqrt 2)⁻¹ * (c ^ 3 - s ^ 3) : ℝ) : ℂ) := by push_cast; ring
  rw [h1, h2, Complex.normSq_ofReal, Complex.normSq_ofReal]
  have hpyth : c ^ 2 + s ^ 2 = 1 := Real.cos_sq_add_sin_sq θ
  have hsin2 : Real.sin (2 * θ) = 2 * s * c := Real.sin_two_mul θ
  rw [hsin2]
  have hcalc : ((Real.sqrt 2)⁻¹ * (c ^ 3 + s ^ 3)) * ((Real.sqrt 2)⁻¹ * (c ^ 3 + s ^ 3)) +
      ((Real.sqrt 2)⁻¹ * (c ^ 3 - s ^ 3)) * ((Real.sqrt 2)⁻¹ * (c ^ 3 - s ^ 3)) =
      c ^ 6 + s ^ 6 := by
    have hmul : ((Real.sqrt 2)⁻¹ : ℝ) * (Real.sqrt 2)⁻¹ = 1 / 2 := by
      rw [← sq]; exact hsq2
    calc ((Real.sqrt 2)⁻¹ * (c ^ 3 + s ^ 3)) * ((Real.sqrt 2)⁻¹ * (c ^ 3 + s ^ 3)) +
          ((Real.sqrt 2)⁻¹ * (c ^ 3 - s ^ 3)) * ((Real.sqrt 2)⁻¹ * (c ^ 3 - s ^ 3))
        = ((Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹) * ((c ^ 3 + s ^ 3) ^ 2 + (c ^ 3 - s ^ 3) ^ 2) := by ring
      _ = (1 / 2) * (2 * (c ^ 6 + s ^ 6)) := by rw [hmul]; ring
      _ = c ^ 6 + s ^ 6 := by ring
  rw [hcalc]
  nlinarith [sq (c ^ 2 + s ^ 2 - 1), hpyth]

/-- General `K`-probe Stinespring all-agree probability for the input-contracted output amplitude
    tensor `V : Fin m → (Fin K → Fin d) → ℂ` and physical rank-1 probe PVMs `{U_j |x⟩⟨x| U_j†}`. -/
def stinespringAgreeProb {m K d : ℕ} (V : Fin m → (Fin K → Fin d) → ℂ)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ) : ℝ :=
  ∑ x : Fin d, ∑ r : Fin m,
    Complex.normSq (∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, star (U j (y j) x))

/-- **`G`-Equivariant `K`-Probe Moduli Invariance**:
    If `R ∈ U(d)` is a symmetry of the **input-contracted output amplitude tensor**
    `V : Fin m → (Fin K → Fin d) → ℂ` (i.e., there exists a unitary `W ∈ U(m)` on the
    environment/ancilla index such that
    `∑_y V_r(y) ∏_j star (R_{y_j, z_j}) = ∑_{r'} W_{r, r'} V_{r'}(z)`, equivalently
    `(I_E ⊗ (R†)^{⊗K}) V = (W ⊗ I^{⊗K}) V`), then rotating ALL `K` physical probe PVMs
    `{U_j |x⟩⟨x| U_j†}` by `U_j ↦ R * U_j` leaves `stinespringAgreeProb` identically invariant:
    `P_agree^(K)(R U_1, ..., R U_K) = P_agree^(K)(U_1, ..., U_K)`.

    **Scope Note**: This requires symmetry of the input-contracted output amplitude tensor `V`
    itself (e.g., a `G`-invariant input state or Hilbert–Schmidt average over a `G`-invariant
    input ensemble), NOT merely channel equivariance evaluated on a symmetry-breaking fixed
    input state. -/
theorem g_equivariant_moduli_invariance {m K d : ℕ}
    (V : Fin m → (Fin K → Fin d) → ℂ)
    (U : Fin K → Matrix (Fin d) (Fin d) ℂ)
    (R : Matrix (Fin d) (Fin d) ℂ) (W : Matrix (Fin m) (Fin m) ℂ)
    (hW : IsUnitaryMat W)
    (hequiv : ∀ r (z : Fin K → Fin d),
      ∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, star (R (y j) (z j)) = ∑ r' : Fin m, W r r' * V r' z) :
    stinespringAgreeProb V (fun j => R * U j) = stinespringAgreeProb V U := by
  unfold stinespringAgreeProb
  refine Finset.sum_congr rfl fun x _ => ?_
  have hamp : ∀ r : Fin m,
      (∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, star ((R * U j) (y j) x)) =
        ∑ r' : Fin m, W r r' * (∑ z : Fin K → Fin d, V r' z * ∏ j : Fin K, star (U j (z j) x)) := by
    intro r
    calc ∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, star ((R * U j) (y j) x)
        = ∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, ∑ k : Fin d, star (R (y j) k) * star (U j k x) := by
          refine Finset.sum_congr rfl fun y _ => ?_
          congr 1
          refine Finset.prod_congr rfl fun j _ => ?_
          simp only [Matrix.mul_apply, star_sum, star_mul']
      _ = ∑ y : Fin K → Fin d, V r y * ∑ z : Fin K → Fin d, ∏ j : Fin K, (star (R (y j) (z j)) * star (U j (z j) x)) := by
          refine Finset.sum_congr rfl fun y _ => ?_
          congr 1
          exact Fintype.prod_sum (fun j k => star (R (y j) k) * star (U j k x))
      _ = ∑ z : Fin K → Fin d, (∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, star (R (y j) (z j))) *
            ∏ j : Fin K, star (U j (z j) x) := by
          simp_rw [Finset.mul_sum]
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun z _ => ?_
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun y _ => ?_
          rw [Finset.prod_mul_distrib, ← mul_assoc]
      _ = ∑ z : Fin K → Fin d, (∑ r' : Fin m, W r r' * V r' z) * ∏ j : Fin K, star (U j (z j) x) := by
          refine Finset.sum_congr rfl fun z _ => by rw [hequiv r z]
      _ = ∑ r' : Fin m, W r r' * (∑ z : Fin K → Fin d, V r' z * ∏ j : Fin K, star (U j (z j) x)) := by
          simp_rw [Finset.sum_mul]
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun r' _ => ?_
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun z _ => by ring
  let vec : Fin m → ℂ := fun r' => ∑ z : Fin K → Fin d, V r' z * ∏ j : Fin K, star (U j (z j) x)
  have h1 : (∑ r : Fin m, Complex.normSq (∑ y : Fin K → Fin d, V r y * ∏ j : Fin K, star ((R * U j) (y j) x))) =
      (∑ r : Fin m, star (∑ r' : Fin m, W r r' * vec r') * (∑ r'' : Fin m, W r r'' * vec r'')).re := by
    rw [Complex.re_sum]
    refine Finset.sum_congr rfl fun r _ => by rw [hamp r, ← re_star_mul_self]
  rw [h1]
  have h2 : ∑ r : Fin m, star (∑ r' : Fin m, W r r' * vec r') * (∑ r'' : Fin m, W r r'' * vec r'') =
      ∑ r' : Fin m, star (vec r') * vec r' := by
    calc ∑ r : Fin m, star (∑ r' : Fin m, W r r' * vec r') * (∑ r'' : Fin m, W r r'' * vec r'')
        = ∑ r' : Fin m, ∑ r'' : Fin m, (∑ r : Fin m, star (W r r') * W r r'') * (star (vec r') * vec r'') := by
          simp_rw [star_sum, Finset.sum_mul, Finset.mul_sum, star_mul']
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun r' _ => ?_
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun r'' _ => ?_
          refine Finset.sum_congr rfl fun r _ => by ring
      _ = ∑ r' : Fin m, ∑ r'' : Fin m, (if r' = r'' then (1 : ℂ) else 0) * (star (vec r') * vec r'') := by
          refine Finset.sum_congr rfl fun r' _ => Finset.sum_congr rfl fun r'' _ => ?_
          rw [isUnitaryMat_col_ortho hW r' r'']
      _ = ∑ r' : Fin m, star (vec r') * vec r' := by
          refine Finset.sum_congr rfl fun r' _ => by simp
  rw [h2, Complex.re_sum]
  refine Finset.sum_congr rfl fun r _ => re_star_mul_self (vec r)

/-- **Micro-Shell `U(d_micro)` Refinement Invariance**:
    Mixing micro-Kraus operators `K'_{m, e'} = ∑_e W_m(e', e) K_{m, e}` by arbitrary unitaries
    `W_m ∈ U(d_micro)` inside each macro branch `m` leaves BOTH every individual macro-branch CP
    map `ℐ_m(ρ)` AND the total Layer-1 channel `∑_m ℐ_m(ρ)` strictly invariant. -/
theorem microshell_unitary_refinement_invariance {d_mac d_mic d_S : ℕ}
    (K : Fin d_mac → Fin d_mic → Matrix (Fin d_S) (Fin d_S) ℂ)
    (W : Fin d_mac → Matrix (Fin d_mic) (Fin d_mic) ℂ)
    (hW : ∀ m, IsUnitaryMat (W m))
    (ρ : Matrix (Fin d_S) (Fin d_S) ℂ) :
    let K' : Fin d_mac → Fin d_mic → Matrix (Fin d_S) (Fin d_S) ℂ :=
      fun m e' => ∑ e : Fin d_mic, W m e' e • K m e
    (∀ m : Fin d_mac,
      ∑ e' : Fin d_mic, K' m e' * ρ * (K' m e')ᴴ = ∑ e : Fin d_mic, K m e * ρ * (K m e)ᴴ) ∧
    (∑ m : Fin d_mac, ∑ e' : Fin d_mic, K' m e' * ρ * (K' m e')ᴴ =
      ∑ m : Fin d_mac, ∑ e : Fin d_mic, K m e * ρ * (K m e)ᴴ) := by
  intro K'
  have hbranch : ∀ m : Fin d_mac,
      ∑ e' : Fin d_mic, K' m e' * ρ * (K' m e')ᴴ = ∑ e : Fin d_mic, K m e * ρ * (K m e)ᴴ := by
    intro m
    calc ∑ e' : Fin d_mic, K' m e' * ρ * (K' m e')ᴴ
        = ∑ e' : Fin d_mic, ∑ e₁ : Fin d_mic, ∑ e₂ : Fin d_mic,
            (star (W m e' e₂) * W m e' e₁) • (K m e₁ * ρ * (K m e₂)ᴴ) := by
          refine Finset.sum_congr rfl fun e' _ => ?_
          simp only [K', Finset.sum_mul, Matrix.conjTranspose_sum, Matrix.mul_sum,
            Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
      _ = ∑ e₁ : Fin d_mic, ∑ e₂ : Fin d_mic,
            (∑ e' : Fin d_mic, star (W m e' e₂) * W m e' e₁) • (K m e₁ * ρ * (K m e₂)ᴴ) := by
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun e₁ _ => ?_
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun e₂ _ => ?_
          rw [Finset.sum_smul]
      _ = ∑ e₁ : Fin d_mic, ∑ e₂ : Fin d_mic,
            (if e₂ = e₁ then (1 : ℂ) else 0) • (K m e₁ * ρ * (K m e₂)ᴴ) := by
          refine Finset.sum_congr rfl fun e₁ _ => Finset.sum_congr rfl fun e₂ _ => ?_
          rw [isUnitaryMat_col_ortho (hW m) e₂ e₁]
      _ = ∑ e : Fin d_mic, K m e * ρ * (K m e)ᴴ := by
          refine Finset.sum_congr rfl fun e₁ _ => by simp
  exact ⟨hbranch, Finset.sum_congr rfl fun m _ => hbranch m⟩

/-- Explicit Kronecker product `(A ⊗ B)_{(i,k),(j,l)} = A_{i,j} B_{k,l}`. -/
def kronMat {m n : Type*} (A : Matrix m m ℂ) (B : Matrix n n ℂ) : Matrix (m × n) (m × n) ℂ :=
  fun p q => A p.1 q.1 * B p.2 q.2

/-- **Trivial Constant-POVM Zero-Defect Collapse**:
    For ANY Stinespring isometry `V : Matrix (Fin d_out × Fin d_B) (Fin d_S) ℂ` (`Vᴴ * V = 1`),
    choosing the trivial constant POVM `M_0 = I` (`M_x = 0` for `x ≠ 0`) achieves identically
    zero disagreement `1 - E_agree = 0` while collapsing state discrimination `Tr(E_0 ρ₁) - Tr(E_0 ρ₂)`
    to `0` for all trace-1 density matrices `ρ₁, ρ₂`. -/
theorem trivial_constant_povm_zero_defect {d_out d_B d_S : ℕ}
    (V : Matrix (Fin d_out × Fin d_B) (Fin d_S) ℂ)
    (hV : Vᴴ * V = 1)
    (ρ₁ ρ₂ : Matrix (Fin d_S) (Fin d_S) ℂ)
    (hρ₁ : Matrix.trace ρ₁ = 1) (hρ₂ : Matrix.trace ρ₂ = 1) :
    let E_agree : Matrix (Fin d_S) (Fin d_S) ℂ :=
      Vᴴ * kronMat (1 : Matrix (Fin d_out) (Fin d_out) ℂ) (1 : Matrix (Fin d_B) (Fin d_B) ℂ) * V
    (1 - E_agree = 0) ∧
    (Matrix.trace (E_agree * ρ₁) - Matrix.trace (E_agree * ρ₂) = 0) := by
  intro E_agree
  have hone : kronMat (1 : Matrix (Fin d_out) (Fin d_out) ℂ) (1 : Matrix (Fin d_B) (Fin d_B) ℂ) = 1 := by
    ext ⟨i, k⟩ ⟨j, l⟩
    simp only [kronMat, Matrix.one_apply, Prod.mk.injEq]
    by_cases h1 : i = j <;> by_cases h2 : k = l <;> simp [h1, h2]
  have hE : E_agree = 1 := by
    simp only [E_agree, hone, Matrix.mul_one, hV]
  rw [hE, sub_self, Matrix.one_mul, Matrix.one_mul, hρ₁, hρ₂, sub_self]
  exact ⟨rfl, rfl⟩

end OSTQD_BFSS_HOLONOMY_QRF

