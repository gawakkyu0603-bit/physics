import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

/-!
# OSTQD_MatrixQRF_RS.FiniteNGramFloor

Theorem 4 — Kinematic Finite-`N` Degree-4 Single-Matrix Gram Contraction,
Cayley–Hamilton Syzygies (`N_BH = 4 → 3 → 2 → 1 → 0`), Gram Intertwining Obstruction,
and Dynamical Pechukas Conditions (CPTP Commuting Control & Recoherence Iff Criterion):

- Exact `5 × 5` degree-4 partition Gram matrix `gramDeg4 N` computed from `S_4` Wick
  contractions on `{(4), (3,1), (2,2), (2,1,1), (1,1,1,1)}` (matching the Schur-basis
  rank sequence `rank G_k(N) = #{λ ⊢ k : ℓ(λ) ≤ N}` of Corley–Jevicki–Ramgoolam 2002);
- Exact symmetry and `N_BH = 0` degree-4 vanishing `gramDeg4 0 = 0` (kinematic single-matrix
  degree-4 collapse, distinct from dynamical evaporation and from CPTP rank-1 replacers);
- Exact Newton/Cayley–Hamilton syzygy vectors `vCH4` (`e_4 = 0`, annihilating `gramDeg4 N`
  at `N = 0, 1, 2, 3`, nonzero at `N = 4`) and `vCH3` (`e_3 e_1 = 0`, annihilating
  `gramDeg4 N` at `N = 0, 1, 2`, nonzero at `N = 3, 4`), plus exact `N = 1` 4D kernel;
- Exact non-degeneracy of `gramDeg4 4` (`(gramDeg4 4).det = 1926317998080000 > 0` via
  exact rational `L D Lᵀ` factorization);
- **Gram Contraction Intertwining Obstruction**: whenever a vector `v` satisfies
  `G₂ *ᵥ (W *ᵥ v) = 0` while `G₁ *ᵥ v ≠ 0`, `Wᴴ * G₂ * W = G₁` is strictly impossible;
- **Dynamical Pechukas Conditions**: explicit inverse-dephasing negative Choi witness
  (`pechukas_contraction_choi_negative`), commuting-evolution unitary CPTP counterexample
  (`pechukas_commuting_evolution_unitary_cptp`, proving initial contraction alone does not
  force non-CP), and the exact 2-level real-`η_t` dephasing recoherence iff criterion
  (`pechukas_dephasing_recoherence_iff_psd`: `J_{Φ_t} ≥ 0 ↔ |η_t| ≤ η_0`).
-/

open scoped Matrix BigOperators

namespace OSTQD_MatrixQRF_RS

/-- Exact `5 × 5` `U(N)` degree-4 multi-trace partition Gram matrix
`G_{μ,ν}(N) = ∑_{π ∈ S_4} N^{cycles(c_ν π c_μ π⁻¹)}` in the ordered basis
`[(4), (3,1), (2,2), (2,1,1), (1,1,1,1)]`. -/
def gramDeg4 (N : ℝ) : Matrix (Fin 5) (Fin 5) ℝ :=
  !![4 * N ^ 4 + 20 * N ^ 2, 12 * N ^ 3 + 12 * N, 16 * N ^ 3 + 8 * N, 24 * N ^ 2, 24 * N;
     12 * N ^ 3 + 12 * N, 3 * N ^ 4 + 21 * N ^ 2, 24 * N ^ 2, 12 * N ^ 3 + 12 * N, 24 * N ^ 2;
     16 * N ^ 3 + 8 * N, 24 * N ^ 2, 8 * N ^ 4 + 16 * N ^ 2, 8 * N ^ 3 + 16 * N, 24 * N ^ 2;
     24 * N ^ 2, 12 * N ^ 3 + 12 * N, 8 * N ^ 3 + 16 * N, 4 * N ^ 4 + 20 * N ^ 2, 24 * N ^ 3;
     24 * N, 24 * N ^ 2, 24 * N ^ 2, 24 * N ^ 3, 24 * N ^ 4]

/-- Degree-4 Cayley–Hamilton syzygy `24 e_4 = -6 p_4 + 8 p_3 p_1 + 3 p_2² - 6 p_2 p_1² + p_1⁴`. -/
def vCH4 : Fin 5 → ℝ := ![-6, 8, 3, -6, 1]

/-- Degree-3 × degree-1 Cayley–Hamilton syzygy `6 e_3 e_1 = 2 p_3 p_1 - 3 p_2 p_1² + p_1⁴`. -/
def vCH3 : Fin 5 → ℝ := ![0, 2, 0, -3, 1]

/-- **Theorem 4(c.1)**: `gramDeg4 N` is symmetric for every `N`, and vanishes identically
at `N = 0` (kinematic degree-4 vanishing). -/
theorem gramDeg4_transpose (N : ℝ) : (gramDeg4 N)ᵀ = gramDeg4 N := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [gramDeg4]

theorem gramDeg4_zero_eq_zero : gramDeg4 0 = 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [gramDeg4]

/-- **Theorem 4(c.2)**: The Newton syzygy `vCH4` lies in `ker(gramDeg4 N)` for
`N ∈ {0, 1, 2, 3}` while `gramDeg4 4 *ᵥ vCH4 ≠ 0`. -/
theorem gramDeg4_vCH4_vanishes_le_three {N : ℝ}
    (hN : N = 0 ∨ N = 1 ∨ N = 2 ∨ N = 3) :
    (gramDeg4 N).mulVec vCH4 = 0 := by
  rcases hN with rfl | rfl | rfl | rfl <;>
  · ext i
    fin_cases i <;> simp [gramDeg4, vCH4, Matrix.mulVec, dotProduct, Fin.sum_univ_five] <;> norm_num

theorem gramDeg4_vCH4_nonzero_at_four :
    (gramDeg4 4).mulVec vCH4 ≠ 0 := by
  intro h
  have h4 := congrFun h 4
  simp [gramDeg4, vCH4, Matrix.mulVec, dotProduct, Fin.sum_univ_five] at h4
  norm_num at h4

/-- **Theorem 4(c.3)**: The `e_3 e_1` syzygy `vCH3` lies in `ker(gramDeg4 N)` for
`N ∈ {0, 1, 2}` and is strictly outside `ker(gramDeg4 3)` (proving strict kernel growth
from `N_BH = 3` to `N_BH = 2`). -/
theorem gramDeg4_vCH3_vanishes_le_two {N : ℝ}
    (hN : N = 0 ∨ N = 1 ∨ N = 2) :
    (gramDeg4 N).mulVec vCH3 = 0 := by
  rcases hN with rfl | rfl | rfl <;>
  · ext i
    fin_cases i <;> simp [gramDeg4, vCH3, Matrix.mulVec, dotProduct, Fin.sum_univ_five] <;> norm_num

theorem gramDeg4_vCH3_nonzero_at_three :
    (gramDeg4 3).mulVec vCH3 ≠ 0 := by
  intro h
  have h4 := congrFun h 4
  simp [gramDeg4, vCH3, Matrix.mulVec, dotProduct, Fin.sum_univ_five] at h4
  norm_num at h4

/-- **Theorem 4(c.4)**: At `N = 1`, `gramDeg4 1` collapses to the exact rank-1 constant
matrix `24 · J_5` (4-dimensional kernel, single surviving state `(a₁₁†)⁴ |0⟩`). -/
theorem gramDeg4_one_eq_rank_one :
    gramDeg4 1 = Matrix.of (fun (_ _ : Fin 5) => (24 : ℝ)) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [gramDeg4] <;> norm_num

/-- **Theorem 4(c.5)**: Exact factorization of `(gramDeg4 N *ᵥ vCH4) 4 = 24 N(N-1)(N-2)(N-3)`
showing that `vCH4` is non-null for every integer `N ≥ 4` (quantized rank floor). -/
theorem gramDeg4_vCH4_last_entry (N : ℝ) :
    (gramDeg4 N).mulVec vCH4 4 = 24 * N * (N - 1) * (N - 2) * (N - 3) := by
  simp [gramDeg4, vCH4, Matrix.mulVec, dotProduct, Fin.sum_univ_five]
  ring

/-- **Theorem 4(c.6) — Exact Non-Degeneracy of `gramDeg4 4` (`det > 0`, full rank 5)**:
Witnessed via exact rational `L D Lᵀ` factorization with unit lower-triangular `L` and
strictly positive diagonal `D = diag(1344, 4260/7, 96960/71, 48240/101, 241920/67)`. -/
theorem gramDeg4_four_det_pos : 0 < (gramDeg4 4).det := by
  let L : Matrix (Fin 5) (Fin 5) ℝ :=
    !![1, 0, 0, 0, 0;
       17 / 28, 1, 0, 0, 0;
       11 / 14, -30 / 71, 1, 0, 0;
       2 / 7, 68 / 71, 77 / 202, 1, 0;
       1 / 14, 38 / 71, 33 / 101, 144 / 67, 1]
  let d : Fin 5 → ℝ := ![1344, 4260 / 7, 96960 / 71, 48240 / 101, 241920 / 67]
  have hfac : gramDeg4 4 = L * Matrix.diagonal d * Lᵀ := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [gramDeg4, L, d, Matrix.mul_apply,
        Matrix.diagonal_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_five] <;>
      norm_num
  have hLtri : L.BlockTriangular OrderDual.toDual := by
    intro i j hij
    have hlt : i < j := hij
    fin_cases i <;> fin_cases j <;> simp [L] at hlt ⊢
  have hLdet : L.det = 1 := by
    rw [Matrix.det_of_isLowerTriangular L hLtri]
    simp [L, Fin.prod_univ_five]
  have hDdet : (Matrix.diagonal d).det = 1926317998080000 := by
    rw [Matrix.det_diagonal]
    simp [d, Fin.prod_univ_five]
    norm_num
  rw [hfac, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, hLdet, hDdet]
  norm_num

/-- **Theorem 4(c.7) — Gram-Contraction Obstruction to Intertwining**:
If `G₁, G₂` are matrices on `ℂ^d` and `∃ v, G₂ *ᵥ (W *ᵥ v) = 0 ∧ G₁ *ᵥ v ≠ 0`,
then `Wᴴ * G₂ * W = G₁` is strictly impossible. -/
theorem gram_contraction_forbids_intertwining {d : ℕ}
    (G1 G2 W : Matrix (Fin d) (Fin d) ℂ) (v : Fin d → ℂ)
    (hker2 : G2.mulVec (W.mulVec v) = 0) (hnker1 : G1.mulVec v ≠ 0) :
    Wᴴ * G2 * W ≠ G1 := by
  intro hEq
  apply hnker1
  have h1 : (Wᴴ * G2 * W).mulVec v = G1.mulVec v := by rw [hEq]
  rw [← h1, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hker2, Matrix.mulVec_zero]

/-- **Theorem 4(b.0) — Inverse-Dephasing Pechukas Non-CP Witness**:
When initial contraction `Λ₀ = deph_η` (`η ∈ (0, 1)`) is followed by full recoherence
`Λ_t = id`, the full-space linear extension `Φ = Λ_t ∘ Λ₀⁻¹` amplifies off-diagonal coherence
by `1/η > 1`, yielding a strictly negative Choi quadratic form `vᵀ J_Φ v = 2(1 - 1/η) < 0` on
unnormalized `v = (1, 0, 0, -1)` (i.e., `1 - 1/η < 0` on normalized `|ψ⟩`). -/
theorem pechukas_contraction_choi_negative {η : ℝ} (hη0 : 0 < η) (hη1 : η < 1) :
    let J : Matrix (Fin 4) (Fin 4) ℝ :=
      !![1, 0, 0, 1 / η;
         0, 0, 0, 0;
         0, 0, 0, 0;
         1 / η, 0, 0, 1]
    let v : Fin 4 → ℝ := ![1, 0, 0, -1]
    dotProduct v (J.mulVec v) < 0 := by
  dsimp only
  simp [Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  have hgt : 1 < η⁻¹ := by
    rw [← one_div]
    exact (one_lt_div hη0).mpr hη1
  linarith

/-- **Theorem 4(b.1) — Commuting-Evolution Unitary CPTP Counterexample**:
Initial squeezing contraction `0 < η < 1` (`Λ₀ = deph_η`) does NOT by itself force non-CP
reduced dynamics: if subsequent evolution commutes with the encoding (`U_t V = V U_L(t)`
with `U_L = diag(z₀, z₁)`), then `Λ_t = Ad_{U_L} ∘ Λ₀`, so the Pechukas map
`Φ_t = Λ_t ∘ Λ₀⁻¹ = Ad_{U_L}` has a strictly positive-semidefinite Choi matrix
(`∀ v ∈ ℂ⁴, 0 ≤ ⟨v | J_{Ad_{U_L}} | v⟩.re`, zero negativity). -/
theorem pechukas_commuting_evolution_unitary_cptp (z0 z1 : ℂ) (v : Fin 4 → ℂ) :
    let J : Matrix (Fin 4) (Fin 4) ℂ :=
      !![z0 * star z0, 0, 0, z0 * star z1;
         0, 0, 0, 0;
         0, 0, 0, 0;
         z1 * star z0, 0, 0, z1 * star z1]
    0 ≤ (dotProduct (star v) (J.mulVec v)).re := by
  dsimp only
  set w : ℂ := star z0 * v 0 + star z1 * v 3
  have hfac : dotProduct (star v)
      ((!![z0 * star z0, 0, 0, z0 * star z1;
           0, 0, 0, 0;
           0, 0, 0, 0;
           z1 * star z0, 0, 0, z1 * star z1] : Matrix (Fin 4) (Fin 4) ℂ).mulVec v) =
      star w * w := by
    simp [w, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
    ring
  rw [hfac]
  simp only [Complex.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im]
  nlinarith [mul_self_nonneg w.re, mul_self_nonneg w.im]

/-- **Theorem 4(b.2) — Exact Recoherence Criterion for 2-Level Dephasing Pechukas Maps**:
For initial contraction `Λ₀ = deph_{η₀}` (`η₀ > 0`) and time-`t` coherence factor `η_t ∈ ℝ`
(`Λ_t = deph_{η_t}`, so `Φ_t = Λ_t ∘ Λ₀⁻¹ = deph_{η_t/η₀}`), the Choi matrix `J_{Φ_t}` is
positive semidefinite if and only if `|η_t| ≤ η₀` (equivalently, Choi negativity occurs
if and only if the post-preparation dynamics exhibits recoherence `|η_t| > η₀`). -/
theorem pechukas_dephasing_recoherence_iff_psd {η0 ηt : ℝ} (hη0 : 0 < η0) :
    let κ : ℝ := ηt / η0
    let J : Matrix (Fin 4) (Fin 4) ℝ :=
      !![1, 0, 0, κ;
         0, 0, 0, 0;
         0, 0, 0, 0;
         κ, 0, 0, 1]
    (∀ v : Fin 4 → ℝ, 0 ≤ dotProduct v (J.mulVec v)) ↔ |ηt| ≤ η0 := by
  dsimp only
  set κ : ℝ := ηt / η0
  constructor
  · intro hPSD
    have h1 := hPSD ![1, 0, 0, -1]
    have h2 := hPSD ![1, 0, 0, 1]
    simp [Matrix.mulVec, dotProduct, Fin.sum_univ_four] at h1 h2
    have hκ_hi : κ ≤ 1 := by linarith
    have hκ_lo : -1 ≤ κ := by linarith
    rw [abs_le]
    constructor
    · have : -1 * η0 ≤ κ * η0 := mul_le_mul_of_nonneg_right hκ_lo (le_of_lt hη0)
      have hmul : κ * η0 = ηt := div_mul_cancel₀ ηt (ne_of_gt hη0)
      linarith
    · have : κ * η0 ≤ 1 * η0 := mul_le_mul_of_nonneg_right hκ_hi (le_of_lt hη0)
      have hmul : κ * η0 = ηt := div_mul_cancel₀ ηt (ne_of_gt hη0)
      linarith
  · intro habs v
    have hκ_abs : |κ| ≤ 1 := by
      simp only [κ, abs_div, abs_of_pos hη0]
      exact (div_le_one hη0).mpr habs
    have hκ_sq : κ ^ 2 ≤ 1 := by
      have h1 : |κ| ^ 2 ≤ 1 ^ 2 := pow_le_pow_left₀ (abs_nonneg κ) hκ_abs 2
      simpa [sq_abs] using h1
    simp [Matrix.mulVec, dotProduct, Fin.sum_univ_four]
    have hident : v 0 * (v 0 + κ * v 3) + v 3 * (κ * v 0 + v 3) =
        (v 0 + κ * v 3) ^ 2 + (1 - κ ^ 2) * v 3 ^ 2 := by ring
    rw [hident]
    nlinarith [sq_nonneg (v 0 + κ * v 3), sq_nonneg (v 3)]

end OSTQD_MatrixQRF_RS
