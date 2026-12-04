import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Tactic

/-!
# OSTQD_TYPEIII_COMB.CovariantRieszMatrix

Formalization of the exact finite-`N` matrix-algebraic cores of Theorem 4
(`U(N)`-Covariant Operator-Valued Riesz Projection `P_BH(X)`, Exact `N = 2` `ℤ_2`
Obstruction, Exact Sylvester Anti-Commutator Constraint, Gauge-Covariant BFG Deviation,
and Faddeev–Popov Slice Commutator Identity):

1. **`N = 2` Exact `ℤ_2` Degeneracy Obstruction**:
   For ANY traceless `2 × 2` matrix `A : Matrix (Fin 2) (Fin 2) ℂ` (`Tr(A) = 0`),
   `A² = (-det A) • 1_2` is an exact scalar multiple of `1_2`! Consequently, for ANY
   `D`-tuple of traceless `2 × 2` matrices `X̃^I`, the centered radial matrix
   `R²(X) = ∑_I (X̃^I)²` is ALWAYS a scalar multiple of `1_2` (identically zero spectral gap;
   covariant radial Riesz splitting strictly requires `N ≥ 3`, i.e., `N_BH ≥ 2`!).
2. **Exact `U(N)` Covariance of Centered Radial Matrix `R²(X)`**:
   For any unitary `U` (`U * Uᴴ = 1`, `Uᴴ * U = 1`), `R²(U X Uᴴ) = U R²(X) Uᴴ`.
3. **Exact Sylvester Anti-Commutator Constraint** (for ANY `N`, ANY `D`, and ANY
   complementary projections `P_BH + P_P = 1`, `P_BH² = P_BH`, `P_P² = P_P`,
   `P_BH P_P = 0` commuting with `R² = ∑_I (X̃^I)²`):
   Setting `X_BH^I = P_BH X̃^I P_BH`, `X_P^I = P_P X̃^I P_P`, `W^I = P_BH X̃^I P_P`,
   `P_BH R² P_P = 0` enforces identically:
     `∑_I (X_BH^I W^I + W^I X_P^I) = 0`.
4. **Exact BFG Deviation Identity**:
   The off-diagonal BFG operator `B_Riesz = ∑_I (X_BH^I W^I - W^I X_P^I)` obeys identically
     `B_Riesz = 2 • ∑_I X_BH^I W^I = -(2 • ∑_I W^I X_P^I)`.
5. **Exact Faddeev–Popov Commutator Identity for the Riesz Slice**:
   Whenever `P_BH R² P_P = 0` (`P_BH + P_P = 1`, `P_BH² = P_BH`, `P_P² = P_P`),
   the infinitesimal gauge variation `δ_Λ R² = i (Λ R² - R² Λ)` projected onto the
   off-diagonal block satisfies identically:
     `P_BH (i • (Λ R² - R² Λ)) P_P = i • (Λ_BP R²_P - R²_BH Λ_BP)`,
   where `Λ_BP = P_BH Λ P_P`, `R²_BH = P_BH R² P_BH`, `R²_P = P_P R² P_P`.
6. **Antipodal Finite-Potential Counterexample** (`N = 3, D = 2`):
   For `X̃^1 = diag(1 + t, -1, -t)`, `X̃^2 = 0` (`0 < t < 1/2`), directly proves tracelessness
   (`x_1 + x_2 + x_3 = 0`), positive radial gaps (`0 < x_1^2 - x_2^2`, `0 < x_1^2 - x_3^2`),
   exact potential identity `ΔV_geom(t) = (2+t)^{-2} + (1+2t)^{-2}`, and strict upper bound
   `< 5/4` (with `d_2 = 2t + t^2 < d_3 = 1 + 2t` and `det_ℝ M_FP = (d_2 d_3)^2 → 0` as
   immediate algebraic context).
7. **Exact Non-Negative Decomposition of the Born–Huang Numerator** (`N ≥ 3`):
   `N_k = r_sum + v_P + v_k + (2(N-2)/N) c ≥ 0`, vanishing iff all four terms vanish.
8. **Per-Level Born–Huang Lower Bound and Weighted-Sum Identity**:
   `N_k / d_k^2 ≤ ∑_j N_j / d_j^2` and `Δ^2 ∑_j N_j / d_j^2 = ∑_j N_j (Δ / d_j)^2`
   with weights `0 ≤ (Δ / d_j)^2 ≤ 1`.
9. **Localized Antipodal `Δ^{-1}` Divergence Counterexample** (`N = 3, D = 2`):
   For `X̃^1 = diag(1, -1, 0)`, `X̃^2 = diag(t, 0, -t)` (`0 < t < 1`), `d_2 = Δ = t^2`,
   `N_2 = t^2 → 0`, yet `ΔV_geom = 1 + t^{-2} = 1 + Δ^{-1} → ∞` while `Δ^2 ΔV_geom = t^4 + t^2 → 0`.
10. **Multi-Level Different-Rate Collision Counterexample** (`N = 4, D = 2`):
   For diagonal traceless `(1+t^2, 0), (-1, 0), (-t^2/2, 1-t), (-t^2/2, -1+t)` (`0 < t < 1/2`),
   `0 < d_2 = 2t^2 + t^4 < d_{3,4} = 2t + t^2 + (3/4)t^4`, `N_2 / d_2^2 = (2 + t^2)^{-2}`,
   `N_{3,4} = (1 + t^2/2)^2 + (1 - t)^2 > 1`, `ΔV_geom ≥ 1 / (4 t^2)`, yet `d_2^2 ΔV_geom < 5 t^2`.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_TYPEIII_COMB

/-- Centered radial matrix `R²(X̃) = ∑_{I : Fin D} (X̃ I)²`. -/
def radialMatrix {D N : ℕ} (Xt : Fin D → Matrix (Fin N) (Fin N) ℂ) :
    Matrix (Fin N) (Fin N) ℂ :=
  ∑ I : Fin D, Xt I * Xt I

/-- Exact `2 × 2` traceless square identity: if `Tr(A) = 0`, then `A² = (A 0 0 ^ 2 + A 0 1 * A 1 0) • 1_2`. -/
theorem traceless_two_by_two_sq_scalar (A : Matrix (Fin 2) (Fin 2) ℂ)
    (htr : A.trace = 0) :
    A * A = (A 0 0 * A 0 0 + A 0 1 * A 1 0) • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  have h11 : A 1 1 = -A 0 0 := by
    have h0 : A 0 0 + A 1 1 = 0 := by
      simpa [Matrix.trace, Fin.sum_univ_two] using htr
    linear_combination h0
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two, h11] <;> ring

/-- **`N = 2` Exact `ℤ_2` Degeneracy Obstruction**:
    For ANY `D` traceless `2 × 2` matrices `X̃^I`, the radial matrix `R²(X̃) = ∑_I (X̃^I)²` is
    an exact scalar multiple of `1_2` (identically zero Riesz spectral gap). -/
theorem radialMatrix_two_by_two_scalar {D : ℕ}
    (Xt : Fin D → Matrix (Fin 2) (Fin 2) ℂ)
    (htr : ∀ I : Fin D, (Xt I).trace = 0) :
    ∃ c : ℂ, radialMatrix Xt = c • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  refine ⟨∑ I : Fin D, (Xt I 0 0 * Xt I 0 0 + Xt I 0 1 * Xt I 1 0), ?_⟩
  unfold radialMatrix
  rw [Finset.sum_smul]
  refine Finset.sum_congr rfl fun I _ => ?_
  exact traceless_two_by_two_sq_scalar (Xt I) (htr I)

/-- Exact `U(N)` covariance of the radial matrix: `R²(U X̃ Uᴴ) = U R²(X̃) Uᴴ`. -/
theorem radialMatrix_unitary_covariant {D N : ℕ}
    (Xt : Fin D → Matrix (Fin N) (Fin N) ℂ)
    (U : Matrix (Fin N) (Fin N) ℂ)
    (hU : Uᴴ * U = 1) :
    radialMatrix (fun I => U * Xt I * Uᴴ) = U * radialMatrix Xt * Uᴴ := by
  unfold radialMatrix
  rw [Matrix.mul_sum, Matrix.sum_mul]
  refine Finset.sum_congr rfl fun I _ => ?_
  calc (U * Xt I * Uᴴ) * (U * Xt I * Uᴴ)
      = U * Xt I * (Uᴴ * U) * Xt I * Uᴴ := by simp [Matrix.mul_assoc]
    _ = U * (Xt I * Xt I) * Uᴴ := by rw [hU]; simp [Matrix.mul_assoc]

/-- Block expansion of `P_BH * (A * A) * P_P` using `P_BH + P_P = 1` and idempotence:
    `P_BH A² P_P = (P_BH A P_BH)(P_BH A P_P) + (P_BH A P_P)(P_P A P_P)`. -/
theorem offdiag_sq_block_expansion {N : ℕ}
    (P_BH P_P A : Matrix (Fin N) (Fin N) ℂ)
    (hsum : P_BH + P_P = 1)
    (hB2 : P_BH * P_BH = P_BH)
    (hP2 : P_P * P_P = P_P) :
    P_BH * (A * A) * P_P =
      (P_BH * A * P_BH) * (P_BH * A * P_P) + (P_BH * A * P_P) * (P_P * A * P_P) := by
  have h1 : P_BH * (A * A) * P_P = P_BH * A * (P_BH + P_P) * A * P_P := by
    rw [hsum]; simp [Matrix.mul_assoc]
  rw [h1]
  have h2 : P_BH * A * (P_BH + P_P) * A * P_P =
      P_BH * A * P_BH * A * P_P + P_BH * A * P_P * A * P_P := by
    simp [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc]
  rw [h2]
  have h3 : (P_BH * A * P_BH) * (P_BH * A * P_P) = P_BH * A * P_BH * A * P_P := by
    calc (P_BH * A * P_BH) * (P_BH * A * P_P)
        = P_BH * A * (P_BH * P_BH) * A * P_P := by simp [Matrix.mul_assoc]
      _ = P_BH * A * P_BH * A * P_P := by rw [hB2]
  have h4 : (P_BH * A * P_P) * (P_P * A * P_P) = P_BH * A * P_P * A * P_P := by
    calc (P_BH * A * P_P) * (P_P * A * P_P)
        = P_BH * A * (P_P * P_P) * A * P_P := by simp [Matrix.mul_assoc]
      _ = P_BH * A * P_P * A * P_P := by rw [hP2]
  rw [h3, h4]

/-- **Exact Sylvester Anti-Commutator Identity** (Theorem 4(b)):
    Whenever `P_BH R² P_P = 0` (automatic for any Riesz spectral projection of `R²`),
    the projected blocks `X_BH^I = P_BH X̃^I P_BH`, `X_P^I = P_P X̃^I P_P`, `W^I = P_BH X̃^I P_P`
    satisfy identically `∑_I (X_BH^I W^I + W^I X_P^I) = 0`. -/
theorem riesz_sylvester_anticommutator {D N : ℕ}
    (Xt : Fin D → Matrix (Fin N) (Fin N) ℂ)
    (P_BH P_P : Matrix (Fin N) (Fin N) ℂ)
    (hsum : P_BH + P_P = 1)
    (hB2 : P_BH * P_BH = P_BH)
    (hP2 : P_P * P_P = P_P)
    (hdiag : P_BH * radialMatrix Xt * P_P = 0) :
    ∑ I : Fin D, ((P_BH * Xt I * P_BH) * (P_BH * Xt I * P_P) +
                  (P_BH * Xt I * P_P) * (P_P * Xt I * P_P)) = 0 := by
  have hexp : ∑ I : Fin D, ((P_BH * Xt I * P_BH) * (P_BH * Xt I * P_P) +
                            (P_BH * Xt I * P_P) * (P_P * Xt I * P_P)) =
      P_BH * radialMatrix Xt * P_P := by
    unfold radialMatrix
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun I _ => ?_
    exact (offdiag_sq_block_expansion P_BH P_P (Xt I) hsum hB2 hP2).symm
  rw [hexp, hdiag]

/-- **Exact BFG Deviation Identity** (Theorem 4(b)):
    Under `∑_I (X_BH^I W^I + W^I X_P^I) = 0`, the BFG off-diagonal operator equals
    `2 • ∑_I X_BH^I W^I` and `-(2 • ∑_I W^I X_P^I)` identically. -/
theorem riesz_bfg_deviation_exact {D N : ℕ}
    (X_BH X_P W : Fin D → Matrix (Fin N) (Fin N) ℂ)
    (hsylv : ∑ I : Fin D, (X_BH I * W I + W I * X_P I) = 0) :
    (∑ I : Fin D, (X_BH I * W I - W I * X_P I)) = (2 : ℂ) • (∑ I : Fin D, X_BH I * W I) ∧
    (∑ I : Fin D, (X_BH I * W I - W I * X_P I)) = -((2 : ℂ) • (∑ I : Fin D, W I * X_P I)) := by
  have hsplit : (∑ I : Fin D, X_BH I * W I) + (∑ I : Fin D, W I * X_P I) = 0 := by
    rw [← Finset.sum_add_distrib]
    exact hsylv
  have hsub : (∑ I : Fin D, (X_BH I * W I - W I * X_P I)) =
      (∑ I : Fin D, X_BH I * W I) - (∑ I : Fin D, W I * X_P I) :=
    Finset.sum_sub_distrib _ _
  have hneg : ∑ I : Fin D, W I * X_P I = -(∑ I : Fin D, X_BH I * W I) :=
    eq_neg_of_add_eq_zero_right hsplit
  have hneg' : ∑ I : Fin D, X_BH I * W I = -(∑ I : Fin D, W I * X_P I) :=
    eq_neg_of_add_eq_zero_left hsplit
  constructor
  · rw [hsub, hneg, sub_neg_eq_add, two_smul]
  · rw [hsub, hneg', two_smul]
    abel

/-- **Exact Faddeev–Popov Fixed-Projector Slice Commutator Identity** (Theorem 4(c)):
    For any fixed complementary projections `P_BH + P_P = 1`, `P_BH² = P_BH`, `P_P² = P_P`
    on the radial-block gauge slice `P_BH R² P_P = 0`, the gauge variation `i [Λ, R²]`
    projects onto the exact Sylvester difference `i (Λ_BP R²_P - R²_BH Λ_BP)`. -/
theorem riesz_faddeev_popov_commutator {N : ℕ}
    (R2 P_BH P_P Lam : Matrix (Fin N) (Fin N) ℂ)
    (hsum : P_BH + P_P = 1)
    (hB2 : P_BH * P_BH = P_BH)
    (hP2 : P_P * P_P = P_P)
    (hBP : P_BH * R2 * P_P = 0) :
    P_BH * (Complex.I • (Lam * R2 - R2 * Lam)) * P_P =
      Complex.I • ((P_BH * Lam * P_P) * (P_P * R2 * P_P) -
                   (P_BH * R2 * P_BH) * (P_BH * Lam * P_P)) := by
  have h1 : P_BH * (Lam * R2) * P_P = (P_BH * Lam * P_P) * (P_P * R2 * P_P) := by
    have hsplit : P_BH * (Lam * R2) * P_P = P_BH * Lam * (P_BH + P_P) * R2 * P_P := by
      rw [hsum]; simp [Matrix.mul_assoc]
    rw [hsplit]
    have hexp : P_BH * Lam * (P_BH + P_P) * R2 * P_P =
        P_BH * Lam * (P_BH * R2 * P_P) + (P_BH * Lam * P_P) * (P_P * R2 * P_P) := by
      calc P_BH * Lam * (P_BH + P_P) * R2 * P_P
          = P_BH * Lam * P_BH * R2 * P_P + P_BH * Lam * P_P * R2 * P_P := by
            simp [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc]
        _ = P_BH * Lam * (P_BH * R2 * P_P) + P_BH * Lam * (P_P * P_P) * R2 * P_P := by
            rw [hP2]; simp [Matrix.mul_assoc]
        _ = P_BH * Lam * (P_BH * R2 * P_P) + (P_BH * Lam * P_P) * (P_P * R2 * P_P) := by
            simp [Matrix.mul_assoc]
    rw [hexp, hBP, mul_zero, zero_add]
  have h2 : P_BH * (R2 * Lam) * P_P = (P_BH * R2 * P_BH) * (P_BH * Lam * P_P) := by
    have hsplit : P_BH * (R2 * Lam) * P_P = P_BH * R2 * (P_BH + P_P) * Lam * P_P := by
      rw [hsum]; simp [Matrix.mul_assoc]
    rw [hsplit]
    have hexp : P_BH * R2 * (P_BH + P_P) * Lam * P_P =
        (P_BH * R2 * P_BH) * (P_BH * Lam * P_P) + (P_BH * R2 * P_P) * Lam * P_P := by
      calc P_BH * R2 * (P_BH + P_P) * Lam * P_P
          = P_BH * R2 * P_BH * Lam * P_P + P_BH * R2 * P_P * Lam * P_P := by
            simp [Matrix.mul_add, Matrix.add_mul, Matrix.mul_assoc]
        _ = P_BH * R2 * (P_BH * P_BH) * Lam * P_P + (P_BH * R2 * P_P) * Lam * P_P := by
            rw [hB2]
        _ = (P_BH * R2 * P_BH) * (P_BH * Lam * P_P) + (P_BH * R2 * P_P) * Lam * P_P := by
            simp [Matrix.mul_assoc]
    rw [hexp, hBP, zero_mul, zero_mul, add_zero]
  calc P_BH * (Complex.I • (Lam * R2 - R2 * Lam)) * P_P
      = Complex.I • (P_BH * (Lam * R2) * P_P - P_BH * (R2 * Lam) * P_P) := by
        simp [Matrix.mul_sub, Matrix.sub_mul]
    _ = Complex.I • ((P_BH * Lam * P_P) * (P_P * R2 * P_P) -
                     (P_BH * R2 * P_BH) * (P_BH * Lam * P_P)) := by
        rw [h1, h2]

/-- **Antipodal Finite-Potential Counterexample** (Theorem 4(c), `N = 3, D = 2`):
    For the centered configuration `X̃^1 = diag(1 + t, -1, -t)`, `X̃^2 = 0` (`0 < t < 1/2`),
    this theorem directly proves tracelessness (`x_1 + x_2 + x_3 = 0`), positivity of both
    radial gaps (`x_1^2 - x_2^2 = 2t + t^2 > 0` and `x_1^2 - x_3^2 = 1 + 2t > 0`), the exact
    algebraic potential identity `ΔV_geom(t) = (2+t)^{-2} + (1+2t)^{-2}`, and the uniform
    bound `< 5/4` (leaving `d_2 < d_3` and real Faddeev–Popov Jacobian
    `det_ℝ M_FP = (d_2 d_3)^2 = ((2t + t^2)(1 + 2t))^2 → 0` as immediate algebraic context). -/
theorem born_huang_antipodal_counterexample {t : ℝ} (ht0 : 0 < t) (ht1 : t < 1 / 2) :
    let x1 : ℝ := 1 + t
    let x2 : ℝ := -1
    let x3 : ℝ := -t
    x1 + x2 + x3 = 0 ∧
    0 < x1 ^ 2 - x2 ^ 2 ∧
    0 < x1 ^ 2 - x3 ^ 2 ∧
    (x1 + x2) ^ 2 / (x1 ^ 2 - x2 ^ 2) ^ 2 + (x1 + x3) ^ 2 / (x1 ^ 2 - x3 ^ 2) ^ 2 =
      1 / (2 + t) ^ 2 + 1 / (1 + 2 * t) ^ 2 ∧
    1 / (2 + t) ^ 2 + 1 / (1 + 2 * t) ^ 2 < 5 / 4 := by
  dsimp only
  have hd1 : (1 + t) ^ 2 - (-1 : ℝ) ^ 2 = t * (2 + t) := by ring
  have hd2 : (1 + t) ^ 2 - (-t) ^ 2 = 1 + 2 * t := by ring
  have h2t_pos : (0 : ℝ) < 2 + t := by linarith
  have h12t_pos : (0 : ℝ) < 1 + 2 * t := by linarith
  have h1 : (1 + t) + (-1 : ℝ) + (-t) = 0 := by ring
  have h2 : (0 : ℝ) < (1 + t) ^ 2 - (-1 : ℝ) ^ 2 := by rw [hd1]; nlinarith
  have h3 : (0 : ℝ) < (1 + t) ^ 2 - (-t) ^ 2 := by rw [hd2]; linarith
  have h4 : (1 + t + (-1 : ℝ)) ^ 2 / ((1 + t) ^ 2 - (-1 : ℝ) ^ 2) ^ 2 +
      (1 + t + (-t)) ^ 2 / ((1 + t) ^ 2 - (-t) ^ 2) ^ 2 =
      1 / (2 + t) ^ 2 + 1 / (1 + 2 * t) ^ 2 := by
    rw [hd1, hd2]
    have htne : t ≠ 0 := ne_of_gt ht0
    have h2ne : (2 + t) ≠ 0 := ne_of_gt h2t_pos
    have h12ne : (1 + 2 * t) ≠ 0 := ne_of_gt h12t_pos
    field_simp
    ring
  have h5 : 1 / (2 + t) ^ 2 + 1 / (1 + 2 * t) ^ 2 < 5 / 4 := by
    have ha : 1 / (2 + t) ^ 2 < 1 / 4 := by
      rw [div_lt_div_iff₀ (sq_pos_of_pos h2t_pos) (by norm_num)]
      nlinarith
    have hb : 1 / (1 + 2 * t) ^ 2 < 1 := by
      rw [div_lt_one (sq_pos_of_pos h12t_pos)]
      nlinarith
    linarith
  exact ⟨h1, h2, h3, h4, h5⟩

/-- **Exact Non-Negative Decomposition of the Born–Huang Numerator** (`N ≥ 3`, Theorem 4(c)):
    Writing the traceless `su(N)` numerator as
    `N_k = r_sum + (v_P + c) + (v_k + c) - (4 / N) * c` where `r_sum = ‖r_P + r_k‖² ≥ 0`,
    `v_P, v_k ≥ 0` are orthogonal coordinate variances (`m ∉ {P, k}`), and
    `c = ∑_I |⟨v_k | X̃^I | v_P⟩|² ≥ 0`, we have for all `N ≥ 3` that
    `N_k = r_sum + v_P + v_k + (2 * (N - 2) / N) * c ≥ 0`, and `N_k = 0` iff all four
    non-negative terms vanish simultaneously (antipodal + commuting localized collision). -/
theorem born_huang_numerator_nonneg_decomp {N : ℕ} (hN : 3 ≤ N)
    {r_sum v_P v_k c : ℝ} (hr : 0 ≤ r_sum) (hvP : 0 ≤ v_P) (hvk : 0 ≤ v_k) (hc : 0 ≤ c) :
    let Nk : ℝ := r_sum + (v_P + c) + (v_k + c) - (4 / (N : ℝ)) * c
    Nk = r_sum + v_P + v_k + (2 * ((N : ℝ) - 2) / (N : ℝ)) * c ∧
    0 ≤ Nk ∧
    (Nk = 0 ↔ r_sum = 0 ∧ v_P = 0 ∧ v_k = 0 ∧ c = 0) := by
  dsimp only
  have hN_pos : (0 : ℝ) < (N : ℝ) := by exact_mod_cast (show 0 < N by omega)
  have hN_ge3 : (3 : ℝ) ≤ (N : ℝ) := by exact_mod_cast hN
  have hN_ne : (N : ℝ) ≠ 0 := ne_of_gt hN_pos
  have hcoef_pos : (0 : ℝ) < 2 * ((N : ℝ) - 2) / (N : ℝ) := by
    apply div_pos <;> linarith
  have hid : r_sum + (v_P + c) + (v_k + c) - 4 / (N : ℝ) * c =
      r_sum + v_P + v_k + 2 * ((N : ℝ) - 2) / (N : ℝ) * c := by
    field_simp
    ring
  rw [hid]
  refine ⟨rfl, by nlinarith, ?_⟩
  constructor
  · intro hzero
    have hc0 : c = 0 := by
      by_contra hne
      have hc_pos : 0 < c := lt_of_le_of_ne hc (Ne.symm hne)
      nlinarith
    have hr0 : r_sum = 0 := by nlinarith
    have hvP0 : v_P = 0 := by nlinarith
    have hvk0 : v_k = 0 := by nlinarith
    exact ⟨hr0, hvP0, hvk0, hc0⟩
  · rintro ⟨rfl, rfl, rfl, rfl⟩
    ring

/-- **Per-Level Born–Huang Lower Bound and Exact Minimum-Gap Weighted-Sum Identity** (Theorem 4(c)):
    For any finite collection of non-negative Born–Huang numerators `num j ≥ 0` and strictly positive
    radial gaps `gap j > 0`, every level obeys the exact per-level lower bound
    `num k / (gap k)^2 ≤ ∑_j num j / (gap j)^2`, and for any `0 ≤ Δ ≤ gap j` the minimum-gap
    weighted product satisfies `Δ^2 * ∑_j num j / (gap j)^2 = ∑_j num j * (Δ / gap j)^2`
    with bounded weights `0 ≤ (Δ / gap j)^2 ≤ 1`. -/
theorem born_huang_weighted_sum_identity {m : ℕ}
    (num gap : Fin m → ℝ)
    (hnum : ∀ j, 0 ≤ num j)
    (hgap : ∀ j, 0 < gap j)
    (Δ : ℝ) (hΔ : 0 ≤ Δ) (hΔ_le : ∀ j, Δ ≤ gap j) :
    (∀ k : Fin m, num k / (gap k) ^ 2 ≤ ∑ j : Fin m, num j / (gap j) ^ 2) ∧
    Δ ^ 2 * (∑ j : Fin m, num j / (gap j) ^ 2) =
      ∑ j : Fin m, num j * (Δ / gap j) ^ 2 ∧
    (∀ j : Fin m, 0 ≤ (Δ / gap j) ^ 2 ∧ (Δ / gap j) ^ 2 ≤ 1) := by
  refine ⟨?_, ?_, ?_⟩
  · intro k
    exact Finset.single_le_sum
      (fun j _ => div_nonneg (hnum j) (sq_nonneg (gap j)))
      (Finset.mem_univ k)
  · rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [div_pow]
    ring
  · intro j
    have h0 : 0 ≤ Δ / gap j := div_nonneg hΔ (le_of_lt (hgap j))
    have h1 : Δ / gap j ≤ 1 := (div_le_one (hgap j)).2 (hΔ_le j)
    exact ⟨sq_nonneg _, by nlinarith⟩

/-- **Localized Antipodal `Δ^{-1}` Divergence Counterexample** (Theorem 4(c), `N = 3, D = 2`):
    For `X̃^1 = diag(1, -1, 0)`, `X̃^2 = diag(t, 0, -t)` (`0 < t < 1`), the colliding eigenstates
    `e_1, e_2` are localized for all `t` and approach an antipodal limit `(1,0), (-1,0)` with
    `N_2 = t^2 → 0`, yet `d_2 = Δ = t^2`, `ΔV_geom = 1 + t^{-2} = 1 + Δ^{-1} → ∞` while
    `Δ^2 ΔV_geom = t^4 + t^2 → 0`. -/
theorem born_huang_antipodal_inv_gap_divergence {t : ℝ} (ht0 : 0 < t) (ht1 : t < 1) :
    let x1 : ℝ := 1; let x2 : ℝ := -1; let x3 : ℝ := 0
    let y1 : ℝ := t; let y2 : ℝ := 0;  let y3 : ℝ := -t
    let lam1 : ℝ := x1 ^ 2 + y1 ^ 2
    let lam2 : ℝ := x2 ^ 2 + y2 ^ 2
    let lam3 : ℝ := x3 ^ 2 + y3 ^ 2
    let d2 : ℝ := lam1 - lam2
    let d3 : ℝ := lam1 - lam3
    let Δ : ℝ := min d2 d3
    let N2 : ℝ := (x1 + x2) ^ 2 + (y1 + y2) ^ 2
    let N3 : ℝ := (x1 + x3) ^ 2 + (y1 + y3) ^ 2
    let V : ℝ := N2 / d2 ^ 2 + N3 / d3 ^ 2
    x1 + x2 + x3 = 0 ∧
    y1 + y2 + y3 = 0 ∧
    d2 = t ^ 2 ∧
    d3 = 1 ∧
    Δ = t ^ 2 ∧
    0 < Δ ∧
    N2 = t ^ 2 ∧
    N3 = 1 ∧
    V = 1 + 1 / t ^ 2 ∧
    V = 1 + 1 / Δ ∧
    Δ ^ 2 * V = t ^ 4 + t ^ 2 := by
  dsimp only
  have hd2 : (1 : ℝ) ^ 2 + t ^ 2 - ((-1 : ℝ) ^ 2 + (0 : ℝ) ^ 2) = t ^ 2 := by ring
  have hd3 : (1 : ℝ) ^ 2 + t ^ 2 - ((0 : ℝ) ^ 2 + (-t) ^ 2) = 1 := by ring
  have ht2_pos : (0 : ℝ) < t ^ 2 := sq_pos_of_pos ht0
  have ht2_le1 : t ^ 2 ≤ 1 := by nlinarith
  have hΔ : min ((1 : ℝ) ^ 2 + t ^ 2 - ((-1 : ℝ) ^ 2 + (0 : ℝ) ^ 2))
      ((1 : ℝ) ^ 2 + t ^ 2 - ((0 : ℝ) ^ 2 + (-t) ^ 2)) = t ^ 2 := by
    rw [hd2, hd3, min_eq_left ht2_le1]
  have hN2 : ((1 : ℝ) + (-1 : ℝ)) ^ 2 + (t + (0 : ℝ)) ^ 2 = t ^ 2 := by ring
  have hN3 : ((1 : ℝ) + (0 : ℝ)) ^ 2 + (t + (-t)) ^ 2 = 1 := by ring
  have htne : t ≠ 0 := ne_of_gt ht0
  have hV : (((1 : ℝ) + (-1 : ℝ)) ^ 2 + (t + (0 : ℝ)) ^ 2) /
        ((1 : ℝ) ^ 2 + t ^ 2 - ((-1 : ℝ) ^ 2 + (0 : ℝ) ^ 2)) ^ 2 +
      (((1 : ℝ) + (0 : ℝ)) ^ 2 + (t + (-t)) ^ 2) /
        ((1 : ℝ) ^ 2 + t ^ 2 - ((0 : ℝ) ^ 2 + (-t) ^ 2)) ^ 2 = 1 + 1 / t ^ 2 := by
    rw [hN2, hN3, hd2, hd3]
    field_simp
    ring
  refine ⟨by ring, by ring, hd2, hd3, hΔ, ?_, hN2, hN3, hV, ?_, ?_⟩
  · rw [hΔ]; exact ht2_pos
  · rw [hV, hΔ]
  · rw [hΔ, hV]
    field_simp

/-- **Multi-Level Different-Rate Collision Counterexample** (Theorem 4(c), `N = 4, D = 2`):
    For diagonal traceless positions `(1 + t^2, 0)`, `(-1, 0)`, `(-t^2/2, 1 - t)`,
    `(-t^2/2, -(1 - t))` (`0 < t < 1/2`), `d_2 = Δ = 2t^2 + t^4 < d_{3,4} = 2t + t^2 + (3/4)t^4`,
    `N_2 / d_2^2 = (2 + t^2)^{-2}` stays bounded while `N_{3,4} = (1 + t^2/2)^2 + (1 - t)^2 > 1`
    drives `ΔV_geom ≥ 1 / (4 t^2) → ∞`, yet `Δ^2 ΔV_geom < 5 t^2 → 0` despite strictly positive
    numerators on the slower-colliding levels `k = 3, 4`. -/
theorem born_huang_multilevel_rate_mismatch {t : ℝ} (ht0 : 0 < t) (ht1 : t < 1 / 2) :
    let x1 : ℝ := 1 + t ^ 2
    let x2 : ℝ := -1
    let x3 : ℝ := -(t ^ 2) / 2
    let x4 : ℝ := -(t ^ 2) / 2
    let y1 : ℝ := 0
    let y2 : ℝ := 0
    let y3 : ℝ := 1 - t
    let y4 : ℝ := -(1 - t)
    let d2 : ℝ := (x1 ^ 2 + y1 ^ 2) - (x2 ^ 2 + y2 ^ 2)
    let d3 : ℝ := (x1 ^ 2 + y1 ^ 2) - (x3 ^ 2 + y3 ^ 2)
    let d4 : ℝ := (x1 ^ 2 + y1 ^ 2) - (x4 ^ 2 + y4 ^ 2)
    let N2 : ℝ := (x1 + x2) ^ 2 + (y1 + y2) ^ 2
    let N3 : ℝ := (x1 + x3) ^ 2 + (y1 + y3) ^ 2
    let N4 : ℝ := (x1 + x4) ^ 2 + (y1 + y4) ^ 2
    x1 + x2 + x3 + x4 = 0 ∧
    y1 + y2 + y3 + y4 = 0 ∧
    d2 = 2 * t ^ 2 + t ^ 4 ∧
    d3 = 2 * t + t ^ 2 + (3 / 4) * t ^ 4 ∧
    d4 = d3 ∧
    0 < d2 ∧
    d2 < d3 ∧
    N2 / d2 ^ 2 = 1 / (2 + t ^ 2) ^ 2 ∧
    N3 = (1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2 ∧
    N4 = N3 ∧
    1 < N3 ∧
    1 / (4 * t ^ 2) ≤ N2 / d2 ^ 2 + N3 / d3 ^ 2 + N4 / d4 ^ 2 ∧
    d2 ^ 2 * (N2 / d2 ^ 2 + N3 / d3 ^ 2 + N4 / d4 ^ 2) < 5 * t ^ 2 := by
  intro x1 x2 x3 x4 y1 y2 y3 y4 d2 d3 d4 N2 N3 N4
  have hxsum : x1 + x2 + x3 + x4 = 0 := by simp only [x1, x2, x3, x4]; ring
  have hysum : y1 + y2 + y3 + y4 = 0 := by simp only [y1, y2, y3, y4]; ring
  have hd2 : d2 = 2 * t ^ 2 + t ^ 4 := by simp only [d2, x1, x2, y1, y2]; ring
  have hd3 : d3 = 2 * t + t ^ 2 + (3 / 4) * t ^ 4 := by simp only [d3, x1, x3, y1, y3]; ring
  have hd4 : d4 = d3 := by simp only [d4, d3, x3, x4, y3, y4]; ring
  have hN2 : N2 = t ^ 4 := by simp only [N2, x1, x2, y1, y2]; ring
  have hN3 : N3 = (1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2 := by simp only [N3, x1, x3, y1, y3]; ring
  have hN4 : N4 = N3 := by simp only [N4, N3, x3, x4, y1, y3, y4]; ring
  have hcore :
      0 < 2 * t ^ 2 + t ^ 4 ∧
      2 * t ^ 2 + t ^ 4 < 2 * t + t ^ 2 + (3 / 4) * t ^ 4 ∧
      t ^ 4 / (2 * t ^ 2 + t ^ 4) ^ 2 = 1 / (2 + t ^ 2) ^ 2 ∧
      (1 : ℝ) < (1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2 ∧
      1 / (4 * t ^ 2) ≤
        t ^ 4 / (2 * t ^ 2 + t ^ 4) ^ 2 +
        ((1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2) / (2 * t + t ^ 2 + (3 / 4) * t ^ 4) ^ 2 +
        ((1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2) / (2 * t + t ^ 2 + (3 / 4) * t ^ 4) ^ 2 ∧
      (2 * t ^ 2 + t ^ 4) ^ 2 *
        (t ^ 4 / (2 * t ^ 2 + t ^ 4) ^ 2 +
         ((1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2) / (2 * t + t ^ 2 + (3 / 4) * t ^ 4) ^ 2 +
         ((1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2) / (2 * t + t ^ 2 + (3 / 4) * t ^ 4) ^ 2) <
        5 * t ^ 2 := by
    set a : ℝ := 2 * t ^ 2 + t ^ 4 with ha_def
    set b : ℝ := 2 * t + t ^ 2 + (3 / 4) * t ^ 4 with hb_def
    set q : ℝ := (1 + t ^ 2 / 2) ^ 2 + (1 - t) ^ 2 with hq_def
    have ht2_pos : (0 : ℝ) < t ^ 2 := sq_pos_of_pos ht0
    have ht2_lt : t ^ 2 < 1 / 4 := by nlinarith only [ht0, ht1]
    have ht3_lt : t ^ 3 < 1 / 8 := by nlinarith only [ht0, ht1, ht2_lt]
    have ht4_pos : (0 : ℝ) < t ^ 4 := by nlinarith only [ht2_pos]
    have ha_pos : 0 < a := by rw [ha_def]; nlinarith only [ht2_pos, ht4_pos]
    have ha_lt_b : a < b := by
      have hdiff : b - a = t * (2 - t - (1 / 4) * t ^ 3) := by rw [ha_def, hb_def]; ring
      nlinarith only [hdiff, ht0, ht1, ht3_lt]
    have hb_pos : 0 < b := lt_trans ha_pos ha_lt_b
    have hterm2 : t ^ 4 / a ^ 2 = 1 / (2 + t ^ 2) ^ 2 := by
      have htne : t ≠ 0 := ne_of_gt ht0
      have h2ne : (2 + t ^ 2) ≠ 0 := by nlinarith only [ht2_pos]
      have hfact : a = t ^ 2 * (2 + t ^ 2) := by rw [ha_def]; ring
      rw [hfact]
      field_simp
    have hq_gt_54 : (5 / 4 : ℝ) < q := by
      have ha1 : (1 : ℝ) < (1 + t ^ 2 / 2) ^ 2 := by nlinarith only [ht2_pos]
      have hb1 : (1 / 4 : ℝ) < (1 - t) ^ 2 := by nlinarith only [ht0, ht1]
      rw [hq_def]; linarith only [ha1, hb1]
    have hq_gt_1 : (1 : ℝ) < q := by linarith only [hq_gt_54]
    have hq_lt_2 : q < 2 := by
      have hdiff : (2 : ℝ) - q = t * (2 - 2 * t - (1 / 4) * t ^ 3) := by rw [hq_def]; ring
      nlinarith only [hdiff, ht0, ht1, ht3_lt]
    have hV_lb : 1 / (4 * t ^ 2) ≤ t ^ 4 / a ^ 2 + q / b ^ 2 + q / b ^ 2 := by
      have hb_lt_3t : b < 3 * t := by
        have hdiff : 3 * t - b = t * (1 - t - (3 / 4) * t ^ 3) := by rw [hb_def]; ring
        nlinarith only [hdiff, ht0, ht1, ht3_lt]
      have hb_sq_lt : b ^ 2 < 9 * t ^ 2 := by nlinarith only [hb_pos, hb_lt_3t, ht0]
      have h34_lb : 1 / (4 * t ^ 2) ≤ 2 * q / b ^ 2 := by
        rw [div_le_div_iff₀ (by nlinarith only [ht2_pos]) (sq_pos_of_pos hb_pos)]
        nlinarith only [hq_gt_54, hb_sq_lt, ht2_pos]
      have hterm2_nn : 0 ≤ t ^ 4 / a ^ 2 := div_nonneg (le_of_lt ht4_pos) (sq_nonneg a)
      have hsum_eq : t ^ 4 / a ^ 2 + q / b ^ 2 + q / b ^ 2 = t ^ 4 / a ^ 2 + 2 * q / b ^ 2 := by
        ring
      rw [hsum_eq]
      linarith only [hterm2_nn, h34_lb]
    have hV_ub : a ^ 2 * (t ^ 4 / a ^ 2 + q / b ^ 2 + q / b ^ 2) < 5 * t ^ 2 := by
      have ha_ne : a ≠ 0 := ne_of_gt ha_pos
      have hb_ne : b ≠ 0 := ne_of_gt hb_pos
      have hprod : a ^ 2 * (t ^ 4 / a ^ 2 + q / b ^ 2 + q / b ^ 2) =
          t ^ 4 + 2 * q * (a / b) ^ 2 := by
        field_simp
        ring
      have ha_lt_tb : a < t * b := by
        have hdiff : t * b - a = t ^ 3 * (1 - t + (3 / 4) * t ^ 2) := by
          rw [ha_def, hb_def]; ring
        have ht3_pos : (0 : ℝ) < t ^ 3 := by nlinarith only [ht0, ht2_pos]
        nlinarith only [hdiff, ht0, ht1, ht2_pos, ht3_pos]
      have hrat_lt : a / b < t := (div_lt_iff₀ hb_pos).2 ha_lt_tb
      have hrat_pos : 0 < a / b := div_pos ha_pos hb_pos
      have hrat_sq_lt : (a / b) ^ 2 < t ^ 2 := by nlinarith only [hrat_pos, hrat_lt]
      have ht4_lt : t ^ 4 < t ^ 2 := by nlinarith only [ht2_pos, ht2_lt]
      rw [hprod]
      nlinarith only [ht4_lt, hq_lt_2, hq_gt_1, hrat_sq_lt, ht2_pos]
    exact ⟨ha_pos, ha_lt_b, hterm2, hq_gt_1, hV_lb, hV_ub⟩
  rcases hcore with ⟨hc1, hc2, hc3, hc4, hc5, hc6⟩
  refine ⟨hxsum, hysum, hd2, hd3, hd4, ?_, ?_, ?_, hN3, hN4, ?_, ?_, ?_⟩
  · rw [hd2]; exact hc1
  · rw [hd2, hd3]; exact hc2
  · rw [hN2, hd2]; exact hc3
  · rw [hN3]; exact hc4
  · rw [hN2, hd2, hN4, hd4, hN3, hd3]; exact hc5
  · rw [hN2, hd2, hN4, hd4, hN3, hd3]; exact hc6

end OSTQD_TYPEIII_COMB
