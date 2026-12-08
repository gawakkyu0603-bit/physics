import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.Complex.LogDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Complex
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_BGIND_IKKT_COSMO.MultiOverlapIntertwinerAndConnesComb

Machine-checked algebraic and spectral cores for frame-free multi-overlap Gauss-singlet
intertwiner obstructions, finite-dimensional Connes Radon-Nikodym modular cocycles, and the
tight two-step Schwinger-Keldysh comb stationarity-violation rate:

1. **Three-Overlap Gauss-Singlet Pairwise Center Collapse**:
   Whenever three slot representations `J_A, J_B, J_C` commute across distinct slots and satisfy
   the Gauss singlet constraint `(J_A^a + J_B^a + J_C^a) v = 0`, the pairwise quadratic Casimir
   collapses identically onto `C_2(C)`, and for any reversal-symmetric tensor `d_{abc} = d_{cba}`
   the pairwise cubic Casimir collapses identically onto `-C_3(C)`. Consequently, on any
   irreducible 3-slot representation, both pairwise Casimirs act as pure scalars and are strictly
   blind to any multi-dimensional intertwiner subspace (`dim ≥ 2`).
2. **Finite-Dimensional Connes Radon-Nikodym Cocycle**:
   For arbitrary faithful positive-definite finite-dimensional density matrices
   `ω_A = U_A diag(p_A) U_Aᴴ` and `ω_B = U_B diag(p_B) U_Bᴴ` on `M = Mat_n(ℂ)`, the Connes
   cocycle `u_s = [Dω_A : Dω_B]_s = ω_A^{is} ω_B^{-is}` (whose GNS lift is
   `u_s ⊗ 1 = Δ_{ω_A|ω_B}^{is} Δ_{ω_B}^{-is}`) is unitary, satisfies the exact 1-cocycle law
   `u_{s+t} = u_s σ_s^{ω_B}(u_t)` and flow intertwining `σ_s^{ω_A}(X) = u_s σ_s^{ω_B}(X) u_sᴴ`,
   and is a one-parameter group homomorphism (`∀ s t, u_{s+t} = u_s u_t`) if and only if
   `[ω_A, ω_B] = 0` (equivalently `[Δ_{ω_A}, Δ_{ω_B}] = 0` for faithful finite-dimensional states).
3. **Log-Commutator Stationarity Criterion and Tight `4 √2` Comb Rate Core**:
   Exact equivalence `[ω_B, log ω_A] = 0 ↔ [ω_B, ω_A] = 0`, exact Hermitian trace-norm /
   operator-norm duality attainment `Tr(M S_M) = ∑ |λ_i|` with `S_M` certified in the admissible
   supremum class, and exact rank-2 orthogonal eigenbasis certification of the two-step sequential
   comb derivative matrix `H_{ab} = +i g dt r (c_a - c_b)` with nonzero eigenvalues
   `± 4 √2 g dt r` and half-trace-norm `4 √2 g dt |r|`.
-/

open scoped BigOperators Matrix
open Complex Matrix

namespace OSTQD_BGIND_IKKT_COSMO

/-! ### Part 1: Three-Overlap Gauss-Singlet Pairwise Center Collapse -/

/-- Under the three-overlap Gauss singlet constraint `(J_A^a + J_B^a + J_C^a) v = 0` with
    slot-wise commutativity, the pairwise quadratic Casimir `C_2(A + B)` collapses identically
    onto `C_2(C)`, and for any reversal-symmetric tensor `d_{abc} = d_{cba}`, the pairwise
    cubic Casimir `C_3(A + B)` collapses identically onto `-C_3(C)`. -/
theorem gauss_singlet_pairwise_casimir_collapse
    {V : Type*} [AddCommGroup V] [Module ℂ V] {d : ℕ}
    (JA JB JC : Fin d → V →ₗ[ℂ] V)
    (dSym : Fin d → Fin d → Fin d → ℂ)
    (hdSym : ∀ a b c : Fin d, dSym a b c = dSym c b a)
    (v : V)
    (hGauss : ∀ a : Fin d, (JA a + JB a + JC a) v = 0)
    (hCommAC : ∀ a b : Fin d, JA a ∘ₗ JC b = JC b ∘ₗ JA a)
    (hCommBC : ∀ a b : Fin d, JB a ∘ₗ JC b = JC b ∘ₗ JB a) :
    (∑ a : Fin d, ((JA a + JB a) ∘ₗ (JA a + JB a)) v = ∑ a : Fin d, (JC a ∘ₗ JC a) v) ∧
    (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        dSym a b c • ((JA a + JB a) ∘ₗ (JA b + JB b) ∘ₗ (JA c + JB c)) v =
      -(∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        dSym a b c • (JC a ∘ₗ JC b ∘ₗ JC c) v)) := by
  have hstep : ∀ a : Fin d, (JA a + JB a) v = -(JC a v) := by
    intro a
    have h0 := hGauss a
    simp only [LinearMap.add_apply] at h0 ⊢
    exact eq_neg_of_add_eq_zero_left h0
  have hcommAB_C : ∀ a b : Fin d, ∀ w : V, (JA a + JB a) (JC b w) = JC b ((JA a + JB a) w) := by
    intro a b w
    have hA : JA a (JC b w) = JC b (JA a w) := LinearMap.congr_fun (hCommAC a b) w
    have hB : JB a (JC b w) = JC b (JB a w) := LinearMap.congr_fun (hCommBC a b) w
    simp only [LinearMap.add_apply, map_add, hA, hB]
  have h2 : ∀ a b : Fin d, ((JA a + JB a) ∘ₗ (JA b + JB b)) v = (JC b ∘ₗ JC a) v := by
    intro a b
    simp only [LinearMap.comp_apply, hstep b, map_neg, hcommAB_C a b v, hstep a, neg_neg]
  have h3 : ∀ a b c : Fin d,
      ((JA a + JB a) ∘ₗ (JA b + JB b) ∘ₗ (JA c + JB c)) v = -((JC c ∘ₗ JC b ∘ₗ JC a) v) := by
    intro a b c
    calc
      ((JA a + JB a) ∘ₗ (JA b + JB b) ∘ₗ (JA c + JB c)) v
          = (JA a + JB a) (((JA b + JB b) ∘ₗ (JA c + JB c)) v) := rfl
      _ = (JA a + JB a) (JC c (JC b v)) := by rw [h2 b c]; rfl
      _ = JC c ((JA a + JB a) (JC b v)) := hcommAB_C a c (JC b v)
      _ = JC c (JC b ((JA a + JB a) v)) := by rw [hcommAB_C a b v]
      _ = JC c (JC b (-(JC a v))) := by rw [hstep a]
      _ = -((JC c ∘ₗ JC b ∘ₗ JC a) v) := by simp [LinearMap.comp_apply]
  constructor
  · refine Finset.sum_congr rfl fun a _ => h2 a a
  · have hswap :
        ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v =
        ∑ c : Fin d, ∑ b : Fin d, ∑ a : Fin d, dSym c b a • (JC c ∘ₗ JC b ∘ₗ JC a) v := by
      calc
        ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v
            = ∑ a : Fin d, ∑ c : Fin d, ∑ b : Fin d, dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v := by
                refine Finset.sum_congr rfl fun a _ => Finset.sum_comm
        _ = ∑ c : Fin d, ∑ a : Fin d, ∑ b : Fin d, dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v :=
                Finset.sum_comm
        _ = ∑ c : Fin d, ∑ b : Fin d, ∑ a : Fin d, dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v := by
                refine Finset.sum_congr rfl fun c _ => Finset.sum_comm
        _ = ∑ c : Fin d, ∑ b : Fin d, ∑ a : Fin d, dSym c b a • (JC c ∘ₗ JC b ∘ₗ JC a) v := by
                refine Finset.sum_congr rfl fun c _ =>
                  Finset.sum_congr rfl fun b _ =>
                    Finset.sum_congr rfl fun a _ => by rw [hdSym a b c]
    calc
      ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
          dSym a b c • ((JA a + JB a) ∘ₗ (JA b + JB b) ∘ₗ (JA c + JB c)) v
          = ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
              -(dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v) := by
                refine Finset.sum_congr rfl fun a _ =>
                  Finset.sum_congr rfl fun b _ =>
                    Finset.sum_congr rfl fun c _ => by rw [h3 a b c, smul_neg]
      _ = -(∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
              dSym a b c • (JC c ∘ₗ JC b ∘ₗ JC a) v) := by
                simp only [Finset.sum_neg_distrib]
      _ = -(∑ c : Fin d, ∑ b : Fin d, ∑ a : Fin d,
              dSym c b a • (JC c ∘ₗ JC b ∘ₗ JC a) v) := by rw [hswap]

/-- Scalar blindness corollary: if the single-slot Casimirs `C_2(C)` and `C_3(C)` act as scalars
    `c2 • id` and `c3 • id` on the representation, then `C_2(A + B)` and `C_3(A + B)` act as pure
    scalars `c2 • id` and `-c3 • id` on the entire Gauss-singlet intertwiner subspace. -/
theorem gauss_singlet_pairwise_casimir_blind_to_intertwiner
    {V : Type*} [AddCommGroup V] [Module ℂ V] {d : ℕ}
    (JA JB JC : Fin d → V →ₗ[ℂ] V)
    (dSym : Fin d → Fin d → Fin d → ℂ)
    (hdSym : ∀ a b c : Fin d, dSym a b c = dSym c b a)
    (c2 c3 : ℂ)
    (hIrrep2 : ∀ w : V, ∑ a : Fin d, (JC a ∘ₗ JC a) w = c2 • w)
    (hIrrep3 : ∀ w : V,
      ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        dSym a b c • (JC a ∘ₗ JC b ∘ₗ JC c) w = c3 • w)
    (hCommAC : ∀ a b : Fin d, JA a ∘ₗ JC b = JC b ∘ₗ JA a)
    (hCommBC : ∀ a b : Fin d, JB a ∘ₗ JC b = JC b ∘ₗ JB a)
    (v : V) (hGauss : ∀ a : Fin d, (JA a + JB a + JC a) v = 0) :
    (∑ a : Fin d, ((JA a + JB a) ∘ₗ (JA a + JB a)) v = c2 • v) ∧
    (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        dSym a b c • ((JA a + JB a) ∘ₗ (JA b + JB b) ∘ₗ (JA c + JB c)) v = (-c3) • v) := by
  have hcol := gauss_singlet_pairwise_casimir_collapse JA JB JC dSym hdSym v hGauss hCommAC hCommBC
  constructor
  · rw [hcol.1, hIrrep2 v]
  · rw [hcol.2, hIrrep3 v, neg_smul]

/-! ### Part 2: Finite-Dimensional Connes Radon-Nikodym Modular Cocycle -/

/-- Spectral power `U diag(p^z) Uᴴ` of a positive diagonalizable matrix with positive spectrum `p`
    and unitary diagonalizing matrix `U`, defined via `Complex.exp (z * Real.log (p i))`. -/
noncomputable def spectralMatPow {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ) (p : Fin n → ℝ)
    (z : ℂ) : Matrix (Fin n) (Fin n) ℂ :=
  U * Matrix.diagonal (fun i => Complex.exp (z * (Real.log (p i) : ℂ))) * Uᴴ

/-- Spectral logarithm `U diag(log p) Uᴴ` of a positive diagonalizable matrix. -/
noncomputable def spectralMatLog {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ) (p : Fin n → ℝ) :
    Matrix (Fin n) (Fin n) ℂ :=
  U * Matrix.diagonal (fun i => (Real.log (p i) : ℂ)) * Uᴴ

/-- Modular automorphism group `σ_s^{ω}(X) = ω^{is} X ω^{-is}` generated by density matrix
    `ω = U diag(p) Uᴴ` on `Mat_n(ℂ)`. -/
noncomputable def modularFlow {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ) (p : Fin n → ℝ)
    (s : ℝ) (X : Matrix (Fin n) (Fin n) ℂ) : Matrix (Fin n) (Fin n) ℂ :=
  spectralMatPow U p (Complex.I * (s : ℂ)) * X * spectralMatPow U p (-(Complex.I * (s : ℂ)))

/-- Finite-dimensional Connes Radon-Nikodym cocycle `u_s = [Dω_A : Dω_B]_s = ω_A^{is} ω_B^{-is}`
    on `Mat_n(ℂ)` (whose GNS lift is `u_s ⊗ 1 = Δ_{ω_A|ω_B}^{is} Δ_{ω_B}^{-is}`). -/
noncomputable def connesCocycle {n : ℕ}
    (UA UB : Matrix (Fin n) (Fin n) ℂ) (pA pB : Fin n → ℝ) (s : ℝ) :
    Matrix (Fin n) (Fin n) ℂ :=
  spectralMatPow UA pA (Complex.I * (s : ℂ)) * spectralMatPow UB pB (-(Complex.I * (s : ℂ)))

private lemma spectralMatPow_add {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ)
    (hU : Uᴴ * U = 1) (p : Fin n → ℝ) (z1 z2 : ℂ) :
    spectralMatPow U p z1 * spectralMatPow U p z2 = spectralMatPow U p (z1 + z2) := by
  unfold spectralMatPow
  have hmul :
      (U * Matrix.diagonal (fun i => Complex.exp (z1 * (Real.log (p i) : ℂ))) * Uᴴ) *
      (U * Matrix.diagonal (fun i => Complex.exp (z2 * (Real.log (p i) : ℂ))) * Uᴴ) =
      U * (Matrix.diagonal (fun i => Complex.exp (z1 * (Real.log (p i) : ℂ))) *
           ((Uᴴ * U) * Matrix.diagonal (fun i => Complex.exp (z2 * (Real.log (p i) : ℂ))))) * Uᴴ := by
    simp only [Matrix.mul_assoc]
  rw [hmul, hU, Matrix.one_mul, Matrix.diagonal_mul_diagonal]
  have hdiag :
      Matrix.diagonal (fun i : Fin n =>
        Complex.exp (z1 * (Real.log (p i) : ℂ)) * Complex.exp (z2 * (Real.log (p i) : ℂ))) =
      Matrix.diagonal (fun i : Fin n =>
        Complex.exp ((z1 + z2) * (Real.log (p i) : ℂ))) := by
    congr 1
    funext i
    rw [← Complex.exp_add, ← add_mul]
  rw [hdiag]

private lemma spectralMatPow_zero {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ)
    (hU : U * Uᴴ = 1) (p : Fin n → ℝ) :
    spectralMatPow U p 0 = 1 := by
  unfold spectralMatPow
  have hdiag : Matrix.diagonal (fun i : Fin n => Complex.exp ((0 : ℂ) * (Real.log (p i) : ℂ))) = 1 := by
    simp [Matrix.diagonal_one]
  rw [hdiag, Matrix.mul_one, hU]

private lemma spectralMatPow_one {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ)
    (p : Fin n → ℝ) (hp : ∀ i, 0 < p i) :
    spectralMatPow U p 1 = U * Matrix.diagonal (fun i => (p i : ℂ)) * Uᴴ := by
  unfold spectralMatPow
  have hdiag :
      Matrix.diagonal (fun i : Fin n => Complex.exp ((1 : ℂ) * (Real.log (p i) : ℂ))) =
      Matrix.diagonal (fun i : Fin n => (p i : ℂ)) := by
    congr 1
    funext i
    rw [one_mul, ← Complex.ofReal_exp, Real.exp_log (hp i)]
  rw [hdiag]

private lemma spectralMatPow_imag_conjTranspose {n : ℕ} (U : Matrix (Fin n) (Fin n) ℂ)
    (p : Fin n → ℝ) (s : ℝ) :
    (spectralMatPow U p (Complex.I * (s : ℂ)))ᴴ = spectralMatPow U p (-(Complex.I * (s : ℂ))) := by
  unfold spectralMatPow
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
      Matrix.diagonal_conjTranspose, Matrix.mul_assoc]
  have hdiag :
      Matrix.diagonal (star fun i : Fin n => Complex.exp (Complex.I * (s : ℂ) * (Real.log (p i) : ℂ))) =
      Matrix.diagonal (fun i : Fin n => Complex.exp (-(Complex.I * (s : ℂ)) * (Real.log (p i) : ℂ))) := by
    congr 1
    funext i
    change star (Complex.exp (Complex.I * (s : ℂ) * (Real.log (p i) : ℂ))) =
      Complex.exp (-(Complex.I * (s : ℂ)) * (Real.log (p i) : ℂ))
    rw [Complex.star_def, ← Complex.exp_conj]
    congr 1
    simp [map_mul]
  rw [hdiag]

private lemma unitary_conj_comm_iff {n : ℕ}
    (U : Matrix (Fin n) (Fin n) ℂ) (hU1 : U * Uᴴ = 1) (hU2 : Uᴴ * U = 1)
    (X Y : Matrix (Fin n) (Fin n) ℂ) :
    (U * X * Uᴴ) * Y = Y * (U * X * Uᴴ) ↔ X * (Uᴴ * Y * U) = (Uᴴ * Y * U) * X := by
  constructor
  · intro h
    calc
      X * (Uᴴ * Y * U) = (Uᴴ * U) * X * (Uᴴ * Y * U) := by rw [hU2, Matrix.one_mul]
      _ = Uᴴ * ((U * X * Uᴴ) * Y) * U := by simp only [Matrix.mul_assoc]
      _ = Uᴴ * (Y * (U * X * Uᴴ)) * U := by rw [h]
      _ = (Uᴴ * Y * U) * X * (Uᴴ * U) := by simp only [Matrix.mul_assoc]
      _ = (Uᴴ * Y * U) * X := by rw [hU2, Matrix.mul_one]
  · intro h
    calc
      (U * X * Uᴴ) * Y = (U * X * Uᴴ) * Y * (U * Uᴴ) := by rw [hU1, Matrix.mul_one]
      _ = U * (X * (Uᴴ * Y * U)) * Uᴴ := by simp only [Matrix.mul_assoc]
      _ = U * ((Uᴴ * Y * U) * X) * Uᴴ := by rw [h]
      _ = (U * Uᴴ) * Y * (U * X * Uᴴ) := by simp only [Matrix.mul_assoc]
      _ = Y * (U * X * Uᴴ) := by rw [hU1, Matrix.one_mul]

private lemma diag_exp_comm_iff_diag_comm {n : ℕ} (p : Fin n → ℝ) (hp : ∀ i, 0 < p i)
    (M : Matrix (Fin n) (Fin n) ℂ) :
    (∀ s : ℝ,
      Matrix.diagonal (fun i => Complex.exp (Complex.I * (s : ℂ) * (Real.log (p i) : ℂ))) * M =
      M * Matrix.diagonal (fun i => Complex.exp (Complex.I * (s : ℂ) * (Real.log (p i) : ℂ)))) ↔
    Matrix.diagonal (fun i => (p i : ℂ)) * M = M * Matrix.diagonal (fun i => (p i : ℂ)) := by
  constructor
  · intro hAll
    ext j k
    simp only [Matrix.diagonal_mul, Matrix.mul_diagonal]
    by_cases hjk : p j = p k
    · rw [hjk, mul_comm]
    · have hlog_ne : (Real.log (p j) : ℂ) ≠ (Real.log (p k) : ℂ) := by
        intro hEq
        exact hjk (Real.log_injOn_pos (hp j) (hp k) (Complex.ofReal_injective hEq))
      have hfn : (fun s : ℝ =>
            Complex.exp (Complex.I * (s : ℂ) * (Real.log (p j) : ℂ)) * M j k) =
          (fun s : ℝ =>
            M j k * Complex.exp (Complex.I * (s : ℂ) * (Real.log (p k) : ℂ))) := by
        funext s
        have h := congr_fun (congr_fun (hAll s) j) k
        simpa only [Matrix.diagonal_mul, Matrix.mul_diagonal] using h
      have hderivL :
          HasDerivAt (fun s : ℝ =>
            Complex.exp (Complex.I * (s : ℂ) * (Real.log (p j) : ℂ)) * M j k)
            ((Complex.I * (Real.log (p j) : ℂ)) * M j k) 0 := by
        have hlin : HasDerivAt (fun s : ℝ => (s : ℂ) * (Complex.I * (Real.log (p j) : ℂ)))
            (Complex.I * (Real.log (p j) : ℂ)) 0 := by
          simpa using (Complex.ofRealCLM.hasDerivAt (x := (0 : ℝ))).mul_const
            (Complex.I * (Real.log (p j) : ℂ))
        have hexp : HasDerivAt (fun s : ℝ =>
            Complex.exp ((s : ℂ) * (Complex.I * (Real.log (p j) : ℂ))))
            (Complex.exp 0 * (Complex.I * (Real.log (p j) : ℂ))) 0 := by
          simpa [zero_mul] using hlin.cexp
        have hmul := hexp.mul_const (M j k)
        convert hmul using 1
        · funext s; ring_nf
        · simp
      have hderivR :
          HasDerivAt (fun s : ℝ =>
            M j k * Complex.exp (Complex.I * (s : ℂ) * (Real.log (p k) : ℂ)))
            (M j k * (Complex.I * (Real.log (p k) : ℂ))) 0 := by
        have hlin : HasDerivAt (fun s : ℝ => (s : ℂ) * (Complex.I * (Real.log (p k) : ℂ)))
            (Complex.I * (Real.log (p k) : ℂ)) 0 := by
          simpa using (Complex.ofRealCLM.hasDerivAt (x := (0 : ℝ))).mul_const
            (Complex.I * (Real.log (p k) : ℂ))
        have hexp : HasDerivAt (fun s : ℝ =>
            Complex.exp ((s : ℂ) * (Complex.I * (Real.log (p k) : ℂ))))
            (Complex.exp 0 * (Complex.I * (Real.log (p k) : ℂ))) 0 := by
          simpa [zero_mul] using hlin.cexp
        have hmul := hexp.const_mul (M j k)
        convert hmul using 1
        · funext s; ring_nf
        · simp
      rw [hfn] at hderivL
      have hEqD := hderivL.unique hderivR
      have hM0 : M j k = 0 := by
        have hsub : Complex.I * ((Real.log (p j) : ℂ) - (Real.log (p k) : ℂ)) * M j k = 0 := by
          linear_combination hEqD
        have hcoef : Complex.I * ((Real.log (p j) : ℂ) - (Real.log (p k) : ℂ)) ≠ 0 :=
          mul_ne_zero Complex.I_ne_zero (sub_ne_zero.mpr hlog_ne)
        exact (mul_eq_zero.mp hsub).resolve_left hcoef
      rw [hM0, mul_zero, zero_mul]
  · intro hComm s
    ext j k
    simp only [Matrix.diagonal_mul, Matrix.mul_diagonal]
    by_cases hjk : p j = p k
    · rw [hjk, mul_comm]
    · have hEntry := congr_fun (congr_fun hComm j) k
      simp only [Matrix.diagonal_mul, Matrix.mul_diagonal] at hEntry
      have hsub : ((p j : ℂ) - (p k : ℂ)) * M j k = 0 := by
        linear_combination hEntry
      have hne : ((p j : ℂ) - (p k : ℂ)) ≠ 0 := by
        intro h0
        exact hjk (Complex.ofReal_injective (sub_eq_zero.mp h0))
      have hM0 : M j k = 0 := (mul_eq_zero.mp hsub).resolve_left hne
      rw [hM0, mul_zero, zero_mul]

/-- Exact finite-dimensional Connes Radon-Nikodym cocycle identities:
    1. Unitarity: `u_s u_sᴴ = 1` and `u_sᴴ u_s = 1`,
    2. 1-cocycle law: `u_{s+t} = u_s σ_s^{ω_B}(u_t)`,
    3. Modular-flow intertwining: `σ_s^{ω_A}(X) = u_s σ_s^{ω_B}(X) u_sᴴ`. -/
theorem connes_cocycle_one_cocycle_identity {n : ℕ}
    (UA UB : Matrix (Fin n) (Fin n) ℂ)
    (hUA1 : UA * UAᴴ = 1) (hUA2 : UAᴴ * UA = 1)
    (hUB1 : UB * UBᴴ = 1) (hUB2 : UBᴴ * UB = 1)
    (pA pB : Fin n → ℝ) (s t : ℝ) (X : Matrix (Fin n) (Fin n) ℂ) :
    let u := connesCocycle UA UB pA pB
    (u s * (u s)ᴴ = 1 ∧ (u s)ᴴ * u s = 1) ∧
    (u (s + t) = u s * modularFlow UB pB s (u t)) ∧
    (modularFlow UA pA s X = u s * modularFlow UB pB s X * (u s)ᴴ) := by
  intro u
  have hBneg : (spectralMatPow UB pB (-(Complex.I * (s : ℂ))))ᴴ =
      spectralMatPow UB pB (Complex.I * (s : ℂ)) := by
    have := spectralMatPow_imag_conjTranspose UB pB (-s)
    simpa [mul_neg] using this
  have hu_dag : (u s)ᴴ =
      spectralMatPow UB pB (Complex.I * (s : ℂ)) * spectralMatPow UA pA (-(Complex.I * (s : ℂ))) := by
    dsimp only [u, connesCocycle]
    rw [Matrix.conjTranspose_mul, spectralMatPow_imag_conjTranspose UA pA s, hBneg]
  have hA_cancel : spectralMatPow UA pA (Complex.I * (s : ℂ)) *
      spectralMatPow UA pA (-(Complex.I * (s : ℂ))) = 1 := by
    rw [spectralMatPow_add UA hUA2 pA, add_neg_cancel, spectralMatPow_zero UA hUA1 pA]
  have hA_cancel' : spectralMatPow UA pA (-(Complex.I * (s : ℂ))) *
      spectralMatPow UA pA (Complex.I * (s : ℂ)) = 1 := by
    rw [spectralMatPow_add UA hUA2 pA, neg_add_cancel, spectralMatPow_zero UA hUA1 pA]
  have hB_cancel : spectralMatPow UB pB (-(Complex.I * (s : ℂ))) *
      spectralMatPow UB pB (Complex.I * (s : ℂ)) = 1 := by
    rw [spectralMatPow_add UB hUB2 pB, neg_add_cancel, spectralMatPow_zero UB hUB1 pB]
  have hB_cancel' : spectralMatPow UB pB (Complex.I * (s : ℂ)) *
      spectralMatPow UB pB (-(Complex.I * (s : ℂ))) = 1 := by
    rw [spectralMatPow_add UB hUB2 pB, add_neg_cancel, spectralMatPow_zero UB hUB1 pB]
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
  · rw [hu_dag]
    dsimp only [u, connesCocycle]
    calc
      spectralMatPow UA pA (Complex.I * ↑s) * spectralMatPow UB pB (-(Complex.I * ↑s)) *
        (spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UA pA (-(Complex.I * ↑s)))
          = spectralMatPow UA pA (Complex.I * ↑s) *
            ((spectralMatPow UB pB (-(Complex.I * ↑s)) * spectralMatPow UB pB (Complex.I * ↑s)) *
              spectralMatPow UA pA (-(Complex.I * ↑s))) := by simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hB_cancel, Matrix.one_mul, hA_cancel]
  · rw [hu_dag]
    dsimp only [u, connesCocycle]
    calc
      spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UA pA (-(Complex.I * ↑s)) *
        (spectralMatPow UA pA (Complex.I * ↑s) * spectralMatPow UB pB (-(Complex.I * ↑s)))
          = spectralMatPow UB pB (Complex.I * ↑s) *
            ((spectralMatPow UA pA (-(Complex.I * ↑s)) * spectralMatPow UA pA (Complex.I * ↑s)) *
              spectralMatPow UB pB (-(Complex.I * ↑s))) := by simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hA_cancel', Matrix.one_mul, hB_cancel']
  · dsimp only [u, connesCocycle, modularFlow]
    have h1 : Complex.I * ((s + t : ℝ) : ℂ) = Complex.I * (s : ℂ) + Complex.I * (t : ℂ) := by
      push_cast; ring
    have h2 : -(Complex.I * (s : ℂ) + Complex.I * (t : ℂ)) =
        -(Complex.I * (t : ℂ)) + -(Complex.I * (s : ℂ)) := by ring
    rw [h1, h2, ← spectralMatPow_add UA hUA2 pA, ← spectralMatPow_add UB hUB2 pB]
    calc
      spectralMatPow UA pA (Complex.I * ↑s) * spectralMatPow UA pA (Complex.I * ↑t) *
        (spectralMatPow UB pB (-(Complex.I * ↑t)) * spectralMatPow UB pB (-(Complex.I * ↑s)))
          = spectralMatPow UA pA (Complex.I * ↑s) * (1 *
            (spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t)) *
              spectralMatPow UB pB (-(Complex.I * ↑s)))) := by simp only [Matrix.one_mul, Matrix.mul_assoc]
      _ = spectralMatPow UA pA (Complex.I * ↑s) *
            ((spectralMatPow UB pB (-(Complex.I * ↑s)) * spectralMatPow UB pB (Complex.I * ↑s)) *
            (spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t)) *
              spectralMatPow UB pB (-(Complex.I * ↑s)))) := by rw [hB_cancel]
      _ = spectralMatPow UA pA (Complex.I * ↑s) * spectralMatPow UB pB (-(Complex.I * ↑s)) *
            (spectralMatPow UB pB (Complex.I * ↑s) *
              (spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t))) *
              spectralMatPow UB pB (-(Complex.I * ↑s))) := by simp only [Matrix.mul_assoc]
  · rw [hu_dag]
    dsimp only [u, connesCocycle, modularFlow]
    calc
      spectralMatPow UA pA (Complex.I * ↑s) * X * spectralMatPow UA pA (-(Complex.I * ↑s))
          = spectralMatPow UA pA (Complex.I * ↑s) * (1 * X * 1) *
              spectralMatPow UA pA (-(Complex.I * ↑s)) := by simp only [Matrix.one_mul, Matrix.mul_one]
      _ = spectralMatPow UA pA (Complex.I * ↑s) *
            ((spectralMatPow UB pB (-(Complex.I * ↑s)) * spectralMatPow UB pB (Complex.I * ↑s)) * X *
             (spectralMatPow UB pB (-(Complex.I * ↑s)) * spectralMatPow UB pB (Complex.I * ↑s))) *
            spectralMatPow UA pA (-(Complex.I * ↑s)) := by rw [hB_cancel]
      _ = spectralMatPow UA pA (Complex.I * ↑s) * spectralMatPow UB pB (-(Complex.I * ↑s)) *
            (spectralMatPow UB pB (Complex.I * ↑s) * X * spectralMatPow UB pB (-(Complex.I * ↑s))) *
            (spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UA pA (-(Complex.I * ↑s))) := by
              simp only [Matrix.mul_assoc]

/-- Exact finite-dimensional Connes cocycle homomorphism equivalence:
    `u_s = ω_A^{is} ω_B^{-is}` is a one-parameter group homomorphism (`u_{s+t} = u_s u_t` for all
    `s, t ∈ ℝ`) if and only if the density matrices commute: `ω_A ω_B = ω_B ω_A`
    (equivalently `[Δ_{ω_A}, Δ_{ω_B}] = 0` on the GNS space for faithful states). -/
theorem connes_cocycle_homomorphism_iff_commute {n : ℕ}
    (UA UB : Matrix (Fin n) (Fin n) ℂ)
    (hUA1 : UA * UAᴴ = 1) (hUA2 : UAᴴ * UA = 1)
    (hUB1 : UB * UBᴴ = 1) (hUB2 : UBᴴ * UB = 1)
    (pA pB : Fin n → ℝ) (hpA : ∀ i, 0 < pA i) (hpB : ∀ i, 0 < pB i) :
    let omegaA := spectralMatPow UA pA 1
    let omegaB := spectralMatPow UB pB 1
    let u := connesCocycle UA UB pA pB
    (∀ s t : ℝ, u (s + t) = u s * u t) ↔ omegaA * omegaB = omegaB * omegaA := by
  intro omegaA omegaB u
  have hPowComm :
      (∀ s t : ℝ,
        spectralMatPow UB pB (Complex.I * (s : ℂ)) * spectralMatPow UA pA (Complex.I * (t : ℂ)) =
        spectralMatPow UA pA (Complex.I * (t : ℂ)) * spectralMatPow UB pB (Complex.I * (s : ℂ))) ↔
      omegaA * omegaB = omegaB * omegaA := by
    have hstep1 : ∀ t : ℝ,
        (∀ s : ℝ,
          spectralMatPow UB pB (Complex.I * (s : ℂ)) * spectralMatPow UA pA (Complex.I * (t : ℂ)) =
          spectralMatPow UA pA (Complex.I * (t : ℂ)) * spectralMatPow UB pB (Complex.I * (s : ℂ))) ↔
        omegaB * spectralMatPow UA pA (Complex.I * (t : ℂ)) =
        spectralMatPow UA pA (Complex.I * (t : ℂ)) * omegaB := by
      intro t
      have hiff := diag_exp_comm_iff_diag_comm pB hpB (UBᴴ * spectralMatPow UA pA (Complex.I * (t : ℂ)) * UB)
      constructor
      · intro hAll
        have hM : ∀ s : ℝ,
            Matrix.diagonal (fun i => Complex.exp (Complex.I * ↑s * ↑(Real.log (pB i)))) *
              (UBᴴ * spectralMatPow UA pA (Complex.I * ↑t) * UB) =
            (UBᴴ * spectralMatPow UA pA (Complex.I * ↑t) * UB) *
              Matrix.diagonal (fun i => Complex.exp (Complex.I * ↑s * ↑(Real.log (pB i)))) := by
          intro s
          exact (unitary_conj_comm_iff UB hUB1 hUB2 _ _).mp (hAll s)
        have hD := hiff.mp hM
        dsimp only [omegaB]
        rw [spectralMatPow_one UB pB hpB]
        exact (unitary_conj_comm_iff UB hUB1 hUB2 _ _).mpr hD
      · intro hDB s
        dsimp only [omegaB] at hDB
        rw [spectralMatPow_one UB pB hpB] at hDB
        have hD := (unitary_conj_comm_iff UB hUB1 hUB2 _ _).mp hDB
        exact (unitary_conj_comm_iff UB hUB1 hUB2 _ _).mpr (hiff.mpr hD s)
    have hstep2 :
        (∀ t : ℝ,
          omegaB * spectralMatPow UA pA (Complex.I * (t : ℂ)) =
          spectralMatPow UA pA (Complex.I * (t : ℂ)) * omegaB) ↔
        omegaA * omegaB = omegaB * omegaA := by
      have hiff := diag_exp_comm_iff_diag_comm pA hpA (UAᴴ * omegaB * UA)
      constructor
      · intro hAll
        have hN : ∀ t : ℝ,
            Matrix.diagonal (fun i => Complex.exp (Complex.I * ↑t * ↑(Real.log (pA i)))) *
              (UAᴴ * omegaB * UA) =
            (UAᴴ * omegaB * UA) *
              Matrix.diagonal (fun i => Complex.exp (Complex.I * ↑t * ↑(Real.log (pA i)))) := by
          intro t
          exact (unitary_conj_comm_iff UA hUA1 hUA2 _ _).mp (hAll t).symm
        have hD := hiff.mp hN
        dsimp only [omegaA]
        rw [spectralMatPow_one UA pA hpA]
        exact (unitary_conj_comm_iff UA hUA1 hUA2 _ _).mpr hD
      · intro hDA t
        dsimp only [omegaA] at hDA
        rw [spectralMatPow_one UA pA hpA] at hDA
        have hD := (unitary_conj_comm_iff UA hUA1 hUA2 _ _).mp hDA
        exact ((unitary_conj_comm_iff UA hUA1 hUA2 _ _).mpr (hiff.mpr hD t)).symm
    constructor
    · intro hAll
      exact hstep2.mp fun t => (hstep1 t).mp fun s => hAll s t
    · intro hComm s t
      exact (hstep1 t).mpr (hstep2.mpr hComm t) s
  rw [← hPowComm]
  constructor
  · intro hHom s t
    have hid := connes_cocycle_one_cocycle_identity UA UB hUA1 hUA2 hUB1 hUB2 pA pB s t 1
    have hlaw : u s * modularFlow UB pB s (u t) = u s * u t := (hid.2.1).symm.trans (hHom s t)
    have hstat : modularFlow UB pB s (u t) = u t := by
      calc
        modularFlow UB pB s (u t)
            = 1 * modularFlow UB pB s (u t) := (Matrix.one_mul _).symm
        _ = ((u s)ᴴ * u s) * modularFlow UB pB s (u t) := by rw [← hid.1.2]
        _ = (u s)ᴴ * (u s * modularFlow UB pB s (u t)) := Matrix.mul_assoc _ _ _
        _ = (u s)ᴴ * (u s * u t) := by rw [hlaw]
        _ = ((u s)ᴴ * u s) * u t := (Matrix.mul_assoc _ _ _).symm
        _ = 1 * u t := by rw [hid.1.2]
        _ = u t := Matrix.one_mul _
    have hB_cancel : spectralMatPow UB pB (-(Complex.I * (s : ℂ))) *
        spectralMatPow UB pB (Complex.I * (s : ℂ)) = 1 := by
      rw [spectralMatPow_add UB hUB2 pB, neg_add_cancel, spectralMatPow_zero UB hUB1 pB]
    have hBt_cancel : spectralMatPow UB pB (-(Complex.I * (t : ℂ))) *
        spectralMatPow UB pB (Complex.I * (t : ℂ)) = 1 := by
      rw [spectralMatPow_add UB hUB2 pB, neg_add_cancel, spectralMatPow_zero UB hUB1 pB]
    have h1 := congrArg (fun Z => Z * spectralMatPow UB pB (Complex.I * (s : ℂ)) *
        spectralMatPow UB pB (Complex.I * (t : ℂ))) hstat
    dsimp only [u, connesCocycle, modularFlow] at h1
    calc
      spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UA pA (Complex.I * ↑t)
          = spectralMatPow UB pB (Complex.I * ↑s) *
              (spectralMatPow UA pA (Complex.I * ↑t) *
               (spectralMatPow UB pB (-(Complex.I * ↑t)) *
                (spectralMatPow UB pB (-(Complex.I * ↑s)) * spectralMatPow UB pB (Complex.I * ↑s)) *
                spectralMatPow UB pB (Complex.I * ↑t))) := by
                  rw [hB_cancel, Matrix.mul_one, hBt_cancel, Matrix.mul_one]
      _ = spectralMatPow UB pB (Complex.I * ↑s) *
            (spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t))) *
            spectralMatPow UB pB (-(Complex.I * ↑s)) * spectralMatPow UB pB (Complex.I * ↑s) *
            spectralMatPow UB pB (Complex.I * ↑t) := by simp only [Matrix.mul_assoc]
      _ = spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t)) *
            spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UB pB (Complex.I * ↑t) := h1
      _ = spectralMatPow UA pA (Complex.I * ↑t) *
            (spectralMatPow UB pB (-(Complex.I * ↑t)) * spectralMatPow UB pB (Complex.I * ↑t) *
             spectralMatPow UB pB (Complex.I * ↑s)) := by
              have hcomm2 : spectralMatPow UB pB (Complex.I * (s : ℂ)) *
                  spectralMatPow UB pB (Complex.I * (t : ℂ)) =
                  spectralMatPow UB pB (Complex.I * (t : ℂ)) *
                  spectralMatPow UB pB (Complex.I * (s : ℂ)) := by
                rw [spectralMatPow_add UB hUB2 pB, spectralMatPow_add UB hUB2 pB, add_comm]
              simp only [Matrix.mul_assoc, hcomm2]
      _ = spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (Complex.I * ↑s) := by
              rw [hBt_cancel, Matrix.one_mul]
  · intro hPow s t
    have hid := connes_cocycle_one_cocycle_identity UA UB hUA1 hUA2 hUB1 hUB2 pA pB s t 1
    have hB_comm : spectralMatPow UB pB (Complex.I * (s : ℂ)) *
        spectralMatPow UB pB (-(Complex.I * (t : ℂ))) =
        spectralMatPow UB pB (-(Complex.I * (t : ℂ))) *
        spectralMatPow UB pB (Complex.I * (s : ℂ)) := by
      rw [spectralMatPow_add UB hUB2 pB, spectralMatPow_add UB hUB2 pB, add_comm]
    have hB_cancel' : spectralMatPow UB pB (Complex.I * (s : ℂ)) *
        spectralMatPow UB pB (-(Complex.I * (s : ℂ))) = 1 := by
      rw [spectralMatPow_add UB hUB2 pB, add_neg_cancel, spectralMatPow_zero UB hUB1 pB]
    have hmod : modularFlow UB pB s (u t) = u t := by
      dsimp only [u, connesCocycle, modularFlow]
      calc
        spectralMatPow UB pB (Complex.I * ↑s) *
          (spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t))) *
          spectralMatPow UB pB (-(Complex.I * ↑s))
            = (spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UA pA (Complex.I * ↑t)) *
              spectralMatPow UB pB (-(Complex.I * ↑t)) *
              spectralMatPow UB pB (-(Complex.I * ↑s)) := by simp only [Matrix.mul_assoc]
        _ = (spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (Complex.I * ↑s)) *
              spectralMatPow UB pB (-(Complex.I * ↑t)) *
              spectralMatPow UB pB (-(Complex.I * ↑s)) := by rw [hPow s t]
        _ = spectralMatPow UA pA (Complex.I * ↑t) *
              ((spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UB pB (-(Complex.I * ↑t))) *
               spectralMatPow UB pB (-(Complex.I * ↑s))) := by simp only [Matrix.mul_assoc]
        _ = spectralMatPow UA pA (Complex.I * ↑t) *
              (spectralMatPow UB pB (-(Complex.I * ↑t)) *
               (spectralMatPow UB pB (Complex.I * ↑s) * spectralMatPow UB pB (-(Complex.I * ↑s)))) := by
                rw [hB_comm]; simp only [Matrix.mul_assoc]
        _ = spectralMatPow UA pA (Complex.I * ↑t) * spectralMatPow UB pB (-(Complex.I * ↑t)) := by
                rw [hB_cancel', Matrix.mul_one]
    have hlaw : u (s + t) = u s * modularFlow UB pB s (u t) := hid.2.1
    rw [hlaw, hmod]

/-! ### Part 3: Log-Commutator Stationarity, Trace-Norm Duality, and Exact `4 √2` Comb Rate -/

/-- Exact equivalence of the two-step comb stationarity condition:
    `[ω_B, log ω_A] = 0` if and only if `[ω_B, ω_A] = 0` for positive invertible `ω_A`. -/
theorem sk2_stationarity_commute_log_iff {n : ℕ}
    (UA : Matrix (Fin n) (Fin n) ℂ) (hUA1 : UA * UAᴴ = 1) (hUA2 : UAᴴ * UA = 1)
    (pA : Fin n → ℝ) (hpA : ∀ i, 0 < pA i) (omegaB : Matrix (Fin n) (Fin n) ℂ) :
    let omegaA := spectralMatPow UA pA 1
    let logA := spectralMatLog UA pA
    omegaB * logA - logA * omegaB = 0 ↔ omegaB * omegaA - omegaA * omegaB = 0 := by
  intro omegaA logA
  dsimp only [omegaA, logA, spectralMatLog]
  rw [spectralMatPow_one UA pA hpA, sub_eq_zero, sub_eq_zero,
      eq_comm (a := omegaB * _), eq_comm (a := omegaB * _),
      unitary_conj_comm_iff UA hUA1 hUA2, unitary_conj_comm_iff UA hUA1 hUA2]
  constructor <;> intro h <;> ext j k
  · have hE := congr_fun (congr_fun h j) k
    simp only [Matrix.diagonal_mul, Matrix.mul_diagonal] at hE ⊢
    by_cases hjk : pA j = pA k
    · rw [hjk, mul_comm]
    · have hlog_ne : (Real.log (pA j) : ℂ) ≠ (Real.log (pA k) : ℂ) := by
        intro hEq
        exact hjk (Real.log_injOn_pos (hpA j) (hpA k) (Complex.ofReal_injective hEq))
      have hsub : ((Real.log (pA j) : ℂ) - (Real.log (pA k) : ℂ)) * (UAᴴ * omegaB * UA) j k = 0 := by
        linear_combination hE
      have hN0 : (UAᴴ * omegaB * UA) j k = 0 :=
        (mul_eq_zero.mp hsub).resolve_left (sub_ne_zero.mpr hlog_ne)
      rw [hN0, mul_zero, zero_mul]
  · have hE := congr_fun (congr_fun h j) k
    simp only [Matrix.diagonal_mul, Matrix.mul_diagonal] at hE ⊢
    by_cases hjk : pA j = pA k
    · rw [hjk, mul_comm]
    · have hne : (pA j : ℂ) - (pA k : ℂ) ≠ 0 := by
        intro h0
        exact hjk (Complex.ofReal_injective (sub_eq_zero.mp h0))
      have hsub : ((pA j : ℂ) - (pA k : ℂ)) * (UAᴴ * omegaB * UA) j k = 0 := by
        linear_combination hE
      have hN0 : (UAᴴ * omegaB * UA) j k = 0 := (mul_eq_zero.mp hsub).resolve_left hne
      rw [hN0, mul_zero, zero_mul]

private lemma complex_star_mul_self_re (z : ℂ) :
    (star z * z).re = ‖z‖ ^ 2 := by
  have h1 : (star z * z).re = Complex.normSq z := by
    simp [Complex.mul_re, Complex.normSq_apply]
  rw [h1, Complex.normSq_eq_norm_sq]

private lemma unitary_preserves_l2_sq {n : ℕ}
    (U : Matrix (Fin n) (Fin n) ℂ) (hU2 : Uᴴ * U = 1) (v : Fin n → ℂ) :
    ∑ k : Fin n, ‖(U.mulVec v) k‖ ^ 2 = ∑ k : Fin n, ‖v k‖ ^ 2 := by
  have hdot : dotProduct (star (U.mulVec v)) (U.mulVec v) = dotProduct (star v) v := by
    rw [Matrix.star_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, hU2, Matrix.vecMul_one]
  have hre := congrArg Complex.re hdot
  simp only [dotProduct, Complex.re_sum, Pi.star_apply, complex_star_mul_self_re] at hre
  exact hre

/-- Hermitian operator-norm / trace-norm duality core (including direct `ℓ²` operator-norm bridge):
    for any Hermitian matrix `M = U diag(λ) Uᴴ` (`λ : Fin n → ℝ`), the polar sign observable
    `S_M = U diag(sign(λ)) Uᴴ` is Hermitian, is an `ℓ²` operator-norm contraction
    (`∀ v, ∑ k, ‖(S_M v)_k‖² ≤ ∑ k, ‖v_k‖²`), obeys `∀ i, ‖(Uᴴ S_M U)_{ii}‖ ≤ 1` and
    `Tr(M S_M) = ∑_i |λ_i|`, and attains the exact supremum over all `ℓ²` contractions `X`
    (closing the operator-norm bridge `‖X‖_op ≤ 1 → ∀ i, ‖(Uᴴ X U)_{ii}‖ ≤ 1`). -/
theorem hermitian_trace_norm_duality {n : ℕ}
    (U : Matrix (Fin n) (Fin n) ℂ) (hU1 : U * Uᴴ = 1) (hU2 : Uᴴ * U = 1)
    (lam : Fin n → ℝ) :
    let M : Matrix (Fin n) (Fin n) ℂ := U * Matrix.diagonal (fun i => (lam i : ℂ)) * Uᴴ
    let sgn (x : ℝ) : ℝ := if 0 < x then 1 else if x < 0 then -1 else 0
    let SM : Matrix (Fin n) (Fin n) ℂ := U * Matrix.diagonal (fun i => (sgn (lam i) : ℂ)) * Uᴴ
    (SMᴴ = SM) ∧
    (∀ v : Fin n → ℂ, ∑ k : Fin n, ‖(SM.mulVec v) k‖ ^ 2 ≤ ∑ k : Fin n, ‖v k‖ ^ 2) ∧
    (∀ i : Fin n, ‖(Uᴴ * SM * U) i i‖ ≤ 1) ∧
    (Matrix.trace (M * SM) = ((∑ i : Fin n, |lam i| : ℝ) : ℂ)) ∧
    (∀ X : Matrix (Fin n) (Fin n) ℂ,
      (∀ v : Fin n → ℂ, ∑ k : Fin n, ‖(X.mulVec v) k‖ ^ 2 ≤ ∑ k : Fin n, ‖v k‖ ^ 2) →
      (∀ i : Fin n, ‖(Uᴴ * X * U) i i‖ ≤ 1) ∧
      ‖Matrix.trace (M * X)‖ ≤ ∑ i : Fin n, |lam i|) := by
  intro M sgn SM
  have hUh_unit : (Uᴴ)ᴴ * Uᴴ = 1 := by simpa [Matrix.conjTranspose_conjTranspose] using hU1
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · dsimp only [SM]
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
        Matrix.diagonal_conjTranspose, Matrix.mul_assoc]
    have hdiag :
        Matrix.diagonal (star fun i : Fin n => (sgn (lam i) : ℂ)) =
        Matrix.diagonal (fun i : Fin n => (sgn (lam i) : ℂ)) := by
      apply congrArg Matrix.diagonal
      funext i
      simp
    rw [hdiag]
  · intro v
    dsimp only [SM]
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, unitary_preserves_l2_sq U hU2,
        ← Matrix.mulVec_mulVec]
    have hdiag_le :
        ∑ k : Fin n, ‖((Matrix.diagonal fun i => (sgn (lam i) : ℂ)).mulVec (Uᴴ.mulVec v)) k‖ ^ 2 ≤
        ∑ k : Fin n, ‖(Uᴴ.mulVec v) k‖ ^ 2 := by
      refine Finset.sum_le_sum fun k _ => ?_
      rw [Matrix.mulVec_diagonal, norm_mul, mul_pow, Complex.norm_real, Real.norm_eq_abs]
      have hs : |sgn (lam k)| ^ 2 ≤ 1 := by
        dsimp only [sgn]
        split_ifs <;> norm_num
      nlinarith [sq_nonneg ‖(Uᴴ.mulVec v) k‖]
    calc
      ∑ k : Fin n, ‖((Matrix.diagonal fun i => (sgn (lam i) : ℂ)).mulVec (Uᴴ.mulVec v)) k‖ ^ 2
          ≤ ∑ k : Fin n, ‖(Uᴴ.mulVec v) k‖ ^ 2 := hdiag_le
      _ = ∑ k : Fin n, ‖v k‖ ^ 2 := unitary_preserves_l2_sq Uᴴ hUh_unit v
  · intro i
    have hconj : Uᴴ * SM * U = Matrix.diagonal (fun j => (sgn (lam j) : ℂ)) := by
      dsimp only [SM]
      calc
        Uᴴ * (U * Matrix.diagonal (fun j => (sgn (lam j) : ℂ)) * Uᴴ) * U
            = (Uᴴ * U) * Matrix.diagonal (fun j => (sgn (lam j) : ℂ)) * (Uᴴ * U) := by
                simp only [Matrix.mul_assoc]
        _ = Matrix.diagonal (fun j => (sgn (lam j) : ℂ)) := by
                rw [hU2, Matrix.one_mul, Matrix.mul_one]
    rw [hconj, Matrix.diagonal_apply_eq, Complex.norm_real, Real.norm_eq_abs]
    dsimp only [sgn]
    split_ifs <;> norm_num
  · dsimp only [M, SM]
    have hprod :
        (U * Matrix.diagonal (fun i => (lam i : ℂ)) * Uᴴ) *
        (U * Matrix.diagonal (fun i => (sgn (lam i) : ℂ)) * Uᴴ) =
        U * Matrix.diagonal (fun i => ((lam i * sgn (lam i) : ℝ) : ℂ)) * Uᴴ := by
      calc
        (U * Matrix.diagonal (fun i => (lam i : ℂ)) * Uᴴ) *
        (U * Matrix.diagonal (fun i => (sgn (lam i) : ℂ)) * Uᴴ)
            = U * (Matrix.diagonal (fun i => (lam i : ℂ)) *
              ((Uᴴ * U) * Matrix.diagonal (fun i => (sgn (lam i) : ℂ)))) * Uᴴ := by
                simp only [Matrix.mul_assoc]
        _ = U * Matrix.diagonal (fun i => ((lam i * sgn (lam i) : ℝ) : ℂ)) * Uᴴ := by
              rw [hU2, Matrix.one_mul, Matrix.diagonal_mul_diagonal]
              congr 1; congr 1
              funext i; push_cast; rfl
    rw [hprod, Matrix.trace_mul_cycle, hU2, Matrix.one_mul, Matrix.trace_diagonal, Complex.ofReal_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    congr 1
    dsimp only [sgn]
    split_ifs with h1 h2
    · rw [mul_one, abs_of_pos h1]
    · rw [mul_neg_one, abs_of_neg h2]
    · have h0 : lam i = 0 := le_antisymm (not_lt.mp h1) (not_lt.mp h2)
      rw [h0, mul_zero, abs_zero]
  · intro X hX_op
    have hX_diag : ∀ i : Fin n, ‖(Uᴴ * X * U) i i‖ ≤ 1 := by
      intro i
      let A : Matrix (Fin n) (Fin n) ℂ := Uᴴ * X * U
      let ei : Fin n → ℂ := Pi.single i (1 : ℂ)
      have hei_norm : ∑ k : Fin n, ‖ei k‖ ^ 2 = 1 := by
        have h1 : ∀ k : Fin n, ‖ei k‖ ^ 2 = if k = i then (1 : ℝ) else 0 := by
          intro k
          by_cases hki : k = i
          · subst hki; simp [ei]
          · simp [ei, hki]
        simp [h1]
      have hterm_le : ‖(A.mulVec ei) i‖ ^ 2 ≤ ∑ k : Fin n, ‖(A.mulVec ei) k‖ ^ 2 :=
        Finset.single_le_sum (f := fun k => ‖(A.mulVec ei) k‖ ^ 2)
          (fun k _ => sq_nonneg _) (Finset.mem_univ i)
      have hmv_eq : (A.mulVec ei) i = A i i := by
        simp only [ei, Matrix.mulVec, dotProduct, Pi.single_apply, mul_ite, mul_one, mul_zero,
          Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
      have hsum_le : ∑ k : Fin n, ‖(A.mulVec ei) k‖ ^ 2 ≤ 1 := by
        calc
          ∑ k : Fin n, ‖(A.mulVec ei) k‖ ^ 2
              = ∑ k : Fin n, ‖(Uᴴ.mulVec ((X * U).mulVec ei)) k‖ ^ 2 := by
                  dsimp only [A]
                  rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec]
          _ = ∑ k : Fin n, ‖((X * U).mulVec ei) k‖ ^ 2 :=
                  unitary_preserves_l2_sq Uᴴ hUh_unit _
          _ = ∑ k : Fin n, ‖(X.mulVec (U.mulVec ei)) k‖ ^ 2 := by
                  rw [← Matrix.mulVec_mulVec]
          _ ≤ ∑ k : Fin n, ‖(U.mulVec ei) k‖ ^ 2 := hX_op (U.mulVec ei)
          _ = ∑ k : Fin n, ‖ei k‖ ^ 2 := unitary_preserves_l2_sq U hU2 ei
          _ = 1 := hei_norm
      have hsq : ‖A i i‖ ^ 2 ≤ 1 := by
        rw [← hmv_eq]; linarith
      nlinarith [norm_nonneg (A i i)]
    refine ⟨hX_diag, ?_⟩
    have htr : Matrix.trace (M * X) =
        ∑ i : Fin n, (lam i : ℂ) * (Uᴴ * X * U) i i := by
      dsimp only [M]
      calc
        Matrix.trace ((U * Matrix.diagonal (fun i => (lam i : ℂ)) * Uᴴ) * X)
            = Matrix.trace (Matrix.diagonal (fun i => (lam i : ℂ)) * (Uᴴ * X * U)) := by
              rw [Matrix.mul_assoc, Matrix.mul_assoc, Matrix.trace_mul_comm]
              simp only [Matrix.mul_assoc]
        _ = ∑ i : Fin n, (lam i : ℂ) * (Uᴴ * X * U) i i := by
              simp [Matrix.trace, Matrix.diag_apply, Matrix.diagonal_mul]
    rw [htr]
    calc
      ‖∑ i : Fin n, (lam i : ℂ) * (Uᴴ * X * U) i i‖
          ≤ ∑ i : Fin n, ‖(lam i : ℂ) * (Uᴴ * X * U) i i‖ := norm_sum_le _ _
      _ = ∑ i : Fin n, |lam i| * ‖(Uᴴ * X * U) i i‖ := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
      _ ≤ ∑ i : Fin n, |lam i| * 1 := by
            refine Finset.sum_le_sum fun i _ =>
              mul_le_mul_of_nonneg_left (hX_diag i) (abs_nonneg _)
      _ = ∑ i : Fin n, |lam i| := by simp

/-- Exact rank-2 spectral certification of the two-step comb-stationarity derivative kernel:
    with two-step trajectory charges `c = (2, 0, 0, -2)` on `{++, +-, -+, --}`, the Hermitian
    derivative matrix `H_{ab} = +i g dt r (c_a - c_b)` has a complete mutually orthogonal
    non-vanishing eigenbasis `{v_+, v_-, k_1, k_2}` of `ℂ⁴` (`v_±` with eigenvalues
    `± 4 √2 g dt r` and kernel vectors `k_1, k_2` with eigenvalue `0`), yielding exact
    half-trace-norm `(1 / 2) ∑ |λ_j| = 4 √2 |g dt r|`. -/
theorem sk2_two_step_comb_4sqrt2_rate_exact (g dt r : ℝ) :
    let c : Fin 4 → ℝ := ![2, 0, 0, -2]
    let H : Matrix (Fin 4) (Fin 4) ℂ :=
      Matrix.of fun a b => Complex.I * ((g * dt * r : ℝ) : ℂ) * (((c a - c b : ℝ) : ℂ))
    let s2 : ℂ := ((Real.sqrt 2 : ℝ) : ℂ)
    let vp : Fin 4 → ℂ := ![1 + Complex.I * s2, 1, 1, 1 - Complex.I * s2]
    let vm : Fin 4 → ℂ := ![1 - Complex.I * s2, 1, 1, 1 + Complex.I * s2]
    let k1 : Fin 4 → ℂ := ![0, 1, -1, 0]
    let k2 : Fin 4 → ℂ := ![1, -1, -1, 1]
    (Hᴴ = H) ∧
    (H.mulVec vp = (((4 * Real.sqrt 2 * (g * dt * r) : ℝ) : ℂ)) • vp) ∧
    (H.mulVec vm = (((-(4 * Real.sqrt 2 * (g * dt * r)) : ℝ) : ℂ)) • vm) ∧
    (H.mulVec k1 = 0) ∧
    (H.mulVec k2 = 0) ∧
    (star vp ⬝ᵥ vm = 0 ∧ star vp ⬝ᵥ k1 = 0 ∧ star vp ⬝ᵥ k2 = 0 ∧
     star vm ⬝ᵥ k1 = 0 ∧ star vm ⬝ᵥ k2 = 0 ∧ star k1 ⬝ᵥ k2 = 0) ∧
    (star vp ⬝ᵥ vp = 8 ∧ star vm ⬝ᵥ vm = 8 ∧ star k1 ⬝ᵥ k1 = 2 ∧ star k2 ⬝ᵥ k2 = 4) ∧
    ((1 / 2 : ℝ) * (|4 * Real.sqrt 2 * (g * dt * r)| +
                    |-(4 * Real.sqrt 2 * (g * dt * r))| + |0| + |0|) =
      4 * Real.sqrt 2 * |g * dt * r|) := by
  intro c H s2 vp vm k1 k2
  have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · ext a b
    fin_cases a <;> fin_cases b <;>
      simp [H, c, Matrix.conjTranspose_apply] <;> ring
  · ext a
    fin_cases a <;>
      (apply Complex.ext <;>
       simp [H, c, vp, s2, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;>
       (first | ring1 | (ring_nf; rw [hs2]; ring1)))
  · ext a
    fin_cases a <;>
      (apply Complex.ext <;>
       simp [H, c, vm, s2, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;>
       (first | ring1 | (ring_nf; rw [hs2]; ring1)))
  · ext a
    fin_cases a <;>
      simp [H, c, k1, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  · ext a
    fin_cases a <;>
      simp [H, c, k2, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring
  · refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · apply Complex.ext
      · simp [vp, vm, s2, dotProduct, Fin.sum_univ_four]; ring1
      · simp [vp, vm, s2, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext <;> simp [vp, k1, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext <;> simp [vp, k2, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext <;> simp [vm, k1, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext <;> simp [vm, k2, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext <;> simp [k1, k2, dotProduct, Fin.sum_univ_four]
  · refine ⟨?_, ?_, ?_, ?_⟩
    · apply Complex.ext
      · simp [vp, s2, dotProduct, Fin.sum_univ_four]; ring1
      · simp [vp, s2, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext
      · simp [vm, s2, dotProduct, Fin.sum_univ_four]; ring1
      · simp [vm, s2, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext
      · simp [k1, dotProduct, Fin.sum_univ_four]; norm_num
      · simp [k1, dotProduct, Fin.sum_univ_four]
    · apply Complex.ext
      · simp [k2, dotProduct, Fin.sum_univ_four]; norm_num
      · simp [k2, dotProduct, Fin.sum_univ_four]
  · have hpos : 0 ≤ 4 * Real.sqrt 2 := by positivity
    rw [abs_neg, abs_zero, add_zero, add_zero, abs_mul, abs_of_nonneg hpos]
    ring

end OSTQD_BGIND_IKKT_COSMO
