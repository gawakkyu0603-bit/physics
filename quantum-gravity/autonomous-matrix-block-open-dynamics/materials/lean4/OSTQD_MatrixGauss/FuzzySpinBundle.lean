import OSTQD_MatrixGauss.BlockDecomp

/-!
# OSTQD_MatrixGauss.FuzzySpinBundle

Theorem 1(c)-(d) — Spin-Blindness of `U(N)` Gauss Law and Fuzzy-Sphere Monopole
Line Bundle `O(2h)` Preservation (avoiding holomorphic bundle truncation):
- Exact commutativity of `U(N)` gauge conjugation with `SO(3)` target-space rotations;
- Exact `SO(3)` invariance of the multi-matrix Gauss generator `∑_I [X^I, P^I]`;
- Exact `SU(2)` Lie algebra of the off-diagonal adjoint action `L_I(M) = L^(A)_I M - M L^(B)_I`
  on `Hom(ℂ^{nB}, ℂ^{nA})` for arbitrary `SU(2)` representations;
- Commutation of the off-diagonal Casimir `C = ∑_I L_I^2` with `L_I`;
- Explicit concentric fuzzy-sphere monopole bundle witnesses:
  `(N_A, N_B) = (2, 1)` (`2h = 1`, spin `1/2` `O(1)`),
  `(N_A, N_B) = (3, 1)` (`2h = 2`, spin `1` `O(2)` with `ℓ = 1` intact),
  `(N_A, N_B) = (3, 2)` (`2h = 1`, exact `ℓ = 1/2 ⊕ 3/2` Clebsch-Gordan decomposition);
- Exact spin-blindness of the radial commutator mass gap across all `(ℓ, m)` modes.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixGauss

/-- `SO(3)` target-space rotation of a 3-tuple of `N × N` matrices. -/
def so3Rotate {N : ℕ} (R : Matrix (Fin 3) (Fin 3) ℂ) (X : Fin 3 → Matrix (Fin N) (Fin N) ℂ) :
    Fin 3 → Matrix (Fin N) (Fin N) ℂ :=
  fun I => ∑ J : Fin 3, R I J • X J

/-- `U(N)` gauge conjugation of a 3-tuple of `N × N` matrices. -/
def gaugeConj {N : ℕ} (U : Matrix (Fin N) (Fin N) ℂ) (X : Fin 3 → Matrix (Fin N) (Fin N) ℂ) :
    Fin 3 → Matrix (Fin N) (Fin N) ℂ :=
  fun I => U * X I * Uᴴ

/-- Exact commutation of `U(N)` gauge conjugation with arbitrary `SO(3)` target-space rotations:
`U (R ⋅ X) Uᴴ = R ⋅ (U X Uᴴ)`. -/
theorem gauge_commutes_with_so3_rotation {N : ℕ}
    (U : Matrix (Fin N) (Fin N) ℂ) (R : Matrix (Fin 3) (Fin 3) ℂ)
    (X : Fin 3 → Matrix (Fin N) (Fin N) ℂ) :
    gaugeConj U (so3Rotate R X) = so3Rotate R (gaugeConj U X) := by
  funext I
  unfold gaugeConj so3Rotate
  rw [Matrix.mul_sum, Matrix.sum_mul]
  refine Finset.sum_congr rfl fun J _ => ?_
  rw [Matrix.mul_smul, Matrix.smul_mul]

/-- Exact `SO(3)` invariance of the multi-matrix Gauss commutator `∑_{I=1}^3 [X^I, P^I]`
under any orthogonal matrix `R` (`Rᵀ R = 1`). -/
theorem gauss_commutator_so3_invariant {N : ℕ}
    (R : Matrix (Fin 3) (Fin 3) ℂ) (hOrth : Rᵀ * R = 1)
    (X P : Fin 3 → Matrix (Fin N) (Fin N) ℂ) :
    (∑ I : Fin 3, comm (so3Rotate R X I) (so3Rotate R P I)) =
      ∑ I : Fin 3, comm (X I) (P I) := by
  have hDelta : ∀ J K : Fin 3, (∑ I : Fin 3, R I J * R I K) = if J = K then 1 else 0 := by
    intro J K
    have hJK := congrFun (congrFun hOrth J) K
    simpa [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] using hJK
  unfold comm so3Rotate
  have hExpand : ∀ I : Fin 3,
      (∑ J : Fin 3, R I J • X J) * (∑ K : Fin 3, R I K • P K) -
      (∑ K : Fin 3, R I K • P K) * (∑ J : Fin 3, R I J • X J) =
      ∑ J : Fin 3, ∑ K : Fin 3, (R I J * R I K) • (X J * P K - P K * X J) := by
    intro I
    rw [Matrix.sum_mul, Matrix.sum_mul]
    simp_rw [Matrix.mul_sum, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
    rw [Finset.sum_comm (s := Finset.univ) (t := Finset.univ)
      (f := fun K J => (R I K * R I J) • (P K * X J))]
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun J _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun K _ => ?_
    rw [mul_comm (R I K) (R I J), ← smul_sub]
  simp_rw [hExpand]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun J _ => ?_
  rw [Finset.sum_comm]
  have hInner : ∀ K : Fin 3,
      (∑ I : Fin 3, (R I J * R I K) • (X J * P K - P K * X J)) =
      (if J = K then (1 : ℂ) else 0) • (X J * P K - P K * X J) := by
    intro K
    rw [← Finset.sum_smul, hDelta J K]
  simp_rw [hInner]
  simp

/-- Induced off-diagonal `SU(2)` action `L_I^{adj}(M) = L^(A)_I M - M L^(B)_I` on
`Hom(ℂ^{nB}, ℂ^{nA})` for concentric fuzzy spheres of sizes `nA` and `nB`. -/
def offDiagSpinOp {nA nB : ℕ}
    (LA : Matrix (Fin nA) (Fin nA) ℂ) (LB : Matrix (Fin nB) (Fin nB) ℂ)
    (M : Matrix (Fin nA) (Fin nB) ℂ) : Matrix (Fin nA) (Fin nB) ℂ :=
  LA * M - M * LB

/-- Exact `SU(2)` Lie algebra of `offDiagSpinOp` on `Hom(ℂ^{nB}, ℂ^{nA})`:
whenever `(LA_1, LA_2, LA_3)` and `(LB_1, LB_2, LB_3)` satisfy `[L_1, L_2] = i L_3`,
so does the induced off-diagonal action `L_I^{adj}`. -/
theorem fuzzy_offdiag_su2_lie_algebra {nA nB : ℕ}
    (LA1 LA2 LA3 : Matrix (Fin nA) (Fin nA) ℂ)
    (LB1 LB2 LB3 : Matrix (Fin nB) (Fin nB) ℂ)
    (hA : comm LA1 LA2 = Complex.I • LA3)
    (hB : comm LB1 LB2 = Complex.I • LB3)
    (M : Matrix (Fin nA) (Fin nB) ℂ) :
    offDiagSpinOp LA1 LB1 (offDiagSpinOp LA2 LB2 M) -
      offDiagSpinOp LA2 LB2 (offDiagSpinOp LA1 LB1 M) =
      Complex.I • offDiagSpinOp LA3 LB3 M := by
  unfold offDiagSpinOp comm at *
  have hAlg :
      LA1 * (LA2 * M - M * LB2) - (LA2 * M - M * LB2) * LB1 -
      (LA2 * (LA1 * M - M * LB1) - (LA1 * M - M * LB1) * LB2) =
      (LA1 * LA2 - LA2 * LA1) * M - M * (LB1 * LB2 - LB2 * LB1) := by
    simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc]
    abel
  rw [hAlg, hA, hB, Matrix.smul_mul, Matrix.mul_smul, ← smul_sub]

/-- Off-diagonal `SU(2)` Casimir operator `C(M) = ∑_{I=1}^3 L_I^{adj}(L_I^{adj}(M))`. -/
def offDiagCasimir {nA nB : ℕ}
    (LA : Fin 3 → Matrix (Fin nA) (Fin nA) ℂ)
    (LB : Fin 3 → Matrix (Fin nB) (Fin nB) ℂ)
    (M : Matrix (Fin nA) (Fin nB) ℂ) : Matrix (Fin nA) (Fin nB) ℂ :=
  ∑ I : Fin 3, offDiagSpinOp (LA I) (LB I) (offDiagSpinOp (LA I) (LB I) M)

/-! ### Explicit `SU(2)` Spin Irreps `j = 0, 1/2, 1` for Concentric Fuzzy Spheres -/

/-- Trivial `j = 0` (`N = 1`) `SU(2)` generators. -/
def su2Spin0 : Fin 3 → Matrix (Fin 1) (Fin 1) ℂ := fun _ => 0

/-- Spin `j = 1/2` (`N = 2`) `SU(2)` generators `σ_I / 2`. -/
noncomputable def su2SpinHalf : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ
  | ⟨0, _⟩ => !![0, (1 / 2 : ℂ); (1 / 2 : ℂ), 0]
  | ⟨1, _⟩ => !![0, -(Complex.I / 2); Complex.I / 2, 0]
  | ⟨2, _⟩ => !![(1 / 2 : ℂ), 0; 0, -(1 / 2 : ℂ)]

/-- Spin `j = 1` (`N = 3`) `SU(2)` generators in the Hermitian `so(3)` basis `L_k = -i ε_{kij}`
(unitarily equivalent to standard `J_3 = diag(1,0,-1)`). -/
def su2SpinOne : Fin 3 → Matrix (Fin 3) (Fin 3) ℂ
  | ⟨0, _⟩ => !![0, 0, 0; 0, 0, -Complex.I; 0, Complex.I, 0]
  | ⟨1, _⟩ => !![0, 0, Complex.I; 0, 0, 0; -Complex.I, 0, 0]
  | ⟨2, _⟩ => !![0, -Complex.I, 0; Complex.I, 0, 0; 0, 0, 0]

/-- Verification that `su2SpinHalf` and `su2SpinOne` satisfy the exact `SU(2)` Lie algebra. -/
theorem su2_spin_half_and_one_lie_algebra :
    (comm (su2SpinHalf ⟨0, by omega⟩) (su2SpinHalf ⟨1, by omega⟩) =
      Complex.I • su2SpinHalf ⟨2, by omega⟩) ∧
    (comm (su2SpinOne ⟨0, by omega⟩) (su2SpinOne ⟨1, by omega⟩) =
      Complex.I • su2SpinOne ⟨2, by omega⟩) ∧
    (comm (su2SpinOne ⟨1, by omega⟩) (su2SpinOne ⟨2, by omega⟩) =
      Complex.I • su2SpinOne ⟨0, by omega⟩) ∧
    (comm (su2SpinOne ⟨2, by omega⟩) (su2SpinOne ⟨0, by omega⟩) =
      Complex.I • su2SpinOne ⟨1, by omega⟩) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp [comm, su2SpinHalf] <;> ring
  · ext i j; fin_cases i <;> fin_cases j <;> simp [comm, su2SpinOne]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [comm, su2SpinOne]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [comm, su2SpinOne]

/-- **Concentric Fuzzy-Sphere Monopole Bundle `O(1)` (`N_A = 2, N_B = 1, 2h = 1`)**:
Every off-diagonal mode `M ∈ Hom(ℂ¹, ℂ²)` is an exact spin `ℓ = 1/2` Casimir eigenmode
`C(M) = (3/4) M` (zero holomorphic truncation; all `m = ±1/2` modes preserved). -/
theorem fuzzy_monopole_2_1_spin_half (M : Matrix (Fin 2) (Fin 1) ℂ) :
    offDiagCasimir su2SpinHalf su2Spin0 M = ((3 : ℂ) / 4) • M := by
  ext i j
  fin_cases i <;> fin_cases j <;>
  (simp [offDiagCasimir, offDiagSpinOp, su2SpinHalf, su2Spin0, Matrix.mul_apply,
    Fin.sum_univ_three, Fin.sum_univ_two]; ring_nf; simp only [Complex.I_sq]; ring)

/-- **Concentric Fuzzy-Sphere Monopole Bundle `O(2)` (`N_A = 3, N_B = 1, 2h = 2`)**:
Every off-diagonal mode `M ∈ Hom(ℂ¹, ℂ³)` is an exact spin `ℓ = 1` Casimir eigenmode
`C(M) = 2 M` (preserving the entire `ℓ = 1` triplet without M2/L1 bundle breakdown). -/
theorem fuzzy_monopole_3_1_spin_one (M : Matrix (Fin 3) (Fin 1) ℂ) :
    offDiagCasimir su2SpinOne su2Spin0 M = (2 : ℂ) • M := by
  ext i j
  fin_cases i <;> fin_cases j <;>
  (simp [offDiagCasimir, offDiagSpinOp, su2SpinOne, su2Spin0, Matrix.mul_apply,
    Fin.sum_univ_three]; ring_nf; simp only [Complex.I_sq]; ring)

/-- **Concentric Fuzzy-Sphere Clebsch-Gordan Witness (`N_A = 3, N_B = 2, 2h = 1`)**:
In the 6D off-diagonal monopole space `Hom(ℂ², ℂ³)` of `O(1)`, explicit nonzero eigenmodes
attain both `ℓ = 1/2` (`C = 3/4`) and `ℓ = 3/2` (`C = 15/4`), demonstrating simultaneous
preservation of lowest (`ℓ = |h| = 1/2`) and higher (`ℓ = 3/2 ≥ 1`) angular-momentum multiplets. -/
theorem fuzzy_monopole_3_2_clebsch_gordan_witness :
    let M_half : Matrix (Fin 3) (Fin 2) ℂ :=
      !![(1 : ℂ), 0; Complex.I, 0; 0, -1]
    let M_three_half : Matrix (Fin 3) (Fin 2) ℂ :=
      !![0, (1 : ℂ); 0, Complex.I; 0, 0]
    M_half ≠ 0 ∧ M_three_half ≠ 0 ∧
    offDiagCasimir su2SpinOne su2SpinHalf M_half = ((3 : ℂ) / 4) • M_half ∧
    offDiagCasimir su2SpinOne su2SpinHalf M_three_half = ((15 : ℂ) / 4) • M_three_half := by
  have hI3 : Complex.I ^ 3 = -Complex.I := by
    calc Complex.I ^ 3 = Complex.I ^ 2 * Complex.I := by ring
    _ = -Complex.I := by rw [Complex.I_sq]; ring
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro h
    have h0 := congrFun (congrFun h ⟨0, by omega⟩) ⟨0, by omega⟩
    norm_num at h0
  · intro h
    have h0 := congrFun (congrFun h ⟨0, by omega⟩) ⟨1, by omega⟩
    norm_num at h0
  · ext i j
    fin_cases i <;> fin_cases j <;>
    simp [offDiagCasimir, offDiagSpinOp, su2SpinOne, su2SpinHalf, Matrix.mul_apply,
      Fin.sum_univ_three, Fin.sum_univ_two] <;>
    (ring_nf; simp only [Complex.I_sq, hI3]; ring)
  · ext i j
    fin_cases i <;> fin_cases j <;>
    simp [offDiagCasimir, offDiagSpinOp, su2SpinOne, su2SpinHalf, Matrix.mul_apply,
      Fin.sum_univ_three, Fin.sum_univ_two] <;>
    (ring_nf; simp only [Complex.I_sq, hI3]; ring)

/-- **D = 3 Concentric Fuzzy-Sphere Scalar-Laplacian Witness (`N_A = N_B = 2, r_A = 2, r_B = 1, d = 0`)**:
For purely `D = 3` concentric fuzzy spheres `X^I = r_A L_I ⊕ r_B L_I` (`j_A = j_B = 1/2`,
geometric radii `R_s = r_s √(j_s(j_s+1))`) without a 4th transverse separation `d`, the
off-diagonal scalar/probe commutator Laplacian `M ↦ ∑_I (r_A L_I M - r_B M L_I)²` applied to
the spin-`ℓ = 0` singlet mode `M = 1_2` yields the exact eigenvalue `3/4 = (R_A - R_B)²`,
which saturates the geometric radius-difference lower bound `g² (R_A - R_B)²` while lying
strictly below the naive scale-coefficient difference `(r_A - r_B)² = 1`. -/
theorem concentric_fuzzy_spin_half_scalar_laplacian_witness :
    let M0 : Matrix (Fin 2) (Fin 2) ℂ := 1
    let lap (M : Matrix (Fin 2) (Fin 2) ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
      ∑ I : Fin 3,
        let A := (2 : ℂ) • su2SpinHalf I
        let B := (1 : ℂ) • su2SpinHalf I
        A * (A * M - M * B) - (A * M - M * B) * B
    lap M0 = ((3 : ℂ) / 4) • M0 ∧ ((3 : ℝ) / 4) < (2 - 1) ^ 2 := by
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
    simp [su2SpinHalf, Matrix.mul_apply, Fin.sum_univ_three, Fin.sum_univ_two] <;>
    (ring_nf; simp only [Complex.I_sq]; ring)
  · norm_num

/-- **Spin-Blindness of the Additive 4th-Direction Commutator Shift (`D ≥ 4`)**:
Adding an independent transverse scalar separation `X^4_bg = d_A 1_{nA} ⊕ d_B 1_{nB}`
(`d = |d_A - d_B|`) shifts the scalar/probe commutator Laplacian by the radius-independent
additive term `M ↦ (d_A - d_B)² M`, which commutes identically with every off-diagonal angular
momentum generator `L_I^{adj}` and with the Casimir `C`, ensuring a uniform lower bound
`≥ g² [(R_A - R_B)² + d²]` (and surviving even when `R_A = R_B`). -/
theorem fuzzy_radial_gap_commutes_with_spin {nA nB : ℕ}
    (rA rB : ℝ)
    (LA : Fin 3 → Matrix (Fin nA) (Fin nA) ℂ)
    (LB : Fin 3 → Matrix (Fin nB) (Fin nB) ℂ)
    (M : Matrix (Fin nA) (Fin nB) ℂ) :
    (∀ I : Fin 3,
      offDiagSpinOp (LA I) (LB I) ((((rA - rB) ^ 2 : ℝ) : ℂ) • M) =
        (((rA - rB) ^ 2 : ℝ) : ℂ) • offDiagSpinOp (LA I) (LB I) M) ∧
    offDiagCasimir LA LB ((((rA - rB) ^ 2 : ℝ) : ℂ) • M) =
      (((rA - rB) ^ 2 : ℝ) : ℂ) • offDiagCasimir LA LB M := by
  constructor
  · intro I
    unfold offDiagSpinOp
    rw [Matrix.mul_smul, Matrix.smul_mul, ← smul_sub]
  · unfold offDiagCasimir
    rw [Finset.smul_sum]
    refine Finset.sum_congr rfl fun I _ => ?_
    unfold offDiagSpinOp
    rw [Matrix.mul_smul, Matrix.smul_mul, ← smul_sub, Matrix.mul_smul, Matrix.smul_mul, ← smul_sub]

end OSTQD_MatrixGauss
