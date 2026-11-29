import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

/-!
# OSTQD_MatrixQRF_RS.ExactRSRigidity

Theorem 1(a) — Exact Self-Stable Instrument Rigidity (`ε = 0`) from
Cross-Perspective Consistency / Standard Repeatability + Linear CP Dynamics:

- Finite-dimensional CP branch `cpApply K ρ = ∑ α, K α * ρ * (K α)ᴴ` and its exact
  Hilbert–Schmidt dual `cpDual K X = ∑ α, (K α)ᴴ * X * K α`;
- **Frobenius Positivity & Cross-Branch Equivalence**: `cpApply K_y (cpApply K_x 1) = 0`
  if and only if every Kraus product vanishes (`∀ α β, K_y β * K_x α = 0`);
- **Automatic Range Orthogonality**: under trace preservation `∑_z E_z = 1`
  (`E_z = cpDual K_z 1`) and exact CPL / repeatability (`∀ x ≠ y, I_y ∘ I_x = 0`), every pair of
  distinct branches satisfies `E_x * K_x α = K_x α` and exact range orthogonality
  `(K_y β)ᴴ * K_x α = 0` (`x ≠ y`);
- **Exact RS-Rigidity Characterization (`I_x(ρ) = P_x Φ(ρ) P_x`)**: once orthogonal
  range projectors `{P_x}` capturing each branch's range and cross-branch absorption
  (`P_xᴴ = P_x`, `P_x P_y = 0`, `P_x K_x α = K_x α`, `K_y β P_x = 0` for `x ≠ y`) are fixed,
  every branch map and POVM effect is uniquely determined by `Φ` and `{P_x}`
  (`I_x(ρ) = P_x Φ(ρ) P_x`, `E_x = Φ†(P_x)`), `Φ` is block-diagonal across `{P_x}`,
  and every `P_x` is `Φ`-absorbing (`Φ(P_x ρ P_x) = P_x Φ(P_x ρ P_x) P_x`); conversely,
  any pairwise orthogonal `Φ`-absorbing block-diagonalizing projector family for a
  Kraus-represented channel `Φ = cpApply L` constructs an explicitly CP exact RS-instrument;
- **Coarse-Graining Non-Uniqueness**: on `ℂ³`, diagonal dephasing admits two inequivalent
  2-branch exact-CPL instruments (`{P₀, P₁+P₂}` vs `{P₁, P₀+P₂}`) disagreeing even under
  outcome relabeling (`IA0 P0 ≠ IB0 P0 ∧ IA0 P2 ≠ IB1 P2`);
- **Intra-Sector `U(r_x)` Inertness**: unitary Kraus re-mixing inside a single branch `x`
  leaves `I_x(ρ)` identically unchanged;
- **Two-Observer CPL Alignment**: if Observer 2 (`K_2`) is trace-preserving and self-CPL
  and obeys one-sided zero cross-contradiction (`I_y^(2) ∘ I_x^(1) = 0` for `x ≠ y`),
  their ranges are forced to be cross-orthogonal `(K_y^(2) β)ᴴ * K_x^(1) α = 0`, paired
  with the exact `sin² φ` misalignment contradiction formula on `ℂ²`.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixQRF_RS

/-- Squared Frobenius norm of a complex matrix `A`: `‖A‖_F² = ∑_{i,j} ‖A i j‖²`. -/
noncomputable def frobSq {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) : ℝ :=
  ∑ i : Fin d, ∑ j : Fin d, ‖A i j‖ ^ 2

/-- CP branch map `I(ρ) = ∑_α K_α ρ K_αᴴ`. -/
def cpApply {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ α : Fin r, K α * ρ * (K α)ᴴ

/-- Heisenberg dual CP map `I†(X) = ∑_α K_αᴴ X K_α`. -/
def cpDual {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (X : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ α : Fin r, (K α)ᴴ * X * K α

/-- Layer-1 non-selective channel `Φ(ρ) = ∑_x I_x(ρ)`. -/
def instSum {d M r : ℕ} (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ x : Fin M, cpApply (K x) ρ

/-- Dual of the Layer-1 channel `Φ†(X) = ∑_x I_x†(X)`. -/
def instDualSum {d M r : ℕ} (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (X : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ x : Fin M, cpDual (K x) X

/-- Real trace identity `(A * Aᴴ).trace.re = frobSq A`. -/
theorem trace_mul_conjTranspose_re_eq_frobSq {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) :
    (A * Aᴴ).trace.re = frobSq A := by
  unfold frobSq
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Complex.re_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  refine Finset.sum_congr rfl fun j _ => ?_
  have h : (A i j * star (A i j)).re = ‖A i j‖ ^ 2 := by
    rw [Complex.star_def, Complex.mul_conj, Complex.ofReal_re, Complex.normSq_eq_norm_sq]
  exact h

theorem trace_conjTranspose_mul_re_eq_frobSq {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) :
    (Aᴴ * A).trace.re = frobSq A := by
  rw [Matrix.trace_mul_comm]
  exact trace_mul_conjTranspose_re_eq_frobSq A

theorem frobSq_nonneg {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) : 0 ≤ frobSq A := by
  unfold frobSq
  exact Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem frobSq_eq_zero_iff {d : ℕ} (A : Matrix (Fin d) (Fin d) ℂ) :
    frobSq A = 0 ↔ A = 0 := by
  constructor
  · intro h
    unfold frobSq at h
    ext i j
    have h1 : ∀ a ∈ (Finset.univ : Finset (Fin d)), ∑ b : Fin d, ‖A a b‖ ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun a _ => Finset.sum_nonneg fun b _ => sq_nonneg _)).mp h
    have h2 := h1 i (Finset.mem_univ i)
    have h3 : ∀ b ∈ (Finset.univ : Finset (Fin d)), ‖A i b‖ ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun b _ => sq_nonneg _)).mp h2
    have h4 := h3 j (Finset.mem_univ j)
    exact norm_eq_zero.mp (sq_eq_zero_iff.mp h4)
  · intro h
    subst h
    simp [frobSq]

/-- Exact Hilbert–Schmidt duality `Tr(X * cpApply K ρ) = Tr(cpDual K X * ρ)`. -/
theorem trace_cpApply_eq_trace_cpDual {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ) (X ρ : Matrix (Fin d) (Fin d) ℂ) :
    (X * cpApply K ρ).trace = (cpDual K X * ρ).trace := by
  unfold cpApply cpDual
  rw [Matrix.mul_sum, Matrix.sum_mul, Matrix.trace_sum, Matrix.trace_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  calc (X * (K α * ρ * (K α)ᴴ)).trace
      = ((X * K α * ρ) * (K α)ᴴ).trace := by simp only [Matrix.mul_assoc]
    _ = ((K α)ᴴ * (X * K α * ρ)).trace := Matrix.trace_mul_comm _ _
    _ = (((K α)ᴴ * X * K α) * ρ).trace := by simp only [Matrix.mul_assoc]

/-- Hermiticity of the POVM effect `E = cpDual K 1`. -/
theorem cpDual_one_isHermitian {d r : ℕ} (K : Fin r → Matrix (Fin d) (Fin d) ℂ) :
    (cpDual K 1)ᴴ = cpDual K 1 := by
  unfold cpDual
  rw [Matrix.conjTranspose_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  simp

/-- **Theorem 1(a.1) — Cross-Branch Vanishing iff All Kraus Products Vanish**:
`cpApply K_y (cpApply K_x 1) = 0 ↔ ∀ α β, K_y β * K_x α = 0`. -/
theorem cross_branch_zero_iff_kraus_prod_zero {d r : ℕ}
    (Kx Ky : Fin r → Matrix (Fin d) (Fin d) ℂ) :
    cpApply Ky (cpApply Kx 1) = 0 ↔ ∀ α β : Fin r, Ky β * Kx α = 0 := by
  constructor
  · intro hZero α β
    have htr : (cpApply Ky (cpApply Kx 1)).trace.re = 0 := by
      rw [hZero]; simp
    have hsum : (cpApply Ky (cpApply Kx 1)).trace.re =
        ∑ β' : Fin r, ∑ α' : Fin r, frobSq (Ky β' * Kx α') := by
      unfold cpApply
      simp only [Matrix.mul_one, Matrix.mul_sum, Matrix.sum_mul, Matrix.trace_sum, Complex.re_sum]
      refine Finset.sum_congr rfl fun β' _ => ?_
      refine Finset.sum_congr rfl fun α' _ => ?_
      have hrew : Ky β' * (Kx α' * (Kx α')ᴴ) * (Ky β')ᴴ =
          (Ky β' * Kx α') * (Ky β' * Kx α')ᴴ := by
        simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
      rw [hrew, trace_mul_conjTranspose_re_eq_frobSq]
    rw [hsum] at htr
    have hβ : ∑ α' : Fin r, frobSq (Ky β * Kx α') = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ =>
        Finset.sum_nonneg fun _ _ => frobSq_nonneg _)).mp htr β (Finset.mem_univ β)
    have hα : frobSq (Ky β * Kx α) = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun _ _ => frobSq_nonneg _)).mp hβ α (Finset.mem_univ α)
    exact (frobSq_eq_zero_iff _).mp hα
  · intro hProd
    unfold cpApply
    simp only [Matrix.mul_one, Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_eq_zero fun β _ => Finset.sum_eq_zero fun α _ => ?_
    have hrew : Ky β * (Kx α * (Kx α)ᴴ) * (Ky β)ᴴ =
        (Ky β * Kx α) * (Ky β * Kx α)ᴴ := by
      simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [hrew, hProd α β, Matrix.zero_mul]

/-- **Theorem 1(a.2) — Automatic Range Orthogonality & Eigen-Effect Lock from CPL**:
If `∑_z cpDual (K z) 1 = 1` (trace preservation) and `∀ x ≠ y, cpApply (K y) (cpApply (K x) 1) = 0`
(common-future CPL), then:
1. `E_y * K_x α = 0` for all `y ≠ x`;
2. `E_x * K_x α = K_x α` for all `x, α`;
3. **Pairwise range orthogonality**: `(K_y β)ᴴ * K_x α = 0` for all `x ≠ y, α, β`. -/
theorem rs_automatic_range_orthogonality {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hTP : instDualSum K 1 = 1)
    (hRS : ∀ x y : Fin M, x ≠ y → cpApply (K y) (cpApply (K x) 1) = 0) :
    (∀ x y : Fin M, x ≠ y → ∀ α : Fin r, cpDual (K y) 1 * K x α = 0) ∧
    (∀ x : Fin M, ∀ α : Fin r, cpDual (K x) 1 * K x α = K x α) ∧
    (∀ x y : Fin M, x ≠ y → ∀ α β : Fin r, (K y β)ᴴ * K x α = 0) := by
  have hProd : ∀ x y : Fin M, x ≠ y → ∀ α β : Fin r, K y β * K x α = 0 :=
    fun x y hne => (cross_branch_zero_iff_kraus_prod_zero (K x) (K y)).mp (hRS x y hne)
  have h1 : ∀ x y : Fin M, x ≠ y → ∀ α : Fin r, cpDual (K y) 1 * K x α = 0 := by
    intro x y hne α
    unfold cpDual
    rw [Matrix.sum_mul]
    refine Finset.sum_eq_zero fun β _ => ?_
    rw [Matrix.mul_one, Matrix.mul_assoc, hProd x y hne α β, Matrix.mul_zero]
  have h2 : ∀ x : Fin M, ∀ α : Fin r, cpDual (K x) 1 * K x α = K x α := by
    intro x α
    have hsum : (∑ z : Fin M, cpDual (K z) 1) * K x α = K x α := by
      change instDualSum K 1 * K x α = K x α
      rw [hTP, Matrix.one_mul]
    rw [Matrix.sum_mul] at hsum
    have hsingle : ∑ z : Fin M, cpDual (K z) 1 * K x α = cpDual (K x) 1 * K x α := by
      refine Finset.sum_eq_single x ?_ ?_
      · intro z _ hzx; exact h1 x z hzx.symm α
      · intro hx; exact absurd (Finset.mem_univ x) hx
    rw [← hsingle, hsum]
  have h3 : ∀ x y : Fin M, x ≠ y → ∀ α β : Fin r, (K y β)ᴴ * K x α = 0 := by
    intro x y hne α β
    calc (K y β)ᴴ * K x α
        = (K y β)ᴴ * (cpDual (K x) 1 * K x α) := by rw [h2 x α]
      _ = ((K y β)ᴴ * cpDual (K x) 1) * K x α := by rw [Matrix.mul_assoc]
      _ = (cpDual (K x) 1 * K y β)ᴴ * K x α := by
            rw [Matrix.conjTranspose_mul, cpDual_one_isHermitian]
      _ = (0 : Matrix (Fin d) (Fin d) ℂ)ᴴ * K x α := by rw [h1 y x hne.symm β]
      _ = 0 := by simp
  exact ⟨h1, h2, h3⟩

/-- **Theorem 1(a.3) — Exact RS-Rigidity Theorem (Forward Algebraic Reconstruction)**:
Given pairwise orthogonal Hermitian range projectors `{P_x}` capturing each branch's range
(`P_x * K_x α = K_x α`) and cross-branch absorption (`K_y β * P_x = 0` for `x ≠ y`, derived
in finite dimensions from `rs_automatic_range_orthogonality` via spectral range projection):
1. Unique branch form `cpApply (K x) ρ = P_x * instSum K ρ * P_x` for ALL `ρ`;
2. Output block-diagonality `P_x * instSum K ρ * P_y = 0` for all `x ≠ y`;
3. Unique POVM derivation `cpDual (K x) 1 = instDualSum K (P_x)`;
4. Exact `Φ`-absorption `instSum K (P_x * ρ * P_x) = P_x * instSum K (P_x * ρ * P_x) * P_x`. -/
theorem exact_rs_rigidity_forward {d M r : ℕ}
    (K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (P : Fin M → Matrix (Fin d) (Fin d) ℂ)
    (hPh : ∀ x, (P x)ᴴ = P x)
    (hPorth : ∀ x y, x ≠ y → P x * P y = 0)
    (hRange : ∀ x α, P x * K x α = K x α)
    (hAbsorbK : ∀ x y, x ≠ y → ∀ β, K y β * P x = 0) :
    (∀ x ρ, cpApply (K x) ρ = P x * instSum K ρ * P x) ∧
    (∀ x y ρ, x ≠ y → P x * instSum K ρ * P y = 0) ∧
    (∀ x, cpDual (K x) 1 = instDualSum K (P x)) ∧
    (∀ x ρ, instSum K (P x * ρ * P x) = P x * instSum K (P x * ρ * P x) * P x) := by
  have hKH : ∀ x α, (K x α)ᴴ * P x = (K x α)ᴴ := by
    intro x α
    have h := congrArg Matrix.conjTranspose (hRange x α)
    rw [Matrix.conjTranspose_mul, hPh] at h; exact h
  have hPoff : ∀ x y, x ≠ y → ∀ β, P x * K y β = 0 := by
    intro x y hne β
    calc P x * K y β = P x * (P y * K y β) := by rw [hRange y β]
      _ = (P x * P y) * K y β := by rw [Matrix.mul_assoc]
      _ = 0 := by rw [hPorth x y hne, Matrix.zero_mul]
  have hForm : ∀ x ρ, cpApply (K x) ρ = P x * instSum K ρ * P x := by
    intro x ρ
    unfold instSum
    rw [Matrix.mul_sum, Matrix.sum_mul]
    rw [Finset.sum_eq_single x]
    · unfold cpApply
      rw [Matrix.mul_sum, Matrix.sum_mul]
      refine Finset.sum_congr rfl fun α _ => ?_
      calc K x α * ρ * (K x α)ᴴ
          = (P x * K x α) * ρ * ((K x α)ᴴ * P x) := by rw [hRange x α, hKH x α]
        _ = P x * (K x α * ρ * (K x α)ᴴ) * P x := by simp only [Matrix.mul_assoc]
    · intro y _ hyx
      unfold cpApply
      rw [Matrix.mul_sum, Matrix.sum_mul]
      refine Finset.sum_eq_zero fun β _ => ?_
      have h0 : P x * (K y β * ρ * (K y β)ᴴ) * P x = (P x * K y β) * ρ * (K y β)ᴴ * P x := by
        simp only [Matrix.mul_assoc]
      rw [h0, hPoff x y hyx.symm β]; simp
    · intro hx; exact absurd (Finset.mem_univ x) hx
  have hBlk : ∀ x y ρ, x ≠ y → P x * instSum K ρ * P y = 0 := by
    intro x y ρ hne
    unfold instSum
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_eq_zero fun z _ => ?_
    unfold cpApply
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_eq_zero fun α _ => ?_
    by_cases hzx : z = x
    · subst hzx
      have hky : (K z α)ᴴ * P y = 0 := by
        have h := congrArg Matrix.conjTranspose (hPoff y z hne.symm α)
        rw [Matrix.conjTranspose_mul, hPh, Matrix.conjTranspose_zero] at h; exact h
      calc P z * (K z α * ρ * (K z α)ᴴ) * P y
          = P z * K z α * ρ * ((K z α)ᴴ * P y) := by simp only [Matrix.mul_assoc]
        _ = 0 := by rw [hky, Matrix.mul_zero]
    · calc P x * (K z α * ρ * (K z α)ᴴ) * P y
          = (P x * K z α) * ρ * (K z α)ᴴ * P y := by simp only [Matrix.mul_assoc]
        _ = 0 := by rw [hPoff x z (Ne.symm hzx) α]; simp
  have hPOVM : ∀ x, cpDual (K x) 1 = instDualSum K (P x) := by
    intro x
    unfold instDualSum
    rw [Finset.sum_eq_single x]
    · unfold cpDual
      refine Finset.sum_congr rfl fun α _ => ?_
      rw [Matrix.mul_one, Matrix.mul_assoc, hRange x α]
    · intro y _ hyx
      unfold cpDual
      refine Finset.sum_eq_zero fun β _ => ?_
      rw [Matrix.mul_assoc, hPoff x y hyx.symm β, Matrix.mul_zero]
    · intro hx; exact absurd (Finset.mem_univ x) hx
  have hAbs : ∀ x ρ, instSum K (P x * ρ * P x) = P x * instSum K (P x * ρ * P x) * P x := by
    intro x ρ
    rw [← hForm x (P x * ρ * P x)]
    unfold instSum
    rw [Finset.sum_eq_single x]
    · intro y _ hyx
      unfold cpApply
      refine Finset.sum_eq_zero fun β _ => ?_
      calc K y β * (P x * ρ * P x) * (K y β)ᴴ
          = (K y β * P x) * ρ * P x * (K y β)ᴴ := by simp only [Matrix.mul_assoc]
        _ = 0 := by rw [hAbsorbK x y hyx.symm β]; simp
    · intro hx; exact absurd (Finset.mem_univ x) hx
  exact ⟨hForm, hBlk, hPOVM, hAbs⟩

/-- **Theorem 1(a.4) — Exact RS-Rigidity Theorem (Constructive CP Converse)**:
Conversely, for ANY Kraus-represented CP map `Φ = cpApply L` and ANY pairwise orthogonal
Hermitian projector family `{P_x}` (`P_xᴴ = P_x`, `P_x P_y = 0` for `x ≠ y`) that
block-diagonalizes `Φ` (`∑_x P_x Φ(ρ) P_x = Φ(ρ)`) and satisfies `Φ`-absorption
(`Φ(P_x ρ P_x) = P_x Φ(P_x ρ P_x) P_x`), the explicitly CP branches `K_x α := P_x * L α`
satisfy:
1. `cpApply (K x) ρ = P_x * cpApply L ρ * P_x` (explicit CP realization of `P_x Φ(·) P_x`);
2. `instSum K ρ = cpApply L ρ` (unraveling of `Φ`);
3. Exact CPL `cpApply (K y) (cpApply (K x) ρ) = 0` for all `x ≠ y` and all `ρ`
   (derived from `Φ`-absorption and projector orthogonality). -/
theorem exact_rs_rigidity_converse {d M r : ℕ}
    (L : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (P : Fin M → Matrix (Fin d) (Fin d) ℂ)
    (hPh : ∀ x, (P x)ᴴ = P x)
    (hPorth : ∀ x y, x ≠ y → P x * P y = 0)
    (hBlk : ∀ ρ, ∑ x : Fin M, P x * cpApply L ρ * P x = cpApply L ρ)
    (hAbsorb : ∀ x ρ, cpApply L (P x * ρ * P x) = P x * cpApply L (P x * ρ * P x) * P x) :
    let K : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ := fun x α => P x * L α
    (∀ x ρ, cpApply (K x) ρ = P x * cpApply L ρ * P x) ∧
    (∀ ρ, instSum K ρ = cpApply L ρ) ∧
    (∀ x y : Fin M, x ≠ y → ∀ ρ, cpApply (K y) (cpApply (K x) ρ) = 0) := by
  dsimp only
  have hCP : ∀ x ρ, cpApply (fun α => P x * L α) ρ = P x * cpApply L ρ * P x := by
    intro x ρ
    unfold cpApply
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun α _ => ?_
    simp only [Matrix.conjTranspose_mul, hPh, Matrix.mul_assoc]
  have hSum : ∀ ρ, instSum (fun x α => P x * L α) ρ = cpApply L ρ := by
    intro ρ
    unfold instSum
    simp_rw [hCP]
    exact hBlk ρ
  have hCPL : ∀ x y : Fin M, x ≠ y → ∀ ρ,
      cpApply (fun α => P y * L α) (cpApply (fun α => P x * L α) ρ) = 0 := by
    intro x y hne ρ
    rw [hCP x ρ, hCP y, hAbsorb x (cpApply L ρ)]
    calc P y * (P x * cpApply L (P x * cpApply L ρ * P x) * P x) * P y
        = (P y * P x) * cpApply L (P x * cpApply L ρ * P x) * P x * P y := by
            simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hPorth y x hne.symm]; simp
  exact ⟨hCP, hSum, hCPL⟩

/-- **Theorem 1(a.5) — Intra-Branch `U(r)` Unitary Kraus Inertness**:
Any unitary re-mixing `K'_α = ∑_β U_{αβ} K_β` (`Uᴴ U = 1`) inside a fixed branch `x`
leaves `cpApply K' ρ = cpApply K ρ` identically unchanged for every `ρ`. -/
theorem intra_branch_kraus_unitary_invariant {d r : ℕ}
    (K : Fin r → Matrix (Fin d) (Fin d) ℂ) (U : Matrix (Fin r) (Fin r) ℂ)
    (hU : Uᴴ * U = 1) (ρ : Matrix (Fin d) (Fin d) ℂ) :
    cpApply (fun α => ∑ β : Fin r, U α β • K β) ρ = cpApply K ρ := by
  unfold cpApply
  have hterm : ∀ α : Fin r,
      (∑ β : Fin r, U α β • K β) * ρ * (∑ γ : Fin r, U α γ • K γ)ᴴ =
      ∑ β : Fin r, ∑ γ : Fin r, (star (U α γ) * U α β) • (K β * ρ * (K γ)ᴴ) := by
    intro α
    rw [Matrix.conjTranspose_sum, Matrix.sum_mul, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun β _ => ?_
    rw [Matrix.mul_sum]
    refine Finset.sum_congr rfl fun γ _ => ?_
    simp [Matrix.conjTranspose_smul, smul_smul, mul_comm]
  simp_rw [hterm]
  rw [Finset.sum_comm]
  have hswap : ∑ β : Fin r, ∑ α : Fin r, ∑ γ : Fin r,
      (star (U α γ) * U α β) • (K β * ρ * (K γ)ᴴ) =
      ∑ β : Fin r, ∑ γ : Fin r,
        (∑ α : Fin r, star (U α γ) * U α β) • (K β * ρ * (K γ)ᴴ) := by
    refine Finset.sum_congr rfl fun β _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun γ _ => ?_
    rw [Finset.sum_smul]
  rw [hswap]
  refine Finset.sum_congr rfl fun β _ => ?_
  rw [Finset.sum_eq_single β]
  · have hdiag : (∑ α : Fin r, star (U α β) * U α β) = 1 := by
      have h := congrFun (congrFun hU β) β
      simpa [Matrix.mul_apply, Matrix.conjTranspose_apply] using h
    rw [hdiag, one_smul]
  · intro γ _ hγβ
    have hoff : (∑ α : Fin r, star (U α γ) * U α β) = 0 := by
      have h := congrFun (congrFun hU γ) β
      simpa [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply, hγβ] using h
    rw [hoff, zero_smul]
  · intro hβ; exact absurd (Finset.mem_univ β) hβ

/-- **Theorem 1(a.6) — Two-Observer CPL Forced Cross-Range Orthogonality**:
If Observer 1 (`K₁`) and Observer 2 (`K₂`, trace-preserving and self-CPL) share a
common causal future with zero cross-observer contradiction (`I_y^(2) ∘ I_x^(1) = 0`
for all `x ≠ y`), then every outcome range of Observer 1 is strictly orthogonal to
every distinct outcome range of Observer 2: `(K₂ y β)ᴴ * K₁ x α = 0` (`x ≠ y`). -/
theorem two_observer_cpl_cross_orthogonality {d M r : ℕ}
    (K1 K2 : Fin M → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hTP2 : instDualSum K2 1 = 1)
    (hRS2 : ∀ x y : Fin M, x ≠ y → cpApply (K2 y) (cpApply (K2 x) 1) = 0)
    (h12 : ∀ x y : Fin M, x ≠ y → cpApply (K2 y) (cpApply (K1 x) 1) = 0) :
    ∀ x y : Fin M, x ≠ y → ∀ α β : Fin r, (K2 y β)ᴴ * K1 x α = 0 := by
  have hP12 : ∀ x y, x ≠ y → ∀ α β, K2 y β * K1 x α = 0 :=
    fun x y hne => (cross_branch_zero_iff_kraus_prod_zero (K1 x) (K2 y)).mp (h12 x y hne)
  have hSelf2 := rs_automatic_range_orthogonality K2 hTP2 hRS2
  have hE2_kill1 : ∀ x y, x ≠ y → ∀ α, cpDual (K2 y) 1 * K1 x α = 0 := by
    intro x y hne α
    unfold cpDual
    rw [Matrix.sum_mul]
    refine Finset.sum_eq_zero fun β _ => ?_
    rw [Matrix.mul_one, Matrix.mul_assoc, hP12 x y hne α β, Matrix.mul_zero]
  intro x y hne α β
  calc (K2 y β)ᴴ * K1 x α
      = (cpDual (K2 y) 1 * K2 y β)ᴴ * K1 x α := by rw [hSelf2.2.1 y β]
    _ = (K2 y β)ᴴ * (cpDual (K2 y) 1 * K1 x α) := by
          rw [Matrix.conjTranspose_mul, cpDual_one_isHermitian, Matrix.mul_assoc]
    _ = (K2 y β)ᴴ * 0 := by rw [hE2_kill1 x y hne α]
    _ = 0 := Matrix.mul_zero _

/-- **Theorem 1(a.7) — Two-Observer CPL Exact `sin² φ` Misalignment Penalty for Rank-1 PVMs on `ℂ²`**:
If Observer 1 performs the rank-1 projective (PVM) measurement `{P₀, P₁}` and Observer 2
performs the rotated rank-1 PVM `{Q₀, Q₁}` misaligned by angle `φ`, the joint cross-observer
contradiction probability on `|0⟩⟨0|` is identically `sin² φ` (vanishing iff `sin φ = 0`). -/
theorem two_observer_cpl_misalignment_sin_sq (φ : ℝ) :
    let P0 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![1, 0]
    let P1 : Matrix (Fin 2) (Fin 2) ℂ := Matrix.diagonal ![0, 1]
    let U : Matrix (Fin 2) (Fin 2) ℂ :=
      !![(Real.cos φ : ℂ), -(Real.sin φ : ℂ); (Real.sin φ : ℂ), (Real.cos φ : ℂ)]
    let Q1 := U * P1 * Uᴴ
    (Q1 * (P0 * P0 * P0ᴴ) * Q1ᴴ).trace.re = (Real.sin φ) ^ 2 := by
  dsimp only
  set c : ℝ := Real.cos φ
  set s : ℝ := Real.sin φ
  have hcs : c ^ 2 + s ^ 2 = 1 := Real.cos_sq_add_sin_sq φ
  have hQ1 : (!![(c : ℂ), -(s : ℂ); (s : ℂ), (c : ℂ)] * Matrix.diagonal ![0, 1] *
      !![(c : ℂ), -(s : ℂ); (s : ℂ), (c : ℂ)]ᴴ) =
      !![((s * s : ℝ) : ℂ), -((s * c : ℝ) : ℂ);
         -((c * s : ℝ) : ℂ), ((c * c : ℝ) : ℂ)] := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.vecMul, dotProduct,
        Fin.sum_univ_two]
  have hP0 : (Matrix.diagonal ![1, 0] * Matrix.diagonal ![1, 0] *
      (Matrix.diagonal ![1, 0] : Matrix (Fin 2) (Fin 2) ℂ)ᴴ) = Matrix.diagonal ![1, 0] := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]
  rw [hQ1, hP0]
  simp [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Matrix.vecMul, dotProduct, Fin.sum_univ_two]
  nlinarith [hcs]

/-- **Theorem 1(a.8) — Coarse-Graining Non-Uniqueness Without Fineness/Projector Fixing**:
On `ℂ³`, the same diagonal dephasing channel `Φ(ρ) = P₀ ρ P₀ + P₁ ρ P₁ + P₂ ρ P₂` admits two
distinct 2-branch exact-CPL instruments (`{P₀, P₁+P₂}` vs `{P₁, P₀+P₂}`) that both sum to `Φ`
and both satisfy exact CPL (`I_y ∘ I_x = 0`), yet disagree on input `P₀` (`I_A,0(P₀) ≠ I_B,0(P₀)`).
Thus Layer 1 (`Φ`) fixes branches uniquely only once the support projectors `{P_x}` (or the
minimal projections of the Abelian output-commutant algebra `C(Φ)` below) are specified. -/
theorem exact_cpl_coarse_graining_nonunique :
    let P0 : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![1, 0, 0]
    let P1 : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![0, 1, 0]
    let P2 : Matrix (Fin 3) (Fin 3) ℂ := Matrix.diagonal ![0, 0, 1]
    let Φ := fun ρ : Matrix (Fin 3) (Fin 3) ℂ => P0 * ρ * P0 + P1 * ρ * P1 + P2 * ρ * P2
    let IA0 := fun ρ : Matrix (Fin 3) (Fin 3) ℂ => P0 * ρ * P0
    let IA1 := fun ρ : Matrix (Fin 3) (Fin 3) ℂ => P1 * ρ * P1 + P2 * ρ * P2
    let IB0 := fun ρ : Matrix (Fin 3) (Fin 3) ℂ => P1 * ρ * P1
    let IB1 := fun ρ : Matrix (Fin 3) (Fin 3) ℂ => P0 * ρ * P0 + P2 * ρ * P2
    (∀ ρ, IA0 ρ + IA1 ρ = Φ ρ) ∧
    (∀ ρ, IB0 ρ + IB1 ρ = Φ ρ) ∧
    (∀ ρ, IA1 (IA0 ρ) = 0 ∧ IA0 (IA1 ρ) = 0) ∧
    (∀ ρ, IB1 (IB0 ρ) = 0 ∧ IB0 (IB1 ρ) = 0) ∧
    IA0 P0 ≠ IB0 P0 ∧ IA0 P2 ≠ IB1 P2 := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro ρ; abel
  · intro ρ; abel
  · intro ρ
    constructor <;> (ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.diagonal_apply])
  · intro ρ
    constructor <;> (ext i j; fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.diagonal_apply])
  · intro h
    have h00 := congrFun (congrFun h 0) 0
    simp [Matrix.mul_apply, Matrix.diagonal_apply] at h00
  · intro h
    have h22 := congrFun (congrFun h 2) 2
    simp [Matrix.mul_apply, Matrix.diagonal_apply] at h22

/-- **Theorem 1(a.9) — Constructive Abelianness of the Exact-CPL Output-Commutant Algebra `C(Φ)`**:
On the output support space `R = supp(Φ(1))` where `Ψ = Φ|_{B(R)}` is trace-preserving
(`cpDual L 1 = 1`), any two operators `P, Q ∈ C(Φ)` that commute with every Kraus operator `L_α`
and with every channel output `Ψ(X)` necessarily commute with each other (`P * Q = Q * P`).
Hence `C(Φ)` is automatically Abelian, so in finite dimension its minimal projections canonically
define the unique finest exact-CPL decomposition of `Φ` (and all other exact-CPL decompositions
are coarse-grainings thereof). -/
theorem exact_cpl_output_commutant_abelian {d r : ℕ}
    (L : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (P Q : Matrix (Fin d) (Fin d) ℂ)
    (hTP : cpDual L 1 = 1)
    (hPL : ∀ α : Fin r, P * L α = L α * P)
    (hQL : ∀ α : Fin r, Q * L α = L α * Q)
    (hPout : ∀ X : Matrix (Fin d) (Fin d) ℂ, P * cpApply L X = cpApply L X * P) :
    P * Q = Q * P := by
  set C : Matrix (Fin d) (Fin d) ℂ := P * Q - Q * P
  have hCL : ∀ α : Fin r, C * L α = L α * C := by
    intro α
    simp only [C, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_assoc, hPL α, hQL α]
    rw [← Matrix.mul_assoc P, hPL α, Matrix.mul_assoc, ← Matrix.mul_assoc Q, hQL α, Matrix.mul_assoc]
  have hDualC : cpDual L C = C := by
    unfold cpDual
    have hstep : ∑ α : Fin r, (L α)ᴴ * C * L α = (∑ α : Fin r, (L α)ᴴ * L α) * C := by
      rw [Matrix.sum_mul]
      refine Finset.sum_congr rfl fun α _ => ?_
      rw [Matrix.mul_assoc, hCL α, ← Matrix.mul_assoc]
    rw [hstep]
    have hTP' : ∑ α : Fin r, (L α)ᴴ * L α = 1 := by
      simpa only [cpDual, Matrix.mul_one] using hTP
    rw [hTP', Matrix.one_mul]
  have hTrZero : ∀ X : Matrix (Fin d) (Fin d) ℂ, (X * C).trace = 0 := by
    intro X
    calc (X * C).trace
        = (X * cpDual L C).trace := by rw [hDualC]
      _ = (cpDual L C * X).trace := Matrix.trace_mul_comm _ _
      _ = (C * cpApply L X).trace := (trace_cpApply_eq_trace_cpDual L C X).symm
      _ = (P * (Q * cpApply L X)).trace - (Q * (P * cpApply L X)).trace := by
            simp only [C, Matrix.sub_mul, Matrix.trace_sub, Matrix.mul_assoc]
      _ = (P * (Q * cpApply L X)).trace - (Q * (cpApply L X * P)).trace := by rw [hPout X]
      _ = (P * (Q * cpApply L X)).trace - (P * (Q * cpApply L X)).trace := by
            congr 1
            rw [← Matrix.mul_assoc Q, Matrix.trace_mul_comm (Q * cpApply L X) P]
      _ = 0 := sub_self _
  have hfrob : frobSq C = 0 := by
    rw [← trace_conjTranspose_mul_re_eq_frobSq, hTrZero Cᴴ]
    simp
  have hCzero : C = 0 := (frobSq_eq_zero_iff C).mp hfrob
  exact sub_eq_zero.mp hCzero

end OSTQD_MatrixQRF_RS
