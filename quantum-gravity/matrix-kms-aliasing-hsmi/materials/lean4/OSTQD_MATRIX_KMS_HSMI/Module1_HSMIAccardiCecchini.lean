import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_MATRIX_KMS_HSMI.Module1_HSMIAccardiCecchini

Machine-checked algebraic, analytic, and operator-theoretic cores for single-trace thermal GNS
half-sided modular inclusions (`(-)`-HSMI) and the modified Accardi-Cecchini theorem:

1. **KMS Symmetric/Antisymmetric Weight Identities**:
   Exact fluctuation-dissipation relations `G_anti(ω) = tanh(βω/2) G_sym(ω)`, hyperbolic
   positivity, and spectral reconstruction from KMS detailed balance `S(-ω) = exp(-βω) S(ω)`.
2. **Real-Subspace Isometry and Symplectic Decomposition**:
   On the discrete thermal frequency-space GNS representation, real-subspace vectors
   (`φ(-ω) = conj(φ(ω))`) satisfy an exact inner-product isometry onto `L²(G_sym)` for the
   real part and an antisymmetric symplectic pairing with `G_anti` for the imaginary part.
3. **One-Particle Tomita-Takesaki Algebraic Cores**:
   - Frequency-space thermal KMS core with modular operator `(Δ₁ φ)(ω) = exp(-βω) φ(ω)` and
     anti-unitary modular conjugation `(J₁ φ)(ω) = exp(-βω/2) conj(φ(-ω))` certifying
     `J₁² = I`, `S₁ = J₁ Δ₁^{1/2}`, `J₁ Δ₁ J₁ = Δ₁⁻¹`, anti-unitarity, and
     `⟨S₁ φ, S₁ ψ⟩_S = ⟨ψ, Δ₁ φ⟩_S`.
   - Finite-dimensional Gram-matrix real-subspace core `Δ = G⁻¹ conj(G)` certifying
     `G`-self-adjointness, `G`-positivity, `conj(Δ) Δ = I`, `J² = I`, `S = J R`, anti-unitarity,
     and `J Δ J = Δ⁻¹`.
4. **`(-)`-HSMI Compression Direction, Borchers Bracket Structure, and Finite-Dimensional No-Go**:
   Exact future half-line `(-)`-HSMI compression equivalence `t ≤ 0`, Borchers Lie bracket
   relations, nilpotent first-order shift truncation, the **finite-dimensional no-go theorem**
   (`Tr(G) = 0 ∧ G ⪰ 0 → G = 0`, proving that finite-dimensional matrix algebras `Mat_n(ℂ)`
   cannot host any nontrivial exact positive-semidefinite Borchers commutator), and
   `J_N J_M = U(2a)`. Whereas Parts 2–3 certify true antilinear conjugation via `starRingEnd ℂ`,
   Parts 4–6 adopt the finite-dimensional complex-linear Hermitian involution matrix model
   (`j² = I`, `jᴴ = j` in `Mat_n(ℂ)`) to isolate the matrix-algebraic conjugation structure
   (as distinguished from infinite-dimensional antilinear Tomita conjugations).
5. **Modified Accardi-Cecchini Theorem and Nested Two-Observer Compatibility**:
   In the finite-dimensional complex-linear Hermitian involution matrix model (`jN, jM ∈ Mat_n(ℂ)`),
   under cyclic projection `e_N = I`, `V = J_N J_M` is unitary and `E_AC(A) = V A Vᴴ` is an
   injective unital `⋆`-homomorphism with identically vanishing multiplicativity defect
   `D_mult ≡ 0` (contrasted with an explicit `2 × 2` non-cyclic projection witness where
   `D_mult ≠ 0`). The genuine Takesaki obstruction witness is the unnormalized fixed-point defect
   `fixedPointDefect V v = ‖V v - v‖₂² > 0 ↔ V v ≠ v` (coinciding with the normalized defect
   `D_fix(v) = ‖V v - v‖₂² / ‖v‖₂²` on unit vectors `‖v‖₂ = 1`). In nested two-observer
   compatibility, `kOuter` represents the already-compressed outer modular Hamiltonian
   `Q_{N₁ ↪ M}ᴴ K_M Q_{N₁ ↪ M}` on the intermediate subspace `ℋ_{N₁}`, giving exact additive
   telescoping `G_{02} = Pᴴ G_{01} P + G_{12} ⪰ 0` and multi-step shift composition
   `J₂ J₀ = U(2(a₁ + a₂))`.
6. **Normalized Hardy-Space Outer Function Phase**:
   Verification that the normalized outer function `Φ_+(z) = -(z + i)⁻²` satisfies the canonical
   Poisson-Schwarz normalization `Φ_+(i) = 1 / 4 > 0` (correcting the `-1` phase of `+(z + i)⁻²`),
   stays positive real on the entire upper imaginary axis, preserves the boundary modulus
   `|Φ_+(ω)| = (ω² + 1)⁻¹`, is zero-free on the closed upper half-plane, and obeys the
   Hermitian-reality reflection symmetry `Φ_+(-conj z) = conj (Φ_+ z)`.
-/

open scoped BigOperators Matrix ComplexOrder
open Complex Matrix

namespace OSTQD_MATRIX_KMS_HSMI

/-! ### Part 1: KMS Weight Identities -/

/-- Symmetrized KMS spectral weight `G_sym(ω) = (S(ω) + S(-ω)) / 2`. -/
noncomputable def kmsSymWeight (S : ℝ → ℝ) (ω : ℝ) : ℝ :=
  (S ω + S (-ω)) / 2

/-- Antisymmetrized KMS spectral weight `G_anti(ω) = (S(ω) - S(-ω)) / 2`. -/
noncomputable def kmsAntiWeight (S : ℝ → ℝ) (ω : ℝ) : ℝ :=
  (S ω - S (-ω)) / 2

private lemma tanh_half_eq_exp_ratio (x : ℝ) :
    Real.tanh (x / 2) = (1 - Real.exp (-x)) / (1 + Real.exp (-x)) := by
  rw [Real.tanh_eq_sinh_div_cosh, Real.sinh_eq, Real.cosh_eq]
  have hpos : 0 < Real.exp (x / 2) := Real.exp_pos (x / 2)
  have hne : Real.exp (x / 2) ≠ 0 := ne_of_gt hpos
  have hden1 : Real.exp (x / 2) + Real.exp (-(x / 2)) ≠ 0 := by positivity
  have hden2 : 1 + Real.exp (-x) ≠ 0 := by positivity
  have hexp_mul : Real.exp (x / 2) * Real.exp (-x) = Real.exp (-(x / 2)) := by
    rw [← Real.exp_add]
    congr 1
    ring
  field_simp [hden1, hden2]
  have h1 :
      (Real.exp (x / 2) - Real.exp (-(x / 2))) * (1 + Real.exp (-x)) =
      (Real.exp (x / 2) + Real.exp (-(x / 2))) * (1 - Real.exp (-x)) := by
    calc
      (Real.exp (x / 2) - Real.exp (-(x / 2))) * (1 + Real.exp (-x))
          = Real.exp (x / 2) + Real.exp (x / 2) * Real.exp (-x) -
            Real.exp (-(x / 2)) - Real.exp (-(x / 2)) * Real.exp (-x) := by ring
      _ = Real.exp (x / 2) - Real.exp (-(x / 2)) * Real.exp (-x) := by rw [hexp_mul]; ring
      _ = (Real.exp (x / 2) + Real.exp (-(x / 2))) * (1 - Real.exp (-x)) := by
          have : Real.exp (x / 2) * Real.exp (-x) = Real.exp (-(x / 2)) := hexp_mul
          nlinarith
  linarith

private lemma tanh_sq_sub_one_eq_inv_cosh_sq (x : ℝ) :
    1 - (Real.tanh x) ^ 2 = (Real.cosh x)⁻¹ ^ 2 := by
  rw [Real.tanh_eq_sinh_div_cosh]
  have hcosh_ne : Real.cosh x ≠ 0 := ne_of_gt (Real.cosh_pos x)
  have hident : Real.cosh x ^ 2 - Real.sinh x ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq x
  field_simp [hcosh_ne]
  linarith

/-- Exact KMS symmetric/antisymmetric weight identities, fluctuation-dissipation relation,
    spectral reconstruction, hyperbolic positivity, and strict dominance `|G_anti| < G_sym`. -/
theorem kms_weight_fdr_and_hyperbolic_identities
    (β : ℝ) (S : ℝ → ℝ) (hKMS : ∀ ω : ℝ, S (-ω) = Real.exp (-β * ω) * S ω) (ω : ℝ) :
    (kmsSymWeight S (-ω) = kmsSymWeight S ω) ∧
    (kmsAntiWeight S (-ω) = -kmsAntiWeight S ω) ∧
    ((1 - Real.exp (-β * ω)) / (1 + Real.exp (-β * ω)) = Real.tanh (β * ω / 2)) ∧
    (kmsAntiWeight S ω = Real.tanh (β * ω / 2) * kmsSymWeight S ω) ∧
    (S ω = (1 + Real.tanh (β * ω / 2)) * kmsSymWeight S ω ∧
     S (-ω) = (1 - Real.tanh (β * ω / 2)) * kmsSymWeight S ω) ∧
    (1 - (Real.tanh (β * ω / 2)) ^ 2 = (Real.cosh (β * ω / 2))⁻¹ ^ 2 ∧
     0 < 1 - (Real.tanh (β * ω / 2)) ^ 2) ∧
    (0 < β → ω ≠ 0 → 0 < S ω →
      0 < ω * Real.tanh (β * ω / 2) ∧
      0 < kmsSymWeight S ω ∧
      |kmsAntiWeight S ω| < kmsSymWeight S ω) := by
  have htanh : (1 - Real.exp (-β * ω)) / (1 + Real.exp (-β * ω)) = Real.tanh (β * ω / 2) := by
    have h := tanh_half_eq_exp_ratio (β * ω)
    have hneg : -(β * ω) = -β * ω := by ring
    rw [hneg] at h
    exact h.symm
  have hden : 1 + Real.exp (-β * ω) ≠ 0 := by positivity
  have hsym_eq : kmsSymWeight S ω = (1 + Real.exp (-β * ω)) / 2 * S ω := by
    unfold kmsSymWeight
    rw [hKMS ω]
    ring
  have hanti_eq : kmsAntiWeight S ω = (1 - Real.exp (-β * ω)) / 2 * S ω := by
    unfold kmsAntiWeight
    rw [hKMS ω]
    ring
  have hfdr : kmsAntiWeight S ω = Real.tanh (β * ω / 2) * kmsSymWeight S ω := by
    rw [hanti_eq, hsym_eq, ← htanh]
    field_simp [hden]
  have hrec1 : S ω = (1 + Real.tanh (β * ω / 2)) * kmsSymWeight S ω := by
    have : kmsSymWeight S ω + kmsAntiWeight S ω = S ω := by
      unfold kmsSymWeight kmsAntiWeight; ring
    linarith [hfdr]
  have hrec2 : S (-ω) = (1 - Real.tanh (β * ω / 2)) * kmsSymWeight S ω := by
    have : kmsSymWeight S ω - kmsAntiWeight S ω = S (-ω) := by
      unfold kmsSymWeight kmsAntiWeight; ring
    linarith [hfdr]
  have hsech : 1 - (Real.tanh (β * ω / 2)) ^ 2 = (Real.cosh (β * ω / 2))⁻¹ ^ 2 :=
    tanh_sq_sub_one_eq_inv_cosh_sq (β * ω / 2)
  have hsech_pos : 0 < 1 - (Real.tanh (β * ω / 2)) ^ 2 := by
    rw [hsech]
    exact sq_pos_of_pos (inv_pos.mpr (Real.cosh_pos _))
  refine ⟨?_, ?_, htanh, hfdr, ⟨hrec1, hrec2⟩, ⟨hsech, hsech_pos⟩, ?_⟩
  · unfold kmsSymWeight; rw [neg_neg]; ring
  · unfold kmsAntiWeight; rw [neg_neg]; ring
  · intro hβ hω hS
    have hsym_pos : 0 < kmsSymWeight S ω := by
      rw [hsym_eq]
      have : 0 < 1 + Real.exp (-β * ω) := by positivity
      positivity
    have hprod_pos : 0 < ω * Real.tanh (β * ω / 2) := by
      rw [← htanh]
      have hden_pos : 0 < 1 + Real.exp (-β * ω) := by positivity
      rcases lt_or_gt_of_ne hω with hω_neg | hω_pos
      · have hexp_gt : 1 < Real.exp (-β * ω) := by
          rw [Real.one_lt_exp_iff]
          nlinarith
        have hnum_neg : 1 - Real.exp (-β * ω) < 0 := by linarith
        have hfrac_neg : (1 - Real.exp (-β * ω)) / (1 + Real.exp (-β * ω)) < 0 :=
          div_neg_of_neg_of_pos hnum_neg hden_pos
        exact mul_pos_of_neg_of_neg hω_neg hfrac_neg
      · have hexp_lt : Real.exp (-β * ω) < 1 := by
          rw [Real.exp_lt_one_iff]
          nlinarith
        have hnum_pos : 0 < 1 - Real.exp (-β * ω) := by linarith
        have hfrac_pos : 0 < (1 - Real.exp (-β * ω)) / (1 + Real.exp (-β * ω)) :=
          div_pos hnum_pos hden_pos
        exact mul_pos hω_pos hfrac_pos
    have habs_tanh : |Real.tanh (β * ω / 2)| < 1 := by
      have hsq : (Real.tanh (β * ω / 2)) ^ 2 < 1 := by linarith
      rw [← sq_abs] at hsq
      nlinarith [abs_nonneg (Real.tanh (β * ω / 2))]
    have habs_anti : |kmsAntiWeight S ω| < kmsSymWeight S ω := by
      rw [hfdr, abs_mul, abs_of_pos hsym_pos]
      nlinarith
    exact ⟨hprod_pos, hsym_pos, habs_anti⟩

/-! ### Part 2: Weighted Frequency-Space Real-Subspace Isometry and Tomita-Takesaki Core -/

/-- Weighted complex inner product `⟨φ, ψ⟩_S = ∑_k conj(φ_k) ψ_k S_k` on discrete frequency space. -/
def weightedInner {n : ℕ} (S : Fin n → ℝ) (φ ψ : Fin n → ℂ) : ℂ :=
  ∑ k : Fin n, starRingEnd ℂ (φ k) * ψ k * (S k : ℂ)

private lemma sum_involution_reindex {n : ℕ} {α : Type*} [AddCommMonoid α]
    (ι : Fin n → Fin n) (hInv : ∀ k, ι (ι k) = k) (f : Fin n → α) :
    ∑ k : Fin n, f (ι k) = ∑ k : Fin n, f k := by
  let e : Fin n ≃ Fin n :=
    { toFun := ι
      invFun := ι
      left_inv := hInv
      right_inv := hInv }
  exact Equiv.sum_comp e f

/-- Real-subspace isometry and symplectic decomposition on discrete KMS frequency space:
    on the Hermitian real subspace `φ(ι k) = conj(φ k)`, `Re ⟨φ, ψ⟩_S = ⟨φ, ψ⟩_{G_sym}` is
    purely real (yielding the exact norm isometry `‖φ‖_S² = ‖φ‖_{G_sym}²`), while the imaginary
    part equals the antisymmetric symplectic pairing `⟨φ, ψ⟩_{G_anti}`. -/
theorem kms_real_subspace_isometry_and_symplectic {n : ℕ}
    (ι : Fin n → Fin n) (hInv : ∀ k, ι (ι k) = k)
    (S : Fin n → ℝ) (φ ψ : Fin n → ℂ)
    (hφ : ∀ k, starRingEnd ℂ (φ (ι k)) = φ k)
    (hψ : ∀ k, starRingEnd ℂ (ψ (ι k)) = ψ k) :
    let gsym : Fin n → ℝ := fun k => (S k + S (ι k)) / 2
    let ganti : Fin n → ℝ := fun k => (S k - S (ι k)) / 2
    (weightedInner gsym φ ψ = ((weightedInner gsym φ ψ).re : ℂ)) ∧
    ((weightedInner S φ ψ).re = (weightedInner gsym φ ψ).re) ∧
    (weightedInner S φ ψ = weightedInner gsym φ ψ + weightedInner ganti φ ψ) ∧
    (((weightedInner S φ ψ).im : ℂ) * Complex.I = weightedInner ganti φ ψ) ∧
    (weightedInner S φ φ = ((∑ k : Fin n, Complex.normSq (φ k) * gsym k : ℝ) : ℂ)) ∧
    ((weightedInner S ψ φ).re = (weightedInner S φ ψ).re ∧
     (weightedInner S ψ φ).im = -(weightedInner S φ ψ).im ∧
     weightedInner ganti ψ φ = -weightedInner ganti φ ψ) := by
  intro gsym ganti
  have hconj_S : starRingEnd ℂ (weightedInner S φ ψ) =
      ∑ k : Fin n, starRingEnd ℂ (φ k) * ψ k * (S (ι k) : ℂ) := by
    unfold weightedInner
    rw [map_sum]
    have hreidx :
        ∑ k : Fin n, starRingEnd ℂ (starRingEnd ℂ (φ k) * ψ k * (S k : ℂ)) =
        ∑ k : Fin n, starRingEnd ℂ (starRingEnd ℂ (φ (ι k)) * ψ (ι k) * (S (ι k) : ℂ)) :=
      (sum_involution_reindex ι hInv _).symm
    rw [hreidx]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [map_mul, Complex.conj_ofReal, RingHomCompTriple.comp_apply, RingHom.id_apply]
    have hφk : φ (ι k) = starRingEnd ℂ (φ k) := by
      have := congrArg (starRingEnd ℂ) (hφ k)
      simpa using this
    have hψk : starRingEnd ℂ (ψ (ι k)) = ψ k := hψ k
    rw [hφk, hψk]
  have hsplit : weightedInner S φ ψ = weightedInner gsym φ ψ + weightedInner ganti φ ψ := by
    unfold weightedInner
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    dsimp only [gsym, ganti]
    push_cast
    ring
  have hsym_avg : weightedInner gsym φ ψ =
      (weightedInner S φ ψ + starRingEnd ℂ (weightedInner S φ ψ)) / 2 := by
    rw [hconj_S]
    unfold weightedInner
    rw [← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun k _ => ?_
    dsimp only [gsym]
    push_cast
    ring
  have hanti_avg : weightedInner ganti φ ψ =
      (weightedInner S φ ψ - starRingEnd ℂ (weightedInner S φ ψ)) / 2 := by
    rw [hconj_S]
    unfold weightedInner
    rw [← Finset.sum_sub_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun k _ => ?_
    dsimp only [ganti]
    push_cast
    ring
  have hsym_real_val : weightedInner gsym φ ψ = ((weightedInner S φ ψ).re : ℂ) := by
    rw [hsym_avg, Complex.add_conj]
    push_cast
    ring
  have hsym_re : (weightedInner S φ ψ).re = (weightedInner gsym φ ψ).re := by
    rw [hsym_real_val]
    simp
  have hsym_pure : weightedInner gsym φ ψ = ((weightedInner gsym φ ψ).re : ℂ) := by
    rw [← hsym_re, hsym_real_val]
  have hanti_im : ((weightedInner S φ ψ).im : ℂ) * Complex.I = weightedInner ganti φ ψ := by
    rw [hanti_avg, Complex.sub_conj]
    push_cast
    ring
  have hnorm_iso :
      weightedInner S φ φ = ((∑ k : Fin n, Complex.normSq (φ k) * gsym k : ℝ) : ℂ) := by
    have hself_real : starRingEnd ℂ (weightedInner S φ φ) = weightedInner S φ φ := by
      unfold weightedInner
      rw [map_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      simp only [map_mul, Complex.conj_ofReal, RingHomCompTriple.comp_apply, RingHom.id_apply]
      ring
    have hconj_self : starRingEnd ℂ (weightedInner S φ φ) =
        ∑ k : Fin n, starRingEnd ℂ (φ k) * φ k * (S (ι k) : ℂ) := by
      unfold weightedInner
      rw [map_sum]
      have hreidx :
          ∑ k : Fin n, starRingEnd ℂ (starRingEnd ℂ (φ k) * φ k * (S k : ℂ)) =
          ∑ k : Fin n, starRingEnd ℂ (starRingEnd ℂ (φ (ι k)) * φ (ι k) * (S (ι k) : ℂ)) :=
        (sum_involution_reindex ι hInv _).symm
      rw [hreidx]
      refine Finset.sum_congr rfl fun k _ => ?_
      simp only [map_mul, Complex.conj_ofReal, RingHomCompTriple.comp_apply, RingHom.id_apply]
      have hφk : φ (ι k) = starRingEnd ℂ (φ k) := by
        have := congrArg (starRingEnd ℂ) (hφ k)
        simpa using this
      simp [hφk]
    have havg : weightedInner S φ φ =
        (weightedInner S φ φ + starRingEnd ℂ (weightedInner S φ φ)) / 2 := by
      rw [hself_real]; ring
    rw [havg, hconj_self]
    unfold weightedInner
    rw [← Finset.sum_add_distrib, Finset.sum_div, Complex.ofReal_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    have hns : starRingEnd ℂ (φ k) * φ k = (Complex.normSq (φ k) : ℂ) := by
      rw [mul_comm, Complex.mul_conj]
    dsimp only [gsym]
    rw [Complex.ofReal_mul]
    push_cast
    rw [← hns]
    ring
  have hHerm_inner : weightedInner S ψ φ = starRingEnd ℂ (weightedInner S φ ψ) := by
    unfold weightedInner
    rw [map_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [map_mul, Complex.conj_ofReal, RingHomCompTriple.comp_apply, RingHom.id_apply]
    ring
  have hre_sym : (weightedInner S ψ φ).re = (weightedInner S φ ψ).re := by
    rw [hHerm_inner]; simp
  have him_anti : (weightedInner S ψ φ).im = -(weightedInner S φ ψ).im := by
    rw [hHerm_inner]; simp
  have hganti_anti : weightedInner ganti ψ φ = -weightedInner ganti φ ψ := by
    have hHerm_ganti : weightedInner ganti ψ φ = starRingEnd ℂ (weightedInner ganti φ ψ) := by
      unfold weightedInner
      rw [map_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      simp only [map_mul, Complex.conj_ofReal, RingHomCompTriple.comp_apply, RingHom.id_apply]
      ring
    rw [hHerm_ganti, ← hanti_im]
    simp only [map_mul, Complex.conj_ofReal, Complex.conj_I]
    ring
  exact ⟨hsym_pure, hsym_re, hsplit, hanti_im, hnorm_iso, ⟨hre_sym, him_anti, hganti_anti⟩⟩

/-- Frequency-space discrete one-particle Tomita-Takesaki modular algebra core:
    under `S(ι k) = exp(-β ω_k) S_k` and `ω(ι k) = -ω_k`, the modular operator
    `(Δ₁ φ)_k = exp(-β ω_k) φ_k`, anti-unitary modular conjugation
    `(J₁ φ)_k = exp(-β ω_k / 2) conj(φ_{ι k})`, and Tomita involution `(S₁ φ)_k = conj(φ_{ι k})`
    satisfy every one-particle Tomita-Takesaki identity exactly. -/
theorem kms_one_particle_frequency_tomita_takesaki {n : ℕ}
    (β : ℝ) (ι : Fin n → Fin n) (hInv : ∀ k, ι (ι k) = k)
    (ω S : Fin n → ℝ)
    (hOdd : ∀ k, ω (ι k) = -ω k)
    (hKMS : ∀ k, S (ι k) = Real.exp (-β * ω k) * S k)
    (hPos : ∀ k, 0 < S k) :
    let Δ₁ : (Fin n → ℂ) → (Fin n → ℂ) := fun φ k => (Real.exp (-β * ω k) : ℂ) * φ k
    let Δ₁Half : (Fin n → ℂ) → (Fin n → ℂ) := fun φ k => (Real.exp (-β * ω k / 2) : ℂ) * φ k
    let Δ₁Inv : (Fin n → ℂ) → (Fin n → ℂ) := fun φ k => (Real.exp (β * ω k) : ℂ) * φ k
    let J₁ : (Fin n → ℂ) → (Fin n → ℂ) :=
      fun φ k => (Real.exp (-β * ω k / 2) : ℂ) * starRingEnd ℂ (φ (ι k))
    let S₁ : (Fin n → ℂ) → (Fin n → ℂ) := fun φ k => starRingEnd ℂ (φ (ι k))
    (∀ φ, J₁ (J₁ φ) = φ) ∧
    (∀ φ, S₁ (S₁ φ) = φ) ∧
    (∀ φ, J₁ (Δ₁Half φ) = S₁ φ) ∧
    (∀ φ, J₁ (Δ₁ (J₁ φ)) = Δ₁Inv φ) ∧
    (∀ φ ψ, weightedInner S (J₁ φ) (J₁ ψ) = weightedInner S ψ φ) ∧
    (∀ φ ψ, weightedInner S (S₁ φ) (S₁ ψ) = weightedInner S ψ (Δ₁ φ)) ∧
    (∀ φ, φ ≠ 0 → 0 < (weightedInner S φ (Δ₁ φ)).re) := by
  intro Δ₁ Δ₁Half Δ₁Inv J₁ S₁
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro φ
    funext k
    dsimp only [J₁]
    rw [map_mul, Complex.conj_ofReal, hInv k, hOdd k]
    simp only [RingHomCompTriple.comp_apply, RingHom.id_apply]
    rw [← mul_assoc, ← Complex.ofReal_mul, ← Real.exp_add]
    have hzero : -β * ω k / 2 + -β * -ω k / 2 = 0 := by ring
    rw [hzero, Real.exp_zero, Complex.ofReal_one, one_mul]
  · intro φ
    funext k
    dsimp only [S₁]
    rw [hInv k]
    simp
  · intro φ
    funext k
    dsimp only [J₁, Δ₁Half, S₁]
    rw [map_mul, Complex.conj_ofReal, hOdd k, ← mul_assoc, ← Complex.ofReal_mul, ← Real.exp_add]
    have hzero : -β * ω k / 2 + -β * -ω k / 2 = 0 := by ring
    rw [hzero, Real.exp_zero, Complex.ofReal_one, one_mul]
  · intro φ
    funext k
    dsimp only [J₁, Δ₁, Δ₁Inv]
    rw [map_mul, map_mul, Complex.conj_ofReal, Complex.conj_ofReal, hInv k, hOdd k]
    simp only [RingHomCompTriple.comp_apply, RingHom.id_apply]
    rw [← mul_assoc, ← mul_assoc, ← Complex.ofReal_mul, ← Complex.ofReal_mul,
        ← Real.exp_add, ← Real.exp_add]
    have hexp : -β * ω k / 2 + -β * -ω k + -β * -ω k / 2 = β * ω k := by ring
    rw [hexp]
  · intro φ ψ
    unfold weightedInner
    have hreidx := (sum_involution_reindex ι hInv
      (fun k => starRingEnd ℂ (J₁ φ k) * J₁ ψ k * (S k : ℂ))).symm
    rw [hreidx]
    refine Finset.sum_congr rfl fun k _ => ?_
    dsimp only [J₁]
    rw [map_mul, Complex.conj_ofReal, hInv k, hOdd k, hKMS k]
    simp only [RingHomCompTriple.comp_apply, RingHom.id_apply]
    have hexp_cancel :
        Real.exp (-β * -ω k / 2) * Real.exp (-β * -ω k / 2) * Real.exp (-β * ω k) = 1 := by
      rw [← Real.exp_add, ← Real.exp_add]
      have : -β * -ω k / 2 + -β * -ω k / 2 + -β * ω k = 0 := by ring
      rw [this, Real.exp_zero]
    calc
      (Real.exp (-β * -ω k / 2) : ℂ) * φ k *
          ((Real.exp (-β * -ω k / 2) : ℂ) * starRingEnd ℂ (ψ k)) *
          ((Real.exp (-β * ω k) * S k : ℝ) : ℂ)
          = starRingEnd ℂ (ψ k) * φ k *
              ((Real.exp (-β * -ω k / 2) * Real.exp (-β * -ω k / 2) *
                Real.exp (-β * ω k) : ℝ) : ℂ) * (S k : ℂ) := by push_cast; ring
      _ = starRingEnd ℂ (ψ k) * φ k * (S k : ℂ) := by
            rw [hexp_cancel, Complex.ofReal_one, mul_one]
  · intro φ ψ
    unfold weightedInner
    have hreidx := (sum_involution_reindex ι hInv
      (fun k => starRingEnd ℂ (S₁ φ k) * S₁ ψ k * (S k : ℂ))).symm
    rw [hreidx]
    refine Finset.sum_congr rfl fun k _ => ?_
    dsimp only [S₁, Δ₁]
    rw [hInv k, hKMS k]
    simp only [RingHomCompTriple.comp_apply, RingHom.id_apply]
    push_cast
    ring
  · intro φ hφ
    have hex : ∃ k : Fin n, φ k ≠ 0 := by
      by_contra hall
      push Not at hall
      exact hφ (funext hall)
    rcases hex with ⟨k₀, hk₀⟩
    have hre : (weightedInner S φ (Δ₁ φ)).re =
        ∑ k : Fin n, Complex.normSq (φ k) * Real.exp (-β * ω k) * S k := by
      unfold weightedInner
      rw [Complex.re_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      dsimp only [Δ₁]
      have hns : starRingEnd ℂ (φ k) * φ k = (Complex.normSq (φ k) : ℂ) := by
        rw [mul_comm, Complex.mul_conj]
      have hterm :
          starRingEnd ℂ (φ k) * ((Real.exp (-β * ω k) : ℂ) * φ k) * (S k : ℂ) =
          ((Complex.normSq (φ k) * Real.exp (-β * ω k) * S k : ℝ) : ℂ) := by
        rw [Complex.ofReal_mul, Complex.ofReal_mul, ← hns]
        ring
      rw [hterm, Complex.ofReal_re]
    rw [hre]
    refine Finset.sum_pos' (fun k _ => ?_) ⟨k₀, Finset.mem_univ k₀, ?_⟩
    · have h1 : 0 ≤ Complex.normSq (φ k) := Complex.normSq_nonneg (φ k)
      have h2 : 0 ≤ Real.exp (-β * ω k) := le_of_lt (Real.exp_pos _)
      have h3 : 0 ≤ S k := le_of_lt (hPos k)
      positivity
    · have h1 : 0 < Complex.normSq (φ k₀) := Complex.normSq_pos.mpr hk₀
      have h2 : 0 < Real.exp (-β * ω k₀) := Real.exp_pos _
      have h3 : 0 < S k₀ := hPos k₀
      positivity

/-! ### Part 3: Finite-Dimensional Gram-Matrix One-Particle Tomita-Takesaki Core -/

/-- Sesquilinear inner product `⟨u, v⟩_G = uᴴ G v` defined by a Gram matrix `G`. -/
def gramInner {n : ℕ} (G : Matrix (Fin n) (Fin n) ℂ) (u v : Fin n → ℂ) : ℂ :=
  dotProduct (star u) (G.mulVec v)

private lemma matrix_map_conj_mul {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℂ) :
    (A * B).map (starRingEnd ℂ) = A.map (starRingEnd ℂ) * B.map (starRingEnd ℂ) := by
  ext i j
  simp only [Matrix.map_apply, Matrix.mul_apply, map_sum, map_mul]

private lemma matrix_map_conj_one {n : ℕ} :
    (1 : Matrix (Fin n) (Fin n) ℂ).map (starRingEnd ℂ) = 1 := by
  ext i j
  by_cases h : i = j
  · subst h; simp
  · simp [Matrix.one_apply_ne h]

private lemma matrix_map_conj_conjTranspose {n : ℕ} (A : Matrix (Fin n) (Fin n) ℂ) :
    (A.map (starRingEnd ℂ))ᴴ = Aᵀ := by
  ext i j
  simp [Matrix.conjTranspose_apply]

private lemma gramInner_mulVec_left {n : ℕ} (G X : Matrix (Fin n) (Fin n) ℂ) (u v : Fin n → ℂ) :
    gramInner G (X.mulVec u) v = dotProduct (star u) ((Xᴴ * G).mulVec v) := by
  unfold gramInner
  rw [Matrix.star_mulVec, ← Matrix.dotProduct_mulVec, Matrix.mulVec_mulVec]

private lemma mulVec_conj {n : ℕ} (A : Matrix (Fin n) (Fin n) ℂ) (u : Fin n → ℂ) :
    (fun i => starRingEnd ℂ ((A.mulVec u) i)) =
    (A.map (starRingEnd ℂ)).mulVec (fun i => starRingEnd ℂ (u i)) := by
  funext i
  simp only [Matrix.mulVec, dotProduct, map_sum, map_mul, Matrix.map_apply]

/-- Finite-dimensional Gram-matrix one-particle Tomita-Takesaki algebraic core:
    for any Hermitian positive-definite Gram matrix `G` with inverse `Ginv`, the modular operator
    `Δ = G⁻¹ conj(G)` is `G`-self-adjoint and strictly `G`-positive-definite with
    `conj(Δ) Δ = 1`, and for any `G`-self-adjoint square root `R` of `Δ` obeying `conj(R) R = 1`,
    the anti-linear conjugation `J u = R conj(u)` satisfies `J² = I`, `S = J R`, anti-unitarity
    `⟨J u, J v⟩_G = ⟨v, u⟩_G`, and `J Δ J = Δ⁻¹`. -/
theorem gram_one_particle_tomita_takesaki_core {n : ℕ}
    (G Ginv R : Matrix (Fin n) (Fin n) ℂ)
    (hGHerm : G.IsHermitian)
    (hGPos : ∀ u : Fin n → ℂ, u ≠ 0 → 0 < (gramInner G u u).re)
    (hGinvL : Ginv * G = 1) (hGinvR : G * Ginv = 1)
    (hRsq : R * R = Ginv * G.map (starRingEnd ℂ))
    (hRsa : G * R = Rᴴ * G)
    (hRinv : R.map (starRingEnd ℂ) * R = 1) :
    let Δ : Matrix (Fin n) (Fin n) ℂ := Ginv * G.map (starRingEnd ℂ)
    let J : (Fin n → ℂ) → (Fin n → ℂ) := fun u => R.mulVec (fun i => starRingEnd ℂ (u i))
    let S : (Fin n → ℂ) → (Fin n → ℂ) := fun u i => starRingEnd ℂ (u i)
    (G * Δ = Δᴴ * G) ∧
    (∀ u v, gramInner G (Δ.mulVec u) v = gramInner G u (Δ.mulVec v)) ∧
    (∀ u, u ≠ 0 → 0 < (gramInner G u (Δ.mulVec u)).re) ∧
    (Δ.map (starRingEnd ℂ) * Δ = 1) ∧
    (∀ u, J (J u) = u) ∧
    (∀ u, J (R.mulVec u) = S u) ∧
    (∀ u v, gramInner G (J u) (J v) = gramInner G v u) ∧
    (∀ u, Δ.mulVec (J (Δ.mulVec (J u))) = u) ∧
    (let G₀ : Matrix (Fin 2) (Fin 2) ℂ :=
        !![((5 / 4 : ℝ) : ℂ), ((3 / 4 : ℝ) : ℂ) * Complex.I;
           -(((3 / 4 : ℝ) : ℂ) * Complex.I), ((5 / 4 : ℝ) : ℂ)]
     let R₀ : Matrix (Fin 2) (Fin 2) ℂ := G₀.map (starRingEnd ℂ)
     G₀ ≠ R₀ ∧ G₀.IsHermitian ∧
     (∀ u : Fin 2 → ℂ, u ≠ 0 → 0 < (gramInner G₀ u u).re) ∧
     R₀ * G₀ = 1 ∧ G₀ * R₀ = 1 ∧
     R₀ * R₀ = R₀ * G₀.map (starRingEnd ℂ) ∧
     G₀ * R₀ = R₀ᴴ * G₀ ∧
     R₀.map (starRingEnd ℂ) * R₀ = 1 ∧
     R₀ * R₀ ≠ 1) := by
  intro Δ J S
  have hGbarHerm : (G.map (starRingEnd ℂ))ᴴ = G.map (starRingEnd ℂ) := by
    rw [matrix_map_conj_conjTranspose]
    ext i j
    have h := congr_fun (congr_fun hGHerm j) i
    simpa [Matrix.conjTranspose_apply, Matrix.transpose_apply] using h.symm
  have hGΔ : G * Δ = G.map (starRingEnd ℂ) := by
    dsimp only [Δ]
    rw [← Matrix.mul_assoc, hGinvR, Matrix.one_mul]
  have hΔsa : G * Δ = Δᴴ * G := by
    calc
      G * Δ = G.map (starRingEnd ℂ) := hGΔ
      _ = (G.map (starRingEnd ℂ))ᴴ := hGbarHerm.symm
      _ = (G * Δ)ᴴ := by rw [hGΔ]
      _ = Δᴴ * Gᴴ := Matrix.conjTranspose_mul G Δ
      _ = Δᴴ * G := by rw [hGHerm.eq]
  have hGinvBar : Ginv.map (starRingEnd ℂ) * G.map (starRingEnd ℂ) = 1 := by
    rw [← matrix_map_conj_mul, hGinvL, matrix_map_conj_one]
  have hGbarGinvBar : G.map (starRingEnd ℂ) * Ginv.map (starRingEnd ℂ) = 1 := by
    rw [← matrix_map_conj_mul, hGinvR, matrix_map_conj_one]
  have hΔbarΔ : Δ.map (starRingEnd ℂ) * Δ = 1 := by
    dsimp only [Δ]
    rw [matrix_map_conj_mul]
    have hGG : (G.map (starRingEnd ℂ)).map (starRingEnd ℂ) = G := by
      ext i j; simp
    rw [hGG]
    calc
      (Ginv.map (starRingEnd ℂ) * G) * (Ginv * G.map (starRingEnd ℂ))
          = Ginv.map (starRingEnd ℂ) * ((G * Ginv) * G.map (starRingEnd ℂ)) := by
              simp only [Matrix.mul_assoc]
      _ = Ginv.map (starRingEnd ℂ) * G.map (starRingEnd ℂ) := by rw [hGinvR, Matrix.one_mul]
      _ = 1 := hGinvBar
  have hΔ_self_adj : ∀ u v, gramInner G (Δ.mulVec u) v = gramInner G u (Δ.mulVec v) := by
    intro u v
    unfold gramInner
    have hL : dotProduct (star (Δ.mulVec u)) (G.mulVec v) =
        dotProduct (star u) ((Δᴴ * G).mulVec v) := by
      simpa [gramInner] using gramInner_mulVec_left G Δ u v
    rw [hL, ← hΔsa, Matrix.mulVec_mulVec]
  have hgram_conj : ∀ u v : Fin n → ℂ,
      dotProduct (star u) ((G.map (starRingEnd ℂ)).mulVec v) = gramInner G (S v) (S u) := by
    intro u v
    unfold gramInner
    simp only [S, dotProduct, Matrix.mulVec, Pi.star_apply, Complex.star_def, Matrix.map_apply]
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    have hHerm_ij : G j i = starRingEnd ℂ (G i j) := by
      have h := congr_fun (congr_fun hGHerm j) i
      simpa [Matrix.conjTranspose_apply] using h.symm
    rw [hHerm_ij]
    simp only [RingHomCompTriple.comp_apply, RingHom.id_apply]
    ring
  have hΔ_pos : ∀ u, u ≠ 0 → 0 < (gramInner G u (Δ.mulVec u)).re := by
    intro u hu
    have hSu_ne : S u ≠ 0 := by
      intro h0
      apply hu
      funext i
      have hi := congr_fun h0 i
      dsimp only [S] at hi
      have := congrArg (starRingEnd ℂ) hi
      simpa using this
    have heq : gramInner G u (Δ.mulVec u) = gramInner G (S u) (S u) := by
      unfold gramInner
      rw [Matrix.mulVec_mulVec, hGΔ]
      exact hgram_conj u u
    rw [heq]
    exact hGPos (S u) hSu_ne
  have hΔΔbar : Δ * Δ.map (starRingEnd ℂ) = 1 := by
    dsimp only [Δ]
    rw [matrix_map_conj_mul]
    have hGG : (G.map (starRingEnd ℂ)).map (starRingEnd ℂ) = G := by ext i j; simp
    rw [hGG]
    calc
      (Ginv * G.map (starRingEnd ℂ)) * (Ginv.map (starRingEnd ℂ) * G)
          = Ginv * ((G.map (starRingEnd ℂ) * Ginv.map (starRingEnd ℂ)) * G) := by
              simp only [Matrix.mul_assoc]
      _ = Ginv * G := by rw [hGbarGinvBar, Matrix.one_mul]
      _ = 1 := hGinvL
  have hRbarR_right : R * R.map (starRingEnd ℂ) = 1 := by
    have hR_right : R * (R * Δ.map (starRingEnd ℂ)) = 1 := by
      rw [← Matrix.mul_assoc, hRsq]
      exact hΔΔbar
    have hRbar_eq : R.map (starRingEnd ℂ) = R * Δ.map (starRingEnd ℂ) := by
      calc
        R.map (starRingEnd ℂ)
            = R.map (starRingEnd ℂ) * (R * (R * Δ.map (starRingEnd ℂ))) := by
                rw [hR_right, Matrix.mul_one]
        _ = (R.map (starRingEnd ℂ) * R) * (R * Δ.map (starRingEnd ℂ)) := by
                simp only [Matrix.mul_assoc]
        _ = R * Δ.map (starRingEnd ℂ) := by rw [hRinv, Matrix.one_mul]
    rw [hRbar_eq]
    exact hR_right
  have hJJ : ∀ u, J (J u) = u := by
    intro u
    dsimp only [J]
    rw [mulVec_conj, Matrix.mulVec_mulVec]
    have hss : (fun i => starRingEnd ℂ (starRingEnd ℂ (u i))) = u := by
      funext i; simp
    rw [hss, hRbarR_right, Matrix.one_mulVec]
  have hJR : ∀ u, J (R.mulVec u) = S u := by
    intro u
    dsimp only [J, S]
    rw [mulVec_conj, Matrix.mulVec_mulVec, hRbarR_right, Matrix.one_mulVec]
  have hJ_antiunit : ∀ u v, gramInner G (J u) (J v) = gramInner G v u := by
    intro u v
    dsimp only [J]
    have h1 : gramInner G (R.mulVec (S u)) (R.mulVec (S v)) =
        dotProduct (star (S u)) ((Rᴴ * G * R).mulVec (S v)) := by
      rw [gramInner_mulVec_left, Matrix.mulVec_mulVec, Matrix.mul_assoc]
    have h2 : Rᴴ * G * R = G.map (starRingEnd ℂ) := by
      rw [← hRsa, Matrix.mul_assoc, hRsq, ← Matrix.mul_assoc, hGinvR, Matrix.one_mul]
    calc
      gramInner G (R.mulVec (fun i => starRingEnd ℂ (u i)))
          (R.mulVec (fun i => starRingEnd ℂ (v i)))
          = dotProduct (star (S u)) ((G.map (starRingEnd ℂ)).mulVec (S v)) := by
              rw [h1, h2]
      _ = gramInner G (S (S v)) (S (S u)) := hgram_conj (S u) (S v)
      _ = gramInner G v u := by
            have hSv : S (S v) = v := by funext i; dsimp only [S]; simp
            have hSu : S (S u) = u := by funext i; dsimp only [S]; simp
            rw [hSv, hSu]
  have hJΔJ : ∀ u, Δ.mulVec (J (Δ.mulVec (J u))) = u := by
    intro u
    have hΔR : Δ * R = R * Δ := by
      dsimp only [Δ]
      rw [← hRsq, Matrix.mul_assoc]
    have hΔbarR : Δ.map (starRingEnd ℂ) * R.map (starRingEnd ℂ) =
        R.map (starRingEnd ℂ) * Δ.map (starRingEnd ℂ) := by
      rw [← matrix_map_conj_mul, hΔR, matrix_map_conj_mul]
    dsimp only [J]
    rw [mulVec_conj, mulVec_conj]
    have hss : (fun i => starRingEnd ℂ (starRingEnd ℂ (u i))) = u := by funext i; simp
    rw [hss, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec]
    have hprod : Δ * R * Δ.map (starRingEnd ℂ) * R.map (starRingEnd ℂ) = 1 := by
      calc
        Δ * R * Δ.map (starRingEnd ℂ) * R.map (starRingEnd ℂ)
            = R * (Δ * (Δ.map (starRingEnd ℂ) * R.map (starRingEnd ℂ))) := by
                rw [hΔR]; simp only [Matrix.mul_assoc]
        _ = R * ((Δ * Δ.map (starRingEnd ℂ)) * R.map (starRingEnd ℂ)) := by
                simp only [Matrix.mul_assoc]
        _ = R * (1 * R.map (starRingEnd ℂ)) := by rw [hΔΔbar]
        _ = R * R.map (starRingEnd ℂ) := by rw [Matrix.one_mul]
        _ = 1 := hRbarR_right
    rw [hprod, Matrix.one_mulVec]
  have hnonvac :
      let G₀ : Matrix (Fin 2) (Fin 2) ℂ :=
        !![((5 / 4 : ℝ) : ℂ), ((3 / 4 : ℝ) : ℂ) * Complex.I;
           -(((3 / 4 : ℝ) : ℂ) * Complex.I), ((5 / 4 : ℝ) : ℂ)]
      let R₀ : Matrix (Fin 2) (Fin 2) ℂ := G₀.map (starRingEnd ℂ)
      G₀ ≠ R₀ ∧ G₀.IsHermitian ∧
      (∀ u : Fin 2 → ℂ, u ≠ 0 → 0 < (gramInner G₀ u u).re) ∧
      R₀ * G₀ = 1 ∧ G₀ * R₀ = 1 ∧
      R₀ * R₀ = R₀ * G₀.map (starRingEnd ℂ) ∧
      G₀ * R₀ = R₀ᴴ * G₀ ∧
      R₀.map (starRingEnd ℂ) * R₀ = 1 ∧
      R₀ * R₀ ≠ 1 := by
    intro G₀ R₀
    have hR0_explicit : R₀ =
        !![((5 / 4 : ℝ) : ℂ), -(((3 / 4 : ℝ) : ℂ) * Complex.I);
           ((3 / 4 : ℝ) : ℂ) * Complex.I, ((5 / 4 : ℝ) : ℂ)] := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [R₀, G₀, map_ofNat]
    have hG0Herm : G₀.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [G₀]
    have hR0G0 : R₀ * G₀ = 1 := by
      rw [hR0_explicit]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [G₀, Matrix.mul_apply, Fin.sum_univ_two]
      · ring_nf; rw [Complex.I_sq]; ring
      · ring
      · ring
      · ring_nf; rw [Complex.I_sq]; ring
    have hG0R0 : G₀ * R₀ = 1 := by
      rw [hR0_explicit]
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [G₀, Matrix.mul_apply, Fin.sum_univ_two]
      · ring_nf; rw [Complex.I_sq]; ring
      · ring
      · ring
      · ring_nf; rw [Complex.I_sq]; ring
    have hR0Herm : R₀ᴴ = R₀ := by
      rw [hR0_explicit]
      ext i j; fin_cases i <;> fin_cases j <;> simp
    have hR0bar : R₀.map (starRingEnd ℂ) = G₀ := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [R₀, G₀]
    refine ⟨?_, hG0Herm, ?_, hR0G0, hG0R0, rfl, ?_, ?_, ?_⟩
    · intro hEq
      have h01 := congr_fun (congr_fun hEq 0) 1
      rw [hR0_explicit] at h01
      have h01_im := congrArg Complex.im h01
      simp [G₀] at h01_im
      norm_num at h01_im
    · intro u hu
      have hre : (gramInner G₀ u u).re =
          (1 / 2 : ℝ) * ((u 0).re ^ 2 + (u 0).im ^ 2 + (u 1).re ^ 2 + (u 1).im ^ 2) +
          (3 / 4 : ℝ) * (((u 0).re - (u 1).im) ^ 2 + ((u 0).im + (u 1).re) ^ 2) := by
        simp [gramInner, G₀, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
        ring
      have hne_sum : 0 < (u 0).re ^ 2 + (u 0).im ^ 2 + (u 1).re ^ 2 + (u 1).im ^ 2 := by
        have hnz : u 0 ≠ 0 ∨ u 1 ≠ 0 := by
          by_contra hall; push Not at hall
          apply hu; funext i; fin_cases i; exact hall.1; exact hall.2
        rcases hnz with h0 | h1
        · have hp : 0 < Complex.normSq (u 0) := Complex.normSq_pos.mpr h0
          rw [Complex.normSq_apply] at hp
          nlinarith [sq_nonneg (u 1).re, sq_nonneg (u 1).im]
        · have hp : 0 < Complex.normSq (u 1) := Complex.normSq_pos.mpr h1
          rw [Complex.normSq_apply] at hp
          nlinarith [sq_nonneg (u 0).re, sq_nonneg (u 0).im]
      rw [hre]
      nlinarith [sq_nonneg ((u 0).re - (u 1).im), sq_nonneg ((u 0).im + (u 1).re)]
    · rw [hR0Herm, hG0R0, hR0G0]
    · rw [hR0bar, hG0R0]
    · intro h1
      rw [hR0_explicit] at h1
      have h00 := congr_fun (congr_fun h1 0) 0
      have h00_re := congrArg Complex.re h00
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h00_re
      norm_num at h00_re
  exact ⟨hΔsa, hΔ_self_adj, hΔ_pos, hΔbarΔ, hJJ, hJR, hJ_antiunit, hJΔJ, hnonvac⟩

/-! ### Part 4: `(-)`-HSMI Compression Direction and Borchers Bracket Structure -/

/-- Exact `(-)`-HSMI future half-line compression direction, Borchers `ax+b` Lie-bracket algebra,
    **finite-dimensional no-go theorem** (`Tr(G) = 0 ∧ G ⪰ 0 → G = 0`, proving that
    finite-dimensional matrix algebras `Mat_n(ℂ)` cannot host any nontrivial exact
    positive-semidefinite Borchers commutator `[K, G] = -2πi G`, so nontrivial exact Borchers
    realizations require infinite-dimensional Hilbert spaces), and Borchers reflection product
    `J_N J_M = U(2a)` (in the finite-dimensional complex-linear involution matrix model for
    `jM, jN ∈ Mat_n(ℂ)`, whereas true antilinear conjugation `starRingEnd ℂ` is certified
    in Parts 2–3). -/
theorem minus_hsmi_sign_and_borchers_structure {n : ℕ}
    (β t₀ t a : ℝ) (hβ : 0 < β)
    (kMat kSub gOp : Matrix (Fin n) (Fin n) ℂ)
    (hDiff : kMat - kSub = ((2 * Real.pi : ℝ) : ℂ) • gOp)
    (hBr : kMat * gOp - gOp * kMat = ((-(2 * Real.pi) : ℝ) * Complex.I) • gOp)
    (U : ℝ → Matrix (Fin n) (Fin n) ℂ)
    (hUadd : ∀ x y, U (x + y) = U x * U y)
    (hUzero : U 0 = 1)
    (jM : Matrix (Fin n) (Fin n) ℂ)
    (hjM2 : jM * jM = 1)
    (hjMU : ∀ x, jM * U x * jM = U (-x)) :
    ((∀ s : ℝ, t₀ < s → t₀ < s - β * t) ↔ t ≤ 0) ∧
    ((∀ s : ℝ, s < t₀ → s - β * t < t₀) ↔ 0 ≤ t) ∧
    (kSub * gOp - gOp * kSub = ((-(2 * Real.pi) : ℝ) * Complex.I) • gOp) ∧
    (kMat * kSub - kSub * kMat = (((4 * Real.pi ^ 2 : ℝ) : ℂ) * Complex.I) • gOp) ∧
    ((Complex.I * (a : ℂ)) • (gOp * kMat - kMat * gOp) = ((-2 * Real.pi * a : ℝ) : ℂ) • gOp) ∧
    (gOp.trace = 0) ∧
    (gOp.PosSemidef → gOp = 0) ∧
    (let jN := U a * jM * U (-a); jN * jN = 1 ∧ jN * jM = U (2 * a)) := by
  have hfuture : (∀ s : ℝ, t₀ < s → t₀ < s - β * t) ↔ t ≤ 0 := by
    constructor
    · intro h
      by_contra ht
      push Not at ht
      have hs : t₀ < t₀ + β * t / 2 := by nlinarith
      have hbad := h (t₀ + β * t / 2) hs
      nlinarith
    · intro ht s hs
      nlinarith
  have hpast : (∀ s : ℝ, s < t₀ → s - β * t < t₀) ↔ 0 ≤ t := by
    constructor
    · intro h
      by_contra ht
      push Not at ht
      have hs : t₀ + β * t / 2 < t₀ := by nlinarith
      have hbad := h (t₀ + β * t / 2) hs
      nlinarith
    · intro ht s hs
      nlinarith
  have hkSub_eq : kSub = kMat - ((2 * Real.pi : ℝ) : ℂ) • gOp := by
    calc
      kSub = kMat - (kMat - kSub) := by abel
      _ = kMat - ((2 * Real.pi : ℝ) : ℂ) • gOp := by rw [hDiff]
  have hkSub_br : kSub * gOp - gOp * kSub = ((-(2 * Real.pi) : ℝ) * Complex.I) • gOp := by
    rw [hkSub_eq, Matrix.sub_mul, Matrix.mul_sub, Matrix.smul_mul, Matrix.mul_smul]
    calc
      kMat * gOp - ((2 * Real.pi : ℝ) : ℂ) • (gOp * gOp) -
          (gOp * kMat - ((2 * Real.pi : ℝ) : ℂ) • (gOp * gOp))
          = kMat * gOp - gOp * kMat := by abel
      _ = ((-(2 * Real.pi) : ℝ) * Complex.I) • gOp := hBr
  have hkMat_kSub :
      kMat * kSub - kSub * kMat = (((4 * Real.pi ^ 2 : ℝ) : ℂ) * Complex.I) • gOp := by
    rw [hkSub_eq, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul]
    have hstep :
        kMat * kMat - ((2 * Real.pi : ℝ) : ℂ) • (kMat * gOp) -
          (kMat * kMat - ((2 * Real.pi : ℝ) : ℂ) • (gOp * kMat)) =
        (-((2 * Real.pi : ℝ) : ℂ)) • (kMat * gOp - gOp * kMat) := by
      rw [smul_sub, neg_smul, neg_smul]
      abel
    rw [hstep, hBr, smul_smul]
    congr 1
    push_cast
    ring
  have hbch :
      (Complex.I * (a : ℂ)) • (gOp * kMat - kMat * gOp) = ((-2 * Real.pi * a : ℝ) : ℂ) • gOp := by
    have hflip : gOp * kMat - kMat * gOp = -(((-(2 * Real.pi) : ℝ) * Complex.I) • gOp) := by
      rw [← hBr]; abel
    rw [hflip, smul_neg, smul_smul]
    have hcoef :
        -(Complex.I * (a : ℂ) * (((-(2 * Real.pi) : ℝ) : ℂ) * Complex.I)) =
        ((-2 * Real.pi * a : ℝ) : ℂ) := by
      have hi2 : Complex.I * Complex.I = -1 := Complex.I_mul_I
      calc
        -(Complex.I * (a : ℂ) * (((-(2 * Real.pi) : ℝ) : ℂ) * Complex.I))
            = -((Complex.I * Complex.I) * (a : ℂ) * ((-(2 * Real.pi) : ℝ) : ℂ)) := by ring
        _ = -((-1 : ℂ) * (a : ℂ) * ((-(2 * Real.pi) : ℝ) : ℂ)) := by rw [hi2]
        _ = ((-2 * Real.pi * a : ℝ) : ℂ) := by push_cast; ring
    rw [← neg_smul, hcoef]
  have htr : gOp.trace = 0 := by
    have h0 : (kMat * gOp - gOp * kMat).trace = 0 := by
      rw [Matrix.trace_sub, Matrix.trace_mul_comm, sub_self]
    rw [hBr, Matrix.trace_smul, smul_eq_mul] at h0
    have hcoef_ne : (((-(2 * Real.pi) : ℝ) : ℂ) * Complex.I) ≠ 0 := by
      refine mul_ne_zero ?_ Complex.I_ne_zero
      exact Complex.ofReal_ne_zero.mpr (by linarith [Real.pi_pos])
    exact (mul_eq_zero.mp h0).resolve_left hcoef_ne
  have hpsd_zero : gOp.PosSemidef → gOp = 0 := by
    intro hpsd
    have hHerm := hpsd.isHermitian
    have hdiag_sum : ∑ i : Fin n, (hHerm.eigenvalues i : ℂ) = 0 := by
      have hte := hHerm.trace_eq_sum_eigenvalues
      rw [htr] at hte
      simpa using hte.symm
    have hreal_sum : ∑ i : Fin n, hHerm.eigenvalues i = 0 := by
      have hre := congrArg Complex.re hdiag_sum
      simpa [Complex.re_sum] using hre
    have heig_zero : ∀ i : Fin n, hHerm.eigenvalues i = 0 := by
      intro i
      exact (Finset.sum_eq_zero_iff_of_nonneg (fun j _ => hpsd.eigenvalues_nonneg j)).mp
        hreal_sum i (Finset.mem_univ i)
    have hspec := hHerm.spectral_theorem
    have hdiag0 : Matrix.diagonal (RCLike.ofReal ∘ hHerm.eigenvalues) = (0 : Matrix (Fin n) (Fin n) ℂ) := by
      ext i j
      by_cases hij : i = j
      · subst hij; simp [heig_zero i]
      · simp [Matrix.diagonal_apply_ne _ hij]
    rw [hspec, hdiag0, map_zero]
  have hjN_props : let jN := U a * jM * U (-a); jN * jN = 1 ∧ jN * jM = U (2 * a) := by
    intro jN
    have hUinv : U (-a) * U a = 1 := by
      rw [← hUadd, neg_add_cancel, hUzero]
    have hUinv' : U a * U (-a) = 1 := by
      rw [← hUadd, add_neg_cancel, hUzero]
    constructor
    · dsimp only [jN]
      calc
        (U a * jM * U (-a)) * (U a * jM * U (-a))
            = U a * jM * ((U (-a) * U a) * jM) * U (-a) := by simp only [Matrix.mul_assoc]
        _ = U a * (jM * jM) * U (-a) := by rw [hUinv, Matrix.one_mul]; simp only [Matrix.mul_assoc]
        _ = U a * U (-a) := by rw [hjM2, Matrix.mul_one]
        _ = 1 := hUinv'
    · dsimp only [jN]
      calc
        (U a * jM * U (-a)) * jM
            = U a * (jM * U (-a) * jM) := by simp only [Matrix.mul_assoc]
        _ = U a * U (-(-a)) := by rw [hjMU (-a)]
        _ = U (a + a) := by rw [neg_neg, ← hUadd]
        _ = U (2 * a) := by congr 1; ring
  exact ⟨hfuture, hpast, hkSub_br, hkMat_kSub, hbch, htr, hpsd_zero, hjN_props⟩

/-! ### Part 5: Modified Accardi-Cecchini Theorem and Fixed-Point Defect -/

/-- Accardi-Cecchini `φ`-conditional expectation `E_AC(A) = J_N e_N J_M A J_M e_N J_N`. -/
def acMap {n : ℕ} (jN eN jM A : Matrix (Fin n) (Fin n) ℂ) : Matrix (Fin n) (Fin n) ℂ :=
  jN * eN * jM * A * jM * eN * jN

/-- Accardi-Cecchini multiplicativity defect `D_mult(A, B) = E_AC(AB) - E_AC(A) E_AC(B)`. -/
def acMultDefect {n : ℕ} (jN eN jM A B : Matrix (Fin n) (Fin n) ℂ) : Matrix (Fin n) (Fin n) ℂ :=
  acMap jN eN jM (A * B) - acMap jN eN jM A * acMap jN eN jM B

/-- Modified Accardi-Cecchini theorem in the **finite-dimensional complex-linear Hermitian
    involution matrix model** (`jN, jM ∈ Mat_n(ℂ)` with `j² = I`, `jᴴ = j`, isolating the
    matrix-algebraic conjugation structure as distinguished from infinite-dimensional antilinear
    Tomita-Takesaki modular conjugations; true antilinear `starRingEnd ℂ` one-particle realizations
    are certified in Parts 2–3):
    1. Under thermal Reeh-Schlieder cyclicity `e_N = 1`, `V = J_N J_M` is unitary,
       `E_AC(A) = V A Vᴴ` is an injective unital `⋆`-homomorphism, and the multiplicativity
       defect vanishes identically (`D_mult(A, B) = 0` for all `A, B`).
    2. Without cyclicity (`e_N ≠ 1`), an explicit `2 × 2` projection `eProj = diag(1, 0)` and
       `A = !![0, 1; 1, 0]` exhibit strictly nonzero multiplicativity defect `D_mult(A, A) ≠ 0`. -/
theorem modified_accardi_cecchini_cyclic_vanishing_and_noncyclic_contrast {n : ℕ}
    (jN jM : Matrix (Fin n) (Fin n) ℂ)
    (hjN2 : jN * jN = 1) (hjM2 : jM * jM = 1)
    (hjNHerm : jNᴴ = jN) (hjMHerm : jMᴴ = jM) :
    let V : Matrix (Fin n) (Fin n) ℂ := jN * jM
    (V * Vᴴ = 1 ∧ Vᴴ * V = 1) ∧
    (∀ A, acMap jN 1 jM A = V * A * Vᴴ) ∧
    (∀ A B, acMultDefect jN 1 jM A B = 0) ∧
    (acMap jN 1 jM 1 = 1) ∧
    (∀ A, (acMap jN 1 jM A)ᴴ = acMap jN 1 jM Aᴴ) ∧
    (∀ A B, acMap jN 1 jM A = acMap jN 1 jM B ↔ A = B) ∧
    (let eProj : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, 0]
     let xMat : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
     eProj * eProj = eProj ∧ eProjᴴ = eProj ∧ acMultDefect 1 eProj 1 xMat xMat ≠ 0) := by
  intro V
  have hVdag : Vᴴ = jM * jN := by
    dsimp only [V]
    rw [Matrix.conjTranspose_mul, hjMHerm, hjNHerm]
  have hVVdag : V * Vᴴ = 1 := by
    dsimp only [V]
    rw [hVdag]
    calc
      (jN * jM) * (jM * jN) = jN * (jM * jM) * jN := by simp only [Matrix.mul_assoc]
      _ = jN * jN := by rw [hjM2, Matrix.mul_one]
      _ = 1 := hjN2
  have hVdagV : Vᴴ * V = 1 := by
    dsimp only [V]
    rw [hVdag]
    calc
      (jM * jN) * (jN * jM) = jM * (jN * jN) * jM := by simp only [Matrix.mul_assoc]
      _ = jM * jM := by rw [hjN2, Matrix.mul_one]
      _ = 1 := hjM2
  have hAC_eq : ∀ A, acMap jN 1 jM A = V * A * Vᴴ := by
    intro A
    unfold acMap
    dsimp only [V]
    rw [hVdag]
    simp only [Matrix.mul_one, Matrix.mul_assoc]
  have hMult0 : ∀ A B, acMultDefect jN 1 jM A B = 0 := by
    intro A B
    unfold acMultDefect
    rw [hAC_eq (A * B), hAC_eq A, hAC_eq B]
    have hprod : (V * A * Vᴴ) * (V * B * Vᴴ) = V * (A * B) * Vᴴ := by
      calc
        (V * A * Vᴴ) * (V * B * Vᴴ)
            = V * A * (Vᴴ * V) * B * Vᴴ := by simp only [Matrix.mul_assoc]
        _ = V * (A * B) * Vᴴ := by rw [hVdagV, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    rw [hprod, sub_self]
  have hAC1 : acMap jN 1 jM 1 = 1 := by
    rw [hAC_eq 1, Matrix.mul_one, hVVdag]
  have hACstar : ∀ A, (acMap jN 1 jM A)ᴴ = acMap jN 1 jM Aᴴ := by
    intro A
    rw [hAC_eq A, hAC_eq Aᴴ]
    calc
      (V * A * Vᴴ)ᴴ = (Vᴴ)ᴴ * (V * A)ᴴ := Matrix.conjTranspose_mul (V * A) Vᴴ
      _ = V * (Aᴴ * Vᴴ) := by rw [Matrix.conjTranspose_conjTranspose, Matrix.conjTranspose_mul]
      _ = V * Aᴴ * Vᴴ := (Matrix.mul_assoc V Aᴴ Vᴴ).symm
  have hACinj : ∀ A B, acMap jN 1 jM A = acMap jN 1 jM B ↔ A = B := by
    intro A B
    constructor
    · intro h
      rw [hAC_eq A, hAC_eq B] at h
      calc
        A = (Vᴴ * V) * A * (Vᴴ * V) := by rw [hVdagV, Matrix.one_mul, Matrix.mul_one]
        _ = Vᴴ * (V * A * Vᴴ) * V := by simp only [Matrix.mul_assoc]
        _ = Vᴴ * (V * B * Vᴴ) * V := by rw [h]
        _ = (Vᴴ * V) * B * (Vᴴ * V) := by simp only [Matrix.mul_assoc]
        _ = B := by rw [hVdagV, Matrix.one_mul, Matrix.mul_one]
    · intro h; rw [h]
  have hwit :
      let eProj : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, 0]
      let xMat : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
      eProj * eProj = eProj ∧ eProjᴴ = eProj ∧ acMultDefect 1 eProj 1 xMat xMat ≠ 0 := by
    intro eProj xMat
    refine ⟨?_, ?_, ?_⟩
    · ext i j; fin_cases i <;> fin_cases j <;> simp [eProj, Matrix.mul_apply, Fin.sum_univ_two]
    · ext i j; fin_cases i <;> fin_cases j <;> simp [eProj]
    · intro h0
      have h00 := congr_fun (congr_fun h0 0) 0
      simp [acMultDefect, acMap, eProj, xMat] at h00
  exact ⟨⟨hVVdag, hVdagV⟩, hAC_eq, hMult0, hAC1, hACstar, hACinj, hwit⟩

/-- Unnormalized fixed-point defect `‖V v - v‖₂² = ∑_i |((V - I) v)_i|²` (matching the normalized
    fixed-point defect `D_fix(v) = ‖V v - v‖₂² / ‖v‖₂²` on unit vectors `‖v‖₂ = 1`). -/
def fixedPointDefect {n : ℕ} (V : Matrix (Fin n) (Fin n) ℂ) (v : Fin n → ℂ) : ℝ :=
  ∑ i : Fin n, Complex.normSq ((V.mulVec v - v) i)

/-- Exact Takesaki fixed-point defect criterion (for the unnormalized squared defect
    `fixedPointDefect V v = ‖V v - v‖₂²`, coinciding with normalized `D_fix(v)` on unit vectors):
    for any unitary `V` (`Vᴴ V = 1`), `fixedPointDefect V v = 2 ‖v‖² - 2 Re ⟨v, V v⟩ ≥ 0`, with
    `fixedPointDefect V v > 0 ↔ V v ≠ v`. On a cyclic `V`-invariant state `Ω` (`V Ω = Ω`) and
    `v = A Ω`, `fixedPointDefect V v > 0 ↔ E_AC(A) Ω ≠ A Ω` where `E_AC(A) = V A Vᴴ`. -/
theorem fixed_point_defect_criterion_and_takesaki_witness {n : ℕ}
    (V : Matrix (Fin n) (Fin n) ℂ) (hV : Vᴴ * V = 1) (v : Fin n → ℂ) :
    (fixedPointDefect V v =
      2 * (∑ i : Fin n, Complex.normSq (v i)) - 2 * (dotProduct (star v) (V.mulVec v)).re) ∧
    (0 ≤ fixedPointDefect V v) ∧
    (0 < fixedPointDefect V v ↔ V.mulVec v ≠ v) ∧
    (fixedPointDefect V v = 0 ↔ V.mulVec v = v) ∧
    (∀ (A : Matrix (Fin n) (Fin n) ℂ) (Ω : Fin n → ℂ),
      V.mulVec Ω = Ω → v = A.mulVec Ω →
      (V * A * Vᴴ).mulVec Ω = V.mulVec v ∧
      (0 < fixedPointDefect V v ↔ (V * A * Vᴴ).mulVec Ω ≠ A.mulVec Ω)) ∧
    (let V₀ : Matrix (Fin 2) (Fin 2) ℂ := !![(1 : ℂ), 0; 0, -1]
     let Ω₀ : Fin 2 → ℂ := ![(1 : ℂ), 0]
     let A₀ : Matrix (Fin 2) (Fin 2) ℂ := !![(0 : ℂ), 1; 1, 0]
     V₀ᴴ * V₀ = 1 ∧ V₀ * V₀ᴴ = 1 ∧ V₀.mulVec Ω₀ = Ω₀ ∧
     (∀ B C : Matrix (Fin 2) (Fin 2) ℂ, acMultDefect V₀ 1 1 B C = 0) ∧
     fixedPointDefect V₀ (A₀.mulVec Ω₀) = 4 ∧
     0 < fixedPointDefect V₀ (A₀.mulVec Ω₀) ∧
     (V₀ * A₀ * V₀ᴴ).mulVec Ω₀ ≠ A₀.mulVec Ω₀) := by
  have hnorm_V : ∑ i : Fin n, Complex.normSq ((V.mulVec v) i) =
      ∑ i : Fin n, Complex.normSq (v i) := by
    have hdot : dotProduct (star (V.mulVec v)) (V.mulVec v) = dotProduct (star v) v := by
      have h1 : dotProduct (star (V.mulVec v)) (V.mulVec v) =
          dotProduct (star v) ((Vᴴ * V).mulVec v) := by
        simpa [gramInner] using gramInner_mulVec_left (1 : Matrix (Fin n) (Fin n) ℂ) V v (V.mulVec v)
      rw [h1, hV, Matrix.one_mulVec]
    have hre := congrArg Complex.re hdot
    have hL : (dotProduct (star (V.mulVec v)) (V.mulVec v)).re =
        ∑ i : Fin n, Complex.normSq ((V.mulVec v) i) := by
      simp only [dotProduct, Pi.star_apply, Complex.star_def, Complex.re_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [mul_comm, Complex.mul_conj, Complex.ofReal_re]
    have hR : (dotProduct (star v) v).re = ∑ i : Fin n, Complex.normSq (v i) := by
      simp only [dotProduct, Pi.star_apply, Complex.star_def, Complex.re_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [mul_comm, Complex.mul_conj, Complex.ofReal_re]
    linarith
  have hexpand :
      fixedPointDefect V v =
        2 * (∑ i : Fin n, Complex.normSq (v i)) - 2 * (dotProduct (star v) (V.mulVec v)).re := by
    unfold fixedPointDefect
    have hterm : ∀ i : Fin n,
        Complex.normSq ((V.mulVec v - v) i) =
        Complex.normSq ((V.mulVec v) i) + Complex.normSq (v i) -
        2 * (starRingEnd ℂ (v i) * (V.mulVec v) i).re := by
      intro i
      simp only [Pi.sub_apply, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
                 Complex.mul_re, Complex.conj_re, Complex.conj_im]
      ring
    simp_rw [hterm]
    rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, hnorm_V]
    have hdot_re : (dotProduct (star v) (V.mulVec v)).re =
        ∑ i : Fin n, (starRingEnd ℂ (v i) * (V.mulVec v) i).re := by
      simp only [dotProduct, Pi.star_apply, Complex.star_def, Complex.re_sum]
    rw [hdot_re]
    ring
  have hnn : 0 ≤ fixedPointDefect V v :=
    Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _
  have hzero_iff : fixedPointDefect V v = 0 ↔ V.mulVec v = v := by
    unfold fixedPointDefect
    rw [Finset.sum_eq_zero_iff_of_nonneg (fun i _ => Complex.normSq_nonneg _)]
    constructor
    · intro h
      funext i
      have hi : Complex.normSq ((V.mulVec v - v) i) = 0 := h i (Finset.mem_univ i)
      exact sub_eq_zero.mp (Complex.normSq_eq_zero.mp hi)
    · intro h i _
      rw [h, sub_self, Pi.zero_apply, Complex.normSq_zero]
  have hpos_iff : 0 < fixedPointDefect V v ↔ V.mulVec v ≠ v := by
    constructor
    · intro hpos heq
      have h0 := hzero_iff.mpr heq
      linarith
    · intro hne
      rcases lt_or_eq_of_le hnn with hlt | heq
      · exact hlt
      · exact absurd (hzero_iff.mp heq.symm) hne
  refine ⟨hexpand, hnn, hpos_iff, hzero_iff, ?_, ?_⟩
  · intro A Ω hVΩ hv
    have hVdagΩ : Vᴴ.mulVec Ω = Ω := by
      calc
        Vᴴ.mulVec Ω = Vᴴ.mulVec (V.mulVec Ω) := by rw [hVΩ]
        _ = (Vᴴ * V).mulVec Ω := by rw [Matrix.mulVec_mulVec]
        _ = Ω := by rw [hV, Matrix.one_mulVec]
    have heval : (V * A * Vᴴ).mulVec Ω = V.mulVec v := by
      rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hVdagΩ, ← hv]
    refine ⟨heval, ?_⟩
    rw [heval, ← hv]
    exact hpos_iff
  · intro V₀ Ω₀ A₀
    have hV02 : V₀ * V₀ = 1 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [V₀, Matrix.mul_apply, Fin.sum_univ_two]
    have hV0H : V₀ᴴ = V₀ := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [V₀]
    have hV0Ω : V₀.mulVec Ω₀ = Ω₀ := by
      funext i; fin_cases i <;> simp [V₀, Ω₀, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    have hMult0 : ∀ B C : Matrix (Fin 2) (Fin 2) ℂ, acMultDefect V₀ 1 1 B C = 0 := by
      intro B C
      exact (modified_accardi_cecchini_cyclic_vanishing_and_noncyclic_contrast V₀ 1 hV02
        (Matrix.one_mul 1) hV0H Matrix.conjTranspose_one).2.2.1 B C
    have hfix4 : fixedPointDefect V₀ (A₀.mulVec Ω₀) = 4 := by
      unfold fixedPointDefect
      simp [V₀, A₀, Ω₀, dotProduct, Fin.sum_univ_two]
      norm_num
    refine ⟨by rw [hV0H]; exact hV02, by rw [hV0H]; exact hV02, hV0Ω, hMult0, hfix4,
            by linarith, ?_⟩
    intro hEq
    rw [hV0H] at hEq
    have h1 := congr_fun hEq 1
    simp [V₀, A₀, Ω₀, Matrix.mulVec, dotProduct, Matrix.mul_apply, Fin.sum_univ_two] at h1
    norm_num at h1

/-! ### Part 6: Nested Two-Observer Generator Compatibility -/

/-- Nested two-observer algebraic compatibility on a single matrix-model GNS space:
    here `kOuter : Matrix (Fin n) (Fin n) ℂ` represents the **already-compressed outer modular
    Hamiltonian** `Q_{N₁ ↪ M}ᴴ K_M Q_{N₁ ↪ M}` restricted to the intermediate GNS subspace
    `ℋ_{N₁}` (on which `kMid : Matrix (Fin n) (Fin n) ℂ` is the intermediate modular Hamiltonian
    `K_{N₁}`), `kInner : Matrix (Fin m) (Fin m) ℂ` is the inner modular Hamiltonian `K_{N₂}` on
    `ℋ_{N₂}`, and `P : Matrix (Fin n) (Fin m) ℂ` is the further inclusion map `ℋ_{N₂} ↪ ℋ_{N₁}`.
    The difference generators satisfy exact additive telescoping
    `G_{02} = Pᴴ G_{01} P + G_{12}`, preserving positive semidefiniteness and Loewner order
    `0 ⪯ G_{12} ⪯ G_{02}` whenever `G_{01} ⪰ 0` and `G_{12} ⪰ 0`. Moreover, Borchers reflections
    (in the finite-dimensional complex-linear involution matrix model `j0, j1, j2 ∈ Mat_n(ℂ)`,
    distinguished from infinite-dimensional antilinear Tomita conjugations and complementing the
    antilinear `starRingEnd ℂ` realizations of Parts 2–3) compose additively:
    `J₂ J₀ = U(2(a₁ + a₂))`. -/
theorem nested_two_observer_generator_compatibility {n m : ℕ}
    (kOuter kMid : Matrix (Fin n) (Fin n) ℂ)
    (kInner : Matrix (Fin m) (Fin m) ℂ)
    (P : Matrix (Fin n) (Fin m) ℂ) :
    let c : ℂ := ((2 * Real.pi : ℝ)⁻¹ : ℂ)
    let gOuterMid : Matrix (Fin n) (Fin n) ℂ := c • (kOuter - kMid)
    let gMidInner : Matrix (Fin m) (Fin m) ℂ := c • (Pᴴ * kMid * P - kInner)
    let gOuterInner : Matrix (Fin m) (Fin m) ℂ := c • (Pᴴ * kOuter * P - kInner)
    (gOuterInner = Pᴴ * gOuterMid * P + gMidInner) ∧
    (gOuterMid.PosSemidef → gMidInner.PosSemidef →
      (Pᴴ * gOuterMid * P).PosSemidef ∧
      gOuterInner.PosSemidef ∧
      (gOuterInner - gMidInner).PosSemidef ∧
      (gOuterInner - Pᴴ * gOuterMid * P).PosSemidef) ∧
    (∀ (U : ℝ → Matrix (Fin n) (Fin n) ℂ) (j0 : Matrix (Fin n) (Fin n) ℂ) (a₁ a₂ : ℝ),
      (∀ x y, U (x + y) = U x * U y) → U 0 = 1 →
      j0 * j0 = 1 → (∀ x, j0 * U x * j0 = U (-x)) →
      let j1 := U a₁ * j0 * U (-a₁)
      let j2 := U a₂ * j1 * U (-a₂)
      j1 * j0 = U (2 * a₁) ∧
      j2 * j1 = U (2 * a₂) ∧
      j2 * j0 = U (2 * (a₁ + a₂)) ∧
      j2 * j0 = (j2 * j1) * (j1 * j0)) := by
  intro c gOuterMid gMidInner gOuterInner
  have htelesc : gOuterInner = Pᴴ * gOuterMid * P + gMidInner := by
    dsimp only [gOuterInner, gOuterMid, gMidInner]
    rw [Matrix.mul_smul, Matrix.smul_mul, ← smul_add]
    congr 1
    rw [Matrix.mul_sub, Matrix.sub_mul]
    abel
  refine ⟨htelesc, ?_, ?_⟩
  · intro hOM hMI
    have hcomp : (Pᴴ * gOuterMid * P).PosSemidef := hOM.conjTranspose_mul_mul_same P
    have hOI : gOuterInner.PosSemidef := by
      rw [htelesc]
      exact hcomp.add hMI
    have hsub1 : (gOuterInner - gMidInner).PosSemidef := by
      rw [htelesc, add_sub_cancel_right]
      exact hcomp
    have hsub2 : (gOuterInner - Pᴴ * gOuterMid * P).PosSemidef := by
      rw [htelesc, add_sub_cancel_left]
      exact hMI
    exact ⟨hcomp, hOI, hsub1, hsub2⟩
  · intro U j0 a₁ a₂ hUadd hUzero hj02 hj0U j1 j2
    have hUcancel : ∀ x, U (-x) * U x = 1 := fun x => by rw [← hUadd, neg_add_cancel, hUzero]
    have hUcancel' : ∀ x, U x * U (-x) = 1 := fun x => by rw [← hUadd, add_neg_cancel, hUzero]
    have hj12 : j1 * j1 = 1 := by
      dsimp only [j1]
      calc
        (U a₁ * j0 * U (-a₁)) * (U a₁ * j0 * U (-a₁))
            = U a₁ * j0 * ((U (-a₁) * U a₁) * j0) * U (-a₁) := by simp only [Matrix.mul_assoc]
        _ = U a₁ * (j0 * j0) * U (-a₁) := by rw [hUcancel, Matrix.one_mul]; simp only [Matrix.mul_assoc]
        _ = U a₁ * U (-a₁) := by rw [hj02, Matrix.mul_one]
        _ = 1 := hUcancel' a₁
    have hj1U : ∀ x, j1 * U x * j1 = U (-x) := by
      intro x
      dsimp only [j1]
      have hmid : U (-a₁) * U x * U a₁ = U x := by
        rw [← hUadd, ← hUadd]
        congr 1; ring
      calc
        (U a₁ * j0 * U (-a₁)) * U x * (U a₁ * j0 * U (-a₁))
            = U a₁ * (j0 * (U (-a₁) * U x * U a₁) * j0) * U (-a₁) := by simp only [Matrix.mul_assoc]
        _ = U a₁ * (j0 * U x * j0) * U (-a₁) := by rw [hmid]
        _ = U a₁ * U (-x) * U (-a₁) := by rw [hj0U x]
        _ = U (a₁ + -x + -a₁) := by rw [← hUadd, ← hUadd]
        _ = U (-x) := by congr 1; ring
    have hj10 : j1 * j0 = U (2 * a₁) := by
      dsimp only [j1]
      calc
        (U a₁ * j0 * U (-a₁)) * j0
            = U a₁ * (j0 * U (-a₁) * j0) := by simp only [Matrix.mul_assoc]
        _ = U a₁ * U a₁ := by rw [hj0U (-a₁), neg_neg]
        _ = U (2 * a₁) := by rw [← hUadd]; congr 1; ring
    have hj21 : j2 * j1 = U (2 * a₂) := by
      dsimp only [j2]
      calc
        (U a₂ * j1 * U (-a₂)) * j1
            = U a₂ * (j1 * U (-a₂) * j1) := by simp only [Matrix.mul_assoc]
        _ = U a₂ * U a₂ := by rw [hj1U (-a₂), neg_neg]
        _ = U (2 * a₂) := by rw [← hUadd]; congr 1; ring
    have hj20_prod : j2 * j0 = (j2 * j1) * (j1 * j0) := by
      calc
        j2 * j0 = j2 * (j1 * j1) * j0 := by rw [hj12, Matrix.mul_one]
        _ = (j2 * j1) * (j1 * j0) := by simp only [Matrix.mul_assoc]
    have hj20 : j2 * j0 = U (2 * (a₁ + a₂)) := by
      rw [hj20_prod, hj21, hj10, ← hUadd]
      congr 1; ring
    exact ⟨hj10, hj21, hj20, hj20_prod⟩

/-! ### Part 7: Normalized Hardy-Space Outer Function Phase at `z = i` -/

/-- Normalized Hardy-space outer function `Φ_+(z) = -(z + i)⁻²` matching the canonical
    Poisson-Schwarz integral representation on the upper half-plane `ℂ_+`:
    1. Zero- and pole-freeness on the closed upper half-plane: `z + i ≠ 0` and `Φ_+(z) ≠ 0`
       whenever `0 ≤ z.im`.
    2. Exact canonical normalization at `z = i`: `Φ_+(i) = 1 / 4 > 0` (`(Φ_+(i)).re = 1 / 4 > 0`,
       `(Φ_+(i)).im = 0`), correcting the `-1` phase of the unnormalized factor
       `((i + i)²)⁻¹ = -1 / 4`.
    3. Strictly positive real values along the entire upper imaginary axis `y ≥ 0`:
       `Φ_+(i y) = (y + 1)⁻² > 0`.
    4. Exact boundary modulus `|Φ_+(ω)|² = (ω² + 1)⁻²` for all `ω ∈ ℝ`.
    5. Exact Hermitian-reality reflection symmetry `Φ_+(-conj z) = conj (Φ_+ z)` for all `z ∈ ℂ`. -/
theorem outer_function_normalized_phase_at_i :
    let Φ : ℂ → ℂ := fun z => -((z + Complex.I) ^ 2)⁻¹
    (∀ z : ℂ, 0 ≤ z.im → z + Complex.I ≠ 0 ∧ Φ z ≠ 0) ∧
    (Φ Complex.I = ((1 / 4 : ℝ) : ℂ) ∧
     (Φ Complex.I).re = 1 / 4 ∧
     0 < (Φ Complex.I).re ∧
     (Φ Complex.I).im = 0 ∧
     (((Complex.I + Complex.I) ^ 2)⁻¹ : ℂ) = -((1 / 4 : ℝ) : ℂ)) ∧
    (∀ y : ℝ, 0 ≤ y →
      Φ ((y : ℂ) * Complex.I) = ((((y + 1) ^ 2)⁻¹ : ℝ) : ℂ) ∧
      0 < (Φ ((y : ℂ) * Complex.I)).re ∧
      (Φ ((y : ℂ) * Complex.I)).im = 0) ∧
    (∀ ω : ℝ, Complex.normSq (Φ (ω : ℂ)) = ((ω ^ 2 + 1)⁻¹) ^ 2) ∧
    (∀ z : ℂ, Φ (-starRingEnd ℂ z) = starRingEnd ℂ (Φ z)) := by
  intro Φ
  have hAtI_unnorm : (((Complex.I + Complex.I) ^ 2)⁻¹ : ℂ) = -((1 / 4 : ℝ) : ℂ) := by
    have hsq : (Complex.I + Complex.I) ^ 2 = -(4 : ℂ) := by
      have hi2 : Complex.I ^ 2 = -1 := Complex.I_sq
      calc
        (Complex.I + Complex.I) ^ 2 = 4 * Complex.I ^ 2 := by ring
        _ = 4 * (-1) := by rw [hi2]
        _ = -(4 : ℂ) := by ring
    rw [hsq, inv_neg]
    push_cast
    ring
  have hAtI : Φ Complex.I = ((1 / 4 : ℝ) : ℂ) := by
    dsimp only [Φ]
    rw [hAtI_unnorm, neg_neg]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro z hz
    have hne : z + Complex.I ≠ 0 := by
      intro h0
      have him := congrArg Complex.im h0
      simp only [Complex.add_im, Complex.I_im, Complex.zero_im] at him
      linarith
    refine ⟨hne, ?_⟩
    dsimp only [Φ]
    exact neg_ne_zero.mpr (inv_ne_zero (pow_ne_zero 2 hne))
  · refine ⟨hAtI, ?_, ?_, ?_, hAtI_unnorm⟩
    · rw [hAtI]; simp
    · rw [hAtI]; simp
    · rw [hAtI]; simp
  · intro y hy
    have hval : Φ ((y : ℂ) * Complex.I) = ((((y + 1) ^ 2)⁻¹ : ℝ) : ℂ) := by
      dsimp only [Φ]
      have hsq : ((y : ℂ) * Complex.I + Complex.I) ^ 2 = -((((y + 1) ^ 2 : ℝ) : ℂ)) := by
        have hi2 : Complex.I ^ 2 = -1 := Complex.I_sq
        calc
          ((y : ℂ) * Complex.I + Complex.I) ^ 2
              = (((y + 1 : ℝ) : ℂ) ^ 2) * Complex.I ^ 2 := by push_cast; ring
          _ = (((y + 1 : ℝ) : ℂ) ^ 2) * (-1) := by rw [hi2]
          _ = -((((y + 1) ^ 2 : ℝ) : ℂ)) := by push_cast; ring
      rw [hsq, inv_neg, neg_neg, Complex.ofReal_inv]
    refine ⟨hval, ?_, ?_⟩
    · rw [hval, Complex.ofReal_re]
      have hy1 : 0 < y + 1 := by linarith
      positivity
    · rw [hval, Complex.ofReal_im]
  · intro ω
    dsimp only [Φ]
    rw [Complex.normSq_neg, map_inv₀, map_pow]
    have hns : Complex.normSq ((ω : ℂ) + Complex.I) = ω ^ 2 + 1 := by
      simp [Complex.normSq_apply]
      ring
    rw [hns, inv_pow]
  · intro z
    dsimp only [Φ]
    have hconj_add : -starRingEnd ℂ z + Complex.I = -starRingEnd ℂ (z + Complex.I) := by
      simp only [map_add, Complex.conj_I]
      ring
    rw [hconj_add, neg_sq, ← map_pow, ← map_inv₀, ← map_neg]

end OSTQD_MATRIX_KMS_HSMI
