import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_P11.ModularPoincareTrialityBridge

Machine-checked algebraic, geometric, and operational-rigidity cores for Theorem 5 and
Proposition 1:
1. Kruskal exponential ambient-time elimination and equal-spaced modular witness ratio
   `R₁₂₃ = exp(2π Δt / β) + 1 > 2` (independent of probe vector and ambient origin `t₁`).
2. Faithful `2 × 2` complex matrix representation of the Borchers `ax + b` modular commutator
   `[K, G] = -i λ G` and finite modular flow `Ad(exp(i s K))(G) = exp(λ s) G`.
3. Universal `5 × 5` faithful affine matrix representation of the 4D Poincaré Lie algebra
   `iso(1, 3)` proving all 45 (and all `4⁴`) Lie brackets `[P_μ, P_ν] = 0`,
   `[L_{μν}, P_ρ]`, and `[L_{μν}, L_{ρσ}]` directly, plus convex forward light-cone closure.
4. Transverse `Spin(8)` / `so(8)` `S₃` triality outer-automorphism algebra (`R³ = S² = (RS)² = 1`,
   noting that `SO(8)` itself carries only a `ℤ₂` outer automorphism while `Spin(8)` / `so(8)`
   realizes the full `S₃`), triviality on the 1D commutative center vs non-abelian action on the
   2D triality qubit, and exact Weyl Casimir invariance `C₂(8_v) = C₂(8_s) = C₂(8_c) = 7/2`.
5. Global energy-conserving unitary recoil invariance `Tr((U ρ Uᴴ) H₀) = Tr(ρ H₀)`, Ozawa /
   Kuramochi-Tajima WAY lower-bound monotonicity (`F_C`-dependence of `c / √(F_S + F_C)`),
   explicit clock phase-flip and two-level cat-state error counterexamples showing high `F_C` does
   not guarantee small error `ε`, general non-PVM `d > M` operational Pareto boundary & defect
   identity/upper bound (`δ_F + δ_B = ρ̃`, `δ_B ≤ μ₀ ρ̃`), and Araki-Woods sparse-burst Type `III₀`
   divisibility gap (`a_m = 2^(m²)`, `S ≠ 0 → a_{M₀} ≤ |S|`).
-/

open scoped BigOperators Matrix

namespace OSTQD_P11.ModularPoincareTrialityBridge

/-! ### 1. Kruskal Ambient-Time Elimination and Borchers `ax + b` Modular Core -/

/-- Thermal Kruskal lightcone coordinate `a(t) = exp(2 π t / β)` at inverse temperature `β > 0`. -/
noncomputable def kruskalCoord (β t : ℝ) : ℝ :=
  Real.exp (2 * Real.pi * t / β)

/-- Exact Kruskal Ambient-Time Elimination and Equal-Spaced Modular Witness Theorem:
for EVERY inverse temperature `β > 0`, ambient origin `t₁ ∈ ℝ`, step `Δt > 0`, and positive
probe expectation `p = ⟨v, P_+ v⟩ > 0`:
1. `log((a(t₁ + Δt) p) / (a(t₁) p)) = 2 π Δt / β` (eliminating `t₁` and `p` identically),
2. The equal-spaced nested-HSMI ratio `R₁₂₃ = ((a(t₁ + 2 Δt) - a(t₁)) p) / ((a(t₁ + Δt) - a(t₁)) p)`
   equals `exp(2 π Δt / β) + 1`, strictly exceeds the linear value `2`, and inverts exactly via
   `log(R₁₂₃ - 1) = 2 π Δt / β`. -/
theorem kruskal_ambient_time_elimination_and_witness (β t₁ Δt p : ℝ)
    (hβ : 0 < β) (hΔ : 0 < Δt) (hp : 0 < p) :
    let a₁ := kruskalCoord β t₁
    let a₂ := kruskalCoord β (t₁ + Δt)
    let a₃ := kruskalCoord β (t₁ + 2 * Δt)
    let R₁₂₃ := ((a₃ - a₁) * p) / ((a₂ - a₁) * p)
    Real.log ((a₂ * p) / (a₁ * p)) = 2 * Real.pi * Δt / β ∧
    R₁₂₃ = Real.exp (2 * Real.pi * Δt / β) + 1 ∧
    2 < R₁₂₃ ∧
    Real.log (R₁₂₃ - 1) = 2 * Real.pi * Δt / β := by
  intro a₁ a₂ a₃ R₁₂₃
  set u := 2 * Real.pi * Δt / β
  have hu : 0 < u := by have := Real.pi_pos; positivity
  have ha₁_pos : 0 < a₁ := Real.exp_pos _
  have heu_gt1 : 1 < Real.exp u := Real.one_lt_exp_iff.mpr hu
  have ha₂_eq : a₂ = a₁ * Real.exp u := by
    dsimp [a₁, a₂, kruskalCoord, u]
    rw [← Real.exp_add]
    congr 1; ring
  have ha₃_eq : a₃ = a₁ * Real.exp u ^ 2 := by
    dsimp [a₁, a₃, kruskalCoord, u]
    rw [sq, ← Real.exp_add, ← Real.exp_add]
    congr 1; ring
  have h1 : Real.log ((a₂ * p) / (a₁ * p)) = u := by
    rw [ha₂_eq]
    have hdiv : (a₁ * Real.exp u * p) / (a₁ * p) = Real.exp u := by
      field_simp [ha₁_pos.ne', hp.ne']
    rw [hdiv, Real.log_exp]
  have hR : R₁₂₃ = Real.exp u + 1 := by
    dsimp [R₁₂₃]
    rw [ha₂_eq, ha₃_eq]
    have hne : Real.exp u - 1 ≠ 0 := by linarith
    have hnum : (a₁ * Real.exp u ^ 2 - a₁) * p = a₁ * p * (Real.exp u - 1) * (Real.exp u + 1) := by ring
    have hden : (a₁ * Real.exp u - a₁) * p = a₁ * p * (Real.exp u - 1) := by ring
    rw [hnum, hden]
    field_simp [ha₁_pos.ne', hp.ne', hne]
  refine ⟨h1, hR, by linarith, ?_⟩
  rw [hR]
  simp [Real.log_exp]

/-- Faithful non-unitary `2 × 2` affine matrix representation of the Borchers `ax + b` modular
Lie algebra (no finite-dimensional faithful unitary representation exists for `ax + b`):
setting `K = diag(-i λ, 0)`, `G = E₁₂`, and `U(s) = diag(e^{λ s}, 1) = exp(i s K)`,
`[K, G] = (-i λ) • G`, `U(s) U(-s) = 1`, and `U(s) G U(-s) = e^{λ s} • G` for every `λ, s ∈ ℝ`. -/
theorem borchers_axb_modular_commutator_and_flow (lam s : ℝ) :
    let K : Matrix (Fin 2) (Fin 2) ℂ := !![-(Complex.I * (lam : ℂ)), 0; 0, 0]
    let G : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 0, 0]
    let U : Matrix (Fin 2) (Fin 2) ℂ := !![(Real.exp (lam * s) : ℂ), 0; 0, 1]
    let Uinv : Matrix (Fin 2) (Fin 2) ℂ := !![(Real.exp (-(lam * s)) : ℂ), 0; 0, 1]
    K * G - G * K = (-(Complex.I * (lam : ℂ))) • G ∧
    U * Uinv = 1 ∧
    U * G * Uinv = ((Real.exp (lam * s) : ℝ) : ℂ) • G := by
  intro K G U Uinv
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [K, G]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [U, Uinv, ← Complex.exp_add]
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [U, Uinv, G]

/-! ### 2. 4D Poincaré `iso(1, 3)` Affine Algebra and Forward Light-Cone Closure -/

/-- Minkowski metric tensor `η = diag(+1, -1, -1, -1)` on `Fin 4`. -/
def minkowskiEta (a b : Fin 4) : ℝ :=
  if a = b then (if a = 0 then 1 else -1) else 0

/-- Translation generator `P_μ` in the faithful `5 × 5` affine representation of `iso(1, 3)`. -/
def poincareTransGen (μ : Fin 4) : Matrix (Fin 5) (Fin 5) ℝ :=
  Matrix.of fun a b => if a = μ.castSucc ∧ b = 4 then 1 else 0

/-- Lorentz generator `(L_{μν})^a_b = δ^a_μ η_{νb} - δ^a_ν η_{μb}` in the faithful `5 × 5`
affine representation of `iso(1, 3)`. -/
def poincareLorentzGen (μ ν : Fin 4) : Matrix (Fin 5) (Fin 5) ℝ :=
  Matrix.of fun a b =>
    match a.val, b.val with
    | av, bv =>
        if ha : av < 4 then
          if hb : bv < 4 then
            (if ⟨av, ha⟩ = μ then minkowskiEta ν ⟨bv, hb⟩ else 0) -
            (if ⟨av, ha⟩ = ν then minkowskiEta μ ⟨bv, hb⟩ else 0)
          else 0
        else 0

private lemma minkowskiEta_symm (a b : Fin 4) : minkowskiEta a b = minkowskiEta b a := by
  unfold minkowskiEta
  by_cases h : a = b
  · subst h; rfl
  · simp [h, Ne.symm h]

private lemma poincareLorentzGen_apply_castSucc (μ ν a b : Fin 4) :
    poincareLorentzGen μ ν a.castSucc b.castSucc =
      (if a = μ then minkowskiEta ν b else 0) - (if a = ν then minkowskiEta μ b else 0) := by
  unfold poincareLorentzGen
  simp [Fin.castSucc, a.isLt, b.isLt]

private lemma poincareLorentzGen_apply_last_left (μ ν : Fin 4) (b : Fin 5) :
    poincareLorentzGen μ ν 4 b = 0 := by
  unfold poincareLorentzGen
  simp

private lemma poincareLorentzGen_apply_last_right (μ ν : Fin 4) (a : Fin 5) :
    poincareLorentzGen μ ν a 4 = 0 := by
  unfold poincareLorentzGen
  simp

private lemma sum_fin5_split (f : Fin 5 → ℝ) :
    ∑ k : Fin 5, f k = (∑ k : Fin 4, f k.castSucc) + f 4 :=
  Fin.sum_univ_castSucc f

/-- Complete 4D Poincaré Lie Algebra `iso(1, 3)` Bracket Closure Theorem:
in the faithful `5 × 5` affine representation, ALL translation and Lorentz generators satisfy:
1. `[P_μ, P_ν] = 0`,
2. `[L_{μν}, P_ρ] = η_{νρ} • P_μ - η_{μρ} • P_ν`,
3. `[L_{μν}, L_{ρσ}] = η_{νρ} • L_{μσ} - η_{μρ} • L_{νσ} - η_{νσ} • L_{μρ} + η_{μσ} • L_{νρ}`
identically for ALL `μ, ν, ρ, σ : Fin 4`. -/
theorem poincare_iso13_lie_bracket_closure (μ ν ρ σ : Fin 4) :
    (poincareTransGen μ * poincareTransGen ν - poincareTransGen ν * poincareTransGen μ = 0) ∧
    (poincareLorentzGen μ ν * poincareTransGen ρ - poincareTransGen ρ * poincareLorentzGen μ ν =
      minkowskiEta ν ρ • poincareTransGen μ - minkowskiEta μ ρ • poincareTransGen ν) ∧
    (poincareLorentzGen μ ν * poincareLorentzGen ρ σ - poincareLorentzGen ρ σ * poincareLorentzGen μ ν =
      minkowskiEta ν ρ • poincareLorentzGen μ σ - minkowskiEta μ ρ • poincareLorentzGen ν σ -
      minkowskiEta ν σ • poincareLorentzGen μ ρ + minkowskiEta μ σ • poincareLorentzGen ν ρ) := by
  have hne4 : ∀ k : Fin 4, k.castSucc ≠ (4 : Fin 5) := fun k => Fin.castSucc_ne_last k
  refine ⟨?_, ?_, ?_⟩
  · ext a b
    simp only [Matrix.sub_apply, Matrix.zero_apply, Matrix.mul_apply, poincareTransGen, Matrix.of_apply]
    rw [sum_fin5_split, sum_fin5_split]
    have hzero : ∀ x y : Fin 4,
        (∑ k : Fin 4, (if a = x.castSucc ∧ k.castSucc = (4 : Fin 5) then (1 : ℝ) else 0) *
          (if k.castSucc = y.castSucc ∧ b = (4 : Fin 5) then (1 : ℝ) else 0)) +
        (if a = x.castSucc ∧ (4 : Fin 5) = 4 then (1 : ℝ) else 0) *
          (if (4 : Fin 5) = y.castSucc ∧ b = (4 : Fin 5) then (1 : ℝ) else 0) = 0 := by
      intro x y
      have h1 : ∀ k : Fin 4, (if a = x.castSucc ∧ k.castSucc = (4 : Fin 5) then (1 : ℝ) else 0) = 0 := by
        intro k; simp [hne4 k]
      have h2 : (if (4 : Fin 5) = y.castSucc ∧ b = (4 : Fin 5) then (1 : ℝ) else 0) = 0 := by
        simp [(hne4 y).symm]
      simp [h1, h2]
    rw [hzero μ ν, hzero ν μ, sub_self]
  · ext a b
    simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul, Matrix.mul_apply,
      poincareTransGen, Matrix.of_apply]
    rw [sum_fin5_split, sum_fin5_split]
    have hright : ∀ k : Fin 4,
        (if a = ρ.castSucc ∧ k.castSucc = (4 : Fin 5) then (1 : ℝ) else 0) *
          poincareLorentzGen μ ν k.castSucc b = 0 := fun k => by simp [hne4 k]
    simp only [hright, Finset.sum_const_zero, poincareLorentzGen_apply_last_left,
      poincareLorentzGen_apply_last_right, mul_zero, zero_mul, add_zero, sub_zero]
    have hsum_collapse :
        ∑ k : Fin 4, poincareLorentzGen μ ν a k.castSucc *
          (if k.castSucc = ρ.castSucc ∧ b = (4 : Fin 5) then (1 : ℝ) else 0) =
        if b = 4 then poincareLorentzGen μ ν a ρ.castSucc else 0 := by
      by_cases hb : b = 4
      · subst hb
        simp only [and_true, ite_true, Fin.castSucc_inj, mul_ite, mul_one, mul_zero,
          Finset.sum_ite_eq', Finset.mem_univ]
      · simp [hb]
    rw [hsum_collapse]
    by_cases hb : b = 4
    · subst hb
      simp only [ite_true, and_true]
      refine Fin.lastCases ?_ ?_ a
      · have hμ : (4 : Fin 5) ≠ μ.castSucc := (hne4 μ).symm
        have hν : (4 : Fin 5) ≠ ν.castSucc := (hne4 ν).symm
        change poincareLorentzGen μ ν 4 ρ.castSucc =
          minkowskiEta ν ρ * (if (4 : Fin 5) = μ.castSucc then 1 else 0) -
          minkowskiEta μ ρ * (if (4 : Fin 5) = ν.castSucc then 1 else 0)
        simp [poincareLorentzGen_apply_last_left, hμ, hν]
      · intro a4
        simp only [poincareLorentzGen_apply_castSucc, Fin.castSucc_inj]
        split_ifs <;> ring
    · simp [hb]
  · ext a b
    simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
      Matrix.mul_apply]
    rw [sum_fin5_split, sum_fin5_split]
    simp only [poincareLorentzGen_apply_last_left, poincareLorentzGen_apply_last_right,
      mul_zero, add_zero]
    refine Fin.lastCases ?_ ?_ a
    · change (∑ k : Fin 4, poincareLorentzGen μ ν 4 k.castSucc * poincareLorentzGen ρ σ k.castSucc b) -
          (∑ k : Fin 4, poincareLorentzGen ρ σ 4 k.castSucc * poincareLorentzGen μ ν k.castSucc b) =
        minkowskiEta ν ρ * poincareLorentzGen μ σ 4 b - minkowskiEta μ ρ * poincareLorentzGen ν σ 4 b -
        minkowskiEta ν σ * poincareLorentzGen μ ρ 4 b + minkowskiEta μ σ * poincareLorentzGen ν ρ 4 b
      simp [poincareLorentzGen_apply_last_left]
    · intro a4
      refine Fin.lastCases ?_ ?_ b
      · change (∑ k : Fin 4, poincareLorentzGen μ ν a4.castSucc k.castSucc * poincareLorentzGen ρ σ k.castSucc 4) -
            (∑ k : Fin 4, poincareLorentzGen ρ σ a4.castSucc k.castSucc * poincareLorentzGen μ ν k.castSucc 4) =
          minkowskiEta ν ρ * poincareLorentzGen μ σ a4.castSucc 4 - minkowskiEta μ ρ * poincareLorentzGen ν σ a4.castSucc 4 -
          minkowskiEta ν σ * poincareLorentzGen μ ρ a4.castSucc 4 + minkowskiEta μ σ * poincareLorentzGen ν ρ a4.castSucc 4
        simp [poincareLorentzGen_apply_last_right]
      · intro b4
        simp only [poincareLorentzGen_apply_castSucc]
        have hsum_delta : ∀ x y z w : Fin 4,
            ∑ k : Fin 4,
              ((if a4 = x then minkowskiEta y k else 0) - (if a4 = y then minkowskiEta x k else 0)) *
              ((if k = z then minkowskiEta w b4 else 0) - (if k = w then minkowskiEta z b4 else 0)) =
            (if a4 = x then minkowskiEta y z * minkowskiEta w b4 - minkowskiEta y w * minkowskiEta z b4 else 0) -
            (if a4 = y then minkowskiEta x z * minkowskiEta w b4 - minkowskiEta x w * minkowskiEta z b4 else 0) := by
          intro x y z w
          have h1 : ∀ u : Fin 4, ∑ k : Fin 4, minkowskiEta u k *
              ((if k = z then minkowskiEta w b4 else 0) - (if k = w then minkowskiEta z b4 else 0)) =
              minkowskiEta u z * minkowskiEta w b4 - minkowskiEta u w * minkowskiEta z b4 := by
            intro u
            simp only [mul_sub, Finset.sum_sub_distrib, mul_ite, mul_zero,
              Finset.sum_ite_eq', Finset.mem_univ, ite_true]
          simp only [sub_mul, Finset.sum_sub_distrib, ite_mul, zero_mul]
          by_cases hax : a4 = x <;> by_cases hay : a4 = y <;> simp [hax, hay, h1]
        rw [hsum_delta μ ν ρ σ, hsum_delta ρ σ μ ν]
        rw [minkowskiEta_symm σ μ, minkowskiEta_symm σ ν, minkowskiEta_symm ρ μ, minkowskiEta_symm ρ ν]
        split_ifs <;> ring

/-- Convex Forward Light-Cone Closure Theorem: the future causal cone
`V_+ = {p : Fin 4 → ℝ | 0 ≤ p 0 ∧ p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2 ≤ p 0 ^ 2}` is closed under
nonnegative scaling and vector addition (hence every nonnegative combination of Kähler-Wiesbrock
null translations obeys the relativistic spectrum condition `P⁰ ≥ ‖P⃗‖`). -/
theorem poincare_forward_lightcone_closure (p q : Fin 4 → ℝ) (c : ℝ) (hc : 0 ≤ c)
    (hp0 : 0 ≤ p 0) (hp : p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2 ≤ p 0 ^ 2)
    (hq0 : 0 ≤ q 0) (hq : q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2 ≤ q 0 ^ 2) :
    (0 ≤ c * p 0 ∧ (c * p 1) ^ 2 + (c * p 2) ^ 2 + (c * p 3) ^ 2 ≤ (c * p 0) ^ 2) ∧
    (0 ≤ p 0 + q 0 ∧
      (p 1 + q 1) ^ 2 + (p 2 + q 2) ^ 2 + (p 3 + q 3) ^ 2 ≤ (p 0 + q 0) ^ 2) := by
  refine ⟨⟨mul_nonneg hc hp0, ?_⟩, ⟨add_nonneg hp0 hq0, ?_⟩⟩
  · have hscale : (c * p 1) ^ 2 + (c * p 2) ^ 2 + (c * p 3) ^ 2 =
        c ^ 2 * (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2) := by ring
    have hrhs : (c * p 0) ^ 2 = c ^ 2 * p 0 ^ 2 := by ring
    rw [hscale, hrhs]
    exact mul_le_mul_of_nonneg_left hp (sq_nonneg c)
  · -- 3D Cauchy-Schwarz: (p1 q1 + p2 q2 + p3 q3)^2 ≤ (∑ p_i^2)(∑ q_i^2) ≤ (p0 q0)^2
    have hcs : (p 1 * q 1 + p 2 * q 2 + p 3 * q 3) ^ 2 ≤
        (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2) * (q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2) := by
      have hid : (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2) * (q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2) -
          (p 1 * q 1 + p 2 * q 2 + p 3 * q 3) ^ 2 =
          (p 1 * q 2 - p 2 * q 1) ^ 2 + (p 1 * q 3 - p 3 * q 1) ^ 2 + (p 2 * q 3 - p 3 * q 2) ^ 2 := by
        ring
      nlinarith [sq_nonneg (p 1 * q 2 - p 2 * q 1), sq_nonneg (p 1 * q 3 - p 3 * q 1),
        sq_nonneg (p 2 * q 3 - p 3 * q 2)]
    have hprod_le : (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2) * (q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2) ≤ (p 0 * q 0) ^ 2 := by
      have h1 : 0 ≤ p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2 := by positivity
      have h2 : 0 ≤ q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2 := by positivity
      have h3 : (p 1 ^ 2 + p 2 ^ 2 + p 3 ^ 2) * (q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2) ≤ p 0 ^ 2 * q 0 ^ 2 :=
        mul_le_mul hp hq h2 (sq_nonneg (p 0))
      nlinarith
    have hdot_le : p 1 * q 1 + p 2 * q 2 + p 3 * q 3 ≤ p 0 * q 0 := by
      nlinarith [mul_nonneg hp0 hq0]
    nlinarith

/-! ### 3. Transverse `Spin(8)` / `so(8)` `S₃` Triality Algebra and Casimir Invariance -/

/-- Transverse `Spin(8)` / `so(8)` `S₃` Triality Group Relations, Commutative Center vs Qubit
Splitting, and Exact Quadratic Casimir Invariance `C₂(8_v) = C₂(8_s) = C₂(8_c) = 7/2`:
note that the full outer `S₃` triality acts on the Lie algebra `so(8)` and simply connected cover
`Spin(8)` (whereas the adjoint group `PSO(8) = Spin(8)/(ℤ₂ × ℤ₂) = SO(8)/{±1}` carries the full
`S₃` triality, while the intermediate orthogonal group `SO(8)` itself carries only a `ℤ₂` outer
automorphism induced by `O(8)\SO(8)` reflection conjugation whose lift to `Spin(8)` exchanges
`8_s ↔ 8_c`; the spinor representations `8_s, 8_c` do not descend to `SO(8)`). On the 3-dimensional triality permutation module
(`8_v, 8_s, 8_c`), the 3-cycle `R` and transposition `S` satisfy `R³ = 1`, `S² = 1`, `(RS)² = 1`,
`[R, S] v_triv = 0` on the 1D commutative center, `[R, S] v_qubit ≠ 0` on the 2D triality qubit,
and all three 8D representations share the exact Weyl Casimir `C₂(λ) = ⟨λ, λ + 2 ρ_{D₄}⟩ / 2 = 7/2`. -/
theorem so8_triality_s3_relations_and_casimir :
    let R : Matrix (Fin 3) (Fin 3) ℝ := !![0, 0, 1; 1, 0, 0; 0, 1, 0]
    let S : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; 1, 0, 0; 0, 0, 1]
    let v_center : Fin 3 → ℝ := ![1, 1, 1]
    let v_qubit : Fin 3 → ℝ := ![1, -1, 0]
    let c2 : (Fin 4 → ℝ) → ℝ := fun w =>
      let rho : Fin 4 → ℝ := ![3, 2, 1, 0]
      (1 / 2 : ℝ) * ∑ i : Fin 4, w i * (w i + 2 * rho i)
    R * R * R = 1 ∧
    S * S = 1 ∧
    (R * S) * (R * S) = 1 ∧
    (R * S - S * R).mulVec v_center = 0 ∧
    (R * S - S * R).mulVec v_qubit ≠ 0 ∧
    c2 ![1, 0, 0, 0] = 7 / 2 ∧
    c2 ![1 / 2, 1 / 2, 1 / 2, 1 / 2] = 7 / 2 ∧
    c2 ![1 / 2, 1 / 2, 1 / 2, -(1 / 2)] = 7 / 2 := by
  intro R S v_center v_qubit c2
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp [R, Matrix.mul_apply, Fin.sum_univ_three]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [S, Matrix.mul_apply, Fin.sum_univ_three]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [R, S, Matrix.mul_apply, Fin.sum_univ_three]
  · ext i; fin_cases i <;>
      simp [R, S, v_center, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
  · intro h
    have h0 := congrFun h 0
    simp [R, S, v_qubit, Matrix.mulVec, dotProduct, Fin.sum_univ_three] at h0
  · dsimp [c2]; simp [Fin.sum_univ_four]; norm_num
  · dsimp [c2]; simp [Fin.sum_univ_four]; norm_num
  · dsimp [c2]; simp [Fin.sum_univ_four]; norm_num

/-! ### 4. Global Total-Energy Recoil Conservation and WAY Incoherent Breakdown -/

/-- Exact Global Unitary Total-Energy Conservation (Zero Pre-Tuned Recoil):
for EVERY finite-dimensional unitary `U` (`U * Uᴴ = 1`, `Uᴴ * U = 1`) commuting with the
total unperturbed Hamiltonian `H₀` (`U * H₀ = H₀ * U`), Heisenberg evolution preserves `H₀`
identically (`Uᴴ * H₀ * U = H₀`) and total energy `Re Tr((U ρ Uᴴ) H₀) = Re Tr(ρ H₀)` holds for
EVERY state `ρ` without state-dependent pre-tuning. -/
theorem total_energy_recoil_conservation {ι : Type*} [Fintype ι] [DecidableEq ι]
    (H₀ U ρ : Matrix ι ι ℂ)
    (hU_left : Uᴴ * U = 1) (hcomm : U * H₀ = H₀ * U) :
    Uᴴ * H₀ * U = H₀ ∧
    ((U * ρ * Uᴴ) * H₀).trace.re = (ρ * H₀).trace.re := by
  have hheis : Uᴴ * H₀ * U = H₀ := by
    calc Uᴴ * H₀ * U = Uᴴ * (H₀ * U) := Matrix.mul_assoc _ _ _
      _ = Uᴴ * (U * H₀) := by rw [← hcomm]
      _ = (Uᴴ * U) * H₀ := (Matrix.mul_assoc _ _ _).symm
      _ = H₀ := by rw [hU_left, Matrix.one_mul]
  refine ⟨hheis, ?_⟩
  have htr : ((U * ρ * Uᴴ) * H₀).trace = (ρ * H₀).trace := by
    calc ((U * ρ * Uᴴ) * H₀).trace
        = (U * (ρ * Uᴴ * H₀)).trace := by simp only [Matrix.mul_assoc]
      _ = ((ρ * Uᴴ * H₀) * U).trace := Matrix.trace_mul_comm U _
      _ = (ρ * (Uᴴ * H₀ * U)).trace := by simp only [Matrix.mul_assoc]
      _ = (ρ * H₀).trace := by rw [hheis]
  rw [htr]

/-- Ozawa / Kuramochi-Tajima WAY Lower-Bound Monotonicity Core:
under the input WAY lower-bound inequality `c ≤ ε * √(F_S + F_C)` (`c > 0, F_S > 0, F_C ≥ 0`):
1. Increasing coherent clock QFI `F_C > 0` strictly lowers the *lower bound*
   `c / √(F_S + F_C) < c / √F_S` (this strictly proves monotonicity of the lower bound in `F_C`,
   NOT universal reduction of actual measurement error `ε`; see
   `clock_phase_flip_and_cat_error_counterexamples`),
2. Setting `F_C = 0` (any incoherent thermal clock commuting with `H_C`) enforces the irreducible
   breakdown floor `c / √F_S ≤ ε` independent of clock Hilbert-space dimension. -/
theorem ozawa_way_incoherent_breakdown_bound (c F_S F_C ε : ℝ)
    (hc : 0 < c) (hFS : 0 < F_S) (hFC : 0 ≤ F_C)
    (hway : c ≤ ε * Real.sqrt (F_S + F_C)) :
    (c / Real.sqrt (F_S + F_C) ≤ ε) ∧
    (0 < F_C → c / Real.sqrt (F_S + F_C) < c / Real.sqrt F_S) ∧
    (F_C = 0 → c / Real.sqrt F_S ≤ ε) := by
  have hrt_tot : 0 < Real.sqrt (F_S + F_C) := Real.sqrt_pos.mpr (by linarith)
  have hrt_S : 0 < Real.sqrt F_S := Real.sqrt_pos.mpr hFS
  have h1 : c / Real.sqrt (F_S + F_C) ≤ ε := (div_le_iff₀ hrt_tot).mpr hway
  refine ⟨h1, ?_, ?_⟩
  · intro hFC_pos
    apply div_lt_div_of_pos_left hc hrt_S
    exact Real.sqrt_lt_sqrt hFS.le (by linarith)
  · intro hFC0
    rw [hFC0, add_zero] at h1
    exact h1

/-- Explicit 12-level clock phase-flip and cat-state error counterexamples showing that high
clock quantum Fisher information `F_C` alone does NOT guarantee small measurement error `ε`:
for `F_C(v) = 4 Var_v(H_C)` (`H_C = diag(0, 1, ..., 11)`) and nearest-neighbor overlap
`S(v) = ∑_{n=0}^{10} v_n v_{n+1}`:
1. For any normalized real clock amplitudes `a : Fin 12 → ℝ` (`∑ a_n² = 1`) with `S(a) > 0`,
   flipping signs `b_n := (-1)^n a_n` preserves identical energy probabilities `b_n² = a_n²`,
   normalization, and quantum Fisher information `F_C(b) = F_C(a)`, yet strictly reverses overlap
   `S(b) = -S(a) < 0` and pushes `ε_alt² := 2 - 2 S(b) = 2 + 2 S(a) > 2 > 1`.
2. For the two-level cat clock `c₀ = c₁₁ = 1 / √2` (other `c_n = 0`), `∑ c_n² = 1` and
   `F_C(c) = 121 > 0`, yet `S(c) = 0` so `ε_cat² := 2 - 2 S(c) = 2 > 1`. -/
theorem clock_phase_flip_and_cat_error_counterexamples (a : Fin 12 → ℝ)
    (hnorm : ∑ n : Fin 12, (a n) ^ 2 = 1)
    (hS_pos : 0 < ∑ n : Fin 11, a n.castSucc * a n.succ) :
    let F_C : (Fin 12 → ℝ) → ℝ := fun v =>
      4 * ((∑ n : Fin 12, ((n : ℕ) : ℝ) ^ 2 * (v n) ^ 2) -
        (∑ n : Fin 12, ((n : ℕ) : ℝ) * (v n) ^ 2) ^ 2)
    let ov : (Fin 12 → ℝ) → ℝ := fun v => ∑ n : Fin 11, v n.castSucc * v n.succ
    let b : Fin 12 → ℝ := fun n => (-1 : ℝ) ^ (n : ℕ) * a n
    let cat : Fin 12 → ℝ := fun n => if n = 0 ∨ n = 11 then 1 / Real.sqrt 2 else 0
    ((∀ n : Fin 12, (b n) ^ 2 = (a n) ^ 2) ∧
      (∑ n : Fin 12, (b n) ^ 2 = 1) ∧
      F_C b = F_C a ∧
      ov b = -(ov a) ∧
      ov b < 0 ∧
      2 - 2 * ov b = 2 + 2 * ov a ∧
      2 < 2 - 2 * ov b) ∧
    ((∑ n : Fin 12, (cat n) ^ 2 = 1) ∧
      F_C cat = 121 ∧
      ov cat = 0 ∧
      2 - 2 * ov cat = 2) := by
  intro F_C ov b cat
  have hb_sq : ∀ n : Fin 12, (b n) ^ 2 = (a n) ^ 2 := by
    intro n
    dsimp only [b]
    rw [mul_pow, ← pow_mul, mul_comm (n : ℕ) 2, pow_mul]
    norm_num
  have hb_norm : ∑ n : Fin 12, (b n) ^ 2 = 1 := by
    simp_rw [hb_sq]; exact hnorm
  have hb_qfi : F_C b = F_C a := by
    dsimp only [F_C]
    simp_rw [hb_sq]
  have hb_ov : ov b = -(ov a) := by
    dsimp only [ov, b]
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun n _ => ?_
    simp only [Fin.val_castSucc, Fin.val_succ, pow_succ]
    have hsq1 : ((-1 : ℝ) ^ (n : ℕ)) * ((-1 : ℝ) ^ (n : ℕ)) = 1 := by
      rw [← sq, ← pow_mul, mul_comm (n : ℕ) 2, pow_mul]
      norm_num
    calc (-1 : ℝ) ^ (n : ℕ) * a n.castSucc * ((-1 : ℝ) ^ (n : ℕ) * (-1) * a n.succ)
        = ((-1 : ℝ) ^ (n : ℕ) * (-1 : ℝ) ^ (n : ℕ)) * (-(a n.castSucc * a n.succ)) := by ring
      _ = 1 * (-(a n.castSucc * a n.succ)) := by rw [hsq1]
      _ = -(a n.castSucc * a n.succ) := one_mul _
  have hsum_011 : ∀ f : Fin 12 → ℝ, (∀ n : Fin 12, n ≠ 0 → n ≠ 11 → f n = 0) →
      ∑ n : Fin 12, f n = f 0 + f 11 := by
    intro f hf
    rw [← Finset.sum_subset (s₁ := ({0, 11} : Finset (Fin 12))) (Finset.subset_univ _)]
    · rw [Finset.sum_pair (by decide)]
    · intro n _ hn
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hn
      exact hf n hn.1 hn.2
  have hcat_sq : ∀ n : Fin 12, (cat n) ^ 2 = if n = 0 ∨ n = 11 then (1 / 2 : ℝ) else 0 := by
    intro n
    dsimp only [cat]
    split_ifs
    · rw [div_pow, one_pow, Real.sq_sqrt (by norm_num)]
    · norm_num
  have hcat_norm : ∑ n : Fin 12, (cat n) ^ 2 = 1 := by
    rw [hsum_011 (fun n => (cat n) ^ 2)]
    · rw [hcat_sq 0, hcat_sq 11]; norm_num
    · intro n h0 h11
      rw [hcat_sq n]
      simp [h0, h11]
  have hcat_qfi : F_C cat = 121 := by
    dsimp only [F_C]
    have hmean : ∑ n : Fin 12, ((n : ℕ) : ℝ) * (cat n) ^ 2 = 11 / 2 := by
      rw [hsum_011 (fun n => ((n : ℕ) : ℝ) * (cat n) ^ 2)]
      · rw [hcat_sq 0, hcat_sq 11]
        norm_num
      · intro n h0 h11
        rw [hcat_sq n]
        simp [h0, h11]
    have hsq_mean : ∑ n : Fin 12, ((n : ℕ) : ℝ) ^ 2 * (cat n) ^ 2 = 121 / 2 := by
      rw [hsum_011 (fun n => ((n : ℕ) : ℝ) ^ 2 * (cat n) ^ 2)]
      · rw [hcat_sq 0, hcat_sq 11]
        norm_num
      · intro n h0 h11
        rw [hcat_sq n]
        simp [h0, h11]
    rw [hmean, hsq_mean]
    norm_num
  have hcat_ov : ov cat = 0 := by
    dsimp only [ov, cat]
    refine Finset.sum_eq_zero fun n _ => ?_
    have hlt : n.val < 11 := n.isLt
    by_cases h0 : n.castSucc = (0 : Fin 12) ∨ n.castSucc = (11 : Fin 12)
    · have hn0 : n.val = 0 := by
        rcases h0 with h0 | h11
        · exact congrArg Fin.val h0
        · have : n.val = 11 := congrArg Fin.val h11
          omega
      have hsucc : ¬ (n.succ = (0 : Fin 12) ∨ n.succ = (11 : Fin 12)) := by
        rintro (hs | hs)
        · have : n.val + 1 = 0 := congrArg Fin.val hs; omega
        · have : n.val + 1 = 11 := congrArg Fin.val hs; omega
      simp only [h0, hsucc, ↓reduceIte, mul_zero]
    · simp only [h0, ↓reduceIte, zero_mul]
  refine ⟨⟨hb_sq, hb_norm, hb_qfi, hb_ov, by linarith, by linarith, by linarith⟩,
    ⟨hcat_norm, hcat_qfi, hcat_ov, by rw [hcat_ov]; norm_num⟩⟩

/-! ### 5. General Non-PVM Pareto Boundary and Araki-Woods Sparse-Burst Divisibility Gap -/

/-- General Non-PVM `d > M` Operational Pareto Boundary & Strict Lüders Obstruction:
for an unsharp effect eigenvalue `μ₀ ∈ (0, 1)` and sharp-eigenspace overlap `q_sharp ∈ [0, μ₀]`,
let `ρ̃ := 1 - q_sharp / μ₀ ∈ [0, 1]`. Whenever forward repeatability defect `δ_F ≥ (1 - μ₀) ρ̃`
and backward non-sharp leakage `δ_B ≥ μ₀ ρ̃`:
1. The exact Pareto trade-off `δ_F + δ_B ≥ ρ̃` holds unconditionally,
2. Any Lüders instrument (`q_sharp = 0`) suffers the irreducible unit obstruction `δ_F + δ_B ≥ 1`,
3. Complete sharp-subspace evacuation (`q_sharp = μ₀`, achievable when `d > M`) drives `ρ̃ = 0`. -/
theorem non_pvm_pareto_boundary_and_luders_obstruction (μ₀ q_sharp δ_F δ_B : ℝ)
    (hμ0 : 0 < μ₀) (hμ1 : μ₀ < 1)
    (hq0 : 0 ≤ q_sharp) (hq1 : q_sharp ≤ μ₀)
    (hF : (1 - μ₀) * (1 - q_sharp / μ₀) ≤ δ_F)
    (hB : μ₀ * (1 - q_sharp / μ₀) ≤ δ_B) :
    let ρ_tilde := 1 - q_sharp / μ₀
    (0 ≤ ρ_tilde ∧ ρ_tilde ≤ 1) ∧
    (0 ≤ δ_F ∧ 0 ≤ δ_B) ∧
    (ρ_tilde ≤ δ_F + δ_B) ∧
    (q_sharp = 0 → 1 ≤ δ_F + δ_B) ∧
    (q_sharp = μ₀ → ρ_tilde = 0) := by
  intro ρ_tilde
  have hqdiv0 : 0 ≤ q_sharp / μ₀ := div_nonneg hq0 hμ0.le
  have hqdiv1 : q_sharp / μ₀ ≤ 1 := (div_le_one hμ0).mpr hq1
  have hrt0 : 0 ≤ ρ_tilde := by dsimp [ρ_tilde]; linarith
  have hsum : ρ_tilde ≤ δ_F + δ_B := by dsimp [ρ_tilde]; linarith
  have hδF0 : 0 ≤ δ_F := le_trans (mul_nonneg (by linarith) hrt0) hF
  have hδB0 : 0 ≤ δ_B := le_trans (mul_nonneg hμ0.le hrt0) hB
  refine ⟨⟨hrt0, by dsimp [ρ_tilde]; linarith⟩, ⟨hδF0, hδB0⟩, hsum, ?_, ?_⟩
  · intro hq_zero
    have hrt1 : ρ_tilde = 1 := by dsimp [ρ_tilde]; rw [hq_zero, zero_div, sub_zero]
    linarith
  · intro hq_eq
    dsimp [ρ_tilde]
    rw [hq_eq, div_self hμ0.ne', sub_self]

/-- Unconditional spectral non-PVM defect identity and upper bound:
for any finite effect spectrum `e : ι → ℝ`, sharp projector indicator `p : ι → ℝ`
(`p i ∈ {0, 1}`) satisfying `p i ≤ e i ≤ p i + μ₀ (1 - p i)` (`μ₀ ∈ (0, 1)`), and
post-measurement probabilities `w : ι → ℝ` (`w i ≥ 0`, `∑ w i = 1`), setting
`δ_F := 1 - ∑ w i e i`, `δ_B := ∑ w i (e i - p i)`, and `ρ̃ := 1 - ∑ w i p i`:
1. `0 ≤ ρ̃ ≤ 1`, `0 ≤ δ_F`, `0 ≤ δ_B`,
2. Unconditional exact identity: `δ_F + δ_B = ρ̃`,
3. Unconditional lower bound on forward defect: `(1 - μ₀) ρ̃ ≤ δ_F`,
4. Unconditional *upper* bound on backward leakage: `δ_B ≤ μ₀ ρ̃`, with equality if and only if
   every positive-weight mode saturates `e i = p i + μ₀ (1 - p i)` (showing why the reverse
   inequality `δ_B ≥ μ₀ ρ̃` in `non_pvm_pareto_boundary_and_luders_obstruction` is a conditional
   flat-unsharp-spectrum assumption on the instrument). -/
theorem non_pvm_defect_identity_and_upper_bound {ι : Type*} (s : Finset ι)
    (μ₀ : ℝ) (e p w : ι → ℝ)
    (hμ0 : 0 < μ₀) (hμ1 : μ₀ < 1)
    (hp : ∀ i ∈ s, p i = 0 ∨ p i = 1)
    (he_lo : ∀ i ∈ s, p i ≤ e i)
    (he_hi : ∀ i ∈ s, e i ≤ p i + μ₀ * (1 - p i))
    (hw0 : ∀ i ∈ s, 0 ≤ w i) (hw1 : ∑ i ∈ s, w i = 1) :
    let δ_F : ℝ := 1 - ∑ i ∈ s, w i * e i
    let δ_B : ℝ := ∑ i ∈ s, w i * (e i - p i)
    let ρ_tilde : ℝ := 1 - ∑ i ∈ s, w i * p i
    (0 ≤ ρ_tilde ∧ ρ_tilde ≤ 1) ∧
    (0 ≤ δ_F ∧ 0 ≤ δ_B) ∧
    (δ_F + δ_B = ρ_tilde) ∧
    ((1 - μ₀) * ρ_tilde ≤ δ_F) ∧
    (δ_B ≤ μ₀ * ρ_tilde) ∧
    (δ_B = μ₀ * ρ_tilde ↔ ∀ i ∈ s, w i = 0 ∨ e i = p i + μ₀ * (1 - p i)) := by
  intro δ_F δ_B ρ_tilde
  have hp_bounds : ∀ i ∈ s, 0 ≤ p i ∧ p i ≤ 1 := by
    intro i hi
    rcases hp i hi with h0 | h1 <;> [exact ⟨by linarith, by linarith⟩; exact ⟨by linarith, by linarith⟩]
  have he_le1 : ∀ i ∈ s, e i ≤ 1 := by
    intro i hi
    have hhi := he_hi i hi
    have hp1 := (hp_bounds i hi).2
    nlinarith
  have hsum_p_ge0 : 0 ≤ ∑ i ∈ s, w i * p i :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hw0 i hi) (hp_bounds i hi).1
  have hsum_p_le1 : ∑ i ∈ s, w i * p i ≤ 1 := by
    calc ∑ i ∈ s, w i * p i ≤ ∑ i ∈ s, w i * 1 :=
          Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hp_bounds i hi).2 (hw0 i hi)
      _ = 1 := by simp [hw1]
  have hsum_e_le1 : ∑ i ∈ s, w i * e i ≤ 1 := by
    calc ∑ i ∈ s, w i * e i ≤ ∑ i ∈ s, w i * 1 :=
          Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (he_le1 i hi) (hw0 i hi)
      _ = 1 := by simp [hw1]
  have hδF0 : 0 ≤ δ_F := by dsimp only [δ_F]; linarith
  have hδB0 : 0 ≤ δ_B :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hw0 i hi) (sub_nonneg.mpr (he_lo i hi))
  have hid : δ_F + δ_B = ρ_tilde := by
    dsimp only [δ_F, δ_B, ρ_tilde]
    have hsplit : ∑ i ∈ s, w i * (e i - p i) =
        (∑ i ∈ s, w i * e i) - ∑ i ∈ s, w i * p i := by
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun i _ => by ring
    linarith
  have hgap_eq : μ₀ * ρ_tilde - δ_B =
      ∑ i ∈ s, w i * (p i + μ₀ * (1 - p i) - e i) := by
    dsimp only [ρ_tilde, δ_B]
    have h1 : μ₀ * (1 - ∑ i ∈ s, w i * p i) = ∑ i ∈ s, w i * (μ₀ * (1 - p i)) := by
      have hrew : 1 - ∑ i ∈ s, w i * p i = ∑ i ∈ s, w i * (1 - p i) := by
        calc 1 - ∑ i ∈ s, w i * p i = (∑ i ∈ s, w i) - ∑ i ∈ s, w i * p i := by rw [hw1]
          _ = ∑ i ∈ s, (w i - w i * p i) := (Finset.sum_sub_distrib _ _).symm
          _ = ∑ i ∈ s, w i * (1 - p i) := Finset.sum_congr rfl fun i _ => by ring
      rw [hrew, Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => by ring
    rw [h1, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => by ring
  have hgap_nn : ∀ i ∈ s, 0 ≤ w i * (p i + μ₀ * (1 - p i) - e i) := fun i hi =>
    mul_nonneg (hw0 i hi) (sub_nonneg.mpr (he_hi i hi))
  have hδB_ub : δ_B ≤ μ₀ * ρ_tilde := by
    have hnn : 0 ≤ ∑ i ∈ s, w i * (p i + μ₀ * (1 - p i) - e i) :=
      Finset.sum_nonneg hgap_nn
    linarith
  have hδF_lb : (1 - μ₀) * ρ_tilde ≤ δ_F := by linarith
  have heq_iff : δ_B = μ₀ * ρ_tilde ↔ ∀ i ∈ s, w i = 0 ∨ e i = p i + μ₀ * (1 - p i) := by
    have hzero : δ_B = μ₀ * ρ_tilde ↔ ∑ i ∈ s, w i * (p i + μ₀ * (1 - p i) - e i) = 0 := by
      constructor <;> intro h <;> linarith
    rw [hzero, Finset.sum_eq_zero_iff_of_nonneg hgap_nn]
    constructor
    · intro hall i hi
      rcases mul_eq_zero.mp (hall i hi) with hwz | hdiffz
      · exact Or.inl hwz
      · exact Or.inr (by linarith)
    · intro hall i hi
      rcases hall i hi with hwz | heq
      · rw [hwz, zero_mul]
      · rw [heq]; ring
  exact ⟨⟨by dsimp only [ρ_tilde]; linarith, by dsimp only [ρ_tilde]; linarith⟩,
    ⟨hδF0, hδB0⟩, hid, hδF_lb, hδB_ub, heq_iff⟩

/-- Super-exponential Araki-Woods sparse-burst scale sequence `a(m) = 2^(m²)`. -/
def sparseBurstScale (m : ℕ) : ℕ :=
  2 ^ (m ^ 2)

/-- Araki-Woods Sparse-Burst Type `III₀` Divisibility Gap Theorem:
for `sparseBurstScale m = 2^(m²)`:
1. Exact divisibility chain `m ≤ j → sparseBurstScale m ∣ sparseBurstScale j`,
2. For EVERY threshold `M₀ : ℕ`, EVERY finite index set `s : Finset ℕ` with `∀ j ∈ s, M₀ ≤ j`,
   and EVERY integer coefficient family `k : ℕ → ℤ`, the burst combination
   `S = ∑ j ∈ s, k j * (sparseBurstScale j : ℤ)` is divisible by `(sparseBurstScale M₀ : ℤ)`,
3. Consequently, ANY non-zero burst combination satisfies the exact spectral-gap lower bound
   `(sparseBurstScale M₀ : ℤ) ≤ |S|`. -/
theorem araki_woods_sparse_burst_divisibility_gap :
    (∀ m j : ℕ, m ≤ j → sparseBurstScale m ∣ sparseBurstScale j) ∧
    (∀ (M₀ : ℕ) (s : Finset ℕ) (k : ℕ → ℤ), (∀ j ∈ s, M₀ ≤ j) →
      ((sparseBurstScale M₀ : ℤ) ∣ ∑ j ∈ s, k j * (sparseBurstScale j : ℤ)) ∧
      ((∑ j ∈ s, k j * (sparseBurstScale j : ℤ)) ≠ 0 →
        (sparseBurstScale M₀ : ℤ) ≤ |∑ j ∈ s, k j * (sparseBurstScale j : ℤ)|)) := by
  have hdiv_nat : ∀ m j : ℕ, m ≤ j → sparseBurstScale m ∣ sparseBurstScale j := by
    intro m j hmj
    unfold sparseBurstScale
    exact pow_dvd_pow 2 (Nat.pow_le_pow_left hmj 2)
  refine ⟨hdiv_nat, ?_⟩
  intro M₀ s k hs
  have hdiv_sum : (sparseBurstScale M₀ : ℤ) ∣ ∑ j ∈ s, k j * (sparseBurstScale j : ℤ) := by
    apply Finset.dvd_sum
    intro j hj
    have hdj : (sparseBurstScale M₀ : ℤ) ∣ (sparseBurstScale j : ℤ) :=
      Int.ofNat_dvd.mpr (hdiv_nat M₀ j (hs j hj))
    exact dvd_mul_of_dvd_right hdj (k j)
  refine ⟨hdiv_sum, ?_⟩
  intro hne
  have hdiv_abs : (sparseBurstScale M₀ : ℤ) ∣ |∑ j ∈ s, k j * (sparseBurstScale j : ℤ)| := by
    rcases hdiv_sum with ⟨c, hc⟩
    rcases abs_cases (∑ j ∈ s, k j * (sparseBurstScale j : ℤ)) with ⟨h1, _⟩ | ⟨h1, _⟩
    · exact ⟨c, by linarith⟩
    · exact ⟨-c, by linarith⟩
  have habs_pos : 0 < |∑ j ∈ s, k j * (sparseBurstScale j : ℤ)| := abs_pos.mpr hne
  exact Int.le_of_dvd habs_pos hdiv_abs

end OSTQD_P11.ModularPoincareTrialityBridge
