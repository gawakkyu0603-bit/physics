import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Tactic

/-!
# OSTQD_P11.BFGParquetCasimirIR

Machine-checked algebraic, analytic, and spectral cores for Theorem 3:
1. 10D Background-Field Gauge (BFG) `O(D)` 4-index tensor algebra and exact `D = 9` uniqueness
   of bosonic-fermionic cancellation (`M_BFG + M_box = 0 ↔ D = 9`), contrasted with the axial
   `A₀ = 0` gauge residual `2 M_YM` and rank-2 linear independence.
2. Universal `O(D)` crossing-symmetric planar Parquet trace identity `Tr(M₀ M_tot) = 2 D (D - 1) c_A`,
   exact antisymmetric-channel IR reduction `γ_r^{Parq} = 1`, and strict real-branch monotonicity
   of the discrete `O(D)` Parquet system (`A' > 9/17 > 0`, `4 B' > 1/34 > 0`, `B → +∞` as `A → 1⁻`).
3. Conformal Hubbard-Stratonovich ring evaluation at D0-brane dimension `Δ_B = 1/10`:
   exact trigonometric identity `f_HS(1/10; γ_r) = 6 / (γ_r √5) > 1` for all `0 < γ_r ≤ 1`.
4. All-order `Q`-symmetric 2PI topological relative-scaling identity
   `δ_B(V₄, V_Y) = δ_F(V₄, V_Y) = V₄ (4 Δ_B - 1) + 3 V_Y Δ_B` (relative to the inverse propagator,
   defined whenever a line of that species is present), bare-vertex `Δ_B ≥ 1/4` No-Go,
   dressed-skeleton Yukawa IR-divergence No-Go (`3 Δ_B + γ_V = -3 Δ_B < 0` for all `Δ_B > 0`),
   and gapped `Q`-2PI exponential freeze-out (`T^{-p} e^{-m₀/T} → 0` as `T → 0⁺`).
5. Non-SUSY 2PI zero-point-energy additive budget saturation, finite-`N` fermionic KMS strict
   concavity `g_β''(w) < 0` with finite-`N` Jensen bound, pure-bosonic Simon-Hölder spectral
   inequality `(∑ μ_a)³ ≤ (∑ √μ_a)² (∑ μ_a²)`, conditional scalar AM-GM energy wrapper (`hE` input,
   used only for the conditional `K₄ = 10/9` planar comparison benchmark `4.5978` in units of
   `N² λ^(1/3)`, distinct from the excitation gap `E₁ - E₀`), and one-loop
   SUSY flat-valley thermal attraction `8 T ln tanh(ω / (2T)) < 0`.
-/

open scoped BigOperators
open Filter Topology

namespace OSTQD_P11.BFGParquetCasimirIR

/-! ### 1. 10D BFG `O(D)` Tensor Algebra and Exact `D = 9` Uniqueness -/

/-- Element `e₁ E₁ + e₂ E₂ + e₃ E₃` of the 3-dimensional `O(D)`-invariant 4-index tensor algebra
spanned by `E₁ = δ_{12} δ_{34}`, `E₂ = δ_{14} δ_{23}`, and `E₃ = δ_{13} δ_{24}`. -/
structure ODTensorTriple where
  e₁ : ℝ
  e₂ : ℝ
  e₃ : ℝ

/-- Scalar, antisymmetric, and traceless-symmetric projector eigenvalues `(c_S, c_A, c_Y)` of an
`O(D)`-invariant 4-index tensor `t`. -/
def odChannelProject (D : ℝ) (t : ODTensorTriple) : ℝ × ℝ × ℝ :=
  (D * t.e₁ + t.e₂ + t.e₃, t.e₂ - t.e₃, t.e₂ + t.e₃)

/-- Exact s-channel tensor product `a ⋆_D b` in the `O(D)`-invariant 4-index tensor algebra,
computed via diagonalization onto the orthogonal projectors `(P_scal, P_anti, P_sym)`. -/
noncomputable def odTensorMul (D : ℝ) (a b : ODTensorTriple) : ODTensorTriple :=
  let pa := odChannelProject D a
  let pb := odChannelProject D b
  let cs := pa.1 * pb.1
  let ca := pa.2.1 * pb.2.1
  let cy := pa.2.2 * pb.2.2
  ⟨(cs - cy) / D, (cy + ca) / 2, (cy - ca) / 2⟩

/-- Crossing involution `(i₁, i₂; i₄, i₃) ↦ (i₁, i₄; i₂, i₃)` swapping `E₁ ↔ E₂` and fixing `E₃`. -/
def odCross (t : ODTensorTriple) : ODTensorTriple :=
  ⟨t.e₂, t.e₁, t.e₃⟩

private def odAdd (a b : ODTensorTriple) : ODTensorTriple :=
  ⟨a.e₁ + b.e₁, a.e₂ + b.e₂, a.e₃ + b.e₃⟩

private def odSmul (c : ℝ) (a : ODTensorTriple) : ODTensorTriple :=
  ⟨c * a.e₁, c * a.e₂, c * a.e₃⟩

/-- 10D Background-Field Gauge `D = 9` Uniqueness Theorem: for `(D + 1)`-dimensional Yang-Mills
quantum mechanics with `D` transverse bosons and `N_f = 2(D - 1)` superpartner fermions, the
sum of the 1-loop BFG bosonic-plus-ghost tensor `M_BFG = -(1/2)(M_s² + M_t²) - 2 M_YM` and
the fermion box `M_box = (D - 1)(E₁ + E₂ - E₃)` equals `((D - 9)/2, (D - 9)/2, 9 - D)`,
vanishing identically if and only if `D = 9` (10D SYM / 16-supercharge BFSS). -/
theorem bfg_10d_d9_uniqueness_theorem (D : ℝ) (hD : D ≠ 0) :
    let M_YM : ODTensorTriple := ⟨1, 1, -2⟩
    let M_s2 := odTensorMul D M_YM M_YM
    let M_t2 := odCross M_s2
    let M_st := odSmul (-(1 / 2 : ℝ)) (odAdd M_s2 M_t2)
    let M_bfg := odAdd M_st (odSmul (-2) M_YM)
    let M_box := odSmul (D - 1) ⟨1, 1, -1⟩
    let M_tot := odAdd M_bfg M_box
    M_tot = ⟨(D - 9) / 2, (D - 9) / 2, 9 - D⟩ ∧
    (M_tot = ⟨0, 0, 0⟩ ↔ D = 9) := by
  intro M_YM M_s2 M_t2 M_st M_bfg M_box M_tot
  have hs2 : M_s2 = ⟨D - 2, 5, -4⟩ := by
    dsimp [M_s2, M_YM, odTensorMul, odChannelProject]
    congr 1
    · field_simp [hD]; ring
    · norm_num
    · norm_num
  have htot : M_tot = ⟨(D - 9) / 2, (D - 9) / 2, 9 - D⟩ := by
    dsimp [M_tot, M_bfg, M_st, M_t2, M_box, M_YM, odCross, odAdd, odSmul]
    rw [hs2]
    congr 1 <;> ring
  refine ⟨htot, ?_⟩
  rw [htot]
  constructor
  · intro h
    have h3 : 9 - D = 0 := congrArg ODTensorTriple.e₃ h
    linarith
  · intro h9
    subst h9
    congr 1 <;> norm_num

/-- Axial `A₀ = 0` gauge residual and rank-2 linear independence at `D = 9`: without the
BFG `A₀`/Faddeev-Popov ghost term `-2 M_YM`, the 1-loop sum `M_st + M_box` leaves the non-zero
residual `2 M_YM` with `(P_scal, P_anti, P_sym)` channel eigenvalues `(16, 6, -2)`, and
`{M_YM, M_box}` spans a strictly 2-dimensional subspace of the `O(9)` tensor algebra. -/
theorem bfg_vs_a0_gauge_residual_and_rank2 :
    let M_YM : ODTensorTriple := ⟨1, 1, -2⟩
    let M_s2 := odTensorMul 9 M_YM M_YM
    let M_st := odSmul (-(1 / 2 : ℝ)) (odAdd M_s2 (odCross M_s2))
    let M_box := odSmul 8 ⟨1, 1, -1⟩
    let M_A0 := odAdd M_st M_box
    M_A0 = odSmul 2 M_YM ∧
    odChannelProject 9 M_A0 = (16, 6, -2) ∧
    (∀ α β : ℝ, odAdd (odSmul α M_YM) (odSmul β M_box) = ⟨0, 0, 0⟩ → α = 0 ∧ β = 0) := by
  intro M_YM M_s2 M_st M_box M_A0
  have hA0 : M_A0 = odSmul 2 M_YM := by
    dsimp [M_A0, M_st, M_s2, M_box, M_YM, odTensorMul, odChannelProject, odCross, odAdd, odSmul]
    congr 1 <;> norm_num
  have hproj : odChannelProject 9 M_A0 = (16, 6, -2) := by
    rw [hA0]
    dsimp [M_YM, odSmul, odChannelProject]
    norm_num
  refine ⟨hA0, hproj, ?_⟩
  intro α β h
  have h1 : α * 1 + β * (8 * 1) = 0 := congrArg ODTensorTriple.e₁ h
  have h3 : α * (-2) + β * (8 * (-1)) = 0 := congrArg ODTensorTriple.e₃ h
  exact ⟨by linarith, by linarith⟩

/-! ### 2. Universal `O(D)` Planar Parquet IR Reduction (`γ_r^{Parq} = 1`) -/

/-- Universal `O(D)` crossing-symmetric planar Parquet trace and antisymmetric-channel theorem:
1. For EVERY `D ∈ ℝ` and EVERY crossing-symmetric tensor `M = ⟨a, a, c⟩`, the channel-weighted
   trace against `M₀ = ⟨1, 1, -2⟩` collapses identically to `2 D (D - 1) c_A(M)`.
2. For any Parquet fixed point `(p₁, p₂, p₃)` solving the antisymmetric channel equation
   `p₂ - p₃ = -B (3 + p₁ - p₃) (3 + p₁ + p₂ - 2 p₃)` with `B > 0` and `c_irr := 3 + p₁ - p₃ > 0`,
   the antisymmetric channel `c_A := 3 + p₁ + p₂ - 2 p₃` satisfies the exact universal identity
   `1 - B c_A = (1 + c_irr B)⁻¹` and `0 < B c_A < 1` (forcing `γ_r^{Parq} = lim_{B→∞} B c_A = 1`). -/
theorem od_parquet_universal_trace_identity (D a c B p₁ p₂ p₃ : ℝ)
    (hB : 0 < B) (hirr : 0 < 3 + p₁ - p₃)
    (hparq : p₂ - p₃ = -B * (3 + p₁ - p₃) * (3 + p₁ + p₂ - 2 * p₃)) :
    let ch := odChannelProject D ⟨a, a, c⟩
    let c_A := 3 + p₁ + p₂ - 2 * p₃
    (D - 1) * ch.1 + (3 * D * (D - 1) / 2) * ch.2.1 - ((D + 2) * (D - 1) / 2) * ch.2.2 =
      2 * D * (D - 1) * ch.2.1 ∧
    1 - B * c_A = (1 + (3 + p₁ - p₃) * B)⁻¹ ∧
    0 < B * c_A ∧ B * c_A < 1 := by
  intro ch c_A
  have htr : (D - 1) * ch.1 + (3 * D * (D - 1) / 2) * ch.2.1 -
      ((D + 2) * (D - 1) / 2) * ch.2.2 = 2 * D * (D - 1) * ch.2.1 := by
    dsimp [ch, odChannelProject]
    ring
  set c_irr := 3 + p₁ - p₃
  have hden : 0 < 1 + c_irr * B := by positivity
  have hlin : c_A * (1 + c_irr * B) = c_irr := by
    dsimp [c_A, c_irr]
    linarith [hparq]
  have hca_eq : c_A = c_irr / (1 + c_irr * B) := by
    rw [eq_div_iff hden.ne']
    exact hlin
  have hid : 1 - B * c_A = (1 + c_irr * B)⁻¹ := by
    rw [hca_eq]
    field_simp [hden.ne']
    ring
  have hpos : 0 < B * c_A := by
    rw [hca_eq]; positivity
  have hlt1 : B * c_A < 1 := by
    have : 0 < (1 + c_irr * B)⁻¹ := inv_pos.mpr hden
    linarith [hid]
  exact ⟨htr, hid, hpos, hlt1⟩

/-! ### 3. Conformal Hubbard-Stratonovich Ring No-Go at `Δ_B = 1/10` (`2/5` Scaling) -/

/-- Exact conformal Hubbard-Stratonovich ring factor `f_HS(Δ_B; γ_r)` in the 1D bosonic
Schwinger-Dyson consistency equation. -/
noncomputable def hsRingConformalFactor (γ_r Δ_B : ℝ) : ℝ :=
  (8 / γ_r) * ((1 - 4 * Δ_B) / (1 - 2 * Δ_B)) *
    (Real.tan (Real.pi * Δ_B) / Real.tan (2 * Real.pi * Δ_B))

/-- Exact evaluation of `hsRingConformalFactor` at the D0-brane supergravity scaling dimension
`Δ_B = 1/10` (corresponding to `α_m = 2/5`): `f_HS(1/10; γ_r) = 6 / (γ_r √5)` for every `γ_r ≠ 0`,
which strictly exceeds `1` whenever `0 < γ_r ≤ 1` (in particular at the universal Parquet limit
`γ_r = 1`, where `6 / √5 > 2.68 > 1`), proving pure-dressed conformal `2/5` inconsistency. -/
theorem hs_ring_conformal_at_d0_exceeds_one (γ_r : ℝ) (hγ0 : 0 < γ_r) (hγ1 : γ_r ≤ 1) :
    hsRingConformalFactor γ_r (1 / 10 : ℝ) = 6 / (γ_r * Real.sqrt 5) ∧
    1 < hsRingConformalFactor γ_r (1 / 10 : ℝ) := by
  have hθ1 : Real.pi * (1 / 10 : ℝ) = Real.pi / 10 := by ring
  have hθ2 : 2 * Real.pi * (1 / 10 : ℝ) = Real.pi / 5 := by ring
  have hsin10_pos : 0 < Real.sin (Real.pi / 10) :=
    Real.sin_pos_of_pos_of_lt_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  have hcos10_pos : 0 < Real.cos (Real.pi / 10) :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩
  have hcos5_eq : Real.cos (Real.pi / 5) = (1 + Real.sqrt 5) / 4 := by
    have h := Real.cos_pi_div_five
    linarith
  have hsqrt5_pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have hsqrt5_sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hcos5_pos : 0 < Real.cos (Real.pi / 5) := by rw [hcos5_eq]; positivity
  have hsin5_eq : Real.sin (Real.pi / 5) = 2 * Real.sin (Real.pi / 10) * Real.cos (Real.pi / 10) := by
    have harg : Real.pi / 5 = 2 * (Real.pi / 10) := by ring
    rw [harg, Real.sin_two_mul]
  have hcos5_double : Real.cos (Real.pi / 5) = 2 * Real.cos (Real.pi / 10) ^ 2 - 1 := by
    have harg : Real.pi / 5 = 2 * (Real.pi / 10) := by ring
    rw [harg, Real.cos_two_mul]
  have h2cos_sq : 2 * Real.cos (Real.pi / 10) ^ 2 = 1 + Real.cos (Real.pi / 5) := by linarith
  have htan_ratio : Real.tan (Real.pi / 10) / Real.tan (Real.pi / 5) = 1 / Real.sqrt 5 := by
    rw [Real.tan_eq_sin_div_cos, Real.tan_eq_sin_div_cos, hsin5_eq]
    have hden1 : 1 + Real.cos (Real.pi / 5) ≠ 0 := by linarith
    have hstep : Real.sin (Real.pi / 10) / Real.cos (Real.pi / 10) /
        (2 * Real.sin (Real.pi / 10) * Real.cos (Real.pi / 10) / Real.cos (Real.pi / 5)) =
        Real.cos (Real.pi / 5) / (2 * Real.cos (Real.pi / 10) ^ 2) := by
      field_simp [hsin10_pos.ne', hcos10_pos.ne', hcos5_pos.ne']
    rw [hstep, h2cos_sq, hcos5_eq]
    have hden2 : 1 + (1 + Real.sqrt 5) / 4 ≠ 0 := by positivity
    field_simp [hden2, hsqrt5_pos.ne']
    nlinarith [hsqrt5_sq]
  have heq : hsRingConformalFactor γ_r (1 / 10 : ℝ) = 6 / (γ_r * Real.sqrt 5) := by
    unfold hsRingConformalFactor
    rw [hθ1, hθ2, htan_ratio]
    field_simp [hγ0.ne', hsqrt5_pos.ne']
    norm_num
  refine ⟨heq, ?_⟩
  rw [heq, one_lt_div (by positivity)]
  have hrt5_lt3 : Real.sqrt 5 < 3 := by nlinarith [hsqrt5_sq, hsqrt5_pos]
  nlinarith

/-! ### 4. All-Order `Q`-SUSY 2PI Power-Counting No-Go and Gapped Exponential Freeze-Out -/

/-- Boson self-energy IR scaling excess `δ_B(V₄, V_Y; Δ_B)` of an arbitrary 2PI skeleton diagram
with `V₄` quartic Yang-Mills vertices and `V_Y` Yukawa vertices under the 1D `Q`-SUSY Ward
identity `Δ_F = Δ_B + 1/2`. -/
noncomputable def qSusyBosonScaling (V₄ V_Y : ℕ) (Δ_B : ℝ) : ℝ :=
  let Δ_F := Δ_B + 1 / 2
  let I_B : ℝ := 2 * (V₄ : ℝ) + (V_Y : ℝ) / 2 - 1
  let I_F : ℝ := (V_Y : ℝ)
  let L : ℝ := I_B + I_F - ((V₄ : ℝ) + (V_Y : ℝ)) + 1
  L + I_B * (2 * Δ_B - 1) + I_F * (2 * Δ_F - 1) - (1 - 2 * Δ_B)

/-- Fermion self-energy IR scaling excess `δ_F(V₄, V_Y; Δ_B)` of an arbitrary 2PI skeleton
diagram under the 1D `Q`-SUSY Ward identity `Δ_F = Δ_B + 1/2`. -/
noncomputable def qSusyFermionScaling (V₄ V_Y : ℕ) (Δ_B : ℝ) : ℝ :=
  let Δ_F := Δ_B + 1 / 2
  let I_B : ℝ := 2 * (V₄ : ℝ) + (V_Y : ℝ) / 2
  let I_F : ℝ := (V_Y : ℝ) - 1
  let L : ℝ := I_B + I_F - ((V₄ : ℝ) + (V_Y : ℝ)) + 1
  L + I_B * (2 * Δ_B - 1) + I_F * (2 * Δ_F - 1) - (1 - 2 * Δ_F)

/-- Universal All-Order `Q`-SUSY Topological Power-Counting Identity: for EVERY topology
`(V₄, V_Y) ∈ ℕ²` and EVERY bosonic scaling dimension `Δ_B ∈ ℝ`, both bosonic and fermionic
self-energy IR scaling excesses collapse identically to `V₄ (4 Δ_B - 1) + 3 V_Y Δ_B`. -/
theorem q_susy_all_order_power_counting_identity (V₄ V_Y : ℕ) (Δ_B : ℝ) :
    qSusyBosonScaling V₄ V_Y Δ_B = (V₄ : ℝ) * (4 * Δ_B - 1) + 3 * (V_Y : ℝ) * Δ_B ∧
    qSusyFermionScaling V₄ V_Y Δ_B = (V₄ : ℝ) * (4 * Δ_B - 1) + 3 * (V_Y : ℝ) * Δ_B := by
  unfold qSusyBosonScaling qSusyFermionScaling
  exact ⟨by ring, by ring⟩

/-- All-Order `Q`-SUSY Bare- and Dressed-Skeleton Algebraic No-Go Core:
1. **Bare-Vertex 2PI No-Go**: Requiring `qSusyBosonScaling V₄ 0 Δ_B ≥ 0` on any pure
   Yang-Mills skeleton (`V₄ ≥ 1, V_Y = 0`) forces `Δ_B ≥ 1/4`, ruling out D0-brane `Δ_B = 1/10`.
2. **Dressed-Skeleton 1PI Algebraic No-Go**: Given the algebraic single-scale dressed-skeleton
   hypotheses `2(4 Δ_B - 1) + γ₄ = 0` and `6 Δ_B + γ_V = 0` (i.e. `2(3 Δ_B) + γ_V = 0`),
   necessarily `γ₄ = 2(1 - 4 Δ_B)`, `γ_V = -6 Δ_B`, `(4 Δ_B - 1) + γ₄ = 1 - 4 Δ_B`, and
   `3 Δ_B + γ_V = -3 Δ_B < 0` for EVERY `Δ_B > 0`, contradicting `3 Δ_B + γ_V ≥ 0` on `Δ_B > 0`. -/
theorem q_susy_bare_and_dressed_skeleton_nogo :
    (∀ V₄ : ℕ, 1 ≤ V₄ → ∀ Δ_B : ℝ, 0 ≤ qSusyBosonScaling V₄ 0 Δ_B → (1 / 4 : ℝ) ≤ Δ_B) ∧
    (∀ Δ_B γ₄ γ_V : ℝ,
      2 * (4 * Δ_B - 1) + γ₄ = 0 →
      2 * (3 * Δ_B) + γ_V = 0 →
      γ₄ = 2 * (1 - 4 * Δ_B) ∧
      γ_V = -6 * Δ_B ∧
      ((4 * Δ_B - 1) + γ₄ = 1 - 4 * Δ_B) ∧
      (3 * Δ_B + γ_V = -3 * Δ_B) ∧
      (0 < Δ_B → 3 * Δ_B + γ_V < 0)) ∧
    (¬ ∃ Δ_B : ℝ, 0 < Δ_B ∧ 0 ≤ 1 - 4 * Δ_B ∧ 0 ≤ -3 * Δ_B) := by
  refine ⟨?_, ?_, ?_⟩
  · intro V₄ hV₄ Δ_B hnonneg
    rw [(q_susy_all_order_power_counting_identity V₄ 0 Δ_B).1] at hnonneg
    have hVpos : (0 : ℝ) < (V₄ : ℝ) := by exact_mod_cast (lt_of_lt_of_le Nat.zero_lt_one hV₄)
    simp only [Nat.cast_zero, mul_zero, zero_mul, add_zero] at hnonneg
    nlinarith
  · intro Δ_B γ₄ γ_V h1 h2
    refine ⟨by linarith, by linarith, by linarith, by linarith, fun hpos => by linarith⟩
  · rintro ⟨Δ_B, hpos, _, hneg⟩
    linarith

/-- Gapped `Q`-2PI Exponential Freeze-Out No-Go: for any strictly positive vacuum gap `m₀ > 0`
and ANY power-law exponent `p ∈ ℝ` (in particular D0-brane supergravity `p = 14/5`),
`T^(-p) * exp(-m₀ / T) → 0` as `T → 0⁺`, proving no gapped `Q`-symmetric 2PI vacuum can
reproduce power-law D0-brane thermodynamics. -/
theorem gapped_q2pi_exponential_freezeout_nogo (m₀ p : ℝ) (hm₀ : 0 < m₀) :
    Tendsto (fun T : ℝ => T ^ (-p) * Real.exp (-m₀ / T)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
  -- Substitute x = m₀ / T → +∞: T^(-p) e^(-m₀/T) = m₀^(-p) * x^p * e^(-x) → 0
  have hx_top : Tendsto (fun T : ℝ => m₀ / T) (nhdsWithin 0 (Set.Ioi 0)) atTop := by
    have hinv : Tendsto (fun T : ℝ => T⁻¹) (nhdsWithin 0 (Set.Ioi 0)) atTop := tendsto_inv_nhdsGT_zero
    simpa [div_eq_mul_inv] using hinv.const_mul_atTop hm₀
  have hmain : Tendsto (fun x : ℝ => x ^ p * Real.exp (-x)) atTop (nhds 0) := by
    obtain ⟨k, hk⟩ := exists_nat_ge p
    have hk_lim : Tendsto (fun x : ℝ => x ^ k * Real.exp (-x)) atTop (nhds 0) :=
      Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero k
    refine squeeze_zero' ?_ ?_ hk_lim
    · filter_upwards [eventually_ge_atTop (1 : ℝ)] with x hx
      have hx0 : 0 ≤ x := by linarith
      exact mul_nonneg (Real.rpow_nonneg hx0 p) (Real.exp_pos (-x)).le
    · filter_upwards [eventually_ge_atTop (1 : ℝ)] with x hx
      have hle : x ^ p ≤ x ^ (k : ℝ) := Real.rpow_le_rpow_of_exponent_le hx hk
      rw [Real.rpow_natCast] at hle
      exact mul_le_mul_of_nonneg_right hle (Real.exp_pos (-x)).le
  have hcomp : Tendsto (fun T : ℝ => (m₀ / T) ^ p * Real.exp (-(m₀ / T)))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := hmain.comp hx_top
  have hscaled : Tendsto (fun T : ℝ => m₀ ^ (-p) * ((m₀ / T) ^ p * Real.exp (-(m₀ / T))))
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
    simpa using hcomp.const_mul (m₀ ^ (-p))
  refine hscaled.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with T hT
  have hTpos : 0 < T := hT
  have hrpow : m₀ ^ (-p) * (m₀ / T) ^ p = T ^ (-p) := by
    rw [Real.div_rpow hm₀.le hTpos.le, ← mul_div_assoc, ← Real.rpow_add hm₀, neg_add_cancel,
      Real.rpow_zero, one_div, Real.rpow_neg hTpos.le]
  have hexp : -(m₀ / T) = -m₀ / T := by ring
  rw [← mul_assoc, hrpow, hexp]

/-- Non-SUSY 2PI zero-point-energy additive budget saturation: for any positive residual
zero-point energy `E₀ > 0` and thermal increment `ΔE > 0`, the ZPE fraction `E₀ / (E₀ + ΔE)`
lies strictly in `(0, 1)`, strictly decreases with `ΔE`, and converges to `1` as `ΔE → 0⁺`. -/
theorem non_susy_2pi_zpe_additive_budget (E₀ : ℝ) (hE : 0 < E₀) :
    (∀ ΔE : ℝ, 0 < ΔE → 0 < E₀ / (E₀ + ΔE) ∧ E₀ / (E₀ + ΔE) < 1) ∧
    (∀ ΔE₁ ΔE₂ : ℝ, 0 < ΔE₁ → ΔE₁ < ΔE₂ → E₀ / (E₀ + ΔE₂) < E₀ / (E₀ + ΔE₁)) ∧
    Tendsto (fun ΔE : ℝ => E₀ / (E₀ + ΔE)) (nhdsWithin 0 (Set.Ioi 0)) (nhds 1) := by
  refine ⟨?_, ?_, ?_⟩
  · intro ΔE hΔ
    refine ⟨by positivity, ?_⟩
    rw [div_lt_one (by linarith)]
    linarith
  · intro ΔE₁ ΔE₂ h1 h12
    exact div_lt_div_of_pos_left hE (by linarith) (by linarith)
  · have hc : ContinuousAt (fun ΔE : ℝ => E₀ / (E₀ + ΔE)) 0 := by
      have hden : ContinuousAt (fun ΔE : ℝ => E₀ + ΔE) 0 := continuousAt_const.add continuousAt_id
      exact continuousAt_const.div hden (show E₀ + 0 ≠ 0 by linarith)
    have hval : E₀ / (E₀ + 0) = 1 := by rw [add_zero, div_self hE.ne']
    have ht : Tendsto (fun ΔE : ℝ => E₀ / (E₀ + ΔE)) (nhdsWithin 0 (Set.Ioi 0)) (nhds (E₀ / (E₀ + 0))) :=
      hc.tendsto.mono_left nhdsWithin_le_nhds
    rwa [hval] at ht

/-! ### 5. Finite-`N` Fermionic KMS Strict Concavity and Jensen Bound -/

/-- Finite-temperature fermionic Yukawa eigenvalue weight function
`g_β(w) = √w * tanh(β √w / 2)` appearing in the exact Majorana thermal trace. -/
noncomputable def fermionicKMSConcavityFn (β w : ℝ) : ℝ :=
  Real.sqrt w * Real.tanh (β * Real.sqrt w / 2)

private lemma sinh_gt_self_of_pos (t : ℝ) (ht : 0 < t) : t < Real.sinh t := by
  -- Use strictly increasing derivative d/dt (sinh t - t) = cosh t - 1 > 0 on (0, ∞)
  have hmono : StrictMonoOn (fun x : ℝ => Real.sinh x - x) (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact (Real.continuous_sinh.sub continuous_id).continuousOn
    · intro x hx
      rw [interior_Ici] at hx
      have hd : HasDerivAt (fun y : ℝ => Real.sinh y - y) (Real.cosh x - 1) x :=
        (Real.hasDerivAt_sinh x).sub (hasDerivAt_id x)
      rw [hd.deriv]
      have hx0 : 0 < x := hx
      have hch : 1 < Real.cosh x := by
        rw [Real.cosh_eq]
        have h1 : Real.exp x + Real.exp (-x) - 2 = (Real.exp (x / 2) - Real.exp (-(x / 2))) ^ 2 := by
          have ha : Real.exp (x / 2) ^ 2 = Real.exp x := by
            rw [sq, ← Real.exp_add]; congr 1; ring
          have hb : Real.exp (-(x / 2)) ^ 2 = Real.exp (-x) := by
            rw [sq, ← Real.exp_add]; congr 1; ring
          have hc : Real.exp (x / 2) * Real.exp (-(x / 2)) = 1 := by
            rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
          nlinarith [ha, hb, hc]
        have hne : Real.exp (x / 2) ≠ Real.exp (-(x / 2)) := by
          intro heq
          have := Real.exp_injective heq
          linarith
        have hpos_sq : 0 < (Real.exp (x / 2) - Real.exp (-(x / 2))) ^ 2 :=
          sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
        linarith
      linarith
  have h0lt : Real.sinh 0 - 0 < Real.sinh t - t :=
    hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr ht.le) ht
  simp only [Real.sinh_zero, sub_zero] at h0lt
  linarith

private lemma hasDerivAt_tanh_real (x : ℝ) :
    HasDerivAt Real.tanh ((Real.cosh x)⁻¹ ^ 2) x := by
  have hrew : Real.tanh = fun y : ℝ => Real.sinh y / Real.cosh y := by
    funext y; exact Real.tanh_eq_sinh_div_cosh y
  rw [hrew]
  have hch_ne : Real.cosh x ≠ 0 := (Real.cosh_pos x).ne'
  have hq := (Real.hasDerivAt_sinh x).div (Real.hasDerivAt_cosh x) hch_ne
  convert hq using 1
  have hid : Real.cosh x ^ 2 - Real.sinh x ^ 2 = 1 := Real.cosh_sq_sub_sinh_sq x
  field_simp [hch_ne]
  nlinarith [hid]

private lemma hasDerivAt_tanh_comp {f : ℝ → ℝ} {f' x : ℝ} (hf : HasDerivAt f f' x) :
    HasDerivAt (fun y : ℝ => Real.tanh (f y)) ((Real.cosh (f x))⁻¹ ^ 2 * f') x :=
  HasDerivAt.comp x (hasDerivAt_tanh_real (f x)) hf

private lemma hasDerivAt_cosh_comp {f : ℝ → ℝ} {f' x : ℝ} (hf : HasDerivAt f f' x) :
    HasDerivAt (fun y : ℝ => Real.cosh (f y)) (Real.sinh (f x) * f') x :=
  HasDerivAt.comp x (Real.hasDerivAt_cosh (f x)) hf

/-- Strict concavity of the finite-temperature fermionic KMS weight function
`fermionicKMSConcavityFn β w = √w * tanh(β √w / 2)` on `(0, ∞)` for every `β > 0`:
explicit second derivative `g_β''(w) < 0` on `(0, ∞)` and `StrictConcaveOn ℝ (Set.Ioi 0)`. -/
theorem fermionic_kms_strict_concavity_deriv2_neg (β : ℝ) (hβ : 0 < β) :
    (∀ w : ℝ, 0 < w → deriv (deriv (fermionicKMSConcavityFn β)) w < 0) ∧
    StrictConcaveOn ℝ (Set.Ioi 0) (fermionicKMSConcavityFn β) := by
  have hd1 : ∀ w : ℝ, 0 < w →
      HasDerivAt (fermionicKMSConcavityFn β)
        (Real.tanh (β * Real.sqrt w / 2) / (2 * Real.sqrt w) +
          (β / 4) * (Real.cosh (β * Real.sqrt w / 2))⁻¹ ^ 2) w := by
    intro w hw
    have hrt : Real.sqrt w ≠ 0 := (Real.sqrt_pos.mpr hw).ne'
    have hsq : HasDerivAt (fun x : ℝ => Real.sqrt x) (1 / (2 * Real.sqrt w)) w := by
      simpa using Real.hasDerivAt_sqrt hw.ne'
    have hu : HasDerivAt (fun x : ℝ => β * Real.sqrt x / 2)
        (β * (1 / (2 * Real.sqrt w)) / 2) w := (hsq.const_mul β).div_const 2
    have hth : HasDerivAt (fun x : ℝ => Real.tanh (β * Real.sqrt x / 2))
        ((Real.cosh (β * Real.sqrt w / 2))⁻¹ ^ 2 * (β * (1 / (2 * Real.sqrt w)) / 2)) w :=
      hasDerivAt_tanh_comp hu
    have hprod : HasDerivAt (fun x : ℝ => Real.sqrt x * Real.tanh (β * Real.sqrt x / 2))
        ((1 / (2 * Real.sqrt w)) * Real.tanh (β * Real.sqrt w / 2) +
          Real.sqrt w * ((Real.cosh (β * Real.sqrt w / 2))⁻¹ ^ 2 * (β * (1 / (2 * Real.sqrt w)) / 2))) w :=
      hsq.fun_mul hth
    have hval : (1 / (2 * Real.sqrt w)) * Real.tanh (β * Real.sqrt w / 2) +
        Real.sqrt w * ((Real.cosh (β * Real.sqrt w / 2))⁻¹ ^ 2 * (β * (1 / (2 * Real.sqrt w)) / 2)) =
        Real.tanh (β * Real.sqrt w / 2) / (2 * Real.sqrt w) +
          (β / 4) * (Real.cosh (β * Real.sqrt w / 2))⁻¹ ^ 2 := by
      field_simp [hrt]; ring
    rw [hval] at hprod
    exact hprod
  set g1 : ℝ → ℝ := fun w =>
    Real.tanh (β * Real.sqrt w / 2) / (2 * Real.sqrt w) +
      (β / 4) * (Real.cosh (β * Real.sqrt w / 2))⁻¹ ^ 2
  have hd1_eqOn : Set.EqOn (deriv (fermionicKMSConcavityFn β)) g1 (Set.Ioi 0) :=
    fun w hw => (hd1 w hw).deriv
  have hd2_g1 : ∀ w : ℝ, 0 < w →
      let u := β * Real.sqrt w / 2
      HasDerivAt g1
        (-((Real.tanh u - u * (Real.cosh u)⁻¹ ^ 2) +
            2 * u ^ 2 * (Real.cosh u)⁻¹ ^ 2 * Real.tanh u) /
          (4 * w * Real.sqrt w)) w := by
    intro w hw u
    have hrt_pos : 0 < Real.sqrt w := Real.sqrt_pos.mpr hw
    have hch_pos : 0 < Real.cosh u := Real.cosh_pos u
    have hsq : HasDerivAt (fun x : ℝ => Real.sqrt x) (1 / (2 * Real.sqrt w)) w := by
      simpa using Real.hasDerivAt_sqrt hw.ne'
    have hu_raw : HasDerivAt (fun x : ℝ => β * Real.sqrt x / 2)
        (β * (1 / (2 * Real.sqrt w)) / 2) w := (hsq.const_mul β).div_const 2
    have hu_val : β * (1 / (2 * Real.sqrt w)) / 2 = β / (4 * Real.sqrt w) := by
      field_simp [hrt_pos.ne']; ring
    rw [hu_val] at hu_raw
    have hth : HasDerivAt (fun x : ℝ => Real.tanh (β * Real.sqrt x / 2))
        ((Real.cosh u)⁻¹ ^ 2 * (β / (4 * Real.sqrt w))) w :=
      hasDerivAt_tanh_comp hu_raw
    have h2sq_raw : HasDerivAt (fun x : ℝ => 2 * Real.sqrt x) (2 * (1 / (2 * Real.sqrt w))) w :=
      hsq.const_mul 2
    have h2sq_val : 2 * (1 / (2 * Real.sqrt w)) = 1 / Real.sqrt w := by
      field_simp [hrt_pos.ne']
    rw [h2sq_val] at h2sq_raw
    have hterm1 : HasDerivAt (fun x : ℝ => Real.tanh (β * Real.sqrt x / 2) / (2 * Real.sqrt x))
        (((Real.cosh u)⁻¹ ^ 2 * (β / (4 * Real.sqrt w)) * (2 * Real.sqrt w) -
          Real.tanh u * (1 / Real.sqrt w)) / (2 * Real.sqrt w) ^ 2) w :=
      hth.fun_div h2sq_raw (by positivity)
    have hch_comp : HasDerivAt (fun x : ℝ => Real.cosh (β * Real.sqrt x / 2))
        (Real.sinh u * (β / (4 * Real.sqrt w))) w :=
      hasDerivAt_cosh_comp hu_raw
    have hinv_ch : HasDerivAt (fun x : ℝ => (Real.cosh (β * Real.sqrt x / 2))⁻¹)
        (-(Real.sinh u * (β / (4 * Real.sqrt w))) / Real.cosh u ^ 2) w :=
      hch_comp.fun_inv hch_pos.ne'
    have hsq_ch : HasDerivAt (fun x : ℝ => (Real.cosh (β * Real.sqrt x / 2))⁻¹ ^ 2)
        (2 * (Real.cosh u)⁻¹ ^ (2 - 1) * (-(Real.sinh u * (β / (4 * Real.sqrt w))) / Real.cosh u ^ 2)) w :=
      hinv_ch.fun_pow 2
    have hterm2 := hsq_ch.const_mul (β / 4)
    have hsum : HasDerivAt g1
        (((Real.cosh u)⁻¹ ^ 2 * (β / (4 * Real.sqrt w)) * (2 * Real.sqrt w) -
          Real.tanh u * (1 / Real.sqrt w)) / (2 * Real.sqrt w) ^ 2 +
         (β / 4) * (2 * (Real.cosh u)⁻¹ ^ (2 - 1) *
          (-(Real.sinh u * (β / (4 * Real.sqrt w))) / Real.cosh u ^ 2))) w :=
      hterm1.fun_add hterm2
    have hderiv_alg :
        ((Real.cosh u)⁻¹ ^ 2 * (β / (4 * Real.sqrt w)) * (2 * Real.sqrt w) -
          Real.tanh u * (1 / Real.sqrt w)) / (2 * Real.sqrt w) ^ 2 +
        (β / 4) * (2 * (Real.cosh u)⁻¹ ^ (2 - 1) *
          (-(Real.sinh u * (β / (4 * Real.sqrt w))) / Real.cosh u ^ 2)) =
        -((Real.tanh u - u * (Real.cosh u)⁻¹ ^ 2) +
            2 * u ^ 2 * (Real.cosh u)⁻¹ ^ 2 * Real.tanh u) /
          (4 * w * Real.sqrt w) := by
      have hrt_sq : Real.sqrt w ^ 2 = w := Real.sq_sqrt hw.le
      have hth_eq : Real.tanh u = Real.sinh u / Real.cosh u := Real.tanh_eq_sinh_div_cosh u
      rw [hth_eq]
      dsimp only [u] at hch_pos ⊢
      simp only [Nat.reduceSub, pow_one]
      field_simp [hrt_pos.ne', hch_pos.ne', hw.ne']
      rw [hrt_sq]
      ring
    rwa [hderiv_alg] at hsum
  have hd2_neg : ∀ w : ℝ, 0 < w → deriv (deriv (fermionicKMSConcavityFn β)) w < 0 := by
    intro w hw
    have hev : deriv (fermionicKMSConcavityFn β) =ᶠ[𝓝 w] g1 :=
      Filter.eventuallyEq_of_mem (Ioi_mem_nhds hw) hd1_eqOn
    have hderiv_eq : deriv (deriv (fermionicKMSConcavityFn β)) w = deriv g1 w :=
      hev.deriv_eq
    rw [hderiv_eq, (hd2_g1 w hw).deriv]
    set u := β * Real.sqrt w / 2
    have hu_pos : 0 < u := by
      have : 0 < Real.sqrt w := Real.sqrt_pos.mpr hw
      positivity
    have hch_pos : 0 < Real.cosh u := Real.cosh_pos u
    have hsh_pos : 0 < Real.sinh u := Real.sinh_pos_iff.mpr hu_pos
    have hth_pos : 0 < Real.tanh u := by
      rw [Real.tanh_eq_sinh_div_cosh]; positivity
    have hbrack1 : 0 < Real.tanh u - u * (Real.cosh u)⁻¹ ^ 2 := by
      have hsh2 : 2 * u < Real.sinh (2 * u) := sinh_gt_self_of_pos (2 * u) (by linarith)
      have hsh2_eq : Real.sinh (2 * u) = 2 * Real.sinh u * Real.cosh u := Real.sinh_two_mul u
      rw [Real.tanh_eq_sinh_div_cosh]
      have hrew : Real.sinh u / Real.cosh u - u * (Real.cosh u)⁻¹ ^ 2 =
          (Real.sinh u * Real.cosh u - u) / Real.cosh u ^ 2 := by
        field_simp [hch_pos.ne']
      rw [hrew]
      have hnum : 0 < Real.sinh u * Real.cosh u - u := by linarith
      positivity
    have hbrack2 : 0 < 2 * u ^ 2 * (Real.cosh u)⁻¹ ^ 2 * Real.tanh u := by positivity
    have hden : 0 < 4 * w * Real.sqrt w := by
      have : 0 < Real.sqrt w := Real.sqrt_pos.mpr hw
      positivity
    exact div_neg_of_neg_of_pos (by linarith) hden
  refine ⟨hd2_neg, ?_⟩
  apply strictConcaveOn_of_deriv2_neg (convex_Ioi 0)
  · have hc : Continuous (fermionicKMSConcavityFn β) := by
      unfold fermionicKMSConcavityFn
      have hth_c : Continuous Real.tanh := by
        have : Real.tanh = fun y : ℝ => Real.sinh y / Real.cosh y :=
          funext Real.tanh_eq_sinh_div_cosh
        rw [this]
        exact Real.continuous_sinh.div Real.continuous_cosh (fun y => (Real.cosh_pos y).ne')
      exact Real.continuous_sqrt.mul (hth_c.comp ((continuous_const.mul Real.continuous_sqrt).div_const 2))
    exact hc.continuousOn
  · intro w hw
    rw [interior_Ioi] at hw
    exact hd2_neg w hw

/-- Finite-`N` Fermionic KMS Jensen Bound: for any positive Majorana squared-eigenvalue spectrum
`w : ι → ℝ` (`w i > 0`) and convex weights `p : ι → ℝ` (`p i ≥ 0`, `∑ p i = 1`),
`∑ i, p i * g_β(w i) ≤ g_β(∑ i, p i * w i)`. -/
theorem fermionic_kms_jensen_finiteN_bound {ι : Type*} (s : Finset ι)
    (β : ℝ) (hβ : 0 < β) (p w : ι → ℝ)
    (hp0 : ∀ i ∈ s, 0 ≤ p i) (hp1 : ∑ i ∈ s, p i = 1)
    (hw : ∀ i ∈ s, 0 < w i) :
    ∑ i ∈ s, p i * fermionicKMSConcavityFn β (w i) ≤
      fermionicKMSConcavityFn β (∑ i ∈ s, p i * w i) := by
  have hconc : ConcaveOn ℝ (Set.Ioi 0) (fermionicKMSConcavityFn β) :=
    (fermionic_kms_strict_concavity_deriv2_neg β hβ).2.concaveOn
  exact hconc.le_map_sum hp0 hp1 (fun i hi => hw i hi)

/-! ### 6. Pure-Bosonic Simon-Hölder Spectral Inequality, Casimir Floor, and 16F Valley -/

/-- Exact finite-`N` Simon-Hölder spectral inequality (no large-`N` factorization):
for any finite nonnegative spectrum `μ : ι → ℝ` (`μ a ≥ 0`),
`(∑ a, μ a)³ ≤ (∑ a, √(μ a))² * (∑ a, (μ a)²)`. -/
theorem simon_holder_spectral_inequality {ι : Type*} (s : Finset ι) (μ : ι → ℝ)
    (hμ : ∀ a ∈ s, 0 ≤ μ a) :
    (∑ a ∈ s, μ a) ^ 3 ≤
      (∑ a ∈ s, Real.sqrt (μ a)) ^ 2 * (∑ a ∈ s, (μ a) ^ 2) := by
  set A := ∑ a ∈ s, Real.sqrt (μ a)
  set B := ∑ a ∈ s, μ a
  set C := ∑ a ∈ s, (μ a) ^ 2
  set S32 := ∑ a ∈ s, Real.sqrt (μ a) * μ a
  have hA0 : 0 ≤ A := Finset.sum_nonneg fun a _ => Real.sqrt_nonneg _
  have hB0 : 0 ≤ B := Finset.sum_nonneg hμ
  have hC0 : 0 ≤ C := Finset.sum_nonneg fun a _ => sq_nonneg _
  -- CS #1: B^2 = (∑ (μ_a^{1/4}) * (μ_a^{3/4}))^2 ≤ A * S32
  have hcs1 : B ^ 2 ≤ A * S32 := by
    have hrew : B = ∑ a ∈ s, Real.sqrt (Real.sqrt (μ a)) * (Real.sqrt (Real.sqrt (μ a)) * Real.sqrt (μ a)) := by
      refine Finset.sum_congr rfl fun a ha => ?_
      have h1 : Real.sqrt (Real.sqrt (μ a)) * Real.sqrt (Real.sqrt (μ a)) = Real.sqrt (μ a) :=
        Real.mul_self_sqrt (Real.sqrt_nonneg _)
      have h2 : Real.sqrt (μ a) * Real.sqrt (μ a) = μ a := Real.mul_self_sqrt (hμ a ha)
      nlinarith [h1, h2]
    have hsq := Finset.sum_mul_sq_le_sq_mul_sq s
      (fun a => Real.sqrt (Real.sqrt (μ a)))
      (fun a => Real.sqrt (Real.sqrt (μ a)) * Real.sqrt (μ a))
    rw [← hrew] at hsq
    have hleft : ∑ a ∈ s, Real.sqrt (Real.sqrt (μ a)) ^ 2 = A :=
      Finset.sum_congr rfl fun a _ => Real.sq_sqrt (Real.sqrt_nonneg _)
    have hright : ∑ a ∈ s, (Real.sqrt (Real.sqrt (μ a)) * Real.sqrt (μ a)) ^ 2 = S32 := by
      refine Finset.sum_congr rfl fun a ha => ?_
      rw [mul_pow, Real.sq_sqrt (Real.sqrt_nonneg _), Real.sq_sqrt (hμ a ha)]
    rwa [hleft, hright] at hsq
  -- CS #2: S32^2 = (∑ √(μ_a) * μ_a)^2 ≤ B * C
  have hcs2 : S32 ^ 2 ≤ B * C := by
    have hsq := Finset.sum_mul_sq_le_sq_mul_sq s (fun a => Real.sqrt (μ a)) (fun a => μ a)
    have hleft : ∑ a ∈ s, Real.sqrt (μ a) ^ 2 = B :=
      Finset.sum_congr rfl fun a ha => Real.sq_sqrt (hμ a ha)
    rwa [hleft] at hsq
  by_cases hBzero : B = 0
  · rw [hBzero]
    have : 0 ≤ A ^ 2 * C := by positivity
    simpa using this
  · have hBpos : 0 < B := lt_of_le_of_ne hB0 (Ne.symm hBzero)
    have hS32_0 : 0 ≤ S32 := Finset.sum_nonneg fun a ha => mul_nonneg (Real.sqrt_nonneg _) (hμ a ha)
    have hB4 : B ^ 4 ≤ A ^ 2 * (B * C) := by
      calc B ^ 4 = (B ^ 2) ^ 2 := by ring
        _ ≤ (A * S32) ^ 2 := pow_le_pow_left₀ (sq_nonneg B) hcs1 2
        _ = A ^ 2 * S32 ^ 2 := by ring
        _ ≤ A ^ 2 * (B * C) := mul_le_mul_of_nonneg_left hcs2 (sq_nonneg A)
    nlinarith

/-- Conditional Scalar AM-GM Energy Wrapper (proxy bosonic sector):
taking the scalar variational inequality `hE : 2 u + 4 γ_N² / (K₄ u²) ≤ E` (`u, γ_N, K₄ > 0`) as
an explicit external input hypothesis (not derived inside Lean from the bosonic `D = 9` Hamiltonian
or from `simon_holder_spectral_inequality`; substituting `γ_N → 1, K₄ = 10/9` gives the conditional
planar comparison value `4.5978...` in units of `N² λ^(1/3)`, distinct from `E₁ - E₀`), the cubic
AM-GM identity forces `3 (4 γ_N² / K₄)^(1/3) ≤ E`. -/
theorem bosonic_d9_casimir_gap_and_e0_lower_bound (E u γ_N K₄ : ℝ)
    (hu : 0 < u) (hγ : 0 < γ_N) (hK : 0 < K₄)
    (hE : 2 * u + 4 * γ_N ^ 2 / (K₄ * u ^ 2) ≤ E) :
    3 * (4 * γ_N ^ 2 / K₄) ^ ((1 / 3 : ℝ)) ≤ E := by
  set c := (4 * γ_N ^ 2 / K₄) ^ ((1 / 3 : ℝ))
  have hc_pos : 0 < c := Real.rpow_pos_of_pos (by positivity) _
  have hc_cube : c ^ 3 = 4 * γ_N ^ 2 / K₄ := by
    dsimp [c]
    rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
    norm_num
  -- Elementary AM-GM: 2 u + c^3 / u^2 - 3 c = (u - c)^2 * (2 u + c) / u^2 ≥ 0!
  have hamgm : 3 * c ≤ 2 * u + 4 * γ_N ^ 2 / (K₄ * u ^ 2) := by
    have hrew : 4 * γ_N ^ 2 / (K₄ * u ^ 2) = c ^ 3 / u ^ 2 := by
      rw [hc_cube]; ring
    rw [hrew]
    have hdiff : 2 * u + c ^ 3 / u ^ 2 - 3 * c = (u - c) ^ 2 * (2 * u + c) / u ^ 2 := by
      field_simp [hu.ne']
      ring
    have hnn : 0 ≤ (u - c) ^ 2 * (2 * u + c) / u ^ 2 := by positivity
    linarith
  linarith

/-- One-loop 16-supercharge flat-valley exact ZPE cancellation and thermal attraction:
for every transverse oscillator separation `ω > 0` and temperature `T > 0`, the 8 bosonic and
8 fermionic zero-point energies cancel identically (`8(ω/2) - 8(ω/2) = 0`), while the one-loop
thermal effective potential `8 T ln tanh(ω / (2T))` is strictly negative and strictly increasing
with `ω` toward `0`. -/
theorem susy_1loop_valley_thermal_attraction (T ω₁ ω₂ : ℝ)
    (hT : 0 < T) (hω₁ : 0 < ω₁) (h12 : ω₁ < ω₂) :
    8 * (ω₁ / 2) - 8 * (ω₁ / 2) = 0 ∧
    8 * T * Real.log (Real.tanh (ω₁ / (2 * T))) < 0 ∧
    8 * T * Real.log (Real.tanh (ω₁ / (2 * T))) < 8 * T * Real.log (Real.tanh (ω₂ / (2 * T))) := by
  have htanh_lt1 : ∀ x : ℝ, 0 < x → 0 < Real.tanh x ∧ Real.tanh x < 1 := by
    intro x hx
    rw [Real.tanh_eq_sinh_div_cosh]
    have hsh : 0 < Real.sinh x := Real.sinh_pos_iff.mpr hx
    have hch : 0 < Real.cosh x := Real.cosh_pos x
    have hlt : Real.sinh x < Real.cosh x := by
      have hdiff : Real.cosh x - Real.sinh x = Real.exp (-x) := by
        rw [Real.cosh_eq, Real.sinh_eq]; ring
      linarith [Real.exp_pos (-x)]
    exact ⟨div_pos hsh hch, (div_lt_one hch).mpr hlt⟩
  have hω₂ : 0 < ω₂ := lt_trans hω₁ h12
  have hx1 : 0 < ω₁ / (2 * T) := by positivity
  have hx2 : 0 < ω₂ / (2 * T) := by positivity
  have hx12 : ω₁ / (2 * T) < ω₂ / (2 * T) := div_lt_div_of_pos_right h12 (by positivity)
  obtain ⟨ht1_pos, ht1_lt1⟩ := htanh_lt1 (ω₁ / (2 * T)) hx1
  obtain ⟨ht2_pos, _⟩ := htanh_lt1 (ω₂ / (2 * T)) hx2
  have hlog_neg : Real.log (Real.tanh (ω₁ / (2 * T))) < 0 := Real.log_neg ht1_pos ht1_lt1
  have htanh_mono : Real.tanh (ω₁ / (2 * T)) < Real.tanh (ω₂ / (2 * T)) := by
    have hsm : StrictMono Real.tanh :=
      strictMono_of_deriv_pos fun x => by
        rw [(hasDerivAt_tanh_real x).deriv]
        have : 0 < Real.cosh x := Real.cosh_pos x
        positivity
    exact hsm hx12
  have hlog_lt : Real.log (Real.tanh (ω₁ / (2 * T))) < Real.log (Real.tanh (ω₂ / (2 * T))) :=
    Real.log_lt_log ht1_pos htanh_mono
  refine ⟨by ring, ?_, ?_⟩
  · nlinarith
  · nlinarith

/-- Localized-core 3D bounce floor and stiffness monotonicity: for a cubic/quartic localized
effective radial potential `V_eff(r) = a r² - b r³ + c r⁴` (`c > 0`), completing the square gives
the exact global floor `V_eff(r) ≥ (a - b² / (4 c)) r²` (strictly positive for `r ≠ 0` whenever
`b² < 4 a c`), and the floor coefficient `a - b² / (4 c)` is monotonically increasing in quartic
stiffness `c > 0` and monotonically decreasing in cubic strength `b ≥ 0`. -/
theorem cubic_bounce_floor_monotone (a b c r : ℝ) (hc : 0 < c) :
    (a - b ^ 2 / (4 * c)) * r ^ 2 ≤ a * r ^ 2 - b * r ^ 3 + c * r ^ 4 ∧
    (b ^ 2 < 4 * a * c → r ≠ 0 → 0 < a * r ^ 2 - b * r ^ 3 + c * r ^ 4) ∧
    (∀ c₂ : ℝ, c ≤ c₂ → a - b ^ 2 / (4 * c) ≤ a - b ^ 2 / (4 * c₂)) ∧
    (∀ b₁ b₂ : ℝ, 0 ≤ b₁ → b₁ ≤ b₂ → a - b₂ ^ 2 / (4 * c) ≤ a - b₁ ^ 2 / (4 * c)) := by
  have hid : a * r ^ 2 - b * r ^ 3 + c * r ^ 4 - (a - b ^ 2 / (4 * c)) * r ^ 2 =
      c * (r ^ 2 - b * r / (2 * c)) ^ 2 := by
    field_simp [hc.ne']
    ring
  have hge : (a - b ^ 2 / (4 * c)) * r ^ 2 ≤ a * r ^ 2 - b * r ^ 3 + c * r ^ 4 := by
    have : 0 ≤ c * (r ^ 2 - b * r / (2 * c)) ^ 2 := mul_nonneg hc.le (sq_nonneg _)
    linarith
  refine ⟨hge, fun hdisc hr => ?_, fun c₂ hc₂ => ?_, fun b₁ b₂ hb₁ hb₁₂ => ?_⟩
  · have hcoef : 0 < a - b ^ 2 / (4 * c) := by
      rw [sub_pos, div_lt_iff₀ (by linarith)]
      linarith
    have hr2 : 0 < r ^ 2 := sq_pos_of_ne_zero hr
    nlinarith
  · have hdiv : b ^ 2 / (4 * c₂) ≤ b ^ 2 / (4 * c) :=
      div_le_div_of_nonneg_left (sq_nonneg b) (by linarith) (by linarith)
    linarith
  · have hsq : b₁ ^ 2 ≤ b₂ ^ 2 := by nlinarith
    have hdiv : b₁ ^ 2 / (4 * c) ≤ b₂ ^ 2 / (4 * c) :=
      div_le_div_of_nonneg_right hsq (by linarith)
    linarith

/-! ### 7. Discrete Algebraic `O(D)` Parquet Real-Branch Monotonicity -/

/-- Discrete algebraic `O(D)` Parquet real-branch monotonicity theorem (for all `D ≥ 3`):
for `h(z) = z (1 + z) / (1 - z)` (`z ∈ [0, 1)`) and `k(y) = y (1 - y) / (1 + y)` (`y ∈ [0, 1)`):
1. Exact derivatives `HasDerivAt h (2 / (1 - z)² - 1) z` with `h'(z) ≥ 1 > 0` on `[0, 1)`, and
   `HasDerivAt k (2 / (1 + y)² - 1) y` with `k'(y) > -1/2` on `[0, 1)`.
2. Along any real branch triple `(y, S, A)` with `0 ≤ y < 1`, `0 ≤ S < 1`, `0 ≤ A < 1` solving
   `2 S = D A - (D + 2) y` and `h(S) = (D - 1) k(y)`:
   - whenever `k'(y) < 0`, necessarily `y < D / (D + 2)`, `(D - 1) k(y) > 3/10`, `S > 1/5`, and
     `h'(S) > 17/8 = 2.125`,
   - unconditionally, the branch derivatives `A' := (D + 2 + 2 (D - 1) k'(y) / h'(S)) / D` and
     `4 B' := h'(A) A' + k'(y)` satisfy `A' > 9/17 > 0` and `4 B' > 1/34 > 0`.
3. As `A → 1⁻`, `h(A) / 4 → +∞`, and for any branch function `y : ℝ → ℝ` valued in `[0, 1)`,
   `B(A) := (h(A) + k(y A)) / 4` diverges to `+∞` as `A → 1⁻`. -/
theorem discrete_od_parquet_real_branch_monotonicity (D : ℝ) (hD : 3 ≤ D) :
    let h : ℝ → ℝ := fun z => z * (1 + z) / (1 - z)
    let k : ℝ → ℝ := fun y => y * (1 - y) / (1 + y)
    let h' : ℝ → ℝ := fun z => 2 / (1 - z) ^ 2 - 1
    let k' : ℝ → ℝ := fun y => 2 / (1 + y) ^ 2 - 1
    (∀ z : ℝ, 0 ≤ z → z < 1 → HasDerivAt h (h' z) z ∧ 1 ≤ h' z) ∧
    (∀ y : ℝ, 0 ≤ y → y < 1 → HasDerivAt k (k' y) y ∧ -(1 / 2 : ℝ) < k' y) ∧
    (∀ y S A : ℝ, 0 ≤ y → y < 1 → 0 ≤ S → S < 1 → 0 ≤ A → A < 1 →
      2 * S = D * A - (D + 2) * y →
      h S = (D - 1) * k y →
      let A' := (D + 2 + 2 * (D - 1) * k' y / h' S) / D
      (k' y < 0 → 3 / 10 < (D - 1) * k y ∧ 1 / 5 < S ∧ (17 / 8 : ℝ) < h' S) ∧
      (9 / 17 : ℝ) < A' ∧ 0 < A' ∧
      (1 / 34 : ℝ) < h' A * A' + k' y ∧ 0 < h' A * A' + k' y) ∧
    (Tendsto (fun A : ℝ => h A / 4) (nhdsWithin 1 (Set.Iio 1)) atTop ∧
      ∀ y : ℝ → ℝ, (∀ A : ℝ, A < 1 → 0 ≤ y A ∧ y A < 1) →
        Tendsto (fun A : ℝ => (h A + k (y A)) / 4) (nhdsWithin 1 (Set.Iio 1)) atTop) := by
  intro h k h' k'
  have hh_deriv : ∀ z : ℝ, 0 ≤ z → z < 1 → HasDerivAt h (h' z) z ∧ 1 ≤ h' z := by
    intro z hz0 hz1
    have h1mz : 0 < 1 - z := by linarith
    have hnum : HasDerivAt (fun x : ℝ => x * (1 + x)) (1 * (1 + z) + z * (0 + 1)) z :=
      (hasDerivAt_id z).mul ((hasDerivAt_const z (1 : ℝ)).add (hasDerivAt_id z))
    have hden : HasDerivAt (fun x : ℝ => 1 - x) (0 - 1) z :=
      (hasDerivAt_const z (1 : ℝ)).sub (hasDerivAt_id z)
    have hq := hnum.fun_div hden h1mz.ne'
    have hval : ((1 * (1 + z) + z * (0 + 1)) * (1 - z) - z * (1 + z) * (0 - 1)) / (1 - z) ^ 2 =
        h' z := by
      dsimp only [h']
      field_simp [h1mz.ne']
      ring
    rw [hval] at hq
    refine ⟨hq, ?_⟩
    dsimp only [h']
    have hsq_le : (1 - z) ^ 2 ≤ 1 := by nlinarith
    have hsq_pos : 0 < (1 - z) ^ 2 := sq_pos_of_pos h1mz
    have h2 : (2 : ℝ) ≤ 2 / (1 - z) ^ 2 := (le_div_iff₀ hsq_pos).mpr (by linarith)
    linarith
  have hk_deriv : ∀ y : ℝ, 0 ≤ y → y < 1 → HasDerivAt k (k' y) y ∧ -(1 / 2 : ℝ) < k' y := by
    intro y hy0 hy1
    have h1py : 0 < 1 + y := by linarith
    have hnum : HasDerivAt (fun x : ℝ => x * (1 - x)) (1 * (1 - y) + y * (0 - 1)) y :=
      (hasDerivAt_id y).mul ((hasDerivAt_const y (1 : ℝ)).sub (hasDerivAt_id y))
    have hden : HasDerivAt (fun x : ℝ => 1 + x) (0 + 1) y :=
      (hasDerivAt_const y (1 : ℝ)).add (hasDerivAt_id y)
    have hq := hnum.fun_div hden h1py.ne'
    have hval : ((1 * (1 - y) + y * (0 - 1)) * (1 + y) - y * (1 - y) * (0 + 1)) / (1 + y) ^ 2 =
        k' y := by
      dsimp only [k']
      field_simp [h1py.ne']
      ring
    rw [hval] at hq
    refine ⟨hq, ?_⟩
    dsimp only [k']
    have hsq_lt : (1 + y) ^ 2 < 4 := by nlinarith
    have hsq_pos : 0 < (1 + y) ^ 2 := sq_pos_of_pos h1py
    have hhalf : (1 / 2 : ℝ) < 2 / (1 + y) ^ 2 := (lt_div_iff₀ hsq_pos).mpr (by linarith)
    linarith
  have hbranch : ∀ y S A : ℝ, 0 ≤ y → y < 1 → 0 ≤ S → S < 1 → 0 ≤ A → A < 1 →
      2 * S = D * A - (D + 2) * y →
      h S = (D - 1) * k y →
      let A' := (D + 2 + 2 * (D - 1) * k' y / h' S) / D
      (k' y < 0 → 3 / 10 < (D - 1) * k y ∧ 1 / 5 < S ∧ (17 / 8 : ℝ) < h' S) ∧
      (9 / 17 : ℝ) < A' ∧ 0 < A' ∧
      (1 / 34 : ℝ) < h' A * A' + k' y ∧ 0 < h' A * A' + k' y := by
    intro y S A hy0 hy1 hS0 hS1 hA0 hA1 hrel hhS A'
    have hD_pos : 0 < D := by linarith
    have hDm1_pos : 0 < D - 1 := by linarith
    have hhS_ge1 : 1 ≤ h' S := (hh_deriv S hS0 hS1).2
    have hhA_ge1 : 1 ≤ h' A := (hh_deriv A hA0 hA1).2
    have hky_gt : -(1 / 2 : ℝ) < k' y := (hk_deriv y hy0 hy1).2
    have hneg_branch : k' y < 0 → 3 / 10 < (D - 1) * k y ∧ 1 / 5 < S ∧ (17 / 8 : ℝ) < h' S := by
      intro hky_neg
      have hsq_gt2 : 2 < (1 + y) ^ 2 := by
        dsimp only [k'] at hky_neg
        have h1py2 : 0 < (1 + y) ^ 2 := sq_pos_of_pos (by linarith)
        have : 2 / (1 + y) ^ 2 < 1 := by linarith
        exact (div_lt_one h1py2).mp this
      set c := D / (D + 2)
      have hDp2 : 0 < D + 2 := by linarith
      have hy_lt_c : y < c := by
        dsimp only [c]
        rw [lt_div_iff₀ hDp2]
        nlinarith
      have h1py : 0 < 1 + y := by linarith
      have h1pc : 0 < 1 + c := by dsimp only [c]; positivity
      have hk_diff : k y - k c = (c - y) * (y * c + y + c - 1) / ((1 + y) * (1 + c)) := by
        dsimp only [k]
        field_simp [h1py.ne', h1pc.ne']
        ring
      have hfac2 : 0 < y * c + y + c - 1 := by
        have hrew : y * c + y + c - 1 = ((1 + y) ^ 2 - 2) + (c - y) * (1 + y) := by ring
        rw [hrew]
        have : 0 < (c - y) * (1 + y) := mul_pos (by linarith) h1py
        linarith
      have hky_gt_kc : k c < k y := by
        have hpos_diff : 0 < (c - y) * (y * c + y + c - 1) / ((1 + y) * (1 + c)) :=
          div_pos (mul_pos (by linarith) hfac2) (mul_pos h1py h1pc)
        linarith
      have hkc_eval : (D - 1) * k c = D * (D - 1) / ((D + 1) * (D + 2)) := by
        dsimp only [k, c]
        have hDp1 : D + 1 ≠ 0 := by linarith
        have h2Dp2 : 1 + D / (D + 2) ≠ 0 := by positivity
        field_simp [hDp2.ne', hDp1, h2Dp2]
        ring
      have hkc_ge : (3 / 10 : ℝ) ≤ (D - 1) * k c := by
        rw [hkc_eval]
        have hden : 0 < (D + 1) * (D + 2) := by positivity
        rw [le_div_iff₀ hden]
        have hfact : 10 * (D * (D - 1)) - 3 * ((D + 1) * (D + 2)) = (D - 3) * (7 * D + 2) := by ring
        have hnn : 0 ≤ (D - 3) * (7 * D + 2) := mul_nonneg (by linarith) (by linarith)
        linarith
      have h310 : (3 / 10 : ℝ) < (D - 1) * k y := by
        have : (D - 1) * k c < (D - 1) * k y := mul_lt_mul_of_pos_left hky_gt_kc hDm1_pos
        linarith
      have hS_gt : (1 / 5 : ℝ) < S := by
        have hhS_gt : (3 / 10 : ℝ) < h S := by linarith
        have h1mS : 0 < 1 - S := by linarith
        have hdiff : h S - 3 / 10 = (5 * S - 1) * (2 * S + 3) / (10 * (1 - S)) := by
          dsimp only [h]
          field_simp [h1mS.ne']
          ring
        have hpos_num : 0 < (5 * S - 1) * (2 * S + 3) := by
          have hq : 0 < (5 * S - 1) * (2 * S + 3) / (10 * (1 - S)) := by linarith
          exact (div_pos_iff_of_pos_right (by linarith : 0 < 10 * (1 - S))).mp hq
        have h2S3 : 0 < 2 * S + 3 := by linarith
        nlinarith
      have hh'S_gt : (17 / 8 : ℝ) < h' S := by
        dsimp only [h']
        have h1mS_pos : 0 < 1 - S := by linarith
        have h1mS_lt : 1 - S < 4 / 5 := by linarith
        have hsq_lt : (1 - S) ^ 2 < (4 / 5 : ℝ) ^ 2 :=
          pow_lt_pow_left₀ h1mS_lt h1mS_pos.le (by norm_num)
        have hsq_pos : 0 < (1 - S) ^ 2 := sq_pos_of_pos h1mS_pos
        have h2div : (25 / 8 : ℝ) < 2 / (1 - S) ^ 2 := by
          rw [lt_div_iff₀ hsq_pos]
          nlinarith
        linarith
      exact ⟨h310, hS_gt, hh'S_gt⟩
    have hA'_gt : (9 / 17 : ℝ) < A' := by
      dsimp only [A']
      rw [lt_div_iff₀ hD_pos]
      by_cases hsign : k' y < 0
      · have hh'S_gt : (17 / 8 : ℝ) < h' S := (hneg_branch hsign).2.2
        have hrat_gt : -(4 / 17 : ℝ) < k' y / h' S := by
          have hpos_h' : 0 < h' S := by linarith
          rw [lt_div_iff₀ hpos_h']
          nlinarith
        have hmul_gt : -(8 / 17 : ℝ) * (D - 1) < 2 * (D - 1) * k' y / h' S := by
          have hrew : 2 * (D - 1) * k' y / h' S = 2 * (D - 1) * (k' y / h' S) := by ring
          rw [hrew]
          nlinarith
        linarith
      · push Not at hsign
        have hnn : 0 ≤ 2 * (D - 1) * k' y / h' S := by
          have : 0 < h' S := by linarith
          positivity
        linarith
    have hB'_gt : (1 / 34 : ℝ) < h' A * A' + k' y := by
      have h1 : A' ≤ h' A * A' := by nlinarith
      linarith
    exact ⟨hneg_branch, hA'_gt, by linarith, hB'_gt, by linarith⟩
  have htend_h : Tendsto (fun A : ℝ => h A / 4) (nhdsWithin 1 (Set.Iio 1)) atTop := by
    have h1mA : Tendsto (fun A : ℝ => 1 - A) (nhdsWithin 1 (Set.Iio 1)) (nhdsWithin 0 (Set.Ioi 0)) := by
      refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _ ?_ ?_
      · have hc : Continuous (fun A : ℝ => 1 - A) := by fun_prop
        simpa using (hc.continuousAt (x := (1 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
      · filter_upwards [self_mem_nhdsWithin] with A hA
        exact sub_pos.mpr (Set.mem_Iio.mp hA)
    have hinv : Tendsto (fun A : ℝ => (1 - A)⁻¹) (nhdsWithin 1 (Set.Iio 1)) atTop :=
      tendsto_inv_nhdsGT_zero.comp h1mA
    have hnum : Tendsto (fun A : ℝ => A * (1 + A) / 4) (nhdsWithin 1 (Set.Iio 1)) (nhds (1 / 2 : ℝ)) := by
      have hc : Continuous (fun A : ℝ => A * (1 + A) / 4) := by fun_prop
      have hval : (1 : ℝ) * (1 + 1) / 4 = 1 / 2 := by norm_num
      have ht : Tendsto (fun A : ℝ => A * (1 + A) / 4) (nhdsWithin 1 (Set.Iio 1))
          (nhds ((1 : ℝ) * (1 + 1) / 4)) :=
        (hc.continuousAt (x := (1 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
      rwa [hval] at ht
    have hprod : Tendsto (fun A : ℝ => (A * (1 + A) / 4) * (1 - A)⁻¹)
        (nhdsWithin 1 (Set.Iio 1)) atTop :=
      Filter.Tendsto.pos_mul_atTop (by norm_num : (0 : ℝ) < 1 / 2) hnum hinv
    refine hprod.congr fun A => ?_
    dsimp only [h]
    ring
  refine ⟨hh_deriv, hk_deriv, hbranch, htend_h, ?_⟩
  intro y hy
  refine tendsto_atTop_mono' _ ?_ htend_h
  filter_upwards [self_mem_nhdsWithin] with A hA
  obtain ⟨hy0, hy1⟩ := hy A hA
  have hky_nn : 0 ≤ k (y A) := by
    dsimp only [k]
    have h1 : 0 ≤ 1 - y A := by linarith
    have h2 : 0 < 1 + y A := by linarith
    positivity
  linarith

end OSTQD_P11.BFGParquetCasimirIR
