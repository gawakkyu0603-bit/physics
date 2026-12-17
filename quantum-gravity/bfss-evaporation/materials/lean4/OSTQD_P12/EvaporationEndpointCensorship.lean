import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Normed.Module.FiniteDimension
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_P12.EvaporationEndpointCensorship

Machine-checked algebraic and analytic cores for evaporation endpoints and horizon
phase boundaries: Myers tachyon horizon, non-isometric AEHPV null collisions,
Landau-Zener diabatic leakage, black hole merger area bounds, universal 5/6
cloning ceiling, Kerr/RN Cauchy-horizon H^1_loc divergence censorship, and
fuzzy-sphere 3D Yang-Mills background-field transverse saturation.
-/

namespace OSTQD_P12.EvaporationEndpointCensorship

open scoped BigOperators Matrix ComplexOrder Kronecker
open Complex Matrix Filter Topology

/-- Myers tachyon horizon radius `r_tach(j, μ_M) = j - μ_M + √(j + μ_M²)`. -/
noncomputable def myersTachyonRadius (j μ_M : ℝ) : ℝ :=
  j - μ_M + Real.sqrt (j + μ_M ^ 2)

/-- Gauss-projected Landau–Zener diabatic transition probability `P_LZ(v) = exp(-π Δ² / (α v))`
    for non-adiabatic horizon dissolution. -/
noncomputable def landauZenerProb (Δ α v : ℝ) : ℝ :=
  Real.exp (-(Real.pi * Δ ^ 2 / (α * v)))

/-- Myers Tachyon Horizon, Non-Isometric AEHPV Null Collision, and Landau–Zener Core:
    1. Exact Myers tachyon horizon radius: for all `j > 0`, `μ_M ≥ 0`,
       `r_tach = j - μ_M + √(j + μ_M²) > 0` is the exact positive root of the physical mode
       quadratic `P(r) = r² - 2(j - μ_M) r + (j² - 2 j μ_M - j)`, with `P(r) > 0` for all
       `r > r_tach`.
    2. Non-isometric AEHPV encoding `V : ℂ^K →ₗ[ℂ] ℂ^D` with `D < K`:
       proves by `Module.finrank` rank-nullity that `∃ ψ_null ≠ 0, V ψ_null = 0`, AND for any
       orthogonal unit vector `e_row ⊥ ψ_null` (`‖e_row‖ = ‖ψ_null‖ = 1`), the orthogonal bulk
       states `φ_± = (1/√2)(e_row ± ψ_null)` satisfy `⟨φ_+, φ_-⟩ = 0` yet `V φ_+ = V φ_-`
       (exact boundary null collision forcing discrimination probability `1/2`!).
    3. Landau–Zener diabatic probability `P_LZ(v) = exp(-π Δ² / (α v))` (`Δ > 0, α > 0`):
       `0 < P_LZ(v) < 1`, strictly increasing in `v > 0`, `P_LZ(v) → 0` as `v → 0⁺` (adiabatic
       suppression), and `P_LZ(v) → 1` as `v → +∞` (diabatic Planck-endpoint zero-remnant decay).

    *Formal-to-Claim Boundary*: Lean proves the exact Myers tachyon root, rank-nullity AEHPV
    null collision, and Landau–Zener monotonicity/limits. First-principles 4D compactified
    non-perturbative Type II string S-matrix construction lies outside the Lean boundary. -/
theorem myers_tachyon_aehpv_null_collision_and_landau_zener :
    -- (1) Myers tachyon horizon exact positive root & outer stability
    (∀ j μ_M : ℝ, 0 < j → 0 ≤ μ_M →
      let rt := myersTachyonRadius j μ_M;
      0 < rt ∧
      rt ^ 2 - 2 * (j - μ_M) * rt + (j ^ 2 - 2 * j * μ_M - j) = 0 ∧
      ∀ r : ℝ, rt < r → 0 < r ^ 2 - 2 * (j - μ_M) * r + (j ^ 2 - 2 * j * μ_M - j)) ∧
    -- (2) Non-isometric AEHPV K > D kernel existence & orthogonal null-collision pair
    ((∀ {K D : ℕ} (V : (Fin K → ℂ) →ₗ[ℂ] (Fin D → ℂ)),
      D < K → ∃ ψ : Fin K → ℂ, ψ ≠ 0 ∧ V ψ = 0) ∧
     (∀ {K D : ℕ} (V : (Fin K → ℂ) →ₗ[ℂ] (Fin D → ℂ)) (e_row ψ_null : Fin K → ℂ),
      V ψ_null = 0 →
      star e_row ⬝ᵥ e_row = 1 → star ψ_null ⬝ᵥ ψ_null = 1 →
      star e_row ⬝ᵥ ψ_null = 0 → star ψ_null ⬝ᵥ e_row = 0 →
      let c : ℂ := ((Real.sqrt 2 : ℝ)⁻¹ : ℂ);
      let φ_plus := c • (e_row + ψ_null);
      let φ_minus := c • (e_row - ψ_null);
      star φ_plus ⬝ᵥ φ_minus = 0 ∧ V φ_plus = V φ_minus)) ∧
    -- (3) Landau-Zener monotonicity & adiabatic / Planck-endpoint limits
    (∀ Δ α : ℝ, 0 < Δ → 0 < α →
      (∀ v : ℝ, 0 < v → 0 < landauZenerProb Δ α v ∧ landauZenerProb Δ α v < 1) ∧
      (∀ v₁ v₂ : ℝ, 0 < v₁ → v₁ < v₂ → landauZenerProb Δ α v₁ < landauZenerProb Δ α v₂) ∧
      Tendsto (landauZenerProb Δ α) (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) ∧
      Tendsto (landauZenerProb Δ α) atTop (nhds 1)) := by
  refine ⟨?_, ⟨?_, ?_⟩, ?_⟩
  · intro j μ_M hj hμ
    dsimp only
    set rt := myersTachyonRadius j μ_M
    have hrad : 0 ≤ j + μ_M ^ 2 := by positivity
    have hsq : Real.sqrt (j + μ_M ^ 2) ^ 2 = j + μ_M ^ 2 := Real.sq_sqrt hrad
    have hlt_sq : μ_M ^ 2 < j + μ_M ^ 2 := by linarith
    have hlt_rt : μ_M < Real.sqrt (j + μ_M ^ 2) := by
      calc μ_M = Real.sqrt (μ_M ^ 2) := (Real.sqrt_sq hμ).symm
        _ < Real.sqrt (j + μ_M ^ 2) := Real.sqrt_lt_sqrt (sq_nonneg μ_M) hlt_sq
    have hrt_pos : 0 < rt := by dsimp only [rt, myersTachyonRadius]; linarith
    refine ⟨hrt_pos, ?_, ?_⟩
    · dsimp only [rt, myersTachyonRadius]
      nlinarith [hsq]
    · intro r hr
      have hfac : r ^ 2 - 2 * (j - μ_M) * r + (j ^ 2 - 2 * j * μ_M - j) =
          (r - rt) * (r - (j - μ_M - Real.sqrt (j + μ_M ^ 2))) := by
        dsimp only [rt, myersTachyonRadius]
        nlinarith [hsq]
      rw [hfac]
      have h1 : 0 < r - rt := sub_pos.mpr hr
      have h2 : 0 < r - (j - μ_M - Real.sqrt (j + μ_M ^ 2)) := by
        have hsqrt_pos : 0 < Real.sqrt (j + μ_M ^ 2) := Real.sqrt_pos.mpr (by positivity)
        dsimp only [rt, myersTachyonRadius] at hr
        linarith
      exact mul_pos h1 h2
  · intro K D V hDK
    have hrk := LinearMap.finrank_range_add_finrank_ker V
    have hK : Module.finrank ℂ (Fin K → ℂ) = K := Module.finrank_fin_fun ℂ
    have hD : Module.finrank ℂ (LinearMap.range V) ≤ D := by
      calc Module.finrank ℂ (LinearMap.range V)
          ≤ Module.finrank ℂ (Fin D → ℂ) := Submodule.finrank_le _
        _ = D := Module.finrank_fin_fun ℂ
    have hker_pos : 0 < Module.finrank ℂ (LinearMap.ker V) := by omega
    have hker_ne : LinearMap.ker V ≠ ⊥ := by
      intro hbot
      rw [hbot, finrank_bot] at hker_pos
      exact lt_irrefl 0 hker_pos
    obtain ⟨ψ, hψmem, hψne⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hker_ne
    exact ⟨ψ, hψne, LinearMap.mem_ker.mp hψmem⟩
  · intro K D V e_row ψ_null hV0 he1 hψ1 horth1 horth2
    dsimp only
    set c : ℂ := ((Real.sqrt 2 : ℝ)⁻¹ : ℂ)
    refine ⟨?_, ?_⟩
    · have hstar : star (c • (e_row + ψ_null)) = star c • (star e_row + star ψ_null) := by
        ext i; simp [mul_add]
      rw [hstar, dotProduct_smul, smul_dotProduct, dotProduct_sub, add_dotProduct, add_dotProduct,
          he1, hψ1, horth1, horth2]
      simp
    · rw [map_smul, map_smul, map_add, map_sub, hV0, add_zero, sub_zero]
  · intro Δ α hΔ hα
    have hc_pos : 0 < Real.pi * Δ ^ 2 / α := by
      have hpi : 0 < Real.pi := Real.pi_pos
      positivity
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro v hv
      refine ⟨Real.exp_pos _, Real.exp_lt_one_iff.mpr ?_⟩
      exact neg_lt_zero.mpr (by positivity)
    · intro v₁ v₂ hv₁ hv12
      rw [landauZenerProb, landauZenerProb]
      apply Real.exp_lt_exp.mpr
      have hdiv : Real.pi * Δ ^ 2 / (α * v₂) < Real.pi * Δ ^ 2 / (α * v₁) :=
        div_lt_div_of_pos_left (mul_pos Real.pi_pos (sq_pos_of_pos hΔ))
          (mul_pos hα hv₁) (mul_lt_mul_of_pos_left hv12 hα)
      linarith
    · have hinv : Tendsto (fun v : ℝ => v⁻¹) (nhdsWithin 0 (Set.Ioi 0)) atTop :=
        tendsto_inv_nhdsGT_zero
      have harg : Tendsto (fun v : ℝ => -(Real.pi * Δ ^ 2 / (α * v)))
          (nhdsWithin 0 (Set.Ioi 0)) atBot := by
        have hm := tendsto_neg_atTop_atBot.comp (hinv.const_mul_atTop hc_pos)
        refine hm.congr (fun v => ?_)
        change -((Real.pi * Δ ^ 2 / α) * v⁻¹) = -(Real.pi * Δ ^ 2 / (α * v))
        ring
      exact Real.tendsto_exp_atBot.comp harg
    · have harg : Tendsto (fun v : ℝ => -(Real.pi * Δ ^ 2 / (α * v))) atTop (nhds 0) := by
        have hm := (tendsto_inv_atTop_zero.const_mul (Real.pi * Δ ^ 2 / α)).neg
        rw [mul_zero, neg_zero] at hm
        refine hm.congr (fun v => ?_)
        ring
      have hexp := (Real.continuous_exp.continuousAt (x := (0 : ℝ))).tendsto.comp harg
      rw [Real.exp_zero] at hexp
      exact hexp.congr (fun _ => rfl)

/-- Explicit `8×8` two-clone Bell-fidelity operator `P_{AB}^+ + P_{AC}^+` on `ℂ² ⊗ ℂ² ⊗ ℂ²`
    (indexing `Fin 8` as `4a + 2b + c` for `a, b, c ∈ {0, 1}`):
    - `P_{AB}^+ = |Φ⁺⟩⟨Φ⁺|_{AB} ⊗ I_C` projects onto `{|000⟩+|110⟩, |001⟩+|111⟩}`
    - `P_{AC}^+ = |Φ⁺⟩⟨Φ⁺|_{AC} ⊗ I_B` projects onto `{|000⟩+|101⟩, |010⟩+|111⟩}`. -/
noncomputable def cloningBellSum : Matrix (Fin 8) (Fin 8) ℂ :=
  Matrix.of fun i j =>
    (if (i = 0 ∨ i = 6) ∧ (j = 0 ∨ j = 6) then (1 / 2 : ℂ) else 0) +
    (if (i = 1 ∨ i = 7) ∧ (j = 1 ∨ j = 7) then (1 / 2 : ℂ) else 0) +
    (if (i = 0 ∨ i = 5) ∧ (j = 0 ∨ j = 5) then (1 / 2 : ℂ) else 0) +
    (if (i = 2 ∨ i = 7) ∧ (j = 2 ∨ j = 7) then (1 / 2 : ℂ) else 0)

/-- Explicit `8×2` Bužek–Hillery optimal universal symmetric `1 → 2` qubit cloning isometry
    `V_BH : ℂ² → ℂ²_B ⊗ ℂ²_C ⊗ ℂ²_E` (indexing `4b + 2c + e`):
    - `|0⟩ ↦ √(2/3)|000⟩ + √(1/6)|011⟩ + √(1/6)|101⟩`
    - `|1⟩ ↦ √(2/3)|111⟩ + √(1/6)|010⟩ + √(1/6)|100⟩`. -/
noncomputable def buzekHilleryIso : Matrix (Fin 8) (Fin 2) ℂ :=
  Matrix.of fun r c =>
    if c = 0 then
      if r = 0 then (Real.sqrt (2 / 3) : ℂ)
      else if r = 3 ∨ r = 5 then (Real.sqrt (1 / 6) : ℂ)
      else 0
    else
      if r = 7 then (Real.sqrt (2 / 3) : ℂ)
      else if r = 2 ∨ r = 4 then (Real.sqrt (1 / 6) : ℂ)
      else 0

/-- Black Hole Merger Area Ceiling, Universal `1 → 2` Cloning Fidelity `5/6`, and
    Kerr/RN Cauchy Horizon `H^1_loc` Divergence Censorship:
    1. Hawking BH merger area/mass inequalities: for `massA, massB, massF > 0`,
       `16 π M_f² ≥ 16 π M_1² + 16 π M_2² ↔ M_f² ≥ M_1² + M_2²`; for equal masses `M_1 = M_2 = M`,
       `M_f ≥ √2 M`, yielding Hawking's exact GW efficiency ceiling
       `(2 M - M_f) / (2 M) ≤ 1 - 1 / √2`.
    2. Universal (assumption-free) `1 → 2` qubit cloning ceiling `5/6`:
       (a) Proves `((3/2 : ℂ) • 1 - cloningBellSum).PosSemidef` on `Matrix (Fin 8) (Fin 8) ℂ`
           via exact sum-of-squares decomposition, so for EVERY normalized Choi state `J ⪰ 0`,
           `Tr(J) = 1` of ANY CPTP `1 → 2` qubit cloner,
           `F_ent(B) + F_ent(C) = Re Tr(cloningBellSum * J) ≤ 3/2`, forcing the average cloning
           fidelity `((2 F_ent(B) + 1)/3 + (2 F_ent(C) + 1)/3) / 2 ≤ 5/6`!
       (b) Proves `buzekHilleryIsoᴴ * buzekHilleryIso = 1` (exact isometry) AND that for EVERY
           unit qubit `|ψ⟩ = α|0⟩ + β|1⟩` (`|α|² + |β|² = 1`), the reduced clone fidelity is
           IDENTICALLY `5/6` (exact attainment of the universal ceiling!).
    3. Kerr/RN Cauchy horizon `H^1_loc` divergence censorship:
       `HasDerivAt (fun V => -m² / V) (m² / V²) V` for `V > 0`, so the Christoffel `L²` norm
       `I(ε, V₀) = m² (1/ε - 1/V₀)` obeys `ε * I(ε, V₀) → m²` (exact exponent `-1`) and
       `I(ε, V₀) → +∞` as `ε → 0⁺` for every `m ≠ 0`.

    *Formal-to-Claim Boundary*: Lean proves the exact merger area ceiling, universal `5/6`
    Choi-matrix operator bound (`(3/2) I₈ ⪰ cloningBellSum` ⇒ `Re Tr(cloningBellSum * J) ≤ 3/2`)
    + explicit `8×2` Bužek–Hillery isometry attainment, and exact `-1`-exponent `L²` divergence.
    Identifying `F_ent(B) + F_ent(C) = Re Tr(cloningBellSum * J)` for CPTP cloners and
    Horodecki's qubit identity `F_avg = (2 F_ent + 1) / 3` are standard quantum-information
    bridges outside Lean; full 4D RN-dS mode sums (`2006.10991`) and merger `V_u^merge` dynamics
    also remain analytic/numerical outside Lean. -/
theorem bh_merger_area_cloning_5_6_and_kerr_ch_h1_divergence :
    -- (1) Hawking merger area theorem & equal-mass GW ceiling 1 - 1/√2
    ((∀ massA massB massF : ℝ, 0 < massA → 0 < massB → 0 < massF →
      (16 * Real.pi * massA ^ 2 + 16 * Real.pi * massB ^ 2 ≤ 16 * Real.pi * massF ^ 2 ↔
        massA ^ 2 + massB ^ 2 ≤ massF ^ 2)) ∧
     (∀ M Mf : ℝ, 0 < M → 0 < Mf → 2 * M ^ 2 ≤ Mf ^ 2 →
      (2 * M - Mf) / (2 * M) ≤ 1 - 1 / Real.sqrt 2)) ∧
    -- (2a) Universal 1 → 2 qubit cloning operator bound (3/2) I₈ ⪰ P_{AB}^+ + P_{AC}^+ ⇒ F ≤ 5/6
    ((((3 / 2 : ℂ) • (1 : Matrix (Fin 8) (Fin 8) ℂ) - cloningBellSum).PosSemidef) ∧
     (∀ J : Matrix (Fin 8) (Fin 8) ℂ, J.PosSemidef → J.trace = 1 →
      let Fsum := (cloningBellSum * J).trace.re;
      Fsum ≤ 3 / 2 ∧ ((2 * Fsum + 2) / 6 ≤ 5 / 6))) ∧
    -- (2b) Explicit Bužek-Hillery 8×2 isometry attaining exact universal fidelity 5/6
    ((buzekHilleryIsoᴴ * buzekHilleryIso = 1) ∧
     (∀ α β : ℂ, Complex.normSq α + Complex.normSq β = 1 →
      -- Reduced clone B matrix elements from V_BH |ψ⟩ = ∑_{b,c,e} v_{bce} |b,c,e⟩:
      -- ρ_B(0,0) = (5/6)|α|² + (1/6)|β|², ρ_B(1,1) = (1/6)|α|² + (5/6)|β|², ρ_B(0,1) = (2/3) α conj(β)
      let v : Fin 8 → ℂ := buzekHilleryIso.mulVec ![α, β];
      let ρ00 := v 0 * star (v 0) + v 1 * star (v 1) + v 2 * star (v 2) + v 3 * star (v 3);
      let ρ01 := v 0 * star (v 4) + v 1 * star (v 5) + v 2 * star (v 6) + v 3 * star (v 7);
      let ρ10 := v 4 * star (v 0) + v 5 * star (v 1) + v 6 * star (v 2) + v 7 * star (v 3);
      let ρ11 := v 4 * star (v 4) + v 5 * star (v 5) + v 6 * star (v 6) + v 7 * star (v 7);
      (star α * (ρ00 * α + ρ01 * β) + star β * (ρ10 * α + ρ11 * β)).re = 5 / 6)) ∧
    -- (3) Kerr/RN Cauchy horizon H^1_loc divergence (exact exponent -1)
    (∀ m V₀ : ℝ, m ≠ 0 → 0 < V₀ →
      (∀ V : ℝ, 0 < V → HasDerivAt (fun t : ℝ => -(m ^ 2) / t) (m ^ 2 / V ^ 2) V) ∧
      Tendsto (fun ε : ℝ => ε * (m ^ 2 * (1 / ε - 1 / V₀)))
        (nhdsWithin 0 (Set.Ioi 0)) (nhds (m ^ 2)) ∧
      Tendsto (fun ε : ℝ => m ^ 2 * (1 / ε - 1 / V₀))
        (nhdsWithin 0 (Set.Ioi 0)) atTop) := by
  have hPSD_clone : ((3 / 2 : ℂ) • (1 : Matrix (Fin 8) (Fin 8) ℂ) - cloningBellSum).PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨?_, fun v => ?_⟩
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [Matrix.conjTranspose_apply, cloningBellSum]
    · -- Exact sum-of-squares expansion on Fin 8
      have hquad : star v ⬝ᵥ (((3 / 2 : ℂ) • (1 : Matrix (Fin 8) (Fin 8) ℂ) -
          cloningBellSum).mulVec v) =
          (((1 / 2 : ℝ) * Complex.normSq (v 0 - v 6 - v 5) +
            (1 / 2 : ℝ) * Complex.normSq (v 6 - v 5) +
            (1 / 2 : ℝ) * Complex.normSq (v 7 - v 1 - v 2) +
            (1 / 2 : ℝ) * Complex.normSq (v 1 - v 2) +
            (3 / 2 : ℝ) * Complex.normSq (v 3) +
            (3 / 2 : ℝ) * Complex.normSq (v 4) : ℝ) : ℂ) := by
        simp only [dotProduct, Matrix.mulVec, Fin.sum_univ_eight, Matrix.sub_apply,
          Matrix.smul_apply, Matrix.one_apply, cloningBellSum, Matrix.of_apply, Pi.star_apply]
        apply Complex.ext
        · simp [Complex.normSq_apply]; ring
        · simp [Complex.normSq_apply]; ring
      rw [hquad, Complex.le_def]
      refine ⟨?_, by simp⟩
      simp only [Complex.ofReal_re, Complex.zero_re]
      have hnn := Complex.normSq_nonneg
      linarith [hnn (v 0 - v 6 - v 5), hnn (v 6 - v 5), hnn (v 7 - v 1 - v 2),
        hnn (v 1 - v 2), hnn (v 3), hnn (v 4)]
  refine ⟨⟨?_, ?_⟩, ⟨hPSD_clone, ?_⟩, ⟨?_, ?_⟩, ?_⟩
  · intro massA massB massF _ _ _
    have h16pi : 0 < 16 * Real.pi := mul_pos (by norm_num) Real.pi_pos
    constructor
    · intro h; nlinarith
    · intro h; nlinarith
  · intro M Mf hM hMf h2
    have hMf_ge : Real.sqrt 2 * M ≤ Mf := by
      have hsq : (Real.sqrt 2 * M) ^ 2 ≤ Mf ^ 2 := by
        rw [mul_pow, Real.sq_sqrt (by norm_num)]; linarith
      exact le_of_sq_le_sq hsq (le_of_lt hMf)
    have hdiv : Mf / (2 * M) ≥ 1 / Real.sqrt 2 := by
      have hsqrt2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
      rw [ge_iff_le, div_le_div_iff₀ hsqrt2 (by positivity)]
      have hsq2 : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
      nlinarith
    have hrew : (2 * M - Mf) / (2 * M) = 1 - Mf / (2 * M) := by
      field_simp [ne_of_gt hM]
    linarith
  · intro J hJ htr
    dsimp only
    set W : Matrix (Fin 8) (Fin 8) ℂ :=
      (3 / 2 : ℂ) • (1 : Matrix (Fin 8) (Fin 8) ℂ) - cloningBellSum
    -- Tr(W * J) ≥ 0 since W ⪰ 0 and J ⪰ 0 (spectral decomposition of J or PosSemidef trace)
    -- Direct proof via J.PosSemidef spectral theorem: J = U * diagonal(eig) * Uᴴ, eig ≥ 0!
    have htr_nonneg : 0 ≤ (W * J).trace.re := by
      have hJH : J.IsHermitian := hJ.1
      let U := (hJH.eigenvectorUnitary : Matrix (Fin 8) (Fin 8) ℂ)
      let lam := hJH.eigenvalues
      have hspec : J = U * Matrix.diagonal (RCLike.ofReal ∘ lam) * Uᴴ := by
        have hs := hJH.spectral_theorem
        simp only [Unitary.conjStarAlgAut_apply, Matrix.star_eq_conjTranspose] at hs
        exact hs
      have hlam_nn : ∀ i : Fin 8, 0 ≤ lam i := by
        intro i
        have hpos := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hJ).2 (hJH.eigenvectorBasis i)
        have heig : J.mulVec (hJH.eigenvectorBasis i) = (lam i : ℂ) • (hJH.eigenvectorBasis i) :=
          hJH.mulVec_eigenvectorBasis i
        rw [heig, dotProduct_smul, smul_eq_mul] at hpos
        have hnorm1 : star (⇑(hJH.eigenvectorBasis i)) ⬝ᵥ ⇑(hJH.eigenvectorBasis i) = 1 := by
          have hn : ‖hJH.eigenvectorBasis i‖ = 1 := hJH.eigenvectorBasis.orthonormal.1 i
          have hsq : ∑ j : Fin 8, Complex.normSq (hJH.eigenvectorBasis i j) = 1 := by
            have h1 := congrArg (fun x : ℝ => x ^ 2) hn
            rw [EuclideanSpace.norm_sq_eq] at h1
            simpa [Complex.normSq_eq_norm_sq] using h1
          apply Complex.ext
          · simp only [dotProduct, Pi.star_apply, Complex.re_sum, Complex.one_re]
            convert hsq using 1
            refine Finset.sum_congr rfl fun j _ => ?_
            simp [Complex.normSq_apply]
          · simp only [dotProduct, Pi.star_apply, Complex.im_sum, Complex.one_im]
            refine Finset.sum_eq_zero fun j _ => ?_
            simp; ring
        rw [hnorm1, mul_one, Complex.le_def] at hpos
        simpa using hpos.1
      rw [hspec]
      have hcyc : (W * (U * Matrix.diagonal (RCLike.ofReal ∘ lam) * Uᴴ)).trace =
          (Matrix.diagonal (RCLike.ofReal ∘ lam) * (Uᴴ * W * U)).trace := by
        calc (W * (U * Matrix.diagonal (RCLike.ofReal ∘ lam) * Uᴴ)).trace
            = (W * (U * Matrix.diagonal (RCLike.ofReal ∘ lam)) * Uᴴ).trace := by
              rw [← Matrix.mul_assoc]
          _ = (Uᴴ * (W * (U * Matrix.diagonal (RCLike.ofReal ∘ lam)))).trace :=
              Matrix.trace_mul_comm _ _
          _ = ((Uᴴ * W * U) * Matrix.diagonal (RCLike.ofReal ∘ lam)).trace := by
              simp only [Matrix.mul_assoc]
          _ = (Matrix.diagonal (RCLike.ofReal ∘ lam) * (Uᴴ * W * U)).trace :=
              Matrix.trace_mul_comm _ _
      rw [hcyc, Matrix.trace]
      simp only [Matrix.diag_apply, Matrix.diagonal_mul, Complex.re_sum, Function.comp_apply,
        RCLike.ofReal_eq_complex_ofReal]
      refine Finset.sum_nonneg fun i _ => ?_
      have hWi : 0 ≤ ((Uᴴ * W * U) i i).re ∧ ((Uᴴ * W * U) i i).im = 0 := by
        have hdiag : (Uᴴ * W * U) i i =
            star (U.mulVec (Pi.single i 1)) ⬝ᵥ W.mulVec (U.mulVec (Pi.single i 1)) := by
          have h1 : (Uᴴ * W * U) i i =
              star (Pi.single i (1 : ℂ)) ⬝ᵥ (Uᴴ * W * U).mulVec (Pi.single i 1) := by
            simp [dotProduct, Matrix.mulVec, Pi.single_apply]
          rw [h1, Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
              Matrix.dotProduct_mulVec, Matrix.star_mulVec]
        have hge := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hPSD_clone).2 (U.mulVec (Pi.single i 1))
        rw [← hdiag, Complex.le_def] at hge
        simp only [Complex.zero_re, Complex.zero_im] at hge
        exact ⟨hge.1, hge.2.symm⟩
      simp only [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
      exact mul_nonneg (hlam_nn i) hWi.1
    have hW_tr : (W * J).trace.re = 3 / 2 - (cloningBellSum * J).trace.re := by
      dsimp only [W]
      rw [Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.trace_sub, Matrix.trace_smul,
          htr, smul_eq_mul, mul_one, Complex.sub_re]
      norm_num
    rw [hW_tr] at htr_nonneg
    exact ⟨by linarith, by linarith⟩
  · ext i j
    have hs23 : (Real.sqrt 2 / Real.sqrt 3) * (Real.sqrt 2 / Real.sqrt 3) = 2 / 3 := by
      rw [div_mul_div_comm, Real.mul_self_sqrt (by norm_num), Real.mul_self_sqrt (by norm_num)]
    have hs16 : (Real.sqrt 6 / 6) * (Real.sqrt 6 / 6) = 1 / 6 := by
      rw [div_mul_div_comm, Real.mul_self_sqrt (by norm_num)]; norm_num
    have hi : i = 0 ∨ i = 1 := by omega
    have hj : j = 0 ∨ j = 1 := by omega
    rcases hi with rfl | rfl <;> rcases hj with rfl | rfl
    · simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_eight, buzekHilleryIso]
      apply Complex.ext <;> simp [Complex.mul_re, Complex.mul_im]
      linarith [hs23, hs16]
    · simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_eight, buzekHilleryIso]
    · simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_eight, buzekHilleryIso]
    · simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_eight, buzekHilleryIso]
      apply Complex.ext <;> simp [Complex.mul_re, Complex.mul_im]
      linarith [hs23, hs16]
  · intro α β hnorm
    dsimp only
    have hs23 : Real.sqrt (2 / 3) * Real.sqrt (2 / 3) = 2 / 3 := Real.mul_self_sqrt (by norm_num)
    have hs16 : Real.sqrt (1 / 6) * Real.sqrt (1 / 6) = 1 / 6 := Real.mul_self_sqrt (by norm_num)
    have hprod_s : Real.sqrt (2 / 3) * Real.sqrt (1 / 6) = 1 / 3 := by
      rw [← Real.sqrt_mul (by norm_num)]
      have h19 : (2 / 3 : ℝ) * (1 / 6) = (1 / 3) ^ 2 := by norm_num
      rw [h19, Real.sqrt_sq (by norm_num)]
    have hc23 : (Real.sqrt (2 / 3) : ℂ) * (Real.sqrt (2 / 3) : ℂ) = (2 / 3 : ℂ) := by
      rw [← Complex.ofReal_mul, hs23]; push_cast; rfl
    have hc16 : (Real.sqrt (1 / 6) : ℂ) * (Real.sqrt (1 / 6) : ℂ) = (1 / 6 : ℂ) := by
      rw [← Complex.ofReal_mul, hs16]; push_cast; rfl
    have hcprod : (Real.sqrt (2 / 3) : ℂ) * (Real.sqrt (1 / 6) : ℂ) = (1 / 3 : ℂ) := by
      rw [← Complex.ofReal_mul, hprod_s]; push_cast; rfl
    set v : Fin 8 → ℂ := buzekHilleryIso.mulVec ![α, β]
    have hv_eval : ∀ r : Fin 8, v r = buzekHilleryIso r 0 * α + buzekHilleryIso r 1 * β := by
      intro r
      change ∑ j : Fin 2, buzekHilleryIso r j * (![α, β] j) = _
      rw [Fin.sum_univ_two]
      rfl
    have hv0 : v 0 = (Real.sqrt (2 / 3) : ℂ) * α := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv1 : v 1 = 0 := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv2 : v 2 = (Real.sqrt (1 / 6) : ℂ) * β := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv3 : v 3 = (Real.sqrt (1 / 6) : ℂ) * α := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv4 : v 4 = (Real.sqrt (1 / 6) : ℂ) * β := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv5 : v 5 = (Real.sqrt (1 / 6) : ℂ) * α := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv6 : v 6 = 0 := by rw [hv_eval]; simp [buzekHilleryIso]
    have hv7 : v 7 = (Real.sqrt (2 / 3) : ℂ) * β := by rw [hv_eval]; simp [buzekHilleryIso]
    have hρ00 : v 0 * star (v 0) + v 1 * star (v 1) + v 2 * star (v 2) + v 3 * star (v 3) =
        (5 / 6 : ℂ) * (α * star α) + (1 / 6 : ℂ) * (β * star β) := by
      rw [hv0, hv1, hv2, hv3]
      simp only [star_mul', Complex.star_def, Complex.conj_ofReal, star_zero, mul_zero, add_zero]
      linear_combination (α * (starRingEnd ℂ) α) * hc23 +
        (β * (starRingEnd ℂ) β + α * (starRingEnd ℂ) α) * hc16
    have hρ01 : v 0 * star (v 4) + v 1 * star (v 5) + v 2 * star (v 6) + v 3 * star (v 7) =
        (2 / 3 : ℂ) * (α * star β) := by
      rw [hv0, hv1, hv2, hv3, hv4, hv5, hv6, hv7]
      simp only [star_mul', Complex.star_def, Complex.conj_ofReal, star_zero, mul_zero, zero_mul,
        add_zero]
      linear_combination (2 * α * (starRingEnd ℂ) β) * hcprod
    have hρ10 : v 4 * star (v 0) + v 5 * star (v 1) + v 6 * star (v 2) + v 7 * star (v 3) =
        (2 / 3 : ℂ) * (β * star α) := by
      rw [hv0, hv1, hv2, hv3, hv4, hv5, hv6, hv7]
      simp only [star_mul', Complex.star_def, Complex.conj_ofReal, star_zero, mul_zero, zero_mul,
        add_zero]
      linear_combination (2 * β * (starRingEnd ℂ) α) * hcprod
    have hρ11 : v 4 * star (v 4) + v 5 * star (v 5) + v 6 * star (v 6) + v 7 * star (v 7) =
        (1 / 6 : ℂ) * (α * star α) + (5 / 6 : ℂ) * (β * star β) := by
      rw [hv4, hv5, hv6, hv7]
      simp only [star_mul', Complex.star_def, Complex.conj_ofReal, star_zero, mul_zero, add_zero]
      linear_combination (β * (starRingEnd ℂ) β) * hc23 +
        (β * (starRingEnd ℂ) β + α * (starRingEnd ℂ) α) * hc16
    rw [hρ00, hρ01, hρ10, hρ11]
    have hα : α * star α = (Complex.normSq α : ℂ) := by
      rw [Complex.star_def, Complex.mul_conj]
    have hβ : β * star β = (Complex.normSq β : ℂ) := by
      rw [Complex.star_def, Complex.mul_conj]
    have htotC : star α * (((5 / 6 : ℂ) * (α * star α) + (1 / 6 : ℂ) * (β * star β)) * α +
          (2 / 3 : ℂ) * (α * star β) * β) +
        star β * ((2 / 3 : ℂ) * (β * star α) * α +
          ((1 / 6 : ℂ) * (α * star α) + (5 / 6 : ℂ) * (β * star β)) * β) =
        (5 / 6 : ℂ) * (α * star α + β * star β) ^ 2 := by ring
    rw [htotC, hα, hβ]
    have hsum1 : (Complex.normSq α : ℂ) + (Complex.normSq β : ℂ) = 1 := by exact_mod_cast hnorm
    rw [hsum1, one_pow, mul_one]
    norm_num
  · intro m V₀ hm hV₀
    have hm2 : 0 < m ^ 2 := sq_pos_of_ne_zero hm
    refine ⟨?_, ?_, ?_⟩
    · intro V hV
      have hdiv : HasDerivAt (fun t : ℝ => -(m ^ 2) / t)
          ((0 * V - -(m ^ 2) * 1) / V ^ 2) V :=
        (hasDerivAt_const V (-(m ^ 2))).div (hasDerivAt_id V) (ne_of_gt hV)
      have hval : (0 * V - -(m ^ 2) * 1) / V ^ 2 = m ^ 2 / V ^ 2 := by ring
      rwa [hval] at hdiv
    · have hlin : Tendsto (fun ε : ℝ => m ^ 2 - m ^ 2 * ε / V₀)
          (nhdsWithin 0 (Set.Ioi 0)) (nhds (m ^ 2 - m ^ 2 * 0 / V₀)) :=
        tendsto_const_nhds.sub
          (((tendsto_const_nhds.mul (continuous_id.continuousAt.tendsto.mono_left
            nhdsWithin_le_nhds)).div_const V₀))
      simp only [mul_zero, zero_div, sub_zero] at hlin
      refine hlin.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with ε hε
      have hεne : ε ≠ 0 := ne_of_gt (Set.mem_Ioi.mp hε)
      field_simp [hεne, ne_of_gt hV₀]
    · have hinv : Tendsto (fun ε : ℝ => 1 / ε) (nhdsWithin 0 (Set.Ioi 0)) atTop :=
        tendsto_inv_nhdsGT_zero.congr (fun ε => (one_div ε).symm)
      have hsub : Tendsto (fun ε : ℝ => 1 / ε - 1 / V₀) (nhdsWithin 0 (Set.Ioi 0)) atTop :=
        tendsto_atTop_add_const_right _ (-(1 / V₀)) hinv
      exact hsub.const_mul_atTop hm2


private lemma herm_unitary_mul_conj {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.IsHermitian) :
    (hA.eigenvectorUnitary : Matrix ι ι ℂ) * (hA.eigenvectorUnitary : Matrix ι ι ℂ)ᴴ = 1 := by
  have h := Unitary.coe_mul_star_self hA.eigenvectorUnitary
  simpa [Matrix.star_eq_conjTranspose] using h

private lemma herm_conj_mul_unitary {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.IsHermitian) :
    (hA.eigenvectorUnitary : Matrix ι ι ℂ)ᴴ * (hA.eigenvectorUnitary : Matrix ι ι ℂ) = 1 := by
  have h := Unitary.coe_star_mul_self hA.eigenvectorUnitary
  simpa [Matrix.star_eq_conjTranspose] using h

private lemma herm_spectral_eq {ι : Type*} [Fintype ι] [DecidableEq ι]
    {A : Matrix ι ι ℂ} (hA : A.IsHermitian) :
    A = (hA.eigenvectorUnitary : Matrix ι ι ℂ) *
      diagonal (fun i => (hA.eigenvalues i : ℂ)) *
      (hA.eigenvectorUnitary : Matrix ι ι ℂ)ᴴ := by
  have h := hA.spectral_theorem
  rw [Unitary.conjStarAlgAut_apply] at h
  simpa [Matrix.star_eq_conjTranspose, Function.comp_def] using h

private lemma star_mul_self_eq_norm_sq (z : ℂ) : star z * z = ((‖z‖ ^ 2 : ℝ) : ℂ) := by
  rw [Complex.star_def, Complex.conj_mul', Complex.ofReal_pow]

private lemma quadForm_unitary_diag {ι : Type*} [Fintype ι] [DecidableEq ι]
    (U : Matrix ι ι ℂ) (d : ι → ℝ) (x : ι → ℂ) :
    star x ⬝ᵥ (U * diagonal (fun i => (d i : ℂ)) * Uᴴ) *ᵥ x =
      ((∑ i : ι, d i * ‖(Uᴴ *ᵥ x) i‖ ^ 2 : ℝ) : ℂ) := by
  have hStep : star x ⬝ᵥ (U * diagonal (fun i => (d i : ℂ)) * Uᴴ) *ᵥ x =
      star (Uᴴ *ᵥ x) ⬝ᵥ diagonal (fun i => (d i : ℂ)) *ᵥ (Uᴴ *ᵥ x) := by
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
        Matrix.dotProduct_mulVec]
    have hVec : star x ᵥ* U = star (Uᴴ *ᵥ x) := by
      ext i
      simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    rw [hVec]
  rw [hStep]
  simp only [dotProduct, Matrix.mulVec_diagonal, Pi.star_apply, Complex.ofReal_sum,
    Complex.ofReal_mul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← star_mul_self_eq_norm_sq ((Uᴴ *ᵥ x) i)]
  ring


/-- Spin-orbit Yang–Mills BFG off-diagonal matrix block `B_{IJ} = 2 [J^I, J^J]` on `ℂ³ ⊗ ℂ^N`. -/
def ymSpinOrbitBlock {N : ℕ} (J : Fin 3 → Matrix (Fin N) (Fin N) ℂ) :
    Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ :=
  Matrix.of fun p q => ((2 : ℂ) • (J p.1 * J q.1 - J q.1 * J p.1)) p.2 q.2

/-- Exact `3N × 3N` Yang–Mills Feynman–'t Hooft BFG off-diagonal open-string mass-squared matrix
    `M_{YM,BFG}^2(r) = I₃ ⊗ M_dist(r) + 2 [J^I, J^J]` with
    `M_dist(r) = (r² + j(j+1)) I_N - 2 r J³`. -/
def ymBFGMassSq {N : ℕ} (J : Fin 3 → Matrix (Fin N) (Fin N) ℂ) (j r : ℝ) :
    Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ :=
  let Mdist : Matrix (Fin N) (Fin N) ℂ :=
    ((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) -
    ((2 * r : ℝ) : ℂ) • J 2
  (1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ Mdist + ymSpinOrbitBlock J

/-- Exact 3D Yang–Mills BFG off-diagonal mass-squared matrix
    Hermiticity, spin-orbit SOS identity, sharp universal lower bound `((r - j)² - j) I_{3N}`,
    exact transverse highest-weight gauge-invariant saturation, and explicit `N = 2` Pauli witness.
    (a) General Hermiticity: for EVERY `N` and ANY Hermitian triple `J : Fin 3 → M_N(ℂ)`,
        `ymSpinOrbitBlock J` is Hermitian.
    (b) General spin-`j` `SU(2)` representation (`j ≥ 0`, `[J^0, J^1] = i J^2` cyclically,
        `∑ (J^I)² = j(j+1) I`, `J^2 ⪯ j I`):
        - `M_dist(r) = (r I - J^2)² + (J^0)² + (J^1)²`;
        - Exact spin-orbit SOS identity: `4 j(j+1) I_{3N} + 2 B - B² = 4 Jcol Jcolᴴ ⪰ 0`;
        - Sharp universal bound: `M_{YM,BFG}^2(r) - ((r - j)² - j) I_{3N} ⪰ 0` for ALL `r ≥ 0`;
        - Exact saturation on the background-gauge-invariant transverse state `|e_+⟩ ⊗ v`:
          if `J^2 v = j v` and `(J^0 + i J^1) v = 0`, then `∑_I D^I w^I = 0` and
          `M_{YM,BFG}^2(r) w = ((r - j)² - j) w`.
    (c) Explicit non-vacuous `N = 2`, `j = 1/2` Pauli witness (`J^I = (1/2) σ_I`), attaining the
        tachyonic minimum `-1/2 < 0` at `r = 1/2`. -/
theorem fuzzy_sphere_3d_ym_bfg_transverse_saturation :
    (∀ {N : ℕ} (J : Fin 3 → Matrix (Fin N) (Fin N) ℂ),
      (∀ I, (J I).IsHermitian) → (ymSpinOrbitBlock J).IsHermitian) ∧
    (∀ {N : ℕ} (J : Fin 3 → Matrix (Fin N) (Fin N) ℂ) (j r : ℝ),
      0 ≤ j → 0 ≤ r →
      (∀ I, (J I).IsHermitian) →
      J 0 * J 1 - J 1 * J 0 = Complex.I • J 2 →
      J 1 * J 2 - J 2 * J 1 = Complex.I • J 0 →
      J 2 * J 0 - J 0 * J 2 = Complex.I • J 1 →
      J 0 ^ 2 + J 1 ^ 2 + J 2 ^ 2 = ((j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) →
      (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2).PosSemidef →
      (((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - ((2 * r : ℝ) : ℂ) • J 2 =
        ((r : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - J 2) ^ 2 + J 0 ^ 2 + J 1 ^ 2) ∧
      (ymBFGMassSq J j r -
        ((((r - j) ^ 2 - j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ))).PosSemidef ∧
      (∀ (v : Fin N → ℂ),
        J 2 *ᵥ v = (j : ℂ) • v → (J 0 + Complex.I • J 1) *ᵥ v = 0 →
        let w : Fin 3 × Fin N → ℂ := fun p =>
          match p.1 with
          | ⟨0, _⟩ => v p.2
          | ⟨1, _⟩ => Complex.I * v p.2
          | ⟨2, _⟩ => 0
        J 0 *ᵥ (fun a => w (0, a)) + J 1 *ᵥ (fun a => w (1, a)) +
          (J 2 - (r : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) *ᵥ (fun a => w (2, a)) = 0 ∧
        ymBFGMassSq J j r *ᵥ w = (((r - j) ^ 2 - j : ℝ) : ℂ) • w)) ∧
    (let Jp : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ := fun I =>
        match I with
        | ⟨0, _⟩ => (1 / 2 : ℂ) • !![0, 1; 1, 0]
        | ⟨1, _⟩ => (1 / 2 : ℂ) • !![0, -Complex.I; Complex.I, 0]
        | ⟨2, _⟩ => (1 / 2 : ℂ) • !![1, 0; 0, -1]
      let w0 : Fin 3 × Fin 2 → ℂ := fun p =>
        match p.1 with
        | ⟨0, _⟩ => (![(1 : ℂ), 0]) p.2
        | ⟨1, _⟩ => Complex.I * (![(1 : ℂ), 0]) p.2
        | ⟨2, _⟩ => 0
      (∀ I, (Jp I).IsHermitian) ∧
      ymBFGMassSq Jp (1 / 2) (1 / 2) *ᵥ w0 = ((-1 / 2 : ℝ) : ℂ) • w0) := by
  have hBHerm : ∀ {N : ℕ} (J : Fin 3 → Matrix (Fin N) (Fin N) ℂ),
      (∀ I, (J I).IsHermitian) → (ymSpinOrbitBlock J).IsHermitian := by
    intro N J hJH
    show (ymSpinOrbitBlock J)ᴴ = ymSpinOrbitBlock J
    ext ⟨I, a⟩ ⟨K, b⟩
    simp only [ymSpinOrbitBlock, Matrix.conjTranspose_apply, Matrix.of_apply, Matrix.smul_apply,
      Matrix.sub_apply, smul_eq_mul]
    have hDiffH : (J K * J I - J I * J K)ᴴ = J I * J K - J K * J I := by
      rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
          (hJH I).eq, (hJH K).eq]
    have hpt := congr_fun (congr_fun hDiffH a) b
    simp only [Matrix.conjTranspose_apply, Matrix.sub_apply] at hpt
    rw [star_mul, show star (2 : ℂ) = 2 by simp, hpt, mul_comm]
  refine ⟨fun J hJ => hBHerm J hJ, ?_, ?_⟩
  · intro N J j r hj hr hJH hC01 hC12 hC20 hCas hJzBound
    have hMdistEq :
        ((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - ((2 * r : ℝ) : ℂ) • J 2 =
        ((r : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - J 2) ^ 2 + J 0 ^ 2 + J 1 ^ 2 := by
      have hSq : ((r : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - J 2) ^ 2 =
          ((r ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - ((2 * r : ℝ) : ℂ) • J 2 + J 2 ^ 2 := by
        simp only [sq, sub_mul, mul_sub, Matrix.smul_mul, Matrix.mul_smul,
            Matrix.one_mul, Matrix.mul_one, smul_smul]
        ext a b
        simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
        push_cast; ring
      rw [hSq]
      have hRearr :
          ((r ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - ((2 * r : ℝ) : ℂ) • J 2 +
            J 2 ^ 2 + J 0 ^ 2 + J 1 ^ 2 =
          ((r ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - ((2 * r : ℝ) : ℂ) • J 2 +
            (J 0 ^ 2 + J 1 ^ 2 + J 2 ^ 2) := by abel
      rw [hRearr, hCas]
      ext a b
      simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
      push_cast; ring
    let B : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ := ymSpinOrbitBlock J
    have hBH : B.IsHermitian := hBHerm J hJH
    let Jcol : Matrix (Fin 3 × Fin N) (Fin N) ℂ := Matrix.of fun p b => J p.1 p.2 b
    have hC10 : J 1 * J 0 - J 0 * J 1 = -(Complex.I • J 2) := by
      calc J 1 * J 0 - J 0 * J 1 = -(J 0 * J 1 - J 1 * J 0) := by abel
        _ = -(Complex.I • J 2) := by rw [hC01]
    have hC21 : J 2 * J 1 - J 1 * J 2 = -(Complex.I • J 0) := by
      calc J 2 * J 1 - J 1 * J 2 = -(J 1 * J 2 - J 2 * J 1) := by abel
        _ = -(Complex.I • J 0) := by rw [hC12]
    have hC02 : J 0 * J 2 - J 2 * J 0 = -(Complex.I • J 1) := by
      calc J 0 * J 2 - J 2 * J 0 = -(J 2 * J 0 - J 0 * J 2) := by abel
        _ = -(Complex.I • J 1) := by rw [hC20]
    have hSOS :
        ((4 * j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ) +
          (2 : ℂ) • B - B * B = (4 : ℂ) • (Jcol * Jcolᴴ) := by
      ext ⟨I, a⟩ ⟨K, b⟩
      have hBB_block : (B * B) (I, a) (K, b) =
          (∑ L : Fin 3,
            ((2 : ℂ) • (J I * J L - J L * J I)) * ((2 : ℂ) • (J L * J K - J K * J L))) a b := by
        simp only [Matrix.mul_apply, Fintype.sum_prod_type, B, ymSpinOrbitBlock, Matrix.of_apply,
          Matrix.sum_apply]
      have hJJ_block : (Jcol * Jcolᴴ) (I, a) (K, b) = (J I * J K) a b := by
        simp only [Matrix.mul_apply, Jcol, Matrix.conjTranspose_apply, Matrix.of_apply]
        refine Finset.sum_congr rfl fun c _ => ?_
        have hK := congr_fun (congr_fun (hJH K).eq c) b
        simp only [Matrix.conjTranspose_apply] at hK
        rw [hK]
      simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, hBB_block,
        hJJ_block, Matrix.one_apply, Prod.mk.injEq]
      have hEqMat :
          (if I = K then ((4 * j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) else 0) +
          (2 : ℂ) • ((2 : ℂ) • (J I * J K - J K * J I)) -
          (∑ L : Fin 3,
            ((2 : ℂ) • (J I * J L - J L * J I)) * ((2 : ℂ) • (J L * J K - J K * J L))) =
          (4 : ℂ) • (J I * J K) := by
        have hCas4 : ((4 * j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) =
            (4 : ℂ) • (J 0 * J 0 + J 1 * J 1 + J 2 * J 2) := by
          have h := hCas; simp only [sq] at h
          rw [h, smul_smul]; congr 1; push_cast; ring
        have h10 : J 1 * J 0 = J 0 * J 1 - Complex.I • J 2 := by rw [← hC01]; abel
        have h21 : J 2 * J 1 = J 1 * J 2 - Complex.I • J 0 := by rw [← hC12]; abel
        have h02 : J 0 * J 2 = J 2 * J 0 - Complex.I • J 1 := by rw [← hC20]; abel
        have h01 : J 0 * J 1 = J 1 * J 0 + Complex.I • J 2 := by rw [← hC01]; abel
        have h12 : J 1 * J 2 = J 2 * J 1 + Complex.I • J 0 := by rw [← hC12]; abel
        have h20 : J 2 * J 0 = J 0 * J 2 + Complex.I • J 1 := by rw [← hC20]; abel
        have hI2 : Complex.I * Complex.I = -1 := Complex.I_mul_I
        have hFin3 : ∀ t : Fin 3, t = 0 ∨ t = 1 ∨ t = 2 := fun t => by fin_cases t <;> simp
        rcases hFin3 I with rfl | rfl | rfl <;> rcases hFin3 K with rfl | rfl | rfl
        · simp only [Fin.sum_univ_three, ↓reduceIte, sub_self,
            hC01, hC10, hC02, hC20, Matrix.mul_zero, smul_zero, add_zero, zero_add,
            smul_neg, Matrix.neg_mul, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [hCas4]; ext x y
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
          linear_combination (4 * (J 1 * J 1) x y + 4 * (J 2 * J 2) x y) * hI2
        · simp only [Fin.sum_univ_three, Fin.reduceEq, ↓reduceIte, sub_self,
            hC01, hC02, hC21, Matrix.mul_zero, Matrix.zero_mul, smul_zero, add_zero, zero_add,
            smul_neg, Matrix.neg_mul, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [h10]; ext x y
          simp only [Matrix.sub_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
          linear_combination (-4 * (J 0 * J 1) x y + 4 * Complex.I * J 2 x y) * hI2
        · simp only [Fin.sum_univ_three, Fin.reduceEq, ↓reduceIte, sub_self,
            hC01, hC02, hC12, Matrix.mul_zero, Matrix.zero_mul, smul_zero, add_zero, zero_add,
            smul_neg, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [h20]; ext x y
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply,
            Matrix.zero_apply, smul_eq_mul]
          linear_combination (-4 * (J 0 * J 2) x y - 4 * Complex.I * J 1 x y) * hI2
        · simp only [Fin.sum_univ_three, Fin.reduceEq, ↓reduceIte, sub_self,
            hC10, hC12, hC20, Matrix.mul_zero, Matrix.zero_mul, smul_zero, zero_add,
            smul_neg, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [h01]; ext x y
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply,
            Matrix.zero_apply, smul_eq_mul]
          linear_combination (-4 * (J 1 * J 0) x y - 4 * Complex.I * J 2 x y) * hI2
        · simp only [Fin.sum_univ_three, ↓reduceIte, sub_self,
            hC10, hC01, hC12, hC21, Matrix.mul_zero, smul_zero, add_zero,
            smul_neg, Matrix.neg_mul, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [hCas4]; ext x y
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
          linear_combination (4 * (J 0 * J 0) x y + 4 * (J 2 * J 2) x y) * hI2
        · simp only [Fin.sum_univ_three, Fin.reduceEq, ↓reduceIte, sub_self,
            hC10, hC12, hC02, Matrix.mul_zero, Matrix.zero_mul, smul_zero, add_zero, zero_add,
            smul_neg, Matrix.neg_mul, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [h21]; ext x y
          simp only [Matrix.sub_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
          linear_combination (-4 * (J 1 * J 2) x y + 4 * Complex.I * J 0 x y) * hI2
        · simp only [Fin.sum_univ_three, Fin.reduceEq, ↓reduceIte, sub_self,
            hC20, hC21, hC10, Matrix.mul_zero, Matrix.zero_mul, smul_zero, add_zero, zero_add,
            smul_neg, Matrix.neg_mul, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [h02]; ext x y
          simp only [Matrix.sub_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
          linear_combination (-4 * (J 2 * J 0) x y + 4 * Complex.I * J 1 x y) * hI2
        · simp only [Fin.sum_univ_three, Fin.reduceEq, ↓reduceIte, sub_self,
            hC20, hC21, hC01, Matrix.mul_zero, Matrix.zero_mul, smul_zero, add_zero, zero_add,
            smul_neg, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [h12]; ext x y
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply,
            Matrix.zero_apply, smul_eq_mul]
          linear_combination (-4 * (J 2 * J 1) x y - 4 * Complex.I * J 0 x y) * hI2
        · simp only [Fin.sum_univ_three, ↓reduceIte, sub_self,
            hC20, hC02, hC21, hC12, Matrix.mul_zero, smul_zero, add_zero,
            smul_neg, Matrix.neg_mul, Matrix.mul_neg, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
          rw [hCas4]; ext x y
          simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.neg_apply, Matrix.smul_apply, smul_eq_mul]
          linear_combination (4 * (J 0 * J 0) x y + 4 * (J 1 * J 1) x y) * hI2
      have hpt := congr_fun (congr_fun hEqMat a) b
      simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] at hpt
      by_cases hIK : I = K
      · subst hIK
        simpa [B, ymSpinOrbitBlock, Matrix.one_apply] using hpt
      · simpa [B, ymSpinOrbitBlock, hIK] using hpt
    let UB : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ := (hBH.eigenvectorUnitary : Matrix _ _ ℂ)
    have hEigB : ∀ p : Fin 3 × Fin N, 0 ≤ hBH.eigenvalues p + 2 * j := by
      intro p
      let vp : Fin 3 × Fin N → ℂ := fun q => UB q p
      have hNorm1 : star vp ⬝ᵥ vp = 1 := by
        have h := congr_fun (congr_fun (herm_conj_mul_unitary hBH) p) p
        simpa [vp, UB, dotProduct, Matrix.mul_apply, Matrix.conjTranspose_apply] using h
      have hBv : B *ᵥ vp = (hBH.eigenvalues p : ℂ) • vp := by
        have hSpec := herm_spectral_eq hBH
        have hU2 := herm_conj_mul_unitary hBH
        have hCol : UBᴴ *ᵥ vp = Pi.single p 1 := by
          ext q
          have h := congr_fun (congr_fun hU2 q) p
          simpa [vp, UB, Matrix.mulVec, dotProduct, Matrix.mul_apply, Matrix.conjTranspose_apply,
            Matrix.one_apply, Pi.single_apply, eq_comm] using h
        conv_lhs => rw [hSpec]
        rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hCol]
        ext q
        simp [Matrix.mulVec, dotProduct, Matrix.diagonal_apply, Pi.single_apply, vp, UB, mul_comm]
      have hB2v : (B * B) *ᵥ vp = ((hBH.eigenvalues p) ^ 2 : ℂ) • vp := by
        rw [← Matrix.mulVec_mulVec, hBv, Matrix.mulVec_smul, hBv, smul_smul, sq]
      have hLhs :
          star vp ⬝ᵥ (((4 * j * (j + 1) : ℝ) : ℂ) •
            (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ) + (2 : ℂ) • B - B * B) *ᵥ vp =
          ((4 * j * (j + 1) + 2 * hBH.eigenvalues p - (hBH.eigenvalues p) ^ 2 : ℝ) : ℂ) := by
        rw [Matrix.sub_mulVec, Matrix.add_mulVec, Matrix.smul_mulVec, Matrix.smul_mulVec,
            Matrix.one_mulVec, hBv, hB2v, dotProduct_sub, dotProduct_add,
            dotProduct_smul, dotProduct_smul, dotProduct_smul, dotProduct_smul,
            hNorm1, smul_eq_mul, smul_eq_mul, smul_eq_mul, smul_eq_mul]
        push_cast; ring
      have hRhs :
          star vp ⬝ᵥ ((4 : ℂ) • (Jcol * Jcolᴴ)) *ᵥ vp =
          ((4 * ∑ a : Fin N, ‖(Jcolᴴ *ᵥ vp) a‖ ^ 2 : ℝ) : ℂ) := by
        rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, ← Matrix.mulVec_mulVec,
            Matrix.dotProduct_mulVec]
        have hVec : star vp ᵥ* Jcol = star (Jcolᴴ *ᵥ vp) := by
          ext a
          simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
        rw [hVec]
        simp only [dotProduct, Pi.star_apply, star_mul_self_eq_norm_sq, Complex.ofReal_mul,
          Complex.ofReal_sum]
        norm_num
      have hEqQuad := congr_arg (fun M => (star vp ⬝ᵥ M *ᵥ vp).re) hSOS
      rw [hLhs, hRhs, Complex.ofReal_re, Complex.ofReal_re] at hEqQuad
      have hPolyNN : 0 ≤ (2 * j + 2 - hBH.eigenvalues p) * (2 * j + hBH.eigenvalues p) := by
        have hRhsNN : 0 ≤ 4 * ∑ a : Fin N, ‖(Jcolᴴ *ᵥ vp) a‖ ^ 2 :=
          mul_nonneg (by norm_num) (Finset.sum_nonneg fun a _ => sq_nonneg _)
        linarith
      by_contra hlt
      push Not at hlt
      have hPos : 0 < 2 * j + 2 - hBH.eigenvalues p := by linarith
      have hNeg : (2 * j + 2 - hBH.eigenvalues p) * (2 * j + hBH.eigenvalues p) < 0 :=
        mul_neg_of_pos_of_neg hPos (by linarith)
      linarith
    have hBShiftPSD :
        (B + ((2 * j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ)).PosSemidef := by
      have hHerm : (B + ((2 * j : ℝ) : ℂ) • 1).IsHermitian := by
        show (B + ((2 * j : ℝ) : ℂ) • 1)ᴴ = _
        rw [Matrix.conjTranspose_add, hBH.eq, Matrix.conjTranspose_smul,
            Matrix.conjTranspose_one, Complex.star_def, Complex.conj_ofReal]
      rw [Matrix.posSemidef_iff_dotProduct_mulVec]
      refine ⟨hHerm, fun x => ?_⟩
      have hEqMat : B + ((2 * j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ) =
          UB * diagonal (fun p => ((hBH.eigenvalues p + 2 * j : ℝ) : ℂ)) * UBᴴ := by
        have h1 : ((2 * j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ) =
            UB * diagonal (fun _ => ((2 * j : ℝ) : ℂ)) * UBᴴ := by
          have hD : diagonal (fun _ : Fin 3 × Fin N => ((2 * j : ℝ) : ℂ)) =
              ((2 * j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ) := by
            ext p q; by_cases h : p = q <;> simp [h]
          rw [hD, Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul, herm_unitary_mul_conj hBH]
        conv_lhs => rw [herm_spectral_eq hBH]
        rw [h1, ← add_mul, ← mul_add]
        congr 2; ext p q
        by_cases h : p = q
        · subst h; simp [Complex.ofReal_add]
        · simp [h]
      rw [hEqMat, quadForm_unitary_diag]
      refine Complex.le_def.mpr ⟨?_, by rw [Complex.zero_im, Complex.ofReal_im]⟩
      rw [Complex.zero_re, Complex.ofReal_re]
      exact Finset.sum_nonneg fun p _ => mul_nonneg (hEigB p) (sq_nonneg _)
    have hDistPSD :
        ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ
          (((2 * r : ℝ) : ℂ) • (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2))).PosSemidef := by
      have hHerm : ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ
          (((2 * r : ℝ) : ℂ) • (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2))).IsHermitian := by
        show ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ
          (((2 * r : ℝ) : ℂ) • (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2)))ᴴ = _
        have hKronH : ∀ (A : Matrix (Fin 3) (Fin 3) ℂ) (C : Matrix (Fin N) (Fin N) ℂ),
            (A ⊗ₖ C)ᴴ = Aᴴ ⊗ₖ Cᴴ := by
          intro A C; ext ⟨i1, i2⟩ ⟨j1, j2⟩
          simp [Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply, star_mul']
        rw [hKronH, Matrix.conjTranspose_one, Matrix.conjTranspose_smul, Matrix.conjTranspose_sub,
            Matrix.conjTranspose_smul, Matrix.conjTranspose_one, (hJH 2).eq]
        simp
      rw [Matrix.posSemidef_iff_dotProduct_mulVec]
      refine ⟨hHerm, fun x => ?_⟩
      have hQuad :
          star x ⬝ᵥ ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ
            (((2 * r : ℝ) : ℂ) • (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2))) *ᵥ x =
          ((2 * r : ℝ) : ℂ) * ∑ I : Fin 3,
            (star (fun a => x (I, a)) ⬝ᵥ
              (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2) *ᵥ (fun a => x (I, a))) := by
        simp only [dotProduct, Matrix.mulVec, Fintype.sum_prod_type, Matrix.kroneckerMap_apply,
          Matrix.one_apply, Matrix.smul_apply, smul_eq_mul, Pi.star_apply]
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun I _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => ?_
        have hCol :
            (∑ K : Fin 3, ∑ b : Fin N,
              (if I = K then (1 : ℂ) else 0) *
                (((2 * r : ℝ) : ℂ) * (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - J 2) a b)) *
                x (K, b)) =
            ((2 * r : ℝ) : ℂ) *
              ∑ b : Fin N, (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) - J 2) a b) * x (I, b) := by
          rw [Finset.sum_eq_single I]
          · simp only [↓reduceIte, one_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun b _ => by ring
          · intro K _ hKI
            refine Finset.sum_eq_zero fun b _ => by simp [Ne.symm hKI]
          · intro hI; exact absurd (Finset.mem_univ I) hI
        rw [hCol]; ring
      rw [hQuad]
      have hTermNN : ∀ I : Fin 3,
          0 ≤ star (fun a => x (I, a)) ⬝ᵥ
            (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2) *ᵥ (fun a => x (I, a)) :=
        fun I => (Matrix.posSemidef_iff_dotProduct_mulVec.mp hJzBound).2 (fun a => x (I, a))
      have hSumNN : 0 ≤ ∑ I : Fin 3,
          star (fun a => x (I, a)) ⬝ᵥ
            (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2) *ᵥ (fun a => x (I, a)) :=
        Finset.sum_nonneg fun I _ => hTermNN I
      have h2rNN : (0 : ℂ) ≤ ((2 * r : ℝ) : ℂ) :=
        Complex.le_def.mpr ⟨by simp; linarith, by simp⟩
      exact mul_nonneg h2rNN hSumNN
    have hDecomp :
        ymBFGMassSq J j r -
          ((((r - j) ^ 2 - j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ)) =
        ((1 : Matrix (Fin 3) (Fin 3) ℂ) ⊗ₖ
          (((2 * r : ℝ) : ℂ) • (((j : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ)) - J 2))) +
        (B + ((2 * j : ℝ) : ℂ) • (1 : Matrix (Fin 3 × Fin N) (Fin 3 × Fin N) ℂ)) := by
      ext ⟨I, a⟩ ⟨K, b⟩
      simp only [ymBFGMassSq, B, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply,
        Matrix.kroneckerMap_apply, Matrix.one_apply, Prod.mk.injEq, smul_eq_mul]
      by_cases hIK : I = K
      · subst hIK
        by_cases hab : a = b
        · subst hab; simp; ring
        · simp [hab]
      · simp [hIK]
    refine ⟨hMdistEq, ?_, ?_⟩
    · rw [hDecomp]
      exact hDistPSD.add hBShiftPSD
    · intro v hJ2v hJpv w
      have hW0 : (fun a => w (0, a)) = v := rfl
      have hW1 : (fun a => w (1, a)) = Complex.I • v := by ext a; rfl
      have hW2 : (fun a => w (2, a)) = 0 := rfl
      constructor
      · rw [hW0, hW1, hW2, Matrix.mulVec_zero, add_zero, Matrix.mulVec_smul]
        have hEq : J 0 *ᵥ v + Complex.I • (J 1 *ᵥ v) = (J 0 + Complex.I • J 1) *ᵥ v := by
          rw [Matrix.add_mulVec, Matrix.smul_mulVec]
        rw [hEq, hJpv]
      · ext ⟨I, a⟩
        have hMdistV :
            ((((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) -
              ((2 * r : ℝ) : ℂ) • J 2) *ᵥ v) = (((r - j) ^ 2 + j : ℝ) : ℂ) • v := by
          rw [Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec, hJ2v,
              smul_smul]
          ext b; simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]; push_cast; ring
        have hBlock : (ymBFGMassSq J j r *ᵥ w) (I, a) =
            ((((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) -
              ((2 * r : ℝ) : ℂ) • J 2) *ᵥ (fun b => w (I, b))) a +
            (∑ K : Fin 3, ((2 : ℂ) • (J I * J K - J K * J I)) *ᵥ (fun b => w (K, b))) a := by
          rw [ymBFGMassSq, Matrix.add_mulVec, Pi.add_apply]
          congr 1
          · simp only [Matrix.mulVec, dotProduct, Fintype.sum_prod_type, Matrix.kroneckerMap_apply,
              Matrix.one_apply]
            rw [Finset.sum_eq_single I]
            · simp
            · intro K _ hKI
              refine Finset.sum_eq_zero fun b _ => by simp [Ne.symm hKI]
            · intro hI; exact absurd (Finset.mem_univ I) hI
          · simp only [ymSpinOrbitBlock, Matrix.mulVec, dotProduct, Fintype.sum_prod_type,
              Matrix.of_apply, Finset.sum_apply]
        rw [hBlock]
        fin_cases I
        · change ((((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) -
              ((2 * r : ℝ) : ℂ) • J 2) *ᵥ (fun b => w (0, b))) a +
            (∑ K : Fin 3, ((2 : ℂ) • (J 0 * J K - J K * J 0)) *ᵥ (fun b => w (K, b))) a =
            (((r - j) ^ 2 - j : ℝ) : ℂ) * w (0, a)
          simp only [Fin.sum_univ_three, Fin.isValue, sub_self, hC01, hC02, hW0, hW1, hW2, hMdistV,
            Matrix.mulVec_zero, Matrix.zero_mulVec, smul_zero, zero_add,
            Matrix.smul_mulVec, Matrix.mulVec_smul, smul_smul, hJ2v,
            Pi.add_apply, Pi.smul_apply, smul_eq_mul]
          dsimp [w]
          push_cast
          linear_combination (2 * (j : ℂ) * v a) * Complex.I_mul_I
        · change ((((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) -
              ((2 * r : ℝ) : ℂ) • J 2) *ᵥ (fun b => w (1, b))) a +
            (∑ K : Fin 3, ((2 : ℂ) • (J 1 * J K - J K * J 1)) *ᵥ (fun b => w (K, b))) a =
            (((r - j) ^ 2 - j : ℝ) : ℂ) * w (1, a)
          simp only [Fin.sum_univ_three, Fin.isValue, sub_self, hC10, hC12, hW0, hW1, hW2,
            Matrix.mulVec_zero, Matrix.zero_mulVec, smul_zero, add_zero,
            Matrix.mulVec_smul, hMdistV, smul_neg, Matrix.neg_mulVec, Matrix.smul_mulVec,
            smul_smul, hJ2v, Pi.add_apply, Pi.neg_apply, Pi.smul_apply, smul_eq_mul]
          dsimp [w]
          push_cast; ring
        · change ((((r ^ 2 + j * (j + 1) : ℝ) : ℂ) • (1 : Matrix (Fin N) (Fin N) ℂ) -
              ((2 * r : ℝ) : ℂ) • J 2) *ᵥ (fun b => w (2, b))) a +
            (∑ K : Fin 3, ((2 : ℂ) • (J 2 * J K - J K * J 2)) *ᵥ (fun b => w (K, b))) a =
            (((r - j) ^ 2 - j : ℝ) : ℂ) * w (2, a)
          simp only [Fin.sum_univ_three, Fin.isValue, sub_self, hC20, hC21, hW0, hW1, hW2,
            Matrix.mulVec_zero, smul_zero, add_zero,
            Matrix.mulVec_smul, smul_neg, Matrix.neg_mulVec, Matrix.smul_mulVec, smul_smul,
            Pi.add_apply, Pi.neg_apply, Pi.smul_apply, Pi.zero_apply, smul_eq_mul, zero_add]
          have hJpv_a : (J 0 *ᵥ v) a + Complex.I * (J 1 *ᵥ v) a = 0 := by
            have := congr_fun hJpv a
            simpa [Matrix.add_mulVec, Matrix.smul_mulVec] using this
          dsimp [w]
          linear_combination (2 : ℂ) * hJpv_a - (2 * (J 0 *ᵥ v) a) * Complex.I_mul_I
  · intro Jp w0
    constructor
    · intro I
      fin_cases I <;>
      · ext a b; fin_cases a <;> fin_cases b <;>
          simp [Jp, Matrix.conjTranspose_apply]
    · ext ⟨I, a⟩
      fin_cases I <;> fin_cases a
      · simp [ymBFGMassSq, ymSpinOrbitBlock, Jp, w0, Matrix.mulVec, dotProduct,
          Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_two,
          Matrix.kroneckerMap_apply, Matrix.mul_apply]
        linear_combination (1 : ℂ) * Complex.I_mul_I
      · simp [ymBFGMassSq, ymSpinOrbitBlock, Jp, w0, Matrix.mulVec, dotProduct,
          Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_two,
          Matrix.kroneckerMap_apply, Matrix.mul_apply]
      · simp [ymBFGMassSq, ymSpinOrbitBlock, Jp, w0, Matrix.mulVec, dotProduct,
          Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_two,
          Matrix.kroneckerMap_apply, Matrix.mul_apply]; ring
      · simp [ymBFGMassSq, ymSpinOrbitBlock, Jp, w0, Matrix.mulVec, dotProduct,
          Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_two,
          Matrix.kroneckerMap_apply, Matrix.mul_apply]
      · simp [ymBFGMassSq, ymSpinOrbitBlock, Jp, w0, Matrix.mulVec, dotProduct,
          Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_two,
          Matrix.kroneckerMap_apply, Matrix.mul_apply]
      · simp [ymBFGMassSq, ymSpinOrbitBlock, Jp, w0, Matrix.mulVec, dotProduct,
          Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_two,
          Matrix.kroneckerMap_apply, Matrix.mul_apply]
        linear_combination (-1 : ℂ) * Complex.I_mul_I

end OSTQD_P12.EvaporationEndpointCensorship
