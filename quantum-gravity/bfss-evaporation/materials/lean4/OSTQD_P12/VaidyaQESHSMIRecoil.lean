import Mathlib.Analysis.Asymptotics.AsymptoticEquivalent
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Topology.MetricSpace.Cauchy
import Mathlib.Tactic

/-!
# OSTQD_P12.VaidyaQESHSMIRecoil

Machine-checked algebraic and analytic cores for 4D dynamic Vaidya QES geometry,
first-order HSMI cancellation, irreducible quadratic clock recoil, and
evaporating Kruskal second-order curvature shifts.
-/

namespace OSTQD_P12.VaidyaQESHSMIRecoil

open scoped BigOperators Matrix ComplexConjugate ComplexOrder
open Complex Matrix Filter Topology Asymptotics

-- Section 1: QES-Adapted O(ε) HSMI Cancellation and Irreducible
--                        O(ε²) Clock-Recoil Defect & Non-Vacuity Witness
-- ============================================================================

/-- Associative-algebra commutator `[x, y] = x * y - y * x`. -/
def algComm {A : Type*} [Ring A] (x y : A) : A :=
  x * y - y * x

/-- Order-1 HSMI defect operator `[D, Vu] + [V0, D - u • P] - i • (Vu - V0)`. -/
def hsmiDef1 {A : Type*} [Ring A] [Algebra ℂ A] (D P : A) (u : ℂ) (V0 Vu : A) : A :=
  algComm D Vu + algComm V0 (D - u • P) - Complex.I • (Vu - V0)

/-- Order-2 HSMI defect operator `[D, Wu] + [W0, D - u • P] - i • (Wu - W0) + [V0, Vu]`. -/
def hsmiDef2 {A : Type*} [Ring A] [Algebra ℂ A] (D P : A) (u : ℂ) (V0 Vu W0 Wu : A) : A :=
  algComm D Wu + algComm W0 (D - u • P) - Complex.I • (Wu - W0) + algComm V0 Vu

private lemma algComm_self {A : Type*} [Ring A] (x : A) : algComm x x = 0 :=
  sub_self (x * x)

private lemma algComm_flip {A : Type*} [Ring A] (x y : A) : algComm y x = -algComm x y := by
  simp only [algComm]; abel

private lemma algComm_add_left {A : Type*} [Ring A] (x y z : A) :
    algComm (x + y) z = algComm x z + algComm y z := by
  simp only [algComm, add_mul, mul_add]; abel

private lemma algComm_add_right {A : Type*} [Ring A] (x y z : A) :
    algComm x (y + z) = algComm x y + algComm x z := by
  simp only [algComm, add_mul, mul_add]; abel

private lemma algComm_sub_right {A : Type*} [Ring A] (x y z : A) :
    algComm x (y - z) = algComm x y - algComm x z := by
  simp only [algComm, sub_mul, mul_sub]; abel

private lemma algComm_smul_left {A : Type*} [Ring A] [Algebra ℂ A] (c : ℂ) (x y : A) :
    algComm (c • x) y = c • algComm x y := by
  simp only [algComm, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, smul_sub]

private lemma algComm_smul_right {A : Type*} [Ring A] [Algebra ℂ A] (c : ℂ) (x y : A) :
    algComm x (c • y) = c • algComm x y := by
  simp only [algComm, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, smul_sub]

private lemma algComm_leibniz_right {A : Type*} [Ring A] (x y z : A) :
    algComm x (y * z) = algComm x y * z + y * algComm x z := by
  simp only [algComm, sub_mul, mul_sub, mul_assoc]; abel

private lemma algComm_leibniz_left {A : Type*} [Ring A] (x y z : A) :
    algComm (x * y) z = x * algComm y z + algComm x z * y := by
  simp only [algComm, sub_mul, mul_sub, mul_assoc]; abel

private lemma algComm_eq_zero_of_comm {A : Type*} [Ring A] {x y : A} (h : x * y = y * x) :
    algComm x y = 0 := by
  simp [algComm, h]

theorem qes_first_order_hsmi_cancellation_and_quadratic_recoil
    {A : Type*} [Ring A] [Algebra ℂ A]
    (P D C X pX : A) (u gX lp : ℂ)
    (hDP : algComm D P = Complex.I • P)
    (hDC : algComm D C = (-Complex.I) • C)
    (hPC : algComm P C = (-(2 : ℂ) * Complex.I) • D)
    (hXp : algComm X pX = Complex.I • (1 : A))
    (hPX : P * X = X * P) (hDX : D * X = X * D) (hCX : C * X = X * C)
    (hPp : P * pX = pX * P) (hDp : D * pX = pX * D) (hCp : C * pX = pX * C) :
    let V0 := gX • (C * X) + lp • pX
    let Vu_fixed := gX • (C * X - (u ^ 2) • (P * X)) + lp • pX
    let Vu_qes := gX • (C * X - (2 * u) • (D * X)) + lp • pX
    let Wu_mob := (-(u * gX ^ 2)) • (C * (X * X))
    let W0_dress := (gX * lp) • C
    hsmiDef1 D P u V0 Vu_fixed = (-(2 * u * gX) * Complex.I) • (D * X) ∧
    hsmiDef1 D P u V0 Vu_qes = 0 ∧
    hsmiDef2 D P u V0 Vu_qes 0 Wu_mob = ((2 * u * gX * lp) * Complex.I) • D ∧
    hsmiDef2 D P u V0 Vu_qes W0_dress (Wu_mob + W0_dress) = 0 := by
  intro V0 Vu_fixed Vu_qes Wu_mob W0_dress
  have hCD : algComm C D = Complex.I • C := by
    rw [algComm_flip, hDC, neg_smul, neg_neg]
  have hCP : algComm C P = ((2 : ℂ) * Complex.I) • D := by
    rw [algComm_flip, hPC, ← neg_smul]
    congr 1; ring
  have hpX_X : algComm pX X = (-Complex.I) • (1 : A) := by
    rw [algComm_flip, hXp, neg_smul]
  have hDX_0 : algComm D X = 0 := algComm_eq_zero_of_comm hDX
  have hDp_0 : algComm D pX = 0 := algComm_eq_zero_of_comm hDp
  have hCX_0 : algComm C X = 0 := algComm_eq_zero_of_comm hCX
  have hCp_0 : algComm C pX = 0 := algComm_eq_zero_of_comm hCp
  have hpD_0 : algComm pX D = 0 := algComm_eq_zero_of_comm hDp.symm
  have hpP_0 : algComm pX P = 0 := algComm_eq_zero_of_comm hPp.symm
  have hpC_0 : algComm pX C = 0 := algComm_eq_zero_of_comm hCp.symm
  have hXD_0 : algComm X D = 0 := algComm_eq_zero_of_comm hDX.symm
  have hXP_0 : algComm X P = 0 := algComm_eq_zero_of_comm hPX.symm
  have hD_CX : algComm D (C * X) = (-Complex.I) • (C * X) := by
    rw [algComm_leibniz_right, hDC, hDX_0, mul_zero, add_zero, Algebra.smul_mul_assoc]
  have hD_PX : algComm D (P * X) = Complex.I • (P * X) := by
    rw [algComm_leibniz_right, hDP, hDX_0, mul_zero, add_zero, Algebra.smul_mul_assoc]
  have hD_DX : algComm D (D * X) = 0 := by
    rw [algComm_leibniz_right, algComm_self, hDX_0, zero_mul, mul_zero, add_zero]
  have hCX_D : algComm (C * X) D = Complex.I • (C * X) := by
    rw [algComm_leibniz_left, hXD_0, hCD, mul_zero, zero_add, Algebra.smul_mul_assoc]
  have hCX_P : algComm (C * X) P = ((2 : ℂ) * Complex.I) • (D * X) := by
    rw [algComm_leibniz_left, hXP_0, hCP, mul_zero, zero_add, Algebra.smul_mul_assoc]
  have hD_CXX : algComm D (C * (X * X)) = (-Complex.I) • (C * (X * X)) := by
    rw [algComm_leibniz_right, hDC, algComm_leibniz_right, hDX_0, zero_mul, mul_zero,
      add_zero, mul_zero, add_zero, Algebra.smul_mul_assoc]
  have hCX_DX : algComm (C * X) (D * X) = Complex.I • (C * (X * X)) := by
    rw [algComm_leibniz_right, hCX_D, algComm_leibniz_left, algComm_self, hCX_0,
      mul_zero, zero_mul, add_zero, mul_zero, add_zero, Algebra.smul_mul_assoc, mul_assoc]
  have hCX_p : algComm (C * X) pX = Complex.I • C := by
    rw [algComm_leibniz_left, hXp, hCp_0, zero_mul, add_zero, Algebra.mul_smul_comm, mul_one]
  have hp_CX : algComm pX (C * X) = (-Complex.I) • C := by
    rw [algComm_leibniz_right, hpC_0, hpX_X, zero_mul, zero_add, Algebra.mul_smul_comm, mul_one]
  have hp_DX : algComm pX (D * X) = (-Complex.I) • D := by
    rw [algComm_leibniz_right, hpD_0, hpX_X, zero_mul, zero_add, Algebra.mul_smul_comm, mul_one]
  have hDef2_fixed : hsmiDef2 D P u V0 Vu_qes 0 Wu_mob = ((2 * u * gX * lp) * Complex.I) • D := by
    dsimp only [hsmiDef2, V0, Vu_qes, Wu_mob]
    have h0comm : algComm (0 : A) (D - u • P) = 0 := by simp [algComm]
    rw [h0comm, add_zero, sub_zero, algComm_smul_right, hD_CXX]
    rw [algComm_add_left, algComm_add_right, algComm_add_right]
    rw [algComm_smul_left, algComm_smul_right, algComm_sub_right, algComm_self,
      algComm_smul_right, hCX_DX]
    rw [algComm_smul_left, algComm_smul_right, hCX_p]
    rw [algComm_smul_left, algComm_smul_right, algComm_sub_right, hp_CX,
      algComm_smul_right, hp_DX]
    rw [algComm_smul_left, algComm_smul_right, algComm_self]
    simp only [smul_zero, zero_sub, add_zero, smul_neg, smul_sub, smul_smul]
    module
  refine ⟨?_, ?_, hDef2_fixed, ?_⟩
  · dsimp only [hsmiDef1, V0, Vu_fixed]
    rw [algComm_add_right, algComm_smul_right, algComm_sub_right, hD_CX,
      algComm_smul_right, hD_PX, algComm_smul_right, hDp_0]
    rw [algComm_add_left, algComm_smul_left, algComm_sub_right, hCX_D,
      algComm_smul_right, hCX_P, algComm_smul_left, algComm_sub_right, hpD_0,
      algComm_smul_right, hpP_0]
    simp only [smul_zero, sub_zero, add_zero, smul_sub, smul_add, smul_smul]
    module
  · dsimp only [hsmiDef1, V0, Vu_qes]
    rw [algComm_add_right, algComm_smul_right, algComm_sub_right, hD_CX,
      algComm_smul_right, hD_DX, algComm_smul_right, hDp_0]
    rw [algComm_add_left, algComm_smul_left, algComm_sub_right, hCX_D,
      algComm_smul_right, hCX_P, algComm_smul_left, algComm_sub_right, hpD_0,
      algComm_smul_right, hpP_0]
    simp only [smul_zero, sub_zero, add_zero, smul_sub, smul_add, smul_smul]
    module
  · have hsplit :
        hsmiDef2 D P u V0 Vu_qes W0_dress (Wu_mob + W0_dress) =
          hsmiDef2 D P u V0 Vu_qes 0 Wu_mob +
            (algComm D W0_dress + algComm W0_dress (D - u • P)) := by
      dsimp only [hsmiDef2]
      have h0comm : algComm (0 : A) (D - u • P) = 0 := by simp [algComm]
      rw [h0comm, add_zero, sub_zero, algComm_add_right, add_sub_cancel_right]
      abel
    rw [hsplit, hDef2_fixed]
    dsimp only [W0_dress]
    rw [algComm_smul_right, hDC, algComm_smul_left, algComm_sub_right, hCD,
      algComm_smul_right, hCP]
    simp only [smul_sub, smul_smul]
    module

private def witP : Module.End ℂ (ℕ → ℕ → ℂ) where
  toFun f m n := -Complex.I * ((m + 1 : ℕ) : ℂ) * f (m + 1) n
  map_add' f g := by funext m n; simp [mul_add]
  map_smul' c f := by funext m n; simp; ring

private def witD : Module.End ℂ (ℕ → ℕ → ℂ) where
  toFun f m n := -Complex.I * (m : ℂ) * f m n
  map_add' f g := by funext m n; simp [mul_add]
  map_smul' c f := by funext m n; simp; ring

private def witC : Module.End ℂ (ℕ → ℕ → ℂ) where
  toFun f m n := match m with | 0 => 0 | k + 1 => -Complex.I * (k : ℂ) * f k n
  map_add' f g := by funext m n; cases m <;> simp [mul_add]
  map_smul' c f := by funext m n; cases m <;> simp; ring

private def witX : Module.End ℂ (ℕ → ℕ → ℂ) where
  toFun f m n := match n with | 0 => 0 | k + 1 => f m k
  map_add' f g := by funext m n; cases n <;> simp
  map_smul' c f := by funext m n; cases n <;> simp

private def witpX : Module.End ℂ (ℕ → ℕ → ℂ) where
  toFun f m n := -Complex.I * ((n + 1 : ℕ) : ℂ) * f m (n + 1)
  map_add' f g := by funext m n; simp [mul_add]
  map_smul' c f := by funext m n; simp; ring

theorem hsmi_recoil_kms_slope_obstruction_and_nonvacuity :
    (∀ {A : Type*} [Ring A] [Algebra ℂ A] (P D C : A),
      algComm D P = Complex.I • P →
      algComm D C = (-Complex.I) • C →
      (∀ x y z : ℂ, x • P + y • D + z • C = 0 → x = 0 ∧ y = 0 ∧ z = 0) →
      ∀ a b c r : ℂ,
        let W := a • P + b • D + c • C
        algComm D W - Complex.I • W = (-r * Complex.I) • D →
        b = r ∧ c = 0) ∧
    (∃ (P D C X pX : Module.End ℂ (ℕ → ℕ → ℂ)),
      algComm D P = Complex.I • P ∧
      algComm D C = (-Complex.I) • C ∧
      algComm P C = (-(2 : ℂ) * Complex.I) • D ∧
      algComm X pX = Complex.I • (1 : Module.End ℂ (ℕ → ℕ → ℂ)) ∧
      P * X = X * P ∧ D * X = X * D ∧ C * X = X * C ∧
      P * pX = pX * P ∧ D * pX = pX * D ∧ C * pX = pX * C ∧
      D ≠ 0 ∧
      ∀ x y z : ℂ, x • P + y • D + z • C = 0 → x = 0 ∧ y = 0 ∧ z = 0) := by
  refine ⟨?_, ?_⟩
  · intro A _ _ P D C hDP hDC hLinIndep a b c r W hCancel
    have h1 : algComm D W - Complex.I • W =
        (0 : ℂ) • P + (-b * Complex.I) • D + (-2 * c * Complex.I) • C := by
      dsimp only [W]
      rw [algComm_add_right, algComm_add_right, algComm_smul_right, algComm_smul_right,
        algComm_smul_right, hDP, algComm_self, hDC]
      simp only [smul_zero, smul_add, smul_smul]
      module
    rw [h1] at hCancel
    have hZero : (0 : ℂ) • P + ((r - b) * Complex.I) • D + (-2 * c * Complex.I) • C = 0 := by
      have hsub := sub_eq_zero.mpr hCancel
      have heq : (0 : ℂ) • P + (-b * Complex.I) • D + (-2 * c * Complex.I) • C - (-r * Complex.I) • D =
          (0 : ℂ) • P + ((r - b) * Complex.I) • D + (-2 * c * Complex.I) • C := by
        module
      rwa [heq] at hsub
    rcases hLinIndep _ _ _ hZero with ⟨_, hy, hz⟩
    have hrb : r - b = 0 := (mul_eq_zero.mp hy).resolve_right Complex.I_ne_zero
    have h2c : -2 * c = 0 := (mul_eq_zero.mp hz).resolve_right Complex.I_ne_zero
    constructor
    · exact (sub_eq_zero.mp hrb).symm
    · exact (mul_eq_zero.mp h2c).resolve_left (by norm_num)
  · refine ⟨witP, witD, witC, witX, witpX, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · ext f m n
      simp only [algComm, LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply,
        smul_eq_mul, Pi.sub_apply, Pi.smul_apply, witD, witP, LinearMap.coe_mk, AddHom.coe_mk]
      push_cast
      ring
    · ext f m n
      simp only [algComm, LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply,
        smul_eq_mul, Pi.sub_apply, Pi.smul_apply, witD, witC, LinearMap.coe_mk, AddHom.coe_mk]
      cases m with
      | zero => simp
      | succ k =>
        push_cast
        ring
    · ext f m n
      simp only [algComm, LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply,
        smul_eq_mul, Pi.sub_apply, Pi.smul_apply, witP, witC, witD, LinearMap.coe_mk, AddHom.coe_mk]
      cases m with
      | zero => simp
      | succ k =>
        push_cast
        ring
    · ext f m n
      simp only [algComm, LinearMap.sub_apply, mul_apply_eq_comp, LinearMap.smul_apply,
        one_apply_eq_self, smul_eq_mul, Pi.sub_apply, Pi.smul_apply, witX, witpX,
        LinearMap.coe_mk, AddHom.coe_mk]
      cases n with
      | zero => simp
      | succ k =>
        push_cast
        ring
    · ext f m n; cases n <;> simp [witP, witX]
    · ext f m n; cases n <;> simp [witD, witX]
    · ext f m n; cases m <;> cases n <;> simp [witC, witX]
    · ext f m n; simp [witP, witpX]; ring
    · ext f m n; simp [witD, witpX]; ring
    · ext f m n; cases m <;> simp [witC, witpX]; ring
    · intro hD0
      let f0 : ℕ → ℕ → ℂ := fun m n => if m = 1 ∧ n = 0 then 1 else 0
      have h10 := congrArg (fun T : Module.End ℂ (ℕ → ℕ → ℂ) => T f0 1 0) hD0
      simp [witD, f0] at h10
    · intro x y z hlin
      let f0 : ℕ → ℕ → ℂ := fun m n => if m = 1 ∧ n = 0 then 1 else 0
      have h00 := congrArg (fun T : Module.End ℂ (ℕ → ℕ → ℂ) => T f0 0 0) hlin
      have h10 := congrArg (fun T : Module.End ℂ (ℕ → ℕ → ℂ) => T f0 1 0) hlin
      have h20 := congrArg (fun T : Module.End ℂ (ℕ → ℕ → ℂ) => T f0 2 0) hlin
      simp [witP, witD, witC, f0] at h00 h10 h20
      exact ⟨h00, h10, h20⟩

-- ============================================================================

/-! ============================================================================
    4D VAIDYA SPIN-BUNDLE OPERATORS AND ASYMPTOTIC QES SADDLE
    ============================================================================ -/

/-- Horizon-shift / MOTS stability operator `(-Δ_{S²} + 1)` eigenvalue `ℓ(ℓ+1) + 1`
    for spherical harmonics on the two-sphere. -/
def horizonShiftEig (ℓ : ℕ) : ℝ :=
  (ℓ : ℝ) * ((ℓ : ℝ) + 1) + 1

/-- Spin-weight-2 Raychaudhuri shear-squared operator `ethbar² eth² = (-Δ_{S²})(-Δ_{S²} - 2)`
    eigenvalue `ℓ(ℓ+1)(ℓ(ℓ+1) - 2)` on the two-sphere. -/
def shearSquaredEig (ℓ : ℕ) : ℝ :=
  (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) * ((ℓ : ℝ) + 1) - 2)

/-- Effective 2D greybody-matched dynamic Vaidya QES generalized entropy
    (asymptotic collector limit `v_R - v ≫ 1`):
    `S_gen(U, v) = S_0 + (β_rad - 1)(c_eff/48) v - (2π/G_N) U e^(v/2) + (c_eff/6) ln(U - U_R)`. -/
noncomputable def vaidyaQESEntropy (S_0 c_eff G_N β_rad U_R U v : ℝ) : ℝ :=
  S_0 + (β_rad - 1) * (c_eff / 48) * v - (2 * Real.pi / G_N) * U * Real.exp (v / 2) +
    (c_eff / 6) * Real.log (U - U_R)

private lemma vaidya_qes_saddle_core (S_0 c_eff G_N β_rad U_R U_I v_I : ℝ)
    (hc : 0 < c_eff) (hG : 0 < G_N) (hUR : U_R < 0) (hβ1 : 1 < β_rad) (hβ5 : β_rad < 5)
    (hUI : U_I = (-U_R) * (β_rad - 1) / (5 - β_rad))
    (hvI : v_I = 2 * Real.log (c_eff * G_N / (12 * Real.pi * (U_I - U_R)))) :
    0 < U_I ∧
    U_I / (-U_R) = (β_rad - 1) / (5 - β_rad) ∧
    ∃ S_U S_v : ℝ → ℝ → ℝ,
      (∀ U v : ℝ, U_R < U →
        HasDerivAt (fun u => vaidyaQESEntropy S_0 c_eff G_N β_rad U_R u v) (S_U U v) U) ∧
      (∀ U v : ℝ,
        HasDerivAt (fun w => vaidyaQESEntropy S_0 c_eff G_N β_rad U_R U w) (S_v U v) v) ∧
      S_U U_I v_I = 0 ∧
      S_v U_I v_I = 0 ∧
      ∃ H_UU H_Uv H_vv : ℝ,
        HasDerivAt (fun u => S_U u v_I) H_UU U_I ∧
        HasDerivAt (fun w => S_U U_I w) H_Uv v_I ∧
        HasDerivAt (fun u => S_v u v_I) H_Uv U_I ∧
        HasDerivAt (fun w => S_v U_I w) H_vv v_I ∧
        H_UU * H_vv - H_Uv ^ 2 = ((β_rad - 5) / 4) * H_Uv ^ 2 ∧
        H_UU * H_vv - H_Uv ^ 2 < 0 := by
  have hURne : U_R ≠ 0 := ne_of_lt hUR
  have hURpos : 0 < -U_R := neg_pos.mpr hUR
  have h5β : 0 < 5 - β_rad := sub_pos.mpr hβ5
  have hβ1pos : 0 < β_rad - 1 := sub_pos.mpr hβ1
  have hUI_pos : 0 < U_I := by rw [hUI]; positivity
  have hdiff_eq : U_I - U_R = 4 * (-U_R) / (5 - β_rad) := by
    rw [hUI]; field_simp [ne_of_gt h5β]; ring
  have hdiff_pos : 0 < U_I - U_R := by rw [hdiff_eq]; positivity
  have hpi : 0 < Real.pi := Real.pi_pos
  have harg_pos : 0 < c_eff * G_N / (12 * Real.pi * (U_I - U_R)) := by positivity
  have hexp_vI : Real.exp (v_I / 2) = c_eff * G_N / (12 * Real.pi * (U_I - U_R)) := by
    rw [hvI, mul_div_cancel_left₀ _ (by norm_num : (2 : ℝ) ≠ 0), Real.exp_log harg_pos]
  have hUI_exp : U_I * Real.exp (v_I / 2) = (β_rad - 1) * c_eff * G_N / (48 * Real.pi) := by
    rw [hexp_vI, hdiff_eq, hUI]
    field_simp [ne_of_gt h5β, hURne, ne_of_gt hpi]
    ring
  let S_U : ℝ → ℝ → ℝ := fun U v =>
    -(2 * Real.pi / G_N * Real.exp (v / 2)) + (c_eff / 6) * (U - U_R)⁻¹
  let S_v : ℝ → ℝ → ℝ := fun U v =>
    (β_rad - 1) * (c_eff / 48) - (Real.pi / G_N) * U * Real.exp (v / 2)
  refine ⟨hUI_pos, ?_, S_U, S_v, ?_, ?_, ?_, ?_, ?_⟩
  · rw [hUI]; field_simp [hURne, ne_of_gt h5β]
  · intro U v hU
    have hlin : HasDerivAt (fun u : ℝ => (2 * Real.pi / G_N) * u * Real.exp (v / 2))
        ((2 * Real.pi / G_N) * Real.exp (v / 2)) U := by
      have h := ((hasDerivAt_id U).const_mul (2 * Real.pi / G_N)).mul_const (Real.exp (v / 2))
      have hval : 2 * Real.pi / G_N * 1 * Real.exp (v / 2) =
          2 * Real.pi / G_N * Real.exp (v / 2) := by ring
      rwa [hval] at h
    have hd1 : HasDerivAt (fun u : ℝ => S_0 + (β_rad - 1) * (c_eff / 48) * v -
        (2 * Real.pi / G_N) * u * Real.exp (v / 2))
        (-(2 * Real.pi / G_N * Real.exp (v / 2))) U := by
      have h := (hasDerivAt_const U (S_0 + (β_rad - 1) * (c_eff / 48) * v)).sub hlin
      have hval : 0 - 2 * Real.pi / G_N * Real.exp (v / 2) =
          -(2 * Real.pi / G_N * Real.exp (v / 2)) := by ring
      rwa [hval] at h
    have hd2 : HasDerivAt (fun u : ℝ => (c_eff / 6) * Real.log (u - U_R))
        ((c_eff / 6) * (U - U_R)⁻¹) U := by
      have hsub : HasDerivAt (fun u : ℝ => u - U_R) 1 U := (hasDerivAt_id U).sub_const U_R
      have hlog : HasDerivAt (fun u : ℝ => Real.log (u - U_R)) ((U - U_R)⁻¹ * 1) U := by
        change HasDerivAt (Real.log ∘ fun u : ℝ => u - U_R) ((U - U_R)⁻¹ * 1) U
        exact (Real.hasDerivAt_log (ne_of_gt (sub_pos.mpr hU))).comp U hsub
      have h1 := hlog.const_mul (c_eff / 6)
      have hval : c_eff / 6 * ((U - U_R)⁻¹ * 1) = c_eff / 6 * (U - U_R)⁻¹ := by ring
      rwa [hval] at h1
    exact hd1.add hd2
  · intro U v
    have hd1 : HasDerivAt (fun w : ℝ => S_0 + (β_rad - 1) * (c_eff / 48) * w)
        ((β_rad - 1) * (c_eff / 48)) v := by
      have h := ((hasDerivAt_id v).const_mul ((β_rad - 1) * (c_eff / 48))).const_add S_0
      have hval : (β_rad - 1) * (c_eff / 48) * 1 = (β_rad - 1) * (c_eff / 48) := mul_one _
      rwa [hval] at h
    have hd2 : HasDerivAt (fun w : ℝ => (2 * Real.pi / G_N) * U * Real.exp (w / 2))
        ((Real.pi / G_N) * U * Real.exp (v / 2)) v := by
      have hhalf : HasDerivAt (fun w : ℝ => w / 2) (1 / 2) v :=
        (hasDerivAt_id v).div_const 2
      have h := hhalf.exp.const_mul ((2 * Real.pi / G_N) * U)
      have hval : (2 * Real.pi / G_N) * U * (Real.exp (v / 2) * (1 / 2)) =
          (Real.pi / G_N) * U * Real.exp (v / 2) := by ring
      rwa [hval] at h
    have hd3 : HasDerivAt (fun _ : ℝ => (c_eff / 6) * Real.log (U - U_R)) 0 v :=
      hasDerivAt_const v _
    have htot := (hd1.sub hd2).add hd3
    rwa [add_zero] at htot
  · dsimp only [S_U]
    rw [hexp_vI]
    field_simp [ne_of_gt hG, ne_of_gt hpi, ne_of_gt hdiff_pos]
    ring
  · dsimp only [S_v]
    have hrew : Real.pi / G_N * U_I * Real.exp (v_I / 2) =
        (Real.pi / G_N) * (U_I * Real.exp (v_I / 2)) := by ring
    rw [hrew, hUI_exp]
    field_simp [ne_of_gt hG, ne_of_gt hpi]
    ring
  · let H_UU : ℝ := -(c_eff / 6) / (U_I - U_R) ^ 2
    let H_Uv : ℝ := -(Real.pi / G_N) * Real.exp (v_I / 2)
    let H_vv : ℝ := -(Real.pi / (2 * G_N)) * U_I * Real.exp (v_I / 2)
    refine ⟨H_UU, H_Uv, H_vv, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · -- ∂_U S_U = H_UU
      have hsub : HasDerivAt (fun u : ℝ => u - U_R) 1 U_I := (hasDerivAt_id U_I).sub_const U_R
      have hinv : HasDerivAt (fun u : ℝ => (u - U_R)⁻¹) (-1 / (U_I - U_R) ^ 2) U_I :=
        hsub.inv (ne_of_gt hdiff_pos)
      have h := (hasDerivAt_const U_I (-(2 * Real.pi / G_N * Real.exp (v_I / 2)))).add
        (hinv.const_mul (c_eff / 6))
      have hval : 0 + c_eff / 6 * (-1 / (U_I - U_R) ^ 2) = H_UU := by dsimp only [H_UU]; ring
      rwa [hval] at h
    · -- ∂_v S_U = H_Uv
      have hhalf : HasDerivAt (fun w : ℝ => w / 2) (1 / 2) v_I := (hasDerivAt_id v_I).div_const 2
      have h := ((hhalf.exp.const_mul (2 * Real.pi / G_N)).neg).add
        (hasDerivAt_const v_I ((c_eff / 6) * (U_I - U_R)⁻¹))
      have hval : -(2 * Real.pi / G_N * (Real.exp (v_I / 2) * (1 / 2))) + 0 = H_Uv := by
        dsimp only [H_Uv]; ring
      rwa [hval] at h
    · -- ∂_U S_v = H_Uv (exact mixed-partial symmetry!)
      have hlin := ((hasDerivAt_id U_I).const_mul (Real.pi / G_N)).mul_const (Real.exp (v_I / 2))
      have h := (hasDerivAt_const U_I ((β_rad - 1) * (c_eff / 48))).sub hlin
      have hval : 0 - Real.pi / G_N * 1 * Real.exp (v_I / 2) = H_Uv := by
        dsimp only [H_Uv]; ring
      rwa [hval] at h
    · -- ∂_v S_v = H_vv
      have hhalf : HasDerivAt (fun w : ℝ => w / 2) (1 / 2) v_I := (hasDerivAt_id v_I).div_const 2
      have h := (hasDerivAt_const v_I ((β_rad - 1) * (c_eff / 48))).sub
        (hhalf.exp.const_mul ((Real.pi / G_N) * U_I))
      have hval : 0 - Real.pi / G_N * U_I * (Real.exp (v_I / 2) * (1 / 2)) = H_vv := by
        dsimp only [H_vv]; ring
      rwa [hval] at h
    · -- Exact Hessian determinant H_UU * H_vv - H_Uv² = ((β_rad - 5) / 4) * H_Uv²
      have hprod : H_UU * H_vv = ((β_rad - 1) / 4) * H_Uv ^ 2 := by
        dsimp only [H_UU, H_Uv, H_vv]
        have hrew : -(Real.pi / (2 * G_N)) * U_I * Real.exp (v_I / 2) =
            -(Real.pi / (2 * G_N)) * (U_I * Real.exp (v_I / 2)) := by ring
        rw [hrew, hUI_exp, hexp_vI]
        field_simp [ne_of_gt hG, ne_of_gt hpi, ne_of_gt hdiff_pos]
        ring
      rw [hprod]; ring
    · -- Strict Lorentzian maximin saddle: det H < 0
      have hprod : H_UU * H_vv = ((β_rad - 1) / 4) * H_Uv ^ 2 := by
        dsimp only [H_UU, H_Uv, H_vv]
        have hrew : -(Real.pi / (2 * G_N)) * U_I * Real.exp (v_I / 2) =
            -(Real.pi / (2 * G_N)) * (U_I * Real.exp (v_I / 2)) := by ring
        rw [hrew, hUI_exp, hexp_vI]
        field_simp [ne_of_gt hG, ne_of_gt hpi, ne_of_gt hdiff_pos]
        ring
      have hdet : H_UU * H_vv - H_Uv ^ 2 = ((β_rad - 5) / 4) * H_Uv ^ 2 := by rw [hprod]; ring
      rw [hdet]
      have hHuv_ne : H_Uv ≠ 0 := by
        dsimp only [H_Uv]
        exact mul_ne_zero (neg_ne_zero.mpr (div_ne_zero (ne_of_gt hpi) (ne_of_gt hG)))
          (ne_of_gt (Real.exp_pos _))
      have hsq : 0 < H_Uv ^ 2 := sq_pos_of_ne_zero hHuv_ne
      nlinarith

/-- 4D Vaidya `ℓ ≥ 1` Spin-Bundle Operators and `O(1/N)` QES Maximin Saddle:
    1. Strict positivity of `(-Δ_{S²} + 1)`: `horizonShiftEig ℓ ≥ 1` for all `ℓ : ℕ`, and
       `horizonShiftEig ℓ ≥ 3` for all `ℓ ≥ 1` (uniquely invertible across ALL multipoles!).
    2. Exact 3-class classification of `ethbar² eth² = (-Δ_{S²})(-Δ_{S²} - 2)`:
       - Exact factorization `shearSquaredEig ℓ = (ℓ - 1) ℓ (ℓ + 1) (ℓ + 2)`,
       - Multipole classes `ℓ = 0` and `ℓ = 1`: `shearSquaredEig ℓ = 0` (`shearSquaredEig ℓ = 0
         ↔ ℓ = 0 ∨ ℓ = 1`, shear-free `iso(1,3)` kernel),
       - Multipole class `ℓ ≥ 2`: `24 ≤ shearSquaredEig ℓ` (strictly positive irreducible `O(1/N²)`
         shear/Weyl backreaction!).
    3. Exact 4D dynamic evaporating Vaidya `O(1/N)` QES saddle theorem: for ALL `c_eff, G_N > 0`,
       `U_R < 0`, and `β_rad ∈ (1, 5)`, at
       `U_I = (-U_R) * (β_rad - 1) / (5 - β_rad)` and
       `v_I = 2 * log(c_eff * G_N / (12 π * (U_I - U_R)))`:
       (a) `0 < U_I` (QES strictly inside event horizon) and `U_I / (-U_R) = (β_rad - 1)/(5 - β_rad)`
           (at pure 2D CFT `β_rad = 2`, equals `1/3` = Penington/AEMM!),
       (b) Global 1st partial derivatives `S_U = ∂_U S_gen` (for all `U > U_R`) and
           `S_v = ∂_v S_gen` certified via `HasDerivAt`, with exact stationarity
           `S_U(U_I, v_I) = 0` and `S_v(U_I, v_I) = 0`,
       (c) Full 2nd-order Hessian `(H_UU, H_Uv = H_vU, H_vv)` certified directly via `HasDerivAt`
           of `(S_U, S_v)` at `(U_I, v_I)` with exact determinant
           `H_UU * H_vv - H_Uv² = ((β_rad - 5) / 4) * H_Uv² < 0` (strict Lorentzian maximin saddle!).

    *Formal-to-Claim Boundary*: Lean proves the exact angular-operator spectral separation,
    3-class classification, and asymptotic Vaidya QES 1st- and 2nd-order `HasDerivAt` stationarity
    and maximin saddle. Full non-perturbative 4D quantum-gravity backreacted QES existence lies
    outside the finite-dimensional formalization boundary. -/
theorem vaidya_spin_bundle_operators_3class_and_qes_maximin_saddle :
    -- (1) (-Δ_{S²} + 1) strict positivity
    ((∀ ℓ : ℕ, 1 ≤ horizonShiftEig ℓ) ∧
     (∀ ℓ : ℕ, 1 ≤ ℓ → 3 ≤ horizonShiftEig ℓ)) ∧
    -- (2) ethbar² eth² exact factorization & 3-class (M-0, M-1, M-2) classification
    ((∀ ℓ : ℕ, shearSquaredEig ℓ =
        ((ℓ : ℝ) - 1) * (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) + 2)) ∧
     (∀ ℓ : ℕ, shearSquaredEig ℓ = 0 ↔ ℓ = 0 ∨ ℓ = 1) ∧
     (∀ ℓ : ℕ, 2 ≤ ℓ → 24 ≤ shearSquaredEig ℓ)) ∧
    -- (3) Dynamic Vaidya O(1/N) QES saddle point & HasDerivAt 2nd-order maximin det H < 0
    (∀ S_0 c_eff G_N β_rad U_R U_I v_I : ℝ,
      0 < c_eff → 0 < G_N → U_R < 0 → 1 < β_rad → β_rad < 5 →
      U_I = (-U_R) * (β_rad - 1) / (5 - β_rad) →
      v_I = 2 * Real.log (c_eff * G_N / (12 * Real.pi * (U_I - U_R))) →
      0 < U_I ∧
      U_I / (-U_R) = (β_rad - 1) / (5 - β_rad) ∧
      ∃ S_U S_v : ℝ → ℝ → ℝ,
        (∀ U v : ℝ, U_R < U →
          HasDerivAt (fun u => vaidyaQESEntropy S_0 c_eff G_N β_rad U_R u v) (S_U U v) U) ∧
        (∀ U v : ℝ,
          HasDerivAt (fun w => vaidyaQESEntropy S_0 c_eff G_N β_rad U_R U w) (S_v U v) v) ∧
        S_U U_I v_I = 0 ∧
        S_v U_I v_I = 0 ∧
        ∃ H_UU H_Uv H_vv : ℝ,
          HasDerivAt (fun u => S_U u v_I) H_UU U_I ∧
          HasDerivAt (fun w => S_U U_I w) H_Uv v_I ∧
          HasDerivAt (fun u => S_v u v_I) H_Uv U_I ∧
          HasDerivAt (fun w => S_v U_I w) H_vv v_I ∧
          H_UU * H_vv - H_Uv ^ 2 = ((β_rad - 5) / 4) * H_Uv ^ 2 ∧
          H_UU * H_vv - H_Uv ^ 2 < 0) := by
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_, ?_⟩, ?_⟩
  · intro ℓ
    rw [horizonShiftEig]
    have h0 : (0 : ℝ) ≤ (ℓ : ℝ) := Nat.cast_nonneg ℓ
    nlinarith
  · intro ℓ hℓ
    rw [horizonShiftEig]
    have h1 : (1 : ℝ) ≤ (ℓ : ℝ) := by exact_mod_cast hℓ
    nlinarith
  · intro ℓ; rw [shearSquaredEig]; ring
  · intro ℓ
    rw [shearSquaredEig]
    have hfac : (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) * ((ℓ : ℝ) + 1) - 2) =
        ((ℓ : ℝ) - 1) * (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) + 2) := by ring
    rw [hfac]
    constructor
    · intro h0
      have hℓ1 : (0 : ℝ) < (ℓ : ℝ) + 1 := by positivity
      have hℓ2 : (0 : ℝ) < (ℓ : ℝ) + 2 := by positivity
      have hprod : ((ℓ : ℝ) - 1) * (ℓ : ℝ) = 0 :=
        (mul_eq_zero.mp ((mul_eq_zero.mp h0).resolve_right (ne_of_gt hℓ2))).resolve_right
          (ne_of_gt hℓ1)
      rcases mul_eq_zero.mp hprod with h1 | h0'
      · right; exact_mod_cast (show (ℓ : ℝ) = 1 by linarith)
      · left; exact_mod_cast h0'
    · rintro (rfl | rfl) <;> norm_num
  · intro ℓ hℓ
    rw [shearSquaredEig]
    have h2 : (2 : ℝ) ≤ (ℓ : ℝ) := by exact_mod_cast hℓ
    have hfac : (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) * ((ℓ : ℝ) + 1) - 2) =
        ((ℓ : ℝ) - 1) * (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) + 2) := by ring
    rw [hfac]
    have h1 : (1 : ℝ) ≤ (ℓ : ℝ) - 1 := by linarith
    have h3 : (3 : ℝ) ≤ (ℓ : ℝ) + 1 := by linarith
    have h4 : (4 : ℝ) ≤ (ℓ : ℝ) + 2 := by linarith
    calc (24 : ℝ) = 1 * 2 * 3 * 4 := by norm_num
      _ ≤ ((ℓ : ℝ) - 1) * (ℓ : ℝ) * ((ℓ : ℝ) + 1) * ((ℓ : ℝ) + 2) := by gcongr
  · exact vaidya_qes_saddle_core


private lemma cauchy_mvt_zero {f f' g g' : ℝ → ℝ} {δ h : ℝ}
    (hh0 : h ≠ 0) (hhδ : |h| < δ)
    (hf0 : f 0 = 0) (hg0 : g 0 = 0)
    (hf : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt f (f' x) x)
    (hg : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt g (g' x) x) :
    ∃ c : ℝ, c ≠ 0 ∧ |c| < |h| ∧ g h * f' c = f h * g' c := by
  rcases lt_or_gt_of_ne hh0 with hneg | hpos
  · have hSub : Set.Icc h 0 ⊆ Set.Ioo (-δ) δ := by
      intro x hx
      have h1 : -δ < h := by linarith [abs_lt.mp hhδ]
      have h2 : 0 < δ := by linarith [abs_nonneg h]
      exact ⟨by linarith [hx.1], by linarith [hx.2]⟩
    have hfC : ContinuousOn f (Set.Icc h 0) :=
      fun x hx => (hf x (hSub hx)).continuousAt.continuousWithinAt
    have hgC : ContinuousOn g (Set.Icc h 0) :=
      fun x hx => (hg x (hSub hx)).continuousAt.continuousWithinAt
    obtain ⟨c, hc, hEq⟩ := exists_ratio_hasDerivAt_eq_ratio_slope f f' hneg hfC
      (fun x hx => hf x (hSub (Set.Ioo_subset_Icc_self hx))) g g' hgC
      (fun x hx => hg x (hSub (Set.Ioo_subset_Icc_self hx)))
    rw [hf0, hg0, zero_sub, zero_sub] at hEq
    refine ⟨c, hc.2.ne, ?_, by linarith⟩
    rw [abs_of_neg hc.2, abs_of_neg hneg]; linarith [hc.1]
  · have hSub : Set.Icc 0 h ⊆ Set.Ioo (-δ) δ := by
      intro x hx
      have h1 : h < δ := (abs_lt.mp hhδ).2
      have h2 : 0 < δ := by linarith
      exact ⟨by linarith [hx.1], by linarith [hx.2]⟩
    have hfC : ContinuousOn f (Set.Icc 0 h) :=
      fun x hx => (hf x (hSub hx)).continuousAt.continuousWithinAt
    have hgC : ContinuousOn g (Set.Icc 0 h) :=
      fun x hx => (hg x (hSub hx)).continuousAt.continuousWithinAt
    obtain ⟨c, hc, hEq⟩ := exists_ratio_hasDerivAt_eq_ratio_slope f f' hpos hfC
      (fun x hx => hf x (hSub (Set.Ioo_subset_Icc_self hx))) g g' hgC
      (fun x hx => hg x (hSub (Set.Ioo_subset_Icc_self hx)))
    rw [hf0, hg0, sub_zero, sub_zero] at hEq
    refine ⟨c, hc.1.ne', ?_, hEq⟩
    rw [abs_of_pos hc.1, abs_of_pos hpos]; exact hc.2

private lemma taylor2_tendsto {f f' : ℝ → ℝ} {u₀ f''₀ δ : ℝ} (hδ : 0 < δ)
    (hf : ∀ t ∈ Set.Ioo (u₀ - δ) (u₀ + δ), HasDerivAt f (f' t) t)
    (hf'0 : HasDerivAt f' f''₀ u₀) :
    Filter.Tendsto
      (fun h : ℝ => (f (u₀ + h) - f u₀ - h * f' u₀ - h ^ 2 / 2 * f''₀) / h ^ 2)
      (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε hε
  have hSlope := hasDerivAt_iff_tendsto_slope_zero.mp hf'0
  rw [Metric.tendsto_nhdsWithin_nhds] at hSlope
  obtain ⟨η, hη, hBound⟩ := hSlope (2 * ε) (by linarith)
  refine ⟨min δ η, lt_min hδ hη, fun h hh0 hhDist => ?_⟩
  simp only [Set.mem_compl_iff, Set.mem_singleton_iff] at hh0
  rw [Real.dist_eq, sub_zero] at hhDist ⊢
  let r : ℝ → ℝ := fun t => f (u₀ + t) - f u₀ - t * f' u₀ - t ^ 2 / 2 * f''₀
  let r' : ℝ → ℝ := fun t => f' (u₀ + t) - f' u₀ - t * f''₀
  have hr : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt r (r' x) x := by
    intro x hx
    have h1 : HasDerivAt (fun t => f (u₀ + t)) (f' (u₀ + x)) x := by
      have hShift : HasDerivAt (fun t => u₀ + t) 1 x := by
        simpa using (hasDerivAt_id x).const_add u₀
      have h := (hf (u₀ + x) ⟨by linarith [hx.1], by linarith [hx.2]⟩).comp x hShift
      simpa [Function.comp_def] using h
    have h2 : HasDerivAt (fun t => t * f' u₀) (f' u₀) x := by
      simpa using (hasDerivAt_id x).mul_const (f' u₀)
    have h3 : HasDerivAt (fun t => t ^ 2 / 2 * f''₀) (x * f''₀) x := by
      have hSq := (hasDerivAt_pow 2 x).div_const 2 |>.mul_const f''₀
      convert hSq using 1; ring
    convert ((h1.sub_const (f u₀)).sub h2).sub h3 using 1
  have hg : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt (fun t : ℝ => t ^ 2) (2 * x) x := by
    intro x _; convert hasDerivAt_pow 2 x using 1; ring
  obtain ⟨c, hc0, hcLt, hRatio⟩ := cauchy_mvt_zero hh0 (lt_of_lt_of_le hhDist (min_le_left _ _))
    (by simp [r]) (by norm_num) hr hg
  have hEq : r h / h ^ 2 = (1 / 2) * (c⁻¹ * (f' (u₀ + c) - f' u₀) - f''₀) := by
    have hh2 : h ^ 2 ≠ 0 := pow_ne_zero 2 hh0
    have hEq1 : r h / h ^ 2 = r' c / (2 * c) := by
      rw [div_eq_div_iff hh2 (mul_ne_zero two_ne_zero hc0)]
      linarith
    rw [hEq1]; dsimp [r']
    field_simp [hc0]
  rw [hEq, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 2)]
  have hcη : dist c 0 < η := by
    rw [Real.dist_eq, sub_zero]
    exact lt_trans hcLt (lt_of_lt_of_le hhDist (min_le_right _ _))
  have hC := hBound hc0 hcη
  rw [Real.dist_eq, smul_eq_mul] at hC
  linarith

private lemma taylor3_tendsto {f f' f'' : ℝ → ℝ} {u₀ f'''₀ δ : ℝ} (hδ : 0 < δ)
    (hf : ∀ t ∈ Set.Ioo (u₀ - δ) (u₀ + δ), HasDerivAt f (f' t) t)
    (hf' : ∀ t ∈ Set.Ioo (u₀ - δ) (u₀ + δ), HasDerivAt f' (f'' t) t)
    (hf''0 : HasDerivAt f'' f'''₀ u₀) :
    Filter.Tendsto
      (fun h : ℝ => (f (u₀ + h) - f u₀ - h * f' u₀ - h ^ 2 / 2 * f'' u₀ - h ^ 3 / 6 * f'''₀) / h ^ 3)
      (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε hε
  have hSlope := hasDerivAt_iff_tendsto_slope_zero.mp hf''0
  rw [Metric.tendsto_nhdsWithin_nhds] at hSlope
  obtain ⟨η, hη, hBound⟩ := hSlope (6 * ε) (by linarith)
  refine ⟨min δ η, lt_min hδ hη, fun h hh0 hhDist => ?_⟩
  simp only [Set.mem_compl_iff, Set.mem_singleton_iff] at hh0
  rw [Real.dist_eq, sub_zero] at hhDist ⊢
  let r : ℝ → ℝ := fun t => f (u₀ + t) - f u₀ - t * f' u₀ - t ^ 2 / 2 * f'' u₀ - t ^ 3 / 6 * f'''₀
  let r' : ℝ → ℝ := fun t => f' (u₀ + t) - f' u₀ - t * f'' u₀ - t ^ 2 / 2 * f'''₀
  let r'' : ℝ → ℝ := fun t => f'' (u₀ + t) - f'' u₀ - t * f'''₀
  have hr : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt r (r' x) x := by
    intro x hx
    have h1 : HasDerivAt (fun t => f (u₀ + t)) (f' (u₀ + x)) x := by
      have hShift : HasDerivAt (fun t => u₀ + t) 1 x := by
        simpa using (hasDerivAt_id x).const_add u₀
      have h := (hf (u₀ + x) ⟨by linarith [hx.1], by linarith [hx.2]⟩).comp x hShift
      simpa [Function.comp_def] using h
    have h2 : HasDerivAt (fun t => t * f' u₀) (f' u₀) x := by
      simpa using (hasDerivAt_id x).mul_const (f' u₀)
    have h3 : HasDerivAt (fun t => t ^ 2 / 2 * f'' u₀) (x * f'' u₀) x := by
      have hSq := ((hasDerivAt_pow 2 x).div_const 2).mul_const (f'' u₀)
      convert hSq using 1; ring
    have h4 : HasDerivAt (fun t => t ^ 3 / 6 * f'''₀) (x ^ 2 / 2 * f'''₀) x := by
      have hCu := ((hasDerivAt_pow 3 x).div_const 6).mul_const f'''₀
      convert hCu using 1; ring
    convert (((h1.sub_const (f u₀)).sub h2).sub h3).sub h4 using 1
  have hr' : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt r' (r'' x) x := by
    intro x hx
    have h1 : HasDerivAt (fun t => f' (u₀ + t)) (f'' (u₀ + x)) x := by
      have hShift : HasDerivAt (fun t => u₀ + t) 1 x := by
        simpa using (hasDerivAt_id x).const_add u₀
      have h := (hf' (u₀ + x) ⟨by linarith [hx.1], by linarith [hx.2]⟩).comp x hShift
      simpa [Function.comp_def] using h
    have h2 : HasDerivAt (fun t => t * f'' u₀) (f'' u₀) x := by
      simpa using (hasDerivAt_id x).mul_const (f'' u₀)
    have h3 : HasDerivAt (fun t => t ^ 2 / 2 * f'''₀) (x * f'''₀) x := by
      have hSq := ((hasDerivAt_pow 2 x).div_const 2).mul_const f'''₀
      convert hSq using 1; ring
    convert ((h1.sub_const (f' u₀)).sub h2).sub h3 using 1
  have hg3 : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt (fun t : ℝ => t ^ 3) (3 * x ^ 2) x := by
    intro x _; convert hasDerivAt_pow 3 x using 1
  have hg2 : ∀ x ∈ Set.Ioo (-δ) δ, HasDerivAt (fun t : ℝ => 3 * t ^ 2) (6 * x) x := by
    intro x _; convert (hasDerivAt_pow 2 x).const_mul 3 using 1; ring
  obtain ⟨c1, hc1_ne, hc1_lt, hRatio1⟩ := cauchy_mvt_zero hh0
    (lt_of_lt_of_le hhDist (min_le_left _ _)) (by simp [r]) (by norm_num) hr hg3
  obtain ⟨c2, hc2_ne, hc2_lt, hRatio2⟩ := cauchy_mvt_zero hc1_ne
    (lt_trans hc1_lt (lt_of_lt_of_le hhDist (min_le_left _ _))) (by simp [r']) (by norm_num) hr' hg2
  have hEq : r h / h ^ 3 = (1 / 6) * (c2⁻¹ * (f'' (u₀ + c2) - f'' u₀) - f'''₀) := by
    have hh3 : h ^ 3 ≠ 0 := pow_ne_zero 3 hh0
    have hc1_3 : 3 * c1 ^ 2 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 2 hc1_ne)
    have hc2_6 : 6 * c2 ≠ 0 := mul_ne_zero (by norm_num) hc2_ne
    have hStep1 : r h / h ^ 3 = r' c1 / (3 * c1 ^ 2) := by
      rw [div_eq_div_iff hh3 hc1_3]; linarith
    have hStep2 : r' c1 / (3 * c1 ^ 2) = r'' c2 / (6 * c2) := by
      rw [div_eq_div_iff hc1_3 hc2_6]; linarith
    rw [hStep1, hStep2]; dsimp [r'']
    field_simp [hc2_ne]
  rw [hEq, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 6)]
  have hc2η : dist c2 0 < η := by
    rw [Real.dist_eq, sub_zero]
    exact lt_trans (lt_trans hc2_lt hc1_lt) (lt_of_lt_of_le hhDist (min_le_right _ _))
  have hC := hBound hc2_ne hc2η
  rw [Real.dist_eq, smul_eq_mul] at hC
  linarith

/-- Exact 3rd-order Schwarzian point-splitting limit and evaporating
    Kruskal ratio second-order curvature shift.
    For ANY `U, U', U'' : ℝ → ℝ` differentiable on `(u₀ - δ, u₀ + δ)` (`δ > 0`) with
    `HasDerivAt U'' U'''₀ u₀` and `U' u₀ ≠ 0`:
    (a) Exact Schwarzian point-splitting limit:
        `U'(u₀ + ε/2) U'(u₀ - ε/2) / (U(u₀ + ε/2) - U(u₀ - ε/2))² - 1 / ε² →
         (1/6) (U'''₀ / U' u₀ - (3/2) (U'' u₀ / U' u₀)²)` as `ε → 0`, `ε ≠ 0`.
    (b) Exact evaporating Kruskal ratio curvature shift: writing `κ := U'' u₀ / U' u₀` and
        `κ̇ := U'''₀ / U' u₀ - κ²`:
        `((U(u₀ + 2 h) - U u₀) / (U(u₀ + h) - U u₀) - (1 + exp(κ h))) / h² → κ̇` as `h → 0`, `h ≠ 0`. -/
theorem evaporating_kruskal_ratio_second_order_curvature_shift
    {U U' U'' : ℝ → ℝ} {u₀ U'''₀ δ : ℝ} (hδ : 0 < δ) (hU'0 : U' u₀ ≠ 0)
    (hU : ∀ t ∈ Set.Ioo (u₀ - δ) (u₀ + δ), HasDerivAt U (U' t) t)
    (hU' : ∀ t ∈ Set.Ioo (u₀ - δ) (u₀ + δ), HasDerivAt U' (U'' t) t)
    (hU''0 : HasDerivAt U'' U'''₀ u₀) :
    Filter.Tendsto
      (fun ε : ℝ =>
        U' (u₀ + ε / 2) * U' (u₀ - ε / 2) / (U (u₀ + ε / 2) - U (u₀ - ε / 2)) ^ 2 - 1 / ε ^ 2)
      (nhdsWithin 0 {0}ᶜ)
      (nhds ((1 / 6 : ℝ) * (U'''₀ / U' u₀ - (3 / 2 : ℝ) * (U'' u₀ / U' u₀) ^ 2))) ∧
    (let κ : ℝ := U'' u₀ / U' u₀
      let κDot : ℝ := U'''₀ / U' u₀ - κ ^ 2
      Filter.Tendsto
        (fun h : ℝ =>
          ((U (u₀ + 2 * h) - U u₀) / (U (u₀ + h) - U u₀) - (1 + Real.exp (κ * h))) / h ^ 2)
        (nhdsWithin 0 {0}ᶜ) (nhds κDot)) := by
  have hT3 := taylor3_tendsto hδ hU hU' hU''0
  have hT2 := taylor2_tendsto hδ hU' hU''0
  have hScale : ∀ c : ℝ, c ≠ 0 →
      Filter.Tendsto (fun t : ℝ => c * t) (nhdsWithin 0 {0}ᶜ) (nhdsWithin 0 {0}ᶜ) := by
    intro c hc
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _ ?_ ?_
    · have hCont : Continuous (fun t : ℝ => c * t) := continuous_const.mul continuous_id
      simpa using (hCont.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with t ht
      exact mul_ne_zero hc ht
  let R3 : ℝ → ℝ := fun h =>
    (U (u₀ + h) - U u₀ - h * U' u₀ - h ^ 2 / 2 * U'' u₀ - h ^ 3 / 6 * U'''₀) / h ^ 3
  let R2 : ℝ → ℝ := fun h =>
    (U' (u₀ + h) - U' u₀ - h * U'' u₀ - h ^ 2 / 2 * U'''₀) / h ^ 2
  have hR3_tend : Filter.Tendsto R3 (nhdsWithin 0 {0}ᶜ) (nhds 0) := hT3
  have hR2_tend : Filter.Tendsto R2 (nhdsWithin 0 {0}ᶜ) (nhds 0) := hT2
  have hId_tend : Filter.Tendsto (fun t : ℝ => t) (nhdsWithin 0 {0}ᶜ) (nhds 0) :=
    continuousAt_id.tendsto.mono_left nhdsWithin_le_nhds
  constructor
  · have hR3p : Filter.Tendsto (fun ε : ℝ => R3 (ε / 2)) (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
      have h := hR3_tend.comp (hScale (1 / 2) (by norm_num))
      convert h using 1; ext ε; congr 1; ring
    have hR3m : Filter.Tendsto (fun ε : ℝ => R3 (-(ε / 2))) (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
      have h := hR3_tend.comp (hScale (-(1 / 2)) (by norm_num))
      convert h using 1; ext ε; congr 1; ring
    have hR2p : Filter.Tendsto (fun ε : ℝ => R2 (ε / 2)) (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
      have h := hR2_tend.comp (hScale (1 / 2) (by norm_num))
      convert h using 1; ext ε; congr 1; ring
    have hR2m : Filter.Tendsto (fun ε : ℝ => R2 (-(ε / 2))) (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
      have h := hR2_tend.comp (hScale (-(1 / 2)) (by norm_num))
      convert h using 1; ext ε; congr 1; ring
    let q : ℝ → ℝ := fun ε => U' u₀ + ε ^ 2 / 24 * U'''₀ + ε ^ 2 / 8 * (R3 (ε / 2) + R3 (-(ε / 2)))
    have hq_tend : Filter.Tendsto q (nhdsWithin 0 {0}ᶜ) (nhds (U' u₀)) := by
      have h1 : Filter.Tendsto (fun ε : ℝ => ε ^ 2 / 24 * U'''₀) (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
        have := ((hId_tend.pow 2).div_const 24).mul_const U'''₀
        simpa using this
      have h2 : Filter.Tendsto (fun ε : ℝ => ε ^ 2 / 8 * (R3 (ε / 2) + R3 (-(ε / 2))))
          (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
        have := ((hId_tend.pow 2).div_const 8).mul (hR3p.add hR3m)
        simpa using this
      have h := ((tendsto_const_nhds (x := U' u₀)).add h1).add h2
      simpa [q] using h
    let num : ℝ → ℝ := fun ε =>
      (1 / 4 * U' u₀ * U'''₀ - 1 / 4 * U'' u₀ ^ 2) +
        (1 / 4 * U' u₀ * (R2 (ε / 2) + R2 (-(ε / 2))) +
          ε / 8 * U'' u₀ * (R2 (-(ε / 2)) - R2 (ε / 2)) +
          ε ^ 2 * ((1 / 8 * U'''₀ + 1 / 4 * R2 (ε / 2)) * (1 / 8 * U'''₀ + 1 / 4 * R2 (-(ε / 2))))) -
      (1 / 12 * U' u₀ * U'''₀ + 1 / 4 * U' u₀ * (R3 (ε / 2) + R3 (-(ε / 2))) +
        ε ^ 2 * (1 / 24 * U'''₀ + 1 / 8 * (R3 (ε / 2) + R3 (-(ε / 2)))) ^ 2)
    have hNum_tend : Filter.Tendsto num (nhdsWithin 0 {0}ᶜ)
        (nhds ((1 / 4 * U' u₀ * U'''₀ - 1 / 4 * U'' u₀ ^ 2) - 1 / 12 * U' u₀ * U'''₀)) := by
      have hA : Filter.Tendsto (fun ε : ℝ =>
            1 / 4 * U' u₀ * (R2 (ε / 2) + R2 (-(ε / 2))) +
            ε / 8 * U'' u₀ * (R2 (-(ε / 2)) - R2 (ε / 2)) +
            ε ^ 2 * ((1 / 8 * U'''₀ + 1 / 4 * R2 (ε / 2)) *
              (1 / 8 * U'''₀ + 1 / 4 * R2 (-(ε / 2)))))
          (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
        have ha1 := (hR2p.add hR2m).const_mul (1 / 4 * U' u₀)
        have ha2 := (((hId_tend.div_const 8).mul_const (U'' u₀)).mul (hR2m.sub hR2p))
        have ha3 := (hId_tend.pow 2).mul
          (((tendsto_const_nhds (x := 1 / 8 * U'''₀)).add (hR2p.const_mul (1 / 4))).mul
            ((tendsto_const_nhds (x := 1 / 8 * U'''₀)).add (hR2m.const_mul (1 / 4))))
        have h := (ha1.add ha2).add ha3
        simpa using h
      have hB : Filter.Tendsto (fun ε : ℝ =>
            1 / 12 * U' u₀ * U'''₀ + 1 / 4 * U' u₀ * (R3 (ε / 2) + R3 (-(ε / 2))) +
            ε ^ 2 * (1 / 24 * U'''₀ + 1 / 8 * (R3 (ε / 2) + R3 (-(ε / 2)))) ^ 2)
          (nhdsWithin 0 {0}ᶜ) (nhds (1 / 12 * U' u₀ * U'''₀)) := by
        have hb1 := (hR3p.add hR3m).const_mul (1 / 4 * U' u₀)
        have hb2 := (hId_tend.pow 2).mul
          (((tendsto_const_nhds (x := 1 / 24 * U'''₀)).add ((hR3p.add hR3m).const_mul (1 / 8))).pow 2)
        have h := ((tendsto_const_nhds (x := 1 / 12 * U' u₀ * U'''₀)).add hb1).add hb2
        simpa using h
      have h := ((tendsto_const_nhds (x := 1 / 4 * U' u₀ * U'''₀ - 1 / 4 * U'' u₀ ^ 2)).add hA).sub hB
      simpa [num] using h
    have hQuot_tend : Filter.Tendsto (fun ε : ℝ => num ε / (q ε) ^ 2) (nhdsWithin 0 {0}ᶜ)
        (nhds ((1 / 6 : ℝ) * (U'''₀ / U' u₀ - (3 / 2 : ℝ) * (U'' u₀ / U' u₀) ^ 2))) := by
      have h := hNum_tend.div (hq_tend.pow 2) (pow_ne_zero 2 hU'0)
      convert h using 2
      field_simp [hU'0]; ring
    refine hQuot_tend.congr' ?_
    have hq_ne : ∀ᶠ ε in nhdsWithin (0 : ℝ) {0}ᶜ, q ε ≠ 0 :=
      hq_tend.eventually_ne hU'0
    filter_upwards [self_mem_nhdsWithin, hq_ne] with ε hε0 hq0
    simp only [Set.mem_compl_iff, Set.mem_singleton_iff] at hε0
    have hUp : U (u₀ + ε / 2) = U u₀ + (ε / 2) * U' u₀ + (ε / 2) ^ 2 / 2 * U'' u₀ +
        (ε / 2) ^ 3 / 6 * U'''₀ + (ε / 2) ^ 3 * R3 (ε / 2) := by
      dsimp [R3]; field_simp [hε0]; ring
    have hUm : U (u₀ - ε / 2) = U u₀ + (-(ε / 2)) * U' u₀ + (-(ε / 2)) ^ 2 / 2 * U'' u₀ +
        (-(ε / 2)) ^ 3 / 6 * U'''₀ + (-(ε / 2)) ^ 3 * R3 (-(ε / 2)) := by
      have hSub : u₀ - ε / 2 = u₀ + -(ε / 2) := by ring
      rw [hSub]; dsimp [R3]; field_simp [hε0]; ring
    have hU'p : U' (u₀ + ε / 2) = U' u₀ + (ε / 2) * U'' u₀ + (ε / 2) ^ 2 / 2 * U'''₀ +
        (ε / 2) ^ 2 * R2 (ε / 2) := by
      dsimp [R2]; field_simp [hε0]; ring
    have hU'm : U' (u₀ - ε / 2) = U' u₀ + (-(ε / 2)) * U'' u₀ + (-(ε / 2)) ^ 2 / 2 * U'''₀ +
        (-(ε / 2)) ^ 2 * R2 (-(ε / 2)) := by
      have hSub : u₀ - ε / 2 = u₀ + -(ε / 2) := by ring
      rw [hSub]; dsimp [R2]; field_simp [hε0]; ring
    have hDiff : U (u₀ + ε / 2) - U (u₀ - ε / 2) = ε * q ε := by
      rw [hUp, hUm]; dsimp [q]; ring
    rw [hDiff, hU'p, hU'm]
    field_simp [hε0, hq0]
    dsimp [num, q]
    ring
  · intro κ κDot
    have hExp2 : Filter.Tendsto
        (fun h : ℝ => (Real.exp (κ * h) - 1 - κ * h - (κ * h) ^ 2 / 2) / h ^ 2)
        (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
      have hT := taylor2_tendsto (f := fun t => Real.exp (κ * t))
        (f' := fun t => κ * Real.exp (κ * t)) (u₀ := 0) (f''₀ := κ ^ 2) (δ := 1) one_pos
        (fun t _ => by
          have h1 : HasDerivAt (fun s => κ * s) κ t := by
            simpa using (hasDerivAt_id t).const_mul κ
          convert h1.exp using 1; ring)
        (by
          have h1 : HasDerivAt (fun s => κ * s) κ 0 := by
            simpa using (hasDerivAt_id (0 : ℝ)).const_mul κ
          convert (h1.exp).const_mul κ using 1; simp [sq])
      convert hT using 1
      ext h; simp [mul_pow]; ring
    let Rexp : ℝ → ℝ := fun h => (Real.exp (κ * h) - 1 - κ * h - (κ * h) ^ 2 / 2) / h ^ 2
    have hR3_2 : Filter.Tendsto (fun h : ℝ => R3 (2 * h)) (nhdsWithin 0 {0}ᶜ) (nhds 0) :=
      hR3_tend.comp (hScale 2 two_ne_zero)
    let Δ1 : ℝ → ℝ := fun h => U' u₀ + h / 2 * U'' u₀ + h ^ 2 / 6 * U'''₀ + h ^ 2 * R3 h
    have hΔ1_tend : Filter.Tendsto Δ1 (nhdsWithin 0 {0}ᶜ) (nhds (U' u₀)) := by
      have h1 := (hId_tend.div_const 2).mul_const (U'' u₀)
      have h2 := ((hId_tend.pow 2).div_const 6).mul_const U'''₀
      have h3 := (hId_tend.pow 2).mul hR3_tend
      have h := (((tendsto_const_nhds (x := U' u₀)).add h1).add h2).add h3
      simpa [Δ1] using h
    let numB : ℝ → ℝ := fun h =>
      (U'''₀ - U' u₀ * κ ^ 2) +
        (8 * R3 (2 * h) - 2 * R3 h - Rexp h * Δ1 h -
          h * (κ * (U'''₀ / 6 + R3 h) + κ ^ 2 / 2 * (U'' u₀ / 2 + h * (U'''₀ / 6 + R3 h))))
    have hNumB_tend : Filter.Tendsto numB (nhdsWithin 0 {0}ᶜ) (nhds (U'''₀ - U' u₀ * κ ^ 2)) := by
      have ht1 := hR3_2.const_mul 8
      have ht2 := hR3_tend.const_mul 2
      have ht3 := hExp2.mul hΔ1_tend
      have ht4 := hId_tend.mul
        ((((tendsto_const_nhds (x := U'''₀ / 6)).add hR3_tend).const_mul κ).add
          (((tendsto_const_nhds (x := U'' u₀ / 2)).add
            (hId_tend.mul ((tendsto_const_nhds (x := U'''₀ / 6)).add hR3_tend))).const_mul (κ ^ 2 / 2)))
      have hTail : Filter.Tendsto (fun h : ℝ =>
            8 * R3 (2 * h) - 2 * R3 h - Rexp h * Δ1 h -
            h * (κ * (U'''₀ / 6 + R3 h) + κ ^ 2 / 2 * (U'' u₀ / 2 + h * (U'''₀ / 6 + R3 h))))
          (nhdsWithin 0 {0}ᶜ) (nhds 0) := by
        have h := ((ht1.sub ht2).sub ht3).sub ht4
        simpa [Rexp] using h
      have h := (tendsto_const_nhds (x := U'''₀ - U' u₀ * κ ^ 2)).add hTail
      simpa [numB] using h
    have hQuotB : Filter.Tendsto (fun h : ℝ => numB h / Δ1 h) (nhdsWithin 0 {0}ᶜ) (nhds κDot) := by
      have h := hNumB_tend.div hΔ1_tend hU'0
      convert h using 1
      dsimp [κDot]
      field_simp [hU'0]
    refine hQuotB.congr' ?_
    have hΔ1_ne : ∀ᶠ h in nhdsWithin (0 : ℝ) {0}ᶜ, Δ1 h ≠ 0 :=
      hΔ1_tend.eventually_ne hU'0
    filter_upwards [self_mem_nhdsWithin, hΔ1_ne] with h hh0 hΔ0
    simp only [Set.mem_compl_iff, Set.mem_singleton_iff] at hh0
    have hU1 : U (u₀ + h) - U u₀ = h * Δ1 h := by
      dsimp [Δ1, R3]; field_simp [hh0]; ring
    have hU2 : U (u₀ + 2 * h) - U u₀ =
        h * (2 * U' u₀ + 2 * h * U'' u₀ + 4 / 3 * h ^ 2 * U'''₀ + 8 * h ^ 2 * R3 (2 * h)) := by
      dsimp [R3]; field_simp [hh0]; ring
    have hExpEq : Real.exp (κ * h) = 1 + κ * h + (κ * h) ^ 2 / 2 + h ^ 2 * Rexp h := by
      dsimp [Rexp]; field_simp [hh0]; ring
    have hU'' : U'' u₀ = κ * U' u₀ := by dsimp [κ]; field_simp [hU'0]
    have hFrac :
        (U (u₀ + 2 * h) - U u₀) / (U (u₀ + h) - U u₀) =
          (2 * U' u₀ + 2 * h * U'' u₀ + 4 / 3 * h ^ 2 * U'''₀ + 8 * h ^ 2 * R3 (2 * h)) / Δ1 h := by
      rw [hU1, hU2, mul_div_mul_left _ _ hh0]
    have hPoly :
        numB h * h ^ 2 =
          (2 * U' u₀ + 2 * h * U'' u₀ + 4 / 3 * h ^ 2 * U'''₀ + 8 * h ^ 2 * R3 (2 * h)) -
          (1 + (1 + κ * h + (κ * h) ^ 2 / 2 + h ^ 2 * Rexp h)) * Δ1 h := by
      dsimp [numB, Δ1]
      rw [hU'']
      ring1
    rw [hFrac, hExpEq]
    calc numB h / Δ1 h
        = (numB h * h ^ 2 / Δ1 h) / h ^ 2 := by
            rw [div_right_comm (numB h * h ^ 2) (Δ1 h) (h ^ 2),
                mul_div_cancel_right₀ _ (pow_ne_zero 2 hh0)]
      _ = (((2 * U' u₀ + 2 * h * U'' u₀ + 4 / 3 * h ^ 2 * U'''₀ + 8 * h ^ 2 * R3 (2 * h)) -
            (1 + (1 + κ * h + (κ * h) ^ 2 / 2 + h ^ 2 * Rexp h)) * Δ1 h) / Δ1 h) / h ^ 2 := by
            rw [hPoly]
      _ = ((2 * U' u₀ + 2 * h * U'' u₀ + 4 / 3 * h ^ 2 * U'''₀ + 8 * h ^ 2 * R3 (2 * h)) / Δ1 h -
            (1 + (1 + κ * h + (κ * h) ^ 2 / 2 + h ^ 2 * Rexp h))) / h ^ 2 := by
            rw [sub_div, mul_div_cancel_right₀ _ hΔ0]

end OSTQD_P12.VaidyaQESHSMIRecoil
