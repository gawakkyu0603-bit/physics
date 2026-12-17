import Mathlib.Algebra.Algebra.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Matrix.Normed
import Mathlib.Analysis.Normed.Algebra.Exponential
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic

/-!
# OSTQD_P12.GluingObstruction

Machine-checked algebraic and matrix-operator cores for multi-overlap causal-diamond
gluing obstructions:
1. Nonperturbative 3-patch overlap-projected 2-cocycle defect identity
   `E(u_cb) E(u_ba) - E(u_ca) = -E((u_cb - E u_cb) (u_ba - E u_ba))`
   for any idempotent bimodule conditional expectation `E` on a noncommutative algebra.
2. Multiplicative-domain (subalgebra-fixed) vanishing and exact right-ordered
   second-order Araki-Dyson sign identity (`-((-I)(-I)) = +1`).
3. Explicit concrete partial-trace conditional expectation `E_w` on `M_d(ℂ) ⊗ M_m(ℂ)`
   satisfying all bimodule conditional-expectation axioms, plus a non-vanishing
   cross-boundary 3-patch defect witness.
4. Commutative record-center invariance for modular flows and 2-patch unitary
   plaquettes via `NormedSpace.exp`.
5. Two-patch BCH plaquette commutator obstruction contrasting centralizer `O(ε²)`
   holonomy against non-centralizer `O(ε)` defect, with explicit Hermitian `3 × 3`
   witnesses.
-/

namespace OSTQD_P12.GluingObstruction

open scoped BigOperators Matrix Kronecker
open Complex Matrix

-- ============================================================================
-- Section 1: Abstract Bimodule Conditional Expectation & 3-Patch 2-Cocycle Defect
-- ============================================================================

/-- An idempotent unital bimodule conditional expectation `E : A →ₗ[R] A` on a
    (generally noncommutative) associative `R`-algebra `A`. -/
structure BimoduleCondExp (R A : Type*) [CommSemiring R] [Ring A] [Algebra R A] where
  toLinearMap : A →ₗ[R] A
  map_one : toLinearMap 1 = 1
  idemp : ∀ x : A, toLinearMap (toLinearMap x) = toLinearMap x
  bimod_left : ∀ x y : A, toLinearMap (toLinearMap x * y) = toLinearMap x * toLinearMap y
  bimod_right : ∀ x y : A, toLinearMap (x * toLinearMap y) = toLinearMap x * toLinearMap y

/-- Orthogonal-to-subalgebra fluctuation `δx = x - E(x)`. -/
def perpFluct {R A : Type*} [CommSemiring R] [Ring A] [Algebra R A]
    (E : BimoduleCondExp R A) (x : A) : A :=
  x - E.toLinearMap x

/-- Overlap-projected 3-patch 2-cocycle defect `Δ_cba = E(u_cb) E(u_ba) - E(u_ca)`. -/
def overlapCocycleDefect {R A : Type*} [CommSemiring R] [Ring A] [Algebra R A]
    (E : BimoduleCondExp R A) (u_cb u_ba u_ca : A) : A :=
  E.toLinearMap u_cb * E.toLinearMap u_ba - E.toLinearMap u_ca

/-- Exact nonperturbative 3-patch overlap-projected 2-cocycle obstruction identity,
    multiplicative-domain vanishing, and overlap-subalgebra bimodule covariance. -/
theorem overlap_three_patch_cocycle_identity {R A : Type*} [CommRing R] [Ring A] [Algebra R A]
    (E : BimoduleCondExp R A) :
    -- (a) Fluctuations have zero expectation
    (∀ x : A, E.toLinearMap (perpFluct E x) = 0) ∧
    -- (b) Exact nonperturbative 2-cocycle identity under ambient chain rule u_cb * u_ba = u_ca
    (∀ u_cb u_ba u_ca : A, u_cb * u_ba = u_ca →
      overlapCocycleDefect E u_cb u_ba u_ca =
        -E.toLinearMap (perpFluct E u_cb * perpFluct E u_ba)) ∧
    -- (c) Multiplicative-domain / subalgebra-fixed vanishing (Choi-type control)
    (∀ u_cb u_ba u_ca : A, u_cb * u_ba = u_ca →
      (E.toLinearMap u_cb = u_cb ∨ E.toLinearMap u_ba = u_ba) →
      overlapCocycleDefect E u_cb u_ba u_ca = 0) ∧
    -- (d) Overlap-subalgebra bimodule gauge covariance
    (∀ w u_cb u_ba u_ca : A, E.toLinearMap w = w →
      overlapCocycleDefect E (w * u_cb) u_ba (w * u_ca) =
        w * overlapCocycleDefect E u_cb u_ba u_ca) := by
  have hperp : ∀ x : A, E.toLinearMap (perpFluct E x) = 0 := by
    intro x
    simp [perpFluct, map_sub, E.idemp]
  have hid : ∀ u_cb u_ba u_ca : A, u_cb * u_ba = u_ca →
      overlapCocycleDefect E u_cb u_ba u_ca =
        -E.toLinearMap (perpFluct E u_cb * perpFluct E u_ba) := by
    intro u_cb u_ba u_ca hchain
    have hsplit : u_cb * u_ba =
        E.toLinearMap u_cb * E.toLinearMap u_ba +
        E.toLinearMap u_cb * perpFluct E u_ba +
        perpFluct E u_cb * E.toLinearMap u_ba +
        perpFluct E u_cb * perpFluct E u_ba := by
      simp only [perpFluct]
      noncomm_ring
    have hEca : E.toLinearMap u_ca =
        E.toLinearMap u_cb * E.toLinearMap u_ba +
        E.toLinearMap (perpFluct E u_cb * perpFluct E u_ba) := by
      rw [← hchain, hsplit]
      simp only [map_add, E.bimod_left, E.bimod_right, E.idemp, hperp, mul_zero, zero_mul, add_zero]
    rw [overlapCocycleDefect, hEca]
    abel
  refine ⟨hperp, hid, ?_, ?_⟩
  · intro u_cb u_ba u_ca hchain hfix
    rw [hid u_cb u_ba u_ca hchain]
    rcases hfix with hL | hR
    · have : perpFluct E u_cb = 0 := by simp [perpFluct, hL]
      simp [this]
    · have : perpFluct E u_ba = 0 := by simp [perpFluct, hR]
      simp [this]
  · intro w u_cb u_ba u_ca hw
    simp only [overlapCocycleDefect]
    have hL1 : E.toLinearMap (w * u_cb) = w * E.toLinearMap u_cb := by
      calc E.toLinearMap (w * u_cb) = E.toLinearMap (E.toLinearMap w * u_cb) := by rw [hw]
        _ = E.toLinearMap w * E.toLinearMap u_cb := E.bimod_left w u_cb
        _ = w * E.toLinearMap u_cb := by rw [hw]
    have hL2 : E.toLinearMap (w * u_ca) = w * E.toLinearMap u_ca := by
      calc E.toLinearMap (w * u_ca) = E.toLinearMap (E.toLinearMap w * u_ca) := by rw [hw]
        _ = E.toLinearMap w * E.toLinearMap u_ca := E.bimod_left w u_ca
        _ = w * E.toLinearMap u_ca := by rw [hw]
    rw [hL1, hL2, mul_sub, mul_assoc]

/-- Choi-type multiplicative-domain vanishing corollary: if an element `u` is fixed by
    `E` (`E u = u`), then `E` acts multiplicatively on all left/right products with `u`,
    and the 3-patch 2-cocycle defect vanishes identically whenever either step has zero
    cross-boundary dressing (`perpFluct E u_cb = 0 ∨ perpFluct E u_ba = 0`). -/
theorem overlap_cocycle_multiplicative_domain_vanishing {R A : Type*}
    [CommRing R] [Ring A] [Algebra R A] (E : BimoduleCondExp R A) :
    (∀ u x : A, E.toLinearMap u = u →
      E.toLinearMap (u * x) = E.toLinearMap u * E.toLinearMap x ∧
      E.toLinearMap (x * u) = E.toLinearMap x * E.toLinearMap u) ∧
    (∀ u_cb u_ba u_ca : A, u_cb * u_ba = u_ca →
      (perpFluct E u_cb = 0 ∨ perpFluct E u_ba = 0) →
      overlapCocycleDefect E u_cb u_ba u_ca = 0) := by
  constructor
  · intro u x hu
    constructor
    · calc E.toLinearMap (u * x) = E.toLinearMap (E.toLinearMap u * x) := by rw [hu]
        _ = E.toLinearMap u * E.toLinearMap x := E.bimod_left u x
    · calc E.toLinearMap (x * u) = E.toLinearMap (x * E.toLinearMap u) := by rw [hu]
        _ = E.toLinearMap x * E.toLinearMap u := E.bimod_right x u
  · intro u_cb u_ba u_ca hchain hperp
    apply (overlap_three_patch_cocycle_identity E).2.2.1 u_cb u_ba u_ca hchain
    rcases hperp with hL | hR
    · exact Or.inl (sub_eq_zero.mp hL).symm
    · exact Or.inr (sub_eq_zero.mp hR).symm

/-- Exact perturbative expansion of the 3-patch 2-cocycle defect for Araki-Dyson
    dresses `u = 1 + ε • d + ε² • r`, and exact complex sign flip `-((-I)(-I)) = +1`
    recovering the `+ε² E[(δI_cb)(δI_ba)]` leading coefficient. -/
theorem overlap_cocycle_araki_dyson_second_order {A : Type*} [Ring A] [Algebra ℂ A]
    (E : BimoduleCondExp ℂ A) (I_cb I_ba r_cb r_ba : A) (ε : ℂ) :
    let u_cb : A := 1 + ε • ((-Complex.I) • I_cb) + (ε ^ 2) • r_cb
    let u_ba : A := 1 + ε • ((-Complex.I) • I_ba) + (ε ^ 2) • r_ba
    overlapCocycleDefect E u_cb u_ba (u_cb * u_ba) =
      (ε ^ 2) • E.toLinearMap (perpFluct E I_cb * perpFluct E I_ba) +
      (ε ^ 3) • E.toLinearMap
        ((Complex.I • perpFluct E I_cb) * perpFluct E r_ba +
         perpFluct E r_cb * (Complex.I • perpFluct E I_ba)) -
      (ε ^ 4) • E.toLinearMap (perpFluct E r_cb * perpFluct E r_ba) := by
  intro u_cb u_ba
  rw [(overlap_three_patch_cocycle_identity E).2.1 u_cb u_ba (u_cb * u_ba) rfl]
  have h1 : perpFluct E (1 : A) = 0 := by simp [perpFluct, E.map_one]
  have hadd : ∀ x y : A, perpFluct E (x + y) = perpFluct E x + perpFluct E y := by
    intro x y; simp only [perpFluct, map_add]; abel
  have hsmul : ∀ (c : ℂ) (x : A), perpFluct E (c • x) = c • perpFluct E x := by
    intro c x; simp only [perpFluct, map_smul, smul_sub]
  have hdu_cb : perpFluct E u_cb =
      (ε * (-Complex.I)) • perpFluct E I_cb + (ε ^ 2) • perpFluct E r_cb := by
    dsimp only [u_cb]
    rw [hadd, hadd, h1, zero_add, hsmul, hsmul, hsmul, smul_smul]
  have hdu_ba : perpFluct E u_ba =
      (ε * (-Complex.I)) • perpFluct E I_ba + (ε ^ 2) • perpFluct E r_ba := by
    dsimp only [u_ba]
    rw [hadd, hadd, h1, zero_add, hsmul, hsmul, hsmul, smul_smul]
  rw [hdu_cb, hdu_ba]
  have hprod :
      ((ε * (-Complex.I)) • perpFluct E I_cb + (ε ^ 2) • perpFluct E r_cb) *
      ((ε * (-Complex.I)) • perpFluct E I_ba + (ε ^ 2) • perpFluct E r_ba) =
      (-(ε ^ 2)) • (perpFluct E I_cb * perpFluct E I_ba) +
      (-(ε ^ 3)) • ((Complex.I • perpFluct E I_cb) * perpFluct E r_ba +
        perpFluct E r_cb * (Complex.I • perpFluct E I_ba)) +
      (ε ^ 4) • (perpFluct E r_cb * perpFluct E r_ba) := by
    simp only [add_mul, mul_add, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, smul_smul, smul_add]
    have hc1 : (ε * (-Complex.I)) * (ε * (-Complex.I)) = -(ε ^ 2) := by
      have : Complex.I * Complex.I = -1 := Complex.I_mul_I
      calc (ε * (-Complex.I)) * (ε * (-Complex.I))
          = (ε ^ 2) * (Complex.I * Complex.I) := by ring
        _ = (ε ^ 2) * (-1) := by rw [this]
        _ = -(ε ^ 2) := by ring
    have hc2 : (ε * (-Complex.I)) * (ε ^ 2) = -(ε ^ 3) * Complex.I := by ring
    have hc3 : (ε ^ 2) * (ε * (-Complex.I)) = -(ε ^ 3) * Complex.I := by ring
    have hc4 : (ε ^ 2) * (ε ^ 2) = ε ^ 4 := by ring
    rw [hc1, hc2, hc3, hc4]
    abel
  rw [hprod, map_add, map_add, map_smul, map_smul, map_smul]
  simp only [neg_smul, neg_add, neg_neg, sub_eq_add_neg]

-- ============================================================================
-- Section 2: Concrete Partial-Trace Conditional Expectation & Nonzero Witness
-- ============================================================================

/-- Partial-trace conditional expectation `E_w(X) = Tr_env((I_d ⊗ diag(w)) X) ⊗ I_m`
    on `M_d(ℂ) ⊗ M_m(ℂ)` for any normalized weight vector `∑ j, w j = 1`. -/
def matrixPartialTraceMap {d m : ℕ} (w : Fin m → ℂ) :
    Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ →ₗ[ℂ]
      Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ where
  toFun X := fun p q =>
    if p.2 = q.2 then ∑ k : Fin m, w k * X (p.1, k) (q.1, k) else 0
  map_add' X Y := by
    ext p q
    change (if p.2 = q.2 then ∑ k : Fin m, w k * (X (p.1, k) (q.1, k) + Y (p.1, k) (q.1, k)) else 0) =
      (if p.2 = q.2 then ∑ k : Fin m, w k * X (p.1, k) (q.1, k) else 0) +
      (if p.2 = q.2 then ∑ k : Fin m, w k * Y (p.1, k) (q.1, k) else 0)
    by_cases h : p.2 = q.2 <;> simp [h, mul_add, Finset.sum_add_distrib]
  map_smul' c X := by
    ext p q
    change (if p.2 = q.2 then ∑ k : Fin m, w k * (c * X (p.1, k) (q.1, k)) else 0) =
      c * (if p.2 = q.2 then ∑ k : Fin m, w k * X (p.1, k) (q.1, k) else 0)
    by_cases h : p.2 = q.2
    · simp only [h, ↓reduceIte, Finset.mul_sum]
      refine Finset.sum_congr rfl fun k _ => by ring
    · simp [h]

/-- Bundled `BimoduleCondExp` certifying that `matrixPartialTraceMap w` is a genuine
    unital idempotent bimodule conditional expectation whenever `∑ k, w k = 1`. -/
def matrixPartialTraceCondExp {d m : ℕ} (w : Fin m → ℂ) (hw : ∑ k : Fin m, w k = 1) :
    BimoduleCondExp ℂ (Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ) where
  toLinearMap := matrixPartialTraceMap w
  map_one := by
    ext p q
    change (if p.2 = q.2 then ∑ k : Fin m, w k * (1 : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ) (p.1, k) (q.1, k) else 0) =
      (1 : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ) p q
    by_cases h2 : p.2 = q.2
    · by_cases h1 : p.1 = q.1
      · have hpq : p = q := Prod.ext h1 h2
        subst hpq
        simp only [↓reduceIte, Matrix.one_apply_eq, mul_one]
        exact hw
      · have hpq : p ≠ q := fun h => h1 (congrArg Prod.fst h)
        have hoff : ∀ k : Fin m,
            w k * (1 : Matrix (Fin d × Fin m) (Fin d × Fin m) ℂ) (p.1, k) (q.1, k) = 0 := by
          intro k
          have hne : (p.1, k) ≠ (q.1, k) := fun h => h1 (Prod.mk.inj h).1
          rw [Matrix.one_apply_ne hne, mul_zero]
        simp only [h2, ↓reduceIte, Matrix.one_apply_ne hpq]
        simp_rw [hoff, Finset.sum_const_zero]
    · have hpq : p ≠ q := fun h => h2 (congrArg Prod.snd h)
      simp only [h2, ↓reduceIte, Matrix.one_apply_ne hpq]
  idemp := by
    intro X
    ext p q
    change (if p.2 = q.2 then ∑ k : Fin m, w k * (if k = k then ∑ j : Fin m, w j * X (p.1, j) (q.1, j) else 0) else 0) =
      (if p.2 = q.2 then ∑ j : Fin m, w j * X (p.1, j) (q.1, j) else 0)
    by_cases h : p.2 = q.2
    · simp only [h, ↓reduceIte]
      rw [← Finset.sum_mul, hw, one_mul]
    · simp [h]
  bimod_left := by
    intro X Y
    ext p q
    change (if p.2 = q.2 then
        ∑ k : Fin m, w k *
          (∑ r : Fin d × Fin m,
            (if k = r.2 then ∑ j : Fin m, w j * X (p.1, j) (r.1, j) else 0) * Y r (q.1, k))
      else 0) =
      ∑ r : Fin d × Fin m,
        (if p.2 = r.2 then ∑ j : Fin m, w j * X (p.1, j) (r.1, j) else 0) *
        (if r.2 = q.2 then ∑ k : Fin m, w k * Y (r.1, k) (q.1, k) else 0)
    by_cases h : p.2 = q.2
    · simp only [h, ↓reduceIte]
      have hLHS :
          ∑ k : Fin m, w k *
            (∑ r : Fin d × Fin m,
              (if k = r.2 then ∑ j : Fin m, w j * X (p.1, j) (r.1, j) else 0) *
                Y r (q.1, k)) =
          ∑ a : Fin d, (∑ j : Fin m, w j * X (p.1, j) (a, j)) *
            (∑ k : Fin m, w k * Y (a, k) (q.1, k)) := by
        have hstep : ∀ k : Fin m,
            ∑ r : Fin d × Fin m,
              (if k = r.2 then ∑ j : Fin m, w j * X (p.1, j) (r.1, j) else 0) *
                Y r (q.1, k) =
            ∑ a : Fin d, (∑ j : Fin m, w j * X (p.1, j) (a, j)) * Y (a, k) (q.1, k) := by
          intro k
          rw [Fintype.sum_prod_type]
          refine Finset.sum_congr rfl fun a _ => by simp
        calc ∑ k : Fin m, w k *
              (∑ r : Fin d × Fin m,
                (if k = r.2 then ∑ j : Fin m, w j * X (p.1, j) (r.1, j) else 0) * Y r (q.1, k))
            = ∑ k : Fin m, ∑ a : Fin d,
                w k * ((∑ j : Fin m, w j * X (p.1, j) (a, j)) * Y (a, k) (q.1, k)) := by
                refine Finset.sum_congr rfl fun k _ => by rw [hstep k, Finset.mul_sum]
          _ = ∑ a : Fin d, ∑ k : Fin m,
                (∑ j : Fin m, w j * X (p.1, j) (a, j)) * (w k * Y (a, k) (q.1, k)) := by
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun k _ => by ring
          _ = ∑ a : Fin d, (∑ j : Fin m, w j * X (p.1, j) (a, j)) *
                (∑ k : Fin m, w k * Y (a, k) (q.1, k)) := by
                refine Finset.sum_congr rfl fun a _ => (Finset.mul_sum _ _ _).symm
      have hRHS :
          ∑ r : Fin d × Fin m,
            (if q.2 = r.2 then ∑ j : Fin m, w j * X (p.1, j) (r.1, j) else 0) *
            (if r.2 = q.2 then ∑ k : Fin m, w k * Y (r.1, k) (q.1, k) else 0) =
          ∑ a : Fin d, (∑ j : Fin m, w j * X (p.1, j) (a, j)) *
            (∑ k : Fin m, w k * Y (a, k) (q.1, k)) := by
        rw [Fintype.sum_prod_type]
        refine Finset.sum_congr rfl fun a _ => by simp
      exact hLHS.trans hRHS.symm
    · simp only [h, ↓reduceIte]
      symm
      refine Finset.sum_eq_zero fun r _ => ?_
      by_cases hr : p.2 = r.2
      · have hr2 : r.2 ≠ q.2 := fun h' => h (hr.trans h')
        simp [hr, hr2]
      · simp [hr]
  bimod_right := by
    intro X Y
    ext p q
    change (if p.2 = q.2 then
        ∑ k : Fin m, w k *
          (∑ r : Fin d × Fin m,
            X (p.1, k) r *
            (if r.2 = k then ∑ j : Fin m, w j * Y (r.1, j) (q.1, j) else 0))
      else 0) =
      ∑ r : Fin d × Fin m,
        (if p.2 = r.2 then ∑ k : Fin m, w k * X (p.1, k) (r.1, k) else 0) *
        (if r.2 = q.2 then ∑ j : Fin m, w j * Y (r.1, j) (q.1, j) else 0)
    by_cases h : p.2 = q.2
    · simp only [h, ↓reduceIte]
      have hLHS :
          ∑ k : Fin m, w k *
            (∑ r : Fin d × Fin m,
              X (p.1, k) r *
              (if r.2 = k then ∑ j : Fin m, w j * Y (r.1, j) (q.1, j) else 0)) =
          ∑ a : Fin d, (∑ k : Fin m, w k * X (p.1, k) (a, k)) *
            (∑ j : Fin m, w j * Y (a, j) (q.1, j)) := by
        have hstep : ∀ k : Fin m,
            ∑ r : Fin d × Fin m,
              X (p.1, k) r *
              (if r.2 = k then ∑ j : Fin m, w j * Y (r.1, j) (q.1, j) else 0) =
            ∑ a : Fin d, X (p.1, k) (a, k) * (∑ j : Fin m, w j * Y (a, j) (q.1, j)) := by
          intro k
          rw [Fintype.sum_prod_type]
          refine Finset.sum_congr rfl fun a _ => by simp
        calc ∑ k : Fin m, w k *
              (∑ r : Fin d × Fin m,
                X (p.1, k) r *
                (if r.2 = k then ∑ j : Fin m, w j * Y (r.1, j) (q.1, j) else 0))
            = ∑ k : Fin m, ∑ a : Fin d,
                w k * (X (p.1, k) (a, k) * (∑ j : Fin m, w j * Y (a, j) (q.1, j))) := by
                refine Finset.sum_congr rfl fun k _ => by rw [hstep k, Finset.mul_sum]
          _ = ∑ a : Fin d, ∑ k : Fin m,
                (w k * X (p.1, k) (a, k)) * (∑ j : Fin m, w j * Y (a, j) (q.1, j)) := by
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun k _ => by ring
          _ = ∑ a : Fin d, (∑ k : Fin m, w k * X (p.1, k) (a, k)) *
                (∑ j : Fin m, w j * Y (a, j) (q.1, j)) := by
                refine Finset.sum_congr rfl fun a _ => (Finset.sum_mul _ _ _).symm
      have hRHS :
          ∑ r : Fin d × Fin m,
            (if q.2 = r.2 then ∑ k : Fin m, w k * X (p.1, k) (r.1, k) else 0) *
            (if r.2 = q.2 then ∑ j : Fin m, w j * Y (r.1, j) (q.1, j) else 0) =
          ∑ a : Fin d, (∑ k : Fin m, w k * X (p.1, k) (a, k)) *
            (∑ j : Fin m, w j * Y (a, j) (q.1, j)) := by
        rw [Fintype.sum_prod_type]
        refine Finset.sum_congr rfl fun a _ => by simp
      exact hLHS.trans hRHS.symm
    · simp only [h, ↓reduceIte]
      symm
      refine Finset.sum_eq_zero fun r _ => ?_
      by_cases hr : p.2 = r.2
      · have hr2 : r.2 ≠ q.2 := fun h' => h (hr.trans h')
        simp [hr, hr2]
      · simp [hr]

/-- Non-vanishing cross-boundary 3-patch 2-cocycle obstruction witness on `M_2(ℂ) ⊗ M_2(ℂ)`
    under the balanced partial-trace conditional expectation `w = (1/2, 1/2)`. -/
theorem matrix_partial_trace_nonzero_cocycle_witness :
    let w : Fin 2 → ℂ := fun _ => (1 / 2 : ℂ)
    have hw : ∑ k : Fin 2, w k = 1 := by simp [w]
    let E := matrixPartialTraceCondExp (d := 2) (m := 2) w hw
    ∃ (u_cb u_ba : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ),
      overlapCocycleDefect E u_cb u_ba (u_cb * u_ba) ≠ 0 := by
  intro w hw E
  let swapEnv : Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
    fun p q => if p.1 = q.1 ∧ p.2 ≠ q.2 then 1 else 0
  refine ⟨swapEnv, swapEnv, ?_⟩
  intro hzero
  have hentry := congrArg (fun M => M (0, 0) (0, 0)) hzero
  have hEswap_all : ∀ a b : Fin 2, E.toLinearMap swapEnv (0, 0) (a, b) = 0 := by
    intro a b
    change (if (0 : Fin 2) = b then ∑ k : Fin 2, w k * swapEnv (0, k) (a, k) else 0) = 0
    by_cases hb : (0 : Fin 2) = b
    · simp [hb, swapEnv]
    · simp [hb]
  have hEsq : E.toLinearMap (swapEnv * swapEnv) (0, 0) (0, 0) = 1 := by
    have hmul : ∀ k : Fin 2, (swapEnv * swapEnv) (0, k) (0, k) = 1 := by
      intro k
      rw [Matrix.mul_apply, Fintype.sum_prod_type]
      fin_cases k <;> simp [swapEnv, Fin.sum_univ_two]
    change (if (0 : Fin 2) = (0 : Fin 2) then ∑ k : Fin 2, w k * (swapEnv * swapEnv) (0, k) (0, k) else 0) = 1
    simp only [↓reduceIte]
    simp_rw [hmul, mul_one]
    exact hw
  have hprod0 : (E.toLinearMap swapEnv * E.toLinearMap swapEnv) (0, 0) (0, 0) = 0 := by
    rw [Matrix.mul_apply, Fintype.sum_prod_type]
    refine Finset.sum_eq_zero fun a _ => Finset.sum_eq_zero fun b _ => ?_
    rw [hEswap_all a b, zero_mul]
  change (E.toLinearMap swapEnv * E.toLinearMap swapEnv) (0, 0) (0, 0) -
      E.toLinearMap (swapEnv * swapEnv) (0, 0) (0, 0) = 0 at hentry
  rw [hprod0, hEsq, zero_sub] at hentry
  exact neg_ne_zero.mpr one_ne_zero hentry

-- ============================================================================
-- Section 3: Commutative Record-Center Invariance (Banach Algebra Exp)
-- ============================================================================

/-- If a record observable `Z` in any complete normed `ℂ`-algebra `A` (including
    infinite-dimensional `B(H)` and finite-dimensional matrix operator algebras)
    commutes with the unperturbed modular generator `H₀` and patch dressings `V_a, V_b`,
    then `Z` is strictly invariant under every perturbed modular exponential flow
    `exp(s H_x)` and commutes with the full 2-patch unitary plaquette
    `W_AB(s, t) = exp(t H_B) exp(s H_A) exp(-t H_B) exp(-s H_A)`. -/
theorem commutative_record_center_invariance {A : Type*}
    [NormedRing A] [NormedAlgebra ℂ A] [NormedAlgebra ℚ A] [CompleteSpace A]
    (H0 Va Vb Z : A)
    (h0Z : H0 * Z = Z * H0) (haZ : Va * Z = Z * Va) (hbZ : Vb * Z = Z * Vb) :
    ∀ (ε s t : ℂ),
      let Ha := H0 + ε • Va
      let Hb := H0 + ε • Vb
      let Ua := NormedSpace.exp (s • Ha)
      let Ua_inv := NormedSpace.exp ((-s) • Ha)
      let Ub := NormedSpace.exp (t • Hb)
      let Ub_inv := NormedSpace.exp ((-t) • Hb)
      let Wab := Ub * Ua * Ub_inv * Ua_inv
      -- (a) Perturbed modular flow leaves Z strictly invariant (zero modular drift)
      (Ua * Z * Ua_inv = Z) ∧
      (Ub * Z * Ub_inv = Z) ∧
      -- (b) 2-patch plaquette holonomy leaves Z strictly invariant
      (Wab * Z = Z * Wab) := by
  have comm_exp : ∀ (M : A), M * Z = Z * M →
      NormedSpace.exp M * Z = Z * NormedSpace.exp M := by
    intro M hMZ
    exact (Commute.exp_left (show Commute M Z from hMZ)).eq
  intro ε s t Ha Hb Ua Ua_inv Ub Ub_inv Wab
  have hHaZ : Ha * Z = Z * Ha := by
    dsimp only [Ha]
    simp only [add_mul, mul_add, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, h0Z, haZ]
  have hHbZ : Hb * Z = Z * Hb := by
    dsimp only [Hb]
    simp only [add_mul, mul_add, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, h0Z, hbZ]
  have hUaZ : Ua * Z = Z * Ua := comm_exp (s • Ha) (by
    simp only [Algebra.smul_mul_assoc, Algebra.mul_smul_comm, hHaZ])
  have hUaInvZ : Ua_inv * Z = Z * Ua_inv := comm_exp ((-s) • Ha) (by
    simp only [Algebra.smul_mul_assoc, Algebra.mul_smul_comm, hHaZ])
  have hUbZ : Ub * Z = Z * Ub := comm_exp (t • Hb) (by
    simp only [Algebra.smul_mul_assoc, Algebra.mul_smul_comm, hHbZ])
  have hUbInvZ : Ub_inv * Z = Z * Ub_inv := comm_exp ((-t) • Hb) (by
    simp only [Algebra.smul_mul_assoc, Algebra.mul_smul_comm, hHbZ])
  have hUa_cancel : Ua * Ua_inv = 1 := by
    dsimp only [Ua, Ua_inv]
    rw [← NormedSpace.exp_add_of_commute (Commute.smul_right (Commute.smul_left (Commute.refl Ha) s) (-s))]
    rw [← add_smul, add_neg_cancel, zero_smul, NormedSpace.exp_zero]
  have hUb_cancel : Ub * Ub_inv = 1 := by
    dsimp only [Ub, Ub_inv]
    rw [← NormedSpace.exp_add_of_commute (Commute.smul_right (Commute.smul_left (Commute.refl Hb) t) (-t))]
    rw [← add_smul, add_neg_cancel, zero_smul, NormedSpace.exp_zero]
  refine ⟨?_, ?_, ?_⟩
  · calc Ua * Z * Ua_inv = (Z * Ua) * Ua_inv := by rw [hUaZ]
      _ = Z * (Ua * Ua_inv) := by rw [mul_assoc]
      _ = Z := by rw [hUa_cancel, mul_one]
  · calc Ub * Z * Ub_inv = (Z * Ub) * Ub_inv := by rw [hUbZ]
      _ = Z * (Ub * Ub_inv) := by rw [mul_assoc]
      _ = Z := by rw [hUb_cancel, mul_one]
  · dsimp only [Wab]
    calc Ub * Ua * Ub_inv * Ua_inv * Z
        = Ub * Ua * Ub_inv * (Z * Ua_inv) := by rw [mul_assoc, hUaInvZ]
      _ = Ub * Ua * (Ub_inv * Z) * Ua_inv := by simp only [mul_assoc]
      _ = Ub * Ua * (Z * Ub_inv) * Ua_inv := by rw [hUbInvZ]
      _ = Ub * (Ua * Z) * Ub_inv * Ua_inv := by simp only [mul_assoc]
      _ = Ub * (Z * Ua) * Ub_inv * Ua_inv := by rw [hUaZ]
      _ = (Ub * Z) * Ua * Ub_inv * Ua_inv := by simp only [mul_assoc]
      _ = Z * (Ub * Ua * Ub_inv * Ua_inv) := by rw [hUbZ]; simp only [mul_assoc]

-- ============================================================================
-- Section 4: Two-Patch BCH Plaquette Obstruction & Explicit 3x3 Hermitian Witnesses
-- ============================================================================

/-- General commutator of two Araki-perturbed modular Hamiltonians
    `[H₀ + ε V_A, H₀ + ε V_B] = ε [H₀, V_B - V_A] + ε² [V_A, V_B]`. -/
def perturbedCommutator {n : ℕ} (H0 Va Vb : Matrix (Fin n) (Fin n) ℂ) (ε : ℂ) :
    Matrix (Fin n) (Fin n) ℂ :=
  (H0 + ε • Va) * (H0 + ε • Vb) - (H0 + ε • Vb) * (H0 + ε • Va)

/-- Two-patch BCH plaquette commutator decomposition separating non-centralizer `O(ε)`
    defect from centralizer `O(ε²)` curvature `[V_A, V_B]` and exact centralizer vanishing
    biconditional. -/
theorem two_patch_bch_plaquette_obstruction :
    -- (a) Exact decomposition for arbitrary finite-dimensional matrices
    (∀ {n : ℕ} (H0 Va Vb : Matrix (Fin n) (Fin n) ℂ) (ε : ℂ),
      perturbedCommutator H0 Va Vb ε =
        ε • (H0 * (Vb - Va) - (Vb - Va) * H0) + (ε ^ 2) • (Va * Vb - Vb * Va)) ∧
    -- (b) Centralizer collapse & exact vanishing biconditional
    (∀ {n : ℕ} (H0 Va Vb : Matrix (Fin n) (Fin n) ℂ),
      H0 * Va = Va * H0 → H0 * Vb = Vb * H0 →
      (∀ ε : ℂ, perturbedCommutator H0 Va Vb ε = (ε ^ 2) • (Va * Vb - Vb * Va)) ∧
      (Va * Vb = Vb * Va ↔ ∀ ε : ℂ, perturbedCommutator H0 Va Vb ε = 0)) := by
  have hdecomp : ∀ {n : ℕ} (H0 Va Vb : Matrix (Fin n) (Fin n) ℂ) (ε : ℂ),
      perturbedCommutator H0 Va Vb ε =
        ε • (H0 * (Vb - Va) - (Vb - Va) * H0) + (ε ^ 2) • (Va * Vb - Vb * Va) := by
    intro n H0 Va Vb ε
    simp only [perturbedCommutator, Matrix.add_mul, Matrix.mul_add, Matrix.sub_mul, Matrix.mul_sub,
      Algebra.smul_mul_assoc, Algebra.mul_smul_comm, smul_sub, smul_add, smul_smul, sq]
    abel
  refine ⟨hdecomp, ?_⟩
  intro n H0 Va Vb hA hB
  have hcent : ∀ ε : ℂ, perturbedCommutator H0 Va Vb ε = (ε ^ 2) • (Va * Vb - Vb * Va) := by
    intro ε
    rw [hdecomp]
    have h0diff : H0 * (Vb - Va) - (Vb - Va) * H0 = 0 := by
      simp only [Matrix.mul_sub, Matrix.sub_mul, hA, hB]
      abel
    rw [h0diff, smul_zero, zero_add]
  refine ⟨hcent, ⟨?_, ?_⟩⟩
  · intro hcomm ε
    rw [hcent ε, hcomm, sub_self, smul_zero]
  · intro hall
    have h1 := hall 1
    rw [hcent 1, one_pow, one_smul] at h1
    exact sub_eq_zero.mp h1

/-- Explicit `3 × 3` Hermitian obstruction witnesses for both centralizer `O(ε²)` curvature
    and non-centralizer `O(ε)` defect (even with commuting dressings `Va * Vb = Vb * Va`). -/
theorem two_patch_hermitian_3x3_obstruction_witnesses :
    -- (a) Explicit 3x3 Hermitian centralizer O(ε²) obstruction witness
    (∃ (H0 Va Vb : Matrix (Fin 3) (Fin 3) ℂ),
      H0.IsHermitian ∧ Va.IsHermitian ∧ Vb.IsHermitian ∧
      H0 * Va = Va * H0 ∧ H0 * Vb = Vb * H0 ∧
      ∀ ε : ℂ, ε ≠ 0 → perturbedCommutator H0 Va Vb ε ≠ 0) ∧
    -- (b) Explicit 3x3 Hermitian non-centralizer O(ε) obstruction witness (with commuting Va, Vb!)
    (∃ (H0 Va Vb : Matrix (Fin 3) (Fin 3) ℂ),
      H0.IsHermitian ∧ Va.IsHermitian ∧ Vb.IsHermitian ∧
      Va * Vb = Vb * Va ∧
      H0 * (Vb - Va) ≠ (Vb - Va) * H0 ∧
      ∀ ε : ℂ, ε ≠ 0 → perturbedCommutator H0 Va Vb ε ≠ 0) := by
  have hdecomp : ∀ (H0 Va Vb : Matrix (Fin 3) (Fin 3) ℂ) (ε : ℂ),
      perturbedCommutator H0 Va Vb ε =
        ε • (H0 * (Vb - Va) - (Vb - Va) * H0) + (ε ^ 2) • (Va * Vb - Vb * Va) :=
    two_patch_bch_plaquette_obstruction.1
  refine ⟨?_, ?_⟩
  · -- 3x3 Hermitian centralizer witness: H0 = diag(1, 1, 2), Va = σ_x ⊕ 0, Vb = σ_y ⊕ 0
    let H0 : Matrix (Fin 3) (Fin 3) ℂ := !![1, 0, 0; 0, 1, 0; 0, 0, 2]
    let Va : Matrix (Fin 3) (Fin 3) ℂ := !![0, 1, 0; 1, 0, 0; 0, 0, 0]
    let Vb : Matrix (Fin 3) (Fin 3) ℂ := !![0, -Complex.I, 0; Complex.I, 0, 0; 0, 0, 0]
    have hH0 : H0.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [H0, Matrix.conjTranspose_apply]
    have hVa : Va.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Va, Matrix.conjTranspose_apply]
    have hVb : Vb.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Vb, Matrix.conjTranspose_apply]
    have h0a : H0 * Va = Va * H0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [H0, Va, Matrix.mul_apply, Fin.sum_univ_three]
    have h0b : H0 * Vb = Vb * H0 := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [H0, Vb, Matrix.mul_apply, Fin.sum_univ_three]
    refine ⟨H0, Va, Vb, hH0, hVa, hVb, h0a, h0b, ?_⟩
    intro ε hε hzero
    have h00 := congrArg (fun M => M 0 0) hzero
    rw [hdecomp] at h00
    have h0diff : H0 * (Vb - Va) - (Vb - Va) * H0 = 0 := by
      simp only [Matrix.mul_sub, Matrix.sub_mul, h0a, h0b]; abel
    rw [h0diff, smul_zero, zero_add] at h00
    have hcomm00 : (Va * Vb - Vb * Va) 0 0 = 2 * Complex.I := by
      simp [Va, Vb]; ring
    rw [Matrix.smul_apply, smul_eq_mul, hcomm00] at h00
    have h2I : (2 : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by norm_num) Complex.I_ne_zero
    exact mul_ne_zero (pow_ne_zero 2 hε) h2I h00
  · -- 3x3 Hermitian non-centralizer witness: H0 = diag(1, 2, 3), Va = 0, Vb = E_01 + E_10
    let H0 : Matrix (Fin 3) (Fin 3) ℂ := !![1, 0, 0; 0, 2, 0; 0, 0, 3]
    let Va : Matrix (Fin 3) (Fin 3) ℂ := 0
    let Vb : Matrix (Fin 3) (Fin 3) ℂ := !![0, 1, 0; 1, 0, 0; 0, 0, 0]
    have hH0 : H0.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [H0, Matrix.conjTranspose_apply]
    have hVa : Va.IsHermitian := by
      ext i j; simp [Va, Matrix.conjTranspose_apply]
    have hVb : Vb.IsHermitian := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [Vb, Matrix.conjTranspose_apply]
    have hcomm : Va * Vb = Vb * Va := by simp [Va]
    have h01 : (H0 * (Vb - Va) - (Vb - Va) * H0) 0 1 = -1 := by
      simp [H0, Va, Vb]; norm_num
    have hne : H0 * (Vb - Va) ≠ (Vb - Va) * H0 := by
      intro heq
      have h0 : (H0 * (Vb - Va) - (Vb - Va) * H0) 0 1 = 0 := by rw [heq, sub_self]; rfl
      rw [h01] at h0
      exact neg_ne_zero.mpr one_ne_zero h0
    refine ⟨H0, Va, Vb, hH0, hVa, hVb, hcomm, hne, ?_⟩
    intro ε hε hzero
    have h01z := congrArg (fun M => M 0 1) hzero
    rw [hdecomp, hcomm, sub_self, smul_zero, add_zero] at h01z
    rw [Matrix.smul_apply, smul_eq_mul, h01] at h01z
    exact mul_ne_zero hε (neg_ne_zero.mpr one_ne_zero) h01z

end OSTQD_P12.GluingObstruction
