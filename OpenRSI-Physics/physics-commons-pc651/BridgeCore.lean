import Mathlib.Basic.Complex.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Two scalar ingredients for the zero-field Ising bridge comparison (PC-651).
No theorem in this file assumes or proves the full graph conjecture.
-/

namespace PC651.BridgeCore

/-- Pair contribution to a two-point heat-bath Dirichlet form, before
multiplying by the squared difference of the observable. -/
noncomputable def conductance (x y : ℝ) : ℝ := x*y/(x+y)

/-- Exact Jensen remainder on the open positive quadrant. -/
theorem conductance_jensen_remainder {x y u v t : ℝ}
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v)
    (ht : 0 ≤ t) (hs : t ≤ 1) :
    conductance (t*x+(1-t)*u) (t*y+(1-t)*v)
        - (t*conductance x y + (1-t)*conductance u v) =
    t*(1-t)*(x*v-u*y)^2 /
        ((x+y)*(u+v)*((t*x+(1-t)*u)+(t*y+(1-t)*v))) := by
  have h1 : 0 ≤ 1-t := by linarith
  have hmix : 0 < (t*x+(1-t)*u)+(t*y+(1-t)*v) := by
    by_cases hz : t = 0
    · simpa [hz] using add_pos hu hv
    · have hp : 0 < t := lt_of_le_of_ne ht (Ne.symm hz)
      exact add_pos (add_pos_of_pos_of_nonneg (mul_pos hp hx) (mul_nonneg h1 hu.le))
        (add_pos_of_pos_of_nonneg (mul_pos hp hy) (mul_nonneg h1 hv.le))
  unfold conductance
  field_simp [ne_of_gt (add_pos hx hy), ne_of_gt (add_pos hu hv), ne_of_gt hmix]
  ring

/-- Joint concavity, with endpoints allowed for the interpolating weight. -/
theorem conductance_concave {x y u v t : ℝ}
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v)
    (ht : 0 ≤ t) (hs : t ≤ 1) :
    t*conductance x y + (1-t)*conductance u v ≤
        conductance (t*x+(1-t)*u) (t*y+(1-t)*v) := by
  apply sub_nonneg.mp
  rw [conductance_jensen_remainder hx hy hu hv ht hs]
  have h1 : 0 ≤ 1-t := by linarith
  exact div_nonneg (mul_nonneg (mul_nonneg ht h1) (sq_nonneg _))
    (mul_nonneg (mul_nonneg (add_pos hx hy).le (add_pos hu hv).le)
      (add_nonneg (add_nonneg (mul_nonneg ht hx.le) (mul_nonneg h1 hu.le))
        (add_nonneg (mul_nonneg ht hy.le) (mul_nonneg h1 hv.le))))

/-- Strict Jensen inequality when the two mass pairs are not proportional. -/
theorem conductance_strict {x y u v t : ℝ}
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v)
    (ht : 0 < t) (hs : t < 1) (hne : x*v ≠ u*y) :
    t*conductance x y + (1-t)*conductance u v <
        conductance (t*x+(1-t)*u) (t*y+(1-t)*v) := by
  apply sub_pos.mp
  rw [conductance_jensen_remainder hx hy hu hv ht.le hs.le]
  have h1 : 0 < 1-t := by linarith
  have hsq : 0 < (x*v-u*y)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
  exact div_pos (mul_pos (mul_pos ht h1) hsq)
    (mul_pos (mul_pos (add_pos hx hy) (add_pos hu hv))
      (add_pos (add_pos (mul_pos ht hx) (mul_pos h1 hu))
        (add_pos (mul_pos ht hy) (mul_pos h1 hv))))

/-- A reflection-symmetric quasiconcave scalar function decreases weakly
on the right half of the unit interval. -/
theorem symmetric_quasiconcave_antitone {f : ℝ → ℝ}
    (hsym : ∀ q ∈ Set.Icc (0:ℝ) 1, f (1-q) = f q)
    (hqc : ∀ a b c : ℝ, 0 ≤ a → c ≤ 1 → a ≤ b → b ≤ c →
      min (f a) (f c) ≤ f b) :
    AntitoneOn f (Set.Icc (1/2:ℝ) 1) := by
  intro p hp q hq hpq
  obtain ⟨hp0,hp1⟩ := hp
  obtain ⟨hq0,hq1⟩ := hq
  have h := hqc (1-q) p q (by linarith) hq1 (by linarith) hpq
  simpa [hsym q ⟨by linarith,hq1⟩] using h

/-- Strict version on the same half interval. -/
theorem symmetric_strict_quasiconcave_antitone {f : ℝ → ℝ}
    (hsym : ∀ q ∈ Set.Icc (0:ℝ) 1, f (1-q) = f q)
    (hqc : ∀ a b c : ℝ, 0 ≤ a → c ≤ 1 → a < b → b < c →
      min (f a) (f c) < f b) :
    StrictAntiOn f (Set.Icc (1/2:ℝ) 1) := by
  intro p hp q hq hpq
  obtain ⟨hp0,hp1⟩ := hp
  obtain ⟨hq0,hq1⟩ := hq
  have h := hqc (1-q) p q (by linarith) hq1 (by linarith) hpq
  simpa [hsym q ⟨by linarith,hq1⟩] using h

#print axioms conductance_jensen_remainder
#print axioms conductance_concave
#print axioms conductance_strict
#print axioms symmetric_quasiconcave_antitone
#print axioms symmetric_strict_quasiconcave_antitone

end PC651.BridgeCore
