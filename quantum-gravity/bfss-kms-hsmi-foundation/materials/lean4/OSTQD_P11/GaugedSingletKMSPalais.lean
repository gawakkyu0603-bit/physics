import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic

/-!
# OSTQD_P11.GaugedSingletKMSPalais

Machine-checked geometric, variational, convex-analytic, and operator-algebraic cores for
Theorem 4 and the gauged-singlet KMS / auxiliary-resolvent / finite-`T` `SU(3)` theorems:
1. All-`(D, N) ≠ (2, 2)` Palais slice Weyl limit-point classification: pre-quotient normal-slice
   complement `d_⊥(D, N; iso) ≥ 2 (D - 1)(N - 1)` (distinct from quotient codimension `d_⊥ - dim H`),
   quotient dimension `(D - 1) N² - D + 1`, and centrifugal Weyl threshold `c(d) ≥ 3/4 ↔ d ≥ 4`.
2. Gross-Witten-Wadia `C¹` entropy duality and 16-supercharge BMN free winding-mode Hagedorn
   factorization.
3. Extended 1-cut/2-cut BIPZ `C¹` matching, exact moment derivatives, and strict concavity across
   the double-well transition `λ_c = -4 √g̃`, plus discrete Jensen Symanzik-variational sandwich.
4. `SU(3)` Böttcher-Wenzel root-norm identities, exact Casimir determinant perfect-square identity
   `∏(1 + κ(e_i - e_j)²) = (1 + (3/2) κ r²)² + κ³ Δ₃²` with degenerate Cartan `H₂` saturation,
   McCormick bilinear relaxation soundness, concave-monotone knot envelope lift, and Bogoliubov
   recession-limit lower bound `k_s ≥ 4 m_s / β`.
5. `O(1)`-word-length auxiliary-resolvent linear closure and first-resolvent partial fractions,
   16-supercharge Yukawa-free `c₃` second-commutator vanishing, Drude-weight Matsubara immunity,
   Takenaka-Malmquist Christoffel-Darboux reproducing-kernel identity by induction on `K`,
   exact Poisson-Lorentzian Dirac-comb aliasing discrepancy & logarithmic information horizon, and
   Kubo-Ando non-unitary congruence preservation of `PosDef`.
6. 1D Dirichlet box cubic sum-rule non-vanishing & linear divergence, finite weighted Jensen +
   quadratic Matsubara upper-bound inversion core, and parabolic `C²` interpolation remainder &
   outward-padding soundness core (via Rolle's theorem).
-/

open scoped BigOperators Matrix ComplexOrder
open Filter Topology

namespace OSTQD_P11.GaugedSingletKMSPalais

/-! ### 1. All-`(D, N) ≠ (2, 2)` Palais Slice Weyl Limit-Point Dichotomy -/

/-- Closed-form Palais normal-slice complement dimension
`d_⊥(D, N; iso) = (D - 1)(N² - ∑ n_j²) + ∑ (m_j² - 1)` for an `SU(N)` orbit stratum with isotypic
decomposition `iso = [(n₁, m₁), ..., (n_s, m_s)]` satisfying `∑ n_j m_j = N`. Note: `d_⊥` is the
normal-slice complement dimension (distinct from the quotient-space stratum codimension
`d_⊥ - dim H`). -/
def palaisSliceCodim (D N : ℕ) (iso : List (ℕ × ℕ)) : ℤ :=
  ((D : ℤ) - 1) * ((N : ℤ) ^ 2 - (iso.map (fun p => (p.1 : ℤ) ^ 2)).sum) +
    (iso.map (fun p => (p.2 : ℤ) ^ 2 - 1)).sum

/-- Spherical Laplacian centrifugal constant `c(d) = (d - 1)(d - 3) / 4` governing the Weyl
limit-point criterion `c(d) ≥ 3/4` on a stratum of normal dimension `d`. -/
noncomputable def weylCentrifugalCoeff (d : ℕ) : ℝ :=
  ((d : ℝ) - 1) * ((d : ℝ) - 3) / 4

private lemma list_sum_sq_le_sq_sum (L : List ℕ) :
    (L.map (fun x => x ^ 2)).sum ≤ L.sum ^ 2 := by
  induction L with
  | nil => simp
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons]
      have hsq : (a + t.sum) ^ 2 = a ^ 2 + 2 * a * t.sum + t.sum ^ 2 := by ring
      omega

private lemma list_sum_sq_gap_of_len_ge_two (L : List ℕ) (hlen : 2 ≤ L.length)
    (hpos : ∀ x ∈ L, 1 ≤ x) :
    (L.map (fun x => x ^ 2)).sum + 2 * (L.sum - 1) ≤ L.sum ^ 2 := by
  match L with
  | [] => simp at hlen
  | [_] => simp at hlen
  | [a, b] =>
      simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero]
      have ha : 1 ≤ a := hpos a (by simp)
      have hb : 1 ≤ b := hpos b (by simp)
      have hab : 1 ≤ a + b := by omega
      have hprod : (a - 1) * (b - 1) ≥ 0 := Nat.zero_le _
      zify [ha, hb, hab] at hprod ⊢
      nlinarith
  | a :: b :: c :: rest =>
      have hsub_len : 2 ≤ (b :: c :: rest).length := by simp
      have hsub_pos : ∀ x ∈ b :: c :: rest, 1 ≤ x := fun x hx => hpos x (List.mem_cons_of_mem a hx)
      have ih := list_sum_sq_gap_of_len_ge_two (b :: c :: rest) hsub_len hsub_pos
      have ha : 1 ≤ a := hpos a (by simp)
      have hb : 1 ≤ b := hpos b (by simp)
      have hS : 1 ≤ (b :: c :: rest).sum := by
        simp only [List.sum_cons]; omega
      simp only [List.map_cons, List.sum_cons] at ih ⊢
      set S := b + (c + rest.sum)
      have hS1 : 1 ≤ S := hS
      have haS : 1 ≤ a + S := by omega
      zify [ha, hS1, haS] at ih ⊢
      nlinarith

private lemma list_fst_sum_le_prod_sum (L : List (ℕ × ℕ)) (hL : ∀ p ∈ L, 1 ≤ p.2) :
    (L.map Prod.fst).sum ≤ (L.map (fun p => p.1 * p.2)).sum := by
  induction L with
  | nil => simp
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons]
      have ha2 : 1 ≤ a.2 := hL a (by simp)
      have hmul : a.1 ≤ a.1 * a.2 := Nat.le_mul_of_pos_right a.1 (by omega)
      have htail := ih (fun p hp => hL p (List.mem_cons_of_mem a hp))
      omega

private lemma list_sq_sum_cast_int (L : List (ℕ × ℕ)) :
    Int.ofNat (L.map (fun p => p.1 ^ 2)).sum = (L.map (fun p => (p.1 : ℤ) ^ 2)).sum := by
  induction L with
  | nil => simp
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons, Int.ofNat_eq_natCast, Nat.cast_add, Nat.cast_pow]
      have ih' : (((t.map (fun p => p.1 ^ 2)).sum : ℕ) : ℤ) =
          (t.map (fun p => (p.1 : ℤ) ^ 2)).sum := by
        simpa [Int.ofNat_eq_natCast] using ih
      rw [ih']

/-- Universal Palais Slice Codimension Lower Bound: for EVERY `D ≥ 2`, `N ≥ 2`, and EVERY
non-principal `SU(N)` isotypic decomposition `iso` (`∑ n_j m_j = N`, `n_j, m_j ≥ 1`,
`iso ≠ [(N, 1)]`), the Palais slice codimension satisfies `d_⊥(D, N; iso) ≥ 2 (D - 1)(N - 1)`. -/
theorem palais_slice_codim_lower_bound (D N : ℕ) (hD : 2 ≤ D) (hN : 2 ≤ N)
    (iso : List (ℕ × ℕ))
    (hpos : ∀ p ∈ iso, 1 ≤ p.1 ∧ 1 ≤ p.2)
    (hsum : (iso.map (fun p => p.1 * p.2)).sum = N)
    (hnonprinc : iso ≠ [(N, 1)]) :
    (2 * (D - 1) * (N - 1) : ℤ) ≤ palaisSliceCodim D N iso := by
  unfold palaisSliceCodim
  have hm_nonneg : 0 ≤ (iso.map (fun p => (p.2 : ℤ) ^ 2 - 1)).sum := by
    have haux : ∀ L : List (ℕ × ℕ), (∀ p ∈ L, 1 ≤ p.2) →
        0 ≤ (L.map (fun p => (p.2 : ℤ) ^ 2 - 1)).sum := by
      intro L hL
      induction L with
      | nil => simp
      | cons a t ih =>
          simp only [List.map_cons, List.sum_cons]
          have ha : (1 : ℤ) ≤ (a.2 : ℤ) := by exact_mod_cast hL a (by simp)
          have h1 : 0 ≤ (a.2 : ℤ) ^ 2 - 1 := by nlinarith
          have h2 : 0 ≤ (t.map (fun p => (p.2 : ℤ) ^ 2 - 1)).sum :=
            ih (fun p hp => hL p (List.mem_cons_of_mem a hp))
          linarith
    exact haux iso (fun p hp => (hpos p hp).2)
  have hsum_cast : Int.ofNat (iso.map (fun p => p.1 ^ 2)).sum =
      (iso.map (fun p => (p.1 : ℤ) ^ 2)).sum := list_sq_sum_cast_int iso
  -- Core combinatorial bound: ∑ n_j^2 + 2*(N - 1) ≤ N^2!
  have hsq_gap : (iso.map (fun p => p.1 ^ 2)).sum + 2 * (N - 1) ≤ N ^ 2 := by
    have hns_le : (iso.map Prod.fst).sum ≤ N := by
      rw [← hsum]
      exact list_fst_sum_le_prod_sum iso (fun p hp => (hpos p hp).2)
    by_cases hlt : (iso.map Prod.fst).sum ≤ N - 1
    · have h1 := list_sum_sq_le_sq_sum (iso.map Prod.fst)
      have hmap : ((iso.map Prod.fst).map (fun x => x ^ 2)).sum =
          (iso.map (fun p => p.1 ^ 2)).sum := by
        rw [List.map_map]; rfl
      rw [hmap] at h1
      have h2 : (iso.map Prod.fst).sum ^ 2 ≤ (N - 1) ^ 2 := Nat.pow_le_pow_left hlt 2
      have hN1 : 1 ≤ N := by omega
      zify [hN1] at h1 h2 ⊢
      nlinarith
    · have heq_sum : (iso.map Prod.fst).sum = N := by omega
      -- Since ∑ n_j = N = ∑ n_j m_j, every m_j must equal 1; since iso ≠ [(N, 1)], iso.length ≥ 2!
      have hall_m1 : ∀ p ∈ iso, p.2 = 1 := by
        by_contra hnot
        push Not at hnot
        obtain ⟨q, hq_mem, hq_ne⟩ := hnot
        have hq2 : 2 ≤ q.2 := by have := (hpos q hq_mem).2; omega
        have hstrict : ∀ L : List (ℕ × ℕ), (∀ p ∈ L, 1 ≤ p.1 ∧ 1 ≤ p.2) →
            (∃ q ∈ L, 2 ≤ q.2) → (L.map Prod.fst).sum < (L.map (fun p => p.1 * p.2)).sum := by
          intro L hLp ⟨q', hq'm, hq'2⟩
          induction L with
          | nil => simp at hq'm
          | cons a t ih =>
              simp only [List.map_cons, List.sum_cons]
              have ha1 : 1 ≤ a.1 := (hLp a (by simp)).1
              have ha2 : 1 ≤ a.2 := (hLp a (by simp)).2
              have hle_t := list_fst_sum_le_prod_sum t (fun p hp => (hLp p (List.mem_cons_of_mem a hp)).2)
              rcases List.mem_cons.mp hq'm with hqa | htail
              · subst hqa
                have hlt_a : q'.1 < q'.1 * q'.2 := by nlinarith
                omega
              · have hle_a : a.1 ≤ a.1 * a.2 := Nat.le_mul_of_pos_right a.1 (by omega)
                have hlt_t := ih (fun p hp => hLp p (List.mem_cons_of_mem a hp)) htail
                omega
        have hlt_tot := hstrict iso hpos ⟨q, hq_mem, hq2⟩
        omega
      have hlen2 : 2 ≤ (iso.map Prod.fst).length := by
        rw [List.length_map]
        cases h_iso : iso with
        | nil =>
            rw [h_iso] at heq_sum
            simp at heq_sum; omega
        | cons a t =>
            cases h_t : t with
            | nil =>
                rw [h_iso, h_t] at heq_sum hnonprinc hall_m1
                simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero] at heq_sum
                have ha2 : a.2 = 1 := hall_m1 a (by simp)
                have heq_pair : a = (N, 1) := Prod.ext heq_sum ha2
                exact False.elim (hnonprinc (by rw [heq_pair]))
            | cons b r =>
                simp
      have hgap := list_sum_sq_gap_of_len_ge_two (iso.map Prod.fst) hlen2 (by
        intro x hx
        rcases List.mem_map.mp hx with ⟨p, hp, rfl⟩
        exact (hpos p hp).1)
      have hmap : ((iso.map Prod.fst).map (fun x => x ^ 2)).sum =
          (iso.map (fun p => p.1 ^ 2)).sum := by
        rw [List.map_map]; rfl
      rw [hmap, heq_sum] at hgap
      exact hgap
  have hD1 : (0 : ℤ) ≤ (D : ℤ) - 1 := by omega
  have hgapZ : (2 * ((N : ℤ) - 1)) ≤ (N : ℤ) ^ 2 - (iso.map (fun p => (p.1 : ℤ) ^ 2)).sum := by
    rw [← hsum_cast]
    have hN1 : 1 ≤ N := by omega
    set S_nat : ℕ := (iso.map (fun p => p.1 ^ 2)).sum
    have hle_z : (S_nat : ℤ) + 2 * ((N : ℤ) - 1) ≤ (N : ℤ) ^ 2 := by
      have h1 : ((S_nat + 2 * (N - 1) : ℕ) : ℤ) ≤ ((N ^ 2 : ℕ) : ℤ) := by
        exact_mod_cast hsq_gap
      have hsub : ((N - 1 : ℕ) : ℤ) = (N : ℤ) - 1 := Nat.cast_sub hN1
      push_cast at h1
      rw [hsub] at h1
      exact h1
    change 2 * ((N : ℤ) - 1) ≤ (N : ℤ) ^ 2 - (S_nat : ℤ)
    linarith
  have hmul : ((D : ℤ) - 1) * (2 * ((N : ℤ) - 1)) ≤
      ((D : ℤ) - 1) * ((N : ℤ) ^ 2 - (iso.map (fun p => (p.1 : ℤ) ^ 2)).sum) :=
    mul_le_mul_of_nonneg_left hgapZ hD1
  have hcast_lhs : (2 * (D - 1) * (N - 1) : ℤ) = ((D : ℤ) - 1) * (2 * ((N : ℤ) - 1)) := by
    ring
  linarith

/-- All-`(D, N) ≠ (2, 2)` Palais Normal-Slice Complement & Quotient-Dimension Weyl Limit-Point
Dichotomy: for every `D ≥ 2, N ≥ 2`, BOTH the universal normal-slice complement dimension lower
bound `2 (D - 1)(N - 1) ≥ 4` (for `d_⊥`, explicitly distinguished from the quotient-space stratum
codimension `d_⊥ - dim H`) AND the principal quotient dimension `dim Q = (D - 1) N² - D + 1 ≥ 4`
hold if and only if `(D, N) ≠ (2, 2)`, and the spherical centrifugal coefficient satisfies the
Weyl limit-point criterion `weylCentrifugalCoeff d ≥ 3/4 ↔ d ≥ 4` for all `d ≥ 1`. -/
theorem palais_weyl_limit_point_dichotomy (D N : ℕ) (hD : 2 ≤ D) (hN : 2 ≤ N) :
    (4 ≤ 2 * (D - 1) * (N - 1) ↔ ¬ (D = 2 ∧ N = 2)) ∧
    (4 ≤ (D - 1) * N ^ 2 - D + 1 ↔ ¬ (D = 2 ∧ N = 2)) ∧
    (∀ d : ℕ, 1 ≤ d → ((3 / 4 : ℝ) ≤ weylCentrifugalCoeff d ↔ 4 ≤ d)) := by
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro h ⟨hD2, hN2⟩; subst hD2; subst hN2; omega
    · intro hne
      have : (3 ≤ D) ∨ (3 ≤ N) := by omega
      rcases this with hD3 | hN3
      · have h1 : 2 ≤ D - 1 := by omega
        have h2 : 1 ≤ N - 1 := by omega
        nlinarith
      · have h1 : 1 ≤ D - 1 := by omega
        have h2 : 2 ≤ N - 1 := by omega
        nlinarith
  · constructor
    · intro h ⟨hD2, hN2⟩; subst hD2; subst hN2; norm_num at h
    · intro hne
      have : (3 ≤ D) ∨ (3 ≤ N) := by omega
      rcases this with hD3 | hN3
      · have h1 : 2 ≤ D - 1 := by omega
        have hN2 : 4 ≤ N ^ 2 := by nlinarith
        have hmul : 4 * (D - 1) ≤ (D - 1) * N ^ 2 := by nlinarith
        omega
      · have h1 : 1 ≤ D - 1 := by omega
        have hN2 : 9 ≤ N ^ 2 := by nlinarith
        have hmul : 9 * (D - 1) ≤ (D - 1) * N ^ 2 := by nlinarith
        omega
  · intro d hd
    unfold weylCentrifugalCoeff
    constructor
    · intro h
      by_contra hlt
      have hd3 : d ≤ 3 := by omega
      interval_cases d <;> norm_num at h
    · intro hd4
      have hdR : (4 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd4
      nlinarith

/-! ### 2. 16F BMN Winding Modes and Gross-Witten-Wadia `C¹` Entropy Duality -/

/-- First winding-mode Hagedorn character `a₁^{16F}(x) = 3 e^{-x/3} + 6 e^{-x/6} + 8 e^{-x/4}`
of the free 16-supercharge BMN matrix quantum mechanics at dimensionless `x = β μ`. -/
noncomputable def bmn16FWindingChar1 (x : ℝ) : ℝ :=
  3 * Real.exp (-(x / 3)) + 6 * Real.exp (-(x / 6)) + 8 * Real.exp (-(x / 4))

/-- Exact 16F BMN free winding-mode algebraic factorizations and Hagedorn threshold:
1. Even winding modes obey `1 - (3 y⁴ + 6 y² - 8 y³) = (1 - y)³ (1 + 3 y)` (strictly positive on `(0, 1)`),
2. Odd winding modes obey `1 - (3 y⁴ + 6 y² + 8 y³) = (1 - 3 y) (1 + y)³` (unique root `y_H = 1/3`),
3. `bmn16FWindingChar1` is strictly decreasing on `ℝ`, equals `17` at `x = 0`, crosses the exact
   Hagedorn threshold `bmn16FWindingChar1 (12 * Real.log 3) = 1` uniquely, and tends to `0` as `x → +∞`. -/
theorem bmn_16f_winding_mode_hagedorn_crossing :
    (∀ y : ℝ, 1 - (3 * y ^ 4 + 6 * y ^ 2 - 8 * y ^ 3) = (1 - y) ^ 3 * (1 + 3 * y)) ∧
    (∀ y : ℝ, 1 - (3 * y ^ 4 + 6 * y ^ 2 + 8 * y ^ 3) = (1 - 3 * y) * (1 + y) ^ 3) ∧
    StrictAnti bmn16FWindingChar1 ∧
    bmn16FWindingChar1 0 = 17 ∧
    bmn16FWindingChar1 (12 * Real.log 3) = 1 ∧
    Tendsto bmn16FWindingChar1 atTop (nhds 0) := by
  refine ⟨fun y => by ring, fun y => by ring, ?_, ?_, ?_, ?_⟩
  · intro x y hxy
    unfold bmn16FWindingChar1
    have h1 : Real.exp (-(y / 3)) < Real.exp (-(x / 3)) := Real.exp_lt_exp.mpr (by linarith)
    have h2 : Real.exp (-(y / 6)) < Real.exp (-(x / 6)) := Real.exp_lt_exp.mpr (by linarith)
    have h3 : Real.exp (-(y / 4)) < Real.exp (-(x / 4)) := Real.exp_lt_exp.mpr (by linarith)
    linarith
  · unfold bmn16FWindingChar1
    norm_num
  · unfold bmn16FWindingChar1
    have hlog3 : Real.exp (Real.log 3) = 3 := Real.exp_log (by norm_num)
    have hpow : ∀ n : ℕ, Real.exp (-((n : ℝ) * Real.log 3)) = ((3 : ℝ) ^ n)⁻¹ := by
      intro n
      rw [Real.exp_neg, Real.exp_nat_mul, hlog3]
    have he4 : Real.exp (-(12 * Real.log 3 / 3)) = ((3 : ℝ) ^ 4)⁻¹ := by
      have : -(12 * Real.log 3 / 3) = -((4 : ℕ) * Real.log 3) := by push_cast; ring
      rw [this]; exact hpow 4
    have he2 : Real.exp (-(12 * Real.log 3 / 6)) = ((3 : ℝ) ^ 2)⁻¹ := by
      have : -(12 * Real.log 3 / 6) = -((2 : ℕ) * Real.log 3) := by push_cast; ring
      rw [this]; exact hpow 2
    have he3 : Real.exp (-(12 * Real.log 3 / 4)) = ((3 : ℝ) ^ 3)⁻¹ := by
      have : -(12 * Real.log 3 / 4) = -((3 : ℕ) * Real.log 3) := by push_cast; ring
      rw [this]; exact hpow 3
    rw [he4, he2, he3]
    norm_num
  · unfold bmn16FWindingChar1
    have ht : ∀ c : ℝ, 0 < c → Tendsto (fun x : ℝ => Real.exp (-(x / c))) atTop (nhds 0) := by
      intro c hc
      have hneg : Tendsto (fun x : ℝ => -(x / c)) atTop atBot := by
        have hdiv : Tendsto (fun x : ℝ => x * c⁻¹) atTop atTop :=
          tendsto_id.atTop_mul_const (inv_pos.mpr hc)
        have hrew : (fun x : ℝ => -(x / c)) = fun x : ℝ => -(x * c⁻¹) := by
          funext x; rw [div_eq_mul_inv]
        rw [hrew]
        exact tendsto_neg_atTop_atBot.comp hdiv
      exact Real.tendsto_exp_atBot.comp hneg
    have h1 := (ht 3 (by norm_num)).const_mul 3
    have h2 := (ht 6 (by norm_num)).const_mul 6
    have h3 := (ht 4 (by norm_num)).const_mul 8
    simpa using (h1.add h2).add h3

/-- Piecewise Gross-Witten-Wadia (GWW) Haar entropy `S_GWW(u₁)` on `[0, 1)`. -/
noncomputable def gwwHaarEntropy (u₁ : ℝ) : ℝ :=
  if u₁ ≤ 1 / 2 then u₁ ^ 2 else 1 / 4 - (1 / 2 : ℝ) * Real.log (2 * (1 - u₁))

/-- Complete Two-Branch Gross-Witten-Wadia `C¹` Entropy Matching and Fenchel-Young Duality:
1. At the third-order GWW boundary `u₁ = 1/2` (corresponding to `g = 1` in `g u₁ - S_GWW(u₁)`,
   or `g_GWW = g / 2 = 1/2` in `2 g_GWW u₁ - S_GWW(u₁)`), both branches match in value (`1/4`)
   and derivative (`1`).
2. Weak-coupling branch (`0 ≤ g ≤ 1`): for EVERY `u₁ < 1`, `g u₁ - S_GWW(u₁) ≤ g² / 4`, with
   exact attainment at `u₁ = g / 2 ≤ 1/2`.
3. Strong-coupling branch (`1 ≤ g`): for EVERY `u₁ < 1`,
   `g u₁ - S_GWW(u₁) ≤ g - 3/4 - (1/2) log g`, with exact attainment at `u₁ = 1 - 1 / (2 g) ∈ [1/2, 1)`. -/
theorem gww_fenchel_young_free_energy_duality :
    (gwwHaarEntropy (1 / 2) = 1 / 4 ∧
     (1 / 4 : ℝ) - (1 / 2 : ℝ) * Real.log (2 * (1 - (1 / 2 : ℝ))) = 1 / 4 ∧
     HasDerivAt (fun x : ℝ => x ^ 2) 1 (1 / 2) ∧
     HasDerivAt (fun x : ℝ => 1 / 4 - (1 / 2 : ℝ) * Real.log (2 * (1 - x))) 1 (1 / 2)) ∧
    (∀ g : ℝ, 0 ≤ g → g ≤ 1 →
      (∀ u₁ : ℝ, u₁ < 1 → g * u₁ - gwwHaarEntropy u₁ ≤ g ^ 2 / 4) ∧
      g * (g / 2) - gwwHaarEntropy (g / 2) = g ^ 2 / 4) ∧
    (∀ g : ℝ, 1 ≤ g →
      (∀ u₁ : ℝ, u₁ < 1 → g * u₁ - gwwHaarEntropy u₁ ≤ g - 3 / 4 - (1 / 2 : ℝ) * Real.log g) ∧
      g * (1 - 1 / (2 * g)) - gwwHaarEntropy (1 - 1 / (2 * g)) =
        g - 3 / 4 - (1 / 2 : ℝ) * Real.log g) := by
  have hderiv_str : ∀ u₁ : ℝ, u₁ < 1 →
      HasDerivAt (fun x : ℝ => 1 / 4 - (1 / 2 : ℝ) * Real.log (2 * (1 - x)))
        (1 / (2 * (1 - u₁))) u₁ := by
    intro u₁ hu1
    have hlin : HasDerivAt (fun x : ℝ => 2 * (1 - x)) (-2) u₁ := by
      have h1 : HasDerivAt (fun x : ℝ => 1 - x) (-1) u₁ := by
        simpa using (hasDerivAt_const u₁ (1 : ℝ)).fun_sub (hasDerivAt_id' u₁)
      simpa using h1.const_mul (2 : ℝ)
    have hpos : 2 * (1 - u₁) ≠ 0 := by linarith
    have hlog : HasDerivAt (fun x : ℝ => Real.log (2 * (1 - x))) (-2 / (2 * (1 - u₁))) u₁ :=
      hlin.log hpos
    have hsub := (hasDerivAt_const u₁ (1 / 4 : ℝ)).fun_sub (hlog.const_mul (1 / 2 : ℝ))
    have hval : 0 - (1 / 2 : ℝ) * (-2 / (2 * (1 - u₁))) = 1 / (2 * (1 - u₁)) := by
      field_simp [hpos]; ring
    rwa [hval] at hsub
  refine ⟨?_, ?_, ?_⟩
  · refine ⟨by unfold gwwHaarEntropy; norm_num, by norm_num, ?_, ?_⟩
    · simpa using hasDerivAt_pow 2 (1 / 2 : ℝ)
    · have h := hderiv_str (1 / 2) (by norm_num)
      have hv : (1 : ℝ) / (2 * (1 - 1 / 2)) = 1 := by norm_num
      rwa [hv] at h
  · intro g hg0 hg1
    refine ⟨?_, ?_⟩
    · intro u₁ hu1
      unfold gwwHaarEntropy
      by_cases hle : u₁ ≤ 1 / 2
      · simp only [hle, ↓reduceIte]
        nlinarith [sq_nonneg (u₁ - g / 2)]
      · simp only [hle, ↓reduceIte]
        set t := 2 * (1 - u₁)
        have ht_pos : 0 < t := by dsimp [t]; linarith
        have ht_lt1 : t < 1 := by dsimp [t]; linarith
        have hlog : Real.log t ≤ t - 1 := Real.log_le_sub_one_of_pos ht_pos
        have hu_eq : u₁ = 1 - t / 2 := by dsimp [t]; ring
        rw [hu_eq]
        nlinarith [sq_nonneg (g - 1)]
    · unfold gwwHaarEntropy
      have hle : g / 2 ≤ 1 / 2 := by linarith
      simp only [hle, ↓reduceIte]
      ring
  · intro g hg1
    have hg_pos : 0 < g := by linarith
    refine ⟨?_, ?_⟩
    · intro u₁ hu1
      unfold gwwHaarEntropy
      by_cases hle : u₁ ≤ 1 / 2
      · simp only [hle, ↓reduceIte]
        have hquad : g * u₁ - u₁ ^ 2 ≤ g / 2 - 1 / 4 := by
          have : (g / 2 - 1 / 4) - (g * u₁ - u₁ ^ 2) = (1 / 2 - u₁) * (g - 1 / 2 - u₁) := by ring
          have h1 : 0 ≤ 1 / 2 - u₁ := by linarith
          have h2 : 0 ≤ g - 1 / 2 - u₁ := by linarith
          nlinarith
        have hlog : Real.log g ≤ g - 1 := Real.log_le_sub_one_of_pos hg_pos
        linarith
      · simp only [hle, ↓reduceIte]
        set t := 2 * g * (1 - u₁)
        have ht_pos : 0 < t := by dsimp [t]; positivity
        have hlog_t : Real.log t ≤ t - 1 := Real.log_le_sub_one_of_pos ht_pos
        have hlog_split : Real.log (2 * (1 - u₁)) = Real.log t - Real.log g := by
          have heq : 2 * (1 - u₁) = t / g := by dsimp [t]; field_simp [hg_pos.ne']
          rw [heq, Real.log_div ht_pos.ne' hg_pos.ne']
        have hgu : g * u₁ = g - t / 2 := by dsimp [t]; ring
        rw [hlog_split, hgu]
        linarith
    · unfold gwwHaarEntropy
      by_cases heq1 : g = 1
      · subst heq1
        norm_num
      · have hgt : 1 / 2 < 1 - 1 / (2 * g) := by
          have hlt : 1 / (2 * g) < 1 / 2 := by
            rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
            have : 1 < g := lt_of_le_of_ne hg1 (Ne.symm heq1)
            linarith
          linarith
        have hnotle : ¬ (1 - 1 / (2 * g) ≤ 1 / 2) := not_le.mpr hgt
        simp only [hnotle, ↓reduceIte]
        have harg : 2 * (1 - (1 - 1 / (2 * g))) = g⁻¹ := by
          field_simp [hg_pos.ne']; ring
        rw [harg, Real.log_inv]
        field_simp [hg_pos.ne']
        ring

/-! ### 3. Extended 1-Cut / 2-Cut BIPZ `C¹` Matching & Static-Gauge Symanzik Sandwich -/

/-- Exact planar 0D 1-cut BIPZ normalized free energy (`l₀ ≥ -4 √g_t`, `g_t > 0`). -/
noncomputable def bipz1CutFreeEnergy (l₀ g_t : ℝ) : ℝ :=
  let a2 := (-l₀ + Real.sqrt (l₀ ^ 2 + 48 * g_t)) / (24 * g_t)
  let x := l₀ * a2;
  -(1 / 2 : ℝ) * Real.log a2 + (5 * x - (1 / 2 : ℝ) * x ^ 2 - 9 / 2) / 12

/-- Exact planar 0D 2-cut BIPZ normalized free energy (`l₀ ≤ -4 √g_t`, `g_t > 0`). -/
noncomputable def bipz2CutFreeEnergy (l₀ g_t : ℝ) : ℝ :=
  -(l₀ ^ 2) / (16 * g_t) + (1 / 4 : ℝ) * Real.log (4 * g_t) - 3 / 8

/-- Exact 1-Cut / 2-Cut BIPZ `C¹` Matching, Moment Derivatives, and Strict Concavity:
for EVERY `g_t > 0`, at the critical double-well point `l_c = -4 √g_t`:
1. `bipz1CutFreeEnergy l_c g_t = bipz2CutFreeEnergy l_c g_t = (1/4) log(4 g_t) - 11/8`,
2. Genuine `C¹` derivative matching: `HasDerivAt (bipz1CutFreeEnergy · g_t) (-l_c / (8 g_t)) l_c`
   agrees identically with `HasDerivAt (bipz2CutFreeEnergy · g_t) (-l_c / (8 g_t)) l_c`,
3. The 2-cut moment derivatives equal `∂F/∂l₀ = -l₀ / (8 g_t)` and `∂²F/∂l₀² = -1 / (8 g_t) < 0`,
4. At `l_c`, the 1-cut and 2-cut second and fourth moments agree identically (`m₂ = 1/√g_t`, `m₄ = 5/(4 g_t)`). -/
theorem bipz_2cut_c1_matching_and_concavity (g_t : ℝ) (hg : 0 < g_t) :
    let l_c := -4 * Real.sqrt g_t
    let a2_c := (-l_c + Real.sqrt (l_c ^ 2 + 48 * g_t)) / (24 * g_t)
    bipz1CutFreeEnergy l_c g_t = bipz2CutFreeEnergy l_c g_t ∧
    bipz2CutFreeEnergy l_c g_t = (1 / 4 : ℝ) * Real.log (4 * g_t) - 11 / 8 ∧
    HasDerivAt (fun l : ℝ => bipz1CutFreeEnergy l g_t) (-l_c / (8 * g_t)) l_c ∧
    a2_c * (1 + 4 * g_t * a2_c ^ 2) = -l_c / (4 * g_t) ∧
    a2_c ^ 2 * (2 + 12 * g_t * a2_c ^ 2) = l_c ^ 2 / (16 * g_t ^ 2) + 1 / (4 * g_t) ∧
    (∀ l₀ : ℝ, HasDerivAt (fun l : ℝ => bipz2CutFreeEnergy l g_t) (-l₀ / (8 * g_t)) l₀) ∧
    (∀ l₀ : ℝ, deriv (deriv (fun l : ℝ => bipz2CutFreeEnergy l g_t)) l₀ = -(1 / (8 * g_t))) := by
  intro l_c a2_c
  have hrt_pos : 0 < Real.sqrt g_t := Real.sqrt_pos.mpr hg
  have hrt_sq : Real.sqrt g_t ^ 2 = g_t := Real.sq_sqrt hg.le
  have hrad : l_c ^ 2 + 48 * g_t = (8 * Real.sqrt g_t) ^ 2 := by
    dsimp [l_c]; nlinarith [hrt_sq]
  have hsqrt_rad : Real.sqrt (l_c ^ 2 + 48 * g_t) = 8 * Real.sqrt g_t := by
    rw [hrad, Real.sqrt_sq (by positivity)]
  have ha2_eq : a2_c = 1 / (2 * Real.sqrt g_t) := by
    dsimp [a2_c, l_c]
    rw [hsqrt_rad]
    field_simp [hg.ne', hrt_pos.ne']
    nlinarith [hrt_sq]
  have h2cut_val : bipz2CutFreeEnergy l_c g_t = (1 / 4 : ℝ) * Real.log (4 * g_t) - 11 / 8 := by
    unfold bipz2CutFreeEnergy
    dsimp [l_c]
    have hsq : (-4 * Real.sqrt g_t) ^ 2 = 16 * g_t := by nlinarith [hrt_sq]
    rw [hsq]
    field_simp [hg.ne']
    ring
  have h1cut_val : bipz1CutFreeEnergy l_c g_t = (1 / 4 : ℝ) * Real.log (4 * g_t) - 11 / 8 := by
    unfold bipz1CutFreeEnergy
    change -(1 / 2 : ℝ) * Real.log a2_c +
        (5 * (l_c * a2_c) - (1 / 2 : ℝ) * (l_c * a2_c) ^ 2 - 9 / 2) / 12 = _
    rw [ha2_eq]
    have hx : l_c * (1 / (2 * Real.sqrt g_t)) = -2 := by
      dsimp [l_c]; field_simp [hrt_pos.ne']; ring
    rw [hx]
    have hlog : -(1 / 2 : ℝ) * Real.log (1 / (2 * Real.sqrt g_t)) = (1 / 4 : ℝ) * Real.log (4 * g_t) := by
      have h4g : 4 * g_t = (2 * Real.sqrt g_t) ^ 2 := by nlinarith [hrt_sq]
      rw [h4g, Real.log_pow, Real.log_div one_ne_zero (by positivity), Real.log_one, zero_sub]
      push_cast; ring
    rw [hlog]; ring
  have h1cut_deriv : HasDerivAt (fun l : ℝ => bipz1CutFreeEnergy l g_t) (-l_c / (8 * g_t)) l_c := by
    have hrad_ne : l_c ^ 2 + 48 * g_t ≠ 0 := by rw [hrad]; positivity
    have hinner : HasDerivAt (fun l : ℝ => l ^ 2 + 48 * g_t) (2 * l_c) l_c := by
      have hp := (hasDerivAt_pow 2 l_c).fun_add (hasDerivAt_const l_c (48 * g_t))
      simpa using hp
    have hsqrt_d : HasDerivAt (fun l : ℝ => Real.sqrt (l ^ 2 + 48 * g_t))
        ((2 * l_c) / (2 * Real.sqrt (l_c ^ 2 + 48 * g_t))) l_c := by
      have hs := (Real.hasDerivAt_sqrt hrad_ne).comp l_c hinner
      have hv : 1 / (2 * Real.sqrt (l_c ^ 2 + 48 * g_t)) * (2 * l_c) =
          (2 * l_c) / (2 * Real.sqrt (l_c ^ 2 + 48 * g_t)) := by ring
      rw [hv] at hs
      exact hs
    have ha2_d_raw : HasDerivAt (fun l : ℝ => (-l + Real.sqrt (l ^ 2 + 48 * g_t)) / (24 * g_t))
        ((-1 + (2 * l_c) / (2 * Real.sqrt (l_c ^ 2 + 48 * g_t))) / (24 * g_t)) l_c :=
      (((hasDerivAt_id' l_c).fun_neg).fun_add hsqrt_d).div_const (24 * g_t)
    have ha2_d_val : (-1 + (2 * l_c) / (2 * Real.sqrt (l_c ^ 2 + 48 * g_t))) / (24 * g_t) =
        -(1 / (16 * g_t)) := by
      rw [hsqrt_rad]
      dsimp [l_c]
      field_simp [hg.ne', hrt_pos.ne']
      ring
    rw [ha2_d_val] at ha2_d_raw
    have ha2_ne : a2_c ≠ 0 := by rw [ha2_eq]; positivity
    have hlog_d : HasDerivAt (fun l : ℝ => -(1 / 2 : ℝ) * Real.log ((-l + Real.sqrt (l ^ 2 + 48 * g_t)) / (24 * g_t)))
        (-(1 / 2 : ℝ) * ((-(1 / (16 * g_t))) / a2_c)) l_c :=
      (ha2_d_raw.log ha2_ne).const_mul (-(1 / 2 : ℝ))
    have hx_d_raw : HasDerivAt (fun l : ℝ => l * ((-l + Real.sqrt (l ^ 2 + 48 * g_t)) / (24 * g_t)))
        (1 * a2_c + l_c * (-(1 / (16 * g_t)))) l_c :=
      (hasDerivAt_id' l_c).fun_mul ha2_d_raw
    have hx_val : l_c * a2_c = -2 := by
      rw [ha2_eq]; dsimp [l_c]; field_simp [hrt_pos.ne']; ring
    have hpoly_d : HasDerivAt
        (fun l : ℝ => (5 * (l * ((-l + Real.sqrt (l ^ 2 + 48 * g_t)) / (24 * g_t))) -
          (1 / 2 : ℝ) * (l * ((-l + Real.sqrt (l ^ 2 + 48 * g_t)) / (24 * g_t))) ^ 2 - 9 / 2) / 12)
        ((5 * (1 * a2_c + l_c * (-(1 / (16 * g_t)))) -
          (1 / 2 : ℝ) * (2 * (l_c * a2_c) ^ (2 - 1) * (1 * a2_c + l_c * (-(1 / (16 * g_t))))) - 0) / 12) l_c := by
      have h5 := hx_d_raw.const_mul (5 : ℝ)
      have hsq := (hx_d_raw.fun_pow 2).const_mul (1 / 2 : ℝ)
      exact ((h5.fun_sub hsq).fun_sub (hasDerivAt_const l_c (9 / 2 : ℝ))).div_const 12
    have htot := hlog_d.fun_add hpoly_d
    have hfinal : -(1 / 2 : ℝ) * (-(1 / (16 * g_t)) / a2_c) +
        (5 * (1 * a2_c + l_c * -(1 / (16 * g_t))) -
          (1 / 2 : ℝ) * (2 * (l_c * a2_c) ^ (2 - 1) * (1 * a2_c + l_c * -(1 / (16 * g_t)))) - 0) / 12 =
        -l_c / (8 * g_t) := by
      rw [hx_val, ha2_eq]
      dsimp [l_c]
      simp only [pow_one]
      field_simp [hg.ne', hrt_pos.ne']
      nlinarith [hrt_sq]
    rw [hfinal] at htot
    exact htot
  have hm2 : a2_c * (1 + 4 * g_t * a2_c ^ 2) = -l_c / (4 * g_t) := by
    rw [ha2_eq]; dsimp [l_c]
    field_simp [hg.ne', hrt_pos.ne']
    nlinarith [hrt_sq]
  have hm4 : a2_c ^ 2 * (2 + 12 * g_t * a2_c ^ 2) = l_c ^ 2 / (16 * g_t ^ 2) + 1 / (4 * g_t) := by
    rw [ha2_eq]; dsimp [l_c]
    have hrt4 : Real.sqrt g_t ^ 4 = g_t ^ 2 := by nlinarith [hrt_sq]
    field_simp [hg.ne', hrt_pos.ne']
    rw [hrt4, hrt_sq]
    ring
  have hd1 : ∀ l₀ : ℝ, HasDerivAt (fun l : ℝ => bipz2CutFreeEnergy l g_t) (-l₀ / (8 * g_t)) l₀ := by
    intro l₀
    unfold bipz2CutFreeEnergy
    have h1 : HasDerivAt (fun l : ℝ => -(l ^ 2) / (16 * g_t)) (-(2 * l₀) / (16 * g_t)) l₀ := by
      have hp := ((hasDerivAt_pow 2 l₀).fun_neg).div_const (16 * g_t)
      simp only [Nat.cast_ofNat] at hp
      have hv : -(2 * l₀ ^ (2 - 1)) / (16 * g_t) = -(2 * l₀) / (16 * g_t) := by ring
      rwa [hv] at hp
    have h2 := (h1.fun_add (hasDerivAt_const l₀ ((1 / 4 : ℝ) * Real.log (4 * g_t)))).fun_sub
      (hasDerivAt_const l₀ (3 / 8 : ℝ))
    have hval : -(2 * l₀) / (16 * g_t) + 0 - 0 = -l₀ / (8 * g_t) := by
      field_simp [hg.ne']; ring
    rwa [hval] at h2
  have hd2 : ∀ l₀ : ℝ, deriv (deriv (fun l : ℝ => bipz2CutFreeEnergy l g_t)) l₀ = -(1 / (8 * g_t)) := by
    intro l₀
    have hfun : deriv (fun l : ℝ => bipz2CutFreeEnergy l g_t) = fun l : ℝ => -l / (8 * g_t) := by
      funext l; exact (hd1 l).deriv
    rw [hfun]
    have hderiv : HasDerivAt (fun l : ℝ => -l / (8 * g_t)) (-(1 : ℝ) / (8 * g_t)) l₀ :=
      ((hasDerivAt_id' l₀).fun_neg).div_const (8 * g_t)
    rw [hderiv.deriv]; ring
  exact ⟨by rw [h1cut_val, h2cut_val], h2cut_val, h1cut_deriv, hm2, hm4, hd1, hd2⟩

/-- Static-gauge fiberwise Peierls-Bogoliubov / Symanzik convex sandwich core:
for any finite probability distribution `p` (`p i ≥ 0`, `∑ p i = 1`) and real action shifts
`x : ι → ℝ`, Jensen's inequality for `exp` gives `exp(∑ p_i x_i) ≤ ∑ p_i exp(x_i)`, and
equivalently `-log(∑ p_i exp(-Δ_i)) ≤ ∑ p_i Δ_i` (certifying `W_eff ≤ W_PB`). -/
theorem static_gauge_symanzik_sandwich_convex {ι : Type*} (s : Finset ι)
    (p Δ : ι → ℝ) (hp0 : ∀ i ∈ s, 0 ≤ p i) (hp1 : ∑ i ∈ s, p i = 1) :
    Real.exp (-(∑ i ∈ s, p i * Δ i)) ≤ ∑ i ∈ s, p i * Real.exp (-Δ i) ∧
    -Real.log (∑ i ∈ s, p i * Real.exp (-Δ i)) ≤ ∑ i ∈ s, p i * Δ i := by
  have hj : Real.exp (∑ i ∈ s, p i * (-Δ i)) ≤ ∑ i ∈ s, p i * Real.exp (-Δ i) :=
    convexOn_exp.map_sum_le hp0 hp1 (fun _ _ => Set.mem_univ _)
  have hneg : ∑ i ∈ s, p i * (-Δ i) = -(∑ i ∈ s, p i * Δ i) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => by ring
  rw [hneg] at hj
  refine ⟨hj, ?_⟩
  have hexp_pos : 0 < Real.exp (-(∑ i ∈ s, p i * Δ i)) := Real.exp_pos _
  have hlog_le : Real.log (Real.exp (-(∑ i ∈ s, p i * Δ i))) ≤
      Real.log (∑ i ∈ s, p i * Real.exp (-Δ i)) := Real.log_le_log hexp_pos hj
  rw [Real.log_exp] at hlog_le
  linarith

/-! ### 4. `SU(3)` Casimir Determinant Perfect-Square Identity, McCormick & Bogoliubov Bound -/

/-- Exact `SU(3)` Cartan root-difference Böttcher-Wenzel identities and sharp root-norm upper bound:
for any traceless eigenvalues `e₁ + e₂ + e₃ = 0` with `r² = e₁² + e₂² + e₃²`:
1. `∑_{i<j} (e_i - e_j)² = 3 r²` and `∑_{pairs} (e_a - e_b)² (e_c - e_d)² = (9/4) r⁴`,
2. Sharp Böttcher-Wenzel root bound `(e_i - e_j)² ≤ 2 r²` for all pairs (equivalently
   `‖[X, Y]‖_F² ≤ 2 ‖X‖_F² ‖Y‖_F²` on Cartan-diagonalized `SU(3)` matrices), saturated at `e₃ = 0`. -/
theorem su3_bottcher_wenzel_root_norm_identity (e₁ e₂ e₃ : ℝ) (htr : e₁ + e₂ + e₃ = 0) :
    let d₁₂ := (e₁ - e₂) ^ 2
    let d₁₃ := (e₁ - e₃) ^ 2
    let d₂₃ := (e₂ - e₃) ^ 2
    let r2 := e₁ ^ 2 + e₂ ^ 2 + e₃ ^ 2
    d₁₂ + d₁₃ + d₂₃ = 3 * r2 ∧
    d₁₂ * d₁₃ + d₁₂ * d₂₃ + d₁₃ * d₂₃ = (9 / 4 : ℝ) * r2 ^ 2 ∧
    d₁₂ ≤ 2 * r2 ∧ d₁₃ ≤ 2 * r2 ∧ d₂₃ ≤ 2 * r2 ∧
    (e₃ = 0 → d₁₂ = 2 * r2) := by
  intro d₁₂ d₁₃ d₂₃ r2
  have he3 : e₃ = -(e₁ + e₂) := by linarith
  have h12 : 2 * r2 - d₁₂ = 3 * e₃ ^ 2 := by dsimp [d₁₂, r2]; rw [he3]; ring
  have h13 : 2 * r2 - d₁₃ = 3 * e₂ ^ 2 := by dsimp [d₁₃, r2]; rw [he3]; ring
  have h23 : 2 * r2 - d₂₃ = 3 * e₁ ^ 2 := by dsimp [d₂₃, r2]; rw [he3]; ring
  refine ⟨by dsimp [d₁₂, d₁₃, d₂₃, r2]; rw [he3]; ring,
    by dsimp [d₁₂, d₁₃, d₂₃, r2]; rw [he3]; ring,
    by nlinarith [sq_nonneg e₃],
    by nlinarith [sq_nonneg e₂],
    by nlinarith [sq_nonneg e₁],
    fun h3 => by rw [h3] at h12; linarith⟩

/-- Exact `SU(3)` Casimir Determinant Perfect-Square Identity and Degenerate Cartan Saturation:
for EVERY traceless `e₁ + e₂ + e₃ = 0` (`r² = e₁² + e₂² + e₃²`, `Δ₃ = (e₁ - e₂)(e₁ - e₃)(e₂ - e₃)`)
and EVERY `κ ≥ 0`:
1. `(1 + κ(e₁ - e₂)²)(1 + κ(e₁ - e₃)²)(1 + κ(e₂ - e₃)²) = (1 + (3/2) κ r²)² + κ³ Δ₃²`,
2. Consequently `(1 + (3/2) κ r²)² ≤ ∏_{i<j} (1 + κ(e_i - e_j)²)`,
3. With exact equality on the degenerate Cartan `H₂` witness `e = (a, a, -2a)`. -/
theorem su3_casimir_determinant_perfect_square (e₁ e₂ e₃ κ : ℝ)
    (htr : e₁ + e₂ + e₃ = 0) (hκ : 0 ≤ κ) :
    let r2 := e₁ ^ 2 + e₂ ^ 2 + e₃ ^ 2
    let Δ₃ := (e₁ - e₂) * (e₁ - e₃) * (e₂ - e₃)
    (1 + κ * (e₁ - e₂) ^ 2) * (1 + κ * (e₁ - e₃) ^ 2) * (1 + κ * (e₂ - e₃) ^ 2) =
      (1 + (3 / 2 : ℝ) * κ * r2) ^ 2 + κ ^ 3 * Δ₃ ^ 2 ∧
    (1 + (3 / 2 : ℝ) * κ * r2) ^ 2 ≤
      (1 + κ * (e₁ - e₂) ^ 2) * (1 + κ * (e₁ - e₃) ^ 2) * (1 + κ * (e₂ - e₃) ^ 2) ∧
    (e₁ = e₂ → (1 + κ * (e₁ - e₂) ^ 2) * (1 + κ * (e₁ - e₃) ^ 2) * (1 + κ * (e₂ - e₃) ^ 2) =
      (1 + (3 / 2 : ℝ) * κ * r2) ^ 2) := by
  intro r2 Δ₃
  have hid : (1 + κ * (e₁ - e₂) ^ 2) * (1 + κ * (e₁ - e₃) ^ 2) * (1 + κ * (e₂ - e₃) ^ 2) =
      (1 + (3 / 2 : ℝ) * κ * r2) ^ 2 + κ ^ 3 * Δ₃ ^ 2 := by
    have he3 : e₃ = -(e₁ + e₂) := by linarith
    dsimp [r2, Δ₃]
    rw [he3]
    ring
  refine ⟨hid, ?_, ?_⟩
  · rw [hid]
    have hnn : 0 ≤ κ ^ 3 * Δ₃ ^ 2 := mul_nonneg (pow_nonneg hκ 3) (sq_nonneg Δ₃)
    linarith
  · intro heq
    rw [hid]
    have hΔ0 : Δ₃ = 0 := by dsimp [Δ₃]; rw [heq]; ring
    rw [hΔ0]; ring

/-- Soundness of all four McCormick bilinear relaxation envelopes on `[xL, xU] × [yL, yU]`:
Lean certifies all four general box bounds; in the `T = 0` `SU(3)` SDP specialization with
`xL = 0`, the two `xL = 0` lower/upper inequalities are applied directly. -/
theorem su3_mccormick_box_envelope_soundness (x y xL xU yL yU : ℝ)
    (hxL : xL ≤ x) (hxU : x ≤ xU) (hyL : yL ≤ y) (hyU : y ≤ yU) :
    xL * y + x * yL - xL * yL ≤ x * y ∧
    xU * y + x * yU - xU * yU ≤ x * y ∧
    x * y ≤ xU * y + x * yL - xU * yL ∧
    x * y ≤ xL * y + x * yU - xL * yU := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · nlinarith [mul_nonneg (sub_nonneg.mpr hxL) (sub_nonneg.mpr hyL)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hxU) (sub_nonneg.mpr hyU)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hxU) (sub_nonneg.mpr hyL)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr hxL) (sub_nonneg.mpr hyU)]

/-- Concave-Monotone Knot Envelope Lift: if `E₀ : ℝ → ℝ` is concave and nondecreasing on `[0, ∞)`,
and certified lower bounds `L₁ ≤ E₀(g₁)`, `L₂ ≤ E₀(g₂)` hold at knots `0 ≤ g₁ < g₂`, then for every
`g ∈ [g₁, g₂]` the linear secant interpolant is a valid lower bound on `E₀(g)`, and for every
`g ≥ g₂`, `L₂ ≤ E₀(g)`. -/
theorem su3_concavity_monotonicity_e0_envelope (E₀ : ℝ → ℝ)
    (hconc : ConcaveOn ℝ (Set.Ici 0) E₀) (hmono : MonotoneOn E₀ (Set.Ici 0))
    (g₁ g₂ L₁ L₂ : ℝ) (hg₁ : 0 ≤ g₁) (h12 : g₁ < g₂)
    (hL₁ : L₁ ≤ E₀ g₁) (hL₂ : L₂ ≤ E₀ g₂) :
    (∀ g : ℝ, g₁ ≤ g → g ≤ g₂ →
      L₁ + (L₂ - L₁) * ((g - g₁) / (g₂ - g₁)) ≤ E₀ g) ∧
    (∀ g : ℝ, g₂ ≤ g → L₂ ≤ E₀ g) := by
  have hg₂ : 0 ≤ g₂ := le_trans hg₁ h12.le
  refine ⟨?_, ?_⟩
  · intro g h1 h2
    set t := (g - g₁) / (g₂ - g₁)
    have ht0 : 0 ≤ t := div_nonneg (by linarith) (by linarith)
    have ht1 : t ≤ 1 := (div_le_one (by linarith)).mpr (by linarith)
    have hcomb : (1 - t) * g₁ + t * g₂ = g := by
      dsimp [t]; field_simp [(sub_pos.mpr h12).ne']; ring
    have hsec := hconc.2 (Set.mem_Ici.mpr hg₁) (Set.mem_Ici.mpr hg₂) (by linarith : 0 ≤ 1 - t) ht0
      (by ring : (1 - t) + t = 1)
    simp only [smul_eq_mul] at hsec
    rw [hcomb] at hsec
    have hlin : L₁ + (L₂ - L₁) * t = (1 - t) * L₁ + t * L₂ := by ring
    rw [hlin]
    nlinarith
  · intro g hg
    have hg0 : 0 ≤ g := le_trans hg₂ hg
    exact le_trans hL₂ (hmono (Set.mem_Ici.mpr hg₂) (Set.mem_Ici.mpr hg0) hg)

/-- Bogoliubov-KMS Recession-Limit Lower Bound on Dilation Fluctuations (`k_s ≥ 4 m_s / β`):
1. The Bogoliubov recession inequality `8 m_s² / k_s ≤ 2 β m_s` forces `4 m_s / β ≤ k_s`.
2. Combining thermal Fisher-IBP `m_s (m_s + 4 g m_v) ≥ 64` with the energy ceiling
   `m_s + 3 g m_v ≤ E_ub` yields `m_s² - 4 E_ub m_s + 192 ≤ 0`, forcing `4 √3 ≤ E_ub` and
   `2 E_ub - √(4 E_ub² - 192) ≤ m_s`. -/
theorem bogoliubov_recession_limit_ks_bound (β g m_s m_v k_s E_ub : ℝ)
    (hβ : 0 < β) (hms : 0 < m_s) (hks : 0 < k_s)
    (hrec : 8 * m_s ^ 2 / k_s ≤ 2 * β * m_s)
    (hibp : 64 ≤ m_s * (m_s + 4 * g * m_v))
    (hen : m_s + 3 * g * m_v ≤ E_ub) :
    4 * m_s / β ≤ k_s ∧
    m_s ^ 2 - 4 * E_ub * m_s + 192 ≤ 0 ∧
    192 ≤ 4 * E_ub ^ 2 ∧
    2 * E_ub - Real.sqrt (4 * E_ub ^ 2 - 192) ≤ m_s := by
  have hks_lb : 4 * m_s / β ≤ k_s := by
    rw [div_le_iff₀ hks] at hrec
    rw [div_le_iff₀ hβ]
    nlinarith
  have hquad : m_s ^ 2 - 4 * E_ub * m_s + 192 ≤ 0 := by
    have hmv : 4 * g * m_v ≤ (4 / 3 : ℝ) * (E_ub - m_s) := by linarith
    have hmul : m_s * (m_s + 4 * g * m_v) ≤ m_s * (m_s + (4 / 3 : ℝ) * (E_ub - m_s)) :=
      mul_le_mul_of_nonneg_left (by linarith) hms.le
    nlinarith
  have hdisc : 192 ≤ 4 * E_ub ^ 2 := by
    nlinarith [sq_nonneg (m_s - 2 * E_ub)]
  have hms_lb : 2 * E_ub - Real.sqrt (4 * E_ub ^ 2 - 192) ≤ m_s := by
    set R := Real.sqrt (4 * E_ub ^ 2 - 192)
    have hR0 : 0 ≤ R := Real.sqrt_nonneg _
    have hRsq : R ^ 2 = 4 * E_ub ^ 2 - 192 := Real.sq_sqrt (by linarith)
    have hsq_le : (m_s - 2 * E_ub) ^ 2 ≤ R ^ 2 := by nlinarith [hquad, hRsq]
    nlinarith
  exact ⟨hks_lb, hquad, hdisc, hms_lb⟩

/-! ### 5. Auxiliary-Resolvent Closure, Yukawa-Free `c₃`, Drude Immunity, TM & Dirac Comb -/

/-- `O(1)`-Word-Length Auxiliary-Resolvent Linear Closure and First-Resolvent Identity:
for any linear endomorphism `L` (`ad_H`) and distinct positive shifts `μ₁ ≠ μ₂`, the auxiliary
Hermitian pairs `(Y_j, Z_j)` satisfying `L(Y_j) = -i Z_j` and `L(Z_j) = i (O - μ_j² Y_j)` obey
`(L² + μ_j² I)(Y_j) = O` and the exact partial-fraction commutator relation
`(μ₂² - μ₁²) (L² + μ₁²)(L² + μ₂²)`-resolvent identity `(Y₁ - Y₂) = (μ₂² - μ₁²) Y₁₂`. -/
theorem aux_resolvent_linear_closure {V : Type*} [AddCommGroup V] [Module ℂ V]
    (L : V →ₗ[ℂ] V) (O Y₁ Z₁ Y₂ Z₂ : V) (μ₁ μ₂ : ℂ)
    (hY₁ : L Y₁ = -Complex.I • Z₁) (hZ₁ : L Z₁ = Complex.I • (O - (μ₁ ^ 2) • Y₁))
    (hY₂ : L Y₂ = -Complex.I • Z₂) (hZ₂ : L Z₂ = Complex.I • (O - (μ₂ ^ 2) • Y₂)) :
    L (L Y₁) + (μ₁ ^ 2) • Y₁ = O ∧
    L (L Y₂) + (μ₂ ^ 2) • Y₂ = O ∧
    L (L (Y₁ - Y₂)) + (μ₁ ^ 2) • (Y₁ - Y₂) = (μ₂ ^ 2 - μ₁ ^ 2) • Y₂ := by
  have h1 : L (L Y₁) + (μ₁ ^ 2) • Y₁ = O := by
    rw [hY₁, map_smul, hZ₁, smul_smul]
    have hI : (-Complex.I) * Complex.I = 1 := by
      rw [neg_mul, Complex.I_mul_I, neg_neg]
    rw [hI, one_smul, sub_add_cancel]
  have h2 : L (L Y₂) + (μ₂ ^ 2) • Y₂ = O := by
    rw [hY₂, map_smul, hZ₂, smul_smul]
    have hI : (-Complex.I) * Complex.I = 1 := by
      rw [neg_mul, Complex.I_mul_I, neg_neg]
    rw [hI, one_smul, sub_add_cancel]
  refine ⟨h1, h2, ?_⟩
  rw [map_sub, map_sub, smul_sub]
  have hLL1 : L (L Y₁) = O - (μ₁ ^ 2) • Y₁ := eq_sub_of_add_eq h1
  have hLL2 : L (L Y₂) = O - (μ₂ ^ 2) • Y₂ := eq_sub_of_add_eq h2
  rw [hLL1, hLL2, sub_smul]
  abel

/-- 16-Supercharge BFSS Exact Finite-`N` Yukawa-Free `c₃ = 8 λ m₀` Matrix-Commutator Theorem:
1. Affine-linear Yukawa second-derivative vanishing: `∂²/∂x² (a₀ + a₁ x) = 0` (so `V_Yuk` makes
   zero contribution to the double commutator `[P_{1,a}, [H_BFSS, P_{1,a}]]`),
2. Exact finite-`N` `U(N)`/`SU(N)` commutator Casimir identity on arbitrary `Matrix ι ι ℂ`:
   `∑_{i,j} ‖[E_{ij}, X]‖_F² = 2 · card(ι) · ‖X‖_F² - 2 |Tr X|²` (vanishing trace removes the
   `-2 |Tr X|²` term identically),
3. Consequently, for EVERY `N = card(ι) ≥ 2`, EVERY coupling `λ ∈ ℝ`, and EVERY 8-tuple of
   transverse traceless matrices `X : Fin 8 → Matrix ι ι ℂ`, the averaged Yang-Mills double
   commutator `c₃ = (λ / (2 N (N² - 1))) ∑_{J : Fin 8} ∑_{i,j} ‖[E_{ij}, X J]‖_F²` equals
   `8 λ m₀` identically (where `m₀ = (1 / (8 (N² - 1))) ∑_J ‖X J‖_F²`), with ZERO `1/N` correction. -/
theorem bfss_yukawa_free_c3_identity {ι : Type*} [Fintype ι] [DecidableEq ι]
    (hN : 2 ≤ Fintype.card ι) (lam : ℝ) (X : Fin 8 → Matrix ι ι ℂ)
    (htr : ∀ J : Fin 8, (X J).trace = 0) :
    let E : ι → ι → Matrix ι ι ℂ := fun i j => Matrix.of fun a b => if a = i ∧ b = j then 1 else 0
    (∀ a₀ a₁ x : ℝ, deriv (deriv (fun t : ℝ => a₀ + a₁ * t)) x = 0) ∧
    (∀ M : Matrix ι ι ℂ,
      (∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι,
        Complex.normSq ((E i j * M - M * E i j) p q)) =
      2 * (Fintype.card ι : ℝ) * (∑ p : ι, ∑ q : ι, Complex.normSq (M p q)) -
        2 * Complex.normSq M.trace) ∧
    (let N : ℝ := (Fintype.card ι : ℝ)
     let m₀ : ℝ := (∑ J : Fin 8, ∑ p : ι, ∑ q : ι, Complex.normSq (X J p q)) / (8 * (N ^ 2 - 1))
     (lam / (2 * N * (N ^ 2 - 1))) *
       (∑ J : Fin 8, ∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι,
         Complex.normSq ((E i j * X J - X J * E i j) p q)) =
       8 * lam * m₀) := by
  intro E
  have hyuk : ∀ a₀ a₁ x : ℝ, deriv (deriv (fun t : ℝ => a₀ + a₁ * t)) x = 0 := by
    intro a₀ a₁ x
    have hd1 : ∀ t : ℝ, HasDerivAt (fun u : ℝ => a₀ + a₁ * u) a₁ t := by
      intro t
      have h := (hasDerivAt_const t a₀).fun_add ((hasDerivAt_id' t).const_mul a₁)
      have hv : 0 + a₁ * 1 = a₁ := by ring
      rwa [hv] at h
    have hfun : deriv (fun u : ℝ => a₀ + a₁ * u) = fun _ : ℝ => a₁ := by
      funext t; exact (hd1 t).deriv
    rw [hfun]
    exact deriv_const x a₁
  have hcas : ∀ M : Matrix ι ι ℂ,
      (∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι,
        Complex.normSq ((E i j * M - M * E i j) p q)) =
      2 * (Fintype.card ι : ℝ) * (∑ p : ι, ∑ q : ι, Complex.normSq (M p q)) -
        2 * Complex.normSq M.trace := by
    intro M
    have hent : ∀ i j p q : ι,
        (E i j * M - M * E i j) p q =
          (if p = i then M j q else 0) - (if q = j then M p i else 0) := by
      intro i j p q
      dsimp only [E]
      simp only [Matrix.sub_apply, Matrix.mul_apply, Matrix.of_apply]
      congr 1
      · by_cases hpi : p = i
        · subst hpi
          simp [Finset.sum_ite_eq']
        · simp [hpi]
      · by_cases hqj : q = j
        · subst hqj
          simp [Finset.sum_ite_eq']
        · simp [hqj]
    have hns_sub : ∀ z w : ℂ, Complex.normSq (z - w) =
        Complex.normSq z + Complex.normSq w - 2 * (z * starRingEnd ℂ w).re := by
      intro z w
      simp [Complex.normSq_apply]
      ring
    simp_rw [hent, hns_sub, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    have h1 : (∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι, Complex.normSq (if p = i then M j q else 0)) =
        (Fintype.card ι : ℝ) * (∑ p : ι, ∑ q : ι, Complex.normSq (M p q)) := by
      have hinner : ∀ i j : ι,
          (∑ p : ι, ∑ q : ι, Complex.normSq (if p = i then M j q else 0)) =
          ∑ q : ι, Complex.normSq (M j q) := by
        intro i j
        rw [Finset.sum_eq_single i]
        · simp
        · intro p _ hpi; simp [hpi]
        · intro hi; exact absurd (Finset.mem_univ i) hi
      simp_rw [hinner, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    have h2 : (∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι, Complex.normSq (if q = j then M p i else 0)) =
        (Fintype.card ι : ℝ) * (∑ p : ι, ∑ q : ι, Complex.normSq (M p q)) := by
      have hinner : ∀ i j : ι,
          (∑ p : ι, ∑ q : ι, Complex.normSq (if q = j then M p i else 0)) =
          ∑ p : ι, Complex.normSq (M p i) := by
        intro i j
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [Finset.sum_eq_single j]
        · simp
        · intro q _ hqj; simp [hqj]
        · intro hj; exact absurd (Finset.mem_univ j) hj
      simp_rw [hinner, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      rw [← Finset.mul_sum, Finset.sum_comm]
    have h3 : (∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι,
        2 * (((if p = i then M j q else 0) * starRingEnd ℂ (if q = j then M p i else 0)).re)) =
        2 * Complex.normSq M.trace := by
      have hinner : ∀ i j : ι,
          (∑ p : ι, ∑ q : ι,
            2 * (((if p = i then M j q else 0) * starRingEnd ℂ (if q = j then M p i else 0)).re)) =
          2 * (M j j * starRingEnd ℂ (M i i)).re := by
        intro i j
        rw [Finset.sum_eq_single i]
        · rw [Finset.sum_eq_single j]
          · simp
          · intro q _ hqj; simp [hqj]
          · intro hj; exact absurd (Finset.mem_univ j) hj
        · intro p _ hpi; refine Finset.sum_eq_zero fun q _ => by simp [hpi]
        · intro hi; exact absurd (Finset.mem_univ i) hi
      simp_rw [hinner, ← Finset.mul_sum]
      congr 1
      have hprod : (∑ i : ι, ∑ j : ι, (M j j * starRingEnd ℂ (M i i)).re) =
          ((∑ j : ι, M j j) * starRingEnd ℂ (∑ i : ι, M i i)).re := by
        rw [map_sum, Finset.sum_mul, Complex.re_sum]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Finset.mul_sum, Complex.re_sum]
      rw [hprod]
      have htr_eq : M.trace = ∑ i : ι, M i i := rfl
      rw [← htr_eq, Complex.mul_conj, Complex.ofReal_re]
    rw [h1, h2, h3]
    ring
  refine ⟨hyuk, hcas, ?_⟩
  intro N m₀
  have hN2 : (2 : ℝ) ≤ N := by
    dsimp only [N]
    exact_mod_cast hN
  have hN_ne : N ≠ 0 := by linarith
  have hN2_ne : N ^ 2 - 1 ≠ 0 := by nlinarith
  have hsum : (∑ J : Fin 8, ∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι,
      Complex.normSq ((E i j * X J - X J * E i j) p q)) =
      2 * N * (∑ J : Fin 8, ∑ p : ι, ∑ q : ι, Complex.normSq (X J p q)) := by
    have hterm : ∀ J : Fin 8,
        (∑ i : ι, ∑ j : ι, ∑ p : ι, ∑ q : ι,
          Complex.normSq ((E i j * X J - X J * E i j) p q)) =
        2 * N * (∑ p : ι, ∑ q : ι, Complex.normSq (X J p q)) := by
      intro J
      rw [hcas (X J), htr J, map_zero]
      dsimp only [N]; ring
    simp_rw [hterm, ← Finset.mul_sum]
  rw [hsum]
  dsimp only [m₀]
  field_simp [hN_ne, hN2_ne]

/-- Drude-Weight Matsubara Immunity Dichotomy with Exact KMS Weight `ω tanh(β ω / 2)`:
for any inverse temperature `β > 0`, positive zero-frequency Drude weight `w₀ > 0`, and
finite regular spectral atoms `(ω_k, c_k)` (`c_k ≥ 0`):
1. The symmetric resolvent `r(μ) = w₀ / μ² + ∑ c_k / (ω_k² + μ²)` diverges to `+∞` as `μ → 0⁺`,
2. Because the KMS weight `ω * tanh(β ω / 2)` vanishes at `ω = 0` and satisfies
   `0 ≤ ω * tanh(β ω / 2) ≤ (β / 2) * ω²` for every `ω ∈ ℝ`, the Matsubara/retarded
   resolvent `q(μ) = w₀ * (0 * tanh(β·0/2)) / (0² + μ²) + ∑ c_k * (ω_k * tanh(β ω_k / 2)) / (ω_k² + μ²)`
   is identically independent of `w₀`, nonnegative, and uniformly bounded by `(β / 2) * ∑ c_k`
   for ALL `μ > 0`. -/
theorem drude_weight_matsubara_immunity {ι : Type*} (s : Finset ι)
    (β w₀ : ℝ) (c ω : ι → ℝ) (hβ : 0 < β) (hw₀ : 0 < w₀) (hc : ∀ k ∈ s, 0 ≤ c k) :
    Tendsto (fun μ : ℝ => w₀ / μ ^ 2 + ∑ k ∈ s, c k / (ω k ^ 2 + μ ^ 2))
      (nhdsWithin 0 (Set.Ioi 0)) atTop ∧
    (∀ μ : ℝ, 0 < μ →
      w₀ * (0 * Real.tanh (β * 0 / 2)) / (0 ^ 2 + μ ^ 2) +
        ∑ k ∈ s, c k * (ω k * Real.tanh (β * ω k / 2)) / (ω k ^ 2 + μ ^ 2) =
        ∑ k ∈ s, c k * (ω k * Real.tanh (β * ω k / 2)) / (ω k ^ 2 + μ ^ 2) ∧
      0 ≤ ∑ k ∈ s, c k * (ω k * Real.tanh (β * ω k / 2)) / (ω k ^ 2 + μ ^ 2) ∧
      ∑ k ∈ s, c k * (ω k * Real.tanh (β * ω k / 2)) / (ω k ^ 2 + μ ^ 2) ≤
        (β / 2) * ∑ k ∈ s, c k) := by
  have hsinh_nn : ∀ u : ℝ, 0 ≤ u → 0 ≤ Real.sinh u := by
    intro u hu
    rw [Real.sinh_eq]
    have hexp : Real.exp (-u) ≤ Real.exp u := Real.exp_le_exp.mpr (by linarith)
    linarith
  have htanh_le_self : ∀ u : ℝ, 0 ≤ u → Real.tanh u ≤ u := by
    intro u hu
    let f : ℝ → ℝ := fun x =>
      x * (Real.exp x + Real.exp (-x)) - (Real.exp x - Real.exp (-x))
    have hmono : MonotoneOn f (Set.Ici 0) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
      · exact ((continuous_id.mul
          (Real.continuous_exp.add (Real.continuous_exp.comp continuous_neg))).sub
          (Real.continuous_exp.sub (Real.continuous_exp.comp continuous_neg))).continuousOn
      · exact ((differentiable_id.mul
          (Real.differentiable_exp.add (Real.differentiable_exp.comp differentiable_neg))).sub
          (Real.differentiable_exp.sub (Real.differentiable_exp.comp differentiable_neg))).differentiableOn
      · intro x hx
        have hx0 : 0 ≤ x := le_of_lt (by simpa [interior_Ici] using hx)
        have hexp_neg : HasDerivAt (fun t : ℝ => Real.exp (-t)) (Real.exp (-x) * (-1)) x :=
          (hasDerivAt_neg x).exp
        have h1 : HasDerivAt (fun t : ℝ => t * (Real.exp t + Real.exp (-t)))
            (1 * (Real.exp x + Real.exp (-x)) + x * (Real.exp x + Real.exp (-x) * (-1))) x :=
          (hasDerivAt_id x).mul ((Real.hasDerivAt_exp x).add hexp_neg)
        have h2 : HasDerivAt (fun t : ℝ => Real.exp t - Real.exp (-t))
            (Real.exp x - Real.exp (-x) * (-1)) x :=
          (Real.hasDerivAt_exp x).sub hexp_neg
        have hd : HasDerivAt f (x * (Real.exp x - Real.exp (-x))) x := by
          have hsub := h1.sub h2
          convert hsub using 1
          ring
        rw [hd.deriv]
        have hexp : Real.exp (-x) ≤ Real.exp x := Real.exp_le_exp.mpr (by linarith)
        exact mul_nonneg hx0 (sub_nonneg.mpr hexp)
    have hf0 : f 0 ≤ f u := hmono (Set.mem_Ici.mpr le_rfl) hu hu
    have hsinh_le : Real.sinh u ≤ u * Real.cosh u := by
      rw [Real.sinh_eq, Real.cosh_eq]
      dsimp [f] at hf0
      simp only [zero_mul, neg_zero, Real.exp_zero, sub_self] at hf0
      linarith
    rw [Real.tanh_eq_sinh_div_cosh]
    exact (div_le_iff₀ (Real.cosh_pos u)).mpr hsinh_le
  have hkms_bounds : ∀ x : ℝ, 0 ≤ x * Real.tanh (β * x / 2) ∧
      x * Real.tanh (β * x / 2) ≤ (β / 2) * x ^ 2 := by
    intro x
    by_cases hx : 0 ≤ x
    · have hu : 0 ≤ β * x / 2 := by positivity
      have ht0 : 0 ≤ Real.tanh (β * x / 2) := by
        rw [Real.tanh_eq_sinh_div_cosh]
        exact div_nonneg (hsinh_nn _ hu) (Real.cosh_pos _).le
      refine ⟨mul_nonneg hx ht0, ?_⟩
      have h1 := mul_le_mul_of_nonneg_left (htanh_le_self (β * x / 2) hu) hx
      linarith
    · have hnx : 0 ≤ -x := by linarith
      have hu : 0 ≤ β * (-x) / 2 := by positivity
      have hneg : x * Real.tanh (β * x / 2) = (-x) * Real.tanh (β * (-x) / 2) := by
        have harg : β * x / 2 = -(β * (-x) / 2) := by ring
        rw [harg, Real.tanh_neg]
        ring
      rw [hneg]
      have ht0 : 0 ≤ Real.tanh (β * (-x) / 2) := by
        rw [Real.tanh_eq_sinh_div_cosh]
        exact div_nonneg (hsinh_nn _ hu) (Real.cosh_pos _).le
      refine ⟨mul_nonneg hnx ht0, ?_⟩
      have h1 := mul_le_mul_of_nonneg_left (htanh_le_self (β * (-x) / 2) hu) hnx
      nlinarith
  refine ⟨?_, ?_⟩
  · have hlb : ∀ μ ∈ Set.Ioi (0 : ℝ), w₀ / μ ^ 2 ≤
        w₀ / μ ^ 2 + ∑ k ∈ s, c k / (ω k ^ 2 + μ ^ 2) := by
      intro μ hμ
      have hμ0 : 0 < μ := hμ
      have hsum_nn : 0 ≤ ∑ k ∈ s, c k / (ω k ^ 2 + μ ^ 2) :=
        Finset.sum_nonneg fun k hk => div_nonneg (hc k hk) (by positivity)
      linarith
    have hsq : Tendsto (fun μ : ℝ => μ ^ 2) (nhdsWithin 0 (Set.Ioi 0)) (nhdsWithin 0 (Set.Ioi 0)) := by
      refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _ ?_ ?_
      · have hcont : Continuous (fun μ : ℝ => μ ^ 2) := by fun_prop
        simpa using (hcont.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
      · filter_upwards [self_mem_nhdsWithin] with μ hμ
        exact sq_pos_of_pos (Set.mem_Ioi.mp hμ)
    have hinv : Tendsto (fun μ : ℝ => w₀ / μ ^ 2) (nhdsWithin 0 (Set.Ioi 0)) atTop := by
      simpa [div_eq_mul_inv] using (tendsto_inv_nhdsGT_zero.comp hsq).const_mul_atTop hw₀
    exact tendsto_atTop_mono' _ (by filter_upwards [self_mem_nhdsWithin] with μ hμ; exact hlb μ hμ) hinv
  · intro μ hμ
    refine ⟨by simp, ?_, ?_⟩
    · exact Finset.sum_nonneg fun k hk =>
        div_nonneg (mul_nonneg (hc k hk) (hkms_bounds (ω k)).1) (by positivity)
    · rw [Finset.mul_sum]
      apply Finset.sum_le_sum
      intro k hk
      have hden : 0 < ω k ^ 2 + μ ^ 2 := by positivity
      rw [div_le_iff₀ hden]
      have hck : 0 ≤ c k := hc k hk
      have hkb := (hkms_bounds (ω k)).2
      have hstep : c k * (ω k * Real.tanh (β * ω k / 2)) ≤ c k * ((β / 2) * ω k ^ 2) :=
        mul_le_mul_of_nonneg_left hkb hck
      nlinarith [sq_nonneg μ, mul_nonneg (by positivity : (0 : ℝ) ≤ β / 2) hck]

/-- Blaschke product `B_K(z) = ∏_{j < K} (z - i μ_j) / (z + i μ_j)` on the upper half-plane. -/
noncomputable def tmBlaschke (μ : ℕ → ℝ) (K : ℕ) (z : ℂ) : ℂ :=
  ∏ j ∈ Finset.range K, (z - Complex.I * (μ j : ℂ)) / (z + Complex.I * (μ j : ℂ))

/-- Orthonormal Takenaka-Malmquist rational basis function `φ_k(z)` with real positive shifts `μ_j`. -/
noncomputable def tmBasis (μ : ℕ → ℝ) (k : ℕ) (z : ℂ) : ℂ :=
  ((Real.sqrt (μ k / Real.pi) : ℝ) : ℂ) / (z + Complex.I * (μ k : ℂ)) * tmBlaschke μ k z

/-- Takenaka-Malmquist Christoffel-Darboux Reproducing-Kernel Identity (proved by induction on `K`):
for EVERY `K : ℕ`, EVERY sequence of positive shifts `μ_j > 0`, and EVERY `z, w ∈ ℂ` away from
the poles (`z + i μ_j ≠ 0` and `w + i μ_j ≠ 0`),
`(-2 π i)(z - conj w) ∑_{k < K} φ_k(z) conj(φ_k(w)) = 1 - B_K(z) conj(B_K(w))`. -/
theorem takenaka_malmquist_christoffel_darboux (μ : ℕ → ℝ) (K : ℕ) (z w : ℂ)
    (hμ : ∀ j < K, 0 < μ j)
    (hz : ∀ j < K, z + Complex.I * (μ j : ℂ) ≠ 0)
    (hw : ∀ j < K, w + Complex.I * (μ j : ℂ) ≠ 0) :
    (-2 * (Real.pi : ℂ) * Complex.I) * (z - starRingEnd ℂ w) *
      ∑ k ∈ Finset.range K, tmBasis μ k z * starRingEnd ℂ (tmBasis μ k w) =
    1 - tmBlaschke μ K z * starRingEnd ℂ (tmBlaschke μ K w) := by
  induction K with
  | zero =>
      simp [tmBlaschke]
  | succ n ih =>
      have ih' := ih (fun j hj => hμ j (Nat.lt_succ_of_lt hj))
        (fun j hj => hz j (Nat.lt_succ_of_lt hj))
        (fun j hj => hw j (Nat.lt_succ_of_lt hj))
      rw [Finset.sum_range_succ, mul_add, ih']
      unfold tmBlaschke
      rw [Finset.prod_range_succ, Finset.prod_range_succ, map_mul]
      unfold tmBasis tmBlaschke
      set Bz := ∏ j ∈ Finset.range n, (z - Complex.I * (μ j : ℂ)) / (z + Complex.I * (μ j : ℂ))
      set Bw := ∏ j ∈ Finset.range n, (w - Complex.I * (μ j : ℂ)) / (w + Complex.I * (μ j : ℂ))
      have hμn : 0 < μ n := hμ n (Nat.lt_succ_self n)
      have hzn : z + Complex.I * (μ n : ℂ) ≠ 0 := hz n (Nat.lt_succ_self n)
      have hwn : w + Complex.I * (μ n : ℂ) ≠ 0 := hw n (Nat.lt_succ_self n)
      have hwn_conj : starRingEnd ℂ w - Complex.I * (μ n : ℂ) ≠ 0 := by
        have h : starRingEnd ℂ (w + Complex.I * (μ n : ℂ)) = starRingEnd ℂ w - Complex.I * (μ n : ℂ) := by
          simp [map_add, map_mul, Complex.conj_I, Complex.conj_ofReal]; ring
        rw [← h]
        exact (map_ne_zero (starRingEnd ℂ)).mpr hwn
      have hrt_sq : ((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) * ((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) =
          ((μ n : ℂ) / (Real.pi : ℂ)) := by
        rw [← Complex.ofReal_mul, Real.mul_self_sqrt (by positivity), Complex.ofReal_div]
      have hconj_phi : starRingEnd ℂ (((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) /
          (w + Complex.I * (μ n : ℂ)) * Bw) =
          ((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) / (starRingEnd ℂ w - Complex.I * (μ n : ℂ)) *
            starRingEnd ℂ Bw := by
        simp only [map_mul, map_div₀, map_add, Complex.conj_ofReal, Complex.conj_I]
        ring
      have hconj_step : starRingEnd ℂ ((w - Complex.I * (μ n : ℂ)) / (w + Complex.I * (μ n : ℂ))) =
          (starRingEnd ℂ w + Complex.I * (μ n : ℂ)) / (starRingEnd ℂ w - Complex.I * (μ n : ℂ)) := by
        simp only [map_div₀, map_sub, map_add, map_mul, Complex.conj_ofReal, Complex.conj_I]
        ring
      rw [hconj_phi, hconj_step]
      have hpi_ne : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
      have hfactor :
          (-2 * (Real.pi : ℂ) * Complex.I) * (z - starRingEnd ℂ w) *
            (((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) / (z + Complex.I * (μ n : ℂ)) * Bz *
              (((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) / (starRingEnd ℂ w - Complex.I * (μ n : ℂ)) *
                starRingEnd ℂ Bw)) =
          Bz * starRingEnd ℂ Bw *
            (1 - (z - Complex.I * (μ n : ℂ)) / (z + Complex.I * (μ n : ℂ)) *
              ((starRingEnd ℂ w + Complex.I * (μ n : ℂ)) /
                (starRingEnd ℂ w - Complex.I * (μ n : ℂ)))) := by
        have hstep : (-2 * (Real.pi : ℂ) * Complex.I) * (z - starRingEnd ℂ w) *
            (((μ n : ℂ) / (Real.pi : ℂ)) /
              ((z + Complex.I * (μ n : ℂ)) * (starRingEnd ℂ w - Complex.I * (μ n : ℂ)))) =
            1 - (z - Complex.I * (μ n : ℂ)) / (z + Complex.I * (μ n : ℂ)) *
              ((starRingEnd ℂ w + Complex.I * (μ n : ℂ)) /
                (starRingEnd ℂ w - Complex.I * (μ n : ℂ))) := by
          field_simp [hpi_ne, hzn, hwn_conj]
          ring
        calc (-2 * (Real.pi : ℂ) * Complex.I) * (z - starRingEnd ℂ w) *
              (((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) / (z + Complex.I * (μ n : ℂ)) * Bz *
                (((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) / (starRingEnd ℂ w - Complex.I * (μ n : ℂ)) *
                  starRingEnd ℂ Bw))
            = Bz * starRingEnd ℂ Bw *
                ((-2 * (Real.pi : ℂ) * Complex.I) * (z - starRingEnd ℂ w) *
                  ((((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ) * ((Real.sqrt (μ n / Real.pi) : ℝ) : ℂ)) /
                    ((z + Complex.I * (μ n : ℂ)) * (starRingEnd ℂ w - Complex.I * (μ n : ℂ))))) := by
                field_simp [hzn, hwn_conj]
          _ = Bz * starRingEnd ℂ Bw *
                ((-2 * (Real.pi : ℂ) * Complex.I) * (z - starRingEnd ℂ w) *
                  (((μ n : ℂ) / (Real.pi : ℂ)) /
                    ((z + Complex.I * (μ n : ℂ)) * (starRingEnd ℂ w - Complex.I * (μ n : ℂ))))) := by
                rw [hrt_sq]
          _ = Bz * starRingEnd ℂ Bw *
                (1 - (z - Complex.I * (μ n : ℂ)) / (z + Complex.I * (μ n : ℂ)) *
                  ((starRingEnd ℂ w + Complex.I * (μ n : ℂ)) /
                    (starRingEnd ℂ w - Complex.I * (μ n : ℂ)))) := by
                rw [hstep]
      rw [hfactor]
      ring

/-- Exact Poisson-Lorentzian Dirac-Comb Aliasing Discrepancy & Logarithmic Information Horizon:
for Lorentzian half-width `Δ > 0`, shift `μ > Δ`, and real-time horizon `t > 0`, the relative
resolvent discrepancy between the unshifted aliasing Dirac comb and the true continuum satisfies:
1. Exact hyperbolic-to-exponential identity
   `δ_rel = (2 Δ / (μ - Δ)) * (e^{-Δ t} - e^{-μ t}) / ((1 + e^{-Δ t})(1 - e^{-μ t})) > 0`,
2. Strict exponential upper bound `δ_rel ≤ (2 Δ / (μ - Δ)) * e^{-Δ t} / (1 - e^{-μ t})`,
   enforcing the universal logarithmic information ceiling `t_max^{info}(ε) = O(Δ⁻¹ ln(1/ε))`. -/
theorem poisson_dirac_comb_log_horizon_bound (Δ μ t : ℝ)
    (hΔ : 0 < Δ) (hμ : Δ < μ) (ht : 0 < t) :
    let eΔ := Real.exp (-(Δ * t))
    let eμ := Real.exp (-(μ * t))
    let r_true := 1 / (μ * (μ + Δ))
    let r_comb := (1 / (μ ^ 2 - Δ ^ 2)) *
      (1 - (Δ / μ) * (((1 + eμ) / (1 - eμ)) / ((1 + eΔ) / (1 - eΔ))))
    (r_comb - r_true) / r_true =
      (2 * Δ / (μ - Δ)) * (eΔ - eμ) / ((1 + eΔ) * (1 - eμ)) ∧
    0 < (r_comb - r_true) / r_true ∧
    (r_comb - r_true) / r_true ≤ (2 * Δ / (μ - Δ)) * eΔ / (1 - eμ) := by
  intro eΔ eμ r_true r_comb
  have hμ0 : 0 < μ := lt_trans hΔ hμ
  have heΔ_pos : 0 < eΔ := Real.exp_pos _
  have heμ_pos : 0 < eμ := Real.exp_pos _
  have heΔ_lt1 : eΔ < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
  have heμ_lt1 : eμ < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
  have heμ_lt_eΔ : eμ < eΔ := Real.exp_lt_exp.mpr (by nlinarith)
  have h1 : 1 - eΔ ≠ 0 := by linarith
  have h2 : 1 - eμ ≠ 0 := by linarith
  have h3 : 1 + eΔ ≠ 0 := by linarith
  have hmd : μ - Δ ≠ 0 := by linarith
  have hmp : μ + Δ ≠ 0 := by linarith
  have hsq_ne : μ ^ 2 - Δ ^ 2 ≠ 0 := by
    have : μ ^ 2 - Δ ^ 2 = (μ - Δ) * (μ + Δ) := by ring
    rw [this]; exact mul_ne_zero hmd hmp
  have hid : (r_comb - r_true) / r_true =
      (2 * Δ / (μ - Δ)) * (eΔ - eμ) / ((1 + eΔ) * (1 - eμ)) := by
    dsimp [r_comb, r_true]
    field_simp [hμ0.ne', h1, h2, h3, hmd, hmp, hsq_ne]
    ring
  refine ⟨hid, ?_, ?_⟩
  · rw [hid]
    have hnum : 0 < 2 * Δ / (μ - Δ) * (eΔ - eμ) := by
      have : 0 < μ - Δ := by linarith
      have : 0 < eΔ - eμ := by linarith
      positivity
    have hden : 0 < (1 + eΔ) * (1 - eμ) := mul_pos (by linarith) (by linarith)
    exact div_pos hnum hden
  · rw [hid]
    have hcoef : 0 < 2 * Δ / (μ - Δ) := div_pos (by linarith) (by linarith)
    have hden1 : 0 < 1 - eμ := by linarith
    have hden2 : 1 < 1 + eΔ := by linarith
    have hstep1 : (2 * Δ / (μ - Δ)) * (eΔ - eμ) / ((1 + eΔ) * (1 - eμ)) ≤
        (2 * Δ / (μ - Δ)) * eΔ / ((1 + eΔ) * (1 - eμ)) := by
      apply div_le_div_of_nonneg_right _ (mul_nonneg (by linarith) hden1.le)
      nlinarith
    have hstep2 : (2 * Δ / (μ - Δ)) * eΔ / ((1 + eΔ) * (1 - eμ)) ≤
        (2 * Δ / (μ - Δ)) * eΔ / (1 - eμ) := by
      apply div_le_div_of_nonneg_left (by positivity) hden1
      nlinarith
    exact le_trans hstep1 hstep2

/-- Kubo-Ando / Effros Non-Unitary Congruence Invariance (Biconditional under Invertibility)
of Positive Semidefiniteness and Positive Definiteness:
for ANY matrix `T : Matrix ι ι ℂ` (even strongly non-unitary Takenaka-Malmquist preconditioning
matrices), `A ⪯ B → T A Tᴴ ⪯ T B Tᴴ`, and whenever `IsUnit T`, BOTH exact biconditionals hold:
`A ⪯ B ↔ T A Tᴴ ⪯ T B Tᴴ` and `A ≻ 0 ↔ T A Tᴴ ≻ 0`. -/
theorem kubo_ando_congruence_psd_invariance {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A B T : Matrix ι ι ℂ) :
    ((B - A).PosSemidef → (T * B * Tᴴ - T * A * Tᴴ).PosSemidef) ∧
    (IsUnit T → ((B - A).PosSemidef ↔ (T * B * Tᴴ - T * A * Tᴴ).PosSemidef)) ∧
    (IsUnit T → (A.PosDef ↔ (T * A * Tᴴ).PosDef)) := by
  have hfwd_psd : ∀ (X Y S : Matrix ι ι ℂ),
      (Y - X).PosSemidef → (S * Y * Sᴴ - S * X * Sᴴ).PosSemidef := by
    intro X Y S hYX
    have heq : S * Y * Sᴴ - S * X * Sᴴ = S * (Y - X) * Sᴴ := by
      rw [Matrix.mul_sub, Matrix.sub_mul]
    rw [heq]
    exact hYX.mul_mul_conjTranspose_same S
  have hfwd_pd : ∀ (X : Matrix ι ι ℂ) (u : (Matrix ι ι ℂ)ˣ),
      X.PosDef → ((u : Matrix ι ι ℂ) * X * (u : Matrix ι ι ℂ)ᴴ).PosDef := by
    intro X u hX
    have hinj : Function.Injective (fun v : ι → ℂ => v ᵥ* (u : Matrix ι ι ℂ)) := by
      intro v w hvw
      have hmul := congrArg (fun x : ι → ℂ => x ᵥ* (↑u⁻¹ : Matrix ι ι ℂ)) hvw
      simpa [Matrix.vecMul_vecMul] using hmul
    exact hX.mul_mul_conjTranspose_same hinj
  have hcancel : ∀ (X : Matrix ι ι ℂ) (u : (Matrix ι ι ℂ)ˣ),
      (↑u⁻¹ : Matrix ι ι ℂ) * ((u : Matrix ι ι ℂ) * X * (u : Matrix ι ι ℂ)ᴴ) *
        (↑u⁻¹ : Matrix ι ι ℂ)ᴴ = X := by
    intro X u
    have hleft : (↑u⁻¹ : Matrix ι ι ℂ) * (u : Matrix ι ι ℂ) = 1 := u.inv_mul
    have hright : (u : Matrix ι ι ℂ)ᴴ * (↑u⁻¹ : Matrix ι ι ℂ)ᴴ = 1 := by
      rw [← Matrix.conjTranspose_mul, u.inv_mul, Matrix.conjTranspose_one]
    calc (↑u⁻¹ : Matrix ι ι ℂ) * ((u : Matrix ι ι ℂ) * X * (u : Matrix ι ι ℂ)ᴴ) *
          (↑u⁻¹ : Matrix ι ι ℂ)ᴴ
        = ((↑u⁻¹ : Matrix ι ι ℂ) * (u : Matrix ι ι ℂ)) * X *
          ((u : Matrix ι ι ℂ)ᴴ * (↑u⁻¹ : Matrix ι ι ℂ)ᴴ) := by
            simp only [Matrix.mul_assoc]
      _ = 1 * X * 1 := by rw [hleft, hright]
      _ = X := by simp
  refine ⟨hfwd_psd A B T, ?_, ?_⟩
  · intro hT
    obtain ⟨u, rfl⟩ := hT
    refine ⟨hfwd_psd A B (u : Matrix ι ι ℂ), ?_⟩
    intro hcong
    have hinv := hfwd_psd ((u : Matrix ι ι ℂ) * A * (u : Matrix ι ι ℂ)ᴴ)
      ((u : Matrix ι ι ℂ) * B * (u : Matrix ι ι ℂ)ᴴ) (↑u⁻¹ : Matrix ι ι ℂ) hcong
    rwa [hcancel B u, hcancel A u] at hinv
  · intro hT
    obtain ⟨u, rfl⟩ := hT
    refine ⟨hfwd_pd A u, ?_⟩
    intro hcong
    have hinv := hfwd_pd ((u : Matrix ι ι ℂ) * A * (u : Matrix ι ι ℂ)ᴴ) u⁻¹ hcong
    rwa [hcancel A u] at hinv

/-! ### 6. Dirichlet Box Cubic Sum Rule, Matsubara Jensen/Coth Bounds, and `C²` Outward Padding -/

/-- 1D Dirichlet box `(0, π)` cubic spectral sum-rule non-vanishing and linear divergence:
1. For every integer `j ≥ 2`, the Dirichlet momentum-squared cubic weight satisfies
   `(1/2)(j² - 1)(4 j / (π (j² - 1)))² = 8 j² / (π² (j² - 1))`,
2. Every term (`j ≥ 2`) strictly exceeds the uniform positive floor `8 / π² > 0`,
3. Consequently, both the full partial sums (`j = 2, ..., M + 1`) and the even-parity subseries
   (`j = 2, 4, ..., 2 M`) grow at least linearly (`≥ M * (8 / π²)`) and diverge to `+∞` as
   `M → ∞` (ruling out any finite cubic sum-rule collapse on a Dirichlet box). -/
theorem dirichlet_1d_box_cubic_sum_rule_nonvanishing :
    let term : ℕ → ℝ := fun j => 8 * (j : ℝ) ^ 2 / (Real.pi ^ 2 * ((j : ℝ) ^ 2 - 1))
    (0 < 8 / Real.pi ^ 2) ∧
    (∀ j : ℕ, 2 ≤ j →
      (1 / 2 : ℝ) * ((j : ℝ) ^ 2 - 1) * (4 * (j : ℝ) / (Real.pi * ((j : ℝ) ^ 2 - 1))) ^ 2 =
        term j ∧
      8 / Real.pi ^ 2 < term j) ∧
    (∀ M : ℕ, (M : ℝ) * (8 / Real.pi ^ 2) ≤ ∑ k ∈ Finset.range M, term (k + 2)) ∧
    Tendsto (fun M : ℕ => ∑ k ∈ Finset.range M, term (k + 2)) atTop atTop ∧
    (∀ M : ℕ, (M : ℝ) * (8 / Real.pi ^ 2) ≤ ∑ k ∈ Finset.range M, term (2 * (k + 1))) ∧
    Tendsto (fun M : ℕ => ∑ k ∈ Finset.range M, term (2 * (k + 1))) atTop atTop := by
  intro term
  have hpi : 0 < Real.pi := Real.pi_pos
  have hfloor_pos : 0 < 8 / Real.pi ^ 2 := by positivity
  have hterm : ∀ j : ℕ, 2 ≤ j →
      (1 / 2 : ℝ) * ((j : ℝ) ^ 2 - 1) * (4 * (j : ℝ) / (Real.pi * ((j : ℝ) ^ 2 - 1))) ^ 2 =
        term j ∧
      8 / Real.pi ^ 2 < term j := by
    intro j hj
    have hjR : (2 : ℝ) ≤ (j : ℝ) := by exact_mod_cast hj
    have hden : 0 < (j : ℝ) ^ 2 - 1 := by nlinarith
    refine ⟨?_, ?_⟩
    · dsimp only [term]
      field_simp [hpi.ne', hden.ne']
      ring
    · dsimp only [term]
      have hdiff : 8 * (j : ℝ) ^ 2 / (Real.pi ^ 2 * ((j : ℝ) ^ 2 - 1)) - 8 / Real.pi ^ 2 =
          8 / (Real.pi ^ 2 * ((j : ℝ) ^ 2 - 1)) := by
        field_simp [hpi.ne', hden.ne']
        ring
      have hpos : 0 < 8 / (Real.pi ^ 2 * ((j : ℝ) ^ 2 - 1)) := by positivity
      linarith
  have hsum_all : ∀ M : ℕ, (M : ℝ) * (8 / Real.pi ^ 2) ≤ ∑ k ∈ Finset.range M, term (k + 2) := by
    intro M
    calc (M : ℝ) * (8 / Real.pi ^ 2)
        = ∑ _k ∈ Finset.range M, (8 / Real.pi ^ 2) := by simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ k ∈ Finset.range M, term (k + 2) :=
          Finset.sum_le_sum fun k _ => (hterm (k + 2) (by omega)).2.le
  have hsum_even : ∀ M : ℕ,
      (M : ℝ) * (8 / Real.pi ^ 2) ≤ ∑ k ∈ Finset.range M, term (2 * (k + 1)) := by
    intro M
    calc (M : ℝ) * (8 / Real.pi ^ 2)
        = ∑ _k ∈ Finset.range M, (8 / Real.pi ^ 2) := by simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ k ∈ Finset.range M, term (2 * (k + 1)) :=
          Finset.sum_le_sum fun k _ => (hterm (2 * (k + 1)) (by omega)).2.le
  have hlin : Tendsto (fun M : ℕ => (M : ℝ) * (8 / Real.pi ^ 2)) atTop atTop :=
    tendsto_natCast_atTop_atTop.atTop_mul_const hfloor_pos
  exact ⟨hfloor_pos, hterm, hsum_all, tendsto_atTop_mono hsum_all hlin,
    hsum_even, tendsto_atTop_mono hsum_even hlin⟩

/-- Matsubara weighted Jensen lower bound and algebraic quadratic coth upper-bound inversion:
for `T > 0`, `λ > 0`, `m > 0`, `a := (2 π T)² > 0`, and `Y := 16 λ m > 0`:
1. Convexity of `y ↦ (a + y)⁻¹` on `[0, ∞)` implies that for every finite convex distribution
   `w : ι → ℝ` (`w i ≥ 0`, `∑ w i = 1`) and nonnegative energies `y : ι → ℝ` with `∑ w i y i ≤ Y`,
   the Matsubara lower bound `L := (a + Y)⁻¹ ≤ ∑ i ∈ s, w i * (a + y i)⁻¹` holds.
2. Algebraic quadratic inversion: for every `S > 0` and `G ∈ (0, 1 / a)` satisfying
   `G / (1 - a * G) + 2 * G ≤ S`, the discriminant `D := (3 + a * S)² - 8 * a * S` obeys `8 ≤ D`,
   the closed-form upper bound `U := 2 * S / (3 + a * S + √D)` satisfies `0 < U < 1 / a` with
   exact attainment `U / (1 - a * U) + 2 * U = S`, and necessarily `G ≤ U`. -/
theorem matsubara_jensen_coth_closed_form_bounds (T lam m : ℝ)
    (hT : 0 < T) (hlam : 0 < lam) (hm : 0 < m) :
    let a : ℝ := (2 * Real.pi * T) ^ 2
    let Y : ℝ := 16 * lam * m
    (0 < a ∧ 0 < Y) ∧
    ConvexOn ℝ (Set.Ici (0 : ℝ)) (fun y : ℝ => (a + y)⁻¹) ∧
    (∀ {ι : Type*} (s : Finset ι) (w y : ι → ℝ),
      (∀ i ∈ s, 0 ≤ w i) → (∑ i ∈ s, w i = 1) →
      (∀ i ∈ s, 0 ≤ y i) → (∑ i ∈ s, w i * y i ≤ Y) →
      (a + Y)⁻¹ ≤ ∑ i ∈ s, w i * (a + y i)⁻¹) ∧
    (∀ S G : ℝ, 0 < S → 0 < G → G < 1 / a →
      G / (1 - a * G) + 2 * G ≤ S →
      let D : ℝ := (3 + a * S) ^ 2 - 8 * a * S
      let U : ℝ := 2 * S / (3 + a * S + Real.sqrt D)
      8 ≤ D ∧ 0 < U ∧ U < 1 / a ∧ U / (1 - a * U) + 2 * U = S ∧ G ≤ U) := by
  intro a Y
  have ha : 0 < a := by have := Real.pi_pos; dsimp only [a]; positivity
  have hY : 0 < Y := by dsimp only [Y]; positivity
  have hconv : ConvexOn ℝ (Set.Ici (0 : ℝ)) (fun y : ℝ => (a + y)⁻¹) := by
    refine ⟨convex_Ici 0, ?_⟩
    intro x hx y hy t₁ t₂ ht₁ ht₂ hsum
    have hx0 : 0 ≤ x := hx
    have hy0 : 0 ≤ y := hy
    have hax : 0 < a + x := by linarith
    have hay : 0 < a + y := by linarith
    have hcomb : 0 < a + (t₁ * x + t₂ * y) := by nlinarith
    simp only [smul_eq_mul]
    have hdiff :
        t₁ * (a + x)⁻¹ + t₂ * (a + y)⁻¹ - (a + (t₁ * x + t₂ * y))⁻¹ =
          t₁ * t₂ * (x - y) ^ 2 / ((a + x) * (a + y) * (a + (t₁ * x + t₂ * y))) := by
      have ht2 : t₂ = 1 - t₁ := by linarith
      rw [ht2] at hcomb ⊢
      field_simp [hax.ne', hay.ne', hcomb.ne']
      ring
    have hnn : 0 ≤ t₁ * t₂ * (x - y) ^ 2 / ((a + x) * (a + y) * (a + (t₁ * x + t₂ * y))) := by
      positivity
    linarith
  refine ⟨⟨ha, hY⟩, hconv, ?_, ?_⟩
  · intro ι s w y hw0 hw1 hy0 hmean
    have hj := hconv.map_sum_le hw0 hw1 (fun i hi => hy0 i hi)
    simp only [smul_eq_mul] at hj
    have hsum_nn : 0 ≤ ∑ i ∈ s, w i * y i :=
      Finset.sum_nonneg fun i hi => mul_nonneg (hw0 i hi) (hy0 i hi)
    have hmono : (a + Y)⁻¹ ≤ (a + ∑ i ∈ s, w i * y i)⁻¹ :=
      (inv_le_inv₀ (by linarith) (by linarith)).mpr (by linarith)
    exact le_trans hmono hj
  intro S G hS hG hGa hineq D U
  have hD_eq : D = (a * S - 1) ^ 2 + 8 := by dsimp only [D]; ring
  have hD8 : 8 ≤ D := by nlinarith [sq_nonneg (a * S - 1)]
  have hD_pos : 0 < D := by linarith
  have hrt_pos : 0 < Real.sqrt D := Real.sqrt_pos.mpr hD_pos
  have hrt_sq : Real.sqrt D ^ 2 = D := Real.sq_sqrt hD_pos.le
  have hden_pos : 0 < 3 + a * S + Real.sqrt D := by positivity
  have hU_pos : 0 < U := div_pos (by linarith) hden_pos
  have hrt_gt_abs : a * S - 1 < Real.sqrt D ∧ 1 - a * S < Real.sqrt D := by
    have hsq1 : (a * S - 1) ^ 2 < Real.sqrt D ^ 2 := by rw [hrt_sq, hD_eq]; linarith
    exact ⟨by nlinarith, by nlinarith⟩
  have hU_alt : U = (3 + a * S - Real.sqrt D) / (4 * a) := by
    dsimp only [U]
    have hprod : (3 + a * S - Real.sqrt D) * (3 + a * S + Real.sqrt D) = 8 * a * S := by
      have : (3 + a * S - Real.sqrt D) * (3 + a * S + Real.sqrt D) =
          (3 + a * S) ^ 2 - Real.sqrt D ^ 2 := by ring
      rw [this, hrt_sq]
      dsimp only [D]; ring
    field_simp [hden_pos.ne', ha.ne']
    linarith
  have hU_lt : U < 1 / a := by
    rw [hU_alt, div_lt_div_iff₀ (by positivity) ha]
    nlinarith [hrt_gt_abs.1]
  have h1maU : 0 < 1 - a * U := by
    have : a * U < 1 := by
      have := mul_lt_mul_of_pos_left hU_lt ha
      rwa [mul_one_div_cancel ha.ne'] at this
    linarith
  have hU_quad : 2 * a * U ^ 2 - (3 + a * S) * U + S = 0 := by
    rw [hU_alt]
    field_simp [ha.ne']
    have hsq : Real.sqrt D ^ 2 = (3 + a * S) ^ 2 - 8 * a * S := hrt_sq
    nlinarith [hsq]
  have hU_attain : U / (1 - a * U) + 2 * U = S := by
    have hmul : (U / (1 - a * U) + 2 * U) * (1 - a * U) = S * (1 - a * U) := by
      rw [add_mul, div_mul_cancel₀ _ h1maU.ne']
      linarith
    exact mul_right_cancel₀ h1maU.ne' hmul
  have h1maG : 0 < 1 - a * G := by
    have : a * G < 1 := by
      have := mul_lt_mul_of_pos_left hGa ha
      rwa [mul_one_div_cancel ha.ne'] at this
    linarith
  have hG_quad : 0 ≤ 2 * a * G ^ 2 - (3 + a * S) * G + S := by
    have hmul := mul_le_mul_of_nonneg_right hineq h1maG.le
    rw [add_mul, div_mul_cancel₀ _ h1maG.ne'] at hmul
    linarith
  set g_plus := (3 + a * S + Real.sqrt D) / (4 * a)
  have hg_plus_gt : 1 / a < g_plus := by
    dsimp only [g_plus]
    rw [div_lt_div_iff₀ ha (by positivity)]
    nlinarith [hrt_gt_abs.2]
  have hfact : 2 * a * G ^ 2 - (3 + a * S) * G + S = 2 * a * (G - U) * (G - g_plus) := by
    rw [hU_alt]
    dsimp only [g_plus]
    field_simp [ha.ne']
    have hsq : Real.sqrt D ^ 2 = (3 + a * S) ^ 2 - 8 * a * S := hrt_sq
    nlinarith [hsq]
  have hG_le_U : G ≤ U := by
    rw [hfact] at hG_quad
    by_contra hlt
    push Not at hlt
    have hpos1 : 0 < 2 * a * (G - U) := mul_pos (by linarith) (sub_pos.mpr hlt)
    have hneg : G - g_plus < 0 := by linarith
    have hprod_neg : 2 * a * (G - U) * (G - g_plus) < 0 := mul_neg_of_pos_of_neg hpos1 hneg
    linarith
  exact ⟨hD8, hU_pos, hU_lt, hU_attain, hG_le_U⟩

/-- Real-time `C²` parabolic outward-padding linear-interpolation soundness (via Rolle's theorem):
for any `C²` real function `G` on `[t₀, t₁]` (`t₀ < t₁`) with `|G''(t)| ≤ M_curv` (`M_curv ≥ 0`):
1. For every interior point `t ∈ (t₀, t₁)`, there exists `ξ ∈ (t₀, t₁)` with exact Hermite-Rolle
   remainder `G(t) - L_G(t) = -(G''(ξ) / 2) * (t - t₀) * (t₁ - t)`,
2. For every `t ∈ [t₀, t₁]`, `|G(t) - L_G(t)| ≤ (M_curv / 2) * (t - t₀) * (t₁ - t)`,
3. Consequently, for any certified endpoint brackets `L_a ≤ G(t₀) ≤ U_a` and `L_b ≤ G(t₁) ≤ U_b`,
   the outward-padded linear envelope satisfies
   `L_lin(t) - (M_curv / 2)(t - t₀)(t₁ - t) ≤ G(t) ≤ U_lin(t) + (M_curv / 2)(t - t₀)(t₁ - t)`
   for EVERY `t ∈ [t₀, t₁]`. -/
theorem realtime_parabolic_outward_padding_soundness (t₀ t₁ M_curv : ℝ)
    (ht : t₀ < t₁) (hM : 0 ≤ M_curv) (G G' G'' : ℝ → ℝ)
    (hG' : ∀ t ∈ Set.Icc t₀ t₁, HasDerivAt G (G' t) t)
    (hG'' : ∀ t ∈ Set.Icc t₀ t₁, HasDerivAt G' (G'' t) t)
    (hbound : ∀ t ∈ Set.Icc t₀ t₁, |G'' t| ≤ M_curv) :
    let L_G : ℝ → ℝ := fun t => G t₀ + (G t₁ - G t₀) * ((t - t₀) / (t₁ - t₀))
    (∀ t ∈ Set.Ioo t₀ t₁, ∃ ξ ∈ Set.Ioo t₀ t₁,
      G t - L_G t = -(G'' ξ / 2) * (t - t₀) * (t₁ - t)) ∧
    (∀ t ∈ Set.Icc t₀ t₁,
      |G t - L_G t| ≤ (M_curv / 2) * (t - t₀) * (t₁ - t)) ∧
    (∀ L_a U_a L_b U_b : ℝ,
      L_a ≤ G t₀ → G t₀ ≤ U_a → L_b ≤ G t₁ → G t₁ ≤ U_b →
      ∀ t ∈ Set.Icc t₀ t₁,
        let L_lin := L_a + (L_b - L_a) * ((t - t₀) / (t₁ - t₀))
        let U_lin := U_a + (U_b - U_a) * ((t - t₀) / (t₁ - t₀))
        L_lin - (M_curv / 2) * (t - t₀) * (t₁ - t) ≤ G t ∧
        G t ≤ U_lin + (M_curv / 2) * (t - t₀) * (t₁ - t)) := by
  intro L_G
  have _ : 0 ≤ M_curv := hM
  have hdt : 0 < t₁ - t₀ := sub_pos.mpr ht
  have hrem : ∀ t ∈ Set.Ioo t₀ t₁, ∃ ξ ∈ Set.Ioo t₀ t₁,
      G t - L_G t = -(G'' ξ / 2) * (t - t₀) * (t₁ - t) := by
    intro t ⟨ht0, ht1⟩
    set p : ℝ := (t - t₀) * (t₁ - t)
    have hp_pos : 0 < p := mul_pos (sub_pos.mpr ht0) (sub_pos.mpr ht1)
    set c : ℝ := (G t - L_G t) / p
    let slope : ℝ := (G t₁ - G t₀) / (t₁ - t₀)
    let φ : ℝ → ℝ := fun x => G x - L_G x - c * ((x - t₀) * (t₁ - x))
    let φ' : ℝ → ℝ := fun x => G' x - slope - c * (t₀ + t₁ - 2 * x)
    have hφ_t0 : φ t₀ = 0 := by
      dsimp only [φ, L_G]; simp
    have hφ_t : φ t = 0 := by
      dsimp only [φ, c, p]
      field_simp [hp_pos.ne']
      ring
    have hφ_t1 : φ t₁ = 0 := by
      dsimp only [φ, L_G]
      rw [div_self hdt.ne']
      ring
    have hφ_deriv : ∀ x ∈ Set.Icc t₀ t₁, HasDerivAt φ (φ' x) x := by
      intro x hx
      have hLG : HasDerivAt L_G slope x := by
        dsimp only [L_G, slope]
        have h1 : HasDerivAt (fun u : ℝ => (u - t₀) / (t₁ - t₀)) (1 / (t₁ - t₀)) x :=
          ((hasDerivAt_id x).sub_const t₀).div_const (t₁ - t₀)
        have h2 := (h1.const_mul (G t₁ - G t₀)).const_add (G t₀)
        convert h2 using 1
        ring
      have hquad : HasDerivAt (fun u : ℝ => c * ((u - t₀) * (t₁ - u)))
          (c * (t₀ + t₁ - 2 * x)) x := by
        have h1 : HasDerivAt (fun u : ℝ => u - t₀) 1 x := (hasDerivAt_id' x).sub_const t₀
        have h2 : HasDerivAt (fun u : ℝ => t₁ - u) (-1) x := by
          simpa using (hasDerivAt_const x t₁).fun_sub (hasDerivAt_id' x)
        have hprod := (h1.fun_mul h2).const_mul c
        convert hprod using 1
        ring
      have htot := ((hG' x hx).fun_sub hLG).fun_sub hquad
      exact htot
    have hφ'_deriv : ∀ x ∈ Set.Icc t₀ t₁, HasDerivAt φ' (G'' x + 2 * c) x := by
      intro x hx
      have hlin : HasDerivAt (fun u : ℝ => c * (t₀ + t₁ - 2 * u)) (-2 * c) x := by
        have h1 : HasDerivAt (fun u : ℝ => 2 * u) 2 x := by
          simpa using (hasDerivAt_id' x).const_mul (2 : ℝ)
        have h2 : HasDerivAt (fun u : ℝ => t₀ + t₁ - 2 * u) (-2) x := by
          simpa using (hasDerivAt_const x (t₀ + t₁)).fun_sub h1
        convert h2.const_mul c using 1
        ring
      have htot := ((hG'' x hx).sub_const slope).fun_sub hlin
      convert htot using 1
      ring
    have hφ_cont_L : ContinuousOn φ (Set.Icc t₀ t) := fun x hx =>
      (hφ_deriv x ⟨hx.1, le_trans hx.2 ht1.le⟩).continuousAt.continuousWithinAt
    have hφ_cont_R : ContinuousOn φ (Set.Icc t t₁) := fun x hx =>
      (hφ_deriv x ⟨le_trans ht0.le hx.1, hx.2⟩).continuousAt.continuousWithinAt
    obtain ⟨ξ₁, ⟨hξ₁_lo, hξ₁_hi⟩, hφ'1⟩ :=
      exists_hasDerivAt_eq_zero ht0 hφ_cont_L (by rw [hφ_t0, hφ_t])
        (fun x hx => hφ_deriv x ⟨hx.1.le, le_trans hx.2.le ht1.le⟩)
    obtain ⟨ξ₂, ⟨hξ₂_lo, hξ₂_hi⟩, hφ'2⟩ :=
      exists_hasDerivAt_eq_zero ht1 hφ_cont_R (by rw [hφ_t, hφ_t1])
        (fun x hx => hφ_deriv x ⟨le_trans ht0.le hx.1.le, hx.2.le⟩)
    have hξ12 : ξ₁ < ξ₂ := lt_trans hξ₁_hi hξ₂_lo
    have hφ'_cont : ContinuousOn φ' (Set.Icc ξ₁ ξ₂) := fun x hx =>
      (hφ'_deriv x ⟨le_trans hξ₁_lo.le hx.1, le_trans hx.2 hξ₂_hi.le⟩).continuousAt.continuousWithinAt
    obtain ⟨ξ, ⟨hξ_lo, hξ_hi⟩, hφ''0⟩ :=
      exists_hasDerivAt_eq_zero hξ12 hφ'_cont (by rw [hφ'1, hφ'2])
        (fun x hx => hφ'_deriv x ⟨le_trans hξ₁_lo.le hx.1.le, le_trans hx.2.le hξ₂_hi.le⟩)
    refine ⟨ξ, ⟨lt_trans hξ₁_lo hξ_lo, lt_trans hξ_hi hξ₂_hi⟩, ?_⟩
    have hc_eq : c = -(G'' ξ / 2) := by linarith
    have hGt : G t - L_G t = c * p := by
      dsimp only [c]
      exact (div_mul_cancel₀ _ hp_pos.ne').symm
    rw [hGt, hc_eq]
    dsimp only [p]
    ring
  have herr : ∀ t ∈ Set.Icc t₀ t₁, |G t - L_G t| ≤ (M_curv / 2) * (t - t₀) * (t₁ - t) := by
    intro t ⟨ht0, ht1⟩
    by_cases heq0 : t = t₀
    · subst heq0
      dsimp only [L_G]
      simp
    · by_cases heq1 : t = t₁
      · subst heq1
        dsimp only [L_G]
        rw [div_self hdt.ne']
        simp
      · have ht0' : t₀ < t := lt_of_le_of_ne ht0 (Ne.symm heq0)
        have ht1' : t < t₁ := lt_of_le_of_ne ht1 heq1
        obtain ⟨ξ, hξ_mem, hξ_eq⟩ := hrem t ⟨ht0', ht1'⟩
        rw [hξ_eq, abs_mul, abs_mul, abs_neg, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 2),
          abs_of_pos (sub_pos.mpr ht0'), abs_of_pos (sub_pos.mpr ht1')]
        have hb : |G'' ξ| ≤ M_curv := hbound ξ ⟨hξ_mem.1.le, hξ_mem.2.le⟩
        have hpos_prod : 0 ≤ (t - t₀) * (t₁ - t) :=
          mul_nonneg (sub_nonneg.mpr ht0) (sub_nonneg.mpr ht1)
        have hdiv : |G'' ξ| / 2 ≤ M_curv / 2 := by linarith
        nlinarith
  refine ⟨hrem, herr, ?_⟩
  intro L_a U_a L_b U_b hLa hUa hLb hUb t ht_mem L_lin U_lin
  set α := (t - t₀) / (t₁ - t₀)
  have hα0 : 0 ≤ α := div_nonneg (sub_nonneg.mpr ht_mem.1) hdt.le
  have hα1 : α ≤ 1 := (div_le_one hdt).mpr (by linarith [ht_mem.2])
  have hL_le : L_lin ≤ L_G t := by
    have h1 : L_lin = (1 - α) * L_a + α * L_b := by dsimp only [L_lin, α]; ring
    have h2 : L_G t = (1 - α) * G t₀ + α * G t₁ := by dsimp only [L_G, α]; ring
    rw [h1, h2]
    nlinarith
  have hU_ge : L_G t ≤ U_lin := by
    have h1 : U_lin = (1 - α) * U_a + α * U_b := by dsimp only [U_lin, α]; ring
    have h2 : L_G t = (1 - α) * G t₀ + α * G t₁ := by dsimp only [L_G, α]; ring
    rw [h1, h2]
    nlinarith
  have h_abs := abs_le.mp (herr t ht_mem)
  exact ⟨by linarith, by linarith⟩

end OSTQD_P11.GaugedSingletKMSPalais
