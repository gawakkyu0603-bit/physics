import Mathlib.Analysis.Normed.Ring.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic

/-!
# OSTQD_MATRIX_KMS_HSMI.Module3_BMFAAndPerturbative

Machine-checked algebraic, combinatorial, and analytic cores for Obstruction I (quantum BMFA
derivation), `(0+1)`D finite-loop perturbative support boundedness, and the planar 2PI sunset
ultraviolet pole identity:

1. **Quantum `ad_H` Word-Length and Term-Count Recursion**:
   In any associative normed complex algebra, the exact Leibniz derivation identity for
   `ad_H(g₁ ⋯ g_ℓ)` propagates a length-increment `+2` generator algebra (quartic potential or
   BFSS commutator `[X_I, X_J]²`) to word length `2m + 1` and `ℓ¹` coefficient-weight / term-count
   bound `c₀^m ∏_{k=0}^{m-1} (2k + 1)` at iteration `m`.
2. **BMFA Double-Factorial Moment Upper Bound and Analytic-Strip Domination**:
   Under the Bounded Master-Field Assumption `‖g‖ ≤ B` (`1 ≤ B`), the `2n`-th spectral moment
   obeys `M_{2n} ≤ B² (c₀ B²)^{2n} ∏_{k=1}^{2n} (2k - 1)`, together with the factorial ratio
   `∏_{k=1}^{2n} (2k - 1) ≤ 2^{2n} (2n)!` certifying geometric convergence in the analytic strip
   `|z| < 1 / (2 c₀ B²)` (blocking the Krein-Szego condition for strict HSMI at finite `(λ, T)`).
3. **`(0+1)`D `L`-Loop Perturbative Support Bound `[-(2L+1)m, (2L+1)m]`**:
   Exact triple-convolution support closure and strong induction proving that any `L`-th order
   perturbative spectral density generated from free propagators supported in `[-m, m]` vanishes
   identically for `|ω| > (2L + 1) m`, ruling out any finite-loop perturbative UV power-law tail.
   Alongside the Euler 4-valent 2-point graph line-count identity (`I = 2L - 1`, `I + 2 = 2L + 1`),
   `[-(2L + 1) m, (2L + 1) m]` provides a conservative support envelope over the `I = 2L - 1`
   internal lines (accommodating tree-level `L = 0` support `[-m, m]` uniformly).
4. **2PI Sunset UV Pole Coefficient Identity `120 B = c_λ B³`**:
   Exact iterated interval integration
   `∫_0^ω (∫_0^{ω-u} (B u e^{-αu}) (B v e^{-αv}) (B (ω-u-v) e^{-α(ω-u-v)}) dv) du = (B³/120) ω⁵ e^{-αω}`,
   proving that the Dyson UV equation `(c_λ / ω⁴) (ρ * ρ * ρ)(ω) = ρ(ω)` uniquely selects exponent
   `p = 1` and coefficient equation `120 B = c_λ B³` (`B = √(120 / c_λ)` for `B, c_λ > 0`).
-/

open scoped BigOperators
open intervalIntegral MeasureTheory

namespace OSTQD_MATRIX_KMS_HSMI

/-! ### Part 1: Quantum `ad_H` Leibniz Rule, Word-Length & Term-Count Recursion -/

/-- Commutator derivation `ad_H(x) = H x - x H` in any associative ring. -/
def adOp {A : Type*} [Ring A] (H x : A) : A :=
  H * x - x * H

/-- `m`-fold iterated commutator derivation `ad_H^m(x)`. -/
def adIter {A : Type*} [Ring A] (H : A) : ℕ → A → A
  | 0, x => x
  | m + 1, x => adOp H (adIter H m x)

/-- Odd double factorial `∏_{k=0}^{m-1} (2k + 1) = (2m - 1)!!`. -/
def oddDoubleFact (m : ℕ) : ℕ :=
  ∏ k ∈ Finset.range m, (2 * k + 1)

/-- Predicate asserting that `x` is a finite complex linear combination of words in `Gen` of
    length at most `len` whose scalar `ℓ¹` norm sum is at most `weightBound`. -/
def IsBoundedWordSum {A : Type*} [SeminormedRing A] [NormedAlgebra ℂ A]
    (Gen : Set A) (len : ℕ) (weightBound : ℝ) (x : A) : Prop :=
  ∃ (T : ℕ) (coeff : Fin T → ℂ) (words : Fin T → List A),
    (∀ i, (words i).length ≤ len ∧ ∀ g ∈ words i, g ∈ Gen) ∧
    (∑ i : Fin T, ‖coeff i‖) ≤ weightBound ∧
    x = ∑ i : Fin T, coeff i • (words i).prod

/-- Exact integer-count predicate asserting that `x` is a sum of at most `terms` generator
    words of length at most `len` (with unit coefficients). -/
def IsWordCountSum {A : Type*} [Ring A] (Gen : Set A) (len terms : ℕ) (x : A) : Prop :=
  ∃ (T : ℕ) (_ : T ≤ terms) (words : Fin T → List A),
    (∀ i, (words i).length ≤ len ∧ ∀ g ∈ words i, g ∈ Gen) ∧
    x = ∑ i : Fin T, (words i).prod

private lemma adOp_mul {A : Type*} [Ring A] (H x y : A) :
    adOp H (x * y) = adOp H x * y + x * adOp H y := by
  unfold adOp
  noncomm_ring

private lemma adOp_add {A : Type*} [Ring A] (H x y : A) :
    adOp H (x + y) = adOp H x + adOp H y := by
  unfold adOp
  noncomm_ring

private lemma adOp_zero {A : Type*} [Ring A] (H : A) : adOp H 0 = 0 := by
  unfold adOp; simp

private lemma adOp_sum {A : Type*} [Ring A] {ι : Type*} (s : Finset ι) (H : A) (f : ι → A) :
    adOp H (∑ i ∈ s, f i) = ∑ i ∈ s, adOp H (f i) := by
  classical
  induction s using Finset.induction with
  | empty => simp [adOp_zero]
  | insert a s ha ih =>
      rw [Finset.sum_insert ha, adOp_add, ih, Finset.sum_insert ha]

private lemma adOp_smul {A : Type*} [SeminormedRing A] [NormedAlgebra ℂ A]
    (H : A) (c : ℂ) (x : A) :
    adOp H (c • x) = c • adOp H x := by
  unfold adOp
  rw [Algebra.mul_smul_comm, Algebra.smul_mul_assoc, smul_sub]

/-- Exact Leibniz rule for `ad_H` acting on an arbitrary finite word product `gs.prod`. -/
private lemma adOp_list_prod {A : Type*} [Ring A] (H : A) (gs : List A) :
    adOp H gs.prod =
    ∑ j : Fin gs.length,
      (gs.take j.1).prod * adOp H (gs.get j) * (gs.drop (j.1 + 1)).prod := by
  induction gs with
  | nil =>
      simp [adOp]
  | cons g tl ih =>
      rw [List.prod_cons, adOp_mul, ih]
      symm
      change ∑ j : Fin (tl.length + 1),
        ((g :: tl).take j.1).prod * adOp H ((g :: tl).get j) * ((g :: tl).drop (j.1 + 1)).prod = _
      rw [Fin.sum_univ_succ]
      symm
      congr 1
      · simp
      · rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => ?_
        simp only [List.take_succ_cons, List.prod_cons, List.get_eq_getElem,
                   List.getElem_cons_succ, List.drop_succ_cons, Fin.val_succ, mul_assoc]

private lemma list_prod_norm_le {A : Type*} [NormedRing A] [NormOneClass A]
    (Gen : Set A) (B : ℝ) (hB : 1 ≤ B) (hGen : ∀ g ∈ Gen, ‖g‖ ≤ B)
    (w : List A) (hw : ∀ g ∈ w, g ∈ Gen) :
    ‖w.prod‖ ≤ B ^ w.length := by
  induction w with
  | nil => simp
  | cons g tl ih =>
      rw [List.prod_cons, List.length_cons, pow_succ']
      have hg : ‖g‖ ≤ B := hGen g (hw g (List.mem_cons_self ..))
      have htl : ‖tl.prod‖ ≤ B ^ tl.length :=
        ih fun x hx => hw x (List.mem_cons_of_mem g hx)
      calc
        ‖g * tl.prod‖ ≤ ‖g‖ * ‖tl.prod‖ := norm_mul_le g tl.prod
        _ ≤ B * B ^ tl.length :=
              mul_le_mul hg htl (norm_nonneg _) (by linarith)

private lemma adOp_step_boundedWordSum {A : Type*} [SeminormedRing A] [NormedAlgebra ℂ A]
    (H : A) (Gen : Set A) (c₀ : ℝ) (hc0 : 0 ≤ c₀)
    (hStep : ∀ g ∈ Gen, IsBoundedWordSum Gen 3 c₀ (adOp H g))
    (ℓ : ℕ) (W : ℝ) (_hW : 0 ≤ W) (x : A) (hx : IsBoundedWordSum Gen ℓ W x) :
    IsBoundedWordSum Gen (ℓ + 2) (c₀ * (ℓ : ℝ) * W) (adOp H x) := by
  rcases hx with ⟨T, coeff, words, hwords, hsum_w, rfl⟩
  -- For each word i and slot j, extract the bounded-word representation of adOp H (words i)[j]
  have hslot : ∀ (i : Fin T) (j : Fin (words i).length),
      IsBoundedWordSum Gen 3 c₀ (adOp H ((words i).get j)) := fun i j =>
    hStep ((words i).get j) ((hwords i).2 _ (List.get_mem _ j))
  choose Ts cs ws hws hcs hxeq using hslot
  let idxType := Σ (i : Fin T) (j : Fin (words i).length), Fin (Ts i j)
  let e : Fin (Fintype.card idxType) ≃ idxType := (Fintype.equivFin idxType).symm
  let newCoeff : Fin (Fintype.card idxType) → ℂ := fun p =>
    let q := e p
    coeff q.1 * cs q.1 q.2.1 q.2.2
  let newWords : Fin (Fintype.card idxType) → List A := fun p =>
    let q := e p
    (words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++ (words q.1).drop (q.2.1.1 + 1)
  refine ⟨Fintype.card idxType, newCoeff, newWords, ?_, ?_, ?_⟩
  · intro p
    set q := e p
    set i := q.1
    set j := q.2.1
    set k := q.2.2
    have hlen_i : (words i).length ≤ ℓ := (hwords i).1
    have hj_lt : j.1 < (words i).length := j.2
    have hlen_w : (ws i j k).length ≤ 3 := (hws i j k).1
    constructor
    · change ((words i).take j.1 ++ ws i j k ++ (words i).drop (j.1 + 1)).length ≤ ℓ + 2
      simp only [List.length_append, List.length_take, List.length_drop]
      omega
    · intro g hg
      dsimp only [newWords] at hg
      simp only [List.mem_append] at hg
      rcases hg with (hg1 | hg2) | hg3
      · exact (hwords i).2 g (List.mem_of_mem_take hg1)
      · exact (hws i j k).2 g hg2
      · exact (hwords i).2 g (List.mem_of_mem_drop hg3)
  · have hreidx : ∑ p : Fin (Fintype.card idxType), ‖newCoeff p‖ =
        ∑ q : idxType, ‖coeff q.1 * cs q.1 q.2.1 q.2.2‖ :=
      Equiv.sum_comp e (fun q : idxType => ‖coeff q.1 * cs q.1 q.2.1 q.2.2‖)
    rw [hreidx]
    calc
      ∑ q : idxType, ‖coeff q.1 * cs q.1 q.2.1 q.2.2‖
          = ∑ i : Fin T, ∑ j : Fin (words i).length, ∑ k : Fin (Ts i j),
              ‖coeff i‖ * ‖cs i j k‖ := by
              rw [Fintype.sum_sigma]
              refine Finset.sum_congr rfl fun i _ => ?_
              rw [Fintype.sum_sigma]
              refine Finset.sum_congr rfl fun j _ =>
                Finset.sum_congr rfl fun k _ => norm_mul _ _
      _ = ∑ i : Fin T, ‖coeff i‖ * ∑ j : Fin (words i).length, ∑ k : Fin (Ts i j), ‖cs i j k‖ := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun j _ => (Finset.mul_sum _ _ _).symm
      _ ≤ ∑ i : Fin T, ‖coeff i‖ * ((ℓ : ℝ) * c₀) := by
            refine Finset.sum_le_sum fun i _ => ?_
            refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
            calc
              ∑ j : Fin (words i).length, ∑ k : Fin (Ts i j), ‖cs i j k‖
                  ≤ ∑ _j : Fin (words i).length, c₀ := Finset.sum_le_sum fun j _ => hcs i j
              _ = ((words i).length : ℝ) * c₀ := by simp
              _ ≤ (ℓ : ℝ) * c₀ := mul_le_mul_of_nonneg_right (by exact_mod_cast (hwords i).1) hc0
      _ = (∑ i : Fin T, ‖coeff i‖) * ((ℓ : ℝ) * c₀) := (Finset.sum_mul _ _ _).symm
      _ ≤ W * ((ℓ : ℝ) * c₀) := mul_le_mul_of_nonneg_right hsum_w (by positivity)
      _ = c₀ * (ℓ : ℝ) * W := by ring
  · have hreidx :
        ∑ p : Fin (Fintype.card idxType), newCoeff p • (newWords p).prod =
        ∑ q : idxType, (coeff q.1 * cs q.1 q.2.1 q.2.2) •
          ((words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++ (words q.1).drop (q.2.1.1 + 1)).prod :=
      Equiv.sum_comp e (fun q : idxType => (coeff q.1 * cs q.1 q.2.1 q.2.2) •
        ((words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++ (words q.1).drop (q.2.1.1 + 1)).prod)
    rw [hreidx, adOp_sum]
    rw [Fintype.sum_sigma]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [adOp_smul, adOp_list_prod, Finset.smul_sum, Fintype.sum_sigma]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hxeq i j, Finset.mul_sum, Finset.sum_mul, Finset.smul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [List.prod_append, List.prod_append, Algebra.mul_smul_comm, Algebra.smul_mul_assoc,
        smul_smul]

private lemma oddDoubleFact_eq_Icc (m : ℕ) :
    (oddDoubleFact m : ℝ) = ∏ k ∈ Finset.Icc 1 m, ((2 * k - 1 : ℕ) : ℝ) := by
  unfold oddDoubleFact
  rw [Nat.cast_prod]
  induction m with
  | zero => simp
  | succ n ih =>
      rw [Finset.prod_range_succ, ih]
      have hIcc : Finset.Icc 1 (n + 1) = insert (n + 1) (Finset.Icc 1 n) := by
        ext k
        simp only [Finset.mem_Icc, Finset.mem_insert]
        omega
      rw [hIcc, Finset.prod_insert (by simp)]
      have hval : 2 * (n + 1) - 1 = 2 * n + 1 := by omega
      rw [hval, mul_comm]

private lemma oddDoubleFact_two_mul_le_factorial (n : ℕ) :
    (oddDoubleFact (2 * n) : ℝ) ≤ (2 : ℝ) ^ (2 * n) * ((2 * n).factorial : ℝ) := by
  induction n with
  | zero =>
      simp [oddDoubleFact]
  | succ k ih =>
      have hstep_odf :
          oddDoubleFact (2 * (k + 1)) =
          oddDoubleFact (2 * k) * (4 * k + 1) * (4 * k + 3) := by
        unfold oddDoubleFact
        have h2 : 2 * (k + 1) = 2 * k + 1 + 1 := by omega
        rw [h2, Finset.prod_range_succ, Finset.prod_range_succ]
        ring
      have hstep_fac :
          (2 * (k + 1)).factorial = (2 * k).factorial * (2 * k + 1) * (2 * k + 2) := by
        have h2 : 2 * (k + 1) = 2 * k + 1 + 1 := by omega
        rw [h2, Nat.factorial_succ, Nat.factorial_succ]
        ring
      rw [hstep_odf, hstep_fac]
      push_cast
      have hpow : (2 : ℝ) ^ (2 * (k + 1)) = (2 : ℝ) ^ (2 * k) * 4 := by
        rw [mul_add, pow_add]; norm_num
      rw [hpow]
      have hfac_cmp : ((4 * (k : ℝ) + 1) * (4 * (k : ℝ) + 3)) ≤
          4 * ((2 * (k : ℝ) + 1) * (2 * (k : ℝ) + 2)) := by
        nlinarith [Nat.cast_nonneg (α := ℝ) k]
      have h1 : (oddDoubleFact (2 * k) : ℝ) * (4 * (k : ℝ) + 1) * (4 * (k : ℝ) + 3) ≤
          ((2 : ℝ) ^ (2 * k) * ((2 * k).factorial : ℝ)) * ((4 * (k : ℝ) + 1) * (4 * (k : ℝ) + 3)) := by
        have hnn : 0 ≤ (4 * (k : ℝ) + 1) * (4 * (k : ℝ) + 3) := by positivity
        nlinarith
      have h2 :
          ((2 : ℝ) ^ (2 * k) * ((2 * k).factorial : ℝ)) * ((4 * (k : ℝ) + 1) * (4 * (k : ℝ) + 3)) ≤
          ((2 : ℝ) ^ (2 * k) * ((2 * k).factorial : ℝ)) * (4 * ((2 * (k : ℝ) + 1) * (2 * (k : ℝ) + 2))) :=
        mul_le_mul_of_nonneg_left hfac_cmp (by positivity)
      linarith

/-- Quantum `ad_H` word-length and term-count recursion:
    1. If `ad_H(g)` for every generator `g ∈ Gen` has `ℓ¹` word-sum weight `≤ c₀` with length
       `≤ 3`, then for every `g₀ ∈ Gen` and `m : ℕ`, `ad_H^m(g₀)` is a word sum of length
       `≤ 2m + 1` and weight `≤ c₀^m ∏_{k=0}^{m-1} (2k + 1)`.
    2. Likewise, in exact integer term count, if `ad_H(g)` is a sum of at most `C` words of
       length `≤ 3`, then `ad_H^m(g₀)` has at most `C^m (2m - 1)!!` words of length `≤ 2m + 1`. -/
theorem quantum_adH_word_length_and_term_count_recursion
    {A : Type*} [SeminormedRing A] [NormedAlgebra ℂ A]
    (H : A) (Gen : Set A) (c₀ : ℝ) (hc0 : 0 ≤ c₀)
    (hStep : ∀ g ∈ Gen, IsBoundedWordSum Gen 3 c₀ (adOp H g))
    (g₀ : A) (hg₀ : g₀ ∈ Gen) (m : ℕ) :
    IsBoundedWordSum Gen (2 * m + 1) (c₀ ^ m * (oddDoubleFact m : ℝ)) (adIter H m g₀) ∧
    (∀ (C : ℕ), (∀ g ∈ Gen, IsWordCountSum Gen 3 C (adOp H g)) →
      IsWordCountSum Gen (2 * m + 1) (C ^ m * oddDoubleFact m) (adIter H m g₀)) := by
  have hmain :
      IsBoundedWordSum Gen (2 * m + 1) (c₀ ^ m * (oddDoubleFact m : ℝ)) (adIter H m g₀) := by
    induction m with
    | zero =>
        simp only [mul_zero, zero_add, pow_zero, oddDoubleFact, Finset.prod_range_zero,
                   Nat.cast_one, mul_one, adIter]
        refine ⟨1, fun _ => 1, fun _ => [g₀], ?_, ?_, ?_⟩
        · intro _; exact ⟨by simp, fun g hg => by simp at hg; subst hg; exact hg₀⟩
        · simp
        · simp
    | succ k ih =>
        have hstep := adOp_step_boundedWordSum H Gen c₀ hc0 hStep (2 * k + 1)
          (c₀ ^ k * (oddDoubleFact k : ℝ)) (by positivity) (adIter H k g₀) ih
        have hlen : 2 * k + 1 + 2 = 2 * (k + 1) + 1 := by omega
        have hwt : c₀ * ((2 * k + 1 : ℕ) : ℝ) * (c₀ ^ k * (oddDoubleFact k : ℝ)) =
            c₀ ^ (k + 1) * (oddDoubleFact (k + 1) : ℝ) := by
          unfold oddDoubleFact
          rw [Finset.prod_range_succ, Nat.cast_mul, pow_succ]
          ring
        rw [hlen, hwt] at hstep
        exact hstep
  refine ⟨hmain, ?_⟩
  intro C hCStep
  clear hmain
  induction m with
  | zero =>
      simp only [mul_zero, zero_add, pow_zero, oddDoubleFact, Finset.prod_range_zero,
                 mul_one, adIter]
      refine ⟨1, le_refl 1, fun _ => [g₀], ?_, ?_⟩
      · intro _; exact ⟨by simp, fun g hg => by simp at hg; subst hg; exact hg₀⟩
      · simp
  | succ k ih =>
      rcases ih with ⟨T, hT, words, hwords, hxeq⟩
      have hslot : ∀ (i : Fin T) (j : Fin (words i).length),
          IsWordCountSum Gen 3 C (adOp H ((words i).get j)) := fun i j =>
        hCStep ((words i).get j) ((hwords i).2 _ (List.get_mem _ j))
      choose Ts hTs ws hws hseq using hslot
      let idxType := Σ (i : Fin T) (j : Fin (words i).length), Fin (Ts i j)
      let e : Fin (Fintype.card idxType) ≃ idxType := (Fintype.equivFin idxType).symm
      let newWords : Fin (Fintype.card idxType) → List A := fun p =>
        let q := e p
        (words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++ (words q.1).drop (q.2.1.1 + 1)
      have hcard_le : Fintype.card idxType ≤ C ^ (k + 1) * oddDoubleFact (k + 1) := by
        have hcard_eq : Fintype.card idxType =
            ∑ i : Fin T, ∑ j : Fin (words i).length, Ts i j := by
          simp [idxType, Fintype.card_sigma]
        rw [hcard_eq]
        calc
          ∑ i : Fin T, ∑ j : Fin (words i).length, Ts i j
              ≤ ∑ i : Fin T, ∑ _j : Fin (words i).length, C :=
                Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => hTs i j
          _ = ∑ i : Fin T, (words i).length * C := by simp
          _ ≤ ∑ _i : Fin T, (2 * k + 1) * C :=
                Finset.sum_le_sum fun i _ => Nat.mul_le_mul_right C (hwords i).1
          _ = T * ((2 * k + 1) * C) := by simp
          _ ≤ (C ^ k * oddDoubleFact k) * ((2 * k + 1) * C) :=
                Nat.mul_le_mul_right _ hT
          _ = C ^ (k + 1) * oddDoubleFact (k + 1) := by
                unfold oddDoubleFact
                rw [Finset.prod_range_succ, pow_succ]
                ring
      refine ⟨Fintype.card idxType, hcard_le, newWords, ?_, ?_⟩
      · intro p
        set q := e p
        have hlen_i := (hwords q.1).1
        have hj_lt := q.2.1.2
        have hlen_w := (hws q.1 q.2.1 q.2.2).1
        constructor
        · change ((words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++
            (words q.1).drop (q.2.1.1 + 1)).length ≤ 2 * (k + 1) + 1
          simp only [List.length_append, List.length_take, List.length_drop]
          omega
        · intro g hg
          dsimp only [newWords] at hg
          simp only [List.mem_append] at hg
          rcases hg with (hg1 | hg2) | hg3
          · exact (hwords q.1).2 g (List.mem_of_mem_take hg1)
          · exact (hws q.1 q.2.1 q.2.2).2 g hg2
          · exact (hwords q.1).2 g (List.mem_of_mem_drop hg3)
      · rw [adIter, hxeq, adOp_sum]
        have hreidx : ∑ p : Fin (Fintype.card idxType), (newWords p).prod =
            ∑ q : idxType,
              ((words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++
               (words q.1).drop (q.2.1.1 + 1)).prod :=
          Equiv.sum_comp e (fun q : idxType =>
            ((words q.1).take q.2.1.1 ++ ws q.1 q.2.1 q.2.2 ++
             (words q.1).drop (q.2.1.1 + 1)).prod)
        rw [hreidx, Fintype.sum_sigma]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [adOp_list_prod, Fintype.sum_sigma]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [hseq i j, Finset.mul_sum, Finset.sum_mul]
        refine Finset.sum_congr rfl fun l _ => ?_
        rw [List.prod_append, List.prod_append]

/-! ### Part 2: BMFA Double-Factorial Moment Upper Bound & Analytic-Strip Domination -/

/-- BMFA double-factorial moment upper bound:
    under `‖g‖ ≤ B` (`1 ≤ B`) for all `g ∈ Gen`, `ad_H^m(g₀)` obeys
      `‖ad_H^m(g₀)‖ ≤ B (c₀ B²)^m (2m - 1)!!`,
    and for any state functional `φ` obeying `‖φ(x y)‖ ≤ ‖x‖ ‖y‖`, the `2n`-th spectral moment
    obeys
      `‖φ(g₀ ad_H^{2n}(g₀))‖ ≤ B² (c₀ B²)^{2n} ∏_{k=1}^{2n} (2k - 1)`,
    yielding geometric analytic-strip domination `(z^{2n} / (2n)!) M_{2n} ≤ B² (2 c₀ B² z)^{2n}`
    for every `z ≥ 0` (analyticity strip radius `1 / (2 c₀ B²)`). -/
theorem bmfa_double_factorial_moment_upper_bound
    {A : Type*} [NormedRing A] [NormOneClass A] [NormedAlgebra ℂ A]
    (H : A) (Gen : Set A) (c₀ B : ℝ) (hc0 : 0 ≤ c₀) (hB : 1 ≤ B)
    (hGenNorm : ∀ g ∈ Gen, ‖g‖ ≤ B)
    (hStep : ∀ g ∈ Gen, IsBoundedWordSum Gen 3 c₀ (adOp H g))
    (g₀ : A) (hg₀ : g₀ ∈ Gen) (φ : A → ℂ) (hφ : ∀ x y : A, ‖φ (x * y)‖ ≤ ‖x‖ * ‖y‖)
    (n : ℕ) :
    let bound2n : ℝ := B ^ 2 * (c₀ * B ^ 2) ^ (2 * n) * ∏ k ∈ Finset.Icc 1 (2 * n), ((2 * k - 1 : ℕ) : ℝ)
    (∀ m : ℕ, ‖adIter H m g₀‖ ≤ B * (c₀ * B ^ 2) ^ m * (oddDoubleFact m : ℝ)) ∧
    (‖φ (g₀ * adIter H (2 * n) g₀)‖ ≤ bound2n) ∧
    (∀ z : ℝ, 0 ≤ z →
      z ^ (2 * n) / ((2 * n).factorial : ℝ) * ‖φ (g₀ * adIter H (2 * n) g₀)‖ ≤
      B ^ 2 * (2 * c₀ * B ^ 2 * z) ^ (2 * n)) ∧
    (∀ z : ℝ, 0 ≤ z → 2 * c₀ * B ^ 2 * z < 1 →
      Summable (fun k : ℕ =>
        z ^ (2 * k) / ((2 * k).factorial : ℝ) * ‖φ (g₀ * adIter H (2 * k) g₀)‖)) := by
  intro bound2n
  have hnorm_iter : ∀ m : ℕ, ‖adIter H m g₀‖ ≤ B * (c₀ * B ^ 2) ^ m * (oddDoubleFact m : ℝ) := by
    intro m
    have hrec := (quantum_adH_word_length_and_term_count_recursion H Gen c₀ hc0 hStep g₀ hg₀ m).1
    rcases hrec with ⟨T, coeff, words, hwords, hsum_w, hxeq⟩
    rw [hxeq]
    calc
      ‖∑ i : Fin T, coeff i • (words i).prod‖
          ≤ ∑ i : Fin T, ‖coeff i • (words i).prod‖ := norm_sum_le _ _
      _ = ∑ i : Fin T, ‖coeff i‖ * ‖(words i).prod‖ := by
            refine Finset.sum_congr rfl fun i _ => norm_smul _ _
      _ ≤ ∑ i : Fin T, ‖coeff i‖ * B ^ (2 * m + 1) := by
            refine Finset.sum_le_sum fun i _ => ?_
            refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
            calc
              ‖(words i).prod‖ ≤ B ^ (words i).length :=
                list_prod_norm_le Gen B hB hGenNorm (words i) (hwords i).2
              _ ≤ B ^ (2 * m + 1) := pow_le_pow_right₀ hB (hwords i).1
      _ = (∑ i : Fin T, ‖coeff i‖) * B ^ (2 * m + 1) := (Finset.sum_mul _ _ _).symm
      _ ≤ (c₀ ^ m * (oddDoubleFact m : ℝ)) * B ^ (2 * m + 1) :=
            mul_le_mul_of_nonneg_right hsum_w (by positivity)
      _ = B * (c₀ * B ^ 2) ^ m * (oddDoubleFact m : ℝ) := by
            rw [pow_succ, pow_mul, mul_pow]; ring
  have hmom_all : ∀ k : ℕ,
      ‖φ (g₀ * adIter H (2 * k) g₀)‖ ≤
      B ^ 2 * (c₀ * B ^ 2) ^ (2 * k) * (oddDoubleFact (2 * k) : ℝ) := by
    intro k
    have hg0_le : ‖g₀‖ ≤ B := hGenNorm g₀ hg₀
    have hit := hnorm_iter (2 * k)
    calc
      ‖φ (g₀ * adIter H (2 * k) g₀)‖
          ≤ ‖g₀‖ * ‖adIter H (2 * k) g₀‖ := hφ g₀ (adIter H (2 * k) g₀)
      _ ≤ B * (B * (c₀ * B ^ 2) ^ (2 * k) * (oddDoubleFact (2 * k) : ℝ)) :=
            mul_le_mul hg0_le hit (norm_nonneg _) (by linarith)
      _ = B ^ 2 * (c₀ * B ^ 2) ^ (2 * k) * (oddDoubleFact (2 * k) : ℝ) := by ring
  have hmom : ‖φ (g₀ * adIter H (2 * n) g₀)‖ ≤ bound2n := by
    dsimp only [bound2n]
    rw [← oddDoubleFact_eq_Icc (2 * n)]
    exact hmom_all n
  have hterm_all : ∀ (k : ℕ) (z : ℝ), 0 ≤ z →
      z ^ (2 * k) / ((2 * k).factorial : ℝ) * ‖φ (g₀ * adIter H (2 * k) g₀)‖ ≤
      B ^ 2 * (2 * c₀ * B ^ 2 * z) ^ (2 * k) := by
    intro k z hz
    have hfac_pos : (0 : ℝ) < ((2 * k).factorial : ℝ) := by
      exact_mod_cast Nat.factorial_pos (2 * k)
    have hratio := oddDoubleFact_two_mul_le_factorial k
    calc
      z ^ (2 * k) / ((2 * k).factorial : ℝ) * ‖φ (g₀ * adIter H (2 * k) g₀)‖
          ≤ z ^ (2 * k) / ((2 * k).factorial : ℝ) *
            (B ^ 2 * (c₀ * B ^ 2) ^ (2 * k) * (oddDoubleFact (2 * k) : ℝ)) :=
            mul_le_mul_of_nonneg_left (hmom_all k) (by positivity)
      _ ≤ z ^ (2 * k) / ((2 * k).factorial : ℝ) *
            (B ^ 2 * (c₀ * B ^ 2) ^ (2 * k) * ((2 : ℝ) ^ (2 * k) * ((2 * k).factorial : ℝ))) := by
            refine mul_le_mul_of_nonneg_left ?_ (by positivity)
            exact mul_le_mul_of_nonneg_left hratio (by positivity)
      _ = B ^ 2 * (2 * c₀ * B ^ 2 * z) ^ (2 * k) := by
            field_simp [ne_of_gt hfac_pos]
            rw [mul_pow, mul_pow, mul_pow]
            ring
  refine ⟨hnorm_iter, hmom, fun z hz => hterm_all n z hz, ?_⟩
  intro z hz hstrip
  have hr_nn : 0 ≤ (2 * c₀ * B ^ 2 * z) ^ 2 := sq_nonneg _
  have hr_lt1 : (2 * c₀ * B ^ 2 * z) ^ 2 < 1 := by
    have hbase_nn : 0 ≤ 2 * c₀ * B ^ 2 * z := by positivity
    nlinarith
  have hgeom : Summable (fun k : ℕ => B ^ 2 * ((2 * c₀ * B ^ 2 * z) ^ 2) ^ k) :=
    (summable_geometric_of_lt_one hr_nn hr_lt1).mul_left (B ^ 2)
  refine Summable.of_nonneg_of_le (fun k => by positivity) (fun k => ?_) hgeom
  rw [← pow_mul]
  exact hterm_all k z hz

/-! ### Part 3: `(0+1)`D `L`-Loop Perturbative Support Bound `[-(2L+1)m, (2L+1)m]` -/

/-- Frequency support bound: `f` vanishes strictly outside `[-R, R]`. -/
def SupportIn (f : ℝ → ℝ) (R : ℝ) : Prop :=
  ∀ ω : ℝ, R < |ω| → f ω = 0

/-- Triple-convolution integrand `f(u) g(v) h(ω - u - v)`. -/
def tripleConvAt (f g h : ℝ → ℝ) (ω u v : ℝ) : ℝ :=
  f u * g v * h (ω - u - v)

/-- `(0+1)`D finite-loop perturbative support bound `[-(2L+1)m, (2L+1)m]` (conservative envelope
    over the `I = 2L - 1` internal lines of an `L`-loop 4-valent 2-point diagram, covering `L = 0`
    uniformly via `I + 2 = 2L + 1`):
    1. Triple-convolution support closure: `SupportIn f Ra ∧ SupportIn g Rb ∧ SupportIn h Rc`
       implies `tripleConvAt f g h ω u v = 0` for all `|ω| > Ra + Rb + Rc` and all `u, v ∈ ℝ`.
    2. Strong induction over loop order `L`: any perturbative sequence `S : ℕ → ℝ → ℝ` with
       tree-level support `SupportIn (S 0) m` (`0 ≤ m`) whose `(n + 1)`-th order vanishes at `ω`
       whenever `S n ω = 0` and all sunset triple-convolution integrands `tripleConvAt (S a) (S b)
       (S c) ω u v` (`a + b + c = n`) vanish satisfies `SupportIn (S L) ((2L + 1) m)` for all `L`.
    3. Consequence: no `L`-loop perturbative spectral density can dominate a strictly positive
       UV power-law tail `c |ω|^{-α}` (`c > 0`) on `|ω| ≥ ω₀`.
    4. Euler 4-valent 2-point graph line-count identity: `4V = 2I + 2 ∧ L = I - V + 1 →
       I = 2L - 1 ∧ I + 2 = 2L + 1`, showing that `[-(2L + 1) m, (2L + 1) m]` is a conservative
       envelope over the `I = 2L - 1` internal lines. -/
theorem zero_plus_one_d_L_loop_support_bound (m : ℝ) (hm : 0 ≤ m) :
    (∀ (f g h : ℝ → ℝ) (Ra Rb Rc : ℝ),
      SupportIn f Ra → SupportIn g Rb → SupportIn h Rc →
      ∀ ω u v : ℝ, Ra + Rb + Rc < |ω| → tripleConvAt f g h ω u v = 0) ∧
    (∀ (S : ℕ → ℝ → ℝ),
      SupportIn (S 0) m →
      (∀ n : ℕ, ∀ ω : ℝ,
        S n ω = 0 →
        (∀ a b c : ℕ, a + b + c = n → ∀ u v : ℝ, tripleConvAt (S a) (S b) (S c) ω u v = 0) →
        S (n + 1) ω = 0) →
      ∀ L : ℕ, SupportIn (S L) ((2 * (L : ℝ) + 1) * m)) ∧
    (∀ (S_L : ℝ → ℝ) (L : ℕ), SupportIn S_L ((2 * (L : ℝ) + 1) * m) →
      ∀ (c α ω₀ : ℝ), 0 < c →
        ∃ ω : ℝ, max ω₀ 1 ≤ ω ∧ S_L ω < c * ω ^ (-α)) ∧
    (∀ (V I L : ℕ), 1 ≤ V → 4 * V = 2 * I + 2 → L + V = I + 1 →
      I = 2 * L - 1 ∧ I + 2 = 2 * L + 1) := by
  have htriple : ∀ (f g h : ℝ → ℝ) (Ra Rb Rc : ℝ),
      SupportIn f Ra → SupportIn g Rb → SupportIn h Rc →
      ∀ ω u v : ℝ, Ra + Rb + Rc < |ω| → tripleConvAt f g h ω u v = 0 := by
    intro f g h Ra Rb Rc hf hg hh ω u v hω
    unfold tripleConvAt
    by_cases hu : Ra < |u|
    · rw [hf u hu, zero_mul, zero_mul]
    · by_cases hv : Rb < |v|
      · rw [hg v hv, mul_zero, zero_mul]
      · push Not at hu hv
        have htri : |ω| ≤ |u| + |v| + |ω - u - v| := by
          have h1 : ω = (u + v) + (ω - u - v) := by ring
          have h2 : |ω| ≤ |u + v| + |ω - u - v| := by
            conv_lhs => rw [h1]
            exact abs_add_le (u + v) (ω - u - v)
          linarith [abs_add_le u v]
        have hrem : Rc < |ω - u - v| := by linarith
        rw [hh (ω - u - v) hrem, mul_zero]
  refine ⟨htriple, ?_, ?_, ?_⟩
  · intro S hS0 hRec L
    induction L using Nat.strong_induction_on with
    | ind n ih =>
        cases n with
        | zero =>
            simpa using hS0
        | succ k =>
            intro ω hω
            have hSk : S k ω = 0 := by
              have hle : (2 * (k : ℝ) + 1) * m ≤ (2 * ((k + 1 : ℕ) : ℝ) + 1) * m := by
                push_cast; nlinarith
              exact ih k (Nat.lt_succ_self k) ω (lt_of_le_of_lt hle hω)
            refine hRec k ω hSk ?_
            intro a b c habc u v
            have ha : a ≤ k := by omega
            have hb : b ≤ k := by omega
            have hc : c ≤ k := by omega
            have hSa := ih a (by omega)
            have hSb := ih b (by omega)
            have hSc := ih c (by omega)
            have hrad :
                (2 * (a : ℝ) + 1) * m + (2 * (b : ℝ) + 1) * m + (2 * (c : ℝ) + 1) * m =
                (2 * ((k + 1 : ℕ) : ℝ) + 1) * m := by
              have habc_r : (a : ℝ) + (b : ℝ) + (c : ℝ) = (k : ℝ) := by exact_mod_cast habc
              calc
                (2 * (a : ℝ) + 1) * m + (2 * (b : ℝ) + 1) * m + (2 * (c : ℝ) + 1) * m
                    = (2 * ((a : ℝ) + (b : ℝ) + (c : ℝ)) + 3) * m := by ring
                _ = (2 * (k : ℝ) + 3) * m := by rw [habc_r]
                _ = (2 * ((k + 1 : ℕ) : ℝ) + 1) * m := by push_cast; ring
            exact htriple (S a) (S b) (S c) _ _ _ hSa hSb hSc ω u v (by linarith)
  · intro S_L L hSupp c α ω₀ hc
    let ω : ℝ := max (max ω₀ 1) ((2 * (L : ℝ) + 1) * m + 1)
    have hω_ge1 : max ω₀ 1 ≤ ω := le_max_left _ _
    have hω_pos : 0 < ω := lt_of_lt_of_le (by norm_num) (le_trans (le_max_right ω₀ 1) hω_ge1)
    have hω_gt : (2 * (L : ℝ) + 1) * m < |ω| := by
      rw [abs_of_pos hω_pos]
      have : (2 * (L : ℝ) + 1) * m + 1 ≤ ω := le_max_right _ _
      linarith
    refine ⟨ω, hω_ge1, ?_⟩
    rw [hSupp ω hω_gt]
    exact mul_pos hc (Real.rpow_pos_of_pos hω_pos (-α))
  · intro V I L hV hdeg heuler
    omega

/-! ### Part 4: 2PI Sunset UV Pole Coefficient Identity `120 B = c_λ B³` -/

private lemma inner_sunset_poly_integral (a : ℝ) :
    ∫ v in (0 : ℝ)..a, v * (a - v) = a ^ 3 / 6 := by
  have h1 : (fun v : ℝ => v * (a - v)) = fun v => a * v - v ^ 2 := by
    funext v; ring
  rw [h1, intervalIntegral.integral_sub
      (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) a)
      (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) a),
      intervalIntegral.integral_const_mul]
  have hp1 : ∫ v in (0 : ℝ)..a, v = a ^ 2 / 2 := by simp
  have hp2 : ∫ v in (0 : ℝ)..a, v ^ 2 = a ^ 3 / 3 := by
    rw [integral_pow]; push_cast; ring
  rw [hp1, hp2]
  ring

private lemma outer_sunset_poly_integral (ω : ℝ) :
    ∫ u in (0 : ℝ)..ω, u * ((ω - u) ^ 3 / 6) = ω ^ 5 / 120 := by
  have hexp : (fun u : ℝ => u * ((ω - u) ^ 3 / 6)) =
      fun u => (ω ^ 3 / 6) * u - (ω ^ 2 / 2) * u ^ 2 + (ω / 2) * u ^ 3 - (1 / 6) * u ^ 4 := by
    funext u; ring
  rw [hexp,
      intervalIntegral.integral_sub
        (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) ω)
        (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) ω),
      intervalIntegral.integral_add
        (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) ω)
        (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) ω),
      intervalIntegral.integral_sub
        (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) ω)
        (Continuous.intervalIntegrable (by fun_prop) (0 : ℝ) ω),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
  have hp1 : ∫ u in (0 : ℝ)..ω, u = ω ^ 2 / 2 := by simp
  have hp2 : ∫ u in (0 : ℝ)..ω, u ^ 2 = ω ^ 3 / 3 := by
    rw [integral_pow]; push_cast; ring
  have hp3 : ∫ u in (0 : ℝ)..ω, u ^ 3 = ω ^ 4 / 4 := by
    rw [integral_pow]; push_cast; ring
  have hp4 : ∫ u in (0 : ℝ)..ω, u ^ 4 = ω ^ 5 / 5 := by
    rw [integral_pow]; push_cast; ring
  rw [hp1, hp2, hp3, hp4]
  ring

/-- Planar 2PI sunset ultraviolet pole coefficient theorem (`120 B = c_λ B³`):
    1. Exact iterated 3-fold convolution of the exponential ansatz `ρ(u) = B u exp(-α u)`:
         `∫_0^ω (∫_0^{ω-u} ρ(u) ρ(v) ρ(ω - u - v) dv) du = (B³ / 120) ω⁵ exp(-α ω)`.
    2. Exact iterated-integral scaling law for arbitrary power ansatz `u^p` (`p : ℕ, ω > 0`):
         `∫_0^ω (∫_0^{ω-u} u^p v^p (ω - u - v)^p dv) du = ω^{3p + 2} ∫_0^1 (∫_0^{1-s} s^p t^p (1 - s - t)^p dt) ds`,
       whence Dyson UV power matching `3p + 2 = p + 4 ↔ p = 1` uniquely fixes linear prefactor
       `ω¹ exp(-α ω)`.
    3. For every `ω > 0`, the UV Dyson equation `(c_λ / ω⁴) (ρ * ρ * ρ)(ω) = ρ(ω)` holds if and
       only if `120 B = c_λ B³`, uniquely determining `B = √(120 / c_λ)` for `B, c_λ > 0`. -/
theorem sunset_2pi_uv_pole_coefficient_identity (B α cLam : ℝ) :
    let ρ : ℝ → ℝ := fun u => B * u * Real.exp (-α * u)
    (∀ ω : ℝ,
      (∫ u in (0 : ℝ)..ω, ∫ v in (0 : ℝ)..(ω - u), ρ u * ρ v * ρ (ω - u - v)) =
      (B ^ 3 / 120) * ω ^ 5 * Real.exp (-α * ω)) ∧
    (∀ (p : ℕ) (ω : ℝ), 0 < ω →
      (∫ u in (0 : ℝ)..ω, ∫ v in (0 : ℝ)..(ω - u), u ^ p * v ^ p * (ω - u - v) ^ p) =
      ω ^ (3 * p + 2) *
        (∫ s in (0 : ℝ)..1, ∫ t in (0 : ℝ)..(1 - s), s ^ p * t ^ p * (1 - s - t) ^ p) ∧
      (3 * p + 2 = p + 4 ↔ p = 1)) ∧
    (∀ ω : ℝ, 0 < ω →
      (cLam / ω ^ 4 * (∫ u in (0 : ℝ)..ω, ∫ v in (0 : ℝ)..(ω - u), ρ u * ρ v * ρ (ω - u - v)) = ρ ω ↔
       120 * B = cLam * B ^ 3)) ∧
    (0 < B → 0 < cLam → (120 * B = cLam * B ^ 3 ↔ B = Real.sqrt (120 / cLam))) := by
  intro ρ
  have hconv : ∀ ω : ℝ,
      (∫ u in (0 : ℝ)..ω, ∫ v in (0 : ℝ)..(ω - u), ρ u * ρ v * ρ (ω - u - v)) =
      (B ^ 3 / 120) * ω ^ 5 * Real.exp (-α * ω) := by
    intro ω
    have hfactor : ∀ u v : ℝ,
        ρ u * ρ v * ρ (ω - u - v) =
        (B ^ 3 * Real.exp (-α * ω)) * (u * (v * (ω - u - v))) := by
      intro u v
      dsimp only [ρ]
      have hexp : Real.exp (-α * u) * Real.exp (-α * v) * Real.exp (-α * (ω - u - v)) =
          Real.exp (-α * ω) := by
        rw [← Real.exp_add, ← Real.exp_add]
        congr 1; ring
      calc
        B * u * Real.exp (-α * u) * (B * v * Real.exp (-α * v)) *
            (B * (ω - u - v) * Real.exp (-α * (ω - u - v)))
            = B ^ 3 * (Real.exp (-α * u) * Real.exp (-α * v) * Real.exp (-α * (ω - u - v))) *
              (u * (v * (ω - u - v))) := by ring
        _ = (B ^ 3 * Real.exp (-α * ω)) * (u * (v * (ω - u - v))) := by rw [hexp]
    have hinner : ∀ u : ℝ,
        (∫ v in (0 : ℝ)..(ω - u), ρ u * ρ v * ρ (ω - u - v)) =
        (B ^ 3 * Real.exp (-α * ω)) * (u * ((ω - u) ^ 3 / 6)) := by
      intro u
      have hfn : (fun v : ℝ => ρ u * ρ v * ρ (ω - u - v)) =
          fun v => (B ^ 3 * Real.exp (-α * ω) * u) * (v * ((ω - u) - v)) := by
        funext v; rw [hfactor u v]; ring
      rw [hfn, intervalIntegral.integral_const_mul, inner_sunset_poly_integral (ω - u)]
      ring
    simp_rw [hinner]
    rw [intervalIntegral.integral_const_mul, outer_sunset_poly_integral ω]
    ring
  have hscale : ∀ (p : ℕ) (ω : ℝ), 0 < ω →
      (∫ u in (0 : ℝ)..ω, ∫ v in (0 : ℝ)..(ω - u), u ^ p * v ^ p * (ω - u - v) ^ p) =
      ω ^ (3 * p + 2) *
        (∫ s in (0 : ℝ)..1, ∫ t in (0 : ℝ)..(1 - s), s ^ p * t ^ p * (1 - s - t) ^ p) ∧
      (3 * p + 2 = p + 4 ↔ p = 1) := by
    intro p ω hω
    have hω_ne : ω ≠ 0 := ne_of_gt hω
    refine ⟨?_, by omega⟩
    have hinner : ∀ s : ℝ,
        (∫ v in (0 : ℝ)..(ω - ω * s), (ω * s) ^ p * v ^ p * (ω - ω * s - v) ^ p) =
        ω ^ (3 * p + 1) * (∫ t in (0 : ℝ)..(1 - s), s ^ p * t ^ p * (1 - s - t) ^ p) := by
      intro s
      let f : ℝ → ℝ := fun v => (ω * s) ^ p * v ^ p * (ω - ω * s - v) ^ p
      have hsub := intervalIntegral.integral_comp_mul_left (a := (0 : ℝ)) (b := 1 - s) (c := ω) f hω_ne
      have hbound : ω * (1 - s) = ω - ω * s := by ring
      rw [mul_zero, hbound, smul_eq_mul] at hsub
      have hmul : (∫ v in (0 : ℝ)..(ω - ω * s), f v) = ω * ∫ t in (0 : ℝ)..(1 - s), f (ω * t) := by
        have := congrArg (ω * ·) hsub
        rw [← mul_assoc, mul_inv_cancel₀ hω_ne, one_mul] at this
        exact this.symm
      have hf_eq : (fun t : ℝ => f (ω * t)) =
          fun t => ω ^ (3 * p) * (s ^ p * t ^ p * (1 - s - t) ^ p) := by
        funext t
        dsimp only [f]
        have hrem : ω - ω * s - ω * t = ω * (1 - s - t) := by ring
        rw [hrem, mul_pow, mul_pow, mul_pow]
        have h3p : ω ^ (3 * p) = ω ^ p * ω ^ p * ω ^ p := by
          have : 3 * p = p + p + p := by omega
          rw [this, pow_add, pow_add]
        rw [h3p]; ring
      change (∫ v in (0 : ℝ)..(ω - ω * s), f v) = _
      rw [hmul, hf_eq, intervalIntegral.integral_const_mul, ← mul_assoc, ← pow_succ']
    let g : ℝ → ℝ := fun u => ∫ v in (0 : ℝ)..(ω - u), u ^ p * v ^ p * (ω - u - v) ^ p
    have houter := intervalIntegral.integral_comp_mul_left (a := (0 : ℝ)) (b := (1 : ℝ)) (c := ω) g hω_ne
    rw [mul_zero, mul_one, smul_eq_mul] at houter
    have hmul_out : (∫ u in (0 : ℝ)..ω, g u) = ω * ∫ s in (0 : ℝ)..1, g (ω * s) := by
      have := congrArg (ω * ·) houter
      rw [← mul_assoc, mul_inv_cancel₀ hω_ne, one_mul] at this
      exact this.symm
    change (∫ u in (0 : ℝ)..ω, g u) = _
    rw [hmul_out]
    have hg_eq : (fun s : ℝ => g (ω * s)) =
        fun s => ω ^ (3 * p + 1) * (∫ t in (0 : ℝ)..(1 - s), s ^ p * t ^ p * (1 - s - t) ^ p) :=
      funext hinner
    rw [hg_eq, intervalIntegral.integral_const_mul, ← mul_assoc, ← pow_succ']
  refine ⟨hconv, hscale, ?_, ?_⟩
  · intro ω hω
    rw [hconv ω]
    dsimp only [ρ]
    have hω_ne : ω ≠ 0 := ne_of_gt hω
    have hexp_ne : Real.exp (-α * ω) ≠ 0 := ne_of_gt (Real.exp_pos _)
    have hfac_ne : ω * Real.exp (-α * ω) ≠ 0 := mul_ne_zero hω_ne hexp_ne
    have hL : cLam / ω ^ 4 * (B ^ 3 / 120 * ω ^ 5 * Real.exp (-α * ω)) =
        (cLam * B ^ 3 / 120) * (ω * Real.exp (-α * ω)) := by
      field_simp [hω_ne]
    have hR : B * ω * Real.exp (-α * ω) = B * (ω * Real.exp (-α * ω)) := by ring
    rw [hL, hR]
    constructor
    · intro h
      have hcoef := mul_right_cancel₀ hfac_ne h
      linarith
    · intro h
      have hcoef : cLam * B ^ 3 / 120 = B := by linarith
      rw [hcoef]
  · intro hB hcLam
    have hcLam_ne : cLam ≠ 0 := ne_of_gt hcLam
    constructor
    · intro h
      have hsq : B ^ 2 = 120 / cLam := by
        have h1 : cLam * B ^ 2 = 120 := by nlinarith
        field_simp [hcLam_ne]
        linarith
      rw [← hsq, Real.sqrt_sq (le_of_lt hB)]
    · intro h
      rw [h]
      have hsq : Real.sqrt (120 / cLam) ^ 2 = 120 / cLam := Real.sq_sqrt (by positivity)
      have hcube : Real.sqrt (120 / cLam) ^ 3 = (120 / cLam) * Real.sqrt (120 / cLam) := by
        rw [pow_succ, hsq, mul_comm]
      rw [hcube]
      field_simp [hcLam_ne]

end OSTQD_MATRIX_KMS_HSMI
