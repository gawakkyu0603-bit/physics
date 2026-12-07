import Mathlib.Analysis.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic

/-!
# OSTQD_BFSS_HOLONOMY_QRF.Spin9CliffordBetheSalpeter

Machine-checked formalization of the `Spin(9)` Clifford algebra, exact `D = 8 → 9`
Bethe–Salpeter spinor-ladder spectrum, odd-dimensional kernel triviality, concrete
`16 × 16` Gaussian-integer realization, partial `X^9` Ward-damping decomposition,
and `D = 8 → 9` inter-band exciton kernel deepening:

1. **Abstract General-Dimension `p`-Form Clifford Ladder Theorem**:
   For ANY associative ring `R`, ANY dimension `D`, ANY Clifford generators `γ : Fin D → R`
   (`γ_i² = 1`, `γ_i γ_j = -γ_j γ_i` for `i ≠ j`), and ANY duplicate-free list `l : List (Fin D)`
   of length `p = l.length`, the ordered `p`-form `Γ_l = ∏_{k ∈ l} γ_k` satisfies:
     `∑_{I : Fin D} γ_I Γ_l γ_I = (-1)^p (D - 2 p) · Γ_l`.
2. **Odd-Dimensional Kernel Triviality (`D = 9`, Characteristic `0`) & Exact `D = 8 → 9` Ladder Shifts**:
   - In `ℤ` (and hence in any characteristic-`0` complex Clifford representation such as the
     concrete `16 × 16` realization in Part 2, where e.g. `-3 ≠ 0`), `(-1)^p (9 - 2 p) ≠ 0`
     for EVERY `p : ℕ` (so `ker ℒ_spin = {0}` on all pure `p`-forms in `D = 9`, in sharp contrast
     to even `D = 8` where `p = 4` vanishes).
   - Exact shifts `D = 8 → 9`:
       * `1` (`p = 0`): `8 → 9`,
       * `Γ_4 = γ_0 γ_1 γ_2 γ_3` (`p = 4`): `0 → +1`,
       * `Γ_inter = i γ_0 γ_1 γ_2` (`p = 3`): `-2 → -3` (nonzero in char `0`, e.g. over `ℂ`),
       * `γ_8 = γ_0 γ_1 γ_2 γ_3 γ_4 γ_5 γ_6 γ_7` (`p = 8` in `D=8`, `p = 1` in `D=9`): `-8 → -7`.
3. **Concrete `16 × 16` Complex Realization via Monomial Gaussian-Integer Matrices**:
   Builds the exact 4-qubit Pauli tensor-product generators `gamma16 : Fin 9 → Matrix (Fin 16) (Fin 16) ℂ`
   via fast monomial `ℤ[i]` reflection, proving `{γ_I, γ_J} = 2 δ_{IJ} I_{16}`,
   `γ_8 = γ_0 ⋯ γ_7`, non-vanishing of `1, Γ_4, Γ_inter, γ_8`, and all four `D = 8 → 9`
   `16 × 16` matrix ladder eigenvalues (over char-`0` `ℂ`).
4. **Algebraic Partial `X^9` Ward-Damping Decomposition Identity & Inter-Band Exciton Deepening**:
   - Purely algebraic real-number decomposition identity for additive damping `γ_tot = γ_{1..8} + γ_9`
     (`γ_{1..8} > 0`, `γ_9 ≥ 0`) and linear vertex equation `Λ = 1 + (α γ_9 / γ_tot) Λ`:
     cancelling fraction `α ∈ [0, 1]` yields `Λ = γ_tot / γ_BS ≥ 1` with positive floor `γ_BS ≥ γ_{1..8} > 0`
     (algebraic identity only — does NOT derive the Keldysh/Matsubara Ward identity from QFT).
   - Exact chirality-flip (`I = 1..8`) vs chirality-same (`I = 9`) decomposition proving that
     adding `Γ^9` deepens the inter-band attractive ladder coupling from `(c_flip = -2, c_same = 0; total -2)`
     in `D = 8` to `(c_flip = -2, c_same = -1; total -3)` in `D = 9` while keeping intra-band `Γ_4` at `+1`.
-/

open scoped BigOperators Matrix
open Complex Matrix

namespace OSTQD_BFSS_HOLONOMY_QRF

/-! ### Part 1: Abstract `Cl(D)` General `p`-Form Ladder Theorem & `Spin(9)` Corollaries -/

/-- Ordered Clifford product `Γ_l = ∏_{k ∈ l} γ_k` in an associative ring `R`. -/
def cliffordProd {D : ℕ} {R : Type*} [Ring R] (γ : Fin D → R) : List (Fin D) → R
  | [] => 1
  | a :: l => γ a * cliffordProd γ l

/-- Commutation sign of `γ k` with `cliffordProd γ l` when `k ∉ l`. -/
lemma clifford_mul_prod_of_not_mem {D : ℕ} {R : Type*} [Ring R] (γ : Fin D → R)
    (hanti : ∀ i j : Fin D, i ≠ j → γ i * γ j = -(γ j * γ i))
    (k : Fin D) : ∀ (l : List (Fin D)), k ∉ l →
    γ k * cliffordProd γ l = (-1 : R) ^ l.length * (cliffordProd γ l * γ k)
  | [], _ => by simp [cliffordProd]
  | a :: l, hk => by
    have hka : k ≠ a := fun h => hk (by simp [h])
    have hkl : k ∉ l := fun h => hk (List.mem_cons_of_mem a h)
    have ih := clifford_mul_prod_of_not_mem γ hanti k l hkl
    calc γ k * cliffordProd γ (a :: l)
        = (γ k * γ a) * cliffordProd γ l := by simp [cliffordProd, mul_assoc]
      _ = (-(γ a * γ k)) * cliffordProd γ l := by rw [hanti k a hka]
      _ = -(γ a * (γ k * cliffordProd γ l)) := by simp [mul_assoc]
      _ = -(γ a * ((-1 : R) ^ l.length * (cliffordProd γ l * γ k))) := by rw [ih]
      _ = (-1 : R) ^ (l.length + 1) * (cliffordProd γ (a :: l) * γ k) := by
          have hcomm : ∀ (n : ℕ) (x : R), x * (-1 : R) ^ n = (-1 : R) ^ n * x := by
            intro n x; induction n with
            | zero => simp
            | succ n ih => rw [pow_succ, ← mul_assoc, ih]; simp
          rw [pow_succ, ← mul_assoc, hcomm, mul_assoc]
          simp [cliffordProd, mul_assoc]

/-- Sandwiching sign `γ k * Γ_l * γ k = (-1)^{|l|} Γ_l` when `k ∉ l`. -/
lemma clifford_conj_of_not_mem {D : ℕ} {R : Type*} [Ring R] (γ : Fin D → R)
    (hsq : ∀ i : Fin D, γ i * γ i = 1)
    (hanti : ∀ i j : Fin D, i ≠ j → γ i * γ j = -(γ j * γ i))
    {k : Fin D} {l : List (Fin D)} (hk : k ∉ l) :
    γ k * cliffordProd γ l * γ k = (-1 : R) ^ l.length * cliffordProd γ l := by
  rw [clifford_mul_prod_of_not_mem γ hanti k l hk, mul_assoc, mul_assoc, hsq k, mul_one]

/-- Sandwiching sign `γ k * Γ_l * γ k = -((-1)^{|l|} Γ_l)` when `k ∈ l` and `l.Nodup`. -/
lemma clifford_conj_of_mem {D : ℕ} {R : Type*} [Ring R] (γ : Fin D → R)
    (hsq : ∀ i : Fin D, γ i * γ i = 1)
    (hanti : ∀ i j : Fin D, i ≠ j → γ i * γ j = -(γ j * γ i))
    (k : Fin D) : ∀ (l : List (Fin D)), l.Nodup → k ∈ l →
    γ k * cliffordProd γ l * γ k = -((-1 : R) ^ l.length * cliffordProd γ l)
  | [], _, hk => by simp at hk
  | a :: l, hnd, hk => by
    rw [List.nodup_cons] at hnd
    obtain ⟨hanot, hlnd⟩ := hnd
    have hcomm : ∀ (n : ℕ) (x : R), x * (-1 : R) ^ n = (-1 : R) ^ n * x := by
      intro n x; induction n with
      | zero => simp
      | succ n ih => rw [pow_succ, ← mul_assoc, ih]; simp
    rcases List.mem_cons.mp hk with rfl | hkl
    · have hmul := clifford_mul_prod_of_not_mem γ hanti k l hanot
      have hcomm_prod : cliffordProd γ l * γ k = (-1 : R) ^ l.length * (γ k * cliffordProd γ l) := by
        rw [hmul, ← mul_assoc, ← pow_add]
        have heven : (-1 : R) ^ (l.length + l.length) = 1 := by
          rw [← two_mul, pow_mul]; norm_num
        rw [heven, one_mul]
      calc γ k * cliffordProd γ (k :: l) * γ k
          = (γ k * γ k) * (cliffordProd γ l * γ k) := by simp [cliffordProd, mul_assoc]
        _ = cliffordProd γ l * γ k := by rw [hsq k, one_mul]
        _ = (-1 : R) ^ l.length * (γ k * cliffordProd γ l) := hcomm_prod
        _ = -((-1 : R) ^ (l.length + 1) * cliffordProd γ (k :: l)) := by
            rw [pow_succ]; simp [cliffordProd]
    · have hka : k ≠ a := fun h => hanot (h ▸ hkl)
      have ih := clifford_conj_of_mem γ hsq hanti k l hlnd hkl
      calc γ k * cliffordProd γ (a :: l) * γ k
          = (γ k * γ a) * (cliffordProd γ l * γ k) := by simp [cliffordProd, mul_assoc]
        _ = (-(γ a * γ k)) * (cliffordProd γ l * γ k) := by rw [hanti k a hka]
        _ = -(γ a * (γ k * cliffordProd γ l * γ k)) := by simp [mul_assoc]
        _ = -(γ a * -((-1 : R) ^ l.length * cliffordProd γ l)) := by rw [ih]
        _ = (-1 : R) ^ l.length * (γ a * cliffordProd γ l) := by
            rw [mul_neg, neg_neg, ← mul_assoc, hcomm, mul_assoc]
        _ = -((-1 : R) ^ (l.length + 1) * cliffordProd γ (a :: l)) := by
            rw [pow_succ]; simp [cliffordProd]

/-- **General Abstract Clifford `p`-Form Bethe–Salpeter Ladder Theorem**:
    For ANY dimension `D`, ANY Clifford ring `R` with generators `γ : Fin D → R`, and ANY
    duplicate-free index list `l : List (Fin D)` of length `p = l.length`:
      `∑_{I : Fin D} γ_I Γ_l γ_I = (-1)^p (D - 2 p) · Γ_l`. -/
theorem clifford_pform_ladder_eigenvalue {D : ℕ} {R : Type*} [Ring R] (γ : Fin D → R)
    (hsq : ∀ i : Fin D, γ i * γ i = 1)
    (hanti : ∀ i j : Fin D, i ≠ j → γ i * γ j = -(γ j * γ i))
    (l : List (Fin D)) (hnd : l.Nodup) :
    (∑ i : Fin D, γ i * cliffordProd γ l * γ i) =
      ((((-1 : ℤ) ^ l.length * ((D : ℤ) - 2 * (l.length : ℤ)) : ℤ) : R)) * cliffordProd γ l := by
  have hterm : ∀ i : Fin D,
      γ i * cliffordProd γ l * γ i =
        (if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length) * cliffordProd γ l := by
    intro i
    by_cases hi : i ∈ l
    · simp only [hi, ↓reduceIte, neg_mul]
      exact clifford_conj_of_mem γ hsq hanti i l hnd hi
    · simp only [hi, ↓reduceIte]
      exact clifford_conj_of_not_mem γ hsq hanti hi
  have hcard_mem : (Finset.univ.filter (fun i : Fin D => i ∈ l)).card = l.length := by
    have heq : Finset.univ.filter (fun i : Fin D => i ∈ l) = l.toFinset := by
      ext i; simp
    rw [heq, List.toFinset_card_of_nodup hnd]
  have hcard_not : (Finset.univ.filter (fun i : Fin D => i ∉ l)).card = D - l.length := by
    have hsum_c := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (Fin D)))
      (p := fun i => i ∈ l)
    rw [Finset.card_univ, Fintype.card_fin, hcard_mem] at hsum_c
    omega
  have hle_D : l.length ≤ D := by
    have hsub := Finset.card_le_univ (l.toFinset)
    rw [List.toFinset_card_of_nodup hnd, Fintype.card_fin] at hsub
    exact hsub
  calc ∑ i : Fin D, γ i * cliffordProd γ l * γ i
      = (∑ i : Fin D, if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length) * cliffordProd γ l := by
        rw [Finset.sum_mul]
        exact Finset.sum_congr rfl fun i _ => hterm i
    _ = ((((-1 : ℤ) ^ l.length * ((D : ℤ) - 2 * (l.length : ℤ)) : ℤ) : R)) * cliffordProd γ l := by
        congr 1
        have hsplit := (Finset.sum_filter_add_sum_filter_not (Finset.univ : Finset (Fin D))
          (fun i => i ∈ l) (fun i => if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length)).symm
        rw [hsplit]
        have hs1 : ∑ i ∈ Finset.univ.filter (fun i : Fin D => i ∈ l),
            (if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length) =
            (l.length : R) * -((-1 : R) ^ l.length) := by
          calc ∑ i ∈ Finset.univ.filter (fun i : Fin D => i ∈ l),
                (if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length)
              = ∑ _i ∈ Finset.univ.filter (fun i : Fin D => i ∈ l), -((-1 : R) ^ l.length) :=
                Finset.sum_congr rfl fun i hi => by simp [(Finset.mem_filter.mp hi).2]
            _ = (l.length : R) * -((-1 : R) ^ l.length) := by
                rw [Finset.sum_const, hcard_mem, nsmul_eq_mul]
        have hs2 : ∑ i ∈ Finset.univ.filter (fun i : Fin D => i ∉ l),
            (if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length) =
            ((D - l.length : ℕ) : R) * (-1 : R) ^ l.length := by
          calc ∑ i ∈ Finset.univ.filter (fun i : Fin D => i ∉ l),
                (if i ∈ l then -((-1 : R) ^ l.length) else (-1 : R) ^ l.length)
              = ∑ _i ∈ Finset.univ.filter (fun i : Fin D => i ∉ l), (-1 : R) ^ l.length :=
                Finset.sum_congr rfl fun i hi => by simp [(Finset.mem_filter.mp hi).2]
            _ = ((D - l.length : ℕ) : R) * (-1 : R) ^ l.length := by
                rw [Finset.sum_const, hcard_not, nsmul_eq_mul]
        rw [hs1, hs2]
        have hcast_sub : (((D - l.length : ℕ) : ℤ) : R) = ((D : ℤ) : R) - ((l.length : ℤ) : R) := by
          rw [Nat.cast_sub hle_D]; push_cast; rfl
        have hsub_nat : ((D - l.length : ℕ) : R) = (D : R) - (l.length : R) := by
          simpa using hcast_sub
        rw [hsub_nat]
        have hz : ((l.length : ℤ) * -((-1 : ℤ) ^ l.length) +
            ((D : ℤ) - (l.length : ℤ)) * (-1 : ℤ) ^ l.length) =
            (-1 : ℤ) ^ l.length * ((D : ℤ) - 2 * (l.length : ℤ)) := by ring
        have hR := congr_arg (Int.cast : ℤ → R) hz
        simpa using hR

/-- **Odd-Dimensional Kernel Triviality (`D = 9`, Integer / Characteristic-`0` Statement)**:
    In `ℤ`, EVERY pure `p`-form ladder eigenvalue `(-1)^p (9 - 2p)` is strictly nonzero
    (hence nonzero in every characteristic-`0` complex Clifford representation such as the
    concrete `16 × 16` realization in `spin9_concrete_16x16_realization`, where e.g. `-3 ≠ 0`,
    whereas finite-characteristic rings such as char `3` can annihilate `-3`). -/
theorem spin9_odd_dim_pform_eigenvalue_ne_zero (p : ℕ) :
    ((-1 : ℤ) ^ p * (9 - 2 * (p : ℤ))) ≠ 0 := by
  intro h0
  rcases mul_eq_zero.mp h0 with hsign | hodd
  · have habs : |(-1 : ℤ) ^ p| = 1 := by simp
    rw [hsign] at habs; norm_num at habs
  · omega

/-- **Exact Abstract `Spin(9)` `D = 8 → 9` Bethe–Salpeter Ladder Eigenvalue Shifts**:
    For ANY Clifford ring `R` with `γ : Fin 9 → R` (`γ_i² = 1`, `γ_i γ_j = -γ_j γ_i`,
    `γ_8 = γ_0 γ_1 γ_2 γ_3 γ_4 γ_5 γ_6 γ_7`):
    - `1`: `8 → 9`,
    - `Γ_4 = γ_0 γ_1 γ_2 γ_3`: `0 → +1`,
    - `Γ_3 = γ_0 γ_1 γ_2` (hence `Γ_inter = i γ_0 γ_1 γ_2`): `-2 → -3`,
    - `γ_8`: `-8 → -7`. -/
theorem spin9_abstract_d8_to_d9_ladder_shifts {R : Type*} [Ring R] (γ : Fin 9 → R)
    (hsq : ∀ i : Fin 9, γ i * γ i = 1)
    (hanti : ∀ i j : Fin 9, i ≠ j → γ i * γ j = -(γ j * γ i))
    (hchir : γ 8 = γ 0 * γ 1 * γ 2 * γ 3 * γ 4 * γ 5 * γ 6 * γ 7) :
    let γ8 : Fin 8 → R := fun i => γ i.castSucc
    let Γ4 : R := γ 0 * γ 1 * γ 2 * γ 3
    let Γ3 : R := γ 0 * γ 1 * γ 2
    ((∑ i : Fin 8, γ8 i * (1 : R) * γ8 i) = (8 : R) ∧ (∑ i : Fin 9, γ i * (1 : R) * γ i) = (9 : R)) ∧
    ((∑ i : Fin 8, γ8 i * Γ4 * γ8 i) = 0 ∧ (∑ i : Fin 9, γ i * Γ4 * γ i) = Γ4) ∧
    ((∑ i : Fin 8, γ8 i * Γ3 * γ8 i) = -2 * Γ3 ∧ (∑ i : Fin 9, γ i * Γ3 * γ i) = -3 * Γ3) ∧
    ((∑ i : Fin 8, γ8 i * γ 8 * γ8 i) = -8 * γ 8 ∧ (∑ i : Fin 9, γ i * γ 8 * γ i) = -7 * γ 8) := by
  intro γ8 Γ4 Γ3
  have hsq8 : ∀ i : Fin 8, γ8 i * γ8 i = 1 := fun i => hsq i.castSucc
  have hanti8 : ∀ i j : Fin 8, i ≠ j → γ8 i * γ8 j = -(γ8 j * γ8 i) := fun i j hij =>
    hanti i.castSucc j.castSucc (by simpa [Fin.ext_iff] using hij)
  have h0_8 := clifford_pform_ladder_eigenvalue γ8 hsq8 hanti8 [] (by decide)
  have h0_9 := clifford_pform_ladder_eigenvalue γ hsq hanti [] (by decide)
  have h4_8 := clifford_pform_ladder_eigenvalue γ8 hsq8 hanti8 [0, 1, 2, 3] (by decide)
  have h4_9 := clifford_pform_ladder_eigenvalue γ hsq hanti [0, 1, 2, 3] (by decide)
  have h3_8 := clifford_pform_ladder_eigenvalue γ8 hsq8 hanti8 [0, 1, 2] (by decide)
  have h3_9 := clifford_pform_ladder_eigenvalue γ hsq hanti [0, 1, 2] (by decide)
  have h8_8 := clifford_pform_ladder_eigenvalue γ8 hsq8 hanti8 [0, 1, 2, 3, 4, 5, 6, 7] (by decide)
  have h8_9 := clifford_pform_ladder_eigenvalue γ hsq hanti [8] (by decide)
  have hp4_8 : cliffordProd γ8 [0, 1, 2, 3] = Γ4 := by simp [cliffordProd, γ8, Γ4, mul_assoc]
  have hp4_9 : cliffordProd γ [0, 1, 2, 3] = Γ4 := by simp [cliffordProd, Γ4, mul_assoc]
  have hp3_8 : cliffordProd γ8 [0, 1, 2] = Γ3 := by simp [cliffordProd, γ8, Γ3, mul_assoc]
  have hp3_9 : cliffordProd γ [0, 1, 2] = Γ3 := by simp [cliffordProd, Γ3, mul_assoc]
  have hp8_8 : cliffordProd γ8 [0, 1, 2, 3, 4, 5, 6, 7] = γ 8 := by
    rw [hchir]; simp [cliffordProd, γ8, mul_assoc]
  have hp8_9 : cliffordProd γ [8] = γ 8 := by simp [cliffordProd]
  rw [hp4_8] at h4_8; rw [hp4_9] at h4_9
  rw [hp3_8] at h3_8; rw [hp3_9] at h3_9
  rw [hp8_8] at h8_8; rw [hp8_9] at h8_9
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · simpa [cliffordProd] using h0_8
  · simpa [cliffordProd] using h0_9
  · simpa using h4_8
  · simpa using h4_9
  · simpa using h3_8
  · simpa using h3_9
  · simpa using h8_8
  · simpa using h8_9

/-! ### Part 2: Concrete `16 × 16` Gaussian-Integer Realization of `Spin(9)` -/

/-- Exact Gaussian integers `ℤ[i]` (`re + im * i`) for fast kernel verification of `16 × 16`
    Clifford matrices. -/
structure GaussInt where
  re : ℤ
  im : ℤ
  deriving DecidableEq, Repr

namespace GaussInt
def zero : GaussInt := ⟨0, 0⟩
def one : GaussInt := ⟨1, 0⟩
def imUnit : GaussInt := ⟨0, 1⟩
def add (x y : GaussInt) : GaussInt := ⟨x.re + y.re, x.im + y.im⟩
def neg (x : GaussInt) : GaussInt := ⟨-x.re, -x.im⟩
def mul (x y : GaussInt) : GaussInt := ⟨x.re * y.re - x.im * y.im, x.re * y.im + x.im * y.re⟩
instance : Zero GaussInt := ⟨zero⟩
instance : One GaussInt := ⟨one⟩
instance : Add GaussInt := ⟨add⟩
instance : Neg GaussInt := ⟨neg⟩
instance : Mul GaussInt := ⟨mul⟩

def toComplex (x : GaussInt) : ℂ := (x.re : ℂ) + (x.im : ℂ) * Complex.I

private lemma toComplex_zero : toComplex 0 = 0 := by
  change ((0 : ℤ) : ℂ) + ((0 : ℤ) : ℂ) * Complex.I = 0; simp
private lemma toComplex_one : toComplex 1 = 1 := by
  change ((1 : ℤ) : ℂ) + ((0 : ℤ) : ℂ) * Complex.I = 1; simp
private lemma toComplex_imUnit : toComplex imUnit = Complex.I := by simp [toComplex, imUnit]
private lemma toComplex_add (x y : GaussInt) : toComplex (x + y) = toComplex x + toComplex y := by
  change ((x.re + y.re : ℤ) : ℂ) + ((x.im + y.im : ℤ) : ℂ) * Complex.I =
    ((x.re : ℂ) + (x.im : ℂ) * Complex.I) + ((y.re : ℂ) + (y.im : ℂ) * Complex.I)
  push_cast; ring
private lemma toComplex_neg (x : GaussInt) : toComplex (-x) = -toComplex x := by
  change ((-x.re : ℤ) : ℂ) + ((-x.im : ℤ) : ℂ) * Complex.I = -((x.re : ℂ) + (x.im : ℂ) * Complex.I)
  push_cast; ring
private lemma toComplex_mul (x y : GaussInt) : toComplex (x * y) = toComplex x * toComplex y := by
  change ((x.re * y.re - x.im * y.im : ℤ) : ℂ) + ((x.re * y.im + x.im * y.re : ℤ) : ℂ) * Complex.I =
    ((x.re : ℂ) + (x.im : ℂ) * Complex.I) * ((y.re : ℂ) + (y.im : ℂ) * Complex.I)
  push_cast
  linear_combination -(x.im : ℂ) * (y.im : ℂ) * Complex.I_sq
end GaussInt

/-- Bit extraction `(r >>> bit) % 2` for 4-qubit index `r : Fin 16`. -/
def bitAt (r : Fin 16) (b : Nat) : Nat := (r.val / (2 ^ b)) % 2

/-- Sign `(-1)^{bit}` in `ℤ`. -/
def zSign (r : Fin 16) (b : Nat) : ℤ := if bitAt r b = 0 then 1 else -1

/-- Monomial column action `col(I, r)` and nonzero phase `val(I, r) ∈ {±1, ±i}` of the 9
    `16 × 16` `Spin(9)` generators `γ_0..γ_8` (4-qubit Jordan-Wigner Pauli tensor products):
    - `γ_{2q}   = σ_z^{⊗ q} ⊗ σ_x ⊗ I^{⊗ (3-q)}` (`q = 0,1,2,3`),
    - `γ_{2q+1} = σ_z^{⊗ q} ⊗ σ_y ⊗ I^{⊗ (3-q)}` (`q = 0,1,2,3`),
    - `γ_8      = σ_z ⊗ σ_z ⊗ σ_z ⊗ σ_z = γ_0 γ_1 γ_2 γ_3 γ_4 γ_5 γ_6 γ_7`. -/
def gamma16Col (I : Fin 9) (r : Fin 16) : Fin 16 :=
  match I.val with
  | 0 | 1 => ⟨r.val ^^^ 8, by fin_cases r <;> decide⟩
  | 2 | 3 => ⟨r.val ^^^ 4, by fin_cases r <;> decide⟩
  | 4 | 5 => ⟨r.val ^^^ 2, by fin_cases r <;> decide⟩
  | 6 | 7 => ⟨r.val ^^^ 1, by fin_cases r <;> decide⟩
  | _ => r

def gamma16Phase (I : Fin 9) (r : Fin 16) : GaussInt :=
  let s3 := zSign r 3; let s2 := zSign r 2; let s1 := zSign r 1; let s0 := zSign r 0
  match I.val with
  | 0 => ⟨1, 0⟩
  | 1 => ⟨0, -s3⟩
  | 2 => ⟨s3, 0⟩
  | 3 => ⟨0, -(s3 * s2)⟩
  | 4 => ⟨s3 * s2, 0⟩
  | 5 => ⟨0, -(s3 * s2 * s1)⟩
  | 6 => ⟨s3 * s2 * s1, 0⟩
  | 7 => ⟨0, -(s3 * s2 * s1 * s0)⟩
  | _ => ⟨s3 * s2 * s1 * s0, 0⟩

/-- Concrete `16 × 16` complex `Spin(9)` Clifford matrices `gamma16Mat I`. -/
def gamma16Mat (I : Fin 9) : Matrix (Fin 16) (Fin 16) ℂ :=
  fun r c => if c = gamma16Col I r then (gamma16Phase I r).toComplex else 0

/-- Fast monomial composition lemma: multiplying `gamma16Mat I` on the left of ANY matrix `M`. -/
private lemma gamma16Mat_mul_apply (I : Fin 9) (M : Matrix (Fin 16) (Fin 16) ℂ) (r c : Fin 16) :
    (gamma16Mat I * M) r c = (gamma16Phase I r).toComplex * M (gamma16Col I r) c := by
  simp only [Matrix.mul_apply, gamma16Mat]
  rw [Finset.sum_eq_single (gamma16Col I r)]
  · simp
  · intro k _ hk; simp [hk]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- **Concrete `16 × 16` `Spin(9)` Realization Theorem**:
    Certifies via exact `ℤ[i]` kernel computation that `gamma16Mat : Fin 9 → Matrix (Fin 16) (Fin 16) ℂ`
    obeys:
    1. `γ_I² = I_{16}` and `γ_I γ_J = -γ_J γ_I` (`I ≠ J`) for ALL `I, J ∈ Fin 9`,
    2. `γ_8 = γ_0 γ_1 γ_2 γ_3 γ_4 γ_5 γ_6 γ_7`,
    3. Non-degeneracy: `Γ_4 ≠ 0`, `Γ_inter = i γ_0 γ_1 γ_2 ≠ 0`, `γ_8 ≠ 0`,
    4. Exact `16 × 16` matrix `D = 8 → 9` ladder eigenvalues:
       `1 : 8 → 9`, `Γ_4 : 0 → +1`, `Γ_inter : -2 → -3`, `γ_8 : -8 → -7`. -/
theorem spin9_concrete_16x16_realization :
    (∀ I : Fin 9, gamma16Mat I * gamma16Mat I = 1) ∧
    (∀ I J : Fin 9, I ≠ J → gamma16Mat I * gamma16Mat J = -(gamma16Mat J * gamma16Mat I)) ∧
    (gamma16Mat 8 =
      gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3 *
      gamma16Mat 4 * gamma16Mat 5 * gamma16Mat 6 * gamma16Mat 7) ∧
    (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3 ≠ 0) ∧
    (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2) ≠ 0) ∧
    (gamma16Mat 8 ≠ 0) ∧
    ((∑ i : Fin 8, gamma16Mat i.castSucc * (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3) * gamma16Mat i.castSucc) = 0) ∧
    ((∑ i : Fin 9, gamma16Mat i * (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3) * gamma16Mat i) =
      gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3) ∧
    ((∑ i : Fin 8, gamma16Mat i.castSucc * (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)) * gamma16Mat i.castSucc) =
      (-2 : ℂ) • (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2))) ∧
    ((∑ i : Fin 9, gamma16Mat i * (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)) * gamma16Mat i) =
      (-3 : ℂ) • (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2))) ∧
    ((∑ i : Fin 8, gamma16Mat i.castSucc * gamma16Mat 8 * gamma16Mat i.castSucc) = (-8 : ℂ) • gamma16Mat 8) ∧
    ((∑ i : Fin 9, gamma16Mat i * gamma16Mat 8 * gamma16Mat i) = (-7 : ℂ) • gamma16Mat 8) := by
  have hsq_col : ∀ I : Fin 9, ∀ r : Fin 16, gamma16Col I (gamma16Col I r) = r := by decide
  have hsq_ph : ∀ I : Fin 9, ∀ r : Fin 16,
      gamma16Phase I r * gamma16Phase I (gamma16Col I r) = 1 := by decide
  have hanti_col : ∀ I J : Fin 9, ∀ r : Fin 16,
      gamma16Col J (gamma16Col I r) = gamma16Col I (gamma16Col J r) := by decide
  have hanti_ph : ∀ I J : Fin 9, I ≠ J → ∀ r : Fin 16,
      gamma16Phase I r * gamma16Phase J (gamma16Col I r) =
        -(gamma16Phase J r * gamma16Phase I (gamma16Col J r)) := by decide
  have hchir_col : ∀ r : Fin 16,
      gamma16Col 7 (gamma16Col 6 (gamma16Col 5 (gamma16Col 4
        (gamma16Col 3 (gamma16Col 2 (gamma16Col 1 (gamma16Col 0 r))))))) = gamma16Col 8 r := by decide
  have hchir_ph : ∀ r : Fin 16,
      let r1 := gamma16Col 0 r
      let r2 := gamma16Col 1 r1
      let r3 := gamma16Col 2 r2
      let r4 := gamma16Col 3 r3
      let r5 := gamma16Col 4 r4
      let r6 := gamma16Col 5 r5
      let r7 := gamma16Col 6 r6
      gamma16Phase 0 r * gamma16Phase 1 r1 * gamma16Phase 2 r2 * gamma16Phase 3 r3 *
      gamma16Phase 4 r4 * gamma16Phase 5 r5 * gamma16Phase 6 r6 * gamma16Phase 7 r7 =
        gamma16Phase 8 r := by decide
  have hsq : ∀ I : Fin 9, gamma16Mat I * gamma16Mat I = 1 := by
    intro I; ext r c
    rw [gamma16Mat_mul_apply]
    simp only [gamma16Mat, Matrix.one_apply, hsq_col I r]
    by_cases hrc : c = r
    · subst hrc
      simp only [↓reduceIte, ← GaussInt.toComplex_mul, hsq_ph I c, GaussInt.toComplex_one]
    · simp [hrc, Ne.symm hrc]
  have hanti : ∀ I J : Fin 9, I ≠ J → gamma16Mat I * gamma16Mat J = -(gamma16Mat J * gamma16Mat I) := by
    intro I J hIJ; ext r c
    simp only [Matrix.neg_apply, gamma16Mat_mul_apply, gamma16Mat, hanti_col I J r]
    by_cases hc : c = gamma16Col I (gamma16Col J r)
    · simp only [hc, ↓reduceIte, ← GaussInt.toComplex_mul, ← GaussInt.toComplex_neg, hanti_ph I J hIJ r]
    · simp [hc]
  have hchir : gamma16Mat 8 =
      gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3 *
      gamma16Mat 4 * gamma16Mat 5 * gamma16Mat 6 * gamma16Mat 7 := by
    ext r c
    simp only [Matrix.mul_assoc, gamma16Mat_mul_apply, gamma16Mat, hchir_col r]
    by_cases hc : c = gamma16Col 8 r
    · simp only [hc, ↓reduceIte]
      have hph := congr_arg GaussInt.toComplex (hchir_ph r)
      simp only [GaussInt.toComplex_mul] at hph
      rw [← hph]; ring
    · simp [hc]
  obtain ⟨_, ⟨h4_8, h4_9⟩, ⟨h3_8, h3_9⟩, ⟨h8_8, h8_9⟩⟩ :=
    spin9_abstract_d8_to_d9_ladder_shifts gamma16Mat hsq hanti hchir
  -- Non-degeneracy witnesses at explicit entry (0, c)
  have hΓ4_nz : gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2 * gamma16Mat 3 ≠ 0 := by
    intro h0
    have he := congr_fun (congr_fun h0 0) 0
    simp only [Matrix.mul_assoc, gamma16Mat_mul_apply, gamma16Mat, Matrix.zero_apply] at he
    have hc0 : gamma16Col 3 (gamma16Col 2 (gamma16Col 1 (gamma16Col 0 0))) = 0 := by decide
    have hp0 : gamma16Phase 0 0 * gamma16Phase 1 (gamma16Col 0 0) *
        gamma16Phase 2 (gamma16Col 1 (gamma16Col 0 0)) *
        gamma16Phase 3 (gamma16Col 2 (gamma16Col 1 (gamma16Col 0 0))) = ⟨-1, 0⟩ := by decide
    simp only [hc0, ↓reduceIte] at he
    have hp_c := congr_arg GaussInt.toComplex hp0
    simp only [GaussInt.toComplex_mul] at hp_c
    have hv : (⟨-1, 0⟩ : GaussInt).toComplex = (-1 : ℂ) := by simp [GaussInt.toComplex]
    rw [hv] at hp_c
    have he' : (-1 : ℂ) = 0 := by linear_combination he - hp_c
    norm_num at he'
  have hΓ3_nz : Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2) ≠ 0 := by
    intro h0
    have he := congr_fun (congr_fun h0 0) 4
    simp only [Matrix.smul_apply, smul_eq_mul, Matrix.mul_assoc, gamma16Mat_mul_apply,
      gamma16Mat, Matrix.zero_apply] at he
    have hc0 : gamma16Col 2 (gamma16Col 1 (gamma16Col 0 0)) = 4 := by decide
    have hp0 : gamma16Phase 0 0 * gamma16Phase 1 (gamma16Col 0 0) *
        gamma16Phase 2 (gamma16Col 1 (gamma16Col 0 0)) = ⟨0, 1⟩ := by decide
    simp only [hc0, ↓reduceIte] at he
    have hp_c := congr_arg GaussInt.toComplex hp0
    simp only [GaussInt.toComplex_mul] at hp_c
    have hv : (⟨0, 1⟩ : GaussInt).toComplex = Complex.I := by simp [GaussInt.toComplex]
    rw [hv] at hp_c
    have he' : Complex.I * Complex.I = 0 := by
      have h1 : (gamma16Phase 0 0).toComplex * ((gamma16Phase 1 (gamma16Col 0 0)).toComplex *
          (gamma16Phase 2 (gamma16Col 1 (gamma16Col 0 0))).toComplex) = Complex.I := by
        linear_combination hp_c
      rw [h1] at he; exact he
    rw [Complex.I_mul_I] at he'; norm_num at he'
  have hγ8_nz : gamma16Mat 8 ≠ 0 := by
    intro h0
    have he := congr_fun (congr_fun h0 0) 0
    have hval : gamma16Mat 8 0 0 = 1 := by
      simp only [gamma16Mat]
      have hc : gamma16Col 8 0 = 0 := by decide
      have hp : gamma16Phase 8 0 = 1 := by decide
      simp only [hc, ↓reduceIte, hp, GaussInt.toComplex_one]
    rw [hval] at he
    simp at he
  have hnat_smul : ∀ (n : ℕ) (M : Matrix (Fin 16) (Fin 16) ℂ),
      (n : Matrix (Fin 16) (Fin 16) ℂ) * M = (n : ℂ) • M := by
    intro n M
    rw [← nsmul_one, Matrix.smul_mul, Matrix.one_mul, ← Nat.cast_smul_eq_nsmul ℂ]
  have h3_8_I : (∑ i : Fin 8, gamma16Mat i.castSucc * (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)) * gamma16Mat i.castSucc) =
      (-2 : ℂ) • (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)) := by
    simp only [Matrix.mul_smul, Matrix.smul_mul, ← Finset.smul_sum, h3_8]
    have h2 : (2 : Matrix (Fin 16) (Fin 16) ℂ) * (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2) =
        (2 : ℂ) • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2) := by
      simpa using hnat_smul 2 (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)
    rw [neg_mul, h2, ← neg_smul, smul_comm]
  have h3_9_I : (∑ i : Fin 9, gamma16Mat i * (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)) * gamma16Mat i) =
      (-3 : ℂ) • (Complex.I • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)) := by
    simp only [Matrix.mul_smul, Matrix.smul_mul, ← Finset.smul_sum, h3_9]
    have h3 : (3 : Matrix (Fin 16) (Fin 16) ℂ) * (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2) =
        (3 : ℂ) • (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2) := by
      simpa using hnat_smul 3 (gamma16Mat 0 * gamma16Mat 1 * gamma16Mat 2)
    rw [neg_mul, h3, ← neg_smul, smul_comm]
  have h8_8' : (∑ i : Fin 8, gamma16Mat i.castSucc * gamma16Mat 8 * gamma16Mat i.castSucc) = (-8 : ℂ) • gamma16Mat 8 := by
    rw [h8_8, neg_mul]
    have h8 : (8 : Matrix (Fin 16) (Fin 16) ℂ) * gamma16Mat 8 = (8 : ℂ) • gamma16Mat 8 := by
      simpa using hnat_smul 8 (gamma16Mat 8)
    rw [h8, ← neg_smul]
  have h8_9' : (∑ i : Fin 9, gamma16Mat i * gamma16Mat 8 * gamma16Mat i) = (-7 : ℂ) • gamma16Mat 8 := by
    rw [h8_9, neg_mul]
    have h7 : (7 : Matrix (Fin 16) (Fin 16) ℂ) * gamma16Mat 8 = (7 : ℂ) • gamma16Mat 8 := by
      simpa using hnat_smul 7 (gamma16Mat 8)
    rw [h7, ← neg_smul]
  exact ⟨hsq, hanti, hchir, hΓ4_nz, hΓ3_nz, hγ8_nz, h4_8, h4_9, h3_8_I, h3_9_I, h8_8', h8_9'⟩

/-! ### Part 3: Partial `X^9` Ward-Damping Decomposition & Inter-Band Exciton Deepening -/

/-- **Algebraic Partial `X^9` Ward-Damping Decomposition Identity (`Γ_4`, `c_{1..8} = 0`, `c_9 = +1`)**:
    Verbatim scope: purely algebraic real-number decomposition and linear fixed-point identity
    (NOT a QFT derivation of the Keldysh/Matsubara Bethe–Salpeter Ward identity, which is verified
    numerically in `python/mod2_holonomy_d9_bs_2pi.py`). Given positive transverse damping `γ_{1..8} > 0`,
    ninth-matrix piece `γ_9 ≥ 0`, additive total `γ_tot = γ_{1..8} + γ_9`, and cancellation fraction
    `α ∈ [0, 1]`, the algebraic quantity `γ_BS = γ_tot - α γ_9` obeys:
    1. Exact residual decomposition `γ_BS = γ_{1..8} + (1 - α) γ_9` with strict positive damping floor
       `0 < γ_{1..8} ≤ γ_BS ≤ γ_tot` (no zero-width pole!),
    2. Unique solution of the `R-A` zero-frequency vertex equation
       `Λ = 1 + (α γ_9 / γ_tot) Λ ↔ Λ = γ_tot / γ_BS`,
    3. Exact Ward peak-enhancement bounds `1 ≤ γ_tot / γ_BS ≤ 1 + γ_9 / γ_{1..8}`, strictly `> 1`
       whenever `0 < α` and `0 < γ_9`, and saturating `γ_BS = γ_{1..8}` and `Λ = 1 + γ_9 / γ_{1..8}`
       at exact partial Ward cancellation `α = 1`. -/
theorem partial_X9_ward_damping_decomposition {γ_18 γ_9 α : ℝ}
    (h18 : 0 < γ_18) (h9 : 0 ≤ γ_9) (hα0 : 0 ≤ α) (hα1 : α ≤ 1) :
    let γ_tot : ℝ := γ_18 + γ_9
    let γ_BS : ℝ := γ_tot - α * γ_9
    (γ_BS = γ_18 + (1 - α) * γ_9) ∧
    (0 < γ_18 ∧ γ_18 ≤ γ_BS ∧ γ_BS ≤ γ_tot) ∧
    (∀ Λ : ℝ, Λ = 1 + (α * γ_9 / γ_tot) * Λ ↔ Λ = γ_tot / γ_BS) ∧
    (1 ≤ γ_tot / γ_BS ∧ γ_tot / γ_BS ≤ 1 + γ_9 / γ_18) ∧
    (0 < α → 0 < γ_9 → γ_BS < γ_tot ∧ 1 < γ_tot / γ_BS) ∧
    (α = 1 → γ_BS = γ_18 ∧ γ_tot / γ_BS = 1 + γ_9 / γ_18) := by
  intro γ_tot γ_BS
  have hdecomp : γ_BS = γ_18 + (1 - α) * γ_9 := by dsimp only [γ_tot, γ_BS]; ring
  have h1mα : 0 ≤ (1 - α) * γ_9 := mul_nonneg (by linarith) h9
  have hα9 : 0 ≤ α * γ_9 := mul_nonneg hα0 h9
  have hfloor : γ_18 ≤ γ_BS := by linarith
  have hBS_pos : 0 < γ_BS := lt_of_lt_of_le h18 hfloor
  have htot_pos : 0 < γ_tot := by dsimp only [γ_tot]; linarith
  have hBS_le_tot : γ_BS ≤ γ_tot := by dsimp only [γ_BS]; linarith
  have hBS_ne : γ_BS ≠ 0 := ne_of_gt hBS_pos
  have htot_ne : γ_tot ≠ 0 := ne_of_gt htot_pos
  have h18_ne : γ_18 ≠ 0 := ne_of_gt h18
  refine ⟨hdecomp, ⟨h18, hfloor, hBS_le_tot⟩, ?_, ⟨?_, ?_⟩, ?_, ?_⟩
  · intro Λ
    have hcoeff : 1 - α * γ_9 / γ_tot = γ_BS / γ_tot := by
      dsimp only [γ_BS]
      field_simp [htot_ne]
    constructor
    · intro h
      have h1 : (γ_BS / γ_tot) * Λ = 1 := by
        rw [← hcoeff]
        linarith
      have h2 : γ_BS * Λ = γ_tot := by
        rw [div_mul_eq_mul_div, div_eq_iff htot_ne] at h1
        linarith
      exact (eq_div_iff hBS_ne).mpr (by linarith)
    · intro h
      have h2 : Λ * γ_BS = γ_tot := (eq_div_iff hBS_ne).mp h
      have h3 : (1 - α * γ_9 / γ_tot) * Λ = 1 := by
        rw [hcoeff]
        field_simp [htot_ne]
        linarith
      linarith
  · rw [one_le_div hBS_pos]; exact hBS_le_tot
  · have hceil : 1 + γ_9 / γ_18 = γ_tot / γ_18 := by
      dsimp only [γ_tot]; field_simp [h18_ne]
    rw [hceil]
    exact div_le_div_of_nonneg_left (le_of_lt htot_pos) h18 hfloor
  · intro hαp h9p
    have hpos : 0 < α * γ_9 := mul_pos hαp h9p
    have hlt : γ_BS < γ_tot := by dsimp only [γ_BS]; linarith
    exact ⟨hlt, (one_lt_div hBS_pos).mpr hlt⟩
  · intro hαeq
    subst hαeq
    have hBS_eq : γ_BS = γ_18 := by dsimp only [γ_tot, γ_BS]; ring
    refine ⟨hBS_eq, ?_⟩
    rw [hBS_eq]
    dsimp only [γ_tot]
    field_simp [h18_ne]

/-- **Exact `D = 8 → 9` Chirality-Split & Attractive Inter-Band Exciton Kernel Deepening Identity**:
    For ANY associative Clifford ring `R` with `Spin(9)` generators `γ : Fin 9 → R`
    (`γ_i² = 1`, `γ_i γ_j = -γ_j γ_i`, `γ_8 = γ_0 ⋯ γ_7`), letting `Γ_4 = γ_0 γ_1 γ_2 γ_3`
    (intra-band `4`-form) and `Γ_3 = γ_0 γ_1 γ_2` (inter-band `3`-form, `Γ_inter = i Γ_3`):
    1. Exact chirality parities: `γ_8 Γ_4 = Γ_4 γ_8` (intra-band) and `γ_8 Γ_3 = -Γ_3 γ_8` (inter-band);
    2. Exact chirality-flip (`I ∈ Fin 8`) vs chirality-same (`I = 8`) ladder decomposition:
       - Inter-band `Γ_3`: `c_flip = -2` (`∑_{i<8} γ_i Γ_3 γ_i = -2 Γ_3`), `c_same = -1` (`γ_8 Γ_3 γ_8 = -Γ_3`),
         deepening total attractive coupling from `-2` (`D = 8`) to `-3` (`D = 9`, `(-3 : ℤ) < -2`);
       - Intra-band `Γ_4`: `c_flip = 0` (`∑_{i<8} γ_i Γ_4 γ_i = 0`), `c_same = +1` (`γ_8 Γ_4 γ_8 = +Γ_4`),
         shifting total coupling from `0` (`D = 8`) to `+1` (`D = 9`);
    3. For any positive kernel strengths `K_flip > 0`, `K_same > 0`, the total attractive inter-band
       coupling strictly deepens: `2 K_flip < 2 K_flip + K_same`. -/
theorem spin9_interband_exciton_deepening_split {R : Type*} [Ring R] (γ : Fin 9 → R)
    (hsq : ∀ i : Fin 9, γ i * γ i = 1)
    (hanti : ∀ i j : Fin 9, i ≠ j → γ i * γ j = -(γ j * γ i))
    (hchir : γ 8 = γ 0 * γ 1 * γ 2 * γ 3 * γ 4 * γ 5 * γ 6 * γ 7) :
    let γ8 : Fin 8 → R := fun i => γ i.castSucc
    let Γ4 : R := γ 0 * γ 1 * γ 2 * γ 3
    let Γ3 : R := γ 0 * γ 1 * γ 2
    (γ 8 * Γ4 = Γ4 * γ 8) ∧
    (γ 8 * Γ3 = -(Γ3 * γ 8)) ∧
    ((∑ i : Fin 8, γ8 i * Γ3 * γ8 i) = -2 * Γ3 ∧
      γ 8 * Γ3 * γ 8 = -Γ3 ∧
      (∑ i : Fin 9, γ i * Γ3 * γ i) = -3 * Γ3) ∧
    ((∑ i : Fin 8, γ8 i * Γ4 * γ8 i) = 0 ∧
      γ 8 * Γ4 * γ 8 = Γ4 ∧
      (∑ i : Fin 9, γ i * Γ4 * γ i) = Γ4) ∧
    (∀ K_flip K_same : ℝ, 0 < K_flip → 0 < K_same → 2 * K_flip < 2 * K_flip + K_same) := by
  intro γ8 Γ4 Γ3
  obtain ⟨_, ⟨h4_8, h4_9⟩, ⟨h3_8, h3_9⟩, _⟩ :=
    spin9_abstract_d8_to_d9_ladder_shifts γ hsq hanti hchir
  have h8_not_4 : (8 : Fin 9) ∉ ([0, 1, 2, 3] : List (Fin 9)) := by decide
  have h8_not_3 : (8 : Fin 9) ∉ ([0, 1, 2] : List (Fin 9)) := by decide
  have hmul4 := clifford_mul_prod_of_not_mem γ hanti 8 [0, 1, 2, 3] h8_not_4
  have hmul3 := clifford_mul_prod_of_not_mem γ hanti 8 [0, 1, 2] h8_not_3
  have hconj4 := clifford_conj_of_not_mem γ hsq hanti h8_not_4
  have hconj3 := clifford_conj_of_not_mem γ hsq hanti h8_not_3
  have hp4 : cliffordProd γ [0, 1, 2, 3] = Γ4 := by simp [cliffordProd, Γ4, mul_assoc]
  have hp3 : cliffordProd γ [0, 1, 2] = Γ3 := by simp [cliffordProd, Γ3, mul_assoc]
  rw [hp4] at hmul4 hconj4
  rw [hp3] at hmul3 hconj3
  have hpow4 : (-1 : R) ^ 4 = 1 := by norm_num
  have hpow3 : (-1 : R) ^ 3 = -1 := by norm_num
  have hcomm4 : γ 8 * Γ4 = Γ4 * γ 8 := by
    simp only [List.length_cons, List.length_nil, Nat.reduceAdd, hpow4, one_mul] at hmul4
    exact hmul4
  have hanti3 : γ 8 * Γ3 = -(Γ3 * γ 8) := by
    simp only [List.length_cons, List.length_nil, Nat.reduceAdd, hpow3, neg_mul, one_mul] at hmul3
    exact hmul3
  have hsame4 : γ 8 * Γ4 * γ 8 = Γ4 := by
    simp only [List.length_cons, List.length_nil, Nat.reduceAdd, hpow4, one_mul] at hconj4
    exact hconj4
  have hsame3 : γ 8 * Γ3 * γ 8 = -Γ3 := by
    simp only [List.length_cons, List.length_nil, Nat.reduceAdd, hpow3, neg_mul, one_mul] at hconj3
    exact hconj3
  exact ⟨hcomm4, hanti3, ⟨h3_8, hsame3, h3_9⟩, ⟨h4_8, hsame4, h4_9⟩, fun _ _ _ hKs => by linarith⟩

end OSTQD_BFSS_HOLONOMY_QRF
