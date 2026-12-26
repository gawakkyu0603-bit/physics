module

public import Mathlib.Tactic
public import Mathlib.Analysis.Normed.Ring.Basic
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.NumberTheory.Real.Irrational
public import Mathlib.Algebra.Group.Subgroup.Defs
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

@[expose] public section

/-!
# OSTQD_P14.DiamondGluingAndQRF

Machine-checked auxiliary theorems for Section 2 (Background-Independent General Finite
K >= 3 Multi-Overlap Causal Diamond Gluing, Timeless WDW/QRF Cocycles, Telescoping
Finite-Window Projection Defects, Hodge First-Betti Separation, Quantitative Exterior
Lift Obstruction, Quantum Singleton Entropic Firewall, and Connes-Stormer Type III_1
Open-Interval Subgroup Closure).

All declarations are proved strictly from standard Lean 4.36.0 / Mathlib4 foundations.
-/

namespace OSTQD_P14.DiamondGluingAndQRF

/-- Ordered left-to-right product of a list of operators in any ring. -/
def opListProd {R : Type*} [Ring R] : List R -> R
  | [] => 1
  | a :: rest => a * opListProd rest

/-- Helper: operator-norm bound on any non-empty ordered product under submultiplicativity
    `opNorm (x * y) <= opNorm x * opNorm y`. -/
private lemma opNorm_opListProd_le {A : Type*} [Ring A]
    (opNorm : A -> Real)
    (hOpNN : forall x, 0 <= opNorm x)
    (hOpMul : forall x y, opNorm (x * y) <= opNorm x * opNorm y)
    {M : Real} (hM : 0 <= M) :
    forall (a : A) (rest : List A),
      (forall x, Membership.mem (a :: rest) x -> opNorm x <= M) ->
      opNorm (opListProd (a :: rest)) <= M ^ (a :: rest).length
  | a, [], hL => by
      simp only [opListProd, mul_one, List.length_singleton, pow_one]
      exact hL a (by simp)
  | a, b :: rest, hL => by
      have ha : opNorm a <= M := hL a (by simp)
      have hr : opNorm (opListProd (b :: rest)) <= M ^ (b :: rest).length :=
        opNorm_opListProd_le opNorm hOpNN hOpMul hM b rest (fun x hx => hL x (by simp [hx]))
      calc
        opNorm (a * opListProd (b :: rest)) <= opNorm a * opNorm (opListProd (b :: rest)) :=
          hOpMul a (opListProd (b :: rest))
        _ <= M * M ^ (b :: rest).length := mul_le_mul ha hr (hOpNN _) hM
        _ = M ^ ((b :: rest).length + 1) := by rw [pow_succ']

/-- General finite K-patch cyclic permutation holonomy bound in the two-norm / bimodule
    setting (`opNorm` submultiplicative, `hsNorm` satisfying triangle inequality and left/right
    `opNorm`-bimodule bounds `hsNorm (x * y) <= opNorm x * hsNorm y` and
    `hsNorm (x * y) <= hsNorm x * opNorm y`, genuinely valid for normalized Hilbert-Schmidt
    norm `||A||_2 = N^{-1/2} ||A||_F` paired with operator norm `||A||_op`):
    moving the head operator `a` across a list `L` of length `m` (`K = m + 1` overlapping
    patches) changes the ordered product in `hsNorm` by at most `m * M^(m - 1) * eps`
    whenever `opNorm x <= M` and every commutator obeys `hsNorm (a * x - x * a) <= eps`. -/
private lemma general_k_cyclic_holonomy_bimodule_core
    {A : Type*} [Ring A]
    (opNorm hsNorm : A -> Real)
    (hOpNN : forall x, 0 <= opNorm x)
    (hHsNN : forall x, 0 <= hsNorm x)
    (hHsZero : hsNorm 0 = 0)
    (hHsAdd : forall x y, hsNorm (x + y) <= hsNorm x + hsNorm y)
    (hOpMul : forall x y, opNorm (x * y) <= opNorm x * opNorm y)
    (hHsMulL : forall x y, hsNorm (x * y) <= opNorm x * hsNorm y)
    (hHsMulR : forall x y, hsNorm (x * y) <= hsNorm x * opNorm y)
    {M eps : Real} (hM : 0 <= M) (heps : 0 <= eps) (a : A) :
    forall L : List A,
      (forall x, Membership.mem L x -> opNorm x <= M) ->
      (forall x, Membership.mem L x -> hsNorm (a * x - x * a) <= eps) ->
      hsNorm (a * opListProd L - opListProd L * a) <=
        (L.length : Real) * M ^ (L.length - 1) * eps
  | [], _, _ => by simp [opListProd, hHsZero]
  | [b], _, hC => by
      simp only [opListProd, mul_one, List.length_singleton, Nat.sub_self, pow_zero,
        Nat.cast_one, one_mul]
      exact hC b (by simp)
  | b :: c :: rest, hB, hC => by
      let tail := c :: rest
      have hbM : opNorm b <= M := hB b (by simp)
      have htM : forall x, Membership.mem tail x -> opNorm x <= M :=
        fun x hx => hB x (by simp [tail, hx])
      have htC : forall x, Membership.mem tail x -> hsNorm (a * x - x * a) <= eps :=
        fun x hx => hC x (by simp [tail, hx])
      have hbc : hsNorm (a * b - b * a) <= eps := hC b (by simp)
      have htail_norm : opNorm (opListProd tail) <= M ^ tail.length :=
        opNorm_opListProd_le opNorm hOpNN hOpMul hM c rest htM
      have hih : hsNorm (a * opListProd tail - opListProd tail * a) <=
          (tail.length : Real) * M ^ (tail.length - 1) * eps :=
        general_k_cyclic_holonomy_bimodule_core opNorm hsNorm hOpNN hHsNN hHsZero hHsAdd
          hOpMul hHsMulL hHsMulR hM heps a tail htM htC
      have hsplit :
          a * (b * opListProd tail) - (b * opListProd tail) * a =
            (a * b - b * a) * opListProd tail +
            b * (a * opListProd tail - opListProd tail * a) := by
        noncomm_ring
      have hlen_pos : 1 <= tail.length := by simp [tail]
      have hpow_eq : M * M ^ (tail.length - 1) = M ^ tail.length := by
        rw [<- pow_succ', Nat.sub_add_cancel hlen_pos]
      have hterm1 : hsNorm ((a * b - b * a) * opListProd tail) <= eps * M ^ tail.length := by
        calc
          hsNorm ((a * b - b * a) * opListProd tail)
              <= hsNorm (a * b - b * a) * opNorm (opListProd tail) := hHsMulR _ _
          _ <= eps * M ^ tail.length := mul_le_mul hbc htail_norm (hOpNN _) heps
      have hterm2 : hsNorm (b * (a * opListProd tail - opListProd tail * a)) <=
          (tail.length : Real) * M ^ tail.length * eps := by
        calc
          hsNorm (b * (a * opListProd tail - opListProd tail * a))
              <= opNorm b * hsNorm (a * opListProd tail - opListProd tail * a) := hHsMulL _ _
          _ <= M * ((tail.length : Real) * M ^ (tail.length - 1) * eps) :=
                mul_le_mul hbM hih (hHsNN _) hM
          _ = (tail.length : Real) * (M * M ^ (tail.length - 1)) * eps := by ring
          _ = (tail.length : Real) * M ^ tail.length * eps := by rw [hpow_eq]
      have hsum : hsNorm (a * opListProd (b :: tail) - opListProd (b :: tail) * a) <=
          ((tail.length : Real) + 1) * M ^ tail.length * eps := by
        change hsNorm (a * (b * opListProd tail) - (b * opListProd tail) * a) <= _
        rw [hsplit]
        calc
          hsNorm ((a * b - b * a) * opListProd tail +
              b * (a * opListProd tail - opListProd tail * a))
              <= hsNorm ((a * b - b * a) * opListProd tail) +
                 hsNorm (b * (a * opListProd tail - opListProd tail * a)) := hHsAdd _ _
          _ <= eps * M ^ tail.length + (tail.length : Real) * M ^ tail.length * eps :=
                add_le_add hterm1 hterm2
          _ = ((tail.length : Real) + 1) * M ^ tail.length * eps := by ring
      have hlen_cast : (((b :: c :: rest).length : Nat) : Real) = (tail.length : Real) + 1 := by
        simp [tail]
      have hlen_sub : (b :: c :: rest).length - 1 = tail.length := by
        simp [tail]
      rw [hlen_cast, hlen_sub]
      exact hsum

/-- General finite K-patch cyclic permutation holonomy bound under the exact two-norm /
    bimodule axioms (`opNorm` submultiplicative + `hsNorm` left/right `opNorm`-bimodule bounds),
    together with the squared `O(K^2 / N^2)` closure when `eps = C_com / N` AND the genuine
    `N x N` matrix counterexample on the rank-1 matrix unit `E11 : Matrix (Fin N) (Fin N) Real`
    showing for every `N >= 2` that `E11 * E11 = E11`, its exact normalized Hilbert-Schmidt norm
    `normHS E11 = 1 / sqrt N` fails submultiplicativity `(normHS E11)^2 < normHS (E11 * E11)`,
    while `E11` has Euclidean operator norm `<= 1` (attained at `e_0`) and obeys the bimodule
    bound `normHS (E11 * E11) = 1 * normHS E11`. -/
theorem general_k_rational_window_cyclic_holonomy_bound
    {A : Type*} [Ring A]
    (opNorm hsNorm : A -> Real)
    (hOpNN : forall x, 0 <= opNorm x)
    (hHsNN : forall x, 0 <= hsNorm x)
    (hHsZero : hsNorm 0 = 0)
    (hHsAdd : forall x y, hsNorm (x + y) <= hsNorm x + hsNorm y)
    (hOpMul : forall x y, opNorm (x * y) <= opNorm x * opNorm y)
    (hHsMulL : forall x y, hsNorm (x * y) <= opNorm x * hsNorm y)
    (hHsMulR : forall x y, hsNorm (x * y) <= hsNorm x * opNorm y)
    {M eps : Real} (hM : 0 <= M) (heps : 0 <= eps) (a : A) (L : List A)
    (hB : forall x, Membership.mem L x -> opNorm x <= M)
    (hC : forall x, Membership.mem L x -> hsNorm (a * x - x * a) <= eps) :
    hsNorm (a * opListProd L - opListProd L * a) <=
      (L.length : Real) * M ^ (L.length - 1) * eps /\
    (forall C_com N : Real, 0 < N -> eps = C_com / N ->
      hsNorm (a * opListProd L - opListProd L * a) ^ 2 <=
        ((L.length : Real) * M ^ (L.length - 1) * C_com) ^ 2 / N ^ 2) /\
    (forall (N : Nat) (hN : 2 <= N),
      let i0 : Fin N := Fin.mk 0 (by omega)
      let E11 : Matrix (Fin N) (Fin N) Real :=
        Matrix.of (fun i j => if i = i0 /\ j = i0 then (1 : Real) else 0)
      let normHS : Matrix (Fin N) (Fin N) Real -> Real := fun X =>
        Real.sqrt ((Finset.sum Finset.univ (fun i =>
          Finset.sum Finset.univ (fun j => (X i j) ^ 2))) / (N : Real))
      E11 * E11 = E11 /\
      normHS E11 = 1 / Real.sqrt (N : Real) /\
      (normHS E11) ^ 2 < normHS (E11 * E11) /\
      (forall v : Fin N -> Real,
        Finset.sum Finset.univ (fun i => (Finset.sum Finset.univ (fun j => E11 i j * v j)) ^ 2) <=
          (1 : Real) ^ 2 * Finset.sum Finset.univ (fun j => (v j) ^ 2)) /\
      normHS (E11 * E11) = (1 : Real) * normHS E11) := by
  have hnorm := general_k_cyclic_holonomy_bimodule_core opNorm hsNorm hOpNN hHsNN hHsZero hHsAdd
    hOpMul hHsMulL hHsMulR hM heps a L hB hC
  refine And.intro hnorm (And.intro ?_ ?_)
  . intro C_com N hN hEq
    rw [hEq] at hnorm
    have h_nn : 0 <= hsNorm (a * opListProd L - opListProd L * a) := hHsNN _
    have h1 : hsNorm (a * opListProd L - opListProd L * a) ^ 2 <=
        ((L.length : Real) * M ^ (L.length - 1) * (C_com / N)) ^ 2 := by
      nlinarith
    have h2 : ((L.length : Real) * M ^ (L.length - 1) * (C_com / N)) ^ 2 =
        ((L.length : Real) * M ^ (L.length - 1) * C_com) ^ 2 / N ^ 2 := by
      field_simp [hN.ne']
    linarith
  . intro N hN i0 E11 normHS
    have hIdem : E11 * E11 = E11 := by
      ext i j
      simp only [Matrix.mul_apply, E11, Matrix.of_apply]
      rw [Finset.sum_eq_single i0]
      . by_cases hi : i = i0 <;> by_cases hj : j = i0 <;> simp [hi, hj]
      . intro k _ hkne
        simp [hkne]
      . intro hm
        exact False.elim (hm (Finset.mem_univ i0))
    have hFrob : Finset.sum Finset.univ (fun i : Fin N =>
        Finset.sum Finset.univ (fun j : Fin N => (E11 i j) ^ 2)) = 1 := by
      rw [Finset.sum_eq_single i0]
      . rw [Finset.sum_eq_single i0]
        . simp [E11]
        . intro j _ hjne; simp [E11, hjne]
        . intro hm; exact False.elim (hm (Finset.mem_univ i0))
      . intro i _ hine
        apply Finset.sum_eq_zero
        intro j _
        simp [E11, hine]
      . intro hm; exact False.elim (hm (Finset.mem_univ i0))
    have hNormEq : normHS E11 = 1 / Real.sqrt (N : Real) := by
      dsimp [normHS]
      rw [hFrob, Real.sqrt_div (by norm_num), Real.sqrt_one]
    have hNonSub : (normHS E11) ^ 2 < normHS (E11 * E11) := by
      rw [hIdem, hNormEq]
      have hNr : (2 : Real) <= (N : Real) := by exact_mod_cast hN
      have hsq_gt1 : (1 : Real) < Real.sqrt (N : Real) := by
        rw [Real.lt_sqrt (by norm_num)]
        linarith
      have hinv_pos : 0 < 1 / Real.sqrt (N : Real) := one_div_pos.mpr (by linarith)
      have hinv_lt1 : 1 / Real.sqrt (N : Real) < 1 := (div_lt_one (by linarith)).mpr hsq_gt1
      nlinarith
    have hOpLe1 : forall v : Fin N -> Real,
        Finset.sum Finset.univ (fun i => (Finset.sum Finset.univ (fun j => E11 i j * v j)) ^ 2) <=
          (1 : Real) ^ 2 * Finset.sum Finset.univ (fun j => (v j) ^ 2) := by
      intro v
      have hrow : Finset.sum Finset.univ (fun i : Fin N =>
          (Finset.sum Finset.univ (fun j : Fin N => E11 i j * v j)) ^ 2) = (v i0) ^ 2 := by
        rw [Finset.sum_eq_single i0]
        . rw [Finset.sum_eq_single i0]
          . simp [E11]
          . intro j _ hjne; simp [E11, hjne]
          . intro hm; exact False.elim (hm (Finset.mem_univ i0))
        . intro i _ hine
          have hz : Finset.sum Finset.univ (fun j : Fin N => E11 i j * v j) = 0 := by
            apply Finset.sum_eq_zero
            intro j _
            simp [E11, hine]
          rw [hz]; norm_num
        . intro hm; exact False.elim (hm (Finset.mem_univ i0))
      rw [hrow, one_pow, one_mul]
      exact Finset.single_le_sum (f := fun j : Fin N => (v j) ^ 2)
        (fun j _ => sq_nonneg (v j)) (Finset.mem_univ i0)
    have hBimod : normHS (E11 * E11) = (1 : Real) * normHS E11 := by
      rw [hIdem, one_mul]
    exact And.intro hIdem (And.intro hNormEq (And.intro hNonSub (And.intro hOpLe1 hBimod)))

/-- Recursive windowed transition chain `W(n) = P_n S_{n-1, n} ... P_1 S_{0, 1} P_0`
    in any ring `R`, parameterized by frame-switch maps `S : Nat -> Nat -> R` and
    bounded window operators `P : Nat -> R`. -/
def windowedChain {R : Type*} [Ring R] (S : Nat -> Nat -> R) (P : Nat -> R) : Nat -> R
  | 0 => P 0
  | n + 1 => P (n + 1) * S n (n + 1) * windowedChain S P n

/-- Exact general finite-K telescoping finite-window projection-defect identity over any
    ring `R`: for any flat cocycle `S j k * S i j = S i k` and any `n >= 1`,
      `P_n S_{0, n} P_0 - W(n) = sum_{r in 0..n-1} P_n S_{r+1, n} (1 - P_{r+1}) S_{r, r+1} W(r)`.
    At `n = 1` (`K = 3`), this specializes to `P_2 S_{0,2} P_0 - P_2 S_{1,2} P_1 S_{0,1} P_0
    = P_2 S_{1,2} (1 - P_1) S_{0,1} P_0`. -/
theorem general_k_telescoping_projection_defect_identity
    {R : Type*} [Ring R] (S : Nat -> Nat -> R) (P : Nat -> R)
    (hCoc : forall i j k : Nat, S j k * S i j = S i k) :
    forall n : Nat,
      P (n + 1) * S 0 (n + 1) * P 0 - windowedChain S P (n + 1) =
        Finset.sum (Finset.range n) (fun r =>
          P (n + 1) * S (r + 1) (n + 1) * (1 - P (r + 1)) *
            S r (r + 1) * windowedChain S P r) := by
  have hCore : forall m : Nat,
      S 0 (m + 1) * P 0 - S m (m + 1) * windowedChain S P m =
        Finset.sum (Finset.range m) (fun r =>
          S (r + 1) (m + 1) * (1 - P (r + 1)) * S r (r + 1) * windowedChain S P r) := by
    intro m
    induction m with
    | zero => simp [windowedChain]
    | succ k ihk =>
        rw [Finset.sum_range_succ]
        have hcoc_k : S (k + 1) (k + 2) * S 0 (k + 1) = S 0 (k + 2) := hCoc 0 (k + 1) (k + 2)
        have hsplit_k :
            S 0 (k + 2) * P 0 - S (k + 1) (k + 2) * windowedChain S P (k + 1) =
              S (k + 1) (k + 2) * (S 0 (k + 1) * P 0 - S k (k + 1) * windowedChain S P k) +
              S (k + 1) (k + 2) * (1 - P (k + 1)) * S k (k + 1) * windowedChain S P k := by
          rw [<- hcoc_k, windowedChain]
          noncomm_ring
        rw [hsplit_k, ihk, Finset.mul_sum]
        congr 1
        apply Finset.sum_congr rfl
        intro r _
        have hcoc_r : S (k + 1) (k + 2) * S (r + 1) (k + 1) = S (r + 1) (k + 2) :=
          hCoc (r + 1) (k + 1) (k + 2)
        calc
          S (k + 1) (k + 2) *
              (S (r + 1) (k + 1) * (1 - P (r + 1)) * S r (r + 1) * windowedChain S P r)
              = (S (k + 1) (k + 2) * S (r + 1) (k + 1)) *
                  (1 - P (r + 1)) * S r (r + 1) * windowedChain S P r := by
                simp only [mul_assoc]
          _ = S (r + 1) (k + 2) * (1 - P (r + 1)) * S r (r + 1) * windowedChain S P r := by
                rw [hcoc_r]
  intro n
  have hOuter :
      P (n + 1) * S 0 (n + 1) * P 0 - windowedChain S P (n + 1) =
        P (n + 1) * (S 0 (n + 1) * P 0 - S n (n + 1) * windowedChain S P n) := by
    rw [windowedChain]
    noncomm_ring
  rw [hOuter, hCore n, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro r _
  simp only [mul_assoc]

/-- External coordinate-time shift invariance and coboundary gauge-invariance of a
    general K-frame timeless QRF cocycle `S i j = (U j)^{-1} * U i` in any group `G`. -/
theorem general_k_qrf_cocycle_loop_and_coboundary_invariance
    {G : Type*} [Group G] (U g : Nat -> G) (t_shift : G) (K : Nat) :
    let S := fun i j => Inv.inv (U j) * U i
    let S_shift := fun i j => Inv.inv (U j * t_shift) * (U i * t_shift)
    let S_cob := fun i j => g j * S i j * Inv.inv (g i)
    (forall i j k, S j k * S i j = S i k) /\
    (forall i j, S_shift i j = Inv.inv t_shift * S i j * t_shift) /\
    (forall i j k, S_cob j k * S_cob i j = S_cob i k) /\
    (S K 0 * S 0 K = 1) := by
  dsimp only
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ ?_))
  . intro i j k; group
  . intro i j; group
  . intro i j k; group
  . group

/-- Universal quantitative approximate-lift lower bound in any normed ring `R`
    (exterior Gauss and circulating Wilson-loop obstruction):
    for any observable `O`, state-update `X`, and contractive intertwining pair `(B, J)`
    with `norm B <= 1` and `norm J <= 1`, any local lift endomorphism `U_lift` commuting
    with `O` (distinct from a code-to-physical encoding isometry) obeys
      `norm (X * (B * O * J) - (B * O * J) * X) <=
        (norm (B * U_lift - X * B) + norm (U_lift * J - J * X)) * norm O`. -/
theorem quantitative_approximate_lift_commutator_lower_bound
    {R : Type*} [NormedRing R]
    (X B O J U_lift : R) (hB : norm B <= 1) (hJ : norm J <= 1)
    (hComm : U_lift * O = O * U_lift) :
    norm (X * (B * O * J) - (B * O * J) * X) <=
      (norm (B * U_lift - X * B) + norm (U_lift * J - J * X)) * norm O := by
  have hid :
      X * (B * O * J) - (B * O * J) * X =
        -(B * U_lift - X * B) * O * J + B * O * (U_lift * J - J * X) := by
    have h1 : B * U_lift * O * J = B * O * U_lift * J := by
      calc
        B * U_lift * O * J = B * (U_lift * O) * J := by simp only [mul_assoc]
        _ = B * (O * U_lift) * J := by rw [hComm]
        _ = B * O * U_lift * J := by simp only [mul_assoc]
    have h2 : -(B * U_lift - X * B) * O * J + B * O * (U_lift * J - J * X) =
        X * (B * O * J) - (B * O * J) * X - B * U_lift * O * J + B * O * U_lift * J := by
      noncomm_ring
    rw [h2, h1]
    abel
  rw [hid]
  have h1 : norm (-(B * U_lift - X * B) * O * J) <= norm (B * U_lift - X * B) * norm O := by
    calc
      norm (-(B * U_lift - X * B) * O * J)
          <= norm (-(B * U_lift - X * B) * O) * norm J := norm_mul_le _ _
      _ <= norm (-(B * U_lift - X * B) * O) * 1 :=
            mul_le_mul_of_nonneg_left hJ (norm_nonneg _)
      _ = norm ((B * U_lift - X * B) * O) := by rw [mul_one, neg_mul, norm_neg]
      _ <= norm (B * U_lift - X * B) * norm O := norm_mul_le _ _
  have h2 : norm (B * O * (U_lift * J - J * X)) <= norm (U_lift * J - J * X) * norm O := by
    calc
      norm (B * O * (U_lift * J - J * X))
          <= norm (B * O) * norm (U_lift * J - J * X) := norm_mul_le _ _
      _ <= (norm B * norm O) * norm (U_lift * J - J * X) :=
            mul_le_mul_of_nonneg_right (norm_mul_le _ _) (norm_nonneg _)
      _ <= (1 * norm O) * norm (U_lift * J - J * X) :=
            mul_le_mul_of_nonneg_right
              (mul_le_mul_of_nonneg_right hB (norm_nonneg _)) (norm_nonneg _)
      _ = norm (U_lift * J - J * X) * norm O := by ring
  calc
    norm (-(B * U_lift - X * B) * O * J + B * O * (U_lift * J - J * X))
        <= norm (-(B * U_lift - X * B) * O * J) + norm (B * O * (U_lift * J - J * X)) :=
          norm_add_le _ _
    _ <= norm (B * U_lift - X * B) * norm O + norm (U_lift * J - J * X) * norm O :=
          add_le_add h1 h2
    _ = (norm (B * U_lift - X * B) + norm (U_lift * J - J * X)) * norm O := by ring

/-- Formalized arithmetic and cycle-graph core of the general-K Hodge first-Betti-number
    separation: proves (i) the exact natural-number identity
    `K * (K - 1) / 2 - (K - 1) = (K - 1) * (K - 2) / 2 >= 1` for all `K >= 3` (the Euler/Betti
    formula `|E(K_K)| - rank(d_0) = b_1(K_K)` once `rank(d_0) = K - 1` for the connected
    complete graph `K_K` is supplied analytically / verified in `verify_02`), and (ii) exact
    discrete coboundary orthogonality `sum_i (phi(i + 1 mod K) - phi(i)) = 0` and strict
    `L^2` separation `sum_i (1 - (d phi)(i))^2 >= K >= 3` on the `K`-cycle `C_K` for EVERY
    vertex potential `phi : Fin K -> Real`. -/
theorem general_k_hodge_betti_and_circulating_loop_separation (K : Nat) (hK : 3 <= K) :
    K * (K - 1) / 2 - (K - 1) = (K - 1) * (K - 2) / 2 /\
    1 <= (K - 1) * (K - 2) / 2 /\
    (forall phi : Fin K -> Real,
      let nxt : Fin K -> Fin K := fun i => Fin.mk ((i.val + 1) % K) (Nat.mod_lt _ (by omega))
      Finset.sum Finset.univ (fun i : Fin K => phi (nxt i) - phi i) = 0 /\
      (K : Real) <= Finset.sum Finset.univ (fun i : Fin K => (1 - (phi (nxt i) - phi i)) ^ 2)) := by
  have hmul : 2 * (K * (K - 1) / 2) = K * (K - 1) := by
    have hev : Even (K * (K - 1)) := by
      cases Nat.even_or_odd K with
      | inl hE =>
          cases hE with
          | intro m hm =>
              subst hm
              exact Exists.intro (m * (m + m - 1)) (by ring)
      | inr hO =>
          cases hO with
          | intro m hm =>
              subst hm
              have hsub : 2 * m + 1 - 1 = 2 * m := by omega
              exact Exists.intro ((2 * m + 1) * m) (by rw [hsub]; ring)
    cases hev with
    | intro t ht => omega
  have hmul2 : 2 * ((K - 1) * (K - 2) / 2) = (K - 1) * (K - 2) := by
    have hev : Even ((K - 1) * (K - 2)) := by
      cases Nat.even_or_odd (K - 1) with
      | inl hE =>
          cases hE with
          | intro m hm =>
              exact Exists.intro (m * (K - 2)) (by rw [hm]; ring)
      | inr hO =>
          cases hO with
          | intro m hm =>
              have hsub : K - 2 = 2 * m := by omega
              exact Exists.intro ((K - 1) * m) (by rw [hsub]; ring)
    cases hev with
    | intro t ht => omega
  have hK2 : (K - 1) * (K - 2) + 2 * (K - 1) = K * (K - 1) := by
    have h1 : K = (K - 2) + 2 := by omega
    calc
      (K - 1) * (K - 2) + 2 * (K - 1) = (K - 1) * ((K - 2) + 2) := by ring
      _ = (K - 1) * K := by rw [<- h1]
      _ = K * (K - 1) := by ring
  have hge2 : 2 <= (K - 1) * (K - 2) := by
    have h1 : 2 <= K - 1 := by omega
    have h2 : 1 <= K - 2 := by omega
    nlinarith
  refine And.intro (by omega) (And.intro (by omega) ?_)
  intro phi
  dsimp only
  let nxt : Fin K -> Fin K := fun i => Fin.mk ((i.val + 1) % K) (Nat.mod_lt _ (by omega))
  let prv : Fin K -> Fin K := fun i => Fin.mk ((i.val + (K - 1)) % K) (Nat.mod_lt _ (by omega))
  let hEquiv : Equiv (Fin K) (Fin K) :=
    { toFun := nxt
      invFun := prv
      left_inv := by
        intro i
        apply Fin.ext
        dsimp [nxt, prv]
        have hi : i.val < K := i.isLt
        by_cases hlast : i.val + 1 = K
        . have h1 : (i.val + 1) % K = 0 := by rw [hlast, Nat.mod_self]
          rw [h1, Nat.zero_add, Nat.mod_eq_of_lt (by omega)]
          omega
        . have hlt : i.val + 1 < K := by omega
          rw [Nat.mod_eq_of_lt hlt]
          have hadd : i.val + 1 + (K - 1) = i.val + K := by omega
          rw [hadd, Nat.add_mod_right, Nat.mod_eq_of_lt hi]
      right_inv := by
        intro i
        apply Fin.ext
        dsimp [nxt, prv]
        have hi : i.val < K := i.isLt
        by_cases h0 : i.val = 0
        . rw [h0, Nat.zero_add]
          have hlt : K - 1 < K := by omega
          rw [Nat.mod_eq_of_lt hlt]
          have h1 : K - 1 + 1 = K := by omega
          rw [h1, Nat.mod_self]
        . have hmod : (i.val + (K - 1)) % K = i.val - 1 := by
            have hdecomp : i.val + (K - 1) = (i.val - 1) + K := by omega
            rw [hdecomp, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
          rw [hmod]
          have hback : i.val - 1 + 1 = i.val := by omega
          rw [hback, Nat.mod_eq_of_lt hi] }
  have hsum_eq : Finset.sum Finset.univ (fun i : Fin K => phi (nxt i)) =
      Finset.sum Finset.univ (fun i : Fin K => phi i) :=
    Equiv.sum_comp hEquiv phi
  have horth : Finset.sum Finset.univ (fun i : Fin K => phi (nxt i) - phi i) = 0 := by
    rw [Finset.sum_sub_distrib, hsum_eq, sub_self]
  refine And.intro horth ?_
  have hexpand :
      Finset.sum Finset.univ (fun i : Fin K => (1 - (phi (nxt i) - phi i)) ^ 2) =
        Finset.sum (Finset.univ : Finset (Fin K)) (fun _ => (1 : Real)) -
        2 * Finset.sum Finset.univ (fun i : Fin K => phi (nxt i) - phi i) +
        Finset.sum Finset.univ (fun i : Fin K => (phi (nxt i) - phi i) ^ 2) := by
    have h1 :
        Finset.sum Finset.univ (fun i : Fin K => (1 - (phi (nxt i) - phi i)) ^ 2) =
          Finset.sum Finset.univ (fun i : Fin K =>
            ((1 : Real) - 2 * (phi (nxt i) - phi i)) + (phi (nxt i) - phi i) ^ 2) := by
      apply Finset.sum_congr rfl
      intro i _
      ring
    rw [h1, Finset.sum_add_distrib, Finset.sum_sub_distrib, <- Finset.mul_sum]
  have hones : Finset.sum (Finset.univ : Finset (Fin K)) (fun _ => (1 : Real)) = (K : Real) := by
    simp
  have hsq_nn : 0 <= Finset.sum Finset.univ (fun i : Fin K => (phi (nxt i) - phi i) ^ 2) :=
    Finset.sum_nonneg (fun i _ => sq_nonneg _)
  rw [hexpand, hones, horth]
  linarith

/-- Universal entropic Quantum Singleton firewall bound: whenever `S_code + S_A > ln d_B`
    and `S_B <= ln d_B`, the coherent information `I_c = S_B - S_A` strictly falls short of
    `S_code` by at least `S_code + S_A - ln d_B > 0`, obstructing exact erasure recovery.
    In particular, in the scrambling regime `S_A = ln d_A`, this specializes to the capacity
    overflow condition `S_code > ln d_B - ln d_A` (whereas product encodings with `S_A = 0`
    and `S_code <= ln d_B` violate the hypothesis). -/
theorem quantum_singleton_entropic_firewall_gap
    {S_code S_A S_B ln_dB : Real}
    (hSB : S_B <= ln_dB) (hOver : ln_dB < S_code + S_A) :
    0 < S_code + S_A - ln_dB /\
      S_code + S_A - ln_dB <= S_code - (S_B - S_A) /\
      S_B - S_A < S_code := by
  refine And.intro (by linarith) (And.intro (by linarith) (by linarith))

/-- Connes-Stormer additive-subgroup closure theorem (Tier 1 Classical): any additive
    subgroup `Gamma <= (Real, +)` containing a non-empty open interval `(a, b)` equals
    all of `Real`, certifying Connes Type `III_1` factor spectrum `Gamma(sigma^omega) = R`. -/
theorem connes_stormer_open_interval_typeIII1_closure
    {Gamma : AddSubgroup Real} {a b : Real} (hab : a < b)
    (hOpen : forall y : Real, a < y -> y < b -> Membership.mem Gamma y) :
    forall x : Real, Membership.mem Gamma x := by
  intro x
  set delta : Real := (b - a) / 2
  have hdelta : 0 < delta := by dsimp [delta]; linarith
  have hsmall : forall z : Real, abs z < delta -> Membership.mem Gamma z := by
    intro z hz
    have hz1 : -delta < z := (abs_lt.mp hz).1
    have hz2 : z < delta := (abs_lt.mp hz).2
    set mid : Real := (a + b) / 2
    have hu : Membership.mem Gamma (mid + z / 2) :=
      hOpen (mid + z / 2)
        (by dsimp [mid, delta] at *; linarith)
        (by dsimp [mid, delta] at *; linarith)
    have hv : Membership.mem Gamma (mid - z / 2) :=
      hOpen (mid - z / 2)
        (by dsimp [mid, delta] at *; linarith)
        (by dsimp [mid, delta] at *; linarith)
    have hsub : (mid + z / 2) - (mid - z / 2) = z := by ring
    rw [<- hsub]
    exact Gamma.sub_mem hu hv
  cases exists_nat_gt (abs x / delta) with
  | intro n hn =>
      have hn1_pos : (0 : Real) < (n : Real) + 1 := by positivity
      set y : Real := x / ((n : Real) + 1)
      have hy_abs : abs y < delta := by
        dsimp [y]
        rw [abs_div, abs_of_pos hn1_pos]
        have hmul_d : abs x < (n : Real) * delta := by
          have h1 := mul_lt_mul_of_pos_right hn hdelta
          have h2 : abs x / delta * delta = abs x := by field_simp [hdelta.ne']
          linarith
        have hlt_num : abs x < delta * ((n : Real) + 1) := by nlinarith
        have hdiv := mul_lt_mul_of_pos_right hlt_num (one_div_pos.mpr hn1_pos)
        have hl : abs x * (1 / ((n : Real) + 1)) = abs x / ((n : Real) + 1) := by ring
        have hr : delta * ((n : Real) + 1) * (1 / ((n : Real) + 1)) = delta := by
          field_simp [hn1_pos.ne']
        linarith
      have hnsmul : Membership.mem Gamma (HSMul.hSMul (n + 1 : Nat) y) :=
        Gamma.nsmul_mem (hsmall y hy_abs) (n + 1)
      have hx_eq : ((n + 1 : Nat) : Real) * y = x := by
        dsimp [y]
        push_cast
        field_simp [ne_of_gt hn1_pos]
      rw [nsmul_eq_mul, hx_eq] at hnsmul
      exact hnsmul

/-- Modular Mixing Implies Trivial Centralizer (`M_omega = C * 1`):
    in any nontrivial complex algebra `A` (`A != C * 1` in physical Type `III_1` applications,
    since the trivial algebra `C` has trivial centralizer vacuously) equipped with an antilinear
    involution `adj`, a faithful linear state `omega : A -> Complex` (`omega 1 = 1`), and a
    modular automorphism group `sigma : Real -> A -> A`, if `x : A` lies in the centralizer
    (`forall t, sigma t x = x`) and satisfies modular mixing
    `omega (adj (sigma t x) * x) -> conj (omega x) * omega x` as `t -> +infinity`
    (which in the GNS von Neumann algebra setting requires the GNS-density bridge from a
    generating *-subalgebra to the full centralizer `M_omega`), then `x` is necessarily a
    scalar multiple of the identity: `x = algebraMap Complex A (omega x)`. -/
theorem modular_mixing_implies_trivial_centralizer
    {A : Type*} [Ring A] [Algebra Complex A]
    (adj : A -> A) (omega : A -> Complex) (sigma : Real -> A -> A)
    (hOne : omega 1 = 1)
    (hAdjSub : forall u v, adj (u - v) = adj u - adj v)
    (hAdjAlg : forall c : Complex, adj (algebraMap Complex A c) = algebraMap Complex A (starRingEnd Complex c))
    (hOmegaSub : forall u v, omega (u - v) = omega u - omega v)
    (hOmegaMulL : forall (c : Complex) (u : A), omega (algebraMap Complex A c * u) = c * omega u)
    (hOmegaMulR : forall (u : A) (c : Complex), omega (u * algebraMap Complex A c) = omega u * c)
    (hOmegaAdj : forall u, omega (adj u) = starRingEnd Complex (omega u))
    (hFaith : forall u, omega (adj u * u) = 0 -> u = 0)
    (x : A)
    (hCent : forall t : Real, sigma t x = x)
    (hMix : Filter.Tendsto (fun t : Real => omega (adj (sigma t x) * x))
              Filter.atTop (nhds (starRingEnd Complex (omega x) * omega x))) :
    x = algebraMap Complex A (omega x) := by
  have hFunEq : (fun t : Real => omega (adj (sigma t x) * x)) = fun _ => omega (adj x * x) := by
    funext t
    rw [hCent t]
  rw [hFunEq] at hMix
  have hConst : Filter.Tendsto (fun _ : Real => omega (adj x * x))
      Filter.atTop (nhds (omega (adj x * x))) := tendsto_const_nhds
  have hEq : omega (adj x * x) = starRingEnd Complex (omega x) * omega x :=
    tendsto_nhds_unique hConst hMix
  set c : Complex := omega x
  set cs : Complex := starRingEnd Complex c
  set u : A := x - algebraMap Complex A c
  have hu_adj : adj u = adj x - algebraMap Complex A cs := by
    dsimp [u, cs]
    rw [hAdjSub, hAdjAlg]
  have hprod : adj u * u =
      (adj x * x - adj x * algebraMap Complex A c) -
      (algebraMap Complex A cs * x - algebraMap Complex A (cs * c)) := by
    rw [hu_adj]
    dsimp [u]
    rw [map_mul]
    noncomm_ring
  have hOm1 : omega (algebraMap Complex A (cs * c)) = cs * c := by
    have hmul : algebraMap Complex A (cs * c) = algebraMap Complex A (cs * c) * 1 := by rw [mul_one]
    rw [hmul, hOmegaMulL, hOne, mul_one]
  have hOmZero : omega (adj u * u) = 0 := by
    rw [hprod, hOmegaSub, hOmegaSub, hOmegaSub, hOmegaMulR, hOmegaMulL, hOmegaAdj, hOm1]
    dsimp [c, cs] at hEq
    dsimp [c, cs]
    rw [hEq]
    ring
  have hu0 : u = 0 := hFaith u hOmZero
  exact sub_eq_zero.mp hu0

/-- Helper: `(sqrt 2 - 1)^k` lies in `Z + sqrt 2 * Z` for every `k : Nat`. -/
private lemma sqrt_two_sub_one_pow_in_z_ring (k : Nat) :
    exists a b : Int, (Real.sqrt 2 - 1) ^ k = (a : Real) + (b : Real) * Real.sqrt 2 := by
  induction k with
  | zero =>
      refine Exists.intro 1 (Exists.intro 0 ?_)
      simp
  | succ k ih =>
      cases ih with
      | intro a hb =>
          cases hb with
          | intro b hab =>
              refine Exists.intro (2 * b - a) (Exists.intro (a - b) ?_)
              rw [pow_succ, hab]
              have hsq : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
              push_cast
              calc
                ((a : Real) + (b : Real) * Real.sqrt 2) * (Real.sqrt 2 - 1)
                    = (b : Real) * (Real.sqrt 2 * Real.sqrt 2) - (a : Real) +
                      ((a : Real) - (b : Real)) * Real.sqrt 2 := by ring
                _ = (b : Real) * 2 - (a : Real) + ((a : Real) - (b : Real)) * Real.sqrt 2 := by rw [hsq]
                _ = 2 * (b : Real) - (a : Real) + ((a : Real) - (b : Real)) * Real.sqrt 2 := by ring

/-- Type `I_infinity` Pseudo-Continuous Modular Spectrum Counterexample:
    for two incommensurate quantum harmonic oscillators with energies `n1 + n2 * sqrt 2`,
    (i) the modular log-spectrum `Z + sqrt 2 * Z` is strictly injective (`irrational_sqrt_two`);
    (ii) `Z + sqrt 2 * Z` is dense in ALL of `Real`, and the modular eigenvalue ratios
         `exp(m + n * sqrt 2)` are dense in ALL of `(0, +infinity)` (pseudo-continuous
         `Sp(Delta_omega) = [0, +infinity)`);
    (iii) YET in the diagonal Type `I_infinity` operator algebra `Nat -> Real`, there exist
          nonzero orthogonal rank-1 minimal projections `p0, p1` commuting with EVERY
          diagonal density operator `rho` such that `p0` is NOT a scalar multiple of `1`,
          showing dense `Sp(Delta_omega) = [0, +infinity)` alone does NOT imply Type `III_1`. -/
theorem typeI_inf_pseudocontinuous_spectrum_non_typeIII1_counterexample :
    (forall a1 a2 b1 b2 : Int,
      (a1 : Real) + (a2 : Real) * Real.sqrt 2 = (b1 : Real) + (b2 : Real) * Real.sqrt 2 ->
      a1 = b1 /\ a2 = b2) /\
    (forall u v : Real, u < v ->
      exists m n : Int,
        u < (m : Real) + (n : Real) * Real.sqrt 2 /\
        (m : Real) + (n : Real) * Real.sqrt 2 < v) /\
    (forall a b : Real, 0 < a -> a < b ->
      exists m n : Int,
        a < Real.exp ((m : Real) + (n : Real) * Real.sqrt 2) /\
        Real.exp ((m : Real) + (n : Real) * Real.sqrt 2) < b) /\
    (exists p0 p1 : Nat -> Real,
      (forall i, p0 i * p0 i = p0 i) /\
      (forall i, p1 i * p1 i = p1 i) /\
      (forall i, p0 i * p1 i = 0) /\
      p0 0 = 1 /\ p1 1 = 1 /\
      (forall rho : Nat -> Real, forall i, p0 i * rho i = rho i * p0 i /\ p1 i * rho i = rho i * p1 i) /\
      (forall c : Real, Not (forall i, p0 i = c))) := by
  have hInj : forall a1 a2 b1 b2 : Int,
      (a1 : Real) + (a2 : Real) * Real.sqrt 2 = (b1 : Real) + (b2 : Real) * Real.sqrt 2 ->
      a1 = b1 /\ a2 = b2 := by
    intro a1 a2 b1 b2 hEq
    by_cases h2 : a2 = b2
    . subst h2
      have h1r : (a1 : Real) = (b1 : Real) := by linarith
      exact And.intro (Int.cast_injective h1r) rfl
    . exfalso
      have hdiff_ne' : Ne ((a2 - b2 : Int) : Real) 0 := by
        intro hz
        have hzero : a2 - b2 = 0 := Int.cast_injective (by simpa using hz)
        exact h2 (sub_eq_zero.mp hzero)
      have hrat : Real.sqrt 2 = ((((b1 - a1 : Int) : Rat) / ((a2 - b2 : Int) : Rat) : Rat) : Real) := by
        rw [Rat.cast_div]
        push_cast
        have hmul_eq : Real.sqrt 2 * ((a2 : Real) - (b2 : Real)) = (b1 : Real) - (a1 : Real) := by linarith
        have hne_sub : Ne ((a2 : Real) - (b2 : Real)) 0 := by
          push_cast at hdiff_ne'
          exact hdiff_ne'
        exact (eq_div_iff hne_sub).mpr hmul_eq
      exact irrational_sqrt_two (Exists.intro (((b1 - a1 : Int) : Rat) / ((a2 - b2 : Int) : Rat)) hrat.symm)
  have hDense : forall u v : Real, u < v ->
      exists m n : Int,
        u < (m : Real) + (n : Real) * Real.sqrt 2 /\
        (m : Real) + (n : Real) * Real.sqrt 2 < v := by
    intro u v huv
    have hsq2_gt1 : (1 : Real) < Real.sqrt 2 := by
      rw [Real.lt_sqrt (by norm_num)]; norm_num
    have hsq2_lt32 : Real.sqrt 2 < 3 / 2 := by
      rw [Real.sqrt_lt' (by norm_num)]; norm_num
    set alpha : Real := Real.sqrt 2 - 1
    have halpha_pos : 0 < alpha := by dsimp [alpha]; linarith
    have halpha_lt_half : alpha < 1 / 2 := by dsimp [alpha]; linarith
    cases exists_nat_gt (1 / (v - u)) with
    | intro k hk =>
        have hgap : 0 < v - u := by linarith
        have hk_pos : (0 : Real) < (k : Real) := lt_trans (one_div_pos.mpr hgap) hk
        have h2pow : (k : Real) < (2 : Real) ^ k := by
          have hn : k < 2 ^ k := Nat.lt_two_pow_self
          exact_mod_cast hn
        have hhalf_lt : (1 / 2 : Real) ^ k < v - u := by
          have h1 : 1 / (v - u) < (2 : Real) ^ k := lt_trans hk h2pow
          have h2p : (0 : Real) < (2 : Real) ^ k := by positivity
          have hmul := mul_lt_mul_of_pos_right h1 (mul_pos hgap (one_div_pos.mpr h2p))
          have hl : 1 / (v - u) * ((v - u) * (1 / (2 : Real) ^ k)) = (1 / 2 : Real) ^ k := by
            rw [one_div_pow]
            field_simp [hgap.ne', h2p.ne']
          have hr : (2 : Real) ^ k * ((v - u) * (1 / (2 : Real) ^ k)) = v - u := by
            field_simp [h2p.ne']
          linarith
        have heps_pos : 0 < alpha ^ k := pow_pos halpha_pos k
        have heps_le : alpha ^ k <= (1 / 2 : Real) ^ k := by
          gcongr
        have heps_lt : alpha ^ k < v - u := lt_of_le_of_lt heps_le hhalf_lt
        cases sqrt_two_sub_one_pow_in_z_ring k with
        | intro a hb =>
            cases hb with
            | intro b hab =>
                set eps : Real := alpha ^ k
                set q : Int := Int.floor (u / eps) + 1
                have hq_gt : u / eps < (q : Real) := by
                  dsimp [q]
                  push_cast
                  exact Int.lt_floor_add_one (u / eps)
                have hq_le : (q : Real) <= u / eps + 1 := by
                  dsimp [q]
                  push_cast
                  linarith [Int.floor_le (u / eps)]
                have hlo : u < (q : Real) * eps := by
                  have hmul := mul_lt_mul_of_pos_right hq_gt heps_pos
                  have hl : u / eps * eps = u := by field_simp [heps_pos.ne']
                  linarith
                have hhi : (q : Real) * eps < v := by
                  have hmul := mul_le_mul_of_nonneg_right hq_le heps_pos.le
                  have hr : (u / eps + 1) * eps = u + eps := by field_simp [heps_pos.ne']
                  linarith
                refine Exists.intro (q * a) (Exists.intro (q * b) ?_)
                have hval : ((q * a : Int) : Real) + ((q * b : Int) : Real) * Real.sqrt 2 = (q : Real) * eps := by
                  have h1 : eps = (a : Real) + (b : Real) * Real.sqrt 2 := hab
                  rw [h1]
                  push_cast
                  ring
                rw [hval]
                exact And.intro hlo hhi
  have hExpDense : forall a b : Real, 0 < a -> a < b ->
      exists m n : Int,
        a < Real.exp ((m : Real) + (n : Real) * Real.sqrt 2) /\
        Real.exp ((m : Real) + (n : Real) * Real.sqrt 2) < b := by
    intro a b ha hab
    have hb : 0 < b := lt_trans ha hab
    have hlog_lt : Real.log a < Real.log b := Real.log_lt_log ha hab
    cases hDense (Real.log a) (Real.log b) hlog_lt with
    | intro m hn =>
        cases hn with
        | intro n hmn =>
            refine Exists.intro m (Exists.intro n (And.intro ?_ ?_))
            . rw [<- Real.exp_log ha]; exact Real.exp_lt_exp.mpr hmn.1
            . rw [<- Real.exp_log hb]; exact Real.exp_lt_exp.mpr hmn.2
  have hProj :
      exists p0 p1 : Nat -> Real,
        (forall i, p0 i * p0 i = p0 i) /\
        (forall i, p1 i * p1 i = p1 i) /\
        (forall i, p0 i * p1 i = 0) /\
        p0 0 = 1 /\ p1 1 = 1 /\
        (forall rho : Nat -> Real, forall i, p0 i * rho i = rho i * p0 i /\ p1 i * rho i = rho i * p1 i) /\
        (forall c : Real, Not (forall i, p0 i = c)) := by
    refine Exists.intro (fun i => if i = 0 then (1 : Real) else 0)
      (Exists.intro (fun i => if i = 1 then (1 : Real) else 0) ?_)
    refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro (by simp) (And.intro (by simp) (And.intro ?_ ?_)))))
    . intro i; dsimp only; split_ifs <;> norm_num
    . intro i; dsimp only; split_ifs <;> norm_num
    . intro i; dsimp only; split_ifs with h0 h1
      . omega
      . norm_num
      . norm_num
      . norm_num
    . intro rho i; exact And.intro (mul_comm _ _) (mul_comm _ _)
    . intro c hc
      have h0 : (1 : Real) = c := by simpa using hc 0
      have h1 : (0 : Real) = c := by simpa using hc 1
      linarith
  exact And.intro hInj (And.intro hDense (And.intro hExpDense hProj))

/-- Closed-Channel Feshbach Pointwise Wigner-Smith Delay-Decrease Counterexample:
    for a single open resonance at `E_0 = 0` with width `Gamma = 1` (`Q_0(E) = 2 / (1 + E^2)`,
    `Q_0(0) = 2`) coupled to a closed bound level `E_1 = 1` with coupling `v = 2`, the effective
    phase-shift argument `x(E) = E - 4 / (E - 1)` satisfies `x(0) = 4` and `HasDerivAt x 5 0`,
    yielding coupled Wigner-Smith delay `Q(0) = 2 * x'(0) / (1 + x(0)^2) = 10 / 17 < 2 = Q_0(0)`.
    Demonstrates that closed-channel Feshbach coupling can strictly decrease pointwise delay
    (in contrast with series unitary composition Loewner monotonicity `Q_{S_2 S_1} >= Q_1`). -/
theorem feshbach_closed_channel_pointwise_delay_decrease_counterexample :
    let xFn : Real -> Real := fun E => E - 4 / (E - 1)
    let q0 : Real := 2 / (1 + (0 : Real) ^ 2)
    let qCoupled : Real := (2 * 5) / (1 + (xFn 0) ^ 2)
    xFn 0 = 4 /\
    HasDerivAt xFn 5 0 /\
    q0 = 2 /\
    qCoupled = 10 / 17 /\
    qCoupled < q0 := by
  dsimp only
  refine And.intro (by norm_num) (And.intro ?_ (And.intro (by norm_num) (And.intro (by norm_num) (by norm_num))))
  have hId : HasDerivAt (fun E : Real => E) 1 0 := hasDerivAt_id 0
  have hSub : HasDerivAt (fun E : Real => E - 1) 1 0 := hId.sub_const (1 : Real)
  have hDiv : HasDerivAt (fun E : Real => 4 / (E - 1))
      ((0 * (0 - 1) - 4 * 1) / ((0 - 1 : Real) ^ 2)) 0 :=
    HasDerivAt.div (hasDerivAt_const (0 : Real) (4 : Real)) hSub (by norm_num)
  have hDiff : HasDerivAt (fun E : Real => E - 4 / (E - 1))
      (1 - (0 * (0 - 1) - 4 * 1) / ((0 - 1 : Real) ^ 2)) 0 := HasDerivAt.sub hId hDiv
  convert hDiff using 1
  norm_num

/-- Formalized entropic and Cauchy-Schwarz algebraic core of the classical 3-bit XOR
    mixed-state recovery counterexample versus the pure-state CMI identity:
    (i) verifies for the explicit marginal entropies `sR = sA = sB = ln 2` and
        `sRA = sRB = sAB = sRAB = 2 * ln 2` that `I(R : A) = 0`, `I(R : A | B) = ln 2`,
        `exp(-I(R : A | B)) = 1 / 2 < 1 = exp(-I(R : A))`, and proves by Cauchy-Schwarz that
        for every probability 4-tuple `(p00, p01, p10, p11)` (`p >= 0`, sum `= 1`),
          `((1 / (2 * sqrt 2)) * (sqrt p00 + sqrt p01 + sqrt p10 + sqrt p11))^2 <= 1 / 2`
        (attained at `p = 1 / 4`), which bounds the squared Uhlmann fidelity once any recovery
        channel `R_{B -> BA}` is reduced analytically to its 4 parity-block eigenvalues (as
        proved in Sec. 2.3 and checked directly on matrices in `verify_11`);
    (ii) verifies the linear entropy identity `I(R : A | B) = I(R : A)` whenever the pure-state
         Schmidt equalities `S_RAB = 0`, `S_RB = S_A`, `S_AB = S_R`, `S_B = S_RA` hold. -/
theorem mixed_state_xor_recovery_counterexample_vs_pure_cmi_identity :
    (let sR : Real := Real.log 2
     let sA : Real := Real.log 2
     let sB : Real := Real.log 2
     let sRA : Real := 2 * Real.log 2
     let sRB : Real := 2 * Real.log 2
     let sAB : Real := 2 * Real.log 2
     let sRAB : Real := 2 * Real.log 2
     let iRA : Real := sR + sA - sRA
     let iRA_B : Real := sRB + sAB - sB - sRAB
     iRA = 0 /\
     iRA_B = Real.log 2 /\
     Real.exp (-iRA_B) = 1 / 2 /\
     Real.exp (-iRA) = 1 /\
     (1 / 2 : Real) < Real.exp (-iRA) /\
     (forall p00 p01 p10 p11 : Real,
       0 <= p00 -> 0 <= p01 -> 0 <= p10 -> 0 <= p11 ->
       p00 + p01 + p10 + p11 = 1 ->
       ((1 / (2 * Real.sqrt 2)) *
         (Real.sqrt p00 + Real.sqrt p01 + Real.sqrt p10 + Real.sqrt p11)) ^ 2 <= 1 / 2) /\
     ((1 / (2 * Real.sqrt 2)) *
       (Real.sqrt (1 / 4) + Real.sqrt (1 / 4) + Real.sqrt (1 / 4) + Real.sqrt (1 / 4))) ^ 2 = 1 / 2) /\
    (forall sR sA sB sRA sRB sAB sRAB : Real,
      sRAB = 0 -> sRB = sA -> sAB = sR -> sB = sRA ->
      (sRB + sAB - sB - sRAB) = (sR + sA - sRA)) := by
  constructor
  . dsimp only
    have hlog2_exp : Real.exp (-(Real.log 2)) = 1 / 2 := by
      rw [Real.exp_neg, Real.exp_log (by norm_num : (0 : Real) < 2), one_div]
    have hsq2_sq : (Real.sqrt 2) ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    refine And.intro (by ring) (And.intro (by ring) (And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ ?_)))))
    . have h1 : 2 * Real.log 2 + 2 * Real.log 2 - Real.log 2 - 2 * Real.log 2 = Real.log 2 := by ring
      rw [h1, hlog2_exp]
    . have h0 : Real.log 2 + Real.log 2 - 2 * Real.log 2 = 0 := by ring
      rw [h0, neg_zero, Real.exp_zero]
    . have h0 : Real.log 2 + Real.log 2 - 2 * Real.log 2 = 0 := by ring
      rw [h0, neg_zero, Real.exp_zero]
      norm_num
    . intro p00 p01 p10 p11 h00 h01 h10 h11 hsum
      set a := Real.sqrt p00
      set b := Real.sqrt p01
      set c := Real.sqrt p10
      set d := Real.sqrt p11
      have ha2 : a ^ 2 = p00 := Real.sq_sqrt h00
      have hb2 : b ^ 2 = p01 := Real.sq_sqrt h01
      have hc2 : c ^ 2 = p10 := Real.sq_sqrt h10
      have hd2 : d ^ 2 = p11 := Real.sq_sqrt h11
      have hcs : (a + b + c + d) ^ 2 <= 4 * (a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2) := by
        nlinarith [sq_nonneg (a - b), sq_nonneg (a - c), sq_nonneg (a - d),
          sq_nonneg (b - c), sq_nonneg (b - d), sq_nonneg (c - d)]
      rw [ha2, hb2, hc2, hd2, hsum] at hcs
      have hden : (2 * Real.sqrt 2) ^ 2 = 8 := by
        calc
          (2 * Real.sqrt 2) ^ 2 = 4 * (Real.sqrt 2) ^ 2 := by ring
          _ = 4 * 2 := by rw [hsq2_sq]
          _ = 8 := by norm_num
      calc
        ((1 / (2 * Real.sqrt 2)) * (a + b + c + d)) ^ 2
            = (a + b + c + d) ^ 2 / (2 * Real.sqrt 2) ^ 2 := by ring
        _ = (a + b + c + d) ^ 2 / 8 := by rw [hden]
        _ <= (4 * 1) / 8 := by linarith
        _ = 1 / 2 := by norm_num
    . have hq : Real.sqrt (1 / 4 : Real) = 1 / 2 := by
        rw [show (1 / 4 : Real) = (1 / 2 : Real) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      have hden : (2 * Real.sqrt 2) ^ 2 = 8 := by
        calc
          (2 * Real.sqrt 2) ^ 2 = 4 * (Real.sqrt 2) ^ 2 := by ring
          _ = 4 * 2 := by rw [hsq2_sq]
          _ = 8 := by norm_num
      rw [hq]
      calc
        ((1 / (2 * Real.sqrt 2)) * (1 / 2 + 1 / 2 + 1 / 2 + 1 / 2)) ^ 2
            = (2 : Real) ^ 2 / (2 * Real.sqrt 2) ^ 2 := by ring
        _ = 4 / 8 := by rw [hden]; norm_num
        _ = 1 / 2 := by norm_num
  . intro sR sA sB sRA sRB sAB sRAB h0 h1 h2 h3
    linarith

/-- Non-Dissipative Positive-Definite Metric Unitary S-Matrix Counterexample (Thm. 1(b)):
    for `H = [[-i, 1/2], [2, 0]]`, `W = [1, 0]^T`, and `P = diag(1, 1/4) > 0`:
    (i) `P` is Hermitian and strictly positive definite on all nonzero vectors in `Complex^2`;
    (ii) the metric Livsic identity `H^dag P - P H = 2 i W W^dag` holds identically;
    (iii) for every real energy `E : Real`, `det(E I - H) = (E^2 - 1) + i E != 0`, the exact
          resolvent `G(E) = (E I - H)^{-1}` yields `S(E) = 1 - 2 i W^dag G(E) W =
          (E^2 - 1 - i E) / (E^2 - 1 + i E)` with `|S(E)|^2 = 1` for ALL `E : Real`, and
          both poles `E_+- = (+- sqrt 3 - i) / 2` lie strictly in the lower half-plane
          (`Im(E_+-) = -1/2 < 0`);
    (iv) YET `Im(H) = (H - H^dag) / (2 i)` is Hermitian with strictly negative determinant
         `det(Im H) = -9 / 16 < 0` and indefinite quadratic form (`<v_1, Im(H) v_1> = -1 < 0`
         at `v_1 = (1, 0)` vs `<v_2, Im(H) v_2> = 1/2 > 0` at `v_2 = (1, -i)`), proving
         unitarity + LHP poles do NOT force standard Euclidean dissipativity `Im(H) <= 0`. -/
theorem non_dissipative_posdef_metric_unitary_s_matrix_counterexample :
    let H : Matrix (Fin 2) (Fin 2) Complex := !![-Complex.I, (1 / 2 : Complex); (2 : Complex), 0]
    let W : Matrix (Fin 2) (Fin 1) Complex := !![(1 : Complex); (0 : Complex)]
    let P : Matrix (Fin 2) (Fin 2) Complex := !![(1 : Complex), 0; 0, (1 / 4 : Complex)]
    let imH : Matrix (Fin 2) (Fin 2) Complex :=
      Matrix.of (fun i j => (1 / (2 * Complex.I)) * (H i j - H.conjTranspose i j))
    (P.conjTranspose = P /\
      forall v : Fin 2 -> Complex, (Ne (v 0) 0 \/ Ne (v 1) 0) ->
        0 < (starRingEnd Complex (v 0) * (P 0 0 * v 0 + P 0 1 * v 1) +
             starRingEnd Complex (v 1) * (P 1 0 * v 0 + P 1 1 * v 1)).re) /\
    (H.conjTranspose * P - P * H =
      Matrix.of (fun i j => (2 * Complex.I) * (W * W.conjTranspose) i j)) /\
    (forall E : Real,
      let A : Matrix (Fin 2) (Fin 2) Complex :=
        !![(E : Complex), 0; 0, (E : Complex)] - H
      let d : Complex := ((E : Complex) ^ 2 - 1) + Complex.I * (E : Complex)
      let G : Matrix (Fin 2) (Fin 2) Complex :=
        !![(E : Complex) / d, (1 / 2 : Complex) / d;
           (2 : Complex) / d, ((E : Complex) + Complex.I) / d]
      let S_rat : Complex :=
        (((E : Complex) ^ 2 - 1) - Complex.I * (E : Complex)) /
        (((E : Complex) ^ 2 - 1) + Complex.I * (E : Complex))
      A.det = d /\ Ne d 0 /\
      A * G = 1 /\ G * A = 1 /\
      1 - 2 * Complex.I * (W.conjTranspose * G * W) 0 0 = S_rat /\
      Complex.normSq S_rat = 1) /\
    (let ePlus : Complex := ((Real.sqrt 3 : Real) : Complex) / 2 - Complex.I / 2
     let eMinus : Complex := -((Real.sqrt 3 : Real) : Complex) / 2 - Complex.I / 2
     ePlus.im = -(1 / 2 : Real) /\ ePlus.im < 0 /\
     eMinus.im = -(1 / 2 : Real) /\ eMinus.im < 0 /\
     (ePlus ^ 2 - 1) + Complex.I * ePlus = 0 /\
     (eMinus ^ 2 - 1) + Complex.I * eMinus = 0) /\
    (imH.conjTranspose = imH /\
      imH.det = (-(9 / 16 : Real) : Complex) /\
      (-(9 / 16 : Real) < 0) /\
      (let v1 : Fin 2 -> Complex := ![1, 0]
       let v2 : Fin 2 -> Complex := ![1, -Complex.I]
       (starRingEnd Complex (v1 0) * (imH 0 0 * v1 0 + imH 0 1 * v1 1) +
        starRingEnd Complex (v1 1) * (imH 1 0 * v1 0 + imH 1 1 * v1 1)) = (-1 : Complex) /\
       (starRingEnd Complex (v2 0) * (imH 0 0 * v2 0 + imH 0 1 * v2 1) +
        starRingEnd Complex (v2 1) * (imH 1 0 * v2 0 + imH 1 1 * v2 1)) = (1 / 2 : Complex))) := by
  intro H W P imH
  have hP_posdef : P.conjTranspose = P /\
      forall v : Fin 2 -> Complex, (Ne (v 0) 0 \/ Ne (v 1) 0) ->
        0 < (starRingEnd Complex (v 0) * (P 0 0 * v 0 + P 0 1 * v 1) +
             starRingEnd Complex (v 1) * (P 1 0 * v 0 + P 1 1 * v 1)).re := by
    constructor
    . ext i j
      fin_cases i <;> fin_cases j <;> simp [P, Matrix.conjTranspose, map_ofNat]
    . intro v hv
      have h0 : P 0 0 = 1 := rfl
      have h01 : P 0 1 = 0 := rfl
      have h10 : P 1 0 = 0 := rfl
      have h11 : P 1 1 = (1 / 4 : Complex) := rfl
      rw [h0, h01, h10, h11]
      have hre :
          (starRingEnd Complex (v 0) * (1 * v 0 + 0 * v 1) +
           starRingEnd Complex (v 1) * (0 * v 0 + (1 / 4 : Complex) * v 1)).re =
            Complex.normSq (v 0) + (1 / 4 : Real) * Complex.normSq (v 1) := by
        simp [Complex.normSq_apply]
        ring
      rw [hre]
      have hnn0 : 0 <= Complex.normSq (v 0) := Complex.normSq_nonneg _
      have hnn1 : 0 <= Complex.normSq (v 1) := Complex.normSq_nonneg _
      rcases hv with hv0 | hv1
      . have hp0 : 0 < Complex.normSq (v 0) := Complex.normSq_pos.mpr hv0
        linarith
      . have hp1 : 0 < Complex.normSq (v 1) := Complex.normSq_pos.mpr hv1
        linarith
  have hMetric : H.conjTranspose * P - P * H =
      Matrix.of (fun i j => (2 * Complex.I) * (W * W.conjTranspose) i j) := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [H, W, P, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose, map_ofNat] <;> ring
  have hScat : forall E : Real,
      let A : Matrix (Fin 2) (Fin 2) Complex :=
        !![(E : Complex), 0; 0, (E : Complex)] - H
      let d : Complex := ((E : Complex) ^ 2 - 1) + Complex.I * (E : Complex)
      let G : Matrix (Fin 2) (Fin 2) Complex :=
        !![(E : Complex) / d, (1 / 2 : Complex) / d;
           (2 : Complex) / d, ((E : Complex) + Complex.I) / d]
      let S_rat : Complex :=
        (((E : Complex) ^ 2 - 1) - Complex.I * (E : Complex)) /
        (((E : Complex) ^ 2 - 1) + Complex.I * (E : Complex))
      A.det = d /\ Ne d 0 /\
      A * G = 1 /\ G * A = 1 /\
      1 - 2 * Complex.I * (W.conjTranspose * G * W) 0 0 = S_rat /\
      Complex.normSq S_rat = 1 := by
    intro E A d G S_rat
    have hd_re : d.re = E ^ 2 - 1 := by
      dsimp [d]
      simp [pow_two]
    have hd_im : d.im = E := by
      dsimp [d]
      simp [pow_two]
    have hd_ne : Ne d 0 := by
      intro hd0
      have him0 : d.im = 0 := by rw [hd0]; simp
      have hre0 : d.re = 0 := by rw [hd0]; simp
      rw [hd_im] at him0
      rw [hd_re, him0] at hre0
      norm_num at hre0
    have hdet : A.det = d := by
      rw [Matrix.det_fin_two]
      dsimp [A, H, d]
      simp
      ring
    have hAG : A * G = 1 := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [A, G, H, Matrix.mul_apply, Fin.sum_univ_two]
      . field_simp [hd_ne]
        dsimp [d]; ring
      . field_simp [hd_ne]
        ring
      . field_simp [hd_ne]
        ring
      . field_simp [hd_ne]
        dsimp [d]; ring
    have hGA : G * A = 1 := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [A, G, H, Matrix.mul_apply, Fin.sum_univ_two]
      . field_simp [hd_ne]
        dsimp [d]; ring
      . field_simp [hd_ne]
        ring
      . field_simp [hd_ne]
        ring
      . field_simp [hd_ne]
        dsimp [d]; ring
    have hS_eq : 1 - 2 * Complex.I * (W.conjTranspose * G * W) 0 0 = S_rat := by
      have hg00 : (W.conjTranspose * G * W) 0 0 = (E : Complex) / d := by
        simp [W, G, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose]
      rw [hg00]
      change 1 - 2 * Complex.I * ((E : Complex) / d) =
        (((E : Complex) ^ 2 - 1) - Complex.I * (E : Complex)) / d
      field_simp [hd_ne]
      dsimp [d]
      ring
    have hUnit : Complex.normSq S_rat = 1 := by
      dsimp [S_rat]
      rw [Complex.normSq_div]
      have hnum_re : ((((E : Complex) ^ 2 - 1) - Complex.I * (E : Complex))).re = E ^ 2 - 1 := by
        simp [pow_two]
      have hnum_im : ((((E : Complex) ^ 2 - 1) - Complex.I * (E : Complex))).im = -E := by
        simp [pow_two]
      have hns_num : Complex.normSq (((E : Complex) ^ 2 - 1) - Complex.I * (E : Complex)) =
          (E ^ 2 - 1) ^ 2 + E ^ 2 := by
        rw [Complex.normSq_apply, hnum_re, hnum_im]; ring
      have hns_den : Complex.normSq (((E : Complex) ^ 2 - 1) + Complex.I * (E : Complex)) =
          (E ^ 2 - 1) ^ 2 + E ^ 2 := by
        have : Complex.normSq d = (E ^ 2 - 1) ^ 2 + E ^ 2 := by
          rw [Complex.normSq_apply, hd_re, hd_im]; ring
        exact this
      have hns_pos : 0 < (E ^ 2 - 1) ^ 2 + E ^ 2 := by
        have hpos : 0 < Complex.normSq d := Complex.normSq_pos.mpr hd_ne
        linarith [hns_den]
      rw [hns_num, hns_den, div_self hns_pos.ne']
    exact And.intro hdet (And.intro hd_ne (And.intro hAG (And.intro hGA (And.intro hS_eq hUnit))))
  have hPoles :
      let ePlus : Complex := ((Real.sqrt 3 : Real) : Complex) / 2 - Complex.I / 2
      let eMinus : Complex := -((Real.sqrt 3 : Real) : Complex) / 2 - Complex.I / 2
      ePlus.im = -(1 / 2 : Real) /\ ePlus.im < 0 /\
      eMinus.im = -(1 / 2 : Real) /\ eMinus.im < 0 /\
      (ePlus ^ 2 - 1) + Complex.I * ePlus = 0 /\
      (eMinus ^ 2 - 1) + Complex.I * eMinus = 0 := by
    intro ePlus eMinus
    have hsq3 : (((Real.sqrt 3 : Real) : Complex)) ^ 2 = (3 : Complex) := by
      have h1 : (Real.sqrt 3) ^ 2 = (3 : Real) := Real.sq_sqrt (by norm_num)
      exact_mod_cast h1
    have hp_im : ePlus.im = -(1 / 2 : Real) := by
      dsimp [ePlus]; simp
    have hm_im : eMinus.im = -(1 / 2 : Real) := by
      dsimp [eMinus]; simp
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    have hp_root : (ePlus ^ 2 - 1) + Complex.I * ePlus = 0 := by
      dsimp [ePlus]
      linear_combination (1 / 4 : Complex) * hsq3 - (1 / 4 : Complex) * hI2
    have hm_root : (eMinus ^ 2 - 1) + Complex.I * eMinus = 0 := by
      dsimp [eMinus]
      linear_combination (1 / 4 : Complex) * hsq3 - (1 / 4 : Complex) * hI2
    exact And.intro hp_im (And.intro (by linarith)
      (And.intro hm_im (And.intro (by linarith) (And.intro hp_root hm_root))))
  have hImH : imH.conjTranspose = imH /\
      imH.det = (-(9 / 16 : Real) : Complex) /\
      (-(9 / 16 : Real) < 0) /\
      (let v1 : Fin 2 -> Complex := ![1, 0]
       let v2 : Fin 2 -> Complex := ![1, -Complex.I]
       (starRingEnd Complex (v1 0) * (imH 0 0 * v1 0 + imH 0 1 * v1 1) +
        starRingEnd Complex (v1 1) * (imH 1 0 * v1 0 + imH 1 1 * v1 1)) = (-1 : Complex) /\
       (starRingEnd Complex (v2 0) * (imH 0 0 * v2 0 + imH 0 1 * v2 1) +
        starRingEnd Complex (v2 1) * (imH 1 0 * v2 0 + imH 1 1 * v2 1)) = (1 / 2 : Complex)) := by
    have hI_ne : Ne Complex.I 0 := Complex.I_ne_zero
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    have him00 : imH 0 0 = -1 := by
      dsimp [imH, H]
      simp
      field_simp [hI_ne]
      linear_combination -2 * hI2
    have him01 : imH 0 1 = (3 / 4 : Complex) * Complex.I := by
      dsimp [imH, H]
      simp [map_ofNat]
      field_simp [hI_ne]
      ring
    have him10 : imH 1 0 = -(3 / 4 : Complex) * Complex.I := by
      dsimp [imH, H]
      simp [map_ofNat]
      field_simp [hI_ne]
      ring
    have him11 : imH 1 1 = 0 := by
      dsimp [imH, H]
      simp
    have hHerm : imH.conjTranspose = imH := by
      ext i j
      fin_cases i <;> fin_cases j <;> simp [Matrix.conjTranspose, him00, him01, him10, him11, map_ofNat]
    have hDet : imH.det = (-(9 / 16 : Real) : Complex) := by
      rw [Matrix.det_fin_two, him00, him01, him10, him11]
      push_cast
      linear_combination (9 / 16 : Complex) * hI2
    have hQuad1 :
        starRingEnd Complex ((![(1 : Complex), 0] : Fin 2 -> Complex) 0) *
          (imH 0 0 * (![(1 : Complex), 0] : Fin 2 -> Complex) 0 +
           imH 0 1 * (![(1 : Complex), 0] : Fin 2 -> Complex) 1) +
        starRingEnd Complex ((![(1 : Complex), 0] : Fin 2 -> Complex) 1) *
          (imH 1 0 * (![(1 : Complex), 0] : Fin 2 -> Complex) 0 +
           imH 1 1 * (![(1 : Complex), 0] : Fin 2 -> Complex) 1) = (-1 : Complex) := by
      simp [him00, him01, him10, him11]
    have hQuad2 :
        starRingEnd Complex ((![(1 : Complex), -Complex.I] : Fin 2 -> Complex) 0) *
          (imH 0 0 * (![(1 : Complex), -Complex.I] : Fin 2 -> Complex) 0 +
           imH 0 1 * (![(1 : Complex), -Complex.I] : Fin 2 -> Complex) 1) +
        starRingEnd Complex ((![(1 : Complex), -Complex.I] : Fin 2 -> Complex) 1) *
          (imH 1 0 * (![(1 : Complex), -Complex.I] : Fin 2 -> Complex) 0 +
           imH 1 1 * (![(1 : Complex), -Complex.I] : Fin 2 -> Complex) 1) = (1 / 2 : Complex) := by
      simp [him00, him01, him10, him11]
      linear_combination -(3 / 2 : Complex) * hI2
    exact And.intro hHerm (And.intro hDet (And.intro (by norm_num) (And.intro hQuad1 hQuad2)))
  exact And.intro hP_posdef (And.intro hMetric (And.intro hScat (And.intro hPoles hImH)))

/-- Exact Algebraic Core of the Unrotated-Petz Hermitian-Kraus Diamond-Norm Bound on `I_d / d`
    and Zero-Holonomy Intermediate-Window Loss Contrast (Sec. 2.2, Thm. 2(d) & App. C.3):
    For an unrotated Petz composition `T = R o N` on maximally mixed `sigma = I_d / d` with
    Hermitian Kraus representation `{A_s}` (`sum_s A_s^2 = I_d`, `sum_s Tr(A_s^2) = d`,
    entanglement fidelity `F_e = (1 / d^2) * sum_s (Tr A_s)^2`):
    (i) exact trace-variance identity
          `(1 / 2) * sum_s (Tr(A_s^2) - (Tr A_s)^2 / d) = (d / 2) * (1 - F_e)`,
        collapsing to `1 - F_e` at `d = 2` (squeezing `1 - F_e <= D_Choi <= (1/2)||T - id||_diam <= (d/2)(1 - F_e)`
        to exact equality for qubits);
    (ii) spectral-diameter inequality `(1 / 4) * (a - b)^2 <= (1 / 2) * ((a - mu)^2 + (b - mu)^2)`
         for every real `a, b, mu` (holding with exact equality at `mu = (a + b) / 2`);
    (iii) zero-holonomy intermediate-window loss contrast at `U_i = I`, `W_i = (1 / 2) * I`:
          `((1 / 2)^2 - (1 / 2)^3)^2 = 1 / 64 > 0` even with vanishing commutator, vanishing
          holonomy, and `F_e = 1`. -/
theorem unrotated_petz_hermitian_kraus_d2_diamond_equality_and_window_loss :
    (forall (S : Finset Nat) (d : Real) (trA trA2 : Nat -> Real),
      0 < d ->
      Finset.sum S trA2 = d ->
      let fE : Real := (Finset.sum S (fun s => (trA s) ^ 2)) / d ^ 2
      (1 / 2 : Real) * Finset.sum S (fun s => trA2 s - (trA s) ^ 2 / d) = (d / 2) * (1 - fE)) /\
    (forall fE dChoi dDiam : Real,
      1 - fE <= dChoi ->
      dChoi <= dDiam ->
      dDiam <= ((2 : Real) / 2) * (1 - fE) ->
      dChoi = 1 - fE /\ dDiam = 1 - fE) /\
    (forall a b mu : Real,
      (1 / 4 : Real) * (a - b) ^ 2 <= (1 / 2 : Real) * ((a - mu) ^ 2 + (b - mu) ^ 2)) /\
    (forall a b : Real,
      (1 / 4 : Real) * (a - b) ^ 2 =
        (1 / 2 : Real) * ((a - (a + b) / 2) ^ 2 + (b - (a + b) / 2) ^ 2)) /\
    ((1 / 2 : Real) ^ 2 - (1 / 2 : Real) ^ 3 = 1 / 8 /\
      ((1 / 2 : Real) ^ 2 - (1 / 2 : Real) ^ 3) ^ 2 = 1 / 64 /\ (0 : Real) < 1 / 64) := by
  refine And.intro ?_ (And.intro ?_ (And.intro ?_ (And.intro ?_ (by norm_num))))
  . intro S d trA trA2 hd hSum fE
    rw [Finset.sum_sub_distrib, hSum, <- Finset.sum_div]
    dsimp [fE]
    field_simp [hd.ne']
  . intro fE dChoi dDiam h1 h2 h3
    constructor <;> linarith
  . intro a b mu
    have hsq : 0 <= (a + b - 2 * mu) ^ 2 := sq_nonneg _
    nlinarith
  . intro a b; ring

/-- Sharp Optimality of the `d / 2` Factor in `(1 / 2) ||T - id||_diam <= (d / 2) (1 - F_e)`
    for Every Code Dimension `d >= 2` (Sec. 2.2, Thm. 2(d) & App. C.3):
    For the two-branch direct-sum diagonal channel `N(rho) = A_1 rho A_1 (+) A_2 rho A_2` with
    `alpha_j = pi/4 + eps * h_j`, `h = (1, -1, 0, ..., 0)`, `A_1 = diag(cos alpha_j)`,
    `A_2 = diag(sin alpha_j)` on maximally mixed `sigma = I_d / d`, the unrotated Petz composition
    `T(rho) = A_1 rho A_1 + A_2 rho A_2` has entanglement fidelity
    `F_e = ((d - 2 + 2 cos eps) / d)^2` and trace distance `D_12 = sin^2 eps` on
    `(|1> + |2>) / sqrt 2`. Proves:
    (i) exact infidelity `1 - F_e = 4 (1 - cos eps) (d - 1 + cos eps) / d^2 > 0`;
    (ii) exact lower-bound ratio `D_12 / (1 - F_e) = d^2 (1 + cos eps) / (4 (d - 1 + cos eps))`;
    (iii) exact deficit `d / 2 - D_12 / (1 - F_e) = d (d - 2) (1 - cos eps) / (4 (d - 1 + cos eps)) >= 0`,
          showing BOTH exact equality at `d = 2` for every `eps` AND asymptotic saturation
          `D_12 / (1 - F_e) -> d / 2` as `cos eps -> 1^-` for every `d >= 2` (specifically,
          for any `eta > 0`, choosing `c` sufficiently close to `1` brings the ratio strictly
          within `eta` of `d / 2`). -/
theorem petz_all_d_sharpness_two_branch_diagonal_ratio :
    (forall (d eps : Real),
      2 <= d ->
      0 < Real.cos eps ->
      Real.cos eps < 1 ->
      let c := Real.cos eps
      let s := Real.sin eps
      let fE := ((d - 2 + 2 * c) / d) ^ 2
      0 < 1 - fE /\
      1 - fE = 4 * (1 - c) * (d - 1 + c) / d ^ 2 /\
      s ^ 2 / (1 - fE) = d ^ 2 * (1 + c) / (4 * (d - 1 + c)) /\
      d / 2 - s ^ 2 / (1 - fE) = d * (d - 2) * (1 - c) / (4 * (d - 1 + c)) /\
      s ^ 2 / (1 - fE) <= d / 2) /\
    (forall (d eta : Real),
      2 <= d ->
      0 < eta ->
      exists c : Real,
        0 < c /\ c < 1 /\ d / 2 - eta < d ^ 2 * (1 + c) / (4 * (d - 1 + c))) := by
  constructor
  . intro d eps hd hc_pos hc_lt1 c s fE
    have hd_pos : 0 < d := by linarith
    have h1mc : 0 < 1 - c := by linarith
    have hdm1c : 0 < d - 1 + c := by linarith
    have hInfid : 1 - fE = 4 * (1 - c) * (d - 1 + c) / d ^ 2 := by
      dsimp [fE]
      field_simp [hd_pos.ne']
      ring
    have hInfid_pos : 0 < 1 - fE := by
      rw [hInfid]
      positivity
    have hs2 : s ^ 2 = (1 - c) * (1 + c) := by
      dsimp [s, c]
      nlinarith [Real.sin_sq_add_cos_sq eps]
    have hRat : s ^ 2 / (1 - fE) = d ^ 2 * (1 + c) / (4 * (d - 1 + c)) := by
      rw [hs2, hInfid]
      field_simp [hd_pos.ne', h1mc.ne', hdm1c.ne']
    have hDef : d / 2 - s ^ 2 / (1 - fE) = d * (d - 2) * (1 - c) / (4 * (d - 1 + c)) := by
      rw [hRat]
      field_simp [hdm1c.ne']
      ring
    have hDef_nn : 0 <= d / 2 - s ^ 2 / (1 - fE) := by
      rw [hDef]
      have hdm2 : 0 <= d - 2 := by linarith
      positivity
    exact And.intro hInfid_pos (And.intro hInfid (And.intro hRat (And.intro hDef (by linarith))))
  . intro d eta hd heta
    -- Choose c = 1 - min (1/2) (2 * eta / (d * d)) in (0, 1)
    let del : Real := min (1 / 2 : Real) (eta / (d * d))
    have hd_pos : 0 < d := by linarith
    have hdel_pos : 0 < del := lt_min (by norm_num) (div_pos heta (mul_pos hd_pos hd_pos))
    have hdel_le_half : del <= 1 / 2 := min_le_left _ _
    have hdel_le_eta : del <= eta / (d * d) := min_le_right _ _
    refine Exists.intro (1 - del) (And.intro (by linarith) (And.intro (by linarith) ?_))
    have hden_pos : 0 < d - 1 + (1 - del) := by linarith
    have hden_ge1 : (1 : Real) <= 4 * (d - 1 + (1 - del)) := by linarith
    have hgap : d / 2 - d ^ 2 * (1 + (1 - del)) / (4 * (d - 1 + (1 - del))) =
        d * (d - 2) * del / (4 * (d - 1 + (1 - del))) := by
      field_simp [hden_pos.ne']
      ring
    have hnum_le : d * (d - 2) * del < eta := by
      have h1 : d * d * del <= eta := by
        have hm := mul_le_mul_of_nonneg_left hdel_le_eta (mul_pos hd_pos hd_pos).le
        have hmul : d * d * (eta / (d * d)) = eta := by field_simp [hd_pos.ne']
        linarith
      nlinarith
    have hgap_lt : d * (d - 2) * del / (4 * (d - 1 + (1 - del))) < eta := by
      have hden4 : 0 < 4 * (d - 1 + (1 - del)) := by linarith
      have hprod : d * (d - 2) * del < eta * (4 * (d - 1 + (1 - del))) := by nlinarith
      have hdiv := div_lt_div_of_pos_right hprod hden4
      have hcancel : eta * (4 * (d - 1 + (1 - del))) / (4 * (d - 1 + (1 - del))) = eta := by
        field_simp [hden4.ne']
      linarith
    linarith

end OSTQD_P14.DiamondGluingAndQRF
