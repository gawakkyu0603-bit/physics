import OSTQD_MatrixGauss.BlockDecomp

/-!
# OSTQD_MatrixGauss.CovariantOpenDynamics

Theorem 2 — `U(N_B)`-Equivariant Open Dynamics, Singlet vs. Adjoint Portal Selection Rules,
and Emergent Commuting `(t, s)` KMS-Covariant Davies GKSL Limit:
- Exact preservation of the gauge-invariant exterior algebra `A_B = B(H_BB)^{U(N_B)}`
  under any `U(N_B)`-covariant channel;
- Exact pointwise preservation of central irrep sector projectors `P_R` under singlet Kraus
  portals (zero sector leakage);
- Concrete `SU(2)` adjoint-covariant portal CPTP witness on `ℂ⁴ = 1 ⊕ 3` inducing exact
  `1 → 3` edge-mode sector transitions (`1 ⊗ Adj = Adj`);
- Trace preservation of general GKSL generators;
- Exact `(t, s)` commutation `[H_B, D] = 0` for Bohr-frequency Davies eigenoperators;
- Exact KMS stationarity `D(σ_β) = 0`, GNS detailed balance symmetry, and nonpositive GNS
  `χ²` dissipation derivative for paired detailed-balance Davies generators.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixGauss

/-- Heisenberg dual Kraus map `E†(A) = ∑_k K_kᴴ A K_k`. -/
def krausDual {d r : ℕ} (Ks : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (A : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ k : Fin r, (Ks k)ᴴ * A * Ks k

/-- Schrödinger Kraus map `E(ρ) = ∑_k K_k ρ K_kᴴ`. -/
def krausSchr {d r : ℕ} (Ks : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ k : Fin r, Ks k * ρ * (Ks k)ᴴ

/-- Gauge-invariant exterior subalgebra predicate `∀ U ∈ G, U A Uᴴ = A`. -/
def IsGaugeInvariant {d : ℕ} (G : Set (Matrix (Fin d) (Fin d) ℂ))
    (A : Matrix (Fin d) (Fin d) ℂ) : Prop :=
  ∀ U ∈ G, U * A * Uᴴ = A

/-- **Theorem 2(a)**: Any `G`-covariant channel (`E†(U A Uᴴ) = U E†(A) Uᴴ` for `U ∈ G`)
strictly preserves the gauge-invariant exterior subalgebra `A_B`. -/
theorem covariant_channel_preserves_gauge_invariant_algebra {d r : ℕ}
    (G : Set (Matrix (Fin d) (Fin d) ℂ))
    (Ks : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hCov : ∀ U ∈ G, ∀ A : Matrix (Fin d) (Fin d) ℂ,
      krausDual Ks (U * A * Uᴴ) = U * krausDual Ks A * Uᴴ)
    (A : Matrix (Fin d) (Fin d) ℂ)
    (hA : IsGaugeInvariant G A) :
    IsGaugeInvariant G (krausDual Ks A) := by
  intro U hU
  rw [← hCov U hU A, hA U hU]

/-- **Theorem 2(b) (Singlet Portal Superselection Conservation)**:
If every Kraus operator `K_k` commutes with a Hermitian sector projector `P` (`P² = P = Pᴴ`),
then the channel preserves sector support (`E(P ρ P) = P E(ρ) P`) and conserves sector
probability (`Tr(P E(ρ)) = Tr(P ρ)`) when the channel is trace-preserving (`∑ K_kᴴ K_k = 1`). -/
theorem singlet_kraus_preserves_central_sector {d r : ℕ}
    (Ks : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (P : Matrix (Fin d) (Fin d) ℂ)
    (_hPidem : P * P = P) (hPherm : Pᴴ = P)
    (hComm : ∀ k : Fin r, Ks k * P = P * Ks k)
    (hTP : (∑ k : Fin r, (Ks k)ᴴ * Ks k) = 1)
    (ρ : Matrix (Fin d) (Fin d) ℂ) :
    krausSchr Ks (P * ρ * P) = P * krausSchr Ks ρ * P ∧
    (P * krausSchr Ks ρ).trace = (P * ρ).trace := by
  have hCommH : ∀ k : Fin r, (Ks k)ᴴ * P = P * (Ks k)ᴴ := by
    intro k
    have h := congrArg Matrix.conjTranspose (hComm k)
    rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_mul, hPherm] at h
    exact h.symm
  constructor
  · unfold krausSchr
    rw [Matrix.mul_sum, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun k _ => ?_
    calc
      Ks k * (P * ρ * P) * (Ks k)ᴴ
          = (Ks k * P) * ρ * (P * (Ks k)ᴴ) := by noncomm_ring
      _ = (P * Ks k) * ρ * ((Ks k)ᴴ * P) := by rw [hComm k, hCommH k]
      _ = P * (Ks k * ρ * (Ks k)ᴴ) * P := by noncomm_ring
  · unfold krausSchr
    rw [Matrix.mul_sum, Matrix.trace_sum]
    have hTerm : ∀ k : Fin r, (P * (Ks k * ρ * (Ks k)ᴴ)).trace = ((Ks k)ᴴ * Ks k * (P * ρ)).trace := by
      intro k
      calc
        (P * (Ks k * ρ * (Ks k)ᴴ)).trace
            = ((Ks k)ᴴ * (P * Ks k * ρ)).trace := by
              have h1 : P * (Ks k * ρ * (Ks k)ᴴ) = (P * Ks k * ρ) * (Ks k)ᴴ := by noncomm_ring
              rw [h1, Matrix.trace_mul_comm]
        _ = ((Ks k)ᴴ * (Ks k * P * ρ)).trace := by rw [hComm k]
        _ = ((Ks k)ᴴ * Ks k * (P * ρ)).trace := by noncomm_ring
    simp_rw [hTerm]
    rw [← Matrix.trace_sum, ← Finset.sum_mul, hTP, one_mul]

/-- Concrete `SU(2)` adjoint-covariant portal Kraus operators on `ℂ⁴ = 1 ⊕ 3`
(index `0`: singlet `1`, indices `1, 2, 3`: adjoint triplet `3`).
Each `K_a` (`a = 0, 1, 2`) swaps the singlet into triplet component `a + 1` and returns
component `a + 1` to the singlet (with factor `1/√3` on `1 → 3` for exact trace preservation). -/
noncomputable def su2AdjointPortalKraus (a : Fin 3) : Matrix (Fin 4) (Fin 4) ℂ :=
  Matrix.of fun i j =>
    let idx : ℕ := a.val + 1
    if i.val = idx ∧ j.val = 0 then ((1 : ℝ) / Real.sqrt 3 : ℂ)
    else if i.val = 0 ∧ j.val = idx then 1
    else 0

/-- **Theorem 2(b) (Adjoint Portal Sector-Transition Witness)**:
The three adjoint-covariant Kraus operators `{K_1, K_2, K_3}` on `ℂ⁴ = 1 ⊕ 3` form an exact
trace-preserving CPTP channel (`∑_a K_aᴴ K_a = 1_4`) that maps the singlet projector `P_1 = |0⟩⟨0|`
strictly into the triplet sector `P_3` with transition probability `Tr(P_3 E(P_1)) = 1`
(realizing the representation selection rule `1 ⊗ Adj = Adj`). -/
theorem su2_adjoint_portal_induces_sector_transition :
    let P1 : Matrix (Fin 4) (Fin 4) ℂ := Matrix.of fun i j => if i.val = 0 ∧ j.val = 0 then 1 else 0
    let P3 : Matrix (Fin 4) (Fin 4) ℂ := Matrix.of fun i j => if i = j ∧ 0 < i.val then 1 else 0
    (∑ a : Fin 3, (su2AdjointPortalKraus a)ᴴ * su2AdjointPortalKraus a) = 1 ∧
    (P1 * krausSchr su2AdjointPortalKraus P1).trace = 0 ∧
    (P3 * krausSchr su2AdjointPortalKraus P1).trace = 1 := by
  have hsq : ((Real.sqrt 3 : ℂ)⁻¹) * ((Real.sqrt 3 : ℂ)⁻¹) = (1 / 3 : ℂ) := by
    rw [← mul_inv]
    norm_cast
    rw [Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 3)]
    norm_num
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
    simp [su2AdjointPortalKraus, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Fin.sum_univ_three, Fin.sum_univ_four, hsq]
    norm_num
  · simp [krausSchr, su2AdjointPortalKraus, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply,
      Matrix.conjTranspose_apply, Fin.sum_univ_three, Fin.sum_univ_four]
  · simp [krausSchr, su2AdjointPortalKraus, Matrix.trace, Matrix.diag_apply, Matrix.mul_apply,
      Matrix.conjTranspose_apply, Fin.sum_univ_three, Fin.sum_univ_four, hsq]
    norm_num

/-- GKSL dissipator `D(ρ) = ∑_k γ_k (L_k ρ L_kᴴ - (1/2) (L_kᴴ L_k ρ + ρ L_kᴴ L_k))`. -/
noncomputable def gkslDissipator {d r : ℕ} (γ : Fin r → ℝ) (Ls : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ k : Fin r, (γ k : ℂ) •
    (Ls k * ρ * (Ls k)ᴴ - ((1 / 2 : ℂ) • ((Ls k)ᴴ * Ls k * ρ + ρ * ((Ls k)ᴴ * Ls k))))

/-- Hamiltonian Liouvillian `H_flow(ρ) = -i [H, ρ]`. -/
def hamFlow {d : ℕ} (H ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  (-Complex.I) • comm H ρ

/-- **GKSL Trace Preservation**: `Tr(H_flow(ρ) + D(ρ)) = 0` for arbitrary Hermitian `H`,
rates `γ_k`, and jump operators `L_k`. -/
theorem gksl_trace_preserving {d r : ℕ} (H : Matrix (Fin d) (Fin d) ℂ)
    (γ : Fin r → ℝ) (Ls : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) :
    (hamFlow H ρ + gkslDissipator γ Ls ρ).trace = 0 := by
  rw [Matrix.trace_add]
  have hH : (hamFlow H ρ).trace = 0 := by
    unfold hamFlow
    rw [Matrix.trace_smul, diag_block_comm_trace_zero, smul_zero]
  have hD : (gkslDissipator γ Ls ρ).trace = 0 := by
    unfold gkslDissipator
    rw [Matrix.trace_sum]
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [Matrix.trace_smul, Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_add]
    have h1 : (Ls k * ρ * (Ls k)ᴴ).trace = ((Ls k)ᴴ * Ls k * ρ).trace := by
      rw [Matrix.trace_mul_cycle]
    have h2 : (ρ * ((Ls k)ᴴ * Ls k)).trace = ((Ls k)ᴴ * Ls k * ρ).trace := by
      rw [Matrix.trace_mul_comm]
    rw [h1, h2]
    simp only [smul_eq_mul]
    ring
  rw [hH, hD, add_zero]

private lemma smul_comm_sub_half {d : ℕ} (c z : ℂ) (H A B : Matrix (Fin d) (Fin d) ℂ) :
    z • (H * (c • (A - (1 / 2 : ℂ) • B)) - (c • (A - (1 / 2 : ℂ) • B)) * H) =
    c • (z • (H * A - A * H) - (1 / 2 : ℂ) • (z • (H * B - B * H))) := by
  ext i j
  simp only [Matrix.smul_apply, Matrix.sub_apply, Matrix.mul_smul, Matrix.smul_mul,
    Matrix.mul_sub, Matrix.sub_mul, smul_eq_mul]
  ring

/-- **Theorem 2(c) — Exact Emergent `(t, s)` Commutation in the Davies Limit**:
For any Hermitian `H` and Bohr-frequency jump eigenoperators satisfying `[H, L_k] = -ω_k L_k`
(`ω_k ∈ ℝ`), the Hamiltonian unitary flow `H_flow` and Davies dissipator `D` commute identically:
`H_flow (D ρ) = D (H_flow ρ)` for all `ρ`. -/
theorem davies_eigenoperators_commute_with_hamiltonian_flow {d r : ℕ}
    (H : Matrix (Fin d) (Fin d) ℂ) (hH : Hᴴ = H)
    (γ ω : Fin r → ℝ) (Ls : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hEigen : ∀ k : Fin r, comm H (Ls k) = (-(ω k : ℂ)) • Ls k)
    (ρ : Matrix (Fin d) (Fin d) ℂ) :
    hamFlow H (gkslDissipator γ Ls ρ) = gkslDissipator γ Ls (hamFlow H ρ) := by
  have hAdj : ∀ k : Fin r, comm H (Ls k)ᴴ = (ω k : ℂ) • (Ls k)ᴴ := by
    intro k
    have h := congrArg Matrix.conjTranspose (hEigen k)
    unfold comm at h ⊢
    rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
      Matrix.conjTranspose_smul, hH] at h
    have hstar : star (-(ω k : ℂ)) = -(ω k : ℂ) := by simp
    rw [hstar] at h
    calc
      H * (Ls k)ᴴ - (Ls k)ᴴ * H = -((Ls k)ᴴ * H - H * (Ls k)ᴴ) := by abel
      _ = -((-(ω k : ℂ)) • (Ls k)ᴴ) := by rw [h]
      _ = (ω k : ℂ) • (Ls k)ᴴ := by simp
  have hNumComm : ∀ k : Fin r, H * ((Ls k)ᴴ * Ls k) = ((Ls k)ᴴ * Ls k) * H := by
    intro k
    have h1 : H * (Ls k)ᴴ = (Ls k)ᴴ * H + (ω k : ℂ) • (Ls k)ᴴ := by
      have ha := hAdj k; unfold comm at ha
      calc H * (Ls k)ᴴ = (Ls k)ᴴ * H + (H * (Ls k)ᴴ - (Ls k)ᴴ * H) := by abel
      _ = (Ls k)ᴴ * H + (ω k : ℂ) • (Ls k)ᴴ := by rw [ha]
    have h2 : H * Ls k = Ls k * H - (ω k : ℂ) • Ls k := by
      have he := hEigen k; unfold comm at he
      calc H * Ls k = Ls k * H + (H * Ls k - Ls k * H) := by abel
      _ = Ls k * H + (-(ω k : ℂ)) • Ls k := by rw [he]
      _ = Ls k * H - (ω k : ℂ) • Ls k := by rw [neg_smul, sub_eq_add_neg]
    calc
      H * ((Ls k)ᴴ * Ls k) = (H * (Ls k)ᴴ) * Ls k := by noncomm_ring
      _ = ((Ls k)ᴴ * H + (ω k : ℂ) • (Ls k)ᴴ) * Ls k := by rw [h1]
      _ = (Ls k)ᴴ * (H * Ls k) + (ω k : ℂ) • ((Ls k)ᴴ * Ls k) := by
            rw [add_mul, Matrix.smul_mul, Matrix.mul_assoc]
      _ = (Ls k)ᴴ * (Ls k * H - (ω k : ℂ) • Ls k) + (ω k : ℂ) • ((Ls k)ᴴ * Ls k) := by rw [h2]
      _ = ((Ls k)ᴴ * Ls k) * H := by
            rw [Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_assoc]; abel
  have hJumpComm : ∀ k : Fin r,
      comm H (Ls k * ρ * (Ls k)ᴴ) = Ls k * comm H ρ * (Ls k)ᴴ := by
    intro k
    have h1 : H * Ls k = Ls k * H - (ω k : ℂ) • Ls k := by
      have he := hEigen k; unfold comm at he
      calc H * Ls k = Ls k * H + (H * Ls k - Ls k * H) := by abel
      _ = Ls k * H + (-(ω k : ℂ)) • Ls k := by rw [he]
      _ = Ls k * H - (ω k : ℂ) • Ls k := by rw [neg_smul, sub_eq_add_neg]
    have h2 : (Ls k)ᴴ * H = H * (Ls k)ᴴ - (ω k : ℂ) • (Ls k)ᴴ := by
      have ha := hAdj k; unfold comm at ha
      calc (Ls k)ᴴ * H = H * (Ls k)ᴴ - (H * (Ls k)ᴴ - (Ls k)ᴴ * H) := by abel
      _ = H * (Ls k)ᴴ - (ω k : ℂ) • (Ls k)ᴴ := by rw [ha]
    unfold comm
    calc
      H * (Ls k * ρ * (Ls k)ᴴ) - (Ls k * ρ * (Ls k)ᴴ) * H
          = (H * Ls k) * ρ * (Ls k)ᴴ - Ls k * ρ * ((Ls k)ᴴ * H) := by noncomm_ring
      _ = (Ls k * H - (ω k : ℂ) • Ls k) * ρ * (Ls k)ᴴ -
            Ls k * ρ * (H * (Ls k)ᴴ - (ω k : ℂ) • (Ls k)ᴴ) := by rw [h1, h2]
      _ = Ls k * (H * ρ - ρ * H) * (Ls k)ᴴ := by
            simp only [Matrix.sub_mul, Matrix.mul_sub, Matrix.smul_mul, Matrix.mul_smul,
              Matrix.mul_assoc]
            abel
  unfold hamFlow gkslDissipator
  simp only [comm]
  rw [Matrix.mul_sum, Matrix.sum_mul, ← Finset.sum_sub_distrib, Finset.smul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  have hJC := hJumpComm k
  have hNC := hNumComm k
  unfold comm at hJC
  have hCommTerm2 :
      H * ((Ls k)ᴴ * Ls k * ρ + ρ * ((Ls k)ᴴ * Ls k)) -
        ((Ls k)ᴴ * Ls k * ρ + ρ * ((Ls k)ᴴ * Ls k)) * H =
      (Ls k)ᴴ * Ls k * (H * ρ - ρ * H) + (H * ρ - ρ * H) * ((Ls k)ᴴ * Ls k) := by
    calc
      H * ((Ls k)ᴴ * Ls k * ρ + ρ * ((Ls k)ᴴ * Ls k)) -
          ((Ls k)ᴴ * Ls k * ρ + ρ * ((Ls k)ᴴ * Ls k)) * H
          = (H * ((Ls k)ᴴ * Ls k)) * ρ + H * ρ * ((Ls k)ᴴ * Ls k) -
              ((Ls k)ᴴ * Ls k * ρ * H + ρ * (((Ls k)ᴴ * Ls k) * H)) := by noncomm_ring
      _ = (((Ls k)ᴴ * Ls k) * H) * ρ + H * ρ * ((Ls k)ᴴ * Ls k) -
            ((Ls k)ᴴ * Ls k * ρ * H + ρ * (H * ((Ls k)ᴴ * Ls k))) := by rw [hNC]
      _ = (Ls k)ᴴ * Ls k * (H * ρ - ρ * H) + (H * ρ - ρ * H) * ((Ls k)ᴴ * Ls k) := by
            noncomm_ring
  rw [smul_comm_sub_half, hJC, hCommTerm2]
  simp only [Matrix.mul_smul, Matrix.smul_mul, smul_add]

/-- Paired Bohr-transition Davies dissipator on an eigenbasis `Fin d`:
`D_{ij}(ρ) = γ_{ij} (E_{ij} ρ E_{ji} - (1/2) {E_{jj}, ρ})`. -/
noncomputable def pairedDaviesDissipator {d : ℕ} (γ : Fin d → Fin d → ℝ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ i : Fin d, ∑ j : Fin d, (γ i j : ℂ) •
    (Matrix.single i j (1 : ℂ) * ρ * Matrix.single j i (1 : ℂ) -
      (1 / 2 : ℂ) • (Matrix.single j j (1 : ℂ) * ρ + ρ * Matrix.single j j (1 : ℂ)))

/-- **Theorem 2(c) — Exact KMS Stationarity and GNS `χ²` Monotonicity**:
For any positive Gibbs spectrum `w : Fin d → ℝ` (`w_i > 0`) and nonnegative transition rates
`γ_{ij} ≥ 0` obeying exact KMS detailed balance `γ_{ij} w_j = γ_{ji} w_i`:
1. The thermal state `σ = diag(w)` is an exact stationary state: `D(σ) = 0`;
2. The diagonal GNS `χ²` dissipation rate is nonpositive:
   `Re ∑_i (1/w_i) Δ_i (D(diag Δ))_{ii} = -(1/2) ∑_{i,j} γ_{ij} w_j (Δ_i/w_i - Δ_j/w_j)² ≤ 0`. -/
theorem davies_kms_stationary_and_gns_chi2_decay {d : ℕ}
    (w : Fin d → ℝ) (hw : ∀ i, 0 < w i)
    (γ : Fin d → Fin d → ℝ) (hγ : ∀ i j, 0 ≤ γ i j)
    (hDB : ∀ i j, γ i j * w j = γ j i * w i) :
    pairedDaviesDissipator γ (Matrix.diagonal fun i => (w i : ℂ)) = 0 ∧
    ∀ Δ : Fin d → ℝ,
      (∑ i : Fin d, (Δ i / w i) *
        (pairedDaviesDissipator γ (Matrix.diagonal fun k => (Δ k : ℂ)) i i).re) ≤ 0 := by
  have hS1 : ∀ (x : Fin d → ℝ) (i j a b : Fin d),
      (Matrix.single i j (1 : ℂ) * Matrix.diagonal (fun k => (x k : ℂ)) *
        Matrix.single j i (1 : ℂ)) a b =
      if i = a ∧ i = b then (x j : ℂ) else 0 := by
    intro x i j a b
    simp only [Matrix.mul_apply, Matrix.single_apply, Matrix.diagonal_apply]
    by_cases hia : i = a
    · subst hia
      by_cases hib : i = b
      · subst hib
        simp only [and_self, ↓reduceIte]
        rw [Finset.sum_eq_single j]
        · rw [Finset.sum_eq_single j]
          · simp
          · intro l _ hlj; simp [Ne.symm hlj]
          · intro hj; exact (hj (Finset.mem_univ j)).elim
        · intro k _ hkj; simp [Ne.symm hkj]
        · intro hj; exact (hj (Finset.mem_univ j)).elim
      · simp only [true_and, hib, ↓reduceIte]
        refine Finset.sum_eq_zero fun k _ => by simp
    · simp only [hia, false_and, ↓reduceIte]
      refine Finset.sum_eq_zero fun k _ => by simp
  have hS2 : ∀ (x : Fin d → ℝ) (j a b : Fin d),
      (Matrix.single j j (1 : ℂ) * Matrix.diagonal (fun k => (x k : ℂ))) a b =
      if j = a ∧ j = b then (x j : ℂ) else 0 := by
    intro x j a b
    simp only [Matrix.mul_apply, Matrix.single_apply, Matrix.diagonal_apply]
    by_cases hja : j = a
    · subst hja
      by_cases hjb : j = b
      · subst hjb
        simp only [and_self, ↓reduceIte]
        rw [Finset.sum_eq_single j]
        · simp
        · intro k _ hkj; simp [Ne.symm hkj]
        · intro hj; exact (hj (Finset.mem_univ j)).elim
      · simp only [true_and, hjb, ↓reduceIte]
        refine Finset.sum_eq_zero fun k _ => ?_
        by_cases hkj : j = k
        · subst hkj; simp [hjb]
        · simp [hkj]
    · simp only [hja, false_and, ↓reduceIte]
      refine Finset.sum_eq_zero fun k _ => by simp
  have hS3 : ∀ (x : Fin d → ℝ) (j a b : Fin d),
      (Matrix.diagonal (fun k => (x k : ℂ)) * Matrix.single j j (1 : ℂ)) a b =
      if j = a ∧ j = b then (x j : ℂ) else 0 := by
    intro x j a b
    simp only [Matrix.mul_apply, Matrix.single_apply, Matrix.diagonal_apply]
    by_cases hjb : j = b
    · subst hjb
      by_cases hja : j = a
      · subst hja
        simp only [and_self, ↓reduceIte]
        rw [Finset.sum_eq_single j]
        · simp
        · intro k _ hkj; simp [Ne.symm hkj]
        · intro hj; exact (hj (Finset.mem_univ j)).elim
      · simp only [hja, and_true, ↓reduceIte]
        refine Finset.sum_eq_zero fun k _ => ?_
        by_cases hkj : j = k
        · subst hkj; simp [Ne.symm hja]
        · simp [hkj]
    · simp only [hjb, and_false, ↓reduceIte]
      refine Finset.sum_eq_zero fun k _ => by simp
  have hDiagEntry : ∀ (x : Fin d → ℝ) (a b : Fin d),
      pairedDaviesDissipator γ (Matrix.diagonal fun k => (x k : ℂ)) a b =
        if a = b then ((∑ j : Fin d, (γ a j * x j - γ j a * x a)) : ℂ) else 0 := by
    intro x a b
    unfold pairedDaviesDissipator
    simp only [Matrix.sum_apply, Matrix.smul_apply, Matrix.sub_apply, Matrix.add_apply,
      hS1, hS2, hS3, smul_eq_mul]
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte, and_self]
      have hSplit : ∀ i j : Fin d,
          (γ i j : ℂ) * ((if i = a then (x j : ℂ) else 0) -
            (1 / 2 : ℂ) * ((if j = a then (x j : ℂ) else 0) +
              (if j = a then (x j : ℂ) else 0))) =
          (if i = a then (γ i j : ℂ) * (x j : ℂ) else 0) -
          (if j = a then (γ i j : ℂ) * (x a : ℂ) else 0) := by
        intro i j
        by_cases hia : i = a <;> by_cases hja : j = a
        · subst hia; subst hja; simp only [↓reduceIte]; ring
        · subst hia; simp only [↓reduceIte, hja]; ring
        · subst hja; simp only [↓reduceIte, hia]; ring
        · simp only [hia, hja, ↓reduceIte]; ring
      simp_rw [hSplit, Finset.sum_sub_distrib]
      have hT1 : (∑ i : Fin d, ∑ j : Fin d, if i = a then (γ i j : ℂ) * (x j : ℂ) else 0) =
          ∑ j : Fin d, (γ a j : ℂ) * (x j : ℂ) := by
        rw [Finset.sum_eq_single a]
        · simp
        · intro i _ hia; simp [hia]
        · intro ha; exact (ha (Finset.mem_univ a)).elim
      have hT2 : (∑ i : Fin d, ∑ j : Fin d, if j = a then (γ i j : ℂ) * (x a : ℂ) else 0) =
          ∑ i : Fin d, (γ i a : ℂ) * (x a : ℂ) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [Finset.sum_eq_single a]
        · simp
        · intro j _ hja; simp [hja]
        · intro ha; exact (ha (Finset.mem_univ a)).elim
      rw [hT1, hT2, ← Finset.sum_sub_distrib]
    · simp only [hab, ↓reduceIte]
      refine Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => ?_
      have hni : ¬(i = a ∧ i = b) := fun h => hab (h.1.symm.trans h.2)
      have hnj : ¬(j = a ∧ j = b) := fun h => hab (h.1.symm.trans h.2)
      simp [hni, hnj]
  constructor
  · ext a b
    rw [hDiagEntry w a b]
    by_cases hab : a = b
    · subst hab
      simp only [↓reduceIte, Matrix.zero_apply]
      have hz : (∑ j : Fin d, (γ a j * w j - γ j a * w a)) = 0 :=
        Finset.sum_eq_zero fun j _ => sub_eq_zero.mpr (hDB a j)
      exact_mod_cast hz
    · simp [hab]
  · intro Δ
    have hRe : ∀ i : Fin d,
        (pairedDaviesDissipator γ (Matrix.diagonal fun k => (Δ k : ℂ)) i i).re =
          ∑ j : Fin d, (γ i j * Δ j - γ j i * Δ i) := by
      intro i
      rw [hDiagEntry Δ i i]
      simp
    simp_rw [hRe]
    have hSym :
        (∑ i : Fin d, (Δ i / w i) * ∑ j : Fin d, (γ i j * Δ j - γ j i * Δ i)) =
        -(1 / 2 : ℝ) * ∑ i : Fin d, ∑ j : Fin d,
          γ i j * w j * (Δ i / w i - Δ j / w j) ^ 2 := by
      have hLHS :
          (∑ i : Fin d, (Δ i / w i) * ∑ j : Fin d, (γ i j * Δ j - γ j i * Δ i)) =
          ∑ i : Fin d, ∑ j : Fin d,
            γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ i / w i) ^ 2) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => ?_
        have hwi : w i ≠ 0 := ne_of_gt (hw i)
        have hwj : w j ≠ 0 := ne_of_gt (hw j)
        have hdb := hDB i j
        have h1 : (Δ i / w i) * (γ i j * Δ j) = γ i j * w j * ((Δ i / w i) * (Δ j / w j)) := by
          field_simp
        have h2 : (Δ i / w i) * (γ j i * Δ i) = γ i j * w j * (Δ i / w i) ^ 2 := by
          calc
            (Δ i / w i) * (γ j i * Δ i) = (γ j i * w i) * (Δ i / w i) ^ 2 := by
              field_simp
            _ = (γ i j * w j) * (Δ i / w i) ^ 2 := by rw [hdb]
        rw [mul_sub, h1, h2, ← mul_sub]
      rw [hLHS]
      have hSwap :
          (∑ i : Fin d, ∑ j : Fin d,
            γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ i / w i) ^ 2)) =
          (∑ i : Fin d, ∑ j : Fin d,
            γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ j / w j) ^ 2)) := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
        rw [hDB j i]
        ring
      have hTwo :
          2 * (∑ i : Fin d, ∑ j : Fin d,
            γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ i / w i) ^ 2)) =
          -(∑ i : Fin d, ∑ j : Fin d,
            γ i j * w j * (Δ i / w i - Δ j / w j) ^ 2) := by
        calc
          2 * (∑ i : Fin d, ∑ j : Fin d,
              γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ i / w i) ^ 2))
              = (∑ i : Fin d, ∑ j : Fin d,
                  γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ i / w i) ^ 2)) +
                (∑ i : Fin d, ∑ j : Fin d,
                  γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ j / w j) ^ 2)) := by
                rw [two_mul]; congr 1
          _ = ∑ i : Fin d, ∑ j : Fin d,
                (γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ i / w i) ^ 2) +
                 γ i j * w j * ((Δ i / w i) * (Δ j / w j) - (Δ j / w j) ^ 2)) := by
                simp_rw [← Finset.sum_add_distrib]
          _ = ∑ i : Fin d, ∑ j : Fin d,
                -(γ i j * w j * (Δ i / w i - Δ j / w j) ^ 2) := by
                refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
                ring
          _ = -(∑ i : Fin d, ∑ j : Fin d,
                γ i j * w j * (Δ i / w i - Δ j / w j) ^ 2) := by
                simp_rw [Finset.sum_neg_distrib]
      linarith
    rw [hSym]
    have hNonneg : 0 ≤ ∑ i : Fin d, ∑ j : Fin d,
        γ i j * w j * (Δ i / w i - Δ j / w j) ^ 2 :=
      Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
        mul_nonneg (mul_nonneg (hγ i j) (le_of_lt (hw j))) (sq_nonneg _)
    linarith

/-- Discrete algebraic Duhamel telescoping identity for comparing unitary matrix evolution
against an approximate emergent `(t, s)` semigroup step-by-step. -/
theorem discrete_duhamel_telescoping {d : ℕ}
    (E D : Matrix (Fin d) (Fin d) ℂ) :
    ∀ n : ℕ,
      E ^ n - D ^ n =
        ∑ k ∈ Finset.range n, E ^ k * (E - D) * D ^ (n - 1 - k) := by
  intro n
  induction n with
  | zero => simp
  | succ m ih =>
    rw [Finset.sum_range_succ, Nat.add_sub_cancel, Nat.sub_self, pow_zero, Matrix.mul_one]
    have hShift :
        (∑ k ∈ Finset.range m, E ^ k * (E - D) * D ^ (m - k)) =
        (∑ k ∈ Finset.range m, E ^ k * (E - D) * D ^ (m - 1 - k)) * D := by
      rw [Matrix.sum_mul]
      refine Finset.sum_congr rfl fun k hk => ?_
      have hkm : k < m := Finset.mem_range.mp hk
      have hexp : m - k = (m - 1 - k) + 1 := by omega
      rw [hexp, pow_succ]
      simp only [Matrix.mul_assoc]
    rw [hShift, ← ih]
    calc
      E ^ (m + 1) - D ^ (m + 1)
          = E ^ m * E - D ^ m * D := by rw [pow_succ, pow_succ]
      _ = (E ^ m - D ^ m) * D + E ^ m * (E - D) := by noncomm_ring

end OSTQD_MatrixGauss
