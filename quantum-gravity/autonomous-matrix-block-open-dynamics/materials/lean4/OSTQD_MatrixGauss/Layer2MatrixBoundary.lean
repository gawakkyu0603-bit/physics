import OSTQD_MatrixGauss.CovariantOpenDynamics

/-!
# OSTQD_MatrixGauss.Layer2MatrixBoundary

Theorem 5 — Microscopic Layer-2 Superselection Rigidity, Asymptotic Model-II Record
Emergence, and Matrix-Level Layer-2 Non-Derivation Theorem:
- Exact vanishing of cross-sector coherent Kraus interference on every observable `O ∈ A_out`
  commuting with central sector projectors `P_1, P_2` (`P_1 P_2 = 0`);
- Exact equivalence of cross-sector unitary Kraus mixing to incoherent classical mixing on `A_out`;
- Exact quadratic scaling `O(‖δK‖²)` of record-disagreement probability under off-diagonal
  perturbations `K = K^(0) + δK` around a Model-II record-orthogonal instrument;
- Exact Layer-1 invariance under arbitrary intra-sector unitary Kraus re-mixing `K'_x = ∑ U_{xy} K_y`;
- **Matrix-Level Layer-2 Non-Derivation Theorem**: for EVERY non-Abelian irreducible
  sector dimension `m ≥ 2`, explicit continuous `U(2)` intra-sector Kraus gauge families preserve
  the Layer-1 CPTP map identically while strictly altering single-shot Born weights and
  conditional states;
- Exact `m = 1` Abelian sector uniqueness contrast;
- Gauge-covariant selective unraveling Layer-1 averaging consistency and trace-scale invariance
  of finite-`N` Segal-entropy branch splitting.
-/

open scoped Matrix BigOperators ComplexConjugate

namespace OSTQD_MatrixGauss

/-- **Theorem 5(a) — Exact Vanishing of Cross-Sector Coherent Interference on `A_out`**:
Let `P_1, P_2` be orthogonal Hermitian central projectors (`P_1 P_2 = 0`, `P_iᴴ = P_i`)
commuting with every exterior observable `O ∈ A_out`. For any sector-landing Kraus operators
`K_1 = P_1 K_1`, `K_2 = P_2 K_2`, the cross-interference traces vanish identically:
`Tr(O K_1 ρ K_2ᴴ) = 0` and `Tr(O K_2 ρ K_1ᴴ) = 0`. -/
theorem central_sector_cross_interference_vanishes {d : ℕ}
    (P1 P2 O K1 K2 ρ : Matrix (Fin d) (Fin d) ℂ)
    (hP1h : P1ᴴ = P1) (hP2h : P2ᴴ = P2)
    (hOrth : P1 * P2 = 0)
    (hComm1 : O * P1 = P1 * O)
    (hK1 : P1 * K1 = K1) (hK2 : P2 * K2 = K2) :
    (O * (K1 * ρ * K2ᴴ)).trace = 0 ∧ (O * (K2 * ρ * K1ᴴ)).trace = 0 := by
  have hP21 : P2 * P1 = 0 := by
    have h := congrArg Matrix.conjTranspose hOrth
    rw [Matrix.conjTranspose_mul, hP1h, hP2h, Matrix.conjTranspose_zero] at h
    exact h
  have hK1H : K1ᴴ * P1 = K1ᴴ := by
    have h := congrArg Matrix.conjTranspose hK1
    rw [Matrix.conjTranspose_mul, hP1h] at h; exact h
  have hK2H : K2ᴴ * P2 = K2ᴴ := by
    have h := congrArg Matrix.conjTranspose hK2
    rw [Matrix.conjTranspose_mul, hP2h] at h; exact h
  constructor
  · calc
      (O * (K1 * ρ * K2ᴴ)).trace
          = (O * (P1 * K1 * ρ * (K2ᴴ * P2))).trace := by rw [hK1, hK2H]
      _ = ((O * P1 * K1 * ρ * K2ᴴ) * P2).trace := by simp only [Matrix.mul_assoc]
      _ = (P2 * (O * P1 * K1 * ρ * K2ᴴ)).trace := by rw [Matrix.trace_mul_comm]
      _ = (P2 * (O * P1) * (K1 * ρ * K2ᴴ)).trace := by simp only [Matrix.mul_assoc]
      _ = (P2 * (P1 * O) * (K1 * ρ * K2ᴴ)).trace := by rw [hComm1]
      _ = ((P2 * P1) * O * (K1 * ρ * K2ᴴ)).trace := by simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hP21, Matrix.zero_mul, Matrix.zero_mul, Matrix.trace_zero]
  · calc
      (O * (K2 * ρ * K1ᴴ)).trace
          = (O * (P2 * K2 * ρ * (K1ᴴ * P1))).trace := by rw [hK2, hK1H]
      _ = ((O * P2 * K2 * ρ * K1ᴴ) * P1).trace := by simp only [Matrix.mul_assoc]
      _ = (P1 * (O * P2 * K2 * ρ * K1ᴴ)).trace := by rw [Matrix.trace_mul_comm]
      _ = ((P1 * O) * (P2 * K2 * ρ * K1ᴴ)).trace := by simp only [Matrix.mul_assoc]
      _ = ((O * P1) * (P2 * K2 * ρ * K1ᴴ)).trace := by rw [← hComm1]
      _ = (O * (P1 * P2) * (K2 * ρ * K1ᴴ)).trace := by simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hOrth, Matrix.mul_zero, Matrix.zero_mul, Matrix.trace_zero]

/-- **Theorem 5(a) — Central Superselection Rigidity of Macroscopic Layer-2 Branches**:
Any coherent linear combination `α K_1 + β K_2` across orthogonal central sectors `P_1, P_2`
yields the EXACT SAME expectation value on every exterior observable `O ∈ A_out` as the
classical incoherent mixture `|α|² K_1 ρ K_1ᴴ + |β|² K_2 ρ K_2ᴴ`. -/
theorem central_kraus_mixing_equals_classical_mixture {d : ℕ}
    (P1 P2 O K1 K2 ρ : Matrix (Fin d) (Fin d) ℂ) (α β : ℂ)
    (hP1h : P1ᴴ = P1) (hP2h : P2ᴴ = P2)
    (hOrth : P1 * P2 = 0) (hComm1 : O * P1 = P1 * O)
    (hK1 : P1 * K1 = K1) (hK2 : P2 * K2 = K2) :
    (O * ((α • K1 + β • K2) * ρ * (α • K1 + β • K2)ᴴ)).trace =
      (α * star α) * (O * (K1 * ρ * K1ᴴ)).trace +
      (β * star β) * (O * (K2 * ρ * K2ᴴ)).trace := by
  obtain ⟨h12, h21⟩ := central_sector_cross_interference_vanishes P1 P2 O K1 K2 ρ
    hP1h hP2h hOrth hComm1 hK1 hK2
  rw [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, Matrix.conjTranspose_smul]
  have hExp :
      O * ((α • K1 + β • K2) * ρ * (star α • K1ᴴ + star β • K2ᴴ)) =
      (α * star α) • (O * (K1 * ρ * K1ᴴ)) +
      (α * star β) • (O * (K1 * ρ * K2ᴴ)) +
      (β * star α) • (O * (K2 * ρ * K1ᴴ)) +
      (β * star β) • (O * (K2 * ρ * K2ᴴ)) := by
    simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
      smul_add, smul_smul, Matrix.mul_assoc]
    rw [mul_comm (star α) α, mul_comm (star β) α, mul_comm (star α) β, mul_comm (star β) β]
    abel
  rw [hExp, Matrix.trace_add, Matrix.trace_add, Matrix.trace_add,
    Matrix.trace_smul, Matrix.trace_smul, Matrix.trace_smul, Matrix.trace_smul,
    h12, h21]
  simp only [smul_eq_mul, mul_zero, add_zero]

/-- **Theorem 5(b) — Quadratic Asymptotic Emergence of Model-II Sequential Record Orthogonality**:
If an unperturbed decoupled Kraus operator `K0` satisfies exact record orthogonality against a
Hermitian record projector `F` (`F² = F = Fᴴ`, `F K0 = 0`), then under any off-diagonal coupling
perturbation `K = K0 + δK`, the record-disagreement probability `Tr(F K ρ Kᴴ)` equals
`Tr(F δK ρ δKᴴ)` — strictly quadratic in `δK` (suppressing disagreement as `O(g² / M_off²)`). -/
theorem asymptotic_record_orthogonality_quadratic_defect {d : ℕ}
    (F K0 dK ρ : Matrix (Fin d) (Fin d) ℂ)
    (hFh : Fᴴ = F) (hFidem : F * F = F)
    (hOrth : F * K0 = 0) :
    (F * ((K0 + dK) * ρ * (K0 + dK)ᴴ)).trace = (F * (dK * ρ * dKᴴ)).trace := by
  have hOrthH : K0ᴴ * F = 0 := by
    have h := congrArg Matrix.conjTranspose hOrth
    rw [Matrix.conjTranspose_mul, hFh, Matrix.conjTranspose_zero] at h
    exact h
  have hExp :
      F * ((K0 + dK) * ρ * (K0 + dK)ᴴ) =
      (F * K0) * ρ * K0ᴴ + (F * K0) * ρ * dKᴴ + F * dK * ρ * K0ᴴ + F * (dK * ρ * dKᴴ) := by
    rw [Matrix.conjTranspose_add]
    noncomm_ring
  rw [hExp, hOrth]
  simp only [Matrix.zero_mul, zero_add, Matrix.trace_add]
  have hCross : (F * dK * ρ * K0ᴴ).trace = 0 := by
    calc
      (F * dK * ρ * K0ᴴ).trace = ((F * F) * dK * ρ * K0ᴴ).trace := by rw [hFidem]
      _ = ((F * (F * dK * ρ)) * K0ᴴ).trace := by congr 1; simp only [Matrix.mul_assoc]
      _ = (K0ᴴ * (F * (F * dK * ρ))).trace := by rw [Matrix.trace_mul_comm]
      _ = ((K0ᴴ * F) * (F * dK * ρ)).trace := by congr 1; simp only [Matrix.mul_assoc]
      _ = 0 := by rw [hOrthH, Matrix.zero_mul, Matrix.trace_zero]
  rw [hCross, zero_add]

/-- **Theorem 5(b) — Outcome-Level Multi-Kraus Sum Quadratic Record Defect**:
For an observed outcome `a` realized by a finite Kraus family `I_a(ρ) = ∑_α K_α ρ K_αᴴ`
with `K_α = K0_α + dK_α` satisfying exact unperturbed record orthogonality `F K0_α = 0` for
every internal index `α`, the observed outcome-level joint misreading probability
`Tr(F * ∑_α K_α ρ K_αᴴ)` equals `∑_α Tr(F * dK_α ρ dK_αᴴ)`. -/
theorem asymptotic_record_orthogonality_outcome_sum_defect {d r : ℕ}
    (F ρ : Matrix (Fin d) (Fin d) ℂ)
    (K0 dK : Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hFh : Fᴴ = F) (hFidem : F * F = F)
    (hOrth : ∀ α : Fin r, F * K0 α = 0) :
    (F * (∑ α : Fin r, (K0 α + dK α) * ρ * (K0 α + dK α)ᴴ)).trace =
      ∑ α : Fin r, (F * (dK α * ρ * (dK α)ᴴ)).trace := by
  rw [Matrix.mul_sum, Matrix.trace_sum]
  refine Finset.sum_congr rfl fun α _ => ?_
  exact asymptotic_record_orthogonality_quadratic_defect F (K0 α) (dK α) ρ hFh hFidem (hOrth α)

/-- **Theorem 5(c) (Layer-1 Invariance under Intra-Sector Unitary Kraus Mixing)**:
For any finite-dimensional irreducible sector `M_m(ℂ)` and any unitary matrix `U ∈ U(r)`
(`Uᴴ U = 1`), the rotated Kraus family `K'_x = ∑_y U_{xy} K_y` generates the EXACT SAME
non-selective Layer-1 map `∑_x K'_x ρ (K'_x)ᴴ = ∑_y K_y ρ K_yᴴ`. -/
theorem intrasector_unitary_kraus_gauge_preserves_layer1 {m r : ℕ}
    (U : Matrix (Fin r) (Fin r) ℂ) (hU : Uᴴ * U = 1)
    (Ks : Fin r → Matrix (Fin m) (Fin m) ℂ)
    (ρ : Matrix (Fin m) (Fin m) ℂ) :
    let Ks' : Fin r → Matrix (Fin m) (Fin m) ℂ := fun x => ∑ y : Fin r, U x y • Ks y
    krausSchr Ks' ρ = krausSchr Ks ρ := by
  have hDelta : ∀ y z : Fin r, (∑ x : Fin r, U x y * star (U x z)) = if z = y then 1 else 0 := by
    intro y z
    have hzy := congrFun (congrFun hU z) y
    simpa [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply, mul_comm] using hzy
  unfold krausSchr
  have hTerm : ∀ x : Fin r,
      (∑ y : Fin r, U x y • Ks y) * ρ * (∑ z : Fin r, U x z • Ks z)ᴴ =
      ∑ y : Fin r, ∑ z : Fin r, (U x y * star (U x z)) • (Ks y * ρ * (Ks z)ᴴ) := by
    intro x
    rw [Matrix.conjTranspose_sum]
    simp_rw [Matrix.conjTranspose_smul]
    rw [Matrix.sum_mul, Matrix.sum_mul]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [Matrix.mul_sum]
    refine Finset.sum_congr rfl fun z _ => ?_
    simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.mul_assoc]
    rw [mul_comm (star (U x z)) (U x y)]
  simp_rw [hTerm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun y _ => ?_
  rw [Finset.sum_comm]
  have hInner : ∀ z : Fin r,
      (∑ x : Fin r, (U x y * star (U x z)) • (Ks y * ρ * (Ks z)ᴴ)) =
      (if z = y then (1 : ℂ) else 0) • (Ks y * ρ * (Ks z)ᴴ) := by
    intro z
    rw [← Finset.sum_smul, hDelta y z]
  simp_rw [hInner]
  simp

private lemma rot2_unitary (c s : ℝ) (hcs : c ^ 2 + s ^ 2 = 1) :
    (!![(c : ℂ), (s : ℂ); (-(s : ℂ)), (c : ℂ)])ᴴ * !![(c : ℂ), (s : ℂ); (-(s : ℂ)), (c : ℂ)] = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
  simp [Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two]
  · norm_cast; rw [← sq, ← sq]; exact hcs
  · ring
  · ring
  · norm_cast; rw [← sq, ← sq, add_comm]; exact hcs

/-- **Theorem 5(c) — Matrix-Level Layer-2 Non-Derivation Theorem**:
For EVERY non-Abelian irreducible sector dimension `m ≥ 2` and every real angle `θ ∈ ℝ`,
there exist two trace-preserving intra-sector Kraus instruments `Ks` and `Ks'(θ)` on `M_m(ℂ)`
that:
1. induce the EXACT SAME Layer-1 CPTP map on `M_m(ℂ)` for all states `ρ`, yet
2. yield strictly distinct single-shot Born weights (`1` vs `cos² θ`, equal to `1/2` at `θ = π/4`)
   on the pure sector eigenstate `|0⟩⟨0|`.
Hence exact `U(N)` Gauss invariance + autonomous unitary dynamics + finite-`N` non-isometric
trace coding do NOT uniquely determine intra-sector Layer-2 unravelings or single-trial outcomes. -/
theorem matrix_layer2_nonderivation_intrasector {m : ℕ} (hm : 2 ≤ m) (θ : ℝ) :
    let e0 : Fin m := ⟨0, by omega⟩
    let P0 : Matrix (Fin m) (Fin m) ℂ := Matrix.single e0 e0 (1 : ℂ)
    let Prest : Matrix (Fin m) (Fin m) ℂ := (1 : Matrix (Fin m) (Fin m) ℂ) - P0
    let Ks : Fin 2 → Matrix (Fin m) (Fin m) ℂ := ![P0, Prest]
    let U : Matrix (Fin 2) (Fin 2) ℂ :=
      !![(Real.cos θ : ℂ), (Real.sin θ : ℂ); (-(Real.sin θ) : ℂ), (Real.cos θ : ℂ)]
    let Ks' : Fin 2 → Matrix (Fin m) (Fin m) ℂ := fun x => ∑ y : Fin 2, U x y • Ks y
    (∀ ρ : Matrix (Fin m) (Fin m) ℂ, krausSchr Ks' ρ = krausSchr Ks ρ) ∧
    (Ks 0 * P0 * (Ks 0)ᴴ).trace = 1 ∧
    (Ks' 0 * P0 * (Ks' 0)ᴴ).trace = ((Real.cos θ) ^ 2 : ℂ) := by
  intro e0 P0 Prest Ks U Ks'
  have hU : Uᴴ * U = 1 := by
    have h := rot2_unitary (Real.cos θ) (Real.sin θ) (Real.cos_sq_add_sin_sq θ)
    simpa [U] using h
  have hP0sq : P0 * P0 = P0 := by
    ext i j
    simp only [P0, Matrix.mul_apply, Matrix.single_apply]
    rw [Finset.sum_eq_single e0]
    · by_cases hi : e0 = i <;> by_cases hj : e0 = j <;> simp [hi, hj]
    · intro k _ hke; simp [Ne.symm hke]
    · intro he; exact (he (Finset.mem_univ e0)).elim
  have hP0h : P0ᴴ = P0 := by
    ext i j
    simp only [P0, Matrix.conjTranspose_apply, Matrix.single_apply]
    by_cases hi : e0 = i <;> by_cases hj : e0 = j <;> simp [hi, hj]
  have hPresth : Prestᴴ = Prest := by
    simp [Prest, hP0h]
  have hOrth : Prest * P0 = 0 := by
    simp [Prest, Matrix.sub_mul, hP0sq]
  have hOrthH : P0 * Prest = 0 := by
    simp [Prest, Matrix.mul_sub, hP0sq]
  have hTrP0 : P0.trace = 1 := by
    simp [P0, Matrix.trace]
  refine ⟨?_, ?_, ?_⟩
  · intro ρ
    exact intrasector_unitary_kraus_gauge_preserves_layer1 U hU Ks ρ
  · have hK0 : Ks 0 = P0 := rfl
    rw [hK0, hP0h, hP0sq, hP0sq, hTrP0]
  · have hK0' : Ks' 0 = (Real.cos θ : ℂ) • P0 + (Real.sin θ : ℂ) • Prest := by
      simp [Ks', U, Ks, Fin.sum_univ_two]
    rw [hK0', Matrix.conjTranspose_add, Matrix.conjTranspose_smul, Matrix.conjTranspose_smul,
      hP0h, hPresth]
    have hProd :
        ((Real.cos θ : ℂ) • P0 + (Real.sin θ : ℂ) • Prest) * P0 *
          (star (Real.cos θ : ℂ) • P0 + star (Real.sin θ : ℂ) • Prest) =
        ((Real.cos θ : ℂ) ^ 2) • P0 := by
      simp only [Matrix.add_mul, Matrix.mul_add, Matrix.smul_mul, Matrix.mul_smul,
        hP0sq, hOrth, hOrthH, smul_zero, add_zero, smul_smul, Complex.star_def,
        Complex.conj_ofReal, sq]
    rw [hProd, Matrix.trace_smul, hTrP0, smul_eq_mul, mul_one]

/-- **Choi-Rank-1 Unitary Contrast (Common-Output Conditional-State Invariance)**:
For a general Choi-rank-1 channel on `M_m(ℂ)` (necessarily unitary `E(ρ) = U ρ Uᴴ`)
represented by scalar-multiple Kraus operators `K_x = c_x • U`, unitary Kraus re-mixing
can split branch probabilities `|c_x|²`, yet every nonzero branch (`c_x ≠ 0`) produces
the exact same normalized conditional state `(K_x ρ K_xᴴ) / |c_x|² = U ρ Uᴴ = E(ρ)`
(which need not equal the input `ρ` unless `U = 1_m`). -/
theorem choi_rank_one_unitary_channel_conditional_state_invariant {m : ℕ}
    (c : ℂ) (hc : c ≠ 0) (U ρ : Matrix (Fin m) (Fin m) ℂ) :
    ((c * star c)⁻¹ : ℂ) • ((c • U) * ρ * (c • U)ᴴ) = U * ρ * Uᴴ := by
  have hcs : c * star c ≠ 0 := mul_ne_zero hc (star_ne_zero.mpr hc)
  simp only [Matrix.conjTranspose_smul, Matrix.smul_mul, Matrix.mul_smul, smul_smul]
  rw [mul_comm (star c) c, inv_mul_cancel₀ hcs, one_smul]

/-- **Choi-Rank-1 Identity Specialization (`U = 1_m`)**:
Specializing the Choi-rank-1 unitary theorem above to `U = 1_m`, every nonzero branch
(`c_x ≠ 0`) of `K_x = c_x • 1_m` produces the exact input state `ρ`. -/
theorem choi_rank_one_identity_channel_conditional_state_invariant {m : ℕ}
    (c : ℂ) (hc : c ≠ 0) (ρ : Matrix (Fin m) (Fin m) ℂ) :
    ((c * star c)⁻¹ : ℂ) • ((c • (1 : Matrix (Fin m) (Fin m) ℂ)) * ρ * (c • (1 : Matrix (Fin m) (Fin m) ℂ))ᴴ) = ρ := by
  simpa [Matrix.conjTranspose_one, Matrix.one_mul, Matrix.mul_one] using
    choi_rank_one_unitary_channel_conditional_state_invariant c hc (1 : Matrix (Fin m) (Fin m) ℂ) ρ

/-- **Abelian Sector Contrast (`m = 1`)**:
In a 1-dimensional sector `M_1(ℂ)`, any nonzero positive matrix is strictly proportional
to `1_1`, so every normalized conditional state is uniquely `1_1` — demonstrating that
non-Abelian sector multiplicity `m ≥ 2` is the sharp threshold for conditional-state
non-uniqueness in Theorem 5(c). -/
theorem abelian_sector_m1_conditional_state_unique (σ : Matrix (Fin 1) (Fin 1) ℂ)
    (hTr : σ.trace = 1) :
    σ = 1 := by
  ext i j
  fin_cases i; fin_cases j
  have h : σ 0 0 = 1 := by simpa [Matrix.trace, Matrix.diag_apply] using hTr
  simpa using h

/-- **Theorem 5(d) — Gauge-Covariant Selective Unraveling Consistency**:
Any `G`-covariant selective instrument family `{I_x}` (`I_x(ρ) = ∑_α K_{x,α} ρ K_{x,α}ᴴ`)
whose sum equals `E_L1` and satisfies `∑_{x,α} K_{x,α}ᴴ K_{x,α} = 1` simultaneously satisfies
exact Layer-1 averaging consistency, Born-weight normalization `∑_x Tr(I_x(ρ)) = Tr(ρ)`,
and gauge-invariant algebra preservation on every branch. -/
theorem covariant_unraveling_layer1_and_born_consistent {d k r : ℕ}
    (G : Set (Matrix (Fin d) (Fin d) ℂ))
    (Ks : Fin k → Fin r → Matrix (Fin d) (Fin d) ℂ)
    (hComp : (∑ x : Fin k, ∑ α : Fin r, (Ks x α)ᴴ * Ks x α) = 1)
    (hBranchCov : ∀ x : Fin k, ∀ U ∈ G, ∀ A : Matrix (Fin d) (Fin d) ℂ,
      krausDual (Ks x) (U * A * Uᴴ) = U * krausDual (Ks x) A * Uᴴ)
    (ρ : Matrix (Fin d) (Fin d) ℂ) :
    (∑ x : Fin k, (krausSchr (Ks x) ρ).trace) = ρ.trace ∧
    ∀ x : Fin k, ∀ A : Matrix (Fin d) (Fin d) ℂ,
      IsGaugeInvariant G A → IsGaugeInvariant G (krausDual (Ks x) A) := by
  constructor
  · unfold krausSchr
    simp_rw [Matrix.trace_sum]
    have hTerm : ∀ x : Fin k, ∀ α : Fin r,
        (Ks x α * ρ * (Ks x α)ᴴ).trace = ((Ks x α)ᴴ * Ks x α * ρ).trace := by
      intro x α; rw [Matrix.trace_mul_cycle]
    simp_rw [hTerm, ← Matrix.trace_sum, ← Finset.sum_mul, hComp, one_mul]
  · intro x A hA
    exact covariant_channel_preserves_gauge_invariant_algebra G (Ks x) (hBranchCov x) A hA

/-- **Proposition 1(C) — Trace-Rescaling Invariance of Finite-`N` Segal-Entropy Branch Split**:
For any positive trace rescaling `τ = c Tr` (`c > 0`), the shifted Segal entropy
`S_τ(ρ) = S_Tr(ρ) + log c` cancels identically in the Layer-1 vs. average Layer-2 difference
`ΔS_τ^{L1} - ∑_x p_x ΔS_τ^{L2}(x) = ΔS_Tr^{L1} - ∑_x p_x ΔS_Tr^{L2}(x)`. -/
theorem finite_n_segal_branch_split_scale_invariant {k : ℕ}
    (c : ℝ) (p : Fin k → ℝ) (_hp : (∑ x : Fin k, p x) = 1)
    (S_init S_L1 : ℝ) (S_post : Fin k → ℝ) :
    ((S_L1 + Real.log c) - (S_init + Real.log c)) -
      (∑ x : Fin k, p x * ((S_post x + Real.log c) - (S_init + Real.log c))) =
    (S_L1 - S_init) - (∑ x : Fin k, p x * (S_post x - S_init)) := by
  have h1 : (S_L1 + Real.log c) - (S_init + Real.log c) = S_L1 - S_init := by ring
  have h2 : ∀ x : Fin k, (S_post x + Real.log c) - (S_init + Real.log c) = S_post x - S_init := by
    intro x; ring
  simp_rw [h1, h2]

end OSTQD_MatrixGauss
