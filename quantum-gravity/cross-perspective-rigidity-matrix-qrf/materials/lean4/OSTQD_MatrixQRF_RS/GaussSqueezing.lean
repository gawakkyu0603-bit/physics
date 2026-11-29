import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Topology.Algebra.Order.LiminfLimsup
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Tactic

/-!
# OSTQD_MatrixQRF_RS.GaussSqueezing

Theorem 3 — Relational Matrix Quantum Reference Frames, Exact Non-Commuting Rank-`k ≤ N_BH`
SVD Kinetic Renormalization, All-Orders `g`-Independent `D = 2` Gauss-Law Squeezing,
Soft-Cloud Scalar Variance Compression, and Large-`N_BH` Operational Overlap Decay:

- **Exact Non-Commuting `D ≥ 2` Kinetic Block-SVD Spectrum Transfer**: for any rectangular
  matrix `A = (A_⊥^2, ..., A_⊥^D) ∈ M_{n × m}(ℂ)` (commuting or non-commuting, including
  fuzzy spheres) with `k = rank(A) ≤ n`, every vector `v ∈ ker A` (dimension `m - k ≥ (D - 2) n`)
  satisfies `(1 + r⁻² Aᴴ A) v = v` (`Z = 1`, unsqueezed in the kinetic form `K`), while every
  eigenmode `A Aᴴ u = μ u` transfers identically to
  `(1 + r⁻² Aᴴ A)(Aᴴ u) = (1 + μ / r²)(Aᴴ u)`;
- **Scope note on full potential Hessian (`D = 2` vs `D ≥ 3`)**: in `D = 2`, transverse
  commutator potential terms vanish identically so `V = ω_off² 1` is exact for Eq. (10) and the
  isotropic-potential overlap identities below (`sqOverlap`, `pVac`, `pOffExact`) give the exact
  all-orders `g`-independent ground-state overlap. In `D ≥ 3`, the full Eq. (10) potential Hessian
  acquires transverse commutator stiffening `g² (1 ⊗ A_⊥² - Aᴴ A)` and non-Abelian curvature
  `g² C_{[A,A]}`, so the formulas below apply specifically to `D = 2`, to isotropic-potential
  reduced models, or (relative to the full-potential reference `B₀ = √V`) to commuting `D ≥ 3`
  backgrounds where `[K, V] = 0`;
- Exact Gauss-law metric renormalization `metricZ R r = 1 + R² / r²` (`≥ 1`, strictly
  `> 1` for `R ≠ 0, r ≠ 0`, strictly decreasing in `r > 0`);
- Exact single-mode squeezed-vacuum overlap `sqOverlap Z = 2 Z^{1/4} / (1 + √Z)` and
  mixing ratio `sqTanh Z = (√Z - 1) / (√Z + 1)` obeying exact `sech² + tanh² = 1`
  (`sqOverlap² + sqTanh² = 1`), `0 < sqOverlap Z ≤ 1`, and strict `< 1` for `Z > 1`;
- Exact cancellation of the Yang–Mills string frequency `ω(g)` in the all-orders
  isotropic-potential squeezed overlap (`g`-independence at every order in `R_BH / r`);
- Isotropic-potential rank-`N_BH` vacuum survival `pVac N_BH Z = (sqOverlap Z)^(2 * N_BH)`
  and exact **Large-`N_BH` Anderson Orthogonality Catastrophe**:
  `Tendsto (fun N => pVac N Z) atTop (nhds 0)` for `Z > 1`;
- Exact scalar harmonic variance inequality showing that a positive centrifugal shift
  `ω / d² > 0` strictly compresses harmonic variance `1 / (2 √(m² + ω/d²)) < 1 / (2 m)`.
-/

open Filter Topology
open scoped Matrix

namespace OSTQD_MatrixQRF_RS

/-- Exact Gauss-law centrifugal metric renormalization factor `Z(R, r) = 1 + R² / r²`. -/
noncomputable def metricZ (R r : ℝ) : ℝ :=
  1 + R ^ 2 / r ^ 2

/-- Exact single-mode all-orders squeezed-vacuum overlap `2 Z^{1/4} / (1 + √Z)`. -/
noncomputable def sqOverlap (Z : ℝ) : ℝ :=
  2 * Real.sqrt (Real.sqrt Z) / (1 + Real.sqrt Z)

/-- Exact all-orders Bogoliubov squeezing ratio `tanh ζ = (√Z - 1) / (√Z + 1)`. -/
noncomputable def sqTanh (Z : ℝ) : ℝ :=
  (Real.sqrt Z - 1) / (Real.sqrt Z + 1)

/-- Isotropic-potential rank-`N_BH` reference vacuum survival probability at fixed total spread
`∑_{a=2}^D (A_⊥^a)^2 = R_BH² 1`: `p_vac(N_BH, Z) = (sqOverlap Z)^(2 * N_BH)`. -/
noncomputable def pVac (N_BH : ℕ) (Z : ℝ) : ℝ :=
  (sqOverlap Z) ^ (2 * N_BH)

/-- Exact all-orders off-diagonal string excitation probability `1 - p_vac`. -/
noncomputable def pOffExact (N_BH : ℕ) (Z : ℝ) : ℝ :=
  1 - pVac N_BH Z

/-- **Theorem 3(a.0a) — Exact Non-Commuting Coset-Kernel Kinetic Modes**:
For ANY (commuting or non-commuting) block matrix `A = (A_⊥^2, ..., A_⊥^D) ∈ M_{n × m}(ℂ)`,
every mode `v ∈ ker A` (spanning `m - rank(A) ≥ (D - 2) N_BH` complex modes) has exact kinetic
metric eigenvalue `Z = 1` (unsqueezed in the kinetic form `K`). -/
theorem coset_metric_kernel_unsqueezed {n m : ℕ}
    (A : Matrix (Fin n) (Fin m) ℂ) (r : ℝ) (v : Fin m → ℂ) (hv : A.mulVec v = 0) :
    ((1 : Matrix (Fin m) (Fin m) ℂ) + ((1 / r ^ 2 : ℝ) : ℂ) • (Aᴴ * A)).mulVec v = v := by
  rw [Matrix.add_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec, ← Matrix.mulVec_mulVec,
    hv, Matrix.mulVec_zero, smul_zero, add_zero]

/-- **Theorem 3(a.0b) — Exact Non-Commuting Block-SVD Spectrum Transfer**:
For ANY (commuting or non-commuting) `A ∈ M_{n × m}(ℂ)` and any eigenmode
`A Aᴴ u = μ u` of the summed transverse square `A Aᴴ = ∑_{a=2}^D (A_⊥^a)^2`,
the lifted mode `Aᴴ u` is an exact eigenmode of `1 + r⁻² Aᴴ A` with eigenvalue
`Z = 1 + μ / r²`. -/
theorem coset_metric_nonzero_spec_transfer {n m : ℕ}
    (A : Matrix (Fin n) (Fin m) ℂ) (r μ : ℝ) (u : Fin n → ℂ)
    (heig : (A * Aᴴ).mulVec u = (μ : ℂ) • u) :
    ((1 : Matrix (Fin m) (Fin m) ℂ) + ((1 / r ^ 2 : ℝ) : ℂ) • (Aᴴ * A)).mulVec (Aᴴ.mulVec u) =
      ((1 + μ / r ^ 2 : ℝ) : ℂ) • (Aᴴ.mulVec u) := by
  rw [Matrix.add_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec, ← Matrix.mulVec_mulVec]
  have h1 : A.mulVec (Aᴴ.mulVec u) = (μ : ℂ) • u := by
    rw [Matrix.mulVec_mulVec]; exact heig
  rw [h1, Matrix.mulVec_smul, smul_smul]
  have hcomb : Aᴴ.mulVec u + (((1 / r ^ 2 : ℝ) : ℂ) * (μ : ℂ)) • Aᴴ.mulVec u =
      ((1 : ℂ) + ((1 / r ^ 2 : ℝ) : ℂ) * (μ : ℂ)) • Aᴴ.mulVec u := by
    rw [add_smul, one_smul]
  rw [hcomb]
  congr 1
  push_cast
  ring

/-- **Theorem 3(a.1)**: `metricZ R r ≥ 1` for all real `R, r`, and `metricZ R r > 1`
whenever both `R ≠ 0` and `r ≠ 0`. -/
theorem metricZ_ge_one (R r : ℝ) : 1 ≤ metricZ R r := by
  unfold metricZ
  have h : 0 ≤ R ^ 2 / r ^ 2 := div_nonneg (sq_nonneg R) (sq_nonneg r)
  linarith

theorem metricZ_gt_one {R r : ℝ} (hR : R ≠ 0) (hr : r ≠ 0) : 1 < metricZ R r := by
  unfold metricZ
  have h : 0 < R ^ 2 / r ^ 2 := div_pos (sq_pos_of_ne_zero hR) (sq_pos_of_ne_zero hr)
  linarith

/-- **Theorem 3(a.2)**: `metricZ R r` is strictly decreasing in radial separation `r > 0`
for any nonzero black-hole spread `R ≠ 0`. -/
theorem metricZ_strictAnti_r {R r1 r2 : ℝ} (hR : R ≠ 0) (hr1 : 0 < r1) (h12 : r1 < r2) :
    metricZ R r2 < metricZ R r1 := by
  unfold metricZ
  have hr2 : 0 < r2 := lt_trans hr1 h12
  have hsq : r1 ^ 2 < r2 ^ 2 := by nlinarith
  have hdiv : R ^ 2 / r2 ^ 2 < R ^ 2 / r1 ^ 2 :=
    div_lt_div_of_pos_left (sq_pos_of_ne_zero hR) (sq_pos_of_pos hr1) hsq
  linarith

/-- **Theorem 3(b.1)**: Exact `g`-independent Bogoliubov identity `sqOverlap² + sqTanh² = 1`
(`sech² ζ + tanh² ζ = 1`) for every `Z > 0`. -/
theorem sqOverlap_sq_add_sqTanh_sq {Z : ℝ} (hZ : 0 < Z) :
    (sqOverlap Z) ^ 2 + (sqTanh Z) ^ 2 = 1 := by
  unfold sqOverlap sqTanh
  have hsZ : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZ
  have hden : 1 + Real.sqrt Z ≠ 0 := by linarith
  have hden2 : Real.sqrt Z + 1 ≠ 0 := by linarith
  have hss : (Real.sqrt (Real.sqrt Z)) ^ 2 = Real.sqrt Z := Real.sq_sqrt (le_of_lt hsZ)
  field_simp [hden, hden2]
  nlinarith [hss]

/-- **Theorem 3(b.2)**: Positivity, upper bound `sqOverlap Z ≤ 1` (exact AM-GM),
and strict horizon suppression `sqOverlap Z < 1` whenever `Z > 1`. -/
theorem sqOverlap_pos {Z : ℝ} (hZ : 0 < Z) : 0 < sqOverlap Z := by
  unfold sqOverlap
  have hsZ : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZ
  exact div_pos (mul_pos two_pos (Real.sqrt_pos.mpr hsZ)) (by linarith)

theorem sqOverlap_le_one {Z : ℝ} (_hZ : 0 ≤ Z) : sqOverlap Z ≤ 1 := by
  unfold sqOverlap
  have hsZ : 0 ≤ Real.sqrt Z := Real.sqrt_nonneg Z
  have hden : 0 < 1 + Real.sqrt Z := by linarith
  rw [div_le_one hden]
  have hss : (Real.sqrt (Real.sqrt Z)) ^ 2 = Real.sqrt Z := Real.sq_sqrt hsZ
  have hsq : 0 ≤ (Real.sqrt (Real.sqrt Z) - 1) ^ 2 := sq_nonneg _
  nlinarith

theorem sqOverlap_lt_one_of_gt_one {Z : ℝ} (hZ : 1 < Z) : sqOverlap Z < 1 := by
  unfold sqOverlap
  have hsZ : 1 < Real.sqrt Z := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt zero_le_one hZ
  have hss : 1 < Real.sqrt (Real.sqrt Z) := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt zero_le_one hsZ
  have hden : 0 < 1 + Real.sqrt Z := by linarith
  rw [div_lt_one hden]
  have hsq_eq : (Real.sqrt (Real.sqrt Z)) ^ 2 = Real.sqrt Z := Real.sq_sqrt (by linarith)
  have hpos : 0 < (Real.sqrt (Real.sqrt Z) - 1) ^ 2 := sq_pos_of_pos (by linarith)
  nlinarith

/-- **Theorem 3(b.3) — Exact `g`-Independence of Squeezed Overlap**:
For any positive string frequency `ω > 0` (regardless of Yang–Mills coupling `g`),
the overlap between bare oscillator frequency `ω` and Gauss-law-squeezed scale
`ω / √Z` equals `sqOverlap Z`, cancelling `ω(g)` identically to all orders. -/
theorem sqOverlap_frequency_cancellation {ω Z : ℝ} (hω : 0 < ω) (hZ : 0 < Z) :
    2 * Real.sqrt (ω * (ω / Real.sqrt Z)) / (ω + ω / Real.sqrt Z) = sqOverlap Z := by
  unfold sqOverlap
  have hsZ : 0 < Real.sqrt Z := Real.sqrt_pos.mpr hZ
  have hssZ : 0 < Real.sqrt (Real.sqrt Z) := Real.sqrt_pos.mpr hsZ
  have hnum : Real.sqrt (ω * (ω / Real.sqrt Z)) = ω / Real.sqrt (Real.sqrt Z) := by
    rw [show ω * (ω / Real.sqrt Z) = ω ^ 2 / Real.sqrt Z by ring]
    rw [Real.sqrt_div (sq_nonneg ω), Real.sqrt_sq (le_of_lt hω)]
  rw [hnum]
  have hsq : (Real.sqrt (Real.sqrt Z)) ^ 2 = Real.sqrt Z := Real.sq_sqrt (le_of_lt hsZ)
  have hden1 : ω + ω / Real.sqrt Z ≠ 0 := by
    have : 0 < ω / Real.sqrt Z := div_pos hω hsZ
    linarith
  have hden2 : 1 + Real.sqrt Z ≠ 0 := by linarith
  have hss_ne : Real.sqrt (Real.sqrt Z) ≠ 0 := ne_of_gt hssZ
  have hsZ_ne : Real.sqrt Z ≠ 0 := ne_of_gt hsZ
  field_simp [hden1, hden2, hss_ne, hsZ_ne]
  nlinarith [hsq]

/-- **Theorem 3(b.4)**: `sqOverlap Z` is strictly decreasing for `Z ≥ 1` (hence
`pOffExact` strictly increases as `R_BH / r` grows toward the matrix horizon). -/
theorem sqOverlap_strictAnti_ge_one {Z1 Z2 : ℝ} (h1 : 1 ≤ Z1) (h12 : Z1 < Z2) :
    sqOverlap Z2 < sqOverlap Z1 := by
  unfold sqOverlap
  have hZ1 : 0 < Z1 := by linarith
  have hZ2 : 0 < Z2 := by linarith
  have hs1 : 1 ≤ Real.sqrt Z1 := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_le_sqrt h1
  have hs12 : Real.sqrt Z1 < Real.sqrt Z2 := Real.sqrt_lt_sqrt (le_of_lt hZ1) h12
  have hu1 : 1 ≤ Real.sqrt (Real.sqrt Z1) := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_le_sqrt hs1
  have hu12 : Real.sqrt (Real.sqrt Z1) < Real.sqrt (Real.sqrt Z2) :=
    Real.sqrt_lt_sqrt (by linarith) hs12
  have hq1 : (Real.sqrt (Real.sqrt Z1)) ^ 2 = Real.sqrt Z1 := Real.sq_sqrt (by linarith)
  have hq2 : (Real.sqrt (Real.sqrt Z2)) ^ 2 = Real.sqrt Z2 := Real.sq_sqrt (by linarith)
  have hd1 : 0 < 1 + Real.sqrt Z1 := by linarith
  have hd2 : 0 < 1 + Real.sqrt Z2 := by linarith
  rw [div_lt_div_iff₀ hd2 hd1]
  -- 2 u2 (1 + u1^2) < 2 u1 (1 + u2^2) <=> 2 (u2 - u1) (1 - u1 u2) < 0, since u2 > u1 >= 1 => u1 u2 > 1
  have hprod : 1 < Real.sqrt (Real.sqrt Z1) * Real.sqrt (Real.sqrt Z2) := by nlinarith
  nlinarith [hq1, hq2, hprod]

/-- **Theorem 3(c) — Large-`N_BH` Anderson Orthogonality Catastrophe (Operational Overlap Decay)**:
For any nonzero black-hole spread (`Z > 1`), the isotropic-potential rank-`N_BH` reference vacuum
survival probability `pVac N_BH Z = (sqOverlap Z)^(2 * N_BH)` converges to `0` as `N_BH → ∞`. -/
theorem anderson_orthogonality_catastrophe {Z : ℝ} (hZ : 1 < Z) :
    Tendsto (fun N_BH : ℕ => pVac N_BH Z) atTop (nhds 0) := by
  have hpos : 0 < sqOverlap Z := sqOverlap_pos (by linarith)
  have hlt : sqOverlap Z < 1 := sqOverlap_lt_one_of_gt_one hZ
  have hbase_ge : 0 ≤ (sqOverlap Z) ^ 2 := sq_nonneg _
  have hbase_lt : (sqOverlap Z) ^ 2 < 1 := by nlinarith
  have hrew : (fun N_BH : ℕ => pVac N_BH Z) =
      (fun N_BH : ℕ => ((sqOverlap Z) ^ 2) ^ N_BH) := by
    funext N_BH
    unfold pVac
    rw [pow_mul]
  rw [hrew]
  exact tendsto_pow_atTop_nhds_zero_of_lt_one hbase_ge hbase_lt

/-- **Theorem 3(c) — Exact Soft-Cloud Scalar Harmonic Variance Compression**:
In a soft harmonic BH cloud of bare mass `m > 0`, the diagonal Gauss-law centrifugal
term `ω / d² > 0` strictly raises the effective frequency `ω_eff = √(m² + ω/d²)` and
strictly compresses the ground-state transverse variance `1 / (2 ω_eff) < 1 / (2 m)`. -/
theorem soft_cloud_centrifugal_variance_compression {m ω d : ℝ}
    (hm : 0 < m) (hω : 0 < ω) (hd : d ≠ 0) :
    1 / (2 * Real.sqrt (m ^ 2 + ω / d ^ 2)) < 1 / (2 * m) := by
  have hshift : 0 < ω / d ^ 2 := div_pos hω (sq_pos_of_ne_zero hd)
  have hfreq : m < Real.sqrt (m ^ 2 + ω / d ^ 2) := by
    calc m = Real.sqrt (m ^ 2) := (Real.sqrt_sq (le_of_lt hm)).symm
      _ < Real.sqrt (m ^ 2 + ω / d ^ 2) := Real.sqrt_lt_sqrt (sq_nonneg m) (by linarith)
  exact one_div_lt_one_div_of_lt (mul_pos two_pos hm) (by linarith)

end OSTQD_MatrixQRF_RS
