import OSTQD_SUSY_RCPL

/-!
# OSTQD_SUSY_RCPL.AxiomCheck

Exhaustive `#print axioms` verification for EVERY public theorem and lemma across all 7 modules
of `OSTQD_SUSY_RCPL` (131 primary public theorems + 17 ring-homomorphism helper lemmas in
`ZSqrt2` and `GaussZ` = 148 public declarations total; 0 unaudited public theorems/lemmas).
Every declaration MUST depend ONLY on the standard Lean 4 axioms
`[propext, Classical.choice, Quot.sound]` (zero `sorryAx`, `Lean.ofReduceBool`,
`Lean.trustCompiler`, or custom axioms).
-/

open OSTQD_SUSY_RCPL

-- 1. WardEOMIdentity.lean
#print axioms OSTQD_SUSY_RCPL.rectFrobSq_nonneg
#print axioms OSTQD_SUSY_RCPL.trace_conjTranspose_mul_re_eq_rectFrobSq
#print axioms OSTQD_SUSY_RCPL.gaussKineticMetric_isHermitian
#print axioms OSTQD_SUSY_RCPL.gaussKineticMetric_quad_ge_normSq
#print axioms OSTQD_SUSY_RCPL.ward_eom_KV_identity
#print axioms OSTQD_SUSY_RCPL.ward_eom_commutator_KV
#print axioms OSTQD_SUSY_RCPL.ward_eom_onshell_bps_restoration
#print axioms OSTQD_SUSY_RCPL.commuting_KV_not_sufficient_for_BFG
#print axioms OSTQD_SUSY_RCPL.ym_eom_trace_eq_commutator_frobSq
#print axioms OSTQD_SUSY_RCPL.ym_eom_trace_nonneg
#print axioms OSTQD_SUSY_RCPL.transverse_fermion_gap_sq_identity
#print axioms OSTQD_SUSY_RCPL.transverse_fermion_gap_lower_bound
#print axioms OSTQD_SUSY_RCPL.transverse_fermion_no_zero_mode
#print axioms OSTQD_SUSY_RCPL.bmn_so3_axis_fermion_zero_mode_crossing
#print axioms OSTQD_SUSY_RCPL.sylvester_negative_direction_iff

-- 2. FermionicDiracTilt.lean
#print axioms OSTQD_SUSY_RCPL.bpsZ_ge_one
#print axioms OSTQD_SUSY_RCPL.bpsZ_gt_one
#print axioms OSTQD_SUSY_RCPL.dirac_cosine_g_independent
#print axioms OSTQD_SUSY_RCPL.diracModeOverlap_pos
#print axioms OSTQD_SUSY_RCPL.diracModeOverlap_lt_one
#print axioms OSTQD_SUSY_RCPL.diracModeOverlap_gt_half
#print axioms OSTQD_SUSY_RCPL.diracModeOverlap_strictMono_r
#print axioms OSTQD_SUSY_RCPL.fermionic_multimode_orthogonality
#print axioms OSTQD_SUSY_RCPL.traceless_two_color_soD_irreducible
#print axioms OSTQD_SUSY_RCPL.traceless_two_color_soD_strict_penalty
#print axioms OSTQD_SUSY_RCPL.traceless_two_color_general_soD_bound
#print axioms OSTQD_SUSY_RCPL.centered_multicolor_soD_irreducible
#print axioms OSTQD_SUSY_RCPL.complex_boson_crossover_exact
#print axioms OSTQD_SUSY_RCPL.fermionic_dominates_bosonic_iff
#print axioms OSTQD_SUSY_RCPL.fermionic_dominates_bosonic_up_to_crossover
#print axioms OSTQD_SUSY_RCPL.exists_unique_real_crossover_root
#print axioms OSTQD_SUSY_RCPL.fermionic_dominates_bosonic_root_iff
#print axioms OSTQD_SUSY_RCPL.fermionic_dominates_bosonic_exterior
#print axioms OSTQD_SUSY_RCPL.thooft_coupling_ratio_fermion_vs_boson

-- 3. SpectralTraceNorm.lean
#print axioms OSTQD_SUSY_RCPL.frobSq_nonneg
#print axioms OSTQD_SUSY_RCPL.trace_conjTranspose_mul_re_eq_frobSq
#print axioms OSTQD_SUSY_RCPL.trace_mul_conjTranspose_re_eq_frobSq
#print axioms OSTQD_SUSY_RCPL.frobSq_conjTranspose
#print axioms OSTQD_SUSY_RCPL.frobSq_unitary_mul
#print axioms OSTQD_SUSY_RCPL.isLeftContraction_of_unitary
#print axioms OSTQD_SUSY_RCPL.hs_cauchy_schwarz
#print axioms OSTQD_SUSY_RCPL.frobSq_projector_pythagoras
#print axioms OSTQD_SUSY_RCPL.matPSD_add
#print axioms OSTQD_SUSY_RCPL.matPSD_smul
#print axioms OSTQD_SUSY_RCPL.matLE_iff_quad
#print axioms OSTQD_SUSY_RCPL.matLE_trans
#print axioms OSTQD_SUSY_RCPL.matPSD_conj_diagonal
#print axioms OSTQD_SUSY_RCPL.eigU_mul_conjTranspose
#print axioms OSTQD_SUSY_RCPL.eigU_conjTranspose_mul
#print axioms OSTQD_SUSY_RCPL.spectral_decomp
#print axioms OSTQD_SUSY_RCPL.matLE_conj_diagonal
#print axioms OSTQD_SUSY_RCPL.eigenvalues_nonneg_of_matPSD
#print axioms OSTQD_SUSY_RCPL.eigenvalues_le_one_of_matLE_one
#print axioms OSTQD_SUSY_RCPL.spectralIndicator_isHermitian
#print axioms OSTQD_SUSY_RCPL.spectralIndicator_idempotent
#print axioms OSTQD_SUSY_RCPL.spectralIndicator_le_effect
#print axioms OSTQD_SUSY_RCPL.one_sub_spectralIndicator_le
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_nonneg
#print axioms OSTQD_SUSY_RCPL.hermSign_unitary
#print axioms OSTQD_SUSY_RCPL.hermSign_isLeftContraction
#print axioms OSTQD_SUSY_RCPL.norm_trace_hermSign_mul
#print axioms OSTQD_SUSY_RCPL.dual_contraction_le_hermTraceNorm
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_le_of_contraction_bound
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_add_le
#print axioms OSTQD_SUSY_RCPL.multi_kraus_gentle_measurement_traceNorm

-- 4. ForwardRelativeCPL.lean
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_congr
#print axioms OSTQD_SUSY_RCPL.branchEffect_isHermitian
#print axioms OSTQD_SUSY_RCPL.branchEffect_matPSD
#print axioms OSTQD_SUSY_RCPL.trace_cpApply_eq_trace_cpDual
#print axioms OSTQD_SUSY_RCPL.cpApply_trace_re_eq_sum_frobSq
#print axioms OSTQD_SUSY_RCPL.cpApply_psd_mul_re_eq_sum_frobSq
#print axioms OSTQD_SUSY_RCPL.trace_mul_psd_le_of_matLE
#print axioms OSTQD_SUSY_RCPL.cpDual_mono
#print axioms OSTQD_SUSY_RCPL.one_sub_proj_isHermitian
#print axioms OSTQD_SUSY_RCPL.one_sub_proj_idempotent
#print axioms OSTQD_SUSY_RCPL.forward_relative_cpl_proj_localization
#print axioms OSTQD_SUSY_RCPL.forward_relative_cpl_uniform_localization
#print axioms OSTQD_SUSY_RCPL.forward_rcpl_trace_ge_one_sub
#print axioms OSTQD_SUSY_RCPL.forward_rcpl_dimension_lower_bound
#print axioms OSTQD_SUSY_RCPL.rank1_replacer_weight_independent_floor
#print axioms OSTQD_SUSY_RCPL.c3_cross_branch_flooding_nogo

-- 5. BidirectionalRigidity.lean
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_eq_trace_re_of_matPSD
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_smul
#print axioms OSTQD_SUSY_RCPL.hermTraceNorm_neg
#print axioms OSTQD_SUSY_RCPL.normalized_state_traceNorm_diff_le
#print axioms OSTQD_SUSY_RCPL.bidirectional_proj_rigidity_of_leakage
#print axioms OSTQD_SUSY_RCPL.bidirectional_relative_cpl_uniform_rigidity
#print axioms OSTQD_SUSY_RCPL.floor_protected_normalized_rigidity
#print axioms OSTQD_SUSY_RCPL.exists_ne_of_two_le
#print axioms OSTQD_SUSY_RCPL.one_sub_branchEffect_eq_sum_erase
#print axioms OSTQD_SUSY_RCPL.branchEffect_le_one_of_sum
#print axioms OSTQD_SUSY_RCPL.isHermitian_conj_herm
#print axioms OSTQD_SUSY_RCPL.matPSD_conj_herm
#print axioms OSTQD_SUSY_RCPL.matLE_smul_one_of_eig_le
#print axioms OSTQD_SUSY_RCPL.quad_eq_conj_of_fix
#print axioms OSTQD_SUSY_RCPL.quad_le_trace_re_of_matPSD
#print axioms OSTQD_SUSY_RCPL.universal_full_rank_effect_obstruction
#print axioms OSTQD_SUSY_RCPL.retrodiction_floor_antitone
#print axioms OSTQD_SUSY_RCPL.kernel_invariant_branch_trace_lb
#print axioms OSTQD_SUSY_RCPL.universal_d_eq_M_bidirectional_collapse
#print axioms OSTQD_SUSY_RCPL.c2_collapse_corollary
#print axioms OSTQD_SUSY_RCPL.c3_bidirectional_two_sqrt_two_saturation
#print axioms OSTQD_SUSY_RCPL.norm_subunit_effect_obstruction
#print axioms OSTQD_SUSY_RCPL.exact_d_le_M_additive_collapse

-- 6. ProcessTensorComb.lean
#print axioms OSTQD_SUSY_RCPL.U_dep_unitary_left
#print axioms OSTQD_SUSY_RCPL.U_dep_unitary_right
#print axioms OSTQD_SUSY_RCPL.U_dep_kraus_eq_stinespring
#print axioms OSTQD_SUSY_RCPL.U_dep_first_step_effects
#print axioms OSTQD_SUSY_RCPL.U_dep_marginal_is_completely_depolarizing
#print axioms OSTQD_SUSY_RCPL.U_dep_fresh_cross_branch
#print axioms OSTQD_SUSY_RCPL.U_dep_retained_comb_zero_contradiction
#print axioms OSTQD_SUSY_RCPL.U_backflow_unitary
#print axioms OSTQD_SUSY_RCPL.U_backflow_fresh_zero_comb_one
#print axioms OSTQD_SUSY_RCPL.U_backflow_fresh_zero_contradiction
#print axioms OSTQD_SUSY_RCPL.markov_conditioned_comb_recovery_forward_and_backward
#print axioms OSTQD_SUSY_RCPL.bath_reset_interpolation_exact_saturation
#print axioms OSTQD_SUSY_RCPL.memory_conditioned_comb_full_rank_obstruction

-- 7. IntrinsicCliffordGauss.lean
#print axioms OSTQD_SUSY_RCPL.jwM_isHermitian
#print axioms OSTQD_SUSY_RCPL.jwM_clifford_car
#print axioms OSTQD_SUSY_RCPL.jwTheta_majorana_car
#print axioms OSTQD_SUSY_RCPL.jwGamma5_eq_product
#print axioms OSTQD_SUSY_RCPL.jwGamma5_properties
#print axioms OSTQD_SUSY_RCPL.even_clifford_subalgebra_noncommutative
#print axioms OSTQD_SUSY_RCPL.riesz_probe_majorana_gauge_invariant
#print axioms OSTQD_SUSY_RCPL.dirac_sea_real_symmetry_vanishing
#print axioms OSTQD_SUSY_RCPL.excited_string_symmetry_breaking_nonzero
#print axioms OSTQD_SUSY_RCPL.probe_bilinear_commutes_with_gamma5
#print axioms OSTQD_SUSY_RCPL.jwOp_composite_car
#print axioms OSTQD_SUSY_RCPL.opCrossBilinear_properties
#print axioms OSTQD_SUSY_RCPL.opCrossBilinear_contraction_eq_zero_iff
#print axioms OSTQD_SUSY_RCPL.opCrossBilinear_even_sector_witness

-- 8. Ring-homomorphism helpers (ZSqrt2: 8; GaussZ: 9)
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toC_zero
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toC_one
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toC_add
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toC_mul
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toC_star
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.foldl_add_toC
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toCMat_mul
#print axioms OSTQD_SUSY_RCPL.ZSqrt2.toCMat_adj
#print axioms OSTQD_SUSY_RCPL.GaussZ.toC_zero
#print axioms OSTQD_SUSY_RCPL.GaussZ.toC_one
#print axioms OSTQD_SUSY_RCPL.GaussZ.toC_add
#print axioms OSTQD_SUSY_RCPL.GaussZ.toC_neg
#print axioms OSTQD_SUSY_RCPL.GaussZ.toC_mul
#print axioms OSTQD_SUSY_RCPL.GaussZ.toC_gconj
#print axioms OSTQD_SUSY_RCPL.GaussZ.toCMat_mul
#print axioms OSTQD_SUSY_RCPL.GaussZ.toCMat_add
#print axioms OSTQD_SUSY_RCPL.GaussZ.toCMat_adj
