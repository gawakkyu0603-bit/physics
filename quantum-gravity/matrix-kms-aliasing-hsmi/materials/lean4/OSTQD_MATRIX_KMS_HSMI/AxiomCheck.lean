/-
Exhaustive Foundation Audit for `OSTQD_MATRIX_KMS_HSMI`
Runs `#print axioms` on every public declaration across all 5 modules.
Acceptable foundations: subsets of `{propext, Classical.choice, Quot.sound}` only.
-/
import OSTQD_MATRIX_KMS_HSMI

open OSTQD_MATRIX_KMS_HSMI

-- Module 1: Module1_HSMIAccardiCecchini (7 defs + 9 theorems)
#print axioms kmsSymWeight
#print axioms kmsAntiWeight
#print axioms weightedInner
#print axioms gramInner
#print axioms acMap
#print axioms acMultDefect
#print axioms fixedPointDefect
#print axioms kms_weight_fdr_and_hyperbolic_identities
#print axioms kms_real_subspace_isometry_and_symplectic
#print axioms kms_one_particle_frequency_tomita_takesaki
#print axioms gram_one_particle_tomita_takesaki_core
#print axioms minus_hsmi_sign_and_borchers_structure
#print axioms modified_accardi_cecchini_cyclic_vanishing_and_noncyclic_contrast
#print axioms fixed_point_defect_criterion_and_takesaki_witness
#print axioms nested_two_observer_generator_compatibility
#print axioms outer_function_normalized_phase_at_i

-- Module 2: Module2_PincerAliasing (4 defs + 7 theorems)
#print axioms evenMoment
#print axioms predErrorSq
#print axioms aliasingHorizonK2
#print axioms hankelMatrix
#print axioms k1_l1_universal_collapse
#print axioms k2_l2_conjugate_aliasing_universal_collapse
#print axioms k2_l1_exact_horizon_positive_below
#print axioms k2_l1_revival_taxonomy_complete
#print axioms k2_l1_odd_lattice_boundary_inf_zero_no_finite_attainment
#print axioms unaliased_hankel_rank_saturation
#print axioms general_K_small_tau_sharpness_lower_bound

-- Module 3: Module3_BMFAAndPerturbative (7 defs + 4 theorems)
#print axioms adOp
#print axioms adIter
#print axioms oddDoubleFact
#print axioms IsBoundedWordSum
#print axioms IsWordCountSum
#print axioms SupportIn
#print axioms tripleConvAt
#print axioms quantum_adH_word_length_and_term_count_recursion
#print axioms bmfa_double_factorial_moment_upper_bound
#print axioms zero_plus_one_d_L_loop_support_bound
#print axioms sunset_2pi_uv_pole_coefficient_identity

-- Module 4: Module4_DivFreeGRAndSOS (9 defs + 10 theorems)
#print axioms divFreeKernel
#print axioms rightGaussRadau
#print axioms thermalCoordWeight
#print axioms thermalMomWeight
#print axioms monoVec
#print axioms polyQuadForm
#print axioms markovLukacsEven
#print axioms markovLukacsOdd
#print axioms stieltjesTail
#print axioms division_free_kernel_scalar_and_schur
#print axioms division_free_block_matrix_schur_positivity
#print axioms right_gauss_radau_outer_relaxation_soundness
#print axioms right_gauss_radau_low_order_instances
#print axioms bfss_16f_level1_exact_closed_form
#print axioms bfss_16f_level1_all_order_resolvent_bound
#print axioms sech_sqrt_strict_convex_and_bfss_midpoint_bound
#print axioms bfss_mass_deformed_relaxation_mu4_upper_bound
#print axioms bfss_two_atom_sum_rule_inf_p2
#print axioms tanh_eliminated_continuous_sos_weak_duality

-- Module 5: Module5_GaugeAndParastatistics (4 defs + 10 theorems)
#print axioms freeOscThermalX2
#print axioms howeSpCasimir
#print axioms radialCentrifugal
#print axioms gramDet2
#print axioms free_1mqm_open_index_kms_mismatch
#print axioms finite_T_supercharge_comm_vs_anticomm
#print axioms howe_sp2d_casimir_dichotomy
#print axioms weyl_limit_point_collinear_codimension
#print axioms d2_n2_algebraic_shift_exclusion_vs_d1_neumann
#print axioms d2_n2_gl2_howe_exclusion_and_du_counterexample
#print axioms d1_partition_sector_multiplicity
#print axioms clifford_trace_zero_and_bfss_gauss_cancellation
#print axioms ambient_3d_heisenberg_uncertainty_excludes_neumann
#print axioms free_neumann_high_temp_exceeds_3d_heisenberg
