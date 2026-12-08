/-
Exhaustive Axiom Audit for `OSTQD_BGIND_IKKT_COSMO`
Runs `#print axioms` on every public declaration across all 5 modules.
Acceptable axioms: subsets of `{propext, Classical.choice, Quot.sound}` only.
-/
import OSTQD_BGIND_IKKT_COSMO

open OSTQD_BGIND_IKKT_COSMO

-- Module 1: IKKTScaleAnomalyAndSKObstruction (8 theorems + 3 defs)
#print axioms lorentzianActionExpectation
#print axioms skVirialWeight
#print axioms grassmannProd
#print axioms boost_fp_scaling_cancellation
#print axioms n2_boost_gauge_homogeneity
#print axioms single_contour_ward_identity_solves_anomaly
#print axioms single_contour_scale_anomaly_pos
#print axioms doubled_sk_virial_weight_lower_bound
#print axioms berezin_top_form_dichotomy
#print axioms knt_diagonal_commutator_dropout
#print axioms single_contour_symmetric_response

-- Module 2: MultiOverlapIntertwinerAndConnesComb (7 theorems + 4 defs)
#print axioms spectralMatPow
#print axioms spectralMatLog
#print axioms modularFlow
#print axioms connesCocycle
#print axioms gauss_singlet_pairwise_casimir_collapse
#print axioms gauss_singlet_pairwise_casimir_blind_to_intertwiner
#print axioms connes_cocycle_one_cocycle_identity
#print axioms connes_cocycle_homomorphism_iff_commute
#print axioms sk2_stationarity_commute_log_iff
#print axioms hermitian_trace_norm_duality
#print axioms sk2_two_step_comb_4sqrt2_rate_exact

-- Module 3: SixMatrixInternalSpaceHierarchy (8 theorems + 2 defs)
#print axioms so5PairFlip
#print axioms su3HolomorphicThreeForm
#print axioms tenD_six_matrix_embedding_obstruction
#print axioms so5PairFlip_mem_SO5
#print axioms so5_invariant_three_tensor_vanishes
#print axioms su3_holomorphic_three_form_properties
#print axioms su3_holomorphic_cubic_phase_invariance
#print axioms quadratic_uv_cancellation_fixes_muf_star
#print axioms goldstone_orbit_exact_flatness
#print axioms curved_valley_muR_invariance_algebraic_core

-- Module 4: CosmologicalClockSumRuleAndMirage (11 theorems + 1 def)
#print axioms rhoConstTransientEps
#print axioms weyl_invariance_GN_over_a_sq_and_sum_rule
#print axioms k_minus_1_sum_rule_exact_deriv
#print axioms const_eps_observational_nogo
#print axioms k_minus_1_const_eps_branches_exact
#print axioms rho_const_transient_ode_and_collapse
#print axioms exact_coth_turnaround_and_late_time_comparison
#print axioms k_zero_ermakov_duffing_conservation_and_bounds
#print axioms k_zero_sum_rule_and_branch_dichotomy
#print axioms hierarchy_inversion_exponents_exact
#print axioms mirage_first_peak_integral_exact
#print axioms yukawa_vs_ikkt_mirage_quadratic_coeff

-- Module 5: ThermalCosmoScalingAndBootstrapDuality (7 theorems + 1 def)
#print axioms polyakovMoment
#print axioms thermal_cosmo_scaling_and_planck_separation
#print axioms orientifold_z2_polyakov_moment_parity
#print axioms massless_bootstrap_level3_lower_bounds
#print axioms finite_dim_sdp_weak_duality
#print axioms sylvester_2x2_posdef
#print axioms sylvester_3x3_posdef
#print axioms supercritical_sixvar_unbounded_family_posdef
