/-
Paper 8: Exhaustive Axiom Audit for `OSTQD_BFSS_HOLONOMY_QRF`
Runs `#print axioms` on EVERY single public `theorem` and `lemma` across all 5 modules.
Acceptable axioms: subsets of `{propext, Classical.choice, Quot.sound}` only.
Zero non-standard axioms and zero kernel-bypassing reductions permitted.
-/
import OSTQD_BFSS_HOLONOMY_QRF

open OSTQD_BFSS_HOLONOMY_QRF

-- Module 1: MultiProbeCPLRigidity (15 theorems + 5 lemmas = 20 declarations)
#print axioms isUnitaryMat_row_ortho
#print axioms isUnitaryMat_col_ortho
#print axioms isUnitaryMat_row_normSq
#print axioms isUnitaryMat_col_normSq
#print axioms krausGram_diag_re
#print axioms multiprobeAgreeProb_eq_gram
#print axioms multiprobe_total_prob_eq_trace
#print axioms multiprobe_defect_eq_nonconst_sum
#print axioms multiprobeAgreeProb_le_one
#print axioms k2_identical_kraus_unitary_moduli
#print axioms k2_identical_kraus_s2_orthogonal_moduli
#print axioms k2_d2_exact_gram_agreement
#print axioms k2_d2_hessian_eigenvalue_exact
#print axioms kruskal_broadcasting_rigidity_iff
#print axioms universal_kge3_diagonal_hessian_limit
#print axioms universal_kge3_diagonal_hessian_pos
#print axioms k3_d2_ghz_exact_closed_form
#print axioms g_equivariant_moduli_invariance
#print axioms microshell_unitary_refinement_invariance
#print axioms trivial_constant_povm_zero_defect

-- Module 2: NonAbelianIntertwinerNoGo (9 theorems = 9 declarations)
#print axioms schur_local_intertwiner_commutes
#print axioms schur_local_povm_invariance
#print axioms schur_partial_trace_intertwiner_invariance
#print axioms schur_locc_separable_invariance
#print axioms su3_gellmann_complex_3x3_certified
#print axioms su3_intertwiner_norms_orthogonality_parities
#print axioms su3_f_d_gauss_singlet
#print axioms su3_bilocal_operators_512d_identities
#print axioms su3_bilocal_2x2_matrix_identities

-- Module 3: HolonomyPolyakov2PIAndValley (20 theorems = 20 declarations)
#print axioms gwwFbar_ph_symmetry
#print axioms gwwFbar_deriv_ne_zero
#print axioms gwwFbar_neg_inv_beta_deriv
#print axioms gwwFbar_zero_jump_discontinuity
#print axioms confined_intraband_vanishes
#print axioms holonomy_kms_relation
#print axioms gww_ungapped_singlet_positivity
#print axioms gww_unaligned_strict_negativity
#print axioms gww_finite_omega_difference_quotient_nonneg
#print axioms jacobi_residue_nonneg_and_sum_one
#print axioms jacobi_resolvent_spectral_decomp
#print axioms jacobi_schur_complement_step
#print axioms traceless_triangle_inequality_bound
#print axioms simon_valley_bo_dichotomy
#print axioms simon_valley_bo_strict_pos_ge3
#print axioms simon_valley_n2_unbounded_negative
#print axioms bo_valley_d9_pure_bosonic_lower_bound
#print axioms sixteen_fermion_without_W_unbounded_vs_bps
#print axioms typeII1_clock_trace_integral
#print axioms typeII1_discrete_clock_tsum

-- Module 4: Spin9CliffordBetheSalpeter (6 theorems + 3 lemmas = 9 declarations)
#print axioms clifford_mul_prod_of_not_mem
#print axioms clifford_conj_of_not_mem
#print axioms clifford_conj_of_mem
#print axioms clifford_pform_ladder_eigenvalue
#print axioms spin9_odd_dim_pform_eigenvalue_ne_zero
#print axioms spin9_abstract_d8_to_d9_ladder_shifts
#print axioms spin9_concrete_16x16_realization
#print axioms partial_X9_ward_damping_decomposition
#print axioms spin9_interband_exciton_deepening_split

-- Module 5: IKKTObstructionAndCollapseExclusion (8 theorems = 8 declarations)
#print axioms determinantal_halfline_os_obstruction
#print axioms n2_myers_pointwise_norm_sq_product
#print axioms n2_myers_polar_ikkt_block_covariance
#print axioms zeroD_single_contour_commutativity_obstruction
#print axioms fine_pointwise_and_measure_bounds
#print axioms covariant_A0_riesz_singularity_scaling
#print axioms unitary_channel_extremality
#print axioms milburn_cluster_decomposition_violation
