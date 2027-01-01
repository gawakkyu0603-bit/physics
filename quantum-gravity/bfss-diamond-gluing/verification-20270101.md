# OSTQD 14 · How to check the results

[Paper on aiXiv](https://aixiv.science/abs/aixiv.261226.000003) · [AI Track](https://www.alphaxiv.org/abs/2612.ostqd-14-bfss-multi-overlap-gluing) · [Declaration map](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/FORMAL_TO_CLAIM_MAP.md) · [Verification protocol](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/VERIFICATION.md)

The index follows the statement numbers in the paper. Each entry identifies the inputs that still need justification, the part checked in Lean, the related Python tests and the remaining argument. The links point to the source snapshot cited by the paper. Each Lean name begins with `OSTQD_P14.` followed by the module shown in the link. Numbers are rows of the original declaration map. The Python names are literal keys in the `checks` objects. A script can test an example or a counterexample related to several statements.

**What the checks establish.** Lean verifies the exact propositions in the linked declarations under their formal hypotheses. Definitions only specify objects. Python checks particular calculations against their stated criteria. Treat every full theorem below as requiring the written argument unless a row explicitly identifies an exact subclaim. The suite contains 109 Lean theorems, 43 definitions or types, and 76 Python checks. None of these counts certifies a continuum construction or a physical conjecture.

**Equation (1).** The two nonnegative terms test different failures. Agreement around an overlap loop need not recover the encoded state. A high recovery fidelity alone need not make the overlap maps consistent. Their sum is a proposed diagnostic. Applying it to the microscopic model would require nine-matrix 16F gauge-singlet overlap algebras with a cycle, an internal tensor factorization, and estimates uniform in the proposed limit. Theorem 2 describes a finite template. P-4 remains open.

## 2 · Scattering, gluing and recovery

### Theorem 1 · Finite scattering

The two Lean witnesses test a pointwise delay decrease and a positive metric without dissipativity. Python also checks Schur elimination, Gram positivity and finite examples.

**Written argument and limits.** Minimality, dissipativity and energy independence must be checked in the realization at hand. The resolvent and winding arguments use the hypotheses in §2.1.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 12 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L811) | `feshbach_closed_channel_pointwise_delay_decrease_counterexample` |
| [Lean 14 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L935) | `non_dissipative_posdef_metric_unitary_s_matrix_counterexample` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L206) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `feshbach_livsic_schur_invariance_and_ward_nc` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L435) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `feshbach_pointwise_delay_decrease_and_finite_window_bk_truncation` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L284) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `ktheory_index0_rank1_gluing_vs_chiral_defect` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L245) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `nondissipative_pd_metric_unitary_smatrix_counterexample` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L159) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `static_livsic_cayley_noncommuting_unitary_and_gram` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L469) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `unlabeled_radial_shell_su4_gauge_invariance_vs_labeled_nc` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L361) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `wigner_smith_psd_loewner_and_chebyshev_birman_krein` |

### Theorem 2 · Finite overlaps

The formal core includes products, projection defects, loop identities and reduced recovery bounds. The finite examples separate noncommutativity, leakage and recovery.

**Written argument and limits.** The channel reduction and the identification of the relevant observable algebras are separate steps. No singlet continuum overlap system is constructed here.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 1 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L29) | `opListProd` |
| [Lean 2 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L148) | `general_k_rational_window_cyclic_holonomy_bound` |
| [Lean 3 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L315) | `general_k_qrf_cocycle_loop_and_coboundary_invariance` |
| [Lean 4 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L255) | `windowedChain` |
| [Lean 5 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L264) | `general_k_telescoping_projection_defect_identity` |
| [Lean 6 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L392) | `general_k_hodge_betti_and_circulating_loop_separation` |
| [Lean 7 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L509) | `quantum_singleton_entropic_firewall_gap` |
| [Lean 8 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L520) | `connes_stormer_open_interval_typeIII1_closure` |
| [Lean 9 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L338) | `quantitative_approximate_lift_commutator_lower_bound` |
| [Lean 15 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L1189) | `unrotated_petz_hermitian_kraus_d2_diamond_equality_and_window_loss` |
| [Lean 16 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L1234) | `petz_all_d_sharpness_two_branch_diagonal_ratio` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L761) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `general_k_hodge_betti_and_orthogonal_exterior_nogo` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L491) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `general_k_rational_window_3layer_contrast_and_ks` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L637) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `k3_zero_commutator_nonzero_projection_defect_regressions` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L885) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `real_4susy_infalling_qubit_petz_oaqec_and_singleton_firewall` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L654) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `real_4susy_k_ge_3_qrf_cocycle_telescoping_and_grav_holonomy` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L1103) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `unified_k3_eq1_benchmark_and_operational_caveats` |

### Theorem 3 · Conditional bridge

The checks isolate mixing, the XOR obstruction, leakage and logical independence of the proposed hypotheses.

**Written argument and limits.** The algebraic type, modular hypotheses, choice of state and physical realization must be supplied for each application. The scalar predicates do not guarantee those inputs.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 10 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L579) | `modular_mixing_implies_trivial_centralizer` |
| [Lean 11 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L661) | `typeI_inf_pseudocontinuous_spectrum_non_typeIII1_counterexample` |
| [Lean 13 · DiamondGluingAndQRF](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/DiamondGluingAndQRF.lean#L844) | `mixed_state_xor_recovery_counterexample_vs_pure_cmi_identity` |
| [Lean 137 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1310) | `unifiedDeltaObs` |
| [Lean 138 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1315) | `AxiomB1SpatialGluingHyp` |
| [Lean 139 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1323) | `AxiomB2PetzRecoveryInputHyp` |
| [Lean 140 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1340) | `continuum_gluing_axiom_b1_b2_independence_and_closure` |
| [Python 01](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_01_bgind_feshbach_ws_ktheory.py#L586) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_01_bgind_feshbach_ws_ktheory.json) | `axb_typeI_center_obstruction_and_scalar_dual_weight_scaling` |
| [Python 02](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_02_k_ge_3_diamond_gluing_oaqec.py#L1257) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_02_k_ge_3_diamond_gluing_oaqec.json) | `kms_cumulant_free_eth_and_direct_integral_bundle` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L455) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `general_encoding_discard_ce_and_stinespring_leakage_sandwich` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L320) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `gluing_continuum_modular_mixing_typeI_nc_and_hyp_independence` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L305) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `mixed_state_xor_recovery_counterexample_and_pure_cmi_separation` |

## 3 · Equilibrium bounds and regulators

### Theorem 4 · Ensembles and KMS constraints

The core checks the tail exponent, Catalan sums, hyperbolic inequalities and reduced thermodynamic bounds. Examples probe order of limits and failure of faithfulness.

**Written argument and limits.** Distinguish the classical integral, quantum bosonic trace and supersymmetric trace. Compactness with a regulator and the operator inequalities require the measure and domain arguments in §3.1.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 17 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L31) | `austing_wheater_d9_finiteN_carleman_nogo_and_largeN_growth` |
| [Lean 18 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L43) | `catalan_recurrence_partial_sum_and_moment_ceiling` |
| [Lean 19 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L189) | `hyperbolic_coth_gt_one_and_inv` |
| [Lean 20 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L308) | `peierls_bogoliubov_gap_xi_strictly_gt_one` |
| [Python 03](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_03_kms_carleman_duhamel_pb.py#L338) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_03_kms_carleman_duhamel_pb.json) | `bogoliubov_duhamel_twosided_sandwich_and_lowT_gap` |
| [Python 03](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_03_kms_carleman_duhamel_pb.py#L270) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_03_kms_carleman_duhamel_pb.json) | `carleman_aw_nogo_largeN_recovery_and_stieltjes_nc` |
| [Python 03](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_03_kms_carleman_duhamel_pb.py#L292) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_03_kms_carleman_duhamel_pb.json) | `double_scaling_kms_window_vs_wrong_order_nc` |
| [Python 03](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_03_kms_carleman_duhamel_pb.py#L380) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_03_kms_carleman_duhamel_pb.json) | `m2_plus_m2_nonfaithful_falk_bruch_counterexample` |
| [Python 03](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_03_kms_carleman_duhamel_pb.py#L518) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_03_kms_carleman_duhamel_pb.json) | `majorana_fierz_15to5_comm4f_nogo_catalan_and_xipb` |
| [Python 03](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_03_kms_carleman_duhamel_pb.py#L541) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_03_kms_carleman_duhamel_pb.json) | `su3_su4_exact_bigint_singlets_and_delta_f_concave` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L2775) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `bare_omega0_kms_sdp_equals_peierls_bogoliubov_duality` |
| [Python 08](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_08_thermal_hmc_phase_cumulant.py#L1373) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_08_thermal_hmc_phase_cumulant.json) | `bare_d9_ym_pure_measure_virial_su2_exact_and_duhamel_vs_static` |
| [Python 08](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_08_thermal_hmc_phase_cumulant.py#L1406) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_08_thermal_hmc_phase_cumulant.json) | `nc_finiteN_bare_16f_flat_valley_divergence_and_float64_cancel` |

### Theorem 5 · Chiral bound and convex relaxation

Part (a) uses scalar and matrix positivity after the chiral reduction. Row 23 concerns the separate conditional bound in (b).

**Written argument and limits.** The derivation of the representation constant, admissible moment constraints and interpretation of dual certificates require §3.2 and Appendix C.4. Applying (b) needs its equation of state and ensemble assumptions.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 21 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L352) | `chiral_240_yukawa_ceiling_mixed_state_convexity` |
| [Lean 22 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L412) | `susy_cs_lmi_mixed_state_convexity` |
| [Lean 23 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L441) | `sharpened_four_thirds_yukawa_floor_and_0f_exclusion` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L2668) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `chiral_240_kms_sdp_tightening_and_dual_cert` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L2824) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `imsy_50digit_43_yukawa_floor_and_0f_farkas_infeasibility` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L3582) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `table2_table3_gr14_72digit_interval_cert_and_kostant_240_audit` |

### Proposition 1 · Fermion projection and singlets

Lean checks the scalar projection, inequalities, multiplier signs and finite obstructions. Python evaluates the reduced branches.

**Written argument and limits.** Deriving the cone and deciding whether its moments come from a physical singlet state are separate problems. A relaxation bound alone gives no such realization.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 25 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L604) | `fermion_kms_cone_tanh_scalar_projection_equiv` |
| [Lean 26 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L753) | `gauged_singlet_free_energy_ge_ungauged` |
| [Lean 27 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L805) | `singlet_dilation_cone_homogeneity_obstruction` |
| [Lean 30 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L1142) | `high_omega_two_constraint_kkt_analytic_branch` |
| [Lean 34 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L2116) | `singlet_t0_kkt_multipliers_nonneg_and_omega_crit_exact` |
| [Lean 35 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L2199) | `d9_16f_singlet_five_moment_cancellation_and_k_separation` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L2752) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `fermion_kms_scalar_tanh_projection_and_singularity_elimination` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L3524) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `gauged_singlet_t0_bound_dilation_obstruction_supercharge_and_dim34` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L3582) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `table2_table3_gr14_72digit_interval_cert_and_kostant_240_audit` |

### Proposition 2 · First-law relation

The algebra fixes the relation between coefficients at the stated orders and tests an inconsistent power.

**Written argument and limits.** The expansion and its exponents are inputs. The first law alone supplies no microscopic derivation of those inputs.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 24 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L463) | `p2_nlo_alpha3_r4_first_law_thermodynamic_lock` |
| [Python 04](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_04_full9mat_kms_sdp_imsy.py#L2861) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_04_full9mat_kms_sdp_imsy.json) | `p2_nlo_first_law_lock_and_naive_t18over5_nc` |

### Theorem 6 · Cutoff and wall

Scalar Duhamel estimates, tail powers, ball bounds and partition counting have formal counterparts.

**Written argument and limits.** The operator reduction and spherical integration are analytic. Fixed-rank tail estimates need separate uniformity for a large-rank limit. Partition suppression assumes the binding barrier in §3.3 and Appendix C.10.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 28 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L1027) | `metastable_ball_duhamel_kms_wightman_lipschitz_bound` |
| [Lean 29 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L1064) | `metastable_ball_allN_tail_exponent_and_coscaled_window` |
| [Lean 31 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L1290) | `classical_ym_quartic_inside_ball_collapse_a1` |
| [Lean 33 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L1960) | `labeled_set_partition_bell_bound_and_spherical_ball_collapse` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L624) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `ball_metastable_coscaled_duhamel_kms_and_unsym_nc` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L1205) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `gluing_ball_evap_algebraic_exponent_and_window_consistency` |

## 4 · Spectrum, representations and moments

### Theorem 7 · Generic group and orbit geometry

Lean checks group-order comparisons, parity conditions, Schur arithmetic, root conditions, codimension and scale inequalities. Python supplies finite-field witnesses and finite-rank tests.

**Written argument and limits.** The passage to generic monodromy, irreducibility, induction, and essential self-adjointness on the excised space require §4.1 and Appendix C.6. Testing finitely many ranks alone leaves that passage open.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 37 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L28) | `galois_levi_super_half_degree_iff_ge_four` |
| [Lean 38 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L54) | `galois_goursat_complement_order_domination` |
| [Lean 39 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L87) | `galois_dual_parity_nonsquare_criterion` |
| [Lean 40 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L112) | `singular_gauge_orbit_esa_codimension_ge_16` |
| [Lean 41 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L128) | `twoscale_bps_tube_mourre_penalty_and_outside_barrier` |
| [Lean 46 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L267) | `galois_schur_8_and_16_squares_distinct_pos` |
| [Lean 47 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L292) | `galois_schur_nm1_vs_n_scaling_and_resonant_shift` |
| [Lean 48 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L328) | `galois_odd_vanishing_order_discriminant_nonsquare` |
| [Lean 49 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L385) | `galois_hensel_simple_root_transversal_lifting` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L841) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `allN_ge6_galois_induction_su2_and_f17_n6_cert` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L1198) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `f17_n5_base_witness_s5_and_dual_number_transversality` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L861) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `singular_orbit_esa_codim_ge16_vs_d3n2_nc` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L1467) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `sl6_universal_5vec_schur_complement_8_and_16_squares` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L1596) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `sl_n_mod1009_even_trace_jacobian_rank_8d_minus_36` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L1749) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `sl_n_mod1013_pauli_coeff_jacobian_rank_8d_minus_36` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L820) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `standalone_n3_n4_f7_base_and_n7_f17_frobenius_cert` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L1026) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `twoscale_mourre_rigidity_euler_and_longitudinal_nc` |

### Lemma 1 · Dilation commutator

Formal cancellation in the quadratic expression and an explicit sign change delimit the constant-parameter argument.

**Written argument and limits.** The identification of the commutator on its domain and the role of the quartic term require the written reduction. The example excludes this ansatz only.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 52 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L645) | `universal_theta_cancellation_mourre_obstruction` |
| [Lean 53 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L699) | `quartic_mourre_r3_n3_sign_flip_counterexample` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L1092) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `universal_theta_cancellation_mourre_obstruction_lemma` |

### Theorem 8 · Pieri split and planar bound

The checks include interlacing data, multiplicity counts, an LP dual bound and a Jacobi counterexample.

**Written argument and limits.** The choice of representations, planar counting model and passage from moment data to spectral measures use §4.2 and Appendices C.7 and C.11. The bound does not determine the physical rate.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 42 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L180) | `d4OneRowPieriInterlaces` |
| [Lean 43 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L172) | `nPerp1DoubledHWs` |
| [Lean 44 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L197) | `d4_pieri76_twostep_all_l1_obstruction_and_unique_28v_witness` |
| [Lean 45 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L219) | `planar_liouvillian_lp_exact_dual_ceiling` |
| [Lean 54 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L754) | `pieri_nperp0_76_vs_nperp1_16_target_split` |
| [Lean 55 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L783) | `monotone_determinate_jacobi_counterexample_and_linear_return_path_bound` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L1460) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `a3_dynamical_spectrum_and_berg_szwarc_nevanlinna_counterexamples` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L350) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `entangled_65536_d4_pieri76_and_twostep_cascade` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L535) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `krein_szego_lanczos_duality_and_planar_lp_vs_1mat_nogo` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L2204) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `radial_grid_vs_moved_pair_and_zero_remainder_split` |

### Proposition 3 · Bands and moments

The checks cover pole distance, annular counts, growth inequalities, word enumeration and conditional moment implications. Rows 134–136, 143 and 149 concern additional assumptions.

**Written argument and limits.** A spatial Fourier estimate needs an independent link to dynamical spectra. The strong moment envelope remains a hypothesis. Appendix C.11 specifies the analytic assumptions.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 50 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L445) | `planar_leibniz_factorial_and_strong_p1a_excludes_p3a_alpha` |
| [Lean 51 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L589) | `shifted_band_shell_pole_distance_vs_unshifted_collapse` |
| [Lean 56 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L857) | `dyadic_annulus_necessary_sufficient_vs_sufficient_n5over8_counterexample` |
| [Lean 57 · GaloisMourreAndCascade](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/GaloisMourreAndCascade.lean#L950) | `tridiagonal_jacobi_krylov_projection_lower_bound` |
| [Lean 134 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1112) | `StrongP1aLeibnizCore` |
| [Lean 135 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1127) | `strong_p1a_conditional_exclusion_of_p3a_alpha` |
| [Lean 136 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1166) | `strong_p1a_jacobi_projection_bridge_excludes_superlinear_bn` |
| [Lean 143 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1655) | `strong_p1a_direct_exponential_moment_ratio_lt_one` |
| [Lean 149 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1863) | `strong_p1a_scaled_geometric_lower_bound_exclusion` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L1590) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `classical_1leg_poisson_2mat_ym_benchmark_and_strong_p1a_exclusion` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L2113) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `halfline_fourier_gaussian_band_and_linear_edge_sec_checks` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L1918) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `quantum_planar_2mat_ym_noncomm_and_multitrace_audit` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L1518) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `shifted_band_resolvent_shell_and_1d_x4_rational_spectrum` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L1509) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `shifted_band_shell_counterexamples_and_local_log_integrability` |

## 5 · Pfaffian and phase

### Theorem 9 and Remark 1 · Phase bounds

Lean checks tail arithmetic, angle thresholds, lower bounds and reduced winding conditions. Python tests sign and phase examples. Row 59 belongs to the remark.

**Written argument and limits.** The trace-ideal estimates, regularity of the path, exclusion of zeros and continuous choice of phase require §5.1 and Appendix C.8. Smooth-background rates need their stated regularity.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 58 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L57) | `fredholm_uv_telescoping_tail_bound` |
| [Lean 59 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L88) | `lee_yang_three_tier_hierarchy` |
| [Lean 60 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L112) | `thetaHermCap` |
| [Lean 61 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L116) | `thetaSharpCap` |
| [Lean 62 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L122) | `beyond_equator_dual_opencap_strict_hierarchy` |
| [Lean 63 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L176) | `beyond_equator_cap_universal_intersection` |
| [Lean 64 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L391) | `sharp_sech_eta_spectral_lower_bound` |
| [Lean 65 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L223) | `sharp_sech_cap_exact_zero_crossing_and_sign_flip` |
| [Lean 66 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L294) | `nonseries_arctan_phase_lipschitz_lidskii_bound` |
| [Lean 75 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L861) | `su4_winding1_loop_continuous_sv_margin_and_inertia_arith` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L985) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `beyond_equator_sharp_cap_and_60digit_nonseries_phase` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L243) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `fredholm_uv_clifford_trace_and_leeyang_3tier` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L311) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `static_rank8_and_su4_open_tubular_zerofree_domain` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L684) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `static_su4_sharp_m9_phase_tail_and_c2_reweighting_check` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L580) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `static_su4_x9zero_negative_pfaffian_exact_crt_witness` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L834) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `tr_symmetric_halfspace_exact_positivity` |

### Proposition 4 · Reweighting

The formal bounds use the cap partition and conditional variance. Calculations test selected ensembles and finite examples.

**Written argument and limits.** One must justify cap membership along the path, the probability law and the error treatment. Sample frequencies alone cannot certify a uniform cap.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 67 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L327) | `hemisphere_reweighting_exact_decomposition` |
| [Lean 68 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L481) | `hybrid_opencap_incap_variance_reweighting_bound` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L805) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `static_su4_c2_reweighting_rational_interval_6digit_cert` |
| [Python 07](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_07_pfaffian_uv_monodromy_opencaps.py#L684) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_07_pfaffian_uv_monodromy_opencaps.json) | `static_su4_sharp_m9_phase_tail_and_c2_reweighting_check` |
| [Python 08](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_08_thermal_hmc_phase_cumulant.py#L1102) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_08_thermal_hmc_phase_cumulant.json) | `thermal_hmc_phase_cap_occupancy_and_0f_confinement_ir_disclosure` |

### Proposition 5 · Phase onset and winding

Row 72 isolates the nine-bump coefficient. The other checks address conditional scaling, trace moments, variance and winding.

**Written argument and limits.** The loop construction and path lift need the argument in §5.2 and Appendix C.13. High-temperature and Gaussian benchmarks depend on additional distributional assumptions.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 69 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L528) | `high_t_r10_onset_hierarchy_2over15_4over27_8over27` |
| [Lean 70 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L557) | `p1b_high_snr_variance_slope_mutex_and_gray_zone` |
| [Lean 71 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L642) | `traceless_gue_single_vs_double_trace_n19_lt_n20_gt` |
| [Lean 72 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L675) | `dynamical_nine_bump_su2_coefficient_five_halves` |
| [Lean 73 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L696) | `p1b_onesided_variance_bounds_and_gaussian_counterexamples` |
| [Lean 74 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L803) | `pfaffian_winding_shift_cos_invariance_and_variance_change` |
| [Lean 75 · PfaffianOpenCapsAndPhase](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean#L861) | `su4_winding1_loop_continuous_sv_margin_and_inertia_arith` |
| [Python 08](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_08_thermal_hmc_phase_cumulant.py#L1860) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_08_thermal_hmc_phase_cumulant.json) | `high_t_polyakov_width_and_adjoint_n2_dominance` |
| [Python 08](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_08_thermal_hmc_phase_cumulant.py#L1839) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_08_thermal_hmc_phase_cumulant.json) | `su2_9bump_dynamical_loop_exact_traceless_gue_and_p1b_counterexamples` |

## 6 · Weighted inequalities, membranes and evaporation

### Theorem 10(a) · Classical Yang–Mills measure

Row 76 uses the earlier M+1 denominator. Row 90 compares it to M and checks the supremal exponent and its peak. Python tests weighted integration and selected dimensions.

**Written argument and limits.** Appendix C.5 uses quartic homogeneity, radial monotonicity and weighted Cauchy–Schwarz to obtain a local O(R^M) bound. The global tail argument gives (14N−23−ε)/M for positive ε in the stated range. The endpoint is a supremum. These statements concern the classical measure.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 76 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L36) | `ym_weak_poincare_delta_peak_and_decay` |
| [Lean 90 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L958) | `ym_weak_poincare_improved_m_rate_and_peak` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L428) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `full9d_ym_weak_poincare_and_mlsi_nogo` |

### Theorem 10(b) · Ball averages

The reduced rational extremum gives 16/9 in dimension four. Other declarations treat the general ceiling and its improvement.

**Written argument and limits.** Computing the ball integrals, justifying the reduction and applying superharmonicity require Appendix C.5. The dimension-four value refers to Euclidean balls.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 77 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L111) | `muckenhoupt_a2_general_m_radial_ceiling` |
| [Lean 78 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L138) | `qBallR4` |
| [Lean 79 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L144) | `muckenhoupt_a2_r4_exact_16_over_9` |
| [Lean 80 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L194) | `muckenhoupt_a2_superharmonic_improvement_all_k_ge_4` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L485) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `muckenhoupt_a2_r3_exact_r4_16over9_and_neumann_probe` |

### Proposition 6 · Collar model, Tier 1B

Row 87 specializes to α = 9. Row 91 treats the weighted scalar Hardy expression and the rate arithmetic for α > 1. The numerical checks include α = 3 and 9.

**Written argument and limits.** The model assumes a core inequality. Comparison to the radial tail, control of the normal fibers and joining the core to the collar require Appendix C.12. The resulting α/2 concerns that model. No physical spinor tail is deduced.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 87 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L599) | `r27_tubular_collar_hardy_bound_fiber_coupling_and_delta_9over2` |
| [Lean 91 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L1056) | `r27_tubular_collar_general_alpha_hardy_and_rw_exponent` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L959) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `euclidean_r27_tubular_collar_hardy_and_delta_su2_9over2` |

### Theorem 11 · Rotating fuzzy spheres

The polynomial and Casimir identities check the crossover and parts of the stability calculation. Rows 85 and 92 treat the conditional trial ensemble.

**Written argument and limits.** The mode decomposition and derivation of the coupled blocks use §6.2 and Appendix C.1. A mean-field threshold in part (c) requires the specified trial model.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 81 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L234) | `rotating_fuzzys3_gyroscopic_thermal_mass_nogo_all_n` |
| [Lean 82 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L268) | `rotating_fuzzys3_exact_crossover_n5_to_n6` |
| [Lean 83 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L346) | `rotating_fuzzys3_so5_to_so4_casimir_and_beta_lower_bounds` |
| [Lean 84 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L400) | `rotating_fuzzys3_zero_flutter_and_coupled_block_stability` |
| [Lean 85 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L464) | `static_fuzzys3_thermal_stabilization_threshold` |
| [Lean 92 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L1304) | `omega_regulated_trial_ensemble_radial_floor_and_high_omega_nogo` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L718) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `all_n_rotating_fuzzys3_spectrum_and_gyroscopic_nogo` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L795) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `bare_rot_nogo_gamow_fgr_and_berezin_lip_criticality` |

### Proposition 7 · Decay and geometry

Row 86 proves the algebraic threshold in part (ii). Numerical examples probe resonance and metric estimates.

**Written argument and limits.** The two-channel reduction in (i) and the construction of the metric estimate before the scalar threshold in (ii) remain analytic. The threshold is sufficient in the stated regime.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 86 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L559) | `berezin_bilipschitz_critical_radius` |
| [Python 05](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_05_galois_allN_esa_mourre.py#L1075) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_05_galois_allN_esa_mourre.json) | `complex_scaling_vs_chebyshev_rmatrix_resonance_match` |
| [Python 09](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_09_weak_poincare_a2_fuzzys3.py#L795) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_09_weak_poincare_a2_fuzzys3.json) | `bare_rot_nogo_gamow_fgr_and_berezin_lip_criticality` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L1164) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `evap_single_step_universal_n0_bkm_and_gamow` |

### Theorem 12 · Speed and rank change

The checks cover the reduced speed, gap obstruction, recoil factors and examples separating convexity from a Laplace representation.

**Written argument and limits.** The Gibbs trace estimate, smoothness and rank comparison require §6.3 and Appendix C.13. The integral Bregman model in (b) assumes its thermodynamic inputs.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 32 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L1493) | `fixed_n_gapped_quantum_trace_powerlaw_nogo_and_integral_bregman` |
| [Lean 36 · KMSSDPAndThermodynamics](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean#L2259) | `nonlaplace_smooth_convex_cumulant_violation` |
| [Lean 88 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L712) | `single_step_evap_universal_n0_bkm_and_kl_jump_9over40` |
| [Lean 89 · WeakPoincareA2AndFuzzyS3](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean#L857) | `discrete_imsy_heating_threshold_and_ceff7_safe_bkm` |
| [Python 10](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_10_epistemic_4tier_branching_dag.py#L884) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_10_epistemic_4tier_branching_dag.json) | `sugra_window_50digit_parikh_wilczek_runaway_heating` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L1164) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `evap_single_step_universal_n0_bkm_and_gamow` |
| [Python 11](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_11_continuum_gluing_metastable_evap.py#L1205) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_11_continuum_gluing_metastable_evap.json) | `gluing_ball_evap_algebraic_exponent_and_window_consistency` |

## 7 · Algebraic limitations and the conjecture ledger

### Theorem 13 · Limits of two algebraic arguments

The explicit witnesses test the two proposed algebraic shortcuts.

**Written argument and limits.** The scope of the counterexamples is fixed by the reductions in §7.1 and Appendix C.2. They leave the physical questions undecided.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 93 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L47) | `pure_algebraic_strassen_chevalley_double_nogo` |
| [Python 06](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_06_entangled_pieri76_cascade_lanczos.py#L636) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_06_entangled_pieri76_cascade_lanczos.json) | `strassen_cvz_chevalley_atg_double_nogo` |

### Theorem 14 · Conditional deductions

The declarations encode premises, implications and reduced witnesses.

**Written argument and limits.** Application requires the resultant or vanishing-ideal hypotheses for the actual microscopic data.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 94 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L164) | `ChevalleySchurResultantHyp` |
| [Lean 95 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L174) | `atg_pillar1_chevalley_resultant_fgr_positivity` |
| [Lean 96 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L206) | `atg_pillar1_nonvacuity_witness` |
| [Lean 97 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L224) | `SpinorVanishingIdealHyp` |
| [Lean 98 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L244) | `atg_pillar2_spinor_vanishing_ideal_codim_a2` |
| [Lean 99 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L297) | `atg_pillar2_nonvacuity_and_codim1_nogo` |
| [Lean 100 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L325) | `anisotropic_weight_x2_y4_z4_a2_divergence_counterexample` |
| [Lean 101 · MicroscopicATGAndNoGo](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean#L401) | `r4_weight_x3sq_plus_t4_nonnecessity_algebraic_core` |
| [Python 10](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_10_epistemic_4tier_branching_dag.py#L352) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_10_epistemic_4tier_branching_dag.json) | `anisotropic_weight_x2_y4_z4_non_a2_counterexample` |
| [Python 10](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_10_epistemic_4tier_branching_dag.py#L111) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_10_epistemic_4tier_branching_dag.json) | `tier2_pruned_2pillar_microscopic_atg_verifications` |

### Theorem 15 and Proposition 8 · Logical compatibility

The checks concern reduced predicates, scalar examples and dependency graphs. The definitions and derived instances are catalogued in the declaration map.

**Written argument and limits.** The graph is an audit of dependencies. It supplies no scattering theorem. In particular, the restricted P-3c requires an unprotected sector with a matching open channel away from thresholds. P-4 still requires the construction described above.

| Source | Verified statement or check identifier |
|---|---|
| [Lean 102 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L40) | `P1aPlanarMomentsCore` |
| [Lean 103 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L47) | `P20IMSYLeadCore` |
| [Lean 104 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L55) | `P3bFreeETHCore` |
| [Lean 105 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L60) | `P3cCascadeA2Core` |
| [Lean 106 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L67) | `tier4_four_single_cores_nonvacuous` |
| [Lean 107 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L94) | `P1bAlphaHyp` |
| [Lean 108 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L100) | `P1bBetaHyp` |
| [Lean 109 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L109) | `p1b_mutual_exclusion_and_gray_zone` |
| [Lean 110 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L218) | `P2AlphaHyp` |
| [Lean 111 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L230) | `P2BetaHyp` |
| [Lean 112 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L245) | `p2_mutual_exclusion_and_gray_zone` |
| [Lean 113 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L479) | `P3aAlphaHyp` |
| [Lean 114 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L489) | `P3aBetaHyp` |
| [Lean 115 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L505) | `p3a_mutual_exclusion_and_hsmi_dichotomy` |
| [Lean 116 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L545) | `P4AlphaHyp` |
| [Lean 117 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L551) | `P4BetaHyp` |
| [Lean 118 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L559) | `p4_mutual_exclusion_and_gray_zone` |
| [Lean 119 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L636) | `all16BranchTuples` |
| [Lean 120 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L643) | `all_16_branch_combinations_and_4_cores_simultaneously_realizable` |
| [Lean 121 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L745) | `EpistemicTier` |
| [Lean 122 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L753) | `instDecidableEqEpistemicTier` |
| [Lean 123 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L753) | `instReprEpistemicTier` |
| [Lean 124 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L764) | `ClaimNode` |
| [Lean 125 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L821) | `instDecidableEqClaimNode` |
| [Lean 126 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L821) | `instReprClaimNode` |
| [Lean 127 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L824) | `allClaimNodes` |
| [Lean 128 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L884) | `tierOf` |
| [Lean 129 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L944) | `topoRank` |
| [Lean 130 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1004) | `epistemicEdges` |
| [Lean 131 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1075) | `isTier1Clean` |
| [Lean 132 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1080) | `isRankMonotone` |
| [Lean 133 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1089) | `epistemic_dag_real_graph_noncontamination_and_acyclicity` |
| [Lean 141 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1458) | `epistemicEdgesFull` |
| [Lean 142 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1594) | `epistemic_dag_56node_noncontamination_and_acyclicity` |
| [Lean 144 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1716) | `LinkedStrongP1aP3a` |
| [Lean 145 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1731) | `unlinked_strong_p1a_and_p3a_alpha_coexistence` |
| [Lean 146 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1777) | `linked_strong_p1a_p3a_iff_beta_and_eight_tuples` |
| [Lean 147 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1815) | `LinkedBranchSystemCompatible` |
| [Lean 148 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1834) | `linked_branch_system_compatible_iff_and_full_filter` |
| [Lean 150 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1897) | `ScaledLinkedStrongP1aP3a` |
| [Lean 151 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1908) | `ScaledLinkedBranchSystemCompatible` |
| [Lean 152 · EpistemicConjecturesAndIntegrity](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean#L1928) | `scaled_linked_branch_system_iff_and_full_filter` |
| [Python 10](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_10_epistemic_4tier_branching_dag.py#L824) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_10_epistemic_4tier_branching_dag.json) | `real_graph_4tier_dag_noncontamination_and_ncs` |
| [Python 10](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/scripts/verify_10_epistemic_4tier_branching_dag.py#L595) · [result](https://github.com/gawakkyu0603-bit/physics/blob/0780db02af597154b625cf30756b5dcca60d9a9b/quantum-gravity/bfss-diamond-gluing/materials/results/verify_10_epistemic_4tier_branching_dag.json) | `tier4_branching_conjectures_16branches_mutex_and_grayzone` |
