#!/usr/bin/env python3
"""
verify_overlap_cocycle_weyl_obstruction.py

Independent deterministic verification of the exact nonperturbative 3-patch
overlap-projected ambient Connes 2-cocycle obstruction identity, its O(eps^2)
right-ordered Araki-Dyson integral expansion, Choi (1974) multiplicative-domain
and commutative record-center vanishing controls, and 2-patch centralizer BCH
plaquette holonomy vs non-centralizer O(eps) defect.

Strict hygiene: stdout only, zero disk writes, single-threaded deterministic,
zero warnings under `python3 -u -B -W error`.
"""
import os
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_k] = "1"

import json
import math
import numpy as np
from scipy.linalg import expm, norm


def _herm(mat):
    return 0.5 * (mat + mat.conj().T)


def _rand_herm(rng, dim):
    re = rng.normal(size=(dim, dim))
    im = rng.normal(size=(dim, dim))
    return _herm(re + 1j * im)


def _make_product_state(d_sub, d_env, rng):
    """Build faithful product state rho_0 = rho_A (x) rho_B and modular Hamiltonian h_0 = -log rho_0."""
    h_a = _rand_herm(rng, d_sub)
    h_b = _rand_herm(rng, d_env)
    ea, va = np.linalg.eigh(h_a)
    eb, vb = np.linalg.eigh(h_b)
    # Shift spectra so eigenvalues are well-separated and well-conditioned
    ea = np.linspace(0.25, 1.35, d_sub)
    eb = np.linspace(0.40, 1.80, d_env)
    ha_clean = va @ np.diag(ea) @ va.conj().T
    hb_clean = vb @ np.diag(eb) @ vb.conj().T
    rho_a = va @ np.diag(np.exp(-ea)) @ va.conj().T
    rho_a = rho_a / np.real(np.trace(rho_a))
    rho_b = vb @ np.diag(np.exp(-eb)) @ vb.conj().T
    rho_b = rho_b / np.real(np.trace(rho_b))
    rho_0 = np.kron(rho_a, rho_b)
    # Recompute exact h_0 = -log(rho_0) using normalized log shifts
    za = float(np.sum(np.exp(-ea)))
    zb = float(np.sum(np.exp(-eb)))
    h_a_norm = ha_clean + math.log(za) * np.eye(d_sub)
    h_b_norm = hb_clean + math.log(zb) * np.eye(d_env)
    h_0 = np.kron(h_a_norm, np.eye(d_env)) + np.kron(np.eye(d_sub), h_b_norm)
    return rho_a, rho_b, rho_0, h_0


def _cond_exp(mat, rho_b, d_sub, d_env):
    """Faithful normal phi_0-preserving conditional expectation E: M_amb -> M_sub (x) I_env.

    E(X) = Tr_env((I_sub (x) rho_B) X) (x) I_env.
    """
    weighted = np.kron(np.eye(d_sub, dtype=np.complex128), rho_b) @ mat
    reshaped = weighted.reshape(d_sub, d_env, d_sub, d_env)
    reduced = np.einsum("aibi->ab", reshaped)
    return np.kron(reduced, np.eye(d_env, dtype=np.complex128))


def _mat_pow_imag(h_mat, s_val):
    """Compute rho^{i s} = exp(-i s h_mat) / Z(h_mat)^{i s} via exact Hermitian eigendecomposition."""
    evals, evecs = np.linalg.eigh(_herm(h_mat))
    z_shift = float(np.min(evals))
    log_z = -z_shift + math.log(float(np.sum(np.exp(-(evals - z_shift)))))
    # Normalized h_norm = h_mat + log_z * I so Tr(exp(-h_norm)) = 1
    phases = np.exp(-1j * s_val * (evals + log_z))
    return (evecs * phases) @ evecs.conj().T


def _connes_cocycle(h_left, h_right, s_val):
    """Connes Radon-Nikodym cocycle u_s^{left, right} = rho_left^{i s} rho_right^{-i s}."""
    return _mat_pow_imag(h_left, s_val) @ _mat_pow_imag(h_right, -s_val)


def _modular_flow(h_mat, s_val, op):
    u_pos = _mat_pow_imag(h_mat, s_val)
    return u_pos @ op @ u_pos.conj().T


def _exact_modular_integral(h_0, op, s_val):
    """Exact analytic integral int_0^s sigma_r^{phi_0}(op) dr in the h_0 eigenbasis."""
    evals, evecs = np.linalg.eigh(_herm(h_0))
    op_eig = evecs.conj().T @ op @ evecs
    diff = evals[:, None] - evals[None, :]
    # Matrix element factor: int_0^s exp(-i r (E_j - E_k)) dr
    # = s * exp(-i s d / 2) * sinc(s d / (2 pi)) where sinc(u) = sin(pi u)/(pi u)
    # Using stable closed form via expm1 for nonzero entries
    factors = np.empty_like(diff, dtype=np.complex128)
    small = np.abs(diff * s_val) < 1e-7
    z = -1j * s_val * diff
    factors[~small] = np.expm1(z[~small]) / (-1j * diff[~small])
    zs = z[small]
    factors[small] = s_val * (1.0 + zs / 2.0 + (zs ** 2) / 6.0 + (zs ** 3) / 24.0)
    return evecs @ (factors * op_eig) @ evecs.conj().T


def verify_three_patch_cocycle_and_dyson():
    """Verify ambient chain rule, exact 3-patch 2-cocycle identity, and O(eps^2) Araki-Dyson limit."""
    rng = np.random.default_rng(20261201)
    d_sub, d_env = 3, 3
    dim = d_sub * d_env
    rho_a, rho_b, rho_0, h_0 = _make_product_state(d_sub, d_env, rng)

    # Verify conditional expectation axioms: idempotence, phi_0-preservation, bimodule, sigma-intertwining
    test_x = _rand_herm(rng, dim)
    a_sub = np.kron(_rand_herm(rng, d_sub), np.eye(d_env, dtype=np.complex128))
    b_sub = np.kron(_rand_herm(rng, d_sub), np.eye(d_env, dtype=np.complex128))
    e_x = _cond_exp(test_x, rho_b, d_sub, d_env)
    ce_idemp_err = float(norm(_cond_exp(e_x, rho_b, d_sub, d_env) - e_x))
    ce_state_err = float(abs(np.trace(rho_0 @ e_x) - np.trace(rho_0 @ test_x)))
    ce_bimod_err = float(norm(_cond_exp(a_sub @ test_x @ b_sub, rho_b, d_sub, d_env) - a_sub @ e_x @ b_sub))
    s_test = 0.73
    ce_mod_err = float(norm(
        _cond_exp(_modular_flow(h_0, s_test, test_x), rho_b, d_sub, d_env)
        - _modular_flow(h_0, s_test, e_x)
    ))
    assert ce_idemp_err < 1e-14
    assert ce_state_err < 1e-14
    assert ce_bimod_err < 1e-14
    assert ce_mod_err < 1e-14

    # Generic non-commuting cross-boundary dressings V_a, V_b, V_c in M_amb
    v_a = _rand_herm(rng, dim)
    v_b = _rand_herm(rng, dim)
    v_c = _rand_herm(rng, dim)

    # Right-ordered O(eps^2) Araki-Dyson integral coefficient:
    # + E[ (int_0^s (id - E) sigma_r^{phi_0}(V_c - V_b) dr) * (int_0^s (id - E) sigma_r^{phi_0}(V_b - V_a) dr) ]
    # Note: since E commutes with sigma_r^{phi_0}, (id - E) commutes with the integral.
    i_cb_raw = _exact_modular_integral(h_0, v_c - v_b, s_test)
    i_ba_raw = _exact_modular_integral(h_0, v_b - v_a, s_test)
    i_cb_perp = i_cb_raw - _cond_exp(i_cb_raw, rho_b, d_sub, d_env)
    i_ba_perp = i_ba_raw - _cond_exp(i_ba_raw, rho_b, d_sub, d_env)
    dyson_coeff = _cond_exp(i_cb_perp @ i_ba_perp, rho_b, d_sub, d_env)
    dyson_coeff_norm = float(norm(dyson_coeff))
    assert dyson_coeff_norm > 1e-2

    eps_list = [1.0e-2, 3.0e-3, 1.0e-3]
    rows = []
    max_chain_err = 0.0
    max_exact_id_err = 0.0

    # Also test a large nonperturbative coupling eps = 0.35 for all-orders exact identity
    for eps in [0.35] + eps_list:
        h_a = h_0 + eps * v_a
        h_b = h_0 + eps * v_b
        h_c = h_0 + eps * v_c
        u_cb = _connes_cocycle(h_c, h_b, s_test)
        u_ba = _connes_cocycle(h_b, h_a, s_test)
        u_ca = _connes_cocycle(h_c, h_a, s_test)

        chain_err = float(norm(u_cb @ u_ba - u_ca))
        e_cb = _cond_exp(u_cb, rho_b, d_sub, d_env)
        e_ba = _cond_exp(u_ba, rho_b, d_sub, d_env)
        e_ca = _cond_exp(u_ca, rho_b, d_sub, d_env)

        delta_cba = e_cb @ e_ba - e_ca
        du_cb = u_cb - e_cb
        du_ba = u_ba - e_ba
        rhs = -_cond_exp(du_cb @ du_ba, rho_b, d_sub, d_env)
        exact_id_err = float(norm(delta_cba - rhs))

        max_chain_err = max(max_chain_err, chain_err)
        max_exact_id_err = max(max_exact_id_err, exact_id_err)

        assert chain_err < 1e-13
        assert exact_id_err < 1e-14

        if eps in eps_list:
            dyson_approx = (eps ** 2) * dyson_coeff
            dyson_res = float(norm(delta_cba - dyson_approx))
            rel_err = dyson_res / float(norm(delta_cba))
            rows.append({
                "eps": eps,
                "chain_err": chain_err,
                "exact_identity_err": exact_id_err,
                "defect_norm": float(norm(delta_cba)),
                "dyson_o2_norm": float(norm(dyson_approx)),
                "dyson_residual_norm": dyson_res,
                "dyson_residual_over_eps3": dyson_res / (eps ** 3),
                "dyson_rel_err": rel_err,
            })

    # Verify O(eps^3) residual scaling slope across {1e-2, 3e-3, 1e-3}
    log_e = np.log(np.array([r["eps"] for r in rows]))
    log_r = np.log(np.array([r["dyson_residual_norm"] for r in rows]))
    slope_o3 = float(np.polyfit(log_e, log_r, 1)[0])
    assert abs(slope_o3 - 3.0) < 0.05

    # Choi (1974) multiplicative-domain vanishing control:
    # (a) All dressings in M_123 (zero cross-boundary dressing)
    v_a_in = np.kron(_rand_herm(rng, d_sub), np.eye(d_env, dtype=np.complex128))
    v_b_in = np.kron(_rand_herm(rng, d_sub), np.eye(d_env, dtype=np.complex128))
    v_c_in = np.kron(_rand_herm(rng, d_sub), np.eye(d_env, dtype=np.complex128))
    eps_ctrl = 0.40
    u_cb_in = _connes_cocycle(h_0 + eps_ctrl * v_c_in, h_0 + eps_ctrl * v_b_in, s_test)
    u_ba_in = _connes_cocycle(h_0 + eps_ctrl * v_b_in, h_0 + eps_ctrl * v_a_in, s_test)
    u_ca_in = _connes_cocycle(h_0 + eps_ctrl * v_c_in, h_0 + eps_ctrl * v_a_in, s_test)
    choi_full_err = float(norm(
        _cond_exp(u_cb_in, rho_b, d_sub, d_env) @ _cond_exp(u_ba_in, rho_b, d_sub, d_env)
        - _cond_exp(u_ca_in, rho_b, d_sub, d_env)
    ))
    assert choi_full_err < 1e-14

    # (b) One-sided multiplicative-domain vanishing: V_a, V_b in M_123 (u_ba in M_123), V_c cross-boundary
    u_cb_mix = _connes_cocycle(h_0 + eps_ctrl * v_c, h_0 + eps_ctrl * v_b_in, s_test)
    u_ba_mix = _connes_cocycle(h_0 + eps_ctrl * v_b_in, h_0 + eps_ctrl * v_a_in, s_test)
    u_ca_mix = _connes_cocycle(h_0 + eps_ctrl * v_c, h_0 + eps_ctrl * v_a_in, s_test)
    choi_onesided_err = float(norm(
        _cond_exp(u_cb_mix, rho_b, d_sub, d_env) @ _cond_exp(u_ba_mix, rho_b, d_sub, d_env)
        - _cond_exp(u_ca_mix, rho_b, d_sub, d_env)
    ))
    assert choi_onesided_err < 1e-14

    return {
        "ce_axioms_max_err": max(ce_idemp_err, ce_state_err, ce_bimod_err, ce_mod_err),
        "max_ambient_chain_err": max_chain_err,
        "max_exact_cocycle_identity_err": max_exact_id_err,
        "dyson_coeff_norm": dyson_coeff_norm,
        "dyson_o3_slope": slope_o3,
        "choi_full_subalgebra_vanishing_err": choi_full_err,
        "choi_onesided_vanishing_err": choi_onesided_err,
        "eps_sweep": rows,
    }


def verify_commutative_record_center_and_plaquette():
    """Verify commutative record-center invariance and 2-patch centralizer BCH plaquette vs non-centralizer."""
    rng = np.random.default_rng(20261202)
    # Part A: Block-diagonal algebra M_amb = (M_2 (+) M_2) (x) M_2 with nontrivial record center Z_123
    # Build two 4x4 sectors and take their 8x8 direct sum.
    d_sec, d_env = 2, 2
    rho_a1, rho_b1, rho_01, h_01 = _make_product_state(d_sec, d_env, rng)
    rho_a2, rho_b2, rho_02, h_02 = _make_product_state(d_sec, d_env, rng)
    # Combine with sector weights (0.4, 0.6)
    h_0_blk = np.zeros((8, 8), dtype=np.complex128)
    h_0_blk[:4, :4] = h_01 - math.log(0.4) * np.eye(4)
    h_0_blk[4:, 4:] = h_02 - math.log(0.6) * np.eye(4)

    # Commutative record center Z_123 = span{Pi_1, Pi_2}
    pi_sec1 = np.diag([1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0]).astype(np.complex128)
    pi_sec2 = np.diag([0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).astype(np.complex128)
    z_record = 1.7 * pi_sec1 - 0.9 * pi_sec2

    # Sector-preserving cross-boundary dressings [V_x, Z_123] = 0, [h_0, Z_123] = 0
    v_a_blk = np.zeros((8, 8), dtype=np.complex128)
    v_b_blk = np.zeros((8, 8), dtype=np.complex128)
    v_a_blk[:4, :4] = _rand_herm(rng, 4)
    v_a_blk[4:, 4:] = _rand_herm(rng, 4)
    v_b_blk[:4, :4] = _rand_herm(rng, 4)
    v_b_blk[4:, 4:] = _rand_herm(rng, 4)

    assert norm(h_0_blk @ z_record - z_record @ h_0_blk) < 1e-14
    assert norm(v_a_blk @ z_record - z_record @ v_a_blk) < 1e-14
    assert norm(v_b_blk @ z_record - z_record @ v_b_blk) < 1e-14

    eps_z = 0.25
    s_val, t_val = 0.65, 0.45
    h_a_blk = h_0_blk + eps_z * v_a_blk
    h_b_blk = h_0_blk + eps_z * v_b_blk

    # Modular drift of Z_123 under perturbed states
    drift_a = float(norm(_modular_flow(h_a_blk, s_val, z_record) - z_record))
    drift_b = float(norm(_modular_flow(h_b_blk, t_val, z_record) - z_record))
    # 2-patch plaquette unitary W_AB(s, t) = rho_B^{i t} rho_A^{i s} rho_B^{-i t} rho_A^{-i s}
    w_ab_blk = (
        _mat_pow_imag(h_b_blk, t_val)
        @ _mat_pow_imag(h_a_blk, s_val)
        @ _mat_pow_imag(h_b_blk, -t_val)
        @ _mat_pow_imag(h_a_blk, -s_val)
    )
    record_plaquette_err = float(norm(w_ab_blk @ z_record @ w_ab_blk.conj().T - z_record))

    # Non-central observable in M_123 experiences genuine nonzero plaquette action
    noncentral = np.zeros((8, 8), dtype=np.complex128)
    noncentral[:4, :4] = np.kron(_rand_herm(rng, 2), np.eye(2))
    noncentral_plaquette_norm = float(norm(w_ab_blk @ noncentral @ w_ab_blk.conj().T - noncentral))
    assert drift_a < 1e-13
    assert drift_b < 1e-13
    assert record_plaquette_err < 1e-13
    assert noncentral_plaquette_norm > 1e-2

    # Part B: 2-patch centralizer BCH plaquette holonomy W_AB(s, t) = I + s t eps^2 [V_A, V_B] + O(eps^3)
    # under [h_0, V_A] = [h_0, V_B] = 0, contrasted with non-centralizer [h_0, V_A - V_B] != 0.
    h_0_deg = np.diag([0.3, 0.3, 1.4, 1.4]).astype(np.complex128)
    sig_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig_y = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sig_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    v_a_cent = np.zeros((4, 4), dtype=np.complex128)
    v_b_cent = np.zeros((4, 4), dtype=np.complex128)
    v_a_cent[:2, :2] = sig_x
    v_a_cent[2:, 2:] = 0.7 * sig_z
    v_b_cent[:2, :2] = sig_y
    v_b_cent[2:, 2:] = 0.5 * sig_x

    assert norm(h_0_deg @ v_a_cent - v_a_cent @ h_0_deg) < 1e-15
    assert norm(h_0_deg @ v_b_cent - v_b_cent @ h_0_deg) < 1e-15
    comm_ab = v_a_cent @ v_b_cent - v_b_cent @ v_a_cent
    assert norm(comm_ab) > 1.0

    # Non-centralizer dressings with [h_0, V_A - V_B] != 0
    v_a_nc = _rand_herm(rng, 4)
    v_b_nc = _rand_herm(rng, 4)
    comm_h0_diff = h_0_deg @ (v_b_nc - v_a_nc) - (v_b_nc - v_a_nc) @ h_0_deg
    assert norm(comm_h0_diff) > 0.5

    s_p, t_p = 0.55, 0.40
    eps_sweep = [1.0e-2, 3.0e-3, 1.0e-3]
    cent_rows = []
    noncent_rows = []
    eye4 = np.eye(4, dtype=np.complex128)

    # Exact O(eps) Duhamel coefficient D_1(s, t) of W_nc(s, t) - I:
    # Using e^{-i r (h_0 + eps V)} e^{i r h_0} = I - i eps int_0^r sigma_u(V) du + O(eps^2)
    # and e^{i r (h_0 + eps V)} e^{-i r h_0} = I + i eps int_0^r sigma_{-u}(V) du + O(eps^2),
    # expanding W_nc(s, t) = U_B(t) U_A(s) U_B(-t) U_A(-s) to O(eps) yields:
    # D_1(s, t) = -i [ I_t(V_B) + sigma_t(I_s(V_A)) - sigma_{t+s}(I_t^{rev}(V_B)) - sigma_s(I_s^{rev}(V_A)) ]
    # Simplified via exact modular flow identity:
    #   I_r^{fwd}(V) := int_0^r sigma_u(V) du = _exact_modular_integral(h_0, V, r),
    #   e^{-i r (h_0 + eps V)} = (I - i eps I_r^{fwd}(V) + O(eps^2)) e^{-i r h_0},
    #   e^{+i r (h_0 + eps V)} = e^{+i r h_0} (I + i eps I_r^{fwd}(V) + O(eps^2)).
    # Multiplying U_B(t) U_A(s) U_B(-t) U_A(-s) gives exact O(eps) coefficient:
    #   D_1(s, t) = -i * ( (I_t(V_B) - sigma_s(I_t(V_B))) + (sigma_t(I_s(V_A)) - I_s(V_A)) )!
    # Notice: if [h_0, V_A] = [h_0, V_B] = 0, sigma_u fixes V_A and V_B, so D_1(s, t) = 0 identically!
    i_t_vb = _exact_modular_integral(h_0_deg, v_b_nc, t_p)
    i_s_va = _exact_modular_integral(h_0_deg, v_a_nc, s_p)
    d1_nc = -1j * (
        (i_t_vb - _modular_flow(h_0_deg, s_p, i_t_vb))
        + (_modular_flow(h_0_deg, t_p, i_s_va) - i_s_va)
    )
    assert float(norm(d1_nc)) > 0.5

    for eps in eps_sweep:
        # Centralizer plaquette
        w_cent = (
            expm(-1j * t_p * (h_0_deg + eps * v_b_cent))
            @ expm(-1j * s_p * (h_0_deg + eps * v_a_cent))
            @ expm(1j * t_p * (h_0_deg + eps * v_b_cent))
            @ expm(1j * s_p * (h_0_deg + eps * v_a_cent))
        )
        bch_lead = eye4 + (s_p * t_p * (eps ** 2)) * comm_ab
        res_cent = float(norm(w_cent - bch_lead))
        cent_rows.append({
            "eps": eps,
            "plaquette_dev_norm": float(norm(w_cent - eye4)),
            "bch_o2_residual": res_cent,
            "bch_o2_residual_over_eps3": res_cent / (eps ** 3),
        })

        # Non-centralizer plaquette
        w_nc = (
            expm(-1j * t_p * (h_0_deg + eps * v_b_nc))
            @ expm(-1j * s_p * (h_0_deg + eps * v_a_nc))
            @ expm(1j * t_p * (h_0_deg + eps * v_b_nc))
            @ expm(1j * s_p * (h_0_deg + eps * v_a_nc))
        )
        # First-order defect: W_nc(s,t) - I = eps * D_1(s,t) + O(eps^2)
        nc_dev = float(norm(w_nc - eye4))
        nc_o1_res = float(norm(w_nc - (eye4 + eps * d1_nc)))
        noncent_rows.append({
            "eps": eps,
            "plaquette_dev_norm": nc_dev,
            "dev_over_eps": nc_dev / eps,
            "duhamel_o1_residual": nc_o1_res,
            "duhamel_o1_residual_over_eps2": nc_o1_res / (eps ** 2),
        })

    log_e = np.log(np.array(eps_sweep))
    cent_dev_slope = float(np.polyfit(log_e, np.log([r["plaquette_dev_norm"] for r in cent_rows]), 1)[0])
    cent_res_slope = float(np.polyfit(log_e, np.log([r["bch_o2_residual"] for r in cent_rows]), 1)[0])
    nc_dev_slope = float(np.polyfit(log_e, np.log([r["plaquette_dev_norm"] for r in noncent_rows]), 1)[0])
    nc_res_slope = float(np.polyfit(log_e, np.log([r["duhamel_o1_residual"] for r in noncent_rows]), 1)[0])

    assert abs(cent_dev_slope - 2.0) < 0.05
    assert abs(cent_res_slope - 3.0) < 0.05
    assert abs(nc_dev_slope - 1.0) < 0.05
    assert abs(nc_res_slope - 2.0) < 0.05

    return {
        "record_center_drift_a": drift_a,
        "record_center_drift_b": drift_b,
        "record_center_plaquette_err": record_plaquette_err,
        "noncentral_plaquette_norm": noncentral_plaquette_norm,
        "centralizer_dev_slope": cent_dev_slope,
        "centralizer_bch_o3_slope": cent_res_slope,
        "noncentralizer_dev_slope": nc_dev_slope,
        "noncentralizer_duhamel_o2_slope": nc_res_slope,
        "centralizer_sweep": cent_rows,
        "noncentralizer_sweep": noncent_rows,
    }


def verify_converse_boundary_counterexamples():
    """
    Six explicit converse/scope boundary witnesses separating necessary from sufficient conditions:
      (a) Remark 1 3-qubit non-commuting zero-defect witness (V_a = X ox Z ox I, V_b = 0,
          V_c = Z ox I ox Z, eps = 1, E(X) = (id_ov ox tr_{E1 E2})(X) ox I_{E1 E2}):
          ||[V_a, V_c]||_F = 4*sqrt(2) > 0, Delta_cba(s) == 0 to ALL orders (< 1e-15), yet
          ||E(u_s^{ba})||_op = |cos(eps*s)| < 1 (strictly outside Choi's multiplicative domain N_E).
      (b) Resonant-time holonomy witnesses on 3x3 Hermitian matrices:
          - Eq. (13) centralizer witness at accidental integer-spectrum eps = 1:
            W_{AB}^{cent}(2*pi, t) == I_3 (< 1e-14) vs generic s = 0.65 (1.1415), whereas at eps = 0.1
            the centralizer holonomy does not vanish at s = 2*pi;
          - Eq. (14) non-centralizer witness (H_0^{nc} = diag(1,2,3), V_A^{nc} = 0, V_B^{nc} = sx (+) 0,
            Bohr frequency Delta_omega = 1): verifies symmetric linear O(eps) Duhamel vanishing
            D_1(s, t) == 0 on BOTH resonance axes (s = 2*pi, t = 0.73) AND (s = 0.65, t = 2*pi) at
            BOTH eps = 1.0 and eps = 0.1, all-orders vanishing of W_{AB}^{nc}(2*pi, 0.73) - I_3 (< 1e-14)
            at BOTH eps = 1.0 and eps = 0.1 (and symmetrically at t = 2*pi under A <-> B swap),
            exact O(eps^3) drop of W_{AB}^{nc}(0.65, 2*pi) - I_3 at t = 2*pi (slope 3.00 vs linear 1.00),
            and non-vanishing O(eps) commutator/plaquette norm at symmetric non-resonant (s=0.65, t=0.73)
            at BOTH eps = 1.0 (~0.5885) and eps = 0.1 (~0.06442).
      (c) 3x3 cyclic-permutation zero-2nd-singular-value witness at H_0 = 0:
          genuinely cross-boundary (non-split) Hermitian V_cross on C^3 x C^3 with nonzero bare s_2/s_1
          whose 9 Boltzmann eigenvalues still factor under controlled cyclic-shift dressing into a
          rank-1 3x3 table with exact dressed s_2 == 0 (< 1e-15).
      (d) 3x3 diagonal cubic-onset defect witness: E(X) = tr_3(X) I_3, H_0 = V_b = 0,
          V_a = diag(-1, 0, 1), V_c = diag(1, -2, 1) satisfy tr_3(V_a) = tr_3(V_c) = tr_3(V_c V_a) = 0
          (vanishing O(eps^2) Araki-Dyson term), yet Delta_cba(tau) = (2/9)(1-cos tau)(e^{-i tau}-e^{2i tau}) I_3
          = -(i/3) tau^3 I_3 + O(tau^4) != 0 (cubic onset, slope 3.000).
      (e) Non-faithful conditional expectation counterexample on C^2: E(x, y) = (x, x) onto B = C*I_2
          is unital, positive, idempotent, and B-bimodular yet non-faithful (E(0, 1) = (0, 0));
          u = (1, -1) is unitary outside B, yet E(u) = (1, 1) = I_2 is unitary.
      (f) Two-patch intermediate Pauli counterexample H_0 = Z, V_A = X, V_B = X + Z:
          neither V_A nor V_B commutes with H_0 (||[H_0, V_A]||_F = ||[H_0, V_B]||_F = 2*sqrt(2) > 0),
          yet [H_0, V_B - V_A] = 0 => first-order Duhamel defect D_1(s, t) == 0 identically for all (s, t)
          (< 1e-15), while [H_A, H_B] = eps^2 [X, Z] != 0 produces a strictly nonzero O(eps^2) onset.
    """
    sig_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig_y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sig_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    i4 = np.eye(4, dtype=np.complex128)
    i8 = np.eye(8, dtype=np.complex128)

    # (a) Remark 1: 3-qubit non-commuting zero-defect witness on C^2_ov x C^2_{E1} x C^2_{E2}
    #     E(X) = (id_ov ox tr_{E1 E2})(X) ox I_{E1 E2} (tr_{E1 E2} = (1/4) Tr_{E1 E2}),
    #     H_0 = 0, eps = 1.0, V_a = X x Z x I, V_b = 0, V_c = Z x I x Z.
    eps_3q = 1.0
    v_a = np.kron(np.kron(sig_x, sig_z), i2)
    v_c = np.kron(np.kron(sig_z, i2), sig_z)
    comm_ac_fro = float(norm(v_a @ v_c - v_c @ v_a, ord="fro"))
    assert abs(comm_ac_fro - 4.0 * math.sqrt(2.0)) < 1e-14

    def ce_3q(mat):
        t = mat.reshape(2, 4, 2, 4)
        red = 0.25 * np.einsum("aibi->ab", t)
        return np.kron(red, i4)

    three_qubit_rows = []
    max_3q_defect = 0.0
    for s_val in (0.35, 0.70, 1.15):
        u_ba = expm(1j * eps_3q * s_val * v_a)
        u_cb = expm(-1j * eps_3q * s_val * v_c)
        u_ca = u_cb @ u_ba
        eu_ba = ce_3q(u_ba)
        eu_cb = ce_3q(u_cb)
        eu_ca = ce_3q(u_ca)
        delta_norm = float(norm(eu_cb @ eu_ba - eu_ca, ord="fro"))
        op_norm_ba = float(norm(eu_ba, ord=2))
        max_3q_defect = max(max_3q_defect, delta_norm)
        assert delta_norm < 1e-14
        assert abs(op_norm_ba - abs(math.cos(eps_3q * s_val))) < 1e-14
        assert op_norm_ba < 0.99  # strictly non-unitary => outside multiplicative domain N_E
        three_qubit_rows.append({
            "s": s_val,
            "eps": eps_3q,
            "delta_cba_fro": delta_norm,
            "op_norm_E_u_ba": op_norm_ba,
        })

    # (b1) Eq. (13) centralizer witness at accidental integer-spectrum eps = 1.0:
    #      H_0^{cent} = diag(1, 1, 2), V_A^{cent} = sx (+) 0, V_B^{cent} = sy (+) 0.
    #      At eps = 1.0, H_A^{cent} has integer eigenvalues {0, 2, 2} so W_cent(2*pi, t) == I_3 accidentally.
    h0_3 = np.diag([1.0, 1.0, 2.0]).astype(np.complex128)
    va_3 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=np.complex128)
    vb_3 = np.array([[0.0, -1.0j, 0.0], [1.0j, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=np.complex128)
    ha_3 = h0_3 + va_3  # eigenvalues {0, 2, 2} (accidental integer spectrum at eps = 1.0)
    hb_3 = h0_3 + vb_3
    comm_3_fro = float(norm(va_3 @ vb_3 - vb_3 @ va_3, ord="fro"))
    assert comm_3_fro > 2.0
    i3 = np.eye(3, dtype=np.complex128)
    s_nonres = 0.65
    t_hol = 0.73
    w_2pi = expm(-1j * t_hol * hb_3) @ expm(-1j * (2.0 * math.pi) * ha_3) @ expm(1j * t_hol * hb_3) @ expm(1j * (2.0 * math.pi) * ha_3)
    w_gen = expm(-1j * t_hol * hb_3) @ expm(-1j * s_nonres * ha_3) @ expm(1j * t_hol * hb_3) @ expm(1j * s_nonres * ha_3)
    hol_2pi_err = float(norm(w_2pi - i3, ord="fro"))
    hol_gen_norm = float(norm(w_gen - i3, ord="fro"))
    assert hol_2pi_err < 1e-14
    assert hol_gen_norm > 0.5

    # (b2) Eq. (14) non-centralizer witness:
    #      H_0^{nc} = diag(1, 2, 3), V_A^{nc} = 0, V_B^{nc} = sx (+) 0 (Bohr frequency Delta_omega = +-1).
    #      Linear O(eps) Duhamel coefficient of W_{AB}(s, t) - I_3 is symmetric in (s, t):
    #        (D_1(s, t))_{jk} = ((1 - e^{-i s dw_{jk}})(e^{-i t dw_{jk}} - 1) / dw_{jk}) (V_B - V_A)_{jk}.
    #      Verify BOTH resonance axes (s=2*pi, t=0.73) and (s=0.65, t=2*pi) plus non-resonant (0.65, 0.73)
    #      at BOTH eps = 1.0 and eps = 0.1, AND the swapped Eq. (14) (V_A = sx(+)0, V_B = 0) at t = 2*pi!
    h0_nc = np.diag([1.0, 2.0, 3.0]).astype(np.complex128)
    va_nc = np.zeros((3, 3), dtype=np.complex128)
    vb_nc = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=np.complex128)

    def _plaq3(h0_m, va_m, vb_m, eps_v, s_v, t_v):
        ha_m = h0_m + eps_v * va_m
        hb_m = h0_m + eps_v * vb_m
        return (
            expm(-1j * t_v * hb_m)
            @ expm(-1j * s_v * ha_m)
            @ expm(1j * t_v * hb_m)
            @ expm(1j * s_v * ha_m)
        )

    def _duhamel_o1(h0_m, va_m, vb_m, s_v, t_v):
        i_t_b = _exact_modular_integral(h0_m, vb_m, t_v)
        i_s_a = _exact_modular_integral(h0_m, va_m, s_v)
        return -1j * (
            (i_t_b - _modular_flow(h0_m, s_v, i_t_b))
            + (_modular_flow(h0_m, t_v, i_s_a) - i_s_a)
        )

    eq14_checks = {}
    for eps_tag, eps_v in (("eps_1p0", 1.0), ("eps_0p1", 0.1)):
        w_s2pi = _plaq3(h0_nc, va_nc, vb_nc, eps_v, 2.0 * math.pi, t_hol)
        w_t2pi = _plaq3(h0_nc, va_nc, vb_nc, eps_v, s_nonres, 2.0 * math.pi)
        w_t2pi_swap = _plaq3(h0_nc, vb_nc, va_nc, eps_v, s_nonres, 2.0 * math.pi)
        w_nr = _plaq3(h0_nc, va_nc, vb_nc, eps_v, s_nonres, t_hol)
        d1_s2pi = eps_v * _duhamel_o1(h0_nc, va_nc, vb_nc, 2.0 * math.pi, t_hol)
        d1_t2pi = eps_v * _duhamel_o1(h0_nc, va_nc, vb_nc, s_nonres, 2.0 * math.pi)
        d1_nr = eps_v * _duhamel_o1(h0_nc, va_nc, vb_nc, s_nonres, t_hol)

        n_w_s2pi = float(norm(w_s2pi - i3, ord="fro"))
        n_w_t2pi = float(norm(w_t2pi - i3, ord="fro"))
        n_w_t2pi_swap = float(norm(w_t2pi_swap - i3, ord="fro"))
        n_w_nr = float(norm(w_nr - i3, ord="fro"))
        n_d1_s2pi = float(norm(d1_s2pi, ord="fro"))
        n_d1_t2pi = float(norm(d1_t2pi, ord="fro"))
        n_d1_nr = float(norm(d1_nr, ord="fro"))

        # Exact all-orders vanishing at s=2*pi (and swapped t=2*pi); exact O(eps) Duhamel vanishing on BOTH axes
        assert n_w_s2pi < 1e-14
        assert n_w_t2pi_swap < 1e-14
        assert n_d1_s2pi < 1e-15
        assert n_d1_t2pi < 1e-15
        assert n_w_nr > 0.05
        assert n_d1_nr > 0.05

        eq14_checks[eps_tag] = {
            "eps": eps_v,
            "s2pi_plaquette_err": n_w_s2pi,
            "s2pi_duhamel_o1_err": n_d1_s2pi,
            "t2pi_duhamel_o1_err": n_d1_t2pi,
            "t2pi_plaquette_o3_norm": n_w_t2pi,
            "t2pi_swapped_plaquette_err": n_w_t2pi_swap,
            "nonres_plaquette_norm": n_w_nr,
            "nonres_duhamel_o1_norm": n_d1_nr,
        }

    # Verify Eq. (14) scaling collapse from O(eps) at non-resonant (0.65, 0.73) to O(eps^3) at t = 2*pi
    eq14_eps_sweep = [1.0e-2, 3.0e-3, 1.0e-3]
    eq14_t2pi_norms = [float(norm(_plaq3(h0_nc, va_nc, vb_nc, e_v, s_nonres, 2.0 * math.pi) - i3, ord="fro")) for e_v in eq14_eps_sweep]
    eq14_nr_norms = [float(norm(_plaq3(h0_nc, va_nc, vb_nc, e_v, s_nonres, t_hol) - i3, ord="fro")) for e_v in eq14_eps_sweep]
    eq14_t2pi_slope = float(np.polyfit(np.log(eq14_eps_sweep), np.log(eq14_t2pi_norms), 1)[0])
    eq14_nr_slope = float(np.polyfit(np.log(eq14_eps_sweep), np.log(eq14_nr_norms), 1)[0])
    assert abs(eq14_t2pi_slope - 3.0) < 0.02
    assert abs(eq14_nr_slope - 1.0) < 0.02

    # (c) 3x3 cyclic-permutation zero-2nd-singular-value witness at H_0 = 0 on C^3 x C^3:
    #     P_cyc = 3x3 cyclic shift, D_3 = diag(0, 1, 2), V_cross = sum_{a=0}^2 |a><a| kron (P^a D_3 P^{-a}).
    #     V_cross is strictly non-split (bare 3x3 Boltzmann matrix is circulant with s_2/s_1 > 0),
    #     yet under controlled cyclic-shift unitary dressing U_dress = sum_a |a><a| kron P^{-a},
    #     U_dress V_cross U_dress^dag = I_3 kron D_3 => dressed 3x3 eigenvalue table has EXACT s_2 == 0!
    p_cyc = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.complex128)
    d3 = np.diag([0.0, 1.0, 2.0]).astype(np.complex128)
    v_cyc = np.zeros((9, 9), dtype=np.complex128)
    u_dress = np.zeros((9, 9), dtype=np.complex128)
    for a_idx in range(3):
        proj_a = np.zeros((3, 3), dtype=np.complex128)
        proj_a[a_idx, a_idx] = 1.0
        p_pow = np.linalg.matrix_power(p_cyc, a_idx)
        p_inv = p_pow.conj().T
        v_cyc += np.kron(proj_a, p_pow @ d3 @ p_inv)
        u_dress += np.kron(proj_a, p_inv)
    # Distance from split subspace {A kron I_3 + I_3 kron B} via orthogonal projection
    v_blk = v_cyc.reshape(3, 3, 3, 3)
    tr_b = np.einsum("aibi->ab", v_blk) / 3.0
    tr_a = np.einsum("aiaj->ij", v_blk) / 3.0
    tr_all = float(np.real(np.trace(v_cyc))) / 9.0
    v_split_proj = np.kron(tr_b, i3) + np.kron(i3, tr_a) - tr_all * np.eye(9, dtype=np.complex128)
    non_split_dist = float(norm(v_cyc - v_split_proj, ord="fro"))
    assert non_split_dist > 1.0

    eps_cyc = 0.20
    rho_cyc_bare = expm(-eps_cyc * v_cyc)
    rho_cyc_bare /= np.trace(rho_cyc_bare)
    bare_table = np.real(np.diag(rho_cyc_bare)).reshape(3, 3)
    sv_bare = np.linalg.svd(bare_table, compute_uv=False)
    bare_s2_over_s1 = float(sv_bare[1] / sv_bare[0])
    assert bare_s2_over_s1 > 0.1

    v_dressed = u_dress @ v_cyc @ u_dress.conj().T
    dress_split_err = float(norm(v_dressed - np.kron(i3, d3), ord="fro"))
    rho_cyc_dressed = expm(-eps_cyc * v_dressed)
    rho_cyc_dressed /= np.trace(rho_cyc_dressed)
    dressed_table = np.real(np.diag(rho_cyc_dressed)).reshape(3, 3)
    sv_dressed = np.linalg.svd(dressed_table, compute_uv=False)
    dressed_s2_over_s1 = float(sv_dressed[1] / sv_dressed[0])
    assert dress_split_err < 1e-14
    assert dressed_s2_over_s1 < 1e-15

    # (d) 3x3 diagonal cubic-onset defect counterexample:
    #     E(X) = tr_3(X) I_3, H_0 = V_b = 0, V_a = diag(-1, 0, 1), V_c = diag(1, -2, 1), rho_j propto e^{-eps V_j}.
    #     Here tr_3(V_a) = tr_3(V_c) = tr_3(V_c V_a) = 0 so the O(eps^2) Araki-Dyson coefficient vanishes
    #     identically, YET with tau = eps * s:
    #       Delta_cba^{weight}(tau) = (2/9)(1 - cos(tau))(e^{-i tau} - e^{2i tau}) I_3 = -(i/3) tau^3 I_3 + O(tau^4) != 0
    #     (and normalized state cocycles acquire the exact scalar phase (Z_c / Z_a)^{-i s} = 1 + O(eps^2)).
    va_cub = np.diag([-1.0, 0.0, 1.0]).astype(np.complex128)
    vb_cub = np.zeros((3, 3), dtype=np.complex128)
    vc_cub = np.diag([1.0, -2.0, 1.0]).astype(np.complex128)

    def ce_tr3(mat):
        return (np.trace(mat) / 3.0) * i3

    tr_va_cub = float(abs(np.trace(va_cub) / 3.0))
    tr_vc_cub = float(abs(np.trace(vc_cub) / 3.0))
    tr_vcva_cub = float(abs(np.trace(vc_cub @ va_cub) / 3.0))
    assert tr_va_cub < 1e-15 and tr_vc_cub < 1e-15 and tr_vcva_cub < 1e-15

    s_cub = 0.7
    tau_grid = [0.5, 0.1, 0.03, 0.01, 0.003]
    cub_rows = []
    max_cub_wt_err = 0.0
    max_cub_st_err = 0.0
    for tau_v in tau_grid:
        eps_v = tau_v / s_cub
        ucb_wt = expm(-1j * tau_v * vc_cub)
        uba_wt = expm(1j * tau_v * va_cub)
        uca_wt = expm(-1j * tau_v * (vc_cub - va_cub))
        delta_wt = ce_tr3(ucb_wt) @ ce_tr3(uba_wt) - ce_tr3(uca_wt)
        exact_closed = (2.0 / 9.0) * (1.0 - math.cos(tau_v)) * (np.exp(-1j * tau_v) - np.exp(2j * tau_v)) * i3
        err_wt = float(norm(delta_wt - exact_closed, ord="fro"))

        ucb_st = _connes_cocycle(eps_v * vc_cub, eps_v * vb_cub, s_cub)
        uba_st = _connes_cocycle(eps_v * vb_cub, eps_v * va_cub, s_cub)
        uca_st = _connes_cocycle(eps_v * vc_cub, eps_v * va_cub, s_cub)
        delta_st = ce_tr3(ucb_st) @ ce_tr3(uba_st) - ce_tr3(uca_st)
        zc_v = float(np.real(np.trace(expm(-eps_v * vc_cub))))
        za_v = float(np.real(np.trace(expm(-eps_v * va_cub))))
        phase_z = (zc_v / za_v) ** (-1j * s_cub)
        err_st = float(norm(delta_st - phase_z * exact_closed, ord="fro"))

        lead_cubic = (-1j / 3.0) * (tau_v ** 3) * i3
        lead_res_wt = float(norm(delta_wt - lead_cubic, ord="fro"))
        max_cub_wt_err = max(max_cub_wt_err, err_wt)
        max_cub_st_err = max(max_cub_st_err, err_st)
        assert err_wt < 1e-14
        assert err_st < 1e-14
        cub_rows.append({
            "tau": tau_v,
            "eps": eps_v,
            "defect_wt_fro": float(norm(delta_wt, ord="fro")),
            "defect_st_fro": float(norm(delta_st, ord="fro")),
            "exact_wt_err": err_wt,
            "exact_st_err": err_st,
            "cubic_lead_res_over_tau4": lead_res_wt / (tau_v ** 4),
        })

    cub_slope_wt = float(np.polyfit(
        np.log([r["tau"] for r in cub_rows[2:]]),
        np.log([r["defect_wt_fro"] for r in cub_rows[2:]]),
        1,
    )[0])
    cub_slope_st = float(np.polyfit(
        np.log([r["tau"] for r in cub_rows[2:]]),
        np.log([r["defect_st_fro"] for r in cub_rows[2:]]),
        1,
    )[0])
    assert abs(cub_slope_wt - 3.0) < 1e-3
    assert abs(cub_slope_st - 3.0) < 1e-3

    # (e) Non-faithful conditional expectation counterexample on C^2 (diagonal 2x2 matrices):
    #     B = C * I_2, E_nf(diag(x, y)) = diag(x, x). Unital, positive, idempotent, B-bimodular,
    #     yet non-faithful (E_nf(diag(0, 1)) = 0); unitary u = diag(1, -1) lies outside B yet E_nf(u) = I_2 is unitary!
    def ce_nonfaithful_c2(mat):
        return mat[0, 0] * i2

    def ce_faithful_c2(mat):
        return (0.5 * np.trace(mat)) * i2

    u_c2 = np.diag([1.0, -1.0]).astype(np.complex128)
    pos_ker_c2 = np.diag([0.0, 1.0]).astype(np.complex128)
    sample_a = np.diag([2.3, -0.7]).astype(np.complex128)
    sample_b1 = 1.4 * i2
    sample_b2 = -0.6 * i2
    nf_idemp_err = float(norm(ce_nonfaithful_c2(ce_nonfaithful_c2(sample_a)) - ce_nonfaithful_c2(sample_a), ord="fro"))
    nf_bimod_err = float(norm(ce_nonfaithful_c2(sample_b1 @ sample_a @ sample_b2) - sample_b1 @ ce_nonfaithful_c2(sample_a) @ sample_b2, ord="fro"))
    nf_unital_err = float(norm(ce_nonfaithful_c2(i2) - i2, ord="fro"))
    pos_sample_c2 = np.diag([1.7, 0.4]).astype(np.complex128)
    nf_pos_min_eig = float(np.min(np.linalg.eigvalsh(_herm(ce_nonfaithful_c2(pos_sample_c2)))))
    nf_kernel_norm = float(norm(ce_nonfaithful_c2(pos_ker_c2), ord="fro"))
    u_c2_unitary_err = float(norm(u_c2.conj().T @ u_c2 - i2, ord="fro"))
    u_c2_dist_from_b = float(norm(u_c2 - ce_nonfaithful_c2(u_c2), ord="fro"))
    eu_nf = ce_nonfaithful_c2(u_c2)
    eu_nf_unitary_err = float(norm(eu_nf.conj().T @ eu_nf - i2, ord="fro"))
    eu_nf_eq_id_err = float(norm(eu_nf - i2, ord="fro"))
    eu_faith_op_norm = float(norm(ce_faithful_c2(u_c2), ord=2))
    assert nf_idemp_err < 1e-15 and nf_bimod_err < 1e-15 and nf_unital_err < 1e-15 and nf_pos_min_eig > 1.0
    assert nf_kernel_norm < 1e-15 and float(norm(pos_ker_c2, ord="fro")) == 1.0
    assert u_c2_unitary_err < 1e-15 and abs(u_c2_dist_from_b - 2.0) < 1e-15
    assert eu_nf_unitary_err < 1e-15 and eu_nf_eq_id_err < 1e-15
    assert eu_faith_op_norm < 1e-15

    # (f) Two-patch intermediate Pauli counterexample: H_0 = Z, V_A = X, V_B = X + Z.
    #     Neither V_A nor V_B commutes with H_0, yet [H_0, V_B - V_A] = [Z, Z] = 0 forces the
    #     first-order Duhamel defect D_1(s, t) == 0 identically for ALL (s, t), while
    #     [H_A, H_B] = eps^2 * [X, Z] != 0 produces a strictly nonzero O(eps^2) plaquette onset!
    h0_int = sig_z
    va_int = sig_x
    vb_int = sig_x + sig_z
    comm_h0_va_fro = float(norm(h0_int @ va_int - va_int @ h0_int, ord="fro"))
    comm_h0_vb_fro = float(norm(h0_int @ vb_int - vb_int @ h0_int, ord="fro"))
    comm_h0_diff_fro = float(norm(h0_int @ (vb_int - va_int) - (vb_int - va_int) @ h0_int, ord="fro"))
    comm_xz_mat = sig_x @ sig_z - sig_z @ sig_x
    comm_xz_fro = float(norm(comm_xz_mat, ord="fro"))
    assert abs(comm_h0_va_fro - 2.0 * math.sqrt(2.0)) < 1e-14
    assert abs(comm_h0_vb_fro - 2.0 * math.sqrt(2.0)) < 1e-14
    assert comm_h0_diff_fro < 1e-15

    st_probes_int = [(0.65, 0.73), (0.40, 1.10), (1.25, 0.50), (2.10, 1.70)]
    max_d1_int_fro = 0.0
    for s_i, t_i in st_probes_int:
        d1_int_mat = _duhamel_o1(h0_int, va_int, vb_int, s_i, t_i)
        max_d1_int_fro = max(max_d1_int_fro, float(norm(d1_int_mat, ord="fro")))
    assert max_d1_int_fro < 1e-15

    int_eps_list = [1.0e-2, 3.0e-3, 1.0e-3]
    int_rows = []
    max_comm_ab_err = 0.0
    for eps_i in int_eps_list:
        ha_i = h0_int + eps_i * va_int
        hb_i = h0_int + eps_i * vb_int
        comm_ab_i = ha_i @ hb_i - hb_i @ ha_i
        comm_ab_err_i = float(norm(comm_ab_i - (eps_i ** 2) * comm_xz_mat, ord="fro"))
        max_comm_ab_err = max(max_comm_ab_err, comm_ab_err_i)
        assert comm_ab_err_i < 1e-15
        w_int = (
            expm(-1j * t_hol * hb_i)
            @ expm(-1j * s_nonres * ha_i)
            @ expm(1j * t_hol * hb_i)
            @ expm(1j * s_nonres * ha_i)
        )
        dev_int = float(norm(w_int - i2, ord="fro"))
        int_rows.append({
            "eps": eps_i,
            "comm_ha_hb_fro": float(norm(comm_ab_i, ord="fro")),
            "comm_ha_hb_over_eps2": float(norm(comm_ab_i, ord="fro")) / (eps_i ** 2),
            "comm_identity_err": comm_ab_err_i,
            "plaquette_dev_fro": dev_int,
            "plaquette_dev_over_eps2": dev_int / (eps_i ** 2),
        })
    int_o2_slope = float(np.polyfit(
        np.log([r["eps"] for r in int_rows]),
        np.log([r["plaquette_dev_fro"] for r in int_rows]),
        1,
    )[0])
    assert abs(int_o2_slope - 2.0) < 0.01
    assert int_rows[-1]["plaquette_dev_over_eps2"] > 1.0

    return {
        "three_qubit_comm_fro": comm_ac_fro,
        "three_qubit_max_delta_cba": max_3q_defect,
        "three_qubit_rows": three_qubit_rows,
        "eq13_cent_comm_fro": comm_3_fro,
        "eq13_cent_s_2pi_holonomy_err": hol_2pi_err,
        "eq13_cent_s_generic_holonomy_norm": hol_gen_norm,
        "eq14_noncent_resonance": eq14_checks,
        "eq14_t2pi_o3_slope": eq14_t2pi_slope,
        "eq14_nonres_o1_slope": eq14_nr_slope,
        "cyclic_3x3_non_split_dist": non_split_dist,
        "cyclic_3x3_bare_s2_over_s1": bare_s2_over_s1,
        "cyclic_3x3_dressed_s2_over_s1": dressed_s2_over_s1,
        "cyclic_3x3_dress_split_err": dress_split_err,
        "cubic_onset_3x3": {
            "tr_va": tr_va_cub,
            "tr_vc": tr_vc_cub,
            "tr_vc_va": tr_vcva_cub,
            "max_exact_wt_err": max_cub_wt_err,
            "max_exact_st_err": max_cub_st_err,
            "cubic_slope_wt": cub_slope_wt,
            "cubic_slope_st": cub_slope_st,
            "tau_sweep": cub_rows,
        },
        "nonfaithful_c2": {
            "ce_axioms_max_err": max(nf_idemp_err, nf_bimod_err, nf_unital_err),
            "pos_kernel_norm": nf_kernel_norm,
            "u_dist_from_B": u_c2_dist_from_b,
            "eu_nonfaithful_unitary_err": eu_nf_unitary_err,
            "eu_nonfaithful_eq_id_err": eu_nf_eq_id_err,
            "eu_faithful_op_norm": eu_faith_op_norm,
        },
        "two_patch_intermediate_pauli": {
            "comm_h0_va_fro": comm_h0_va_fro,
            "comm_h0_vb_fro": comm_h0_vb_fro,
            "comm_h0_diff_fro": comm_h0_diff_fro,
            "comm_xz_fro": comm_xz_fro,
            "max_duhamel_o1_fro": max_d1_int_fro,
            "max_comm_ha_hb_identity_err": max_comm_ab_err,
            "plaquette_o2_slope": int_o2_slope,
            "eps_sweep": int_rows,
        },
    }


def main():
    print("=== OVERLAP-PROJECTED AMBIENT CONNES 2-COCYCLE & PLAQUETTE OBSTRUCTION ===")
    cocycle = verify_three_patch_cocycle_and_dyson()
    print(f"[PASS] Conditional expectation axioms max err = {cocycle['ce_axioms_max_err']:.2e}")
    print(f"[PASS] Ambient Connes chain rule max err      = {cocycle['max_ambient_chain_err']:.2e}")
    print(f"[PASS] Exact 3-patch 2-cocycle identity err   = {cocycle['max_exact_cocycle_identity_err']:.2e}")
    for row in cocycle["eps_sweep"]:
        print(
            f"  eps={row['eps']:.1e}: ||Delta_cba||={row['defect_norm']:.6e} | "
            f"||Dyson_O2||={row['dyson_o2_norm']:.6e} | res={row['dyson_residual_norm']:.3e} "
            f"(res/eps^3={row['dyson_residual_over_eps3']:.4f}, rel={row['dyson_rel_err']:.2e})"
        )
    print(f"[PASS] Right-ordered Araki-Dyson O(eps^3) residual slope = {cocycle['dyson_o3_slope']:.4f}")
    print(
        f"[PASS] Choi multiplicative-domain vanishing: full={cocycle['choi_full_subalgebra_vanishing_err']:.2e}, "
        f"one-sided={cocycle['choi_onesided_vanishing_err']:.2e}"
    )

    plaq = verify_commutative_record_center_and_plaquette()
    print(
        f"[PASS] Commutative record center invariance: drift=({plaq['record_center_drift_a']:.2e}, "
        f"{plaq['record_center_drift_b']:.2e}), plaq={plaq['record_center_plaquette_err']:.2e} "
        f"(vs non-central={plaq['noncentral_plaquette_norm']:.4f})"
    )
    print(
        f"[PASS] 2-patch plaquette slopes: centralizer dev={plaq['centralizer_dev_slope']:.4f}, "
        f"BCH residual={plaq['centralizer_bch_o3_slope']:.4f}; "
        f"non-centralizer dev={plaq['noncentralizer_dev_slope']:.4f}, "
        f"Duhamel O(eps^2) residual={plaq['noncentralizer_duhamel_o2_slope']:.4f}"
    )

    cb = verify_converse_boundary_counterexamples()
    print(
        f"[PASS] Remark 1 3-qubit witness (V_c=Z ox I ox Z, eps=1): ||[V_a,V_c]||_F={cb['three_qubit_comm_fro']:.6f} (=4*sqrt(2)), "
        f"max ||Delta_cba||={cb['three_qubit_max_delta_cba']:.2e}, ||E(u_s^ba)||_op={cb['three_qubit_rows'][1]['op_norm_E_u_ba']:.6f} < 1"
    )
    print(
        f"[PASS] Eq.(13) centralizer accidental eps=1 check (3x3): ||W_cent(2pi,t)-I_3||={cb['eq13_cent_s_2pi_holonomy_err']:.2e} "
        f"(vs generic s=0.65: {cb['eq13_cent_s_generic_holonomy_norm']:.4f}, ||[V_A,V_B]||_F={cb['eq13_cent_comm_fro']:.4f})"
    )
    e1 = cb["eq14_noncent_resonance"]["eps_1p0"]
    e01 = cb["eq14_noncent_resonance"]["eps_0p1"]
    print(
        f"[PASS] Eq.(14) non-centralizer symmetric resonance (Delta_omega=1): "
        f"eps=1.0: s=2pi ||W-I||={e1['s2pi_plaquette_err']:.2e} (||eps*D1||={e1['s2pi_duhamel_o1_err']:.2e}), "
        f"t=2pi ||eps*D1||={e1['t2pi_duhamel_o1_err']:.2e} (||W-I||_O3={e1['t2pi_plaquette_o3_norm']:.4f}, swapped={e1['t2pi_swapped_plaquette_err']:.2e}), "
        f"nonres(0.65,0.73) ||W-I||={e1['nonres_plaquette_norm']:.6f}"
    )
    print(
        f"[PASS] Eq.(14) non-centralizer symmetric resonance (eps=0.1): "
        f"s=2pi ||W-I||={e01['s2pi_plaquette_err']:.2e} (||eps*D1||={e01['s2pi_duhamel_o1_err']:.2e}), "
        f"t=2pi ||eps*D1||={e01['t2pi_duhamel_o1_err']:.2e} (||W-I||_O3={e01['t2pi_plaquette_o3_norm']:.6f}, swapped={e01['t2pi_swapped_plaquette_err']:.2e}), "
        f"nonres(0.65,0.73) ||W-I||={e01['nonres_plaquette_norm']:.6f} | slopes: t=2pi {cb['eq14_t2pi_o3_slope']:.4f} vs nonres {cb['eq14_nonres_o1_slope']:.4f}"
    )
    print(
        f"[PASS] 3x3 cyclic-permutation witness at H_0=0: non_split_dist={cb['cyclic_3x3_non_split_dist']:.4f}, "
        f"bare s2/s1={cb['cyclic_3x3_bare_s2_over_s1']:.6f} -> dressed s2/s1={cb['cyclic_3x3_dressed_s2_over_s1']:.2e}"
    )
    cub = cb["cubic_onset_3x3"]
    print(
        f"[PASS] 3x3 diagonal cubic-onset witness (tr3(V_a)=tr3(V_c)=tr3(V_c V_a)=0 => O(eps^2)=0): "
        f"exact closed-form err (wt={cub['max_exact_wt_err']:.2e}, st={cub['max_exact_st_err']:.2e}), "
        f"cubic slope=(wt:{cub['cubic_slope_wt']:.6f}, st:{cub['cubic_slope_st']:.6f}), "
        f"|Delta(tau=0.5)|={cub['tau_sweep'][0]['defect_wt_fro']:.6e} != 0"
    )
    nf_c2 = cb["nonfaithful_c2"]
    print(
        f"[PASS] Non-faithful expectation on C^2 (E(x,y)=(x,x), u=(1,-1) not in B): "
        f"E(0,1)={nf_c2['pos_kernel_norm']:.1e}, ||u-E(u)||_F={nf_c2['u_dist_from_B']:.4f} > 0, "
        f"||E(u)^*E(u)-I||_F={nf_c2['eu_nonfaithful_unitary_err']:.1e} (vs faithful ||E_f(u)||_op={nf_c2['eu_faithful_op_norm']:.1e})"
    )
    tp_int = cb["two_patch_intermediate_pauli"]
    print(
        f"[PASS] Two-patch intermediate Pauli counterexample (H_0=Z, V_A=X, V_B=X+Z): "
        f"||[H_0,V_A]||_F={tp_int['comm_h0_va_fro']:.4f}, ||[H_0,V_B]||_F={tp_int['comm_h0_vb_fro']:.4f} > 0, "
        f"||[H_0,V_B-V_A]||_F={tp_int['comm_h0_diff_fro']:.1e} => max ||D_1(s,t)||_F={tp_int['max_duhamel_o1_fro']:.2e} (<1e-15), "
        f"||[H_A,H_B]-eps^2[X,Z]||_F<={tp_int['max_comm_ha_hb_identity_err']:.2e}, "
        f"O(eps^2) plaquette slope={tp_int['plaquette_o2_slope']:.6f} (||W-I||/eps^2={tp_int['eps_sweep'][-1]['plaquette_dev_over_eps2']:.6f})"
    )

    summary = {
        "script": "verify_overlap_cocycle_weyl_obstruction.py",
        "three_patch_cocycle": cocycle,
        "record_center_and_plaquette": plaq,
        "converse_boundary_witnesses": cb,
        "all_checks_passed": bool(
            cocycle["max_ambient_chain_err"] < 1e-13
            and cocycle["max_exact_cocycle_identity_err"] < 1e-14
            and abs(cocycle["dyson_o3_slope"] - 3.0) < 0.05
            and cocycle["choi_full_subalgebra_vanishing_err"] < 1e-14
            and plaq["record_center_plaquette_err"] < 1e-13
            and abs(plaq["centralizer_bch_o3_slope"] - 3.0) < 0.05
            and abs(plaq["noncentralizer_dev_slope"] - 1.0) < 0.05
            and abs(plaq["noncentralizer_duhamel_o2_slope"] - 2.0) < 0.05
            and cb["three_qubit_max_delta_cba"] < 1e-14
            and cb["eq13_cent_s_2pi_holonomy_err"] < 1e-14
            and e1["s2pi_plaquette_err"] < 1e-14
            and e1["t2pi_duhamel_o1_err"] < 1e-15
            and e1["t2pi_swapped_plaquette_err"] < 1e-14
            and e01["s2pi_plaquette_err"] < 1e-14
            and e01["t2pi_duhamel_o1_err"] < 1e-15
            and e01["t2pi_swapped_plaquette_err"] < 1e-14
            and abs(cb["eq14_t2pi_o3_slope"] - 3.0) < 0.02
            and abs(cb["eq14_nonres_o1_slope"] - 1.0) < 0.02
            and cb["cyclic_3x3_dressed_s2_over_s1"] < 1e-15
            and cub["max_exact_wt_err"] < 1e-14
            and cub["max_exact_st_err"] < 1e-14
            and abs(cub["cubic_slope_wt"] - 3.0) < 1e-3
            and abs(cub["cubic_slope_st"] - 3.0) < 1e-3
            and nf_c2["eu_nonfaithful_unitary_err"] < 1e-15
            and nf_c2["eu_faithful_op_norm"] < 1e-15
            and tp_int["comm_h0_va_fro"] > 2.0
            and tp_int["comm_h0_vb_fro"] > 2.0
            and tp_int["comm_h0_diff_fro"] < 1e-15
            and tp_int["max_duhamel_o1_fro"] < 1e-15
            and tp_int["max_comm_ha_hb_identity_err"] < 1e-15
            and abs(tp_int["plaquette_o2_slope"] - 2.0) < 0.01
        ),
    }
    print("JSON_SUMMARY_START")
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=True))
    print("JSON_SUMMARY_END")


if __name__ == "__main__":
    main()
