#!/usr/bin/env python3
"""
Paper 8 — Module 1 (`mod1_multiprobe_qrf_clock.py`):
Multi-Probe SU(N) Intersubjective CPL Rigidity, K>=3 Kruskal Rigidity,
Non-Abelian SU(3) Intertwiner Obstruction with Exact O_TT / O_DD / O_TD / O_comm Bilocal Operators,
Effective SU(2)/SU(3)-Gauged Neutral-Adjoint-Messenger Singlet Infaller-A Sweeps,
ADM / Quadratic Recoil Clock Dressing & Finite-Horizon Cesaro Pareto Frontier,
Gisin Nonlinear Signaling Boundary, Phenomenological Unitary Partial-SWAP Merger Toy Channel,
and Finite-Region / Type II_1 State-Count Finiteness Check.

Deterministic single-thread CPU suite (OMP_NUM_THREADS=1, zero warnings under -W error).
"""

import json
import math
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import minimize

I2 = np.eye(2, dtype=complex)
SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
SY = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
I4 = np.eye(4, dtype=complex)


def herm(A):
    return 0.5 * (A + A.conj().T)


def kron_list(mats):
    res = np.array([[1.0 + 0.0j]])
    for m in mats:
        res = np.kron(res, m)
    return res


def tangent_basis_u_mod_t(d):
    """Orthonormal real basis of off-diagonal Hermitian d x d matrices (u(d) / t^d)."""
    basis = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for i in range(d):
        for j in range(i + 1, d):
            H_re = np.zeros((d, d), dtype=complex)
            H_re[i, j] = inv_rt2
            H_re[j, i] = inv_rt2
            basis.append(H_re)
            H_im = np.zeros((d, d), dtype=complex)
            H_im[i, j] = -1j * inv_rt2
            H_im[j, i] = 1j * inv_rt2
            basis.append(H_im)
    return basis


def choi_of_kraus(K_list):
    """Choi matrix sum_a |K_a>><<K_a| (column-stacking convention)."""
    d_out, d_in = K_list[0].shape
    J = np.zeros((d_out * d_in, d_out * d_in), dtype=complex)
    for K in K_list:
        v = K.reshape(-1, order="F")
        J += np.outer(v, v.conj())
    return herm(J)


def fd_grad_hess(fn, n_par, h1=1e-4, h2=5e-5):
    """Exact 2nd-order central finite-difference gradient & Hessian with h1/h2 stability check."""
    def build(h):
        f0 = fn(np.zeros(n_par))
        gr = np.zeros(n_par)
        Hm = np.zeros((n_par, n_par))
        for i in range(n_par):
            ei = np.zeros(n_par); ei[i] = h
            fp = fn(ei); fm = fn(-ei)
            gr[i] = (fp - fm) / (2.0 * h)
            Hm[i, i] = (fp - 2.0 * f0 + fm) / (h * h)
        for i in range(n_par):
            for j in range(i + 1, n_par):
                epp = np.zeros(n_par); epp[i] = h; epp[j] = h
                epm = np.zeros(n_par); epm[i] = h; epm[j] = -h
                emp = np.zeros(n_par); emp[i] = -h; emp[j] = h
                emm = np.zeros(n_par); emm[i] = -h; emm[j] = -h
                Hm[i, j] = Hm[j, i] = (fn(epp) - fn(epm) - fn(emp) + fn(emm)) / (4.0 * h * h)
        return float(f0), gr, 0.5 * (Hm + Hm.T)

    f0, gr1, H1 = build(h1)
    _, _, H2 = build(h2)
    ev1 = eigh(H1, eigvals_only=True)
    ev2 = eigh(H2, eigvals_only=True)
    return {
        "f0": f0,
        "tangent_dim": n_par,
        "grad_norm": float(np.linalg.norm(gr1)),
        "hessian_eigs": [float(x) for x in ev1],
        "min_hessian_eig": float(np.min(ev1)),
        "nullspace_dim_moduli": int(np.sum(np.abs(ev1) < 1e-6)),
        "hessian_eig_stability_h1_h2": float(np.max(np.abs(ev1 - ev2))),
    }


def multiprobe_simultaneous_defect(V_iso, d_S, d_B1, d_B2, U1, U2):
    V4 = V_iso.reshape(d_S, d_B1, d_B2, d_S)
    Vt = np.einsum("bx,cy,sbci->sxyi", U1.conj(), U2.conj(), V4, optimize=True)
    Vt_diag = np.diagonal(Vt, axis1=1, axis2=2)
    E_agree = herm(np.einsum("six,sjx->ij", Vt_diag.conj(), Vt_diag, optimize=True))
    E_dis = herm(np.eye(d_S, dtype=complex) - E_agree)
    delta_avg = float(np.real(np.trace(E_dis)) / d_S)
    delta_max = float(np.max(eigh(E_dis, eigvals_only=True)))
    return delta_avg, delta_max, E_dis


def multiprobe_sequential_defect(V1_iso, V2_iso, d_S, d_B, U1, U2):
    V1t = np.einsum("bx,sbi->sxi", U1.conj(), V1_iso.reshape(d_S, d_B, d_S), optimize=True)
    V2t = np.einsum("by,sbi->syi", U2.conj(), V2_iso.reshape(d_S, d_B, d_S), optimize=True)
    E_agree = np.zeros((d_S, d_S), dtype=complex)
    for x in range(d_B):
        K1x = V1t[:, x, :]
        K2x = V2t[:, x, :]
        F2x = K2x.conj().T @ K2x
        E_agree += K1x.conj().T @ F2x @ K1x
    E_dis = herm(np.eye(d_S, dtype=complex) - herm(E_agree))
    delta_avg = float(np.real(np.trace(E_dis)) / d_S)
    delta_max = float(np.max(eigh(E_dis, eigvals_only=True)))
    return delta_avg, delta_max


def compute_hessian_and_moduli(fn_u1u2, d_B, U1_star, U2_star, symmetric_s2=False, h1=1e-4, h2=5e-5):
    basis = tangent_basis_u_mod_t(d_B)
    nb = len(basis)
    n_par = nb if symmetric_s2 else 2 * nb

    def eval_theta(theta):
        if symmetric_s2:
            H = sum(theta[k] * basis[k] for k in range(nb))
            U = U1_star @ expm(1j * H)
            return fn_u1u2(U, U)
        H1 = sum(theta[k] * basis[k] for k in range(nb))
        H2 = sum(theta[nb + k] * basis[k] for k in range(nb))
        return fn_u1u2(U1_star @ expm(1j * H1), U2_star @ expm(1j * H2))

    return fd_grad_hess(eval_theta, n_par, h1=h1, h2=h2)


def optimize_unitaries(fn_u1u2, d_B, symmetric_s2=False, n_starts=6, seed=20261204):
    basis = tangent_basis_u_mod_t(d_B)
    nb = len(basis)
    n_par = nb if symmetric_s2 else 2 * nb
    rng = np.random.default_rng(seed)

    def params_to_U(theta):
        if symmetric_s2:
            H = sum(theta[k] * basis[k] for k in range(nb))
            U = expm(1j * H)
            return U, U
        H1 = sum(theta[k] * basis[k] for k in range(nb))
        H2 = sum(theta[nb + k] * basis[k] for k in range(nb))
        return expm(1j * H1), expm(1j * H2)

    def obj(theta):
        U1, U2 = params_to_U(theta)
        return fn_u1u2(U1, U2)

    best_val = math.inf
    best_U = (np.eye(d_B, dtype=complex), np.eye(d_B, dtype=complex))
    starts = [np.zeros(n_par)] + [rng.uniform(-1.2, 1.2, size=n_par) for _ in range(n_starts - 1)]
    for x0 in starts:
        res = minimize(obj, x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 200})
        if res.fun < best_val:
            best_val = float(res.fun)
            best_U = params_to_U(res.x)
    return best_val, best_U[0], best_U[1]


# =============================================================================
# 1.1: Single-observer output-commutant Kraus moduli baseline
# =============================================================================
def audit_baseline_cpl_rigidity():
    results = {}
    for r in [2, 3]:
        if r == 2:
            eta = 0.6
            K_base = [
                math.sqrt(0.5 * (1.0 + eta)) * I2,
                math.sqrt(0.5 * (1.0 - eta)) * SZ,
            ]
            H_sys = 0.5 * SZ
        else:
            H_sys = np.diag([1.0, 0.0, -1.0]).astype(complex)
            D0 = np.eye(3, dtype=complex)
            D1 = np.diag([1.0, -1.0, 0.0]).astype(complex)
            D2 = np.diag([1.0, 1.0, -2.0]).astype(complex) / math.sqrt(3.0)
            w = np.array([0.5, 0.3, 0.2])
            K_raw = [math.sqrt(w[0]) * D0, math.sqrt(w[1]) * D1, math.sqrt(w[2]) * D2]
            S_op = sum(K.conj().T @ K for K in K_raw)
            ev, Uv = eigh(S_op)
            S_inv_sqrt = Uv @ np.diag(1.0 / np.sqrt(ev)) @ Uv.conj().T
            K_base = [K @ S_inv_sqrt for K in K_raw]

        d_s = K_base[0].shape[0]
        J_L1_base = choi_of_kraus(K_base)

        def inst_vec(U_mat):
            Kp = [sum(U_mat[x, y] * K_base[y] for y in range(r)) for x in range(r)]
            vecs = []
            for Kx in Kp:
                Jx = choi_of_kraus([Kx])
                vecs.append(np.concatenate([np.real(Jx).ravel(), np.imag(Jx).ravel()]))
            return np.concatenate(vecs), Kp

        basis = tangent_basis_u_mod_t(r)
        assert len(basis) == r * (r - 1)
        eps = 1e-6
        J_cols = []
        max_L1_err = 0.0
        max_mod_err = 0.0
        U_mod_t = expm(-1j * 0.73 * H_sys)

        for H_dir in basis:
            vp, _ = inst_vec(expm(1j * eps * H_dir))
            vm, _ = inst_vec(expm(-1j * eps * H_dir))
            J_cols.append((vp - vm) / (2.0 * eps))
            _, K_fin = inst_vec(expm(1j * 0.37 * H_dir))
            max_L1_err = max(max_L1_err, float(np.linalg.norm(choi_of_kraus(K_fin) - J_L1_base, ord="fro")))
            for Kx in K_fin:
                max_mod_err = max(max_mod_err, float(np.linalg.norm(U_mod_t @ Kx @ U_mod_t.conj().T - Kx, ord="fro")))

        svals = np.linalg.svd(np.column_stack(J_cols), compute_uv=False)
        num_rank = int(np.sum(svals > 1e-6))
        eps2 = 5e-6
        J_cols_2 = [(inst_vec(expm(1j * eps2 * H))[0] - inst_vec(expm(-1j * eps2 * H))[0]) / (2.0 * eps2) for H in basis]
        svals_2 = np.linalg.svd(np.column_stack(J_cols_2), compute_uv=False)
        jac_stability = float(np.max(np.abs(svals - svals_2)))

        assert num_rank == r * (r - 1) and max_L1_err < 1e-13 and max_mod_err < 1e-13
        results[f"kraus_rank_{r}"] = {
            "d_S": d_s,
            "kraus_rank": r,
            "expected_moduli_dim": r * (r - 1),
            "computed_moduli_dim": num_rank,
            "min_nonzero_sval": float(np.min(svals)),
            "jac_sval_stability": jac_stability,
            "max_layer1_residual": max_L1_err,
            "max_modular_omega0_residual": max_mod_err,
        }
    return results


# =============================================================================
# 1.2: Multi-probe S (x) B1 (x) B2 benchmarks (QND, trivial POVM, SU(2) Gr(2,4), macro-shell)
# =============================================================================
def audit_multiprobe_benchmark():
    out = {}
    qnd_res = {}
    for label, angle in [("ideal_sbs", 0.5 * math.pi), ("noisy_finite_coupling", 0.35 * math.pi)]:
        H_tot = 0.5 * angle * (kron_list([SZ, SX, I2]) + kron_list([SZ, I2, SX]))
        U_tot = expm(-1j * H_tot)
        ket00 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
        V_iso = np.column_stack([U_tot @ np.kron(I2[:, s], ket00) for s in range(2)])
        assert float(np.linalg.norm(V_iso.conj().T @ V_iso - I2)) < 1e-13
        U_1 = expm(-1j * 0.5 * angle * np.kron(SZ, SX))
        V1_iso = np.column_stack([U_1 @ np.kron(I2[:, s], np.array([1.0, 0.0], dtype=complex)) for s in range(2)])

        fn_sim = lambda u1, u2: multiprobe_simultaneous_defect(V_iso, 2, 2, 2, u1, u2)[0]
        fn_seq = lambda u1, u2: multiprobe_sequential_defect(V1_iso, V1_iso, 2, 2, u1, u2)[0]
        fn_both = lambda u1, u2: fn_sim(u1, u2) + fn_seq(u1, u2)

        _, U1_opt, U2_opt = optimize_unitaries(fn_both, 2, symmetric_s2=False, n_starts=6)
        d_sim_avg, d_sim_max, _ = multiprobe_simultaneous_defect(V_iso, 2, 2, 2, U1_opt, U2_opt)
        d_seq_avg, d_seq_max = multiprobe_sequential_defect(V1_iso, V1_iso, 2, 2, U1_opt, U2_opt)
        hess_full = compute_hessian_and_moduli(fn_both, 2, U1_opt, U2_opt, symmetric_s2=False)
        hess_s2 = compute_hessian_and_moduli(fn_both, 2, U1_opt, U2_opt, symmetric_s2=True)
        qnd_res[label] = {
            "angle": angle,
            "delta_sim_avg": d_sim_avg,
            "delta_sim_max": d_sim_max,
            "delta_seq_avg": d_seq_avg,
            "delta_seq_max": d_seq_max,
            "hessian_full_u2x2": hess_full,
            "hessian_s2_diag": hess_s2,
        }
    out["qnd_nondegenerate_broadcasting"] = qnd_res

    # Unbalanced trivial POVM collapse
    angle_n = 0.35 * math.pi
    U_tot_n = expm(-1j * 0.5 * angle_n * (kron_list([SZ, SX, I2]) + kron_list([SZ, I2, SX])))
    ket00 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    V_n = np.column_stack([U_tot_n @ np.kron(I2[:, s], ket00) for s in range(2)])
    U_sy = np.array([[1.0, 1.0], [1j, -1j]], dtype=complex) / math.sqrt(2.0)
    P0 = np.outer(U_sy[:, 0], U_sy[:, 0].conj())
    P1 = np.outer(U_sy[:, 1], U_sy[:, 1].conj())
    unbal_curve = []
    for alpha in [0.0, 0.25, 0.5, 0.75, 1.0]:
        M0 = (1.0 - alpha) * P0 + alpha * I2
        M1 = (1.0 - alpha) * P1
        E01 = V_n.conj().T @ kron_list([I2, M0, M1]) @ V_n
        E10 = V_n.conj().T @ kron_list([I2, M1, M0]) @ V_n
        E0_marg = V_n.conj().T @ kron_list([I2, M0, I2]) @ V_n
        ev0 = eigh(herm(E0_marg), eigvals_only=True)
        unbal_curve.append({
            "alpha": alpha,
            "delta_inter_avg": float(np.real(np.trace(E01 + E10)) / 2.0),
            "state_discrimination_norm": float(ev0[-1] - ev0[0]),
        })
    out["unbalanced_trivial_povm_collapse"] = unbal_curve

    # SU(2)-isotropic Gr(2,4) continuous moduli counterexample
    singlet = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    T_plus = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    T_zero = np.array([0.0, 1.0, 1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    T_minus = np.array([0.0, 0.0, 0.0, 1.0], dtype=complex)
    sigs = [SX, SY, SZ]
    d_vec = [0.5 * (np.kron(s, I2) - np.kron(I2, s)) for s in sigs]
    J_vec = [0.5 * (np.kron(s, I2) + np.kron(I2, s)) for s in sigs]
    H_dip_1 = sum(kron_list([sigs[i], d_vec[i], I4]) for i in range(3))
    H_dip_2 = sum(kron_list([sigs[i], I4, d_vec[i]]) for i in range(3))
    g_iso = 0.50
    U_iso_tot = expm(-1j * g_iso * (H_dip_1 + H_dip_2))
    su2_inv_err = max(
        float(np.linalg.norm(
            U_iso_tot @ (kron_list([0.5 * sigs[i], I4, I4]) + kron_list([I2, J_vec[i], I4]) + kron_list([I2, I4, J_vec[i]]))
            - (kron_list([0.5 * sigs[i], I4, I4]) + kron_list([I2, J_vec[i], I4]) + kron_list([I2, I4, J_vec[i]])) @ U_iso_tot,
            ord="fro"
        ))
        for i in range(3)
    )
    assert su2_inv_err < 1e-13

    sing_pair = np.kron(singlet, singlet)
    V_iso_su2 = np.column_stack([U_iso_tot @ np.kron(I2[:, s], sing_pair) for s in range(2)])
    V_iso_4 = V_iso_su2.reshape(2, 4, 4, 2)
    U_seq_1 = expm(-1j * g_iso * sum(np.kron(sigs[i], d_vec[i]) for i in range(3)))
    V_seq_su2 = np.column_stack([U_seq_1 @ np.kron(I2[:, s], singlet) for s in range(2)])
    V1_3 = V_seq_su2.reshape(2, 4, 2)

    psi_p0 = (singlet - 1j * T_zero) / math.sqrt(2.0)
    psi_m0 = (singlet + 1j * T_zero) / math.sqrt(2.0)
    chi_p0 = (T_plus + T_minus) / math.sqrt(2.0)
    chi_m0 = (T_plus - T_minus) / math.sqrt(2.0)
    U_gr_base = np.column_stack([psi_p0, chi_p0, psi_m0, chi_m0])
    P_gr24 = np.diag([1.0, 1.0, 0.0, 0.0]).astype(complex)

    gr24_basis = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for i in [0, 1]:
        for j in [2, 3]:
            H1 = np.zeros((4, 4), dtype=complex); H1[i, j] = inv_rt2; H1[j, i] = inv_rt2
            H2 = np.zeros((4, 4), dtype=complex); H2[i, j] = -1j * inv_rt2; H2[j, i] = 1j * inv_rt2
            gr24_basis.extend([H1, H2])

    def sim_defect_gr24(Mp1, Mp2):
        Mm1, Mm2 = I4 - Mp1, I4 - Mp2
        E_pp = np.einsum("sbci,bB,cC,sBCj->ij", V_iso_4.conj(), Mp1, Mp2, V_iso_4, optimize=True)
        E_mm = np.einsum("sbci,bB,cC,sBCj->ij", V_iso_4.conj(), Mm1, Mm2, V_iso_4, optimize=True)
        E_dis = herm(I2 - E_pp - E_mm)
        return float(np.real(np.trace(E_dis)) / 2.0), float(np.max(eigh(E_dis, eigvals_only=True)))

    def eval_su2_orbit_point(theta, phi, gamma=0.0):
        R = expm(-1j * phi * J_vec[2]) @ expm(-1j * theta * J_vec[1]) @ expm(-1j * gamma * J_vec[2])
        U_r = R @ U_gr_base
        Mp = herm(U_r @ P_gr24 @ U_r.conj().T)
        Mm = herm(I4 - Mp)
        d_sim, d_sim_max = sim_defect_gr24(Mp, Mp)
        K_p_list = [np.einsum("b,sbi->si", U_r[:, idx].conj(), V1_3) for idx in [0, 1]]
        K_m_list = [np.einsum("b,sbi->si", U_r[:, idx].conj(), V1_3) for idx in [2, 3]]
        J_Ip = choi_of_kraus(K_p_list)
        J_L1 = J_Ip + choi_of_kraus(K_m_list)
        F_p = V_seq_su2.conj().T @ np.kron(I2, Mp) @ V_seq_su2
        F_m = V_seq_su2.conj().T @ np.kron(I2, Mm) @ V_seq_su2
        E_seq_agree = sum(K.conj().T @ F_p @ K for K in K_p_list) + sum(K.conj().T @ F_m @ K for K in K_m_list)
        d_seq = float(np.real(np.trace(I2 - E_seq_agree)) / 2.0)
        E0_marg = herm(V_iso_su2.conj().T @ kron_list([I2, Mp, I4]) @ V_iso_su2)
        ev_m = eigh(E0_marg, eigvals_only=True)
        return d_sim, d_sim_max, d_seq, J_L1, J_Ip, float(ev_m[-1] - ev_m[0])

    ref_dsim, ref_dmax, ref_dseq, ref_JL1, ref_JIp, ref_disc = eval_su2_orbit_point(0.0, 0.0, 0.0)
    rng_gr = np.random.default_rng(20261204)
    bfgs_best = math.inf
    for _ in range(8):
        x0 = rng_gr.uniform(-1.0, 1.0, size=8)
        def gr_obj(th):
            U = expm(1j * sum(th[k] * gr24_basis[k] for k in range(8)))
            Mp = herm(U @ P_gr24 @ U.conj().T)
            return sim_defect_gr24(Mp, Mp)[0]
        r_g = minimize(gr_obj, x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 200})
        bfgs_best = min(bfgs_best, float(r_g.fun))
    assert abs(bfgs_best - ref_dsim) < 1e-8

    max_dsim_var = 0.0; max_dseq_var = 0.0; max_L1_var = 0.0; max_inst_dist = 0.0
    for th, ph, ga in [(0.5 * math.pi, 0.0, 0.0), (0.5 * math.pi, 0.5 * math.pi, 0.0), (0.7, 1.1, 0.3), (1.9, 2.4, 0.8), (2.5, 4.1, 1.2)]:
        ds, _, dq, jl1, jip, _ = eval_su2_orbit_point(th, ph, ga)
        max_dsim_var = max(max_dsim_var, abs(ds - ref_dsim))
        max_dseq_var = max(max_dseq_var, abs(dq - ref_dseq))
        max_L1_var = max(max_L1_var, float(np.linalg.norm(jl1 - ref_JL1, ord="fro")))
        max_inst_dist = max(max_inst_dist, float(np.linalg.norm(jip - ref_JIp, ord="fro")))

    def fn_gr_s2(th):
        U = U_gr_base @ expm(1j * sum(th[k] * gr24_basis[k] for k in range(8)))
        Mp = herm(U @ P_gr24 @ U.conj().T)
        return sim_defect_gr24(Mp, Mp)[0]

    def fn_gr_full(th):
        U1 = U_gr_base @ expm(1j * sum(th[k] * gr24_basis[k] for k in range(8)))
        U2 = U_gr_base @ expm(1j * sum(th[8 + k] * gr24_basis[k] for k in range(8)))
        return sim_defect_gr24(herm(U1 @ P_gr24 @ U1.conj().T), herm(U2 @ P_gr24 @ U2.conj().T))[0]

    hess_iso_s2 = fd_grad_hess(fn_gr_s2, 8)
    hess_iso_full = fd_grad_hess(fn_gr_full, 16)
    assert ref_dsim < 0.26 and ref_disc > 0.35
    assert max_dsim_var < 1e-13 and max_dseq_var < 1e-13 and max_L1_var < 1e-13 and max_inst_dist > 0.30
    assert hess_iso_s2["min_hessian_eig"] > -1e-7 and hess_iso_s2["nullspace_dim_moduli"] == 3
    assert hess_iso_full["min_hessian_eig"] > -1e-7 and hess_iso_full["nullspace_dim_moduli"] == 4

    out["su2_isotropic_continuous_counterexample"] = {
        "g_iso": g_iso,
        "su2_invariance_err": su2_inv_err,
        "global_opt_gr24_bfgs_check": bfgs_best,
        "delta_sim_avg": ref_dsim,
        "delta_sim_max": ref_dmax,
        "delta_seq_avg": ref_dseq,
        "marginal_state_discrimination_norm": ref_disc,
        "orbit_max_delta_sim_variation": max_dsim_var,
        "orbit_max_delta_seq_variation": max_dseq_var,
        "orbit_max_layer1_variation": max_L1_var,
        "orbit_max_layer2_instrument_choi_distance": max_inst_dist,
        "hessian_full_gr24xgr24": hess_iso_full,
        "hessian_s2_diag_gr24": hess_iso_s2,
    }

    # Unified degenerate BH macro-shell Stinespring model (dim 32)
    theta_mic = math.acos(math.sqrt(0.7))
    H_bh_unified = (
        theta_mic * kron_list([I2, SZ, SX, I2, I2])
        + 0.25 * math.pi * (kron_list([SZ, I2, I2, SX, I2]) + kron_list([SZ, I2, I2, I2, SX]))
    )
    U_bh_unified = expm(-1j * H_bh_unified)
    ket000 = np.zeros(8, dtype=complex); ket000[0] = 1.0
    V_bh = np.column_stack([U_bh_unified @ np.kron(I4[:, s], ket000) for s in range(4)])
    assert float(np.linalg.norm(V_bh.conj().T @ V_bh - I4)) < 1e-13
    V_bh_4 = V_bh.reshape(8, 2, 2, 4)

    def fn_mac(u1, u2):
        Vt = np.einsum("bx,cy,sbci->sxyi", u1.conj(), u2.conj(), V_bh_4, optimize=True)
        Vt_d = np.diagonal(Vt, axis1=1, axis2=2)
        E_ag = herm(np.einsum("six,sjx->ij", Vt_d.conj(), Vt_d, optimize=True))
        return float(np.real(np.trace(I4 - E_ag)) / 4.0)

    val_mac, U1_m, U2_m = optimize_unitaries(fn_mac, 2, symmetric_s2=False, n_starts=6)
    hess_mac = compute_hessian_and_moduli(fn_mac, 2, U1_m, U2_m, symmetric_s2=False)

    V_bh_5 = V_bh.reshape(4, 2, 2, 2, 4)
    Vt_mac = np.einsum("bx,cy,sebci->sexyi", U_sy.conj(), U_sy.conj(), V_bh_5, optimize=True)
    assert float(np.linalg.norm(Vt_mac[:, :, 0, 1, :])) < 1e-13
    K_branch = [[Vt_mac[:, e, m_idx, m_idx, :] for e in range(2)] for m_idx in range(2)]
    J_L1_bh = choi_of_kraus(K_branch[0] + K_branch[1])
    J_mac0_base = choi_of_kraus(K_branch[0])
    J_mac1_base = choi_of_kraus(K_branch[1])
    basis_2 = tangent_basis_u_mod_t(2)

    def micro_exact_L1_vec(th):
        U0 = expm(1j * (th[0] * basis_2[0] + th[1] * basis_2[1]))
        U1 = expm(1j * (th[2] * basis_2[0] + th[3] * basis_2[1]))
        Ks = [sum(Um[a, b] * K_branch[m_idx][b] for b in range(2)) for m_idx, Um in [(0, U0), (1, U1)] for a in range(2)]
        vecs = [np.concatenate([np.real(choi_of_kraus([K])).ravel(), np.imag(choi_of_kraus([K])).ravel()]) for K in Ks]
        return np.concatenate(vecs), Ks

    eps_m = 1e-6
    J_exact_cols = []
    max_exact_L1_err = 0.0; max_macro_branch_err = 0.0
    for k in range(4):
        e = np.zeros(4); e[k] = eps_m
        J_exact_cols.append((micro_exact_L1_vec(e)[0] - micro_exact_L1_vec(-e)[0]) / (2.0 * eps_m))
        ef = np.zeros(4); ef[k] = 0.41
        _, Ks_f = micro_exact_L1_vec(ef)
        max_exact_L1_err = max(max_exact_L1_err, float(np.linalg.norm(choi_of_kraus(Ks_f) - J_L1_bh, ord="fro")))
        max_macro_branch_err = max(
            max_macro_branch_err,
            float(np.linalg.norm(choi_of_kraus(Ks_f[:2]) - J_mac0_base, ord="fro")),
            float(np.linalg.norm(choi_of_kraus(Ks_f[2:]) - J_mac1_base, ord="fro")),
        )
    svals_micro = np.linalg.svd(np.column_stack(J_exact_cols), compute_uv=False)
    micro_moduli_dim = int(np.sum(svals_micro > 1e-6))
    assert val_mac < 1e-13 and hess_mac["nullspace_dim_moduli"] == 0
    assert max_exact_L1_err < 1e-13 and max_macro_branch_err < 1e-13 and micro_moduli_dim == 4

    out["degenerate_bh_macroshell"] = {
        "unified_stinespring_dim": 32,
        "macro_delta_sim_avg": val_mac,
        "macro_hessian_full": hess_mac,
        "micro_refinement_moduli_dim": micro_moduli_dim,
        "micro_refinement_min_sval": float(np.min(svals_micro)),
        "micro_refinement_max_layer1_residual": max_exact_L1_err,
        "micro_refinement_max_macro_branch_residual": max_macro_branch_err,
    }
    return out


# =============================================================================
# 1.3 & 1.4 & 1.5: Effective SU(2) & SU(3) Neutral-Adjoint-Messenger Singlet Models
# =============================================================================
def build_su_nc_structure_constants(N_c):
    gens = []
    for i in range(N_c):
        for j in range(i + 1, N_c):
            M_re = np.zeros((N_c, N_c), dtype=complex); M_re[i, j] = 0.5; M_re[j, i] = 0.5
            gens.append(M_re)
            M_im = np.zeros((N_c, N_c), dtype=complex); M_im[i, j] = -0.5j; M_im[j, i] = 0.5j
            gens.append(M_im)
    for k in range(1, N_c):
        D = np.zeros((N_c, N_c), dtype=complex)
        val = 1.0 / math.sqrt(2.0 * k * (k + 1))
        for j in range(k):
            D[j, j] = val
        D[k, k] = -k * val
        gens.append(D)
    d_adj = N_c * N_c - 1
    f = np.zeros((d_adj, d_adj, d_adj), dtype=float)
    d = np.zeros((d_adj, d_adj, d_adj), dtype=float)
    for A in range(d_adj):
        for B in range(d_adj):
            comm = gens[A] @ gens[B] - gens[B] @ gens[A]
            acomm = gens[A] @ gens[B] + gens[B] @ gens[A]
            for C in range(d_adj):
                f[A, B, C] = float(np.real(-2.0j * np.trace(comm @ gens[C])))
                d[A, B, C] = float(np.real(2.0 * np.trace(acomm @ gens[C])))
    L_adj = [-1j * f[A] for A in range(d_adj)]
    max_alg_err = max(
        float(np.linalg.norm(
            L_adj[A] @ L_adj[B] - L_adj[B] @ L_adj[A] - 1j * sum(f[A, B, C] * L_adj[C] for C in range(d_adj)),
            ord="fro"
        ))
        for A in range(d_adj) for B in range(d_adj)
    )
    assert max_alg_err < 1e-13
    return d_adj, f, d, L_adj, max_alg_err


def build_suN_singlet_sector(N_c):
    d_adj, f, d_sym, L_adj, alg_err = build_su_nc_structure_constants(N_c)
    dim_bh = 2 + d_adj
    dim_w = 1 + d_adj
    dim_col = dim_bh * dim_w * dim_w
    L_bh = []
    L_w = []
    for A in range(d_adj):
        Mb = np.zeros((dim_bh, dim_bh), dtype=complex); Mb[2:, 2:] = L_adj[A]
        L_bh.append(Mb)
        Mw = np.zeros((dim_w, dim_w), dtype=complex); Mw[1:, 1:] = L_adj[A]
        L_w.append(Mw)
    I_bh = np.eye(dim_bh, dtype=complex); I_w = np.eye(dim_w, dtype=complex)
    G_ops = [
        kron_list([L_bh[A], I_w, I_w]) + kron_list([I_bh, L_w[A], I_w]) + kron_list([I_bh, I_w, L_w[A]])
        for A in range(d_adj)
    ]
    C2_raw = sum(GA @ GA for GA in G_ops)
    C2 = 0.5 * (np.real(C2_raw) + np.real(C2_raw).T)
    evC, vecC = eigh(C2, driver="evd")
    sing_mask = evC < 1e-9
    V_sing = vecC[:, sing_mask].astype(complex)
    dim_sing = int(np.sum(sing_mask))
    assert dim_sing == (7 if N_c == 2 else 8)
    max_gauss_sing_err = max(float(np.linalg.norm(GA @ V_sing, ord="fro")) for GA in G_ops)
    assert max_gauss_sing_err < 1e-12

    P_bh_sing0 = np.zeros((dim_bh, dim_bh), dtype=complex); P_bh_sing0[0, 0] = 1.0
    P_bh_sing1 = np.zeros((dim_bh, dim_bh), dtype=complex); P_bh_sing1[1, 1] = 1.0
    SZ_bh_sing = P_bh_sing0 - P_bh_sing1
    P_bh_adj = np.zeros((dim_bh, dim_bh), dtype=complex); P_bh_adj[2:, 2:] = np.eye(d_adj)
    P_w_vac = np.zeros((dim_w, dim_w), dtype=complex); P_w_vac[0, 0] = 1.0
    P_w_adj = np.zeros((dim_w, dim_w), dtype=complex); P_w_adj[1:, 1:] = np.eye(d_adj)

    ket_plus = np.zeros(dim_bh, dtype=complex)
    ket_plus[0] = 1.0 / math.sqrt(2.0); ket_plus[1] = 1.0 / math.sqrt(2.0)
    O_hyb1 = np.zeros((dim_col, dim_col), dtype=complex)
    O_hyb2 = np.zeros((dim_col, dim_col), dtype=complex)
    O_bridge = np.zeros((dim_col, dim_col), dtype=complex)
    norm_adj = 1.0 / math.sqrt(float(d_adj))
    for A in range(d_adj):
        ket_bA = np.zeros(dim_bh, dtype=complex); ket_bA[2 + A] = 1.0
        ket_wA = np.zeros(dim_w, dtype=complex); ket_wA[1 + A] = 1.0
        ket_w0 = np.zeros(dim_w, dtype=complex); ket_w0[0] = 1.0
        T_bh_A = np.outer(ket_bA, ket_plus.conj())
        T_w_A = np.outer(ket_wA, ket_w0.conj())
        O_hyb1 += norm_adj * kron_list([T_bh_A, T_w_A, I_w])
        O_hyb2 += norm_adj * kron_list([T_bh_A, I_w, T_w_A])
        O_bridge += norm_adj * kron_list([I_bh, T_w_A, T_w_A])
    O_hyb1 = O_hyb1 + O_hyb1.conj().T
    O_hyb2 = O_hyb2 + O_hyb2.conj().T
    O_bridge = O_bridge + O_bridge.conj().T

    psi_f = np.zeros(dim_col, dtype=complex); psi_d = np.zeros(dim_col, dtype=complex)
    for A in range(d_adj):
        for B in range(d_adj):
            for C in range(d_adj):
                idx = ((2 + A) * dim_w + (1 + B)) * dim_w + (1 + C)
                if abs(f[A, B, C]) > 1e-14:
                    psi_f[idx] = 1j * f[A, B, C]
                if abs(d_sym[A, B, C]) > 1e-14:
                    psi_d[idx] = d_sym[A, B, C]
    psi_f /= np.linalg.norm(psi_f)
    psi_vac0 = np.zeros(dim_col, dtype=complex)
    psi_vac0[0] = 1.0 / math.sqrt(2.0); psi_vac0[dim_w * dim_w] = -1.0 / math.sqrt(2.0)
    O_cub_f = np.outer(psi_f, psi_vac0.conj()) + np.outer(psi_vac0, psi_f.conj())
    if N_c >= 3:
        psi_d /= np.linalg.norm(psi_d)
        O_cub_d = np.outer(psi_d, psi_vac0.conj()) + np.outer(psi_vac0, psi_d.conj())
    else:
        O_cub_d = np.zeros((dim_col, dim_col), dtype=complex)

    O_bh_sz = kron_list([SZ_bh_sing, I_w, I_w])
    O_bh_adj_n = kron_list([P_bh_adj, I_w, I_w])
    O_n1 = kron_list([I_bh, P_w_adj, I_w])
    O_n2 = kron_list([I_bh, I_w, P_w_adj])
    O_vac1 = kron_list([I_bh, P_w_vac, I_w])
    O_vac2 = kron_list([I_bh, I_w, P_w_vac])
    all_ops = [O_bh_sz, O_bh_adj_n, O_n1, O_n2, O_hyb1, O_hyb2, O_bridge, O_cub_f, O_cub_d]
    max_comm_err = max(float(np.linalg.norm(op @ GA - GA @ op, ord="fro")) for op in all_ops for GA in G_ops)
    assert max_comm_err < 1e-12

    W12_col = np.zeros((dim_col, dim_col), dtype=complex)
    for b in range(dim_bh):
        for w1 in range(dim_w):
            for w2 in range(dim_w):
                W12_col[(b * dim_w + w2) * dim_w + w1, (b * dim_w + w1) * dim_w + w2] = 1.0
    W12_sing = V_sing.conj().T @ W12_col @ V_sing
    assert float(np.linalg.norm(W12_sing @ W12_sing - np.eye(dim_sing), ord="fro")) < 1e-12

    def proj(op):
        return herm(V_sing.conj().T @ op @ V_sing)

    e_s0_full = np.zeros(dim_col, dtype=complex); e_s0_full[0] = 1.0
    e_s1_full = np.zeros(dim_col, dtype=complex); e_s1_full[dim_w * dim_w] = 1.0
    v_s0 = V_sing.conj().T @ e_s0_full
    v_s1 = V_sing.conj().T @ e_s1_full

    return {
        "N_c": N_c, "N_total": N_c + 2, "d_adj": d_adj,
        "dim_color_full": dim_col, "dim_color_singlet": dim_sing, "dim_phys_total": dim_sing * 4,
        "su_algebra_err": alg_err, "gauss_singlet_err": max_gauss_sing_err, "hamiltonian_gauss_comm_err": max_comm_err,
        "v_s0": v_s0, "v_s1": v_s1, "e_s0_full": e_s0_full, "e_s1_full": e_s1_full,
        "V_sing": V_sing, "W12_sing": W12_sing, "dim_bh": dim_bh, "dim_w": dim_w,
        "ops_full": {
            "bh_adj_n": O_bh_adj_n, "n1": O_n1, "n2": O_n2, "hyb1": O_hyb1, "hyb2": O_hyb2,
            "bridge": O_bridge, "cub_f": O_cub_f, "cub_d": O_cub_d,
            "meas1": kron_list([SZ_bh_sing, P_w_vac, I_w]), "meas2": kron_list([SZ_bh_sing, I_w, P_w_vac]),
        },
        "ops": {
            "bh_sz": proj(O_bh_sz), "bh_adj_n": proj(O_bh_adj_n), "n1": proj(O_n1), "n2": proj(O_n2),
            "vac1": proj(O_vac1), "vac2": proj(O_vac2), "hyb1": proj(O_hyb1), "hyb2": proj(O_hyb2),
            "bridge": proj(O_bridge), "cub_f": proj(O_cub_f), "cub_d": proj(O_cub_d),
            "meas1": proj(kron_list([SZ_bh_sing, P_w_vac, I_w])), "meas2": proj(kron_list([SZ_bh_sing, I_w, P_w_vac])),
        },
    }


def eval_suN_dynamics(model, omega1, omega2, g1, g2, g12=0.15, g_cub=0.15, kappa_m=1.0, compute_sequential=True):
    ops = model["ops"]
    d_c = model["dim_color_singlet"]
    t_evol = 0.25 * math.pi / kappa_m
    O_rec = math.cos(0.4) * SZ + math.sin(0.4) * SY
    O_asym_p = 0.5 * (np.kron(SX, SY) - np.kron(SY, SX))
    H_phys = (
        0.5 * kron_list([ops["bh_adj_n"], I2, I2])
        + omega1 * kron_list([ops["n1"], I2, I2]) + omega2 * kron_list([ops["n2"], I2, I2])
        + kappa_m * (kron_list([ops["meas1"], SX, I2]) + kron_list([ops["meas2"], I2, SX]))
        + g1 * kron_list([ops["hyb1"], O_rec, I2]) + g2 * kron_list([ops["hyb2"], I2, O_rec])
        + g12 * kron_list([ops["bridge"], SX, SX]) + g_cub * np.kron(ops["cub_f"], O_asym_p)
    )
    if model["N_c"] >= 3:
        H_phys = H_phys + (0.5 * g_cub) * kron_list([ops["cub_d"], I2, I2])
    H_phys = herm(H_phys)

    weyl_err = None
    if abs(omega1 - omega2) < 1e-12 and abs(g1 - g2) < 1e-12:
        W_p = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
        W_tot = np.kron(model["W12_sing"], W_p)
        weyl_err = float(np.linalg.norm(H_phys @ W_tot - W_tot @ H_phys, ord="fro"))
        assert weyl_err < 1e-12

    U_ev = expm(-1j * t_evol * H_phys)
    ket00 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    psi0_out = U_ev @ np.kron(model["v_s0"], ket00)
    psi1_out = U_ev @ np.kron(model["v_s1"], ket00)
    V_mat = np.column_stack([psi0_out, psi1_out])
    N1_op = kron_list([ops["n1"], I2, I2]); N2_op = kron_list([ops["n2"], I2, I2])
    occ_w1 = 0.5 * float(np.real(np.vdot(psi0_out, N1_op @ psi0_out) + np.vdot(psi1_out, N1_op @ psi1_out)))
    occ_w2 = 0.5 * float(np.real(np.vdot(psi0_out, N2_op @ psi0_out) + np.vdot(psi1_out, N2_op @ psi1_out)))

    V4 = V_mat.reshape(d_c, 2, 2, 2)
    def defect_sim(U1, U2):
        Vt = np.einsum("bx,cy,sbci->sxyi", U1.conj(), U2.conj(), V4, optimize=True)
        Vt_d = np.diagonal(Vt, axis1=1, axis2=2)
        E_dis = herm(I2 - herm(np.einsum("six,sjx->ij", Vt_d.conj(), Vt_d, optimize=True)))
        return float(np.real(np.trace(E_dis)) / 2.0), float(np.max(eigh(E_dis, eigvals_only=True)))

    fn_avg = lambda u1, u2: defect_sim(u1, u2)[0]
    _, U1_opt, U2_opt = optimize_unitaries(fn_avg, 2, symmetric_s2=False, n_starts=6)
    d_opt_avg, d_opt_max = defect_sim(U1_opt, U2_opt)
    U_sy = np.array([[1.0, 1.0], [1j, -1j]], dtype=complex) / math.sqrt(2.0)
    d_sy_avg, d_sy_max = defect_sim(U_sy, U_sy)

    d_seq_opt_avg = None; d_seq_opt_max = None
    if compute_sequential:
        H_p1 = herm(0.5 * np.kron(ops["bh_adj_n"], I2) + omega1 * np.kron(ops["n1"], I2) + omega2 * np.kron(ops["n2"], I2)
                    + kappa_m * np.kron(ops["meas1"], SX) + g1 * np.kron(ops["hyb1"], O_rec))
        H_p2 = herm(0.5 * np.kron(ops["bh_adj_n"], I2) + omega1 * np.kron(ops["n1"], I2) + omega2 * np.kron(ops["n2"], I2)
                    + kappa_m * np.kron(ops["meas2"], SX) + g2 * np.kron(ops["hyb2"], O_rec))
        U_ev1 = expm(-1j * t_evol * H_p1); U_ev2 = expm(-1j * t_evol * H_p2)
        ket0 = np.array([1.0, 0.0], dtype=complex)
        V1_c = np.column_stack([U_ev1 @ np.kron(np.eye(d_c)[c], ket0) for c in range(d_c)]).reshape(d_c, 2, d_c)
        V2_c = np.column_stack([U_ev2 @ np.kron(np.eye(d_c)[c], ket0) for c in range(d_c)]).reshape(d_c, 2, d_c)
        V1_t = np.einsum("bx,sbi->sxi", U1_opt.conj(), V1_c, optimize=True)
        V2_t = np.einsum("by,sbi->syi", U2_opt.conj(), V2_c, optimize=True)
        M_init = np.column_stack([model["v_s0"], model["v_s1"]])
        E_seq_ag = np.zeros((2, 2), dtype=complex)
        for x in range(2):
            K1x = V1_t[:, x, :] @ M_init
            K2x = V2_t[:, x, :]
            E_seq_ag += K1x.conj().T @ (K2x.conj().T @ K2x) @ K1x
        E_seq_dis = herm(I2 - E_seq_ag)
        d_seq_opt_avg = float(np.real(np.trace(E_seq_dis)) / 2.0)
        d_seq_opt_max = float(np.max(eigh(E_seq_dis, eigvals_only=True)))

    basis_2 = tangent_basis_u_mod_t(2)
    res_p1 = minimize(lambda th: defect_sim(U_sy @ expm(1j * (th[0] * basis_2[0] + th[1] * basis_2[1])), U_sy)[0],
                      np.zeros(2), method="BFGS", options={"gtol": 1e-10})
    hess_full = compute_hessian_and_moduli(fn_avg, 2, U1_opt, U2_opt, symmetric_s2=False)
    hess_s2 = None
    if abs(omega1 - omega2) < 1e-12 and abs(g1 - g2) < 1e-12:
        _, U_sym_opt, _ = optimize_unitaries(fn_avg, 2, symmetric_s2=True, n_starts=6)
        hess_s2 = compute_hessian_and_moduli(fn_avg, 2, U_sym_opt, U_sym_opt, symmetric_s2=True)

    return {
        "omega1": omega1, "omega2": omega2, "g1": g1, "g2": g2,
        "weyl_s2_err": weyl_err, "occ_open_string_w1": occ_w1, "occ_open_string_w2": occ_w2,
        "delta_fixed_exterior_basis_avg": d_sy_avg, "delta_fixed_exterior_basis_max": d_sy_max,
        "delta_probe1_reopt_vs_fixed_B2": float(res_p1.fun),
        "delta_joint_opt_avg": d_opt_avg, "delta_joint_opt_max": d_opt_max,
        "delta_seq_opt_avg": d_seq_opt_avg, "delta_seq_opt_max": d_seq_opt_max,
        "hessian_full_u2x2": hess_full, "hessian_s2_diag": hess_s2,
    }


def audit_gauss_with_vs_without_su4(su4):
    ops_f = su4["ops_full"]
    d_full = su4["dim_color_full"]
    O_rec = math.cos(0.4) * SZ + math.sin(0.4) * SY
    O_asym_p = 0.5 * (np.kron(SX, SY) - np.kron(SY, SX))
    H_full = herm(
        0.5 * kron_list([ops_f["bh_adj_n"], I2, I2])
        + 6.0 * kron_list([ops_f["n1"], I2, I2]) + 6.0 * kron_list([ops_f["n2"], I2, I2])
        + kron_list([ops_f["meas1"], SX, I2]) + kron_list([ops_f["meas2"], I2, SX])
        + 0.5 * kron_list([ops_f["hyb1"], O_rec, I2]) + 0.5 * kron_list([ops_f["hyb2"], I2, O_rec])
        + 0.15 * kron_list([ops_f["bridge"], SX, SX]) + 0.15 * np.kron(ops_f["cub_f"], O_asym_p)
    )
    U_full = expm(-1j * 0.25 * math.pi * H_full)
    ket00 = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    U_sy = np.array([[1.0, 1.0], [1j, -1j]], dtype=complex) / math.sqrt(2.0)

    def defect_from_V4(V4_arr):
        Vt = np.einsum("bx,cy,sbci->sxyi", U_sy.conj(), U_sy.conj(), V4_arr, optimize=True)
        Vt_d = np.diagonal(Vt, axis1=1, axis2=2)
        E_ag = herm(np.einsum("six,sjx->ij", Vt_d.conj(), Vt_d, optimize=True))
        return float(np.real(np.trace(I2 - E_ag)) / 2.0)

    V_f = np.column_stack([U_full @ np.kron(su4["e_s0_full"], ket00), U_full @ np.kron(su4["e_s1_full"], ket00)]).reshape(d_full, 2, 2, 2)
    d_unproj_singlet_init = defect_from_V4(V_f)
    e_col = np.zeros(d_full, dtype=complex); e_col[2 * su4["dim_w"] * su4["dim_w"]] = 1.0
    c_mix = math.sqrt(0.8); s_mix = math.sqrt(0.2)
    V_col = np.column_stack([
        U_full @ np.kron(c_mix * su4["e_s0_full"] + s_mix * e_col, ket00),
        U_full @ np.kron(c_mix * su4["e_s1_full"] - s_mix * e_col, ket00),
    ]).reshape(d_full, 2, 2, 2)
    d_unproj_colored_init = defect_from_V4(V_col)
    proj_res = eval_suN_dynamics(su4, omega1=6.0, omega2=6.0, g1=0.5, g2=0.5, compute_sequential=False)
    singlet_match_err = abs(d_unproj_singlet_init - proj_res["delta_fixed_exterior_basis_avg"])
    assert singlet_match_err < 1e-12 and d_unproj_colored_init > d_unproj_singlet_init + 0.05
    return {
        "dim_full_unprojected": d_full * 4,
        "dim_gauss_singlet_projected": su4["dim_phys_total"],
        "delta_gauss_projected": proj_res["delta_fixed_exterior_basis_avg"],
        "delta_unprojected_singlet_init": d_unproj_singlet_init,
        "singlet_sector_closure_err": singlet_match_err,
        "delta_unprojected_with_20pct_colored_leakage": d_unproj_colored_init,
    }


def audit_suN_isotropic_in_singlet_sector(model):
    ops = model["ops"]
    d_c = model["dim_color_singlet"]
    H_col = herm(0.5 * ops["bh_adj_n"] + 6.0 * (ops["n1"] + ops["n2"]) + 0.5 * (ops["hyb1"] + ops["hyb2"]) + 0.15 * ops["bridge"])
    vac12 = herm(ops["vac1"] @ ops["vac2"])
    sigs = [SX, SY, SZ]
    d_vec = [0.5 * (np.kron(s, I2) - np.kron(I2, s)) for s in sigs]
    J_vec = [0.5 * (np.kron(s, I2) + np.kron(I2, s)) for s in sigs]
    H_spin = 0.50 * (sum(kron_list([sigs[i], d_vec[i], I4]) for i in range(3)) + sum(kron_list([sigs[i], I4, d_vec[i]]) for i in range(3)))
    U_tot = expm(-1j * (np.kron(H_col, np.eye(32, dtype=complex)) + np.kron(vac12, H_spin)))
    H_col_1 = herm(0.5 * ops["bh_adj_n"] + 6.0 * ops["n1"] + 0.5 * ops["hyb1"])
    H_spin_1 = 0.50 * sum(np.kron(sigs[i], d_vec[i]) for i in range(3))
    U_seq1 = expm(-1j * (np.kron(H_col_1, np.eye(8, dtype=complex)) + np.kron(ops["vac1"], H_spin_1)))

    singlet = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    T_plus = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    T_zero = np.array([0.0, 1.0, 1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    T_minus = np.array([0.0, 0.0, 0.0, 1.0], dtype=complex)
    sing_pair = np.kron(singlet, singlet)

    V_5 = np.column_stack([U_tot @ np.kron(model["v_s0"], np.kron(I2[:, s], sing_pair)) for s in range(2)]).reshape(d_c * 2, 4, 4, 2)
    V_seq_mat = np.column_stack([U_seq1 @ np.kron(model["v_s0"], np.kron(I2[:, s], singlet)) for s in range(2)]).reshape(d_c, 2, 4, 2)
    U_gr_base = np.column_stack([
        (singlet - 1j * T_zero) / math.sqrt(2.0), (T_plus + T_minus) / math.sqrt(2.0),
        (singlet + 1j * T_zero) / math.sqrt(2.0), (T_plus - T_minus) / math.sqrt(2.0),
    ])
    P_gr24 = np.diag([1.0, 1.0, 0.0, 0.0]).astype(complex)

    def defect_from_Mp(Mp1, Mp2):
        Mm1 = I4 - Mp1; Mm2 = I4 - Mp2
        E_pp = np.einsum("sbci,bB,cC,sBCj->ij", V_5.conj(), Mp1, Mp2, V_5, optimize=True)
        E_mm = np.einsum("sbci,bB,cC,sBCj->ij", V_5.conj(), Mm1, Mm2, V_5, optimize=True)
        return float(np.real(np.trace(I2 - E_pp - E_mm)) / 2.0)

    gr24_basis = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for i in [0, 1]:
        for j in [2, 3]:
            H1 = np.zeros((4, 4), dtype=complex); H1[i, j] = inv_rt2; H1[j, i] = inv_rt2
            H2 = np.zeros((4, 4), dtype=complex); H2[i, j] = -1j * inv_rt2; H2[j, i] = 1j * inv_rt2
            gr24_basis.extend([H1, H2])

    def pol_obj(th):
        U = U_gr_base @ expm(1j * sum(th[k] * gr24_basis[k] for k in range(8)))
        Mp = herm(U @ P_gr24 @ U.conj().T)
        return defect_from_Mp(Mp, Mp)

    res_pol = minimize(pol_obj, np.zeros(8), method="BFGS", options={"gtol": 1e-11, "maxiter": 100})
    U_gr_opt = U_gr_base @ expm(1j * sum(res_pol.x[k] * gr24_basis[k] for k in range(8)))

    def eval_orbit_suN(theta, phi, gamma=0.0):
        R = expm(-1j * phi * J_vec[2]) @ expm(-1j * theta * J_vec[1]) @ expm(-1j * gamma * J_vec[2])
        U_r = R @ U_gr_opt
        Mp = herm(U_r @ P_gr24 @ U_r.conj().T)
        Vt_s = np.einsum("bk,csbi->cksi", U_r.conj(), V_seq_mat, optimize=True)
        J_Ip = choi_of_kraus([Vt_s[c, idx, :, :] for c in range(d_c) for idx in [0, 1]])
        J_L1 = J_Ip + choi_of_kraus([Vt_s[c, idx, :, :] for c in range(d_c) for idx in [2, 3]])
        return defect_from_Mp(Mp, Mp), J_L1, J_Ip

    d_ref, JL1_ref, JIp_ref = eval_orbit_suN(0.0, 0.0, 0.0)
    max_dsim_var = 0.0; max_L1_var = 0.0; max_L2_dist = 0.0
    for th, ph, ga in [(0.5 * math.pi, 0.0, 0.0), (0.5 * math.pi, 0.5 * math.pi, 0.0), (0.8, 1.7, 0.4), (2.1, 3.3, 1.0)]:
        ds, jl1, jip = eval_orbit_suN(th, ph, ga)
        max_dsim_var = max(max_dsim_var, abs(ds - d_ref))
        max_L1_var = max(max_L1_var, float(np.linalg.norm(jl1 - JL1_ref, ord="fro")))
        max_L2_dist = max(max_L2_dist, float(np.linalg.norm(jip - JIp_ref, ord="fro")))

    def fn_gr8(th):
        U = U_gr_opt @ expm(1j * sum(th[k] * gr24_basis[k] for k in range(8)))
        Mp = herm(U @ P_gr24 @ U.conj().T)
        return defect_from_Mp(Mp, Mp)

    h_gr8 = fd_grad_hess(fn_gr8, 8)
    assert d_ref < 0.27 and max_dsim_var < 1e-13 and max_L1_var < 1e-13 and max_L2_dist > 0.30
    assert h_gr8["min_hessian_eig"] > -1e-7 and h_gr8["nullspace_dim_moduli"] == 3
    return {
        "N_c": model["N_c"],
        "dim_hilbert_singlet_x_spin": int(d_c * 32),
        "delta_sim_avg_isotropic_global_min": d_ref,
        "s2_orbit_max_delta_sim_variation": max_dsim_var,
        "s2_orbit_max_layer1_variation": max_L1_var,
        "s2_orbit_max_layer2_choi_distance": max_L2_dist,
        "gr24_hessian": h_gr8,
    }


# =============================================================================
# 1.6: K=2 Bell vs K=3 GHZ Kruskal Rigidity & Relational SO(3) Frame
# =============================================================================
def audit_k2_vs_k3_and_so3():
    out = {}
    basis2 = tangent_basis_u_mod_t(2)
    bell = np.array([1.0, 0.0, 0.0, 1.0], dtype=complex) / math.sqrt(2.0)
    ghz3 = np.zeros(8, dtype=complex); ghz3[0] = 1.0 / math.sqrt(2.0); ghz3[7] = 1.0 / math.sqrt(2.0)
    V2 = np.column_stack([np.kron(I2[:, s], bell) for s in range(2)]).reshape(2, 2, 2, 2)
    V3 = np.column_stack([np.kron(I2[:, s], ghz3) for s in range(2)]).reshape(2, 2, 2, 2, 2)

    def L_dis_k2(U1, U2):
        Vt = np.einsum("bx,cy,sbci->sxyi", U1.conj(), U2.conj(), V2, optimize=True)
        Vt_d = np.diagonal(Vt, axis1=1, axis2=2)
        return herm(I2 - herm(np.einsum("six,sjx->ij", Vt_d.conj(), Vt_d, optimize=True)))

    def L_dis_k3(U1, U2, U3):
        Vt = np.einsum("ax,by,cz,sabci->sxyzi", U1.conj(), U2.conj(), U3.conj(), V3, optimize=True)
        E_ag = sum(Vt[:, x, x, x, :].conj().T @ Vt[:, x, x, x, :] for x in range(2))
        return herm(I2 - herm(E_ag))

    o2_thetas = np.linspace(0.0, math.pi, 17)
    max_k2_o2 = max(float(np.linalg.norm(L_dis_k2(expm(1j * th * SY), expm(1j * th * SY)), ord=2)) for th in o2_thetas)
    k3_o2_vals = [float(np.linalg.norm(L_dis_k3(expm(1j * th * SY), expm(1j * th * SY), expm(1j * th * SY)), ord=2)) for th in o2_thetas]
    max_k3_o2 = max(k3_o2_vals)
    max_k3_err = max(abs(v - 0.75 * (math.sin(2.0 * th) ** 2)) for v, th in zip(k3_o2_vals, o2_thetas))
    assert max_k2_o2 < 1e-15 and max_k3_err < 1e-14 and abs(max_k3_o2 - 0.75) < 1e-14

    h_k2_s2 = fd_grad_hess(lambda th: float(np.real(np.trace(L_dis_k2(expm(1j * (th[0] * basis2[0] + th[1] * basis2[1])), expm(1j * (th[0] * basis2[0] + th[1] * basis2[1]))))) / 2.0), 2)
    h_k2_full = fd_grad_hess(lambda th: float(np.real(np.trace(L_dis_k2(expm(1j * (th[0] * basis2[0] + th[1] * basis2[1])), expm(1j * (th[2] * basis2[0] + th[3] * basis2[1]))))) / 2.0), 4)
    h_k3_s3 = fd_grad_hess(lambda th: float(np.real(np.trace(L_dis_k3(expm(1j * (th[0] * basis2[0] + th[1] * basis2[1])), expm(1j * (th[0] * basis2[0] + th[1] * basis2[1])), expm(1j * (th[0] * basis2[0] + th[1] * basis2[1]))))) / 2.0), 2)
    h_k3_full = fd_grad_hess(lambda th: float(np.real(np.trace(L_dis_k3(expm(1j * (th[0] * basis2[0] + th[1] * basis2[1])), expm(1j * (th[2] * basis2[0] + th[3] * basis2[1])), expm(1j * (th[4] * basis2[0] + th[5] * basis2[1]))))) / 2.0), 6)

    assert h_k2_s2["nullspace_dim_moduli"] == 1 and abs(h_k2_s2["hessian_eigs"][1] - 4.0) < 1e-4
    assert h_k2_full["nullspace_dim_moduli"] == 2
    assert h_k3_s3["nullspace_dim_moduli"] == 0 and abs(h_k3_s3["min_hessian_eig"] - 3.0) < 1e-4
    assert h_k3_full["nullspace_dim_moduli"] == 0 and h_k3_full["min_hessian_eig"] > 0.99

    out["bell_k2_vs_ghz_k3_degenerate_kraus"] = {
        "k2_bell_o2_max_Ldis_op_norm": max_k2_o2,
        "k3_ghz_o2_max_Ldis_op_norm": max_k3_o2,
        "k3_ghz_analytic_curve_err": max_k3_err,
        "k2_bell_hessian_s2_sym": h_k2_s2,
        "k2_bell_hessian_full_4d": h_k2_full,
        "k3_ghz_hessian_s3_sym": h_k3_s3,
        "k3_ghz_hessian_full_6d": h_k3_full,
        "ghz_breaks_o2_moduli": bool(
            max_k2_o2 < 1e-14 and abs(max_k3_o2 - 0.75) < 1e-12
            and h_k2_s2["nullspace_dim_moduli"] == 1
            and h_k3_s3["nullspace_dim_moduli"] == 0
            and h_k3_full["nullspace_dim_moduli"] == 0
        ),
    }

    # Theorem 1 epsilon-near-broadcast Weyl perturbation check (K=3, d=2, p_min=0.5):
    # Actual label-replicating broadcast isometry V_0|a> = |0>_E |aaa> (a in {0, 1}) acting on
    # coherent input |+> = (|0> + |1>)/sqrt(2), perturbed by a 4-qubit unitary U_eps = exp(-i*eps*H_pert).
    # Computes the 6x6 Hessian via BOTH exact double-commutator (analytic) and central finite differences.
    eps_wb = 0.05
    V0_mat = np.zeros((16, 2), dtype=complex)
    V0_mat[0, 0] = 1.0  # |0>_E |000>
    V0_mat[7, 1] = 1.0  # |0>_E |111>
    assert float(np.linalg.norm(V0_mat.conj().T @ V0_mat - I2, ord="fro")) < 1e-15

    def _red3_from_vec16(vec16):
        # For |psi> = sum_{e,b} C_{e,b} |e>_E |b>_B, Tr_E(|psi><psi|)_{b,b'} = sum_e C_{e,b} C_{e,b'}^* = (C^T C^*)_{b,b'}
        m_eb = vec16.reshape(2, 8)
        return herm(m_eb.T @ m_eb.conj())

    rho_b3_0_pre = _red3_from_vec16(V0_mat[:, 0])
    rho_b3_1_pre = _red3_from_vec16(V0_mat[:, 1])
    pre_pert_label_td = 0.5 * float(np.sum(np.abs(eigh(herm(rho_b3_0_pre - rho_b3_1_pre), eigvals_only=True))))
    assert abs(pre_pert_label_td - 1.0) < 1e-15

    H_pert_wb = herm(
        0.8 * kron_list([SX, SX, I2, I2])
        + 0.6 * kron_list([SY, I2, SY, I2])
        + 0.5 * kron_list([SZ, I2, I2, SX])
        + 0.4 * kron_list([I2, SX, SZ, I2])
    )
    V_eps_mat = expm(-1j * eps_wb * H_pert_wb) @ V0_mat
    rho_b3_0_post = _red3_from_vec16(V_eps_mat[:, 0])
    rho_b3_1_post = _red3_from_vec16(V_eps_mat[:, 1])
    # Reduced 3-probe states Tr_E(V_eps |a><a| V_eps^dag); full E+3-probe distance stays identically 1 by isometry.
    post_pert_label_td = 0.5 * float(np.sum(np.abs(eigh(herm(rho_b3_0_post - rho_b3_1_post), eigvals_only=True))))

    ket_plus_wb = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    rho_B0_wb = _red3_from_vec16(V0_mat @ ket_plus_wb)
    rho_Beps_wb = _red3_from_vec16(V_eps_mat @ ket_plus_wb)
    P_ag_wb = np.zeros((8, 8), dtype=complex)
    P_ag_wb[0, 0] = 1.0
    P_ag_wb[7, 7] = 1.0
    Gs_wb = [
        kron_list([basis2[0], I2, I2]), kron_list([basis2[1], I2, I2]),
        kron_list([I2, basis2[0], I2]), kron_list([I2, basis2[1], I2]),
        kron_list([I2, I2, basis2[0]]), kron_list([I2, I2, basis2[1]]),
    ]

    def _comm_wb(A, B):
        return A @ B - B @ A

    def defect_k3_rhoB(rho_B, U1, U2, U3):
        U_tot = kron_list([U1, U2, U3])
        return float(1.0 - np.real(np.trace(rho_B @ U_tot @ P_ag_wb @ U_tot.conj().T)))

    def make_k3_theta_fn(rho_B, U_stars):
        def fn_th(th):
            Us = [U_stars[j] @ expm(1j * (th[2 * j] * basis2[0] + th[2 * j + 1] * basis2[1])) for j in range(3)]
            return defect_k3_rhoB(rho_B, Us[0], Us[1], Us[2])
        return fn_th

    def exact_double_comm_grad_hess(rho_B, U_stars):
        U_star_tot = kron_list(U_stars)
        rho_tilde = herm(U_star_tot.conj().T @ rho_B @ U_star_tot)
        f0 = float(1.0 - np.real(np.trace(rho_tilde @ P_ag_wb)))
        gr = np.array([float(np.real(-1j * np.trace(rho_tilde @ _comm_wb(G, P_ag_wb)))) for G in Gs_wb])
        Hm = np.zeros((6, 6))
        for a in range(6):
            for b in range(a, 6):
                val = 0.5 * float(np.real(np.trace(
                    rho_tilde @ (_comm_wb(Gs_wb[a], _comm_wb(Gs_wb[b], P_ag_wb)) + _comm_wb(Gs_wb[b], _comm_wb(Gs_wb[a], P_ag_wb)))
                )))
                Hm[a, b] = Hm[b, a] = val
        return f0, gr, 0.5 * (Hm + Hm.T)

    def fd_hess_matrix(fn, n_par, h=1e-4):
        f0 = fn(np.zeros(n_par))
        gr = np.zeros(n_par)
        Hm = np.zeros((n_par, n_par))
        for i in range(n_par):
            ei = np.zeros(n_par); ei[i] = h
            fp = fn(ei); fm = fn(-ei)
            gr[i] = (fp - fm) / (2.0 * h)
            Hm[i, i] = (fp - 2.0 * f0 + fm) / (h * h)
        for i in range(n_par):
            for j in range(i + 1, n_par):
                epp = np.zeros(n_par); epp[i] = h; epp[j] = h
                epm = np.zeros(n_par); epm[i] = h; epm[j] = -h
                emp = np.zeros(n_par); emp[i] = -h; emp[j] = h
                emm = np.zeros(n_par); emm[i] = -h; emm[j] = -h
                Hm[i, j] = Hm[j, i] = (fn(epp) - fn(epm) - fn(emp) + fn(emm)) / (4.0 * h * h)
        return float(f0), gr, 0.5 * (Hm + Hm.T)

    I_trip = [I2, I2, I2]
    res_wb = minimize(make_k3_theta_fn(rho_Beps_wb, I_trip), np.zeros(6), method="BFGS", options={"gtol": 1e-12, "maxiter": 200})
    U_wb_opt = [expm(1j * (res_wb.x[2 * j] * basis2[0] + res_wb.x[2 * j + 1] * basis2[1])) for j in range(3)]
    # Exact Riemannian Newton refinement using analytic double-commutator gradient & Hessian -> machine-precision stationary point
    for _ in range(5):
        _, gr_ref, H_ref = exact_double_comm_grad_hess(rho_Beps_wb, U_wb_opt)
        if float(np.linalg.norm(gr_ref)) < 1e-15:
            break
        dth_ref = -np.linalg.solve(H_ref, gr_ref)
        U_wb_opt = [U_wb_opt[j] @ expm(1j * (dth_ref[2 * j] * basis2[0] + dth_ref[2 * j + 1] * basis2[1])) for j in range(3)]

    # Direct 16D state cross-check verifying U_wb_opt minimizes true 16D defect 1 - <psi_eps|(I_E x U P_ag U^dag)|psi_eps>
    psi_eps_wb = V_eps_mat @ ket_plus_wb
    U_wb_opt_16 = np.kron(I2, kron_list(U_wb_opt))
    P_ag_16 = np.kron(I2, P_ag_wb)
    defect_16d_direct_wb = float(1.0 - np.real(np.vdot(psi_eps_wb, U_wb_opt_16 @ P_ag_16 @ U_wb_opt_16.conj().T @ psi_eps_wb)))

    _, _, H0_wb_ana = exact_double_comm_grad_hess(rho_B0_wb, I_trip)
    _, _, H0_wb_fd = fd_hess_matrix(make_k3_theta_fn(rho_B0_wb, I_trip), 6)
    f_wb_ana, gr_wb_ana, Heps_wb_ana = exact_double_comm_grad_hess(rho_Beps_wb, U_wb_opt)
    f_wb_fd, gr_wb_fd, Heps_wb_fd = fd_hess_matrix(make_k3_theta_fn(rho_Beps_wb, U_wb_opt), 6)
    assert abs(defect_16d_direct_wb - f_wb_ana) < 1e-14

    p_min_wb = 0.5
    two_p_min_wb = 2.0 * p_min_wb
    ev_H0_ana = eigh(H0_wb_ana, eigvals_only=True)
    ev_H0_fd = eigh(H0_wb_fd, eigvals_only=True)
    ev_Heps_ana = eigh(Heps_wb_ana, eigvals_only=True)
    ev_Heps_fd = eigh(Heps_wb_fd, eigvals_only=True)
    H0_exact_wb = two_p_min_wb * np.eye(6)
    H0_ana_vs_exact_err = float(np.linalg.norm(H0_wb_ana - H0_exact_wb, ord=2))
    H0_fd_vs_exact_err = float(np.linalg.norm(H0_wb_fd - H0_exact_wb, ord=2))
    Heps_ana_vs_fd_max_err = float(np.max(np.abs(Heps_wb_ana - Heps_wb_fd)))
    Heps_ana_vs_fd_op_err = float(np.linalg.norm(Heps_wb_ana - Heps_wb_fd, ord=2))
    dH_ana_op_norm = float(np.linalg.norm(Heps_wb_ana - H0_exact_wb, ord=2))
    dH_fd_op_norm = float(np.linalg.norm(Heps_wb_fd - H0_wb_fd, ord=2))
    weyl_lb_ana = two_p_min_wb - dH_ana_op_norm
    weyl_margin_ana = float(ev_Heps_ana[0]) - weyl_lb_ana
    weyl_lb_fd = float(ev_H0_fd[0]) - dH_fd_op_norm
    weyl_margin_fd = float(ev_Heps_fd[0]) - weyl_lb_fd
    assert H0_ana_vs_exact_err < 1e-14 and H0_fd_vs_exact_err < 1e-6
    assert Heps_ana_vs_fd_op_err < 1e-6 and abs(f_wb_ana - f_wb_fd) < 1e-14
    assert f_wb_ana > 1e-3 and float(np.linalg.norm(gr_wb_ana)) < 1e-14
    assert weyl_lb_ana > 0.95 and weyl_margin_ana >= -1e-12
    assert weyl_lb_fd > 0.95 and weyl_margin_fd >= -1e-12

    out["k3_near_broadcast_weyl_perturbation"] = {
        "base_isometry_definition": "label_replicating_broadcast V|a>=|0>_E|aaa> (a in {0,1}) on coherent input |+>=(|0>+|1>)/sqrt(2)",
        "pre_perturbation_label_trace_distance_V0_vs_V1": pre_pert_label_td,
        "post_perturbation_label_trace_distance_Veps0_vs_Veps1": post_pert_label_td,
        "post_perturbation_trace_distance_scope": (
            "Evaluated on environment-traced three-probe reduced states Tr_E(V_eps |a><a| V_eps^dag); "
            "full E+3-probe output distance remains identically 1 by isometry."
        ),
        "epsilon": eps_wb,
        "p_min": p_min_wb,
        "two_p_min_analytic_floor": two_p_min_wb,
        "delta_opt_eps": f_wb_ana,
        "delta_opt_eps_16d_direct_err": abs(defect_16d_direct_wb - f_wb_ana),
        "grad_norm_at_opt": float(np.linalg.norm(gr_wb_ana)),
        "grad_norm_at_opt_fd": float(np.linalg.norm(gr_wb_fd)),
        "H0_analytic_vs_2pmin_I6_op_err": H0_ana_vs_exact_err,
        "H0_vs_2pmin_I6_op_err": H0_fd_vs_exact_err,
        "Heps_analytic_vs_fd_max_entry_err": Heps_ana_vs_fd_max_err,
        "Heps_analytic_vs_fd_op_err": Heps_ana_vs_fd_op_err,
        "lambda_min_H0": float(ev_H0_ana[0]),
        "lambda_min_Heps": float(ev_Heps_ana[0]),
        "lambda_max_Heps": float(ev_Heps_ana[-1]),
        "lambda_min_Heps_fd": float(ev_Heps_fd[0]),
        "hessian_diff_op_norm": dH_ana_op_norm,
        "hessian_diff_fd_op_norm": dH_fd_op_norm,
        "weyl_lower_bound": weyl_lb_ana,
        "weyl_margin_lmin_minus_lb": weyl_margin_ana,
        "weyl_lower_bound_fd_pair": weyl_lb_fd,
        "weyl_margin_fd_pair": weyl_margin_fd,
        "weyl_bound_strictly_positive_and_verified": bool(
            abs(pre_pert_label_td - 1.0) < 1e-15
            and abs(defect_16d_direct_wb - f_wb_ana) < 1e-14
            and float(np.linalg.norm(gr_wb_ana)) < 1e-14
            and H0_ana_vs_exact_err < 1e-14 and Heps_ana_vs_fd_op_err < 1e-6
            and f_wb_ana > 1e-3 and weyl_lb_ana > 0.95
            and weyl_margin_ana >= -1e-12 and weyl_margin_fd >= -1e-12
            and float(ev_Heps_ana[0]) > 0.95
        ),
    }

    # SO(3) K=3 relational vs external breaking
    singlet = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    T_plus = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    T_zero = np.array([0.0, 1.0, 1.0, 0.0], dtype=complex) / math.sqrt(2.0)
    T_minus = np.array([0.0, 0.0, 0.0, 1.0], dtype=complex)
    sigs = [SX, SY, SZ]
    d_vec = [0.5 * (np.kron(s, I2) - np.kron(I2, s)) for s in sigs]
    J_vec = [0.5 * (np.kron(s, I2) + np.kron(I2, s)) for s in sigs]
    U_gr_base = np.column_stack([
        (singlet - 1j * T_zero) / math.sqrt(2.0), (T_plus + T_minus) / math.sqrt(2.0),
        (singlet + 1j * T_zero) / math.sqrt(2.0), (T_plus - T_minus) / math.sqrt(2.0),
    ])
    P_gr24 = np.diag([1.0, 1.0, 0.0, 0.0]).astype(complex)
    gr24_basis = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for i in [0, 1]:
        for j in [2, 3]:
            H1 = np.zeros((4, 4), dtype=complex); H1[i, j] = inv_rt2; H1[j, i] = inv_rt2
            H2 = np.zeros((4, 4), dtype=complex); H2[i, j] = -1j * inv_rt2; H2[j, i] = 1j * inv_rt2
            gr24_basis.extend([H1, H2])
    sing3 = kron_list([singlet, singlet, singlet]).ravel()

    def build_V3(H_128):
        U_ev = expm(-1j * H_128)
        return np.column_stack([U_ev @ np.kron(I2[:, s], sing3) for s in range(2)]).reshape(2, 4, 4, 4, 2)

    def defect_k3_gr24(V5, Mp1, Mp2, Mp3):
        Mm1, Mm2, Mm3 = I4 - Mp1, I4 - Mp2, I4 - Mp3
        E_ppp = np.einsum("sabci,aA,bB,cC,sABCj->ij", V5.conj(), Mp1, Mp2, Mp3, V5, optimize=True)
        E_mmm = np.einsum("sabci,aA,bB,cC,sABCj->ij", V5.conj(), Mm1, Mm2, Mm3, V5, optimize=True)
        return float(np.real(np.trace(herm(I2 - E_ppp - E_mmm))) / 2.0)

    def gr_proj(U_ref, th8):
        U = U_ref @ expm(1j * sum(th8[k] * gr24_basis[k] for k in range(8)))
        return herm(U @ P_gr24 @ U.conj().T)

    g_iso = 0.45
    H_iso3 = g_iso * (
        sum(kron_list([sigs[i], d_vec[i], I4, I4]) for i in range(3))
        + sum(kron_list([sigs[i], I4, d_vec[i], I4]) for i in range(3))
        + sum(kron_list([sigs[i], I4, I4, d_vec[i]]) for i in range(3))
    )
    V5_iso3 = build_V3(H_iso3)
    res_iso3 = minimize(lambda th: defect_k3_gr24(V5_iso3, gr_proj(U_gr_base, th), gr_proj(U_gr_base, th), gr_proj(U_gr_base, th)),
                        np.zeros(8), method="BFGS", options={"gtol": 1e-10, "maxiter": 120})
    U_iso3_opt = U_gr_base @ expm(1j * sum(res_iso3.x[k] * gr24_basis[k] for k in range(8)))
    hess_iso3_s3 = fd_grad_hess(lambda th: defect_k3_gr24(V5_iso3, gr_proj(U_iso3_opt, th), gr_proj(U_iso3_opt, th), gr_proj(U_iso3_opt, th)), 8)
    assert hess_iso3_s3["min_hessian_eig"] > -1e-6 and hess_iso3_s3["nullspace_dim_moduli"] == 3

    H_1axis = H_iso3 + 0.35 * (kron_list([SZ, d_vec[2], I4, I4]) + kron_list([SZ, I4, d_vec[2], I4]) + kron_list([SZ, I4, I4, d_vec[2]]))
    V5_1ax = build_V3(H_1axis)
    res_1ax = minimize(lambda th: defect_k3_gr24(V5_1ax, gr_proj(U_gr_base, th), gr_proj(U_gr_base, th), gr_proj(U_gr_base, th)),
                       np.zeros(8), method="BFGS", options={"gtol": 1e-10, "maxiter": 150})
    U_1ax_opt = U_gr_base @ expm(1j * sum(res_1ax.x[k] * gr24_basis[k] for k in range(8)))
    hess_1ax = fd_grad_hess(lambda th: defect_k3_gr24(V5_1ax, gr_proj(U_1ax_opt, th), gr_proj(U_1ax_opt, th), gr_proj(U_1ax_opt, th)), 8)
    assert hess_1ax["nullspace_dim_moduli"] == 1

    r1 = np.array([0.0, 0.0, 1.0]); r2 = np.array([1.0, 0.0, 0.0]); r3 = np.array([0.3, 0.9, 0.3]); r3 /= np.linalg.norm(r3)
    r_dot = lambda v_ops, rv: sum(rv[k] * v_ops[k] for k in range(3))
    H_nc_ext = (
        H_iso3 + 0.40 * kron_list([r_dot(sigs, r1), r_dot(d_vec, r1), I4, I4])
        + 0.25 * kron_list([r_dot(sigs, r2), I4, r_dot(d_vec, r2), I4])
        + 0.30 * kron_list([r_dot(sigs, r3), I4, I4, r_dot(d_vec, r3)])
        + 0.20 * (kron_list([I2, r_dot(J_vec, r2), I4, I4]) + kron_list([I2, I4, r_dot(J_vec, r2), I4]) + kron_list([I2, I4, I4, r_dot(J_vec, r2)]))
    )
    V5_nc = build_V3(H_nc_ext)
    res_nc = minimize(lambda th: defect_k3_gr24(V5_nc, gr_proj(U_gr_base, th), gr_proj(U_gr_base, th), gr_proj(U_gr_base, th)),
                      np.zeros(8), method="BFGS", options={"gtol": 1e-10, "maxiter": 200})
    U_nc_opt = U_gr_base @ expm(1j * sum(res_nc.x[k] * gr24_basis[k] for k in range(8)))
    hess_nc = fd_grad_hess(lambda th: defect_k3_gr24(V5_nc, gr_proj(U_nc_opt, th), gr_proj(U_nc_opt, th), gr_proj(U_nc_opt, th)), 8)
    assert hess_nc["nullspace_dim_moduli"] == 0 and hess_nc["min_hessian_eig"] > 1e-3

    # Relational globally SO(3)-invariant K=3
    H_d1d2 = sum(kron_list([I2, d_vec[i], d_vec[i], I4]) for i in range(3))
    H_d2d3 = sum(kron_list([I2, I4, d_vec[i], d_vec[i]]) for i in range(3))
    H_chir = sum(sgn * kron_list([I2, d_vec[i], d_vec[j], d_vec[k]])
                 for i, j, k, sgn in [(0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0), (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0)])
    H_rel = herm(H_iso3 + 0.20 * H_d1d2 + 0.15 * H_d2d3 + 0.25 * H_chir)
    V5_rel = build_V3(H_rel)
    res_rel0 = minimize(lambda th: defect_k3_gr24(V5_rel, gr_proj(U_gr_base, th), gr_proj(U_gr_base, th), gr_proj(U_gr_base, th)),
                        np.zeros(8), method="BFGS", options={"gtol": 1e-10, "maxiter": 150})
    U_rel_base = U_gr_base @ expm(1j * sum(res_rel0.x[k] * gr24_basis[k] for k in range(8)))
    P_rel_1 = herm(U_rel_base @ P_gr24 @ U_rel_base.conj().T)

    def rel_rot_defect(ang6):
        R2 = expm(-1j * (ang6[0] * J_vec[0] + ang6[1] * J_vec[1] + ang6[2] * J_vec[2]))
        R3 = expm(-1j * (ang6[3] * J_vec[0] + ang6[4] * J_vec[1] + ang6[5] * J_vec[2]))
        return defect_k3_gr24(V5_rel, P_rel_1, herm(R2 @ P_rel_1 @ R2.conj().T), herm(R3 @ P_rel_1 @ R3.conj().T))

    res_rel_ang = minimize(rel_rot_defect, np.zeros(6), method="BFGS", options={"gtol": 1e-11, "maxiter": 200})
    a = res_rel_ang.x
    R2_s = expm(-1j * (a[0] * J_vec[0] + a[1] * J_vec[1] + a[2] * J_vec[2]))
    R3_s = expm(-1j * (a[3] * J_vec[0] + a[4] * J_vec[1] + a[5] * J_vec[2]))
    P2_s = herm(R2_s @ P_rel_1 @ R2_s.conj().T); P3_s = herm(R3_s @ P_rel_1 @ R3_s.conj().T)

    hess_rel_6 = fd_grad_hess(lambda da: defect_k3_gr24(
        V5_rel, P_rel_1,
        herm(expm(-1j * (da[0] * J_vec[0] + da[1] * J_vec[1] + da[2] * J_vec[2])) @ P2_s @ expm(+1j * (da[0] * J_vec[0] + da[1] * J_vec[1] + da[2] * J_vec[2]))),
        herm(expm(-1j * (da[3] * J_vec[0] + da[4] * J_vec[1] + da[5] * J_vec[2])) @ P3_s @ expm(+1j * (da[3] * J_vec[0] + da[4] * J_vec[1] + da[5] * J_vec[2]))),
    ), 6)
    def rot9_pert(da9):
        Rg = expm(-1j * (da9[0] * J_vec[0] + da9[1] * J_vec[1] + da9[2] * J_vec[2]))
        dR2 = expm(-1j * (da9[3] * J_vec[0] + da9[4] * J_vec[1] + da9[5] * J_vec[2]))
        dR3 = expm(-1j * (da9[6] * J_vec[0] + da9[7] * J_vec[1] + da9[8] * J_vec[2]))
        return defect_k3_gr24(V5_rel, herm(Rg @ P_rel_1 @ Rg.conj().T),
                              herm(Rg @ dR2 @ P2_s @ dR2.conj().T @ Rg.conj().T),
                              herm(Rg @ dR3 @ P3_s @ dR3.conj().T @ Rg.conj().T))
    hess_rot9 = fd_grad_hess(rot9_pert, 9)
    assert hess_rel_6["nullspace_dim_moduli"] == 0 and hess_rot9["nullspace_dim_moduli"] == 3

    out["so3_k3_relational_vs_external_breaking"] = {
        "pure_isotropic_k3_nullspace_dim": hess_iso3_s3["nullspace_dim_moduli"],
        "one_axis_z_nullspace_dim": hess_1ax["nullspace_dim_moduli"],
        "external_noncoplanar_nullspace_dim": hess_nc["nullspace_dim_moduli"],
        "external_noncoplanar_min_hessian_eig": hess_nc["min_hessian_eig"],
        "relational_6d_orientations_hessian": hess_rel_6,
        "relational_full_9d_rotations_hessian": hess_rot9,
    }
    return out


# =============================================================================
# 1.7: Non-Abelian SU(3) 8^(x)3 Intertwiner No-Go + Exact O_TT / O_DD / O_TD
# =============================================================================
def audit_su3_intertwiner_and_bilocals():
    _, f, d_sym, L_adj, _ = build_su_nc_structure_constants(3)
    I8 = np.eye(8, dtype=complex)
    G_ops = [kron_list([L_adj[A], I8, I8]) + kron_list([I8, L_adj[A], I8]) + kron_list([I8, I8, L_adj[A]]) for A in range(8)]
    evC, _ = eigh(herm(sum(GA @ GA for GA in G_ops)), driver="evd")
    sing_dim = int(np.sum(evC < 1e-9))
    assert sing_dim == 2

    ket_f = f.reshape(512).astype(complex); f_norm_sq = float(np.sum(f * f)); ket_f /= math.sqrt(f_norm_sq)
    ket_d = d_sym.reshape(512).astype(complex); d_norm_sq = float(np.sum(d_sym * d_sym)); ket_d /= math.sqrt(d_norm_sq)
    assert abs(f_norm_sq - 24.0) < 1e-13 and abs(d_norm_sq - 40.0 / 3.0) < 1e-13
    assert abs(complex(np.vdot(ket_f, ket_d))) < 1e-14

    # Exact 512x512 bilocal operators O_TT, O_DD, O_TD on 8_0 (x) 8_1 (x) 8_2
    # (T^E)_{BC} = -i f_{EBC} = L_adj[E], (D^E)_{BC} = d_{EBC}
    D_adj = [d_sym[E].astype(complex) for E in range(8)]
    O_TT_64 = herm(sum(np.kron(L_adj[E], L_adj[E]) for E in range(8)))
    O_DD_64 = herm(sum(np.kron(D_adj[E], D_adj[E]) for E in range(8)))
    O_TD_64 = herm(0.5 * sum(np.kron(L_adj[E], D_adj[E]) - np.kron(D_adj[E], L_adj[E]) for E in range(8)))
    O_comm_64 = herm(1j * (O_DD_64 @ O_TD_64 - O_TD_64 @ O_DD_64))

    O_TT_512 = np.kron(I8, O_TT_64)
    O_DD_512 = np.kron(I8, O_DD_64)
    O_TD_512 = np.kron(I8, O_TD_64)
    O_comm_512 = np.kron(I8, O_comm_64)

    # Check exact SU(3) gauge-invariance of O_TT, O_DD, O_TD, O_comm
    L12_ops = [np.kron(L_adj[A], I8) + np.kron(I8, L_adj[A]) for A in range(8)]
    comm_TT = max(float(np.linalg.norm(O_TT_64 @ M - M @ O_TT_64, ord="fro")) for M in L12_ops)
    comm_DD = max(float(np.linalg.norm(O_DD_64 @ M - M @ O_DD_64, ord="fro")) for M in L12_ops)
    comm_TD = max(float(np.linalg.norm(O_TD_64 @ M - M @ O_TD_64, ord="fro")) for M in L12_ops)
    comm_Ocomm = max(float(np.linalg.norm(O_comm_64 @ M - M @ O_comm_64, ord="fro")) for M in L12_ops)
    assert max(comm_TT, comm_DD, comm_TD, comm_Ocomm) < 1e-13

    # Exact 2x2 matrices in orthonormal {|f>, |d>} basis & subspace leakage check
    B_fd = np.column_stack([ket_f, ket_d])  # 512 x 2
    Q_fd = np.eye(512, dtype=complex) - B_fd @ B_fd.conj().T
    M_TT = B_fd.conj().T @ O_TT_512 @ B_fd
    M_DD = B_fd.conj().T @ O_DD_512 @ B_fd
    M_TD = B_fd.conj().T @ O_TD_512 @ B_fd
    M_comm = B_fd.conj().T @ O_comm_512 @ B_fd
    leak_Ocomm = float(np.linalg.norm(Q_fd @ O_comm_512 @ B_fd, ord="fro"))
    leak_ODD = float(np.linalg.norm(Q_fd @ O_DD_512 @ B_fd, ord="fro"))
    leak_OTD = float(np.linalg.norm(Q_fd @ O_TD_512 @ B_fd, ord="fro"))

    M_TT_exact = -1.5 * I2
    M_DD_exact = np.diag([5.0 / 6.0, -0.5]).astype(complex)
    M_TD_exact = (-0.5 * math.sqrt(5.0)) * SY
    M_comm_exact = (-2.0 * math.sqrt(5.0) / 3.0) * SX
    err_OTT = float(np.linalg.norm(M_TT - M_TT_exact, ord="fro"))
    err_ODD = float(np.linalg.norm(M_DD - M_DD_exact, ord="fro"))
    err_OTD = float(np.linalg.norm(M_TD - M_TD_exact, ord="fro"))
    err_Ocomm = float(np.linalg.norm(M_comm - M_comm_exact, ord="fro"))
    assert err_OTT < 1e-14 and err_ODD < 1e-14 and err_OTD < 1e-14 and err_Ocomm < 1e-14
    assert max(leak_Ocomm, leak_ODD, leak_OTD) < 1e-14

    # Explicit witness |psi_+-> = (|f> +- |d>)/sqrt(2): indistinguishable under {O_TT, O_DD, O_TD},
    # separated by -+ 2*sqrt(5)/3 under O_comm = i[O_DD, O_TD] (completing Bloch-sphere tomography!)
    psi_p = (ket_f + ket_d) / math.sqrt(2.0)
    psi_m = (ket_f - ket_d) / math.sqrt(2.0)
    diff_pm_OTT = abs(float(np.real(np.vdot(psi_p, O_TT_512 @ psi_p) - np.vdot(psi_m, O_TT_512 @ psi_m))))
    diff_pm_ODD = abs(float(np.real(np.vdot(psi_p, O_DD_512 @ psi_p) - np.vdot(psi_m, O_DD_512 @ psi_m))))
    diff_pm_OTD = abs(float(np.real(np.vdot(psi_p, O_TD_512 @ psi_p) - np.vdot(psi_m, O_TD_512 @ psi_m))))
    exp_p_Ocomm = float(np.real(np.vdot(psi_p, O_comm_512 @ psi_p)))
    exp_m_Ocomm = float(np.real(np.vdot(psi_m, O_comm_512 @ psi_m)))
    assert max(diff_pm_OTT, diff_pm_ODD, diff_pm_OTD) < 1e-14
    assert abs(exp_p_Ocomm - (-2.0 * math.sqrt(5.0) / 3.0)) < 1e-14
    assert abs(exp_m_Ocomm - (+2.0 * math.sqrt(5.0) / 3.0)) < 1e-14

    # Color-SWAP W12_col and S2-oriented bilocal tomography Z_loc (x) J_fd, K_fd
    idx_3 = np.arange(512).reshape(8, 8, 8)
    perm_12 = np.transpose(idx_3, (0, 2, 1)).reshape(512)
    W12_col = np.zeros((512, 512), dtype=complex); W12_col[perm_12, np.arange(512)] = 1.0
    C2_12_full = np.kron(I8, herm(sum(M @ M for M in L12_ops)))
    Va = f.reshape(8, 64) / math.sqrt(3.0)
    Vs = d_sym.reshape(8, 64) / math.sqrt(5.0 / 3.0)
    J_fd_full = np.kron(I8, herm(Vs.T @ Va + Va.T @ Vs))
    K_fd_full = np.kron(I8, herm(-1j * (Vs.T @ Va - Va.T @ Vs)))

    rng = np.random.default_rng(20261204)
    rand_local_ops = [herm(rng.standard_normal((16, 16)) + 1j * rng.standard_normal((16, 16))) / 4.0 for _ in range(20)]
    rho1_ref = np.kron(0.5 * I2, I8 / 8.0)
    ket_d_3 = ket_d.reshape(8, 8, 8); ket_f_3 = ket_f.reshape(8, 8, 8)
    max_rho_dev = 0.0; max_local_spread = 0.0; max_c2_dev = 0.0; max_tomo_err = 0.0
    ref_exps = None
    for th, ph in [(0.0, 0.0), (math.pi, 0.0), (0.5 * math.pi, 0.0), (0.5 * math.pi, 0.5 * math.pi), (1.13, 0.77), (2.09, 2.31)]:
        bc = math.cos(0.5 * th); ac = np.exp(1j * ph) * math.sin(0.5 * th)
        psi_full = np.zeros((2, 2, 8, 8, 8), dtype=complex)
        psi_full[0, 1] = (bc * ket_d_3 + ac * ket_f_3) / math.sqrt(2.0)
        psi_full[1, 0] = (bc * ket_d_3 - ac * ket_f_3) / math.sqrt(2.0)
        rho_P1 = np.einsum("abijk,cbimk->ajcm", psi_full, psi_full.conj(), optimize=True).reshape(16, 16)
        rho_P2 = np.einsum("abijk,acijn->bkcn", psi_full, psi_full.conj(), optimize=True).reshape(16, 16)
        max_rho_dev = max(max_rho_dev, float(np.linalg.norm(rho_P1 - rho1_ref, ord="fro")), float(np.linalg.norm(rho_P2 - rho1_ref, ord="fro")))
        exps = np.array([float(np.real(np.trace(O @ rho_P1))) for O in rand_local_ops])
        if ref_exps is None:
            ref_exps = exps
        else:
            max_local_spread = max(max_local_spread, float(np.max(np.abs(exps - ref_exps))))
        p01 = psi_full[0, 1].reshape(512); p10 = psi_full[1, 0].reshape(512)
        exp_c2 = float(np.real(np.vdot(p01, C2_12_full @ p01) + np.vdot(p10, C2_12_full @ p10)))
        exp_W = float(np.real(np.vdot(p01, W12_col @ p01) + np.vdot(p10, W12_col @ p10)))
        exp_J = float(np.real(np.vdot(p01, J_fd_full @ p01) - np.vdot(p10, J_fd_full @ p10)))
        exp_K = float(np.real(np.vdot(p01, K_fd_full @ p01) - np.vdot(p10, K_fd_full @ p10)))
        max_c2_dev = max(max_c2_dev, abs(exp_c2 - 3.0))
        max_tomo_err = max(max_tomo_err, abs(exp_W - math.cos(th)), abs(exp_J - math.sin(th) * math.cos(ph)), abs(exp_K - math.sin(th) * math.sin(ph)))

    assert max_rho_dev < 1e-14 and max_local_spread < 1e-14 and max_c2_dev < 1e-13 and max_tomo_err < 1e-13
    return {
        "dim_color_8x8x8": 512,
        "dim_intertwiner_singlet_subspace": sing_dim,
        "sum_f_sq": f_norm_sq,
        "sum_d_sq": d_norm_sq,
        "max_single_probe_rho_dev_over_U2": max_rho_dev,
        "max_20_random_local_obs_spread": max_local_spread,
        "max_C2_R12_dev_from_3": max_c2_dev,
        "max_bloch_tomography_err": max_tomo_err,
        "bilocal_O_TT_2x2_real": np.real(M_TT).tolist(),
        "bilocal_O_DD_2x2_real": np.real(M_DD).tolist(),
        "bilocal_O_TD_2x2_imag": np.imag(M_TD).tolist(),
        "bilocal_O_comm_2x2_real": np.real(M_comm).tolist(),
        "O_TT_err_vs_minus_3_over_2_I2": err_OTT,
        "O_DD_err_vs_diag_5_6_minus_1_2": err_ODD,
        "O_TD_err_vs_minus_sqrt5_over_2_sigma_y": err_OTD,
        "O_comm_err_vs_minus_2sqrt5_over_3_sigma_x": err_Ocomm,
        "O_comm_subspace_leakage_fro": leak_Ocomm,
        "O_DD_OTD_subspace_leakage_max_fro": max(leak_ODD, leak_OTD),
        "psi_pm_indistinguishable_max_diff_OTT_ODD_OTD": max(diff_pm_OTT, diff_pm_ODD, diff_pm_OTD),
        "psi_plus_O_comm_expectation": exp_p_Ocomm,
        "psi_minus_O_comm_expectation": exp_m_Ocomm,
        "psi_pm_O_comm_separation": exp_m_Ocomm - exp_p_Ocomm,
        "O_DD_spectral_gap_f_vs_d": float(np.real(M_DD[0, 0] - M_DD[1, 1])),
        "bilocal_gauge_comm_max_err": max(comm_TT, comm_DD, comm_TD, comm_Ocomm),
    }


# =============================================================================
# 1.8: ADM / Quadratic Recoil Clock Dressing, Prop 1(b) Cesaro Pareto & Gisin Wall
# =============================================================================
def audit_adm_clock_cesaro_and_gisin():
    E_diag = np.array([0.0, 0.85, 1.37, 1.91, 2.48, 3.12, 3.79, 4.55], dtype=float)
    rng_h = np.random.default_rng(20260303)
    V_mix = herm(rng_h.standard_normal((8, 8)) + 1j * rng_h.standard_normal((8, 8)))
    np.fill_diagonal(V_mix, 0.0)
    evals_BH, _ = eigh(herm(np.diag(E_diag) + 0.12 * V_mix))
    H_BH_eig = np.diag(evals_BH).astype(complex)
    d_BH = 8; I_BH = np.eye(d_BH, dtype=complex)
    w_boltz = np.exp(-evals_BH); w_boltz /= np.sum(w_boltz)
    rho_BH_th = np.diag(w_boltz).astype(complex)

    N_c = 96; L_E = 48.0; dE_clk = L_E / N_c
    E_grid = (np.arange(N_c) - N_c // 2) * dE_clk
    dt_clk = 2.0 * math.pi / L_E
    t_grid = (np.arange(N_c) - N_c // 2) * dt_clk
    F_mat = np.exp(+1j * np.outer(E_grid, t_grid)) / math.sqrt(N_c)
    H_clk_E = np.diag(E_grid).astype(complex); I_clk = np.eye(N_c, dtype=complex)
    S_shift_blocks = [F_mat @ np.diag(np.exp(1j * evals_BH[n] * t_grid)) @ F_mat.conj().T for n in range(d_BH)]

    def dress_op(A_bh):
        res = np.zeros((d_BH * N_c, d_BH * N_c), dtype=complex)
        for m in range(d_BH):
            for n in range(d_BH):
                if abs(A_bh[m, n]) > 1e-15:
                    res[m * N_c:(m + 1) * N_c, n * N_c:(n + 1) * N_c] = A_bh[m, n] * (
                        F_mat @ np.diag(np.exp(1j * (evals_BH[m] - evals_BH[n]) * t_grid)) @ F_mat.conj().T
                    )
        return res

    U_mix_bh, _ = np.linalg.qr(rng_h.standard_normal((d_BH, d_BH)) + 1j * rng_h.standard_normal((d_BH, d_BH)))
    P_BH_noncomm = herm(U_mix_bh[:, :4] @ U_mix_bh[:, :4].conj().T)
    phi_bulk = np.exp(-0.5 * ((E_grid - 2.0) / 1.5) ** 2).astype(complex); phi_bulk /= np.linalg.norm(phi_bulk)
    H_tot_0 = np.kron(H_BH_eig, I_clk) + np.kron(I_BH, H_clk_E)
    P_dress = dress_op(P_BH_noncomm)
    comm_H_Pdress = H_tot_0 @ P_dress - P_dress @ H_tot_0
    state_test = np.kron(np.ones(d_BH, dtype=complex) / math.sqrt(d_BH), phi_bulk)
    energy_comm_err = float(np.linalg.norm(comm_H_Pdress @ state_test))
    adm_full_op_norm = float(np.linalg.norm(comm_H_Pdress, ord=2))
    assert energy_comm_err < 1e-11 and adm_full_op_norm > 1.0

    # Quadratic recoil clock H_probe = p_P^2 / (2 m_P) >= 0
    pos_idx = np.where(E_grid >= 0.0)[0]
    Pi_plus = np.zeros((N_c, N_c), dtype=complex); Pi_plus[pos_idx, pos_idx] = 1.0
    Pi_plus_tot = np.kron(I_BH, Pi_plus)
    V_int_bh = herm(P_BH_noncomm - 0.5 * I_BH)
    U_tot_dyn = np.kron(np.diag(np.exp(-1j * 1.2 * evals_BH)), np.diag(np.exp(-1j * 1.2 * E_grid))) @ dress_op(expm(-1j * 1.2 * 0.75 * V_int_bh))

    m_P = 1.0
    E_pos = E_grid[pos_idx] + 0.5 * dE_clk
    p_pos = np.sqrt(2.0 * m_P * E_pos)
    phi_quad = np.zeros(N_c, dtype=complex)
    phi_quad[pos_idx] = ((m_P / (2.0 * E_pos)) ** 0.25) * np.exp(-0.5 * ((p_pos - 4.5) / 0.40) ** 2)
    phi_quad /= np.linalg.norm(phi_quad)
    rho_q_init = np.kron(rho_BH_th, np.outer(phi_quad, phi_quad.conj()))
    rho_q_raw = herm(Pi_plus_tot @ U_tot_dyn @ rho_q_init @ U_tot_dyn.conj().T @ Pi_plus_tot)
    quad_surv = float(np.real(np.trace(rho_q_raw)))
    rho_q_post = herm(rho_q_raw / quad_surv)
    H_quad_full = np.zeros((N_c, N_c), dtype=complex); H_quad_full[pos_idx, pos_idx] = (p_pos ** 2) / (2.0 * m_P)
    p_op_full = np.zeros((N_c, N_c), dtype=complex); p_op_full[pos_idx, pos_idx] = p_pos
    dE_BH_quad = float(np.real(np.trace(np.kron(H_BH_eig, I_clk) @ (rho_q_post - rho_q_init))))
    dE_kin_quad = float(np.real(np.trace(np.kron(I_BH, H_quad_full) @ (rho_q_post - rho_q_init))))
    dp_quad = float(np.real(np.trace(np.kron(I_BH, p_op_full) @ (rho_q_post - rho_q_init))))
    quad_recoil_err = abs(dE_BH_quad + dE_kin_quad)
    assert quad_surv > 0.999999 and quad_recoil_err < 1e-6 and dp_quad < -0.02

    # Paper 7 Eq. (1) delta_F + delta_B = 1 & Prop 1(b) uniform Cesaro Pareto frontier
    def compute_exact_delta_FB(I_star_list, E_list):
        dF = 0.0; dB = 0.0
        for x, Ex in enumerate(E_list):
            IxEx = herm(I_star_list[x](Ex))
            PhiEx = herm(sum(fn(Ex) for fn in I_star_list))
            diff_F = herm(Ex - IxEx); diff_B = herm(PhiEx - IxEx)
            evE, VE = eigh(herm(Ex))
            keepE = evE > 1e-12
            if np.any(~keepE) and float(np.linalg.norm(VE[:, ~keepE].conj().T @ diff_B @ VE[:, ~keepE], ord=2)) > 1e-10:
                dB = math.inf
            if np.any(keepE):
                inv_sE = VE[:, keepE] @ np.diag(1.0 / np.sqrt(evE[keepE])) @ VE[:, keepE].conj().T
                dF = max(dF, float(np.max(eigh(herm(inv_sE @ diff_F @ inv_sE), eigvals_only=True))))
                if math.isfinite(dB):
                    dB = max(dB, float(np.max(eigh(herm(inv_sE @ diff_B @ inv_sE), eigvals_only=True))))
        return max(0.0, dF), max(0.0, dB)

    F_bh = np.exp(-2j * math.pi * np.outer(np.arange(d_BH), np.arange(d_BH)) / d_BH) / math.sqrt(d_BH)
    P_mub_0 = herm(F_bh[:, :4] @ F_bh[:, :4].conj().T); P_mub_1 = herm(I_BH - P_mub_0)
    T_hor = 12.0; t_samp = np.linspace(-T_hor, T_hor, 241)
    dE_mat = evals_BH[:, None] - evals_BH[None, :]
    sinc_T = np.where(np.abs(dE_mat) < 1e-12, 1.0, np.sin(dE_mat * T_hor) / np.where(np.abs(dE_mat) < 1e-12, 1.0, dE_mat * T_hor))

    pareto_rows = []
    for lam_p in [1.0, 0.85, 0.70, 0.50, 0.30, 0.15, 0.05]:
        E0 = herm(lam_p * P_mub_0 + 0.5 * (1.0 - lam_p) * I_BH); E1 = herm(I_BH - E0)
        I_opt = [lambda A, rt=0.25 * P_mub_0, Ex=E0: float(np.real(np.trace(rt @ A))) * Ex,
                 lambda A, rt=0.25 * P_mub_1, Ex=E1: float(np.real(np.trace(rt @ A))) * Ex]
        dF, dB = compute_exact_delta_FB(I_opt, [E0, E1])
        eta_T = max(float(np.linalg.norm(herm(Ex * sinc_T) - float(np.real(np.trace(rho_BH_th @ Ex))) * I_BH, ord=2)) for Ex in [E0, E1])
        D_clk_T = max(float(np.linalg.norm(Ex * (np.exp(1j * dE_mat * ts) - 1.0), ord=2)) for Ex in [E0, E1] for ts in t_samp)
        assert D_clk_T + dF >= 0.5 - eta_T - 1e-12
        if lam_p < 1.0:
            assert abs(dF + dB - 1.0) < 1e-12
        pareto_rows.append({
            "lambda": lam_p, "delta_F": dF, "delta_B": dB, "delta_F_plus_delta_B": dF + dB,
            "Delta_clock_T": D_clk_T, "eta_T_cesaro": eta_T, "prop1b_margin": (D_clk_T + dF) - (0.5 - eta_T),
        })

    # Gisin nonlinear state-update signaling bound
    P_z0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=complex)
    P_z1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=complex)
    P_x0 = 0.5 * (I2 + SX); P_x1 = 0.5 * (I2 - SX)
    def nl_map(rho, eps):
        w0 = float(np.real(np.trace(rho @ P_z0)))
        num = rho + eps * w0 * P_z0
        return herm(num / float(np.real(np.trace(num))))
    gisin_sweep = []
    for eps in [1e-6, 1e-4, 1e-2, 1e-1]:
        rhoB_Z = 0.5 * nl_map(P_z0, eps) + 0.5 * nl_map(P_z1, eps)
        rhoB_X = 0.5 * nl_map(P_x0, eps) + 0.5 * nl_map(P_x1, eps)
        trace_norm = float(np.sum(np.abs(eigh(herm(rhoB_Z - rhoB_X), eigvals_only=True))))
        trace_dist = 0.5 * trace_norm
        analytic_norm = 0.5 * eps / (1.0 + 0.5 * eps)
        analytic_dist = 0.25 * eps / (1.0 + 0.5 * eps)
        assert abs(trace_dist - analytic_dist) < 1e-14 and abs(trace_norm - analytic_norm) < 1e-14
        gisin_sweep.append({
            "eps": eps,
            "superluminal_trace_dist": trace_dist,
            "superluminal_trace_norm_L1": trace_norm,
            "analytic_trace_dist": analytic_dist,
            "analytic_err": abs(trace_dist - analytic_dist),
        })

    return {
        "adm_wavepacket_comm_residual": energy_comm_err,
        "adm_full_768d_operator_norm": adm_full_op_norm,
        "adm_clock_commutator_scope_note": (
            "Finite-grid periodic FFT boundary wrap-around on the full 768D (8x96) Hilbert space drives "
            "||[H_tot, P_dress]||_op (~23.98), whereas centered interior clock wavepackets with negligible "
            "boundary amplitude conserve total ADM energy to machine precision (~6.38e-15)."
        ),
        "quadratic_recoil_survival_prob": quad_surv,
        "quadratic_recoil_dE_BH": dE_BH_quad,
        "quadratic_recoil_dE_kin": dE_kin_quad,
        "quadratic_recoil_dp": dp_quad,
        "quadratic_recoil_conservation_err": quad_recoil_err,
        "prop1b_pareto_rows": pareto_rows,
        "max_eta_T": max(r["eta_T_cesaro"] for r in pareto_rows),
        "min_prop1b_margin": min(r["prop1b_margin"] for r in pareto_rows),
        "gisin_nonlinear_sweep": gisin_sweep,
        "evals_BH_for_state_count": evals_BH.tolist(),
    }


# =============================================================================
# 1.9 (NEW Category B-1): BH Merger Mass-Loss Re-Observation Probability Audit
# =============================================================================
def audit_category_b1_merger_mass_loss(su4_model=None):
    """
    Microscopic unitary black-hole merger mass-loss model (M_pre -> M_post + Delta M_rad)
    across radiated mass fraction f_rad = Delta M_rad / M_pre in [0, 0.5]:
      Part A (4-qubit QND broadcast H_S (x) H_A (x) H_B (x) H_R):
        Step 1 (Pre-merger broadcast): U_pre couples S to both infaller A and exterior B via QND broadcasting (angle = 0.45*pi).
        Step 2 (Merger radiation emission): U_rad(f_rad) = cos(th) I - i sin(th) SWAP_{BR} (th = arcsin(sqrt(f_rad)))
                unitarily transfers radiated fraction f_rad from exterior B into escaping GW modes R at null infinity,
                commuting strictly with infaller A's local algebra!
      Part B (Effective SU(2)-gauged neutral-adjoint-messenger singlet sector H_sing(7) (x) H_A(2) (x) H_B(2) (x) H_R(2), dim 56):
        Same phenomenological unitary partial-SWAP radiation channel U_BR(f_rad) acting directly on exterior probe B
        inside the effective SU(2) core-Gauss-singlet dynamics (omega_1 = omega_2 = 6.0, g_1 = g_2 = 0.5).
      Checks:
        (i) Global purity Tr(rho^2) === 1.000 (unitary conservation);
        (ii) Infaller A's local reduced state rho_A(f_rad) remains strictly smooth & invariant
             (zero 'spatial holes', trace distance 0.5*||rho_A(f_rad) - rho_A(0)||_1 < 1e-14; plus tidal-coupled
             control showing smooth full-rank non-degenerate spectrum across all f_rad);
        (iii) Exterior B's optimal intersubjective agreement probability P_agree^{opt}(f_rad) = 1 - delta_{AB}^{opt}(f_rad)
              and exterior state-discrimination fidelity F_B(f_rad) decrease strictly and monotonically with f_rad!
    """
    angle_pre = 0.45 * math.pi
    U_pre = expm(-1j * 0.5 * angle_pre * (kron_list([SZ, SX, I2, I2]) + kron_list([SZ, I2, SX, I2])))
    # Unitary excitation/coherence transfer between exterior B and escaping radiation R:
    # H_exch = (1/2)(SX_B (x) SX_R + SY_B (x) SY_R) swaps |1>_B |0>_R <-> |0>_B |1>_R with prob sin^2(theta) = f_rad!
    # In the pointer basis (SY eigenbasis), use U_sy-rotated swap generator so pointer outcomes radiate cleanly!
    U_sy = np.array([[1.0, 1.0], [1j, -1j]], dtype=complex) / math.sqrt(2.0)
    SWAP_2 = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    # Hermitian generator with exp(-i * th * H_swap) = cos(th) I - i sin(th) SWAP_eff on |pointer_x, 0_R>:
    # Specifically, SWAP_BR has eigenvalues +1 (dim 3) and -1 (dim 1), so U_bs(th) = cos(th)*I - i*sin(th)*SWAP_BR
    # Wait: (cos th I - i sin th SWAP)^dag (cos th I - i sin th SWAP) = I (EXACTLY UNITARY for every theta!),
    # and on |psi>_B |0>_R it gives cos(th)|psi>_B|0>_R - i sin(th)|0>_B|psi>_R, transferring probability sin^2(th) = f_rad to R!
    # Verify exact unitarity!
    ket000 = np.zeros(8, dtype=complex); ket000[0] = 1.0  # |0>_A |0>_B |0>_R

    # Initial BH state: equal superposition |+>_S = (|0>+|1>)/sqrt(2) (and full 2D isometry for average defect)
    psi_S_init = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    f_grid = [0.0, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50]

    rows = []
    rho_A_ref = None
    prev_P_agree = 2.0
    prev_disc_B = 2.0

    for f_rad in f_grid:
        th = math.asin(math.sqrt(f_rad))
        U_BR = math.cos(th) * I4 - 1j * math.sin(th) * SWAP_2
        assert float(np.linalg.norm(U_BR.conj().T @ U_BR - I4, ord="fro")) < 1e-14
        U_rad = kron_list([I2, I2, U_BR])
        # Verify exact causal commutation with infaller A's local algebra
        for opA in [SX, SY, SZ]:
            OA = kron_list([I2, opA, I2, I2])
            assert float(np.linalg.norm(U_rad @ OA - OA @ U_rad, ord="fro")) < 1e-14

        U_tot = U_rad @ U_pre
        V_iso = np.column_stack([U_tot @ np.kron(I2[:, s], ket000) for s in range(2)])  # (16, 2)
        assert float(np.linalg.norm(V_iso.conj().T @ V_iso - I2, ord="fro")) < 1e-13

        # Global pure state for |+>_S input -> verify unit global purity
        psi_tot = V_iso @ psi_S_init
        global_purity = float(np.real(np.vdot(psi_tot, psi_tot)) ** 2)
        assert abs(global_purity - 1.0) < 1e-13

        # Reduced state on infaller A (tracing out S, B, R): reshape (2_S, 2_A, 2_B, 2_R)
        t4 = psi_tot.reshape(2, 2, 2, 2)
        rho_A = herm(np.einsum("sabr,sAbr->aA", t4, t4.conj()))
        ev_A = np.maximum(eigh(rho_A, eigvals_only=True), 0.0)
        purity_A = float(np.real(np.trace(rho_A @ rho_A)))
        S_vN_A = float(-np.sum(ev_A[ev_A > 1e-15] * np.log(ev_A[ev_A > 1e-15])))
        if rho_A_ref is None:
            rho_A_ref = rho_A
        infaller_A_trace_dist_from_f0 = 0.5 * float(np.sum(np.abs(eigh(herm(rho_A - rho_A_ref), eigvals_only=True))))
        assert infaller_A_trace_dist_from_f0 < 1e-14

        # Also check smooth tidal-coupled infaller control U_tidal = exp(-i * 0.2 * f_rad * SZ_S (x) SZ_A):
        U_tid = expm(-1j * 0.2 * f_rad * kron_list([SZ, SZ, I2, I2]))
        t4_tid = (U_tid @ psi_tot).reshape(2, 2, 2, 2)
        rho_A_tid = herm(np.einsum("sabr,sAbr->aA", t4_tid, t4_tid.conj()))
        min_eig_A_tidal = float(np.min(eigh(rho_A_tid, eigvals_only=True)))
        assert min_eig_A_tidal > 0.35  # smooth full-rank algebra, zero spatial holes!

        # Optimal A-B intersubjective agreement probability after tracing out escaping radiation R:
        # V_iso reshaped to (2_S, 2_A, 2_B, 2_R, 2_Sin) -> group (S, R) as env dim 4
        V_env = np.transpose(V_iso.reshape(2, 2, 2, 2, 2), (0, 3, 1, 2, 4)).reshape(4, 2, 2, 2)
        def def_AB(uA, uB):
            Vt = np.einsum("ax,by,eabi->exyi", uA.conj(), uB.conj(), V_env, optimize=True)
            Vt_d = np.diagonal(Vt, axis1=1, axis2=2)
            E_ag = herm(np.einsum("eix,ejx->ij", Vt_d.conj(), Vt_d, optimize=True))
            return float(np.real(np.trace(I2 - E_ag)) / 2.0)

        delta_opt, UA_opt, UB_opt = optimize_unitaries(def_AB, 2, symmetric_s2=False, n_starts=6)
        P_agree_opt = 1.0 - delta_opt
        P_agree_fixed_sy = 1.0 - def_AB(U_sy, U_sy)

        # Exterior B marginal state discrimination norm ||E_B(0) - E_B(1)||_op for optimal B PVM
        P0_B = np.outer(UB_opt[:, 0], UB_opt[:, 0].conj())
        E0_B = herm(V_iso.conj().T @ kron_list([I2, I2, P0_B, I2]) @ V_iso)
        ev_B = eigh(E0_B, eigvals_only=True)
        disc_B = float(ev_B[-1] - ev_B[0])

        # Complementary radiation R state discrimination norm (information carried to null infinity!)
        P0_R = np.outer(U_sy[:, 0], U_sy[:, 0].conj())
        E0_R = herm(V_iso.conj().T @ kron_list([I2, I2, I2, P0_R]) @ V_iso)
        ev_R = eigh(E0_R, eigvals_only=True)
        disc_R = float(ev_R[-1] - ev_R[0])

        # Verify strict monotonic decrease of exterior re-observation fidelity & agreement!
        assert P_agree_opt < prev_P_agree - 1e-6
        assert disc_B < prev_disc_B - 1e-6
        prev_P_agree = P_agree_opt
        prev_disc_B = disc_B

        rows.append({
            "f_rad_deltaM_over_M": f_rad,
            "global_unitary_purity": global_purity,
            "infaller_A_trace_dist_from_f0": infaller_A_trace_dist_from_f0,
            "infaller_A_purity": purity_A,
            "infaller_A_entropy": S_vN_A,
            "infaller_A_tidal_min_eig": min_eig_A_tidal,
            "exterior_B_optimal_P_agree": P_agree_opt,
            "exterior_B_fixed_sy_P_agree": P_agree_fixed_sy,
            "exterior_B_state_disc_norm": disc_B,
            "radiated_GW_state_disc_norm": disc_R,
        })

    # Part B: Effective SU(2) core-Gauss-singlet sector (dim 7 x 2 x 2 x 2 = 56) partial-SWAP radiation sweep
    su4_merger_rows = []
    if su4_model is not None:
        ops = su4_model["ops"]
        d_c = su4_model["dim_color_singlet"]
        O_rec = math.cos(0.4) * SZ + math.sin(0.4) * SY
        O_asym_p = 0.5 * (np.kron(SX, SY) - np.kron(SY, SX))
        H_su4 = herm(
            0.5 * kron_list([ops["bh_adj_n"], I2, I2])
            + 6.0 * kron_list([ops["n1"], I2, I2]) + 6.0 * kron_list([ops["n2"], I2, I2])
            + kron_list([ops["meas1"], SX, I2]) + kron_list([ops["meas2"], I2, SX])
            + 0.5 * kron_list([ops["hyb1"], O_rec, I2]) + 0.5 * kron_list([ops["hyb2"], I2, O_rec])
            + 0.15 * kron_list([ops["bridge"], SX, SX]) + 0.15 * np.kron(ops["cub_f"], O_asym_p)
        )
        U_su4_pre = np.kron(expm(-1j * 0.25 * math.pi * H_su4), I2)  # acts on (color(7), A(2), B(2)) (x) I_R(2)
        ket0_R = np.array([1.0, 0.0], dtype=complex)
        ket00_AB = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
        init_su4_0 = np.kron(np.kron(su4_model["v_s0"], ket00_AB), ket0_R)
        init_su4_1 = np.kron(np.kron(su4_model["v_s1"], ket00_AB), ket0_R)
        psi_pre_0 = U_su4_pre @ init_su4_0
        psi_pre_1 = U_su4_pre @ init_su4_1
        psi_pre_plus = (psi_pre_0 + psi_pre_1) / math.sqrt(2.0)

        rho_A_su4_ref = None
        prev_su4_P = 2.0
        I_c = np.eye(d_c, dtype=complex)
        for f_rad in f_grid:
            th = math.asin(math.sqrt(f_rad))
            U_BR = math.cos(th) * I4 - 1j * math.sin(th) * SWAP_2
            U_rad_su4 = kron_list([I_c, I2, U_BR])
            p0 = U_rad_su4 @ psi_pre_0
            p1 = U_rad_su4 @ psi_pre_1
            p_plus = U_rad_su4 @ psi_pre_plus
            t4_s = p_plus.reshape(d_c, 2, 2, 2)
            rho_A_s = herm(np.einsum("cabr,cAbr->aA", t4_s, t4_s.conj()))
            if rho_A_su4_ref is None:
                rho_A_su4_ref = rho_A_s
            td_A_s = 0.5 * float(np.sum(np.abs(eigh(herm(rho_A_s - rho_A_su4_ref), eigvals_only=True))))
            assert td_A_s < 1e-14

            # Group (color_singlet(7), R(2)) as env dim 14 -> (14, 2_A, 2_B, 2_Sin)
            V_su4_env = np.transpose(np.column_stack([p0, p1]).reshape(d_c, 2, 2, 2, 2), (0, 3, 1, 2, 4)).reshape(2 * d_c, 2, 2, 2)
            def def_su4_AB(uA, uB):
                Vt = np.einsum("ax,by,eabi->exyi", uA.conj(), uB.conj(), V_su4_env, optimize=True)
                Vt_d = np.diagonal(Vt, axis1=1, axis2=2)
                E_ag = herm(np.einsum("eix,ejx->ij", Vt_d.conj(), Vt_d, optimize=True))
                return float(np.real(np.trace(I2 - E_ag)) / 2.0)
            d_opt_s, _, UB_opt_s = optimize_unitaries(def_su4_AB, 2, symmetric_s2=False, n_starts=6)
            P_opt_s = 1.0 - d_opt_s
            assert P_opt_s < prev_su4_P - 1e-6
            prev_su4_P = P_opt_s
            # Exterior B vs escaping radiation R state discrimination norms on the 56-dim singlet model
            V_su4_iso = np.column_stack([p0, p1])  # (56, 2)
            P0_B_s = np.outer(UB_opt_s[:, 0], UB_opt_s[:, 0].conj())
            E0_B_s = herm(V_su4_iso.conj().T @ kron_list([I_c, I2, P0_B_s, I2]) @ V_su4_iso)
            ev_B_s = eigh(E0_B_s, eigvals_only=True)
            disc_B_s = float(ev_B_s[-1] - ev_B_s[0])
            P0_R_s = np.outer(U_sy[:, 0], U_sy[:, 0].conj())
            E0_R_s = herm(V_su4_iso.conj().T @ kron_list([I_c, I2, I2, P0_R_s]) @ V_su4_iso)
            ev_R_s = eigh(E0_R_s, eigvals_only=True)
            disc_R_s = float(ev_R_s[-1] - ev_R_s[0])
            su4_merger_rows.append({
                "f_rad_deltaM_over_M": f_rad,
                "eff_su2_infaller_A_trace_dist_from_f0": td_A_s,
                "eff_su2_infaller_A_min_eig": float(np.min(eigh(rho_A_s, eigvals_only=True))),
                "eff_su2_exterior_B_optimal_P_agree": P_opt_s,
                "eff_su2_exterior_B_state_disc_norm": disc_B_s,
                "eff_su2_radiated_GW_state_disc_norm": disc_R_s,
            })

    return {
        "channel_scope": "phenomenological_unitary_partial_SWAP_radiation_leakage_toy_channel (U_BR = cos(th) I - i sin(th) SWAP_BR; Delta rho_A === 0 analytically)",
        "angle_pre": angle_pre,
        "f_rad_sweep": rows,
        "eff_su2_gauss_singlet_merger_sweep": su4_merger_rows,
        "infaller_A_zero_spatial_holes_confirmed": bool(
            all(r["infaller_A_trace_dist_from_f0"] < 1e-14 and r["infaller_A_tidal_min_eig"] > 0.35 for r in rows)
            and all(r["eff_su2_infaller_A_trace_dist_from_f0"] < 1e-14 and r["eff_su2_infaller_A_min_eig"] > 0.35 for r in su4_merger_rows)
        ),
        "exterior_reobservation_strictly_monotonic_decreasing": bool(
            all(rows[i + 1]["exterior_B_optimal_P_agree"] < rows[i]["exterior_B_optimal_P_agree"] for i in range(len(rows) - 1))
            and all(rows[i + 1]["exterior_B_state_disc_norm"] < rows[i]["exterior_B_state_disc_norm"] for i in range(len(rows) - 1))
            and all(su4_merger_rows[i + 1]["eff_su2_exterior_B_optimal_P_agree"] < su4_merger_rows[i]["eff_su2_exterior_B_optimal_P_agree"] for i in range(len(su4_merger_rows) - 1))
        ),
        "P_agree_drop_f0_to_f0p5": rows[0]["exterior_B_optimal_P_agree"] - rows[-1]["exterior_B_optimal_P_agree"],
        "eff_su2_P_agree_drop_f0_to_f0p5": (
            su4_merger_rows[0]["eff_su2_exterior_B_optimal_P_agree"] - su4_merger_rows[-1]["eff_su2_exterior_B_optimal_P_agree"]
            if su4_merger_rows else None
        ),
    }


# =============================================================================
# 1.10 (NEW Category B-2): Finite-Region / Type II_1 State-Count Finiteness
# =============================================================================
def audit_category_b2_finite_region_typeII1(evals_BH):
    """
    Verifies both finite-N microcanonical state-count finiteness under fixed E_tot + bounded-below
    recoil H_P = p_P^2 / (2 m_P) >= 0 in finite box L, AND N -> infty CLPW Type II_1 finite
    normalized trace tau_hat(Pi_+) = int_0^infty e^{-beta E} dE = 1/beta < infty (matching Lean 4
    theorems `typeII1_clock_trace_integral` and `typeII1_discrete_clock_tsum`!).
    """
    evals_bh = np.asarray(evals_BH, dtype=float)
    evals_bh = evals_bh - float(np.min(evals_bh))  # shift ground state to 0
    m_P = 1.0

    # Part 1: Finite-N exact microcanonical state counting Omega(E_tot, L)
    micro_rows = []
    for L_box in [2.0, 4.0, 8.0]:
        for E_tot in [2.0, 4.0, 6.0, 8.0, 10.0]:
            count = 0
            for e_bh in evals_bh:
                rem = E_tot - e_bh
                if rem >= 0.0:
                    # p_k = pi * k / L_box (k = 1, 2, ...), E_k = p_k^2 / (2 m_P) <= rem
                    k_max = int(math.floor((L_box / math.pi) * math.sqrt(2.0 * m_P * rem)))
                    count += k_max
            assert count > 0 and math.isfinite(count)
            micro_rows.append({
                "L_box": L_box, "E_tot": E_tot,
                "exact_microstate_count_Omega": count,
                "S_micro_log_Omega": math.log(count),
            })

    # Part 2: Type II_1 normalized trace tau_hat(Pi_+) = 1/beta vs discrete sum & Type II_infty divergence
    typeII1_convergence = []
    for beta in [0.5, 1.0, 2.0]:
        exact_integral = 1.0 / beta
        steps = []
        for dE in [0.5, 0.2, 0.1, 0.05, 0.01, 0.002]:
            exact_tsum = dE / (1.0 - math.exp(-beta * dE))
            # Direct finite truncation sum up to E_max = 60 / beta (truncation tail < e^{-60} ~ 1e-26)
            K_max = int(math.ceil(60.0 / (beta * dE)))
            k_arr = np.arange(K_max + 1, dtype=float)
            direct_sum = float(dE * np.sum(np.exp(-beta * k_arr * dE)))
            assert exact_tsum > exact_integral  # Lean 4 theorem `typeII1_discrete_clock_tsum`!
            assert abs(direct_sum - exact_tsum) < 1e-12
            rel_err = abs(exact_tsum - exact_integral) / exact_integral
            steps.append({
                "dE": dE,
                "discrete_tsum": exact_tsum,
                "direct_sum_err": abs(direct_sum - exact_tsum),
                "excess_over_1_over_beta": exact_tsum - exact_integral,
                "rel_err_vs_integral": rel_err,
            })
        assert steps[-1]["rel_err_vs_integral"] < 2.1e-3
        # Contrast with unbounded Type II_infty trace divergence: store BOTH symmetric [-E_cut, +E_cut]
        # and half-bounded [-E_cut, +infty) integrals explicitly to match Theorem 3(b) verbatim!
        unbounded_growth = [
            {
                "E_cut": Ec,
                "unbounded_trace_int_sym_pm_Ecut": float((math.exp(beta * Ec) - math.exp(-beta * Ec)) / beta),
                "unbounded_trace_int_half_bounded_to_inf": float(math.exp(beta * Ec) / beta),
            }
            for Ec in [2.0, 5.0, 10.0, 20.0]
        ]
        assert unbounded_growth[-1]["unbounded_trace_int_half_bounded_to_inf"] > 1e4 * exact_integral
        typeII1_convergence.append({
            "beta": beta,
            "exact_typeII1_trace_1_over_beta": exact_integral,
            "discrete_convergence": steps,
            "unbounded_typeIIinfty_divergence": unbounded_growth,
        })

    return {
        "finite_N_microcanonical_counts": micro_rows,
        "typeII1_finite_trace_convergence": typeII1_convergence,
        "strict_riemann_bound_verified_all_steps": bool(
            all(
                step["discrete_tsum"] > row["exact_typeII1_trace_1_over_beta"]
                and step["direct_sum_err"] < 1e-12
                for row in typeII1_convergence
                for step in row["discrete_convergence"]
            )
            and all(row["discrete_convergence"][-1]["rel_err_vs_integral"] < 2.1e-3 for row in typeII1_convergence)
        ),
        "finiteness_vs_typeIIinfty_divergence_confirmed": bool(
            all(r["exact_microstate_count_Omega"] > 0 and math.isfinite(r["exact_microstate_count_Omega"]) for r in micro_rows)
            and all(
                row["unbounded_typeIIinfty_divergence"][-1]["unbounded_trace_int_half_bounded_to_inf"]
                > 1e4 * row["exact_typeII1_trace_1_over_beta"]
                for row in typeII1_convergence
            )
        ),
    }


def audit_complex_bell_born_rule():
    """
    Direct physical rank-1 PVM Born-rule audit for Theorem 1(a) complex phase conjugation
    and Theorem 1(c) fixed-input channel-equivariance scope:
      1. Exact complex Bell pair |Psi> = (|00> + i|11>)/sqrt(2) (G_01 = i/2, gamma = i)
         at U(pi/2, pi/4) = exp[i(theta/2)(sin(phi)*SX - cos(phi)*SY)]: verifies direct
         projector Born probability == corrected Eq. (1) == corrected Eq. (2) == 1.0 (< 1e-15),
         contrasted with wrong-sign Eq. (2) == 0.0.
      2. Multi-point sweep across pure (|gamma|=1) and mixed (|gamma|<1, e.g. 0.6*exp(0.7i))
         complex coherences verifying Born == Eq. (1) == Eq. (2) (< 1e-14) and minimal-curvature
         direction phi_0 = +arg(gamma)/2.
      3. Fixed-input channel-equivariance counterexample (d=K=3, V|a>=|a>_E|aaa>, branch weights
         (1/2, 1/3, 1/6)): V is strictly S_3-equivariant as a channel, yet 45-deg mixing U_12 of
         labels (1,2) gives P_agree = 3/8 = 0.375 whereas swapping labels (1,3) on measurement
         (U -> R_13 U_12) gives P_agree = 5/8 = 0.625 (diff = 0.25), while a symmetry-preserving
         uniform input (1/3, 1/3, 1/3) preserves P_agree = 0.5 identically.
    """
    def qubit_rot(theta, phi):
        U_expm = expm(1j * 0.5 * theta * (math.sin(phi) * SX - math.cos(phi) * SY))
        c = math.cos(0.5 * theta)
        s = math.sin(0.5 * theta)
        U_cf = np.array([
            [c, -np.exp(-1j * phi) * s],
            [np.exp(1j * phi) * s, c],
        ], dtype=complex)
        assert float(np.linalg.norm(U_expm - U_cf, ord="fro")) < 1e-15
        return U_expm

    def born_eq1_eq2_k2d2(gamma, theta, phi):
        r2 = abs(gamma) ** 2
        assert r2 <= 1.0 + 1e-15
        rem = math.sqrt(max(0.0, 1.0 - r2))
        L = np.array([
            [1.0 / math.sqrt(2.0), gamma / math.sqrt(2.0)],
            [0.0, rem / math.sqrt(2.0)],
        ], dtype=complex)
        G = L.conj().T @ L
        G_target = 0.5 * np.array([[1.0, gamma], [np.conj(gamma), 1.0]], dtype=complex)
        assert float(np.linalg.norm(G - G_target, ord="fro")) < 1e-15

        # Full state |Psi> = sum_{r, a} L_{r,a} |r>_E |a, a> in C^2 x C^2 x C^2
        psi = np.zeros(8, dtype=complex)
        for r in range(2):
            for a in range(2):
                psi[(r * 2 + a) * 2 + a] = L[r, a]

        U = qubit_rot(theta, phi)
        P_born = 0.0
        for x in range(2):
            Pi_x = np.outer(U[:, x], U[:, x].conj())
            op_x = kron_list([I2, Pi_x, Pi_x])
            P_born += float(np.real(np.vdot(psi, op_x @ psi)))

        # Direct Lean broadcastAmp convention: A_r(x) = sum_a L_{r,a} (conj(U_{a,x}))^2
        P_amp = 0.0
        for x in range(2):
            for r in range(2):
                amp = sum(L[r, a] * (np.conj(U[a, x]) ** 2) for a in range(2))
                P_amp += float(abs(amp) ** 2)

        # Corrected Eq. (1): sum_{x,a,b} G_{ab} (U_{ax} conj(U_{bx}))^2
        P_eq1 = 0.0
        for x in range(2):
            for a in range(2):
                for b in range(2):
                    P_eq1 += G[a, b] * ((U[a, x] * np.conj(U[b, x])) ** 2)
        P_eq1 = float(np.real(P_eq1))

        # Corrected Eq. (2): 1 - (1/2) * (1 - Re(gamma * exp(-2i*phi))) * sin^2(theta)
        P_eq2 = float(1.0 - 0.5 * (1.0 - np.real(gamma * np.exp(-2j * phi))) * (math.sin(theta) ** 2))
        P_eq2_wrong = float(1.0 - 0.5 * (1.0 - np.real(gamma * np.exp(+2j * phi))) * (math.sin(theta) ** 2))
        return P_born, P_amp, P_eq1, P_eq2, P_eq2_wrong

    # 1. Exact complex Bell pair counterexample: gamma = i, theta = pi/2, phi = pi/4
    p_born_cb, p_amp_cb, p_eq1_cb, p_eq2_cb, p_wrong_cb = born_eq1_eq2_k2d2(1j, 0.5 * math.pi, 0.25 * math.pi)
    cb_vals = (1.0, p_born_cb, p_amp_cb, p_eq1_cb, p_eq2_cb)
    cb_max_disc = max(abs(a - b) for a in cb_vals for b in cb_vals)
    assert cb_max_disc < 1e-15 and abs(p_wrong_cb - 0.0) < 1e-15

    # 2. Multi-point sweep across complex (gamma, theta, phi)
    gammas_sweep = [
        ("pure_1", 1.0 + 0.0j),
        ("pure_i", 1j),
        ("pure_exp_1p1i", np.exp(1.1j)),
        ("pure_exp_m0p85i", np.exp(-0.85j)),
        ("mixed_0p6_exp_0p7i", 0.6 * np.exp(0.7j)),
        ("mixed_0p85_exp_m1p3i", 0.85 * np.exp(-1.3j)),
        ("incoherent_0", 0.0 + 0.0j),
    ]
    angles_base = [
        (0.37, 0.23),
        (0.5 * math.pi, 0.25 * math.pi),
        (1.19, -0.64),
        (2.05, 1.31),
    ]
    max_born_vs_eq1 = 0.0
    max_born_vs_eq2 = 0.0
    max_born_vs_amp = 0.0
    max_flat_dir_err = 0.0
    n_sweep_pts = 0
    rep_rows = []
    for lbl, gam in gammas_sweep:
        phi_opt = 0.5 * float(np.angle(gam))
        test_angles = angles_base + [(0.5 * math.pi, phi_opt), (1.07, phi_opt)]
        for th, ph in test_angles:
            pb, pa, pe1, pe2, pw = born_eq1_eq2_k2d2(gam, th, ph)
            max_born_vs_eq1 = max(max_born_vs_eq1, abs(pb - pe1))
            max_born_vs_eq2 = max(max_born_vs_eq2, abs(pb - pe2))
            max_born_vs_amp = max(max_born_vs_amp, abs(pb - pa))
            n_sweep_pts += 1
            if abs(ph - phi_opt) < 1e-15:
                expected_min_def = 1.0 - 0.5 * (1.0 - abs(gam)) * (math.sin(th) ** 2)
                max_flat_dir_err = max(max_flat_dir_err, abs(pb - expected_min_def))
        if lbl in ("pure_exp_1p1i", "mixed_0p6_exp_0p7i"):
            pb_r, _, pe1_r, pe2_r, pw_r = born_eq1_eq2_k2d2(gam, 0.5 * math.pi, phi_opt)
            rep_rows.append({
                "label": lbl,
                "gamma_abs": float(abs(gam)),
                "gamma_arg_rad": float(np.angle(gam)),
                "theta": 0.5 * math.pi,
                "phi_opt_half_arg": phi_opt,
                "P_agree_born": pb_r,
                "P_agree_eq1": pe1_r,
                "P_agree_eq2": pe2_r,
                "wrong_sign_eq2_value": pw_r,
                "max_abs_err": max(abs(pb_r - pe1_r), abs(pb_r - pe2_r)),
            })
    assert max_born_vs_eq1 < 1e-14 and max_born_vs_eq2 < 1e-14 and max_born_vs_amp < 1e-14 and max_flat_dir_err < 1e-14

    # 3. Fixed-input channel-equivariance counterexample (d=K=3, V|a>=|a>_E|aaa>)
    I3 = np.eye(3, dtype=complex)
    V_d3k3 = np.zeros((81, 3), dtype=complex)
    for a in range(3):
        V_d3k3[((a * 3 + a) * 3 + a) * 3 + a, a] = 1.0
    assert float(np.linalg.norm(V_d3k3.conj().T @ V_d3k3 - I3, ord="fro")) < 1e-15

    # Swap of labels 1 and 3 (0-indexed 0 and 2) and full S_3 channel-equivariance verification
    R_swap13 = np.array([
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    ], dtype=complex)
    chan_equiv_err = float(np.linalg.norm(
        kron_list([R_swap13, R_swap13, R_swap13, R_swap13]) @ V_d3k3 - V_d3k3 @ R_swap13,
        ord="fro",
    ))
    assert chan_equiv_err < 1e-15
    for perm in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
        P_perm = np.zeros((3, 3), dtype=complex)
        for col, row in enumerate(perm):
            P_perm[row, col] = 1.0
        assert float(np.linalg.norm(
            kron_list([P_perm, P_perm, P_perm, P_perm]) @ V_d3k3 - V_d3k3 @ P_perm,
            ord="fro",
        )) < 1e-15

    c45 = 1.0 / math.sqrt(2.0)
    U_mix12 = np.array([
        [c45, -c45, 0.0],
        [c45, c45, 0.0],
        [0.0, 0.0, 1.0],
    ], dtype=complex)
    U_swap13_mix12 = R_swap13 @ U_mix12

    def eval_d3k3_agree(weights, U_mat):
        psi_in = np.sqrt(np.asarray(weights, dtype=float)).astype(complex)
        psi_out = V_d3k3 @ psi_in
        P_born = 0.0
        for x in range(3):
            Pi_x = np.outer(U_mat[:, x], U_mat[:, x].conj())
            op_x = kron_list([I3, Pi_x, Pi_x, Pi_x])
            P_born += float(np.real(np.vdot(psi_out, op_x @ psi_out)))
        # Full corrected Eq. (1) using explicit input-contracted Kraus tensor L_d3[r, a] = <r, aaa | psi_out>
        L_d3 = np.zeros((3, 3), dtype=complex)
        for r in range(3):
            for a in range(3):
                L_d3[r, a] = psi_out[((r * 3 + a) * 3 + a) * 3 + a]
        G_d3 = L_d3.conj().T @ L_d3
        P_eq1 = float(np.real(sum(
            G_d3[a, b] * ((U_mat[a, x] * np.conj(U_mat[b, x])) ** 3)
            for x in range(3) for a in range(3) for b in range(3)
        )))
        return P_born, P_eq1

    w_asym = [1.0 / 2.0, 1.0 / 3.0, 1.0 / 6.0]
    p_mix12_born, p_mix12_eq1 = eval_d3k3_agree(w_asym, U_mix12)
    p_swap13_born, p_swap13_eq1 = eval_d3k3_agree(w_asym, U_swap13_mix12)
    p_diff_asym = p_swap13_born - p_mix12_born

    w_unif = [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]
    p_unif_mix12, p_unif_mix12_eq1 = eval_d3k3_agree(w_unif, U_mix12)
    p_unif_swap13, p_unif_swap13_eq1 = eval_d3k3_agree(w_unif, U_swap13_mix12)
    d3k3_eq1_err = max(
        abs(p_mix12_born - p_mix12_eq1),
        abs(p_swap13_born - p_swap13_eq1),
        abs(p_unif_mix12 - p_unif_mix12_eq1),
        abs(p_unif_swap13 - p_unif_swap13_eq1),
    )
    assert abs(p_mix12_born - 0.375) < 1e-15
    assert abs(p_swap13_born - 0.625) < 1e-15
    assert abs(p_diff_asym - 0.25) < 1e-15
    assert abs(p_unif_mix12 - 0.5) < 1e-15 and abs(p_unif_swap13 - 0.5) < 1e-15
    assert d3k3_eq1_err < 1e-15

    return {
        "exact_complex_bell_counterexample": {
            "state": "(|00> + i|11>)/sqrt(2), G_01 = i/2, gamma = i",
            "theta": 0.5 * math.pi,
            "phi": 0.25 * math.pi,
            "P_agree_direct_projector_born": p_born_cb,
            "P_agree_direct_amp_born": p_amp_cb,
            "P_agree_corrected_eq1": p_eq1_cb,
            "P_agree_corrected_eq2": p_eq2_cb,
            "wrong_sign_eq2_value": p_wrong_cb,
            "max_discrepancy": cb_max_disc,
        },
        "complex_gamma_multipoint_sweep": {
            "num_points": n_sweep_pts,
            "max_born_vs_eq1_err": max_born_vs_eq1,
            "max_born_vs_eq2_err": max_born_vs_eq2,
            "max_born_vs_amp_err": max_born_vs_amp,
            "max_flat_direction_phi_plus_half_arg_err": max_flat_dir_err,
            "representative_points": rep_rows,
        },
        "d3_k3_fixed_input_channel_equivariance_counterexample": {
            "channel": "V|a> = |a>_E |aaa> (d=K=3, S_3-equivariant channel)",
            "branch_weights_symmetry_breaking": w_asym,
            "channel_S3_swap13_equivariance_err": chan_equiv_err,
            "P_agree_45deg_mix_labels_1_2": p_mix12_born,
            "P_agree_after_swap_labels_1_3_on_measurement": p_swap13_born,
            "P_agree_shift_under_channel_symmetry_R13": p_diff_asym,
            "uniform_input_control_mix_1_2": p_unif_mix12,
            "uniform_input_control_after_swap_1_3": p_unif_swap13,
            "uniform_input_control_abs_diff": abs(p_unif_swap13 - p_unif_mix12),
            "max_born_vs_eq1_err": d3k3_eq1_err,
        },
        "complex_bell_and_equivariance_audit_verified": bool(
            cb_max_disc < 1e-15
            and abs(p_wrong_cb) < 1e-15
            and max_born_vs_eq1 < 1e-14
            and max_born_vs_eq2 < 1e-14
            and max_born_vs_amp < 1e-14
            and max_flat_dir_err < 1e-14
            and chan_equiv_err < 1e-15
            and d3k3_eq1_err < 1e-15
            and abs(p_mix12_born - 0.375) < 1e-15
            and abs(p_swap13_born - 0.625) < 1e-15
            and abs(p_diff_asym - 0.25) < 1e-15
            and abs(p_unif_swap13 - p_unif_mix12) < 1e-15
        ),
    }


def run():
    t0 = time.perf_counter()
    su4 = build_suN_singlet_sector(2)
    su5 = build_suN_singlet_sector(3)

    sweep_specs = [(6.0, 0.5), (3.0, 0.5), (1.5, 0.8), (0.8, 1.2), (0.4, 1.6), (0.15, 2.0), (0.05, 2.5)]
    infaller_sweeps = {}
    for lbl, mdl in [("eff_su2_adjoint_messenger", su4), ("eff_su3_adjoint_messenger", su5)]:
        infaller_sweeps[lbl] = [
            {
                "omega_A": om1, "g_A": g1, "eta_A": g1 / om1,
                **{k: ev[k] for k in ["occ_open_string_w1", "delta_fixed_exterior_basis_avg",
                                      "delta_probe1_reopt_vs_fixed_B2", "delta_joint_opt_avg"]},
                "min_hessian_eig": ev["hessian_full_u2x2"]["min_hessian_eig"],
            }
            for om1, g1 in sweep_specs
            for ev in [eval_suN_dynamics(mdl, omega1=om1, omega2=6.0, g1=g1, g2=0.5, compute_sequential=False)]
        ]

    adm_res = audit_adm_clock_cesaro_and_gisin()
    cat_b1 = audit_category_b1_merger_mass_loss(su4)
    cat_b2 = audit_category_b2_finite_region_typeII1(adm_res["evals_BH_for_state_count"])

    cpl_base = audit_baseline_cpl_rigidity()
    mp_bench = audit_multiprobe_benchmark()
    su4_g = audit_gauss_with_vs_without_su4(su4)
    su4_dir = eval_suN_dynamics(su4, omega1=6.0, omega2=6.0, g1=0.5, g2=0.5)
    su4_iso = audit_suN_isotropic_in_singlet_sector(su4)
    su5_dir = eval_suN_dynamics(su5, omega1=6.0, omega2=6.0, g1=0.5, g2=0.5)
    su5_iso = audit_suN_isotropic_in_singlet_sector(su5)
    k2_k3 = audit_k2_vs_k3_and_so3()
    complex_bell = audit_complex_bell_born_rule()
    su3_int = audit_su3_intertwiner_and_bilocals()

    res = {
        "meta": {
            "module": "mod1_multiprobe_qrf_clock.py",
            "seed": 20261204,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS", ""),
        },
        "baseline_cpl_rigidity": cpl_base,
        "multiprobe_benchmarks": mp_bench,
        "eff_su2_adjoint_messenger": {
            "model_scope": "effective_SU2_gauged_neutral_adjoint_messenger_singlet (core SU(2) Gauss law, 1+adj neutral messengers, 1/sqrt(d_adj) normalization)",
            "core_gauge_group": "SU(2)",
            "gauss_projected_vs_unprojected": su4_g,
            "exterior_directional": su4_dir,
            "exterior_so3_isotropic": su4_iso,
        },
        "eff_su3_adjoint_messenger": {
            "model_scope": "effective_SU3_gauged_neutral_adjoint_messenger_singlet (core SU(3) Gauss law, 1+adj neutral messengers, 1/sqrt(d_adj) normalization isolating 0.075 symmetric cubic d_ABC channel)",
            "core_gauge_group": "SU(3)",
            "symmetric_cubic_d_coupling": 0.075,
            "exterior_directional": su5_dir,
            "exterior_so3_isotropic": su5_iso,
        },
        "infaller_A_vs_exterior_B2_sweep": infaller_sweeps,
        "k2_vs_k3_and_so3_relational": k2_k3,
        "complex_bell_born_rule_audit": complex_bell,
        "su3_intertwiner_and_bilocals": su3_int,
        "adm_clock_cesaro_and_gisin": adm_res,
        "category_B1_merger_mass_loss_reobservation": cat_b1,
        "category_B2_finite_region_typeII1_state_count": cat_b2,
        "verdict": {
            "baseline_cpl_rigidity_verified": bool(
                all(
                    cpl_base[f"kraus_rank_{r}"]["computed_moduli_dim"] == r * (r - 1)
                    and cpl_base[f"kraus_rank_{r}"]["max_layer1_residual"] < 1e-13
                    and cpl_base[f"kraus_rank_{r}"]["max_modular_omega0_residual"] < 1e-13
                    for r in [2, 3]
                )
            ),
            "multiprobe_k2_vs_k3_rigidity_verified": bool(
                k2_k3["bell_k2_vs_ghz_k3_degenerate_kraus"]["ghz_breaks_o2_moduli"]
                and k2_k3["k3_near_broadcast_weyl_perturbation"]["weyl_bound_strictly_positive_and_verified"]
                and k2_k3["so3_k3_relational_vs_external_breaking"]["relational_6d_orientations_hessian"]["nullspace_dim_moduli"] == 0
                and k2_k3["so3_k3_relational_vs_external_breaking"]["relational_full_9d_rotations_hessian"]["nullspace_dim_moduli"] == 3
                and mp_bench["su2_isotropic_continuous_counterexample"]["hessian_s2_diag_gr24"]["nullspace_dim_moduli"] == 3
                and mp_bench["degenerate_bh_macroshell"]["micro_refinement_moduli_dim"] == 4
                and complex_bell["complex_bell_and_equivariance_audit_verified"]
            ),
            "eff_su2_su3_gauss_singlet_and_infaller_sweep_verified": bool(
                su4_g["singlet_sector_closure_err"] < 1e-12
                and su4_g["delta_unprojected_with_20pct_colored_leakage"] > su4_g["delta_unprojected_singlet_init"] + 0.05
                and su4_dir["hessian_full_u2x2"]["nullspace_dim_moduli"] == 0
                and su5_dir["hessian_full_u2x2"]["nullspace_dim_moduli"] == 0
                and su4_iso["gr24_hessian"]["nullspace_dim_moduli"] == 3
                and su5_iso["gr24_hessian"]["nullspace_dim_moduli"] == 3
                and infaller_sweeps["eff_su2_adjoint_messenger"][-1]["delta_joint_opt_avg"] > infaller_sweeps["eff_su2_adjoint_messenger"][0]["delta_joint_opt_avg"]
                and infaller_sweeps["eff_su3_adjoint_messenger"][-1]["delta_joint_opt_avg"] > infaller_sweeps["eff_su3_adjoint_messenger"][0]["delta_joint_opt_avg"]
            ),
            "su3_intertwiner_and_512d_bilocals_verified": bool(
                su3_int["dim_intertwiner_singlet_subspace"] == 2
                and su3_int["max_single_probe_rho_dev_over_U2"] < 1e-14
                and su3_int["max_bloch_tomography_err"] < 1e-13
                and su3_int["O_TT_err_vs_minus_3_over_2_I2"] < 1e-14
                and su3_int["O_DD_err_vs_diag_5_6_minus_1_2"] < 1e-14
                and su3_int["O_TD_err_vs_minus_sqrt5_over_2_sigma_y"] < 1e-14
                and su3_int["O_comm_err_vs_minus_2sqrt5_over_3_sigma_x"] < 1e-14
                and su3_int["O_comm_subspace_leakage_fro"] < 1e-14
            ),
            "adm_clock_cesaro_and_gisin_bound_verified": bool(
                adm_res["adm_wavepacket_comm_residual"] < 1e-11
                and adm_res["adm_full_768d_operator_norm"] > 1.0
                and adm_res["quadratic_recoil_survival_prob"] > 0.999999
                and adm_res["quadratic_recoil_conservation_err"] < 1e-6
                and adm_res["min_prop1b_margin"] >= -1e-12
                and all(r["analytic_err"] < 1e-14 for r in adm_res["gisin_nonlinear_sweep"])
            ),
            "partial_swap_radiation_leakage_benchmark_verified": bool(
                cat_b1["infaller_A_zero_spatial_holes_confirmed"]
                and cat_b1["exterior_reobservation_strictly_monotonic_decreasing"]
            ),
            "category_B2_finite_region_typeII1_verified": bool(
                cat_b2["strict_riemann_bound_verified_all_steps"]
                and cat_b2["finiteness_vs_typeIIinfty_divergence_confirmed"]
            ),
        },
    }
    res["meta"]["runtime_sec"] = round(time.perf_counter() - t0, 4)
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
