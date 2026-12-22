#!/usr/bin/env python3
"""
Chapter 5 deterministic verification suite (script 09):
  1. 16F Matsubara Pfaffian finite-cutoff L_7 A symmetrization (Pf^2 = det,
     corrected dimensional classification d <= 5 non-negative, 6 <= d <= 8 real +-1,
     d = 9 complex, and L_7 A determinant sign tracking at d = 6).
  2. Transverse fluctuation protection O(eps^{9 - k}) around random su(2)
     Gaussian k = 3 (3-axis, slopes 6.0 / 12.0) and k = 4 (4-axis, slopes 5.0 / 10.0)
     backgrounds.
  3. Curved Spin(4) fuzzy S^3_n BFG 1-loop supertrace cancellation
     STr(M^{0, 2, 4, 6}) = 0, first nonzero STr(M^8) = 442368 at n = 1,
     static tachyon lambda_min(M_B^2) = -4.0, and O(1/n^4) curvature scaling.
  4. Exact 4-tier high-T Matsubara Pfaffian scaling exponents verified directly
     from |Im Tr(T^9)| / 18:
       -6.75 (N = 4 fixed O(1) holonomy),
       -7.50 (N = 4 deconfined BFSS A_0 ~ T^{1/4}),
       -8.25 (dynamic N = 3, 7 static + 2 nonzero modes),
       -11.25 (dynamic N = 2, 3 static + 6 nonzero modes).
  5. Fredholm-Schatten S_9 non-crossing envelope with exact Matsubara constant
     c_{Mat,9} = 16 (1 - 2^{-9}) zeta(9) / 9 = 1.7778690581, exact leading
     coefficient (2 c_{Mat,9} / pi)^{4/27} = 1.0185149118, and N^{8/27} large-N
     scaling threshold (refuting naive N^{4/27} scaling).
  6. Complex-coupling Lee-Yang resonance zero pinching as T decreases
     (high-T T^{3/4} scaling vs low-T approach to the positive real axis z = 1)
     and Haar 3-point antipodal-crossing counterexample (-a, 0, a) around
     a = pi/2 demonstrating V(pi) = +inf at the midpoint.

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

import json
import math

import numpy as np
from scipy import linalg as sla, optimize, special


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _spin9_gammas() -> list[np.ndarray]:
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    isy = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    eye8 = np.eye(8, dtype=np.float64)
    oct_triples = (
        (1, 2, 3),
        (1, 4, 5),
        (1, 7, 6),
        (2, 4, 6),
        (2, 5, 7),
        (3, 4, 7),
        (3, 6, 5),
    )
    e7_list: list[np.ndarray] = []
    for idx in range(1, 8):
        mat = np.zeros((8, 8), dtype=np.float64)
        mat[0, idx] = -1.0
        mat[idx, 0] = 1.0
        for ta, tb, tc in oct_triples:
            if ta == idx:
                mat[tb, tc] = -1.0
                mat[tc, tb] = 1.0
            elif tb == idx:
                mat[tc, ta] = -1.0
                mat[ta, tc] = 1.0
            elif tc == idx:
                mat[ta, tb] = -1.0
                mat[tb, ta] = 1.0
        e7_list.append(mat)
    return [np.kron(isy, m) for m in e7_list] + [np.kron(sx, eye8), np.kron(sz, eye8)]


def _su_n_basis_and_f(n_color: int) -> tuple[list[np.ndarray], np.ndarray]:
    gens: list[np.ndarray] = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for row in range(n_color):
        for col in range(row + 1, n_color):
            m_re = np.zeros((n_color, n_color), dtype=np.complex128)
            m_re[row, col] = inv_rt2
            m_re[col, row] = inv_rt2
            gens.append(m_re)
            m_im = np.zeros((n_color, n_color), dtype=np.complex128)
            m_im[row, col] = -1.0j * inv_rt2
            m_im[col, row] = 1.0j * inv_rt2
            gens.append(m_im)
    for k_idx in range(1, n_color):
        m_diag = np.zeros((n_color, n_color), dtype=np.complex128)
        for row in range(k_idx):
            m_diag[row, row] = 1.0
        m_diag[k_idx, k_idx] = -float(k_idx)
        m_diag /= math.sqrt(float(k_idx * (k_idx + 1)))
        gens.append(m_diag)
    dim_adj = len(gens)
    f_arr = np.zeros((dim_adj, dim_adj, dim_adj), dtype=np.float64)
    for ia in range(dim_adj):
        for ib in range(dim_adj):
            comm = gens[ia] @ gens[ib] - gens[ib] @ gens[ia]
            for ic in range(dim_adj):
                f_arr[ia, ib, ic] = float(np.real(-1.0j * np.trace(comm @ gens[ic])))
    return gens, f_arr


def _pfaffian_phase_log(skew_in: np.ndarray) -> complex:
    mat = np.array(skew_in, dtype=np.complex128).copy()
    dim = mat.shape[0]
    log_pf = 0.0 + 0.0j
    sign_val = 1.0
    for k_idx in range(0, dim, 2):
        piv = k_idx + 1 + int(np.argmax(np.abs(mat[k_idx + 1 :, k_idx])))
        if abs(mat[piv, k_idx]) < 1e-15:
            return complex(-math.inf, 0.0)
        if piv != k_idx + 1:
            mat[[k_idx + 1, piv], :] = mat[[piv, k_idx + 1], :]
            mat[:, [k_idx + 1, piv]] = mat[:, [piv, k_idx + 1]]
            sign_val = -sign_val
        pivot_val = mat[k_idx, k_idx + 1]
        log_pf += complex(np.log(pivot_val))
        if k_idx + 2 < dim:
            u_vec = mat[k_idx, k_idx + 2 :] / pivot_val
            v_vec = mat[k_idx + 1, k_idx + 2 :]
            mat[k_idx + 2 :, k_idx + 2 :] -= np.outer(u_vec, v_vec) - np.outer(v_vec, u_vec)
    if sign_val < 0.0:
        log_pf += 1.0j * math.pi
    return complex(log_pf)


def _build_matsubara_dirac(
    modes_x: dict[int, np.ndarray],
    holonomy_vec: np.ndarray,
    f_struct: np.ndarray,
    gammas_arr: np.ndarray,
    m_cut: int,
    temp_val: float,
) -> tuple[np.ndarray, np.ndarray]:
    dim_adj = f_struct.shape[0]
    n_freq = 2 * m_cut
    blk = 16 * dim_adj
    dim_tot = n_freq * blk
    eye16 = np.eye(16, dtype=np.complex128)
    eye_adj = np.eye(dim_adj, dtype=np.complex128)
    ad_hol = np.tensordot(holonomy_vec, f_struct, axes=([0], [0]))

    m_free = np.zeros((dim_tot, dim_tot), dtype=np.complex128)
    delta_op = np.zeros((dim_tot, dim_tot), dtype=np.complex128)
    for p_idx in range(n_freq):
        r_freq = p_idx - m_cut
        q_idx = n_freq - 1 - p_idx
        omega_r = (2 * r_freq + 1) * math.pi * temp_val
        m_free[q_idx * blk : (q_idx + 1) * blk, p_idx * blk : (p_idx + 1) * blk] = (
            1.0j * omega_r * np.kron(eye16, eye_adj) - np.kron(eye16, ad_hol)
        )
    mode_blocks: dict[int, np.ndarray] = {}
    for k_mode, xk in modes_x.items():
        if float(np.max(np.abs(xk))) == 0.0:
            continue
        ad_all = np.tensordot(xk, f_struct, axes=([1], [0]))
        mode_blocks[k_mode] = (-1.0j) * np.einsum("aij,akl->ikjl", gammas_arr, ad_all).reshape(blk, blk)
    for p1 in range(n_freq):
        r1 = p1 - m_cut
        for p2 in range(n_freq):
            r2 = p2 - m_cut
            km = -(r1 + r2 + 1)
            if km in mode_blocks:
                delta_op[p1 * blk : (p1 + 1) * blk, p2 * blk : (p2 + 1) * blk] += mode_blocks[km]
    return m_free, delta_op


def verify_part_1_l7_symmetrization_and_transverse_protection(
    gammas: list[np.ndarray], gammas_arr: np.ndarray, f2: np.ndarray
) -> tuple[dict[str, int], dict]:
    """Finite-cutoff L_7 A symmetrization, Pf^2 = det, and transverse O(eps^{9-k}) protection."""
    checks: dict[str, int] = {}

    # 1a. Exact Pf^2 = det and finite-cutoff L_7 A symmetrization on d = 6 sign-flip witness (seed 52, rot 90 deg)
    rng_w = np.random.default_rng(52)
    x0 = np.zeros((9, 3), dtype=np.complex128)
    x1 = np.zeros((9, 3), dtype=np.complex128)
    x0[:6] = rng_w.standard_normal((6, 3)) * 2.5
    x1[:6] = (rng_w.standard_normal((6, 3)) + 1.0j * rng_w.standard_normal((6, 3))) * 2.5
    hol = rng_w.standard_normal(3) * 0.5
    rot90 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
    y0 = x0.copy()
    y1 = x1.copy()
    y0[5] = rot90 @ y0[5]
    y1[5] = rot90 @ y1[5]

    m0_p, dl_p = _build_matsubara_dirac({0: x0, 1: x1, -1: x1.conj()}, hol, f2, gammas_arr, m_cut=1, temp_val=0.4)
    m0_n, dl_n = _build_matsubara_dirac({0: y0, 1: y1, -1: y1.conj()}, hol, f2, gammas_arr, m_cut=1, temp_val=0.4)
    # Verify Pf^2 = det to < 1e-12
    lpf_p = _pfaffian_phase_log(m0_p + dl_p)
    sgn_det_p, ldet_p = np.linalg.slogdet(m0_p + dl_p)
    pf2_det_err = abs(2.0 * lpf_p.real - float(ldet_p)) + abs(
        math.atan2(
            math.sin(2.0 * lpf_p.imag - float(np.angle(sgn_det_p))),
            math.cos(2.0 * lpf_p.imag - float(np.angle(sgn_det_p))),
        )
    )

    # L_7 A symmetrization: J_78 = gamma^7 gamma^8 splits V_{+i} (+) V_{-i}, reducing Pf(M_F)/Pf(M_0) = det(B_F B_0^{-1})
    # where B_F B_0^{-1} is real-conjugate via L_7 = gamma^7 (det = +1 on pos branch, -1 on neg branch)!
    j78 = gammas[6] @ gammas[7]
    ev_j, vec_j = sla.eigh(-1.0j * j78)
    u_plus = vec_j[:, ev_j > 0.0]
    u_minus = vec_j[:, ev_j < 0.0]
    proj_p = sla.block_diag(np.kron(u_plus, np.eye(3)), np.kron(u_plus, np.eye(3)))
    proj_m = sla.block_diag(np.kron(u_minus, np.eye(3)), np.kron(u_minus, np.eye(3)))
    b0 = proj_p.T @ m0_p @ proj_m
    bp = proj_p.T @ (m0_p + dl_p) @ proj_m
    bn = proj_p.T @ (m0_n + dl_n) @ proj_m
    sgn_pos, _ = np.linalg.slogdet(np.linalg.solve(b0, bp))
    sgn_neg, _ = np.linalg.slogdet(np.linalg.solve(b0, bn))

    # 1b. Transverse fluctuation protection O(eps^{9 - k}) around random su(2) Gaussian
    #     k = 3 (3-axis -> eps^6 / eps^{12}) and k = 4 (4-axis -> eps^5 / eps^{10}) on SU(2) m_cut = 1!
    rng_tr = np.random.default_rng(20260902)
    hol_tr = rng_tr.standard_normal(3) * 0.4
    x0_base = rng_tr.standard_normal((9, 3)) * 0.6
    x1_base = (rng_tr.standard_normal((9, 3)) + 1.0j * rng_tr.standard_normal((9, 3))) * 0.6
    trans_results: dict[str, dict] = {}
    trans_all_ok = 1
    for k_dim, name_k, eps_k in (
        (3, "k3_random_su2_3axis", (0.04, 0.06, 0.09)),
        (4, "k4_random_su2_4axis", (0.008, 0.014, 0.024)),
    ):
        thetas_k: list[float] = []
        omc_k: list[float] = []
        for eps_v in eps_k:
            x0_e = x0_base.copy()
            x1_e = x1_base.copy()
            x0_e[k_dim:] *= eps_v
            x1_e[k_dim:] *= eps_v
            m0_e, dl_e = _build_matsubara_dirac({0: x0_e, 1: x1_e, -1: x1_e.conj()}, hol_tr, f2, gammas_arr, m_cut=1, temp_val=1.0)
            ang_e = float(np.imag(_pfaffian_phase_log(m0_e + dl_e) - _pfaffian_phase_log(m0_e)))
            th_e = abs(math.atan2(math.sin(ang_e), math.cos(ang_e)))
            thetas_k.append(th_e)
            omc_k.append(2.0 * (math.sin(0.5 * th_e) ** 2))
        sl_th = float(np.polyfit(np.log(eps_k), np.log(thetas_k), 1)[0])
        sl_omc = float(np.polyfit(np.log(eps_k), np.log(omc_k), 1)[0])
        expected_p = float(9 - k_dim)
        if not (abs(sl_th - expected_p) < 0.08 and abs(sl_omc - 2.0 * expected_p) < 0.16):
            trans_all_ok = 0
        trans_results[name_k] = {
            "expected_theta_slope": expected_p,
            "measured_theta_slope": _round_clean(sl_th, 4),
            "measured_1mcos_slope": _round_clean(sl_omc, 4),
        }

    checks["l7_symmetrization_pf2_det_and_transverse_eps_9_minus_k"] = int(
        pf2_det_err < 1e-11
        and abs(float(sgn_pos.real) - 1.0) < 1e-12
        and abs(float(sgn_neg.real) + 1.0) < 1e-12
        and trans_all_ok == 1
    )

    # 1c. Same-configuration 3-way oriented sign & 9th-trace check (Priority B):
    #     Direct Pauli-commutator D (no structure constants) vs general _build_matsubara_dirac T
    #     vs exact Gaussian-integer recurrence on W_adj = (64/3) D (Z = (1/2) W_adj), NO conj/abs masking!
    sx_p = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy_p = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sz_p = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    pauli_p = (sx_p, sy_p, sz_p)
    d_adj_p = [
        np.array(
            [[np.trace(b_p @ (a_p @ c_p - c_p @ a_p)) / 2.0 for c_p in pauli_p] for b_p in pauli_p],
            dtype=np.complex128,
        )
        for a_p in pauli_p
    ]
    b_ori_blk = sum(np.kron((gammas[2 * j_c] + 1.0j * gammas[2 * j_c + 1]) / 2.0, d_adj_p[j_c]) for j_c in range(3))
    a_ori_blk = sum(np.kron(gammas[6 + j_c], d_adj_p[j_c]) for j_c in range(3))
    w_ori_5_1 = -1.0j * np.block([[a_ori_blk, 5.0 * b_ori_blk], [-5.0 * b_ori_blk.conj().T, -a_ori_blk]])
    d_ori = w_ori_5_1 * (3.0 / 64.0)

    x1_ori = np.zeros((9, 3), dtype=np.complex128)
    x0_ori = np.zeros((9, 3), dtype=np.complex128)
    for j_ori in range(3):
        x1_ori[2 * j_ori, j_ori] = (15.0 / 64.0) / math.sqrt(2.0)
        x1_ori[2 * j_ori + 1, j_ori] = 1.0j * x1_ori[2 * j_ori, j_ori]
        x0_ori[6 + j_ori, j_ori] = (3.0 / 64.0) * math.sqrt(2.0)
    m0_ori, dl_ori = _build_matsubara_dirac(
        {0: x0_ori, 1: x1_ori, -1: x1_ori.conj()},
        np.zeros(3, dtype=np.float64),
        f2,
        gammas_arr,
        m_cut=1,
        temp_val=1.0 / math.pi,
    )
    idx_ori = np.r_[48:96, :48]
    t_ori = np.linalg.solve(m0_ori, dl_ori)[np.ix_(idx_ori, idx_ori)]
    max_abs_t_minus_d = float(np.max(np.abs(t_ori - d_ori)))
    max_abs_t_plus_d = float(np.max(np.abs(t_ori + d_ori)))
    tr_z9_t = complex(np.trace(np.linalg.matrix_power(t_ori * (32.0 / 3.0), 9)))
    tr_z9_d = complex(np.trace(np.linalg.matrix_power(d_ori * (32.0 / 3.0), 9)))
    ang64_t_signed = float(np.angle(np.linalg.slogdet(np.eye(96, dtype=np.complex128) + t_ori)[0] ** 32))
    ang64_d_signed = float(np.angle(np.linalg.slogdet(np.eye(96, dtype=np.complex128) + d_ori)[0] ** 32))

    # Exact integer trace Tr(W_ori^9) / 512 == (0, +33750000) without floating-point rounding
    w_re_int = np.rint(w_ori_5_1.real)
    w_im_int = np.rint(w_ori_5_1.imag)
    w_exact_gint = int(
        float(np.max(np.abs(w_ori_5_1.real - w_re_int))) == 0.0
        and float(np.max(np.abs(w_ori_5_1.imag - w_im_int))) == 0.0
    )
    edges_w = [
        (int(ii), int(jj), (int(w_re_int[ii, jj]), int(w_im_int[ii, jj])))
        for ii, jj in zip(*np.nonzero(w_ori_5_1))
    ]
    c_re_w = np.array([[1 if ri == ci else 0 for ci in range(96)] for ri in range(96)], dtype=object)
    c_im_w = np.array([[0 for _ in range(96)] for _ in range(96)], dtype=object)
    for _ in range(9):
        n_re_w = np.array([[0 for _ in range(96)] for _ in range(96)], dtype=object)
        n_im_w = np.array([[0 for _ in range(96)] for _ in range(96)], dtype=object)
        for ii, jj, (xv, yv) in edges_w:
            n_re_w[ii] += xv * c_re_w[jj] - yv * c_im_w[jj]
            n_im_w[ii] += yv * c_re_w[jj] + xv * c_im_w[jj]
        c_re_w, c_im_w = n_re_w, n_im_w
    tr_w9_re_int = int(c_re_w.trace())
    tr_w9_im_int = int(c_im_w.trace())
    tr_z9_int_div_ok = int(tr_w9_re_int == 0 and (tr_w9_im_int % 512) == 0 and (tr_w9_im_int // 512) == 33750000)

    checks["same_config_three_way_oriented_sign_and_ninth_trace"] = int(
        w_exact_gint == 1
        and tr_z9_int_div_ok == 1
        and max_abs_t_minus_d < 1e-13
        and abs(max_abs_t_plus_d - (15.0 / 32.0)) < 1e-13
        and abs(tr_z9_t.real) < 1e-5
        and abs(tr_z9_t.imag - 33750000.0) < 1e-5
        and abs(tr_z9_d.real) < 1e-5
        and abs(tr_z9_d.imag - 33750000.0) < 1e-5
        and abs(ang64_t_signed - 1.6452768940192) < 1e-10
        and abs(ang64_d_signed - 1.6452768940192) < 1e-10
        and abs(ang64_t_signed - ang64_d_signed) < 1e-12
    )
    return checks, {
        "pf2_vs_det_err": float(f"{pf2_det_err:.2e}"),
        "l7_det_sign_pos": _round_clean(float(sgn_pos.real), 8),
        "l7_det_sign_neg": _round_clean(float(sgn_neg.real), 8),
        "transverse_protection": trans_results,
        "same_config_three_way_oriented_sign_check": {
            "max_abs_T_minus_D_direct_pauli": float(f"{max_abs_t_minus_d:.2e}"),
            "max_abs_T_plus_D_opposite_sign": _round_clean(max_abs_t_plus_d, 6),
            "signed_im_tr_Z9_general_T": _round_clean(tr_z9_t.imag, 4),
            "signed_im_tr_Z9_direct_D": _round_clean(tr_z9_d.imag, 4),
            "signed_im_tr_Z9_exact_int_block": tr_w9_im_int // 512,
            "signed_64copy_angle_general_T_rad": _round_clean(ang64_t_signed, 10),
            "signed_64copy_angle_direct_D_rad": _round_clean(ang64_d_signed, 10),
        },
    }


def verify_part_2_curved_s3_supertrace(gammas_arr: np.ndarray) -> tuple[dict[str, int], dict]:
    """Curved Spin(4) fuzzy S^3_1 BFG 1-loop STr(M^{0,2,4,6})=0, STr(M^8)=442368, tachyon -4.0, and O(1/n^4)."""
    checks: dict[str, int] = {}

    # Exact Spin(4) = SU(2)_L x SU(2)_R fuzzy S^3_1 (n = 1, dim = 4, d_adj = 15):
    # X_1..X_4 are the 4 Euclidean Dirac/Cliff(4) Hermitian matrices Gamma_1..Gamma_4 (4x4, traceless, Gamma_a^2 = I_4!)
    # Check: {Gamma_a, Gamma_b} = 2 delta_{ab} I_4 => [Gamma_a, Gamma_b] = 2 Gamma_{ab} (exact constant curvature fuzzy S^3_1!)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    xs_s3 = [
        np.kron(s1, s1),
        np.kron(s1, s2),
        np.kron(s1, s3),
        np.kron(s2, i2),
    ]
    gens4, _ = _su_n_basis_and_f(4)
    d4 = 15
    ad_s3 = []
    for xm in xs_s3:
        am = np.zeros((d4, d4), dtype=np.float64)
        for cb in range(d4):
            cm = xm @ gens4[cb] - gens4[cb] @ xm
            for ra in range(d4):
                am[ra, cb] = float(np.real(-1.0j * np.trace(gens4[ra] @ cm)))
        ad_s3.append(am)

    # BFG 1-loop mass matrices on 10D SYM reduced to 0+1D:
    # M_gh^2 = sum_{a=1}^4 ad_a^T ad_a (15x15),
    # (M_B^2)_{IJ, ab} = delta_{IJ} (M_gh^2)_{ab} + 2 Tr(T_a [[X_I, X_J], T_b]).
    # Tr(T_a [[X_I, X_J], T_b]) is real and antisymmetric in both (a, b) and (I, J), hence symmetric in ((I, a), (J, b)).
    m_gh2 = sum(am.T @ am for am in ad_s3)
    m_b2 = np.kron(np.eye(10, dtype=np.float64), m_gh2)
    for ia in range(4):
        for ib in range(4):
            if ia == ib:
                continue
            comm_ab = xs_s3[ia] @ xs_s3[ib] - xs_s3[ib] @ xs_s3[ia]
            f_blk = np.zeros((d4, d4), dtype=np.float64)
            for cb in range(d4):
                c2 = comm_ab @ gens4[cb] - gens4[cb] @ comm_ab
                for ra in range(d4):
                    f_blk[ra, cb] = float(np.real(np.trace(gens4[ra] @ c2)))
            m_b2[ia * d4 : (ia + 1) * d4, ib * d4 : (ib + 1) * d4] += 2.0 * f_blk
    m_b2 = 0.5 * (m_b2 + m_b2.T)

    # Fermion M_F^2 = (sum_{a=1}^4 gamma^a (x) i ad_a)^2 (16*15 = 240 x 240)
    h_f = sum(np.kron(gammas_arr[ia], 1.0j * ad_s3[ia]) for ia in range(4))
    h_f = 0.5 * (h_f + h_f.conj().T)
    ev_b = sla.eigvalsh(m_b2)
    ev_gh = sla.eigvalsh(0.5 * (m_gh2 + m_gh2.T))
    ev_f = sla.eigvalsh(h_f) ** 2

    str_vals: dict[str, float] = {}
    for kp in (0, 1, 2, 3, 4):
        sv = float(np.sum(ev_b ** kp) - 2.0 * np.sum(ev_gh ** kp) - 0.5 * np.sum(ev_f ** kp))
        str_vals[f"STr_M{2 * kp}"] = _round_clean(sv, 6)

    max_str_0_6 = max(abs(str_vals[f"STr_M{2 * kp}"]) for kp in (0, 1, 2, 3))
    str_8 = str_vals["STr_M8"]
    tachyon_min = float(ev_b[0])

    # Explicit 8D SO(8) 8_v - 8_s chiral supertrace check (generic nonzero f_1..f_4, distinguishing 8_v - 8_s
    # from 8_v - 8_c and non-chiral 8_v - 0.5*(8_s + 8_c), and refuting the wrong 8_v + 8_s - 8_c):
    # Note: on 4D S^3_1 (f_3 = f_4 = 0), 8_v - 8_s === 8_v - 8_c === 8_v - 0.5*(8_s + 8_c) identically,
    # whereas in full 8D (f_1 f_2 f_3 f_4 != 0) 8_v - 8_s carries the chiral Pfaffian term -8 f_1 f_2 f_3 f_4!
    m0_8d, f1_8d, f2_8d, f3_8d, f4_8d = 3.7, 1.3, 0.9, 0.7, 0.5
    b_8v = np.array([
        m0_8d + 2.0 * f1_8d, m0_8d - 2.0 * f1_8d,
        m0_8d + 2.0 * f2_8d, m0_8d - 2.0 * f2_8d,
        m0_8d + 2.0 * f3_8d, m0_8d - 2.0 * f3_8d,
        m0_8d + 2.0 * f4_8d, m0_8d - 2.0 * f4_8d,
    ], dtype=np.float64)
    f_8s = np.array([
        m0_8d + s1 * f1_8d + s2 * f2_8d + s3 * f3_8d + s4 * f4_8d
        for s1 in (1.0, -1.0)
        for s2 in (1.0, -1.0)
        for s3 in (1.0, -1.0)
        for s4 in (1.0, -1.0)
        if s1 * s2 * s3 * s4 > 0.0
    ], dtype=np.float64)
    f_8c = np.array([
        m0_8d + s1 * f1_8d + s2 * f2_8d + s3 * f3_8d + s4 * f4_8d
        for s1 in (1.0, -1.0)
        for s2 in (1.0, -1.0)
        for s3 in (1.0, -1.0)
        for s4 in (1.0, -1.0)
        if s1 * s2 * s3 * s4 < 0.0
    ], dtype=np.float64)
    so8_sym_part = (
        (f1_8d ** 4 + f2_8d ** 4 + f3_8d ** 4 + f4_8d ** 4)
        - 2.0 * (
            (f1_8d * f2_8d) ** 2 + (f1_8d * f3_8d) ** 2 + (f1_8d * f4_8d) ** 2
            + (f2_8d * f3_8d) ** 2 + (f2_8d * f4_8d) ** 2 + (f3_8d * f4_8d) ** 2
        )
    )
    so8_pf_term = 8.0 * f1_8d * f2_8d * f3_8d * f4_8d
    so8_8v_m_8s_0_to_6 = max(abs(float(np.sum(b_8v ** kp) - np.sum(f_8s ** kp))) for kp in (0, 1, 2, 3))
    so8_8v_m_8s_m8 = float(np.sum(b_8v ** 4) - np.sum(f_8s ** 4))
    so8_8v_m_8c_m8 = float(np.sum(b_8v ** 4) - np.sum(f_8c ** 4))
    so8_avg_m8 = float(np.sum(b_8v ** 4) - 0.5 * (np.sum(f_8s ** 4) + np.sum(f_8c ** 4)))
    so8_wrong_8v_p_8s_m_8c_m0 = float(len(b_8v) + len(f_8s) - len(f_8c))
    so8_8s_err = abs(so8_8v_m_8s_m8 - 24.0 * (so8_sym_part - so8_pf_term))
    so8_8c_err = abs(so8_8v_m_8c_m8 - 24.0 * (so8_sym_part + so8_pf_term))
    so8_avg_err = abs(so8_avg_m8 - 24.0 * so8_sym_part)

    # Genuine Spin(4) / SO(5) fuzzy S^3_n matrices on Sym^n(C^4) for n = 1, 2, 3, 4 (dim = 4, 10, 20, 35)
    # via bosonic Jordan-Schwinger representation X_a^{(n)} = sum_{p,q} (Gamma_a)_{pq} a_p^dag a_q:
    # verify exact SO(5) Casimir sum_{a=1}^5 (X_a^{(n)})^2 = n(n+4) I, exact 4-coordinate trace average
    # (1/dim) Tr(sum_{a=1}^4 (X_a^{(n)})^2) = (4/5) n(n+4) = R_n^2, exact field strength
    # F_n = ||[X_1^{(n)}, X_2^{(n)}]||_op = 2 n, and dimensionless 1-loop curvature ratio
    # (F_n / R_n^2)^4 = (2.5 / (n + 4))^4 = O(1/n^4) directly from matrix operators!
    gamma5_s3 = np.kron(s3, i2)
    xs_s4_5 = xs_s3 + [gamma5_s3]
    ns_s3 = (1, 2, 3, 4)
    curv_ratios: list[float] = []
    max_casimir_err = 0.0
    max_fnorm_err = 0.0
    for n_v in ns_s3:
        basis_n: list[tuple[int, int, int, int]] = []
        for k0 in range(n_v + 1):
            for k1 in range(n_v + 1 - k0):
                for k2 in range(n_v + 1 - k0 - k1):
                    basis_n.append((k0, k1, k2, n_v - k0 - k1 - k2))
        idx_n = {st: ii for ii, st in enumerate(basis_n)}
        dim_n = len(basis_n)
        x_ops_n: list[np.ndarray] = []
        for g_a in xs_s4_5:
            mat_a = np.zeros((dim_n, dim_n), dtype=np.complex128)
            for col_i, st in enumerate(basis_n):
                for q_i in range(4):
                    if st[q_i] == 0:
                        continue
                    for p_i in range(4):
                        val_g = g_a[p_i, q_i]
                        if abs(val_g) < 1e-15:
                            continue
                        if p_i == q_i:
                            mat_a[col_i, col_i] += val_g * float(st[q_i])
                        else:
                            nxt = list(st)
                            nxt[q_i] -= 1
                            nxt[p_i] += 1
                            row_i = idx_n[(nxt[0], nxt[1], nxt[2], nxt[3])]
                            mat_a[row_i, col_i] += val_g * math.sqrt(float(st[q_i] * nxt[p_i]))
            x_ops_n.append(mat_a)
        cas5_mat = sum(xm @ xm for xm in x_ops_n)
        cas4_mat = sum(xm @ xm for xm in x_ops_n[:4])
        c5_exact = float(n_v * (n_v + 4))
        r2_4_exact = 0.8 * c5_exact
        r2_4_meas = float(np.real(np.trace(cas4_mat))) / float(dim_n)
        max_casimir_err = max(
            max_casimir_err,
            float(np.linalg.norm(cas5_mat - c5_exact * np.eye(dim_n), ord="fro")) / c5_exact,
            abs(r2_4_meas - r2_4_exact) / r2_4_exact,
        )
        comm12_n = x_ops_n[0] @ x_ops_n[1] - x_ops_n[1] @ x_ops_n[0]
        f_norm = float(sla.svdvals(comm12_n)[0])
        max_fnorm_err = max(max_fnorm_err, abs(f_norm - 2.0 * float(n_v)))
        curv_ratios.append((f_norm / r2_4_meas) ** 4)
    curv_slope = float(np.polyfit(np.log([float(n_v + 4) for n_v in ns_s3]), np.log(curv_ratios), 1)[0])

    checks["curved_s3_bfg_supertrace_tachyon_and_symn_casimir"] = int(
        max_str_0_6 < 1e-8
        and abs(str_8 - 442368.0) < 1e-3
        and abs(tachyon_min + 4.0) < 1e-11
        and max_casimir_err < 1e-12
        and max_fnorm_err < 1e-11
        and abs(curv_slope + 4.0) < 1e-10
    )
    checks["so8_8d_chiral_8v_minus_8s_supertrace_algebraic_identity"] = int(
        so8_8v_m_8s_0_to_6 < 1e-11
        and so8_8s_err < 1e-10
        and so8_8c_err < 1e-10
        and so8_avg_err < 1e-10
        and abs(so8_wrong_8v_p_8s_m_8c_m0 - 8.0) < 1e-14
    )
    return checks, {
        "str_moments": str_vals,
        "s3_4d_supertrace_note": "On 4D S^3_1 (f3=f4=0), 8_v - 8_s, 8_v - 8_c, and 8_v - 0.5*(8_s + 8_c) agree identically with 24*(f1^2 - f2^2)^2",
        "so8_8d_chiral_8v_minus_8s_check": {
            "params_M0_f1_f2_f3_f4": [m0_8d, f1_8d, f2_8d, f3_8d, f4_8d],
            "max_abs_STr_M0_to_M6_8v_minus_8s": float(f"{so8_8v_m_8s_0_to_6:.2e}"),
            "STr_M8_8v_minus_8s": _round_clean(so8_8v_m_8s_m8, 6),
            "STr_M8_8v_minus_8c": _round_clean(so8_8v_m_8c_m8, 6),
            "STr_M8_8v_minus_half_8s_plus_8c": _round_clean(so8_avg_m8, 6),
            "chiral_8s_formula_err": float(f"{so8_8s_err:.2e}"),
            "chiral_8c_formula_err": float(f"{so8_8c_err:.2e}"),
            "refuted_8v_plus_8s_minus_8c_STr_M0": _round_clean(so8_wrong_8v_p_8s_m_8c_m0, 4),
        },
        "max_abs_STr_0_to_6": float(f"{max_str_0_6:.2e}"),
        "STr_M8_exact": _round_clean(str_8, 4),
        "static_tachyon_lambda_min_MB2": _round_clean(tachyon_min, 6),
        "fuzzy_s3_n1_to_4_casimir_err": float(f"{max_casimir_err:.2e}"),
        "fuzzy_s3_n1_to_4_curv_ratios": [_round_clean(v, 7) for v in curv_ratios],
        "high_matsubara_curvature_fit_variable": "log(n + 4)",
        "high_matsubara_curvature_n_slope": _round_clean(curv_slope, 6),
    }


def verify_part_3_four_tier_s9_and_leeyang(
    gammas_arr: np.ndarray, f2: np.ndarray, f3: np.ndarray, gens4: list[np.ndarray], f4: np.ndarray
) -> tuple[dict[str, int], dict]:
    """Exact 4-tier high-T slopes (-6.75/-7.50/-8.25/-11.25), Schatten-S9 N^{8/27}, and Lee-Yang pinching."""
    checks: dict[str, int] = {}
    rng = np.random.default_rng(20260903)

    # 3a. Exact 4-tier high-T Pfaffian phase exponents from |Im Tr(T^9)| / 18 at T = 100, 200, 400!
    ts_hi = (100.0, 200.0, 400.0)
    # Tier 1 & Tier 2: static N = 4 (m_cut = 1, dim = 2*16*15 = 480)
    x0_4 = rng.standard_normal((9, 15))
    h0_4 = rng.standard_normal(15) * 0.4
    t1_vals, t2_vals = [], []
    for tv in ts_hi:
        # Tier 1: fixed O(1) holonomy beta*A_0 = const => A_0 = tv * h0_4; X_0 = tv^{1/4} * x0_4
        m0_1, dl_1 = _build_matsubara_dirac({0: (tv ** 0.25) * x0_4}, tv * h0_4, f4, gammas_arr, m_cut=1, temp_val=tv)
        t_mat1 = np.linalg.solve(m0_1, dl_1)
        t9_1 = np.linalg.matrix_power(t_mat1, 9)
        t1_vals.append(abs(float(np.imag(np.trace(t9_1)))) / 18.0)

        # Tier 2: true deconfined BFSS A_0 = tv^{1/4} * h0_4 => beta*A_0 ~ tv^{-3/4}
        m0_2, dl_2 = _build_matsubara_dirac({0: (tv ** 0.25) * x0_4}, (tv ** 0.25) * h0_4, f4, gammas_arr, m_cut=1, temp_val=tv)
        t_mat2 = np.linalg.solve(m0_2, dl_2)
        t9_2 = np.linalg.matrix_power(t_mat2, 9)
        t2_vals.append(abs(float(np.imag(np.trace(t9_2)))) / 18.0)
    sl_t1 = float(np.polyfit(np.log(ts_hi), np.log(t1_vals), 1)[0])
    sl_t2 = float(np.polyfit(np.log(ts_hi), np.log(t2_vals), 1)[0])

    # Tier 3: dynamic N = 3 (m_cut = 2, dim = 4*16*8 = 512), 7 static + 2 nonzero modes -> T^{-33/4} = -8.25!
    x0_3 = rng.standard_normal((9, 8))
    x1_3 = rng.standard_normal((9, 8)) + 1.0j * rng.standard_normal((9, 8))
    h0_3 = rng.standard_normal(8) * 0.4
    # First confirm static N = 3 vanishes identically!
    m0_3s, dl_3s = _build_matsubara_dirac({0: x0_3}, h0_3, f3, gammas_arr, m_cut=1, temp_val=2.0)
    t3s_im9 = abs(float(np.imag(np.trace(np.linalg.matrix_power(np.linalg.solve(m0_3s, dl_3s), 9)))))

    t3_vals = []
    for tv in ts_hi:
        sc0 = tv ** 0.25
        sc1 = tv ** (-0.5)
        md3 = {0: sc0 * x0_3, 1: sc1 * x1_3, -1: sc1 * x1_3.conj()}
        m0_3, dl_3 = _build_matsubara_dirac(md3, tv * h0_3, f3, gammas_arr, m_cut=2, temp_val=tv)
        # Scale T by tv to avoid float64 underflow in T^9 at T=400, then restore tv^{-9} in log!
        t_mat3 = tv * np.linalg.solve(m0_3, dl_3)
        im9_3 = abs(float(np.imag(np.trace(np.linalg.matrix_power(t_mat3, 9))))) / 18.0
        t3_vals.append(math.log(im9_3) - 9.0 * math.log(tv))
    sl_t3 = float(np.polyfit(np.log(ts_hi), t3_vals, 1)[0])

    # Tier 4: dynamic N = 2 (m_cut = 2, dim = 4*16*3 = 192), 3 static + 6 nonzero modes -> T^{-45/4} = -11.25!
    x0_2 = rng.standard_normal((9, 3))
    x1_2 = rng.standard_normal((9, 3)) + 1.0j * rng.standard_normal((9, 3))
    x2_2 = rng.standard_normal((9, 3)) + 1.0j * rng.standard_normal((9, 3))
    h0_2 = rng.standard_normal(3) * 0.4
    t4_vals = []
    for tv in ts_hi:
        sc0 = tv ** 0.25
        sc1 = tv ** (-0.5)
        md2 = {0: sc0 * x0_2, 1: sc1 * x1_2, -1: sc1 * x1_2.conj(), 2: sc1 * x2_2, -2: sc1 * x2_2.conj()}
        m0_2d, dl_2d = _build_matsubara_dirac(md2, tv * h0_2, f2, gammas_arr, m_cut=2, temp_val=tv)
        t_mat4 = tv * np.linalg.solve(m0_2d, dl_2d)
        im9_4 = abs(float(np.imag(np.trace(np.linalg.matrix_power(t_mat4, 9))))) / 18.0
        t4_vals.append(math.log(im9_4) - 9.0 * math.log(tv))
    sl_t4 = float(np.polyfit(np.log(ts_hi), t4_vals, 1)[0])

    # Direct operator Schatten-S_9 AND artanh B_eig / B_L9 envelope checks on actual SU(2), SU(3), SU(4)
    # Matsubara Dirac operators: verify |arg Pf(I + T)| <= B_eig(T) <= B_L9(r) <= ||T||_{S_9}^9 / (18 * (1 - ||T||_op))!
    def _artanh_tail_s(xv: float) -> float:
        if xv == 0.0:
            return 0.0
        if xv < 0.35:
            x2 = xv * xv
            xp = xv ** 9
            acc = 0.0
            for p_idx in range(4, 42):
                acc += xp / float(2 * p_idx + 1)
                xp *= x2
            return 0.5 * acc
        return 0.5 * (0.5 * math.log((1.0 + xv) / (1.0 - xv)) - (xv + (xv ** 3) / 3.0 + (xv ** 5) / 5.0 + (xv ** 7) / 7.0))

    s9_direct_rows = []
    s9_direct_ok = 1
    for n_chk, f_chk, x0_chk, x1_chk, h_chk in (
        (2, f2, x0_2, x1_2, h0_2),
        (3, f3, x0_3, x1_3, h0_3),
        (4, f4, x0_4, np.zeros_like(x0_4, dtype=np.complex128), h0_4),
    ):
        md_chk = {0: x0_chk * 0.4}
        if n_chk < 4:
            md_chk[1] = x1_chk * 0.2
            md_chk[-1] = x1_chk.conj() * 0.2
        m0_c, dl_c = _build_matsubara_dirac(md_chk, h_chk * 0.4, f_chk, gammas_arr, m_cut=1, temp_val=4.0)
        t_c = np.linalg.solve(m0_c, dl_c)
        sv_c = sla.svdvals(t_c)
        ev_c = np.linalg.eigvals(t_c)
        op_c = float(sv_c[0])
        r_c = float(np.max(np.abs(ev_c)))
        l9_c = float(np.sum(np.abs(ev_c) ** 9))
        s9_pow9 = float(np.sum(sv_c ** 9))
        ub_c = s9_pow9 / (18.0 * (1.0 - op_c))
        b_eig_c = sum(_artanh_tail_s(float(abs(ev_j))) for ev_j in ev_c)
        b_l9_c = (l9_c / (r_c ** 9)) * _artanh_tail_s(r_c) if r_c > 0.0 else 0.0
        ang_c = float(np.imag(_pfaffian_phase_log(m0_c + dl_c) - _pfaffian_phase_log(m0_c)))
        th_c = abs(math.atan2(math.sin(ang_c), math.cos(ang_c)))
        if not (op_c < 0.8 and th_c <= b_eig_c + 1e-15 and b_eig_c <= b_l9_c + 1e-15 and b_l9_c <= ub_c + 1e-15):
            s9_direct_ok = 0
        s9_direct_rows.append({
            "N": n_chk,
            "op_norm": _round_clean(op_c, 5),
            "r_spec": _round_clean(r_c, 5),
            "abs_arg_pf": float(f"{th_c:.3e}"),
            "B_eig_artanh_ub": float(f"{b_eig_c:.3e}"),
            "B_L9_artanh_ub": float(f"{b_l9_c:.3e}"),
            "schatten_s9_ub": float(f"{ub_c:.3e}"),
        })

    # 3b. Exact Schatten-S_9 Matsubara constant c_{Mat,9} = 16(1 - 2^{-9}) zeta(9) / 9 = 1.7778690581
    #     Notice the factor 1/18 from |theta_Pf| <= ||T||_{S_9}^9 / (18(1 - ||T||_op)) is ALREADY inside c_{Mat,9}
    #     since sum_{n in Z} 16 / |2n+1|^9 = 32 (1 - 2^{-9}) zeta(9) and 32 / 18 = 16 / 9!
    #     Solving c_{Mat,9} * (N^2 - 1) * (C_x / (pi T^{3/4}))^9 = pi / 2 yields:
    #       T_cert(N) = ((2 * c_{Mat,9} / pi) * (N^2 - 1))^{4/27} * (C_x / pi)^{4/3}
    #     with exact leading coefficient (2 * c_{Mat,9} / pi)^{4/27} = 1.0185149118!
    c_mat_9 = (16.0 * (1.0 - 2.0 ** (-9)) * float(special.zeta(9))) / 9.0
    lead_coeff_s9 = (2.0 * c_mat_9 / math.pi) ** (4.0 / 27.0)
    ns_s9 = (4, 16, 64, 256, 1024)
    t_cert_s9 = [((2.0 * float(n * n - 1) * c_mat_9) / math.pi) ** (4.0 / 27.0) for n in ns_s9]
    ratio_n827 = [t_cert_s9[i] / (float(ns_s9[i]) ** (8.0 / 27.0)) for i in range(len(ns_s9))]
    ratio_n427 = [t_cert_s9[i] / (float(ns_s9[i]) ** (4.0 / 27.0)) for i in range(len(ns_s9))]
    slope_s9 = float(np.polyfit(np.log(ns_s9[-3:]), np.log(t_cert_s9[-3:]), 1)[0])

    # Exact finite-N remainder threshold c_mat_9 * (N^2 - 1) * T^{-27/4} / (1 - T^{-3/2}) < pi / 2 at N = 4:
    # T_rem = 1.668499104 vs leading-term T_lead = 1.521258906 (where full remainder sum = 3.363308 > pi/2)!
    def _rem_sum_n4(t_val: float) -> float:
        return (c_mat_9 * 15.0 * (t_val ** (-27.0 / 4.0))) / (1.0 - (t_val ** (-1.5)))

    t_lead_n4 = t_cert_s9[0]
    full_rem_at_t_lead_n4 = _rem_sum_n4(t_lead_n4)
    t_rem_n4 = float(optimize.brentq(lambda tv: _rem_sum_n4(tv) - 0.5 * math.pi, 1.01, 5.0, xtol=1e-14))
    rem_at_t_rem_n4 = _rem_sum_n4(t_rem_n4)

    # 3c. Complex-coupling Lee-Yang zero pinching as T drops (T = 2.0 -> 0.25) on SU(2) dynamic path
    ly_rows = []
    ly_gaps = []
    ts_ly = (2.0, 1.0, 0.5, 0.25)
    for tv in ts_ly:
        sc0 = tv ** 0.25
        sc1 = tv ** (-0.5)
        md_ly = {0: sc0 * x0_2 * 0.5, 1: sc1 * x1_2 * 0.25, -1: sc1 * x1_2.conj() * 0.25}
        m0_ly, dl_ly = _build_matsubara_dirac(md_ly, h0_2 * 0.3, f2, gammas_arr, m_cut=2, temp_val=tv)
        t_ly = np.linalg.solve(m0_ly, dl_ly)
        eigs_ly = np.linalg.eigvals(t_ly)
        nz_eigs = eigs_ly[np.abs(eigs_ly) > 1e-12]
        zs_ly = -1.0 / nz_eigs
        min_rad = float(np.min(np.abs(zs_ly)))
        dist_to_1 = float(np.min(np.abs(zs_ly - 1.0)))
        ly_gaps.append(min_rad)
        ly_rows.append({
            "T": tv,
            "min_abs_z_LY": _round_clean(min_rad, 5),
            "min_dist_to_physical_z1": _round_clean(dist_to_1, 5),
        })
    ly_mono_ok = int(all(ly_gaps[i + 1] < ly_gaps[i] for i in range(len(ly_gaps) - 1)) and ly_gaps[-1] < 0.5 * ly_gaps[0])

    # 3d. Haar 3-point antipodal-crossing counterexample (-a, 0, a) around a = pi/2:
    #     For 16F Haar pair potential V(theta) = -2 ln(2 sin(theta/2)) - 16 ln(cos(theta/2)) on (0, pi),
    #     V''(theta) = 1/(2 sin^2(theta/2)) + 4/cos^2(theta/2) >= 9/2 + 2 sqrt(2) on (0, pi) with global
    #     minimum 18 ln 3 - 26 ln 2 at sin(theta_*/2) = 1/3; HOWEVER on S^1 without arc restriction,
    #     two finite-energy 3-point measures (-a, 0, a) at a = pi/2 +- delta (delta = 0.2) have midpoint
    #     a = pi/2 where outer pair (-pi/2, +pi/2) crosses antipodally (Delta theta = pi) with V(pi) = +inf!
    def _haar_pair_v(th: float) -> float:
        d_s1 = min(th % (2.0 * math.pi), (2.0 * math.pi) - (th % (2.0 * math.pi)))
        return -2.0 * math.log(2.0 * math.sin(0.5 * d_s1)) - 16.0 * math.log(math.cos(0.5 * d_s1))

    def _haar_3pt_energy(a_val: float) -> float:
        return 2.0 * _haar_pair_v(a_val) + _haar_pair_v(2.0 * a_val)

    th_grid = np.linspace(0.05, math.pi - 0.05, 500)
    vpp_min_obs = float(np.min(0.5 / (np.sin(0.5 * th_grid) ** 2) + 4.0 / (np.cos(0.5 * th_grid) ** 2)))
    vpp_exact_lb = 4.5 + 2.0 * math.sqrt(2.0)
    th_star = 2.0 * math.asin(1.0 / 3.0)
    v_floor_exact = 18.0 * math.log(3.0) - 26.0 * math.log(2.0)
    v_floor_err = abs(_haar_pair_v(th_star) - v_floor_exact)

    delta_ant = 0.2
    a_minus = 0.5 * math.pi - delta_ant
    a_plus = 0.5 * math.pi + delta_ant
    e_a_minus = _haar_3pt_energy(a_minus)
    e_a_plus = _haar_3pt_energy(a_plus)
    e_avg_ends = 0.5 * (e_a_minus + e_a_plus)
    midpoint_approach_rows = []
    for eps_m in (1e-2, 1e-4, 1e-8):
        e_mid = _haar_3pt_energy(0.5 * math.pi - eps_m)
        asymp_mid = 2.0 * _haar_pair_v(0.5 * math.pi) - 2.0 * math.log(2.0) - 16.0 * math.log(eps_m)
        midpoint_approach_rows.append({
            "eps_from_pi_over_2": eps_m,
            "outer_pair_dist": _round_clean(math.pi - 2.0 * eps_m, 10),
            "E_3pt_near_midpoint": _round_clean(e_mid, 6),
            "log_divergence_asymp": _round_clean(asymp_mid, 6),
            "exceeds_endpoint_avg": int(e_mid > e_avg_ends),
        })
    haar_antipodal_ok = int(
        vpp_min_obs >= vpp_exact_lb - 1e-12
        and v_floor_err < 1e-13
        and math.isfinite(e_a_minus)
        and math.isfinite(e_a_plus)
        and midpoint_approach_rows[-1]["E_3pt_near_midpoint"] > e_avg_ends + 200.0
        and abs(
            midpoint_approach_rows[-1]["E_3pt_near_midpoint"]
            - midpoint_approach_rows[-1]["log_divergence_asymp"]
        ) < 1e-4
    )

    checks["four_tier_high_T_operator_s9_and_leeyang_pinch"] = int(
        t3s_im9 < 1e-12
        and abs(sl_t1 + 6.75) < 1e-4
        and abs(sl_t2 + 7.50) < 0.02
        and abs(sl_t3 + 8.25) < 0.03
        and abs(sl_t4 + 11.25) < 0.05
        and s9_direct_ok == 1
        and ly_mono_ok == 1
    )
    checks["analytic_N4_to_N1024_schatten_s9_N827_envelope_consistency"] = int(
        abs(c_mat_9 - 1.7778690581) < 1e-8
        and abs(lead_coeff_s9 - 1.0185149118) < 1e-8
        and abs(slope_s9 - 8.0 / 27.0) < 1e-4
        and abs(ratio_n827[-1] - lead_coeff_s9) < 1e-4
        and abs(ratio_n827[-1] - ratio_n827[-2]) < 1e-3
        and ratio_n427[-1] > 2.0 * ratio_n427[0]
    )
    checks["exact_finite_N4_remainder_threshold_T_rem_vs_T_lead"] = int(
        abs(t_lead_n4 - 1.521258906) < 1e-8
        and abs(t_rem_n4 - 1.668499104) < 1e-8
        and abs(full_rem_at_t_lead_n4 - 3.363308) < 1e-5
        and full_rem_at_t_lead_n4 > 0.5 * math.pi
        and t_rem_n4 > t_lead_n4
        and abs(rem_at_t_rem_n4 - 0.5 * math.pi) < 1e-12
    )
    checks["haar_3pt_antipodal_crossing_midpoint_blowup_and_convexity"] = haar_antipodal_ok

    # 3e. N = 4 real-symmetric 9-axis zero-phase counterexample:
    #     All 9 traceless real symmetric 4x4 basis matrices S_1..S_9 lie in the -1 eigenspace of
    #     the Cartan involution W(Y) = -Y^T, while A_0 = T^s * i * (E_12 - E_21) lies in the +1
    #     eigenspace => W T_Mat W^{-1} = -T_Mat identically, all odd traces vanish, and |theta_Pf| = 0
    #     across high T for both s = 1 and s = 1/4 (static and with real-symmetric cosine mode T^{-1/2})!
    s_basis_9: list[np.ndarray] = []
    inv_rt2_s = 1.0 / math.sqrt(2.0)
    for r_i in range(4):
        for c_i in range(r_i + 1, 4):
            m_s = np.zeros((4, 4), dtype=np.complex128)
            m_s[r_i, c_i] = inv_rt2_s
            m_s[c_i, r_i] = inv_rt2_s
            s_basis_9.append(m_s)
    for k_d in range(1, 4):
        m_d = np.zeros((4, 4), dtype=np.complex128)
        for r_i in range(k_d):
            m_d[r_i, r_i] = 1.0
        m_d[k_d, k_d] = -float(k_d)
        m_d /= math.sqrt(float(k_d * (k_d + 1)))
        s_basis_9.append(m_d)

    s9_real_sym_ok = int(
        len(s_basis_9) == 9
        and max(float(np.linalg.norm(m_s - m_s.T)) for m_s in s_basis_9) < 1e-15
        and max(float(np.linalg.norm(m_s.imag)) for m_s in s_basis_9) < 1e-15
        and max(abs(complex(np.trace(m_s))) for m_s in s_basis_9) < 1e-15
    )
    x0_sym9 = np.zeros((9, 15), dtype=np.float64)
    for ax_i, m_s in enumerate(s_basis_9):
        for g_j, g_mat in enumerate(gens4):
            x0_sym9[ax_i, g_j] = float(np.real(np.trace(g_mat @ m_s)))
    s9_rank = int(np.linalg.matrix_rank(x0_sym9))

    w_adj4 = np.zeros((15, 15), dtype=np.float64)
    for a_i, ga in enumerate(gens4):
        for b_i, gb in enumerate(gens4):
            w_adj4[a_i, b_i] = float(np.real(np.trace(ga @ (-gb.T))))
    w_adj4_invol_err = float(np.linalg.norm(w_adj4 @ w_adj4 - np.eye(15), ord="fro"))

    a0_e12_mat = np.zeros((4, 4), dtype=np.complex128)
    a0_e12_mat[0, 1] = 1.0j
    a0_e12_mat[1, 0] = -1.0j
    h_a0_e12 = np.array([float(np.real(np.trace(g_mat @ a0_e12_mat))) for g_mat in gens4], dtype=np.float64)
    cos_coeffs = np.array([0.35, -0.25, 0.40, -0.15, 0.30, -0.20, 0.25, -0.35, 0.20], dtype=np.float64)
    x1_sym9 = cos_coeffs[:, None] * x0_sym9

    sym9_rows: list[dict] = []
    max_sym9_anti_err = 0.0
    max_sym9_odd_tr = 0.0
    max_sym9_theta_pf = 0.0
    for s_exp, mode_tag, m_cut_s, ts_case in (
        (1.0, "static", 1, (20.0, 50.0, 100.0)),
        (0.25, "static", 1, (20.0, 50.0, 100.0)),
        (1.0, "with_cosine_T_m0p5", 2, (20.0, 50.0)),
        (0.25, "with_cosine_T_m0p5", 2, (20.0, 50.0)),
    ):
        w_full = np.kron(np.eye(2 * m_cut_s, dtype=np.float64), np.kron(np.eye(16, dtype=np.float64), w_adj4))
        for t_v in ts_case:
            modes_s: dict[int, np.ndarray] = {0: (t_v ** 0.25) * x0_sym9}
            if mode_tag != "static":
                modes_s[1] = (t_v ** (-0.5)) * x1_sym9
                modes_s[-1] = (t_v ** (-0.5)) * x1_sym9
            m0_s, dl_s = _build_matsubara_dirac(modes_s, (t_v ** s_exp) * h_a0_e12, f4, gammas_arr, m_cut=m_cut_s, temp_val=t_v)
            t_mat_s = np.linalg.solve(m0_s, dl_s)
            anti_err = float(np.linalg.norm(w_full @ t_mat_s @ w_full + t_mat_s, ord="fro"))
            t_sq = t_mat_s @ t_mat_s
            t_odd = t_mat_s.copy()
            case_odd_max = 0.0
            for _ in (1, 3, 5, 7, 9, 11):
                case_odd_max = max(case_odd_max, abs(complex(np.trace(t_odd))))
                t_odd = t_odd @ t_sq
            ang_s = float(np.imag(_pfaffian_phase_log(m0_s + dl_s) - _pfaffian_phase_log(m0_s)))
            th_s = abs(math.atan2(math.sin(ang_s), math.cos(ang_s)))
            max_sym9_anti_err = max(max_sym9_anti_err, anti_err)
            max_sym9_odd_tr = max(max_sym9_odd_tr, case_odd_max)
            max_sym9_theta_pf = max(max_sym9_theta_pf, th_s)
            sym9_rows.append({
                "s_exp": s_exp,
                "mode": mode_tag,
                "m_cut": m_cut_s,
                "T": t_v,
                "W_T_Winv_plus_T_err": float(f"{anti_err:.2e}"),
                "max_abs_odd_trace_k1_to_11": float(f"{case_odd_max:.2e}"),
                "abs_theta_Pf": float(f"{th_s:.2e}"),
            })

    checks["n4_real_symmetric_nine_axis_zero_phase_counterexample"] = int(
        s9_real_sym_ok == 1
        and s9_rank == 9
        and w_adj4_invol_err < 1e-14
        and max_sym9_anti_err < 1e-14
        and max_sym9_odd_tr < 1e-14
        and max_sym9_theta_pf < 1e-14
    )
    panel_c_sep = {
        "T_2p0_min_abs_z_LY": ly_rows[0]["min_abs_z_LY"],
        "T_2p0_min_dist_to_z1": ly_rows[0]["min_dist_to_physical_z1"],
        "T_1p0_min_abs_z_LY": ly_rows[1]["min_abs_z_LY"],
        "T_1p0_min_dist_to_z1": ly_rows[1]["min_dist_to_physical_z1"],
        "T_0p5_min_abs_z_LY": ly_rows[2]["min_abs_z_LY"],
        "T_0p5_min_dist_to_z1": ly_rows[2]["min_dist_to_physical_z1"],
        "T_0p25_min_abs_z_LY": ly_rows[3]["min_abs_z_LY"],
        "T_0p25_min_dist_to_z1": ly_rows[3]["min_dist_to_physical_z1"],
        "ratio_T1p0_over_T2p0_min_abs_z_LY": _round_clean(ly_gaps[1] / ly_gaps[0], 5),
    }
    return checks, {
        "static_N3_im_tr_T9_zero": float(f"{t3s_im9:.2e}"),
        "four_tier_slopes": {
            "tier1_N4_fixed_hol_expected_m6p75": _round_clean(sl_t1, 5),
            "tier2_N4_deconf_expected_m7p50": _round_clean(sl_t2, 5),
            "tier3_N3_dyn_expected_m8p25": _round_clean(sl_t3, 5),
            "tier4_N2_dyn_expected_m11p25": _round_clean(sl_t4, 5),
        },
        "schatten_s9_c_mat9": _round_clean(c_mat_9, 10),
        "schatten_s9_lead_coeff_exact": _round_clean(lead_coeff_s9, 10),
        "schatten_s9_direct_operator_rows": s9_direct_rows,
        "schatten_s9_threshold_N_slope": _round_clean(slope_s9, 6),
        "exact_8_over_27": _round_clean(8.0 / 27.0, 6),
        "T_cert_over_N827_N4_to_1024": [_round_clean(v, 6) for v in ratio_n827],
        "refuted_T_cert_over_N427_diverging": [_round_clean(v, 6) for v in ratio_n427],
        "finite_N4_remainder_threshold": {
            "N": 4,
            "T_lead_leading_term": _round_clean(t_lead_n4, 9),
            "T_rem_exact_remainder": _round_clean(t_rem_n4, 9),
            "full_remainder_sum_at_T_lead": _round_clean(full_rem_at_t_lead_n4, 6),
            "pi_over_2": _round_clean(0.5 * math.pi, 8),
            "full_remainder_at_T_lead_exceeds_pi_over_2": int(full_rem_at_t_lead_n4 > 0.5 * math.pi),
        },
        "leeyang_pinching_rows": ly_rows,
        "panel_c_T2p0_vs_T1p0_separation": panel_c_sep,
        "haar_3pt_antipodal_crossing_counterexample": {
            "V_second_deriv_uniform_lb_exact": _round_clean(vpp_exact_lb, 8),
            "V_global_floor_exact": _round_clean(v_floor_exact, 8),
            "delta_around_pi_over_2": delta_ant,
            "E_at_pi_over_2_minus_delta": _round_clean(e_a_minus, 6),
            "E_at_pi_over_2_plus_delta": _round_clean(e_a_plus, 6),
            "endpoint_average_E": _round_clean(e_avg_ends, 6),
            "midpoint_antipodal_blowup_rows": midpoint_approach_rows,
        },
        "n4_real_symmetric_nine_axis_zero_phase_counterexample": {
            "num_linearly_independent_real_sym_axes": s9_rank,
            "W_involution_err": float(f"{w_adj4_invol_err:.2e}"),
            "max_W_T_Winv_plus_T_err": float(f"{max_sym9_anti_err:.2e}"),
            "max_abs_odd_trace_k1_to_11": float(f"{max_sym9_odd_tr:.2e}"),
            "max_abs_theta_Pf": float(f"{max_sym9_theta_pf:.2e}"),
            "rows": sym9_rows,
        },
    }


def main() -> None:
    gammas = _spin9_gammas()
    gammas_arr = np.stack(gammas, axis=0)
    _, f2 = _su_n_basis_and_f(2)
    _, f3 = _su_n_basis_and_f(3)
    gens4, f4 = _su_n_basis_and_f(4)

    c1, d1 = verify_part_1_l7_symmetrization_and_transverse_protection(gammas, gammas_arr, f2)
    c2, d2 = verify_part_2_curved_s3_supertrace(gammas_arr)
    c3, d3 = verify_part_3_four_tier_s9_and_leeyang(gammas_arr, f2, f3, gens4, f4)

    all_checks = {**c1, **c2, **c3}
    algebraic_keys = (
        "so8_8d_chiral_8v_minus_8s_supertrace_algebraic_identity",
        "analytic_N4_to_N1024_schatten_s9_N827_envelope_consistency",
        "exact_finite_N4_remainder_threshold_T_rem_vs_T_lead",
        "haar_3pt_antipodal_crossing_midpoint_blowup_and_convexity",
    )
    algebraic_checks = {k: all_checks[k] for k in algebraic_keys}
    independent_tests = {k: v for k, v in all_checks.items() if k not in algebraic_checks}
    n_ind_pass = sum(independent_tests.values())
    n_ind_tot = len(independent_tests)
    n_alg_pass = sum(algebraic_checks.values())
    n_alg_tot = len(algebraic_checks)
    n_passed = sum(all_checks.values())
    n_total = len(all_checks)

    payload = {
        "script": "verify_09_ch5_pfaffian_4tier_s9_leeyang.py",
        "independent_tests_passed": n_ind_pass,
        "independent_tests_total": n_ind_tot,
        "independent_numerical_tests": independent_tests,
        "algebraic_checks_passed": n_alg_pass,
        "algebraic_checks_total": n_alg_tot,
        "algebraic_consistency_checks": algebraic_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_1_l7_and_transverse_protection": d1,
        "part_2_curved_s3_supertrace": d2,
        "part_3_four_tier_s9_leeyang": d3,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
