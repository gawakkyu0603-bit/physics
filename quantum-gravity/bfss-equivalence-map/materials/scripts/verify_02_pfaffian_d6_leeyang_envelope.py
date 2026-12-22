#!/usr/bin/env python3
"""
Deterministic verification script 02: 16F Matsubara Pfaffian d = 6 sign flip and Lee-Yang artanh envelope.
  1. Exact 1D Euclidean 16-fermion Matsubara Pfaffian dimensional hierarchy:
     - Algebraic Spin(4) quaternionic Kramers doubling for d <= 5 (0/30 sign flips),
     - Minimal real sign-flip dimension d = 6 via real structure (gamma^7 K)^2 = +I
       (explicit multi-seed sign flips for both nonzero and zero holonomy),
     - Complete classification d <= 5 (non-negative), 6 <= d <= 8 (real +-1), d = 9 (complex).
  2. Minimal-dimension d = 6, m_cut = 1 spectral-norm blind witness:
     single-axis SO(3) color rotation preserves every single-time and Fourier norm to < 1e-14
     and flips cos(theta_Pf): +1 -> -1 (|sin| < 1e-13) while strictly decreasing both
     ||T||_op and ||T||_{S_9}.
  3. Non-normal Lee-Yang spectral-radius L^9 & exact odd-lattice artanh hypergeometric envelope:
     - Exact parity lattice Im Tr(T^k) = 0 for k = 1..8 and nonzero at k = 9,
     - Monotone Matsubara non-normality ratio ||T||_op / r_spec(T) growth with m_cut,
     - Strict domination of Lee-Yang L^9 over Schatten-S_9 in ||T||_op < 1,
     - Certified phase bounds in the ||T||_op > 1 > r_spec(T) window via the exact odd-lattice
       artanh hypergeometric tails (B_eig(T) certifying < pi/2 up to r_spec = 0.981425 and
       B_{L_9}(r) certifying < pi/2 up to r_spec = 0.974323, strictly beating 18(1-r^2) and 18(1-r)).

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

from fractions import Fraction
from functools import reduce
import itertools
import json
import math

import numpy as np
from scipy import optimize
from scipy.sparse.csgraph import connected_components


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _spin9_gammas() -> list[np.ndarray]:
    """Nine real symmetric 16x16 Spin(9) gamma matrices."""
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


def _su_n_structure_constants(n_color: int) -> np.ndarray:
    """Structure constants f_{abc} in orthonormal Hermitian basis Tr(T_a T_b) = delta_{ab}."""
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
    return f_arr


def _pfaffian_phase_log(skew_in: np.ndarray) -> complex:
    """Exact complex log-Pfaffian via Parlett-Reid elimination with partial pivoting."""
    mat = np.array(skew_in, dtype=np.complex128).copy()
    dim = mat.shape[0]
    if dim % 2 != 0:
        raise ValueError("Pfaffian requires even dimension")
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
    gammas: list[np.ndarray],
    m_cut: int,
    temp_val: float,
    g_coupling: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact skew-symmetric antiperiodic Matsubara Dirac operator M_F = M_free + Delta."""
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
            1.0j * omega_r * np.kron(eye16, eye_adj)
            - g_coupling * np.kron(eye16, ad_hol)
        )

    # Precompute mode blocks via vectorized einsum (10x faster, identical to < 1e-15)
    mode_blocks: dict[int, np.ndarray] = {}
    gammas_arr = np.stack(gammas, axis=0)  # (9, 16, 16)
    for k_mode, xk in modes_x.items():
        if float(np.max(np.abs(xk))) == 0.0:
            continue
        ad_all = np.tensordot(xk, f_struct, axes=([1], [0]))  # (9, d, d)
        # Literal commutator D(X)_{bc} = Tr(T^b [X, T^c]) = -i sum_a X^a f^{abc}
        mat_k = (-1.0j * g_coupling) * np.einsum("aij,akl->ikjl", gammas_arr, ad_all).reshape(blk, blk)
        mode_blocks[k_mode] = mat_k

    for p1 in range(n_freq):
        r1 = p1 - m_cut
        for p2 in range(n_freq):
            r2 = p2 - m_cut
            k_mode = -(r1 + r2 + 1)
            if k_mode in mode_blocks:
                delta_op[p1 * blk : (p1 + 1) * blk, p2 * blk : (p2 + 1) * blk] += mode_blocks[k_mode]

    skew_err_free = float(np.linalg.norm(m_free + m_free.T, ord="fro"))
    skew_err_del = float(np.linalg.norm(delta_op + delta_op.T, ord="fro"))
    if skew_err_free >= 1e-12 or skew_err_del >= 1e-12:
        raise ValueError("Matsubara Dirac matrix is not skew-symmetric")
    return m_free, delta_op


def verify_dimensional_hierarchy(gammas: list[np.ndarray], f2: np.ndarray) -> tuple[dict[str, int], dict]:
    """Verify Spin(4) quaternionic positivity for d <= 5 vs minimal d = 6 real sign flips."""
    checks: dict[str, int] = {}

    # 1. Exact Clifford algebra and gamma^1..gamma^9 trace checks
    cliff_err = 0.0
    eye16 = np.eye(16, dtype=np.float64)
    for ia in range(9):
        cliff_err = max(cliff_err, float(np.linalg.norm(gammas[ia] - gammas[ia].T, ord="fro")))
        for ib in range(9):
            ac = gammas[ia] @ gammas[ib] + gammas[ib] @ gammas[ia]
            tgt = (2.0 if ia == ib else 0.0) * eye16
            cliff_err = max(cliff_err, float(np.linalg.norm(ac - tgt, ord="fro")))

    prod9 = eye16.copy()
    for gmat in gammas:
        prod9 = prod9 @ gmat
    tr9_abs = abs(float(np.trace(prod9)))
    max_sub_tr = 0.0
    for k_len in range(1, 9):
        for comb in itertools.combinations(range(9), k_len):
            pr = eye16.copy()
            for idx in comb:
                pr = pr @ gammas[idx]
            max_sub_tr = max(max_sub_tr, abs(float(np.trace(pr))))
    checks["spin9_clifford_and_minimal_k9_trace"] = int(cliff_err < 1e-13 and abs(tr9_abs - 16.0) < 1e-12 and max_sub_tr < 1e-12)

    # 2. Algebraic anti-unitary structure check:
    j78 = gammas[6] @ gammas[7]
    q5_u = gammas[5] @ gammas[6] @ gammas[8]
    t6_u = gammas[6]

    j78_sq_err = float(np.linalg.norm(j78 @ j78 + eye16, ord="fro"))
    q5_sq_err = float(np.linalg.norm(q5_u @ q5_u + eye16, ord="fro"))
    t6_sq_err = float(np.linalg.norm(t6_u @ t6_u - eye16, ord="fro"))
    q5_j78_anti_err = float(np.linalg.norm(q5_u @ j78 + j78 @ q5_u, ord="fro"))
    t6_j78_anti_err = float(np.linalg.norm(t6_u @ j78 + j78 @ t6_u, ord="fro"))
    q5_comm_err = max(float(np.linalg.norm(q5_u @ gammas[i] + gammas[i] @ q5_u, ord="fro")) for i in range(5))
    t6_comm_err = max(float(np.linalg.norm(t6_u @ gammas[i] + gammas[i] @ t6_u, ord="fro")) for i in range(6))
    j78_comm_err = max(float(np.linalg.norm(j78 @ gammas[i] - gammas[i] @ j78, ord="fro")) for i in range(6))

    evals_j, evecs_j = np.linalg.eigh(-1.0j * j78)
    u_plus = evecs_j[:, evals_j > 0.0]
    u_minus = evecs_j[:, evals_j < 0.0]
    iso_err = float(np.linalg.norm(u_plus.T @ u_plus, ord="fro"))

    rng_alg = np.random.default_rng(20260210)
    x0_5 = np.zeros((9, 3), dtype=np.complex128)
    x1_5 = np.zeros((9, 3), dtype=np.complex128)
    x0_5[:5] = rng_alg.standard_normal((5, 3)) * 2.0
    x1_5[:5] = (rng_alg.standard_normal((5, 3)) + 1.0j * rng_alg.standard_normal((5, 3))) * 2.0
    hol_5 = rng_alg.standard_normal(3) * 0.6
    m0_5, d_5 = _build_matsubara_dirac({0: x0_5, 1: x1_5, -1: x1_5.conj()}, hol_5, f2, gammas, m_cut=1, temp_val=0.5)
    mf_5 = m0_5 + d_5
    rng_pf4 = np.random.default_rng(20260209)
    a4_raw = rng_pf4.standard_normal((4, 4)) + 1.0j * rng_pf4.standard_normal((4, 4))
    a4_skew = a4_raw - a4_raw.T
    pf4_exact = a4_skew[0, 1] * a4_skew[2, 3] - a4_skew[0, 2] * a4_skew[1, 3] + a4_skew[0, 3] * a4_skew[1, 2]
    pf4_num = complex(np.exp(_pfaffian_phase_log(a4_skew)))
    pf4_err = abs(pf4_num - pf4_exact)

    proj_p = np.zeros((96, 48), dtype=np.complex128)
    proj_m = np.zeros((96, 48), dtype=np.complex128)
    for pf_idx in range(2):
        proj_p[pf_idx * 48 : (pf_idx + 1) * 48, pf_idx * 24 : (pf_idx + 1) * 24] = np.kron(u_plus, np.eye(3, dtype=np.complex128))
        proj_m[pf_idx * 48 : (pf_idx + 1) * 48, pf_idx * 24 : (pf_idx + 1) * 24] = np.kron(u_minus, np.eye(3, dtype=np.complex128))
    diag_pp_err = float(np.linalg.norm(proj_p.T @ mf_5 @ proj_p, ord="fro"))
    diag_mm_err = float(np.linalg.norm(proj_m.T @ mf_5 @ proj_m, ord="fro"))
    b_block_5 = proj_p.T @ mf_5 @ proj_m
    b_free_5 = proj_p.T @ m0_5 @ proj_m
    ratio_b5 = np.linalg.solve(b_free_5, b_block_5)
    eigs_b5 = np.linalg.eigvals(ratio_b5)
    sgn_b5, logabs_b5 = np.linalg.slogdet(ratio_b5)
    det_phase_sin = abs(float(sgn_b5.imag))
    det_phase_cos = float(sgn_b5.real)
    max_kramers_pair_err = 0.0
    kramers_paired_ok = 1
    used = [0] * len(eigs_b5)
    for idx_i in range(len(eigs_b5)):
        if used[idx_i] != 0:
            continue
        best_j = -1
        best_d = 1e9
        lam_i = eigs_b5[idx_i]
        for idx_j in range(idx_i + 1, len(eigs_b5)):
            if used[idx_j] != 0:
                continue
            d_pair = min(abs(eigs_b5[idx_j] - lam_i), abs(eigs_b5[idx_j] - lam_i.conjugate()))
            if d_pair < best_d:
                best_d = d_pair
                best_j = idx_j
        if best_j < 0:
            kramers_paired_ok = 0
            break
        used[idx_i] = 1
        used[best_j] = 1
        max_kramers_pair_err = max(max_kramers_pair_err, float(best_d) / max(abs(lam_i), 1.0))
    q5_red = u_plus.conj().T @ q5_u @ u_plus.conj()
    q5_red_sq_err = float(np.linalg.norm(q5_red @ q5_red.conj() + np.eye(8, dtype=np.complex128), ord="fro"))
    t6_red = u_plus.conj().T @ t6_u @ u_plus.conj()
    t6_red_sq_err = float(np.linalg.norm(t6_red @ t6_red.conj() - np.eye(8, dtype=np.complex128), ord="fro"))
    checks["algebraic_quaternionic_d5_vs_real_d6"] = int(
        j78_sq_err < 1e-13
        and q5_sq_err < 1e-13
        and t6_sq_err < 1e-13
        and q5_j78_anti_err < 1e-13
        and t6_j78_anti_err < 1e-13
        and q5_comm_err < 1e-13
        and t6_comm_err < 1e-13
        and j78_comm_err < 1e-13
        and u_plus.shape == (16, 8)
        and u_minus.shape == (16, 8)
        and iso_err < 1e-13
        and pf4_err < 1e-13
        and q5_red_sq_err < 1e-12
        and t6_red_sq_err < 1e-12
        and diag_pp_err < 1e-12
        and diag_mm_err < 1e-12
        and det_phase_sin < 1e-12
        and det_phase_cos > 1.0 - 1e-12
        and kramers_paired_ok == 1
        and max_kramers_pair_err < 1e-11
        and math.isfinite(float(logabs_b5))
    )

    # 3. Full dimensional scan d = 1..9 (30 trials each, m_cut = 2, T = 0.4)
    dim_rows: list[dict] = []
    d_le5_all_pos = 1
    d6_to_8_real_ok = 1
    d6_nonzero_flips = 0
    d6_zero_flips = 0
    d6_first_nonzero: dict = {}
    d6_first_zero: dict = {}
    d9_max_sin = 0.0

    for d_axes in range(1, 10):
        rng_d = np.random.default_rng(20260200 + d_axes)
        n_trials = 30 if d_axes <= 6 else 15
        n_neg = 0
        min_cos = 2.0
        max_abs_sin = 0.0
        for tr_idx in range(n_trials):
            x0 = np.zeros((9, 3), dtype=np.complex128)
            x1 = np.zeros((9, 3), dtype=np.complex128)
            x2 = np.zeros((9, 3), dtype=np.complex128)
            x0[:d_axes] = rng_d.standard_normal((d_axes, 3)) * 3.0
            x1[:d_axes] = (rng_d.standard_normal((d_axes, 3)) + 1.0j * rng_d.standard_normal((d_axes, 3))) * 3.0
            x2[:d_axes] = (rng_d.standard_normal((d_axes, 3)) + 1.0j * rng_d.standard_normal((d_axes, 3))) * 3.0
            hol = rng_d.standard_normal(3) * 0.5
            modes = {0: x0, 1: x1, -1: x1.conj(), 2: x2, -2: x2.conj()}
            m0_t, dl_t = _build_matsubara_dirac(modes, hol, f2, gammas, m_cut=2, temp_val=0.4)
            ang = float(np.imag(_pfaffian_phase_log(m0_t + dl_t) - _pfaffian_phase_log(m0_t)))
            c_val = math.cos(ang)
            s_val = abs(math.sin(ang))
            min_cos = min(min_cos, c_val)
            max_abs_sin = max(max_abs_sin, s_val)
            if c_val < -0.999999:
                n_neg += 1
                if d_axes == 6 and not d6_first_nonzero:
                    d6_first_nonzero = {
                        "trial": tr_idx,
                        "cos": _round_clean(c_val, 8),
                        "abs_sin": float(f"{s_val:.2e}"),
                    }
        if d_axes <= 5:
            if n_neg != 0 or min_cos < 1.0 - 1e-11 or max_abs_sin > 1e-11:
                d_le5_all_pos = 0
        if d_axes == 6:
            d6_nonzero_flips = n_neg
        if d_axes in (6, 7, 8) and max_abs_sin >= 1e-10:
            d6_to_8_real_ok = 0
        if d_axes == 9:
            d9_max_sin = max_abs_sin
        dim_rows.append({
            "d_axes": d_axes,
            "trials": n_trials,
            "sign_flips": n_neg,
            "min_cos": _round_clean(min_cos, 6),
            "max_abs_sin": float(f"{max_abs_sin:.2e}"),
        })

    # Additional d = 6 zero-holonomy ensemble (30 trials, holonomy_vec = 0)
    rng_d6z = np.random.default_rng(20260266)
    d6z_max_sin = 0.0
    zero_hol = np.zeros(3, dtype=np.float64)
    for tr_idx in range(30):
        x0 = np.zeros((9, 3), dtype=np.complex128)
        x1 = np.zeros((9, 3), dtype=np.complex128)
        x2 = np.zeros((9, 3), dtype=np.complex128)
        x0[:6] = rng_d6z.standard_normal((6, 3)) * 3.0
        x1[:6] = (rng_d6z.standard_normal((6, 3)) + 1.0j * rng_d6z.standard_normal((6, 3))) * 3.0
        x2[:6] = (rng_d6z.standard_normal((6, 3)) + 1.0j * rng_d6z.standard_normal((6, 3))) * 3.0
        modes = {0: x0, 1: x1, -1: x1.conj(), 2: x2, -2: x2.conj()}
        m0_t, dl_t = _build_matsubara_dirac(modes, zero_hol, f2, gammas, m_cut=2, temp_val=0.4)
        ang = float(np.imag(_pfaffian_phase_log(m0_t + dl_t) - _pfaffian_phase_log(m0_t)))
        c_val = math.cos(ang)
        s_val = abs(math.sin(ang))
        d6z_max_sin = max(d6z_max_sin, s_val)
        if c_val < -0.999999:
            d6_zero_flips += 1
            if not d6_first_zero:
                d6_first_zero = {
                    "trial": tr_idx,
                    "cos": _round_clean(c_val, 8),
                    "abs_sin": float(f"{s_val:.2e}"),
                }

    checks["d_le_5_zero_sign_flips_30_trials_each"] = int(d_le5_all_pos == 1)
    checks["d6_minimal_real_sign_flips_nonzero_and_zero_holonomy"] = int(
        d6_to_8_real_ok == 1 and d6_nonzero_flips >= 2 and d6_zero_flips >= 2 and d6z_max_sin < 1e-10
    )
    checks["d9_genuinely_complex_phase"] = int(d9_max_sin > 0.1)

    return checks, {
        "parlett_reid_4x4_err": float(f"{pf4_err:.2e}"),
        "clifford_max_err": float(f"{cliff_err:.2e}"),
        "tr_gamma1_to_9_abs": _round_clean(tr9_abs, 6),
        "max_subproduct_trace": float(f"{max_sub_tr:.2e}"),
        "q5_reduced_quaternionic_err": float(f"{q5_red_sq_err:.2e}"),
        "t6_reduced_real_err": float(f"{t6_red_sq_err:.2e}"),
        "d5_reduced_det_phase_cos": _round_clean(det_phase_cos, 8),
        "d5_reduced_det_phase_sin": float(f"{det_phase_sin:.2e}"),
        "d5_kramers_pair_max_err": float(f"{max_kramers_pair_err:.2e}"),
        "dimensional_scan_d1_to_d9": dim_rows,
        "d6_nonzero_holonomy_sign_flips_out_of_30": d6_nonzero_flips,
        "d6_nonzero_first_witness": d6_first_nonzero,
        "d6_zero_holonomy_sign_flips_out_of_30": d6_zero_flips,
        "d6_zero_holonomy_max_abs_sin": float(f"{d6z_max_sin:.2e}"),
        "d6_zero_first_witness": d6_first_zero,
    }


def verify_d6_mcut1_spectral_blind_witness(gammas: list[np.ndarray], f2: np.ndarray) -> tuple[dict[str, int], dict]:
    """Minimal-dimension d = 6, m_cut = 1 spectral-norm blind witness, node Schur counterexample, and SU(10) branch."""
    checks: dict[str, int] = {}
    witness_records: list[dict] = []
    witnesses_all_ok = 1

    def _eval_seed_rot(seed_val: int, rot_deg: int) -> tuple[float, float, float, float, float, float, float, float, dict[int, np.ndarray], dict[int, np.ndarray]]:
        rng_w = np.random.default_rng(seed_val)
        x0 = np.zeros((9, 3), dtype=np.complex128)
        x1 = np.zeros((9, 3), dtype=np.complex128)
        x0[:6] = rng_w.standard_normal((6, 3)) * 2.5
        x1[:6] = (rng_w.standard_normal((6, 3)) + 1.0j * rng_w.standard_normal((6, 3))) * 2.5
        hol = rng_w.standard_normal(3) * 0.5

        def _eval_rot(phi_rad: float) -> tuple[float, float, float, float, dict[int, np.ndarray]]:
            cp = math.cos(phi_rad)
            sp_r = math.sin(phi_rad)
            rot_mat = np.array([[cp, -sp_r, 0.0], [sp_r, cp, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
            y0 = x0.copy()
            y1 = x1.copy()
            y0[5] = rot_mat @ y0[5]
            y1[5] = rot_mat @ y1[5]
            md = {0: y0, 1: y1, -1: y1.conj()}
            m0_w, dl_w = _build_matsubara_dirac(md, hol, f2, gammas, m_cut=1, temp_val=0.4)
            ang = float(np.imag(_pfaffian_phase_log(m0_w + dl_w) - _pfaffian_phase_log(m0_w)))
            t_mat = np.linalg.solve(m0_w, dl_w)
            sv = np.linalg.svdvals(t_mat)
            t_op = float(sv[0])
            t_s9 = float(np.sum(sv ** 9)) ** (1.0 / 9.0)
            return math.cos(ang), abs(math.sin(ang)), t_op, t_s9, md

        c_pos, s_pos, op_pos, s9_pos, md_pos = _eval_rot(0.0)
        c_neg, s_neg, op_neg, s9_neg, md_neg = _eval_rot(math.radians(float(rot_deg)))
        return c_pos, s_pos, op_pos, s9_pos, c_neg, s_neg, op_neg, s9_neg, md_pos, md_neg

    # Seed-search transparency scan over seeds 0..63 and angles (30, 60, 90, 120, 150, 180) deg
    angles_scanned = (30, 60, 90, 120, 150, 180)
    seeds_scanned_n = 64
    discovered_pairs: list[list[int]] = []
    for s_cand in range(seeds_scanned_n):
        rng_c = np.random.default_rng(s_cand)
        x0_c = np.zeros((9, 3), dtype=np.complex128)
        x1_c = np.zeros((9, 3), dtype=np.complex128)
        x0_c[:6] = rng_c.standard_normal((6, 3)) * 2.5
        x1_c[:6] = (rng_c.standard_normal((6, 3)) + 1.0j * rng_c.standard_normal((6, 3))) * 2.5
        hol_c = rng_c.standard_normal(3) * 0.5
        md0_c = {0: x0_c, 1: x1_c, -1: x1_c.conj()}
        m0_c, dl0_c = _build_matsubara_dirac(md0_c, hol_c, f2, gammas, m_cut=1, temp_val=0.4)
        lp_free_c = _pfaffian_phase_log(m0_c)
        c0_c = math.cos(float(np.imag(_pfaffian_phase_log(m0_c + dl0_c) - lp_free_c)))
        if c0_c <= 0.999999:
            continue
        sv0_c = np.linalg.svdvals(np.linalg.solve(m0_c, dl0_c))
        op0_c = float(sv0_c[0])
        s90_c = float(np.sum(sv0_c ** 9)) ** (1.0 / 9.0)
        for ang_deg in angles_scanned:
            rad_a = math.radians(float(ang_deg))
            ca, sa = math.cos(rad_a), math.sin(rad_a)
            rm = np.array([[ca, -sa, 0.0], [sa, ca, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
            y0_c = x0_c.copy()
            y1_c = x1_c.copy()
            y0_c[5] = rm @ y0_c[5]
            y1_c[5] = rm @ y1_c[5]
            _, dl_a = _build_matsubara_dirac({0: y0_c, 1: y1_c, -1: y1_c.conj()}, hol_c, f2, gammas, m_cut=1, temp_val=0.4)
            ca_pf = math.cos(float(np.imag(_pfaffian_phase_log(m0_c + dl_a) - lp_free_c)))
            if ca_pf >= -0.999999:
                continue
            sva_c = np.linalg.svdvals(np.linalg.solve(m0_c, dl_a))
            opa_c = float(sva_c[0])
            s9a_c = float(np.sum(sva_c ** 9)) ** (1.0 / 9.0)
            if opa_c < op0_c and s9a_c < s90_c:
                discovered_pairs.append([s_cand, ang_deg])

    for seed_val, rot_deg in ((52, 90), (38, 120)):
        c_pos, s_pos, op_pos, s9_pos, c_neg, s_neg, op_neg, s9_neg, md_pos, md_neg = _eval_seed_rot(seed_val, rot_deg)
        max_tau_diff = 0.0
        for idx_t in range(33):
            tau = float(idx_t) / 32.0
            e_p = complex(math.cos(2.0 * math.pi * tau), math.sin(2.0 * math.pi * tau))
            e_m = complex(math.cos(2.0 * math.pi * tau), -math.sin(2.0 * math.pi * tau))
            xp_tau = np.real(md_pos[0] + md_pos[1] * e_p + md_pos[-1] * e_m)
            xn_tau = np.real(md_neg[0] + md_neg[1] * e_p + md_neg[-1] * e_m)
            for ax in range(9):
                diff_n = abs(float(np.linalg.norm(xp_tau[ax])) - float(np.linalg.norm(xn_tau[ax])))
                if diff_n > max_tau_diff:
                    max_tau_diff = diff_n
        max_mode_diff = 0.0
        for km in (0, 1, -1):
            for ax in range(9):
                diff_m = abs(float(np.linalg.norm(md_pos[km][ax])) - float(np.linalg.norm(md_neg[km][ax])))
                if diff_m > max_mode_diff:
                    max_mode_diff = diff_m

        if not (
            c_pos > 0.999999
            and c_neg < -0.999999
            and s_pos < 1e-13
            and s_neg < 1e-13
            and op_neg < op_pos
            and s9_neg < s9_pos
            and max_tau_diff < 1e-14
            and max_mode_diff < 1e-14
        ):
            witnesses_all_ok = 0

        witness_records.append({
            "seed": seed_val,
            "d_axes": 6,
            "m_cut": 1,
            "axis_rotated": 5,
            "rotation_deg": rot_deg,
            "pos_branch": {
                "cos": _round_clean(c_pos, 8),
                "abs_sin": float(f"{s_pos:.2e}"),
                "T_op": _round_clean(op_pos, 6),
                "T_S9": _round_clean(s9_pos, 6),
            },
            "neg_branch": {
                "cos": _round_clean(c_neg, 8),
                "abs_sin": float(f"{s_neg:.2e}"),
                "T_op": _round_clean(op_neg, 6),
                "T_S9": _round_clean(s9_neg, 6),
            },
            "T_op_delta_pct": _round_clean(100.0 * (op_neg - op_pos) / op_pos, 4),
            "T_S9_delta_pct": _round_clean(100.0 * (s9_neg - s9_pos) / s9_pos, 4),
            "max_single_time_norm_diff": float(f"{max_tau_diff:.2e}"),
            "max_fourier_mode_norm_diff": float(f"{max_mode_diff:.2e}"),
        })

    checks["minimal_d6_mcut1_spectral_norm_blind_witnesses"] = int(
        witnesses_all_ok == 1
        and [52, 90] in discovered_pairs
        and [38, 120] in discovered_pairs
    )

    # Exact deterministic integer SU(2), d = 6, m_cut = 1 Pfaffian ratio Pf(1)/Pf(0) = -11578426335
    eye2_i = np.eye(2, dtype=np.int64)
    z2_i = np.diag(np.array([1, -1], dtype=np.int64))
    j_lev = np.zeros((3, 3, 3), dtype=np.int64)
    for ii in range(3):
        jj, ll = (ii + 1) % 3, (ii + 2) % 3
        j_lev[ii, jj, ll] = 1
        j_lev[ii, ll, jj] = -1
    f_nil = np.array([[0, 1], [0, 0]], dtype=np.int64)
    c_ferm = [
        np.kron(f_nil, np.kron(eye2_i, eye2_i)),
        np.kron(z2_i, np.kron(f_nil, eye2_i)),
        np.kron(z2_i, np.kron(z2_i, f_nil)),
    ]
    q_int = sum(np.kron(c_m, j_m) for c_m, j_m in zip(c_ferm, j_lev))
    p_int = q_int.T @ q_int
    u24_i = np.eye(24, dtype=np.int64)
    minpoly_zero = int(not (p_int @ (p_int - u24_i) @ (p_int - 2 * u24_i) @ (p_int - 4 * u24_i)).any())
    mom_p = [int(np.trace(np.linalg.matrix_power(p_int, k_p))) for k_p in range(4)]
    pf_ratio_exact = ((-3) ** 8) * ((-7) ** 6) * (-15)
    det_num = float(np.linalg.det(np.eye(24, dtype=np.float64) - 4.0 * p_int.astype(np.float64)))
    det_rel_err = abs(det_num - float(pf_ratio_exact)) / abs(float(pf_ratio_exact))
    checks["exact_deterministic_su2_d6_mcut1_pfaffian_ratio_minus_11578426335"] = int(
        minpoly_zero == 1 and mom_p == [24, 24, 48, 120] and pf_ratio_exact == -11578426335 and det_rel_err < 1e-12
    )

    # Exact int64 Schur complement node counterexample at d_ax = 6, t = 1/4 (refuting nodal O(eps^3))
    # AND SU(10) 25-copy unwrapped phase vs principal-log branch counterexample!
    x_pauli = np.array([[0, 1], [1, 0]], dtype=np.int64)
    y_pauli = np.array([[0, -1.0j], [1.0j, 0]], dtype=np.complex128)
    z_pauli = np.diag(np.array([1, -1], dtype=np.int64))
    c_diag = np.diag(np.array([1.0, 1.0j, 1.0], dtype=np.complex128))
    j_rot = [c_diag.conj().T @ a_j @ c_diag for a_j in j_lev]
    c_ops = [
        reduce(np.kron, [z_pauli] * ax_i + [f_nil] + [eye2_i] * (2 - ax_i))
        for ax_i in range(3)
    ]
    q_node_c = sum(np.kron(np.kron(h_c * c_m, eye2_i), u_m) for c_m, u_m, h_c in zip(c_ops, j_rot, (-1.0j, 1.0, -1.0j)))
    f0_node_c = -1.0j * sum(
        np.kron(reduce(np.kron, [z_pauli, z_pauli, z_pauli, s_p]), u_m)
        for s_p, u_m in zip((x_pauli, y_pauli, z_pauli), j_rot)
    )
    q_node = np.rint(q_node_c.real).astype(np.int64)
    f0_node = np.rint(f0_node_c.real).astype(np.int64)
    q_exact_int = int(np.array_equal(q_node_c, q_node))
    f0_exact_int = int(np.array_equal(f0_node_c, f0_node))
    eye96 = np.eye(96, dtype=np.int64)
    z48 = np.zeros_like(q_node)
    k_node = np.block([[z48, q_node], [q_node.T, z48]])
    l0_node = np.block([[-f0_node, z48], [z48, f0_node]])
    j_sq = k_node @ k_node
    u_poly = j_sq @ (j_sq - eye96) @ (j_sq - 2 * eye96)
    p6_num = u_poly @ (2 * eye96 + k_node)
    r36_num = 4 * (2 * eye96 + k_node) @ (72 * eye96 + 24 * j_sq + 12 * j_sq @ (j_sq - eye96) - 13 * u_poly) + 3 * u_poly @ (2 * eye96 - k_node)
    p6_div_ok = int(not (p6_num % 16).any())
    r36_div_ok = int(not (r36_num % 16).any())
    p6_mat = p6_num // 16
    r36_mat = r36_num // 16
    tr_p6_ok = int(int(np.trace(p6_mat)) == 12)
    p6_idemp_ok = int(np.array_equal(p6_mat @ p6_mat, 6 * p6_mat))
    ker_p6_ok = int(not ((2 * eye96 - k_node) @ p6_mat).any())
    p6_r36_orth_ok = int(not (p6_mat @ r36_mat).any())
    r36_inv_ok = int(np.array_equal((2 * eye96 - k_node) @ r36_mat, 12 * (6 * eye96 - p6_mat)))
    tr_r36_l0_ok = int(int(np.trace(r36_mat @ l0_node)) == 0)
    p6_l0_p6_ok = int(not (p6_mat @ l0_node @ p6_mat).any())
    schur_quad_ok = int(np.array_equal(p6_mat @ l0_node @ r36_mat @ l0_node @ p6_mat, 4 * 36 * 6 * p6_mat))
    schur_cubic_ok = int(
        np.array_equal(p6_mat @ l0_node @ r36_mat @ l0_node @ r36_mat @ l0_node @ p6_mat, -8 * (36 ** 2) * 6 * p6_mat)
    )
    node_int64_all_ok = int(
        q_exact_int == 1
        and f0_exact_int == 1
        and p6_div_ok == 1
        and r36_div_ok == 1
        and tr_p6_ok == 1
        and p6_idemp_ok == 1
        and ker_p6_ok == 1
        and p6_r36_orth_ok == 1
        and r36_inv_ok == 1
        and tr_r36_l0_ok == 1
        and p6_l0_p6_ok == 1
        and schur_quad_ok == 1
        and schur_cubic_ok == 1
    )

    # Floating verification at eps = 1e-4: |sin(theta_Pf)| / eps -> 2.0 (linear O(eps), refuting nodal O(eps^3))
    eps_node = 1e-4
    mat_node_eps = np.eye(96, dtype=np.complex128) - 0.5 * k_node.astype(np.float64) + (1.0j * eps_node) * l0_node.astype(np.float64)
    det_node_eps = complex(np.linalg.det(mat_node_eps))
    sin_over_eps_node = abs(math.sin(0.5 * float(np.angle(det_node_eps)))) / eps_node

    # Oscillatory nodal t = 1/4 transverse perturbation B = [[-F_0, -F_0], [F_0, F_0]]
    # corresponding to X_{6+a}(tau) = (eps / 2)(1 + 2 cos(2 tau)) sigma_a:
    # P_6 B P_6 = 0, P_6 B R_36 B P_6 = 0, P_6 B R_36 B R_36 B P_6 = -8 * 36^2 * 6 P_6 => |sin(theta_Pf)| -> 1!
    b_osc_node = np.block([[-f0_node, -f0_node], [f0_node, f0_node]])
    p6_b_p6_zero = int(not (p6_mat @ b_osc_node @ p6_mat).any())
    p6_b_r36_b_p6_zero = int(not (p6_mat @ b_osc_node @ r36_mat @ b_osc_node @ p6_mat).any())
    p6_b_cubic_exact = int(
        np.array_equal(
            p6_mat @ b_osc_node @ r36_mat @ b_osc_node @ r36_mat @ b_osc_node @ p6_mat,
            -8 * (36 ** 2) * 6 * p6_mat,
        )
    )
    osc_eps_list = (0.02, 0.01, 0.005, 0.001)
    osc_expected_sins = (0.99919210, 0.99979951, 0.99994997, 0.99999800)
    osc_rows: list[dict] = []
    osc_sins_ok = 1
    eye96_c = np.eye(96, dtype=np.complex128)
    k_node_f = k_node.astype(np.float64)
    b_osc_f = b_osc_node.astype(np.float64)
    l0_node_f = l0_node.astype(np.float64)
    for eps_o, exp_sin_o in zip(osc_eps_list, osc_expected_sins):
        sgn_osc, _ = np.linalg.slogdet(eye96_c - 0.5 * k_node_f + (1.0j * eps_o) * b_osc_f)
        sin_osc = abs(math.sin(0.5 * float(np.angle(sgn_osc))))
        sgn_stat, _ = np.linalg.slogdet(eye96_c - 0.5 * k_node_f + (1.0j * eps_o) * l0_node_f)
        sin_stat = abs(math.sin(0.5 * float(np.angle(sgn_stat))))
        if not (abs(sin_osc - exp_sin_o) < 1e-7 and abs(sin_stat / eps_o - 2.0) < 100.0 * (eps_o * eps_o)):
            osc_sins_ok = 0
        osc_rows.append({
            "eps": eps_o,
            "osc_abs_sin_theta_Pf": _round_clean(sin_osc, 8),
            "static_abs_sin_theta_Pf": _round_clean(sin_stat, 8),
            "static_abs_sin_over_eps": _round_clean(sin_stat / eps_o, 6),
        })

    # SU(10) 25-copy unwrapped vs principal-log branch counterexample at eps = 0.1
    t_branch = -0.5 * k_node.astype(np.float64) + 0.1j * l0_node.astype(np.float64)
    eigs_br = np.linalg.eigvals(t_branch)
    r_spec_br = float(np.max(np.abs(eigs_br)))
    op_norm_br = float(np.linalg.norm(t_branch, ord=2))
    theta_1copy = float(np.imag(np.sum(np.log(1.0 + eigs_br))) / 2.0)
    theta_25copy = 25.0 * theta_1copy
    abs_arg_p_25 = abs(float(np.angle(np.exp(1.0j * theta_25copy))))
    half_abs_arg_det_25 = 0.5 * abs(float(np.angle(np.exp(2.0j * theta_25copy))))
    checks["prop4a_int64_node_schur_linear_sin_and_su10_25copy_branch"] = int(
        node_int64_all_ok == 1
        and abs(sin_over_eps_node - 2.0) < 1e-4
        and theta_25copy > math.pi
        and abs(theta_25copy - 3.47131084) < 1e-6
        and abs(abs_arg_p_25 - 2.81187447) < 1e-6
        and abs(half_abs_arg_det_25 - 0.32971818) < 1e-6
    )
    checks["nodal_t14_oscillatory_int64_schur_and_abs_sin_to_1"] = int(
        p6_b_p6_zero == 1
        and p6_b_r36_b_p6_zero == 1
        and p6_b_cubic_exact == 1
        and schur_quad_ok == 1
        and osc_sins_ok == 1
    )

    # Exact arbitrary-precision integer proof of SU(16) (64-copy) right-half-plane exit below r_spec < 0.9:
    # 15/16 scaling of the 6-axis + 3-axis configuration gives Z = -5*K + i*L_0 and T_Mat = (3/32)*Z.
    # 10 exact integer squarings bound r_spec(T_Mat) < 0.9 via 5^2048 * ||Z^1024||_F^2 < 48^2048,
    # while exact Faddeev-LeVerrier computes D = det(32*I + 3*Z) in Z[i] and 5 squarings prove
    # Re(D^32) < 0, Im(D^32) > 0, |Arg(D^32)| = 1.645276894 > pi/2!
    def _cmul_obj(
        p_ab: tuple[np.ndarray, np.ndarray], p_cd: tuple[np.ndarray, np.ndarray]
    ) -> tuple[np.ndarray, np.ndarray]:
        u_m, v_m = p_ab
        w_m, x_m = p_cd
        return u_m @ w_m - v_m @ x_m, u_m @ x_m + v_m @ w_m

    def _csq_int(a_v: int, b_v: int) -> tuple[int, int]:
        return a_v * a_v - b_v * b_v, 2 * a_v * b_v

    n_cc_rhp, lab_cc_rhp = connected_components(np.abs(k_node) + np.abs(l0_node), directed=0)
    total_z1024_frob_sq = 0
    total_z2048_frob_sq = 0
    det_re_int = 1
    det_im_int = 0
    fl_div_all_ok = 1
    cc_sizes: list[int] = []
    cc_ab_blocks: list[tuple[int, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = []
    for cc_k in range(int(n_cc_rhp)):
        idx_b = np.flatnonzero(lab_cc_rhp == cc_k)
        n_b = int(len(idx_b))
        cc_sizes.append(n_b)
        e_obj = np.array([[1 if ri == ci else 0 for ci in range(n_b)] for ri in range(n_b)], dtype=object)
        z_obj = np.array([[0 for _ in range(n_b)] for _ in range(n_b)], dtype=object)
        a_obj = np.array([[-5 * int(k_node[int(ii), int(jj)]) for jj in idx_b] for ii in idx_b], dtype=object)
        b_obj = np.array([[int(l0_node[int(ii), int(jj)]) for jj in idx_b] for ii in idx_b], dtype=object)
        cc_ab_blocks.append((n_b, e_obj, z_obj, a_obj, b_obj))
        w_pow = (a_obj, b_obj)
        for _ in range(10):
            w_pow = _cmul_obj(w_pow, w_pow)
        total_z1024_frob_sq += int((w_pow[0] * w_pow[0]).sum()) + int((w_pow[1] * w_pow[1]).sum())
        w_pow = _cmul_obj(w_pow, w_pow)
        total_z2048_frob_sq += int((w_pow[0] * w_pow[0]).sum()) + int((w_pow[1] * w_pow[1]).sum())

        j_fl = (32 * e_obj + 3 * a_obj, 3 * b_obj)
        r_fl = (e_obj, z_obj)
        u_c = 0
        v_c = 0
        for step_j in range(1, n_b + 1):
            p_fl, d_fl = _cmul_obj(j_fl, r_fl)
            tr_p = int(p_fl.trace())
            tr_d = int(d_fl.trace())
            if (tr_p % step_j) != 0 or (tr_d % step_j) != 0:
                fl_div_all_ok = 0
            u_c = -(tr_p // step_j)
            v_c = -(tr_d // step_j)
            r_fl = (p_fl + u_c * e_obj, d_fl + v_c * e_obj)
        sgn_nb = 1 if (n_b % 2 == 0) else -1
        det_re_int, det_im_int = (
            sgn_nb * (det_re_int * u_c - det_im_int * v_c),
            sgn_nb * (det_re_int * v_c + det_im_int * u_c),
        )

    pow5_2048 = 5 ** 2048
    pow48_2048 = 48 ** 2048
    rspec_lt_0p9_exact_int = int(pow5_2048 * total_z1024_frob_sq < pow48_2048)
    ratio_z1024_bound = (pow5_2048 * total_z1024_frob_sq) / pow48_2048
    rspec_ub_from_z1024 = 0.9 * (ratio_z1024_bound ** (1.0 / 2048.0))
    pow5_4096 = pow5_2048 * pow5_2048
    pow48_4096 = pow48_2048 * pow48_2048
    rspec_lt_0p899273_exact_int = int(
        pow5_4096 * total_z2048_frob_sq * (900000 ** 4096) < ((48 * 899273) ** 4096)
    )
    ratio_z2048_bound = (pow5_4096 * total_z2048_frob_sq) / pow48_4096
    rspec_ub_from_z2048 = 0.9 * (ratio_z2048_bound ** (1.0 / 4096.0))
    t_mat_rhp_f = (3.0 / 32.0) * (-5.0 * k_node_f + 1.0j * l0_node_f)
    eigs_rhp_f = np.linalg.eigvals(t_mat_rhp_f)
    rspec_rhp_float = float(np.max(np.abs(eigs_rhp_f)))

    d32_re, d32_im = det_re_int, det_im_int
    for _ in range(5):
        d32_re, d32_im = _csq_int(d32_re, d32_im)
    d32_re_neg_ok = int(d32_re < 0)
    d32_im_pos_ok = int(d32_im > 0)
    arg_d32_rad = math.atan2(1.0, d32_re / d32_im) if d32_im > 0 else 0.0
    checks["su16_exact_integer_rhp_exit_below_rspec_0p9"] = int(
        q_exact_int == 1
        and f0_exact_int == 1
        and fl_div_all_ok == 1
        and rspec_lt_0p9_exact_int == 1
        and rspec_lt_0p899273_exact_int == 1
        and abs(ratio_z1024_bound - 0.452310105883) < 1e-9
        and abs(rspec_ub_from_z1024 - 0.899651411015) < 1e-9
        and abs(ratio_z2048_bound - 0.036506904894) < 1e-9
        and abs(rspec_ub_from_z2048 - 0.899272943130) < 1e-9
        and rspec_ub_from_z2048 < 0.899273 < 0.9
        and rspec_ub_from_z1024 < 0.9
        and rspec_rhp_float < rspec_ub_from_z2048
        and d32_re_neg_ok == 1
        and d32_im_pos_ok == 1
        and arg_d32_rad > 0.5 * math.pi
        and abs(arg_d32_rad - 1.645276894) < 1e-7
    )

    # Dimension-uniform radius refutation scaling family:
    # Scale the exact SU(2) block T_Mat(1) = (3/32)(-5*K + i*L_0) by s in (0.5, 0.25, 0.1),
    # compute exact theta(s) = arg(p(s)) via integer Faddeev-LeVerrier on 32*q*I + 3*p*Z (zero cancellation!),
    # embed s X (x) I_k in su(2k) (giving k^2 nontrivial adjoint copies + k^2 - 1 zero modes),
    # set k(s) = round(sqrt(pi / |theta(s)|)), and verify r_spec(s) = s * r_spec(1) -> 0 while Re(p(s)^(k^2)) < 0!
    su2k_copy_check_ok = 1
    su2k_copy_rows: list[dict] = []
    sz_su2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    for k_emb in (2, 3):
        n_emb = 2 * k_emb
        f_emb = _su_n_structure_constants(n_emb)
        # Build explicit su(2k) orthonormal Hermitian basis to compute ad_{sz (x) I_k} spectrum
        gens_emb: list[np.ndarray] = []
        inv_rt2_e = 1.0 / math.sqrt(2.0)
        for ri in range(n_emb):
            for ci in range(ri + 1, n_emb):
                mr = np.zeros((n_emb, n_emb), dtype=np.complex128)
                mr[ri, ci] = inv_rt2_e
                mr[ci, ri] = inv_rt2_e
                gens_emb.append(mr)
                mi = np.zeros((n_emb, n_emb), dtype=np.complex128)
                mi[ri, ci] = -1.0j * inv_rt2_e
                mi[ci, ri] = 1.0j * inv_rt2_e
                gens_emb.append(mi)
        for kd in range(1, n_emb):
            md = np.zeros((n_emb, n_emb), dtype=np.complex128)
            for ri in range(kd):
                md[ri, ri] = 1.0
            md[kd, kd] = -float(kd)
            md /= math.sqrt(float(kd * (kd + 1)))
            gens_emb.append(md)
        x_emb = np.kron(sz_su2, np.eye(k_emb, dtype=np.complex128))
        c_emb = np.array([float(np.real(np.trace(x_emb @ gm))) for gm in gens_emb], dtype=np.float64)
        ad_emb = np.tensordot(c_emb, f_emb, axes=([0], [0]))
        sv_emb = np.linalg.svdvals(ad_emb)
        # In su(2), ad_{sz} has 2 nonzero singular values (= 2) and 1 zero singular value;
        # k^2 copies give 2 * k^2 nonzero singular values (= 2) and (k^2 + k^2 - 1) = 2*k^2 - 1 zero singular values!
        n_nz_emb = int(np.sum(sv_emb > 1.0))
        n_z_emb = int(np.sum(sv_emb < 1e-12))
        if n_nz_emb != 2 * k_emb * k_emb or n_z_emb != 2 * k_emb * k_emb - 1:
            su2k_copy_check_ok = 0
        su2k_copy_rows.append({
            "k": k_emb,
            "su_rank_2k": n_emb,
            "nontrivial_su2_adjoint_copies_k2": n_nz_emb // 2,
            "zero_modes_2k2_minus_1": n_z_emb,
        })

    scaling_rows: list[dict] = []
    scaling_all_ok = su2k_copy_check_ok
    scaling_rspecs: list[float] = []
    for num_s, den_s in ((1, 2), (1, 4), (1, 10)):
        s_flt = float(num_s) / float(den_s)
        ds_re = 1
        ds_im = 0
        fl_s_ok = 1
        for n_b, e_obj, z_obj, a_obj, b_obj in cc_ab_blocks:
            j_s = (32 * den_s * e_obj + 3 * num_s * a_obj, 3 * num_s * b_obj)
            r_s = (e_obj, z_obj)
            u_s = 0
            v_s = 0
            for step_j in range(1, n_b + 1):
                p_s, d_s = _cmul_obj(j_s, r_s)
                tr_p = int(p_s.trace())
                tr_d = int(d_s.trace())
                if (tr_p % step_j) != 0 or (tr_d % step_j) != 0:
                    fl_s_ok = 0
                u_s = -(tr_p // step_j)
                v_s = -(tr_d // step_j)
                r_s = (p_s + u_s * e_obj, d_s + v_s * e_obj)
            sgn_nb = 1 if (n_b % 2 == 0) else -1
            ds_re, ds_im = (
                sgn_nb * (ds_re * u_s - ds_im * v_s),
                sgn_nb * (ds_re * v_s + ds_im * u_s),
            )
        theta_exact_s = 0.5 * math.atan(ds_im / ds_re) if ds_re > 0 else 0.0
        theta_eig_s = 0.5 * float(np.imag(np.sum(np.log(1.0 + s_flt * eigs_rhp_f))))
        theta_diff_s = abs(theta_exact_s - theta_eig_s)
        k_s = int(round(math.sqrt(math.pi / abs(theta_exact_s))))
        k2_s = k_s * k_s
        k2_theta_s = float(k2_s) * theta_exact_s
        cos_k2_theta_s = math.cos(k2_theta_s)
        err_to_pi_s = abs(abs(k2_theta_s) - math.pi)
        err_over_sqrt_th = err_to_pi_s / math.sqrt(abs(theta_exact_s))
        rspec_s = s_flt * rspec_rhp_float
        scaling_rspecs.append(rspec_s)
        if not (
            fl_s_ok == 1
            and ds_re > 0
            and ds_im != 0
            and abs(theta_exact_s) > 0.0
            and theta_diff_s < 1e-14
            and cos_k2_theta_s < -0.999
            and err_over_sqrt_th < math.sqrt(math.pi) + 0.05
        ):
            scaling_all_ok = 0
        scaling_rows.append({
            "s": s_flt,
            "r_spec_s": _round_clean(rspec_s, 10),
            "theta_s_exact_int_FL": float(f"{theta_exact_s:.10e}"),
            "theta_s_float_eig_diff": float(f"{theta_diff_s:.2e}"),
            "k_s": k_s,
            "su_rank_2k": 2 * k_s,
            "nontrivial_copies_k2": k2_s,
            "k2_times_theta_s": _round_clean(k2_theta_s, 10),
            "cos_k2_theta_s_Re_sign": _round_clean(cos_k2_theta_s, 10),
            "abs_k2_theta_minus_pi": float(f"{err_to_pi_s:.4e}"),
            "err_over_sqrt_abs_theta": _round_clean(err_over_sqrt_th, 6),
        })
    scaling_mono_ok = int(
        all(scaling_rspecs[i + 1] < scaling_rspecs[i] for i in range(len(scaling_rspecs) - 1))
        and scaling_rspecs[-1] < 0.09
    )
    checks["dimension_uniform_radius_refutation_scaling_family"] = int(
        scaling_all_ok == 1 and scaling_mono_ok == 1
    )

    # Direct Gaussian-integer Pfaffian polynomial recurrence p(x) = sum_{k=0}^{48} p_k x^k
    # via 2 k p_k = sum_{j=1}^k (-1)^{j-1} Tr(Z^j) p_{k-j} (no principal square root of det!),
    # exact rational arctan brackets, two-sided R_N = Theta(N^{-2/9}) constants,
    # and odd-N = 2k+1 zero-color direct-sum perturbation check.
    def _gmul(x_p: tuple[int, int], y_p: tuple[int, int]) -> tuple[int, int]:
        ax, bx = x_p
        cx, dx = y_p
        return ax * cx - bx * dx, ax * dx + bx * cx

    a_pf_mat = -5 * k_node
    b_pf_mat = l0_node
    n_pf_dim = int(len(a_pf_mat))
    pf_edges = [
        (ri, ci, (int(a_pf_mat[ri, ci]), int(b_pf_mat[ri, ci])))
        for ri in range(n_pf_dim)
        for ci in range(n_pf_dim)
        if int(a_pf_mat[ri, ci]) != 0 or int(b_pf_mat[ri, ci]) != 0
    ]
    w_pf: list[list[tuple[int, int]]] = [
        [(1 if ri == ci else 0, 0) for ci in range(n_pf_dim)] for ri in range(n_pf_dim)
    ]
    tr_z_list: list[tuple[int, int]] = [(n_pf_dim, 0)]
    pf_coeffs: list[tuple[int, int]] = [(1, 0)]
    pf_tr_parity_ok = 1
    pf_div_ok = 1
    for k_pf in range(1, n_pf_dim + 1):
        u_pf: list[list[tuple[int, int]]] = [[(0, 0)] * n_pf_dim for _ in range(n_pf_dim)]
        for ri, ci, a_val in pf_edges:
            w_row = w_pf[ci]
            u_row = u_pf[ri]
            for h_idx, w_val in enumerate(w_row):
                if w_val != (0, 0):
                    rx, ry = _gmul(a_val, w_val)
                    ox, oy = u_row[h_idx]
                    u_row[h_idx] = (ox + rx, oy + ry)
        w_pf = u_pf
        tr_re = sum(w_pf[ii][ii][0] for ii in range(n_pf_dim))
        tr_im = sum(w_pf[ii][ii][1] for ii in range(n_pf_dim))
        tr_k = (tr_re, tr_im)
        if tr_k[1 - (k_pf % 2)] != 0:
            pf_tr_parity_ok = 0
        tr_z_list.append(tr_k)
        sum_re = 0
        sum_im = 0
        for l_idx in range(1, k_pf + 1):
            t_re, t_im = _gmul(tr_z_list[l_idx], pf_coeffs[k_pf - l_idx])
            if (l_idx % 2) == 1:
                sum_re += t_re
                sum_im += t_im
            else:
                sum_re -= t_re
                sum_im -= t_im
        if (sum_re % (2 * k_pf)) != 0 or (sum_im % (2 * k_pf)) != 0:
            pf_div_ok = 0
        pf_coeffs.append((sum_re // (2 * k_pf), sum_im // (2 * k_pf)))

    pf_deg48_exact_ok = int(all(c_p == (0, 0) for c_p in pf_coeffs[49:]))
    pf_low_odd_zero_ok = int(all(tr_z_list[j_o][1] == 0 for j_o in (1, 3, 5, 7)))
    pf_tr9_ok = int(tr_z_list[9] == (0, 33750000) and pf_coeffs[9] == (0, 1875000))
    c_lead_frac = Fraction(pf_coeffs[9][1] * (3 ** 9), 32 ** 9)
    c_lead_exact_ok = int(c_lead_frac == Fraction(4613203125, 4398046511104))

    pi_lo_frac = Fraction("3.141592653589793238462643383279")
    pi_hi_frac = Fraction("3.141592653589793238462643383280")
    pf_p64_re_neg_ok = 0
    pf_p64_im_pos_ok = 0
    pf_p64_arg = 0.0
    pf_atan_rows: list[dict] = []
    pf_atan_all_ok = 1
    for den_p, want_k_p in ((1, 0), (2, 933), (4, 26195), (10, 1712313)):
        u_ev = sum(pf_coeffs[j_c][0] * (3 ** j_c) * ((32 * den_p) ** (48 - j_c)) for j_c in range(49))
        v_ev = sum(pf_coeffs[j_c][1] * (3 ** j_c) * ((32 * den_p) ** (48 - j_c)) for j_c in range(49))
        if not (u_ev > 0 and v_ev != 0):
            pf_atan_all_ok = 0
        ang_ev = math.atan(v_ev / u_ev)
        if den_p == 1:
            a64, b64 = u_ev, v_ev
            for _ in range(6):
                a64, b64 = _gmul((a64, b64), (a64, b64))
            pf_p64_re_neg_ok = int(a64 < 0)
            pf_p64_im_pos_ok = int(b64 > 0)
            pf_p64_arg = math.atan2(1.0, a64 / b64) if b64 > 0 else 0.0
        else:
            k_ev = int(round(math.sqrt(math.pi / abs(ang_ev))))
            z_rat = abs(Fraction(v_ev, u_ev))
            lo_rat = z_rat - (z_rat ** 3) / 3
            hi_rat = lo_rat + (z_rat ** 5) / 5
            k2_lo = lo_rat * k_ev * k_ev
            k2_hi = hi_rat * k_ev * k_ev
            bracket_3_4_ok = int(z_rat < 1 and 3 < k2_lo and k2_hi < 4)
            tight_pi_ok = int(
                ((2 * k_ev - 1) ** 2) * hi_rat / 4 < pi_lo_frac
                and pi_hi_frac < ((2 * k_ev + 1) ** 2) * lo_rat / 4
            )
            if not (k_ev == want_k_p and bracket_3_4_ok == 1 and tight_pi_ok == 1):
                pf_atan_all_ok = 0
            pf_atan_rows.append({
                "s": _round_clean(1.0 / float(den_p), 6),
                "den": den_p,
                "k": k_ev,
                "angle_rad": float(f"{ang_ev:.10e}"),
                "k2_angle_lo_rat": _round_clean(float(k2_lo), 12),
                "k2_angle_hi_rat": _round_clean(float(k2_hi), 12),
                "cos_k2_angle": _round_clean(math.cos(float(k_ev * k_ev) * ang_ev), 12),
                "bracket_3_lt_k2_theta_lt_4_ok": bracket_3_4_ok,
                "tight_pi_rational_bracket_ok": tight_pi_ok,
            })

    rn_lower_const = (9.0 * math.pi / 32.0) ** (1.0 / 9.0)
    rn_upper_const = 0.899273 * ((4.0 * math.pi / float(c_lead_frac)) ** (1.0 / 9.0))
    rn_consts_ok = int(
        abs(rn_lower_const - 0.9863406539) < 1e-8
        and abs(rn_upper_const - 2.5530220505) < 1e-8
        and rn_lower_const < rn_upper_const
    )

    # Odd-N = 2k + 1 zero-color direct-sum perturbation check:
    # (i) Exact singular-value block decomposition of ad((sigma_3 (x) I_k) (+) 0_1) on su(2k+1) for k = 1, 2 (N = 3, 5):
    #     k^2 adjoint copies (2 k^2 nonzero sv = 2), k fundamental + k antifundamental pairs (4k sv = 1), 2 k^2 zero modes;
    # (ii) Direct Matsubara phase perturbation of embedding a 9-axis SU(2) field X into su(3) as diag(s X, 0):
    #      fundamental + antifundamental pair adds O(s^9) phase, so k(s) pairs add O(k s^9) = O(k^{-1}) -> 0!
    odd_n_decomp_rows: list[dict] = []
    odd_n_decomp_ok = 1
    for k_odd in (1, 2):
        n_odd = 2 * k_odd + 1
        f_odd = _su_n_structure_constants(n_odd)
        gens_odd: list[np.ndarray] = []
        inv_rt2_o = 1.0 / math.sqrt(2.0)
        for ri in range(n_odd):
            for ci in range(ri + 1, n_odd):
                mr = np.zeros((n_odd, n_odd), dtype=np.complex128)
                mr[ri, ci] = inv_rt2_o
                mr[ci, ri] = inv_rt2_o
                gens_odd.append(mr)
                mi = np.zeros((n_odd, n_odd), dtype=np.complex128)
                mi[ri, ci] = -1.0j * inv_rt2_o
                mi[ci, ri] = 1.0j * inv_rt2_o
                gens_odd.append(mi)
        for kd in range(1, n_odd):
            md = np.zeros((n_odd, n_odd), dtype=np.complex128)
            for ri in range(kd):
                md[ri, ri] = 1.0
            md[kd, kd] = -float(kd)
            md /= math.sqrt(float(kd * (kd + 1)))
            gens_odd.append(md)
        x_odd = np.zeros((n_odd, n_odd), dtype=np.complex128)
        x_odd[: 2 * k_odd, : 2 * k_odd] = np.kron(sz_su2, np.eye(k_odd, dtype=np.complex128))
        c_odd = np.array([float(np.real(np.trace(x_odd @ gm))) for gm in gens_odd], dtype=np.float64)
        sv_odd = np.linalg.svdvals(np.tensordot(c_odd, f_odd, axes=([0], [0])))
        n_adj_o = int(np.sum(np.abs(sv_odd - 2.0) < 1e-12))
        n_fund_o = int(np.sum(np.abs(sv_odd - 1.0) < 1e-12))
        n_zero_o = int(np.sum(sv_odd < 1e-12))
        if not (
            n_adj_o == 2 * k_odd * k_odd
            and n_fund_o == 4 * k_odd
            and n_zero_o == 2 * k_odd * k_odd
            and (n_adj_o + n_fund_o + n_zero_o) == (n_odd * n_odd - 1)
        ):
            odd_n_decomp_ok = 0
        odd_n_decomp_rows.append({
            "k": k_odd,
            "N_odd_2k_plus_1": n_odd,
            "adjoint_copies_k2": n_adj_o // 2,
            "fund_plus_antifund_modes_4k": n_fund_o,
            "zero_modes_2k2": n_zero_o,
        })

    # Direct SU(3) vs SU(2) 9-axis Matsubara phase check for diag(s X, 0) across s in {1/2, 1/4, 1/10}
    rng_odd = np.random.default_rng(20260299)
    x0_odd2 = rng_odd.standard_normal((9, 3)).astype(np.complex128) * 0.4
    x1_odd2 = (rng_odd.standard_normal((9, 3)) + 1.0j * rng_odd.standard_normal((9, 3))) * 0.4
    f3_odd = _su_n_structure_constants(3)
    gens2_odd: list[np.ndarray] = []
    gens3_odd: list[np.ndarray] = []
    for n_oo, g_tgt in ((2, gens2_odd), (3, gens3_odd)):
        inv_r = 1.0 / math.sqrt(2.0)
        for ri in range(n_oo):
            for ci in range(ri + 1, n_oo):
                mr = np.zeros((n_oo, n_oo), dtype=np.complex128)
                mr[ri, ci] = inv_r
                mr[ci, ri] = inv_r
                g_tgt.append(mr)
                mi = np.zeros((n_oo, n_oo), dtype=np.complex128)
                mi[ri, ci] = -1.0j * inv_r
                mi[ci, ri] = 1.0j * inv_r
                g_tgt.append(mi)
        for kd in range(1, n_oo):
            md = np.zeros((n_oo, n_oo), dtype=np.complex128)
            for ri in range(kd):
                md[ri, ri] = 1.0
            md[kd, kd] = -float(kd)
            md /= math.sqrt(float(kd * (kd + 1)))
            g_tgt.append(md)

    def _embed_2_to_3(c_2: np.ndarray) -> np.ndarray:
        out_3 = np.zeros((9, 8), dtype=np.complex128)
        for ax_o in range(9):
            m2_o = sum(c_2[ax_o, aa] * gens2_odd[aa] for aa in range(3))
            m3_o = np.zeros((3, 3), dtype=np.complex128)
            m3_o[:2, :2] = m2_o
            for bb in range(8):
                out_3[ax_o, bb] = np.trace(m3_o @ gens3_odd[bb])
        return out_3

    m0_o2, dl_o2 = _build_matsubara_dirac(
        {0: x0_odd2, 1: x1_odd2, -1: x1_odd2.conj()}, np.zeros(3, dtype=np.float64), f2, gammas, m_cut=1, temp_val=1.0
    )
    m0_o3, dl_o3 = _build_matsubara_dirac(
        {0: _embed_2_to_3(x0_odd2), 1: _embed_2_to_3(x1_odd2), -1: _embed_2_to_3(x1_odd2.conj())},
        np.zeros(8, dtype=np.float64),
        f3_odd,
        gammas,
        m_cut=1,
        temp_val=1.0,
    )
    eigs_o2 = np.linalg.eigvals(np.linalg.solve(m0_o2, dl_o2))
    eigs_o3 = np.linalg.eigvals(np.linalg.solve(m0_o3, dl_o3))
    odd_phase_rows: list[dict] = []
    odd_phase_ok = 1
    for s_o, k_ref_o in ((0.5, 933), (0.25, 26195), (0.1, 1712313)):
        th2_o = 0.5 * float(np.imag(np.sum(np.log(1.0 + s_o * eigs_o2))))
        th3_o = 0.5 * float(np.imag(np.sum(np.log(1.0 + s_o * eigs_o3))))
        diff_fa = abs(th3_o - th2_o)
        k_times_diff = float(k_ref_o) * diff_fa
        if not (diff_fa <= 1e-3 * (s_o ** 9) and k_times_diff < 1e-3):
            odd_phase_ok = 0
        odd_phase_rows.append({
            "s": s_o,
            "k_scale": k_ref_o,
            "theta_su2_adj": float(f"{th2_o:.6e}"),
            "abs_fund_antifund_phase_shift": float(f"{diff_fa:.4e}"),
            "abs_shift_over_s9": float(f"{diff_fa / (s_o ** 9):.4e}"),
            "k_times_fund_antifund_shift": float(f"{k_times_diff:.4e}"),
        })

    checks["pfaffian_direct_gaussian_integer_recurrence_rational_arctan_and_theta_n_minus_two_ninths"] = int(
        pf_tr_parity_ok == 1
        and pf_div_ok == 1
        and pf_deg48_exact_ok == 1
        and pf_low_odd_zero_ok == 1
        and pf_tr9_ok == 1
        and c_lead_exact_ok == 1
        and pf_p64_re_neg_ok == 1
        and pf_p64_im_pos_ok == 1
        and abs(pf_p64_arg - 1.6452768940) < 1e-8
        and abs(pf_p64_arg - arg_d32_rad) < 1e-12
        and pf_atan_all_ok == 1
        and rn_consts_ok == 1
        and odd_n_decomp_ok == 1
        and odd_phase_ok == 1
    )

    # Same-configuration 3-way oriented sign & 9th-trace check (Priority B):
    # Direct Pauli-commutator D (no structure constants) vs general _build_matsubara_dirac T
    # vs integer block Z = -5*K + i*L_0 on the exact 15/64 harmonic + 3/64 static background,
    # with NO complex-conjugate or abs masking!
    sx_p = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy_p = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sz_p = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    eye2_p = np.eye(2, dtype=np.complex128)
    pauli_p = (sx_p, sy_p, sz_p)
    color_reps_p = {
        "adj": [
            np.array(
                [[np.trace(b_p @ (a_p @ c_p - c_p @ a_p)) / 2.0 for c_p in pauli_p] for b_p in pauli_p],
                dtype=np.complex128,
            )
            for a_p in pauli_p
        ],
        "fund": list(pauli_p),
        "dual": [-a_p.T for a_p in pauli_p],
    }

    def _build_pauli_w_block(g_list: list[np.ndarray], rep_name: str, t_amp: int, h_amp: int) -> np.ndarray:
        c_mats = color_reps_p[rep_name]
        b_blk = sum(
            np.kron((g_list[2 * j_c] + 1.0j * g_list[2 * j_c + 1]) / 2.0, c_mats[j_c]) for j_c in range(3)
        )
        a_blk = sum(np.kron(g_list[6 + j_c], c_mats[j_c]) for j_c in range(3))
        return -1.0j * np.block([[h_amp * a_blk, t_amp * b_blk], [-t_amp * b_blk.conj().T, -h_amp * a_blk]])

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
        gammas,
        m_cut=1,
        temp_val=1.0 / math.pi,
    )
    idx_ori = np.r_[48:96, :48]
    t_ori = np.linalg.solve(m0_ori, dl_ori)[np.ix_(idx_ori, idx_ori)]
    w_oct_5_1 = _build_pauli_w_block(gammas, "adj", 5, 1)
    d_ori = w_oct_5_1 * (3.0 / 64.0)
    max_abs_t_minus_d = float(np.max(np.abs(t_ori - d_ori)))
    max_abs_t_plus_d = float(np.max(np.abs(t_ori + d_ori)))
    tr_z9_t = complex(np.trace(np.linalg.matrix_power(t_ori * (32.0 / 3.0), 9)))
    tr_z9_d = complex(np.trace(np.linalg.matrix_power(d_ori * (32.0 / 3.0), 9)))
    ang64_t_signed = float(np.angle(np.linalg.slogdet(np.eye(96, dtype=np.complex128) + t_ori)[0] ** 32))
    ang64_d_signed = float(np.angle(np.linalg.slogdet(np.eye(96, dtype=np.complex128) + d_ori)[0] ** 32))
    checks["same_config_three_way_oriented_sign_and_ninth_trace"] = int(
        max_abs_t_minus_d < 1e-13
        and abs(max_abs_t_plus_d - (15.0 / 32.0)) < 1e-13
        and abs(tr_z9_t.real) < 1e-5
        and abs(tr_z9_t.imag - 33750000.0) < 1e-5
        and abs(tr_z9_d.real) < 1e-5
        and abs(tr_z9_d.imag - 33750000.0) < 1e-5
        and tr_z_list[9] == (0, 33750000)
        and abs(ang64_t_signed - 1.6452768940192) < 1e-10
        and abs(ang64_d_signed - 1.6452768940192) < 1e-10
        and abs(ang64_t_signed - pf_p64_arg) < 1e-9
    )

    # Odd-N extra block norm bound (Sec. 5.1) + Sharpened W(20, 13) limsup N^{2/9} R_N <= 1.476478 < 1.477 (Sec. 5.2):
    # Exact Gaussian-integer traces & connected-component squaring (9 squarings -> ||W^512||_F^2).
    odd_extra_norm_frac = Fraction(3 * 3 + 3 * 15, 64)
    odd_extra_frac_ok = int(
        odd_extra_norm_frac == Fraction(27, 32)
        and odd_extra_norm_frac < Fraction(899273, 1000000)
    )
    g_jw_spin = [
        reduce(np.kron, [sz_p] * i_jw + [a_jw] + [eye2_p] * (3 - i_jw))
        for i_jw in range(4)
        for a_jw in (sx_p, sy_p)
    ] + [reduce(np.kron, [sz_p] * 4)]
    jw_cliff_ok = int(np.max(np.abs(reduce(np.matmul, g_jw_spin) - np.eye(16, dtype=np.complex128))) < 1e-14)
    for j_jw, gj_w in enumerate(g_jw_spin):
        for k_jw, gk_w in enumerate(g_jw_spin):
            if float(np.max(np.abs(gj_w @ gk_w + gk_w @ gj_w - (2.0 if j_jw == k_jw else 0.0) * np.eye(16)))) > 1e-14:
                jw_cliff_ok = 0

    def _gint_pair(w_mat: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
        re_r = np.rint(w_mat.real)
        im_r = np.rint(w_mat.imag)
        exact_i = int(
            float(np.max(np.abs(w_mat.real - re_r))) == 0.0
            and float(np.max(np.abs(w_mat.imag - im_r))) == 0.0
        )
        return re_r.astype(np.int64).astype(object), im_r.astype(np.int64).astype(object), exact_i

    def _gint_traces(w_mat: np.ndarray, depth: int = 11) -> tuple[list[tuple[int, int]], int]:
        re_a, im_a, ex_ok = _gint_pair(w_mat)
        edges_g = [(int(ii), int(jj), (int(re_a[ii, jj]), int(im_a[ii, jj]))) for ii, jj in zip(*np.nonzero(w_mat))]
        n_w = len(w_mat)
        c_re = np.array([[1 if ri == ci else 0 for ci in range(n_w)] for ri in range(n_w)], dtype=object)
        c_im = np.array([[0 for _ in range(n_w)] for _ in range(n_w)], dtype=object)
        out_tr: list[tuple[int, int]] = []
        for _ in range(depth):
            d_re = np.array([[0 for _ in range(n_w)] for _ in range(n_w)], dtype=object)
            d_im = np.array([[0 for _ in range(n_w)] for _ in range(n_w)], dtype=object)
            for ii, jj, (xv, yv) in edges_g:
                d_re[ii] += xv * c_re[jj] - yv * c_im[jj]
                d_im[ii] += yv * c_re[jj] + xv * c_im[jj]
            c_re, c_im = d_re, d_im
            out_tr.append((int(c_re.trace()), int(c_im.trace())))
        return out_tr, ex_ok

    def _gint_power_bound(w_mat: np.ndarray, l_sq: int = 9) -> tuple[int, int, list[int], int]:
        n_w = len(w_mat)
        adj_g = (w_mat != 0) | (w_mat.T != 0)
        total_sq = 0
        comp_dims: list[int] = []
        unseen = set(range(n_w))
        ex_all = 1
        while unseen:
            start_v = min(unseen)
            unseen.remove(start_v)
            idx_c = [start_v]
            for j_v in idx_c:
                for x_v in np.flatnonzero(adj_g[j_v]):
                    xi = int(x_v)
                    if xi in unseen:
                        idx_c.append(xi)
                        unseen.remove(xi)
            comp_dims.append(len(idx_c))
            ra, ia, ex_c = _gint_pair(w_mat[np.ix_(idx_c, idx_c)])
            if ex_c != 1:
                ex_all = 0
            pair_c = (ra, ia)
            for _ in range(l_sq):
                pair_c = _cmul_obj(pair_c, pair_c)
            total_sq += int((pair_c[0] * pair_c[0]).sum()) + int((pair_c[1] * pair_c[1]).sum())
        return total_sq, 1 << (l_sq + 1), sorted(comp_dims), ex_all

    orig_5_1_extra_rows: list[dict] = []
    orig_5_1_extra_ok = 1
    for rep_k in ("fund", "dual"):
        w_51 = _build_pauli_w_block(g_jw_spin, rep_k, 5, 1)
        tr_51, ex_t51 = _gint_traces(w_51, 11)
        f2_51, pow_51, dims_51, ex_p51 = _gint_power_bound(w_51, 9)
        odd_zero_51 = int(all(tr_51[j_o - 1] == (0, 0) for j_o in (1, 3, 5, 7, 9, 11)))
        bound_lt_11 = int(pow_51 == 1024 and f2_51 < (11 ** 1024))
        if not (ex_t51 == 1 and ex_p51 == 1 and odd_zero_51 == 1 and bound_lt_11 == 1):
            orig_5_1_extra_ok = 0
        orig_5_1_extra_rows.append({
            "rep": rep_k,
            "dim": int(len(w_51)),
            "component_dims": dims_51,
            "odd_traces_1_to_11_all_zero": odd_zero_51,
            "frob_sq_W512_lt_11_pow_1024": bound_lt_11,
            "r_spec_ub_at_scale_3_over_64": _round_clean(33.0 / 64.0, 8),
        })

    c_prime_20_13 = 61440 * (20 ** 6) * (13 ** 3)
    w20_13_rows: list[dict] = []
    w20_13_all_ok = 1
    tr9_adj_20_13: tuple[int, int] = (0, 0)
    for rep_k in ("adj", "fund", "dual"):
        w_20 = _build_pauli_w_block(g_jw_spin, rep_k, 20, 13)
        tr_20, ex_t20 = _gint_traces(w_20, 11)
        f2_20, pow_20, dims_20, ex_p20 = _gint_power_bound(w_20, 9)
        low_odd_20 = int(all(tr_20[j_o - 1] == (0, 0) for j_o in (1, 3, 5, 7)))
        if rep_k == "adj":
            tr9_adj_20_13 = tr_20[8]
            tr9_20_ok = int(tr_20[8] == (0, 18 * c_prime_20_13) and tr_20[8][1] == 155501199360000000)
            tr11_20_ok = 1
        else:
            tr9_20_ok = int(tr_20[8] == (0, 0))
            tr11_20_ok = int(tr_20[10] == (0, 0))
        bound_lt_71 = int(pow_20 == 1024 and f2_20 < (71 ** 1024))
        if not (ex_t20 == 1 and ex_p20 == 1 and low_odd_20 == 1 and tr9_20_ok == 1 and tr11_20_ok == 1 and bound_lt_71 == 1):
            w20_13_all_ok = 0
        w20_13_rows.append({
            "rep": rep_k,
            "dim": int(len(w_20)),
            "component_dims": dims_20,
            "odd_traces_1_3_5_7_zero": low_odd_20,
            "tr_W9_exact": list(tr_20[8]),
            "tr_W11_exact": list(tr_20[10]),
            "frob_sq_W512_lt_71_pow_1024": bound_lt_71,
        })

    int_ineq_1477_ok = int((71 ** 9) * 44 * (1000 ** 9) < 7 * (1477 ** 9) * c_prime_20_13)
    limsup_const_w20_13 = 71.0 * ((2.0 * math.pi / float(c_prime_20_13)) ** (1.0 / 9.0))
    checks["odd_n_extra_block_norm_and_sharpened_w20_13_limsup_1p477"] = int(
        odd_extra_frac_ok == 1
        and jw_cliff_ok == 1
        and orig_5_1_extra_ok == 1
        and w20_13_all_ok == 1
        and c_prime_20_13 == 8638955520000000
        and tr9_adj_20_13 == (0, 155501199360000000)
        and int_ineq_1477_ok == 1
        and abs(limsup_const_w20_13 - 1.4764783577) < 1e-8
        and limsup_const_w20_13 < 1.477
    )

    return checks, {
        "seed_search_transparency": {
            "seeds_scanned_range": [0, seeds_scanned_n - 1],
            "seeds_scanned_count": seeds_scanned_n,
            "angles_scanned_deg": list(angles_scanned),
            "total_seed_angle_pairs_tested": seeds_scanned_n * len(angles_scanned),
            "selection_rule": "cos(0) > 0.999999 and cos(phi) < -0.999999 and T_op(phi) < T_op(0) and T_S9(phi) < T_S9(0)",
            "matching_pairs_count": len(discovered_pairs),
            "matching_pairs_sample": discovered_pairs[:12],
        },
        "witnesses": witness_records,
        "deterministic_integer_d6_mcut1_witness": {
            "dim_P": 24,
            "minimal_polynomial_P_Pm1_Pm2_Pm4_is_zero": minpoly_zero,
            "trace_moments_k0_to_k3": mom_p,
            "eigenvalue_multiplicities": {"0": 9, "1": 8, "2": 6, "4": 1},
            "exact_Pf1_over_Pf0": pf_ratio_exact,
            "float_det_rel_err": float(f"{det_rel_err:.2e}"),
        },
        "node_schur_complement_and_su10_branch_counterexample": {
            "d_ax": 6,
            "t_node": 0.25,
            "int64_identities_all_exact": node_int64_all_ok,
            "eps_test": eps_node,
            "abs_sin_theta_over_eps": _round_clean(sin_over_eps_node, 8),
            "refutes_nodal_O_eps3": int(abs(sin_over_eps_node - 2.0) < 1e-4),
            "oscillatory_transverse_B_perturbation": {
                "P6_B_P6_is_zero": p6_b_p6_zero,
                "P6_B_R36_B_P6_is_zero": p6_b_r36_b_p6_zero,
                "P6_B_R36_B_R36_B_P6_eq_minus_8_36sq_6_P6": p6_b_cubic_exact,
                "static_P6_L0_R36_L0_P6_eq_4_36_6_P6": schur_quad_ok,
                "eps_scan_osc_vs_static": osc_rows,
            },
            "su10_25copy_eps_0p1": {
                "r_spec_1copy": _round_clean(r_spec_br, 10),
                "op_norm_1copy": _round_clean(op_norm_br, 10),
                "theta_1copy_unwrapped": _round_clean(theta_1copy, 10),
                "Theta_25copy_unwrapped": _round_clean(theta_25copy, 8),
                "abs_Arg_p_25copy": _round_clean(abs_arg_p_25, 8),
                "half_abs_Arg_det_25copy": _round_clean(half_abs_arg_det_25, 8),
                "exceeds_pi": int(theta_25copy > math.pi),
            },
            "su16_exact_integer_rhp_exit_below_rspec_0p9": {
                "scaling_factor": "15/16",
                "num_connected_components": int(n_cc_rhp),
                "component_sizes": cc_sizes,
                "fl_exact_divisibility_ok": fl_div_all_ok,
                "exact_int_5_pow_2048_times_F2_lt_48_pow_2048": rspec_lt_0p9_exact_int,
                "exact_int_z2048_lt_0p899273": rspec_lt_0p899273_exact_int,
                "q_1024": _round_clean(ratio_z1024_bound, 12),
                "r_ub_1024": _round_clean(rspec_ub_from_z1024, 12),
                "q_2048": _round_clean(ratio_z2048_bound, 12),
                "r_ub_2048": _round_clean(rspec_ub_from_z2048, 12),
                "ratio_5_over_48_pow_2048_times_F2": _round_clean(ratio_z1024_bound, 12),
                "r_spec_rigorous_ub_from_Z1024": _round_clean(rspec_ub_from_z1024, 12),
                "ratio_5_over_48_pow_4096_times_F2": _round_clean(ratio_z2048_bound, 12),
                "r_spec_rigorous_ub_from_Z2048": _round_clean(rspec_ub_from_z2048, 12),
                "r_spec_float_cross_check": _round_clean(rspec_rhp_float, 12),
                "re_D32_exact_int_lt_0": d32_re_neg_ok,
                "im_D32_exact_int_gt_0": d32_im_pos_ok,
                "D32_re_bit_length": int(d32_re.bit_length()),
                "D32_im_bit_length": int(d32_im.bit_length()),
                "arg_D32_rad": _round_clean(arg_d32_rad, 9),
                "arg_D32_exceeds_pi_over_2": int(arg_d32_rad > 0.5 * math.pi),
            },
            "dimension_uniform_radius_refutation_scaling_family": {
                "base_r_spec_s1": _round_clean(rspec_rhp_float, 12),
                "su2k_adjoint_copy_verification": su2k_copy_rows,
                "scaling_rows": scaling_rows,
            },
            "pfaffian_direct_gaussian_integer_recurrence_and_theta_n_minus_two_ninths": {
                "pf_poly_degree": 48,
                "pf_deg49_to_96_all_zero": pf_deg48_exact_ok,
                "tr_Z9_exact": list(tr_z_list[9]),
                "tr_Z11_exact": list(tr_z_list[11]),
                "p9_exact": list(pf_coeffs[9]),
                "c_lead_exact_fraction": f"{c_lead_frac.numerator}/{c_lead_frac.denominator}",
                "c_lead_float": _round_clean(float(c_lead_frac), 12),
                "s1_p64_re_lt_0": pf_p64_re_neg_ok,
                "s1_p64_im_gt_0": pf_p64_im_pos_ok,
                "s1_p64_arg_rad": _round_clean(pf_p64_arg, 10),
                "s1_p64_vs_faddeev_leverrier_err": float(f"{abs(pf_p64_arg - arg_d32_rad):.2e}"),
                "rational_arctan_bracket_rows": pf_atan_rows,
                "theta_N_minus_2_9_lower_const": _round_clean(rn_lower_const, 10),
                "theta_N_minus_2_9_upper_const": _round_clean(rn_upper_const, 10),
                "odd_N_2k_plus_1_adjoint_decomp_rows": odd_n_decomp_rows,
                "odd_N_fund_antifund_phase_rows": odd_phase_rows,
            },
            "same_config_three_way_oriented_sign_check": {
                "max_abs_T_minus_D_direct_pauli": float(f"{max_abs_t_minus_d:.2e}"),
                "max_abs_T_plus_D_opposite_sign": _round_clean(max_abs_t_plus_d, 6),
                "signed_im_tr_Z9_general_T": _round_clean(tr_z9_t.imag, 4),
                "signed_im_tr_Z9_direct_D": _round_clean(tr_z9_d.imag, 4),
                "signed_im_tr_Z9_integer_block": int(tr_z_list[9][1]),
                "signed_64copy_angle_general_T_rad": _round_clean(ang64_t_signed, 10),
                "signed_64copy_angle_direct_D_rad": _round_clean(ang64_d_signed, 10),
                "signed_64copy_angle_integer_block_rad": _round_clean(pf_p64_arg, 10),
            },
            "odd_n_extra_block_and_sharpened_w20_13_limsup": {
                "odd_n_triangle_norm_exact_fraction": f"{odd_extra_norm_frac.numerator}/{odd_extra_norm_frac.denominator}",
                "odd_n_triangle_norm_float": _round_clean(float(odd_extra_norm_frac), 8),
                "orig_5_1_fund_dual_rows": orig_5_1_extra_rows,
                "w20_13_c_prime_exact": int(c_prime_20_13),
                "w20_13_tr_adj_9_exact": list(tr9_adj_20_13),
                "w20_13_rep_rows": w20_13_rows,
                "exact_int_71pow9_44_1000pow9_lt_7_1477pow9_cprime": int_ineq_1477_ok,
                "sharpened_limsup_const_float": _round_clean(limsup_const_w20_13, 10),
            },
        },
    }


def verify_leeyang_nonnormal_envelope(
    gammas: list[np.ndarray], f2: np.ndarray, f4: np.ndarray
) -> tuple[dict[str, int], dict[str, int], dict]:
    """Verify parity lattice, Matsubara non-normality growth, Lee-Yang L^9, and r=0.9 counterexample."""
    checks: dict[str, int] = {}
    alg_checks: dict[str, int] = {}

    # 1. Exact parity lattice Im Tr(T^k) == 0 for k = 1..8 AND ALL even k = 10, 12, 14
    #    (via position-space anti-reality T^* = -T), with nonzero odd k = 9, 11 on static SU(4)!
    rng_pl = np.random.default_rng(20260220)
    hol4 = rng_pl.standard_normal(15) * 1.1
    md4_stat = {0: rng_pl.standard_normal((9, 15))}
    m0_4, dl_4 = _build_matsubara_dirac(md4_stat, hol4, f4, gammas, m_cut=1, temp_val=1.0)
    t4_raw = np.linalg.solve(m0_4, dl_4)
    t4_op = t4_raw * (0.85 / float(np.max(np.abs(np.linalg.eigvals(t4_raw)))))
    im_1_to_8 = 0.0
    im_even_10_14 = 0.0
    tk_pow = np.eye(t4_op.shape[0], dtype=np.complex128)
    im_9 = 0.0
    for k_pow in range(1, 15):
        tk_pow = tk_pow @ t4_op
        val_im = abs(float(np.imag(np.trace(tk_pow))))
        if k_pow <= 8:
            im_1_to_8 = max(im_1_to_8, val_im)
        elif k_pow == 9:
            im_9 = val_im
        elif k_pow % 2 == 0:
            im_even_10_14 = max(im_even_10_14, val_im)
    checks["parity_lattice_im_tr_Tk_zero_1_to_8_and_even_nonzero_9"] = int(
        im_1_to_8 < 1e-11
        and im_even_10_14 < 1e-11
        and im_9 > 1e-8
        and im_9 > 1e4 * max(im_1_to_8, im_even_10_14, 1e-16)
    )

    # 2. Monotone growth of Matsubara non-normality ratio ||T||_op / r_spec(T) across m_cut
    rng_nn = np.random.default_rng(20260201)
    hol_nn = rng_nn.standard_normal(3) * 0.4
    base_modes: dict[int, np.ndarray] = {0: rng_nn.standard_normal((9, 3)) * 0.2}
    for km in range(1, 12):
        cm = (rng_nn.standard_normal((9, 3)) + 1.0j * rng_nn.standard_normal((9, 3))) / math.sqrt(float(km))
        base_modes[km] = cm
        base_modes[-km] = cm.conj()

    nonnorm_rows: list[dict] = []
    ratios: list[float] = []
    for mc in (1, 2, 3, 4, 6):
        md_mc = {k: v for k, v in base_modes.items() if abs(k) <= 2 * mc - 1}
        m0_mc, dl_mc = _build_matsubara_dirac(md_mc, hol_nn, f2, gammas, m_cut=mc, temp_val=1.0)
        t_mc = np.linalg.solve(m0_mc, dl_mc)
        op_mc = float(np.linalg.svdvals(t_mc)[0])
        r_mc = float(np.max(np.abs(np.linalg.eigvals(t_mc))))
        ratio_mc = op_mc / r_mc
        ratios.append(ratio_mc)
        nonnorm_rows.append({
            "m_cut": mc,
            "dim": int(m0_mc.shape[0]),
            "T_op": _round_clean(op_mc, 6),
            "r_spec": _round_clean(r_mc, 6),
            "nonnormality_ratio": _round_clean(ratio_mc, 6),
        })
    monotone_ok = int(all(ratios[i + 1] > ratios[i] for i in range(len(ratios) - 1)) and ratios[-1] > 1.50)
    checks["matsubara_nonnormality_monotone_growth"] = monotone_ok

    # 3. Direct comparison in overlap window (||T||_op < 1) AND certified non-normal window
    #    (||T||_op > 1 > r_spec(T)) on m_cut = 4 (dim = 384)
    md_win = {k: v for k, v in base_modes.items() if abs(k) <= 7}
    m0_w, dl_w = _build_matsubara_dirac(md_win, hol_nn, f2, gammas, m_cut=4, temp_val=1.0)
    t_w_raw = np.linalg.solve(m0_w, dl_w)
    sv_w_raw = np.linalg.svdvals(t_w_raw)
    eigs_w_raw = np.linalg.eigvals(t_w_raw)
    r_w_raw = float(np.max(np.abs(eigs_w_raw)))
    op_w_raw = float(sv_w_raw[0])
    lp0_w = _pfaffian_phase_log(m0_w)

    # Confirm exact parity lattice Im Tr(T^k) = 0 for k = 1..8 AND even k = 10, 12, 14
    # (justifying the tightened odd-only 1/(1 - r^2) Lee-Yang denominator!) plus nonzero k = 9, 11
    dyn_im_1_8 = 0.0
    dyn_im_even_10_14 = 0.0
    dyn_im_9 = 0.0
    dyn_im_11 = 0.0
    t_dyn_scaled = (0.8 / r_w_raw) * t_w_raw
    tk_d = np.eye(t_w_raw.shape[0], dtype=np.complex128)
    for k_pow in range(1, 15):
        tk_d = tk_d @ t_dyn_scaled
        val_d = abs(float(np.imag(np.trace(tk_d))))
        if k_pow <= 8:
            dyn_im_1_8 = max(dyn_im_1_8, val_d)
        elif k_pow == 9:
            dyn_im_9 = val_d
        elif k_pow == 11:
            dyn_im_11 = val_d
        elif k_pow % 2 == 0:
            dyn_im_even_10_14 = max(dyn_im_even_10_14, val_d)
    dyn_parity_ok = int(dyn_im_1_8 < 1e-12 and dyn_im_even_10_14 < 1e-12 and dyn_im_9 > 1e-6 and dyn_im_11 > 1e-6)

    overlap_rows: list[dict] = []
    window_rows: list[dict] = []
    max_pf_eig_err = 0.0
    strict_dom_ok = 1
    window_cert_ok = 1
    artanh_strict_ok = 1

    def _artanh_tail_scalar(xv: float) -> float:
        """Exact odd-lattice artanh tail: 0.5 * (artanh(x) - x - x^3/3 - x^5/5 - x^7/7)."""
        if xv == 0.0:
            return 0.0
        if xv < 0.35:
            x2 = xv * xv
            xp = xv ** 9
            sub_s = 0.0
            for p_idx in range(4, 42):
                sub_s += xp / float(2 * p_idx + 1)
                xp *= x2
            return 0.5 * sub_s
        at_v = 0.5 * math.log((1.0 + xv) / (1.0 - xv))
        poly7 = xv + (xv ** 3) / 3.0 + (xv ** 5) / 5.0 + (xv ** 7) / 7.0
        return 0.5 * (at_v - poly7)

    def _artanh_tail_envelope(eigs_arr: np.ndarray) -> float:
        """Exact eigenvalue-sum odd-lattice artanh envelope B_eig(T):
        0.5 * sum_j (artanh(|lam_j|) - sum_{m=0}^3 |lam_j|^{2m+1}/(2m+1))."""
        mags = np.abs(eigs_arr)
        return sum(_artanh_tail_scalar(float(x_val)) for x_val in mags)

    def _artanh_L9_envelope(l9_val: float, r_val: float) -> float:
        """Exact spectral-L9 artanh envelope B_{L9}(r):
        (L_9 / (2 r^9)) * (artanh(r) - sum_{m=0}^3 r^{2m+1}/(2m+1))."""
        if r_val <= 0.0 or l9_val <= 0.0:
            return 0.0
        if r_val < 0.35:
            r2 = r_val * r_val
            rp = 1.0
            sub_s = 0.0
            for p_idx in range(4, 42):
                sub_s += rp / float(2 * p_idx + 1)
                rp *= r2
            return 0.5 * l9_val * sub_s
        return (l9_val / (r_val ** 9)) * _artanh_tail_scalar(r_val)

    # Cross-check small-x series vs closed-form artanh at x = 0.35
    x_chk = 0.35
    at_chk = 0.5 * math.log((1.0 + x_chk) / (1.0 - x_chk)) - (
        x_chk + (x_chk ** 3) / 3.0 + (x_chk ** 5) / 5.0 + (x_chk ** 7) / 7.0
    )
    ser_chk = sum((x_chk ** (2 * p_i + 1)) / float(2 * p_i + 1) for p_i in range(4, 42))
    artanh_match_err = abs(at_chk - ser_chk) / max(abs(at_chk), 1e-18)

    for r_tgt in (0.30, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95, 0.97, 0.98, 0.985, 0.99):
        scale_f = r_tgt / r_w_raw
        op_s = scale_f * op_w_raw
        sv_s = scale_f * sv_w_raw
        eigs_s = scale_f * eigs_w_raw
        l9_sum = float(np.sum(np.abs(eigs_s) ** 9))
        s9_sum = float(np.sum(sv_s ** 9))
        ly_ub = l9_sum / (18.0 * (1.0 - r_tgt))
        ly_ub_odd = l9_sum / (18.0 * (1.0 - r_tgt * r_tgt))
        artanh_eig_ub = _artanh_tail_envelope(eigs_s)
        artanh_l9_ub = _artanh_L9_envelope(l9_sum, r_tgt)

        # Exact Parlett-Reid Pfaffian phase vs eigenvalue spectral formula 0.5 Im sum ln(1 + lam_j)
        lp_s = _pfaffian_phase_log(m0_w + scale_f * dl_w)
        ang_raw = float(np.imag(lp_s - lp0_w))
        theta_pf = abs(math.atan2(math.sin(ang_raw), math.cos(ang_raw)))
        theta_eig = abs(float(np.imag(0.5 * np.sum(np.log(1.0 + eigs_s)))))
        err_pe = abs(theta_pf - theta_eig)
        max_pf_eig_err = max(max_pf_eig_err, err_pe)
        if not (theta_pf <= artanh_eig_ub + 1e-15 and artanh_eig_ub <= artanh_l9_ub + 1e-15 and artanh_l9_ub < ly_ub_odd < ly_ub):
            artanh_strict_ok = 0

        if op_s < 1.0:
            sch_ub = s9_sum / (18.0 * (1.0 - op_s))
            improv = sch_ub / ly_ub
            if not (ly_ub < sch_ub and l9_sum < s9_sum):
                strict_dom_ok = 0
            overlap_rows.append({
                "r_spec": r_tgt,
                "z_LY_min": _round_clean(1.0 / r_tgt, 6),
                "T_op": _round_clean(op_s, 6),
                "L9_sum": float(f"{l9_sum:.5e}"),
                "theta_Pf_exact": float(f"{theta_pf:.4e}"),
                "B_eig_artanh_UB": float(f"{artanh_eig_ub:.5e}"),
                "B_L9_artanh_UB": float(f"{artanh_l9_ub:.5e}"),
                "artanh_log_UB": float(f"{artanh_eig_ub:.4e}"),
                "LY_L9_odd_UB": float(f"{ly_ub_odd:.4e}"),
                "LY_L9_UB": float(f"{ly_ub:.4e}"),
                "Schatten_S9_UB": float(f"{sch_ub:.4e}"),
                "LY_improvement_factor": _round_clean(improv, 2),
                "B_eig_over_odd_tightening": _round_clean(ly_ub_odd / artanh_eig_ub, 4),
                "B_L9_over_odd_tightening": _round_clean(ly_ub_odd / artanh_l9_ub, 4),
            })
        else:
            if not (op_s > 1.0 and r_tgt < 1.0 and theta_pf <= artanh_eig_ub <= artanh_l9_ub < ly_ub_odd < ly_ub):
                window_cert_ok = 0
            window_rows.append({
                "r_spec": r_tgt,
                "z_LY_min": _round_clean(1.0 / r_tgt, 6),
                "T_op": _round_clean(op_s, 6),
                "L9_sum": float(f"{l9_sum:.5e}"),
                "schatten_S9_diverged": int(op_s >= 1.0),
                "theta_Pf_exact": float(f"{theta_pf:.4e}"),
                "B_eig_artanh_UB": float(f"{artanh_eig_ub:.5e}"),
                "B_L9_artanh_UB": float(f"{artanh_l9_ub:.5e}"),
                "artanh_log_UB": float(f"{artanh_eig_ub:.4e}"),
                "LY_L9_odd_UB": float(f"{ly_ub_odd:.4e}"),
                "LY_L9_UB": float(f"{ly_ub:.4e}"),
                "artanh_over_odd_tightening": _round_clean(ly_ub_odd / artanh_eig_ub, 4),
                "artanh_over_lin_tightening": _round_clean(ly_ub / artanh_eig_ub, 4),
                "B_L9_over_odd_tightening": _round_clean(ly_ub_odd / artanh_l9_ub, 4),
                "B_L9_over_lin_tightening": _round_clean(ly_ub / artanh_l9_ub, 4),
                "certifies_positive_cos_artanh_lt_pi_over_2": int(artanh_eig_ub < 0.5 * math.pi),
                "certifies_positive_cos_B_L9_lt_pi_over_2": int(artanh_l9_ub < 0.5 * math.pi),
                "certifies_positive_cos_odd_lt_pi_over_2": int(ly_ub_odd < 0.5 * math.pi),
                "non_vacuous_lt_pi": int(artanh_eig_ub < math.pi),
                "pf_vs_eig_err": float(f"{err_pe:.2e}"),
            })

    # Exact < pi/2 sign-free certification boundaries via brentq
    eigs_unit_r = eigs_w_raw / r_w_raw
    l9_unit_r = float(np.sum(np.abs(eigs_unit_r) ** 9))
    r_cert_lin = float(
        optimize.brentq(
            lambda rv: (l9_unit_r * (rv ** 9)) / (18.0 * (1.0 - rv)) - 0.5 * math.pi,
            0.50,
            0.999999,
            xtol=1e-12,
        )
    )
    r_cert_odd = float(
        optimize.brentq(
            lambda rv: (l9_unit_r * (rv ** 9)) / (18.0 * (1.0 - rv * rv)) - 0.5 * math.pi,
            0.50,
            0.999999,
            xtol=1e-12,
        )
    )
    r_cert_artanh_l9 = float(
        optimize.brentq(
            lambda rv: _artanh_L9_envelope(l9_unit_r * (rv ** 9), rv) - 0.5 * math.pi,
            0.50,
            0.9999999,
            xtol=1e-12,
        )
    )
    r_cert_artanh_eig = float(
        optimize.brentq(
            lambda rv: _artanh_tail_envelope(rv * eigs_unit_r) - 0.5 * math.pi,
            0.50,
            0.9999999,
            xtol=1e-12,
        )
    )
    r98_row = [r for r in window_rows if abs(float(r["r_spec"]) - 0.98) < 1e-12][0]

    # Spectrum-dependent r = 0.9 Lee-Yang counterexample: 64 eigenvalues of magnitude r = 0.9
    r_ce = 0.9
    eigs_ce = np.full(64, r_ce, dtype=np.complex128)
    b_eig_ce = _artanh_tail_envelope(eigs_ce)
    h9_ce = math.atanh(r_ce) - r_ce - (r_ce ** 3) / 3.0 - (r_ce ** 5) / 5.0 - (r_ce ** 7) / 7.0
    b_eig_ce_closed = 32.0 * h9_ce
    alg_checks["r0p9_spectrum_dependent_leeyang_counterexample_B_eig_gt_pi_over_2"] = int(
        abs(b_eig_ce - b_eig_ce_closed) < 1e-13 and b_eig_ce > 0.5 * math.pi and abs(b_eig_ce - 4.569388) < 1e-5
    )

    n_sign_free_odd = sum(int(r["certifies_positive_cos_odd_lt_pi_over_2"]) for r in window_rows)
    n_sign_free_b_l9 = sum(int(r["certifies_positive_cos_B_L9_lt_pi_over_2"]) for r in window_rows)
    n_sign_free_artanh = sum(int(r["certifies_positive_cos_artanh_lt_pi_over_2"]) for r in window_rows)
    checks["leeyang_L9_strictly_dominates_schatten_S9"] = int(strict_dom_ok == 1 and len(overlap_rows) == 3)
    checks["leeyang_L9_certifies_nonnormal_window_Top_gt_1_gt_rspec"] = int(
        dyn_parity_ok == 1
        and window_cert_ok == 1
        and len(window_rows) == 9
        and n_sign_free_odd >= 4
        and n_sign_free_artanh >= n_sign_free_b_l9 >= n_sign_free_odd
    )
    checks["artanh_hypergeometric_log_envelope_strict_improvement"] = int(
        artanh_strict_ok == 1
        and artanh_match_err < 1e-11
        and r_cert_lin < r_cert_odd < r_cert_artanh_l9 < r_cert_artanh_eig < 1.0
        and r98_row["certifies_positive_cos_artanh_lt_pi_over_2"] == 1
        and r98_row["certifies_positive_cos_B_L9_lt_pi_over_2"] == 0
        and r98_row["artanh_over_odd_tightening"] > 3.0
        and r98_row["artanh_over_lin_tightening"] > 6.0
    )
    checks["exact_parlett_reid_matches_leeyang_spectral_formula"] = int(max_pf_eig_err < 1e-12)

    return checks, alg_checks, {
        "static_su4_im_tr_T1_to_8_max": float(f"{im_1_to_8:.2e}"),
        "static_su4_im_tr_even_10_14_max": float(f"{im_even_10_14:.2e}"),
        "static_su4_im_tr_T9": float(f"{im_9:.4e}"),
        "dynamic_su2_im_tr_T1_to_8_max": float(f"{dyn_im_1_8:.2e}"),
        "dynamic_su2_im_tr_even_10_14_max": float(f"{dyn_im_even_10_14:.2e}"),
        "dynamic_su2_im_tr_T9": float(f"{dyn_im_9:.4e}"),
        "dynamic_su2_im_tr_T11": float(f"{dyn_im_11:.4e}"),
        "nonnormality_vs_m_cut": nonnorm_rows,
        "overlap_comparison_Top_lt_1": overlap_rows,
        "certified_window_Top_gt_1_gt_rspec": window_rows,
        "artanh_series_vs_closed_form_err": float(f"{artanh_match_err:.2e}"),
        "envelope_chain_definitions": {
            "B_eig": "0.5 * sum_j (artanh(|lam_j|) - sum_{m=0}^3 |lam_j|^{2m+1}/(2m+1))",
            "B_L9": "(L_9 / (2 r^9)) * (artanh(r) - sum_{m=0}^3 r^{2m+1}/(2m+1))",
            "strict_chain": "|theta_Pf(T)| <= B_eig(T) <= B_L9(r) < L_9/(18(1-r^2)) < L_9/(18(1-r))",
        },
        "sign_free_pi_over_2_boundaries": {
            "r_cert_LY_linear_18_1_minus_r": _round_clean(r_cert_lin, 6),
            "r_cert_LY_odd_18_1_minus_r2": _round_clean(r_cert_odd, 6),
            "r_cert_artanh_B_L9": _round_clean(r_cert_artanh_l9, 6),
            "r_cert_artanh_B_eig": _round_clean(r_cert_artanh_eig, 6),
            "r_cert_artanh_log_envelope": _round_clean(r_cert_artanh_eig, 6),
            "r098_B_eig_vs_odd_tightening": r98_row["artanh_over_odd_tightening"],
            "r098_B_eig_vs_lin_tightening": r98_row["artanh_over_lin_tightening"],
            "r098_B_L9_vs_odd_tightening": r98_row["B_L9_over_odd_tightening"],
            "r098_B_L9_vs_lin_tightening": r98_row["B_L9_over_lin_tightening"],
            "r098_artanh_vs_odd_tightening": r98_row["artanh_over_odd_tightening"],
            "r098_artanh_vs_lin_tightening": r98_row["artanh_over_lin_tightening"],
            "sign_free_points_odd_in_window": n_sign_free_odd,
            "sign_free_points_B_L9_in_window": n_sign_free_b_l9,
            "sign_free_points_artanh_in_window": n_sign_free_artanh,
        },
        "spectrum_dependent_r0p9_counterexample": {
            "r_spec": r_ce,
            "n_eigs_at_r": 64,
            "h9_at_0p9": _round_clean(h9_ce, 8),
            "B_eig_at_0p9": _round_clean(b_eig_ce, 6),
            "pi_over_2": _round_clean(0.5 * math.pi, 6),
            "exceeds_pi_over_2": int(b_eig_ce > 0.5 * math.pi),
        },
        "max_pf_vs_eig_err": float(f"{max_pf_eig_err:.2e}"),
    }


def main() -> None:
    gammas = _spin9_gammas()
    f2 = _su_n_structure_constants(2)
    f4 = _su_n_structure_constants(4)

    c1, d1 = verify_dimensional_hierarchy(gammas, f2)
    c2, d2 = verify_d6_mcut1_spectral_blind_witness(gammas, f2)
    c3_ind, c3_alg, d3 = verify_leeyang_nonnormal_envelope(gammas, f2, f4)

    alg_keys_from_c1 = ("spin9_clifford_and_minimal_k9_trace",)
    alg_checks = {**{k: c1[k] for k in alg_keys_from_c1}, **c3_alg}
    indep_checks = {
        **{k: v for k, v in c1.items() if k not in alg_checks},
        **c2,
        **c3_ind,
    }
    all_checks = {**indep_checks, **alg_checks}
    n_ind_passed = sum(indep_checks.values())
    n_ind_total = len(indep_checks)
    n_alg_passed = sum(alg_checks.values())
    n_alg_total = len(alg_checks)
    n_passed = sum(all_checks.values())
    n_total = len(all_checks)

    payload = {
        "script": "verify_02_pfaffian_d6_leeyang_envelope.py",
        "independent_tests_passed": n_ind_passed,
        "independent_tests_total": n_ind_total,
        "independent_numerical_tests": indep_checks,
        "algebraic_checks_passed": n_alg_passed,
        "algebraic_checks_total": n_alg_total,
        "algebraic_consistency_checks": alg_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_a_dimensional_hierarchy": d1,
        "part_b_d6_mcut1_spectral_blind": d2,
        "part_c_leeyang_nonnormal_envelope": d3,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
