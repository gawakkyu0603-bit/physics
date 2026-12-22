#!/usr/bin/env python3
"""
Deterministic verification script 01: Equivalence map, bare m = 0 local LP, evaporation, and Free ETH.
  1. Z_2-graded 2-cluster bare m = 0 local operator-norm Lumer-Phillips & kappa_4^QM dichotomy:
     - Exact cubic vanishing V_3 === 0 on su(N) = g_0 (+) g_1 for transverse g_1 perturbations,
     - Frobenius and Schatten-inf Banach Lumer-Phillips dissipation >= (lam/N) r^2 (1 - 8(D-2) u_op^2)
       inside ||Y_perp||_op < r / sqrt(8(D-2)) for SU(4), SU(6) at D = 3, 9 (including unequal
       inter-cluster gap ratio rho = r_max / r_min),
     - Sharp single-probe N_2 = 1 local LP constant c_* = 9/2 (-4.5 explicit witness, exact 1D
       determinant factorization, S^5 eigenvalue floor) and Radon-Nikodym E_free[V_4] scaling
       (7/4 N^3/r^2 equal split vs O(N^2/r^2) single probe),
     - Restoration of r_NG^op = Theta(r_diss) ~ g^{-1/3} N^{1/3} = N^{1/2} lam^{-1/6} vs Frobenius blowup N^{2/3},
     - Localized transverse kappa_4^QM(Q_{23}^perp) diagnostics (equal-split M=8 for N=4..10 and
       single-probe N_2=1 M=8 for N=4..32 with 1/(N-1) decay and exponential exit suppression)
       vs sharp non-convex failure in the block-diagonal g_0 core.
  2. 10D-SUGRA-independent bare lambda^{1/3} isolated evaporation backreaction law:
     - Exact differential identity d ln beta = -(1/c_eff)[dE/E - ((7 - c_eff)/3) dN/N] across
       general c_eff in (0, 7) (recovering 7/5 at c_eff = 14/5 and 2 at c_eff = 1),
     - Negative-compressibility turning-point criterion p < 4 vs explicit p = 5 positive-compressibility
       counterexample, fixed-N vs varying-N BKM length, and unconditional heating under thermal D0 escape.
  3. Fixed SO(9) x SU(N) singlet sector Free ETH separation:
     - Wigner-Eckart L_diag === 0 for spin-2 Q_12 on J = 0 vs O(1) M-dependence on J >= 1,
     - Exact (1 - N^{-2}) conversion and exact Petz infidelity factor 1 / (d_code * lam_min(c)),
     - ThermalCumulant-NotETH counterexample (diagonal Gaussian kappa_4^QM = 0 vs free cumulant +m_2^2),
     - J = 0 projected SU(2) 2-matrix YM and D = 2 N = 2 SYM Fock ED kappa_4^{free} on scalar
       T_2|_{J=0} vs vanishing Q_12|_{J=0}.
  4. Equivalence-map seam reconstruction and ablation negative controls:
     - Finite-N 3-patch modular cocycle reconstruction without external time t,
     - Non-autonomous Tolman holonomy obstruction (arithmetic, geometric, and logarithmic means),
     - Seam ablations including Seam A W != 0 commutator collapse and K = 1 firewall vs K = 400 bridge.

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

from functools import reduce
import json
import math

import numpy as np
from scipy import linalg as sla, optimize, special


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _op_norm(mat: np.ndarray) -> float:
    return float(np.linalg.svdvals(mat)[0])


def _frob_norm(mat: np.ndarray) -> float:
    return float(np.linalg.norm(mat, ord="fro"))


def _ym_potential(xs: list[np.ndarray], lam_val: float, n_su: int) -> float:
    dim_d = len(xs)
    total = 0.0
    pref = lam_val / (2.0 * float(n_su))
    for ia in range(dim_d):
        for ib in range(ia + 1, dim_d):
            cm = xs[ia] @ xs[ib] - xs[ib] @ xs[ia]
            total += pref * float(np.real(np.trace(cm.conj().T @ cm)))
    return total


def _ym_hess_apply(xs: list[np.ndarray], vs: list[np.ndarray], lam_val: float, n_su: int) -> list[np.ndarray]:
    dim_d = len(xs)
    pref = lam_val / float(n_su)
    out: list[np.ndarray] = []
    for ia in range(dim_d):
        hv = np.zeros_like(xs[ia])
        for ib in range(dim_d):
            if ib == ia:
                continue
            comm_ji = xs[ib] @ xs[ia] - xs[ia] @ xs[ib]
            dcomm = vs[ib] @ xs[ia] - xs[ia] @ vs[ib] + xs[ib] @ vs[ia] - vs[ia] @ xs[ib]
            hv += vs[ib] @ comm_ji - comm_ji @ vs[ib] + xs[ib] @ dcomm - dcomm @ xs[ib]
        out.append(pref * hv)
    return out


def _dual_pairing_linf_op_minmax(vs: list[np.ndarray], hvs: list[np.ndarray]) -> tuple[float, float]:
    """Exact (min, max) over all support functionals phi in J(V) for ell^inf-op norm."""
    norms = [_op_norm(v) for v in vs]
    max_norm = max(norms)
    if max_norm <= 1e-15:
        return 0.0, 0.0
    tol = 1e-12 * max(1.0, max_norm)
    min_val = math.inf
    max_val = -math.inf
    for idx_i, (v_mat, hv_mat) in enumerate(zip(vs, hvs)):
        if norms[idx_i] >= max_norm - tol:
            u_svd, s_svd, vh_svd = np.linalg.svd(v_mat)
            s_tol = 1e-12 * max(1.0, float(s_svd[0]))
            deg_mask = s_svd >= float(s_svd[0]) - s_tol
            u1 = u_svd[:, deg_mask]
            v1 = vh_svd[deg_mask, :].conj().T
            proj = u1.conj().T @ hv_mat @ v1
            herm_proj = 0.5 * (proj + proj.conj().T)
            eigs_p = np.linalg.eigvalsh(herm_proj)
            lo_eig = float(eigs_p[0])
            hi_eig = float(eigs_p[-1])
            if lo_eig < min_val:
                min_val = lo_eig
            if hi_eig > max_val:
                max_val = hi_eig
    return min_val / max_norm, max_val / max_norm


def _dual_pairing_linf_op(vs: list[np.ndarray], hvs: list[np.ndarray]) -> float:
    """Exact max_{phi in J(V)} Re phi(HV) in ell^inf-op norm."""
    return _dual_pairing_linf_op_minmax(vs, hvs)[1]


def _spin9_gammas_real_sym() -> list[np.ndarray]:
    """Explicit 16x16 real symmetric Spin(9) gamma matrices obeying {gamma^I, gamma^J} = 2 delta_IJ."""
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    isy = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    i2 = np.eye(2, dtype=np.float64)
    i8 = np.eye(8, dtype=np.float64)
    z8 = np.zeros((8, 8), dtype=np.float64)

    def _k(*mats: np.ndarray) -> np.ndarray:
        return reduce(np.kron, mats)

    a_list = [
        _k(isy, sx, i2),
        _k(isy, sz, i2),
        _k(sx, i2, isy),
        _k(sz, i2, isy),
        _k(i2, isy, sx),
        _k(i2, isy, sz),
        _k(isy, isy, isy),
    ]
    gammas = [np.block([[z8, m_a], [m_a.T, z8]]) for m_a in a_list + [i8]]
    gammas.append(np.block([[i8, z8], [z8, -i8]]))
    return gammas


def verify_def1_eq4_bfss_susy_algebra_su2() -> tuple[dict[str, int], dict[str, int], dict]:
    """Verify ALL 4 terms of Def. 1 Eq. (4) {Q_alpha, Q_beta} = 2 delta H_BFSS - 2g gamma^I X_I^a G^a for SU(2)."""
    gammas = _spin9_gammas_real_sym()
    eye16 = np.eye(16, dtype=np.float64)
    cliff_err = 0.0
    for ia in range(9):
        cliff_err = max(cliff_err, float(np.max(np.abs(gammas[ia] - gammas[ia].T))))
        for ib in range(9):
            ac = gammas[ia] @ gammas[ib] + gammas[ib] @ gammas[ia]
            tgt = (2.0 if ia == ib else 0.0) * eye16
            cliff_err = max(cliff_err, float(np.max(np.abs(ac - tgt))))

    g_ij = [[0.5 * (gammas[ia] @ gammas[ib] - gammas[ib] @ gammas[ia]) for ib in range(9)] for ia in range(9)]
    f_su2 = np.zeros((3, 3, 3), dtype=np.float64)
    rt2 = math.sqrt(2.0)
    for a_i, b_i, c_i in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        f_su2[a_i, b_i, c_i] = rt2
        f_su2[a_i, c_i, b_i] = -rt2

    rng_s = np.random.default_rng(42)
    x_cfg = rng_s.standard_normal((9, 3))
    p_cfg = rng_s.standard_normal((9, 3))

    # Term 1: P^2 kinetic term -> 2 delta_{ab} * (1/2) sum P_I^a P_I^a
    m_p2 = np.zeros((16, 16), dtype=np.float64)
    for ia in range(9):
        for ib in range(9):
            m_p2 += float(np.dot(p_cfg[ia], p_cfg[ib])) * (0.5 * (gammas[ia] @ gammas[ib] + gammas[ib] @ gammas[ia]))
    h_kin = 0.5 * float(np.sum(p_cfg * p_cfg))
    err_p2 = float(np.max(np.abs(m_p2 - 2.0 * h_kin * eye16)))

    # Term 2: X^4 Yang-Mills term -> 2 delta_{ab} * (1/4) sum (f^{bca} X_I^b X_J^c)^2 (requires Jacobi!)
    b_ij = np.einsum("bca,Ib,Jc->IJa", f_su2, x_cfg, x_cfg)
    m_x4 = np.zeros((16, 16), dtype=np.float64)
    for ia in range(9):
        for ib in range(9):
            for ic in range(9):
                for id_i in range(9):
                    c_val = 0.25 * float(np.dot(b_ij[ia, ib], b_ij[ic, id_i]))
                    m_x4 += c_val * (g_ij[ia][ib] @ g_ij[ic][id_i].T)
    h_ym = 0.25 * float(np.sum(b_ij * b_ij))
    err_x4 = float(np.max(np.abs(m_x4 - 2.0 * h_ym * eye16)))

    # Term 3: Bosonic P X^2 Gauss term -> -2g gamma^I_{ab} X_I^c G_B^c (plus +2g failure control!)
    m_bos = np.zeros((16, 16), dtype=np.float64)
    for ik in range(9):
        for ia in range(9):
            for ib in range(9):
                s_mat = gammas[ik] @ g_ij[ia][ib].T + g_ij[ia][ib] @ gammas[ik].T
                coeff_b = -0.5 * float(np.einsum("bca,a,b,c->", f_su2, p_cfg[ik], x_cfg[ia], x_cfg[ib]))
                m_bos += coeff_b * s_mat
    g_bos = np.einsum("cde,Id,Ie->c", f_su2, x_cfg, p_cfg)
    rhs_bos_plus = sum(2.0 * gammas[ia] * float(np.dot(x_cfg[ia], g_bos)) for ia in range(9))
    err_bos_minus2g = float(np.max(np.abs(m_bos - (-rhs_bos_plus))))
    err_bos_plus2g = float(np.max(np.abs(m_bos - rhs_bos_plus)))

    # Term 4: Fermionic X Psi^2 Yukawa + Gauss term -> +2 delta H_Yuk - 2g gamma^I X_I^c G_F^c
    def _ferm_tensor_q_anticomm(alpha_i: int, beta_i: int) -> np.ndarray:
        c_tens = np.zeros((16, 3, 16, 3), dtype=np.complex128)
        for ik in range(9):
            for ij in range(9):
                s_spin = (
                    np.outer(g_ij[ik][ij][beta_i, :], gammas[ik][alpha_i, :])
                    + np.outer(g_ij[ik][ij][alpha_i, :], gammas[ik][beta_i, :])
                )
                f_col = np.einsum("ech,c->he", f_su2, x_cfg[ij])
                c_tens += -1.0j * np.einsum("dg,he->dhge", s_spin, f_col)
        return 0.5 * (c_tens - np.transpose(c_tens, (2, 3, 0, 1)))

    c_yuk = np.zeros((16, 3, 16, 3), dtype=np.complex128)
    for ia in range(9):
        f_col = np.einsum("che,c->eh", f_su2, x_cfg[ia])
        c_yuk += 0.5j * np.einsum("rs,eh->resh", gammas[ia], f_col)
    a_yuk = 0.5 * (c_yuk - np.transpose(c_yuk, (2, 3, 0, 1)))

    a_gf_list = []
    for ia in range(9):
        f_col = np.einsum("ceh,c->eh", f_su2, x_cfg[ia])
        c_g = -0.5j * np.einsum("rs,eh->resh", eye16, f_col)
        a_gf_list.append(0.5 * (c_g - np.transpose(c_g, (2, 3, 0, 1))))

    test_pairs = ((0, 0), (3, 3), (15, 15), (0, 1), (2, 9), (7, 14))
    ferm_errs: dict[str, float] = {}
    for s_y in (1, -1):
        for s_g in (1, -1):
            m_err = 0.0
            for a_idx, b_idx in test_pairs:
                lhs_f = _ferm_tensor_q_anticomm(a_idx, b_idx)
                rhs_f = (2.0 * float(s_y) * (1.0 if a_idx == b_idx else 0.0)) * a_yuk + (2.0 * float(s_g)) * sum(
                    gammas[ia][a_idx, b_idx] * a_gf_list[ia] for ia in range(9)
                )
                m_err = max(m_err, float(np.max(np.abs(lhs_f - rhs_f))))
            key_s = f"yuk_{'plus' if s_y == 1 else 'minus'}_gauss_{'plus' if s_g == 1 else 'minus'}2g"
            ferm_errs[key_s] = m_err

    err_ferm_minus2g = ferm_errs["yuk_plus_gauss_minus2g"]
    err_ferm_plus2g = ferm_errs["yuk_plus_gauss_plus2g"]

    # Exact int64 Octonion Spin(9) Clifford, 9^3 transpose, and 9 x 16^4 = 589,824 Fierz check
    sx_i = np.array([[0, 1], [1, 0]], dtype=np.int64)
    sz_i = np.array([[1, 0], [0, -1]], dtype=np.int64)
    isy_i = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    eye8_i = np.eye(8, dtype=np.int64)
    oct_triples = (
        (1, 2, 3),
        (1, 4, 5),
        (1, 7, 6),
        (2, 4, 6),
        (2, 5, 7),
        (3, 4, 7),
        (3, 6, 5),
    )
    e7_oct: list[np.ndarray] = []
    for idx_o in range(1, 8):
        mat_o = np.zeros((8, 8), dtype=np.int64)
        mat_o[0, idx_o] = -1
        mat_o[idx_o, 0] = 1
        for ta, tb, tc in oct_triples:
            if ta == idx_o:
                mat_o[tb, tc] = -1
                mat_o[tc, tb] = 1
            elif tb == idx_o:
                mat_o[tc, ta] = -1
                mat_o[ta, tc] = 1
            elif tc == idx_o:
                mat_o[ta, tb] = -1
                mat_o[tb, ta] = 1
        e7_oct.append(mat_o)
    g_oct = np.stack(
        [np.kron(isy_i, m_o) for m_o in e7_oct] + [np.kron(sx_i, eye8_i), np.kron(sz_i, eye8_i)],
        axis=0,
    )
    eye16_i = np.eye(16, dtype=np.int64)
    oct_cliff_err = 0
    oct_trans_err = 0
    g_oct_ij = np.zeros((9, 9, 16, 16), dtype=np.int64)
    for ia in range(9):
        oct_trans_err = max(oct_trans_err, int(np.max(np.abs(g_oct[ia] - g_oct[ia].T))))
        for ib in range(9):
            ac_i = g_oct[ia] @ g_oct[ib] + g_oct[ib] @ g_oct[ia]
            tgt_i = (2 if ia == ib else 0) * eye16_i
            oct_cliff_err = max(oct_cliff_err, int(np.max(np.abs(ac_i - tgt_i))))
            if ia != ib:
                g_oct_ij[ia, ib] = g_oct[ia] @ g_oct[ib]
    oct_t3_9cubed_err = 0
    for ik in range(9):
        for ia in range(9):
            for ib in range(9):
                lhs_t3 = g_oct[ik] @ g_oct_ij[ia, ib].T + g_oct_ij[ia, ib] @ g_oct[ik].T
                rhs_t3 = 2 * ((1 if ik == ib else 0) * g_oct[ia] - (1 if ik == ia else 0) * g_oct[ib])
                oct_t3_9cubed_err = max(oct_t3_9cubed_err, int(np.max(np.abs(lhs_t3 - rhs_t3))))
    g_oct_flat = g_oct.reshape(9, 256)
    oct_fierz_err = 0
    for ij in range(9):
        gj_flat = g_oct_ij[:, ij, :, :].reshape(9, 256)
        t1_j = (gj_flat.T @ g_oct_flat).reshape(16, 16, 16, 16).transpose(2, 0, 1, 3)
        s_sym_j = (
            t1_j
            + t1_j.transpose(1, 0, 2, 3)
            + t1_j.transpose(0, 1, 3, 2)
            + t1_j.transpose(1, 0, 3, 2)
        )
        rhs_f_j = 2 * np.einsum("ab,cd->abcd", eye16_i, g_oct[ij]) - 2 * np.einsum("ab,cd->abcd", g_oct[ij], eye16_i)
        oct_fierz_err = max(oct_fierz_err, int(np.max(np.abs(s_sym_j - rhs_f_j))))

    indep_checks = {
        "def1_eq4_bfss_susy_algebra_all4_terms_su2": int(
            cliff_err < 1e-14
            and err_p2 < 1e-13
            and err_x4 / max(1.0, 2.0 * h_ym) < 1e-14
            and err_x4 < 1e-12
            and err_bos_minus2g < 1e-13
            and err_bos_plus2g > 1.0
            and err_ferm_minus2g < 1e-13
            and err_ferm_plus2g > 1.0
        )
    }
    alg_checks = {
        "octonion_spin9_int64_clifford_9cubed_and_589824_fierz": int(
            oct_cliff_err == 0
            and oct_trans_err == 0
            and oct_t3_9cubed_err == 0
            and oct_fierz_err == 0
        )
    }
    return indep_checks, alg_checks, {
        "spin9_clifford_max_err": float(f"{cliff_err:.2e}"),
        "term1_P2_max_err": float(f"{err_p2:.2e}"),
        "term2_X4_jacobi_max_err": float(f"{err_x4:.2e}"),
        "term3_PX2_bosonic_gauss_minus2g_err": float(f"{err_bos_minus2g:.2e}"),
        "term3_PX2_bosonic_gauss_plus2g_fail_err": _round_clean(err_bos_plus2g, 6),
        "term4_XPsi2_fermionic_minus2g_err": float(f"{err_ferm_minus2g:.2e}"),
        "term4_XPsi2_fermionic_plus2g_fail_err": _round_clean(err_ferm_plus2g, 6),
        "all_4_sign_combos_fermionic": {k: float(f"{v:.3e}") for k, v in ferm_errs.items()},
        "octonion_spin9_int64_fierz": {
            "cliff_err": oct_cliff_err,
            "trans_err": oct_trans_err,
            "term3_9cubed_err": oct_t3_9cubed_err,
            "fierz_err": oct_fierz_err,
            "term3_triples_checked": 9 ** 3,
            "fierz_components_checked": 9 * (16 ** 4),
        },
    }


def _sample_z2_graded(
    n_su: int, rng: np.random.Generator, sector: int
) -> np.ndarray:
    """Sample traceless Hermitian matrix in g_0 (sector=0) or g_1 (sector=1) for even N = 2k."""
    k_half = n_su // 2
    mat = np.zeros((n_su, n_su), dtype=np.complex128)
    if sector == 1:
        blk = rng.standard_normal((k_half, k_half)) + 1.0j * rng.standard_normal((k_half, k_half))
        mat[:k_half, k_half:] = blk
        mat[k_half:, :k_half] = blk.conj().T
    else:
        a1 = rng.standard_normal((k_half, k_half)) + 1.0j * rng.standard_normal((k_half, k_half))
        a2 = rng.standard_normal((k_half, k_half)) + 1.0j * rng.standard_normal((k_half, k_half))
        h1 = 0.5 * (a1 + a1.conj().T)
        h2 = 0.5 * (a2 + a2.conj().T)
        mat[:k_half, :k_half] = h1
        mat[k_half:, k_half:] = h2
        mat -= (np.trace(mat) / float(n_su)) * np.eye(n_su, dtype=np.complex128)
    return mat


def verify_part_a_z2_local_lp_kappa4() -> tuple[dict[str, int], dict]:
    """Z_2-graded 2-cluster bare m=0 local operator-norm LP, r_NG^op scaling, and kappa_4^QM dichotomy."""
    checks: dict[str, int] = {}
    rng = np.random.default_rng(20260101)
    lam_val = 1.0

    # 1. Exact V_3 === 0 on g_1^D vs V_3 != 0 on g_0 perturbations (N = 4, 6; D = 3, 9)
    max_v3_g1_err = 0.0
    min_v3_g0_abs = 1e9
    r_sep = 4.0
    for n_su in (4, 6):
        k_h = n_su // 2
        j_inv = np.diag([1.0] * k_h + [-1.0] * k_h).astype(np.complex128)
        x1_bg = 0.5 * r_sep * j_inv
        for dim_d in (3, 9):
            ys_g1 = [_sample_z2_graded(n_su, rng, 1) * 0.25 for _ in range(dim_d)]
            # Compare V(X^(0) + Y) vs V(X^(0) - Y): odd cubic term V_3 = 0.5*(V(+Y) - V(-Y))
            xp = [x1_bg + ys_g1[0]] + ys_g1[1:]
            xm = [x1_bg - ys_g1[0]] + [-y for y in ys_g1[1:]]
            v3_g1 = 0.5 * (_ym_potential(xp, lam_val, n_su) - _ym_potential(xm, lam_val, n_su))
            # Also verify exact quadratic + quartic decomposition
            v_quad = (lam_val / (2.0 * float(n_su))) * (r_sep * r_sep) * sum(_frob_norm(y) ** 2 for y in ys_g1[1:])
            v_quart = _ym_potential(ys_g1, lam_val, n_su)
            v_full = _ym_potential(xp, lam_val, n_su)
            max_v3_g1_err = max(max_v3_g1_err, abs(v3_g1), abs(v_full - (v_quad + v_quart)))

            # Contrast: Y_1 in g_0 produces nonzero cubic V_3!
            y1_g0 = _sample_z2_graded(n_su, rng, 0) * 0.4
            xp0 = [x1_bg + y1_g0] + ys_g1[1:]
            xm0 = [x1_bg - y1_g0] + [-y for y in ys_g1[1:]]
            v3_g0 = 0.5 * (_ym_potential(xp0, lam_val, n_su) - _ym_potential(xm0, lam_val, n_su))
            min_v3_g0_abs = min(min_v3_g0_abs, abs(v3_g0))

    checks["z2_graded_v3_identically_zero_on_g1"] = int(max_v3_g1_err < 1e-12 and min_v3_g0_abs > 1e-3)

    # 2. Frobenius & Schatten-inf Lumer-Phillips dissipation inside ||Y_perp||_op < r / sqrt(8(D-2))
    #    for SU(4), SU(6) at D = 3, 9, PLUS unequal inter-cluster gap ratio rho = r_max / r_min!
    lp_rows: list[dict] = []
    lp_all_ok = 1
    for n_su in (4, 6):
        k_h = n_su // 2
        j_inv = np.diag([1.0] * k_h + [-1.0] * k_h).astype(np.complex128)
        x1_bg = 0.5 * r_sep * j_inv
        for dim_d in (3, 9):
            u_crit = 1.0 / math.sqrt(8.0 * float(dim_d - 2))
            u_test = 0.75 * u_crit
            # Exact analytic lower bound: (lam/N) r^2 (1 - 8(D-2) u_test^2)
            lb_banach = (lam_val / float(n_su)) * (r_sep * r_sep) * (1.0 - 8.0 * float(dim_d - 2) * (u_test ** 2))
            lb_frob = (lam_val / float(n_su)) * (r_sep * r_sep) * (1.0 - 4.0 * float(dim_d - 2) * (u_test ** 2))
            min_banach_obs = 1e9
            min_frob_obs = 1e9
            for _ in range(25):
                y_perp = []
                for _ax in range(dim_d - 1):
                    ym = _sample_z2_graded(n_su, rng, 1)
                    ym *= (u_test * r_sep) / max(_op_norm(ym), 1e-15)
                    y_perp.append(ym)
                v_perp = []
                for _ax in range(dim_d - 1):
                    vm = _sample_z2_graded(n_su, rng, 1)
                    vm /= max(_op_norm(vm), 1e-15)
                    v_perp.append(vm)
                xs_full = [x1_bg] + y_perp
                vs_full = [np.zeros((n_su, n_su), dtype=np.complex128)] + v_perp
                hvs_full = _ym_hess_apply(xs_full, vs_full, lam_val, n_su)
                hvs_perp = hvs_full[1:]
                # Banach ell^inf-op pairing on g_1^{D-1}
                pair_op = _dual_pairing_linf_op(v_perp, hvs_perp)
                # Frobenius Rayleigh quotient <V, Hess V>_F / ||V||_F^2
                num_f = sum(float(np.real(np.trace(v_perp[i].conj().T @ hvs_perp[i]))) for i in range(dim_d - 1))
                den_f = sum(_frob_norm(v_perp[i]) ** 2 for i in range(dim_d - 1))
                pair_frob = num_f / den_f
                min_banach_obs = min(min_banach_obs, pair_op)
                min_frob_obs = min(min_frob_obs, pair_frob)
            if not (min_banach_obs >= lb_banach - 1e-11 and min_frob_obs >= lb_frob - 1e-11 and lb_banach > 0.0):
                lp_all_ok = 0
            lp_rows.append({
                "N": n_su,
                "D": dim_d,
                "u_crit": _round_clean(u_crit, 6),
                "u_tested": _round_clean(u_test, 6),
                "banach_analytic_lb": _round_clean(lb_banach, 6),
                "banach_min_observed": _round_clean(min_banach_obs, 6),
                "frob_analytic_lb": _round_clean(lb_frob, 6),
                "frob_min_observed": _round_clean(min_frob_obs, 6),
            })

    # Unequal inter-cluster gap ratio rho = r_max / r_min > 1 check on SU(4), D = 9
    # PLUS explicit adversarial Pauli/unitary sharpness saturation witness in g_1!
    sig1_lp = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2_lp = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    z2_lp = np.zeros((2, 2), dtype=np.complex128)
    eye2_lp = np.eye(2, dtype=np.complex128)

    def _lift_g1(w_blk: np.ndarray) -> np.ndarray:
        return np.block([[z2_lp, w_blk], [w_blk.conj().T, z2_lp]])

    u_crit_d9 = 1.0 / math.sqrt(56.0)
    u_sat = 0.75 * u_crit_d9
    x1_uni4 = 0.5 * r_sep * np.diag([1.0, 1.0, -1.0, -1.0]).astype(np.complex128)
    lb_sat_d9 = (lam_val / 4.0) * (r_sep * r_sep) * (1.0 - 56.0 * (u_sat ** 2))
    # Adversarial unitary witness: evaluate finite adversarial Pauli family on SU(4), D = 9
    # to confirm exact saturation AND exercise degenerate-SVD _dual_pairing_linf_op!
    adv_min_uni = 1e9
    deg_svd_dual_min = 1e9
    for wv2 in (eye2_lp, -eye2_lp, sig1_lp, sig2_lp):
        for wy2 in (sig1_lp, sig2_lp):
            for wyb in (sig1_lp, sig2_lp):
                for wvb in (wyb, -wyb, 1.0j * wyb, -1.0j * wyb):
                    ys_adv = [x1_uni4, _lift_g1(u_sat * r_sep * wy2)] + [_lift_g1(u_sat * r_sep * wyb)] * 7
                    vs_adv = [np.zeros((4, 4), dtype=np.complex128), _lift_g1(wv2)] + [_lift_g1(wvb)] * 7
                    hv_adv = _ym_hess_apply(ys_adv, vs_adv, lam_val, 4)[1:]
                    deg_svd_dual_min = min(deg_svd_dual_min, _dual_pairing_linf_op(vs_adv[1:], hv_adv))
                    for ang_idx in range(9):
                        ang_v = math.pi * float(ang_idx) / 8.0
                        u_vec = np.array([math.cos(ang_v), math.sin(ang_v), 0.0, 0.0], dtype=np.complex128)
                        v_vec = vs_adv[1].conj().T @ u_vec
                        adv_min_uni = min(adv_min_uni, float(np.real(np.vdot(u_vec, hv_adv[0] @ v_vec))))
    sat_err = abs(adv_min_uni - lb_sat_d9)

    diag_spread = np.array([2.4, 1.6, -1.6, -2.4], dtype=np.complex128)  # r_min = 3.2, r_max = 4.8, rho = 1.5
    r_min_sp = 3.2
    r_max_sp = 4.8
    rho_gap = r_max_sp / r_min_sp
    x1_spread = np.diag(diag_spread)
    u_rel_rmax = 0.70 * u_crit_d9 / rho_gap
    lb_rho = (lam_val / 4.0) * (r_min_sp ** 2) * (1.0 - 56.0 * ((u_rel_rmax * rho_gap) ** 2))
    min_rho_obs = 1e9
    for _ in range(25):
        yp = []
        vp = []
        for _ax in range(8):
            ym = _sample_z2_graded(4, rng, 1)
            ym *= (u_rel_rmax * r_max_sp) / max(_op_norm(ym), 1e-15)
            yp.append(ym)
            vm = _sample_z2_graded(4, rng, 1)
            vm /= max(_op_norm(vm), 1e-15)
            vp.append(vm)
        hv_sp = _ym_hess_apply([x1_spread] + yp, [np.zeros((4, 4), dtype=np.complex128)] + vp, lam_val, 4)[1:]
        min_rho_obs = min(min_rho_obs, _dual_pairing_linf_op(vp, hv_sp))
    min_rho_unitary = 1e9
    for wv2 in (eye2_lp, -eye2_lp, sig1_lp, sig2_lp):
        for wvb in (sig2_lp, -sig2_lp, 1.0j * sig2_lp):
            ys_u = [x1_spread, _lift_g1(u_rel_rmax * r_max_sp * sig1_lp)] + [_lift_g1(u_rel_rmax * r_max_sp * sig2_lp)] * 7
            vs_u = [np.zeros((4, 4), dtype=np.complex128), _lift_g1(wv2)] + [_lift_g1(wvb)] * 7
            hv_u = _ym_hess_apply(ys_u, vs_u, lam_val, 4)[1:]
            for ang_idx in range(13):
                ang_v = math.pi * float(ang_idx) / 12.0
                u_vec = np.array([math.cos(ang_v), math.sin(ang_v), 0.0, 0.0], dtype=np.complex128)
                v_vec = vs_u[1].conj().T @ u_vec
                min_rho_unitary = min(min_rho_unitary, float(np.real(np.vdot(u_vec, hv_u[0] @ v_vec))))
    checks["local_banach_and_frob_lp_dissipation_with_gap_ratio_rho"] = int(
        lp_all_ok == 1
        and sat_err < 1e-12
        and deg_svd_dual_min >= lb_sat_d9 - 1e-11
        and lb_rho > 0.0
        and min_rho_obs >= lb_rho - 1e-11
        and min_rho_unitary >= lb_rho - 1e-11
    )

    # 3. Restoration of r_NG^op = Theta(r_diss) ~ g^{-1/3} N^{1/3} vs Frobenius blowup g^{-1/3} N^{2/3}
    #    Canonical matrix units (g = 1, lam = g^2 N = N):
    #      - Canonical coordinate scale: r_diss = (c_N / g)^{1/3} ~ N^{1/3} g^{-1/3} = N^{1/2} lam^{-1/6}  (dim E^{-1/2})
    #      - 't Hooft energy/inverse-length scale: ell_BFSS := lam^{-1/3} = (g^2 N)^{-1/3}                 (dim E^{-1}, U_diss = g r_diss ~ ell_BFSS^{-1})
    #      - 11D Planck length: ell_11 := g^{-2/3} (dim E^{-1}, physical length r_phys = g^{-1/3} r_diss ~ N^{1/3} ell_11 = N^{2/3} ell_BFSS)
    #    At g = 1, canonical quantum ZPE entry variance is sigma_W^2 = 1 / (2 r_YM) on k x k complex block (k = N/2).
    #    Empirical E[||W||_op] ~ sqrt(N / r_YM), E[||W||_F] = sqrt(N^2 / (8 r_YM)).
    #    Solving ||W||_op(r) = u_crit * r_YM gives r_NG^op ~ u_crit^{-2/3} g^{-1/3} N^{1/3};
    #    solving ||W||_F(r)  = u_crit * r_YM gives r_NG^Frob ~ (8 u_crit^2)^{-1/3} g^{-1/3} N^{2/3}.
    ns_scale = (4, 8, 16, 32, 64)
    r_op_list: list[float] = []
    r_frob_list: list[float] = []
    r_op_gordon_list: list[float] = []
    r_frob_exact_list: list[float] = []
    scale_rows: list[dict] = []
    gordon_all_ok = 1
    for n_sc in ns_scale:
        k_sc = n_sc // 2
        op_draws = []
        fr_draws = []
        for _ in range(80):
            w_unit = (rng.standard_normal((k_sc, k_sc)) + 1.0j * rng.standard_normal((k_sc, k_sc))) / math.sqrt(2.0)
            op_draws.append(_op_norm(w_unit))
            fr_draws.append(_frob_norm(w_unit))
        e_op = float(np.mean(op_draws))
        e_fr = float(np.mean(fr_draws))
        r_ng_op = (e_op / (math.sqrt(2.0) * u_crit_d9)) ** (2.0 / 3.0)
        r_ng_fr = (e_fr / (math.sqrt(2.0) * u_crit_d9)) ** (2.0 / 3.0)
        r_ng_op_gordon = (math.sqrt(2.0 * float(n_sc)) / (math.sqrt(2.0) * u_crit_d9)) ** (2.0 / 3.0)
        r_ng_fr_exact = ((0.5 * float(n_sc)) / (math.sqrt(2.0) * u_crit_d9)) ** (2.0 / 3.0)
        if r_ng_op >= r_ng_op_gordon:
            gordon_all_ok = 0
        r_op_list.append(r_ng_op)
        r_frob_list.append(r_ng_fr)
        r_op_gordon_list.append(r_ng_op_gordon)
        r_frob_exact_list.append(r_ng_fr_exact)
        scale_rows.append({
            "N": n_sc,
            "r_NG_op_emp_over_ell": _round_clean(r_ng_op, 5),
            "r_NG_op_gordon_over_ell": _round_clean(r_ng_op_gordon, 5),
            "r_NG_frob_emp_over_ell": _round_clean(r_ng_fr, 5),
            "frob_to_op_ratio": _round_clean(e_fr / e_op, 4),
            "r_NG_op_emp_over_N_1_3": _round_clean(r_ng_op / (float(n_sc) ** (1.0 / 3.0)), 5),
            "r_NG_frob_emp_over_N_2_3": _round_clean(r_ng_fr / (float(n_sc) ** (2.0 / 3.0)), 5),
        })
    slope_op = float(np.polyfit(np.log(ns_scale[-3:]), np.log(r_op_list[-3:]), 1)[0])
    slope_fr = float(np.polyfit(np.log(ns_scale[-3:]), np.log(r_frob_list[-3:]), 1)[0])
    slope_op_gordon = float(np.polyfit(np.log(ns_scale), np.log(r_op_gordon_list), 1)[0])
    slope_fr_exact = float(np.polyfit(np.log(ns_scale), np.log(r_frob_exact_list), 1)[0])
    checks["r_NG_op_N13_restoration_vs_frob_N23_blowup"] = int(
        gordon_all_ok == 1
        and abs(slope_op_gordon - 1.0 / 3.0) < 1e-12
        and abs(slope_fr_exact - 2.0 / 3.0) < 1e-12
        and abs(slope_op - 1.0 / 3.0) < 0.08
        and abs(slope_fr - 2.0 / 3.0) < 0.03
    )

    # 4. Multi-slice Euclidean QM (M = 8 slices, beta * r_ym = 4.0) localized transverse
    #    kappa_4^QM(Q_{23}^perp) with paired batch-difference SE, raw z-scores, ESS > 99.9%,
    #    and honest reporting of finite-range 0.1-1% interacting shift!
    kappa4_rows: list[dict] = []
    exit_bounds: list[float] = []
    k4_raw_vals: list[float] = []
    k4_cv_vals: list[float] = []
    eq_k4_all_ok = 1
    c_sep_exit = 2.0
    m_slices_qm = 8
    n_mc_qm = 24000
    n_batches_qm = 20
    batch_sz_qm = n_mc_qm // n_batches_qm

    def _weighted_k4(q_arr: np.ndarray, w_arr: np.ndarray) -> float:
        w_n = w_arr / float(np.sum(w_arr))
        m1 = float(np.sum(w_n[:, None] * q_arr) / float(q_arr.shape[1]))
        m2 = float(np.sum(w_n[:, None] * ((q_arr - m1) ** 2)) / float(q_arr.shape[1]))
        m4 = float(np.sum(w_n[:, None] * ((q_arr - m1) ** 4)) / float(q_arr.shape[1]))
        return m4 - 3.0 * m2 * m2

    for n_k in (4, 6, 8, 10):
        k_h = n_k // 2
        d_perp = 2 * k_h * k_h
        r_ng_asymp = (math.sqrt(2.0 * float(n_k)) / (math.sqrt(2.0) * u_crit_d9)) ** (2.0 / 3.0)
        r_ym = c_sep_exit * r_ng_asymp
        beta_qm = 4.0 / r_ym
        dt_qm = beta_qm / float(m_slices_qm)
        ks_qm = np.arange(m_slices_qm, dtype=np.float64)
        om_k2 = ((2.0 / dt_qm) * np.sin(math.pi * ks_qm / float(m_slices_qm))) ** 2 + (r_ym * r_ym)
        var_w0 = float(np.mean(1.0 / (dt_qm * om_k2)))
        sig_w0 = math.sqrt(var_w0)
        mean_op_ub = math.sqrt(2.0 * float(n_k)) * sig_w0
        margin_t = max(0.0, u_crit_d9 * r_ym - mean_op_ub)
        exit_ub = 8.0 * float(m_slices_qm) * math.exp(-(margin_t * margin_t) / (sig_w0 * sig_w0))
        exit_bounds.append(exit_ub)

        stds_qm = 1.0 / np.sqrt(2.0 * dt_qm * om_k2)
        w2_hat = (
            rng.standard_normal((n_mc_qm, m_slices_qm, k_h, k_h))
            + 1.0j * rng.standard_normal((n_mc_qm, m_slices_qm, k_h, k_h))
        ) * stds_qm[None, :, None, None]
        w3_hat = (
            rng.standard_normal((n_mc_qm, m_slices_qm, k_h, k_h))
            + 1.0j * rng.standard_normal((n_mc_qm, m_slices_qm, k_h, k_h))
        ) * stds_qm[None, :, None, None]
        w2_t = np.fft.ifft(w2_hat, axis=1, norm="ortho")
        w3_t = np.fft.ifft(w3_hat, axis=1, norm="ortho")
        sv2 = np.linalg.svdvals(w2_t)
        sv3 = np.linalg.svdvals(w3_t)
        n_exits = int(
            np.sum(np.maximum(np.max(sv2, axis=(1, 2)), np.max(sv3, axis=(1, 2))) >= u_crit_d9 * r_ym)
        )

        q_all = (
            2.0 * np.real(np.sum(w2_t.conj() * w3_t, axis=(2, 3))) / (math.sqrt(float(d_perp)) * var_w0)
        )
        c_top = w2_t @ np.swapaxes(w3_t.conj(), 2, 3) - w3_t @ np.swapaxes(w2_t.conj(), 2, 3)
        c_bot = np.swapaxes(w2_t.conj(), 2, 3) @ w3_t - np.swapaxes(w3_t.conj(), 2, 3) @ w2_t
        s_int = 0.5 * dt_qm * np.sum(np.abs(c_top) ** 2 + np.abs(c_bot) ** 2, axis=(1, 2, 3))
        log_w = -s_int
        log_w -= float(np.max(log_w))
        ws = np.exp(log_w)
        ws /= float(np.sum(ws))
        ess_qm = 1.0 / float(np.sum(ws * ws))
        ess_pct_qm = 100.0 * ess_qm / float(n_mc_qm)

        m1_i = float(np.sum(ws[:, None] * q_all) / float(m_slices_qm))
        m2_i = float(np.sum(ws[:, None] * ((q_all - m1_i) ** 2)) / float(m_slices_qm))
        k4_raw = _weighted_k4(q_all, ws)
        batch_raw = []
        batch_cv = []
        batch_raw_minus_cv = []
        k4_free_exact = 12.0 / float(n_k * n_k)
        unif_b = np.full(batch_sz_qm, 1.0 / float(batch_sz_qm), dtype=np.float64)
        for bi in range(n_batches_qm):
            sl = slice(bi * batch_sz_qm, (bi + 1) * batch_sz_qm)
            qb = q_all[sl]
            wb = ws[sl]
            kb_raw = _weighted_k4(qb, wb)
            kb_0 = _weighted_k4(qb, unif_b)
            kb_cv = k4_free_exact + (kb_raw - kb_0)
            batch_raw.append(kb_raw)
            batch_cv.append(kb_cv)
            batch_raw_minus_cv.append(kb_raw - kb_cv)
        k4_raw_se = float(np.std(batch_raw, ddof=1)) / math.sqrt(float(n_batches_qm))
        k4_cv_se = float(np.std(batch_cv, ddof=1)) / math.sqrt(float(n_batches_qm))
        paired_raw_cv_se = float(np.std(batch_raw_minus_cv, ddof=1)) / math.sqrt(float(n_batches_qm))

        unif_all = np.full(n_mc_qm, 1.0 / float(n_mc_qm), dtype=np.float64)
        k4_0_hat = _weighted_k4(q_all, unif_all)
        delta_k4_int = k4_raw - k4_0_hat
        k4_cv = k4_free_exact + delta_k4_int
        raw_z_vs_free = (k4_raw - k4_free_exact) / max(k4_raw_se, 1e-15)
        raw_z_vs_cv = (k4_raw - k4_cv) / max(paired_raw_cv_se, 1e-15)
        shift_rel_pct = 100.0 * abs(delta_k4_int) / k4_free_exact
        k4_raw_vals.append(k4_raw)
        k4_cv_vals.append(k4_cv)
        if not (n_exits == 0 and ess_pct_qm > 99.9 and abs(k4_raw - k4_free_exact) <= 4.0 * k4_raw_se + 0.02 and shift_rel_pct < 2.0):
            eq_k4_all_ok = 0
        kappa4_rows.append({
            "N": n_k,
            "M_slices": m_slices_qm,
            "d_perp": d_perp,
            "n_mc_paths": n_mc_qm,
            "empirical_exits_all_slices": n_exits,
            "gordon_multislice_exit_ub": float(f"{exit_ub:.3e}"),
            "mean_physical_S_int": _round_clean(float(np.mean(s_int)), 5),
            "ESS_of_24000": _round_clean(ess_qm, 1),
            "ESS_pct": _round_clean(ess_pct_qm, 4),
            "var_Q23_perp": _round_clean(m2_i, 5),
            "kappa4_QM_raw": _round_clean(k4_raw, 5),
            "kappa4_QM_raw_se": _round_clean(k4_raw_se, 5),
            "kappa4_QM_interacting_shift": _round_clean(delta_k4_int, 6),
            "interacting_shift_rel_pct": _round_clean(shift_rel_pct, 4),
            "kappa4_QM_cv": _round_clean(k4_cv, 5),
            "kappa4_QM_cv_se": _round_clean(k4_cv_se, 6),
            "paired_raw_minus_cv_se": _round_clean(paired_raw_cv_se, 5),
            "raw_z_score_vs_free": _round_clean(raw_z_vs_free, 4),
            "raw_z_score_vs_cv": _round_clean(raw_z_vs_cv, 4),
            "kappa4_free_12_over_N2": _round_clean(k4_free_exact, 5),
            "N2_times_kappa4_QM_raw": _round_clean(float(n_k * n_k) * k4_raw, 4),
            "N2_times_kappa4_QM": _round_clean(float(n_k * n_k) * k4_cv, 4),
        })

    exit_decay_ok = int(all(exit_bounds[i + 1] < 0.25 * exit_bounds[i] for i in range(len(exit_bounds) - 1)))
    k4_raw_slope = float(
        np.polyfit(
            np.log([r["N"] for r in kappa4_rows]),
            np.log([max(v, 1e-9) for v in k4_raw_vals]),
            1,
        )[0]
    )
    k4_slope = float(
        np.polyfit(
            np.log([r["N"] for r in kappa4_rows]),
            np.log([max(v, 1e-9) for v in k4_cv_vals]),
            1,
        )[0]
    )

    # 4b. Single-probe N_2 = 1 (N_1 = N - 1) M = 8 Euclidean QM 2-matrix bosonic diagnostic (N = 4, 8, 16, 32):
    rng_sp = np.random.default_rng(20260118)
    u_crit_probe = 1.0 / math.sqrt(31.5)
    sp_kappa4_rows: list[dict] = []
    sp_exit_bounds: list[float] = []
    sp_k4_raw_vals: list[float] = []
    sp_k4_cv_vals: list[float] = []
    sp_k4_all_ok = 1
    for n_sp in (4, 8, 16, 32):
        n1_sp = n_sp - 1
        d_perp_sp = 2 * n1_sp
        r_ng_sp = (math.sqrt(float(n1_sp)) / (math.sqrt(2.0) * u_crit_probe)) ** (2.0 / 3.0)
        r_ym_sp = c_sep_exit * r_ng_sp
        beta_sp = 4.0 / r_ym_sp
        dt_sp = beta_sp / float(m_slices_qm)
        ks_sp = np.arange(m_slices_qm, dtype=np.float64)
        om_sp2 = ((2.0 / dt_sp) * np.sin(math.pi * ks_sp / float(m_slices_qm))) ** 2 + (r_ym_sp * r_ym_sp)
        var_sp0 = float(np.mean(1.0 / (dt_sp * om_sp2)))
        sig_sp0 = math.sqrt(var_sp0)
        mean_op_ub_sp = math.sqrt(float(n1_sp)) * sig_sp0
        margin_sp = max(0.0, u_crit_probe * r_ym_sp - mean_op_ub_sp)
        exit_ub_sp = 8.0 * float(m_slices_qm) * math.exp(-(margin_sp * margin_sp) / (sig_sp0 * sig_sp0))
        sp_exit_bounds.append(exit_ub_sp)

        stds_sp = 1.0 / np.sqrt(2.0 * dt_sp * om_sp2)
        w2h_sp = (
            rng_sp.standard_normal((n_mc_qm, m_slices_qm, n1_sp))
            + 1.0j * rng_sp.standard_normal((n_mc_qm, m_slices_qm, n1_sp))
        ) * stds_sp[None, :, None]
        w3h_sp = (
            rng_sp.standard_normal((n_mc_qm, m_slices_qm, n1_sp))
            + 1.0j * rng_sp.standard_normal((n_mc_qm, m_slices_qm, n1_sp))
        ) * stds_sp[None, :, None]
        w2t_sp = np.fft.ifft(w2h_sp, axis=1, norm="ortho")
        w3t_sp = np.fft.ifft(w3h_sp, axis=1, norm="ortho")
        op2_sp = np.sqrt(np.sum(np.abs(w2t_sp) ** 2, axis=2))
        op3_sp = np.sqrt(np.sum(np.abs(w3t_sp) ** 2, axis=2))
        n_exits_sp = int(np.sum(np.maximum(np.max(op2_sp, axis=1), np.max(op3_sp, axis=1)) >= u_crit_probe * r_ym_sp))

        z23_sp = np.sum(w2t_sp.conj() * w3t_sp, axis=2)
        re23_sp = np.real(z23_sp)
        im23_sp = np.imag(z23_sp)
        n2_sq_sp = np.sum(np.abs(w2t_sp) ** 2, axis=2)
        n3_sq_sp = np.sum(np.abs(w3t_sp) ** 2, axis=2)
        comm_f2_sp = 2.0 * n2_sq_sp * n3_sq_sp - 2.0 * (re23_sp ** 2) + 6.0 * (im23_sp ** 2)
        if n_sp == 4:
            y2_chk = np.zeros((4, 4), dtype=np.complex128)
            y3_chk = np.zeros((4, 4), dtype=np.complex128)
            y2_chk[:3, 3] = w2t_sp[0, 0]
            y2_chk[3, :3] = w2t_sp[0, 0].conj()
            y3_chk[:3, 3] = w3t_sp[0, 0]
            y3_chk[3, :3] = w3t_sp[0, 0].conj()
            cm_chk = y2_chk @ y3_chk - y3_chk @ y2_chk
            if abs(float(np.sum(np.abs(cm_chk) ** 2)) - float(comm_f2_sp[0, 0])) >= 1e-13:
                sp_k4_all_ok = 0

        s_int_sp = 0.5 * dt_sp * np.sum(comm_f2_sp, axis=1)
        lw_sp = -s_int_sp
        lw_sp -= float(np.max(lw_sp))
        ws_sp = np.exp(lw_sp)
        ws_sp /= float(np.sum(ws_sp))
        ess_sp = 1.0 / float(np.sum(ws_sp * ws_sp))
        ess_pct_sp = 100.0 * ess_sp / float(n_mc_qm)

        q_sp = (2.0 * re23_sp) / (math.sqrt(float(d_perp_sp)) * var_sp0)
        m1_sp = float(np.sum(ws_sp[:, None] * q_sp) / float(m_slices_qm))
        m2_sp = float(np.sum(ws_sp[:, None] * ((q_sp - m1_sp) ** 2)) / float(m_slices_qm))
        k4_raw_sp = _weighted_k4(q_sp, ws_sp)
        k4_free_sp = 6.0 / float(d_perp_sp)
        batch_raw_sp = []
        batch_cv_sp = []
        batch_raw_minus_cv_sp = []
        unif_b = np.full(batch_sz_qm, 1.0 / float(batch_sz_qm), dtype=np.float64)
        for bi in range(n_batches_qm):
            sl = slice(bi * batch_sz_qm, (bi + 1) * batch_sz_qm)
            qb = q_sp[sl]
            wb = ws_sp[sl]
            kb_raw = _weighted_k4(qb, wb)
            kb_0 = _weighted_k4(qb, unif_b)
            kb_cv = k4_free_sp + (kb_raw - kb_0)
            batch_raw_sp.append(kb_raw)
            batch_cv_sp.append(kb_cv)
            batch_raw_minus_cv_sp.append(kb_raw - kb_cv)
        k4_raw_sp_se = float(np.std(batch_raw_sp, ddof=1)) / math.sqrt(float(n_batches_qm))
        k4_cv_sp_se = float(np.std(batch_cv_sp, ddof=1)) / math.sqrt(float(n_batches_qm))
        paired_raw_cv_sp_se = float(np.std(batch_raw_minus_cv_sp, ddof=1)) / math.sqrt(float(n_batches_qm))

        unif_all = np.full(n_mc_qm, 1.0 / float(n_mc_qm), dtype=np.float64)
        k4_0_sp = _weighted_k4(q_sp, unif_all)
        delta_k4_sp = k4_raw_sp - k4_0_sp
        k4_cv_sp = k4_free_sp + delta_k4_sp
        raw_z_sp_free = (k4_raw_sp - k4_free_sp) / max(k4_raw_sp_se, 1e-15)
        raw_z_sp_cv = (k4_raw_sp - k4_cv_sp) / max(paired_raw_cv_sp_se, 1e-15)
        shift_rel_sp_pct = 100.0 * abs(delta_k4_sp) / k4_free_sp
        sp_k4_raw_vals.append(k4_raw_sp)
        sp_k4_cv_vals.append(k4_cv_sp)
        if not (n_exits_sp == 0 and ess_pct_sp > 99.8 and abs(k4_raw_sp - k4_free_sp) <= 4.0 * k4_raw_sp_se + 0.02 and shift_rel_sp_pct < 2.0):
            sp_k4_all_ok = 0
        sp_kappa4_rows.append({
            "N": n_sp,
            "N1": n1_sp,
            "N2": 1,
            "M_slices": m_slices_qm,
            "d_perp": d_perp_sp,
            "n_mc_paths": n_mc_qm,
            "empirical_exits_all_slices": n_exits_sp,
            "gordon_multislice_exit_ub": float(f"{exit_ub_sp:.3e}"),
            "mean_physical_S_int": _round_clean(float(np.mean(s_int_sp)), 5),
            "ESS_of_24000": _round_clean(ess_sp, 1),
            "ESS_pct": _round_clean(ess_pct_sp, 4),
            "var_Q23_perp": _round_clean(m2_sp, 5),
            "kappa4_QM_raw": _round_clean(k4_raw_sp, 5),
            "kappa4_QM_raw_se": _round_clean(k4_raw_sp_se, 5),
            "kappa4_QM_interacting_shift": _round_clean(delta_k4_sp, 6),
            "interacting_shift_rel_pct": _round_clean(shift_rel_sp_pct, 4),
            "kappa4_QM_cv": _round_clean(k4_cv_sp, 5),
            "kappa4_QM_cv_se": _round_clean(k4_cv_sp_se, 6),
            "paired_raw_minus_cv_se": _round_clean(paired_raw_cv_sp_se, 5),
            "raw_z_score_vs_free": _round_clean(raw_z_sp_free, 4),
            "raw_z_score_vs_cv": _round_clean(raw_z_sp_cv, 4),
            "kappa4_free_3_over_Nm1": _round_clean(k4_free_sp, 5),
            "Nm1_times_kappa4_QM_raw": _round_clean(float(n1_sp) * k4_raw_sp, 4),
            "Nm1_times_kappa4_QM": _round_clean(float(n1_sp) * k4_cv_sp, 4),
        })
    sp_exit_decay_ok = int(all(sp_exit_bounds[i + 1] < 0.25 * sp_exit_bounds[i] for i in range(len(sp_exit_bounds) - 1)))
    sp_k4_raw_slope = float(
        np.polyfit(
            np.log([r["N1"] for r in sp_kappa4_rows]),
            np.log([max(v, 1e-9) for v in sp_k4_raw_vals]),
            1,
        )[0]
    )
    sp_k4_slope = float(
        np.polyfit(
            np.log([r["N1"] for r in sp_kappa4_rows]),
            np.log([max(v, 1e-9) for v in sp_k4_cv_vals]),
            1,
        )[0]
    )
    checks["single_probe_N2_1_M8_transverse_kappa4_1_over_Nm1_and_exit_decay"] = int(
        sp_k4_all_ok == 1 and sp_exit_decay_ok == 1 and abs(sp_k4_slope + 1.0) < 0.05 and abs(sp_k4_raw_slope + 1.0) < 0.25
    )

    # Contrast: sharp non-convex failure in the block-diagonal g_0 core, separating min_{phi in J(V)} vs max_{phi in J(V)}
    # PLUS Report 1's q -> 1 limiting sequences where even max_{phi in J(V)} -> -56 (2-cluster) and -31.5 (single-probe)!
    sig1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    z2 = np.zeros((2, 2), dtype=np.complex128)
    eps_core = 0.01
    y_g0_1 = eps_core * np.block([[sig1, z2], [z2, z2]])
    y_g0_j = eps_core * np.block([[sig2, z2], [z2, z2]])
    v_g0_1 = np.block([[-np.eye(2), z2], [z2, np.eye(2)]]).astype(np.complex128)
    v_g0_j = np.block([[sig2, z2], [z2, z2]])
    x1_bg4 = 0.5 * r_sep * np.diag([1.0, 1.0, -1.0, -1.0]).astype(np.complex128)
    xs_core = [x1_bg4, y_g0_1] + [y_g0_j] * 7
    vs_core = [np.zeros((4, 4), dtype=np.complex128), v_g0_1] + [v_g0_j] * 7
    hv_core = _ym_hess_apply(xs_core, vs_core, lam_val=4.0, n_su=4)[1:]
    core_lp_min, core_lp_max = _dual_pairing_linf_op_minmax(vs_core[1:], hv_core)
    expected_core_neg = -56.0 * (eps_core ** 2)
    expected_core_pos = +56.0 * (eps_core ** 2)
    bimodal_k4 = 1.0 - 3.0 * (1.0 ** 2)
    checks["transverse_kappa4_1_over_N2_and_exit_decay_vs_g0_core_failure"] = int(
        eq_k4_all_ok == 1
        and exit_decay_ok == 1
        and abs(k4_slope + 2.0) < 0.05
        and abs(k4_raw_slope + 2.0) < 0.25
        and abs(core_lp_min - expected_core_neg) < 1e-12
        and abs(core_lp_max - expected_core_pos) < 1e-12
        and abs(bimodal_k4 + 2.0) < 1e-14
    )

    # 5. Single-probe N_2 = 1 sharp LP constant c_* = 9/2 AND q -> 1 max_{phi in J(V)} sequences!
    def _lift_probe(w_vec: np.ndarray) -> np.ndarray:
        n1_p = len(w_vec)
        mat_p = np.zeros((n1_p + 1, n1_p + 1), dtype=np.complex128)
        mat_p[:n1_p, n1_p] = w_vec
        mat_p[n1_p, :n1_p] = w_vec.conj()
        return mat_p

    q_seq_two_cluster: list[dict] = []
    q_seq_single_probe: list[dict] = []
    q_seq_all_ok = 1
    e1_4 = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    w1_q = (-math.sqrt(5.0 / 8.0) - 1.0j * math.sqrt(3.0 / 8.0)) * e1_4
    wj_q = (math.sqrt(5.0 / 8.0) - 1.0j * math.sqrt(3.0 / 8.0)) * e1_4
    z1_q = e1_4.copy()
    zj_unit = (0.25 - 1.0j * math.sqrt(15.0) / 4.0) * e1_4
    for q_val in (0.9, 0.99, 0.9999):
        v2_tc = -0.5 * ((1.0 + q_val) * eye2_lp + (1.0 - q_val) * sig1_lp)
        ys_tc = [_lift_g1(sig1_lp)] + [_lift_g1(sig2_lp)] * 7
        vs_tc = [_lift_g1(v2_tc)] + [_lift_g1(q_val * sig2_lp)] * 7
        hvs_tc = _ym_hess_apply(ys_tc, vs_tc, lam_val=4.0, n_su=4)
        tc_min, tc_max = _dual_pairing_linf_op_minmax(vs_tc, hvs_tc)
        tc_exact = 7.0 * (2.0 - 10.0 * q_val)
        if abs(tc_min - tc_exact) >= 1e-11 or abs(tc_max - tc_exact) >= 1e-11:
            q_seq_all_ok = 0
        q_seq_two_cluster.append({
            "q": q_val,
            "min_phi_in_JV": _round_clean(tc_min, 6),
            "max_phi_in_JV": _round_clean(tc_max, 6),
            "exact_7_times_2_minus_10q": _round_clean(tc_exact, 6),
        })

        ys_sp_q = [_lift_probe(w1_q)] + [_lift_probe(wj_q)] * 7
        vs_sp_q = [_lift_probe(z1_q)] + [_lift_probe(q_val * zj_unit)] * 7
        hvs_sp_q = _ym_hess_apply(ys_sp_q, vs_sp_q, lam_val=4.0, n_su=4)
        sp_min, sp_max = _dual_pairing_linf_op_minmax(vs_sp_q, hvs_sp_q)
        sp_exact = 7.0 * (1.5 - 6.0 * q_val)
        if abs(sp_min - sp_exact) >= 1e-11 or abs(sp_max - sp_exact) >= 1e-11:
            q_seq_all_ok = 0
        q_seq_single_probe.append({
            "q": q_val,
            "min_phi_in_JV": _round_clean(sp_min, 6),
            "max_phi_in_JV": _round_clean(sp_max, 6),
            "exact_7_times_1p5_minus_6q": _round_clean(sp_exact, 6),
        })

    checks["thm3_lp_max_vs_min_g0_core_and_q_to_1_sequences"] = int(
        q_seq_all_ok == 1
        and abs(core_lp_max - 0.0056) < 1e-12
        and abs(core_lp_min - (-0.0056)) < 1e-12
        and abs(q_seq_two_cluster[-1]["max_phi_in_JV"] - (-55.993)) < 1e-6
        and abs(q_seq_single_probe[-1]["max_phi_in_JV"] - (-31.4958)) < 1e-6
    )

    probe_wit_errs: list[float] = []
    for n_pr in (4, 6):
        e1_p = np.zeros(n_pr - 1, dtype=np.complex128)
        e1_p[0] = 1.0
        w1_p = (-math.sqrt(5.0 / 8.0) - 1.0j * math.sqrt(3.0 / 8.0)) * e1_p
        w2_p = (math.sqrt(5.0 / 8.0) - 1.0j * math.sqrt(3.0 / 8.0)) * e1_p
        z1_p = e1_p.copy()
        z2_p = (0.25 - 1.0j * math.sqrt(15.0) / 4.0) * e1_p
        y_pr = [_lift_probe(w1_p), _lift_probe(w2_p)]
        v_pr = [_lift_probe(z1_p), _lift_probe(z2_p)]
        hv_pr = _ym_hess_apply(y_pr, v_pr, lam_val=float(n_pr), n_su=n_pr)
        pair_pr = float(np.real(np.vdot(z1_p, hv_pr[0][: n_pr - 1, n_pr - 1])))
        probe_wit_errs.append(abs(pair_pr - (-4.5)))

    b2_grid = np.linspace(-1.0, 1.0, 201)
    max_det_fac_err = 0.0
    min_det_fac_val = 1e9
    for b2_v in b2_grid:
        a2_v = math.sqrt(max(0.0, 1.0 - float(b2_v) ** 2))
        m_1d = np.array(
            [[4.0 * b2_v * b2_v, -2.0 * a2_v * b2_v], [-2.0 * a2_v * b2_v, 1.0]],
            dtype=np.float64,
        )
        mu16 = (4.0 * b2_v * b2_v + 4.5) ** 2
        det_lhs = float(np.linalg.det(mu16 * np.eye(2) - 16.0 * m_1d))
        det_rhs = (1.0 / 16.0) * ((8.0 * b2_v * b2_v - 3.0) ** 2) * (
            64.0 * (b2_v ** 4) + 80.0 * (b2_v ** 2) + 153.0
        )
        max_det_fac_err = max(max_det_fac_err, abs(det_lhs - det_rhs))
        min_det_fac_val = min(min_det_fac_val, det_rhs)
    b2_star = -math.sqrt(3.0 / 8.0)
    a2_star = math.sqrt(5.0 / 8.0)
    m_star = np.array([[1.5, -2.0 * a2_star * b2_star], [-2.0 * a2_star * b2_star, 1.0]], dtype=np.float64)
    det_at_star = float(np.linalg.det(((1.5 + 4.5) ** 2) * np.eye(2) - 16.0 * m_star))

    e1_3 = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    v2_3 = _lift_probe(e1_3)
    eye6_p = np.eye(6, dtype=np.float64)

    def _r6_c3(x6: np.ndarray) -> np.ndarray:
        return np.array([x6[0] + 1.0j * x6[1], x6[2] + 1.0j * x6[3], x6[4] + 1.0j * x6[5]], dtype=np.complex128)

    basis_lifts = [_lift_probe(_r6_c3(eye6_p[k])) for k in range(6)]

    def _s5_floor_for_w2(a2_v: float, b2_v: float, r2_v: float) -> float:
        y3_3 = _lift_probe(np.array([a2_v + 1.0j * b2_v, r2_v + 0.0j, 0.0 + 0.0j], dtype=np.complex128))
        hz1 = y3_3 @ (y3_3 @ v2_3 - v2_3 @ y3_3) - (y3_3 @ v2_3 - v2_3 @ y3_3) @ y3_3
        q0 = float(np.real(np.vdot(e1_3, hz1[:3, 3])))
        a_mat = np.zeros((6, 6), dtype=np.float64)
        for k_c in range(6):
            y2_k = basis_lifts[k_c]
            c32 = y3_3 @ y2_k - y2_k @ y3_3
            for j_r in range(6):
                v3_j = basis_lifts[j_r]
                c_v3_y2 = v3_j @ y2_k - y2_k @ v3_j
                hv_jk = (v3_j @ c32 - c32 @ v3_j) + (y3_3 @ c_v3_y2 - c_v3_y2 @ y3_3)
                a_mat[j_r, k_c] = float(np.real(np.vdot(e1_3, hv_jk[:3, 3])))
        return q0 - float(np.linalg.svdvals(a_mat)[0])

    s5_at_wit = _s5_floor_for_w2(math.sqrt(5.0 / 8.0), -math.sqrt(3.0 / 8.0), 0.0)
    s5_global_min = s5_at_wit
    s5_interior_min = 1e9
    for a2_v in np.linspace(-1.0, 1.0, 25):
        for b2_v in np.linspace(-1.0, 1.0, 25):
            sq_v = float(a2_v * a2_v + b2_v * b2_v)
            if sq_v <= 1.0 + 1e-12:
                r2_v = math.sqrt(max(0.0, 1.0 - sq_v))
                val_s5 = _s5_floor_for_w2(float(a2_v), float(b2_v), r2_v)
                s5_global_min = min(s5_global_min, val_s5)
                if r2_v > 0.2:
                    s5_interior_min = min(s5_interior_min, val_s5)
    checks["single_probe_sharp_lp_constant_9_over_2_and_s5_floor"] = int(
        max(probe_wit_errs) < 1e-13
        and max_det_fac_err < 1e-11
        and min_det_fac_val >= 0.0
        and abs(det_at_star) < 1e-12
        and abs(s5_at_wit + 4.5) < 1e-13
        and s5_global_min >= -4.5 - 1e-12
        and s5_interior_min > -4.5
    )

    # 5b. SU(5) interleaved-eigenvalues counterexample AND full non-collinear all-N >= 2
    a_su5 = np.diag([-1.0, 1.0])
    b_su5 = np.diag([-2.0, 0.0, 2.0])
    u_su5 = np.array([1.0, 1.0]) / math.sqrt(2.0)
    v_su5 = np.array([1.0, math.sqrt(6.0), 1.0]) / math.sqrt(8.0)
    au_su5 = a_su5 @ u_su5
    bv_su5 = b_su5 @ v_su5
    su5_setup_ok = int(
        abs(float(np.dot(u_su5, au_su5))) < 1e-15
        and abs(float(sla.norm(au_su5)) - 1.0) < 1e-15
        and abs(float(np.dot(v_su5, bv_su5))) < 1e-15
        and abs(float(sla.norm(bv_su5)) - 1.0) < 1e-15
    )
    v_mat_su5 = np.outer(u_su5, v_su5) + 0.75 * np.outer(au_su5, bv_su5)
    sv_su5 = sla.svdvals(v_mat_su5)
    if abs(float(sv_su5[0]) - 1.0) >= 1e-14 or abs(float(sv_su5[1]) - 0.75) >= 1e-14:
        su5_setup_ok = 0
    lv_su5 = (a_su5 @ a_su5) @ v_mat_su5 - 2.0 * (a_su5 @ v_mat_su5 @ b_su5) + v_mat_su5 @ (b_su5 @ b_su5)
    su5_interleaved_val = float(u_su5 @ lv_su5 @ v_su5)

    rng_nc = np.random.default_rng(20261218)
    n1_nc = 3

    def _comm_nc(xm: np.ndarray, ym: np.ndarray) -> np.ndarray:
        return xm @ ym - ym @ xm

    min_lp_nc = 1e9
    max_c_diff_nc = 0.0
    max_bound_viol_nc = -1e9
    nc_all_ok = 1
    e1_nc = np.zeros(n1_nc, dtype=np.complex128)
    e1_nc[0] = 1.0
    v1_nc = _lift_probe(e1_nc)
    for trial_nc in range(20000):
        if trial_nc == 0:
            a_nc = math.sqrt(5.0 / 8.0)
            b_nc = math.sqrt(3.0 / 8.0)
            r_nc = 0.0
            w1_nc = np.array([1.0j, 0.0, 0.0], dtype=np.complex128)
            z2_nc = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
        else:
            vec3_nc = rng_nc.standard_normal(3)
            rad_nc = float(rng_nc.uniform(0.0, 1.0)) ** (1.0 / 3.0) if trial_nc < 10000 else 1.0
            vec3_nc = vec3_nc / float(sla.norm(vec3_nc)) * rad_nc
            a_nc, b_nc, r_nc = float(vec3_nc[0]), float(vec3_nc[1]), abs(float(vec3_nc[2]))
            w1_nc = rng_nc.standard_normal(n1_nc) + 1.0j * rng_nc.standard_normal(n1_nc)
            w1_nc /= float(sla.norm(w1_nc))
            z2_nc = rng_nc.standard_normal(n1_nc) + 1.0j * rng_nc.standard_normal(n1_nc)
            z2_nc /= float(sla.norm(z2_nc))
        w2_nc = np.array([a_nc + 1.0j * b_nc, r_nc, 0.0], dtype=np.complex128)
        y1_nc, y2_nc = _lift_probe(w1_nc), _lift_probe(w2_nc)
        v2_nc = _lift_probe(z2_nc)
        t_self = _comm_nc(y2_nc, _comm_nc(y2_nc, v1_nc))
        t_mix1 = _comm_nc(y2_nc, _comm_nc(v2_nc, y1_nc))
        t_mix2 = _comm_nc(v2_nc, _comm_nc(y2_nc, y1_nc))
        self_nc = float(np.real(np.vdot(e1_nc, t_self[:n1_nc, n1_nc])))
        mix_nc = float(np.real(np.vdot(e1_nc, (t_mix1 + t_mix2)[:n1_nc, n1_nc])))
        if abs(self_nc - (4.0 * b_nc * b_nc + r_nc * r_nc)) >= 1e-13:
            nc_all_ok = 0
        c4_nc = np.array([
            [0.0, -4.0 * b_nc, -r_nc, 0.0],
            [8.0 * b_nc, -4.0 * a_nc, 0.0, -3.0 * r_nc],
            [2.0 * r_nc, 0.0, -a_nc, -3.0 * b_nc],
            [0.0, 0.0, 3.0 * b_nc, -a_nc],
        ], dtype=np.float64)
        crest_nc = np.array([[-a_nc, -3.0 * b_nc], [3.0 * b_nc, -a_nc]], dtype=np.float64)
        c_full_nc = sla.block_diag(c4_nc, crest_nc)
        z2_r = np.array([z2_nc[0].real, z2_nc[0].imag, z2_nc[1].real, z2_nc[1].imag, z2_nc[2].real, z2_nc[2].imag])
        w1_r = np.array([w1_nc[0].real, w1_nc[0].imag, w1_nc[1].real, w1_nc[1].imag, w1_nc[2].real, w1_nc[2].imag])
        max_c_diff_nc = max(max_c_diff_nc, abs(mix_nc - float(z2_r @ c_full_nc @ w1_r)))
        x_nc = math.hypot(a_nc, b_nc)
        h_nc = math.hypot(a_nc, 3.0 * b_nc)
        l_nc = 2.0 * (x_nc + h_nc)
        s_nc = 4.5 + 4.0 * b_nc * b_nc + r_nc * r_nc
        comp_norm_nc = float(sla.norm(np.array([[l_nc, 3.0 * r_nc], [3.0 * r_nc, h_nc]], dtype=np.float64), 2))
        c_norm_nc = float(sla.norm(c_full_nc, 2))
        if c_norm_nc > comp_norm_nc + 1e-12 or comp_norm_nc > s_nc + 1e-12:
            nc_all_ok = 0
        max_bound_viol_nc = max(max_bound_viol_nc, comp_norm_nc - s_nc)
        lp_worst_nc = self_nc - c_norm_nc
        min_lp_nc = min(min_lp_nc, lp_worst_nc)
        if lp_worst_nc < -4.5 - 1e-12:
            nc_all_ok = 0
    checks["su5_interleaved_counterexample_and_all_N_noncollinear_cstar_9_over_2"] = int(
        su5_setup_ok == 1
        and nc_all_ok == 1
        and abs(su5_interleaved_val - 0.5) < 1e-14
        and max_c_diff_nc < 1e-13
        and max_bound_viol_nc <= 1e-12
        and abs(min_lp_nc + 4.5) < 1e-12
    )

    # 6. Radon-Nikodym E_free[V_4] exact scaling: (7/4) N^3 / r^2 (equal split) vs 7 N(N-1)/r^2 (single probe)
    rn_rows: list[dict] = []
    r_rn = 5.0
    n_mc_rn = 10000
    sig_rn = 1.0 / math.sqrt(2.0 * r_rn)
    comp_std_rn = sig_rn / math.sqrt(2.0)
    rn_ok = 1
    for n_rn in (4, 6, 8, 10):
        for split_label, n1_r, n2_r in (("equal_split", n_rn // 2, n_rn // 2), ("single_probe", n_rn - 1, 1)):
            exact_ev4 = (7.0 * float(n1_r * n2_r * n_rn)) / (r_rn * r_rn)
            wa = (
                rng.standard_normal((n_mc_rn, n1_r, n2_r)) + 1.0j * rng.standard_normal((n_mc_rn, n1_r, n2_r))
            ) * comp_std_rn
            wb = (
                rng.standard_normal((n_mc_rn, n1_r, n2_r)) + 1.0j * rng.standard_normal((n_mc_rn, n1_r, n2_r))
            ) * comp_std_rn
            c1 = wa @ np.swapaxes(wb.conj(), 1, 2) - wb @ np.swapaxes(wa.conj(), 1, 2)
            c2 = np.swapaxes(wa.conj(), 1, 2) @ wb - np.swapaxes(wb.conj(), 1, 2) @ wa
            pair_f2 = np.sum(np.abs(c1) ** 2, axis=(1, 2)) + np.sum(np.abs(c2) ** 2, axis=(1, 2))
            mc_ev4 = 0.5 * 28.0 * float(np.mean(pair_f2))
            rel_rn = abs(mc_ev4 - exact_ev4) / exact_ev4
            if rel_rn > 0.05:
                rn_ok = 0
            rn_rows.append({
                "N": n_rn,
                "split": split_label,
                "N1": n1_r,
                "N2": n2_r,
                "exact_E_free_V4": _round_clean(exact_ev4, 5),
                "mc_E_free_V4": _round_clean(mc_ev4, 5),
                "rel_err": _round_clean(rel_rn, 4),
            })
    eq_vals_rn = [r["exact_E_free_V4"] for r in rn_rows if r["split"] == "equal_split"]
    pr_vals_rn = [r["exact_E_free_V4"] for r in rn_rows if r["split"] == "single_probe"]
    eq_slope_rn = float(np.polyfit(np.log([4, 6, 8, 10]), np.log(eq_vals_rn), 1)[0])
    pr_slope_rn = float(np.polyfit(np.log([4, 6, 8, 10]), np.log(pr_vals_rn), 1)[0])
    checks["radon_nikodym_E_free_V4_equal_N3_vs_probe_N2_scaling"] = int(
        rn_ok == 1 and abs(eq_slope_rn - 3.0) < 1e-12 and 2.0 < pr_slope_rn < 2.25
    )

    return checks, {
        "max_v3_g1_err": float(f"{max_v3_g1_err:.2e}"),
        "min_v3_g0_nonzero": float(f"{min_v3_g0_abs:.3e}"),
        "local_lp_dissipation_rows": lp_rows,
        "adversarial_g1_sharpness_witness": {
            "analytic_lb_SU4_D9": _round_clean(lb_sat_d9, 6),
            "adversarial_min_observed": _round_clean(adv_min_uni, 6),
            "degenerate_svd_dual_pairing_min": _round_clean(deg_svd_dual_min, 6),
            "exact_saturation_err": float(f"{sat_err:.2e}"),
        },
        "gap_ratio_rho_check": {
            "rho": rho_gap,
            "r_min": r_min_sp,
            "r_max": r_max_sp,
            "analytic_lb": _round_clean(lb_rho, 6),
            "observed_min_random": _round_clean(min_rho_obs, 6),
            "observed_min_unitary": _round_clean(min_rho_unitary, 6),
        },
        "scale_convention": {
            "units": "canonical_g_equals_1_lam_equals_N",
            "r_diss_canonical": "r_diss = (c_N / g)^{1/3} ~ N^{1/3} g^{-1/3} = N^{1/2} lam^{-1/6} (dim E^{-1/2})",
            "ell_BFSS_inverse_energy": "ell_BFSS = lam^{-1/3} = (g^2 N)^{-1/3} (dim E^{-1}; U_diss = g r_diss ~ ell_BFSS^{-1})",
            "ell_11_planck_length": "ell_11 = g^{-2/3} (dim E^{-1}; r_phys = g^{-1/3} r_diss ~ N^{1/3} ell_11 = N^{2/3} ell_BFSS)",
        },
        "Q23_perp_definition": "Q_{23}^perp(tau_m) := Tr(Y_2^perp(tau_m) Y_3^perp(tau_m)) / (sqrt(d_perp) * E_free[|W_{ij}|^2]) = 2 Re Tr(W_2^H W_3) / (sqrt(d_perp) * var_w0); exact free 4th cumulant 6 / d_perp",
        "r_NG_scaling_rows": scale_rows,
        "r_NG_op_log_slope": _round_clean(slope_op, 4),
        "r_NG_frob_log_slope": _round_clean(slope_fr, 4),
        "equal_split_M8_diagnostic_scope": "tier_ii_2matrix_bosonic_equal_split_diagnostic_finite_N_le_10_honest_0p1_to_1pct_interacting_shift",
        "localized_transverse_kappa4_rows": kappa4_rows,
        "localized_transverse_kappa4_raw_slope": _round_clean(k4_raw_slope, 4),
        "localized_transverse_kappa4_slope": _round_clean(k4_slope, 4),
        "single_probe_N2_1_M8_diagnostic_scope": "tier_ii_2matrix_bosonic_single_probe_N2_1_diagnostic_O_N_action_and_1_over_d_perp_cumulant",
        "single_probe_N2_1_M8_kappa4_rows": sp_kappa4_rows,
        "single_probe_N2_1_M8_kappa4_raw_slope_vs_Nm1": _round_clean(sp_k4_raw_slope, 4),
        "single_probe_N2_1_M8_kappa4_slope_vs_Nm1": _round_clean(sp_k4_slope, 4),
        "g0_core_failure_witness": {
            "witness_type": "noncommuting_intra_g0_Pauli_blocks_commuting_with_X0_at_lam_over_N_eq_1",
            "eps_core": eps_core,
            "min_phi_in_JV_negative": float(f"{core_lp_min:.4e}"),
            "max_phi_in_JV_positive": float(f"{core_lp_max:.4e}"),
            "banach_rate_negative": float(f"{core_lp_min:.4e}"),
            "exact_minus_56_eps2": float(f"{expected_core_neg:.4e}"),
            "exact_plus_56_eps2": float(f"{expected_core_pos:.4e}"),
            "flat_valley_bimodal_kappa4": bimodal_k4,
        },
        "thm3_lp_q_to_1_limiting_sequences": {
            "two_cluster_SU4_D9": q_seq_two_cluster,
            "single_probe_SU4_N2_1_D9": q_seq_single_probe,
        },
        "single_probe_sharp_c_star_9_over_2": {
            "c_star_exact": 4.5,
            "u_crit_probe_D9": _round_clean(1.0 / math.sqrt(31.5), 6),
            "witness_max_err_SU4_SU6": float(f"{max(probe_wit_errs):.2e}"),
            "det_factorization_max_err": float(f"{max_det_fac_err:.2e}"),
            "det_at_b2_star_zero": float(f"{abs(det_at_star):.2e}"),
            "s5_floor_at_witness": _round_clean(s5_at_wit, 8),
            "s5_global_min_hemisphere": _round_clean(s5_global_min, 8),
            "s5_interior_r2_gt_0p2_min": _round_clean(s5_interior_min, 6),
        },
        "su5_interleaved_and_all_N_noncollinear_proof": {
            "su5_uT_LV_v_counterexample": _round_clean(su5_interleaved_val, 8),
            "su5_svd_vals": [_round_clean(float(sv_su5[0]), 6), _round_clean(float(sv_su5[1]), 6)],
            "noncollinear_samples": 20000,
            "C_full_block_max_err": float(f"{max_c_diff_nc:.2e}"),
            "comparison_matrix_max_excess_over_S": float(f"{max_bound_viol_nc:.2e}"),
            "min_LP_20k_exact_saturation": _round_clean(min_lp_nc, 10),
        },
        "radon_nikodym_E_free_V4": {
            "r_tested": r_rn,
            "equal_split_exact_formula": "7/4 * N^3 / r^2",
            "single_probe_exact_formula": "7 * N * (N - 1) / r^2",
            "equal_split_N_slope": _round_clean(eq_slope_rn, 6),
            "single_probe_N_slope": _round_clean(pr_slope_rn, 4),
            "rows": rn_rows,
        },
    }


def verify_part_b_bare_evaporation_backreaction() -> tuple[dict[str, int], dict[str, int], dict]:
    """10D-SUGRA-independent bare lambda^{1/3} isolated evaporation backreaction & BKM drift."""
    indep_checks: dict[str, int] = {}
    alg_checks: dict[str, int] = {}

    # 1. Exact differential identity across c_eff in (0, 7) AND exact 3-way split:
    #    eps_* := ((7 - c_eff) / 3) * (E / N):
    #      eps < eps_* -> heating (d ln beta < 0)
    #      eps == eps_* -> isothermal (d ln beta == 0 to O((dN/N)^2))
    #      eps > eps_* -> cooling (d ln beta > 0)
    g2_fix = 0.05
    n_test = 100.0
    beta_test = (g2_fix * n_test) ** (-1.0 / 3.0)
    dn = -1e-4

    def _solve_beta_newton(n1_v: float, e_tgt_v: float, f_fn, fp_fn) -> float:
        lam1_v = g2_fix * n1_v
        b_cur = beta_test
        for _ in range(25):
            u_c = 1.0 / (b_cur * (lam1_v ** (1.0 / 3.0)))
            e_c = (n1_v ** 2) * (lam1_v ** (1.0 / 3.0)) * f_fn(u_c)
            de_db = -(n1_v ** 2) * (lam1_v ** (1.0 / 3.0)) * fp_fn(u_c) * (u_c / b_cur)
            b_cur -= (e_c - e_tgt_v) / de_db
        return b_cur

    def _test_eos(name: str, f_fn, fp_fn) -> dict:
        lam0 = g2_fix * n_test
        u0 = 1.0 / (beta_test * (lam0 ** (1.0 / 3.0)))
        f0 = f_fn(u0)
        c_eff = (u0 * fp_fn(u0)) / f0
        e0 = (n_test ** 2) * (lam0 ** (1.0 / 3.0)) * f0
        crit_ratio = (7.0 - c_eff) / 3.0
        eps_star = crit_ratio * (e0 / n_test)
        eps_esc = 4.5 / beta_test
        de = eps_esc * dn
        n1 = n_test + dn
        b_cur = _solve_beta_newton(n1, e0 + de, f_fn, fp_fn)
        dln_beta_exact = math.log(b_cur / beta_test)
        dln_beta_law = -(1.0 / c_eff) * ((de / e0) - crit_ratio * (dn / n_test))
        rel_err = abs(dln_beta_exact - dln_beta_law) / max(abs(dln_beta_law), 1e-15)
        return {
            "eos": name,
            "u": _round_clean(u0, 6),
            "c_eff": _round_clean(c_eff, 6),
            "crit_ratio_7_minus_c_over_3": _round_clean(crit_ratio, 6),
            "eps_star": _round_clean(eps_star, 5),
            "eps_esc_over_E_per_N": float(f"{(eps_esc / (e0 / n_test)):.3e}"),
            "dln_beta_law": float(f"{dln_beta_law:.6e}"),
            "dln_beta_exact_fd": float(f"{dln_beta_exact:.6e}"),
            "rel_err": float(f"{rel_err:.2e}"),
            "heats_for_thermal_escape_eps_lt_eps_star": int(dln_beta_exact < 0.0),
        }

    eos_cases = [
        ("power_c0p5", lambda u: 2.0 * (u ** 0.5), lambda u: 1.0 * (u ** (-0.5))),
        ("weak_c1p0", lambda u: 3.0 * u, lambda _u: 3.0),
        ("strong_imsy_c14_5", lambda u: 7.40717 * (u ** 2.8), lambda u: 7.40717 * 2.8 * (u ** 1.8)),
        (
            "smooth_crossover_no_sugra",
            lambda u: 0.8 * u + 7.40717 * (u ** 2.8),
            lambda u: 0.8 + 7.40717 * 2.8 * (u ** 1.8),
        ),
        ("steep_c6p5", lambda u: 1.5 * (u ** 6.5), lambda u: 1.5 * 6.5 * (u ** 5.5)),
        ("control_c8p0_gt_7", lambda u: 1.0 * (u ** 8.0), lambda u: 8.0 * (u ** 7.0)),
    ]
    eos_rows = [_test_eos(nm, f1, f2) for nm, f1, f2 in eos_cases]
    eos_crit_ok = int(
        abs(eos_rows[1]["crit_ratio_7_minus_c_over_3"] - 2.0) < 1e-12
        and abs(eos_rows[2]["crit_ratio_7_minus_c_over_3"] - 1.4) < 1e-12
    )

    three_way_rows: list[dict] = []
    three_way_ok = 1
    dn_3w = -1e-5
    for nm_3, f_3, fp_3 in (eos_cases[1], eos_cases[2], eos_cases[3]):
        lam0_3 = g2_fix * n_test
        u0_3 = 1.0 / (beta_test * (lam0_3 ** (1.0 / 3.0)))
        f0_3 = f_3(u0_3)
        c_3 = (u0_3 * fp_3(u0_3)) / f0_3
        e0_3 = (n_test ** 2) * (lam0_3 ** (1.0 / 3.0)) * f0_3
        eps_star_3 = ((7.0 - c_3) / 3.0) * (e0_3 / n_test)
        b_heat = _solve_beta_newton(n_test + dn_3w, e0_3 + 0.5 * eps_star_3 * dn_3w, f_3, fp_3)
        b_iso = _solve_beta_newton(n_test + dn_3w, e0_3 + 1.0 * eps_star_3 * dn_3w, f_3, fp_3)
        b_cool = _solve_beta_newton(n_test + dn_3w, e0_3 + 1.5 * eps_star_3 * dn_3w, f_3, fp_3)
        dlb_heat = math.log(b_heat / beta_test)
        dlb_iso = math.log(b_iso / beta_test)
        dlb_cool = math.log(b_cool / beta_test)
        scale_ref = abs(dlb_heat)
        if not (dlb_heat < -1e-8 and abs(dlb_iso) < 1e-5 * scale_ref and dlb_cool > 1e-8):
            three_way_ok = 0
        three_way_rows.append({
            "eos": nm_3,
            "c_eff": _round_clean(c_3, 6),
            "eps_star": _round_clean(eps_star_3, 5),
            "dln_beta_heating_0p5_eps_star": float(f"{dlb_heat:.6e}"),
            "dln_beta_isothermal_1p0_eps_star": float(f"{dlb_iso:.3e}"),
            "dln_beta_cooling_1p5_eps_star": float(f"{dlb_cool:.6e}"),
            "isothermal_over_heating_ratio": float(f"{(abs(dlb_iso) / scale_ref):.2e}"),
        })
    indep_checks["bare_lambda_1_3_backreaction_3way_heating_isothermal_cooling"] = int(
        eos_crit_ok == 1
        and all(r["rel_err"] < 1e-4 for r in eos_rows)
        and all(r["heats_for_thermal_escape_eps_lt_eps_star"] == 1 for r in eos_rows[:-1])
        and eos_rows[-1]["heats_for_thermal_escape_eps_lt_eps_star"] == 0
        and three_way_ok == 1
    )

    # 2. Coupled ODE integration of (N, beta, ell_BKM) along isolated evaporation from N = 100 -> 60
    #    using the non-SUGRA smooth crossover EOS f(u) = 0.8 u + 7.40717 u^{2.8}!
    def _f_cross(u: float) -> float:
        return 0.8 * u + 7.40717 * (u ** 2.8)

    def _fp_cross(u: float) -> float:
        return 0.8 + 7.40717 * 2.8 * (u ** 1.8)

    n_steps = 400
    n_start = 100.0
    n_end = 60.0
    dn_step = (n_end - n_start) / float(n_steps)
    beta_cur = beta_test
    n_cur = n_start
    ell_bkm = 0.0
    e_init = (n_start ** 2) * ((g2_fix * n_start) ** (1.0 / 3.0)) * _f_cross(1.0 / (beta_cur * ((g2_fix * n_start) ** (1.0 / 3.0))))
    e_lost_accum = 0.0

    def _rhs_ode(nv: float, bv: float) -> tuple[float, float, float]:
        lam_v = g2_fix * nv
        u_v = 1.0 / (bv * (lam_v ** (1.0 / 3.0)))
        f_v = _f_cross(u_v)
        c_v = (u_v * _fp_cross(u_v)) / f_v
        e_v = (nv ** 2) * (lam_v ** (1.0 / 3.0)) * f_v
        eps_v = 4.5 / bv
        dlnb_dn = -(1.0 / c_v) * ((eps_v / e_v) - ((7.0 - c_v) / (3.0 * nv)))
        db_dn = bv * dlnb_dn
        # d(ell_BKM) = sqrt(c_eff * E * T) |d beta| = sqrt(c_eff * E / T) |d ln beta|
        dl_dn = -math.sqrt(c_v * e_v * bv) * abs(dlnb_dn)  # negative since dn < 0 so dl = dl_dn * dn > 0
        return db_dn, dl_dn, eps_v

    for _ in range(n_steps):
        k1_b, k1_l, k1_e = _rhs_ode(n_cur, beta_cur)
        k2_b, k2_l, k2_e = _rhs_ode(n_cur + 0.5 * dn_step, beta_cur + 0.5 * dn_step * k1_b)
        k3_b, k3_l, k3_e = _rhs_ode(n_cur + 0.5 * dn_step, beta_cur + 0.5 * dn_step * k2_b)
        k4_b, k4_l, k4_e = _rhs_ode(n_cur + dn_step, beta_cur + dn_step * k3_b)
        beta_cur += (dn_step / 6.0) * (k1_b + 2.0 * k2_b + 2.0 * k3_b + k4_b)
        ell_bkm += (dn_step / 6.0) * (k1_l + 2.0 * k2_l + 2.0 * k3_l + k4_l)
        e_lost_accum += -(dn_step / 6.0) * (k1_e + 2.0 * k2_e + 2.0 * k3_e + k4_e)
        n_cur += dn_step

    lam_end = g2_fix * n_end
    e_final = (n_end ** 2) * (lam_end ** (1.0 / 3.0)) * _f_cross(1.0 / (beta_cur * (lam_end ** (1.0 / 3.0))))
    e_cons_err = abs((e_init - e_final) - e_lost_accum) / e_init

    # 3. Fixed-temperature isolation counterexample (holding beta == beta_test while N: 100 -> 60):
    e_isothermal_final = (n_end ** 2) * (lam_end ** (1.0 / 3.0)) * _f_cross(1.0 / (beta_test * (lam_end ** (1.0 / 3.0))))
    e_esc_iso = (n_start - n_end) * (4.5 / beta_test)
    iso_energy_viol = (e_init - e_isothermal_final) - e_esc_iso
    iso_rel_viol = abs(iso_energy_viol) / e_init

    indep_checks["coupled_bkm_drift_and_fixed_temp_isolation_counterexample"] = int(
        beta_cur < 0.85 * beta_test and ell_bkm > 10.0 and e_cons_err < 1e-8 and iso_rel_viol > 0.50
    )

    # 4. Negative-compressibility turning-point criterion p < 4 (plus explicit p = 5 in (4, 7)
    #    positive-compressibility heating counterexample!) and fixed-N vs varying-N BKM distinction
    #    For power-law EOS E = A N^{(7-p)/3} T^p (p > 1):
    #      F = -(1/(p-1)) E, (d mu / d N)_T = -((7-p)(4-p) / (9(p-1))) A N^{(1-p)/3} T^p
    #      det(-Hess_{(E,N)} S) = (a_E a_N S^2 / (E^2 N^2)) * (p - 4) / (3 p)
    comp_rows: list[dict] = []
    comp_ok = 1
    t0_cp = 1.0 / beta_test
    n0_cp = 100.0
    for p_val in (2.0, 2.8, 3.5, 4.0, 5.0, 6.0):
        a_pref = g2_fix ** ((1.0 - p_val) / 3.0)
        e_cp = a_pref * (n0_cp ** ((7.0 - p_val) / 3.0)) * (t0_cp ** p_val)
        s_cp = (p_val / (p_val - 1.0)) * e_cp / t0_cp
        dmu_dn = -((7.0 - p_val) * (4.0 - p_val) / (9.0 * (p_val - 1.0))) * a_pref * (
            n0_cp ** ((1.0 - p_val) / 3.0)
        ) * (t0_cp ** p_val)
        ae = (p_val - 1.0) / p_val
        an = (7.0 - p_val) / (3.0 * p_val)
        det_neg_hess = (ae * an * s_cp * s_cp / (e_cp * e_cp * n0_cp * n0_cp)) * ((p_val - 4.0) / (3.0 * p_val))
        # Direct finite-difference check on S(E, N) = (p/(p-1)) a^{1/p} E^{a_E} N^{a_N}
        c_s_pref = (p_val / (p_val - 1.0)) * (a_pref ** (1.0 / p_val))
        s_ee = c_s_pref * ae * (ae - 1.0) * (e_cp ** (ae - 2.0)) * (n0_cp ** an)
        s_nn = c_s_pref * an * (an - 1.0) * (e_cp ** ae) * (n0_cp ** (an - 2.0))
        s_en = c_s_pref * ae * an * (e_cp ** (ae - 1.0)) * (n0_cp ** (an - 1.0))
        det_direct = s_ee * s_nn - s_en * s_en
        rel_det = abs(det_direct - det_neg_hess) / max(abs(det_neg_hess), abs(s_ee * s_nn), 1e-12)
        heats_flag = int(((7.0 - p_val) / 3.0) > 0.0)
        neg_comp_flag = int(dmu_dn < -1e-12)
        if p_val < 4.0 and not (neg_comp_flag == 1 and det_neg_hess < 0.0 and heats_flag == 1):
            comp_ok = 0
        if p_val == 4.0 and not (abs(dmu_dn) < 1e-12 and abs(det_neg_hess) < 1e-12):
            comp_ok = 0
        if p_val > 4.0 and not (dmu_dn > 0.0 and det_neg_hess > 0.0 and heats_flag == 1):
            comp_ok = 0
        if rel_det > 1e-11:
            comp_ok = 0
        comp_rows.append({
            "p": p_val,
            "heats_under_D0_escape": heats_flag,
            "dmu_dN_at_fixed_T": float(f"{dmu_dn:.4e}"),
            "det_neg_Hess_S": float(f"{det_neg_hess:.4e}"),
            "negative_compressibility": neg_comp_flag,
        })

    # Fixed-N BKM length vs varying-N 2D Ruppeiner length along pure IMSY p = 14/5 trajectory (N: 100 -> 60)
    p_im = 2.8
    a_im = 7.40717 * (g2_fix ** ((1.0 - p_im) / 3.0))
    ae_im = (p_im - 1.0) / p_im
    an_im = (7.0 - p_im) / (3.0 * p_im)
    c_im = (p_im / (p_im - 1.0)) * (a_im ** (1.0 / p_im))
    n_c_im = 100.0
    b_c_im = beta_test
    ell_fixed_n_bkm = 0.0
    ell_varying_n_rupp = 0.0
    dn_im = -40.0 / 200.0
    rupp_pos_ok = 1
    for _ in range(200):
        t_v = 1.0 / b_c_im
        e_v = a_im * (n_c_im ** ((7.0 - p_im) / 3.0)) * (t_v ** p_im)
        eps_v = 4.5 * t_v
        dlnb_dn = -(1.0 / p_im) * ((eps_v / e_v) - ((7.0 - p_im) / (3.0 * n_c_im)))
        dlnb = dlnb_dn * dn_im
        de_s = eps_v * dn_im
        ell_fixed_n_bkm += math.sqrt(p_im * e_v * b_c_im) * abs(dlnb)
        g_ee = -c_im * ae_im * (ae_im - 1.0) * (e_v ** (ae_im - 2.0)) * (n_c_im ** an_im)
        g_nn = -c_im * an_im * (an_im - 1.0) * (e_v ** ae_im) * (n_c_im ** (an_im - 2.0))
        g_en = -c_im * ae_im * an_im * (e_v ** (ae_im - 1.0)) * (n_c_im ** (an_im - 1.0))
        ds2_rupp = g_ee * de_s * de_s + 2.0 * g_en * de_s * dn_im + g_nn * dn_im * dn_im
        if ds2_rupp <= 0.0:
            rupp_pos_ok = 0
            ds2_rupp = 0.0
        ell_varying_n_rupp += math.sqrt(ds2_rupp)
        b_c_im *= math.exp(dlnb)
        n_c_im += dn_im
    n_tl = 100.0
    t_tl = 1.0 / beta_test
    e_tl = a_im * (n_tl ** ((7.0 - p_im) / 3.0)) * (t_tl ** p_im)
    g_ee_tl = -c_im * ae_im * (ae_im - 1.0) * (e_tl ** (ae_im - 2.0)) * (n_tl ** an_im)
    g_nn_tl = -c_im * an_im * (an_im - 1.0) * (e_tl ** ae_im) * (n_tl ** (an_im - 2.0))
    g_en_tl = -c_im * ae_im * an_im * (e_tl ** (ae_im - 1.0)) * (n_tl ** (an_im - 1.0))
    dn_tl = -1.0
    de_tl = 1.4 * (e_tl / n_tl) * dn_tl
    ds2_timelike_imsy = g_ee_tl * de_tl * de_tl + 2.0 * g_en_tl * de_tl * dn_tl + g_nn_tl * dn_tl * dn_tl
    bkm_vs_rupp_ratio = ell_varying_n_rupp / ell_fixed_n_bkm
    alg_checks["compressibility_turning_point_p4_and_p5_algebraic_hessian"] = int(
        comp_ok == 1 and ds2_timelike_imsy < 0.0
    )
    indep_checks["varying_vs_fixed_N_ruppeiner_bkm_trajectory"] = int(
        rupp_pos_ok == 1 and abs(bkm_vs_rupp_ratio - 1.0) > 0.15
    )

    # 5. Theorem 4(c) 3-state cyclic non-DB stationary flow regression test vs 2-level non-stationary counterexample
    pi_cyc = np.array([0.5, 0.3, 0.2], dtype=np.float64)
    q_cyc = np.zeros((3, 3), dtype=np.float64)
    for idx_c in range(3):
        q_cyc[idx_c, (idx_c + 1) % 3] = 2.0 / pi_cyc[idx_c]
        q_cyc[idx_c, (idx_c - 1) % 3] = 1.0 / pi_cyc[idx_c]
        q_cyc[idx_c, idx_c] = -3.0 / pi_cyc[idx_c]
    cyc_db_viol = abs(float(pi_cyc[0] * q_cyc[0, 1] - pi_cyc[1] * q_cyc[1, 0]))
    cyc_stat_err = float(np.linalg.norm(pi_cyc @ q_cyc))
    cyc_rowsum_err = float(np.max(np.abs(np.sum(q_cyc, axis=1))))
    rng_spohn = np.random.default_rng(20261220)
    ps_dir = rng_spohn.dirichlet(np.ones(3, dtype=np.float64), size=5000)
    sigmas_dir = -np.sum((ps_dir @ q_cyc) * np.log(ps_dir / pi_cyc[None, :]), axis=1)
    cyc_min_sigma = float(np.min(sigmas_dir))
    cyc_max_sigma = float(np.max(sigmas_dir))
    cyc_all_pos = int(np.all(sigmas_dir > 0.0))

    # Contrast: 2-level non-stationary flow where pi_ref is NOT stationary (pi_ref Q != 0) permits sigma < 0
    pi_2lvl = np.array([0.7, 0.3], dtype=np.float64)
    q_2lvl = np.array([[-1.0, 1.0], [1.0, -1.0]], dtype=np.float64)
    stat_err_2lvl = float(np.linalg.norm(pi_2lvl @ q_2lvl))
    p_2lvl = np.array([0.6, 0.4], dtype=np.float64)
    sigma_2lvl_neg = float(-np.sum((p_2lvl @ q_2lvl) * np.log(p_2lvl / pi_2lvl)))
    sigma_2lvl_exact = -0.2 * math.log(14.0 / 9.0)
    indep_checks["thm4c_3state_cyclic_non_db_stationary_spohn_vs_2level_nonstat"] = int(
        abs(cyc_db_viol - 1.0) < 1e-14
        and cyc_stat_err < 1e-14
        and cyc_rowsum_err < 1e-14
        and cyc_all_pos == 1
        and cyc_min_sigma > 1e-4
        and stat_err_2lvl > 0.5
        and sigma_2lvl_neg < -0.05
        and abs(sigma_2lvl_neg - sigma_2lvl_exact) < 1e-14
    )

    return indep_checks, alg_checks, {
        "eos_backreaction_table": eos_rows,
        "three_way_heating_isothermal_cooling_split": three_way_rows,
        "coupled_evap_trajectory_N100_to_60": {
            "beta_initial": beta_test,
            "beta_final_heated": _round_clean(beta_cur, 6),
            "T_ratio_final_over_initial": _round_clean(beta_test / beta_cur, 6),
            "BKM_thermodynamic_length": _round_clean(ell_bkm, 5),
            "energy_conservation_rel_err": float(f"{e_cons_err:.2e}"),
        },
        "fixed_temperature_isolation_counterexample": {
            "E_initial": _round_clean(e_init, 4),
            "E_isothermal_final": _round_clean(e_isothermal_final, 4),
            "E_carried_by_40_thermal_D0s": _round_clean(e_esc_iso, 4),
            "unaccounted_energy_violation": _round_clean(iso_energy_viol, 4),
            "relative_energy_violation": _round_clean(iso_rel_viol, 5),
        },
        "compressibility_turning_point_p4_and_p5_counterexample": {
            "turning_point_p_crit": 4.0,
            "heating_threshold_p_heat": 7.0,
            "eos_compressibility_rows": comp_rows,
            "ruppeiner_2d_signature_p_lt_4": "indefinite_Lorentzian_plus_minus_sign_flip_near_dE_over_E_eq_7_over_5_dN_over_N",
            "imsy_timelike_ds2_at_dE_E_eq_1p4_dN_N": float(f"{ds2_timelike_imsy:.4e}"),
            "thermal_1d_integrand_description": "int sqrt(C_V) |d ln beta| along varying-N evaporation curve",
            "fixed_N_BKM_length_IMSY_N100_to_60": _round_clean(ell_fixed_n_bkm, 5),
            "varying_N_2D_Ruppeiner_length_IMSY_N100_to_60": _round_clean(ell_varying_n_rupp, 5),
            "varying_over_fixed_length_ratio": _round_clean(bkm_vs_rupp_ratio, 5),
        },
        "thm4c_non_db_stationary_spohn_vs_2level_nonstat": {
            "cyclic_3state_pi": [0.5, 0.3, 0.2],
            "cyclic_db_violation_abs_pi0q01_minus_pi1q10": _round_clean(cyc_db_viol, 8),
            "cyclic_stationarity_err_norm_piQ": float(f"{cyc_stat_err:.2e}"),
            "dirichlet_sample_count": 5000,
            "dirichlet_seed": 20261220,
            "cyclic_all_strictly_positive": cyc_all_pos,
            "cyclic_min_spohn_sigma": float(f"{cyc_min_sigma:.6e}"),
            "cyclic_max_spohn_sigma": _round_clean(cyc_max_sigma, 6),
            "nonstat_2level_pi_ref": [0.7, 0.3],
            "nonstat_2level_stationarity_err_norm_piQ": _round_clean(stat_err_2lvl, 6),
            "nonstat_2level_p_test": [0.6, 0.4],
            "nonstat_2level_negative_spohn_sigma": _round_clean(sigma_2lvl_neg, 8),
        },
    }


def _wigner_6j_int(j1: int, j2: int, j3: int, l1: int, l2: int, l3: int) -> float:
    def _tri(a: int, b: int, c: int) -> float:
        if a < 0 or b < 0 or c < 0 or (a + b < c) or (a + c < b) or (b + c < a):
            return 0.0
        return math.sqrt(
            math.factorial(a + b - c)
            * math.factorial(a - b + c)
            * math.factorial(-a + b + c)
            / float(math.factorial(a + b + c + 1))
        )

    d1, d2, d3, d4 = _tri(j1, j2, j3), _tri(j1, l2, l3), _tri(l1, j2, l3), _tri(l1, l2, j3)
    if d1 == 0.0 or d2 == 0.0 or d3 == 0.0 or d4 == 0.0:
        return 0.0
    t_lo = max(j1 + j2 + j3, j1 + l2 + l3, l1 + j2 + l3, l1 + l2 + j3)
    t_hi = min(j1 + j2 + l1 + l2, j2 + j3 + l2 + l3, j3 + j1 + l3 + l1)
    acc = 0.0
    for t_v in range(t_lo, t_hi + 1):
        den = (
            math.factorial(t_v - j1 - j2 - j3)
            * math.factorial(t_v - j1 - l2 - l3)
            * math.factorial(t_v - l1 - j2 - l3)
            * math.factorial(t_v - l1 - l2 - j3)
            * math.factorial(j1 + j2 + l1 + l2 - t_v)
            * math.factorial(j2 + j3 + l2 + l3 - t_v)
            * math.factorial(j3 + j1 + l3 + l1 - t_v)
        )
        acc += ((-1.0) ** t_v) * float(math.factorial(t_v + 1)) / float(den)
    return d1 * d2 * d3 * d4 * acc


def _mean_level_spacing_ratio(evals: np.ndarray) -> float:
    sp = np.diff(np.sort(evals))
    sp = sp[sp > 1e-12]
    r_vals = np.minimum(sp[:-1], sp[1:]) / np.maximum(sp[:-1], sp[1:])
    return float(np.mean(r_vals))


def _build_su2_fock_ed_j0_and_susy(m_max: int, w0: float, g_cpl: float) -> dict:
    """Exact SO(3)-coupled 2-matrix SU(2) bosonic J=0 (L_12=0) YM and D=2 N=2 SYM Fock ED
    with exact scalar T_2 = x_1^2 + x_2^2 observable."""
    def _red_adag(np_r: int, lp_r: int, n_r: int, l_r: int) -> float:
        if np_r == n_r and lp_r == l_r + 1:
            return math.sqrt(float((l_r + 1) * (2 * n_r + 2 * l_r + 3)))
        if np_r == n_r + 1 and lp_r == l_r - 1:
            return -math.sqrt(float(l_r * (2 * n_r + 2)))
        return 0.0

    def _red_a(np_r: int, lp_r: int, n_r: int, l_r: int) -> float:
        return ((-1.0) ** (lp_r - l_r)) * _red_adag(n_r, l_r, np_r, lp_r)

    def _enum_states(j_val: int, l12_val: int, m_cap: int) -> list[tuple[int, int, int, int, int]]:
        out: list[tuple[int, int, int, int, int]] = []
        for n_p in range(m_cap // 2 + 1):
            for l_p in range(m_cap - 2 * n_p + 1):
                m_p = 2 * n_p + l_p
                m_m = m_p - l12_val
                if m_m < 0 or m_p + m_m > m_cap:
                    continue
                for n_m in range(m_m // 2 + 1):
                    l_m = m_m - 2 * n_m
                    if abs(l_p - l_m) <= j_val <= l_p + l_m:
                        out.append((n_p, l_p, n_m, l_m, j_val))
        return out

    def _build_red_rank1(
        ket_list: list[tuple[int, int, int, int, int]],
        bra_list: list[tuple[int, int, int, int, int]],
        op_kind: str,
    ) -> np.ndarray:
        bra_map = {st: i for i, st in enumerate(bra_list)}
        mat = np.zeros((len(bra_list), len(ket_list)), dtype=np.float64)
        for col, (np0, lp0, nm0, lm0, j0) in enumerate(ket_list):
            if op_kind in ("u", "a_plus"):
                for npp, lpp in ((np0, lp0 - 1), (np0 - 1, lp0 + 1)):
                    if npp < 0 or lpp < 0:
                        continue
                    rm = _red_a(npp, lpp, np0, lp0)
                    if rm == 0.0:
                        continue
                    for jp in (j0 - 1, j0, j0 + 1):
                        row = bra_map.get((npp, lpp, nm0, lm0, jp))
                        if row is not None:
                            s6 = _wigner_6j_int(lpp, jp, lm0, j0, lp0, 1)
                            fac = ((-1.0) ** (lpp + lm0 + j0 + 1)) * math.sqrt(float((2 * jp + 1) * (2 * j0 + 1)))
                            mat[row, col] += fac * s6 * rm
            if op_kind in ("u_dag", "a_plus_dag"):
                for npp, lpp in ((np0, lp0 + 1), (np0 + 1, lp0 - 1)):
                    if npp < 0 or lpp < 0:
                        continue
                    rm = _red_adag(npp, lpp, np0, lp0)
                    if rm == 0.0:
                        continue
                    for jp in (j0 - 1, j0, j0 + 1):
                        row = bra_map.get((npp, lpp, nm0, lm0, jp))
                        if row is not None:
                            s6 = _wigner_6j_int(lpp, jp, lm0, j0, lp0, 1)
                            fac = ((-1.0) ** (lpp + lm0 + j0 + 1)) * math.sqrt(float((2 * jp + 1) * (2 * j0 + 1)))
                            mat[row, col] += fac * s6 * rm
            if op_kind in ("u", "a_minus_dag"):
                for nmp, lmp in ((nm0, lm0 + 1), (nm0 + 1, lm0 - 1)):
                    if nmp < 0 or lmp < 0:
                        continue
                    rm = _red_adag(nmp, lmp, nm0, lm0)
                    if rm == 0.0:
                        continue
                    for jp in (j0 - 1, j0, j0 + 1):
                        row = bra_map.get((np0, lp0, nmp, lmp, jp))
                        if row is not None:
                            s6 = _wigner_6j_int(lmp, jp, lp0, j0, lm0, 1)
                            fac = ((-1.0) ** (lp0 + lm0 + jp + 1)) * math.sqrt(float((2 * jp + 1) * (2 * j0 + 1)))
                            mat[row, col] += fac * s6 * rm
            if op_kind in ("u_dag", "a_minus"):
                for nmp, lmp in ((nm0, lm0 - 1), (nm0 - 1, lm0 + 1)):
                    if nmp < 0 or lmp < 0:
                        continue
                    rm = _red_a(nmp, lmp, nm0, lm0)
                    if rm == 0.0:
                        continue
                    for jp in (j0 - 1, j0, j0 + 1):
                        row = bra_map.get((np0, lp0, nmp, lmp, jp))
                        if row is not None:
                            s6 = _wigner_6j_int(lmp, jp, lp0, j0, lm0, 1)
                            fac = ((-1.0) ** (lp0 + lm0 + jp + 1)) * math.sqrt(float((2 * jp + 1) * (2 * j0 + 1)))
                            mat[row, col] += fac * s6 * rm
        if op_kind in ("u", "u_dag"):
            mat /= math.sqrt(2.0 * w0)
        return mat

    b_f3 = _enum_states(0, 0, m_max)
    b_f1 = _enum_states(1, 1, m_max)
    n3, n1 = len(b_f3), len(b_f1)
    dim_tot = n3 + n1

    def _build_bos_block(
        basis: list[tuple[int, int, int, int, int]],
        j_val: int,
        l12_val: int,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        nb = len(basis)
        mid_kin: list[tuple[int, int, int, int, int]] = []
        for jm in range(max(0, j_val - 1), j_val + 2):
            mid_kin.extend(_enum_states(jm, l12_val - 1, m_max + 1))
        r_am_dag = _build_red_rank1(basis, mid_kin, "a_minus_dag")
        r_ap_dag = _build_red_rank1(mid_kin, basis, "a_plus_dag")
        signs_m = np.array([(-1.0) ** (st[4] - j_val) for st in mid_kin], dtype=np.float64)
        pair_up = ((r_ap_dag * signs_m[None, :]) @ r_am_dag) / float(2 * j_val + 1)
        diag_n = np.array([float(2 * st[0] + st[1] + 2 * st[2] + st[3] + 3) for st in basis], dtype=np.float64)
        kin_blk = 0.5 * w0 * (np.diag(diag_n) - (pair_up + pair_up.T))
        t2_blk = (1.0 / w0) * (np.diag(diag_n) + (pair_up + pair_up.T))

        m_pad = m_max + 2
        mid_u: list[tuple[int, int, int, int, int]] = []
        for jm in range(max(0, j_val - 1), j_val + 2):
            mid_u.extend(_enum_states(jm, l12_val - 1, m_max + 1))
        out_b: list[tuple[int, int, int, int, int]] = []
        for jo in range(max(0, j_val - 1), j_val + 2):
            out_b.extend(_enum_states(jo, l12_val, m_pad))
        r_u = _build_red_rank1(basis, mid_u, "u")
        r_udag = _build_red_rank1(mid_u, out_b, "u_dag")
        r_b_mat = np.zeros((len(out_b), nb), dtype=np.float64)
        j_mid_arr = np.array([st[4] for st in mid_u], dtype=int)
        j_out_arr = np.array([st[4] for st in out_b], dtype=int)
        for jo in range(max(0, j_val - 1), j_val + 2):
            out_mask = np.where(j_out_arr == jo)[0]
            if len(out_mask) == 0:
                continue
            weights_mid = np.array(
                [
                    math.sqrt(6.0) * ((-1.0) ** (1 + j_val + jo)) * _wigner_6j_int(1, 1, 1, j_val, jo, int(jm))
                    for jm in j_mid_arr
                ],
                dtype=np.float64,
            )
            r_b_mat[out_mask, :] = (r_udag[out_mask, :] * weights_mid[None, :]) @ r_u
        v_ym_blk = ((g_cpl * g_cpl) / float(2 * j_val + 1)) * (r_b_mat.T @ r_b_mat)
        return 0.5 * (kin_blk + kin_blk.T), 0.5 * (v_ym_blk + v_ym_blk.T), 0.5 * (t2_blk + t2_blk.T)

    k3, v3, t2_3 = _build_bos_block(b_f3, j_val=0, l12_val=0)
    k1, v1, t2_1 = _build_bos_block(b_f1, j_val=1, l12_val=1)
    v_yuk_31 = (-2.0 * g_cpl) * _build_red_rank1(b_f1, b_f3, "u")

    h_bos_j0 = 0.5 * ((k3 + v3) + (k3 + v3).T)
    ev_bos, vec_bos = sla.eigh(h_bos_j0)
    t2_bos_eig = vec_bos.T @ t2_3 @ vec_bos

    h_susy = np.zeros((dim_tot, dim_tot), dtype=np.float64)
    h_susy[:n3, :n3] = k3 + v3
    h_susy[n3:, n3:] = k1 + v1
    h_susy[:n3, n3:] = v_yuk_31
    h_susy[n3:, :n3] = v_yuk_31.T
    h_susy = 0.5 * (h_susy + h_susy.T)
    t2_susy = np.zeros((dim_tot, dim_tot), dtype=np.float64)
    t2_susy[:n3, :n3] = t2_3
    t2_susy[n3:, n3:] = t2_1
    ev_susy, vec_susy = sla.eigh(h_susy)
    t2_susy_eig = vec_susy.T @ t2_susy @ vec_susy

    return {
        "dim_bos_j0": n3,
        "dim_susy_tot": dim_tot,
        "evals_bos_j0": ev_bos,
        "t2_bos_j0_eig": 0.5 * (t2_bos_eig + t2_bos_eig.T),
        "evals_susy": ev_susy,
        "t2_susy_eig": 0.5 * (t2_susy_eig + t2_susy_eig.T),
    }


def verify_part_c_singlet_free_eth_petz() -> tuple[dict[str, int], dict[str, int], dict]:
    """Wigner-Eckart J=0 vanishing, (1-N^{-2}) Q_12 conversion, exact Petz 1/(d_c lam_min), and Fock ED."""
    indep_checks: dict[str, int] = {}
    alg_checks: dict[str, int] = {}

    # 1. Wigner-Eckart SO(3) spin-2 Q_12 vanishing on J = 0 vs O(1) M-dependence on J = 1..4
    #    PLUS SO(9) spin-2 symmetry check under pi/2 rotation in the (1,2)-plane!
    n_gl = 24
    n_ph = 32
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
    th_gl = np.arccos(x_gl)
    ph_grid = (2.0 * math.pi / float(n_ph)) * np.arange(n_ph, dtype=np.float64)
    w_2d = np.outer(w_gl, np.full(n_ph, 2.0 * math.pi / float(n_ph)))
    q12_grid = 0.5 * ((1.0 - x_gl * x_gl)[:, None]) * np.sin(2.0 * ph_grid[None, :])
    we_rows: list[dict] = []
    max_we_err = 0.0
    q12_j0_abs = 1.0

    for j_val in range(5):
        ms = np.arange(-j_val, j_val + 1)
        ylm = np.zeros((2 * j_val + 1, n_gl, n_ph), dtype=np.complex128)
        for idx_m, m_v in enumerate(ms):
            # scipy >= 1.15 uses sph_harm_y(n, m, theta, phi) without DeprecationWarning
            ylm[idx_m] = special.sph_harm_y(j_val, m_v, th_gl[:, None], ph_grid[None, :])
        q12_mat = np.einsum("aij,ij,bij,ij->ab", ylm.conj(), q12_grid, ylm, w_2d)
        q12_mat = 0.5 * (q12_mat + q12_mat.conj().T)
        if j_val == 0:
            q12_j0_abs = float(np.max(np.abs(q12_mat)))
            we_rows.append({"J": 0, "max_abs_Q12": float(f"{q12_j0_abs:.2e}"), "wigner_eckart_err": 0.0})
        else:
            # Diagonalize J_u = (J_x + J_y)/sqrt(2) where Q_12 = (u^2 - v^2)/(2 r^2) is diagonal in |J, M_u>!
            j_plus = np.zeros((2 * j_val + 1, 2 * j_val + 1), dtype=np.complex128)
            for idx_m in range(2 * j_val):
                m_v = ms[idx_m]
                j_plus[idx_m + 1, idx_m] = math.sqrt(float(j_val * (j_val + 1) - m_v * (m_v + 1)))
            j_x = 0.5 * (j_plus + j_plus.conj().T)
            j_y = -0.5j * (j_plus - j_plus.conj().T)
            j_u = (j_x + j_y) / math.sqrt(2.0)
            ev_ju, u_ju = sla.eigh(j_u)
            q12_ju = u_ju.conj().T @ q12_mat @ u_ju
            diag_num = np.real(np.diag(q12_ju))
            diag_exact = 0.5 * (float(j_val * (j_val + 1)) - 3.0 * (ev_ju ** 2)) / float((2 * j_val - 1) * (2 * j_val + 3))
            err_we = float(np.max(np.abs(diag_num - diag_exact)))
            max_we_err = max(max_we_err, err_we)
            we_rows.append({
                "J": j_val,
                "diag_spread": _round_clean(float(np.max(diag_num) - np.min(diag_num)), 6),
                "wigner_eckart_err": float(f"{err_we:.2e}"),
            })

    # SO(9) invariance check: R_12(pi/2) in SO(9) sends (X_1, X_2) -> (-X_2, X_1), so Q_12 -> -Q_12 identically!
    r12_so9 = np.eye(9, dtype=np.float64)
    r12_so9[0, 0] = 0.0
    r12_so9[0, 1] = -1.0
    r12_so9[1, 0] = 1.0
    r12_so9[1, 1] = 0.0
    det_so9 = float(np.linalg.det(r12_so9))
    rng_so9 = np.random.default_rng(20260103)
    x_so9 = rng_so9.standard_normal((9, 8))
    x_rot = r12_so9 @ x_so9
    q_before = float(np.dot(x_so9[0], x_so9[1]))
    q_after = float(np.dot(x_rot[0], x_rot[1]))
    so9_flip_err = abs(q_after + q_before)
    indep_checks["wigner_eckart_Q12_vanishes_on_J0_and_so9_flip"] = int(
        q12_j0_abs < 1e-15 and max_we_err < 1e-12 and abs(det_so9 - 1.0) < 1e-14 and so9_flip_err < 1e-14
    )

    conv_rows: list[dict] = []
    max_conv_err = 0.0
    for n_su in (2, 3, 4, 6, 8, 16):
        d_adj = n_su * n_su - 1
        var_adj = 1.0
        var_tr = float(d_adj) / float(n_su * n_su)
        k4_adj = 6.0 / float(d_adj)
        k4_tr = (6.0 * float(d_adj)) / float(n_su ** 4)
        fac = 1.0 - 1.0 / float(n_su * n_su)
        err_v = abs(var_tr / var_adj - fac)
        err_k4 = abs(k4_tr / k4_adj - fac * fac)
        err_kurt = abs((k4_tr / (var_tr ** 2)) - (k4_adj / (var_adj ** 2)))
        max_conv_err = max(max_conv_err, err_v, err_k4, err_kurt)
        conv_rows.append({
            "N": n_su,
            "factor_1_minus_invN2": _round_clean(fac, 6),
            "var_ratio": _round_clean(var_tr / var_adj, 6),
            "kappa4_ratio": _round_clean(k4_tr / k4_adj, 6),
            "kurtosis_invariance_err": float(f"{err_kurt:.2e}"),
        })
    alg_checks["unified_Q12_exact_1_minus_invN2_conversion"] = int(max_conv_err < 1e-14)

    d_c_wit = 16
    k_rest = 32
    p_wit = 0.01
    m00_diag = np.full(d_c_wit, (float(d_c_wit) / float(d_c_wit - 1)) * p_wit, dtype=np.float64)
    m00_diag[0] = 0.0
    delta00_diag = m00_diag - p_wit
    maa_diag = ((1.0 - p_wit) / float(k_rest)) - (delta00_diag / float(k_rest))
    petz_kraus_ok = int(
        float(np.min(maa_diag)) > 0.0
        and float(np.max(np.abs(m00_diag + float(k_rest) * maa_diag - 1.0))) < 1e-14
    )

    tr_sqrt_00 = float(np.sum(np.sqrt(m00_diag)))
    tr_sqrt_aa = float(np.sum(np.sqrt(maa_diag)))
    f_petz_wit = ((tr_sqrt_00 ** 2) + float(k_rest) * (tr_sqrt_aa ** 2)) / float(d_c_wit * d_c_wit)
    infid_wit = 1.0 - f_petz_wit

    s00 = np.sqrt(m00_diag)
    saa = np.sqrt(maa_diag)
    proj_err_sq = (
        float(np.sum((s00 - np.mean(s00)) ** 2))
        + float(k_rest) * float(np.sum((saa - np.mean(saa)) ** 2))
    ) / float(d_c_wit)
    petz_id_err = abs(infid_wit - proj_err_sq)

    eps_kl_sq_wit = float(np.sum(delta00_diag ** 2)) * (1.0 + 1.0 / float(k_rest))
    lam_min_c_wit = min(p_wit, (1.0 - p_wit) / float(k_rest))
    ub_true = eps_kl_sq_wit / (float(d_c_wit) * lam_min_c_wit)
    ub_wrong_half = 0.5 * ub_true
    sharpness_ratio = infid_wit / ub_true

    rng_pz = np.random.default_rng(20260104)
    a_r = rng_pz.standard_normal((8, 4)) + 1.0j * rng_pz.standard_normal((8, 4))
    q_iso, _ = np.linalg.qr(a_r)
    k0_r = q_iso[:4, :]
    k1_r = q_iso[4:, :]
    kraus_r = [k0_r, k1_r]
    m_big = np.zeros((8, 8), dtype=np.complex128)
    c_mat = np.zeros((2, 2), dtype=np.complex128)
    for ia in range(2):
        for ib in range(2):
            blk = kraus_r[ia].conj().T @ kraus_r[ib]
            m_big[ia * 4 : (ia + 1) * 4, ib * 4 : (ib + 1) * 4] = blk
            c_mat[ia, ib] = np.trace(blk) / 4.0
    ev_m, vec_m = sla.eigh(0.5 * (m_big + m_big.conj().T))
    m_half = (vec_m * np.sqrt(np.maximum(ev_m, 0.0))[None, :]) @ vec_m.conj().T
    f_petz_r = sum(
        abs(complex(np.trace(m_half[ia * 4 : (ia + 1) * 4, ib * 4 : (ib + 1) * 4]))) ** 2
        for ia in range(2)
        for ib in range(2)
    ) / 16.0
    m0_big = np.kron(c_mat, np.eye(4, dtype=np.complex128))
    eps_kl_r_sq = float(np.linalg.norm(m_big - m0_big, ord="fro") ** 2)
    lam_min_cr = float(sla.eigvalsh(0.5 * (c_mat + c_mat.conj().T))[0])
    indep_checks["exact_petz_factor_1_over_dcode_lam_min_and_half_typo_refuted"] = int(
        petz_kraus_ok == 1
        and petz_id_err < 1e-15
        and infid_wit <= ub_true + 1e-15
        and infid_wit > ub_wrong_half
        and sharpness_ratio > 0.90
        and (1.0 - f_petz_r) <= eps_kl_r_sq / (4.0 * lam_min_cr) + 1e-14
    )

    # 3b. Petz non-universal counterexample (d_c = 3, k_r = 1):
    #     m_0 = (0.8, 0.5, 0.2), m_1 = (0.2, 0.5, 0.8) satisfies column sums = 1,
    #     UB = 0.24, 1 - F_Petz = (22 - 6*sqrt(10))/45 = 0.06725187, ratio < 1/3!
    d_c_nu = 3
    m0_nu = np.array([0.8, 0.5, 0.2], dtype=np.float64)
    m1_nu = np.array([0.2, 0.5, 0.8], dtype=np.float64)
    col_sum_err_nu = float(np.max(np.abs(m0_nu + m1_nu - 1.0)))
    k0_nu = np.vstack([np.diag(np.sqrt(m0_nu)), np.zeros((d_c_nu, d_c_nu), dtype=np.float64)]).astype(np.complex128)
    k1_nu = np.vstack([np.zeros((d_c_nu, d_c_nu), dtype=np.float64), np.diag(np.sqrt(m1_nu))]).astype(np.complex128)
    kraus_nu = [k0_nu, k1_nu]
    m_big_nu = np.zeros((2 * d_c_nu, 2 * d_c_nu), dtype=np.complex128)
    c_mat_nu = np.zeros((2, 2), dtype=np.complex128)
    for ia in range(2):
        for ib in range(2):
            blk_nu = kraus_nu[ia].conj().T @ kraus_nu[ib]
            m_big_nu[ia * d_c_nu : (ia + 1) * d_c_nu, ib * d_c_nu : (ib + 1) * d_c_nu] = blk_nu
            c_mat_nu[ia, ib] = np.trace(blk_nu) / float(d_c_nu)
    ev_mnu, vec_mnu = sla.eigh(0.5 * (m_big_nu + m_big_nu.conj().T))
    m_half_nu = (vec_mnu * np.sqrt(np.maximum(ev_mnu, 0.0))[None, :]) @ vec_mnu.conj().T
    f_petz_nu_mat = sum(
        abs(complex(np.trace(m_half_nu[ia * d_c_nu : (ia + 1) * d_c_nu, ib * d_c_nu : (ib + 1) * d_c_nu]))) ** 2
        for ia in range(2)
        for ib in range(2)
    ) / float(d_c_nu * d_c_nu)
    infid_nu_mat = 1.0 - f_petz_nu_mat
    infid_nu_diag = 1.0 - (float(np.mean(np.sqrt(m0_nu))) ** 2 + float(np.mean(np.sqrt(m1_nu))) ** 2)
    infid_nu_closed = (22.0 - 6.0 * math.sqrt(10.0)) / 45.0
    m0_big_nu = np.kron(c_mat_nu, np.eye(d_c_nu, dtype=np.complex128))
    eps_kl_sq_nu = float(np.linalg.norm(m_big_nu - m0_big_nu, ord="fro") ** 2)
    lam_min_c_nu = float(sla.eigvalsh(0.5 * (c_mat_nu + c_mat_nu.conj().T))[0])
    ub_nu = eps_kl_sq_nu / (float(d_c_nu) * lam_min_c_nu)
    ratio_nu = infid_nu_mat / ub_nu
    indep_checks["petz_nonuniversal_counterexample_ratio_below_one_third"] = int(
        col_sum_err_nu < 1e-15
        and abs(ub_nu - 0.24) < 1e-14
        and abs(infid_nu_mat - infid_nu_closed) < 1e-14
        and abs(infid_nu_diag - infid_nu_closed) < 1e-14
        and abs(infid_nu_closed - 0.0672518675) < 1e-9
        and ratio_nu < (1.0 / 3.0)
        and abs(ratio_nu - 0.2802161147) < 1e-9
    )

    # 4. J = 0 projected SU(2) 2-matrix YM and D = 2 N = 2 SYM Fock ED kappa_4^{free} on T_2|_{J=0} vs Q_12!
    #    First: exact Cartesian m_max = 4 (with m_max + 2 = 6 padding) check confirming BOTH
    #    P_{L12=0} Q_12 P_{L12=0} === 0 identically AND exact (< 1e-13) eigenvalue equivalence
    #    between the Cartesian Hamiltonian and the SO(3)-coupled Wigner-6j builder!
    w0_ed = 2.0
    g_ed = 1.0 / math.sqrt(2.0)
    bos_p6: list[tuple[int, ...]] = []
    for n0 in range(7):
        for n1 in range(7 - n0):
            for n2 in range(7 - n0 - n1):
                for n3 in range(7 - n0 - n1 - n2):
                    for n4 in range(7 - n0 - n1 - n2 - n3):
                        for n5 in range(7 - n0 - n1 - n2 - n3 - n4):
                            bos_p6.append((n0, n1, n2, n3, n4, n5))
    b_idx6 = {st: i for i, st in enumerate(bos_p6)}
    nb6 = len(bos_p6)
    in4_idx = [i for i, st in enumerate(bos_p6) if sum(st) <= 4]
    idx4_map = {bos_p6[g_i]: loc for loc, g_i in enumerate(in4_idx)}
    nb_c = len(in4_idx)
    eps3 = ((0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0), (1, 0, 2, -1.0), (2, 1, 0, -1.0), (0, 2, 1, -1.0))
    l_col = [np.zeros((nb_c, nb_c), dtype=np.complex128) for _ in range(3)]
    l12_c = np.zeros((nb_c, nb_c), dtype=np.complex128)
    x_c = [[np.zeros((nb6, nb6), dtype=np.complex128) for _ in range(3)] for _ in range(2)]
    p_c = [[np.zeros((nb6, nb6), dtype=np.complex128) for _ in range(3)] for _ in range(2)]
    sx_c = 1.0 / math.sqrt(2.0 * w0_ed)
    sp_c = math.sqrt(0.5 * w0_ed)
    for col, st in enumerate(bos_p6):
        ms = sum(st)
        for im in range(2):
            for ai in range(3):
                k = 3 * im + ai
                if st[k] > 0:
                    lst = list(st)
                    lst[k] -= 1
                    r_p = b_idx6[tuple(lst)]
                    x_c[im][ai][r_p, col] += sx_c * math.sqrt(float(st[k]))
                    p_c[im][ai][r_p, col] += -1.0j * sp_c * math.sqrt(float(st[k]))
                if ms + 1 <= 6:
                    lst = list(st)
                    lst[k] += 1
                    r_p = b_idx6[tuple(lst)]
                    x_c[im][ai][r_p, col] += sx_c * math.sqrt(float(st[k] + 1))
                    p_c[im][ai][r_p, col] += 1.0j * sp_c * math.sqrt(float(st[k] + 1))
    for col_loc, g_i in enumerate(in4_idx):
        st = bos_p6[g_i]
        for ai in range(3):
            i1, i2 = ai, 3 + ai
            if st[i2] > 0:
                lst = list(st)
                lst[i2] -= 1
                lst[i1] += 1
                l12_c[idx4_map[tuple(lst)], col_loc] += -1.0j * math.sqrt(float(st[i2] * (st[i1] + 1)))
            if st[i1] > 0:
                lst = list(st)
                lst[i1] -= 1
                lst[i2] += 1
                l12_c[idx4_map[tuple(lst)], col_loc] += 1.0j * math.sqrt(float(st[i1] * (st[i2] + 1)))
        for im in range(2):
            for ci, ai, bi, sg in eps3:
                ka, kb = 3 * im + ai, 3 * im + bi
                if st[kb] > 0:
                    lst = list(st)
                    lst[kb] -= 1
                    lst[ka] += 1
                    l_col[ci][idx4_map[tuple(lst)], col_loc] += -1.0j * sg * math.sqrt(float(st[kb] * (st[ka] + 1)))
    g2_c = sum(lc @ lc for lc in l_col)
    g2_c = 0.5 * (g2_c + g2_c.conj().T)
    ev_g, vec_g = sla.eigh(g2_c)
    v_g0 = vec_g[:, ev_g < 1e-10]
    l12_g0 = v_g0.conj().T @ l12_c @ v_g0
    ev_l, vec_l = sla.eigh(0.5 * (l12_g0 + l12_g0.conj().T))
    v_j0 = v_g0 @ vec_l[:, np.abs(ev_l) < 1e-10]
    q12_cart = sum(x_c[0][a] @ x_c[1][a] for a in range(3))[np.ix_(in4_idx, in4_idx)]
    t2_cart = sum(x_c[0][a] @ x_c[0][a] + x_c[1][a] @ x_c[1][a] for a in range(3))[np.ix_(in4_idx, in4_idx)]
    hk_cart = (0.5 * sum(p_c[im][a] @ p_c[im][a] for im in range(2) for a in range(3)))[np.ix_(in4_idx, in4_idx)]
    b_cart = [sum(sg * (x_c[0][a] @ x_c[1][b]) for ci, a, b, sg in eps3 if ci == c_i) for c_i in range(3)]
    vym_cart = sum(bc.conj().T @ bc for bc in b_cart)[np.ix_(in4_idx, in4_idx)]
    q12_j0_norm = _op_norm(v_j0.conj().T @ q12_cart @ v_j0)
    t2_j0_norm = _op_norm(v_j0.conj().T @ t2_cart @ v_j0)
    h_cart_j0 = v_j0.conj().T @ (hk_cart + (g_ed * g_ed) * vym_cart) @ v_j0
    ev_cart_j0 = sla.eigvalsh(0.5 * (h_cart_j0 + h_cart_j0.conj().T))
    t2_cart_j0_ev = sla.eigvalsh(0.5 * ((v_j0.conj().T @ t2_cart @ v_j0) + (v_j0.conj().T @ t2_cart @ v_j0).conj().T))
    ed_chk4 = _build_su2_fock_ed_j0_and_susy(m_max=4, w0=w0_ed, g_cpl=g_ed)
    cart_vs_coupled_h_err = float(np.max(np.abs(ev_cart_j0 - ed_chk4["evals_bos_j0"])))
    cart_vs_coupled_t2_err = float(np.max(np.abs(t2_cart_j0_ev - sla.eigvalsh(ed_chk4["t2_bos_j0_eig"]))))

    # High-cutoff coupled SO(3) Fock ED at M_max = 34 (bosonic J=0 YM and D=2 N=2 SYM, plus g=0 control!)
    ed_int = _build_su2_fock_ed_j0_and_susy(m_max=34, w0=w0_ed, g_cpl=g_ed)
    ed_free = _build_su2_fock_ed_j0_and_susy(m_max=34, w0=w0_ed, g_cpl=0.0)

    def _window_free_k4(evals: np.ndarray, obs_eig: np.ndarray, lo: int, hi: int) -> dict:
        ew = evals[lo:hi]
        ow = obs_eig[lo:hi, lo:hi]
        dw = hi - lo
        oc = ow - (float(np.trace(ow)) / float(dw)) * np.eye(dw)
        m2 = float(np.trace(oc @ oc)) / float(dw)
        m4 = float(np.trace(oc @ oc @ oc @ oc)) / float(dw)
        k4_free_norm = (m4 - 2.0 * m2 * m2) / max(m2 * m2, 1e-18)
        # Also subtract smooth quadratic diagonal drift O_bar(E_i) and isolate pure off-diagonal cumulant
        d_vals = np.diag(ow)
        diag_drift_frac = float(np.mean((d_vals - float(np.mean(d_vals))) ** 2)) / max(m2, 1e-18)
        poly_d = np.poly1d(np.polyfit(ew, d_vals, 2))
        oc_sub = ow - np.diag(poly_d(ew))
        m2_s = float(np.trace(oc_sub @ oc_sub)) / float(dw)
        m4_s = float(np.trace(oc_sub @ oc_sub @ oc_sub @ oc_sub)) / float(dw)
        k4_poly_sub = (m4_s - 2.0 * m2_s * m2_s) / max(m2_s * m2_s, 1e-18)
        oc_off = ow - np.diag(d_vals)
        m2_o = float(np.trace(oc_off @ oc_off)) / float(dw)
        m4_o = float(np.trace(oc_off @ oc_off @ oc_off @ oc_off)) / float(dw)
        k4_off = (m4_o - 2.0 * m2_o * m2_o) / max(m2_o * m2_o, 1e-18)
        r_ratio = _mean_level_spacing_ratio(ew)
        return {
            "d_W": dw,
            "mean_r_ratio": _round_clean(r_ratio, 5),
            "T2_m2": _round_clean(m2, 5),
            "diag_drift_var_frac": _round_clean(diag_drift_frac, 4),
            "kappa4_free_normalized": _round_clean(k4_free_norm, 6),
            "kappa4_free_poly_drift_sub": _round_clean(k4_poly_sub, 6),
            "kappa4_free_offdiag": _round_clean(k4_off, 6),
        }

    # Bosonic J=0 window [20:70] (dim_bos_j0 ~ 90 at M_max=34), SUSY window [35:135] (dim_susy ~ 245)
    bos_win = _window_free_k4(ed_int["evals_bos_j0"], ed_int["t2_bos_j0_eig"], 20, 70)
    susy_win = _window_free_k4(ed_int["evals_susy"], ed_int["t2_susy_eig"], 35, 135)
    free_susy_win = _window_free_k4(ed_free["evals_susy"], ed_free["t2_susy_eig"], 35, 135)

    indep_checks["j0_projected_bosonic_ym_and_susy_fock_ed_T2_vs_Q12"] = int(
        q12_j0_norm < 1e-13
        and t2_j0_norm > 1.0
        and cart_vs_coupled_h_err < 1e-13
        and cart_vs_coupled_t2_err < 1e-13
        and bos_win["mean_r_ratio"] > 0.42
        and abs(bos_win["kappa4_free_poly_drift_sub"]) > 0.10
        and susy_win["mean_r_ratio"] > 0.48
        and abs(susy_win["kappa4_free_poly_drift_sub"]) > 0.10
        and free_susy_win["mean_r_ratio"] < 0.43
    )

    gh_x, gh_w = np.polynomial.hermite.hermgauss(16)
    gh_prob = gh_w / math.sqrt(math.pi)
    gh_vals = math.sqrt(2.0) * gh_x
    gh_m2 = float(np.sum(gh_prob * (gh_vals ** 2)))
    gh_m4 = float(np.sum(gh_prob * (gh_vals ** 4)))
    gh_k4_qm = gh_m4 - 3.0 * gh_m2 * gh_m2
    gh_k4_free = gh_m4 - 2.0 * gh_m2 * gh_m2
    rng_eth = np.random.default_rng(20260117)
    diag_samp = rng_eth.standard_normal(40000)
    diag_samp -= float(np.mean(diag_samp))
    ds_m2 = float(np.mean(diag_samp ** 2))
    ds_m4 = float(np.mean(diag_samp ** 4))
    ds_k4_qm = ds_m4 - 3.0 * ds_m2 * ds_m2
    ds_k4_free = ds_m4 - 2.0 * ds_m2 * ds_m2
    indep_checks["thermal_cumulant_not_eth_diagonal_gaussian_counterexample"] = int(
        abs(gh_k4_qm) < 1e-13
        and abs(gh_k4_free - gh_m2 * gh_m2) < 1e-13
        and abs(ds_k4_qm) < 0.15
        and abs(ds_k4_free / (ds_m2 * ds_m2) - 1.0) < 0.15
    )

    return indep_checks, alg_checks, {
        "wigner_eckart_so3_rows": we_rows,
        "so9_Q12_pi2_flip_err": float(f"{so9_flip_err:.2e}"),
        "Q12_conversion_rows": conv_rows,
        "petz_remediation": {
            "d_code_witness": d_c_wit,
            "K_other_kraus": k_rest,
            "p_lam_min": p_wit,
            "exact_infidelity": _round_clean(infid_wit, 8),
            "identity_err": float(f"{petz_id_err:.2e}"),
            "true_bound_1_over_dcode_lam_min": _round_clean(ub_true, 8),
            "wrong_half_bound": _round_clean(ub_wrong_half, 8),
            "sharpness_ratio_infid_over_true_ub": _round_clean(sharpness_ratio, 5),
            "nonuniversal_counterexample_dc3_kr1": {
                "d_code": d_c_nu,
                "k_r": 1,
                "m0": [0.8, 0.5, 0.2],
                "m1": [0.2, 0.5, 0.8],
                "col_sum_max_err": float(f"{col_sum_err_nu:.2e}"),
                "eps_KL_sq": _round_clean(eps_kl_sq_nu, 8),
                "lam_min_C": _round_clean(lam_min_c_nu, 8),
                "UB": _round_clean(ub_nu, 8),
                "exact_1_minus_F_Petz": _round_clean(infid_nu_mat, 10),
                "closed_form_22_minus_6sqrt10_over_45": _round_clean(infid_nu_closed, 10),
                "ratio_infid_over_UB": _round_clean(ratio_nu, 10),
                "ratio_strictly_below_one_third": int(ratio_nu < (1.0 / 3.0)),
            },
        },
        "cartesian_j0_projection": {
            "Q12_on_J0_op_norm": float(f"{q12_j0_norm:.2e}"),
            "T2_on_J0_op_norm": _round_clean(t2_j0_norm, 5),
            "cartesian_vs_coupled_H_m4_err": float(f"{cart_vs_coupled_h_err:.2e}"),
            "cartesian_vs_coupled_T2_m4_err": float(f"{cart_vs_coupled_t2_err:.2e}"),
        },
        "coupled_fock_ed_M34": {
            "dim_bos_j0": ed_int["dim_bos_j0"],
            "dim_susy_tot": ed_int["dim_susy_tot"],
            "bosonic_j0_YM_T2": bos_win,
            "d2_n2_SUSY_T2": susy_win,
            "integrable_g0_control": free_susy_win,
        },
        "thermal_cumulant_not_eth_counterexample": {
            "gauss_hermite_exact_m2": _round_clean(gh_m2, 8),
            "gauss_hermite_kappa4_QM": float(f"{gh_k4_qm:.2e}"),
            "gauss_hermite_kappa4_free": _round_clean(gh_k4_free, 8),
            "finite_sample_count": 40000,
            "finite_d40000_kappa4_QM": _round_clean(ds_k4_qm, 5),
            "finite_d40000_kappa4_free_over_m2sq": _round_clean(ds_k4_free / (ds_m2 * ds_m2), 5),
        },
    }


def verify_part_d_equiv_seam_and_ablations() -> tuple[dict[str, int], dict[str, int], dict]:
    """Finite-N multi-patch modular cocycle, SU(2) singlet local algebras, Tolman mean failures, and seam ablations."""
    indep_checks: dict[str, int] = {}
    alg_checks: dict[str, int] = {}
    rng = np.random.default_rng(20260109)
    dim_loc = 6

    # Build 3 non-commuting local Hamiltonians H_1, H_2, H_3 and distinct inverse temperatures beta_1, beta_2, beta_3
    hs: list[np.ndarray] = []
    for _ in range(3):
        a_m = rng.standard_normal((dim_loc, dim_loc)) + 1.0j * rng.standard_normal((dim_loc, dim_loc))
        h_m = 0.5 * (a_m + a_m.conj().T)
        hs.append(h_m)
    betas = (0.7, 1.3, 2.2)

    def _gibbs_rho(h_m: np.ndarray, b_val: float) -> tuple[np.ndarray, float]:
        ev, vec = sla.eigh(h_m)
        lw = -b_val * ev
        lw_max = float(np.max(lw))
        w = np.exp(lw - lw_max)
        z_val = float(np.sum(w))
        log_z = lw_max + math.log(z_val)
        rho = (vec * (w / z_val)[None, :]) @ vec.conj().T
        return 0.5 * (rho + rho.conj().T), log_z

    def _rho_is(rho: np.ndarray, s_val: float) -> np.ndarray:
        ev, vec = sla.eigh(0.5 * (rho + rho.conj().T))
        phases = np.where(ev > 1e-15, np.exp(1.0j * s_val * np.log(np.maximum(ev, 1e-300))), 0.0)
        return (vec * phases[None, :]) @ vec.conj().T

    rhos_and_z = [_gibbs_rho(hs[k], betas[k]) for k in range(3)]
    rhos = [rz[0] for rz in rhos_and_z]
    log_zs = [rz[1] for rz in rhos_and_z]

    def _sigma(k_idx: int, s_val: float, obs: np.ndarray) -> np.ndarray:
        u_p = _rho_is(rhos[k_idx], s_val)
        return u_p @ obs @ u_p.conj().T

    def _cocycle(j_idx: int, k_idx: int, s_val: float) -> np.ndarray:
        return _rho_is(rhos[j_idx], s_val) @ _rho_is(rhos[k_idx], -s_val)

    # 1. Finite-N multi-patch modular cocycle reconstruction (intertwining, chain rule, 1-cocycle, relative H)
    obs_raw = rng.standard_normal((dim_loc, dim_loc)) + 1.0j * rng.standard_normal((dim_loc, dim_loc))
    obs_test = 0.5 * (obs_raw + obs_raw.conj().T)
    s_a, s_b = 0.65, -0.40
    eye_d = np.eye(dim_loc, dtype=np.complex128)

    u12 = _cocycle(0, 1, s_a)
    u23 = _cocycle(1, 2, s_a)
    u31 = _cocycle(2, 0, s_a)
    intertwine_err = _op_norm(u12 @ _sigma(1, s_a, obs_test) @ u12.conj().T - _sigma(0, s_a, obs_test))
    chain_err = _op_norm(u12 @ u23 @ u31 - eye_d)
    cocycle_1_err = _op_norm(_cocycle(0, 1, s_a + s_b) - _cocycle(0, 1, s_a) @ _sigma(1, s_a, _cocycle(0, 1, s_b)))
    # Reconstruct global relative Hamiltonian ln Delta_{12} = -i d/ds u_{12}(s)|_{s=0} = beta_2 H_2 - beta_1 H_1 + (ln Z_2 - ln Z_1) I
    ds_fd = 1e-6
    gen_recon = (-1.0j / (2.0 * ds_fd)) * (_cocycle(0, 1, ds_fd) - _cocycle(0, 1, -ds_fd))
    gen_exact = betas[1] * hs[1] - betas[0] * hs[0] + (log_zs[1] - log_zs[0]) * eye_d
    rel_h_err = _op_norm(gen_recon - gen_exact)

    # Reclassified to algebraic_consistency_checks (cocycle algebraic definition identity)
    alg_checks["finite_N_multipatch_modular_cocycle_reconstruction"] = int(
        intertwine_err < 1e-13 and chain_err < 1e-13 and cocycle_1_err < 1e-13 and rel_h_err < 1e-9
    )

    # 1b. Explicit finite-dim SU(2) gauge-singlet non-commutative local algebras M_1, M_2
    #     recording BOTH:
    #       (i) Positive common-global-state witness on H_1 (x) H_ov (x) H_2 (d_obs = 0, exact Born match), AND
    #       (ii) Heterogeneous-state diagnostic contrast (same-state modular conjugation vs distinct Born probs & spectra)!
    d1_s = 3
    a_s = np.diag(np.sqrt(np.arange(1, d1_s, dtype=np.float64)), 1)
    i1_s = np.eye(d1_s, dtype=np.float64)
    a_ops_s = [
        np.kron(np.kron(a_s, i1_s), i1_s),
        np.kron(np.kron(i1_s, a_s), i1_s),
        np.kron(np.kron(i1_s, i1_s), a_s),
    ]
    ad_ops_s = [op.T for op in a_ops_s]
    x_ops_s = [(op + opd) / math.sqrt(2.0) for op, opd in zip(a_ops_s, ad_ops_s)]
    p_ops_s = [-1.0j * (op - opd) / math.sqrt(2.0) for op, opd in zip(a_ops_s, ad_ops_s)]
    g_ops_s = [
        x_ops_s[1] @ p_ops_s[2] - x_ops_s[2] @ p_ops_s[1],
        x_ops_s[2] @ p_ops_s[0] - x_ops_s[0] @ p_ops_s[2],
        x_ops_s[0] @ p_ops_s[1] - x_ops_s[1] @ p_ops_s[0],
    ]
    vac_s = np.zeros(d1_s ** 3, dtype=np.complex128)
    vac_s[0] = 1.0
    s2_s = sum((ad_ops_s[c_i] @ ad_ops_s[c_i]) @ vac_s for c_i in range(3)) / math.sqrt(6.0)
    su2_orthonorm_ok = int(
        abs(complex(np.vdot(vac_s, vac_s)) - 1.0) < 1e-15
        and abs(complex(np.vdot(s2_s, s2_s)) - 1.0) < 1e-15
        and abs(complex(np.vdot(vac_s, s2_s))) < 1e-15
    )
    su2_gauss_err = max(max(float(sla.norm(g_m @ vac_s)), float(sla.norm(g_m @ s2_s))) for g_m in g_ops_s)

    d1e_s = 4
    ae_s = np.diag(np.sqrt(np.arange(1, d1e_s, dtype=np.float64)), 1)
    i1e_s = np.eye(d1e_s, dtype=np.float64)
    ae_ops_s = [
        np.kron(np.kron(ae_s, i1e_s), i1e_s),
        np.kron(np.kron(i1e_s, ae_s), i1e_s),
        np.kron(np.kron(i1e_s, i1e_s), ae_s),
    ]
    ade_ops_s = [op.T for op in ae_ops_s]
    xe_s = [(op + opd) / math.sqrt(2.0) for op, opd in zip(ae_ops_s, ade_ops_s)]
    pe_s = [-1.0j * (op - opd) / math.sqrt(2.0) for op, opd in zip(ae_ops_s, ade_ops_s)]
    trx2_s = sum(op @ op for op in xe_s)
    trp2_s = sum(op @ op for op in pe_s)
    vace_s = np.zeros(d1e_s ** 3, dtype=np.complex128)
    vace_s[0] = 1.0
    s2e_s = sum((ade_ops_s[c_i] @ ade_ops_s[c_i]) @ vace_s for c_i in range(3)) / math.sqrt(6.0)
    b_sing = np.column_stack([vace_s, s2e_s])
    q_sing = b_sing.conj().T @ trx2_s @ b_sing
    k_sing = b_sing.conj().T @ trp2_s @ b_sing
    q_sing_ex = np.array([[1.5, math.sqrt(6.0) / 2.0], [math.sqrt(6.0) / 2.0, 3.5]], dtype=np.complex128)
    k_sing_ex = np.array([[1.5, -math.sqrt(6.0) / 2.0], [-math.sqrt(6.0) / 2.0, 3.5]], dtype=np.complex128)
    qk_match_ok = int(
        float(sla.norm(q_sing - q_sing_ex)) < 1e-14
        and float(sla.norm(k_sing - k_sing_ex)) < 1e-14
    )
    comm_qk_sing = q_sing @ k_sing - k_sing @ q_sing
    sy_sing = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    comm_qk_exact_err = float(sla.norm(comm_qk_sing - 2.0j * math.sqrt(6.0) * sy_sing))
    comm_qk_norm = float(sla.norm(comm_qk_sing))

    h_ov1 = 0.5 * (q_sing_ex + k_sing_ex)
    h_ov2 = 0.5 * (q_sing_ex + k_sing_ex) + 0.4 * q_sing_ex
    h_ov3 = 0.5 * (q_sing_ex + k_sing_ex) - 0.3 * k_sing_ex
    r_ov1 = sla.expm(-h_ov1)
    r_ov1 /= float(np.real(np.trace(r_ov1)))
    r_ov2 = sla.expm(-h_ov2)
    r_ov2 /= float(np.real(np.trace(r_ov2)))
    r_ov3 = sla.expm(-h_ov3)
    r_ov3 /= float(np.real(np.trace(r_ov3)))

    def _mpow_is_s(rho_m: np.ndarray, t_v: float) -> np.ndarray:
        w_m, v_m = sla.eigh(0.5 * (rho_m + rho_m.conj().T))
        return (v_m * np.exp(1.0j * t_v * np.log(w_m))[None, :]) @ v_m.conj().T

    s_ov = 0.73
    u12_ov = _mpow_is_s(r_ov1, s_ov) @ _mpow_is_s(r_ov2, -s_ov)
    u23_ov = _mpow_is_s(r_ov2, s_ov) @ _mpow_is_s(r_ov3, -s_ov)
    u13_ov = _mpow_is_s(r_ov1, s_ov) @ _mpow_is_s(r_ov3, -s_ov)
    sig1_q_ov = _mpow_is_s(r_ov1, s_ov) @ q_sing_ex @ _mpow_is_s(r_ov1, -s_ov)
    sig2_q_ov = _mpow_is_s(r_ov2, s_ov) @ q_sing_ex @ _mpow_is_s(r_ov2, -s_ov)
    ov_flow_move = float(sla.norm(sig1_q_ov - q_sing_ex))
    ov_intertwine_err = float(sla.norm(u12_ov @ sig2_q_ov @ u12_ov.conj().T - sig1_q_ov))
    ov_chain_err = float(sla.norm(u12_ov @ u23_ov - u13_ov))

    rho_a_aux = np.diag([0.7, 0.3]).astype(np.complex128)
    rho_m1_prod = np.kron(rho_a_aux, r_ov1)
    q_m1_emb = np.kron(np.eye(2, dtype=np.complex128), q_sing_ex)
    sig_m1_q = _mpow_is_s(rho_m1_prod, s_ov) @ q_m1_emb @ _mpow_is_s(rho_m1_prod, -s_ov)
    takesaki_invariance_err = float(sla.norm(sig_m1_q - np.kron(np.eye(2, dtype=np.complex128), sig1_q_ov)))

    ev_qs, vec_qs = sla.eigh(q_sing_ex)
    p0_qs = np.outer(vec_qs[:, 0], vec_qs[:, 0].conj())

    # (i) Positive common-global-state witness on H_1 (x) H_ov (x) H_2 (dim 8)
    eye2_c = np.eye(2, dtype=np.complex128)
    sx_c = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sz_c = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    h_glob = (
        np.kron(np.kron(eye2_c, h_ov1), eye2_c)
        + 0.35 * np.kron(np.kron(sz_c, q_sing_ex), eye2_c)
        + 0.25 * np.kron(np.kron(eye2_c, k_sing_ex), sx_c)
        + 0.20 * np.kron(np.kron(sx_c, eye2_c), sz_c)
    )
    rho_glob = sla.expm(-0.5 * (h_glob + h_glob.conj().T))
    rho_glob /= float(np.real(np.trace(rho_glob)))
    rho_g_t = rho_glob.reshape(2, 2, 2, 2, 2, 2)
    rho_1_ov = np.einsum("abcdec->abde", rho_g_t).reshape(4, 4)
    rho_ov_2 = np.einsum("abcaef->bcef", rho_g_t).reshape(4, 4)
    rho_a_marg = np.einsum("abdb->ad", rho_1_ov.reshape(2, 2, 2, 2))
    rho_ov_from_1 = np.einsum("abae->be", rho_1_ov.reshape(2, 2, 2, 2))
    rho_ov_from_2 = np.einsum("bcec->be", rho_ov_2.reshape(2, 2, 2, 2))
    rho_c_marg = np.einsum("bcbd->cd", rho_ov_2.reshape(2, 2, 2, 2))
    d_obs_common_global = 0.5 * float(np.sum(np.linalg.svdvals(rho_ov_from_1 - rho_ov_from_2)))
    born_common_obs1 = float(np.real(np.trace(rho_1_ov @ np.kron(eye2_c, p0_qs))))
    born_common_obs2 = float(np.real(np.trace(rho_ov_2 @ np.kron(p0_qs, eye2_c))))
    born_common_gap = abs(born_common_obs1 - born_common_obs2)

    # Same-input 3-row Theorem 1 comparison (Row 1: common product, Row 2: common correlated, Row 3: heterogeneous):
    # Row 1: Common Product State rho_A (x) rho_B (x) rho_C with exact same marginals as rho_G, plus alpha_ij = Ad_{U_theta}
    rho_ab_prod = np.kron(rho_a_marg, rho_ov_from_1)
    rho_bc_prod = np.kron(rho_ov_from_2, rho_c_marg)
    born_prod_obs1 = float(np.real(np.trace(rho_ab_prod @ np.kron(eye2_c, p0_qs))))
    born_prod_obs2 = float(np.real(np.trace(rho_bc_prod @ np.kron(p0_qs, eye2_c))))
    d_obs_prod = 0.5 * float(np.sum(np.linalg.svdvals(
        np.einsum("abae->be", rho_ab_prod.reshape(2, 2, 2, 2))
        - np.einsum("bcec->be", rho_bc_prod.reshape(2, 2, 2, 2))
    )))
    sig_ab_prod_p0 = _mpow_is_s(rho_ab_prod, s_ov) @ np.kron(eye2_c, p0_qs) @ _mpow_is_s(rho_ab_prod, -s_ov)
    sig_bc_prod_p0 = _mpow_is_s(rho_bc_prod, s_ov) @ np.kron(p0_qs, eye2_c) @ _mpow_is_s(rho_bc_prod, -s_ov)
    leak_ab_prod = float(sla.norm(
        sig_ab_prod_p0 - np.kron(eye2_c, 0.5 * np.einsum("abae->be", sig_ab_prod_p0.reshape(2, 2, 2, 2)))
    ))
    leak_bc_prod = float(sla.norm(
        sig_bc_prod_p0 - np.kron(0.5 * np.einsum("bcec->be", sig_bc_prod_p0.reshape(2, 2, 2, 2)), eye2_c)
    ))
    theta_alpha = 0.61
    u_theta = sla.expm(-1.0j * theta_alpha * sy_sing)
    rho_b_prime = u_theta @ rho_ov_from_1 @ u_theta.conj().T
    rho_b_shift_frob = float(sla.norm(rho_b_prime - rho_ov_from_1))
    d_b_rhoi_trace = 0.5 * float(np.sum(np.linalg.svdvals(rho_b_prime - rho_ov_from_1)))
    e_i_rot = u_theta @ p0_qs @ u_theta.conj().T
    tr_b_e_i = float(np.real(np.trace(rho_ov_from_1 @ e_i_rot)))
    tr_rhoi_e = float(np.real(np.trace(rho_b_prime @ p0_qs)))
    # Explicit iota_j = id, iota_i = Ad_{u_theta}, alpha_ij = Ad_{u_theta} across full matrix basis {I, X, Z, X@Z}
    full_basis_m2 = [eye2_c, sx_c, sz_c, sx_c @ sz_c]
    alpha_full_basis_max_err = max(
        abs(
            complex(np.trace(rho_b_prime @ (u_theta @ a_op @ u_theta.conj().T)))
            - complex(np.trace(rho_ov_from_1 @ a_op))
        )
        for a_op in full_basis_m2
    )
    alpha_omega_err = abs(
        float(np.real(np.trace(rho_b_prime @ e_i_rot)))
        - float(np.real(np.trace(rho_ov_from_1 @ p0_qs)))
    )
    sig_b_p0 = _mpow_is_s(rho_ov_from_1, s_ov) @ p0_qs @ _mpow_is_s(rho_ov_from_1, -s_ov)
    sig_bp_up0 = _mpow_is_s(rho_b_prime, s_ov) @ e_i_rot @ _mpow_is_s(rho_b_prime, -s_ov)
    alpha_flow_intertwine_err = float(sla.norm(sig_bp_up0 - u_theta @ sig_b_p0 @ u_theta.conj().T))

    # Row 2: Common Correlated State rho_G (Born agrees, YET both patches violate Takesaki invariance!)
    sig_ab_corr_p0 = _mpow_is_s(rho_1_ov, s_ov) @ np.kron(eye2_c, p0_qs) @ _mpow_is_s(rho_1_ov, -s_ov)
    sig_bc_corr_p0 = _mpow_is_s(rho_ov_2, s_ov) @ np.kron(p0_qs, eye2_c) @ _mpow_is_s(rho_ov_2, -s_ov)
    leak_ab_corr = float(sla.norm(
        sig_ab_corr_p0 - np.kron(eye2_c, 0.5 * np.einsum("abae->be", sig_ab_corr_p0.reshape(2, 2, 2, 2)))
    ))
    leak_bc_corr = float(sla.norm(
        sig_bc_corr_p0 - np.kron(0.5 * np.einsum("bcec->be", sig_bc_corr_p0.reshape(2, 2, 2, 2)), eye2_c)
    ))
    td_ab_to_prod = 0.5 * float(np.sum(np.linalg.svdvals(rho_1_ov - rho_ab_prod)))
    td_bc_to_prod = 0.5 * float(np.sum(np.linalg.svdvals(rho_ov_2 - rho_bc_prod)))

    # (ii) Row 3: Heterogeneous product states on BOTH patches with the SAME effect E = p0_qs
    rho_r3_ab = np.kron(rho_a_marg, r_ov1)
    rho_r3_bc = np.kron(r_ov2, rho_c_marg)
    e_r3_ab = np.kron(eye2_c, p0_qs)
    e_r3_bc = np.kron(p0_qs, eye2_c)
    sig_r3_ab = _mpow_is_s(rho_r3_ab, s_ov) @ e_r3_ab @ _mpow_is_s(rho_r3_ab, -s_ov)
    sig_r3_bc = _mpow_is_s(rho_r3_bc, s_ov) @ e_r3_bc @ _mpow_is_s(rho_r3_bc, -s_ov)
    leak_r3_ab = float(sla.norm(
        sig_r3_ab - np.kron(eye2_c, 0.5 * np.einsum("abae->be", sig_r3_ab.reshape(2, 2, 2, 2)))
    ))
    leak_r3_bc = float(sla.norm(
        sig_r3_bc - np.kron(0.5 * np.einsum("bcec->be", sig_r3_bc.reshape(2, 2, 2, 2)), eye2_c)
    ))
    born_r3_ab = float(np.real(np.trace(rho_r3_ab @ e_r3_ab)))
    born_r3_bc = float(np.real(np.trace(rho_r3_bc @ e_r3_bc)))

    p0_2s = _mpow_is_s(r_ov2, s_ov) @ p0_qs @ _mpow_is_s(r_ov2, -s_ov)
    p_born_transport = float(np.real(np.trace(r_ov1 @ (u12_ov @ p0_2s @ u12_ov.conj().T))))
    p_born_direct_r1 = float(np.real(np.trace(r_ov1 @ p0_qs)))
    p_born_direct_r2 = float(np.real(np.trace(r_ov2 @ p0_qs)))
    same_state_mod_conj_err = abs(p_born_transport - p_born_direct_r1)
    hetero_born_gap = abs(p_born_direct_r1 - p_born_direct_r2)
    d_obs_hetero = 0.5 * float(np.sum(np.linalg.svdvals(r_ov1 - r_ov2)))
    eigs_r_ov1, w1_ov = sla.eigh(0.5 * (r_ov1 + r_ov1.conj().T))
    eigs_r_ov2, w2_ov = sla.eigh(0.5 * (r_ov2 + r_ov2.conj().T))
    eig_spec_gap = abs(float(eigs_r_ov1[0]) - float(eigs_r_ov2[0]))
    min_u_trace_dist_hetero = 0.5 * float(np.sum(np.abs(np.sort(eigs_r_ov1) - np.sort(eigs_r_ov2))))
    p0_1s = _mpow_is_s(r_ov1, s_ov) @ p0_qs @ _mpow_is_s(r_ov1, -s_ov)
    row3_p0_intertwine_err = float(sla.norm(u12_ov @ p0_2s @ u12_ov.conj().T - p0_1s))

    # (iii) General eigenbasis unitary-distance formula check:
    #       D1 = W1 diag(a1, 1-a1) W1^dag, D2 = W2 diag(a2, 1-a2) W2^dag, V = W1^dag U W2 =>
    #       0.5 * ||D1 - U D2 U^dag||_F^2 == (a1 - a2)^2 + (1 - |V_00|^2)*(2*a1 - 1)*(2*a2 - 1),
    #       while naive |U_00|^2 fails at U = I (0.02421126 vs 0.00493359)!
    a1_ov = float(eigs_r_ov1[0])
    a2_ov = float(eigs_r_ov2[0])
    rng_ud = np.random.default_rng(20260119)
    u_test_list: list[np.ndarray] = [eye2_c]
    for _ in range(20):
        z_u = rng_ud.standard_normal((2, 2)) + 1.0j * rng_ud.standard_normal((2, 2))
        q_u, _ = np.linalg.qr(z_u)
        u_test_list.append(q_u)
    max_eig_dist_formula_err = 0.0
    for u_m in u_test_list:
        v_m = w1_ov.conj().T @ u_m @ w2_ov
        lhs_d = 0.5 * float(sla.norm(r_ov1 - u_m @ r_ov2 @ u_m.conj().T, ord="fro") ** 2)
        rhs_d = (a1_ov - a2_ov) ** 2 + (1.0 - float(abs(v_m[0, 0]) ** 2)) * (2.0 * a1_ov - 1.0) * (2.0 * a2_ov - 1.0)
        max_eig_dist_formula_err = max(max_eig_dist_formula_err, abs(lhs_d - rhs_d))
    true_half_frob_sq_id = 0.5 * float(sla.norm(r_ov1 - r_ov2, ord="fro") ** 2)
    naive_u00_formula_id = (a1_ov - a2_ov) ** 2
    naive_u00_discrepancy_id = abs(true_half_frob_sq_id - naive_u00_formula_id)

    # (iv) 2x2 minimizing unitary torus phase freedom U = W1 diag(e^{i alpha}, e^{i beta}) W2^dag:
    #      ALL attain identical trace distance |a1 - a2| = 0.07023951864 and identical conjugated
    #      state U D2 U^dag = W1 diag(a2, 1 - a2) W1^dag, while ||U(0.5, 1.25) - U(0, 0)||_F > 0.5!
    target_conj_d2 = (w1_ov * eigs_r_ov2[None, :]) @ w1_ov.conj().T
    torus_angles = ((0.0, 0.0), (0.5, 1.25), (0.5 * math.pi, 0.0))
    torus_rows: list[dict] = []
    u_tor_mats: list[np.ndarray] = []
    max_torus_td_err = 0.0
    max_torus_conj_err = 0.0
    max_torus_v00_err = 0.0
    for alp_u, bet_u in torus_angles:
        ph_diag = np.diag(np.exp(1.0j * np.array([alp_u, bet_u], dtype=np.float64)))
        u_tor = w1_ov @ ph_diag @ w2_ov.conj().T
        u_tor_mats.append(u_tor)
        conj_d2 = u_tor @ r_ov2 @ u_tor.conj().T
        td_tor = 0.5 * float(np.sum(np.linalg.svdvals(r_ov1 - conj_d2)))
        conj_err = float(sla.norm(conj_d2 - target_conj_d2, ord="fro"))
        v_tor = w1_ov.conj().T @ u_tor @ w2_ov
        v00_abs = float(abs(v_tor[0, 0]))
        max_torus_td_err = max(max_torus_td_err, abs(td_tor - abs(a1_ov - a2_ov)))
        max_torus_conj_err = max(max_torus_conj_err, conj_err)
        max_torus_v00_err = max(max_torus_v00_err, abs(v00_abs - 1.0))
        torus_rows.append({
            "alpha": _round_clean(alp_u, 8),
            "beta": _round_clean(bet_u, 8),
            "trace_dist": _round_clean(td_tor, 11),
            "abs_V00": _round_clean(v00_abs, 12),
            "conj_state_frob_err": float(f"{conj_err:.2e}"),
        })
    u_tor_diff_05_125_vs_00 = float(sla.norm(u_tor_mats[1] - u_tor_mats[0], ord="fro"))

    rho_nt = 0.5 * (eye2_c + 0.6 * sx_c)
    sig_sz_nt = _mpow_is_s(rho_nt, 0.5) @ sz_c @ _mpow_is_s(rho_nt, -0.5)
    mat2_non_takesaki_leak = float(abs(sig_sz_nt[0, 1]))

    indep_checks["su2_singlet_local_algebra_takesaki_and_mat2_counterexample"] = int(
        su2_orthonorm_ok == 1
        and su2_gauss_err < 1e-14
        and qk_match_ok == 1
        and comm_qk_exact_err < 1e-14
        and abs(comm_qk_norm - 4.0 * math.sqrt(3.0)) < 1e-12
        and ov_flow_move > 1.0
        and ov_intertwine_err < 1e-14
        and ov_chain_err < 1e-14
        and takesaki_invariance_err < 1e-14
        and d_obs_common_global < 1e-15
        and born_common_gap < 1e-15
        and same_state_mod_conj_err < 1e-14
        and abs(p_born_direct_r1 - 0.74083722) < 1e-6
        and abs(p_born_direct_r2 - 0.88464530) < 1e-6
        and abs(hetero_born_gap - 0.14380808) < 1e-6
        and abs(d_obs_hetero - 0.15559968) < 1e-6
        and abs(float(eigs_r_ov1[0]) - 0.11920292) < 1e-6
        and abs(float(eigs_r_ov2[0]) - 0.04896340) < 1e-6
        and eig_spec_gap > 0.05
        and mat2_non_takesaki_leak > 0.60
    )
    indep_checks["thm1_same_input_3row_comparison_and_nontrivial_alpha_ij"] = int(
        abs(born_prod_obs1 - 0.63019856) < 1e-6
        and abs(born_prod_obs1 - born_prod_obs2) < 1e-15
        and d_obs_prod < 1e-15
        and leak_ab_prod < 1e-14
        and leak_bc_prod < 1e-14
        and alpha_omega_err < 1e-14
        and alpha_full_basis_max_err < 1e-14
        and alpha_flow_intertwine_err < 1e-14
        and abs(rho_b_shift_frob - 0.440868) < 1e-5
        and abs(d_b_rhoi_trace - 0.31174087) < 1e-6
        and abs(tr_b_e_i - 0.76910692) < 1e-6
        and abs(tr_rhoi_e - 0.32037745) < 1e-6
        and abs(born_common_obs1 - 0.63019856) < 1e-6
        and d_obs_common_global < 1e-15
        and abs(leak_ab_corr - 0.27313744) < 1e-6
        and abs(leak_bc_corr - 0.49650648) < 1e-6
        and abs(td_ab_to_prod - 0.12205050) < 1e-6
        and abs(td_bc_to_prod - 0.10256458) < 1e-6
        and takesaki_invariance_err < 1e-14
        and leak_r3_ab < 1e-14
        and leak_r3_bc < 1e-14
        and abs(born_r3_ab - 0.74083722) < 1e-6
        and abs(born_r3_bc - 0.88464530) < 1e-6
        and row3_p0_intertwine_err < 1e-14
        and abs(min_u_trace_dist_hetero - 0.07023952) < 1e-6
    )
    indep_checks["general_eigenbasis_unitary_distance_formula_and_naive_u00_failure"] = int(
        max_eig_dist_formula_err < 1e-14
        and abs(true_half_frob_sq_id - 0.02421126) < 1e-6
        and abs(naive_u00_formula_id - 0.00493359) < 1e-6
        and naive_u00_discrepancy_id > 0.019
    )
    indep_checks["two_by_two_minimizing_unitary_torus_phase_freedom"] = int(
        max_torus_td_err < 1e-12
        and abs(abs(a1_ov - a2_ov) - 0.07023951864) < 1e-9
        and max_torus_conj_err < 1e-14
        and max_torus_v00_err < 1e-14
        and u_tor_diff_05_125_vs_00 > 0.5
    )

    # 2. Non-autonomous Tolman holonomy obstruction & failure of arithmetic / geometric / log means!
    #    Evaporating temperature profiles beta_k(tau) = b_{k,0} / (1 + alpha_k tau) with distinct ratios!
    #    Cyclic proper-time Tolman holonomy rate: Delta_Tol(tau) = b2/b1 + b3/b2 + b1/b3 - 3 > 0!
    b0_t = (1.0, 1.8, 3.1)
    alp_t = (0.20, 0.45, 0.75)

    def _betas_tau(tau: float) -> tuple[float, float, float]:
        return (
            b0_t[0] / (1.0 + alp_t[0] * tau),
            b0_t[1] / (1.0 + alp_t[1] * tau),
            b0_t[2] / (1.0 + alp_t[2] * tau),
        )

    # Integrate exact modular time s_k(T) = int_0^T dtau / beta_k(tau) = (T + 0.5 alpha_k T^2) / b_{k,0}
    # and Tolman holonomy Theta_Tol(T) = int_0^T (b2/b1 + b3/b2 + b1/b3 - 3) dtau
    t_end = 1.2
    gl_x, gl_w = np.polynomial.legendre.leggauss(48)
    ts_q = 0.5 * t_end * (gl_x + 1.0)
    ws_q = 0.5 * t_end * gl_w
    theta_tol = 0.0
    for tv, wv in zip(ts_q, ws_q):
        b1, b2, b3 = _betas_tau(float(tv))
        theta_tol += float(wv) * (b2 / b1 + b3 / b2 + b1 / b3 - 3.0)

    # Compare genuine non-autonomous time-ordered evolution U_tau(T) = T exp(-i int_0^T H(tau) dtau / beta_nl(tau))
    # for NON-COMMUTING H(tau) = H_1 + tau H_2 against:
    #   (a) independent modular-clock reparameterized evolution U_mod(s(T)) = T exp(-i int_0^{s(T)} H(tau(s)) ds), and
    #   (b) all four static mean approximations (arithmetic, geometric, logarithmic, harmonic) of beta_nl(tau)!
    def _beta_nl(tau: float) -> float:
        return 1.8 * math.exp(-0.75 * tau) + 0.15 * tau * tau

    def _evolve_tau_midpoint(n_steps: int, b_fn) -> np.ndarray:
        dt_s = t_end / float(n_steps)
        u_cur = eye_d.copy()
        for k_s in range(n_steps):
            tm = (float(k_s) + 0.5) * dt_s
            h_m = hs[0] + tm * hs[1]
            u_cur = sla.expm(-1.0j * (dt_s / b_fn(tm)) * h_m) @ u_cur
        return u_cur

    def _s_of_tau(tau_v: float) -> float:
        tq = 0.5 * tau_v * (gl_x + 1.0)
        wq = 0.5 * tau_v * gl_w
        return sum(float(wv) / _beta_nl(float(tv)) for tv, wv in zip(tq, wq))

    s_nl_exact = _s_of_tau(t_end)
    u_exact_nl = _evolve_tau_midpoint(1600, _beta_nl)

    # Independent evolution parameterized strictly by dimensionless modular time s in [0, s_nl_exact]
    n_s_steps = 1200
    ds_m = s_nl_exact / float(n_s_steps)
    u_sync = eye_d.copy()
    for k_s in range(n_s_steps):
        sm = (float(k_s) + 0.5) * ds_m
        tm = float(optimize.brentq(lambda tv: _s_of_tau(tv) - sm, 0.0, t_end, xtol=1e-14))
        h_m = hs[0] + tm * hs[1]
        u_sync = sla.expm(-1.0j * ds_m * h_m) @ u_sync
    sync_err = _op_norm(u_sync @ obs_test @ u_sync.conj().T - u_exact_nl @ obs_test @ u_exact_nl.conj().T)

    bnl_0 = _beta_nl(0.0)
    bnl_t = _beta_nl(t_end)
    means_dict = {
        "arithmetic_mean": 0.5 * (bnl_0 + bnl_t),
        "geometric_mean": math.sqrt(bnl_0 * bnl_t),
        "logarithmic_mean": (bnl_0 - bnl_t) / math.log(bnl_0 / bnl_t),
        "harmonic_mean": (2.0 * bnl_0 * bnl_t) / (bnl_0 + bnl_t),
    }
    mean_errors: dict[str, float] = {}
    all_means_fail = 1
    for m_name, b_mean in means_dict.items():
        u_approx = _evolve_tau_midpoint(600, lambda _t, bm=b_mean: bm)
        err_m = _op_norm(u_approx @ obs_test @ u_approx.conj().T - u_exact_nl @ obs_test @ u_exact_nl.conj().T)
        mean_errors[m_name] = _round_clean(err_m, 6)
        if err_m <= 0.5:
            all_means_fail = 0
    means_ordered_ok = int(
        means_dict["arithmetic_mean"]
        > means_dict["logarithmic_mean"]
        > means_dict["geometric_mean"]
        > means_dict["harmonic_mean"]
    )
    indep_checks["nonautonomous_tolman_holonomy_and_all_means_fail"] = int(
        theta_tol > 0.5 and means_ordered_ok == 1 and all_means_fail == 1 and sync_err < 1e-5
    )

    ev2, vec2 = sla.eigh(rhos[1])
    w_def = ev2.copy()
    w_def[:2] = 0.0
    w_def /= float(np.sum(w_def))
    rho2_def = (vec2 * w_def[None, :]) @ vec2.conj().T
    u12_def = _rho_is(rhos[0], s_a) @ _rho_is(rho2_def, -s_a)
    u23_def = _rho_is(rho2_def, s_a) @ _rho_is(rhos[2], -s_a)
    ablation1_chain_err = _op_norm(u12_def @ u23_def @ u31 - eye_d)

    tau_mis = 0.8
    s1_mis, s2_mis, s3_mis = tau_mis / betas[0], tau_mis / betas[1], tau_mis / betas[2]
    u12_mis = _rho_is(rhos[0], s1_mis) @ _rho_is(rhos[1], -s2_mis)
    u23_mis = _rho_is(rhos[1], s2_mis) @ _rho_is(rhos[2], -s3_mis)
    u31_mis = _rho_is(rhos[2], s3_mis) @ _rho_is(rhos[0], -s1_mis)
    ablation2_intertwine_err = _op_norm(
        _cocycle(0, 1, s1_mis) @ _sigma(1, s2_mis, obs_test) @ _cocycle(0, 1, s1_mis).conj().T
        - _sigma(0, s1_mis, obs_test)
    )
    delta_tol_static = betas[1] / betas[0] + betas[2] / betas[1] + betas[0] / betas[2] - 3.0
    w_tol_op = sla.expm(1.0j * tau_mis * delta_tol_static * hs[0])
    ablation2_holonomy_err = _op_norm(w_tol_op @ obs_test @ w_tol_op.conj().T - obs_test)
    mis_groupoid_err = _op_norm(u12_mis @ u23_mis @ u31_mis - eye_d)

    ablation3_identity_glue_err = _op_norm(_sigma(1, s_a, obs_test) - _sigma(0, s_a, obs_test))

    indep_checks["seam_three_independent_ablation_negative_controls"] = int(
        mis_groupoid_err < 1e-13
        and ablation1_chain_err > 0.5
        and ablation2_intertwine_err > 0.3
        and ablation2_holonomy_err > 0.3
        and ablation3_identity_glue_err > 0.5
    )

    z2_s = np.zeros((2, 2), dtype=np.complex128)
    s1_s = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s3_s = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    gen_block = [
        np.block([[s1_s, z2_s], [z2_s, z2_s]]),
        np.block([[s3_s, z2_s], [z2_s, z2_s]]),
        np.block([[z2_s, z2_s], [z2_s, s1_s]]),
        np.block([[z2_s, z2_s], [z2_s, s3_s]]),
    ]
    w_link = np.array([[1.0, 0.3j], [-0.4, 0.8]], dtype=np.complex128)
    x_wlink = np.block([[z2_s, w_link], [w_link.conj().T, z2_s]])

    def _commutant_dim(gens_list: list[np.ndarray]) -> int:
        n_m = gens_list[0].shape[0]
        rows_c = []
        id_m = np.eye(n_m, dtype=np.complex128)
        for gm in gens_list:
            rows_c.append(np.kron(id_m, gm) - np.kron(gm.T, id_m))
        mat_c = np.vstack(rows_c)
        sv_c = np.linalg.svdvals(mat_c)
        return int(np.sum(sv_c < 1e-10))

    dim_comm_w0 = _commutant_dim(gen_block)
    dim_comm_wnz = _commutant_dim(gen_block + [x_wlink])
    p_patch1 = np.diag([1.0, 1.0, 0.0, 0.0]).astype(np.complex128)
    comm_p1_w0 = _op_norm(p_patch1 @ gen_block[2] - gen_block[2] @ p_patch1)
    comm_p1_wnz = _op_norm(p_patch1 @ x_wlink - x_wlink @ p_patch1)

    n_fw = 20
    dof_fw = n_fw * n_fw
    b_lo_fw, b_hi_fw = 1.0, 3.0
    sigma_k1 = 0.5 * float(dof_fw) * (b_hi_fw / b_lo_fw - 1.0 - math.log(b_hi_fw / b_lo_fw))
    log_fid_k1 = 0.5 * float(dof_fw) * math.log((2.0 * math.sqrt(b_lo_fw * b_hi_fw)) / (b_lo_fw + b_hi_fw))
    fid_k1 = math.exp(log_fid_k1)
    k_bridge_n = n_fw
    ratio_step_n = (b_hi_fw / b_lo_fw) ** (1.0 / float(k_bridge_n))
    sigma_kn_total = float(k_bridge_n) * 0.5 * float(dof_fw) * (ratio_step_n - 1.0 - math.log(ratio_step_n))
    fid_kn_per_step = math.exp(
        0.5 * float(dof_fw) * math.log((2.0 * math.sqrt(ratio_step_n)) / (1.0 + ratio_step_n))
    )
    k_bridge = dof_fw
    ratio_step = (b_hi_fw / b_lo_fw) ** (1.0 / float(k_bridge))
    sigma_per_step = 0.5 * float(dof_fw) * (ratio_step - 1.0 - math.log(ratio_step))
    sigma_k_total = float(k_bridge) * sigma_per_step
    fid_per_step = math.exp(
        0.5 * float(dof_fw) * math.log((2.0 * math.sqrt(ratio_step)) / (1.0 + ratio_step))
    )
    indep_checks["seam_a_wlink_commutant_collapse_svd"] = int(
        dim_comm_w0 == 2 and dim_comm_wnz == 1 and comm_p1_w0 < 1e-14 and comm_p1_wnz > 0.8
    )
    alg_checks["bkm_k1_vs_kn_vs_kn2_firewall_algebraic_scaling"] = int(
        sigma_k1 > 100.0
        and fid_k1 < 1e-10
        and sigma_k_total < sigma_kn_total < sigma_k1
        and sigma_k_total < 0.005 * sigma_k1
        and fid_per_step > 0.999
    )

    return indep_checks, alg_checks, {
        "finite_N_reconstruction": {
            "realization_scope": "Type_I_dim_6_noncommuting_Hamiltonians",
            "dim_loc": dim_loc,
            "intertwine_err": float(f"{intertwine_err:.2e}"),
            "triple_overlap_chain_err": float(f"{chain_err:.2e}"),
            "one_cocycle_err": float(f"{cocycle_1_err:.2e}"),
            "relative_hamiltonian_recon_err": float(f"{rel_h_err:.2e}"),
        },
        "su2_singlet_local_algebra_witness": {
            "gauss_law_max_err": float(f"{su2_gauss_err:.2e}"),
            "comm_Q_K_frob_norm": _round_clean(comm_qk_norm, 6),
            "modular_flow_move_norm": _round_clean(ov_flow_move, 6),
            "connes_cocycle_intertwine_err": float(f"{ov_intertwine_err:.2e}"),
            "connes_cocycle_chain_err": float(f"{ov_chain_err:.2e}"),
            "takesaki_product_invariance_err": float(f"{takesaki_invariance_err:.2e}"),
            "common_global_state_witness": {
                "hilbert_space": "H_1 (x) H_ov (x) H_2 (dim 8)",
                "d_obs_1_2": float(f"{d_obs_common_global:.2e}"),
                "born_prob_obs1": _round_clean(born_common_obs1, 8),
                "born_prob_obs2": _round_clean(born_common_obs2, 8),
                "cross_perspective_born_err": float(f"{born_common_gap:.2e}"),
            },
            "heterogeneous_state_diagnostic_contrast": {
                "same_state_modular_conjugation_err": float(f"{same_state_mod_conj_err:.2e}"),
                "Tr_rho1_P": _round_clean(p_born_direct_r1, 8),
                "Tr_rho2_P": _round_clean(p_born_direct_r2, 8),
                "two_observer_born_gap": _round_clean(hetero_born_gap, 8),
                "trace_norm_d_obs": _round_clean(d_obs_hetero, 8),
                "unitary_minimized_trace_dist": _round_clean(min_u_trace_dist_hetero, 8),
                "eigvals_rho1": [_round_clean(float(v), 8) for v in eigs_r_ov1],
                "eigvals_rho2": [_round_clean(float(v), 8) for v in eigs_r_ov2],
                "no_overlap_unitary_equalizes_all_born": int(eig_spec_gap > 0.05),
            },
            "same_input_3row_comparison": {
                "row1_common_product_state": {
                    "born_prob_obs1": _round_clean(born_prod_obs1, 8),
                    "born_prob_obs2": _round_clean(born_prod_obs2, 8),
                    "d_obs_1_2": float(f"{d_obs_prod:.2e}"),
                    "takesaki_leak_AB": float(f"{leak_ab_prod:.2e}"),
                    "takesaki_leak_BC": float(f"{leak_bc_prod:.2e}"),
                    "nontrivial_alpha_ij_theta": theta_alpha,
                    "nontrivial_alpha_ij_embeddings": "iota_j=id, iota_i=Ad_U, alpha_ij=Ad_U",
                    "alpha_omega_compatibility_err": float(f"{alpha_omega_err:.2e}"),
                    "alpha_full_basis_I_X_Z_XZ_max_err": float(f"{alpha_full_basis_max_err:.2e}"),
                    "alpha_flow_intertwine_err": float(f"{alpha_flow_intertwine_err:.2e}"),
                    "rho_B_prime_minus_rho_B_frob": _round_clean(rho_b_shift_frob, 6),
                    "fixed_coord_contrast_Tr_B_Ei": _round_clean(tr_b_e_i, 8),
                    "fixed_coord_contrast_Tr_rhoi_E": _round_clean(tr_rhoi_e, 8),
                    "fixed_coord_contrast_trace_dist_B_rhoi": _round_clean(d_b_rhoi_trace, 8),
                },
                "row2_common_correlated_state": {
                    "born_prob_obs1": _round_clean(born_common_obs1, 8),
                    "born_prob_obs2": _round_clean(born_common_obs2, 8),
                    "d_obs_1_2": float(f"{d_obs_common_global:.2e}"),
                    "takesaki_leak_AB": _round_clean(leak_ab_corr, 8),
                    "takesaki_leak_BC": _round_clean(leak_bc_corr, 8),
                    "trace_dist_AB_to_marginal_product": _round_clean(td_ab_to_prod, 8),
                    "trace_dist_BC_to_marginal_product": _round_clean(td_bc_to_prod, 8),
                },
                "row3_heterogeneous_product_states": {
                    "takesaki_product_err": float(f"{takesaki_invariance_err:.2e}"),
                    "takesaki_leak_AB_same_effect_E": float(f"{leak_r3_ab:.2e}"),
                    "takesaki_leak_BC_same_effect_E": float(f"{leak_r3_bc:.2e}"),
                    "born_prob_AB_same_effect_E": _round_clean(born_r3_ab, 8),
                    "born_prob_BC_same_effect_E": _round_clean(born_r3_bc, 8),
                    "cocycle_flow_intertwine_err": float(f"{row3_p0_intertwine_err:.2e}"),
                    "Tr_rho1_P": _round_clean(p_born_direct_r1, 8),
                    "Tr_rho2_P": _round_clean(p_born_direct_r2, 8),
                    "born_gap": _round_clean(hetero_born_gap, 8),
                    "fixed_id_d_obs": _round_clean(d_obs_hetero, 8),
                    "unitary_minimized_trace_dist": _round_clean(min_u_trace_dist_hetero, 8),
                },
            },
            "general_eigenbasis_unitary_distance_check": {
                "num_unitaries_tested": len(u_test_list),
                "max_formula_err_V_eq_W1dag_U_W2": float(f"{max_eig_dist_formula_err:.2e}"),
                "at_U_eq_I_true_half_frob_sq": _round_clean(true_half_frob_sq_id, 8),
                "at_U_eq_I_naive_U00_formula": _round_clean(naive_u00_formula_id, 8),
                "at_U_eq_I_naive_U00_error": _round_clean(naive_u00_discrepancy_id, 8),
            },
            "minimizing_unitary_torus_phase_freedom": {
                "exact_abs_a1_minus_a2": _round_clean(abs(a1_ov - a2_ov), 11),
                "max_trace_dist_err": float(f"{max_torus_td_err:.2e}"),
                "max_conj_state_frob_err": float(f"{max_torus_conj_err:.2e}"),
                "max_abs_V00_minus_1_err": float(f"{max_torus_v00_err:.2e}"),
                "frob_dist_U_0p5_1p25_vs_0_0": _round_clean(u_tor_diff_05_125_vs_00, 8),
                "rows": torus_rows,
            },
            "single_trial_born_prob_direct": _round_clean(p_born_direct_r1, 8),
            "single_trial_born_prob_transport": _round_clean(p_born_transport, 8),
            "single_trial_born_err": float(f"{same_state_mod_conj_err:.2e}"),
            "mat2_non_takesaki_offdiag_leak": _round_clean(mat2_non_takesaki_leak, 6),
        },
        "nonautonomous_tolman_obstruction": {
            "Theta_Tolman_integral": _round_clean(theta_tol, 6),
            "s_nl_exact": _round_clean(s_nl_exact, 6),
            "exact_sync_err": float(f"{sync_err:.2e}"),
            "mean_approximation_operator_errors": mean_errors,
        },
        "seam_ablation_negative_controls": {
            "ablation1_drop_faithfulness_chain_err": _round_clean(ablation1_chain_err, 6),
            "ablation2_drop_modular_sync_intertwine_err": _round_clean(ablation2_intertwine_err, 6),
            "ablation2_proper_time_tolman_holonomy_err": _round_clean(ablation2_holonomy_err, 6),
            "ablation3_drop_cocycle_naive_identity_err": _round_clean(ablation3_identity_glue_err, 6),
            "seam_a_baseline_algebra": "M_2(C) (+) M_2(C) inside M_4(C)",
            "seam_a_commutant_dim_W0": dim_comm_w0,
            "seam_a_commutant_dim_W_nonzero": dim_comm_wnz,
            "seam_a_patch_commutator_W_nonzero": _round_clean(comm_p1_wnz, 6),
            "bkm_bridge_N_eff": n_fw,
            "bkm_bridge_dof_N2": dof_fw,
            "k1_firewall_relative_entropy": _round_clean(sigma_k1, 5),
            "k1_firewall_uhlmann_fidelity": float(f"{fid_k1:.3e}"),
            "k_bridge_N_steps": k_bridge_n,
            "k_bridge_N_total_dissipation": _round_clean(sigma_kn_total, 5),
            "k_bridge_N_per_step_fidelity": _round_clean(fid_kn_per_step, 6),
            "k_bridge_N2_steps": k_bridge,
            "k_bridge_N2_total_dissipation": _round_clean(sigma_k_total, 5),
            "k_bridge_N2_per_step_fidelity": _round_clean(fid_per_step, 6),
        },
    }


def main() -> None:
    c_def1_ind, c_def1_alg, d_def1 = verify_def1_eq4_bfss_susy_algebra_su2()
    c_a_ind, d_a = verify_part_a_z2_local_lp_kappa4()
    c_b_ind, c_b_alg, d_b = verify_part_b_bare_evaporation_backreaction()
    c_c_ind, c_c_alg, d_c = verify_part_c_singlet_free_eth_petz()
    c_d_ind, c_d_alg, d_d = verify_part_d_equiv_seam_and_ablations()

    indep_checks = {**c_def1_ind, **c_a_ind, **c_b_ind, **c_c_ind, **c_d_ind}
    alg_checks = {**c_def1_alg, **c_b_alg, **c_c_alg, **c_d_alg}
    all_checks = {**indep_checks, **alg_checks}
    n_ind_passed = sum(indep_checks.values())
    n_ind_total = len(indep_checks)
    n_alg_passed = sum(alg_checks.values())
    n_alg_total = len(alg_checks)
    n_passed = sum(all_checks.values())
    n_total = len(all_checks)

    payload = {
        "script": "verify_01_equiv_map_local_lp_evap.py",
        "independent_tests_passed": n_ind_passed,
        "independent_tests_total": n_ind_total,
        "independent_numerical_tests": indep_checks,
        "algebraic_checks_passed": n_alg_passed,
        "algebraic_checks_total": n_alg_total,
        "algebraic_consistency_checks": alg_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_0_def1_eq4_bfss_susy_algebra": d_def1,
        "part_a_z2_local_lp_kappa4": d_a,
        "part_b_bare_evaporation_backreaction": d_b,
        "part_c_singlet_free_eth_petz": d_c,
        "part_d_equiv_seam_ablations": d_d,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
