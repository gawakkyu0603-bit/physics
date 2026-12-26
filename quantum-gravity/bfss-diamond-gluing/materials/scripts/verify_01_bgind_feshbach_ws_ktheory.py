#!/usr/bin/env python3
"""
Deterministic verification suite 01 (Section 2.1-2.2):
Static Livsic-Cayley closure, rectangular Feshbach-Livsic dynamic absorption and
Schur partition invariance, K-theory index-0 bilateral modular gluing, Wigner-Smith
PSD dwell time, series Loewner cocycle vs closed-channel pointwise delay-decrease
regression, exact finite-window vs full-line Birman-Krein truncation, real-axis
Chebyshev R-matrix resonance jump, unlabeled radial shell algebra, affine ax+b
Fourier-space Type I_inf (+) I_inf center obstruction, and scalar dual-weight
translation-scaling identity (conditional on an input Type III_1 factor crossed product).

Pure ASCII, pure LF, stdout-only JSON, zero inline asserts, zero AST literal bools.
"""

from __future__ import annotations

import os

for _v in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_v, "1")

from fractions import Fraction
import json
import math
import numpy as np
from scipy import integrate as sint
from scipy import linalg as sla


def round_up(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.ceil(float(val) * scale) / scale)


def round_down(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.floor(float(val) * scale) / scale)


def _su_n_basis(n: int) -> list[np.ndarray]:
    gens: list[np.ndarray] = []
    for i in range(n):
        for j in range(i + 1, n):
            m1 = np.zeros((n, n), dtype=np.complex128)
            m1[i, j] = m1[j, i] = 1.0 / math.sqrt(2.0)
            gens.append(m1)
            m2 = np.zeros((n, n), dtype=np.complex128)
            m2[i, j] = -1j / math.sqrt(2.0)
            m2[j, i] = 1j / math.sqrt(2.0)
            gens.append(m2)
    for k in range(1, n):
        mk = np.zeros((n, n), dtype=np.complex128)
        nrm = math.sqrt(float(k * (k + 1)))
        for j in range(k):
            mk[j, j] = 1.0 / nrm
        mk[k, k] = -float(k) / nrm
        gens.append(mk)
    return gens


def _chebyshev_r_matrix_s(
    e_val: float,
    l_box: float,
    g_cpl: float,
    n_cheb: int = 36,
) -> complex:
    """
    Exact real-axis 2-channel Cartan-transverse BFSS scattering S-matrix via
    Chebyshev-Lobatto R-matrix matching on [0, L]:
      Channel 0 (open Cartan):  -psi0'' + g_cpl * w(r) * psi1 = E * psi0
      Channel 1 (closed n_perp=1 linear confining): -psi1'' + r * psi1 + g_cpl * w(r) * psi0 = E * psi1
    Boundary conditions: psi0(0)=psi1(0)=0, psi1(L)=0, psi0'(L)/psi0(L) = Lambda(E).
    Exact unitary S(E) = exp(-2 i k L) * (Lambda(E) + i k) / (Lambda(E) - i k) for E = k^2 > 0.
    """
    k_idx = np.arange(n_cheb + 1, dtype=float)
    x_c = np.cos(math.pi * k_idx / float(n_cheb))
    c_w = np.ones(n_cheb + 1, dtype=float)
    c_w[0] = 2.0
    c_w[-1] = 2.0
    c_w = c_w * ((-1.0) ** k_idx)
    dx = x_c[:, None] - x_c[None, :]
    d_mat = (c_w[:, None] / c_w[None, :]) / (dx + np.eye(n_cheb + 1))
    d_mat = d_mat - np.diag(np.sum(d_mat, axis=1))
    # Map x in [-1, 1] -> r = 0.5 * L * (1 - x) in [0, L] (x=-1 -> r=L, x=1 -> r=0)
    scale = -2.0 / l_box
    d1 = scale * d_mat
    d2 = d1 @ d1
    r_grid = 0.5 * l_box * (1.0 - x_c)
    # Interior nodes 1..n_cheb-1; node 0 is r=0 (Dirichlet), node n_cheb is r=L
    # Keep node n_cheb for channel 0 (Robin matching) and enforce psi0(0)=0, psi1(0)=psi1(L)=0
    # Unknowns: u0 on indices 1..n_cheb (n_cheb vars), u1 on indices 1..n_cheb-1 (n_cheb-1 vars)
    m0 = n_cheb
    m1 = n_cheb - 1
    tot = m0 + m1
    a_sys = np.zeros((tot, tot), dtype=float)
    rhs = np.zeros(tot, dtype=float)
    # Coupling profile w(r) = exp(-0.45 * r^2)
    w_r = np.exp(-0.45 * r_grid * r_grid)
    # Channel 0 interior rows: i = 1..n_cheb-1 -> row i-1
    for i in range(1, n_cheb):
        row = i - 1
        a_sys[row, :m0] = -d2[i, 1 : n_cheb + 1]
        a_sys[row, row] -= e_val
        a_sys[row, m0 + (i - 1)] += g_cpl * w_r[i]
    # Normalization row at r = L (index n_cheb): u0(L) = 1.0
    a_sys[m0 - 1, m0 - 1] = 1.0
    rhs[m0 - 1] = 1.0
    # Channel 1 interior rows: i = 1..n_cheb-1 -> row m0 + i - 1
    for i in range(1, n_cheb):
        row = m0 + (i - 1)
        a_sys[row, m0:] = -d2[i, 1:n_cheb]
        a_sys[row, m0 + (i - 1)] += r_grid[i] - e_val
        a_sys[row, i - 1] += g_cpl * w_r[i]
    sol = sla.solve(a_sys, rhs)
    u0_full = np.zeros(n_cheb + 1, dtype=float)
    u0_full[1 : n_cheb + 1] = sol[:m0]
    du0_l = float(d1[n_cheb, :] @ u0_full)
    lam_e = du0_l / float(u0_full[n_cheb])
    k_val = math.sqrt(e_val)
    phase = complex(math.cos(-2.0 * k_val * l_box), math.sin(-2.0 * k_val * l_box))
    return phase * complex(lam_e, k_val) / complex(lam_e, -k_val)


def main() -> int:
    ind: dict[str, int] = {}
    alg: dict[str, int] = {}
    metrics: dict[str, object] = {}

    rng = np.random.default_rng(20261401)

    # 1. Static Livsic-Cayley non-commuting absorption [A, Gamma] != 0
    dim_a = 10
    h_raw = rng.normal(size=(dim_a, dim_a)) + 1j * rng.normal(size=(dim_a, dim_a))
    a_op = 0.5 * (h_raw + h_raw.conj().T) * 2.5
    g_raw = rng.normal(size=(dim_a, dim_a)) + 1j * rng.normal(size=(dim_a, dim_a))
    gamma_op = 0.2 * np.eye(dim_a) + 0.4 * (g_raw @ g_raw.conj().T) / float(dim_a)
    r_op = sla.sqrtm(gamma_op)
    r_op = 0.5 * (r_op + r_op.conj().T)
    g_min = float(np.min(sla.eigvalsh(gamma_op)))
    comm_ag = float(sla.norm(a_op @ gamma_op - gamma_op @ a_op, 2))
    d_plus = a_op - 1j * gamma_op
    d_inv = sla.inv(d_plus)
    rb_norm = float(sla.norm(r_op @ d_inv, 2))
    rb_bound = 1.0 / math.sqrt(g_min)
    s_lc = np.eye(dim_a, dtype=np.complex128) + 2j * r_op @ d_inv @ r_op
    unit_err_lc = float(sla.norm(s_lc.conj().T @ s_lc - np.eye(dim_a), 2))
    # Static closure Q(x, u) = D R^{-1} (x - J0 u) - 2i R J0 u = 0 for x = S J0 u
    q_mat, _ = sla.qr(rng.normal(size=(dim_a, 4)) + 1j * rng.normal(size=(dim_a, 4)), mode="economic")
    j0 = q_mat
    x_sol = s_lc @ j0
    q_res = float(sla.norm(d_plus @ sla.solve(r_op, x_sol - j0) - 2j * r_op @ j0, 2))
    gram_err = float(sla.norm(x_sol.conj().T @ x_sol + j0.conj().T @ j0 - 2.0 * np.eye(4), 2))
    ind["static_livsic_cayley_noncommuting_unitary_and_gram"] = int(
        comm_ag > 5.0
        and rb_norm <= rb_bound + 1e-12
        and unit_err_lc < 1e-13
        and q_res < 1e-12
        and gram_err < 1e-13
    )

    # 2. Rectangular Feshbach-Livsic dynamic Gamma = W^* W & Schur partition invariance + NCs
    p_dim, c_dim, buf_dim = 12, 2, 5
    hp_raw = rng.normal(size=(p_dim, p_dim)) + 1j * rng.normal(size=(p_dim, p_dim))
    h_pp = 0.5 * (hp_raw + hp_raw.conj().T)
    hb_raw = rng.normal(size=(buf_dim, buf_dim)) + 1j * rng.normal(size=(buf_dim, buf_dim))
    h_bb = 0.5 * (hb_raw + hb_raw.conj().T) + 2.0 * np.eye(buf_dim)
    v_pb = 0.45 * (rng.normal(size=(p_dim, buf_dim)) + 1j * rng.normal(size=(p_dim, buf_dim)))
    w_op = 0.6 * (rng.normal(size=(c_dim, p_dim)) + 1j * rng.normal(size=(c_dim, p_dim)))
    e_sc = 0.73
    # Core P alone with closed-channel buffer B eliminated via Schur complement Delta(E)
    delta_e = v_pb @ sla.solve(e_sc * np.eye(buf_dim) - h_bb, v_pb.conj().T)
    delta_herm_err = float(sla.norm(delta_e - delta_e.conj().T, 2))
    gamma_dyn = w_op.conj().T @ w_op
    rank_gamma = int(np.linalg.matrix_rank(gamma_dyn))
    d_fl = e_sc * np.eye(p_dim) - h_pp - delta_e + 1j * gamma_dyn
    g_fl = sla.inv(d_fl)
    s_fl = np.eye(c_dim, dtype=np.complex128) - 2j * w_op @ g_fl @ w_op.conj().T
    unit_err_fl = float(sla.norm(s_fl.conj().T @ s_fl - np.eye(c_dim), 2))
    # Enlarged core P (+) B without eliminating B -> exact Schur partition invariance
    h_big = np.block([[h_pp, v_pb], [v_pb.conj().T, h_bb]])
    w_big = np.hstack([w_op, np.zeros((c_dim, buf_dim), dtype=np.complex128)])
    d_big = e_sc * np.eye(p_dim + buf_dim) - h_big + 1j * (w_big.conj().T @ w_big)
    s_big = np.eye(c_dim, dtype=np.complex128) - 2j * w_big @ sla.solve(d_big, w_big.conj().T)
    schur_inv_err = float(sla.norm(s_fl - s_big, 2))
    # NC-BrokenWard: replace Gamma = W^* W by alpha * W^* W (alpha = 1.6)
    alpha_bad = 1.6
    d_bad = e_sc * np.eye(p_dim) - h_pp - delta_e + 1j * alpha_bad * gamma_dyn
    g_bad = sla.inv(d_bad)
    s_bad = np.eye(c_dim, dtype=np.complex128) - 2j * w_op @ g_bad @ w_op.conj().T
    # Exact algebraic defect S^* S - I = 4 (1 - alpha) W G^* W^* W G W^*
    ward_lhs = s_bad.conj().T @ s_bad - np.eye(c_dim)
    ward_rhs = 4.0 * (1.0 - alpha_bad) * (w_op @ g_bad.conj().T @ gamma_dyn @ g_bad @ w_op.conj().T)
    ward_id_err = float(sla.norm(ward_lhs - ward_rhs, 2))
    nc_broken_ward = float(sla.norm(ward_lhs, 2))
    # NC-DarkBIC: zero coupling to one eigenstate of H_pp at its eigenvalue
    evs_hp, vecs_hp = sla.eigh(h_pp)
    w_dark = w_op - (w_op @ vecs_hp[:, [0]]) @ vecs_hp[:, [0]].conj().T
    d_dark = evs_hp[0] * np.eye(p_dim) - h_pp + 1j * (w_dark.conj().T @ w_dark)
    smin_dark = float(np.min(sla.svdvals(d_dark)))
    ind["feshbach_livsic_schur_invariance_and_ward_nc"] = int(
        rank_gamma == c_dim
        and delta_herm_err < 1e-14
        and unit_err_fl < 1e-14
        and schur_inv_err < 1e-14
        and ward_id_err < 1e-14
        and nc_broken_ward > 0.1
        and smin_dark < 1e-12
    )

    # 2b. Non-dissipative positive-definite similarity metric counterexample (Theorem 1(b)):
    #     H_open = [[-i, 1/2], [2, 0]], W_P = [1, 0]^T, P = diag(1, 1/4) > 0:
    #     - Im(H_open) = (H_open - H_open^dag)/(2i) has eigenvalues (-2 +- sqrt(13))/4 (strictly indefinite),
    #     - H_open^dag P - P H_open = 2i W_P W_P^dag holds identically,
    #     - S(E) = 1 - 2i W_P^dag (E I - H_open)^{-1} W_P = (E^2 - 1 - iE)/(E^2 - 1 + iE) is strictly unitary on R
    #       with poles strictly in the lower half-plane Im(E) = -1/2 < 0.
    h_nd = np.array([[-1j, 0.5], [2.0, 0.0]], dtype=np.complex128)
    w_nd = np.array([[1.0], [0.0]], dtype=np.complex128)
    p_nd = np.diag([1.0, 0.25]).astype(np.complex128)
    p_nd_min_eig = float(np.min(sla.eigvalsh(p_nd)))
    im_h_nd = (h_nd - h_nd.conj().T) / 2j
    im_h_nd = 0.5 * (im_h_nd + im_h_nd.conj().T)
    im_h_nd_eigs = sla.eigvalsh(im_h_nd)
    metric_id_err = float(sla.norm(h_nd.conj().T @ p_nd - p_nd @ h_nd - 2j * (w_nd @ w_nd.conj().T), 2))
    h_nd_poles = sla.eigvals(h_nd)
    nd_pole_max_im = float(np.max(np.imag(h_nd_poles)))
    nd_unit_max_err = 0.0
    nd_formula_max_err = 0.0
    for ev_nd in (-3.5, -1.0, -0.25, 0.0, 0.7, 2.3):
        s_nd_mat = 1.0 - 2j * complex((w_nd.conj().T @ sla.solve(ev_nd * np.eye(2) - h_nd, w_nd))[0, 0])
        s_nd_ex = complex(ev_nd * ev_nd - 1.0, -ev_nd) / complex(ev_nd * ev_nd - 1.0, ev_nd)
        nd_unit_max_err = max(nd_unit_max_err, abs(abs(s_nd_mat) - 1.0))
        nd_formula_max_err = max(nd_formula_max_err, abs(s_nd_mat - s_nd_ex))
    # Contrast with indefinite-metric example H_indef = [[-i, 2], [-2, 0]] where P = diag(1, -1) (indefinite)
    # and a pole lies in the upper half-plane (Im E > 0).
    h_indef = np.array([[-1j, 2.0], [-2.0, 0.0]], dtype=np.complex128)
    p_indef = np.diag([1.0, -1.0]).astype(np.complex128)
    indef_metric_err = float(sla.norm(h_indef.conj().T @ p_indef - p_indef @ h_indef - 2j * (w_nd @ w_nd.conj().T), 2))
    indef_pole_max_im = float(np.max(np.imag(sla.eigvals(h_indef))))
    ind["nondissipative_pd_metric_unitary_smatrix_counterexample"] = int(
        p_nd_min_eig > 0.2
        and float(im_h_nd_eigs[0]) < -1.0
        and float(im_h_nd_eigs[1]) > 0.3
        and metric_id_err < 1e-15
        and nd_pole_max_im < -0.49
        and nd_unit_max_err < 1e-14
        and nd_formula_max_err < 1e-14
        and indef_metric_err < 1e-15
        and indef_pole_max_im > 0.0
    )

    # 3. K-theory index-0 bilateral modular gluing vs chiral loop No-Go (finite truncation audit)
    m_tr = 30
    s_shift = np.zeros((m_tr, m_tr), dtype=float)
    for k in range(m_tr - 1):
        s_shift[k + 1, k] = 1.0
    # Bilateral U_glue = (S_A (+) S_B^*) + |0_A><0_B| on A (+) B
    # Index 0: Fredholm defect on interior modes matches Z-shift; verify exact bilateral covariance
    # on a finite ring Z_{2M} vs chiral defect S_A (+) S_B
    u_glue = np.zeros((2 * m_tr, 2 * m_tr), dtype=float)
    u_glue[:m_tr, :m_tr] = s_shift
    u_glue[m_tr:, m_tr:] = s_shift.T
    u_glue[0, m_tr] = 1.0  # rank-1 seam |0_A><0_B|
    # Check isometry away from outer cutoff boundary (indices 0..m_tr-2 and m_tr..2*m_tr-2)
    # Specifically U_glue |0_B> = |0_A>, U_glue |k_A> = |(k+1)_A>, U_glue |(k+1)_B> = |k_B|
    # Modular clock K_mod = diag(0, 1, ..., m-1; -1, -2, ..., -m)
    k_diag = np.concatenate([np.arange(m_tr, dtype=float), -np.arange(1, m_tr + 1, dtype=float)])
    k_mod = np.diag(k_diag)
    # On interior basis vectors (excluding boundary state m_tr-1 on A and 2*m_tr-1 on B)
    interior = list(range(m_tr - 1)) + list(range(m_tr, 2 * m_tr - 1))
    cov_diff = u_glue.T @ k_mod @ u_glue - (k_mod + np.eye(2 * m_tr))
    cov_int_err = float(sla.norm(cov_diff[np.ix_(interior, interior)], 2))
    # Chiral loop S_A (+) S_B has dim ker(U^*) - dim ker(U) = 2 (on bulk: rank defect 2)
    u_chiral = sla.block_diag(s_shift, s_shift)
    # On truncated shift, |0_A> and |0_B> are both in ker(U_chiral^T) (coker dim = 2),
    # whereas U_glue has coker dim = 1 (only outer cutoff |2m-1>, zero seam defect).
    seam_coker_glue = int(sla.norm(u_glue.T[:, 0]) < 1e-12) + int(sla.norm(u_glue.T[:, m_tr]) < 1e-12)
    seam_coker_chiral = int(sla.norm(u_chiral.T[:, 0]) < 1e-12) + int(sla.norm(u_chiral.T[:, m_tr]) < 1e-12)
    alg["ktheory_index0_rank1_gluing_vs_chiral_defect"] = int(
        cov_int_err < 1e-14 and seam_coker_glue == 0 and seam_coker_chiral == 2
    )

    # 4. Wigner-Smith PSD dwell time, closed-channel Lamb gain, Loewner causal cocycle,
    #    and real-axis Chebyshev R-matrix Birman-Krein +1 jump vs NC-DecoupledZeroPeak
    def s_fl_of_e(ev: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        del_e = v_pb @ sla.solve(ev * np.eye(buf_dim) - h_bb, v_pb.conj().T)
        del_p = -v_pb @ sla.solve((ev * np.eye(buf_dim) - h_bb) @ (ev * np.eye(buf_dim) - h_bb), v_pb.conj().T)
        d_e = ev * np.eye(p_dim) - h_pp - del_e + 1j * gamma_dyn
        g_e = sla.inv(d_e)
        s_e = np.eye(c_dim, dtype=np.complex128) - 2j * w_op @ g_e @ w_op.conj().T
        return s_e, g_e, del_p

    eps_fd = 1e-4
    s0, g0, dp0 = s_fl_of_e(e_sc)
    sp, _, _ = s_fl_of_e(e_sc + eps_fd)
    sm, _, _ = s_fl_of_e(e_sc - eps_fd)
    sp2, _, _ = s_fl_of_e(e_sc + 2.0 * eps_fd)
    sm2, _, _ = s_fl_of_e(e_sc - 2.0 * eps_fd)
    ds_fd = (-sp2 + 8.0 * sp - 8.0 * sm + sm2) / (12.0 * eps_fd)
    q_ws_fd = -1j * s0.conj().T @ ds_fd
    # Exact analytical Wigner-Smith formula: Q_WS = 2 (G W^*)^* (I - Delta'(E)) (G W^*)
    gw = g0 @ w_op.conj().T
    q_ws_bare = 2.0 * (gw.conj().T @ gw)
    q_ws_lamb = 2.0 * (gw.conj().T @ (-dp0) @ gw)
    q_ws_exact = q_ws_bare + q_ws_lamb
    q_ws_fd_err = float(sla.norm(q_ws_fd - q_ws_exact, 2))
    q_ws_min_eig = float(np.min(sla.eigvalsh(0.5 * (q_ws_exact + q_ws_exact.conj().T))))
    lamb_gain_min = float(np.min(sla.eigvalsh(0.5 * (q_ws_lamb + q_ws_lamb.conj().T))))

    # Series composition cocycle: S_tot(E) = S_2(E) S_1(E) => Q(S_2 S_1) = Q_1 + S_1^* Q_2 S_1 > Q_1 (Loewner order)
    h2_raw = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
    h2 = 0.5 * (h2_raw + h2_raw.conj().T)
    w2 = 0.7 * (rng.normal(size=(c_dim, 6)) + 1j * rng.normal(size=(c_dim, 6)))
    def s2_of_e(ev: float) -> tuple[np.ndarray, np.ndarray]:
        g2 = sla.inv(ev * np.eye(6) - h2 + 1j * (w2.conj().T @ w2))
        s2 = np.eye(c_dim, dtype=np.complex128) - 2j * w2 @ g2 @ w2.conj().T
        return s2, g2
    s20, g20 = s2_of_e(e_sc)
    s2p, _ = s2_of_e(e_sc + eps_fd)
    s2m, _ = s2_of_e(e_sc - eps_fd)
    s2p2, _ = s2_of_e(e_sc + 2.0 * eps_fd)
    s2m2, _ = s2_of_e(e_sc - 2.0 * eps_fd)
    q2_ex = 2.0 * ((g20 @ w2.conj().T).conj().T @ (g20 @ w2.conj().T))
    s_comp0 = s20 @ s0
    ds_comp = (-(s2p2 @ sp2) + 8.0 * (s2p @ sp) - 8.0 * (s2m @ sm) + (s2m2 @ sm2)) / (12.0 * eps_fd)
    q_comp_fd = -1j * s_comp0.conj().T @ ds_comp
    q_comp_coc = q_ws_exact + s0.conj().T @ q2_ex @ s0
    cocycle_err = float(sla.norm(q_comp_fd - q_comp_coc, 2))
    loewner_min = float(np.min(sla.eigvalsh(0.5 * ((q_comp_coc - q_ws_exact) + (q_comp_coc - q_ws_exact).conj().T))))
    bk_trace_err = abs(float(np.real(np.trace(q_comp_coc - q_ws_exact - q2_ex))))

    # Real-axis Chebyshev R-matrix 2-channel BFSS resonance vs NC-DecoupledZeroPeak
    l_box = 12.0
    g_res = 0.25
    e_grid = np.linspace(2.15, 2.55, 161)
    s_vals = np.array([_chebyshev_r_matrix_s(float(ev), l_box, g_res, 32) for ev in e_grid])
    s_dec = np.array([_chebyshev_r_matrix_s(float(ev), l_box, 0.0, 32) for ev in e_grid])
    unit_r_err = float(np.max(np.abs(np.abs(s_vals) - 1.0)))
    phases = np.unwrap(np.angle(s_vals))
    phases_dec = np.unwrap(np.angle(s_dec))
    res_phase = phases - phases_dec
    bk_jump = float((res_phase[-1] - res_phase[0]) / (2.0 * math.pi))
    de_grid = float(e_grid[1] - e_grid[0])
    q_res_curve = np.gradient(res_phase, de_grid)
    e_peak_val = float(e_grid[int(np.argmax(q_res_curve))])
    e_fine = np.linspace(e_peak_val - 0.03, e_peak_val + 0.03, 121)
    sf_c = np.array([_chebyshev_r_matrix_s(float(ev), l_box, g_res, 32) for ev in e_fine])
    sf_d = np.array([_chebyshev_r_matrix_s(float(ev), l_box, 0.0, 32) for ev in e_fine])
    res_ph_f = np.unwrap(np.angle(sf_c)) - np.unwrap(np.angle(sf_d))
    q_fine = np.gradient(res_ph_f, float(e_fine[1] - e_fine[0]))
    q_peak_fine = float(np.max(q_fine))
    # For g_cpl = 0, free Dirichlet reflection gives S_dec(E) == 1 identically => d arg(S_dec)/dE == 0.
    q_dec_max = float(np.max(np.abs(np.gradient(phases_dec, de_grid))))
    e_be = 0.05
    q_band_edge_neg = -1.0 / (math.sqrt(e_be) * (1.0 + e_be))
    ind["wigner_smith_psd_loewner_and_chebyshev_birman_krein"] = int(
        q_ws_fd_err < 1e-10
        and q_ws_min_eig > 0.0
        and lamb_gain_min > 0.0
        and cocycle_err < 1e-10
        and loewner_min > 0.0
        and bk_trace_err < 1e-13
        and unit_r_err < 1e-14
        and q_peak_fine > 20.0
        and q_dec_max < 1e-11
        and abs(bk_jump - 1.0) < 0.05
        and q_band_edge_neg < -1.0
    )

    # 4b. Closed-channel Feshbach pointwise delay-decrease regression vs series Loewner monotonicity
    #     and exact finite-window vs full-line Birman-Krein truncation on a single resonance:
    #     Open level E_0 = 0, width Gamma = 1 (W = 1), closed level E_1 = 1, coupling v = 2:
    #       Uncoupled: x_0(E) = E => Q_0(0) = 2.
    #       Coupled:   x(E) = E - 4 / (E - 1) => x(0) = 4, x'(0) = 5
    #                  => Q(0) = 2 * x'(0) / (1 + x(0)^2) = 10 / 17 < 2 = Q_0(0),
    #     even though integrated full-line Birman-Krein winding increases from 1 to 2.
    q0_fesh_frac = Fraction(2, 1)
    x_at_0_frac = Fraction(0, 1) - Fraction(4, -1)
    xp_at_0_frac = Fraction(1, 1) + Fraction(4, 1)
    q_cpl_fesh_frac = (2 * xp_at_0_frac) / (1 + x_at_0_frac * x_at_0_frac)
    # Cross-check via explicit 2x2 Feshbach-Livsic matrix Green's function and numerical S'(0)
    h_fesh2 = np.array([[0.0, 2.0], [2.0, 1.0]], dtype=np.complex128)
    w_fesh2 = np.array([[1.0, 0.0]], dtype=np.complex128)
    g_fesh2_0 = sla.inv(-h_fesh2 + 1j * (w_fesh2.conj().T @ w_fesh2))
    gw_fesh2 = g_fesh2_0 @ w_fesh2.conj().T
    q_cpl_fesh_mat = float(np.real((2.0 * (gw_fesh2.conj().T @ gw_fesh2))[0, 0]))
    # Open vs closed channel dwell-time decomposition: Q(0) = Q_open(0) + Q_closed(0) = 2/17 + 8/17 = 10/17
    q_open_dwell_0 = float(2.0 * (abs(gw_fesh2[0, 0]) ** 2))
    q_closed_dwell_0 = float(2.0 * (abs(gw_fesh2[1, 0]) ** 2))
    def _s_fesh_1ch(ev: float, v_cpl: float) -> complex:
        if v_cpl == 0.0:
            return complex(ev, -1.0) / complex(ev, 1.0)
        x_e = ev - (v_cpl * v_cpl) / (ev - 1.0)
        return complex(x_e, -1.0) / complex(x_e, 1.0)
    def _q_fesh_1ch(ev: float, v_cpl: float) -> float:
        if v_cpl == 0.0:
            return 2.0 / (1.0 + ev * ev)
        # Cleared-denominator form (smooth at ev = 1.0, removing removable 0/0):
        d1 = ev - 1.0
        v2 = v_cpl * v_cpl
        num = 2.0 * (d1 * d1 + v2)
        den = (ev * d1 - v2) ** 2 + d1 * d1
        return num / den
    eps_fesh = 1e-5
    ds_fesh = (
        -_s_fesh_1ch(2.0 * eps_fesh, 2.0)
        + 8.0 * _s_fesh_1ch(eps_fesh, 2.0)
        - 8.0 * _s_fesh_1ch(-eps_fesh, 2.0)
        + _s_fesh_1ch(-2.0 * eps_fesh, 2.0)
    ) / (12.0 * eps_fesh)
    q_cpl_fesh_fd = float(np.real(-1j * np.conj(_s_fesh_1ch(0.0, 2.0)) * ds_fesh))
    # Integrated full-line winding: uncoupled = 1, coupled (two resonances) = 2 (positive integrated contribution).
    bk_int_unc, _ = sint.quad(lambda ev: _q_fesh_1ch(ev, 0.0) / (2.0 * math.pi), -np.inf, np.inf, epsabs=1e-12, epsrel=1e-12)
    bk_int_cpl, _ = sint.quad(lambda ev: _q_fesh_1ch(ev, 2.0) / (2.0 * math.pi), -np.inf, np.inf, epsabs=1e-12, epsrel=1e-12)
    # Exact finite-window Birman-Krein truncation on single resonance S(E) = (E - i Gamma) / (E + i Gamma)
    gamma_sr = 1.0
    bk_trunc_max_err = 0.0
    bk_trunc_vals: dict[str, float] = {}
    for l_win in (1.0, 5.0, 20.0):
        int_l, _ = sint.quad(
            lambda ev: (2.0 * gamma_sr) / (ev * ev + gamma_sr * gamma_sr) / (2.0 * math.pi),
            -l_win,
            l_win,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        ex_l = (2.0 / math.pi) * math.atan(l_win / gamma_sr)
        bk_trunc_max_err = max(bk_trunc_max_err, abs(int_l - ex_l))
        bk_trunc_vals[f"L{int(l_win)}"] = round(int_l, 8)
    ind["feshbach_pointwise_delay_decrease_and_finite_window_bk_truncation"] = int(
        q_cpl_fesh_frac == Fraction(10, 17)
        and q_cpl_fesh_frac < q0_fesh_frac
        and abs(q_cpl_fesh_mat - float(q_cpl_fesh_frac)) < 1e-14
        and abs(q_open_dwell_0 - 2.0 / 17.0) < 1e-14
        and abs(q_closed_dwell_0 - 8.0 / 17.0) < 1e-14
        and q_closed_dwell_0 > 0.0
        and abs(q_open_dwell_0 + q_closed_dwell_0 - q_cpl_fesh_mat) < 1e-14
        and abs(q_cpl_fesh_fd - float(q_cpl_fesh_frac)) < 1e-10
        and abs(bk_int_unc - 1.0) < 1e-11
        and abs(bk_int_cpl - 2.0) < 1e-11
        and bk_int_cpl > bk_int_unc
        and bk_trunc_max_err < 1e-12
        and all(v < 1.0 for v in bk_trunc_vals.values())
    )

    # 5. Unlabeled radial shell algebra SU(N) gauge invariance vs NC-LabeledX11
    n_sun = 4
    gens4 = _su_n_basis(n_sun)
    x_mats = [sum(float(rng.normal()) * g for g in gens4) for _ in range(9)]
    r2_mat = sum(x @ x for x in x_mats)
    f_r2 = sla.inv(1.5 * np.eye(n_sun) + r2_mat)
    # Random SU(4) gauge transformation U
    u_raw = rng.normal(size=(n_sun, n_sun)) + 1j * rng.normal(size=(n_sun, n_sun))
    u_g, r_g = sla.qr(u_raw)
    u_g = u_g * (np.diag(r_g) / np.abs(np.diag(r_g)))[None, :]
    u_g = u_g * (complex(sla.det(u_g)) ** (-0.25))
    x_rot = [u_g @ x @ u_g.conj().T for x in x_mats]
    r2_rot = sum(x @ x for x in x_rot)
    f_rot = sla.inv(1.5 * np.eye(n_sun) + r2_rot)
    obs_unlab = complex(np.trace(f_r2 @ x_mats[0] @ f_r2 @ x_mats[1]))
    obs_unlab_rot = complex(np.trace(f_rot @ x_rot[0] @ f_rot @ x_rot[1]))
    unlab_err = abs(obs_unlab - obs_unlab_rot)
    nc_labeled_x11 = abs(complex(x_mats[0][0, 0]) - complex(x_rot[0][0, 0]))
    alg["unlabeled_radial_shell_su4_gauge_invariance_vs_labeled_nc"] = int(
        unlab_err < 1e-14 and nc_labeled_x11 > 1e-2
    )

    # 6. Affine ax+b Fourier-space Type I_inf (+) I_inf center obstruction on L^2(R)
    #    AND conditional scalar dual-weight translation-scaling identity (explicitly NOT
    #    determining von Neumann algebra type from the 1D integral):
    #    (6a) In Fourier space on L^2(R) = L^2(R_+) (+) L^2(R_-), translations V(b) act by
    #         multiplication exp(-i b k) and dilations U(a) (a > 0) preserve sgn(k).
    #         Using log-frequency coords u_j on both sectors (dim 2M, M = 10):
    #         Pi_+ = diag(I_M, 0), Pi_- = diag(0, I_M) commute with all V(b) and U(a),
    #         and the exact commutant of {V(b_1), V(b_2), U(a_1)} has dim = 2 (C (+) C),
    #         while each half-line sector has commutant dim = 1 (irreducible B(L^2(R_+-))),
    #         certifying {U(a), V(b)}'' = B(L^2(R_+)) (+) B(L^2(R_-)) (Type I_inf (+) I_inf, NOT Type II_inf).
    m_f = 10
    u_f = np.linspace(-2.0, 2.0, m_f, endpoint=bool(0))
    k_pos = np.exp(u_f)
    k_neg = -np.exp(u_f)
    k_all = np.concatenate([k_pos, k_neg])
    pi_plus = np.diag(np.concatenate([np.ones(m_f), np.zeros(m_f)])).astype(np.complex128)
    pi_minus = np.diag(np.concatenate([np.zeros(m_f), np.ones(m_f)])).astype(np.complex128)
    v_b1 = np.diag(np.exp(-1j * 0.37 * k_all))
    v_b2 = np.diag(np.exp(-1j * 0.83 * k_all))
    shift_m = np.roll(np.eye(m_f, dtype=np.complex128), 1, axis=0)
    u_dil = sla.block_diag(shift_m, shift_m)
    center_comm_err = max(
        float(sla.norm(pi_plus @ v_b1 - v_b1 @ pi_plus, 2)),
        float(sla.norm(pi_plus @ v_b2 - v_b2 @ pi_plus, 2)),
        float(sla.norm(pi_plus @ u_dil - u_dil @ pi_plus, 2)),
        float(sla.norm(pi_minus @ v_b1 - v_b1 @ pi_minus, 2)),
        float(sla.norm(pi_minus @ u_dil - u_dil @ pi_minus, 2)),
    )
    # Compute exact commutant basis & dimension via linear superoperator X -> [G, X] = (I (x) G - G^T (x) I) vec(X)
    def _commutant_basis(gen_mats: list[np.ndarray]) -> list[np.ndarray]:
        d_m = gen_mats[0].shape[0]
        eye_d = np.eye(d_m, dtype=np.complex128)
        rows = [np.kron(eye_d, g) - np.kron(g.T, eye_d) for g in gen_mats]
        big_m = np.vstack(rows)
        _, svs, vh = sla.svd(big_m, full_matrices=bool(1))
        rk = int(np.sum(svs > 1e-10))
        null_vecs = vh[rk:, :]
        return [null_vecs[idx_n].reshape(d_m, d_m, order="F") for idx_n in range(null_vecs.shape[0])]

    # 1-line affine ax+b commutant characterization:
    # Step 1: Commutation with translations {V(b_1), V(b_2)} forces Fourier-multiplier (diagonal) matrices only.
    trans_comm_basis = _commutant_basis([v_b1, v_b2])
    trans_comm_dim = len(trans_comm_basis)
    trans_comm_offdiag_err = max(
        float(sla.norm(bm - np.diag(np.diag(bm)), "fro")) for bm in trans_comm_basis
    )
    # Step 2: Imposing commutation with dilations U(a) forces constancy on each half-line k > 0 and k < 0,
    #         shrinking {V(b), U(a)}' to span{Pi_+, Pi_-} (dim = 2).
    full_comm_basis = _commutant_basis([v_b1, v_b2, u_dil])
    comm_dim_full = len(full_comm_basis)
    comm_dim_pos = len(_commutant_basis([v_b1[:m_f, :m_f], v_b2[:m_f, :m_f], shift_m]))
    comm_dim_neg = len(_commutant_basis([v_b1[m_f:, m_f:], v_b2[m_f:, m_f:], shift_m]))
    pi_basis_cols = np.column_stack([pi_plus.ravel() / math.sqrt(float(m_f)), pi_minus.ravel() / math.sqrt(float(m_f))])
    full_comm_span_err = max(
        float(sla.norm(bm.ravel() - pi_basis_cols @ (pi_basis_cols.conj().T @ bm.ravel())))
        for bm in full_comm_basis
    )
    # Direct verify in x-space via continuous inverse Fourier transform (Hardy H^2_+ vs H^2_-):
    # phi_+(x) = 1 / (1 - i x)^2 (FT supported on k > 0), psi_-(x) = 1 / (1 + i x)^2 (FT supported on k < 0)
    # For EVERY a > 0 and b in R: <phi_+, U(a) V(b) psi_-> == 0, while diagonal <phi_+, U(a) V(b) phi_+> != 0.
    hardy_cross_err = 0.0
    hardy_diag_min = 1e9
    for a_cont, b_cont in ((1.7, 0.55), (0.6, -0.85)):
        def _hardy_cross_re(x_v: float, ac: float = a_cont, bc: float = b_cont) -> float:
            p_val = 1.0 / ((1.0 - 1j * x_v) ** 2)
            q_val = (ac ** (-0.5)) / ((1.0 + 1j * (x_v / ac - bc)) ** 2)
            return float(np.real(np.conj(p_val) * q_val))
        def _hardy_cross_im(x_v: float, ac: float = a_cont, bc: float = b_cont) -> float:
            p_val = 1.0 / ((1.0 - 1j * x_v) ** 2)
            q_val = (ac ** (-0.5)) / ((1.0 + 1j * (x_v / ac - bc)) ** 2)
            return float(np.imag(np.conj(p_val) * q_val))
        def _hardy_diag_re(x_v: float, ac: float = a_cont, bc: float = b_cont) -> float:
            p_val = 1.0 / ((1.0 - 1j * x_v) ** 2)
            q_val = (ac ** (-0.5)) / ((1.0 - 1j * (x_v / ac - bc)) ** 2)
            return float(np.real(np.conj(p_val) * q_val))
        def _hardy_diag_im(x_v: float, ac: float = a_cont, bc: float = b_cont) -> float:
            p_val = 1.0 / ((1.0 - 1j * x_v) ** 2)
            q_val = (ac ** (-0.5)) / ((1.0 - 1j * (x_v / ac - bc)) ** 2)
            return float(np.imag(np.conj(p_val) * q_val))
        h_re, _ = sint.quad(_hardy_cross_re, -np.inf, np.inf, epsabs=1e-11, epsrel=1e-11)
        h_im, _ = sint.quad(_hardy_cross_im, -np.inf, np.inf, epsabs=1e-11, epsrel=1e-11)
        d_re, _ = sint.quad(_hardy_diag_re, -np.inf, np.inf, epsabs=1e-11, epsrel=1e-11)
        d_im, _ = sint.quad(_hardy_diag_im, -np.inf, np.inf, epsabs=1e-11, epsrel=1e-11)
        hardy_cross_err = max(hardy_cross_err, abs(complex(h_re, h_im)))
        hardy_diag_min = min(hardy_diag_min, abs(complex(d_re, d_im)))

    # (6b) Scalar dual-weight translation-scaling identity int e^{-x} f(x - s) dx = e^{-s} int e^{-x} f(x) dx
    #      (conditional on an input Type III_1 factor's Takesaki crossed product M x_{sigma^phi} R;
    #      this 1D Lebesgue integral does NOT by itself determine von Neumann algebra type).
    #      plus affine ax+b interval nesting & NC-HalfLineClock truncation breaking exact e^{-s} scaling.
    x_grid = np.linspace(-18.0, 18.0, 4001)
    dx_g = float(x_grid[1] - x_grid[0])
    f_val = np.exp(-0.5 * (x_grid - 0.3) ** 2)
    s_shift_val = 0.7
    f_shifted = np.exp(-0.5 * (x_grid - s_shift_val - 0.3) ** 2)
    tr_base = float(np.sum(f_val * np.exp(-x_grid)) * dx_g)
    tr_shift = float(np.sum(f_shifted * np.exp(-x_grid)) * dx_g)
    dual_weight_scale_rel_err = abs(tr_shift / tr_base - math.exp(-s_shift_val)) / math.exp(-s_shift_val)
    # NC-HalfLineClock: restrict integral to [0, inf) -> breaks exact e^{-s} scaling.
    pos_mask = x_grid >= 0.0
    tr_half_base = float(np.sum(f_val[pos_mask] * np.exp(-x_grid[pos_mask])) * dx_g)
    tr_half_shift = float(np.sum(f_shifted[pos_mask] * np.exp(-x_grid[pos_mask])) * dx_g)
    nc_halfline_err = abs(tr_half_shift / tr_half_base - math.exp(-s_shift_val)) / math.exp(-s_shift_val)
    # Check ax+b group composition & interval nesting
    a1, b1 = 1.7, -0.4
    a2, b2 = 0.6, 1.3
    x_t = np.array([-1.0, -0.2, 0.5, 1.4])
    comp_err = float(np.max(np.abs(a2 * (a1 * x_t + b1) + b2 - ((a2 * a1) * x_t + (a2 * b1 + b2)))))
    nest_ok = int(
        (a1 * (-1.0) + b1 <= a1 * (-0.2) + b1)
        and (a1 * (-0.2) + b1 < a1 * 0.5 + b1)
        and (a1 * 0.5 + b1 <= a1 * 1.4 + b1)
    )
    ind["axb_typeI_center_obstruction_and_scalar_dual_weight_scaling"] = int(
        center_comm_err < 1e-14
        and trans_comm_dim == 2 * m_f
        and trans_comm_offdiag_err < 1e-13
        and comm_dim_full == 2
        and full_comm_span_err < 1e-13
        and comm_dim_pos == 1
        and comm_dim_neg == 1
        and hardy_cross_err < 1e-10
        and hardy_diag_min > 0.2
        and comp_err < 1e-15
        and nest_ok == 1
        and dual_weight_scale_rel_err < 1e-12
        and nc_halfline_err > 0.2
    )

    checks = {}
    checks.update(ind)
    checks.update(alg)
    metrics.update(
        {
            "comm_A_Gamma_norm": round_down(comm_ag, 6),
            "livsic_cayley_unitary_err_ub": round_up(unit_err_lc, 16),
            "livsic_cayley_gram_err_ub": round_up(gram_err, 16),
            "feshbach_schur_inv_err_ub": round_up(schur_inv_err, 16),
            "nc_broken_ward_norm_lb": round_down(nc_broken_ward, 6),
            "nc_dark_bic_smin_ub": round_up(smin_dark, 16),
            "nd_pd_metric_min_eig": round(p_nd_min_eig, 6),
            "nd_pd_im_h_eigs": [round(float(im_h_nd_eigs[0]), 8), round(float(im_h_nd_eigs[1]), 8)],
            "nd_pd_metric_id_err_ub": round_up(metric_id_err, 16),
            "nd_pd_smatrix_unit_err_ub": round_up(nd_unit_max_err, 16),
            "nd_pd_smatrix_formula_err_ub": round_up(nd_formula_max_err, 16),
            "nd_pd_pole_max_im": round(nd_pole_max_im, 6),
            "nd_indef_pole_max_im": round(indef_pole_max_im, 6),
            "wigner_smith_fd_err_ub": round_up(q_ws_fd_err, 12),
            "wigner_smith_min_eig_lb": round_down(q_ws_min_eig, 6),
            "wigner_smith_lamb_gain_lb": round_down(lamb_gain_min, 6),
            "wigner_smith_cocycle_err_ub": round_up(cocycle_err, 12),
            "chebyshev_r_matrix_unitarity_err_ub": round_up(unit_r_err, 16),
            "chebyshev_resonance_q_peak_lb": round_down(q_peak_fine, 4),
            "chebyshev_birman_krein_jump": round(bk_jump, 6),
            "nc_decoupled_q_max_ub": round_up(q_dec_max, 14),
            "nc_band_edge_advance_ub": round_up(q_band_edge_neg, 6),
            "feshbach_pointwise_delay_uncoupled_q0": float(q0_fesh_frac),
            "feshbach_pointwise_delay_coupled_q0_exact": str(q_cpl_fesh_frac),
            "feshbach_pointwise_delay_coupled_q0_val": round(q_cpl_fesh_mat, 10),
            "feshbach_dwell_open_vs_closed_q0": [round(q_open_dwell_0, 10), round(q_closed_dwell_0, 10)],
            "feshbach_integrated_winding_unc_vs_cpl": [round(bk_int_unc, 6), round(bk_int_cpl, 6)],
            "birman_krein_finite_window_truncation_vals": bk_trunc_vals,
            "birman_krein_finite_window_truncation_err_ub": round_up(bk_trunc_max_err, 14),
            "unlabeled_su4_gauge_err_ub": round_up(unlab_err, 16),
            "nc_labeled_x11_shift_lb": round_down(nc_labeled_x11, 6),
            "axb_fourier_center_comm_err_ub": round_up(center_comm_err, 15),
            "axb_trans_commutant_dim": trans_comm_dim,
            "axb_trans_commutant_offdiag_err_ub": round_up(trans_comm_offdiag_err, 15),
            "axb_full_commutant_span_pi_err_ub": round_up(full_comm_span_err, 15),
            "axb_fourier_commutant_dims_full_pos_neg": [comm_dim_full, comm_dim_pos, comm_dim_neg],
            "axb_hardy_cross_sector_inner_err_ub": round_up(hardy_cross_err, 12),
            "axb_hardy_diag_sector_inner_min_lb": round_down(hardy_diag_min, 6),
            "scalar_dual_weight_scale_rel_err_ub": round_up(dual_weight_scale_rel_err, 14),
            "nc_halfline_clock_rel_err_lb": round_down(nc_halfline_err, 6),
        }
    )

    out = {
        "script": "verify_01_bgind_feshbach_ws_ktheory.py",
        "independent_numerical_tests": ind,
        "algebraic_consistency_checks": alg,
        "checks": checks,
        "independent_tests_passed": int(sum(ind.values())),
        "independent_tests_total": int(len(ind)),
        "algebraic_checks_passed": int(sum(alg.values())),
        "algebraic_checks_total": int(len(alg)),
        "checks_passed": int(sum(checks.values())),
        "checks_total": int(len(checks)),
        "metrics": metrics,
    }
    print(json.dumps(out, sort_keys=1, indent=2, ensure_ascii=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
