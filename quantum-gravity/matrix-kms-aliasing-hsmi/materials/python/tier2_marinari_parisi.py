#!/usr/bin/env python3
"""
Tier 2 Numerical & Algebraic Verification Module (`tier2_marinari_parisi.py`)
Supports Theorem 4: Supersymmetric Marinari-Parisi (MP) Matrix Quantum Mechanics
at finite temperature (m = g = beta = 1, shifted Y = X + 1/2).

Sections:
1. N=1 ED benchmark (all 7 observables + 15 real-time SK correlators),
   T > 0 conserved supercharge Q = (-i p + W'(y)) f / sqrt(2) Ward single-trace collapse
   ([H, Q] = 0, {Q, Q^dag} = H, Tr(rho [Q, F]) = Tr(rho [Q, y F]) = 0 vs Tr(rho {Q, F}) = <W'>/sqrt(2)),
   N=1, 2 exact CAR algebraic verification on non-traceless complex 2x2 matrices (w_{30} != w_{21}),
   and genuine N=2 bosonic+fermionic Fock ED verification of the exact O(1) gauge-charge term
   C_{u_pm, u_pm}^{kin} = (1/4)(1 +- N^{-2}) + Delta C_{gauge}^{kin}, matching O(lambda_Y^2)
   perturbation theory and confirming Delta C_{gauge}^{kin} < 0 in the N=2 double well.
2. Large-N planar (N -> inf) assumption-free (Delta C_{gauge}^{kin} free in R) AND conditional
   color-screening (Delta C_{gauge}^{kin} <= 0) AND N=1 (Delta = 0 identically) Level-2
   non-factorized closures (keeping w_1, w_{30}, w_{21} independent with 4x4 + 2x2 Gram &
   self-consistent y_2 box):
   - Division-free MatKMS(GR5) (CLARABEL tol=1e-8 for Delta-free, CAR CS, and N=1; tol=1e-7 for nonpos;
     QICS tol=1e-8 across all branches, 100% optimal), seeded from the unconditional Level-1 planar y_2 box
     (zero prior y_2 assumption)
   - Exact QICS OpPerspecEpi cross-validation on H/N^2
   - 100% N=1 ED containment across all 7 observables.
3. ED-free `np.sinc` [0,1]-rescaled tanh-eliminated continuous SOS real-time SK comb
   (-G^R(t), C(t), W_{Delta t} for t in {0.2, 0.4, 0.6, 0.8, 1.0}):
   - 15/15 N=1 ED bracketing + assumption-free planar bounds + serialized SOS dual certificates.
"""

import itertools
import math
import numpy as np
from scipy.linalg import eigh
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
import cvxpy as cp

import kms_common as kc


# ---------------------------------------------------------------------------
# 1. N=1 Exact Diagonalization, Ward Collapse & N=1,2 CAR Algebraic Identities
# ---------------------------------------------------------------------------

def _build_exact_car_fermions(N):
    """Exact Jordan-Wigner matrix fermions {f_{ab}, F_{cd}} = (1/N) delta_{ad} delta_{bc}."""
    n_modes = N * N
    dim = 2 ** n_modes
    sz = np.array([[1.0, 0.0], [0.0, -1.0]])
    sm = np.array([[0.0, 1.0], [0.0, 0.0]])
    I2 = np.eye(2)
    c_ops = []
    for k in range(n_modes):
        op = np.array([[1.0]])
        for j in range(n_modes):
            if j < k:
                op = np.kron(op, sz)
            elif j == k:
                op = np.kron(op, sm)
            else:
                op = np.kron(op, I2)
        c_ops.append(op / math.sqrt(float(N)))
    f = [[c_ops[a * N + b] for b in range(N)] for a in range(N)]
    F = [[c_ops[b * N + a].T for b in range(N)] for a in range(N)]
    return f, F, dim


def _mat_mul_op(A, B, N):
    """Matrix product of two N x N matrices of Hilbert-space operators."""
    return [[sum(A[a][c] @ B[c][b] for c in range(N)) for b in range(N)] for a in range(N)]


def _mat_trace_op(A, N):
    return sum(A[a][a] for a in range(N))


def _mat_adj_op(A, N):
    return [[A[b][a].conj().T for b in range(N)] for a in range(N)]


def run_n1_n2_algebra_and_ward():
    beta = 1.0
    # 1) N=1 Exact Diagonalization (m = g = beta = 1, shifted y = x + 1/2)
    n_f = 90
    a = np.diag(np.sqrt(np.arange(1, n_f, dtype=np.float64)), 1)
    y = (a + a.T) / math.sqrt(2.0)
    p = 1j * (a.T - a) / math.sqrt(2.0)
    y2 = y @ y
    y3 = y2 @ y
    y4 = y2 @ y2
    y6 = y4 @ y2
    p2 = (p @ p).real
    I = np.eye(n_f)

    F1 = np.array([[0.0, 0.0], [1.0, 0.0]])
    f1 = F1.T
    Ff1 = F1 @ f1
    fF1 = f1 @ F1
    I2 = np.eye(2)
    W1 = y2 - 0.25 * I
    H1 = np.kron(0.5 * p2 + 0.5 * (W1 @ W1), I2) + np.kron(y, Ff1 - fF1)

    ev, U = eigh(H1)
    w = np.exp(-beta * (ev - ev[0]))
    w /= np.sum(w)

    def _exp1(op):
        return float(np.real(np.dot(w, np.diag(U.T @ op @ U))))

    ed_obs = {
        "H": _exp1(H1),
        "y2": _exp1(np.kron(y2, I2)),
        "y4": _exp1(np.kron(y4, I2)),
        "y6": _exp1(np.kron(y6, I2)),
        "p2": _exp1(np.kron(p2, I2)),
        "w1": _exp1(np.kron(y, Ff1)),
        "w3": _exp1(np.kron(y3, Ff1)),
    }

    # Exact real-time SK correlators at t = 0.2, 0.4, 0.6, 0.8, 1.0
    m_c = 60
    ev_c = ev[:m_c]
    wc = np.exp(-beta * (ev_c - ev_c[0]))
    wc /= np.sum(wc)
    Y_eig = U[:, :m_c].T @ np.kron(y, I2) @ U[:, :m_c]
    Y2_eig = Y_eig ** 2
    dE = ev_c[None, :] - ev_c[:, None]
    W_c = wc[:, None] * Y2_eig
    ed_realtime = {}
    for t_val in (0.2, 0.4, 0.6, 0.8, 1.0):
        c_t = float(np.sum(W_c * np.cos(dE * t_val)))
        gr_t = float(2.0 * np.sum(W_c * np.sin(dE * t_val)))
        w_t = float(np.sum(W_c * (t_val ** 2) * (np.sinc(0.5 * dE * t_val / np.pi) ** 2)))
        ed_realtime[f"t={t_val:.1f}"] = {"C": c_t, "neg_GR": gr_t, "W": w_t}
    ed_M4_direct = float(np.sum(W_c * (dE ** 4)))
    ed_M4_formula = (
        4.0 * ed_obs["y6"]
        - 2.0 * ed_obs["y4"]
        + 0.25 * ed_obs["y2"]
        + 1.0
        + 8.0 * ed_obs["w3"]
        - 2.0 * ed_obs["w1"]
    )

    # T > 0 conserved supercharge Ward single-trace collapse:
    # Q = (-i p + W'(y)) f / sqrt(2) => [H1, Q] = 0, {Q, Q^dag} = H1,
    # Tr(rho [Q, F]) = Tr(rho [Q, y F]) = 0 while Tr(rho {Q, F}) = <W'> / sqrt(2) != 0
    Q_op = np.kron(-1j * p + W1, f1) / math.sqrt(2.0)
    Q_dag = Q_op.conj().T
    F_op = np.kron(I, F1)
    yF_op = np.kron(y, F1)
    U20 = U[:, :20]
    comm_HQ_p20_norm = float(np.linalg.norm(U20.T @ (H1 @ Q_op - Q_op @ H1) @ U20, ord="fro"))
    anticomm_QQd_minus_H_p20_norm = float(
        np.linalg.norm(U20.T @ (Q_op @ Q_dag + Q_dag @ Q_op - H1) @ U20, ord="fro")
    )
    rho1 = U[:, :m_c] @ np.diag(wc) @ U[:, :m_c].T
    ward_comm = float(np.real(np.trace(rho1 @ (Q_op @ F_op - F_op @ Q_op))))
    ward_comm_yF = float(np.real(np.trace(rho1 @ (Q_op @ yF_op - yF_op @ Q_op))))
    ward_anticomm = float(np.real(np.trace(rho1 @ (Q_op @ F_op + F_op @ Q_op))))
    Wprime_over_sqrt2 = (ed_obs["y2"] - 0.25) / math.sqrt(2.0)
    ward_anticomm_err = abs(ward_anticomm - Wprime_over_sqrt2)

    # 2) N = 1, 2 exact CAR algebraic verification of C_{u_pm}^{ferm} and 4x4 + 2x2 split
    #    For N = 2, use a non-traceless complex Hermitian 2x2 matrix Y averaged over the full
    #    P x C orbit {+Y, -Y, +Y^T, -Y^T} so w_{30} != w_{21} while P & C symmetries are exact!
    alg_checks = {}
    for N in (1, 2):
        f, F, dim = _build_exact_car_fermions(N)
        Ih = np.eye(dim, dtype=np.complex128)
        if N == 1:
            Y_base = np.array([[0.7]], dtype=np.complex128)
            Y_orbit = [Y_base, -Y_base]
        else:
            Y_base = np.array([[0.85, 0.35 - 0.25j], [0.35 + 0.25j, -0.25]], dtype=np.complex128)
            Y_orbit = [Y_base, -Y_base, Y_base.T, -Y_base.T]

        Ff = _mat_mul_op(F, f, N)
        fF = _mat_mul_op(f, F, N)
        Hf_mat = [[(Ff[a][b] - fF[a][b]) for b in range(N)] for a in range(N)]
        trF_op = _mat_trace_op(F, N)
        trf_op = _mat_trace_op(f, N)
        rt2 = math.sqrt(2.0)

        def _comm_H_mat(Hm, O_mat):
            return [[Hm @ O_mat[a][b] - O_mat[a][b] @ Hm for b in range(N)] for a in range(N)]

        n_orb = float(len(Y_orbit))
        v_ff = 0.0
        v_trF_trf = 0.0
        cross_avg = np.zeros((4, 2), dtype=np.float64)
        w30_val = 0.0
        w21_val = 0.0
        c_ferm_plus = 0.0
        c_ferm_minus = 0.0

        for Y_num in Y_orbit:
            Y_op = [[Y_num[a, b] * Ih for b in range(N)] for a in range(N)]
            Y2_op = _mat_mul_op(Y_op, Y_op, N)
            Y3_op = _mat_mul_op(Y2_op, Y_op, N)
            H_ferm = float(N) * _mat_trace_op(_mat_mul_op(Y_op, Hf_mat, N), N)
            ev_f, U_f = eigh(H_ferm)
            wf = np.exp(-0.8 * (ev_f - ev_f[0]))
            wf /= np.sum(wf)
            rho_f = U_f @ np.diag(wf) @ U_f.conj().T

            def _tr_exp(op_mat):
                return float(np.real(np.trace(rho_f @ _mat_trace_op(op_mat, N)))) / float(N)

            v_ff += _tr_exp(Ff) / n_orb
            v_trF_trf += float(np.real(np.trace(rho_f @ (trF_op @ trf_op)))) / n_orb

            Yf = _mat_mul_op(Y_op, f, N)
            fY = _mat_mul_op(f, Y_op, N)
            Y2f = _mat_mul_op(Y2_op, f, N)
            fY2 = _mat_mul_op(f, Y2_op, N)
            YfY = _mat_mul_op(Yf, Y_op, N)
            u_plus = [[(Yf[a][b] + fY[a][b]) / rt2 for b in range(N)] for a in range(N)]
            u_minus = [[(Yf[a][b] - fY[a][b]) / rt2 for b in range(N)] for a in range(N)]
            e3 = [[(Y2f[a][b] + fY2[a][b]) / rt2 for b in range(N)] for a in range(N)]
            o2 = [[(Y2f[a][b] - fY2[a][b]) / rt2 for b in range(N)] for a in range(N)]

            even_basis = [f, u_plus, e3, YfY]
            odd_basis = [u_minus, o2]
            for ie, eb in enumerate(even_basis):
                eb_adj = _mat_adj_op(eb, N)
                for io, ob in enumerate(odd_basis):
                    cross_avg[ie, io] += _tr_exp(_mat_mul_op(eb_adj, ob, N)) / n_orb

            w30_val += _tr_exp(_mat_mul_op(Y3_op, Ff, N)) / n_orb
            w21_val += _tr_exp(_mat_mul_op(_mat_mul_op(Y_op, F, N), Y2f, N)) / n_orb
            c_ferm_plus += _tr_exp(_mat_mul_op(_mat_adj_op(u_plus, N), _comm_H_mat(H_ferm, u_plus), N)) / n_orb
            c_ferm_minus += _tr_exp(_mat_mul_op(_mat_adj_op(u_minus, N), _comm_H_mat(H_ferm, u_minus), N)) / n_orb

        c_kin_const_plus = 0.5 * (v_ff + v_trF_trf / (N ** 2))
        c_kin_const_minus = 0.5 * (v_ff - v_trF_trf / (N ** 2))
        target_plus = 0.25 * (1.0 + 1.0 / (N ** 2))
        target_minus = 0.25 * (1.0 - 1.0 / (N ** 2))
        max_cross_gram = float(np.max(np.abs(cross_avg)))
        err_ferm_plus = abs(c_ferm_plus - (-(w30_val + 3.0 * w21_val)))
        err_ferm_minus = abs(c_ferm_minus - (-(w30_val - w21_val)))

        alg_checks[f"N={N}"] = {
            "v_Ff": v_ff,
            "v_trF_trf": v_trF_trf,
            "trace_Y_base": float(np.real(np.trace(Y_base))),
            "w30": w30_val,
            "w21": w21_val,
            "abs_w30_minus_w21": abs(w30_val - w21_val),
            "C_kin_const_plus": c_kin_const_plus,
            "C_kin_const_plus_target": target_plus,
            "C_kin_const_plus_err": abs(c_kin_const_plus - target_plus),
            "C_kin_const_minus": c_kin_const_minus,
            "C_kin_const_minus_target": target_minus,
            "C_kin_const_minus_err": abs(c_kin_const_minus - target_minus),
            "C_ferm_plus_err": err_ferm_plus,
            "C_ferm_minus_err": err_ferm_minus,
            "max_4x4_2x2_cross_gram": max_cross_gram,
        }

    # 3) Genuine N=2 bosonic+fermionic Fock ED verification of the exact O(1) gauge-charge term:
    #    C_{u_pm, u_pm}^{kin} = (1/4)(1 +- N^{-2}) + Delta C_{gauge}^{kin},
    #    where Delta C_{gauge}^{kin} = (1/(4N)) <Tr((i[Y, P] + I_N)(Ff + fF))>.
    #    Uses fermion-number block diagonalization (dims 1, 4, 6, 4, 1) and projected operators
    #    (exact [q, p] = i I to ~2e-15 on the truncated subspace) on the 2-mode (T_1, T_2)
    #    truncation (plus exact decoupled Gaussian modes T_0, T_3):
    #      (a) Harmonic model (omega_0 = 2.0, beta = 1.0, lambda_Y = 0.01): checks exact C^{kin}
    #          identity to <= 1e-14 AND matches 1/3 of the 3-pair O(lambda_Y^2) analytic formula.
    #      (b) Double-well model (V = (N/2) Tr((Y^2 - 1/4)^2), lambda_Y = 1.0, beta = 1.0):
    #          demonstrates strictly negative non-perturbative color screening Delta C_{gauge}^{kin} < 0.
    N_ed = 2
    T_su2 = [
        np.eye(2, dtype=np.complex128) / math.sqrt(2.0),
        np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128) / math.sqrt(2.0),
        np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128) / math.sqrt(2.0),
        np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0),
    ]
    f_ed, F_ed, _ = _build_exact_car_fermions(N_ed)
    Ff_ed = _mat_mul_op(F_ed, f_ed, N_ed)
    fF_ed = _mat_mul_op(f_ed, F_ed, N_ed)
    S_diff_ed = [[Ff_ed[a][b] - fF_ed[a][b] for b in range(N_ed)] for a in range(N_ed)]
    S_sum_ed = [[Ff_ed[a][b] + fF_ed[a][b] for b in range(N_ed)] for a in range(N_ed)]

    def _tr_proj_T(M_op, T_mat):
        acc = np.zeros((16, 16), dtype=np.complex128)
        for a_i in range(N_ed):
            for b_i in range(N_ed):
                acc = acc + T_mat[a_i, b_i] * M_op[b_i][a_i]
        return acc

    Sd_ed = [_tr_proj_T(S_diff_ed, T_su2[mu]) for mu in range(4)]
    Ss_ed = [_tr_proj_T(S_sum_ed, T_su2[mu]) for mu in range(4)]
    NF_diag = np.round(np.real(np.diag(2.0 * (Ff_ed[0][0] + Ff_ed[1][1])))).astype(int)
    nf_sectors = {nf: np.where(NF_diag == nf)[0] for nf in range(5)}

    def _exp_sector_bf(sdata, Z_v, e0_v, beta_v, bf_list):
        tot = 0.0 + 0.0j
        for _, (ev_s, U_s, idx_s) in sdata.items():
            ws = np.exp(-beta_v * (ev_s - e0_v)) / Z_v
            M_s = np.zeros((U_s.shape[0], U_s.shape[0]), dtype=np.complex128)
            for B_op, F_op_m in bf_list:
                Fs = F_op_m[np.ix_(idx_s, idx_s)]
                if np.any(Fs):
                    M_s += np.kron(B_op, Fs)
            tot += np.sum(ws * np.sum(U_s.conj() * (M_s @ U_s), axis=0))
        return tot

    # (a) Harmonic 2-mode Fock ED at omega_0 = 2.0, beta = 1.0, lambda_Y = 0.01
    omega0_ed = 2.0
    lamY_ed = 0.01
    n_fh = 11
    a_h_big = np.diag(np.sqrt(np.arange(1, n_fh + 4, dtype=np.float64)), 1)
    q_h_big = (a_h_big + a_h_big.T) / math.sqrt(2.0 * omega0_ed)
    p_h_big = 1j * (a_h_big.T - a_h_big) * math.sqrt(omega0_ed / 2.0)
    q_h1 = q_h_big[:n_fh, :n_fh]
    p_h1 = p_h_big[:n_fh, :n_fh]
    qp_h1 = (q_h_big @ p_h_big)[:n_fh, :n_fh]
    pq_h1 = (p_h_big @ q_h_big)[:n_fh, :n_fh]
    H_h1 = omega0_ed * np.diag(np.arange(n_fh, dtype=np.float64) + 0.5)
    Ih1 = np.eye(n_fh)
    q1_h = np.kron(q_h1, Ih1)
    q2_h = np.kron(Ih1, q_h1)
    q1p1_h = np.kron(qp_h1, Ih1)
    p1q1_h = np.kron(pq_h1, Ih1)
    q2p2_h = np.kron(Ih1, qp_h1)
    p2q2_h = np.kron(Ih1, pq_h1)
    q1p2_h = np.kron(q_h1, p_h1)
    q2p1_h = np.kron(p_h1, q_h1)
    Ib_h = np.eye(n_fh * n_fh)
    H_b_h = np.kron(H_h1, Ih1) + np.kron(Ih1, H_h1)

    sec_h = {}
    all_ev_h = []
    for nf_k, idx_k in nf_sectors.items():
        df_k = len(idx_k)
        H_s = np.kron(H_b_h, np.eye(df_k)) + lamY_ed * math.sqrt(float(N_ed)) * (
            np.kron(q1_h, Sd_ed[1][np.ix_(idx_k, idx_k)])
            + np.kron(q2_h, Sd_ed[2][np.ix_(idx_k, idx_k)])
        )
        ev_s, U_s = eigh(H_s)
        all_ev_h.append(ev_s)
        sec_h[nf_k] = (ev_s, U_s, idx_k)
    e0_h = min(float(ev_s.min()) for ev_s in all_ev_h)
    Z_h = sum(float(np.sum(np.exp(-beta * (ev_s - e0_h)))) for ev_s in all_ev_h)

    def _YP_12(a_i, b_i, c_i, d_i):
        return (
            q1p1_h * (T_su2[1][a_i, b_i] * T_su2[1][c_i, d_i])
            + q2p2_h * (T_su2[2][a_i, b_i] * T_su2[2][c_i, d_i])
            + q1p2_h * (T_su2[1][a_i, b_i] * T_su2[2][c_i, d_i])
            + q2p1_h * (T_su2[2][a_i, b_i] * T_su2[1][c_i, d_i])
        ) / float(N_ed)

    def _PY_12(a_i, b_i, c_i, d_i):
        return (
            p1q1_h * (T_su2[1][a_i, b_i] * T_su2[1][c_i, d_i])
            + p2q2_h * (T_su2[2][a_i, b_i] * T_su2[2][c_i, d_i])
            + q2p1_h * (T_su2[1][a_i, b_i] * T_su2[2][c_i, d_i])
            + q1p2_h * (T_su2[2][a_i, b_i] * T_su2[1][c_i, d_i])
        ) / float(N_ed)

    delta_terms_h = []
    for a_i in range(N_ed):
        for b_i in range(N_ed):
            comm_ab = sum(_YP_12(a_i, c_i, c_i, b_i) - _PY_12(a_i, c_i, c_i, b_i) for c_i in range(N_ed))
            G_ab = 1j * comm_ab + (0.5 if a_i == b_i else 0.0) * Ib_h
            delta_terms_h.append((G_ab, S_sum_ed[b_i][a_i] / (4.0 * N_ed)))
    delta_harm_ed = float(np.real(_exp_sector_bf(sec_h, Z_h, e0_h, beta, delta_terms_h)))

    ckin_ed_vals = {}
    for s_lbl, sgn in [("plus", 1.0), ("minus", -1.0)]:
        ck_terms = []
        for a_i in range(N_ed):
            for b_i in range(N_ed):
                for c_i in range(N_ed):
                    for d_i in range(N_ed):
                        ck_terms.append(((-1j) * _YP_12(b_i, c_i, c_i, d_i), (F_ed[a_i][b_i] @ f_ed[d_i][a_i]) / (2.0 * N_ed)))
                        ck_terms.append(((-1j) * _YP_12(a_i, b_i, d_i, a_i), (F_ed[b_i][c_i] @ f_ed[c_i][d_i]) / (2.0 * N_ed)))
                        ck_terms.append(((-1j) * _YP_12(b_i, c_i, d_i, a_i), sgn * (F_ed[a_i][b_i] @ f_ed[c_i][d_i]) / (2.0 * N_ed)))
                        ck_terms.append(((-1j) * _YP_12(a_i, b_i, c_i, d_i), sgn * (F_ed[b_i][c_i] @ f_ed[d_i][a_i]) / (2.0 * N_ed)))
        F03 = np.zeros((16, 16), dtype=np.complex128)
        for mu_k in (0, 3):
            Tm = T_su2[mu_k]
            for a_i in range(N_ed):
                for b_i in range(N_ed):
                    for c_i in range(N_ed):
                        for d_i in range(N_ed):
                            val_f = (
                                (Tm[b_i, c_i] * Tm[c_i, d_i]) * (F_ed[a_i][b_i] @ f_ed[d_i][a_i])
                                + (Tm[a_i, b_i] * Tm[d_i, a_i]) * (F_ed[b_i][c_i] @ f_ed[c_i][d_i])
                                + sgn * (Tm[b_i, c_i] * Tm[d_i, a_i]) * (F_ed[a_i][b_i] @ f_ed[c_i][d_i])
                                + sgn * (Tm[a_i, b_i] * Tm[c_i, d_i]) * (F_ed[b_i][c_i] @ f_ed[d_i][a_i])
                            )
                            F03 += (0.5 / (2.0 * N_ed * N_ed)) * val_f
        ck_terms.append((Ib_h, F03))
        ck_val = float(np.real(_exp_sector_bf(sec_h, Z_h, e0_h, beta, ck_terms)))
        ck_tgt = 0.25 * (1.0 + sgn / (N_ed ** 2)) + delta_harm_ed
        ckin_ed_vals[s_lbl] = {"direct": ck_val, "identity_rhs": ck_tgt, "err": abs(ck_val - ck_tgt)}

    anal_3pair = -(
        (lamY_ed ** 2) / 32.0
        * (1.0 - 1.0 / (N_ed ** 2))
        * (math.sinh(beta * omega0_ed) / omega0_ed - beta)
        / ((omega0_ed ** 2) * (math.sinh(0.5 * beta * omega0_ed) ** 2))
    )
    anal_1pair = anal_3pair / 3.0
    harm_rel_err = abs(delta_harm_ed - anal_1pair) / abs(anal_1pair)

    # (b) N=2 2-mode double-well Fock ED (V = (N/2) Tr((Y^2 - 1/4)^2), lambda_Y = 1.0, beta = 1.0)
    n_fdw = 10
    a_dw_big = np.diag(np.sqrt(np.arange(1, n_fdw + 6, dtype=np.float64)), 1)
    q_dw_big = (a_dw_big + a_dw_big.T) / math.sqrt(2.0)
    p_dw_big = 1j * (a_dw_big.T - a_dw_big) / math.sqrt(2.0)
    q_dw1 = q_dw_big[:n_fdw, :n_fdw]
    p_dw1 = p_dw_big[:n_fdw, :n_fdw]
    qp_dw1 = (q_dw_big @ p_dw_big)[:n_fdw, :n_fdw]
    p2_dw1 = (p_dw_big @ p_dw_big).real[:n_fdw, :n_fdw]
    q2_dw1 = (q_dw_big @ q_dw_big)[:n_fdw, :n_fdw]
    q4_dw1 = (q_dw_big @ q_dw_big @ q_dw_big @ q_dw_big)[:n_fdw, :n_fdw]
    Idw1 = np.eye(n_fdw)
    Ib_dw = np.eye(n_fdw * n_fdw)
    q1_dw = np.kron(q_dw1, Idw1)
    q2_dw = np.kron(Idw1, q_dw1)
    q1p1_dw = np.kron(qp_dw1, Idw1)
    q2p2_dw = np.kron(Idw1, qp_dw1)
    q1p2_dw = np.kron(q_dw1, p_dw1)
    q2p1_dw = np.kron(p_dw1, q_dw1)
    L3_dw = q1p2_dw - q2p1_dw
    V_dw = 0.125 * (
        np.kron(q4_dw1, Idw1)
        + np.kron(Idw1, q4_dw1)
        + 2.0 * np.kron(q2_dw1, q2_dw1)
        - 2.0 * np.kron(q2_dw1, Idw1)
        - 2.0 * np.kron(Idw1, q2_dw1)
        + Ib_dw
    )
    H_b_dw = 0.5 * (np.kron(p2_dw1, Idw1) + np.kron(Idw1, p2_dw1)) + V_dw
    sec_dw = {}
    all_ev_dw = []
    for nf_k, idx_k in nf_sectors.items():
        df_k = len(idx_k)
        H_s = np.kron(H_b_dw, np.eye(df_k)) + math.sqrt(float(N_ed)) * (
            np.kron(q1_dw, Sd_ed[1][np.ix_(idx_k, idx_k)])
            + np.kron(q2_dw, Sd_ed[2][np.ix_(idx_k, idx_k)])
        )
        ev_s, U_s = eigh(H_s)
        all_ev_dw.append(ev_s)
        sec_dw[nf_k] = (ev_s, U_s, idx_k)
    e0_dw = min(float(ev_s.min()) for ev_s in all_ev_dw)
    Z_dw = sum(float(np.sum(np.exp(-beta * (ev_s - e0_dw)))) for ev_s in all_ev_dw)
    delta_dw_ed = float(np.real(_exp_sector_bf(sec_dw, Z_dw, e0_dw, beta, [(L3_dw, Ss_ed[3])]))) * (
        -1.0 / (4.0 * N_ed * math.sqrt(2.0))
    )

    def _YP_dw_12(a_i, b_i, c_i, d_i):
        return (
            q1p1_dw * (T_su2[1][a_i, b_i] * T_su2[1][c_i, d_i])
            + q2p2_dw * (T_su2[2][a_i, b_i] * T_su2[2][c_i, d_i])
            + q1p2_dw * (T_su2[1][a_i, b_i] * T_su2[2][c_i, d_i])
            + q2p1_dw * (T_su2[2][a_i, b_i] * T_su2[1][c_i, d_i])
        ) / float(N_ed)

    ckin_dw_vals = {}
    for s_lbl, sgn in [("plus", 1.0), ("minus", -1.0)]:
        ck_terms_dw = []
        for a_i in range(N_ed):
            for b_i in range(N_ed):
                for c_i in range(N_ed):
                    for d_i in range(N_ed):
                        ck_terms_dw.append(((-1j) * _YP_dw_12(b_i, c_i, c_i, d_i), (F_ed[a_i][b_i] @ f_ed[d_i][a_i]) / (2.0 * N_ed)))
                        ck_terms_dw.append(((-1j) * _YP_dw_12(a_i, b_i, d_i, a_i), (F_ed[b_i][c_i] @ f_ed[c_i][d_i]) / (2.0 * N_ed)))
                        ck_terms_dw.append(((-1j) * _YP_dw_12(b_i, c_i, d_i, a_i), sgn * (F_ed[a_i][b_i] @ f_ed[c_i][d_i]) / (2.0 * N_ed)))
                        ck_terms_dw.append(((-1j) * _YP_dw_12(a_i, b_i, c_i, d_i), sgn * (F_ed[b_i][c_i] @ f_ed[d_i][a_i]) / (2.0 * N_ed)))
        F03_dw = np.zeros((16, 16), dtype=np.complex128)
        for mu_k in (0, 3):
            Tm = T_su2[mu_k]
            for a_i in range(N_ed):
                for b_i in range(N_ed):
                    for c_i in range(N_ed):
                        for d_i in range(N_ed):
                            val_f = (
                                (Tm[b_i, c_i] * Tm[c_i, d_i]) * (F_ed[a_i][b_i] @ f_ed[d_i][a_i])
                                + (Tm[a_i, b_i] * Tm[d_i, a_i]) * (F_ed[b_i][c_i] @ f_ed[c_i][d_i])
                                + sgn * (Tm[b_i, c_i] * Tm[d_i, a_i]) * (F_ed[a_i][b_i] @ f_ed[c_i][d_i])
                                + sgn * (Tm[a_i, b_i] * Tm[c_i, d_i]) * (F_ed[b_i][c_i] @ f_ed[d_i][a_i])
                            )
                            F03_dw += (0.5 / (2.0 * N_ed * N_ed)) * val_f
        ck_terms_dw.append((Ib_dw, F03_dw))
        ck_val_dw = float(np.real(_exp_sector_bf(sec_dw, Z_dw, e0_dw, beta, ck_terms_dw)))
        ck_tgt_dw = 0.25 * (1.0 + sgn / (N_ed ** 2)) + delta_dw_ed
        ckin_dw_vals[s_lbl] = {"direct": ck_val_dw, "identity_rhs": ck_tgt_dw, "err": abs(ck_val_dw - ck_tgt_dw)}

    n2_fock_ed_gauge_check = {
        "harmonic_omega0": omega0_ed,
        "harmonic_beta": beta,
        "harmonic_lambda_Y": lamY_ed,
        "harmonic_n_fock": n_fh,
        "harmonic_C_kin_plus": ckin_ed_vals["plus"],
        "harmonic_C_kin_minus": ckin_ed_vals["minus"],
        "harmonic_delta_gauge_ed_1pair": delta_harm_ed,
        "harmonic_delta_gauge_analytic_1pair": anal_1pair,
        "harmonic_delta_gauge_analytic_full_3pair": anal_3pair,
        "harmonic_analytic_rel_err": harm_rel_err,
        "double_well_n_fock": n_fdw,
        "double_well_delta_gauge_ed_1pair": delta_dw_ed,
        "double_well_C_kin_plus": ckin_dw_vals["plus"],
        "double_well_C_kin_minus": ckin_dw_vals["minus"],
    }

    # (c) Full 4-mode U(2) bosonic + fermionic Fock ED (ALL 4 Hermitian generators T_0, T_1, T_2, T_3;
    #     n_b = 3 per bosonic mode -> 3^4 = 81 bosonic states x 16 fermionic states = 1296 total states,
    #     block-diagonalized by fermion number dims 81x{1,4,6,4,1}, max block 486x486):
    #     Directly verifies the exact full-U(2) operator identity
    #       C_{u_pm, u_pm}^{kin} = (1/4)(1 +- N^{-2}) + Delta C_{gauge}^{kin}
    #     with ZERO decoupled-mode shortcut, matches the full 3-pair O(lambda_Y^2) formula at lambda_Y=0.01,
    #     and checks the rigorous CAR Cauchy-Schwarz bound |Delta C_{gauge}^{kin}| <= (1 - 1/N) sqrt(y2 p2).
    n_b4 = 3
    a_4_big = np.diag(np.sqrt(np.arange(1, n_b4 + 4, dtype=np.float64)), 1)
    q_4_big = (a_4_big + a_4_big.T) / math.sqrt(2.0 * omega0_ed)
    p_4_big = 1j * (a_4_big.T - a_4_big) * math.sqrt(omega0_ed / 2.0)
    q_4_1 = q_4_big[:n_b4, :n_b4]
    p_4_1 = p_4_big[:n_b4, :n_b4]
    qp_4_1 = (q_4_big @ p_4_big)[:n_b4, :n_b4]
    pq_4_1 = (p_4_big @ q_4_big)[:n_b4, :n_b4]
    q2_4_1 = (q_4_big @ q_4_big)[:n_b4, :n_b4]
    p2_4_1 = (p_4_big @ p_4_big).real[:n_b4, :n_b4]
    H_4_1 = omega0_ed * np.diag(np.arange(n_b4, dtype=np.float64) + 0.5)
    I_4_1 = np.eye(n_b4)

    def _kron4(m0, m1, m2, m3):
        return np.kron(np.kron(m0, m1), np.kron(m2, m3))

    def _op_mode4(op1, mode_idx):
        mats = [I_4_1] * 4
        mats[mode_idx] = op1
        return _kron4(*mats)

    def _op_pair4(op_a, idx_a, op_b, idx_b):
        mats = [I_4_1] * 4
        mats[idx_a] = op_a
        mats[idx_b] = op_b
        return _kron4(*mats)

    q4_modes = [_op_mode4(q_4_1, m) for m in range(4)]
    q2_4_sum = sum(_op_mode4(q2_4_1, m) for m in range(4))
    p2_4_sum = sum(_op_mode4(p2_4_1, m) for m in range(4))
    qp4_diag = [_op_mode4(qp_4_1, m) for m in range(4)]
    pq4_diag = [_op_mode4(pq_4_1, m) for m in range(4)]
    qp4_off = {
        (m, n): _op_pair4(q_4_1, m, p_4_1, n)
        for m in range(4)
        for n in range(4)
        if m != n
    }
    Ib_4 = np.eye(n_b4 ** 4)
    H_b_4 = sum(_op_mode4(H_4_1, m) for m in range(4))

    def _YP_full4(a_i, b_i, c_i, d_i):
        acc = np.zeros((n_b4 ** 4, n_b4 ** 4), dtype=np.complex128)
        for m in range(4):
            tm_ab = T_su2[m][a_i, b_i]
            if tm_ab == 0.0:
                continue
            for n in range(4):
                tn_cd = T_su2[n][c_i, d_i]
                if tn_cd == 0.0:
                    continue
                op_mn = qp4_diag[m] if m == n else qp4_off[(m, n)]
                acc = acc + (tm_ab * tn_cd / float(N_ed)) * op_mn
        return acc

    def _PY_full4(a_i, b_i, c_i, d_i):
        acc = np.zeros((n_b4 ** 4, n_b4 ** 4), dtype=np.complex128)
        for m in range(4):
            tm_ab = T_su2[m][a_i, b_i]
            if tm_ab == 0.0:
                continue
            for n in range(4):
                tn_cd = T_su2[n][c_i, d_i]
                if tn_cd == 0.0:
                    continue
                op_mn = pq4_diag[m] if m == n else qp4_off[(n, m)]
                acc = acc + (tm_ab * tn_cd / float(N_ed)) * op_mn
        return acc

    # Precompute full 4-mode operator lists once for reuse across weak & strong lambda_Y
    delta_terms_4 = []
    for a_i in range(N_ed):
        for b_i in range(N_ed):
            comm_ab = sum(_YP_full4(a_i, c_i, c_i, b_i) - _PY_full4(a_i, c_i, c_i, b_i) for c_i in range(N_ed))
            G_ab = 1j * comm_ab + (1.0 if a_i == b_i else 0.0) * Ib_4
            delta_terms_4.append((G_ab, S_sum_ed[b_i][a_i] / (4.0 * N_ed)))

    ck_terms_4 = {}
    for s_lbl, sgn in [("plus", 1.0), ("minus", -1.0)]:
        tlist = []
        for a_i in range(N_ed):
            for b_i in range(N_ed):
                for c_i in range(N_ed):
                    for d_i in range(N_ed):
                        tlist.append(((-1j) * _YP_full4(b_i, c_i, c_i, d_i), (F_ed[a_i][b_i] @ f_ed[d_i][a_i]) / (2.0 * N_ed)))
                        tlist.append(((-1j) * _YP_full4(a_i, b_i, d_i, a_i), (F_ed[b_i][c_i] @ f_ed[c_i][d_i]) / (2.0 * N_ed)))
                        tlist.append(((-1j) * _YP_full4(b_i, c_i, d_i, a_i), sgn * (F_ed[a_i][b_i] @ f_ed[c_i][d_i]) / (2.0 * N_ed)))
                        tlist.append(((-1j) * _YP_full4(a_i, b_i, c_i, d_i), sgn * (F_ed[b_i][c_i] @ f_ed[d_i][a_i]) / (2.0 * N_ed)))
        ck_terms_4[s_lbl] = tlist

    full_4mode_u2_checks = {}
    for tag4, lam4 in [("weak_lam0.01", 0.01), ("strong_lam0.50", 0.50)]:
        sec_4 = {}
        all_ev_4 = []
        for nf_k, idx_k in nf_sectors.items():
            df_k = len(idx_k)
            H_s = np.kron(H_b_4, np.eye(df_k))
            for m in range(4):
                H_s = H_s + lam4 * math.sqrt(float(N_ed)) * np.kron(q4_modes[m], Sd_ed[m][np.ix_(idx_k, idx_k)])
            ev_s, U_s = eigh(H_s)
            all_ev_4.append(ev_s)
            sec_4[nf_k] = (ev_s, U_s, idx_k)
        e0_4 = min(float(ev_s.min()) for ev_s in all_ev_4)
        Z_4 = sum(float(np.sum(np.exp(-beta * (ev_s - e0_4)))) for ev_s in all_ev_4)
        delta_4 = float(np.real(_exp_sector_bf(sec_4, Z_4, e0_4, beta, delta_terms_4)))
        y2_4 = float(np.real(_exp_sector_bf(sec_4, Z_4, e0_4, beta, [(q2_4_sum / float(N_ed * N_ed), np.eye(16))])))
        p2_4 = float(np.real(_exp_sector_bf(sec_4, Z_4, e0_4, beta, [(p2_4_sum / float(N_ed * N_ed), np.eye(16))])))
        cs_bound_4 = (1.0 - 1.0 / float(N_ed)) * math.sqrt(y2_4 * p2_4)
        ck4 = {}
        for s_lbl, sgn in [("plus", 1.0), ("minus", -1.0)]:
            val_ck = float(np.real(_exp_sector_bf(sec_4, Z_4, e0_4, beta, ck_terms_4[s_lbl])))
            tgt_ck = 0.25 * (1.0 + sgn / (N_ed ** 2)) + delta_4
            ck4[s_lbl] = {"direct": val_ck, "identity_rhs": tgt_ck, "err": abs(val_ck - tgt_ck)}
        entry4 = {
            "n_b_per_mode": n_b4,
            "total_hilbert_dim": (n_b4 ** 4) * 16,
            "lambda_Y": lam4,
            "y2": y2_4,
            "p2": p2_4,
            "delta_gauge_ed_full_4mode": delta_4,
            "car_cauchy_schwarz_bound_N2": cs_bound_4,
            "satisfies_car_cs_bound": (abs(delta_4) <= cs_bound_4),
            "C_kin_plus": ck4["plus"],
            "C_kin_minus": ck4["minus"],
        }
        if tag4 == "weak_lam0.01":
            entry4["analytic_full_3pair"] = anal_3pair
            entry4["analytic_3pair_rel_err"] = abs(delta_4 - anal_3pair) / abs(anal_3pair)
        full_4mode_u2_checks[tag4] = entry4

    # Verify exact operator spectrum 0 <= (1/N) Tr((F f - f F)^2) <= 1 AND the universal CAR
    # gauge-generator operator norm ||G_F||_{C^N x H_F} = 2 - 2/N for N = 1, 2, 3 (Kostant /
    # diagonal U(N) Casimir theorem proving |Delta C_kin_gauge| <= (1 - 1/N) sqrt(y_2 p_2) for all N!).
    s2_operator_bounds = {}
    car_gf_operator_bounds = {}
    for N_s in (1, 2, 3):
        f_s, F_s, dim_s = _build_exact_car_fermions(N_s)
        Ff_s = _mat_mul_op(F_s, f_s, N_s)
        fF_s = _mat_mul_op(f_s, F_s, N_s)
        I_hs = np.eye(dim_s)
        S_s = [[Ff_s[a][b] - fF_s[a][b] for b in range(N_s)] for a in range(N_s)]
        S2_tr_s = _mat_trace_op(_mat_mul_op(S_s, S_s, N_s), N_s) / float(N_s)
        ev_s2 = eigh(S2_tr_s, eigvals_only=True)
        s2_operator_bounds[f"N={N_s}"] = {
            "min_eig": float(ev_s2[0]),
            "max_eig": float(ev_s2[-1]),
        }
        GF_s = [[Ff_s[a][b] + fF_s[a][b] - (I_hs if a == b else np.zeros((dim_s, dim_s))) for b in range(N_s)] for a in range(N_s)]
        GF_big = np.block([[GF_s[a][b] for b in range(N_s)] for a in range(N_s)])
        ev_gf = eigh(GF_big, eigvals_only=True)
        GF_tr_sq = sum(GF_s[a][b] @ GF_s[b][a] for a in range(N_s) for b in range(N_s)) / float(N_s)
        ev_gf_tr = eigh(GF_tr_sq, eigvals_only=True)
        # Exact transposed operator H_bd = sum_a GF_{ab} GF_{da} (unitarily equivalent to GF^2 via U_tr)
        H_trans = np.block([[sum(GF_s[a][b] @ GF_s[d][a] for a in range(N_s)) for d in range(N_s)] for b in range(N_s)])
        ev_ht = eigh(H_trans, eigvals_only=True)
        target_min_gf = -(1.0 - 1.0 / float(N_s))
        target_max_gf = 2.0 - 2.0 / float(N_s)
        car_gf_operator_bounds[f"N={N_s}"] = {
            "GF_min_eig": float(ev_gf[0]),
            "GF_max_eig": float(ev_gf[-1]),
            "kostant_target_min": target_min_gf,
            "kostant_target_max": target_max_gf,
            "kostant_min_err": abs(float(ev_gf[0]) - target_min_gf),
            "kostant_max_err": abs(float(ev_gf[-1]) - target_max_gf),
            "H_trans_max_eig": float(ev_ht[-1]),
            "H_trans_vs_GF_sq_err": abs(float(ev_ht[-1]) - target_max_gf ** 2),
            "tr_GF_sq_over_N_max_eig": float(ev_gf_tr[-1]),
            "rigorous_cs_coeff_1_minus_1_over_N": 1.0 - 1.0 / float(N_s),
        }

    # Independent N=4 3-particle subspace CAR spectrum verification (dim = 4 * C(16, 3) = 2,240)
    # via sparse G_F + deterministic eigsh ('SA' & 'LA') and exact Kostant Casimir formula (lam_i + N - i) / N:
    #   On C^N_bar (x) V_lam = (+) V_{lam - e_i}, N * G_F|_{V_{lam - e_i}} = -(1/2)(C_2(lam - e_i) - C_2(lam) - C_2(-e_N))
    #   = lam_i + N - i, saturated in the (N-1)-particle sector by:
    #     lam_max = (3, -1, -1, -1), i = 1 -> (3 + 4 - 1) / 4 = +1.50 = 2 - 2/4,
    #     lam_min = (1, 1, 1, -3),   i = 4 -> (-3 + 4 - 4) / 4 = -0.75 = -(1 - 1/4).
    N4 = 4
    n_modes_4 = N4 * N4
    states_4 = list(itertools.combinations(range(n_modes_4), 3))
    state_idx_4 = {s: idx for idx, s in enumerate(states_4)}
    dim_f4 = len(states_4)
    dim_tot4 = N4 * dim_f4
    rows_4, cols_4, vals_4 = [], [], []
    inv_n4 = 1.0 / float(N4)
    for a_i in range(N4):
        for b_i in range(N4):
            for c_i in range(N4):
                for p_idx, q_idx, coeff in (
                    (c_i * N4 + a_i, c_i * N4 + b_i, inv_n4),
                    (b_i * N4 + c_i, a_i * N4 + c_i, -inv_n4),
                ):
                    for j_st, st in enumerate(states_4):
                        if q_idx not in st:
                            continue
                        pos_q = st.index(q_idx)
                        rem = st[:pos_q] + st[pos_q + 1 :]
                        if p_idx in rem:
                            continue
                        ins = 0
                        while ins < len(rem) and rem[ins] < p_idx:
                            ins += 1
                        new_st = rem[:ins] + (p_idx,) + rem[ins:]
                        sgn_f = -1.0 if ((pos_q + ins) & 1) else 1.0
                        rows_4.append(a_i * dim_f4 + state_idx_4[new_st])
                        cols_4.append(b_i * dim_f4 + j_st)
                        vals_4.append(coeff * sgn_f)
    GF4_sp = sp.csc_matrix((vals_4, (rows_4, cols_4)), shape=(dim_tot4, dim_tot4))
    gf4_sym_err = float(sp.linalg.norm(GF4_sp - GF4_sp.T))
    v0_det4 = np.cos(np.arange(1, dim_tot4 + 1, dtype=np.float64))
    ev4_sa = eigsh(GF4_sp, k=4, which="SA", v0=v0_det4, tol=1e-14, return_eigenvectors=False)
    ev4_la = eigsh(GF4_sp, k=4, which="LA", v0=v0_det4, tol=1e-14, return_eigenvectors=False)
    gf4_min = float(np.min(ev4_sa))
    gf4_max = float(np.max(ev4_la))

    def _c2_un(mu, n_u):
        return sum(mu[j] * (mu[j] + n_u + 1 - 2 * (j + 1)) for j in range(n_u))

    def _kostant_casimir_eig(lam, i_1based, n_u):
        lam_minus = list(lam)
        lam_minus[i_1based - 1] -= 1
        e_bar = [0] * (n_u - 1) + [-1]
        cas_diff = -0.5 * (_c2_un(lam_minus, n_u) - _c2_un(lam, n_u) - _c2_un(e_bar, n_u))
        formula_val = float(lam[i_1based - 1] + n_u - i_1based)
        return cas_diff, formula_val

    kostant_casimir_max_err = 0.0
    for n_u in (2, 3, 4):
        lam_hi = [n_u - 1] + [-1] * (n_u - 1)
        lam_lo = [1] * (n_u - 1) + [-(n_u - 1)]
        lam_adj = [1] + [0] * (n_u - 2) + [-1]
        for lam_t, i_t in ((lam_hi, 1), (lam_lo, n_u), (lam_adj, 1), (lam_adj, n_u)):
            c_val, f_val = _kostant_casimir_eig(lam_t, i_t, n_u)
            kostant_casimir_max_err = max(kostant_casimir_max_err, abs(c_val - f_val))

    n4_target_min = -(1.0 - 1.0 / float(N4))
    n4_target_max = 2.0 - 2.0 / float(N4)
    n4_3particle_car_spectrum = {
        "N": int(N4),
        "n_fermions": 3,
        "fock_subspace_dim": int(dim_f4),
        "total_matrix_dim": int(dim_tot4),
        "nnz": int(GF4_sp.nnz),
        "symmetry_fro_err": gf4_sym_err,
        "GF_min_eig_SA": gf4_min,
        "GF_max_eig_LA": gf4_max,
        "kostant_target_min": n4_target_min,
        "kostant_target_max": n4_target_max,
        "kostant_min_err": abs(gf4_min - n4_target_min),
        "kostant_max_err": abs(gf4_max - n4_target_max),
        "kostant_casimir_formula_lam_i_plus_N_minus_i_max_err": float(kostant_casimir_max_err),
        "rigorous_cs_coeff_1_minus_1_over_4": 1.0 - 1.0 / float(N4),
    }

    return {
        "n1_ed_observables": ed_obs,
        "n1_ed_realtime": ed_realtime,
        "n1_M4_formula_err": abs(ed_M4_direct - ed_M4_formula),
        "ward_single_trace_collapse": {
            "P20_comm_H_Q_fro_norm": comm_HQ_p20_norm,
            "P20_anticomm_Q_Qdag_minus_H_fro_norm": anticomm_QQd_minus_H_p20_norm,
            "Tr_rho_comm_Q_F": ward_comm,
            "Tr_rho_comm_Q_yF": ward_comm_yF,
            "Tr_rho_anticomm_Q_F": ward_anticomm,
            "Wprime_over_sqrt2": Wprime_over_sqrt2,
            "ward_anticomm_err": ward_anticomm_err,
        },
        "n1_n2_car_identities": alg_checks,
        "n2_fock_ed_delta_gauge": n2_fock_ed_gauge_check,
        "n2_full_4mode_u2_identity_check": full_4mode_u2_checks,
        "s2_operator_spectrum_N1_to_N3": s2_operator_bounds,
        "car_cauchy_schwarz_delta_analysis": {
            "theorem": "Exact Kostant/U(N)-Casimir CAR bound: ||G_F||_{C^N x H_F} = 2 - 2/N => |Delta C_kin_gauge| <= (1 - 1/N) sqrt(y_2 p_2) <= sqrt(y_2 p_2) for ALL N >= 1 and ALL quantum states",
            "N1_to_N3_exact_operator_spectra": car_gf_operator_bounds,
            "N4_3particle_sparse_spectrum": n4_3particle_car_spectrum,
        },
    }


# ---------------------------------------------------------------------------
# 2. Level-2 Non-Factorized Closure (Planar N -> inf AND N = 1)
# ---------------------------------------------------------------------------

def _build_mp_level2_cvxpy(mode, beta=1.0, y2_box=None, m_gr=5, delta_mode="free"):
    """Build Level-2 non-factorized Marinari-Parisi CVXPY system (m = g = beta = 1).

    `mode`: 'planar' (N -> inf, w30 & w21 independent, 4x4 + 2x2 Gram, y2_sq box,
                      and exact shared O(1) gauge-charge auxiliary Delta C_{gauge}^{kin})
         or 'N1'     (exact N=1 algebra, Delta C_{gauge}^{kin} = 0 identically,
                      w30 == w21 == w3, 3x3 Gram).
    `delta_mode`: 'free' (assumption-free unconstrained Delta in R)
               or 'nonpos' (conditional on non-perturbative color screening Delta <= 0).
    """
    y2 = cp.Variable(nonneg=True)
    y4 = cp.Variable(nonneg=True)
    y6 = cp.Variable(nonneg=True)
    w1 = cp.Variable()
    w30 = cp.Variable()
    w21 = cp.Variable()

    p2 = 2.0 * y4 - 0.5 * y2 + 2.0 * w1
    H_expr = 1.5 * y4 - 0.5 * y2 + 3.0 * w1 + (1.0 / 32.0)

    constraints = [
        p2 >= 0.0,
        H_expr >= 0.0,
        cp.bmat([[1.0, y2], [y2, y4]]) >> 0,
        cp.bmat([[y2, y4], [y4, y6]]) >> 0,
    ]
    rt2 = math.sqrt(2.0)

    if mode == "planar":
        y2_lo, y2_hi = y2_box
        y2_sq = cp.Variable(nonneg=True)
        delta_gauge = cp.Variable()
        constraints.extend([
            y2 >= y2_lo,
            y2 <= y2_hi,
            cp.bmat([[1.0, y2], [y2, y2_sq]]) >> 0,
            y2_sq <= (y2_lo + y2_hi) * y2 - y2_lo * y2_hi,
        ])
        if delta_mode == "nonpos":
            constraints.append(delta_gauge <= 0.0)
        elif delta_mode == "car_cs":
            # Exact universal CAR Cauchy-Schwarz bound |Delta| <= sqrt(y_2 p_2) (N -> inf limit of (1 - 1/N) sqrt(y_2 p_2))
            constraints.append(cp.bmat([[y2, delta_gauge], [delta_gauge, p2]]) >> 0)
        elif delta_mode != "free":
            raise ValueError(f"Unknown delta_mode: {delta_mode!r}")

        # 3x3 Bosonic odd KMS on {Y, P_tilde, Y^3}
        A_b = cp.bmat([
            [y2, -0.5, y4],
            [-0.5, p2, -y2],
            [y4, -y2, y6],
        ])
        B_b = cp.bmat([
            [y2, 0.5, y4],
            [0.5, p2, y2],
            [y4, y2, y6],
        ])
        c_py3 = -(2.0 * y6 - 0.5 * y4 + 2.0 * w30)
        C_b = cp.bmat([
            [0.5, -p2, y2],
            [-p2, 2.0 * y2 - 0.25, c_py3],
            [y2, c_py3, y4 + 1.5 * y2_sq],
        ])
        constraints.extend(kc.add_matkms_gr_constraints(A_b, B_b, C_b, beta, m=m_gr))

        # 2x2 Fermionic KMS on {f, u_+} + scalar u_- KMS sharing Delta := Delta C_{gauge}^{kin}
        A_f = cp.bmat([[0.5, rt2 * w1], [rt2 * w1, 0.5 * y2]])
        B_f = cp.bmat([[0.5, -rt2 * w1], [-rt2 * w1, 0.5 * y2]])
        C_f = cp.bmat([[-2.0 * w1, -y2 / rt2], [-y2 / rt2, 0.25 + delta_gauge - w30 - 3.0 * w21]])
        constraints.extend(kc.add_matkms_gr_constraints(A_f, B_f, C_f, beta, m=m_gr))
        constraints.append(0.25 + delta_gauge - w30 + w21 >= 0.0)

        # 4x4 (C-even) + 2x2 (C-odd) Fermionic Gram matrices
        G4 = cp.bmat([
            [0.5, rt2 * w1, y2 / rt2, 0.0],
            [rt2 * w1, 0.5 * y2, w30 + w21, rt2 * w21],
            [y2 / rt2, w30 + w21, 0.5 * (y4 + y2_sq), 0.0],
            [0.0, rt2 * w21, 0.0, 0.5 * y2_sq],
        ])
        G2 = cp.bmat([
            [0.5 * y2, w30 - w21],
            [w30 - w21, 0.5 * (y4 - y2_sq)],
        ])
        constraints.extend([G4 >> 0, G2 >> 0])
    elif mode == "N1":
        constraints.append(w21 == w30)
        # 3x3 Bosonic odd KMS on {y, p_tilde, y^3}
        A_b = cp.bmat([
            [y2, -0.5, y4],
            [-0.5, p2, -1.5 * y2],
            [y4, -1.5 * y2, y6],
        ])
        B_b = cp.bmat([
            [y2, 0.5, y4],
            [0.5, p2, 1.5 * y2],
            [y4, 1.5 * y2, y6],
        ])
        c_py3 = -(2.0 * y6 - 0.5 * y4 + 2.0 * w30)
        C_b = cp.bmat([
            [0.5, -p2, 1.5 * y2],
            [-p2, 3.0 * y2 - 0.25, c_py3],
            [1.5 * y2, c_py3, 4.5 * y4],
        ])
        constraints.extend(kc.add_matkms_gr_constraints(A_b, B_b, C_b, beta, m=m_gr))

        # 2x2 Fermionic KMS on {f, sqrt(2) y f}
        A_f = cp.bmat([[0.5, rt2 * w1], [rt2 * w1, y2]])
        B_f = cp.bmat([[0.5, -rt2 * w1], [-rt2 * w1, y2]])
        C_f = cp.bmat([[-2.0 * w1, -rt2 * y2], [-rt2 * y2, 0.5 - 4.0 * w30]])
        constraints.extend(kc.add_matkms_gr_constraints(A_f, B_f, C_f, beta, m=m_gr))

        # 3x3 Fermionic Gram on {f, y f, y^2 f}
        G3 = cp.bmat([
            [0.5, w1, 0.5 * y2],
            [w1, 0.5 * y2, w30],
            [0.5 * y2, w30, 0.5 * y4],
        ])
        constraints.append(G3 >> 0)
    else:
        raise ValueError(f"Unknown mode: {mode!r}")

    exprs = {
        "H": H_expr,
        "y2": y2,
        "y4": y4,
        "y6": y6,
        "p2": p2,
        "w1": w1,
        "w30": w30,
        "w21": w21,
    }
    return exprs, constraints


def _solve_mp_level2_qics(mode, obj_coeffs, offset, sense, beta=1.0, y2_box=None, delta_mode="free"):
    """Exact QICS OpPerspecEpi solver for Level-2 non-factorized Marinari-Parisi."""
    # Variables: 0:y2, 1:y4, 2:y6, 3:w1, 4:w30, 5:w21 [, 6:y2_sq, 7:delta_gauge if planar]
    is_planar = (mode == "planar")
    n_v = 8 if is_planar else 6
    qb = kc.QicsProblemBuilder(n_v)
    rt2 = math.sqrt(2.0)

    # p2 = 2 y4 - 0.5 y2 + 2 w1 >= 0
    qb.add_ineq_ge(0.0, {1: 2.0, 0: -0.5, 3: 2.0})
    # H = 1.5 y4 - 0.5 y2 + 3 w1 + 1/32 >= 0
    qb.add_ineq_ge(1.0 / 32.0, {1: 1.5, 0: -0.5, 3: 3.0})

    # Bosonic Hankel PSD
    qb.add_psd(
        np.diag([1.0, 0.0]),
        {0: np.array([[0.0, 1.0], [1.0, 0.0]]), 1: np.diag([0.0, 1.0])},
    )
    qb.add_psd(
        np.zeros((2, 2)),
        {0: np.diag([1.0, 0.0]), 1: np.array([[0.0, 1.0], [1.0, 0.0]]), 2: np.diag([0.0, 1.0])},
    )

    if is_planar:
        y2_lo, y2_hi = y2_box
        qb.add_ineq_ge(-y2_lo, {0: 1.0})
        qb.add_ineq_ge(y2_hi, {0: -1.0})
        qb.add_psd(
            np.diag([1.0, 0.0]),
            {0: np.array([[0.0, 1.0], [1.0, 0.0]]), 6: np.diag([0.0, 1.0])},
        )
        qb.add_ineq_ge(-y2_lo * y2_hi, {0: (y2_lo + y2_hi), 6: -1.0})
        if delta_mode == "nonpos":
            qb.add_ineq_ge(0.0, {7: -1.0})
        elif delta_mode == "car_cs":
            # [[y2, delta_gauge], [delta_gauge, p2]] >> 0 where p2 = 2 y4 - 0.5 y2 + 2 w1
            qb.add_psd(
                np.zeros((2, 2)),
                {
                    0: np.diag([1.0, -0.5]),
                    1: np.diag([0.0, 2.0]),
                    3: np.diag([0.0, 2.0]),
                    7: np.array([[0.0, 1.0], [1.0, 0.0]]),
                },
            )
        elif delta_mode != "free":
            raise ValueError(f"Unknown delta_mode: {delta_mode!r}")

        # 3x3 Bosonic odd KMS
        Ab0 = np.array([[0.0, -0.5, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 0.0]])
        Bb0 = np.array([[0.0, 0.5, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 0.0]])
        Ab_d = {
            0: np.array([[1.0, 0.0, 0.0], [0.0, -0.5, -1.0], [0.0, -1.0, 0.0]]),
            1: np.array([[0.0, 0.0, 1.0], [0.0, 2.0, 0.0], [1.0, 0.0, 0.0]]),
            2: np.diag([0.0, 0.0, 1.0]),
            3: np.diag([0.0, 2.0, 0.0]),
        }
        Bb_d = {
            0: np.array([[1.0, 0.0, 0.0], [0.0, -0.5, 1.0], [0.0, 1.0, 0.0]]),
            1: np.array([[0.0, 0.0, 1.0], [0.0, 2.0, 0.0], [1.0, 0.0, 0.0]]),
            2: np.diag([0.0, 0.0, 1.0]),
            3: np.diag([0.0, 2.0, 0.0]),
        }
        Cb0 = np.diag([0.5, -0.25, 0.0])
        Cb_d = {
            0: np.array([[0.0, 0.5, 1.0], [0.5, 2.0, 0.0], [1.0, 0.0, 0.0]]),
            1: np.array([[0.0, -2.0, 0.0], [-2.0, 0.0, 0.5], [0.0, 0.5, 1.0]]),
            2: np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -2.0], [0.0, -2.0, 0.0]]),
            3: np.array([[0.0, -2.0, 0.0], [-2.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
            4: np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -2.0], [0.0, -2.0, 0.0]]),
            6: np.diag([0.0, 0.0, 1.5]),
        }
        qb.add_matkms(beta, Ab0, Ab_d, Bb0, Bb_d, Cb0, Cb_d)

        # 2x2 Fermionic KMS + scalar u_- sharing delta_gauge (index 7)
        Af0 = np.diag([0.5, 0.0])
        Af_d = {0: np.diag([0.0, 0.5]), 3: np.array([[0.0, rt2], [rt2, 0.0]])}
        Bf_d = {0: np.diag([0.0, 0.5]), 3: np.array([[0.0, -rt2], [-rt2, 0.0]])}
        Cf0 = np.diag([0.0, 0.25])
        Cf_d = {
            0: np.array([[0.0, -1.0 / rt2], [-1.0 / rt2, 0.0]]),
            3: np.diag([-2.0, 0.0]),
            4: np.diag([0.0, -1.0]),
            5: np.diag([0.0, -3.0]),
            7: np.diag([0.0, 1.0]),
        }
        qb.add_matkms(beta, Af0, Af_d, Af0, Bf_d, Cf0, Cf_d)
        qb.add_ineq_ge(0.25, {4: -1.0, 5: 1.0, 7: 1.0})

        # 4x4 + 2x2 Fermionic Gram
        G4_0 = np.diag([0.5, 0.0, 0.0, 0.0])
        G4_d = {
            0: np.array([
                [0.0, 0.0, 1.0 / rt2, 0.0],
                [0.0, 0.5, 0.0, 0.0],
                [1.0 / rt2, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0],
            ]),
            1: np.diag([0.0, 0.0, 0.5, 0.0]),
            3: np.array([
                [0.0, rt2, 0.0, 0.0],
                [rt2, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0],
            ]),
            4: np.array([
                [0.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.0],
            ]),
            5: np.array([
                [0.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, rt2],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, rt2, 0.0, 0.0],
            ]),
            6: np.diag([0.0, 0.0, 0.5, 0.5]),
        }
        qb.add_psd(G4_0, G4_d)

        G2_d = {
            0: np.diag([0.5, 0.0]),
            1: np.diag([0.0, 0.5]),
            4: np.array([[0.0, 1.0], [1.0, 0.0]]),
            5: np.array([[0.0, -1.0], [-1.0, 0.0]]),
            6: np.diag([0.0, -0.5]),
        }
        qb.add_psd(np.zeros((2, 2)), G2_d)
    else:
        qb.add_eq({4: 1.0, 5: -1.0}, 0.0)
        Ab0 = np.array([[0.0, -0.5, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 0.0]])
        Bb0 = np.array([[0.0, 0.5, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 0.0]])
        Ab_d = {
            0: np.array([[1.0, 0.0, 0.0], [0.0, -0.5, -1.5], [0.0, -1.5, 0.0]]),
            1: np.array([[0.0, 0.0, 1.0], [0.0, 2.0, 0.0], [1.0, 0.0, 0.0]]),
            2: np.diag([0.0, 0.0, 1.0]),
            3: np.diag([0.0, 2.0, 0.0]),
        }
        Bb_d = {
            0: np.array([[1.0, 0.0, 0.0], [0.0, -0.5, 1.5], [0.0, 1.5, 0.0]]),
            1: np.array([[0.0, 0.0, 1.0], [0.0, 2.0, 0.0], [1.0, 0.0, 0.0]]),
            2: np.diag([0.0, 0.0, 1.0]),
            3: np.diag([0.0, 2.0, 0.0]),
        }
        Cb0 = np.diag([0.5, -0.25, 0.0])
        Cb_d = {
            0: np.array([[0.0, 0.5, 1.5], [0.5, 3.0, 0.0], [1.5, 0.0, 0.0]]),
            1: np.array([[0.0, -2.0, 0.0], [-2.0, 0.0, 0.5], [0.0, 0.5, 4.5]]),
            2: np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -2.0], [0.0, -2.0, 0.0]]),
            3: np.array([[0.0, -2.0, 0.0], [-2.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
            4: np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -2.0], [0.0, -2.0, 0.0]]),
        }
        qb.add_matkms(beta, Ab0, Ab_d, Bb0, Bb_d, Cb0, Cb_d)

        Af0 = np.diag([0.5, 0.0])
        Af_d = {0: np.diag([0.0, 1.0]), 3: np.array([[0.0, rt2], [rt2, 0.0]])}
        Bf_d = {0: np.diag([0.0, 1.0]), 3: np.array([[0.0, -rt2], [-rt2, 0.0]])}
        Cf0 = np.diag([0.0, 0.5])
        Cf_d = {
            0: np.array([[0.0, -rt2], [-rt2, 0.0]]),
            3: np.diag([-2.0, 0.0]),
            4: np.diag([0.0, -4.0]),
        }
        qb.add_matkms(beta, Af0, Af_d, Af0, Bf_d, Cf0, Cf_d)

        G3_0 = np.diag([0.5, 0.0, 0.0])
        G3_d = {
            0: np.array([[0.0, 0.0, 0.5], [0.0, 0.5, 0.0], [0.5, 0.0, 0.0]]),
            1: np.diag([0.0, 0.0, 0.5]),
            3: np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
            4: np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]]),
        }
        qb.add_psd(G3_0, G3_d)

    val, _, info = qb.solve(obj_coeffs, sense=sense, offset=offset, tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
    return val, info


def run_level2_closure_and_sos(sec1):
    beta = 1.0
    H_obj = {1: 1.5, 0: -0.5, 3: 3.0}
    H_off = 1.0 / 32.0

    # 1.0) Unconditional Level-1 planar y_2 outer box (ZERO y_2^2 bilinear term, ZERO Delta,
    #      ZERO assumed prior y_2 box): 2x2 bosonic KMS on {Y, P_tilde}, 2x2 fermionic Gram
    #      on {f, u_+}, scalar fermionic KMS -2 w_1 >= 0, Hankel [[1, y_2], [y_2, y_4]] >> 0.
    y2_l1 = cp.Variable(nonneg=True)
    y4_l1 = cp.Variable(nonneg=True)
    w1_l1 = cp.Variable()
    p2_l1 = 2.0 * y4_l1 - 0.5 * y2_l1 + 2.0 * w1_l1
    H_l1 = 1.5 * y4_l1 - 0.5 * y2_l1 + 3.0 * w1_l1 + (1.0 / 32.0)
    rt2_l1 = math.sqrt(2.0)
    cons_l1 = [
        p2_l1 >= 0.0,
        H_l1 >= 0.0,
        cp.bmat([[1.0, y2_l1], [y2_l1, y4_l1]]) >> 0,
        cp.bmat([[0.5, rt2_l1 * w1_l1], [rt2_l1 * w1_l1, 0.5 * y2_l1]]) >> 0,
        -2.0 * w1_l1 >= 0.0,
    ]
    cons_l1.extend(
        kc.add_matkms_gr_constraints(
            cp.bmat([[y2_l1, -0.5], [-0.5, p2_l1]]),
            cp.bmat([[y2_l1, 0.5], [0.5, p2_l1]]),
            cp.bmat([[0.5, -p2_l1], [-p2_l1, 2.0 * y2_l1 - 0.25]]),
            beta,
            m=5,
        )
    )
    y2_l1_lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(y2_l1), cons_l1), tol=1e-8, max_iter=500)
    y2_l1_hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(y2_l1), cons_l1), tol=1e-8, max_iter=500)
    unconditional_l1_y2_box = [y2_l1_lo, y2_l1_hi]

    def _run_planar_variant(delta_mode):
        # CLARABEL tol=1e-8 reaches strict `optimal` on both `free` and `car_cs`;
        # on `nonpos`, M4_min stalls at gap=1.16e-8 (AlmostSolved), so `nonpos` retains tol=1e-7.
        # All QICS OpPerspecEpi solves run at uniform tol=1e-8 (`optimal`).
        sol_tol = 1e-7 if delta_mode == "nonpos" else 1e-8
        qics_tol = 1e-8
        y2_box = [max(0.0, y2_l1_lo - 1e-5), y2_l1_hi + 1e-5]
        box_history = []
        for _ in range(6):
            exprs_p, cons_p = _build_mp_level2_cvxpy(
                "planar", beta=beta, y2_box=y2_box, m_gr=5, delta_mode=delta_mode
            )
            lo_new = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(exprs_p["y2"]), cons_p), tol=sol_tol, max_iter=500)
            hi_new = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(exprs_p["y2"]), cons_p), tol=sol_tol, max_iter=500)
            y2_box = [max(y2_box[0], lo_new - 1e-6), min(y2_box[1], hi_new + 1e-6)]
            box_history.append([lo_new, hi_new])

        exprs_p, cons_p = _build_mp_level2_cvxpy(
            "planar", beta=beta, y2_box=y2_box, m_gr=5, delta_mode=delta_mode
        )
        gr5_map = {}
        for k in ("H", "y2", "y4", "y6", "p2", "w1", "w30", "w21"):
            lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(exprs_p[k]), cons_p), tol=sol_tol, max_iter=500)
            hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(exprs_p[k]), cons_p), tol=sol_tol, max_iter=500)
            gr5_map[k] = [lo, hi]

        qics_H_min, info_q_min = _solve_mp_level2_qics(
            "planar", H_obj, H_off, "min", beta=beta, y2_box=y2_box, delta_mode=delta_mode
        )
        qics_H_max, info_q_max = _solve_mp_level2_qics(
            "planar", H_obj, H_off, "max", beta=beta, y2_box=y2_box, delta_mode=delta_mode
        )

        # Bound planar M4 = 4 y6 - 2 y4 + 0.25 y2 + 8 w30 - 2 w1 + s2 (with s2 in [0, 1])
        M4_core_p = (
            4.0 * exprs_p["y6"]
            - 2.0 * exprs_p["y4"]
            + 0.25 * exprs_p["y2"]
            + 8.0 * exprs_p["w30"]
            - 2.0 * exprs_p["w1"]
        )
        m4_p_lo = max(0.0, kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(M4_core_p), cons_p), tol=sol_tol, max_iter=500))
        m4_p_hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(M4_core_p), cons_p), tol=sol_tol, max_iter=500) + 1.0
        gr5_map["M4_even"] = [m4_p_lo, m4_p_hi]
        return (
            y2_box,
            box_history,
            gr5_map,
            [qics_H_min, qics_H_max],
            {"min": info_q_min, "max": info_q_max},
            sol_tol,
            qics_tol,
        )

    # 1a) Primary unconstrained-Delta planar N -> inf closure (Delta C_{gauge}^{kin} unconstrained in R)
    (
        y2_box,
        box_history,
        planar_gr5,
        planar_qics_H,
        planar_qics_info,
        planar_free_clarabel_tol,
        planar_free_qics_tol,
    ) = _run_planar_variant("free")

    # 1b) Unconditional CAR Cauchy-Schwarz bounded planar closure (|Delta C_{gauge}^{kin}| <= sqrt(y_2 p_2))
    (
        y2_box_cs,
        box_hist_cs,
        planar_gr5_cs,
        planar_qics_H_cs,
        planar_qics_info_cs,
        planar_cs_clarabel_tol,
        planar_cs_qics_tol,
    ) = _run_planar_variant("car_cs")
    planar_car_cs = {
        "assumption_note": "Unconditional exact CAR Cauchy-Schwarz bound |Delta C_kin_gauge| <= sqrt(y_2 p_2) from ||G_F|| = 2 - 2/N",
        "clarabel_tol": float(planar_cs_clarabel_tol),
        "qics_tol": float(planar_cs_qics_tol),
        "y2_box_converged": y2_box_cs,
        "y2_box_history": box_hist_cs,
        "gr5": planar_gr5_cs,
        "qics_H": planar_qics_H_cs,
        "qics_info": planar_qics_info_cs,
    }

    # 1c) Conditional color-screening sensitivity (Delta C_{gauge}^{kin} <= 0)
    (
        y2_box_np,
        box_hist_np,
        planar_gr5_np,
        planar_qics_H_np,
        planar_qics_info_np,
        planar_np_clarabel_tol,
        planar_np_qics_tol,
    ) = _run_planar_variant("nonpos")
    planar_conditional_nonpos = {
        "assumption_note": "Conditional on non-perturbative color screening Delta C_kin_gauge <= 0",
        "clarabel_tol": float(planar_np_clarabel_tol),
        "qics_tol": float(planar_np_qics_tol),
        "y2_box_converged": y2_box_np,
        "y2_box_history": box_hist_np,
        "gr5": planar_gr5_np,
        "qics_H": planar_qics_H_np,
        "qics_info": planar_qics_info_np,
    }

    # 2) N = 1 Level-2 non-factorized closure (MatKMS(GR5) + QICS OpPerspecEpi, uniform tol=1e-8)
    n1_clarabel_tol = 1e-8
    n1_qics_tol = 1e-8
    exprs_n1, cons_n1 = _build_mp_level2_cvxpy("N1", beta=beta, m_gr=5)
    n1_gr5 = {}
    for k in ("H", "y2", "y4", "y6", "p2", "w1", "w30"):
        lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(exprs_n1[k]), cons_n1), tol=n1_clarabel_tol, max_iter=500)
        hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(exprs_n1[k]), cons_n1), tol=n1_clarabel_tol, max_iter=500)
        n1_gr5[k] = [lo, hi]
    n1_qics_H_min, info_n1q_min = _solve_mp_level2_qics("N1", H_obj, H_off, "min", beta=beta)
    n1_qics_H_max, info_n1q_max = _solve_mp_level2_qics("N1", H_obj, H_off, "max", beta=beta)

    M4_n1_expr = 4.0 * exprs_n1["y6"] - 2.0 * exprs_n1["y4"] + 0.25 * exprs_n1["y2"] + 1.0 + 8.0 * exprs_n1["w30"] - 2.0 * exprs_n1["w1"]
    m4_n1_lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(M4_n1_expr), cons_n1), tol=n1_clarabel_tol, max_iter=500)
    m4_n1_hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(M4_n1_expr), cons_n1), tol=n1_clarabel_tol, max_iter=500)
    n1_gr5["M4_even"] = [m4_n1_lo, m4_n1_hi]

    # Check 100% N=1 ED containment across all 7 observables
    ed_obs = sec1["n1_ed_observables"]
    key_map = [("H", "H"), ("y2", "y2"), ("y4", "y4"), ("y6", "y6"), ("p2", "p2"), ("w1", "w1"), ("w30", "w3")]
    n1_ed_containment = {
        k_bs: (n1_gr5[k_bs][0] - 1e-6 <= ed_obs[k_ed] <= n1_gr5[k_bs][1] + 1e-6)
        for k_bs, k_ed in key_map
    }

    # 3) ED-free `np.sinc` continuous SOS real-time SK comb (t in {0.2, 0.4, 0.6, 0.8, 1.0})
    n1_even_moments = [tuple(n1_gr5["y2"]), tuple(n1_gr5["p2"]), tuple(n1_gr5["M4_even"])]
    n1_odd_moments = [(1.0, 1.0), (6.0 * n1_gr5["y2"][0] - 0.5, 6.0 * n1_gr5["y2"][1] - 0.5)]

    planar_even_moments = [tuple(planar_gr5["y2"]), tuple(planar_gr5["p2"]), tuple(planar_gr5["M4_even"])]
    planar_odd_moments = [(1.0, 1.0), (4.0 * planar_gr5["y2"][0] - 0.5, 4.0 * planar_gr5["y2"][1] - 0.5)]

    ed_rt = sec1["n1_ed_realtime"]
    sos_n1 = {}
    sos_planar = {}
    n1_bracket_count = 0
    for t_val in (0.2, 0.4, 0.6, 0.8, 1.0):
        tk = f"t={t_val:.1f}"
        n1_C = kc.solve_continuous_sos_sk("C", t_val, n1_even_moments, u_max=64.0, n_segments=4, poly_deg=10)
        n1_GR = kc.solve_continuous_sos_sk("GR", t_val, n1_odd_moments, u_max=64.0, n_segments=4, poly_deg=10)
        n1_W = kc.solve_continuous_sos_sk("W", t_val, n1_even_moments, u_max=64.0, n_segments=4, poly_deg=10)
        br_C = (n1_C["lower"] - 1e-6 <= ed_rt[tk]["C"] <= n1_C["upper"] + 1e-6)
        br_GR = (n1_GR["lower"] - 1e-6 <= ed_rt[tk]["neg_GR"] <= n1_GR["upper"] + 1e-6)
        br_W = (n1_W["lower"] - 1e-6 <= ed_rt[tk]["W"] <= n1_W["upper"] + 1e-6)
        n1_bracket_count += int(br_C) + int(br_GR) + int(br_W)
        sos_n1[tk] = {
            "C": n1_C, "neg_GR": n1_GR, "W": n1_W,
            "ed": ed_rt[tk],
            "brackets": {"C": br_C, "neg_GR": br_GR, "W": br_W},
        }

        pl_C = kc.solve_continuous_sos_sk("C", t_val, planar_even_moments, u_max=64.0, n_segments=4, poly_deg=10)
        pl_GR = kc.solve_continuous_sos_sk("GR", t_val, planar_odd_moments, u_max=64.0, n_segments=4, poly_deg=10)
        pl_W = kc.solve_continuous_sos_sk("W", t_val, planar_even_moments, u_max=64.0, n_segments=4, poly_deg=10)
        sos_planar[tk] = {"C": pl_C, "neg_GR": pl_GR, "W": pl_W}

    return {
        "planar_level1_unconditional_y2_box": unconditional_l1_y2_box,
        "planar_delta_free_asymptotic_note": (
            "With Delta C_kin_gauge unconstrained in R, sup(w_1) -> 0^- as Delta -> +inf "
            "(O(1/Delta) tail); strictly negative w_1 <= -0.0713 requires color screening Delta <= 0"
        ),
        "planar_sos_moment_source": "planar_gr5_delta_free_conservative_outer_box",
        "branch_solver_tolerances": {
            "planar_free": {"clarabel_tol": float(planar_free_clarabel_tol), "qics_tol": float(planar_free_qics_tol)},
            "planar_car_cs": {"clarabel_tol": float(planar_cs_clarabel_tol), "qics_tol": float(planar_cs_qics_tol)},
            "planar_nonpos": {"clarabel_tol": float(planar_np_clarabel_tol), "qics_tol": float(planar_np_qics_tol)},
            "N1": {"clarabel_tol": float(n1_clarabel_tol), "qics_tol": float(n1_qics_tol)},
        },
        "clarabel_tol": float(planar_free_clarabel_tol),
        "qics_tol": float(planar_free_qics_tol),
        "planar_y2_box_converged": y2_box,
        "planar_y2_box_history": box_history,
        "planar_level2_gr5": planar_gr5,
        "planar_level2_qics_H": planar_qics_H,
        "planar_qics_info": planar_qics_info,
        "planar_level2_car_cauchy_schwarz": planar_car_cs,
        "planar_level2_conditional_nonpos_delta": planar_conditional_nonpos,
        "n1_clarabel_tol": float(n1_clarabel_tol),
        "n1_qics_tol": float(n1_qics_tol),
        "n1_level2_gr5": n1_gr5,
        "n1_level2_qics_H": [n1_qics_H_min, n1_qics_H_max],
        "n1_qics_info": {"min": info_n1q_min, "max": info_n1q_max},
        "n1_ed_7_observable_containment": n1_ed_containment,
        "continuous_sos_n1": sos_n1,
        "continuous_sos_planar": sos_planar,
        "n1_realtime_ed_bracket_count": n1_bracket_count,
    }


def run():
    kc.enforce_single_threaded()
    sec1 = run_n1_n2_algebra_and_ward()
    sec2 = run_level2_closure_and_sos(sec1)

    alg1 = sec1["n1_n2_car_identities"]["N=1"]
    alg2 = sec1["n1_n2_car_identities"]["N=2"]
    ward = sec1["ward_single_trace_collapse"]
    fock2 = sec1["n2_fock_ed_delta_gauge"]
    f4_weak = sec1["n2_full_4mode_u2_identity_check"]["weak_lam0.01"]
    f4_strong = sec1["n2_full_4mode_u2_identity_check"]["strong_lam0.50"]
    car_cs_specs = sec1["car_cauchy_schwarz_delta_analysis"]["N1_to_N3_exact_operator_spectra"]
    n4_car_spec = sec1["car_cauchy_schwarz_delta_analysis"]["N4_3particle_sparse_spectrum"]
    cond_np = sec2["planar_level2_conditional_nonpos_delta"]
    car_cs_l2 = sec2["planar_level2_car_cauchy_schwarz"]
    all_7_contained = all(sec2["n1_ed_7_observable_containment"].values())
    all_sos_certs_valid = all(
        blk[kind]["lower_cert"]["min_gram_eig"] >= 0.0
        and blk[kind]["upper_cert"]["min_gram_eig"] >= 0.0
        and blk[kind]["lower_cert"]["sos_coeff_rel_err"] < 1e-5
        and blk[kind]["upper_cert"]["sos_coeff_rel_err"] < 1e-5
        and blk[kind]["lower_cert"]["origin_margin_dec"] > 0.0
        and blk[kind]["upper_cert"]["origin_margin_dec"] > 0.0
        and blk[kind]["lower_cert"]["tail_leading_sign_ok"]
        and blk[kind]["upper_cert"]["tail_leading_sign_ok"]
        and blk[kind]["lower_cert"]["global_certified_margin"] > 0.0
        and blk[kind]["upper_cert"]["global_certified_margin"] > 0.0
        for group in (sec2["continuous_sos_n1"], sec2["continuous_sos_planar"])
        for blk in group.values()
        for kind in ("C", "neg_GR", "W")
    )
    s2_spec_ok = all(
        v["min_eig"] >= -1e-12 and v["max_eig"] <= 1.0 + 1e-12
        for v in sec1["s2_operator_spectrum_N1_to_N3"].values()
    )
    car_gf_kostant_ok = all(
        v["kostant_min_err"] < 1e-12
        and v["kostant_max_err"] < 1e-12
        and v["H_trans_vs_GF_sq_err"] < 1e-12
        for v in car_cs_specs.values()
    )

    independent_verifications = {
        "n1_ward_single_trace_collapse_identities": (
            sec1["n1_M4_formula_err"] < 1e-6
            and ward["P20_comm_H_Q_fro_norm"] < 1e-8
            and ward["P20_anticomm_Q_Qdag_minus_H_fro_norm"] < 1e-8
            and abs(ward["Tr_rho_comm_Q_F"]) < 1e-10
            and abs(ward["Tr_rho_comm_Q_yF"]) < 1e-10
            and ward["ward_anticomm_err"] < 1e-10
            and abs(ward["Tr_rho_anticomm_Q_F"]) > 0.25
        ),
        "n1_n2_car_fermion_split_full_4mode_u2_and_car_cs_theorem": (
            alg1["C_kin_const_plus_err"] < 1e-14
            and alg1["C_kin_const_minus_err"] < 1e-14
            and alg1["C_ferm_plus_err"] < 1e-15
            and alg1["C_ferm_minus_err"] < 1e-15
            and alg2["C_kin_const_plus_err"] < 1e-14
            and alg2["C_kin_const_minus_err"] < 1e-14
            and alg2["abs_w30_minus_w21"] > 0.01
            and alg2["C_ferm_plus_err"] < 1e-15
            and alg2["C_ferm_minus_err"] < 1e-15
            and alg2["max_4x4_2x2_cross_gram"] < 1e-14
            and fock2["harmonic_C_kin_plus"]["err"] < 1e-14
            and fock2["harmonic_C_kin_minus"]["err"] < 1e-14
            and fock2["harmonic_analytic_rel_err"] < 1e-3
            and fock2["double_well_delta_gauge_ed_1pair"] < -1e-3
            and fock2["double_well_C_kin_plus"]["err"] < 1e-14
            and fock2["double_well_C_kin_minus"]["err"] < 1e-14
            and f4_weak["C_kin_plus"]["err"] < 1e-14
            and f4_weak["C_kin_minus"]["err"] < 1e-14
            and f4_weak["delta_gauge_ed_full_4mode"] < 0.0
            and f4_weak["analytic_3pair_rel_err"] < 0.10
            and f4_weak["satisfies_car_cs_bound"]
            and f4_strong["C_kin_plus"]["err"] < 1e-14
            and f4_strong["C_kin_minus"]["err"] < 1e-14
            and f4_strong["satisfies_car_cs_bound"]
            and s2_spec_ok
            and car_gf_kostant_ok
        ),
        "n4_3particle_car_gf_sparse_spectrum_and_kostant_casimir": (
            n4_car_spec["total_matrix_dim"] == 2240
            and n4_car_spec["symmetry_fro_err"] < 1e-14
            and n4_car_spec["kostant_min_err"] < 1e-12
            and n4_car_spec["kostant_max_err"] < 1e-12
            and n4_car_spec["kostant_casimir_formula_lam_i_plus_N_minus_i_max_err"] < 1e-14
        ),
        "level2_planar_qics_gr5_consistent_across_delta_regimes": (
            sec2["planar_qics_info"]["min"]["sol_status"] == "optimal"
            and sec2["planar_qics_info"]["max"]["sol_status"] == "optimal"
            and sec2["planar_level2_gr5"]["H"][0] <= sec2["planar_level2_qics_H"][0] + 1e-4
            and sec2["planar_level2_qics_H"][1] <= sec2["planar_level2_gr5"]["H"][1] + 1e-4
            and sec2["planar_level2_gr5"]["w1"][1] <= 0.0
            and car_cs_l2["qics_info"]["min"]["sol_status"] == "optimal"
            and car_cs_l2["qics_info"]["max"]["sol_status"] == "optimal"
            and car_cs_l2["gr5"]["H"][0] <= car_cs_l2["qics_H"][0] + 1e-4
            and car_cs_l2["qics_H"][1] <= car_cs_l2["gr5"]["H"][1] + 1e-4
            and car_cs_l2["qics_H"][1] < sec2["planar_level2_qics_H"][1] - 0.05
            and car_cs_l2["gr5"]["w1"][1] < -0.04
            and cond_np["qics_info"]["min"]["sol_status"] == "optimal"
            and cond_np["qics_info"]["max"]["sol_status"] == "optimal"
            and cond_np["gr5"]["H"][0] <= cond_np["qics_H"][0] + 1e-4
            and cond_np["qics_H"][1] <= cond_np["gr5"]["H"][1] + 1e-4
            and cond_np["qics_H"][1] < car_cs_l2["qics_H"][1] - 0.03
        ),
        "level2_n1_all_7_observables_contain_ed_and_qics_optimal": (
            all_7_contained
            and sec2["n1_qics_info"]["min"]["sol_status"] == "optimal"
            and sec2["n1_qics_info"]["max"]["sol_status"] == "optimal"
            and sec2["n1_level2_qics_H"][0] <= sec1["n1_ed_observables"]["H"] <= sec2["n1_level2_qics_H"][1]
        ),
        "continuous_sos_15_of_15_ed_bracketing_and_global_certs": (
            sec2["n1_realtime_ed_bracket_count"] == 15
            and all_sos_certs_valid
        ),
    }

    regression_checks = {
        "n1_ed_and_planar_level2_numeric_references": (
            abs(sec1["n1_ed_observables"]["H"] - 0.557926) < 1e-4
            and abs(sec1["n1_ed_observables"]["y2"] - 0.689204) < 1e-4
            and sec2["planar_level1_unconditional_y2_box"][0] > 0.5
            and sec2["planar_level1_unconditional_y2_box"][1] < 1.5
            and abs(sec2["planar_level2_qics_H"][0] - 0.470394) < 5e-4
            and abs(sec2["planar_level2_qics_H"][1] - 0.892494) < 5e-4
            and abs(cond_np["qics_H"][0] - 0.470394) < 5e-4
            and abs(cond_np["qics_H"][1] - 0.754002) < 5e-4
            and cond_np["gr5"]["w1"][1] < -0.07
        ),
    }

    verdict = {
        "independent_verifications": independent_verifications,
        "regression_checks": regression_checks,
    }

    return {
        "n1_n2_algebra_and_ward": sec1,
        "level2_closure_and_sos": sec2,
        "verdict": verdict,
    }


if __name__ == "__main__":
    res = run()
    for cat in ("independent_verifications", "regression_checks"):
        print(f"[{cat}]")
        for k, v in res["verdict"][cat].items():
            print(f"  {k}: {v}")
            assert v is True, f"Tier 2 {cat} check FAILED: {k}"
    print("Tier 2 PASSED.")
