#!/usr/bin/env python3
"""
Tier 3 Numerical & Algebraic Verification Module (`tier3_bfss_bmn.py`)
Supports Theorems 2 & 4: Massless 16-Fermion BFSS & Mass-Deformed / Full 16F BMN.

Sections:
1. Explicit 16x16 Spin(9) real symmetric gamma matrices:
   - Clifford algebra {gamma^I, gamma^J} = 2 delta^{IJ} I_16, Tr(gamma^I) = 0
     (implying non-gauged H_BFSS = (1/16) sum Q_alpha^2 >= 0 even without gauge projection)
   - Component-wise antiunitary time-reversal T_BFSS & T_BMN invariance vs negative control
     (naive transpose fails on H_Yuk by sign flip)
   - Exact Yukawa Gram operator identity -(1/(16N)) sum_beta Tr([X_I, Psi_beta]^2)
     = (1/N) Tr(X_I^2) - ((1/N) Tr X_I)^2 and exact fermion KMS operator identity
     C_{Psi,Psi} = -(1/8) y_F (N=2,3 single-matrix Yukawa Gram; N=2 two-spinor C_{Psi,Psi}).
2. Massless 16F BFSS Level-1 exact closed-form theorem (T = 0.5, 1.0, 1.5, 2.0):
   - omega_*^3 tanh(beta omega_* / 2) = 8, x_2 >= omega_*^2 / 16, inf p_2 = T
     (with explicit harmonic-oscillator flat-direction sequence p_2(x_2) -> T)
   - R_p(mu) >= (omega_*^2/16)/(omega_*^2 + mu^2)^p, G_E(beta/2) >= (omega_*^2/16)/cosh(beta omega_*/2)
   - QICS OpPerspecEpi 4x4 direct resolvent closure matching closed form to ~1e-9..1e-10
   - Global convexity lemma 3 cosh^2(x) - 2 x^2 >= 3 + x^2 > 0 & 270-combination dual tangent audit.
3. Massless 16F BFSS Level-2 Yukawa Gram closure verifying T/8 < p_2/8 <= c_X <= p_2/4
   and flat-direction ray max x_2 = +infinity.
4. Quadratic mass-deformed 16F BFSS with H_BFSS >= 0 (mu = 6, 4, 3, 2, T = 1):
   - Division-free MatKMS(GR5) vs QICS OpPerspecEpi (both 100% optimal)
   - mu^{-4} upper-bound scaling verification
   - `np.sinc` continuous SOS real-time SK comb at t = 0.05, 0.10, 0.20.
5. Full 16F BMN with Myers term (mu = 6, T = 1):
   - Verify fuzzy-sphere ray giving max x_2 = max y_2 = +infinity, inf y_2 = 0
     while min x_2 > 0 strictly under H_BMN >= 0
   - Myers-free bosonic quadratic-mass control (`bosonic_quadratic_mass_myers_free_control`)
     with finite two-sided bounds vs genuine `pure_bosonic_bmn_with_myers` control exhibiting
     the exact same fuzzy-sphere runaway ray even without fermions.
"""

from fractions import Fraction
import math
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
import cvxpy as cp
import sympy as sp_sym

import kms_common as kc


# ---------------------------------------------------------------------------
# 1. Explicit 16x16 Spin(9) Gamma Matrices, Time-Reversal & Yukawa Gram Identity
# ---------------------------------------------------------------------------

def _build_spin9_gammas():
    """Construct 9 explicit real symmetric 16x16 Spin(9) gamma matrices via octonion L_1..L_7."""
    # Fano plane oriented associative triples for octonion imaginary units e_1..e_7
    triples = [
        (1, 2, 3), (1, 4, 5), (1, 7, 6),
        (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5),
    ]
    # Structure constants f_{abc} for e_a * e_b = -delta_{ab} e_0 + sum_c f_{abc} e_c
    L_mats = []
    for a in range(1, 8):
        M = np.zeros((8, 8), dtype=np.float64)
        # e_a * e_0 = e_a, e_a * e_a = -e_0
        M[a, 0] = 1.0
        M[0, a] = -1.0
        for t0, t1, t2 in triples:
            cyc = [(t0, t1, t2), (t1, t2, t0), (t2, t0, t1)]
            for x_i, y_i, z_i in cyc:
                if x_i == a:
                    M[z_i, y_i] = 1.0
                    M[y_i, z_i] = -1.0
        L_mats.append(M)

    eps = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    I8 = np.eye(8, dtype=np.float64)

    gammas = [np.kron(eps, L) for L in L_mats]  # gamma^1..gamma^7 (real symmetric!)
    gammas.append(np.kron(s1, I8))              # gamma^8
    gammas.append(np.kron(s3, I8))              # gamma^9
    return gammas


def _build_majorana_matrix_fermion(N):
    """Build one exact N x N Hermitian Majorana matrix fermion Psi with
    {Psi_{ab}, Psi_{cd}} = (1/N) delta_{ad} delta_{bc} using N^2 real Majorana modes.
    """
    n_real = N * N
    n_complex = (n_real + 1) // 2
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    # Build 2*n_complex Hermitian Clifford generators chi_k with {chi_j, chi_k} = 2 delta_{jk} I
    chis = []
    for k in range(n_complex):
        for pauli in (sx, sy):
            op = np.array([[1.0 + 0.0j]])
            for j in range(n_complex):
                op = np.kron(op, sz if j < k else (pauli if j == k else I2))
            chis.append(op)
    dim = 2 ** n_complex
    # Assemble Hermitian N x N matrix Psi using real-symmetric & skew-Hermitian basis:
    # Diagonal: Psi_{aa} = chi_idx / sqrt(2 N) -> {Psi_{aa}, Psi_{aa}} = (1/N)
    # Off-diag (a < b): Psi_{ab} = (chi_re + i chi_im) / (2 sqrt(N)), Psi_{ba} = Psi_{ab}^dag
    # Check: {Psi_{ab}, Psi_{ba}} = (2 + 2)/(4 N) = 1/N, {Psi_{ab}, Psi_{ab}} = (2 - 2)/(4N) = 0!
    Psi = [[np.zeros((dim, dim), dtype=np.complex128) for _ in range(N)] for _ in range(N)]
    idx = 0
    for a in range(N):
        Psi[a][a] = chis[idx] / math.sqrt(2.0 * N)
        idx += 1
    for a in range(N):
        for b in range(a + 1, N):
            re_m = chis[idx]
            im_m = chis[idx + 1]
            idx += 2
            Psi[a][b] = (re_m + 1j * im_m) / (2.0 * math.sqrt(float(N)))
            Psi[b][a] = (re_m - 1j * im_m) / (2.0 * math.sqrt(float(N)))
    return Psi, dim


def run_spin9_and_yukawa_gram():
    gammas = _build_spin9_gammas()
    I16 = np.eye(16, dtype=np.float64)

    max_cliff_err = 0.0
    max_sym_err = 0.0
    max_trace_abs = 0.0
    for I in range(9):
        max_sym_err = max(max_sym_err, float(np.max(np.abs(gammas[I] - gammas[I].T))))
        max_trace_abs = max(max_trace_abs, float(abs(np.trace(gammas[I]))))
        for J in range(9):
            ac = gammas[I] @ gammas[J] + gammas[J] @ gammas[I]
            tgt = (2.0 if I == J else 0.0) * I16
            max_cliff_err = max(max_cliff_err, float(np.max(np.abs(ac - tgt))))

    g123 = gammas[0] @ gammas[1] @ gammas[2]
    g123_antisym_err = float(np.max(np.abs(g123 + g123.T)))
    g123_sq_err = float(np.max(np.abs(g123 @ g123 + I16)))
    g123_trace_abs = float(abs(np.trace(g123)))

    # Time-reversal transformation on H_Yuk = sum_I gamma^I Tr(Psi [X_I, Psi]):
    # Under T: X_I -> eta_I X_I^T, Psi -> M Psi^T, transpose of fermion bilinear gives an extra minus sign,
    # so invariance of H_Yuk requires (-eta_I) * M^T gamma^I M == +gamma^I for all I = 1..9!
    # 1) T_BFSS: M = I_16, eta_I = -1 for all I = 1..9
    M_bfss = I16
    eta_bfss = [-1] * 9
    bfss_yuk_err = float(
        max(np.max(np.abs((-eta_bfss[I]) * (M_bfss.T @ gammas[I] @ M_bfss) - gammas[I])) for I in range(9))
    )
    # 2) Negative control: naive transpose M = I_16, eta_I = +1 for all I = 1..9
    eta_naive = [1] * 9
    naive_yuk_err = float(
        max(np.max(np.abs((-eta_naive[I]) * (M_bfss.T @ gammas[I] @ M_bfss) - gammas[I])) for I in range(9))
    )
    # 3) T_BMN: M = gamma^4 (index 3), eta_4 = -1, eta_{I != 4} = +1
    M_bmn = gammas[3]
    eta_bmn = [1, 1, 1, -1, 1, 1, 1, 1, 1]
    bmn_yuk_err = float(
        max(np.max(np.abs((-eta_bmn[I]) * (M_bmn.T @ gammas[I] @ M_bmn) - gammas[I])) for I in range(9))
    )
    bmn_myers_sign = eta_bmn[0] * eta_bmn[1] * eta_bmn[2]
    # BMN fermion mass term (-i N mu / 8) Tr(Psi^T gamma^{123} Psi):
    # antiunitary i -> -i plus transpose sign (+1 since gamma^{123} is antisymmetric) requires -M^T g123 M == g123
    bmn_fmass_err = float(np.max(np.abs(-(M_bmn.T @ g123 @ M_bmn) - g123)))

    # Verify exact Yukawa Gram operator identity on exact N = 2 and N = 3 Majorana matrix fermions:
    # -(1/N) Tr([X, Psi]^2) == ((1/N) Tr(X^2) - ((1/N) Tr X)^2) * I_Hilb
    yukawa_gram_checks = {}
    for N, X_mat in [
        (2, np.array([[1.3, 0.4 - 0.7j], [0.4 + 0.7j, -0.5]], dtype=np.complex128)),
        (2, np.array([[0.8, 0.5j], [-0.5j, -0.8]], dtype=np.complex128)),
        (3, np.array([[1.1, 0.3, -0.2j], [0.3, -0.4, 0.6], [0.2j, 0.6, 0.2]], dtype=np.complex128)),
    ]:
        Psi, dim = _build_majorana_matrix_fermion(N)
        Ih = np.eye(dim, dtype=np.complex128)
        # Verify CAR
        car_err = 0.0
        for a in range(N):
            for b in range(N):
                for c in range(N):
                    for d in range(N):
                        ac = Psi[a][b] @ Psi[c][d] + Psi[c][d] @ Psi[a][b]
                        tgt = (1.0 / N) * (1.0 if (a == d and b == c) else 0.0) * Ih
                        car_err = max(car_err, float(np.max(np.abs(ac - tgt))))
        # Compute commutator C_{ab} = [X, Psi]_{ab} = sum_c (X_{ac} Psi_{cb} - Psi_{ac} X_{cb})
        Comm = [
            [sum(X_mat[a, c] * Psi[c][b] - Psi[a][c] * X_mat[c, b] for c in range(N)) for b in range(N)]
            for a in range(N)
        ]
        lhs = -(1.0 / N) * sum(Comm[a][b] @ Comm[b][a] for a in range(N) for b in range(N))
        rhs_scalar = float(np.real(np.trace(X_mat @ X_mat) / N - (np.trace(X_mat) / N) ** 2))
        id_err = float(np.max(np.abs(lhs - rhs_scalar * Ih)))
        label = f"N={N}_tr={float(np.real(np.trace(X_mat))):.1f}"
        yukawa_gram_checks[label] = {
            "car_err": car_err,
            "rhs_variance": rhs_scalar,
            "operator_identity_err": id_err,
        }

    # Verify exact cancellation of I != J cross-terms in multi-matrix Yukawa Gram on 2-spinor N=2 Majorana fermions
    # with explicitly non-commuting traceless Hermitian matrices [X1, X2] != 0:
    N_nc = 2
    n_qubits_nc = 4  # 2 spinors * 4 real modes = 8 real Majoranas -> 4 qubits (dim = 16)
    sz_c = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sx_c = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy_c = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    I2_c = np.eye(2, dtype=np.complex128)
    chis_nc = []
    for k_q in range(n_qubits_nc):
        for pauli_m in (sx_c, sy_c):
            op_q = np.array([[1.0 + 0.0j]])
            for j_q in range(n_qubits_nc):
                op_q = np.kron(op_q, sz_c if j_q < k_q else (pauli_m if j_q == k_q else I2_c))
            chis_nc.append(op_q)
    dim_nc = 2 ** n_qubits_nc
    Ih_nc = np.eye(dim_nc, dtype=np.complex128)
    Psis_nc = []
    idx_nc = 0
    for _ in range(2):
        P_s = [[np.zeros((dim_nc, dim_nc), dtype=np.complex128) for _ in range(N_nc)] for _ in range(N_nc)]
        for a in range(N_nc):
            P_s[a][a] = chis_nc[idx_nc] / math.sqrt(2.0 * N_nc)
            idx_nc += 1
        for a in range(N_nc):
            for b in range(a + 1, N_nc):
                P_s[a][b] = (chis_nc[idx_nc] + 1j * chis_nc[idx_nc + 1]) / (2.0 * math.sqrt(float(N_nc)))
                P_s[b][a] = (chis_nc[idx_nc] - 1j * chis_nc[idx_nc + 1]) / (2.0 * math.sqrt(float(N_nc)))
                idx_nc += 2
        Psis_nc.append(P_s)
    gammas2 = [np.array([[0.0, 1.0], [1.0, 0.0]]), np.array([[1.0, 0.0], [0.0, -1.0]])]
    X1_nc = np.array([[0.7, 0.3], [0.3, -0.7]], dtype=np.complex128)
    X2_nc = np.array([[0.2, 0.5j], [-0.5j, -0.2]], dtype=np.complex128)
    Xs_nc = [X1_nc, X2_nc]
    comm_x1x2_norm = float(np.linalg.norm(X1_nc @ X2_nc - X2_nc @ X1_nc))
    O2_nc = []
    for alpha in range(2):
        M_o2 = [[np.zeros((dim_nc, dim_nc), dtype=np.complex128) for _ in range(N_nc)] for _ in range(N_nc)]
        for I_k in range(2):
            for beta_k in range(2):
                gv = gammas2[I_k][alpha, beta_k]
                if gv != 0.0:
                    for a in range(N_nc):
                        for b in range(N_nc):
                            c_ab = sum(Xs_nc[I_k][a, c] * Psis_nc[beta_k][c][b] - Psis_nc[beta_k][a][c] * Xs_nc[I_k][c, b] for c in range(N_nc))
                            M_o2[a][b] += gv * c_ab
        O2_nc.append(M_o2)
    gram22_nc = (1.0 / (2.0 * N_nc)) * sum(
        O2_nc[a_s][b_i][a_i].conj().T @ O2_nc[a_s][b_i][a_i]
        for a_s in range(2)
        for a_i in range(N_nc)
        for b_i in range(N_nc)
    )
    rhs_nc = float(np.real(np.trace(X1_nc @ X1_nc) + np.trace(X2_nc @ X2_nc)) / N_nc)
    yukawa_cross_cancel_err = float(np.max(np.abs(gram22_nc - rhs_nc * Ih_nc)))

    # Verify exact fermion KMS operator identity:
    #   H_Yuk = (N/2) sum_{I,a,b} gamma^I_{ab} Tr(Psi_a [X_I, Psi_b])
    #   => sum_{alpha=1}^{N_F} Tr(Psi_alpha [H_Yuk, Psi_alpha]) == -(2/N) H_Yuk
    # Dividing by N_F * N gives C_{Psi,Psi} = -(2 / N_F) y_F = -(1/8) y_F for N_F = 16!
    H_yuk_nc = np.zeros((dim_nc, dim_nc), dtype=np.complex128)
    for alpha in range(2):
        for a_i in range(N_nc):
            for b_i in range(N_nc):
                H_yuk_nc += (0.5 * float(N_nc)) * (Psis_nc[alpha][a_i][b_i] @ O2_nc[alpha][b_i][a_i])
    lhs_ckms_nc = np.zeros((dim_nc, dim_nc), dtype=np.complex128)
    for alpha in range(2):
        for a_i in range(N_nc):
            for b_i in range(N_nc):
                p_ba = Psis_nc[alpha][b_i][a_i]
                lhs_ckms_nc += Psis_nc[alpha][a_i][b_i] @ (H_yuk_nc @ p_ba - p_ba @ H_yuk_nc)
    rhs_ckms_nc = -(2.0 / float(N_nc)) * H_yuk_nc
    fermion_kms_c_psipsi_op_err = float(np.max(np.abs(lhs_ckms_nc - rhs_ckms_nc)))
    fermion_kms_16f_coeff = -2.0 / 16.0

    return {
        "max_clifford_err": max_cliff_err,
        "max_symmetry_err": max_sym_err,
        "max_trace_abs_nongauged_H_ge_0": max_trace_abs,
        "g123_antisym_err": g123_antisym_err,
        "g123_sq_err": g123_sq_err,
        "g123_trace_abs": g123_trace_abs,
        "T_BFSS_yukawa_err": bfss_yuk_err,
        "naive_transpose_yukawa_err": naive_yuk_err,
        "T_BMN_yukawa_err": bmn_yuk_err,
        "T_BMN_myers_sign": int(bmn_myers_sign),
        "T_BMN_fmass_err": bmn_fmass_err,
        "yukawa_gram_operator_checks": yukawa_gram_checks,
        "yukawa_gram_noncommuting_x1x2_norm": comm_x1x2_norm,
        "yukawa_gram_noncommuting_cross_cancel_err": yukawa_cross_cancel_err,
        "fermion_kms_c_psipsi_operator_err": fermion_kms_c_psipsi_op_err,
        "fermion_kms_16f_coeff_minus_one_eighth": fermion_kms_16f_coeff,
    }


# ---------------------------------------------------------------------------
# 2. Massless 16F BFSS Level-1 Closed Form, 4x4 Direct Resolvent & 270 Dual Tangents
# ---------------------------------------------------------------------------

def _bfss_omega_star(beta):
    return float(brentq(lambda w: (w ** 3) * math.tanh(0.5 * beta * w) - 8.0, 1e-4, 50.0, xtol=1e-14))


def _solve_bfss_level1_4x4_qics(beta, mu_res=2.0):
    """Exact QICS OpPerspecEpi 4x4 direct resolvent closure on {X_1, Y_1, P_1_tilde, Z_1_tilde}
    for massless 16F BFSS (C_{XX} = 1/2, C_{PP} = 8 x_2).

    Variables (6): 0:x2, 1:p2, 2:R1, 3:R2, 4:Q1, 5:Q2.
    """
    mu = float(mu_res)
    mu2 = mu * mu
    qb = kc.QicsProblemBuilder(6)
    A0 = np.zeros((4, 4))
    B0 = np.zeros((4, 4))
    C0 = np.zeros((4, 4))
    Ad, Bd, Cd = {}, {}, {}

    scale_d = [1.0, mu2, 1.0, mu]

    def _add(M0, Md, i, j, terms):
        sc = scale_d[i] * scale_d[j]
        for vi, c in terms:
            cs = c * sc
            if vi is None:
                M0[i, j] += cs
                if i != j:
                    M0[j, i] += cs
            else:
                if vi not in Md:
                    Md[vi] = np.zeros((4, 4))
                Md[vi][i, j] += cs
                if i != j:
                    Md[vi][j, i] += cs

    def _R(p):
        return [(0, 1.0)] if p == 0 else [(1 + p, 1.0)]

    def _Q(p):
        return [(None, 0.5)] if p == 0 else [(3 + p, 1.0)]

    def _w2R(p):
        if p == 0:
            return [(1, 1.0)]
        return _R(p - 1) + [(vi, -mu2 * c) for vi, c in _R(p)]

    def _w2Q(p):
        if p == 0:
            return [(0, 8.0)]
        return _Q(p - 1) + [(vi, -mu2 * c) for vi, c in _Q(p)]

    for a in range(2):
        for b in range(a, 2):
            _add(A0, Ad, a, b, _R(a + b))
            _add(B0, Bd, a, b, _R(a + b))
            _add(C0, Cd, a, b, _Q(a + b))
            _add(A0, Ad, 2 + a, 2 + b, _w2R(a + b))
            _add(B0, Bd, 2 + a, 2 + b, _w2R(a + b))
            _add(C0, Cd, 2 + a, 2 + b, _w2Q(a + b))
    for a in range(2):
        for b in range(2):
            _add(A0, Ad, a, 2 + b, [(vi, -c) for vi, c in _Q(a + b)])
            _add(B0, Bd, a, 2 + b, _Q(a + b))
            _add(C0, Cd, a, 2 + b, [(vi, -c) for vi, c in _w2R(a + b)])

    qb.add_matkms(beta, A0, Ad, B0, Bd, C0, Cd)
    min_x2, _, info_x2 = qb.solve({0: 1.0}, sense="min", tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
    min_R1, _, info_R1 = qb.solve({2: 1.0}, sense="min", tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
    min_R2, _, info_R2 = qb.solve({3: 1.0}, sense="min", tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
    return {
        "min_x2": min_x2,
        "min_R1": min_R1,
        "min_R2": min_R2,
        "statuses": [info_x2["sol_status"], info_R1["sol_status"], info_R2["sol_status"]],
    }


def _solve_bfss_level1_ge_qics(beta):
    """Exact half-beta 4-cone QICS OpPerspecEpi SDP for Euclidean midpoint correlator G_E(beta/2)
    in massless 16F BFSS (C_{XX} = 1/2, C_{PP} = 8 x_2).

    Uses the exact GNS modular half-step operator B_mid = V^dag Delta^{1/2} V = diag(G_E(beta/2), G_{E,PP}(beta/2))
    coupled to A = V^dag V and B = V^dag Delta V via exact joint operator convexity of P_{-log}:
      (beta/2) C     >> P_{-log}(A, B_mid),
      (beta/2) C_B   >> P_{-log}(B, B_mid),
      (beta/2) C_mid >> P_{-log}(B_mid, B),
     -(beta/2) C_mid >> P_{-log}(B_mid, A),
       beta    C     >> P_{-log}(A, B).
    Variables (4): 0:x2, 1:p2, 2:G_E(beta/2), 3:G_{E,PP}(beta/2).
    """
    b = float(beta)
    qb = kc.QicsProblemBuilder(4)
    A0 = np.array([[0.0, -0.5], [-0.5, 0.0]])
    B0 = np.array([[0.0, 0.5], [0.5, 0.0]])
    Z0 = np.zeros((2, 2))
    Ad = {0: np.diag([1.0, 0.0]), 1: np.diag([0.0, 1.0])}
    Bm_d = {2: np.diag([1.0, 0.0]), 3: np.diag([0.0, 1.0])}
    C0 = np.diag([0.5, 0.0])
    Cd = {0: np.diag([0.0, 8.0]), 1: np.array([[0.0, -1.0], [-1.0, 0.0]])}
    CB_d = {0: np.diag([0.0, 8.0]), 1: np.array([[0.0, 1.0], [1.0, 0.0]])}
    Cmid_d = {3: np.array([[0.0, -1.0], [-1.0, 0.0]])}
    Cmid_neg_d = {3: np.array([[0.0, 1.0], [1.0, 0.0]])}
    qb.add_matkms(0.5 * b, A0, Ad, Z0, Bm_d, C0, Cd)
    qb.add_matkms(0.5 * b, B0, Ad, Z0, Bm_d, C0, CB_d)
    qb.add_matkms(0.5 * b, Z0, Bm_d, B0, Ad, Z0, Cmid_d)
    qb.add_matkms(0.5 * b, Z0, Bm_d, A0, Ad, Z0, Cmid_neg_d)
    qb.add_matkms(b, A0, Ad, B0, Ad, C0, Cd)
    ge_min, x_opt, info = qb.solve({2: 1.0}, sense="min", tol_gap=1e-9, tol_feas=1e-9, max_iter=200)
    return {
        "qics_GE_min": float(ge_min),
        "qics_x2_at_opt": float(x_opt[0]),
        "qics_p2_at_opt": float(x_opt[1]),
        "status": str(info["sol_status"]),
    }


def _two_atom_sum_rule_realization(beta, a_grid=(0.2, 0.1, 0.05, 0.02, 0.01)):
    """Explicit 2-atom positive spectral measure rho = w_a delta_a + w_b delta_b (a -> 0+, b = a^{-4})
    satisfying BOTH massless BFSS Level-1 sum rules C_{XX} = 1/2 and C_{PP} = 8 x_2 identically
    while p_2 -> T and x_2 -> +infinity with UV C_{XX}-weight w_b phi(b) = O(a^6).
    """
    b_val = float(beta)
    T_val = 1.0 / b_val
    rows = []
    for a in a_grid:
        a_f = float(a)
        b_f = a_f ** (-4)
        phi_a = a_f * math.tanh(0.5 * b_val * a_f)
        psi_a = (a_f ** 3) * math.tanh(0.5 * b_val * a_f) - 8.0
        # For large b_f * beta / 2 > 30, tanh(x) == 1.0 in IEEE-754 float64
        th_b = math.tanh(min(0.5 * b_val * b_f, 100.0))
        phi_b = b_f * th_b
        psi_b = (b_f ** 3) * th_b - 8.0
        det = phi_a * psi_b - phi_b * psi_a
        w_a = (0.5 * psi_b) / det
        w_b = (-0.5 * psi_a) / det
        x2 = w_a + w_b
        p2 = w_a * (a_f ** 2) + w_b * (b_f ** 2)
        cxx = w_a * phi_a + w_b * phi_b
        cpp = w_a * (a_f ** 3) * math.tanh(0.5 * b_val * a_f) + w_b * (b_f ** 3) * th_b
        uv_cxx_weight = w_b * phi_b
        rows.append({
            "a": a_f,
            "b_equals_a_minus4": b_f,
            "w_a": float(w_a),
            "w_b": float(w_b),
            "uv_cxx_weight_O_a6": float(uv_cxx_weight),
            "uv_cxx_weight_over_a6": float(uv_cxx_weight / (a_f ** 6)),
            "x2": float(x2),
            "p2": float(p2),
            "p2_minus_T": float(p2 - T_val),
            "C_XX_err": float(abs(cxx - 0.5)),
            "C_PP_minus_8x2_rel_err": float(abs(cpp - 8.0 * x2) / (8.0 * x2)),
        })
    return rows


def run_massless_bfss_level1():
    mu_res = 2.0
    temp_results = {}
    for T in (0.5, 1.0, 1.5, 2.0):
        beta = 1.0 / T
        w_star = _bfss_omega_star(beta)
        x2_cf = (w_star ** 2) / 16.0
        R2_cf = 9.0 * x2_cf
        R1_cf = x2_cf / (w_star ** 2 + mu_res ** 2)
        R2_res_cf = x2_cf / ((w_star ** 2 + mu_res ** 2) ** 2)
        GE_cf = x2_cf / math.cosh(0.5 * beta * w_star)

        # Level-1 2x2 MatKMS(GR5)
        x2_v = cp.Variable(nonneg=True)
        p2_v = cp.Variable(nonneg=True)
        A2 = cp.bmat([[x2_v, -0.5], [-0.5, p2_v]])
        B2 = cp.bmat([[x2_v, 0.5], [0.5, p2_v]])
        C2 = cp.bmat([[0.5, -p2_v], [-p2_v, 8.0 * x2_v]])
        cons2 = kc.add_matkms_gr_constraints(A2, B2, C2, beta, m=5)
        gr5_x2 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(x2_v), cons2), tol=1e-9, max_iter=500)

        # QICS 4x4 direct resolvent closure
        qics_4x4 = _solve_bfss_level1_4x4_qics(beta, mu_res=mu_res)

        # Explicit harmonic-oscillator flat-direction sequence p_2(x_2) -> T as omega -> 0
        flat_seq = []
        for w_mode in (0.1, 0.01, 0.001, 0.0001):
            x2_m = 1.0 / (2.0 * w_mode * math.tanh(0.5 * beta * w_mode))
            p2_m = 0.5 * w_mode / math.tanh(0.5 * beta * w_mode)
            # Exact 2x2 KMS slack on {X_1, P_1} with C_PP = 8 x2_m >= 0.5 w_mode^2:
            c_pp_excess = 8.0 * x2_m - 0.5 * (w_mode ** 2)
            flat_seq.append({
                "omega": w_mode,
                "x2": x2_m,
                "p2": p2_m,
                "p2_minus_T": p2_m - T,
                "C_pp_excess_over_harmonic": c_pp_excess,
            })

        temp_results[f"T={T:.1f}"] = {
            "T": T,
            "beta": beta,
            "omega_star": w_star,
            "closed_form_x2_min": x2_cf,
            "closed_form_R2_min": R2_cf,
            "closed_form_R1_mu2_min": R1_cf,
            "closed_form_R2_mu2_min": R2_res_cf,
            "closed_form_GE_halfbeta_min": GE_cf,
            "gr5_2x2_x2_min": gr5_x2,
            "qics_4x4_direct_resolvent": qics_4x4,
            "qics_vs_cf_err_x2": abs(qics_4x4["min_x2"] - x2_cf),
            "qics_vs_cf_err_R1": abs(qics_4x4["min_R1"] - R1_cf),
            "qics_vs_cf_err_R2": abs(qics_4x4["min_R2"] - R2_res_cf),
            "flat_direction_p2_to_T_sequence": flat_seq,
        }

    # Exact analytic Euclidean midpoint bound G_E(beta/2) >= (omega_*^2 / 16) sech(beta omega_* / 2)
    # across all 9 temperatures cross-checked against direct half-beta QICS OpPerspecEpi SDP!
    T_grid = (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0)
    ge_midpoint_9temps = {}
    for T_g in T_grid:
        beta_g = 1.0 / T_g
        ws_g = _bfss_omega_star(beta_g)
        ge_cf_g = ((ws_g ** 2) / 16.0) / math.cosh(0.5 * beta_g * ws_g)
        ge_qics_g = _solve_bfss_level1_ge_qics(beta_g)
        ge_midpoint_9temps[f"T={T_g:.2f}"] = {
            "T": T_g,
            "beta": beta_g,
            "omega_star": ws_g,
            "analytic_GE_halfbeta_min": ge_cf_g,
            "qics_halfbeta_GE_min": ge_qics_g["qics_GE_min"],
            "qics_vs_analytic_err": abs(ge_qics_g["qics_GE_min"] - ge_cf_g),
            "qics_status": ge_qics_g["status"],
        }

    # Explicit 2-atom sum-rule realization (a -> 0+, b = a^{-4}, C_XX = 1/2, C_PP = 8 x_2 identically)
    two_atom_inf_p2 = {
        f"T={T_v:.1f}": _two_atom_sum_rule_realization(1.0 / T_v)
        for T_v in (0.5, 1.0, 1.5, 2.0)
    }

    # 270-combination dual tangent hyperplane verification (9 T x 30 kernels = 270)
    p_grid = (1, 2, 3, 4)
    mu_grid = (0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0)
    w_mesh = np.concatenate([
        np.linspace(0.0, 10.0, 4001),
        np.geomspace(10.001, 200.0, 2000),
    ])

    total_combos = 0
    violations = 0
    worst_margin = float("inf")
    min_rp_alpha = float("inf")
    min_rp_gamma = float("inf")

    for T in T_grid:
        beta = 1.0 / T
        ws = _bfss_omega_star(beta)
        th = np.tanh(0.5 * beta * w_mesh)
        phi = w_mesh * th
        psi = (w_mesh ** 3) * th - 8.0

        th_s = math.tanh(0.5 * beta * ws)
        sech2_s = 1.0 - th_s ** 2
        phi_s = ws * th_s
        phi_p = th_s + 0.5 * beta * ws * sech2_s
        psi_p = 3.0 * (ws ** 2) * th_s + 0.5 * beta * (ws ** 3) * sech2_s

        kernels = [
            ("x2", np.ones_like(w_mesh), 1.0, 0.0),
            (
                "GE",
                1.0 / np.cosh(np.clip(0.5 * beta * w_mesh, 0.0, 500.0)),
                1.0 / math.cosh(0.5 * beta * ws),
                -0.5 * beta * math.tanh(0.5 * beta * ws) / math.cosh(0.5 * beta * ws),
            ),
        ]
        for p_val in p_grid:
            for mu_val in mu_grid:
                k_arr = 1.0 / ((w_mesh ** 2 + mu_val ** 2) ** p_val)
                k_s = 1.0 / ((ws ** 2 + mu_val ** 2) ** p_val)
                k_p = -2.0 * p_val * ws / ((ws ** 2 + mu_val ** 2) ** (p_val + 1))
                kernels.append((f"R{p_val}_mu{mu_val}", k_arr, k_s, k_p))

        for k_name, k_arr, k_s, k_p in kernels:
            alpha = k_s / phi_s
            gamma = (alpha * phi_p - k_p) / psi_p
            if k_name.startswith("R"):
                min_rp_alpha = min(min_rp_alpha, float(alpha))
                min_rp_gamma = min(min_rp_gamma, float(gamma))
            margin = float(np.min(k_arr - alpha * phi + gamma * psi))
            worst_margin = min(worst_margin, margin)
            total_combos += 1
            if margin < -1e-11:
                violations += 1

    # Global convexity lemma underlying the 3-line analytic proof of ALL BFSS R_p(mu) dual tangents:
    #   3 cosh(x)^2 - 2 x^2 - (3 + x^2) = 3 (cosh(x) - 1 - x^2/2)(cosh(x) + 1 + x^2/2) + (3/4) x^4 >= 0
    # Hence d^2/du^2 [u^(3/2) tanh(beta sqrt(u)/2)] > 0 and d^2/du^2 [sqrt(u) tanh(beta sqrt(u)/2)] < 0!
    u_s, b_s, x_s = sp_sym.symbols("u beta x", positive=True)
    decomp_sym_ok = (
        sp_sym.simplify(
            (3 * sp_sym.cosh(x_s) ** 2 - 2 * x_s ** 2 - (3 + x_s ** 2))
            - (
                3 * (sp_sym.cosh(x_s) - 1 - x_s ** 2 / 2) * (sp_sym.cosh(x_s) + 1 + x_s ** 2 / 2)
                + sp_sym.Rational(3, 4) * x_s ** 4
            )
        )
        == 0
    )
    d2_psi_sym = sp_sym.diff(u_s ** sp_sym.Rational(3, 2) * sp_sym.tanh(b_s * sp_sym.sqrt(u_s) / 2), u_s, 2).subs(
        sp_sym.sqrt(u_s), 2 * x_s / b_s
    )
    d2_psi_tgt = (
        b_s * (sp_sym.sinh(x_s) * (3 * sp_sym.cosh(x_s) ** 2 - 2 * x_s ** 2) + 5 * x_s * sp_sym.cosh(x_s))
        / (8 * x_s * sp_sym.cosh(x_s) ** 3)
    )
    d2_psi_sym_ok = sp_sym.simplify(sp_sym.trigsimp((d2_psi_sym - d2_psi_tgt).rewrite(sp_sym.exp))) == 0

    d2_phi_sym = sp_sym.diff(sp_sym.sqrt(u_s) * sp_sym.tanh(b_s * sp_sym.sqrt(u_s) / 2), u_s, 2).subs(
        sp_sym.sqrt(u_s), 2 * x_s / b_s
    )
    d2_phi_tgt = (
        -(b_s ** 3)
        * (4 * x_s ** 2 * sp_sym.sinh(x_s) + 2 * sp_sym.cosh(x_s) * (sp_sym.sinh(x_s) * sp_sym.cosh(x_s) - x_s))
        / (64 * x_s ** 3 * sp_sym.cosh(x_s) ** 3)
    )
    d2_phi_sym_ok = sp_sym.simplify(sp_sym.trigsimp((d2_phi_sym - d2_phi_tgt).rewrite(sp_sym.exp))) == 0

    # Strict convexity of Euclidean midpoint kernel k(u) = sech(beta sqrt(u) / 2):
    #   k''(u) = (beta^4 / (64 x^3 cosh(x)^3)) * ((sinh(x) cosh(x) - x) + x sinh(x)^2) > 0 for all x > 0!
    d2_sech_sym = sp_sym.diff(sp_sym.sech(b_s * sp_sym.sqrt(u_s) / 2), u_s, 2).subs(
        sp_sym.sqrt(u_s), 2 * x_s / b_s
    )
    d2_sech_tgt = (
        (b_s ** 4)
        * ((sp_sym.sinh(x_s) * sp_sym.cosh(x_s) - x_s) + x_s * (sp_sym.sinh(x_s) ** 2))
        / (64 * (x_s ** 3) * (sp_sym.cosh(x_s) ** 3))
    )
    d2_sech_sym_ok = sp_sym.simplify(sp_sym.trigsimp((d2_sech_sym - d2_sech_tgt).rewrite(sp_sym.exp))) == 0

    x_lem = np.linspace(0.0, 5.0, 2001)
    ch_x = np.cosh(x_lem)
    lhs_lem = 3.0 * (ch_x ** 2) - 2.0 * (x_lem ** 2)
    rhs_lem = 3.0 + (x_lem ** 2)
    decomp_lem = 3.0 * (ch_x - 1.0 - 0.5 * (x_lem ** 2)) * (ch_x + 1.0 + 0.5 * (x_lem ** 2)) + 0.75 * (x_lem ** 4)
    x_pos = np.linspace(1e-3, 5.0, 2000)
    kpp_sech_beta1 = (
        (np.sinh(x_pos) * np.cosh(x_pos) - x_pos) + x_pos * (np.sinh(x_pos) ** 2)
    ) / (64.0 * (x_pos ** 3) * (np.cosh(x_pos) ** 3))
    convexity_lemma_audit = {
        "sympy_decomposition_exact": decomp_sym_ok,
        "sympy_d2_psi_convex_factorization_exact": d2_psi_sym_ok,
        "sympy_d2_phi_concave_factorization_exact": d2_phi_sym_ok,
        "sympy_d2_sech_convex_factorization_exact": d2_sech_sym_ok,
        "min_d2_sech_beta1_on_0_to_5": float(np.min(kpp_sech_beta1)),
        "d2_sech_beta1_at_0_limit": 5.0 / 192.0,
        "min_3cosh2_minus_2x2_minus_3plusx2": float(np.min(lhs_lem - rhs_lem)),
        "min_3cosh2_minus_2x2": float(np.min(lhs_lem)),
        "algebraic_decomposition_max_err": float(np.max(np.abs((lhs_lem - rhs_lem) - decomp_lem))),
        "min_Rp_dual_alpha": min_rp_alpha,
        "min_Rp_dual_gamma": min_rp_gamma,
    }

    return {
        "temperatures": temp_results,
        "euclidean_midpoint_9temps": ge_midpoint_9temps,
        "two_atom_inf_p2_realization": two_atom_inf_p2,
        "dual_tangent_audit": {
            "total_combinations": total_combos,
            "violations": violations,
            "worst_margin": worst_margin,
        },
        "global_convexity_lemma": convexity_lemma_audit,
    }


# ---------------------------------------------------------------------------
# 3. Massless 16F BFSS Level-2 Yukawa Gram Closure
# ---------------------------------------------------------------------------

def run_massless_bfss_level2_yukawa_gram():
    beta = 1.0
    T = 1.0
    # At fixed p_2 in {1.5, 2.0, 3.0}: verify c_X in [p_2/8, p_2/4] exactly
    fixed_p2_checks = {}
    for p2_val in (1.5, 2.0, 3.0):
        x2 = cp.Variable(nonneg=True)
        cX = cp.Variable(nonneg=True)
        yF = 9.0 * p2_val - 72.0 * cX
        H_bfss = 13.5 * p2_val - 54.0 * cX
        A2 = cp.bmat([[x2, -0.5], [-0.5, p2_val]])
        B2 = cp.bmat([[x2, 0.5], [0.5, p2_val]])
        C2 = cp.bmat([[0.5, -p2_val], [-p2_val, 8.0 * x2]])
        cons = [
            H_bfss >= 0.0,
            -yF >= 0.0,
            cp.bmat([[0.5, -yF / 8.0], [-yF / 8.0, 9.0 * x2]]) >> 0,
            x2 <= 100.0,
        ]
        cons.extend(kc.add_matkms_gr_constraints(A2, B2, C2, beta, m=5))
        cX_min = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(cX), cons), tol=1e-9, max_iter=500)
        cX_max = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(cX), cons), tol=1e-9, max_iter=500)
        fixed_p2_checks[f"p2={p2_val:.1f}"] = {
            "cX_min": cX_min,
            "cX_max": cX_max,
            "target_p2_over_8": p2_val / 8.0,
            "target_p2_over_4": p2_val / 4.0,
            "T_over_8": T / 8.0,
        }

    # Verify flat-direction ray max x_2 = +infinity by saturating cap M_cap in {10, 100, 1000}
    ray_caps = {}
    for M_cap in (10.0, 100.0, 1000.0):
        x2 = cp.Variable(nonneg=True)
        p2 = cp.Variable(nonneg=True)
        cX = cp.Variable(nonneg=True)
        yF = 9.0 * p2 - 72.0 * cX
        H_bfss = 13.5 * p2 - 54.0 * cX
        A2 = cp.bmat([[x2, -0.5], [-0.5, p2]])
        B2 = cp.bmat([[x2, 0.5], [0.5, p2]])
        C2 = cp.bmat([[0.5, -p2], [-p2, 8.0 * x2]])
        cons = [
            H_bfss >= 0.0,
            -yF >= 0.0,
            cp.bmat([[0.5, -yF / 8.0], [-yF / 8.0, 9.0 * x2]]) >> 0,
            x2 <= M_cap,
        ]
        cons.extend(kc.add_matkms_gr_constraints(A2, B2, C2, beta, m=5))
        max_x2 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(x2), cons), tol=1e-8, max_iter=500)
        ray_caps[f"cap={int(M_cap)}"] = {"cap": M_cap, "max_x2": max_x2, "gap_to_cap": abs(max_x2 - M_cap)}

    return {
        "fixed_p2_cX_bounds": fixed_p2_checks,
        "flat_direction_ray_caps": ray_caps,
    }


# ---------------------------------------------------------------------------
# 4. Quadratic Mass-Deformed 16F BFSS (mu = 6, 4, 3, 2, T = 1) + SOS SK Comb
# ---------------------------------------------------------------------------

def _exact_2x2_quad_mass_sup_x2(mu, beta=1.0):
    """Exact closed-form 2x2 KMS supremum sup x_2(mu) from binding H_BFSS = 0 (p_2 = (2/3) m^2 x_2)
    and det(beta C - P_{-log}(A, B)) = 0, verifying lim_{mu -> 0+} mu^4 sup x_2 = 9 * 6^4 = 11664.
    """
    m = float(mu) / 6.0
    m2 = m * m
    b = float(beta)

    def _det_kms(x2):
        p2 = (2.0 / 3.0) * m2 * x2
        s = 1.0 / (2.0 * math.sqrt(x2 * p2))
        if s >= 1.0:
            return -1.0
        L = 2.0 * math.atanh(s)
        r = math.sqrt(x2 / p2)
        d00 = 0.5 * b - L * 0.5 * r
        d11 = b * (0.5 * m2 + 8.0 * x2) - L * 0.5 / r
        d01 = -b * p2 + L * math.sqrt(x2 * p2)
        return d00 * d11 - d01 * d01

    lo = 0.5 / (m2 * m2)
    hi = 25.0 / (m2 * m2)
    while _det_kms(lo) < 0.0:
        lo *= 1.5
    while _det_kms(hi) > 0.0:
        hi *= 2.0
    return float(brentq(_det_kms, lo, hi, xtol=1e-13, rtol=1e-13))


def _solve_quad_mass_bfss(mu, beta=1.0, solve_qics=True):
    """Quadratic mass-deformed 16F BFSS:
        H = H_BFSS + (N/2) (mu/6)^2 sum_{I=1}^9 Tr(X_I^2),  with H_BFSS >= 0.
    Virial: y_F = 9 p_2 - 72 c_X - 9 m^2 x_2 (m = mu / 6).
    H_BFSS >= 0  <=>  (27/2) p_2 - 54 c_X - 9 m^2 x_2 >= 0  (and c_X >= 0, -y_F >= 0).
    KMS on {X_1, P_1}: C_{XX} = 1/2, C_{PP} = (1/2) m^2 + 8 x_2.
    Uses congruence/variable rescaling so BOTH CLARABEL GR5 AND QICS OpPerspecEpi solve cleanly
    to strict `optimal` across all mu in {6, 4, 3, 2, 1, 0.5}, cross-checked against exact 2x2 KMS!
    """
    m = float(mu) / 6.0
    m2 = m * m
    exact_x2_max = _exact_2x2_quad_mass_sup_x2(mu, beta=beta)

    # CVXPY MatKMS(GR5) with sense-appropriate rescaling for conditioning at small mu
    def _solve_gr5_one(var_name, sense):
        if sense == "min":
            sx, sp, d0, d1 = 1.0, 1.0, 1.0, 1.0
        else:
            sx = min(1.0, m ** 4)
            sp = min(1.0, m ** 2)
            d0 = min(1.0, m ** 2)
            d1 = min(1.0, m)
        x2_s = cp.Variable(nonneg=True)
        p2_s = cp.Variable(nonneg=True)
        cX_s = cp.Variable(nonneg=True)
        A2 = cp.bmat([[d0 * d0 * x2_s / sx, -0.5 * d0 * d1], [-0.5 * d0 * d1, d1 * d1 * p2_s / sp]])
        B2 = cp.bmat([[d0 * d0 * x2_s / sx, 0.5 * d0 * d1], [0.5 * d0 * d1, d1 * d1 * p2_s / sp]])
        C2 = cp.bmat([[0.5 * d0 * d0, -d0 * d1 * p2_s / sp], [-d0 * d1 * p2_s / sp, d1 * d1 * (0.5 * m2 + 8.0 * x2_s / sx)]])
        cons = [
            13.5 * p2_s - 54.0 * cX_s - 9.0 * m2 * (sp / sx) * x2_s >= 0.0,
            -9.0 * p2_s + 72.0 * cX_s + 9.0 * m2 * (sp / sx) * x2_s >= 0.0,
        ]
        cons.extend(kc.add_matkms_gr_constraints(A2, B2, C2, beta, m=5))
        expr = x2_s if var_name == "x2" else p2_s
        sc = sx if var_name == "x2" else sp
        prob = cp.Problem(cp.Minimize(expr) if sense == "min" else cp.Maximize(expr), cons)
        return kc.solve_cvxpy_clarabel(prob, tol=1e-8, max_iter=500) / sc

    gr5_x2 = [_solve_gr5_one("x2", "min"), _solve_gr5_one("x2", "max")]
    gr5_p2 = [_solve_gr5_one("p2", "min"), _solve_gr5_one("p2", "max")]

    out = {
        "mu": float(mu),
        "m_eff_quad": m,
        "gr5_x2": gr5_x2,
        "gr5_p2": gr5_p2,
        "exact_2x2_x2_max": exact_x2_max,
        "gr5_x2_max_times_mu4": gr5_x2[1] * (float(mu) ** 4),
        "exact_x2_max_times_mu4": exact_x2_max * (float(mu) ** 4),
    }

    if solve_qics:
        # Exact QICS OpPerspecEpi with diagonal congruence D = diag(d0, d1) & variable scaling
        # (vars: 0:x2_s, 1:p2_s, 2:cX_s) so all mu in {6, 4, 3, 2, 1, 0.5} reach strict `optimal`!
        def _solve_qics_one(var_idx, sense):
            if sense == "min":
                sx, sp, d0, d1 = 1.0, 1.0, 1.0, 1.0
            else:
                sx, sp = min(1.0, m ** 4), min(1.0, m ** 2)
                d0, d1 = 1.0, min(1.0, math.sqrt(m))
            qb = kc.QicsProblemBuilder(3)
            qb.add_ineq_ge(0.0, {2: 1.0})
            qb.add_ineq_ge(0.0, {1: 13.5, 2: -54.0, 0: -9.0 * m2 * sp / sx})
            qb.add_ineq_ge(0.0, {1: -9.0, 2: 72.0, 0: 9.0 * m2 * sp / sx})
            A0 = np.array([[0.0, -0.5 * d0 * d1], [-0.5 * d0 * d1, 0.0]])
            B0 = np.array([[0.0, 0.5 * d0 * d1], [0.5 * d0 * d1, 0.0]])
            Ad = {0: np.diag([(d0 * d0) / sx, 0.0]), 1: np.diag([0.0, (d1 * d1) / sp])}
            C0 = np.diag([0.5 * d0 * d0, 0.5 * m2 * d1 * d1])
            Cd = {
                0: np.diag([0.0, 8.0 * (d1 * d1) / sx]),
                1: np.array([[0.0, -(d0 * d1) / sp], [-(d0 * d1) / sp, 0.0]]),
            }
            qb.add_matkms(beta, A0, Ad, B0, Ad, C0, Cd)
            val_s, _, info = qb.solve({var_idx: 1.0}, sense=sense, tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
            sc = sx if var_idx == 0 else sp
            return val_s / sc, info["sol_status"]

        qics_x2_min, st_min = _solve_qics_one(0, "min")
        qics_x2_max, st_max = _solve_qics_one(0, "max")
        qics_p2_min, st_pmin = _solve_qics_one(1, "min")
        qics_p2_max, st_pmax = _solve_qics_one(1, "max")
        out.update({
            "qics_x2": [qics_x2_min, qics_x2_max],
            "qics_p2": [qics_p2_min, qics_p2_max],
            "qics_statuses": [st_min, st_max, st_pmin, st_pmax],
            "x2_max_times_mu4": qics_x2_max * (float(mu) ** 4),
        })
    else:
        out["x2_max_times_mu4"] = exact_x2_max * (float(mu) ** 4)
    return out


def run_quadratic_mass_bfss_and_sos():
    beta = 1.0
    per_mu = {}
    for mu in (6.0, 4.0, 3.0, 2.0, 1.0, 0.5):
        key = f"mu={int(mu)}" if mu >= 1.0 else f"mu={mu:.1f}"
        per_mu[key] = _solve_quad_mass_bfss(mu, beta=beta, solve_qics=True)

    # Fit log(x2_max) vs log(mu) across mu = 6, 4, 3, 2, 1, 0.5 to verify mu^{-4} scaling
    mus = np.array([6.0, 4.0, 3.0, 2.0, 1.0, 0.5])
    keys_all = ["mu=6", "mu=4", "mu=3", "mu=2", "mu=1", "mu=0.5"]
    xmaxs = np.array([per_mu[k]["exact_2x2_x2_max"] for k in keys_all])
    slope, _ = np.polyfit(np.log(mus), np.log(xmaxs), 1)
    asymp_limit = 9.0 * (6.0 ** 4)  # 11664.0
    mu05_rel_err_to_limit = abs(per_mu["mu=0.5"]["exact_x2_max_times_mu4"] - asymp_limit) / asymp_limit

    # Continuous SOS real-time SK comb for mu = 6 at t = 0.05, 0.10, 0.20 (ED-free!)
    mu6 = per_mu["mu=6"]
    m6 = 1.0
    even_moms = [tuple(mu6["qics_x2"]), tuple(mu6["qics_p2"])]
    odd_moms = [(1.0, 1.0), (m6 ** 2 + 16.0 * mu6["qics_x2"][0], m6 ** 2 + 16.0 * mu6["qics_x2"][1])]
    sos_comb = {}
    for t_val in (0.05, 0.10, 0.20):
        u_cut = 400.0
        sos_C = kc.solve_continuous_sos_sk("C", t_val, even_moms, u_max=u_cut, n_segments=4, poly_deg=10)
        sos_GR = kc.solve_continuous_sos_sk("GR", t_val, odd_moms, u_max=u_cut, n_segments=4, poly_deg=10)
        sos_W = kc.solve_continuous_sos_sk("W", t_val, even_moms, u_max=u_cut, n_segments=4, poly_deg=10)
        sos_comb[f"t={t_val:.2f}"] = {"C": sos_C, "neg_GR": sos_GR, "W": sos_W}

    return {
        "per_mu": per_mu,
        "exact_asymptotic_limit_mu4_sup_x2": asymp_limit,
        "mu0.5_rel_err_to_11664": mu05_rel_err_to_limit,
        "log_log_upper_scaling_exponent": float(slope),
        "sos_realtime_comb_mu6": sos_comb,
    }


# ---------------------------------------------------------------------------
# 5. Full 16F BMN with Myers Term & Pure Bosonic BMN Control (mu = 6, T = 1)
# ---------------------------------------------------------------------------

def run_full_16f_bmn_and_bosonic_control():
    beta = 1.0
    mu = 6.0
    mX = mu / 3.0  # 2.0
    mY = mu / 6.0  # 1.0
    mX2 = mX ** 2  # 4.0
    mY2 = mY ** 2  # 1.0

    # 1a) Myers-free bosonic quadratic-mass control (mX=2, mY=1, T=1, no cubic Myers flux):
    # Virial X: pX = mX^2 x2 + 2 cXX + 6 cXY
    # Virial Y: pY = mY^2 y2 + 3 cXY + 5 cYY
    # C_{PX,PX} = 0.5 mX^2 + 2 x2 + 6 y2, C_{PY,PY} = 0.5 mY^2 + 3 x2 + 5 y2
    x2_b = cp.Variable(nonneg=True)
    y2_b = cp.Variable(nonneg=True)
    cXX_b = cp.Variable(nonneg=True)
    cXY_b = cp.Variable(nonneg=True)
    cYY_b = cp.Variable(nonneg=True)
    pX_b = mX2 * x2_b + 2.0 * cXX_b + 6.0 * cXY_b
    pY_b = mY2 * y2_b + 3.0 * cXY_b + 5.0 * cYY_b
    AX_b = cp.bmat([[x2_b, -0.5], [-0.5, pX_b]])
    BX_b = cp.bmat([[x2_b, 0.5], [0.5, pX_b]])
    CX_b = cp.bmat([[0.5, -pX_b], [-pX_b, 0.5 * mX2 + 2.0 * x2_b + 6.0 * y2_b]])
    AY_b = cp.bmat([[y2_b, -0.5], [-0.5, pY_b]])
    BY_b = cp.bmat([[y2_b, 0.5], [0.5, pY_b]])
    CY_b = cp.bmat([[0.5, -pY_b], [-pY_b, 0.5 * mY2 + 3.0 * x2_b + 5.0 * y2_b]])
    cons_b = kc.add_matkms_gr_constraints(AX_b, BX_b, CX_b, beta, m=5)
    cons_b.extend(kc.add_matkms_gr_constraints(AY_b, BY_b, CY_b, beta, m=5))

    bos_x2 = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(x2_b), cons_b), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(x2_b), cons_b), tol=1e-8, max_iter=500),
    ]
    bos_y2 = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(y2_b), cons_b), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(y2_b), cons_b), tol=1e-8, max_iter=500),
    ]

    # 1b) Genuine pure bosonic BMN WITH cubic Myers flux (mu = 6, T = 1, no fermions):
    #     Virial X: pX = mX^2 x2 + mu m3 + 2 cXX + 6 cXY, Cauchy-Schwarz [[x2, m3], [m3, cXX]] >> 0
    #     Proves the exact same fuzzy-sphere runaway ray (max x2 = cap, min y2 -> 0) occurs even without fermions!
    bos_myers_ray = {}
    for cap in (50.0, 500.0, 10000.0):
        x2_m = cp.Variable(nonneg=True)
        y2_m = cp.Variable(nonneg=True)
        cXX_m = cp.Variable(nonneg=True)
        cXY_m = cp.Variable(nonneg=True)
        cYY_m = cp.Variable(nonneg=True)
        m3_m = cp.Variable()
        pX_m = mX2 * x2_m + mu * m3_m + 2.0 * cXX_m + 6.0 * cXY_m
        pY_m = mY2 * y2_m + 3.0 * cXY_m + 5.0 * cYY_m
        AX_m = cp.bmat([[x2_m, -0.5], [-0.5, pX_m]])
        BX_m = cp.bmat([[x2_m, 0.5], [0.5, pX_m]])
        CX_m = cp.bmat([[0.5, -pX_m], [-pX_m, 0.5 * mX2 + 2.0 * x2_m + 6.0 * y2_m]])
        AY_m = cp.bmat([[y2_m, -0.5], [-0.5, pY_m]])
        BY_m = cp.bmat([[y2_m, 0.5], [0.5, pY_m]])
        CY_m = cp.bmat([[0.5, -pY_m], [-pY_m, 0.5 * mY2 + 3.0 * x2_m + 5.0 * y2_m]])
        cons_m = [
            cp.bmat([[x2_m, m3_m], [m3_m, cXX_m]]) >> 0,
            x2_m <= float(cap),
            y2_m <= float(cap),
        ]
        cons_m.extend(kc.add_matkms_gr_constraints(AX_m, BX_m, CX_m, beta, m=5))
        cons_m.extend(kc.add_matkms_gr_constraints(AY_m, BY_m, CY_m, beta, m=5))
        bos_myers_ray[f"cap={int(cap)}"] = {
            "cap": float(cap),
            "min_x2": kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(x2_m), cons_m), tol=1e-7, max_iter=500),
            "max_x2": kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(x2_m), cons_m), tol=1e-7, max_iter=500),
            "min_y2": kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(y2_m), cons_m), tol=1e-7, max_iter=500),
            "max_y2": kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(y2_m), cons_m), tol=1e-7, max_iter=500),
        }

    # 2) Full 16F BMN with Myers term under H_BMN >= 0 (mu = 6, T = 1):
    # Exact BMN energy after eliminating total Yukawa yF via total Virial:
    #   H_BMN = 4.5 pX + 9 pY - 1.5 mX^2 x2 - 3 mY^2 y2 - 2 mu m3 - 4.5 cXX - 27 cXY - 22.5 cYY + mF >= 0
    # Cauchy-Schwarz Gram on {X_1, i[X_2, X_3]}: [[x2, m3], [m3, cXX]] >> 0
    # Fermion mass term mF = (-i mu / 8) <Tr(Psi^T gamma^{123} Psi)/N> satisfies -mu <= mF <= +mu
    # and thermal fermion KMS requires yF + mF <= 0!
    def _build_full_bmn_cons(cap_x=None, cap_y=None, level2=False):
        x2 = cp.Variable(nonneg=True)
        y2 = cp.Variable(nonneg=True)
        pX = cp.Variable(nonneg=True)
        pY = cp.Variable(nonneg=True)
        cXX = cp.Variable(nonneg=True)
        cXY = cp.Variable(nonneg=True)
        cYY = cp.Variable(nonneg=True)
        m3 = cp.Variable()
        mF = cp.Variable()

        yF_tot = 3.0 * pX + 6.0 * pY - 3.0 * mX2 * x2 - 6.0 * mY2 * y2 - 3.0 * mu * m3 - 6.0 * cXX - 36.0 * cXY - 30.0 * cYY
        H_bfss_part = 1.5 * pX + 3.0 * pY + 1.5 * cXX + 9.0 * cXY + 7.5 * cYY + yF_tot
        H_bmn = 4.5 * pX + 9.0 * pY - 1.5 * mX2 * x2 - 3.0 * mY2 * y2 - 2.0 * mu * m3 - 4.5 * cXX - 27.0 * cXY - 22.5 * cYY + mF
        AX = cp.bmat([[x2, -0.5], [-0.5, pX]])
        BX = cp.bmat([[x2, 0.5], [0.5, pX]])
        CX = cp.bmat([[0.5, -pX], [-pX, 0.5 * mX2 + 2.0 * x2 + 6.0 * y2]])
        AY = cp.bmat([[y2, -0.5], [-0.5, pY]])
        BY = cp.bmat([[y2, 0.5], [0.5, pY]])
        CY = cp.bmat([[0.5, -pY], [-pY, 0.5 * mY2 + 3.0 * x2 + 5.0 * y2]])

        cons = [
            H_bmn >= 0.0,
            yF_tot + mF <= 0.0,
            mF >= -mu,
            mF <= mu,
            cp.bmat([[x2, m3], [m3, cXX]]) >> 0,
        ]
        if level2:
            # Universal non-gauged H_BFSS >= 0 + exact multi-matrix Yukawa Gram (zero I != J cross-terms!)
            cons.append(H_bfss_part >= 0.0)
            cons.append(cp.bmat([[0.5, yF_tot / 8.0], [yF_tot / 8.0, 3.0 * x2 + 6.0 * y2]]) >> 0)
        if cap_x is not None:
            cons.append(x2 <= float(cap_x))
        if cap_y is not None:
            cons.append(y2 <= float(cap_y))
        cons.extend(kc.add_matkms_gr_constraints(AX, BX, CX, beta, m=5))
        cons.extend(kc.add_matkms_gr_constraints(AY, BY, CY, beta, m=5))
        return x2, y2, cons

    # Strictly positive min x_2 (even with NO cap on x_2 or y_2!!):
    # Level-1 (H_BMN >= 0 only) AND Level-2 (H_BMN >= 0 + universal H_BFSS >= 0 + exact Yukawa Gram):
    x2_u, _, cons_u = _build_full_bmn_cons(level2=False)
    full_min_x2 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(x2_u), cons_u), tol=1e-8, max_iter=500)

    x2_l2, _, cons_l2 = _build_full_bmn_cons(level2=True)
    full_l2_min_x2_gr5 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(x2_l2), cons_l2), tol=1e-8, max_iter=500)

    # Exact QICS OpPerspecEpi cross-validation on Full 16F BMN min x_2 (both Level-1 and Level-2, unbounded y_2!)
    def _solve_full_bmn_qics(level2=False):
        qb_bmn = kc.QicsProblemBuilder(9)
        for vi in (4, 5, 6):
            qb_bmn.add_ineq_ge(0.0, {vi: 1.0})
        qb_bmn.add_ineq_ge(mu, {8: 1.0})
        qb_bmn.add_ineq_ge(mu, {8: -1.0})
        qb_bmn.add_ineq_ge(0.0, {2: 4.5, 3: 9.0, 0: -1.5 * mX2, 1: -3.0 * mY2, 7: -2.0 * mu, 4: -4.5, 5: -27.0, 6: -22.5, 8: 1.0})
        qb_bmn.add_ineq_ge(0.0, {2: -3.0, 3: -6.0, 0: 3.0 * mX2, 1: 6.0 * mY2, 7: 3.0 * mu, 4: 6.0, 5: 36.0, 6: 30.0, 8: -1.0})
        qb_bmn.add_psd(
            np.zeros((2, 2)),
            {0: np.diag([1.0, 0.0]), 7: np.array([[0.0, 1.0], [1.0, 0.0]]), 4: np.diag([0.0, 1.0])},
        )
        if level2:
            # Universal non-gauged H_BFSS >= 0
            qb_bmn.add_ineq_ge(0.0, {2: 4.5, 3: 9.0, 0: -3.0 * mX2, 1: -6.0 * mY2, 7: -3.0 * mu, 4: -4.5, 5: -27.0, 6: -22.5})
            # Exact Yukawa Gram [[0.5, yF/8], [yF/8, 3 x2 + 6 y2]] >> 0
            off_y = np.array([[0.0, 1.0 / 8.0], [1.0 / 8.0, 0.0]])
            yg_d = {
                0: np.diag([0.0, 3.0]) + (-3.0 * mX2) * off_y,
                1: np.diag([0.0, 6.0]) + (-6.0 * mY2) * off_y,
                2: 3.0 * off_y,
                3: 6.0 * off_y,
                4: -6.0 * off_y,
                5: -36.0 * off_y,
                6: -30.0 * off_y,
                7: (-3.0 * mu) * off_y,
            }
            qb_bmn.add_psd(np.diag([0.5, 0.0]), yg_d)
        AX0_q = np.array([[0.0, -0.5], [-0.5, 0.0]])
        BX0_q = np.array([[0.0, 0.5], [0.5, 0.0]])
        qb_bmn.add_matkms(
            beta,
            AX0_q, {0: np.diag([1.0, 0.0]), 2: np.diag([0.0, 1.0])},
            BX0_q, {0: np.diag([1.0, 0.0]), 2: np.diag([0.0, 1.0])},
            np.diag([0.5, 0.5 * mX2]), {0: np.diag([0.0, 2.0]), 1: np.diag([0.0, 6.0]), 2: np.array([[0.0, -1.0], [-1.0, 0.0]])},
        )
        qb_bmn.add_matkms(
            beta,
            AX0_q, {1: np.diag([1.0, 0.0]), 3: np.diag([0.0, 1.0])},
            BX0_q, {1: np.diag([1.0, 0.0]), 3: np.diag([0.0, 1.0])},
            np.diag([0.5, 0.5 * mY2]), {0: np.diag([0.0, 3.0]), 1: np.diag([0.0, 5.0]), 3: np.array([[0.0, -1.0], [-1.0, 0.0]])},
        )
        val_q, _, info_q = qb_bmn.solve({0: 1.0}, sense="min", tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
        return val_q, info_q

    full_min_x2_qics, bmn_qics_info = _solve_full_bmn_qics(level2=False)
    full_l2_min_x2_qics, bmn_l2_qics_info = _solve_full_bmn_qics(level2=True)

    # Verify fuzzy-sphere ray (at BOTH Level-1 and Level-2): max x_2 -> +inf, max y_2 -> +inf, inf y_2 -> 0
    ray_tests = {}
    ray_tests_l2 = {}
    for cap in (50.0, 500.0, 10000.0):
        x2_c, y2_c, cons_c = _build_full_bmn_cons(cap_x=cap, cap_y=cap, level2=False)
        mx = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(x2_c), cons_c), tol=1e-7, max_iter=500)
        my = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(y2_c), cons_c), tol=1e-7, max_iter=500)
        miny = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(y2_c), cons_c), tol=1e-7, max_iter=500)
        ray_tests[f"cap={int(cap)}"] = {"cap": cap, "max_x2": mx, "max_y2": my, "min_y2": miny}

        x2_c2, y2_c2, cons_c2 = _build_full_bmn_cons(cap_x=cap, cap_y=cap, level2=True)
        mx2 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(x2_c2), cons_c2), tol=1e-7, max_iter=500)
        my2 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(y2_c2), cons_c2), tol=1e-7, max_iter=500)
        miny2 = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(y2_c2), cons_c2), tol=1e-7, max_iter=500)
        ray_tests_l2[f"cap={int(cap)}"] = {"cap": cap, "max_x2": mx2, "max_y2": my2, "min_y2": miny2}

    # Exact analytic feasible ray for Level-2 BMN (s in {10, 50, 200}, y_2 in {s, 1/s}):
    #   x_2 = s^4, p_X = 2, p_Y = 2s, m_3 = -2 x_2, c_XX = 4 x_2, c_XY = 1/3, c_YY = (2s - y_2 - 1)/5, m_F = y_F = 0.
    # Verifies every algebraic/Gram/virial/energy identity in exact Fraction arithmetic AND exact 2x2 KMS slack!
    def _kms_2x2_exact_min_eig(q2_f, p2_f, cpp_f):
        """Cancellation-free closed-form minimum eigenvalue of beta C - P_{-log}(A, B) for 2x2 KMS blocks
        (avoids dense matrix-sqrt conditioning loss at large s = 200 where x_2 = 1.6e9)."""
        s_v = 1.0 / (2.0 * math.sqrt(q2_f * p2_f))
        L_v = 2.0 * math.atanh(s_v)
        d00 = 0.5 * beta - 0.5 * L_v * math.sqrt(q2_f / p2_f)
        d11 = beta * cpp_f - 0.5 * L_v * math.sqrt(p2_f / q2_f)
        d01 = -beta * p2_f + L_v * math.sqrt(q2_f * p2_f)
        tr = d00 + d11
        disc = math.hypot(d00 - d11, 2.0 * d01)
        lam_max = 0.5 * (tr + disc)
        det = d00 * d11 - d01 * d01
        return float(det / lam_max) if lam_max > 0.0 else float(0.5 * (tr - disc))

    analytic_bmn_l2_ray = {}
    mu_fr, mX2_fr, mY2_fr = Fraction(6, 1), Fraction(4, 1), Fraction(1, 1)
    for s_int in (10, 50, 200):
        s_fr = Fraction(s_int, 1)
        for branch_lbl, y2_fr in (("y2=s", s_fr), ("y2=1/s", Fraction(1, s_int))):
            x2_fr = s_fr ** 4
            pX_fr = Fraction(2, 1)
            pY_fr = 2 * s_fr
            m3_fr = -2 * x2_fr
            cXX_fr = 4 * x2_fr
            cXY_fr = Fraction(1, 3)
            cYY_fr = (2 * s_fr - y2_fr - 1) / 5
            mF_fr = Fraction(0, 1)
            yF_fr = (
                3 * pX_fr + 6 * pY_fr - 3 * mX2_fr * x2_fr - 6 * mY2_fr * y2_fr
                - 3 * mu_fr * m3_fr - 6 * cXX_fr - 36 * cXY_fr - 30 * cYY_fr
            )
            H_bfss_fr = (
                Fraction(3, 2) * pX_fr + 3 * pY_fr + Fraction(3, 2) * cXX_fr
                + 9 * cXY_fr + Fraction(15, 2) * cYY_fr + yF_fr
            )
            H_bmn_fr = (
                Fraction(9, 2) * pX_fr + 9 * pY_fr - Fraction(3, 2) * mX2_fr * x2_fr
                - 3 * mY2_fr * y2_fr - 2 * mu_fr * m3_fr - Fraction(9, 2) * cXX_fr
                - 27 * cXY_fr - Fraction(45, 2) * cYY_fr + mF_fr
            )
            det_m3_gram = x2_fr * cXX_fr - m3_fr * m3_fr
            det_yuk_gram = Fraction(1, 2) * (3 * x2_fr + 6 * y2_fr) - (yF_fr / 8) ** 2
            kms_X_min = _kms_2x2_exact_min_eig(float(x2_fr), float(pX_fr), float(Fraction(1, 2) * mX2_fr + 2 * x2_fr + 6 * y2_fr))
            kms_Y_min = _kms_2x2_exact_min_eig(float(y2_fr), float(pY_fr), float(Fraction(1, 2) * mY2_fr + 3 * x2_fr + 5 * y2_fr))
            all_ok = (
                yF_fr == 0
                and mF_fr == 0
                and cYY_fr > 0
                and H_bfss_fr > 0
                and H_bmn_fr > 0
                and det_m3_gram == 0
                and det_yuk_gram > 0
                and kms_X_min > 0.0
                and kms_Y_min > 0.0
            )
            analytic_bmn_l2_ray[f"s={s_int}_{branch_lbl}"] = {
                "s": int(s_int),
                "x2": float(x2_fr),
                "y2": float(y2_fr),
                "cYY": float(cYY_fr),
                "yF_exact_zero": (yF_fr == 0),
                "H_bfss": float(H_bfss_fr),
                "H_bmn": float(H_bmn_fr),
                "myers_gram_det_exact_zero": (det_m3_gram == 0),
                "yukawa_gram_det_positive": (det_yuk_gram > 0),
                "kms_X_min_eig": kms_X_min,
                "kms_Y_min_eig": kms_Y_min,
                "all_level2_constraints_satisfied": all_ok,
            }

    return {
        "mu": mu,
        "beta": beta,
        "bosonic_quadratic_mass_myers_free_control": {"x2": bos_x2, "y2": bos_y2},
        "pure_bosonic_bmn_with_myers": bos_myers_ray,
        "full_16f_bmn_min_x2_gr5": full_min_x2,
        "full_16f_bmn_min_x2_qics": full_min_x2_qics,
        "full_16f_bmn_qics_status": bmn_qics_info["sol_status"],
        "full_16f_bmn_level2_min_x2_gr5": full_l2_min_x2_gr5,
        "full_16f_bmn_level2_min_x2_qics": full_l2_min_x2_qics,
        "full_16f_bmn_level2_qics_status": bmn_l2_qics_info["sol_status"],
        "full_16f_bmn_fuzzy_sphere_ray": ray_tests,
        "full_16f_bmn_level2_fuzzy_sphere_ray": ray_tests_l2,
        "full_16f_bmn_level2_exact_analytic_ray": analytic_bmn_l2_ray,
    }


def run():
    kc.enforce_single_threaded()
    sec1 = run_spin9_and_yukawa_gram()
    sec2 = run_massless_bfss_level1()
    sec3 = run_massless_bfss_level2_yukawa_gram()
    sec4 = run_quadratic_mass_bfss_and_sos()
    sec5 = run_full_16f_bmn_and_bosonic_control()

    yuk_errs_ok = all(
        v["car_err"] < 1e-14 and v["operator_identity_err"] < 1e-13
        for v in sec1["yukawa_gram_operator_checks"].values()
    )
    l1_qics_ok = all(
        v["qics_vs_cf_err_x2"] < 1e-7
        and v["qics_vs_cf_err_R1"] < 1e-7
        and v["qics_vs_cf_err_R2"] < 1e-7
        and all(st == "optimal" for st in v["qics_4x4_direct_resolvent"]["statuses"])
        and v["flat_direction_p2_to_T_sequence"][-1]["p2_minus_T"] < 1e-6
        and v["flat_direction_p2_to_T_sequence"][-1]["C_pp_excess_over_harmonic"] > 0.0
        for v in sec2["temperatures"].values()
    )
    ge_9temps_ok = all(
        v["qics_status"] == "optimal" and v["qics_vs_analytic_err"] < 1e-8
        for v in sec2["euclidean_midpoint_9temps"].values()
    )
    two_atom_ok = all(
        rows[-1]["w_a"] > 0.0
        and rows[-1]["w_b"] > 0.0
        and rows[-1]["C_XX_err"] < 1e-13
        and rows[-1]["C_PP_minus_8x2_rel_err"] < 1e-13
        and rows[-1]["p2_minus_T"] < 5e-3
        and rows[-1]["x2"] > 1000.0
        and rows[-1]["uv_cxx_weight_O_a6"] < 1e-10
        for rows in sec2["two_atom_inf_p2_realization"].values()
    )
    l2_cx_ok = all(
        abs(v["cX_min"] - v["target_p2_over_8"]) < 1e-5
        and abs(v["cX_max"] - v["target_p2_over_4"]) < 1e-5
        and v["cX_min"] > v["T_over_8"]
        for v in sec3["fixed_p2_cX_bounds"].values()
    )
    l2_ray_ok = all(v["gap_to_cap"] < 1e-4 for v in sec3["flat_direction_ray_caps"].values())
    quad_opt_ok = all(
        all(st == "optimal" for st in v["qics_statuses"])
        and v["gr5_x2"][0] <= v["qics_x2"][0] + 1e-4
        and v["qics_x2"][1] <= v["gr5_x2"][1] + 1e-2
        and abs(v["qics_x2"][1] - v["exact_2x2_x2_max"]) / v["exact_2x2_x2_max"] < 1e-5
        and abs(v["gr5_x2"][1] - v["exact_2x2_x2_max"]) / v["exact_2x2_x2_max"] < 1e-4
        for v in sec4["per_mu"].values()
    )
    sos_bfss_ok = all(
        blk[kind]["lower"] < blk[kind]["upper"]
        and blk[kind]["lower_cert"]["min_gram_eig"] >= 0.0
        and blk[kind]["upper_cert"]["min_gram_eig"] >= 0.0
        and blk[kind]["lower_cert"]["sos_coeff_rel_err"] < 1e-5
        and blk[kind]["upper_cert"]["sos_coeff_rel_err"] < 1e-5
        and blk[kind]["lower_cert"]["origin_margin_dec"] > 0.0
        and blk[kind]["upper_cert"]["origin_margin_dec"] > 0.0
        and blk[kind]["lower_cert"]["tail_leading_sign_ok"]
        and blk[kind]["upper_cert"]["tail_leading_sign_ok"]
        and blk[kind]["lower_cert"]["global_certified_margin"] > 0.0
        and blk[kind]["upper_cert"]["global_certified_margin"] > 0.0
        for blk in sec4["sos_realtime_comb_mu6"].values()
        for kind in ("C", "neg_GR", "W")
    )
    bmn_exact_ray_ok = all(
        v["all_level2_constraints_satisfied"]
        and 0.2499 < v["kms_X_min_eig"] < 0.25
        and 0.46 < v["kms_Y_min_eig"] < 0.50
        for v in sec5["full_16f_bmn_level2_exact_analytic_ray"].values()
    )
    r50 = sec5["full_16f_bmn_fuzzy_sphere_ray"]["cap=50"]
    r10000 = sec5["full_16f_bmn_fuzzy_sphere_ray"]["cap=10000"]
    r50_l2 = sec5["full_16f_bmn_level2_fuzzy_sphere_ray"]["cap=50"]
    r10000_l2 = sec5["full_16f_bmn_level2_fuzzy_sphere_ray"]["cap=10000"]
    bm50 = sec5["pure_bosonic_bmn_with_myers"]["cap=50"]
    bm10000 = sec5["pure_bosonic_bmn_with_myers"]["cap=10000"]
    conv_lem = sec2["global_convexity_lemma"]

    independent_verifications = {
        "spin9_gamma_T_invariance_naive_failure_and_yukawa_gram": (
            sec1["max_clifford_err"] < 1e-14
            and sec1["max_symmetry_err"] < 1e-14
            and sec1["max_trace_abs_nongauged_H_ge_0"] < 1e-14
            and sec1["g123_trace_abs"] < 1e-14
            and sec1["T_BFSS_yukawa_err"] < 1e-14
            and sec1["naive_transpose_yukawa_err"] > 1.5
            and sec1["T_BMN_yukawa_err"] < 1e-14
            and sec1["T_BMN_myers_sign"] == 1
            and sec1["T_BMN_fmass_err"] < 1e-14
            and sec1["yukawa_gram_noncommuting_x1x2_norm"] > 0.5
            and sec1["yukawa_gram_noncommuting_cross_cancel_err"] < 1e-14
            and sec1["fermion_kms_c_psipsi_operator_err"] < 1e-14
            and yuk_errs_ok
        ),
        "massless_bfss_level1_qics_midpoint_two_atom_and_270_dual_tangents": (
            l1_qics_ok
            and ge_9temps_ok
            and two_atom_ok
            and sec2["dual_tangent_audit"]["total_combinations"] == 270
            and sec2["dual_tangent_audit"]["violations"] == 0
            and conv_lem["sympy_decomposition_exact"]
            and conv_lem["sympy_d2_psi_convex_factorization_exact"]
            and conv_lem["sympy_d2_phi_concave_factorization_exact"]
            and conv_lem["sympy_d2_sech_convex_factorization_exact"]
            and conv_lem["min_d2_sech_beta1_on_0_to_5"] > 0.0
            and conv_lem["min_3cosh2_minus_2x2_minus_3plusx2"] >= -1e-14
            and conv_lem["min_3cosh2_minus_2x2"] >= 3.0 - 1e-14
            and conv_lem["algebraic_decomposition_max_err"] < 1e-10
            and conv_lem["min_Rp_dual_alpha"] > 0.0
            and conv_lem["min_Rp_dual_gamma"] > 0.0
        ),
        "massless_bfss_level2_yukawa_gram_cX_band_and_flat_ray": (l2_cx_ok and l2_ray_ok),
        "quadratic_mass_bfss_gr5_qics_exact_11664_limit_and_sos_certs": (
            quad_opt_ok
            and sec4["mu0.5_rel_err_to_11664"] < 2e-3
            and (-4.2 < sec4["log_log_upper_scaling_exponent"] < -3.8)
            and sos_bfss_ok
        ),
        "full_16f_bmn_exact_analytic_ray_qics_gr5_and_myers_controls": (
            bmn_exact_ray_ok
            and sec5["full_16f_bmn_min_x2_qics"] >= sec5["full_16f_bmn_min_x2_gr5"] - 1e-5
            and sec5["full_16f_bmn_qics_status"] == "optimal"
            and sec5["full_16f_bmn_level2_min_x2_qics"] >= sec5["full_16f_bmn_level2_min_x2_gr5"] - 1e-5
            and sec5["full_16f_bmn_level2_qics_status"] == "optimal"
            and abs(r10000["max_x2"] - 10000.0) < 1e-1
            and r10000["max_y2"] > 10.0 * r50["max_y2"]
            and r10000["min_y2"] < 0.1 * r50["min_y2"]
            and abs(r10000_l2["max_x2"] - 10000.0) < 1e-1
            and r10000_l2["max_y2"] > 10.0 * r50_l2["max_y2"]
            and r10000_l2["min_y2"] < 0.1 * r50_l2["min_y2"]
            and abs(bm50["max_x2"] - 50.0) < 1e-1
            and abs(bm10000["max_x2"] - 10000.0) < 1e-1
            and bm10000["min_y2"] < 0.1 * bm50["min_y2"]
        ),
    }

    regression_checks = {
        "massless_bfss_beta1_midpoint_and_bmn_numeric_references": (
            abs(sec2["euclidean_midpoint_9temps"]["T=1.00"]["analytic_GE_halfbeta_min"] - 0.1776196533) < 1e-9
            and sec5["full_16f_bmn_min_x2_gr5"] > 0.015
            and sec5["full_16f_bmn_level2_min_x2_gr5"] > 0.035
            and sec5["bosonic_quadratic_mass_myers_free_control"]["x2"][0] > 0.06
            and sec5["bosonic_quadratic_mass_myers_free_control"]["x2"][1] < 1.2
            and sec5["bosonic_quadratic_mass_myers_free_control"]["y2"][0] > 0.20
            and sec5["bosonic_quadratic_mass_myers_free_control"]["y2"][1] < 4.5
            and bm10000["min_y2"] < 0.003
            and bm10000["min_x2"] > 0.06
        ),
    }

    verdict = {
        "independent_verifications": independent_verifications,
        "regression_checks": regression_checks,
    }

    return {
        "spin9_gamma_and_yukawa_gram": sec1,
        "massless_bfss_level1": sec2,
        "massless_bfss_level2_yukawa_gram": sec3,
        "quadratic_mass_bfss": sec4,
        "full_16f_bmn_and_bosonic_control": sec5,
        "verdict": verdict,
    }


if __name__ == "__main__":
    res = run()
    for cat in ("independent_verifications", "regression_checks"):
        print(f"[{cat}]")
        for k, v in res["verdict"][cat].items():
            print(f"  {k}: {v}")
            assert v is True, f"Tier 3 {cat} check FAILED: {k}"
    print("Tier 3 PASSED.")
