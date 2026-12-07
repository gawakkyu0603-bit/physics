#!/usr/bin/env python3
"""
Paper 8 Production Suite — Module 4 (`mod4_ikkt_os_and_sk_nogo.py`):
0D IKKT Osterwalder-Schrader & Single-Contour Obstructions,
Universal Determinantal Positive-Half-Line OS Obstruction Theorem,
Exact Hartnoll-Liu Bochner & High-Statistics N=3 Polar IKKT HMC,
Covariant A_0-Riesz Level-Crossing Singularity, SK Matrix Comb (No Additional
Collapse Parameters Beyond Table 7 Bath/Pulse/Coupling Inputs) & Scoped
Four-Arm Collapse-Subclass Obstructions
(Heating, Unraveling Non-Uniqueness, and Milburn Cluster-Decomposition Violation).

Covers:
  1. Universal Determinantal Positive-Half-Line OS Obstruction Theorem:
     - Exact analytic N=2 GUE identity Cov(Tr max(X,0), Theta_0 Tr max(X,0)) = (pi - 5)/(2 pi)
       checked to < 1e-12 via BOTH direct 2D quadrature AND exact determinantal kernel
       -iint_{(0,inf)^2} f(x) f(y) |K_N(x, -y)|^2 dx dy;
     - Exact orthonormal Hermite-function determinantal kernel K_N(x, y) across
       N in {2, 3, 4, 8, 16} for BOTH f_1(x) = max(x, 0) AND smooth C^infty positive-half-line
       bump f_2(x) = exp(-1/x) 1_{x>0} (strictly negative OS covariance for all N!).
  2. Euclidean Polar IKKT OS Reflection Positivity Audit:
     - Exact infinite-range 3D quadrature for N=2 SO(3) Polar IKKT across kappa_M in
       [0, 2.5] + independent HMC cross-check;
     - Exact infinite-range 3D Bochner quadrature for N=2 bosonic 3D SO(3) truncation of
       Hartnoll-Liu Polarized IKKT (m_X^2 = 3 Omega^2 / 64, mu_Myers = Omega/3), pinning down
       exact zero-crossing threshold Omega_c > 0 and large-p positivity up to p = 80;
     - Convergent 2-seed HMC for N=2 and high-statistics vectorized 2-seed x 64-chain HMC
       (51,200 total measurements) for N=3 U(3) SO(3) x SO(1) Polar IKKT settling BOTH
       Theta_+ and Theta_- plus gauge-invariant positive-half-line eigenvalue-cut OS failure.
  3. Lorentzian 0D IKKT Obstructions:
     - Covariant A_0-Riesz band projectors (N=3, 4): exact SU(N) covariance (< 1e-13) and
       exact O(1/(2 Delta)) level-crossing singularity divergence;
     - Single-contour 0D commutativity (order commutator === 0 under positive AND oscillatory
       e^{i S_L[A]} weights) and Fine-theorem bounds (K_3 <= 1, CHSH <= 2) vs genuine 1D-time
       sequential quantum CP combs (K_3 = 1.5, Paper 7 pure KMS R_KMS = 2.3333).
  4. Scoped Four-Arm Collapse-Subclass Obstructions & Milburn Cluster-Decomposition Violation:
     - Arm 1: U(N)-covariant, dynamical-KMS-locked SK influence functional (no additional
       collapse parameters beyond Table 7 bath/pulse/coupling inputs) built purely from
       mod2's BFSS holonomy bath kernel (SK1-SK3, U(2) covariance, 16x16
       Choi CP & sequential causality, unitary s->0 limit, negative controls);
     - Arms 2-3: Single-scale BFSS heating audit + exact-Kraus QSD vs Poisson-Jump unraveling
       non-uniqueness at identical Layer-1 GKSL master equation;
     - Arm 4: Milburn cluster-decomposition violation D_milburn - D_local = -gamma_0 [H_A, rho_A] (x) [H_B, rho_B]
       verified numerically to < 1e-14 on exact Pauli witness and random bipartite systems,
       matching Lean 4 theorem `milburn_cluster_decomposition_violation`.
"""

import json
import math
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import brentq, minimize_scalar
from scipy.special import i0e

import mod2_holonomy_d9_bs_2pi as m2

I2 = np.eye(2, dtype=complex)
SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
SY = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)


def herm(A):
    return 0.5 * (A + A.conj().T)


# =============================================================================
# 1. Universal Determinantal Positive-Half-Line OS Obstruction Theorem
# =============================================================================
def _gue_hermite_functions(x, N_max):
    """
    Orthonormal Hermite functions psi_k(x) (k = 0..N_max-1) with respect to Lebesgue measure
    for the standard GUE weight exp(-x^2 / 2):
      psi_0(x) = (2 pi)^{-1/4} exp(-x^2 / 4),
      psi_1(x) = x psi_0(x),
      sqrt(k+1) psi_{k+1}(x) = x psi_k(x) - sqrt(k) psi_{k-1}(x).
    Satisfies int_{-inf}^{inf} psi_j(x) psi_k(x) dx = delta_{jk} and K_N(x, y) = sum_{k=0}^{N-1} psi_k(x) psi_k(y).
    """
    psi = np.zeros((N_max, len(x)), dtype=float)
    psi[0] = ((2.0 * math.pi) ** (-0.25)) * np.exp(-0.25 * (x ** 2))
    if N_max > 1:
        psi[1] = x * psi[0]
    for k in range(1, N_max - 1):
        psi[k + 1] = (x * psi[k] - math.sqrt(float(k)) * psi[k - 1]) / math.sqrt(float(k + 1))
    return psi


def audit_determinantal_halfline_os_obstruction():
    """
    Verifies the Universal Determinantal Positive-Half-Line OS Obstruction Theorem:
      For ANY N >= 2 reflection-symmetric GUE ensemble and ANY nonzero f >= 0 supported
      strictly on (0, +inf), the linear statistic F = sum_i f(lambda_i) obeys
        Cov(F, Theta_0 F) = -iint_{(0,inf)^2} f(x) f(y) |K_N(x, -y)|^2 dx dy < 0.
    Verified across N in {2, 3, 4, 8, 16} for BOTH f_1(x) = max(x, 0) AND smooth C^infty
    half-line bump f_2(x) = exp(-1/x) 1_{x>0}, plus exact N=2 direct 2D quadrature control!
    """
    # Positive half-line (0, inf) via x = 4.0 * tan(u), u in (0, pi/2) with 100-pt Gauss-Legendre
    xg, wg = np.polynomial.legendre.leggauss(100)
    u = 0.25 * math.pi * (xg + 1.0)
    du = 0.25 * math.pi * wg
    t = 4.0 * np.tan(u)
    dt = 4.0 * du / (np.cos(u) ** 2)

    # Full line nodes for orthonormality check & exact N=2 2D quadrature
    x_full = np.concatenate([-t[::-1], t])
    w_full = np.concatenate([dt[::-1], dt])

    N_list = [2, 3, 4, 8, 16]
    N_max = max(N_list)
    psi_full = _gue_hermite_functions(x_full, N_max)
    # Check exact orthonormality <psi_j | psi_k> = delta_{jk} on full line to < 1e-12!
    gram_psi = (psi_full * w_full[None, :]) @ psi_full.T
    ortho_err = float(np.max(np.abs(gram_psi - np.eye(N_max))))
    assert ortho_err < 1e-12, f"Hermite function orthonormality error: {ortho_err}"

    # 0. N=1 single-Gaussian control (ZERO eigenvalue repulsion -> proves target-space reflection negativity
    #    occurs already for a single scalar Gaussian because f(x)*f(-x) === 0!)
    g1_w = np.exp(-0.5 * (x_full ** 2)) * w_full / math.sqrt(2.0 * math.pi)
    Z_1 = float(np.sum(g1_w))
    f1_p = np.maximum(x_full, 0.0); f1_m = np.maximum(-x_full, 0.0)
    mu_n1_relu = float(np.sum(g1_w * f1_p))
    cov_n1_relu_quad = float(np.sum(g1_w * f1_m * f1_p) - mu_n1_relu * mu_n1_relu)
    cov_n1_relu_analytic = -1.0 / (2.0 * math.pi)
    n1_relu_err = abs(cov_n1_relu_quad - cov_n1_relu_analytic)
    f1s_p = np.where(x_full > 0.0, np.exp(-1.0 / np.maximum(x_full, 1e-12)), 0.0)
    f1s_m = np.where(x_full < 0.0, np.exp(-1.0 / np.maximum(-x_full, 1e-12)), 0.0)
    mu_n1_smooth = float(np.sum(g1_w * f1s_p))
    cov_n1_smooth_quad = float(np.sum(g1_w * f1s_m * f1s_p) - mu_n1_smooth * mu_n1_smooth)
    assert abs(Z_1 - 1.0) < 1e-12 and n1_relu_err < 1e-12 and cov_n1_relu_quad < -0.15 and cov_n1_smooth_quad < -1e-2

    # 1. Exact N=2 direct 2D joint eigenvalue quadrature control on [1, Tr max(X,0), Tr max(X,0)^2]
    ex_full = np.exp(-0.5 * (x_full ** 2)) * w_full
    X1 = x_full[:, None]
    X2 = x_full[None, :]
    W_joint = ((X1 - X2) ** 2) * (ex_full[:, None] * ex_full[None, :])
    Z_2 = float(np.sum(W_joint))
    assert abs(Z_2 - 4.0 * math.pi) < 1e-11

    p1 = np.maximum(X1, 0.0); p2 = np.maximum(X2, 0.0)
    m1 = np.maximum(-X1, 0.0); m2 = np.maximum(-X2, 0.0)
    O_pos = [np.ones_like(X1), p1 + p2, p1 ** 2 + p2 ** 2]
    O_neg = [np.ones_like(X1), m1 + m2, m1 ** 2 + m2 ** 2]
    G_n2 = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            G_n2[i, j] = float(np.sum(W_joint * O_neg[i] * O_pos[j]) / Z_2)
    G_n2 = 0.5 * (G_n2 + G_n2.T)
    eigs_n2 = eigh(G_n2, eigvals_only=True)
    cov_n2_direct = float(np.linalg.det(G_n2[:2, :2]))
    cov_n2_analytic = (math.pi - 5.0) / (2.0 * math.pi)
    assert abs(cov_n2_direct - cov_n2_analytic) < 1e-12
    assert float(np.min(eigs_n2)) < -0.1

    # 2. Exact Determinantal Positive-Half-Line OS Kernel evaluation across N in {2, 3, 4, 8, 16}
    psi_pos = _gue_hermite_functions(t, N_max)
    psi_neg = _gue_hermite_functions(-t, N_max)
    f_relu = t  # max(x, 0) on x > 0
    f_smooth = np.exp(-1.0 / np.maximum(t, 1e-12))  # C^infty smooth function supported strictly on (0, inf)!

    # Also verify direct 2D quadrature for f_smooth at N=2 matches determinantal kernel to < 1e-12!
    fs_p1 = np.where(X1 > 0.0, np.exp(-1.0 / np.maximum(X1, 1e-12)), 0.0)
    fs_p2 = np.where(X2 > 0.0, np.exp(-1.0 / np.maximum(X2, 1e-12)), 0.0)
    fs_m1 = np.where(X1 < 0.0, np.exp(-1.0 / np.maximum(-X1, 1e-12)), 0.0)
    fs_m2 = np.where(X2 < 0.0, np.exp(-1.0 / np.maximum(-X2, 1e-12)), 0.0)
    F_sp = fs_p1 + fs_p2; F_sm = fs_m1 + fs_m2
    mean_sp = float(np.sum(W_joint * F_sp) / Z_2)
    cov_n2_smooth_direct = float(np.sum(W_joint * F_sm * F_sp) / Z_2 - mean_sp * mean_sp)

    det_rows = []
    for N_val in N_list:
        K_cross = psi_pos[:N_val].T @ psi_neg[:N_val]  # K_N(t_i, -t_j)
        K_cross_sq = K_cross ** 2
        w_relu = f_relu * dt
        w_smooth = f_smooth * dt
        cov_relu = -float(w_relu @ K_cross_sq @ w_relu)
        cov_smooth = -float(w_smooth @ K_cross_sq @ w_smooth)
        # Mean E[F] = int_0^inf f(x) K_N(x, x) dx -> builds exact 2x2 OS Gram matrix [[1, mu], [mu, mu^2 + cov]]!
        rho_pos = np.sum(psi_pos[:N_val] ** 2, axis=0)
        mu_relu = float(np.dot(w_relu, rho_pos))
        mu_smooth = float(np.dot(w_smooth, rho_pos))
        G2_relu = np.array([[1.0, mu_relu], [mu_relu, mu_relu ** 2 + cov_relu]])
        G2_smooth = np.array([[1.0, mu_smooth], [mu_smooth, mu_smooth ** 2 + cov_smooth]])
        min_eig_relu = float(np.min(eigh(G2_relu, eigvals_only=True)))
        min_eig_smooth = float(np.min(eigh(G2_smooth, eigvals_only=True)))
        assert cov_relu < -0.05 and min_eig_relu < -1e-3
        assert cov_smooth < -1e-4 and min_eig_smooth < -1e-5
        det_rows.append({
            "N": N_val,
            "cov_relu_halfline": cov_relu,
            "min_eig_2x2_relu": min_eig_relu,
            "cov_smooth_Cinf_halfline": cov_smooth,
            "min_eig_2x2_smooth_Cinf": min_eig_smooth,
        })

    # Verify N=2 determinantal kernel matches BOTH analytic (pi-5)/(2pi) AND direct 2D quadrature to < 1e-12!
    n2_det_relu_err = abs(det_rows[0]["cov_relu_halfline"] - cov_n2_analytic)
    n2_det_smooth_err = abs(det_rows[0]["cov_smooth_Cinf_halfline"] - cov_n2_smooth_direct)
    assert n2_det_relu_err < 1e-12 and n2_det_smooth_err < 1e-12

    return {
        "hermite_orthonormality_err": ortho_err,
        "N1_single_gaussian_control": {
            "scope_note": (
                "Single scalar Gaussian (N=1, ZERO eigenvalue repulsion) already yields "
                "Cov(max(x,0), max(-x,0)) = -1/(2*pi) < 0 because f(x)*f(-x) === 0; proves "
                "target-space half-line reflection negativity occurs WITHOUT Vandermonde repulsion."
            ),
            "Z_num": Z_1,
            "mean_relu": mu_n1_relu,
            "cov_relu_analytic_minus_1_over_2pi": cov_n1_relu_analytic,
            "cov_relu_quadrature": cov_n1_relu_quad,
            "abs_err_vs_analytic": n1_relu_err,
            "cov_smooth_Cinf_quadrature": cov_n1_smooth_quad,
        },
        "N2_exact_control": {
            "basis": ["1", "Tr(max(X0,0))", "Tr(max(X0,0)^2)"],
            "Z_num": Z_2, "Z_analytic": 4.0 * math.pi,
            "gram_eigs": [float(x) for x in eigs_n2],
            "min_eig": float(np.min(eigs_n2)),
            "cov_2x2_direct_quad": cov_n2_direct,
            "cov_2x2_analytic": cov_n2_analytic,
            "cov_2x2_determinantal_kernel": det_rows[0]["cov_relu_halfline"],
            "abs_err_vs_analytic": n2_det_relu_err,
            "smooth_Cinf_direct_vs_determinantal_err": n2_det_smooth_err,
        },
        "determinantal_GUE_N_sweep": det_rows,
        "all_N_strictly_negative_both_relu_and_smooth_Cinf": bool(
            n1_relu_err < 1e-12 and cov_n1_relu_quad < -0.15 and cov_n1_smooth_quad < -1e-2
            and n2_det_relu_err < 1e-12 and n2_det_smooth_err < 1e-12
            and all(
                r["cov_relu_halfline"] < -0.05 and r["min_eig_2x2_relu"] < -1e-3
                and r["cov_smooth_Cinf_halfline"] < -1e-4 and r["min_eig_2x2_smooth_Cinf"] < -1e-5
                for r in det_rows
            )
        ),
    }


# =============================================================================
# 2. Euclidean Polar IKKT OS Audits (N=2 Exact 3D Quad, Hartnoll-Liu Bochner, N=2/3 HMC)
# =============================================================================
def _verify_hl_action_and_saddle(Omega):
    m2 = 3.0 * (Omega ** 2) / 64.0
    mu_M = Omega / 3.0
    rng = np.random.default_rng(20260801)
    X = []; s_v = []; d_v = []; u_v = []; v_v = []
    for _ in range(3):
        a = rng.standard_normal(); b = rng.standard_normal()
        u = rng.standard_normal(); v = rng.standard_normal()
        X.append(np.array([[a, u + 1j * v], [u - 1j * v, b]], dtype=complex))
        s_v.append(0.5 * (a + b)); d_v.append(a - b); u_v.append(u); v_v.append(v)
    s_v, d_v, u_v, v_v = map(np.array, (s_v, d_v, u_v, v_v))
    S_dir = (
        m2 * sum(float(np.real(np.trace(Xi @ Xi))) for Xi in X)
        - 0.5 * sum(float(np.real(np.trace((X[i] @ X[j] - X[j] @ X[i]) @ (X[i] @ X[j] - X[j] @ X[i])))) for i in range(3) for j in range(i + 1, 3))
        + float(np.real(3.0j * mu_M * np.trace(X[0] @ (X[1] @ X[2] - X[2] @ X[1]))))
    )
    uxv = np.cross(u_v, v_v); uxd = np.cross(u_v, d_v); vxd = np.cross(v_v, d_v)
    S_exp = (
        2.0 * m2 * float(np.sum(s_v ** 2))
        + 2.0 * m2 * float(np.sum(u_v ** 2 + v_v ** 2))
        + 0.5 * m2 * float(np.sum(d_v ** 2))
        + 4.0 * float(np.sum(uxv ** 2)) + float(np.sum(uxd ** 2)) + float(np.sum(vxd ** 2))
        + 6.0 * mu_M * float(np.dot(uxv, d_v))
    )
    err_exp = abs(S_dir - S_exp)
    assert err_exp < 1e-12

    alpha_s = 3.0 * Omega / 8.0
    J_s = [0.5 * SX, 0.5 * SY, 0.5 * SZ]
    X_s = [alpha_s * Ji for Ji in J_s]
    S_sad = (
        m2 * sum(float(np.real(np.trace(Xi @ Xi))) for Xi in X_s)
        - 0.5 * sum(float(np.real(np.trace((X_s[i] @ X_s[j] - X_s[j] @ X_s[i]) @ (X_s[i] @ X_s[j] - X_s[j] @ X_s[i])))) for i in range(3) for j in range(i + 1, 3))
        + float(np.real(3.0j * mu_M * np.trace(X_s[0] @ (X_s[1] @ X_s[2] - X_s[2] @ X_s[1]))))
    )
    S_sad_analytic = -(27.0 / 16384.0) * (Omega ** 4)
    assert abs(S_sad - S_sad_analytic) < 1e-12
    return err_exp, S_sad


def eval_hl_bochner_kernel_3d(Omega, p_grid, nr=44, nt=16, n_alpha=12, m2_override=None):
    m2 = (3.0 * (Omega ** 2) / 64.0) if m2_override is None else m2_override
    mu_M = Omega / 3.0
    var_s = 1.0 / (4.0 * m2)

    xr, wr = np.polynomial.legendre.leggauss(nr)
    L_scale = max(1.2, 0.45 * Omega + 0.8) / math.sqrt(max(m2, 0.05)) ** 0.25
    u_ang = 0.25 * math.pi * (xr + 1.0)
    du_ang = 0.25 * math.pi * wr
    r = L_scale * np.tan(u_ang)
    dr = L_scale * du_ang / (np.cos(u_ang) ** 2)

    xt, wt_t = np.polynomial.legendre.leggauss(nt)
    theta = 0.25 * math.pi * (xt + 1.0)
    dtheta = 0.25 * math.pi * wt_t
    sin_t = np.sin(theta)
    sin2 = sin_t ** 2

    iu, iv = np.triu_indices(nr)
    mult_uv = np.where(iu == iv, 1.0, 2.0)
    RU = r[iu, None]; RV = r[iv, None]
    DRU = dr[iu, None]; DRV = dr[iv, None]
    MULT = mult_uv[:, None]
    ST = sin_t[None, :]; S2 = sin2[None, :]
    RU2 = RU * RU; RV2 = RV * RV
    R_sum2 = RU2 + RV2

    B_zz = 2.0 * R_sum2
    h_z = (6.0 * mu_M) * RU * RV * ST
    mu_z_B = h_z / B_zz
    S_off = 2.0 * m2 * R_sum2 + 4.0 * (RU2 * RV2 * S2)
    log_w_boch = -S_off + 0.5 * h_z * mu_z_B
    log_w_boch -= np.max(log_w_boch)
    jac_boch = MULT * (DRU * RU) * (DRV * RV) * dtheta[None, :] / np.sqrt(R_sum2)
    W_boch = jac_boch * np.exp(np.clip(log_w_boch, -700.0, 0.0))
    W_boch /= float(np.sum(W_boch))

    act = W_boch > 1e-13 * float(np.max(W_boch))
    W_a = W_boch[act]
    R_sum2_a = np.broadcast_to(R_sum2, W_boch.shape)[act]
    RU2_RV2_S2_a = (RU2 * RV2 * S2)[act]
    mu_z_a = mu_z_B[act]
    inv_B_zz_a = 1.0 / (2.0 * R_sum2_a)

    disc_B = np.sqrt(np.maximum(R_sum2_a ** 2 - 4.0 * RU2_RV2_S2_a, 0.0))
    lam_p = R_sum2_a + disc_B
    lam_m = np.maximum(4.0 * RU2_RV2_S2_a / lam_p, 1e-30)
    inv_lam_p = 1.0 / lam_p
    inv_lam_m = 1.0 / lam_m
    inv_diff_lam = inv_lam_m - inv_lam_p

    xa, wa = np.polynomial.legendre.leggauss(n_alpha)
    ca = 0.5 * (xa + 1.0)
    wa_pos = 0.5 * wa
    ca2 = ca ** 2
    sa2 = 1.0 - ca2

    K_hat = np.empty(len(p_grid), dtype=float)
    for ip, p in enumerate(p_grid):
        if p == 0.0:
            K_hat[ip] = 1.0
            continue
        p2 = p * p
        acc = 0.0
        for ia in range(n_alpha):
            b_arg = 0.25 * p2 * sa2[ia] * inv_diff_lam
            exp_arg = 0.5 * p2 * (sa2[ia] * inv_lam_p + ca2[ia] * inv_B_zz_a)
            ang_fac = np.exp(-np.clip(exp_arg, 0.0, 700.0)) * i0e(b_arg) * np.cos(p * ca[ia] * mu_z_a)
            acc += wa_pos[ia] * float(np.dot(W_a, ang_fac))
        K_hat[ip] = acc

    a_zz = m2 + B_zz
    disc_full = np.sqrt(np.maximum(R_sum2 ** 2 - 4.0 * RU2 * RV2 * S2, 0.0))
    ev1_A = m2 + R_sum2 + disc_full
    ev2_A = m2 + (4.0 * RU2 * RV2 * S2) / (R_sum2 + disc_full)
    det_A = ev1_A * ev2_A * a_zz
    tr_Ainv = 1.0 / ev1_A + 1.0 / ev2_A + 1.0 / a_zz
    tr_S2 = 1.0 / (ev1_A ** 2) + 1.0 / (ev2_A ** 2) + 1.0 / (a_zz ** 2)
    mu_z_A = h_z / a_zz
    log_w_A = -0.5 * np.log(det_A) - S_off + 0.5 * h_z * mu_z_A
    log_w_A -= np.max(log_w_A)
    jac_A = MULT * (DRU * RU2) * (DRV * RV2) * (dtheta * sin_t)[None, :]
    W_A = jac_A * np.exp(np.clip(log_w_A, -700.0, 0.0))
    W_A /= float(np.sum(W_A))

    mu2 = mu_z_A ** 2
    ED2 = float(np.sum(W_A * (tr_Ainv + mu2)))
    ED4 = float(np.sum(W_A * (mu2 ** 2 + 2.0 * mu2 * tr_Ainv + 4.0 * mu2 / a_zz + tr_Ainv ** 2 + 2.0 * tr_S2)))
    ED1_2 = ED2 / 3.0; ED1_4 = 0.2 * ED4
    G11 = var_s - 0.25 * ED1_2
    ea1_2 = var_s + 0.25 * ED1_2
    ea_norm2 = 3.0 * var_s + 0.25 * ED2
    eb12_a12 = 3.0 * (var_s ** 2) - 0.5 * var_s * ED1_2 + 0.0625 * ED1_4
    ebnorm2_anorm2 = 15.0 * (var_s ** 2) + 0.5 * var_s * ED2 + 0.0625 * ED4
    G4_p = np.array([
        [1.0, 0.0, ea1_2, ea_norm2],
        [0.0, G11, 0.0, 0.0],
        [ea1_2, 0.0, eb12_a12, ebnorm2_anorm2 / 3.0],
        [ea_norm2, 0.0, ebnorm2_anorm2 / 3.0, ebnorm2_anorm2],
    ])
    min_eig_G4 = float(np.min(eigh(G4_p, eigvals_only=True)))

    return {
        "Omega": Omega, "m_X_sq": m2, "mu_Myers": mu_M,
        "min_K_hat": float(np.min(K_hat)),
        "p_at_min_K_hat": float(p_grid[int(np.argmin(K_hat))]),
        "G11_b1_a1": G11,
        "G4_theta_plus_min_eig": min_eig_G4,
        "cov_norm_b2_a2": ebnorm2_anorm2 - ea_norm2 ** 2,
    }


def _build_hl_bochner_weights(Omega, nr=44, nt=16, n_alpha=12, m2_override=None):
    """Build reusable 3D quadrature arrays for continuous-p minimization of K_hat(p, Omega)."""
    m2 = (3.0 * (Omega ** 2) / 64.0) if m2_override is None else m2_override
    mu_M = Omega / 3.0
    xr, wr = np.polynomial.legendre.leggauss(nr)
    L_scale = max(1.2, 0.45 * Omega + 0.8) / math.sqrt(max(m2, 0.05)) ** 0.25
    u_ang = 0.25 * math.pi * (xr + 1.0)
    du_ang = 0.25 * math.pi * wr
    r = L_scale * np.tan(u_ang)
    dr = L_scale * du_ang / (np.cos(u_ang) ** 2)

    xt, wt_t = np.polynomial.legendre.leggauss(nt)
    theta = 0.25 * math.pi * (xt + 1.0)
    dtheta = 0.25 * math.pi * wt_t
    sin_t = np.sin(theta)
    sin2 = sin_t ** 2

    iu, iv = np.triu_indices(nr)
    mult_uv = np.where(iu == iv, 1.0, 2.0)
    RU = r[iu, None]; RV = r[iv, None]
    DRU = dr[iu, None]; DRV = dr[iv, None]
    MULT = mult_uv[:, None]
    ST = sin_t[None, :]; S2 = sin2[None, :]
    RU2 = RU * RU; RV2 = RV * RV
    R_sum2 = RU2 + RV2

    B_zz = 2.0 * R_sum2
    h_z = (6.0 * mu_M) * RU * RV * ST
    mu_z_B = h_z / B_zz
    S_off = 2.0 * m2 * R_sum2 + 4.0 * (RU2 * RV2 * S2)
    log_w_boch = -S_off + 0.5 * h_z * mu_z_B
    log_w_boch -= np.max(log_w_boch)
    jac_boch = MULT * (DRU * RU) * (DRV * RV) * dtheta[None, :] / np.sqrt(R_sum2)
    W_boch = jac_boch * np.exp(np.clip(log_w_boch, -700.0, 0.0))
    W_boch /= float(np.sum(W_boch))

    act = W_boch > 1e-13 * float(np.max(W_boch))
    W_a = W_boch[act]
    R_sum2_a = np.broadcast_to(R_sum2, W_boch.shape)[act]
    RU2_RV2_S2_a = (RU2 * RV2 * S2)[act]
    mu_z_a = mu_z_B[act]
    inv_B_zz_a = 1.0 / (2.0 * R_sum2_a)

    disc_B = np.sqrt(np.maximum(R_sum2_a ** 2 - 4.0 * RU2_RV2_S2_a, 0.0))
    lam_p = R_sum2_a + disc_B
    lam_m = np.maximum(4.0 * RU2_RV2_S2_a / lam_p, 1e-30)
    inv_lam_p = 1.0 / lam_p
    inv_diff_lam = (1.0 / lam_m) - inv_lam_p

    xa, wa = np.polynomial.legendre.leggauss(n_alpha)
    ca = 0.5 * (xa + 1.0)
    wa_pos = 0.5 * wa
    ca2 = ca ** 2
    sa2 = 1.0 - ca2

    def eval_single_p(p_val):
        if p_val == 0.0:
            return 1.0
        p2 = p_val * p_val
        acc = 0.0
        for ia in range(n_alpha):
            b_arg = 0.25 * p2 * sa2[ia] * inv_diff_lam
            exp_arg = 0.5 * p2 * (sa2[ia] * inv_lam_p + ca2[ia] * inv_B_zz_a)
            ang_fac = np.exp(-np.clip(exp_arg, 0.0, 700.0)) * i0e(b_arg) * np.cos(p_val * ca[ia] * mu_z_a)
            acc += wa_pos[ia] * float(np.dot(W_a, ang_fac))
        return float(acc)

    return eval_single_p


def eval_hl_bochner_min_K_continuous_p(Omega, nr=52, nt=20, n_alpha=14, p_lo=2.5, p_hi=4.3):
    eval_p = _build_hl_bochner_weights(Omega, nr=nr, nt=nt, n_alpha=n_alpha)
    res_p = minimize_scalar(eval_p, bounds=(p_lo, p_hi), method="bounded", options={"xatol": 1e-5})
    return float(res_p.fun), float(res_p.x), eval_p


def _run_batched_uN_polar_ikkt_hmc(N=3, kappa_M=2.0, mu=1.0, g=1.0, n_chains=64, n_therm=250, n_meas_per_chain=400, n_leap=10, eps=0.09, seed=20261204, return_chain_grams=False):
    """
    Deterministic vectorized multi-chain HMC for U(N) Euclidean Polar IKKT (SO(3) x SO(1)),
    measuring BOTH matrix-block OS Gram matrices (Theta_+, Theta_-) AND the gauge-invariant
    positive-half-line X_3 eigenvalue-cut OS Gram matrix [1, Tr max(X_3,0), Tr max(X_3,0)^2]
    with exact leave-one-chain-out jackknife errors!
    """
    rng = np.random.default_rng(seed)
    m2_so3 = 1.5 * mu * mu
    m2_x3 = 0.5 * mu * mu
    g2_inv = 1.0 / (g * g)
    c_so3 = 2.0 * g2_inv * m2_so3
    c_x3 = 2.0 * g2_inv * m2_x3
    fac_m = 3.0j * kappa_M * mu * g2_inv
    B = n_chains

    def action_and_grad(X):
        X0, X1, X2, X3 = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
        tr_sq = np.real(np.einsum("baij,baji->ba", X, X))
        S = g2_inv * (m2_so3 * (tr_sq[:, 0] + tr_sq[:, 1] + tr_sq[:, 2]) + m2_x3 * tr_sq[:, 3])
        G = np.empty_like(X)
        G[:, 0] = c_so3 * X0
        G[:, 1] = c_so3 * X1
        G[:, 2] = c_so3 * X2
        G[:, 3] = c_x3 * X3
        for i in range(4):
            Xi = X[:, i]
            for j in range(i + 1, 4):
                Xj = X[:, j]
                C = Xi @ Xj - Xj @ Xi
                S = S - 0.5 * g2_inv * np.real(np.einsum("bij,bji->b", C, C))
                G[:, i] -= g2_inv * (Xj @ C - C @ Xj)
                G[:, j] += g2_inv * (Xi @ C - C @ Xi)
        if abs(kappa_M) > 1e-15:
            c12_m = X1 @ X2 - X2 @ X1
            S = S + np.real(fac_m * np.einsum("bij,bji->b", X0, c12_m))
            G[:, 0] += fac_m * c12_m
            G[:, 1] += fac_m * (X2 @ X0 - X0 @ X2)
            G[:, 2] += fac_m * (X0 @ X1 - X1 @ X0)
        G = 0.5 * (G + np.conj(np.swapaxes(G, -1, -2)))
        return S, G

    triu_i, triu_j = np.triu_indices(N, k=1)
    n_off = len(triu_i)
    inv_rt2 = 1.0 / math.sqrt(2.0)

    def sample_P():
        P = np.zeros((B, 4, N, N), dtype=complex)
        diag = rng.standard_normal((B, 4, N))
        for k in range(N):
            P[:, :, k, k] = diag[:, :, k]
        off = inv_rt2 * (rng.standard_normal((B, 4, n_off)) + 1j * rng.standard_normal((B, 4, n_off)))
        P[:, :, triu_i, triu_j] = off
        P[:, :, triu_j, triu_i] = off.conj()
        return P

    X = 0.2 * sample_P()
    _, G0 = action_and_grad(X)
    V = sample_P()
    Sp, _ = action_and_grad(X + 1e-6 * V)
    Sm, _ = action_and_grad(X - 1e-6 * V)
    fd = (Sp - Sm) / 2e-6
    an = np.real(np.einsum("baij,baji->b", G0, V))
    grad_err = float(np.max(np.abs(fd - an) / np.maximum(np.abs(fd), 1.0)))
    assert grad_err < 1e-9

    S_cur, G_cur = action_and_grad(X)
    n_acc = 0
    Gp_ch = np.zeros((B, 5, 5))
    Gm_ch = np.zeros((B, 5, 5))
    Ge_ch = np.zeros((B, 3, 3))
    Gm_half1 = np.zeros((5, 5))
    Gm_half2 = np.zeros((5, 5))
    r2_sum = 0.0
    ones_B = np.ones(B)
    half_m = n_meas_per_chain // 2

    for step in range(n_therm + n_meas_per_chain):
        P = sample_P()
        H_old = S_cur + 0.5 * np.real(np.einsum("baij,baij->b", P, np.conj(P)))
        X_n = X.copy()
        P_n = P - 0.5 * eps * G_cur
        for l_step in range(n_leap):
            X_n += eps * P_n
            S_n, G_n = action_and_grad(X_n)
            if l_step < n_leap - 1:
                P_n -= eps * G_n
            else:
                P_n -= 0.5 * eps * G_n
        H_new = S_n + 0.5 * np.real(np.einsum("baij,baij->b", P_n, np.conj(P_n)))
        dH = H_new - H_old
        acc = (dH <= 0.0) | (rng.random(B) < np.exp(-np.minimum(dH, 500.0)))
        X = np.where(acc[:, None, None, None], X_n, X)
        S_cur = np.where(acc, S_n, S_cur)
        G_cur = np.where(acc[:, None, None, None], G_n, G_cur)
        if step >= n_therm:
            m_idx = step - n_therm
            n_acc += int(np.sum(acc))
            # Gauge-invariant positive-half-line X_3 eigenvalue-cut Gram matrix
            ev3 = np.linalg.eigvalsh(X[:, 3])  # shape (B, N)
            ep1 = np.sum(np.maximum(ev3, 0.0), axis=1)
            ep2 = np.sum(np.maximum(ev3, 0.0) ** 2, axis=1)
            em1 = np.sum(np.maximum(-ev3, 0.0), axis=1)
            em2 = np.sum(np.maximum(-ev3, 0.0) ** 2, axis=1)
            Oe_p = np.stack([ones_B, ep1, ep2], axis=1)
            Oe_m = np.stack([ones_B, em1, em2], axis=1)
            Ge_ch += 0.5 * (Oe_m[:, :, None] * Oe_p[:, None, :] + Oe_p[:, :, None] * Oe_m[:, None, :])

            xp3 = X[:, 3, 0, 0].real
            xm3 = X[:, 3, N - 1, N - 1].real
            sp = X[:, :3, 0, 0].real
            sm = X[:, :3, N - 1, N - 1].real
            r2p = np.sum(sp * sp, axis=1)
            r2m = np.sum(sm * sm, axis=1)
            r2_sum += float(np.sum(np.real(np.einsum("baij,baij->b", X[:, :3], np.conj(X[:, :3])))))
            step_Gm = np.zeros((5, 5))
            for a in range(3):
                Op = np.stack([ones_B, sp[:, a], xp3, sp[:, a] ** 2, r2p], axis=1)
                Om_p = np.stack([ones_B, sm[:, a], xm3, sm[:, a] ** 2, r2m], axis=1)
                Om_m = np.stack([ones_B, -sm[:, a], xm3, sm[:, a] ** 2, r2m], axis=1)
                Gp_ch += 0.5 * (Om_p[:, :, None] * Op[:, None, :] + Op[:, :, None] * Om_p[:, None, :])
                gm_a = 0.5 * (Om_m[:, :, None] * Op[:, None, :] + Op[:, :, None] * Om_m[:, None, :])
                Gm_ch += gm_a
                step_Gm += np.mean(gm_a, axis=0)
            if m_idx < half_m:
                Gm_half1 += step_Gm / 3.0
            else:
                Gm_half2 += step_Gm / 3.0

    Ge_ch /= float(n_meas_per_chain)
    Gp_ch /= (3.0 * n_meas_per_chain)
    Gm_ch /= (3.0 * n_meas_per_chain)
    Ge_tot = np.mean(Ge_ch, axis=0)
    Gp_tot = np.mean(Gp_ch, axis=0)
    Gm_tot = np.mean(Gm_ch, axis=0)
    Gm_half1 /= float(half_m)
    Gm_half2 /= float(n_meas_per_chain - half_m)

    jke = np.empty(B); jkp = np.empty(B); jkm = np.empty(B)
    for b in range(B):
        Geb = (B * Ge_tot - Ge_ch[b]) / (B - 1.0)
        Gpb = (B * Gp_tot - Gp_ch[b]) / (B - 1.0)
        Gmb = (B * Gm_tot - Gm_ch[b]) / (B - 1.0)
        jke[b] = float(np.min(eigh(Geb, eigvals_only=True)))
        jkp[b] = float(np.min(eigh(Gpb, eigvals_only=True)))
        jkm[b] = float(np.min(eigh(Gmb, eigvals_only=True)))
    err_e = float(math.sqrt((B - 1.0) / B * float(np.sum((jke - np.mean(jke)) ** 2))))
    err_p = float(math.sqrt((B - 1.0) / B * float(np.sum((jkp - np.mean(jkp)) ** 2))))
    err_m = float(math.sqrt((B - 1.0) / B * float(np.sum((jkm - np.mean(jkm)) ** 2))))
    eigs_e = eigh(Ge_tot, eigvals_only=True)
    eigs_p, vecs_p = eigh(Gp_tot)
    eigs_m, vecs_m = eigh(Gm_tot)
    # Index 1 is the odd SO(3)-parity basis function X_{00}^a; indices {0,2,3,4} are even parity!
    vp_min = vecs_p[:, 0]
    vm_min = vecs_m[:, 0]
    odd_w_p = float(vp_min[1] ** 2)
    odd_w_m = float(vm_min[1] ** 2)
    even_w_m = float(1.0 - odd_w_m)
    kappa_M_HL = (4.0 * math.sqrt(2.0)) / 3.0
    out_hmc = {
        "N": N, "seed": seed, "kappa_M": kappa_M,
        "action_params": {
            "m2_so3": m2_so3, "m2_x3": m2_x3, "mu": mu, "g": g, "kappa_M": kappa_M,
            "kappa_M_HL_exact_4sqrt2_over_3": kappa_M_HL,
            "kappa_M_rel_offset_vs_HL_pct": 100.0 * (kappa_M - kappa_M_HL) / kappa_M_HL,
        },
        "n_chains": B, "n_therm": n_therm, "n_meas_total": B * n_meas_per_chain,
        "grad_check_rel_err": grad_err,
        "acceptance_rate": n_acc / float(B * n_meas_per_chain),
        "so3_radius_sq_mean": r2_sum / float(B * n_meas_per_chain),
        "eigcut_halfline_min_eig": float(np.min(eigs_e)),
        "eigcut_halfline_jk_err": err_e,
        "block_G11_00_NN": float(Gp_tot[1, 1]),
        "block_Gm11_00_NN": float(Gm_tot[1, 1]),
        "block_theta_plus_min_eig": float(np.min(eigs_p)),
        "block_theta_plus_jk_err": err_p,
        "theta_plus_min_eigvec_odd_weight": odd_w_p,
        "block_theta_minus_min_eig": float(np.min(eigs_m)),
        "block_theta_minus_jk_err": err_m,
        "theta_minus_min_eigvec": [float(x) for x in vm_min],
        "theta_minus_min_eigvec_odd_weight": odd_w_m,
        "theta_minus_min_eigvec_even_weight": even_w_m,
        "theta_minus_min_eig_parity": "odd" if odd_w_m > 0.5 else "even",
        "stationarity_half1_vs_half2_theta_minus": [
            float(np.min(eigh(Gm_half1, eigvals_only=True))),
            float(np.min(eigh(Gm_half2, eigvals_only=True))),
        ],
    }
    if return_chain_grams:
        out_hmc["_chain_grams"] = {
            "eigcut": (Ge_ch, Ge_tot),
            "theta_plus": (Gp_ch, Gp_tot),
            "theta_minus": (Gm_ch, Gm_tot),
        }
    return out_hmc


def audit_euclidean_polar_ikkt():
    exp_err, sad_val = _verify_hl_action_and_saddle(2.0)

    # Positive control at Omega = 0 (pure massive YM m_X^2 = 0.25 -> K_hat > 0 everywhere)
    p_grid = np.concatenate([np.linspace(0.0, 4.0, 21, endpoint=False), np.linspace(4.0, 12.0, 20)])
    ctrl_om0 = eval_hl_bochner_kernel_3d(0.0, p_grid, nr=40, nt=14, m2_override=0.25)
    assert ctrl_om0["min_K_hat"] > 0.0 and ctrl_om0["G4_theta_plus_min_eig"] > 0.0

    scan_omegas = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0]
    p_scan = np.concatenate([
        np.linspace(0.0, 2.0, 13, endpoint=False),
        np.linspace(2.0, 5.5, 29, endpoint=False),
        np.linspace(5.5, 18.0, 13),
    ])
    scan_rows = []
    for om in scan_omegas:
        r_om = eval_hl_bochner_kernel_3d(om, p_scan, nr=46, nt=18, n_alpha=12)
        scan_rows.append({
            "Omega": om, "m_X_sq": r_om["m_X_sq"], "mu_Myers": r_om["mu_Myers"],
            "min_K_hat": r_om["min_K_hat"], "p_at_min_K_hat": r_om["p_at_min_K_hat"],
            "bochner_OS_violated": bool(r_om["min_K_hat"] < -1e-7),
            "G11_b1_a1": r_om["G11_b1_a1"],
            "G4_theta_plus_min_eig": r_om["G4_theta_plus_min_eig"],
            "cov_norm_b2_a2": r_om["cov_norm_b2_a2"],
        })

    # Large-p positivity verification at Omega = 2.5 up to p = 80
    p_large = np.concatenate([np.linspace(0.0, 12.0, 25, endpoint=False), np.linspace(12.0, 80.0, 35)])
    r_om25_large_p = eval_hl_bochner_kernel_3d(2.5, p_large, nr=48, nt=18, n_alpha=12)
    assert r_om25_large_p["min_K_hat"] > 0.0

    # Exact Bochner critical threshold Omega_c with continuous p in [2.5, 4.3] minimization
    # across THREE quadrature grids: (52,20,14), (66,26,18), (78,32,24)
    bracket_lo, bracket_hi = None, None
    for idx in range(len(scan_rows) - 1):
        if scan_rows[idx]["min_K_hat"] >= 0.0 and scan_rows[idx + 1]["min_K_hat"] < 0.0:
            bracket_lo = scan_rows[idx]["Omega"]
            bracket_hi = scan_rows[idx + 1]["Omega"]
            break
    assert bracket_lo is not None

    bochner_multigrid_rows = []
    for nr_g, nt_g, na_g in [(52, 20, 14), (66, 26, 18), (78, 32, 24)]:
        om_c_g = float(brentq(
            lambda om: eval_hl_bochner_min_K_continuous_p(om, nr=nr_g, nt=nt_g, n_alpha=na_g, p_lo=2.5, p_hi=4.3)[0],
            bracket_lo, bracket_hi, xtol=1e-5
        ))
        _, p_star_g, _ = eval_hl_bochner_min_K_continuous_p(om_c_g, nr=nr_g, nt=nt_g, n_alpha=na_g, p_lo=2.5, p_hi=4.3)
        min_k_30_g, p_min_30_g, eval_p_30 = eval_hl_bochner_min_K_continuous_p(3.0, nr=nr_g, nt=nt_g, n_alpha=na_g, p_lo=2.5, p_hi=4.3)
        k_hat_p3p5_30 = eval_p_30(3.5)
        bochner_multigrid_rows.append({
            "grid_nr_nt_nalpha": [nr_g, nt_g, na_g],
            "Omega_c_continuous_p": om_c_g,
            "p_star_at_Omega_c": p_star_g,
            "K_hat_at_p3p5_Omega3p0": k_hat_p3p5_30,
            "min_K_hat_at_Omega3p0": min_k_30_g,
            "p_min_at_Omega3p0": p_min_30_g,
        })

    om_c_vals = [r["Omega_c_continuous_p"] for r in bochner_multigrid_rows]
    k35_vals = [r["K_hat_at_p3p5_Omega3p0"] for r in bochner_multigrid_rows]
    om_c_spread = float(max(om_c_vals) - min(om_c_vals))
    k35_spread = float(max(k35_vals) - min(k35_vals))
    assert om_c_spread < 5e-3 and k35_spread < 5e-5

    Omega_c_bochner_exact = bochner_multigrid_rows[-1]["Omega_c_continuous_p"]
    Omega_c_strict_1e4 = float(brentq(
        lambda om: eval_hl_bochner_min_K_continuous_p(om, nr=66, nt=26, n_alpha=18, p_lo=2.5, p_hi=4.3)[0] + 1e-4,
        Omega_c_bochner_exact, Omega_c_bochner_exact + 0.05, xtol=1e-5
    ))

    g4_lo, g4_hi = None, None
    for idx in range(len(scan_rows) - 1):
        if scan_rows[idx]["G4_theta_plus_min_eig"] > 0.0 and scan_rows[idx + 1]["G4_theta_plus_min_eig"] < 0.0:
            g4_lo, g4_hi = scan_rows[idx]["Omega"], scan_rows[idx + 1]["Omega"]
            break
    Omega_c_G4 = float(brentq(
        lambda om: eval_hl_bochner_kernel_3d(om, np.array([0.0]), nr=38, nt=24, n_alpha=4)["G4_theta_plus_min_eig"],
        g4_lo, g4_hi, xtol=1e-4
    ))
    assert Omega_c_bochner_exact < Omega_c_strict_1e4 < Omega_c_G4

    p_fine = np.linspace(2.5, 4.4, 77)
    r_30_coarse = eval_hl_bochner_kernel_3d(3.0, p_fine, nr=54, nt=22, n_alpha=14)
    r_30_fine = eval_hl_bochner_kernel_3d(3.0, p_fine, nr=66, nt=26, n_alpha=18)
    quad_conv_err = max(
        abs(r_30_coarse["min_K_hat"] - r_30_fine["min_K_hat"]),
        abs(r_30_coarse["G4_theta_plus_min_eig"] - r_30_fine["G4_theta_plus_min_eig"]),
    )
    assert quad_conv_err < 3e-5 and r_30_fine["min_K_hat"] < -0.004
    row_om4 = [r for r in scan_rows if abs(r["Omega"] - 4.0) < 1e-9][0]
    row_om5 = [r for r in scan_rows if abs(r["Omega"] - 5.0) < 1e-9][0]
    assert row_om4["min_K_hat"] < -0.04 and row_om4["G4_theta_plus_min_eig"] < -0.02
    assert row_om5["min_K_hat"] < -0.10 and row_om5["G11_b1_a1"] < -0.05

    # Batched N=2 (kappa_M = 0.0 and 2.0) + High-statistics 2-seed x 64-chain N=3 (kappa_M = 0.0 and 2.0)
    # Distinct independent RNG seeds assigned to EVERY HMC ensemble so kappa_M=0 and kappa_M=2 are 100% seed-independent!
    n2_k0 = _run_batched_uN_polar_ikkt_hmc(2, 0.0, mu=1.0, g=1.0, n_chains=32, n_therm=200, n_meas_per_chain=200, n_leap=10, eps=0.14, seed=20261201)
    n2_k2 = _run_batched_uN_polar_ikkt_hmc(2, 2.0, mu=1.0, g=1.0, n_chains=32, n_therm=200, n_meas_per_chain=200, n_leap=10, eps=0.11, seed=20261202)
    assert n2_k0["eigcut_halfline_min_eig"] < -0.1 and n2_k0["block_theta_plus_min_eig"] > 0.0
    assert n2_k2["eigcut_halfline_min_eig"] < -0.1 and n2_k2["block_theta_plus_min_eig"] < -0.2 and n2_k2["block_theta_minus_min_eig"] < -0.04

    n3_k0 = _run_batched_uN_polar_ikkt_hmc(3, 0.0, mu=1.0, g=1.0, n_chains=32, n_therm=200, n_meas_per_chain=200, n_leap=10, eps=0.13, seed=20261203, return_chain_grams=True)
    cg_k0 = n3_k0.pop("_chain_grams")
    assert n3_k0["eigcut_halfline_min_eig"] < -0.1

    # Stratified leave-one-chain-out jackknife for T(A, B) = 0.5 * (v_A^T G_B v_A + v_B^T G_A v_B),
    # re-estimating the minimum eigenvector direction v_{A,-i} or v_{B,-j} whenever a chain is omitted.
    # Also records the fixed-direction validation-side jackknife SE for transparent comparison.
    def _stratified_cv_rayleigh_jk(Gch_A, Gch_B, label_A="halfA", label_B="halfB"):
        nA = len(Gch_A)
        nB = len(Gch_B)
        GA = np.mean(Gch_A, axis=0)
        GB = np.mean(Gch_B, axis=0)
        _, vecA = eigh(GA)
        _, vecB = eigh(GB)
        vA = vecA[:, 0]
        vB = vecB[:, 0]
        q_AB = np.einsum("i,bij,j->b", vA, Gch_B, vA)
        q_BA = np.einsum("i,bij,j->b", vB, Gch_A, vB)
        m_AB = float(np.mean(q_AB))
        m_BA = float(np.mean(q_BA))
        jk_AB_fix = np.array([(nB * m_AB - q_AB[b]) / (nB - 1.0) for b in range(nB)])
        jk_BA_fix = np.array([(nA * m_BA - q_BA[b]) / (nA - 1.0) for b in range(nA)])
        se_AB_fix = float(math.sqrt((nB - 1.0) / nB * float(np.sum((jk_AB_fix - np.mean(jk_AB_fix)) ** 2))))
        se_BA_fix = float(math.sqrt((nA - 1.0) / nA * float(np.sum((jk_BA_fix - np.mean(jk_BA_fix)) ** 2))))
        cv_mean = 0.5 * (m_AB + m_BA)
        cv_se_fix = 0.5 * math.sqrt(se_AB_fix ** 2 + se_BA_fix ** 2)

        # Full procedure stratified leave-one-chain-out jackknife (direction re-estimated on every LOO stratum)
        T_A = np.empty(nA, dtype=float)
        for i in range(nA):
            GA_mi = (nA * GA - Gch_A[i]) / (nA - 1.0)
            _, vecA_mi = eigh(GA_mi)
            vA_mi = vecA_mi[:, 0]
            T_A[i] = 0.5 * (float(vA_mi @ GB @ vA_mi) + float(vB @ GA_mi @ vB))
        T_B = np.empty(nB, dtype=float)
        for j in range(nB):
            GB_mj = (nB * GB - Gch_B[j]) / (nB - 1.0)
            _, vecB_mj = eigh(GB_mj)
            vB_mj = vecB_mj[:, 0]
            T_B[j] = 0.5 * (float(vA @ GB_mj @ vA) + float(vB_mj @ GA @ vB_mj))
        var_A = (nA - 1.0) / nA * float(np.sum((T_A - np.mean(T_A)) ** 2))
        var_B = (nB - 1.0) / nB * float(np.sum((T_B - np.mean(T_B)) ** 2))
        cv_se_full = float(math.sqrt(var_A + var_B))
        return {
            f"{label_A}_on_{label_B}_mean": m_AB,
            f"{label_A}_on_{label_B}_jk_se_fixed_direction": se_AB_fix,
            f"{label_B}_on_{label_A}_mean": m_BA,
            f"{label_B}_on_{label_A}_jk_se_fixed_direction": se_BA_fix,
            "cv_rayleigh_mean": cv_mean,
            "cv_rayleigh_se": cv_se_full,
            "cv_rayleigh_se_fixed_direction": cv_se_fix,
            "cv_rayleigh_ratio_est_over_se": abs(cv_mean) / max(cv_se_full, 1e-12),
        }

    # 16+16 split-half cross-validated Rayleigh quotient for kappa_M = 0.0 baseline
    # (Rayleigh-Ritz conservative upper bound in expectation: E[v_A^T G_B v_A | A] = v_A^T G_true v_A >= lambda_min(G_true))
    n3_k0_cv = {}
    for obs_key in ["eigcut", "theta_plus", "theta_minus"]:
        Gch_0, _ = cg_k0[obs_key]
        h_c = len(Gch_0) // 2
        n3_k0_cv[obs_key] = _stratified_cv_rayleigh_jk(Gch_0[:h_c], Gch_0[h_c:], label_A="halfA", label_B="halfB")
    n3_k0["cross_validated_rayleigh_quotient"] = n3_k0_cv

    hmc_s1 = _run_batched_uN_polar_ikkt_hmc(3, 2.0, mu=1.0, g=1.0, n_chains=64, n_therm=250, n_meas_per_chain=400, n_leap=10, eps=0.09, seed=20261204, return_chain_grams=True)
    hmc_s2 = _run_batched_uN_polar_ikkt_hmc(3, 2.0, mu=1.0, g=1.0, n_chains=64, n_therm=250, n_meas_per_chain=400, n_leap=10, eps=0.09, seed=77771204, return_chain_grams=True)
    assert len({n2_k0["seed"], n2_k2["seed"], n3_k0["seed"], hmc_s1["seed"], hmc_s2["seed"]}) == 5
    cg_A = hmc_s1.pop("_chain_grams")
    cg_B = hmc_s2.pop("_chain_grams")

    # Seed-A / Seed-B cross-validated Rayleigh quotient (conservative Rayleigh-Ritz upper bound in expectation:
    # E[v_A^T G_B v_A | A] = v_A^T G_true v_A >= lambda_min(G_true), eliminating downward concave Jensen bias!)
    cv_rayleigh = {}
    for obs_key in ["eigcut", "theta_plus", "theta_minus"]:
        Gch_A, _ = cg_A[obs_key]
        Gch_B, _ = cg_B[obs_key]
        entry = _stratified_cv_rayleigh_jk(Gch_A, Gch_B, label_A="vA", label_B="vB")
        entry["cv_rayleigh_z_score"] = entry["cv_rayleigh_ratio_est_over_se"]
        entry["cv_rayleigh_z_score_fixed_direction"] = abs(entry["cv_rayleigh_mean"]) / max(entry["cv_rayleigh_se_fixed_direction"], 1e-12)
        cv_rayleigh[obs_key] = entry

    eig3_mean = 0.5 * (hmc_s1["eigcut_halfline_min_eig"] + hmc_s2["eigcut_halfline_min_eig"])
    eig3_err = 0.5 * math.sqrt(hmc_s1["eigcut_halfline_jk_err"] ** 2 + hmc_s2["eigcut_halfline_jk_err"] ** 2)
    thp_mean = 0.5 * (hmc_s1["block_theta_plus_min_eig"] + hmc_s2["block_theta_plus_min_eig"])
    thp_err = 0.5 * math.sqrt(hmc_s1["block_theta_plus_jk_err"] ** 2 + hmc_s2["block_theta_plus_jk_err"] ** 2)
    thm_mean = 0.5 * (hmc_s1["block_theta_minus_min_eig"] + hmc_s2["block_theta_minus_min_eig"])
    thm_err = 0.5 * math.sqrt(hmc_s1["block_theta_minus_jk_err"] ** 2 + hmc_s2["block_theta_minus_jk_err"] ** 2)
    thp_z = abs(thp_mean) / max(thp_err, 1e-12)
    thm_z = abs(thm_mean) / max(thm_err, 1e-12)

    # Explicit Myers shift Delta lambda_min = lambda_min(kappa_M=2.0) - lambda_min(kappa_M=0.0):
    # compares pooled-vs-pooled AND cross-validated Rayleigh-quotient CV-vs-CV across independent seeds!
    def _myers_shift(val_k2, se_k2, val_k0, se_k0, cv_val_k2, cv_se_k2, cv_val_k0, cv_se_k0, cv_se_k2_fix, cv_se_k0_fix):
        d_raw = val_k2 - val_k0
        se_raw = math.sqrt(se_k2 ** 2 + se_k0 ** 2)
        d_cv = cv_val_k2 - cv_val_k0
        se_cv = math.sqrt(cv_se_k2 ** 2 + cv_se_k0 ** 2)
        se_cv_fix = math.sqrt(cv_se_k2_fix ** 2 + cv_se_k0_fix ** 2)
        return {
            "lambda_kappa0": val_k0, "se_kappa0": se_k0,
            "lambda_kappa2_pooled": val_k2, "se_kappa2_pooled": se_k2,
            "delta_lambda_pooled": d_raw, "delta_se_pooled": se_raw, "shift_z_score_pooled": abs(d_raw) / max(se_raw, 1e-12),
            "lambda_kappa0_cv_rayleigh": cv_val_k0, "se_kappa0_cv_rayleigh": cv_se_k0, "se_kappa0_cv_rayleigh_fixed_direction": cv_se_k0_fix,
            "lambda_kappa2_cv_rayleigh": cv_val_k2, "se_kappa2_cv_rayleigh": cv_se_k2, "se_kappa2_cv_rayleigh_fixed_direction": cv_se_k2_fix,
            "delta_lambda_cv_rayleigh": d_cv, "delta_se_cv_rayleigh": se_cv, "shift_z_score_cv_rayleigh": abs(d_cv) / max(se_cv, 1e-12),
            "delta_se_cv_rayleigh_fixed_direction": se_cv_fix, "shift_z_score_cv_rayleigh_fixed_direction": abs(d_cv) / max(se_cv_fix, 1e-12),
        }

    myers_shift_summary = {
        "eigcut": _myers_shift(
            eig3_mean, eig3_err, n3_k0["eigcut_halfline_min_eig"], n3_k0["eigcut_halfline_jk_err"],
            cv_rayleigh["eigcut"]["cv_rayleigh_mean"], cv_rayleigh["eigcut"]["cv_rayleigh_se"],
            n3_k0_cv["eigcut"]["cv_rayleigh_mean"], n3_k0_cv["eigcut"]["cv_rayleigh_se"],
            cv_rayleigh["eigcut"]["cv_rayleigh_se_fixed_direction"], n3_k0_cv["eigcut"]["cv_rayleigh_se_fixed_direction"],
        ),
        "theta_plus": _myers_shift(
            thp_mean, thp_err, n3_k0["block_theta_plus_min_eig"], n3_k0["block_theta_plus_jk_err"],
            cv_rayleigh["theta_plus"]["cv_rayleigh_mean"], cv_rayleigh["theta_plus"]["cv_rayleigh_se"],
            n3_k0_cv["theta_plus"]["cv_rayleigh_mean"], n3_k0_cv["theta_plus"]["cv_rayleigh_se"],
            cv_rayleigh["theta_plus"]["cv_rayleigh_se_fixed_direction"], n3_k0_cv["theta_plus"]["cv_rayleigh_se_fixed_direction"],
        ),
        "theta_minus": _myers_shift(
            thm_mean, thm_err, n3_k0["block_theta_minus_min_eig"], n3_k0["block_theta_minus_jk_err"],
            cv_rayleigh["theta_minus"]["cv_rayleigh_mean"], cv_rayleigh["theta_minus"]["cv_rayleigh_se"],
            n3_k0_cv["theta_minus"]["cv_rayleigh_mean"], n3_k0_cv["theta_minus"]["cv_rayleigh_se"],
            cv_rayleigh["theta_minus"]["cv_rayleigh_se_fixed_direction"], n3_k0_cv["theta_minus"]["cv_rayleigh_se_fixed_direction"],
        ),
    }

    assert eig3_mean < -0.1 and cv_rayleigh["eigcut"]["cv_rayleigh_mean"] < -0.1
    assert thp_mean < -0.25 and thp_z > 40.0 and cv_rayleigh["theta_plus"]["cv_rayleigh_mean"] < -0.25 and cv_rayleigh["theta_plus"]["cv_rayleigh_z_score"] > 40.0
    assert thm_mean < -0.015 and thm_z > 4.0 and cv_rayleigh["theta_minus"]["cv_rayleigh_mean"] < -0.010 and cv_rayleigh["theta_minus"]["cv_rayleigh_z_score"] > 3.5
    assert n3_k0_cv["theta_plus"]["cv_rayleigh_se"] > n3_k0_cv["theta_plus"]["cv_rayleigh_se_fixed_direction"] > 0.0
    assert myers_shift_summary["theta_plus"]["shift_z_score_cv_rayleigh"] > 40.0
    # Verify odd-to-even parity switch of Theta_- minimum eigenvector between kappa_M=0 and kappa_M=2.0!
    assert n3_k0["block_G11_00_NN"] > 0.0 and n3_k0["theta_minus_min_eig_parity"] == "odd"
    g11_pooled_k2 = 0.5 * (hmc_s1["block_G11_00_NN"] + hmc_s2["block_G11_00_NN"])
    assert g11_pooled_k2 < -0.25 and hmc_s1["theta_minus_min_eig_parity"] == "even" and hmc_s2["theta_minus_min_eig_parity"] == "even"

    return {
        "hartnoll_liu_N2_exact_3d_bochner": {
            "action_expansion_err": exp_err,
            "saddle_action_Omega2": sad_val,
            "Omega0_positive_control_min_K_hat": ctrl_om0["min_K_hat"],
            "Omega0_positive_control_mX_sq_override": 0.25,
            "Omega0_positive_control_note": (
                "Evaluated with separate fixed mass m_X^2 = 0.25 (pure massive YM positive control, "
                "NOT the Hartnoll-Liu scaling m_X^2 = 3*Omega^2/64 which vanishes at Omega = 0)."
            ),
            "Omega2p5_large_p_up_to_80_min_K_hat": r_om25_large_p["min_K_hat"],
            "Omega_c_bochner_exact_zero": Omega_c_bochner_exact,
            "Omega_c_bochner_threshold_1e4": Omega_c_strict_1e4,
            "Omega_c_G4_polynomial_threshold": Omega_c_G4,
            "Omega_c_strictly_positive": bool(Omega_c_bochner_exact > 0.05),
            "bochner_multigrid_quadrature_sensitivity": {
                "p_minimization_interval": [2.5, 4.3],
                "grids": bochner_multigrid_rows,
                "Omega_c_quadrature_spread": om_c_spread,
                "K_hat_p3p5_Omega3p0_quadrature_spread": k35_spread,
            },
            "quad_convergence_err_at_Omega3": quad_conv_err,
            "deep_gravity_Omega3_min_K_hat": r_30_fine["min_K_hat"],
            "deep_gravity_Omega4_min_K_hat": row_om4["min_K_hat"],
            "deep_gravity_Omega5_min_K_hat": row_om5["min_K_hat"],
            "Omega_scan": scan_rows,
        },
        "N2_polar_ikkt_batched_hmc": {"kappa_0p0": n2_k0, "kappa_2p0": n2_k2},
        "N3_kappa_0p0_control_hmc": n3_k0,
        "N3_kappaM_2p0_high_stat_hmc": {
            "action_params": hmc_s1["action_params"],
            "n_chains_per_seed": 64, "n_meas_per_seed": 25600, "n_meas_total": 51200,
            "seed_A": hmc_s1, "seed_B": hmc_s2,
            "block_G11_kappa0": n3_k0["block_G11_00_NN"],
            "block_G11_kappa2_pooled": g11_pooled_k2,
            "theta_minus_parity_switch_kappa0_to_kappa2": [
                n3_k0["theta_minus_min_eig_parity"],
                hmc_s1["theta_minus_min_eig_parity"],
            ],
            "eigcut_halfline_pooled_mean": eig3_mean,
            "eigcut_halfline_pooled_err": eig3_err,
            "theta_plus_pooled_mean": thp_mean, "theta_plus_pooled_err": thp_err, "theta_plus_z_score": thp_z,
            "theta_minus_pooled_mean": thm_mean, "theta_minus_pooled_err": thm_err, "theta_minus_z_score": thm_z,
            "rayleigh_ritz_conservatism_note": (
                "Held-out cross-validated Rayleigh quotient E[v_A^T G_B v_A | A] = v_A^T G_true v_A >= lambda_min(G_true) "
                "is a conservative upper bound on the true minimum eigenvalue in expectation over the held-out sample "
                "(eliminating concave min-eigenvalue downward Jensen bias; a statistically negative held-out Rayleigh quotient "
                "certifies lambda_min(G_true) < 0, whereas a positive held-out Rayleigh quotient does not prove lambda_min(G_true) > 0). "
                "Primary cv_rayleigh_se is the stratified leave-one-chain-out jackknife SE re-estimating the minimum eigenvector "
                "direction on every omitted-chain stratum (cv_rayleigh_se_fixed_direction retains the fixed-direction validation-side "
                "SE for reference), and reported z_score / sigma ratios denote |estimate| / SE."
            ),
            "cross_validated_rayleigh_quotient": cv_rayleigh,
            "myers_shift_kappa2_minus_kappa0": myers_shift_summary,
            "all_5_hmc_ensembles_seed_independent": bool(
                len({n2_k0["seed"], n2_k2["seed"], n3_k0["seed"], hmc_s1["seed"], hmc_s2["seed"]}) == 5
            ),
            "theta_minus_statistically_negative_gt_4sigma": bool(
                thm_mean < 0.0 and thm_z > 4.0
                and cv_rayleigh["theta_minus"]["cv_rayleigh_mean"] < 0.0
                and cv_rayleigh["theta_minus"]["cv_rayleigh_z_score"] > 3.5
            ),
        },
    }


# =============================================================================
# 3. Lorentzian 0D IKKT Obstructions (A_0-Riesz Singularity + Fine Bounds)
# =============================================================================
def riesz_band_projector_contour(A0, center, radius, n_pts=64):
    N = A0.shape[0]
    I_N = np.eye(N, dtype=complex)
    thetas = np.linspace(0.0, 2.0 * math.pi, n_pts, endpoint=False)
    P = np.zeros((N, N), dtype=complex)
    for th in thetas:
        z = center + radius * np.exp(1j * th)
        P += ((radius * np.exp(1j * th)) / float(n_pts)) * np.linalg.inv(z * I_N - A0)
    return P


def audit_lorentzian_ikkt_obstructions(kappa=2.0):
    rng = np.random.default_rng(20261204)
    riesz_out = {}

    for N in [3, 4]:
        if N == 3:
            eigs_base = np.array([-1.5, 0.2, 1.4])
            bands = [(-1.5, 0.5), (0.2, 0.5), (1.4, 0.5)]
        else:
            eigs_base = np.array([-1.8, -0.4, 0.6, 1.7])
            bands = [(-1.8, 0.45), (-0.4, 0.45), (0.6, 0.45), (1.7, 0.45)]
        assert float(np.mean(eigs_base ** 2)) <= kappa
        Q, _ = np.linalg.qr(rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N)))
        A0 = herm(Q @ np.diag(eigs_base) @ Q.conj().T)

        Ps = [riesz_band_projector_contour(A0, c, r) for c, r in bands]
        max_idem = max(float(np.linalg.norm(P @ P - P, ord="fro")) for P in Ps)
        max_orth = max(float(np.linalg.norm(Ps[i] @ Ps[j], ord="fro")) for i in range(len(Ps)) for j in range(len(Ps)) if i != j)
        comp_err = float(np.linalg.norm(sum(Ps) - np.eye(N, dtype=complex), ord="fro"))

        max_cov = 0.0
        for _ in range(5):
            U_g, _ = np.linalg.qr(rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N)))
            U_g /= (np.linalg.det(U_g) ** (1.0 / N))
            A0_r = herm(U_g @ A0 @ U_g.conj().T)
            for k, (c, r) in enumerate(bands):
                max_cov = max(max_cov, float(np.linalg.norm(riesz_band_projector_contour(A0_r, c, r) - U_g @ Ps[k] @ U_g.conj().T, ord="fro")))
        assert max_idem < 1e-13 and max_orth < 1e-13 and comp_err < 1e-13 and max_cov < 1e-13

        V_pert = np.zeros((N, N), dtype=complex)
        V_pert[0, 1] = V_pert[1, 0] = 1.0 / math.sqrt(2.0)
        sing_rows = []
        for Delta in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
            ev_d = np.array([+Delta, -Delta, -1.2]) if N == 3 else np.array([+Delta, -Delta, -1.1, 1.3])
            A_d = np.diag(ev_d).astype(complex)
            eps_f = 1e-3 * Delta
            ev_p, Wp = eigh(A_d + eps_f * V_pert)
            Pp = Wp[:, ev_p > 0.0] @ Wp[:, ev_p > 0.0].conj().T
            ev_m, Wm = eigh(A_d - eps_f * V_pert)
            Pm = Wm[:, ev_m > 0.0] @ Wm[:, ev_m > 0.0].conj().T
            dP_norm = float(np.linalg.norm((Pp - Pm) / (2.0 * eps_f), ord="fro"))
            sing_rows.append({"Delta": Delta, "dP_fro_norm": dP_norm, "Delta_times_dP": Delta * dP_norm, "analytic": 0.5})
        assert abs(sing_rows[-1]["Delta_times_dP"] - 0.5) < 1e-4

        riesz_out[f"N_{N}"] = {
            "max_idempotence_err": max_idem, "max_orthogonality_err": max_orth,
            "completeness_err": comp_err, "max_suN_gauge_covariance_err": max_cov,
            "level_crossing_singularity": sing_rows,
        }

    # Single-contour 0D commutativity & Fine-theorem bounds vs genuine 1D quantum sequential combs
    rng_sc = np.random.default_rng(20261204)
    out_0d = {}
    for N in [3, 4]:
        n_cfg = 4000
        O1_arr = np.zeros(n_cfg); O2_arr = np.zeros(n_cfg)
        Q_slices = np.zeros((n_cfg, 3)); CHSH_obs = np.zeros((n_cfg, 4))
        w_pos = np.zeros(n_cfg); w_osc = np.zeros(n_cfg, dtype=complex)
        for k in range(n_cfg):
            mats = [herm(rng_sc.standard_normal((N, N)) + 1j * rng_sc.standard_normal((N, N))) / math.sqrt(2.0 * N) for _ in range(4)]
            A0, A1, A2, A3 = mats
            tr0 = float(np.real(np.trace(A0 @ A0))) / N
            if tr0 > kappa:
                A0 = A0 * math.sqrt(0.95 * kappa / tr0)
            S_ts = -0.5 * sum(float(np.real(np.trace((A0 @ Ai - Ai @ A0) @ (A0 @ Ai - Ai @ A0)))) for Ai in [A1, A2, A3])
            S_ss = +0.5 * sum(
                float(np.real(np.trace((mats[i] @ mats[j] - mats[j] @ mats[i]) @ (mats[i] @ mats[j] - mats[j] @ mats[i]))))
                for i in range(1, 4) for j in range(i + 1, 4)
            )
            assert S_ts >= -1e-13 and S_ss <= 1e-13
            S_reg = 0.25 * sum(float(np.real(np.trace(M @ M))) for M in [A0, A1, A2, A3])
            w_pos[k] = math.exp(-S_reg)
            w_osc[k] = np.exp(1j * (S_ts + S_ss) - S_reg)

            _, W0 = eigh(A0)
            P_e = np.outer(W0[:, 0], W0[:, 0].conj())
            P_m = np.outer(W0[:, 1], W0[:, 1].conj())
            P_l = W0[:, 2:] @ W0[:, 2:].conj().T
            O1_arr[k] = float(np.real(np.trace(P_e @ A1 @ P_e @ A2)))
            O2_arr[k] = float(np.real(np.trace(P_l @ A1 @ P_l @ A3)))
            Q_slices[k] = [
                1.0 if float(np.real(np.trace(P_e @ A1))) >= 0.0 else -1.0,
                1.0 if float(np.real(np.trace(P_m @ A1))) >= 0.0 else -1.0,
                1.0 if float(np.real(np.trace(P_l @ A1))) >= 0.0 else -1.0,
            ]
            CHSH_obs[k] = [
                1.0 if float(np.real(np.trace(P_e @ A1))) >= 0.0 else -1.0,
                1.0 if float(np.real(np.trace(P_e @ A2))) >= 0.0 else -1.0,
                1.0 if float(np.real(np.trace(P_l @ A1))) >= 0.0 else -1.0,
                1.0 if float(np.real(np.trace(P_l @ A3))) >= 0.0 else -1.0,
            ]

        w_pos /= np.sum(w_pos)
        Z_osc = np.sum(w_osc)
        ord_pos_diff = abs(float(np.sum(w_pos * (O1_arr * O2_arr)) - np.sum(w_pos * (O2_arr * O1_arr))))
        ord_osc_diff = abs(complex(np.sum(w_osc * (O1_arr * O2_arr)) / Z_osc - np.sum(w_osc * (O2_arr * O1_arr)) / Z_osc))
        assert ord_pos_diff == 0.0 and ord_osc_diff == 0.0

        def eval_lg_chsh(Q3, C4, wts):
            c12 = float(np.sum(wts * Q3[:, 0] * Q3[:, 1]))
            c23 = float(np.sum(wts * Q3[:, 1] * Q3[:, 2]))
            c13 = float(np.sum(wts * Q3[:, 0] * Q3[:, 2]))
            lg_v = max(c12 + c23 - c13, c12 - c23 + c13, -c12 + c23 + c13, -c12 - c23 - c13)
            e00 = float(np.sum(wts * C4[:, 0] * C4[:, 2]))
            e01 = float(np.sum(wts * C4[:, 0] * C4[:, 3]))
            e10 = float(np.sum(wts * C4[:, 1] * C4[:, 2]))
            e11 = float(np.sum(wts * C4[:, 1] * C4[:, 3]))
            ch_v = max(abs(e00 + e01 + e10 - e11), abs(e00 + e01 - e10 + e11), abs(e00 - e01 + e10 + e11), abs(-e00 + e01 + e10 + e11))
            return lg_v, ch_v

        max_lg, max_chsh = eval_lg_chsh(Q_slices, CHSH_obs, w_pos)
        max_lg_rand, max_chsh_rand = max_lg, max_chsh
        for _ in range(50):
            rw = rng_sc.exponential(1.0, size=n_cfg)
            rw /= np.sum(rw)
            lg_r, ch_r = eval_lg_chsh(Q_slices, CHSH_obs, rw)
            max_lg_rand = max(max_lg_rand, lg_r)
            max_chsh_rand = max(max_chsh_rand, ch_r)
        assert max_lg_rand <= 1.0 + 1e-12 and max_chsh_rand <= 2.0 + 1e-12

        out_0d[f"N_{N}"] = {
            "single_contour_commutator_positive": ord_pos_diff,
            "single_contour_commutator_oscillatory": ord_osc_diff,
            "adversarial_50_measures_max_LG_K3": max_lg_rand,
            "adversarial_50_measures_max_CHSH": max_chsh_rand,
        }

    # Genuine 1D quantum sequential comb benchmark
    U_lg = expm(-1j * 0.5 * (math.pi / 3.0) * SY)
    SZ1 = SZ; SZ2 = U_lg.conj().T @ SZ @ U_lg; SZ3 = (U_lg @ U_lg).conj().T @ SZ @ (U_lg @ U_lg)
    K3_qm = float(np.real(np.trace(0.5 * (SZ1 @ SZ2 + SZ2 @ SZ1)) + np.trace(0.5 * (SZ2 @ SZ3 + SZ3 @ SZ2)) - np.trace(0.5 * (SZ1 @ SZ3 + SZ3 @ SZ1))) / 2.0)
    assert abs(K3_qm - 1.5) < 1e-13
    g0_p7, p1_p7 = 0.18, -0.15
    D1_p7 = math.exp(-2.0 * g0_p7); pm_p7 = 0.5 * (1.0 - D1_p7)
    R_kms_qm = (pm_p7 ** 2 + 0.5 * D1_p7 * (math.sin(2.0 * p1_p7) ** 2)) / (pm_p7 ** 2)
    assert abs(R_kms_qm - 2.333252) < 1e-4

    return {
        "covariant_A0_riesz_slices": riesz_out,
        "single_contour_0D_commutativity_and_Fine": out_0d,
        "one_D_quantum_comb_benchmark": {
            "quantum_LG_K3": K3_qm, "quantum_CHSH_Tsirelson": 2.0 * math.sqrt(2.0),
            "Paper7_pure_KMS_backaction_R_ratio": R_kms_qm, "single_contour_0D_KMS_R_ratio": 1.0,
        },
    }


# =============================================================================
# 4. Scoped Four-Arm Collapse-Subclass Obstructions (Minimal SK Comb + Heating/Unraveling/Milburn)
# =============================================================================
def audit_milburn_cluster_decomposition():
    """
    Explicit numerical verification of Lean 4 theorem `milburn_cluster_decomposition_violation`:
      For non-interacting bipartite Hamiltonian H = H_A (x) I_B + I_A (x) H_B and product state
      rho = rho_A (x) rho_B, Milburn's intrinsic-decoherence dissipator
        D_Milburn(rho) = -(gamma_0 / 2) [H, [H, rho]]
      differs from the sum of local dissipators
        D_local(rho) = -(gamma_0 / 2) ([H_A, [H_A, rho_A]] (x) rho_B + rho_A (x) [H_B, [H_B, rho_B]])
      by the EXACT non-local cross-term:
        D_Milburn(rho) - D_local(rho) = -gamma_0 [H_A, rho_A] (x) [H_B, rho_B] != 0!
      Verified to < 1e-14 on exact Pauli witness AND random bipartite systems (dims 2x2 and 3x3),
      plus explicit bipartite correlation generation under finite-time Milburn evolution exp(t L)!
    """
    gamma_0 = 0.25

    def comm(A, B):
        return A @ B - B @ A

    def check_case(H_A, H_B, rho_A, rho_B, O_A, O_B):
        dA, dB = H_A.shape[0], H_B.shape[0]
        IA, IB = np.eye(dA, dtype=complex), np.eye(dB, dtype=complex)
        H = np.kron(H_A, IB) + np.kron(IA, H_B)
        rho = np.kron(rho_A, rho_B)
        D_mil = -0.5 * gamma_0 * comm(H, comm(H, rho))
        D_loc = -0.5 * gamma_0 * (np.kron(comm(H_A, comm(H_A, rho_A)), rho_B) + np.kron(rho_A, comm(H_B, comm(H_B, rho_B))))
        cross_exact = -gamma_0 * np.kron(comm(H_A, rho_A), comm(H_B, rho_B))
        identity_err = float(np.linalg.norm((D_mil - D_loc) - cross_exact, ord="fro"))
        cross_norm = float(np.linalg.norm(cross_exact, ord="fro"))
        # Expectation value of O_A (x) O_B: Tr((O_A (x) O_B) (D_mil - D_loc)) = -gamma_0 Tr(O_A[H_A,rho_A]) Tr(O_B[H_B,rho_B])
        O_AB = np.kron(O_A, O_B)
        corr_rate_num = float(np.real(np.trace(O_AB @ (D_mil - D_loc))))
        corr_rate_ana = float(np.real(-gamma_0 * np.trace(O_A @ comm(H_A, rho_A)) * np.trace(O_B @ comm(H_B, rho_B))))
        corr_err = abs(corr_rate_num - corr_rate_ana)
        assert identity_err < 1e-14 and corr_err < 1e-14
        return identity_err, cross_norm, corr_rate_num, corr_rate_ana

    # 1. Exact Pauli witness: H_A = H_B = SX, rho_A = rho_B = |0><0|, O_A = O_B = SY -> exact rate = +4 * gamma_0 = +1.0!
    rho0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=complex)
    id_err_p, norm_p, rate_p, rate_p_ana = check_case(SX, SX, rho0, rho0, SY, SY)
    assert abs(rate_p - 4.0 * gamma_0) < 1e-14 and norm_p > 0.1

    # Also verify finite-time exact Milburn channel exp(t * L_Milburn)(rho_A (x) rho_B) breaks factorizability
    # by computing exact connected correlation Cov_t(SY (x) I, I (x) SY) = <SY (x) SY>_t - <SY>_t^2 != 0!
    # Exact Milburn Kraus integral: rho(t) = int ds (1/sqrt(2 pi gamma_0 t)) exp(-s^2/(2 gamma_0 t)) e^{-i(t+s)H} rho e^{i(t+s)H}
    # For H = SX (x) I + I (x) SX and rho_0 = |0><0| (x) |0><0|:
    #   <SY>_t = int P(s) (-sin(2(t+s))) ds = -sin(2t) exp(-2 gamma_0 t),
    #   <SY (x) SY>_t = int P(s) sin^2(2(t+s)) ds = 0.5*(1 - cos(4t) exp(-8 gamma_0 t)),
    #   Connected correlator C(t) = <SY (x) SY>_t - <SY>_t^2 > 0 at t = 0.3!
    t_eval = 0.3
    mean_sy = -math.sin(2.0 * t_eval) * math.exp(-2.0 * gamma_0 * t_eval)
    mean_sysy = 0.5 * (1.0 - math.cos(4.0 * t_eval) * math.exp(-8.0 * gamma_0 * t_eval))
    conn_corr_t = mean_sysy - mean_sy ** 2
    # Cross-check by exact 4x4 Gauss-Hermite matrix integral over s!
    H_tot_2 = np.kron(SX, I2) + np.kron(I2, SX)
    rho_tot_0 = np.kron(rho0, rho0)
    xh, wh = np.polynomial.hermite.hermgauss(32)
    rho_t_num = np.zeros((4, 4), dtype=complex)
    for xk, wk in zip(xh, wh):
        s_val = math.sqrt(2.0 * gamma_0 * t_eval) * xk
        U_s = expm(-1j * (t_eval + s_val) * H_tot_2)
        rho_t_num += (wk / math.sqrt(math.pi)) * (U_s @ rho_tot_0 @ U_s.conj().T)
    conn_corr_num = float(np.real(np.trace(np.kron(SY, SY) @ rho_t_num))) - float(np.real(np.trace(np.kron(SY, I2) @ rho_t_num))) ** 2
    assert abs(conn_corr_num - conn_corr_t) < 1e-13 and conn_corr_num > 0.1

    # 2. Random bipartite systems in C^2 x C^2 and C^3 x C^3 (5 trials each)
    rng = np.random.default_rng(20261204)
    max_rand_id_err = 0.0
    min_rand_cross_norm = math.inf
    for d in [2, 3]:
        for _ in range(5):
            HA = herm(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
            HB = herm(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
            vA = rng.standard_normal(d) + 1j * rng.standard_normal(d); vA /= np.linalg.norm(vA)
            vB = rng.standard_normal(d) + 1j * rng.standard_normal(d); vB /= np.linalg.norm(vB)
            rA = np.outer(vA, vA.conj()); rB = np.outer(vB, vB.conj())
            OA = herm(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
            OB = herm(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)))
            ie, cn, _, _ = check_case(HA, HB, rA, rB, OA, OB)
            max_rand_id_err = max(max_rand_id_err, ie)
            min_rand_cross_norm = min(min_rand_cross_norm, cn)
    assert max_rand_id_err < 1e-13 and min_rand_cross_norm > 0.05

    return {
        "gamma_0": gamma_0,
        "pauli_witness_identity_err": id_err_p,
        "pauli_witness_cross_fro_norm": norm_p,
        "pauli_witness_corr_rate_num": rate_p,
        "pauli_witness_corr_rate_exact_4gamma0": 4.0 * gamma_0,
        "finite_time_t0p3_connected_correlator_num": conn_corr_num,
        "finite_time_t0p3_connected_correlator_analytic": conn_corr_t,
        "random_bipartite_2x2_3x3_max_identity_err": max_rand_id_err,
        "random_bipartite_2x2_3x3_min_cross_norm": min_rand_cross_norm,
        "cluster_decomposition_violated": bool(
            id_err_p < 1e-14 and abs(rate_p - 4.0 * gamma_0) < 1e-14 and norm_p > 0.1
            and abs(conn_corr_num - conn_corr_t) < 1e-13 and conn_corr_num > 0.1
            and max_rand_id_err < 1e-13 and min_rand_cross_norm > 0.05
        ),
    }


def audit_minimal_sk_and_collapse_exclusion(T=1.5, D=8, lam=1.0, dt=0.6, g_coup=1.0, arm4_milburn_ok=None):
    beta = 1.0 / T
    m_BH, U_BH = m2.solve_thermal_gap(D, lam, T)
    U_val = 1.0 * U_BH
    sd = m2.solve_holonomy_dirac_2pi(
        U_val, T, holonomy_kind="gww_ungap", P1=0.35, D=D, lam=lam,
        n_grid=2048, w_max=35.0, n_iter=300, gamma_B_ratio=0.15,
        conv_tol=1e-9, exploit_ph_sym=True
    )
    fv_bfss = m2.compute_fv_matrices_k2(sd["w"], sd["dw"], sd["S_intra"], dt=dt, g_coup=g_coup)
    g0_b, g1_b, p1_b = fv_bfss["g0"], fv_bfss["g1"], fv_bfss["p1"]

    G_R_base = np.array([[g0_b, g1_b], [g1_b, g0_b]], dtype=float)
    G_I_base = np.array([[0.0, 0.0], [p1_b, 0.0]], dtype=float)
    min_eig_GR = float(np.min(eigh(G_R_base, eigvals_only=True)))
    assert min_eig_GR > 0.0 and abs(p1_b) > 1e-4

    def S_IF_matrix(Xp, Xm, s_par):
        N_dim = Xp[0].shape[0]
        dX = [Xp[a] - Xm[a] for a in range(2)]
        qX = [Xp[a] + Xm[a] for a in range(2)]
        val = 0.0 + 0.0j
        for a in range(2):
            for b in range(2):
                val += 0.5j * G_R_base[a, b] * np.trace(dX[a] @ dX[b])
                val -= G_I_base[a, b] * np.trace(dX[a] @ qX[b])
        return complex((s_par / float(N_dim)) * val)

    w_b = sd["w"]; S_in_b = sd["S_intra"]
    mask_pos_kms = (w_b > 0.05) & (w_b < 8.0) & (S_in_b > 1e-10)
    S_neg_b = S_in_b[::-1]
    direct_kms_max_rel = float(np.max(np.abs(S_neg_b[mask_pos_kms] - np.exp(-beta * w_b[mask_pos_kms]) * S_in_b[mask_pos_kms]) / S_in_b[mask_pos_kms]))
    assert direct_kms_max_rel < 1e-12

    rng = np.random.default_rng(20261204)
    Xp = [herm(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) for _ in range(2)]
    Xm = [herm(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) for _ in range(2)]
    sk1_err = abs(S_IF_matrix(Xp, Xp, 1.0))
    sk2_err = abs(S_IF_matrix(Xm, Xp, 1.0) + np.conj(S_IF_matrix(Xp, Xm, 1.0)))
    sk3_im = float(np.imag(S_IF_matrix(Xp, Xm, 1.0)))
    max_u2_cov_err = 0.0
    S_ref = S_IF_matrix(Xp, Xm, 1.0)
    for _ in range(5):
        U_g, _ = np.linalg.qr(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))
        Xp_r = [U_g @ M @ U_g.conj().T for M in Xp]
        Xm_r = [U_g @ M @ U_g.conj().T for M in Xm]
        max_u2_cov_err = max(max_u2_cov_err, abs(S_IF_matrix(Xp_r, Xm_r, 1.0) - S_ref))
    assert sk1_err < 1e-15 and sk2_err < 1e-15 and sk3_im > 0.0 and max_u2_cov_err < 1e-14

    def build_W2_choi(G_R, G_I, s_par):
        W2 = np.zeros((2, 2, 2, 2, 2, 2, 2, 2), dtype=complex)
        vals = [1.0, -1.0]
        for i1 in range(2):
            for i2 in range(2):
                for j1 in range(2):
                    for j2 in range(2):
                        d_v = np.array([vals[i1] - vals[j1], vals[i2] - vals[j2]])
                        q_v = np.array([vals[i1] + vals[j1], vals[i2] + vals[j2]])
                        F_val = np.exp(-0.5 * s_par * float(d_v @ G_R @ d_v) - 1j * s_par * float(d_v @ G_I @ q_v))
                        W2[i1, i1, i2, i2, j1, j1, j2, j2] = F_val
        return herm(W2.reshape(16, 16))

    W2_s1 = build_W2_choi(G_R_base, G_I_base, 1.0).reshape(2, 2, 2, 2, 2, 2, 2, 2)
    vals_z = [1.0, -1.0]
    sif_vs_choi_err = 0.0
    for i1 in range(2):
        for i2 in range(2):
            for j1 in range(2):
                for j2 in range(2):
                    f_sif = np.exp(1j * S_IF_matrix([vals_z[i1] * SZ, vals_z[i2] * SZ], [vals_z[j1] * SZ, vals_z[j2] * SZ], 1.0))
                    sif_vs_choi_err = max(sif_vs_choi_err, abs(f_sif - W2_s1[i1, i1, i2, i2, j1, j1, j2, j2]))
    assert sif_vs_choi_err < 1e-14

    P_xp = 0.5 * (I2 + SX); P_xm = 0.5 * (I2 - SX)
    v_xp = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
    v_xm = np.array([1.0, -1.0], dtype=complex) / math.sqrt(2.0)

    def contract_W2_comb(W2_mat):
        Wt = W2_mat.reshape(2, 2, 2, 2, 2, 2, 2, 2)
        A_c = herm(np.einsum("abcdefgh,cb,gf,hd->ea", Wt, P_xp, P_xp, P_xm, optimize=True))
        return float(np.real(np.vdot(v_xp, A_c @ v_xp))), float(np.real(np.vdot(v_xm, A_c @ v_xm)))

    W2_unitary = build_W2_choi(G_R_base, G_I_base, 0.0)
    s_sweep = []
    max_choi_vs_closed_err = 0.0
    for s_val in [0.0, 0.01, 0.1, 0.5, 1.0]:
        W2 = build_W2_choi(G_R_base, G_I_base, s_val)
        min_ev = float(np.min(eigh(W2, eigvals_only=True)))
        W2_t = W2.reshape(2, 2, 2, 2, 2, 2, 2, 2)
        tr_o2 = np.einsum("abckdefk->abcdef", W2_t)
        W1 = tr_o2[:, :, 0, :, :, 0].reshape(4, 4)
        W1_x_I2 = np.einsum("abde,cf->abcdef", W1.reshape(2, 2, 2, 2), I2)
        caus_2_err = float(np.linalg.norm((tr_o2 - W1_x_I2).reshape(8, 8), ord="fro"))
        tr_o1 = np.einsum("akbk->ab", W1.reshape(2, 2, 2, 2))
        caus_1_err = float(np.linalg.norm(tr_o1 - I2, ord="fro"))
        dist_unit_norm = float(np.sum(np.abs(eigh(herm(W2 - W2_unitary), eigvals_only=True))))
        dist_unit = 0.5 * dist_unit_norm

        g0_s, g1_s, p1_s = s_val * g0_b, s_val * g1_b, s_val * p1_b
        D1_s = math.exp(-2.0 * g0_s)
        pm_s = -0.5 * math.expm1(-2.0 * g0_s)
        a_pp_choi, a_mm_choi = contract_W2_comb(W2)
        kms_s = 0.5 * D1_s * (math.sin(2.0 * p1_s) ** 2)
        corr_s = 0.5 * (D1_s ** 2) * (math.sinh(2.0 * g1_s) ** 2)
        max_choi_vs_closed_err = max(max_choi_vs_closed_err, abs(a_mm_choi - (pm_s ** 2 + kms_s + corr_s)), abs(a_pp_choi - ((1.0 - pm_s) * pm_s + kms_s - corr_s)))
        W2_pure_kms = build_W2_choi(np.diag([g0_b, g0_b]), G_I_base, s_val)
        _, a_mm_kms_choi = contract_W2_comb(W2_pure_kms)
        R_kms_pure = 1.0 if pm_s < 1e-15 else (a_mm_kms_choi / (pm_s ** 2))
        assert min_ev >= -1e-13 and caus_2_err < 1e-14 and caus_1_err < 1e-14
        s_sweep.append({
            "s": s_val, "W2_choi_min_eig": min_ev,
            "causality_step2_err": caus_2_err, "causality_step1_err": caus_1_err,
            "trace_dist_to_unitary_BFSS": dist_unit,
            "trace_norm_L1_to_unitary_BFSS": dist_unit_norm,
            "p_minus": pm_s, "p1_KMS": p1_s, "R_pure_KMS_backaction_from_Choi": R_kms_pure,
        })
    assert max_choi_vs_closed_err < 1e-13 and s_sweep[-1]["R_pure_KMS_backaction_from_Choi"] > 1.0001

    W2_bad_sk3 = build_W2_choi(np.array([[g0_b, 1.25 * g0_b], [1.25 * g0_b, g0_b]]), G_I_base, 1.0)
    min_ev_bad_sk3 = float(np.min(eigh(W2_bad_sk3, eigvals_only=True)))
    assert min_ev_bad_sk3 < -1e-3

    # Arms 2-3: Single-scale BFSS heating + exact-Kraus QSD vs Poisson-Jump unraveling non-uniqueness
    E_lam = lam ** (1.0 / 3.0)
    heating_table = []
    for f_scale in [1.0, 1e-2, 1e-6, 1e-12]:
        dE_dt = 0.5 * f_scale * (E_lam ** 2)
        t_heat = E_lam / dE_dt
        heating_table.append({
            "external_dimensionless_f": f_scale,
            "heating_rate_dE_dt_over_Elam2": dE_dt / (E_lam ** 2),
            "bps_destruction_time_in_Elam_inv": t_heat,
            "compatible_with_adiabatic_BPS_probe": bool(t_heat > 1e4),
        })

    f_rate = 0.6; T_sim = 1.5; n_steps = 150; dt_s = T_sim / n_steps
    p_plus_exact = 0.5 * (1.0 + math.exp(-2.0 * f_rate * T_sim))
    rho_L1_exact = p_plus_exact * (0.5 * (I2 + SX)) + (1.0 - p_plus_exact) * (0.5 * (I2 - SX))
    n_traj = 4000
    rng_u = np.random.default_rng(20260909)
    psi_init = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)

    psi_q = np.tile(psi_init, (n_traj, 1))
    c_h = math.cos(0.5 * dt_s); s_h = -1j * math.sin(0.5 * dt_s)
    for _ in range(n_steps):
        # Exact step-wise CPTP Born-rule unraveling: apply U(dt) first, then sample dy from U(dt)|psi>
        p0_h = c_h * psi_q[:, 0] + s_h * psi_q[:, 1]
        p1_h = s_h * psi_q[:, 0] + c_h * psi_q[:, 1]
        p0_prob = np.real(np.abs(p0_h) ** 2)
        z_draw = np.where(rng_u.random(n_traj) < p0_prob, 1.0, -1.0)
        dy = 2.0 * math.sqrt(f_rate) * z_draw * dt_s + rng_u.standard_normal(n_traj) * math.sqrt(dt_s)
        w_p = np.exp(math.sqrt(f_rate) * dy)
        w_m = np.exp(-math.sqrt(f_rate) * dy)
        psi_q[:, 0] = w_p * p0_h
        psi_q[:, 1] = w_m * p1_h
        norms = np.sqrt(np.abs(psi_q[:, 0]) ** 2 + np.abs(psi_q[:, 1]) ** 2)
        psi_q /= norms[:, None]
    mean_sz2_qsd = float(np.mean(np.real(np.abs(psi_q[:, 0]) ** 2 - np.abs(psi_q[:, 1]) ** 2) ** 2))
    rho_qsd_avg = herm((psi_q.T @ psi_q.conj()) / n_traj)

    psi_j = np.tile(psi_init, (n_traj, 1))
    p_jump = 0.5 * (1.0 - math.exp(-2.0 * f_rate * dt_s))
    for _ in range(n_steps):
        jumped = rng_u.random(n_traj) < p_jump
        p0_h = c_h * psi_j[:, 0] + s_h * psi_j[:, 1]
        p1_h = s_h * psi_j[:, 0] + c_h * psi_j[:, 1]
        psi_j[:, 0] = p0_h
        psi_j[:, 1] = np.where(jumped, -p1_h, p1_h)
    mean_sz2_jmp = float(np.mean(np.real(np.abs(psi_j[:, 0]) ** 2 - np.abs(psi_j[:, 1]) ** 2) ** 2))
    rho_jmp_avg = herm((psi_j.T @ psi_j.conj()) / n_traj)

    err_qsd_vs_L1 = 0.5 * float(np.sum(np.abs(eigh(herm(rho_qsd_avg - rho_L1_exact), eigvals_only=True))))
    err_jmp_vs_L1 = 0.5 * float(np.sum(np.abs(eigh(herm(rho_jmp_avg - rho_L1_exact), eigvals_only=True))))
    assert err_qsd_vs_L1 < 0.025 and err_jmp_vs_L1 < 0.025
    assert mean_sz2_qsd > 0.60 and mean_sz2_jmp < 1e-14

    # Zero-heating energy-dephasing counterexample clarifying exact scope of Proposition 4(b):
    # L = exp(-H / E_lam), Gamma = E_lam obeys Tr([L, [L, H]] rho) === 0 (zero mean heating) while
    # strictly damping off-diagonal energy coherences!
    H_ed = np.diag([0.0, 0.7, 1.8, 3.1]).astype(complex)
    L_ed = np.diag(np.exp(-np.diag(H_ed).real / E_lam)).astype(complex)
    Gamma_ed = float(E_lam)
    psi_ed = np.array([1.0, 1.0, 1.0, 1.0], dtype=complex) / 2.0
    rho_ed = np.outer(psi_ed, psi_ed.conj())
    comm_LH = L_ed @ H_ed - H_ed @ L_ed
    double_comm_LLH = L_ed @ comm_LH - comm_LH @ L_ed
    D_ed_rho = Gamma_ed * (L_ed @ rho_ed @ L_ed.conj().T - 0.5 * ((L_ed.conj().T @ L_ed) @ rho_ed + rho_ed @ (L_ed.conj().T @ L_ed)))
    mean_heating_via_double_comm = abs(float(np.real(-0.5 * Gamma_ed * np.trace(double_comm_LLH @ rho_ed))))
    mean_heating_via_D_rho = abs(float(np.real(np.trace(H_ed @ D_ed_rho))))
    offdiag_mask = ~np.eye(4, dtype=bool)
    offdiag_damping_rates = -np.real(D_ed_rho[offdiag_mask] / rho_ed[offdiag_mask])
    min_offdiag_damping = float(np.min(offdiag_damping_rates))
    max_offdiag_damping = float(np.max(offdiag_damping_rates))
    assert mean_heating_via_double_comm < 1e-15 and mean_heating_via_D_rho < 1e-15 and min_offdiag_damping > 1e-3

    # Non-commuting zero-heating ground-state counterexample:
    # H = E_lam * diag(0, 1, 2), L = |1><2| + |2><1|, Gamma = E_lam:
    # ||L||_op = 1, ||[L, H]||_op = E_lam != 0, yet D[L](|0><0|) === 0 identically (ground state
    # strictly invariant with zero heating for all t), showing Proposition 4(b) requires an explicit
    # upward-transition lower bound Eq. (21), sum_m (E_m - E_0) |<m|L|psi_0>|^2 >= c_0 E_lam > 0!
    H_nc = float(E_lam) * np.diag([0.0, 1.0, 2.0]).astype(complex)
    L_nc = np.zeros((3, 3), dtype=complex)
    L_nc[1, 2] = 1.0; L_nc[2, 1] = 1.0
    Gamma_nc = float(E_lam)
    L_nc_op_norm = float(np.linalg.norm(L_nc, ord=2))
    comm_LH_nc = L_nc @ H_nc - H_nc @ L_nc
    comm_LH_nc_op_norm = float(np.linalg.norm(comm_LH_nc, ord=2))
    double_comm_nc = L_nc @ comm_LH_nc - comm_LH_nc @ L_nc
    nc_heating_rates = []
    nc_dissipator_fro_norms = []
    for n_st in range(3):
        ket_n = np.zeros(3, dtype=complex); ket_n[n_st] = 1.0
        rho_n = np.outer(ket_n, ket_n.conj())
        D_n = Gamma_nc * (L_nc @ rho_n @ L_nc.conj().T - 0.5 * ((L_nc.conj().T @ L_nc) @ rho_n + rho_n @ (L_nc.conj().T @ L_nc)))
        rate_D = float(np.real(np.trace(H_nc @ D_n)))
        rate_dc = float(np.real(-0.5 * Gamma_nc * np.trace(double_comm_nc @ rho_n)))
        assert abs(rate_D - rate_dc) < 1e-15
        nc_heating_rates.append(rate_D)
        nc_dissipator_fro_norms.append(float(np.linalg.norm(D_n, ord="fro")))
    E_diag_nc = np.diag(H_nc).real
    gs_upward_transition_weight = float(sum((E_diag_nc[m] - E_diag_nc[0]) * (abs(L_nc[m, 0]) ** 2) for m in range(3)))
    assert abs(L_nc_op_norm - 1.0) < 1e-15 and abs(comm_LH_nc_op_norm - float(E_lam)) < 1e-15
    assert abs(nc_heating_rates[0]) < 1e-15 and abs(nc_heating_rates[1] - float(E_lam ** 2)) < 1e-15 and abs(nc_heating_rates[2] + float(E_lam ** 2)) < 1e-15
    assert nc_dissipator_fro_norms[0] < 1e-15 and abs(gs_upward_transition_weight) < 1e-15

    zero_param_sk_ok = bool(
        min_eig_GR > 0.0 and abs(p1_b) > 1e-4
        and sk1_err < 1e-15 and sk2_err < 1e-15 and sk3_im > 0.0 and max_u2_cov_err < 1e-14
        and sif_vs_choi_err < 1e-14 and max_choi_vs_closed_err < 1e-13 and direct_kms_max_rel < 1e-12
        and all(r["W2_choi_min_eig"] >= -1e-13 and r["causality_step1_err"] < 1e-14 and r["causality_step2_err"] < 1e-14 for r in s_sweep)
        and s_sweep[-1]["R_pure_KMS_backaction_from_Choi"] > 1.0001
        and min_ev_bad_sk3 < -1e-3
    )
    arm2_conditional_heating_audited = bool(
        (not heating_table[0]["compatible_with_adiabatic_BPS_probe"])
        and mean_heating_via_double_comm < 1e-15 and mean_heating_via_D_rho < 1e-15 and min_offdiag_damping > 1e-3
        and abs(L_nc_op_norm - 1.0) < 1e-15 and abs(comm_LH_nc_op_norm - float(E_lam)) < 1e-15
        and nc_dissipator_fro_norms[0] < 1e-15
        and abs(nc_heating_rates[0]) < 1e-15 and abs(nc_heating_rates[1] - float(E_lam ** 2)) < 1e-15 and abs(nc_heating_rates[2] + float(E_lam ** 2)) < 1e-15
    )
    arm3_unraveling_nonunique = bool(
        err_qsd_vs_L1 < 0.025 and err_jmp_vs_L1 < 0.025
        and mean_sz2_qsd > 0.60 and mean_sz2_jmp < 1e-14
    )
    collapse_nogo_ok = bool(arm2_conditional_heating_audited and arm3_unraveling_nonunique)
    if arm4_milburn_ok is None:
        arm4_milburn_ok = audit_milburn_cluster_decomposition()["cluster_decomposition_violated"]

    return {
        "minimal_SK_BFSS_influence_functional": {
            "additional_collapse_parameters": 0,
            "parameter_scope_note": "No additional collapse parameters beyond Table 7 bath/pulse/coupling inputs.",
            "BFSS_bath_g0": g0_b, "BFSS_bath_g1": g1_b, "BFSS_bath_p1": p1_b,
            "G_R_min_eig": min_eig_GR,
            "SK1_normalization_err": sk1_err, "SK2_reality_err": sk2_err, "SK3_positivity_Im_S_IF": sk3_im,
            "U2_gauge_covariance_err": max_u2_cov_err,
            "S_IF_vs_W2_choi_match_err": sif_vs_choi_err,
            "direct_Choi_contraction_vs_closed_form_err": max_choi_vs_closed_err,
            "bath_direct_KMS_max_rel_err": direct_kms_max_rel,
            "s_sweep_W2_seq_comb": s_sweep,
            "negative_control_broken_SK3_W2_min_eig": min_ev_bad_sk3,
            "zero_param_SK_comb_passes": zero_param_sk_ok,
        },
        "scoped_collapse_subclass_audit": {
            "single_BFSS_scale_heating_audit": heating_table,
            "zero_heating_energy_dephasing_counterexample": {
                "scope_note": (
                    "Exact 4x4 matrix check for L = exp(-H/E_lam), Gamma = E_lam: [L, H] = 0 gives "
                    "Tr([L,[L,H]] rho) === 0 (zero mean heating) while damping all off-diagonal energy "
                    "coherences. Clarifies that Proposition 4(b) provides a conditional heating estimate "
                    "(for N-independent, state-independent, non-energy-conserving ([L, H] != 0) channels "
                    "satisfying the upward-transition lower bound Eq. (21) persistently along the evolved state), "
                    "whereas for H = H_A (x) I + I (x) H_B the multiplicative tensor product "
                    "L = exp(-H/E_lam) = L_A (x) L_B induces remote-state-dependent local dephasing "
                    "Tr_B(D[L_A (x) L_B](rho_A (x) rho_B)) = Tr(L_B^2 rho_B) D[L_A](rho_A), violating "
                    "BOTH cluster additivity and no-signaling (distinct from Arm 4's linear Milburn commutator Eq. (22)) "
                    "and failing to localize spatial pointers."
                ),
                "H_diag": [0.0, 0.7, 1.8, 3.1],
                "E_lam": E_lam,
                "Gamma": Gamma_ed,
                "mean_heating_abs_double_comm": mean_heating_via_double_comm,
                "mean_heating_abs_Tr_H_Drho": mean_heating_via_D_rho,
                "min_offdiag_coherence_damping_rate": min_offdiag_damping,
                "max_offdiag_coherence_damping_rate": max_offdiag_damping,
            },
            "noncommuting_zero_heating_ground_state_counterexample": {
                "scope_note": (
                    "Exact 3x3 matrix check for H = E_lam * diag(0, 1, 2), L = |1><2| + |2><1|, Gamma = E_lam: "
                    "||L||_op = 1 and ||[L, H]||_op = E_lam != 0, yet D[L](|0><0|) === 0 identically so the "
                    "ground state |0><0| is strictly invariant for all t with zero heating (initial rates "
                    "(0, +E_lam^2, -E_lam^2) on (|0>, |1>, |2>)). Proves that [L, H] != 0 alone is insufficient "
                    "for Proposition 4(b), which explicitly requires the upward-transition lower bound Eq. (21) "
                    "sum_m (E_m - E_0) |<m|L|psi_0>|^2 >= c_0 E_lam > 0 (and persistence along the evolved state)."
                ),
                "H_diag": [0.0, float(E_lam), float(2.0 * E_lam)],
                "E_lam": float(E_lam),
                "Gamma": Gamma_nc,
                "L_op_norm": L_nc_op_norm,
                "comm_LH_op_norm": comm_LH_nc_op_norm,
                "initial_heating_rates_eigenstates_0_1_2": nc_heating_rates,
                "dissipator_fro_norms_eigenstates_0_1_2": nc_dissipator_fro_norms,
                "ground_state_dissipator_fro_norm": nc_dissipator_fro_norms[0],
                "ground_state_upward_transition_weight": gs_upward_transition_weight,
                "ground_state_strictly_invariant_zero_heating": bool(
                    abs(L_nc_op_norm - 1.0) < 1e-15
                    and abs(comm_LH_nc_op_norm - float(E_lam)) < 1e-15
                    and nc_dissipator_fro_norms[0] < 1e-15
                    and abs(nc_heating_rates[0]) < 1e-15
                ),
            },
            "unraveling_nonuniqueness_at_fixed_f": {
                "f_rate": f_rate, "T_sim": T_sim, "n_traj": n_traj,
                "Layer1_trace_dist_QSD_vs_exact_GKSL": err_qsd_vs_L1,
                "Layer1_trace_dist_Jump_vs_exact_GKSL": err_jmp_vs_L1,
                "Layer2_mean_SZ_sq_QSD_diffusive_CSL": mean_sz2_qsd,
                "Layer2_mean_SZ_sq_Poisson_Jump": mean_sz2_jmp,
                "Layer2_single_trial_localization_gap": mean_sz2_qsd - mean_sz2_jmp,
            },
            "arm2_conditional_eq21_heating_and_zero_heating_controls_confirmed": arm2_conditional_heating_audited,
            "arm3_unraveling_nonuniqueness_confirmed": arm3_unraveling_nonunique,
            "arms2_3_heating_and_unraveling_confirmed": collapse_nogo_ok,
            "cluster_and_boost_violation_confirmed": bool(arm4_milburn_ok),
        },
    }


def run():
    t0 = time.perf_counter()
    det_os = audit_determinantal_halfline_os_obstruction()
    euc_ikkt = audit_euclidean_polar_ikkt()
    lor_ikkt = audit_lorentzian_ikkt_obstructions()
    milburn = audit_milburn_cluster_decomposition()
    sk_collapse = audit_minimal_sk_and_collapse_exclusion(
        arm4_milburn_ok=milburn["cluster_decomposition_violated"]
    )

    res = {
        "meta": {
            "module": "mod4_ikkt_os_and_sk_nogo.py",
            "seed": 20261204,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS", ""),
        },
        "determinantal_halfline_os_obstruction": det_os,
        "euclidean_polar_ikkt_os": euc_ikkt,
        "lorentzian_0d_ikkt_obstructions": lor_ikkt,
        "minimal_sk_and_collapse_exclusion": sk_collapse,
        "milburn_cluster_decomposition_violation": milburn,
        "verdict": {
            "determinantal_halfline_os_obstruction_verified_all_N": det_os["all_N_strictly_negative_both_relu_and_smooth_Cinf"],
            "HL_N2_Omega_c_strictly_positive_and_deep_gravity_OS_fails": bool(
                euc_ikkt["hartnoll_liu_N2_exact_3d_bochner"]["Omega_c_strictly_positive"]
                and euc_ikkt["hartnoll_liu_N2_exact_3d_bochner"]["bochner_multigrid_quadrature_sensitivity"]["Omega_c_quadrature_spread"] < 5e-3
                and euc_ikkt["hartnoll_liu_N2_exact_3d_bochner"]["deep_gravity_Omega4_min_K_hat"] < -0.04
            ),
            "N3_kappa2_both_Theta_plus_and_Theta_minus_fail_gt_4sigma": bool(
                euc_ikkt["N3_kappaM_2p0_high_stat_hmc"]["all_5_hmc_ensembles_seed_independent"]
                and euc_ikkt["N3_kappaM_2p0_high_stat_hmc"]["theta_minus_statistically_negative_gt_4sigma"]
                and euc_ikkt["N3_kappaM_2p0_high_stat_hmc"]["theta_plus_pooled_mean"] < -0.25
                and euc_ikkt["N3_kappaM_2p0_high_stat_hmc"]["cross_validated_rayleigh_quotient"]["theta_plus"]["cv_rayleigh_mean"] < -0.25
            ),
            "naive_0D_static_scalar_contour_obstructed": bool(
                all(
                    lor_ikkt["covariant_A0_riesz_slices"][f"N_{n}"]["max_suN_gauge_covariance_err"] < 1e-13
                    and abs(lor_ikkt["covariant_A0_riesz_slices"][f"N_{n}"]["level_crossing_singularity"][-1]["Delta_times_dP"] - 0.5) < 1e-4
                    and lor_ikkt["single_contour_0D_commutativity_and_Fine"][f"N_{n}"]["single_contour_commutator_positive"] == 0.0
                    and lor_ikkt["single_contour_0D_commutativity_and_Fine"][f"N_{n}"]["single_contour_commutator_oscillatory"] == 0.0
                    and lor_ikkt["single_contour_0D_commutativity_and_Fine"][f"N_{n}"]["adversarial_50_measures_max_LG_K3"] <= 1.0 + 1e-12
                    and lor_ikkt["single_contour_0D_commutativity_and_Fine"][f"N_{n}"]["adversarial_50_measures_max_CHSH"] <= 2.0 + 1e-12
                    for n in [3, 4]
                )
                and abs(lor_ikkt["one_D_quantum_comb_benchmark"]["quantum_LG_K3"] - 1.5) < 1e-13
            ),
            "zero_param_SK_comb_passes": sk_collapse["minimal_SK_BFSS_influence_functional"]["zero_param_SK_comb_passes"],
            "scoped_collapse_subclass_obstructions_confirmed": bool(
                sk_collapse["scoped_collapse_subclass_audit"]["arms2_3_heating_and_unraveling_confirmed"]
                and sk_collapse["scoped_collapse_subclass_audit"]["cluster_and_boost_violation_confirmed"]
            ),
            "milburn_cluster_decomposition_violated": milburn["cluster_decomposition_violated"],
        },
    }
    res["meta"]["runtime_sec"] = round(time.perf_counter() - t0, 4)
    return res


if __name__ == "__main__":
    out = run()
    print(json.dumps(out, indent=2))
