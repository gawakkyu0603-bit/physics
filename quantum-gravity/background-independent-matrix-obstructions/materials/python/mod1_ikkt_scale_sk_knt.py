#!/usr/bin/env python3
"""
Paper 9 Production Module 1 (`mod1_ikkt_scale_sk_knt.py`):
  Theorem 1 (Zero-Dimensional IKKT Scale Anomaly, Doubled SK Virial &
  Berezin Top-Form Obstructions, and KNT Eigenbasis Response Symmetry):
    1. Boost Faddeev-Popov gauge fixing (arXiv:2404.14045) scaling cancellation
       across D in {2, 3, 4, 6, 10}, N in {2, 3} and exact N=2 algebraic reduction.
    2. Single-contour Lorentzian IKKT scale anomaly Im<S_B>_L = (1/4)(D + N_F/2)(N^2-1)
       across Krauth-Staudacher convergence boundary (bosonic D=2,3,4,6,10 +
       exact SUSY Pfaffians D=3,4,6,10 + IR-mass, omitted-FP, and contour negative controls).
    3. Doubled SK-IKKT pure fermionic Berezin top-form dichotomy (M_F = 2, 4),
       singular negative-degree kernel UV log anomaly, and constructive N=2
       dimensionful-gluing thermal/polarized SK1-SK3/KMS/Choi control.
    4. KNT A_0-eigenbasis diagonal dropout, zero quadratic propagation beyond block width,
       exact Euclidean and damped Lorentzian single-contour response symmetry vs
       exact retarded SK-BFSS causal arrow and raw Steinacker adjoint operator.
"""

import math
import os
import time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["PYTHONHASHSEED"] = "0"

import numpy as np
from scipy.linalg import eigh, expm
from scipy.special import exp1, gamma as gamma_fn, gammainc, gammaincc


def herm(A):
    return 0.5 * (A + A.conj().T)


def check_fp_gauge_scaling_and_n2_reduction():
    rng = np.random.default_rng(20260901)
    fp_scaling_results = {}
    for D in [2, 3, 4, 6, 10]:
        for N in [2, 3]:
            A = []
            for _ in range(D):
                M = rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))
                M = herm(M)
                M = M - (np.trace(M) / N) * np.eye(N)
                A.append(M)

            def fp_det(mats):
                tr00 = float(np.real(np.trace(mats[0] @ mats[0])))
                Mfp = np.zeros((D - 1, D - 1), dtype=float)
                for i in range(D - 1):
                    for j in range(D - 1):
                        Mfp[i, j] = float(np.real(np.trace(mats[i + 1] @ mats[j + 1])))
                    Mfp[i, i] += tr00
                return float(np.linalg.det(Mfp))

            d1 = fp_det(A)
            lam = 1.73
            d_lam = fp_det([lam * m for m in A])
            measured_deg = math.log(abs(d_lam / d1)) / math.log(lam)
            net_deg = measured_deg - 2.0 * (D - 1)
            fp_scaling_results[f"D={D},N={N}"] = {
                "fp_det_degree": measured_deg,
                "delta_degree": -2.0 * (D - 1),
                "net_degree": net_deg,
            }

    paulis = [
        np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex),
        np.array([[0.0, -1j], [1j, 0.0]], dtype=complex),
        np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex),
    ]
    n2_reduction_errs = {}
    for D in [2, 3, 4, 6, 10]:
        r0 = float(rng.uniform(0.5, 2.0))
        a0_vec = np.array([0.0, 0.0, r0])
        xy = rng.standard_normal((D - 1, 2))
        svals = np.linalg.svd(xy, compute_uv=False)
        sig1 = float(svals[0])
        sig2 = float(svals[1]) if len(svals) > 1 else 0.0

        A0 = 0.5 * sum(a0_vec[c] * paulis[c] for c in range(3))
        Ai = [0.5 * (xy[i, 0] * paulis[0] + xy[i, 1] * paulis[1]) for i in range(D - 1)]
        max_gauge_err = max(float(abs(np.trace(A0 @ m))) for m in Ai)

        term_0i = sum(float(np.real(np.trace((A0 @ m - m @ A0) @ (A0 @ m - m @ A0)))) for m in Ai)
        term_ij = 0.0
        for i in range(D - 1):
            for j in range(D - 1):
                c = Ai[i] @ Ai[j] - Ai[j] @ Ai[i]
                term_ij += float(np.real(np.trace(c @ c)))
        S_L_direct = -0.5 * term_0i + 0.25 * term_ij
        S_L_formula = 0.25 * (r0 ** 2) * (sig1 ** 2 + sig2 ** 2) - 0.25 * (sig1 ** 2) * (sig2 ** 2)

        tr00 = float(np.real(np.trace(A0 @ A0)))
        Mfp = np.zeros((D - 1, D - 1), dtype=float)
        for i in range(D - 1):
            for j in range(D - 1):
                Mfp[i, j] = float(np.real(np.trace(Ai[i] @ Ai[j])))
            Mfp[i, i] += tr00
        fp_direct = float(np.linalg.det(Mfp))
        if D == 2:
            fp_formula = 0.5 * (r0 ** 2 + sig1 ** 2)
        else:
            fp_formula = (2.0 ** (-(D - 1))) * (r0 ** 2 + sig1 ** 2) * (r0 ** 2 + sig2 ** 2) * (r0 ** (2 * (D - 3)))

        # Direct Nishimura-Tsuchiya (NT) contour identity:
        # A_0 = exp(+3i*pi/8) \tilde{A}_0, A_i = exp(-i*pi/8) \tilde{A}_i
        # => exp(2i*alpha_NT) = -exp(2i*beta_NT) = exp(3i*pi/4), flipping '+' to '-'.
        alpha_nt = 3.0 * math.pi / 8.0
        beta_nt = -math.pi / 8.0
        A0_nt = np.exp(1j * alpha_nt) * A0
        Ai_nt = [np.exp(1j * beta_nt) * m for m in Ai]
        tr00_nt = complex(np.trace(A0_nt @ A0_nt))
        Mfp_nt = np.zeros((D - 1, D - 1), dtype=complex)
        for i in range(D - 1):
            for j in range(D - 1):
                Mfp_nt[i, j] = complex(np.trace(Ai_nt[i] @ Ai_nt[j]))
            Mfp_nt[i, i] += tr00_nt
        fp_nt_direct = complex(np.linalg.det(Mfp_nt))
        fp_nt_formula = (
            np.exp(1j * 3.0 * math.pi * (D - 1) / 4.0)
            * (2.0 ** (-(D - 1)))
            * (r0 ** 2 - sig1 ** 2)
            * (r0 ** 2 - sig2 ** 2)
            * (r0 ** (2 * (D - 3)))
        )
        term_0i_nt = sum(complex(np.trace((A0_nt @ m - m @ A0_nt) @ (A0_nt @ m - m @ A0_nt))) for m in Ai_nt)
        term_ij_nt = 0.0j
        for i in range(D - 1):
            for j in range(D - 1):
                c_nt = Ai_nt[i] @ Ai_nt[j] - Ai_nt[j] @ Ai_nt[i]
                term_ij_nt += complex(np.trace(c_nt @ c_nt))
        iSL_nt_direct = 1j * (-0.5 * term_0i_nt + 0.25 * term_ij_nt)
        neg_SE_formula = -0.25 * ((r0 ** 2) * (sig1 ** 2 + sig2 ** 2) + (sig1 ** 2) * (sig2 ** 2))

        n2_reduction_errs[f"D={D}"] = {
            "gauge_err": max_gauge_err,
            "S_L_err": abs(S_L_direct - S_L_formula),
            "fp_rel_err": abs(fp_direct - fp_formula) / abs(fp_formula),
            "fp_nt_rel_err": float(abs(fp_nt_direct - fp_nt_formula) / abs(fp_nt_formula)),
            "iS_L_nt_err": float(abs(iSL_nt_direct - neg_SE_formula)),
        }

    return fp_scaling_results, n2_reduction_errs


def _build_nt_weyl_chamber_grid(n_per_panel):
    """Smooth boundary-layer Gauss-Legendre grid on the fundamental S_3 Weyl chamber
    W = {u0 >= u1 >= u2 >= 0} of S^2_+ (zero interior absolute-value kinks) and on
    [0, pi/4] for D=2. Per-decade panels resolve the theta ~ R_cut^{-2} flat-direction
    boundary layer up to R_cut = 10^3 to machine precision."""
    edges = [0.0, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 1e-3, 1e-2, 1e-1, 0.3, 1.0]
    xg, wg = np.polynomial.legendre.leggauss(n_per_panel)
    u_all = np.concatenate([0.5 * (b - a) * xg + 0.5 * (b + a) for a, b in zip(edges[:-1], edges[1:])])
    du_all = np.concatenate([0.5 * (b - a) * wg for a, b in zip(edges[:-1], edges[1:])])

    xp, wp = np.polynomial.legendre.leggauss(2 * n_per_panel)
    phi = 0.25 * math.pi * 0.5 * (xp + 1.0)
    dphi = 0.25 * math.pi * 0.5 * wp
    th_max = np.arctan(1.0 / np.cos(phi))

    TH = np.outer(u_all, th_max)
    W_ang = np.outer(du_all, th_max * dphi)
    PH = np.broadcast_to(phi[None, :], TH.shape)
    u0 = np.cos(TH)
    u1 = np.sin(TH) * np.cos(PH)
    u2 = np.sin(TH) * np.sin(PH)
    dOmega = np.sin(TH) * W_ang

    # D=2 smooth half-interval [0, pi/4] (second half [pi/4, pi/2] mapped via delta = pi/2 - theta)
    t1_2d = 0.25 * math.pi * u_all
    dt1_2d = 0.25 * math.pi * du_all
    return u0, u1, u2, dOmega, t1_2d, dt1_2d


def _eval_gamma_integrals(x, nu):
    I0 = np.where(
        x > 1e-5,
        (x ** (-nu)) * gammainc(nu, x) * gamma_fn(nu),
        (1.0 / nu) - x / (nu + 1.0) + 0.5 * (x ** 2) / (nu + 2.0) - (x ** 3) / (6.0 * (nu + 3.0)),
    )
    I1 = np.where(
        x > 1e-5,
        (x ** (-nu)) * gammainc(nu + 1.0, x) * gamma_fn(nu + 1.0),
        x / (nu + 1.0) - (x ** 2) / (nu + 2.0) + 0.5 * (x ** 3) / (nu + 3.0) - (x ** 4) / (6.0 * (nu + 4.0)),
    )
    return I0, I1


def _build_nt_3d_measures(D, u0, u1, u2, dOmega, extra_pow=0):
    """Build exact SO(D)-invariant NT SVD measure (positive) and exact holomorphic
    boost-gauge NT measure (signed) summed explicitly over all 6 S_3 chambers of S^2_+."""
    perms = [
        (u0, u1, u2), (u0, u2, u1),
        (u1, u0, u2), (u2, u0, u1),
        (u1, u2, u0), (u2, u1, u0),
    ]
    p_tot = (D - 3) + extra_pow
    M_svd = np.zeros_like(u0)
    M_holo = np.zeros_like(u0)
    for a0, a1, a2 in perms:
        base = ((a0 * a1 * a2) ** p_tot) * np.abs(a1 ** 2 - a2 ** 2) * dOmega
        M_svd += base * np.abs(a0 ** 2 - a1 ** 2) * np.abs(a0 ** 2 - a2 ** 2)
        M_holo += base * (a0 ** 2 - a1 ** 2) * (a0 ** 2 - a2 ** 2)
    return M_svd, M_holo


def audit_n2_scale_anomaly_and_convergence():
    # Primary (n_per_panel=24) and doubled refinement (n_per_panel=48) smooth Weyl-chamber grids
    u0, u1, u2, dOmega, t1_2d, dt1_2d = _build_nt_weyl_chamber_grid(24)
    u0_r, u1_r, u2_r, dOmega_r, t1_2d_r, dt1_2d_r = _build_nt_weyl_chamber_grid(48)
    Q_3d = 0.25 * ((u0 ** 2) * (u1 ** 2 + u2 ** 2) + (u1 ** 2) * (u2 ** 2))
    Q_3d_r = 0.25 * ((u0_r ** 2) * (u1_r ** 2 + u2_r ** 2) + (u1_r ** 2) * (u2_r ** 2))

    def _eval_d2_point(t1, dt1, R_cut):
        nu = 1.5
        # Union of [0, pi/4] and [pi/4, pi/2] via exact complement delta = pi/2 - theta
        c_full = np.concatenate([np.cos(t1), np.sin(t1[::-1])])
        s_full = np.concatenate([np.sin(t1), np.cos(t1[::-1])])
        c2_full = np.concatenate([np.cos(2.0 * t1), -np.cos(2.0 * t1[::-1])])
        dt_full = np.concatenate([dt1, dt1[::-1]])
        Q_2d = 0.25 * (c_full ** 2) * (s_full ** 2)
        x = Q_2d * (R_cut ** 4)
        I0, I1 = _eval_gamma_integrals(x, nu)
        base_2d = c_full * s_full * dt_full
        M_2d_svd = base_2d * np.abs(c2_full)
        M_2d_holo = base_2d * c2_full
        Z_svd = float(np.sum(M_2d_svd * I0))
        S_svd = float(np.sum(M_2d_svd * I1))
        B_svd = float(np.sum(M_2d_svd * np.exp(-x)))
        Z_holo = float(np.sum(M_2d_holo * I0))
        return Z_svd, S_svd, B_svd, Z_holo

    results_bos = {}
    R_cuts = [5.0, 15.0, 40.0, 120.0, 1000.0]

    for D in [2, 3, 4, 6, 10]:
        nu = 0.75 * D
        target_SB_imag = nu
        scan = []
        if D >= 3:
            M_svd, M_holo = _build_nt_3d_measures(D, u0, u1, u2, dOmega)
            M_svd_r, _ = _build_nt_3d_measures(D, u0_r, u1_r, u2_r, dOmega_r)
        for R_cut in R_cuts:
            if D == 2:
                Z_num, S_num, B_num, Z_holo = _eval_d2_point(t1_2d, dt1_2d, R_cut)
                Z_ref, S_ref, _, _ = _eval_d2_point(t1_2d_r, dt1_2d_r, R_cut)
                exp_SE = S_num / Z_num
                bdy_term = B_num / Z_num
                rel_err = abs(exp_SE - target_SB_imag) / target_SB_imag
                rel_err_ref = abs((S_ref / Z_ref) - target_SB_imag) / target_SB_imag
                ward_residual = abs((exp_SE + bdy_term) - target_SB_imag)
                scan.append({
                    "R_cut": R_cut,
                    "Im_SB_L": exp_SE,
                    "target": target_SB_imag,
                    "rel_err_to_target": rel_err,
                    "boundary_term": bdy_term,
                    "exact_ward_with_bdy_err": ward_residual,
                    "Z_holo_over_Z_svd_cancellation": float(abs(Z_holo) / Z_num),
                    "grid_refine_rel_err_diff": float(abs(rel_err - rel_err_ref)),
                })
            else:
                x = Q_3d * (R_cut ** 4)
                I0, I1 = _eval_gamma_integrals(x, nu)
                Z_num = float(np.sum(M_svd * I0))
                S_num = float(np.sum(M_svd * I1))
                B_num = float(np.sum(M_svd * np.exp(-x)))
                Z_holo = float(np.sum(M_holo * I0))
                S_holo = float(np.sum(M_holo * I1))
                B_holo = float(np.sum(M_holo * np.exp(-x)))

                x_r = Q_3d_r * (R_cut ** 4)
                I0_r, I1_r = _eval_gamma_integrals(x_r, nu)
                Z_ref = float(np.sum(M_svd_r * I0_r))
                S_ref = float(np.sum(M_svd_r * I1_r))

                exp_SE = S_num / Z_num
                bdy_term = B_num / Z_num
                exp_SE_holo = S_holo / Z_holo
                bdy_holo = B_holo / Z_holo
                rel_err = abs(exp_SE - target_SB_imag) / target_SB_imag
                rel_err_ref = abs((S_ref / Z_ref) - target_SB_imag) / target_SB_imag
                ward_residual = abs((exp_SE + bdy_term) - target_SB_imag)
                scan.append({
                    "R_cut": R_cut,
                    "Im_SB_L": exp_SE,
                    "target": target_SB_imag,
                    "rel_err_to_target": rel_err,
                    "boundary_term": bdy_term,
                    "exact_ward_with_bdy_err": ward_residual,
                    "Z_holo_over_Z_svd": float(Z_holo / Z_num),
                    "holo_vs_svd_Im_SB_diff": float(abs(exp_SE_holo - exp_SE)),
                    "holo_vs_svd_bdy_diff": float(abs(bdy_holo - bdy_term)),
                    "grid_refine_rel_err_diff": float(abs(rel_err - rel_err_ref)),
                })
        results_bos[f"D={D}"] = {
            "convergent_KS": bool(D > 4),
            "target_Im_SB_L": target_SB_imag,
            "scan": scan,
        }

    # Marginal D=4 logarithmic-divergence counterexample (Z_R ~ c ln R diverges while nu - <S_E>_R = (1/4) d(ln Z_R)/d(ln R) -> 0)
    M_d4_svd, _ = _build_nt_3d_measures(4, u0, u1, u2, dOmega)
    M_d4_svd_r, _ = _build_nt_3d_measures(4, u0_r, u1_r, u2_r, dOmega_r)
    d4_log_counterexample = []
    for R_log in [1.0e3, 1.0e4, 1.0e5, 1.0e6]:
        x_l = Q_3d * (R_log ** 4)
        I0_l, I1_l = _eval_gamma_integrals(x_l, 3.0)
        Z_l = float(np.sum(M_d4_svd * I0_l))
        S_l = float(np.sum(M_d4_svd * I1_l))
        B_l = float(np.sum(M_d4_svd * np.exp(-x_l)))
        x_lr = Q_3d_r * (R_log ** 4)
        I0_lr, I1_lr = _eval_gamma_integrals(x_lr, 3.0)
        Z_lr = float(np.sum(M_d4_svd_r * I0_lr))
        S_lr = float(np.sum(M_d4_svd_r * I1_lr))
        Z_scaled = float(Z_l * (R_log ** 12) / 24.0)
        d4_log_counterexample.append({
            "R_cut": R_log,
            "Z_R_unnormalized": Z_scaled,
            "three_minus_SE_R": float(3.0 - S_l / Z_l),
            "boundary_term": float(B_l / Z_l),
            "exact_ward_with_bdy_err": float(abs((S_l / Z_l + B_l / Z_l) - 3.0)),
            "grid_refine_diff": float(abs((S_l / Z_l) - (S_lr / Z_lr))),
        })
    results_bos["D=4_log_divergence_counterexample"] = d4_log_counterexample

    # Negative Control A: IR mass term +(eps/2) R^2 on exact NT SVD measure + holomorphic 1/3 & refinement check
    ir_mass_controls = {}
    eps_val = 0.25

    def _eval_ir_mass(D_ir, u0_g, u1_g, u2_g, dOm_g, Q_g, n_rad):
        M_s, M_h = _build_nt_3d_measures(D_ir, u0_g, u1_g, u2_g, dOm_g)
        xr, wr = np.polynomial.legendre.leggauss(n_rad)
        u_r = 0.5 * math.pi * 0.5 * (xr + 1.0)
        du_r = 0.5 * math.pi * 0.5 * wr
        R_g = 2.0 * np.tan(u_r)
        dR_g = 2.0 * du_r / (np.cos(u_r) ** 2)
        Z_m = S4_m = S2_m = 0.0
        Z_h = S4_h = 0.0
        for Rv, dRv in zip(R_g, dR_g):
            log_w = (3 * D_ir - 1) * math.log(Rv) - 0.5 * eps_val * (Rv ** 2) + math.log(dRv)
            if log_w < -700.0:
                continue
            w_rad = math.exp(log_w)
            expQ = np.exp(-Q_g * (Rv ** 4))
            z_a = float(np.sum(M_s * expQ))
            s4_a = float(np.sum(M_s * (Q_g * (Rv ** 4)) * expQ))
            Z_m += w_rad * z_a
            S4_m += w_rad * s4_a
            S2_m += w_rad * (0.5 * eps_val * (Rv ** 2)) * z_a
            Z_h += w_rad * float(np.sum(M_h * expQ))
            S4_h += w_rad * float(np.sum(M_h * (Q_g * (Rv ** 4)) * expQ))
        return S4_m / Z_m, S2_m / Z_m, Z_h / Z_m, S4_h / Z_h

    for D in [4, 6]:
        exp_S4, exp_S2, z_ratio_h, exp_S4_h = _eval_ir_mass(D, u0, u1, u2, dOmega, Q_3d, 120)
        exp_S4_ref, _, _, _ = _eval_ir_mass(D, u0_r, u1_r, u2_r, dOmega_r, Q_3d_r, 240)
        ir_mass_controls[f"D={D},eps={eps_val}"] = {
            "Im_SB_quartic": float(exp_S4),
            "S2_mass_expectation": float(exp_S2),
            "unperturbed_target": float(0.75 * D),
            "shifted_ward_residual": float(abs((exp_S4 + 0.5 * exp_S2) - 0.75 * D)),
            "anomaly_shift": float(0.75 * D - exp_S4),
            "Z_holo_over_Z_svd": float(z_ratio_h),
            "holo_vs_svd_S4_diff": float(abs(exp_S4_h - exp_S4)),
            "grid_refine_S4_diff": float(abs(exp_S4 - exp_S4_ref)),
        }

    # Negative Control B: Omitting Delta_FP on D=6 (asymmetric ur0 >= eps_ang cutoff on full octant)
    n_nf = 120
    xg_nf, wg_nf = np.polynomial.legendre.leggauss(n_nf)
    s_nf = 0.5 * (xg_nf + 1.0)
    ds_nf = 0.5 * wg_nf
    num_nf = s_nf ** 3.0
    den_nf = num_nf + (1.0 - s_nf) ** 3.0
    t_nf = 0.5 * math.pi * (num_nf / den_nf)
    dt_nf = 0.5 * math.pi * (3.0 * (s_nf ** 2.0) * ((1.0 - s_nf) ** 2.0) / (den_nf ** 2)) * ds_nf
    TH_nf, PH_nf = np.meshgrid(t_nf, t_nf, indexing="ij")
    W_nf = np.outer(dt_nf, dt_nf)
    ur0_nf = np.cos(TH_nf)
    us1_nf = np.sin(TH_nf) * np.cos(PH_nf)
    us2_nf = np.sin(TH_nf) * np.sin(PH_nf)
    Q_nf = 0.25 * ((ur0_nf ** 2) * (us1_nf ** 2 + us2_nf ** 2) + (us1_nf ** 2) * (us2_nf ** 2))
    D_neg = 6
    nu_no_fp = 0.25 * (3 * D_neg - 2 * (D_neg - 1))
    omitted_fp_ctrl = []
    for eps_ang in [1e-1, 1e-2, 1e-3]:
        mask_ir = ur0_nf >= eps_ang
        M_no_fp = np.where(
            mask_ir,
            (ur0_nf ** (2 - (D_neg - 1))) * ((us1_nf * us2_nf) ** (D_neg - 3)) * np.abs(us1_nf ** 2 - us2_nf ** 2) * np.sin(TH_nf) * W_nf,
            0.0,
        )
        I0_nf = np.where(mask_ir, (Q_nf ** (-nu_no_fp)) * gamma_fn(nu_no_fp), 0.0)
        I1_nf = np.where(mask_ir, (Q_nf ** (-nu_no_fp)) * gamma_fn(nu_no_fp + 1.0), 0.0)
        Z_nf = float(np.sum(M_no_fp * I0_nf))
        S_nf = float(np.sum(M_no_fp * I1_nf))
        omitted_fp_ctrl.append({
            "ur0_min_cutoff": eps_ang,
            "Z_diverging_no_FP": Z_nf,
            "Im_SB_no_FP": S_nf / Z_nf,
            "wrong_target_missing_FP_deg": nu_no_fp,
            "true_D6_target": 4.5,
        })

    # Negative Control C: Non-convergent contours on D=6 radial slice
    nonconv_contour_ctrl = {}
    q_real = 0.25 * (1.0 * (1.44 + 0.64) - 1.44 * 0.64)
    xr_c, wr_c = np.polynomial.legendre.leggauss(200)
    u_c = 0.5 * (xr_c + 1.0)
    du_c = 0.5 * wr_c
    for cname, exponent_coeff in [
        ("NT_convergent_contour", -q_real + 0.0j),
        ("real_Lorentzian_oscillatory", 1j * q_real),
        ("wrong_sign_explosive_contour", +0.15 * q_real + 1j * q_real),
    ]:
        rows_c = []
        nu_c = 4.5
        for Rc in [2.0, 3.0, 4.0]:
            Tmax = Rc ** 4
            t_pts = Tmax * u_c
            dt_pts = Tmax * du_c
            w_t = (t_pts ** (nu_c - 1.0)) * np.exp(exponent_coeff * t_pts) * dt_pts
            Z_r = complex(np.sum(w_t))
            S_r = complex(np.sum((-exponent_coeff * t_pts) * w_t))
            B_r = (Tmax ** nu_c) * np.exp(exponent_coeff * Tmax)
            exp_val = S_r / Z_r
            bdy_val = B_r / Z_r
            rows_c.append({
                "R_cut": Rc,
                "exp_Seff_real": float(exp_val.real),
                "exp_Seff_imag": float(exp_val.imag),
                "abs_boundary_term": float(abs(bdy_val)),
                "dist_from_target_4p5": float(abs(exp_val - nu_c)),
                "exact_ward_with_bdy_err": float(abs((exp_val + bdy_val) - nu_c)),
            })
        nonconv_contour_ctrl[cname] = rows_c

    return results_bos, ir_mass_controls, omitted_fp_ctrl, nonconv_contour_ctrl


def audit_n2_susy_pfaffian_convergence():
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

    eps3 = np.zeros((3, 3, 3), dtype=float)
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0

    def build_yukawa_M(D, a_mat):
        if D == 3:
            CGs = [sy @ sx, sy @ sy, sy @ sz]
            NF = 2
            M = np.zeros((3 * NF, 3 * NF), dtype=complex)
            for mu in range(3):
                F_mu = np.tensordot(eps3, a_mat[mu], axes=([2], [0]))
                M += np.kron(F_mu, CGs[mu])
            return M, NF
        if D == 4:
            G1 = np.kron(sx, sx)
            G2 = np.kron(sx, sy)
            G3 = np.kron(sx, sz)
            G4 = np.kron(sy, I2)
            paulis = [I2, sx, sy, sz]
            CGs = None
            for a in paulis:
                for b in paulis:
                    Cc = np.kron(a, b)
                    if all(np.allclose((Cc @ g).T, Cc @ g) for g in [G1, G2, G3, G4]):
                        CGs = [Cc @ g for g in [G1, G2, G3, G4]]
                        break
                if CGs is not None:
                    break
            NF = 4
            M = np.zeros((3 * NF, 3 * NF), dtype=complex)
            for mu in range(4):
                F_mu = np.tensordot(eps3, a_mat[mu], axes=([2], [0]))
                M += np.kron(F_mu, CGs[mu])
            return M, NF
        if D == 6:
            Sigs = [
                np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz),
                np.kron(sy, I2), np.kron(sz, I2), 1j * np.eye(4, dtype=complex),
            ]
            B = np.zeros((12, 12), dtype=complex)
            for mu in range(6):
                F_mu = np.tensordot(eps3, a_mat[mu], axes=([2], [0]))
                B += np.kron(F_mu, Sigs[mu])
            M = np.block([[np.zeros((12, 12), dtype=complex), B], [-B.T, np.zeros((12, 12), dtype=complex)]])
            return M, 8
        if D == 10:
            triples = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]
            e_oct = []
            for p_idx in range(1, 8):
                L = np.zeros((8, 8), dtype=float)
                L[p_idx, 0] = 1.0
                L[0, p_idx] = -1.0
                for a_t, b_t, c_t in triples:
                    if p_idx == a_t:
                        L[c_t, b_t] = 1.0
                        L[b_t, c_t] = -1.0
                    elif p_idx == b_t:
                        L[a_t, c_t] = 1.0
                        L[c_t, a_t] = -1.0
                    elif p_idx == c_t:
                        L[b_t, a_t] = 1.0
                        L[a_t, b_t] = -1.0
                e_oct.append(L)
            I8 = np.eye(8, dtype=float)
            Z8 = np.zeros((8, 8), dtype=float)
            gammas = [np.block([[Z8, ek], [ek.T, Z8]]).astype(complex) for ek in e_oct]
            gammas.append(np.block([[Z8, I8], [I8, Z8]]).astype(complex))
            gammas.append(np.block([[I8, Z8], [Z8, -I8]]).astype(complex))
            gammas.append(1j * np.eye(16, dtype=complex))
            for idx_a in range(9):
                for idx_b in range(9):
                    ac = gammas[idx_a] @ gammas[idx_b] + gammas[idx_b] @ gammas[idx_a]
                    expected = (2.0 if idx_a == idx_b else 0.0) * np.eye(16)
                    assert np.allclose(ac, expected, atol=1e-13)
            for idx_a in range(10):
                assert np.allclose(gammas[idx_a].T, gammas[idx_a], atol=1e-13)
            NF = 16
            M = np.zeros((3 * NF, 3 * NF), dtype=complex)
            for mu in range(10):
                F_mu = np.tensordot(eps3, a_mat[mu], axes=([2], [0]))
                M += np.kron(F_mu, gammas[mu])
            return M, NF
        raise ValueError(D)

    rng = np.random.default_rng(20260902)
    susy_results = {}
    for D in [3, 4, 6, 10]:
        u_col = rng.standard_normal(D)
        v_col0 = rng.standard_normal(D)
        v_col1 = rng.standard_normal(D)
        a_test = np.column_stack([v_col0, v_col1, u_col])
        M_test, NF = build_yukawa_M(D, a_test)
        antisym_err = float(np.max(np.abs(M_test + M_test.T)))

        vals_pf = []
        for sig1 in [10.0, 100.0]:
            a_s = np.column_stack([v_col0 / sig1, v_col1 / sig1, u_col * sig1])
            M_s, _ = build_yukawa_M(D, a_s)
            _, logabsdet = np.linalg.slogdet(M_s)
            vals_pf.append((sig1, 0.5 * logabsdet))
        pf_exponent = float((vals_pf[1][1] - vals_pf[0][1]) / math.log(10.0))
        total_flat_exp = float((3.0 - D) + pf_exponent)
        converges = bool(total_flat_exp < -1.0)

        _, ld1 = np.linalg.slogdet(M_test)
        M_2, _ = build_yukawa_M(D, 2.0 * a_test)
        _, ld2 = np.linalg.slogdet(M_2)
        homog_deg = float(0.5 * (ld2 - ld1) / math.log(2.0))

        susy_results[f"D={D},NF={NF}"] = {
            "antisym_err": antisym_err,
            "homog_degree_Pf": homog_deg,
            "expected_homog_deg": 1.5 * NF,
            "flat_dir_Pf_exponent": pf_exponent,
            "expected_Pf_exp": -0.5 * NF,
            "total_flat_integrand_exp": total_flat_exp,
            "converges_KS": converges,
        }

    def pfaffian_exact(M):
        A_m = np.array(M, dtype=complex, copy=True)
        n = A_m.shape[0]
        pf = 1.0 + 0.0j
        for k in range(0, n, 2):
            idx = k + 1 + int(np.argmax(np.abs(A_m[k + 1 :, k])))
            if abs(A_m[idx, k]) < 1e-15:
                return 0.0 + 0.0j
            if idx != k + 1:
                A_m[[k + 1, idx], :] = A_m[[idx, k + 1], :]
                A_m[:, [k + 1, idx]] = A_m[:, [idx, k + 1]]
                pf = -pf
            pf *= A_m[k, k + 1]
            if k + 2 < n:
                tau = A_m[k, k + 2 :] / A_m[k, k + 1]
                v = A_m[k + 1, k + 2 :]
                A_m[k + 2 :, k + 2 :] += np.outer(v, tau) - np.outer(tau, v)
        return pf

    alpha_nt = 3.0 * math.pi / 8.0
    beta_nt = -math.pi / 8.0
    signed_pf_checks = {}
    for D_chk in [3, 4]:
        real_errs = []
        nt_errs = []
        for _ in range(5):
            r0 = float(rng.uniform(0.5, 2.0))
            xy = rng.standard_normal((D_chk - 1, 2))
            sv = np.linalg.svd(xy, compute_uv=False)
            A_gf = np.zeros((D_chk, 3), dtype=complex)
            A_gf[0, 2] = r0
            A_gf[1:, :2] = xy
            M_r, _ = build_yukawa_M(D_chk, A_gf)
            pf_r = pfaffian_exact(M_r)
            A_nt = A_gf.copy()
            A_nt[0, :] *= np.exp(1j * alpha_nt)
            A_nt[1:, :] *= np.exp(1j * beta_nt)
            M_nt, _ = build_yukawa_M(D_chk, A_nt)
            pf_nt = pfaffian_exact(M_nt)
            if D_chk == 3:
                det_r = float(np.linalg.det(A_gf.real))
                real_errs.append(abs(pf_r - (-2.0 * det_r)) / abs(2.0 * det_r))
                nt_errs.append(abs(pf_nt - (-2.0 * det_r * np.exp(1j * (alpha_nt + 2.0 * beta_nt)))) / abs(2.0 * det_r))
            else:
                prod2 = (r0 * float(sv[0]) * float(sv[1])) ** 2
                real_errs.append(abs(pf_r - (-4.0 * prod2)) / abs(4.0 * prod2))
                nt_errs.append(abs(pf_nt - (-4.0 * prod2 * np.exp(2j * (alpha_nt + 2.0 * beta_nt)))) / abs(4.0 * prod2))
        signed_pf_checks[f"D={D_chk}"] = {
            "max_real_rel_err": float(max(real_errs)),
            "max_NT_contour_rel_err": float(max(nt_errs)),
        }
    susy_results["signed_Pf_identities"] = signed_pf_checks

    u0, u1, u2, dOmega, _, _ = _build_nt_weyl_chamber_grid(24)
    u0_r, u1_r, u2_r, dOmega_r, _, _ = _build_nt_weyl_chamber_grid(48)
    Q_3d = 0.25 * ((u0 ** 2) * (u1 ** 2 + u2 ** 2) + (u1 ** 2) * (u2 ** 2))
    Q_3d_r = 0.25 * ((u0_r ** 2) * (u1_r ** 2 + u2_r ** 2) + (u1_r ** 2) * (u2_r ** 2))

    susy_integrals = {}
    for label_s, D_s, nf_s, pf_pow in [
        ("D=4_SUSY_exact_Pf", 4, 4, 2),
        ("D=3_SUSY_absPf_neg_ctrl", 3, 2, 1),
    ]:
        nu_s = 0.75 * (D_s + 0.5 * nf_s)
        M_s_svd, M_s_holo = _build_nt_3d_measures(D_s, u0, u1, u2, dOmega, extra_pow=pf_pow)
        M_s_svd_r, _ = _build_nt_3d_measures(D_s, u0_r, u1_r, u2_r, dOmega_r, extra_pow=pf_pow)
        scan_s = []
        for R_cut in [5.0, 15.0, 40.0, 120.0, 1000.0]:
            x = Q_3d * (R_cut ** 4)
            I0, I1 = _eval_gamma_integrals(x, nu_s)
            Z_n = float(np.sum(M_s_svd * I0))
            S_n = float(np.sum(M_s_svd * I1))
            B_n = float(np.sum(M_s_svd * np.exp(-x)))
            Z_h = float(np.sum(M_s_holo * I0))
            S_h = float(np.sum(M_s_holo * I1))

            x_r = Q_3d_r * (R_cut ** 4)
            I0_r, I1_r = _eval_gamma_integrals(x_r, nu_s)
            Z_ref = float(np.sum(M_s_svd_r * I0_r))
            S_ref = float(np.sum(M_s_svd_r * I1_r))

            val = S_n / Z_n
            bdy = B_n / Z_n
            val_h = S_h / Z_h
            rel_err = abs(val - nu_s) / nu_s
            rel_err_ref = abs((S_ref / Z_ref) - nu_s) / nu_s
            scan_s.append({
                "R_cut": R_cut,
                "Im_SB_L": val,
                "target": nu_s,
                "rel_err": rel_err,
                "boundary_term": bdy,
                "exact_ward_with_bdy_err": abs((val + bdy) - nu_s),
                "Z_holo_over_Z_svd": float(Z_h / Z_n),
                "holo_vs_svd_Im_SB_diff": float(abs(val_h - val)),
                "grid_refine_rel_err_diff": float(abs(rel_err - rel_err_ref)),
            })
        susy_integrals[label_s] = {"target_Im_SB_L": nu_s, "scan": scan_s}
    susy_results["direct_SUSY_integrals"] = susy_integrals
    return susy_results


def audit_doubled_sk_virial_and_berezin():
    def grassmann_mul(a, b, n_gen):
        res = np.zeros(1 << n_gen, dtype=complex)
        nz_a = np.nonzero(a)[0]
        nz_b = np.nonzero(b)[0]
        for ma in nz_a:
            va = a[ma]
            for mb in nz_b:
                if (ma & mb) != 0:
                    continue
                inv = 0
                tmp = mb
                while tmp:
                    lsb = tmp & -tmp
                    inv += (ma & ~(lsb | (lsb - 1))).bit_count()
                    tmp ^= lsb
                sign = -1.0 if (inv & 1) else 1.0
                res[ma | mb] += sign * va * b[mb]
        return res

    def grassmann_exp(x, n_gen):
        res = np.zeros(1 << n_gen, dtype=complex)
        res[0] = 1.0
        term = res.copy()
        for k in range(1, n_gen + 1):
            term = grassmann_mul(term, x, n_gen) / float(k)
            if not np.any(term):
                break
            res += term
        return res

    berezin_results = {}
    for M_F in [2, 4]:
        n_gen = 2 * M_F
        top_mask = (1 << n_gen) - 1
        e = []
        for idx in range(n_gen):
            v = np.zeros(1 << n_gen, dtype=complex)
            v[1 << idx] = 1.0
            e.append(v)

        rng = np.random.default_rng(20260903 + M_F)
        Ap = rng.uniform(0.4, 1.5, size=(M_F, M_F))
        Ap = Ap - Ap.T
        Am = rng.uniform(0.4, 1.5, size=(M_F, M_F))
        Am = Am - Am.T

        def build_SF(mat, offset):
            S = np.zeros(1 << n_gen, dtype=complex)
            for j in range(M_F):
                for k in range(j + 1, M_F):
                    S += mat[j, k] * grassmann_mul(e[offset + j], e[offset + k], n_gen)
            return S

        SF_p = build_SF(Ap, 0)
        SF_m = build_SF(Am, M_F)
        dSF = SF_p - SF_m
        exp_i_dSF = grassmann_exp(1j * dSF, n_gen)

        K_delta = np.zeros(1 << n_gen, dtype=complex)
        K_delta[0] = 1.0
        for j in range(M_F):
            K_delta = grassmann_mul(K_delta, e[j] - e[M_F + j], n_gen)
        exp_eq = grassmann_exp(1j * (SF_p - build_SF(Ap, M_F)), n_gen)
        Z_delta_eq = complex(grassmann_mul(K_delta, exp_eq, n_gen)[top_mask])
        Z_delta_neq = complex(grassmann_mul(K_delta, exp_i_dSF, n_gen)[top_mask])
        num_delta_neq = complex(grassmann_mul(K_delta, grassmann_mul(dSF, exp_i_dSF, n_gen), n_gen)[top_mask])
        ratio_delta_neq = num_delta_neq / Z_delta_neq

        Z_p0 = complex(exp_i_dSF[top_mask])
        num_p0 = complex(grassmann_mul(dSF, exp_i_dSF, n_gen)[top_mask])
        ratio_p0 = num_p0 / Z_p0

        K_top = np.zeros(1 << n_gen, dtype=complex)
        K_top[top_mask] = 1.0
        Z_top = complex(grassmann_mul(K_top, exp_i_dSF, n_gen)[top_mask])
        num_top = complex(grassmann_mul(K_top, grassmann_mul(dSF, exp_i_dSF, n_gen), n_gen)[top_mask])
        Z_top_pert = complex(grassmann_mul(K_top, grassmann_exp(1j * (1.3 * SF_p - SF_m), n_gen), n_gen)[top_mask])

        Omega_F = 1.25
        bilin = np.zeros(1 << n_gen, dtype=complex)
        for j in range(M_F):
            bilin += grassmann_mul(e[j], e[M_F + j], n_gen)
        K_dim = grassmann_exp(1j * Omega_F * bilin, n_gen)
        Z_dim_eq = complex(grassmann_mul(K_dim, exp_eq, n_gen)[top_mask])
        num_dim_eq = complex(grassmann_mul(K_dim, grassmann_mul(SF_p - build_SF(Ap, M_F), exp_eq, n_gen), n_gen)[top_mask])
        exp_eq_scaled = grassmann_exp(1j * 1.3 * (SF_p - build_SF(Ap, M_F)), n_gen)
        Z_dim_eq_scaled = complex(grassmann_mul(K_dim, exp_eq_scaled, n_gen)[top_mask])
        corr_01 = complex(grassmann_mul(K_dim, grassmann_mul(grassmann_mul(e[0], e[1], n_gen), exp_eq, n_gen), n_gen)[top_mask]) / Z_dim_eq

        K_sk1 = (Omega_F ** (2 * M_F)) * K_top + (Omega_F ** M_F) * K_delta
        Z_sk1_eq = complex(grassmann_mul(K_sk1, exp_eq, n_gen)[top_mask])
        Z_sk1_eq_scaled = complex(grassmann_mul(K_sk1, exp_eq_scaled, n_gen)[top_mask])
        num_sk1_eq = complex(grassmann_mul(K_sk1, grassmann_mul(SF_p - build_SF(Ap, M_F), exp_eq, n_gen), n_gen)[top_mask])
        exp_large_diff = grassmann_exp(1j * 10.0 * dSF, n_gen)
        Z_sk1_large_diff = complex(grassmann_mul(K_sk1, exp_large_diff, n_gen)[top_mask])
        sk3_ratio_large_diff = abs(Z_sk1_large_diff / Z_sk1_eq)

        berezin_results[f"M_F={M_F}"] = {
            "delta_equal_A_Z": float(abs(Z_delta_eq)),
            "delta_unequal_A_ratio": [float(ratio_delta_neq.real), float(ratio_delta_neq.imag)],
            "delta_expected_imag": -0.5 * M_F,
            "delta_ward_err": float(abs(ratio_delta_neq - (-0.5j * M_F))),
            "p0_ratio": [float(ratio_p0.real), float(ratio_p0.imag)],
            "p0_ward_err": float(abs(ratio_p0 - (-1.0j * M_F))),
            "top_form_Z": [float(Z_top.real), float(Z_top.imag)],
            "top_form_dSF": float(abs(num_top)),
            "top_form_dynamical_sensitivity": float(abs(Z_top_pert - Z_top)),
            "naive_exp_gluing_Z_eq": [float(Z_dim_eq.real), float(Z_dim_eq.imag)],
            "naive_exp_gluing_SK1_dSF_VIOLATION": float(abs(num_dim_eq)),
            "naive_exp_gluing_Z_A_dependence": float(abs(Z_dim_eq_scaled - Z_dim_eq)),
            "naive_exp_gluing_corr_01_abs": float(abs(corr_01)),
            "sk1_superpos_Z_const_err": float(abs(Z_sk1_eq_scaled - Z_sk1_eq)),
            "sk1_superpos_dSF_err": float(abs(num_sk1_eq)),
            "sk1_superpos_SK3_blowup_ratio_at_10x": float(sk3_ratio_large_diff),
        }

    # Bosonic singular negative-degree kernel edge case
    singular_edge_results = {}
    n_dim = 6
    for kappa in [-2.0, -5.5, -6.0]:
        rows = []
        for eps in [1e-1, 1e-3, 1e-6, 1e-10]:
            if abs(n_dim + kappa) < 1e-12:
                Z_e = 0.25 * float(exp1(eps ** 4))
                S4_e = 0.25 * math.exp(-(eps ** 4))
                uv_bdy = 0.25 * math.exp(-(eps ** 4)) / Z_e
                exp_r4 = S4_e / Z_e
            else:
                a = 0.25 * (n_dim + kappa)
                x = eps ** 4
                Z_e = 0.25 * float(gammaincc(a, x) * gamma_fn(a))
                S4_e = 0.25 * float(gammaincc(a + 1.0, x) * gamma_fn(a + 1.0))
                exp_r4 = S4_e / Z_e
                uv_bdy = 0.25 * (x ** a) * math.exp(-x) / Z_e
            rows.append({
                "eps": eps, "Z": Z_e, "exp_r4": exp_r4,
                "uv_bdy": uv_bdy,
                "ward_check_err": abs(exp_r4 - (0.25 * (n_dim + kappa) + uv_bdy)),
            })
        singular_edge_results[f"n={n_dim},kappa={kappa}"] = rows

    # Explicit N=2 doubled SK constructive positive control with dimensionful gluing
    I2 = np.eye(2, dtype=complex)
    SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    SY = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

    beta = 0.8
    Omega = 1.5
    dt = 0.5
    g_coup = 0.45
    H_B = Omega * (np.kron(SZ, I2) + 0.7 * np.kron(I2, SZ) + 0.35 * np.kron(SX, SX) + 0.2 * np.kron(SY, SY))
    evals_B, evecs_B = eigh(H_B)
    rho_B = expm(-beta * H_B)
    rho_B = rho_B / np.trace(rho_B)
    V_B = herm(np.kron(SX, I2) + 0.6 * np.kron(I2, SX) + 0.4 * np.kron(SZ, SY))

    V_eig = evecs_B.conj().T @ V_B @ evecs_B
    p_eig = np.exp(-beta * evals_B)
    p_eig /= np.sum(p_eig)
    max_kms_err = 0.0
    for a in range(4):
        for b in range(4):
            w_ab = evals_B[b] - evals_B[a]
            if abs(V_eig[a, b]) > 1e-10:
                c_gt = p_eig[a] * (abs(V_eig[a, b]) ** 2)
                c_lt = p_eig[b] * (abs(V_eig[b, a]) ** 2)
                max_kms_err = max(max_kms_err, abs(c_lt - math.exp(-beta * w_ab) * c_gt) / max(c_gt, 1e-15))

    H_tot = np.kron(I2, H_B) + g_coup * np.kron(SZ, V_B)
    U_step = expm(-1j * dt * H_tot)
    U_z = {
        +1.0: expm(-1j * dt * (H_B + g_coup * V_B)),
        -1.0: expm(-1j * dt * (H_B - g_coup * V_B)),
    }
    vals = [1.0, -1.0]
    W2 = np.zeros((2, 2, 2, 2, 2, 2, 2, 2), dtype=complex)
    sk1_max = 0.0
    sk2_max = 0.0
    sk3_min_damp = math.inf
    for i1 in range(2):
        for i2 in range(2):
            for j1 in range(2):
                for j2 in range(2):
                    F_val = complex(np.trace(U_z[vals[i2]] @ U_z[vals[i1]] @ rho_B @ U_z[vals[j1]].conj().T @ U_z[vals[j2]].conj().T))
                    W2[i1, i1, i2, i2, j1, j1, j2, j2] = F_val
                    if i1 == j1 and i2 == j2:
                        sk1_max = max(sk1_max, abs(F_val - 1.0))
                    sk3_min_damp = min(sk3_min_damp, -math.log(min(max(abs(F_val), 1e-30), 1.0 + 1e-12)))
                    F_swap = complex(np.trace(U_z[vals[j2]] @ U_z[vals[j1]] @ rho_B @ U_z[vals[i1]].conj().T @ U_z[vals[i2]].conj().T))
                    sk2_max = max(sk2_max, abs(F_swap - np.conj(F_val)))

    W2_mat = herm(W2.reshape(16, 16))
    min_eig_W2 = float(np.min(eigh(W2_mat, eigvals_only=True)))
    tr_o2 = np.einsum("abckdefk->abcdef", W2)
    W1 = tr_o2[:, :, 0, :, :, 0].reshape(4, 4)
    W1_x_I2 = np.einsum("abde,cf->abcdef", W1.reshape(2, 2, 2, 2), I2)
    caus_2_err = float(np.linalg.norm((tr_o2 - W1_x_I2).reshape(8, 8), ord="fro"))
    caus_1_err = float(np.linalg.norm(np.einsum("akbk->ab", W1.reshape(2, 2, 2, 2)) - I2, ord="fro"))
    offdiag_nonunit = float(abs(W2[0, 0, 1, 1, 1, 1, 0, 0] - 1.0))

    J_bath = [
        0.5 * (np.kron(SX, I2) + np.kron(I2, SX)),
        0.5 * (np.kron(SY, I2) + np.kron(I2, SY)),
        0.5 * (np.kron(SZ, I2) + np.kron(I2, SZ)),
    ]
    H_su2_inv = Omega * sum(J @ J for J in J_bath)
    H_coup_su2 = g_coup * sum(np.kron(pa, Jb) for pa, Jb in zip([SX, SY, SZ], J_bath))
    su2_cov_err = 0.0
    for pa, Jb in zip([SX, SY, SZ], J_bath):
        Q_a = 0.5 * np.kron(pa, np.eye(4, dtype=complex)) + np.kron(I2, Jb)
        su2_cov_err = max(
            su2_cov_err,
            float(np.linalg.norm(Q_a @ (np.kron(I2, H_su2_inv) + H_coup_su2) - (np.kron(I2, H_su2_inv) + H_coup_su2) @ Q_a, "fro")),
        )
    # Genuine SK1 bulk-coupling perturbation audit on the doubled SK contour:
    # non-commuting bulk bath operator V_bulk tested both via mid-contour branch difference
    # <V_bulk^+ - V_bulk^->_SK (vanishes on diagonal z^+=z^-, nonzero off-diagonal) and via
    # direct common-coupling derivative d Z_SK[g_B, g_B] / d g_B under H_B -> H_B +/- dg V_bulk.
    V_bulk = herm(np.kron(SY, SZ) + 0.5 * np.kron(SX, I2))
    sk1_bulk_branch_diff_err = 0.0
    sk1_bulk_branch_offdiag_signal = 0.0
    for i1 in range(2):
        for i2 in range(2):
            for j1 in range(2):
                for j2 in range(2):
                    val_p = complex(np.trace(U_z[vals[i2]] @ V_bulk @ U_z[vals[i1]] @ rho_B @ U_z[vals[j1]].conj().T @ U_z[vals[j2]].conj().T))
                    val_m = complex(np.trace(U_z[vals[i2]] @ U_z[vals[i1]] @ rho_B @ U_z[vals[j1]].conj().T @ V_bulk @ U_z[vals[j2]].conj().T))
                    diff_pm = abs(val_p - val_m)
                    if i1 == j1 and i2 == j2:
                        sk1_bulk_branch_diff_err = max(sk1_bulk_branch_diff_err, diff_pm)
                    else:
                        sk1_bulk_branch_offdiag_signal = max(sk1_bulk_branch_offdiag_signal, diff_pm)

    dg_bulk = 1e-3
    def _eval_diag_Z_sk_fixed_rho(dg_shift):
        # Hold initial bath state rho_B strictly fixed; perturb only the real-time branches U_+(t), U_-(t)
        H_Bp = H_B + dg_shift * V_bulk
        Uz_p = {
            +1.0: expm(-1j * dt * (H_Bp + g_coup * V_B)),
            -1.0: expm(-1j * dt * (H_Bp - g_coup * V_B)),
        }
        return [
            complex(np.trace(Uz_p[z2] @ Uz_p[z1] @ rho_B @ Uz_p[z1].conj().T @ Uz_p[z2].conj().T))
            for z1 in vals for z2 in vals
        ]

    z_plus = _eval_diag_Z_sk_fixed_rho(+dg_bulk)
    z_minus = _eval_diag_Z_sk_fixed_rho(-dg_bulk)
    sk1_bulk_dZ_dg_fd_err = max(abs(zp - zm) / (2.0 * dg_bulk) for zp, zm in zip(z_plus, z_minus))

    constructive_control = {
        "beta": beta, "Omega": Omega, "dt": dt, "g_coup": g_coup,
        "SK1_Z_err": float(sk1_max),
        "SK1_bulk_branch_diff_err": float(sk1_bulk_branch_diff_err),
        "SK1_bulk_coupling_fixed_rho_dZ_dg_fd_err": float(sk1_bulk_dZ_dg_fd_err),
        "SK1_bulk_branch_offdiag_signal": float(sk1_bulk_branch_offdiag_signal),
        "SK2_conj_err": float(sk2_max),
        "scalar_damping_min": float(sk3_min_damp),
        "KMS_max_rel_err": float(max_kms_err),
        "W2_choi_min_eig": min_eig_W2,
        "causality_step2_err": caus_2_err,
        "causality_step1_err": caus_1_err,
        "offdiag_nontriviality": offdiag_nonunit,
        "SU2_gauge_covariance_err": float(su2_cov_err),
    }

    return berezin_results, singular_edge_results, constructive_control


def audit_knt_band_diagonal_causality():
    rng = np.random.default_rng(20260904)
    N = 16
    n_blk = 4
    alphas = np.linspace(-3.0, 3.0, N)
    A0 = np.diag(alphas)
    Ai = herm(rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N)))
    comm_mat = A0 @ Ai - Ai @ A0
    diag_dropout_err = float(np.max(np.abs(np.diag(comm_mat))))

    m2_ir = 0.5
    V_mat = np.zeros((N, N), dtype=float)
    for j in range(N):
        for k in range(N):
            V_mat[j, k] = 1.0 / ((alphas[j] - alphas[k]) ** 2 + m2_ir)
    n_slices = N - n_blk + 1
    C_quad = np.zeros((n_slices, n_slices), dtype=float)
    for a in range(n_slices):
        for b in range(n_slices):
            lo = max(a, b)
            hi = min(a + n_blk, b + n_blk)
            if lo < hi:
                cov = 0.0
                for j in range(lo, hi):
                    cov += 2.0 * (V_mat[j, j] ** 2)
                    for k in range(j + 1, hi):
                        cov += 4.0 * (V_mat[j, k] ** 2)
                C_quad[a, b] = cov
    max_beyond_block_quad = 0.0
    min_within_block_quad = math.inf
    for a in range(n_slices):
        for b in range(n_slices):
            if abs(a - b) >= n_blk:
                max_beyond_block_quad = max(max_beyond_block_quad, abs(C_quad[a, b]))
            elif abs(a - b) == n_blk - 1:
                min_within_block_quad = min(min_within_block_quad, C_quad[a, b])

    N_q = 6
    nb_q = 2
    ns_q = N_q - nb_q + 1
    A0_q = np.diag(np.linspace(-2.0, 2.0, N_q))
    n_samp = 12000
    g_quart = 0.35
    m2_q = 1.0
    a0_vec = np.diag(A0_q)
    sig_q = np.zeros((N_q, N_q), dtype=float)
    for j in range(N_q):
        for k in range(N_q):
            sig_q[j, k] = 1.0 / math.sqrt((a0_vec[j] - a0_vec[k]) ** 2 + m2_q)

    O_samples = np.zeros((n_samp, ns_q), dtype=float)
    log_w = np.zeros(n_samp, dtype=float)
    S_L_samples = np.zeros(n_samp, dtype=float)
    for s_idx in range(n_samp):
        mats = []
        for _ in range(2):
            R = rng.standard_normal((N_q, N_q))
            I_m = rng.standard_normal((N_q, N_q))
            M = np.zeros((N_q, N_q), dtype=complex)
            for j in range(N_q):
                M[j, j] = sig_q[j, j] * R[j, j]
                for k in range(j + 1, N_q):
                    val = (sig_q[j, k] / math.sqrt(2.0)) * (R[j, k] + 1j * I_m[j, k])
                    M[j, k] = val
                    M[k, j] = np.conj(val)
            mats.append(M)
        C12 = mats[0] @ mats[1] - mats[1] @ mats[0]
        V4 = -0.5 * g_quart * float(np.real(np.trace(C12 @ C12)))
        C01 = A0_q @ mats[0] - mats[0] @ A0_q
        C02 = A0_q @ mats[1] - mats[1] @ A0_q
        K0 = -0.5 * float(np.real(np.trace(C01 @ C01) + np.trace(C02 @ C02)))
        S_L_samples[s_idx] = K0 - V4
        log_w[s_idx] = -V4
        for a in range(ns_q):
            b1 = mats[0][a : a + nb_q, a : a + nb_q]
            b2 = mats[1][a : a + nb_q, a : a + nb_q]
            O_samples[s_idx, a] = float(np.real(np.trace(b1 @ b1) + np.trace(b2 @ b2)))

    log_w -= np.max(log_w)
    w_q = np.exp(log_w)
    w_q /= np.sum(w_q)
    ess = float(1.0 / np.sum(w_q ** 2))

    eps_J = 1e-4
    chi_eucl_fd = np.zeros((ns_q, ns_q), dtype=float)
    for a in range(ns_q):
        wp = w_q * np.exp(eps_J * O_samples[:, a])
        wp /= np.sum(wp)
        wm = w_q * np.exp(-eps_J * O_samples[:, a])
        wm /= np.sum(wm)
        chi_eucl_fd[:, a] = (wp @ O_samples - wm @ O_samples) / (2.0 * eps_J)
    mu_O = w_q @ O_samples
    dO = O_samples - mu_O[None, :]
    cov_quart = (dO.T * w_q[None, :]) @ dO
    fd_vs_cov_err = float(np.max(np.abs(chi_eucl_fd - cov_quart)))
    nonoverlap_corr_quart = float(max(abs(cov_quart[a, b]) for a in range(ns_q) for b in range(ns_q) if abs(a - b) >= nb_q))
    knt_eucl_asym = float(np.linalg.norm(chi_eucl_fd - chi_eucl_fd.T, "fro") / np.linalg.norm(chi_eucl_fd, "fro"))

    eta_L = 0.08
    w_lor = w_q * np.exp(1j * eta_L * S_L_samples)
    w_lor = w_lor / np.sum(w_lor)
    chi_lor_fd = np.zeros((ns_q, ns_q), dtype=complex)
    for a in range(ns_q):
        wp = w_lor * np.exp(1j * eps_J * O_samples[:, a])
        wp /= np.sum(wp)
        wm = w_lor * np.exp(-1j * eps_J * O_samples[:, a])
        wm /= np.sum(wm)
        chi_lor_fd[:, a] = (wp @ O_samples - wm @ O_samples) / (2.0 * eps_J)
    knt_lor_asym = float(np.linalg.norm(chi_lor_fd - chi_lor_fd.T, "fro") / np.linalg.norm(chi_lor_fd, "fro"))
    knt_lor_nonoverlap = float(max(abs(chi_lor_fd[a, b]) for a in range(ns_q) for b in range(ns_q) if abs(a - b) >= nb_q))

    omega_bfss = 1.2
    dt_bfss = 0.5
    G_R_bfss = np.zeros((ns_q, ns_q), dtype=float)
    for b in range(ns_q):
        for a in range(ns_q):
            if b > a:
                G_R_bfss[b, a] = math.sin(omega_bfss * (b - a) * dt_bfss) / omega_bfss
    bfss_causal_asym = float(np.linalg.norm(G_R_bfss - G_R_bfss.T, "fro") / np.linalg.norm(G_R_bfss, "fro"))
    bfss_retarded_upper_err = float(np.max(np.abs(np.triu(G_R_bfss))))

    J_x = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex) / math.sqrt(2.0)
    J_y = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / math.sqrt(2.0)
    J_z = np.diag([1.0, 0.0, -1.0]).astype(complex)
    basis_H = []
    for i in range(3):
        E = np.zeros((3, 3), dtype=complex)
        E[i, i] = 1.0
        basis_H.append(E)
    for i in range(3):
        for j in range(i + 1, 3):
            E1 = np.zeros((3, 3), dtype=complex)
            E1[i, j] = E1[j, i] = 1.0 / math.sqrt(2.0)
            E2 = np.zeros((3, 3), dtype=complex)
            E2[i, j] = -1j / math.sqrt(2.0)
            E2[j, i] = 1j / math.sqrt(2.0)
            basis_H.extend([E1, E2])
    Box_st = np.zeros((9, 9), dtype=float)
    T_bg = [J_z, J_x, J_y]
    etas = [-1.0, 1.0, 1.0]
    for a_i, Ea in enumerate(basis_H):
        for b_i, Eb in enumerate(basis_H):
            res = np.zeros((3, 3), dtype=complex)
            for eta_m, Tm in zip(etas, T_bg):
                res += eta_m * (Tm @ (Tm @ Eb - Eb @ Tm) - (Tm @ Eb - Eb @ Tm) @ Tm)
            Box_st[a_i, b_i] = float(np.real(np.trace(Ea.conj().T @ res)))
    steinacker_raw_asym = float(np.linalg.norm(Box_st - Box_st.T, "fro") / np.linalg.norm(Box_st, "fro"))

    return {
        "diag_dropout_err": diag_dropout_err,
        "quad_max_beyond_block_corr": max_beyond_block_quad,
        "quad_min_within_block_corr": float(min_within_block_quad),
        "quartic_ESS": ess,
        "quartic_fd_vs_cov_err": fd_vs_cov_err,
        "quartic_nonoverlap_corr_induced": nonoverlap_corr_quart,
        "quartic_knt_eucl_causal_asym": knt_eucl_asym,
        "quartic_knt_lor_fd_causal_asym": knt_lor_asym,
        "quartic_knt_lor_fd_nonoverlap": knt_lor_nonoverlap,
        "chi_lor_abs_matrix": [[float(abs(chi_lor_fd[i, j])) for j in range(ns_q)] for i in range(ns_q)],
        "G_R_bfss_matrix": [[float(G_R_bfss[i, j]) for j in range(ns_q)] for i in range(ns_q)],
        "bfss_sk_causal_asym": bfss_causal_asym,
        "bfss_sk_expected_sqrt2": math.sqrt(2.0),
        "bfss_sk_upper_tri_err": bfss_retarded_upper_err,
        "steinacker_raw_box_asym": steinacker_raw_asym,
    }


def run():
    t0 = time.perf_counter()
    fp_scaling, n2_red = check_fp_gauge_scaling_and_n2_reduction()
    bos_conv, ir_ctrl, omitted_fp, nonconv_ctrl = audit_n2_scale_anomaly_and_convergence()
    susy_pf = audit_n2_susy_pfaffian_convergence()
    berezin, singular_edge, constr_ctrl = audit_doubled_sk_virial_and_berezin()
    knt_audit = audit_knt_band_diagonal_causality()
    rt = round(time.perf_counter() - t0, 4)

    verdict = {
        "fp_gauge_exact_zero_scaling_degree": bool(
            max(abs(v["net_degree"]) for v in fp_scaling.values()) < 1e-12
        ),
        "n2_algebraic_reduction_exact": bool(
            max(v["gauge_err"] for v in n2_red.values()) < 1e-13
            and max(v["S_L_err"] for v in n2_red.values()) < 1e-13
            and max(v["fp_rel_err"] for v in n2_red.values()) < 1e-13
            and max(v["fp_nt_rel_err"] for v in n2_red.values()) < 1e-14
            and max(v["iS_L_nt_err"] for v in n2_red.values()) < 1e-14
        ),
        "bosonic_KS_boundary_converges_D6_D10_and_D4_log_counterexample": bool(
            bos_conv["D=6"]["scan"][-1]["rel_err_to_target"] < 1e-6
            and bos_conv["D=10"]["scan"][-1]["rel_err_to_target"] < 1e-12
            and bos_conv["D=4"]["scan"][-1]["rel_err_to_target"] > 0.01
            and bos_conv["D=3"]["scan"][-1]["rel_err_to_target"] > 0.10
            and bos_conv["D=2"]["scan"][-1]["rel_err_to_target"] > 0.30
            and bos_conv["D=4_log_divergence_counterexample"][-1]["Z_R_unnormalized"] > 2.0 * bos_conv["D=4_log_divergence_counterexample"][0]["Z_R_unnormalized"]
            and bos_conv["D=4_log_divergence_counterexample"][-1]["three_minus_SE_R"] < 0.025
            and bos_conv["D=4_log_divergence_counterexample"][-1]["three_minus_SE_R"] < 0.5 * bos_conv["D=4_log_divergence_counterexample"][0]["three_minus_SE_R"]
            and max(r["exact_ward_with_bdy_err"] for r in bos_conv["D=4_log_divergence_counterexample"]) < 1e-13
            and max(r["exact_ward_with_bdy_err"] for k, v in bos_conv.items() if k != "D=4_log_divergence_counterexample" for r in v["scan"]) < 1e-12
            and max(r["grid_refine_rel_err_diff"] for k, v in bos_conv.items() if k != "D=4_log_divergence_counterexample" for r in v["scan"]) < 1e-11
            and max(abs(r["Z_holo_over_Z_svd"] - 1.0 / 3.0) for k, v in bos_conv.items() if k not in ("D=2", "D=4_log_divergence_counterexample") for r in v["scan"]) < 1e-13
            and max(r["holo_vs_svd_Im_SB_diff"] for k, v in bos_conv.items() if k not in ("D=2", "D=4_log_divergence_counterexample") for r in v["scan"]) < 1e-12
            and max(r["Z_holo_over_Z_svd_cancellation"] for r in bos_conv["D=2"]["scan"]) < 1e-14
            and abs(
                math.log(bos_conv["D=6"]["scan"][-1]["boundary_term"] / bos_conv["D=6"]["scan"][-2]["boundary_term"])
                / math.log(bos_conv["D=6"]["scan"][-1]["R_cut"] / bos_conv["D=6"]["scan"][-2]["R_cut"])
                + 2.0
            ) < 0.01
            and abs(
                math.log(bos_conv["D=10"]["scan"][-1]["boundary_term"] / bos_conv["D=10"]["scan"][-2]["boundary_term"])
                / math.log(bos_conv["D=10"]["scan"][-1]["R_cut"] / bos_conv["D=10"]["scan"][-2]["R_cut"])
                + 6.0
            ) < 0.01
        ),
        "ir_mass_and_omitted_fp_and_contour_controls_exact": bool(
            max(v["shifted_ward_residual"] for v in ir_ctrl.values()) < 1e-10
            and max(abs(v["Z_holo_over_Z_svd"] - 1.0 / 3.0) for v in ir_ctrl.values()) < 1e-13
            and max(v["holo_vs_svd_S4_diff"] for v in ir_ctrl.values()) < 1e-12
            and max(v["grid_refine_S4_diff"] for v in ir_ctrl.values()) < 1e-11
            and omitted_fp[-1]["Z_diverging_no_FP"] > 10.0 * omitted_fp[0]["Z_diverging_no_FP"]
            and nonconv_ctrl["NT_convergent_contour"][-1]["dist_from_target_4p5"] < 1e-9
            and nonconv_ctrl["real_Lorentzian_oscillatory"][-1]["abs_boundary_term"] > 1.0
            and nonconv_ctrl["wrong_sign_explosive_contour"][-1]["abs_boundary_term"] > 10.0
        ),
        "susy_pfaffian_D4_converges_D3_diverges": bool(
            susy_pf["signed_Pf_identities"]["D=4"]["max_NT_contour_rel_err"] < 1e-12
            and susy_pf["signed_Pf_identities"]["D=3"]["max_NT_contour_rel_err"] < 1e-12
            and susy_pf["direct_SUSY_integrals"]["D=4_SUSY_exact_Pf"]["scan"][-1]["rel_err"] < 1e-6
            and susy_pf["direct_SUSY_integrals"]["D=3_SUSY_absPf_neg_ctrl"]["scan"][-1]["rel_err"] > 0.01
            and max(abs(r["Z_holo_over_Z_svd"] - 1.0 / 3.0) for v in susy_pf["direct_SUSY_integrals"].values() for r in v["scan"]) < 1e-13
            and max(r["holo_vs_svd_Im_SB_diff"] for v in susy_pf["direct_SUSY_integrals"].values() for r in v["scan"]) < 1e-12
            and max(r["grid_refine_rel_err_diff"] for v in susy_pf["direct_SUSY_integrals"].values() for r in v["scan"]) < 1e-11
            and abs(
                math.log(
                    susy_pf["direct_SUSY_integrals"]["D=4_SUSY_exact_Pf"]["scan"][-1]["boundary_term"]
                    / susy_pf["direct_SUSY_integrals"]["D=4_SUSY_exact_Pf"]["scan"][-2]["boundary_term"]
                )
                / math.log(
                    susy_pf["direct_SUSY_integrals"]["D=4_SUSY_exact_Pf"]["scan"][-1]["R_cut"]
                    / susy_pf["direct_SUSY_integrals"]["D=4_SUSY_exact_Pf"]["scan"][-2]["R_cut"]
                )
                + 2.0
            ) < 0.01
        ),
        "berezin_top_form_dichotomy_and_uv_log_edge_exact": bool(
            all(
                v["delta_equal_A_Z"] < 1e-14
                and v["delta_ward_err"] < 1e-13
                and v["p0_ward_err"] < 1e-13
                and v["top_form_dynamical_sensitivity"] < 1e-14
                and v["naive_exp_gluing_SK1_dSF_VIOLATION"] > 1e-3
                and v["sk1_superpos_dSF_err"] < 1e-14
                and v["sk1_superpos_SK3_blowup_ratio_at_10x"] > 1.1
                for v in berezin.values()
            )
            and berezin["M_F=4"]["sk1_superpos_SK3_blowup_ratio_at_10x"] > 10.0
            and max(r["ward_check_err"] for rows in singular_edge.values() for r in rows) < 1e-13
        ),
        "constructive_n2_sk_control_passes_all_axioms": bool(
            constr_ctrl["SK1_Z_err"] < 1e-14
            and constr_ctrl["SK1_bulk_branch_diff_err"] < 1e-14
            and constr_ctrl["SK1_bulk_coupling_fixed_rho_dZ_dg_fd_err"] < 1e-11
            and constr_ctrl["SK1_bulk_branch_offdiag_signal"] > 0.05
            and constr_ctrl["SK2_conj_err"] < 1e-14
            and constr_ctrl["scalar_damping_min"] >= -1e-14
            and constr_ctrl["KMS_max_rel_err"] < 1e-13
            and constr_ctrl["W2_choi_min_eig"] >= -1e-13
            and constr_ctrl["causality_step2_err"] < 1e-14
            and constr_ctrl["causality_step1_err"] < 1e-14
            and constr_ctrl["offdiag_nontriviality"] > 0.05
            and constr_ctrl["SU2_gauge_covariance_err"] < 1e-13
        ),
        "knt_dropout_and_symmetric_response_vs_bfss_retarded_arrow": bool(
            knt_audit["diag_dropout_err"] < 1e-15
            and knt_audit["quad_max_beyond_block_corr"] < 1e-15
            and knt_audit["quartic_nonoverlap_corr_induced"] > 1e-3
            and knt_audit["quartic_knt_eucl_causal_asym"] < 1e-7
            and knt_audit["quartic_knt_lor_fd_causal_asym"] < 1e-7
            and abs(knt_audit["bfss_sk_causal_asym"] - math.sqrt(2.0)) < 1e-14
            and knt_audit["bfss_sk_upper_tri_err"] < 1e-15
            and knt_audit["steinacker_raw_box_asym"] < 1e-14
        ),
    }

    return {
        "meta": {"module": "mod1_ikkt_scale_sk_knt", "runtime_sec": rt},
        "I_A_fp_scaling": fp_scaling,
        "I_A_n2_reduction": n2_red,
        "I_A_bosonic_convergence": bos_conv,
        "I_A_ir_mass_controls": ir_ctrl,
        "I_A_omitted_fp_neg_control": omitted_fp,
        "I_A_nonconvergent_contour_controls": nonconv_ctrl,
        "I_A_susy_pfaffians": susy_pf,
        "I_B_berezin_dichotomy": berezin,
        "I_B_singular_edge": singular_edge,
        "I_B_constructive_control": constr_ctrl,
        "I_C_knt_vs_bfss_steinacker": knt_audit,
        "verdict": verdict,
    }


if __name__ == "__main__":
    import json
    res = run()
    print(json.dumps({"meta": res["meta"], "verdict": res["verdict"]}, indent=2))
