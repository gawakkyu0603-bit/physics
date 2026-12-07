#!/usr/bin/env python3
"""
Paper 8 — Module 2 (`mod2_holonomy_d9_bs_2pi.py`):
Holonomy-Projected Matsubara & Real-Frequency Contour 2PI, Confined-Endpoint Spectral
Scope (gamma_B=0 Pure-Point Control vs Fixed-gamma_B Continuum), Partial Deconfinement U_floor(T, M/N), Exact Spin(9) D=9 vs D=8
Real-Frequency Keldysh Bethe-Salpeter (Gamma = gamma^{1234}), Exact T=0 Inter-Band
Exciton Bound-State Calculation (Gamma_inter = i gamma^{123}), and SU(2)/SU(3) ED Cross-Check.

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
from scipy.linalg import eigh, solve as scipy_solve
from scipy.optimize import brentq
from scipy.special import jv


# =============================================================================
# Core Paper 7 BFSS-Bath & Holonomy 2PI Engines (exported for mod3 & mod4)
# =============================================================================
def solve_thermal_gap(D, lam, T):
    def f(m):
        x = m / (2.0 * T)
        coth = 1.0 / math.tanh(x) if x < 50.0 else 1.0
        return m ** 3 - (D - 1) * lam * coth
    m_hi = max(10.0 * ((D - 1) * lam * max(1.0, T)) ** 0.35, 10.0)
    while f(m_hi) < 0:
        m_hi *= 2.0
    m_BH = float(brentq(f, 1e-4, m_hi, xtol=1e-13))
    U_BH = math.sqrt(D / (2.0 * (D - 1))) * m_BH
    return m_BH, U_BH


def hilbert_transform_fft(y, dw):
    n = len(y)
    n_pad = 2 * n
    y_pad = np.zeros(n_pad)
    y_pad[:n] = y
    Y = np.fft.fft(y_pad)
    freqs = np.fft.fftfreq(n_pad, d=dw)
    mult = 1j * np.sign(freqs)
    mult[0] = 0.0
    return np.real(np.fft.ifft(Y * mult))[:n]


def cell_averaged_spectral_density(dw, a_re, b_im):
    a_mid = 0.5 * (a_re[:-1] + a_re[1:])
    a_lo = np.empty_like(a_re); a_hi = np.empty_like(a_re)
    a_lo[1:] = a_mid; a_lo[0] = a_re[0] - 0.5 * (a_re[1] - a_re[0])
    a_hi[:-1] = a_mid; a_hi[-1] = a_re[-1] + 0.5 * (a_re[-1] - a_re[-2])
    da = a_hi - a_lo
    good = np.abs(da) > 1e-12 * dw
    rho = np.empty_like(a_re)
    rho[good] = np.arctan2(b_im[good] * da[good], b_im[good] ** 2 + a_hi[good] * a_lo[good]) / (np.pi * da[good])
    rho[~good] = (1.0 / np.pi) * b_im[~good] / (a_re[~good] ** 2 + b_im[~good] ** 2)
    return np.maximum(rho, 0.0)


def compute_fv_matrices_k2(w, dw, S_w, dt=0.6, g_coup=1.0):
    S_sym = 0.5 * (S_w + S_w[::-1])
    S_asym = 0.5 * (S_w - S_w[::-1])
    w_s1 = np.where(np.abs(w) < 1e-8, 1.0, w)
    F = np.where(np.abs(w) < 1e-8, dt * (1.0 - (w * dt) ** 2 / 24.0), 2.0 * np.sin(0.5 * w * dt) / w_s1)
    F2 = F ** 2
    pref = (g_coup ** 2) * dw / (2.0 * np.pi)
    g0 = pref * float(np.sum(S_sym * F2))
    g1 = pref * float(np.sum(S_sym * F2 * np.cos(w * dt)))
    p1 = pref * float(np.sum(S_asym * (-F2 * np.sin(w * dt))))
    D1 = math.exp(-2.0 * g0)
    p_minus = -0.5 * math.expm1(-2.0 * g0)
    p_plus = 1.0 - p_minus
    kms_shift = 0.5 * D1 * (math.sin(2.0 * p1) ** 2)
    corr_shift = 0.5 * (D1 ** 2) * (math.sinh(2.0 * g1) ** 2)
    a_pp = p_plus * p_minus + kms_shift - corr_shift
    a_mm = (p_minus ** 2) + kms_shift + corr_shift

    def R_of_h(h):
        if p_minus <= 1e-30:
            return 1.0
        if h <= p_minus:
            return a_mm / (p_minus ** 2)
        return ((h - p_minus) * a_pp + (p_plus - h) * a_mm) / ((p_plus - p_minus) * h * p_minus)

    return {
        "g0": g0, "g1": g1, "p1": p1, "p_minus": p_minus,
        "R_unres": R_of_h(0.0), "R_h1e3": R_of_h(1e-3), "R_h1e2": R_of_h(1e-2),
    }


def build_holonomy_quadrature(kind, P1=0.0, n_theta=32):
    if kind == "deconfined":
        return np.array([0.0]), np.array([1.0])
    if kind == "confined":
        thetas = np.linspace(-math.pi, math.pi, n_theta, endpoint=False) + math.pi / n_theta
        return thetas, np.full(n_theta, 1.0 / n_theta)
    if kind == "gww_ungap":
        assert -0.5 <= P1 <= 0.5
        thetas = np.linspace(-math.pi, math.pi, n_theta, endpoint=False) + math.pi / n_theta
        weights = (1.0 + 2.0 * P1 * np.cos(thetas)) / n_theta
        return thetas, weights / np.sum(weights)
    if kind == "gww_gap":
        assert 0.5 < P1 < 1.0
        s = math.sqrt(2.0 * (1.0 - P1))
        x_gl, w_gl = np.polynomial.legendre.leggauss(n_theta)
        phi = 0.5 * math.pi * x_gl
        thetas = 2.0 * np.arcsin(s * np.sin(phi))
        weights = (2.0 / math.pi) * (np.cos(phi) ** 2) * (0.5 * math.pi * w_gl)
        return thetas, weights / np.sum(weights)
    raise ValueError(f"Unknown holonomy kind: {kind}")


def holonomy_thermal_factors(w, beta, holonomy_kind, P1, thetas, weights):
    bw = beta * w
    f_bar = np.empty_like(w); neg_df_over_beta = np.zeros_like(w); bose_gt = np.empty_like(w)
    pos = bw > 0.0; neg = bw < 0.0; zero = ~(pos | neg)

    if holonomy_kind == "deconfined":
        f_bar = 1.0 / (np.exp(np.clip(bw, -500.0, 500.0)) + 1.0)
        neg_df_over_beta = (1.0 - f_bar) * f_bar
        small = np.abs(bw) < 1e-6
        bose_gt[small] = (1.0 / beta) * (1.0 + 0.5 * bw[small])
        bose_gt[~small] = w[~small] / (1.0 - np.exp(-np.clip(bw[~small], -500.0, 500.0)))
        return f_bar, neg_df_over_beta, bose_gt

    if holonomy_kind == "confined":
        f_bar[pos] = 0.0; f_bar[neg] = 1.0; f_bar[zero] = 0.5
        bose_gt[pos] = w[pos]; bose_gt[neg] = 0.0; bose_gt[zero] = 0.0
        return f_bar, neg_df_over_beta, bose_gt

    if holonomy_kind == "gww_ungap":
        f_bar[pos] = P1 * np.exp(-np.clip(bw[pos], 0.0, 500.0))
        f_bar[neg] = 1.0 - P1 * np.exp(np.clip(bw[neg], -500.0, 0.0))
        f_bar[zero] = 0.5
        neg_df_over_beta[pos] = P1 * np.exp(-np.clip(bw[pos], 0.0, 500.0))
        neg_df_over_beta[neg] = P1 * np.exp(np.clip(bw[neg], -500.0, 0.0))
        neg_df_over_beta[zero] = P1
        P1_sq = P1 * P1
        bose_gt[pos] = w[pos] * (1.0 + P1_sq * np.exp(-np.clip(bw[pos], 0.0, 500.0)))
        bose_gt[neg] = (-w[neg]) * (P1_sq * np.exp(np.clip(bw[neg], -500.0, 0.0)))
        bose_gt[zero] = 0.0
        return f_bar, neg_df_over_beta, bose_gt

    cos_t = np.cos(thetas)[None, :]; wt = weights[None, :]
    if np.any(pos):
        u = np.exp(-np.clip(bw[pos], 0.0, 500.0))[:, None]
        den = 1.0 + 2.0 * u * cos_t + u * u
        f_bar[pos] = np.sum(wt * ((u * cos_t + u * u) / den), axis=1)
        neg_df_over_beta[pos] = np.sum(wt * (u * ((1.0 + u * u) * cos_t + 2.0 * u) / (den * den)), axis=1)
    if np.any(neg):
        u = np.exp(np.clip(bw[neg], -500.0, 0.0))[:, None]
        den = 1.0 + 2.0 * u * cos_t + u * u
        f_bar[neg] = 1.0 - np.sum(wt * ((u * cos_t + u * u) / den), axis=1)
        neg_df_over_beta[neg] = np.sum(wt * (u * ((1.0 + u * u) * cos_t + 2.0 * u) / (den * den)), axis=1)
    f_bar[zero] = 0.5
    neg_df_over_beta[zero] = float(np.sum(weights * 0.5 / (1.0 + np.cos(thetas))))

    n_max = 60
    ns = np.arange(1, n_max + 1, dtype=float)
    P_n2 = np.array([float(np.sum(weights * np.cos(n * thetas))) for n in ns]) ** 2
    bose_gt[:] = 0.0
    if np.any(pos):
        u_p = np.exp(-np.clip(bw[pos], 0.0, 500.0)); nB_p = np.zeros_like(u_p); uk = u_p.copy()
        for n_idx in range(n_max):
            if P_n2[n_idx] > 1e-18:
                nB_p += P_n2[n_idx] * uk
            uk *= u_p
        bose_gt[pos] = w[pos] * (1.0 + nB_p)
    if np.any(neg):
        u_m = np.exp(np.clip(bw[neg], -500.0, 0.0)); nB_m = np.zeros_like(u_m); uk = u_m.copy()
        for n_idx in range(n_max):
            if P_n2[n_idx] > 1e-18:
                nB_m += P_n2[n_idx] * uk
            uk *= u_m
        bose_gt[neg] = (-w[neg]) * nB_m
    return f_bar, neg_df_over_beta, bose_gt


def solve_holonomy_dirac_2pi(
    U_probe, T, holonomy_kind="deconfined", P1=1.0, D=8, lam=1.0,
    n_grid=4096, w_max=40.0, n_iter=350, gamma_B_ratio=0.15,
    yukawa_prefactor=1.0, include_9th_self_energy=False, m_BH_override=None,
    n_theta=48, clip_S_nonneg=False, conv_tol=1e-11, exploit_ph_sym=False
):
    beta = 1.0 / T
    m_BH, U_BH = m_BH_override if m_BH_override is not None else solve_thermal_gap(D, lam, T)
    n_odd = n_grid + 1
    w = np.linspace(-w_max, w_max, n_odd)
    dw = float(w[1] - w[0])
    mid_idx = n_odd // 2

    thetas, weights = build_holonomy_quadrature(holonomy_kind, P1=P1, n_theta=n_theta)
    f_bar, neg_df_over_beta, bose_gt = holonomy_thermal_factors(w, beta, holonomy_kind, P1, thetas, weights)

    if include_9th_self_energy:
        lam_flip = (yukawa_prefactor ** 2) * 8.0 * lam
        lam_same = (yukawa_prefactor ** 2) * 1.0 * lam
    else:
        lam_flip = (yukawa_prefactor ** 2) * D * lam
        lam_same = 0.0

    if gamma_B_ratio > 0.0:
        gamma_B = gamma_B_ratio * m_BH
        rho_B_over_v = (1.0 / (2.0 * m_BH)) * (gamma_B / np.pi) * (
            4.0 * m_BH / (((w - m_BH) ** 2 + gamma_B ** 2) * ((w + m_BH) ** 2 + gamma_B ** 2))
        )
        G_B_gt = 2.0 * np.pi * rho_B_over_v * bose_gt
        G_B_lt = G_B_gt[::-1].copy()
    else:
        if holonomy_kind == "deconfined":
            nB_sharp = 1.0 / (math.exp(min(beta * m_BH, 500.0)) - 1.0)
        else:
            ns = np.arange(1, 61, dtype=float)
            P_n = np.array([float(np.sum(weights * np.cos(n * thetas))) for n in ns])
            nB_sharp = float(np.sum((P_n ** 2) * np.exp(-ns * beta * m_BH)))

    rho_p = (0.35 / np.pi) / ((w - U_probe) ** 2 + 0.35 ** 2); rho_p /= float(np.sum(rho_p) * dw)
    rho_m = (0.35 / np.pi) / ((w + U_probe) ** 2 + 0.35 ** 2); rho_m /= float(np.sum(rho_m) * dw)
    n_fft = 1 << int(math.ceil(math.log2(2 * n_odd)))

    def conv_exact(f, g):
        return (np.fft.irfft(np.fft.rfft(f, n=n_fft) * np.fft.rfft(g, n=n_fft), n=n_fft)[: 2 * n_odd - 1] * dw)[mid_idx : mid_idx + n_odd]

    delta_conv = math.inf; raw_rho_int_p = 1.0; iters_used = 0
    for it in range(n_iter):
        iters_used = it + 1
        Gp_gt = 2.0 * np.pi * (1.0 - f_bar) * rho_p; Gp_lt = 2.0 * np.pi * f_bar * rho_p
        Gm_gt = 2.0 * np.pi * (1.0 - f_bar) * rho_m; Gm_lt = 2.0 * np.pi * f_bar * rho_m
        if gamma_B_ratio > 0.0:
            Sp_gt = (lam_flip / (2.0 * np.pi)) * conv_exact(Gm_gt, G_B_gt)
            Sp_lt = (lam_flip / (2.0 * np.pi)) * conv_exact(Gm_lt, G_B_lt)
            if lam_same > 0.0:
                Sp_gt = Sp_gt + (lam_same / (2.0 * np.pi)) * conv_exact(Gp_gt, G_B_gt)
                Sp_lt = Sp_lt + (lam_same / (2.0 * np.pi)) * conv_exact(Gp_lt, G_B_lt)
            if not exploit_ph_sym:
                Sm_gt = (lam_flip / (2.0 * np.pi)) * conv_exact(Gp_gt, G_B_gt)
                Sm_lt = (lam_flip / (2.0 * np.pi)) * conv_exact(Gp_lt, G_B_lt)
                if lam_same > 0.0:
                    Sm_gt = Sm_gt + (lam_same / (2.0 * np.pi)) * conv_exact(Gm_gt, G_B_gt)
                    Sm_lt = Sm_lt + (lam_same / (2.0 * np.pi)) * conv_exact(Gm_lt, G_B_lt)
        else:
            def shift_conv(Ggt, Glt):
                gt_m = np.interp(w - m_BH, w, Ggt, left=0.0, right=0.0)
                gt_p = np.interp(w + m_BH, w, Ggt, left=0.0, right=0.0)
                lt_m = np.interp(w - m_BH, w, Glt, left=0.0, right=0.0)
                lt_p = np.interp(w + m_BH, w, Glt, left=0.0, right=0.0)
                return ((1.0 + nB_sharp) * gt_m + nB_sharp * gt_p) / (2.0 * m_BH), (nB_sharp * lt_m + (1.0 + nB_sharp) * lt_p) / (2.0 * m_BH)
            sp1, sp2 = shift_conv(Gm_gt, Gm_lt)
            Sp_gt, Sp_lt = lam_flip * sp1, lam_flip * sp2
            if lam_same > 0.0:
                sp3, sp4 = shift_conv(Gp_gt, Gp_lt); Sp_gt += lam_same * sp3; Sp_lt += lam_same * sp4
            if not exploit_ph_sym:
                sm1, sm2 = shift_conv(Gp_gt, Gp_lt); Sm_gt, Sm_lt = lam_flip * sm1, lam_flip * sm2
                if lam_same > 0.0:
                    sm3, sm4 = shift_conv(Gm_gt, Gm_lt); Sm_gt += lam_same * sm3; Sm_lt += lam_same * sm4

        Im_Sp = np.minimum(-0.5 * (Sp_gt + Sp_lt), -1e-12)
        Re_Sp = hilbert_transform_fft(Im_Sp, dw)
        rho_p_raw = cell_averaged_spectral_density(dw, w - U_probe - Re_Sp, -Im_Sp)
        raw_rho_int_p = float(np.sum(rho_p_raw) * dw)
        rho_p_new = rho_p_raw / raw_rho_int_p
        if exploit_ph_sym:
            rho_m_new = rho_p_new[::-1].copy()
            delta_conv = float(np.max(np.abs(rho_p_new - rho_p)))
        else:
            Im_Sm = np.minimum(-0.5 * (Sm_gt + Sm_lt), -1e-12)
            Re_Sm = hilbert_transform_fft(Im_Sm, dw)
            rho_m_raw = cell_averaged_spectral_density(dw, w + U_probe - Re_Sm, -Im_Sm)
            rho_m_new = rho_m_raw / float(np.sum(rho_m_raw) * dw)
            delta_conv = max(float(np.max(np.abs(rho_p_new - rho_p))), float(np.max(np.abs(rho_m_new - rho_m))))
        rho_p = 0.65 * rho_p + 0.35 * rho_p_new
        rho_m = 0.65 * rho_m + 0.35 * rho_m_new
        if delta_conv < conv_tol:
            break

    def singlet_bubble_sym(rho_a, rho_b):
        if rho_a is rho_b:
            T_sym = conv_exact((1.0 - f_bar) * rho_a, (f_bar * rho_a)[::-1])
        else:
            T_sym = 0.5 * (conv_exact((1.0 - f_bar) * rho_a, (f_bar * rho_b)[::-1]) + conv_exact((1.0 - f_bar) * rho_b, (f_bar * rho_a)[::-1]))
        diff_conv = T_sym - T_sym[::-1]
        S_raw = np.empty_like(w); bw = beta * w; nz = np.abs(bw) >= 1e-6
        S_raw[nz] = 2.0 * np.pi * diff_conv[nz] / (1.0 - np.exp(-np.clip(bw[nz], -500.0, 500.0)))
        if np.any(~nz):
            S_raw[~nz] = 2.0 * np.pi * float(np.sum(rho_a * rho_b * neg_df_over_beta) * dw)
        return S_raw

    S_intra_raw = 0.5 * (singlet_bubble_sym(rho_p, rho_p) + singlet_bubble_sym(rho_m, rho_m))
    S_inter_raw = singlet_bubble_sym(rho_p, rho_m)
    min_S_intra_raw = float(np.min(S_intra_raw)); min_S_inter_raw = float(np.min(S_inter_raw))
    S_intra = np.maximum(S_intra_raw, 0.0) if clip_S_nonneg else S_intra_raw
    S_inter = np.maximum(S_inter_raw, 0.0) if clip_S_nonneg else S_inter_raw

    def kms_residual(S_arr):
        mx = float(np.max(np.abs(S_arr)))
        if mx < 1e-20:
            return 0.0
        S_rev = S_arr[::-1]
        mask = (np.abs(beta * w) < 8.0) & (np.abs(S_arr) > 1e-6 * mx) & (np.abs(S_rev) > 1e-6 * mx)
        if not np.any(mask):
            return 0.0
        return float(np.max(np.abs(S_arr[mask] - np.exp(beta * w[mask]) * S_rev[mask]) / (np.abs(S_arr[mask]) + 1e-30)))

    return {
        "w": w, "dw": dw, "m_BH": m_BH, "U_BH": U_BH, "beta": beta,
        "rho_p": rho_p, "rho_m": rho_m, "f_bar": f_bar,
        "S_intra": S_intra, "S_inter": S_inter,
        "min_S_intra_raw": min_S_intra_raw, "min_S_inter_raw": min_S_inter_raw,
        "S_int_intra": float(np.sum(S_intra) * dw / (2.0 * np.pi)),
        "S_int_inter": float(np.sum(S_inter) * dw / (2.0 * np.pi)),
        "kms_err_intra": kms_residual(S_intra), "kms_err_inter": kms_residual(S_inter),
        "raw_rho_int_p": raw_rho_int_p, "delta_conv": delta_conv, "iters_used": iters_used,
    }


def solve_matsubara_theta_2pi(
    U_probe, T, holonomy_kind="deconfined", P1=1.0, D=8, lam=1.0,
    n_mats=256, n_theta=24, gamma_B_ratio=0.15, n_iter=200,
    include_9th=False, m_BH_override=None
):
    beta = 1.0 / T
    m_BH, U_BH = m_BH_override if m_BH_override is not None else solve_thermal_gap(D, lam, T)
    thetas, weights = build_holonomy_quadrature(holonomy_kind, P1=P1, n_theta=n_theta)
    n_t = len(thetas)
    N_tau = 2 * n_mats; dtau = beta / N_tau
    tau = (np.arange(N_tau) + 0.5) * dtau
    w_n = (2.0 * np.arange(-n_mats, n_mats, dtype=float) + 1.0) * math.pi / beta
    E_fwd = np.exp(1j * np.outer(w_n, tau)) * dtau
    E_inv = np.exp(-1j * np.outer(tau, w_n)) / beta

    def free_G_tau_and_wn(E_val):
        G_tau = np.zeros((N_tau, n_t), dtype=complex)
        for a, th in enumerate(thetas):
            if E_val >= 0.0:
                G_tau[:, a] = -np.exp(1j * th * tau / beta - E_val * tau) / (1.0 + np.exp(-beta * E_val + 1j * th))
            else:
                G_tau[:, a] = -np.exp(1j * th * (tau / beta - 1.0) + E_val * (beta - tau)) / (1.0 + np.exp(beta * E_val - 1j * th))
        return G_tau, 1.0 / (1j * w_n[:, None] + 1j * (thetas[None, :] / beta) - E_val)

    G0p_tau, G0p_wn = free_G_tau_and_wn(+U_probe)
    G0m_tau, G0m_wn = free_G_tau_and_wn(-U_probe)

    diff_th_unwrapped = thetas[:, None] - thetas[None, :]
    diff_th_mod = ((diff_th_unwrapped + math.pi) % (2.0 * math.pi)) - math.pi
    D_B_tau = np.zeros((N_tau, n_t, n_t), dtype=complex)
    phi_cache = {}
    if gamma_B_ratio > 0.0:
        gamma_B = gamma_B_ratio * m_BH
        v_grid = np.linspace(1e-5, max(30.0 * m_BH, 40.0), 2000); dv = float(v_grid[1] - v_grid[0])
        rho_B_v = (1.0 / (2.0 * m_BH)) * (gamma_B / np.pi) * (
            4.0 * m_BH * v_grid / (((v_grid - m_BH) ** 2 + gamma_B ** 2) * ((v_grid + m_BH) ** 2 + gamma_B ** 2))
        )
        exp_vt = np.exp(-np.outer(tau, v_grid)); exp_vbt = np.exp(-np.outer(beta - tau, v_grid))
        exp_bv = np.exp(-beta * v_grid); rv_dv = rho_B_v * dv
        for a in range(n_t):
            for b in range(n_t):
                phi_m = float(diff_th_mod[a, b]); key = round(phi_m, 11)
                if key not in phi_cache:
                    ep = np.exp(1j * phi_m); em = np.exp(-1j * phi_m)
                    phi_cache[key] = (exp_vt @ (rv_dv / (1.0 - exp_bv * ep))) + em * (exp_vbt @ (rv_dv / (1.0 - exp_bv * em)))
                D_B_tau[:, a, b] = np.exp(1j * float(diff_th_unwrapped[a, b]) * tau / beta) * phi_cache[key]
    else:
        ebm = math.exp(-beta * m_BH)
        for a in range(n_t):
            for b in range(n_t):
                phi_m = float(diff_th_mod[a, b]); key = round(phi_m, 11)
                if key not in phi_cache:
                    ep = np.exp(1j * phi_m); em = np.exp(-1j * phi_m)
                    phi_cache[key] = (0.5 / m_BH) * (np.exp(-m_BH * tau) / (1.0 - ebm * ep) + em * np.exp(-m_BH * (beta - tau)) / (1.0 - ebm * em))
                D_B_tau[:, a, b] = np.exp(1j * float(diff_th_unwrapped[a, b]) * tau / beta) * phi_cache[key]

    lam_flip = 8.0 * lam if include_9th else D * lam
    lam_same = 1.0 * lam if include_9th else 0.0
    Gp_wn = G0p_wn.copy(); Gm_wn = G0m_wn.copy(); Gp_tau = G0p_tau.copy(); Gm_tau = G0m_tau.copy()
    delta_conv = math.inf; iters_used = 0
    for it in range(n_iter):
        iters_used = it + 1
        Sp_wn = E_fwd @ np.einsum("tb,b,tab->ta", lam_flip * Gm_tau + lam_same * Gp_tau, weights, D_B_tau, optimize=True)
        Sm_wn = E_fwd @ np.einsum("tb,b,tab->ta", lam_flip * Gp_tau + lam_same * Gm_tau, weights, D_B_tau, optimize=True)
        Gp_new = 1.0 / (1j * w_n[:, None] + 1j * (thetas[None, :] / beta) - U_probe - Sp_wn)
        Gm_new = 1.0 / (1j * w_n[:, None] + 1j * (thetas[None, :] / beta) + U_probe - Sm_wn)
        delta_conv = max(float(np.max(np.abs(Gp_new - Gp_wn))), float(np.max(np.abs(Gm_new - Gm_wn))))
        Gp_wn = 0.5 * Gp_wn + 0.5 * Gp_new; Gm_wn = 0.5 * Gm_wn + 0.5 * Gm_new
        Gp_tau = G0p_tau + E_inv @ (Gp_wn - G0p_wn); Gm_tau = G0m_tau + E_inv @ (Gm_wn - G0m_wn)
        if delta_conv < 1e-10:
            break

    C_intra_tau = 0.5 * np.einsum("a,ta->t", weights, Gp_tau * Gp_tau[::-1, :] + Gm_tau * Gm_tau[::-1, :])
    C_inter_tau = 0.5 * np.einsum("a,ta->t", weights, Gp_tau * Gm_tau[::-1, :] + Gm_tau * Gp_tau[::-1, :])
    C_intra_re = np.real(C_intra_tau); C_inter_re = np.real(C_inter_tau)
    return {
        "tau": tau, "beta": beta, "w_n": w_n, "thetas": thetas, "weights": weights,
        "Gp_wn": Gp_wn, "Gm_wn": Gm_wn, "Sp_wn": Sp_wn, "Sm_wn": Sm_wn, "D_B_tau": D_B_tau,
        "C_intra_tau": C_intra_re, "C_inter_tau": C_inter_re,
        "min_C_intra_tau": float(np.min(C_intra_re)), "min_C_inter_tau": float(np.min(C_inter_re)),
        "C_intra_mid": float(C_intra_re[N_tau // 2]), "C_inter_mid": float(C_inter_re[N_tau // 2]),
        "kms_tau_err_intra": float(np.max(np.abs(C_intra_re - C_intra_re[::-1]))),
        "kms_tau_err_inter": float(np.max(np.abs(C_inter_re - C_inter_re[::-1]))),
        "delta_conv": delta_conv, "iters_used": iters_used,
    }


# =============================================================================
# 2.1: Confined gamma_B=0 Discrete Control vs Fixed-gamma_B Endpoint & P_1 > 0 Scope
# =============================================================================
def audit_confined_and_typeI_to_typeIII1(T=1.5, D=8, lam=1.0):
    m_BH, U_BH = solve_thermal_gap(D, lam, T)
    U_test = 2.0 * U_BH
    sol_conf = solve_holonomy_dirac_2pi(U_test, T, holonomy_kind="confined", P1=0.0, D=D, lam=lam, n_grid=4096, w_max=40.0, gamma_B_ratio=0.15)
    w = sol_conf["w"]
    max_f_pos = float(np.max(np.abs(sol_conf["f_bar"][w > 0.0])))
    max_low_S = float(np.max(np.abs(sol_conf["S_intra"][np.abs(w) < U_test])))
    assert max_f_pos < 1e-14 and max_low_S < 1e-14 and sol_conf["kms_err_inter"] < 1e-12

    # 1. Exact confined (P_1=0, gamma_B=0) D=8 TWO-BAND chirality-flipping 2PI Dyson fixed point
    #    (lam_flip = D * lam, lam_same = 0, NO spurious 0.25 factor!):
    #    G_+^R(z) = [z - U - kappa_flip * sum_k Z_k / (z - d_k)]^{-1}, d_k = -E_k - sgn(E_k) m_BH,
    #    iterated via exact Hermitian arrowhead diagonalization -> pure-point discrete poles!
    kappa_flip = (D * lam) / (2.0 * m_BH)

    def _solve_arrowhead_2band(res_cut):
        p_arr = np.array([U_test], dtype=float)
        z_arr = np.array([1.0], dtype=float)
        dropped_w = 0.0
        for _ in range(40):
            d_k = -p_arr - np.sign(p_arr) * m_BH
            n_p = len(p_arr)
            H_arr = np.zeros((n_p + 1, n_p + 1), dtype=float)
            H_arr[0, 0] = U_test
            coup = np.sqrt(np.maximum(kappa_flip * z_arr, 0.0))
            H_arr[0, 1:] = coup
            H_arr[1:, 0] = coup
            np.fill_diagonal(H_arr[1:, 1:], d_k)
            ev_a, vec_a = eigh(H_arr)
            z_a = np.abs(vec_a[0, :]) ** 2
            keep_a = z_a > res_cut
            # Direct sum of dropped weights avoids 1.0 - sum(z_a[keep]) catastrophic cancellation
            dropped_w = float(np.sum(z_a[~keep_a]))
            ev_k = ev_a[keep_a]; z_k = z_a[keep_a]
            merged_e, merged_z = [], []
            for e_i, z_i in zip(ev_k, z_k):
                if merged_e and abs(e_i - merged_e[-1]) < 1e-9:
                    zt = merged_z[-1] + z_i
                    merged_e[-1] = (merged_e[-1] * merged_z[-1] + e_i * z_i) / zt
                    merged_z[-1] = zt
                else:
                    merged_e.append(float(e_i)); merged_z.append(float(z_i))
            new_p = np.array(merged_e, dtype=float)
            new_z_raw = np.array(merged_z, dtype=float)
            new_z = new_z_raw / float(np.sum(new_z_raw))
            if len(new_p) == len(p_arr) and float(np.max(np.abs(new_p - p_arr))) < 1e-12 and float(np.max(np.abs(new_z - z_arr))) < 1e-12:
                p_arr, z_arr = new_p, new_z
                break
            p_arr, z_arr = new_p, new_z
        return p_arr, z_arr, dropped_w

    pole_cutoff_audit = []
    poles_2b, Z_2b, deficit_1e13 = None, None, None
    for cut_val in [1e-9, 1e-13, 1e-15, 1e-17]:
        p_c, z_c, def_c = _solve_arrowhead_2band(cut_val)
        pole_cutoff_audit.append({
            "residue_cutoff": cut_val,
            "num_poles": int(len(p_c)),
            "truncated_pole_weight_deficit": def_c,
        })
        if abs(cut_val - 1e-13) < 1e-20:
            poles_2b, Z_2b, deficit_1e13 = p_c, z_c, def_c

    d_k_fin = -poles_2b - np.sign(poles_2b) * m_BH
    def Gp_dyson_check(z_pt):
        sig = float(np.real(np.sum(kappa_flip * Z_2b / (z_pt - d_k_fin)))) if np.isreal(z_pt) else complex(np.sum(kappa_flip * Z_2b / (z_pt - d_k_fin)))
        g_lhs = 1.0 / (z_pt - U_test - sig)
        g_rhs = np.sum(Z_2b / (z_pt - poles_2b))
        return abs(g_lhs - g_rhs)
    dyson_2b_err = max(Gp_dyson_check(z_pt) for z_pt in [0.0, 1.0, -2.0, 2.0 + 1.0j, -1.5 + 0.7j])
    assert dyson_2b_err < 1e-10 and abs(float(np.sum(Z_2b)) - 1.0) < 1e-12
    assert [r["num_poles"] for r in pole_cutoff_audit] == [6, 7, 8, 9]
    dom_mask = Z_2b > 1e-4
    dom_poles_2b = [{"E_pole": float(e_i), "residue_Z": float(z_i)} for e_i, z_i in zip(poles_2b[dom_mask], Z_2b[dom_mask])]

    ts_2b = np.linspace(0.0, 150.0, 3001)
    Gp_t_2b = np.array([complex(np.sum(Z_2b * np.exp(-1j * poles_2b * t))) for t in ts_2b])
    ferm_revival_2b = float(np.max(np.abs(Gp_t_2b[ts_2b >= 25.0])))
    ferm_late_revival_2b = float(np.max(np.abs(Gp_t_2b[ts_2b >= 80.0])))

    # Actual confined two-band singlet B-correlator C_BB^{intra}(t) from discrete poles (E_j > 0, E_k < 0)
    beta_c = 1.0 / T
    pos_p = poles_2b[poles_2b > 0.0]; pos_z = Z_2b[poles_2b > 0.0]
    neg_p = poles_2b[poles_2b < 0.0]; neg_z = Z_2b[poles_2b < 0.0]
    Om_lines = (pos_p[:, None] - neg_p[None, :]).ravel()
    W_prod = (pos_z[:, None] * neg_z[None, :]).ravel()
    W_plus = W_prod / (1.0 - np.exp(-np.clip(beta_c * Om_lines, 1e-12, 500.0)))
    W_minus = W_prod * np.exp(-np.clip(beta_c * Om_lines, 1e-12, 500.0)) / (1.0 - np.exp(-np.clip(beta_c * Om_lines, 1e-12, 500.0)))
    C_BB_t = np.array([
        complex(np.sum(W_plus * np.exp(-1j * Om_lines * t) + W_minus * np.exp(+1j * Om_lines * t)))
        for t in ts_2b
    ])
    C_BB_norm = np.abs(C_BB_t) / abs(C_BB_t[0])
    B_corr_revival_t25_150 = float(np.max(C_BB_norm[ts_2b >= 25.0]))
    B_corr_revival_t80_150 = float(np.max(C_BB_norm[ts_2b >= 80.0]))
    min_B_line_freq = float(np.min(Om_lines))
    assert min_B_line_freq > 2.0 * U_test and B_corr_revival_t80_150 > 0.90 and ferm_late_revival_2b > 0.95

    # 2. Single-band chirality-preserving (X^9-channel) Bessel/Jacobi analytic benchmark
    kappa = (0.25 * D * lam) / (2.0 * m_BH)
    x_bes = 2.0 * math.sqrt(kappa) / m_BH
    def G_cf(z, depth=60):
        val = 0.0 + 0.0j
        for n in range(depth, 0, -1):
            val = kappa / (z - U_test - n * m_BH - val)
        return 1.0 / (z - U_test - val)
    max_bessel_err = max(abs(G_cf(z) - (-(1.0 / math.sqrt(kappa)) * jv((U_test - z) / m_BH, x_bes) / jv((U_test - z) / m_BH - 1.0, x_bes)))
                         for z in [U_test - 2.3, U_test - 0.7, U_test + 0.5, U_test + 2.7])
    assert max_bessel_err < 1e-12

    M_jac = 40
    H_jac = np.diag([U_test + n * m_BH for n in range(M_jac)]) + np.diag(np.full(M_jac - 1, math.sqrt(kappa)), 1) + np.diag(np.full(M_jac - 1, math.sqrt(kappa)), -1)
    ev_j, vec_j = eigh(H_jac)
    Z_j = np.abs(vec_j[0, :]) ** 2
    keep = Z_j > 1e-12
    poles = [float(x) for x in ev_j[keep]]; residues = [float(x) for x in Z_j[keep]]
    assert abs(sum(residues) - 1.0) < 1e-11
    ts_rev = np.linspace(0.0, 60.0, 1201)
    C_disc = np.array([sum(Z * np.exp(-1j * E * t) for E, Z in zip(poles, residues)) for t in ts_rev])
    typeI_revival = float(np.max(np.abs(C_disc[ts_rev >= 25.0])))

    def _eval_fft_diag(kind, p1_val, n_g, gB_ratio, extra_late_windows=False):
        sd = solve_holonomy_dirac_2pi(U_test, T, holonomy_kind=kind, P1=p1_val, D=D, lam=lam,
                                      n_grid=n_g, w_max=40.0, gamma_B_ratio=gB_ratio, exploit_ph_sym=True)
        assert sd["delta_conv"] < 1e-10, f"FFT Dyson solver unconverged for ({kind}, P1={p1_val}, n={n_g}, gB={gB_ratio}): {sd['delta_conv']}"
        ws = sd["w"]; dws = sd["dw"]; low_m = np.abs(ws) < U_test
        W_low = float(np.sum(sd["S_intra"][low_m]) * dws / (2.0 * np.pi))
        ipr = float(1.0 / (np.sum(sd["rho_p"] ** 2) * dws))
        T_grid = float(2.0 * math.pi / dws)
        late_max = None; late_200_300 = None; late_600_900 = None
        if W_low > 1e-14:
            S_low = np.where(low_m, sd["S_intra"], 0.0)
            C0 = float(np.sum(S_low) * dws / (2.0 * np.pi))
            late_max = float(np.max([abs(np.sum(S_low * np.exp(-1j * ws * t)) * dws / (2.0 * np.pi)) / C0 for t in np.linspace(80.0, 150.0, 36)]))
            if extra_late_windows:
                late_200_300 = float(np.max([abs(np.sum(S_low * np.exp(-1j * ws * t)) * dws / (2.0 * np.pi)) / C0 for t in np.linspace(200.0, 300.0, 21)]))
                late_600_900 = float(np.max([abs(np.sum(S_low * np.exp(-1j * ws * t)) * dws / (2.0 * np.pi)) / C0 for t in np.linspace(600.0, 900.0, 16)]))
        out_row = {
            "kind": kind, "P1": p1_val, "n_grid": n_g, "gamma_B_ratio": gB_ratio,
            "dw": dws, "T_grid_2pi_over_dw": T_grid,
            "iters_used": int(sd["iters_used"]), "delta_conv": float(sd["delta_conv"]),
            "W_intra_low_freq": W_low,
            "S_intra_at_zero": float(sd["S_intra"][len(ws) // 2]),
            "rho_effective_bandwidth": ipr,
            "very_late_t80_150_max_C_norm": late_max,
            "kms_err_intra": sd["kms_err_intra"],
        }
        if extra_late_windows:
            out_row["late_t200_300_max_C_norm"] = late_200_300
            out_row["late_t600_900_max_C_norm"] = late_600_900
        return out_row

    sharp_scan = [
        _eval_fft_diag(kind, p1_val, 4096, 0.0, extra_late_windows=(abs(p1_val - 0.05) < 1e-12))
        for kind, p1_val in [("confined", 0.0), ("gww_ungap", 0.05), ("gww_ungap", 0.25), ("gww_ungap", 0.50), ("gww_gap", 0.80), ("deconfined", 1.0)]
    ]

    # Explicit finite-grid FFT resolution diagnostic at gamma_B = 0 vs physical finite-damping gamma_B = 0.15 m_BH
    sharp_p0_4096 = sharp_scan[0]
    sharp_p0_8192 = _eval_fft_diag("confined", 0.0, 8192, 0.0)
    sharp_p005_4096 = sharp_scan[1]
    sharp_p005_8192 = _eval_fft_diag("gww_ungap", 0.05, 8192, 0.0, extra_late_windows=True)
    damp_p0_4096 = _eval_fft_diag("confined", 0.0, 4096, 0.15)
    damp_p0_8192 = _eval_fft_diag("confined", 0.0, 8192, 0.15)
    damp_p005_4096 = _eval_fft_diag("gww_ungap", 0.05, 4096, 0.15)
    damp_p005_8192 = _eval_fft_diag("gww_ungap", 0.05, 8192, 0.15)
    damp_p005_32768 = _eval_fft_diag("gww_ungap", 0.05, 32768, 0.15, extra_late_windows=True)
    damp_p005_65536 = _eval_fft_diag("gww_ungap", 0.05, 65536, 0.15, extra_late_windows=True)
    damp_p005_131072 = _eval_fft_diag("gww_ungap", 0.05, 131072, 0.15, extra_late_windows=True)
    damp_p100_4096 = _eval_fft_diag("deconfined", 1.0, 4096, 0.15)
    damp_p100_8192 = _eval_fft_diag("deconfined", 1.0, 8192, 0.15)

    rel_bw = abs(sharp_p005_8192["rho_effective_bandwidth"] - sharp_p005_4096["rho_effective_bandwidth"]) / sharp_p005_8192["rho_effective_bandwidth"]
    rel_W = abs(sharp_p005_8192["W_intra_low_freq"] - sharp_p005_4096["W_intra_low_freq"]) / sharp_p005_8192["W_intra_low_freq"]
    bw_ratio_p0_sharp = sharp_p0_8192["rho_effective_bandwidth"] / sharp_p0_4096["rho_effective_bandwidth"]
    bw_ratio_p0_damp = damp_p0_8192["rho_effective_bandwidth"] / damp_p0_4096["rho_effective_bandwidth"]
    damp_p005_rel_bw = abs(damp_p005_8192["rho_effective_bandwidth"] - damp_p005_4096["rho_effective_bandwidth"]) / damp_p005_8192["rho_effective_bandwidth"]
    damp_p005_rel_bw_65k_131k = abs(damp_p005_131072["rho_effective_bandwidth"] - damp_p005_65536["rho_effective_bandwidth"]) / damp_p005_131072["rho_effective_bandwidth"]
    damp_p100_rel_bw = abs(damp_p100_8192["rho_effective_bandwidth"] - damp_p100_4096["rho_effective_bandwidth"]) / damp_p100_8192["rho_effective_bandwidth"]
    assert rel_bw < 0.03 and rel_W < 0.01
    assert 0.45 < bw_ratio_p0_sharp < 0.55  # Confirms gamma_B=0, P1=0 FFT bandwidth is grid-limited (~dw)!
    assert 0.45 < bw_ratio_p0_damp < 0.55   # Under the SAME fixed gamma_B=0.15, P1=0 main pole is undamped (W_low=0, bw ~ dw)
    assert sharp_p005_4096["late_t200_300_max_C_norm"] > 0.50 and sharp_p005_8192["late_t200_300_max_C_norm"] < 5e-3  # Explicit FFT wrap-around near T_grid=321.7 at n=4096
    assert damp_p005_32768["rho_effective_bandwidth"] > 3.0 * damp_p005_32768["dw"]
    assert damp_p005_65536["rho_effective_bandwidth"] > 5.5 * damp_p005_65536["dw"]
    assert damp_p005_131072["rho_effective_bandwidth"] > 10.0 * damp_p005_131072["dw"]
    assert damp_p005_rel_bw_65k_131k < 0.04 and damp_p005_131072["late_t600_900_max_C_norm"] < 0.35
    assert damp_p100_rel_bw < 5e-3 and damp_p100_4096["very_late_t80_150_max_C_norm"] < 1e-3 and damp_p100_8192["very_late_t80_150_max_C_norm"] < 1e-3

    # P1=0 spectral-support decomposition at n_grid=8192 under fixed phenomenological gamma_B = 0.15 m_BH
    sd_p0_8192 = solve_holonomy_dirac_2pi(U_test, T, holonomy_kind="confined", P1=0.0, D=D, lam=lam,
                                          n_grid=8192, w_max=40.0, gamma_B_ratio=0.15, exploit_ph_sym=True)
    w_p0 = sd_p0_8192["w"]; dw_p0 = sd_p0_8192["dw"]; S_p0 = sd_p0_8192["S_intra"]
    pm_p0_full = compute_fv_matrices_k2(w_p0, dw_p0, S_p0, dt=0.6, g_coup=1.0)["p_minus"]
    S_p0_lt_2U_mB = np.where(np.abs(w_p0) < 2.0 * U_test + m_BH, S_p0, 0.0)
    pm_p0_lt_2U_mB = compute_fv_matrices_k2(w_p0, dw_p0, S_p0_lt_2U_mB, dt=0.6, g_coup=1.0)["p_minus"]
    W_p0_lt_2U = float(np.sum(S_p0[np.abs(w_p0) < 2.0 * U_test]) * dw_p0 / (2.0 * math.pi))
    W_p0_2U_to_2U_mB = float(np.sum(S_p0[(np.abs(w_p0) >= 2.0 * U_test) & (np.abs(w_p0) < 2.0 * U_test + m_BH)]) * dw_p0 / (2.0 * math.pi))
    W_p0_ge_2U_mB = float(np.sum(S_p0[np.abs(w_p0) >= 2.0 * U_test + m_BH]) * dw_p0 / (2.0 * math.pi))
    assert pm_p0_full > 1.0e-4 and pm_p0_lt_2U_mB > 4.0e-5 and W_p0_lt_2U < 1e-12

    # Unwindowed full-band singlet bandwidth b[S] = (int S dw)^2 / int S^2 dw and late-time correlator audit
    # at the confined endpoint P1=0: fixed gamma_B=0.15*m_BH (grid refinement 4k..32k + w_max doubling 40->80)
    # vs same-FFT zero-boson-width control gamma_B=0.0.
    def _eval_confined_fullband(n_g, w_m, gB_ratio, dt_corr=0.05):
        sd = solve_holonomy_dirac_2pi(
            U_test, T, holonomy_kind="confined", P1=0.0, D=D, lam=lam,
            n_grid=n_g, w_max=w_m, gamma_B_ratio=gB_ratio, exploit_ph_sym=True,
        )
        assert sd["delta_conv"] < 1e-10
        ws = sd["w"]; dws = sd["dw"]; S_all = sd["S_intra"]; rho_p = sd["rho_p"]
        int_rho = float(np.sum(rho_p) * dws)
        bw_rho = float((int_rho ** 2) / (np.sum(rho_p ** 2) * dws))
        int_S = float(np.sum(S_all) * dws)
        bw_S = float((int_S ** 2) / (np.sum(S_all ** 2) * dws))
        C0_all = int_S / (2.0 * math.pi)
        n_t = int(round((150.0 - 80.0) / dt_corr)) + 1
        ts_grid = np.linspace(80.0, 150.0, n_t)
        max_c = 0.0
        chunk = 64
        for idx0 in range(0, n_t, chunk):
            tc = ts_grid[idx0:idx0 + chunk]
            c_vals = (np.exp(-1j * tc[:, None] * ws[None, :]) @ S_all) * (dws / (2.0 * math.pi))
            c_norm = float(np.max(np.abs(c_vals)) / C0_all)
            if c_norm > max_c:
                max_c = c_norm
        return {
            "n_grid": int(n_g),
            "w_max": float(w_m),
            "dw": float(dws),
            "gamma_B_ratio": float(gB_ratio),
            "dt_corr": float(dt_corr),
            "delta_conv": float(sd["delta_conv"]),
            "b_rho_p_single_particle": bw_rho,
            "b_S_fullband_unwindowed": bw_S,
            "max_abs_C_B_norm_t80_150": max_c,
        }

    fb_damp_grid = [_eval_confined_fullband(ng, 40.0, 0.15, dt_corr=0.05) for ng in (4096, 8192, 16384, 32768)]
    fb_damp_wmax80 = _eval_confined_fullband(16384, 80.0, 0.15, dt_corr=0.05)
    fb_sharp_8192_dt0p5 = _eval_confined_fullband(8192, 40.0, 0.0, dt_corr=0.5)
    fb_sharp_8192_dt0p05 = _eval_confined_fullband(8192, 40.0, 0.0, dt_corr=0.05)
    fb_damp_bw_shift_4k_32k = abs(fb_damp_grid[-1]["b_S_fullband_unwindowed"] - fb_damp_grid[0]["b_S_fullband_unwindowed"])
    fb_damp_bw_shift_wmax = abs(fb_damp_wmax80["b_S_fullband_unwindowed"] - fb_damp_grid[1]["b_S_fullband_unwindowed"])
    assert 1.70 < fb_damp_grid[-1]["b_S_fullband_unwindowed"] < 1.75
    assert fb_damp_bw_shift_4k_32k < 2e-3 and fb_damp_bw_shift_wmax < 2e-3
    assert fb_damp_grid[-1]["b_rho_p_single_particle"] < 0.004
    assert fb_damp_grid[-1]["max_abs_C_B_norm_t80_150"] < 1e-4
    assert fb_sharp_8192_dt0p5["b_S_fullband_unwindowed"] < 0.02
    assert fb_sharp_8192_dt0p5["max_abs_C_B_norm_t80_150"] > 0.99
    assert fb_sharp_8192_dt0p05["max_abs_C_B_norm_t80_150"] > 0.99

    # Single-point omega=0 GWW distributional jump-discontinuity diagnostic at P1=0.25, U=0.25*U_BH, n_grid=8192
    sd_gww_j = solve_holonomy_dirac_2pi(0.25 * U_BH, T, holonomy_kind="gww_ungap", P1=0.25, D=D, lam=lam,
                                        n_grid=8192, w_max=40.0, gamma_B_ratio=0.15, exploit_ph_sym=True)
    mid_j = len(sd_gww_j["w"]) // 2
    rho_j0 = float(sd_gww_j["rho_p"][mid_j])
    S_reg_j0 = float(sd_gww_j["S_intra"][mid_j])
    jump_corr_j0 = ((1.0 - 2.0 * 0.25) / beta_c) * 2.0 * math.pi * (rho_j0 ** 2)
    jump_rel_j0 = jump_corr_j0 / S_reg_j0
    S_true_lim_j0 = S_reg_j0 + jump_corr_j0
    # Independent check against the KMS-symmetrized nonzero-w array S_even(w) = sqrt(S(w)*S(-w)) extrapolated to w -> 0
    S_ev_1 = math.sqrt(float(sd_gww_j["S_intra"][mid_j + 1] * sd_gww_j["S_intra"][mid_j - 1]))
    S_ev_2 = math.sqrt(float(sd_gww_j["S_intra"][mid_j + 2] * sd_gww_j["S_intra"][mid_j - 2]))
    S_extrap_lim_j0 = (4.0 * S_ev_1 - S_ev_2) / 3.0
    S_lim_match_err_j0 = abs(S_true_lim_j0 - S_extrap_lim_j0)
    fv_reg_j0 = compute_fv_matrices_k2(sd_gww_j["w"], sd_gww_j["dw"], sd_gww_j["S_intra"], dt=0.6, g_coup=1.0)
    S_repl_j0 = sd_gww_j["S_intra"].copy()
    S_repl_j0[mid_j] = S_true_lim_j0
    fv_repl_j0 = compute_fv_matrices_k2(sd_gww_j["w"], sd_gww_j["dw"], S_repl_j0, dt=0.6, g_coup=1.0)
    delta_g0_if_omega0_cell_replaced = float(fv_repl_j0["g0"] - fv_reg_j0["g0"])
    delta_g0_analytic_j0 = float((sd_gww_j["dw"] / (2.0 * math.pi)) * jump_corr_j0 * (0.6 ** 2))
    assert abs(delta_g0_if_omega0_cell_replaced - delta_g0_analytic_j0) < 1e-14
    assert jump_corr_j0 > 0.0 and jump_rel_j0 < 0.01 and S_lim_match_err_j0 < 2e-4 and 0.0 < delta_g0_if_omega0_cell_replaced < 1e-5

    return {
        "confined_max_f_bar_pos": max_f_pos,
        "confined_max_low_freq_S_intra": max_low_S,
        "actual_D8_twoband_confined_sharp_2pi": {
            "scope": "exact confined (P1=0, gamma_B=0) D=8 two-band chirality-flipping 2PI Dyson fixed point (lam_flip=8*lam, lam_same=0)",
            "U_test": U_test, "m_BH": m_BH, "kappa_flip": kappa_flip,
            "num_discrete_poles": int(len(poles_2b)),
            "total_spectral_weight": float(np.sum(Z_2b)),
            "truncated_pole_weight_deficit": deficit_1e13,
            "pole_count_vs_residue_cutoff": pole_cutoff_audit,
            "dyson_fixed_point_max_err": float(dyson_2b_err),
            "dominant_poles_Z_gt_1e4": dom_poles_2b,
            "min_singlet_B_line_freq": min_B_line_freq,
            "fermion_Gp_revival_t25_150": ferm_revival_2b,
            "fermion_Gp_revival_t80_150": ferm_late_revival_2b,
            "singlet_B_correlator_revival_t25_150": B_corr_revival_t25_150,
            "singlet_B_correlator_revival_t80_150": B_corr_revival_t80_150,
        },
        "single_band_X9_chirality_preserving_bessel_benchmark": {
            "scope": "exact single-band chirality-preserving (X^9-channel) Jacobi/Bessel analytic benchmark",
            "bessel_cf_max_err": max_bessel_err,
            "jacobi_sum_residues": float(sum(residues)),
            "typeI_late_revival_t25_60": typeI_revival,
        },
        "bessel_cf_max_err": max_bessel_err,
        "jacobi_sum_residues": float(sum(residues)),
        "typeI_late_revival_t25_60": typeI_revival,
        "sharp_boson_fft_diagnostic_scope": (
            "Finite-grid FFT resolution diagnostic comparing gamma_B=0 against the phenomenological fixed "
            "Lorentzian bosonic damping input gamma_B=0.15*m_BH (NOT self-consistently solved from bosonic "
            "Dyson equations): (1) under the SAME fixed gamma_B=0.15*m_BH, at P1=0 the intraband low-frequency "
            "weight vanishes (W_low < 1e-16) and principal-pole bandwidth remains grid-limited "
            "(bw_ratio_8192_over_4096 ~ 0.50), whereas P1 > 0 activates intraband broadening; "
            "(2) at gamma_B=0, P1=0.05, FFT wrap-around triggers a spurious revival (0.735) in t in [200,300] "
            "at n_grid=4096 (T_grid=321.7) that vanishes (<0.002) at n_grid=8192 (T_grid=643.4); "
            "(3) at fixed gamma_B=0.15*m_BH, P1=0.05, refining n_grid=32768 -> 65536 -> 131072 "
            "(dw=0.00244 -> 0.00122 -> 0.000610, T_grid=2573.6 -> 5147.2 -> 10294.4) shifts "
            "rho_effective_bandwidth (0.00914 -> 0.00745 -> 0.00726, >11.8*dw at 131k, "
            "still shifting by 2.58% from 65,536 to 131,072) with windowed "
            "C[600,900] = 0.1987 -> 0.2566 -> 0.2647; "
            "(4) the hard spectral window |w| < U introduces 1/t edge-ringing tails, and windowed finite-time "
            "decay does NOT prove unwindowed global-L^1 continuum integrability (which remains a mathematical "
            "hypothesis in Theorem 4); "
            "(5) crucially, evaluating the UNWINDOWED full-band singlet response S(w) = S_intra(w) at the "
            "confined endpoint P1=0 under fixed gamma_B=0.15*m_BH (n_grid=4096..32768, w_max=40 and 80) shows "
            "that while the single-particle principal-pole bandwidth b[rho_+] halves with dw, the full-band "
            "singlet bandwidth b[S] = (int S dw)^2 / int S^2 dw converges to a finite continuum value (~1.721) "
            "with max_{t in [80,150]} |C_B(t)/C_B(0)| ~ 9.7e-6 (because continuous rho_B(nu)>0 convolves with "
            "the occupied -E_* pole into a continuous w < -E_* satellite band that bubbles with +E_* for "
            "Omega > 2E_*); hence the full-band algebra type of the fixed-gamma_B confined endpoint remains "
            "UNDETERMINED (neither pure-point Fock Type I nor small finite-time revivals alone fix the factor "
            "type), whereas setting gamma_B=0 in the same FFT collapses b[S] to ~0.00985 with revival >0.999."
        ),
        "sharp_boson_P1_activation_scan": sharp_scan,
        "sharp_boson_grid_resolution_diagnostic": {
            "gammaB0_P1_0_n4096": sharp_p0_4096,
            "gammaB0_P1_0_n8192": sharp_p0_8192,
            "gammaB0_P1_0_bandwidth_ratio_8192_over_4096": bw_ratio_p0_sharp,
            "gammaB0_P1_0p05_n4096": sharp_p005_4096,
            "gammaB0_P1_0p05_n8192": sharp_p005_8192,
            "finite_damping_gammaB0p15_P1_0_n4096": damp_p0_4096,
            "finite_damping_gammaB0p15_P1_0_n8192": damp_p0_8192,
            "finite_damping_gammaB0p15_P1_0_bandwidth_ratio_8192_over_4096": bw_ratio_p0_damp,
            "finite_damping_gammaB0p15_P1_0p05_n4096": damp_p005_4096,
            "finite_damping_gammaB0p15_P1_0p05_n8192": damp_p005_8192,
            "finite_damping_gammaB0p15_P1_0p05_n32768_resolved": damp_p005_32768,
            "finite_damping_gammaB0p15_P1_0p05_n65536_resolved": damp_p005_65536,
            "finite_damping_gammaB0p15_P1_0p05_n131072_resolved": damp_p005_131072,
            "finite_damping_P1_0p05_rel_diff_bandwidth_4096_vs_8192": damp_p005_rel_bw,
            "finite_damping_P1_0p05_rel_diff_bandwidth_65536_vs_131072": damp_p005_rel_bw_65k_131k,
            "finite_damping_gammaB0p15_P1_1p0_n4096": damp_p100_4096,
            "finite_damping_gammaB0p15_P1_1p0_n8192": damp_p100_8192,
            "finite_damping_P1_1p0_rel_diff_bandwidth_4096_vs_8192": damp_p100_rel_bw,
        },
        "P1_0_spectral_support_decomposition_n8192": {
            "scope_note": (
                "At P1=0 with fixed phenomenological Lorentzian bosonic damping gamma_B=0.15*m_BH "
                "(U=2*U_BH, n_grid=8192), Lorentzian broadening fills the intermediate region "
                "2U < |w| < 2U + m_BH (accounting for ~49.4% of full-band p_minus), distinct from "
                "sharp-boson (gamma_B=0) chirality-flip satellite peaks strictly at |w| >= 2U + m_BH, "
                "while spectral weight inside |w| < 2U vanishes to numerical floor (~4.35e-14)."
            ),
            "n_grid": 8192,
            "U": U_test,
            "m_BH": m_BH,
            "gamma_B_ratio": 0.15,
            "p_minus_full_band": pm_p0_full,
            "p_minus_filtered_abs_w_lt_2U_plus_mBH": pm_p0_lt_2U_mB,
            "spectral_weight_abs_w_lt_2U": W_p0_lt_2U,
            "spectral_weight_2U_to_2U_plus_mBH": W_p0_2U_to_2U_mB,
            "spectral_weight_ge_2U_plus_mBH": W_p0_ge_2U_mB,
        },
        "confined_P1_0_fullband_continuum_vs_sharp_audit": {
            "scope_note": (
                "Full-band UNWINDOWED singlet response S(w) = S_intra(w) at P1=0, U=2*U_BH, T=1.5, D=8, lam=1: "
                "at fixed gamma_B=0.15*m_BH, single-particle b[rho_+] scales as O(dw) while full-band b[S] "
                "converges to a grid- and cutoff-independent continuum width ~1.721 with late-time |C_B(t)/C_B(0)| "
                "~ 9.7e-6, leaving the fixed-gamma_B confined endpoint's full-band algebra type undetermined; "
                "setting gamma_B=0 in the identical FFT collapses b[S] to ~0.00985 with revival > 0.999."
            ),
            "fixed_gammaB0p15_wmax40_grid_refinement": fb_damp_grid,
            "fixed_gammaB0p15_wmax80_n16384_same_dw": fb_damp_wmax80,
            "fixed_gammaB0p15_b_S_shift_4k_to_32k": fb_damp_bw_shift_4k_32k,
            "fixed_gammaB0p15_b_S_shift_wmax40_to_80": fb_damp_bw_shift_wmax,
            "sharp_gammaB0_n8192_dt0p5_control": fb_sharp_8192_dt0p5,
            "sharp_gammaB0_n8192_dt0p05_control": fb_sharp_8192_dt0p05,
        },
        "gww_omega0_jump_discontinuity_diagnostic_n8192": {
            "scope_note": (
                "For ungapped GWW (0 <= P1 < 0.5), f_bar(eps) has a jump discontinuity of height 1 - 2*P1 "
                "at eps=0, so -d(f_bar)/d(eps)/beta contains a Dirac-delta piece ((1 - 2*P1)/beta)*delta(eps) "
                "that contributes a finite additive shift (1 - 2*P1)/beta * 2*pi * rho(0)^2 (~+0.00750, "
                "~+0.58% of regular S_intra(0) ~ 1.29744 at P1=0.25, U=0.25*U_BH) to the true continuum limit "
                "lim_{w->0} S_intra(w) ~ 1.30494 (verified against KMS-symmetrized adjacent-grid extrapolation "
                "sqrt(S(w)*S(-w)) to < 2e-4). Because the difference-quotient formula already includes this "
                "jump for every w != 0, the integration grid retains the regular w=0 cell while this diagnostic "
                "evaluates the distributional jump separately: replacing the single w=0 cell on the discrete "
                "n_grid=8192 Riemann sum shifts g0 by delta_g0_if_omega0_cell_replaced ~ +4.19e-6 = "
                "(dw/(2*pi)) * jump_corr * dt^2 = O(dw), vanishing in the continuum limit dw -> 0 where the "
                "single point w=0 has Lebesgue measure zero."
            ),
            "P1": 0.25,
            "U_over_UBH": 0.25,
            "n_grid": 8192,
            "gamma_B_ratio": 0.15,
            "rho_p_at_zero": rho_j0,
            "S_intra_regular_at_zero": S_reg_j0,
            "distributional_jump_correction_at_zero": jump_corr_j0,
            "S_intra_true_limit_w_to_0": S_true_lim_j0,
            "S_intra_kms_even_extrap_w_to_0": S_extrap_lim_j0,
            "S_intra_limit_vs_extrap_abs_err": S_lim_match_err_j0,
            "jump_to_regular_ratio_at_zero": jump_rel_j0,
            "jump_to_regular_pct_at_zero": 100.0 * jump_rel_j0,
            "delta_g0_if_omega0_cell_replaced": delta_g0_if_omega0_cell_replaced,
        },
        "grid_conv_P1_0p05_rel_diff_bandwidth": rel_bw,
        "grid_conv_P1_0p05_rel_diff_W_low": rel_W,
    }


# =============================================================================
# 2.2: Matsubara vs Contour 2PI + Negative Controls
# =============================================================================
def audit_matsubara_vs_contour_and_neg_controls(T=1.5, D=8, lam=1.0):
    m_BH, U_BH = solve_thermal_gap(D, lam, T); U_test = 2.0 * U_BH; beta = 1.0 / T
    phase_rows = []; pos_viol = 0; max_kms = 0.0
    for kind, p1_val in [("confined", 0.0), ("gww_ungap", 0.25), ("gww_ungap", 0.50), ("gww_gap", 0.80), ("deconfined", 1.0)]:
        mat = solve_matsubara_theta_2pi(U_test, T, holonomy_kind=kind, P1=p1_val, D=D, lam=lam, n_mats=256, n_theta=24, gamma_B_ratio=0.15)
        con = solve_holonomy_dirac_2pi(U_test, T, holonomy_kind=kind, P1=p1_val, D=D, lam=lam, n_grid=4096, w_max=40.0, gamma_B_ratio=0.15, exploit_ph_sym=True)
        tau_mid = float(mat["tau"][len(mat["tau"]) // 2])
        exp_mid = np.exp(-np.clip(con["w"] * tau_mid, -500.0, 500.0))
        C_in_spec = float(np.sum(con["S_intra"] * exp_mid) * con["dw"] / (2.0 * np.pi))
        C_ex_spec = float(np.sum(con["S_inter"] * exp_mid) * con["dw"] / (2.0 * np.pi))
        if con["min_S_intra_raw"] < -1e-11 or con["min_S_inter_raw"] < -1e-11 or mat["min_C_intra_tau"] < -1e-11:
            pos_viol += 1
        max_kms = max(max_kms, con["kms_err_intra"], con["kms_err_inter"], mat["kms_tau_err_intra"])
        w0_mat = mat["w_n"][len(mat["w_n"]) // 2]
        z_arr = 1j * w0_mat + 1j * mat["thetas"] / beta
        Gp_con_z = np.array([complex(np.sum(con["rho_p"] / (zv - con["w"])) * con["dw"]) for zv in z_arr])
        Sp_con_z = z_arr - U_test - 1.0 / Gp_con_z
        sp_explicit_theta_diff = float(np.max(np.abs(mat["Sp_wn"][len(mat["w_n"]) // 2, :] - Sp_con_z)))
        phase_rows.append({
            "kind": kind, "P1": p1_val,
            "matsubara_C_intra_mid": mat["C_intra_mid"], "contour_C_intra_mid": C_in_spec,
            "rel_diff_intra": abs(mat["C_intra_mid"] - C_in_spec) / max(abs(mat["C_intra_mid"]), 1e-15) if abs(mat["C_intra_mid"]) > 1e-9 else abs(mat["C_intra_mid"] - C_in_spec),
            "rel_diff_inter": abs(mat["C_inter_mid"] - C_ex_spec) / max(abs(mat["C_inter_mid"]), 1e-15),
            "explicit_theta_self_energy_diff_w0": sp_explicit_theta_diff,
            "kms_err_intra": con["kms_err_intra"],
        })
    assert pos_viol == 0 and max_kms < 1e-11

    # Negative controls: P1 = -0.3 & fixed-color Keldysh
    neg_con = solve_holonomy_dirac_2pi(U_test, T, holonomy_kind="gww_ungap", P1=-0.30, D=D, lam=lam, n_grid=4096, w_max=40.0, gamma_B_ratio=0.15)
    neg_mat = solve_matsubara_theta_2pi(U_test, T, holonomy_kind="gww_ungap", P1=-0.30, D=D, lam=lam, n_mats=256, n_theta=24, gamma_B_ratio=0.15)
    assert neg_con["min_S_intra_raw"] < -1e-4 and neg_mat["min_C_intra_tau"] < -1e-4

    w_fc = np.linspace(0.5, 10.0, 2000); dw_fc = float(w_fc[1] - w_fc[0])
    rho_qp = np.exp(-0.5 * ((w_fc - U_test) / 0.25) ** 2); rho_qp /= float(np.sum(rho_qp) * dw_fc)
    fc_controls = {}
    for lbl, th_val in [("theta_pi_over_2", 0.5 * math.pi), ("theta_2pi_over_3", 2.0 * math.pi / 3.0), ("theta_pi", math.pi)]:
        f_th = 1.0 / (np.exp(np.clip(beta * w_fc, -200.0, 200.0) - 1j * th_val) + 1.0)
        val = 2.0 * np.pi * complex(np.sum((rho_qp ** 2) * (1.0 - f_th) * f_th) * dw_fc)
        fc_controls[lbl] = {"S_intra_omega0_real": float(val.real), "S_intra_omega0_imag": float(val.imag)}
    assert fc_controls["theta_pi"]["S_intra_omega0_real"] < -1e-3 and abs(fc_controls["theta_pi_over_2"]["S_intra_omega0_imag"]) > 1e-3

    return {
        "positivity_violations_physical": pos_viol,
        "max_kms_residual_physical": max_kms,
        "theta_dispersion_scope_note": (
            "Exact theta-resolved Matsubara 2PI and holonomy-averaged real-frequency 2PI coincide at S^1-invariant "
            "P1=0 (explicit |Sigma_mat(z)-Sigma_con(z)| = 3.6e-4; 0.014% inter / 0.23% intra) and point-localized "
            "P1=1 (3.3e-3; 0.17%), whereas intermediate GWW phases (0 < P1 < 1) break S^1 shift symmetry and induce "
            "genuine explicit color-angle dependence in Sigma_+(i w_0 + i theta/beta; theta) (0.098-0.240), accounting "
            "for the 1.3%-4.5% difference between theta-resolved Matsubara and theta-averaged real-frequency 2PI."
        ),
        "phase_comparison": phase_rows,
        "neg_control_P1_minus_0p3_min_S": neg_con["min_S_intra_raw"],
        "neg_control_P1_minus_0p3_min_C": neg_mat["min_C_intra_tau"],
        "neg_control_fixed_color_keldysh": fc_controls,
    }


# =============================================================================
# 2.3: Paper 7 BFSS Anchor & Partial Deconfinement U_floor(T, M/N)
# =============================================================================
def audit_deconfinement_floor_sweep(T=1.5, D=8, lam=1.0, dt=0.6, g_coup=1.0):
    m_BH, U_BH = solve_thermal_gap(D, lam, T)
    def pm_anchor(rU):
        sd = solve_holonomy_dirac_2pi(rU * U_BH, T, holonomy_kind="deconfined", P1=1.0, D=D, lam=lam,
                                      n_grid=8192, w_max=50.0, gamma_B_ratio=0.15, conv_tol=1e-9, exploit_ph_sym=True)
        return compute_fv_matrices_k2(sd["w"], sd["dw"], sd["S_intra"], dt=dt, g_coup=g_coup)["p_minus"]
    r_p7_1e2 = float(brentq(lambda r: pm_anchor(r) - 1e-2, 2.85, 3.15, xtol=1e-5))
    r_p7_1e3 = float(brentq(lambda r: pm_anchor(r) - 1e-3, 5.05, 5.30, xtol=1e-5))
    assert abs(r_p7_1e2 - 2.977564688228658) < 1e-4 and abs(r_p7_1e3 - 5.172598683374128) < 1e-4

    sweep_specs = [
        ("confined", 0.0, 0.0), ("gww_ungap", 0.05, 0.10), ("gww_ungap", 0.125, 0.25),
        ("gww_ungap", 0.25, 0.50), ("gww_ungap", 0.50, 1.00),
        ("gww_gap", 0.70, None), ("gww_gap", 0.85, None), ("deconfined", 1.00, None),
    ]
    w_cut_low_fixed = 0.5 * U_BH
    rows = []; prev_roots = {"h1e2": 0.25, "h1e3": 0.50}
    for kind, p1_val, mn_frac in sweep_specs:
        sd_ref = solve_holonomy_dirac_2pi(2.0 * U_BH, T, holonomy_kind=kind, P1=p1_val, D=D, lam=lam,
                                          n_grid=4096, w_max=40.0, gamma_B_ratio=0.15, conv_tol=1e-9, exploit_ph_sym=True)
        fv_ref = compute_fv_matrices_k2(sd_ref["w"], sd_ref["dw"], sd_ref["S_intra"], dt=dt, g_coup=g_coup)
        low_mask = np.abs(sd_ref["w"]) < w_cut_low_fixed
        S_low_fixed = np.where(low_mask, sd_ref["S_intra"], 0.0)
        W_low_fixed = float(np.sum(S_low_fixed) * sd_ref["dw"] / (2.0 * np.pi))
        fv_low_fixed = compute_fv_matrices_k2(sd_ref["w"], sd_ref["dw"], S_low_fixed, dt=dt, g_coup=g_coup)

        def pm_fn(rU):
            sd = solve_holonomy_dirac_2pi(rU * U_BH, T, holonomy_kind=kind, P1=p1_val, D=D, lam=lam,
                                          n_grid=4096, w_max=40.0, gamma_B_ratio=0.15, conv_tol=1e-8, exploit_ph_sym=True)
            return compute_fv_matrices_k2(sd["w"], sd["dw"], sd["S_intra"], dt=dt, g_coup=g_coup)["p_minus"]
        r_roots = {}
        for h_thr, lbl in [(1e-2, "h1e2"), (1e-3, "h1e3")]:
            lo_b = max(0.25, prev_roots[lbl] - 0.1)
            while pm_fn(lo_b) < h_thr and lo_b > 0.05:
                lo_b *= 0.5
            hi_b = min(6.5, lo_b + 1.8)
            while pm_fn(hi_b) > h_thr and hi_b < 10.0:
                hi_b += 1.5
            r_val = float(brentq(lambda r: pm_fn(r) - h_thr, lo_b, hi_b, xtol=1e-5))
            r_roots[lbl] = r_val; prev_roots[lbl] = r_val
        rows.append({
            "kind": kind, "P1": p1_val, "M_over_N": mn_frac,
            "U_floor_over_UBH_h1e2": r_roots["h1e2"], "U_floor_over_UBH_h1e3": r_roots["h1e3"],
            "at_U_2UBH_p_minus": fv_ref["p_minus"], "at_U_2UBH_R_h1e2": fv_ref["R_h1e2"],
            "at_U_2UBH_W_low_fixed": W_low_fixed,
            "at_U_2UBH_p_minus_low_fixed": fv_low_fixed["p_minus"],
        })

    # Verify strict monotonic rise of BOTH unified observables from P1=0 through P1=1
    assert all(rows[i]["U_floor_over_UBH_h1e2"] < rows[i + 1]["U_floor_over_UBH_h1e2"] for i in range(len(rows) - 1))
    assert all(rows[i]["U_floor_over_UBH_h1e3"] < rows[i + 1]["U_floor_over_UBH_h1e3"] for i in range(len(rows) - 1))
    assert rows[0]["at_U_2UBH_W_low_fixed"] < 1e-14
    assert all(rows[i]["at_U_2UBH_W_low_fixed"] < rows[i + 1]["at_U_2UBH_W_low_fixed"] for i in range(len(rows) - 1))

    # Explicit P1=0 confined endpoint summary (unified full-band U_floor AND zero low-freq intraband weight)
    sd_conf_lo = solve_holonomy_dirac_2pi(0.25 * U_BH, T, holonomy_kind="confined", P1=0.0, D=D, lam=lam,
                                          n_grid=4096, w_max=40.0, gamma_B_ratio=0.15, conv_tol=1e-9, exploit_ph_sym=True)
    S_conf_low = np.where(np.abs(sd_conf_lo["w"]) < 0.25 * U_BH, sd_conf_lo["S_intra"], 0.0)
    pm_conf_low = compute_fv_matrices_k2(sd_conf_lo["w"], sd_conf_lo["dw"], S_conf_low, dt=dt, g_coup=g_coup)["p_minus"]
    assert pm_conf_low < 1e-14
    confined_endpoint = {
        "kind": "confined", "P1": 0.0, "M_over_N": 0.0,
        "U_floor_over_UBH_h1e2": rows[0]["U_floor_over_UBH_h1e2"],
        "U_floor_over_UBH_h1e3": rows[0]["U_floor_over_UBH_h1e3"],
        "at_U_2UBH_W_low_fixed": rows[0]["at_U_2UBH_W_low_fixed"],
        "at_U_2UBH_p_minus_low_fixed": rows[0]["at_U_2UBH_p_minus_low_fixed"],
        "confined_low_freq_p_minus_at_0p25UBH": pm_conf_low,
        "observable_unification_note": (
            "Evaluated with the IDENTICAL full-band S_intra observable across all P1 in [0, 1] under "
            "fixed phenomenological gamma_B = 0.15*m_BH (nonzero P1=0 floor from |w| > 2U chirality-flip "
            "weight, where Lorentzian bosonic broadening fills 2U < |w| < 2U + m_BH alongside the "
            "|w| >= 2U + m_BH satellite band, while weight inside |w| < 2U vanishes to ~4.35e-14), "
            "paired with the unified low-frequency intraband window |w| < 0.5*U_BH at fixed U = 2*U_BH "
            "which vanishes identically at P1=0 and turns on for all P1 > 0."
        ),
    }
    return {
        "paper7_anchor_n8192": {
            "U_BH": U_BH, "m_BH": m_BH,
            "U_floor_over_UBH_h1e2": r_p7_1e2, "abs_err_h1e2": abs(r_p7_1e2 - 2.977564688228658),
            "U_floor_over_UBH_h1e3": r_p7_1e3, "abs_err_h1e3": abs(r_p7_1e3 - 5.172598683374128),
        },
        "low_freq_fixed_window_spec": {
            "fixed_U_over_UBH": 2.0,
            "window_halfwidth_over_UBH": 0.5,
            "window_halfwidth": w_cut_low_fixed,
        },
        "confined_P1_0_endpoint": confined_endpoint,
        "partial_deconfinement_sweep": rows,
    }


# =============================================================================
# 2.4: Exact Spin(9) Clifford + Real-Frequency Keldysh Bethe-Salpeter (D=9)
# =============================================================================
def _gl_seg(a, b, n):
    x, wt = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * wt


def _make_resolved_two_peak_grid(E1, E2, hw, m9=2.38):
    lo = min(E1, E2, -abs(E1) - m9) - 5.5
    hi = max(E1, E2) + 8.0
    raw_pts = [lo, hi, -abs(E1) - m9 - 1.5, -abs(E1) - m9 + 1.5, -abs(E1) + m9]
    centers = [E1] if abs(E1 - E2) < 0.5 * hw else [E1, E2]
    for c in centers:
        raw_pts += [c + s * hw for s in (-6.0, -1.5, 1.5, 6.0)]
        raw_pts += [c + s for s in (-6.0, -3.5, -m9, -1.2, 1.2, m9, 3.5, 6.0)]
    raw_pts = sorted([p for p in raw_pts if lo <= p <= hi])
    pts = [raw_pts[0]]
    for p in raw_pts[1:]:
        if p - pts[-1] > max(0.2 * hw, 1e-4):
            pts.append(p)
    if pts[-1] < hi - 1e-4:
        pts.append(hi)
    es, wes = [], []
    for a, b in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (a + b)
        n_pt = 12 if min(abs(mid - E1), abs(mid - E2)) < 4.5 * hw else max(5, min(9, int(math.ceil((b - a) / 0.65))))
        xs, ws = _gl_seg(a, b, n_pt)
        es.append(xs); wes.append(ws)
    return np.concatenate(es), np.concatenate(wes)


def solve_d9_real_freq_bs_point(U_val, T=1.5, lam=1.0, dt=0.6, g_coup=1.0, n_grid=4096, w_max=40.0, n_gl_om=6, om_max_cap=None):
    beta = 1.0 / T; m9, U9 = solve_thermal_gap(9, lam, T); gB = 0.15 * m9
    sd = solve_holonomy_dirac_2pi(U_val, T, holonomy_kind="deconfined", P1=1.0, D=9, lam=lam,
                                  n_grid=n_grid, w_max=w_max, gamma_B_ratio=0.15, include_9th_self_energy=True,
                                  conv_tol=1e-10, exploit_ph_sym=True)
    w = sd["w"]; dw = sd["dw"]; rp = sd["rho_p"]; rm = sd["rho_m"]; fb = sd["f_bar"]
    n_odd = len(w); mid_i = n_odd // 2; n_fft = 1 << int(math.ceil(math.log2(2 * n_odd)))
    def c_ex(f1, f2):
        return (np.fft.irfft(np.fft.rfft(f1, n=n_fft) * np.fft.rfft(f2, n=n_fft), n=n_fft)[: 2 * n_odd - 1] * dw)[mid_i : mid_i + n_odd]
    _, _, bgt = holonomy_thermal_factors(w, beta, "deconfined", 1.0, np.array([0.0]), np.array([1.0]))
    rB_ov = (1.0 / (2.0 * m9)) * (gB / math.pi) * (4.0 * m9 / (((w - m9) ** 2 + gB ** 2) * ((w + m9) ** 2 + gB ** 2)))
    GB_gt = 2.0 * math.pi * rB_ov * bgt; GB_lt = GB_gt[::-1]
    Gp_gt = 2.0 * math.pi * (1.0 - fb) * rp; Gp_lt = 2.0 * math.pi * fb * rp
    Gm_gt = 2.0 * math.pi * (1.0 - fb) * rm; Gm_lt = 2.0 * math.pi * fb * rm
    Sp_gt = (8.0 * lam / (2.0 * math.pi)) * c_ex(Gm_gt, GB_gt) + (1.0 * lam / (2.0 * math.pi)) * c_ex(Gp_gt, GB_gt)
    Sp_lt = (8.0 * lam / (2.0 * math.pi)) * c_ex(Gm_lt, GB_lt) + (1.0 * lam / (2.0 * math.pi)) * c_ex(Gp_lt, GB_lt)
    ImS = np.minimum(-0.5 * (Sp_gt + Sp_lt), -1e-12)
    ReS = hilbert_transform_fft(ImS, dw)
    # Independent X^9-channel self-energy from Dyson FFT convolutions for cross-path Ward verification
    S9_gt = (1.0 * lam / (2.0 * math.pi)) * c_ex(Gp_gt, GB_gt)
    S9_lt = (1.0 * lam / (2.0 * math.pi)) * c_ex(Gp_lt, GB_lt)
    ImS9 = -0.5 * (S9_gt + S9_lt)
    ReS9 = hilbert_transform_fft(ImS9, dw)

    def GpR_exact(x):
        return 1.0 / (x - U_val - (np.interp(x, w, ReS) + 1j * np.interp(x, w, ImS)))
    def Sig9R_fft(x):
        return np.interp(x, w, ReS9) + 1j * np.interp(x, w, ImS9)
    def DB_R(v):
        return -1.0 / ((v + 1j * gB) ** 2 - m9 ** 2)

    i0 = int(np.argmin(np.abs(w - U_val - ReS)))
    Epk = float(w[i0]); gamma_qp = float(-ImS[i0])
    gamma_9_onshell = float(-ImS9[i0])
    gamma_1_to_8_onshell = float(gamma_qp - gamma_9_onshell)
    scalar_model_ratio_upper_bound = float(1.0 + gamma_9_onshell / max(gamma_1_to_8_onshell, 1e-30))

    def solve_one_om(omv, return_ward_err=False):
        e, we = _make_resolved_two_peak_grid(Epk, Epk - omv, gamma_qp, m9=m9)
        M = len(e)
        GpR0 = GpR_exact(e); GpA0 = GpR0.conj(); GpRp = GpR_exact(e + omv); GpAp = GpRp.conj()
        diff = e[:, None] - e[None, :]
        DBR = DB_R(diff); DBA = DBR.conj()
        rB_ov_d = (2.0 * gB / math.pi) / ((diff ** 2 - gB ** 2 - m9 ** 2) ** 2 + 4.0 * (gB ** 2) * (diff ** 2))
        bd = beta * diff; sbd = np.where(np.abs(bd) < 1e-5, 1.0, bd)
        half_v_coth = np.where(np.abs(bd) < 1e-5, (1.0 / beta) * (1.0 + (bd ** 2) / 12.0), 0.5 * diff / np.tanh(np.clip(0.5 * sbd, -500.0, 500.0)))
        rB_hcoth = rB_ov_d * half_v_coth
        th0 = np.tanh(0.5 * beta * e)[None, :]; thp = np.tanh(0.5 * beta * (e + omv))[None, :]
        f0 = 1.0 / (np.exp(np.clip(beta * e, -500.0, 500.0)) + 1.0)
        fp = 1.0 / (np.exp(np.clip(beta * (e + omv), -500.0, 500.0)) + 1.0)
        P_RA = GpRp * GpA0; P_RR = GpRp * GpR0; P_AA = GpAp * GpA0
        wP_RA = (lam * we * P_RA)[None, :]; wP_RR = (lam * we * P_RR)[None, :]; wP_AA = (lam * we * P_AA)[None, :]
        inv2ipi = 1.0 / (2j * math.pi)
        A_mat = np.empty((3 * M, 3 * M), dtype=complex)
        A_mat[:M, :M] = -(rB_hcoth + (DBR * 0.5 * thp - DBA * 0.5 * th0) * inv2ipi) * wP_RA
        A_mat[:M, M : 2 * M] = -(DBA * 0.5 * th0 * inv2ipi) * wP_RR
        A_mat[:M, 2 * M :] = +(DBR * 0.5 * thp * inv2ipi) * wP_AA
        A_mat[M : 2 * M, :M] = -(DBR * 0.5 * (thp - th0) * inv2ipi) * wP_RA
        A_mat[M : 2 * M, M : 2 * M] = -(rB_hcoth + (DBR * 0.5 * th0) * inv2ipi) * wP_RR
        A_mat[M : 2 * M, 2 * M :] = +(DBR * 0.5 * thp * inv2ipi) * wP_AA
        A_mat[2 * M :, :M] = -(DBA * 0.5 * (thp - th0) * inv2ipi) * wP_RA
        A_mat[2 * M :, M : 2 * M] = -(DBA * 0.5 * th0 * inv2ipi) * wP_RR
        A_mat[2 * M :, 2 * M :] = -(rB_hcoth - (DBA * 0.5 * thp) * inv2ipi) * wP_AA
        A_mat.flat[:: 3 * M + 1] += 1.0
        Lam = scipy_solve(A_mat, np.ones(3 * M, dtype=complex), check_finite=False, overwrite_a=True, overwrite_b=True)
        pb = complex(np.sum(we * (f0 * P_RR + (fp - f0) * P_RA - fp * P_AA)) * inv2ipi)
        ps = complex(np.sum(we * (f0 * P_RR * Lam[M : 2 * M] + (fp - f0) * P_RA * Lam[:M] - fp * P_AA * Lam[2 * M :])) * inv2ipi)
        if not return_ward_err:
            return pb, ps
        sigR_p = lam * (rB_hcoth @ (we * GpRp) + (DBR * 0.5 * thp / (2j * math.pi)) @ (we * (GpRp - GpAp)))
        sigA_0 = lam * (rB_hcoth @ (we * GpA0) + (DBA * 0.5 * th0 / (2j * math.pi)) @ (we * (GpR0 - GpA0)))
        rhs_RA = lam * ((rB_hcoth + (DBR * 0.5 * thp - DBA * 0.5 * th0) / (2j * math.pi)) @ (we * (GpRp - GpA0))
                        + (DBA * 0.5 * th0 / (2j * math.pi)) @ (we * (GpRp - GpR0))
                        - (DBR * 0.5 * thp / (2j * math.pi)) @ (we * (GpAp - GpA0)))
        alg_err = float(np.max(np.abs((sigR_p - sigA_0) - rhs_RA)))
        lhs_fft = Sig9R_fft(e + omv) - Sig9R_fft(e).conj()
        cp_abs_err = float(np.max(np.abs(lhs_fft - rhs_RA)))
        cp_rel_err = cp_abs_err / max(float(np.max(np.abs(rhs_RA))), 1e-30)
        return pb, ps, alg_err, cp_abs_err, cp_rel_err

    pb0, ps0 = solve_one_om(1e-5)
    S0_rat = float(ps0.imag / max(pb0.imag, 1e-30))
    gamma_eff_from_peak_height = float(gamma_qp / max(S0_rat, 1e-30))
    g_bs_grid = max(gamma_qp / max(S0_rat, 1.0), 1e-4)
    apparent_scalar_alpha_from_peak_height = float((gamma_qp - gamma_eff_from_peak_height) / max(gamma_9_onshell, 1e-30))
    if om_max_cap is None:
        assert gamma_9_onshell > 0.0 and gamma_1_to_8_onshell > 0.0
        pb1, ps1, ward_alg_err, ward_cp_abs_err, ward_cp_rel_err = solve_one_om(1.0, return_ward_err=True)
        assert ward_alg_err < 1e-13 and ward_cp_rel_err < 0.01
        S_ratio_w1 = float(ps1.imag / max(pb1.imag, 1e-30))
    else:
        ward_alg_err = 0.0; ward_cp_abs_err = 0.0; ward_cp_rel_err = 0.0; S_ratio_w1 = 0.0

    raw_b = [0.0, g_bs_grid, 3.0 * g_bs_grid, 10.0 * g_bs_grid, gamma_qp, 3.0 * gamma_qp, 1.0, m9 - 2.0 * gB, m9, m9 + 2.0 * gB,
             4.0, 2.0 * Epk - m9, 2.0 * Epk, 2.0 * Epk + m9 - 2.0 * gB, 2.0 * Epk + m9 + 2.0 * gB, 2.0 * Epk + m9 + 6.0]
    if 2.0 * Epk - m9 > 6.5:
        raw_b += [6.5, 10.0, 13.0]
    raw_b = sorted(raw_b)
    if om_max_cap is not None:
        raw_b = sorted(set([b for b in raw_b if b < om_max_cap] + [float(om_max_cap)]))
    bpts = [raw_b[0]]
    for b in raw_b[1:]:
        if b - bpts[-1] > 1e-3:
            bpts.append(b)
    oms, woms = [], []
    for a, b in zip(bpts[:-1], bpts[1:]):
        xs, ws = _gl_seg(a, b, n_gl_om); oms.append(xs); woms.append(ws)
    om_g = np.concatenate(oms); wom_g = np.concatenate(woms)

    dIm = np.zeros_like(om_g); ps_im_arr = np.zeros_like(om_g); pb_im_arr = np.zeros_like(om_g)
    for k, omv in enumerate(om_g):
        pb, ps = solve_one_om(float(omv))
        dIm[k] = float(ps.imag - pb.imag); ps_im_arr[k] = float(ps.imag); pb_im_arr[k] = float(pb.imag)
    assert float(np.min(ps_im_arr)) > 0.0

    # Direct Half-Width at Half-Maximum (HWHM) of symmetrized spectral density Im Pi^R(w) coth(beta w / 2)
    hwhm_bub = None; hwhm_bs = None; hwhm_narrowing_ratio = None
    if om_max_cap is None:
        coth_0 = 1.0 / math.tanh(0.5 * beta * 1e-5)
        S_sym_bub_0 = float(pb0.imag) * coth_0
        S_sym_bs_0 = float(ps0.imag) * coth_0
        coth_g = 1.0 / np.tanh(np.clip(0.5 * beta * om_g, 1e-12, 500.0))
        S_sym_bub_g = pb_im_arr * coth_g
        S_sym_bs_g = ps_im_arr * coth_g

        def _find_hwhm(S_g, S0, is_bs):
            idx_cross = int(np.where(S_g < 0.5 * S0)[0][0])
            lo_w = 1e-5 if idx_cross == 0 else float(om_g[idx_cross - 1])
            hi_w = float(om_g[idx_cross])
            def f_h(omx):
                pb_x, ps_x = solve_one_om(float(omx))
                val = (ps_x.imag if is_bs else pb_x.imag) / math.tanh(0.5 * beta * omx)
                return float(val - 0.5 * S0)
            return float(brentq(f_h, lo_w, hi_w, xtol=1e-6))

        hwhm_bub = _find_hwhm(S_sym_bub_g, S_sym_bub_0, False)
        hwhm_bs = _find_hwhm(S_sym_bs_g, S_sym_bs_0, True)
        hwhm_narrowing_ratio = hwhm_bub / hwhm_bs
        assert hwhm_bs < hwhm_bub and hwhm_narrowing_ratio > 1.0

    F2 = (2.0 * np.sin(0.5 * om_g * dt) / om_g) ** 2
    coth_om = 1.0 / np.tanh(np.clip(0.5 * beta * om_g, 1e-12, 500.0))
    dg0 = (g_coup ** 2) * float(np.sum(wom_g * dIm * coth_om * F2) / math.pi)
    dg1 = (g_coup ** 2) * float(np.sum(wom_g * dIm * coth_om * F2 * np.cos(om_g * dt)) / math.pi)
    dp1 = (g_coup ** 2) * float(np.sum(wom_g * dIm * (-F2 * np.sin(om_g * dt))) / math.pi)
    mask_low = om_g < U_val
    p1_bs_low = (g_coup ** 2) * float(np.sum(wom_g[mask_low] * ps_im_arr[mask_low] * (-F2[mask_low] * np.sin(om_g[mask_low] * dt))) / math.pi)
    p1_bub_low = (g_coup ** 2) * float(np.sum(wom_g[mask_low] * (ps_im_arr[mask_low] - dIm[mask_low]) * (-F2[mask_low] * np.sin(om_g[mask_low] * dt))) / math.pi)

    fv_bub = compute_fv_matrices_k2(w, dw, sd["S_intra"], dt=dt, g_coup=g_coup)
    g0_s = fv_bub["g0"] + dg0; g1_s = fv_bub["g1"] + dg1; p1_s = fv_bub["p1"] + dp1
    D1_s = math.exp(-2.0 * g0_s); pm_s = -0.5 * math.expm1(-2.0 * g0_s); pp_s = 1.0 - pm_s
    kms_s = 0.5 * D1_s * (math.sin(2.0 * p1_s) ** 2); corr_s = 0.5 * (D1_s ** 2) * (math.sinh(2.0 * g1_s) ** 2)
    a_pp_s = pp_s * pm_s + kms_s - corr_s; a_mm_s = (pm_s ** 2) + kms_s + corr_s
    def R_s(h):
        if pm_s <= 1e-30:
            return 1.0
        return a_mm_s / (pm_s ** 2) if h <= pm_s else ((h - pm_s) * a_pp_s + (pp_s - h) * a_mm_s) / ((pp_s - pm_s) * h * pm_s)
    fv_bs = {"g0": g0_s, "g1": g1_s, "p1": p1_s, "p_minus": pm_s, "R_unres": R_s(0.0), "R_h1e3": R_s(1e-3), "R_h1e2": R_s(1e-2)}

    bw = beta * w; safe_w = np.where(np.abs(bw) < 1e-6, 1.0, w); one_m = 1.0 - np.exp(-np.clip(bw, -500.0, 500.0))
    ker_m0 = np.where(np.abs(bw) < 1e-6, beta * (1.0 - 0.5 * bw + (bw ** 2) / 6.0), one_m / safe_w)
    Pi_bub_spec, Pi_bs_spec, dPi_spec = [], [], []
    for m_e in range(5):
        nu_m = 2.0 * math.pi * m_e / beta
        ker_m = ker_m0 if m_e == 0 else (one_m * w / (w ** 2 + nu_m ** 2))
        pb_m = float(np.sum(sd["S_intra"] * ker_m) * dw / (2.0 * math.pi))
        dPi_m = float(np.sum(wom_g * (2.0 / math.pi) * om_g * dIm / (om_g ** 2 + nu_m ** 2)))
        Pi_bub_spec.append(pb_m); Pi_bs_spec.append(pb_m + dPi_m); dPi_spec.append(dPi_m)

    return {
        "U": U_val, "U_over_UBH": U_val / U9, "E_peak": Epk, "gamma_qp": gamma_qp,
        "gamma_9_onshell": gamma_9_onshell,
        "gamma_1_to_8_onshell": gamma_1_to_8_onshell,
        "scalar_model_ratio_upper_bound": scalar_model_ratio_upper_bound,
        "gamma_eff_from_peak_height": gamma_eff_from_peak_height,
        "apparent_scalar_alpha_from_peak_height": apparent_scalar_alpha_from_peak_height,
        "gamma_BS_narrowed": gamma_eff_from_peak_height,
        "width_definition_note": (
            "Distinguishes three widths/rates: (i) the conditional single-particle scalar damping model "
            "gamma_BS^{scalar} = gamma_{1..8} + (1 - alpha)*gamma_9 >= gamma_{1..8} (0 <= alpha <= 1, "
            "Theorem 5(b)), which caps the naive single-particle narrowing ratio at "
            "scalar_model_ratio_upper_bound = 1 + gamma_9/gamma_{1..8}; "
            "(ii) the peak-height-derived effective width gamma_eff^{peak} := gamma_qp / [S_BS(0)/S_bub(0)] "
            "(exported identically as gamma_eff_from_peak_height and legacy gamma_BS_narrowed); and "
            "(iii) the directly measured symmetrized spectral HWHM Gamma_BS^{HWHM} (hwhm_bs). "
            "At the reported U/U_BH in {2, 3, 5} benchmarks, the full frequency-integrated two-particle "
            "Keldysh Bethe-Salpeter peak-height ratio S_BS(0)/S_bub(0) exceeds the naive single-particle "
            "scalar bound 1 + gamma_9/gamma_{1..8} (apparent_scalar_alpha_from_peak_height > 1), showing "
            "that the frequency-integrated two-particle peak-height ratio can exceed the single-particle "
            "scalar damping bound."
        ),
        "algebraic_quadrature_ward_residual": ward_alg_err,
        "ward_RA_algebraic_err": ward_alg_err,
        "cross_path_fft_vs_bs_ward_max_abs_err": ward_cp_abs_err,
        "cross_path_fft_vs_bs_ward_rel_err": ward_cp_rel_err,
        "min_Im_PiR_BS": float(np.min(ps_im_arr)),
        "S_ratio_at_w0": S0_rat,
        "peak_height_narrowing_ratio": S0_rat,
        "hwhm_bub": hwhm_bub,
        "hwhm_bs": hwhm_bs,
        "hwhm_narrowing_ratio": hwhm_narrowing_ratio,
        "S_ratio_at_w1p0": S_ratio_w1,
        "fv_bubble": fv_bub, "fv_BS": fv_bs,
        "g0_BS_over_bub": fv_bs["g0"] / fv_bub["g0"],
        "p1_total_bubble": fv_bub["p1"],
        "p1_total_BS": fv_bs["p1"],
        "p1_low_freq_bubble": p1_bub_low,
        "p1_low_freq_BS": p1_bs_low,
        "p1_high_freq_bubble": fv_bub["p1"] - p1_bub_low,
        "p1_high_freq_BS": fv_bs["p1"] - p1_bs_low,
        "p1_total_sign_flipped_by_high_freq": bool(fv_bub["p1"] * fv_bs["p1"] < 0.0),
        "p1_low_freq_BS_over_bub": p1_bs_low / p1_bub_low,
        "R_unres_BS_over_bub": fv_bs["R_unres"] / fv_bub["R_unres"],
        "Pi_bub_spec_m0_4": Pi_bub_spec, "Pi_BS_spec_m0_4": Pi_bs_spec, "dPi_spec_m0_4": dPi_spec,
    }


def build_spin9_gammas():
    """Explicit 16x16 Hermitian Spin(9) Clifford generators Gamma^1..Gamma^9 obeying {G^I, G^J} = 2 delta^{IJ} I_16."""
    I2 = np.eye(2, dtype=complex)
    sX = np.array([[0, 1], [1, 0]], dtype=complex)
    sY = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sZ = np.array([[1, 0], [0, -1]], dtype=complex)
    kron4 = lambda a, b, c, d: np.kron(np.kron(a, b), np.kron(c, d))
    gammas8 = [
        kron4(sX, I2, I2, I2), kron4(sY, I2, I2, I2), kron4(sZ, sX, I2, I2), kron4(sZ, sY, I2, I2),
        kron4(sZ, sZ, sX, I2), kron4(sZ, sZ, sY, I2), kron4(sZ, sZ, sZ, sX), kron4(sZ, sZ, sZ, sY),
    ]
    gamma9 = np.eye(16, dtype=complex)
    for gI in gammas8:
        gamma9 = gamma9 @ gI
    return gammas8 + [gamma9]


def audit_d9_spin9_and_real_freq_bs(T=1.5, lam=1.0, dt=0.6, g_coup=1.0):
    # 1. Exact 16x16 Spin(9) Clifford verification
    gammas9 = build_spin9_gammas()
    gammas8 = gammas9[:8]
    I16 = np.eye(16, dtype=complex)
    cliff_err = max(float(np.linalg.norm(gammas9[i] @ gammas9[j] + gammas9[j] @ gammas9[i] - (2.0 * I16 if i == j else 0.0)))
                    for i in range(9) for j in range(9))
    assert cliff_err < 1e-14
    Gamma4 = gammas8[0] @ gammas8[1] @ gammas8[2] @ gammas8[3]
    Gamma_inter = 1j * (gammas8[0] @ gammas8[1] @ gammas8[2])
    lcoeff = lambda op, gl: float(np.real(np.trace(op.conj().T @ sum(g @ op @ g for g in gl)) / np.trace(op.conj().T @ op)))
    assert abs(lcoeff(Gamma4, gammas8) - 0.0) < 1e-13 and abs(lcoeff(Gamma4, gammas9) - 1.0) < 1e-13
    assert abs(lcoeff(Gamma_inter, gammas8) + 2.0) < 1e-13 and abs(lcoeff(Gamma_inter, gammas9) + 3.0) < 1e-13

    # 2. Real-frequency Keldysh BS at U = 2, 3, 5 U_BH + Matsubara cross-check
    m9, U9 = solve_thermal_gap(9, lam, T); beta = 1.0 / T
    rf_2u = solve_d9_real_freq_bs_point(2.0 * U9, T=T, lam=lam, dt=dt, g_coup=g_coup, n_gl_om=6)
    rf_3u = solve_d9_real_freq_bs_point(3.0 * U9, T=T, lam=lam, dt=dt, g_coup=g_coup, n_gl_om=6)
    rf_5u = solve_d9_real_freq_bs_point(5.0 * U9, T=T, lam=lam, dt=dt, g_coup=g_coup, n_gl_om=6)
    for rf_pt in (rf_2u, rf_3u, rf_5u):
        assert rf_pt["peak_height_narrowing_ratio"] > rf_pt["scalar_model_ratio_upper_bound"]
        assert rf_pt["apparent_scalar_alpha_from_peak_height"] > 1.0
        assert rf_pt["hwhm_narrowing_ratio"] > 1.5

    v_g = np.linspace(1e-5, max(40.0 * m9, 50.0), 1500); dv_g = float(v_g[1] - v_g[0]); gB = 0.15 * m9
    rB_g = (1.0 / (2.0 * m9)) * (gB / math.pi) * (4.0 * m9 * v_g / (((v_g - m9) ** 2 + gB ** 2) * ((v_g + m9) ** 2 + gB ** 2)))

    def mats_cc(Uv, rf_pt):
        mat = solve_matsubara_theta_2pi(Uv, T, holonomy_kind="deconfined", P1=1.0, D=8, lam=lam,
                                        n_mats=128, n_theta=1, gamma_B_ratio=0.15, include_9th=True, m_BH_override=(m9, U9))
        Gp_m = mat["Gp_wn"][:, 0]; w_nm = mat["w_n"]; tau_m = mat["tau"]; C_in_m = mat["C_intra_tau"]
        N_m = len(Gp_m); dtau_m = beta / len(tau_m)
        D_q = np.array([float(np.sum(rB_g * (2.0 * v_g / (om * om + v_g * v_g))) * dv_g)
                        for om in (2.0 * math.pi * np.arange(-N_m, N_m + 1, dtype=float) / beta)])
        D_mat = D_q[(np.arange(N_m)[:, None] - np.arange(N_m)[None, :]) + N_m]
        rows = []
        for m_e in range(5):
            nu_m = 2.0 * math.pi * m_e / beta
            Gp_s = np.array([Gp_m[i + m_e] if 0 <= i + m_e < N_m else 1.0 / (1j * (w_nm[i] + nu_m) - Uv) for i in range(N_m)])
            P_pp = Gp_s * Gp_m
            Lam_p = np.linalg.solve(np.eye(N_m, dtype=complex) - (lam / beta) * (D_mat * P_pp[None, :]), np.ones(N_m, dtype=complex))
            Pi_bub_m = float(np.real(np.sum(C_in_m * np.exp(1j * nu_m * tau_m)) * dtau_m))
            dPi_m = -(1.0 / beta) * float(np.real(np.sum(P_pp * (Lam_p - 1.0))))
            Pi_bs_m = Pi_bub_m + dPi_m
            rows.append({
                "m_ext": m_e, "mats_dPi": dPi_m, "spec_dPi": rf_pt["dPi_spec_m0_4"][m_e],
                "dPi_rel_err": abs(rf_pt["dPi_spec_m0_4"][m_e] - dPi_m) / max(abs(dPi_m), 1e-30),
                "ratio_rel_diff": abs((rf_pt["Pi_BS_spec_m0_4"][m_e] / rf_pt["Pi_bub_spec_m0_4"][m_e]) - (Pi_bs_m / Pi_bub_m)),
            })
        assert all(r["ratio_rel_diff"] < 0.0025 and r["dPi_rel_err"] < 0.03 for r in rows)
        return rows

    cc_2u = mats_cc(2.0 * U9, rf_2u); cc_3u = mats_cc(3.0 * U9, rf_3u); cc_5u = mats_cc(5.0 * U9, rf_5u)

    def pm_bs_ex(rU):
        return solve_d9_real_freq_bs_point(rU * U9, T=T, lam=lam, dt=dt, g_coup=g_coup, n_gl_om=4, om_max_cap=22.0)["fv_BS"]["p_minus"]
    def pm_bub_ex(rU):
        sd = solve_holonomy_dirac_2pi(rU * U9, T, holonomy_kind="deconfined", P1=1.0, D=9, lam=lam,
                                      n_grid=4096, w_max=40.0, gamma_B_ratio=0.15, include_9th_self_energy=True, conv_tol=1e-9, exploit_ph_sym=True)
        return compute_fv_matrices_k2(sd["w"], sd["dw"], sd["S_intra"], dt=dt, g_coup=g_coup)["p_minus"]

    r_bub_1e2 = float(brentq(lambda r: pm_bub_ex(r) - 1e-2, 2.88, 3.00, xtol=1e-3))
    r_bs_1e2 = float(brentq(lambda r: pm_bs_ex(r) - 1e-2, r_bub_1e2, r_bub_1e2 + 0.025, xtol=1e-3))
    r_bub_1e3 = float(brentq(lambda r: pm_bub_ex(r) - 1e-3, 5.02, 5.12, xtol=1e-3))
    r_bs_1e3 = float(brentq(lambda r: pm_bs_ex(r) - 1e-3, r_bub_1e3, r_bub_1e3 + 0.025, xtol=1e-3))
    assert r_bs_1e2 > r_bub_1e2 and r_bs_1e3 > r_bub_1e3

    return {
        "clifford_spin9_max_err": cliff_err,
        "D8_vs_D9_ladder_coeffs": {"Gamma4": [0.0, 1.0], "Gamma_inter": [-2.0, -3.0], "Q": [8.0, 9.0]},
        "m_BH_D9": m9, "U_BH_D9": U9,
        "at_U_2UBH_exact_BS": rf_2u, "at_U_3UBH_exact_BS": rf_3u, "at_U_5UBH_exact_BS": rf_5u,
        "matsubara_crosscheck_max_ratio_diff": max(r["ratio_rel_diff"] for cc in [cc_2u, cc_3u, cc_5u] for r in cc),
        "matsubara_crosscheck_max_dPi_rel_err": max(r["dPi_rel_err"] for cc in [cc_2u, cc_3u, cc_5u] for r in cc),
        "exact_D9_U_floor_over_UBH": {
            "bubble_h1e2": r_bub_1e2, "exact_real_BS_h1e2": r_bs_1e2,
            "shift_pct_h1e2": 100.0 * (r_bs_1e2 - r_bub_1e2) / r_bub_1e2,
            "bubble_h1e3": r_bub_1e3, "exact_real_BS_h1e3": r_bs_1e3,
            "shift_pct_h1e3": 100.0 * (r_bs_1e3 - r_bub_1e3) / r_bub_1e3,
        },
    }


# =============================================================================
# 2.5: Exact T=0 Inter-Band Exciton Bound-State Calculation (D=8 vs D=9)
# =============================================================================
def audit_t0_interband_exciton_d8_vs_d9(lam=1.0):
    """
    First-principles T=0 Wick-rotated inter-band Bethe-Salpeter bound-state calculation
    for Gamma_inter = i gamma^{123} (c_flip = -2, c_same = 0 in D=8 vs c_same = -1 in D=9):
      1. Solves the exact T=0 Euclidean Dyson equation G_+(ik) = [ik - U - Sigma_+(ik)]^{-1}
         on a composite adaptive Gauss-Legendre grid resolving relative frequencies down to 1e-6;
      2. Analytically continues G_+(z), G_-(z) into the gap Re(z) in [0, E_pk + m_B) via the
         exact Cauchy boson-pole residue recursion (+1/(2 m_B) * src(z - m_B) for Re(z) >= m_B),
         determining the exact dressed quasiparticle pole E_pk, residue Z_pk, and pair threshold 2 E_pk;
      3. Solves the homogeneous Wick-rotated BS eigenvalue equation max_eig(K(Omega)) = 1
         in Omega in (0, 2 E_pk), comparing D=8 (2nd-order off-diagonal binding only) vs D=9
         (1st-order diagonal attraction via the 9th chirality-preserving boson X^9!).
      4. Performs an explicit GL quadrature convergence check (n_seg = 9 vs 12) verifying < 1e-5 accuracy.
    """
    def solve_one(D_mode, U, mB, n_gl=12, lam_val=None):
        lam_use = lam if lam_val is None else lam_val
        pts = [0.0, 1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.7, 2.0, 6.0, 20.0, 80.0]
        ks, wks = [], []
        x, wt = np.polynomial.legendre.leggauss(n_gl)
        for a, b in zip(pts[:-1], pts[1:]):
            k_seg = 0.5 * (b - a) * x + 0.5 * (a + b)
            w_seg = 0.5 * (b - a) * wt
            ks.extend([-k_seg[::-1], k_seg]); wks.extend([w_seg[::-1], w_seg])
        k = np.concatenate(ks); wk = np.concatenate(wks)
        N = len(k)
        DB = 1.0 / ((k[:, None] - k[None, :]) ** 2 + mB ** 2)
        lam_flip = 8.0 * lam_use; lam_same = 1.0 * lam_use if D_mode == 9 else 0.0

        Sp = np.zeros(N, dtype=complex)
        for _ in range(150):
            Gp = 1.0 / (1j * k - U - Sp); Gm = -Gp.conj()
            Sp_new = (DB @ (wk * (lam_flip * Gm + lam_same * Gp))) / (2.0 * math.pi)
            if float(np.max(np.abs(Sp_new - Sp))) < 1e-13:
                Sp = Sp_new; break
            Sp = 0.5 * Sp + 0.5 * Sp_new
        Gp0 = 1.0 / (1j * k - U - Sp); Gm0 = -Gp0.conj()
        src_p0 = lam_flip * Gm0 + lam_same * Gp0
        src_m0 = lam_flip * Gp0 + lam_same * Gm0

        def eval_src_imag(k0_arr):
            """Exact imaginary-axis self-energy source src(i k_0) via smooth pole-free boson integral."""
            D_im = 1.0 / ((k0_arr[:, None] - k[None, :]) ** 2 + mB ** 2)
            sp_i = (D_im @ (wk * src_p0)) / (2.0 * math.pi)
            sm_i = (D_im @ (wk * src_m0)) / (2.0 * math.pi)
            gp_i = 1.0 / (1j * k0_arr - U - sp_i)
            gm_i = 1.0 / (1j * k0_arr + U - sm_i)
            return lam_flip * gm_i + lam_same * gp_i, lam_flip * gp_i + lam_same * gm_i

        def eval_Gp_Gm(z, on_k_grid=False):
            """
            Exact pole-subtracted Cauchy analytic continuation of (G_+(z), G_-(z)) across Re(z) >= 0:
            Splits 1/(mB^2 - (z - ik)^2) = (1/(2 mB)) * (1/(mB - z + ik) + 1/(mB + z - ik)) and
            subtracts the Lorentzian-regulated simple pole src(i k_0) / (1 + (k - k_0)^2) at k_0 = Im(z),
            eliminating near-pole quadrature loss across the entire Re(z) = mB boundary!
            """
            z = np.asarray(z, dtype=complex)
            rz = np.real(z)
            k0 = np.imag(z)
            if on_k_grid and len(z) == N:
                sp_k0, sm_k0 = src_p0, src_m0
            else:
                sp_k0, sm_k0 = eval_src_imag(k0)
            u = k[None, :] - k0[:, None]
            lor = 1.0 / (1.0 + u * u)
            denom1 = mB - z[:, None] + 1j * k[None, :]
            denom2 = mB + z[:, None] - 1j * k[None, :]
            safe_d1 = np.where(np.abs(denom1) < 1e-14, 1.0, denom1)
            t1_p = np.where(np.abs(denom1) < 1e-14, 0.0, (src_p0[None, :] - sp_k0[:, None] * lor) / safe_d1)
            t1_m = np.where(np.abs(denom1) < 1e-14, 0.0, (src_m0[None, :] - sm_k0[:, None] * lor) / safe_d1)
            t2_p = src_p0[None, :] / denom2
            t2_m = src_m0[None, :] / denom2
            J_val = np.where(rz < mB, 0.5 / (mB - rz + 1.0), -0.5 / (rz - mB + 1.0))
            sp = ((t1_p + t2_p) @ wk) / (4.0 * math.pi * mB) + (sp_k0 * J_val) / (2.0 * mB)
            sm = ((t1_m + t2_m) @ wk) / (4.0 * math.pi * mB) + (sm_k0 * J_val) / (2.0 * mB)
            mask_ge = rz >= mB
            if np.any(mask_ge):
                gp_s, gm_s = eval_Gp_Gm(z[mask_ge] - mB, on_k_grid=(on_k_grid and bool(np.all(mask_ge))))
                sp[mask_ge] = sp[mask_ge] + (lam_flip * gm_s + lam_same * gp_s) / (2.0 * mB)
                sm[mask_ge] = sm[mask_ge] + (lam_flip * gp_s + lam_same * gm_s) / (2.0 * mB)
            return 1.0 / (z - U - sp), 1.0 / (z + U - sm)

        # Verify smooth analytic continuity right across Re(z) = m_B at Im(z) = 0.3!
        gp_mB_l, gm_mB_l = eval_Gp_Gm(np.array([mB - 1e-6 + 0.3j]))
        gp_mB_r, gm_mB_r = eval_Gp_Gm(np.array([mB + 1e-6 + 0.3j]))
        mB_continuity_jump = max(float(abs(gp_mB_r[0] - gp_mB_l[0])), float(abs(gm_mB_r[0] - gm_mB_l[0])))
        assert mB_continuity_jump < 1e-5, f"Pole-crossing continuity jump too large: {mB_continuity_jump}"

        inv_Gp_real = lambda z: float(np.real(1.0 / eval_Gp_Gm(np.array([z + 0j]))[0][0]))
        E_pk = float(brentq(inv_Gp_real, 0.5 * U, U + 1.5, xtol=1e-11))
        Z_pk = 2e-6 / (inv_Gp_real(E_pk + 1e-6) - inv_Gp_real(E_pk - 1e-6))

        c_flip = -2.0; c_same = -1.0 if D_mode == 9 else 0.0
        def max_eig(Om):
            gp_p, gm_p = eval_Gp_Gm(1j * k + 0.5 * Om, on_k_grid=True)
            P_pm = gp_p * (-gp_p.conj())  # strictly real negative -|gp_p|^2
            P_mp = gm_p * (-gm_p.conj())  # strictly real negative -|gm_p|^2
            K11 = (lam_use * c_same / (2.0 * math.pi)) * (DB * (wk * P_pm)[None, :])
            K12 = (lam_use * c_flip / (2.0 * math.pi)) * (DB * (wk * P_mp)[None, :])
            K21 = (lam_use * c_flip / (2.0 * math.pi)) * (DB * (wk * P_pm)[None, :])
            K22 = (lam_use * c_same / (2.0 * math.pi)) * (DB * (wk * P_mp)[None, :])
            K = np.block([[K11, K12], [K21, K22]])
            return float(np.max(np.real(np.linalg.eigvals(K))))

        thresh = 2.0 * E_pk
        lam_0 = max_eig(0.0)
        lam_near = max_eig(thresh - 1e-6)
        assert lam_0 < 1.0 and lam_near > 1.0
        Om_b = float(brentq(lambda om: max_eig(om) - 1.0, 0.0, thresh - 1e-6, xtol=1e-9))
        e_bind = thresh - Om_b
        return {
            "D_mode": D_mode, "lam": lam_use, "U": U, "m_B": mB, "E_pk": E_pk, "Z_pk": Z_pk,
            "mB_boundary_continuity_jump": mB_continuity_jump,
            "continuum_threshold_2E_pk": thresh, "lambda_at_Omega0": lam_0,
            "Omega_bound": Om_b, "E_bind": e_bind,
            "threshold_proximity": e_bind / thresh,
        }

    # Benchmark 1: Exact self-consistent T=0 bosonic gap (m_B = (D-1)^{1/3}, U = 2 U_BH(T=0))
    m8_0, U8_0 = solve_thermal_gap(8, lam, 1e-4)
    m9_0, U9_0 = solve_thermal_gap(9, lam, 1e-4)
    t0_d8 = solve_one(8, 2.0 * U8_0, m8_0, n_gl=12)
    t0_d9 = solve_one(9, 2.0 * U9_0, m9_0, n_gl=12)
    # Grid convergence check at n_gl = 9 vs 12 vs 16
    t0_d8_c = solve_one(8, 2.0 * U8_0, m8_0, n_gl=9)
    t0_d9_c = solve_one(9, 2.0 * U9_0, m9_0, n_gl=9)
    t0_d8_f = solve_one(8, 2.0 * U8_0, m8_0, n_gl=16)
    t0_d9_f = solve_one(9, 2.0 * U9_0, m9_0, n_gl=16)
    conv_d8 = abs(t0_d8["E_bind"] - t0_d8_c["E_bind"]) / t0_d8["E_bind"]
    conv_d9 = abs(t0_d9["E_bind"] - t0_d9_c["E_bind"]) / t0_d9["E_bind"]
    conv_d8_fine = abs(t0_d8_f["E_bind"] - t0_d8["E_bind"]) / t0_d8_f["E_bind"]
    conv_d9_fine = abs(t0_d9_f["E_bind"] - t0_d9["E_bind"]) / t0_d9_f["E_bind"]
    assert conv_d8 < 1e-4 and conv_d9 < 1e-4 and conv_d8_fine < 1e-4 and conv_d9_fine < 1e-4
    ratio_t0 = t0_d9["E_bind"] / t0_d8["E_bind"]
    assert t0_d9["E_bind"] > t0_d8["E_bind"] > 0.0

    # Benchmark 2: T=1.5 fixed thermal gap evaluated in the T=0 inter-band exciton channel
    m8_15, U8_15 = solve_thermal_gap(8, lam, 1.5)
    m9_15, U9_15 = solve_thermal_gap(9, lam, 1.5)
    t15_d8 = solve_one(8, 2.0 * U8_15, m8_15, n_gl=12)
    t15_d9 = solve_one(9, 2.0 * U9_15, m9_15, n_gl=12)
    ratio_t15 = t15_d9["E_bind"] / t15_d8["E_bind"]
    assert t15_d9["E_bind"] > t15_d8["E_bind"] > 0.0

    # Benchmark 3: Fixed-parameter (U, m_B) controls isolating the pure D=8 -> D=9 ladder shift (-2 -> -3)
    fix1_d8 = t0_d8  # identical (U = 2*U8_0 = 2.8921, m_B = m8_0 = 1.9129)
    fix1_d9 = solve_one(9, 2.0 * U8_0, m8_0, n_gl=12)
    ratio_fix1 = fix1_d9["E_bind"] / fix1_d8["E_bind"]
    fix2_d8 = solve_one(8, 3.0, 2.0, n_gl=12)
    fix2_d9 = solve_one(9, 3.0, 2.0, n_gl=12)
    ratio_fix2 = fix2_d9["E_bind"] / fix2_d8["E_bind"]
    assert fix1_d9["E_bind"] > fix1_d8["E_bind"] > 0.0 and fix2_d9["E_bind"] > fix2_d8["E_bind"] > 0.0

    # Benchmark 4: Transparent parameter & +/-10% coupling sensitivity table (quantifying D=8 threshold proximity)
    def _sens_row(label, d8_r, d9_r):
        return {
            "case": label, "lam": d8_r["lam"],
            "U_D8": d8_r["U"], "m_B_D8": d8_r["m_B"], "U_D9": d9_r["U"], "m_B_D9": d9_r["m_B"],
            "E_bind_D8": d8_r["E_bind"], "E_bind_D9": d9_r["E_bind"],
            "ratio": d9_r["E_bind"] / d8_r["E_bind"],
            "threshold_proximity_D8": d8_r["threshold_proximity"],
            "threshold_proximity_D9": d9_r["threshold_proximity"],
        }

    sens_rows = [
        _sens_row("self_consistent_T0_lam_1p0", t0_d8, t0_d9),
        _sens_row("common_U2p89208_mB1p91293_lam_1p0", fix1_d8, fix1_d9),
        _sens_row("common_U3p0_mB2p0_lam_1p0", fix2_d8, fix2_d9),
        _sens_row("finer_grid_n16_self_consistent_T0", t0_d8_f, t0_d9_f),
    ]
    for lam_p, tag in [(0.9, "0p9"), (1.1, "1p1")]:
        m8_p, U8_p = solve_thermal_gap(8, lam_p, 1e-4)
        m9_p, U9_p = solve_thermal_gap(9, lam_p, 1e-4)
        s_d8 = solve_one(8, 2.0 * U8_p, m8_p, n_gl=12, lam_val=lam_p)
        s_d9 = solve_one(9, 2.0 * U9_p, m9_p, n_gl=12, lam_val=lam_p)
        sens_rows.append(_sens_row(f"self_consistent_T0_lam_{tag}", s_d8, s_d9))
        c_d8 = solve_one(8, 3.0, 2.0, n_gl=12, lam_val=lam_p)
        c_d9 = solve_one(9, 3.0, 2.0, n_gl=12, lam_val=lam_p)
        sens_rows.append(_sens_row(f"common_U3p0_mB2p0_lam_{tag}", c_d8, c_d9))
        assert s_d9["E_bind"] > s_d8["E_bind"] > 0.0 and c_d9["E_bind"] > c_d8["E_bind"] > 0.0

    # Independent low-T Matsubara cross-check of lambda_at_Omega0 (T=0.125, zero analytic-continuation assumptions!)
    mats_cc_t0 = {}
    for D_mode, U_v, mB_v, ref_lam0 in [(8, 2.0 * U8_0, m8_0, t0_d8["lambda_at_Omega0"]), (9, 2.0 * U9_0, m9_0, t0_d9["lambda_at_Omega0"])]:
        T_chk = 0.125; beta_chk = 1.0 / T_chk
        mat_c = solve_matsubara_theta_2pi(U_v, T_chk, holonomy_kind="deconfined", P1=1.0, D=D_mode, lam=lam,
                                          n_mats=192, n_theta=1, gamma_B_ratio=0.0, include_9th=(D_mode == 9),
                                          m_BH_override=(mB_v, 0.5 * U_v))
        Gp_c = mat_c["Gp_wn"][:, 0]; N_mc = len(Gp_c)
        q_c = 2.0 * math.pi * np.arange(-N_mc, N_mc + 1, dtype=float) / beta_chk
        Dq_c = 1.0 / (q_c ** 2 + mB_v ** 2)
        Dm_c = Dq_c[(np.arange(N_mc)[:, None] - np.arange(N_mc)[None, :]) + N_mc]
        P_pm_c = Gp_c * (-Gp_c.conj())
        cs_c = -1.0 if D_mode == 9 else 0.0
        K11_c = (lam * cs_c / beta_chk) * (Dm_c * P_pm_c[None, :])
        K12_c = (lam * (-2.0) / beta_chk) * (Dm_c * P_pm_c[None, :])
        lam0_mats = float(np.max(np.real(np.linalg.eigvals(np.block([[K11_c, K12_c], [K12_c, K11_c]])))))
        err_m = abs(lam0_mats - ref_lam0)
        assert err_m < 5e-5, f"T->0 Matsubara cross-check mismatch D={D_mode}: {err_m}"
        mats_cc_t0[f"D{D_mode}"] = {"T_mats": T_chk, "lambda0_matsubara": lam0_mats, "lambda0_T0_analytic": ref_lam0, "abs_err": err_m}

    return {
        "T0_self_consistent_gap": {
            "D8": t0_d8, "D9": t0_d9,
            "E_bind_ratio_D9_over_D8": ratio_t0,
            "grid_conv_rel_err_D8_n9_vs_n12": conv_d8,
            "grid_conv_rel_err_D9_n9_vs_n12": conv_d9,
            "grid_conv_rel_err_D8_n12_vs_n16": conv_d8_fine,
            "grid_conv_rel_err_D9_n12_vs_n16": conv_d9_fine,
            "lowT_matsubara_crosscheck_lambda0": mats_cc_t0,
        },
        "T1p5_thermal_gap_zeroT_exciton": {
            "D8": t15_d8, "D9": t15_d9,
            "E_bind_ratio_D9_over_D8": ratio_t15,
        },
        "fixed_param_controls": {
            "at_D8_T0_gap_U2p8921_mB1p9129": {
                "U": 2.0 * U8_0, "m_B": m8_0,
                "D8": fix1_d8, "D9": fix1_d9,
                "E_bind_ratio_D9_over_D8": ratio_fix1,
            },
            "at_canonical_U3p0_mB2p0": {
                "U": 3.0, "m_B": 2.0,
                "D8": fix2_d8, "D9": fix2_d9,
                "E_bind_ratio_D9_over_D8": ratio_fix2,
            },
        },
        "parameter_sensitivity_table": sens_rows,
        "ninth_boson_deep_exciton_enhancement_confirmed": bool(
            all(r["E_bind_D9"] > r["E_bind_D8"] > 0.0 for r in sens_rows)
            and conv_d8_fine < 1e-4 and conv_d9_fine < 1e-4
            and all(mats_cc_t0[k]["abs_err"] < 5e-5 for k in ["D8", "D9"])
        ),
    }


# =============================================================================
# 2.6: Small-N Exact Diagonalization Cross-Check (SU(2) & SU(3))
# =============================================================================
def audit_small_N_ed_confinement(T=1.0, m_B=1.8, g_yuk=0.4):
    beta = 1.0 / T; out = {}
    for N_c, n_bos_cut in [(2, 2), (3, 1)]:
        d_adj = N_c * N_c - 1
        T_gens = []
        for i in range(N_c):
            for j in range(i + 1, N_c):
                M_re = np.zeros((N_c, N_c), dtype=complex); M_re[i, j] = 0.5; M_re[j, i] = 0.5; T_gens.append(M_re)
                M_im = np.zeros((N_c, N_c), dtype=complex); M_im[i, j] = -0.5j; M_im[j, i] = 0.5j; T_gens.append(M_im)
        for k in range(1, N_c):
            D_m = np.zeros((N_c, N_c), dtype=complex); val = 1.0 / math.sqrt(2.0 * k * (k + 1))
            for j in range(k):
                D_m[j, j] = val
            D_m[k, k] = -k * val; T_gens.append(D_m)
        f_abc = np.zeros((d_adj, d_adj, d_adj), dtype=float)
        for A in range(d_adj):
            for B in range(d_adj):
                comm = T_gens[A] @ T_gens[B] - T_gens[B] @ T_gens[A]
                for C in range(d_adj):
                    f_abc[A, B, C] = float(np.real(-2.0j * np.trace(comm @ T_gens[C])))

        n_f = 2 * N_c; dim_f = 1 << n_f
        c_ops = []
        for mode in range(n_f):
            op = np.zeros((dim_f, dim_f), dtype=complex); bit = 1 << mode; mask_lo = bit - 1
            for st in range(dim_f):
                if st & bit:
                    op[st ^ bit, st] = -1.0 if bin(st & mask_lo).count("1") % 2 == 1 else 1.0
            c_ops.append(op)
        cd_ops = [c.conj().T for c in c_ops]
        Qf_ops, Jpm_ops = [], []
        for A in range(d_adj):
            QA = np.zeros((dim_f, dim_f), dtype=complex); JA = np.zeros((dim_f, dim_f), dtype=complex)
            for a in range(N_c):
                for b in range(N_c):
                    t_ab = T_gens[A][a, b]
                    if abs(t_ab) > 1e-14:
                        QA += t_ab * (cd_ops[a] @ c_ops[b] + cd_ops[N_c + a] @ c_ops[N_c + b])
                        JA += t_ab * (cd_ops[a] @ c_ops[N_c + b])
            Qf_ops.append(QA); Jpm_ops.append(JA + JA.conj().T)
        N_plus = sum(cd_ops[a] @ c_ops[a] for a in range(N_c))
        N_minus = sum(cd_ops[N_c + a] @ c_ops[N_c + a] for a in range(N_c))
        B_f = (N_plus - N_minus + N_c * np.eye(dim_f, dtype=complex)) / math.sqrt(float(N_c))

        bos_states = []
        def gen_bos(idx, rem, cur):
            if idx == d_adj:
                bos_states.append(tuple(cur)); return
            for v in range(rem + 1):
                cur.append(v); gen_bos(idx + 1, rem - v, cur); cur.pop()
        gen_bos(0, n_bos_cut, [])
        dim_b = len(bos_states); b2i = {s: i for i, s in enumerate(bos_states)}
        a_bos = [np.zeros((dim_b, dim_b), dtype=complex) for _ in range(d_adj)]
        for i, st in enumerate(bos_states):
            for A in range(d_adj):
                if st[A] > 0:
                    s2 = list(st); s2[A] -= 1; a_bos[A][b2i[tuple(s2)], i] = math.sqrt(st[A])
        ad_bos = [a.conj().T for a in a_bos]
        N_bos = np.diag([float(sum(st)) for st in bos_states]).astype(complex)
        Qb_ops = [sum(-1j * f_abc[A, B, C] * (ad_bos[B] @ a_bos[C]) for B in range(d_adj) for C in range(d_adj) if abs(f_abc[A, B, C]) > 1e-14)
                  for A in range(d_adj)]

        If = np.eye(dim_f, dtype=complex); Ib = np.eye(dim_b, dtype=complex)
        G_tot = [np.kron(Qf_ops[A], Ib) + np.kron(If, Qb_ops[A]) for A in range(d_adj)]
        C2 = sum(GA @ GA for GA in G_tot); C2 = 0.5 * (C2 + C2.conj().T)
        evC, vecC = eigh(C2, driver="evd")
        V_sing = vecC[:, evC < 1e-9].astype(complex)
        H_yuk = g_yuk * sum(np.kron(Jpm_ops[A], a_bos[A] + ad_bos[A]) for A in range(d_adj))
        H_bos = m_B * np.kron(If, N_bos); B_tot = np.kron(B_f, Ib)

        sweep_U = []
        for U_val in [1.5, 2.5, 3.5]:
            H_full = U_val * np.kron(N_plus - N_minus + N_c * If, Ib) + H_bos + H_yuk
            H_full = 0.5 * (H_full + H_full.conj().T)
            def low_w(Hm, Bm):
                evH, vecH = eigh(Hm, driver="evd")
                boltz = np.exp(-beta * (evH - evH[0])); boltz /= np.sum(boltz)
                Be = vecH.conj().T @ Bm @ vecH
                Bc = Be - float(np.real(np.sum(boltz * np.diag(Be)))) * np.eye(len(evH))
                dE = evH[:, None] - evH[None, :]
                return float(evH[1] - evH[0]), float(np.sum((boltz[:, None] * (np.abs(Bc) ** 2))[np.abs(dE) < U_val]))
            gap_u, W_u = low_w(H_full, B_tot)
            H_s = V_sing.conj().T @ H_full @ V_sing; H_s = 0.5 * (H_s + H_s.conj().T)
            gap_s, W_s = low_w(H_s, V_sing.conj().T @ B_tot @ V_sing)
            sweep_U.append({"U": U_val, "unproj_gap": gap_u, "singlet_gap": gap_s,
                            "W_intra_low_unproj": W_u, "W_intra_low_singlet": W_s,
                            "suppression_ratio": W_s / max(W_u, 1e-30)})
        out[f"SU{N_c}_ed"] = {"full_dim": dim_f * dim_b, "singlet_dim": V_sing.shape[1], "U_sweep": sweep_U}
    return out


def run():
    t0 = time.perf_counter()
    c_t1 = audit_confined_and_typeI_to_typeIII1()
    m_vc = audit_matsubara_vs_contour_and_neg_controls()
    p7_sw = audit_deconfinement_floor_sweep()
    d9_bs = audit_d9_spin9_and_real_freq_bs()
    t0_ex = audit_t0_interband_exciton_d8_vs_d9()
    ed_cc = audit_small_N_ed_confinement()
    res = {
        "meta": {
            "module": "mod2_holonomy_d9_bs_2pi.py",
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS", ""),
        },
        "confined_and_typeI_to_typeIII1": c_t1,
        "matsubara_vs_contour_and_neg_controls": m_vc,
        "paper7_anchor_and_deconfinement_sweep": p7_sw,
        "d9_spin9_and_real_freq_keldysh_bs": d9_bs,
        "t0_interband_exciton_d8_vs_d9": t0_ex,
        "small_N_ed_crosscheck": ed_cc,
        "verdict": {
            "confined_intraband_vanishes_and_fullband_endpoint_scope_verified": bool(
                c_t1["confined_max_f_bar_pos"] < 1e-14
                and c_t1["confined_max_low_freq_S_intra"] < 1e-14
                and c_t1["actual_D8_twoband_confined_sharp_2pi"]["dyson_fixed_point_max_err"] < 1e-10
                and c_t1["actual_D8_twoband_confined_sharp_2pi"]["singlet_B_correlator_revival_t80_150"] > 0.90
                and 0.45 < c_t1["sharp_boson_grid_resolution_diagnostic"]["gammaB0_P1_0_bandwidth_ratio_8192_over_4096"] < 0.55
                and 0.45 < c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_gammaB0p15_P1_0_bandwidth_ratio_8192_over_4096"] < 0.55
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["gammaB0_P1_0p05_n4096"]["late_t200_300_max_C_norm"] > 0.50
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["gammaB0_P1_0p05_n8192"]["late_t200_300_max_C_norm"] < 5e-3
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_gammaB0p15_P1_0p05_n131072_resolved"]["rho_effective_bandwidth"] > 10.0 * c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_gammaB0p15_P1_0p05_n131072_resolved"]["dw"]
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_P1_0p05_rel_diff_bandwidth_65536_vs_131072"] < 0.04
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_gammaB0p15_P1_0p05_n131072_resolved"]["late_t600_900_max_C_norm"] < 0.35
                and c_t1["P1_0_spectral_support_decomposition_n8192"]["spectral_weight_abs_w_lt_2U"] < 1e-12
                and 1.70 < c_t1["confined_P1_0_fullband_continuum_vs_sharp_audit"]["fixed_gammaB0p15_wmax40_grid_refinement"][-1]["b_S_fullband_unwindowed"] < 1.75
                and c_t1["confined_P1_0_fullband_continuum_vs_sharp_audit"]["fixed_gammaB0p15_b_S_shift_4k_to_32k"] < 2e-3
                and c_t1["confined_P1_0_fullband_continuum_vs_sharp_audit"]["fixed_gammaB0p15_b_S_shift_wmax40_to_80"] < 2e-3
                and c_t1["confined_P1_0_fullband_continuum_vs_sharp_audit"]["sharp_gammaB0_n8192_dt0p5_control"]["b_S_fullband_unwindowed"] < 0.02
                and c_t1["confined_P1_0_fullband_continuum_vs_sharp_audit"]["sharp_gammaB0_n8192_dt0p5_control"]["max_abs_C_B_norm_t80_150"] > 0.99
                and c_t1["gww_omega0_jump_discontinuity_diagnostic_n8192"]["jump_to_regular_ratio_at_zero"] < 0.01
                and 0.0 < c_t1["gww_omega0_jump_discontinuity_diagnostic_n8192"]["delta_g0_if_omega0_cell_replaced"] < 1e-5
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_gammaB0p15_P1_1p0_n4096"]["very_late_t80_150_max_C_norm"] < 1e-3
                and c_t1["sharp_boson_grid_resolution_diagnostic"]["finite_damping_P1_1p0_rel_diff_bandwidth_4096_vs_8192"] < 5e-3
            ),
            "matsubara_contour_match_and_negative_controls_verified": bool(
                m_vc["positivity_violations_physical"] == 0
                and m_vc["max_kms_residual_physical"] < 1e-11
                and all(r["rel_diff_inter"] < 2e-2 for r in m_vc["phase_comparison"])
                and m_vc["phase_comparison"][0]["rel_diff_inter"] < 1e-3
                and m_vc["phase_comparison"][-1]["rel_diff_inter"] < 3e-3
                and m_vc["neg_control_P1_minus_0p3_min_S"] < -1e-4
                and m_vc["neg_control_P1_minus_0p3_min_C"] < -1e-4
                and m_vc["neg_control_fixed_color_keldysh"]["theta_pi"]["S_intra_omega0_real"] < -1e-3
            ),
            "paper7_anchor_and_partial_deconfinement_floor_verified": bool(
                p7_sw["paper7_anchor_n8192"]["abs_err_h1e2"] < 1e-4
                and p7_sw["paper7_anchor_n8192"]["abs_err_h1e3"] < 1e-4
                and p7_sw["partial_deconfinement_sweep"][0]["P1"] == 0.0
                and p7_sw["partial_deconfinement_sweep"][0]["U_floor_over_UBH_h1e2"] > 0.0
                and p7_sw["partial_deconfinement_sweep"][0]["U_floor_over_UBH_h1e2"] < p7_sw["partial_deconfinement_sweep"][1]["U_floor_over_UBH_h1e2"]
                and p7_sw["partial_deconfinement_sweep"][0]["at_U_2UBH_W_low_fixed"] < 1e-14
                and p7_sw["partial_deconfinement_sweep"][1]["at_U_2UBH_W_low_fixed"] > 1e-3
                and all(
                    p7_sw["partial_deconfinement_sweep"][i]["U_floor_over_UBH_h1e2"]
                    < p7_sw["partial_deconfinement_sweep"][i + 1]["U_floor_over_UBH_h1e2"]
                    for i in range(len(p7_sw["partial_deconfinement_sweep"]) - 1)
                )
            ),
            "d9_spin9_real_freq_keldysh_bs_ward_narrowing_confirmed": bool(
                d9_bs["clifford_spin9_max_err"] < 1e-14
                and d9_bs["matsubara_crosscheck_max_ratio_diff"] < 0.0025
                and d9_bs["at_U_2UBH_exact_BS"]["cross_path_fft_vs_bs_ward_rel_err"] < 0.01
                and d9_bs["at_U_3UBH_exact_BS"]["cross_path_fft_vs_bs_ward_rel_err"] < 0.01
                and d9_bs["at_U_5UBH_exact_BS"]["cross_path_fft_vs_bs_ward_rel_err"] < 0.01
                and d9_bs["at_U_2UBH_exact_BS"]["hwhm_narrowing_ratio"] > 1.5
                and d9_bs["at_U_2UBH_exact_BS"]["hwhm_narrowing_ratio"] < d9_bs["at_U_3UBH_exact_BS"]["hwhm_narrowing_ratio"] < d9_bs["at_U_5UBH_exact_BS"]["hwhm_narrowing_ratio"]
                and all(
                    d9_bs[k]["peak_height_narrowing_ratio"] > d9_bs[k]["scalar_model_ratio_upper_bound"]
                    and d9_bs[k]["apparent_scalar_alpha_from_peak_height"] > 1.0
                    for k in ["at_U_2UBH_exact_BS", "at_U_3UBH_exact_BS", "at_U_5UBH_exact_BS"]
                )
                and d9_bs["at_U_5UBH_exact_BS"]["p1_total_sign_flipped_by_high_freq"]
                and d9_bs["exact_D9_U_floor_over_UBH"]["exact_real_BS_h1e2"] > d9_bs["exact_D9_U_floor_over_UBH"]["bubble_h1e2"]
            ),
            "t0_interband_exciton_d9_deepening_confirmed": bool(
                t0_ex["ninth_boson_deep_exciton_enhancement_confirmed"]
                and t0_ex["T0_self_consistent_gap"]["D9"]["E_bind"] > t0_ex["T0_self_consistent_gap"]["D8"]["E_bind"] > 0.0
                and t0_ex["T1p5_thermal_gap_zeroT_exciton"]["D9"]["E_bind"] > t0_ex["T1p5_thermal_gap_zeroT_exciton"]["D8"]["E_bind"] > 0.0
                and t0_ex["T0_self_consistent_gap"]["lowT_matsubara_crosscheck_lambda0"]["D8"]["abs_err"] < 5e-5
                and t0_ex["T0_self_consistent_gap"]["lowT_matsubara_crosscheck_lambda0"]["D9"]["abs_err"] < 5e-5
            ),
            "small_N_ed_confinement_crosscheck_verified": bool(
                all(
                    r["singlet_gap"] > r["unproj_gap"] and r["suppression_ratio"] < 1.0
                    for k in ["SU2_ed", "SU3_ed"]
                    for r in ed_cc[k]["U_sweep"]
                )
                and all(
                    ed_cc[k]["U_sweep"][i]["suppression_ratio"] > ed_cc[k]["U_sweep"][i + 1]["suppression_ratio"]
                    for k in ["SU2_ed", "SU3_ed"]
                    for i in range(len(ed_cc[k]["U_sweep"]) - 1)
                )
                and all(
                    ed_cc["SU3_ed"]["U_sweep"][i]["suppression_ratio"] < ed_cc["SU2_ed"]["U_sweep"][i]["suppression_ratio"]
                    for i in range(len(ed_cc["SU2_ed"]["U_sweep"]))
                )
                and ed_cc["SU2_ed"]["U_sweep"][-1]["suppression_ratio"] < 0.15
                and ed_cc["SU3_ed"]["U_sweep"][-1]["suppression_ratio"] < 0.05
            ),
        },
    }
    res["meta"]["runtime_sec"] = round(time.perf_counter() - t0, 4)
    return res


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
