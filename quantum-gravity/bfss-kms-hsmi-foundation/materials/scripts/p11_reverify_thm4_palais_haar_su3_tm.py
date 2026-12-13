#!/usr/bin/env python3
"""Verification Script (Theorem 4):
All-(D,N) != (2,2) Palais Slice Weyl Limit-Point Dichotomy,
Haar-Toeplitz & GWW-Fenchel-Young Duality + Fejer-Riesz Certified T_c & 16F BMN Winding Modes,
T=0 D=2, N=3 SU(3) McCormick Interval SDP + Exact Rational Procesi 7-Basis RR (Tier III Proxy Control),
Broadened Takenaka-Malmquist 60-Digit Conditioning & Universal Logarithmic Horizon t_max^{info}.

Platform / Epistemic Tiers:
  - Palais slice Weyl limit-point classification, Haar-Toeplitz / GWW-FY / Fejer-Riesz SOS,
    16F BMN free winding modes, TM Christoffel-Darboux & Dirac-comb ceiling: Deductive (Tier I / II)
  - T=0 D=2, N=3 massive bosonic SU(3) YM McCormick SDP + Procesi RR: Bosonic Proxy Control (Tier III)
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
from typing import Any

import cvxpy as cp
import mpmath as mp
import numpy as np
import scipy.optimize as sopt
import sympy as sp


# =============================================================================
# Part 4A: All-(D,N) != (2,2) Palais Slice Weyl Limit-Point Dichotomy
# =============================================================================

def enumerate_isotypic_types(N: int) -> list[tuple[tuple[int, int], ...]]:
    res: list[tuple[tuple[int, int], ...]] = []

    def bt(rem: int, min_key: tuple[int, int], cur: list[tuple[int, int]]) -> None:
        if rem == 0:
            res.append(tuple(cur))
            return
        for n in range(1, rem + 1):
            for m in range(1, rem // n + 1):
                key = (n, m)
                if key < min_key:
                    continue
                cur.append(key)
                bt(rem - n * m, key, cur)
                cur.pop()

    bt(N, (1, 1), [])
    return res


def palais_stratum_invariants(D: int, N: int, iso: tuple[tuple[int, int], ...]) -> dict[str, Any]:
    s = len(iso)
    sum_n2 = sum(n * n for n, _ in iso)
    sum_m2 = sum(m * m for _, m in iso)
    dim_V = D * (N * N - 1)
    dim_G = N * N - 1
    dim_H = sum_m2 - 1
    dim_VH = D * (sum_n2 - 1)
    dim_NG_mod_H = sum_n2 - s
    dim_QH = dim_VH - dim_NG_mod_H
    dim_Q = dim_V - dim_G
    codim_Q = dim_Q - dim_QH
    d_perp_def = dim_V - dim_G + dim_H - dim_QH
    d_perp_closed = (D - 1) * (N * N - sum_n2) + sum(m * m - 1 for _, m in iso)
    c_weyl = sp.Rational((d_perp_closed - 1) * (d_perp_closed - 3), 4)
    return {
        "iso": [list(x) for x in iso],
        "dim_H": dim_H,
        "codim_Q": codim_Q,
        "d_perp_def": d_perp_def,
        "d_perp": d_perp_closed,
        "c_weyl": str(c_weyl),
        "is_principal": int(iso == ((N, 1),)),
        "limit_point": int(d_perp_closed >= 4),
    }


def verify_part_4a_palais_weyl_dichotomy() -> dict[str, Any]:
    # Enumerate ALL orbit types across D in {2, 3, 4, 9}, N in {2, 3, 4, 5, 6}
    scan_rows = []
    formula_exact_all = 1
    codim_relation_exact_all = 1
    lb_exact_all = 1
    dichotomy_exact_all = 1
    su3_d2_singular_dperps: list[int] = []
    su3_d2_singular_strata: list[dict[str, Any]] = []
    d2_n2_strata: list[dict[str, Any]] = []
    d2_n2_min_dperp = 999

    for D in [2, 3, 4, 9]:
        for N in [2, 3, 4, 5, 6]:
            isos = enumerate_isotypic_types(N)
            sing_dperps: list[int] = []
            sing_codims: list[int] = []
            for iso in isos:
                inv = palais_stratum_invariants(D, N, iso)
                if inv["d_perp_def"] != inv["d_perp"]:
                    formula_exact_all = 0
                if inv["codim_Q"] != inv["d_perp"] - inv["dim_H"]:
                    codim_relation_exact_all = 0
                if inv["is_principal"] == 0:
                    sing_dperps.append(inv["d_perp"])
                    sing_codims.append(inv["codim_Q"])
                    if inv["d_perp"] < 2 * (D - 1) * (N - 1):
                        lb_exact_all = 0
                    if D == 2 and N == 3:
                        su3_d2_singular_strata.append(inv)
                    if D == 2 and N == 2:
                        d2_n2_strata.append(inv)
            min_dp = min(sing_dperps)
            min_cod = min(sing_codims)
            dim_Q = (D - 1) * N * N - D + 1
            all_lp = int(min_dp >= 4)
            expected_lp = int(not (D == 2 and N == 2))
            if all_lp != expected_lp or int(dim_Q >= 4) != expected_lp:
                dichotomy_exact_all = 0
            if D == 2 and N == 3:
                su3_d2_singular_dperps = sorted(sing_dperps)
            if D == 2 and N == 2:
                d2_n2_min_dperp = min_dp
            scan_rows.append(
                {
                    "D": D,
                    "N": N,
                    "n_singular_strata": len(sing_dperps),
                    "min_d_perp": min_dp,
                    "min_quotient_codim": min_cod,
                    "singular_d_perps": sorted(sing_dperps),
                    "singular_quotient_codims": sorted(sing_codims),
                    "analytic_lb_2Dm1Nm1": 2 * (D - 1) * (N - 1),
                    "dim_Q": dim_Q,
                    "all_limit_point": all_lp,
                }
            )

    # Explicit D = N = 2 illustration distinguishing normal-slice d_perp(H) from quotient codim d_perp(H) - dim H:
    d2_n2_parallel = [r for r in d2_n2_strata if r["iso"] == [[1, 1], [1, 1]]][0]
    d2_n2_origin = [r for r in d2_n2_strata if r["iso"] == [[1, 2]]][0]

    # Also verify D = 1 negative control: Weyl Vandermonde gives d_perp = 3 (limit-circle!) for N = 2, 3
    c_weyl_d3 = sp.Rational((3 - 1) * (3 - 3), 4)  # 0 < 3/4 -> limit-circle!
    c_weyl_d2 = sp.Rational((2 - 1) * (2 - 3), 4)  # -1/4 < 3/4 -> limit-circle!
    c_weyl_d4 = sp.Rational((4 - 1) * (4 - 3), 4)  # 3/4 -> limit-point!

    return {
        "formula_exact_all": formula_exact_all,
        "codim_relation_exact_all": codim_relation_exact_all,
        "lb_2Dm1Nm1_exact_all": lb_exact_all,
        "dichotomy_exact_all": dichotomy_exact_all,
        "su3_d2_singular_dperps": su3_d2_singular_dperps,
        "su3_d2_singular_strata": sorted(su3_d2_singular_strata, key=lambda r: r["d_perp"]),
        "d2_n2_neg_control_min_dperp": d2_n2_min_dperp,
        "d2_n2_illustration": {
            "parallel_pair": {
                "iso": d2_n2_parallel["iso"],
                "dim_H": d2_n2_parallel["dim_H"],
                "normal_slice_d_perp": d2_n2_parallel["d_perp"],
                "quotient_stratum_codim": d2_n2_parallel["codim_Q"],
            },
            "origin": {
                "iso": d2_n2_origin["iso"],
                "dim_H": d2_n2_origin["dim_H"],
                "normal_slice_d_perp": d2_n2_origin["d_perp"],
                "quotient_stratum_codim": d2_n2_origin["codim_Q"],
            },
        },
        "weyl_c_at_2_3_4": [str(c_weyl_d2), str(c_weyl_d3), str(c_weyl_d4)],
        "scan_rows": scan_rows,
    }


# =============================================================================
# Part 4B: Haar-Toeplitz, GWW-FY Duality, Fejer-Riesz Certified T_c & 16F BMN Winding
# =============================================================================

def _solve_clarabel(prob: cp.Problem) -> tuple[float, str]:
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=500)
    return float(prob.value), str(prob.status)


def gww_exact(g: float) -> tuple[float, float]:
    if g <= 0.5:
        return -g * g, g
    return -2.0 * g + 0.75 + 0.5 * math.log(2.0 * g), 1.0 - 0.25 / g


def solve_gww_toeplitz_lb(g: float, M: int) -> tuple[float, float, str]:
    u = cp.Variable(M)
    rows = []
    for i in range(M + 1):
        row = []
        for j in range(M + 1):
            d = abs(i - j)
            row.append(1.0 if d == 0 else u[d - 1])
        rows.append(row)
    T_mat = cp.bmat(rows)
    inv_rt_m = 1.0 / np.sqrt(np.arange(1, M + 1, dtype=np.float64))
    obj = -2.0 * g * u[0] + cp.sum_squares(cp.multiply(inv_rt_m, u))
    val, status = _solve_clarabel(cp.Problem(cp.Minimize(obj), [T_mat >> 0]))
    return val, float(u.value[0]), status


def solve_gww_fejer_riesz_ub(g: float, M: int) -> tuple[float, np.ndarray, str]:
    Q = cp.Variable((M + 1, M + 1), symmetric=True)
    u_list = [cp.sum([Q[j, j + m] for j in range(M + 1 - m)]) for m in range(1, M + 1)]
    u_expr = cp.hstack(u_list)
    inv_rt_m = 1.0 / np.sqrt(np.arange(1, M + 1, dtype=np.float64))
    obj = -2.0 * g * u_expr[0] + cp.sum_squares(cp.multiply(inv_rt_m, u_expr))
    _, status = _solve_clarabel(cp.Problem(cp.Minimize(obj), [Q >> 0, cp.trace(Q) == 1.0]))
    Qn = 0.5 * (np.asarray(Q.value, dtype=np.float64) + np.asarray(Q.value, dtype=np.float64).T)
    ev, evec = np.linalg.eigh(Qn)
    ev = np.maximum(ev, 0.0)
    ev /= np.sum(ev)
    Qp = (evec * ev) @ evec.T
    u_proj = np.array([np.sum([Qp[j, j + m] for j in range(M + 1 - m)]) for m in range(1, M + 1)], dtype=np.float64)
    val_cert = float(-2.0 * g * u_proj[0] + np.sum((u_proj ** 2) / np.arange(1, M + 1, dtype=np.float64)))
    return val_cert, u_proj, status


def verify_part_4b_haar_gww_bmn_and_tc() -> dict[str, Any]:
    # 1. GWW Haar-Toeplitz LB vs Fejer-Riesz SOS UB convergence at g = 1.0 (gapped phase!) and g = 0.4 (ungapped!)
    f_ex_1, u1_ex_1 = gww_exact(1.0)
    gww_conv_rows = []
    clarabel_statuses_4b: list[str] = []
    for M in [2, 6, 12, 24]:
        fl, ul, st_l = solve_gww_toeplitz_lb(1.0, M)
        fh, uh, st_h = solve_gww_fejer_riesz_ub(1.0, M)
        clarabel_statuses_4b.extend([st_l, st_h])
        gww_conv_rows.append(
            {
                "M": M,
                "F_lb": fl,
                "F_exact": f_ex_1,
                "F_ub_FR": fh,
                "gap": fh - fl,
                "contains_exact": int(fl <= f_ex_1 + 1e-8 and f_ex_1 <= fh + 1e-8),
                "u1_FR": float(uh[0]),
                "status_lb": st_l,
                "status_ub": st_h,
            }
        )

    # Ungapped check g = 0.4: exact match to < 1e-9 already at M = 4!
    f_ex_04, _ = gww_exact(0.4)
    fl_04, _, st_l04 = solve_gww_toeplitz_lb(0.4, 4)
    fh_04, _, st_h04 = solve_gww_fejer_riesz_ub(0.4, 4)
    clarabel_statuses_4b.extend([st_l04, st_h04])

    # 2. Exact 16F BMN free winding-mode factorization (mu = 12 => w3 = 4, w6 = 2, wF = 3, y = exp(-beta))
    #    a_m(y) = 1 - (3 y^{4m} + 6 y^{2m} - (-1)^m * 8 y^{3m})
    #           = (1 - y^m)^3 (1 + 3 y^m)   for EVEN m  (strictly > 0 for all y in (0, 1)!)
    #           = (1 - 3 y^m) (1 + y^m)^3   for ODD m   (vanishes at y_H = 1/3 => T_H = 1 / ln 3!)
    ys = sp.Symbol("y", positive=True)
    a_even_raw = sp.expand(1 - (3 * ys ** 4 + 6 * ys ** 2 - 8 * ys ** 3))
    a_even_fac = sp.expand((1 - ys) ** 3 * (1 + 3 * ys))
    a_odd_raw = sp.expand(1 - (3 * ys ** 4 + 6 * ys ** 2 + 8 * ys ** 3))
    a_odd_fac = sp.expand((1 - 3 * ys) * (1 + ys) ** 3)
    bmn_even_diff = int(sp.simplify(a_even_raw - a_even_fac) == 0)
    bmn_odd_diff = int(sp.simplify(a_odd_raw - a_odd_fac) == 0)
    T_H_bmn = 1.0 / math.log(3.0)
    # Verify single unstable mode m_* = 1 on (T_H, 3 T_H]: at T = 1.5 * T_H, a_1 < 0 while a_m > 0 for all m >= 2!
    y_mid = math.exp(-1.0 / (1.5 * T_H_bmn))
    a_modes_mid = [
        (1.0 - (y_mid ** m)) ** 3 * (1.0 + 3.0 * (y_mid ** m))
        if (m % 2 == 0)
        else (1.0 - 3.0 * (y_mid ** m)) * ((1.0 + (y_mid ** m)) ** 3)
        for m in range(1, 13)
    ]

    # 3. Fejer-Riesz certified upper bound on T_c for D=2 independent quartic gauged MQM (g = 0.25, 0.50, 1.00)
    #    Deconfined Fejer-Riesz SOS variational witness using exact quadratic reference Omega + Haar-Toeplitz:
    #    For gauged D=2 quartic H = sum_{I=1}^2 [(1/2) Tr(P_I^2 + X_I^2) + (g/N) Tr(X_I^4)]:
    #      Confined phase exact E_0(g) = BIPZ exact ground-state energy (T-independent in confined phase!).
    #      Deconfined certified Fejer-Riesz upper bound F_FR(T, g) = min_{Omega, Q>>0, Tr Q=1}
    #        [ F_free_FR(T, Omega; Q) + (1/2)(1 - Omega^2) x2_FR + g * (2 x2_FR^2 + Var_rho(h)) ... ]
    #      Specifically, at fixed Omega and Q >> 0 (M_fr = 10), exact free energy of shifted oscillators
    #      with holonomy distribution rho_Q(th) is:
    #        F_free(Q) = (Omega/2) + T * sum_{m=1}^M (1/m)(1 - exp(-m beta Omega)) u_m^2
    #                    - T * sum_{m>M} (1/m) exp(-m beta Omega) * 0   (ZERO tail because u_{m>M} == 0!)
                    # Exact free-boson holonomy term:
                    # (1/N^2) F_sing^free(beta; Omega) = Omega/2 + T sum_{m>=1} (1/m)(1 - e^{-m beta Omega}) |u_m|^2.
                    # Exact Wick expectation of (1/N) Tr(X^4) in Gaussian holonomy state with variance
                    # x_2(th_i - th_j) = (1/(2 Omega)) * (1 + 2 sum_{k>=1} e^{-k beta Omega} cos(k(th_i - th_j)))
                    # is <Tr X^4>/N = 2 * integral dth1 dth2 dth3 rho(th1) rho(th2) rho(th3) G(th1-th2) G(th2-th3),
                    # computed exactly via Fourier moments u_m (finite sum since u_{m>M} = 0):
                    #   int G(th1-th2) G(th2-th3) dmu^3 = sum_{k, l} c_k c_l u_k u_{l - k} u_{-l},
                    # with c_0 = 1/(2 Omega) and c_k = e^{-|k| beta Omega}/(2 Omega).
    def bipz_e0(g_val: float) -> float:
        # Exact BIPZ planar ground-state energy of 1-MQM H = sum_i (p_i^2/2 + x_i^2/2 + g x_i^4)
        # normalized so at g = 0, mu_F = 1 and E_0/N^2 = 1/2 (hence 2 * E_0 for D = 2 independent matrices).
        def area_fn(mu_v: float) -> float:
            xm2 = (math.sqrt(1.0 + 16.0 * g_val * mu_v) - 1.0) / (4.0 * g_val)
            xm = math.sqrt(xm2)
            # Substitute x = xm * sin(th) on [0, pi/2] to remove sqrt endpoint singularities cleanly!
            xi, wi = np.polynomial.legendre.leggauss(48)
            th = 0.25 * math.pi * (xi + 1.0)
            w = 0.25 * math.pi * wi
            x = xm * np.sin(th)
            # 2 mu - x^2 - 2 g x^4 = (xm^2 - x^2) * (1 + 2 g (xm^2 + x^2)) = xm^2 cos^2(th) * (1 + 2 g xm^2 (1 + sin^2 th))
            integ = (xm ** 2) * (np.cos(th) ** 2) * np.sqrt(1.0 + 2.0 * g_val * xm2 * (1.0 + np.sin(th) ** 2))
            return (2.0 / math.pi) * float(np.sum(w * integ))

        mu_sol = float(sopt.brentq(lambda m_v: area_fn(m_v) - 1.0, 0.5, 50.0, xtol=1e-13))
        xm2 = (math.sqrt(1.0 + 16.0 * g_val * mu_sol) - 1.0) / (4.0 * g_val)
        xm = math.sqrt(xm2)
        xi, wi = np.polynomial.legendre.leggauss(48)
        th = 0.25 * math.pi * (xi + 1.0)
        w = 0.25 * math.pi * wi
        rad = np.sqrt(1.0 + 2.0 * g_val * xm2 * (1.0 + np.sin(th) ** 2))
        e_pot_kin = (2.0 / (3.0 * math.pi)) * float(np.sum(w * (xm ** 4) * (np.cos(th) ** 4) * (rad ** 3)))
        return mu_sol - e_pot_kin

    # Compute Fejer-Riesz certified T_c upper bound for D = 2 quartic at g in {0.25, 0.50, 1.00}
    # Using exact confined 2*E_0^{BIPZ}(g) vs Fejer-Riesz deconfined Peierls-Bogoliubov upper bound F_FR(T, g):
    # At T where F_FR(T, g) < 2*E_0^{BIPZ}(g), the system MUST be deconfined, certifying T_c^{exact}(g) < T!
    tc_rows = []
    for g_val in [0.25, 0.50, 1.00]:
        e0_conf = bipz_e0(g_val)

        # Precompute Fejer-Riesz profiles once per g_src and check CLARABEL optimal status
        fr_profiles = []
        for g_src in [0.6, 1.0, 1.8, 3.0]:
            _, u_vec_p, st_p = solve_gww_fejer_riesz_ub(g_src, 10)
            clarabel_statuses_4b.append(st_p)
            fr_profiles.append((u_vec_p, np.concatenate([[1.0], u_vec_p])))

        def f_fr_deconf(T_val: float) -> float:
            beta = 1.0 / T_val
            # Optimize over Omega > 0 and GWW-type Fejer-Riesz profile g_src (M=10):
            # Evaluate on a clean deterministic grid of (Omega, g_src) -> every point is an exact variational UB!
            best = 1e9
            for u_vec, u_full in fr_profiles:
                for Om in [1.0, 1.4, 1.8, 2.2, 2.8]:
                    # Exact free-boson + Haar free energy (zero dropped tail!)
                    ms = np.arange(1, 11, dtype=np.float64)
                    em = np.exp(-ms * beta * Om)
                    # Exact D = 2 free-boson + Haar free energy (zero dropped tail since u_{m>10} = 0;
                    # D = 2 has Hagedorn factor 1 - 2 e^{-m beta Om}, turning negative for T > Om / ln 2).
                    f_d2_free = Om + T_val * float(np.sum(((1.0 - 2.0 * em) / ms) * (u_vec ** 2)))
                    # Exact x2(rho) for each of the D = 2 identical matrices:
                    x2 = (0.5 / Om) * (1.0 + 2.0 * float(np.sum(em * (u_vec ** 2))))
                    # Exact <Tr X^4>/N = 2 sum_{k,l} c_k c_l u_k u_{l-k} u_{-l} with c_k = e^{-|k| beta Om}/(2 Om)
                    # (exact finite sum over |k|, |l| <= 10 since u_m = 0 for |m| > 10):
                    ks = np.arange(-10, 11)
                    ck = np.exp(-np.abs(ks) * beta * Om) / (2.0 * Om)
                    uk = np.array([u_full[abs(int(k))] for k in ks])
                    # Sum_{k, l} c_k c_l u_k u_l u_{l-k} (exact finite sum; note |l-k|<=10 else u=0)
                    s_x4 = 0.0
                    for ik, k_val in enumerate(ks):
                        for il, l_val in enumerate(ks):
                            dkl = abs(int(l_val - k_val))
                            if dkl <= 10:
                                s_x4 += ck[ik] * ck[il] * uk[ik] * uk[il] * u_full[dkl]
                    x4 = 2.0 * s_x4
                    # D = 2 independent quartic matrices: F_PB = F_d2_free + 2 * (0.5*(1 - Om^2)*x2 + g * x4)
                    f_pb = f_d2_free + 2.0 * (0.5 * (1.0 - Om * Om) * x2 + g_val * x4)
                    if f_pb < best:
                        best = f_pb
            return best

        # Confined D = 2 exact BIPZ ground-state energy is 2 * bipz_e0(g_val)!
        e0_d2_conf = 2.0 * e0_conf
        T_cert = float(sopt.brentq(lambda Tv: f_fr_deconf(Tv) - e0_d2_conf, 1.5, 5.0, xtol=1e-4))
        tc_rows.append(
            {
                "g": g_val,
                "E0_D2_BIPZ_conf": e0_d2_conf,
                "T_c_cert_FR_ub": T_cert,
                "F_FR_at_Tcert_plus_0p1": f_fr_deconf(T_cert + 0.1),
            }
        )

    # 4. Exact rational (Fraction) tighter T_c upper-bound certification across ALL FOUR couplings
    #    g in {0.25, 0.50, 1.00, 2.00} using strictly positive 1-harmonic trial density
    #    rho(theta) = (1 + cos(theta))/(2*pi) (u_0 = 1, u_1 = 1/2, u_{m>=2} = 0):
    #      - Rational lower bound E_lo < 2 * E_0^{BIPZ}(g) via exact Legendre grand-potential
    #        duality at turning point a_0 (12-term binomial series + exact geometric tail + Heron sqrt UB).
    #      - Rational upper bound F_hi > F_PB(g, T, Omega; rho) via 14-term alternating exp(-Omega/T) series.
    def _sqrt_ub_frac(x_f: Fraction, iters: int = 8) -> Fraction:
        # AM-GM guarantee: (1 + x/2)^2 = 1 + x + x^2/4 > x, and every Heron step stays strictly >= sqrt(x)
        s = Fraction(1) + x_f / 2
        for _ in range(iters):
            s = (s + x_f / s) / 2
        return s

    def _exp_neg_bounds_frac(y_f: Fraction, n_terms: int = 14) -> tuple[Fraction, Fraction]:
        # For 0 < y < 1, partial sum of 14 terms (k=0..13, last term negative) is strict lower bound;
        # adding the k=14 positive term gives strict upper bound.
        s = Fraction(0)
        term = Fraction(1)
        for k in range(n_terms):
            s = s + term if (k % 2 == 0) else s - term
            term = term * y_f / (k + 1)
        return s, s + term

    def _wallis_cos_even_frac(m: int) -> Fraction:
        num = 1
        den = 1
        for j in range(1, m + 1):
            num *= 2 * j - 1
            den *= 2 * j
        return Fraction(num, den)

    exact_tc_specs = [
        (Fraction(1, 4), Fraction(201, 100), Fraction(1204, 1000), Fraction(140, 100)),
        (Fraction(1, 2), Fraction(235, 100), Fraction(1119, 1000), Fraction(162, 100)),
        (Fraction(1, 1), Fraction(281, 100), Fraction(1026, 1000), Fraction(194, 100)),
        (Fraction(2, 1), Fraction(342, 100), Fraction(932, 1000), Fraction(235, 100)),
    ]
    tc_exact_rat_rows = []
    for g_f, t_f, a0_f, om_f in exact_tc_specs:
        a02 = a0_f * a0_f
        mu0 = a02 / 2 + g_f * a02 * a02
        c_fac = 1 + 4 * g_f * a02
        z_f = (2 * g_f * a02) / c_fac
        s_hi = _sqrt_ub_frac(c_fac, 8)
        sqrt_ub_ok = int(s_hi * s_hi >= c_fac)

        b_k = Fraction(1)
        z_pow = Fraction(1)
        series_sum = Fraction(0)
        for k in range(12):
            series_sum += b_k * _wallis_cos_even_frac(k + 2) * z_pow
            b_k = b_k * Fraction(2 * k - 3, 2 * (k + 1))
            z_pow *= z_f
        term_12 = b_k * _wallis_cos_even_frac(14) * z_pow
        tail_ub = term_12 / (1 - z_f)
        omega_hi = Fraction(1, 3) * (a02 * a02) * c_fac * s_hi * (series_sum + tail_ub)
        e_lo = 2 * (mu0 - omega_hi)

        q_lo, q_hi = _exp_neg_bounds_frac(om_f / t_f, 14)
        c_q = -t_f / 2 + (1 - om_f * om_f) / (4 * om_f) + g_f / (om_f * om_f)
        c_q_term = c_q * q_lo if c_q < 0 else c_q * q_hi
        f_hi = (
            om_f
            + t_f / 4
            + (1 - om_f * om_f) / (2 * om_f)
            + g_f / (om_f * om_f)
            + c_q_term
            + (g_f / (2 * om_f * om_f)) * (q_hi * q_hi)
        )
        margin_f = e_lo - f_hi
        tc_exact_rat_rows.append(
            {
                "g": float(g_f),
                "T_c_ub_exact_rational": float(t_f),
                "a0": float(a0_f),
                "Omega": float(om_f),
                "E_lo_rational": float(e_lo),
                "E0_D2_BIPZ_float_ref": 2.0 * bipz_e0(float(g_f)),
                "F_hi_rational": float(f_hi),
                "margin_E_lo_minus_F_hi": float(margin_f),
                "sqrt_ub_verified": sqrt_ub_ok,
                "term12_pos_verified": int(term_12 > 0 and Fraction(0) < z_f < Fraction(1, 2)),
                "strict_F_hi_lt_E_lo": int(f_hi < e_lo),
            }
        )

    return {
        "gww_g1_conv_rows": gww_conv_rows,
        "gww_g1_M2_gap": gww_conv_rows[0]["gap"],
        "gww_g1_M24_gap": gww_conv_rows[-1]["gap"],
        "gww_g04_gap_M4": fh_04 - fl_04,
        "clarabel_all_optimal_4b": int(all(s == "optimal" for s in clarabel_statuses_4b)),
        "clarabel_solves_4b_count": len(clarabel_statuses_4b),
        "bmn_even_factorization_exact": bmn_even_diff,
        "bmn_odd_factorization_exact": bmn_odd_diff,
        "bmn_T_H_exact": T_H_bmn,
        "bmn_single_unstable_mode_at_1p5TH": int(a_modes_mid[0] < 0.0 and all(v > 0.0 for v in a_modes_mid[1:])),
        "d2_quartic_Tc_cert_rows": tc_rows,
        "d2_quartic_Tc_exact_rational_rows": tc_exact_rat_rows,
    }


# =============================================================================
# Part 4C: T=0 D=2, N=3 SU(3) McCormick Interval SDP + Rational Procesi RR (Tier III Bosonic Proxy)
# =============================================================================

def verify_su3_exact_rational_moments() -> tuple[dict[tuple[int, int], sp.Rational], dict[str, sp.Rational]]:
    # 1. Symbolic Cartan verification of Tr(A^k) for A(X1) = (1/2) ad_{X1}^T ad_{X1} on su(3)
    l1, l2 = sp.symbols("l1 l2", real=True)
    l3 = -(l1 + l2)
    u_c = sp.expand(l1 ** 2 + l2 ** 2 + l3 ** 2)
    t3_c = sp.expand(l1 ** 3 + l2 ** 3 + l3 ** 3)
    diffs2 = [(l1 - l2) ** 2, (l2 - l3) ** 2, (l3 - l1) ** 2]
    trA = sp.expand(sum(diffs2))
    trA2 = sp.expand(sp.Rational(1, 2) * sum(d ** 2 for d in diffs2))
    trA3 = sp.expand(sp.Rational(1, 4) * sum(d ** 3 for d in diffs2))
    disc2_c = sp.expand(diffs2[0] * diffs2[1] * diffs2[2])
    if sp.expand(trA - 3 * u_c) != 0 or sp.expand(trA2 - sp.Rational(9, 4) * u_c ** 2) != 0:
        raise RuntimeError("Cartan A(X1) trace identity failed")
    if sp.expand(trA3 - (sp.Rational(33, 16) * u_c ** 3 - sp.Rational(9, 4) * t3_c ** 2)) != 0:
        raise RuntimeError("Cartan A(X1)^3 trace identity failed")
    if sp.expand(disc2_c - (sp.Rational(1, 2) * u_c ** 3 - 3 * t3_c ** 2)) != 0:
        raise RuntimeError("Cartan SU(3) discriminant identity failed")

    # 2. First-principles Weyl-Cartan polar integration on su(3) under exp(-u):
    #    u = r^2, t_3 = (r^3 / sqrt(6)) sin(3 th), Delta_3 = -(r^3 / sqrt(2)) cos(3 th),
    #    Weyl measure proportional to r^7 cos^2(3 th) exp(-r^2) dr dth!
    r_s, th_s = sp.symbols("r theta", positive=True)
    z_rad = sp.integrate((r_s ** 7) * sp.exp(-(r_s ** 2)), (r_s, 0, sp.oo))
    z_ang = sp.integrate(sp.cos(3 * th_s) ** 2, (th_s, 0, 2 * sp.pi))
    Eu1 = sp.simplify(sp.integrate((r_s ** 9) * sp.exp(-(r_s ** 2)), (r_s, 0, sp.oo)) / z_rad)
    Eu2 = sp.simplify(sp.integrate((r_s ** 11) * sp.exp(-(r_s ** 2)), (r_s, 0, sp.oo)) / z_rad)
    Eu3 = sp.simplify(sp.integrate((r_s ** 13) * sp.exp(-(r_s ** 2)), (r_s, 0, sp.oo)) / z_rad)
    Et30_2 = sp.simplify(
        sp.Rational(1, 6)
        * Eu3
        * sp.integrate((sp.sin(3 * th_s) ** 2) * (sp.cos(3 * th_s) ** 2), (th_s, 0, 2 * sp.pi))
        / z_ang
    )
    E_Delta3_2 = sp.simplify(
        sp.Rational(1, 2)
        * Eu3
        * sp.integrate(sp.cos(3 * th_s) ** 4, (th_s, 0, 2 * sp.pi))
        / z_ang
    )

    # 3. Exact conditional Gaussian expectation over X_2 ~ N(0, (1/2) I_8) given X_1:
    #    V = (1/2) z^T A(X_1) z (z ~ N(0, I_8)) =>
    #      E[V|X1] = (1/2) trA,  E[V^2|X1] = (1/4)(trA^2 + 2 trA2),
    #      E[V^3|X1] = (1/8)(trA^3 + 6 trA trA2 + 8 trA3).
    #    Delta_2 = u v - w^2 = (1/2) u (z_perp^2) (7 transverse modes in R^8) =>
    #      E[Delta_2|X1] = (7/2) u,  E[Delta_2^2|X1] = (63/4) u^2, etc.
    E_D2 = sp.Rational(7, 2) * Eu1
    E_V = sp.Rational(3, 2) * Eu1
    E_D2_2 = sp.Rational(63, 4) * Eu2
    E_D2_V = sp.Rational(27, 4) * Eu2
    E_V_2 = sp.Rational(1, 4) * (9 + sp.Rational(9, 2)) * Eu2  # 135/2
    E_D2_2_V = sp.Rational(297, 8) * Eu3
    E_D2_V_2 = sp.Rational(297, 16) * Eu3
    E_V_3 = sp.Rational(1, 8) * ((27 + sp.Rational(81, 2) + sp.Rational(33, 2)) * Eu3 - 18 * Et30_2)  # 4995/4

    # 4. Exact Gaussian IBP identities (Delta V = 6 s, homogeneous deg 4 in 16D):
    #      E[K_6] = E[Gamma(V, V)] = 8 E[V^2] - 6 E[s V] = 8 E[V^2] - 60 E[V] = 180
    #      E[V K_6] = (1/2) E[Gamma(V^2, V)] = 4 E[V^3] - 3 E[s V^2] = 4 E[V^3] - 36 E[V^2] = 2565!
    E_K6 = sp.simplify(8 * E_V_2 - 60 * E_V)
    E_V_K6 = sp.simplify(4 * E_V_3 - 36 * E_V_2)

    moms = {
        (0, 0): sp.Integer(1),
        (1, 0): E_D2,
        (0, 1): E_V,
        (2, 0): E_D2_2,
        (1, 1): E_D2_V,
        (0, 2): E_V_2,
        (2, 1): E_D2_2_V,
        (1, 2): E_D2_V_2,
        (0, 3): E_V_3,
    }
    derived = {
        "E_Delta3_2": E_Delta3_2,
        "E_t3_2": Et30_2,
        "E_V": E_V,
        "E_V2": E_V_2,
        "E_V3": E_V_3,
        "E_K6": E_K6,
        "E_V_K6": E_V_K6,
    }
    return moms, derived


def solve_su3_mccormick_interval_slack(g_ym: float, E_a: float, E_b: float, use_bw: int = 1) -> tuple[str, float, float]:
    S = 8.0 / ((1.0 + 4.0 * g_ym) ** (1.0 / 3.0))
    xs = cp.Variable(nonneg=True)
    xs2 = cp.Variable(nonneg=True)
    xD2 = cp.Variable(nonneg=True)
    xV = cp.Variable(nonneg=True)
    xs3 = cp.Variable(nonneg=True)
    xsD2 = cp.Variable(nonneg=True)
    xsV = cp.Variable(nonneg=True)
    xK6 = cp.Variable(nonneg=True)
    xs4 = cp.Variable(nonneg=True)
    xs2D2 = cp.Variable(nonneg=True)
    xs2V = cp.Variable(nonneg=True)
    xD22 = cp.Variable(nonneg=True)
    xD2V = cp.Variable(nonneg=True)
    xV2 = cp.Variable(nonneg=True)

    z1 = cp.Variable(nonneg=True)
    xz_s = cp.Variable(nonneg=True)
    xz_s2 = cp.Variable(nonneg=True)
    xz_D2 = cp.Variable(nonneg=True)
    xz_V = cp.Variable(nonneg=True)

    ms = S * xs
    ms2 = (S ** 2) * xs2
    mD2 = (S ** 2) * xD2
    mV = (S ** 2) * xV
    ms3 = (S ** 3) * xs3
    msD2 = (S ** 3) * xsD2
    msV = (S ** 3) * xsV
    mK6 = (S ** 3) * xK6
    ms4 = (S ** 4) * xs4
    ms2D2 = (S ** 4) * xs2D2
    ms2V = (S ** 4) * xs2V
    mD22 = (S ** 4) * xD22
    mD2V = (S ** 4) * xD2V
    mV2 = (S ** 4) * xV2

    z_s = S * xz_s
    z_s2 = (S ** 2) * xz_s2
    z_D2 = (S ** 2) * xz_D2
    z_V = (S ** 2) * xz_V

    t = cp.Variable(nonneg=True)
    cons: list[Any] = [z1 >= E_a, z1 <= E_b]
    for xv, xzv in [(xs, xz_s), (xs2, xz_s2), (xD2, xz_D2), (xV, xz_V)]:
        cons.append(xzv >= E_a * xv)
        cons.append(xzv <= E_b * xv)

    cons.append(ms + 3.0 * g_ym * mV == z1)
    cons.extend(
        [
            xV <= xD2,
            4.0 * xD2 <= xs2,
            xsV <= xsD2,
            4.0 * xsD2 <= xs3,
            xs2V <= xs2D2,
            4.0 * xs2D2 <= xs4,
            xV2 <= xD2V,
            xD2V <= xD22,
            4.0 * xD22 <= xs2D2,
            4.0 * xD2V <= xs2V,
        ]
    )
    if use_bw == 1:
        cons.append(xK6 <= 4.0 * xsV)

    G0 = cp.bmat(
        [
            [1.0, xs, xs2, xD2, xV],
            [xs, xs2, xs3, xsD2, xsV],
            [xs2, xs3, xs4, xs2D2, xs2V],
            [xD2, xsD2, xs2D2, xD22, xD2V],
            [xV, xsV, xs2V, xD2V, xV2],
        ]
    )
    cons.append(G0 + t * np.eye(5) >> 0)
    for mP, msP, ms2P in [
        (xs, xs2, xs3),
        (xD2, xsD2, xs2D2),
        (xV, xsV, xs2V),
        (xD2 - xV, xsD2 - xsV, xs2D2 - xs2V),
        (0.25 * xs2 - xD2, 0.25 * xs3 - xsD2, 0.25 * xs4 - xs2D2),
    ]:
        cons.append(cp.bmat([[mP, msP], [msP, ms2P]]) + t * np.eye(2) >> 0)

    A11 = 2.0 * z1 - ms - 2.0 * g_ym * mV
    A1s = 2.0 * z_s - ms2 - 2.0 * g_ym * msV + 16.0
    Ass = 2.0 * z_s2 - ms3 - 2.0 * g_ym * ms2V + 36.0 * ms
    B1_s, B1_D2, B1_V, B1_s2 = -16.0, -7.0 * ms, -3.0 * ms, -36.0 * ms
    Bs_s = -18.0 * ms
    Bs_D2 = -7.0 * ms2 - 4.0 * mD2
    Bs_V = -3.0 * ms2 - 4.0 * mV
    Bs_s2 = -40.0 * ms2
    D_ss, D_sD2, D_sV, D_ss2 = 4.0 * ms, 8.0 * mD2, 8.0 * mV, 8.0 * ms2
    D_D2D2, D_D2V, D_D2s2 = 4.0 * msD2, 4.0 * msV, 16.0 * msD2
    D_VV, D_Vs2, D_s2s2 = mK6, 16.0 * msV, 16.0 * ms3

    M_raw = cp.bmat(
        [
            [A11, A1s, B1_s, B1_D2, B1_V, B1_s2],
            [A1s, Ass, Bs_s, Bs_D2, Bs_V, Bs_s2],
            [B1_s, Bs_s, D_ss, D_sD2, D_sV, D_ss2],
            [B1_D2, Bs_D2, D_sD2, D_D2D2, D_D2V, D_D2s2],
            [B1_V, Bs_V, D_sV, D_D2V, D_VV, D_Vs2],
            [B1_s2, Bs_s2, D_ss2, D_D2s2, D_Vs2, D_s2s2],
        ]
    )
    D_sc = np.diag([1.0 / math.sqrt(S), 1.0 / (S ** 1.5), 1.0 / math.sqrt(S), 1.0 / (S ** 1.5), 1.0 / (S ** 1.5), 1.0 / (S ** 1.5)])
    cons.append(D_sc @ M_raw @ D_sc + t * np.eye(6) >> 0)

    C_s_Ds = 2.0 * z_s - 2.0 * ms2 - 6.0 * g_ym * msV
    C_D2_Ds = 2.0 * z_D2 - 2.0 * msD2 - 6.0 * g_ym * mD2V
    C_V_Ds = 2.0 * z_V - 2.0 * msV - 6.0 * g_ym * mV2
    C_Ds_Ds = 2.0 * ms + 12.0 * g_ym * mV
    C1_raw = cp.bmat(
        [
            [0.5 * D_ss, 0.5 * D_sD2, 0.5 * D_sV, C_s_Ds],
            [0.5 * D_sD2, 0.5 * D_D2D2, 0.5 * D_D2V, C_D2_Ds],
            [0.5 * D_sV, 0.5 * D_D2V, 0.5 * D_VV, C_V_Ds],
            [C_s_Ds, C_D2_Ds, C_V_Ds, C_Ds_Ds],
        ]
    )
    Dc = np.diag([1.0 / math.sqrt(S), 1.0 / (S ** 1.5), 1.0 / (S ** 1.5), 1.0 / math.sqrt(S)])
    cons.append(Dc @ C1_raw @ Dc + t * np.eye(4) >> 0)

    G_Ds_Ds = ms2 + 3.0 * g_ym * msV - z_s
    G1_raw = cp.bmat(
        [
            [1.0, ms, mD2, mV, 0.0],
            [ms, ms2, msD2, msV, -ms],
            [mD2, msD2, mD22, mD2V, -2.0 * mD2],
            [mV, msV, mD2V, mV2, -2.0 * mV],
            [0.0, -ms, -2.0 * mD2, -2.0 * mV, G_Ds_Ds],
        ]
    )
    Dg = np.diag([1.0, 1.0 / S, 1.0 / (S ** 2), 1.0 / (S ** 2), 1.0 / math.sqrt(S)])
    cons.append(Dg @ G1_raw @ Dg + t * np.eye(5) >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=500)
    tv = float(prob.value) if prob.value is not None else -1.0
    dobj = float(prob.solver_stats.extra_stats.get("cost_dual", tv)) if hasattr(prob.solver_stats, "extra_stats") and isinstance(prob.solver_stats.extra_stats, dict) else tv
    return str(prob.status), tv, dobj


def exact_procesi_rr_ub_rational(
    g_ym: float,
    exact_moms: dict[tuple[int, int], sp.Rational],
    E_K6: sp.Rational,
) -> dict[str, Any]:
    """Exact `Fraction` rational Rayleigh-Ritz upper bound on E_0(g_YM) in the 7-basis Procesi space:
      E_0(g_YM) <= (x^T (alpha K + R/alpha + g V/alpha^2) x) / (x^T S x),
    with exact rational matrices (K, R, V, S), rationalized alpha (denom 10^7), rationalized trial
    vector x (denom 10^11), exact `x^T S x > 0` check, and strictly outward-rounded (`ceil`) 8-digit UB!"""
    base_q = {k: Fraction(int(sp.numer(v)), int(sp.denom(v))) for k, v in exact_moms.items()}
    k6_q = Fraction(int(sp.numer(E_K6)), int(sp.denom(E_K6)))

    def mom_q(a: int, b: int, c: int) -> Fraction:
        val = base_q[(b, c)]
        k0 = 2 * (b + c)
        for j in range(a):
            val *= Fraction(8 + k0 + j)
        return val

    def mom_k6_q(a: int) -> Fraction:
        val = k6_q
        for j in range(a):
            val *= Fraction(11 + j)
        return val

    basis = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 1, 0), (1, 0, 1)]
    n = len(basis)
    S_q = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    K_q = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    R_q = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    V_q = [[Fraction(0) for _ in range(n)] for _ in range(n)]

    for i, (a1, b1, c1) in enumerate(basis):
        d1 = 2 * a1 + 4 * b1 + 4 * c1
        for j, (a2, b2, c2) in enumerate(basis):
            d2 = 2 * a2 + 4 * b2 + 4 * c2
            a, b, c = a1 + a2, b1 + b2, c1 + c2
            s_ij = mom_q(a, b, c)
            S_q[i][j] = s_ij
            gam = Fraction(0)
            if a1 > 0 and a2 > 0:
                gam += 4 * a1 * a2 * mom_q(a - 1, b, c)
            if a1 > 0 and b2 > 0:
                gam += 8 * a1 * b2 * mom_q(a - 1, b, c)
            if b1 > 0 and a2 > 0:
                gam += 8 * b1 * a2 * mom_q(a - 1, b, c)
            if a1 > 0 and c2 > 0:
                gam += 8 * a1 * c2 * mom_q(a - 1, b, c)
            if c1 > 0 and a2 > 0:
                gam += 8 * c1 * a2 * mom_q(a - 1, b, c)
            if b1 > 0 and b2 > 0:
                gam += 4 * b1 * b2 * mom_q(a + 1, b - 1, c)
            if b1 > 0 and c2 > 0:
                gam += 4 * b1 * c2 * mom_q(a + 1, b - 1, c)
            if c1 > 0 and b2 > 0:
                gam += 4 * c1 * b2 * mom_q(a + 1, b - 1, c)
            if c1 > 0 and c2 > 0:
                gam += mom_k6_q(a)
            s_plus1 = mom_q(a + 1, b, c)
            K_q[i][j] = Fraction(1, 2) * (gam - Fraction(d1 + d2) * s_ij + s_plus1)
            R_q[i][j] = Fraction(1, 2) * s_plus1
            V_q[i][j] = mom_q(a, b, c + 1)

    S_f = np.array([[float(S_q[i][j]) for j in range(n)] for i in range(n)], dtype=np.float64)
    K_f = np.array([[float(K_q[i][j]) for j in range(n)] for i in range(n)], dtype=np.float64)
    R_f = np.array([[float(R_q[i][j]) for j in range(n)] for i in range(n)], dtype=np.float64)
    V_f = np.array([[float(V_q[i][j]) for j in range(n)] for i in range(n)], dtype=np.float64)
    L_s = np.linalg.cholesky(0.5 * (S_f + S_f.T))
    Li_s = np.linalg.inv(L_s)

    def eval_rr_float(alpha: float) -> tuple[float, np.ndarray]:
        H_f = alpha * K_f + (1.0 / alpha) * R_f + (g_ym / (alpha * alpha)) * V_f
        He = Li_s @ (0.5 * (H_f + H_f.T)) @ Li_s.T
        evals, evecs = np.linalg.eigh(He)
        x_vec = Li_s.T @ evecs[:, 0]
        x_vec /= float(np.linalg.norm(x_vec))
        return float(evals[0]), x_vec

    res = sopt.minimize_scalar(lambda a: eval_rr_float(a)[0], bounds=(0.8, 3.5), method="bounded", options={"xatol": 1e-11})
    alpha_opt = float(res.x)
    _, x_opt = eval_rr_float(alpha_opt)

    # Exact Fraction rationalization: alpha denom 10^7, trial vector x denom 10^11
    g_q = Fraction(str(g_ym))
    alpha_q = Fraction(int(round(alpha_opt * (10 ** 7))), 10 ** 7)
    x_q = [Fraction(int(round(float(val) * (10 ** 11))), 10 ** 11) for val in x_opt]

    def quad_form_q(M: list[list[Fraction]], v: list[Fraction]) -> Fraction:
        acc = Fraction(0)
        for i in range(n):
            vi = v[i]
            if vi == 0:
                continue
            for j in range(n):
                acc += vi * M[i][j] * v[j]
        return acc

    den_q = quad_form_q(S_q, x_q)
    num_K = quad_form_q(K_q, x_q)
    num_R = quad_form_q(R_q, x_q)
    num_V = quad_form_q(V_q, x_q)
    num_q = alpha_q * num_K + (num_R / alpha_q) + (g_q * num_V) / (alpha_q * alpha_q)
    rq_q = num_q / den_q

    # Strictly outward-rounded (ceiling!) 8-digit upper bound in exact integer arithmetic
    scale_8 = 10 ** 8
    ceil_8_int = (rq_q.numerator * scale_8 + rq_q.denominator - 1) // rq_q.denominator
    ceil_8_whole, ceil_8_frac = divmod(ceil_8_int, scale_8)
    ub_ceil_8dec_str = f"{ceil_8_whole}.{ceil_8_frac:08d}"
    ub_ceil_8dec_float = ceil_8_int / float(scale_8)
    # Verify exact outward rounding: Fraction(ceil_8_int, scale_8) >= rq_q!
    outward_ok = int(den_q > 0 and Fraction(ceil_8_int, scale_8) >= rq_q)

    return {
        "E_ub_exact_float": float(rq_q),
        "E_ub_outward_ceil_8dec": ub_ceil_8dec_str,
        "E_ub_outward_ceil_8dec_float": ub_ceil_8dec_float,
        "alpha_rational": f"{alpha_q.numerator}/{alpha_q.denominator}",
        "den_xTSx_positive": int(den_q > 0),
        "den_xTSx_float": float(den_q),
        "exact_fraction_outward_ok": outward_ok,
    }


def verify_part_4c_su3_mccormick_and_rr() -> dict[str, Any]:
    exact_moms, derived_moms = verify_su3_exact_rational_moments()
    E_K6 = derived_moms["E_K6"]
    rows = []
    for g_ym in [0.0, 0.1, 0.5, 1.0, 2.0]:
        rr_cert = exact_procesi_rr_ub_rational(g_ym, exact_moms, E_K6)
        E_ub = rr_cert["E_ub_outward_ceil_8dec_float"]
        E_floor = 0.0 if g_ym == 0.0 else 8.0
        lo = 7.90 if g_ym == 0.0 else 8.0
        hi = E_ub
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            st, tv, _ = solve_su3_mccormick_interval_slack(g_ym, E_floor, mid, use_bw=1)
            if st == cp.OPTIMAL and tv > 2.5e-5:
                lo = mid
            else:
                hi = mid
        st_f, tv_f, _ = solve_su3_mccormick_interval_slack(g_ym, E_floor, lo, use_bw=1)
        rel_width_pct = 100.0 * (E_ub - lo) / (0.5 * (E_ub + lo))
        rows.append(
            {
                "g_ym": g_ym,
                "E_lb_McCormick": lo,
                "E_ub_ProcesiRR": E_ub,
                "E_ub_ProcesiRR_outward_8dec": rr_cert["E_ub_outward_ceil_8dec"],
                "E_ub_ProcesiRR_exact_float": rr_cert["E_ub_exact_float"],
                "rr_alpha_rational": rr_cert["alpha_rational"],
                "rr_den_xTSx_positive": rr_cert["den_xTSx_positive"],
                "rr_exact_fraction_outward_ok": rr_cert["exact_fraction_outward_ok"],
                "rel_width_pct": rel_width_pct,
                "final_cert_status": st_f,
                "final_cert_slack": tv_f,
            }
        )

    # Negative control: removing Bottcher-Wenzel (use_bw=0) at g_ym = 1.0 collapses bound to ~8.0000!
    st_nbw_hi, tv_nbw_hi, _ = solve_su3_mccormick_interval_slack(1.0, 0.0, 8.05, use_bw=0)
    st_nbw_lo, tv_nbw_lo, _ = solve_su3_mccormick_interval_slack(1.0, 0.0, 7.999, use_bw=0)
    assert st_nbw_hi == "optimal" and st_nbw_lo == "optimal"

    return {
        "platform_tier": "Tier III Bosonic Proxy Control (D=2, N=3 massive bosonic SU(3) YM QM)",
        "exact_E_D2": int(exact_moms[(1, 0)]),
        "exact_E_V": int(exact_moms[(0, 1)]),
        "exact_E_Delta3_2": int(derived_moms["E_Delta3_2"]),
        "exact_E_V2": str(derived_moms["E_V2"]),
        "exact_E_K6": int(E_K6),
        "exact_E_V_K6": int(derived_moms["E_V_K6"]),
        "exact_E_V3": str(exact_moms[(0, 3)]),
        "bracket_rows": rows,
        "neg_control_noBW_g1_status_at_8p05": st_nbw_hi,
        "neg_control_noBW_g1_status_at_7p999": st_nbw_lo,
        "neg_control_noBW_g1_slack_at_8p05": tv_nbw_hi,
        "neg_control_noBW_g1_slack_at_7p999": tv_nbw_lo,
    }


# =============================================================================
# Part 4D: Broadened Takenaka-Malmquist 60-Digit Conditioning & Logarithmic Ceiling
# =============================================================================

def verify_part_4d_tm_conditioning_and_horizon() -> dict[str, Any]:
    mp.mp.dps = 80

    def tm_basis_transform(mus: list[mp.mpf]) -> mp.matrix:
        """Exact upper-triangular TM transformation matrix C such that phi_k(x) = sum_{j<=k} C_{k,j} / (x + i mu_j)."""
        K = len(mus)
        # Partial-fraction residue at x = -i mu_r (r <= k) for
        #   phi_k(x) = sqrt(mu_k / pi) * (1 / (x + i mu_k)) * prod_{j=0}^{k-1} (x - i mu_j) / (x + i mu_j):
        #   Res_{x = -i mu_r} phi_k(x) = sqrt(mu_k / pi) * prod_{j=0}^{k-1} (-(mu_r + mu_j)) / prod_{j!=r} (mu_j - mu_r) (real).
        C = mp.zeros(K, K)
        for k in range(K):
            pref = mp.sqrt(mus[k] / mp.pi)
            for r in range(k + 1):
                num = mp.mpf(1)
                for j in range(k):
                    num *= -(mus[r] + mus[j])
                den = mp.mpf(1)
                for j in range(k + 1):
                    if j != r:
                        den *= mus[j] - mus[r]
                C[k, r] = pref * (num / den)
        return C

    # 1. Exact 60-digit Christoffel-Darboux identity:
    #    (-2 pi i)(z - conj(w)) sum_{k=0}^{K-1} phi_k(z) conj(phi_k(w)) == 1 - B_K(z) conj(B_K(w))
    K_cd = 12
    mus_cd = [mp.mpf("0.25") * (mp.mpf("1.35") ** k) for k in range(K_cd)]
    z_pt = mp.mpc("0.7", "1.3")
    w_pt = mp.mpc("-0.4", "0.9")

    def eval_phi(k_idx: int, z: mp.mpc, mus: list[mp.mpf]) -> mp.mpc:
        val = mp.sqrt(mus[k_idx] / mp.pi) / (z + 1j * mus[k_idx])
        for j in range(k_idx):
            val *= (z - 1j * mus[j]) / (z + 1j * mus[j])
        return val

    def eval_B(z: mp.mpc, mus: list[mp.mpf]) -> mp.mpc:
        val = mp.mpc(1)
        for m_j in mus:
            val *= (z - 1j * m_j) / (z + 1j * m_j)
        return val

    cd_lhs = (-2 * mp.pi * 1j) * (z_pt - mp.conj(w_pt)) * mp.fsum(
        eval_phi(k, z_pt, mus_cd) * mp.conj(eval_phi(k, w_pt, mus_cd)) for k in range(K_cd)
    )
    cd_rhs = 1 - eval_B(z_pt, mus_cd) * mp.conj(eval_B(w_pt, mus_cd))
    cd_err = float(abs(cd_lhs - cd_rhs))

    # 2. Conditioning improvement on broadened Lorentzian continuum w_Delta(x) = (Delta/pi)/(x^2 + Delta^2), Delta = 0.25.
    #    By contour integration in the lower half-plane (poles at x = -i Delta, -i mu_j):
    #      P_{jk} = int_{-inf}^{inf} w_Delta(x) / ((x + i mu_j)(x - i mu_k)) dx
    #             = (mu_j + mu_k + 2 Delta) / ((mu_j + mu_k) * (mu_j + Delta) * (mu_k + Delta)),
    #    and for uniform weight w(x) = 1: P^{(unif)}_{jk} = 2 pi / (mu_j + mu_k), where C P C^T = I_K.
    K_cond = 16
    mus_16 = [mp.mpf("0.2") + mp.mpf("0.35") * k for k in range(K_cond)]
    C16 = tm_basis_transform(mus_16)

    # (a) Uniform weight control: G_TM_unif == I_16 exactly!
    P_unif = mp.matrix(K_cond, K_cond)
    for j in range(K_cond):
        for k in range(K_cond):
            P_unif[j, k] = 2 * mp.pi / (mus_16[j] + mus_16[k])
    G_tm_unif = C16 * P_unif * C16.T
    unif_id_err = float(max(abs(G_tm_unif[i, j] - (1 if i == j else 0)) for i in range(K_cond) for j in range(K_cond)))

    # (b) Broadened Lorentzian Delta = 0.25 at K = 16 and K = 20: compare cond(P_raw) vs cond(G_TM) in 60-digit mpmath!
    Delta = mp.mpf("0.25")
    cond_rows = []
    for K_c in [12, 16, 20]:
        mus_c = [mp.mpf("0.2") + mp.mpf("0.35") * k for k in range(K_c)]
        Cc = tm_basis_transform(mus_c)
        Pc = mp.matrix(K_c, K_c)
        for j in range(K_c):
            for k in range(K_c):
                Pc[j, k] = (mus_c[j] + mus_c[k] + 2 * Delta) / ((mus_c[j] + mus_c[k]) * (mus_c[j] + Delta) * (mus_c[k] + Delta))
        Gc = Cc * Pc * Cc.T
        ev_p = mp.eigsy(Pc, eigvals_only=True)
        ev_g = mp.eigsy(Gc, eigvals_only=True)
        kp = float(max(ev_p) / min(ev_p))
        kg = float(max(ev_g) / min(ev_g))
        # Also test float64 raw Pick PSD breakdown!
        P_f64 = np.array([[float(Pc[i, j]) for j in range(K_c)] for i in range(K_c)], dtype=np.float64)
        min_ev_f64_raw = float(np.linalg.eigvalsh(P_f64)[0])
        G_f64 = np.array([[float(Gc[i, j]) for j in range(K_c)] for i in range(K_c)], dtype=np.float64)
        min_ev_f64_tm = float(np.linalg.eigvalsh(G_f64)[0])
        cond_rows.append(
            {
                "K": K_c,
                "cond_raw_mp60": kp,
                "cond_TM_mp60": kg,
                "improvement_factor": kp / kg,
                "raw_f64_min_eig": min_ev_f64_raw,
                "tm_f64_min_eig": min_ev_f64_tm,
            }
        )

    # 3. Exact Poisson-Lorentzian Dirac-Comb Ceiling Theorem (55+ digits):
    #    For w_Delta(x) = (Delta/pi)/(x^2 + Delta^2), the aliasing Dirac comb on (2 pi / t) Z has exact resolvent
    #    relative discrepancy:
    #      delta_rel(mu; t) = (2 Delta / (mu - Delta)) * (e^{-Delta t} - e^{-mu t}) / ((1 + e^{-Delta t})(1 - e^{-mu t}))
    #    Verify directly against explicit Poisson summation of the Dirac comb at t = 10, Delta = 0.5, mu = 1.2!
    t_test = mp.mpf("10.0")
    D_test = mp.mpf("0.5")
    mu_test = mp.mpf("1.2")
    # True resolvent r_true(mu) = int w_Delta(x) / (x^2 + mu^2) dx = 1 / (mu * (mu + Delta))
    r_true = 1 / (mu_test * (mu_test + D_test))
    # Unshifted aliasing Dirac comb on w_n = 2 pi n / t with Poisson normalization coth(Delta t / 2):
    # verify both direct partial sum (|n| <= 1500) and exact closed-form coth Poisson sum in 80-digit arithmetic.
    sum_c = mp.fsum(
        (2 * D_test / t_test) / (((2 * mp.pi * n / t_test) ** 2 + D_test ** 2) * ((2 * mp.pi * n / t_test) ** 2 + mu_test ** 2))
        for n in range(-1500, 1501)
    )
    # Analytic tail correction for |n| > 1500 (~ O(N^{-3})) -> exact Poisson sum via coth!
    r_comb_exact = (1 / (mu_test ** 2 - D_test ** 2)) * (1 - (D_test / mu_test) * (mp.coth(mu_test * t_test / 2) / mp.coth(D_test * t_test / 2)))
    delta_rel_exact = (r_comb_exact - r_true) / r_true
    delta_rel_formula = (2 * D_test / (mu_test - D_test)) * (mp.exp(-D_test * t_test) - mp.exp(-mu_test * t_test)) / (
        (1 + mp.exp(-D_test * t_test)) * (1 - mp.exp(-mu_test * t_test))
    )
    comb_formula_err = float(abs(delta_rel_exact - delta_rel_formula))
    # Direct finite sum check against exact r_comb_exact * coth(D t / 2)
    r_comb_direct = sum_c / mp.coth(D_test * t_test / 2)
    comb_direct_err = float(abs(r_comb_direct - r_comb_exact) / r_comb_exact)

    # Logarithmic scaling of t_max^{info}(eps) across eps in {1e-2, 1e-4, 1e-6, 1e-8} at Delta = 0.5, mu_min = 0.5:
    # At mu = Delta: delta_rel(Delta; t) = (Delta * t) / sinh(Delta * t) -> solve = eps!
    t_ceilings = []
    for eps in [1e-2, 1e-4, 1e-6, 1e-8]:
        tc = float(sopt.brentq(lambda tv: (0.5 * tv) / math.sinh(0.5 * tv) - eps, 1.0, 100.0, xtol=1e-13))
        t_ceilings.append({"eps": eps, "t_max_info": tc})
    # Check logarithmic slope: (t(1e-8) - t(1e-6)) / ln(100) ~ 1 / Delta = 2.0!
    log_slope = (t_ceilings[3]["t_max_info"] - t_ceilings[2]["t_max_info"]) / math.log(100.0)

    return {
        "christoffel_darboux_mp60_err": cd_err,
        "tm_uniform_identity_mp60_err": unif_id_err,
        "conditioning_rows": cond_rows,
        "K20_improvement_factor": cond_rows[-1]["improvement_factor"],
        "K20_raw_f64_breaks_psd": int(cond_rows[-1]["raw_f64_min_eig"] < 0.0),
        "K20_tm_f64_stays_psd": int(cond_rows[-1]["tm_f64_min_eig"] > 0.0),
        "dirac_comb_formula_mp60_err": comb_formula_err,
        "dirac_comb_direct_sum_err": comb_direct_err,
        "t_max_info_ceilings": t_ceilings,
        "t_max_info_log_slope": log_slope,
    }


def run_all() -> dict[str, Any]:
    p4a = verify_part_4a_palais_weyl_dichotomy()
    p4b = verify_part_4b_haar_gww_bmn_and_tc()
    p4c = verify_part_4c_su3_mccormick_and_rr()
    p4d = verify_part_4d_tm_conditioning_and_horizon()

    checks = {
        "palais_slice_weyl_limit_point_all_DN_ne_22": bool(
            p4a["formula_exact_all"] == 1
            and p4a["codim_relation_exact_all"] == 1
            and p4a["lb_2Dm1Nm1_exact_all"] == 1
            and p4a["dichotomy_exact_all"] == 1
            and p4a["su3_d2_singular_dperps"] == [4, 6, 10, 16]
            and p4a["d2_n2_neg_control_min_dperp"] == 2
            and p4a["d2_n2_illustration"]["parallel_pair"]["normal_slice_d_perp"] == 2
            and p4a["d2_n2_illustration"]["parallel_pair"]["quotient_stratum_codim"] == 1
            and p4a["d2_n2_illustration"]["origin"]["normal_slice_d_perp"] == 6
            and p4a["d2_n2_illustration"]["origin"]["quotient_stratum_codim"] == 3
            and p4a["weyl_c_at_2_3_4"] == ["-1/4", "0", "3/4"]
        ),
        "haar_toeplitz_gww_fejer_riesz_and_bmn_winding": bool(
            all(r["contains_exact"] == 1 for r in p4b["gww_g1_conv_rows"])
            and p4b["clarabel_all_optimal_4b"] == 1
            and p4b["gww_g1_M24_gap"] < 1e-4
            and p4b["gww_g04_gap_M4"] < 1e-8
            and p4b["bmn_even_factorization_exact"] == 1
            and p4b["bmn_odd_factorization_exact"] == 1
            and p4b["bmn_single_unstable_mode_at_1p5TH"] == 1
            and all(r["T_c_cert_FR_ub"] < 3.6 and r["F_FR_at_Tcert_plus_0p1"] < r["E0_D2_BIPZ_conf"] for r in p4b["d2_quartic_Tc_cert_rows"])
        ),
        "d2_quartic_exact_rational_Tc_upper_bounds_all_4_couplings": bool(
            len(p4b["d2_quartic_Tc_exact_rational_rows"]) == 4
            and all(
                r["sqrt_ub_verified"] == 1
                and r["term12_pos_verified"] == 1
                and r["strict_F_hi_lt_E_lo"] == 1
                and r["margin_E_lo_minus_F_hi"] > 1e-4
                and r["E_lo_rational"] < r["E0_D2_BIPZ_float_ref"]
                for r in p4b["d2_quartic_Tc_exact_rational_rows"]
            )
        ),
        "su3_mccormick_interval_sdp_and_rational_procesi_rr_proxy": bool(
            p4c["exact_E_D2"] == 14
            and p4c["exact_E_V"] == 6
            and p4c["exact_E_Delta3_2"] == 45
            and p4c["exact_E_V2"] == "135/2"
            and p4c["exact_E_K6"] == 180
            and p4c["exact_E_V_K6"] == 2565
            and p4c["exact_E_V3"] == "4995/4"
            and all(
                r["final_cert_status"] == "optimal"
                and r["final_cert_slack"] > 2e-5
                and r["rr_den_xTSx_positive"] == 1
                and r["rr_exact_fraction_outward_ok"] == 1
                and r["E_lb_McCormick"] <= r["E_ub_ProcesiRR"]
                for r in p4c["bracket_rows"]
            )
            and p4c["bracket_rows"][0]["rel_width_pct"] < 0.01
            and p4c["bracket_rows"][-1]["rel_width_pct"] < 2.5
            and p4c["neg_control_noBW_g1_status_at_8p05"] == "optimal"
            and p4c["neg_control_noBW_g1_status_at_7p999"] == "optimal"
            and p4c["neg_control_noBW_g1_slack_at_8p05"] < 1e-6
            and p4c["neg_control_noBW_g1_slack_at_7p999"] > 1e-4
        ),
        "takenaka_malmquist_mp60_conditioning_and_log_horizon": bool(
            p4d["christoffel_darboux_mp60_err"] < 1e-55
            and p4d["tm_uniform_identity_mp60_err"] < 1e-50
            and p4d["K20_improvement_factor"] > 1e13
            and p4d["K20_raw_f64_breaks_psd"] == 1
            and p4d["K20_tm_f64_stays_psd"] == 1
            and p4d["dirac_comb_formula_mp60_err"] < 1e-55
            and p4d["dirac_comb_direct_sum_err"] < 1e-9
            and 1.9 < p4d["t_max_info_log_slope"] < 2.3
        ),
    }

    return {
        "script": "p11_reverify_thm4_palais_haar_su3_tm",
        "theorem": "Theorem 4 (Palais Weyl Limit-Point, Haar-Toeplitz/GWW-FY & Fejer-Riesz T_c, SU(3) McCormick SDP Proxy Control, TM Conditioning & t_max^{info})",
        "summary": {
            "su3_d2_singular_dperps": p4a["su3_d2_singular_dperps"],
            "d2_n2_min_dperp": p4a["d2_n2_neg_control_min_dperp"],
            "gww_M24_gap": p4b["gww_g1_M24_gap"],
            "d2_quartic_Tc_cert": [r["T_c_cert_FR_ub"] for r in p4b["d2_quartic_Tc_cert_rows"]],
            "d2_quartic_Tc_exact_rational_ub": [r["T_c_ub_exact_rational"] for r in p4b["d2_quartic_Tc_exact_rational_rows"]],
            "d2_quartic_Tc_exact_rational_margins": [r["margin_E_lo_minus_F_hi"] for r in p4b["d2_quartic_Tc_exact_rational_rows"]],
            "su3_bracket_widths_pct": [round(r["rel_width_pct"], 4) for r in p4c["bracket_rows"]],
            "su3_procesi_rr_outward_8dec": [r["E_ub_ProcesiRR_outward_8dec"] for r in p4c["bracket_rows"]],
            "su3_g2_bracket": [p4c["bracket_rows"][-1]["E_lb_McCormick"], p4c["bracket_rows"][-1]["E_ub_ProcesiRR"]],
            "tm_cd_mp60_err": p4d["christoffel_darboux_mp60_err"],
            "tm_K20_improvement": p4d["K20_improvement_factor"],
            "t_max_info_log_slope": p4d["t_max_info_log_slope"],
        },
        "part_4a_palais": p4a,
        "part_4b_haar_gww": p4b,
        "part_4c_su3_proxy": p4c,
        "part_4d_tm_horizon": p4d,
        "checks": checks,
    }


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="")
    args = parser.parse_args(argv[1:])
    res = run_all()
    payload = json.dumps(res, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload.encode("utf-8"))
    print(json.dumps({"summary": res["summary"], "checks": res["checks"]}, indent=2, sort_keys=True))
    return 0 if all(res["checks"].values()) else 1


if __name__ == "__main__":
    import sys

    raise SystemExit(main(sys.argv))
