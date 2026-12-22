#!/usr/bin/env python3
"""
Chapter 6 deterministic verification suite (script 10):
  1. Genuine 2-matrix hyperbolic squeezing X_1(eps) = (1+eps) X_1, X_2(eps) = (1-eps) X_2,
     X_{3..9} = 0 giving V(eps) = (1-eps^2)^2 V(0), V''(0) = -4 V(0) (N = 2..4), contrasted
     with 3-matrix fuzzy S^2 (V'' = 0) and 9-matrix Spin(9) isotropic (V'' = +2/3 V = +12 C > 0)
     counterexamples, plus Type II dissolution radius r_diss cleanly separating the two-term root
     sqrt(N)/r^3 + N/r^5 = 1/2 scaling as (2 N)^{1/5} across N = 128..10^{12} from the
     single-term balance g r^3 = 1 (N^{1/6}) and collective c_N = N - 1 conventions.
  2. Non-autonomous Kubo-Mori Frechet derivative (spectral + 64-pt Gauss-Legendre
     resolvent integral + FD vs naive commutative error) and dynamic MLSI
     square-root Gronwall tracking (both autonomous and non-autonomous sign-changing alpha(t)).
  3. Herbst global No-Go on heavy-tailed 16F radial measure mu ~ (1 + r^2)^{-5} dr
     (Rayleigh gap ~ R^{-2}) and (Tier III N=2, T=0 radial proxy) Rockner-Wang
     weak Poincare algebraic decay O(t^{-9/2}) on exact hyperbolic-stretched
     Fokker-Planck grid r(u) = sinh(u) (R_max ~ 122, measured slope -4.50,
     constant t^{9/2} Var(P_t f) across t = 4..64).
  4. (Tier III surrogate) 56D finite quantum [H, J] = 0 rotating KMS model (exact discrete
     Lehmann KMS identity < 1e-13, bosonic superradiance Gamma_B < 0 for omega < m Omega,
     smooth threshold pole cancellation vs broken-KMS blowup, non-superradiant fermionic
     Gamma_F > 0), discrete 2-level rotating-KMS counterexample (H = diag(0, 2),
     J = diag(0, 1)), continuous vanishing-endpoint S(m Omega_rot) = 0 counterexample
     S(omega) = (omega - a)^2 exp(-omega^2) giving zero threshold flux despite S > 0 on (0, a),
     and Kabat-Taylor 9D/3D multiplicity enhancement (9,252.39x) vs centrifugal barrier
     suppression (165,649x, net 17.90x).
  5. All-n >= 1 rotating fuzzy S^3_n constructed directly on Sym^n(C^4)
     (n = 1, 2, 3; dim = 4, 10, 20): exact SO(5) Casimir n(n+4) I (5, 12, 21) vs
     4-coordinate trace average (4/5) n(n+4) (4.0, 9.6, 16.8), exact transverse boson
     corner spectrum for ALL n = 1, 2, 3 (zero null entries), exact longitudinal 4-shell
     BFG tachyon -4 n (n = 1, 2), exact 16F Clebsch-Gordan V_{n/2} (x) V_{n/2}^* = (+) V_ell
     full spectrum +- 2 g r_34 sqrt((ell + 1/2)^2 - M^2) across every fiber M including
     edge fiber M = n + 1/2 having zero nonzero pairs, exact SU(4) n = 1 full-adjoint
     4-direction 16F nullity = 80, PLUS oblate rotating fuzzy S^2 (j = 3, r_e = 1.0, r_p = 0.4,
     Omega = 0.7, m_J = 3/2) boson Krein superradiant spectrum crossing zero at m_crit = 3.0303
     vs fermion E_Yuk = r_p m crossing at m = 1.
  6. Pure fuzzy S^2_N Connes spectral distance d_N -> pi with Euler-Maclaurin
     deficit sqrt(N)(pi - d_N) -> -2 zeta(1/2) = 2.9207.
  7. Spin(4) Jordan-Schwinger Berezin-Toeplitz C^inf foliation on Sym^n(C^4)
     (n = 1..6): exact symbol sigma_n(X_mu) = x_mu, equator sigma_n(X_5) = 0,
     genuine O(1/n) star-product convergence, GUE non-coherent folding control,
     AND explicit Berezin rank-2 counterexample (||A|| = 1, sigma_1(A) = 0 identically
     on S^3 while sigma_1(A^2)(x_0) = 1).

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
import math

import numpy as np
from scipy import integrate, linalg as sla, optimize, sparse as sp
from scipy.sparse.linalg import eigsh


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _build_fuzzy_s3_n(n_rep: int) -> tuple[list[np.ndarray], np.ndarray, np.ndarray, np.ndarray]:
    """Exact 5D Euclidean Gamma matrices G_1..G_5 (4 coordinates + G_5) and Cartan (J_12, J_34) on Sym^n(C^4)."""
    states: list[tuple[int, int, int, int]] = []
    for k0 in range(n_rep + 1):
        for k1 in range(n_rep - k0 + 1):
            for k2 in range(n_rep - k0 - k1 + 1):
                states.append((k0, k1, k2, n_rep - k0 - k1 - k2))
    idx_map = {st: ii for ii, st in enumerate(states)}
    dim = len(states)
    if dim != math.comb(n_rep + 3, 3):
        raise ValueError("Unexpected Sym^n(C^4) dimension")

    def _lift(m4: np.ndarray) -> np.ndarray:
        out = np.zeros((dim, dim), dtype=np.complex128)
        for col, st in enumerate(states):
            for b_i in range(4):
                if st[b_i] == 0:
                    continue
                for a_i in range(4):
                    val = m4[a_i, b_i]
                    if abs(val) < 1e-15:
                        continue
                    lst = list(st)
                    fac = math.sqrt(float(lst[b_i]))
                    lst[b_i] -= 1
                    lst[a_i] += 1
                    fac *= math.sqrt(float(lst[a_i]))
                    row = idx_map[(lst[0], lst[1], lst[2], lst[3])]
                    out[row, col] += val * fac
        return out

    i2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    g1 = np.kron(sz, sx)
    g2 = np.kron(sz, sy)
    g3 = np.kron(sx, i2)
    g4 = np.kron(sy, i2)
    g5 = np.kron(sz, sz)
    j12_1 = 0.5 * np.kron(i2, sz)
    j34_1 = 0.5 * np.kron(sz, i2)
    return [_lift(g1), _lift(g2), _lift(g3), _lift(g4)], _lift(g5), _lift(j12_1), _lift(j34_1)


def verify_part_1_squeezing_mlsi_herbst_rw() -> tuple[dict[str, int], dict]:
    """Full-N squeezing V''(0)=-4V(0), Type II r_diss conventions, Kubo-Mori MLSI-Gronwall, and Herbst vs Rockner-Wang."""
    checks: dict[str, int] = {}
    rng = np.random.default_rng(20261001)

    # 1a. Genuine 2-matrix hyperbolic squeezing X_1(eps) = (1 + eps) X_1, X_2(eps) = (1 - eps) X_2, X_{3..9} = 0
    #     across SU(2), SU(3), SU(4) vs 3-matrix fuzzy S^2 (V''=0) and 9-matrix Spin(9) isotropic (V'' = +2/3 V)!
    max_sq_fd_err = 0.0
    max_sq_quartic_err = 0.0
    for n_su in (2, 3, 4):
        x1 = rng.standard_normal((n_su, n_su)) + 1.0j * rng.standard_normal((n_su, n_su))
        x1 = 0.5 * (x1 + x1.conj().T)
        x1 -= (np.trace(x1) / float(n_su)) * np.eye(n_su)
        x2 = rng.standard_normal((n_su, n_su)) + 1.0j * rng.standard_normal((n_su, n_su))
        x2 = 0.5 * (x2 + x2.conj().T)
        x2 -= (np.trace(x2) / float(n_su)) * np.eye(n_su)

        def _v_hyp(eps_v: float) -> float:
            x1_e = (1.0 + eps_v) * x1
            x2_e = (1.0 - eps_v) * x2
            cm12 = x1_e @ x2_e - x2_e @ x1_e
            return 0.5 * float(np.real(np.trace(cm12.conj().T @ cm12)))

        v0 = _v_hyp(0.0)
        for eps_chk in (0.15, 0.25, -0.35):
            v_ex = ((1.0 - eps_chk * eps_chk) ** 2) * v0
            max_sq_quartic_err = max(max_sq_quartic_err, abs(_v_hyp(eps_chk) - v_ex) / max(v0, 1e-12))
        de = 1e-4
        vpp = (_v_hyp(de) - 2.0 * v0 + _v_hyp(-de)) / (de * de)
        max_sq_fd_err = max(max_sq_fd_err, abs(vpp - (-4.0 * v0)) / max(v0, 1e-12))

    sx_c = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy_c = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sz_c = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)

    def _v_3mat_hyp(eps_v: float) -> float:
        ms = [(1.0 + eps_v) * sx_c, (1.0 - eps_v) * sy_c, sz_c]
        acc = 0.0
        for ia in range(3):
            for ib in range(ia + 1, 3):
                cm = ms[ia] @ ms[ib] - ms[ib] @ ms[ia]
                acc += 0.5 * float(np.real(np.trace(cm.conj().T @ cm)))
        return acc

    v3_0 = _v_3mat_hyp(0.0)
    v3_pp = (_v_3mat_hyp(1e-4) - 2.0 * v3_0 + _v_3mat_hyp(-1e-4)) / (1e-8)

    sx_9 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    sz_9 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    isy_9 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    eye8_9 = np.eye(8, dtype=np.float64)
    oct_t9 = ((1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5))
    e7_9: list[np.ndarray] = []
    for idx9 in range(1, 8):
        m9 = np.zeros((8, 8), dtype=np.float64)
        m9[0, idx9] = -1.0
        m9[idx9, 0] = 1.0
        for ta, tb, tc in oct_t9:
            if ta == idx9:
                m9[tb, tc] = -1.0
                m9[tc, tb] = 1.0
            elif tb == idx9:
                m9[tc, ta] = -1.0
                m9[ta, tc] = 1.0
            elif tc == idx9:
                m9[ta, tb] = -1.0
                m9[tb, ta] = 1.0
        e7_9.append(m9)
    gam9_iso = [np.kron(isy_9, m) for m in e7_9] + [np.kron(sx_9, eye8_9), np.kron(sz_9, eye8_9)]

    def _v_9mat_iso(eps_v: float) -> float:
        ms9 = [(1.0 + eps_v) * gam9_iso[0], (1.0 - eps_v) * gam9_iso[1]] + gam9_iso[2:]
        acc9 = 0.0
        for ia in range(9):
            for ib in range(ia + 1, 9):
                cm9 = ms9[ia] @ ms9[ib] - ms9[ib] @ ms9[ia]
                acc9 += 0.5 * float(np.sum(cm9 * cm9))
        return acc9

    v9_0 = _v_9mat_iso(0.0)
    v9_pp = (_v_9mat_iso(1e-4) - 2.0 * v9_0 + _v_9mat_iso(-1e-4)) / (1e-8)
    v9_pair_c = 64.0
    v9_pp_over_v9 = v9_pp / v9_0
    v9_pp_over_c = v9_pp / v9_pair_c

    # Type II dissolution radius r_diss cleanly separating:
    #   (A) Two-term root sqrt(N)/r^3 + N/r^5 = 1/2 (fixed lam = 1, g = sqrt(1/N)):
    #       asymptotically dominated by N/r^5 = 1/2 => r(N) ~ (2 N)^{1/5} (slope -> 0.2000),
    #       verified across N = 128, 10^4, 10^6, 10^12 (cleanly separated from N^{1/6}!)
    #   (B) Single-term balance g r^3 = 1 (and pair balance g^2 r^6 = 2) at lam = 1:
    #       r_diss = N^{1/6} and (2 N)^{1/6} (exact slope 1/6 = 0.166667)
    #   (C) Collective c_N = N - 1:
    #       - fixed g = 1 root-find (N - 1)/r^3 + 1/r^5 = 1/2 => r_diss ~ (2(N-1))^{1/3} (slope 1/3)
    #       - fixed lam = 1 root-find (N-1)/(g r^3) + 1/(g^2 r^5) = 1/2 => r_diss ~ 2^{1/3} N^{1/2} (slope 1/2)
    ns_diss = (8, 16, 32, 64, 128)
    r_diss_fixed_g = [
        float(optimize.brentq(lambda r: (float(n - 1) / (r ** 3)) + (1.0 / (r ** 5)) - 0.5, 0.5, 20.0))
        for n in ns_diss
    ]
    diss_slope_fixed_g = float(np.polyfit(np.log(ns_diss[-3:]), np.log(r_diss_fixed_g[-3:]), 1)[0])

    r_diss_coll_fixed_lam = [
        float(
            optimize.brentq(
                lambda r: (float(n - 1) / (math.sqrt(1.0 / float(n)) * (r ** 3)))
                + (1.0 / ((1.0 / float(n)) * (r ** 5)))
                - 0.5,
                0.5,
                100.0,
            )
        )
        for n in ns_diss
    ]
    diss_slope_coll_lam = float(np.polyfit(np.log(ns_diss[-3:]), np.log(r_diss_coll_fixed_lam[-3:]), 1)[0])

    r_diss_c1_unit = [float(n) ** (1.0 / 6.0) for n in ns_diss]
    r_diss_c1_two = [(2.0 * float(n)) ** (1.0 / 6.0) for n in ns_diss]
    diss_slope_c1_unit = float(np.polyfit(np.log(ns_diss), np.log(r_diss_c1_unit), 1)[0])

    def _solve_two_term_root(n_val: float) -> float:
        return float(
            optimize.brentq(
                lambda r: (math.sqrt(n_val) / (r ** 3)) + (n_val / (r ** 5)) - 0.5,
                0.5,
                1e6,
                xtol=1e-13,
            )
        )

    r_diss_c1_root = [_solve_two_term_root(float(n)) for n in ns_diss]
    ns_two_term_asymp = (128, 4096, 1000000, 1000000000000, 100000000000000000000)
    two_term_asymp_rows: list[dict] = []
    two_term_slopes: list[float] = []
    two_term_ratios: list[float] = []
    for n_tt in ns_two_term_asymp:
        r_tt = _solve_two_term_root(float(n_tt))
        r_tt_qtr = _solve_two_term_root(float(n_tt) / 4.0)
        sl_tt = math.log(r_tt / r_tt_qtr) / math.log(4.0)
        rat_2n15 = r_tt / ((2.0 * float(n_tt)) ** 0.2)
        two_term_slopes.append(sl_tt)
        two_term_ratios.append(rat_2n15)
        two_term_asymp_rows.append({
            "N": n_tt,
            "r_two_term": _round_clean(r_tt, 8),
            "local_log4_slope": _round_clean(sl_tt, 6),
            "r_over_2N_pow_1_5": _round_clean(rat_2n15, 8),
        })
    asymp_corr_1e12 = (2.0 ** 0.4 / 5.0) * (1e12 ** (-0.1))
    expected_thm13a_slopes = (0.186101, 0.189423, 0.193451, 0.198247, 0.199718)
    thm13a_slopes_err = max(abs(a_s - e_s) for a_s, e_s in zip(two_term_slopes, expected_thm13a_slopes))
    two_term_mono_to_one_fifth = int(
        all(two_term_slopes[i + 1] > two_term_slopes[i] for i in range(len(two_term_slopes) - 1))
        and all(two_term_ratios[i + 1] < two_term_ratios[i] for i in range(len(two_term_ratios) - 1))
        and thm13a_slopes_err < 2e-6
        and abs((two_term_ratios[3] - 1.0) - asymp_corr_1e12) < 1e-4
        and abs(two_term_slopes[-1] - 0.2) < 5e-4
        and abs(two_term_ratios[-1] - 1.0) < 5e-3
    )

    r_diss_conventions_rows = [
        {
            "N": ns_diss[i],
            "single_term_gr3_N_pow_1_6": _round_clean(r_diss_c1_unit[i], 6),
            "single_term_2N_pow_1_6": _round_clean(r_diss_c1_two[i], 6),
            "two_term_root_lam1": _round_clean(r_diss_c1_root[i], 6),
            "coll_Nminus1_root_fixed_g1": _round_clean(r_diss_fixed_g[i], 6),
            "coll_Nminus1_root_fixed_lam1": _round_clean(r_diss_coll_fixed_lam[i], 6),
        }
        for i in range(len(ns_diss))
    ]

    # 1b. Non-commutative Kubo-Mori Frechet derivative of log(rho) vs naive commutative rho^{-1} drho
    a_r = rng.standard_normal((5, 5)) + 1.0j * rng.standard_normal((5, 5))
    h_r = 0.5 * (a_r + a_r.conj().T)
    rho_r = sla.expm(-0.4 * h_r)
    rho_r /= float(np.real(np.trace(rho_r)))
    b_r = rng.standard_normal((5, 5)) + 1.0j * rng.standard_normal((5, 5))
    drho = 0.5 * (b_r + b_r.conj().T)
    drho -= (np.trace(drho) / 5.0) * np.eye(5)

    ev_r, vec_r = sla.eigh(rho_r)
    drho_e = vec_r.conj().T @ drho @ vec_r
    km_e = np.zeros_like(drho_e)
    for i_m in range(5):
        for j_m in range(5):
            if abs(ev_r[i_m] - ev_r[j_m]) < 1e-12:
                km_e[i_m, j_m] = drho_e[i_m, j_m] / ev_r[i_m]
            else:
                km_e[i_m, j_m] = drho_e[i_m, j_m] * (math.log(ev_r[i_m]) - math.log(ev_r[j_m])) / (ev_r[i_m] - ev_r[j_m])
    km_exact = vec_r @ km_e @ vec_r.conj().T

    gl_t, gl_w = np.polynomial.legendre.leggauss(64)
    th_gl = 0.25 * math.pi * (gl_t + 1.0)
    w_gl = 0.25 * math.pi * gl_w
    eye5 = np.eye(5, dtype=np.complex128)
    km_int = np.zeros((5, 5), dtype=np.complex128)
    for th_i, w_i in zip(th_gl, w_gl):
        tan_t = math.tan(float(th_i))
        sec2_t = 1.0 + tan_t * tan_t
        s_val = tan_t * tan_t
        ds_dth = 2.0 * tan_t * sec2_t
        inv_rs = np.linalg.inv(rho_r + s_val * eye5)
        km_int += (float(w_i) * ds_dth) * (inv_rs @ drho @ inv_rs)
    eps_fd = 1e-6
    km_fd = (sla.logm(rho_r + eps_fd * drho) - sla.logm(rho_r - eps_fd * drho)) / (2.0 * eps_fd)
    naive_comm = np.linalg.solve(rho_r, drho)
    km_err = float(np.linalg.norm(km_exact - km_int, ord="fro"))
    km_fd_err = float(np.linalg.norm(km_exact - km_fd, ord="fro"))
    naive_err = float(np.linalg.norm(naive_comm - km_exact, ord="fro"))

    # Dynamic MLSI square-root Gronwall tracking: autonomous & non-autonomous sign-changing alpha(t)
    alp_mlsi = 1.5
    c_drift = 0.4
    dt_m = 0.01
    d_cur = 1.0
    max_gronwall_viol = 0.0
    for step_m in range(200):
        t_cur = float(step_m) * dt_m
        y_ub = math.exp(-alp_mlsi * t_cur) + (c_drift / (2.0 * alp_mlsi)) * (1.0 - math.exp(-alp_mlsi * t_cur))
        max_gronwall_viol = max(max_gronwall_viol, d_cur - y_ub * y_ub)
        k1 = -2.0 * alp_mlsi * d_cur + 0.85 * c_drift * math.sqrt(max(d_cur, 0.0))
        d_mid = max(0.0, d_cur + 0.5 * dt_m * k1)
        k2 = -2.0 * alp_mlsi * d_mid + 0.85 * c_drift * math.sqrt(max(d_mid, 0.0))
        d_cur = max(0.0, d_cur + dt_m * k2)

    def _alp_na(t_v: float) -> float:
        return 1.5 - 2.5 * math.exp(-2.0 * t_v)

    def _om_na(t_v: float) -> float:
        return 0.4 * (1.0 + 0.3 * math.sin(2.0 * t_v))

    def _int_alp_na(t_v: float) -> float:
        return 1.5 * t_v - 1.25 * (1.0 - math.exp(-2.0 * t_v))

    d_na = 1.0
    y_na_ub = 1.0
    max_na_gronwall_viol = 0.0
    for step_m in range(400):
        dt_na = 0.005
        t_cur = float(step_m) * dt_na
        max_na_gronwall_viol = max(max_na_gronwall_viol, d_na - y_na_ub * y_na_ub)
        k1_d = -2.0 * _alp_na(t_cur) * d_na + 0.85 * _om_na(t_cur) * math.sqrt(max(d_na, 0.0))
        d_m2 = max(0.0, d_na + 0.5 * dt_na * k1_d)
        k2_d = -2.0 * _alp_na(t_cur + 0.5 * dt_na) * d_m2 + 0.85 * _om_na(t_cur + 0.5 * dt_na) * math.sqrt(max(d_m2, 0.0))
        d_na = max(0.0, d_na + dt_na * k2_d)
        t_nxt = t_cur + dt_na
        tm_na = t_cur + 0.5 * dt_na
        y_na_ub = y_na_ub * math.exp(-(_int_alp_na(t_nxt) - _int_alp_na(t_cur))) + 0.5 * dt_na * _om_na(tm_na) * math.exp(-(_int_alp_na(t_nxt) - _int_alp_na(tm_na)))

    # 1c. Herbst global No-Go on mu_{16F}(r) ~ (1 + r^2)^{-5} dr (Rayleigh quotient ~ R^{-2})
    rs_box = (8.0, 16.0, 32.0, 64.0)
    rayleigh_vals = []
    for r_b in rs_box:
        r_g = np.linspace(0.5 * r_b, r_b, 200)
        w_mu = (1.0 + r_g * r_g) ** (-5.0)
        f_b = np.sin(math.pi * (r_g - 0.5 * r_b) / (0.5 * r_b)) ** 2
        fp_b = (math.pi / (0.5 * r_b)) * np.sin(2.0 * math.pi * (r_g - 0.5 * r_b) / (0.5 * r_b))
        dirichlet = float(np.trapezoid(w_mu * (fp_b ** 2), r_g))
        l2_norm = float(np.trapezoid(w_mu * (f_b ** 2), r_g))
        rayleigh_vals.append(dirichlet / l2_norm)
    herbst_slope = float(np.polyfit(np.log(rs_box), np.log(rayleigh_vals), 1)[0])

    # (Tier III N=2, T=0 radial proxy) Rockner-Wang exact algebraic O(t^{-9/2}) decay on r(u) = sinh(u)
    n_fp = 300
    u_fp = np.linspace(0.0, 5.5, n_fp)
    du_fp = float(u_fp[1] - u_fp[0])
    w_mass_u = np.cosh(u_fp) ** (-9.0)
    mass_w = w_mass_u * du_fp
    mass_w[0] *= 0.5
    mass_w[-1] *= 0.5
    z_norm_u = float(np.sum(mass_w))
    mass_w /= z_norm_u
    u_mid = 0.5 * (u_fp[:-1] + u_fp[1:])
    w_stiff_u = (np.cosh(u_mid) ** (-11.0)) / z_norm_u
    diag_stiff = np.zeros(n_fp, dtype=np.float64)
    diag_stiff[:-1] += w_stiff_u / du_fp
    diag_stiff[1:] += w_stiff_u / du_fp
    off_stiff = -w_stiff_u / du_fp
    inv_sqrt_m = 1.0 / np.sqrt(mass_w)
    ev_fp, vec_fp = sla.eigh_tridiagonal(diag_stiff * (inv_sqrt_m ** 2), off_stiff * inv_sqrt_m[:-1] * inv_sqrt_m[1:])
    ev_fp = np.maximum(ev_fp, 0.0)

    f0_fp = np.tanh(u_fp) ** 2
    f0_fp -= float(np.sum(mass_w * f0_fp))
    coeffs_fp = vec_fp.T @ (np.sqrt(mass_w) * f0_fp)
    ts_rw = (4.0, 8.0, 16.0, 32.0, 64.0)
    rw_rows = []
    var_rw_list = []
    c_rw_list = []
    for t_v in ts_rw:
        var_t = float(np.sum((coeffs_fp[1:] ** 2) * np.exp(-2.0 * ev_fp[1:] * t_v)))
        c_rw_t = var_t * (t_v ** 4.5)
        var_rw_list.append(var_t)
        c_rw_list.append(c_rw_t)
        rw_rows.append({
            "t": t_v,
            "var_Pt_f": float(f"{var_t:.5e}"),
            "t_9_2_times_var": float(f"{c_rw_t:.5e}"),
        })
    rw_decay_slope = float(np.polyfit(np.log(ts_rw), np.log(var_rw_list), 1)[0])
    rw_const_ratio = max(c_rw_list) / min(c_rw_list)

    checks["squeezing_mlsi_gronwall_herbst_nogo_and_rockner_wang_t92"] = int(
        max_sq_quartic_err < 1e-14
        and max_sq_fd_err < 1e-7
        and abs(v3_pp) < 1e-6
        and abs(v9_0 - 1152.0) < 1e-10
        and abs(v9_pp_over_v9 - (2.0 / 3.0)) < 1e-6
        and abs(v9_pp_over_c - 12.0) < 1e-5
        and abs(diss_slope_fixed_g - 1.0 / 3.0) < 0.015
        and abs(diss_slope_coll_lam - 0.5) < 0.015
        and abs(diss_slope_c1_unit - (1.0 / 6.0)) < 1e-12
        and two_term_mono_to_one_fifth == 1
        and km_err < 1e-12
        and km_fd_err < 1e-7
        and naive_err > 10.0
        and max_gronwall_viol <= 1e-12
        and max_na_gronwall_viol <= 1e-9
        and _alp_na(0.0) < 0.0 < _alp_na(1.0)
        and abs(herbst_slope + 2.0) < 0.08
        and abs(rw_decay_slope + 4.5) < 0.05
        and rw_const_ratio < 1.08
        and min(c_rw_list) > 1e-8
    )

    # 1d. 4-state 2-bit continuous-time Markov chain counterexample (trajectory MLSI vs Maas transport):
    #     eps = 0.001, bit-flip rates r_1 = 0.999 and r_2 = 0.001, p_0 = (3/4, 1/4) (x) (3/4, 1/4).
    #     On [0, 0.1], -D'(t) >= -D'(0.1) = 0.35636858 > D(0) = 0.26162407 >= D(t) (so trajectory alpha_0 = 1, omega = 0),
    #     yet the Maas lower bound W_lb = 0.25 * sqrt(2/eps) = 11.180340 >> 2 * sqrt(D(0)) = 1.022984!
    eps_2b = 0.001
    rates_2b = (1.0 - eps_2b, eps_2b)
    l_1bit = np.array([[-1.0, 1.0], [1.0, -1.0]], dtype=np.float64)
    eye2_2b = np.eye(2, dtype=np.float64)
    l_gen_4 = rates_2b[0] * np.kron(l_1bit, eye2_2b) + rates_2b[1] * np.kron(eye2_2b, l_1bit)
    p0_4 = np.kron(np.array([0.75, 0.25], dtype=np.float64), np.array([0.75, 0.25], dtype=np.float64))

    def _q_bit(r_v: float, t_v: float) -> float:
        return 0.5 + 0.25 * math.exp(-2.0 * r_v * t_v)

    def _h_bin(x_v: float) -> float:
        return x_v * math.log(2.0 * x_v) + (1.0 - x_v) * math.log(2.0 - 2.0 * x_v)

    d0_2b_cf = sum(_h_bin(_q_bit(rv, 0.0)) for rv in rates_2b)
    d0_2b_mat = float(np.sum(p0_4 * np.log(4.0 * p0_4)))
    max_2b_d_err = abs(d0_2b_mat - d0_2b_cf)
    max_2b_ep_err = 0.0
    traj_alpha1_all_ok = 1
    ep_at_0p1 = 0.0
    d_at_0p1 = 0.0
    for k_t in range(21):
        t_v = 0.1 * float(k_t) / 20.0
        pt_mat = sla.expm(t_v * l_gen_4) @ p0_4
        dt_mat = float(np.sum(pt_mat * np.log(4.0 * pt_mat)))
        ept_mat = float(-np.sum((l_gen_4 @ pt_mat) * np.log(4.0 * pt_mat)))
        dt_cf = sum(_h_bin(_q_bit(rv, t_v)) for rv in rates_2b)
        ept_cf = sum(
            2.0 * rv * (_q_bit(rv, t_v) - 0.5) * math.log(_q_bit(rv, t_v) / (1.0 - _q_bit(rv, t_v)))
            for rv in rates_2b
        )
        max_2b_d_err = max(max_2b_d_err, abs(dt_mat - dt_cf))
        max_2b_ep_err = max(max_2b_ep_err, abs(ept_mat - ept_cf))
        if not (ept_mat > d0_2b_mat and dt_mat <= d0_2b_mat + 1e-15):
            traj_alpha1_all_ok = 0
        if k_t == 20:
            ep_at_0p1 = ept_mat
            d_at_0p1 = dt_mat
    w_maas_lb = 0.25 * math.sqrt(2.0 / eps_2b)
    two_sqrt_d0 = 2.0 * math.sqrt(d0_2b_mat)
    checks["two_bit_trajectory_mlsi_vs_maas_transport_counterexample"] = int(
        max_2b_d_err < 1e-14
        and max_2b_ep_err < 1e-13
        and traj_alpha1_all_ok == 1
        and abs(d0_2b_mat - 0.26162407) < 1e-7
        and abs(ep_at_0p1 - 0.35636858) < 1e-7
        and ep_at_0p1 > d0_2b_mat
        and abs(w_maas_lb - 11.18033989) < 1e-6
        and abs(two_sqrt_d0 - 1.02298401) < 1e-6
        and w_maas_lb > two_sqrt_d0
    )

    # 1e. Fast-bit-only trajectory on the EXACT SAME slow-edge generator (r_1 = 0.999, r_2 = 0.001):
    #     Bit 2 is at equilibrium (1/2, 1/2) while bit 1 starts at (3/4, 1/4) (q = 1/2 + delta, delta = e^{-2 r_1 t}/4).
    #     Despite global Talagrand failing on this slow-edge generator, along t in [0, 0.2] this trajectory
    #     simultaneously satisfies trajectory MLSI (-D'(t) >= 4 r_1 D(t) >= D(t)) AND trajectory Talagrand
    #     W_Maas^2(p(t), pi) <= 4 delta(t)^2 / r_1 <= 4 D(t)!
    r1_fb = rates_2b[0]
    p0_fast_4 = np.kron(np.array([0.75, 0.25], dtype=np.float64), np.array([0.5, 0.5], dtype=np.float64))

    def _maas_integrand_fast(s_v: float) -> float:
        if s_v < 1e-12:
            th_v = 1.0 - (4.0 / 3.0) * s_v * s_v
        else:
            th_v = (4.0 * s_v) / math.log((1.0 + 2.0 * s_v) / (1.0 - 2.0 * s_v))
        return math.sqrt(2.0 / (r1_fb * th_v))

    fast_bit_rows: list[dict] = []
    fast_bit_all_ok = 1
    fast_bit_max_eq_err = 0.0
    fast_bit_max_d_err = 0.0
    fast_bit_max_ep_err = 0.0
    for k_fb in range(21):
        t_fb = 0.2 * float(k_fb) / 20.0
        pt_fb = sla.expm(t_fb * l_gen_4) @ p0_fast_4
        bit2_marg = np.array([pt_fb[0] + pt_fb[2], pt_fb[1] + pt_fb[3]], dtype=np.float64)
        fast_bit_max_eq_err = max(fast_bit_max_eq_err, float(np.max(np.abs(bit2_marg - 0.5))))
        delta_fb = 0.25 * math.exp(-2.0 * r1_fb * t_fb)
        q1_fb = 0.5 + delta_fb
        d_fb_mat = float(np.sum(pt_fb * np.log(4.0 * pt_fb)))
        ep_fb_mat = float(-np.sum((l_gen_4 @ pt_fb) * np.log(4.0 * pt_fb)))
        d_fb_cf = _h_bin(q1_fb)
        ep_fb_cf = 2.0 * r1_fb * delta_fb * math.log(q1_fb / (1.0 - q1_fb))
        fast_bit_max_d_err = max(fast_bit_max_d_err, abs(d_fb_mat - d_fb_cf))
        fast_bit_max_ep_err = max(fast_bit_max_ep_err, abs(ep_fb_mat - ep_fb_cf))
        w_fb_ex, _ = integrate.quad(_maas_integrand_fast, 0.0, delta_fb, epsabs=1e-13, epsrel=1e-13)
        w2_fb_ex = float(w_fb_ex) ** 2
        w2_fb_ub = (4.0 * delta_fb * delta_fb) / r1_fb
        four_d_fb = 4.0 * d_fb_mat
        if not (
            ep_fb_mat >= d_fb_mat
            and ep_fb_mat >= 4.0 * r1_fb * d_fb_mat - 1e-14
            and w2_fb_ex <= w2_fb_ub + 1e-15
            and w2_fb_ub <= four_d_fb + 1e-15
        ):
            fast_bit_all_ok = 0
        if k_fb in (0, 5, 10, 15, 20):
            fast_bit_rows.append({
                "t": _round_clean(t_fb, 4),
                "delta": _round_clean(delta_fb, 8),
                "D_t": _round_clean(d_fb_mat, 8),
                "minus_Dprime_t": _round_clean(ep_fb_mat, 8),
                "minus_Dprime_over_D": _round_clean(ep_fb_mat / d_fb_mat, 6),
                "W_maas_sq_exact": _round_clean(w2_fb_ex, 8),
                "four_delta_sq_over_r1": _round_clean(w2_fb_ub, 8),
                "four_D_t": _round_clean(four_d_fb, 8),
            })
    checks["two_bit_fast_bit_only_trajectory_satisfies_both_mlsi_and_talagrand"] = int(
        fast_bit_all_ok == 1
        and fast_bit_max_eq_err < 1e-14
        and fast_bit_max_d_err < 1e-14
        and fast_bit_max_ep_err < 1e-13
    )
    return checks, {
        "squeezing_scope": "genuine_2matrix_hyperbolic_X1_1_plus_eps_X2_1_minus_eps_X3_to_9_eq_0",
        "squeezing_exact_quartic_rel_err": float(f"{max_sq_quartic_err:.2e}"),
        "squeezing_Vpp_plus_4V_rel_err": float(f"{max_sq_fd_err:.2e}"),
        "squeezing_3matrix_fuzzy_s2_Vpp_zero_counterexample": float(f"{abs(v3_pp):.2e}"),
        "squeezing_9matrix_spin9_isotropic_Vpp_over_V9": _round_clean(v9_pp_over_v9, 6),
        "squeezing_9matrix_spin9_isotropic_Vpp_over_pair_C": _round_clean(v9_pp_over_c, 6),
        "type_II_r_diss_scope": "two_term_root_2N_pow_1_5_separated_from_single_term_N_pow_1_6_and_collective_conventions",
        "type_II_r_diss_N_slope": _round_clean(diss_slope_fixed_g, 6),
        "type_II_r_diss_conventions": {
            "two_term_root_formula": "sqrt(N)/r^3 + N/r^5 = 1/2 => r(N) ~ (2 N)^(1/5) as N -> inf (slope -> 0.2000)",
            "single_pair_c1_unit_formula": "r_diss = (N / lam)^(1/6) = g^(-1/3) from single-term g r^3 = 1",
            "single_pair_c1_two_formula": "r_diss = (2 N / lam)^(1/6) = (2 / g^2)^(1/6) from single-term g^2 r^6 = 2",
            "two_term_asymptotic_rows": two_term_asymp_rows,
            "two_term_N1e12_local_slope": _round_clean(two_term_slopes[3], 6),
            "two_term_N1e12_r_over_2N_1_5": _round_clean(two_term_ratios[3], 8),
            "two_term_N1e20_local_slope": _round_clean(two_term_slopes[4], 6),
            "two_term_N1e20_r_over_2N_1_5": _round_clean(two_term_ratios[4], 8),
            "single_pair_c1_exact_slope_1_over_6": _round_clean(diss_slope_c1_unit, 6),
            "collective_cN_Nminus1_fixed_g1_slope_1_over_3": _round_clean(diss_slope_fixed_g, 6),
            "collective_cN_Nminus1_fixed_lam1_slope_1_over_2": _round_clean(diss_slope_coll_lam, 6),
            "rows": r_diss_conventions_rows,
        },
        "kubo_mori_frechet_err": float(f"{km_err:.2e}"),
        "naive_commutative_err": _round_clean(naive_err, 4),
        "mlsi_gronwall_autonomous_max_viol": float(f"{max_gronwall_viol:.2e}"),
        "mlsi_gronwall_nonautonomous_sign_changing_max_viol": float(f"{max_na_gronwall_viol:.2e}"),
        "mlsi_gronwall_max_viol": float(f"{max_gronwall_viol:.2e}"),
        "herbst_rayleigh_R_slope": _round_clean(herbst_slope, 4),
        "tier3_rockner_wang_decay_slope": _round_clean(rw_decay_slope, 5),
        "tier3_rockner_wang_t92_const_ratio": _round_clean(rw_const_ratio, 5),
        "tier3_rockner_wang_t_9_2_rows": rw_rows,
        "two_bit_trajectory_mlsi_vs_maas_transport_counterexample": {
            "eps": eps_2b,
            "rates": list(rates_2b),
            "D_0": _round_clean(d0_2b_mat, 8),
            "D_0p1": _round_clean(d_at_0p1, 8),
            "minus_Dprime_0p1": _round_clean(ep_at_0p1, 8),
            "minus_Dprime_0p1_gt_D0": int(ep_at_0p1 > d0_2b_mat),
            "W_maas_lb": _round_clean(w_maas_lb, 8),
            "two_sqrt_D0": _round_clean(two_sqrt_d0, 8),
            "W_maas_lb_gt_two_sqrt_D0": int(w_maas_lb > two_sqrt_d0),
            "matrix_vs_closed_form_D_err": float(f"{max_2b_d_err:.2e}"),
            "matrix_vs_closed_form_ep_err": float(f"{max_2b_ep_err:.2e}"),
        },
        "two_bit_fast_bit_only_trajectory_mlsi_and_talagrand": {
            "same_generator_rates": list(rates_2b),
            "bit2_equilibrium_max_err": float(f"{fast_bit_max_eq_err:.2e}"),
            "matrix_vs_closed_form_D_err": float(f"{fast_bit_max_d_err:.2e}"),
            "matrix_vs_closed_form_ep_err": float(f"{fast_bit_max_ep_err:.2e}"),
            "rows_t_0_to_0p2": fast_bit_rows,
        },
    }


def verify_part_2_rotating_kms_kabat_fuzzys3_connes_berezin() -> tuple[dict[str, int], dict]:
    """56D & rotating-KMS endpoint counterexamples, Kabat 3D/9D, fuzzy S^3_n + SU(4) nullity 80, oblate S^2 Krein, Connes, Berezin."""
    checks: dict[str, int] = {}

    # 2a. Bare BFSS 56D finite quantum [H, J] = 0 rotating KMS model (4 radial x 7 orbital x 2 spin = 56 states)
    n_rad, n_orb, n_sp = 4, 7, 2
    dim_rk = n_rad * n_orb * n_sp
    e_rad = np.array([0.0, 0.95, 2.15, 3.65], dtype=np.float64)
    r_rad = np.array([
        [0.40, 0.85, 0.30, 0.12],
        [0.85, 0.55, 0.90, 0.25],
        [0.30, 0.90, 0.65, 0.95],
        [0.12, 0.25, 0.95, 0.70],
    ], dtype=np.float64)
    j_orb = np.arange(-3, 4, dtype=np.float64)
    s_vals = np.array([0.0, 0.5], dtype=np.float64)
    e_diag = np.zeros(dim_rk, dtype=np.float64)
    j_diag = np.zeros(dim_rk, dtype=np.float64)
    idx_rk = 0
    for nr in range(n_rad):
        for jl in j_orb:
            for sz in s_vals:
                j_tot = jl + sz
                e_diag[idx_rk] = e_rad[nr] + 0.35 * (jl * jl) + 0.14 * jl * sz + 0.08 * (j_tot ** 2)
                j_diag[idx_rk] = j_tot
                idx_rk += 1
    l_plus = np.diag(np.ones(n_orb - 1, dtype=np.float64), -1)
    sig_plus = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    m_b = 2.0
    m_f = 1.5
    o_bos = np.kron(np.kron(r_rad, l_plus @ l_plus), np.eye(n_sp, dtype=np.float64))
    o_ferm = np.kron(np.kron(r_rad, l_plus), sig_plus)
    j_op = np.diag(j_diag)
    j_comm_err = max(
        float(sla.norm(j_op @ o_bos - o_bos @ j_op - m_b * o_bos)),
        float(sla.norm(j_op @ o_ferm - o_ferm @ j_op - m_f * o_ferm)),
    )

    beta_rk = 1.4
    om_rot_rk = 0.65
    w_super_b = m_b * om_rot_rk
    w_super_f = m_f * om_rot_rk
    lw_kms = -beta_rk * (e_diag - om_rot_rk * j_diag)
    lw_kms -= float(np.max(lw_kms))
    p_kms = np.exp(lw_kms)
    p_kms /= float(np.sum(p_kms))

    max_kms_ratio_err = 0.0
    bos_trans: list[tuple[float, float]] = []
    bos_trans_minus: list[tuple[float, float]] = []
    ferm_trans: list[tuple[float, float]] = []
    for ii in range(dim_rk):
        for jj in range(dim_rk):
            mb2 = float(abs(o_bos[jj, ii]) ** 2)
            if mb2 > 1e-14:
                dw = float(e_diag[jj] - e_diag[ii])
                g_plus = p_kms[ii] * mb2
                g_minus = p_kms[jj] * mb2
                rat_ex = math.exp(-beta_rk * (dw - w_super_b))
                max_kms_ratio_err = max(max_kms_ratio_err, abs(g_minus / g_plus - rat_ex) / max(rat_ex, 1.0))
                bos_trans.append((dw, g_plus))
                bos_trans_minus.append((dw, g_minus))
            mf2 = float(abs(o_ferm[jj, ii]) ** 2)
            if mf2 > 1e-14:
                dw = float(e_diag[jj] - e_diag[ii])
                g_plus = p_kms[ii] * mf2
                g_minus = p_kms[jj] * mf2
                rat_ex = math.exp(-beta_rk * (dw - w_super_f))
                max_kms_ratio_err = max(max_kms_ratio_err, abs(g_minus / g_plus - rat_ex) / max(rat_ex, 1.0))
                ferm_trans.append((dw, g_plus))

    eta_sm = 0.35

    def _s_plus_lor(w_val: float, trans: list[tuple[float, float]]) -> float:
        return sum(gp * (eta_sm / (math.pi * ((w_val - dw) ** 2 + eta_sm * eta_sm))) for (dw, gp) in trans)

    flux_eps = []
    broken_eps = []
    flux_sign_ok = 1
    flux_56d_threshold_val = _s_plus_lor(w_super_b, bos_trans)
    # Independent Lorentz convolution contrast for BOTH S_+ and S_- at a = 1.3 (gamma = 0.35):
    # Unlike the continuous-DB-enforced smooth curve where S_-(a) = S_+(a), independent Lorentz
    # smearing breaks exact DB at the threshold a = 1.3 because convolution does not commute with exp(-beta(w-a))!
    s_plus_lor_indep_a = flux_56d_threshold_val
    s_minus_lor_indep_a = _s_plus_lor(w_super_b, bos_trans_minus)
    s_lor_indep_diff_a = s_plus_lor_indep_a - s_minus_lor_indep_a
    for eps_om in (1e-2, 1e-4, 1e-6):
        wp = w_super_b + eps_om
        wm = w_super_b - eps_om
        sp_p = _s_plus_lor(wp, bos_trans)
        sp_m = _s_plus_lor(wm, bos_trans)
        gam_p = (1.0 - math.exp(-beta_rk * (wp - w_super_b))) * sp_p
        gam_m = (1.0 - math.exp(-beta_rk * (wm - w_super_b))) * sp_m
        if not (gam_m < 0.0 < gam_p):
            flux_sign_ok = 0
        fl_p = gam_p / math.expm1(beta_rk * (wp - w_super_b))
        fl_m = gam_m / math.expm1(beta_rk * (wm - w_super_b))
        flux_eps.append(abs(fl_p - fl_m))
        broken_eps.append(sp_p / abs(math.expm1(beta_rk * (wp - w_super_b))))
    gam_f_below = (1.0 + math.exp(-beta_rk * (-0.3))) * _s_plus_lor(w_super_f - 0.3, ferm_trans)

    # 2a-ce1. Discrete 2-level rotating-KMS counterexample: H = diag(0, 2), J = diag(0, 1), O = |1><0| (m = 1),
    #         Omega = 1, beta = 1: exact Lehmann KMS holds at delta_E = 2, yet discrete spectral measure S_+(omega)
    #         vanishes identically on (0, m Omega] = (0, 1] and at omega = m Omega = 1!
    h_2l = np.diag([0.0, 2.0])
    j_2l = np.diag([0.0, 1.0])
    o_2l = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.float64)
    comm_2l_err = max(
        float(sla.norm(h_2l @ j_2l - j_2l @ h_2l)),
        float(sla.norm(j_2l @ o_2l - o_2l @ j_2l - 1.0 * o_2l)),
    )
    om_2l, beta_2l = 1.0, 1.0
    w_2l = np.exp(-beta_2l * (np.diag(h_2l) - om_2l * np.diag(j_2l)))
    w_2l /= float(np.sum(w_2l))
    dw_2l = float(h_2l[1, 1] - h_2l[0, 0])  # 2.0 > m*Omega = 1.0
    g_plus_2l = float(w_2l[0]) * float(abs(o_2l[1, 0]) ** 2)
    g_minus_2l = float(w_2l[1]) * float(abs(o_2l[1, 0]) ** 2)
    kms_2l_err = abs((g_minus_2l / g_plus_2l) - math.exp(-beta_2l * (dw_2l - om_2l)))
    discrete_weight_in_superrad_window = 0.0 if dw_2l > om_2l else g_plus_2l
    gamma_b_at_dw2l = (1.0 - math.exp(-beta_2l * (dw_2l - om_2l))) * g_plus_2l

    # 2a-ce2. Continuous vanishing-endpoint S(m Omega_rot) = 0 counterexample:
    #         S(omega) = (omega - a)^2 exp(-omega^2) with a = m Omega_rot = w_super_b = 1.3 is C^inf,
    #         strictly positive on (0, a) (giving Gamma_B < 0 throughout (0, a)), yet S(a) = 0 forces
    #         threshold flux Phi(omega) = Gamma_B(omega) / (exp(beta (omega - a)) - 1) = O((omega - a)^2) -> 0!
    a_ep = w_super_b

    def _s_zero_ep(w_v: float) -> float:
        return ((w_v - a_ep) ** 2) * math.exp(-(w_v * w_v))

    ep_interior_rows = []
    ep_interior_ok = 1
    for w_in in (0.2, 0.5, 0.9, 1.2):
        s_in = _s_zero_ep(w_in)
        gb_in = (1.0 - math.exp(-beta_rk * (w_in - a_ep))) * s_in
        if not (s_in > 0.0 and gb_in < 0.0):
            ep_interior_ok = 0
        ep_interior_rows.append({"omega": w_in, "S_omega": _round_clean(s_in, 6), "Gamma_B": _round_clean(gb_in, 6)})
    ep_threshold_rows = []
    ep_threshold_ok = 1
    for eps_ep in (1e-2, 1e-4, 1e-6):
        wp_ep = a_ep + eps_ep
        wm_ep = a_ep - eps_ep
        fl_p_ep = ((1.0 - math.exp(-beta_rk * eps_ep)) * _s_zero_ep(wp_ep)) / math.expm1(beta_rk * eps_ep)
        fl_m_ep = ((1.0 - math.exp(beta_rk * eps_ep)) * _s_zero_ep(wm_ep)) / math.expm1(-beta_rk * eps_ep)
        if not (fl_p_ep > 0.0 and fl_m_ep > 0.0 and max(fl_p_ep, fl_m_ep) < 2.0 * (eps_ep ** 2)):
            ep_threshold_ok = 0
        ep_threshold_rows.append({
            "eps": eps_ep,
            "flux_plus": float(f"{fl_p_ep:.4e}"),
            "flux_minus": float(f"{fl_m_ep:.4e}"),
        })
    s_at_a_zero = _s_zero_ep(a_ep)
    if not (s_at_a_zero == 0.0 and ep_threshold_rows[-1]["flux_plus"] < 1e-12):
        ep_threshold_ok = 0

    checks["rotating_kms_56d_and_endpoint_counterexamples"] = int(
        j_comm_err < 1e-14
        and max_kms_ratio_err < 1e-13
        and len(bos_trans) > 40
        and len(ferm_trans) > 20
        and flux_sign_ok == 1
        and flux_56d_threshold_val > 0.1
        and flux_eps[-1] < 1e-5
        and broken_eps[-1] > 1e4
        and gam_f_below > 0.0
        and comm_2l_err < 1e-15
        and kms_2l_err < 1e-14
        and discrete_weight_in_superrad_window == 0.0
        and gamma_b_at_dw2l > 0.0
        and ep_interior_ok == 1
        and ep_threshold_ok == 1
        and abs(s_plus_lor_indep_a - 0.114097043709) < 1e-10
        and abs(s_minus_lor_indep_a - 0.126142274361) < 1e-10
        and abs(s_lor_indep_diff_a - (-0.012045230652)) < 1e-10
    )

    # 2b. Kabat-Taylor 9D vs 3D spherical-harmonic multiplicity and centrifugal barrier factorial ratios
    kabat_d9 = [((2 * l_v + 7) * math.comb(l_v + 6, 6)) // 7 for l_v in range(16)]
    kabat_d3 = [2 * l_v + 1 for l_v in range(16)]
    kabat_deg_ratios = [float(kabat_d9[l_v]) / float(kabat_d3[l_v]) for l_v in range(16)]
    kabat_centrif_supp = [
        (((2 * l_v + 7) * (2 * l_v + 5) * (2 * l_v + 3)) // 105) ** 2 for l_v in range(16)
    ]
    kabat_net_l15 = float(kabat_centrif_supp[15]) / kabat_deg_ratios[15]
    checks["kabat_taylor_9d_3d_factorial_ratios_consistency"] = int(
        kabat_d9[15] == 286824
        and kabat_d3[15] == 31
        and kabat_deg_ratios[0] == 1.0
        and abs(kabat_deg_ratios[1] - 3.0) < 1e-12
        and abs(kabat_deg_ratios[15] - 9252.387097) < 1e-3
        and kabat_centrif_supp[0] == 1
        and kabat_centrif_supp[15] == 165649
        and abs(kabat_net_l15 - 17.90338) < 1e-3
    )

    # 2c. Actual rotating fuzzy S^3_n constructed on Sym^n(C^4) (n = 1, 2, 3; dim = 4, 10, 20):
    #     compute trans_corner_err for ALL n = 1, 2, 3 (ZERO null values in fuzzys3_rows!),
    #     store full 4 N^2 longitudinal BFG tachyon for n = 1, 2 in dedicated longitudinal_tachyon_n1_n2,
    #     AND verify the complete V_{n/2} (x) V_{n/2}^* = (+) V_ell spectrum +- 2 g r_34 sqrt((ell+1/2)^2 - M^2)
    #     including confirming edge fiber M = n + 1/2 has ZERO nonzero pairs!
    r12_s3, r34_s3, g_s3 = 1.3, 0.85, 1.0
    fuzzys3_rows = []
    longitudinal_tachyon_rows = []
    fuzzys3_all_ok = 1
    for n_rep in (1, 2, 3):
        gs, g5_op, j12, j34 = _build_fuzzy_s3_n(n_rep)
        n_dim = gs[0].shape[0]
        cas4_mat = sum(gm @ gm for gm in gs)
        cas5_mat = cas4_mat + (g5_op @ g5_op)
        so5_cas_ex = float(n_rep * (n_rep + 4))
        so5_cas_err = float(sla.norm(cas5_mat - so5_cas_ex * np.eye(n_dim, dtype=np.complex128)))
        cas4_tr_avg = float(np.real(np.trace(cas4_mat))) / float(n_dim)
        cas4_ex = 0.8 * so5_cas_ex
        cas4_ev = sla.eigvalsh(0.5 * (cas4_mat + cas4_mat.conj().T))
        cas4_spread = float(cas4_ev[-1] - cas4_ev[0])
        if not (so5_cas_err < 1e-12 and abs(cas4_tr_avg - cas4_ex) < 1e-13):
            fuzzys3_all_ok = 0
        if n_rep >= 2 and not (cas4_spread > 1.0):
            fuzzys3_all_ok = 0
        if not (
            float(sla.norm((gs[0] @ gs[1] - gs[1] @ gs[0]) - 4.0j * j12)) < 1e-13
            and float(sla.norm((gs[2] @ gs[3] - gs[3] @ gs[2]) - 4.0j * j34)) < 1e-13
        ):
            fuzzys3_all_ok = 0

        id_n = np.eye(n_dim, dtype=np.complex128)
        ads_unit = [np.kron(gm, id_n) - np.kron(id_n, gm.T) for gm in gs]
        xs_aniso = [r12_s3 * gs[0], r12_s3 * gs[1], r34_s3 * gs[2], r34_s3 * gs[3]]
        ads_an = [np.kron(xm, id_n) - np.kron(id_n, xm.T) for xm in xs_aniso]
        l_bos_s3 = sum(am @ am for am in ads_an)
        ad_j12 = np.kron(j12, id_n) - np.kron(id_n, j12.T)
        ad_j34 = np.kron(j34, id_n) - np.kron(id_n, j34.T)

        # Theorem 15 operator identity: (D_1 +- i D_2)^dag (D_1 +- i D_2) = D_1^2 + D_2^2 -+ 4 M_1
        # (and same on (3,4) plane), implying L_perp >= 4 g^2 (r_{12}^2 |m_1| + r_{34}^2 |m_2|) across ALL sectors!
        d1_u, d2_u, d3_u, d4_u = ads_unit
        d12_p = d1_u + 1.0j * d2_u
        d12_m = d1_u - 1.0j * d2_u
        d34_p = d3_u + 1.0j * d4_u
        d34_m = d3_u - 1.0j * d4_u
        thm15_op_id_err = max(
            float(sla.norm(d12_p.conj().T @ d12_p - (d1_u @ d1_u + d2_u @ d2_u - 4.0 * ad_j12))),
            float(sla.norm(d12_m.conj().T @ d12_m - (d1_u @ d1_u + d2_u @ d2_u + 4.0 * ad_j12))),
            float(sla.norm(d34_p.conj().T @ d34_p - (d3_u @ d3_u + d4_u @ d4_u - 4.0 * ad_j34))),
            float(sla.norm(d34_m.conj().T @ d34_m - (d3_u @ d3_u + d4_u @ d4_u + 4.0 * ad_j34))),
        )
        m1_d = np.real(np.diag(ad_j12))
        m2_d = np.real(np.diag(ad_j34))
        max_c_err = 0.0
        for (tm1, tm2) in ((n_rep, n_rep), (n_rep, 0), (0, n_rep)):
            msk = (np.abs(m1_d - tm1) < 1e-9) & (np.abs(m2_d - tm2) < 1e-9)
            ev_min = float(np.min(sla.eigvalsh(l_bos_s3[np.ix_(msk, msk)])))
            ev_ex = 4.0 * (g_s3 ** 2) * (r12_s3 * r12_s3 * tm1 + r34_s3 * r34_s3 * tm2)
            max_c_err = max(max_c_err, abs(ev_min - ev_ex))
        all_sec_lb_viol = 0.0
        for tm1 in range(-n_rep, n_rep + 1):
            for tm2 in range(-n_rep, n_rep + 1):
                msk = (np.abs(m1_d - float(tm1)) < 1e-9) & (np.abs(m2_d - float(tm2)) < 1e-9)
                if not np.any(msk):
                    continue
                ev_min_s = float(np.min(sla.eigvalsh(l_bos_s3[np.ix_(msk, msk)])))
                lb_s = 4.0 * (g_s3 ** 2) * (r12_s3 * r12_s3 * float(abs(tm1)) + r34_s3 * r34_s3 * float(abs(tm2)))
                if lb_s - ev_min_s > all_sec_lb_viol:
                    all_sec_lb_viol = lb_s - ev_min_s
        trans_corner_err = float(f"{max_c_err:.2e}")
        if not (max_c_err < 1e-12 and thm15_op_id_err < 1e-12 and all_sec_lb_viol < 1e-11):
            fuzzys3_all_ok = 0

        if n_rep <= 2:
            ads_iso = [np.kron(gm, id_n) - np.kron(id_n, gm.T) for gm in gs]
            l_iso = sum(am @ am for am in ads_iso)
            dim_m = n_dim * n_dim
            mb2 = np.zeros((4 * dim_m, 4 * dim_m), dtype=np.complex128)
            for mu in range(4):
                mb2[mu * dim_m : (mu + 1) * dim_m, mu * dim_m : (mu + 1) * dim_m] = l_iso
                for nu in range(4):
                    if mu == nu:
                        continue
                    cm_mn = gs[mu] @ gs[nu] - gs[nu] @ gs[mu]
                    mb2[mu * dim_m : (mu + 1) * dim_m, nu * dim_m : (nu + 1) * dim_m] = 2.0 * (
                        np.kron(cm_mn, id_n) - np.kron(id_n, cm_mn.T)
                    )
            long_tach_min = _round_clean(float(np.min(sla.eigvalsh(mb2))), 6)
            if not (float(sla.norm(mb2 - mb2.conj().T)) < 1e-12 and abs(long_tach_min - (-4.0 * float(n_rep))) < 1e-11):
                fuzzys3_all_ok = 0
            longitudinal_tachyon_rows.append({
                "n": n_rep,
                "N": n_dim,
                "matrix_dim_4N2": 4 * dim_m,
                "long_tachyon": long_tach_min,
                "expected_minus_4n": -4.0 * float(n_rep),
            })

        # Exact 16F Clebsch-Gordan extremal |m_{1,t}| = n + 1/2 chiral Dirac operator D_2D
        # Verify complete V_{n/2} (x) V_{n/2}^* = (+) V_ell spectrum +- 2 g r_34 sqrt((ell+1/2)^2 - M^2)
        # across EVERY fiber M = m_{2,t} AND confirm edge fiber |M| = n + 1/2 has ZERO nonzero pairs!
        j12_d = np.real(np.diag(j12))
        idx_hi = np.where(np.abs(j12_d - 0.5 * float(n_rep)) < 1e-9)[0]
        idx_lo = np.where(np.abs(j12_d + 0.5 * float(n_rep)) < 1e-9)[0]
        g34_p = gs[2] + 1.0j * gs[3]
        g34_m = gs[2] - 1.0j * gs[3]
        i_sub = np.eye(n_rep + 1, dtype=np.complex128)
        ad_g34_p = np.kron(g34_p[np.ix_(idx_hi, idx_hi)], i_sub) - np.kron(i_sub, g34_p[np.ix_(idx_lo, idx_lo)].T)
        ad_g34_m = np.kron(g34_m[np.ix_(idx_hi, idx_hi)], i_sub) - np.kron(i_sub, g34_m[np.ix_(idx_lo, idx_lo)].T)
        ad_j34_sub = np.kron(j34[np.ix_(idx_hi, idx_hi)], i_sub) - np.kron(i_sub, j34[np.ix_(idx_lo, idx_lo)].T)
        sub_d = (n_rep + 1) ** 2
        d_2d = g_s3 * r34_s3 * np.block([
            [np.zeros((sub_d, sub_d), dtype=np.complex128), ad_g34_m],
            [ad_g34_p, np.zeros((sub_d, sub_d), dtype=np.complex128)],
        ])
        m2t_diag = np.concatenate([np.real(np.diag(ad_j34_sub)) + 0.5, np.real(np.diag(ad_j34_sub)) - 0.5])
        total_zero_16f = 0
        max_cg_gap_err = 0.0
        max_cg_full_spec_err = 0.0
        edge_nonzero_pairs = -1
        for two_m2t in range(-(2 * n_rep + 1), 2 * n_rep + 2, 2):
            m2t = 0.5 * float(two_m2t)
            k_abs = int(round(abs(m2t) - 0.5))
            msk = np.abs(m2t_diag - m2t) < 1e-9
            ev_sec = sla.eigvalsh(d_2d[np.ix_(msk, msk)])
            n_z = int(np.sum(np.abs(ev_sec) < 1e-11))
            if n_z != 1:
                fuzzys3_all_ok = 0
            total_zero_16f += 8 * n_z
            expected_spec = [0.0]
            for ell_v in range(k_abs + 1, n_rep + 1):
                val_e = 2.0 * g_s3 * r34_s3 * math.sqrt(((float(ell_v) + 0.5) ** 2) - (m2t * m2t))
                expected_spec.append(-val_e)
                expected_spec.append(val_e)
            expected_arr = np.array(sorted(expected_spec), dtype=np.float64)
            if len(ev_sec) != len(expected_arr):
                fuzzys3_all_ok = 0
            else:
                max_cg_full_spec_err = max(max_cg_full_spec_err, float(np.max(np.abs(ev_sec - expected_arr))))
            pos_ev = ev_sec[ev_sec > 1e-9]
            if two_m2t == 2 * n_rep + 1:
                edge_nonzero_pairs = len(pos_ev)
                if len(ev_sec) != 1 or len(pos_ev) != 0:
                    fuzzys3_all_ok = 0
            elif len(pos_ev) > 0:
                gap_ex = 2.0 * g_s3 * r34_s3 * math.sqrt(2.0 * abs(m2t) + 1.0)
                max_cg_gap_err = max(max_cg_gap_err, abs(float(pos_ev[0]) - gap_ex))
        if not (total_zero_16f == 8 * (2 * n_rep + 2) and max_cg_gap_err < 1e-12 and max_cg_full_spec_err < 1e-12 and edge_nonzero_pairs == 0):
            fuzzys3_all_ok = 0
        fuzzys3_rows.append({
            "n": n_rep,
            "N": n_dim,
            "so5_casimir_n_times_n_plus_4": _round_clean(so5_cas_ex, 4),
            "so5_casimir_operator_err": float(f"{so5_cas_err:.2e}"),
            "four_coord_trace_avg_4_over_5_casimir": _round_clean(cas4_tr_avg, 4),
            "four_coord_op_eig_spread": _round_clean(cas4_spread, 4),
            "trans_corner_err": trans_corner_err,
            "thm15_operator_identity_err": float(f"{thm15_op_id_err:.2e}"),
            "thm15_all_sectors_lb_max_viol": float(f"{all_sec_lb_viol:.2e}"),
            "cg_16F_extremal_zero_modes": total_zero_16f,
            "cg_16F_zero_modes": total_zero_16f,
            "cg_gap_err": float(f"{max_cg_gap_err:.2e}"),
            "cg_full_Vell_spectrum_err": float(f"{max_cg_full_spec_err:.2e}"),
            "edge_fiber_M_eq_n_plus_half_nonzero_pairs": edge_nonzero_pairs,
        })

    # 2c-su4. Exact SU(4) n = 1 full-adjoint 4-direction 16F nullity = 80 (vs 32 in extremal |m_{1,t}| = 3/2 sector!):
    i2_s = np.eye(2, dtype=np.complex128)
    sx2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    sz2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    g4_dirac = [np.kron(sx2, i2_s), np.kron(sy2, i2_s), np.kron(sz2, sx2), np.kron(sz2, sy2)]
    i4_s = np.eye(4, dtype=np.complex128)
    d_su4_u4 = sum(np.kron(gm, np.kron(gm, i4_s) - np.kron(i4_s, gm.T)) for gm in g4_dirac)
    d_su4_herm_err = float(sla.norm(d_su4_u4 - d_su4_u4.conj().T))
    a_su4 = d_su4_u4 @ d_su4_u4
    i64_s = np.eye(64, dtype=np.complex128)
    p_ker_su4 = (8.0 * i64_s - a_su4) @ (16.0 * i64_s - a_su4) @ (24.0 * i64_s - a_su4)
    minpoly_ker_err = float(sla.norm(d_su4_u4 @ p_ker_su4))
    null_u4_poly = int(round(float(np.real(np.trace(p_ker_su4))))) // 3072
    ev_su4_u4 = sla.eigvalsh(0.5 * (d_su4_u4 + d_su4_u4.conj().T))
    null_u4_ed = int(np.sum(np.abs(ev_su4_u4) < 1e-11))
    adj_null_su4_16f = 4 * (null_u4_poly - 4)

    # Oblate rotating fuzzy S^2 (j = 3, N = 7, r_e = 1.0, r_p = 0.4, Omega = 0.7) Krein superradiance
    j_s2 = 3
    n_s2 = 2 * j_s2 + 1
    ms_s2 = np.arange(j_s2, -j_s2 - 1, -1, dtype=np.float64)
    lp_s2 = np.zeros((n_s2, n_s2), dtype=np.complex128)
    for idx_m in range(n_s2 - 1):
        mv = ms_s2[idx_m + 1]
        lp_s2[idx_m, idx_m + 1] = math.sqrt(j_s2 * (j_s2 + 1.0) - mv * (mv + 1.0))
    l1_s2 = 0.5 * (lp_s2 + lp_s2.conj().T)
    l2_s2 = -0.5j * (lp_s2 - lp_s2.conj().T)
    l3_s2 = np.diag(ms_s2).astype(np.complex128)
    id7 = np.eye(n_s2, dtype=np.complex128)
    ad_l1 = np.kron(l1_s2, id7) - np.kron(id7, l1_s2.T)
    ad_l2 = np.kron(l2_s2, id7) - np.kron(id7, l2_s2.T)
    ad_l3 = np.kron(l3_s2, id7) - np.kron(id7, l3_s2.T)
    r_e, r_p, om_s2 = 1.0, 0.4, 0.7
    l_bos_s2 = (r_e * r_e) * (ad_l1 @ ad_l1 + ad_l2 @ ad_l2) + (r_p * r_p) * (ad_l3 @ ad_l3)
    h_krein_s2 = l_bos_s2 - (om_s2 * om_s2) * (ad_l3 @ ad_l3)
    ad_l3_diag = np.real(np.diag(ad_l3))
    oblate_boson_sectors = []
    oblate_krein_max_err = 0.0
    for m_sec in range(1, 2 * j_s2 + 1):
        msk = np.abs(ad_l3_diag - float(m_sec)) < 1e-9
        ev_k = float(np.min(sla.eigvalsh(h_krein_s2[np.ix_(msk, msk)])))
        ev_ex = float(m_sec) * (r_e * r_e - (om_s2 * om_s2 - r_p * r_p) * float(m_sec))
        oblate_krein_max_err = max(oblate_krein_max_err, abs(ev_k - ev_ex))
        oblate_boson_sectors.append({"m": m_sec, "min_krein_eig": _round_clean(ev_k, 6)})
    m_crit_bos = (r_e * r_e) / (om_s2 * om_s2 - r_p * r_p)

    h_yuk_s2 = r_e * np.kron(sx2, ad_l1) + r_e * np.kron(sy2, ad_l2) + r_p * np.kron(sz2, ad_l3)
    j12_s2 = np.kron(np.eye(2), ad_l3) + 0.5 * np.kron(sz2, np.eye(n_s2 * n_s2))
    hyuk_j12_comm_err = float(sla.norm(h_yuk_s2 @ j12_s2 - j12_s2 @ h_yuk_s2))
    mask_15 = np.abs(np.real(np.diag(j12_s2)) - 1.5) < 1e-9
    ev_15 = sla.eigvalsh(h_yuk_s2[np.ix_(mask_15, mask_15)])
    e_yuk_m1 = float(np.min(ev_15[ev_15 > 1e-10]))
    e_rot_m1 = e_yuk_m1 - 1.5 * om_s2
    om_zero_cross_m1 = e_yuk_m1 / 1.5

    checks["fuzzy_s3_n1_to_3_su4_nullity_80_and_oblate_s2_krein"] = int(
        fuzzys3_all_ok == 1
        and d_su4_herm_err < 1e-13
        and minpoly_ker_err < 1e-11
        and null_u4_poly == 24
        and null_u4_ed == 24
        and adj_null_su4_16f == 80
        and oblate_krein_max_err < 1e-12
        and oblate_boson_sectors[2]["min_krein_eig"] > 0.0
        and oblate_boson_sectors[3]["min_krein_eig"] < -1.0
        and hyuk_j12_comm_err < 1e-13
        and abs(e_yuk_m1 - r_p) < 1e-13
        and e_yuk_m1 < om_s2 * 1.5
        and abs(e_rot_m1 - (-0.65)) < 1e-13
        and abs(om_zero_cross_m1 - (4.0 / 15.0)) < 1e-14
    )

    # 2c-alln. All-n (n = 1..5) sparse BFG static -4n tachyon (analytical eigenvector + divergence-free + eigsh)
    #          AND block-diagonalized full-adjoint 16F SU(N) Yukawa nullity formula
    #          4*(n+1)*(n+2)^2*(n+3)//3 - 16 = [80, 304, 784, 1664, 3120] at r = 1.0 AND r = 0.61!
    c_chir_s3 = np.kron(sz2, sz2)
    u_tach_s3 = (g4_dirac[0] + 1.0j * g4_dirac[1]) @ c_chir_s3
    j1_g4 = np.real(np.diag(-0.5j * (g4_dirac[0] @ g4_dirac[1])))
    j2_g4 = np.real(np.diag(-0.5j * (g4_dirac[2] @ g4_dirac[3])))
    alln_s3_rows: list[dict] = []
    alln_s3_ok = 1
    max_analytic_mode_res_s3 = 0.0
    max_eigsh_eig_diff_s3 = 0.0
    expected_b_dims = {1: 64, 2: 400, 3: 1600, 4: 4900, 5: 12544}
    expected_nulls = {1: 80, 2: 304, 3: 784, 4: 1664, 5: 3120}
    for n_s3 in (1, 2, 3, 4, 5):
        states_s3 = list(combinations_with_replacement(range(4), n_s3))
        n_dim_s3 = len(states_s3)
        sts_s3 = [np.bincount(st_t, minlength=4) for st_t in states_s3]
        ind_s3 = {tuple(int(x) for x in t_c): idx_t for idx_t, t_c in enumerate(sts_s3)}

        def _lift_sp(a_m: np.ndarray) -> sp.csr_matrix:
            rows_l: list[int] = []
            cols_l: list[int] = []
            data_l: list[complex] = []
            nz_a, nz_b = np.nonzero(a_m)
            for j_c, t_c in enumerate(sts_s3):
                for a_i, b_i in zip(nz_a, nz_b):
                    if int(t_c[b_i]) > 0:
                        u_c = t_c.copy()
                        u_c[b_i] -= 1
                        u_c[a_i] += 1
                        rows_l.append(ind_s3[tuple(int(x) for x in u_c)])
                        cols_l.append(j_c)
                        data_l.append(math.sqrt(float(t_c[b_i] * u_c[a_i])) * a_m[a_i, b_i])
            return sp.csr_matrix((data_l, (rows_l, cols_l)), shape=(n_dim_s3, n_dim_s3))

        eye_sp_n = sp.eye(n_dim_s3, format="csr")
        d_sp = [sp.kron(_lift_sp(g_m), eye_sp_n, format="csr") - sp.kron(eye_sp_n, _lift_sp(g_m).T, format="csr") for g_m in g4_dirac]
        m_cart = np.array([
            np.real(((d_sp[0] @ d_sp[1] - d_sp[1] @ d_sp[0]) / 4.0j).diagonal()),
            np.real(((d_sp[2] @ d_sp[3] - d_sp[3] @ d_sp[2]) / 4.0j).diagonal()),
        ], dtype=np.float64)
        l_sp = sum(d_m @ d_m for d_m in d_sp)
        b_sp = sp.bmat(
            [[l_sp if i_b == j_b else 2.0 * (a_b @ b_b - b_b @ a_b) for j_b, b_b in enumerate(d_sp)] for i_b, a_b in enumerate(d_sp)],
            format="csr",
        )
        p_phi = np.zeros((n_dim_s3, n_dim_s3), dtype=np.complex128)
        for idx_s, st_t in enumerate(states_s3):
            if all(k_v >= 2 for k_v in st_t):
                rolled_key = tuple(int(x) for x in np.roll(sts_s3[idx_s], -2))
                prod_u = 1.0 + 0.0j
                for k_v in st_t:
                    prod_u *= u_tach_s3[k_v - 2, k_v]
                p_phi[ind_s3[rolled_key], idx_s] = prod_u
        phi_vec = p_phi.ravel()
        phi_vec /= float(np.linalg.norm(phi_vec))
        v_tach = np.array([1.0, 1.0j, 0.0, 0.0], dtype=np.complex128)
        z_tach = np.kron(v_tach, phi_vec)
        z_tach /= float(np.linalg.norm(z_tach))
        eig_res_s3 = float(np.linalg.norm(b_sp @ z_tach + 4.0 * float(n_s3) * z_tach))
        div_vec_s3 = sum(v_tach[i_d] * (d_sp[i_d] @ phi_vec) for i_d in range(4))
        div_res_s3 = float(np.linalg.norm(div_vec_s3))
        v0_det = np.random.default_rng(n_s3).standard_normal(b_sp.shape[0])
        wmin_s3 = float(eigsh(b_sp, k=1, which="SA", return_eigenvectors=0, tol=1e-9, v0=v0_det)[0])

        lab_s3 = np.rint(
            2.0 * (np.tile(m_cart[0], 4) + np.repeat(j1_g4, n_dim_s3 * n_dim_s3))
            + 4.0 * float(n_s3 + 1) * 2.0 * (np.tile(m_cart[1], 4) + np.repeat(j2_g4, n_dim_s3 * n_dim_s3))
        ).astype(np.int64)
        pred_null_s3 = 4 * (n_s3 + 1) * ((n_s3 + 2) ** 2) * (n_s3 + 3) // 3 - 16
        nulls_by_r: dict[str, int] = {}
        block_diag_ok_n = 1
        for r_lbl, r_val in (("r_1p0", 1.0), ("r_0p61", 0.61)):
            h_y_sp = sum(
                sp.kron(g4_dirac[i_h], d_sp[i_h] * (1.0 if i_h < 2 else r_val), format="csr")
                for i_h in range(4)
            ).tocsr()
            ii_nz, jj_nz = h_y_sp.nonzero()
            if not np.all(lab_s3[ii_nz] == lab_s3[jj_nz]):
                block_diag_ok_n = 0
            cnt_z = 0
            for u_lab in np.unique(lab_s3):
                ix_u = np.flatnonzero(lab_s3 == u_lab)
                w_u = np.linalg.eigvalsh(h_y_sp[ix_u, :][:, ix_u].toarray())
                cnt_z += int(np.sum(np.abs(w_u) < 1e-9))
            nulls_by_r[r_lbl] = 4 * cnt_z - 16

        eigsh_diff_s3 = abs(wmin_s3 + 4.0 * float(n_s3))
        max_analytic_mode_res_s3 = max(max_analytic_mode_res_s3, eig_res_s3)
        max_eigsh_eig_diff_s3 = max(max_eigsh_eig_diff_s3, eigsh_diff_s3)
        if not (
            b_sp.shape[0] == expected_b_dims[n_s3]
            and eig_res_s3 <= 5.55e-15
            and div_res_s3 < 1e-13
            and eigsh_diff_s3 < 1e-8
            and block_diag_ok_n == 1
            and pred_null_s3 == expected_nulls[n_s3]
            and nulls_by_r["r_1p0"] == pred_null_s3
            and nulls_by_r["r_0p61"] == pred_null_s3
        ):
            alln_s3_ok = 0
        alln_s3_rows.append({
            "n": n_s3,
            "N_sym_dim": n_dim_s3,
            "B_matrix_dim": int(b_sp.shape[0]),
            "analytic_eigvec_residual": float(f"{eig_res_s3:.2e}"),
            "analytic_mode_residual": float(f"{eig_res_s3:.2e}"),
            "divergence_free_residual": float(f"{div_res_s3:.2e}"),
            "eigsh_min_eig": _round_clean(wmin_s3, 10),
            "eigsh_eigenvalue_diff": float(f"{eigsh_diff_s3:.2e}"),
            "expected_minus_4n": -4 * n_s3,
            "block_diag_exact": block_diag_ok_n,
            "suN_16F_nullity_r1p0": nulls_by_r["r_1p0"],
            "suN_16F_nullity_r2_over_r1_0p61": nulls_by_r["r_0p61"],
            "formula_prediction": pred_null_s3,
        })
    checks["fuzzy_s3_all_n1_to_n5_static_minus4n_and_16f_nullity_formula"] = alln_s3_ok

    # 2c-gauss. Same-plane rotating fuzzy S^3_n (n = 1..4) Gauss-constraint and sourceless static EOM obstruction:
    #           (p, q, omega_1, omega_2) = (1, 0.75, 1, -0.5) => nonvanishing Gauss constraint at A_0 = 0
    #           (norms 8.310385, 20.356203, 38.082969, 62.189227) and sourceless static EOM
    #           (norms 17.0, 41.641326, 77.903787, 127.216351)!
    def _comm_m(a_m: np.ndarray, b_m: np.ndarray) -> np.ndarray:
        return a_m @ b_m - b_m @ a_m

    gauss_eom_rows: list[dict] = []
    gauss_eom_ok = 1
    exp_gauss_norms = {1: 8.31038507, 2: 20.35620299, 3: 38.08296863, 4: 62.18922736}
    exp_force_norms = {1: 17.0, 2: 41.64132563, 3: 77.90378681, 4: 127.21635115}
    p_rot, q_rot, w1_rot, w2_rot = 1.0, 0.75, 1.0, -0.5
    for n_gr in (1, 2, 3, 4):
        lbl_gr = list(combinations_with_replacement(range(4), n_gr))
        pos_gr = {x_t: j_t for j_t, x_t in enumerate(lbl_gr)}
        w_iso = np.zeros((4 ** n_gr, len(lbl_gr)), dtype=np.float64)
        for row_i, word_t in enumerate(product(range(4), repeat=n_gr)):
            w_iso[row_i, pos_gr[tuple(sorted(word_t))]] = 1.0
        w_iso /= np.linalg.norm(w_iso, axis=0)

        def _lift_iso(a_op: np.ndarray) -> np.ndarray:
            tot_b = sum(
                np.kron(np.eye(4 ** k_i, dtype=np.complex128), np.kron(a_op, np.eye(4 ** (n_gr - 1 - k_i), dtype=np.complex128)))
                for k_i in range(n_gr)
            )
            return w_iso.T @ tot_b @ w_iso

        a_gr, b_gr, c_gr, d_gr = (_lift_iso(g_m) for g_m in g4_dirac)
        j1_gr = _comm_m(a_gr, b_gr) / 4.0j
        j2_gr = _comm_m(c_gr, d_gr) / 4.0j
        k_gr = w1_rot * j1_gr + w2_rot * j2_gr
        m_gr = [p_rot * a_gr, p_rot * b_gr, q_rot * c_gr, q_rot * d_gr]
        v_gr = [-1.0j * _comm_m(k_gr, f_m) for f_m in m_gr]
        constr_gr = sum(_comm_m(f_m, t_m) for f_m, t_m in zip(m_gr, v_gr))
        exp_constr_gr = 8.0j * (w1_rot * p_rot * p_rot * j1_gr + w2_rot * q_rot * q_rot * j2_gr)
        force_gr = sum(_comm_m(f_m, _comm_m(f_m, m_gr[0])) for f_m in m_gr)
        exp_force_gr = 4.0 * (p_rot * p_rot + 2.0 * q_rot * q_rot) * m_gr[0]
        err_c_gr = float(np.linalg.norm(constr_gr - exp_constr_gr))
        err_f_gr = float(np.linalg.norm(force_gr - exp_force_gr))
        nrm_c_gr = float(np.linalg.norm(constr_gr))
        nrm_f_gr = float(np.linalg.norm(force_gr))
        if not (
            err_c_gr < 1e-11
            and err_f_gr < 1e-10
            and abs(nrm_c_gr - exp_gauss_norms[n_gr]) < 1e-6
            and abs(nrm_f_gr - exp_force_norms[n_gr]) < 1e-6
            and nrm_c_gr > 1.0
            and nrm_f_gr > 1.0
        ):
            gauss_eom_ok = 0
        gauss_eom_rows.append({
            "n": n_gr,
            "N_sym_dim": len(lbl_gr),
            "gauss_norm_A0_eq_0": _round_clean(nrm_c_gr, 6),
            "gauss_identity_err": float(f"{err_c_gr:.2e}"),
            "static_eom_force_norm": _round_clean(nrm_f_gr, 6),
            "static_eom_identity_err": float(f"{err_f_gr:.2e}"),
        })
    checks["same_plane_rotating_fuzzys3_gauss_constraint_and_static_eom_obstruction"] = gauss_eom_ok

    # 2c-bfg. Anisotropic static BFG floor lambda_min(B_r) = -4 n p^2 and multiplicity dichotomy across n = 1..5:
    #         Exact arbitrary-precision integer Schur elimination for n = 1..3 + numerical eigvalsh for n = 4..5
    #         over q/p in {1, 9/10, 3/5, 1/5, 1/20}: mult = (n+2)^2 at p=q vs mult = 2 at p>q!
    x_bfg = np.array([[0, 1], [1, 0]], dtype=np.int64)
    z_bfg = np.diag(np.array([1, -1], dtype=np.int64))
    f_bfg = x_bfg @ z_bfg
    e_bfg = np.eye(2, dtype=np.int64)
    g_bfg_int = [np.kron(x_bfg, e_bfg), np.kron(f_bfg, e_bfg), np.kron(z_bfg, x_bfg), np.kron(z_bfg, f_bfg)]
    w_symp_bfg = np.kron(f_bfg, x_bfg)
    bfg_symp_ok = int(all(not np.any(m_g.T @ w_symp_bfg + w_symp_bfg @ m_g) for m_g in g_bfg_int))

    def _psd_nullity_int(m_int: np.ndarray) -> tuple[int, int]:
        rows_p = [{int(jj): int(row_v[jj]) for jj in np.flatnonzero(row_v)} for row_v in m_int]
        cnt_null = 0
        rem_idx = set(range(len(rows_p)))
        psd_ok_loc = 1
        while rem_idx:
            k_p = min(rem_idx, key=lambda ii: len(rows_p[ii]))
            rem_idx.remove(k_p)
            piv_row = rows_p[k_p]
            a_piv = piv_row.pop(k_p, 0)
            if a_piv == 0:
                if len(piv_row) != 0 or any(k_p in rows_p[ii] for ii in rem_idx):
                    psd_ok_loc = 0
                    break
                cnt_null += 1
                continue
            if a_piv < 0:
                psd_ok_loc = 0
                break
            for j_r in piv_row:
                v_r = rows_p[j_r]
                b_piv = v_r.pop(k_p)
                g_ab = math.gcd(a_piv, b_piv)
                aa_p, bb_p = a_piv // g_ab, b_piv // g_ab
                if aa_p != 1:
                    v_r = {ii: val * aa_p for ii, val in v_r.items()}
                for ii, x_v in piv_row.items():
                    y_v = v_r.get(ii, 0) - x_v * bb_p
                    if y_v != 0:
                        v_r[ii] = y_v
                    elif ii in v_r:
                        del v_r[ii]
                if len(v_r) > 0:
                    g_row = math.gcd(*v_r.values())
                    if g_row > 1:
                        v_r = {ii: val // g_row for ii, val in v_r.items()}
                rows_p[j_r] = v_r
        return cnt_null, psd_ok_loc

    bfg_aniso_rows: list[dict] = []
    bfg_aniso_ok = bfg_symp_ok
    for n_bf in range(1, 6):
        exact_flag = int(n_bf <= 3)
        states_bf = list(combinations_with_replacement(range(4), n_bf))
        dim_bf = len(states_bf)
        loc_bf = {a_s: i_s for i_s, a_s in enumerate(states_bf)}

        def _rep_bf(m_g: np.ndarray) -> sp.csr_matrix:
            out_r = np.zeros((dim_bf, dim_bf), dtype=np.int64)
            for a_i, b_i in product(range(4), repeat=2):
                if int(m_g[a_i, b_i]) != 0:
                    for j_s, st_s in enumerate(states_bf):
                        cnt_b = st_s.count(b_i)
                        if cnt_b > 0:
                            u_lst = list(st_s)
                            u_lst[u_lst.index(b_i)] = a_i
                            out_r[loc_bf[tuple(sorted(u_lst))], j_s] += cnt_b * int(m_g[a_i, b_i])
            return sp.csr_matrix(out_r)

        eye_bf = sp.eye(dim_bf, dtype=np.int64, format="csr")
        d_bf = [sp.kron(a_r, eye_bf, format="csr") + sp.kron(eye_bf, a_r, format="csr") for a_r in map(_rep_bf, g_bfg_int)]
        m1_bf, m2_bf = [(d_bf[ii] @ d_bf[ii + 1] - d_bf[ii + 1] @ d_bf[ii]).diagonal() // 4 for ii in (0, 2)]
        dc_bf = [d_bf[0] - d_bf[1], d_bf[0] + d_bf[1], d_bf[2] - d_bf[3], d_bf[2] + d_bf[3]]
        w1_bf, w2_bf = [
            np.tile(m_v, 4) + np.repeat(s_v, dim_bf * dim_bf)
            for m_v, s_v in ((m1_bf, [1, -1, 0, 0]), (m2_bf, [0, 0, 1, -1]))
        ]
        met_bf = np.array(
            [int(math.prod(math.factorial(st_s.count(ii)) for ii in range(4))) for st_s in states_bf],
            dtype=np.int64,
        )
        met_bf = np.tile(np.kron(met_bf, met_bf), 4)
        for den_b, num_b in ((1, 1), (10, 9), (5, 3), (5, 1), (20, 1)):
            d3_bf = [den_b * dc_bf[0], den_b * dc_bf[1], num_b * dc_bf[2], num_b * dc_bf[3]]
            l_bf = (den_b * den_b) * (d_bf[0] @ d_bf[0] - d_bf[1] @ d_bf[1]) + (num_b * num_b) * (
                d_bf[2] @ d_bf[2] - d_bf[3] @ d_bf[3]
            )
            b_bf = sp.bmat(
                [
                    [(a_v @ b_v - b_v @ a_v) + (l_bf if ii == jj else 0) for jj, b_v in enumerate(d3_bf)]
                    for ii, a_v in enumerate([d3_bf[kk ^ 1] for kk in range(4)])
                ],
                format="csr",
            )
            bx_nz, by_nz = b_bf.nonzero()
            if not (np.all(w1_bf[bx_nz] == w1_bf[by_nz]) and np.all(w2_bf[bx_nz] == w2_bf[by_nz])):
                bfg_aniso_ok = 0
            null_bf = 0
            tot_bf = 0
            for a_w, b_w in sorted(set(zip(w1_bf.tolist(), w2_bf.tolist()))):
                if a_w < 0 or b_w < 0:
                    continue
                ix_w = np.flatnonzero((w1_bf == a_w) & (w2_bf == b_w))
                m_blk = b_bf[ix_w, :][:, ix_w].toarray()
                if not np.array_equal(met_bf[ix_w, None] * m_blk, met_bf[None, ix_w] * m_blk.T):
                    bfg_aniso_ok = 0
                m_blk[np.diag_indices(len(ix_w))] += 4 * n_bf * (den_b ** 2)
                mult_w = (1 if a_w == 0 else 2) * (1 if b_w == 0 else 2)
                tot_bf += len(ix_w) * mult_w
                if exact_flag == 1:
                    n_loc, ok_loc = _psd_nullity_int(m_blk)
                    if ok_loc != 1:
                        bfg_aniso_ok = 0
                    null_bf += n_loc * mult_w
                else:
                    wts_b = np.sqrt(met_bf[ix_w].astype(np.float64))
                    sym_b = (m_blk.astype(np.float64) * wts_b[:, None]) / wts_b[None, :] / float(den_b ** 2)
                    ev_b = np.linalg.eigvalsh(sym_b)
                    if float(ev_b[0]) <= -1e-8:
                        bfg_aniso_ok = 0
                    null_bf += int(np.sum(np.abs(ev_b) < 1e-8)) * mult_w
            exp_mult_bf = ((n_bf + 2) ** 2) if num_b == den_b else 2
            if not (tot_bf == 4 * dim_bf * dim_bf and null_bf == exp_mult_bf):
                bfg_aniso_ok = 0
            bfg_aniso_rows.append({
                "n": n_bf,
                "method": "exact_integer_schur" if exact_flag == 1 else "numeric_eigvalsh",
                "dim": tot_bf,
                "q_over_p": f"{num_b}/{den_b}",
                "floor_lambda_min": -4 * n_bf,
                "multiplicity": null_bf,
                "expected_multiplicity": exp_mult_bf,
            })
    checks["fuzzy_s3_all_n1_to_n5_anisotropic_static_bfg_minus4np2_and_multiplicity_dichotomy"] = bfg_aniso_ok

    # 2c-exact. Zero exceptional positive ratios across n = 1..5 via 50 exact constant-sign integer minor polynomials:
    #           Certifies dim ker H_{16F}(r_1, r_2) = (4/3)(n+1)(n+2)^2(n+3) - 16 for EVERY r_2/r_1 > 0!
    omitted_minors: dict[tuple[int, int, int], tuple[list[int], list[int]]] = {
        (1, 1, 1): ([1, 4], [1]),
        (1, 3, 1): ([1], []),
        (2, 1, 1): ([1, 6, 9, 17], [2, 11]),
        (2, 3, 1): ([2, 9], [6]),
        (2, 3, 3): ([1, 5, 6], []),
        (2, 5, 1): ([2], []),
        (2, 5, 3): ([1], []),
        (3, 1, 1): ([1, 17, 18, 21, 42, 45], [6, 12, 27, 37]),
        (3, 3, 1): ([9, 10, 26, 31], [22, 25]),
        (3, 3, 3): ([6, 7, 10, 22, 23], [14]),
        (3, 5, 1): ([3, 14], [11]),
        (3, 5, 3): ([2, 10, 11], []),
        (3, 5, 5): ([1, 5, 6], []),
        (3, 7, 1): ([3], []),
        (3, 7, 3): ([2], []),
        (3, 7, 5): ([1], []),
        (4, 1, 1): ([1, 5, 18, 41, 42, 45, 75, 77, 98], [14, 19, 60, 81, 82, 86]),
        (4, 3, 1): ([2, 27, 28, 33, 54, 75], [44, 47, 56, 61]),
        (4, 3, 3): ([5, 6, 20, 21, 24, 36, 60, 61], [16, 17]),
        (4, 5, 1): ([14, 29, 30, 45], [23, 33]),
        (4, 5, 3): ([8, 10, 12, 36, 37], [25]),
        (4, 5, 5): ([6, 7, 10, 12, 23, 24], []),
        (4, 7, 1): ([4, 19], [14]),
        (4, 7, 3): ([3, 15, 16], []),
        (4, 7, 5): ([2, 10, 11], []),
        (4, 7, 7): ([1, 5, 6], []),
        (4, 9, 1): ([4], []),
        (4, 9, 3): ([3], []),
        (4, 9, 5): ([2], []),
        (4, 9, 7): ([1], []),
        (5, 1, 1): ([9, 16, 39, 55, 81, 83, 85, 96, 126, 181, 184, 186], [29, 40, 64, 69, 78, 111, 122, 131, 132]),
        (5, 3, 1): ([2, 32, 43, 61, 62, 67, 115, 118, 153], [94, 97, 99, 117, 124, 125]),
        (5, 3, 3): ([6, 10, 47, 48, 49, 52, 64, 90, 94, 129, 130], [15, 101, 106, 112]),
        (5, 5, 1): ([3, 37, 38, 45, 94, 105], [57, 77, 89, 97]),
        (5, 5, 3): ([9, 30, 32, 36, 56, 62, 90, 91], [65, 70]),
        (5, 5, 5): ([1, 20, 21, 24, 26, 37, 65, 66, 67], [18]),
        (5, 7, 1): ([18, 34, 38, 59], [31, 42]),
        (5, 7, 3): ([0, 14, 17, 50, 51], [36]),
        (5, 7, 5): ([10, 12, 16, 20, 37, 38], []),
        (5, 7, 7): ([6, 7, 10, 23, 24, 25], []),
        (5, 9, 1): ([5, 24], [19]),
        (5, 9, 3): ([4, 8, 20], []),
        (5, 9, 5): ([3, 6, 15], []),
        (5, 9, 7): ([2, 10, 11], []),
        (5, 9, 9): ([1, 5, 6], []),
        (5, 11, 1): ([5], []),
        (5, 11, 3): ([4], []),
        (5, 11, 5): ([3], []),
        (5, 11, 7): ([2], []),
        (5, 11, 9): ([1], []),
    }

    exact_minor_div_ok = 1

    def _det_exact_int_sparse(a_in: np.ndarray) -> int:
        nonlocal exact_minor_div_ok
        rows_d = [{int(jj): int(row_v[jj]) for jj in np.flatnonzero(row_v)} for row_v in a_in]
        num_d, den_d = 1, 1
        n_d = len(rows_d)
        for k_d in range(n_d):
            if k_d not in rows_d[k_d]:
                q_d = next((z_d for z_d in range(k_d + 1, n_d) if k_d in rows_d[z_d]), None)
                if q_d is None:
                    return 0
                rows_d[k_d], rows_d[q_d] = rows_d[q_d], rows_d[k_d]
                num_d = -num_d
            p_row = rows_d[k_d]
            a_piv = p_row.pop(k_d)
            num_d *= a_piv
            for j_d in range(k_d + 1, n_d):
                v_row = rows_d[j_d]
                if k_d not in v_row:
                    continue
                b_piv = v_row.pop(k_d)
                g_ab = math.gcd(a_piv, b_piv)
                aa_d, bb_d = a_piv // g_ab, b_piv // g_ab
                if aa_d != 1:
                    v_row = {ii: val * aa_d for ii, val in v_row.items()}
                for ii, x_v in p_row.items():
                    nv = v_row.get(ii, 0) - x_v * bb_d
                    if nv != 0:
                        v_row[ii] = nv
                    elif ii in v_row:
                        del v_row[ii]
                den_d *= aa_d
                if len(v_row) > 0:
                    gc_v = math.gcd(*v_row.values())
                    if gc_v > 1:
                        v_row = {ii: val // gc_v for ii, val in v_row.items()}
                        num_d *= gc_v
                rows_d[j_d] = v_row
        if (num_d % den_d) != 0:
            exact_minor_div_ok = 0
        return num_d // den_d

    def _interp_forward_diff(ys_in: list[int]) -> list[int]:
        nonlocal exact_minor_div_ok
        ys_cur = ys_in[:]
        c_out = [0] * len(ys_cur)
        p_cur = [1]
        for k_i in range(len(c_out)):
            fk = math.factorial(k_i)
            if (ys_cur[0] % fk) != 0:
                exact_minor_div_ok = 0
            q_i = ys_cur[0] // fk
            for j_i, h_i in enumerate(p_cur):
                c_out[j_i] += q_i * h_i
            p_cur = [u_i - k_i * v_i for u_i, v_i in zip([0] + p_cur, p_cur + [0])]
            ys_cur = [z_i - y_i for y_i, z_i in zip(ys_cur, ys_cur[1:])]
        return c_out

    def _sparse_order_minors(u_m: np.ndarray, v_m: np.ndarray) -> tuple[list[int], list[int]]:
        p_ord = 1000003
        w_m = (u_m + v_m) % p_ord
        rows_o: list[int] = []
        cols_o: list[int] = []
        r_idx = np.arange(w_m.shape[0])
        c_idx = np.arange(w_m.shape[1])
        while np.any(w_m):
            a_nz, b_nz = w_m.nonzero()
            wt = (np.count_nonzero(w_m, axis=0)[b_nz] - 1) * (np.count_nonzero(w_m, axis=1)[a_nz] - 1)
            k_min = int(np.argmin(wt))
            ii, jj = int(a_nz[k_min]), int(b_nz[k_min])
            rows_o.append(int(r_idx[ii]))
            cols_o.append(int(c_idx[jj]))
            w_m = (w_m - np.outer((w_m[:, jj] * pow(int(w_m[ii, jj]), -1, p_ord)) % p_ord, w_m[ii, :])) % p_ord
            r_idx = np.delete(r_idx, ii)
            c_idx = np.delete(c_idx, jj)
            w_m = np.delete(np.delete(w_m, ii, axis=0), jj, axis=1)
        return rows_o + [int(v) for v in r_idx], cols_o + [int(v) for v in c_idx]

    exact_minor_rows: list[dict] = []
    exact_minor_all_ok = bfg_symp_ok
    total_minor_blocks = 0
    max_minor_size_all = 0
    max_minor_deg_all = 0
    exp_exact_stats = {
        1: (2, 3, 1, 40, 80),
        2: (5, 14, 5, 320, 304),
        3: (9, 40, 15, 1400, 784),
        4: (14, 90, 35, 4480, 1664),
        5: (20, 175, 73, 11760, 3120),
    }
    for n_ex in range(1, 6):
        states_ex = list(combinations_with_replacement(range(4), n_ex))
        dim_ex = len(states_ex)
        loc_ex = {a_s: i_s for i_s, a_s in enumerate(states_ex)}

        def _rep_ex(m_g: np.ndarray) -> sp.csr_matrix:
            out_r = np.zeros((dim_ex, dim_ex), dtype=np.int64)
            for a_i, b_i in product(range(4), repeat=2):
                if int(m_g[a_i, b_i]) != 0:
                    for j_s, st_s in enumerate(states_ex):
                        cnt_b = st_s.count(b_i)
                        if cnt_b > 0:
                            u_lst = list(st_s)
                            u_lst[u_lst.index(b_i)] = a_i
                            out_r[loc_ex[tuple(sorted(u_lst))], j_s] += cnt_b * int(m_g[a_i, b_i])
            return sp.csr_matrix(out_r)

        eye_ex = sp.eye(dim_ex, dtype=np.int64, format="csr")
        d_ex = [sp.kron(a_r, eye_ex, format="csr") + sp.kron(eye_ex, a_r, format="csr") for a_r in map(_rep_ex, g_bfg_int)]
        a_pen, b_pen = [
            sp.kron(g_bfg_int[ii], d_ex[ii], format="csr") - sp.kron(g_bfg_int[ii + 1], d_ex[ii + 1], format="csr")
            for ii in (0, 2)
        ]
        if not all(np.all(k_m.data % 2 == 0) for k_m in (a_pen, b_pen)):
            exact_minor_all_ok = 0
        m1_ex, m2_ex = [(-(d_ex[ii] @ d_ex[ii + 1] - d_ex[ii + 1] @ d_ex[ii])).diagonal() // 2 for ii in (0, 2)]
        s1_ex, s2_ex = [-(g_bfg_int[ii] @ g_bfg_int[ii + 1]).diagonal() for ii in (0, 2)]
        w1_ex, w2_ex = [
            np.tile(m_v, 4) + np.repeat(s_v, dim_ex * dim_ex)
            for m_v, s_v in ((m1_ex, s1_ex), (m2_ex, s2_ex))
        ]
        for v_pen in (a_pen, b_pen):
            rr_p, cc_p = v_pen.nonzero()
            if not (np.all(w1_ex[rr_p] == w1_ex[cc_p]) and np.all(w2_ex[rr_p] == w2_ex[cc_p])):
                exact_minor_all_ok = 0
        tot_ex = 0
        rank_ex = 0
        blocks_ex = 0
        largest_ex = 0
        degree_ex = 0
        s12_rep = np.repeat(s1_ex * s2_ex, dim_ex * dim_ex)
        for a_w in range(1, 2 * n_ex + 2, 2):
            for b_w in range(1, a_w + 1, 2):
                j_w = np.flatnonzero((w1_ex == a_w) & (w2_ex == b_w))
                k_w = j_w[s12_rep[j_w] == 1]
                l_w = j_w[s12_rep[j_w] == -1]
                u_blk = a_pen[k_w, :][:, l_w].toarray() // 2
                v_blk = b_pen[k_w, :][:, l_w].toarray() // 2
                k_grp = k_w < 2 * dim_ex * dim_ex
                l_grp = l_w < 2 * dim_ex * dim_ex
                mul_w = 4 if a_w == b_w else 8
                tot_ex += (u_blk.shape[0] + u_blk.shape[1]) * mul_w
                if min(u_blk.shape) == 0:
                    continue
                if np.any(u_blk * (k_grp[:, None] == l_grp)) or np.any(v_blk * (k_grp[:, None] != l_grp)):
                    exact_minor_all_ok = 0
                drop1, drop2 = omitted_minors[(n_ex, a_w, b_w)]
                ii_keep = np.delete(np.arange(u_blk.shape[0]), drop1)
                jj_keep = np.delete(np.arange(u_blk.shape[1]), drop2)
                if not (len(ii_keep) == len(jj_keep) and len(ii_keep) > 0):
                    exact_minor_all_ok = 0
                    continue
                r_sub = u_blk[ii_keep, :][:, jj_keep]
                t_sub = v_blk[ii_keep, :][:, jj_keep]
                g_sub = k_grp[ii_keep]
                v_sub = t_sub.copy()
                v_sub[~g_sub] = 0
                c_sub = r_sub + t_sub - v_sub
                deg_ub = min(int(np.count_nonzero(g_sub)), int(np.count_nonzero(v_sub.any(axis=0))))
                rr_ord, cc_ord = _sparse_order_minors(r_sub, t_sub)
                c_ord = c_sub[rr_ord, :][:, cc_ord]
                v_ord = v_sub[rr_ord, :][:, cc_ord]
                coeffs_p = _interp_forward_diff([_det_exact_int_sparse(c_ord + j_v * v_ord) for j_v in range(deg_ub + 1)])
                alt_chk = sum(h_v * ((-1) ** j_v) for j_v, h_v in enumerate(coeffs_p))
                if alt_chk != _det_exact_int_sparse(c_ord - v_ord):
                    exact_minor_all_ok = 0
                if not (any(coeffs_p) and (min(coeffs_p) >= 0 or max(coeffs_p) <= 0)):
                    exact_minor_all_ok = 0
                largest_ex = max(largest_ex, int(len(ii_keep)))
                degree_ex = max(degree_ex, max(d_i for d_i, h_v in enumerate(coeffs_p) if h_v != 0))
                rank_ex += 2 * int(len(ii_keep)) * mul_w
                blocks_ex += 1
        total_minor_blocks += blocks_ex
        max_minor_size_all = max(max_minor_size_all, largest_ex)
        max_minor_deg_all = max(max_minor_deg_all, degree_ex)
        n_sym_ex = (n_ex + 1) * (n_ex + 2) * (n_ex + 3) // 6
        upper_16f = 4 * (tot_ex - rank_ex) - 16
        lower_16f = 4 * (n_ex + 1) * ((n_ex + 2) ** 2) * (n_ex + 3) // 3 - 16
        exp_b, exp_l, exp_d, exp_r4, exp_null = exp_exact_stats[n_ex]
        if not (
            tot_ex == 4 * n_sym_ex * n_sym_ex
            and upper_16f == lower_16f
            and (blocks_ex, largest_ex, degree_ex, rank_ex, upper_16f) == (exp_b, exp_l, exp_d, exp_r4, exp_null)
        ):
            exact_minor_all_ok = 0
        exact_minor_rows.append({
            "n": n_ex,
            "N_sym_dim": n_sym_ex,
            "minor_blocks": blocks_ex,
            "largest_minor_dim": largest_ex,
            "max_poly_degree": degree_ex,
            "rank_4F_U_N_lb": rank_ex,
            "nullity_16F_SU_N_exact_all_pos_ratios": upper_16f,
        })
    checks["fuzzy_s3_n1_to_n5_zero_exceptional_ratio_exact_integer_minor_polynomials"] = int(
        exact_minor_all_ok == 1
        and exact_minor_div_ok == 1
        and total_minor_blocks == 50
        and max_minor_size_all == 175
        and max_minor_deg_all == 73
    )

    # 2d. Pure fuzzy S^2_N Connes spectral distance d_N -> pi with sqrt(N)(pi - d_N) -> -2 zeta(1/2) = 2.920709
    connes_rows = []
    for n_c in (16, 64, 256, 1024):
        d_n = sum(1.0 / math.sqrt(float((k + 1) * (n_c - 1 - k))) for k in range(n_c - 1))
        def_n = math.sqrt(float(n_c)) * (math.pi - d_n)
        connes_rows.append({"N": n_c, "d_N": _round_clean(d_n, 6), "sqrtN_pi_minus_dN": _round_clean(def_n, 5)})

    # 2f. Actual Spin(4) Jordan-Schwinger Berezin-Toeplitz coherent states on Sym^n(C^4) (n = 1..6),
    #     aligned to the manuscript's real-part definition sigma_n(A) = Re <psi_n, A psi_n> and
    #     Appendix C.4 spinor L = (e_1, q^dag e_1)/sqrt(2), while ALSO recording complex-expectation
    #     contrasts on L and swapped R = (q e_1, e_1)/sqrt(2), GUE folding control, and rank-2 counterexample!
    z2_c = np.zeros((2, 2), dtype=np.complex128)
    i2_c = np.eye(2, dtype=np.complex128)
    e_quat = [i2_c, 1.0j * sx2, 1.0j * sy2, 1.0j * sz2]
    gam_bt = [np.block([[z2_c, em], [em.conj().T, z2_c]]) for em in e_quat]
    gam5_bt = np.block([[i2_c, z2_c], [z2_c, -i2_c]])
    s3_pts = []
    for m_idx in range(12):
        eta = 0.37 * m_idx + 0.21
        xi1 = 0.61 * m_idx + 0.19
        xi2 = 0.83 * m_idx + 0.41
        s3_pts.append(np.array([
            math.cos(eta) * math.cos(xi1),
            math.cos(eta) * math.sin(xi1),
            math.sin(eta) * math.cos(xi2),
            math.sin(eta) * math.sin(xi2),
        ], dtype=np.float64))

    def _spinor_L(om_v: np.ndarray) -> np.ndarray:
        return np.array([1.0 + 0.0j, 0.0 + 0.0j, om_v[0] - 1.0j * om_v[3], om_v[2] - 1.0j * om_v[1]], dtype=np.complex128) / math.sqrt(2.0)

    def _spinor_R(om_v: np.ndarray) -> np.ndarray:
        return np.array([om_v[0] + 1.0j * om_v[3], -om_v[2] + 1.0j * om_v[1], 1.0 + 0.0j, 0.0 + 0.0j], dtype=np.complex128) / math.sqrt(2.0)

    def _sym_n_cs(psi1_v: np.ndarray, sts_list: list[tuple[int, int, int, int]], fact_val: int) -> np.ndarray:
        vec = np.zeros(len(sts_list), dtype=np.complex128)
        for ii_s, (k0, k1, k2, k3) in enumerate(sts_list):
            if (k0 > 0 and abs(psi1_v[0]) == 0.0) or (k1 > 0 and abs(psi1_v[1]) == 0.0) or (k2 > 0 and abs(psi1_v[2]) == 0.0) or (k3 > 0 and abs(psi1_v[3]) == 0.0):
                continue
            mlt = math.sqrt(
                fact_val / float(math.factorial(k0) * math.factorial(k1) * math.factorial(k2) * math.factorial(k3))
            )
            vec[ii_s] = mlt * (psi1_v[0] ** k0) * (psi1_v[1] ** k1) * (psi1_v[2] ** k2) * (psi1_v[3] ** k3)
        return vec

    bt_rows = []
    max_sym_err = 0.0
    max_eq_err = 0.0
    bt_real_exact_ok = 1
    bt_contrasts_ok = 1
    for n_bt in (1, 2, 3, 4, 5, 6):
        sts_bt = []
        for k0 in range(n_bt + 1):
            for k1 in range(n_bt - k0 + 1):
                for k2 in range(n_bt - k0 - k1 + 1):
                    sts_bt.append((k0, k1, k2, n_bt - k0 - k1 - k2))
        imap_bt = {st: ii for ii, st in enumerate(sts_bt)}
        d_bt = len(sts_bt)

        def _js_lift(m4: np.ndarray) -> np.ndarray:
            op = np.zeros((d_bt, d_bt), dtype=np.complex128)
            for col, st in enumerate(sts_bt):
                for b_i in range(4):
                    if st[b_i] == 0:
                        continue
                    for a_i in range(4):
                        cf = m4[a_i, b_i]
                        if abs(cf) < 1e-15:
                            continue
                        lst = list(st)
                        vb = lst[b_i]
                        lst[b_i] -= 1
                        lst[a_i] += 1
                        va = lst[a_i]
                        op[imap_bt[(lst[0], lst[1], lst[2], lst[3])], col] += cf * math.sqrt(float(vb * va))
            return op

        x_bt = [_js_lift(gm) / float(n_bt) for gm in gam_bt]
        g5_bt = _js_lift(gam5_bt)
        x5_bt = g5_bt / float(n_bt)
        x0x1_bt = x_bt[0] @ x_bt[1]
        a_fam_bt = (float(n_bt) * np.eye(d_bt, dtype=np.complex128) - (g5_bt @ g5_bt)) / float(n_bt * n_bt)
        a_fam_bt_sq = a_fam_bt @ a_fam_bt
        a_fam_norm_err = abs(float(sla.svdvals(a_fam_bt)[0]) - (1.0 - 1.0 / float(n_bt)))
        a_fam_sig_max = 0.0
        a_fam_sig2_err = 0.0
        exp_sig2_n = (2.0 * float(n_bt - 1)) / float(n_bt ** 3)
        fact_n = math.factorial(n_bt)
        star_re_L_n = 0.0
        star_cx_L_n = 0.0
        star_cx_R_n = 0.0
        for om in s3_pts:
            cs_L = _sym_n_cs(_spinor_L(om), sts_bt, fact_n)
            cs_R = _sym_n_cs(_spinor_R(om), sts_bt, fact_n)
            for mu in range(4):
                sig_mu = float(np.real(np.vdot(cs_L, x_bt[mu] @ cs_L)))
                max_sym_err = max(max_sym_err, abs(sig_mu - float(om[mu])))
            max_eq_err = max(max_eq_err, abs(float(np.real(np.vdot(cs_L, x5_bt @ cs_L)))))
            z_L = complex(np.vdot(cs_L, x0x1_bt @ cs_L)) - float(om[0] * om[1])
            z_R = complex(np.vdot(cs_R, x0x1_bt @ cs_R)) - float(om[0] * om[1])
            star_re_L_n = max(star_re_L_n, abs(z_L.real))
            star_cx_L_n = max(star_cx_L_n, abs(z_L))
            star_cx_R_n = max(star_cx_R_n, abs(z_R))
            if n_bt >= 2:
                a_fam_sig_max = max(a_fam_sig_max, abs(complex(np.vdot(cs_L, a_fam_bt @ cs_L))))
                a_fam_sig2_err = max(
                    a_fam_sig2_err,
                    abs(float(np.real(np.vdot(cs_L, a_fam_bt_sq @ cs_L))) - exp_sig2_n),
                )
        ub_half_n = 0.5 / float(n_bt)
        if not (abs(star_re_L_n - 0.39685331 / float(n_bt)) < 1e-6 and star_re_L_n <= ub_half_n):
            bt_real_exact_ok = 0
        if not (
            abs(star_cx_L_n - 0.54248411 / float(n_bt)) < 1e-6
            and abs(star_cx_R_n - 0.56270563 / float(n_bt)) < 1e-6
            and star_cx_L_n > ub_half_n
            and star_cx_R_n > ub_half_n
        ):
            bt_contrasts_ok = 0
        row_bt = {
            "n": n_bt,
            "dim": d_bt,
            "star_product_err": _round_clean(star_re_L_n, 8),
            "star_product_real_part_L_err": _round_clean(star_re_L_n, 8),
            "upper_bound_1_over_2n": _round_clean(ub_half_n, 8),
            "star_product_complex_L_contrast": _round_clean(star_cx_L_n, 8),
            "star_product_complex_R_contrast": _round_clean(star_cx_R_n, 8),
        }
        if n_bt >= 2:
            row_bt["A_n_sigma_max_err"] = float(f"{a_fam_sig_max:.2e}")
            row_bt["A_n_sq_sigma_err"] = float(f"{a_fam_sig2_err:.2e}")
            row_bt["A_n_op_norm_err"] = float(f"{a_fam_norm_err:.2e}")
        bt_rows.append(row_bt)
    bt_slope = float(np.polyfit(np.log([r["n"] for r in bt_rows]), np.log([r["star_product_real_part_L_err"] for r in bt_rows]), 1)[0])

    # Theorem 16 all-n Berezin non-uniqueness family A_n = (n I - G_5^2) / n^2 exact Fraction check (n = 2,3,4,5,10)
    ber_all_n_rows: list[dict] = []
    ber_all_n_ok = 1
    for n_f in (2, 3, 4, 5, 10):
        sig_a_q = Fraction(0, 1)
        sig_a2_q = Fraction(0, 1)
        max_abs_q = Fraction(0, 1)
        for k_f in range(n_f + 1):
            w_q = Fraction(math.comb(n_f, k_f), 1 << n_f)
            g5_e = n_f - 2 * k_f
            a_e = Fraction(n_f - g5_e * g5_e, n_f * n_f)
            sig_a_q += w_q * a_e
            sig_a2_q += w_q * a_e * a_e
            if abs(a_e) > max_abs_q:
                max_abs_q = abs(a_e)
        exp_sig2_q = Fraction(2 * (n_f - 1), n_f ** 3)
        exp_norm_q = Fraction(n_f - 1, n_f)
        if not (sig_a_q == Fraction(0, 1) and sig_a2_q == exp_sig2_q and sig_a2_q > 0 and max_abs_q == exp_norm_q):
            ber_all_n_ok = 0
        ber_all_n_rows.append({
            "n": n_f,
            "sigma_n_An_exact": str(sig_a_q),
            "sigma_n_An_sq_exact": f"{sig_a2_q.numerator}/{sig_a2_q.denominator}",
            "sigma_n_An_sq_float": _round_clean(float(sig_a2_q), 8),
            "op_norm_An_exact": f"{max_abs_q.numerator}/{max_abs_q.denominator}",
            "op_norm_An_float": _round_clean(float(max_abs_q), 8),
        })
    bt_mat_family_ok = int(
        all(
            r["A_n_sigma_max_err"] < 1e-13
            and r["A_n_sq_sigma_err"] < 1e-13
            and r["A_n_op_norm_err"] < 1e-13
            for r in bt_rows
            if r["n"] >= 2
        )
    )

    # Berezin rank-2 counterexample on n = 1 Spin(4) coherent-state embedding L = (e_1, q^dag e_1)/sqrt(2):
    v_perp_bt = np.array([0.0, 1.0, 0.0, 0.0], dtype=np.complex128)
    w_x0_bt = np.array([1.0, 0.0, 1.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    a_ber_ce = np.outer(v_perp_bt, w_x0_bt.conj()) + np.outer(w_x0_bt, v_perp_bt.conj())
    a_ber_norm = float(sla.svdvals(a_ber_ce)[0])
    a_ber_rank = int(np.sum(sla.svdvals(a_ber_ce) > 1e-12))
    max_sig1_a_s3 = 0.0
    max_vperp_orth_err = 0.0
    for om in [np.array([1.0, 0.0, 0.0, 0.0])] + s3_pts:
        psi1_c = _spinor_L(om)
        max_vperp_orth_err = max(max_vperp_orth_err, abs(complex(np.vdot(v_perp_bt, psi1_c))))
        max_sig1_a_s3 = max(max_sig1_a_s3, abs(complex(np.vdot(psi1_c, a_ber_ce @ psi1_c))))
    sig1_a2_x0 = float(np.real(np.vdot(w_x0_bt, (a_ber_ce @ a_ber_ce) @ w_x0_bt)))

    # GUE non-coherent random matrix Jacobian folding control
    rng_bt = np.random.default_rng(20261006)
    g_raw = [rng_bt.standard_normal((10, 10)) + 1.0j * rng_bt.standard_normal((10, 10)) for _ in range(4)]
    g_gue = [0.5 * (gm + gm.conj().T) for gm in g_raw]
    sts_2 = [(k0, k1, k2, 2 - k0 - k1 - k2) for k0 in range(3) for k1 in range(3 - k0) for k2 in range(3 - k0 - k1)]
    gue_dots = []
    for om in s3_pts:
        v2 = _sym_n_cs(_spinor_L(om), sts_2, 2)
        phi_v = np.array([float(np.real(np.vdot(v2, g_gue[mu] @ v2))) for mu in range(4)])
        gue_dots.append(float(np.dot(phi_v, om)))
    min_gue_dot = float(np.min(gue_dots))
    max_gue_dot = float(np.max(gue_dots))

    checks["connes_s2_and_spin4_berezin_with_rank2_counterexample"] = int(
        abs(connes_rows[-1]["sqrtN_pi_minus_dN"] - 2.9207) < 0.02
        and max_sym_err < 1e-13
        and max_eq_err < 1e-13
        and bt_real_exact_ok == 1
        and bt_contrasts_ok == 1
        and abs(bt_slope + 1.0) < 1e-5
        and min_gue_dot < -0.5
        and max_gue_dot > 0.5
        and a_ber_rank == 2
        and abs(a_ber_norm - 1.0) < 1e-14
        and max_vperp_orth_err < 1e-15
        and max_sig1_a_s3 < 1e-15
        and abs(sig1_a2_x0 - 1.0) < 1e-14
    )
    checks["thm16_all_n_berezin_nonuniqueness_family_fraction_and_matrix"] = int(
        ber_all_n_ok == 1 and bt_mat_family_ok == 1
    )

    # 2g. Oblate S^2 real commuting frequencies (m = ell = 4), same-plane Q >= 0 vertex boundary on n = 1..4,
    #     AND Sec. 10 four-plane sourceless rotating fuzzy S^3_n exact solution & linear stability (54 lab-frame triples):
    # (a) Oblate S^2 (m = ell = 4, j = 3, r_e = 1, r_p = 0.4, Omega = 0.7):
    #     L = 4 + 0.16*16 = 6.56, Q = 6.56 - 2.8^2 = -1.28, yet gyroscopic eigenvalues of
    #     (-w^2 + 2*(Omega*m)*w + Q = 0) are 2.8 +- sqrt(6.56) = (0.23875031, 5.36124969), strictly real!
    msk_m4_s2 = np.abs(ad_l3_diag - 4.0) < 1e-9
    l_oblate_m4 = float(np.min(sla.eigvalsh(l_bos_s2[np.ix_(msk_m4_s2, msk_m4_s2)])))
    q_oblate_m4 = float(np.min(sla.eigvalsh(h_krein_s2[np.ix_(msk_m4_s2, msk_m4_s2)])))
    gyro_m4 = np.array([[0.0, 1.0], [q_oblate_m4, 2.0 * om_s2 * 4.0]], dtype=np.float64)
    w_oblate_m4 = np.linalg.eigvals(gyro_m4)
    w_oblate_m4_max_im = float(np.max(np.abs(w_oblate_m4.imag)))
    w_oblate_m4_re = sorted(float(v) for v in w_oblate_m4.real)
    oblate_real_freq_ok = int(
        abs(l_oblate_m4 - 6.56) < 1e-12
        and abs(q_oblate_m4 - (-1.28)) < 1e-12
        and w_oblate_m4_max_im < 1e-14
        and abs(w_oblate_m4_re[0] - (2.8 - math.sqrt(6.56))) < 1e-12
        and abs(w_oblate_m4_re[1] - (2.8 + math.sqrt(6.56))) < 1e-12
        and abs(w_oblate_m4_re[0] - 0.23875031) < 1e-7
        and abs(w_oblate_m4_re[1] - 5.36124969) < 1e-7
    )

    # (b) Same-plane Q >= 0 vertex boundary on n = 1..4 matching
    #     n * max{w1^2/p^2, w2^2/q^2, (|w1|+|w2|)^2/(p^2+q^2)} <= 4 g^2 (at p = 1.3, q = 0.85, g = 1):
    p_qv, q_qv = 1.3, 0.85
    same_plane_q_rows: list[dict] = []
    same_plane_q_ok = 1
    same_plane_q_max_err = 0.0
    freq_dirs_qv = ((1.0, 0.0), (0.0, 1.0), (1.0, 0.7), (1.0, -0.7))
    for n_qv in (1, 2, 3, 4):
        sts_qv_raw = list(combinations_with_replacement(range(4), n_qv))
        dim_qv = len(sts_qv_raw)
        sts_qv_cnt = [np.bincount(st_t, minlength=4) for st_t in sts_qv_raw]
        ind_qv = {tuple(int(x) for x in t_c): idx_t for idx_t, t_c in enumerate(sts_qv_cnt)}

        def _lift_qv(a_m: np.ndarray) -> sp.csr_matrix:
            rr_l: list[int] = []
            cc_l: list[int] = []
            dd_l: list[complex] = []
            nz_a, nz_b = np.nonzero(a_m)
            for j_c, t_c in enumerate(sts_qv_cnt):
                for a_i, b_i in zip(nz_a, nz_b):
                    if int(t_c[b_i]) > 0:
                        u_c = t_c.copy()
                        u_c[b_i] -= 1
                        u_c[a_i] += 1
                        rr_l.append(ind_qv[tuple(int(x) for x in u_c)])
                        cc_l.append(j_c)
                        dd_l.append(math.sqrt(float(t_c[b_i] * u_c[a_i])) * a_m[a_i, b_i])
            return sp.csr_matrix((dd_l, (rr_l, cc_l)), shape=(dim_qv, dim_qv))

        eye_qv = sp.eye(dim_qv, format="csr")
        d_qv = [sp.kron(_lift_qv(g_m), eye_qv, format="csr") - sp.kron(eye_qv, _lift_qv(g_m).T, format="csr") for g_m in g4_dirac]
        m1_qv = np.rint(np.real(((d_qv[0] @ d_qv[1] - d_qv[1] @ d_qv[0]) / 4.0j).diagonal())).astype(np.int64)
        m2_qv = np.rint(np.real(((d_qv[2] @ d_qv[3] - d_qv[3] @ d_qv[2]) / 4.0j).diagonal())).astype(np.int64)
        l_perp_qv = (p_qv * p_qv) * (d_qv[0] @ d_qv[0] + d_qv[1] @ d_qv[1]) + (q_qv * q_qv) * (
            d_qv[2] @ d_qv[2] + d_qv[3] @ d_qv[3]
        )
        sec_mins_qv: dict[tuple[int, int], float] = {}
        for a_m1, a_m2 in sorted(set(zip(m1_qv.tolist(), m2_qv.tolist()))):
            if a_m1 == 0 and a_m2 == 0:
                continue
            ix_s = np.flatnonzero((m1_qv == a_m1) & (m2_qv == a_m2))
            blk_s = l_perp_qv[ix_s, :][:, ix_s].toarray()
            sec_mins_qv[(a_m1, a_m2)] = float(np.min(sla.eigvalsh(0.5 * (blk_s + blk_s.conj().T))))
        for w1_d, w2_d in freq_dirs_qv:
            vertex_max = max(
                (w1_d * w1_d) / (p_qv * p_qv),
                (w2_d * w2_d) / (q_qv * q_qv),
                ((abs(w1_d) + abs(w2_d)) ** 2) / (p_qv * p_qv + q_qv * q_qv),
            )
            c_exact = 4.0 / (float(n_qv) * vertex_max)
            c_num = min(
                lmin / ((w1_d * float(m1_v) + w2_d * float(m2_v)) ** 2)
                for (m1_v, m2_v), lmin in sec_mins_qv.items()
                if abs(w1_d * float(m1_v) + w2_d * float(m2_v)) > 1e-12
            )
            q_min_in = min(
                lmin - 0.99 * c_exact * ((w1_d * float(m1_v) + w2_d * float(m2_v)) ** 2)
                for (m1_v, m2_v), lmin in sec_mins_qv.items()
            )
            q_min_bd = min(
                lmin - c_exact * ((w1_d * float(m1_v) + w2_d * float(m2_v)) ** 2)
                for (m1_v, m2_v), lmin in sec_mins_qv.items()
            )
            q_min_out = min(
                lmin - 1.01 * c_exact * ((w1_d * float(m1_v) + w2_d * float(m2_v)) ** 2)
                for (m1_v, m2_v), lmin in sec_mins_qv.items()
            )
            err_c = abs(c_num - c_exact)
            same_plane_q_max_err = max(same_plane_q_max_err, err_c)
            if not (err_c < 1e-12 and q_min_in > 0.0 and abs(q_min_bd) < 1e-11 and q_min_out < 0.0):
                same_plane_q_ok = 0
            same_plane_q_rows.append({
                "n": n_qv,
                "dir_w1_w2": [w1_d, w2_d],
                "crit_alpha2_exact": _round_clean(c_exact, 10),
                "crit_alpha2_err": float(f"{err_c:.2e}"),
                "Q_min_inside_0p99": _round_clean(q_min_in, 6),
                "Q_min_outside_1p01": _round_clean(q_min_out, 6),
            })

    # (c) Sec. 10 four-plane sourceless rotating fuzzy S^3_n exact solution & linear stability (54 lab-frame triples):
    def _build_4plane_shell(n_sh: int) -> tuple[np.ndarray, np.ndarray, float]:
        g5_sh = np.kron(sz2, sz2)
        gam_sh = np.array(g4_dirac, dtype=np.complex128)
        occ_sh = list(combinations_with_replacement(range(4), n_sh))
        idx_sh = {o_t: i_t for i_t, o_t in enumerate(occ_sh)}
        dim_sh = len(idx_sh)
        g_sh = np.zeros((4, dim_sh, dim_sh), dtype=np.complex128)
        phi_sh = np.zeros((dim_sh, dim_sh), dtype=np.complex128)
        u_sh_op = ((gam_sh[0] + 1.0j * gam_sh[1]) @ g5_sh) / 2.0
        for k_s, w_s in enumerate(occ_sh):
            for j_s in set(w_s):
                cnt_j = w_s.count(j_s)
                for i_s in range(4):
                    if i_s == j_s:
                        continue
                    tgt_s = list(w_s)
                    tgt_s[tgt_s.index(j_s)] = i_s
                    g_sh[:, idx_sh[tuple(sorted(tgt_s))], k_s] += gam_sh[:, i_s, j_s] * math.sqrt(
                        float(cnt_j * (1 + w_s.count(i_s)))
                    )
            if min(w_s) >= 2:
                prod_sh = 1.0 + 0.0j
                for i_s in w_s:
                    prod_sh *= u_sh_op[i_s - 2, i_s]
                phi_sh[idx_sh[tuple(i_s - 2 for i_s in w_s)], k_s] = prod_sh
        u_vec_sh = np.array([1.0, 1.0j, 0.0, 0.0], dtype=np.complex128)[:, None, None] * phi_sh
        u_vec_sh = u_vec_sh + u_vec_sh.conj().transpose(0, 2, 1)
        u_vec_sh /= float(np.linalg.norm(u_vec_sh))
        herm_err_sh = max(
            float(np.max(np.abs(g_sh - g_sh.conj().transpose(0, 2, 1)))),
            float(np.max(np.abs(u_vec_sh - u_vec_sh.conj().transpose(0, 2, 1)))),
        )
        return g_sh, u_vec_sh, herm_err_sh

    four_plane_rows: list[dict] = []
    four_plane_all_ok = 1
    fp_max_herm = 0.0
    fp_max_gauss = 0.0
    fp_max_eom = 0.0
    fp_max_dgauss = 0.0
    fp_max_deom = 0.0
    fp_triples_count = 0
    fp_regime_counts = {"oscillatory": 0, "linear_threshold": 0, "exponential_growth": 0}

    def _j_rot8(x_8: np.ndarray) -> np.ndarray:
        return np.concatenate([-x_8[4:], x_8[:4]])

    for n_fp in (1, 2, 3, 4, 5, 6):
        g_fp, u_fp, herm_fp = _build_4plane_shell(n_fp)
        fp_max_herm = max(fp_max_herm, herm_fp)
        p_fp = 1.0
        for q_fp in (1.0, 0.75, 0.5):
            r_fp = np.array([p_fp, p_fp, q_fp, q_fp], dtype=np.float64)[:, None, None]
            w_arr_fp = 2.0 * np.sqrt(np.sum(r_fp * r_fp) - r_fp * r_fp)
            w0_fp = float(w_arr_fp[0, 0, 0])
            s2_fp = 4.0 * ((float(n_fp) - 1.0) * p_fp * p_fp - 2.0 * q_fp * q_fp)
            s_fp = np.sqrt(complex(s2_fp))
            n_thresh_fp = 1.0 + 2.0 * ((q_fp / p_fp) ** 2)
            if abs(s2_fp) < 1e-14:
                regime_fp = "linear_threshold"
                reg_ok = int(abs(float(n_fp) - n_thresh_fp) < 1e-14 and n_fp == 3 and q_fp == 1.0)
            elif s2_fp < 0.0:
                regime_fp = "oscillatory"
                reg_ok = int(float(n_fp) < n_thresh_fp)
            else:
                regime_fp = "exponential_growth"
                reg_ok = int(float(n_fp) > n_thresh_fp)
            fp_regime_counts[regime_fp] += 1
            if reg_ok != 1:
                four_plane_all_ok = 0

            pair_max_res = [0.0, 0.0, 0.0, 0.0]
            for t_fp in (0.0, 0.19, 0.41):
                fp_triples_count += 1
                c_fp = np.concatenate([np.cos(w_arr_fp * t_fp), np.cos(w_arr_fp * t_fp)])
                b_fp = np.concatenate([np.sin(w_arr_fp * t_fp), np.sin(w_arr_fp * t_fp)])
                om_fp = np.concatenate([w_arr_fp, w_arr_fp])

                def _rot_fp(x_in: np.ndarray) -> np.ndarray:
                    return c_fp * x_in + b_fp * _j_rot8(x_in)

                x_lab = _rot_fp(np.concatenate([r_fp * g_fp, 0.0 * g_fp]))
                v_lab = om_fp * _j_rot8(x_lab)
                a_lab = -(om_fp ** 2) * x_lab
                if abs(s2_fp) < 1e-14:
                    f0_v, f1_v, f2_v, f3_v = t_fp, 1.0, 0.0, 0.0
                else:
                    ex_st = np.exp(s_fp * t_fp)
                    f0_v = float(ex_st.real)
                    f1_v = float((ex_st * s_fp).real)
                    f2_v = float((ex_st * (s_fp ** 2)).real)
                    f3_v = float((ex_st * (s_fp ** 3)).real)

                def _var_fp(a0_v: float, a1_v: float) -> np.ndarray:
                    return _rot_fp(np.concatenate([a1_v * u_fp, -w0_fp * a0_v * u_fp]))

                y_lab = _var_fp(f0_v, f1_v)
                dy_lab = _var_fp(f1_v, f2_v)
                yv_lab = dy_lab + om_fp * _j_rot8(y_lab)
                ya_lab = _var_fp(f2_v, f3_v) + 2.0 * om_fp * _j_rot8(dy_lab) - (om_fp ** 2) * y_lab

                g_res_m = _comm_m(x_lab, v_lab).sum(axis=0)
                dg_res_m = (_comm_m(y_lab, v_lab) + _comm_m(x_lab, yv_lab)).sum(axis=0)
                eom_list: list[np.ndarray] = []
                deom_list: list[np.ndarray] = []
                for i_8 in range(8):
                    f_8 = _comm_m(x_lab, x_lab[i_8])
                    df_8 = _comm_m(y_lab, x_lab[i_8]) + _comm_m(x_lab, y_lab[i_8])
                    eom_list.append(a_lab[i_8] + _comm_m(x_lab, f_8).sum(axis=0))
                    deom_list.append(ya_lab[i_8] + (_comm_m(y_lab, f_8) + _comm_m(x_lab, df_8)).sum(axis=0))
                nrms_t = [
                    float(np.linalg.norm(g_res_m)),
                    float(np.linalg.norm(eom_list)),
                    float(np.linalg.norm(dg_res_m)),
                    float(np.linalg.norm(deom_list)),
                ]
                for idx_r in range(4):
                    pair_max_res[idx_r] = max(pair_max_res[idx_r], nrms_t[idx_r])
            fp_max_gauss = max(fp_max_gauss, pair_max_res[0])
            fp_max_eom = max(fp_max_eom, pair_max_res[1])
            fp_max_dgauss = max(fp_max_dgauss, pair_max_res[2])
            fp_max_deom = max(fp_max_deom, pair_max_res[3])
            four_plane_rows.append({
                "n": n_fp,
                "p": p_fp,
                "q": q_fp,
                "s_squared": _round_clean(s2_fp, 6),
                "regime": regime_fp,
                "max_gauss_res": float(f"{pair_max_res[0]:.2e}"),
                "max_eom_res": float(f"{pair_max_res[1]:.2e}"),
                "max_lin_gauss_res": float(f"{pair_max_res[2]:.2e}"),
                "max_lin_eom_res": float(f"{pair_max_res[3]:.2e}"),
            })

    checks["oblate_s2_real_freqs_same_plane_q_vertex_and_four_plane_rotating_s3"] = int(
        oblate_real_freq_ok == 1
        and same_plane_q_ok == 1
        and same_plane_q_max_err < 1e-12
        and four_plane_all_ok == 1
        and fp_triples_count == 54
        and fp_max_herm < 1e-14
        and fp_max_gauss < 1e-13
        and fp_max_eom < 1e-12
        and fp_max_dgauss < 1e-13
        and fp_max_deom < 1e-12
        and fp_regime_counts == {"oscillatory": 5, "linear_threshold": 1, "exponential_growth": 12}
    )
    return checks, {
        "rotating_kms_56d_scope": "tier_iii_56d_finite_quantum_H_J_commuting_surrogate",
        "quantum_56d_kms_ratio_max_err": float(f"{max_kms_ratio_err:.2e}"),
        "rotating_kms_56d_threshold_flux_positive": _round_clean(flux_56d_threshold_val, 6),
        "rotating_kms_56d_independent_lorentz_contrast": {
            "gamma_lorentz": eta_sm,
            "a_threshold": _round_clean(w_super_b, 6),
            "S_plus_lorentz_at_a": _round_clean(s_plus_lor_indep_a, 12),
            "S_minus_lorentz_at_a": _round_clean(s_minus_lor_indep_a, 12),
            "S_plus_minus_S_minus_diff": _round_clean(s_lor_indep_diff_a, 12),
            "contrast_note": "independent_lorentz_smearing_breaks_exact_DB_at_a_whereas_smooth_flux_curve_enforces_continuous_DB",
        },
        "rotating_kms_flux_jump_at_1e_6": float(f"{flux_eps[-1]:.2e}"),
        "broken_kms_pole_blowup_at_1e_6": float(f"{broken_eps[-1]:.3e}"),
        "discrete_2level_rotating_kms_counterexample": {
            "H_diag": [0.0, 2.0],
            "J_diag": [0.0, 1.0],
            "Omega": om_2l,
            "beta": beta_2l,
            "bohr_freq_delta_E": dw_2l,
            "lehmann_kms_ratio_err": float(f"{kms_2l_err:.2e}"),
            "discrete_spectral_weight_in_0_to_mOmega": discrete_weight_in_superrad_window,
            "gamma_B_at_delta_E_positive": _round_clean(gamma_b_at_dw2l, 6),
        },
        "vanishing_endpoint_S_mOmega_zero_counterexample": {
            "density_formula": "S(omega) = (omega - a)^2 * exp(-omega^2), a = m * Omega_rot",
            "a_threshold": _round_clean(a_ep, 6),
            "beta": beta_rk,
            "S_at_threshold_a": s_at_a_zero,
            "interior_superradiance_rows": ep_interior_rows,
            "threshold_flux_vanishing_rows": ep_threshold_rows,
        },
        "kabat_l15_9d_degeneracy": kabat_d9[15],
        "kabat_l15_3d_degeneracy": kabat_d3[15],
        "kabat_l15_9d_over_3d_degeneracy_ratio_enhancement": _round_clean(kabat_deg_ratios[15], 2),
        "kabat_l15_centrifugal_barrier_suppression_407sq": kabat_centrif_supp[15],
        "kabat_l15_net_suppression_over_degeneracy": _round_clean(kabat_net_l15, 4),
        "fuzzy_s3_n1_to_3": fuzzys3_rows,
        "longitudinal_tachyon_n1_n2": longitudinal_tachyon_rows,
        "su4_n1_full_adjoint_4dir_nullity": {
            "u4_4d_dirac_dim": 64,
            "minpoly_ker_err": float(f"{minpoly_ker_err:.2e}"),
            "u4_nullity_minpoly": null_u4_poly,
            "u4_nullity_eigvalsh": null_u4_ed,
            "su4_16F_full_adjoint_nullity": adj_null_su4_16f,
            "su4_16F_extremal_m1t_3_2_zero_modes": fuzzys3_rows[0]["cg_16F_extremal_zero_modes"],
        },
        "fuzzy_s3_all_n1_to_n5_static_and_16f_nullity": {
            "formula": "4*(n+1)*(n+2)^2*(n+3)/3 - 16",
            "max_analytic_mode_residual": float(f"{max_analytic_mode_res_s3:.2e}"),
            "max_eigsh_eigenvalue_diff": float(f"{max_eigsh_eig_diff_s3:.2e}"),
            "tested_anisotropic_ratio": {
                "r_1": 1.0,
                "r_2": 0.61,
                "r2_over_r1": 0.61,
                "symmetry_note": "plane_exchange_symmetry_maps_r2_over_r1_to_r1_over_r2",
            },
            "rows": alln_s3_rows,
        },
        "same_plane_rotating_fuzzys3_gauss_and_static_eom": {
            "params": {"p": p_rot, "q": q_rot, "omega_1": w1_rot, "omega_2": w2_rot},
            "rows_n1_to_n4": gauss_eom_rows,
        },
        "fuzzy_s3_all_n1_to_n5_anisotropic_static_bfg": {
            "floor_formula": "-4*n*p^2",
            "multiplicity_dichotomy": "(n+2)^2 at p=q vs 2 at p>q",
            "rows": bfg_aniso_rows,
        },
        "fuzzy_s3_n1_to_n5_zero_exceptional_ratio_exact_minors": {
            "total_constant_sign_minor_polynomials": total_minor_blocks,
            "max_minor_size": max_minor_size_all,
            "max_poly_degree": max_minor_deg_all,
            "rows_n1_to_n5": exact_minor_rows,
        },
        "oblate_s2_params": {
            "j": j_s2,
            "N": n_s2,
            "r_e": r_e,
            "r_p": r_p,
            "Omega": om_s2,
            "m_J_fermion": 1.5,
        },
        "oblate_s2_boson_mcrit": _round_clean(m_crit_bos, 5),
        "oblate_s2_boson_krein_sectors": oblate_boson_sectors,
        "oblate_s2_fermion_E_yuk_m1": _round_clean(e_yuk_m1, 6),
        "oblate_s2_fermion_rotating_energy_m1": _round_clean(e_rot_m1, 6),
        "oblate_s2_fermion_zero_crossing_Omega_4_over_15": _round_clean(om_zero_cross_m1, 8),
        "connes_s2_rows": connes_rows,
        "spin4_berezin_symbol_err": float(f"{max_sym_err:.2e}"),
        "spin4_berezin_equator_err": float(f"{max_eq_err:.2e}"),
        "spin4_berezin_star_product_slope": _round_clean(bt_slope, 5),
        "spin4_berezin_rows": bt_rows,
        "berezin_all_n_nonuniqueness_family_An": ber_all_n_rows,
        "berezin_rank2_noninjectivity_counterexample": {
            "rank_A": a_ber_rank,
            "op_norm_A": _round_clean(a_ber_norm, 8),
            "max_abs_sigma1_A_on_S3": float(f"{max_sig1_a_s3:.2e}"),
            "sigma1_A_squared_at_x0": _round_clean(sig1_a2_x0, 8),
        },
        "gue_noncoherent_dot_minmax": [_round_clean(min_gue_dot, 5), _round_clean(max_gue_dot, 5)],
        "oblate_s2_real_freqs_same_plane_q_and_four_plane_rotating_s3": {
            "oblate_s2_m4_ell4_real_frequencies": {
                "L": _round_clean(l_oblate_m4, 6),
                "Q": _round_clean(q_oblate_m4, 6),
                "commuting_frequencies_real": [_round_clean(w_oblate_m4_re[0], 8), _round_clean(w_oblate_m4_re[1], 8)],
                "max_imag_part": float(f"{w_oblate_m4_max_im:.2e}"),
            },
            "same_plane_q_psd_vertex_boundary_n1_to_4": {
                "p": p_qv,
                "q": q_qv,
                "max_crit_alpha2_err": float(f"{same_plane_q_max_err:.2e}"),
                "rows": same_plane_q_rows,
            },
            "four_plane_sourceless_rotating_s3_54_triples": {
                "triples_verified": fp_triples_count,
                "regime_counts": fp_regime_counts,
                "max_hermiticity_err": float(f"{fp_max_herm:.2e}"),
                "max_lab_gauss_res": float(f"{fp_max_gauss:.2e}"),
                "max_lab_eom_res": float(f"{fp_max_eom:.2e}"),
                "max_linearized_gauss_res": float(f"{fp_max_dgauss:.2e}"),
                "max_linearized_eom_res": float(f"{fp_max_deom:.2e}"),
                "rows_18_nq_pairs": four_plane_rows,
            },
        },
    }


def main() -> None:
    c1, d1 = verify_part_1_squeezing_mlsi_herbst_rw()
    c2, d2 = verify_part_2_rotating_kms_kabat_fuzzys3_connes_berezin()

    all_checks = {**c1, **c2}
    algebraic_keys = ("kabat_taylor_9d_3d_factorial_ratios_consistency",)
    algebraic_checks = {k: all_checks[k] for k in algebraic_keys}
    independent_tests = {k: v for k, v in all_checks.items() if k not in algebraic_checks}
    n_ind_pass = sum(independent_tests.values())
    n_ind_tot = len(independent_tests)
    n_alg_pass = sum(algebraic_checks.values())
    n_alg_tot = len(algebraic_checks)
    n_passed = sum(all_checks.values())
    n_total = len(all_checks)

    payload = {
        "script": "verify_10_ch6_evap_rotkms_fuzzys3_berezin.py",
        "independent_tests_passed": n_ind_pass,
        "independent_tests_total": n_ind_tot,
        "independent_numerical_tests": independent_tests,
        "algebraic_checks_passed": n_alg_pass,
        "algebraic_checks_total": n_alg_tot,
        "algebraic_consistency_checks": algebraic_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_1_squeezing_mlsi_herbst_rw": d1,
        "part_2_rotating_kms_kabat_fuzzys3_connes_berezin": d2,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
