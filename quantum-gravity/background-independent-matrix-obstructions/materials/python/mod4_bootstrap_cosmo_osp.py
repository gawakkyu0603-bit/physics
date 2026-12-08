#!/usr/bin/env python3
"""
Paper 9 Production Module 4 (`mod4_bootstrap_cosmo_osp.py`):
  Theorem 5 & Proposition 1 (Closed 6-Variable Principal-Submatrix Relaxation
  of Level-3 Polarized IKKT Matrix Bootstrap with 41 Exact Rational/Symbolic Dual
  Certificates, Conditional Fixed-T Thermal Matrix Cosmology Scaling Audit alpha = 3 - n_s,
  Primordial GW Envelope, and O(N)/Sp(N) Weyl Intertwiner & Multi-Mode GWW Audit):
    1. Exact SO(3)xSO(7) rank-33 moment algebra & closed 6-variable principal-submatrix
       relaxation (rank 33 -> 6), 41 bounded Level-3 SDP solves with exact rational
       Sylvester PD / SymPy rank-1 dual certificates + independent pure-SciPy
       cross-checks + finite-N Metropolis MC.
    2. Conditional fixed-T thermal matrix cosmology alpha = 3 - n_s scaling audit
       (BFSS alpha=8, IMSY alpha=7, Paper 8 GWW 2PI direct gap-equation audit,
       3D gas alpha=3 vs Planck 2.0351 +/- 0.0042) + primordial GW Omega_GW(f) h^2
       envelope vs BBN, PTA, LISA, DECIGO/BBO, ET, LIGO.
    3. Exact Weyl character integration for Inv_G(adj^{otimes 2,3,4}) across
       SU(2..5), SO(3..10), Sp(2..8) + exact multi-mode GWW orientifold density audit.
"""

import math
import os
import time
from fractions import Fraction
from itertools import combinations

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["PYTHONHASHSEED"] = "0"

import cvxpy as cp
import numpy as np
import sympy as sp
from scipy.linalg import eigh, qr as scipy_qr, svd as sp_svd
from scipy.optimize import brentq, minimize


def herm(A):
    return 0.5 * (A + A.conj().T)


def solve_level2_sdp_clarabel(Omega, alpha_mu=1.0, objective_name="x2", direction="min"):
    mX2 = 3.0 * (Omega ** 2) / 32.0
    mY2 = (Omega ** 2) / 32.0
    mu = alpha_mu * Omega

    x2 = cp.Variable(name="x2")
    y2 = cp.Variable(name="y2")
    x3 = cp.Variable(name="x3")
    x4b = cp.Variable(name="x4b")
    x4c = cp.Variable(name="x4c")
    y4b = cp.Variable(name="y4b")
    y4c = cp.Variable(name="y4c")
    m4b = cp.Variable(name="m4b")
    m4c = cp.Variable(name="m4c")

    M0 = cp.bmat([
        [1.0,      3.0 * x2,                7.0 * y2],
        [3.0 * x2, 12.0 * x4b + 3.0 * x4c, 21.0 * m4b],
        [7.0 * y2, 21.0 * m4b,             56.0 * y4b + 7.0 * y4c],
    ])
    MX = cp.bmat([[x2, 2.0 * x3], [2.0 * x3, 2.0 * (x4b - x4c)]])
    MXX = cp.bmat([[x4b, x4c], [x4c, x4b]])
    MYY = cp.bmat([[y4b, y4c], [y4c, y4b]])
    MXY = cp.bmat([[m4b, m4c], [m4c, m4b]])
    M_5x5 = cp.bmat([
        [1.0, x2,              x2,              y2,              y2],
        [x2,  2.0 * x4b + x4c, x4b,             m4b,             m4b],
        [x2,  x4b,             2.0 * x4b + x4c, m4b,             m4b],
        [y2,  m4b,             m4b,             2.0 * y4b + y4c, y4b],
        [y2,  m4b,             m4b,             y4b,             2.0 * y4b + y4c],
    ])

    constraints = [
        M0 >> 0, MX >> 0, y2 >= 0, MXX >> 0, MYY >> 0, MXY >> 0, M_5x5 >> 0,
        4.0 * (x4b - x4c) + 14.0 * (m4b - m4c) + mX2 * x2 + 2.0 * mu * x3 == 1.0,
        12.0 * (y4b - y4c) + 6.0 * (m4b - m4c) + mY2 * y2 == 1.0,
    ]
    obj_map = {
        "x2": x2, "y2": y2, "x3": x3,
        "S_comm": 3.0 * (x4b - x4c) + 21.0 * (m4b - m4c) + 21.0 * (y4b - y4c),
    }
    expr = obj_map[objective_name]
    prob = cp.Problem(cp.Minimize(expr) if direction == "min" else cp.Maximize(expr), constraints)
    try:
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
    except cp.SolverError as exc:
        st_str = f"solver_error_or_unbounded:{type(exc).__name__}"
        return {
            "status": st_str,
            "opt_val": None,
            "is_unbounded": bool("unbounded" in st_str),
            "vals": {},
            "min_psd_eig": None,
            "sd_max_res": None,
        }
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or x2.value is None:
        st_str = str(prob.status)
        return {
            "status": st_str,
            "opt_val": None,
            "is_unbounded": bool(st_str != cp.OPTIMAL and st_str != cp.OPTIMAL_INACCURATE),
            "vals": {},
            "min_psd_eig": None,
            "sd_max_res": None,
        }
    vals = {v.name(): float(v.value) for v in [x2, y2, x3, x4b, x4c, y4b, y4c, m4b, m4c]}
    min_eigs = [
        float(np.min(eigh(M0.value, eigvals_only=True))),
        float(np.min(eigh(MX.value, eigvals_only=True))),
        float(np.min(eigh(MXX.value, eigvals_only=True))),
        float(np.min(eigh(MYY.value, eigvals_only=True))),
        float(np.min(eigh(MXY.value, eigvals_only=True))),
        float(np.min(eigh(M_5x5.value, eigvals_only=True))),
    ]
    sd1_res = abs(4.0 * (vals["x4b"] - vals["x4c"]) + 14.0 * (vals["m4b"] - vals["m4c"]) + mX2 * vals["x2"] + 2.0 * mu * vals["x3"] - 1.0)
    sd2_res = abs(12.0 * (vals["y4b"] - vals["y4c"]) + 6.0 * (vals["m4b"] - vals["m4c"]) + mY2 * vals["y2"] - 1.0)
    return {
        "status": str(prob.status),
        "opt_val": float(prob.value),
        "is_unbounded": bool(prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)),
        "vals": vals,
        "min_psd_eig": min(min_eigs),
        "sd_max_res": max(sd1_res, sd2_res),
    }


def pure_numpy_scipy_level2_crosscheck(Omega, alpha_mu=0.5, objective_name="x2", direction="min"):
    mX2 = 3.0 * (Omega ** 2) / 32.0
    mY2 = (Omega ** 2) / 32.0
    mu = alpha_mu * Omega
    sign = 1.0 if direction == "min" else -1.0

    def unpack(z):
        x2, y2, x3, cX, sX, cY, sY, cM, sM = z
        return x2, y2, x3, 0.5 * (sX + cX), 0.5 * (sX - cX), 0.5 * (sY + cY), 0.5 * (sY - cY), 0.5 * (sM + cM), 0.5 * (sM - cM)

    def build_blocks(z):
        x2, y2, x3, x4b, x4c, y4b, y4c, m4b, m4c = unpack(z)
        M0 = np.array([
            [1.0, 3.0 * x2, 7.0 * y2],
            [3.0 * x2, 12.0 * x4b + 3.0 * x4c, 21.0 * m4b],
            [7.0 * y2, 21.0 * m4b, 56.0 * y4b + 7.0 * y4c],
        ], dtype=float)
        M5 = np.array([
            [1.0, x2, x2, y2, y2],
            [x2, 2.0 * x4b + x4c, x4b, m4b, m4b],
            [x2, x4b, 2.0 * x4b + x4c, m4b, m4b],
            [y2, m4b, m4b, 2.0 * y4b + y4c, y4b],
            [y2, m4b, m4b, y4b, 2.0 * y4b + y4c],
        ], dtype=float)
        return M0, M5

    def obj(z):
        return sign * {"x2": z[0], "y2": z[1], "x3": z[2]}[objective_name]

    cons = [
        {"type": "eq", "fun": lambda z: 4.0 * z[3] + 14.0 * z[7] + mX2 * z[0] + 2.0 * mu * z[2] - 1.0},
        {"type": "eq", "fun": lambda z: 12.0 * z[5] + 6.0 * z[7] + mY2 * z[1] - 1.0},
        {"type": "ineq", "fun": lambda z: 2.0 * z[0] * z[3] - 4.0 * (z[2] ** 2)},
        {"type": "ineq", "fun": lambda z: float(np.min(eigh(build_blocks(z)[0], eigvals_only=True)))},
        {"type": "ineq", "fun": lambda z: float(np.min(eigh(build_blocks(z)[1], eigvals_only=True)))},
    ]
    bounds = [(0.0, 50.0), (0.0, 50.0), (-50.0, 50.0)] + [(0.0, 50.0)] * 6
    x2_0 = 1.0 / (mX2 + 2.0)
    y2_0 = 1.0 / (mY2 + 4.0)
    starts = [
        np.array([x2_0, y2_0, 0.0, 0.05, 2.0 * x2_0 ** 2 + 0.2, 0.05, 2.0 * y2_0 ** 2 + 0.2, 0.02, 2.0 * x2_0 * y2_0 + 0.2]),
        np.array([0.5 * x2_0, 0.02, 0.0, 0.15, 0.5, 0.08, 0.5, 0.01, 0.1]),
        np.array([1.2 * x2_0, 0.9 * (1.0 / mY2), -0.01, 0.01, 2.0, 0.005, 2.0, 0.001, 0.5]),
    ]
    best_val = math.inf
    for z_init in starts:
        res = minimize(obj, z_init, method="SLSQP", bounds=bounds, constraints=cons, options={"ftol": 1e-12, "maxiter": 800})
        if res.fun < best_val and abs(cons[0]["fun"](res.x)) < 1e-6 and abs(cons[1]["fun"](res.x)) < 1e-6:
            M0_r, M5_r = build_blocks(res.x)
            if (np.min(eigh(M0_r, eigvals_only=True)) >= -1e-6
                    and np.min(eigh(M5_r, eigvals_only=True)) >= -1e-6
                    and cons[2]["fun"](res.x) >= -1e-6):
                best_val = float(res.fun)
    return sign * best_val


def verify_so3xso7_moment_algebra_identities():
    N_fp = 8
    rng = np.random.default_rng(20260940)
    eps3 = np.zeros((3, 3, 3), dtype=float)
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0

    def eval_inv(Xs, Ys):
        I_n = np.eye(N_fp, dtype=complex)
        X2 = sum(X @ X for X in Xs)
        Y2 = sum(Y @ Y for Y in Ys)
        C_vec = [np.zeros((N_fp, N_fp), dtype=complex) for _ in range(3)]
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    if eps3[i, j, k] != 0.0:
                        C_vec[i] += 1j * eps3[i, j, k] * (Xs[j] @ Xs[k])
        X3_sc = sum(Xs[i] @ C_vec[i] for i in range(3))
        B0 = [I_n, X2, Y2, X3_sc]
        BX = [
            Xs, C_vec,
            [0.5 * (Xs[i] @ X2 + X2 @ Xs[i]) for i in range(3)],
            [sum(Xs[j] @ Xs[i] @ Xs[j] for j in range(3)) for i in range(3)],
            [0.5 * (Xs[i] @ Y2 + Y2 @ Xs[i]) for i in range(3)],
            [sum(Ys[p] @ Xs[i] @ Ys[p] for p in range(7)) for i in range(3)],
        ]
        BY = [
            Ys,
            [0.5 * (Ys[p] @ Y2 + Y2 @ Ys[p]) for p in range(7)],
            [sum(Ys[q] @ Ys[p] @ Ys[q] for q in range(7)) for p in range(7)],
            [0.5 * (Ys[p] @ X2 + X2 @ Ys[p]) for p in range(7)],
            [sum(Xs[i] @ Ys[p] @ Xs[i] for i in range(3)) for p in range(7)],
        ]
        dS_qX = [
            sum((Xs[j] @ (Xs[j] @ Xs[i] - Xs[i] @ Xs[j]) - (Xs[j] @ Xs[i] - Xs[i] @ Xs[j]) @ Xs[j]) for j in range(3))
            + sum((Ys[p] @ (Ys[p] @ Xs[i] - Xs[i] @ Ys[p]) - (Ys[p] @ Xs[i] - Xs[i] @ Ys[p]) @ Ys[p]) for p in range(7))
            for i in range(3)
        ]
        dS_qY = [
            sum((Ys[q] @ (Ys[q] @ Ys[p] - Ys[p] @ Ys[q]) - (Ys[q] @ Ys[p] - Ys[p] @ Ys[q]) @ Ys[q]) for q in range(7))
            + sum((Xs[i] @ (Xs[i] @ Ys[p] - Ys[p] @ Xs[i]) - (Xs[i] @ Ys[p] - Ys[p] @ Xs[i]) @ Xs[i]) for i in range(3))
            for p in range(7)
        ]

        def trN(M):
            return float(np.real(np.trace(M))) / float(N_fp)

        entries = {}
        for a in range(4):
            for b in range(a, 4):
                entries[("M0", a, b)] = trN(B0[a] @ B0[b])
        for a in range(6):
            for b in range(a, 6):
                entries[("MX", a, b)] = sum(trN(BX[a][i] @ BX[b][i]) for i in range(3))
        for a in range(5):
            for b in range(a, 5):
                entries[("MY", a, b)] = sum(trN(BY[a][p] @ BY[b][p]) for p in range(7))
        I4a, I4b = entries[("M0", 1, 1)], entries[("MX", 0, 3)]
        J4a, J4b = entries[("M0", 2, 2)], entries[("MY", 0, 2)]
        entries[("T2", "x4b")] = (3.0 * I4a - I4b) / 30.0
        entries[("T2", "x4c")] = (2.0 * I4b - I4a) / 15.0
        entries[("T2", "y4b")] = (7.0 * J4a - J4b) / 378.0
        entries[("T2", "y4c")] = (4.0 * J4b - J4a) / 189.0
        entries[("T2", "m4b")] = entries[("M0", 1, 2)] / 21.0
        entries[("T2", "m4c")] = entries[("MX", 0, 5)] / 21.0
        for a in range(6):
            entries[("SDX_q", a)] = sum(trN(BX[a][i] @ dS_qX[i]) for i in range(3))
            entries[("SDX_m", a)] = sum(trN(BX[a][i] @ Xs[i]) for i in range(3))
            entries[("SDX_my", a)] = sum(trN(BX[a][i] @ C_vec[i]) for i in range(3))
        for a in range(5):
            entries[("SDY_q", a)] = sum(trN(BY[a][p] @ dS_qY[p]) for p in range(7))
            entries[("SDY_m", a)] = sum(trN(BY[a][p] @ Ys[p]) for p in range(7))
        return entries

    Xs0 = [0.4 * herm(rng.standard_normal((N_fp, N_fp)) + 1j * rng.standard_normal((N_fp, N_fp))) for _ in range(3)]
    Ys0 = [0.4 * herm(rng.standard_normal((N_fp, N_fp)) + 1j * rng.standard_normal((N_fp, N_fp))) for _ in range(7)]
    R3, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    if np.linalg.det(R3) < 0:
        R3[:, 0] *= -1.0
    R7, _ = np.linalg.qr(rng.standard_normal((7, 7)))
    if np.linalg.det(R7) < 0:
        R7[:, 0] *= -1.0
    XsR = [sum(R3[i, j] * Xs0[j] for j in range(3)) for i in range(3)]
    YsR = [sum(R7[p, q] * Ys0[q] for q in range(7)) for p in range(7)]
    e0 = eval_inv(Xs0, Ys0)
    eR = eval_inv(XsR, YsR)
    max_so_rot_err = float(max(abs(e0[k] - eR[k]) / max(abs(e0[k]), 1e-12) for k in e0))

    cX0 = e0[("T2", "x4b")] - e0[("T2", "x4c")]
    cY0 = e0[("T2", "y4b")] - e0[("T2", "y4c")]
    cM0 = e0[("T2", "m4b")] - e0[("T2", "m4c")]
    id_errs = {
        "Ci_sq_vs_6cX": abs(e0[("MX", 1, 1)] - 6.0 * cX0),
        "X_dSqX_vs_12cX_42cM": abs(e0[("SDX_q", 0)] - (12.0 * cX0 + 42.0 * cM0)),
        "Y_dSqY_vs_84cY_42cM": abs(e0[("SDY_q", 0)] - (84.0 * cY0 + 42.0 * cM0)),
    }

    Xs_c = [np.diag(rng.standard_normal(N_fp)).astype(complex) for _ in range(3)]
    Ys_c = [np.diag(rng.standard_normal(N_fp)).astype(complex) for _ in range(7)]
    ec = eval_inv(Xs_c, Ys_c)
    comm_ray_sd_err = float(max(max(abs(ec[("SDX_q", a)]) for a in range(6)), max(abs(ec[("SDY_q", a)]) for a in range(5))))

    e2 = eval_inv([2.0 * m for m in Xs0], [2.0 * m for m in Ys0])
    by_deg = {}
    for k in e0:
        by_deg.setdefault(round(math.log2(abs(e2[k] / e0[k]))), []).append(k)
    samples = [
        eval_inv(
            [0.6 * herm(rng.standard_normal((N_fp, N_fp)) + 1j * rng.standard_normal((N_fp, N_fp))) for _ in range(3)],
            [0.6 * herm(rng.standard_normal((N_fp, N_fp)) + 1j * rng.standard_normal((N_fp, N_fp))) for _ in range(7)],
        )
        for _ in range(80)
    ]
    deg_ranks = {}
    max_rat_test_err = 0.0
    for d in sorted(by_deg):
        ks = by_deg[d]
        M = np.array([[s[k] for k in ks] for s in samples], dtype=float)
        sv = sp_svd(M, compute_uv=False)
        r_d = int(np.sum(sv > 1e-10 * sv[0]))
        deg_ranks[f"deg_{d}"] = r_d
        _, _, piv = scipy_qr(M, pivoting=True, mode="economic")
        b_idx = list(piv[:r_d])
        C_d, _, _, _ = np.linalg.lstsq(M[:, b_idx], M, rcond=None)
        C_rat = np.array([[float(Fraction(float(C_d[i, j])).limit_denominator(1000)) for j in range(len(ks))] for i in range(r_d)])
        v_t = np.array([e0[k] for k in ks])
        max_rat_test_err = max(max_rat_test_err, float(np.max(np.abs(v_t[b_idx] @ C_rat - v_t) / np.maximum(np.abs(v_t), 1e-12))))

    # Exact Burnside orbit count and F_1009 finite-field rank of the FULL degree-6 SO(3)xSO(7) single-trace space:
    # 15 pairings of 6 slots x 2^3 species assignments = 120 contractions -> 28 cyclic orbits -> 26 reversal-invariant orbits.
    def _all_pairings(items):
        if not items:
            return [()]
        first = items[0]
        res_p = []
        for idx in range(1, len(items)):
            pair = (first, items[idx])
            rest = items[1:idx] + items[idx + 1 :]
            for sub in _all_pairings(rest):
                res_p.append((pair,) + sub)
        return res_p

    raw_pairings = _all_pairings(list(range(6)))
    def _canon_contraction(pairing, species, allow_reversal):
        # Represent as sorted list of ((min(i,j), max(i,j)), sp)
        def norm(p_map):
            edges = []
            for (u, v), sp_c in zip(pairing, species):
                a, b = p_map[u], p_map[v]
                edges.append(((a, b) if a < b else (b, a), sp_c))
            return tuple(sorted(edges))
        forms = []
        for shift in range(6):
            forms.append(norm([(i + shift) % 6 for i in range(6)]))
            if allow_reversal:
                forms.append(norm([((5 - i) + shift) % 6 for i in range(6)]))
        return min(forms)

    cyc_orbits = set()
    rev_orbits = {}
    for p_el in raw_pairings:
        for mask in range(8):
            sp_t = tuple((mask >> k) & 1 for k in range(3))
            cyc_orbits.add(_canon_contraction(p_el, sp_t, allow_reversal=False))
            key_r = _canon_contraction(p_el, sp_t, allow_reversal=True)
            if key_r not in rev_orbits:
                rev_orbits[key_r] = (p_el, sp_t)
    rev_orbit_list = [rev_orbits[k] for k in sorted(rev_orbits)]
    assert len(cyc_orbits) == 28 and len(rev_orbit_list) == 26

    # Evaluate all 26 reversal-invariant degree-6 single-trace contractions over F_1009 on 40 random 6x6 traceless symmetric integer matrix tuples
    p_mod = 1009
    rng_ff = np.random.default_rng(20261207)
    M_ff = np.zeros((40, 26), dtype=np.int64)
    for row_i in range(40):
        mats_X, mats_Y = [], []
        for lst, cnt in [(mats_X, 3), (mats_Y, 7)]:
            for _ in range(cnt):
                A_int = rng_ff.integers(-2, 3, size=(6, 6), dtype=np.int64)
                S_int = A_int + A_int.T
                tr_s = int(np.trace(S_int))
                S_int = (6 * S_int - tr_s * np.eye(6, dtype=np.int64)) % p_mod
                lst.append(S_int)
        for col_j, (p_el, sp_t) in enumerate(rev_orbit_list):
            # Sum over contracted indices (i0, i1, i2) in {0..2} or {0..6}
            ranges = [3 if sp_c == 0 else 7 for sp_c in sp_t]
            slot_info = [None] * 6
            for pair_idx, ((u, v), sp_c) in enumerate(zip(p_el, sp_t)):
                slot_info[u] = (pair_idx, sp_c)
                slot_info[v] = (pair_idx, sp_c)
            acc_mod = 0
            for idx0 in range(ranges[0]):
                for idx1 in range(ranges[1]):
                    for idx2 in range(ranges[2]):
                        idxs = (idx0, idx1, idx2)
                        prod_m = np.eye(6, dtype=np.int64)
                        for sl in range(6):
                            pi, sc = slot_info[sl]
                            mat_sl = mats_X[idxs[pi]] if sc == 0 else mats_Y[idxs[pi]]
                            prod_m = (prod_m @ mat_sl) % p_mod
                        acc_mod = (acc_mod + int(np.trace(prod_m))) % p_mod
            M_ff[row_i, col_j] = acc_mod
    # Exact Gaussian elimination mod 1009
    A_ge = M_ff.copy()
    rank_ff = 0
    for col in range(26):
        piv_r = None
        for r_i in range(rank_ff, 40):
            if A_ge[r_i, col] % p_mod != 0:
                piv_r = r_i
                break
        if piv_r is None:
            continue
        if piv_r != rank_ff:
            A_ge[[rank_ff, piv_r]] = A_ge[[piv_r, rank_ff]]
        inv_p = pow(int(A_ge[rank_ff, col]), p_mod - 2, p_mod)
        A_ge[rank_ff] = (A_ge[rank_ff] * inv_p) % p_mod
        for r_i in range(rank_ff + 1, 40):
            fac = int(A_ge[r_i, col])
            if fac != 0:
                A_ge[r_i] = (A_ge[r_i] - fac * A_ge[rank_ff]) % p_mod
        rank_ff += 1

    return {
        "n_keys_chosen_gram_sd_dict": len(e0),
        "chosen_gram_sd_dictionary_rank": int(sum(deg_ranks.values())),
        "deg_ranks_chosen_dict": deg_ranks,
        "full_deg6_burnside_cyclic_orbits": len(cyc_orbits),
        "full_deg6_burnside_reversal_orbits": len(rev_orbit_list),
        "full_deg6_F1009_exact_rank": int(rank_ff),
        "principal_submatrix_relaxation_dim": 6,
        "max_SO3xSO7_rotation_err": max_so_rot_err,
        "exact_rational_oos_err": max_rat_test_err,
        "analytic_identity_errs": id_errs,
        "commuting_recession_ray_sd_err": comm_ray_sd_err,
    }


def solve_level3_principal_submatrix_clarabel(Omega, alpha_mu=0.5, objective_name="x2", direction="min", enforce_so10=False):
    mX2 = 3.0 * (Omega ** 2) / 32.0
    mY2 = (Omega ** 2) / 32.0
    mu = alpha_mu * Omega
    s = (1.0 / math.sqrt(mX2)) if Omega > 0 else 1.0

    X2 = cp.Variable()
    Y2 = cp.Variable()
    X3 = cp.Variable()
    CX = cp.Variable(nonneg=True)
    CY = cp.Variable(nonneg=True)
    CM = cp.Variable(nonneg=True)
    x2 = (s ** 2) * X2
    y2 = (s ** 2) * Y2
    x3 = (s ** 3) * X3
    cX = (s ** 4) * CX
    cY = (s ** 4) * CY
    cM = (s ** 4) * CM

    mx02 = 12.0 * cX + 42.0 * cM
    my01 = 84.0 * cY + 42.0 * cM
    w5 = -6.0 * mX2 * x3 - 6.0 * mu * cX
    w6X = 12.0 * x2 + 42.0 * y2 - mX2 * mx02 - mu * w5
    w6Y = 84.0 * y2 + 42.0 * x2 - mY2 * my01

    MX = cp.bmat([
        [3.0 * X2,        6.0 * X3,     mx02 / (s ** 2)],
        [6.0 * X3,        6.0 * CX,     w5 / (s ** 3)],
        [mx02 / (s ** 2), w5 / (s ** 3), w6X / (s ** 2)],
    ])
    MY = cp.bmat([[7.0 * Y2, my01 / (s ** 2)], [my01 / (s ** 2), w6Y / (s ** 2)]])
    eq1 = (4.0 * cX + 14.0 * cM + mX2 * x2 + 2.0 * mu * x3 == 1.0)
    eq2 = (12.0 * cY + 6.0 * cM + mY2 * y2 == 1.0)
    cons = [eq1, eq2, MX >> 0, MY >> 0]
    if enforce_so10:
        cons.append(X2 == Y2)
    obj_map = {"x2": X2, "y2": Y2, "x3": X3, "R2_tot": 3.0 * X2 + 7.0 * Y2}
    prob = cp.Problem(
        cp.Minimize(obj_map[objective_name]) if direction == "min" else cp.Maximize(obj_map[objective_name]),
        cons,
    )
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
    assert prob.status == cp.OPTIMAL

    scale_out = (s ** 3) if objective_name == "x3" else (s ** 2)
    sign = 1.0 if direction == "min" else -1.0
    p_val = float(prob.value) * scale_out

    lam1 = float(eq1.dual_value)
    lam2 = float(eq2.dual_value)
    lam3 = float(cons[4].dual_value) if enforce_so10 else 0.0
    ZX = 0.5 * (cons[2].dual_value + cons[2].dual_value.T)
    ZY = 0.5 * (cons[3].dual_value + cons[3].dual_value.T)
    min_Z_eig = min(float(np.min(eigh(ZX, eigvals_only=True))), float(np.min(eigh(ZY, eigvals_only=True))))
    d_val = sign * (-lam1 - lam2) * scale_out

    def eval_lin(v):
        X2v, Y2v, X3v, CXv, CYv, CMv = v
        x2v = (s ** 2) * X2v
        y2v = (s ** 2) * Y2v
        x3v = (s ** 3) * X3v
        cXv = (s ** 4) * CXv
        cYv = (s ** 4) * CYv
        cMv = (s ** 4) * CMv
        mx02v = 12.0 * cXv + 42.0 * cMv
        my01v = 84.0 * cYv + 42.0 * cMv
        w5v = -6.0 * mX2 * x3v - 6.0 * mu * cXv
        w6Xv = 12.0 * x2v + 42.0 * y2v - mX2 * mx02v - mu * w5v
        w6Yv = 84.0 * y2v + 42.0 * x2v - mY2 * my01v
        MXv = np.array([
            [3.0 * X2v, 6.0 * X3v, mx02v / (s ** 2)],
            [6.0 * X3v, 6.0 * CXv, w5v / (s ** 3)],
            [mx02v / (s ** 2), w5v / (s ** 3), w6Xv / (s ** 2)],
        ], dtype=float)
        MYv = np.array([[7.0 * Y2v, my01v / (s ** 2)], [my01v / (s ** 2), w6Yv / (s ** 2)]], dtype=float)
        e1v = 4.0 * cXv + 14.0 * cMv + mX2 * x2v + 2.0 * mu * x3v
        e2v = 12.0 * cYv + 6.0 * cMv + mY2 * y2v
        e3v = (X2v - Y2v) if enforce_so10 else 0.0
        ov = {"x2": X2v, "y2": Y2v, "x3": X3v, "R2_tot": 3.0 * X2v + 7.0 * Y2v}[objective_name]
        return ov, e1v, e2v, e3v, MXv, MYv

    free_res = []
    nonneg_slacks = []
    for k in range(6):
        ek = np.zeros(6, dtype=float)
        ek[k] = 1.0
        ov, e1v, e2v, e3v, MXv, MYv = eval_lin(ek)
        g_k = sign * ov + lam1 * e1v + lam2 * e2v + lam3 * e3v - float(np.sum(ZX * MXv)) - float(np.sum(ZY * MYv))
        if k < 3:
            free_res.append(abs(g_k))
        else:
            nonneg_slacks.append(g_k)

    min_primal_eig = min(
        float(np.min(eigh(0.5 * (MX.value + MX.value.T), eigvals_only=True))),
        float(np.min(eigh(0.5 * (MY.value + MY.value.T), eigvals_only=True))),
        float(CX.value), float(CY.value), float(CM.value),
    )

    def _sylvester_pd_exact(ZXq, ZYq):
        mX1 = ZXq[0][0]
        mX2d = ZXq[0][0] * ZXq[1][1] - ZXq[0][1] * ZXq[1][0]
        mX3d = (
            ZXq[0][0] * (ZXq[1][1] * ZXq[2][2] - ZXq[1][2] * ZXq[2][1])
            - ZXq[0][1] * (ZXq[1][0] * ZXq[2][2] - ZXq[1][2] * ZXq[2][0])
            + ZXq[0][2] * (ZXq[1][0] * ZXq[2][1] - ZXq[1][1] * ZXq[2][0])
        )
        mY1 = ZYq[0][0]
        mY2d = ZYq[0][0] * ZYq[1][1] - ZYq[0][1] * ZYq[1][0]
        return (mX1 > 0) and (mX2d > 0) and (mX3d > 0) and (mY1 > 0) and (mY2d > 0)

    def _eval_lin_unscaled_q(k_idx, mX2_q, mY2_q, mu_q):
        v = [Fraction(0)] * 6
        v[k_idx] = Fraction(1)
        x2q, y2q, x3q, cXq, cYq, cMq = v
        mx02q = 12 * cXq + 42 * cMq
        my01q = 84 * cYq + 42 * cMq
        w5q = -6 * mX2_q * x3q - 6 * mu_q * cXq
        w6Xq = 12 * x2q + 42 * y2q - mX2_q * mx02q - mu_q * w5q
        w6Yq = 84 * y2q + 42 * x2q - mY2_q * my01q
        MXq = [[3 * x2q, 6 * x3q, mx02q], [6 * x3q, 6 * cXq, w5q], [mx02q, w5q, w6Xq]]
        MYq = [[7 * y2q, my01q], [my01q, w6Yq]]
        e1q = 4 * cXq + 14 * cMq + mX2_q * x2q + 2 * mu_q * x3q
        e2q = 12 * cYq + 6 * cMq + mY2_q * y2q
        ovq = {"x2": x2q, "y2": y2q, "x3": x3q, "R2_tot": 3 * x2q + 7 * y2q}[objective_name]
        return ovq, e1q, e2q, MXq, MYq

    def _conservative_float_from_q(val_q, dir_str):
        vf = float(val_q)
        if dir_str == "min":
            while Fraction(vf) > val_q:
                vf = math.nextafter(vf, -math.inf)
            assert Fraction(vf) <= val_q
        else:
            while Fraction(vf) < val_q:
                vf = math.nextafter(vf, math.inf)
            assert Fraction(vf) >= val_q
        return vf

    # Unified exact rational linear-projection dual certification across ALL 31 Sylvester PD solves
    # (both subcritical 25 and supercritical 6), with ZERO unformalized primal-box penalty:
    # g_0 == g_1 == g_2 == 0 and g_3, g_4, g_5 > 0 directly satisfy Lean's finite_dim_sdp_weak_duality.
    dual_cert_exact = None
    if Omega == 0.0 and objective_name == "x2" and direction == "min" and enforce_so10:
        u_a = sp.Matrix([1 / sp.sqrt(6), 0, -1 / (6 * sp.sqrt(3))])
        ZX_sym = u_a * u_a.T
        l1_s, l3_s = -1 / sp.sqrt(18), -sp.Rational(7, 18)
        for k in range(6):
            ovq, e1q, _, MXq, _ = _eval_lin_unscaled_q(k, Fraction(0), Fraction(0), Fraction(0))
            MX_s = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in row] for row in MXq])
            e3_s = sp.Integer(1) if k == 0 else (sp.Integer(-1) if k == 1 else sp.Integer(0))
            g_s = sp.simplify(sp.Rational(ovq.numerator, ovq.denominator) + l1_s * sp.Rational(e1q.numerator, e1q.denominator) + l3_s * e3_s - sp.trace(ZX_sym * MX_s))
            assert g_s == 0
        vf = 1.0 / math.sqrt(18.0)
        while 18 * Fraction(vf) * Fraction(vf) > 1:
            vf = math.nextafter(vf, -math.inf)
        dual_bound_rigorous = vf
        dual_rig_method = "exact_symbolic_sympy_rank1_dual_cert"
        dual_rig_free_res = 0.0
        dual_rig_min_Z = 0.0
        dual_cert_exact = {
            "type": "symbolic_rank1",
            "exact_bound": "1/sqrt(18)",
            "lambda1": "-1/sqrt(18)",
            "lambda3_so10": "-7/18",
            "u_X": ["1/sqrt(6)", "0", "-1/(6*sqrt(3))"],
            "slacks": ["0", "0", "0"],
        }
    elif Omega == 0.0 and objective_name == "R2_tot" and direction == "min" and (not enforce_so10):
        u_x = sp.Matrix([1 / sp.sqrt(2), 0, -sp.Rational(1, 6)])
        u_y = sp.Matrix([1 / sp.sqrt(2), -sp.Rational(1, 6)])
        ZX_sym = u_x * u_x.T
        ZY_sym = u_y * u_y.T
        l1_s, l2_s = -3 / sp.sqrt(18), -7 / sp.sqrt(18)
        for k in range(6):
            ovq, e1q, e2q, MXq, MYq = _eval_lin_unscaled_q(k, Fraction(0), Fraction(0), Fraction(0))
            MX_s = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in row] for row in MXq])
            MY_s = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in row] for row in MYq])
            g_s = sp.simplify(
                sp.Rational(ovq.numerator, ovq.denominator)
                + l1_s * sp.Rational(e1q.numerator, e1q.denominator)
                + l2_s * sp.Rational(e2q.numerator, e2q.denominator)
                - sp.trace(ZX_sym * MX_s) - sp.trace(ZY_sym * MY_s)
            )
            assert g_s == 0
        vf = 10.0 / math.sqrt(18.0)
        while 18 * Fraction(vf) * Fraction(vf) > 100:
            vf = math.nextafter(vf, -math.inf)
        dual_bound_rigorous = vf
        dual_rig_method = "exact_symbolic_sympy_rank1_dual_cert"
        dual_rig_free_res = 0.0
        dual_rig_min_Z = 0.0
        dual_cert_exact = {
            "type": "symbolic_rank1",
            "exact_bound": "10/sqrt(18)",
            "lambda1": "-3/sqrt(18)",
            "lambda2": "-7/sqrt(18)",
            "u_X": ["1/sqrt(2)", "0", "-1/6"],
            "u_Y": ["1/sqrt(2)", "-1/6"],
            "slacks": ["0", "0", "0"],
        }
    elif Omega > 0.0 and objective_name == "y2" and direction == "max" and (not enforce_so10):
        Om_q = Fraction(Omega).limit_denominator(10000)
        mX2_q = Fraction(3, 32) * Om_q * Om_q
        mY2_q = Fraction(1, 32) * Om_q * Om_q
        mu_q = Fraction(alpha_mu).limit_denominator(10000) * Om_q
        l2_q = Fraction(1) / mY2_q
        gk_q_lin = []
        for k in range(6):
            ovq, _, e2q, _, _ = _eval_lin_unscaled_q(k, mX2_q, mY2_q, mu_q)
            gk_q = -ovq + l2_q * e2q
            assert (gk_q == 0) if k < 3 else (gk_q >= 0)
            gk_q_lin.append(gk_q)
        dual_bound_rigorous = _conservative_float_from_q(l2_q, "max")
        dual_rig_method = "exact_rational_linear_dual_cert"
        dual_rig_free_res = 0.0
        dual_rig_min_Z = 0.0
        dual_cert_exact = {
            "type": "rational_linear",
            "exact_bound": str(l2_q),
            "lambda1": "0",
            "lambda2": str(l2_q),
            "slacks": [str(gk_q_lin[3]), str(gk_q_lin[4]), str(gk_q_lin[5])],
        }
    else:
        Om_q = Fraction(Omega).limit_denominator(10000)
        amu_q = Fraction(alpha_mu).limit_denominator(10000)
        mX2_q = Fraction(3, 32) * Om_q * Om_q
        mY2_q = Fraction(1, 32) * Om_q * Om_q
        mu_q = amu_q * Om_q
        sign_q = Fraction(1) if direction == "min" else Fraction(-1)

        eps_in = 1e-8
        dl1 = cp.Variable()
        dl2 = cp.Variable()
        dZX = cp.Variable((3, 3), symmetric=True)
        dZY = cp.Variable((2, 2), symmetric=True)
        dcons = [dZX >> eps_in * np.eye(3), dZY >> eps_in * np.eye(2)]
        A_free = np.zeros((3, 11), dtype=float)
        b_free = np.zeros(3, dtype=float)
        for k in range(6):
            ek = np.zeros(6, dtype=float)
            ek[k] = 1.0
            ov, e1v, e2v, _, MXv, MYv = eval_lin(ek)
            gk = sign * ov + dl1 * e1v + dl2 * e2v - cp.sum(cp.multiply(dZX, MXv)) - cp.sum(cp.multiply(dZY, MYv))
            if k < 3:
                dcons.append(gk == 0.0)
                A_free[k] = [
                    e1v, e2v,
                    -MXv[0, 0], -2.0 * MXv[0, 1], -2.0 * MXv[0, 2], -MXv[1, 1], -2.0 * MXv[1, 2], -MXv[2, 2],
                    -MYv[0, 0], -2.0 * MYv[0, 1], -MYv[1, 1],
                ]
                b_free[k] = -sign * ov
            else:
                dcons.append(gk >= eps_in)
        dprob = cp.Problem(cp.Maximize(-dl1 - dl2), dcons)
        dprob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
        assert dprob.status == cp.OPTIMAL
        Zxv = 0.5 * (dZX.value + dZX.value.T)
        Zyv = 0.5 * (dZY.value + dZY.value.T)
        w = np.array([
            float(dl1.value), float(dl2.value),
            Zxv[0, 0], Zxv[0, 1], Zxv[0, 2], Zxv[1, 1], Zxv[1, 2], Zxv[2, 2],
            Zyv[0, 0], Zyv[0, 1], Zyv[1, 1],
        ], dtype=float)
        w = w - A_free.T @ np.linalg.solve(A_free @ A_free.T, A_free @ w - b_free)
        l1p, l2p = float(w[0]), float(w[1])
        ZXp = np.array([[w[2], w[3], w[4]], [w[3], w[5], w[6]], [w[4], w[6], w[7]]], dtype=float)
        ZYp = np.array([[w[8], w[9]], [w[9], w[10]]], dtype=float)
        DX_u = np.diag([1.0 / s, 1.0 / (s ** 2), 1.0 / s])
        DY_u = np.diag([1.0 / s, 1.0 / s])
        ZXu = 0.5 * ((DX_u @ ZXp @ DX_u) + (DX_u @ ZXp @ DX_u).T) * scale_out
        ZYu = 0.5 * ((DY_u @ ZYp @ DY_u) + (DY_u @ ZYp @ DY_u).T) * scale_out
        w_q = [
            Fraction(float(l1p * scale_out)), Fraction(float(l2p * scale_out)),
            Fraction(float(ZXu[0, 0])), Fraction(float(ZXu[0, 1])), Fraction(float(ZXu[0, 2])),
            Fraction(float(ZXu[1, 1])), Fraction(float(ZXu[1, 2])), Fraction(float(ZXu[2, 2])),
            Fraction(float(ZYu[0, 0])), Fraction(float(ZYu[0, 1])), Fraction(float(ZYu[1, 1])),
        ]
        A_q, b_q = [], []
        for k in range(3):
            ovq, e1q, e2q, MXq, MYq = _eval_lin_unscaled_q(k, mX2_q, mY2_q, mu_q)
            A_q.append([
                e1q, e2q,
                -MXq[0][0], -2 * MXq[0][1], -2 * MXq[0][2], -MXq[1][1], -2 * MXq[1][2], -MXq[2][2],
                -MYq[0][0], -2 * MYq[0][1], -MYq[1][1],
            ])
            b_q.append(-sign_q * ovq)
        for row_idx, col_idx in enumerate([2, 8, 3]):
            lhs_rest = sum(A_q[row_idx][j] * w_q[j] for j in range(11) if j != col_idx)
            w_q[col_idx] = (b_q[row_idx] - lhs_rest) / A_q[row_idx][col_idx]
        l1q, l2q = w_q[0], w_q[1]
        ZXq = [[w_q[2], w_q[3], w_q[4]], [w_q[3], w_q[5], w_q[6]], [w_q[4], w_q[6], w_q[7]]]
        ZYq = [[w_q[8], w_q[9]], [w_q[9], w_q[10]]]
        assert _sylvester_pd_exact(ZXq, ZYq)
        g_q_all = []
        for k in range(6):
            ovq, e1q, e2q, MXq, MYq = _eval_lin_unscaled_q(k, mX2_q, mY2_q, mu_q)
            trX = sum(ZXq[i][j] * MXq[i][j] for i in range(3) for j in range(3))
            trY = sum(ZYq[i][j] * MYq[i][j] for i in range(2) for j in range(2))
            g_q_all.append(sign_q * ovq + l1q * e1q + l2q * e2q - trX - trY)
        assert g_q_all[0] == 0 and g_q_all[1] == 0 and g_q_all[2] == 0
        assert g_q_all[3] > 0 and g_q_all[4] > 0 and g_q_all[5] > 0
        dual_bound_q = sign_q * (-l1q - l2q)
        dual_bound_rigorous = _conservative_float_from_q(dual_bound_q, direction)
        dual_rig_method = "exact_rational_linear_proj_sylvester_pd_cert"
        dual_rig_free_res = 0.0
        ZXq_f = np.array([[float(c) for c in row] for row in ZXq], dtype=float)
        ZYq_f = np.array([[float(c) for c in row] for row in ZYq], dtype=float)
        dual_rig_min_Z = min(float(np.min(eigh(ZXq_f, eigvals_only=True))), float(np.min(eigh(ZYq_f, eigvals_only=True))))
        dual_cert_exact = {
            "type": "rational_sylvester_pd",
            "exact_bound": str(dual_bound_q),
            "lambda1": str(l1q),
            "lambda2": str(l2q),
            "ZX_upper": [str(w_q[2]), str(w_q[3]), str(w_q[4]), str(w_q[5]), str(w_q[6]), str(w_q[7])],
            "ZY_upper": [str(w_q[8]), str(w_q[9]), str(w_q[10])],
            "slacks": [str(g_q_all[3]), str(g_q_all[4]), str(g_q_all[5])],
        }

    assert sign * (p_val - dual_bound_rigorous) >= -1e-10
    return {
        "status": str(prob.status),
        "opt_val": p_val,
        "dual_cert_val": d_val,
        "dual_bound_rigorous": float(dual_bound_rigorous),
        "dual_rigorous_method": dual_rig_method,
        "dual_certificate_exact": dual_cert_exact,
        "dual_rigorous_gap": abs(p_val - float(dual_bound_rigorous)),
        "dual_rigorous_free_res": dual_rig_free_res,
        "dual_rigorous_min_Z_eig": dual_rig_min_Z,
        "primal_dual_gap": abs(p_val - d_val),
        "dual_free_stationarity_res": float(max(free_res)),
        "dual_nonneg_min_slack": float(min(nonneg_slacks)),
        "dual_min_Z_eig": min_Z_eig,
        "primal_min_eig": min_primal_eig,
        "is_unbounded": bool(prob.status != cp.OPTIMAL),
    }


def pure_numpy_scipy_level3_crosscheck(Omega, alpha_mu=0.5, objective_name="x2", direction="min"):
    mX2 = 3.0 * (Omega ** 2) / 32.0
    mY2 = (Omega ** 2) / 32.0
    mu = alpha_mu * Omega
    sign = 1.0 if direction == "min" else -1.0

    def unpack(v):
        x2, y2, x3, cM = v
        cX = 0.25 * (1.0 - 14.0 * cM - mX2 * x2 - 2.0 * mu * x3)
        cY = (1.0 - 6.0 * cM - mY2 * y2) / 12.0
        mx02 = 12.0 * cX + 42.0 * cM
        my01 = 84.0 * cY + 42.0 * cM
        w5 = -6.0 * mX2 * x3 - 6.0 * mu * cX
        w6X = 12.0 * x2 + 42.0 * y2 - mX2 * mx02 - mu * w5
        w6Y = 84.0 * y2 + 42.0 * x2 - mY2 * my01
        MX = np.array([[3.0 * x2, 6.0 * x3, mx02], [6.0 * x3, 6.0 * cX, w5], [mx02, w5, w6X]], dtype=float)
        MY = np.array([[7.0 * y2, my01], [my01, w6Y]], dtype=float)
        return x2, y2, x3, cX, cY, cM, MX, MY

    def obj(v):
        return sign * {"x2": v[0], "y2": v[1], "x3": v[2]}[objective_name]

    cons = [
        {"type": "ineq", "fun": lambda v: unpack(v)[3]},
        {"type": "ineq", "fun": lambda v: unpack(v)[4]},
        {"type": "ineq", "fun": lambda v: float(np.min(eigh(unpack(v)[6], eigvals_only=True)))},
        {"type": "ineq", "fun": lambda v: float(np.min(eigh(unpack(v)[7], eigvals_only=True)))},
    ]
    x2_0 = 0.85 / mX2
    y2_0 = 0.75 / mY2
    bnds = [(0.0, 2.0 / (mX2 - mu ** 2 / 8.0)), (0.0, 1.5 / mY2), (-5.0, 5.0), (0.0, 1.0 / 6.0)]
    starts = [
        np.array([x2_0, y2_0, -0.5 * mu * (x2_0 ** 3), 0.005]),
        np.array([0.5 * x2_0, 0.6 * y2_0, 0.0, 0.02]),
        np.array([0.95 * x2_0, 0.9 * y2_0, -mu * (x2_0 ** 3), 0.001]),
    ]
    best = math.inf
    for v0 in starts:
        res = minimize(obj, v0, method="SLSQP", bounds=bnds, constraints=cons, options={"ftol": 1e-13, "maxiter": 1000})
        x2, y2, x3, cX, cY, cM, MX, MY = unpack(res.x)
        if (res.fun < best and cX >= -1e-7 and cY >= -1e-7 and cM >= -1e-7
                and np.min(eigh(MX, eigvals_only=True)) >= -1e-7
                and np.min(eigh(MY, eigvals_only=True)) >= -1e-7):
            best = float(res.fun)
    return sign * best


def perturbative_large_omega_benchmark(Omega, alpha_mu=0.5):
    mX2 = 3.0 * (Omega ** 2) / 32.0
    mY2 = (Omega ** 2) / 32.0
    mu = alpha_mu * Omega
    x2_0 = 1.0 / mX2
    y2_0 = 1.0 / mY2
    x3_1 = -mu * (x2_0 ** 3)
    x2_1 = x2_0 * (1.0 - 4.0 * (x2_0 ** 2) - 14.0 * x2_0 * y2_0 + 2.0 * (mu ** 2) * (x2_0 ** 3))
    y2_1 = y2_0 * (1.0 - 12.0 * (y2_0 ** 2) - 6.0 * x2_0 * y2_0)
    return {"x2_tree": x2_0, "y2_tree": y2_0, "x2_1loop": x2_1, "y2_1loop": y2_1, "x3_1loop": x3_1}


def finite_N_mc_benchmark(N_mat, Omega, alpha_mu=0.5, n_therm=1500, n_meas=4000, seed=20260941):
    rng = np.random.default_rng(seed)
    mX2 = 3.0 * (Omega ** 2) / 32.0
    mY2 = (Omega ** 2) / 32.0
    mu = alpha_mu * Omega
    sig_X = 1.0 / math.sqrt(N_mat * max(mX2, 1.0))
    sig_Y = 1.0 / math.sqrt(N_mat * max(mY2, 1.0))
    Xs = [sig_X * herm(rng.standard_normal((N_mat, N_mat)) + 1j * rng.standard_normal((N_mat, N_mat))) for _ in range(3)]
    Ys = [sig_Y * herm(rng.standard_normal((N_mat, N_mat)) + 1j * rng.standard_normal((N_mat, N_mat))) for _ in range(7)]

    def calc_S(Xs_l, Ys_l):
        s_q = 0.0
        for i in range(3):
            for j in range(i + 1, 3):
                c = Xs_l[i] @ Xs_l[j] - Xs_l[j] @ Xs_l[i]
                s_q += -0.5 * float(np.real(np.trace(c @ c)))
        for i in range(3):
            for p in range(7):
                c = Xs_l[i] @ Ys_l[p] - Ys_l[p] @ Xs_l[i]
                s_q += -0.5 * float(np.real(np.trace(c @ c)))
        for p in range(7):
            for q in range(p + 1, 7):
                c = Ys_l[p] @ Ys_l[q] - Ys_l[q] @ Ys_l[p]
                s_q += -0.5 * float(np.real(np.trace(c @ c)))
        s_m = 0.5 * mX2 * sum(float(np.real(np.trace(X @ X))) for X in Xs_l)
        s_m += 0.5 * mY2 * sum(float(np.real(np.trace(Y @ Y))) for Y in Ys_l)
        c23 = Xs_l[1] @ Xs_l[2] - Xs_l[2] @ Xs_l[1]
        s_my = float(np.real(1j * mu * np.trace(Xs_l[0] @ c23)))
        return N_mat * (s_q + s_m + s_my)

    S_cur = calc_S(Xs, Ys)
    step_X = (0.55 if N_mat <= 3 else 0.35) * sig_X
    step_Y = (0.55 if N_mat <= 3 else 0.35) * sig_Y
    acc = 0
    tot = 0
    x2_arr, y2_arr, x3_arr, sd1_arr, sd2_arr = [], [], [], [], []
    for sw in range(n_therm + n_meas):
        for i in range(3):
            dM = step_X * herm(rng.standard_normal((N_mat, N_mat)) + 1j * rng.standard_normal((N_mat, N_mat)))
            X_old = Xs[i]
            Xs[i] = X_old + dM
            S_new = calc_S(Xs, Ys)
            dS = S_new - S_cur
            tot += 1
            if dS <= 0.0 or rng.random() < math.exp(-dS):
                S_cur = S_new
                acc += 1
            else:
                Xs[i] = X_old
        for p in range(7):
            dM = step_Y * herm(rng.standard_normal((N_mat, N_mat)) + 1j * rng.standard_normal((N_mat, N_mat)))
            Y_old = Ys[p]
            Ys[p] = Y_old + dM
            S_new = calc_S(Xs, Ys)
            dS = S_new - S_cur
            tot += 1
            if dS <= 0.0 or rng.random() < math.exp(-dS):
                S_cur = S_new
                acc += 1
            else:
                Ys[p] = Y_old
        if sw >= n_therm:
            x2_v = sum(float(np.real(np.trace(X @ X))) for X in Xs) / (3.0 * N_mat)
            y2_v = sum(float(np.real(np.trace(Y @ Y))) for Y in Ys) / (7.0 * N_mat)
            x3_v = float(np.real(1j * np.trace(Xs[0] @ (Xs[1] @ Xs[2] - Xs[2] @ Xs[1])))) / (2.0 * N_mat)
            q_xx = sum(-float(np.real(np.trace((Xs[i] @ Xs[j] - Xs[j] @ Xs[i]) @ (Xs[i] @ Xs[j] - Xs[j] @ Xs[i])))) for i in range(3) for j in range(i + 1, 3))
            q_xy = sum(-float(np.real(np.trace((Xs[i] @ Ys[p] - Ys[p] @ Xs[i]) @ (Xs[i] @ Ys[p] - Ys[p] @ Xs[i])))) for i in range(3) for p in range(7))
            q_yy = sum(-float(np.real(np.trace((Ys[p] @ Ys[q] - Ys[q] @ Ys[p]) @ (Ys[p] @ Ys[q] - Ys[q] @ Ys[p])))) for p in range(7) for q in range(p + 1, 7))
            sd1_v = (2.0 * q_xx + q_xy) / (3.0 * N_mat) + mX2 * x2_v + 2.0 * mu * x3_v
            sd2_v = (2.0 * q_yy + q_xy) / (7.0 * N_mat) + mY2 * y2_v
            x2_arr.append(x2_v)
            y2_arr.append(y2_v)
            x3_arr.append(x3_v)
            sd1_arr.append(sd1_v)
            sd2_arr.append(sd2_v)

    def mean_se(arr):
        a = np.array(arr)
        blks = a.reshape(20, -1).mean(axis=1)
        return float(np.mean(a)), float(np.std(blks, ddof=1) / math.sqrt(20.0))

    return {
        "N": N_mat, "Omega": Omega, "acc_rate": acc / tot,
        "x2": list(mean_se(x2_arr)), "y2": list(mean_se(y2_arr)), "x3": list(mean_se(x3_arr)),
        "finite_N_SD1_target_1": list(mean_se(sd1_arr)),
        "finite_N_SD2_target_1": list(mean_se(sd2_arr)),
    }


def audit_level3_bootstrap():
    fr_meta = verify_so3xso7_moment_algebra_identities()
    subcrit_cases = [
        (4.0, 0.5, "subcrit_Om4"),
        (8.0, 0.5, "subcrit_Om8"),
        (12.0, 0.5, "subcrit_Om12"),
        (16.0, 0.5, "subcrit_Om16"),
        (8.0, 0.0, "mass_only_Om8"),
    ]
    sdp_scan = []
    all_l3_bounded_solves = []

    for Om, amu, label in subcrit_cases:
        l2_x2_lo = solve_level2_sdp_clarabel(Om, amu, "x2", "min")
        l2_x2_hi = solve_level2_sdp_clarabel(Om, amu, "x2", "max")
        l2_y2_lo = solve_level2_sdp_clarabel(Om, amu, "y2", "min")
        l2_y2_hi = solve_level2_sdp_clarabel(Om, amu, "y2", "max")
        l3_x2_lo = solve_level3_principal_submatrix_clarabel(Om, amu, "x2", "min")
        l3_x2_hi = solve_level3_principal_submatrix_clarabel(Om, amu, "x2", "max")
        l3_y2_lo = solve_level3_principal_submatrix_clarabel(Om, amu, "y2", "min")
        l3_y2_hi = solve_level3_principal_submatrix_clarabel(Om, amu, "y2", "max")
        l3_x3_lo = solve_level3_principal_submatrix_clarabel(Om, amu, "x3", "min")
        l3_x3_hi = solve_level3_principal_submatrix_clarabel(Om, amu, "x3", "max")
        row_l3 = [l3_x2_lo, l3_x2_hi, l3_y2_lo, l3_y2_hi, l3_x3_lo, l3_x3_hi]
        all_l3_bounded_solves.extend(row_l3)
        pert = perturbative_large_omega_benchmark(Om, amu) if Om >= 8.0 else None

        scipy_cc = None
        if label in ("subcrit_Om8", "subcrit_Om12", "mass_only_Om8"):
            sc2_x2_lo = pure_numpy_scipy_level2_crosscheck(Om, amu, "x2", "min")
            sc2_x2_hi = pure_numpy_scipy_level2_crosscheck(Om, amu, "x2", "max")
            sc2_y2_lo = pure_numpy_scipy_level2_crosscheck(Om, amu, "y2", "min")
            sc2_y2_hi = pure_numpy_scipy_level2_crosscheck(Om, amu, "y2", "max")
            sc3_x2_lo = pure_numpy_scipy_level3_crosscheck(Om, amu, "x2", "min")
            sc3_x2_hi = pure_numpy_scipy_level3_crosscheck(Om, amu, "x2", "max")
            sc3_y2_lo = pure_numpy_scipy_level3_crosscheck(Om, amu, "y2", "min")
            sc3_y2_hi = pure_numpy_scipy_level3_crosscheck(Om, amu, "y2", "max")
            scipy_cc = {
                "L2_max_diff": max(
                    abs(sc2_x2_lo - l2_x2_lo["opt_val"]), abs(sc2_x2_hi - l2_x2_hi["opt_val"]),
                    abs(sc2_y2_lo - l2_y2_lo["opt_val"]), abs(sc2_y2_hi - l2_y2_hi["opt_val"]),
                ),
                "L3_x2_lo_diff": abs(sc3_x2_lo - l3_x2_lo["opt_val"]),
                "L3_x2_hi_diff": abs(sc3_x2_hi - l3_x2_hi["opt_val"]),
                "L3_y2_lo_diff": abs(sc3_y2_lo - l3_y2_lo["opt_val"]),
                "L3_y2_hi_diff": abs(sc3_y2_hi - l3_y2_hi["opt_val"]),
            }

        sdp_scan.append({
            "label": label, "regime": "subcritical_confining", "Omega": Om, "alpha_mu": amu,
            "L2_x2": [l2_x2_lo["opt_val"], l2_x2_hi["opt_val"]],
            "L2_y2": [l2_y2_lo["opt_val"], l2_y2_hi["opt_val"]],
            "L3_x2": [l3_x2_lo["opt_val"], l3_x2_hi["opt_val"]],
            "L3_x2_rigorous_interval": [l3_x2_lo["dual_bound_rigorous"], l3_x2_hi["dual_bound_rigorous"]],
            "L3_y2": [l3_y2_lo["opt_val"], l3_y2_hi["opt_val"]],
            "L3_y2_rigorous_interval": [l3_y2_lo["dual_bound_rigorous"], l3_y2_hi["dual_bound_rigorous"]],
            "L3_x3": [l3_x3_lo["opt_val"], l3_x3_hi["opt_val"]],
            "L3_x3_rigorous_interval": [l3_x3_lo["dual_bound_rigorous"], l3_x3_hi["dual_bound_rigorous"]],
            "L3_all_optimal": bool(all(r["status"] == "optimal" for r in row_l3)),
            "L3_max_dual_gap": max(r["primal_dual_gap"] for r in row_l3),
            "L3_max_rigorous_gap": max(r["dual_rigorous_gap"] for r in row_l3),
            "dual_certificate_exact": {
                "x2_min": l3_x2_lo["dual_certificate_exact"],
                "x2_max": l3_x2_hi["dual_certificate_exact"],
                "y2_min": l3_y2_lo["dual_certificate_exact"],
                "y2_max": l3_y2_hi["dual_certificate_exact"],
                "x3_min": l3_x3_lo["dual_certificate_exact"],
                "x3_max": l3_x3_hi["dual_certificate_exact"],
            },
            "pert_benchmark": pert,
            "pure_scipy_crosscheck": scipy_cc,
        })

    l3_m_so10 = solve_level3_principal_submatrix_clarabel(0.0, 0.0, "x2", "min", enforce_so10=True)
    l3_m_r2 = solve_level3_principal_submatrix_clarabel(0.0, 0.0, "R2_tot", "min", enforce_so10=False)
    all_l3_bounded_solves.extend([l3_m_so10, l3_m_r2])

    massless_asymptotic_zero_witness = []
    for y2_w in [10.0, 100.0, 1000.0]:
        x2_w = 1.0 / (14.0 * y2_w) + 1e-12
        MX_w = np.array([[3.0 * x2_w, 0.0, 3.0], [0.0, 1.5, 0.0], [3.0, 0.0, 12.0 * x2_w + 42.0 * y2_w]])
        MY_w = np.array([[7.0 * y2_w, 7.0], [7.0, 84.0 * y2_w + 42.0 * x2_w]])
        massless_asymptotic_zero_witness.append({
            "y2": y2_w, "x2": x2_w,
            "min_eig_MX": float(np.min(eigh(MX_w, eigvals_only=True))),
            "min_eig_MY": float(np.min(eigh(MY_w, eigvals_only=True))),
        })

    def verify_level2_runaway_witness(Om_w, amu_w, x2_w=1.0e4):
        mX2_w = 3.0 * (Om_w ** 2) / 32.0
        mY2_w = (Om_w ** 2) / 32.0
        mu_w = amu_w * Om_w
        if Om_w == 0.0:
            x3_w, y2_w, cM_w = 0.0, x2_w, 0.01
            cX_w = (1.0 - 14.0 * cM_w) / 4.0
            cY_w = (1.0 - 6.0 * cM_w) / 12.0
        else:
            x3_w = -(mu_w / 8.0) * x2_w
            y2_w = 0.5 / mY2_w
            cM_w = 0.01
            cX_w = 0.25 * (1.0 - 14.0 * cM_w - mX2_w * x2_w - 2.0 * mu_w * x3_w)
            cY_w = (1.0 - 6.0 * cM_w - mY2_w * y2_w) / 12.0
        sX_w = 4.0 * (x2_w ** 2) + cX_w + 10.0
        sY_w = 4.0 * (y2_w ** 2) + cY_w + 10.0
        sM_w = 2.0 * x2_w * y2_w + cM_w
        x4b_w, x4c_w = 0.5 * (sX_w + cX_w), 0.5 * (sX_w - cX_w)
        y4b_w, y4c_w = 0.5 * (sY_w + cY_w), 0.5 * (sY_w - cY_w)
        m4b_w, m4c_w = 0.5 * (sM_w + cM_w), 0.5 * (sM_w - cM_w)
        M0_w = np.array([
            [1.0, 3.0 * x2_w, 7.0 * y2_w],
            [3.0 * x2_w, 12.0 * x4b_w + 3.0 * x4c_w, 21.0 * m4b_w],
            [7.0 * y2_w, 21.0 * m4b_w, 56.0 * y4b_w + 7.0 * y4c_w],
        ])
        MX_w = np.array([[x2_w, 2.0 * x3_w], [2.0 * x3_w, 2.0 * cX_w]])
        M5_w = np.array([
            [1.0, x2_w, x2_w, y2_w, y2_w],
            [x2_w, 2.0 * x4b_w + x4c_w, x4b_w, m4b_w, m4b_w],
            [x2_w, x4b_w, 2.0 * x4b_w + x4c_w, m4b_w, m4b_w],
            [y2_w, m4b_w, m4b_w, 2.0 * y4b_w + y4c_w, y4b_w],
            [y2_w, m4b_w, m4b_w, y4b_w, 2.0 * y4b_w + y4c_w],
        ])
        min_ev = min(
            float(np.min(eigh(M0_w, eigvals_only=True))),
            float(np.min(eigh(MX_w, eigvals_only=True))),
            float(np.min(eigh(M5_w, eigvals_only=True))),
            cX_w, cY_w, cM_w, sX_w, sY_w, sM_w, y2_w,
        )
        sd1_r = abs(4.0 * cX_w + 14.0 * cM_w + mX2_w * x2_w + 2.0 * mu_w * x3_w - 1.0)
        sd2_r = abs(12.0 * cY_w + 6.0 * cM_w + mY2_w * y2_w - 1.0)
        assert min_ev > 0.0 and max(sd1_r, sd2_r) < 1e-11
        return {"x2_witness": x2_w, "min_psd_eig_all6_blocks": min_ev, "sd_max_res": max(sd1_r, sd2_r)}

    l2_m_x2_lo = solve_level2_sdp_clarabel(0.0, 0.0, "x2", "min")
    l2_m_x2_hi = solve_level2_sdp_clarabel(0.0, 0.0, "x2", "max")
    l2_m_y2_lo = solve_level2_sdp_clarabel(0.0, 0.0, "y2", "min")
    l2_m_witness = verify_level2_runaway_witness(0.0, 0.0, x2_w=1.0e4)

    massless_theorem = {
        "SO10_x2_min": l3_m_so10["opt_val"],
        "SO10_x2_min_dual_bound_rigorous": l3_m_so10["dual_bound_rigorous"],
        "SO10_exact_1_over_sqrt18": 1.0 / math.sqrt(18.0),
        "SO10_analytic_err": abs(l3_m_so10["opt_val"] - 1.0 / math.sqrt(18.0)),
        "SO10_dual_gap": l3_m_so10["primal_dual_gap"],
        "SO3xSO7_R2_tot_min": l3_m_r2["opt_val"],
        "SO3xSO7_R2_tot_min_dual_bound_rigorous": l3_m_r2["dual_bound_rigorous"],
        "SO3xSO7_exact_10_over_sqrt18": 10.0 / math.sqrt(18.0),
        "SO3xSO7_analytic_err": abs(l3_m_r2["opt_val"] - 10.0 / math.sqrt(18.0)),
        "SO3xSO7_dual_gap": l3_m_r2["primal_dual_gap"],
        "dual_certificate_exact": {
            "SO10_x2_min": l3_m_so10["dual_certificate_exact"],
            "SO3xSO7_R2_tot_min": l3_m_r2["dual_certificate_exact"],
        },
        "SO3xSO7_individual_x2_infimum_is_zero": bool(
            all(w["min_eig_MX"] > 0.0 and w["min_eig_MY"] > 0.0 for w in massless_asymptotic_zero_witness)
            and massless_asymptotic_zero_witness[-1]["x2"] < 1e-4
        ),
        "asymptotic_x2_to_0_witness": massless_asymptotic_zero_witness,
        "L2_massless_bounded_unbounded_check": {
            "L2_x2_min": l2_m_x2_lo["opt_val"],
            "L2_y2_min": l2_m_y2_lo["opt_val"],
            "L2_x2_max_is_unbounded": l2_m_x2_hi["is_unbounded"],
            "L2_runaway_witness": l2_m_witness,
        },
    }

    # Exact closed-form analytical Sylvester proof of supercritical unboundedness for ALL t > 0, Omega > 0:
    # Curve: x2 = t, x3 = -Omega*t/8, y2 = 32/Omega^2, cX = 1/4 + 5*Omega^2*t/128, cY = 0, cM = 0.
    t_s, Om_s = sp.symbols("t Omega", positive=True)
    mX2_s, mY2_s, mu_s = sp.Rational(3, 32) * Om_s ** 2, sp.Rational(1, 32) * Om_s ** 2, Om_s
    x2_s = t_s
    x3_s = -Om_s * t_s / 8
    y2_s = 32 / (Om_s ** 2)
    cX_s = sp.Rational(1, 4) + sp.Rational(5, 128) * (Om_s ** 2) * t_s
    eq1_s_resid = sp.simplify(4 * cX_s + mX2_s * x2_s + 2 * mu_s * x3_s - 1)
    eq2_s_resid = sp.simplify(mY2_s * y2_s - 1)
    mx02_s = 12 * cX_s
    w5_s = -6 * mX2_s * x3_s - 6 * mu_s * cX_s
    w6X_s = 12 * x2_s + 42 * y2_s - mX2_s * mx02_s - mu_s * w5_s
    w6Y_s = 84 * y2_s + 42 * x2_s
    MX_s = sp.Matrix([[3 * x2_s, 6 * x3_s, mx02_s], [6 * x3_s, 6 * cX_s, w5_s], [mx02_s, w5_s, w6X_s]])
    MY_s = sp.Matrix([[7 * y2_s, 0], [0, w6Y_s]])
    mX1_s = sp.expand(MX_s[0, 0])
    mX2_det_s = sp.expand(MX_s[:2, :2].det())
    mX3_det_s = sp.expand(MX_s.det())
    mY2_det_s = sp.expand(MY_s.det())
    # Verify all polynomial coefficients are strictly positive for ALL Omega > 0 and ALL t = 1 + s >= 1 (s >= 0)!
    s_shift = sp.Symbol("s_shift", nonnegative=True)
    mX3_num = sp.Poly(sp.expand(((Om_s ** 2) * mX3_det_s).subs(t_s, 1 + s_shift)), s_shift, Om_s)
    mX2_num = sp.Poly(sp.expand(mX2_det_s.subs(t_s, 1 + s_shift)), s_shift, Om_s)
    mY2_num = sp.Poly(sp.expand(((Om_s ** 4) * mY2_det_s).subs(t_s, 1 + s_shift)), s_shift, Om_s)
    supercrit_analytic_unbounded_exact = bool(
        eq1_s_resid == 0
        and eq2_s_resid == 0
        and all(c > 0 for c in mX2_num.coeffs())
        and all(c > 0 for c in mX3_num.coeffs())
        and all(c > 0 for c in mY2_num.coeffs())
    )

    supercrit_scan = []
    for Om, label in [(4.0, "HL_supercrit_Om4"), (8.0, "HL_supercrit_Om8"), (12.0, "HL_supercrit_Om12")]:
        mX2 = 3.0 * (Om ** 2) / 32.0
        mY2 = (Om ** 2) / 32.0
        mu = Om
        l3_x2_lo = solve_level3_principal_submatrix_clarabel(Om, 1.0, "x2", "min")
        l3_y2_hi = solve_level3_principal_submatrix_clarabel(Om, 1.0, "y2", "max")
        l3_x3_hi = solve_level3_principal_submatrix_clarabel(Om, 1.0, "x3", "max")
        sc_l3 = [l3_x2_lo, l3_y2_hi, l3_x3_hi]
        all_l3_bounded_solves.extend(sc_l3)
        l2_sc_x2_lo = solve_level2_sdp_clarabel(Om, 1.0, "x2", "min")
        l2_sc_x2_hi = solve_level2_sdp_clarabel(Om, 1.0, "x2", "max")
        l2_sc_y2_hi = solve_level2_sdp_clarabel(Om, 1.0, "y2", "max")
        l2_sc_x3_lo = solve_level2_sdp_clarabel(Om, 1.0, "x3", "min")
        l2_sc_witness = verify_level2_runaway_witness(Om, 1.0, x2_w=1.0e4)

        x2_run = 1.0e4
        x3_run = -(mu / 8.0) * x2_run
        cX_run = 0.25 * (1.0 - mX2 * x2_run - 2.0 * mu * x3_run)
        y2_run = 1.0 / (6.0 * x2_run)
        cY_run = (1.0 - mY2 * y2_run) / 12.0
        mx02_r, my01_r = 12.0 * cX_run, 84.0 * cY_run
        w5_r = -6.0 * mX2 * x3_run - 6.0 * mu * cX_run
        w6X_r = 12.0 * x2_run + 42.0 * y2_run - mX2 * mx02_r - mu * w5_r
        w6Y_r = 84.0 * y2_run + 42.0 * x2_run - mY2 * my01_r
        MX_r = np.array([[3.0 * x2_run, 6.0 * x3_run, mx02_r], [6.0 * x3_run, 6.0 * cX_run, w5_r], [mx02_r, w5_r, w6X_r]])
        MY_r = np.array([[7.0 * y2_run, my01_r], [my01_r, w6Y_r]])
        run_min_eig = min(float(np.min(eigh(MX_r, eigvals_only=True))), float(np.min(eigh(MY_r, eigvals_only=True))), cX_run, cY_run)
        assert run_min_eig > 0.0
        supercrit_scan.append({
            "label": label, "regime": "supercritical_Hartnoll_Liu", "Omega": Om, "alpha_mu": 1.0,
            "L3_x2_min": l3_x2_lo["opt_val"],
            "L3_x2_min_dual_bound_rigorous": l3_x2_lo["dual_bound_rigorous"],
            "L3_x2_max": None, "L3_x2_max_is_unbounded": bool(run_min_eig > 0.0 and l2_sc_x2_hi["is_unbounded"]),
            "L3_y2_min_infimum": 0.0,
            "L3_y2_max": l3_y2_hi["opt_val"],
            "L3_y2_max_dual_bound_rigorous": l3_y2_hi["dual_bound_rigorous"],
            "L3_y2_max_analytic_err": abs(l3_y2_hi["opt_val"] - 1.0 / mY2),
            "L3_x3_min": None, "L3_x3_min_is_unbounded": bool(run_min_eig > 0.0 and l2_sc_x3_lo["is_unbounded"]),
            "L3_x3_max": l3_x3_hi["opt_val"],
            "L3_x3_max_dual_bound_rigorous": l3_x3_hi["dual_bound_rigorous"],
            "L3_bounded_all_optimal": bool(all(r["status"] == "optimal" for r in sc_l3)),
            "dual_certificate_exact": {
                "x2_min": l3_x2_lo["dual_certificate_exact"],
                "y2_max": l3_y2_hi["dual_certificate_exact"],
                "x3_max": l3_x3_hi["dual_certificate_exact"],
            },
            "L2_bounded_unbounded_check": {
                "L2_x2_min": l2_sc_x2_lo["opt_val"],
                "L2_y2_max": l2_sc_y2_hi["opt_val"],
                "L2_x2_max_is_unbounded": l2_sc_x2_hi["is_unbounded"],
                "L2_x3_min_is_unbounded": l2_sc_x3_lo["is_unbounded"],
                "L2_runaway_witness": l2_sc_witness,
            },
            "runaway_witness_x2_1e4_min_psd_eig": run_min_eig,
            "runaway_witness_y2_small": y2_run,
            "pert_benchmark": perturbative_large_omega_benchmark(Om, 1.0) if Om >= 8.0 else None,
        })

    r1 = solve_level3_principal_submatrix_clarabel(8.0, 0.5, "x2", "min")
    r2 = solve_level3_principal_submatrix_clarabel(8.0, 0.5, "x2", "min")
    repro_diff = abs(r1["opt_val"] - r2["opt_val"])

    dual_cert_errs = {}
    for row in sdp_scan:
        Om, amu = row["Omega"], row["alpha_mu"]
        mX2 = 3.0 * (Om ** 2) / 32.0
        mY2 = (Om ** 2) / 32.0
        mu = amu * Om
        dual_cert_errs[row["label"]] = {
            "x2_max_vs_analytic_err": abs(row["L2_x2"][1] - 1.0 / (mX2 - (mu ** 2) / 8.0)),
            "y2_max_vs_analytic_err": abs(row["L2_y2"][1] - 1.0 / mY2),
        }

    x2_fresnel = 1.0 / (1e-4 - 1j)
    lorentzian_neg_ctrl = {
        "Fresnel_x2_real": float(x2_fresnel.real),
        "Fresnel_x2_imag": float(x2_fresnel.imag),
        "violates_real_PSD_moment": bool(abs(x2_fresnel.imag) > 0.99),
    }

    mc_bench = [
        finite_N_mc_benchmark(2, 8.0, 0.5, n_therm=1000, n_meas=3000, seed=101),
        finite_N_mc_benchmark(3, 8.0, 0.5, n_therm=1000, n_meas=3000, seed=102),
        finite_N_mc_benchmark(4, 8.0, 0.5, n_therm=1000, n_meas=2500, seed=103),
        finite_N_mc_benchmark(3, 12.0, 0.5, n_therm=1000, n_meas=3000, seed=104),
        finite_N_mc_benchmark(3, 16.0, 0.5, n_therm=1000, n_meas=3000, seed=105),
    ]

    max_dual_gap = max(r["primal_dual_gap"] for r in all_l3_bounded_solves)
    max_rigorous_gap = max(r["dual_rigorous_gap"] for r in all_l3_bounded_solves)
    max_dual_stat_raw = max(r["dual_free_stationarity_res"] for r in all_l3_bounded_solves)
    max_dual_stat_rig = max(r["dual_rigorous_free_res"] for r in all_l3_bounded_solves)
    min_dual_Z = min(r["dual_min_Z_eig"] for r in all_l3_bounded_solves)
    min_dual_rig_Z = min(r["dual_rigorous_min_Z_eig"] for r in all_l3_bounded_solves)
    n_sylvester_pd = sum(1 for r in all_l3_bounded_solves if r["dual_rigorous_method"] == "exact_rational_linear_proj_sylvester_pd_cert")
    n_sympy_rank1 = sum(1 for r in all_l3_bounded_solves if r["dual_rigorous_method"] == "exact_symbolic_sympy_rank1_dual_cert")
    n_rational_linear = sum(1 for r in all_l3_bounded_solves if r["dual_rigorous_method"] == "exact_rational_linear_dual_cert")
    serialized_certs_list = (
        [c for row in sdp_scan for c in row["dual_certificate_exact"].values()]
        + list(massless_theorem["dual_certificate_exact"].values())
        + [c for row in supercrit_scan for c in row["dual_certificate_exact"].values()]
    )
    n_serialized_exact_certs = sum(
        1 for c in serialized_certs_list
        if isinstance(c, dict) and "exact_bound" in c and "slacks" in c and len(c["slacks"]) == 3
    )

    return {
        "L3_principal_submatrix_relaxation_meta": fr_meta,
        "L3_global_dual_cert_summary": {
            "n_bounded_solves": len(all_l3_bounded_solves),
            "n_sylvester_pd_certs": n_sylvester_pd,
            "n_sympy_rank1_psd_certs": n_sympy_rank1,
            "n_rational_linear_certs": n_rational_linear,
            "n_serialized_exact_dual_certs": n_serialized_exact_certs,
            "all_41_bounded_solves_optimal": bool(len(all_l3_bounded_solves) == 41 and all(r["status"] == "optimal" for r in all_l3_bounded_solves)),
            "all_41_rigorous_dual_certified": bool(
                len(all_l3_bounded_solves) == 41
                and (n_sylvester_pd + n_sympy_rank1 + n_rational_linear) == 41
                and all(r["dual_rigorous_gap"] < 1e-4 for r in all_l3_bounded_solves)
            ),
            "max_primal_dual_gap": max_dual_gap,
            "max_rigorous_conservative_gap": max_rigorous_gap,
            "max_dual_free_stationarity_res": max_dual_stat_rig,
            "max_dual_free_stationarity_res_raw_clarabel": max_dual_stat_raw,
            "min_dual_Z_eig": min_dual_Z,
            "min_dual_rigorous_Z_eig": min_dual_rig_Z,
        },
        "subcritical_sdp_scan": sdp_scan,
        "massless_10D_theorem": massless_theorem,
        "supercritical_analytic_unbounded_proof": {
            "exact_for_all_t_Omega_pos": supercrit_analytic_unbounded_exact,
            "det_MX_2x2": str(mX2_det_s),
            "Om2_times_det_MX_3x3": str(sp.expand((Om_s ** 2) * mX3_det_s)),
            "Om4_times_det_MY_2x2": str(sp.expand((Om_s ** 4) * mY2_det_s)),
        },
        "supercritical_HL_scan": supercrit_scan,
        "repro_diff_subcrit_Om8": repro_diff,
        "L2_analytic_dual_cert_errs": dual_cert_errs,
        "lorentzian_sign_problem_ctrl": lorentzian_neg_ctrl,
        "mc_benchmarks": mc_bench,
    }


def audit_thermal_matrix_cosmology_and_gw():
    ns_obs = 0.9649
    ns_sig = 0.0042
    alpha_obs = 3.0 - ns_obs

    models = [
        ("Static_single_block_BFSS",        0.0, 0.0, 0.0, "C_V ~ N^2 (fixed N independent of R)"),
        ("HighT_BFSS_GWW_fixed_gYM",        0.0, 4.0, 8.0, "m_BH ~ (g^2 M T)^{1/4}, R ~ M^{1/4}, C_V ~ M^2 ~ R^8"),
        ("Paper8_GWW_2PI_fixed_mBH",        0.0, 2.0, 4.0, "Fixed gap m_BH: R^2 ~ M T/m^2 => R ~ M^{1/2}, C_V ~ M^2 ~ R^4"),
        ("IMSY_10D_black_0brane_fixed_T",   1.8, 5.0, 7.0, "IMSY strong coupling: R ~ N^{1/5}, C_V ~ N^{7/5} T^{9/5} ~ R^7"),
        ("IMSY_10D_black_0brane_fixed_N",   1.8, 2.5, 4.5, "IMSY fixed N varying T: R ~ T^{2/5}, C_V ~ T^{9/5} ~ R^{9/2}"),
        ("3D_extensive_thermal_gas",        3.0, 1.0, 3.0, "Standard extensive gas: C_V ~ V T^3 ~ R^3"),
        ("Area_law_fuzzy_brane_or_SGC",     0.0, 1.0, 2.0, "Fuzzy S^2 / holographic horizon: R ~ n, C_V ~ n^2 ~ R^2"),
    ]
    model_table = []
    for name, gamma, beta_R, alpha, desc in models:
        ns_pred = 3.0 - alpha
        z_score = abs(ns_pred - ns_obs) / ns_sig
        model_table.append({
            "model": name, "gamma_T": gamma, "beta_R_of_M": beta_R,
            "alpha": alpha, "n_s_pred": ns_pred, "planck_tension_sigma": z_score,
            "ruled_out_5sigma": bool(z_score > 5.0),
            "note": desc,
        })

    def solve_gap_p8(D, lam, T):
        def f(m):
            x = m / (2.0 * T)
            coth = 1.0 / math.tanh(x) if x < 50.0 else 1.0
            return m ** 3 - (D - 1) * lam * coth
        m_hi = max(10.0 * ((D - 1) * lam * max(1.0, T)) ** 0.35, 10.0)
        while f(m_hi) < 0:
            m_hi *= 2.0
        return float(brentq(f, 1e-5, m_hi, xtol=1e-13))

    def eval_p8_gww_CV_R(M, T, D=9, gYM2=0.05, fixed_mBH=None):
        def E_and_R(Tv):
            m = fixed_mBH if fixed_mBH is not None else solve_gap_p8(D, gYM2 * M, Tv)
            x = m / (2.0 * Tv)
            coth = 1.0 / math.tanh(x) if x < 50.0 else 1.0
            pref_E = 0.5 if fixed_mBH is not None else 0.375
            return pref_E * D * (M ** 2) * m * coth, math.sqrt(3.0 * M * (0.5 / m) * coth), m
        dT = 1e-4 * T
        Ep, _, _ = E_and_R(T + dT)
        Em, _, _ = E_and_R(T - dT)
        _, R0, m0 = E_and_R(T)
        return (Ep - Em) / (2.0 * dT), R0, m0

    def _F_var_p8(M, Tv, D=9, gYM2=0.05):
        m = solve_gap_p8(D, gYM2 * M, Tv)
        x = m / (2.0 * Tv)
        coth = 1.0 / math.tanh(x) if x < 50.0 else 1.0
        ln2sh = x + math.log(1.0 - math.exp(-2.0 * x)) if x < 50.0 else x
        return D * (M ** 2) * (Tv * ln2sh - 0.125 * m * coth)

    T_chk, dT_chk, M_chk = 1.5, 1e-5, 16
    E_from_F = _F_var_p8(M_chk, T_chk) - T_chk * (_F_var_p8(M_chk, T_chk + dT_chk) - _F_var_p8(M_chk, T_chk - dT_chk)) / (2.0 * dT_chk)
    m_chk = solve_gap_p8(9, 0.05 * M_chk, T_chk)
    E_formula = 0.375 * 9 * (M_chk ** 2) * m_chk / math.tanh(m_chk / (2.0 * T_chk))
    p8_thermo_identity_rel_err = abs(E_from_F - E_formula) / abs(E_formula)

    M_list = [4, 8, 16, 32, 64]
    p8_gww_audit = {}
    for label, T_val, fm in [
        ("fixed_gYM_highT=10.0", 10.0, None),
        ("fixed_gYM_modT=1.5", 1.5, None),
        ("fixed_mBH_T=1.5", 1.5, solve_gap_p8(9, 1.0, 1.5)),
    ]:
        pts = [eval_p8_gww_CV_R(M, T_val, fixed_mBH=fm) for M in M_list]
        CVs = np.array([p[0] for p in pts])
        Rs = np.array([p[1] for p in pts])
        alpha_eff = float(math.log(CVs[-1] / CVs[-2]) / math.log(Rs[-1] / Rs[-2]))
        ns_eff = 3.0 - alpha_eff
        p8_gww_audit[label] = {
            "alpha_eff_32_to_64": alpha_eff,
            "n_s_eff": ns_eff,
            "planck_tension_sigma": abs(ns_eff - ns_obs) / ns_sig,
            "CV_64": float(CVs[-1]), "R_64": float(Rs[-1]),
        }

    Om_r_h2 = 4.18e-5
    g_ratio = 0.39
    P_s = 2.10e-9
    h_planck = 0.6736
    h2_planck = h_planck ** 2
    f_pivot = 7.73e-17
    f_BBN = 1.0e-10
    f_UV = 1.65e7
    BBN_bound = 1.2e-6
    # All detector sensitivities in consistent Omega_GW(f) * h^2 units
    detectors = {
        "PTA_NANOGrav_1e-8Hz": (1.0e-8, 1.0e-9),
        "LISA_1e-3Hz":         (1.0e-3, 1.0e-12),
        "DECIGO_BBO_0.1Hz":    (1.0e-1, 1.0e-16),
        "ET_25Hz":             (25.0,   1.0e-12),
        "LIGO_O3_25Hz":        (25.0,   5.8e-9 * h2_planck),
        "LVK_O4a_25Hz":        (25.0,   2.8e-9 * h2_planck),
    }

    gw_envelope = []
    for r_val in [0.03, 0.005]:
        A_0 = (Om_r_h2 / 24.0) * g_ratio * r_val * P_s

        def bbn_int(nt):
            if abs(nt) < 1e-9:
                return A_0 * math.log(f_UV / f_BBN)
            return A_0 * (((f_UV / f_pivot) ** nt) - ((f_BBN / f_pivot) ** nt)) / nt

        nt_bbn_max = float(brentq(lambda x: bbn_int(x) - BBN_bound, 0.0, 0.8))
        for nt_label, nt in [
            ("slow_roll_red_-r/8", -r_val / 8.0),
            ("flat_0.0", 0.0),
            ("SGC_blue_1-ns_+0.035", 1.0 - ns_obs),
            ("mod_blue_+0.15", 0.15),
            ("strong_blue_+0.30", 0.30),
            ("strong_blue_+0.40", 0.40),
        ]:
            bbn_val = bbn_int(nt)
            det_vals = {}
            for dname, (f_det, sens) in detectors.items():
                om_f = A_0 * ((f_det / f_pivot) ** nt)
                det_vals[dname] = {"f_Hz": f_det, "sens": sens, "Omega_GW_h2": om_f, "detectable": bool(om_f >= sens)}
            gw_envelope.append({
                "r": r_val, "A_0": A_0, "nt_case": nt_label, "n_t": nt,
                "BBN_integral": bbn_val, "BBN_excluded": bool(bbn_val > BBN_bound),
                "nt_BBN_max_at_r": nt_bbn_max,
                "detectors": det_vals,
            })

    return {
        "Planck_alpha_obs": [alpha_obs, ns_sig],
        "microphysical_model_table": model_table,
        "fixed_N_black_0brane_varying_T_mapping_gap": {
            "n_s_if_T_held_fixed": -1.5,
            "n_s_if_T2_scales_with_R5": -6.5,
            "mapping_gap_delta_ns": 5.0,
        },
        "paper8_2pi_thermo_identity_rel_err": p8_thermo_identity_rel_err,
        "paper8_gww_2pi_direct_audit": p8_gww_audit,
        "gw_constants": {
            "f_pivot_Hz": f_pivot, "f_BBN_Hz": f_BBN, "f_UV_Hz": f_UV,
            "BBN_bound": BBN_bound, "h_planck": h_planck, "h2_planck": h2_planck,
        },
        "primordial_gw_envelope": gw_envelope,
    }


def audit_osp_weyl_intertwiners_and_gww():
    def integrate_weyl_ordered(rank, M_grid, weight_and_chi_fn):
        th_1d = np.linspace(0.0, 2.0 * math.pi, M_grid, endpoint=False)
        thetas = th_1d[np.array(list(combinations(range(M_grid), rank)), dtype=int)]
        w_haar, chi = weight_and_chi_fn(thetas)
        Z_haar = float(np.sum(w_haar))
        return (
            float(np.sum(w_haar * (chi ** 2)) / Z_haar),
            float(np.sum(w_haar * (chi ** 3)) / Z_haar),
            float(np.sum(w_haar * (chi ** 4)) / Z_haar),
        )

    def integrate_weyl_even_half(rank, M_grid, weight_and_chi_fn):
        th_1d = (np.arange(M_grid) + 0.5) * (math.pi / M_grid)
        thetas = th_1d[np.array(list(combinations(range(M_grid), rank)), dtype=int)]
        w_haar, chi = weight_and_chi_fn(thetas)
        Z_haar = float(np.sum(w_haar))
        return (
            float(np.sum(w_haar * (chi ** 2)) / Z_haar),
            float(np.sum(w_haar * (chi ** 3)) / Z_haar),
            float(np.sum(w_haar * (chi ** 4)) / Z_haar),
        )

    def su_fn(thetas):
        N_u = thetas.shape[1]
        z = np.exp(1j * thetas)
        tr1 = np.sum(z, axis=1)
        chi = np.real(tr1 * np.conj(tr1)) - 1.0
        w = np.ones(thetas.shape[0], dtype=float)
        for a in range(N_u):
            for b in range(a + 1, N_u):
                diff = z[:, a] - z[:, b]
                w *= np.real(diff * np.conj(diff))
        return w, chi

    def so_odd_fn(thetas):
        r = thetas.shape[1]
        c, c2 = np.cos(thetas), np.cos(2.0 * thetas)
        chi = 0.5 * ((1.0 + 2.0 * np.sum(c, axis=1)) ** 2 - (1.0 + 2.0 * np.sum(c2, axis=1)))
        w = np.prod(1.0 - c, axis=1)
        for a in range(r):
            for b in range(a + 1, r):
                w *= (c[:, a] - c[:, b]) ** 2
        return w, chi

    def so_even_fn(thetas):
        r = thetas.shape[1]
        c, c2 = np.cos(thetas), np.cos(2.0 * thetas)
        chi = 0.5 * ((2.0 * np.sum(c, axis=1)) ** 2 - (2.0 * np.sum(c2, axis=1)))
        w = np.ones(thetas.shape[0], dtype=float)
        for a in range(r):
            for b in range(a + 1, r):
                w *= (c[:, a] - c[:, b]) ** 2
        return w, chi

    def sp_fn(thetas):
        r = thetas.shape[1]
        c, s, c2 = np.cos(thetas), np.sin(thetas), np.cos(2.0 * thetas)
        chi = 0.5 * ((2.0 * np.sum(c, axis=1)) ** 2 + (2.0 * np.sum(c2, axis=1)))
        w = np.prod(s ** 2, axis=1)
        for a in range(r):
            for b in range(a + 1, r):
                w *= (c[:, a] - c[:, b]) ** 2
        return w, chi

    weyl_table = {}
    for N_u in [2, 3, 4, 5]:
        i2, i3, i4 = integrate_weyl_ordered(N_u, 18, su_fn)
        weyl_table[f"SU({N_u})"] = {"dim_adj": N_u * N_u - 1, "inv2": round(i2), "inv3": round(i3), "inv4": round(i4), "max_int_err": max(abs(i2 - round(i2)), abs(i3 - round(i3)), abs(i4 - round(i4)))}
    for N_o in [3, 5, 7, 9]:
        i2, i3, i4 = integrate_weyl_even_half((N_o - 1) // 2, 18, so_odd_fn)
        weyl_table[f"SO({N_o})"] = {"dim_adj": N_o * (N_o - 1) // 2, "inv2": round(i2), "inv3": round(i3), "inv4": round(i4), "max_int_err": max(abs(i2 - round(i2)), abs(i3 - round(i3)), abs(i4 - round(i4)))}
    for N_o in [4, 6, 8, 10]:
        i2, i3, i4 = integrate_weyl_even_half(N_o // 2, 18, so_even_fn)
        weyl_table[f"SO({N_o})"] = {"dim_adj": N_o * (N_o - 1) // 2, "inv2": round(i2), "inv3": round(i3), "inv4": round(i4), "max_int_err": max(abs(i2 - round(i2)), abs(i3 - round(i3)), abs(i4 - round(i4)))}
    for N_sp in [2, 4, 6, 8]:
        i2, i3, i4 = integrate_weyl_even_half(N_sp // 2, 18, sp_fn)
        weyl_table[f"Sp({N_sp})"] = {"dim_adj": N_sp * (N_sp + 1) // 2, "inv2": round(i2), "inv3": round(i3), "inv4": round(i4), "max_int_err": max(abs(i2 - round(i2)), abs(i3 - round(i3)), abs(i4 - round(i4)))}

    D_gww = 9.0
    T_H_exact = 1.0 / math.log(D_gww)
    M_th = 64
    th_pos = (np.arange(M_th) + 0.5) * (math.pi / M_th)
    n_max = 16
    cos_mat = np.array([np.cos(n * th_pos) for n in range(1, n_max + 1)], dtype=float)
    half = M_th // 2
    cos_even_half = 0.5 * (cos_mat[:, :half] + cos_mat[:, ::-1][:, :half])

    def solve_exact_gww_density(group, N_val, T_val):
        c_vec = np.array([(1.0 - D_gww * math.exp(-n / T_val)) / float(n) for n in range(1, n_max + 1)], dtype=float)
        sgn = -1.0 if group == "SO" else (+1.0 if group == "Sp" else 0.0)

        def eval_f(C_m, w):
            P = C_m @ w
            val = float(np.sum(c_vec * (P ** 2)))
            dP = 2.0 * c_vec * P
            if sgn != 0.0:
                for n in range(1, n_max // 2 + 1):
                    val += sgn * (1.0 / float(N_val)) * c_vec[n - 1] * P[2 * n - 1]
                    dP[2 * n - 1] += sgn * (1.0 / float(N_val)) * c_vec[n - 1]
            return val, C_m.T @ dP

        rc = minimize(
            lambda u: eval_f(cos_even_half, u), np.ones(half) / half, jac=True, method="SLSQP",
            bounds=[(0.0, 1.0)] * half,
            constraints=[{"type": "eq", "fun": lambda u: np.sum(u) - 1.0, "jac": lambda u: np.ones(half)}],
            options={"ftol": 1e-13, "maxiter": 400},
        )
        best_f = math.inf
        best_w = None
        for w0 in [np.ones(M_th) / M_th, np.exp(-6.0 * (th_pos ** 2)) / np.sum(np.exp(-6.0 * (th_pos ** 2)))]:
            rd = minimize(
                lambda w: eval_f(cos_mat, w), w0, jac=True, method="SLSQP",
                bounds=[(0.0, 1.0)] * M_th,
                constraints=[{"type": "eq", "fun": lambda w: np.sum(w) - 1.0, "jac": lambda w: np.ones(M_th)}],
                options={"ftol": 1e-13, "maxiter": 400},
            )
            if rd.fun < best_f:
                best_f = float(rd.fun)
                best_w = rd.x
        P_d = cos_mat @ best_w
        P_c = cos_even_half @ rc.x
        return {"df_dec_minus_conf": float(best_f - float(rc.fun)), "P1_deconf": float(abs(P_d[0])), "P2_conf": float(P_c[1])}

    gww_osp = {"T_H_exact_Ninf": T_H_exact, "exact_density_scan": {}}
    for N_val in [6, 10, 20]:
        n_rows = {}
        for dT in [-0.005, 0.0, +0.002, +0.005, +0.010]:
            T_v = T_H_exact + dT
            n_rows[f"dT={dT:+.4f}"] = {grp: solve_exact_gww_density(grp, N_val, T_v) for grp in ["SU", "SO", "Sp"]}
        gww_osp["exact_density_scan"][f"N={N_val}"] = n_rows

    def _solve_gww_at_nmax(group, N_val, T_val, n_cut):
        cm = np.array([np.cos(n * th_pos) for n in range(1, n_cut + 1)], dtype=float)
        ce = 0.5 * (cm[:, :half] + cm[:, ::-1][:, :half])
        cv = np.array([(1.0 - D_gww * math.exp(-n / T_val)) / float(n) for n in range(1, n_cut + 1)], dtype=float)
        sg = -1.0 if group == "SO" else (+1.0 if group == "Sp" else 0.0)

        def ef(C_m, w):
            P = C_m @ w
            val = float(np.sum(cv * (P ** 2)))
            dP = 2.0 * cv * P
            if sg != 0.0:
                for n in range(1, n_cut // 2 + 1):
                    val += sg * (1.0 / float(N_val)) * cv[n - 1] * P[2 * n - 1]
                    dP[2 * n - 1] += sg * (1.0 / float(N_val)) * cv[n - 1]
            return val, C_m.T @ dP

        rc = minimize(
            lambda u: ef(ce, u), np.ones(half) / half, jac=True, method="SLSQP",
            bounds=[(0.0, 1.0)] * half,
            constraints=[{"type": "eq", "fun": lambda u: np.sum(u) - 1.0, "jac": lambda u: np.ones(half)}],
            options={"ftol": 1e-13, "maxiter": 400},
        )
        bf = math.inf
        for w0 in [np.ones(M_th) / M_th, np.exp(-6.0 * (th_pos ** 2)) / np.sum(np.exp(-6.0 * (th_pos ** 2)))]:
            rd = minimize(
                lambda w: ef(cm, w), w0, jac=True, method="SLSQP",
                bounds=[(0.0, 1.0)] * M_th,
                constraints=[{"type": "eq", "fun": lambda w: np.sum(w) - 1.0, "jac": lambda w: np.ones(M_th)}],
                options={"ftol": 1e-13, "maxiter": 400},
            )
            bf = min(bf, float(rd.fun))
        return float(bf - float(rc.fun))

    cutoff_sens = {}
    for n_cut in [8, 16, 32]:
        cutoff_sens[f"n_max={n_cut}"] = {
            f"N={Nv}": {grp: _solve_gww_at_nmax(grp, Nv, T_H_exact + 0.010, n_cut) for grp in ["SU", "SO", "Sp"]}
            for Nv in [6, 20]
        }
    gww_osp["cutoff_sensitivity_dT_p010"] = cutoff_sens
    # Explicit variational-domain clarification (Theorem 5(c)):
    # Unconstrained densities rho(theta) on [0, pi] allow symmetry-breaking P_1 != 0 perturbations -> T_H = 1/ln(9).
    # Restricting to reflection-symmetric densities rho(pi - theta) = rho(theta) forces P_{2k-1} == 0,
    # delaying the first quadratic instability to n=2 at T_2 = 2/ln(9) = 2 * T_H!
    T2_refl_sym = 2.0 / math.log(float(D_gww))
    gww_osp["variational_domain_thresholds"] = {
        "unconstrained_P1_symmetry_breaking_T_H": T_H_exact,
        "reflection_symmetric_restricted_P1_eq_0_T2": T2_refl_sym,
        "c1_at_TH": 1.0 - D_gww * math.exp(-1.0 / T_H_exact),
        "c2_at_TH": 0.5 * (1.0 - D_gww * math.exp(-2.0 / T_H_exact)),
        "c2_at_T2": 0.5 * (1.0 - D_gww * math.exp(-2.0 / T2_refl_sym)),
    }

    return {"weyl_intertwiner_table": weyl_table, "gww_osp_audit": gww_osp}


def run():
    t0 = time.perf_counter()
    boot = audit_level3_bootstrap()
    cosmo = audit_thermal_matrix_cosmology_and_gw()
    osp = audit_osp_weyl_intertwiners_and_gww()
    rt = round(time.perf_counter() - t0, 4)

    g_cert = boot["L3_global_dual_cert_summary"]
    fr = boot["L3_principal_submatrix_relaxation_meta"]
    mt = boot["massless_10D_theorem"]
    wt = osp["weyl_intertwiner_table"]
    gww_n6_0 = osp["gww_osp_audit"]["exact_density_scan"]["N=6"]["dT=+0.0000"]
    gww_n6_p = osp["gww_osp_audit"]["exact_density_scan"]["N=6"]["dT=+0.0100"]

    verdict = {
        "so3xso7_rank33_dict_and_full_deg6_rank26_exact": bool(
            fr["chosen_gram_sd_dictionary_rank"] == 33
            and fr["full_deg6_burnside_cyclic_orbits"] == 28
            and fr["full_deg6_burnside_reversal_orbits"] == 26
            and fr["full_deg6_F1009_exact_rank"] == 26
            and fr["principal_submatrix_relaxation_dim"] == 6
            and fr["max_SO3xSO7_rotation_err"] < 1e-11
            and fr["exact_rational_oos_err"] < 1e-11
            and fr["commuting_recession_ray_sd_err"] < 1e-14
            and max(fr["analytic_identity_errs"].values()) < 1e-14
        ),
        "all_41_level3_bootstrap_bounds_rigorously_dual_certified": bool(
            g_cert["all_41_bounded_solves_optimal"]
            and g_cert["all_41_rigorous_dual_certified"]
            and g_cert["n_sylvester_pd_certs"] == 31
            and g_cert["n_sympy_rank1_psd_certs"] == 2
            and g_cert["n_rational_linear_certs"] == 8
            and g_cert["n_serialized_exact_dual_certs"] == 41
            and g_cert["max_dual_free_stationarity_res"] == 0.0
            and g_cert["max_rigorous_conservative_gap"] < 1e-5
            and g_cert["max_primal_dual_gap"] < 1e-6
            and boot["supercritical_analytic_unbounded_proof"]["exact_for_all_t_Omega_pos"]
            and boot["repro_diff_subcrit_Om8"] < 1e-14
            and mt["SO10_analytic_err"] < 1e-7
            and mt["SO3xSO7_analytic_err"] < 1e-7
            and mt["SO3xSO7_individual_x2_infimum_is_zero"]
            and boot["lorentzian_sign_problem_ctrl"]["violates_real_PSD_moment"]
            and all(
                r["pure_scipy_crosscheck"]["L2_max_diff"] < 1e-6
                and r["pure_scipy_crosscheck"]["L3_x2_lo_diff"] < 1e-6
                and r["pure_scipy_crosscheck"]["L3_x2_hi_diff"] < 1e-6
                and r["pure_scipy_crosscheck"]["L3_y2_lo_diff"] < 1e-6
                and r["pure_scipy_crosscheck"]["L3_y2_hi_diff"] < 1e-6
                for r in boot["subcritical_sdp_scan"] if r["pure_scipy_crosscheck"] is not None
            )
            and all(
                r["L3_x2_rigorous_interval"][0] <= r["L3_x2"][0] + 1e-11
                and r["L3_x2_rigorous_interval"][1] >= r["L3_x2"][1] - 1e-11
                and r["L3_y2_rigorous_interval"][0] <= r["L3_y2"][0] + 1e-11
                and r["L3_y2_rigorous_interval"][1] >= r["L3_y2"][1] - 1e-11
                and r["L3_x3_rigorous_interval"][0] <= r["L3_x3"][0] + 1e-11
                and r["L3_x3_rigorous_interval"][1] >= r["L3_x3"][1] - 1e-11
                for r in boot["subcritical_sdp_scan"]
            )
            and all(
                r["L3_x2_min_dual_bound_rigorous"] <= r["L3_x2_min"] + 1e-11
                and r["L3_y2_max_dual_bound_rigorous"] >= r["L3_y2_max"] - 1e-11
                and r["L3_x3_max_dual_bound_rigorous"] >= r["L3_x3_max"] - 1e-11
                for r in boot["supercritical_HL_scan"]
            )
        ),
        "thermal_cosmo_alpha_falsification_and_paper8_2pi_exact": bool(
            cosmo["paper8_2pi_thermo_identity_rel_err"] < 1e-8
            and all(m["ruled_out_5sigma"] for m in cosmo["microphysical_model_table"] if m["model"] != "Area_law_fuzzy_brane_or_SGC")
            and cosmo["paper8_gww_2pi_direct_audit"]["fixed_gYM_highT=10.0"]["alpha_eff_32_to_64"] > 7.5
            and cosmo["paper8_gww_2pi_direct_audit"]["fixed_mBH_T=1.5"]["alpha_eff_32_to_64"] > 3.9
            and all(0.40 < g["nt_BBN_max_at_r"] < 0.45 for g in cosmo["primordial_gw_envelope"] if g["r"] == 0.03)
            and all(0.44 < g["nt_BBN_max_at_r"] < 0.49 for g in cosmo["primordial_gw_envelope"] if g["r"] == 0.005)
            and all((not g["BBN_excluded"]) for g in cosmo["primordial_gw_envelope"] if g["nt_case"] == "SGC_blue_1-ns_+0.035")
        ),
        "osp_weyl_intertwiners_and_gww_orientifold_z2_exact": bool(
            max(v["max_int_err"] for v in wt.values()) < 1e-10
            and wt["SU(3)"]["inv3"] == 2
            and wt["SO(6)"]["inv3"] == 2
            and wt["SO(7)"]["inv3"] == 1
            and wt["SO(8)"]["inv3"] == 1
            and wt["Sp(4)"]["inv3"] == 1
            and wt["Sp(6)"]["inv3"] == 1
            and wt["Sp(8)"]["inv3"] == 1
            and max(abs(gww_n6_0[g]["df_dec_minus_conf"]) for g in ["SU", "SO", "Sp"]) < 1e-10
            and abs(gww_n6_p["SU"]["df_dec_minus_conf"]) > abs(gww_n6_p["SO"]["df_dec_minus_conf"]) > abs(gww_n6_p["Sp"]["df_dec_minus_conf"])
        ),
    }

    return {
        "meta": {"module": "mod4_bootstrap_cosmo_osp", "runtime_sec": rt},
        "IV_A_matrix_bootstrap_sdp": boot,
        "IV_B_thermal_cosmology_and_gw": cosmo,
        "IV_C_osp_weyl_and_gww": osp,
        "verdict": verdict,
    }


if __name__ == "__main__":
    import json
    res = run()
    print(json.dumps({"meta": res["meta"], "verdict": res["verdict"]}, indent=2))
