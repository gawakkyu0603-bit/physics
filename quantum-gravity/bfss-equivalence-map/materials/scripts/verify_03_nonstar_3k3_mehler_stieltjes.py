#!/usr/bin/env python3
"""
Deterministic verification script 03: Non-star 3K_3, 2-slice Mehler + KMS-CS both-factors,
Austing-Wheater D=3 all-partition convergence, Prop. 3(c) Casimir/spin-orbit, Lem. 3(d) limit-order,
and Gauss-Stieltjes / Hermite.

  1. Exact ln(r^2) factor-of-2 accounting (9 ln r = 4.5 ln(r^2), star-forest <= 4 ln(r^2),
     3K_3 suppression 6N/(N+1) ln(r^2) > 4.5 ln(r^2) iff N >= 4), AG(2,3) 4-parallel-class
     edge-disjoint partition of K_9 into four 3K_3 copies, SU(2)/SU(3) divergence vs SU(4)
     convergence, AND complete Austing-Wheater D=3 all-partition exponents alpha(3; n_1..n_k)
     for N = 2..12 with discrete convexity proof worst = 4 - 2N <= -4 for all N >= 4.
  2. Corrected 2-slice quantum Mehler + KMS Cauchy-Schwarz both-factors audit at T = 0.8
     with honest inequality classification (analytic_upper_bound vs local_nelder_mead_relaxation
     vs variational_gb_surrogate) on every row:
     - Exact Schur complement, diagonal factorization (I + c_+ U)(I + c_- U), KMS-CS <= 1,
       and 2-slice determinant monotonicity vs 1-slice Bochner F_1.
     - Explicit ceiling-exceeded witness at T = 0.8, x_2 = 0.65, p_2 = 1.15 proving that
       x_crit < 0.65 on an increasing upper-bound branch means the relaxation ceiling already
       exceeds s_IMSY(0.8) = 7.71080267 before 0.65 and does not exclude x_2 = 0.65, plus
       exact parallelogram Holder (9/4) ln 2 drop from K_9 M=2 GB (0.665028) down to the free
       Heisenberg ceiling (0.483553).
  3. Prop. 3(c) spin-averaged Casimir sum rule & 16-fermion spin-orbit trace ratio 16.0
     (reporting both Tr_d(C) = (1/16) Tr_{16d}(H^2) = 64.482556 and Tr_{16d}(H^2) =
     32 lambda T_2 = 1031.72089 at N = 4) AND Lem. 3(d) gapped-degeneracy limit-order
     counterexample (uniform spectral gap Delta = 1 with g_j = ceil(exp(M A (j/M)^{9/14}))
     reproducing S/M -> A(9A/14)^{9/5} T^{9/5} as M -> inf despite exponential decay as
     T -> 0 at fixed M).
  4. Exact 1-line rational Hermite identity H_3[g_a](z) - z/(z+a) = a(z-z_1)^2(z-z_2)^2 /
     ((z+a)(z_1+a)^2(z_2+a)^2) >= 0 (symbolic SymPy + 500 numerical trials), 50-digit mpmath
     alternating derivatives (-1)^{k-1} phi_eta^{(k)}(z) > 0 for k = 1..6, exact 2-point
     Gauss-Stieltjes quadrature upper bound (including exact zero-mode Yukawa spectrum), and
     explicit root-sum node confusion counterexample.

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

from fractions import Fraction
import json
import math

import mpmath as mp
import numpy as np
from scipy import integrate, linalg as sla, optimize, special
import sympy as sp


IMS_COEFF: float = (9.0 / 14.0) * ((4.0 ** 13) * (15.0 ** 2) * ((math.pi / 7.0) ** 14)) ** 0.2


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _g_bos(nu_val: float) -> float:
    if nu_val <= 0.5 + 1e-15:
        return 0.0
    return (nu_val + 0.5) * math.log(nu_val + 0.5) - (nu_val - 0.5) * math.log(nu_val - 0.5)


def _s_ims_deconfined(temp_val: float) -> float:
    return (14.0 / 9.0) * IMS_COEFF * (temp_val ** 1.8)


def _s_ferm_exact(x2_val: float, y_neg: float, lam_val: float = 1.0) -> float:
    q_val = (y_neg * y_neg) / (32.0 * lam_val * 9.0 * x2_val)
    if q_val >= 1.0:
        return 0.0
    r_val = math.sqrt(max(0.0, q_val))
    p_val = 0.5 * (1.0 + r_val)
    if p_val >= 1.0 - 1e-15:
        return 0.0
    return -8.0 * (p_val * math.log(p_val) + (1.0 - p_val) * math.log(1.0 - p_val))


def _phi_eta(z_val: float, eta_val: float) -> float:
    arg = 0.5 * eta_val * math.sqrt(max(0.0, z_val))
    if arg > 50.0:
        return arg
    return arg + math.log1p(math.exp(-2.0 * arg))


def _phi_eta_deriv(z_val: float, eta_val: float) -> float:
    rtz = math.sqrt(z_val)
    return (eta_val / (4.0 * rtz)) * math.tanh(0.5 * eta_val * rtz)


def _spin9_gammas() -> list[np.ndarray]:
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    isy = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    eye8 = np.eye(8, dtype=np.float64)
    oct_triples = (
        (1, 2, 3),
        (1, 4, 5),
        (1, 7, 6),
        (2, 4, 6),
        (2, 5, 7),
        (3, 4, 7),
        (3, 6, 5),
    )
    e7_list: list[np.ndarray] = []
    for idx in range(1, 8):
        mat = np.zeros((8, 8), dtype=np.float64)
        mat[0, idx] = -1.0
        mat[idx, 0] = 1.0
        for ta, tb, tc in oct_triples:
            if ta == idx:
                mat[tb, tc] = -1.0
                mat[tc, tb] = 1.0
            elif tb == idx:
                mat[tc, ta] = -1.0
                mat[ta, tc] = 1.0
            elif tc == idx:
                mat[ta, tb] = -1.0
                mat[tb, ta] = 1.0
        e7_list.append(mat)
    return [np.kron(isy, m) for m in e7_list] + [np.kron(sx, eye8), np.kron(sz, eye8)]


def _su_n_basis_and_f(n_color: int) -> tuple[list[np.ndarray], np.ndarray]:
    gens: list[np.ndarray] = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for row in range(n_color):
        for col in range(row + 1, n_color):
            m_re = np.zeros((n_color, n_color), dtype=np.complex128)
            m_re[row, col] = inv_rt2
            m_re[col, row] = inv_rt2
            gens.append(m_re)
            m_im = np.zeros((n_color, n_color), dtype=np.complex128)
            m_im[row, col] = -1.0j * inv_rt2
            m_im[col, row] = 1.0j * inv_rt2
            gens.append(m_im)
    for k_idx in range(1, n_color):
        m_diag = np.zeros((n_color, n_color), dtype=np.complex128)
        for row in range(k_idx):
            m_diag[row, row] = 1.0
        m_diag[k_idx, k_idx] = -float(k_idx)
        m_diag /= math.sqrt(float(k_idx * (k_idx + 1)))
        gens.append(m_diag)
    dim_adj = len(gens)
    f_arr = np.zeros((dim_adj, dim_adj, dim_adj), dtype=np.float64)
    for ia in range(dim_adj):
        for ib in range(dim_adj):
            comm = gens[ia] @ gens[ib] - gens[ib] @ gens[ia]
            for ic in range(dim_adj):
                f_arr[ia, ib, ic] = float(np.real(-1.0j * np.trace(comm @ gens[ic])))
    return gens, f_arr


def _f1_large_n_bochner(tk_val: float, m_half: int = 45) -> float:
    """Active-set cell-discretized Frullani-Bochner 1-matrix large-N free-energy dual estimate F_1(tk)."""
    if tk_val <= 1e-14:
        return 0.0
    a_val = 1.0 / math.sqrt(tk_val)
    r_box = 2.05
    edges = np.linspace(-r_box, r_box, 2 * m_half + 1)
    u1 = edges[:-1]
    u2 = edges[1:]
    step_h = float(edges[1] - edges[0])
    n_cells = len(u1)

    def _g2(t_arr: np.ndarray) -> np.ndarray:
        at = np.abs(t_arr)
        out = 2.0 * a_val * t_arr * np.arctan(t_arr / a_val) - 0.5 * a_val * a_val * np.log(t_arr * t_arr + a_val * a_val)
        nz = at > 1e-15
        safe = np.where(nz, t_arr, 1.0)
        return np.where(nz, out + 0.5 * t_arr * t_arr * np.log1p((a_val * a_val) / (safe * safe)), out)

    q_mat = -(
        _g2(u2[:, None] - u2[None, :])
        - _g2(u2[:, None] - u1[None, :])
        - _g2(u1[:, None] - u2[None, :])
        + _g2(u1[:, None] - u1[None, :])
    ) / (step_h * step_h)
    q_mat = 0.5 * (q_mat + q_mat.T)
    g_vec = (u2 ** 3 - u1 ** 3) / (6.0 * step_h)

    active = np.ones(n_cells, dtype=np.int8)
    for _ in range(60):
        idx = np.where(active == 1)[0]
        k_act = len(idx)
        kkt = np.zeros((k_act + 1, k_act + 1), dtype=np.float64)
        kkt[:k_act, :k_act] = q_mat[np.ix_(idx, idx)]
        kkt[:k_act, k_act] = 1.0
        kkt[k_act, :k_act] = 1.0
        rhs = np.empty(k_act + 1, dtype=np.float64)
        rhs[:k_act] = -g_vec[idx]
        rhs[k_act] = 1.0
        sol = np.linalg.solve(kkt, rhs)
        ps = sol[:k_act]
        lam_m = sol[k_act]
        if float(np.min(ps)) >= -1e-13:
            p_vec = np.zeros(n_cells, dtype=np.float64)
            p_vec[idx] = np.maximum(0.0, ps)
            p_vec /= float(np.sum(p_vec))
            grad = q_mat @ p_vec + g_vec + lam_m
            inact = np.where(active == 0)[0]
            if len(inact) == 0 or float(np.min(grad[inact])) >= -1e-12:
                return 0.5 * float(p_vec @ (q_mat @ p_vec)) + float(g_vec @ p_vec) + 0.5 * math.log(tk_val) - 0.75
            active[inact[int(np.argmin(grad[inact]))]] = 1
        else:
            active[idx[ps < 0.0]] = 0
    raise RuntimeError("QP active-set solver did not converge")


def _f_both_81cell_2000iter_trial(
    tk_val: float, w_val: float, n_pts: int = 81, n_iters: int = 2000
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """81-cell 2000-iter mirror-descent trial (NOT exact minimum) for 2-factor Mehler kernel
    ln(1+c_+ tk d^2) + ln(1+c_- tk d^2) using exact cell-averaged second primitives."""
    if tk_val <= 1e-14:
        empty = np.zeros(0, dtype=np.float64)
        return 0.0, empty, empty, empty, empty
    cp_w = 0.5 * (1.0 + 1.0 / math.cosh(w_val))
    cm_w = 0.5 * (1.0 - 1.0 / math.cosh(w_val))
    edges = np.linspace(-2.1, 2.1, n_pts + 1)
    u1, u2 = edges[:-1], edges[1:]
    step_h = float(edges[1] - edges[0])
    ap = 1.0 / math.sqrt(cp_w * tk_val)

    def _g2a(t_arr: np.ndarray) -> np.ndarray:
        at = np.abs(t_arr)
        out = 2.0 * ap * t_arr * np.arctan(t_arr / ap) - 0.5 * ap * ap * np.log(t_arr * t_arr + ap * ap)
        nz = at > 1e-15
        safe = np.where(nz, t_arr, 1.0)
        return np.where(nz, out + 0.5 * t_arr * t_arr * np.log1p((ap * ap) / (safe * safe)), out)

    q1 = -(
        _g2a(u2[:, None] - u2[None, :])
        - _g2a(u2[:, None] - u1[None, :])
        - _g2a(u1[:, None] - u2[None, :])
        + _g2a(u1[:, None] - u1[None, :])
    ) / (step_h * step_h)
    if cm_w * tk_val > 1e-18:
        bm = math.sqrt(cm_w * tk_val)

        def _h2b(t_arr: np.ndarray) -> np.ndarray:
            b2 = bm * bm
            t2 = t_arr * t_arr
            return 0.5 * (t2 - 1.0 / b2) * np.log1p(b2 * t2) - 1.5 * t2 + (2.0 / bm) * t_arr * np.arctan(bm * t_arr)

        q2 = -(
            _h2b(u2[:, None] - u2[None, :])
            - _h2b(u2[:, None] - u1[None, :])
            - _h2b(u1[:, None] - u2[None, :])
            + _h2b(u1[:, None] - u1[None, :])
        ) / (step_h * step_h)
    else:
        q2 = np.zeros_like(q1)
    q_tot = 0.5 * (q1 + q1.T) + 0.5 * (q2 + q2.T)
    g_v = (u2 ** 3 - u1 ** 3) / (6.0 * step_h)

    p_vec = np.ones(n_pts, dtype=np.float64) / float(n_pts)
    for it_s in range(n_iters):
        grad = q_tot @ p_vec + g_v
        grad -= float(np.min(grad))
        step_s = 0.5 / (1.0 + 0.01 * float(it_s))
        p_vec = p_vec * np.exp(-step_s * grad)
        p_vec /= float(np.sum(p_vec))
    val = 0.5 * float(p_vec @ (q_tot @ p_vec)) + float(g_v @ p_vec) + 0.5 * math.log(cp_w * tk_val) - 0.75
    return val, q_tot, g_v, u1, u2


def _integer_partitions(n_val: int, max_part: int | None = None) -> list[tuple[int, ...]]:
    if max_part is None:
        max_part = n_val
    if n_val == 0:
        return [()]
    out: list[tuple[int, ...]] = []
    for first in range(min(n_val, max_part), 0, -1):
        for rest in _integer_partitions(n_val - first, first):
            out.append((first,) + rest)
    return out


def verify_part_a_nonstar_3k3_ag23_austing_wheater() -> tuple[dict[str, int], dict]:
    """Factor-of-2 ln(r^2), AG(2,3), K_3 radial integrals, and Austing-Wheater D=3 all-partition exponents."""
    checks: dict[str, int] = {}

    # 1. Exact ln(r^2) vs ln(r) accounting
    sphere_ln_r = 9.0
    sphere_ln_r2 = 4.5
    star_cap_ln_r = 8.0
    star_cap_ln_r2 = 4.0

    k3_table: list[dict] = []
    n_ge4_ok = int(abs(sphere_ln_r - 2.0 * sphere_ln_r2) < 1e-15 and star_cap_ln_r2 < sphere_ln_r2)
    for n_su in (2, 3, 4, 5, 6, 10, 100):
        slope_ln_r2 = (6.0 * float(n_su)) / float(n_su + 1)
        slope_ln_r = 2.0 * slope_ln_r2
        net_ln_r2 = slope_ln_r2 - sphere_ln_r2
        converges = int(slope_ln_r2 > sphere_ln_r2)
        if (n_su >= 4 and converges != 1) or (n_su <= 3 and converges != 0):
            n_ge4_ok = 0
        k3_table.append({
            "N": n_su,
            "slope_ln_r2": _round_clean(slope_ln_r2, 6),
            "slope_ln_r": _round_clean(slope_ln_r, 6),
            "margin_over_4p5_ln_r2": _round_clean(net_ln_r2, 6),
            "beats_sphere_growth": converges,
        })
    checks["factor_of_2_ln_r2_and_3K3_N_ge_4_threshold"] = n_ge4_ok

    # 2. Exact AG(2,3) affine plane partition of K_9 into 4 edge-disjoint 3K_3 parallel classes
    def _pt(x_c: int, y_c: int) -> int:
        return 3 * (x_c % 3) + (y_c % 3)

    parallel_classes: list[list[tuple[int, int, int]]] = []
    parallel_classes.append([tuple(sorted(_pt(c_v, y_v) for y_v in range(3))) for c_v in range(3)])
    for slope_m in (0, 1, 2):
        cls = [tuple(sorted(_pt(x_v, slope_m * x_v + b_v) for x_v in range(3))) for b_v in range(3)]
        parallel_classes.append(cls)

    all_k9_edges = {(u, v) for u in range(9) for v in range(u + 1, 9)}
    edge_counts: dict[tuple[int, int], int] = {e: 0 for e in all_k9_edges}
    class_vertex_ok = 1
    for cls in parallel_classes:
        verts_seen: set[int] = set()
        for tri in cls:
            a_v, b_v, c_v = tri
            verts_seen.update((a_v, b_v, c_v))
            for e_pair in ((a_v, b_v), (a_v, c_v), (b_v, c_v)):
                edge_counts[e_pair] += 1
        if len(verts_seen) != 9:
            class_vertex_ok = 0

    all_once = int(all(cnt == 1 for cnt in edge_counts.values()) and len(edge_counts) == 36 and len(parallel_classes) == 4)
    checks["ag23_four_parallel_classes_exact_partition_K9"] = int(class_vertex_ok == 1 and all_once == 1)

    # 3. Direct numerical K_3 radial shell integral check: SU(2) diverges (R^{+1}), SU(3) log-diverges, SU(4) converges
    su2_shell_vals: list[dict] = []
    for r_val in (2.0, 4.0, 8.0, 16.0):
        def _su2_inner(v_val: float, u_val: float, rv: float = r_val) -> float:
            r4 = rv ** 4
            s2_sq = (u_val * u_val) / r4
            s3_sq = (v_val * v_val) / r4
            s1_sq = 1.0 - s2_sq - s3_sq
            if s1_sq <= s2_sq:
                return 0.0
            s1 = math.sqrt(s1_sq)
            vdm_scaled = (s1_sq - s2_sq) * (s1_sq - s3_sq) * (u_val * u_val - v_val * v_val)
            pot = 0.5 * (s1_sq * (u_val * u_val + v_val * v_val) + (u_val * u_val * v_val * v_val) / r4)
            return (vdm_scaled / s1) * math.exp(-pot)

        u_max = min(8.0, r_val * r_val / math.sqrt(2.0))
        val_w2, _ = integrate.dblquad(
            _su2_inner,
            0.0,
            u_max,
            lambda _u: 0.0,
            lambda u_val, rv=r_val: min(u_val, math.sqrt(max(0.0, 0.5 * (rv ** 4) - u_val * u_val))),
            epsabs=1e-7,
            epsrel=1e-6,
        )
        su2_shell_vals.append({"R": r_val, "shell_weight_W2": _round_clean(val_w2, 6)})

    w2_asymptote = su2_shell_vals[-1]["shell_weight_W2"]
    w2_ok = int(w2_asymptote > 0.25 and abs(su2_shell_vals[-1]["shell_weight_W2"] - su2_shell_vals[-2]["shell_weight_W2"]) < 0.02)

    rng_k3 = np.random.default_rng(20260301)
    cartan_slopes: dict[str, float] = {}
    cartan_rows: dict[str, list[dict]] = {}
    rhos = (2.0, 4.0, 8.0, 16.0, 32.0)

    for n_su in (2, 3, 4):
        basis_h = np.zeros((n_su - 1, n_su), dtype=np.float64)
        for k_i in range(1, n_su):
            for j_i in range(k_i):
                basis_h[k_i - 1, j_i] = 1.0
            basis_h[k_i - 1, k_i] = -float(k_i)
            basis_h[k_i - 1] /= math.sqrt(float(k_i * (k_i + 1)))

        if n_su == 2:
            lam_hats = np.array([[1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)]], dtype=np.float64)
        elif n_su == 3:
            angs = (2.0 * math.pi / 600.0) * np.arange(600, dtype=np.float64)
            coeffs = np.column_stack([np.cos(angs), np.sin(angs)])
            lam_hats = coeffs @ basis_h
        else:
            raw_z = rng_k3.standard_normal((40000, n_su - 1))
            raw_z /= np.linalg.norm(raw_z, axis=1, keepdims=1)
            lam_hats = raw_z @ basis_h

        tri_i, tri_j = np.triu_indices(n_su, k=1)
        d_sq = (lam_hats[:, tri_i] - lam_hats[:, tri_j]) ** 2
        min_gap = np.sqrt(np.min(d_sq, axis=1))
        d_sq_use = d_sq[min_gap > 0.15]

        rows_n: list[dict] = []
        log_vals: list[float] = []
        for rho_v in rhos:
            r2 = rho_v * rho_v
            inv_r2 = 1.0 / r2
            pair_fac = (r2 * d_sq_use) / ((inv_r2 + r2 * d_sq_use) ** 2)
            log_prod = np.sum(np.log(np.maximum(pair_fac, 1e-300)), axis=1)
            max_lp = float(np.max(log_prod))
            mean_prod = math.exp(max_lp) * float(np.mean(np.exp(log_prod - max_lp)))
            shell_w = (rho_v ** (3 * n_su - 4)) * mean_prod
            log_vals.append(math.log(shell_w))
            rows_n.append({"rho": rho_v, "shell_weight": float(f"{shell_w:.4e}")})
        slope_n = float(np.polyfit(np.log(rhos[2:]), log_vals[2:], 1)[0])
        cartan_slopes[f"SU({n_su})"] = _round_clean(slope_n, 4)
        cartan_rows[f"SU({n_su})"] = rows_n

    # Negative control: naive full S^1 drop of [X_2, X_3]^2 gives +1.0 wall blowup for SU(3)
    basis_su3 = np.array(
        [
            [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0],
            [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)],
        ],
        dtype=np.float64,
    )
    su3_wall_logs: list[float] = []
    for rho_v in rhos:
        r2 = rho_v * rho_v
        inv_r2 = 1.0 / r2

        def _su3_ang_integrand(th_v: float, r2_v: float = r2, inv_v: float = inv_r2) -> float:
            lh = math.cos(th_v) * basis_su3[0] + math.sin(th_v) * basis_su3[1]
            prod_v = 1.0
            for d_ij in (lh[0] - lh[1], lh[0] - lh[2], lh[1] - lh[2]):
                ds = d_ij * d_ij
                prod_v *= (r2_v * ds) / ((inv_v + r2_v * ds) ** 2)
            return prod_v

        half_w = math.pi / 6.0
        delta_w = min(0.4 * half_w, 5.0 / r2)
        val_a, _ = integrate.quad(_su3_ang_integrand, 0.0, half_w - delta_w, epsabs=1e-12, epsrel=1e-9)
        val_b, _ = integrate.quad(_su3_ang_integrand, half_w - delta_w, half_w, epsabs=1e-12, epsrel=1e-9, limit=120)
        val_c, _ = integrate.quad(_su3_ang_integrand, half_w, half_w + delta_w, epsabs=1e-12, epsrel=1e-9, limit=120)
        val_d, _ = integrate.quad(_su3_ang_integrand, half_w + delta_w, 2.0 * half_w, epsabs=1e-12, epsrel=1e-9)
        w_su3_full = (rho_v ** 5) * (val_a + val_b + val_c + val_d) / (math.pi / 3.0)
        su3_wall_logs.append(math.log(w_su3_full))
    su3_wall_slope = float(np.polyfit(np.log(rhos[2:]), su3_wall_logs[2:], 1)[0])
    cartan_slopes["SU(3)_naive_full_S1_drop_X2X3"] = _round_clean(su3_wall_slope, 4)

    checks["k3_numerical_su2_su3_divergence_vs_su4_convergence"] = int(
        w2_ok == 1
        and abs(cartan_slopes["SU(2)"]) < 0.05
        and abs(cartan_slopes["SU(3)"] + 1.0) < 0.05
        and abs(cartan_slopes["SU(4)"] + 4.0) < 0.10
        and abs(su3_wall_slope - 1.0) < 0.05
    )

    # 4. Complete Austing-Wheater D = 3 all-partition exponents alpha(3; n_1..n_k) for N = 2..12:
    #    alpha(D; n_1..n_k) = D(k - 1) - 1 - 2(D - 2) sum_{a < b} n_a n_b.
    #    For D = 3 with recursive SU(2) sub-cluster adjustment (+1 per n_a == 2):
    #      alpha_adj(3; n) = 3(k - 1) - 1 - (N^2 - sum n_j^2) + #{n_j == 2}.
    #    By discrete convexity of f(m) = m^2 + 1_{m==2}, maximizing over fixed k - 1 = j
    #    is attained at (N - j, 1, ..., 1), yielding exact worst value 4 - 2N <= -4 for ALL N >= 4.
    aw_table: dict[str, list[dict]] = {}
    aw_summary_n4_12: list[dict] = []
    aw_all_ok = 1
    for n_aw in range(2, 13):
        parts_n = [p for p in _integer_partitions(n_aw) if len(p) >= 2]
        rows_aw: list[dict] = []
        max_raw = -10**9
        max_adj = -10**9
        for pt in parts_n:
            k_cl = len(pt)
            cross_sum = sum(pt[ia] * pt[ib] for ia in range(k_cl) for ib in range(ia + 1, k_cl))
            alpha_raw = 3 * (k_cl - 1) - 1 - 2 * cross_sum
            n_su2_sub = sum(1 for x_p in pt if x_p == 2)
            alpha_adj = alpha_raw + n_su2_sub
            if alpha_raw > max_raw:
                max_raw = alpha_raw
            if alpha_adj > max_adj:
                max_adj = alpha_adj
            if n_aw <= 5:
                rows_aw.append({
                    "partition": list(pt),
                    "k_clusters": k_cl,
                    "alpha_D3": alpha_raw,
                    "su2_subcluster_count": n_su2_sub,
                    "alpha_D3_recursive_adj": alpha_adj,
                    "strictly_lt_minus_1": int(alpha_raw < -1 and alpha_adj < -1),
                })
        if n_aw <= 5:
            cartan_row = [r for r in rows_aw if r["k_clusters"] == n_aw][0]
            if cartan_row["alpha_D3"] != -((n_aw - 2) ** 2):
                aw_all_ok = 0
            aw_table[f"N={n_aw}"] = rows_aw
        if n_aw == 2 and max_raw != 0:
            aw_all_ok = 0
        if n_aw == 3 and max_raw != -1:
            aw_all_ok = 0
        if n_aw >= 4:
            expected_worst = 4 - 2 * n_aw
            # Verify discrete convexity upper envelope over j = k - 1 in 1..N-1
            env_vals = [
                4 * j_cl - 1 - n_aw * n_aw + ((n_aw - j_cl) ** 2 + (1 if (n_aw - j_cl) == 2 else 0))
                for j_cl in range(1, n_aw)
            ]
            conv_ok = int(max_adj == expected_worst and max(env_vals) == expected_worst and max_adj <= -4 and max_raw < -1)
            if conv_ok != 1:
                aw_all_ok = 0
            aw_summary_n4_12.append({
                "N": n_aw,
                "partition_count_k_ge_2": len(parts_n),
                "worst_alpha_raw": max_raw,
                "worst_alpha_adj": max_adj,
                "expected_4_minus_2N": expected_worst,
                "convexity_envelope_exact": conv_ok,
            })
    checks["austing_wheater_D3_all_partition_convexity_N2_to_N12"] = aw_all_ok

    return checks, {
        "sphere_growth_ln_r": sphere_ln_r,
        "sphere_growth_ln_r2": sphere_ln_r2,
        "star_forest_ceiling_ln_r": star_cap_ln_r,
        "star_forest_ceiling_ln_r2": star_cap_ln_r2,
        "three_K3_threshold_table": k3_table,
        "ag23_parallel_classes": [
            [[int(v) for v in tri] for tri in cls] for cls in parallel_classes
        ],
        "su2_exact_3d_k3_shell_weights": su2_shell_vals,
        "cartan_valley_radial_slopes": cartan_slopes,
        "cartan_valley_shell_rows": cartan_rows,
        "austing_wheater_D3_all_partitions": aw_table,
        "austing_wheater_D3_N4_to_N12_convexity_summary": aw_summary_n4_12,
    }


def verify_part_b_t08_nonsep_mehler_both_factors() -> tuple[dict[str, int], dict]:
    """Corrected 2-slice Quantum Mehler + KMS-CS both-factors check, GB feasibility ceilings, and Holder drop."""
    checks: dict[str, int] = {}

    # 1. Exact separated GT-GB vs separated Quantum Gibbs on E = 0 BPS boundary
    def _s_max_sep(x2_val: float, q_gibbs_flag: int) -> float:
        x_bps = (9.0 / 512.0) ** (1.0 / 3.0)
        if x2_val <= x_bps:
            return 0.0
        p2_lo = 0.25 / x2_val
        p2_hi = (4.0 / 3.0) * math.sqrt(2.0 * x2_val)
        if p2_hi <= p2_lo:
            return 0.0

        def _neg(p2_v: float) -> float:
            k_v = 4.5 * p2_v
            u_pot = math.sqrt(k_v / 36.0)
            sf = _s_ferm_exact(x2_val, 2.0 * k_v, 1.0)
            nu_x = math.sqrt(x2_val * p2_v)
            nu_u = math.sqrt(u_pot * p2_v)
            if q_gibbs_flag == 1:
                sb = 9.0 * _g_bos(min(nu_x, nu_u))
            elif q_gibbs_flag == 2:
                sb = 9.0 * _g_bos(nu_x)  # Free Heisenberg (gamma = 0)
            else:
                sb = min(9.0 * _g_bos(nu_x), 9.0 * (math.log(max(nu_u, 1e-15)) + 1.0))
            return -(sb + sf)

        res = optimize.minimize_scalar(_neg, bounds=(p2_lo, p2_hi), method="bounded", options={"xatol": 1e-11})
        return float(-res.fun)

    def _xcrit_sep(temp_val: float, q_gibbs_flag: int) -> float:
        s_tgt = _s_ims_deconfined(temp_val)
        lo = (9.0 / 512.0) ** (1.0 / 3.0) + 1e-9
        hi = 1.0
        while _s_max_sep(hi, q_gibbs_flag) < s_tgt:
            hi *= 2.0
        return float(optimize.brentq(lambda xv: _s_max_sep(xv, q_gibbs_flag) - s_tgt, lo, hi, xtol=1e-10))

    gt_table = {f"T={tv}": _round_clean(_xcrit_sep(tv, 0), 6) for tv in (0.7, 0.8, 0.9, 1.0, 1.2)}
    xc_gt_08 = gt_table["T=0.8"]
    xc_qg_08 = _xcrit_sep(0.8, 1)
    xc_free_08 = _xcrit_sep(0.8, 2)
    checks["separated_gt_ceiling_vs_quantum_gibbs_and_free_heisenberg"] = int(
        abs(xc_free_08 - 0.483553) < 2e-5
        and abs(xc_gt_08 - 0.554858) < 2e-5
        and xc_gt_08 < 0.65
        and abs(xc_qg_08 - 0.713850) < 2e-5
        and xc_qg_08 > 0.65
    )

    # 1b. Analytic crossing via unique transcendental root r_* artanh(r_*) = 27/32 for separated Gaussian formula at T = 0.8:
    #     r_* atanh(r_*) = 27/32 => r_* = 0.78915346868, C = 9.69882570668,
    #     x_* = exp((s_IMSY(0.8) - C) * 8/27) = 0.554857551436, p_* = 1.10842408681, u_* = 0.37222709580!
    r_star_sep = float(optimize.brentq(lambda y: y * math.atanh(y) - 27.0 / 32.0, 0.5, 0.95, xtol=1e-15))
    a_star_sep = 0.5 * (1.0 + r_star_sep)
    sf_star_sep = -8.0 * (a_star_sep * math.log(a_star_sep) + (1.0 - a_star_sep) * math.log(1.0 - a_star_sep))
    c_star_sep = (
        sf_star_sep
        + 9.0
        + (27.0 / 4.0) * math.log((4.0 * math.sqrt(2.0) * r_star_sep) / 3.0)
        - (9.0 / 4.0) * math.log(8.0)
    )
    s_tgt_08_cf = (((4 ** 13) * (15 ** 2) * ((math.pi / 7.0) ** 14)) ** 0.2) * (0.8 ** 1.8)
    x_star_sep = math.exp((s_tgt_08_cf - c_star_sep) * (8.0 / 27.0))
    p_star_sep = (4.0 / 3.0) * r_star_sep * math.sqrt(2.0 * x_star_sep)
    u_star_sep = math.sqrt(p_star_sep / 8.0)
    p_lo_star = 0.25 / x_star_sep
    p_hi_star = (4.0 / 3.0) * math.sqrt(2.0 * x_star_sep)
    z_star_sep = math.sqrt(x_star_sep * p_star_sep)
    bf_star_sep = 9.0 * ((z_star_sep + 0.5) * math.log(z_star_sep + 0.5) - (z_star_sep - 0.5) * math.log(z_star_sep - 0.5))
    branch1_excess_sep = bf_star_sep + sf_star_sep - s_tgt_08_cf
    sep_cf_vs_grid_err = abs(x_star_sep - xc_gt_08)
    checks["separated_gaussian_closed_form_crossing"] = int(
        abs(r_star_sep - 0.78915346868) < 1e-9
        and abs(c_star_sep - 9.69882570668) < 1e-9
        and abs(x_star_sep - 0.554857551436) < 1e-10
        and abs(p_star_sep - 1.10842408681) < 1e-9
        and abs(u_star_sep - 0.37222709580) < 1e-9
        and p_lo_star < p_star_sep < p_hi_star
        and abs(branch1_excess_sep - 1.09324827) < 1e-7
        and branch1_excess_sep > 0.0
        and sep_cf_vs_grid_err < 1e-6
    )

    # 1c. Two-temperature active-branch separation at T = 0.70 vs T = 0.80:
    #     Compare BOTH Branch 1 (free Heisenberg s_1) and Branch 2 (separated Gaussian s_2):
    #     - T = 0.70: Branch 1 root x = 0.402654512268 is active (s_2 - s_1 = +0.56091501 > 0),
    #       whereas Branch 2 alone gives x = 0.340557259868 with s_1 - s_2 = -1.73245570 < 0.
    #     - T = 0.80: Branch 2 root x = 0.554857551436 is active (s_1 - s_2 = +1.09324827 > 0),
    #       whereas Branch 1 alone gives x = 0.483552763276 with s_2 - s_1 = -0.49587182 < 0.
    def _sf_r_exact(r_v: float) -> float:
        return -4.0 * ((1.0 + r_v) * math.log(0.5 * (1.0 + r_v)) + (1.0 - r_v) * math.log(0.5 * (1.0 - r_v)))

    def _p_max_x(x_v: float) -> float:
        return (4.0 / 3.0) * math.sqrt(2.0 * x_v)

    def _der_branch1(x_v: float, r_v: float) -> float:
        nu_v = math.sqrt(x_v * _p_max_x(x_v) * r_v)
        return 9.0 * nu_v * math.atanh(0.5 / nu_v) / r_v - 8.0 * math.atanh(r_v)

    def _r_opt_branch1(x_v: float) -> float:
        return float(
            optimize.brentq(
                lambda rv: _der_branch1(x_v, rv),
                0.25 / (x_v * _p_max_x(x_v)) + 1e-13,
                1.0 - 1e-13,
                xtol=1e-15,
            )
        )

    def _s1_free_xr(x_v: float, r_v: float) -> float:
        return _sf_r_exact(r_v) + 9.0 * _g_bos(math.sqrt(x_v * _p_max_x(x_v) * r_v))

    def _s2_sep_xr(x_v: float, r_v: float) -> float:
        p_v = _p_max_x(x_v) * r_v
        return _sf_r_exact(r_v) + 9.0 * (1.0 + math.log(math.sqrt(p_v * math.sqrt(p_v / 8.0))))

    two_temp_branches: dict[str, dict] = {}
    for t_key, t_val in (("T07", 0.70), ("T08", 0.80)):
        s_imb_t = _s_ims_deconfined(t_val)
        x_b1 = float(
            optimize.brentq(
                lambda xv: _s1_free_xr(xv, _r_opt_branch1(xv)) - s_imb_t,
                0.32,
                0.60,
                xtol=1e-15,
            )
        )
        r_b1 = _r_opt_branch1(x_b1)
        p_b1 = _p_max_x(x_b1) * r_b1
        s2_minus_s1_b1 = _s2_sep_xr(x_b1, r_b1) - s_imb_t
        coll_b1 = 6.0 * p_b1 * (x_b1 - math.sqrt(p_b1 / 8.0))

        x_b2 = math.exp((s_imb_t - c_star_sep) * (8.0 / 27.0))
        p_b2 = _p_max_x(x_b2) * r_star_sep
        s1_minus_s2_b2 = _s1_free_xr(x_b2, r_star_sep) - s_imb_t
        two_temp_branches[t_key] = {
            "T": t_val,
            "s_IMSY": _round_clean(s_imb_t, 10),
            "branch1_free": {
                "x": _round_clean(x_b1, 12),
                "r": _round_clean(r_b1, 12),
                "p": _round_clean(p_b1, 10),
                "s2_minus_s1": _round_clean(s2_minus_s1_b1, 10),
                "is_active_branch": int(s2_minus_s1_b1 > 0.0),
                "six_p_x_minus_u": _round_clean(coll_b1, 8),
            },
            "branch2_separated": {
                "x": _round_clean(x_b2, 12),
                "r_star": _round_clean(r_star_sep, 12),
                "p": _round_clean(p_b2, 10),
                "s1_minus_s2": _round_clean(s1_minus_s2_b2, 10),
                "is_active_branch": int(s1_minus_s2_b2 > 0.0),
            },
        }

    b07_1 = two_temp_branches["T07"]["branch1_free"]
    b07_2 = two_temp_branches["T07"]["branch2_separated"]
    b08_1 = two_temp_branches["T08"]["branch1_free"]
    b08_2 = two_temp_branches["T08"]["branch2_separated"]
    xc_free_07 = float(b07_1["x"])
    xc_sep_b2_07 = float(b07_2["x"])
    checks["two_temperature_active_branch_separation_T07_vs_T08"] = int(
        abs(b07_1["x"] - 0.402654512268) < 1e-10
        and abs(b07_1["r"] - 0.772531974399) < 1e-10
        and abs(b07_1["p"] - 0.92435008) < 1e-7
        and abs(b07_1["s2_minus_s1"] - 0.56091501) < 1e-7
        and b07_1["is_active_branch"] == 1
        and abs(b07_2["x"] - 0.340557259868) < 1e-10
        and abs(b07_2["s1_minus_s2"] - (-1.73245570)) < 1e-7
        and b07_2["is_active_branch"] == 0
        and abs(b08_2["x"] - 0.554857551436) < 1e-10
        and abs(b08_2["r_star"] - 0.789153468682) < 1e-10
        and abs(b08_2["p"] - 1.10842409) < 1e-7
        and abs(b08_2["s1_minus_s2"] - 1.09324827) < 1e-7
        and b08_2["is_active_branch"] == 1
        and abs(b08_1["x"] - 0.483552763276) < 1e-10
        and abs(b08_1["s2_minus_s1"] - (-0.49587182)) < 1e-7
        and b08_1["is_active_branch"] == 0
    )

    # 2. Exact 2-slice Mehler Schur complement, both-factors diagonal factorization, and KMS-CS <= 1 on SU(2..4)
    rng_m = np.random.default_rng(20260302)
    w_m = 0.85
    r_m = 1.3
    coth_w = 1.0 / math.tanh(w_m)
    csch_w = 1.0 / math.sinh(w_m)
    sech_w = 1.0 / math.cosh(w_m)
    sig_q2_m = 1.0 / (2.0 * r_m * math.tanh(w_m))
    max_schur_err = 0.0
    max_diag_err = 0.0
    mehler_ineq_ok = 1
    kms_cs_ratios: dict[str, float] = {}
    for n_su in (2, 3, 4):
        _, f_su = _su_n_basis_and_f(n_su)
        d_adj = n_su * n_su - 1
        xv = rng_m.standard_normal(d_adj)
        xpv = rng_m.standard_normal(d_adj)
        ad_x = np.tensordot(xv, f_su, axes=([0], [0]))
        ad_xp = np.tensordot(xpv, f_su, axes=([0], [0]))
        a_m = 0.5 * (ad_x.T @ ad_x)
        ap_m = 0.5 * (ad_xp.T @ ad_xp)
        id_d = np.eye(d_adj, dtype=np.float64)
        k0_blk = np.block([
            [2.0 * r_m * coth_w * id_d, -2.0 * r_m * csch_w * id_d],
            [-2.0 * r_m * csch_w * id_d, 2.0 * r_m * coth_w * id_d],
        ])
        ktot = k0_blk + sla.block_diag(a_m, ap_m)
        _, ld_tot = np.linalg.slogdet(ktot)
        _, ld_0 = np.linalg.slogdet(k0_blk)
        lhs_det = math.exp(-0.5 * float(ld_tot - ld_0))
        rhs_mat = id_d + (coth_w / (2.0 * r_m)) * (a_m + ap_m) + (1.0 / (4.0 * r_m * r_m)) * (a_m @ ap_m)
        _, ld_rhs = np.linalg.slogdet(rhs_mat)
        rhs_det = math.exp(-0.5 * float(ld_rhs))
        max_schur_err = max(max_schur_err, abs(lhs_det - rhs_det))

        u_mat = 2.0 * sig_q2_m * a_m
        diag_lhs = id_d + (coth_w / r_m) * a_m + (1.0 / (4.0 * r_m * r_m)) * (a_m @ a_m)
        diag_rhs = (id_d + 0.5 * (1.0 + sech_w) * u_mat) @ (id_d + 0.5 * (1.0 - sech_w) * u_mat)
        max_diag_err = max(max_diag_err, float(np.linalg.norm(diag_lhs - diag_rhs, ord="fro")))

        i_aa = math.exp(-0.5 * float(np.linalg.slogdet(diag_lhs)[1]))
        i_1slice = math.exp(-0.5 * float(np.linalg.slogdet(id_d + u_mat)[1]))
        if i_aa > i_1slice + 1e-14:
            mehler_ineq_ok = 0
        diag_ap = id_d + (coth_w / r_m) * ap_m + (1.0 / (4.0 * r_m * r_m)) * (ap_m @ ap_m)
        i_apap = math.exp(-0.5 * float(np.linalg.slogdet(diag_ap)[1]))
        ratio_cs = lhs_det / math.sqrt(i_aa * i_apap)
        if ratio_cs > 1.0 + 1e-12:
            mehler_ineq_ok = 0
        kms_cs_ratios[f"SU({n_su})"] = _round_clean(ratio_cs, 6)
    checks["two_slice_mehler_schur_diag_and_kms_cs"] = int(
        max_schur_err < 1e-13 and max_diag_err < 1e-13 and mehler_ineq_ok == 1
    )

    # 3. Precompute Frullani-Bochner F_1(tk) and Wigner semicircle integral W(a) = 0.5 E_W[ln(1 + a (x-y)^2)]
    log_ks = np.linspace(-10.0, 10.0, 61)
    f1_grid = np.array([_f1_large_n_bochner(math.exp(float(lk)), m_half=36) for lk in log_ks], dtype=np.float64)
    f1_at_10 = _f1_large_n_bochner(10.0, m_half=50)
    f1_small_slope = _f1_large_n_bochner(1e-3, m_half=50) / 1e-3
    f_both_81cell_trial, q_tot_81, g_v_81, u1_81, u2_81 = _f_both_81cell_2000iter_trial(10.0, 1.0, n_pts=81, n_iters=2000)

    # Direct 60-point 2D Gauss-Legendre rescaled Wigner integral check against exact cell-averaged q_tot (n = 81)
    gl60_x, gl60_w = np.polynomial.legendre.leggauss(60)
    xs_w60 = 2.0 * gl60_x
    ws_w60 = (2.0 / math.pi) * np.sqrt(np.maximum(0.0, 4.0 - xs_w60 * xs_w60)) * gl60_w
    ws_w60 /= float(np.sum(ws_w60))
    d2_wig60 = (xs_w60[:, None] - xs_w60[None, :]) ** 2
    w2_wig60 = np.outer(ws_w60, ws_w60)
    cp_10 = 0.5 * (1.0 + 1.0 / math.cosh(1.0))
    cm_10 = 0.5 * (1.0 - 1.0 / math.cosh(1.0))

    def _w60_exact(a_val: float) -> float:
        return 0.5 * float(np.sum(w2_wig60 * np.log1p(a_val * d2_wig60)))

    res_wig_10_1 = optimize.minimize_scalar(
        lambda lu: 0.5 * (math.exp(lu) - 1.0 - lu)
        + _w60_exact(cp_10 * 10.0 * math.exp(lu))
        + _w60_exact(cm_10 * 10.0 * math.exp(lu)),
        bounds=(-12.0, 1.0),
        method="bounded",
    )
    f_both_wig_10_1 = float(res_wig_10_1.fun)
    u_opt_wig_10_1 = math.exp(float(res_wig_10_1.x))
    r_rad_w = 2.0 * math.sqrt(u_opt_wig_10_1)

    def _wig_cdf(x_v: float) -> float:
        xc = max(-r_rad_w, min(r_rad_w, x_v))
        return 0.5 + (
            xc * math.sqrt(max(0.0, r_rad_w * r_rad_w - xc * xc))
            + (r_rad_w * r_rad_w) * math.asin(xc / r_rad_w)
        ) / (math.pi * r_rad_w * r_rad_w)

    p_wig_81 = np.array([_wig_cdf(float(b_e)) - _wig_cdf(float(a_e)) for a_e, b_e in zip(u1_81, u2_81)], dtype=np.float64)
    p_wig_81 /= float(np.sum(p_wig_81))
    val_wig_disc_81 = (
        0.5 * float(p_wig_81 @ (q_tot_81 @ p_wig_81))
        + float(g_v_81 @ p_wig_81)
        + 0.5 * math.log(cp_10 * 10.0)
        - 0.75
    )
    disc_vs_wig_err = abs(val_wig_disc_81 - f_both_wig_10_1)
    checks["two_body_mehler_kernel_2d_integral_match"] = int(
        disc_vs_wig_err < 1e-4
        and f1_at_10 < f_both_81cell_trial <= f_both_wig_10_1 + 1e-12
        and abs(f_both_81cell_trial - 1.16546188) < 1e-5
        and abs(f_both_wig_10_1 - 1.166357) < 5e-4
    )
    bochner_f1_ok = int(
        abs(f1_at_10 - 0.97113) < 3e-3
        and abs(f1_small_slope - 1.0) < 5e-3
        and f_both_81cell_trial > f1_at_10
    )

    # 3b. (a) 45-digit mpmath.iv interval certification of explicit 35-cell rational vector
    #         on the exact same 81 cells (h = 7/135, tk = 10, w = 1, sum = 10^7) proving
    #         1.16545795745374799886 < J(b) < 1.16545795745374799887 < f_both_81cell_2000iter_trial (1.16546188),
    #     (b) Active-set numerical stationary values of the exact cell-averaged quadratic form at 100/200 cells (1-factor) and 81/162/648 cells (2-factor) (final KKT checked)
    #         vs Gauss-Chebyshev Wigner (60/120 pts: 1.16635459115),
    #     (c) Direct coupled saddle-system root solve (scipy.optimize.root, NO log interpolation!).
    mp.mp.dps = 50
    mp.iv.dps = 45
    w_rat35 = [
        45053, 110592, 147256, 181117, 211447, 239371, 265105, 288754, 310332,
        329813, 347156, 362313, 375235, 385875, 394195, 400161, 403751,
    ]
    b_rat35 = w_rat35 + [404948] + w_rat35[::-1]
    b_rat35_sum_ok = int(sum(b_rat35) == 10 ** 7 and len(b_rat35) == 35)
    h_iv = mp.iv.mpf(7) / 135
    a_iv = 5 + 10 / (mp.iv.exp(1) + mp.iv.exp(-1))
    b_iv = 10 - a_iv

    def _f_prim_iv(idx_i: int):
        x_iv = abs(idx_i) * h_iv
        y_iv = x_iv * x_iv
        t_log = y_iv * mp.iv.ln(1 + 1 / (a_iv * y_iv)) / 2 if idx_i != 0 else 0
        return (
            2 * x_iv / mp.iv.sqrt(a_iv) * mp.iv.atan2(x_iv * mp.iv.sqrt(a_iv), 1)
            - mp.iv.ln(y_iv + 1 / a_iv) / (2 * a_iv)
            + t_log
            + (y_iv - 1 / b_iv) * mp.iv.ln(1 + b_iv * y_iv) / 2
            - 3 * y_iv / 2
            + 2 * x_iv / mp.iv.sqrt(b_iv) * mp.iv.atan2(x_iv * mp.iv.sqrt(b_iv), 1)
        )

    f_iv_list = [_f_prim_iv(idx_i) for idx_i in range(-1, len(b_rat35) + 1)]
    q_iv_list = [(f_iv_list[i] - 2 * f_iv_list[i + 1] + f_iv_list[i + 2]) / (h_iv ** 2) for i in range(len(b_rat35))]
    j_iv_val = sum(
        q_c * r_c * q_iv_list[abs(i - j)] for i, q_c in enumerate(b_rat35) for j, r_c in enumerate(b_rat35)
    ) / (2 * (10 ** 14))
    j_iv_val += (
        sum(q_c * (12 * ((i - 17) ** 2) + 1) for i, q_c in enumerate(b_rat35)) * (h_iv ** 2) / (24 * (10 ** 7))
        + mp.iv.ln(a_iv) / 2
        - mp.iv.mpf(3) / 4
    )
    j_iv_lo_mp = j_iv_val.a
    j_iv_hi_mp = j_iv_val.b
    iv_cert_ok = int(
        b_rat35_sum_ok == 1
        and mp.mpf("1.16545795745374799886") < j_iv_lo_mp
        and j_iv_hi_mp < mp.mpf("1.16545795745374799887")
        and float(j_iv_hi_mp) < f_both_81cell_trial
    )

    def _prim1_qp(z_arr: np.ndarray, a_v: float) -> np.ndarray:
        rt_a = math.sqrt(a_v)
        safe_z2 = np.where(z_arr == 0.0, 1.0, z_arr * z_arr)
        return (
            2.0 * rt_a * z_arr * np.arctan(z_arr / rt_a)
            - 0.5 * a_v * np.log(z_arr * z_arr + a_v)
            + 0.5 * (z_arr * z_arr) * np.log1p(a_v / safe_z2)
        )

    def _prim2_qp(z_arr: np.ndarray, b_v: float) -> np.ndarray:
        rt_b = math.sqrt(b_v)
        z2 = z_arr * z_arr
        return 0.5 * (z2 - 1.0 / b_v) * np.log1p(b_v * z2) - 1.5 * z2 + (2.0 / rt_b) * z_arr * np.arctan(z_arr * rt_b)

    def _exact_cell_qp_mehler(t_v: float, w_v: float, n_c: int) -> tuple[float, float, float, float, int]:
        c_v = 0.5 + 0.5 / math.cosh(w_v)
        h_v = (4.2 if w_v != 0.0 else 4.1) / float(n_c)
        x_c = h_v * (np.arange(n_c, dtype=np.float64) - 0.5 * float(n_c - 1))
        q_c = np.arange(-1, n_c + 1, dtype=np.float64) * h_v
        a_arr = _prim1_qp(q_c, 1.0 / (c_v * t_v)) + (_prim2_qp(q_c, (1.0 - c_v) * t_v) if w_v != 0.0 else 0.0)
        d_idx = np.abs(np.subtract.outer(np.arange(n_c), np.arange(n_c)))
        q_mat = np.diff(a_arr, n=2)[d_idx] / (h_v * h_v)
        g_vec = 0.5 * (x_c * x_c) + (h_v * h_v) / 24.0
        ix_act = np.arange(n_c)
        sol_v = np.zeros(n_c + 1, dtype=np.float64)
        conv_qp = 0
        for _ in range(200):
            qq_sub = q_mat[np.ix_(ix_act, ix_act)]
            ones_sub = np.ones((len(ix_act), 1), dtype=np.float64)
            sol_v = np.linalg.solve(
                np.block([[qq_sub, ones_sub], [ones_sub.T, np.zeros((1, 1), dtype=np.float64)]]),
                np.r_[-g_vec[ix_act], 1.0],
            )
            if float(np.min(sol_v[:-1])) > 0.0:
                conv_qp = 1
                break
            ix_act = ix_act[sol_v[:-1] > 0.0]
        p_vec = np.zeros(n_c, dtype=np.float64)
        p_vec[ix_act] = sol_v[:-1]
        obj_v = 0.5 * float(p_vec @ (q_mat @ p_vec)) + float(g_vec @ p_vec) + 0.5 * math.log(c_v * t_v) - 0.75
        kkt_chk = float(np.min(q_mat @ p_vec + g_vec + sol_v[-1]))
        qp_ok = int(conv_qp == 1 and float(np.min(p_vec)) >= 0.0 and abs(float(np.sum(p_vec)) - 1.0) < 1e-11 and kkt_chk >= -1e-8)

        def _rate_k(k_v: float) -> float:
            if k_v <= 0.0:
                return 0.0
            rt_k = math.sqrt(k_v)
            lin_k = q_c * np.arctan(q_c * rt_k) / rt_k - np.log1p(k_v * q_c * q_c) / (2.0 * k_v)
            r_mat = 1.0 - np.diff(lin_k, n=2)[d_idx] / (h_v * h_v)
            return 0.5 * float(p_vec @ (r_mat @ p_vec))

        return obj_v, _rate_k(c_v * t_v), _rate_k((1.0 - c_v) * t_v), kkt_chk, qp_ok

    qp_1fac_rows: list[dict] = []
    qp_2fac_rows: list[dict] = []
    qp_all_ok = 1
    for n_1f in (100, 200):
        ov_1, _, _, chk_1, ok_1 = _exact_cell_qp_mehler(10.0, 0.0, n_1f)
        if ok_1 != 1:
            qp_all_ok = 0
        qp_1fac_rows.append({"n_cells": n_1f, "F1_exact_qp": _round_clean(ov_1, 11), "kkt_min": float(f"{chk_1:.2e}")})
    for n_2f in (81, 162, 648):
        ov_2, _, _, chk_2, ok_2 = _exact_cell_qp_mehler(10.0, 1.0, n_2f)
        if ok_2 != 1:
            qp_all_ok = 0
        qp_2fac_rows.append({"n_cells": n_2f, "F_both_exact_qp": _round_clean(ov_2, 11), "kkt_min": float(f"{chk_2:.2e}")})

    chebyu_wig_rows: list[dict] = []
    for n_ch in (60, 120):
        s_ch, b_ch = special.roots_chebyu(n_ch)
        b_ch = b_ch / (0.5 * math.pi)
        c_ch = 0.5 + 0.5 / math.cosh(1.0)
        z_ch = 4.0 * ((s_ch[:, None] - s_ch[None, :]) ** 2) * 10.0
        res_ch = optimize.minimize_scalar(
            lambda u_v: 0.5 * (u_v - 1.0 - math.log(u_v) + float(b_ch @ (np.log1p(c_ch * u_v * z_ch) + np.log1p((1.0 - c_ch) * u_v * z_ch)) @ b_ch)),
            bounds=(0.05, 1.0),
            method="bounded",
            options={"xatol": 1e-13},
        )
        chebyu_wig_rows.append({
            "n_pts": n_ch,
            "u_opt": _round_clean(float(res_ch.x), 11),
            "F_both_wigner_chebyu": _round_clean(float(res_ch.fun), 11),
        })

    # Direct coupled saddle-system root solve (scipy.optimize.root, ZERO log interpolation!)
    s_ch40, b_ch40 = special.roots_chebyu(40)
    z_ch40 = 4.0 * ((s_ch40[:, None] - s_ch40[None, :]) ** 2)
    b_ch40 = b_ch40 / (0.5 * math.pi)

    def _wig40_trial_rates(t_v: float, w_v: float, u_v: float) -> tuple[float, float, float]:
        a_v = t_v * (0.5 + 0.5 / math.cosh(w_v))
        d_v = t_v - a_v
        q_a = a_v * u_v * z_ch40
        r_d = d_v * u_v * z_ch40
        val_w = 0.5 * (u_v - 1.0 - math.log(u_v) + float(b_ch40 @ (np.log1p(q_a) + np.log1p(r_d)) @ b_ch40))
        hp_w = 0.5 * float(b_ch40 @ (q_a / (1.0 + q_a)) @ b_ch40)
        hm_w = 0.5 * float(b_ch40 @ (r_d / (1.0 + r_d)) @ b_ch40)
        return val_w, hp_w, hm_w

    def _coupled_saddle_res(y_vec: np.ndarray, n_mode: int) -> list[float]:
        x_v, p_v, w_v, r_v, gam_v = float(y_vec[0]), float(y_vec[1]), float(y_vec[2]), float(y_vec[3]), float(y_vec[4])
        t_v = 9.0 * gam_v / ((2.0 * r_v * math.tanh(w_v)) ** 2)
        if n_mode > 0:
            ff_v, hp_v, hm_v, _, _ = _exact_cell_qp_mehler(t_v, w_v, n_mode)
        else:
            ff_v, hp_v, hm_v = _wig40_trial_rates(t_v, w_v, float(y_vec[5]))
        g_tot = hp_v + hm_v
        c_v = 0.5 + 0.5 / math.cosh(w_v)
        fw_v = -0.5 * (hp_v / c_v - hm_v / (1.0 - c_v)) * math.tanh(w_v) / math.cosh(w_v)
        p_max_v = _p_max_x(x_v)
        s_val = -9.0 * math.log(2.0 * math.sinh(w_v)) + 9.0 * w_v * (r_v * x_v + p_v / r_v) + 4.5 * gam_v * p_v - 4.0 * ff_v + _sf_r_exact(p_v / p_max_v)
        eqs = [
            s_val - s_tgt_08_cf,
            9.0 * w_v / r_v + 4.5 * gam_v - (8.0 / p_max_v) * math.atanh(p_v / p_max_v),
            -9.0 / math.tanh(w_v) - 4.0 * fw_v + 8.0 * g_tot / (math.sinh(w_v) * math.cosh(w_v)) + 9.0 * (r_v * x_v + p_v / r_v),
            8.0 * g_tot / r_v + 9.0 * w_v * (x_v - p_v / (r_v * r_v)),
            -4.0 * g_tot / gam_v + 4.5 * p_v,
        ]
        if n_mode == 0:
            eqs.append(float(y_vec[5]) - 1.0 + 2.0 * g_tot)
        return eqs

    y_init_sad = [0.498668, 1.025, 0.744, 1.234, 0.1565, 0.65]
    saddle_root_rows: list[dict] = []
    saddle_roots_ok = 1
    saddle_max_res = 0.0
    expected_saddle_xs = {0: 0.49853342348, 81: 0.49850856193, 162: 0.49850758787, 324: 0.49850741376}
    for n_mode in (0, 81, 162, 324):
        y0_m = y_init_sad if n_mode == 0 else y_init_sad[:5]
        res_r = optimize.root(lambda xv, nm=n_mode: _coupled_saddle_res(xv, nm), y0_m, tol=1e-10)
        res_max_r = float(np.max(np.abs(res_r.fun)))
        saddle_max_res = max(saddle_max_res, res_max_r)
        x_root_r = float(res_r.x[0])
        kkt_fin_val = 0.0
        qp_kkt_fin_ok = 1
        if n_mode > 0:
            w_fin = float(res_r.x[2])
            r_fin = float(res_r.x[3])
            gam_fin = float(res_r.x[4])
            t_fin = 9.0 * gam_fin / ((2.0 * r_fin * math.tanh(w_fin)) ** 2)
            _, _, _, kkt_fin_val, qp_kkt_fin_ok = _exact_cell_qp_mehler(t_fin, w_fin, n_mode)
        if not (
            int(res_r.success) == 1
            and res_max_r < 2e-12
            and abs(x_root_r - expected_saddle_xs[n_mode]) < 1e-9
            and qp_kkt_fin_ok == 1
            and kkt_fin_val >= -1e-8
        ):
            saddle_roots_ok = 0
        row_sad = {
            "mode": "wigner_chebyu_40pt" if n_mode == 0 else f"exact_qp_{n_mode}cell",
            "n_cells_or_0_wigner": n_mode,
            "x_crit": _round_clean(x_root_r, 11),
            "p": _round_clean(float(res_r.x[1]), 10),
            "w": _round_clean(float(res_r.x[2]), 10),
            "r": _round_clean(float(res_r.x[3]), 10),
            "gamma": _round_clean(float(res_r.x[4]), 10),
            "max_residual": float(f"{res_max_r:.2e}"),
        }
        if n_mode > 0:
            row_sad["final_qp_kkt_min"] = float(f"{kkt_fin_val:.2e}")
            row_sad["final_qp_kkt_ok"] = int(qp_kkt_fin_ok)
        saddle_root_rows.append(row_sad)

    checks["two_body_81cell_45digit_interval_rational_witness_and_direct_saddle_roots"] = int(
        iv_cert_ok == 1
        and qp_all_ok == 1
        and abs(qp_1fac_rows[0]["F1_exact_qp"] - 0.97112781417) < 1e-9
        and abs(qp_1fac_rows[1]["F1_exact_qp"] - 0.97112650830) < 1e-9
        and abs(qp_2fac_rows[0]["F_both_exact_qp"] - 1.16545795745) < 1e-9
        and abs(qp_2fac_rows[1]["F_both_exact_qp"] - 1.16544627064) < 1e-9
        and abs(qp_2fac_rows[2]["F_both_exact_qp"] - 1.16544400228) < 1e-9
        and abs(qp_2fac_rows[0]["F_both_exact_qp"] - float(j_iv_lo_mp)) < 1e-11
        and abs(chebyu_wig_rows[0]["F_both_wigner_chebyu"] - 1.16635459115) < 1e-9
        and abs(chebyu_wig_rows[1]["F_both_wigner_chebyu"] - 1.16635459115) < 1e-9
        and qp_2fac_rows[-1]["F_both_exact_qp"] < qp_2fac_rows[0]["F_both_exact_qp"] < f_both_81cell_trial < chebyu_wig_rows[-1]["F_both_wigner_chebyu"]
        and saddle_roots_ok == 1
        and saddle_max_res < 2e-12
    )

    def _f1_interp(tk_v: float) -> float:
        if tk_v <= 1e-10:
            return 0.0
        lk = math.log(tk_v)
        if lk < -10.0:
            return 1.0 * tk_v
        if lk > 10.0:
            return float(f1_grid[-1]) + 0.5 * (lk - 10.0)
        return float(np.interp(lk, log_ks, f1_grid))

    gl_x, gl_w = np.polynomial.legendre.leggauss(20)
    xs_w = 2.0 * gl_x
    ws_w = (2.0 / math.pi) * np.sqrt(np.maximum(0.0, 4.0 - xs_w * xs_w)) * gl_w
    ws_w /= float(np.sum(ws_w))
    d2_wig = (xs_w[:, None] - xs_w[None, :]) ** 2
    w2_wig = np.outer(ws_w, ws_w)
    l_as = np.linspace(-14.0, 14.0, 141)
    w_grid = np.array([0.5 * float(np.sum(w2_wig * np.log1p(math.exp(float(la)) * d2_wig))) for la in l_as])

    def _w_interp(a_v: float) -> float:
        if a_v <= 1e-12:
            return a_v
        la = math.log(a_v)
        if la < -14.0:
            return a_v
        if la > 14.0:
            return float(w_grid[-1]) + 0.5 * (la - 14.0)
        return float(np.interp(la, l_as, w_grid))

    def _f_both_rescaled_wig(tk_v: float, w_v: float) -> float:
        if tk_v <= 1e-14:
            return 0.0
        cp_w = 0.5 * (1.0 + 1.0 / math.cosh(w_v))
        cm_w = 0.5 * (1.0 - 1.0 / math.cosh(w_v))

        def _obj_u(lu: float) -> float:
            u_v = math.exp(lu)
            return 0.5 * (u_v - 1.0 - lu) + _w_interp(cp_w * tk_v * u_v) + _w_interp(cm_w * tk_v * u_v)

        res_u = optimize.minimize_scalar(_obj_u, bounds=(-12.0, 1.0), method="bounded")
        return max(0.0, float(res_u.fun))

    def _f_k3_gb(tk_v: float) -> float:
        if tk_v <= 1e-14:
            return 0.0
        u_opt = (-1.0 + math.sqrt(1.0 + 16.0 * tk_v)) / (8.0 * tk_v)
        return 1.5 * (u_opt - 1.0 - math.log(u_opt)) + 3.0 * tk_v * u_opt * u_opt

    def _sub_graph_gb_m(w_v: float, r_v: float, g_v: float, n_mat: int, n_edges: float, m_slices: int) -> float:
        if g_v <= 1e-14:
            return 0.0
        tau = (2.0 * w_v) / float(m_slices)
        cs = np.cos(2.0 * math.pi * np.arange(m_slices) / float(m_slices))
        lams = 2.0 * r_v * (1.0 / math.tanh(tau) - cs / math.sinh(tau))
        # Exact monotone Newton solve for stationarity c = k_fac * mean(1 / (lams + c))
        k_fac = (4.0 * float(n_edges) * g_v) / (float(n_mat) * float(m_slices))
        c_v = math.sqrt(k_fac)
        for _ in range(10):
            inv_lc = 1.0 / (lams + c_v)
            f_val = c_v - k_fac * float(np.mean(inv_lc))
            fp_val = 1.0 + k_fac * float(np.mean(inv_lc * inv_lc))
            step_c = f_val / fp_val
            c_v = max(1e-15, c_v - step_c)
            if abs(step_c) <= 1e-13 * max(1.0, c_v):
                break
        us = 1.0 / (lams + c_v)
        ua = float(np.mean(us))
        return max(0.0, 0.5 * float(n_mat) * float(np.sum(lams * us - 1.0 - np.log(lams * us))) + float(n_edges) * g_v * ua * ua)

    def _sub_graph_gb_minf(w_v: float, r_v: float, g_v: float, n_mat: int, n_edges: float) -> float:
        if g_v <= 1e-14:
            return 0.0
        l0 = w_v + math.log1p(-math.exp(-2.0 * w_v)) if w_v > 20.0 else math.log(2.0 * math.sinh(w_v))
        # Exact monotone Newton solve for (a^2 - 1) * a * tanh(w * a) = c_rhs on a > 1
        c_rhs = (float(n_edges) * g_v) / (float(n_mat) * w_v * r_v * r_v)
        a_v = max(1.0 + 1e-9, (1.0 + c_rhs / max(math.tanh(w_v), 1e-8)) ** (1.0 / 3.0))
        for _ in range(12):
            wa = w_v * a_v
            th_wa = math.tanh(wa)
            sech2_wa = 1.0 - th_wa * th_wa
            h_val = (a_v * a_v - 1.0) * a_v * th_wa - c_rhs
            hp_val = (3.0 * a_v * a_v - 1.0) * th_wa + w_v * a_v * (a_v * a_v - 1.0) * sech2_wa
            step_a = h_val / max(hp_val, 1e-15)
            a_v = max(1.0 + 1e-12, a_v - step_a)
            if abs(step_a) <= 1e-13 * a_v:
                break
        wa = w_v * a_v
        la_s = wa + math.log1p(-math.exp(-2.0 * wa)) if wa > 20.0 else math.log(2.0 * math.sinh(wa))
        t_wa = math.tanh(wa)
        x2_tr = 1.0 / (2.0 * r_v * a_v * t_wa)
        return max(
            0.0,
            float(n_mat) * (la_s - l0)
            + float(n_mat) * w_v * (1.0 - a_v * a_v) / (2.0 * a_v * t_wa)
            + float(n_edges) * g_v * x2_tr * x2_tr,
        )

    def _sub_m2_decoupled_k3(w_v: float, r_v: float, g_v: float) -> float:
        s0 = 1.0 / (2.0 * r_v * math.tanh(0.5 * w_v))
        s1 = 1.0 / (2.0 * r_v / math.tanh(0.5 * w_v))
        return 3.0 * (_f_k3_gb(g_v * s0 * s0) + _f_k3_gb(g_v * s1 * s1))

    def _s_max_dual(x2_val: float, sub_fn, holder_penalty: float = 0.0) -> float:
        p2_lo = 0.25 / x2_val + 1e-6
        p2_hi = (4.0 / 3.0) * math.sqrt(2.0 * x2_val) - 1e-6

        def _s_bos(p2_v: float) -> float:
            v_v = 4.5 * p2_v
            nu = math.sqrt(x2_val * p2_v)

            def _obj(params: np.ndarray) -> float:
                lw, lr, lg = float(params[0]), float(params[1]), float(params[2])
                if lw < -10.0 or lw > 5.0 or lr < -8.0 or lr > 8.0 or lg > 12.0:
                    return 1e9
                w_v = math.exp(lw)
                r_v = math.exp(lr)
                gam = math.exp(lg) if lg > -25.0 else 0.0
                sig_q2 = 1.0 / (2.0 * r_v * math.tanh(w_v))
                ls = w_v + math.log1p(-math.exp(-2.0 * w_v)) if w_v > 20.0 else math.log(2.0 * math.sinh(w_v))
                pen = holder_penalty if gam > 0.0 else 0.0
                return -9.0 * ls - sub_fn(w_v, r_v, gam, sig_q2) + 9.0 * w_v * (r_v * x2_val + p2_v / r_v) + gam * v_v + pen

            w0 = 0.5 * math.log((nu + 0.5) / (nu - 0.5)) if nu > 0.501 else 2.0
            r0 = math.sqrt(p2_v / x2_val)
            best_v = 9.0 * _g_bos(nu)
            for lg0 in (-3.0, 1.0):
                res_m = optimize.minimize(
                    _obj,
                    [math.log(w0), math.log(r0), lg0],
                    method="Nelder-Mead",
                    options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 380},
                )
                if float(res_m.fun) < best_v:
                    best_v = float(res_m.fun)
            return best_v

        res_p = optimize.minimize_scalar(
            lambda p2_v: -(_s_bos(p2_v) + _s_ferm_exact(x2_val, 9.0 * p2_v, 1.0)),
            bounds=(p2_lo, p2_hi),
            method="bounded",
            options={"xatol": 3e-5},
        )
        return float(-res_p.fun)

    def _solve_xcrit(sub_fn, temp_val: float = 0.8, holder_pen: float = 0.0, lo: float = 0.35, hi: float = 0.80) -> float:
        s_t = _s_ims_deconfined(temp_val)
        return float(optimize.brentq(lambda xv: _s_max_dual(xv, sub_fn, holder_pen) - s_t, lo, hi, xtol=3e-5))

    s_tgt_08 = _s_ims_deconfined(0.8)
    xc_gt_07 = gt_table["T=0.7"]

    # Dual-formula numerical estimates and sub-0.65 GB surrogates (NOT certified upper bounds)
    sub_4m_1f = lambda w, r, g, s: 4.0 * _f1_interp(9.0 * g * s * s)
    sub_4m_2f = lambda w, r, g, s: 4.0 * _f_both_rescaled_wig(9.0 * g * s * s, w)
    sub_4m_m2_gb = lambda w, r, g, s: _sub_graph_gb_m(w, r, g, 8, 36.0, 2)
    sub_4m_minf_gb = lambda w, r, g, s: _sub_graph_gb_minf(w, r, g, 8, 36.0)
    sub_3k3_1s = lambda w, r, g, s: 3.0 * _f_k3_gb(4.0 * g * s * s)
    sub_3k3_m2_dec = lambda w, r, g, s: _sub_m2_decoupled_k3(w, r, g)

    # Super-0.65 Gibbs-Bogoliubov surrogate thresholds (NOT rigorous upper bounds on S_max or necessary conditions)
    sub_k9_m2_gb = lambda w, r, g, s: _sub_graph_gb_m(w, r, g, 9, 36.0, 2)
    sub_k9_m4_gb = lambda w, r, g, s: _sub_graph_gb_m(w, r, g, 9, 36.0, 4)
    sub_k9_minf_gb = lambda w, r, g, s: _sub_graph_gb_minf(w, r, g, 9, 36.0)

    xc_4m_1f = _solve_xcrit(sub_4m_1f, 0.8, 0.0, 0.35, 0.70)
    xc_4m_2f = _solve_xcrit(sub_4m_2f, 0.8, 0.0, 0.35, 0.70)
    xc_4m_m2_gb = _solve_xcrit(sub_4m_m2_gb, 0.8, 0.0, 0.40, 0.70)
    xc_4m_minf_gb = _solve_xcrit(sub_4m_minf_gb, 0.8, 0.0, 0.40, 0.70)
    xc_3k3_1s_08 = _solve_xcrit(sub_3k3_1s, 0.8, 0.0, 0.40, 0.75)
    xc_3k3_1s_07 = _solve_xcrit(sub_3k3_1s, 0.7, 0.0, 0.30, 0.60)
    xc_3k3_m2_dec = _solve_xcrit(sub_3k3_m2_dec, 0.8, 0.0, 0.40, 0.75)

    xc_k9_m2_gb = _solve_xcrit(sub_k9_m2_gb, 0.8, 0.0, 0.50, 0.80)
    xc_k9_m4_gb = _solve_xcrit(sub_k9_m4_gb, 0.8, 0.0, 0.55, 0.80)
    xc_k9_minf_gb = _solve_xcrit(sub_k9_minf_gb, 0.8, 0.0, 0.55, 0.80)

    # Parallelogram Holder (9/4) ln 2 drop from K_9 M=2 GB (0.665028) -> free Heisenberg (0.483553)!
    holder_9_4_ln2 = 2.25 * math.log(2.0)
    xc_k9_m2_holder = _solve_xcrit(sub_k9_m2_gb, 0.8, holder_9_4_ln2, 0.35, 0.70)

    s_065_4m_2f = _s_max_dual(0.65, sub_4m_2f)
    s_065_3k3_1s = _s_max_dual(0.65, sub_3k3_1s)
    s_065_qg = _s_max_sep(0.65, 1)

    # Two-sided test of analytic O(w^2) KMS-CS collapse criterion 6 * (x2 - u_pot) * p2 = 1
    def _saddle_collapse_param(xc_val: float) -> tuple[float, float, float]:
        res_s = optimize.minimize_scalar(
            lambda p2_v: -(
                min(
                    9.0 * _g_bos(math.sqrt(xc_val * p2_v)),
                    9.0 * (math.log(max(math.sqrt(math.sqrt(4.5 * p2_v / 36.0) * p2_v), 1e-15)) + 1.0),
                )
                + _s_ferm_exact(xc_val, 9.0 * p2_v, 1.0)
            ),
            bounds=(0.25 / xc_val, (4.0 / 3.0) * math.sqrt(2.0 * xc_val)),
            method="bounded",
            options={"xatol": 1e-10},
        )
        p2_s = float(res_s.x)
        u_s = math.sqrt(4.5 * p2_s / 36.0)
        return p2_s, u_s, 6.0 * (xc_val - u_s) * p2_s

    p2_sad_07, u_pot_sad_07, collapse_param_07 = _saddle_collapse_param(float(b07_1["x"]))
    p2_sad, u_pot_sad, collapse_param = _saddle_collapse_param(float(b08_2["x"]))

    # Explicit Obs. 2 ceiling-exceeded witness at T = 0.8, x_2 = 0.65, p_2 = 1.15:
    # Proves directly that x_crit < 0.65 on an increasing upper-bound branch means the
    # relaxation ceiling ALREADY exceeds s_IMSY(0.80) before x_2 = 0.65 (does NOT exclude 0.65!).
    x2_wit, p2_wit = 0.65, 1.15
    k_wit = 4.5 * p2_wit
    u_pot_wit = math.sqrt(k_wit / 36.0)
    s_ferm_wit = _s_ferm_exact(x2_wit, 2.0 * k_wit, 1.0)
    nu_x_wit = math.sqrt(x2_wit * p2_wit)
    nu_u_wit = math.sqrt(u_pot_wit * p2_wit)
    s_free_wit = 9.0 * _g_bos(nu_x_wit) + s_ferm_wit
    s_sep_gt_wit = min(9.0 * _g_bos(nu_x_wit), 9.0 * (math.log(nu_u_wit) + 1.0)) + s_ferm_wit

    checks["two_slice_mehler_both_factors_nogo_and_parallelogram_holder_drop"] = int(
        bochner_f1_ok == 1
        and collapse_param_07 < 1.0
        and xc_3k3_1s_07 > xc_gt_07 + 4e-3
        and xc_4m_1f < xc_4m_2f < xc_4m_m2_gb < xc_4m_minf_gb < 0.65
        and abs(xc_3k3_1s_08 - xc_gt_08) < 5e-4
        and xc_3k3_m2_dec < 0.65
        and collapse_param > 1.0
        and s_065_qg < s_tgt_08 < s_065_3k3_1s < s_065_4m_2f
        and abs(xc_k9_m2_gb - 0.665028) < 1e-4
        and abs(xc_k9_minf_gb - xc_qg_08) < 2e-4
        and abs(xc_k9_m2_holder - 0.483553) < 1e-4
    )
    checks["obs2_ceiling_exceeded_witness_at_x2_0p65_p2_1p15"] = int(
        abs(s_ferm_wit - 2.96347448) < 1e-6
        and abs(s_free_wit - 10.09184224) < 1e-6
        and abs(s_sep_gt_wit - 8.22812413) < 1e-6
        and abs(s_tgt_08 - 7.71080267) < 1e-6
        and s_sep_gt_wit > s_tgt_08
        and s_free_wit > s_sep_gt_wit
    )

    # 3c. Positive-energy e > 0 free-Heisenberg bounds (T = 0.70 and T = 0.80):
    #     Compare e = 0 baseline vs CS e > 0 vs Virial e > 0 with e(T) = E_Omega = (9/14) T s_IMSY(T)!
    pos_e_rows: list[dict] = []
    pos_e_ok = 1
    pos_e_expected = {
        0.70: (0.402654512268, 0.213235866905, 0.302300089654),
        0.80: (0.483552763276, 0.223637788972, 0.325854357119),
    }
    mode_names_pe = ("e0_free_heisenberg", "cs_e_pos_free_heisenberg", "virial_e_pos_free_heisenberg")
    for t_pe in (0.70, 0.80):
        s_pe = (((4 ** 13) * (15 ** 2) * ((math.pi / 7.0) ** 14)) ** 0.2) * (t_pe ** 1.8)
        e_pe = (9.0 / 14.0) * s_pe * t_pe

        def _active_pe(x_v: float, mode_i: int, e_val: float = e_pe) -> tuple[float, float, float]:
            p_cap = 4.0 * math.sqrt(2.0 * x_v) / 3.0
            a_e = math.sqrt(2.0 * e_val) / 3.0
            lo_p = 0.25 / x_v
            if mode_i == 0:
                hi_p = p_cap
            elif mode_i == 1:
                hi_p = (0.5 * (a_e + math.sqrt(a_e * a_e + 4.0 * p_cap))) ** 2
            else:
                hi_p = p_cap + (4.0 * e_val) / 27.0
            if hi_p <= lo_p:
                return 0.0, 0.0, 0.0

            def _ratio_pe(p_v: float) -> tuple[float, float]:
                if mode_i == 0:
                    t_num, u_der = p_v, 1.0
                elif mode_i == 1:
                    rt_p = math.sqrt(p_v)
                    t_num, u_der = p_v - a_e * rt_p, 1.0 - a_e / (2.0 * rt_p)
                else:
                    t_num, u_der = p_v - (4.0 * e_val) / 27.0, 1.0
                return max(0.0, t_num / p_cap), u_der / p_cap

            def _ds_pe(p_v: float) -> float:
                nu_v = math.sqrt(x_v * p_v)
                lv, rv = _ratio_pe(p_v)
                return 9.0 * (nu_v / p_v) * math.atanh(0.5 / nu_v) - 8.0 * rv * math.atanh(lv)

            p_sol = float(optimize.brentq(_ds_pe, lo_p + 1e-13, hi_p - 1e-13, xtol=1e-15))
            nu_sol = math.sqrt(x_v * p_sol)
            r_sol = _ratio_pe(p_sol)[0]
            phi_sol = (
                9.0 * ((nu_sol + 0.5) * math.log(nu_sol + 0.5) - (nu_sol - 0.5) * math.log(nu_sol - 0.5))
                - 4.0 * ((1.0 + r_sol) * math.log(0.5 * (1.0 + r_sol)) + (1.0 - r_sol) * math.log(0.5 * (1.0 - r_sol)))
            )
            return phi_sol, p_sol, r_sol

        xcs_t: list[float] = []
        for mode_i in (0, 1, 2):
            xc_pe = float(
                optimize.brentq(lambda y_v, mi=mode_i: _active_pe(y_v, mi)[0] - s_pe, 0.1, 0.65, xtol=1e-14)
            )
            phi_sol_pe, p_sol_pe, r_sol_pe = _active_pe(xc_pe, mode_i)
            phi_65_pe, _, _ = _active_pe(0.65, mode_i)
            xcs_t.append(xc_pe)
            if not (
                abs(xc_pe - pos_e_expected[t_pe][mode_i]) < 1e-8
                and abs(phi_sol_pe - s_pe) < 1e-9
                and phi_65_pe > s_pe
            ):
                pos_e_ok = 0
            pos_e_rows.append({
                "T": t_pe,
                "mode": mode_names_pe[mode_i],
                "E_target": _round_clean(e_pe, 8),
                "S_target": _round_clean(s_pe, 8),
                "x_crit": _round_clean(xc_pe, 10),
                "p_opt": _round_clean(p_sol_pe, 8),
                "r_opt": _round_clean(r_sol_pe, 8),
                "ceiling_at_x2_0p65": _round_clean(phi_65_pe, 8),
            })
        if not (xcs_t[1] < xcs_t[2] < xcs_t[0] < 0.65):
            pos_e_ok = 0
    checks["obs2_positive_energy_free_heisenberg_bounds"] = pos_e_ok

    # 3d. 81-cell exact non-convexity (d^T Q d in (-2038, -2037), midpoint-mean gap > 0.15529)
    #     AND 70-digit mpmath.iv Schur-complement unique global minimum certification on the 81 cells!
    old_iv_dps_3d = mp.iv.dps
    old_mp_dps_3d = mp.mp.dps
    try:
        mp.iv.dps = 48
        num_nc = mp.iv.mpf
        a_nc = 5 + 10 / (mp.iv.exp(1) + mp.iv.exp(-1))
        b_nc = 10 - a_nc
        ab_nc_ok = int(0 < b_nc < 2 and b_nc < a_nc < 9)

        def _h_iv_nc(z_v):
            s_v = z_v * z_v
            t_log_v = s_v * mp.iv.ln(1 + 1 / (a_nc * s_v)) / 2 if z_v != 0 else 0
            return (
                2 * z_v / mp.iv.sqrt(a_nc) * mp.iv.atan2(z_v * mp.iv.sqrt(a_nc), 1)
                - mp.iv.ln(s_v + 1 / a_nc) / (2 * a_nc)
                + t_log_v
                + (s_v - 1 / b_nc) * mp.iv.ln(1 + b_nc * s_v) / 2
                - 3 * s_v / 2
                + 2 * z_v / mp.iv.sqrt(b_nc) * mp.iv.atan2(z_v * mp.iv.sqrt(b_nc), 1)
            )

        h_nc = num_nc(7) / 135
        dqd_iv = (4 * (_h_iv_nc(40 * h_nc) - _h_iv_nc(num_nc(0))) - 2 * (_h_iv_nc(81 * h_nc) - 2 * _h_iv_nc(41 * h_nc) + _h_iv_nc(h_nc))) / (h_nc ** 2)
        gap_nc_iv = -dqd_iv / (2 * (81 ** 2))
        nc_81_ok = int(ab_nc_ok == 1 and -2038 < dqd_iv < -2037 and gap_nc_iv > num_nc("0.15529"))

        # 70-digit mpmath.iv Schur-complement unique global minimum certification on the 81 cells
        mp.iv.dps = 70
        num_sc = mp.iv.mpf
        a_sc = 5 + 10 / (mp.iv.exp(1) + mp.iv.exp(-1))
        b_sc = 10 - a_sc
        n_sc = 81
        h_sc = num_sc(7) / 135

        def _h_iv_sc(k_i: int):
            z_v = abs(k_i) * h_sc
            s_v = z_v * z_v
            t_log_v = s_v * mp.iv.ln(1 + 1 / (a_sc * s_v)) / 2 if k_i != 0 else 0
            return (
                2 * z_v / mp.iv.sqrt(a_sc) * mp.iv.atan2(z_v * mp.iv.sqrt(a_sc), 1)
                - mp.iv.ln(s_v + 1 / a_sc) / (2 * a_sc)
                + t_log_v
                + (s_v - 1 / b_sc) * mp.iv.ln(1 + b_sc * s_v) / 2
                - 3 * s_v / 2
                + 2 * z_v / mp.iv.sqrt(b_sc) * mp.iv.atan2(z_v * mp.iv.sqrt(b_sc), 1)
            )

        prim_sc = [_h_iv_sc(ii) for ii in range(-1, n_sc + 1)]
        q_sc = [(prim_sc[ii] - 2 * prim_sc[ii + 1] + prim_sc[ii + 2]) / (h_sc ** 2) for ii in range(n_sc)]
        c_mid = 40
        g_sc = [(12 * ((ii - c_mid) ** 2) + 1) * (h_sc ** 2) / 24 for ii in range(n_sc)]
        const_sc = mp.iv.ln(a_sc) / 2 - num_sc(3) / 4
        start_a, stop_a = 23, 58
        outside_a = [ii for ii in range(n_sc) if ii < start_a or ii >= stop_a]
        cols_sc: list[list[tuple[int, int]]] = [[(ii, 1), (ii + 1, -1)] for ii in range(start_a, stop_a - 1)]
        m_sc = len(cols_sc)
        cols_sc += [[(ii, 1), (c_mid, -1)] for ii in outside_a]
        cols_sc += [[(c_mid, 1)]]
        m_mat = [[num_sc(0)] * n_sc for _ in range(n_sc)]
        for ii, ci in enumerate(cols_sc):
            for jj in range(ii, n_sc):
                m_mat[ii][jj] = sum(si * sj * q_sc[abs(a1 - a2)] for a1, si in ci for a2, sj in cols_sc[jj])
            m_mat[ii][-1] += sum(si * g_sc[a1] for a1, si in ci)
        m_mat[-1][-1] += g_sc[c_mid] + 2 * const_sc

        schur_piv_pos_ok = int(len(cols_sc) == n_sc)
        for kk in range(m_sc):
            if not (m_mat[kk][kk] > 0):
                schur_piv_pos_ok = 0
                break
            for ii in range(kk + 1, n_sc):
                fac_k = m_mat[kk][ii] / m_mat[kk][kk]
                for jj in range(ii, n_sc):
                    m_mat[ii][jj] -= fac_k * m_mat[kk][jj]

        y_sc = [num_sc(0)] * m_sc
        for kk in range(m_sc - 1, -1, -1):
            y_sc[kk] = -(m_mat[kk][-1] + sum(m_mat[kk][jj] * y_sc[jj] for jj in range(kk + 1, m_sc))) / m_mat[kk][kk]
        p_sc = [num_sc(0)] * n_sc
        p_sc[c_mid] = num_sc(1)
        for ii in range(m_sc):
            for jj, sgn_v in cols_sc[ii]:
                p_sc[jj] += sgn_v * y_sc[ii]
        ids_ext = range(m_sc, n_sc - 1)
        rs_sc = [m_mat[ii][-1] for ii in ids_ext]
        b_upper_sc = [m_mat[ii][jj] + m_mat[ii][-1] + m_mat[jj][-1] for ii in ids_ext for jj in range(ii, n_sc - 1)]
        j0_sc = m_mat[-1][-1] / 2

        min_piv_sc = min(m_mat[kk][kk].a for kk in range(m_sc))
        min_mass_sc = min(x_p.a for x_p in p_sc[start_a:stop_a])
        min_rgrad_sc = min(x_r.a for x_r in rs_sc)
        min_bshift_sc = min(x_b.a for x_b in b_upper_sc)
        j0_width_sc = j0_sc.b - j0_sc.a

        mp.mp.dps = 70
        schur_cert_ok = int(
            schur_piv_pos_ok == 1
            and min_piv_sc > mp.mpf("4.115")
            and min_mass_sc > mp.mpf("0.0045")
            and (1 in sum(p_sc))
            and min_rgrad_sc > mp.mpf("0.021")
            and min_bshift_sc > mp.mpf("0.062")
            and mp.mpf("1.16545795745365556636559200") < j0_sc.a
            and j0_sc.b < mp.mpf("1.16545795745365556636559201")
            and j0_width_sc < mp.mpf("1e-24")
        )
        dqd_lo_str = mp.nstr(dqd_iv.a, 18)
        dqd_hi_str = mp.nstr(dqd_iv.b, 18)
        gap_nc_lo_str = mp.nstr(gap_nc_iv.a, 16)
        min_piv_str = mp.nstr(min_piv_sc, 16)
        min_mass_str = mp.nstr(min_mass_sc, 16)
        min_rgrad_str = mp.nstr(min_rgrad_sc, 16)
        min_bshift_str = mp.nstr(min_bshift_sc, 16)
        j0_lo_str = mp.nstr(j0_sc.a, 30)
        j0_hi_str = mp.nstr(j0_sc.b, 30)
        j0_width_flt = float(f"{float(j0_width_sc):.3e}")

        # 3e. 48-digit mpmath.iv monotone quantile-transport continuum enclosure
        #     PLUS fast independent 55-digit non-iv mpmath.mp cross-check!
        mp.iv.dps = 48
        num_qt = mp.iv.mpf
        a_qt = 5 + 10 / (mp.iv.exp(1) + mp.iv.exp(-1))
        b_qt = 10 - a_qt
        r_qt_str = "0.9010255846176172"
        c_qt_strs = (
            "1", "-0.10320895014842095", "0.0025115144032798417",
            "0.0004717584293229725", "9.577301280490482e-05",
            "-1.6606044014447068e-07", "-4.722166767575117e-06",
            "-8.558430403871608e-07", "1.046904649068349e-07",
            "6.611243952810442e-08", "5.617306730418194e-09",
            "-2.874358377992559e-09", "-8.485229476511642e-10",
            "2.3770608339984607e-11", "4.761415066913854e-11",
        )
        r_qt = num_qt(r_qt_str)
        c_qt = [num_qt(xs) for xs in c_qt_strs]
        d_qt = 2 * (len(c_qt) - 1)
        cmin_qt = c_qt[0] - sum((2 * j_i + 1) * abs(c_qt[j_i]) for j_i in range(1, len(c_qt)))
        n_qt = 160
        q_qt = 2 * n_qt - 1 - d_qt
        th_qt = [mp.iv.pi * j_i / (n_qt + 1) for j_i in range(1, n_qt + 1)]
        t_qt = [mp.iv.cos(z_i) for z_i in th_qt]
        w_qt = []
        hil_qt = []
        for z_i in th_qt:
            w_qt.append(2 * mp.iv.sin(z_i) * sum(y_c * mp.iv.sin((2 * j_i + 1) * z_i) for j_i, y_c in enumerate(c_qt)) / (n_qt + 1))
            hil_qt.append(2 * sum(y_c * mp.iv.cos((2 * j_i + 1) * z_i) for j_i, y_c in enumerate(c_qt)) / r_qt)
        cp_qt = c_qt + [num_qt(0)]
        ec_qt = mp.iv.ln(2 / r_qt) + sum(((cp_qt[j_i] - cp_qt[j_i - 1]) ** 2) / (4 * j_i) for j_i in range(1, len(cp_qt)))
        j_qt = (r_qt ** 2) * (1 + c_qt[1]) / 8 + ec_qt - num_qt(3) / 4
        norm2_qt = num_qt(0)
        for ii in range(n_qt // 2):
            d_res = r_qt * t_qt[ii] - 2 * hil_qt[ii]
            for y_nd, w_nd in zip(t_qt, w_qt):
                z_d = r_qt * (t_qt[ii] - y_nd)
                a_f = 1 + a_qt * z_d * z_d
                b_f = 1 + b_qt * z_d * z_d
                d_res += w_nd * 2 * z_d * (a_qt / a_f + b_qt / b_f)
                j_qt += w_qt[ii] * w_nd * mp.iv.ln(a_f * b_f)
            norm2_qt += 2 * w_qt[ii] * (d_res ** 2)

        rho_qt = num_qt(4) / 3
        bern_c_bound = sum(abs(y_c) * (rho_qt ** (2 * j_i + 1)) for j_i, y_c in enumerate(c_qt))
        eps_qt = 4 * (rho_qt ** (-q_qt)) / (rho_qt - 1)
        j_err_qt = 12 * eps_qt
        v_in_err_qt = 96 * eps_qt
        norm_err_qt = (110 ** 2) * eps_qt + v_in_err_qt * (220 + v_in_err_qt)
        kap_qt = 1 - b_qt / 4
        lo_qt = j_qt - j_err_qt - (norm2_qt + norm_err_qt) / (2 * kap_qt)
        hi_qt = j_qt + j_err_qt

        # Independent fast 55-digit non-iv mpmath.mp cross-check
        mp.mp.dps = 55
        a_mp = mp.mpf(5) + mp.mpf(10) / (mp.exp(1) + mp.exp(-1))
        b_mp = mp.mpf(10) - a_mp
        r_mp = mp.mpf(r_qt_str)
        c_mp = [mp.mpf(xs) for xs in c_qt_strs]
        th_mp = [mp.pi * j_i / (n_qt + 1) for j_i in range(1, n_qt + 1)]
        t_mp = [mp.cos(z_i) for z_i in th_mp]
        w_mp = [
            2 * mp.sin(z_i) * sum(y_c * mp.sin((2 * j_i + 1) * z_i) for j_i, y_c in enumerate(c_mp)) / (n_qt + 1)
            for z_i in th_mp
        ]
        hil_mp = [
            2 * sum(y_c * mp.cos((2 * j_i + 1) * z_i) for j_i, y_c in enumerate(c_mp)) / r_mp
            for z_i in th_mp
        ]
        cp_mp = c_mp + [mp.mpf(0)]
        ec_mp = mp.log(2 / r_mp) + sum(((cp_mp[j_i] - cp_mp[j_i - 1]) ** 2) / (4 * j_i) for j_i in range(1, len(cp_mp)))
        j_mp = (r_mp ** 2) * (1 + c_mp[1]) / 8 + ec_mp - mp.mpf(3) / 4
        norm2_mp = mp.mpf(0)
        for ii in range(n_qt // 2):
            d_res_m = r_mp * t_mp[ii] - 2 * hil_mp[ii]
            for y_nd, w_nd in zip(t_mp, w_mp):
                z_d = r_mp * (t_mp[ii] - y_nd)
                a_f = 1 + a_mp * z_d * z_d
                b_f = 1 + b_mp * z_d * z_d
                d_res_m += w_nd * 2 * z_d * (a_mp / a_f + b_mp / b_f)
                j_mp += w_mp[ii] * w_nd * mp.log(a_f * b_f)
            norm2_mp += 2 * w_mp[ii] * (d_res_m ** 2)
        kap_mp = 1 - b_mp / 4
        rho_mp = mp.mpf(4) / 3
        eps_mp = 4 * (rho_mp ** (-q_qt)) / (rho_mp - 1)
        j_err_mp = 12 * eps_mp
        v_in_err_mp = 96 * eps_mp
        norm_err_mp = (110 ** 2) * eps_mp + v_in_err_mp * (220 + v_in_err_mp)
        lo_mp = j_mp - j_err_mp - (norm2_mp + norm_err_mp) / (2 * kap_mp)
        hi_mp = j_mp + j_err_mp
        mp_lo_diff = abs(lo_mp - lo_qt.a)
        mp_hi_diff = abs(hi_mp - hi_qt.b)
        mp_mid_diff = abs(mp.mpf("0.5") * (lo_mp + hi_mp) - mp.mpf("0.5") * (lo_qt.a + hi_qt.b))

        qt_width_flt = _ceil_iv_flt(hi_qt - lo_qt, 4)
        qt_j_err_flt = _ceil_iv_flt(j_err_qt, 4)
        qt_norm_err_flt = _ceil_iv_flt(norm_err_qt, 4)
        qt_norm2_flt = _ceil_iv_flt(norm2_qt, 5)
        qt_cert_ok = int(
            mp.mpf("0.9") < r_qt.a
            and r_qt.b < mp.mpf("1.0")
            and cmin_qt.a > mp.mpf("0.673572")
            and (1 in sum(w_qt))
            and min(xw.a for xw in w_qt) > 0
            and bern_c_bound.b < 2
            and j_err_qt.b < mp.mpf("1e-30")
            and v_in_err_qt.b < mp.mpf("1e-30")
            and norm_err_qt.b < mp.mpf("1e-30")
            and abs(float(kap_qt.a) - 0.56006784208) < 1e-10
            and mp.mpf("1.165443978465950734009") < lo_qt.a
            and hi_qt.b < mp.mpf("1.165443978465950734011")
            and (hi_qt.b - lo_qt.a) < mp.mpf("1e-19")
            and mp_lo_diff < mp.mpf("1e-22")
            and mp_hi_diff < mp.mpf("1e-22")
            and mp_mid_diff < mp.mpf("1e-22")
            and mp.iv.mpf(qt_width_flt).a >= (hi_qt - lo_qt).b and mp.iv.mpf(qt_j_err_flt).a >= j_err_qt.b
            and mp.iv.mpf(qt_norm_err_flt).a >= norm_err_qt.b and mp.iv.mpf(qt_norm2_flt).a >= norm2_qt.b
        )
        cmin_qt_str, kap_qt_str = mp.nstr(cmin_qt.a, 16), mp.nstr(kap_qt.a, 18)
        qt_lo_str = mp.nstr(lo_qt.a, 28)
        qt_hi_str = mp.nstr(hi_qt.b, 28)
        mp_lo_str, mp_hi_str = mp.nstr(lo_mp, 28), mp.nstr(hi_mp, 28)
        mp_mid_diff_flt = float(f"{float(mp_mid_diff):.3e}")
    finally:
        mp.iv.dps = old_iv_dps_3d
        mp.mp.dps = old_mp_dps_3d

    checks["mehler_81cell_nonconvexity_and_schur_global_minimum_cert"] = int(nc_81_ok == 1 and schur_cert_ok == 1)
    checks["mehler_continuum_quantile_transport_enclosure"] = qt_cert_ok

    # 3f. Independent mpmath-free pure-integer (scale 10^320) interval certification of Obs. 2:
    #     all 6 crossings (T = 0.70, 0.80; e = 0, e > 0 CS, e > 0 virial with e(T) = 9 T s_IMSY(T)/14),
    #     centered-basis (e_i - e_40) 81-cell Schur elimination, exact kappa, and Chebyshev-T_{2k}
    #     continuum enclosures for both 2-factor (L = 138) and 1-factor (L = 190, kappa = 1).
    scale_pi = 10 ** 320

    def _fmt_int_dec(n_val: int, digits: int) -> str:
        sgn_s = "-" if n_val < 0 else ""
        z_s = str(abs(n_val)).zfill(digits + 1)
        return sgn_s + z_s[:-digits] + "." + z_s[-digits:]

    def _fmt_int_sci_lo(n_val: int, sig: int = 7) -> str:
        if n_val <= 0:
            return "0.000000e+00"
        s_raw = str(n_val)
        exp_val = len(s_raw) - 1 - 320
        mant_s = s_raw[:sig].ljust(sig, "0")
        return f"{mant_s[0]}.{mant_s[1:]}e{exp_val:+03d}"

    class _IntIv:
        __slots__ = ("l", "h")

        def __init__(self, lo_v: int, hi_v: int) -> None:
            if type(lo_v) is not int or type(hi_v) is not int or lo_v > hi_v:
                raise ValueError("Invalid pure-integer interval bounds")
            self.l = lo_v
            self.h = hi_v

        def __add__(self, other: object) -> "_IntIv":
            ob = _iv(other)
            return _IntIv(self.l + ob.l, self.h + ob.h)

        __radd__ = __add__

        def __neg__(self) -> "_IntIv":
            return _IntIv(-self.h, -self.l)

        def __sub__(self, other: object) -> "_IntIv":
            return self + (-_iv(other))

        def __rsub__(self, other: object) -> "_IntIv":
            return (-self) + _iv(other)

        def __mul__(self, other: object) -> "_IntIv":
            if type(other) is int:
                return _IntIv(self.l * other, self.h * other) if other >= 0 else _IntIv(self.h * other, self.l * other)
            ob = _iv(other)
            ps = (self.l * ob.l, self.l * ob.h, self.h * ob.l, self.h * ob.h)
            return _IntIv(min(ps) // scale_pi, -((-max(ps)) // scale_pi))

        __rmul__ = __mul__

        def __truediv__(self, other: object) -> "_IntIv":
            if type(other) is int:
                if other <= 0:
                    raise ValueError("Non-positive integer divisor")
                return _IntIv(self.l // other, -((-self.h) // other))
            ob = _iv(other)
            if ob.l <= 0:
                raise ValueError("Non-positive interval divisor")
            return self * _IntIv((scale_pi * scale_pi) // ob.h, -((-(scale_pi * scale_pi)) // ob.l))

        def __rtruediv__(self, other: object) -> "_IntIv":
            return _iv(other) / self

        def __pow__(self, k_exp: int) -> "_IntIv":
            if type(k_exp) is not int or k_exp < 0:
                raise ValueError("Invalid integer exponent")
            acc_v = _iv(1)
            base_v = self
            rem_k = k_exp
            while rem_k:
                if rem_k % 2:
                    acc_v = acc_v * base_v
                rem_k //= 2
                if rem_k:
                    base_v = base_v * base_v
            return acc_v

        def __abs__(self) -> "_IntIv":
            if self.l >= 0:
                return self
            if self.h <= 0:
                return -self
            return _IntIv(0, max(-self.l, self.h))

        def __lt__(self, other: object) -> bool:
            return self.h < _iv(other).l

        def fmt_bounds(self, digits: int = 32) -> tuple[str, str]:
            div_d = scale_pi // (10 ** digits)
            return _fmt_int_dec(self.l // div_d, digits), _fmt_int_dec(-((-self.h) // div_d), digits)

    def _iv(val: object) -> _IntIv:
        if type(val) is _IntIv:
            return val
        if type(val) is int:
            return _IntIv(val * scale_pi, val * scale_pi)
        fr = Fraction(val) * scale_pi
        return _IntIv(fr // 1, -((-fr) // 1))

    def _iv_sqrt(x_i: object) -> _IntIv:
        xi = _iv(x_i)
        return _IntIv(math.isqrt(xi.l * scale_pi), math.isqrt(xi.h * scale_pi) + 1)

    int_iv_guard_ok = int(
        4 * (2 ** 1861) * scale_pi < (3 ** 1861)
        and 2 * scale_pi < math.factorial(212)
        and (4 ** 561) > scale_pi
    )

    def _iv_natural_log(x_i: _IntIv) -> _IntIv:
        nonlocal int_iv_guard_ok
        t_i = (x_i - 1) / (x_i + 1)
        if not (abs(t_i) * 3 < 2):
            int_iv_guard_ok = 0
        z_i = t_i * t_i
        s_i = _iv(0)
        for k_l in reversed(range(930)):
            s_i = s_i * z_i + _iv(2) / (2 * k_l + 1)
        return s_i * t_i + _IntIv(-1, 1)

    def _iv_positive_log(x_i: _IntIv) -> _IntIv:
        f_sc = 1
        cur_x = x_i
        while not (cur_x < 4):
            cur_x = _iv_sqrt(cur_x)
            f_sc *= 2
        return f_sc * _iv_natural_log(cur_x)

    def _iv_signed_log(x_i: _IntIv) -> _IntIv:
        return -_iv_positive_log(1 / x_i) if (x_i < 1) else _iv_positive_log(x_i)

    def _iv_euler() -> _IntIv:
        y_e = _iv(1)
        for j_e in reversed(range(1, 212)):
            y_e = 1 + y_e / j_e
        return y_e + _IntIv(0, 1)

    def _iv_arctan(x_i: _IntIv) -> _IntIv:
        nonlocal int_iv_guard_ok
        cur_x = x_i
        for _ in range(3):
            cur_x = cur_x / (1 + _iv_sqrt(1 + cur_x * cur_x))
        if not (abs(cur_x) * 4 < 1):
            int_iv_guard_ok = 0
        y_a = _iv(0)
        z_a = -cur_x * cur_x
        for j_a in reversed(range(280)):
            y_a = _iv(1) / (2 * j_a + 1) + z_a * y_a
        return 8 * (cur_x * y_a + _IntIv(-1, 1))

    def _iv_root5(x_i: _IntIv) -> _IntIv:
        nonlocal int_iv_guard_ok

        def _bis5(n_int: int) -> int:
            nonlocal int_iv_guard_ok
            lo_b = 0
            hi_b = 10 * scale_pi
            tgt_a = n_int * (scale_pi ** 4)
            if not ((lo_b ** 5) < tgt_a < (hi_b ** 5)):
                int_iv_guard_ok = 0
            while hi_b - lo_b > 1:
                mid_b = (lo_b + hi_b) // 2
                if (mid_b ** 5) <= tgt_a:
                    lo_b = mid_b
                else:
                    hi_b = mid_b
            return lo_b

        return _IntIv(_bis5(x_i.l), _bis5(x_i.h) + 1)

    def _iv_cheb(n_ch: int, scale_ch: int):
        p_ch = [2]
        q_ch = [0, scale_ch]
        for _ in range(n_ch):
            yield p_ch
            p_ch, q_ch = q_ch, [scale_ch * xv - yv for xv, yv in zip([0] + q_ch, p_ch + [0, 0])]

    def _iv_moments(c_list: list[_IntIv], lmax: int) -> list[_IntIv]:
        m_out: list[_IntIv] = []
        for i_m in range(lmax + 1):
            if i_m % 2:
                m_out.append(_iv(0))
                continue
            val_m = _iv(0)
            for j_m in range(min(len(c_list), i_m // 2 + 1)):
                k_m = i_m // 2 - j_m
                val_m = val_m + c_list[j_m] * (math.comb(i_m, k_m) - (math.comb(i_m, k_m - 1) if k_m > 0 else 0))
            m_out.append(val_m / (1 << i_m))
        return m_out

    def _iv_cheb_enclosure(
        a_p: _IntIv, b_p: _IntIv, r_str: str, coef_strs: list[str], steps_l: int
    ) -> tuple[_IntIv, _IntIv, _IntIv, int]:
        c_iv = [_iv(xs) for xs in coef_strs]
        r_iv = _iv(r_str)
        cmin_iv = 1 - sum(abs(c_iv[j_i]) * (2 * j_i + 1) for j_i in range(1, len(c_iv)))
        kap_iv = 1 - b_p / 4
        n_deg = 2 * steps_l
        enc_ok = int(
            r_iv.l > 0
            and c_iv[0].l == scale_pi
            and c_iv[0].h == scale_pi
            and cmin_iv.l > 0
            and kap_iv.l > 0
            and len(c_iv) * 2 < n_deg
        )
        m_iv = _iv_moments(c_iv, 2 * n_deg)
        j_iv = r_iv * r_iv * m_iv[2] / 2 + _iv_natural_log(2 / r_iv) - _iv(3) / 4
        for j_i in range(1, len(c_iv) + 1):
            h_i = c_iv[j_i] if j_i < len(c_iv) else _iv(0)
            j_iv = j_iv + ((h_i - c_iv[j_i - 1]) ** 2) / (4 * j_i)
        l_pol = [_iv(0)] * (n_deg + 1)
        en_err = _iv(0)
        fo_err = _iv(0)
        for aa_p in (a_p, b_p):
            if aa_p.h == 0:
                continue
            w_p = _iv_sqrt(1 + 4 * aa_p * r_iv * r_iv)
            q_p = (w_p - 1) / (w_p + 1)
            if not (q_p.l > 0 and q_p < 1):
                enc_ok = 0
            l_pol[0] = l_pol[0] - 2 * _iv_natural_log(1 - q_p)
            for i_c, p_poly in enumerate(_iv_cheb(n_deg + 1, 1)):
                if i_c == 0 or (i_c % 2) == 1:
                    continue
                k_c = i_c // 2
                fac_c = -((-q_p) ** k_c) / k_c
                for j_c in range(0, i_c + 1, 2):
                    l_pol[j_c] = l_pol[j_c] + fac_c * p_poly[j_c]
            en_err = en_err + (q_p ** (steps_l + 1)) / ((steps_l + 1) * (1 - q_p))
            fo_err = fo_err + 4 * (q_p ** (steps_l + 1)) * (1 + steps_l * (1 - q_p)) / (r_iv * ((1 - q_p) ** 2))
        u_pol = [_iv(0)] * (n_deg + 1)
        for i_c in range(0, n_deg + 1, 2):
            for j_c in range(0, i_c + 1, 2):
                u_pol[j_c] = u_pol[j_c] + l_pol[i_c] * m_iv[i_c - j_c] * math.comb(i_c, j_c)
        j_iv = j_iv + sum(u_pol[j_c] * m_iv[j_c] for j_c in range(0, n_deg + 1, 2)) / 2
        v_pol = [_iv(0)] * n_deg
        v_pol[1] = r_iv
        for j_c in range(1, n_deg, 2):
            v_pol[j_c] = v_pol[j_c] + (j_c + 1) * u_pol[j_c + 1] / r_iv
        for i_c, p_poly in enumerate(_iv_cheb(2 * len(c_iv), 2)):
            if (i_c % 2) == 1:
                for j_c in range(1, i_c + 1, 2):
                    v_pol[j_c] = v_pol[j_c] - 2 * c_iv[i_c // 2] * p_poly[j_c] / r_iv
        norm2_iv = sum(v_pol[i_c] * v_pol[j_c] * m_iv[i_c + j_c] for i_c in range(1, n_deg, 2) for j_c in range(1, n_deg, 2))
        if norm2_iv.l <= 0:
            enc_ok = 0
        up_iv = j_iv + en_err
        lo_iv = j_iv - en_err - ((_iv_sqrt(norm2_iv) + fo_err) ** 2) / (2 * kap_iv)
        return _IntIv(lo_iv.l, up_iv.h), cmin_iv, kap_iv, enc_ok

    # (i) Pure-integer certification of all 6 Obs. 2 crossings (T = 0.70, 0.80; e = 0, e > 0 CS, e > 0 virial)
    pi_iv = 16 * _iv_arctan(_iv(1) / 5) - 4 * _iv_arctan(_iv(1) / 239)
    crossing_specs_pi = (
        (7, 0, "e0_free_heisenberg", ".402654512268", ".9243500799281202"),
        (7, 1, "cs_e_pos_free_heisenberg", ".213235866905", "1.5074290999469444"),
        (7, 2, "virial_e_pos_free_heisenberg", ".302300089654", "1.0983935112241578"),
        (8, 0, "e0_free_heisenberg", ".483552763276", ".9757745640411185"),
        (8, 1, "cs_e_pos_free_heisenberg", ".223637788972", "1.7276207899075782"),
        (8, 2, "virial_e_pos_free_heisenberg", ".325854357119", "1.220682625418479"),
    )
    pi_crossing_rows: list[dict] = []
    pi_crossings_ok = 1
    min_cross_margin_l = 10 ** 400
    for temp_n, mode_n, mode_lbl, x0_s, p0_s in crossing_specs_pi:
        t_iv = _iv(temp_n) / 10
        s_iv = _iv_root5((4 ** 13) * (15 ** 2) * ((pi_iv / 7) ** 14) * (t_iv ** 9))
        e_om_iv = 9 * t_iv * s_iv / 14

        def _f_cross_iv(x_arg: _IntIv, p_arg: _IntIv, deriv_flag: int = 0) -> _IntIv:
            nonlocal pi_crossings_ok
            cap_iv = 4 * _iv_sqrt(2 * x_arg) / 3
            if mode_n == 0:
                h_iv_c, dh_iv_c = p_arg, _iv(1)
            elif mode_n == 1:
                s_c = _iv_sqrt(2 * e_om_iv * p_arg) / 3
                h_iv_c, dh_iv_c = p_arg - s_c, 1 - s_c / (2 * p_arg)
            else:
                h_iv_c, dh_iv_c = p_arg - 4 * e_om_iv / 27, _iv(1)
            v_iv_c = _iv_sqrt(x_arg * p_arg)
            r_iv_c = h_iv_c / cap_iv
            if not (_iv("0.5") < v_iv_c and _iv(0) < r_iv_c and r_iv_c < 1):
                pi_crossings_ok = 0
            vp_c, vm_c = v_iv_c + _iv(".5"), v_iv_c - _iv(".5")
            rp_c, rm_c = (1 + r_iv_c) / 2, (1 - r_iv_c) / 2
            if deriv_flag == 1:
                return 9 * v_iv_c / (2 * p_arg) * _iv_signed_log(vp_c / vm_c) - 4 * dh_iv_c / cap_iv * _iv_signed_log(rp_c / rm_c)
            return 9 * (vp_c * _iv_signed_log(vp_c) - vm_c * _iv_signed_log(vm_c)) - 8 * (
                rp_c * _iv_signed_log(rp_c) + rm_c * _iv_signed_log(rm_c)
            )

        x_iv_c = _iv(x0_s)
        p_iv_c = _iv(p0_s)
        xl_iv = x_iv_c - _iv("5e-13")
        xh_iv = x_iv_c + _iv("5e-13")
        gap_iv = _iv("1e-7")
        d_left_c = _f_cross_iv(xl_iv, p_iv_c - gap_iv, 1)
        d_right_c = _f_cross_iv(xl_iv, p_iv_c + gap_iv, 1)
        low_m_iv = s_iv - (_f_cross_iv(xl_iv, p_iv_c, 0) + abs(_f_cross_iv(xl_iv, p_iv_c, 1)) * gap_iv)
        high_m_iv = _f_cross_iv(xh_iv, p_iv_c, 0) - s_iv
        if not (d_left_c.l > 0 and d_right_c.h < 0 and low_m_iv.l > 0 and high_m_iv.l > 0):
            pi_crossings_ok = 0
        min_cross_margin_l = min(min_cross_margin_l, low_m_iv.l, high_m_iv.l)
        low_m_s = _fmt_int_sci_lo(low_m_iv.l, 7)
        high_m_s = _fmt_int_sci_lo(high_m_iv.l, 7)
        if not (
            Fraction(low_m_s) <= Fraction(low_m_iv.l, scale_pi)
            and Fraction(high_m_s) <= Fraction(high_m_iv.l, scale_pi)
        ):
            pi_crossings_ok = 0
        pi_crossing_rows.append({
            "T": _round_clean(float(temp_n) / 10.0, 2),
            "mode": mode_lbl,
            "x_center": x0_s,
            "low_margin_lower_bound": low_m_s,
            "high_margin_lower_bound": high_m_s,
        })
    if not (_IntIv(min_cross_margin_l, min_cross_margin_l).l > _iv("3.52e-13").h):
        pi_crossings_ok = 0

    # (ii) Pure-integer centered-basis (e_i - e_40) 81-cell Schur elimination
    e_pi = _iv_euler()
    a_pi = 5 + 10 / (e_pi + 1 / e_pi)
    b_pi = 10 - a_pi
    h_pi = _iv(7) / 135

    def _h_cell_pi(idx_i: int) -> _IntIv:
        if idx_i == 0:
            return _iv(0)
        z_p = h_pi * abs(idx_i)
        t_p = z_p * z_p
        return (
            (t_p * _iv_positive_log(1 + 1 / (a_pi * t_p)) - _iv_positive_log(1 + a_pi * t_p) / a_pi
             + (t_p - 1 / b_pi) * _iv_positive_log(1 + b_pi * t_p) - 3 * t_p) / 2
            + 2 * z_p * (_iv_arctan(z_p * _iv_sqrt(a_pi)) / _iv_sqrt(a_pi) + _iv_arctan(z_p * _iv_sqrt(b_pi)) / _iv_sqrt(b_pi))
        )

    prim_pi = [_h_cell_pi(ii) for ii in range(-1, 82)]
    q_pi = [(prim_pi[ii + 2] - 2 * prim_pi[ii + 1] + prim_pi[ii]) / (h_pi * h_pi) for ii in range(81)]
    d_nc_pi = [-1] * 40 + [0] + [1] * 40
    curv_pi = sum(q_pi[abs(ii - jj)] * d_nc_pi[ii] * d_nc_pi[jj] for ii in range(81) for jj in range(81))
    active_pi = [ii for ii in range(23, 58) if ii != 40]
    extra_pi = [ii for ii in range(81) if ii < 23 or ii >= 58]
    idx_pi = active_pi + extra_pi
    m_pi = [[q_pi[abs(ii - jj)] - q_pi[abs(ii - 40)] - q_pi[abs(jj - 40)] + q_pi[0] for jj in idx_pi] for ii in idx_pi]
    f_pi = [q_pi[abs(ii - 40)] - q_pi[0] + ((ii - 40) ** 2) * h_pi * h_pi / 2 for ii in idx_pi]
    e_min_pi = q_pi[0] / 2 + h_pi * h_pi / 24 + _iv_positive_log(a_pi) / 2 - _iv(3) / 4
    m_act_n = len(active_pi)
    cells_piv_ok = int(m_act_n == 34 and curv_pi < -2037 and _iv(-2038) < curv_pi)
    for k_p in range(m_act_n):
        if m_pi[k_p][k_p].l <= 0:
            cells_piv_ok = 0
            break
        e_min_pi = e_min_pi - f_pi[k_p] * f_pi[k_p] / (2 * m_pi[k_p][k_p])
        for i_p in range(k_p + 1, 80):
            y_p = m_pi[k_p][i_p] / m_pi[k_p][k_p]
            f_pi[i_p] = f_pi[i_p] - y_p * f_pi[k_p]
            for j_p in range(i_p, 80):
                m_pi[i_p][j_p] = m_pi[i_p][j_p] - y_p * m_pi[k_p][j_p]
    p_sol_pi = [_iv(0)] * m_act_n
    for k_p in reversed(range(m_act_n)):
        p_sol_pi[k_p] = -(f_pi[k_p] + sum(m_pi[k_p][j_p] * p_sol_pi[j_p] for j_p in range(k_p + 1, m_act_n))) / m_pi[k_p][k_p]
    p_sol_pi.append(1 - sum(p_sol_pi))
    piv_min_l = min(m_pi[k_p][k_p].l for k_p in range(m_act_n))
    mass_min_l = min(x_v.l for x_v in p_sol_pi)
    grad_min_l = min(x_v.l for x_v in f_pi[m_act_n:])
    shift_min_l = min((m_pi[i_p][j_p] + f_pi[i_p] + f_pi[j_p]).l for i_p in range(m_act_n, 80) for j_p in range(i_p, 80))
    cells_pi_ok = int(
        cells_piv_ok == 1
        and _iv("3.2955") < _IntIv(piv_min_l, piv_min_l)
        and _iv("0.0045") < _IntIv(mass_min_l, mass_min_l)
        and _iv("0.021") < _IntIv(grad_min_l, grad_min_l)
        and _iv("0.062") < _IntIv(shift_min_l, shift_min_l)
        and _iv("1.16545795745365556636559200754632") < e_min_pi
        and e_min_pi < _iv("1.16545795745365556636559200754633")
    )

    # (iii) Pure-integer Chebyshev-T_{2k} continuum enclosures: 2-factor (L = 138) & 1-factor (L = 190, kappa = 1)
    f_two_pi, cmin_two_pi, kap_two_pi, enc_two_ok = _iv_cheb_enclosure(a_pi, b_pi, r_qt_str, list(c_qt_strs), 138)
    c_one_strs = [
        "1", "-0.09074333627234255", "-0.003839555085621127", "0.0003727666753904563",
        "0.00028885151098491146", "7.507163986471297e-05", "4.159324269566888e-06",
        "-4.8196144676774905e-06", "-2.0279656698344517e-06", "-2.5333003146627905e-07",
        "1.0501956618588154e-07", "6.08914760167674e-08", "1.0818472991581096e-08",
        "-2.3237388543241587e-09", "-1.9228955599136214e-09", "-4.429505090919299e-10",
        "4.296505762498128e-11", "6.236126828488056e-11", "1.7932727051446282e-11",
        "-2.292011985111284e-13", "-2.0359712805992754e-12",
        "-7.173700117505495e-13", "-4.179860145745343e-14", "3.722568012114794e-14",
    ]
    f_one_pi, cmin_one_pi, kap_one_pi, enc_one_ok = _iv_cheb_enclosure(_iv(10), _iv(0), "1.2363235515920783", c_one_strs, 190)

    kap_two_ok = int(
        _iv("0.56006784207985674946") < kap_two_pi
        and kap_two_pi < _iv("0.56006784207985674947")
        and _iv("0.5600678") < kap_two_pi
        and kap_two_pi < _iv("0.560068")
    )
    f_two_ok = int(
        enc_two_ok == 1
        and _iv("1.16544397846595073400919649") < f_two_pi
        and f_two_pi < _iv("1.16544397846595073401017467")
    )
    f_one_ok = int(
        enc_one_ok == 1
        and kap_one_pi.l == scale_pi
        and kap_one_pi.h == scale_pi
        and _iv("0.9711262373964504869490642") < f_one_pi
        and f_one_pi < _iv("0.9711262373964504869490965")
    )
    checks["obs2_mpmath_free_pure_integer_interval_certification"] = int(
        int_iv_guard_ok == 1
        and pi_crossings_ok == 1
        and cells_pi_ok == 1
        and kap_two_ok == 1
        and f_two_ok == 1
        and f_one_ok == 1
    )
    j0_pi_lo_s, j0_pi_hi_s = e_min_pi.fmt_bounds(32)
    kap_pi_lo_s, kap_pi_hi_s = kap_two_pi.fmt_bounds(24)
    ftwo_pi_lo_s, ftwo_pi_hi_s = f_two_pi.fmt_bounds(28)
    fone_pi_lo_s, fone_pi_hi_s = f_one_pi.fmt_bounds(27)
    curv_pi_lo_s, curv_pi_hi_s = curv_pi.fmt_bounds(16)

    obs2_method_classified_rows = [
        {"name": "free_heisenberg_gamma0", "T": 0.8, "x_crit": _round_clean(xc_free_08, 6), "method_class": "analytic_upper_bound_E0_constraint", "rigorous_status": "analytic_upper_bound_under_E0_constraint_exceeded_before_0p65"},
        {"name": "free_heisenberg_gamma0_T07", "T": 0.7, "x_crit": _round_clean(xc_free_07, 6), "method_class": "analytic_upper_bound_E0_constraint", "rigorous_status": "analytic_upper_bound_under_E0_constraint_active_branch_at_T07"},
        {"name": "four_matching_1factor_bochner", "T": 0.8, "x_crit": _round_clean(xc_4m_1f, 6), "method_class": "dual_formula_numerical_estimate", "rigorous_status": "dual_formula_numerical_estimate_NOT_certified_upper_bound"},
        {"name": "four_matching_both_factors_rescaled_wigner", "T": 0.8, "x_crit": _round_clean(xc_4m_2f, 6), "method_class": "dual_formula_numerical_estimate", "rigorous_status": "dual_formula_numerical_estimate_NOT_certified_upper_bound"},
        {"name": "four_matching_8mat_M2_GB_surrogate", "T": 0.8, "x_crit": _round_clean(xc_4m_m2_gb, 6), "method_class": "variational_gb_surrogate", "rigorous_status": "gb_surrogate_below_0p65_not_rigorous_upper_bound"},
        {"name": "four_matching_8mat_Minf_GB_surrogate", "T": 0.8, "x_crit": _round_clean(xc_4m_minf_gb, 6), "method_class": "variational_gb_surrogate", "rigorous_status": "gb_surrogate_below_0p65_not_rigorous_upper_bound"},
        {"name": "separated_GT_crossing", "T": 0.8, "x_crit": xc_gt_08, "method_class": "separated_gaussian_formula_crossing", "rigorous_status": "separated_gaussian_formula_crossing_not_rigorous_upper_bound"},
        {"name": "three_K3_1slice_kms_cs_collapse", "T": 0.8, "x_crit": _round_clean(xc_3k3_1s_08, 6), "method_class": "variational_gb_surrogate", "rigorous_status": "gb_surrogate_collapses_to_GT"},
        {"name": "three_K3_M2_decoupled_modes", "T": 0.8, "x_crit": _round_clean(xc_3k3_m2_dec, 6), "method_class": "variational_gb_surrogate", "rigorous_status": "gb_surrogate_below_0p65_not_rigorous_upper_bound"},
        {"name": "K9_M2_exact_GB_surrogate", "T": 0.8, "x_crit": _round_clean(xc_k9_m2_gb, 6), "method_class": "variational_gb_surrogate", "optimizer": "local_nelder_mead", "rigorous_status": "gb_surrogate_above_0p65_not_rigorous_necessary_condition"},
        {"name": "K9_M4_exact_GB_surrogate", "T": 0.8, "x_crit": _round_clean(xc_k9_m4_gb, 6), "method_class": "variational_gb_surrogate", "optimizer": "local_nelder_mead", "rigorous_status": "gb_surrogate_above_0p65_not_rigorous_necessary_condition"},
        {"name": "K9_Minf_continuous_GB_surrogate", "T": 0.8, "x_crit": _round_clean(xc_k9_minf_gb, 6), "method_class": "variational_gb_surrogate", "optimizer": "local_nelder_mead", "rigorous_status": "gb_surrogate_above_0p65_not_rigorous_necessary_condition"},
        {"name": "separated_Quantum_Gibbs_surrogate", "T": 0.8, "x_crit": _round_clean(xc_qg_08, 6), "method_class": "variational_gaussian_surrogate", "rigorous_status": "gaussian_surrogate_above_0p65_not_rigorous_necessary_condition"},
        {"name": "T07_separated_gaussian_branch2_inactive", "T": 0.7, "x_crit": _round_clean(xc_sep_b2_07, 6), "is_active_branch": int(b07_2["is_active_branch"]), "method_class": "separated_gaussian_formula_crossing", "rigorous_status": "separated_gaussian_branch2_only_inactive_at_T07_active_crossing_0p402655_is_class_i_free_heisenberg_E0_UB"},
        {"name": "T07_3K3_1slice_GB_surrogate", "T": 0.7, "x_crit": _round_clean(xc_3k3_1s_07, 6), "method_class": "variational_gb_surrogate", "optimizer": "local_nelder_mead", "rigorous_status": "gb_surrogate_not_rigorous_necessary_condition"},
        {"name": "parallelogram_holder_9_4_ln2_drop", "T": 0.8, "x_crit": _round_clean(xc_k9_m2_holder, 6), "method_class": "variational_gb_formula_test", "rigorous_status": "gb_formula_penalty_test_not_certified_upper_bound"},
    ]

    return checks, {
        "s_IMSY_T08": _round_clean(s_tgt_08, 8),
        "gt_k9_xcrit_table": gt_table,
        "two_temperature_active_branch_separation": two_temp_branches,
        "obs2_ceiling_exceeded_witness_T08_x2_0p65_p2_1p15": {
            "T": 0.8,
            "x2": x2_wit,
            "p2": p2_wit,
            "s_ferm": _round_clean(s_ferm_wit, 8),
            "s_free": _round_clean(s_free_wit, 8),
            "s_sep_gt": _round_clean(s_sep_gt_wit, 8),
            "s_IMSY_T08": _round_clean(s_tgt_08, 8),
            "free_ub_exceeds_s_IMSY": int(s_free_wit > s_tgt_08),
            "sep_gt_exceeds_s_IMSY": int(s_sep_gt_wit > s_tgt_08),
            "bound_classification": "s_free is an analytic upper bound under the E=0 constraint (already exceeding s_IMSY at x_2 = 0.65); s_sep_gt is the separated Gaussian-formula value (NOT a rigorous upper bound due to the Eq. (40) [eq:sep-gauss-dual-gap] dual-sign gap 9 d alpha x + gamma d v + ln Z = h_diff(G_u) + 9 d alpha (x - u) + D_KL(G_u || mu)).",
            "meaning": "x_crit_lt_0p65_on_increasing_upper_bound_branch_means_ceiling_already_exceeds_target_before_0p65_and_does_not_exclude_x2_0p65",
        },
        "obs2_method_classified_rows": obs2_method_classified_rows,
        "analytic_upper_bound_E0_constraint": {
            "E0_constraint_note": "Exact analytic free-Heisenberg (gamma = 0) upper bound valid under the E = 0 constraint; at T = 0.80 its crossing 0.483553 already exceeds s_IMSY(0.80) before x_2 = 0.65 (at T = 0.70 its crossing is 0.402655, which is the active branch).",
            "inequality_direction_note": "For an increasing entropy upper bound S_UB >= S_exact, x_crit^UB < 0.65 means S_UB(0.65) > s_IMSY(0.8) so the relaxation ceiling already exceeds the target before 0.65 and does NOT exclude x_2 = 0.65.",
            "free_heisenberg_gamma0": _round_clean(xc_free_08, 6),
            "free_heisenberg_gamma0_T07": _round_clean(xc_free_07, 6),
        },
        "dual_formula_numerical_estimates_NOT_certified_upper_bounds": {
            "non_certification_reasons": "NOT certified upper bounds on S_max for three distinct reasons: (1) -4*F trial-restriction sign reversal (any trial upper bound F_trial >= F_exact gives -4*F_trial <= -4*F_exact, lowering the dual ceiling and raising x_crit), (2) rescaled-Wigner analytic non-optimality (strictly beaten by 45-digit interval rational witness 1.16545795745 < 1.16635459115 and 648-cell QP 1.16544400228), and (3) uncertified log-grid interpolation and local Nelder-Mead / scalar outer-maximization tolerances.",
            "four_matching_1factor_bochner": _round_clean(xc_4m_1f, 6),
            "four_matching_both_factors_rescaled_wigner": _round_clean(xc_4m_2f, 6),
            "direct_coupled_saddle_wigner_40pt": saddle_root_rows[0]["x_crit"],
            "direct_coupled_saddle_exact_qp_324cell": saddle_root_rows[-1]["x_crit"],
        },
        "separated_gaussian_formula_crossings_NOT_rigorous_upper_bounds": {
            "dual_sign_gap_note": "Matching Eq. (40) (eq:sep-gauss-dual-gap), 9 d alpha x + gamma d v + ln Z_{alpha,gamma} = h_diff(G_u) + 9 d alpha (x - u) + D_KL(G_u || mu_{alpha,gamma}) with v = (1/d) E_{G_u}[V_YM] and alpha >= 0 places h_diff(G_u) on the lower side of the Legendre dual whenever x >= u; hence the separated GT Gaussian-formula crossings are NOT rigorous upper bounds on S_max.",
            "T07_branch_separation_note": "At T = 0.70, Branch 2 (separated Gaussian formula alone) crosses at 0.340557 and is inactive (is_active_branch = 0); Branch 1 (0.402655) is the active T = 0.70 crossing and belongs exclusively to class (i) analytic_upper_bound_E0_constraint (free_heisenberg_gamma0_T07).",
            "separated_GT_crossing_T08": xc_gt_08,
            "separated_GT_crossing_T08_is_active_branch": int(b08_2["is_active_branch"]),
            "separated_GT_crossing_T07_branch2_inactive": _round_clean(xc_sep_b2_07, 6),
            "separated_GT_crossing_T07_branch2_is_active_branch": int(b07_2["is_active_branch"]),
        },
        "variational_gb_surrogate_thresholds_NOT_rigorous_bounds": {
            "epistemological_warning": "Since F_GB >= F_exact lowers S_dual and raises x_crit^GB >= x_crit^exact, a Gibbs-Bogoliubov/saddle surrogate is NEITHER a rigorous upper bound on S_max NOR an exact necessary condition excluding x_2 = 0.65.",
            "four_matching_8mat_M2_GB_surrogate": _round_clean(xc_4m_m2_gb, 6),
            "four_matching_8mat_Minf_GB_surrogate": _round_clean(xc_4m_minf_gb, 6),
            "three_K3_1slice_kms_cs_collapse": _round_clean(xc_3k3_1s_08, 6),
            "three_K3_M2_decoupled_modes": _round_clean(xc_3k3_m2_dec, 6),
            "K9_M2_exact_GB_surrogate": _round_clean(xc_k9_m2_gb, 6),
            "K9_M4_exact_GB_surrogate": _round_clean(xc_k9_m4_gb, 6),
            "K9_Minf_continuous_GB_surrogate": _round_clean(xc_k9_minf_gb, 6),
            "separated_Quantum_Gibbs_surrogate": _round_clean(xc_qg_08, 6),
            "T07_3K3_1slice_GB_surrogate": _round_clean(xc_3k3_1s_07, 6),
            "T07_3K3_GB_minus_GT_surrogate_delta": _round_clean(xc_3k3_1s_07 - xc_gt_07, 6),
        },
        "parallelogram_holder_9_4_ln2_drop": {
            "classification_note": "GB-formula penalty sensitivity test (NOT a certified upper bound); adding (9/4) ln 2 to the K_9 M=2 GB formula drops its crossing back to the free-Heisenberg value 0.483553.",
            "penalty_9_4_ln2": _round_clean(holder_9_4_ln2, 6),
            "before_holder_K9_M2_GB": _round_clean(xc_k9_m2_gb, 6),
            "after_holder_drop_to_free_heisenberg": _round_clean(xc_k9_m2_holder, 6),
        },
        "xcrit_T07_active_branch1_free_heisenberg": _round_clean(xc_free_07, 6),
        "xcrit_T07_branch2_separated_gaussian_inactive": _round_clean(xc_sep_b2_07, 6),
        "xcrit_T07_3K3_mehler_kms_cs_GB_feasibility": _round_clean(xc_3k3_1s_07, 6),
        "s_max_at_x2_065": {
            "four_matching_both_factors": _round_clean(s_065_4m_2f, 6),
            "three_K3_mehler_kms_cs_GB_surrogate": _round_clean(s_065_3k3_1s, 6),
            "quantum_gibbs": _round_clean(s_065_qg, 6),
            "s_IMSY_T08_target": _round_clean(s_tgt_08, 6),
        },
        "kms_cs_collapse_criterion_two_sided": {
            "T07_below_threshold": {
                "x2_saddle": xc_gt_07,
                "p2_saddle": _round_clean(p2_sad_07, 6),
                "u_pot_saddle": _round_clean(u_pot_sad_07, 6),
                "six_times_x2_minus_u_times_p2": _round_clean(collapse_param_07, 6),
                "GB_feasibility_delta_over_GT": _round_clean(xc_3k3_1s_07 - xc_gt_07, 6),
                "epistemological_scope": "GB_feasibility_threshold_x_crit_GB_ge_x_crit_exact_not_rigorous_nonGaussian_beats_GT",
            },
            "T08_above_threshold": {
                "x2_saddle": xc_gt_08,
                "p2_saddle": _round_clean(p2_sad, 6),
                "u_pot_saddle": _round_clean(u_pot_sad, 6),
                "six_times_x2_minus_u_times_p2": _round_clean(collapse_param, 6),
            },
        },
        "two_slice_mehler_schur_err": float(f"{max_schur_err:.2e}"),
        "two_slice_mehler_diag_err": float(f"{max_diag_err:.2e}"),
        "kms_cs_ratios": kms_cs_ratios,
        "F1_bochner_small_tk_slope": _round_clean(f1_small_slope, 6),
        "F1_bochner_at_tk10": _round_clean(f1_at_10, 6),
        "f_both_81cell_2000iter_trial_at_tk10_w1": _round_clean(f_both_81cell_trial, 8),
        "two_body_mehler_kernel_2d_check_tk10_w1": {
            "F1_bochner_tk10": _round_clean(f1_at_10, 8),
            "f_both_81cell_2000iter_trial": _round_clean(f_both_81cell_trial, 8),
            "F_both_wig_2d_gl60": _round_clean(f_both_wig_10_1, 8),
            "u_opt_wig": _round_clean(u_opt_wig_10_1, 8),
            "disc_qtot_on_wig_n81": _round_clean(val_wig_disc_81, 8),
            "disc_vs_wig_abs_err": float(f"{disc_vs_wig_err:.3e}"),
        },
        "two_body_81cell_45digit_interval_and_direct_saddle_roots": {
            "interval_45dps_rational_35cell_witness": {
                "h_exact": "7/135",
                "sum_weights": int(sum(b_rat35)),
                "n_nonzero_cells": len(b_rat35),
                "J_lower_bound": mp.nstr(j_iv_lo_mp, 24),
                "J_upper_bound": mp.nstr(j_iv_hi_mp, 24),
                "strictly_below_2000iter_trial": int(float(j_iv_hi_mp) < f_both_81cell_trial),
            },
            "exact_active_set_qp_1factor_tk10": qp_1fac_rows,
            "exact_active_set_qp_2factor_tk10_w1": qp_2fac_rows,
            "gauss_chebyshev_wigner_2factor_tk10_w1": chebyu_wig_rows,
            "direct_coupled_saddle_roots_no_interp": saddle_root_rows,
            "direct_saddle_max_residual": float(f"{saddle_max_res:.2e}"),
        },
        "separated_gaussian_closed_form_crossing_T08": {
            "r_star": _round_clean(r_star_sep, 11),
            "C_const": _round_clean(c_star_sep, 11),
            "x_star": _round_clean(x_star_sep, 12),
            "p_star": _round_clean(p_star_sep, 11),
            "u_star": _round_clean(u_star_sep, 11),
            "p_lo_1_over_4x": _round_clean(p_lo_star, 11),
            "p_hi_P_x": _round_clean(p_hi_star, 11),
            "branch1_excess": _round_clean(branch1_excess_sep, 8),
            "closed_form_vs_grid_err": float(f"{sep_cf_vs_grid_err:.3e}"),
        },
        "obs2_positive_energy_free_heisenberg_bounds": {
            "rows": pos_e_rows,
        },
        "mehler_81cell_nonconvexity_and_schur_global_minimum_cert": {
            "nonconvexity_48dps_dQd_lower": dqd_lo_str,
            "nonconvexity_48dps_dQd_upper": dqd_hi_str,
            "nonconvexity_midpoint_mean_gap_lower": gap_nc_lo_str,
            "schur_70dps_min_pivot_lower": min_piv_str,
            "schur_70dps_min_active_mass_lower": min_mass_str,
            "schur_70dps_min_reduced_grad_lower": min_rgrad_str,
            "schur_70dps_min_shifted_B_lower": min_bshift_str,
            "schur_70dps_J0_lower": j0_lo_str,
            "schur_70dps_J0_upper": j0_hi_str,
            "schur_70dps_J0_width": j0_width_flt,
        },
        "mehler_continuum_quantile_transport_enclosure": {
            "iv_dps": 48,
            "mp_crosscheck_dps": 55,
            "N_quad": n_qt,
            "C_min_lower": cmin_qt_str,
            "kappa_lower": kap_qt_str,
            "bernstein_J_error_upper": qt_j_err_flt,
            "bernstein_norm_error_upper": qt_norm_err_flt,
            "squared_residual_upper": qt_norm2_flt,
            "continuum_F_star_lower": qt_lo_str,
            "continuum_F_star_upper": qt_hi_str,
            "enclosure_width": qt_width_flt,
            "mp55_crosscheck_lower": mp_lo_str,
            "mp55_crosscheck_upper": mp_hi_str,
            "mp55_vs_iv48_midpoint_abs_diff": mp_mid_diff_flt,
        },
        "obs2_mpmath_free_pure_integer_interval_certification": {
            "scale_power_of_10": 320,
            "crossings_e_Omega_rows": pi_crossing_rows,
            "min_crossing_margin_lower_bound": _fmt_int_sci_lo(min_cross_margin_l, 7),
            "centered_basis_81cell_schur": {
                "basis": "e_i - e_40",
                "active_pivots_count": m_act_n,
                "curvature_dQd_bounds": [curv_pi_lo_s, curv_pi_hi_s],
                "min_pivot_lower": _IntIv(piv_min_l, piv_min_l).fmt_bounds(16)[0],
                "min_active_mass_lower": _IntIv(mass_min_l, mass_min_l).fmt_bounds(16)[0],
                "min_reduced_grad_lower": _IntIv(grad_min_l, grad_min_l).fmt_bounds(16)[0],
                "min_shifted_schur_lower": _IntIv(shift_min_l, shift_min_l).fmt_bounds(16)[0],
                "J0_global_min_bounds": [j0_pi_lo_s, j0_pi_hi_s],
            },
            "exact_kappa_bounds": [kap_pi_lo_s, kap_pi_hi_s],
            "two_factor_chebyshev_L138": {
                "L_steps": 138,
                "n_coeffs": len(c_qt_strs),
                "cmin_lower": cmin_two_pi.fmt_bounds(16)[0],
                "F_two_star_bounds": [ftwo_pi_lo_s, ftwo_pi_hi_s],
            },
            "one_factor_chebyshev_L190": {
                "L_steps": 190,
                "R": "1.2363235515920783",
                "n_coeffs": len(c_one_strs),
                "kappa_exact": 1,
                "cmin_lower": cmin_one_pi.fmt_bounds(16)[0],
                "F_one_star_bounds": [fone_pi_lo_s, fone_pi_hi_s],
            },
        },
    }


def verify_part_c_casimir_spin_orbit_and_lem3d_limit_order() -> tuple[dict[str, int], dict]:
    """Prop. 3(c) spin-averaged Casimir / 16F spin-orbit ratio 16.0 and Lem. 3(d) limit-order counterexample."""
    checks: dict[str, int] = {}
    gammas = _spin9_gammas()

    lam_s = 1.0
    v_s = 5.775

    sigmas = [
        np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128),
        np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128),
        np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128),
    ]

    matrix_checks: list[dict] = []
    casimir_so_all_ok = 1
    for n_su in (2, 4, 5):
        gens, _ = _su_n_basis_and_f(n_su)
        d_adj = n_su * n_su - 1
        r_sp = (v_s * float(n_su) * float(d_adj) / (12.0 * lam_s)) ** 0.25
        x_mats: list[np.ndarray] = []
        for idx_i in range(3):
            xm = np.zeros((n_su, n_su), dtype=np.complex128)
            xm[:2, :2] = r_sp * sigmas[idx_i]
            x_mats.append(xm)

        v_ym = 0.0
        for ia in range(3):
            for ib in range(ia + 1, 3):
                cm = x_mats[ia] @ x_mats[ib] - x_mats[ib] @ x_mats[ia]
                v_ym += (lam_s / (2.0 * float(n_su))) * float(np.real(np.trace(cm.conj().T @ cm)))
        t2_val = sum(float(np.real(np.trace(xm @ xm))) for xm in x_mats)
        dx2_num = t2_val / (9.0 * float(d_adj))
        dx2_exact = (2.0 * r_sp * r_sp) / (3.0 * float(d_adj))
        if abs(v_ym / float(d_adj) - v_s) >= 1e-12 or abs(dx2_num - dx2_exact) >= 1e-14:
            casimir_so_all_ok = 0

        ad_mats: list[np.ndarray] = []
        for xm in x_mats:
            ad_m = np.zeros((d_adj, d_adj), dtype=np.float64)
            for col_b in range(d_adj):
                cm = xm @ gens[col_b] - gens[col_b] @ xm
                for row_a in range(d_adj):
                    ad_m[row_a, col_b] = float(np.real(-1.0j * np.trace(gens[row_a] @ cm)))
            ad_mats.append(ad_m)

        # Hermitian D_a = ad_{X_a} = i * ad_mats[a] obeying D_a = D_a^dagger = -D_a^T
        d_herm = [1.0j * am for am in ad_mats]
        d_herm_err = max(
            max(
                float(np.linalg.norm(dm - dm.conj().T, ord="fro")),
                float(np.linalg.norm(dm + dm.T, ord="fro")),
            )
            for dm in d_herm
        )

        # Positive Casimir C_+ = (lam / N) sum_a D_a^2 = (lam / N) sum_a ad_a^T ad_a
        cas_op_plus = (lam_s / float(n_su)) * sum(dm @ dm for dm in d_herm)
        cas_op_plus = 0.5 * (cas_op_plus + cas_op_plus.conj().T)
        cas_eigs = np.sort(np.linalg.eigvalsh(cas_op_plus))
        om2_sp = 8.0 * lam_s * (r_sp * r_sp) / float(n_su)
        om2_w = 3.0 * lam_s * (r_sp * r_sp) / float(n_su)
        n_w = 4 * (n_su - 2)
        n_bulk = d_adj - 3 - n_w
        expected_cas = np.array([0.0] * n_bulk + [om2_w] * n_w + [om2_sp] * 3, dtype=np.float64)
        cas_err = float(np.max(np.abs(cas_eigs - expected_cas)))
        tr_d_cas = float(np.sum(cas_eigs))
        sum_rule_rhs = 18.0 * lam_s * float(d_adj) * dx2_exact
        sum_rule_2lam_t2 = 2.0 * lam_s * t2_val

        skew_err = float(np.linalg.norm(ad_mats[0] + ad_mats[0].T, ord="fro"))
        h_yuk = math.sqrt(lam_s / float(n_su)) * sum(
            np.kron(gammas[i], d_herm[i]) for i in range(3)
        )
        h_yuk = 0.5 * (h_yuk + h_yuk.conj().T)
        h_yuk_eigs = np.sort(np.linalg.eigvalsh(h_yuk))
        h_yuk_sq_eigs = np.sort(h_yuk_eigs ** 2)
        # Verify BOTH signed spectrum (H_Yuk / sqrt(a) == sort(repeat([w, -w], 4)), Tr(H_Yuk^3) == 0)
        # AND squared 8-copy match against H_sigma = sqrt(lam/N) sum_{a=1}^3 sigma_a (x) D_a
        h_sig = math.sqrt(lam_s / float(n_su)) * sum(
            np.kron(sigmas[i], d_herm[i]) for i in range(3)
        )
        h_sig = 0.5 * (h_sig + h_sig.conj().T)
        h_sig_eigs = np.linalg.eigvalsh(h_sig)
        h_sig_sq_8copies = np.sort(np.repeat(h_sig_eigs ** 2, 8))
        eight_copy_err = float(np.max(np.abs(h_yuk_sq_eigs - h_sig_sq_8copies)))

        tr_16d_h2 = float(np.sum(h_yuk_sq_eigs))
        expected_32_lam_t2 = 32.0 * lam_s * t2_val
        ratio_16d_over_d = tr_16d_h2 / tr_d_cas
        unit_scale = lam_s * (r_sp * r_sp) / float(n_su)
        sqrt_a = math.sqrt(unit_scale)
        h_yuk_signed_scaled = h_yuk_eigs / sqrt_a
        h_sig_signed_scaled = h_sig_eigs / sqrt_a
        expected_signed_4pairs = np.sort(
            np.repeat(np.concatenate([h_sig_signed_scaled, -h_sig_signed_scaled]), 4)
        )
        signed_spectrum_err = float(np.max(np.abs(h_yuk_signed_scaled - expected_signed_4pairs)))
        tr_hyuk_cubed_scaled = float(np.sum(h_yuk_signed_scaled ** 3))
        eight_tr_hsig_cubed_scaled = 8.0 * float(np.sum(h_sig_signed_scaled ** 3))
        expected_8tr_hsig_cubed = {2: -768, 4: -1536, 5: -1920}[n_su]
        expected_so = np.sort(
            np.array(
                [0.0] * (16 * n_bulk)
                + [1.0 * unit_scale] * (12 * n_w)
                + [4.0 * unit_scale] * 32
                + [9.0 * unit_scale] * (4 * n_w)
                + [16.0 * unit_scale] * 16,
                dtype=np.float64,
            )
        )
        so_err = float(np.max(np.abs(h_yuk_sq_eigs - expected_so)))

        # Record exact scaled multiplicity maps for C_+ / a and H_Yuk^2 / a
        cas_mult_map: dict[str, int] = {}
        for ev_k in np.rint(cas_eigs / unit_scale).astype(int):
            ks = str(int(ev_k))
            cas_mult_map[ks] = cas_mult_map.get(ks, 0) + 1
        hyuk2_mult_map: dict[str, int] = {}
        for ev_k in np.rint(h_yuk_sq_eigs / unit_scale).astype(int):
            ks = str(int(ev_k))
            hyuk2_mult_map[ks] = hyuk2_mult_map.get(ks, 0) + 1
        hyuk_signed_mult_map: dict[str, int] = {}
        for ev_k in np.rint(h_yuk_signed_scaled).astype(int):
            ks = str(int(ev_k))
            hyuk_signed_mult_map[ks] = hyuk_signed_mult_map.get(ks, 0) + 1
        expected_cas_mults = {
            2: {"8": 3},
            4: {"0": 4, "3": 8, "8": 3},
            5: {"0": 9, "3": 12, "8": 3},
        }[n_su]
        expected_hyuk2_mults = {
            2: {"4": 32, "16": 16},
            4: {"0": 64, "1": 96, "4": 32, "9": 32, "16": 16},
            5: {"0": 144, "1": 144, "4": 32, "9": 48, "16": 16},
        }[n_su]
        if (
            d_herm_err >= 1e-12
            or eight_copy_err >= 1e-10
            or signed_spectrum_err >= 1e-10
            or abs(tr_hyuk_cubed_scaled) >= 1e-9
            or abs(eight_tr_hsig_cubed_scaled - float(expected_8tr_hsig_cubed)) >= 1e-9
            or cas_mult_map != expected_cas_mults
            or hyuk2_mult_map != expected_hyuk2_mults
            or cas_err >= 1e-11
            or abs(tr_d_cas - sum_rule_rhs) >= 1e-11
            or abs(tr_d_cas - sum_rule_2lam_t2) >= 1e-11
            or abs(tr_16d_h2 - expected_32_lam_t2) >= 1e-10
            or abs(ratio_16d_over_d - 16.0) >= 1e-12
            or skew_err >= 1e-12
            or so_err >= 1e-10
            or abs(float(np.mean(h_yuk_sq_eigs)) - tr_d_cas / float(d_adj)) >= 1e-11
        ):
            casimir_so_all_ok = 0
        matrix_checks.append({
            "N": n_su,
            "d_adj": d_adj,
            "D_herm_anti_transpose_err": float(f"{d_herm_err:.2e}"),
            "casimir_eig_max_err": float(f"{cas_err:.2e}"),
            "casimir_Cplus_over_a_spectrum_mults": cas_mult_map,
            "spin_orbit_16F_eig_max_err": float(f"{so_err:.2e}"),
            "H_Yuk_sq_over_a_spectrum_mults": hyuk2_mult_map,
            "H_Yuk_signed_over_sqrta_spectrum_mults": hyuk_signed_mult_map,
            "signed_4copy_plus_minus_w_match_err": float(f"{signed_spectrum_err:.2e}"),
            "Tr_H_Yuk_over_sqrta_cubed": float(f"{tr_hyuk_cubed_scaled:.2e}"),
            "eight_times_Tr_h_sig_over_sqrta_cubed": int(round(eight_tr_hsig_cubed_scaled)),
            "eight_copy_sigma_D_sq_match_err": float(f"{eight_copy_err:.2e}"),
            "Tr_d_C_spin_averaged": _round_clean(tr_d_cas, 6),
            "Tr_16d_H2_full_32lamT2": _round_clean(tr_16d_h2, 5),
            "ratio_Tr16d_over_Trd": _round_clean(ratio_16d_over_d, 10),
            "sum_rule_18_d_dx2": _round_clean(sum_rule_rhs, 6),
            "om2_sp_over_scale": _round_clean(om2_sp / unit_scale, 6),
            "om2_w_over_scale": _round_clean(om2_w / unit_scale, 6),
        })

    n4_row = [r for r in matrix_checks if r["N"] == 4][0]
    checks["prop3c_casimir_sum_rule_and_16F_spin_orbit_ratio_16"] = int(
        casimir_so_all_ok == 1
        and abs(n4_row["Tr_d_C_spin_averaged"] - 64.482556) < 1e-5
        and abs(n4_row["Tr_16d_H2_full_32lamT2"] - 1031.72089) < 1e-4
        and abs(n4_row["ratio_Tr16d_over_Trd"] - 16.0) < 1e-10
    )

    # Lem. 3(d) gapped-degeneracy limit-order counterexample:
    # Spectrum E_j = j (uniform spectral gap Delta = 1 for all M) with degeneracy
    # g_0 = 1, g_j = ceil(exp(M * A * (j/M)^{9/14})) for j >= 1 (A = 14.0 => 9A/14 = 9.0):
    # - At every FIXED M, lim_{T -> 0+} S_M(T)/M = 0 exponentially fast (gap = 1 > 0),
    # - Yet at FIXED T in {0.05, 0.10}, as M -> inf, S_M(T)/M -> A * (9A/14)^{9/5} * T^{9/5}!
    a_deg = 14.0
    c_saddle_th = a_deg * ((9.0 * a_deg / 14.0) ** 1.8)

    def _gapped_entropy_per_m(m_val: int, temp_val: float) -> tuple[float, float]:
        x_star = ((9.0 * a_deg / 14.0) * temp_val) ** 2.8
        j_max = max(200, int(4.0 * float(m_val) * x_star) + 120)
        js = np.arange(0, j_max + 1, dtype=np.float64)
        log_g = np.zeros_like(js)
        expo = float(m_val) * a_deg * ((js[1:] / float(m_val)) ** (9.0 / 14.0))
        small_mask = expo < 35.0
        log_g[1:] = np.where(small_mask, np.log(np.ceil(np.exp(np.minimum(expo, 35.0)))), expo)
        log_w = log_g - js / temp_val
        m_lw = float(np.max(log_w))
        w_rel = np.exp(log_w - m_lw)
        z_rel = float(np.sum(w_rel))
        log_z = m_lw + math.log(z_rel)
        e_avg = float(np.sum(w_rel * js)) / z_rel
        s_tot = log_z + e_avg / temp_val
        return s_tot / float(m_val), e_avg / float(m_val)

    lem3d_rows: list[dict] = []
    lem3d_ok = 1
    for t_val in (0.05, 0.10):
        s_th = c_saddle_th * (t_val ** 1.8)
        prev_rel_err = 1e9
        for m_val in (100, 400):
            s_m, e_m = _gapped_entropy_per_m(m_val, t_val)
            rel_err = abs(s_m - s_th) / s_th
            if rel_err >= prev_rel_err:
                lem3d_ok = 0
            prev_rel_err = rel_err
            lem3d_rows.append({
                "T": t_val,
                "M": m_val,
                "spectral_gap_Delta": 1.0,
                "S_over_M": _round_clean(s_m, 6),
                "E_over_M": _round_clean(e_m, 6),
                "saddle_limit_A_9A14_pow_9_5_T_9_5": _round_clean(s_th, 6),
                "rel_err_to_limit": _round_clean(rel_err, 6),
            })
        if prev_rel_err >= 0.02:
            lem3d_ok = 0

    # Verify exponential T -> 0 decay at fixed M = 100 (T = 0.002 -> S/M < 1e-100)
    s_fixed_m_low_t, _ = _gapped_entropy_per_m(100, 0.002)
    if s_fixed_m_low_t >= 1e-100:
        lem3d_ok = 0
    checks["lem3d_gapped_degeneracy_limit_order_counterexample"] = lem3d_ok

    return checks, {
        "matrix_casimir_and_spin_orbit_checks": matrix_checks,
        "lem3d_gapped_degeneracy_counterexample": {
            "spectrum": "E_j = j (uniform gap Delta = 1), g_0 = 1, g_j = ceil(exp(M * A * (j/M)^{9/14}))",
            "A_param": a_deg,
            "saddle_prefactor_A_times_9A14_pow_9_5": _round_clean(c_saddle_th, 6),
            "fixed_M100_low_T0p002_S_over_M": float(f"{s_fixed_m_low_t:.2e}"),
            "rows": lem3d_rows,
        },
    }


def verify_part_d_hermite_gauss_stieltjes_mpmath() -> tuple[dict[str, int], dict]:
    """1-line rational Hermite identity, 50-digit mpmath alternating derivatives, and 2-point Gauss-Stieltjes."""
    checks: dict[str, int] = {}
    eta_val = 1.25

    # 1. Exact 1-line rational Hermite identity:
    #    H_3[g_a](z) - z/(z + a) = a (z - z_1)^2 (z - z_2)^2 / ((z + a)(z_1 + a)^2(z_2 + a)^2) >= 0!
    z_s, a_s, z1_s, z2_s = sp.symbols("z a z1 z2", positive=1)
    c0_s, c1_s, c2_s, c3_s = sp.symbols("c0 c1 c2 c3")
    h3_poly = c0_s + c1_s * z_s + c2_s * (z_s ** 2) + c3_s * (z_s ** 3)
    ga_expr = z_s / (z_s + a_s)
    ga_der = sp.diff(ga_expr, z_s)
    h3_der = sp.diff(h3_poly, z_s)
    sol_h = sp.solve(
        [
            h3_poly.subs(z_s, z1_s) - ga_expr.subs(z_s, z1_s),
            h3_poly.subs(z_s, z2_s) - ga_expr.subs(z_s, z2_s),
            h3_der.subs(z_s, z1_s) - ga_der.subs(z_s, z1_s),
            h3_der.subs(z_s, z2_s) - ga_der.subs(z_s, z2_s),
        ],
        [c0_s, c1_s, c2_s, c3_s],
    )
    h3_exact = h3_poly.subs(sol_h)
    rhs_exact = (a_s * ((z_s - z1_s) ** 2) * ((z_s - z2_s) ** 2)) / (
        (z_s + a_s) * ((z1_s + a_s) ** 2) * ((z2_s + a_s) ** 2)
    )
    hermite_sym_diff = sp.simplify((h3_exact - ga_expr) - rhs_exact)

    # Numerical cross-check across 500 random positive quadruples (a, z1, z2, z)
    rng_h = np.random.default_rng(20260309)
    h3_fn = sp.lambdify((z_s, a_s, z1_s, z2_s), h3_exact, modules="numpy")
    max_herm_err = 0.0
    min_herm_diff = 1e9
    for _ in range(500):
        av = float(rng_h.exponential(3.0) + 0.1)
        z1v = float(rng_h.exponential(4.0) + 0.05)
        z2v = z1v + float(rng_h.exponential(4.0) + 0.1)
        zv = float(rng_h.exponential(8.0))
        lhs_v = float(h3_fn(zv, av, z1v, z2v)) - (zv / (zv + av))
        rhs_v = (av * ((zv - z1v) ** 2) * ((zv - z2v) ** 2)) / (
            (zv + av) * ((z1v + av) ** 2) * ((z2v + av) ** 2)
        )
        max_herm_err = max(max_herm_err, abs(lhs_v - rhs_v))
        min_herm_diff = min(min_herm_diff, lhs_v)
    checks["rational_hermite_1line_identity_symbolic_and_500trials"] = int(
        hermite_sym_diff == 0 and max_herm_err < 1e-12 and min_herm_diff >= -1e-14
    )

    # 2. 50-digit mpmath alternating derivatives (-1)^{k-1} phi_eta^{(k)}(z) > 0 for k = 1..6
    mp.mp.dps = 50
    eta_mp = mp.mpf("1.25")

    def _phi_mp(z_mp: mp.mpf) -> mp.mpf:
        return mp.log(2 * mp.cosh(eta_mp * mp.sqrt(z_mp) / 2))

    deriv_rows: list[dict] = []
    all_alt_ok = 1
    for z_flt in (0.05, 0.5, 1.0, 5.0, 11.7, 25.0):
        z_mp = mp.mpf(str(z_flt))
        signs_ok = 1
        d_list: list[float] = []
        for k_ord in range(1, 7):
            dk = mp.diff(_phi_mp, z_mp, k_ord)
            expected_sign = 1 if (k_ord % 2 == 1) else -1
            if (expected_sign == 1 and not (dk > 0)) or (expected_sign == -1 and not (dk < 0)):
                signs_ok = 0
            d_list.append(float(f"{float(dk):.4e}"))
        d4_mp = mp.diff(_phi_mp, z_mp, 4)
        a_pref = (mp.pi / eta_mp) ** 2
        d4_series = mp.mpf(0)
        for n_idx in range(400):
            an_mp = a_pref * ((2 * n_idx + 1) ** 2)
            d4_series += mp.mpf(-6) / ((z_mp + an_mp) ** 4)
        rel_d4_err = float(abs(d4_mp - d4_series) / abs(d4_mp))
        if rel_d4_err > 1e-15 or signs_ok != 1:
            all_alt_ok = 0
        deriv_rows.append({
            "z": z_flt,
            "d1_to_d6": d_list,
            "d4_matsubara_rel_err": float(f"{rel_d4_err:.2e}"),
        })
    checks["mpmath_50dps_alternating_derivatives_k1_to_k6"] = all_alt_ok

    # 3. Exact 2-point Gauss-Stieltjes quadrature on 100 random positive spectra + N = 5 Yukawa zero modes
    rng_s = np.random.default_rng(20260304)
    max_moment_err = 0.0
    max_ub_viol = -1e9
    jensen_gains: list[float] = []
    gs_trials_ok = 1
    for _ in range(100):
        k_atoms = 12
        zs = rng_s.exponential(scale=8.0, size=k_atoms) + 0.05
        ws = rng_s.dirichlet(np.ones(k_atoms, dtype=np.float64))
        mu1 = float(np.sum(ws * zs))
        mu2 = float(np.sum(ws * (zs ** 2)))
        mu3 = float(np.sum(ws * (zs ** 3)))
        var_z = mu2 - mu1 * mu1
        s1 = (mu3 - mu1 * mu2) / var_z
        s2 = (mu1 * mu3 - mu2 * mu2) / var_z
        disc = s1 * s1 - 4.0 * s2
        if disc <= 0.0:
            gs_trials_ok = 0
            continue
        z1 = 0.5 * (s1 - math.sqrt(disc))
        z2 = 0.5 * (s1 + math.sqrt(disc))
        w2 = (mu1 - z1) / (z2 - z1)
        w1 = 1.0 - w2
        if not (0.0 < z1 < mu1 < z2 < s1 and w1 > 0.0 and w2 > 0.0):
            gs_trials_ok = 0

        m1_q = w1 * z1 + w2 * z2
        m2_q = w1 * (z1 ** 2) + w2 * (z2 ** 2)
        m3_q = w1 * (z1 ** 3) + w2 * (z2 ** 3)
        max_moment_err = max(
            max_moment_err,
            abs(m1_q - mu1) / mu1,
            abs(m2_q - mu2) / mu2,
            abs(m3_q - mu3) / mu3,
        )

        ex_val = 8.0 * float(np.sum(ws * np.array([_phi_eta(float(zv), eta_val) for zv in zs])))
        ub_val = 8.0 * (w1 * _phi_eta(z1, eta_val) + w2 * _phi_eta(z2, eta_val))
        jen_val = 8.0 * _phi_eta(mu1, eta_val)
        if not (ex_val <= ub_val + 1e-11 and ub_val < jen_val):
            gs_trials_ok = 0
        max_ub_viol = max(max_ub_viol, ex_val - ub_val)
        jensen_gains.append(ub_val - jen_val)

    n5_d = 24
    r5_sp = (5.775 * 5.0 * float(n5_d) / 12.0) ** 0.25
    sc5 = (r5_sp * r5_sp) / 5.0
    n5_w = 12
    n5_bulk = n5_d - 3 - n5_w
    z_yuk5 = np.array(
        [0.0] * (16 * n5_bulk)
        + [1.0 * sc5] * (12 * n5_w)
        + [4.0 * sc5] * 32
        + [9.0 * sc5] * (4 * n5_w)
        + [16.0 * sc5] * 16,
        dtype=np.float64,
    )
    y_m1 = float(np.mean(z_yuk5))
    y_m2 = float(np.mean(z_yuk5 ** 2))
    y_m3 = float(np.mean(z_yuk5 ** 3))
    y_var = y_m2 - y_m1 * y_m1
    y_s1 = (y_m3 - y_m1 * y_m2) / y_var
    y_s2 = (y_m1 * y_m3 - y_m2 * y_m2) / y_var
    y_z1 = 0.5 * (y_s1 - math.sqrt(y_s1 * y_s1 - 4.0 * y_s2))
    y_z2 = 0.5 * (y_s1 + math.sqrt(y_s1 * y_s1 - 4.0 * y_s2))
    y_w2 = (y_m1 - y_z1) / (y_z2 - y_z1)
    y_w1 = 1.0 - y_w2
    y_ex = 8.0 * float(np.mean([_phi_eta(float(zv), eta_val) for zv in z_yuk5]))
    y_ub = 8.0 * (y_w1 * _phi_eta(y_z1, eta_val) + y_w2 * _phi_eta(y_z2, eta_val))
    y_jen = 8.0 * _phi_eta(y_m1, eta_val)
    y_gap_frac = (y_jen - y_ub) / max(y_jen - y_ex, 1e-12)
    checks["exact_2pt_gauss_stieltjes_4moment_match_and_upper_bound"] = int(
        gs_trials_ok == 1
        and max_moment_err < 1e-12
        and max_ub_viol <= 1e-11
        and 0.0 < y_z1 < y_m1 < y_z2 < y_s1
        and y_ex <= y_ub + 1e-11
        and y_ub < y_jen
        and y_gap_frac > 0.90
    )

    # 4. Root-sum node confusion counterexample
    ex_ce = 0.5 * _phi_eta(4.0, eta_val) + 0.5 * _phi_eta(9.0, eta_val)
    bogus_ce = 0.5 * _phi_eta(0.0, eta_val) + 0.5 * _phi_eta(13.0, eta_val)
    ce_deficit = bogus_ce - ex_ce
    checks["root_sum_node_confusion_counterexample_refuted"] = int(ce_deficit < -0.10)

    return checks, {
        "rational_hermite_identity": {
            "symbolic_diff_is_zero": int(hermite_sym_diff == 0),
            "trials_500_max_abs_err": float(f"{max_herm_err:.2e}"),
            "trials_500_min_diff": float(f"{min_herm_diff:.2e}"),
        },
        "mpmath_50dps_derivatives": deriv_rows,
        "gauss_stieltjes_100trials_max_rel_moment_err": float(f"{max_moment_err:.2e}"),
        "gauss_stieltjes_100trials_max_ub_diff": float(f"{max_ub_viol:.2e}"),
        "gauss_stieltjes_mean_jensen_sharpening": _round_clean(float(np.mean(jensen_gains)), 6),
        "gauss_stieltjes_N5_yukawa_with_zero_modes": {
            "exact_zero_modes": 16 * n5_bulk,
            "z1": _round_clean(y_z1, 5),
            "mu1": _round_clean(y_m1, 5),
            "z2": _round_clean(y_z2, 5),
            "exact_F": _round_clean(y_ex, 6),
            "gauss_stieltjes_UB": _round_clean(y_ub, 6),
            "jensen_UB": _round_clean(y_jen, 6),
            "jensen_gap_reduction_frac": _round_clean(y_gap_frac, 4),
        },
        "root_sum_bug_counterexample": {
            "exact_E_phi": _round_clean(ex_ce, 6),
            "bogus_0_s1_eval": _round_clean(bogus_ce, 6),
            "upper_bound_violation": _round_clean(ce_deficit, 6),
        },
    }


def _ceil_iv_flt(val_iv: object, sig_digits: int) -> float:
    """Outward-rounded (ceiling) float with sig_digits significant digits >= val_iv.b."""
    with mp.workdps(60):
        v_hi = mp.mpf(mp.nstr(val_iv.b, 50).strip("[]").split(",")[1])
        exp10 = int(mp.floor(mp.log10(v_hi)))
        mant = int(mp.ceil(v_hi * (mp.mpf(10) ** (sig_digits - 1 - exp10))))
        out_flt = float(f"{mant}e{exp10 - sig_digits + 1}")
        while mp.iv.mpf(out_flt).a < val_iv.b:
            mant += 1
            out_flt = float(f"{mant}e{exp10 - sig_digits + 1}")
        return out_flt


def main() -> None:
    c_a, d_a = verify_part_a_nonstar_3k3_ag23_austing_wheater()
    c_b, d_b = verify_part_b_t08_nonsep_mehler_both_factors()
    c_c, d_c = verify_part_c_casimir_spin_orbit_and_lem3d_limit_order()
    c_d, d_d = verify_part_d_hermite_gauss_stieltjes_mpmath()

    all_checks = {**c_a, **c_b, **c_c, **c_d}
    algebraic_keys = (
        "factor_of_2_ln_r2_and_3K3_N_ge_4_threshold",
        "ag23_four_parallel_classes_exact_partition_K9",
        "austing_wheater_D3_all_partition_convexity_N2_to_N12",
        "rational_hermite_1line_identity_symbolic_and_500trials",
        "root_sum_node_confusion_counterexample_refuted",
    )
    algebraic_checks = {k: all_checks[k] for k in algebraic_keys}
    independent_tests = {k: v for k, v in all_checks.items() if k not in algebraic_checks}
    n_ind_pass = sum(independent_tests.values())
    n_ind_tot = len(independent_tests)
    n_alg_pass = sum(algebraic_checks.values())
    n_alg_tot = len(algebraic_checks)
    n_passed = sum(all_checks.values())
    n_total = len(all_checks)

    payload = {
        "script": "verify_03_nonstar_3k3_mehler_stieltjes.py",
        "independent_tests_passed": n_ind_pass,
        "independent_tests_total": n_ind_tot,
        "independent_numerical_tests": independent_tests,
        "algebraic_checks_passed": n_alg_pass,
        "algebraic_checks_total": n_alg_tot,
        "algebraic_consistency_checks": algebraic_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_a_nonstar_3k3_ag23": d_a,
        "part_b_t08_nonsep_mehler_both_factors": d_b,
        "part_c_casimir_spin_orbit_and_lem3d": d_c,
        "part_d_hermite_gauss_stieltjes_mpmath": d_d,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
