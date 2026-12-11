#!/usr/bin/env python3
"""
Tier 4 Numerical & High-Precision Verification Module (`tier4_hsmi_pincer_2pi.py`)
Supports Theorem 1 (Outer Function & (-)-HSMI), Theorem 2 (Obstruction III: 2PI IR Decoupling),
Theorem 3 (Obstruction II: Pincer / Aliasing / Revival & Obstruction IV: UV Dominance Bypass),
and Theorem 5 (45-digit Nested Two-Observer Patching on Single-Matrix GNS).

Sections:
1. Obstruction III: 32k-grid massless phi^4 planar 2PI (lambda = 0.5, 10, 50, 100, 200, beta = 1),
   sum rule ~ 1, auditing clipped vs unclipped IR weight (< 2T), negative IR bin counts, and the
   float64 FFT noise floor (binwise resolved through lambda = 50, integrated-resolved at lambda = 100,
   and flagged below the float64 FFT noise floor at lambda = 200).
2. Obstruction II (Row/col-normalized HiGHS lattice LP):
   (a) K = 1..6 aliasing horizons tau_crit(K) on p_ref = (3/2) exp(-3|w|)
   (b) Corrected sample barrier L_crit(K) = K (explicit zero-error runaway/conjugate aliasing
       for K=2, L=2 and K=3, L=3 vs continuous half-line certified lower bounds for K=3, L=2 at tau = 1, 2)
   (c) Exact K=2, L=1 revival taxonomy (kappa = 25/16, 8/3, 25/9, 4; verifying revival at
       kappa = 2.0 and kappa = 2.6660 and exact extinction at kappa = 8/3)
   (d) Laplace K=2 resolvent horizon extension (5.441398 -> 7.0680 -> 10.551066)
   (e) Fixed-time FixedSK(4) numeric LP collapse at tau = 8.0 vs Raw(K=2)+Res(2) sustaining sigma_1^2 >= 0.74369.
3. Obstruction IV: Growing power-law UV dominance (nu = 7/5, 2.0, Lambda_UV = 200, T = 1)
   contrasting raw M_0, M_2 IR fraction with G_E(beta/2) UV contamination and R_3 IR fraction.
4. Thm 1 & Thm 5 (45-digit mpmath with verified `gmpy` backend):
   - Upper- vs lower-half-plane outer function Phi_+(z) = -(z + i)^(-2) on G(w) = (1 + w^2)^{-2} (~1e-47 precision)
   - Single-matrix GNS nested two-observer patching N_2 subset N_1 subset M under Definition 2
     verbatim S(w) = (2 / (1 + e^{-beta w})) G_sym(w) (`PowerLaw_w^-4` vs `Exp_alpha=0.8`,
     alpha = 0.8, Delta t = 0.5, 0.25, 0.125):
     G_{12} >= 0, Borchers (-) convergence vs (+) divergence, cocycle velocity,
     D_mult -> 0 vs D_fix > 0, and non-monotonic intermediate-Delta t transient in Exp_alpha=0.8.
   - Two-way Cholesky-basis convergence table (`dt` and `T_max` sweeps on probes O(1.0), O(1.5))
     plus non-KMS random positive-definite Gram matrix operator-convexity verification.
"""

from fractions import Fraction
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import cholesky, eigh, solve_triangular
from scipy.optimize import linprog
import mpmath as mp

import kms_common as kc


# ---------------------------------------------------------------------------
# 1. Obstruction III: 32k-Grid Massless phi^4 Planar 2PI (lambda = 0.5..200)
# ---------------------------------------------------------------------------

def _solve_planar_2pi_single(lam, beta=1.0, N=32768, w_max=80.0):
    """Self-consistent real-time planar 2PI for massless phi^4 (c_tad = 2 lam, c_sun = lam^2 / 2)."""
    c_tad = 2.0 * float(lam)
    c_sun = 0.5 * (float(lam) ** 2)
    dw = 2.0 * float(w_max) / float(N)
    dt = math.pi / float(w_max)
    w = np.fft.fftfreq(N, d=dt / (2.0 * math.pi))

    m0 = max(1.0, float(lam) ** (1.0 / 3.0))
    gamma0 = 0.25 * m0
    rho = 2.0 * w * gamma0 / ((w ** 2 - m0 ** 2) ** 2 + (w * gamma0) ** 2)
    rho[0] = 0.0
    pos_mask = np.abs(w) > 1e-12

    theta_t = np.zeros(N, dtype=np.float64)
    theta_t[0] = 0.5
    theta_t[1 : N // 2] = 1.0

    diff = 1.0
    M_tad2 = m0 ** 2
    n_iter = 0
    rho_raw_last = rho.copy()
    for it in range(400):
        n_iter = it + 1
        F_w = np.zeros_like(w)
        F_w[pos_mask] = 0.5 * rho[pos_mask] / np.tanh(0.5 * beta * w[pos_mask])
        F_w[~pos_mask] = (rho[1] / w[1]) / beta

        F_t = np.fft.fft(F_w).real * (dw / (2.0 * math.pi))
        trho_t = -np.fft.fft(rho).imag * (dw / (2.0 * math.pi))
        M_tad2 = c_tad * float(F_t[0])

        SigR_t = -c_sun * theta_t * trho_t * (3.0 * (F_t ** 2) - 0.25 * (trho_t ** 2))
        SigR_w = np.fft.ifft(SigR_t) * (N * dt)

        # No artificial regulator once sunset self-energy is active (tiny 1e-30 guard against exact 0/0 at w=0)
        denom = (w ** 2) - M_tad2 - SigR_w
        denom[0] = 1.0
        # Guard against zero imag only if exact 0
        zero_im = (np.abs(denom.imag) == 0.0) & pos_mask
        if np.any(zero_im):
            denom[zero_im] = denom[zero_im] + 1e-30j * np.sign(w[zero_im])
        GR_w = 1.0 / denom
        rho_new = -2.0 * GR_w.imag
        rho_new[0] = 0.0
        rho_new = 0.5 * (rho_new - np.roll(rho_new[::-1], 1))
        rho_new[0] = 0.0
        rho_raw_last = rho_new.copy()
        # Enforce positivity of spectral density for w > 0 during iteration (unclipped diagnostics preserved)
        rho_new[1 : N // 2] = np.maximum(rho_new[1 : N // 2], 0.0)
        rho_new[N // 2 + 1 :] = -rho_new[N // 2 - 1 : 0 : -1]

        diff = float(np.max(np.abs(rho_new - rho)))
        mix = 0.4 if it < 30 else 0.5
        rho = (1.0 - mix) * rho + mix * rho_new
        if diff < 1e-13:
            break

    wp = w[1 : N // 2]
    rhop = rho[1 : N // 2]
    rhop_raw = rho_raw_last[1 : N // 2]
    Fp = 0.5 * rhop / np.tanh(0.5 * beta * wp)
    Fp_raw = 0.5 * rhop_raw / np.tanh(0.5 * beta * wp)
    sum_rule = float(np.sum(wp * rhop) * dw / math.pi)
    M0 = float(np.sum(Fp) * dw / math.pi)
    ir_mask = wp < 2.0 / beta
    ir_weight_clipped = float(np.sum(Fp[ir_mask]) * dw / math.pi) / M0
    ir_weight_unclipped = float(np.sum(Fp_raw[ir_mask]) * dw / math.pi) / M0
    n_ir_bins = int(np.count_nonzero(ir_mask))
    n_neg_ir_bins = int(np.count_nonzero(rhop_raw[ir_mask] < 0.0))
    resolved_above_floor = (n_neg_ir_bins == 0) and (ir_weight_unclipped > 1e-14)
    integrated_ir_resolved = (ir_weight_unclipped > 1e-14) and (
        abs(ir_weight_clipped - ir_weight_unclipped) <= 0.05 * ir_weight_unclipped
    )
    if resolved_above_floor:
        noise_floor_note = "cleanly resolved above float64 FFT noise floor"
    elif integrated_ir_resolved:
        noise_floor_note = "integrated IR weight resolved; deepest w->0 bins touch float64 FFT floor"
    else:
        noise_floor_note = "below float64 FFT noise floor"
    m_eff = float(wp[int(np.argmax(rhop))])

    # Fit exponential tail slope alpha above the 3*m_eff sunset threshold on [4.0*m_eff, 9.0*m_eff]
    tail_mask = (wp >= 4.0 * m_eff) & (wp <= 9.0 * m_eff) & (rhop > 1e-13)
    if np.count_nonzero(tail_mask) >= 10:
        slope, _ = np.polyfit(wp[tail_mask], np.log(rhop[tail_mask]), 1)
        alpha_exp = float(-slope)
    else:
        alpha_exp = 0.0

    return {
        "lambda": float(lam),
        "N_grid": int(N),
        "w_max": float(w_max),
        "iterations": int(n_iter),
        "convergence_diff": diff,
        "m_eff": m_eff,
        "M_tad": math.sqrt(max(M_tad2, 0.0)),
        "sum_rule": sum_rule,
        "M0": M0,
        "ir_weight_ratio": ir_weight_clipped,
        "ir_weight_clipped": ir_weight_clipped,
        "ir_weight_unclipped": ir_weight_unclipped,
        "n_ir_bins": n_ir_bins,
        "n_neg_ir_bins": n_neg_ir_bins,
        "resolved_above_float64_floor": resolved_above_floor,
        "integrated_ir_resolved": integrated_ir_resolved,
        "noise_floor_note": noise_floor_note,
        "alpha_tail": alpha_exp,
        "alpha_times_lam_cbrt": alpha_exp * (float(lam) ** (1.0 / 3.0)),
    }


def run_barrier3_planar_2pi():
    results = {}
    for lam, w_max in [(0.5, 60.0), (10.0, 80.0), (50.0, 100.0), (100.0, 120.0), (200.0, 140.0)]:
        results[f"lam={lam:.1f}"] = _solve_planar_2pi_single(lam, beta=1.0, N=32768, w_max=w_max)

    # 4-grid convergence audit across N in {16384, 32768, 65536, 131072} for lam in {50, 100, 200}
    four_grid = {}
    for lam, w_max in [(50.0, 100.0), (100.0, 120.0), (200.0, 140.0)]:
        lam_key = f"lam={lam:.1f}"
        per_n = {}
        for N_g in (16384, 32768, 65536, 131072):
            r_g = results[lam_key] if N_g == 32768 else _solve_planar_2pi_single(lam, beta=1.0, N=N_g, w_max=w_max)
            per_n[f"N={N_g}"] = {
                "N_grid": int(N_g),
                "w_max": float(w_max),
                "iterations": int(r_g["iterations"]),
                "sum_rule": float(r_g["sum_rule"]),
                "m_eff": float(r_g["m_eff"]),
                "ir_weight_unclipped": float(r_g["ir_weight_unclipped"]),
                "ir_weight_clipped": float(r_g["ir_weight_clipped"]),
                "n_neg_ir_bins": int(r_g["n_neg_ir_bins"]),
            }
        u_all = [per_n[f"N={N_g}"]["ir_weight_unclipped"] for N_g in (16384, 32768, 65536, 131072)]
        u_fine = [per_n[f"N={N_g}"]["ir_weight_unclipped"] for N_g in (32768, 65536, 131072)]
        mean_all = float(np.mean(u_all))
        mean_fine = float(np.mean(u_fine))
        rel_spread_all = float((max(u_all) - min(u_all)) / abs(mean_all)) if abs(mean_all) > 1e-30 else float("inf")
        rel_spread_fine = float((max(u_fine) - min(u_fine)) / abs(mean_fine)) if abs(mean_fine) > 1e-30 else float("inf")
        four_grid[lam_key] = {
            "grids": per_n,
            "unclipped_rel_spread_all4": rel_spread_all,
            "unclipped_rel_spread_32k_to_131k": rel_spread_fine,
        }

    # Float64 FFT noise-floor scale derived from IEEE-754 machine epsilon (zero hardcoded figure constant)
    eps_f64 = float(np.finfo(np.float64).eps)
    fft_noise_floor_scale = 5.0 * eps_f64
    results["float64_machine_eps"] = eps_f64
    results["fft_noise_floor_scale"] = fft_noise_floor_scale
    results["four_grid_convergence"] = four_grid
    return results


# ---------------------------------------------------------------------------
# 2. Obstruction II: Row/Col-Normalized HiGHS Lattice LP (Horizons, L_crit, Revival, Res)
# ---------------------------------------------------------------------------

def _normalized_highs_feas(A, b, u_vec, c_raw=None, deg_scale=None):
    """Solve row- and column-normalized HiGHS LP:
        min (c_raw * col_s)^T y   s.t.  (A / b[:, None] * col_s[None, :]) y = 1, y >= 0,
    where x_j = col_s[j] * y_j and col_s = 1 / (1 + u_vec^deg_scale).
    """
    b_arr = np.asarray(b, dtype=np.float64)
    A_arr = np.asarray(A, dtype=np.float64)
    u_arr = np.asarray(u_vec, dtype=np.float64)
    if deg_scale is None:
        # Match highest polynomial degree so all scaled columns stay O(1) across large u
        deg_scale = max(2, len(b_arr) - 1)
    col_s = 1.0 / (1.0 + u_arr ** deg_scale)
    A_nc = (A_arr / b_arr[:, None]) * col_s[None, :]
    if c_raw is None:
        c_vec = np.zeros(A_nc.shape[1], dtype=np.float64)
    else:
        c_vec = np.asarray(c_raw, dtype=np.float64) * col_s
    res = linprog(
        c_vec,
        A_eq=A_nc,
        b_eq=np.ones(len(b_arr), dtype=np.float64),
        bounds=(0.0, None),
        method="highs",
        options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
    )
    if res.status not in (0, 2):
        # Retry with relaxed tolerance only on numerical solver status (not genuine infeasibility status==2)
        res = linprog(
            c_vec,
            A_eq=A_nc,
            b_eq=np.ones(len(b_arr), dtype=np.float64),
            bounds=(0.0, None),
            method="highs",
            options={"primal_feasibility_tolerance": 1e-7, "dual_feasibility_tolerance": 1e-7},
        )
    return res


def _lattice_feas(tau, moments, parity="even", extra_kernels=None, extra_rhs=None, n_max=160):
    ns = np.arange(n_max + 1, dtype=np.float64)
    if parity == "even":
        ws = 2.0 * math.pi * ns / float(tau)
    else:
        ws = math.pi * (2.0 * ns + 1.0) / float(tau)
    us = ws ** 2
    rows = [us ** k for k in range(len(moments))]
    rhs = list(moments)
    if extra_kernels is not None:
        for fn, val in zip(extra_kernels, extra_rhs):
            rows.append(fn(ws, us))
            rhs.append(val)
    res = _normalized_highs_feas(np.vstack(rows), rhs, us, deg_scale=max(2, len(moments) - 1))
    return bool(res.success and res.status == 0)


def _grid_primal_upper_estimate_highs(tau, moments, extra_kernels=None, extra_rhs=None, w_max=200.0):
    """Compute a finite-grid primal upper estimate on inf_mu sigma_1^2(tau) = 1 - (max |C(tau)| / M_0)^2
    via normalized HiGHS LP. Because the primal LP restricts support to a finite frequency mesh,
    its objective is an UPPER estimate on the continuous infimum (never a certified lower bound).

    Always includes the exact even/odd aliasing lattice frequencies {2*pi*n/tau, pi*(2n+1)/tau}
    inside [0, w_max] to eliminate grid-discretization floors at aliasing collapse points.
    """
    tau_f = float(tau)
    n_even = int(math.floor(float(w_max) * tau_f / (2.0 * math.pi)))
    n_odd = int(math.floor((float(w_max) * tau_f / math.pi - 1.0) / 2.0))
    w_even = (2.0 * math.pi / tau_f) * np.arange(0, max(1, n_even + 1), dtype=np.float64)
    w_odd = (math.pi / tau_f) * (2.0 * np.arange(0, max(1, n_odd + 1), dtype=np.float64) + 1.0)
    w_grid = np.unique(np.concatenate([
        np.linspace(0.0, 20.0, 4001),
        np.geomspace(20.001, float(w_max), 600),
        w_even[w_even <= float(w_max)],
        w_odd[w_odd <= float(w_max)],
    ]))
    u_grid = w_grid ** 2
    rows = [u_grid ** k for k in range(len(moments))]
    rhs = list(moments)
    if extra_kernels is not None:
        for fn, val in zip(extra_kernels, extra_rhs):
            rows.append(fn(w_grid, u_grid))
            rhs.append(val)
    A = np.vstack(rows)
    c_cos = np.cos(w_grid * float(tau))
    d_sc = max(2, len(moments) - 1)
    r_max = _normalized_highs_feas(A, rhs, u_grid, c_raw=-c_cos, deg_scale=d_sc)
    r_min = _normalized_highs_feas(A, rhs, u_grid, c_raw=c_cos, deg_scale=d_sc)
    if not (r_max.success and r_min.success):
        raise RuntimeError(f"HiGHS LP failed in _grid_primal_upper_estimate_highs at tau={tau}")
    cmax = float(-r_max.fun)
    cmin = float(r_min.fun)
    M0 = float(moments[0])
    sig2 = max(0.0, M0 - (max(abs(cmax), abs(cmin)) ** 2) / M0)
    return sig2, cmin, cmax


def _certify_sigma1_sq_continuous_dual(tau, moments, w_max=200.0):
    """Compute a rigorous continuous [0, infinity) dual-certified LOWER bound on
        inf_mu sigma_1^2(tau) = M_0 - (sup_mu |C(tau)|)^2 / M_0
    over all positive measures matching moments M_0..M_{2K-2} and int u^K dmu <= M_{2K}.
    Uses cutting-plane dual refinement + exact 1st/2nd-derivative subinterval bounds with
    100x local adaptive subinterval refinement on [0, W_tail], plus an explicit analytic
    tail bound on [W_tail, infinity).
    """
    tau_f = float(tau)
    K = len(moments) - 1
    M_arr = np.array(moments, dtype=np.float64)
    M0 = float(M_arr[0])
    MK = float(M_arr[K])

    n_even = int(math.floor(float(w_max) * tau_f / (2.0 * math.pi)))
    n_odd = int(math.floor((float(w_max) * tau_f / math.pi - 1.0) / 2.0))
    w_even = (2.0 * math.pi / tau_f) * np.arange(0, max(1, n_even + 1), dtype=np.float64)
    w_odd = (math.pi / tau_f) * (2.0 * np.arange(0, max(1, n_odd + 1), dtype=np.float64) + 1.0)
    w_lp_init = np.unique(np.concatenate([
        np.linspace(0.0, 20.0, 4001),
        np.geomspace(20.001, float(w_max), 400),
        w_even[w_even <= float(w_max)],
        w_odd[w_odd <= float(w_max)],
    ]))
    w_fine = np.concatenate([
        np.linspace(0.0, 12.0, 60001),
        np.linspace(12.0, 60.0, 24001)[1:],
        np.linspace(60.0, 200.0, 7001)[1:],
        np.geomspace(200.0, 2000.0, 1001)[1:],
    ])
    W_tail = float(w_fine[-1])
    u_fine = w_fine ** 2
    s_fine = 1.0 / (1.0 + (u_fine ** K) / MK)
    cos_f = np.cos(w_fine * tau_f)
    lp_opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}

    def _eval_seg_bounds(w_pts, y, sgn_cos):
        u_p = w_pts ** 2
        s_p = 1.0 / (1.0 + (u_p ** K) / MK)
        r_p = np.full_like(w_pts, y[0]) + sgn_cos * np.cos(w_pts * tau_f)
        for j in range(1, K):
            r_p = r_p + y[j] * (u_p ** j)
        g_p = y[K] * MK + s_p * (r_p - y[K] * MK)
        dx_p = np.diff(w_pts)
        x1_p = w_pts[1:]
        s0_p = s_p[:-1]
        sp_m = (2.0 * K * (x1_p ** (2 * K - 1)) / MK) * (s0_p ** 2)
        spp_m = (2.0 * K * (x1_p ** (2 * K - 2)) / MK) * (s0_p ** 3) * (
            (2.0 * K - 1.0) + (2.0 * K + 1.0) * (x1_p ** (2 * K)) / MK
        )
        rm_m = abs(y[0] - y[K] * MK) + 1.0 + sum(abs(y[j]) * (x1_p ** (2 * j)) for j in range(1, K))
        rp_m = tau_f + sum(2.0 * j * abs(y[j]) * (x1_p ** (2 * j - 1)) for j in range(1, K))
        rpp_m = (tau_f ** 2) + sum(2.0 * j * (2.0 * j - 1.0) * abs(y[j]) * (x1_p ** (2 * j - 2)) for j in range(1, K))
        L1 = s0_p * rp_m + sp_m * rm_m
        L2 = s0_p * rpp_m + 2.0 * sp_m * rp_m + spp_m * rm_m
        fp_buf = 32.0 * np.finfo(np.float64).eps * (abs(y[K] * MK) + rm_m * s0_p + 1.0)
        err_seg = np.minimum(0.5 * L1 * dx_p, 0.125 * L2 * (dx_p ** 2)) + fp_buf
        return g_p, np.minimum(g_p[:-1], g_p[1:]) - err_seg

    def _cert_one(sgn_cos):
        w_cur = w_lp_init
        y = None
        for _ in range(5):
            u_c = w_cur ** 2
            cs = 1.0 / (1.0 + (u_c ** K) / MK)
            A_eq = (np.vstack([u_c ** j for j in range(K)]) / M_arr[:K, None]) * cs[None, :]
            A_ub = (((u_c ** K) / MK) * cs)[None, :]
            c_vec = sgn_cos * np.cos(w_cur * tau_f) * cs
            res_lp = linprog(
                c_vec, A_ub=A_ub, b_ub=[1.0], A_eq=A_eq, b_eq=np.ones(K),
                bounds=(0.0, None), method="highs", options=lp_opts,
            )
            if not res_lp.success:
                res_lp = linprog(
                    c_vec, A_ub=A_ub, b_ub=[1.0], A_eq=A_eq, b_eq=np.ones(K),
                    bounds=(0.0, None), method="highs",
                    options={"primal_feasibility_tolerance": 1e-7, "dual_feasibility_tolerance": 1e-7},
                )
            if not res_lp.success:
                raise RuntimeError(f"HiGHS dual LP failed in _certify_sigma1_sq_continuous_dual at tau={tau}")
            y_eq = -res_lp.eqlin.marginals / M_arr[:K]
            y_top = max(0.0, -float(res_lp.ineqlin.marginals[0]) / MK)
            y = np.append(y_eq, y_top)
            r_f = np.full_like(w_fine, y[0]) + sgn_cos * cos_f
            for j in range(1, K):
                r_f = r_f + y[j] * (u_fine ** j)
            g_f = y_top * MK + s_fine * (r_f - y_top * MK)
            # Find local minima on w_fine (and refine each minimizer via local 100-pt zoom) to tighten dual LP
            cand_idx = np.where((g_f[1:-1] <= g_f[:-2]) & (g_f[1:-1] <= g_f[2:]) & (g_f[1:-1] < -1e-9))[0] + 1
            if len(cand_idx) == 0:
                break
            w_add = []
            for idx_m in cand_idx:
                w_loc = np.linspace(float(w_fine[idx_m - 1]), float(w_fine[idx_m + 1]), 101)
                g_loc, _ = _eval_seg_bounds(w_loc, y, sgn_cos)
                w_star = float(w_loc[int(np.argmin(g_loc))])
                if float(np.min(np.abs(w_cur - w_star))) > 1e-6:
                    w_add.append(w_star)
            if not w_add:
                break
            w_cur = np.unique(np.concatenate([w_cur, np.array(w_add, dtype=np.float64)]))

        _, seg_lb = _eval_seg_bounds(w_fine, y, sgn_cos)
        # Local 100x adaptive subinterval refinement on every subinterval where seg_lb < 0
        bad_idx = np.where(seg_lb < 0.0)[0]
        if len(bad_idx) > 0:
            worst_bad = 0.0
            for bi in bad_idx:
                w_sub = np.linspace(float(w_fine[bi]), float(w_fine[bi + 1]), 101)
                _, sub_lb = _eval_seg_bounds(w_sub, y, sgn_cos)
                worst_bad = min(worst_bad, float(np.min(sub_lb)))
            good_mask = seg_lb >= 0.0
            min_good = float(np.min(seg_lb[good_mask])) if np.any(good_mask) else 0.0
            min_0_W = min(min_good, worst_bad)
        else:
            min_0_W = float(np.min(seg_lb))

        # Analytic tail bound on [W_tail, inf)
        c0_t = y[0] - 1.0
        tail_ok = False
        for deg_dom in range(K, -1, -1):
            if deg_dom == 0:
                if c0_t >= 0.0 and all(y[m] >= 0.0 for m in range(1, K + 1)):
                    tail_ok = True
                    break
            elif y[deg_dom] > 0.0 and all(y[m] >= 0.0 for m in range(deg_dom + 1, K + 1)):
                dom_lb = y[deg_dom] - max(0.0, -c0_t) / (W_tail ** (2 * deg_dom))
                for j in range(1, deg_dom):
                    dom_lb -= max(0.0, -y[j]) / (W_tail ** (2 * (deg_dom - j)))
                if dom_lb >= 0.0:
                    tail_ok = True
                    break
        if tail_ok:
            tail_lb = 0.0
        else:
            if (W_tail ** (2 * K)) < max(1, K - 1) * MK:
                raise RuntimeError(
                    f"Tail cutoff W_tail={W_tail} too small for monotonic fallback bound (MK={MK}, K={K})"
                )
            sW = 1.0 / (1.0 + (W_tail ** (2 * K)) / MK)
            tail_lb = y[K] * MK * (1.0 - sW) + sW * (
                min(0.0, c0_t) + sum(min(0.0, y[j]) * (W_tail ** (2 * j)) for j in range(1, K))
            )
        eps_c = max(0.0, -min(min_0_W, tail_lb))
        # Weak duality: int (1 + w^{2K}/MK) dmu <= M0 + 1
        u_bound = float(np.dot(y, M_arr)) + (M0 + 1.0) * eps_c
        return u_bound, eps_c, tail_ok

    u_plus, eps_p, tail_p = _cert_one(-1.0)
    u_minus, eps_m, tail_m = _cert_one(1.0)
    c_abs_ub = max(abs(u_plus), abs(u_minus))
    sig2_lb = max(0.0, M0 - (c_abs_ub ** 2) / M0)
    return {
        "certified_continuous_lower_bound": float(sig2_lb),
        "dual_C_upper": float(u_plus),
        "dual_negC_upper": float(u_minus),
        "max_dual_violation": float(max(eps_p, eps_m)),
        "tail_analytically_valid": (tail_p and tail_m),
    }


def _exact_rational_tau8_two_sided_proof(H_simp=50000):
    """Pure `fractions.Fraction` + exact integer computer-assisted two-sided proof for tau = 8
    under Raw(K=2)+Res(2) (M_0 = 1, M_2 = 2/9, M_4 = 8/27, R_1(1/2), R_1(2)) on p_ref = (3/2) exp(-3|w|).

    Zero IEEE-754 float64 dependence in the proof certification:
      1. Pure-integer fixed-point Simpson enclosure of R_1(1/2) and R_1(2) on [0, 20] with exact
         4th-derivative error bound M_4(a) = 3 sum_{i=0}^4 C(4,i) 3^{4-i} i! / a^{i+2} and tail <= 4(3/8)^60.
      2. Exact Fraction 5-point feasible witness on X = [46, 47, 587, 1797, 1798] / 1000 solved across
         all 4 corners of the (R_1(1/2), R_1(2)) box -> certified rational UPPER bound on inf sigma_1^2(8).
      3. Exact rational dual vectors y_plus, y_minus in (10^{-9} Z)^5 independently verified in pure
         exact integer fixed-point rotation on [0, 4] + exact 2nd-derivative bound + analytic tail proof
         on [4, infinity) -> certified rational LOWER bound on inf sigma_1^2(8).
    """
    H = int(H_simp)
    N_s = 20 * H
    B = 10 ** 25
    # 1) Exact alternating Taylor enclosure of exp(-3/H)
    z = Fraction(3, H)
    term = Fraction(1, 1)
    s_alt = Fraction(0, 1)
    for k in range(10):
        if k > 0:
            term = term * (-z) / k
        s_alt += term
    r_lo_f = s_alt
    r_hi_f = s_alt - term  # k=9 term is negative
    r_lo = int(r_lo_f * B)
    r_hi = int(r_hi_f * B) + 1

    e_lo = B
    e_hi = B
    s_lo_half = 0
    s_hi_half = 0
    s_lo_two = 0
    s_hi_two = 0
    HH = H * H
    HH4 = 4 * HH
    for k in range(N_s + 1):
        w = 1 if (k == 0 or k == N_s) else (4 if (k & 1) else 2)
        kk = k * k
        d_half = 4 * kk + HH
        d_two = kk + HH4
        we_lo = w * e_lo
        we_hi = w * e_hi
        s_lo_half += (we_lo * HH4) // d_half
        s_hi_half += (we_hi * HH4 + d_half - 1) // d_half
        s_lo_two += (we_lo * HH) // d_two
        s_hi_two += (we_hi * HH + d_two - 1) // d_two
        e_lo = (e_lo * r_lo) // B
        e_hi = (e_hi * r_hi + B - 1) // B

    def _m4_bound(a_frac):
        return 3 * sum(
            math.comb(4, i) * (3 ** (4 - i)) * math.factorial(i) / (a_frac ** (i + 2))
            for i in range(5)
        )

    tail_bnd = 4 * (Fraction(3, 8) ** 60)
    e_simp_half = _m4_bound(Fraction(1, 2)) / (9 * (H ** 4))
    e_simp_two = _m4_bound(Fraction(2, 1)) / (9 * (H ** 4))

    R_half_lo = Fraction(s_lo_half, H * B) - e_simp_half
    R_half_hi = Fraction(s_hi_half, H * B) + e_simp_half + tail_bnd
    R_two_lo = Fraction(s_lo_two, H * B) - e_simp_two
    R_two_hi = Fraction(s_hi_two, H * B) + e_simp_two + tail_bnd

    # 2) Exact Fraction 5-point feasible witness across all 4 corners of the (R_1(1/2), R_1(2)) box
    def _frac_solve(A_mat, b_vec):
        n = len(b_vec)
        M_aug = [list(A_mat[i]) + [b_vec[i]] for i in range(n)]
        for col in range(n):
            piv = next(r for r in range(col, n) if M_aug[r][col] != 0)
            M_aug[col], M_aug[piv] = M_aug[piv], M_aug[col]
            pv = M_aug[col][col]
            for j in range(col, n + 1):
                M_aug[col][j] /= pv
            for r in range(n):
                if r != col and M_aug[r][col] != 0:
                    fac = M_aug[r][col]
                    for j in range(col, n + 1):
                        M_aug[r][j] -= fac * M_aug[col][j]
        return [M_aug[i][n] for i in range(n)]

    def _cos_enclosure_frac(x_frac, n_terms=40):
        x2 = x_frac * x_frac
        s = Fraction(0, 1)
        t_cur = Fraction(1, 1)
        for k in range(n_terms):
            if k > 0:
                t_cur = -t_cur * x2 / ((2 * k - 1) * (2 * k))
            s += t_cur
        t_next = -t_cur * x2 / ((2 * n_terms - 1) * (2 * n_terms))
        return min(s, s + t_next), max(s, s + t_next)

    X_wit_num = [46, 47, 587, 1797, 1798]
    X_wit = [Fraction(v, 1000) for v in X_wit_num]
    A_wit = [
        [Fraction(1, 1) for _ in X_wit],
        [x * x for x in X_wit],
        [x ** 4 for x in X_wit],
        [Fraction(1, 1) / (x * x + Fraction(1, 4)) for x in X_wit],
        [Fraction(1, 1) / (x * x + Fraction(4, 1)) for x in X_wit],
    ]
    cos_wit = [_cos_enclosure_frac(8 * x, n_terms=40) for x in X_wit]
    corners = [
        (R_half_lo, R_two_lo),
        (R_half_lo, R_two_hi),
        (R_half_hi, R_two_lo),
        (R_half_hi, R_two_hi),
    ]
    min_wit_weight = Fraction(10, 1)
    C_min_wit = Fraction(10, 1)
    corner_weights_float = []
    for rh, rt in corners:
        b_c = [Fraction(1, 1), Fraction(2, 9), Fraction(8, 27), rh, rt]
        p_c = _frac_solve(A_wit, b_c)
        min_wit_weight = min(min_wit_weight, min(p_c))
        corner_weights_float.append([float(v) for v in p_c])
        c_lo = sum(p_c[j] * cos_wit[j][0] for j in range(5))
        C_min_wit = min(C_min_wit, c_lo)
    if min_wit_weight <= 0 or C_min_wit <= 0:
        raise RuntimeError(f"5-point exact rational witness failed: min_w={min_wit_weight}, C_min={C_min_wit}")
    sig2_upper_frac = Fraction(1, 1) - C_min_wit * C_min_wit

    # 3) Candidate continuous dual vectors from HiGHS LP (M4 <= 8/27 ensures y[2] >= 0) with
    #    cutting-plane refinement so g_pm(x) has negligible inter-grid dip, rounded to exact
    #    rationals / 10^9 and verified purely in exact integer / Fraction arithmetic!
    R1_05_mid = float(Fraction(1, 2) * (R_half_lo + R_half_hi))
    R1_20_mid = float(Fraction(1, 2) * (R_two_lo + R_two_hi))
    w_lp_base = np.unique(np.concatenate([np.linspace(0.0, 20.0, 8001), np.geomspace(20.001, 200.0, 600)]))
    w_cut_chk = np.linspace(0.0, 4.0, 80001)
    u_cut_chk = w_cut_chk ** 2
    cos_cut_chk = np.cos(8.0 * w_cut_chk)
    b_eq = np.array([1.0, 2.0 / 9.0, R1_05_mid, R1_20_mid], dtype=np.float64)
    M4_f = 8.0 / 27.0
    lp_opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}

    def _solve_cand_with_cuts(sgn_cos):
        w_cur = w_lp_base
        y_vec = None
        for _ in range(4):
            u_c = w_cur ** 2
            cs = 1.0 / (1.0 + u_c ** 2)
            A_eq_c = (np.vstack([np.ones_like(u_c), u_c, 1.0 / (u_c + 0.25), 1.0 / (u_c + 4.0)]) / b_eq[:, None]) * cs[None, :]
            A_ub_c = (((u_c ** 2) / M4_f) * cs)[None, :]
            c_c = sgn_cos * np.cos(8.0 * w_cur) * cs
            res_c = linprog(c_c, A_ub=A_ub_c, b_ub=[1.0], A_eq=A_eq_c, b_eq=np.ones(4), bounds=(0.0, None), method="highs", options=lp_opts)
            if not res_c.success:
                raise RuntimeError("HiGHS dual LP failed generating candidate tau=8 dual vectors")
            ye = -res_c.eqlin.marginals / b_eq
            yu = max(0.0, -float(res_c.ineqlin.marginals[0]) / M4_f)
            y_vec = [ye[0], ye[1], yu, ye[2], ye[3]]
            g_chk = y_vec[0] + y_vec[1] * u_cut_chk + y_vec[2] * (u_cut_chk ** 2) + y_vec[3] / (u_cut_chk + 0.25) + y_vec[4] / (u_cut_chk + 4.0) + sgn_cos * cos_cut_chk
            idx_min = np.where((g_chk[1:-1] <= g_chk[:-2]) & (g_chk[1:-1] <= g_chk[2:]) & (g_chk[1:-1] < -1e-9))[0] + 1
            if len(idx_min) == 0:
                break
            w_add = [float(w_cut_chk[i]) for i in idx_min if float(np.min(np.abs(w_cur - w_cut_chk[i]))) > 1e-6]
            if not w_add:
                break
            w_cur = np.unique(np.concatenate([w_cur, np.array(w_add, dtype=np.float64)]))
        return y_vec

    denom_y = 10 ** 9
    yp_int = [int(round(v * denom_y)) for v in _solve_cand_with_cuts(-1.0)]
    ym_int = [int(round(v * denom_y)) for v in _solve_cand_with_cuts(+1.0)]
    yp_int[2] = max(0, yp_int[2])
    ym_int[2] = max(0, ym_int[2])

    def _cos_sin_encl_int(theta_frac, B_sc, n_terms=12):
        t2 = theta_frac * theta_frac
        sc = Fraction(0, 1)
        tc = Fraction(1, 1)
        for k in range(n_terms):
            if k > 0:
                tc = -tc * t2 / ((2 * k - 1) * (2 * k))
            sc += tc
        tc_next = -tc * t2 / ((2 * n_terms - 1) * (2 * n_terms))
        c_lo_f = min(sc, sc + tc_next)
        ss = Fraction(0, 1)
        ts = theta_frac
        for k in range(n_terms):
            if k > 0:
                ts = -ts * t2 / ((2 * k) * (2 * k + 1))
            ss += ts
        ts_next = -ts * t2 / ((2 * n_terms) * (2 * n_terms + 1))
        s_lo_f = min(ss, ss + ts_next)
        return int(c_lo_f * B_sc), int(s_lo_f * B_sc)

    def _verify_dual_pure_int(y_ints, sign_cos, X_tail=4, M_grid=80000):
        # Verify g(x) = sum y_i k_i(x) + sign_cos * cos(8 x) > 0 for ALL x in [0, infinity)
        # purely in exact integer / Fraction arithmetic.
        y = [Fraction(yi, denom_y) for yi in y_ints]
        U0 = Fraction(X_tail * X_tail, 1)
        c0_tail = (y[0] - 1) + min(Fraction(0), y[3] / (U0 + Fraction(1, 4))) + min(Fraction(0), y[4] / (U0 + 4))
        if y[2] < 0:
            raise RuntimeError("Dual y[2] must be >= 0 for tail certification")
        if y[2] > 0:
            u_star = max(U0, -y[1] / (2 * y[2]))
            tail_min = c0_tail + y[1] * u_star + y[2] * u_star * u_star
        else:
            if y[1] < 0:
                raise RuntimeError("Dual y[1] must be >= 0 when y[2] == 0")
            tail_min = c0_tail + y[1] * U0

        h = Fraction(X_tail, M_grid)
        c1_lo, s1_lo = _cos_sin_encl_int(8 * h, B)
        rot_err_int = 8 * M_grid  # rigorous L2 rotation drift bound since 16*M_grid/B << 1
        sy = B // denom_y
        Y0, Y1, Y2, Y3, Y4 = [yi * sy for yi in y_ints]
        D_u = M_grid * M_grid
        D_u2 = D_u * D_u
        X2 = X_tail * X_tail
        X4 = X2 * X2
        ay1, ay2, ay3, ay4 = abs(Y1), abs(Y2), abs(Y3), abs(Y4)
        D8 = 8 * D_u
        e_c = ((2 * ay1 + 64 * B) * X2 + D8 - 1) // D8

        Ck = B
        Sk = 0
        g_lo_prev = 0
        min_margin_int = 10 ** 40
        for k in range(M_grid + 1):
            kk = k * k
            t1 = (Y1 * X2 * kk) // D_u
            t2 = (Y2 * X4 * kk * kk) // D_u2
            t3 = (Y3 * 4 * D_u) // (4 * X2 * kk + D_u)
            t4 = (Y4 * D_u) // (X2 * kk + 4 * D_u)
            gk_lo = Y0 + t1 + t2 + t3 + t4 + sign_cos * Ck - rot_err_int
            if k > 0:
                kp = (k - 1) * (k - 1)
                e_2 = (3 * ay2 * X4 * kk + 2 * D_u2 - 1) // (2 * D_u2)
                num3 = max(abs(12 * X2 * kp - D_u), abs(12 * X2 * kk - D_u))
                den3 = (4 * X2 * kp + D_u) ** 3
                e_3 = (4 * ay3 * X2 * D_u * num3 + den3 - 1) // den3
                num4 = max(abs(6 * X2 * kp - 8 * D_u), abs(6 * X2 * kk - 8 * D_u))
                den4 = 8 * ((X2 * kp + 4 * D_u) ** 3)
                e_4 = (ay4 * X2 * D_u * num4 + den4 - 1) // den4
                margin = min(g_lo_prev, gk_lo) - (e_c + e_2 + e_3 + e_4)
                if margin < min_margin_int:
                    min_margin_int = margin
            g_lo_prev = gk_lo
            if k < M_grid:
                Ck, Sk = (Ck * c1_lo - Sk * s1_lo) // B, (Sk * c1_lo + Ck * s1_lo) // B
        return Fraction(min_margin_int, B), tail_min

    # Measure minimal shift in y_0 so g_pm(x) > 0 everywhere on [0, infinity), then re-verify!
    m_p0, t_p0 = _verify_dual_pure_int(yp_int, -1, X_tail=4, M_grid=80000)
    m_m0, t_m0 = _verify_dual_pure_int(ym_int, +1, X_tail=4, M_grid=20000)
    if min(m_p0, t_p0) <= Fraction(1, 10 ** 8):
        yp_int[0] += int(math.ceil(float(Fraction(1, 10 ** 7) - min(m_p0, t_p0)) * denom_y))
    if min(m_m0, t_m0) <= Fraction(1, 10 ** 8):
        ym_int[0] += int(math.ceil(float(Fraction(1, 10 ** 7) - min(m_m0, t_m0)) * denom_y))
    m_p, t_p = _verify_dual_pure_int(yp_int, -1, X_tail=4, M_grid=80000)
    m_m, t_m = _verify_dual_pure_int(ym_int, +1, X_tail=4, M_grid=20000)
    if not (m_p > 0 and t_p > 0 and m_m > 0 and t_m > 0):
        raise RuntimeError(f"Pure-integer dual verification failed: p=({m_p},{t_p}), m=({m_m},{t_m})")

    def _eval_dual_ub_frac(y_ints):
        y = [Fraction(yi, denom_y) for yi in y_ints]
        r3_term = y[3] * (R_half_hi if y[3] >= 0 else R_half_lo)
        r4_term = y[4] * (R_two_hi if y[4] >= 0 else R_two_lo)
        return y[0] + y[1] * Fraction(2, 9) + y[2] * Fraction(8, 27) + r3_term + r4_term

    U_plus_frac = _eval_dual_ub_frac(yp_int)
    U_minus_frac = _eval_dual_ub_frac(ym_int)
    C_max_dual_frac = max(U_plus_frac, U_minus_frac)
    if C_max_dual_frac <= 0 or C_max_dual_frac >= 1:
        raise RuntimeError(f"Invalid dual C bound: {C_max_dual_frac}")
    sig2_lower_frac = Fraction(1, 1) - C_max_dual_frac * C_max_dual_frac

    # Strictly outward IEEE-754 float64 rounding helper for exact Fraction intervals
    def _outward_box_f64(lo_fr, hi_fr):
        lo_f = float(lo_fr)
        if Fraction(lo_f) > lo_fr:
            lo_f = math.nextafter(lo_f, -math.inf)
        hi_f = float(hi_fr)
        if Fraction(hi_f) < hi_fr:
            hi_f = math.nextafter(hi_f, math.inf)
        return lo_f, hi_f

    R_half_lo_f, R_half_hi_f = _outward_box_f64(R_half_lo, R_half_hi)
    R_two_lo_f, R_two_hi_f = _outward_box_f64(R_two_lo, R_two_hi)
    lb_f, ub_f = _outward_box_f64(sig2_lower_frac, sig2_upper_frac)

    return {
        "simpson_H": H,
        "simpson_panels_per_unit": H,
        "simpson_total_panels": N_s,
        "R1_half_box": [R_half_lo_f, R_half_hi_f],
        "R1_half_box_exact_str": [str(R_half_lo), str(R_half_hi)],
        "R1_half_box_width": float(R_half_hi - R_half_lo),
        "R1_two_box": [R_two_lo_f, R_two_hi_f],
        "R1_two_box_exact_str": [str(R_two_lo), str(R_two_hi)],
        "R1_two_box_width": float(R_two_hi - R_two_lo),
        "witness_nodes_millirad": X_wit_num,
        "witness_min_weight_across_4corners": float(min_wit_weight),
        "witness_corner_weights": corner_weights_float,
        "witness_C_min": float(C_min_wit),
        "dual_denom": denom_y,
        "dual_y_plus_numerators": yp_int,
        "dual_y_minus_numerators": ym_int,
        "dual_plus_grid_margin": float(m_p),
        "dual_plus_tail_min": float(t_p),
        "dual_minus_grid_margin": float(m_m),
        "dual_minus_tail_min": float(t_m),
        "dual_U_plus": float(U_plus_frac),
        "dual_U_minus": float(U_minus_frac),
        "exact_rational_lower_bound": lb_f,
        "exact_rational_upper_bound": ub_f,
        "exact_bracket_width": float(sig2_upper_frac - sig2_lower_frac),
        "bracket_ordered_strictly": (sig2_lower_frac < sig2_upper_frac),
    }


def _exact_rational_resolvent_horizons_proof(H_simp=20000):
    """Pure `fractions.Fraction` + exact integer computer-assisted proofs for BOTH Laplace K=2
    resolvent first-collapse horizons (p_ref(w) = (3/2) exp(-3|w|), M_0=1, M_2=2/9, M_4=8/27):
      1. `exact_rational_R1_horizon` (K=2 + R_1(1)):
         - Pure-integer fixed-point Simpson enclosure of R_1(1) on [0, 20] + certified M_4 & tail.
         - Exact Fraction proof of t_1 t_3 > t_2^2 (non-attainment on {0, h} with runaway-atom inf=0)
           and t_0 t_2 > t_1^2, odd-branch exclusion pi*sqrt(t_0/t_1) > 8.34, and strict bracket
           7.06786990133 < tau_crit(K2 + R_1) < 7.06786990135.
      2. `exact_rational_R1_R2_horizon` (K=2 + R_1(1), R_2(1)):
         - Pure-integer fixed-point Simpson enclosure of R_2(1) on [0, 20] + certified M_4 & tail.
         - Exact affine tilted moments t_0..t_4 for d nu = (1+u)^{-2} d eta, cross-checked vs quad.
         - Exact 4-corner sign change of F_even(s) = s^4 t_4 - 14 s^3 t_3 + 49 s^2 t_2 - 36 s t_1
           at s_lo = 2.81989173137 and s_hi = 2.81989173139, exact Bernstein certification of
           -F_even(s)/s > 0 on all [0, s_lo], strict 4-node even-lattice attainment on {0,1,4,9}
           (all weights > 0.001 over [s_lo, s_hi] and all 4 corners), exact odd-lattice witness
           P_odd(y) = (y - 1/4)(y - 49/4)(y - 81/4) >= 0 on all odd squares with -F_odd(s) > 0
           on all [0, s_hi], and strict bracket 10.5510598221 < tau_crit(K2 + R_{1,2}) < 10.5510598222.
    """
    H = int(H_simp)
    N_s = 20 * H
    B = 10 ** 25

    # 1) Pure-integer fixed-point composite Simpson enclosure of R_1(1) and R_2(1) on [0, 20]
    z = Fraction(3, H)
    term = Fraction(1, 1)
    s_alt = Fraction(0, 1)
    for k in range(10):
        if k > 0:
            term = term * (-z) / k
        s_alt += term
    r_lo = int(s_alt * B)
    r_hi = int((s_alt - term) * B) + 1

    e_lo = B
    e_hi = B
    s1_lo = 0
    s1_hi = 0
    s2_lo = 0
    s2_hi = 0
    HH = H * H
    HH2 = HH * HH
    for k in range(N_s + 1):
        w = 1 if (k == 0 or k == N_s) else (4 if (k & 1) else 2)
        kk = k * k
        d1 = kk + HH
        d2 = d1 * d1
        we_lo = w * e_lo
        we_hi = w * e_hi
        s1_lo += (we_lo * HH) // d1
        s1_hi += (we_hi * HH + d1 - 1) // d1
        s2_lo += (we_lo * HH2) // d2
        s2_hi += (we_hi * HH2 + d2 - 1) // d2
        e_lo = (e_lo * r_lo) // B
        e_hi = (e_hi * r_hi + B - 1) // B

    # Certified global 4th-derivative upper bounds on [0, infinity):
    #   |(d/dw)^j (1 + w^2)^{-1}| <= j!  and  |(d/dw)^j (1 + w^2)^{-2}| <= (j + 1)!
    M4_R1 = 3 * sum(math.comb(4, i) * (3 ** (4 - i)) * math.factorial(i) for i in range(5))
    M4_R2 = 3 * sum(math.comb(4, i) * (3 ** (4 - i)) * math.factorial(i + 1) for i in range(5))
    e_simp_1 = Fraction(M4_R1, 9 * (H ** 4))
    e_simp_2 = Fraction(M4_R2, 9 * (H ** 4))
    tail_bnd = 4 * (Fraction(3, 8) ** 60)

    R1_lo = Fraction(s1_lo, H * B) - e_simp_1
    R1_hi = Fraction(s1_hi, H * B) + e_simp_1 + tail_bnd
    R2_lo = Fraction(s2_lo, H * B) - e_simp_2
    R2_hi = Fraction(s2_hi, H * B) + e_simp_2 + tail_bnd

    # Exact rational pi enclosure via Machin's formula pi/4 = 4 arctan(1/5) - arctan(1/239)
    def _atan_encl_frac(inv_x, n_terms):
        acc = Fraction(0, 1)
        x2 = inv_x * inv_x
        p = inv_x
        for k in range(n_terms):
            acc += Fraction((-1) ** k, (2 * k + 1) * p)
            p *= x2
        nxt = Fraction((-1) ** n_terms, (2 * n_terms + 1) * p)
        return min(acc, acc + nxt), max(acc, acc + nxt)

    a5_lo, a5_hi = _atan_encl_frac(5, 22)
    a239_lo, a239_hi = _atan_encl_frac(239, 8)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)

    def _sqrt_box_frac(q_lo, q_hi, scale=10 ** 20):
        s2 = scale * scale
        lo_int = math.isqrt((q_lo.numerator * s2) // q_lo.denominator)
        hi_int = math.isqrt((q_hi.numerator * s2 + q_hi.denominator - 1) // q_hi.denominator) + 1
        lo_f = Fraction(lo_int, scale)
        hi_f = Fraction(hi_int, scale)
        if not (lo_f * lo_f <= q_lo and hi_f * hi_f >= q_hi):
            raise RuntimeError("Exact rational sqrt enclosure failed verification")
        return lo_f, hi_f

    def _outward_box_f64(lo_fr, hi_fr):
        lo_f = float(lo_fr)
        if Fraction(lo_f) > lo_fr:
            lo_f = math.nextafter(lo_f, -math.inf)
        hi_f = float(hi_fr)
        if Fraction(hi_f) < hi_fr:
            hi_f = math.nextafter(hi_f, math.inf)
        return [lo_f, hi_f]

    # ------------------------------------------------------------------
    # Part A: exact_rational_R1_horizon (K = 2 + R_1(1))
    #   d nu = (1 + u)^{-1} d eta  =>  t_0 = r, t_1 = 1 - r, t_2 = r - 7/9, t_3 = 29/27 - r
    # ------------------------------------------------------------------
    t0_r1_lo, t0_r1_hi = R1_lo, R1_hi
    t1_r1_lo, t1_r1_hi = Fraction(1, 1) - R1_hi, Fraction(1, 1) - R1_lo
    t2_r1_lo, t2_r1_hi = R1_lo - Fraction(7, 9), R1_hi - Fraction(7, 9)
    t3_r1_lo, t3_r1_hi = Fraction(29, 27) - R1_hi, Fraction(29, 27) - R1_lo

    # Strict inequalities certifying runaway-atom inf = 0 & impossibility of finite {0, h} attainment
    t1_t3_minus_t2_sq_lb = t1_r1_lo * t3_r1_lo - t2_r1_hi * t2_r1_hi
    t0_t2_minus_t1_sq_lb = t0_r1_lo * t2_r1_lo - t1_r1_hi * t1_r1_hi

    # Since t_1 / t_2 = (1 - r) / (r - 7/9) is strictly decreasing in r > 7/9:
    s_r1_lo = (Fraction(1, 1) - R1_hi) / (R1_hi - Fraction(7, 9))
    s_r1_hi = (Fraction(1, 1) - R1_lo) / (R1_lo - Fraction(7, 9))
    sq_r1_lo, sq_r1_hi = _sqrt_box_frac(s_r1_lo, s_r1_hi)
    tau_r1_lo = 2 * pi_lo * sq_r1_lo
    tau_r1_hi = 2 * pi_hi * sq_r1_hi

    # Odd-branch exclusion: u >= (pi / tau)^2 on odd lattice => tau >= pi * sqrt(t_0 / t_1)
    sq_odd_lo, _ = _sqrt_box_frac(t0_r1_lo / t1_r1_hi, t0_r1_hi / t1_r1_lo)
    tau_r1_odd_lb = pi_lo * sq_odd_lo

    r1_horizon = {
        "simpson_panels_per_unit": H,
        "simpson_total_panels": N_s,
        "R1_mu1_box": _outward_box_f64(R1_lo, R1_hi),
        "R1_mu1_box_exact_str": [str(R1_lo), str(R1_hi)],
        "R1_mu1_box_width": float(R1_hi - R1_lo),
        "t_boxes": {
            "t0": _outward_box_f64(t0_r1_lo, t0_r1_hi),
            "t1": _outward_box_f64(t1_r1_lo, t1_r1_hi),
            "t2": _outward_box_f64(t2_r1_lo, t2_r1_hi),
            "t3": _outward_box_f64(t3_r1_lo, t3_r1_hi),
        },
        "t1_t3_minus_t2_sq_lower_bound": float(t1_t3_minus_t2_sq_lb),
        "t0_t2_minus_t1_sq_lower_bound": float(t0_t2_minus_t1_sq_lb),
        "runaway_nonattainment_inequalities_certified": (
            t1_t3_minus_t2_sq_lb > 0 and t0_t2_minus_t1_sq_lb > 0
        ),
        "odd_branch_lower_bound": float(tau_r1_odd_lb),
        "odd_branch_excluded": (tau_r1_odd_lb > Fraction(834, 100) and tau_r1_odd_lb > tau_r1_hi),
        "tau_crit_box": _outward_box_f64(tau_r1_lo, tau_r1_hi),
        "tau_crit_box_exact_str": [str(tau_r1_lo), str(tau_r1_hi)],
        "tau_crit_box_width": float(tau_r1_hi - tau_r1_lo),
        "bracket_inside_target_window": (
            tau_r1_lo > Fraction(706786990133, 10 ** 11)
            and tau_r1_hi < Fraction(706786990135, 10 ** 11)
        ),
    }

    # ------------------------------------------------------------------
    # Part B: exact_rational_R1_R2_horizon (K = 2 + R_1(1), R_2(1))
    #   d nu = (1 + u)^{-2} d eta  =>  t_0 = R_2, t_1 = R_1 - R_2,
    #   t_2 = 1 - 2 R_1 + R_2, t_3 = M_2 - 2 t_2 - t_1, t_4 = M_4 - 2 t_3 - t_2
    # ------------------------------------------------------------------
    def _t_vec_r12(r1_v, r2_v):
        t0 = r2_v
        t1 = r1_v - r2_v
        t2 = Fraction(1, 1) - 2 * r1_v + r2_v
        t3 = Fraction(2, 9) - 2 * t2 - t1
        t4 = Fraction(8, 27) - 2 * t3 - t2
        return (t0, t1, t2, t3, t4)

    # Double-check all five exact algebraic identities t_0..t_4 against scipy.integrate.quad
    r1_mid = Fraction(1, 2) * (R1_lo + R1_hi)
    r2_mid = Fraction(1, 2) * (R2_lo + R2_hi)
    t_mid = _t_vec_r12(r1_mid, r2_mid)
    t_quad_max_err = 0.0
    for j_m in range(5):
        tj_q = float(
            quad(
                lambda w, jm=j_m: 3.0 * math.exp(-3.0 * w) * (w ** (2 * jm)) / ((1.0 + w ** 2) ** 2),
                0.0,
                np.inf,
                epsabs=1e-14,
                epsrel=1e-13,
            )[0]
        )
        t_quad_max_err = max(t_quad_max_err, abs(tj_q - float(t_mid[j_m])))

    def _bernstein_deg3_on_ab(c_asc, a_f, b_f):
        L_f = b_f - a_f
        p = [Fraction(0, 1)] * 4
        for k in range(4):
            for r in range(k + 1):
                p[r] += c_asc[k] * math.comb(k, r) * (a_f ** (k - r)) * (L_f ** r)
        return [
            sum(p[r] * Fraction(math.comb(i, r), math.comb(3, r)) for r in range(i + 1))
            for i in range(4)
        ]

    def _certify_cubic_pos_on_ab(c_asc, a_f, b_f, max_depth=12):
        stack = [(a_f, b_f, 0)]
        min_b = None
        while stack:
            x0, x1, dep = stack.pop()
            B_c = _bernstein_deg3_on_ab(c_asc, x0, x1)
            mb = min(B_c)
            if mb > 0:
                min_b = mb if min_b is None else min(min_b, mb)
                continue
            if dep >= max_depth:
                return (False, mb)
            xm = Fraction(1, 2) * (x0 + x1)
            stack.append((xm, x1, dep + 1))
            stack.append((x0, xm, dep + 1))
        return (True, min_b)

    corners = [
        (R1_lo, R2_lo),
        (R1_lo, R2_hi),
        (R1_hi, R2_lo),
        (R1_hi, R2_hi),
    ]
    s_lo = Fraction(281989173137, 10 ** 11)
    s_hi = Fraction(281989173139, 10 ** 11)

    t_corner_vals = [_t_vec_r12(r1_c, r2_c) for r1_c, r2_c in corners]
    t_r12_boxes = {
        f"t{j}": _outward_box_f64(
            min(tv[j] for tv in t_corner_vals),
            max(tv[j] for tv in t_corner_vals),
        )
        for j in range(5)
    }

    fe_lo_vals = []
    fe_hi_vals = []
    pre_even_all_ok = True
    pre_even_min_m = None
    w_node_mins = [None, None, None, None]
    odd_all_ok = True
    odd_min_m = None

    for t0, t1, t2, t3, t4 in t_corner_vals:
        fe_lo = s_lo * (t4 * (s_lo ** 3) - 14 * t3 * (s_lo ** 2) + 49 * t2 * s_lo - 36 * t1)
        fe_hi = s_hi * (t4 * (s_hi ** 3) - 14 * t3 * (s_hi ** 2) + 49 * t2 * s_hi - 36 * t1)
        fe_lo_vals.append(fe_lo)
        fe_hi_vals.append(fe_hi)

        # Certify -F_even(s) / s > 0 for ALL s in [0, s_lo]
        ok_pre, min_pre = _certify_cubic_pos_on_ab([36 * t1, -49 * t2, 14 * t3, -t4], Fraction(0, 1), s_lo)
        if not ok_pre:
            pre_even_all_ok = False
        if min_pre is not None and (pre_even_min_m is None or min_pre < pre_even_min_m):
            pre_even_min_m = min_pre

        # Certify all 4 Lagrange weights nu_0..nu_3 on {0, 1, 4, 9} strictly > 0.001 over ALL s in [s_lo, s_hi]
        c_nu1 = [Fraction(0, 1), Fraction(36, 24) * t1, Fraction(-13, 24) * t2, Fraction(1, 24) * t3]
        c_nu2 = [Fraction(0, 1), Fraction(-9, 60) * t1, Fraction(10, 60) * t2, Fraction(-1, 60) * t3]
        c_nu3 = [Fraction(0, 1), Fraction(4, 360) * t1, Fraction(-5, 360) * t2, Fraction(1, 360) * t3]
        c_nu0 = [
            t0,
            -(c_nu1[1] + c_nu2[1] + c_nu3[1]),
            -(c_nu1[2] + c_nu2[2] + c_nu3[2]),
            -(c_nu1[3] + c_nu2[3] + c_nu3[3]),
        ]
        for idx_w, c_nu in enumerate((c_nu0, c_nu1, c_nu2, c_nu3)):
            w_lb = min(_bernstein_deg3_on_ab(c_nu, s_lo, s_hi))
            if w_node_mins[idx_w] is None or w_lb < w_node_mins[idx_w]:
                w_node_mins[idx_w] = w_lb

        # Certify -F_odd(s) > 0 for ALL s in [0, s_hi] where
        # P_odd(y) = (y - 1/4)(y - 49/4)(y - 81/4) = y^3 - (131/4) y^2 + (4099/16) y - 3969/64
        ok_odd, min_odd = _certify_cubic_pos_on_ab(
            [Fraction(3969, 64) * t0, -Fraction(4099, 16) * t1, Fraction(131, 4) * t2, -t3],
            Fraction(0, 1),
            s_hi,
        )
        if not ok_odd:
            odd_all_ok = False
        if min_odd is not None and (odd_min_m is None or min_odd < odd_min_m):
            odd_min_m = min_odd

    # Verify P_odd((2k + 1)^2 / 4) >= 0 for k = 0..20 (and for all k >= 5, (2k+1)^2 >= 121 > 81 > 49 > 1)
    odd_poly_nonneg = all(
        (Fraction((2 * k + 1) ** 2, 4) - Fraction(1, 4))
        * (Fraction((2 * k + 1) ** 2, 4) - Fraction(49, 4))
        * (Fraction((2 * k + 1) ** 2, 4) - Fraction(81, 4))
        >= 0
        for k in range(21)
    ) and (Fraction(11 * 11, 4) > Fraction(81, 4))

    sq_r12_lo, sq_r12_hi = _sqrt_box_frac(s_lo, s_hi)
    tau_r12_lo = 2 * pi_lo * sq_r12_lo
    tau_r12_hi = 2 * pi_hi * sq_r12_hi
    fe_lo_max = max(fe_lo_vals)
    fe_hi_min = min(fe_hi_vals)
    min_4node_w = min(w_node_mins)

    r12_horizon = {
        "simpson_panels_per_unit": H,
        "simpson_total_panels": N_s,
        "R1_mu1_box": _outward_box_f64(R1_lo, R1_hi),
        "R2_mu1_box": _outward_box_f64(R2_lo, R2_hi),
        "R2_mu1_box_exact_str": [str(R2_lo), str(R2_hi)],
        "R2_mu1_box_width": float(R2_hi - R2_lo),
        "t_j_quad_max_abs_err": float(t_quad_max_err),
        "t_boxes": t_r12_boxes,
        "s_lo_exact_str": str(s_lo),
        "s_hi_exact_str": str(s_hi),
        "F_even_at_s_lo_max_over_4corners": float(fe_lo_max),
        "F_even_at_s_hi_min_over_4corners": float(fe_hi_min),
        "F_even_sign_change_4corners_certified": (fe_lo_max < 0 and fe_hi_min > 0),
        "pre_horizon_even_exclusion_on_0_to_s_lo_certified": (
            pre_even_all_ok and (pre_even_min_m is not None and pre_even_min_m > 0)
        ),
        "pre_horizon_even_min_bernstein_margin": 0.0 if pre_even_min_m is None else float(pre_even_min_m),
        "even_4node_weights_min_over_4corners_and_s_box": [float(w) for w in w_node_mins],
        "even_4node_min_weight": float(min_4node_w),
        "strict_4node_attainment_gt_0.001_certified": (min_4node_w > Fraction(1, 1000)),
        "odd_witness_poly_nonneg_on_all_odd_squares": odd_poly_nonneg,
        "odd_exclusion_on_0_to_s_hi_certified": (
            odd_poly_nonneg and odd_all_ok and (odd_min_m is not None and odd_min_m > 0)
        ),
        "odd_exclusion_min_bernstein_margin": 0.0 if odd_min_m is None else float(odd_min_m),
        "tau_crit_box": _outward_box_f64(tau_r12_lo, tau_r12_hi),
        "tau_crit_box_exact_str": [str(tau_r12_lo), str(tau_r12_hi)],
        "tau_crit_box_width": float(tau_r12_hi - tau_r12_lo),
        "bracket_inside_target_window": (
            tau_r12_lo > Fraction(105510598221, 10 ** 10)
            and tau_r12_hi < Fraction(105510598222, 10 ** 10)
        ),
    }

    return {
        "exact_rational_R1_horizon": r1_horizon,
        "exact_rational_R1_R2_horizon": r12_horizon,
    }


def run_barrier2_pincer_highs():
    # Reference Laplace spectral measure p_ref(w) = (3/2) exp(-3 |w|) on R:
    # Even moments M_{2k} = (2k)! / 3^(2k)
    ref_M = [math.factorial(2 * k) / (3.0 ** (2 * k)) for k in range(7)]

    # (a) K = 1..6 aliasing horizons tau_crit(K) using consistent n_max = 200 (`horizons_K_finite_n200`),
    #     PLUS top-moment-relaxed n <= 80 LP horizons (`horizons_K_top_relaxed_n80`), AND
    #     exact analytic even-lattice polynomial-root verification (`analytic_even_lattice_roots`)
    #     for A = {0,1}, {0,1,4,9}, {0,1,4,9,25,36}.
    n_max_consistent = 200
    horizons_K_finite_n200 = {"K=1": 0.0}
    horizons_K_top_relaxed_n80 = {"K=1": 0.0}
    for K in range(2, 7):
        moms = ref_M[: K + 1]
        lo, hi = 1.0, 25.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if _lattice_feas(mid, moms, parity="even", n_max=n_max_consistent) or _lattice_feas(
                mid, moms, parity="odd", n_max=n_max_consistent
            ):
                hi = mid
            else:
                lo = mid
        horizons_K_finite_n200[f"K={K}"] = float(hi)

        def _min_top_ratio(tau_v, K_v=K):
            best_r = float("inf")
            ns_r = np.arange(81, dtype=np.float64)
            b_r = np.array(ref_M[:K_v], dtype=np.float64)
            for parity_r in ("even", "odd"):
                ws_r = (2.0 * math.pi * ns_r / float(tau_v)) if parity_r == "even" else (math.pi * (2.0 * ns_r + 1.0) / float(tau_v))
                us_r = ws_r ** 2
                A_r = np.vstack([us_r ** j for j in range(K_v)])
                c_r = (us_r ** K_v) / ref_M[K_v]
                res_r = _normalized_highs_feas(A_r, b_r, us_r, c_raw=c_r, deg_scale=max(2, K_v - 1))
                if res_r.success and res_r.status == 0:
                    best_r = min(best_r, float(res_r.fun))
            return best_r

        lo_i, hi_i = 1.0, 25.0
        for _ in range(60):
            mid_i = 0.5 * (lo_i + hi_i)
            if _min_top_ratio(mid_i) <= 1.0:
                hi_i = mid_i
            else:
                lo_i = mid_i
        horizons_K_top_relaxed_n80[f"K={K}"] = float(hi_i)

    # Exact analytic even-lattice polynomial roots:
    # For support A subset {n^2 : n in Z_{>=0}} of size K (K even), q_A(s) = prod_{a in A} (s - a)
    # satisfies q_A(n^2) >= 0 for all n >= 0 and gives exact threshold equation
    #   sum_{r=0}^K c_r M_{2(K-r)} alpha^r = 0,  tau = 2*pi / sqrt(alpha).
    analytic_even_lattice_roots = {}
    for K_a, A_set in [(2, [0, 1]), (4, [0, 1, 4, 9]), (6, [0, 1, 4, 9, 25, 36])]:
        poly_s = np.poly(A_set)  # highest power first: s^K + ...
        coeffs_alpha_asc = [float(poly_s[r]) * ref_M[K_a - r] for r in range(K_a + 1)]
        roots_a = np.roots(coeffs_alpha_asc[::-1])
        pos_roots = sorted([float(rt.real) for rt in roots_a if abs(rt.imag) < 1e-10 and rt.real > 0.0])
        alpha_root = pos_roots[0]
        tau_root = 2.0 * math.pi / math.sqrt(alpha_root)
        V_a = np.vstack([(alpha_root * np.array(A_set, dtype=np.float64)) ** j for j in range(K_a)])
        weights_a = np.linalg.solve(V_a, np.array(ref_M[:K_a], dtype=np.float64))
        # Verify dual polynomial non-negativity q_A(n^2) >= 0 on ALL n in 0..100
        q_vals_lat = np.polyval(poly_s, np.arange(101, dtype=np.float64) ** 2)
        analytic_even_lattice_roots[f"K={K_a}"] = {
            "support_A": A_set,
            "unique_positive_alpha_root": (len(pos_roots) == 1),
            "alpha_root": alpha_root,
            "tau_exact_root": tau_root,
            "lp_top_relaxed_n80_diff": abs(tau_root - horizons_K_top_relaxed_n80[f"K={K_a}"]),
            "interpolation_weights": [float(w) for w in weights_a],
            "min_interpolation_weight": float(np.min(weights_a)),
            "all_weights_positive": bool(np.all(weights_a > 0.0)),
            "dual_poly_nonneg_on_even_lattice": bool(np.min(q_vals_lat) >= -1e-9),
        }

    # Constructive witness verification of K=4 (tau=6.84) & K=6 (tau=8.05) exact finite-support lattice measures
    constructive_witnesses = {}
    for K_w, tau_w in [(4, 6.84), (6, 8.05)]:
        ns_w = np.arange(20, dtype=np.float64)
        us_w = (2.0 * math.pi * ns_w / tau_w) ** 2
        A_w = np.vstack([us_w ** j for j in range(K_w + 1)])
        b_w = np.array(ref_M[: K_w + 1], dtype=np.float64)
        col_w = 1.0 / (1.0 + us_w ** K_w)
        res_w = _normalized_highs_feas(A_w, b_w, us_w, deg_scale=K_w)
        p_w = res_w.x * col_w
        rel_err_w = float(np.max(np.abs((A_w @ p_w - b_w) / b_w)))
        constructive_witnesses[f"K={K_w}_tau={tau_w:.2f}"] = {
            "feasible": bool(res_w.success and res_w.status == 0),
            "max_rel_moment_err": rel_err_w,
            "nnz": int(np.count_nonzero(p_w > 1e-18)),
            "max_lattice_index": int(np.max(np.nonzero(p_w > 1e-18)[0])),
        }
    tau2_exact = math.pi * math.sqrt(3.0)

    # K = 5, L = 1 curve at tau = 3.5, 6.0, 8.0 (both primal upper estimate & dual-certified lower bound!)
    k5_curve = {}
    for tau_v in (3.5, 6.0, 8.0):
        sig2_u, cmin, cmax = _grid_primal_upper_estimate_highs(tau_v, ref_M[:6], w_max=200.0)
        dual_k5 = _certify_sigma1_sq_continuous_dual(tau_v, ref_M[:6], w_max=200.0)
        k5_curve[f"tau={tau_v:.1f}"] = {
            "grid_primal_upper_estimate": sig2_u,
            "certified_continuous_lower_bound": dual_k5["certified_continuous_lower_bound"],
            "dual_tail_valid": dual_k5["tail_analytically_valid"],
            "C_min": cmin,
            "C_max": cmax,
        }

    # (b) Corrected sample barrier L_crit(K) = K:
    # Explicit runaway-atom zero-error construction for K=2, L=2 and K=3, L=3 across tau in {1, 2, 3}:
    # - K=2, L=2: w_1 at u_1 > 0 + runaway atom u_r = Lambda^2 matching (M0, M2, M4) identically.
    #   Exact solution: u_1 = (M2*u_r - M4)/(M0*u_r - M2), w_r = (M4 - M2*u_1)/(u_r*(u_r - u_1)), w_1 = M0 - w_r!
    #   Then for O(tau) - 2 cos(sqrt(u_1) tau) O(0) + O(-tau): error = w_r * (2 cos(sqrt(u_r) tau) - 2 cos(sqrt(u_1) tau))^2 <= 16 w_r -> 0!
    u_run = 1e8
    M0, M2, M4, M6 = ref_M[:4]
    u1_k2 = (M2 * u_run - M4) / (M0 * u_run - M2)
    wr_k2 = (M4 - M2 * u1_k2) / (u_run * (u_run - u1_k2))
    w1_k2 = M0 - wr_k2
    k2_l2_mom_err = max(
        abs((w1_k2 + wr_k2) - M0),
        abs((w1_k2 * u1_k2 + wr_k2 * u_run) - M2),
        abs((w1_k2 * (u1_k2 ** 2) + wr_k2 * (u_run ** 2)) - M4),
    )
    k2_l2_sig2 = {}
    for tau_v in (1.0, 2.0, 3.0):
        a0 = 2.0 * math.cos(math.sqrt(u1_k2) * tau_v)
        # Error of predictor a0 * O(0) - O(-tau) on 2-atom measure {u1_k2, u_run}
        err = wr_k2 * ((2.0 * math.cos(math.sqrt(u_run) * tau_v) - a0) ** 2)
        k2_l2_sig2[f"tau={tau_v:.1f}"] = float(err)

    # - K=3, L=3: atom at u_0 = 0 + atom at u_1 > 0 + runaway atom u_r = 1e6 matching (M0, M2, M4, M6) identically!
    #   From M2, M4, M6 (u_0 = 0 contributes 0 to u, u^2, u^3):
    #   u_1 = (M4*u_r - M6)/(M2*u_r - M4), w_r = (M6 - M4*u_1)/(u_r^2*(u_r - u_1)), w_1 = (M2 - w_r*u_r)/u_1, w_0 = M0 - w_1 - w_r!
    u_run3 = 1e5
    u1_k3 = (M4 * u_run3 - M6) / (M2 * u_run3 - M4)
    wr_k3 = (M6 - M4 * u1_k3) / ((u_run3 ** 2) * (u_run3 - u1_k3))
    w1_k3 = (M2 - wr_k3 * u_run3) / u1_k3
    w0_k3 = M0 - w1_k3 - wr_k3
    k3_l3_mom_err = max(
        abs((w0_k3 + w1_k3 + wr_k3) - M0),
        abs((w1_k3 * u1_k3 + wr_k3 * u_run3) - M2),
        abs((w1_k3 * (u1_k3 ** 2) + wr_k3 * (u_run3 ** 2)) - M4),
        abs((w1_k3 * (u1_k3 ** 3) + wr_k3 * (u_run3 ** 3)) - M6),
    )
    k3_l3_sig2 = {}
    for tau_v in (1.0, 2.0, 3.0):
        # Exact 3-term predictor annihilating {0, +sqrt(u1_k3), -sqrt(u1_k3)}:
        # P(z) = (z - 1)(z^2 - 2 c1 z + 1) = z^3 - (1 + 2 c1) z^2 + (1 + 2 c1) z - 1
        c1 = math.cos(math.sqrt(u1_k3) * tau_v)
        # Value on u_run3: |e^{i 3 th} - (1+2c1) e^{i 2 th} + (1+2c1) e^{i th} - 1|^2
        z_r = complex(math.cos(math.sqrt(u_run3) * tau_v), math.sin(math.sqrt(u_run3) * tau_v))
        p_r = (z_r - 1.0) * (z_r ** 2 - 2.0 * c1 * z_r + 1.0)
        err = wr_k3 * (abs(p_r) ** 2)
        k3_l3_sig2[f"tau={tau_v:.1f}"] = float(err)

    # - Contrast: K=3, L=2 at tau = 1.0, 2.0 (CONTINUOUS HALF-LINE CERTIFIED lower bound over ALL (a0, a1) in R^2!)
    #   Uses exact identity sigma_2^2(c1, c2) = (1 - c1^2) - (c2 - c1^2)^2 / (1 - c1^2) on the 2D convex
    #   moment region C = {(C(tau), C(2*tau)) : int u^k dmu = M_{2k} (k=0,1,2), int u^3 dmu <= M_6}.
    #   Both the outer [c1_lo, c1_hi] bracket and all 40 slab dual polynomials are rigorously certified
    #   over the ENTIRE continuous half-line w in [0, infinity) via exact 1st/2nd-derivative subinterval
    #   bounds on [0, 2000] (52,000 subintervals) plus an explicit analytic positivity bound on [2000, inf).
    w_k3l2 = np.unique(np.concatenate([
        np.linspace(0.0, 20.0, 2001),
        np.geomspace(20.0, 200.0, 400),
        np.geomspace(200.0, 5000.0, 150),
    ]))
    u_k3l2 = w_k3l2 ** 2
    col_s3 = 1.0 / (1.0 + (u_k3l2 ** 3) / M6)
    A_eq3 = (np.vstack([np.ones_like(u_k3l2), u_k3l2, u_k3l2 ** 2]) / np.array([M0, M2, M4])[:, None]) * col_s3[None, :]
    A_ub3 = ((u_k3l2 ** 3) / M6 * col_s3)[None, :]

    # Continuous certification mesh: 40,000 subintervals on [0, 20] + 10,000 on [20, 200] + 2,000 on [200, 2000]
    w_fine = np.concatenate([
        np.linspace(0.0, 20.0, 40001),
        np.linspace(20.0, 200.0, 10001)[1:],
        np.geomspace(200.0, 2000.0, 2001)[1:],
    ])
    dx_fine = np.diff(w_fine)
    x0_f = w_fine[:-1]
    x1_f = w_fine[1:]
    s_fine = 1.0 / (1.0 + (w_fine ** 6) / M6)
    s_x0 = s_fine[:-1]
    sp_max_f = (6.0 * (x1_f ** 5) / M6) * (s_x0 ** 2)
    spp_max_f = (6.0 * (x1_f ** 4) / M6) * (s_x0 ** 3) * (5.0 + 7.0 * (x1_f ** 6) / M6)
    W_tail = float(w_fine[-1])
    sW_tail = 1.0 / (1.0 + (W_tail ** 6) / M6)

    def _certify_dual_halfline(y_eq, y_ub_raw, b1, b2, tau_v, cos1_f, cos2_f):
        """Rigorously bound inf_{w in [0, inf)} g(w) where g(w) = h(w) / (1 + w^6 / M6),
        returning (eps_cont >= 0, tail_analytically_nonneg) such that g(w) >= -eps_cont for ALL w >= 0."""
        y_ub = min(0.0, float(y_ub_raw))
        a0 = -float(y_eq[0]) / M0
        a2 = -float(y_eq[1]) / M2
        a4 = -float(y_eq[2]) / M4
        a6 = -y_ub / M6  # strictly >= 0

        r_fine = a0 + a2 * (w_fine ** 2) + a4 * (w_fine ** 4) + b1 * cos1_f + b2 * cos2_f
        g_fine = a6 * M6 + s_fine * (r_fine - a6 * M6)

        # Exact analytic 1st- and 2nd-derivative upper bounds on each subinterval [x0_f, x1_f]
        rm_max = abs(a0 - a6 * M6) + abs(a2) * (x1_f ** 2) + abs(a4) * (x1_f ** 4) + abs(b1) + abs(b2)
        rp_max = 2.0 * abs(a2) * x1_f + 4.0 * abs(a4) * (x1_f ** 3) + (abs(b1) + 2.0 * abs(b2)) * tau_v
        rpp_max = 2.0 * abs(a2) + 12.0 * abs(a4) * (x1_f ** 2) + (abs(b1) + 4.0 * abs(b2)) * (tau_v ** 2)
        L1 = s_x0 * rp_max + sp_max_f * rm_max
        L2 = s_x0 * rpp_max + 2.0 * sp_max_f * rp_max + spp_max_f * rm_max
        # Rigorous MVT (0.5 L1 dx) and Peano/Rolle linear-chord ((1/8) L2 dx^2) error envelope
        # plus explicit IEEE-754 float64 evaluation roundoff buffer
        fp_buf = 32.0 * np.finfo(np.float64).eps * (abs(a6 * M6) + rm_max * s_x0 + 1.0)
        err_seg = np.minimum(0.5 * L1 * dx_fine, 0.125 * L2 * (dx_fine ** 2)) + fp_buf
        min_on_0_W = float(np.min(np.minimum(g_fine[:-1], g_fine[1:]) - err_seg))

        # Exact analytic lower bound proving h(w) >= 0 (hence g(w) >= 0) for ALL w >= W_tail
        c_const = a0 - abs(b1) - abs(b2)
        h6_lb = (
            a6
            - max(0.0, -a4) / (W_tail ** 2)
            - max(0.0, -a2) / (W_tail ** 4)
            - max(0.0, -c_const) / (W_tail ** 6)
        )
        h4_lb = a4 - max(0.0, -a2) / (W_tail ** 2) - max(0.0, -c_const) / (W_tail ** 4)
        tail_pos = (h6_lb >= 0.0) or (a6 >= 0.0 and h4_lb >= 0.0)
        if tail_pos:
            tail_g_lb = 0.0
        else:
            tail_g_lb = (
                a6 * M6 * (1.0 - sW_tail)
                + min(0.0, a4) * (W_tail ** 4) * sW_tail
                + min(0.0, a2) * (W_tail ** 2) * sW_tail
                + min(0.0, c_const) * sW_tail
            )
        eps_cont = max(0.0, -min(min_on_0_W, tail_g_lb))
        return float(eps_cont), tail_pos

    def _certify_k3_l2_global_tau(tau_v):
        c1_vec = np.cos(w_k3l2 * tau_v)
        c2_vec = np.cos(2.0 * w_k3l2 * tau_v)
        cos1_f = np.cos(w_fine * tau_v)
        cos2_f = np.cos(2.0 * w_fine * tau_v)
        lp_opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}
        r_lo = linprog(c1_vec * col_s3, A_ub=A_ub3, b_ub=[1.0], A_eq=A_eq3, b_eq=np.ones(3), bounds=(0.0, None), method="highs", options=lp_opts)
        r_hi = linprog(-c1_vec * col_s3, A_ub=A_ub3, b_ub=[1.0], A_eq=A_eq3, b_eq=np.ones(3), bounds=(0.0, None), method="highs", options=lp_opts)
        if not (r_lo.success and r_hi.success):
            raise RuntimeError(f"HiGHS failed bounding c1 for K=3, L=2 at tau={tau_v}")
        c1_lo_raw, c1_hi_raw = float(r_lo.fun), float(-r_hi.fun)

        # Continuously certify outer [c1_lo, c1_hi] bracket over ALL w in [0, inf) and widen before slab split!
        y_ub_c1_lo = min(0.0, float(r_lo.ineqlin.marginals[0]))
        y_ub_c1_hi = min(0.0, float(r_hi.ineqlin.marginals[0]))
        eps_c1_lo, tail_c1_lo = _certify_dual_halfline(r_lo.eqlin.marginals, y_ub_c1_lo, 1.0, 0.0, tau_v, cos1_f, cos2_f)
        eps_c1_hi, tail_c1_hi = _certify_dual_halfline(r_hi.eqlin.marginals, y_ub_c1_hi, -1.0, 0.0, tau_v, cos1_f, cos2_f)
        c1_lo = float(np.sum(r_lo.eqlin.marginals) + y_ub_c1_lo) - 2.0 * eps_c1_lo
        c1_hi = -(float(np.sum(r_hi.eqlin.marginals) + y_ub_c1_hi) - 2.0 * eps_c1_hi)

        A_eq_c1 = np.vstack([A_eq3, (c1_vec * col_s3)[None, :]])
        edges = np.linspace(c1_lo, c1_hi, 41)
        raw_lp_lb = float("inf")
        certified_lb = float("inf")
        primal_best = float("inf")
        best_a = [0.0, 0.0]
        max_dual_viol = max(eps_c1_lo, eps_c1_hi)
        tail_invalid_count = (0 if tail_c1_lo else 1) + (0 if tail_c1_hi else 1)

        for idx_s in range(len(edges) - 1):
            u_s, v_s = float(edges[idx_s]), float(edges[idx_s + 1])
            m_s = 0.5 * (u_s + v_s)
            m_q = min(max(m_s, c1_lo_raw + 1e-7), c1_hi_raw - 1e-7)
            b_eq_q = np.array([1.0, 1.0, 1.0, m_q])
            r2_lo = linprog(c2_vec * col_s3, A_ub=A_ub3, b_ub=[1.0], A_eq=A_eq_c1, b_eq=b_eq_q, bounds=(0.0, None), method="highs", options=lp_opts)
            r2_hi = linprog(-c2_vec * col_s3, A_ub=A_ub3, b_ub=[1.0], A_eq=A_eq_c1, b_eq=b_eq_q, bounds=(0.0, None), method="highs", options=lp_opts)
            if not (r2_lo.success and r2_hi.success):
                raise RuntimeError(f"HiGHS failed on K=3, L=2 slab {idx_s} at tau={tau_v}")

            y_eq_lo = r2_lo.eqlin.marginals
            y_ub_lo = min(0.0, float(r2_lo.ineqlin.marginals[0]))
            y_eq_hi = r2_hi.eqlin.marginals
            y_ub_hi = min(0.0, float(r2_hi.ineqlin.marginals[0]))

            eps_lo, tail_lo_ok = _certify_dual_halfline(y_eq_lo, y_ub_lo, -float(y_eq_lo[3]), 1.0, tau_v, cos1_f, cos2_f)
            eps_hi, tail_hi_ok = _certify_dual_halfline(y_eq_hi, y_ub_hi, -float(y_eq_hi[3]), -1.0, tau_v, cos1_f, cos2_f)
            max_dual_viol = max(max_dual_viol, eps_lo, eps_hi)
            if not (tail_lo_ok and tail_hi_ok):
                tail_invalid_count += 1

            c2_lo_raw = float(np.dot(b_eq_q, y_eq_lo) + y_ub_lo)
            c2_hi_raw = -float(np.dot(b_eq_q, y_eq_hi) + y_ub_hi)
            # Since int (1 + w^6/M6) dmu <= M0 + 1 = 2, subtracting 2 * eps_cont gives exact weak duality on [0, inf)
            c2_lo_cert = c2_lo_raw - 2.0 * eps_lo
            c2_hi_cert = c2_hi_raw + 2.0 * eps_hi

            for c2_p in (float(r2_lo.fun), float(-r2_hi.fun)):
                s2_p = (1.0 - c2_p) * (1.0 + c2_p - 2.0 * m_q * m_q) / (1.0 - m_q * m_q)
                if s2_p < primal_best:
                    primal_best = s2_p
                    best_a = [
                        float(m_q * (1.0 - c2_p) / (1.0 - m_q * m_q)),
                        float((c2_p - m_q * m_q) / (1.0 - m_q * m_q)),
                    ]

            slope_lo = float(y_eq_lo[3])
            slope_hi = float(-y_eq_hi[3])

            def _slab_min_sigma2(c2l, c2h):
                pts_hi = [u_s, v_s]
                if u_s < 0.5 * slope_hi < v_s:
                    pts_hi.append(0.5 * slope_hi)
                d_hi = max((c2h + slope_hi * (x - m_q)) - x * x for x in pts_hi)
                d_lo = max(x * x - (c2l + slope_lo * (x - m_q)) for x in (u_s, v_s))
                delta_s = max(0.0, d_hi, d_lo)
                alpha_s = 1.0 - max(abs(u_s), abs(v_s)) ** 2
                if alpha_s <= 0.0:
                    raise RuntimeError(f"Non-positive slab denominator alpha_s={alpha_s} on [{u_s}, {v_s}]")
                return alpha_s - (delta_s ** 2) / alpha_s

            raw_lp_lb = min(raw_lp_lb, _slab_min_sigma2(c2_lo_raw, c2_hi_raw))
            certified_lb = min(certified_lb, _slab_min_sigma2(c2_lo_cert, c2_hi_cert))

        return {
            "raw_lp_lb": float(raw_lp_lb),
            "continuous_safety_margin": float(raw_lp_lb - certified_lb),
            "certified_continuous_lower_bound": float(certified_lb),
            "sigma2_sq_lower_bound": float(certified_lb),
            "primal_achievable_min": float(primal_best),
            "c1_interval_raw": [c1_lo_raw, c1_hi_raw],
            "c1_interval": [c1_lo, c1_hi],
            "outer_c1_continuous_eps": [eps_c1_lo, eps_c1_hi],
            "opt_predictor_a0_a1": best_a,
            "max_dual_violation": float(max_dual_viol),
            "all_slabs_tail_valid": (tail_invalid_count == 0),
            "n_slabs": 40,
            "continuous_tail_cutoff": W_tail,
        }

    k3_l2_pos = {}
    for tau_v in (1.0, 2.0):
        k3_l2_pos[f"tau={tau_v:.1f}"] = _certify_k3_l2_global_tau(tau_v)

    # (c) Exact K=2, L=1 revival taxonomy (kappa = 25/16, 8/3, 25/9, 4)
    # Use M0 = 1, M2 = 1, M4 = kappa.
    # Odd lattice gap: m1 in (m_odd_lo, m_odd_hi) = ((5 - sqrt(25 - 9*kappa))/(4*kappa), (5 + sqrt(25 - 9*kappa))/(4*kappa))
    # Even lattice onset: m1_even = 1 / kappa (tau = 2 pi sqrt(m1)).
    # Revival window exists iff m_odd_lo < 1 / kappa <=> kappa < 8/3!
    # Every reported revival lower bound is genuinely continuous-dual certified on [0, infinity)!
    revival_cases = {}
    for label, kap in [("kappa=2.0", 2.0), ("kappa=2.6", 2.6), ("kappa=2.6660", 2.6660), ("kappa=8/3", 8.0 / 3.0)]:
        moms_k = [1.0, 1.0, kap]
        m_odd_lo = (5.0 - math.sqrt(max(0.0, 25.0 - 9.0 * kap))) / (4.0 * kap)
        m_even_on = 1.0 / kap
        tau_first_col = 2.0 * math.pi * math.sqrt(0.5 * (0.25 + min(m_odd_lo, m_even_on)))
        m_mid = 0.5 * (m_odd_lo + m_even_on)
        tau_rev_mid = 2.0 * math.pi * math.sqrt(m_mid)
        tau_post_even = 2.0 * math.pi * math.sqrt(m_even_on + 0.05)

        sig_first, _, _ = _grid_primal_upper_estimate_highs(tau_first_col, moms_k, w_max=100.0)
        sig_mid, _, _ = _grid_primal_upper_estimate_highs(tau_rev_mid, moms_k, w_max=100.0)
        dual_mid = _certify_sigma1_sq_continuous_dual(tau_rev_mid, moms_k, w_max=100.0)
        sig_post, _, _ = _grid_primal_upper_estimate_highs(tau_post_even, moms_k, w_max=100.0)
        scan_taus = np.linspace(math.pi + 0.01, 2.0 * math.pi * math.sqrt(m_even_on) + 0.2, 15)
        scan_max_sig2 = float(max(_grid_primal_upper_estimate_highs(float(t), moms_k, w_max=100.0)[0] for t in scan_taus))
        revival_cases[label] = {
            "kappa": kap,
            "m_odd_lo": m_odd_lo,
            "m_even_onset": m_even_on,
            "revival_window_m1_width": max(0.0, m_even_on - m_odd_lo),
            "tau_first_collapse": tau_first_col,
            "grid_primal_upper_estimate_first_collapse": sig_first,
            "tau_revival_mid": tau_rev_mid,
            "grid_primal_upper_estimate_revival_mid": sig_mid,
            "certified_continuous_lower_bound_revival_mid": dual_mid["certified_continuous_lower_bound"],
            "dual_revival_max_violation": dual_mid["max_dual_violation"],
            "dual_revival_tail_valid": dual_mid["tail_analytically_valid"],
            "grid_primal_upper_estimate_post_even": sig_post,
            "grid_primal_upper_estimate_max_post_pi_scan": scan_max_sig2,
        }

    # (d) Laplace K=2 resolvent horizon extension (mu = 1.0: raw -> +R1 -> +R1,R2), consistent n_max = 200
    R1_mu1 = float(quad(lambda w: 3.0 * math.exp(-3.0 * w) / (w ** 2 + 1.0), 0.0, np.inf, epsabs=1e-14, epsrel=1e-13)[0])
    R2_mu1 = float(quad(lambda w: 3.0 * math.exp(-3.0 * w) / ((w ** 2 + 1.0) ** 2), 0.0, np.inf, epsabs=1e-14, epsrel=1e-13)[0])
    res_horizons = {}
    for label, ek, er in [
        ("Raw_K2", None, None),
        ("Raw_K2_plus_R1", [lambda w, u: 1.0 / (u + 1.0)], [R1_mu1]),
        ("Raw_K2_plus_R1_R2", [lambda w, u: 1.0 / (u + 1.0), lambda w, u: 1.0 / ((u + 1.0) ** 2)], [R1_mu1, R2_mu1]),
    ]:
        lo, hi = 1.0, 25.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if _lattice_feas(mid, ref_M[:3], parity="even", extra_kernels=ek, extra_rhs=er, n_max=n_max_consistent) or _lattice_feas(
                mid, ref_M[:3], parity="odd", extra_kernels=ek, extra_rhs=er, n_max=n_max_consistent
            ):
                hi = mid
            else:
                lo = mid
        res_horizons[label] = float(hi)

    # (e) FixedSK(4) collapse at tau = 8.0 vs Raw(K=2)+Res(2) (mu in {0.5, 2.0})
    #     with pure-Fraction computer-assisted two-sided proof!
    ts_fixed = [0.5, 1.0, 1.5, 2.0]
    ns_f = np.arange(160, dtype=np.float64)
    ws_f = 2.0 * math.pi * ns_f / 8.0
    Af = np.vstack([np.ones_like(ws_f)] + [np.cos(ws_f * t) for t in ts_fixed])
    bf = np.array([1.0] + [9.0 / (9.0 + t ** 2) for t in ts_fixed])
    res_fixed = linprog(np.zeros(len(ws_f)), A_eq=Af, b_eq=bf, bounds=(0.0, None), method="highs")

    w_fsk = np.unique(np.concatenate([
        np.linspace(0.0, 20.0, 2001),
        ws_f,
        (math.pi / 8.0) * (2.0 * np.arange(160, dtype=np.float64) + 1.0),
    ]))
    A_fsk = np.vstack([np.ones_like(w_fsk)] + [np.cos(w_fsk * t) for t in ts_fixed])
    c_fsk8 = np.cos(w_fsk * 8.0)
    r_fsk_max = linprog(-c_fsk8, A_eq=A_fsk, b_eq=bf, bounds=(0.0, None), method="highs")
    r_fsk_min = linprog(c_fsk8, A_eq=A_fsk, b_eq=bf, bounds=(0.0, None), method="highs")
    if not (r_fsk_max.success and r_fsk_min.success):
        raise RuntimeError("HiGHS LP failed computing FixedSK(4) sigma_1^2 at tau=8.0")
    fixedsk4_tau8_sigma1_sq = max(0.0, 1.0 - max(abs(float(-r_fsk_max.fun)), abs(float(r_fsk_min.fun))) ** 2)

    R1_mu05 = float(quad(lambda w: 3.0 * math.exp(-3.0 * w) / (w ** 2 + 0.25), 0.0, np.inf, epsabs=1e-14, epsrel=1e-13)[0])
    R1_mu20 = float(quad(lambda w: 3.0 * math.exp(-3.0 * w) / (w ** 2 + 4.0), 0.0, np.inf, epsabs=1e-14, epsrel=1e-13)[0])
    sig2_raw_res2_upper_est, cmin_rr, cmax_rr = _grid_primal_upper_estimate_highs(
        8.0,
        ref_M[:3],
        extra_kernels=[lambda w, u: 1.0 / (u + 0.25), lambda w, u: 1.0 / (u + 4.0)],
        extra_rhs=[R1_mu05, R1_mu20],
        w_max=200.0,
    )
    tau8_exact_bracket = _exact_rational_tau8_two_sided_proof(H_simp=50000)
    res_exact_proofs = _exact_rational_resolvent_horizons_proof(H_simp=20000)

    return {
        "n_max_used": n_max_consistent,
        "horizons_K_finite_n200": horizons_K_finite_n200,
        "horizons_K_top_relaxed_n80": horizons_K_top_relaxed_n80,
        "analytic_even_lattice_roots": analytic_even_lattice_roots,
        "constructive_lattice_witnesses": constructive_witnesses,
        "tau2_exact_pi_sqrt3": tau2_exact,
        "tau2_exact_err": abs(horizons_K_finite_n200["K=2"] - tau2_exact),
        "K5_L1_curve": k5_curve,
        "sample_barrier_L_crit_equals_K": {
            "K2_L2_moment_err": k2_l2_mom_err,
            "K2_L2_sigma2_sq": k2_l2_sig2,
            "K3_L3_moment_err": k3_l3_mom_err,
            "K3_L3_sigma3_sq": k3_l3_sig2,
            "K3_L2_positive_lower_bounds": k3_l2_pos,
        },
        "revival_taxonomy_K2_L1": {
            "exact_rational_thresholds": {
                "even_chord_gap": 25.0 / 16.0,
                "revival_extinction": 8.0 / 3.0,
                "odd_chord_gap": 25.0 / 9.0,
                "even_odd_onset_cross": 4.0,
            },
            "cases": revival_cases,
        },
        "resolvent_horizon_extension": res_horizons,
        "exact_rational_R1_horizon": res_exact_proofs["exact_rational_R1_horizon"],
        "exact_rational_R1_R2_horizon": res_exact_proofs["exact_rational_R1_R2_horizon"],
        "fixedsk4_vs_raw_res2_tau8": {
            "fixedsk4_times": ts_fixed,
            "fixedsk4_collapses_on_tau8_lattice": bool(res_fixed.success and res_fixed.status == 0),
            "fixedsk4_tau8_grid_primal_upper_estimate": float(fixedsk4_tau8_sigma1_sq),
            "raw_k2_res2_tau8_grid_primal_upper_estimate": sig2_raw_res2_upper_est,
            "raw_k2_res2_tau8_C_interval": [cmin_rr, cmax_rr],
            "tau8_exact_rational_bracket": tau8_exact_bracket,
        },
    }


# ---------------------------------------------------------------------------
# 3. Obstruction IV: Growing Power-Law UV Dominance & G_E / R_3 Bypass
# ---------------------------------------------------------------------------

def run_barrier4_uv_dominance():
    Lam = 200.0
    beta = 1.0
    w_ir = 5.0    # IR window: [0, 5 T]
    w_uv = 40.0   # Mid window: [5 T, 40 T]; UV tail: [40 T, inf)
    # 32-point Gauss-Legendre nodes/weights for smooth half-period integration of |cos(w)|
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    out = {}
    for label, nu in [("nu=7/5", 1.4), ("nu=2.0", 2.0)]:
        def _G(w):
            return ((w ** 2 + 1.0) ** (nu - 0.5)) * math.exp(-w / Lam)

        def _G_vec(w_arr):
            return ((w_arr ** 2 + 1.0) ** (nu - 0.5)) * np.exp(-w_arr / Lam)

        def _three_window_shares(kern):
            i_ir = float(quad(lambda w: kern(w) * _G(w), 0.0, w_ir, epsabs=1e-14, epsrel=1e-12, limit=200)[0])
            i_mid = float(quad(lambda w: kern(w) * _G(w), w_ir, w_uv, epsabs=1e-14, epsrel=1e-12, limit=200)[0])
            i_uv = float(quad(lambda w: kern(w) * _G(w), w_uv, np.inf, epsabs=1e-14, epsrel=1e-12, limit=200)[0])
            tot = i_ir + i_mid + i_uv
            return {
                "ir_0_5T": i_ir / tot,
                "mid_5T_40T": i_mid / tot,
                "uv_40T_inf": i_uv / tot,
                "total_integral": tot,
            }

        def _abs_cos_window_int(a_lo, b_hi):
            # Split [a_lo, b_hi] at exact zeros (k + 0.5) * pi of cos(w) and integrate smoothly via 32-pt GL
            k_min = int(math.ceil(a_lo / math.pi - 0.5))
            k_max = int(math.floor(b_hi / math.pi - 0.5))
            pts = [a_lo] + [(k + 0.5) * math.pi for k in range(k_min, k_max + 1) if a_lo < (k + 0.5) * math.pi < b_hi] + [b_hi]
            edges_a = np.array(pts[:-1], dtype=np.float64)
            edges_b = np.array(pts[1:], dtype=np.float64)
            mids = 0.5 * (edges_a + edges_b)[:, None]
            hals = 0.5 * (edges_b - edges_a)[:, None]
            w_eval = mids + hals * gl_x[None, :]
            vals = np.abs(np.cos(w_eval)) * _G_vec(w_eval)
            return float(np.sum(hals[:, 0] * (vals @ gl_w)))

        sh_M0 = _three_window_shares(lambda w: 1.0)
        sh_M2 = _three_window_shares(lambda w: w ** 2)
        sh_M4 = _three_window_shares(lambda w: w ** 4)
        sh_GE = _three_window_shares(lambda w: 1.0 / math.cosh(0.5 * beta * w) if 0.5 * beta * w < 500.0 else 0.0)
        sh_R3_1 = _three_window_shares(lambda w: 1.0 / ((w ** 2 + 1.0) ** 3))
        sh_R3_20 = _three_window_shares(lambda w: 1.0 / ((w ** 2 + 400.0) ** 3))

        # Absolute-weight oscillatory real-time kernel |cos(w t)| at t = 1 (tail cut at w = 8000 where exp(-40) ~ 4e-18)
        ac_ir = _abs_cos_window_int(0.0, w_ir)
        ac_mid = _abs_cos_window_int(w_ir, w_uv)
        ac_uv = _abs_cos_window_int(w_uv, 8000.0)
        ac_tot = ac_ir + ac_mid + ac_uv
        sh_abs_cos = {
            "ir_0_5T": ac_ir / ac_tot,
            "mid_5T_40T": ac_mid / ac_tot,
            "uv_40T_inf": ac_uv / ac_tot,
            "total_integral": ac_tot,
        }

        out[label] = {
            "nu": nu,
            "Lambda_UV": Lam,
            "w_ir": w_ir,
            "w_uv": w_uv,
            "M0_ir_fraction": sh_M0["ir_0_5T"],
            "M0_uv40_fraction": sh_M0["uv_40T_inf"],
            "M2_ir_fraction": sh_M2["ir_0_5T"],
            "GE_halfbeta_uv40_contamination": sh_GE["uv_40T_inf"],
            "R3_ir_fraction": sh_R3_1["ir_0_5T"],
            "window_decomposed_shares": {
                "M0": sh_M0,
                "M2": sh_M2,
                "M4": sh_M4,
                "G_E_halfbeta_sech": sh_GE,
                "R3_mu1": sh_R3_1,
                "R3_mu20": sh_R3_20,
                "abs_cos_t1": sh_abs_cos,
            },
        }
    return out


# ---------------------------------------------------------------------------
# 4. Thm 1 Outer Function & Thm 5 Nested Two-Observer Patching (45-digit mpmath)
# ---------------------------------------------------------------------------

def _wightman_45dps(model, tau_mp):
    """Exact 45-digit Wightman 2-point function W(tau) = int_{-inf}^inf e^{i w tau} S(w) dw
    at beta = 2.0 following Definition 2 verbatim:
        S(w) = (2 / (1 + e^{-beta w})) G_sym(w) = (1 + tanh(w)) G_sym(w),
    so W_{PowerLaw}(0) = pi / 2 and W_{Exp}(0) = 2 / 0.8 = 2.5.
    """
    tau = mp.mpf(tau_mp)
    sgn = mp.mpf(1) if tau >= 0 else mp.mpf(-1)
    t_abs = abs(tau)
    if model == "PowerLaw_w^-4":
        re_val = (mp.pi / 2) * (1 + t_abs) * mp.exp(-t_abs)
        if t_abs == 0:
            im_val = mp.mpf(0)
        else:
            # Exact residue series in upper half-plane (converges to < 1e-48 by n = 350 even at t_abs = 0.125!)
            n_terms = int(max(120, math.ceil(120.0 / (math.pi * float(t_abs)) + 40)))
            pole_i = -(mp.exp(-t_abs) / 4) * (1 / (mp.cos(1) ** 2) - (1 + t_abs) * mp.tan(1))
            s_res = mp.mpf(0)
            for n in range(n_terms):
                a_n = mp.pi * (n + mp.mpf("0.5"))
                s_res += mp.exp(-a_n * t_abs) / ((1 - a_n ** 2) ** 2)
            im_val = 2 * sgn * mp.pi * (pole_i + s_res)
        return mp.mpc(re_val, im_val)
    if model == "Exp_alpha=0.8":
        alpha = mp.mpf("0.8")
        re_val = 2 * alpha / (alpha ** 2 + t_abs ** 2)
        if t_abs == 0:
            im_val = mp.mpf(0)
        else:
            z = mp.mpc(alpha, -t_abs)
            val = 1 / z - mp.mpf("0.5") * (mp.psi(0, (z + 4) / 4) - mp.psi(0, (z + 2) / 4))
            im_val = 2 * sgn * mp.im(val)
        return mp.mpc(re_val, im_val)
    raise ValueError(f"Unknown model: {model!r}")


def _mp_hermitian_eigh(M):
    """45-digit Hermitian eigendecomposition via mpmath.eighe, sorted ascending."""
    evals, evecs = mp.eighe(M)
    n = len(evals)
    order = sorted(range(n), key=lambda i: mp.re(evals[i]))
    ev_sorted = [mp.re(evals[i]) for i in order]
    V = mp.matrix(n, n)
    for col_new, col_old in enumerate(order):
        for r in range(n):
            V[r, col_new] = evecs[r, col_old]
    return ev_sorted, V


def _mp_mat_func_herm(M, fn):
    ev, V = _mp_hermitian_eigh(M)
    n = len(ev)
    D = mp.matrix(n, n)
    for i in range(n):
        D[i, i] = fn(ev[i])
    return V * D * V.transpose_conj(), ev


def _mp_gram_schmidt_cols(W_sub):
    """Orthonormalize columns of an (m x k) complex mpmath matrix via modified Gram-Schmidt."""
    m, k = W_sub.rows, W_sub.cols
    Q = mp.matrix(m, k)
    for j in range(k):
        v = mp.matrix([W_sub[r, j] for r in range(m)])
        # Two passes of modified Gram-Schmidt for full 45-digit orthogonality
        for _ in range(2):
            for i in range(j):
                qi = mp.matrix([Q[r, i] for r in range(m)])
                proj = (qi.transpose_conj() * v)[0, 0]
                for r in range(m):
                    v[r, 0] -= proj * qi[r, 0]
        nrm = mp.sqrt(mp.re((v.transpose_conj() * v)[0, 0]))
        for r in range(m):
            Q[r, j] = v[r, 0] / nrm
    return Q


def _mp_frobenius_norm(A):
    s = mp.mpf(0)
    for r in range(A.rows):
        for c in range(A.cols):
            val = A[r, c]
            s += mp.re(val) ** 2 + mp.im(val) ** 2
    return mp.sqrt(s)


def _compute_modular_data_45dps(G_mat):
    """Given n x n Hermitian positive-definite Wightman Gram matrix G in 45-digit mpmath,
    return (G_half, G_inv_half, Delta_orth, K_orth, U_J, min_ev_G) in the G^{1/2} orthonormal basis.
    """
    ev_G, V_G = _mp_hermitian_eigh(G_mat)
    n = len(ev_G)
    D_half = mp.matrix(n, n)
    D_mhalf = mp.matrix(n, n)
    for i in range(n):
        sq = mp.sqrt(ev_G[i])
        D_half[i, i] = sq
        D_mhalf[i, i] = 1 / sq
    G_half = V_G * D_half * V_G.transpose_conj()
    G_mhalf = V_G * D_mhalf * V_G.transpose_conj()

    # G_bar = conj(G)
    G_bar = mp.matrix(n, n)
    for r in range(n):
        for c in range(n):
            G_bar[r, c] = mp.conj(G_mat[r, c])

    Delta = G_mhalf * G_bar * G_mhalf
    # Symmetrize Hermitian part cleanly
    Delta = mp.mpf("0.5") * (Delta + Delta.transpose_conj())
    K_orth, _ = _mp_mat_func_herm(Delta, lambda x: -mp.log(x))
    K_orth = mp.mpf("0.5") * (K_orth + K_orth.transpose_conj())

    # U_J = G^{1/2} G_bar^{-1/2} (G_bar^{-1/2} G G_bar^{-1/2})^{-1/2}
    # Equivalently, since Delta_bar = conj(Delta): U_J = G^{1/2} * conj(G^{-1/2}) * conj(Delta^{-1/2})
    Delta_mhalf, _ = _mp_mat_func_herm(Delta, lambda x: 1 / mp.sqrt(x))
    G_mhalf_bar = mp.matrix(n, n)
    Dm_bar = mp.matrix(n, n)
    for r in range(n):
        for c in range(n):
            G_mhalf_bar[r, c] = mp.conj(G_mhalf[r, c])
            Dm_bar[r, c] = mp.conj(Delta_mhalf[r, c])
    U_J = G_half * G_mhalf_bar * Dm_bar
    # Audit 45-digit anti-unitary involution J^2 = I (U_J * conj(U_J) == I) and unitarity U_J^H U_J == I
    U_J_bar = mp.matrix(n, n)
    for r in range(n):
        for c in range(n):
            U_J_bar[r, c] = mp.conj(U_J[r, c])
    j_involution_err = _mp_frobenius_norm(U_J * U_J_bar - mp.eye(n))
    return G_half, G_mhalf, Delta, K_orth, U_J, ev_G[0], j_involution_err


def _run_nested_patching_single(model, dt):
    """45-digit nested patching N_2 = [0.5, 3] subset N_1 = [0, 3] subset M = [-3, 3], beta = 2.0."""
    n_steps = int(round(6.0 / dt))
    ts = [mp.mpf(-3) + k * mp.mpf(str(dt)) for k in range(n_steps + 1)]
    nM = len(ts)
    idx_N1 = [i for i, t in enumerate(ts) if t >= mp.mpf("0") - mp.mpf("1e-12")]
    idx_N2 = [i for i, t in enumerate(ts) if t >= mp.mpf("0.5") - mp.mpf("1e-12")]
    idx_probe = [i for i, t in enumerate(ts) if abs(t - mp.mpf("1.0")) < mp.mpf("1e-12")][0]

    # Precompute Toeplitz Wightman entries W(k * dt) once
    W_pos = [_wightman_45dps(model, k * mp.mpf(str(dt))) for k in range(nM)]
    G_M = mp.matrix(nM, nM)
    for i in range(nM):
        for j in range(nM):
            d = j - i
            G_M[i, j] = W_pos[d] if d >= 0 else mp.conj(W_pos[-d])

    # Extract sub-Gram matrices G_N1, G_N2
    def _submat(M, idxs):
        k = len(idxs)
        S = mp.matrix(k, k)
        for r, ir in enumerate(idxs):
            for c, ic in enumerate(idxs):
                S[r, c] = M[ir, ic]
        return S

    G_N1 = _submat(G_M, idx_N1)
    G_N2 = _submat(G_M, idx_N2)

    GM_h, _, _, K_M, UJ_M, min_ev_M, j_err_M = _compute_modular_data_45dps(G_M)
    GN1_h, GN1_mh, _, K_N1, UJ_N1, _, j_err_N1 = _compute_modular_data_45dps(G_N1)
    GN2_h, GN2_mh, _, K_N2, _, _, j_err_N2 = _compute_modular_data_45dps(G_N2)

    # Isometric embeddings into H_M orthonormal basis (where vector e_j is column j of GM_h):
    # Note: e_j in H_N1 orthonormal basis is column j of GN1_h, so the exact isometry
    # Q_N1 mapping H_N1 -> H_M satisfies Q_N1 * GN1_h = GM_h[:, idx_N1]  =>  Q_N1 = GM_h[:, idx_N1] * GN1_mh !
    def _cols(M, idxs):
        S = mp.matrix(M.rows, len(idxs))
        for c, ic in enumerate(idxs):
            for r in range(M.rows):
                S[r, c] = M[r, ic]
        return S

    Q_M_N1 = _cols(GM_h, idx_N1) * GN1_mh
    # Embedding of N_2 into N_1 orthonormal basis:
    idx_N2_in_N1 = [idx_N1.index(i) for i in idx_N2]
    Q_N1_N2 = _cols(GN1_h, idx_N2_in_N1) * GN2_mh

    # Positive modular differences:
    # G_M1 = (K_M|_{N_1} - K_{N_1}) / (2 pi)  on H_{N_1}
    # G_12 = (K_{N_1}|_{N_2} - K_{N_2}) / (2 pi)  on H_{N_2}
    KM_on_N1 = Q_M_N1.transpose_conj() * K_M * Q_M_N1
    G_M1 = (KM_on_N1 - K_N1) / (2 * mp.pi)
    G_M1 = mp.mpf("0.5") * (G_M1 + G_M1.transpose_conj())
    ev_GM1, _ = _mp_hermitian_eigh(G_M1)

    KN1_on_N2 = Q_N1_N2.transpose_conj() * K_N1 * Q_N1_N2
    G_12 = (KN1_on_N2 - K_N2) / (2 * mp.pi)
    G_12 = mp.mpf("0.5") * (G_12 + G_12.transpose_conj())
    ev_G12, _ = _mp_hermitian_eigh(G_12)

    # Probe vector v = O(+1.0) Omega_beta (unnormalized GNS vector, matching benchmark norms)
    v_M = _cols(GM_h, [idx_probe])
    idx_p_N1 = idx_N1.index(idx_probe)
    idx_p_N2 = idx_N2.index(idx_probe)
    v_N1 = _cols(GN1_h, [idx_p_N1])
    v_N2 = _cols(GN2_h, [idx_p_N2])
    v_norm_sq = mp.re((v_M.transpose_conj() * v_M)[0, 0])

    exp_v_G12 = mp.re((v_N2.transpose_conj() * G_12 * v_N2)[0, 0])
    exp_v_GM1 = mp.re((v_N1.transpose_conj() * G_M1 * v_N1)[0, 0])

    # Borchers ax+b residual evaluated on the interior probe vector v_{N_1} = O(+1.0) Omega_beta:
    # (Note: in full Frobenius norm Tr([K, G] G) == 0 identically for finite matrices, so the
    # interior probe vector v_{N_1} cleanly separates (-)-HSMI [K,G]=-2pi i G from (+)-HSMI!)
    comm_v = (KM_on_N1 * G_M1 - G_M1 * KM_on_N1) * v_N1
    g_v = 2 * mp.pi * mp.j * (G_M1 * v_N1)
    denom_b = _mp_frobenius_norm(g_v)
    rel_axb_minus = _mp_frobenius_norm(comm_v + g_v) / denom_b
    rel_axb_plus = _mp_frobenius_norm(comm_v - g_v) / denom_b

    # Accardi-Cecchini operator V = J_{N_1} J_M on H_M:
    # V = (Q_M_N1 * UJ_N1 * Q_M_N1^T) * conj(UJ_M)
    UJ_M_bar = mp.matrix(nM, nM)
    for r in range(nM):
        for c in range(nM):
            UJ_M_bar[r, c] = mp.conj(UJ_M[r, c])
    V_ac = (Q_M_N1 * UJ_N1 * Q_M_N1.transpose()) * UJ_M_bar

    # Multiplicative defect on v (normalized to ||v||=1): 1 - ||V^* v||^2 / ||v||^2 = ||(I - V V^*) ...||
    # Wait: V^* V = J_M P_{N_1} J_M, so ||V v||^2 <= ||v||^2 and mult = (||v||^2 - ||V v||^2) / ||v||^2!
    Vv = V_ac * v_M
    Vv_norm_sq = mp.re((Vv.transpose_conj() * Vv)[0, 0])
    d_mult = max(mp.mpf(0), (v_norm_sq - Vv_norm_sq) / v_norm_sq)

    # Fixed-point defect normalized to unit probe ||V v - v||^2 / ||v||^2 (consistent with D_mult & coc_vel)
    diff_v = Vv - v_M
    d_fix_unnorm = mp.re((diff_v.transpose_conj() * diff_v)[0, 0])
    d_fix = d_fix_unnorm / v_norm_sq

    # Connes / Araki-Dyson cocycle velocity on H_{N_2}:
    # u(s) = exp(-i s K_{N_1}|_{N_2}) exp(+i s K_{N_2}), velocity ||(u(s) - I) v_N2|| / (s * ||v_N2||) at s -> 0
    # = ||2 pi G_12 v_N2|| / ||v_N2||
    G12_v = G_12 * v_N2
    coc_vel = (2 * mp.pi * mp.sqrt(mp.re((G12_v.transpose_conj() * G12_v)[0, 0]))) / mp.sqrt(v_norm_sq)

    return {
        "dt": float(dt),
        "n_M": int(nM),
        "n_N1": int(len(idx_N1)),
        "n_N2": int(len(idx_N2)),
        "min_ev_GM": float(min_ev_M),
        "min_ev_G12": float(ev_G12[0]),
        "min_ev_GM1": float(ev_GM1[0]),
        "max_J_involution_err": float(max(j_err_M, j_err_N1, j_err_N2)),
        "exp_v_G12": float(exp_v_G12),
        "exp_v_GM1": float(exp_v_GM1),
        "rel_axb_minus": float(rel_axb_minus),
        "rel_axb_plus": float(rel_axb_plus),
        "D_mult": float(d_mult),
        "D_fix": float(d_fix),
        "D_fix_unnormalized": float(d_fix_unnorm),
        "cocycle_velocity": float(coc_vel),
    }


def _run_nested_patching_cholesky_multi_probe(dt, T_max, probes=(1.0, 1.5), w_cache=None):
    """Nested-ordered Cholesky + SVD modular patching N_2 = [0.5, T_max] subset N_1 = [0, T_max]
    subset M = [-T_max, T_max] for PowerLaw_w^-4 at beta = 2.0.

    Ordering basis elements as (N_2, N_1 \\ N_2, M \\ N_1) makes the upper-triangular Cholesky
    factors strictly nested (`R_N2 = R_M[:n_N2, :n_N2]`, `R_N1 = R_M[:n_N1, :n_N1]`), so the
    isometric embeddings `Q = [I; 0]` have exact zero orthogonality error (`Q_orth_err = 0.0`),
    and computing `K = V diag(-2 log s) V^H` and `U_J = conj(U_s) conj(V^H)` directly from the
    SVD of `A = conj(R) R^{-1}` avoids squaring `cond(A)` in `Delta = A^H A`.
    """
    n_steps = int(round(2.0 * float(T_max) / float(dt)))
    ts_orig = [-float(T_max) + k * float(dt) for k in range(n_steps + 1)]
    t_N2 = [tv for tv in ts_orig if tv >= 0.5 - 1e-12]
    t_N1_only = [tv for tv in ts_orig if -1e-12 <= tv < 0.5 - 1e-12]
    t_M_only = [tv for tv in ts_orig if tv < -1e-12]
    ts = t_N2 + t_N1_only + t_M_only
    nN2 = len(t_N2)
    nN1 = nN2 + len(t_N1_only)
    nM = len(ts)

    G_M = np.empty((nM, nM), dtype=np.complex128)
    for i in range(nM):
        for j in range(nM):
            tau = ts[j] - ts[i]
            tau_key = round(abs(tau), 10)
            if w_cache is not None and tau_key in w_cache:
                val_c = w_cache[tau_key]
            else:
                val_c = complex(_wightman_45dps("PowerLaw_w^-4", mp.mpf(str(tau_key))))
                if w_cache is not None:
                    w_cache[tau_key] = val_c
            G_M[i, j] = val_c if tau >= 0.0 else np.conj(val_c)

    RM = cholesky(G_M, lower=False)  # RM^H RM = G_M
    RN1 = RM[:nN1, :nN1]
    RN2 = RM[:nN2, :nN2]
    min_ev_GM = float(np.min(eigh(G_M, eigvals_only=True)))
    r_nest_err = max(
        float(np.linalg.norm(RN1.conj().T @ RN1 - G_M[:nN1, :nN1], "fro")),
        float(np.linalg.norm(RN2.conj().T @ RN2 - G_M[:nN2, :nN2], "fro")),
    )

    def _mod_svd_from_R(R):
        A = solve_triangular(R.T, R.conj().T, lower=True).T  # conj(R) R^{-1}
        Us, s, Vh = np.linalg.svd(A)
        V = Vh.conj().T
        K = V @ np.diag(-2.0 * np.log(s)) @ V.conj().T
        K = 0.5 * (K + K.conj().T)
        U_J = Us.conj() @ Vh.conj()
        j_err = float(np.linalg.norm(U_J @ U_J.conj() - np.eye(R.shape[0]), "fro"))
        return K, U_J, j_err, A

    KM, UJM, j_err_M, AM = _mod_svd_from_R(RM)
    KN1, UJN1, j_err_N1, AN1 = _mod_svd_from_R(RN1)
    KN2, _, j_err_N2, _ = _mod_svd_from_R(RN2)
    a_nest_err = float(np.linalg.norm(AM[:nN1, :nN1] - AN1, "fro"))

    Q_M_N1 = np.eye(nM, nN1, dtype=np.complex128)
    Q_N1_N2 = np.eye(nN1, nN2, dtype=np.complex128)
    q_orth_err = max(
        float(np.linalg.norm(Q_M_N1.conj().T @ Q_M_N1 - np.eye(nN1), "fro")),
        float(np.linalg.norm(Q_N1_N2.conj().T @ Q_N1_N2 - np.eye(nN2), "fro")),
    )

    KM_on_N1 = KM[:nN1, :nN1]
    G_M1 = 0.5 * ((KM_on_N1 - KN1) + (KM_on_N1 - KN1).conj().T) / (2.0 * math.pi)
    KN1_on_N2 = KN1[:nN2, :nN2]
    G_12 = 0.5 * ((KN1_on_N2 - KN2) + (KN1_on_N2 - KN2).conj().T) / (2.0 * math.pi)
    min_ev_GM1 = float(np.min(eigh(G_M1, eigvals_only=True)))
    min_ev_G12 = float(np.min(eigh(G_12, eigvals_only=True)))

    V_ac = np.zeros((nM, nM), dtype=np.complex128)
    V_ac[:nN1, :nN1] = UJN1
    V_ac = V_ac @ UJM.conj()

    probe_out = {}
    for pt in probes:
        idx_p = [i for i, tv in enumerate(ts) if abs(tv - float(pt)) < 1e-12][0]
        v_M = RM[:, idx_p]
        v_N1 = RN1[:, idx_p]
        v_N2 = RN2[:, idx_p]
        vn2 = float(np.real(np.vdot(v_M, v_M)))
        comm_v = (KM_on_N1 @ G_M1 - G_M1 @ KM_on_N1) @ v_N1
        gv = 2.0j * math.pi * (G_M1 @ v_N1)
        denom_b = float(np.linalg.norm(gv))
        r_minus = float(np.linalg.norm(comm_v + gv) / denom_b)
        r_plus = float(np.linalg.norm(comm_v - gv) / denom_b)
        Vv = V_ac @ v_M
        d_mult = max(0.0, (vn2 - float(np.real(np.vdot(Vv, Vv)))) / vn2)
        d_fix = float(np.real(np.vdot(Vv - v_M, Vv - v_M))) / vn2
        coc_speed = 2.0 * math.pi * float(np.linalg.norm(G_12 @ v_N2)) / math.sqrt(vn2)
        probe_out[f"O({pt:.1f})"] = {
            "R_minus": r_minus,
            "R_plus": r_plus,
            "d_mult": d_mult,
            "D_fix": d_fix,
            "cocycle_speed": coc_speed,
        }

    return {
        "T_max": float(T_max),
        "dt": float(dt),
        "n_M": int(nM),
        "n_N1": int(nN1),
        "n_N2": int(nN2),
        "min_ev_GM": min_ev_GM,
        "min_ev_GM1": min_ev_GM1,
        "min_ev_G12": min_ev_G12,
        "Q_orth_err": q_orth_err,
        "R_nest_err": r_nest_err,
        "A_nest_err": a_nest_err,
        "max_J_involution_err": max(j_err_M, j_err_N1, j_err_N2),
        "probes": probe_out,
    }


def _non_kms_matrix_convexity_test():
    """Verify the general operator-convexity theorem on a non-KMS, non-Toeplitz random positive-definite
    Hermitian Gram matrix W > 0:
      Q^H Delta_M Q == Delta_N  and  K_N = -log(Q^H Delta_M Q) << Q^H K_M Q  =>  G_M1 >> 0, G_12 >> 0
    for ANY W > 0 regardless of KMS/HSMI structure (with deterministic seed for reproducibility).
    """
    rng = np.random.default_rng(20260410)
    nM = 12
    idx_N1 = list(range(4, 12))   # size 8
    idx_N2 = list(range(7, 12))   # size 5
    idx_N2_in_N1 = [idx_N1.index(i) for i in idx_N2]

    B_rand = rng.normal(size=(nM, nM)) + 1j * rng.normal(size=(nM, nM))
    W_M = B_rand.conj().T @ B_rand + 0.5 * np.eye(nM)
    W_M = 0.5 * (W_M + W_M.conj().T)
    W_N1 = W_M[np.ix_(idx_N1, idx_N1)]
    W_N2 = W_M[np.ix_(idx_N2, idx_N2)]

    # Quantify strong non-Toeplitz defect (confirming W_M is genuinely non-stationary / non-KMS)
    diag_vals = np.diag(W_M).real
    toeplitz_defect = float(np.max(diag_vals) - np.min(diag_vals))

    def _sym_mod(W):
        ev, V = eigh(W)
        Wh = V @ np.diag(np.sqrt(ev)) @ V.conj().T
        Wmh = V @ np.diag(1.0 / np.sqrt(ev)) @ V.conj().T
        Delta = Wmh @ W.conj() @ Wmh
        Delta = 0.5 * (Delta + Delta.conj().T)
        ed, Vd = eigh(Delta)
        K = Vd @ np.diag(-np.log(ed)) @ Vd.conj().T
        K = 0.5 * (K + K.conj().T)
        return Wh, Wmh, Delta, K, float(ev[0])

    WM_h, _, DM, KM, min_ev_W = _sym_mod(W_M)
    WN1_h, WN1_mh, DN1, KN1, _ = _sym_mod(W_N1)
    _, WN2_mh, DN2, KN2, _ = _sym_mod(W_N2)

    Q_M_N1 = WM_h[:, idx_N1] @ WN1_mh
    Q_N1_N2 = WN1_h[:, idx_N2_in_N1] @ WN2_mh
    q_err = max(
        float(np.linalg.norm(Q_M_N1.conj().T @ Q_M_N1 - np.eye(len(idx_N1)), "fro")),
        float(np.linalg.norm(Q_N1_N2.conj().T @ Q_N1_N2 - np.eye(len(idx_N2)), "fro")),
    )
    delta_comp_err_M1 = float(np.linalg.norm(Q_M_N1.conj().T @ DM @ Q_M_N1 - DN1, "fro"))
    delta_comp_err_12 = float(np.linalg.norm(Q_N1_N2.conj().T @ DN1 @ Q_N1_N2 - DN2, "fro"))

    G_M1 = 0.5 * ((Q_M_N1.conj().T @ KM @ Q_M_N1 - KN1) + (Q_M_N1.conj().T @ KM @ Q_M_N1 - KN1).conj().T) / (2.0 * math.pi)
    G_12 = 0.5 * ((Q_N1_N2.conj().T @ KN1 @ Q_N1_N2 - KN2) + (Q_N1_N2.conj().T @ KN1 @ Q_N1_N2 - KN2).conj().T) / (2.0 * math.pi)
    min_ev_GM1 = float(np.min(eigh(G_M1, eigvals_only=True)))
    min_ev_G12 = float(np.min(eigh(G_12, eigvals_only=True)))

    return {
        "seed": 20260410,
        "dims": {"M": nM, "N1": len(idx_N1), "N2": len(idx_N2)},
        "min_ev_W": min_ev_W,
        "toeplitz_diag_spread": toeplitz_defect,
        "Q_orth_err": q_err,
        "Q_star_Delta_M_Q_minus_Delta_N1_err": delta_comp_err_M1,
        "Q_star_Delta_N1_Q_minus_Delta_N2_err": delta_comp_err_12,
        "min_ev_G_M1": min_ev_GM1,
        "min_ev_G_12": min_ev_G12,
        "matrix_convexity_positivity_holds": (min_ev_GM1 >= -1e-13 and min_ev_G12 >= -1e-13),
    }


def run_thm1_and_thm5_45dps():
    old_dps = mp.mp.dps
    mp.mp.dps = 45
    try:
        backend = str(mp.libmp.BACKEND)

        # 1) Thm 1 outer function Phi_+(z) on G(w) = (1 + w^2)^{-2}:
        #    Poisson-Schwarz normalization Phi_+(i) = +0.25 > 0 matches exact analytic
        #    Phi_+(z) = -(z + i)^{-2} in UHP and Phi_LHP(z_bar) = 1 / conj(Phi_+(z)) = -(z_bar - i)^2 in LHP!
        def _eval_outer_complex(z_val):
            xr = mp.re(z_val)

            def _integrand(w):
                logG = -2 * mp.log(1 + w ** 2)
                return ((1 + w * z_val) / (w - z_val)) * (logG / (1 + w ** 2))

            I_val = mp.quad(_integrand, [-mp.inf, xr - 5, xr, xr + 5, mp.inf])
            return mp.exp(I_val / (2 * mp.pi * mp.j))

        G_13 = float(1 / (1 + mp.mpf("1.3") ** 2) ** 2)
        z_i = mp.mpc("0", "1")
        z_uhp = mp.mpc("1.3", "0.01")
        z_lhp = mp.mpc("1.3", "-0.01")
        phi_i_mp = _eval_outer_complex(z_i)
        phi_uhp_mp = _eval_outer_complex(z_uhp)
        phi_lhp_mp = _eval_outer_complex(z_lhp)

        phi_i_exact = -1 / ((z_i + mp.j) ** 2)        # = +0.25 > 0
        phi_uhp_exact = -1 / ((z_uhp + mp.j) ** 2)    # normalized outer function Phi_+(z)
        phi_lhp_exact = -((z_lhp - mp.j) ** 2)        # 1 / conj(Phi_+(z_uhp))

        phi_i_complex_err = float(abs(phi_i_mp - phi_i_exact))
        uhp_complex_err = float(abs(phi_uhp_mp - phi_uhp_exact))
        lhp_complex_err = float(abs(phi_lhp_mp - phi_lhp_exact))

        uhp_sq_mp = abs(phi_uhp_mp) ** 2
        lhp_sq_mp = abs(phi_lhp_mp) ** 2
        uhp_exact_mp = abs(phi_uhp_exact) ** 2
        lhp_exact_mp = abs(phi_lhp_exact) ** 2
        uhp_quad_err = float(abs(uhp_sq_mp - uhp_exact_mp))
        lhp_quad_err = float(abs(lhp_sq_mp - lhp_exact_mp))
        uhp_lhp_prod_err = float(abs(uhp_sq_mp * lhp_sq_mp - 1))

        # 2) Thm 5 nested two-observer patching across dt = 0.5, 0.25, 0.125 (45-digit mpmath)
        w0_powerlaw = float(mp.re(_wightman_45dps("PowerLaw_w^-4", 0)))
        w0_exp = float(mp.re(_wightman_45dps("Exp_alpha=0.8", 0)))
        patching = {}
        for model in ("PowerLaw_w^-4", "Exp_alpha=0.8"):
            per_dt = {}
            for dt in (0.5, 0.25, 0.125):
                per_dt[f"dt={dt:.3f}"] = _run_nested_patching_single(model, dt)
            patching[model] = per_dt

        # 3) Two-way Cholesky-basis convergence table for PowerLaw_w^-4
        #    (dt in {0.5, 0.25, 0.125, 0.0625, 0.03125} at T_max=3, AND T_max in {3, 6, 12} at dt=0.125,
        #     evaluating both interior probes O(1.0) and O(1.5))
        w_cache = {}
        chol_dt_sweep = {}
        for dt in (0.5, 0.25, 0.125, 0.0625, 0.03125):
            chol_dt_sweep[f"dt={dt:.5f}"] = _run_nested_patching_cholesky_multi_probe(
                dt, T_max=3, probes=(1.0, 1.5), w_cache=w_cache
            )
        chol_Tmax_sweep = {}
        for T_m in (3, 6, 12):
            if T_m == 3:
                chol_Tmax_sweep["T_max=3"] = chol_dt_sweep["dt=0.12500"]
            else:
                chol_Tmax_sweep[f"T_max={T_m}"] = _run_nested_patching_cholesky_multi_probe(
                    0.125, T_max=T_m, probes=(1.0, 1.5), w_cache=w_cache
                )

        # 4) Non-KMS random positive-definite Gram matrix operator-convexity test
        non_kms_test = _non_kms_matrix_convexity_test()

        return {
            "mpmath_dps": 45,
            "mpmath_backend": backend,
            "exp_alpha": 0.8,
            "W0_PowerLaw": w0_powerlaw,
            "W0_Exp": w0_exp,
            "thm1_outer_function_test": {
                "normalized_formula": "Phi_+(z) = -(z + i)^(-2), Phi_+(i) = +0.25 > 0",
                "phi_at_i_real": float(mp.re(phi_i_mp)),
                "phi_at_i_complex_err": phi_i_complex_err,
                "G_at_1.3": G_13,
                "G_inv_at_1.3": 1.0 / G_13,
                "uhp_complex_err": uhp_complex_err,
                "lhp_complex_err": lhp_complex_err,
                "uhp_abs_Phi_sq": float(uhp_sq_mp),
                "uhp_exact_abs_Phi_sq": float(uhp_exact_mp),
                "uhp_quad_err": uhp_quad_err,
                "lhp_abs_Phi_sq": float(lhp_sq_mp),
                "lhp_exact_abs_Phi_sq": float(lhp_exact_mp),
                "lhp_quad_err": lhp_quad_err,
                "uhp_lhp_product": float(uhp_sq_mp * lhp_sq_mp),
                "uhp_lhp_product_err": uhp_lhp_prod_err,
            },
            "thm5_nested_patching": patching,
            "thm5_cholesky_two_way_convergence": {
                "dt_sweep_Tmax3": chol_dt_sweep,
                "Tmax_sweep_dt0.125": chol_Tmax_sweep,
            },
            "non_kms_matrix_convexity_test": non_kms_test,
        }
    finally:
        mp.mp.dps = old_dps


def run():
    kc.enforce_single_threaded()
    sec1 = run_barrier3_planar_2pi()
    sec2 = run_barrier2_pincer_highs()
    sec3 = run_barrier4_uv_dominance()
    sec4 = run_thm1_and_thm5_45dps()

    # Check Obstruction III 2PI + 4-grid convergence
    lam_keys_32k = ("lam=0.5", "lam=10.0", "lam=50.0", "lam=100.0", "lam=200.0")
    pi_sum_ok = all(
        abs(sec1[k]["sum_rule"] - 1.0) < 1e-4
        and sec1[k]["convergence_diff"] < 1e-11
        and sec1[k]["alpha_times_lam_cbrt"] > 1.0
        for k in lam_keys_32k
    )
    fg = sec1["four_grid_convergence"]
    ir_collapse_ok = (
        sec1["lam=0.5"]["ir_weight_unclipped"] > 0.99
        and sec1["lam=0.5"]["resolved_above_float64_floor"]
        and sec1["lam=10.0"]["resolved_above_float64_floor"]
        and sec1["lam=50.0"]["resolved_above_float64_floor"]
        and sec1["lam=50.0"]["n_neg_ir_bins"] == 0
        and sec1["lam=100.0"]["integrated_ir_resolved"]
        and (not sec1["lam=200.0"]["resolved_above_float64_floor"])
        and sec1["lam=200.0"]["n_neg_ir_bins"] > 0
        and abs(sec1["lam=200.0"]["ir_weight_unclipped"]) < sec1["fft_noise_floor_scale"]
        and fg["lam=100.0"]["unclipped_rel_spread_32k_to_131k"] < 0.05
        and fg["lam=50.0"]["unclipped_rel_spread_32k_to_131k"] < 0.05
        and (
            sec1["lam=200.0"]["m_eff"]
            > sec1["lam=100.0"]["m_eff"]
            > sec1["lam=50.0"]["m_eff"]
            > sec1["lam=10.0"]["m_eff"]
            > sec1["lam=0.5"]["m_eff"]
        )
    )

    # Check Obstruction II
    h_top_rel = sec2["horizons_K_top_relaxed_n80"]
    aer = sec2["analytic_even_lattice_roots"]
    cw = sec2["constructive_lattice_witnesses"]
    sb = sec2["sample_barrier_L_crit_equals_K"]
    rv = sec2["revival_taxonomy_K2_L1"]["cases"]
    rh = sec2["resolvent_horizon_extension"]
    er1 = sec2["exact_rational_R1_horizon"]
    er12 = sec2["exact_rational_R1_R2_horizon"]
    fx = sec2["fixedsk4_vs_raw_res2_tau8"]
    t8 = fx["tau8_exact_rational_bracket"]

    # Check Obstruction IV window-specific IR shares
    b4_75 = sec3["nu=7/5"]
    b4_20 = sec3["nu=2.0"]
    w75 = b4_75["window_decomposed_shares"]
    w20 = b4_20["window_decomposed_shares"]

    # Check Thm 1 & Thm 5
    ot = sec4["thm1_outer_function_test"]
    pl = sec4["thm5_nested_patching"]["PowerLaw_w^-4"]
    ex = sec4["thm5_nested_patching"]["Exp_alpha=0.8"]
    chol_dt = sec4["thm5_cholesky_two_way_convergence"]["dt_sweep_Tmax3"]
    chol_tm = sec4["thm5_cholesky_two_way_convergence"]["Tmax_sweep_dt0.125"]
    nk = sec4["non_kms_matrix_convexity_test"]

    independent_verifications = {
        "barrier3_planar_2pi_sum_rule_4grid_convergence_and_ir_decoupling": (pi_sum_ok and ir_collapse_ok),
        "barrier2_analytic_even_lattice_roots_and_constructive_witnesses": (
            sec2["n_max_used"] == 200
            and sec2["tau2_exact_err"] < 1e-8
            and abs(h_top_rel["K=2"] - sec2["tau2_exact_pi_sqrt3"]) < 1e-14
            and abs(h_top_rel["K=3"] - h_top_rel["K=2"]) < 1e-5
            and abs(h_top_rel["K=5"] - h_top_rel["K=4"]) < 1e-5
            and all(
                aer[k]["unique_positive_alpha_root"]
                and aer[k]["all_weights_positive"]
                and aer[k]["dual_poly_nonneg_on_even_lattice"]
                and aer[k]["lp_top_relaxed_n80_diff"] < 1e-6
                for k in ("K=2", "K=4", "K=6")
            )
            and cw["K=4_tau=6.84"]["feasible"]
            and cw["K=4_tau=6.84"]["max_rel_moment_err"] < 1e-12
            and cw["K=6_tau=8.05"]["feasible"]
            and cw["K=6_tau=8.05"]["max_rel_moment_err"] < 1e-12
            and sec2["K5_L1_curve"]["tau=3.5"]["certified_continuous_lower_bound"] > 0.70
            and sec2["K5_L1_curve"]["tau=6.0"]["certified_continuous_lower_bound"] > 0.08
            and sec2["K5_L1_curve"]["tau=8.0"]["grid_primal_upper_estimate"] < 1e-10
        ),
        "barrier2_sample_barrier_L_crit_equals_K_continuous_dual_certified": (
            sb["K2_L2_moment_err"] < 1e-10
            and max(sb["K2_L2_sigma2_sq"].values()) < 1e-12
            and sb["K3_L3_moment_err"] < 1e-9
            and max(sb["K3_L3_sigma3_sq"].values()) < 1e-8
            and sb["K3_L2_positive_lower_bounds"]["tau=1.0"]["certified_continuous_lower_bound"] > 0.107
            and sb["K3_L2_positive_lower_bounds"]["tau=2.0"]["certified_continuous_lower_bound"] > 0.172
            and sb["K3_L2_positive_lower_bounds"]["tau=1.0"]["max_dual_violation"] < 1e-3
            and sb["K3_L2_positive_lower_bounds"]["tau=2.0"]["max_dual_violation"] < 1e-3
            and sb["K3_L2_positive_lower_bounds"]["tau=1.0"]["all_slabs_tail_valid"]
            and sb["K3_L2_positive_lower_bounds"]["tau=2.0"]["all_slabs_tail_valid"]
        ),
        "barrier2_revival_dual_certified_and_exact_extinction_at_8_over_3": (
            rv["kappa=2.0"]["grid_primal_upper_estimate_first_collapse"] < 1e-10
            and rv["kappa=2.0"]["certified_continuous_lower_bound_revival_mid"] > 0.05
            and rv["kappa=2.0"]["dual_revival_tail_valid"]
            and rv["kappa=2.6"]["certified_continuous_lower_bound_revival_mid"] > 3e-4
            and rv["kappa=2.6"]["dual_revival_tail_valid"]
            and rv["kappa=2.6660"]["certified_continuous_lower_bound_revival_mid"] > 1e-8
            and rv["kappa=2.6660"]["dual_revival_tail_valid"]
            and rv["kappa=8/3"]["dual_revival_tail_valid"]
            and rv["kappa=8/3"]["grid_primal_upper_estimate_max_post_pi_scan"] < 1e-10
        ),
        "barrier2_tau8_exact_rational_two_sided_proof_and_fixedsk4_collapse": (
            rh["Raw_K2"] < rh["Raw_K2_plus_R1"] < rh["Raw_K2_plus_R1_R2"]
            and fx["fixedsk4_collapses_on_tau8_lattice"]
            and fx["fixedsk4_tau8_grid_primal_upper_estimate"] < 1e-10
            and t8["simpson_panels_per_unit"] == 50000
            and t8["simpson_total_panels"] == 1000000
            and t8["bracket_ordered_strictly"]
            and t8["R1_half_box"][0] < t8["R1_half_box"][1]
            and t8["R1_two_box"][0] < t8["R1_two_box"][1]
            and t8["witness_min_weight_across_4corners"] > 0.0
            and t8["dual_plus_grid_margin"] > 0.0
            and t8["dual_plus_tail_min"] > 0.0
            and t8["dual_minus_grid_margin"] > 0.0
            and t8["dual_minus_tail_min"] > 0.0
            and t8["exact_rational_lower_bound"] > 0.74368
            and t8["exact_rational_upper_bound"] <= 0.74368780526975
            and t8["exact_rational_upper_bound"] <= fx["raw_k2_res2_tau8_grid_primal_upper_estimate"]
        ),
        "barrier2_exact_rational_resolvent_horizons_R1_and_R1R2": (
            er1["R1_mu1_box_width"] < 1e-12
            and er1["R1_mu1_box"][0] > 0.875873132076
            and er1["R1_mu1_box"][1] < 0.875873132077
            and er1["runaway_nonattainment_inequalities_certified"]
            and er1["odd_branch_excluded"]
            and er1["bracket_inside_target_window"]
            and er1["tau_crit_box"][0] > 7.06786990133
            and er1["tau_crit_box"][1] < 7.06786990135
            and er12["R2_mu1_box_width"] < 1e-12
            and er12["t_j_quad_max_abs_err"] <= 1e-14
            and er12["F_even_sign_change_4corners_certified"]
            and er12["pre_horizon_even_exclusion_on_0_to_s_lo_certified"]
            and er12["strict_4node_attainment_gt_0.001_certified"]
            and er12["odd_witness_poly_nonneg_on_all_odd_squares"]
            and er12["odd_exclusion_on_0_to_s_hi_certified"]
            and er12["bracket_inside_target_window"]
            and er12["tau_crit_box"][0] > 10.5510598221
            and er12["tau_crit_box"][1] < 10.5510598222
        ),
        "barrier4_uv_dominance_and_window_decomposed_ir_shares": (
            b4_75["M0_ir_fraction"] < 1e-5
            and b4_75["M0_uv40_fraction"] > 0.99
            and b4_75["M2_ir_fraction"] < 1e-9
            and w75["M4"]["ir_0_5T"] < 1e-12
            and b4_75["GE_halfbeta_uv40_contamination"] < 1e-6
            and w75["R3_mu1"]["ir_0_5T"] > 0.99
            and w75["R3_mu20"]["ir_0_5T"] < 0.05
            and w75["abs_cos_t1"]["uv_40T_inf"] > 0.99
            and b4_20["M0_ir_fraction"] < 1e-7
            and b4_20["M0_uv40_fraction"] > 0.999
            and b4_20["M2_ir_fraction"] < 1e-12
            and w20["M4"]["ir_0_5T"] < 1e-15
            and b4_20["GE_halfbeta_uv40_contamination"] < 1e-5
            and w20["R3_mu1"]["ir_0_5T"] > 0.98
            and w20["R3_mu20"]["ir_0_5T"] < 0.01
            and w20["abs_cos_t1"]["uv_40T_inf"] > 0.999
        ),
        "thm1_outer_function_normalized_complex_and_modulus_45dps_gmpy": (
            sec4["mpmath_backend"] == "gmpy"
            and ot["phi_at_i_complex_err"] < 1e-40
            and ot["uhp_complex_err"] < 1e-40
            and ot["lhp_complex_err"] < 1e-40
            and ot["uhp_quad_err"] < 1e-40
            and ot["lhp_quad_err"] < 1e-40
            and ot["uhp_lhp_product_err"] < 1e-40
            and abs(ot["uhp_lhp_product"] - 1.0) < 1e-14
        ),
        "thm5_nested_patching_cholesky_convergence_and_non_kms_convexity": (
            pl["dt=0.500"]["min_ev_G12"] >= -1e-15
            and pl["dt=0.250"]["min_ev_G12"] >= -1e-15
            and pl["dt=0.125"]["min_ev_G12"] >= -1e-15
            and max(pl[k]["max_J_involution_err"] for k in pl) < 1e-35
            and max(ex[k]["max_J_involution_err"] for k in ex) < 1e-25
            and pl["dt=0.125"]["rel_axb_minus"] < pl["dt=0.250"]["rel_axb_minus"] < pl["dt=0.500"]["rel_axb_minus"]
            and pl["dt=0.125"]["rel_axb_plus"] > pl["dt=0.500"]["rel_axb_plus"]
            and pl["dt=0.125"]["D_mult"] < pl["dt=0.250"]["D_mult"] < pl["dt=0.500"]["D_mult"]
            and ex["dt=0.125"]["min_ev_GM"] < 1e-10
            and ex["dt=0.250"]["D_fix"] > ex["dt=0.500"]["D_fix"]
            and ex["dt=0.125"]["D_fix"] < ex["dt=0.250"]["D_fix"]
            and ex["dt=0.125"]["exp_v_GM1"] < ex["dt=0.250"]["exp_v_GM1"]
            and (
                chol_dt["dt=0.03125"]["probes"]["O(1.0)"]["R_minus"]
                < chol_dt["dt=0.06250"]["probes"]["O(1.0)"]["R_minus"]
                < chol_dt["dt=0.12500"]["probes"]["O(1.0)"]["R_minus"]
                < chol_dt["dt=0.25000"]["probes"]["O(1.0)"]["R_minus"]
                < chol_dt["dt=0.50000"]["probes"]["O(1.0)"]["R_minus"]
            )
            and (
                chol_dt["dt=0.03125"]["probes"]["O(1.5)"]["R_minus"]
                < chol_dt["dt=0.12500"]["probes"]["O(1.5)"]["R_minus"]
                < chol_dt["dt=0.50000"]["probes"]["O(1.5)"]["R_minus"]
            )
            and max(v["Q_orth_err"] for v in chol_dt.values()) < 1e-14
            and max(v["Q_orth_err"] for v in chol_tm.values()) < 1e-14
            and min(v["min_ev_GM1"] for v in chol_dt.values()) >= -1e-12
            and min(v["min_ev_G12"] for v in chol_dt.values()) >= -1e-12
            and min(v["min_ev_GM1"] for v in chol_tm.values()) >= -1e-12
            and min(v["min_ev_G12"] for v in chol_tm.values()) >= -1e-12
            and max(v["max_J_involution_err"] for v in chol_dt.values()) < 1e-9
            and max(v["max_J_involution_err"] for v in chol_tm.values()) < 1e-9
            and abs(
                chol_tm["T_max=12"]["probes"]["O(1.0)"]["R_minus"]
                - chol_tm["T_max=6"]["probes"]["O(1.0)"]["R_minus"]
            ) < 1e-3
            and nk["toeplitz_diag_spread"] > 0.1
            and nk["Q_star_Delta_M_Q_minus_Delta_N1_err"] < 1e-12
            and nk["Q_star_Delta_N1_Q_minus_Delta_N2_err"] < 1e-12
            and nk["matrix_convexity_positivity_holds"]
        ),
    }

    regression_checks = {
        "barrier2_horizons_and_resolvent_extension_numeric_references": (
            abs(aer["K=2"]["tau_exact_root"] - 5.441398093) < 1e-8
            and abs(aer["K=4"]["tau_exact_root"] - 6.834430658) < 1e-8
            and abs(aer["K=6"]["tau_exact_root"] - 8.036216095) < 1e-8
            and abs(rh["Raw_K2"] - 5.441398) < 1e-4
            and abs(rh["Raw_K2_plus_R1"] - 7.0680) < 2e-3
            and abs(rh["Raw_K2_plus_R1_R2"] - 10.55106) < 2e-3
        ),
        "barrier4_and_thm1_thm5_numeric_references": (
            abs(w75["G_E_halfbeta_sech"]["ir_0_5T"] - 0.5376) < 1e-3
            and abs(w20["G_E_halfbeta_sech"]["ir_0_5T"] - 0.2684) < 1e-3
            and abs(w75["R3_mu1"]["ir_0_5T"] - 0.9978) < 1e-3
            and abs(w20["R3_mu1"]["ir_0_5T"] - 0.9814) < 1e-3
            and abs(w75["R3_mu20"]["ir_0_5T"] - 0.0409) < 1e-3
            and abs(w20["R3_mu20"]["ir_0_5T"] - 0.0047) < 1e-3
            and abs(ot["uhp_abs_Phi_sq"] - ot["G_at_1.3"]) < 0.003
            and abs(ot["lhp_abs_Phi_sq"] - ot["G_inv_at_1.3"]) < 0.15
            and pl["dt=0.125"]["D_fix"] > 9e-5
        ),
    }

    verdict = {
        "independent_verifications": independent_verifications,
        "regression_checks": regression_checks,
    }

    return {
        "barrier3_planar_2pi_32k": sec1,
        "barrier2_pincer_highs_lp": sec2,
        "barrier4_uv_dominance": sec3,
        "thm1_and_thm5_45dps": sec4,
        "verdict": verdict,
    }


if __name__ == "__main__":
    res = run()
    for cat in ("independent_verifications", "regression_checks"):
        print(f"[{cat}]")
        for k, v in res["verdict"][cat].items():
            print(f"  {k}: {v}")
            assert v is True, f"Tier 4 {cat} check FAILED: {k}"
    print("Tier 4 PASSED.")
