#!/usr/bin/env python3
"""
verify_hyperfinite_foliation_separation.py

Independent deterministic verification of:
  1. Corrected MLSI-Donsker-Varadhan tracking inequality with PLUS sign (+beta_dot / alpha_sec),
     exact cumulant-generating identity psi_beta(u) = Phi(beta - u) - Phi(beta) + u Phi'(beta)
     = int_0^u (u - s) Var_{beta - s}(H) ds, direct RK4 ODE verification for heating and cooling,
     quadratic interior-margin bound, and rapid-cooling UV-divergence breakdown when u >= beta.
  2. Simultaneous hyperfinite foliation separation along M_dec = n^4, M_O = n, Delta_beta = 1/n,
     |beta_dot| = gamma_evap / n^4 (n = 4, 8, 16, 32, 64): global orthogonality (L_glob -> inf,
     F_glob -> 0), local diamond indistinguishability (D_O -> 0, F_O -> 1), and dynamical tracking
     (D_track -> 0).
  3. Three sharp microscopic failure counterexamples: (i) gapped freeze-out (v_- = n^-4),
     (ii) critical latent-heat blow-up (v_+ = n^4), and (iii) cross-barrier partial-deconfinement
     MLSI collapse (alpha_glob = n^-2).

Strict hygiene: stdout only, zero disk writes, single-threaded deterministic,
zero warnings under `python3 -u -B -W error`.
"""
import os
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_k] = "1"

import json
import math
import numpy as np
from scipy.integrate import quad


def _gibbs_stats(energies, beta, log_deg=None):
    """Return (logZ, mean_H, var_H, probs) for discrete spectrum with optional log-degeneracies."""
    e = np.asarray(energies, dtype=np.float64)
    ld = np.zeros_like(e) if log_deg is None else np.asarray(log_deg, dtype=np.float64)
    logits = ld - beta * e
    shift = float(np.max(logits))
    weights = np.exp(logits - shift)
    z_shift = float(np.sum(weights))
    log_z = shift + math.log(z_shift)
    probs = weights / z_shift
    mean_h = float(np.sum(probs * e))
    var_h = float(np.sum(probs * ((e - mean_h) ** 2)))
    return log_z, mean_h, var_h, probs


def _psi_direct(energies, beta, u_val, log_deg=None):
    """Direct definition psi_beta(u) = ln Tr(sigma(beta) exp(+u (H - <H>_beta)))."""
    e = np.asarray(energies, dtype=np.float64)
    _, mean_h, _, probs = _gibbs_stats(e, beta, log_deg=log_deg)
    centered = e - mean_h
    exponents = u_val * centered
    m = float(np.max(exponents))
    val = m + math.log(float(np.sum(probs * np.exp(exponents - m))))
    return val


def _psi_phi(energies, beta, u_val, log_deg=None):
    """Cumulant identity Phi(beta - u) - Phi(beta) + u Phi'(beta), where Phi'(beta) = -<H>_beta."""
    phi_b, mean_b, _, _ = _gibbs_stats(energies, beta, log_deg=log_deg)
    phi_bu, _, _, _ = _gibbs_stats(energies, beta - u_val, log_deg=log_deg)
    return phi_bu - phi_b - u_val * mean_b


def _psi_integral(energies, beta, u_val, log_deg=None):
    """Exact Taylor integral int_0^u (u - s) Var_{beta - s}(H) ds."""
    def integrand(s):
        _, _, var_s, _ = _gibbs_stats(energies, beta - s, log_deg=log_deg)
        return (u_val - s) * var_s

    val, _ = quad(integrand, 0.0, u_val, epsabs=1e-13, epsrel=1e-13, limit=200)
    return float(val)


def _kl_div(p, q):
    return float(np.sum(p * np.log(p / q)))


def _log_f1_qubit_cf(beta_a_v, beta_b_v):
    """Exact cancellation-free log root-fidelity ln f_1 = ln(Z((a+b)/2) / sqrt(Z(a) Z(b))) for H_1 = diag(0, 1)."""
    db_v = beta_b_v - beta_a_v
    num_v = 4.0 * math.exp(-0.5 * (beta_a_v + beta_b_v)) * (math.sinh(0.25 * db_v) ** 2)
    den_v = (1.0 + math.exp(-beta_a_v)) * (1.0 + math.exp(-beta_b_v))
    return 0.5 * math.log1p(-num_v / den_v)


def verify_mlsi_dv_and_uv_breakdown():
    """Verify exact psi_beta identities, RK4 ODE tracking inequality, and rapid-cooling UV breakdown."""
    # Asymmetric 5-level spectrum so psi(+u) != psi(-u) cleanly distinguishes sign
    energies = np.array([0.0, 0.7, 1.9, 3.6, 6.2], dtype=np.float64)

    # 1. Exact three-way identity check for heating (u < 0) and slow cooling (0 < u < beta)
    identity_cases = []
    max_id_err = 0.0
    for beta, u_val in [(1.2, -0.45), (1.2, -0.20), (1.2, 0.25), (1.2, 0.65), (0.8, 0.35)]:
        v_dir = _psi_direct(energies, beta, u_val)
        v_phi = _psi_phi(energies, beta, u_val)
        v_int = _psi_integral(energies, beta, u_val)
        err = max(abs(v_dir - v_phi), abs(v_dir - v_int))
        max_id_err = max(max_id_err, err)
        assert err < 1e-12
        identity_cases.append({
            "beta": beta,
            "u": u_val,
            "psi_direct": v_dir,
            "psi_phi": v_phi,
            "psi_integral": v_int,
            "max_err": err,
        })

    # 2. Direct RK4 ODE verification of KMS-detailed-balance Lindbladian:
    #    rho_dot = 2 * alpha_sec * (sigma(beta(t)) - rho), whose entropy production is
    #    EP(rho || sigma) = 2 * alpha_sec * (D(rho||sigma) + D(sigma||rho)) >= 2 * alpha_sec * D(rho||sigma).
    #    Check both heating (beta_dot < 0) and cooling (beta_dot > 0) trajectories.
    alpha_sec = 2.0
    beta_min, beta_max, delta_margin = 0.6, 2.2, 0.25
    # Interior interval [beta_min + delta, beta_max - delta] = [0.85, 1.95]
    # Compute V_max = sup_{[beta_min, beta_max]} Var_s(H)
    beta_grid = np.linspace(beta_min, beta_max, 401)
    v_max = max(_gibbs_stats(energies, float(b))[2] for b in beta_grid)

    ode_results = {}
    for mode, beta_0, beta_dot in [("evap_heating", 1.85, -0.40), ("slow_cooling", 0.90, +0.40)]:
        assert abs(beta_dot) / alpha_sec <= delta_margin + 1e-12
        t_final = 2.0
        n_steps = 800
        dt = t_final / n_steps

        # Start slightly off-equilibrium so D(0) > 0
        _, _, _, rho = _gibbs_stats(energies, beta_0 + 0.15)
        _, _, _, sig0 = _gibbs_stats(energies, beta_0)
        d_init = _kl_div(rho, sig0)

        max_ineq_violation = -1e9
        max_quad_violation = -1e9
        max_env_violation = -1e9
        d_final = 0.0
        env_final = 0.0

        def rhs_ode(t_cur, p_cur):
            b_cur = beta_0 + beta_dot * t_cur
            _, _, _, sig_cur = _gibbs_stats(energies, b_cur)
            return 2.0 * alpha_sec * (sig_cur - p_cur)

        for step in range(n_steps + 1):
            t_cur = step * dt
            b_cur = beta_0 + beta_dot * t_cur
            _, mean_h, _, sig_cur = _gibbs_stats(energies, b_cur)
            d_cur = _kl_div(rho, sig_cur)
            # Exact analytic time derivative of D(rho_t || sigma(beta(t))):
            # dD/dt = sum_i rho_dot_i (ln rho_i - ln sigma_i) + beta_dot * sum_i rho_i (E_i - <H>_beta)
            rho_dot = rhs_ode(t_cur, rho)
            ep_cur = -float(np.sum(rho_dot * np.log(rho / sig_cur)))
            drive_cur = beta_dot * float(np.sum(rho * (energies - mean_h)))
            dd_dt = -ep_cur + drive_cur

            u_plus = beta_dot / alpha_sec
            psi_plus = _psi_direct(energies, b_cur, u_plus)
            bound_exact = -alpha_sec * d_cur + alpha_sec * psi_plus
            bound_quad = 0.5 * v_max * (u_plus ** 2)

            max_ineq_violation = max(max_ineq_violation, dd_dt - bound_exact)
            max_quad_violation = max(max_quad_violation, psi_plus - bound_quad)

            env_t = (
                math.exp(-alpha_sec * t_cur) * d_init
                + (1.0 - math.exp(-alpha_sec * t_cur)) * bound_quad
            )
            max_env_violation = max(max_env_violation, d_cur - env_t)
            if step == n_steps:
                d_final = d_cur
                env_final = env_t
            else:
                k1 = rhs_ode(t_cur, rho)
                k2 = rhs_ode(t_cur + 0.5 * dt, rho + 0.5 * dt * k1)
                k3 = rhs_ode(t_cur + 0.5 * dt, rho + 0.5 * dt * k2)
                k4 = rhs_ode(t_cur + dt, rho + dt * k3)
                rho = rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                rho = rho / float(np.sum(rho))

        assert max_ineq_violation <= 1e-12
        assert max_quad_violation <= 1e-12
        assert max_env_violation <= 1e-10
        ode_results[mode] = {
            "beta_0": beta_0,
            "beta_dot": beta_dot,
            "u_plus": beta_dot / alpha_sec,
            "d_init": d_init,
            "d_final": d_final,
            "envelope_final": env_final,
            "max_diff_ineq_violation": max_ineq_violation,
            "max_quad_bound_violation": max_quad_violation,
            "max_integrated_env_violation": max_env_violation,
        }

    # 3. Rapid-cooling UV divergence when u = +beta_dot / alpha_sec >= beta on truncated harmonic ladder
    beta_uv = 1.0
    u_crit = 1.35  # u > beta_uv => beta - u = -0.35 < 0 (UV breakdown for +u, finite for -u!)
    uv_rows = []
    for k_trunc in [20, 40, 80, 160]:
        ho_levels = np.arange(k_trunc, dtype=np.float64)
        psi_pos = _psi_direct(ho_levels, beta_uv, +u_crit)
        psi_neg = _psi_direct(ho_levels, beta_uv, -u_crit)
        uv_rows.append({
            "k_trunc": k_trunc,
            "psi_plus_u": psi_pos,
            "psi_plus_over_k": psi_pos / k_trunc,
            "psi_minus_u": psi_neg,
        })
    # Verify linear blow-up with slope (u_crit - beta_uv) = 0.35 for +u, while -u plateaus
    slope_uv = (uv_rows[-1]["psi_plus_u"] - uv_rows[-2]["psi_plus_u"]) / (
        uv_rows[-1]["k_trunc"] - uv_rows[-2]["k_trunc"]
    )
    assert abs(slope_uv - (u_crit - beta_uv)) < 1e-3
    assert abs(uv_rows[-1]["psi_minus_u"] - uv_rows[-2]["psi_minus_u"]) < 1e-12

    # 4. Generalized theta in (0, 2) MLSI-DV tracking at theta = 1.5 with beta_dot / alpha in (beta, 1.5*beta)
    #    on the truncated harmonic ladder E_k = k:
    #    Splitting EP >= 2*alpha*D = (2-theta)*alpha*D + theta*alpha*D yields
    #      dD/dt <= -(2 - theta)*alpha*D + theta*alpha*psi_beta(beta_dot / (theta*alpha)).
    #    At beta = 1.0, alpha = 1.0, beta_dot = 1.35 in (beta, 1.5*beta):
    #      - theta = 1.0 gives u = 1.35 > beta => psi_1(1.35) diverges linearly in K (UV breakdown);
    #      - theta = 1.5 gives u = 1.35 / 1.5 = 0.90 < beta => psi_1(0.90) converges exponentially in K
    #        to the exact continuum harmonic-oscillator limit ln((1-e^-1)/(1-e^-0.1)) - 0.90*e^-1/(1-e^-1)!
    theta_gen = 1.5
    u_theta = u_crit / theta_gen  # = 0.90 < 1.0
    psi_theta_exact = math.log((1.0 - math.exp(-beta_uv)) / (1.0 - math.exp(-(beta_uv - u_theta)))) - (
        u_theta * math.exp(-beta_uv) / (1.0 - math.exp(-beta_uv))
    )
    theta_rows = []
    for k_trunc in [20, 40, 80, 160]:
        ho_levels = np.arange(k_trunc, dtype=np.float64)
        psi_th = _psi_direct(ho_levels, beta_uv, u_theta)
        env_th = (theta_gen / (2.0 - theta_gen)) * psi_th
        theta_rows.append({
            "k_trunc": k_trunc,
            "psi_theta15": psi_th,
            "abs_err_vs_continuum": abs(psi_th - psi_theta_exact),
            "ss_envelope_theta15": env_th,
        })
    assert theta_rows[-1]["abs_err_vs_continuum"] < 1e-6

    # Direct RK4 ODE verification of the theta = 1.5 tracking inequality on E_k = k (K = 160)
    ho_160 = np.arange(160, dtype=np.float64)
    alpha_th = 1.0
    bdot_th = u_crit * alpha_th  # = 1.35, so bdot/alpha = 1.35 in (1.0, 1.5)
    t_th_end = 0.40
    n_th_steps = 200
    dt_th = t_th_end / n_th_steps
    _, _, _, rho_th = _gibbs_stats(ho_160, beta_uv + 0.10)
    max_theta15_viol = -1e9
    for st in range(n_th_steps + 1):
        t_c = st * dt_th
        b_c = beta_uv + bdot_th * t_c
        _, mh_c, _, sig_c = _gibbs_stats(ho_160, b_c)
        d_c = _kl_div(rho_th, sig_c)
        rdot = 2.0 * alpha_th * (sig_c - rho_th)
        ep_c = -float(np.sum(rdot * np.log(np.maximum(rho_th, 1e-300) / np.maximum(sig_c, 1e-300))))
        dd_c = -ep_c + bdot_th * float(np.sum(rho_th * (ho_160 - mh_c)))
        psi_c = _psi_direct(ho_160, b_c, bdot_th / (theta_gen * alpha_th))
        ub_c = -(2.0 - theta_gen) * alpha_th * d_c + theta_gen * alpha_th * psi_c
        max_theta15_viol = max(max_theta15_viol, dd_c - ub_c)
        if st < n_th_steps:
            def _rhs_th(tc, pc):
                _, _, _, sc = _gibbs_stats(ho_160, beta_uv + bdot_th * tc)
                return 2.0 * alpha_th * (sc - pc)
            k1 = _rhs_th(t_c, rho_th)
            k2 = _rhs_th(t_c + 0.5 * dt_th, rho_th + 0.5 * dt_th * k1)
            k3 = _rhs_th(t_c + 0.5 * dt_th, rho_th + 0.5 * dt_th * k2)
            k4 = _rhs_th(t_c + dt_th, rho_th + dt_th * k3)
            rho_th = rho_th + (dt_th / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            rho_th /= float(np.sum(rho_th))
    assert max_theta15_viol <= 1e-11

    return {
        "max_psi_identity_err": max_id_err,
        "v_max_interval": v_max,
        "identity_cases": identity_cases,
        "ode_trajectories": ode_results,
        "rapid_cooling_uv_slope": slope_uv,
        "expected_uv_slope": u_crit - beta_uv,
        "uv_breakdown_rows": uv_rows,
        "theta15_tracking": {
            "theta": theta_gen,
            "beta": beta_uv,
            "beta_dot_over_alpha": u_crit,
            "u_scaled": u_theta,
            "psi_continuum_exact": psi_theta_exact,
            "ss_envelope_continuum": (theta_gen / (2.0 - theta_gen)) * psi_theta_exact,
            "max_ode_diff_ineq_violation": max_theta15_viol,
            "k_trunc_rows": theta_rows,
        },
    }


def verify_simultaneous_separation_and_counterexamples():
    """Verify simultaneous hyperfinite separation scaling and all 3 sharp failure counterexamples."""
    # Single-mode reference Hamiltonian h_1 = diag(0, 1) on [beta_min, beta_max] = [0.5, 2.0]
    h_single = np.array([0.0, 1.0], dtype=np.float64)
    beta_a = 1.0
    alpha_sec = 1.0
    gamma_evap = 0.5

    # Exact variance bounds on [0.5, 2.0]: Var_beta(h_1) = exp(-beta)/(1 + exp(-beta))^2 is strictly decreasing
    v_minus = _gibbs_stats(h_single, 2.0)[2]
    v_plus = _gibbs_stats(h_single, 0.5)[2]

    n_vals = [4, 8, 16, 32, 64]
    sep_rows = []
    for n in n_vals:
        m_dec = n ** 4
        m_o = n
        d_beta = 1.0 / n
        beta_b = beta_a + d_beta
        beta_dot_abs = gamma_evap / (n ** 4)

        # Exact single-mode fidelity and relative entropy between beta_a and beta_b
        lz_a, _, _, p_a = _gibbs_stats(h_single, beta_a)
        lz_b, _, _, p_b = _gibbs_stats(h_single, beta_b)
        lz_mid, _, _, _ = _gibbs_stats(h_single, 0.5 * (beta_a + beta_b))
        log_f1 = lz_mid - 0.5 * (lz_a + lz_b)
        d1 = _kl_div(p_a, p_b)
        # Exact Bures / Petz-Fisher length for M_dec identical modes:
        # L_glob = (1/2) sqrt(M_dec) * int_{beta_a}^{beta_b} sqrt(Var_s(h_1)) ds
        l1_int, _ = quad(lambda s: 0.5 * math.sqrt(_gibbs_stats(h_single, s)[2]), beta_a, beta_b)
        l_glob = math.sqrt(m_dec) * float(l1_int)
        l_glob_lb = 0.5 * math.sqrt(v_minus * m_dec) * d_beta

        f_glob = math.exp(m_dec * log_f1)
        f_glob_ub = 4.0 / (v_minus * m_dec * (d_beta ** 2))

        d_o = m_o * d1
        d_o_ub = 0.5 * v_plus * m_o * (d_beta ** 2)
        f_o = math.exp(m_o * log_f1)
        f_o_lb = 1.0 - math.sqrt(v_plus * m_o * (d_beta ** 2))

        # Exact quadratic tracking bound: D_track <= v_+ * gamma_evap^2 / (2 * alpha_sec^2 * M_dec)
        # Also exact single-step psi_beta bound: M_dec * psi_{beta_a}(-beta_dot_abs / alpha_sec)
        d_track_exact_psi = m_dec * _psi_direct(h_single, beta_a, -beta_dot_abs / alpha_sec)
        d_track_ub = (v_plus * (gamma_evap ** 2)) / (2.0 * (alpha_sec ** 2) * m_dec)

        assert l_glob >= l_glob_lb - 1e-12
        assert f_glob <= f_glob_ub + 1e-15
        assert d_o <= d_o_ub + 1e-15
        assert f_o >= f_o_lb - 1e-15
        assert d_track_exact_psi <= d_track_ub + 1e-15

        sep_rows.append({
            "n": n,
            "m_dec": m_dec,
            "m_o": m_o,
            "delta_beta": d_beta,
            "l_glob": l_glob,
            "l_glob_lb": l_glob_lb,
            "f_glob": f_glob,
            "f_glob_ub": f_glob_ub,
            "d_o": d_o,
            "d_o_ub": d_o_ub,
            "f_o": f_o,
            "f_o_lb": f_o_lb,
            "d_track_psi": d_track_exact_psi,
            "d_track_ub": d_track_ub,
        })

    # Verify asymptotic monotonicity & convergence targets across n=4..64
    assert sep_rows[-1]["l_glob"] > sep_rows[0]["l_glob"] * 10.0
    assert sep_rows[-1]["f_glob"] < 1e-6 and sep_rows[-1]["f_glob_ub"] < 0.01
    assert sep_rows[-1]["d_o"] < 0.005 and sep_rows[-1]["f_o"] > 0.995
    assert sep_rows[-1]["d_track_ub"] < 1e-6

    # Counterexample (i): Gapped freeze-out v_- = n^-4
    # Concrete two-level mode h_gap = diag(0, E_n) where Var_{beta_a}(h_gap) = n^-4.
    # For E >> 1: Var(h_gap) ~ E^2 * exp(-beta_a * E), solve exactly by bisection on E > 2.
    ce1_rows = []
    for n in n_vals:
        m_dec = n ** 4
        d_beta = 1.0 / n
        target_var = 1.0 / (n ** 4)
        lo_e, hi_e = 2.0, 40.0
        for _ in range(80):
            mid = 0.5 * (lo_e + hi_e)
            if _gibbs_stats([0.0, mid], beta_a)[2] > target_var:
                lo_e = mid
            else:
                hi_e = mid
        e_gap = 0.5 * (lo_e + hi_e)
        var_gap = _gibbs_stats([0.0, e_gap], beta_a)[2]
        lz_a = _gibbs_stats([0.0, e_gap], beta_a)[0]
        lz_b = _gibbs_stats([0.0, e_gap], beta_a + d_beta)[0]
        lz_m = _gibbs_stats([0.0, e_gap], beta_a + 0.5 * d_beta)[0]
        f_glob_gap = math.exp(m_dec * (lz_m - 0.5 * (lz_a + lz_b)))
        ce1_rows.append({
            "n": n,
            "e_gap": e_gap,
            "var_single": var_gap,
            "v_minus_m_dec_db2": var_gap * m_dec * (d_beta ** 2),
            "f_glob": f_glob_gap,
        })
    assert ce1_rows[-1]["f_glob"] > 0.9999

    # Counterexample (ii): Critical blow-up v_+ = n^4
    # Concrete latent-heat critical 2-state cluster: E = [0, 2*n^2], log_deg = [0, beta_a * 2*n^2],
    # giving exact p_0 = p_1 = 1/2 at beta_a and Var_{beta_a}(h) = n^4.
    ce2_rows = []
    for n in n_vals:
        m_dec = n ** 4
        m_o = n
        d_beta = 1.0 / n
        beta_dot_abs = gamma_evap / (n ** 4)
        e_crit = np.array([0.0, 2.0 * (n ** 2)], dtype=np.float64)
        ld_crit = np.array([0.0, beta_a * 2.0 * (n ** 2)], dtype=np.float64)
        lz_a, _, var_c, p_a = _gibbs_stats(e_crit, beta_a, log_deg=ld_crit)
        lz_b, _, _, p_b = _gibbs_stats(e_crit, beta_a + d_beta, log_deg=ld_crit)
        lz_m, _, _, _ = _gibbs_stats(e_crit, beta_a + 0.5 * d_beta, log_deg=ld_crit)
        d_o_crit = m_o * _kl_div(p_a, p_b)
        f_o_crit = math.exp(m_o * (lz_m - 0.5 * (lz_a + lz_b)))
        # Tracking bound quadratic term v_+ * gamma_evap^2 / (2 * alpha_sec^2 * M_dec):
        # At v_+ = M_dec, alpha_sec = 1: equals 1/8 = 0.125 for gamma_evap = 0.5 vs 1/2 = 0.500 for gamma_evap = 1.0!
        d_track_quad = (var_c * (gamma_evap ** 2)) / (2.0 * (alpha_sec ** 2) * m_dec)
        d_track_quad_g1 = (var_c * (1.0 ** 2)) / (2.0 * (alpha_sec ** 2) * m_dec)
        d_track_psi = m_dec * _psi_direct(e_crit, beta_a, -beta_dot_abs / alpha_sec, log_deg=ld_crit)
        ce2_rows.append({
            "n": n,
            "var_single": var_c,
            "d_o": d_o_crit,
            "f_o": f_o_crit,
            "d_track_psi": d_track_psi,
            "d_track_quad_const": d_track_quad,
            "d_track_quad_gamma1": d_track_quad_g1,
        })
    assert ce2_rows[-1]["d_o"] > 100.0
    assert ce2_rows[-1]["f_o"] < 1e-9
    assert abs(ce2_rows[-1]["d_track_quad_const"] - (gamma_evap ** 2) / (2.0 * (alpha_sec ** 2))) < 1e-12
    assert abs(ce2_rows[-1]["d_track_quad_gamma1"] - 0.5 / (alpha_sec ** 2)) < 1e-12

    # Counterexample (iii): Cross-barrier partial-deconfinement collapse alpha_glob = n^-2
    # D_track = Theta(1) fails to vanish because alpha_glob^2 * M_dec = n^-4 * n^4 = 1!
    # Here ce3_rows audits the short-time fixed-horizon tracking-lag control (s_end = 12,
    # endpoint gap Delta_beta = 3/n^2, non-vanishing f_glob -> exp(-9*V(1)/8) != 0), while
    # barrier_collapse_analytic_lag_audit immediately below explicitly contrasts BOTH that
    # short-time L=12 control AND the same-path global-separation + tracking-failure witness
    # L_n = 4n (Delta_beta = 1/n, f_glob -> 0, D_O -> 0, lag -> gamma^2 V(1) / 8 = Theta(1)).
    ce3_rows = []
    for n in n_vals:
        m_dec = n ** 4
        beta_dot_abs = gamma_evap / (n ** 4)
        alpha_glob = 1.0 / (n ** 2)
        d_track_ub = (v_plus * (gamma_evap ** 2)) / (2.0 * (alpha_glob ** 2) * m_dec)
        d_track_psi = m_dec * _psi_direct(h_single, beta_a, -beta_dot_abs / alpha_glob)
        # Direct RK4 integration in dimensionless time s = 2 alpha_glob t in [0, 12]
        # (transient exp(-12) < 1e-5; beta(s) starts at beta_a + 12 * (beta_dot_abs / (2 alpha_glob))
        # and heats linearly to beta_a at s = 12).
        s_end = 12.0
        n_rk = 240
        ds = s_end / n_rk
        db_ds = -beta_dot_abs / (2.0 * alpha_glob)
        b_start = beta_a - db_ds * s_end
        _, _, _, rho_ode = _gibbs_stats(h_single, b_start)
        for st in range(n_rk):
            s_cur = st * ds

            def _rhs_ce3(s_val, p_val):
                _, _, _, sig_val = _gibbs_stats(h_single, b_start + db_ds * s_val)
                return sig_val - p_val

            k1 = _rhs_ce3(s_cur, rho_ode)
            k2 = _rhs_ce3(s_cur + 0.5 * ds, rho_ode + 0.5 * ds * k1)
            k3 = _rhs_ce3(s_cur + 0.5 * ds, rho_ode + 0.5 * ds * k2)
            k4 = _rhs_ce3(s_cur + ds, rho_ode + ds * k3)
            rho_ode = rho_ode + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            rho_ode = rho_ode / float(np.sum(rho_ode))
        _, _, var_a, sig_end = _gibbs_stats(h_single, beta_a)
        d_lag_ode = m_dec * _kl_div(rho_ode, sig_end)
        # Asymptotic linear-response steady-state lag:
        # D_ss ~ (1/2) M_dec * Var(h_1) * (beta_dot / (2 alpha_glob))^2 = Var(h_1) * gamma_evap^2 / 8 = Theta(1)
        d_lag_asymp = 0.5 * m_dec * var_a * ((beta_dot_abs / (2.0 * alpha_glob)) ** 2)
        ce3_rows.append({
            "n": n,
            "alpha_glob": alpha_glob,
            "d_track_ub": d_track_ub,
            "d_track_psi": d_track_psi,
            "d_lag_ode_actual": d_lag_ode,
            "d_lag_steady_state": d_lag_asymp,
        })
    const_ub = v_plus * (gamma_evap ** 2) / 2.0
    const_lag = _gibbs_stats(h_single, beta_a)[2] * (gamma_evap ** 2) / 8.0
    assert abs(ce3_rows[-1]["d_track_ub"] - const_ub) < 1e-12
    assert abs(ce3_rows[-1]["d_lag_steady_state"] - const_lag) < 1e-12
    assert abs(ce3_rows[-1]["d_lag_ode_actual"] - const_lag) / const_lag < 1e-3
    assert ce3_rows[-1]["d_track_psi"] > 0.01

    # Analytic actual-lag verification for the independent-reset barrier-collapse model:
    #   p'(s) = q(beta(s)) - p(s), s = 2 alpha t in [0, L], a = gamma / (2 n^2), beta(s) = 1 + a (L - s),
    #   p(0) = q(1 + a L) => exact lag delta = p(L) - q(1) = -a * int_0^L exp(-u) V(1 + a u) du.
    # Compare exact asymptotic Theta(1) actual-lag limit (gamma^2 V(1) / 8) * (1 - exp(-L))^2 for BOTH
    # L = 12 (0.006144047412) and L_n = 4 n (0.006144122914) at gamma = 0.5 against direct numerical
    # integration at n = 64 (0.0061437586 and 0.0061438341), separating the actual-lag limit from the
    # non-vanishing MLSI-DV upper bound v_+ * gamma^2 / 2 = 0.029375464025 (~0.029375).
    def _q_eq_qubit(b_v):
        ex = math.exp(-b_v)
        return ex / (1.0 + ex)

    def _v_eq_qubit(b_v):
        qv = _q_eq_qubit(b_v)
        return qv * (1.0 - qv)

    def _kl_bern_cf(q_ref, delta_p):
        # Cancellation-free D_KL(Bern(q_ref + delta_p) || Bern(q_ref))
        x_v = delta_p / q_ref
        y_v = -delta_p / (1.0 - q_ref)

        def _phi_log(z_v):
            if abs(z_v) < 1.0e-3:
                return -(z_v * z_v) * (
                    0.5 - z_v / 3.0 + (z_v ** 2) / 4.0 - (z_v ** 3) / 5.0 + (z_v ** 4) / 6.0
                )
            return math.log1p(z_v) - z_v

        return (delta_p * delta_p) / (q_ref * (1.0 - q_ref)) + (q_ref + delta_p) * _phi_log(x_v) + (
            1.0 - q_ref - delta_p
        ) * _phi_log(y_v)

    n_bar = 64
    m_dec_bar = n_bar ** 4
    a_bar = gamma_evap / (2.0 * float(n_bar ** 2))
    q1_bar = _q_eq_qubit(1.0)
    v1_bar = _v_eq_qubit(1.0)
    asymp_inf_bar = (gamma_evap ** 2) * v1_bar / 8.0
    asymp_l12_bar = asymp_inf_bar * ((1.0 - math.exp(-12.0)) ** 2)

    barrier_lag_cases = {}
    p_end_bar = _gibbs_stats(h_single, 1.0)[3]
    asymp_f_glob_l12 = math.exp(-9.0 * v1_bar / 8.0)
    for case_key, l_hor, asymp_lim, path_role, asymp_f_lim in (
        (
            "fixed_L12",
            12.0,
            asymp_l12_bar,
            "short_time_fixed_L_tracking_lag_control_nonvanishing_f_glob",
            asymp_f_glob_l12,
        ),
        (
            "growing_Ln_4n",
            4.0 * float(n_bar),
            asymp_inf_bar,
            "same_path_global_separation_and_tracking_failure_witness",
            0.0,
        ),
    ):
        # 1) Direct exact integrating-factor quadrature for delta = p(L) - q(1)
        dp_quad, _ = quad(
            lambda u_v: -a_bar * math.exp(-u_v) * _v_eq_qubit(1.0 + a_bar * u_v),
            0.0,
            l_hor,
            epsabs=0.0,
            epsrel=1e-13,
            limit=200,
        )
        d_lag_quad = float(m_dec_bar) * _kl_bern_cf(q1_bar, float(dp_quad))
        # 2) Independent direct RK4 integration of the deviation ODE w'(s) = -w(s) - a V(1 + a(L - s)), w(0) = 0
        n_rk_bar = int(round(l_hor * 40))
        ds_bar = l_hor / float(n_rk_bar)
        w_rk = 0.0
        for st_b in range(n_rk_bar):
            s_b = st_b * ds_bar
            k1_w = -w_rk - a_bar * _v_eq_qubit(1.0 + a_bar * (l_hor - s_b))
            k2_w = -(w_rk + 0.5 * ds_bar * k1_w) - a_bar * _v_eq_qubit(1.0 + a_bar * (l_hor - (s_b + 0.5 * ds_bar)))
            k3_w = -(w_rk + 0.5 * ds_bar * k2_w) - a_bar * _v_eq_qubit(1.0 + a_bar * (l_hor - (s_b + 0.5 * ds_bar)))
            k4_w = -(w_rk + ds_bar * k3_w) - a_bar * _v_eq_qubit(1.0 + a_bar * (l_hor - (s_b + ds_bar)))
            w_rk = w_rk + (ds_bar / 6.0) * (k1_w + 2.0 * k2_w + 2.0 * k3_w + k4_w)
        d_lag_rk4_dev = float(m_dec_bar) * _kl_bern_cf(q1_bar, w_rk)
        rk4_vs_quad_err = abs(d_lag_rk4_dev - d_lag_quad)
        asymp_rel_diff = abs(d_lag_quad - asymp_lim) / asymp_lim
        assert rk4_vs_quad_err < 1.0e-10
        assert asymp_rel_diff < 1.0e-4
        assert d_lag_quad < const_ub
        # 3) Exact actual-path endpoint gap Delta_beta = a * L, global root-fidelity f_glob, and n-site local D_O
        delta_beta_path = a_bar * l_hor
        log_f_glob_path = float(m_dec_bar) * _log_f1_qubit_cf(1.0, 1.0 + delta_beta_path)
        f_glob_path = math.exp(log_f_glob_path)
        p_start_bar = _gibbs_stats(h_single, 1.0 + delta_beta_path)[3]
        d_o_path = float(n_bar) * _kl_div(p_end_bar, p_start_bar)
        barrier_lag_cases[case_key] = {
            "n": n_bar,
            "L": l_hor,
            "path_role": path_role,
            "a_rate": a_bar,
            "actual_endpoint_delta_beta": delta_beta_path,
            "log_f_glob_n64": log_f_glob_path,
            "f_glob_n64": f_glob_path,
            "asymp_f_glob_limit": asymp_f_lim,
            "d_o_n_site_n64": d_o_path,
            "asymp_d_o_limit": 0.0,
            "asymp_actual_lag_limit": asymp_lim,
            "direct_quad_n64": d_lag_quad,
            "direct_rk4_dev_n64": d_lag_rk4_dev,
            "rk4_vs_quad_abs_err": rk4_vs_quad_err,
            "asymp_rel_diff_n64": asymp_rel_diff,
            "upper_bound_over_actual_ratio": const_ub / asymp_lim,
        }

    assert abs(asymp_l12_bar - 0.006144047412) < 1.0e-11
    assert abs(asymp_inf_bar - 0.006144122914) < 1.0e-11
    assert abs(barrier_lag_cases["fixed_L12"]["direct_quad_n64"] - 0.0061437586) < 1.0e-9
    assert abs(barrier_lag_cases["growing_Ln_4n"]["direct_quad_n64"] - 0.0061438341) < 1.0e-9
    assert abs(barrier_lag_cases["growing_Ln_4n"]["actual_endpoint_delta_beta"] - 1.0 / float(n_bar)) < 1.0e-15
    assert abs(barrier_lag_cases["growing_Ln_4n"]["log_f_glob_n64"] - (-100.301242)) < 1.0e-5
    assert abs(barrier_lag_cases["growing_Ln_4n"]["d_o_n_site_n64"] - 0.00153233) < 1.0e-7
    assert barrier_lag_cases["growing_Ln_4n"]["f_glob_n64"] < 1.0e-40
    assert abs(barrier_lag_cases["fixed_L12"]["actual_endpoint_delta_beta"] - 3.0 / float(n_bar ** 2)) < 1.0e-15
    assert abs(barrier_lag_cases["fixed_L12"]["log_f_glob_n64"] - (-0.221151)) < 1.0e-5
    assert abs(asymp_f_glob_l12 - 0.8015656311) < 1.0e-9
    assert barrier_lag_cases["fixed_L12"]["f_glob_n64"] > 0.80
    assert barrier_lag_cases["fixed_L12"]["d_o_n_site_n64"] < 1.0e-5
    assert abs(const_ub - 0.029375464025) < 1.0e-11
    barrier_collapse_analytic = {
        "gamma_evap": gamma_evap,
        "V_at_beta1": v1_bar,
        "asymp_fixed_L12_log_f_glob": -9.0 * v1_bar / 8.0,
        "asymp_fixed_L12_f_glob": asymp_f_glob_l12,
        "mlsi_dv_nonvanishing_upper_bound": const_ub,
        "cases": barrier_lag_cases,
    }

    # Fixed-k-site local convergence to identical product state sigma_1^{\otimes k} (k = 5, n up to 256):
    # While global fidelity F_glob = exp(n^4 * log F_1) collapses to 0, any fixed-k local restriction
    # converges to the IDENTICAL local state sigma_{beta_a}^{\otimes k} (F_{k=5} = 0.999998 at n = 256)!
    fixed_k = 5
    fixed_k_rows = []
    for n_loc in (16, 64, 256):
        m_dec_loc = n_loc ** 4
        db_loc = 1.0 / float(n_loc)
        lz_a, _, _, p_a_loc = _gibbs_stats(h_single, beta_a)
        lz_b, _, _, p_b_loc = _gibbs_stats(h_single, beta_a + db_loc)
        lz_m, _, _, _ = _gibbs_stats(h_single, beta_a + 0.5 * db_loc)
        log_f1_loc = lz_m - 0.5 * (lz_a + lz_b)
        f_k_loc = math.exp(fixed_k * log_f1_loc)
        log_f_glob_loc = m_dec_loc * log_f1_loc
        f_glob_loc = math.exp(log_f_glob_loc) if log_f_glob_loc > -700.0 else 0.0
        # Exact total-variation / trace distance bound <= sqrt(1 - F_k^2)
        tv_k_ub = math.sqrt(max(0.0, 1.0 - f_k_loc * f_k_loc))
        fixed_k_rows.append({
            "n": n_loc,
            "k_sites": fixed_k,
            "f_k_local": f_k_loc,
            "tv_k_ub": tv_k_ub,
            "log_f_glob": log_f_glob_loc,
            "f_glob": f_glob_loc,
        })
    assert abs(fixed_k_rows[-1]["f_k_local"] - 0.999998) < 5e-7
    assert fixed_k_rows[-1]["f_glob"] < 1e-300

    # Direct physical-quantity contrast (distinguishing loose bounds from actual variance degeneration/blow-up):
    # (i) Loose-bound non-failure control: n^4 independent qubits (H_1 = diag(0, 1), beta_A = 1, beta_B = 1 + 1/n, n = 64)
    #     satisfy loose bounds v_- = n^-4 <= Var_beta(H_1) <= v_+ = n^4 on [0.5, 2.0], yet STILL yield
    #     log F_glob = -100.30124 -> -inf and D_O = 0.00153233 -> 0 (loose bounds alone do NOT force failure!).
    n_con = 64
    m_dec_con = n_con ** 4
    db_con = 1.0 / float(n_con)
    v_minus_loose = 1.0 / float(n_con ** 4)
    v_plus_loose = float(n_con ** 4)
    assert v_minus_loose < v_minus and v_plus < v_plus_loose
    lz_a_q, _, var_a_q, p_a_q = _gibbs_stats(h_single, beta_a)
    lz_b_q, _, _, p_b_q = _gibbs_stats(h_single, beta_a + db_con)
    lz_m_q, _, _, _ = _gibbs_stats(h_single, beta_a + 0.5 * db_con)
    log_f_glob_q64 = m_dec_con * (lz_m_q - 0.5 * (lz_a_q + lz_b_q))
    d_o_q64 = n_con * _kl_div(p_a_q, p_b_q)
    assert abs(log_f_glob_q64 - (-100.30124)) < 1e-4
    assert abs(d_o_q64 - 0.00153233) < 1e-7

    # (ii) Direct large-gap freeze-out upper bound on -log F_glob:
    #      Since Var_beta(h_gap) is decreasing for beta >= beta_a (E_gap >> 1), sup_{[beta_a, beta_b]} Var <= n^-4,
    #      giving 0 <= -log F_glob <= M_dec * (sup Var) * (Delta_beta)^2 / 8 = n^4 * n^-4 / (8 n^2) = 1/(8 n^2) -> 0,
    #      forcing F_glob >= exp(-1/(8 n^2)) -> 1!
    freeze_bound_rows = []
    for row_ce1 in ce1_rows:
        n_f = row_ce1["n"]
        e_g_f = row_ce1["e_gap"]
        max_var_iv = max(
            _gibbs_stats([0.0, e_g_f], float(bv))[2]
            for bv in np.linspace(beta_a, beta_a + 1.0 / float(n_f), 17)
        )
        assert max_var_iv <= (1.0 / float(n_f ** 4)) + 1e-15
        neg_log_f = -math.log(row_ce1["f_glob"])
        ub_direct = 1.0 / (8.0 * float(n_f ** 2))
        f_lb_direct = math.exp(-ub_direct)
        assert 0.0 <= neg_log_f <= ub_direct + 1e-15
        assert row_ce1["f_glob"] >= f_lb_direct - 1e-15
        freeze_bound_rows.append({
            "n": n_f,
            "max_var_on_interval": max_var_iv,
            "neg_log_f_glob": neg_log_f,
            "direct_ub_1_over_8n2": ub_direct,
            "f_glob_lb": f_lb_direct,
        })

    # (iii) Direct critical two-level exact formula D_O = n * ln(cosh(n)) -> inf,
    #       PLUS tensored ordinary qubit H_comb = H_crit ox I_2 + I_2 ox H_1 preserving uniform positive
    #       variance lower bound Var_beta(H_comb) >= v_- > 0 while violating ONLY the upper variance bound!
    d_o_crit_exact_64 = float(n_con) * (float(n_con) + math.log(0.5 * (1.0 + math.exp(-2.0 * n_con))))
    d_o_crit_err_64 = abs(ce2_rows[-1]["d_o"] - d_o_crit_exact_64)
    assert d_o_crit_err_64 < 1e-10
    e_ten = np.array([0.0, 1.0, 2.0 * (n_con ** 2), 2.0 * (n_con ** 2) + 1.0], dtype=np.float64)
    ld_ten = np.array([0.0, 0.0, beta_a * 2.0 * (n_con ** 2), beta_a * 2.0 * (n_con ** 2)], dtype=np.float64)
    lz_a_t, _, var_a_t, p_a_t = _gibbs_stats(e_ten, beta_a, log_deg=ld_ten)
    lz_b_t, _, _, p_b_t = _gibbs_stats(e_ten, beta_a + db_con, log_deg=ld_ten)
    lz_m_t, _, _, _ = _gibbs_stats(e_ten, beta_a + 0.5 * db_con, log_deg=ld_ten)
    var_min_ten = min(_gibbs_stats(e_ten, float(b_v), log_deg=ld_ten)[2] for b_v in np.linspace(0.5, 2.0, 151))
    d_o_ten_64 = float(n_con) * _kl_div(p_a_t, p_b_t)
    log_f_glob_ten_64 = float(m_dec_con) * (lz_m_t - 0.5 * (lz_a_t + lz_b_t))
    assert var_min_ten >= v_minus - 1e-12
    assert var_a_t > float(n_con ** 4)
    assert abs(d_o_ten_64 - (d_o_crit_exact_64 + d_o_q64)) < 1e-9
    assert log_f_glob_ten_64 < -1.0e5

    # Exact physical Popoviciu variance upper bound (ln d_n)^2/4 + 1/4 for H_comb = H_crit (x) I_2 + I_2 (x) H_1
    # with literal integer degeneracy d_n = ceil(exp(2 n^2)) (gap ln d_n; 0 <= ln d_n - 2 n^2 < exp(-2 n^2)):
    # strictly exceeds the abstract comparison scale v_+ = n^4 while bounding sup_beta Var_beta(H_comb) globally!
    abstract_v_plus_scale_64 = float(n_con ** 4)
    phys_var_ub_comb_64 = (float(2 * (n_con ** 2)) ** 2) / 4.0 + 0.25
    assert abstract_v_plus_scale_64 < var_a_t < phys_var_ub_comb_64
    literal_dn_checks = []
    for n_lit in (2, 3, 4):
        d_lit = int(math.ceil(math.exp(2.0 * float(n_lit ** 2))))
        ln_d_lit = math.log(float(d_lit))
        e_lit = np.array([0.0, 1.0, ln_d_lit, ln_d_lit + 1.0], dtype=np.float64)
        ld_lit = np.array([0.0, 0.0, ln_d_lit, ln_d_lit], dtype=np.float64)
        var_max_lit = max(_gibbs_stats(e_lit, float(bv), log_deg=ld_lit)[2] for bv in np.linspace(0.5, 2.0, 151))
        var_at1_lit = _gibbs_stats(e_lit, 1.0, log_deg=ld_lit)[2]
        phys_ub_lit = (ln_d_lit ** 2) / 4.0 + 0.25
        abs_scale_lit = float(n_lit ** 4)
        assert abs_scale_lit < var_at1_lit <= var_max_lit < phys_ub_lit
        literal_dn_checks.append({
            "n": n_lit,
            "d_n_int": d_lit,
            "ln_d_n": ln_d_lit,
            "abstract_v_plus_scale": abs_scale_lit,
            "actual_var_at_beta1": var_at1_lit,
            "actual_max_var_on_interval": var_max_lit,
            "exact_phys_var_ub": phys_ub_lit,
        })

    direct_contrasts = {
        "loose_bounds_qubits_n64": {
            "n": n_con,
            "v_minus_loose": v_minus_loose,
            "v_plus_loose": v_plus_loose,
            "actual_var_beta_a": var_a_q,
            "log_f_glob": log_f_glob_q64,
            "d_o": d_o_q64,
        },
        "freezeout_direct_bound_rows": freeze_bound_rows,
        "critical_exact_and_tensored_n64": {
            "n": n_con,
            "d_o_crit_exact_n_log_cosh_n": d_o_crit_exact_64,
            "d_o_crit_abs_err": d_o_crit_err_64,
            "tensored_min_var_on_interval": var_min_ten,
            "tensored_var_at_beta_a": var_a_t,
            "abstract_v_plus_scale": abstract_v_plus_scale_64,
            "exact_phys_var_ub_comb": phys_var_ub_comb_64,
            "exact_phys_var_ub_formula": "(ln d_n)^2 / 4 + 1/4",
            "literal_dn_small_n_checks": literal_dn_checks,
            "tensored_d_o": d_o_ten_64,
            "tensored_log_f_glob": log_f_glob_ten_64,
        },
    }

    return {
        "v_minus": v_minus,
        "v_plus": v_plus,
        "simultaneous_separation": sep_rows,
        "fixed_k_local_convergence": fixed_k_rows,
        "counterexample_gapped_freezeout": ce1_rows,
        "counterexample_critical_blowup": ce2_rows,
        "counterexample_barrier_collapse": ce3_rows,
        "barrier_collapse_analytic_lag_audit": barrier_collapse_analytic,
        "direct_physical_contrasts": direct_contrasts,
    }


def main():
    print("=== HYPERFINITE FOLIATION SEPARATION & CORRECTED MLSI-DV VERIFICATION ===")
    mlsi = verify_mlsi_dv_and_uv_breakdown()
    print(f"[PASS] Three-way psi_beta(+u) identity max err = {mlsi['max_psi_identity_err']:.2e}")
    for mode, r in mlsi["ode_trajectories"].items():
        print(
            f"[PASS] ODE {mode:12s} (u={r['u_plus']:+.2f}): D_final={r['d_final']:.5e} <= env={r['envelope_final']:.5e} "
            f"(max_ineq_viol={r['max_diff_ineq_violation']:+.2e})"
        )
    print(
        f"[PASS] Rapid-cooling UV breakdown (+u > beta): slope={mlsi['rapid_cooling_uv_slope']:.5f} "
        f"(exact={mlsi['expected_uv_slope']:.5f}) vs bounded -u={mlsi['uv_breakdown_rows'][-1]['psi_minus_u']:.5f}"
    )
    th15 = mlsi["theta15_tracking"]
    print(
        f"[PASS] Generalized theta=1.5 MLSI-DV (beta_dot/alpha={th15['beta_dot_over_alpha']:.2f} in (beta,1.5*beta) on E_k=k): "
        f"psi_1(0.90)={th15['k_trunc_rows'][-1]['psi_theta15']:.6f} (continuum={th15['psi_continuum_exact']:.6f}, "
        f"err={th15['k_trunc_rows'][-1]['abs_err_vs_continuum']:.2e}, ODE max_viol={th15['max_ode_diff_ineq_violation']:+.2e})"
    )

    sep = verify_simultaneous_separation_and_counterexamples()
    print("\n--- Simultaneous Separation Scaling (M_dec=n^4, M_O=n, Delta_beta=1/n, |beta_dot|=gamma/n^4) ---")
    for r in sep["simultaneous_separation"]:
        print(
            f"  n={r['n']:2d}: L_glob={r['l_glob']:6.2f} | F_glob={r['f_glob']:.3e}<={r['f_glob_ub']:.3e} | "
            f"D_O={r['d_o']:.3e} | F_O={r['f_o']:.6f}>={r['f_o_lb']:.6f} | D_track<={r['d_track_ub']:.3e}"
        )
    fk_end = sep["fixed_k_local_convergence"][-1]
    print(
        f"[PASS] Fixed k={fk_end['k_sites']}-site local convergence to identical sigma_1^(x{fk_end['k_sites']}): "
        f"n={fk_end['n']} gives F_{{k=5}}={fk_end['f_k_local']:.6f} (TV<={fk_end['tv_k_ub']:.4e}) while log(F_glob)={fk_end['log_f_glob']:.1f} (F_glob={fk_end['f_glob']:.1e})"
    )

    print("\n--- Three Sharp Failure Counterexamples (n=64) ---")
    c1 = sep["counterexample_gapped_freezeout"][-1]
    c2 = sep["counterexample_critical_blowup"][-1]
    c3 = sep["counterexample_barrier_collapse"][-1]
    dpc = sep["direct_physical_contrasts"]
    lbq = dpc["loose_bounds_qubits_n64"]
    fzb = dpc["freezeout_direct_bound_rows"][-1]
    ct64 = dpc["critical_exact_and_tensored_n64"]
    print(
        f"  (i)   Gapped freeze-out (v_-=n^-4):  F_glob(64) = {c1['f_glob']:.8f} -> 1 "
        f"(direct bound: 0 <= -log F_glob = {fzb['neg_log_f_glob']:.4e} <= 1/(8 n^2) = {fzb['direct_ub_1_over_8n2']:.4e})"
    )
    print(
        f"  (ii)  Critical blow-up  (v_+=n^4):   D_O(64) = {c2['d_o']:.6f} (= n*ln(cosh n), err={ct64['d_o_crit_abs_err']:.1e}), "
        f"F_O(64) = {c2['f_o']:.2e}, D_track_quad(gamma=0.5) = {c2['d_track_quad_const']:.5f} (1/8) "
        f"vs D_track_quad(gamma=1.0) = {c2['d_track_quad_gamma1']:.5f} (1/2)"
    )
    print(
        f"  (iii) Barrier collapse  (a=n^-2):    D_track_ub(64, gamma=0.5) = {c3['d_track_ub']:.6f}, "
        f"D_lag_ODE(64) = {c3['d_lag_ode_actual']:.6f} vs asymp {c3['d_lag_steady_state']:.6f} = Theta(1)"
    )
    bca = sep["barrier_collapse_analytic_lag_audit"]
    b_l12 = bca["cases"]["fixed_L12"]
    b_l4n = bca["cases"]["growing_Ln_4n"]
    print(
        f"        Analytic actual-lag limit (gamma^2 V(1)/8)*(1-e^-L)^2 vs direct integration at n=64 "
        f"(separated from non-vanishing upper bound {bca['mlsi_dv_nonvanishing_upper_bound']:.6f}):"
    )
    print(
        f"        L_n=4n [same-path global-sep + tracking-fail, Delta_beta=1/n]: "
        f"ln f_glob(64)={b_l4n['log_f_glob_n64']:.6f} (f_glob->0), D_O(64)={b_l4n['d_o_n_site_n64']:.8f} (->0), "
        f"lag quad(n=64)={b_l4n['direct_quad_n64']:.10f} vs asymp={b_l4n['asymp_actual_lag_limit']:.10f} "
        f"(RK4 dev err={b_l4n['rk4_vs_quad_abs_err']:.2e}, ub/actual={b_l4n['upper_bound_over_actual_ratio']:.4f}x)"
    )
    print(
        f"        L=12   [short-time tracking control ONLY, Delta_beta=3/n^2]: "
        f"ln f_glob(64)={b_l12['log_f_glob_n64']:.6f} (f_glob(64)={b_l12['f_glob_n64']:.10f} -> "
        f"exp(-9*V(1)/8)={b_l12['asymp_f_glob_limit']:.10f} != 0), D_O(64)={b_l12['d_o_n_site_n64']:.4e} (->0), "
        f"lag quad(n=64)={b_l12['direct_quad_n64']:.10f} vs asymp={b_l12['asymp_actual_lag_limit']:.10f} "
        f"(RK4 dev err={b_l12['rk4_vs_quad_abs_err']:.2e}, ub/actual={b_l12['upper_bound_over_actual_ratio']:.4f}x)"
    )
    print("\n--- Direct Physical-Quantity Contrasts (n=64) ---")
    print(
        f"  [PASS] Loose bounds non-failure (n^4 qubits, H_1=diag(0,1), v_-=n^-4 < Var={lbq['actual_var_beta_a']:.5f} < v_+=n^4): "
        f"log F_glob = {lbq['log_f_glob']:.5f} -> -inf, D_O = {lbq['d_o']:.8f} -> 0"
    )
    print(
        f"  [PASS] Tensored critical+qubit (isolating upper-bound failure only): "
        f"min_beta Var = {ct64['tensored_min_var_on_interval']:.6f} >= v_-={sep['v_minus']:.6f}, "
        f"abstract v_+=n^4={ct64['abstract_v_plus_scale']:.2f} < Var(beta_A)={ct64['tensored_var_at_beta_a']:.6f} "
        f"< exact phys UB (ln d_n)^2/4+1/4={ct64['exact_phys_var_ub_comb']:.2f}, "
        f"D_O = {ct64['tensored_d_o']:.6f} -> inf, log F_glob = {ct64['tensored_log_f_glob']:.2f} -> -inf"
    )

    summary = {
        "script": "verify_hyperfinite_foliation_separation.py",
        "mlsi_dv_and_uv": mlsi,
        "separation_and_counterexamples": sep,
        "all_checks_passed": bool(
            mlsi["max_psi_identity_err"] < 1e-12
            and abs(mlsi["rapid_cooling_uv_slope"] - mlsi["expected_uv_slope"]) < 1e-3
            and th15["k_trunc_rows"][-1]["abs_err_vs_continuum"] < 1e-6
            and th15["max_ode_diff_ineq_violation"] <= 1e-11
            and sep["simultaneous_separation"][-1]["f_glob"] < 1e-6
            and sep["simultaneous_separation"][-1]["f_o"] > 0.995
            and sep["simultaneous_separation"][-1]["d_track_ub"] < 1e-6
            and abs(fk_end["f_k_local"] - 0.999998) < 5e-7
            and fk_end["f_glob"] < 1e-300
            and c1["f_glob"] > 0.9999
            and c2["f_o"] < 1e-9
            and abs(c2["d_track_quad_const"] - 0.125) < 1e-12
            and abs(c2["d_track_quad_gamma1"] - 0.5) < 1e-12
            and c3["d_lag_ode_actual"] > 1e-3
            and abs(c3["d_lag_ode_actual"] - c3["d_lag_steady_state"]) / c3["d_lag_steady_state"] < 1e-3
            and abs(b_l12["asymp_actual_lag_limit"] - 0.006144047412) < 1e-11
            and abs(b_l4n["asymp_actual_lag_limit"] - 0.006144122914) < 1e-11
            and abs(b_l12["direct_quad_n64"] - 0.0061437586) < 1e-9
            and abs(b_l4n["direct_quad_n64"] - 0.0061438341) < 1e-9
            and b_l12["rk4_vs_quad_abs_err"] < 1e-10
            and b_l4n["rk4_vs_quad_abs_err"] < 1e-10
            and abs(b_l4n["log_f_glob_n64"] - (-100.301242)) < 1e-5
            and abs(b_l4n["d_o_n_site_n64"] - 0.00153233) < 1e-7
            and abs(b_l12["log_f_glob_n64"] - (-0.221151)) < 1e-5
            and abs(b_l12["asymp_f_glob_limit"] - 0.8015656311) < 1e-9
            and b_l12["f_glob_n64"] > 0.80
            and ct64["abstract_v_plus_scale"] < ct64["tensored_var_at_beta_a"] < ct64["exact_phys_var_ub_comb"]
            and abs(lbq["log_f_glob"] - (-100.30124)) < 1e-4
            and abs(lbq["d_o"] - 0.00153233) < 1e-7
            and fzb["neg_log_f_glob"] <= fzb["direct_ub_1_over_8n2"] + 1e-15
            and ct64["d_o_crit_abs_err"] < 1e-10
            and ct64["tensored_min_var_on_interval"] >= sep["v_minus"] - 1e-12
            and ct64["tensored_d_o"] > 4000.0
        ),
    }
    print("JSON_SUMMARY_START")
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=True))
    print("JSON_SUMMARY_END")


if __name__ == "__main__":
    main()
