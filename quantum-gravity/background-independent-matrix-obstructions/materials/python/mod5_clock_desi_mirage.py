#!/usr/bin/env python3
"""
Paper 9 Production Module 5 (`mod5_clock_desi_mirage.py`):
  Observational Cosmology & Emergent Gravity Audits — Theorem 4 (Weyl-Invariant Cosmological-Clock
  Sum Rule No-Go, Late-Time & Exact coth(tau) Transient Audit, Flat-Patch k=0 Ermakov-Duffing &
  Branch Dichotomy, Hierarchy Inversion with Corrected L_UV,G Length Exponent, Mirage Corrections,
  Official Full-Precision Cobaya DESI DR2/DR1 BAO Fits, and Isolated Category A Benchmark):
    - Uses direct arXiv .tex-verified conventions:
      * arXiv:2609.08955 (Sec. 4.3.2): unshifted eps = -1/4, a(t) ~ t, rho ~ a^{4/5},
        alphadot/alpha = -(8/5) H_G, Gdot/G = +(46/15) H_G.
      * arXiv:2601.08031 Eq. (3.44): eps = -5/8 (constant V_0) and eps = -27/28 (rotating K);
        Eqs. (2.44)-(2.48): L_{UV,G}^2 = alpha_bg^2 e^{3 tau/2}/r^2 => L_{UV,G} ~ e^{(3/4+eps)tau}.
    - Loads official published Cobaya DESI DR2 (13 pts) & DR1 (12 pts) full-precision mean and
      covariance matrices (plus rounded Table 4/Table 1 cross-checks), scale-free Alcock-Paczynski
      D_M/D_H audits, and the p=-1/3 H3 conformal-frame counterexample.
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
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize, minimize_scalar
from scipy.special import ndtri_exp
from scipy.stats import chi2

AU_KM = 149597870.7
PC_KM = (648000.0 / math.pi) * AU_KM
MPC_KM = 1.0e6 * PC_KM
JULIAN_YEAR_S = 365.25 * 86400.0

H0_KM_S_MPC = 67.36
H0_PER_YR = (H0_KM_S_MPC / MPC_KM) * JULIAN_YEAR_S

MESSENGER_GDOT_BOUND = 4.0e-14
LLR_GDOT_MEAN = 7.1e-14
LLR_GDOT_SIGMA = 7.6e-14
FILZINGER_ALPHADOT_BOUND = 1.0e-18  # conservative benchmark; published PTB value (Filzinger 2023 Eq. 9) is (1.8 +/- 2.5)e-19 yr^-1
FILZINGER_PUBLISHED_MEAN = 1.8e-19
FILZINGER_PUBLISHED_SIGMA = 2.5e-19


def gaussian_sigma_from_chi2(chi2_val, dof):
    if chi2_val <= 0.0 or dof <= 0:
        return 0.0, 1.0
    log_p = float(chi2.logsf(chi2_val, dof))
    if not math.isfinite(log_p):
        k2 = 0.5 * float(dof)
        x2 = 0.5 * float(chi2_val)
        series = 1.0 + (k2 - 1.0) / x2 + (k2 - 1.0) * (k2 - 2.0) / (x2 ** 2)
        log_p = -x2 + (k2 - 1.0) * math.log(x2) - math.lgamma(k2) + math.log(max(series, 1.0))
    p_val = float(math.exp(log_p)) if log_p > -700.0 else 0.0
    if log_p >= -1e-15:
        return 0.0, 1.0
    log_half_p = log_p - math.log(2.0)
    sigma = float(-ndtri_exp(log_half_p))
    if not math.isfinite(sigma):
        L = -log_half_p
        sigma = math.sqrt(2.0 * L - math.log(4.0 * math.pi * L))
    assert math.isfinite(sigma) and sigma >= 0.0
    return sigma, p_val


def audit_weyl_invariance_and_k_minus_1():
    t, c_sym = sp.symbols("t c", real=True)
    a = sp.Function("a")(t)
    GN = sp.Function("G_N")(t)
    aYM = sp.Function("alpha_YM")(t)
    Om = sp.Function("Omega")(t)

    a_t = Om * a
    GN_t = (Om ** 2) * GN
    aYM_t = aYM

    ratio_diff = sp.simplify(GN_t / (a_t ** 2) - GN / (a ** 2))
    aYM_diff = sp.simplify(aYM_t - aYM)

    H = sp.diff(a, t) / a
    H_t = sp.diff(a_t, t) / (Om * a_t)
    gdot_g = sp.diff(GN, t) / GN
    gdot_g_t = sp.diff(GN_t, t) / (Om * GN_t)
    adot_a = sp.diff(aYM, t) / aYM
    adot_a_t = sp.diff(aYM_t, t) / (Om * aYM_t)

    lhs_t = sp.simplify(gdot_g_t + c_sym * adot_a_t - 2 * H_t)
    lhs_orig = sp.simplify((gdot_g + c_sym * adot_a - 2 * H) / Om)
    sum_rule_weyl_diff = sp.simplify(lhs_t - lhs_orig)
    weyl_exact = bool(ratio_diff == 0 and aYM_diff == 0 and sum_rule_weyl_diff == 0)

    ts = np.linspace(0.5, 4.0, 15)
    max_num_weyl_err = 0.0
    for c_val in [2.0 / 3.0, 0.5, -0.4, 0.2]:
        for t0 in ts:
            a_v = 1.2 * math.exp(0.75 * t0) + 0.3 * t0 ** 2
            ap_v = 0.9 * math.exp(0.75 * t0) + 0.6 * t0
            g_v = 2.1 * math.exp(1.1 * t0) * (1.0 + 0.2 * math.cos(t0))
            gp_v = 2.1 * math.exp(1.1 * t0) * (1.1 * (1.0 + 0.2 * math.cos(t0)) - 0.2 * math.sin(t0))
            al_v = 0.08 * math.exp(-0.5 * t0) + 0.02
            alp_v = -0.04 * math.exp(-0.5 * t0)
            Om_v = 1.5 + 0.4 * math.sin(1.7 * t0) + 0.25 * math.exp(-0.4 * t0)
            Omp_v = 0.68 * math.cos(1.7 * t0) - 0.1 * math.exp(-0.4 * t0)

            H_v = ap_v / a_v
            H_tv = (Omp_v * a_v + Om_v * ap_v) / (Om_v * Om_v * a_v)
            gg_v = gp_v / g_v
            gg_tv = (2.0 * Om_v * Omp_v * g_v + (Om_v ** 2) * gp_v) / (Om_v * (Om_v ** 2) * g_v)
            aa_v = alp_v / al_v
            aa_tv = alp_v / (Om_v * al_v)
            err = abs((gg_tv + c_val * aa_tv - 2.0 * H_tv) - (gg_v + c_val * aa_v - 2.0 * H_v) / Om_v)
            max_num_weyl_err = max(max_num_weyl_err, err)

    tau = sp.Symbol("tau", real=True)
    rho_f = sp.Function("rho")(tau)
    aG_f = sp.Function("a_G")(tau)
    eps_f = sp.Function("eps")(tau)
    Om_f = sp.Function("Omega")(tau)
    G0, al0, m0 = sp.symbols("G_0 alpha_0 m_0", positive=True)

    aYM_k = al0 * (rho_f ** (-2))
    mK2_k = (m0 ** 2) * ((1 + eps_f) ** sp.Rational(2, 3)) * (rho_f ** sp.Rational(2, 3)) / (aG_f ** 2)
    GN_k = G0 * (rho_f ** 2) / mK2_k
    GN_kt = (Om_f ** 2) * GN_k
    a_kt = Om_f * aG_f
    inv_k_minus_1 = sp.simplify((GN_kt / (a_kt ** 2)) * (aYM_k ** sp.Rational(2, 3)) * ((1 + eps_f) ** sp.Rational(2, 3)))
    sr_k1_resid = sp.simplify(
        sp.diff(GN_kt, tau) / GN_kt
        + sp.Rational(2, 3) * sp.diff(aYM_k, tau) / aYM_k
        - 2 * sp.diff(a_kt, tau) / a_kt
        + sp.Rational(2, 3) * sp.diff(eps_f, tau) / (1 + eps_f)
    )
    k1_sr_exact = bool(sp.diff(inv_k_minus_1, tau) == 0 and sr_k1_resid == 0)

    two_H0 = 2.0 * H0_PER_YR
    tri_rhs_messenger = MESSENGER_GDOT_BOUND + (2.0 / 3.0) * FILZINGER_ALPHADOT_BOUND
    frame_indep_excl_messenger = two_H0 / tri_rhs_messenger
    frame_indep_max_bound_excl = (1.2 * H0_PER_YR) / MESSENGER_GDOT_BOUND
    llr_2sig_upper = abs(LLR_GDOT_MEAN) + 2.0 * LLR_GDOT_SIGMA
    frame_indep_excl_llr_2sig = two_H0 / (llr_2sig_upper + (2.0 / 3.0) * FILZINGER_ALPHADOT_BOUND)
    llr_tension_sigma = abs(two_H0 - LLR_GDOT_MEAN) / LLR_GDOT_SIGMA
    einstein_frame_adot = 3.0 * H0_PER_YR
    einstein_frame_clock_excl = einstein_frame_adot / FILZINGER_ALPHADOT_BOUND

    const_eps_branches = {}
    for bname, eps_val, ref in [
        ("eps=-3/4_MantaSteinacker_2509.24753",        -0.75,         "arXiv:2509.24753 Eq. (5.22)"),
        ("eps=-1/4_Steinacker_2609.08955_unshifted",   -0.25,         "arXiv:2609.08955 Sec. 4.3.2 (unshifted: rho ~ a^{4/5})"),
        ("eps=0_Rigid_2303.08012",                      0.0,          "arXiv:2303.08012 / 2509.24753 Eq. (3.55)"),
        ("eps=-5/8_Mirage_2601.08031_Eq3.44_constV0",  -0.625,        "arXiv:2601.08031 Eq. (3.44) constant V_0"),
        ("eps=-27/28_Mirage_2601.08031_Eq3.44_rotK",   -27.0 / 28.0,  "arXiv:2601.08031 Eq. (3.44) rotating K"),
    ]:
        c_a = 1.5 + eps_val
        c_a_ein = -1.0 - (4.0 / 3.0) * eps_val
        rho_pow_of_a = (1.5 + 2.0 * eps_val) / c_a
        adot_over_H = -(3.0 + 4.0 * eps_val) / c_a
        gdot_over_H = (5.0 + (14.0 / 3.0) * eps_val) / c_a
        assert abs(gdot_over_H + (2.0 / 3.0) * adot_over_H - 2.0) < 1e-14
        assert abs(c_a * (1.0 - 0.5 * gdot_over_H) - c_a_ein) < 1e-14
        gdot_yr = gdot_over_H * H0_PER_YR
        adot_yr = adot_over_H * H0_PER_YR
        if abs(c_a_ein) < 1e-12:
            ein_regime = "static_zero_redshift"
            ein_omega_k = None
            ein_clock_excl = None
        elif c_a_ein < 0.0:
            ein_regime = "contracting_in_forward_time_clock_excl_in_time_reversed_expanding"
            ein_omega_k = 1.0 / (c_a_ein ** 2)
            ein_clock_excl = einstein_frame_clock_excl
        else:
            ein_regime = "forward_time_expanding"
            ein_omega_k = 1.0 / (c_a_ein ** 2)
            ein_clock_excl = einstein_frame_clock_excl
        const_eps_branches[bname] = {
            "eps": eps_val,
            "reference": ref,
            "c_a_coasting_slope": c_a,
            "Omega_k_coasting": 1.0 / (c_a ** 2),
            "c_a_Einstein": 0.0 if abs(c_a_ein) < 1e-12 else c_a_ein,
            "Omega_k_Einstein": ein_omega_k,
            "Einstein_frame_regime": ein_regime,
            "Einstein_frame_forward_time_expanding": bool(c_a_ein > 1e-12),
            "rho_power_of_a_G": rho_pow_of_a,
            "G_frame_Gdot_over_G_per_H0": gdot_over_H,
            "G_frame_alphadot_over_alpha_per_H0": adot_over_H,
            "G_frame_Gdot_over_G_yr_inv": gdot_yr,
            "G_frame_alphadot_over_alpha_yr_inv": adot_yr,
            "G_frame_MESSENGER_excl_factor": abs(gdot_yr) / MESSENGER_GDOT_BOUND,
            "G_frame_LLR_tension_sigma": abs(gdot_yr - LLR_GDOT_MEAN) / LLR_GDOT_SIGMA,
            "G_frame_clock_excl_factor": abs(adot_yr) / FILZINGER_ALPHADOT_BOUND,
            "frame_indep_MESSENGER_plus_clock_excl_factor": frame_indep_excl_messenger,
            "frame_indep_symmetric_max_bound_excl_factor": frame_indep_max_bound_excl,
            "Einstein_frame_clock_excl_factor": ein_clock_excl,
        }

    # Exact closed-form late-time (tau >> 1) rho = const transient ODE vs exact sinh(tau)^3 coth(tau) equation
    tau0_s = sp.Symbol("tau_0", real=True)
    u_s = sp.exp(-(tau - tau0_s))
    eps_sol = 1 / (4 + u_s) - 1
    ode_resid = sp.simplify(sp.diff(eps_sol, tau) + (1 + eps_sol) * (3 + 4 * eps_sol))

    a0_s = sp.Symbol("a_0", positive=True)
    aE_s = a0_s * ((1 + eps_sol) ** sp.Rational(1, 3))
    HE_s = sp.simplify(sp.diff(aE_s, tau) / (aE_s ** 2))
    dHE_dtE_s = sp.simplify(sp.diff(HE_s, tau) / aE_s)
    q_E_s = sp.simplify(-1 - dHE_dtE_s / (HE_s ** 2))
    q_E_err = sp.simplify(q_E_s - 12 / u_s)

    tau0_num = 2.0
    eps_init = 1.0 / (4.0 + math.exp(tau0_num)) - 1.0
    sol_tr = solve_ivp(
        lambda tv, y: [-(1.0 + y[0]) * (3.0 + 4.0 * y[0])],
        (0.0, 10.0), [eps_init],
        method="DOP853", rtol=1e-13, atol=1e-15,
        t_eval=np.linspace(0.0, 10.0, 201),
    )
    eps_exact_grid = 1.0 / (4.0 + np.exp(-(sol_tr.t - tau0_num))) - 1.0
    transient_ode_num_err = float(np.max(np.abs(sol_tr.y[0] - eps_exact_grid)))

    z_cmb = 1100.0
    z_bbn = 1.0e9
    collapse_cmb = (1.0 + z_cmb) ** 3
    collapse_bbn = (1.0 + z_bbn) ** 3
    one_plus_eps_cmb_upper = 0.25 / collapse_cmb
    one_plus_eps_bbn_upper = 0.25 / collapse_bbn
    q_samples = {f"u={uv}": {"1_plus_eps": 1.0 / (4.0 + uv), "q_Einstein": 12.0 / uv} for uv in [0.1, 1.0, 10.0, 12.0]}

    # Exact Eq. (5.14) coth(tau) equation: y' = y*(4 - 3*coth(tau) - 4*y) where y = 1 + eps.
    # Sign turnaround occurs at tau_* = arcoth(4/3) = (1/2) ln 7 ~ 0.972955.
    tau_star_coth = 0.5 * math.log(7.0)
    sol_coth_late = solve_ivp(
        lambda tv, y: [y[0] * (4.0 - 3.0 / math.tanh(tv) - 4.0 * y[0])],
        (25.0, 3.5), [0.1],
        method="DOP853", rtol=1e-12, atol=1e-14,
    )
    sol_asymp_late = solve_ivp(
        lambda tv, y: [y[0] * (1.0 - 4.0 * y[0])],
        (25.0, 3.5), [0.1],
        method="DOP853", rtol=1e-12, atol=1e-14,
    )
    coth_vs_late_tau3p5_rel_diff = abs(float(sol_coth_late.y[0][-1]) - float(sol_asymp_late.y[0][-1])) / float(sol_asymp_late.y[0][-1])
    sol_coth_early = solve_ivp(
        lambda tv, y: [y[0] * (4.0 - 3.0 / math.tanh(tv) - 4.0 * y[0])],
        (5.0, 0.2), [0.1],
        method="DOP853", rtol=1e-12, atol=1e-14,
    )
    sol_asymp_early = solve_ivp(
        lambda tv, y: [y[0] * (1.0 - 4.0 * y[0])],
        (5.0, 0.2), [0.1],
        method="DOP853", rtol=1e-12, atol=1e-14,
    )
    coth_early_turnaround_ratio = float(sol_coth_early.y[0][-1]) / float(sol_asymp_early.y[0][-1])

    # Positive-solution actual minimum tau_min > tau_* (since at tau_*, b(tau_*)=0 => y'(tau_*)=-4y^2 < 0!):
    coth_positive_minima = {}
    for y5_v in [0.05, 0.10, 0.20]:
        sol_m = solve_ivp(
            lambda tv, y: [y[0] * (4.0 - 3.0 / math.tanh(tv) - 4.0 * y[0])],
            (5.0, 0.3), [y5_v],
            method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True,
        )
        res_m = minimize_scalar(lambda tv: float(sol_m.sol(tv)[0]), bounds=(0.8, 1.5), method="bounded", options={"xatol": 1e-12})
        t_m = float(res_m.x)
        y_m = float(res_m.fun)
        coth_positive_minima[f"y5={y5_v:.2f}"] = {
            "tau_min": t_m,
            "y_min": y_m,
            "strictly_gt_tau_star": bool(t_m > tau_star_coth + 1e-4),
            "b_minus_4y_at_tau_min": float((4.0 - 3.0 / math.tanh(t_m)) - 4.0 * y_m),
        }

    # Positive-solution no-minimum counterexample: y(tau_*) = 1 stays strictly > 1/4 with y' < 0 for all finite tau!
    # Proof via comparison Z(tau) = 12 tanh(tau) - 8 satisfies Z(tau_*) = 1, Z' + b Z - 4 = 12(1-s)^2(2-s)/s > 0,
    # and b*Z - 4 = 24*(2*s - 1)*(s - 1)/s < 0 on s in (1/2, 1) (so Z < 4/b => w' = 4 - b*w > 0 throughout forward existence!).
    s_th = sp.Symbol("s_th", positive=True)
    # Using dZ/dtau = 12 (1 - s^2), b = 4 - 3/s:
    comp_id = sp.simplify(12 * (1 - s_th ** 2) + (4 - 3 / s_th) * (12 * s_th - 8) - 4 - 12 * ((1 - s_th) ** 2) * (2 - s_th) / s_th)
    comp_Z_lt_4_over_b_id = sp.simplify((4 - 3 / s_th) * (12 * s_th - 8) - 4 - 24 * (2 * s_th - 1) * (s_th - 1) / s_th)
    sol_no_min = solve_ivp(
        lambda tv, y: [y[0] * (4.0 - 3.0 / math.tanh(tv) - 4.0 * y[0])],
        (tau_star_coth, 15.0), [1.0],
        method="DOP853", rtol=1e-13, atol=1e-15,
        t_eval=np.linspace(tau_star_coth, 15.0, 2000),
    )
    ynm = sol_no_min.y[0]
    tnm = sol_no_min.t
    ypnm = ynm * (4.0 - 3.0 / np.tanh(tnm) - 4.0 * ynm)
    Znm = 12.0 * np.tanh(tnm) - 8.0
    coth_no_min_ce = {
        "comparison_identity_exact": bool(comp_id == 0),
        "comparison_Z_lt_4_over_b_identity_exact": bool(comp_Z_lt_4_over_b_id == 0),
        "y_min_on_taustar_to_15": float(np.min(ynm)),
        "max_yprime_on_taustar_to_15": float(np.max(ypnm)),
        "min_Z_minus_inv_y": float(np.min(Znm - 1.0 / ynm)),
    }

    # Exact CMB elapsed-time formula: tau_0 - tau_z = ln(((4 + u_0)*(1+z)^3 - 4) / u_0)
    tau0_ex, u0_ex = 100.0, math.exp(-90.0)
    dtau_cmb_ex = math.log(((4.0 + u0_ex) * ((1.0 + z_cmb) ** 3) - 4.0) / u0_ex)
    tau_z_cmb_ex = tau0_ex - dtau_cmb_ex

    # Radial-deviation modification to Eq. (20): if m_K^2 = m_{K,circ}^2 * exp(delta(tau)),
    # then d/dtau ln(m_K^2) gains +delta'(tau), shifting the sum-rule RHS by -delta_dot!
    delta_f = sp.Function("delta")(tau)
    mK_circ = sp.Function("mK_circ")(tau)
    mK2_dev = (mK_circ ** 2) * sp.exp(delta_f)
    radial_dev_shift = sp.simplify(sp.diff(sp.log(mK2_dev), tau) - sp.diff(sp.log(mK_circ ** 2), tau) - sp.diff(delta_f, tau))
    radial_dev_symbolic_exact = bool(radial_dev_shift == 0)

    return {
        "H0_km_s_Mpc": H0_KM_S_MPC,
        "H0_yr_inv": H0_PER_YR,
        "two_H0_yr_inv": two_H0,
        "MESSENGER_GDOT_BOUND_yr_inv": MESSENGER_GDOT_BOUND,
        "FILZINGER_ALPHADOT_BOUND_yr_inv": FILZINGER_ALPHADOT_BOUND,
        "FILZINGER_PUBLISHED_PTB_MEAN_yr_inv": FILZINGER_PUBLISHED_MEAN,
        "FILZINGER_PUBLISHED_PTB_SIGMA_yr_inv": FILZINGER_PUBLISHED_SIGMA,
        "MESSENGER_GDOT_BOUND_per_H0": MESSENGER_GDOT_BOUND / H0_PER_YR,
        "FILZINGER_ALPHADOT_BOUND_per_H0": FILZINGER_ALPHADOT_BOUND / H0_PER_YR,
        "weyl_invariance_symbolic_exact": weyl_exact,
        "weyl_invariance_max_num_err": max_num_weyl_err,
        "k_minus_1_sum_rule_symbolic_exact": k1_sr_exact,
        "radial_deviation_minus_delta_dot_exact": radial_dev_symbolic_exact,
        "k_minus_1_frame_indep_MESSENGER_excl_factor": frame_indep_excl_messenger,
        "k_minus_1_frame_indep_symmetric_max_excl_factor": frame_indep_max_bound_excl,
        "k_minus_1_frame_indep_LLR_2sig_excl_factor": frame_indep_excl_llr_2sig,
        "k_minus_1_LLR_tension_sigma": llr_tension_sigma,
        "k_minus_1_Einstein_frame_clock_excl_factor": einstein_frame_clock_excl,
        "const_eps_branches": const_eps_branches,
        "rho_const_transient_audit": {
            "ode_symbolic_exact": bool(ode_resid == 0),
            "ode_dop853_max_err": transient_ode_num_err,
            "q_Einstein_equals_12_over_u_exact": bool(q_E_err == 0),
            "redshift_cube_collapse_CMB_z1100": collapse_cmb,
            "one_plus_eps_CMB_upper_bound_if_tau_gg_1": one_plus_eps_cmb_upper,
            "cmb_jacobian_1_over_1_plus_eps_lower_bound": 1.0 / one_plus_eps_cmb_upper,
            "cmb_elapsed_tau_example_tau0_100_u0_em90": {"dtau": dtau_cmb_ex, "tau_z_1100": tau_z_cmb_ex},
            "coth_positive_solution_minima_gt_tau_star": coth_positive_minima,
            "coth_no_minimum_counterexample_y_taustar_1": coth_no_min_ce,
            "redshift_cube_collapse_BBN_z1e9": collapse_bbn,
            "one_plus_eps_BBN_upper_bound_if_tau_gg_1": one_plus_eps_bbn_upper,
            "q_samples": q_samples,
            "exact_coth_turnaround_tau_star": tau_star_coth,
            "exact_coth_vs_late_rel_diff_tau25_to_3p5": coth_vs_late_tau3p5_rel_diff,
            "exact_coth_vs_late_ratio_tau5_to_0p2_turnaround": coth_early_turnaround_ratio,
        },
    }


def audit_k_zero_gass_steinacker_and_one_loop_ym_benchmark():
    y0, s_sym = sp.symbols("Y_0 s", positive=True)
    E0 = sp.Function("E_0")(y0)
    f_fn = sp.Function("f")(y0)
    box_op = sp.expand(E0 * sp.diff(E0 * sp.diff(f_fn, y0), y0))
    d2_ds2 = sp.expand((E0 ** 2) * sp.diff(f_fn, y0, 2) + E0 * sp.diff(E0, y0) * sp.diff(f_fn, y0))
    frictionless_exact = bool(sp.simplify(box_op - d2_ds2) == 0)

    Lam_s, ell_s = sp.symbols("Lambda ell", positive=True)
    chi_fn = sp.Function("chi")(s_sym)
    E_expr = sp.Rational(1, 2) * (sp.diff(chi_fn, s_sym) ** 2) + (Lam_s / 4) * (chi_fn ** 4) + (ell_s ** 2) / (2 * chi_fn ** 2)
    dE_ds = sp.simplify(sp.diff(E_expr, s_sym).subs(sp.diff(chi_fn, s_sym, 2), -Lam_s * chi_fn ** 3 + ell_s ** 2 / chi_fn ** 3))
    ermakov_exact = bool(dE_ds == 0)

    Lam_v, ell_v = 1.5, 0.8
    chi0, chip0 = 1.6, 0.0
    E0_num = 0.5 * chip0 ** 2 + 0.25 * Lam_v * (chi0 ** 4) + 0.5 * (ell_v ** 2) / (chi0 ** 2)
    chi_star = (ell_v ** 2 / Lam_v) ** (1.0 / 6.0)
    V_min = 0.75 * (Lam_v ** (1.0 / 3.0)) * (ell_v ** (4.0 / 3.0))
    roots_z = np.roots([0.25 * Lam_v, 0.0, -E0_num, 0.5 * ell_v ** 2])
    pos_z = sorted([float(r.real) for r in roots_z if abs(r.imag) < 1e-12 and r.real > 0.0])
    chi_min_an, chi_max_an = math.sqrt(pos_z[0]), math.sqrt(pos_z[1])

    sol_chi = solve_ivp(
        lambda sv, y: [y[1], -Lam_v * (y[0] ** 3) + (ell_v ** 2) / (y[0] ** 3)],
        (0.0, 50.0), [chi0, chip0],
        method="DOP853", rtol=1e-13, atol=1e-15,
        t_eval=np.linspace(0.0, 50.0, 5001),
    )
    chis = sol_chi.y[0]
    chips = sol_chi.y[1]
    E_series = 0.5 * chips ** 2 + 0.25 * Lam_v * (chis ** 4) + 0.5 * (ell_v ** 2) / (chis ** 2)
    rel_E_err = float(np.max(np.abs(E_series - E0_num)) / E0_num)
    chi_min_num, chi_max_num = float(np.min(chis)), float(np.max(chis))
    slope_ln_chi = float(np.polyfit(sol_chi.t, np.log(chis), 1)[0])

    r_s, u_s, v_s, p_s = sp.symbols("r u v p", real=True)
    p_uv = (r_s + u_s + v_s) / (r_s + 3 * v_s - u_s + 2)
    q_rho_uv = 2 * (r_s + u_s + 3 * v_s) / (r_s + 3 * v_s - u_s + 2)
    q_diff_r_minus_1 = sp.simplify((q_rho_uv - (3 * p_uv + 1)).subs(r_s, -1))

    tG_pos = sp.Symbol("t_G", positive=True)
    Om_k0 = sp.Function("Omega")(tG_pos)
    aG_k0 = tG_pos ** p_s
    rho2_k0 = tG_pos ** (3 * p_s + 1)
    GN_k0 = rho2_k0
    aYM_k0 = rho2_k0 ** (-1)
    GN_k0_t = (Om_k0 ** 2) * GN_k0
    a_k0_t = Om_k0 * aG_k0

    c_p = (p_s + 1) / (3 * p_s + 1)
    inv_k0 = sp.simplify((GN_k0_t / (a_k0_t ** 2)) * (aYM_k0 ** c_p))
    gdot_k0_t = sp.diff(GN_k0_t, tG_pos) / (Om_k0 * GN_k0_t)
    adot_k0_t = sp.diff(aYM_k0, tG_pos) / (Om_k0 * aYM_k0)
    H_k0_t = sp.diff(a_k0_t, tG_pos) / (Om_k0 * a_k0_t)
    sr_k0_resid = sp.simplify(gdot_k0_t + c_p * adot_k0_t - 2 * H_k0_t)
    fwd_diff = sp.simplify((gdot_k0_t - 2 * H_k0_t) - (p_s + 1) / (Om_k0 * tG_pos))

    Om_E_k0 = tG_pos ** (-(3 * p_s + 1) / sp.Integer(2))
    a_E_k0 = sp.simplify(Om_E_k0 * aG_k0)
    H_E_fwd_k0 = sp.simplify(sp.diff(a_E_k0, tG_pos) / (Om_E_k0 * a_E_k0))
    ein_adot_coeff = sp.simplify(2 / c_p - (6 - 4 / (p_s + 1)))

    k0_sr_exact = bool(
        q_diff_r_minus_1 == 0
        and sp.simplify(inv_k0 - 1) == 0
        and sr_k0_resid == 0
        and sp.simplify(a_E_k0 - tG_pos ** (-(p_s + 1) / sp.Integer(2))) == 0
        and sp.simplify(H_E_fwd_k0 + (p_s + 1) / (2 * Om_E_k0 * tG_pos)) == 0
        and ein_adot_coeff == 0
    )

    mu_s, al_s = sp.symbols("mu alpha", real=True)
    p_mu_al = -1 - 4 * (mu_s + 1) / al_s

    p_branch_audit = []
    for label, p_val, branch_type in [
        ("sign_flipped_p=-5.0",   -5.0,       "mu<-1_alpha<0_p<-1_fwd_expanding_Einstein"),
        ("sign_flipped_p=-2.0",   -2.0,       "mu<-1_alpha<0_p<-1_fwd_expanding_Einstein"),
        ("sign_flipped_p=-1.1",   -1.1,       "mu<-1_alpha<0_p<-1_fwd_expanding_Einstein"),
        ("mid_window_p=-0.6",     -0.6,       "p>-1_fwd_contracting_Einstein_or_rev_expanding"),
        ("dust_like_p=0.6667",     2.0 / 3.0, "p>-1_fwd_contracting_Einstein_or_rev_expanding"),
        ("coasting_p=1.0",         1.0,       "p>-1_fwd_contracting_Einstein_or_rev_expanding"),
        ("stiff_p=2.0",            2.0,       "p>-1_fwd_contracting_Einstein_or_rev_expanding"),
    ]:
        cp_v = (p_val + 1.0) / (3.0 * p_val + 1.0)
        ein_adot_per_H = 2.0 * (3.0 * p_val + 1.0) / (p_val + 1.0)
        if p_val > -1.0:
            min_gdot_yr = 2.0 * H0_PER_YR
            p_branch_audit.append({
                "label": label,
                "p": p_val,
                "branch": branch_type,
                "c_p": cp_v,
                "fwd_time_Einstein_frame_contracting": bool(-(p_val + 1.0) < 0.0),
                "fwd_time_min_MESSENGER_excl_factor": min_gdot_yr / MESSENGER_GDOT_BOUND,
                "rev_time_Einstein_frame_alphadot_per_H": ein_adot_per_H,
                "rev_time_Einstein_frame_clock_excl_factor": abs(ein_adot_per_H) * H0_PER_YR / FILZINGER_ALPHADOT_BOUND,
            })
        else:
            frame_indep_excl = (2.0 * H0_PER_YR) / (MESSENGER_GDOT_BOUND + cp_v * FILZINGER_ALPHADOT_BOUND)
            p_branch_audit.append({
                "label": label,
                "p": p_val,
                "branch": branch_type,
                "c_p": cp_v,
                "fwd_time_Einstein_frame_expanding": bool(-(p_val + 1.0) > 0.0),
                "Einstein_frame_alphadot_gt_6H": bool(ein_adot_per_H > 6.0),
                "Einstein_frame_alphadot_per_H": ein_adot_per_H,
                "Einstein_frame_clock_excl_factor": abs(ein_adot_per_H) * H0_PER_YR / FILZINGER_ALPHADOT_BOUND,
                "frame_indep_MESSENGER_plus_clock_excl_factor": frame_indep_excl,
            })

    delta_p_clock_max = FILZINGER_ALPHADOT_BOUND / (9.0 * H0_PER_YR)
    t_rem = sp.Symbol("t_rem", positive=True)
    a_rip = t_rem ** (-sp.Rational(1, 3))
    H_rip = sp.simplify(-sp.diff(a_rip, t_rem) / a_rip)
    q_rip = sp.simplify(-1 - (-sp.diff(H_rip, t_rem)) / (H_rip ** 2))

    # Explicit verification of the H3 arbitrary-conformal-coupling counterexample on p = -1/3:
    # In G-frame at p = -1/3, both G_N and alpha_YM are constant (3p+1 = 0). Choosing Omega(eta) = a_target(eta)/a_G(eta)
    # with Omega(eta_0) = 1 and Omega'(eta_0) = 0 sets Gdot/G = 2*Omega'/Omega = 0 and alphadot/alpha = 0 today while
    # realizing any target expansion history a_target(eta) (e.g. flat LCDM), proving BAO falsification requires fixing the matter frame.
    eta_s = sp.Symbol("eta", real=True)
    a_t_fn = sp.Function("a_target")(eta_s)
    a_g_fn = sp.Function("a_G")(eta_s)
    Om_ce = a_t_fn / a_g_fn
    dln_GN_ce = sp.simplify(2 * sp.diff(Om_ce, eta_s) / Om_ce)
    # At eta_0 where a_target(eta_0) = a_G(eta_0) and a_target'(eta_0) = a_G'(eta_0), dln_GN_ce == 0 identically!
    h3_ce_zero_drift_exact = bool(
        sp.simplify(dln_GN_ce.subs({sp.diff(a_t_fn, eta_s): sp.diff(a_g_fn, eta_s), a_t_fn: a_g_fn})) == 0
    )

    M_Pl_GeV = 2.43536e18
    H0_GeV = (H0_KM_S_MPC / MPC_KM) * 6.582119569e-25
    L_cosmo_max = 2.0 * math.log(M_Pl_GeV / H0_GeV)
    # Using corrected L_{UV,G} length exponent 3/4+eps => L_Pl/L_UV ~ e^{(7/4+4eps/3)tau}; at eps=-3/4: +3/4 tau = a_G (rate = 1*H0)
    min_log_adot_yr = H0_PER_YR / L_cosmo_max
    bench_2405_clock_excl_conservative = min_log_adot_yr / FILZINGER_ALPHADOT_BOUND
    bench_2405_clock_excl_eps_m34 = (2.0 * H0_PER_YR / L_cosmo_max) / FILZINGER_ALPHADOT_BOUND
    # Exact 1-loop denominator bound with constant offset B/b (Reviewer 2 Cond. 3):
    # |alphadot_eff / alpha_eff| = |Ldot| / |L + B/b|; quantifying |B/b| <= eta*L_0 (0 < L_0 <= L_max) gives exact
    # guaranteed lower bound H0 / ((1 + eta) * L_max), while B/b = 1e-3*L_max at L_0 = L_max dips strictly below H0/L_max!
    eta_1loop = 0.01
    min_log_adot_eta_0p01_yr = H0_PER_YR / ((1.0 + eta_1loop) * L_cosmo_max)
    clock_excl_eta_0p01 = min_log_adot_eta_0p01_yr / FILZINGER_ALPHADOT_BOUND
    ce_1loop_B_over_b_1e3_yr = H0_PER_YR / (1.001 * L_cosmo_max)

    # Explicit verification that k=0 p<-1 => alphadot/alpha > 6*H_tilde is specific to the constant-G_N Einstein frame:
    # For p = -2 with conformal factor Omega = t_G^10, H_tilde = (p + 10)/(Omega*t_G) = 8/(Omega*t_G) while
    # alphadot/alpha = -(3p+1)/(Omega*t_G) = 5/(Omega*t_G), giving alphadot/(alpha*H_tilde) = 5/8 < 6!
    ratio_p_m2_Om_t10 = sp.simplify(
        (adot_k0_t / H_k0_t).subs({p_s: -2, Om_k0: tG_pos ** 10}).doit()
    )
    k0_arbitrary_frame_5_over_8_exact = bool(sp.simplify(ratio_p_m2_Om_t10 - sp.Rational(5, 8)) == 0)

    # Explicit 1-loop arbitrary-frame control: eps = -3/4 (Lambda_UV/M_Pl ~ e^{3 tau/4}, a_G ~ e^{3 tau/4})
    # with H3-allowed Omega ~ e^{100 tau}, B = 0, L_0 = 50 yields |alphadot_eff/(alpha_eff H_tilde)| = 3 / (2 * 50 * 100.75) = 2.978e-4 < 1/L_cosmo_max!
    one_loop_arb_frame_ratio = 1.5 / (50.0 * 100.75)
    # Explicit reversed-time tree-level flat-branch control: p = -1/2, s = -1e8 (Omega ~ t^s, reversed future)
    # gives |alphadot/(alpha H_tilde)| = |3p+1|/|p+s| = 5e-9 (passes optical clocks alone at ~3.45e-19 yr^-1),
    # yet |G_tilde_dot/(G_tilde H_tilde)| = |2s+3p+1|/|p+s| ~ 2.000000 (violating MESSENGER ephemeris by >3,444x!).
    p_rev_c, s_rev_c = -0.5, -1.0e8
    rev_flat_alpha_over_H = abs(3.0 * p_rev_c + 1.0) / abs(p_rev_c + s_rev_c)
    rev_flat_alpha_yr = rev_flat_alpha_over_H * H0_PER_YR
    rev_flat_G_over_H = abs(2.0 * s_rev_c + 3.0 * p_rev_c + 1.0) / abs(p_rev_c + s_rev_c)

    return {
        "frictionless_operator_symbolic_exact": frictionless_exact,
        "ermakov_duffing_energy_conservation_exact": ermakov_exact,
        "ermakov_duffing_ode_audit": {
            "Lambda": Lam_v,
            "ell": ell_v,
            "chi_star_min": chi_star,
            "V_min": V_min,
            "E0": E0_num,
            "chi_min_analytic": chi_min_an,
            "chi_max_analytic": chi_max_an,
            "chi_min_num": chi_min_num,
            "chi_max_num": chi_max_num,
            "rel_energy_conservation_err": rel_E_err,
            "secular_ln_chi_drift_slope": slope_ln_chi,
        },
        "k_zero_sum_rule_symbolic_exact": k0_sr_exact,
        "forward_time_identity_exact": bool(fwd_diff == 0),
        "k0_arbitrary_frame_p_m2_Om_t10_ratio_5_8_exact": k0_arbitrary_frame_5_over_8_exact,
        "p_branch_audit": p_branch_audit,
        "reversed_time_big_rip_edge_check": {
            "max_abs_p_plus_1_3_for_clock_evasion": delta_p_clock_max,
            "Einstein_frame_q_at_p_minus_1_3": float(q_rip),
            "w_eff_phantom": -3.0,
            "arbitrary_frame_joint_constraint_control_p_m0p5_s_m1e8": {
                "alpha_dot_over_alpha_H_tilde": rev_flat_alpha_over_H,
                "alpha_dot_over_alpha_yr_inv": rev_flat_alpha_yr,
                "G_tilde_dot_over_G_tilde_H_tilde": rev_flat_G_over_H,
            },
        },
        "h3_arbitrary_omega_p_minus_1_3_counterexample": {
            "zero_today_drift_exact": h3_ce_zero_drift_exact,
        },
        "one_loop_ym_running_benchmark": {
            "L_cosmo_max_ln_MPl2_over_H02": L_cosmo_max,
            "min_1loop_log_alphadot_yr_inv_1H0": min_log_adot_yr,
            "clock_excl_factor_conservative_1H0": bench_2405_clock_excl_conservative,
            "clock_excl_factor_eps_m34_2H0": bench_2405_clock_excl_eps_m34,
            "one_loop_B_over_b_denominator_bound": {
                "eta_benchmark": eta_1loop,
                "guaranteed_lower_bound_yr_inv_eta_0p01": min_log_adot_eta_0p01_yr,
                "clock_excl_factor_eta_0p01": clock_excl_eta_0p01,
                "counterexample_B_over_b_1e3_Lmax_yr_inv": ce_1loop_B_over_b_1e3_yr,
                "counterexample_strictly_below_H0_over_Lmax": bool(ce_1loop_B_over_b_1e3_yr < min_log_adot_yr),
            },
            "arbitrary_frame_eps_m34_Om_e100tau_L50_ratio": one_loop_arb_frame_ratio,
            "arbitrary_frame_ratio_lt_inv_L_cosmo_max": bool(one_loop_arb_frame_ratio < 1.0 / L_cosmo_max),
            "nonperturbative_bare_coupling_requirement": "g_YM,bare^2 >= O(1) required for 1-loop dominance",
            "nonabelian_hs_1loop_mass_obstruction": "generates Proca mass m_A ~ g_YM^R m_{K,G} / (4 pi)",
        },
    }


def audit_hierarchy_inversion_and_mirage():
    eps_s = sp.Symbol("eps", real=True)
    exp_rho = sp.Rational(3, 2) + 2 * eps_s
    exp_mK = -1 - eps_s / 3
    exp_LPl = sp.simplify(exp_rho - exp_mK)
    exp_LNC = 1 + eps_s
    # Corrected L_{UV,G} length exponent from Steinacker 2601.08031v3 Eqs. (2.44)-(2.48):
    # L_{UV,G}^2 = alpha_bg^2 e^{3 tau/2} / r^2 => L_{UV,G} ~ e^{(3/4 + eps) tau} = sqrt(rho) at fixed r!
    exp_LUV = sp.Rational(3, 4) + eps_s
    exp_Lcross_ym = sp.simplify(2 * exp_LNC - exp_rho - exp_LPl)
    exp_Lcross_geom = sp.simplify(2 * exp_LNC - exp_LPl)

    def eval_ratios_at(ev):
        r_pl = float(exp_LPl.subs(eps_s, ev))
        r_nc = float(exp_LNC.subs(eps_s, ev))
        r_uv = float(exp_LUV.subs(eps_s, ev))
        r_cr_ym = float(exp_Lcross_ym.subs(eps_s, ev))
        r_cr_gm = float(exp_Lcross_geom.subs(eps_s, ev))
        return {
            "eps": float(ev),
            "G_frame_exponents_of_exp_tau": {
                "L_Pl": r_pl, "L_NC": r_nc, "L_UV": r_uv,
                "L_cross_ym": r_cr_ym, "L_cross_geom": r_cr_gm,
            },
            "Weyl_invariant_ratio_exponents_ym": {
                "L_cross_over_L_Pl": r_cr_ym - r_pl,
                "L_cross_over_L_NC": r_cr_ym - r_nc,
                "L_cross_over_L_UV": r_cr_ym - r_uv,
                "L_Pl_over_L_UV": r_pl - r_uv,
            },
            "Weyl_invariant_ratio_exponents_geom": {
                "L_cross_over_L_Pl": r_cr_gm - r_pl,
                "L_cross_over_L_NC": r_cr_gm - r_nc,
                "L_cross_over_L_UV": r_cr_gm - r_uv,
                "L_Pl_over_L_UV": r_pl - r_uv,
            },
            "hierarchy_strictly_inverted_ym": bool((r_cr_ym - r_pl < 0.0) and (r_pl - r_uv > 0.0)),
            "uv_ir_Planck_inverted": bool(r_pl - r_uv > 0.0),
        }

    hierarchy_branches = {
        "eps=-3/4_2509.24753_rho_const": eval_ratios_at(sp.Rational(-3, 4)),
        "eps=-1/4_2609.08955_unshifted": eval_ratios_at(sp.Rational(-1, 4)),
        "eps=-5/8_2601.08031_Eq3.44_constV0": eval_ratios_at(sp.Rational(-5, 8)),
        "eps=-27/28_2601.08031_Eq3.44_rotK": eval_ratios_at(sp.Rational(-27, 28)),
        "eps=0_rigid": eval_ratios_at(sp.Integer(0)),
    }

    u_var = sp.Symbol("u", real=True)
    I_first_peak_sym = sp.integrate(u_var * sp.cos(u_var), (u_var, 0, sp.pi / 2))
    I_first_peak_num, quad_err1 = quad(lambda x: x * math.cos(x), 0.0, 0.5 * math.pi, epsabs=1e-14, epsrel=1e-14)
    I_second_half_sym = sp.integrate(u_var * sp.cos(u_var), (u_var, sp.pi / 2, 3 * sp.pi / 2))
    I_zero_to_pi_sym = sp.integrate(u_var * sp.cos(u_var), (u_var, 0, sp.pi))

    r_s, GM_s, Lc_s, lam_s = sp.symbols("r GM L_cross lambda", positive=True)
    Phi_ikkt = -(GM_s / r_s) * sp.cos(r_s / Lc_s)
    Phi_yuk = -(GM_s / r_s) * sp.exp(-r_s / lam_s)
    a_ikkt = sp.series(-sp.diff(Phi_ikkt, r_s), r_s, 0, 3).removeO()
    a_yuk = sp.series(-sp.diff(Phi_yuk, r_s), r_s, 0, 2).removeO()
    delta_a_ikkt = sp.simplify(a_ikkt - (-GM_s / r_s ** 2)).subs(r_s, 0)
    delta_a_yuk = sp.simplify(a_yuk - (-GM_s / r_s ** 2)).subs(r_s, 0)
    quad_coeff_exact = bool(
        sp.simplify(delta_a_ikkt + GM_s / (2 * Lc_s ** 2)) == 0
        and sp.simplify(delta_a_yuk - GM_s / (2 * lam_s ** 2)) == 0
    )

    inpop19a_90cl_km = 3.93e13
    inpop19a_997cl_km = 3.43e13
    inpop19a_90cl_pc = inpop19a_90cl_km / PC_KM
    inpop19a_997cl_pc = inpop19a_997cl_km / PC_KM
    rana_wl_Mpc = 6.82
    rana_sz_Mpc = 5.012

    x_s, m_s = sp.symbols("x m", positive=True)
    avg_c2 = sp.integrate(x_s ** 2, (x_s, -1, 1)) / 2
    avg_c4 = sp.integrate(x_s ** 4, (x_s, -1, 1)) / 2
    ratio_c4_c2 = sp.simplify(avg_c4 / avg_c2)
    tachyonic_thresholds = {}
    for mode_name, cs2 in [("mode_1_cs2_1_3", avg_c2),
                           ("mode_2_cs2_1_5", avg_c4),
                           ("mode_3_cs2_3_5", ratio_c4_c2)]:
        k2_thresh = sp.simplify(m_s ** 2 / cs2)
        tachyonic_thresholds[mode_name] = {
            "cs2": float(cs2),
            "k2_over_m2_threshold": float(1 / cs2),
            "symbolic_threshold": str(k2_thresh),
            "IR_growth_rate_at_k0_over_m": 1.0,
        }

    return {
        "hierarchy_inversion_branches": hierarchy_branches,
        "mirage_first_peak_mass": {
            "exact_integral_over_M": float(I_first_peak_num),
            "analytic_pi_over_2_minus_1": 0.5 * math.pi - 1.0,
            "symbolic_pi_2_minus_1_exact": bool(sp.simplify(I_first_peak_sym - (sp.pi / 2 - 1)) == 0),
            "quad_abs_err": float(quad_err1),
            "paper_2601_08031_prose_claim_M": 5.0,
            "prose_overstatement_factor": 5.0 / float(I_first_peak_num),
            "second_half_wave_pi_2_to_3pi_2_over_M": float(I_second_half_sym.evalf()),
            "zero_to_pi_over_M": float(I_zero_to_pi_sym.evalf()),
        },
        "quadratic_acceleration_and_bounds": {
            "delta_a_IKKT_coeff_of_GM_over_Lcross2": -0.5,
            "delta_a_Yukawa_coeff_of_GM_over_lambda2": +0.5,
            "quadratic_expansion_exact": quad_coeff_exact,
            "opposite_sign_attractive_vs_repulsive": bool(sp.simplify(delta_a_ikkt / (GM_s / Lc_s ** 2)) < 0 and sp.simplify(delta_a_yuk / (GM_s / lam_s ** 2)) > 0),
            "INPOP19a_90CL_Lcross_pc": inpop19a_90cl_pc,
            "INPOP19a_997CL_Lcross_pc": inpop19a_997cl_pc,
            "Rana2018_WL_1sig_Lcross_Mpc": rana_wl_Mpc,
            "Rana2018_SZ_1sig_Lcross_Mpc": rana_sz_Mpc,
        },
        "mirage_tachyonic_thresholds": tachyonic_thresholds,
    }


DESI_DR2_BINS = [
    {"name": "BGS",       "z": 0.295, "type": "DV",    "DV": 7.942,  "sDV": 0.075},
    {"name": "LRG1",      "z": 0.510, "type": "DM_DH", "DM": 13.588, "sDM": 0.167, "DH": 21.863, "sDH": 0.425, "r": -0.459},
    {"name": "LRG2",      "z": 0.706, "type": "DM_DH", "DM": 17.351, "sDM": 0.177, "DH": 19.455, "sDH": 0.330, "r": -0.404},
    {"name": "LRG3+ELG1", "z": 0.934, "type": "DM_DH", "DM": 21.576, "sDM": 0.152, "DH": 17.641, "sDH": 0.193, "r": -0.416},
    {"name": "ELG2",      "z": 1.321, "type": "DM_DH", "DM": 27.601, "sDM": 0.318, "DH": 14.176, "sDH": 0.221, "r": -0.434},
    {"name": "QSO",       "z": 1.484, "type": "DM_DH", "DM": 30.512, "sDM": 0.760, "DH": 12.817, "sDH": 0.516, "r": -0.500},
    {"name": "Lya",       "z": 2.330, "type": "DM_DH", "DM": 38.988, "sDM": 0.531, "DH": 8.632,  "sDH": 0.101, "r": -0.431},
]

DESI_DR1_BINS = [
    {"name": "BGS",       "z": 0.295, "type": "DV",    "DV": 7.93,  "sDV": 0.15},
    {"name": "LRG1",      "z": 0.510, "type": "DM_DH", "DM": 13.62, "sDM": 0.25, "DH": 20.98, "sDH": 0.61, "r": -0.445},
    {"name": "LRG2",      "z": 0.706, "type": "DM_DH", "DM": 16.85, "sDM": 0.32, "DH": 20.08, "sDH": 0.60, "r": -0.420},
    {"name": "LRG3+ELG1", "z": 0.930, "type": "DM_DH", "DM": 21.71, "sDM": 0.28, "DH": 17.88, "sDH": 0.35, "r": -0.389},
    {"name": "ELG2",      "z": 1.317, "type": "DM_DH", "DM": 27.79, "sDM": 0.69, "DH": 13.82, "sDH": 0.42, "r": -0.444},
    {"name": "QSO",       "z": 1.491, "type": "DV",    "DV": 26.07, "sDV": 0.67},
    {"name": "Lya",       "z": 2.330, "type": "DM_DH", "DM": 39.71, "sDM": 0.94, "DH": 8.52,  "sDH": 0.17, "r": -0.477},
]


def build_bao_data_and_invcov(bins):
    d_list = []
    blocks = []
    for b in bins:
        if b["type"] == "DV":
            d_list.append(b["DV"])
            blocks.append(np.array([[b["sDV"] ** 2]], dtype=float))
        else:
            d_list.extend([b["DM"], b["DH"]])
            sM, sH, r = b["sDM"], b["sDH"], b["r"]
            blocks.append(np.array([[sM ** 2, r * sM * sH], [r * sM * sH, sH ** 2]], dtype=float))
    n = len(d_list)
    C = np.zeros((n, n), dtype=float)
    idx = 0
    for blk in blocks:
        m = blk.shape[0]
        C[idx : idx + m, idx : idx + m] = blk
        idx += m
    return np.array(d_list, dtype=float), C, np.linalg.inv(C)


def transverse_distance_dimless(chi_val, Omega_k):
    if abs(Omega_k) < 1e-12:
        return chi_val * (1.0 + (Omega_k * chi_val ** 2) / 6.0)
    if Omega_k > 0.0:
        sq = math.sqrt(Omega_k)
        return math.sinh(sq * chi_val) / sq
    sq = math.sqrt(-Omega_k)
    return math.sin(sq * chi_val) / sq


def coasting_template(bins, Omega_k):
    f_list = []
    for b in bins:
        z = b["z"]
        dH = 1.0 / (1.0 + z)
        dM = transverse_distance_dimless(math.log(1.0 + z), Omega_k)
        if b["type"] == "DV":
            f_list.append((z * (dM ** 2) * dH) ** (1.0 / 3.0))
        else:
            f_list.extend([dM, dH])
    return np.array(f_list, dtype=float)


def k0_big_rip_template(bins):
    f_list = []
    for b in bins:
        z = b["z"]
        dH = (1.0 + z) ** 3
        dM = 0.25 * (((1.0 + z) ** 4) - 1.0)
        if b["type"] == "DV":
            f_list.append((z * (dM ** 2) * dH) ** (1.0 / 3.0))
        else:
            f_list.extend([dM, dH])
    return np.array(f_list, dtype=float)


def lcdm_template(bins, Omega_m, Omega_k=0.0):
    Omega_L = 1.0 - Omega_m - Omega_k
    z_max = max(b["z"] for b in bins)
    for zp_chk in np.linspace(0.0, z_max, 40):
        if Omega_m * ((1.0 + zp_chk) ** 3) + Omega_k * ((1.0 + zp_chk) ** 2) + Omega_L <= 1e-12:
            return None
    f_list = []
    for b in bins:
        z = b["z"]
        Ez2 = Omega_m * ((1.0 + z) ** 3) + Omega_k * ((1.0 + z) ** 2) + Omega_L
        if Ez2 <= 1e-12:
            return None
        dH = 1.0 / math.sqrt(Ez2)
        chi_z, _ = quad(
            lambda zp: 1.0 / math.sqrt(Omega_m * ((1.0 + zp) ** 3) + Omega_k * ((1.0 + zp) ** 2) + Omega_L),
            0.0, z, epsabs=1e-13, epsrel=1e-13,
        )
        dM = transverse_distance_dimless(chi_z, Omega_k)
        if b["type"] == "DV":
            f_list.append((z * (dM ** 2) * dH) ** (1.0 / 3.0))
        else:
            f_list.extend([dM, dH])
    return np.array(f_list, dtype=float)


def exact_profile_s_chi2(d_vec, C_inv, f_vec):
    fCif = float(f_vec @ C_inv @ f_vec)
    fCid = float(f_vec @ C_inv @ d_vec)
    dCid = float(d_vec @ C_inv @ d_vec)
    s_opt = fCid / fCif
    res = d_vec - s_opt * f_vec
    chi2_min = float(res @ C_inv @ res)
    assert abs(chi2_min - (dCid - (fCid ** 2) / fCif)) <= 1e-12 * max(abs(dCid), 1.0)
    return s_opt, chi2_min


def fit_desi_dataset(dataset_name, bins):
    d_vec, _, C_inv = build_bao_data_and_invcov(bins)
    N_pts = len(d_vec)

    def flat_lcdm_obj(Om):
        fv = lcdm_template(bins, Om, 0.0)
        if fv is None:
            return 1e12
        _, c2 = exact_profile_s_chi2(d_vec, C_inv, fv)
        return c2

    res_flat = minimize_scalar(flat_lcdm_obj, bounds=(0.05, 0.95), method="bounded", options={"xatol": 1e-11})
    Om_flat_opt = float(res_flat.x)
    s_flat_opt, chi2_flat_opt = exact_profile_s_chi2(d_vec, C_inv, lcdm_template(bins, Om_flat_opt, 0.0))

    def open_lcdm_obj(params):
        Om, Ok = float(params[0]), float(params[1])
        if Om <= 0.01 or Om >= 1.5 or abs(Ok) > 1.5:
            return 1e12
        fv = lcdm_template(bins, Om, Ok)
        if fv is None:
            return 1e12
        _, c2 = exact_profile_s_chi2(d_vec, C_inv, fv)
        return c2

    res_open = minimize(open_lcdm_obj, [Om_flat_opt, 0.0], method="Nelder-Mead",
                        options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 4000})
    Om_open_opt, Ok_open_opt = float(res_open.x[0]), float(res_open.x[1])
    s_open_opt, chi2_open_opt = exact_profile_s_chi2(d_vec, C_inv, lcdm_template(bins, Om_open_opt, Ok_open_opt))

    s_pl, chi2_pl = exact_profile_s_chi2(d_vec, C_inv, lcdm_template(bins, 0.3153, 0.0))
    s_dc, chi2_dc = exact_profile_s_chi2(d_vec, C_inv, lcdm_template(bins, 0.3034, 0.0))

    coasting_specs = [
        ("Coasting_2601.08031_Eq3.44_EinsteinFrame_ca=2/7", 2.0 / 7.0,   49.0 / 4.0),
        ("Coasting_2601.08031_Eq3.44_eps=-27/28_ca=15/28", 15.0 / 28.0, (28.0 / 15.0) ** 2),
        ("Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4",     0.75,        16.0 / 9.0),
        ("Coasting_2601.08031_Eq3.44_eps=-5/8_ca=7/8",     0.875,       64.0 / 49.0),
        ("Coasting_Milne_ca=1",                            1.0,         1.0),
        ("Coasting_2609.08955_eps=-1/4_ca=5/4",            1.25,        16.0 / 25.0),
        ("Coasting_2509.24753_Eq3.55_eps=0_ca=3/2",        1.5,         4.0 / 9.0),
        ("Coasting_Flat_Rh=ct_k=0",                        None,        0.0),
    ]

    def summarize_model(chi2_v, k_param, s_v, extra=None):
        dof = N_pts - k_param
        aic = chi2_v + 2.0 * k_param
        bic = chi2_v + k_param * math.log(N_pts)
        aic_ref = chi2_flat_opt + 2.0 * 2
        bic_ref = chi2_flat_opt + 2 * math.log(N_pts)
        dchi2_vs_flat = chi2_v - chi2_flat_opt
        dchi2_vs_pl = chi2_v - chi2_pl
        gof_sig, gof_p = gaussian_sigma_from_chi2(chi2_v, dof)
        row = {
            "chi2": chi2_v,
            "k_params": k_param,
            "dof": dof,
            "s_opt_c_over_H0rd": s_v,
            "AIC": aic,
            "BIC": bic,
            "delta_chi2_vs_FlatLCDM_free": dchi2_vs_flat,
            "delta_chi2_vs_FlatLCDM_Planck18": dchi2_vs_pl,
            "delta_AIC_vs_FlatLCDM_free": aic - aic_ref,
            "delta_BIC_vs_FlatLCDM_free": bic - bic_ref,
            "gof_p_value": gof_p,
            "gof_gaussian_sigma": gof_sig,
            "sqrt_delta_chi2_vs_FlatLCDM_free": math.sqrt(max(0.0, dchi2_vs_flat)),
            "sqrt_delta_chi2_vs_Planck18": math.sqrt(max(0.0, dchi2_vs_pl)),
        }
        if extra:
            row.update(extra)
        return row

    models_out = {
        "Flat_LCDM_free_Om": summarize_model(chi2_flat_opt, 2, s_flat_opt, {"Omega_m_opt": Om_flat_opt, "Omega_k": 0.0}),
        "Open_LCDM_free_Om_Ok": summarize_model(chi2_open_opt, 3, s_open_opt, {"Omega_m_opt": Om_open_opt, "Omega_k_opt": Ok_open_opt}),
        "Flat_LCDM_Planck18_Om0.3153": summarize_model(chi2_pl, 1, s_pl, {"Omega_m": 0.3153, "Omega_k": 0.0}),
        "Flat_LCDM_DESI_CMB_Om0.3034": summarize_model(chi2_dc, 1, s_dc, {"Omega_m": 0.3034, "Omega_k": 0.0}),
    }

    for mname, ca_val, ok_val in coasting_specs:
        fv = coasting_template(bins, ok_val)
        s_v, c2_v = exact_profile_s_chi2(d_vec, C_inv, fv)
        if mname == "Coasting_Milne_ca=1":
            r_chk = minimize_scalar(lambda sv: float((d_vec - sv * fv) @ C_inv @ (d_vec - sv * fv)),
                                    bounds=(1.0, 100.0), method="bounded", options={"xatol": 1e-12})
            assert abs(float(r_chk.fun) - c2_v) < 1e-10
        models_out[mname] = summarize_model(c2_v, 1, s_v, {"c_a": ca_val, "Omega_k": ok_val})

    fv_rip = k0_big_rip_template(bins)
    s_rip, c2_rip = exact_profile_s_chi2(d_vec, C_inv, fv_rip)
    models_out["k0_ReversedTime_BigRip_p=-1/3_q=-4"] = summarize_model(c2_rip, 1, s_rip, {"p": -1.0 / 3.0, "q": -4.0, "Omega_k": 0.0})

    ap_bins = [b for b in bins if b["type"] == "DM_DH"]
    n_ap = len(ap_bins)
    ap_obs = []
    for b in ap_bins:
        F_obs = b["DM"] / b["DH"]
        rel_var = (b["sDM"] / b["DM"]) ** 2 + (b["sDH"] / b["DH"]) ** 2 - 2.0 * b["r"] * (b["sDM"] / b["DM"]) * (b["sDH"] / b["DH"])
        sF = F_obs * math.sqrt(rel_var)
        ap_obs.append({"name": b["name"], "z": b["z"], "DM": b["DM"], "sDM": b["sDM"], "DH": b["DH"], "sDH": b["sDH"], "F_AP_obs": F_obs, "sigma_F_AP": sF})

    def eval_ap_chi2(pred_F_fn, k_ap=0):
        c2_lin = 0.0
        c2_exact_bin_prof = 0.0
        for row, b in zip(ap_obs, ap_bins):
            F_th = pred_F_fn(b["z"])
            c2_lin += ((row["F_AP_obs"] - F_th) / row["sigma_F_AP"]) ** 2
            sM, sH, r = b["sDM"], b["sDH"], b["r"]
            C2 = np.array([[sM ** 2, r * sM * sH], [r * sM * sH, sH ** 2]], dtype=float)
            _, c2_b = exact_profile_s_chi2(np.array([b["DM"], b["DH"]], dtype=float), np.linalg.inv(C2), np.array([F_th, 1.0], dtype=float))
            c2_exact_bin_prof += c2_b
        dof_ap = n_ap - k_ap
        sig_lin, p_lin = gaussian_sigma_from_chi2(c2_lin, dof_ap)
        sig_ex, p_ex = gaussian_sigma_from_chi2(c2_exact_bin_prof, dof_ap)
        return {
            "dof": dof_ap,
            "chi2_ratio_errprop": c2_lin,
            "gof_sigma_errprop": sig_lin,
            "gof_p_errprop": p_lin,
            "chi2_exact_per_bin_2D_profiled": c2_exact_bin_prof,
            "gof_sigma_exact_2D": sig_ex,
            "gof_p_exact_2D": p_ex,
        }

    ap_models = {}
    for mname, _, ok_val in coasting_specs:
        ap_models[mname] = eval_ap_chi2(lambda z, ok=ok_val: (1.0 + z) * transverse_distance_dimless(math.log(1.0 + z), ok), k_ap=0)
    ap_models["k0_ReversedTime_BigRip_p=-1/3_q=-4"] = eval_ap_chi2(
        lambda z: 0.25 * (((1.0 + z) ** 4) - 1.0) / ((1.0 + z) ** 3), k_ap=0
    )

    def lcdm_F_AP(z, Om):
        Ez = math.sqrt(Om * ((1.0 + z) ** 3) + (1.0 - Om))
        chi_z, _ = quad(lambda zp: 1.0 / math.sqrt(Om * ((1.0 + zp) ** 3) + (1.0 - Om)), 0.0, z, epsabs=1e-13, epsrel=1e-13)
        return Ez * chi_z

    ap_models["Flat_LCDM_Planck18_Om0.3153"] = eval_ap_chi2(lambda z: lcdm_F_AP(z, 0.3153), k_ap=0)
    ap_models["Flat_LCDM_DESI_CMB_Om0.3034"] = eval_ap_chi2(lambda z: lcdm_F_AP(z, 0.3034), k_ap=0)
    res_ap_om = minimize_scalar(
        lambda om: eval_ap_chi2(lambda z, o=om: lcdm_F_AP(z, o), k_ap=1)["chi2_exact_per_bin_2D_profiled"],
        bounds=(0.05, 0.95), method="bounded", options={"xatol": 1e-10},
    )
    Om_ap_opt = float(res_ap_om.x)
    ap_opt_row = eval_ap_chi2(lambda z: lcdm_F_AP(z, Om_ap_opt), k_ap=1)
    ap_opt_row["Omega_m_AP_opt"] = Om_ap_opt
    ap_models["Flat_LCDM_free_Om_AP_opt"] = ap_opt_row

    # Store smooth model curves for publication plotting (zero hardcoded curves in generate_figures.py!)
    z_curve = [float(z) for z in np.linspace(0.15, 2.50, 48)]

    def _eval_curves_lcdm(Om, s_v):
        dm_l, dh_l = [], []
        for z in z_curve:
            Ez = math.sqrt(Om * ((1.0 + z) ** 3) + (1.0 - Om))
            chi_z, _ = quad(lambda zp: 1.0 / math.sqrt(Om * ((1.0 + zp) ** 3) + (1.0 - Om)), 0.0, z, epsabs=1e-12, epsrel=1e-12)
            dm_l.append(s_v * chi_z)
            dh_l.append(s_v / Ez)
        return {"DM_over_rd": dm_l, "DH_over_rd": dh_l}

    def _eval_curves_coasting(Ok, s_v):
        dm_l = [s_v * transverse_distance_dimless(math.log(1.0 + z), Ok) for z in z_curve]
        dh_l = [s_v / (1.0 + z) for z in z_curve]
        return {"DM_over_rd": dm_l, "DH_over_rd": dh_l}

    plot_curves = {
        "z_grid": z_curve,
        "Flat_LCDM_free_Om": _eval_curves_lcdm(Om_flat_opt, s_flat_opt),
        "Coasting_Flat_Rh=ct_k=0": _eval_curves_coasting(0.0, models_out["Coasting_Flat_Rh=ct_k=0"]["s_opt_c_over_H0rd"]),
        "Coasting_2509.24753_Eq3.55_eps=0_ca=3/2": _eval_curves_coasting(4.0 / 9.0, models_out["Coasting_2509.24753_Eq3.55_eps=0_ca=3/2"]["s_opt_c_over_H0rd"]),
        "Coasting_Milne_ca=1": _eval_curves_coasting(1.0, models_out["Coasting_Milne_ca=1"]["s_opt_c_over_H0rd"]),
        "Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4": _eval_curves_coasting(16.0 / 9.0, models_out["Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4"]["s_opt_c_over_H0rd"]),
    }

    return {
        "dataset": dataset_name,
        "n_data_points": N_pts,
        "full_BAO_models": models_out,
        "scale_free_AP_ratio_obs": ap_obs,
        "scale_free_AP_models": ap_models,
        "plot_curves": plot_curves,
    }


def load_official_cobaya_bao(mean_file, cov_file):
    rows = []
    with open(mean_file, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            rows.append((float(parts[0]), float(parts[1]), parts[2]))
    d_vec = np.array([r[1] for r in rows], dtype=float)
    C_mat = np.loadtxt(cov_file, dtype=float)
    assert C_mat.shape == (len(rows), len(rows))
    C_inv = np.linalg.inv(C_mat)
    # Build paired AP blocks from identical-z (DM_over_rs, DH_over_rs) rows
    by_z = {}
    for idx, (zv, val, qty) in enumerate(rows):
        by_z.setdefault(zv, {})[qty] = (idx, val)
    ap_blocks = []
    for zv in sorted(by_z):
        entry = by_z[zv]
        if "DM_over_rs" in entry and "DH_over_rs" in entry:
            iM, vM = entry["DM_over_rs"]
            iH, vH = entry["DH_over_rs"]
            C2 = np.array([[C_mat[iM, iM], C_mat[iM, iH]], [C_mat[iH, iM], C_mat[iH, iH]]], dtype=float)
            sM, sH = math.sqrt(C2[0, 0]), math.sqrt(C2[1, 1])
            r_corr = C2[0, 1] / (sM * sH)
            ap_blocks.append({"name": f"z={zv:.3f}", "z": zv, "DM": vM, "sDM": sM, "DH": vH, "sDH": sH, "r": r_corr, "C2": C2})
    return rows, d_vec, C_mat, C_inv, ap_blocks


def _eval_template_rows(rows, dM_fn, dH_fn):
    f_list = []
    for zv, _, qty in rows:
        dM = dM_fn(zv)
        dH = dH_fn(zv)
        if dM is None or dH is None:
            return None
        if qty == "DV_over_rs":
            f_list.append((zv * (dM ** 2) * dH) ** (1.0 / 3.0))
        elif qty == "DM_over_rs":
            f_list.append(dM)
        elif qty == "DH_over_rs":
            f_list.append(dH)
        else:
            raise ValueError(f"Unknown BAO quantity: {qty}")
    return np.array(f_list, dtype=float)


def fit_official_cobaya_dataset(dataset_name, mean_file, cov_file):
    rows, d_vec, C_mat, C_inv, ap_blocks = load_official_cobaya_bao(mean_file, cov_file)
    N_pts = len(d_vec)

    def _lcdm_f(Om, Ok=0.0):
        OL = 1.0 - Om - Ok
        z_max = max(r[0] for r in rows)
        for zp_chk in np.linspace(0.0, z_max, 40):
            if Om * ((1.0 + zp_chk) ** 3) + Ok * ((1.0 + zp_chk) ** 2) + OL <= 1e-12:
                return None

        def dM_fn(z):
            chi_z, _ = quad(lambda zp: 1.0 / math.sqrt(Om * ((1.0 + zp) ** 3) + Ok * ((1.0 + zp) ** 2) + OL), 0.0, z, epsabs=1e-13, epsrel=1e-13)
            return transverse_distance_dimless(chi_z, Ok)

        def dH_fn(z):
            return 1.0 / math.sqrt(Om * ((1.0 + z) ** 3) + Ok * ((1.0 + z) ** 2) + OL)

        return _eval_template_rows(rows, dM_fn, dH_fn)

    def _coasting_f(Ok):
        return _eval_template_rows(rows, lambda z: transverse_distance_dimless(math.log(1.0 + z), Ok), lambda z: 1.0 / (1.0 + z))

    def _big_rip_f():
        return _eval_template_rows(rows, lambda z: 0.25 * (((1.0 + z) ** 4) - 1.0), lambda z: (1.0 + z) ** 3)

    res_flat = minimize_scalar(
        lambda Om: 1e12 if _lcdm_f(Om, 0.0) is None else exact_profile_s_chi2(d_vec, C_inv, _lcdm_f(Om, 0.0))[1],
        bounds=(0.05, 0.95), method="bounded", options={"xatol": 1e-11},
    )
    Om_flat_opt = float(res_flat.x)
    s_flat_opt, chi2_flat_opt = exact_profile_s_chi2(d_vec, C_inv, _lcdm_f(Om_flat_opt, 0.0))

    def open_obj(params):
        Om, Ok = float(params[0]), float(params[1])
        if Om <= 0.01 or Om >= 1.5 or abs(Ok) > 1.5:
            return 1e12
        fv = _lcdm_f(Om, Ok)
        return 1e12 if fv is None else exact_profile_s_chi2(d_vec, C_inv, fv)[1]

    res_open = minimize(open_obj, [Om_flat_opt, 0.0], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 4000})
    Om_open_opt, Ok_open_opt = float(res_open.x[0]), float(res_open.x[1])
    s_open_opt, chi2_open_opt = exact_profile_s_chi2(d_vec, C_inv, _lcdm_f(Om_open_opt, Ok_open_opt))
    s_pl, chi2_pl = exact_profile_s_chi2(d_vec, C_inv, _lcdm_f(0.3153, 0.0))
    s_dc, chi2_dc = exact_profile_s_chi2(d_vec, C_inv, _lcdm_f(0.3034, 0.0))

    coasting_specs = [
        ("Coasting_2601.08031_Eq3.44_EinsteinFrame_ca=2/7", 2.0 / 7.0,   49.0 / 4.0),
        ("Coasting_2601.08031_Eq3.44_eps=-27/28_ca=15/28", 15.0 / 28.0, (28.0 / 15.0) ** 2),
        ("Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4",     0.75,        16.0 / 9.0),
        ("Coasting_2601.08031_Eq3.44_eps=-5/8_ca=7/8",     0.875,       64.0 / 49.0),
        ("Coasting_Milne_ca=1",                            1.0,         1.0),
        ("Coasting_2609.08955_eps=-1/4_ca=5/4",            1.25,        16.0 / 25.0),
        ("Coasting_2509.24753_Eq3.55_eps=0_ca=3/2",        1.5,         4.0 / 9.0),
        ("Coasting_Flat_Rh=ct_k=0",                        None,        0.0),
    ]

    def summarize_model(chi2_v, k_param, s_v, extra=None):
        dof = N_pts - k_param
        aic = chi2_v + 2.0 * k_param
        bic = chi2_v + k_param * math.log(N_pts)
        dchi2_vs_flat = chi2_v - chi2_flat_opt
        dchi2_vs_pl = chi2_v - chi2_pl
        gof_sig, gof_p = gaussian_sigma_from_chi2(chi2_v, dof)
        row = {
            "chi2": chi2_v, "k_params": k_param, "dof": dof, "s_opt_c_over_H0rd": s_v,
            "AIC": aic, "BIC": bic,
            "delta_chi2_vs_FlatLCDM_free": dchi2_vs_flat,
            "delta_chi2_vs_FlatLCDM_Planck18": dchi2_vs_pl,
            "delta_AIC_vs_FlatLCDM_free": aic - (chi2_flat_opt + 4.0),
            "delta_BIC_vs_FlatLCDM_free": bic - (chi2_flat_opt + 2.0 * math.log(N_pts)),
            "gof_p_value": gof_p, "gof_gaussian_sigma": gof_sig,
            "sqrt_delta_chi2_vs_FlatLCDM_free": math.sqrt(max(0.0, dchi2_vs_flat)),
            "sqrt_delta_chi2_vs_Planck18": math.sqrt(max(0.0, dchi2_vs_pl)),
        }
        if extra:
            row.update(extra)
        return row

    models_out = {
        "Flat_LCDM_free_Om": summarize_model(chi2_flat_opt, 2, s_flat_opt, {"Omega_m_opt": Om_flat_opt, "Omega_k": 0.0}),
        "Open_LCDM_free_Om_Ok": summarize_model(chi2_open_opt, 3, s_open_opt, {"Omega_m_opt": Om_open_opt, "Omega_k_opt": Ok_open_opt}),
        "Flat_LCDM_Planck18_Om0.3153": summarize_model(chi2_pl, 1, s_pl, {"Omega_m": 0.3153, "Omega_k": 0.0}),
        "Flat_LCDM_DESI_CMB_Om0.3034": summarize_model(chi2_dc, 1, s_dc, {"Omega_m": 0.3034, "Omega_k": 0.0}),
    }
    for mname, ca_val, ok_val in coasting_specs:
        s_v, c2_v = exact_profile_s_chi2(d_vec, C_inv, _coasting_f(ok_val))
        models_out[mname] = summarize_model(c2_v, 1, s_v, {"c_a": ca_val, "Omega_k": ok_val})
    s_rip, c2_rip = exact_profile_s_chi2(d_vec, C_inv, _big_rip_f())
    models_out["k0_ReversedTime_BigRip_p=-1/3_q=-4"] = summarize_model(c2_rip, 1, s_rip, {"p": -1.0 / 3.0, "q": -4.0, "Omega_k": 0.0})

    n_ap = len(ap_blocks)
    ap_obs = []
    for b in ap_blocks:
        F_obs = b["DM"] / b["DH"]
        rel_var = (b["sDM"] / b["DM"]) ** 2 + (b["sDH"] / b["DH"]) ** 2 - 2.0 * b["r"] * (b["sDM"] / b["DM"]) * (b["sDH"] / b["DH"])
        ap_obs.append({"name": b["name"], "z": b["z"], "DM": b["DM"], "sDM": b["sDM"], "DH": b["DH"], "sDH": b["sDH"], "F_AP_obs": F_obs, "sigma_F_AP": F_obs * math.sqrt(rel_var)})

    def eval_ap_chi2(pred_F_fn, k_ap=0):
        c2_lin = 0.0
        c2_ex = 0.0
        for row, b in zip(ap_obs, ap_blocks):
            F_th = pred_F_fn(b["z"])
            c2_lin += ((row["F_AP_obs"] - F_th) / row["sigma_F_AP"]) ** 2
            _, c2_b = exact_profile_s_chi2(np.array([b["DM"], b["DH"]], dtype=float), np.linalg.inv(b["C2"]), np.array([F_th, 1.0], dtype=float))
            c2_ex += c2_b
        dof_ap = n_ap - k_ap
        sig_lin, p_lin = gaussian_sigma_from_chi2(c2_lin, dof_ap)
        sig_ex, p_ex = gaussian_sigma_from_chi2(c2_ex, dof_ap)
        return {
            "dof": dof_ap, "chi2_ratio_errprop": c2_lin, "gof_sigma_errprop": sig_lin, "gof_p_errprop": p_lin,
            "chi2_exact_per_bin_2D_profiled": c2_ex, "gof_sigma_exact_2D": sig_ex, "gof_p_exact_2D": p_ex,
        }

    ap_models = {}
    for mname, _, ok_val in coasting_specs:
        ap_models[mname] = eval_ap_chi2(lambda z, ok=ok_val: (1.0 + z) * transverse_distance_dimless(math.log(1.0 + z), ok), k_ap=0)
    ap_models["k0_ReversedTime_BigRip_p=-1/3_q=-4"] = eval_ap_chi2(lambda z: 0.25 * (((1.0 + z) ** 4) - 1.0) / ((1.0 + z) ** 3), k_ap=0)

    def lcdm_F_AP(z, Om):
        Ez = math.sqrt(Om * ((1.0 + z) ** 3) + (1.0 - Om))
        chi_z, _ = quad(lambda zp: 1.0 / math.sqrt(Om * ((1.0 + zp) ** 3) + (1.0 - Om)), 0.0, z, epsabs=1e-13, epsrel=1e-13)
        return Ez * chi_z

    ap_models["Flat_LCDM_Planck18_Om0.3153"] = eval_ap_chi2(lambda z: lcdm_F_AP(z, 0.3153), k_ap=0)
    ap_models["Flat_LCDM_DESI_CMB_Om0.3034"] = eval_ap_chi2(lambda z: lcdm_F_AP(z, 0.3034), k_ap=0)
    res_ap = minimize_scalar(lambda om: eval_ap_chi2(lambda z, o=om: lcdm_F_AP(z, o), k_ap=1)["chi2_exact_per_bin_2D_profiled"], bounds=(0.05, 0.95), method="bounded", options={"xatol": 1e-10})
    ap_opt = eval_ap_chi2(lambda z: lcdm_F_AP(z, float(res_ap.x)), k_ap=1)
    ap_opt["Omega_m_AP_opt"] = float(res_ap.x)
    ap_models["Flat_LCDM_free_Om_AP_opt"] = ap_opt

    z_curve = [float(z) for z in np.linspace(0.15, 2.50, 48)]
    plot_curves = {
        "z_grid": z_curve,
        "Flat_LCDM_free_Om": {
            "DM_over_rd": [s_flat_opt * quad(lambda zp: 1.0 / math.sqrt(Om_flat_opt * ((1.0 + zp) ** 3) + (1.0 - Om_flat_opt)), 0.0, z, epsabs=1e-12, epsrel=1e-12)[0] for z in z_curve],
            "DH_over_rd": [s_flat_opt / math.sqrt(Om_flat_opt * ((1.0 + z) ** 3) + (1.0 - Om_flat_opt)) for z in z_curve],
        },
        "Coasting_Flat_Rh=ct_k=0": {
            "DM_over_rd": [models_out["Coasting_Flat_Rh=ct_k=0"]["s_opt_c_over_H0rd"] * math.log(1.0 + z) for z in z_curve],
            "DH_over_rd": [models_out["Coasting_Flat_Rh=ct_k=0"]["s_opt_c_over_H0rd"] / (1.0 + z) for z in z_curve],
        },
        "Coasting_2509.24753_Eq3.55_eps=0_ca=3/2": {
            "DM_over_rd": [models_out["Coasting_2509.24753_Eq3.55_eps=0_ca=3/2"]["s_opt_c_over_H0rd"] * transverse_distance_dimless(math.log(1.0 + z), 4.0 / 9.0) for z in z_curve],
            "DH_over_rd": [models_out["Coasting_2509.24753_Eq3.55_eps=0_ca=3/2"]["s_opt_c_over_H0rd"] / (1.0 + z) for z in z_curve],
        },
        "Coasting_Milne_ca=1": {
            "DM_over_rd": [models_out["Coasting_Milne_ca=1"]["s_opt_c_over_H0rd"] * transverse_distance_dimless(math.log(1.0 + z), 1.0) for z in z_curve],
            "DH_over_rd": [models_out["Coasting_Milne_ca=1"]["s_opt_c_over_H0rd"] / (1.0 + z) for z in z_curve],
        },
        "Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4": {
            "DM_over_rd": [models_out["Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4"]["s_opt_c_over_H0rd"] * transverse_distance_dimless(math.log(1.0 + z), 16.0 / 9.0) for z in z_curve],
            "DH_over_rd": [models_out["Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4"]["s_opt_c_over_H0rd"] / (1.0 + z) for z in z_curve],
        },
    }
    return {
        "dataset": dataset_name, "n_data_points": N_pts,
        "full_BAO_models": models_out, "scale_free_AP_ratio_obs": ap_obs,
        "scale_free_AP_models": ap_models, "plot_curves": plot_curves,
    }


def build_g2_axiverse_category_a_benchmark():
    r_g_sun_km = 1.476625038050125
    hbar_c_eV_km = 1.973269804e-10
    mu_scale_1Msun_eV = hbar_c_eV_km / r_g_sun_km

    def resonance_window_eV(M_min_sun, M_max_sun, alpha_lo=0.05, alpha_hi=0.45):
        return {
            "M_BH_Msun_range": [M_min_sun, M_max_sun],
            "mu_eV_window": [alpha_lo * mu_scale_1Msun_eV / M_max_sun, alpha_hi * mu_scale_1Msun_eV / M_min_sun],
        }

    return {
        "epistemic_category": "A_11D_SUGRA_conditional_benchmark",
        "prediction_scope": "conditional_11D_SUGRA_compactification_not_parameter_free_IKKT_or_BFSS",
        "gravitational_atom_scale_1Msun_eV": mu_scale_1Msun_eV,
        "resonance_windows": {
            "stellar_mass_BH_5_to_100_Msun": resonance_window_eV(5.0, 100.0),
            "SMBH_1e6_to_1e10_Msun": resonance_window_eV(1.0e6, 1.0e10),
        },
        "verified_primary_literature_benchmarks": [
            {
                "citation": "Stott & Marsh (2018), PRD 98, 083006 [arXiv:1805.02016]",
                "scope": "Statistical multi-axion string/M-theory axiverse Kerr-spin bounds",
            },
            {
                "citation": "Baryakhtar, Galanis, Lasenby & Simon (2021), PRD 103, 095019 [arXiv:2011.11646]",
                "scope": "Quartic self-interaction saturation weakening spin-down below f_a ~ 1e15-1e16 GeV",
            },
            {
                "citation": "Witte & Mummery (2025), PRD [arXiv:2412.03655]",
                "scope": "Relativistic higher-order states Bayesian stellar-BH spin constraints",
            },
            {
                "citation": "LIGO-Virgo-KAGRA Collaboration (Aug 2026) [arXiv:2608.11620]",
                "scope": "O4b-O4c1 directed long-transient gravitational-wave searches disfavoring vector boson 2.80-3.95e-13 eV",
            },
        ],
    }


def run():
    t0 = time.perf_counter()
    weyl_k1 = audit_weyl_invariance_and_k_minus_1()
    k0_audit = audit_k_zero_gass_steinacker_and_one_loop_ym_benchmark()
    mirage_audit = audit_hierarchy_inversion_and_mirage()
    data_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "desi_bao")
    desi_dr2 = fit_official_cobaya_dataset(
        "DESI_DR2_Official_Cobaya_2503.14738",
        os.path.join(data_dir, "desi_dr2_gaussian_bao_ALL_GCcomb_mean.txt"),
        os.path.join(data_dir, "desi_dr2_gaussian_bao_ALL_GCcomb_cov.txt"),
    )
    desi_dr1 = fit_official_cobaya_dataset(
        "DESI_DR1_Official_Cobaya_2404.03002",
        os.path.join(data_dir, "desi_dr1_gaussian_bao_ALL_GCcomb_mean.txt"),
        os.path.join(data_dir, "desi_dr1_gaussian_bao_ALL_GCcomb_cov.txt"),
    )
    desi_dr2_rounded = fit_desi_dataset("DESI_DR2_Table4_Rounded_Crosscheck", DESI_DR2_BINS)
    cat_a = build_g2_axiverse_category_a_benchmark()
    rt = round(time.perf_counter() - t0, 4)

    dr2_m = desi_dr2["full_BAO_models"]
    br_m34 = weyl_k1["const_eps_branches"]["eps=-3/4_MantaSteinacker_2509.24753"]
    br_2609 = weyl_k1["const_eps_branches"]["eps=-1/4_Steinacker_2609.08955_unshifted"]
    br_rotk = weyl_k1["const_eps_branches"]["eps=-27/28_Mirage_2601.08031_Eq3.44_rotK"]
    hi_0 = mirage_audit["hierarchy_inversion_branches"]["eps=0_rigid"]["Weyl_invariant_ratio_exponents_ym"]
    hi_m34 = mirage_audit["hierarchy_inversion_branches"]["eps=-3/4_2509.24753_rho_const"]["Weyl_invariant_ratio_exponents_ym"]

    verdict = {
        "weyl_invariance_and_k_minus_1_sum_rule_exact": bool(
            weyl_k1["weyl_invariance_symbolic_exact"]
            and weyl_k1["weyl_invariance_max_num_err"] < 1e-14
            and weyl_k1["k_minus_1_sum_rule_symbolic_exact"]
            and weyl_k1["radial_deviation_minus_delta_dot_exact"]
            and weyl_k1["k_minus_1_frame_indep_MESSENGER_excl_factor"] > 3400.0
            and weyl_k1["k_minus_1_frame_indep_symmetric_max_excl_factor"] > 2060.0
            and weyl_k1["k_minus_1_Einstein_frame_clock_excl_factor"] > 2.0e8
            and abs(br_m34["c_a_Einstein"]) < 1e-14
            and br_m34["Einstein_frame_clock_excl_factor"] is None
            and abs(br_2609["rho_power_of_a_G"] - 0.8) < 1e-14
            and abs(br_2609["G_frame_alphadot_over_alpha_per_H0"] - (-1.6)) < 1e-14
            and abs(br_2609["c_a_Einstein"] - (-2.0 / 3.0)) < 1e-14
            and abs(br_rotk["G_frame_alphadot_over_alpha_per_H0"] - (+1.6)) < 1e-14
            and abs(br_rotk["c_a_Einstein"] - (2.0 / 7.0)) < 1e-14
            and abs(br_rotk["Omega_k_Einstein"] - (49.0 / 4.0)) < 1e-12
            and br_rotk["Einstein_frame_forward_time_expanding"]
        ),
        "rho_const_late_time_ode_and_exact_coth_turnaround_audit": bool(
            weyl_k1["rho_const_transient_audit"]["ode_symbolic_exact"]
            and weyl_k1["rho_const_transient_audit"]["ode_dop853_max_err"] < 1e-12
            and weyl_k1["rho_const_transient_audit"]["q_Einstein_equals_12_over_u_exact"]
            and weyl_k1["rho_const_transient_audit"]["one_plus_eps_CMB_upper_bound_if_tau_gg_1"] < 1e-9
            and abs(weyl_k1["rho_const_transient_audit"]["exact_coth_turnaround_tau_star"] - 0.5 * math.log(7.0)) < 1e-14
            and all(
                v["strictly_gt_tau_star"] and abs(v["b_minus_4y_at_tau_min"]) < 1e-6
                for v in weyl_k1["rho_const_transient_audit"]["coth_positive_solution_minima_gt_tau_star"].values()
            )
            and weyl_k1["rho_const_transient_audit"]["cmb_elapsed_tau_example_tau0_100_u0_em90"]["tau_z_1100"] < -12.0
            and weyl_k1["rho_const_transient_audit"]["coth_no_minimum_counterexample_y_taustar_1"]["comparison_identity_exact"]
            and weyl_k1["rho_const_transient_audit"]["coth_no_minimum_counterexample_y_taustar_1"]["comparison_Z_lt_4_over_b_identity_exact"]
            and weyl_k1["rho_const_transient_audit"]["cmb_jacobian_1_over_1_plus_eps_lower_bound"] > 5.3e9
            and weyl_k1["rho_const_transient_audit"]["coth_no_minimum_counterexample_y_taustar_1"]["y_min_on_taustar_to_15"] > 0.25
            and weyl_k1["rho_const_transient_audit"]["coth_no_minimum_counterexample_y_taustar_1"]["max_yprime_on_taustar_to_15"] < 0.0
            and weyl_k1["rho_const_transient_audit"]["exact_coth_vs_late_rel_diff_tau25_to_3p5"] < 1e-2
            and weyl_k1["rho_const_transient_audit"]["exact_coth_vs_late_ratio_tau5_to_0p2_turnaround"] > 10.0
        ),
        "k_zero_ermakov_duffing_sum_rule_h3_counterexample_and_1loop_benchmark": bool(
            k0_audit["frictionless_operator_symbolic_exact"]
            and k0_audit["ermakov_duffing_energy_conservation_exact"]
            and k0_audit["ermakov_duffing_ode_audit"]["rel_energy_conservation_err"] < 1e-11
            and k0_audit["k_zero_sum_rule_symbolic_exact"]
            and k0_audit["forward_time_identity_exact"]
            and k0_audit["k0_arbitrary_frame_p_m2_Om_t10_ratio_5_8_exact"]
            and k0_audit["h3_arbitrary_omega_p_minus_1_3_counterexample"]["zero_today_drift_exact"]
            and k0_audit["one_loop_ym_running_benchmark"]["clock_excl_factor_conservative_1H0"] > 2.0e5
            and k0_audit["one_loop_ym_running_benchmark"]["one_loop_B_over_b_denominator_bound"]["clock_excl_factor_eta_0p01"] > 2.45e5
            and k0_audit["one_loop_ym_running_benchmark"]["one_loop_B_over_b_denominator_bound"]["counterexample_strictly_below_H0_over_Lmax"]
            and k0_audit["one_loop_ym_running_benchmark"]["arbitrary_frame_ratio_lt_inv_L_cosmo_max"]
            and k0_audit["reversed_time_big_rip_edge_check"]["arbitrary_frame_joint_constraint_control_p_m0p5_s_m1e8"]["alpha_dot_over_alpha_yr_inv"] < FILZINGER_ALPHADOT_BOUND
            and k0_audit["reversed_time_big_rip_edge_check"]["arbitrary_frame_joint_constraint_control_p_m0p5_s_m1e8"]["G_tilde_dot_over_G_tilde_H_tilde"] > 1.99
        ),
        "hierarchy_inversion_corrected_LUV_and_mirage_first_peak_exact": bool(
            mirage_audit["hierarchy_inversion_branches"]["eps=-3/4_2509.24753_rho_const"]["hierarchy_strictly_inverted_ym"]
            and mirage_audit["hierarchy_inversion_branches"]["eps=-1/4_2609.08955_unshifted"]["hierarchy_strictly_inverted_ym"]
            and mirage_audit["hierarchy_inversion_branches"]["eps=-27/28_2601.08031_Eq3.44_rotK"]["uv_ir_Planck_inverted"]
            and abs(hi_0["L_Pl_over_L_UV"] - 1.75) < 1e-14
            and abs(hi_m34["L_Pl_over_L_UV"] - 0.75) < 1e-14
            and mirage_audit["mirage_first_peak_mass"]["symbolic_pi_2_minus_1_exact"]
            and abs(mirage_audit["mirage_first_peak_mass"]["exact_integral_over_M"] - (0.5 * math.pi - 1.0)) < 1e-14
            and mirage_audit["quadratic_acceleration_and_bounds"]["quadratic_expansion_exact"]
            and mirage_audit["quadratic_acceleration_and_bounds"]["opposite_sign_attractive_vs_repulsive"]
            and mirage_audit["quadratic_acceleration_and_bounds"]["INPOP19a_90CL_Lcross_pc"] > 1.27
        ),
        "desi_dr2_and_dr1_official_cobaya_bao_falsify_coasting_and_big_rip": bool(
            dr2_m["Flat_LCDM_free_Om"]["chi2"] < 11.0
            and dr2_m["Coasting_Flat_Rh=ct_k=0"]["chi2"] > 180.0
            and dr2_m["Coasting_2509.24753_Eq3.55_eps=0_ca=3/2"]["chi2"] > 270.0
            and dr2_m["Coasting_Milne_ca=1"]["chi2"] > 560.0
            and dr2_m["Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4"]["chi2"] > 1300.0
            and dr2_m["Coasting_2609.08955_eps=-1/4_ca=5/4"]["chi2"] > 350.0
            and dr2_m["Coasting_2601.08031_Eq3.44_eps=-27/28_ca=15/28"]["chi2"] > 4400.0
            and dr2_m["Coasting_2601.08031_Eq3.44_EinsteinFrame_ca=2/7"]["chi2"] > 40000.0
            and dr2_m["k0_ReversedTime_BigRip_p=-1/3_q=-4"]["chi2"] > 90000.0
            and desi_dr1["full_BAO_models"]["Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4"]["chi2"] > 420.0
            and abs(desi_dr2_rounded["full_BAO_models"]["Flat_LCDM_free_Om"]["chi2"] - 10.54) < 0.02
            and cat_a["epistemic_category"] == "A_11D_SUGRA_conditional_benchmark"
        ),
    }

    return {
        "meta": {"module": "mod5_clock_desi_mirage", "runtime_sec": rt},
        "epistemic_classification": {
            "weyl_sum_rule_and_desi_bao": "B_new_analytic_no_go_and_observational_falsification",
            "hierarchy_inversion_and_mirage_corrections": "B_new_analytic_corrections_and_constraints",
            "kerr_bh_superradiance": "A_11D_SUGRA_conditional_benchmark",
        },
        "weyl_invariance_and_k_minus_1": weyl_k1,
        "k_zero_gass_steinacker_and_one_loop_ym_benchmark": k0_audit,
        "hierarchy_inversion_and_mirage_2601_08031": mirage_audit,
        "desi_dr2_bao_fit": desi_dr2,
        "desi_dr1_bao_fit": desi_dr1,
        "desi_dr2_table4_rounded_crosscheck": desi_dr2_rounded,
        "g2_axiverse_category_a_benchmark": cat_a,
        "verdict": verdict,
    }


if __name__ == "__main__":
    import json
    res = run()
    print(json.dumps({"meta": res["meta"], "verdict": res["verdict"]}, indent=2))
