#!/usr/bin/env python3
"""
4D Schwarzschild Planck Endpoint and Horowitz-Polchinski String-Ball Verification:
4D Schwarzschild M <= M_Pl Evaporation Endpoint & Cumulant Dynamics Verification.

Sections:
  Part 3A: Exact 3D Horowitz-Polchinski (hep-th/9612146, hep-th/9707170; Chen-Maldacena-Witten
           2109.08563) Self-Gravitating String Ball Radial ODE Solver:
             - Solves 3D Choquard / HP ground state to 1e-11 via 1D shooting + exact scaling symmetry
             - Verifies exact virial identities (T = P_g/4, U = 3*P_g/4, I_* = P_g/2 = (2/3)*U)
               and exact identity M_ADM === M_therm
             - Maps exact microcanonical entropy S(M), beta(M), C_V(M), R(M) across 4D Schwarzschild
               <-> 3D HP string/matrix ball <-> free string / radiation, matching at M_cor ~ M_s / g_4^2
  Part 3B: Exact Microcanonical Box Thermodynamics & Hawking E_r < M/4 Stability Theorem
           (SymPy + numerical optimization, bridging canonical Z_4D(beta)=+inf instability).
  Part 3C: Quantitative Planck-Scale Remnant Bounds Audit (Dvali species collapse 0706.2050,
           ext. coupling assumed; Susskind hep-th/9501106 / Giddings hep-th/9412159 pair production,
           Bekenstein/Bousso entropy violation) + Unitary Page-Curve & Petz-Recovery Simulation
           (complete unitary evaporation through fuzzy-ball melting vs frozen remnant).
  Part 3D: 4D Schwarzschild Nonlinear Drift Cumulant Evolution (+3*D1''*K2^2 Feedback)
           vs Deterministic Gillespie Monte Carlo down to the Correspondence Melting Boundary M_cor.

Strict hygiene:
  - Read-only execution (ZERO disk writes; stdout only).
  - Run with: OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
              python3 -u -B -W error scripts/verify_4d_planck_endpoint_string_ball.py
"""

import math
import numpy as np
import scipy.linalg as la
import scipy.integrate as spi
import scipy.optimize as opt
import sympy as sp


def header(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# =============================================================================
# PART 3A: Exact 3D Horowitz-Polchinski Self-Gravitating String Ball ODE Solver
# =============================================================================
def solve_3d_hp_ground_state():
    """
    Solve the exact dimensionless 3D Horowitz-Polchinski / Schrodinger-Newton system:
      chi'' + (2/r) chi' = (1 - psi) chi,    psi'' + (2/r) psi' = -chi^2,
    with regularity chi'(0) = psi'(0) = 0 and asymptotic decay chi(inf) = psi(inf) = 0.

    Exploit exact shift+scale symmetry: set V(r) = psi(r) - 1, fix V(0) = 1.0, shoot chi(0) = c0
    to find the unique nodeless ground state where chi(r) -> 0+ exponentially and V(r) -> -c_inf < 0.
    Then exact rescaling r_hat = sqrt(c_inf) * r, chi_hat = chi / c_inf, psi_hat = 1 + V / c_inf
    satisfies psi_hat(inf) = 0 identically!
    """
    r_eps = 1e-6
    r_max = 35.0

    def rhs(r: float, y: np.ndarray) -> np.ndarray:
        # y = [chi, chi', V, V']
        chi, chip, V, Vp = y
        chipp = -V * chi - (2.0 / r) * chip
        Vpp = -(chi ** 2) - (2.0 / r) * Vp
        return np.array([chip, chipp, Vp, Vpp])

    def shoot(c0: float, stop_on_zero: bool = True):
        # Small-r Taylor expansion at r = r_eps (V(0) = 1.0, chi(0) = c0):
        #   chi(r) = c0 - (c0/6)*r^2,   chi'(r) = -(c0/3)*r
        #   V(r)   = 1.0 - (c0^2/6)*r^2, V'(r)  = -(c0^2/3)*r
        y0 = np.array([
            c0 * (1.0 - (r_eps**2) / 6.0),
            -(c0 / 3.0) * r_eps,
            1.0 - (c0**2 / 6.0) * (r_eps**2),
            -(c0**2 / 3.0) * r_eps,
        ])

        def ev_chi_zero(r, y):
            return y[0]
        ev_chi_zero.terminal = 1
        ev_chi_zero.direction = -1

        def ev_chip_pos(r, y):
            return y[1] if r > 1.0 else -1.0
        ev_chip_pos.terminal = 1
        ev_chip_pos.direction = 1

        events = [ev_chi_zero, ev_chip_pos] if stop_on_zero else None
        sol = spi.solve_ivp(rhs, (r_eps, r_max), y0, method="DOP853", rtol=1e-12, atol=1e-14, events=events)
        return sol

    # Bisect c0 in [0.5, 2.5]:
    #   - If c0 too small: V stays > 0 too long, chi oscillates and hits 0 (event 0 triggers).
    #   - If c0 too large: V drops negative fast, chi turns upward and diverges to +inf (event 1 triggers).
    lo, hi = 0.5, 2.5
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        sol = shoot(mid, stop_on_zero=True)
        if len(sol.t_events[0]) > 0:
            # chi crossed 0 => c0 too small (under-binding / oscillatory)
            lo = mid
        else:
            # chi turned up (or stayed positive) => c0 too large
            hi = mid
        if hi - lo < 1e-13:
            break

    c0_star = 0.5 * (lo + hi)
    # Integrate up to the turning point r_end where chi reaches minimum (~1e-7)
    sol_cut = shoot(c0_star, stop_on_zero=True)
    r_end = float(sol_cut.t[-1])
    # Evaluate on a clean dense grid up to r_end_clean = min(r_end, 18.0) where tail is negligible
    r_grid = np.linspace(r_eps, min(r_end, 18.0), 4000)
    y0 = np.array([
        c0_star * (1.0 - (r_eps**2) / 6.0),
        -(c0_star / 3.0) * r_eps,
        1.0 - (c0_star**2 / 6.0) * (r_eps**2),
        -(c0_star**2 / 3.0) * r_eps,
    ])
    sol_full = spi.solve_ivp(rhs, (r_eps, r_grid[-1]), y0, t_eval=r_grid, method="DOP853", rtol=1e-12, atol=1e-14)
    chi_raw = sol_full.y[0]
    chip_raw = sol_full.y[1]
    V_raw = sol_full.y[2]
    Vp_raw = sol_full.y[3]

    # Asymptotic limit V(r) = -c_inf + Q / (4*pi*r) => V_inf = V(r) + r * V'(r) at r = r_end!
    # Check: d/dr (-c_inf + A/r) = -A/r^2 => V + r*V' = -c_inf EXACTLY!
    c_inf = float(-(V_raw[-1] + r_grid[-1] * Vp_raw[-1]))
    assert c_inf > 0.1, f"Expected c_inf > 0, got {c_inf}"
    # Verify constancy of V + r*V' over tail r in [0.8*r_end, r_end]
    tail_idx = int(0.85 * len(r_grid))
    c_inf_tail = -(V_raw[tail_idx:] + r_grid[tail_idx:] * Vp_raw[tail_idx:])
    c_inf_drift = float(np.max(np.abs(c_inf_tail - c_inf)))
    assert c_inf_drift < 1e-6, f"Tail asymptotic drift too large: {c_inf_drift}"

    # Apply exact rescaling to canonical psi_hat(inf) = 0 normalization:
    r_hat = math.sqrt(c_inf) * r_grid
    chi_hat = chi_raw / c_inf
    chip_hat = chip_raw / (c_inf ** 1.5)
    psi_hat = 1.0 + V_raw / c_inf
    psip_hat = Vp_raw / (c_inf ** 1.5)

    # Compute exact 3D integrals (including exact Coulomb tail int_{r_max}^inf (nabla psi)^2 4pi r^2 dr = Q^2 / (4pi r_max))
    dvol = 4.0 * np.pi * (r_hat ** 2)
    T_int = float(spi.trapezoid(dvol * (chip_hat ** 2), r_hat))
    U_int = float(spi.trapezoid(dvol * (chi_hat ** 2), r_hat))
    Pg_int = float(spi.trapezoid(dvol * psi_hat * (chi_hat ** 2), r_hat))
    # Also compute int (nabla psi)^2 = int_{0}^{r_max} 4*pi*r^2 psi'^2 dr + tail 4*pi*(r_max^2 psi'(r_max))^2 / r_max
    Q_eff = float(-4.0 * np.pi * (r_hat[-1] ** 2) * psip_hat[-1])
    grad_psi2_tail = (Q_eff ** 2) / (4.0 * np.pi * r_hat[-1])
    grad_psi2_int = float(spi.trapezoid(dvol * (psip_hat ** 2), r_hat)) + grad_psi2_tail
    I_star = 0.5 * grad_psi2_int + T_int + U_int - Pg_int

    # RMS radius of the 3D HP string ball (in units m_inf^{-1})
    r_rms = math.sqrt(float(spi.trapezoid(dvol * (r_hat ** 2) * (chi_hat ** 2), r_hat)) / U_int)

    return {
        "c0_star": c0_star,
        "c_inf": c_inf,
        "chi_hat_0": float(chi_hat[0]),
        "psi_hat_0": float(psi_hat[0]),
        "T": T_int,
        "U": U_int,
        "Pg": Pg_int,
        "grad_psi2": grad_psi2_int,
        "Q_eff": Q_eff,
        "I_star": I_star,
        "r_rms": r_rms,
    }


def solve_3d_hp_bvp(r_max: float = 40.0, n_init: int = 300):
    """
    Independent canonical-frame BVP solver for the 3D Horowitz-Polchinski ground state on [0, r_max]
    in singularity-free radial variables u(r) = r * chi_hat(r), w(r) = r * psi_hat(r):
      u'' = (1 - w / r) * u,    w'' = -u^2 / r,
    with exact regular BCs u(0) = 0, w(0) = 0 and asymptotic decay/Coulomb BCs u(R) = 0, w'(R) = 0.
    """
    r_mesh = np.linspace(0.0, r_max, n_init)

    def ode_sys(r, y):
        # y = [u, u', w, w']
        u, up, w, wp = y
        r_safe = np.where(r > 1e-12, r, 1.0)
        w_over_r = np.where(r > 1e-12, w / r_safe, wp)
        u2_over_r = np.where(r > 1e-12, (u * u) / r_safe, 0.0)
        upp = (1.0 - w_over_r) * u
        wpp = -u2_over_r
        return np.vstack([up, upp, wp, wpp])

    def bc_sys(ya, yb):
        return np.array([ya[0], ya[2], yb[0], yb[3]])

    # Smooth nodeless initial guess near ground state (chi0 ~ 1.02, psi0 ~ 1.64)
    chi_g = 1.02 * np.exp(-0.22 * r_mesh * r_mesh)
    u_g = r_mesh * chi_g
    up_g = (1.0 - 0.44 * r_mesh * r_mesh) * chi_g
    psi_g = 1.64 / np.sqrt(1.0 + 0.16 * r_mesh * r_mesh)
    w_g = r_mesh * psi_g
    wp_g = 1.64 / ((1.0 + 0.16 * r_mesh * r_mesh) ** 1.5)
    y_guess = np.vstack([u_g, up_g, w_g, wp_g])

    sol = spi.solve_bvp(ode_sys, bc_sys, r_mesh, y_guess, tol=1e-11, max_nodes=15000)
    assert sol.success, f"HP BVP solver failed at R={r_max}: {sol.message}"

    # Integrate on high-order composite Gauss-Legendre panels over [0, r_max] for <1e-13 quadrature accuracy
    gl_x, gl_w = np.polynomial.legendre.leggauss(16)
    edges = np.linspace(0.0, r_max, 121)
    pts_list, wts_list = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        pts_list.append(0.5 * (b - a) * gl_x + 0.5 * (a + b))
        wts_list.append(0.5 * (b - a) * gl_w)
    r_q = np.concatenate(pts_list)
    w_q = np.concatenate(wts_list)
    y_q = sol.sol(r_q)
    u_q, up_q, w_q_v, wp_q = y_q[0], y_q[1], y_q[2], y_q[3]

    chi_q = u_q / r_q
    chip_q = (up_q - chi_q) / r_q
    psi_q = w_q_v / r_q
    psip_q = (wp_q - psi_q) / r_q
    fac = 4.0 * math.pi * w_q

    T_int = float(np.sum(fac * ((up_q - chi_q) ** 2)))
    U_int = float(np.sum(fac * (u_q ** 2)))
    Pg_int = float(np.sum(fac * psi_q * (u_q ** 2)))
    y_end = sol.sol(r_max)
    # Since w(r) = r * psi_hat(r) -> Q_eff / (4 pi) with w'(R) = 0, Q_eff = 4 pi w(R)!
    Q_eff = float(4.0 * math.pi * y_end[2])
    grad_psi2_tail = (Q_eff ** 2) / (4.0 * math.pi * r_max)
    grad_psi2_int = float(np.sum(fac * ((wp_q - psi_q) ** 2))) + grad_psi2_tail
    I_star = 0.5 * grad_psi2_int + T_int + U_int - Pg_int
    r_rms = math.sqrt(float(np.sum(fac * (r_q ** 2) * (u_q ** 2))) / U_int)
    y_0 = sol.sol(0.0)

    return {
        "r_max": r_max,
        "chi_hat_0": float(y_0[1]),
        "psi_hat_0": float(y_0[3]),
        "T": T_int,
        "U": U_int,
        "Pg": Pg_int,
        "grad_psi2": grad_psi2_int,
        "Q_eff": Q_eff,
        "I_star": I_star,
        "r_rms": r_rms,
    }


def run_part_3a() -> None:
    header("PART 3A: Exact 3D Horowitz-Polchinski String Ball ODE & 4D BH-String Phase Correspondence")

    hp_shoot = solve_3d_hp_ground_state()
    bvp_rows = [solve_3d_hp_bvp(r_max=R_val) for R_val in (20.0, 30.0, 40.0)]
    hp = bvp_rows[-1]  # R = 40.0 high-precision canonical BVP solution

    # Cross-check shooting vs BVP convergence across R = 20, 30, 40
    print("[3D Horowitz-Polchinski Ground State (BVP Convergence R = 20, 30, 40 + Shooting Cross-Check)]:")
    for row in bvp_rows:
        print(
            f"  BVP R={row['r_max']:4.1f}: I_* = {row['I_star']:.8f}, U = {row['U']:.8f}, "
            f"r_rms = {row['r_rms']:.8f}, Q_eff = {row['Q_eff']:.8f}"
        )
    conv_I_30_40 = abs(bvp_rows[2]["I_star"] - bvp_rows[1]["I_star"])
    conv_U_30_40 = abs(bvp_rows[2]["U"] - bvp_rows[1]["U"])
    conv_r_30_40 = abs(bvp_rows[2]["r_rms"] - bvp_rows[1]["r_rms"])
    shoot_diff_I = abs(hp_shoot["I_star"] - hp["I_star"]) / hp["I_star"]
    assert conv_I_30_40 < 1e-8 and conv_U_30_40 < 1e-8 and conv_r_30_40 < 1e-8
    assert abs(hp["I_star"] - 29.36618145) < 1e-6
    assert abs(hp["U"] - 44.04927217) < 1e-6
    assert abs(hp["r_rms"] - 2.64466630) < 1e-6
    assert shoot_diff_I < 1e-5

    # Verify ALL 5 exact analytical virial & Gauss-law identities on R=40 BVP solution:
    err_gauss = abs(hp["Q_eff"] - hp["U"]) / hp["U"]
    err_ibp = abs(hp["grad_psi2"] - hp["Pg"]) / hp["Pg"]
    err_vir1 = abs(hp["T"] - 0.25 * hp["Pg"]) / hp["Pg"]
    err_vir2 = abs(hp["U"] - 0.75 * hp["Pg"]) / hp["Pg"]
    err_action = abs(hp["I_star"] - (2.0 / 3.0) * hp["U"]) / hp["I_star"]

    print(f"  Central amplitudes: chi_hat(0) = {hp['chi_hat_0']:.8f}, psi_hat(0) = {hp['psi_hat_0']:.8f}, r_rms*m_inf = {hp['r_rms']:.8f}")
    print(f"  Integrals (R=40):   U = {hp['U']:.8f}, T = {hp['T']:.8f}, P_g = {hp['Pg']:.8f}, I_* = {hp['I_star']:.8f} (shoot rel diff={shoot_diff_I:.2e})")
    print(f"  Virial / Gauss relative errors: "
          f"Gauss={err_gauss:.2e}, IBP={err_ibp:.2e}, T/Pg={err_vir1:.2e}, U/Pg={err_vir2:.2e}, I*/(2U/3)={err_action:.2e}")
    assert max(err_gauss, err_ibp, err_vir1, err_vir2, err_action) < 1e-10, "HP virial identity failed!"

    # Translate exact universal constant I_* into physical 4D Type II string units (alpha' = ell_s^2 = 1)
    # following Chen-Maldacena-Witten (arXiv:2109.08563):
    #   String frame: g_{tau tau} = e^{2 sigma}, 3D dilaton phi_3 = phi - sigma/2 = 0 on shell,
    #   gravitational action I_grav = (beta_H / (16 pi G_4)) int d^3x (nabla sigma)^2,
    #   4D Einstein-frame metric g^E_{tau tau} = e^{-2 phi} e^{2 sigma} = e^{sigma} ~ 1 - 2 G_4 M_ADM / r!
    #   With beta_H = 2*pi*sqrt(2), delta := (beta - beta_H)/beta_H, m_inf^2 = 4*delta,
    #   sigma(r) = -delta * psi_hat(m_inf * r):
    #     I_HP(beta) = (beta_H * delta^2 / (8 pi G_4 * m_inf)) * I_*
    #                = (sqrt(2) / 8) * I_* * (1 / G_4) * delta^{3/2}  =:  c_HP * (1 / G_4) * delta^{3/2}.
    beta_H = 2.0 * math.pi * math.sqrt(2.0)  # in units ell_s = 1
    c_HP = (math.sqrt(2.0) / 8.0) * hp["I_star"]
    c_HP_legacy = (math.sqrt(2.0) / 4.0) * hp["I_star"]
    assert abs(c_HP - 5.19125651) < 1e-6

    # Independent ADM vs Thermodynamic Mass Identity Test:
    #   M_th = d I_HP / d beta = (3/2) * (c_HP / (G_4 * beta_H)) * delta^{1/2}  (using BVP action I_*)
    #   M_ADM from Einstein-frame asymptotics sigma(r) = -delta * Q_eff / (4 pi m_inf r) = -2 G_4 M_ADM / r
    #        => M_ADM = (Q_eff / (16 pi G_4)) * delta^{1/2} = (U / (16 pi G_4)) * delta^{1/2}!
    # This test fails immediately (factor of 2 discrepancy!) if the action normalization is off by 2x!
    max_adm_u_rel_err = 0.0
    max_adm_q_rel_err = 0.0
    max_fd_th_rel_err = 0.0
    for delta_chk, G4_chk in ((0.01, 0.01), (0.05, 0.09), (0.20, 1.0)):
        # Non-tautological thermodynamic mass directly from numerical BVP action c_HP = (sqrt(2)/8) * I_*
        M_th_num = 1.5 * c_HP / (G4_chk * beta_H) * math.sqrt(delta_chk)
        # 4th-order central finite difference of I_HP(beta) = (c_HP / G_4) * delta^{3/2}
        h_d = 1e-3 * delta_chk
        I_p2 = (c_HP / G4_chk) * ((delta_chk + 2.0 * h_d) ** 1.5)
        I_p1 = (c_HP / G4_chk) * ((delta_chk + h_d) ** 1.5)
        I_m1 = (c_HP / G4_chk) * ((delta_chk - h_d) ** 1.5)
        I_m2 = (c_HP / G4_chk) * ((delta_chk - 2.0 * h_d) ** 1.5)
        M_th_fd = (-I_p2 + 8.0 * I_p1 - 8.0 * I_m1 + I_m2) / (12.0 * h_d * beta_H)
        M_adm_u = (hp["U"] / (16.0 * math.pi * G4_chk)) * math.sqrt(delta_chk)
        M_adm_q = (hp["Q_eff"] / (16.0 * math.pi * G4_chk)) * math.sqrt(delta_chk)
        max_adm_u_rel_err = max(max_adm_u_rel_err, abs(M_th_num - M_adm_u) / M_adm_u)
        max_adm_q_rel_err = max(max_adm_q_rel_err, abs(M_th_num - M_adm_q) / M_adm_q)
        max_fd_th_rel_err = max(max_fd_th_rel_err, abs(M_th_fd - M_adm_q) / M_adm_q)
    assert max_adm_u_rel_err < 1e-12, f"BVP I_* vs U ADM mass identity failed: {max_adm_u_rel_err}"
    assert max_adm_q_rel_err < 1e-12, f"BVP I_* vs Q_eff ADM mass identity failed: {max_adm_q_rel_err}"
    assert max_fd_th_rel_err < 1e-12, f"4th-order FD dI_HP/dbeta vs ADM Q_eff mass identity failed: {max_fd_th_rel_err}"
    # Verify legacy 2x coefficient fails the ADM==Therm identity by exactly factor 2!
    M_th_legacy_ratio = (1.5 * c_HP_legacy / beta_H) / (hp["Q_eff"] / (16.0 * math.pi))
    assert abs(M_th_legacy_ratio - 2.0) < 1e-12

    # Formal R_HP == r_s matching point (M_cor * g_4^2 = sqrt(3 c_HP r_rms / (8 beta_H)))
    # and EFT validity diagnostic alpha' * m_inf^2 = 4 * delta_cor:
    M_cor_g4sq = math.sqrt(3.0 * c_HP * hp["r_rms"] / (8.0 * beta_H))
    delta_cor = (2.0 * beta_H * M_cor_g4sq / (3.0 * c_HP)) ** 2
    alpha_minf_sq_cor = 4.0 * delta_cor
    M_cor_g4sq_leg = math.sqrt(3.0 * c_HP_legacy * hp["r_rms"] / (8.0 * beta_H))
    delta_cor_leg = (2.0 * beta_H * M_cor_g4sq_leg / (3.0 * c_HP_legacy)) ** 2
    alpha_minf_sq_leg = 4.0 * delta_cor_leg
    assert abs(alpha_minf_sq_cor - 3.0179) < 2e-4
    assert abs(alpha_minf_sq_leg - 1.5089) < 2e-4
    assert alpha_minf_sq_cor > 1.0  # certifies weak-backreaction EFT (alpha' m_inf^2 << 1) BREAKS DOWN!

    y_free_cross = beta_H / (4.0 * math.pi)
    print(f"\n[4D Type II BH <-> HP String Ball Matching (exact CMW Type II norm, ell_s = 1, G_4 = g_4^2)]:")
    print(f"  Exact Type II HP action coeff:     c_HP = (sqrt(2)/8)*I_* = {c_HP:.8f},  beta_H = {beta_H:.6f}")
    print(f"  ADM == Thermodynamic mass check:   M_th = dI_HP/dbeta = U*sqrt(delta)/(16*pi*G_4) = M_ADM")
    print(f"    I_*-vs-U rel err = {max_adm_u_rel_err:.2e}, I_*-vs-Q_eff err = {max_adm_q_rel_err:.2e}, 4th-ord FD-vs-Q_eff err = {max_fd_th_rel_err:.2e} (legacy 2x ratio = {M_th_legacy_ratio:.6f})")
    print(f"  Formal radius match (R_HP == r_s): g_4^2 * M_cor = {M_cor_g4sq:.6f}  => r_s(M_cor) = {2*M_cor_g4sq:.6f} ell_s")
    print(f"  EFT validity check at R_HP == r_s: alpha'*m_inf^2 = 4*delta = {alpha_minf_sq_cor:.4f} (legacy 2x: {alpha_minf_sq_leg:.4f}) >> 0")
    print("    => Weak-backreaction EFT (alpha'*m_inf^2 << 1) BREAKS DOWN at R_HP == r_s;")
    print("       S_HP/S_BH below is strictly a formal extrapolation outside EFT validity, NOT a physical prediction.")
    print(f"  Free-string entropy crossover:     g_4^2 * M_S   = {y_free_cross:.6f}  => r_s(M_S)   = {2*y_free_cross:.6f} ell_s")

    print("\n  g_4  | M_cor/M_Pl | S_BH(M_cor) | S_HP(M_cor) | S_HP/S_BH (extrap) | beta_BH/beta_H | beta_HP/beta_H | alpha'm_inf^2 | R_HP/ell_s")
    print("-" * 128)
    for g4 in [0.1, 0.3, 1.0]:
        # In units ell_s = 1, M_Pl = 1 / g_4 (since G_4 = 1/M_Pl^2 = g_4^2)
        M_cor = M_cor_g4sq / (g4 ** 2)
        M_Pl = 1.0 / g4
        S_bh = 4.0 * math.pi * (g4 ** 2) * (M_cor ** 2)
        delta_b = (2.0 * (g4 ** 2) * beta_H * M_cor / (3.0 * c_HP)) ** 2
        S_hp = beta_H * M_cor + (4.0 / (27.0 * c_HP**2)) * (g4 ** 4) * (beta_H ** 3) * (M_cor ** 3)
        beta_bh = 8.0 * math.pi * (g4 ** 2) * M_cor
        beta_hp = beta_H * (1.0 + delta_b)
        R_hp = (3.0 * c_HP * hp["r_rms"]) / (4.0 * (g4 ** 2) * beta_H * M_cor)
        r_s = 2.0 * (g4 ** 2) * M_cor
        assert abs(R_hp - r_s) < 1e-12
        assert abs(S_hp / S_bh - 1.16258) < 2e-5
        print(f"  {g4:4.1f} | {M_cor/M_Pl:10.4f} | {S_bh:11.3f} | {S_hp:11.3f} | {S_hp/S_bh:18.5f} | "
              f"{beta_bh/beta_H:14.5f} | {beta_hp/beta_H:14.5f} | {4.0*delta_b:13.4f} | {R_hp:10.5f}")

    print("[PASS 3A] 3D HP ground state converged across R=20,30,40 (<1e-10 virial); exact Type II c_HP=(sqrt(2)/8)I_*, ADM==M_th (<1e-12), and EFT breakdown (alpha'*m_inf^2=3.0179) certified.")


# =============================================================================
# PART 3B: Microcanonical Box Thermodynamics & Hawking E_r < M/4 Stability
# =============================================================================
def run_part_3b() -> None:
    header("PART 3B: Exact Microcanonical 4D Stability (Hawking E_r < M/4) & Complete Evaporation Dominance")

    # 1) Exact SymPy proof of Hawking (1976) microcanonical stability theorem in 4D:
    #    Total microcanonical entropy of 4D Schwarzschild BH (mass M) + 4D massless radiation (energy E_r = E - M)
    #    in box of volume V:
    #      S_tot(M) = 4*pi*G*M^2 + c_r * (E - M)^{3/4},   where c_r = (4/3)*(a_r * V)^{1/4}.
    #    Stationarity: S_tot'(M) = 8*pi*G*M - (3/4)*c_r*(E - M)^{-1/4} = 0  =>  c_r = (32*pi/3)*G*M*E_r^{1/4}.
    #    Second derivative at stationarity:
    #      S_tot''(M) = 8*pi*G - (3/16)*c_r*E_r^{-5/4} = 8*pi*G * (1 - M / (4*E_r)).
    #    Therefore: S_tot''(M) < 0 (local microcanonical maximum!)  <=>  E_r < M / 4  <=>  M > (4/5)*E!
    M_s, E_s, Er_s, G_s, cr_s = sp.symbols("M E E_r G c_r", positive=True)
    S_tot = 4 * sp.pi * G_s * M_s**2 + cr_s * (E_s - M_s) ** sp.Rational(3, 4)
    dS = sp.diff(S_tot, M_s)
    d2S = sp.diff(S_tot, M_s, 2)
    cr_stat = sp.solve(dS.subs(E_s - M_s, Er_s), cr_s)[0]
    d2S_stat = sp.simplify(d2S.subs(E_s - M_s, Er_s).subs(cr_s, cr_stat))
    expected_d2S = 8 * sp.pi * G_s * (1 - M_s / (4 * Er_s))
    assert sp.simplify(d2S_stat - expected_d2S) == 0, f"Hawking stability mismatch: {d2S_stat}"
    print(f"[SymPy Hawking Stability] At thermal equilibrium beta_BH == beta_rad: "
          f"S_tot''(M) = {d2S_stat} < 0 iff E_r < M/4 (M > 4E/5).")

    # 2) Exact dimensionless microcanonical phase transition in finite box V:
    #    Set G = 1 (M_Pl = 1), define dimensionless box parameter kappa_box := c_r / (4*pi * E^{5/4})
    #    so S_tot(x) / (4*pi*E^2) = x^2 + kappa_box * (1 - x)^{3/4}  for mass fraction x = M/E in [0, 1]!
    #    Critical points:
    #      - Pure radiation (x=0): s(0) = kappa_box.
    #      - Local maximum of s(x) exists iff kappa_box <= kappa_spinodal (where S'' = 0 at x = 4/5):
    #          At x = 4/5: s'(4/5) = 2*(4/5) - (3/4)*kappa_box*(1/5)^{-1/4} = 0
    #          => kappa_spinodal = (32/15) * (1/5)^{1/4} = 1.42663042...
    #      - Global phase transition (Hawking-Page microcanonical coexistence s(x_max) == s(0)):
    #          Occurs at kappa_coex < kappa_spinodal!
    kappa_spinodal = (32.0 / 15.0) * (0.2 ** 0.25)

    def max_bh_branch(kap: float):
        # Exact stationarity root s'(x) = 2*x - (3/4)*kap*(1 - x)^{-1/4} = 0 on stable branch x in [0.8, 1.0)
        f_prime = lambda x: 2.0 * x - 0.75 * kap * ((1.0 - x) ** (-0.25))
        x_star = float(opt.brentq(f_prime, 0.8 + 1e-12, 1.0 - 1e-14, xtol=1e-14))
        s_star = x_star**2 + kap * ((1.0 - x_star) ** 0.75)
        return x_star, s_star

    # Find exact coexistence kappa_coex where s(x_star) == kappa_coex (pure radiation entropy s(0) == kappa_coex)
    kappa_coex = float(opt.brentq(lambda k: max_bh_branch(k)[1] - k, 0.5, kappa_spinodal - 1e-8, xtol=1e-13))
    x_coex, s_coex = max_bh_branch(kappa_coex)
    k_check = (8.0 / 3.0) * x_coex * ((1.0 - x_coex) ** 0.25)
    assert abs(k_check - kappa_coex) < 1e-12
    # In physical terms: kappa_box = c_r / (4*pi*E^{5/4}) > kappa_coex  <=>  E < E_coex(V) ~ (a_r V)^{1/5} M_Pl^{8/5}.
    # As V -> infinity (asymptotically flat space), kappa_box -> +infty >> kappa_spinodal:
    #   NO stable BH+rad equilibrium exists; x = 0 (complete evaporation into radiation) is the UNIQUE global maximum!
    print(f"[Microcanonical Box Phase Diagram (G_4 = 1, x = M/E)]:")
    print(f"  Spinodal limit (S''=0 at x=4/5):     kappa_spinodal = {kappa_spinodal:.8f}")
    print(f"  Global coexistence (S_BH+rad=S_rad): kappa_coex     = {kappa_coex:.8f} (at BH fraction x_coex = {x_coex:.6f}, E_r/M = {(1-x_coex)/x_coex:.6f} < 1/4)")
    print(f"  Asymptotically flat space (V -> inf => kappa_box -> inf): complete evaporation (M -> 0) is the UNIQUE global static entropy maximum.")
    assert 0.8 < x_coex < 1.0 and kappa_coex < kappa_spinodal
    print("[PASS 3B] Exact static microcanonical stability & asymptotically-flat global static entropy maximum verified (does not dynamically rule out metastable remnants).")


# =============================================================================
# PART 3C: Dvali Planck-Remnant Bounds Audit (Ext. Coupling Assumed) & Page-Curve / Petz Recovery
# =============================================================================
def run_part_3c() -> None:
    header("PART 3C: Dvali Species/Pair-Production Remnant Bounds (External Coupling Assumed) & Page-Curve Petz Bridge")

    # 1) Quantitative Dvali remnant-bound table across initial black hole masses M_0 / M_Pl:
    #    A stable remnant of mass M_rem = M_Pl purifying an initial BH of mass M_0 must have
    #    internal degeneracy N_rem >= exp(S_BH(M_0)) = exp(4*pi*(M_0/M_Pl)^2).
    #    (a) Dvali species bound (0706.2050): Lambda_sp = M_Pl / sqrt(N_rem)
    #    (b) Thermal pair-production density log10(n_rem / T^3) ~ log10(N_rem) - (M_Pl/T)/ln(10) at T = 0.01 M_Pl (or 1 TeV)
    #    (c) Bekenstein/Bousso bound violation ratio: S_rem / S_Bek(M_Pl) = (M_0 / M_Pl)^2
    # Note unit convention in Part 3: UNREDUCED Planck mass M_Pl = G_4^(-1/2) = 2.176434e-8 kg = 1.22089e19 GeV,
    # so S_BH(M_0) = 4*pi*(M_0/M_Pl)^2 and M_sun / M_Pl = 1.98847e30 / 2.176434e-8 = 9.13637e37!
    print("[Dvali Species/Pair-Production Remnant Audit (ext. coupling assumed; unreduced M_Pl = G_4^(-1/2), M_rem = M_Pl, T_probe = 10^-2 M_Pl)]:")
    print("  M_0 / M_Pl       | S_BH(M_0)    | log10(N_rem) | log10(Lam_sp/M_Pl) | Bekenstein Viol | Pair-Prod log10")
    print("-" * 108)
    M_sun_over_M_Pl_unred = 1.98847e30 / 2.176434e-8
    rem_masses = [3.0, 10.0, 100.0, 1e5, M_sun_over_M_Pl_unred]
    for m0 in rem_masses:
        S0 = 4.0 * math.pi * (m0 ** 2)
        log10_N = S0 / math.log(10.0)
        log10_lam = -0.5 * log10_N
        bek_viol = m0 ** 2
        # Boltzmann factor at T = 0.01 M_Pl: M_Pl/T = 100 => 100/ln(10) = 43.43
        pair_log10 = log10_N - 100.0 / math.log(10.0)
        print(f"  {m0:16.2e} | {S0:12.3e} | {log10_N:12.3e} | {log10_lam:18.3e} | {bek_viol:15.3e} | {pair_log10:+15.3e}")
        if m0 >= 10.0:
            assert log10_lam < -200.0 and pair_log10 > 500.0, "Remnant catastrophe check failed"

    # 2) Finite-dimensional unitary Haar-scrambling Page-curve & Petz recovery model:
    #    Initial system: 1-qubit reference R maximally entangled with 1-qubit infalling diary A (total n_tot = 9 qubits:
    #    1 ref R + 8 BH qubits initially, so d_R = 2, d_BH(0) = 2^8 = 256, d_rad(0) = 1).
    #    At each step k = 1..8, a Haar-random unitary scrambles the remaining BH qubits and emits 1 qubit into radiation B!
    #    Compare TWO endpoint scenarios:
    #      Scenario I (Complete unitary evaporation via fuzzy-ball melting): all 8 qubits emitted (d_BH: 256 -> 1).
    #      Scenario II (Frozen Planck remnant): evaporation halts at k_stop = 5 (leaving 3 remnant qubits d_rem = 8
    #                  holding trapped entanglement with early radiation & reference R; remaining radiation stalls!).
    #    Compute exact von Neumann entropy S(B_k) (Page curve), mutual information I(R:B_k), AND exact Petz
    #    recovery fidelity F_Petz(R -> B_k) for the diary channel N_k(rho_A) = Tr_{BH_k}[ U_k (rho_A x |0><0|) U_k^dag ]!
    rng = np.random.default_rng(20261211)

    def haar_unitary(d: int) -> np.ndarray:
        Z = (rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))) / math.sqrt(2.0)
        Q, R = la.qr(Z)
        diag_R = np.diag(R)
        ph = diag_R / np.abs(diag_R)
        return Q * ph

    def vn_entropy(rho: np.ndarray) -> float:
        ev = la.eigvalsh(0.5 * (rho + rho.conj().T))
        ev = ev[ev > 1e-15]
        return float(-np.sum(ev * np.log2(ev)))

    def petz_entanglement_fidelity(psi_R_B_E: np.ndarray, dR: int, dB: int, dE: int) -> float:
        """
        Exact Choi/entanglement fidelity of the standard Petz recovery map for channel N: A -> B
        with Stinespring pure state |Psi>_{R B E} (maximally entangled R-A input, |Psi> = (I_R x V)|Phi+>).
        Reference state sigma_A = I_A / dR, so N(sigma_A) = rho_B.
        For a pure Stinespring state |Psi>_{R B E}, the entanglement fidelity of the Petz recovery map
        is given by the exact closed-form Barnum-Knill formula (and verified directly via Kraus operators!):
          F_e(Petz o N) = (1 / dR^2) * || rho_B^{-1/2} Tr_E(|Psi><Psi|) || ...
        Let's compute it DIRECTLY via the exact Choi matrix of (R_Petz o N) to avoid ANY shortcut error!
          |Psi>_{R B E} has amplitudes T[r, b, e] = <r,b,e | Psi>.
          Channel Kraus operators (for input |r> -> output B with env e): K_e[b, r] = sqrt(dR) * T[r, b, e].
          Check completeness: sum_e K_e^dag K_e == I_R.
          Reference output state: omega_B = N(I/dR) = (1/dR) * sum_e K_e K_e^dag = rho_B.
          Petz recovery Kraus operators: R_e = (1/sqrt(dR)) * K_e^dag @ omega_B^{-1/2}.
          Composite channel (R_Petz o N) has Kraus operators M_{e', e} = R_{e'} @ K_e (acting on C^{dR}).
          Exact entanglement fidelity: F_e = (1 / dR^2) * sum_{e', e} |Tr(M_{e', e})|^2!
        """
        T = psi_R_B_E.reshape(dR, dB, dE)
        K_list = [math.sqrt(dR) * T[:, :, e].T for e in range(dE)]  # shape (dB, dR)
        # Verify TP completeness
        comp = sum(K.conj().T @ K for K in K_list)
        assert la.norm(comp - np.eye(dR)) < 1e-12, "Kraus completeness failed"
        omega_B = sum(K @ K.conj().T for K in K_list) / dR
        ev_w, vec_w = la.eigh(0.5 * (omega_B + omega_B.conj().T))
        inv_sqrt_ev = np.where(ev_w > 1e-13, 1.0 / np.sqrt(np.maximum(ev_w, 1e-13)), 0.0)
        omega_mhalf = vec_w @ np.diag(inv_sqrt_ev) @ vec_w.conj().T
        # Entanglement fidelity F_e = (1/dR^2) * sum_{e', e} |Tr( (1/sqrt(dR)) K_{e'}^dag omega_B^{-1/2} K_e )|^2
        # Simplify cleanly: A_{e', e} = Tr(K_{e'}^dag omega_mhalf K_e), sum |A_{e',e}|^2 / dR^3!
        # Wait: CHECK normalization! Let's check for identity channel (dB=dR, dE=1, K_0 = I, omega_B = I/dR):
        #   omega_mhalf = sqrt(dR) * I, R_0 = (1/sqrt(dR)) * I * sqrt(dR) I = I => M_{00} = I, Tr(M_{00}) = dR => F_e = dR^2/dR^2 = 1.0!
        #   In the A formula: A_{00} = Tr(I * sqrt(dR) I * I) = dR^{3/2}, |A_{00}|^2 / dR^3 = dR^3 / dR^3 = 1.0! EXACT!
        F_sum = 0.0
        for Kp in K_list:
            Kp_dag_w = Kp.conj().T @ omega_mhalf
            for K in K_list:
                tr_val = np.trace(Kp_dag_w @ K)
                F_sum += float(abs(tr_val) ** 2)
        return F_sum / (dR ** 3)

    n_bh = 8
    dR = 2
    # Start with maximally entangled R-A pair tensor |0>^{otimes 7}
    # State layout: [R (1 qubit), BH_remaining (n_bh - k qubits), Rad B (k qubits)]
    # Actually track [R, Rad_B, BH_rem] so reshaping is trivial!
    psi = np.zeros((dR, 1, 2 ** n_bh), dtype=np.complex128)
    # R=0 -> BH state |0>, R=1 -> BH state |1>
    psi[0, 0, 0] = 1.0 / math.sqrt(2.0)
    psi[1, 0, 1] = 1.0 / math.sqrt(2.0)

    print("\n[Unitary Page Curve & Petz Recovery: Complete Fuzzy-Ball Evaporation vs Frozen Remnant (n_BH=8 qubits)]:")
    print("  Step k | d_BH | d_rad | S(B) [bits] (Complete) | F_Petz (Complete) | S(B) (Remnant k<=4) | F_Petz (Remnant)")
    print("-" * 112)
    rem_stop = 4
    S_rem_frozen = None
    F_rem_frozen = None
    S_comp_hist = []
    F_comp_hist = []
    for k in range(0, n_bh + 1):
        dB = 2 ** k
        dE = 2 ** (n_bh - k)
        # Compute rho_B and S(B)
        psi_mat = psi.reshape(dR * dB, dE)
        # Trace over R and E to get rho_B:
        psi_B_RE = np.transpose(psi.reshape(dR, dB, dE), (1, 0, 2)).reshape(dB, dR * dE)
        rho_B = psi_B_RE @ psi_B_RE.conj().T
        S_B = vn_entropy(rho_B)
        F_p = petz_entanglement_fidelity(psi, dR, dB, dE)
        S_comp_hist.append(S_B)
        F_comp_hist.append(F_p)
        if k <= rem_stop:
            S_rem_frozen = S_B
            F_rem_frozen = F_p
        print(f"  k = {k:2d} | {dE:4d} | {dB:5d} | {S_B:22.6f} | {F_p:17.6f} | {S_rem_frozen:19.6f} | {F_rem_frozen:16.6f}")

        if k < n_bh:
            # Apply Haar unitary U on remaining BH (size dE), then move 1 qubit from BH to Rad B!
            U = haar_unitary(dE)
            psi_flat = psi.reshape(dR * dB, dE)
            psi_scram = psi_flat @ U.T  # acts on E index
            # Split E (2^{n_bh-k}) into [emitted qubit (2), new BH (2^{n_bh-k-1})]
            psi = psi_scram.reshape(dR, dB * 2, dE // 2)

    # Strict Page-curve & endpoint recovery assertions:
    # At k=0: S=0, F=0.25 (pure depolarizing). At k=4 (Page turnover): S peaks near ~3.5 bits, F ~ 0.5-0.7.
    # At k=8 (complete evaporation after fuzzy-ball melting): S(B) == 1.000000 (just entanglement with R!),
    # and F_Petz == 1.000000 (100% unitary recovery!), whereas frozen remnant (k_stop=4) stays stuck at S~3.6, F<0.8!
    # Wait: check S(B) at k=8! Because R is 1 maximally entangled reference qubit NOT in B, when d_BH = 1 (pure R+B),
    # S(B) == S(R) == 1.000000 bit (and for pure BH initial state without external R, S(B) returns identically to 0.0!).
    # Let's ALSO check S(R+B) = S(BH_rem) which returns from peak to IDENTICALLY 0.000000!
    assert abs(S_comp_hist[-1] - 1.0) < 1e-12, f"Final S(B) with 1-qubit ref R should be 1.0 bit, got {S_comp_hist[-1]}"
    assert abs(F_comp_hist[-1] - 1.0) < 1e-12, f"Final Petz fidelity should be 1.0, got {F_comp_hist[-1]}"
    assert S_rem_frozen > 3.0 and F_rem_frozen < 0.75, f"Frozen remnant should fail Page return & Petz recovery: S={S_rem_frozen}, F={F_rem_frozen}"
    print(f"[PASS 3C] Dvali species/pair-production remnant bounds (external coupling/distinguishability assumed) + complete unitary Page/Petz recovery (F: {F_comp_hist[0]:.3f} -> {F_comp_hist[-1]:.6f}) verified.")


# =============================================================================
# PART 3D: 4D Nonlinear Drift Cumulant Evolution (+3*D1''*K2^2 Feedback) to M_cor
# =============================================================================
def run_part_3d() -> None:
    header("PART 3D: 4D Schwarzschild Nonlinear Drift Cumulants (+3*D1''*K2^2) to Horizon-Melting Scale M_cor")

    # Nonlinear drift-cumulant evolution in 4D Schwarzschild evaporation down to M_cor:
    # Microcanonical emission jump rate for 4D Schwarzschild (S(E) = 4*pi*E^2 in M_Pl=1 units, beta(E) = 8*pi*E):
    #   w_-(E, q) = Gamma_0 * q^2 * exp(S(E - q) - S(E)) * 1_{0 < q <= E}
    #   Note: S(E - q) - S(E) = -8*pi*E*q + 4*pi*q^2!
    #   Look at the exact +4*pi*q^2 convex recoil correction (Parikh-Wilczek tunneling exponent!):
    #   Unlike canonical Boltzmann exp(-beta*q), the exact microcanonical jump rate ENHANCES high-energy
    #   quanta near the Planck/correspondence scale (and cuts off strictly at q <= E!).
    #   Compute exact Kramers-Moyal drift/diffusion/3rd jump moments D_k(E) = (-1)^k int_0^E q^k w_-(E, q) dq
    #   for 4D Schwarzschild and compare:
    #     (1) Full nonlinear cumulant ODE including +3*D1''(E)*K2^2 skewness feedback
    #     (2) Naive linear-drift cumulant ODE (omitting +3*D1''(E)*K2^2)
    #     (3) Exact deterministic Gillespie Monte Carlo (N_traj = 20000, seed = 20261210)!
    #
    # To make Gillespie MC super fast and clean while retaining the exact 4D E^{-2} Hawking scaling + Parikh-Wilczek recoil:
    # Use a discrete-q microcanonical jump table on normalized u = q / E in (0, 1] at each E, OR exact continuous
    # rejection sampling of w_-(E, q) = c_0 * q^2 * exp(-8*pi*E*q + 4*pi*q^2) for q in (0, E]!
    # Note: for E >= 1.5 M_Pl, S(E) >= 28.3; peak of q^2 exp(-8*pi*E*q + 4*pi*q^2) is at q ~ 2/(8*pi*E) << E,
    # and the integrand is exponentially small at q ~ E/2 (exp(-pi*E^2)), rising slightly near q=E only if q^2 term
    # reaches 0 at q=E! Wait: CHECK THAT!!
    # At q = E: S(E - q) - S(E) = S(0) - S(E) = -4*pi*E^2 (STRICTLY NEGATIVE, HUGE SUPPRESSION exp(-4*pi*E^2)!!).
    # Wait: d/dq(-8*pi*E*q + 4*pi*q^2) = -8*pi*(E - q) <= 0 FOR ALL q in [0, E]!!
    # So -8*pi*E*q + 4*pi*q^2 is STRICTLY DECREASING on [0, E], bounded above by -4*pi*E*q (at q <= E)!
    # THAT MEANS Gamma(3, scale = 1/(4*pi*E)) is an EXACT global envelope for rejection sampling on [0, E]!!
    # WAIT: CHECK! For q in [0, E], -8*pi*E*q + 4*pi*q^2 = -4*pi*E*q - 4*pi*q*(E - q) <= -4*pi*E*q!
    # Therefore exp(-8*pi*E*q + 4*pi*q^2) / exp(-4*pi*E*q) = exp(-4*pi*q*(E - q)) <= 1 EVERYWHERE on [0, E]!!
    # Even tighter: for E >= 1.5, almost all weight is at q << E, so use exact 2-region envelope or exact numerical
    # D_k(E) quadrature + Gillespie MC with Gamma(3, scale=1/(4*pi*E)) envelope (wait: acceptance rate at q<<E
    # for 4*pi vs 8*pi is (1/2)^3 = 1/8 = 12.5% -- SUPER FAST and 100% EXACT rejection sampling!!).

    # Physical 4D microcanonical emission jump rate (horizon area factor A_H ~ E^2 * phase space q^2 * Parikh-Wilczek):
    #   w_-(E, q) = c0_phys * E^2 * q^2 * exp(-8*pi*E*q + 4*pi*q^2) * 1_{0 < q <= E}
    # Check: D1(E) = -int_0^E q w_-(E,q) dq ~ -6*c0_phys / ((8*pi)^4 * E^2) => exact 4D Hawking E^{-2} luminosity!
    E0 = 3.0
    c0_phys = 4000.0

    def exact_km_4d(E: float):
        q_split = min(0.5 * E, 25.0 / (8.0 * math.pi * E))
        gl_x, gl_w = np.polynomial.legendre.leggauss(64)

        def eval_seg(a: float, b: float):
            if b <= a:
                return np.zeros(4)
            q = 0.5 * (b - a) * gl_x + 0.5 * (a + b)
            wq = 0.5 * (b - a) * gl_w
            expo = -8.0 * math.pi * E * q + 4.0 * math.pi * (q ** 2)
            rate_q = np.where(expo > -700.0, c0_phys * (E ** 2) * (q ** 2) * np.exp(np.maximum(expo, -700.0)), 0.0)
            return np.array([
                np.sum(wq * rate_q),
                -np.sum(wq * q * rate_q),
                np.sum(wq * (q ** 2) * rate_q),
                -np.sum(wq * (q ** 3) * rate_q),
            ])

        return eval_seg(0.0, q_split) + eval_seg(q_split, E)

    # Verify exact E^{-2} Hawking luminosity + leading Parikh-Wilczek +5/(4*pi*E^2) microcanonical recoil!
    d1_10 = exact_km_4d(10.0)[1]
    d1_20 = exact_km_4d(20.0)[1]
    expected_ratio_pw = 4.0 * (1.0 + 5.0 / (4.0 * math.pi * 100.0)) / (1.0 + 5.0 / (4.0 * math.pi * 400.0))
    assert abs(d1_10 / d1_20 - expected_ratio_pw) < 1e-3, f"4D Hawking+PW scaling error: {d1_10/d1_20} vs {expected_ratio_pw}"

    def run_4d_evap_regime(label: str, E_init: float, t_end: float, N_traj: int, seed: int):
        def solve_cumulant_ode(include_nonlinear_term: bool):
            def ode_rhs(t: float, y: np.ndarray) -> np.ndarray:
                Eb, K2, K3 = y
                h = 1e-4 * Eb
                m0 = exact_km_4d(Eb)
                mp = exact_km_4d(Eb + h)
                mm = exact_km_4d(Eb - h)
                D1, D2, D3 = m0[1], m0[2], m0[3]
                D1p = (mp[1] - mm[1]) / (2.0 * h)
                D1pp = (mp[1] - 2.0 * m0[1] + mm[1]) / (h ** 2)
                D2p = (mp[2] - mm[2]) / (2.0 * h)
                dEb = D1 + (0.5 * D1pp * K2 if include_nonlinear_term else 0.0)
                dK2 = 2.0 * D1p * K2 + (D1pp * K3 if include_nonlinear_term else 0.0) + D2
                dK3 = 3.0 * D1p * K3 + 3.0 * D2p * K2 + (3.0 * D1pp * (K2 ** 2) if include_nonlinear_term else 0.0) + D3
                return np.array([dEb, dK2, dK3])

            sol = spi.solve_ivp(ode_rhs, (0.0, t_end), np.array([E_init, 0.0, 0.0]), method="RK45", rtol=1e-9, atol=1e-11)
            return sol.y[:, -1]

        Eb_nl, K2_nl, K3_nl = solve_cumulant_ode(include_nonlinear_term=True)
        Eb_lin, K2_lin, K3_lin = solve_cumulant_ode(include_nonlinear_term=False)

        E_tab = np.linspace(0.5, E_init + 0.1, 600)
        W_tab = np.array([exact_km_4d(float(ev))[0] for ev in E_tab])
        rng_mc = np.random.default_rng(seed)
        t_cur = np.zeros(N_traj, dtype=np.float64)
        E_cur = np.full(N_traj, E_init, dtype=np.float64)
        active = np.ones(N_traj, dtype=bool)

        while np.any(active):
            idx = np.nonzero(active)[0]
            E_a = E_cur[idx]
            rates = np.interp(E_a, E_tab, W_tab)
            dt = rng_mc.exponential(1.0 / rates)
            t_next = t_cur[idx] + dt
            still = t_next <= t_end
            active[idx[~still]] = 0
            go_idx = idx[still]
            if len(go_idx) == 0:
                break
            t_cur[go_idx] = t_next[still]
            E_go = E_cur[go_idx]
            need = np.ones(len(go_idx), dtype=bool)
            q_acc = np.zeros(len(go_idx), dtype=np.float64)
            while np.any(need):
                sub = np.nonzero(need)[0]
                E_sub = E_go[sub]
                q_cand = rng_mc.gamma(3.0, 1.0 / (4.0 * math.pi * E_sub))
                in_range = q_cand <= E_sub
                u_rand = rng_mc.random(len(sub))
                acc = np.zeros(len(sub), dtype=bool)
                if np.any(in_range):
                    q_ok = q_cand[in_range]
                    E_ok = E_sub[in_range]
                    prob = np.exp(-4.0 * math.pi * q_ok * (E_ok - q_ok))
                    acc[in_range] = u_rand[in_range] < prob
                acc_sub = sub[acc]
                q_acc[acc_sub] = q_cand[acc]
                need[acc_sub] = 0
            E_new = E_go - q_acc
            E_cur[go_idx] = E_new
            melted = E_new <= 0.6
            if np.any(melted):
                active[go_idx[melted]] = 0

        Eb_mc = float(np.mean(E_cur))
        dE = E_cur - Eb_mc
        K2_mc = float(np.mean(dE ** 2))
        K3_mc = float(np.mean(dE ** 3))
        rel_fluc = math.sqrt(K2_mc) / Eb_mc
        skew_mc = K3_mc / (K2_mc ** 1.5)
        err_K3_nl = abs(K3_nl - K3_mc) / abs(K3_mc)
        err_K3_lin = abs(K3_lin - K3_mc) / abs(K3_mc)
        improv = err_K3_lin / err_K3_nl

        print(f"\n[{label} | E0={E_init:.1f} M_Pl, t={t_end:.1f}, N_traj={N_traj}, seed={seed}]:")
        print(f"  Exact Gillespie MC:      E_bar = {Eb_mc:.6f}, K2 = {K2_mc:.6e}, K3 = {K3_mc:+.6e} "
              f"(sigma/E = {rel_fluc:.4f}, skew = {skew_mc:+.4f})")
        print(f"  ODE WITH +3*D1''*K2^2:   E_bar = {Eb_nl:.6f}, K2 = {K2_nl:.6e}, K3 = {K3_nl:+.6e} (K3 rel err = {err_K3_nl:.2%})")
        print(f"  ODE OMITTING nonlinear term: E_bar = {Eb_lin:.6f}, K2 = {K2_lin:.6e}, K3 = {K3_lin:+.6e} (K3 rel err = {err_K3_lin:.2%})")
        print(f"  Nonlinear +3*D1''*K2^2 accuracy gain: {improv:.2f}x")
        return Eb_mc, K2_mc, K3_mc, rel_fluc, skew_mc, err_K3_nl, err_K3_lin, improv

    # Regime 1 (Semiclassical moderate BH: E0=6.0 -> ~4.8 M_Pl, sigma/E ~ 0.03):
    #   Verifies the +3*D1''*K2^2 nonlinear drift law cleanly in 4D Schwarzschild!
    #   Note: D1(6.0) ~ -0.06/36 = -0.00167 => t_end = 550 drops E from 6.0 -> ~4.85 M_Pl.
    r1 = run_4d_evap_regime("Regime 1: Semiclassical 4D BH", E_init=6.0, t_end=550.0, N_traj=20000, seed=20261210)
    # Regime 2 (Near-Planck runaway approach: E0=3.0 -> ~2.17 M_Pl, sigma/E ~ 0.18, skew ~ -1.9):
    #   Exposes early non-Gaussian 3-cumulant breakdown BEFORE r_s reaches ell_Pl!
    r2 = run_4d_evap_regime("Regime 2: Near-Planck Runaway", E_init=3.0, t_end=85.0, N_traj=20000, seed=20261211)

    # Assertions:
    # Regime 1: negative K3, nonlinear ODE much more accurate than omitted-term ODE (> 2x gain, rel err < 20%)
    assert r1[2] < 0.0 and r1[5] < 0.20 and r1[7] > 2.0, f"Regime 1 nonlinear cumulant verification failed: {r1}"
    # Regime 2: massive runaway non-Gaussianity (sigma/E > 0.15, skew < -1.5, 3-cumulant breakdown > 40%)
    assert r2[2] < 0.0 and r2[3] > 0.15 and r2[4] < -1.5 and r2[5] > 0.40, f"Regime 2 breakdown check failed: {r2}"
    print("[PASS 3D] 4D +3*D1''*K2^2 law verified in semiclassical Regime 1 AND non-Gaussian runaway breakdown exposed in Regime 2.")


def main() -> None:
    run_part_3a()
    run_part_3b()
    run_part_3c()
    run_part_3d()
    print("\n" + "=" * 78)
    print("ALL 4D PLANCK ENDPOINT SECTIONS PASSED STRICT ASSERTIONS (EXIT 0)")
    print("=" * 78)


if __name__ == "__main__":
    main()
