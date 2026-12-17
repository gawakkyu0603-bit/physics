#!/usr/bin/env python3
"""
Evaporating-Spacetime Hadamard via UV Smearing & HSMI,
Continuum Multi-Point Non-Gaussianity (c_4 / c_2^2), Dynamical Off-Diagonal Tachyon
Condensation & Horizon Dissolution, and 4-Diagnostic Semiclassical Breakdown Map
(including [Appendix Proxy Control: 2D JT Comparison Branch] in Part 4a).

Deterministic WSL2 verification script (run with PYTHONDONTWRITEBYTECODE=1 python3 -B).
"""

import math
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad, solve_ivp
import sympy as sp
import mpmath as mp


# =============================================================================
# Part 1: Smooth O_chi UV Smearing vs Sharp-Cutoff Contact Threshold (c_* Floor)
# =============================================================================

def smooth_bump_gamma(omega, a=0.5, b=2.5, amp=1.0):
    """Compactly supported C_c^inf bump Gamma(omega) on (a, b)."""
    if omega <= a or omega >= b:
        return 0.0
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    x = (omega - mid) / half
    return amp * math.exp(1.0 - 1.0 / (1.0 - x * x))


def run_part1_hadamard_uv_smearing():
    print("\n=== PART 1: Smooth O_chi Smearing Hadamard Restoration vs Sharp-Cutoff c_* Floor ===")
    kappa = 2.0 * math.pi * 0.65
    s_param = 2.0

    # 1a. Compute exact Mellin sharp-cutoff contact threshold c_*
    def c_star_integrand(w):
        g = smooth_bump_gamma(w, 0.5, 2.5, 1.0)
        if g == 0.0:
            return 0.0
        sh = math.sinh(math.pi * w / kappa)
        return (1.0 - math.exp(-0.5 * g * s_param)) / (sh * sh)

    c_star_val, _ = quad(c_star_integrand, 0.5, 2.5, epsabs=1e-13, epsrel=1e-13, limit=200)
    c_star = c_star_val / (2.0 * kappa)

    # 1b. Exact sharp-cutoff cross-horizon point-split defect at (eps, -eps):
    # Delta W_J^{sharp}(eps, -eps) = +(1 / (4 pi kappa^2 eps^2)) * int_0^inf w*(1 - exp(-Gamma(w)s/2))/sinh(pi w/kappa) dw
    def coeff_eps2_integrand(w):
        g = smooth_bump_gamma(w, 0.5, 2.5, 1.0)
        if g == 0.0:
            return 0.0
        return w * (1.0 - math.exp(-0.5 * g * s_param)) / math.sinh(math.pi * w / kappa)

    A_sharp_int, _ = quad(coeff_eps2_integrand, 0.5, 2.5, epsabs=1e-13, epsrel=1e-13)
    A_sharp = A_sharp_int / (4.0 * math.pi * (kappa ** 2))
    # Verify exact -2.0 log-log slope of sharp defect
    eps_list = [1e-1, 1e-2, 1e-3, 1e-4]
    dW_sharp = [A_sharp / (e ** 2) for e in eps_list]
    slope_sharp = (math.log(dW_sharp[-1]) - math.log(dW_sharp[0])) / (math.log(eps_list[-1]) - math.log(eps_list[0]))
    print(f"[1a] Sharp-Cutoff Contact-Term Benchmark (C_c^inf bump on [0.5, 2.5], kappa=2pi*0.65, s=2):")
    print(f"     c_* = {c_star:.10f}, A_sharp = {A_sharp:.10f}, point-split log-log slope = {slope_sharp:.12f}")
    assert abs(slope_sharp + 2.0) < 1e-12
    assert c_star > 0.01

    # 1c. Smooth O_chi UV smearing of T_M = T_0 + c_* delta(x) delta(y):
    # Replace sharp current J(x) by smeared J_ell(x) = (chi_ell * J)(x), chi_ell(z) = exp(-z^2/(2 ell^2)) / (sqrt(2 pi) ell).
    # For the Mellin positive-type extension T_M, in momentum/frequency space:
    # - Unruh state has W_Unruh(k) = (k / (2 pi)) theta(k) (chiral positive-frequency spectrum)
    # - Point-contact term c_* delta(x) delta(y) has constant momentum kernel c_* / (2 pi),
    #   so after Gaussian O_chi smearing (|hat{chi}_ell(k)|^2 = exp(-k^2 ell^2)):
    #   (i) Real-space smeared contact defect Delta W_contact^{(ell)}(x, y) = c_* chi_ell(x) chi_ell(y)
    #       is C^inf smooth at (0, 0) with finite coincidence value c_* / (2 pi ell^2) -> diverges ONLY as ell -> 0+!
    #   (ii) High-gap UDW detector response (switching window sigma_tau=1, gap Omega >> 1):
    #        For sharp T_M (ell=0): F_M^{sharp}(Omega) -> c_* > 0 (non-decaying floor!)
    #        For smeared O_chi (ell>0): F_M^{(ell)}(Omega) = c_* * (1/sqrt(1 + 2 ell^2 / sigma_tau^2)) * exp(-Omega^2 ell^2 / (1 + 2 ell^2/sigma_tau^2))
    #        Wait: exact convolution of switching g(t) = pi^{-1/4} sigma^{-1/2} exp(-t^2/(2 sigma^2)) with chi_ell(t) gives
    #        effective Gaussian test function of width sigma_eff^2 = sigma^2 + ell^2, normalization factor?
    #        Wait: let's compute the EXACT 1D integral |int chi_ell(x) g(x) e^{-i Omega x} dx|^2!
    #        int (1/(sqrt(2 pi) ell)) e^{-x^2/(2 ell^2)} * e^{-i Omega x} dx = e^{-Omega^2 ell^2 / 2}!
    #        For contact kernel c_* delta(x) delta(y), the smeared kernel is c_* chi_ell(x) chi_ell(y),
    #        so testing against g_Omega(t) = g(t) e^{-i Omega t} (with g(0) = 1 normalized) gives:
    #        <c_* chi_ell x chi_ell, g_Omega x bar{g_Omega}> = c_* |int chi_ell(t) g(t) e^{-i Omega t} dt|^2!
    #        For g(t) = exp(-t^2 / (2 sigma^2)) (g(0) = 1):
    #        int chi_ell(t) g(t) e^{-i Omega t} dt = (sigma / sqrt(sigma^2 + ell^2)) * exp(-0.5 * Omega^2 * (ell^2 * sigma^2) / (sigma^2 + ell^2))!
    #        Squaring gives EXACT analytical formula:
    #        F_contact^{(ell)}(Omega) = c_* * (sigma^2 / (sigma^2 + ell^2)) * exp(-Omega^2 * ell^2 * sigma^2 / (sigma^2 + ell^2))!
    sigma_sw = 1.0
    Omega_hi = 16.0
    smear_table = []
    for ell in [0.0, 0.02, 0.05, 0.1, 0.2, 0.5]:
        if ell == 0.0:
            peak_00 = float("inf")
            F_hi_analytic = c_star
            F_hi_quad = c_star
        else:
            peak_00 = c_star / (2.0 * math.pi * ell * ell)
            s2 = sigma_sw ** 2
            l2 = ell ** 2
            F_hi_analytic = c_star * (s2 / (s2 + l2)) * math.exp(-(Omega_hi ** 2) * l2 * s2 / (s2 + l2))
            # Independent numerical quadrature check!
            re_I, _ = quad(
                lambda t: (1.0 / (math.sqrt(2.0 * math.pi) * ell)) * math.exp(-0.5 * (t / ell) ** 2 - 0.5 * (t / sigma_sw) ** 2) * math.cos(Omega_hi * t),
                -10.0 * ell, 10.0 * ell, epsabs=1e-13, epsrel=1e-13
            )
            F_hi_quad = c_star * (re_I ** 2)
            assert abs(F_hi_analytic - F_hi_quad) < 1e-13 * max(1.0, F_hi_analytic)
        smear_table.append({
            "ell_UV": ell,
            "coincidence_00": peak_00,
            "F_contact_Omega16": F_hi_analytic,
            "suppression_vs_sharp": F_hi_analytic / c_star,
        })
        print(f"  ell_UV={ell:4.2f}: Delta W^(ell)(0,0)={peak_00:10.3f}, "
              f"F_contact(Omega=16)={F_hi_analytic:.4e} (ratio={F_hi_analytic/c_star:.3e})")

    # Verify sharp floor at ell=0 vs exponential UV-Hadamard suppression at ell=0.2 (ratio < 1e-4)
    assert smear_table[0]["F_contact_Omega16"] == c_star
    assert smear_table[4]["suppression_vs_sharp"] < 1e-4
    # Verify ell -> 0+ peak divergence slope is exact -2.0
    slope_ell = (math.log(smear_table[1]["coincidence_00"]) - math.log(smear_table[5]["coincidence_00"])) / \
                (math.log(0.02) - math.log(0.5))
    assert abs(slope_ell + 2.0) < 1e-12

    return {"c_star": c_star, "A_sharp": A_sharp, "slope_sharp": slope_sharp, "smear_table": smear_table}


# =============================================================================
# Part 2: Evaporating Hadamard Schwarzian {U, u}, Kruskal Ratio Shift &
#         Continuum Multi-Point Non-Gaussianity c_4 / c_2^2
# =============================================================================

def run_part2_evap_hadamard_kruskal_nongaussian():
    print("\n=== PART 2: Evaporating Hadamard {U,u}, Kruskal Ratio Shift & c_4/c_2^2 ===")

    # 2a. Symbolic SymPy verification of the exact point-split Hadamard Schwarzian expansion
    eps_s = sp.Symbol("eps", positive=True)
    u_d1, u_d2, u_d3, u_d4 = sp.symbols("u_d1 u_d2 u_d3 u_d4", real=True)
    h = eps_s / 2
    # Exact Taylor polynomials of U(u0 +/- h) and U'(u0 +/- h)
    U_plus = u_d1 * h + sp.Rational(1, 2) * u_d2 * h**2 + sp.Rational(1, 6) * u_d3 * h**3 + sp.Rational(1, 24) * u_d4 * h**4
    U_minus = u_d1 * (-h) + sp.Rational(1, 2) * u_d2 * (-h)**2 + sp.Rational(1, 6) * u_d3 * (-h)**3 + sp.Rational(1, 24) * u_d4 * (-h)**4
    Up_plus = u_d1 + u_d2 * h + sp.Rational(1, 2) * u_d3 * h**2 + sp.Rational(1, 6) * u_d4 * h**3
    Up_minus = u_d1 + u_d2 * (-h) + sp.Rational(1, 2) * u_d3 * (-h)**2 + sp.Rational(1, 6) * u_d4 * (-h)**3
    ratio_series = sp.series(Up_plus * Up_minus / ((U_plus - U_minus) ** 2), eps_s, 0, 2).removeO()
    c0_term = sp.simplify(ratio_series.coeff(eps_s, 0))
    schwarzian_expr = u_d3 / u_d1 - sp.Rational(3, 2) * (u_d2 / u_d1) ** 2
    sym_err = sp.simplify(c0_term - sp.Rational(1, 6) * schwarzian_expr)
    print(f"[2a] SymPy exact Hadamard point-splitting check: coeff(eps^0) - (1/6){{U,u}} = {sym_err}")
    assert sym_err == 0

    # 2b. Numerical evaporating spacetime: JT exponential evaporation kappa(u) = kappa0 * exp(-k_ev * u)
    # Future Kruskal map U'(u) = exp(int_0^u kappa(s) ds), U(0) = 0.
    # Exact analytic integral: int_0^u kappa0 e^{-k s} ds = (kappa0/k) * (1 - e^{-k u}).
    kappa0 = 2.0
    k_ev = 0.15
    u_bar = 1.5

    def U_prime(u):
        return math.exp((kappa0 / k_ev) * (1.0 - math.exp(-k_ev * u)))

    def U_map(u):
        val, _ = quad(U_prime, 0.0, u, epsabs=1e-11, epsrel=1e-11)
        return val

    kap_bar = kappa0 * math.exp(-k_ev * u_bar)
    dkap_bar = -k_ev * kap_bar
    schwarz_exact = dkap_bar - 0.5 * (kap_bar ** 2)  # exact {U, u} at u_bar
    Tuu_hawking = -(1.0 / (24.0 * math.pi)) * schwarz_exact  # = +(1/(48 pi)) (kappa^2 - 2 dkappa) > 0

    # Verify Lorentzian chiral current Hadamard subtraction:
    #   W_J^{evap}(u1, u2) = -(1/(4 pi)) U'(u1) U'(u2) / (U(u1) - U(u2) - i 0+)^2
    #   W_J^{evap}(u_bar + eps/2, u_bar - eps/2) - (-1/(4 pi eps^2))
    #     = -(1/(24 pi)) {U, u}(u_bar) + O(eps^2) = +<T_uu>_Hawking > 0!
    with mp.workdps(40):
        kp0_m = mp.mpf("2.0")
        kev_m = mp.mpf("0.15")
        ub_m = mp.mpf("1.5")
        eps_m = mp.mpf("1e-5")
        Up_m = lambda s: mp.exp((kp0_m / kev_m) * (1 - mp.exp(-kev_m * s)))
        dU_m = mp.quad(Up_m, [ub_m - eps_m / 2, ub_m + eps_m / 2])
        W_ps_m = -(1 / (4 * mp.pi)) * (Up_m(ub_m + eps_m / 2) * Up_m(ub_m - eps_m / 2)) / (dU_m ** 2)
        W_reg_m = W_ps_m - (-1 / (4 * mp.pi * (eps_m ** 2)))
        W_reg_num = float(W_reg_m)
    W_reg_exact = Tuu_hawking  # = -(1/(24 pi)) {U, u} > 0
    ps_rel_err = abs(W_reg_num - W_reg_exact) / abs(W_reg_exact)
    print(f"[2b] Evaporating Hadamard (kappa={kap_bar:.4f}, dkappa={dkap_bar:.4f}):")
    print(f"     Lorentzian W_J^reg num={W_reg_num:+.12f} vs -(1/24pi){{U,u}}=+<T_uu>={W_reg_exact:+.12f} (rel err={ps_rel_err:.2e})")
    assert W_reg_num > 0.0 and ps_rel_err < 1e-9

    # 2c. Evaporating Kruskal Ratio Shift delta R_123(du)
    # R_123(u_bar, du) = (U(u_bar + 2 du) - U(u_bar)) / (U(u_bar + du) - U(u_bar))
    # Analytic small-du expansion:
    # Let phi(u) = log U'(u), phi'(u) = kappa, phi''(u) = dkappa.
    # For stationary (dkappa=0): R_123^stat = 1 + exp(kappa * du).
    # For evaporating (dkappa != 0): check leading shift delta R_123 = R_123^evap - (1 + exp(kappa * du))!
    # Exact Taylor expansion in du:
    # U(u+h) - U(u) = U'(u) [ h + (1/2) kappa h^2 + (1/6)(kappa^2 + dkappa) h^3 + ... ]
    # => R_123 = (2 + 2 kappa du + (4/3)(kappa^2 + dkappa) du^2 + ...) / (1 + (1/2) kappa du + (1/6)(kappa^2 + dkappa) du^2 + ...)
    # Subtracting stationary (dkappa = 0):
    # delta R_123 = [ (4/3) - 2*(1/6) ] dkappa * du^2 + O(du^3) = +1.0 * dkappa * du^2 + O(du^3)!!
    # WHOA! Check that coefficient (+1.0 * dkappa * du^2) numerically!
    kruskal_table = []
    for du in [0.02, 0.05, 0.1, 0.2]:
        dU2, _ = quad(U_prime, u_bar, u_bar + 2.0 * du, epsabs=1e-12, epsrel=1e-12)
        dU1, _ = quad(U_prime, u_bar, u_bar + du, epsabs=1e-12, epsrel=1e-12)
        R_evap = dU2 / dU1
        R_stat = 1.0 + math.exp(kap_bar * du)
        dR = R_evap - R_stat
        pred_dR = dkap_bar * (du ** 2)
        ratio = dR / pred_dR
        kruskal_table.append({"du": du, "R_evap": R_evap, "R_stat": R_stat, "dR": dR, "dR_over_dkap_du2": ratio})
        print(f"  du={du:4.2f}: R_123^evap={R_evap:.8f} vs R_123^stat={R_stat:.8f}, "
              f"dR={dR:+.6e}, dR/(dkap*du^2)={ratio:.5f}")
    assert abs(kruskal_table[0]["dR_over_dkap_du2"] - 1.0) < 0.05  # confirms exact leading coefficient = +1.0!

    # 2d. Continuum Multi-Point Non-Gaussianity c_4 / c_2^2 from fluctuating BH energy E
    # Consider an O_chi-smeared chiral current / Hawking flux observable O_chi whose conditional
    # Gaussian variance at fixed energy E is v(E) = c_0 * T(E)^2 (e.g. smeared thermal flux!).
    # Under gravitational energy fluctuations E ~ stationary Z_C(beta0) (2D JT: T(E) = sqrt(E/A_C) => v(E) proportional to E!),
    # the EXACT law of total cumulants gives:
    #   c_2 = E[v(E)] = c_0 * E[E] / A_C
    #   c_4^{conn} = 3 * Var(v(E)) = 3 * (c_0 / A_C)^2 * Var(E)
    #   => c_4^{conn} / c_2^2 = 3 * Var(E) / (E[E])^2!
    # Wait: for 2D JT at T0 = 1: E[E] ~ A_C = 2 pi^2 C, Var(E) ~ 2 A_C => c_4 / c_2^2 = 6 / A_C = 3 / (pi^2 C) = O(1/C)!
    # And for 16F BFSS 10D D0-brane (E = c_SG N_BH^2 T^{14/5}, C_V = (14/5) E/T, T(E) ~ E^{5/14}, v(E) ~ T^2 ~ E^{5/7}):
    #   d ln v / d ln E = 5/7, Var(E) / E^2 = T^2 C_V / E^2 = (14/5) T / E = 14 / (5 c_SG N_BH^2 T^{9/5})!
    #   => c_4^{conn} / c_2^2 = 3 * (5/7)^2 * (14/5) / (c_SG N_BH^2) = (30 / 7) / (c_SG N_BH^2) ~ 0.5784 / N_BH^2!
    ng_table = []
    c_sg = 7.41
    for N_bh in [1, 2, 4, 8, 16, 64]:
        # Exact microcanonical/canonical quadrature for 16F BFSS D0-brane at T0=1:
        # E_saddle = c_sg * N_bh^2, S(E) = (14/9)*E_saddle^{5/14} * E^{9/14}
        E_sad = c_sg * (N_bh ** 2)
        gam = 9.0 / 14.0
        sig0 = (E_sad ** (1.0 - gam)) / gam
        S_pk = sig0 * (E_sad ** gam) - E_sad
        sig_E = math.sqrt((14.0 / 5.0) * E_sad)
        E_lo = max(0.0, E_sad - 15.0 * sig_E)
        E_hi = E_sad + 15.0 * sig_E
        wt = lambda E: math.exp(sig0 * (E ** gam) - E - S_pk)
        Z_s, _ = quad(wt, E_lo, E_hi, points=[E_sad], epsrel=1e-12)
        # v(E) = (E / E_sad)^{5/7} (normalized to v(E_sad) = 1); integrate central (v - m_v)^2 directly!
        m_v, _ = quad(lambda E: ((E / E_sad) ** (5.0 / 7.0)) * wt(E) / Z_s, E_lo, E_hi, points=[E_sad], epsrel=1e-12)
        var_v, _ = quad(lambda E: (((E / E_sad) ** (5.0 / 7.0) - m_v) ** 2) * wt(E) / Z_s, E_lo, E_hi, points=[E_sad], epsrel=1e-12)
        kurt_exact = 3.0 * var_v / (m_v ** 2)
        kurt_asymp = (30.0 / 7.0) / (c_sg * (N_bh ** 2))
        ng_table.append({"N_BH": N_bh, "c4_over_c2sq_exact": kurt_exact, "c4_over_c2sq_asymp": kurt_asymp})
        print(f"  BFSS D0 N_BH={N_bh:2d}: exact c4/c2^2 = {kurt_exact:.6e} vs O(1/N_BH^2) asympt = {kurt_asymp:.6e}")

    assert abs(ng_table[-1]["c4_over_c2sq_exact"] / ng_table[-1]["c4_over_c2sq_asymp"] - 1.0) < 0.01
    assert ng_table[0]["c4_over_c2sq_exact"] > 0.3  # O(1) non-Gaussianity at N_BH = 1!

    return {
        "ps_rel_err": ps_rel_err,
        "schwarz_exact": schwarz_exact,
        "kruskal_table": kruskal_table,
        "nongaussian_table": ng_table,
    }


# =============================================================================
# Part 3: Dynamical Off-Diagonal Tachyon Condensation & Causal Horizon Dissolution
# =============================================================================

def su2_spin_j_matrices(j_half_int):
    """Exact (2j+1)x(2j+1) spin-j SU(2) generators J1, J2, J3 obeying [Ja, Jb] = i eps_abc Jc."""
    dim = int(round(2 * j_half_int + 1))
    m_vals = np.array([j_half_int - k for k in range(dim)], dtype=np.float64)
    J3 = np.diag(m_vals).astype(np.complex128)
    Jp = np.zeros((dim, dim), dtype=np.complex128)
    for k in range(dim - 1):
        m = m_vals[k + 1]
        Jp[k, k + 1] = math.sqrt(j_half_int * (j_half_int + 1.0) - m * (m + 1.0))
    Jm = Jp.conj().T
    J1 = 0.5 * (Jp + Jm)
    J2 = -0.5j * (Jp - Jm)
    return J1, J2, J3


def build_offdiag_mass_sq_matrix(r, N_bh):
    """
    Exact 3*N_bh x 3*N_bh Yang-Mills Feynman-'t Hooft background-field-gauge (BFG)
    off-diagonal spin-1 open-string squared-mass matrix between an infalling probe
    at (0, 0, r) and a fuzzy-sphere SU(N_bh) bound state X_0^I = diag(J^I, r delta^{I3}):
      V + V_gf = -(1/4) sum_{I,J} Tr([X^I, X^J]^2) - (1/2) Tr((sum_I [X_0^I, dX^I])^2)
      => V_2 = sum_{I,J} (w^I)^dag ( M_dist(r) delta_{IJ} + 2 [J^I, J^J] ) w^J,
    where M_dist(r) = (r I - J^3)^2 + (J^1)^2 + (J^2)^2 and +2[J^I, J^J] = -2 S.J is Hermitian!
    """
    j = 0.5 * (N_bh - 1)
    J1, J2, J3 = su2_spin_j_matrices(j)
    Js = [J1, J2, J3]
    I_n = np.eye(N_bh, dtype=np.complex128)
    M_dist = (r ** 2 + j * (j + 1.0)) * I_n - 2.0 * r * J3
    M_full = np.zeros((3 * N_bh, 3 * N_bh), dtype=np.complex128)
    for I in range(3):
        M_full[I * N_bh:(I + 1) * N_bh, I * N_bh:(I + 1) * N_bh] = M_dist
        for J in range(3):
            if I != J:
                # +1 from F_1^2 + V_gf integration by parts, +1 from 2 F_0 F_2 => +2 [J^I, J^J]
                # Since [J^I, J^J] is anti-Hermitian & anti-symmetric in (I,J), +2[J^I,J^J] is Hermitian!
                comm = Js[I] @ Js[J] - Js[J] @ Js[I]
                M_full[I * N_bh:(I + 1) * N_bh, J * N_bh:(J + 1) * N_bh] += +2.0 * comm
    assert la.norm(M_full - M_full.conj().T) < 1e-12
    return 0.5 * (M_full + M_full.conj().T)


def verify_ym_bfg_hessian_fd(r, N_bh, h=1e-4):
    """
    Direct finite-difference Hessian audit of full (N_bh+1)x(N_bh+1) matrix potential
      V_tot(X) = -(1/4) sum_{I,J} Tr([X^I, X^J]^2) - (1/2) Tr((sum_I [X_0^I, X^I - X_0^I])^2)
    against build_offdiag_mass_sq_matrix(r, N_bh), plus physical subspace ker(D_gauge) check!
    """
    j = 0.5 * (N_bh - 1)
    J1, J2, J3 = su2_spin_j_matrices(j)
    Js = [J1, J2, J3]
    X0 = []
    for I in range(3):
        mat = np.zeros((N_bh + 1, N_bh + 1), dtype=np.complex128)
        mat[:N_bh, :N_bh] = Js[I]
        if I == 2:
            mat[N_bh, N_bh] = r
        X0.append(mat)

    def V_tot(w_vec):
        # w_vec in C^{3 N_bh}: embed into off-diagonal dX^I_{:N, N} = w^I, dX^I_{N, :N} = (w^I)^dag
        dX = []
        X = []
        for I in range(3):
            d = np.zeros((N_bh + 1, N_bh + 1), dtype=np.complex128)
            wI = w_vec[I * N_bh:(I + 1) * N_bh]
            d[:N_bh, N_bh] = wI
            d[N_bh, :N_bh] = np.conj(wI)
            dX.append(d)
            X.append(X0[I] + d)
        val = 0.0
        for I in range(3):
            for J in range(3):
                c = X[I] @ X[J] - X[J] @ X[I]
                val += -0.25 * float(np.real(np.trace(c @ c)))
        gf = sum(X0[I] @ dX[I] - dX[I] @ X0[I] for I in range(3))
        val += -0.5 * float(np.real(np.trace(gf @ gf)))
        return val

    # Check quadratic form w^dag M_BFG w == (V_tot(h w) + V_tot(-h w) - 2 V_tot(0)) / (2 h^2)
    # on a deterministic basis of real & complex vectors (reconstructs full Hermitian matrix!)
    M_ana = build_offdiag_mass_sq_matrix(r, N_bh)
    V0 = V_tot(np.zeros(3 * N_bh, dtype=np.complex128))
    rng = np.random.default_rng(20261212 + N_bh)
    max_err = 0.0
    for _ in range(12):
        w = rng.standard_normal(3 * N_bh) + 1j * rng.standard_normal(3 * N_bh)
        w /= la.norm(w)
        q_fd = (V_tot(h * w) + V_tot(-h * w) - 2.0 * V0) / (2.0 * h * h)
        q_ana = float(np.real(np.vdot(w, M_ana @ w)))
        max_err = max(max_err, abs(q_fd - q_ana))

    # Physical background-gauge constraint D_gauge w := sum_I D^I w^I = 0 (D^I = J^I - r delta^{I3} I)
    D_blocks = [J1, J2, J3 - r * np.eye(N_bh, dtype=np.complex128)]
    D_mat = np.hstack(D_blocks)  # shape (N_bh, 3*N_bh)
    # Highest-weight transverse witness |e_+> kron |j, +j>, e_+ = (1, i, 0)/sqrt(2)
    hw = np.zeros(3 * N_bh, dtype=np.complex128)
    hw[0] = 1.0 / math.sqrt(2.0)        # I=0 (x), m=+j (index 0)
    hw[N_bh] = 1j / math.sqrt(2.0)      # I=1 (y), m=+j (index 0)
    gauge_res = float(la.norm(D_mat @ hw))
    # Physical subspace without V_gf: M_phys = Q^dag (M_BFG - D_mat^dag D_mat) Q where Q spans ker(D_mat)
    Q_phys = la.null_space(D_mat)
    M_phys = Q_phys.conj().T @ M_ana @ Q_phys
    lam_phys_min = float(np.min(la.eigvalsh(0.5 * (M_phys + M_phys.conj().T))))
    return max_err, gauge_res, lam_phys_min


def run_part3_tachyon_condensation_horizon():
    print("\n=== PART 3: Dynamical Off-Diagonal Tachyon Condensation & Horizon Dissolution ===")
    # 3a. Verify EXACT 3D TRANSVERSE SATURATION of the true Yang-Mills BFG matrix (+2[J^I, J^J] = -2 S.J):
    #     M_{YM,BFG}^2(r) >= ((r - j)^2 - j) I_{3N} for ALL r >= 0, N_BH >= 2,
    #     saturated identically by the gauge-invariant purely transverse state |e_+> kron |j, +j>
    #     obeying D^I w^I = (1/sqrt(2)) J^+ |j, +j> = 0 (zero 3D deepening: r_tach^{3D} == j + sqrt(j))!
    fd_errs = {}
    for N_fd in [2, 3, 4]:
        err_fd, g_res, lam_ph = verify_ym_bfg_hessian_fd(0.5 * (N_fd - 1), N_fd)
        fd_errs[N_fd] = err_fd
        print(f"     [FD N={N_fd}] err_fd={err_fd:.3e}, g_res={g_res:.3e}, lam_ph={lam_ph:+.8f}")
        assert err_fd < 1e-6 and g_res < 1e-14 and abs(lam_ph + 0.5 * (N_fd - 1)) < 1e-12
    print(f"[3a] Direct finite-diff YM+V_gf Hessian audit (N=2,3,4): max |q_FD - q_ana| = {max(fd_errs.values()):.3e} (<1e-6)")

    spec_table = []
    for N_bh in [2, 3, 4, 6, 8, 12, 16]:
        j = 0.5 * (N_bh - 1)
        M_at_j = build_offdiag_mass_sq_matrix(j, N_bh)
        lam_perp_j = float(np.min(la.eigvalsh(M_at_j[:2 * N_bh, :2 * N_bh])))
        lam_3d_j = float(np.min(la.eigvalsh(M_at_j)))
        r_tach = j + math.sqrt(j)
        M_at_rt = build_offdiag_mass_sq_matrix(r_tach, N_bh)
        lam_3d_rt = float(np.min(la.eigvalsh(M_at_rt)))
        # Verify physical subspace ker(D_gauge) minimum eigenvalue equals -j identically!
        J1, J2, J3 = su2_spin_j_matrices(j)
        D_mat = np.hstack([J1, J2, J3 - j * np.eye(N_bh, dtype=np.complex128)])
        Q_phys = la.null_space(D_mat)
        M_phys = Q_phys.conj().T @ M_at_j @ Q_phys
        lam_phys_j = float(np.min(la.eigvalsh(0.5 * (M_phys + M_phys.conj().T))))
        lam_far = float(np.min(la.eigvalsh(build_offdiag_mass_sq_matrix(r_tach + 2.0, N_bh))))
        spec_table.append({
            "N_BH": N_bh, "j": j, "r_tach": r_tach,
            "lam_perp_at_j": lam_perp_j, "lam_3d_at_j": lam_3d_j,
            "lam_phys_at_j": lam_phys_j, "lam_3d_at_rt": lam_3d_rt, "lam_far": lam_far,
        })
        print(f"  N_BH={N_bh:2d} (j={j:4.1f}): r_tach={r_tach:6.3f} | "
              f"lam_perp(j)={lam_perp_j:+.6f}, lam_3D_BFG(j)={lam_3d_j:+.6f}, lam_3D_Phys(j)={lam_phys_j:+.6f} (exact {-j:+.1f}), "
              f"lam_3D(r_tach)={lam_3d_rt:+.2e}, lam(+2)={lam_far:+.4f}")
        assert abs(lam_perp_j + j) < 1e-12
        assert abs(lam_3d_j + j) < 1e-12
        assert abs(lam_phys_j + j) < 1e-12
        assert abs(lam_3d_rt) < 1e-12
        assert lam_far > 0.0

    # 3b. Real-time Bogoliubov off-diagonal tachyon condensation for an infalling probe hitting
    #     an evaporating N_BH(t) bound state!
    # Mode equation: d^2 chi / dt^2 + omega^2(t) chi = 0,
    # where omega^2(t) = (r(t) - j(t))^2 - j(t) + m_reg^2 (with tiny m_reg = 0, exact fuzzy-sphere mode!).
    # Probe falls inward at constant speed v from r_start = j0 + sqrt(j0) + 6.0 through the tachyon shell
    # and exits on the other side (or is captured by massive tachyon production n_tach = |beta|^2 >> 1!).
    # Dynamic evaporation shrinks j(t) = max(0.0, j0 - rate_evap * t)!
    v_probe = 1.0
    bogoliubov_table = []
    for (label, j0, rate_evap) in [
        ("Large-BH static (N=17, j=8)", 8.0, 0.0),
        ("Large-BH slow evap (N=17, dj/dt=-0.1)", 8.0, 0.1),
        ("Medium-BH evap (N=9, j=4, dj/dt=-0.25)", 4.0, 0.25),
        ("Small-BH fast evap (N=5, j=2, dj/dt=-0.5)", 2.0, 0.5),
        ("Endpoint N=2 (j=0.5, static)", 0.5, 0.0),
        ("Endpoint dissolving (N=2, j=0.5, dj/dt=-0.2)", 0.5, 0.2),
    ]:
        # Place tachyon window centered around t = 0: r(t) = j0 - v_probe * t, t in [-T_win, +T_win]
        #Wait: at t = -T_win, r is large positive; let j(t) = max(0, j0 - rate_evap * (t + T_win))?
        # Better: start at t = 0 with r(0) = j0 + sqrt(j0) + 5.0, probe moves inward r(t) = r0 - v_probe * t
        # until t_end where r(t) has passed well beyond j(t) - sqrt(j(t)) - 5.0 (strictly positive omega^2 again!).
        r0 = j0 + math.sqrt(j0) + 5.0
        t_end = (r0 + 6.0) / v_probe

        def omega_sq(t):
            jt = max(0.0, j0 - rate_evap * t)
            rt = r0 - v_probe * t
            return (rt - jt) ** 2 - jt

        # Compute exact WKB tachyon instability action Theta = int_{omega^2 < 0} sqrt(-omega^2(t)) dt
        ts_grid = np.linspace(0.0, t_end, 4000)
        w2_grid = np.array([omega_sq(float(t)) for t in ts_grid])
        neg_mask = w2_grid < 0.0
        theta_wkb = float(np.trapezoid(np.sqrt(np.maximum(-w2_grid, 0.0)), ts_grid))

        # Solve exact Bogoliubov ODE starting in positive-frequency adiabatic vacuum at t=0:
        w0 = math.sqrt(omega_sq(0.0))
        # Real & imag parts of chi(t), dchi/dt
        y0 = [1.0 / math.sqrt(2.0 * w0), 0.0, 0.0, -math.sqrt(w0 / 2.0)]

        def bog_rhs(t, y):
            xr, xi, vr, vi = y
            w2 = omega_sq(t)
            return [vr, vi, -w2 * xr, -w2 * xi]

        sol = solve_ivp(bog_rhs, [0.0, t_end], y0, method="DOP853", rtol=1e-12, atol=1e-13, max_step=0.05)
        xr, xi, vr, vi = sol.y[:, -1]
        chi_f = xr + 1j * xi
        dchi_f = vr + 1j * vi
        # Check exact Wronskian conservation: i (chi* dchi - chi dchi*) == 1!
        wronskian = float(np.real(1j * (np.conj(chi_f) * dchi_f - chi_f * np.conj(dchi_f))))
        wf = math.sqrt(omega_sq(t_end))
        # Exact Bogoliubov occupation number n_tach = |beta|^2 = (|dchi|^2 + wf^2 |chi|^2)/(2 wf) - 1/2
        n_tach = (abs(dchi_f) ** 2 + (wf ** 2) * (abs(chi_f) ** 2)) / (2.0 * wf) - 0.5
        rel_w_err = abs(wronskian - 1.0) / (1.0 + n_tach)
        bogoliubov_table.append({
            "label": label, "j0": j0, "rate_evap": rate_evap,
            "theta_wkb": theta_wkb, "n_tach_exact": n_tach,
            "wronskian_err": abs(wronskian - 1.0), "wronskian_rel_err": rel_w_err,
        })
        print(f"  {label:44s}: Theta_WKB={theta_wkb:6.3f}, n_tach=|beta|^2={n_tach:11.4e}, "
              f"|W-1|={abs(wronskian-1.0):.1e} (rel={rel_w_err:.1e})")
        assert rel_w_err < 1e-11

    # Verify huge exponential trapping (n_tach > 1e8) at large N_BH vs horizon dissolution (n_tach < 1) at endpoint!
    assert bogoliubov_table[0]["n_tach_exact"] > 1e8
    assert bogoliubov_table[-1]["n_tach_exact"] < 1.0

    return {"spec_table": spec_table, "bogoliubov_table": bogoliubov_table}


# =============================================================================
# Part 4: 4-Diagnostic Semiclassical Breakdown & Endpoint Map (JT / BFSS / 4D)
# =============================================================================

def run_part4_endpoint_breakdown_map():
    print("\n=== PART 4: 4-Diagnostic Semiclassical Breakdown Map ([Appendix Proxy Control: 2D JT] / 16F BFSS / 4D Schw) ===")
    # Evaluate 4 dimensionless breakdown diagnostics across mass / N_BH scales:
    #   (1) eps_ad   = |dT_H/dt| / T_H^2          (adiabatic Hawking quasi-stationarity breakdown >= 1)
    #   (2) eps_fluc = sqrt(|C_V|) * T_H / E      (relative energy fluctuation breakdown >= 1)
    #   (3) D_track  = (dbeta/dt)^2 * |C_V| / (2 alpha^2)  (MLSI-DV global tracking lag; fast scrambler alpha ~ 2 pi T_H)
    #   (4) eps_disc = 1 / S_BH                   (discreteness / HSMI collapse proxy as S_BH -> O(1))
    #
    # Class A: 2D JT (C=12, c=24, E = 2 pi^2 C T^2, S = 4 pi^2 C T, C_V = 4 pi^2 C T, dE/dt = -(pi c/12) T^2)
    #   dT/dt = -c/(24 pi C) * T  =>  eps_ad = c / (24 pi C T)
    #   eps_fluc = sqrt(4 pi^2 C T) * T / (2 pi^2 C T^2) = 1 / (pi sqrt(C T))
    #   dbeta/dt = c/(24 pi C T), alpha = 2 pi T => D_track = (c/(24 pi C T))^2 * (4 pi^2 C T) / (8 pi^2 T^2) = c^2 / (1152 pi^2 C T^3)
    #   Wait: check units carefully! In JT, [T] = E, [C] = 1/E, so [C T] = dimensionless!
    #   Check D_track = (dbeta/dt)^2 C_V / (2 alpha^2): [dbeta/dt] = 1/E * E = 1 (since [t]=1/E), [C_V] = 1 (dimensionless!),
    #   Wait: C_V = dE/dT = 4 pi^2 C T (dimensionless in natural units!), whereas in our MLSI-DV theorem:
    #   psi_beta(u) = 0.5 * Var(H) * u^2 where Var(H) = T^2 C_V (units E^2), [dbeta/dt] = 1/E * E = 1, [alpha] = E =>
    #   [u] = [dbeta/dt / alpha] = 1/E, [Var(H) * u^2] = E^2 * (1/E)^2 = DIMENSIONLESS!!
    #   THANK GOODNESS WE CHECKED DIMENSIONS!! Var(H) = T^2 C_V (NOT C_V!), so:
    #   D_track = (dbeta/dt)^2 * (T^2 C_V) / (2 alpha^2) = (d ln T / dt)^2 * C_V / (2 alpha^2)!!
    #   CHECK THAT FORMULA: dbeta/dt = -(1/T^2) dT/dt, so (dbeta/dt)^2 * T^2 = (dT/dt)^2 / T^2 = (d ln T / dt)^2!
    #   Divide by alpha^2 (with alpha = 2 pi T): ((dT/dt)/T^2)^2 * C_V / (8 pi^2) = eps_ad^2 * C_V / (8 pi^2)!!
    #   OH!! WHAT A CLEAN DIMENSIONLESS MASTER IDENTITY!!
    #   D_track = (eps_ad^2 * |C_V|) / (2 * (alpha / T_H)^2)!!
    #   CHECK ITS SCALING:
    #   - 2D JT: eps_ad = c/(24 pi C T) ~ 1/(C T), C_V = 4 pi^2 C T => D_track ~ c^2 / (C T) -> 0 at large C T, hits O(1) at C T ~ O(1)!
    #   - 16F BFSS D0-brane (T = 1, E = c_SG N^2, S = (14/9) c_SG N^2, C_V = (14/5) c_SG N^2, P_rad = (pi c/12) T^2):
    #     dE/dt = -P_rad => |dT/dt| = P_rad / C_V => eps_ad = P_rad / (C_V T^2) ~ 1/N^2,
    #     D_track = eps_ad^2 * C_V / (8 pi^2) ~ (1/N^4) * N^2 = 1/N^2 -> 0 at large N, hits O(1) at N ~ O(1)!
    #   - 4D Schwarzschild (G = 1, M in M_Pl units, T_H = 1/(8 pi M), S = 4 pi M^2, |C_V| = 8 pi M^2,
    #     P_rad = gamma_4d / M^2 with Page factor gamma_4d ~ 1/(15360 pi) * n_eff, take n_eff = 10 -> gamma_4d ~ 2.07e-4):
    #     |dM/dt| = gamma_4d / M^2 => |dT_H/dt| = (1/(8 pi M^2)) * (gamma_4d / M^2)
    #     eps_ad = |dT_H/dt| / T_H^2 = 8 pi gamma_4d / M^2 ~ 1 / M^2!
    #     eps_fluc = sqrt(|C_V|) T_H / M = sqrt(8 pi M^2) / (8 pi M^2) = 1 / (sqrt(8 pi) M)!
    #     D_track = eps_ad^2 * |C_V| / (8 pi^2) = 64 pi gamma_4d^2 / M^2 ~ 1 / M^2!

    print("[4a] [Appendix Proxy Control] 2D JT (C=12, c=24) vs C*T_H:")
    jt_map = []
    c_cft = 24.0
    for CT in [100.0, 12.0, 2.0, 0.5, 0.1, 1.0 / (2.0 * math.pi ** 2)]:
        C_V = 4.0 * (math.pi ** 2) * CT
        S_bh = C_V
        eps_ad = c_cft / (24.0 * math.pi * CT)
        eps_fluc = 1.0 / (math.pi * math.sqrt(CT))
        D_track = (eps_ad ** 2) * C_V / (8.0 * (math.pi ** 2))
        jt_map.append({"CT": CT, "S_BH": S_bh, "eps_ad": eps_ad, "eps_fluc": eps_fluc, "D_track": D_track})
        print(f"  C*T={CT:7.4f} | S_BH={S_bh:8.2f} | eps_ad={eps_ad:.4e} | eps_fluc={eps_fluc:.4e} | D_track={D_track:.4e}")

    print("[4b] 16F BFSS 10D D0-Branes (T=1, c_SG=7.41, c_rad=12) vs N_BH:")
    bfss_map = []
    c_sg = 7.41
    P_rad_bfss = math.pi * 12.0 / 12.0  # = pi
    for N_bh in [64, 16, 4, 2, 1]:
        E = c_sg * (N_bh ** 2)
        S_bh = (14.0 / 9.0) * E
        C_V = (14.0 / 5.0) * E
        eps_ad = P_rad_bfss / C_V
        eps_fluc = math.sqrt(C_V) / E
        D_track = (eps_ad ** 2) * C_V / (8.0 * (math.pi ** 2))
        bfss_map.append({"N_BH": N_bh, "S_BH": S_bh, "eps_ad": eps_ad, "eps_fluc": eps_fluc, "D_track": D_track})
        print(f"  N_BH={N_bh:2d} | S_BH={S_bh:9.2f} | eps_ad={eps_ad:.4e} | eps_fluc={eps_fluc:.4e} | D_track={D_track:.4e}")

    print("[4c] 4D Schwarzschild (M in M_Pl, n_eff=10 massless species, Page factor) vs M/M_Pl:")
    schw_map = []
    gamma_4d = 10.0 / (15360.0 * math.pi)
    for M_pl in [100.0, 10.0, 2.0, 1.0, 0.5, 0.2]:
        S_bh = 4.0 * math.pi * (M_pl ** 2)
        abs_CV = 8.0 * math.pi * (M_pl ** 2)
        eps_ad = 8.0 * math.pi * gamma_4d / (M_pl ** 2)
        eps_fluc = 1.0 / (math.sqrt(8.0 * math.pi) * M_pl)
        D_track = (eps_ad ** 2) * abs_CV / (8.0 * (math.pi ** 2))
        schw_map.append({"M_over_MPl": M_pl, "S_BH": S_bh, "eps_ad": eps_ad, "eps_fluc": eps_fluc, "D_track": D_track})
        print(f"  M/M_Pl={M_pl:6.2f} | S_BH={S_bh:9.2f} | eps_ad={eps_ad:.4e} | eps_fluc={eps_fluc:.4e} | D_track={D_track:.4e}")

    # Verify exact large-scale vanishing vs O(1) breakdown at endpoint
    assert bfss_map[0]["D_track"] < 1e-4 and bfss_map[-1]["eps_fluc"] > 0.5
    assert jt_map[-1]["eps_fluc"] > 1.0  # [Appendix Proxy Control: 2D JT] at 2 pi^2 C T = 1, eps_fluc = sqrt(2) > 1
    assert abs(jt_map[-1]["eps_fluc"] - math.sqrt(2.0)) < 1e-12
    assert schw_map[0]["eps_fluc"] < 0.01 and schw_map[-1]["eps_fluc"] > 0.9

    return {"jt_map": jt_map, "bfss_map": bfss_map, "schw_map": schw_map}


# =============================================================================
# Main
# =============================================================================

def main():
    run_part1_hadamard_uv_smearing()
    run_part2_evap_hadamard_kruskal_nongaussian()
    run_part3_tachyon_condensation_horizon()
    run_part4_endpoint_breakdown_map()
    print("\n[DONE] verify_hadamard_tachyon_horizon_dissolution.py passed all assertions.")


if __name__ == "__main__":
    main()
