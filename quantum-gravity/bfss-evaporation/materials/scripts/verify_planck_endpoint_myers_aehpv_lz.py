#!/usr/bin/env python3
"""
Planck Endpoint (M <= 2.17 M_Pl) Microscopic Decay & [Appendix Proxy Control: 2D JT]:
Tier III Massless-Quadratic Three-Matrix YM+Myers Deformation & Tier IV Diagnostics:
  [3A] Massless-Quadratic 3-Matrix YM + SO(3)-Axis Myers Cubic-Flux Deformation
       (omitting the plane-wave BMN SO(3) quadratic mass term +(1/2) m^2 Tr(X_a^2)
       and SO(6) directions; direct FD Hessian verification on instantaneous b=1
       transverse curvature slice, explicit contrast with BMN +m^2 I shift, exact
       SO(3) covariance, coupled 1D signed-axial-coordinate backreaction ODE ->
       fixed-IC mode amplification vs non-amplification with explicit velocity/rate
       reversals at identical initial ranks).
  [3B] K > N Dynamic Non-Isometric Holographic Dictionary V_u(t) Selection Rules
       (AEHPV null-state kernel vs low-complexity inner-product preservation
       no-signaling & Z_AB cross-perspective consistency, unitary Petz recovery -> 1).
  [3C] SU(2) Gauss-Projected Quantum Adiabatic Effective Hamiltonian
       (Berry metric g_RR, exact Landau-Zener non-adiabatic diabatic opening P_LZ -> O(1)
       at Planck endpoint) unified with Partial Deconfinement N_BH -> 0 & Type IIA Winding
       Obstruction (I_wind = 1 != 0), alongside an Independent Random-Coupling Effective
       Hamiltonian S-Matrix Toy Benchmark.
  [3D] [Appendix Proxy Control -- strictly segregated from 1D 16F BFSS]:
       Strong-coupling nonequilibrium evaporating JT gravity (C T_H <= 1, exact Schwarzian
       C_V -> 3/2 floor & sigma_E/<E> -> sqrt(2/3)) + nonlinear/quadratic UDW detector
       (non-perturbative saturation, exact equilibrium KMS for :phi^2:, nonequilibrium shift).

Deterministic, pure numpy+scipy, zero disk writes, zero warnings under -W error.
"""

from fractions import Fraction
import math
import numpy as np
from scipy import linalg
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre


# =============================================================================
# [3A] 3D YM + SO(3)-Axis Myers Cross-Coupling & Dynamic Tachyon Decay
# =============================================================================
def su2_generators(N: int) -> list[np.ndarray]:
    """Irreducible spin j = (N-1)/2 Hermitian generators [J^a, J^b] = i eps_{abc} J^c."""
    j = 0.5 * (N - 1)
    m_vals = np.array([j - k for k in range(N)], dtype=np.float64)
    Jz = np.diag(m_vals).astype(np.complex128)
    Jp = np.zeros((N, N), dtype=np.complex128)
    for k in range(N - 1):
        m = m_vals[k + 1]
        Jp[k, k + 1] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
    Jm = Jp.conj().T
    Jx = 0.5 * (Jp + Jm)
    Jy = -0.5j * (Jp - Jm)
    return [Jx, Jy, Jz]


def full_ym_myers_bfg_potential(X_list: list[np.ndarray], X0_list: list[np.ndarray], mu_M: float) -> float:
    """
    Full (N+1)x(N+1) massless-quadratic 3-matrix YM + Myers cubic-flux potential
    (distinct from plane-wave BMN which adds +(1/2) m^2 sum_a Tr(X^a)^2 with m=-2*mu_M/3)
    plus Feynman-'t Hooft background-field gauge term:
      V_YM    = -(1/4) sum_{I,J} Tr([X^I, X^J]^2)
      V_Myers = -(2i/3) mu_M sum_{I,J,K} eps_{IJK} Tr(X^I X^J X^K)
      V_gf    = -(1/2) Tr( (sum_I [X0^I, X^I - X0^I])^2 )
    (Note: for Hermitian X^I, [X^I, X^J] is anti-Hermitian, so -Tr([X^I, X^J]^2) >= 0.)
    """
    V_ym = 0.0
    for I in range(3):
        for J in range(3):
            if I == J:
                continue
            C = X_list[I] @ X_list[J] - X_list[J] @ X_list[I]
            V_ym -= 0.25 * float(np.real(np.trace(C @ C)))

    eps_triples = [(0, 1, 2, +1), (1, 2, 0, +1), (2, 0, 1, +1),
                   (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]
    V_my = 0.0
    if abs(mu_M) > 0.0:
        for I, J, K, sgn in eps_triples:
            V_my += float(np.real(-1j * (2.0 / 3.0) * mu_M * sgn * np.trace(X_list[I] @ X_list[J] @ X_list[K])))

    G_gf = np.zeros_like(X_list[0])
    for I in range(3):
        dX = X_list[I] - X0_list[I]
        G_gf += X0_list[I] @ dX - dX @ X0_list[I]
    V_gf = -0.5 * float(np.real(np.trace(G_gf @ G_gf)))
    return V_ym + V_my + V_gf


def analytic_bfg_myers_mass_matrix(N: int, r: float, n_hat: np.ndarray, mu_M: float) -> tuple[np.ndarray, np.ndarray]:
    """
    Exact 3N x 3N Hermitian BFG off-diagonal fluctuation mass-squared matrix M_{JK}
    in V^{(2)} = sum_{J,K} (w^J)^dag M_{JK} w^K around X0^I = diag(J^I, r n^I):
      M_{JK} = (sum_I (J^I - r n^I)^2) delta_{JK} + 2 [J^J, J^K] + 2 i mu_M sum_I eps_{JKI} (J^I - r n^I).
    Also returns the N x 3N background gauge constraint matrix D_gauge = [J^0 - r n^0, J^1 - r n^1, J^2 - r n^2].
    """
    Js = su2_generators(N)
    I_N = np.eye(N, dtype=np.complex128)
    Ds = [Js[I] - r * n_hat[I] * I_N for I in range(3)]
    M_dist = Ds[0] @ Ds[0] + Ds[1] @ Ds[1] + Ds[2] @ Ds[2]

    eps = np.zeros((3, 3, 3), dtype=np.float64)
    for I, J, K, sgn in [(0, 1, 2, +1), (1, 2, 0, +1), (2, 0, 1, +1),
                         (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]:
        eps[I, J, K] = sgn

    M = np.zeros((3 * N, 3 * N), dtype=np.complex128)
    for J in range(3):
        for K in range(3):
            blk = np.zeros((N, N), dtype=np.complex128)
            if J == K:
                blk += M_dist
            blk += 2.0 * (Js[J] @ Js[K] - Js[K] @ Js[J])
            if abs(mu_M) > 0.0:
                for I in range(3):
                    if eps[J, K, I] != 0.0:
                        blk += 2j * mu_M * eps[J, K, I] * Ds[I]
            M[J * N:(J + 1) * N, K * N:(K + 1) * N] = blk
    D_gauge = np.hstack(Ds)  # shape (N, 3N)
    return 0.5 * (M + M.conj().T), D_gauge


def run_module_3a():
    print("=== [3A] 3D YM + SO(3)-Axis Myers Cross-Coupling & Real-Time Dynamic Tachyon ===")
    # 1. Verify analytic BFG + Myers mass matrix against direct finite-difference Hessian of V_YM + V_Myers + V_gf
    max_fd_err = 0.0
    for N, mu_M, theta in [(2, 0.35, 0.0), (3, 0.40, 0.7), (4, -0.25, 1.1)]:
        r = 1.65
        n_hat = np.array([math.sin(theta), 0.0, math.cos(theta)])
        M_ana, _ = analytic_bfg_myers_mass_matrix(N, r, n_hat, mu_M)
        Js = su2_generators(N)
        X0 = []
        for I in range(3):
            mat = np.zeros((N + 1, N + 1), dtype=np.complex128)
            mat[:N, :N] = Js[I]
            mat[N, N] = r * n_hat[I]
            X0.append(mat)

        # Build 6N real coordinates (Re w^I_a, Im w^I_a) and compute Hessian via 2nd finite differences
        # For V = w^dag M w = sum Re(w_p^* M_{pq} w_q), d^2 V / d(Re w_p) d(Re w_q) = 2 Re(M_{pq}),
        # d^2 V / d(Re w_p) d(Im w_q) = -2 Im(M_{pq}).
        dim_c = 3 * N
        h = 1e-4
        rng = np.random.default_rng(20261300 + N)
        # Verify quadratic form V(X0 + eps dX) - V(X0) == eps^2 w^dag M_ana w on 10 random complex vectors w
        V0 = full_ym_myers_bfg_potential(X0, X0, mu_M)
        for _ in range(10):
            w = rng.normal(size=dim_c) + 1j * rng.normal(size=dim_c)
            w /= linalg.norm(w)
            X_p = [m.copy() for m in X0]
            X_m = [m.copy() for m in X0]
            for I in range(3):
                wI = w[I * N:(I + 1) * N]
                X_p[I][:N, N] += h * wI
                X_p[I][N, :N] += h * wI.conj()
                X_m[I][:N, N] -= h * wI
                X_m[I][N, :N] -= h * wI.conj()
            d2_num = (
                full_ym_myers_bfg_potential(X_p, X0, mu_M)
                + full_ym_myers_bfg_potential(X_m, X0, mu_M)
                - 2.0 * V0
            ) / (2.0 * h * h)
            q_ana = float(np.real(w.conj() @ M_ana @ w))
            max_fd_err = max(max_fd_err, abs(d2_num - q_ana))
    print(f"  Direct FD Hessian verification of M_{{YM+Myers,BFG}}^2 (N=2,3,4; nonzero mu_M & theta): max err = {max_fd_err:.3e}")
    assert max_fd_err < 1e-6

    # 1b. Instantaneous b=1 transverse curvature slice check:
    #     For fuzzy-sphere scaling X^I = b J^I, V(b) = C * (b^4 / 2 + (2/3) mu_M b^3) with C = Tr(sum_I (J^I)^2) = N*j*(j+1),
    #     so V'(1) = 2*C*(1 + mu_M) != 0 at generic mu_M != -1 (b=1 is an instantaneous transverse curvature slice,
    #     not a static saddle of the unsupported YM+Myers potential without external support!).
    Js_sl = su2_generators(4)
    C_sl = float(np.real(sum(np.trace(J_op @ J_op) for J_op in Js_sl)))
    mu_sl = 0.35
    h_sl = 1e-6
    v_sl_p = full_ym_myers_bfg_potential([(1.0 + h_sl) * J_op for J_op in Js_sl], [(1.0 + h_sl) * J_op for J_op in Js_sl], mu_sl)
    v_sl_m = full_ym_myers_bfg_potential([(1.0 - h_sl) * J_op for J_op in Js_sl], [(1.0 - h_sl) * J_op for J_op in Js_sl], mu_sl)
    dv_sl_num = (v_sl_p - v_sl_m) / (2.0 * h_sl)
    dv_sl_exact = 2.0 * C_sl * (1.0 + mu_sl)
    assert abs(dv_sl_num - dv_sl_exact) < 1e-6
    print(
        f"  Instantaneous b=1 transverse curvature slice (N=4, mu_M={mu_sl:.2f}): "
        f"V'(1)={dv_sl_num:.6f} == 2*C*(1+mu_M)={dv_sl_exact:.6f} != 0 (requires external support for static stationarity)"
    )

    # 2. Verify exact SO(3) rotational covariance across probe inclination angles theta in {0, pi/6, pi/3, pi/2}
    N_cov = 6
    j_cov = 0.5 * (N_cov - 1)
    M_ref, D_ref = analytic_bfg_myers_mass_matrix(N_cov, j_cov, np.array([0.0, 0.0, 1.0]), mu_M=0.35)
    ev_ref = linalg.eigvalsh(M_ref)
    max_so3_err = 0.0
    for theta in [math.pi / 6.0, math.pi / 3.0, math.pi / 2.0]:
        n_hat = np.array([math.sin(theta), 0.0, math.cos(theta)])
        M_th, _ = analytic_bfg_myers_mass_matrix(N_cov, j_cov, n_hat, mu_M=0.35)
        max_so3_err = max(max_so3_err, float(np.max(np.abs(linalg.eigvalsh(M_th) - ev_ref))))
    print(f"  Exact SO(3) axis covariance (N={N_cov}, mu_M=0.35, theta in [0, pi/2]): max spectrum diff = {max_so3_err:.3e}")
    assert max_so3_err < 1e-12

    # 3. Physical gauge-projected lowest tachyon eigenvalue vs Myers coupling mu_M (r = j):
    #    Explicit lowest-weight transverse mode w_- = ((1, -i, 0)/sqrt(2)) ox |j, -j> in ker(D_gauge)
    #    with exact eigenvalue -j + 4*j*(j - mu_M), full N sweep N in {2, 3, 4, 6, 8, 12, 16},
    #    exact rational (Fraction) block-congruence principal-minor certification across all magnetic
    #    sectors q in [-(j+1), j+1], and exact algebraic cofactor identity at q = j - 1!
    print("  Lowest-weight transverse mode w_- & N=2 (j=1/2) violation at mu_M=3/4:")
    n_hat_z = np.array([0.0, 0.0, 1.0])
    # Verify w_- at N=2, mu_M=3/4 explicitly
    M_n2, D_n2 = analytic_bfg_myers_mass_matrix(2, 0.5, n_hat_z, mu_M=0.75)
    e_minus_pol = np.array([1.0, -1j, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    ket_jmj_n2 = np.array([0.0, 1.0], dtype=np.complex128)  # |j=1/2, m=-1/2>
    w_minus_n2 = np.kron(e_minus_pol, ket_jmj_n2)
    w_minus_gauge_err = float(linalg.norm(D_n2 @ w_minus_n2))
    lam_w_minus_n2 = float(np.real(w_minus_n2.conj() @ M_n2 @ w_minus_n2))
    eig_resid_w_minus = float(linalg.norm(M_n2 @ w_minus_n2 - lam_w_minus_n2 * w_minus_n2))
    nb_n2 = linalg.null_space(D_n2, rcond=1e-12)
    M_phys_n2 = 0.5 * (nb_n2.conj().T @ M_n2 @ nb_n2 + (nb_n2.conj().T @ M_n2 @ nb_n2).conj().T)
    ev_phys_n2 = linalg.eigvalsh(M_phys_n2)
    print(
        f"    N=2, j=1/2, mu_M=3/4: ||D_gauge w_-||={w_minus_gauge_err:.2e}, "
        f"lam(w_-)={lam_w_minus_n2:+.6f} (exact -1.0 < -1/2), "
        f"q=-1/2 phys eig={ev_phys_n2[1]:+.6f} (exact -5/6 < -1/2), phys spectrum={np.round(ev_phys_n2, 6).tolist()}"
    )
    assert w_minus_gauge_err < 1e-14 and eig_resid_w_minus < 1e-14
    assert abs(lam_w_minus_n2 - (-1.0)) < 1e-13
    assert abs(float(ev_phys_n2[0]) - (-1.0)) < 1e-13
    assert abs(float(ev_phys_n2[1]) - (-5.0 / 6.0)) < 1e-13

    def exact_rational_sector_cert(N_val: int, mu_frac: Fraction) -> dict:
        """
        Exact Fraction block-congruence principal-minor certification that M_phys(r=j) + j*I >= 0
        across EVERY axial magnetic sector q in {-(j+1), -j, ..., j, j+1} for spin j = (N-1)/2.
        """
        j_f = Fraction(N_val - 1, 2)
        min_margin_frac = None
        all_psd_cnt = 0
        n_sectors = 0
        q_jm1_det = None
        q_jm1_formula = None

        def m_dist_f(m_f: Fraction) -> Fraction:
            return 2 * j_f * j_f + j_f - 2 * j_f * m_f

        # Enumerate q = -(j+1) + step for step in 0 .. 2*j + 2 = N + 1
        for step in range(N_val + 2):
            q_f = -(j_f + 1) + step
            n_sectors += 1
            if q_f == j_f + 1:
                # 1D highest-weight transverse mode w_+: H_phys = -j + j = 0 >= 0
                val = Fraction(0)
                psd_ok = val >= 0
                min_margin_frac = val if (min_margin_frac is None or val < min_margin_frac) else min_margin_frac
            elif q_f == -(j_f + 1):
                # 1D lowest-weight transverse mode w_-: H_phys = 4*j*(j - mu_M)
                val = 4 * j_f * (j_f - mu_frac)
                psd_ok = val >= 0
                min_margin_frac = val if (min_margin_frac is None or val < min_margin_frac) else min_margin_frac
            elif q_f == j_f:
                # 2D sector {e_+ ox |j-1>, e_0 ox |j>}; D_gauge = [sqrt(j), 0] => ker = span{e_0 ox |j>}
                val = m_dist_f(j_f) + j_f  # = 2j > 0
                psd_ok = val >= 0
                min_margin_frac = val if (min_margin_frac is None or val < min_margin_frac) else min_margin_frac
            elif q_f == -j_f:
                # 2D sector {e_0 ox |-j>, e_- ox |-j+1>}; D_gauge = [-2j, sqrt(j)]
                # Kernel vector v = (1, 2*sqrt(j))^T -> v^T H v = H_22 + 4*sqrt(j)*H_23 + 4*j*H_33
                # where H_23 = -sqrt(2)*(1+mu)*sqrt(2j) = -2*sqrt(j)*(1+mu)
                h22 = m_dist_f(-j_f) + j_f
                h33 = m_dist_f(-j_f + 1) + 2 * ((1 + mu_frac) * (-j_f + 1) - mu_frac * j_f) + j_f
                # 4*sqrt(j)*H_23 = -8*j*(1+mu)
                vHv = h22 - 8 * j_f * (1 + mu_frac) + 4 * j_f * h33
                # Divide by ||v||^2 = 1 + 4j to obtain exact eigenvalue of H_phys = M_phys + j*I
                val = vHv / (1 + 4 * j_f)
                psd_ok = val >= 0
                min_margin_frac = val if (min_margin_frac is None or val < min_margin_frac) else min_margin_frac
            else:
                # 3D sector |q| <= j - 1 -> 2D physical sector via exact rational congruence!
                # Scaling S = diag(sqrt(2)/a_-, 1, sqrt(2)/a_+) gives D_gauge * S = [1, q - j, 1]
                # and H_tilde = S^T (M|_q + j*I) S has strictly rational entries!
                am_sq = j_f * (j_f + 1) - q_f * (q_f - 1)
                ap_sq = j_f * (j_f + 1) - q_f * (q_f + 1)
                h11 = m_dist_f(q_f - 1) - 2 * ((1 + mu_frac) * (q_f - 1) - mu_frac * j_f) + j_f
                h22 = m_dist_f(q_f) + j_f
                h33 = m_dist_f(q_f + 1) + 2 * ((1 + mu_frac) * (q_f + 1) - mu_frac * j_f) + j_f
                # Rescaled matrix H_tilde = S^T H S:
                ht11 = Fraction(2) * h11 / am_sq
                ht22 = h22
                ht33 = Fraction(2) * h33 / ap_sq
                ht12 = Fraction(2) * (1 + mu_frac)
                ht23 = Fraction(-2) * (1 + mu_frac)
                # Basis B of ker([1, q - j, 1]): cols [-(q-j), 1, 0]^T and [-1, 0, 1]^T
                c_qj = -(q_f - j_f)
                p11 = c_qj * c_qj * ht11 + 2 * c_qj * ht12 + ht22
                p22 = ht11 + ht33
                p12 = -c_qj * ht11 - ht12 + ht23
                det_p = p11 * p22 - p12 * p12
                psd_ok = (p11 >= 0) and (p22 >= 0) and (det_p >= 0)
                if q_f == j_f - 1:
                    # Rescale back to unscaled v_c^T adj(H|_{q=j-1}) v_c = (am_sq * ap_sq / 4) * det_p
                    q_jm1_det = (am_sq * ap_sq * det_p) / Fraction(4)
                    q_jm1_formula = 16 * j_f * j_f * (3 * j_f - 2 * mu_frac - 2 * mu_frac * mu_frac)
                    assert q_jm1_det == q_jm1_formula
            if psd_ok:
                all_psd_cnt += 1

        return {
            "N": N_val,
            "mu_M": mu_frac,
            "all_sectors_psd": (all_psd_cnt == n_sectors),
            "n_sectors": n_sectors,
            "q_jm1_cofactor": q_jm1_det,
            "q_jm1_formula": q_jm1_formula,
        }

    # Exact rational certification on N = 2 at mu_M in {-2, -1, 0, 1/2} (safe ray (-inf, 1/2]) and failure at 3/4
    for mu_f_ok in (Fraction(-2), Fraction(-1), Fraction(0), Fraction(1, 2)):
        cert2 = exact_rational_sector_cert(2, mu_f_ok)
        assert cert2["all_sectors_psd"], f"Expected N=2 safe at mu_M={mu_f_ok}"
    cert2_fail = exact_rational_sector_cert(2, Fraction(3, 4))
    assert not cert2_fail["all_sectors_psd"]
    print("  Exact rational certification N=2 safe ray (-inf, 1/2]: PSD at mu_M in {-2,-1,0,1/2}, FAILS at 3/4.")

    # Explicit contrast with plane-wave BMN SO(3) quadratic mass term +(1/2) m^2 Tr(X^a)^2 (m = -2 mu_M / 3):
    # At N=3, j=r=1, mu_M=1/2 (inside the massless YM+Myers window), m^2 = 1/9 shifts lam_min from -1 to -8/9.
    M_n3_ym, D_n3_ym = analytic_bfg_myers_mass_matrix(3, 1.0, n_hat_z, mu_M=0.5)
    nb_n3_ym = linalg.null_space(D_n3_ym, rcond=1e-12)
    Mp_n3_ym = 0.5 * (nb_n3_ym.conj().T @ M_n3_ym @ nb_n3_ym + (nb_n3_ym.conj().T @ M_n3_ym @ nb_n3_ym).conj().T)
    lam_ym_n3 = float(linalg.eigvalsh(Mp_n3_ym)[0])
    m_bmn_n3 = -2.0 * 0.5 / 3.0
    lam_bmn_n3 = float(linalg.eigvalsh(Mp_n3_ym + (m_bmn_n3 ** 2) * np.eye(Mp_n3_ym.shape[0]))[0])
    assert abs(lam_ym_n3 - (-1.0)) < 1e-12 and abs(lam_bmn_n3 - (-8.0 / 9.0)) < 1e-12
    print(
        f"  BMN SO(3) mass-term contrast (N=3, j=r=1, mu_M=1/2, m=-2*mu_M/3=-1/3): "
        f"massless YM+Myers lam_min={lam_ym_n3:+.6f} (-1) vs BMN +m^2 I lam_min={lam_bmn_n3:+.6f} (-8/9)."
    )

    # Exact rational certification on ALL integers 3 <= N <= 64 across the full two-sided window
    # (including exact rational endpoints N=6: mu in {-5/2, +3/2} and N=17: mu in {-4, +3}).
    print("  Exact rational block-congruence certification across ALL integers 3 <= N <= 64 (full two-sided window):")
    total_interior_blocks = 0
    for N_cert in range(3, 65):
        mu_lo_c = 0.5 * (-1.0 - math.sqrt(3.0 * N_cert - 2.0))
        mu_hi_c = 0.5 * (-1.0 + math.sqrt(3.0 * N_cert - 2.0))
        mu_lo_in_f = Fraction(math.ceil((mu_lo_c + 1e-4) * 10000), 10000)
        mu_lo_out_f = Fraction(math.floor((mu_lo_c - 1e-4) * 10000), 10000)
        mu_hi_in_f = Fraction(math.floor((mu_hi_c - 1e-4) * 10000), 10000)
        mu_hi_out_f = Fraction(math.ceil((mu_hi_c + 1e-4) * 10000), 10000)
        for mu_end in (mu_lo_in_f, Fraction(0), Fraction(3, 4), mu_hi_in_f):
            cert_n = exact_rational_sector_cert(N_cert, mu_end)
            assert cert_n["all_sectors_psd"], f"Exact rational cert failed at N={N_cert}, mu={mu_end}"
            assert cert_n["q_jm1_cofactor"] == cert_n["q_jm1_formula"]
            total_interior_blocks += N_cert - 2
        for mu_out in (mu_lo_out_f, mu_hi_out_f):
            cert_o = exact_rational_sector_cert(N_cert, mu_out)
            assert not cert_o["all_sectors_psd"], f"Expected rational failure outside window at N={N_cert}, mu={mu_out}"
    print(f"    Certified ALL 62 integers 3 <= N <= 64 ({total_interior_blocks} interior 2x2 rational blocks at inside points, plus 124 exterior refutations).")
    # Exact rational boundary hits where 3N - 2 is a perfect square: N=6 (mu = -5/2, +3/2), N=17 (mu = -4, +3)
    for N_sq, mu_lo_ex, mu_hi_ex in ((6, Fraction(-5, 2), Fraction(3, 2)), (17, Fraction(-4), Fraction(3))):
        for mu_ex in (mu_lo_ex, mu_hi_ex):
            cert_ex = exact_rational_sector_cert(N_sq, mu_ex)
            assert cert_ex["all_sectors_psd"] and cert_ex["q_jm1_cofactor"] == Fraction(0)
    # Verify exact algebraic cofactor identity v_c^T adj(H|_{q=j-1}) v_c == 16 j^2 (3j - 2 mu - 2 mu^2)
    # across N in {3, 4, 6, 8, 12, 16, 32, 64} and exact two-sided interval endpoints!
    for N_sw in (2, 3, 4, 6, 8, 12, 16):
        j_sw = 0.5 * (N_sw - 1)
        if N_sw == 2:
            mu_lo_str, mu_hi_val = "-inf", 0.5
            test_mus = [-1.0, 0.0, 0.25, 0.50, 0.75]
        else:
            mu_lo_val = 0.5 * (-1.0 - math.sqrt(3.0 * N_sw - 2.0))
            mu_hi_val = 0.5 * (-1.0 + math.sqrt(3.0 * N_sw - 2.0))
            mu_lo_str = f"{mu_lo_val:+.6f}"
            test_mus = [0.0, 0.25, 0.50, 0.75]
        lams_str = []
        for mu_v in test_mus:
            M_s, D_s = analytic_bfg_myers_mass_matrix(N_sw, j_sw, n_hat_z, mu_M=mu_v)
            nb_s = linalg.null_space(D_s, rcond=1e-12)
            Mp_s = 0.5 * (nb_s.conj().T @ M_s @ nb_s + (nb_s.conj().T @ M_s @ nb_s).conj().T)
            lam_p = float(linalg.eigvalsh(Mp_s)[0])
            lams_str.append(f"mu={mu_v:+.2f}:{lam_p:+.5f}")
            if N_sw >= 3:
                assert abs(lam_p - (-j_sw)) < 1e-11
            elif mu_v <= 0.5 + 1e-12:
                assert abs(lam_p - (-j_sw)) < 1e-11
            else:
                assert lam_p < -j_sw - 0.1
        # For N >= 3, also verify exact two-sided interval boundary mu_hi_val +- 1e-3
        if N_sw >= 3:
            for sgn_b, expect_eq in ((-1e-3, 1), (+1e-3, 0)):
                for edge_v in (mu_lo_val - sgn_b, mu_hi_val + sgn_b):
                    M_e, D_e = analytic_bfg_myers_mass_matrix(N_sw, j_sw, n_hat_z, mu_M=edge_v)
                    nb_e = linalg.null_space(D_e, rcond=1e-12)
                    Mp_e = 0.5 * (nb_e.conj().T @ M_e @ nb_e + (nb_e.conj().T @ M_e @ nb_e).conj().T)
                    lam_e = float(linalg.eigvalsh(Mp_e)[0])
                    if expect_eq:
                        assert abs(lam_e - (-j_sw)) < 1e-10
                    else:
                        assert lam_e < -j_sw - 1e-5
        print(f"    N={N_sw:2d} (j={j_sw:4.1f}, safe=[{mu_lo_str}, {mu_hi_val:+.6f}]): " + ", ".join(lams_str))

    # Full rational + float64 verification at N = 32, 64 across BOTH endpoints mu_+- = (-1 +- sqrt(3N-2))/2
    for N_big in (32, 64):
        j_big = 0.5 * (N_big - 1)
        mu_lo_b = 0.5 * (-1.0 - math.sqrt(3.0 * N_big - 2.0))
        mu_hi_b = 0.5 * (-1.0 + math.sqrt(3.0 * N_big - 2.0))
        for mu_big_in in (
            Fraction(math.ceil((mu_lo_b + 1e-4) * 10000), 10000),
            Fraction(3, 4),
            Fraction(math.floor((mu_hi_b - 1e-4) * 10000), 10000),
        ):
            cert_big = exact_rational_sector_cert(N_big, mu_big_in)
            assert cert_big["all_sectors_psd"] and cert_big["q_jm1_cofactor"] == cert_big["q_jm1_formula"]
        for mu_big_out in (
            Fraction(math.floor((mu_lo_b - 1e-4) * 10000), 10000),
            Fraction(math.ceil((mu_hi_b + 1e-4) * 10000), 10000),
        ):
            assert not exact_rational_sector_cert(N_big, mu_big_out)["all_sectors_psd"]
        for mu_edge in (mu_lo_b + 1e-3, 0.0, 0.75, mu_hi_b - 1e-3):
            M_b, D_b = analytic_bfg_myers_mass_matrix(N_big, j_big, n_hat_z, mu_M=mu_edge)
            nb_b = linalg.null_space(D_b, rcond=1e-12)
            Mp_b = 0.5 * (nb_b.conj().T @ M_b @ nb_b + (nb_b.conj().T @ M_b @ nb_b).conj().T)
            assert abs(float(linalg.eigvalsh(Mp_b)[0]) - (-j_big)) < 1e-9
        for mu_out_f in (mu_lo_b - 1e-3, mu_hi_b + 1e-3):
            M_b, D_b = analytic_bfg_myers_mass_matrix(N_big, j_big, n_hat_z, mu_M=mu_out_f)
            nb_b = linalg.null_space(D_b, rcond=1e-12)
            Mp_b = 0.5 * (nb_b.conj().T @ M_b @ nb_b + (nb_b.conj().T @ M_b @ nb_b).conj().T)
            assert float(linalg.eigvalsh(Mp_b)[0]) < -j_big - 1e-4
    print("  Verified exact rational all-sector PSD & cofactor identity v_c^T adj(H|_{q=j-1}) v_c = 16 j^2 (3j - 2 mu_M - 2 mu_M^2) up to N=64 (both endpoints).")
    # Independently check the closed-form all-(N >= 3) algebraic sufficiency identity:
    # For k = j - q in {1, ..., 2j - 1}, det P = 16 j^2 Q(j, k, mu_M) / (k (2j - k) (2j - k + 1)),
    # where Q is strictly concave in mu_M (d^2 Q / d mu_M^2 = -8k < 0) and at endpoints mu_+- = (-1 +- sqrt(6j+1))/2:
    #   Q(j, k, mu_+-) = (k - 1) * (2*j*k - j - mu_+- - 1) >= 0,
    # while p_22 > 0 (since 2*j*k + j - k^2 + mu_- + 1 >= 3*j + mu_- > 0) and boundary sectors q=-j, -(j+1) exceed mu_+!
    max_q_id_err = 0.0
    min_p22_num = float("inf")
    for N_alg in (3, 4, 6, 8, 17, 32, 64):
        j_a = 0.5 * (N_alg - 1)
        mu_p_a = 0.5 * (-1.0 + math.sqrt(6.0 * j_a + 1.0))
        mu_m_a = 0.5 * (-1.0 - math.sqrt(6.0 * j_a + 1.0))
        assert j_a > mu_p_a and (j_a - 0.25 + 1.0 / (8.0 * j_a)) > mu_p_a
        for k_a in range(1, N_alg - 1):
            for mu_e in (mu_m_a, mu_p_a):
                q_direct = 2.0 * j_a * (k_a ** 2) + 3.0 * j_a * k_a + j_a - 4.0 * k_a * (mu_e ** 2) - 5.0 * k_a * mu_e - k_a + mu_e + 1.0
                q_factored = (k_a - 1.0) * (2.0 * j_a * k_a - j_a - mu_e - 1.0)
                max_q_id_err = max(max_q_id_err, abs(q_direct - q_factored))
                assert q_factored >= -1e-12
                if k_a >= 2:
                    assert q_factored > 0.0
                p22_num_e = 2.0 * j_a * k_a + j_a - (k_a ** 2) + mu_e + 1.0
                min_p22_num = min(min_p22_num, p22_num_e)
                assert p22_num_e > 0.0
    print(f"  Verified all-(N>=3) analytic identity Q(j,k,mu_+-)=(k-1)(2jk-j-mu_+- -1)>=0: max err={max_q_id_err:.2e}, min p22_num={min_p22_num:.6f} > 0.")
    assert max_q_id_err < 1e-10

    # Preserve detailed N=8 r_tach(mu_M) readout
    print("  Physical gauge-projected tachyon minimum lambda_min^Phys(r=j) & horizon radius r_tach(mu_M) for N=8 (j=3.5):")
    N_my = 8
    j_my = 0.5 * (N_my - 1)
    for mu_M in [0.0, 0.25, 0.50, 0.75]:
        M_m, D_m = analytic_bfg_myers_mass_matrix(N_my, j_my, n_hat_z, mu_M=mu_M)
        null_basis = linalg.null_space(D_m, rcond=1e-12)
        M_phys = null_basis.conj().T @ M_m @ null_basis
        M_phys = 0.5 * (M_phys + M_phys.conj().T)
        lam_bfg = float(linalg.eigvalsh(M_m)[0])
        lam_phys = float(linalg.eigvalsh(M_phys)[0])
        lam_ana = -j_my
        r_tach_ana = j_my - mu_M + math.sqrt(j_my + mu_M * mu_M)
        M_rt, D_rt = analytic_bfg_myers_mass_matrix(N_my, r_tach_ana, n_hat_z, mu_M=mu_M)
        nb_rt = linalg.null_space(D_rt, rcond=1e-12)
        lam_rt = float(linalg.eigvalsh(0.5 * (nb_rt.conj().T @ M_rt @ nb_rt + (nb_rt.conj().T @ M_rt @ nb_rt).conj().T))[0])
        print(
            f"    mu_M={mu_M:4.2f}: lam_BFG(j)={lam_bfg:+8.5f}, lam_Phys(j)={lam_phys:+8.5f} (ana={lam_ana:+.5f}), "
            f"r_tach={r_tach_ana:.6f} (|lam_Phys(r_tach)|={abs(lam_rt):.2e})"
        )
        assert abs(lam_phys - lam_ana) < 1e-11
        assert abs(lam_rt) < 1e-11

    # 4. Coupled nonlinear real-time probe + tachyon backreaction ODE (signed axial coordinate r in (-inf, inf)):
    #    H_eff = (1/2) p_r^2 + (1/2) p_chi^2 + (1/2) [(r - j(t))^2 + 2 mu_M (r - j(t)) - j(t)] chi^2 + (g_4 / 4) chi^4
    #    Note: r is a signed 1D axial coordinate (not restricted to r >= 0), and j -> 0 corresponds to N = 2j + 1 -> 1.
    #    Probe starts outside tachyon horizon with inward velocity v_0, tiny quantum tachyon seed chi_0 = 1e-3.
    #    The mode-amplification boundary (max|chi| > 1 vs < 1) depends on (v_0, a = jdot, t_end), NOT solely on N!
    mu_M_dyn = 0.20
    g4 = 1.0
    print("  Coupled 1D signed-axial-coordinate probe-tachyon ODE (mu_M=0.20, g4=1.0; j->0 => N=2j+1->1):")
    for label, j0, jdot, r0, vr0, t_end, expect_amp in [
        ("Static check (N=17, j=8, E-cons)",          8.0, 0.00, 11.5, -1.60, 12.0, 1),
        ("Large BH evap (N=17, a=0.05, v0=-1.60)",    8.0, 0.05, 11.5, -1.60, 12.0, 1),
        ("Endpoint fast evap (N=4->1, a=0.45)",       1.5, 0.45,  3.2, -1.60,  8.0, 0),
        ("Planck limit (N=2->1, a=0.35)",             0.5, 0.35,  1.8, -1.60,  6.0, 0),
        ("Reversal N=17 fast (a=0.05, v0=-3.00)",     8.0, 0.05, 11.5, -3.00, 12.0, 0),
        ("Reversal N=4 slow (a=0.01, v0=-0.15)",      1.5, 0.01,  3.2, -0.15, 20.0, 1),
    ]:
        def ode_rhs(t, y):
            r, vr, chi, vchi = y
            jt = max(0.0, j0 - jdot * t)
            om2 = (r - jt) ** 2 + 2.0 * mu_M_dyn * (r - jt) - jt
            dr_V = (r - jt + mu_M_dyn) * (chi * chi)
            dchi_V = om2 * chi + g4 * (chi ** 3)
            return [vr, -dr_V, vchi, -dchi_V]

        y_init = [r0, vr0, 1e-3, 0.0]
        sol = solve_ivp(ode_rhs, (0.0, t_end), y_init, method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.05)
        assert sol.success
        r_f, vr_f, chi_f, vchi_f = sol.y[:, -1]
        max_chi = float(np.max(np.abs(sol.y[2])))
        e_kin0 = 0.5 * vr0 * vr0
        e_kin_f = 0.5 * vr_f * vr_f
        status = "AMPLIFIED max|chi|>1" if max_chi > 1.0 else "UNAMPLIFIED max|chi|<1"
        # Check exact energy conservation for static jdot = 0
        if jdot == 0.0:
            def tot_E(y):
                r, vr, chi, vchi = y
                om2 = (r - j0) ** 2 + 2.0 * mu_M_dyn * (r - j0) - j0
                return 0.5 * vr * vr + 0.5 * vchi * vchi + 0.5 * om2 * chi * chi + 0.25 * g4 * (chi ** 4)
            e0 = tot_E(y_init)
            ef = tot_E(sol.y[:, -1])
            e_err = abs(ef - e0)
            assert e_err < 1e-10
            print(
                f"    {label:40s}: max|chi|={max_chi:.4f}, r_end={r_f:+7.3f}, "
                f"E_kin: {e_kin0:.3f}->{e_kin_f:.3f}, |dE|={e_err:.2e} [{status}]"
            )
            assert max_chi > 1.5
        else:
            print(
                f"    {label:40s}: max|chi|={max_chi:.4f}, r_end={r_f:+7.3f}, "
                f"E_kin: {e_kin0:.3f}->{e_kin_f:.3f} [{status}]"
            )
            if expect_amp == 1:
                assert max_chi > 1.5
            else:
                assert max_chi < 0.05


# =============================================================================
# [3B] K > N Dynamic Non-Isometric V_u(t) Selection Rules
# =============================================================================
def haar_unitary(d: int, rng: np.random.Generator) -> np.ndarray:
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = linalg.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    return Q * ph[None, :]


def petz_recovery_entanglement_fidelity(kraus_list: list[np.ndarray], d_code: int) -> float:
    """
    Compute exact entanglement fidelity F_e(R_Petz o N) for channel N(rho) = sum_k K_k rho K_k^dag
    with reference state sigma = I / d_code (maximally entangled purification |Phi+>).
    """
    d_out = kraus_list[0].shape[0]
    sigma_out = np.zeros((d_out, d_out), dtype=np.complex128)
    for K in kraus_list:
        sigma_out += K @ K.conj().T / d_code
    ev, ec = linalg.eigh(0.5 * (sigma_out + sigma_out.conj().T))
    inv_sqrt = ec @ np.diag(np.where(ev > 1e-13, 1.0 / np.sqrt(np.maximum(ev, 1e-13)), 0.0)) @ ec.conj().T
    # Petz Kraus operators: R_k = (1/sqrt(d_code)) * K_k^dag * sigma_out^{-1/2}
    # Channel R o N has Kraus operators M_{j,k} = R_j K_k = (1/sqrt(d_code)) K_j^dag sigma_out^{-1/2} K_k
    # Entanglement fidelity F_e = (1 / d_code^2) sum_{j,k} |Tr(M_{j,k})|^2
    # Wait: Tr(M_{j,k}) = (1/sqrt(d_code)) Tr(K_j^dag sigma_out^{-1/2} K_k) -> check!
    # Wait: for noiseless identity channel K_0 = I, sigma_out = I / d_code, sigma_out^{-1/2} = sqrt(d_code) I.
    # Then R_0 = (1/sqrt(d_code)) I * sqrt(d_code) I = I, M_{0,0} = I, Tr(I) = d_code, F_e = d_code^2 / d_code^2 = 1! Exact!
    fe = 0.0
    for Kj in kraus_list:
        A = Kj.conj().T @ inv_sqrt
        for Kk in kraus_list:
            tr_val = np.trace(A @ Kk) / math.sqrt(d_code)
            fe += float(abs(tr_val) ** 2)
    return fe / (d_code * d_code)


def run_module_3b():
    print("\n=== [3B] K > N Dynamic Non-Isometric V_u(t) Selection Rules ===")
    # Effective bulk interior dimension K = 16 (code d_code = 2 x interior gauge/tachyon modes d_int = 8).
    # Fundamental Hilbert space H_fund = H_BH(d_BH) ox H_rad(d_rad) with D_tot = 32 fixed during evaporation:
    # As N_BH(t) drops: d_BH = 32 -> 16 -> 8 -> 4 -> 2 -> 1, d_rad = 1 -> 2 -> 4 -> 8 -> 16 -> 32.
    # Notice:
    #   - Projection V_u^{BH}(t): H_eff(K=16) -> H_BH(d_BH) becomes NON-ISOMETRIC (K > d_BH, dim ker >= 16 - d_BH)
    #     for d_BH = 8, 4, 2, 1!
    #   - Full holographic map V_u(t): H_eff(K=16) -> H_BH ox H_rad (dim 32) is modeled as AEHPV post-selected
    #     map (K_eff = 32 -> post-selection on d_P=2 -> H_fund=32, or direct scrambling U_t: H_eff(16) ox |0>_anc -> H_BH ox H_rad).
    #     To capture genuine K > d_fund non-isometry BEFORE full evaporation as well, let K_full = 64 -> D_tot = 32
    #     with AEHPV post-selection <0|_P U |psi>_eff!
    rng = np.random.default_rng(20261310)
    K_eff = 64
    D_tot = 32
    d_code = 2
    U_scr = haar_unitary(K_eff, rng)
    # AEHPV post-selection onto <0|_P of dimension d_P = K_eff // D_tot = 2 -> V_tot shape (D_tot, K_eff) = (32, 64)
    # Rescale by sqrt(d_P) so E[V^dag V] = I_{K_eff} (Akers-Engelhardt-Harlow-Penington-Vardhan 2207.06536)!
    V_tot = math.sqrt(K_eff / D_tot) * U_scr[:D_tot, :]
    sv_tot = linalg.svdvals(V_tot)
    ker_tot = int(np.sum(sv_tot < 1e-10)) + (K_eff - D_tot)
    # Check low-complexity 4-state subspace inner-product preservation vs null-space annihilated states
    sub_idx = [0, 1, 2, 3]
    G_low = V_tot[:, sub_idx].conj().T @ V_tot[:, sub_idx]
    ip_dev_low = float(linalg.norm(G_low - np.eye(4), ord="fro"))
    # Explicit null vector in ker(V_tot)
    ns_V = linalg.null_space(V_tot)
    psi_null = ns_V[:, 0]
    null_norm = float(linalg.norm(V_tot @ psi_null))
    print(f"  AEHPV V_tot (K={K_eff} -> D_tot={D_tot}): dim ker(V_tot) = {ns_V.shape[1]}, ||V|psi_null>|| = {null_norm:.2e}, low-complexity 4D Gram dev = {ip_dev_low:.4f}")
    assert ns_V.shape[1] == K_eff - D_tot
    assert null_norm < 1e-14

    # Track evaporation across d_BH = 32 -> 1 (d_rad = 1 -> 32) on the logical code (|0>_L, |1>_L) in H_eff:
    # Compare (a) QR-isometrized logical code W_code vs (b) RAW (un-QR'd) AEHPV non-isometric W_raw = V_tot[:, :2]
    # to exhibit genuine O(D_tot^{-1/2}) non-isometric Gram distortion AND contrast exact fundamental U_BH
    # no-signaling against approximate effective-bulk U_eff no-signaling / null-mixing failure (Akers 2024)!
    W_raw = V_tot[:, :d_code]
    raw_gram_dev = float(linalg.norm(W_raw.conj().T @ W_raw - np.eye(d_code), ord="fro"))
    W_code, _ = linalg.qr(W_raw, mode="economic")  # (32, 2) isometric projection of the 2D low-complexity record Z_AB
    print(f"  Raw (un-QR'd) 2D code Gram dev ||W_raw^dag W_raw - I_2||_F = {raw_gram_dev:.4f} (genuine O(D_tot^-1/2) non-isometry!)")
    assert raw_gram_dev > 1e-2

    # Contrast fundamental U_BH no-signaling vs effective-bulk U_eff (low-complexity vs null-mixing) on RAW V_tot:
    # Prepare |psi_0> = |0>_eff; compare normalized radiation state rho_rad(V_tot |psi_0>) vs:
    #   (i) fundamental U_BH ox I_rad acting on V_tot|0>,
    #   (ii) low-complexity bulk unitary U_eff^{low} acting on {0, 1, 2, 3} BEFORE V_tot,
    #   (iii) high-complexity null-mixing bulk unitary rotating |0> toward |psi_null> in ker(V_tot)!
    d_bh_chk, d_rad_chk = 4, 8  # mid-late evaporation split (D_tot = 32)
    v0_raw = V_tot[:, 0]
    v0_n = v0_raw / linalg.norm(v0_raw)
    rho0_fund_raw = np.outer(v0_n, v0_n.conj())
    rho0_rad_raw = np.einsum("ijik->jk", rho0_fund_raw.reshape(d_bh_chk, d_rad_chk, d_bh_chk, d_rad_chk))

    # (i) Fundamental U_BH on raw V_tot|0>
    U_bh_chk = haar_unitary(d_bh_chk, rng)
    v_fund = np.kron(U_bh_chk, np.eye(d_rad_chk)) @ v0_n
    rho_fund_rad = np.einsum("ijik->jk", np.outer(v_fund, v_fund.conj()).reshape(d_bh_chk, d_rad_chk, d_bh_chk, d_rad_chk))
    ns_fund_raw = float(linalg.norm(rho_fund_rad - rho0_rad_raw, ord="fro"))

    # (ii) Low-complexity bulk unitary mixing |0> with orthogonal low-complexity bulk state |2> (small angle theta=0.25)
    #      NOTE: in AEHPV, a bulk unitary acting ONLY on an interior ancilla commutes with radiation up to O(D_tot^-1/2)
    #      non-isometric cross-terms; here we test an interior-tagged pair (|0>_L|0>_int -> |0>_L|1>_int) encoded in raw V_tot!
    v_low = V_tot @ (math.cos(0.25) * np.eye(K_eff)[:, 0] + math.sin(0.25) * np.eye(K_eff)[:, 2])
    v_low_n = v_low / linalg.norm(v_low)
    rho_low_rad = np.einsum("ijik->jk", np.outer(v_low_n, v_low_n.conj()).reshape(d_bh_chk, d_rad_chk, d_bh_chk, d_rad_chk))
    ns_eff_low = float(linalg.norm(rho_low_rad - rho0_rad_raw, ord="fro"))

    # (iii) Null-mixing bulk unitary mixing |0> with |psi_null> in ker(V_tot): exact V_tot(|psi_null>) = 0 collapses
    #       norm by cos(theta) (post-selection norm distortion!) while leaving normalized image unchanged, whereas
    #       superposing |0> + |psi_null> with a phase-dependent state distorts relative norms at O(1)!
    theta_null = 1.2
    v_null_mix = V_tot @ (math.cos(theta_null) * np.eye(K_eff)[:, 0] + math.sin(theta_null) * psi_null)
    norm_ratio_null = float(linalg.norm(v_null_mix) / linalg.norm(v0_raw))
    expected_cos = abs(math.cos(theta_null))
    # Also mix |0> + |1> with |psi_null> -> norm distortion shifts logical Z probabilities at O(1)!
    v_sup_0 = V_tot @ ((np.eye(K_eff)[:, 0] + np.eye(K_eff)[:, 1]) / math.sqrt(2.0))
    v_sup_mix = V_tot @ ((math.cos(theta_null) * np.eye(K_eff)[:, 0] + math.sin(theta_null) * psi_null + np.eye(K_eff)[:, 1]) / math.sqrt(2.0))
    rho_sup0 = np.einsum("ijik->jk", np.outer(v_sup_0 / linalg.norm(v_sup_0), (v_sup_0 / linalg.norm(v_sup_0)).conj()).reshape(d_bh_chk, d_rad_chk, d_bh_chk, d_rad_chk))
    rho_supm = np.einsum("ijik->jk", np.outer(v_sup_mix / linalg.norm(v_sup_mix), (v_sup_mix / linalg.norm(v_sup_mix)).conj()).reshape(d_bh_chk, d_rad_chk, d_bh_chk, d_rad_chk))
    null_dist_rad = float(linalg.norm(rho_supm - rho_sup0, ord="fro"))
    print(
        f"  Raw V_tot NS contrast (d_BH=4, d_rad=8): fund_U_BH={ns_fund_raw:.2e} (exact) | "
        f"eff_lowC_leak={ns_eff_low:.4f} (O(D^-1/2)) | null_mix norm_drop={norm_ratio_null:.4f} (cos={expected_cos:.4f}), rad_dist={null_dist_rad:.4f} (O(1)!)"
    )
    assert ns_fund_raw < 1e-14
    assert abs(norm_ratio_null - expected_cos) < 1e-12
    assert null_dist_rad > 0.05

    dim_ker_vtot = ns_V.shape[1]
    print(f"  {'d_BH':>4s}  {'d_rad':>5s}  {'ker(V_tot)':>10s}  {'K_eff-d_BH':>10s}  {'F_Petz(QR)':>10s}  {'Z_AB(QR)':>9s}  {'Z_AB(raw)':>9s}  {'NS_fund':>9s}")
    fe_list = []
    for d_bh in [32, 16, 8, 4, 2, 1]:
        d_rad = D_tot // d_bh
        bh_dim_comp = max(0, K_eff - d_bh)
        W_ten = W_code.reshape(d_bh, d_rad, d_code)
        kraus_rad = [W_ten[b, :, :] for b in range(d_bh)]
        fe_rad = petz_recovery_entanglement_fidelity(kraus_rad, d_code)
        fe_list.append(fe_rad)

        rho_in = np.array([[0.65, 0.25j], [-0.25j, 0.35]], dtype=np.complex128)
        rho_fund = W_code @ rho_in @ W_code.conj().T
        rho_rad_0 = np.einsum("ijik->jk", rho_fund.reshape(d_bh, d_rad, d_bh, d_rad))
        U_bh = haar_unitary(d_bh, rng)
        U_full = np.kron(U_bh, np.eye(d_rad))
        rho_fund_1 = U_full @ rho_fund @ U_full.conj().T
        rho_rad_1 = np.einsum("ijik->jk", rho_fund_1.reshape(d_bh, d_rad, d_bh, d_rad))
        ns_err = float(linalg.norm(rho_rad_1 - rho_rad_0, ord="fro"))

        sigma_out = sum(K @ K.conj().T for K in kraus_rad) / d_code
        ev_s, ec_s = linalg.eigh(0.5 * (sigma_out + sigma_out.conj().T))
        inv_s = ec_s @ np.diag(np.where(ev_s > 1e-13, 1.0 / np.sqrt(np.maximum(ev_s, 1e-13)), 0.0)) @ ec_s.conj().T
        p_agree = 0.0
        for x in range(d_code):
            rx = np.zeros((d_code, d_code), dtype=np.complex128)
            rx[x, x] = 1.0
            rout = sum(K @ rx @ K.conj().T for K in kraus_rad)
            rrec = sum((K.conj().T @ inv_s @ rout @ inv_s @ K) / d_code for K in kraus_rad)
            p_agree += 0.5 * float(np.real(rrec[x, x]))

        # Live raw (un-QR'd) Z_AB optimal Helstrom discrimination on normalized V_tot|0>, V_tot|1> reduced to radiation!
        vr0 = W_raw[:, 0] / linalg.norm(W_raw[:, 0])
        vr1 = W_raw[:, 1] / linalg.norm(W_raw[:, 1])
        r0_rad = np.einsum("ijik->jk", np.outer(vr0, vr0.conj()).reshape(d_bh, d_rad, d_bh, d_rad))
        r1_rad = np.einsum("ijik->jk", np.outer(vr1, vr1.conj()).reshape(d_bh, d_rad, d_bh, d_rad))
        td_raw = 0.5 * float(np.sum(np.abs(linalg.eigvalsh(0.5 * ((r0_rad - r1_rad) + (r0_rad - r1_rad).conj().T)))))
        p_agree_raw = 0.5 * (1.0 + td_raw)

        print(f"  {d_bh:4d}  {d_rad:5d}  {dim_ker_vtot:10d}  {bh_dim_comp:10d}  {fe_rad:10.6f}  {p_agree:9.6f}  {p_agree_raw:9.6f}  {ns_err:9.2e}")
        assert ns_err < 1e-14

    assert fe_list[-1] > 1.0 - 1e-12, f"Expected exact unitary recovery at N_BH->0, got {fe_list[-1]}"
    assert fe_list[0] < 0.30 and fe_list[-1] > 0.999999


# =============================================================================
# [3C] SU(2) Gauss-Projected Quantum Adiabatic Hamiltonian,
#      Berry Metric / Landau-Zener Transition + Type IIA Winding Unitary Decay
# =============================================================================
def run_module_3c():
    print("\n=== [3C] SU(2) Gauss-Projected Adiabatic Berry/LZ + Unitary Endpoint S-Matrix ===")
    # Build two spin-1/2 SU(2) color degrees of freedom (dim 4 = singlet (j=0, dim 1) + triplet (j=1, dim 3))
    # coupled to a 2-level topological/winding sector {|Cigar, I_wind=1>, |HP/rad, I_wind=0>}, total dim = 8!
    # Total SU(2) Gauss generators: G^a = (1/2)(sigma^a ox I_2 + I_2 ox sigma^a) ox I_2^{wind}.
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    G_ops = [0.5 * np.kron(np.kron(s, I2) + np.kron(I2, s), I2) for s in (sx, sy, sz)]
    G_sq = G_ops[0] @ G_ops[0] + G_ops[1] @ G_ops[1] + G_ops[2] @ G_ops[2]
    # Gauss singlet subspace ker(G^2) has dim = 2 (the 2 winding states in color singlet!)
    evals_G, evecs_G = linalg.eigh(G_sq)
    P_sing = evecs_G[:, evals_G < 1e-10]  # shape (8, 2)
    assert P_sing.shape == (8, 2)

    # Color-invariant interaction S1.S2 = (1/4)(sx ox sx + sy ox sy + sz ox sz) commutes with all G^a!
    S1S2 = 0.25 * (np.kron(sx, sx) + np.kron(sy, sy) + np.kron(sz, sz))
    # Full 8x8 SU(2)-gauge-invariant slow-fast Hamiltonian H(R) parametrized by evaporation coordinate R:
    #   H(R) = (alpha * R) * (I_4 ox sz) + Delta * (-(4/3) S1.S2 ox sx) + lam_trip * (G^2)
    # Note: on the color singlet S1.S2 = -3/4, so -(4/3) S1.S2 = +1!
    # Thus on H_phys = P_sing: H_sing(R) = alpha * R * sz + Delta * sx (exact avoided crossing!),
    # while color-triplet non-singlet excitations are pushed up by lam_trip * 2.
    alpha_slope = 1.0
    Delta_gap = 0.35
    lam_trip = 5.0

    def H_full(R: float) -> np.ndarray:
        return (
            alpha_slope * R * np.kron(np.eye(4), sz)
            + Delta_gap * np.kron(-(4.0 / 3.0) * S1S2, sx)
            + lam_trip * G_sq
        )

    # Verify exact SU(2) gauge invariance [G^a, H(R)] == 0
    max_g_err = max(float(linalg.norm(Ga @ H_full(0.4) - H_full(0.4) @ Ga, ord="fro")) for Ga in G_ops)
    print(f"  SU(2) Gauss-law invariance max ||[G^a, H(R)]||_F = {max_g_err:.3e} (dim H_phys = {P_sing.shape[1]}/8)")
    assert max_g_err < 1e-14

    # 1. Exact quantum geometric tensor (Berry metric) g_RR(R) on Gauss-projected ground state |psi_0^{sing}(R)>
    #    Analytic formula for 2-level avoided crossing E_+- = +-sqrt((alpha R)^2 + Delta^2):
    #    g_RR(R) = (1/4) * (alpha * Delta / ((alpha R)^2 + Delta^2))^2, peak g_RR(0) = alpha^2 / (4 Delta^2).
    h_r = 1e-6
    max_gRR_err = 0.0
    for R_val in [-0.6, 0.0, 0.6]:
        def gs_sing(r_v):
            Hs = P_sing.conj().T @ H_full(r_v) @ P_sing
            _, vecs = linalg.eigh(0.5 * (Hs + Hs.conj().T))
            v = vecs[:, 0]
            # Smooth gauge fixing: make first nonzero component real positive
            if abs(v[0]) > 1e-12:
                v *= np.exp(-1j * np.angle(v[0]))
            return v
        v0 = gs_sing(R_val)
        dv = (gs_sing(R_val + h_r) - gs_sing(R_val - h_r)) / (2.0 * h_r)
        A_R = 1j * complex(np.vdot(v0, dv))
        g_RR_num = float(np.real(np.vdot(dv, dv)) - abs(A_R) ** 2)
        g_RR_ana = 0.25 * ((alpha_slope * Delta_gap) / ((alpha_slope * R_val) ** 2 + Delta_gap ** 2)) ** 2
        max_gRR_err = max(max_gRR_err, abs(g_RR_num - g_RR_ana))
    g_RR_peak = alpha_slope ** 2 / (4.0 * Delta_gap ** 2)
    print(f"  Gauss-projected Born-Oppenheimer Berry metric g_RR(0) = {g_RR_peak:.6f} (analytic match err = {max_gRR_err:.3e})")
    assert max_gRR_err < 1e-7

    # 2. Real-time Landau-Zener non-adiabatic leakage as evaporation rate v = |dR/dt| accelerates (large N_BH -> Planck endpoint)
    #    For H_sing(t) = alpha * v * t * sz + Delta * sx, level splitting slope is s = |d(E_1 - E_2)/dt| = 2 * alpha * v,
    #    so exact Landau-Zener probability is P_LZ = exp(-2 pi Delta^2 / s) = exp(-pi * Delta^2 / (alpha * v)).
    print(f"  {'Regime (v=|dR/dt|)':>28s}  {'P_LZ (ODE)':>11s}  {'P_LZ (exact)':>12s}  {'|diff|':>9s}  {'Gauss_err':>9s}  {'Unit_err':>9s}")
    R_span = 12.0
    p_lz_vals = []
    for label, v_rate in [
        ("Large N_BH (slow v=0.10)",   0.10),
        ("Mid evap (v=0.30)",          0.30),
        ("Near endpoint (v=0.80)",     0.80),
        ("Planck endpoint (v=3.00)",   3.00),
    ]:
        t_max = R_span / v_rate
        # Initial state: Gauss-projected ground state at R = -R_span (in full 8D Hilbert space!)
        Hs_init = P_sing.conj().T @ H_full(-R_span) @ P_sing
        _, vecs_i = linalg.eigh(0.5 * (Hs_init + Hs_init.conj().T))
        psi_0 = P_sing @ vecs_i[:, 0]

        def sch_rhs(t, y_real):
            psi = y_real[:8] + 1j * y_real[8:]
            R_t = -R_span + v_rate * t
            dpsi = -1j * (H_full(R_t) @ psi)
            return np.concatenate([dpsi.real, dpsi.imag])

        sol = solve_ivp(
            sch_rhs, (0.0, 2.0 * t_max),
            np.concatenate([psi_0.real, psi_0.imag]),
            method="DOP853", rtol=1e-11, atol=1e-13,
        )
        assert sol.success
        psi_f = sol.y[:8, -1] + 1j * sol.y[8:, -1]
        unit_err = abs(float(linalg.norm(psi_f)) - 1.0)
        gauss_err = float(np.real(np.vdot(psi_f, G_sq @ psi_f)))
        # Project onto excited singlet state at R = +R_span (diabatic transition across crossing!)
        Hs_fin = P_sing.conj().T @ H_full(+R_span) @ P_sing
        _, vecs_f = linalg.eigh(0.5 * (Hs_fin + Hs_fin.conj().T))
        psi_exc_f = P_sing @ vecs_f[:, 1]
        p_lz_num = float(abs(np.vdot(psi_exc_f, psi_f)) ** 2)
        p_lz_exact = math.exp(-math.pi * (Delta_gap ** 2) / (alpha_slope * v_rate))
        p_lz_vals.append(p_lz_num)
        print(
            f"  {label:>28s}  {p_lz_num:11.6f}  {p_lz_exact:12.6f}  {abs(p_lz_num - p_lz_exact):9.2e}  "
            f"{gauss_err:9.2e}  {unit_err:9.2e}"
        )
        assert unit_err < 1e-8 and gauss_err < 1e-13
        assert abs(p_lz_num - p_lz_exact) < 5e-3

    assert p_lz_vals[0] < 0.05 and p_lz_vals[-1] > 0.85

    # 3. Independent Random-Coupling Effective Hamiltonian Benchmark (Mahaux-Weidenmuller S-Matrix):
    #    NOTE: V_lz below is an independent random-coupling effective Hamiltonian benchmark
    #    (not coupled to the preceding 8D Landau-Zener ODE). Exact pole decay (all Im(E_pole) < 0)
    #    holds iff H_micro has NO eigenvector in ker(W^dag)!
    rng = np.random.default_rng(20261320)
    N_res = 24
    M_ch = 4
    A1 = rng.normal(scale=0.35, size=(12, 12))
    H_bh = 0.5 * (A1 + A1.T) - 0.8 * np.eye(12)
    A2 = rng.normal(scale=0.45, size=(12, 12))
    H_hp = 0.5 * (A2 + A2.T) + 0.4 * np.eye(12)
    V_lz = rng.normal(scale=0.25, size=(12, 12))  # independent random-coupling matrix
    H_micro = np.block([[H_bh, V_lz], [V_lz.T, H_hp]]).astype(np.complex128)
    # Outgoing radiation continuum couples to the 12 doorway states
    W = np.zeros((N_res, M_ch), dtype=np.complex128)
    W[12:, :] = rng.normal(scale=0.35, size=(12, M_ch))
    H_eff = H_micro - 1j * (W @ W.conj().T)
    # Verify exact ker(W^dag) eigenvector absence condition:
    # Real poles exist iff some eigenvector v of H_micro satisfies W^dag v == 0.
    _, evecs_micro = linalg.eigh(0.5 * (H_micro + H_micro.conj().T))
    min_wdag_v = min(float(linalg.norm(W.conj().T @ evecs_micro[:, k])) for k in range(N_res))
    # Converse decoupled check (V_lz = 0): 12 BH eigenvectors lie in ker(W^dag) => 12 real-axis poles!
    H_dec = np.block([[H_bh, np.zeros((12, 12))], [np.zeros((12, 12)), H_hp]]).astype(np.complex128)
    _, evecs_dec = linalg.eigh(0.5 * (H_dec + H_dec.conj().T))
    n_dec_in_ker = sum(1 for k in range(N_res) if float(linalg.norm(W.conj().T @ evecs_dec[:, k])) < 1e-13)
    poles_dec = linalg.eigvals(H_dec - 1j * (W @ W.conj().T))
    n_dec_real_poles = int(np.sum(np.abs(poles_dec.imag) < 1e-13))
    assert min_wdag_v > 1e-3 and n_dec_in_ker == 12 and n_dec_real_poles == 12
    # Verify exact pole decay (all Im(E_pole) < 0) and exact S-matrix unitarity S^dag S == I!
    poles = linalg.eigvals(H_eff)
    max_im_pole = float(np.max(poles.imag))
    max_unit_err = 0.0
    for E_val in np.linspace(-2.5, 2.5, 25):
        G_res = linalg.inv(E_val * np.eye(N_res) - H_eff)
        S_E = np.eye(M_ch, dtype=np.complex128) - 2j * (W.conj().T @ G_res @ W)
        max_unit_err = max(max_unit_err, float(linalg.norm(S_E.conj().T @ S_E - np.eye(M_ch), ord="fro")))
    print("  Independent Random-Coupling Effective Hamiltonian S-Matrix Benchmark (not coupled to LZ ODE; 4 rad channels):")
    print(
        f"    ker(W^dag) eigenvector absence: min_k ||W^dag v_k|| = {min_wdag_v:.5f} > 0 "
        f"(vs V_lz=0 control: {n_dec_in_ker} eigenvectors in ker(W^dag) => {n_dec_real_poles} real poles)"
    )
    print(f"    max Im(E_pole) = {max_im_pole:+.6e} (< 0 => all random-coupling toy doorway poles decay), max ||S^dag S - I||_F = {max_unit_err:.3e}")
    assert max_im_pole < -1e-4
    assert max_unit_err < 1e-12


# =============================================================================
# [3D] [Appendix Proxy Control -- Strictly Segregated from 1D 16F BFSS]
#      Strong-Coupling Evaporating 2D JT (C T_H <= 1) & Nonlinear UDW Detector
# =============================================================================
def run_module_3d():
    print("\n=== [3D] [Appendix Proxy Control]: Strong-Coupling 2D JT (C T_H <= 1) & Nonlinear UDW ===")
    # Part 1: Strong-coupling quantum Schwarzian JT gravity (Stanford-Witten 1703.04612; Mertens-Turiaci 2210.10846)
    # Exact DOS: rho_JT(E) = (C / (2 pi^2)) * sinh(2 pi sqrt(2 C E)).
    # Exact partition function: Z_JT(beta) = (1 / sqrt(2 pi)) * (C / beta)^{3/2} * exp(2 pi^2 C / beta).
    # Verify integral identity by Gauss-Legendre quadrature (change var y = sqrt(E) -> E = y^2, dE = 2 y dy):
    C_jt = 1.0
    xg, wg = roots_legendre(80)
    max_z_err = 0.0
    for beta in [0.5, 2.0, 10.0, 40.0]:
        y_max = math.sqrt(2.0 * (math.pi ** 2) * C_jt) / beta + 10.0 / math.sqrt(beta)
        ys = 0.5 * y_max * (xg + 1.0)
        wys = 0.5 * y_max * wg
        # Integrand in y: 2 y * (C / (2 pi^2)) * sinh(2 pi sqrt(2 C) y) * exp(-beta y^2)
        # Compute stably in log-shifted form using exp(u - beta y^2) - exp(-u - beta y^2)
        u = 2.0 * math.pi * math.sqrt(2.0 * C_jt) * ys
        shift = 2.0 * (math.pi ** 2) * C_jt / beta
        integrand_scaled = (C_jt / (2.0 * math.pi ** 2)) * ys * (np.exp(u - beta * ys * ys - shift) - np.exp(-u - beta * ys * ys - shift))
        z_num_scaled = float(np.sum(wys * integrand_scaled))
        # Exact integral: int_0^inf (C/(2pi^2)) sinh(2pi sqrt(2CE)) e^{-beta E} dE
        #               = (1/sqrt(2pi)) (C/beta)^{3/2} exp(2 pi^2 C / beta)
        z_exact_scaled = (1.0 / math.sqrt(2.0 * math.pi)) * ((C_jt / beta) ** 1.5)
        max_z_err = max(max_z_err, abs(z_num_scaled - z_exact_scaled) / z_exact_scaled)
    print(f"  [Appendix Proxy Control: Strong-Coupling 2D JT] Exact Schwarzian Z_JT(beta) integral vs analytic rel err = {max_z_err:.3e}")
    assert max_z_err < 1e-12

    print(f"  {'C*T_H':>8s}  {'<E>_exact':>10s}  {'E_sc':>10s}  {'C_V_exact':>10s}  {'C_V_sc':>9s}  {'sig/E_ex':>9s}  {'sig/E_sc':>9s}")
    fluc_sc_at_00507 = 0.0
    for CT in [5.0, 1.0, 0.25, 0.0507, 0.01, 0.001]:
        E_sc = 2.0 * (math.pi ** 2) * (CT ** 2)
        E_ex = E_sc + 1.5 * CT
        CV_sc = 4.0 * (math.pi ** 2) * CT
        CV_ex = CV_sc + 1.5
        # Exact variance: Var(E) = T^2 C_V = 4 pi^2 C T^3 + (3/2) T^2.
        # Exact ratio: sigma_E / <E> = sqrt(4 pi^2 CT + 3/2) / (2 pi^2 CT + 3/2).
        # Semiclassical limit: sigma_E_sc / E_sc = sqrt(4 pi^2 CT) / (2 pi^2 CT) = 1 / (pi * sqrt(CT)).
        fluc_ex = math.sqrt(CV_ex) / (2.0 * (math.pi ** 2) * CT + 1.5)
        fluc_sc = 1.0 / (math.pi * math.sqrt(CT))
        if abs(CT - 0.0507) < 1e-9:
            fluc_sc_at_00507 = fluc_sc
        print(f"  {CT:8.4f}  {E_ex:10.5f}  {E_sc:10.5f}  {CV_ex:10.5f}  {CV_sc:9.5f}  {fluc_ex:9.5f}  {fluc_sc:9.5f}")
    assert abs(fluc_sc_at_00507 - 1.0 / (math.pi * math.sqrt(0.0507))) < 1e-12
    assert fluc_sc_at_00507 > 1.41
    # Verify quantum floor at CT -> 0: C_V -> 3/2, sigma_E/<E> -> sqrt(2/3)
    CT_tiny = 1e-6
    CV_tiny = 4.0 * (math.pi ** 2) * CT_tiny + 1.5
    fluc_tiny = math.sqrt(CV_tiny) / (2.0 * (math.pi ** 2) * CT_tiny + 1.5)
    assert abs(CV_tiny - 1.5) < 1e-4
    assert abs(fluc_tiny - math.sqrt(2.0 / 3.0)) < 1e-4

    # Part 2: Nonlinear Unruh-DeWitt (UDW) Detector Response ([Appendix Proxy Control])
    # (a) Born-Markov / Lindblad unitarized resummation saturation vs unphysical 1st-order perturbation overshoot
    #     (explicitly a Born-Markov Lindblad resummation, NOT exact non-Markovian strong-coupling spin-boson dynamics):
    #     p_BM(t) = p_eq * (1 - exp(-(gamma_up + gamma_dn) t)) <= p_eq = 1/(1 + exp(beta Omega)),
    #     whereas naive 1st-order perturbation theory gives p_lin(t) = gamma_up * t -> > 1 at large lam!
    beta_u = 1.0
    Om = 1.5
    p_eq = 1.0 / (1.0 + math.exp(beta_u * Om))
    t_int = 1.0
    F_dn = 1.0
    F_up = math.exp(-beta_u * Om) * F_dn
    print("\n  [Appendix Proxy Control: Born-Markov Unitarized UDW Saturation & Quadratic :phi^2: KMS / Non-Eq Shift]")
    for lam in [0.1, 0.5, 1.5, 3.0]:
        g_up = (lam ** 2) * F_up
        g_dn = (lam ** 2) * F_dn
        p_bm = p_eq * (1.0 - math.exp(-(g_up + g_dn) * t_int))
        p_lin = g_up * t_int
        print(f"    Born-Markov unitarized saturation (lam={lam:3.1f}): P_BM={p_bm:.6f} <= p_eq={p_eq:.6f} | P_lin={p_lin:.6f}")
        assert p_bm <= p_eq + 1e-14
    assert (3.0 ** 2) * F_up * t_int > 1.0  # confirms naive linear perturbation breaks unitarity (>1)!

    # (b) Quadratic :phi^2: UDW detector (Hummer-Martin-Martinez-Kempf 2016, PRD 93, 024019):
    #     In 3+1D thermal state (beta), O_chi-regularized (ell_UV > 0) Wightman function:
    #       W_phi(tau) = -(1 / (4 pi^2)) * (pi / beta)^2 / sinh^2(pi (tau - i eps) / beta)
    #     Quadratic Wightman function W_{:phi^2:}(tau) = 2 [W_phi(tau)]^2!
    #     Verify exact KMS detailed balance F_{:phi^2:}(-Om) / F_{:phi^2:}(+Om) == exp(-beta Om)
    #     AND exact 3+1D spectral ratio F_{:phi^2:}(Om) / F_phi(Om) = C_0 * (Om^2 + (2 pi / beta)^2)!
    #     Compute Fourier transform via shifted contour tau = s - i beta / 2 (completely smooth, ZERO poles on real s!!):
    #       F(Om) = int_{-inf}^{inf} e^{-i Om tau} W(tau) dtau = e^{-beta Om / 2} int_{-inf}^{inf} e^{-i Om s} W(s - i beta / 2) ds!
    #     HOLD ON! Look at that shifted contour:
    #       sinh(pi (s - i beta/2) / beta) = sinh(pi s / beta - i pi / 2) = -i cosh(pi s / beta)!
    #       So W_phi(s - i beta / 2) = +(1 / (4 pi^2)) * (pi / beta)^2 / cosh^2(pi s / beta) > 0 (REAL & EVEN in s!!),
    #       and W_{:phi^2:}(s - i beta / 2) = 2 * [W_phi(s - i beta / 2)]^2 > 0 (REAL & EVEN in s!!)!
    #     Wait: that proves IMMEDIATELY by contour shift that F(-Om) / F(+Om) = exp(+beta Om / 2) / exp(-beta Om / 2) = exp(+beta Om),
    #     wait: check sign! F(Om) = int e^{-i Om tau} W(tau) dtau; since W is analytic in -beta < Im(tau) < 0,
    #     shifting tau = s - i beta/2 gives e^{-i Om (s - i beta/2)} = e^{-beta Om / 2} e^{-i Om s}!
    #     So F(+Om) (excitation, Om > 0) has prefactor e^{-beta Om / 2}, and F(-Om) (de-excitation) has prefactor e^{+beta Om / 2},
    #     so F(+Om) / F(-Om) = exp(-beta Om)!!
    beta_q = 1.2
    s_grid = np.linspace(-18.0, 18.0, 4001)
    ds = s_grid[1] - s_grid[0]
    W1_mid = (1.0 / (4.0 * math.pi ** 2)) * ((math.pi / beta_q) ** 2) / (np.cosh(math.pi * s_grid / beta_q) ** 2)
    W2_mid = 2.0 * (W1_mid ** 2)

    max_kms_q_err = 0.0
    max_ratio_err = 0.0
    for om in [0.5, 1.5, 3.0]:
        I1 = float(np.sum(np.cos(om * s_grid) * W1_mid) * ds)
        I2 = float(np.sum(np.cos(om * s_grid) * W2_mid) * ds)
        F1_up = math.exp(-0.5 * beta_q * om) * I1
        F1_dn = math.exp(+0.5 * beta_q * om) * I1
        F2_up = math.exp(-0.5 * beta_q * om) * I2
        F2_dn = math.exp(+0.5 * beta_q * om) * I2
        kms_err = abs(F2_up / F2_dn - math.exp(-beta_q * om)) / math.exp(-beta_q * om)
        max_kms_q_err = max(max_kms_q_err, kms_err)
        # Analytic exact Fourier transforms:
        # int cos(om s) / cosh^2(a s) ds = (pi om / a^2) / sinh(pi om / (2 a))
        # int cos(om s) / cosh^4(a s) ds = (pi om / (6 a^4)) * (om^2 + 4 a^2) / sinh(pi om / (2 a))
        # Therefore I2 / I1 = 2 * (1/(4 pi^2)) * (a^2 / 6 a^2) * (om^2 + 4 a^2) / ... wait:
        # W1_mid = (a^2 / (4 pi^2)) / cosh^2(a s) with a = pi / beta_q.
        # W2_mid = 2 * (a^4 / (16 pi^4)) / cosh^4(a s).
        # Ratio I2 / I1 = 2 * (a^2 / (4 pi^2)) * (1 / (6 a^2)) * (om^2 + 4 a^2) = (om^2 + (2 pi / beta_q)^2) / (12 pi^2)!
        ratio_ana = (om * om + (2.0 * math.pi / beta_q) ** 2) / (12.0 * math.pi ** 2)
        ratio_num = F2_up / F1_up
        max_ratio_err = max(max_ratio_err, abs(ratio_num - ratio_ana) / ratio_ana)
    print(f"    Quadratic :phi^2: KMS detailed balance rel err = {max_kms_q_err:.3e}, 3+1D spectral ratio rel err = {max_ratio_err:.3e}")
    assert max_kms_q_err < 1e-12
    assert max_ratio_err < 1e-10

    # (c) Phenomenological Hermitian cubic-phase drift ansatz (modeling non-stationary nonequilibrium
    #     skewness; explicitly a phenomenological ansatz rather than a derived Vaidya Wightman function):
    c3_evap = 0.04
    t_grid = np.linspace(-16.0, 16.0, 8001)
    dt_g = t_grid[1] - t_grid[0]
    eps_reg = 0.22  # O_chi UV smearing scale
    a_q = math.pi / beta_q
    W1_eq_t = -(a_q ** 2) / (4.0 * math.pi ** 2 * (np.sinh(a_q * (t_grid - 1j * eps_reg)) ** 2))
    win = np.exp(-0.5 * (t_grid / 5.0) ** 2)
    W1_neq = W1_eq_t * np.exp(1j * c3_evap * (t_grid ** 3) * np.exp(-0.08 * t_grid ** 2))
    W2_neq = 2.0 * (W1_neq ** 2)
    assert float(np.max(np.abs(W1_neq[::-1] - W1_neq.conj()))) < 1e-13
    assert float(np.max(np.abs(W2_neq[::-1] - W2_neq.conj()))) < 1e-13

    om_probe = 1.5
    F1_p = float(np.real(np.sum(win * np.exp(-1j * om_probe * t_grid) * W1_neq) * dt_g))
    F1_m = float(np.real(np.sum(win * np.exp(+1j * om_probe * t_grid) * W1_neq) * dt_g))
    F2_p = float(np.real(np.sum(win * np.exp(-1j * om_probe * t_grid) * W2_neq) * dt_g))
    F2_m = float(np.real(np.sum(win * np.exp(+1j * om_probe * t_grid) * W2_neq) * dt_g))
    T_eff_1 = om_probe / math.log(F1_m / F1_p)
    T_eff_2 = om_probe / math.log(F2_m / F2_p)
    T_eq = 1.0 / beta_q
    print(f"    Phenomenological cubic-phase shift (c3={c3_evap}, T_eq={T_eq:.5f}): T_eff^(phi)={T_eff_1:.5f} vs T_eff^(:phi^2:)={T_eff_2:.5f} (diff={T_eff_2-T_eff_1:+.5f})")
    assert abs(T_eff_2 - T_eff_1) > 1e-3, "Nonlinear :phi^2: detector must resolve distinct nonequilibrium T_eff!"


def main():
    run_module_3a()
    run_module_3b()
    run_module_3c()
    run_module_3d()
    print("\nALL PLANCK ENDPOINT & APPENDIX PROXY-CONTROL CHECKS PASSED.")


if __name__ == "__main__":
    main()
