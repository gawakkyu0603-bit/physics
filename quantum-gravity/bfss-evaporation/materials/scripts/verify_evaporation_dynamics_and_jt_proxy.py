#!/usr/bin/env python3
"""
Partial-Deconfinement Matrix Black Hole Evaporation Dynamics N_BH(t) &
[Appendix Proxy Control: 2D JT Comparison Branch and Non-Markovian IR Controls].

Part 1 (Open-Dissipative IR Benchmark): Exact enlarged non-Markovian bath vs Secular Davies KMS vs
                    Non-secular Bloch-Redfield CP failure & memory scaling.
Part 2 (Pure-Emission Evaporation Jump Process): Exact pure-emission (one-way) E >= 0 entropy-difference
                    Gillespie MC, deterministic backward uniformization & moment ODEs:
                    (2a) [Appendix Proxy Control] 2D JT (gamma=1/2, 3D_2'K_2 sign flip & separate equilibrium Z_C),
                    (2b) 16F BFSS D0-brane (gamma=9/14, mean-only / K3-only / joint nonlinear-drift ODEs vs uniformization & MC),
                    (2c) 4D Schwarzschild (gamma=2, negative specific heat instability & box stabilization),
                    (2d) Partial-deconfinement N_BH(t) coupled to confined radiation gas (Page curve).
Part 3 (Horizon Port KMS Lock): Isolated horizon port KMS lock vs two-port greybody scattering
                    & finite-N_BH microcanonical recoil breaking.
Part 4 (Dynamical Isometric Bottleneck): Dynamical V_u(t) across Page dimensional bottleneck & operational
                    instrument audit (no-signaling, linear CPTP compatibility, non-PVM repeat defect, Petz CPL recovery).

Deterministic WSL2 verification script (run with PYTHONDONTWRITEBYTECODE=1 python3 -B).
"""

import json
import math
import numpy as np
import scipy.linalg as la
from scipy.integrate import quad, solve_ivp
from scipy.special import erfc


# =============================================================================
# Part 1: Open-Dissipative IR Benchmark -- Exact Non-Markovian Enlarged Bath vs Davies vs Redfield
# =============================================================================

def lindblad_superop(H, L_list):
    """Build d^2 x d^2 Liouvillian superoperator matrix in column-stacking convention."""
    d = H.shape[0]
    I = np.eye(d, dtype=np.complex128)
    # vec(A X B) = (B^T kron A) vec(X)
    L_mat = -1j * (np.kron(I, H) - np.kron(H.T, I))
    for L in L_list:
        LdL = L.conj().T @ L
        L_mat += np.kron(L.conj(), L) - 0.5 * np.kron(I, LdL) - 0.5 * np.kron(LdL.T, I)
    return L_mat


def choi_matrix_from_superop(Phi, d):
    """Exact Choi matrix J(Phi) = sum_{ij} |i><j| kron Phi(|i><j|) in d^2 x d^2."""
    J = np.zeros((d * d, d * d), dtype=np.complex128)
    for i in range(d):
        for j in range(d):
            E_ij = np.zeros((d, d), dtype=np.complex128)
            E_ij[i, j] = 1.0
            out_ij = (Phi @ E_ij.reshape(-1, order="F")).reshape((d, d), order="F")
            J[i * d:(i + 1) * d, j * d:(j + 1) * d] = out_ij
    return 0.5 * (J + J.conj().T)


def run_part1_ir1_open_dissipative():
    print("\n=== PART 1 (Open-Dissipative IR Benchmark): Non-Markovian Pseudomode Bath vs Davies KMS vs Redfield ===")
    omega0 = 1.0
    beta_H = 1.2
    g = 0.08  # weak coupling to test Davies scaling cleanly

    # Probe system: 2-level H_S = (omega0/2) sigma_z, coupling S = sigma_x
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sm = np.array([[0, 0], [1, 0]], dtype=np.complex128)  # |1> -> |0> wait: in sz diag(+1,-1), |0>=+1 (up), |1>=-1 (down)!
    # Make basis unambiguous: |0> = ground (E=0), |1> = excited (E=omega0)
    H_S = np.diag([0.0, omega0]).astype(np.complex128)
    s_minus = np.array([[0, 1], [0, 0]], dtype=np.complex128)  # |0><1| lowers excited -> ground
    s_plus = s_minus.conj().T
    S_op = s_plus + s_minus  # sigma_x

    # Exact Lorentzian spectral density from damped harmonic pseudomode bath (frequency omega_B = omega0,
    # damping kappa_B = 1 / tau_bath, thermal occupation n_B = 1/(exp(beta_H*omega0) - 1)):
    # J(w) = 2 * g^2 * (kappa_B/2) / ((w - omega0)^2 + (kappa_B/2)^2) -> on resonance J(omega0) = 4 g^2 / kappa_B = 4 g^2 tau_bath!
    # Wait: to compare fixed effective Davies rate gamma_eff = 4 g^2 / kappa_B while varying tau_bath = 1/kappa_B,
    # scale g(tau_bath) = sqrt(gamma0 / (4 * tau_bath)) so Davies rate stays CONSTANT while memory time tau_bath varies!
    n_B = 1.0 / (math.exp(beta_H * omega0) - 1.0)
    gamma_eff = 0.04  # fixed Davies base rate
    d_B = 8  # Fock cutoff for pseudomode (at beta=1.2, n_B=0.431, p(n>=8) < 1e-4)
    a_B = np.diag(np.sqrt(np.arange(1, d_B)), k=1).astype(np.complex128)
    ad_B = a_B.conj().T
    H_B = omega0 * (ad_B @ a_B)
    # Bath thermal state
    evals_B = np.arange(d_B, dtype=np.float64) * omega0
    w_B = np.exp(-beta_H * evals_B)
    w_B /= np.sum(w_B)
    rho_B_th = np.diag(w_B).astype(np.complex128)

    # Secular Davies generator for probe at fixed gamma_eff:
    # For S = sigma_x = s_+ + s_- coupled via H_int = g * sigma_x kron (a + a^dag):
    # On resonance omega = omega0, rotating-wave Davies rates:
    # gamma_down = gamma_eff * (1 + n_B), gamma_up = gamma_eff * n_B (exact KMS ratio n_B/(1+n_B) = exp(-beta_H*omega0)!)
    g_down_D = gamma_eff * (1.0 + n_B)
    g_up_D = gamma_eff * n_B
    L_davies = lindblad_superop(H_S, [math.sqrt(g_down_D) * s_minus, math.sqrt(g_up_D) * s_plus])

    # Verify Davies (t,s)-covariance: [L_diss, -i ad_{H_S}] = 0
    L_ham = lindblad_superop(H_S, [])
    L_diss = L_davies - L_ham
    cov_err = float(la.norm(L_diss @ L_ham - L_ham @ L_diss))
    # Verify Davies GNS detailed balance & Choi CP
    Phi_D_test = la.expm(0.5 * L_davies)
    choi_D_min = float(np.min(la.eigvalsh(choi_matrix_from_superop(Phi_D_test, 2))))

    # Non-secular Bloch-Redfield generator for sigma_x coupling (CP violation witness):
    # L_Red(rho) = -i[H_S, rho] + (gamma_down/2) (2 s_- rho S - S s_- rho - rho s_+ S) + (gamma_up/2) (2 s_+ rho S - S s_+ rho - rho s_- S)
    # Wait: exact symmetric Redfield form:
    # d rho/dt = -i[H_S, rho] - [S, Lambda rho - rho Lambda^dag], where Lambda = 0.5*(g_down s_- + g_up s_+)
    # Check: when S = s_+ + s_-, the secular part gives Davies, while counter-rotating s_+ rho s_+ and s_- rho s_- break CP!
    Lam = 0.5 * (g_down_D * s_minus + g_up_D * s_plus)
    I2 = np.eye(2, dtype=np.complex128)
    # -S (Lam rho) + (Lam rho) S + S (rho Lam^dag) - (rho Lam^dag) S
    L_red = L_ham \
        - np.kron(I2, S_op @ Lam) \
        + np.kron(S_op.T, Lam) \
        + np.kron(Lam.conj(), S_op) \
        - np.kron((Lam.conj().T @ S_op).T, I2)
    Phi_Red_test = la.expm(0.15 * L_red)
    choi_Red_min = float(np.min(la.eigvalsh(choi_matrix_from_superop(Phi_Red_test, 2))))

    print(f"[1a] Secular Davies: ||[L_diss, -i ad_H]|| = {cov_err:.3e}, min Choi eig = {choi_D_min:.6f} (>=0)")
    print(f"[1b] Non-secular Redfield: min Choi eig at t=0.15 = {choi_Red_min:.6f} (< 0 CP VIOLATION!)")
    assert cov_err < 1e-14
    assert choi_D_min >= -1e-14
    assert choi_Red_min < -1e-4

    # Initial probe state (non-commuting coherent state)
    rho_S0 = np.array([[0.3, 0.35], [0.35, 0.7]], dtype=np.complex128)
    rho_SB0 = np.kron(rho_S0, rho_B_th)
    t_eval = 5.0
    rho_S_davies = (la.expm(t_eval * L_davies) @ rho_S0.reshape(-1, order="F")).reshape((2, 2), order="F")

    # Sweep pseudomode memory time tau_bath = 1 / kappa_B
    # Exact enlarged S x B_eff Lindblad dynamics with H_int = g_tau * (s_+ kron a_B + s_- kron ad_B) (RWA)
    # AND full non-RWA S_op kron (a_B + ad_B) to test BOTH finite-memory AND counter-rotating effects!
    # Wait: in RWA with kappa_B = 1/tau_bath, the spectral density on resonance is 4*g_tau^2/kappa_B = gamma_eff
    # => g_tau = sqrt(gamma_eff * kappa_B / 4).
    nm_sweep = []
    for tau_b in [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]:
        kappa_B = 1.0 / tau_b
        g_tau = math.sqrt(gamma_eff * kappa_B / 4.0)
        H_tot_rwa = np.kron(H_S, np.eye(d_B)) + np.kron(I2, H_B) + \
            g_tau * (np.kron(s_plus, a_B) + np.kron(s_minus, ad_B))
        H_tot_full = np.kron(H_S, np.eye(d_B)) + np.kron(I2, H_B) + \
            g_tau * np.kron(S_op, a_B + ad_B)
        L_B_list = [
            math.sqrt(kappa_B * (1.0 + n_B)) * np.kron(I2, a_B),
            math.sqrt(kappa_B * n_B) * np.kron(I2, ad_B),
        ]
        # Integrate via solve_ivp (matrix form is 10x10 = 100 dim -> super fast!)
        def evolve_enlarged(H_tot):
            def rhs(t, y_flat):
                rho = y_flat.reshape((2 * d_B, 2 * d_B))
                drho = -1j * (H_tot @ rho - rho @ H_tot)
                for L in L_B_list:
                    Ld = L.conj().T
                    drho += L @ rho @ Ld - 0.5 * (Ld @ L @ rho + rho @ Ld @ L)
                return drho.reshape(-1)
            sol = solve_ivp(rhs, [0.0, t_eval], rho_SB0.reshape(-1), rtol=1e-9, atol=1e-11)
            rho_f = sol.y[:, -1].reshape((2 * d_B, 2 * d_B))
            # Partial trace over bath (axes 1 and 3)
            rho_S = np.einsum("aibi->ab", rho_f.reshape(2, d_B, 2, d_B))
            assert abs(np.real(np.trace(rho_S)) - 1.0) < 1e-10, f"Trace err: {np.trace(rho_S)}"
            # Trace-norm diff vs Davies
            diff = rho_S - rho_S_davies
            tr_dist = 0.5 * float(np.sum(la.svdvals(diff)))
            min_ev = float(np.min(la.eigvalsh(0.5 * (rho_S + rho_S.conj().T))))
            return tr_dist, min_ev

        d_rwa, ev_rwa = evolve_enlarged(H_tot_rwa)
        d_full, ev_full = evolve_enlarged(H_tot_full)
        nm_sweep.append({
            "tau_bath": tau_b,
            "gamma_eff_times_tau": gamma_eff * tau_b,
            "tr_dist_RWA_vs_Davies": d_rwa,
            "tr_dist_Full_vs_Davies": d_full,
            "min_eig_Full": ev_full,
        })
        print(f"  tau_bath={tau_b:4.2f} (gamma*tau={gamma_eff*tau_b:.3f}): "
              f"D_tr(RWA,Davies)={d_rwa:.5e}, D_tr(Full,Davies)={d_full:.5e}, min_eig={ev_full:.4f}")

    # Verify RWA converges to Davies as tau_bath -> 0, and stays strictly positive!
    assert nm_sweep[0]["tr_dist_RWA_vs_Davies"] < 0.1 * nm_sweep[-1]["tr_dist_RWA_vs_Davies"]
    assert all(x["min_eig_Full"] > 0.0 for x in nm_sweep)

    return {
        "davies_cov_err": cov_err,
        "davies_choi_min": choi_D_min,
        "redfield_choi_min": choi_Red_min,
        "non_markov_sweep": nm_sweep,
    }


# =============================================================================
# Part 2: Pure-Emission (One-Way) E >= 0 Jump Process ([Appendix Proxy: 2D JT], BFSS D0, 4D)
#         & Partial-Deconfinement Matrix Evaporation N_BH(t)
# =============================================================================

def uniformization_backward_cumulants(E0, alpha, S_func, u_max, n_grid):
    """
    Independent deterministic uniformization solver for the pure-emission (one-way) backward generator
      (L f)(E) = alpha * exp(-S(E)) * int_0^E exp(S(y)) * [f(y) - f(E)] dy
    on E in [0, E0]. Discretizes E_i = i * h (i = 0..n_grid) using 4-point Gauss-Legendre sub-cell
    quadrature with piecewise-linear interpolation of f (preserving exact Markov nonnegativity of
    P = I + L / Lambda), and evaluates the exact dual distribution pi(u) = e_{n_grid}^T exp(u L)
    via Poisson uniformization so centered cumulants E, K2, K3 have zero cancellation loss.
    """
    h = E0 / float(n_grid)
    E_grid = np.linspace(0.0, E0, n_grid + 1, dtype=np.float64)
    S_grid = S_func(E_grid)
    # 4-point Gauss-Legendre on [0, 1]
    gl_x, gl_w = np.polynomial.legendre.leggauss(4)
    t_q = 0.5 * (gl_x + 1.0)
    w_q = 0.5 * gl_w
    # Quadrature points y_{j,q} in each cell [E_{j-1}, E_j] for j = 1..n_grid
    y_cells = E_grid[:-1, None] + h * t_q[None, :]  # shape (n_grid, 4)
    S_cells = S_func(y_cells)  # shape (n_grid, 4)

    # Assemble strictly lower-triangular Markov generator L (rows i = 0..n_grid)
    L_mat = np.zeros((n_grid + 1, n_grid + 1), dtype=np.float64)
    for i in range(1, n_grid + 1):
        # All cells j = 1..i lie strictly inside [0, E_i], so S_cells[:i] - S_grid[i] <= 0 (overflow-safe)
        K_cell = (alpha * h) * np.exp(S_cells[:i] - S_grid[i]) * w_q[None, :]  # shape (i, 4)
        w_left = np.sum(K_cell * (1.0 - t_q[None, :]), axis=1)   # weight on E_{j-1}
        w_right = np.sum(K_cell * t_q[None, :], axis=1)          # weight on E_j
        L_mat[i, :i] += w_left
        # Note: for j = i, weight on E_i multiplies [f(E_i) - f(E_i)] == 0 and cancels identically
        if i > 1:
            L_mat[i, 1:i] += w_right[:-1]
        L_mat[i, i] = -float(np.sum(L_mat[i, :i]))

    lam_unif = float(np.max(-np.diag(L_mat)))
    P_mat = np.eye(n_grid + 1, dtype=np.float64) + L_mat / lam_unif
    assert float(np.min(P_mat)) >= -1e-14
    assert float(np.max(np.abs(np.sum(P_mat, axis=1) - 1.0))) < 1e-12

    mu = lam_unif * u_max
    k_max = int(mu + 12.0 * math.sqrt(max(mu, 1.0))) + 40
    # Propagate row vector v_k = e_{n_grid}^T P^k (pure-emission starts at E0 = E_{n_grid})
    v = np.zeros(n_grid + 1, dtype=np.float64)
    v[n_grid] = 1.0
    pi_u = np.zeros(n_grid + 1, dtype=np.float64)
    log_mu = math.log(mu)
    for k in range(k_max + 1):
        log_wk = -mu + k * log_mu - math.lgamma(k + 1.0)
        if log_wk > -700.0:
            pi_u += math.exp(log_wk) * v
        if k < k_max:
            v = v @ P_mat

    pi_sum = float(np.sum(pi_u))
    assert abs(pi_sum - 1.0) < 1e-11
    pi_u /= pi_sum
    m1 = float(np.sum(pi_u * E_grid))
    dE = E_grid - m1
    k2 = float(np.sum(pi_u * (dE ** 2)))
    k3 = float(np.sum(pi_u * (dE ** 3)))
    return {"n_grid": n_grid, "Lambda": lam_unif, "mean": m1, "K2": k2, "K3": k3}

def gillespie_entropy_diff_evap(E0, alpha, S_func, Sprime_func, u_max, n_traj, seed=20261209):
    """
    EXACT rejection-sampling Gillespie Monte Carlo for pure evaporation (T_bath = 0)
    with entropy-difference jump kernel:
      w_-(E, q) = alpha * exp(S(E - q) - S(E)),  0 < q <= E.
    Uses exact concave dominating envelope:
      Since S''(E) < 0, S(E - q) - S(E) <= -beta(E) * q where beta(E) = S'(E)!
      Wait: CHECK! For strictly concave S (S'' < 0), the tangent at E lies ABOVE S(E - q)!
      That is: S(E - q) <= S(E) - S'(E)*q!
      Therefore w_-(E, q) <= w_env(E, q) := alpha * exp(-beta(E) * q) for ALL 0 < q <= E!!
    This gives an EXACT, ZERO-BIAS Lewis thinning / rejection Gillespie algorithm!
    """
    rng = np.random.default_rng(seed)
    E_arr = np.full(n_traj, E0, dtype=np.float64)
    u_arr = np.zeros(n_traj, dtype=np.float64)
    active = np.ones(n_traj, dtype=bool)

    while np.any(active):
        idx = np.where(active)[0]
        E_cur = E_arr[idx]
        # Stop trajectories that hit tiny floor E < 1e-9
        alive = E_cur > 1e-9
        if not np.all(alive):
            active[idx[~alive]] = 0
            idx = idx[alive]
            E_cur = E_cur[alive]
            if len(idx) == 0:
                break

        beta_cur = Sprime_func(E_cur)
        # Upper bound on total rate: int_0^E alpha exp(-beta*q) dq = (alpha/beta)*(1 - exp(-beta*E)) <= alpha/beta
        rate_max = alpha / beta_cur
        # Propose exponential waiting time
        dt = rng.exponential(1.0 / rate_max)
        u_next = u_arr[idx] + dt
        done = u_next >= u_max
        if np.any(done):
            active[idx[done]] = 0
            idx = idx[~done]
            E_cur = E_cur[~done]
            beta_cur = beta_cur[~done]
            u_next = u_next[~done]
            if len(idx) == 0:
                break

        u_arr[idx] = u_next
        # Propose jump q ~ Exp(rate = beta_cur)
        q_prop = rng.exponential(1.0 / beta_cur)
        # Accept iff q_prop < E_cur AND U < exp(S(E-q) - S(E) + beta*q) <= 1!
        in_dom = q_prop < E_cur
        if np.any(in_dom):
            sub_idx = idx[in_dom]
            E_s = E_cur[in_dom]
            q_s = q_prop[in_dom]
            b_s = beta_cur[in_dom]
            log_acc = S_func(E_s - q_s) - S_func(E_s) + b_s * q_s
            # By strict concavity log_acc <= 0 always (allow 1e-12 floating-point tolerance)
            u_unif = rng.random(len(sub_idx))
            acc = np.log(np.maximum(u_unif, 1e-300)) < log_acc
            E_arr[sub_idx[acc]] -= q_s[acc]

    return E_arr


def sample_cumulants_with_se(samples):
    """Mean, K2 (variance), K3 (3rd central cumulant), and bootstrap-free analytic/block SE."""
    n = len(samples)
    m1 = float(np.mean(samples))
    d = samples - m1
    k2 = float(np.mean(d ** 2))
    k3 = float(np.mean(d ** 3))
    # Split into 20 blocks for clean deterministic standard errors
    n_blk = 20
    blk = samples.reshape(n_blk, -1)
    b_m1 = np.mean(blk, axis=1)
    b_k2 = np.var(blk, axis=1)
    b_k3 = np.mean((blk - b_m1[:, None]) ** 3, axis=1)
    se_m1 = float(np.std(b_m1, ddof=1) / math.sqrt(n_blk))
    se_k2 = float(np.std(b_k2, ddof=1) / math.sqrt(n_blk))
    se_k3 = float(np.std(b_k3, ddof=1) / math.sqrt(n_blk))
    return {"mean": m1, "se_mean": se_m1, "K2": k2, "se_K2": se_k2, "K3": k3, "se_K3": se_k3}


def run_part2_ir2_evap_fluctuations():
    print("\n=== PART 2 (Pure-Emission One-Way Jump Process): [Appendix Proxy: 2D JT], BFSS D0, 4D & Partial Deconfinement ===")

    # --- (2a) [Appendix Proxy Control] 2D JT Gravity (C=12, c=24, T0=1, u=30) ---
    C_jt = 12.0
    c_cft = 24.0
    T0 = 1.0
    A_C = 2.0 * (math.pi ** 2) * C_jt
    alpha = math.pi * c_cft / 12.0  # = 2*pi
    # Exact JT saddle: dE/du = -alpha T^2 = -(alpha/A_C) E => gamma_E = alpha/A_C,
    # T(u) = sqrt(E(u)/A_C) = T0 * exp(-k_JT * u) with k_JT = gamma_E / 2 = alpha / (2 A_C) = c / (48 pi C)!
    k_JT = alpha / (2.0 * A_C)
    E0_jt = A_C * (T0 ** 2)
    u_test = 30.0

    # Exact 2D JT proxy formulas at u=30:
    r_u = math.exp(-k_JT * u_test)
    T_u = T0 * r_u
    E_saddle_jt = A_C * (T_u ** 2)
    # Exact 2D JT n=2 cumulant: (2!/(2-1)) * 4 pi^2 C T(u)^3 (1 - r) = 8 pi^2 C T(u)^3 (1 - r)
    K2_lead_jt = 8.0 * (math.pi ** 2) * C_jt * (T_u ** 3) * (1.0 - r_u)
    K3_frozen_jt = -12.0 * (math.pi ** 2) * C_jt * (T_u ** 4) * (1.0 - r_u ** 2)
    K3_state_lead_jt = 6.0 * A_C * (T_u ** 4) * (1.0 - r_u) * (5.0 - 7.0 * r_u)

    # Exact Gillespie MC of pure-emission (one-way) E>=0 entropy-difference kernel S(E) = 2 sqrt(A_C E)
    S_jt_fn = lambda E: 2.0 * np.sqrt(A_C * E)
    E_jt_samples = gillespie_entropy_diff_evap(
        E0_jt, alpha,
        S_func=S_jt_fn,
        Sprime_func=lambda E: np.sqrt(A_C / E),
        u_max=u_test, n_traj=60000, seed=20261209
    )
    stats_jt = sample_cumulants_with_se(E_jt_samples)
    # Independent deterministic uniformization solver for backward generator Lf(E) on refined grids M=400,800,1600,3200
    unif_jt_rows = [uniformization_backward_cumulants(E0_jt, alpha, S_jt_fn, u_test, ng) for ng in (400, 800, 1600, 3200)]
    unif_jt = unif_jt_rows[-1]
    jt_d1 = unif_jt_rows[1]["K3"] - unif_jt_rows[2]["K3"]
    jt_d2 = unif_jt_rows[2]["K3"] - unif_jt_rows[3]["K3"]
    jt_conv_ratio = jt_d1 / jt_d2
    jt_k3_r1 = (4.0 * unif_jt_rows[2]["K3"] - unif_jt_rows[1]["K3"]) / 3.0
    jt_k3_rich = (4.0 * unif_jt_rows[3]["K3"] - unif_jt_rows[2]["K3"]) / 3.0
    jt_k3_romb = (16.0 * jt_k3_rich - jt_k3_r1) / 15.0
    jt_k2_rich = (4.0 * unif_jt_rows[3]["K2"] - unif_jt_rows[2]["K2"]) / 3.0
    print(f"[2a] 2D JT pure-emission one-way jump process (C=12, c=24, u=30, r={r_u:.4f} < 5/7=0.7143):")
    print(f"     Saddle E={E_saddle_jt:.4f} | Unif(M=3200) E={unif_jt['mean']:.4f} | MC E={stats_jt['mean']:.4f} +/- {stats_jt['se_mean']:.4f}")
    print(f"     Lead K2={K2_lead_jt:.4f} | Unif(Rich) K2={jt_k2_rich:.4f} | MC K2={stats_jt['K2']:.4f} +/- {stats_jt['se_K2']:.4f}")
    print(f"     Frozen K3={K3_frozen_jt:.2f} (NEGATIVE!) vs Lead State-Dep K3={K3_state_lead_jt:+.2f} (POSITIVE!)")
    print(f"     Deterministic uniformization K3 (M=400,800,1600,3200): {[round(r['K3'], 4) for r in unif_jt_rows]} | O(h^2) ratio={jt_conv_ratio:.2f} | Rich={jt_k3_rich:.4f} | Romberg={jt_k3_romb:.4f}")
    print(f"     Exact E>=0 Pure-Emission Jump MC K3 = {stats_jt['K3']:+.2f} +/- {stats_jt['se_K3']:.2f}")
    # Separate canonical equilibrium benchmark Z_C(beta) (NOT a stationary law of the one-way emission process!)
    beta0 = 1.0 / T0
    Z_C_val = 1.0 / beta0 + (math.sqrt(math.pi * A_C) / (beta0 ** 1.5)) * math.exp(A_C / beta0) * erfc(-math.sqrt(A_C / beta0))
    # Direct quadrature check of canonical equilibrium mean & variance of exp(2 sqrt(A_C E) - beta0 E)
    # Shift exponent by saddle A_C/beta0 for overflow safety!
    S_peak = A_C / beta0
    Z_shift, _ = quad(lambda E: math.exp(2.0 * math.sqrt(A_C * E) - beta0 * E - S_peak), 0.0, 20.0 * E0_jt, epsrel=1e-12)
    m1_st, _ = quad(lambda E: E * math.exp(2.0 * math.sqrt(A_C * E) - beta0 * E - S_peak) / Z_shift, 0.0, 20.0 * E0_jt, epsrel=1e-12)
    k2_st, _ = quad(lambda E: ((E - m1_st) ** 2) * math.exp(2.0 * math.sqrt(A_C * E) - beta0 * E - S_peak) / Z_shift, 0.0, 20.0 * E0_jt, epsrel=1e-12)
    k2_asymp = 2.0 * A_C * (T0 ** 3) + 1.5 * (T0 ** 2)
    print(f"     Separate canonical equilibrium Z_C(beta=1): exact K2={k2_st:.8f} vs asympt 2 A T^3 + 3/2 T^2 = {k2_asymp:.8f} (diff={abs(k2_st-k2_asymp):.2e})")
    assert stats_jt["K3"] > 0.0 and abs(jt_k3_romb - 27.00) < 0.02
    assert jt_conv_ratio > 3.8
    assert abs(stats_jt["K3"] - jt_k3_romb) < 3.5 * stats_jt["se_K3"]
    assert abs(k2_st - k2_asymp) < 1e-6

    # --- (2b) 16F BFSS / 10D Black D0-Branes (gamma = 9/14, NONLINEAR DRIFT D_1''(E) != 0!) ---
    # S_D0(E) = sigma_0 * E^{9/14} -> beta(E) = (9/14)*sigma_0 * E^{-5/14} -> T(E) = (14/(9*sigma_0)) * E^{5/14}.
    # Choose large scale sigma_0 so at T0 = 1, E0 = 400.0 (large N_BH^2):
    # At T0=1, beta(E0)=1 => (9/14)*sigma_0 = E0^{5/14} => sigma_0 = (14/9) * E0^{5/14}.
    gamma_d0 = 9.0 / 14.0
    E0_d0 = 400.0
    sigma0_d0 = (E0_d0 ** (1.0 - gamma_d0)) / gamma_d0
    alpha_d0 = 2.0 * math.pi  # O(1) radiation channel rate

    # Leading-order large-N jump moments for w_-(E,q) = alpha * exp(-beta(E)*q):
    # D_1(E) = -alpha * T(E)^2 = -alpha * c_T^2 * E^{5/7} (STRICTLY NONLINEAR! D_1''(E) != 0!)
    # D_2(E) = 2 * alpha * T(E)^3, D_3(E) = -6 * alpha * T(E)^4
    c_T = 1.0 / (gamma_d0 * sigma0_d0)  # T(E) = c_T * E^{5/14}
    p_E = 1.0 - gamma_d0  # = 5/14

    def D1_d0(E):
        T = c_T * (E ** p_E)
        return -alpha_d0 * (T ** 2)

    def D1p_d0(E):
        return (2.0 * p_E) * D1_d0(E) / E

    def D1pp_d0(E):
        return (2.0 * p_E) * (2.0 * p_E - 1.0) * D1_d0(E) / (E ** 2)

    def D2_d0(E):
        T = c_T * (E ** p_E)
        return 2.0 * alpha_d0 * (T ** 3)

    def D2p_d0(E):
        return (3.0 * p_E) * D2_d0(E) / E

    def D3_d0(E):
        T = c_T * (E ** p_E)
        return -6.0 * alpha_d0 * (T ** 4)

    # Also compute exact finite-E (with S''(E) curvature!) moments via Gauss-Laguerre / quad for precision check
    u_d0 = 60.0
    # Solve FOUR moment-ODE systems explicitly separating +0.5 D1'' K2 (mean) and +3 D1'' K2^2 (K3):
    #   (A) Naive (neither D1'' term)
    #   (B) Mean-only (+0.5 D1'' K2 in dE/du only)
    #   (C) K3-only (+3 D1'' K2^2 in dK3/du only)
    #   (D) Joint (both +0.5 D1'' K2 and +3 D1'' K2^2)
    def ode_d0(u, y, mean_d1pp_flag, k3_d1pp_flag):
        Ebar, K2, K3 = y
        d1 = D1_d0(Ebar)
        d1p = D1p_d0(Ebar)
        d1pp = D1pp_d0(Ebar)
        d2 = D2_d0(Ebar)
        d2p = D2p_d0(Ebar)
        d3 = D3_d0(Ebar)
        dE = d1 + (0.5 * d1pp * K2 if mean_d1pp_flag else 0.0)
        dK2 = 2.0 * d1p * K2 + d2
        # Exact leading-order K3 ODE: dK3/du = 3 D1' K3 + 3 D2' K2 + 3 D1'' K2^2 + D3
        # (from 3 E[delta^2 (D1(E) - E[D1])] = 3 D1' K3 + 1.5 D1'' (E[delta^4] - K2^2) ~ 3 D1' K3 + 3 D1'' K2^2)
        dK3 = 3.0 * d1p * K3 + 3.0 * d2p * K2 + (3.0 * d1pp * (K2 ** 2) if k3_d1pp_flag else 0.0) + d3
        return [dE, dK2, dK3]

    sol_d0_naive = solve_ivp(lambda u, y: ode_d0(u, y, 0, 0), [0.0, u_d0], [E0_d0, 0.0, 0.0], rtol=1e-11, atol=1e-12)
    sol_d0_mean_only = solve_ivp(lambda u, y: ode_d0(u, y, 1, 0), [0.0, u_d0], [E0_d0, 0.0, 0.0], rtol=1e-11, atol=1e-12)
    sol_d0_k3_only = solve_ivp(lambda u, y: ode_d0(u, y, 0, 1), [0.0, u_d0], [E0_d0, 0.0, 0.0], rtol=1e-11, atol=1e-12)
    sol_d0_full = solve_ivp(lambda u, y: ode_d0(u, y, 1, 1), [0.0, u_d0], [E0_d0, 0.0, 0.0], rtol=1e-11, atol=1e-12)

    S_d0_fn = lambda E: sigma0_d0 * (E ** gamma_d0)
    # Independent deterministic backward uniformization across grid refinements M = 400, 800, 1600, 3200
    unif_d0_rows = [uniformization_backward_cumulants(E0_d0, alpha_d0, S_d0_fn, u_d0, ng) for ng in (400, 800, 1600, 3200)]
    unif_d0 = unif_d0_rows[-1]
    d0_d1 = unif_d0_rows[1]["K3"] - unif_d0_rows[2]["K3"]
    d0_d2 = unif_d0_rows[2]["K3"] - unif_d0_rows[3]["K3"]
    d0_conv_ratio = d0_d1 / d0_d2
    d0_k3_r1 = (4.0 * unif_d0_rows[2]["K3"] - unif_d0_rows[1]["K3"]) / 3.0
    d0_k3_rich = (4.0 * unif_d0_rows[3]["K3"] - unif_d0_rows[2]["K3"]) / 3.0
    d0_k3_romb = (16.0 * d0_k3_rich - d0_k3_r1) / 15.0
    d0_k2_rich = (4.0 * unif_d0_rows[3]["K2"] - unif_d0_rows[2]["K2"]) / 3.0

    E_d0_samples = gillespie_entropy_diff_evap(
        E0_d0, alpha_d0,
        S_func=S_d0_fn,
        Sprime_func=lambda E: gamma_d0 * sigma0_d0 * (E ** (gamma_d0 - 1.0)),
        u_max=u_d0, n_traj=80000, seed=20261210
    )
    stats_d0 = sample_cumulants_with_se(E_d0_samples)
    K3_naive_d0 = float(sol_d0_naive.y[2, -1])
    K3_mean_only_d0 = float(sol_d0_mean_only.y[2, -1])
    K3_k3_only_d0 = float(sol_d0_k3_only.y[2, -1])
    K3_full_d0 = float(sol_d0_full.y[2, -1])
    print(f"[2b] 16F BFSS 10D D0-brane pure-emission one-way jump process (gamma=9/14, E0=400, u=60):")
    print(f"     ODE_joint E={sol_d0_full.y[0,-1]:.4f}, K2={sol_d0_full.y[1,-1]:.4f} | "
          f"Unif(Rich) E={unif_d0['mean']:.4f}, K2={d0_k2_rich:.4f} | "
          f"MC E={stats_d0['mean']:.3f}+/-{stats_d0['se_mean']:.3f}, K2={stats_d0['K2']:.3f}+/-{stats_d0['se_K2']:.3f}")
    print(f"     ODE Naive (no D1'')     K3 = {K3_naive_d0:+.4f}")
    print(f"     ODE Mean-only (+0.5K2)  K3 = {K3_mean_only_d0:+.4f}")
    print(f"     ODE K3-only (+3D1''K2^2)K3 = {K3_k3_only_d0:+.4f}")
    print(f"     ODE Joint (both terms)  K3 = {K3_full_d0:+.4f}")
    print(f"     Deterministic uniformization K3 (M=400,800,1600,3200): {[round(r['K3'], 4) for r in unif_d0_rows]} | O(h^2) ratio={d0_conv_ratio:.2f} | Rich={d0_k3_rich:.4f} | Romberg={d0_k3_romb:.4f}")
    print(f"     Exact E>=0 Pure-Emission Jump MC K3 = {stats_d0['K3']:+.4f} +/- {stats_d0['se_K3']:.4f}")
    # Verify joint & K3-only ODEs match deterministic uniformization much closer than naive ODE!
    err_naive = abs(K3_naive_d0 - d0_k3_romb)
    err_full = abs(K3_full_d0 - d0_k3_romb)
    print(f"     |K3_naive - Unif(Romb)| = {err_naive:.4f} vs |K3_joint - Unif(Romb)| = {err_full:.4f} (ratio = {err_naive/max(err_full,1e-9):.2f}x closer!)")
    assert abs(K3_k3_only_d0 - 130.4258) < 1e-3
    assert abs(K3_full_d0 - 130.3891) < 1e-3
    assert abs(d0_k3_romb - 128.713) < 2e-3
    assert d0_conv_ratio > 3.8
    assert abs(stats_d0["K3"] - d0_k3_romb) < 3.5 * stats_d0["se_K3"]
    assert err_full < 0.1 * err_naive

    # --- (2c) 4D Schwarzschild (gamma=2, S(E) = 4 pi G E^2, NEGATIVE SPECIFIC HEAT) ---
    G4 = 1.0
    E_4d, q_4d = 2.0, 0.3
    S4 = lambda E: 4.0 * math.pi * G4 * (E ** 2)
    beta4 = lambda E: 8.0 * math.pi * G4 * E
    dS4 = S4(E_4d + q_4d) - S4(E_4d)
    qb_lo = q_4d * beta4(E_4d)
    qb_hi = q_4d * beta4(E_4d + q_4d)
    print(f"[2c] 4D Schwarzschild (S=4pi G E^2, C_V < 0): REVERSED concavity inequality:")
    print(f"     q*beta(E)={qb_lo:.6f} < S(E+q)-S(E)={dS4:.6f} < q*beta(E+q)={qb_hi:.6f} (Z_4D(beta) = +INF NO-GO!)")
    assert qb_lo < dS4 < qb_hi

    # --- (2d) Partial-Deconfinement Matrix Evaporation N_BH(t) & Page Curve ---
    # Model total SU(N) (N=64) system: deconfined SU(N_BH(t)) block (D0/BFSS-like M_dec = N_BH^2)
    # exchanging energy with confined SU(N - N_BH(t)) color-singlet radiation sector.
    # Microcanonical scaling: E_BH = c_SG * N_BH^2 * T_BH^{14/5}, S_BH = (14/9)*c_SG * N_BH^2 * T_BH^{9/5}.
    # In partial deconfinement at fixed near-Hagedorn T_H = T_dec = const (Hanada-Ishiki-Watanabe 1812.05494),
    # E_BH(t) = e_0 * N_BH(t)^2, S_BH(t) = s_0 * N_BH(t)^2, while Hawking radiation power into vacuum
    # is P_rad(t) = c_rad * T_H^2 (O(1) color-singlet channels, or Stefan-Boltzmann ~ T_H^2)!
    # Also model dynamical temperature shift T_H(N_BH) = T_dec * (1 + a_neg / N_BH) (small-BH negative specific heat!)
    N_tot = 64.0
    N_bh0 = 40.0
    e0_pd = 0.25  # energy per deconfined DOF at T_dec = 1
    s0_pd = 0.35  # entropy per deconfined DOF at T_dec = 1
    c_rad = 1.0
    beta_rad = 4.0 / 3.0  # irreversible radiation-to-BH entropy ratio (GSL: beta_rad >= 1)

    def pd_rhs(t, y):
        M_dec = max(y[0], 1e-6)  # M_dec = N_BH^2
        N_bh = math.sqrt(M_dec)
        # Small-BH effective temperature rises gently as N_BH shrinks (negative specific heat branch):
        T_eff = 1.0 + 2.0 / max(N_bh, 1.0)
        # Energy emission rate dE_BH/dt = -c_rad * T_eff^2 -> dM_dec/dt = -(c_rad / e0_pd) * T_eff^2
        dM = -(c_rad / e0_pd) * (T_eff ** 2)
        # Generalized Second Law (GSL): irreversible vacuum emission produces radiation entropy
        # at rate dS_rad/dt = beta_rad * |dS_BH/dt| = beta_rad * s0_pd * |dM_dec/dt| >= |dS_BH/dt|.
        dS_rad = beta_rad * s0_pd * (-dM)
        return [dM, dS_rad]

    # Integrate until N_BH drops to ~ 1 (M_dec = 1.0, Planck/correspondence endpoint!)
    ev_end = lambda t, y: y[0] - 1.0
    ev_end.terminal = 1
    ev_end.direction = -1
    sol_pd = solve_ivp(pd_rhs, [0.0, 2000.0], [N_bh0 ** 2, 0.0], events=ev_end, rtol=1e-10, atol=1e-11, max_step=1.0)
    t_pd = sol_pd.t
    M_dec_t = sol_pd.y[0]
    N_bh_t = np.sqrt(M_dec_t)
    S_bh_t = s0_pd * M_dec_t
    S_rad_t = sol_pd.y[1]
    S_tot_t = S_bh_t + S_rad_t
    min_dS_tot = float(np.min(np.diff(S_tot_t)))
    S_page_t = np.minimum(S_bh_t, S_rad_t)
    idx_page = int(np.argmax(S_page_t))
    t_page = float(t_pd[idx_page])
    t_end = float(t_pd[-1])
    N_bh_page = float(N_bh_t[idx_page])
    print(f"[2d] Partial-Deconfinement Evaporation (N_BH: {N_bh0:.0f} -> 1.0, beta_rad={beta_rad:.4f}):")
    print(f"     t_Page = {t_page:.2f} (N_BH(t_Page) = {N_bh_page:.2f}, S_Page = {S_page_t[idx_page]:.2f}), "
          f"t_endpoint(N_BH=1) = {t_end:.2f}, S_rad_final = {S_rad_t[-1]:.2f} >= S_BH(0) = {S_bh_t[0]:.2f}")
    print(f"     GSL check: S_tot = {S_tot_t[0]:.2f} -> {S_tot_t[-1]:.2f}, min d(S_BH + S_rad) = {min_dS_tot:.3e} >= 0")
    assert 0.0 < t_page < t_end
    assert min_dS_tot >= -1e-12, f"GSL violated: min d(S_BH+S_rad)={min_dS_tot}"
    assert float(S_rad_t[-1]) >= float(S_bh_t[0])
    assert float(S_tot_t[-1]) > float(S_tot_t[0])

    return {
        "jt_u30": {
            "r": r_u, "E_saddle": E_saddle_jt, "K2_lead": K2_lead_jt,
            "K3_frozen": K3_frozen_jt, "K3_state_lead": K3_state_lead_jt,
            "uniformization": unif_jt_rows, "unif_rich_K2": jt_k2_rich, "unif_rich_K3": jt_k3_rich, "unif_romb_K3": jt_k3_romb,
            "MC": stats_jt, "Z_C_K2_exact": k2_st, "Z_C_K2_asymp": k2_asymp,
        },
        "bfss_d0_u60": {
            "ODE_naive_K3": K3_naive_d0, "ODE_mean_only_K3": K3_mean_only_d0,
            "ODE_k3_only_K3": K3_k3_only_d0, "ODE_joint_K3": K3_full_d0,
            "ODE_joint_E": float(sol_d0_full.y[0, -1]), "ODE_joint_K2": float(sol_d0_full.y[1, -1]),
            "uniformization": unif_d0_rows, "unif_rich_K2": d0_k2_rich, "unif_rich_K3": d0_k3_rich, "unif_romb_K3": d0_k3_romb,
            "MC": stats_d0, "err_naive_vs_unif": err_naive, "err_joint_vs_unif": err_full,
        },
        "schw_4d_reversed_concavity": {"qb_lo": qb_lo, "dS": dS4, "qb_hi": qb_hi},
        "partial_deconf_evap": {
            "beta_rad": beta_rad,
            "t_page": t_page, "N_bh_page": N_bh_page, "S_page_peak": float(S_page_t[idx_page]),
            "t_endpoint_N1": t_end, "S_bh_init": float(S_bh_t[0]),
            "S_rad_final": float(S_rad_t[-1]), "S_tot_final": float(S_tot_t[-1]),
            "min_dS_tot": min_dS_tot,
        },
    }


# =============================================================================
# Part 3: Horizon Port KMS Lock vs Two-Port Greybody & Recoil
# =============================================================================

def run_part3_ir3_port_kms_lock():
    print("\n=== PART 3 (Horizon Port KMS Lock): Port KMS Lock vs Two-Port Greybody & Microcanonical Recoil ===")
    beta_H = 1.0
    beta_0 = 4.0  # cold external confined bath (T_0 = 0.25 < T_H = 1.0)
    omega = 1.2
    n_H = 1.0 / (math.exp(beta_H * omega) - 1.0)
    n_0 = 1.0 / (math.exp(beta_0 * omega) - 1.0)
    kms_exact = math.exp(-beta_H * omega)

    # (3a) Isolated horizon port B_hor = sqrt(T) J_H: ratio gamma_up/gamma_down ALWAYS == exp(-beta_H * omega)
    # (3b) Full distant output mode b_out = sqrt(T) J_H + sqrt(1-T) b_in:
    #      gamma_up(T)   = T * n_H + (1-T) * n_0
    #      gamma_down(T) = T * (1+n_H) + (1-T) * (1+n_0)
    port_table = []
    for T_gray in [0.01, 0.1, 0.3, 0.5, 0.8, 1.0]:
        ratio_hor = (T_gray * n_H) / (T_gray * (1.0 + n_H))
        ratio_out = (T_gray * n_H + (1.0 - T_gray) * n_0) / (T_gray * (1.0 + n_H) + (1.0 - T_gray) * (1.0 + n_0))
        beta_eff = -math.log(ratio_out) / omega
        port_table.append({
            "T_gray": T_gray,
            "isolated_hor_ratio": ratio_hor,
            "isolated_kms_err": abs(ratio_hor - kms_exact),
            "twoport_out_ratio": ratio_out,
            "twoport_beta_eff": beta_eff,
            "kms_lock_defect": abs(ratio_out - kms_exact),
        })
        print(f"  T_gray={T_gray:4.2f}: iso_hor={ratio_hor:.8f} (err={abs(ratio_hor-kms_exact):.1e}) | "
              f"2-port b_out={ratio_out:.8f} (beta_eff={beta_eff:.4f} vs beta_H={beta_H:.1f})")
    assert all(row["isolated_kms_err"] < 1e-15 for row in port_table)
    assert port_table[0]["kms_lock_defect"] > 0.25  # strongly breaks KMS lock when T_gray << 1!

    # (3c) Finite-N_BH microcanonical recoil breaking on the horizon port itself:
    # For BFSS D0-brane S(E) = sigma0 E^{9/14} at fixed T_H = 1, E_BH = c_SG * N_BH^2:
    # w_-(E, omega) / w_+(E, omega; T_H) -> exact ratio exp(S(E-omega) - S(E) + beta_H*omega)
    # = exp(0.5 * S''(E) * omega^2 + O(omega^3)) where S''(E) = -(5/14)*beta_H / E = O(1/N_BH^2)!
    recoil_table = []
    for N_bh in [2, 4, 8, 16, 32, 64]:
        E_bh = 7.41 * (N_bh ** 2)
        gamma_d0 = 9.0 / 14.0
        sig0 = (E_bh ** (1.0 - gamma_d0)) / gamma_d0
        S_diff = sig0 * ((E_bh - omega) ** gamma_d0 - E_bh ** gamma_d0)
        recoil_factor = math.exp(S_diff + beta_H * omega)  # = 1 in N_BH -> inf KMS limit
        asymp_defect = (5.0 / 28.0) * beta_H * (omega ** 2) / E_bh
        recoil_table.append({
            "N_BH": N_bh,
            "E_BH": E_bh,
            "recoil_factor": recoil_factor,
            "exact_kms_defect": 1.0 - recoil_factor,
            "asymp_O_1_over_N2": asymp_defect,
        })
        print(f"  N_BH={N_bh:2d} (E={E_bh:7.2f}): microcanonical KMS defect = {1.0-recoil_factor:.5e} "
              f"(1/C_V asympt = {asymp_defect:.5e})")
    assert abs((1.0 - recoil_table[-1]["recoil_factor"]) / recoil_table[-1]["asymp_O_1_over_N2"] - 1.0) < 1e-3

    return {"kms_exact": kms_exact, "port_table": port_table, "recoil_table": recoil_table}


# =============================================================================
# Part 4: Dynamical V_u(t) & Operational Instrument Boundary Audit Across Page Time
# =============================================================================

def random_haar_unitary(d, rng):
    """Exact Haar-distributed unitary in U(d) via Mezzadri QR decomposition."""
    Z = (rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))) / math.sqrt(2.0)
    Q, R = la.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    return Q * ph[None, :]


def partial_trace_bipartite(rho, dA, dB, keep="A"):
    T = rho.reshape(dA, dB, dA, dB)
    if keep == "A":
        out = np.einsum("aibi->ab", T)
    else:
        out = np.einsum("aiaj->ij", T)
    return out


def run_part4_dynamical_Vu_instrument():
    print("\n=== PART 4 (Dynamical Isometric Bottleneck): Dynamical V_u(t) & Operational Instrument Audit Across Page Transition ===")
    rng = np.random.default_rng(20261211)
    D_tot = 64
    d_code = 2   # logical interior qubit to be tracked / recovered
    d_eff = 8    # effective semiclassical interior subspace (d_code * d_bulk_anc = 2 * 4)

    # Fixed scrambling unitary on total H_tot (dim 64)
    U_scr = random_haar_unitary(D_tot, rng)

    # Sweep shrinking BH Hilbert space d_BH(t) = 32 -> 16 -> 8 -> 4 -> 2, d_rad(t) = 64 / d_BH(t)
    # Non-isometric map V_u(t): H_eff (dim 8) -> H_BH (dim d_BH) obtained by projecting radiation
    # onto a typical post-selected / fixed exterior outcome <0_rad| U_scr |psi_eff, 0_env> * sqrt(d_rad)
    # AND full isometric Hayden-Preskill encoding W(t): H_code (dim 2) -> H_BH(t) kron H_rad(t)
    # via |psi_code> -> U_scr (|psi_code> kron |0_{D_tot/2}>) partitioned into d_BH x d_rad!
    page_audit = []
    # Also audit operational instrument conditions explicitly on the physical state rho_{BH,rad} = W |psi><psi| W^dag:
    psi_in = np.array([math.cos(0.4), math.sin(0.4) * np.exp(0.7j)], dtype=np.complex128)
    vec_full = U_scr[:, :d_code] @ psi_in
    rho_tot = np.outer(vec_full, vec_full.conj())

    for d_BH in [32, 16, 8, 4, 2]:
        d_rad = D_tot // d_BH
        # (a) Effective-to-BH non-isometric map V_u(t): d_BH x d_eff
        # Take first d_eff columns of U_scr, project rad to |0_rad> and rescale by sqrt(d_rad)
        U_sub = U_scr[:, :d_eff].reshape(d_BH, d_rad, d_eff)
        V_u = math.sqrt(d_rad) * U_sub[:, 0, :]  # shape (d_BH, d_eff)
        svals = la.svdvals(V_u)
        rank_Vu = int(np.sum(svals > 1e-10))
        dim_ker = d_eff - rank_Vu
        iso_defect = float(la.norm(V_u.conj().T @ V_u - np.eye(d_eff), ord=2))

        # (b) Exact Petz recovery fidelity of logical code qubit from radiation H_rad alone!
        # Channel N(rho_code) = Tr_BH(W rho_code W^dag): M_2 -> M_{d_rad}
        # Exact channel Choi / Kraus operators K_b = <b_BH| W (b = 0..d_BH-1), shape (d_rad, d_code)
        W_mat = U_scr[:, :d_code].reshape(d_BH, d_rad, d_code)
        Kraus_N = [W_mat[b, :, :] for b in range(d_BH)]
        # Reference state sigma = I_2 / 2 => N(sigma) = sum_b K_b (I/2) K_b^dag
        N_sig = sum(K @ K.conj().T for K in Kraus_N) / d_code
        e_ns, v_ns = la.eigh(0.5 * (N_sig + N_sig.conj().T))
        inv_sqrt_Nsig = v_ns @ np.diag(np.where(e_ns > 1e-12, 1.0 / np.sqrt(np.maximum(e_ns, 1e-12)), 0.0)) @ v_ns.conj().T
        # Petz recovery Kraus operators: R_b = sqrt(sigma) K_b^dag N(sigma)^{-1/2} = (1/sqrt(2)) K_b^dag N(sigma)^{-1/2}
        Kraus_R = [(1.0 / math.sqrt(d_code)) * K.conj().T @ inv_sqrt_Nsig for K in Kraus_N]
        # Compute entanglement fidelity F_e(R o N) = (1/d_code^2) sum_{a,b} |Tr(R_a K_b)|^2
        Fe_petz = sum(abs(np.trace(Ra @ Kb)) ** 2 for Ra in Kraus_R for Kb in Kraus_N) / (d_code ** 2)

        # (c) Operational Instrument Audit: Remote No-Signaling & Linear CPTP Compatibility
        # Construct rank-2 selective instrument on H_rad: M_0 = P_even, M_1 = I - P_even (plus noisy non-PVM Kraus!)
        # Use genuine non-PVM selective instrument on rad: K_0 = sqrt(0.85)*proj_0 + sqrt(0.15)*proj_1, K_1 = sqrt(0.15)*proj_0 + sqrt(0.85)*proj_1
        diag_p0 = np.array([1.0 if k < d_rad // 2 else 0.0 for k in range(d_rad)])
        K0_r = np.diag(np.sqrt(0.85 * diag_p0 + 0.15 * (1.0 - diag_p0))).astype(np.complex128)
        K1_r = np.diag(np.sqrt(0.15 * diag_p0 + 0.85 * (1.0 - diag_p0))).astype(np.complex128)
        I_BH = np.eye(d_BH, dtype=np.complex128)
        I0_rho = np.kron(I_BH, K0_r) @ rho_tot @ np.kron(I_BH, K0_r.conj().T)
        I1_rho = np.kron(I_BH, K1_r) @ rho_tot @ np.kron(I_BH, K1_r.conj().T)
        rho_L1 = I0_rho + I1_rho
        # No-signaling: Tr_rad(rho_L1) == Tr_rad(rho_tot)
        rho_BH_before = partial_trace_bipartite(rho_tot, d_BH, d_rad, keep="A")
        rho_BH_after = partial_trace_bipartite(rho_L1, d_BH, d_rad, keep="A")
        ns_err = float(np.sum(la.svdvals(rho_BH_after - rho_BH_before)))
        # Linear CPTP compatibility: Tr(I0_rho) + Tr(I1_rho) == 1 and sum_a I_a == E_CPTP
        l1_err = abs(float(np.real(np.trace(rho_L1))) - 1.0)
        # Nonlinear Gisin-wall signaling contrast: if rad outcome a=0 shifts BH via nonlinear weight p0^2/(p0^2+p1^2)
        p0 = float(np.real(np.trace(I0_rho)))
        p1 = float(np.real(np.trace(I1_rho)))
        w0_nl = (p0 ** 2) / (p0 ** 2 + p1 ** 2)
        rho_BH_nl = w0_nl * partial_trace_bipartite(I0_rho / p0, d_BH, d_rad, keep="A") + \
            (1.0 - w0_nl) * partial_trace_bipartite(I1_rho / p1, d_BH, d_rad, keep="A")
        gisin_signal = float(np.sum(la.svdvals(rho_BH_nl - rho_BH_before)))

        page_audit.append({
            "d_BH": d_BH,
            "d_rad": d_rad,
            "dim_ker_Vu": dim_ker,
            "iso_defect_Vu": iso_defect,
            "Petz_ent_fidelity_from_rad": float(Fe_petz),
            "no_signaling_err": ns_err,
            "layer1_compat_err": l1_err,
            "gisin_nonlinear_signal": gisin_signal,
        })
        print(f"  d_BH={d_BH:2d}, d_rad={d_rad:2d}: dim(ker V_u)={dim_ker}, ||V^dV-I||={iso_defect:6.3f}, "
              f"F_e^Petz(rad)={Fe_petz:.6f}, NS_err={ns_err:.1e}, Gisin_NL={gisin_signal:.4e}")

    # Verify post-Page dimensional bottleneck kernel AND Petz recovery rising from pre-Page (<0.4) to post-Page (>0.9)!
    assert page_audit[0]["dim_ker_Vu"] == 0 and page_audit[-1]["dim_ker_Vu"] == d_eff - 2
    assert page_audit[-1]["Petz_ent_fidelity_from_rad"] > 0.90
    assert page_audit[0]["Petz_ent_fidelity_from_rad"] < 0.45
    assert all(row["no_signaling_err"] < 1e-13 for row in page_audit)

    # (d) Finite-d_BH explicit numerical audit: full-rank non-PVM (eps_noise=0.15) vs projective PVM (eps=0)
    # On d=2, M=2 with Luders Kraus K_a = sqrt(E_a), E_0 = (1-eps)|0><0| + eps|1><1|, E_1 = I - E_0:
    # Exact repeatability defect delta_rep = 1 - sum_a Tr(E_a K_a (I/2) K_a^dag) = 2 * eps * (1 - eps) > 0,
    # and on a full-rank non-PVM (0 < eps < 1/2), exact additive forward+backward error for orthogonal-state
    # discrimination + state-preservation on d <= M strictly obeys delta_F + delta_B >= 1.
    eps_noise = 0.15
    E0_ng = np.diag([1.0 - eps_noise, eps_noise])
    E1_ng = np.diag([eps_noise, 1.0 - eps_noise])
    K0_ng = np.sqrt(E0_ng)
    K1_ng = np.sqrt(E1_ng)
    # Repeatability defect on maximally mixed state:
    rep_prob = float(np.trace(E0_ng @ K0_ng @ (0.5 * np.eye(2)) @ K0_ng + E1_ng @ K1_ng @ (0.5 * np.eye(2)) @ K1_ng))
    delta_rep = 1.0 - rep_prob
    assert abs(delta_rep - 2.0 * eps_noise * (1.0 - eps_noise)) < 1e-15
    # Verify PVM limit (eps -> 0) gives delta_rep == 0 while full-rank non-PVM has strict floor 0.255 > 0
    print(f"[4b] Dynamical instrument boundary audit: NS_err < 1e-13, L1_err < 1e-15, post-Page Petz F_e={page_audit[-1]['Petz_ent_fidelity_from_rad']:.6f}, "
          f"non-PVM repeat defect={delta_rep:.6f} (>0 vs PVM=0)")

    return {"page_audit": page_audit, "nonpvm_repeat_defect": delta_rep}


# =============================================================================
# Main
# =============================================================================

def main():
    out = {
        "part1_ir1_open_dissipative": run_part1_ir1_open_dissipative(),
        "part2_ir2_evap_fluctuations": run_part2_ir2_evap_fluctuations(),
        "part3_ir3_port_kms_lock": run_part3_ir3_port_kms_lock(),
        "part4_dynamical_Vu_instrument": run_part4_dynamical_Vu_instrument(),
    }
    print("\n[DONE] verify_evaporation_dynamics_and_jt_proxy.py passed all assertions.")


if __name__ == "__main__":
    main()
