#!/usr/bin/env python3
"""
[Appendix Proxy Control] Objective Collapse Experimental Falsifiability Map:
  (1A) Deterministic Nonlinear Collapse No-Go (Gisin 1989 / Bassi-Hejazi 1411.1768):
       Schrodinger-Newton / Weinberg cubic nonlinearity vs exact EPR signaling advantage
       P_sig - 1/2 = (1/2) Delta_NL > 0 (d=2 and d=3) vs linear CPTP control.
  (1B) Exact KMS Thermal Detailed-Balance Heating Theorem & Degenerate-Kernel Reconciliation:
       SymPy proof + numerical verification of dE/dt(omega_beta) >= 0 (= 0 iff [H, L]=0)
       for Hermitian GKSL localization, 3-level degenerate zero-heating reconciliation,
       colored/non-Markovian classical-noise KMS asymmetry S(+w)=S(-w) != e^{beta w},
       and dissipative CSL (Smirne-Bassi 1408.6446) single-temperature Hawking sweep failure.
  (1C) HSMI Modular-Covariance Obstruction & Exact SymPy Continuum CSL/DP Heating Laws:
       First-principles SymPy derivation of dE_CSL/dt = 3 hbar^2 lambda / (4 m_0 r_C^2) and
       dE_DP/dt = hbar G m / (4 sqrt(pi) R_0^3), plus finite-dim modular-flow commutator defect.
  (1D) Oppenheim Post-Quantum Classical Gravity (2203.01982) SDP Positivity Trade-Off:
       CVXPY/CLARABEL Schur-complement certification 4 D_2 >= D_1 D_0^{-1} D_1^dag (scalar & 3x3)
       showing negative Choi eigenvalues for 4 D_2 D_0 < 1 and double-sided squeeze.
  (1E) Quantitative Experimental Parameter-Space Map & Honest Model-Scope Audit:
       Exact SI heating rates, QED bremsstrahlung cross-check, & exclusion ratios for DP
       (XENONnT PRL 136, 120201 (2026) [arXiv:2506.05507, DOI 10.1103/2jm3-4976] R_0 > 4.5e-10 m,
       historical Majorana 2202.01343 + Erratum PRL 130, 239902 (2023), Donadi 2111.13490),
       white m-p Markovian CSL (XENONnT 2026 lam/r_C^2 < 3.7e-3 s^-1 m^-2 EXCLUDING canonical
       white m-p GRW; historical Majorana 2202.01343 4.94e-1 s^-1 m^-2, Donadi EPJC 2107.11237,
       Piscicchia PRL 2024 atomic-spectrum caveat, LISA Pathfinder 1606.04581 single-experiment
       ratio, Vinante 2002.09782, Fein 2019), explicitly scoping non-exclusion of colored,
       dissipative, or general non-mass-proportional GRW models vs linear CPTP boundary.

Run in WSL2 Ubuntu-24.04 (stdout-only, zero disk writes):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
        python3 -u -B -W error scripts/verify_proxy_appendix_collapse_falsifiability.py
"""

import math
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import cvxpy as cp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, expm


# =============================================================================
# Linear algebra helpers
# =============================================================================

def trace_norm(A: np.ndarray) -> float:
    return float(np.sum(np.linalg.svd(A, compute_uv=False)))


def trace_dist(rho: np.ndarray, sigma: np.ndarray) -> float:
    return 0.5 * trace_norm(rho - sigma)


def vn_entropy(rho: np.ndarray) -> float:
    e = eigh(0.5 * (rho + rho.conj().T), eigvals_only=True)
    e = e[e > 1e-15]
    return float(-np.sum(e * np.log(e)))


def rel_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    er, _ = eigh(0.5 * (rho + rho.conj().T))
    es, vs = eigh(0.5 * (sigma + sigma.conj().T))
    er_pos = er[er > 1e-15]
    s_rho = float(-np.sum(er_pos * np.log(er_pos)))
    es_pos = np.maximum(es, 1e-300)
    log_s = vs @ np.diag(np.log(es_pos)) @ vs.conj().T
    val = -s_rho - float(np.real(np.trace(rho @ log_s)))
    return float(max(0.0, val))


def gibbs_state(H: np.ndarray, beta: float) -> np.ndarray:
    e, v = eigh(0.5 * (H + H.conj().T))
    e_shift = e - np.min(e)
    w = np.exp(-beta * e_shift)
    w /= np.sum(w)
    return v @ np.diag(w) @ v.conj().T


def gksl_dissipator(rho: np.ndarray, Ls: list, gammas: list) -> np.ndarray:
    out = np.zeros_like(rho, dtype=complex)
    for L, g in zip(Ls, gammas):
        Ld = L.conj().T
        LdL = Ld @ L
        out += g * (L @ rho @ Ld - 0.5 * (LdL @ rho + rho @ LdL))
    return out


# =============================================================================
# Section 1A: Deterministic Nonlinear Collapse No-Go (Gisin / Bassi-Hejazi)
# =============================================================================

def run_section_1a():
    print("=" * 78)
    print("SECTION 1A: Deterministic Nonlinear Collapse No-Go (Gisin / Bassi-Hejazi)")
    print("=" * 78)

    # Nonlinear Schrodinger-Newton / Weinberg mean-field evolution:
    #   drho/dt = -i [H_0 + g * Tr(A rho) * A, rho]
    # Note: strictly norm-preserving, trace-preserving, purity-preserving on pure states,
    # yet NON-AFFINE on convex mixtures => breaks remote no-signaling on EPR pairs!
    def evolve_nl(rho0, H0, A, g_nl, T_end=1.0):
        d = rho0.shape[0]

        def rhs(_t, y_flat):
            rho = (y_flat[: d * d] + 1j * y_flat[d * d :]).reshape(d, d)
            mean_A = float(np.real(np.trace(A @ rho)))
            H_eff = H0 + g_nl * mean_A * A
            drho = -1j * (H_eff @ rho - rho @ H_eff)
            return np.concatenate([drho.real.ravel(), drho.imag.ravel()])

        y0 = np.concatenate([rho0.real.ravel(), rho0.imag.ravel()])
        sol = solve_ivp(rhs, (0.0, T_end), y0, method="DOP853", rtol=1e-12, atol=1e-14)
        assert sol.success
        yf = sol.y[:, -1]
        rho_f = (yf[: d * d] + 1j * yf[d * d :]).reshape(d, d)
        return 0.5 * (rho_f + rho_f.conj().T)

    # 1. Qubit (d=2) EPR steering protocol:
    #    Shared maximally entangled state |Phi+> = (|00> + |11>)/sqrt(2).
    #    Alice measures either Z (preparing ensemble {1/2 |0><0|, 1/2 |1><1|})
    #    or X (preparing ensemble {1/2 |+><+|, 1/2 |-><-|}) -> identical Bob reduced state I/2!
    #    Bob applies local evolution Phi_NL to his subsystem; if Phi_NL is nonlinear,
    #    rho_B^(Z) = 1/2 Phi(|0>) + 1/2 Phi(|1>) != rho_B^(X) = 1/2 Phi(|+>) + 1/2 Phi(|->),
    #    enabling superluminal signaling with optimal Helstrom success P_sig = 1/2 + 1/2 D_tr!
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    H0_2 = 0.7 * sx + 0.3 * sy
    A_2 = sz

    ket0 = np.array([1, 0], dtype=complex)
    ket1 = np.array([0, 1], dtype=complex)
    ketp = np.array([1, 1], dtype=complex) / math.sqrt(2.0)
    ketm = np.array([1, -1], dtype=complex) / math.sqrt(2.0)
    ens_Z = [np.outer(ket0, ket0.conj()), np.outer(ket1, ket1.conj())]
    ens_X = [np.outer(ketp, ketp.conj()), np.outer(ketm, ketm.conj())]

    for g_val in [0.0, 0.25, 0.50, 1.00]:
        rhoB_Z = 0.5 * (evolve_nl(ens_Z[0], H0_2, A_2, g_val) + evolve_nl(ens_Z[1], H0_2, A_2, g_val))
        rhoB_X = 0.5 * (evolve_nl(ens_X[0], H0_2, A_2, g_val) + evolve_nl(ens_X[1], H0_2, A_2, g_val))
        rhoB_mix = evolve_nl(0.5 * np.eye(2, dtype=complex), H0_2, A_2, g_val)
        d_sig = trace_dist(rhoB_Z, rhoB_X)
        d_nl_Z = trace_dist(rhoB_Z, rhoB_mix)
        # Explicit optimal Helstrom POVM {Pi_+, Pi_-} on eigenbasis of (rhoB_Z - rhoB_X):
        evals, evecs = eigh(rhoB_Z - rhoB_X)
        Pi_plus = evecs[:, evals >= 0] @ evecs[:, evals >= 0].conj().T
        Pi_minus = np.eye(2, dtype=complex) - Pi_plus
        p_sig_helstrom = 0.5 * float(np.real(np.trace(Pi_plus @ rhoB_Z) + np.trace(Pi_minus @ rhoB_X)))
        p_sig_formula = 0.5 + 0.5 * d_sig
        assert abs(p_sig_helstrom - p_sig_formula) < 1e-13
        if g_val == 0.0:
            assert d_sig < 1e-14 and d_nl_Z < 1e-14
        else:
            assert d_sig > 1e-3 and p_sig_helstrom > 0.5
        print(f"  [d=2 NL g={g_val:.2f}] D_tr(rho_Z, rho_X)={d_sig:.8f}, "
              f"Delta_NL(Z vs I/2)={d_nl_Z:.8f}, P_sig(Helstrom)={p_sig_helstrom:.8f}")

    # 2. Qutrit (d=3) EPR signaling verification (computational vs Fourier-transformed basis):
    omega = np.exp(2j * math.pi / 3.0)
    dft_3 = np.array([[1, 1, 1], [1, omega, omega**2], [1, omega**2, omega]], dtype=complex) / math.sqrt(3.0)
    H0_3 = np.array([[0.0, 0.6, 0.2j], [0.6, 0.4, 0.5], [-0.2j, 0.5, 0.9]], dtype=complex)
    A_3 = np.diag([1.0, 0.0, -1.0]).astype(complex)
    ens_comp3 = [np.outer(np.eye(3)[k], np.eye(3)[k]) for k in range(3)]
    ens_four3 = [np.outer(dft_3[:, k], dft_3[:, k].conj()) for k in range(3)]
    rho3_C = sum(evolve_nl(r, H0_3, A_3, 0.8) for r in ens_comp3) / 3.0
    rho3_F = sum(evolve_nl(r, H0_3, A_3, 0.8) for r in ens_four3) / 3.0
    d_sig_3 = trace_dist(rho3_C, rho3_F)
    p_sig_3 = 0.5 + 0.5 * d_sig_3
    assert d_sig_3 > 0.05
    print(f"  [d=3 NL g=0.80] D_tr(comp, Fourier)={d_sig_3:.8f}, P_sig={p_sig_3:.8f} > 0.5 (signaling no-go)")


# =============================================================================
# Section 1B: Exact KMS Detailed-Balance Heating Theorem & Degenerate-Kernel Reconciliation
# =============================================================================

def run_section_1b():
    print("\n" + "=" * 78)
    print("SECTION 1B: Exact KMS Heating Theorem, Degenerate Kernel & Non-Markovian/Dissipative Tests")
    print("=" * 78)

    # 1. Exact SymPy proof of pairwise symmetrization identity for Hermitian L (3-level symbolic check)
    E0, E1, E2, b = sp.symbols("E0 E1 E2 beta", real=True, positive=True)
    w_01, w_02, w_12 = sp.symbols("w_01 w_02 w_12", real=True, nonnegative=True)
    Es = [E0, E1, E2]
    ws = [[0, w_01, w_02], [w_01, 0, w_12], [w_02, w_12, 0]]
    ps = [sp.exp(-b * E) for E in Es]
    Z = sum(ps)
    # Direct master-equation trace Tr(H D(omega_beta)) = sum_{n,m} w_{nm} (E_m - E_n) p_n / Z
    direct = sum(ws[n][m] * (Es[m] - Es[n]) * ps[n] for n in range(3) for m in range(3)) / Z
    symm = sp.Rational(1, 2) * sum(
        ws[n][m] * (Es[m] - Es[n]) * (ps[n] - ps[m]) for n in range(3) for m in range(3)
    ) / Z
    diff_sym = sp.simplify(direct - symm)
    assert diff_sym == 0
    print(f"  [SymPy KMS Heating Identity] direct - symmetrized = {diff_sym} (EXACT)")

    # 2. 1D Truncated Harmonic Oscillator (N=12) with discretized Gaussian CSL localizers
    #    M_k = (2 pi r_C^2)^{-1/4} exp(-(q - x_k)^2 / (2 r_C^2)) = M_k^dag
    N = 12
    a_ann = np.zeros((N, N), dtype=complex)
    for n in range(1, N):
        a_ann[n - 1, n] = math.sqrt(n)
    q_op = (a_ann + a_ann.conj().T) / math.sqrt(2.0)
    H_ho = np.diag([n + 0.5 for n in range(N)]).astype(complex)
    r_C = 1.2
    xs = np.linspace(-4.5, 4.5, 19)
    dx = float(xs[1] - xs[0])
    # Gaussian CSL localizers on x-grid: L_k = sqrt(dx) * g(q - x_k)
    evals_q, Uq = eigh(q_op)
    Ls_csl = []
    for xk in xs:
        diag_g = np.exp(-((evals_q - xk) ** 2) / (2.0 * r_C**2)) / ((math.pi * r_C**2) ** 0.25)
        Lk = math.sqrt(dx) * (Uq @ np.diag(diag_g) @ Uq.conj().T)
        Ls_csl.append(0.5 * (Lk + Lk.conj().T))
    lam_csl = 0.1
    gammas_csl = [lam_csl] * len(Ls_csl)

    E_ho = np.real(np.diag(H_ho))
    for beta in [0.2, 0.5, 1.0, 2.0, 5.0]:
        wb = gibbs_state(H_ho, beta)
        D_wb = gksl_dissipator(wb, Ls_csl, gammas_csl)
        e_dot_direct = float(np.real(np.trace(H_ho @ D_wb)))
        p_vec = np.real(np.diag(wb))
        # Exact pairwise Bohr formula
        e_dot_pair = 0.0
        for Lk, g in zip(Ls_csl, gammas_csl):
            W_nm = np.abs(Lk) ** 2
            dE = E_ho[None, :] - E_ho[:, None]
            dp = p_vec[:, None] - p_vec[None, :]
            e_dot_pair += 0.5 * g * float(np.sum(W_nm * dE * dp))
        err_id = abs(e_dot_direct - e_dot_pair)
        # Entropy production rate at omega_beta: dS/dt = -Tr(D(wb) log wb) = +beta * dE/dt!
        es_w, vs_w = eigh(wb)
        log_wb = vs_w @ np.diag(np.log(np.maximum(es_w, 1e-300))) @ vs_w.conj().T
        s_dot = float(-np.real(np.trace(D_wb @ log_wb)))
        err_ent = abs(s_dot - beta * e_dot_direct)
        # Finite-time KMS relative-entropy departure D(rho(dt) || omega_beta) > 0
        dt = 0.05
        # RK4 step of drho/dt = -i[H, rho] + D_csl(rho)
        rho_t = wb.copy()
        for _ in range(10):
            h = dt / 10.0
            def f_me(r):
                return -1j * (H_ho @ r - r @ H_ho) + gksl_dissipator(r, Ls_csl, gammas_csl)
            k1 = f_me(rho_t)
            k2 = f_me(rho_t + 0.5 * h * k1)
            k3 = f_me(rho_t + 0.5 * h * k2)
            k4 = f_me(rho_t + h * k3)
            rho_t = rho_t + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
            rho_t = 0.5 * (rho_t + rho_t.conj().T)
        d_rel_dt = rel_entropy(rho_t, wb)
        assert err_id < 1e-14 and err_ent < 1e-13 and e_dot_direct > 0.0 and d_rel_dt > 0.0
        print(f"  [HO CSL beta={beta:.1f}] dE/dt={e_dot_direct:.8f} (>0), id_err={err_id:.2e}, "
              f"dS/dt-b*dE/dt={err_ent:.2e}, D(rho(0.05)||wb)={d_rel_dt:.3e}")

    # 3. 3-level degenerate zero-heating reconciliation vs spatial non-commutation
    H_deg = np.diag([0.0, 1.0, 1.0]).astype(complex)
    L_deg = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)  # |1><2| + |2><1|
    L_noncomm = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex) / math.sqrt(2.0)
    wb_deg = gibbs_state(H_deg, 1.5)
    e_dot_deg = float(np.real(np.trace(H_deg @ gksl_dissipator(wb_deg, [L_deg], [1.0]))))
    comm_deg = float(np.linalg.norm(H_deg @ L_deg - L_deg @ H_deg))
    e_dot_nc = float(np.real(np.trace(H_deg @ gksl_dissipator(wb_deg, [L_noncomm], [1.0]))))
    comm_nc = float(np.linalg.norm(H_deg @ L_noncomm - L_noncomm @ H_deg))
    assert comm_deg < 1e-15 and abs(e_dot_deg) < 1e-15 and comm_nc > 0.5 and e_dot_nc > 0.1
    print(f"  [Degenerate-Kernel Check] [H,L_deg]={comm_deg:.1e} => dE/dt={e_dot_deg:.2e}; "
          f"Non-comm [H,L_x]={comm_nc:.4f} => dE/dt={e_dot_nc:.8f} > 0")

    # 4. Colored / Non-Markovian Classical Noise (S_cl(+w) = S_cl(-w) = exp(-w^2/(2 Omega_C^2))):
    #    Even with strong UV cutoff Omega_C (suppressing high-w X-ray transitions),
    #    any Bohr transition with w_mn > 0 and S_cl(w_mn) > 0 strictly injects heat dE/dt > 0
    #    because classical noise lacks the KMS asymmetry S(+w)/S(-w) = exp(beta w)!
    wb_1 = gibbs_state(H_ho, 1.0)
    p1 = np.real(np.diag(wb_1))
    print("  [Colored Classical Noise KMS Asymmetry S(+w)=S(-w), beta=1.0]:")
    for Om_C in [0.5, 1.0, 2.0, 10.0, float("inf")]:
        e_dot_col = 0.0
        for Lk, g in zip(Ls_csl, gammas_csl):
            W_nm = np.abs(Lk) ** 2
            dE = E_ho[None, :] - E_ho[:, None]
            S_w = np.ones_like(dE) if math.isinf(Om_C) else np.exp(-(dE**2) / (2.0 * Om_C**2))
            dp = p1[:, None] - p1[None, :]
            e_dot_col += 0.5 * g * float(np.sum(W_nm * S_w * dE * dp))
        assert e_dot_col > 0.0
        tag = "inf(white)" if math.isinf(Om_C) else f"{Om_C:4.1f}"
        print(f"    Omega_C={tag}: dE_colored/dt = {e_dot_col:.8e} > 0 (UV suppressed, KMS STILL broken)")

    # 5. Dissipative CSL (Smirne-Bassi 1408.6446) single-temperature KMS fine-tuning failure:
    #    Build an exact Davies thermal dissipator calibrated to ONE fixed noise temperature beta_CSL = 1.0
    #    using the ladder operators a (cooling, rate 1) and a^dag (heating, rate exp(-beta_CSL * 1)).
    #    Verify dE/dt = 0 ONLY at beta = beta_CSL, while across an evaporating BH Hawking sweep
    #    beta_H in [0.2, 5.0] it injects/extracts anomalous energy at every beta != beta_CSL!
    beta_csl = 1.0
    Ls_dcsl = [a_ann, a_ann.conj().T]
    gs_dcsl = [0.1, 0.1 * math.exp(-beta_csl)]
    print(f"  [Dissipative CSL calibrated to beta_CSL={beta_csl:.1f} along BH Hawking sweep]:")
    for beta_H in [0.2, 0.5, 1.0, 2.0, 5.0]:
        wb_H = gibbs_state(H_ho, beta_H)
        e_dot_d = float(np.real(np.trace(H_ho @ gksl_dissipator(wb_H, Ls_dcsl, gs_dcsl))))
        if abs(beta_H - beta_csl) < 1e-12:
            assert abs(e_dot_d) < 1e-14
        elif beta_H > beta_csl:
            assert e_dot_d > 1e-4  # colder than noise => anomalous heating!
        else:
            assert e_dot_d < -1e-4  # hotter than noise => anomalous cooling!
        print(f"    beta_H={beta_H:.1f} (T_H={1.0/beta_H:.2f}): dE_dCSL/dt = {e_dot_d:+.8e}")


# =============================================================================
# Section 1C: HSMI Modular-Covariance Obstruction & SymPy Continuum CSL/DP Laws
# =============================================================================

def run_section_1c():
    print("\n" + "=" * 78)
    print("SECTION 1C: HSMI Modular-Covariance Obstruction & SymPy Continuum CSL/DP Laws")
    print("=" * 78)

    # 1. First-principles SymPy proof of 3D CSL heating rate:
    #    <x| D_CSL(rho) |y> = -lambda (m/m0)^2 (1 - exp(-|x-y|^2 / (4 r_C^2))) <x|rho|y>
    #    d<p^2>/dt = hbar^2 * lambda (m/m0)^2 * nabla_x^2 [1 - exp(-(|x-y|^2)/(4 r_C^2))]_{y=x}
    #    dE_CSL/dt = (1/(2m)) d<p^2>/dt = 3 hbar^2 lambda m / (4 m_0^2 r_C^2)
    x1, x2, x3, y1, y2, y3 = sp.symbols("x1 x2 x3 y1 y2 y3", real=True)
    hbar_s, lam_s, m_s, m0_s, rC_s, G_s, R0_s = sp.symbols(
        "hbar lambda m m0 r_C G R0", real=True, positive=True
    )
    r2 = (x1 - y1) ** 2 + (x2 - y2) ** 2 + (x3 - y3) ** 2
    F_csl = 1 - sp.exp(-r2 / (4 * rC_s**2))
    lap_csl = sum(sp.diff(F_csl, xi, 2) for xi in (x1, x2, x3)).subs({x1: y1, x2: y2, x3: y3})
    dE_csl_sym = sp.simplify(hbar_s**2 / (2 * m_s) * lam_s * (m_s / m0_s) ** 2 * lap_csl)
    target_csl = sp.Rational(3, 4) * hbar_s**2 * lam_s * m_s / (m0_s**2 * rC_s**2)
    assert sp.simplify(dE_csl_sym - target_csl) == 0
    print(f"  [SymPy 3D CSL] lap_F(0) = {lap_csl}, dE_CSL/dt = {dE_csl_sym} (residual=0)")

    # 2. First-principles SymPy proof of 3D Diosi-Penrose heating rate:
    #    U_DP(r) = (G m^2 / r) * erf(r / (2 R_0)); F_DP(r) = (1/hbar)(U_DP(0) - U_DP(r))
    #    Expand F_DP(r) = (G m^2 / (12 sqrt(pi) hbar R_0^3)) r^2 + O(r^4)
    #    => lap_3D(F_DP)(0) = 6 * G m^2 / (12 sqrt(pi) hbar R_0^3) = G m^2 / (2 sqrt(pi) hbar R_0^3)
    #    => dE_DP/dt = (hbar^2 / (2m)) * lap_3D(F_DP)(0) = hbar G m / (4 sqrt(pi) R_0^3)
    r_sym = sp.symbols("r", real=True, positive=True)
    U_dp = G_s * m_s**2 * sp.erf(r_sym / (2 * R0_s)) / r_sym
    U_dp_series = sp.series(U_dp, r_sym, 0, 4).removeO()
    U_dp_0 = sp.limit(U_dp, r_sym, 0)
    F_dp_r2_coeff = sp.simplify(sp.expand((U_dp_0 - U_dp_series) / hbar_s).coeff(r_sym, 2))
    # In 3D, nabla^2(c * r^2) = 6 * c
    dE_dp_sym = sp.simplify((hbar_s**2 / (2 * m_s)) * 6 * F_dp_r2_coeff)
    target_dp = hbar_s * G_s * m_s / (4 * sp.sqrt(sp.pi) * R0_s**3)
    assert sp.simplify(dE_dp_sym - target_dp) == 0
    print(f"  [SymPy 3D DP ] F_DP coeff(r^2) = {F_dp_r2_coeff}, dE_DP/dt = {dE_dp_sym} (residual=0)")

    # 3. Finite-dim Modular-Covariance Commutator Defect ([D_col, ad_{K_mod}] vs Davies):
    #    In half-sided modular inclusion, modular flow sigma_s(A) = Delta^{is} A Delta^{-is} is generated by
    #    K_mod = -log(omega_beta) = beta H + const. Any KMS-covariant Davies dissipator commutes
    #    with ad_{K_mod}: [D_Davies, ad_{K_mod}] = 0. By contrast, a spatial localization dissipator
    #    D_CSL breaks modular covariance strictly: ||[D_CSL, ad_{K_mod}]||_F > 0!
    N_mod = 8
    a_m = np.zeros((N_mod, N_mod), dtype=complex)
    for n in range(1, N_mod):
        a_m[n - 1, n] = math.sqrt(n)
    q_m = (a_m + a_m.conj().T) / math.sqrt(2.0)
    H_m = np.diag([n + 0.5 for n in range(N_mod)]).astype(complex)
    beta_m = 1.0
    wb_m = gibbs_state(H_m, beta_m)
    # Build superoperator matrices in column-stacked basis (N_mod^2 x N_mod^2)
    I_m = np.eye(N_mod, dtype=complex)

    def superop_from_Ls(Ls, gs):
        S = np.zeros((N_mod**2, N_mod**2), dtype=complex)
        for L, g in zip(Ls, gs):
            Ld = L.conj().T
            LdL = Ld @ L
            S += g * (
                np.kron(L.conj(), L)
                - 0.5 * np.kron(I_m, LdL)
                - 0.5 * np.kron(LdL.T, I_m)
            )
        return S

    K_mod = beta_m * H_m
    ad_K = -1j * (np.kron(I_m, K_mod) - np.kron(K_mod.T, I_m))
    # Davies bath (modular covariant)
    S_davies = superop_from_Ls([a_m, a_m.conj().T], [0.2, 0.2 * math.exp(-beta_m)])
    comm_davies = float(np.linalg.norm(S_davies @ ad_K - ad_K @ S_davies, ord="fro"))
    stat_davies = float(np.linalg.norm(S_davies @ wb_m.ravel(order="F")))

    # Spatial localization CSL dissipator (Gaussian on q_m, r_C = 1.2)
    eq_m, Uq_m = eigh(q_m)
    xs_m = np.linspace(-3.5, 3.5, 15)
    dx_m = float(xs_m[1] - xs_m[0])
    Ls_m = []
    for xk in xs_m:
        dg = np.exp(-((eq_m - xk) ** 2) / (2.0 * 1.2**2)) / ((math.pi * 1.2**2) ** 0.25)
        Lk = math.sqrt(dx_m) * (Uq_m @ np.diag(dg) @ Uq_m.conj().T)
        Ls_m.append(0.5 * (Lk + Lk.conj().T))
    S_csl = superop_from_Ls(Ls_m, [0.2] * len(Ls_m))
    comm_csl = float(np.linalg.norm(S_csl @ ad_K - ad_K @ S_csl, ord="fro"))
    stat_csl = float(np.linalg.norm(S_csl @ wb_m.ravel(order="F")))

    assert comm_davies < 1e-13 and stat_davies < 1e-13
    assert comm_csl > 0.1 and stat_csl > 0.01
    print(f"  [Modular Covariance] Davies control: ||[D, ad_K]||_F={comm_davies:.2e}, "
          f"||D(wb)||_2={stat_davies:.2e}")
    print(f"  [Modular Covariance] Spatial CSL   : ||[D, ad_K]||_F={comm_csl:.6f} (>0), "
          f"||D(wb)||_2={stat_csl:.6f} (>0)")


# =============================================================================
# Section 1D: Oppenheim Classical-Quantum Trade-Off SDP (2203.01982)
# =============================================================================

def run_section_1d():
    print("\n" + "=" * 78)
    print("SECTION 1D: Oppenheim CQ Decoherence-Diffusion SDP Barrier (2203.01982)")
    print("=" * 78)

    # Exact Kramers-Moyal CP positivity block matrix (Oppenheim et al. 2203.01982):
    #   M_CQ = [[2 D_0, D_1^dag], [D_1, 2 D_2]] >= 0  <=>  4 D_2 >= D_1 D_0^{-1} D_1^dag
    # 1. Scalar scan across D_0 in {0.01, 0.1, 1.0, 10.0} (normalized D_1 = 1.0):
    print("  [Scalar CQ SDP: min D_2 s.t. [[2 D_0, 1], [1, 2 D_2]] >> 0]:")
    for d0_val in [0.01, 0.1, 1.0, 10.0]:
        d2_var = cp.Variable()
        M_cq = cp.bmat([[2.0 * d0_val, 1.0], [1.0, 2.0 * d2_var]])
        prob = cp.Problem(cp.Minimize(d2_var), [M_cq >> 0])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        assert prob.status == "optimal"
        d2_opt = float(d2_var.value)
        d2_exact = 1.0 / (4.0 * d0_val)
        err = abs(d2_opt - d2_exact)
        # Verify strictly negative Choi eigenvalue at 0.9 * d2_exact (CP violation!)
        M_viol = np.array([[2.0 * d0_val, 1.0], [1.0, 2.0 * 0.9 * d2_exact]])
        lam_min_viol = float(np.min(eigh(M_viol, eigvals_only=True)))
        assert err < 1e-9 and lam_min_viol < 0.0
        print(f"    D_0={d0_val:5.2f}: D_2_opt={d2_opt:10.6f} (exact 1/(4 D_0)={d2_exact:10.6f}, "
              f"err={err:.2e}), min_eig(0.9*D_2*)={lam_min_viol:.3e} < 0")

    # 2. Multi-mode 3x3 gravitational tensor CQ SDP (anisotropic coupling D_1):
    #    Minimize Tr(D_2) s.t. [[2 D_0, D_1^T], [D_1, 2 D_2]] >> 0
    #    Exact Schur optimum: D_2* = (1/4) D_1 D_0^{-1} D_1^T!
    D0_mat = np.array([[2.0, 0.3, -0.1], [0.3, 1.5, 0.2], [-0.1, 0.2, 0.8]], dtype=float)
    D1_mat = np.array([[1.0, 0.2, 0.0], [-0.1, 0.9, 0.3], [0.2, -0.2, 1.1]], dtype=float)
    D2_exact_mat = 0.25 * D1_mat @ np.linalg.inv(D0_mat) @ D1_mat.T
    D2_var = cp.Variable((3, 3), symmetric=True)
    sdp_blk = cp.bmat([[2.0 * D0_mat, D1_mat.T], [D1_mat, 2.0 * D2_var]])
    prob3 = cp.Problem(cp.Minimize(cp.trace(D2_var)), [sdp_blk >> 0])
    prob3.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob3.status == "optimal"
    # Independent dual problem: maximize Tr(-2 D_0 Y11 - 2 D_1^T Y21) s.t. Y22 = I/2, Y >> 0
    Y11 = cp.Variable((3, 3), symmetric=True)
    Y21 = cp.Variable((3, 3))
    Y_dual = cp.bmat([[Y11, Y21.T], [Y21, 0.5 * np.eye(3)]])
    prob3_dual = cp.Problem(
        cp.Maximize(-2.0 * cp.trace(D0_mat @ Y11) - 2.0 * cp.trace(D1_mat.T @ Y21)),
        [Y_dual >> 0],
    )
    prob3_dual.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob3_dual.status == "optimal"
    tr_primal = float(prob3.value)
    tr_dual = float(prob3_dual.value)
    tr_exact = float(np.trace(D2_exact_mat))
    mat_err = float(np.linalg.norm(D2_var.value - D2_exact_mat, ord="fro"))
    pd_gap = abs(tr_primal - tr_dual)
    assert pd_gap < 1e-9 and abs(tr_primal - tr_exact) < 1e-9 and mat_err < 1e-7
    print(f"  [3x3 Tensor CQ SDP] primal={tr_primal:.10f}, dual={tr_dual:.10f}, "
          f"exact={tr_exact:.10f}, pd_gap={pd_gap:.2e}, ||D_2-D_2*||_F={mat_err:.2e}")


# =============================================================================
# Section 1E: Quantitative Experimental Parameter-Space Map (SI Units)
# =============================================================================

def run_section_1e():
    print("\n" + "=" * 78)
    print("SECTION 1E: Quantitative Experimental Map (DP & CSL SI Bounds + White Space)")
    print("=" * 78)

    # Exact CODATA 2018/2022 SI constants
    hbar = 1.054571817e-34   # J s
    c_light = 2.99792458e8   # m s^-1
    alpha_em = 7.2973525693e-3  # fine-structure constant
    G_N = 6.67430e-11        # m^3 kg^-1 s^-2
    m_0 = 1.67262192369e-27  # kg (proton/nucleon reference mass)
    m_e = 9.1093837015e-31   # kg (electron mass)
    k_B = 1.380649e-23       # J K^-1
    sec_per_yr = 365.25 * 86400.0
    a_bohr = 5.29177210903e-11  # m

    # 1. Diosi-Penrose (DP) single-nucleon heating & temperature drift (common Diosi convention):
    #    dE_DP/dt = hbar G m_0 / (4 sqrt(pi) (R_0^Diosi)^3)
    #    dT_DP/dt = (2 / (3 k_B)) dE_DP/dt  (ideal monatomic nucleon gas)
    #    Convention harmonization: Majorana PRL 2022 + Erratum PRL 130, 239902 (2023) prints
    #    R_0^Penrose > 2.54e-10 m in the Penrose/Bahrami convention ((R_0^Penrose)^3 = 8*pi*(R_0^Diosi)^3),
    #    whereas Donadi et al. Nat. Phys. 2021 (95% Bayesian credible/posterior lower bound, distinct from
    #    frequentist 95% CL) and XENONnT PRL 136, 120201 (2026) use the common Diosi convention.
    R0_maj_penrose = 2.54e-10
    R0_maj_diosi = R0_maj_penrose / ((8.0 * math.pi) ** (1.0 / 3.0))
    R0_xenon_diosi = 4.50e-10
    ratio_xenon_maj_diosi = R0_xenon_diosi / R0_maj_diosi
    dE_maj_raw_penrose = hbar * G_N * m_0 / (4.0 * math.sqrt(math.pi) * (R0_maj_penrose ** 3))
    dE_maj_diosi = hbar * G_N * m_0 / (4.0 * math.sqrt(math.pi) * (R0_maj_diosi ** 3))
    dT_maj_raw_yr = (2.0 / (3.0 * k_B)) * dE_maj_raw_penrose * sec_per_yr
    dT_maj_diosi_yr = (2.0 / (3.0 * k_B)) * dE_maj_diosi * sec_per_yr
    assert abs(R0_maj_diosi - 8.6713576e-11) < 1.0e-16
    assert abs(ratio_xenon_maj_diosi - 5.1895) < 1.0e-4
    assert abs((dE_maj_diosi / dE_maj_raw_penrose) - 8.0 * math.pi) < 1.0e-12
    assert abs((dT_maj_diosi_yr / dT_maj_raw_yr) - 8.0 * math.pi) < 1.0e-12
    assert abs(dE_maj_diosi - 2.546733e-42) < 1.0e-47
    assert abs(dT_maj_diosi_yr - 3.880725e-12) < 1.0e-17

    print("  [Diosi-Penrose (DP) Gravitational Collapse R_0 Parameter Space (Common Diosi Convention)]:")
    dp_benchmarks = [
        ("Nucleon radius (natural parameter-free DP)", 1.0e-15, "EXCLUDED (4.50e5 x by XENONnT 2026)"),
        ("Donadi et al. Nat. Phys. 2021 (2111.13490)", 0.54e-10, "95% Bayesian credible/posterior lower bound (distinct from 95% CL)"),
        ("Majorana PRL 2022 + Erratum PRL 130 (2023) [Diosi]", R0_maj_diosi, "historical 95% CL (2.54e-10 m Penrose / (8*pi)^(1/3))"),
        ("XENONnT PRL 136, 120201 (2026) [2506.05507]", R0_xenon_diosi, "leading 95% CL lower bound (8.50 a_0)"),
    ]
    for label, R0, status in dp_benchmarks:
        dE_dp = hbar * G_N * m_0 / (4.0 * math.sqrt(math.pi) * (R0**3))
        dT_dp_s = (2.0 / (3.0 * k_B)) * dE_dp
        dT_dp_yr = dT_dp_s * sec_per_yr
        print(f"    {label:52s}: R0={R0:.5e} m ({R0/a_bohr:.2f} a_0), "
              f"dE/dt={dE_dp:.3e} W, dT/dt={dT_dp_s:.3e} K/s ({dT_dp_yr:.3e} K/yr) [{status}]")
    print(
        f"    [Majorana PRL 2022 + Erratum PRL 130, 239902 (2023) Penrose->Diosi Harmonization] "
        f"R0_Penrose={R0_maj_penrose:.2e} m -> R0_Diosi=R0_Penrose/(8*pi)^(1/3)={R0_maj_diosi:.5e} m | "
        f"XENONnT/Majorana_Diosi={ratio_xenon_maj_diosi:.4f}x | "
        f"dE/dt={dE_maj_diosi:.3e} W (8*pi x raw {dE_maj_raw_penrose:.3e} W), "
        f"dT/dt={dT_maj_diosi_yr:.3e} K/yr (8*pi x raw {dT_maj_raw_yr:.3e} K/yr)"
    )
    assert R0_xenon_diosi > R0_maj_diosi and abs(R0_xenon_diosi / a_bohr - 8.50377) < 1e-3

    # 2. First-principles QED X-ray bremsstrahlung self-consistency audit of Majorana (2202.01343):
    #    Arnquist et al. (PRL 129, 080401 (2022), 2202.01343) measured 95% CL 1/E X-ray rate bound
    #    R_0 < 0.0368 kg^-1 d^-1 in 19-100 keV over 37.5 kg*yr enriched 76Ge (Z=32, N_e~30).
    #    Under the naive white-noise 1/E QED model (Donadi et al. EPJC 81, 773 (2021), 2107.11237):
    #      dGamma_atom/dE = (alpha / pi) (hbar / (m_0 c))^2 (Z^2 + N_e) (lambda / r_C^2) (1 / E)  [exact Larmor scaling]
    #    Verify the three exact published Majorana ratios:
    #      (a) m-p coherent nuclear: lambda/r_C^2 < (4.94 +- 0.15)e-1 s^-1 m^-2 => lambda < 4.94e-15 s^-1 (r_C=1e-7 m)
    #      (b) m-p quasifree e- only: lambda/r_C^2 < (17.4 +- 0.5) s^-1 m^-2    => lambda < 1.74e-13 s^-1
    #      (c) n-m-p quasifree e-:    lambda/r_C^2 < (5.15 +- 0.16)e-6 s^-1 m^-2 => lambda < 5.15e-20 s^-1
    Z_ge, Ne_ge = 32, 30
    ratio_coh_vs_e_theory = (Z_ge**2 + Ne_ge) / float(Ne_ge)
    ratio_coh_vs_e_pub = 17.4 / 0.494
    ratio_mp_vs_nmp_theory = (m_0 / m_e) ** 2
    ratio_mp_vs_nmp_pub = 17.4 / 5.15e-6
    assert abs(ratio_coh_vs_e_pub / ratio_coh_vs_e_theory - 1.0) < 0.01
    assert abs(ratio_mp_vs_nmp_pub / ratio_mp_vs_nmp_theory - 1.0) < 0.01
    # Check absolute 1/E QED scale (factor (alpha/pi)*(hbar/(m_0 c))^2 vs 2*alpha/(3*pi)):
    R0_maj_s = 0.0368 / 86400.0  # kg^-1 s^-1
    N_ge_per_kg = 1.0 / (75.9214 * 1.66053906660e-27)
    log_E_band = math.log(100.0 / 19.0)
    # Using exact dipole factor 2*alpha/(3*pi) * (hbar/(m_0 c))^2 * (Z^2 + N_e) * N_Ge/kg * ln(100/19):
    qed_pref_23 = (2.0 * alpha_em / (3.0 * math.pi)) * ((hbar / (m_0 * c_light)) ** 2) * (Z_ge**2 + Ne_ge) * N_ge_per_kg * log_E_band
    lam_r2_qed_bare = R0_maj_s / qed_pref_23  # ~0.448 s^-1 m^-2 before ~90% Ge efficiency -> 0.494 s^-1 m^-2!
    assert 0.35 < lam_r2_qed_bare < 0.55
    print(f"\n  [Majorana QED 1/E Cross-Check (2202.01343)]:")
    print(f"    (Z^2+N_e)/N_e={ratio_coh_vs_e_theory:.2f} vs pub 17.4/0.494={ratio_coh_vs_e_pub:.2f}; "
          f"(m_0/m_e)^2={ratio_mp_vs_nmp_theory:.3e} vs pub 17.4/5.15e-6={ratio_mp_vs_nmp_pub:.3e}")
    print(f"    Bare 1/E QED (2a/3pi) lambda/r_C^2 = {lam_r2_qed_bare:.3f} s^-1 m^-2 "
          f"(matches published 0.494 +- 0.015 s^-1 m^-2 with ~91% Ge detector efficiency).")

    # 3. White Mass-Proportional CSL at canonical r_C = 1.0e-7 m:
    #    dE_CSL/dt (per nucleon) = 3 hbar^2 lambda / (4 m_0 r_C^2)
    #    dT_CSL/dt (ideal nucleon gas) = hbar^2 lambda / (2 m_0 k_B r_C^2)
    r_C_ref = 1.0e-7
    # First-principles idealized LUMI Talbot-Lau ceiling for Fein et al. (Nat. Phys. 2019):
    # M = 25 kDa (A = 25000), grating period d = 266 nm, triangular path x(u)=d*(1-|2u-1|), t ~ 7 ms.
    # NOTE: Assumes idealized V/V_QM > 0.90; published Fein 2019 bound from actual ~25% observed
    # fringe visibility + experimental systematics sits around lambda <= 1e-7 to 4e-6 s^-1!
    A_fein = 25000.0
    d_fein = 266.0e-9
    t_fein = 7.0e-3
    u_grid = np.linspace(0.0, 1.0, 10001)
    x_u = d_fein * (1.0 - np.abs(2.0 * u_grid - 1.0))
    sat_fein_avg = float(np.trapezoid(1.0 - np.exp(-(x_u**2) / (4.0 * r_C_ref**2)), u_grid))
    lam_fein_ideal = (-math.log(0.90)) / ((A_fein**2) * sat_fein_avg * t_fein)

    # XENONnT PRL 136, 120201 (2026) [arXiv:2506.05507, DOI 10.1103/2jm3-4976]:
    # White mass-proportional Markovian CSL (95% CL): lambda / r_C^2 < 3.7e-3 s^-1 m^-2
    # => lambda_max(r_C = 1e-7 m) = 3.7e-17 s^-1 < 1.0e-16 s^-1 (canonical GRW point EXCLUDED!)
    lam_r2_xenonnt = 3.7e-3
    lam_xenonnt_grw = lam_r2_xenonnt * (r_C_ref ** 2)
    lam_grw = 1.0e-16
    assert lam_xenonnt_grw < lam_grw
    assert abs(lam_xenonnt_grw - 3.7e-17) < 1e-30

    print(f"\n  [White Mass-Proportional Markovian CSL at canonical r_C = {r_C_ref:.1e} m]:")
    csl_benchmarks = [
        ("XENONnT PRL 136, 120201 (2026) [2506.05507]", lam_xenonnt_grw, "95% CL (lam/r_C^2 < 3.7e-3; EXCLUDES white m-p GRW!)"),
        ("GRW canonical benchmark (1986; white m-p Markovian)", lam_grw, "EXCLUDED by XENONnT 2026 (2.70x below GRW)"),
        ("Majorana coherent nuclear 1/E X-ray (2202.01343; hist.)", 4.94e-15, "historical 95% CL (lam/r_C^2 < 0.494; 133.5x looser)"),
        ("Majorana quasifree e- 1/E X-ray (2202.01343; hist.)", 1.74e-13, "historical 95% CL (lam/r_C^2 < 17.4)"),
        ("Donadi et al. LNGS HPGe 1/E X-ray (2107.11237; hist.)", 5.20e-13, "historical 95% CL (lam/r_C^2 < 52)"),
        ("Adler enhanced benchmark center (quant-ph/0605072)", 1.0e-8, "EXCLUDED by XENONnT/X-ray + Vinante cantilever"),
        ("LISA Pathfinder low-freq force (1606.04581; single-exp)", 3.0e-8, "single-experiment low-freq bound (UV-cutoff robust)"),
        ("Fein et al. 25 kDa LUMI (ideal V>0.90 ceiling; pub ~1e-7..4e-6)", lam_fein_ideal, "direct interferometric (UV-cutoff robust)"),
    ]
    for label, lam_v, status in csl_benchmarks:
        dE_csl = 0.75 * (hbar**2) * lam_v / (m_0 * (r_C_ref**2))
        dT_s = (hbar**2) * lam_v / (2.0 * m_0 * k_B * (r_C_ref**2))
        dT_yr = dT_s * sec_per_yr
        print(f"    {label:64s}: lam={lam_v:.2e} s^-1, dE/dt={dE_csl:.3e} W, "
              f"dT/dt={dT_yr:.3e} K/yr [{status}]")

    # Quantify XENONnT 2026 white Markovian exclusion vs UV-cutoff-robust low-frequency window at r_C = 1e-7 m:
    excl_factor_xenon = lam_grw / lam_xenonnt_grw
    ws_maj_hist_decades = math.log10(4.94e-15 / lam_grw)
    ws_lisa_decades = math.log10(3.0e-8 / lam_grw)
    print(f"\n  [Updated Empirical Bounds & Model-Scope Audit at r_C = 1e-7 m]:")
    print(f"    (a) White mass-proportional Markovian CSL (XENONnT PRL 136, 120201 (2026), arXiv:2506.05507, DOI 10.1103/2jm3-4976):")
    print(f"        lam/r_C^2 < 3.7e-3 s^-1 m^-2 => lam_max(1e-7 m) = {lam_xenonnt_grw:.2e} s^-1 < 1.0e-16 s^-1")
    print(f"        => Canonical white mass-proportional Markovian GRW point is EXCLUDED (margin factor {excl_factor_xenon:.2f}x;")
    print(f"           historical Majorana 4.94e-15 sat {4.94e-15/lam_grw:.2f}x / {ws_maj_hist_decades:.2f} decades above GRW).")
    print(f"    (b) Explicit non-exclusion scope: XENONnT and X-ray underground radiation bounds do NOT exclude colored/non-Markovian")
    print(f"        CSL (noise cutoff Omega_C << keV/hbar), dissipative CSL, or general non-mass-proportional GRW models.")
    print(f"        Piscicchia et al. PRL 132, 250203 (2024) also notes atomic-structure corrections to naive 1/E X-ray scaling.")
    print(f"    (c) Low-frequency UV-cutoff-robust mechanical/interferometric comparison:")
    print(f"        LISA Pathfinder single-experiment ratio (3.0e-8 / 1e-16) = {ws_lisa_decades:.2f} decades")
    print(f"        (narrowed into ~6-8 decades by Vinante 2002.09782 / Fein 2019 for colored/dissipative variants).")
    print(f"    (d) DP natural scale ratio (common Diosi convention): XENONnT 2026 R_0 > 4.50e-10 m ({4.50e-10/a_bohr:.2f} a_0) / nucleon (1e-15 m) = {4.50e5:.2e}")
    print(f"        (superseding historical Majorana R_0^Diosi = {R0_maj_diosi:.5e} m [2.54e-10 m Penrose/Bahrami] by {ratio_xenon_maj_diosi:.4f}x; parameter-free DP empirically excluded).")
    print("    (e) Structural verdict: Fundamental nonlinear/objective collapse is ruled out inside linear CPTP 1D 16F BFSS;")
    print("        single-shot outcome epistemology without modifying linear unitary evolution remains an interpretational boundary.")


def main():
    run_section_1a()
    run_section_1b()
    run_section_1c()
    run_section_1d()
    run_section_1e()
    print("\n[verify_proxy_appendix_collapse_falsifiability.py] ALL APPENDIX PROXY-CONTROL CHECKS PASSED.")


if __name__ == "__main__":
    main()
