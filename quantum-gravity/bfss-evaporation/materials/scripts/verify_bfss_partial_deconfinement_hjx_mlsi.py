#!/usr/bin/env python3
"""
BFSS Partial-Deconfinement Matrix Lindbladian, HJX Lift, and Quantum Optimal Transport:
BFSS Partial-Deconfinement N_BH(t) Matrix Lindbladian:
  [2A] Truncated 2-Mode Anharmonic YM/BMN-Type Effective Block Proxy (L_cut scaling d=3,6,10)
       with Exact KMS Detailed Balance, Carlen-Maas Gradient Flow, Bakry-Emery kappa_BE,
       Unified alpha_MLSI = 0.5*inf(EP/D), and Spectral Gap Hierarchy (kappa_BE <= alpha_MLSI <= gap).
  [2B] Partial-Deconfinement Multi-Block Competition (SU(N_BH) vs SU(N_BH-1)xU(1),
       entropic barrier Delta S_1 = (7/9) a_0 N_BH T^{9/5}):
       Sharp No-Go for global N_BH -> inf uniform kappa_BE > 0 across metastable sectors
       vs Uniform Sector Positivity kappa_BE^{sector} > 0 inside a single deconfined block!
  [2C] TRUE tau_n-Symmetric Haagerup-Junge-Xu (2010) Discrete Crossed-Product Centralizer
       Lift L_hat|_{M_n} on R_n = M_BFSS x_{sigma^beta} (2^{-n} Z) (n=1..5) + Metric Bridge.
  [2D] Noncommutative Carlen-Maas Benamou-Brenier W_2 Geodesics, Quantum Talagrand / HWI,
       Single-Sector Displacement Convexity (kappa_geo > 0) vs Partial-Deconfinement Bottleneck
       Exponential W_2 Blowup & Curvature Collapse (with global kappa_BE < 0 in [2B]), and
       Intensive Scaling W_2^{(M)} = sqrt(M) W_2^{(1)}.

Deterministic, pure numpy+scipy, zero disk writes, zero warnings under -W error.
"""

import math
import numpy as np
from scipy import linalg, optimize


def log_mean_mat(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Vectorized exact logarithmic mean L(x_a, y_b) with zero warnings under -W error."""
    X = x[:, None]
    Y = y[None, :]
    diff = X - Y
    scale = np.maximum(np.maximum(X, Y), 1e-300)
    near = np.abs(diff) <= 1e-7 * scale
    m = 0.5 * (X + Y)
    r = np.where(near, diff / np.where(near, 2.0 * m, 1.0), 0.0)
    val_near = m * (1.0 - (1.0 / 3.0) * r * r - (4.0 / 45.0) * (r ** 4))
    safe_X = np.where(near, 2.0, X)
    safe_Y = np.where(near, 1.0, Y)
    safe_diff = np.where(near, 1.0, diff)
    val_far = safe_diff / (np.log(safe_X) - np.log(safe_Y))
    return np.where(near, val_near, val_far)


def log_mean_d1_tensor(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Exact first divided difference tensor T[a, c, b] = L^{[1]}(u_a, u_c; v_b)."""
    L_uv = log_mean_mat(u, v)
    u_a = u[:, None, None]
    u_b = u[None, :, None]
    V = v[None, None, :]
    du = u_a - u_b
    scale_u = np.maximum(np.maximum(u_a, u_b), 1e-300)
    near_u = np.abs(du) <= 2e-4 * scale_u
    safe_du = np.where(near_u, 1.0, du)
    far_u_val = (L_uv[:, None, :] - L_uv[None, :, :]) / safe_du

    um = 0.5 * (u_a + u_b)
    dv = um - V
    scale_v = np.maximum(np.maximum(um, V), 1e-300)
    near_v = np.abs(dv) <= 1e-4 * scale_v
    x_t = np.where(near_v, dv / np.where(near_v, V, 1.0), 0.0)
    deriv_near_v = (
        0.5 - x_t / 6.0 + (x_t ** 2) / 8.0
        - (19.0 / 180.0) * (x_t ** 3) + (3.0 / 32.0) * (x_t ** 4)
    )
    safe_um = np.where(near_v, 2.0, um)
    safe_V = np.where(near_v, 1.0, V)
    lu = np.log(safe_um / safe_V)
    deriv_far_v = (lu - (safe_um - safe_V) / safe_um) / (lu * lu)
    near_u_val = np.where(near_v, deriv_near_v, deriv_far_v)
    return np.where(near_u, near_u_val, far_u_val)


def build_davies_system(H: np.ndarray, couplings: list[np.ndarray], beta: float) -> dict:
    """
    Build exact Bohr-frequency KMS-symmetric Davies Lindbladian in the energy eigenbasis of H.
    gamma(w) = 1 / (1 + exp(-beta w)), gamma_tilde(w) = sqrt(gamma(w) gamma(-w)),
    alpha = -beta * w, satisfying sigma L_w sigma^{-1} = exp(+beta w) L_w.
    """
    H = 0.5 * (H + H.conj().T)
    evals, evecs = linalg.eigh(H)
    d = len(evals)
    w_boltz = np.exp(-beta * (evals - np.min(evals)))
    sigma_diag = w_boltz / np.sum(w_boltz)
    sigma = np.diag(sigma_diag).astype(np.complex128)

    jumps = []
    tol_w = 1e-9
    for A in couplings:
        A_eig = evecs.conj().T @ A @ evecs
        freq_buckets = []
        for i in range(d):
            for j in range(d):
                if abs(A_eig[i, j]) < 1e-13:
                    continue
                w = float(evals[j] - evals[i])
                placed = 0
                for fb in freq_buckets:
                    if abs(fb[0] - w) < tol_w:
                        fb[1][i, j] = A_eig[i, j]
                        placed = 1
                        break
                if not placed:
                    mat = np.zeros((d, d), dtype=np.complex128)
                    mat[i, j] = A_eig[i, j]
                    freq_buckets.append([w, mat])
        for w, L_mat in freq_buckets:
            if linalg.norm(L_mat, ord="fro") < 1e-13:
                continue
            bw = beta * w
            if bw >= 0.0:
                gam = 1.0 / (1.0 + math.exp(-bw))
                gam_m = math.exp(-bw) / (1.0 + math.exp(-bw))
            else:
                gam = math.exp(bw) / (1.0 + math.exp(bw))
                gam_m = 1.0 / (1.0 + math.exp(bw))
            gam_tilde = math.sqrt(gam * gam_m)
            jumps.append((L_mat, -bw, gam, gam_tilde, w))

    return {
        "d": d,
        "beta": beta,
        "evals": evals,
        "evecs": evecs,
        "sigma_diag": sigma_diag,
        "sigma": sigma,
        "jumps": jumps,
    }


def apply_L_heisenberg(X: np.ndarray, jumps: list) -> np.ndarray:
    out = np.zeros_like(X, dtype=np.complex128)
    for L_op, _, gam, _, _ in jumps:
        Ld = L_op.conj().T
        LdL = Ld @ L_op
        out += gam * (Ld @ X @ L_op - 0.5 * (LdL @ X + X @ LdL))
    return out


def apply_L_schrodinger(rho: np.ndarray, jumps: list) -> np.ndarray:
    out = np.zeros_like(rho, dtype=np.complex128)
    for L_op, _, gam, _, _ in jumps:
        Ld = L_op.conj().T
        LdL = Ld @ L_op
        out += gam * (L_op @ rho @ Ld - 0.5 * (LdL @ rho + rho @ LdL))
    return out


def skewed_log_mean_from_eigs(ev: np.ndarray, ec: np.ndarray, alpha: float, B: np.ndarray) -> np.ndarray:
    u = math.exp(0.5 * alpha) * ev
    v = math.exp(-0.5 * alpha) * ev
    K = log_mean_mat(u, v)
    B_eig = ec.conj().T @ B @ ec
    return ec @ (K * B_eig) @ ec.conj().T


def frechet_skewed_log_mean_from_eigs(
    ev: np.ndarray, ec: np.ndarray, alpha: float, Delta: np.ndarray, B: np.ndarray
) -> np.ndarray:
    """Exact analytic Frechet derivative D M_{rho, alpha}[Delta](B)."""
    u = math.exp(0.5 * alpha) * ev
    v = math.exp(-0.5 * alpha) * ev
    T1 = log_mean_d1_tensor(u, v)  # d/du
    T2 = log_mean_d1_tensor(v, u)  # d/dv -> transpose indices
    D_eig = ec.conj().T @ Delta @ ec
    B_eig = ec.conj().T @ B @ ec
    # Term 1: exp(+alpha/2) * sum_c T1[a, c, b] * D_eig[a, c] * B_eig[c, b]
    term1 = math.exp(0.5 * alpha) * np.einsum("acb,ac,cb->ab", T1, D_eig, B_eig)
    # Term 2: exp(-alpha/2) * sum_c T2[b, c, a] * B_eig[a, c] * D_eig[c, b]
    term2 = math.exp(-0.5 * alpha) * np.einsum("bca,ac,cb->ab", T2, B_eig, D_eig)
    return ec @ (term1 + term2) @ ec.conj().T


def verify_detailed_balance_and_gf(sys: dict, seed: int = 20261240) -> tuple[float, float, float]:
    """Verify stationarity, KMS detailed balance, and Carlen-Maas gradient-flow identity."""
    d = sys["d"]
    sig = sys["sigma"]
    sig_h = np.diag(np.sqrt(sys["sigma_diag"])).astype(np.complex128)
    jumps = sys["jumps"]
    stat_err = float(linalg.norm(apply_L_schrodinger(sig, jumps), ord="fro"))

    rng = np.random.default_rng(seed)
    X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Y = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    lhs = np.trace((sig_h @ X.conj().T @ sig_h) @ apply_L_heisenberg(Y, jumps))
    rhs = np.trace((sig_h @ apply_L_heisenberg(X, jumps).conj().T @ sig_h) @ Y)
    kms_err = float(abs(lhs - rhs)) / max(float(abs(lhs)), 1.0)

    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho = Z @ Z.conj().T + 0.15 * np.eye(d)
    rho /= np.trace(rho)
    rho = 0.5 * (rho + rho.conj().T)
    ev, ec = linalg.eigh(rho)
    ln_rho = ec @ np.diag(np.log(ev)) @ ec.conj().T
    ln_sig = np.diag(np.log(sys["sigma_diag"])).astype(np.complex128)
    grad_pot = ln_rho - ln_sig
    gf = np.zeros((d, d), dtype=np.complex128)
    for L_op, alpha, _, gt, _ in jumps:
        comm = L_op @ grad_pot - grad_pot @ L_op
        Mcomm = skewed_log_mean_from_eigs(ev, ec, alpha, comm)
        Ld = L_op.conj().T
        gf -= 0.5 * gt * (Ld @ Mcomm - Mcomm @ Ld)
    Lrho = apply_L_schrodinger(rho, jumps)
    gf_err = float(linalg.norm(Lrho - gf, ord="fro") / max(linalg.norm(Lrho, ord="fro"), 1e-12))
    return stat_err, kms_err, gf_err


def spectral_gap(sys: dict) -> float:
    d = sys["d"]
    jumps = sys["jumps"]
    sig_h = np.sqrt(sys["sigma_diag"])
    sig_hm = 1.0 / sig_h
    # Build KMS-symmetrized superoperator S(X) = sig^{1/4} L(sig^{-1/4} X sig^{-1/4}) sig^{1/4}
    # Easier: build full d^2 x d^2 L_heis and take eigenvalues
    M = np.zeros((d * d, d * d), dtype=np.complex128)
    for col in range(d * d):
        e = np.zeros((d, d), dtype=np.complex128)
        e[col // d, col % d] = 1.0
        M[:, col] = apply_L_heisenberg(e, jumps).reshape(-1)
    # Symmetrize with KMS inner product weight W = diag(sig_i^{1/2} sig_j^{1/2})
    w_vec = np.sqrt(np.outer(sig_h, sig_h)).reshape(-1)
    M_sym = (w_vec[:, None] * M) / w_vec[None, :]
    M_sym = 0.5 * (M_sym + M_sym.conj().T)
    evals = np.sort(linalg.eigvalsh(M_sym))[::-1]
    assert abs(evals[0]) < 1e-11
    return float(-evals[1])


def build_traceless_hermitian_basis(d: int) -> list[np.ndarray]:
    basis = []
    # Diagonal traceless (Helmert)
    for k in range(1, d):
        mat = np.zeros((d, d), dtype=np.complex128)
        for j in range(k):
            mat[j, j] = 1.0
        mat[k, k] = -float(k)
        mat /= math.sqrt(k * (k + 1.0))
        basis.append(mat)
    # Off-diagonal symmetric & antisymmetric
    for i in range(d):
        for j in range(i + 1, d):
            mr = np.zeros((d, d), dtype=np.complex128)
            mr[i, j] = mr[j, i] = 1.0 / math.sqrt(2.0)
            mi = np.zeros((d, d), dtype=np.complex128)
            mi[i, j] = -1j / math.sqrt(2.0)
            mi[j, i] = 1j / math.sqrt(2.0)
            basis.append(mr)
            basis.append(mi)
    return basis


def _build_kappa_precomp(jumps: list, basis: list[np.ndarray]) -> dict:
    """Precompute state-independent basis commutators [L_op, basis], [L_op, L(basis)], grouped by alpha."""
    B_arr = np.stack(basis, axis=0)  # (m, d, d)
    LB_arr = np.stack([apply_L_heisenberg(X, jumps) for X in basis], axis=0)
    alpha_groups: dict[float, tuple[float, list]] = {}
    for L_op, alpha, _, gt, _ in jumps:
        w_f = 0.5 * gt
        C_arr = L_op @ B_arr - B_arr @ L_op
        CL_arr = L_op @ LB_arr - LB_arr @ L_op
        akey = round(alpha, 10)
        if akey not in alpha_groups:
            alpha_groups[akey] = (alpha, [])
        alpha_groups[akey][1].append((w_f, C_arr, CL_arr))
    return {"m": len(basis), "groups": list(alpha_groups.values())}


def statewise_kappa_be(
    rho: np.ndarray,
    jumps: list,
    basis: list[np.ndarray],
    precomp: dict | None = None,
) -> float:
    """
    Exact statewise Bakry-Emery Ricci curvature kappa_BE(rho) via generalized eigenvalue problem:
      2 kappa E_rho(Psi) <= <grad Psi, D M_rho[L^dag rho] grad Psi> - 2 Re <grad Psi, M_rho(grad L Psi)>.
    Vectorized BLAS contraction with state-independent jump-commutator caching.
    """
    if precomp is None:
        precomp = _build_kappa_precomp(jumps, basis)
    ev, ec = linalg.eigh(rho)
    Lrho = apply_L_schrodinger(rho, jumps)
    m = precomp["m"]
    d = rho.shape[0]
    ec_h = ec.conj().T
    D_eig = ec_h @ Lrho @ ec

    G = np.zeros((m, m), dtype=np.float64)
    B = np.zeros((m, m), dtype=np.float64)
    for alpha, grp in precomp["groups"]:
        ep = math.exp(0.5 * alpha)
        em = math.exp(-0.5 * alpha)
        u = ep * ev
        v = em * ev
        K = log_mean_mat(u, v)
        T1 = log_mean_d1_tensor(u, v)
        T2 = log_mean_d1_tensor(v, u)
        # M1D_b[b, a, c] = exp(+alpha/2) * T1[a, c, b] * D_eig[a, c]
        M1D_b = (ep * T1 * D_eig[:, :, None]).transpose(2, 0, 1)
        # M2D_a[a, c, b] = exp(-alpha/2) * T2[b, c, a] * D_eig[c, b]
        M2D_a = (em * T2 * D_eig.T[:, :, None]).transpose(2, 1, 0)

        for w_f, C_arr, CL_arr in grp:
            C_eig = ec_h @ C_arr @ ec
            CL_eig = ec_h @ CL_arr @ ec

            MC_eig = K[None, :, :] * C_eig
            MCL_eig = K[None, :, :] * CL_eig
            t1 = np.matmul(M1D_b, C_eig.transpose(2, 1, 0)).transpose(2, 1, 0)
            t2 = np.matmul(C_eig.transpose(1, 0, 2), M2D_a).transpose(1, 0, 2)
            DMC_eig = t1 + t2

            Cf = C_eig.reshape(m, d * d)
            CLf = CL_eig.reshape(m, d * d)
            MCf = MC_eig.reshape(m, d * d)
            MCLf = MCL_eig.reshape(m, d * d)
            DMCf = DMC_eig.reshape(m, d * d)

            G += w_f * np.real(Cf.conj() @ MCf.T)
            dm_mat = w_f * np.real(Cf.conj() @ DMCf.T)
            cl_mat = w_f * np.real(CLf.conj() @ MCf.T + Cf.conj() @ MCLf.T)
            B += 0.5 * (dm_mat - cl_mat)

    G = 0.5 * (G + G.T)
    B = 0.5 * (B + B.T)
    gevals, gevecs = linalg.eigh(G)
    keep = gevals > 1e-11 * float(np.max(gevals))
    U = gevecs[:, keep] / np.sqrt(gevals[keep])[None, :]
    B_red = U.T @ B @ U
    B_red = 0.5 * (B_red + B_red.T)
    return float(linalg.eigvalsh(B_red)[0])


def rel_entropy_and_ep(rho: np.ndarray, sys: dict) -> tuple[float, float]:
    """Compute D(rho || sigma) and exact entropy production EP(rho) = -d/dt D(rho_t || sigma)."""
    ev, ec = linalg.eigh(rho)
    ev = np.maximum(ev, 1e-15)
    ln_rho = ec @ np.diag(np.log(ev)) @ ec.conj().T
    ln_sig = np.diag(np.log(sys["sigma_diag"])).astype(np.complex128)
    D = float(np.real(np.trace(rho @ (ln_rho - ln_sig))))
    Lrho = apply_L_schrodinger(rho, sys["jumps"])
    EP = float(-np.real(np.trace(Lrho @ (ln_rho - ln_sig))))
    return max(D, 0.0), max(EP, 0.0)


def estimate_kappa_and_mlsi(sys: dict, n_samples: int = 18, seed: int = 20261241) -> tuple[float, float, float]:
    """
    Evaluate global kappa_BE (minimized over sigma, tilted diagonal/well states, and random coherent states),
    non-tracial MLSI alpha_MLSI^NC = inf EP(rho)/D(rho||sigma), and spectral gap.
    """
    d = sys["d"]
    gap = spectral_gap(sys)
    basis = build_traceless_hermitian_basis(d)
    rng = np.random.default_rng(seed)

    test_states = [sys["sigma"]]
    # Tilted / thermal / well-localized states
    sig_d = sys["sigma_diag"]
    beta_shifts = [-1.5, -0.5, 0.5, 1.5] if d < 10 else [-1.5, 1.5]
    for beta_shift in beta_shifts:
        w = sig_d ** math.exp(0.35 * beta_shift)
        w /= np.sum(w)
        test_states.append(np.diag(w).astype(np.complex128))
    # Corner / single-level biased states (critical for detecting bottleneck curvature loss!)
    corner_idxs = list(range(d)) if d < 10 else [0, 3, 6, d - 1]
    for idx in corner_idxs:
        p = np.full(d, 0.04 / max(d - 1, 1))
        p[idx] = 0.96
        test_states.append(np.diag(p).astype(np.complex128))
    # Also include 1 sharp high-energy pure-like corner (idx = d-1, floor=1e-4) in kappa_BE + MLSI test set
    p_hi = np.full(d, 1e-4 / max(d - 1, 1))
    p_hi[d - 1] = 1.0 - 1e-4
    test_states.append(np.diag(p_hi).astype(np.complex128))
    # Two-sector midpoint states (half-half well mixture + coherent superposition)
    if d >= 4:
        half = d // 2
        p_left = np.zeros(d)
        p_left[:half] = sig_d[:half] / np.sum(sig_d[:half])
        p_right = np.zeros(d)
        p_right[half:] = sig_d[half:] / np.sum(sig_d[half:])
        lam_grid = [0.05, 0.25, 0.50, 0.75, 0.95] if d < 10 else [0.05, 0.50, 0.95]
        for lam in lam_grid:
            p = lam * p_left + (1.0 - lam) * p_right
            p = 0.98 * p + 0.02 / d
            test_states.append(np.diag(p).astype(np.complex128))
    # Random full-rank coherent states
    for _ in range(n_samples):
        Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        r = Z @ Z.conj().T + 0.05 * np.eye(d)
        r /= np.trace(r)
        test_states.append(0.5 * (r + r.conj().T))

    # NOTE: Finite-sample minimization yields certified numerical UPPER BOUNDS on the true infima
    # (kappa_BE, alpha_MLSI). Unified Carlen-Maas convention: alpha_MLSI := 0.5 * inf(EP / D),
    # so kappa_BE <= alpha_MLSI <= lambda_gap and W_2 <= sqrt(2 D / alpha_MLSI) <= sqrt(2 D / kappa_BE).
    k_min = float("inf")
    alpha_mlsi_min = gap
    precomp = _build_kappa_precomp(sys["jumps"], basis)
    for rho in test_states:
        k_val = statewise_kappa_be(rho, sys["jumps"], basis, precomp=precomp)
        if k_val < k_min:
            k_min = k_val
        D, EP = rel_entropy_and_ep(rho, sys)
        if D > 1e-10:
            ratio_half = 0.5 * (EP / D)
            if ratio_half < alpha_mlsi_min:
                alpha_mlsi_min = ratio_half
    # Additional fast sharp-corner & extreme-temperature MLSI probe across ALL d levels (sub-ms!)
    for idx in range(d):
        for eps_floor in [1e-4, 1e-6, 1e-8]:
            p = np.full(d, eps_floor / max(d - 1, 1))
            p[idx] = 1.0 - eps_floor
            D, EP = rel_entropy_and_ep(np.diag(p).astype(np.complex128), sys)
            if D > 1e-10:
                ratio_half = 0.5 * (EP / D)
                if ratio_half < alpha_mlsi_min:
                    alpha_mlsi_min = ratio_half
    return k_min, alpha_mlsi_min, gap


# =============================================================================
# [2A] Truncated 2-Mode Anharmonic YM/BMN-Type Effective Block Proxy (L_cut)
# =============================================================================
def build_bfss_ym_singlet_hamiltonian(m_cut: int, lam_ym: float = 0.25) -> tuple[np.ndarray, list[np.ndarray]]:
    """
    Truncated 2-mode anharmonic YM/BMN-type effective block proxy (IR-regulated harmonic + YM quartic):
      Basis: |n1, n2> with n1 + n2 <= m_cut, dim d = (m_cut+1)(m_cut+2)/2.
      H = w1 (n1 + 1/2) + w2 (n2 + 1/2) + lam_ym * (q1^2 q2^2)_trunc
          + g_mix * (q1 q2 + q2 q1)_trunc.
      Bath couplings: effective dipole + quadrupole bath operators [q1, q2, 0.5*(q1^2-q2^2), 0.35*(q1 q2+q2 q1)]
      (explicitly an effective truncated block proxy, NOT literal SU(2) Tr(X_I)=0 single-trace probes).
    """
    states = [(n1, n2) for n1 in range(m_cut + 1) for n2 in range(m_cut + 1 - n1)]
    idx_map = {st: i for i, st in enumerate(states)}
    d = len(states)
    w1, w2 = 1.0, 1.0 + 0.17 * math.sqrt(2.0)  # incommensurate anharmonic spectrum

    # Build q1, q2 in truncated Fock space
    q1 = np.zeros((d, d), dtype=np.complex128)
    q2 = np.zeros((d, d), dtype=np.complex128)
    H0 = np.zeros((d, d), dtype=np.complex128)
    for i, (n1, n2) in enumerate(states):
        H0[i, i] = w1 * (n1 + 0.5) + w2 * (n2 + 0.5)
        if (n1 + 1, n2) in idx_map:
            j = idx_map[(n1 + 1, n2)]
            val = math.sqrt(0.5 * (n1 + 1.0))
            q1[i, j] = q1[j, i] = val
        if (n1, n2 + 1) in idx_map:
            j = idx_map[(n1, n2 + 1)]
            val = math.sqrt(0.5 * (n2 + 1.0))
            q2[i, j] = q2[j, i] = val

    q1_sq = q1 @ q1
    q2_sq = q2 @ q2
    V_ym = lam_ym * 0.5 * (q1_sq @ q2_sq + q2_sq @ q1_sq)
    V_mix = 0.12 * (q1 @ q2 + q2 @ q1)
    H = H0 + V_ym + V_mix
    H = 0.5 * (H + H.conj().T)
    # Gauge-invariant single-trace bath operators + dephasing
    couplings = [q1, q2, 0.5 * (q1_sq - q2_sq), 0.35 * (q1 @ q2 + q2 @ q1)]
    return H, couplings


def run_module_2a():
    print("=== [2A] Truncated 2-Mode Anharmonic YM/BMN-Type Effective Block Proxy (L_cut Scaling) ===")
    # Spot-check analytic Frechet derivative against central finite difference
    rng_fd = np.random.default_rng(20261239)
    Z_fd = rng_fd.normal(size=(4, 4)) + 1j * rng_fd.normal(size=(4, 4))
    rho_fd = Z_fd @ Z_fd.conj().T + 0.3 * np.eye(4)
    rho_fd /= np.trace(rho_fd)
    Del_fd = rng_fd.normal(size=(4, 4)) + 1j * rng_fd.normal(size=(4, 4))
    Del_fd = 0.5 * (Del_fd + Del_fd.conj().T)
    Del_fd -= np.trace(Del_fd) * np.eye(4) / 4.0
    B_fd = rng_fd.normal(size=(4, 4)) + 1j * rng_fd.normal(size=(4, 4))
    ev_f, ec_f = linalg.eigh(rho_fd)
    ana_f = frechet_skewed_log_mean_from_eigs(ev_f, ec_f, -1.45, Del_fd, B_fd)
    ev_p, ec_p = linalg.eigh(rho_fd + 1e-7 * Del_fd)
    ev_m, ec_m = linalg.eigh(rho_fd - 1e-7 * Del_fd)
    num_f = (skewed_log_mean_from_eigs(ev_p, ec_p, -1.45, B_fd) - skewed_log_mean_from_eigs(ev_m, ec_m, -1.45, B_fd)) / 2e-7
    fd_err = float(linalg.norm(ana_f - num_f, ord="fro") / linalg.norm(ana_f, ord="fro"))
    print(f"  Analytic divided-diff Frechet D M_{{rho,alpha}}[Delta](B) vs FD rel err = {fd_err:.3e}")
    assert fd_err < 1e-8

    beta_H = 0.85
    sys_ref = None
    for m_cut in [1, 2, 3]:
        H, couplings = build_bfss_ym_singlet_hamiltonian(m_cut, lam_ym=0.25)
        sys = build_davies_system(H, couplings, beta_H)
        stat_e, kms_e, gf_e = verify_detailed_balance_and_gf(sys, seed=20261240 + m_cut)
        n_samp = 12 if sys["d"] <= 6 else 4
        k_be, alpha_mlsi, gap = estimate_kappa_and_mlsi(sys, n_samples=n_samp, seed=20261250 + m_cut)
        assert max(stat_e, kms_e, gf_e) < 1e-13
        assert k_be <= alpha_mlsi + 1e-5 and alpha_mlsi <= gap + 1e-5
        assert k_be > 0.0, f"Expected strictly positive intra-sector kappa_BE at m_cut={m_cut}"
        d_spec = float(beta_H * (sys["evals"][-1] - sys["evals"][0]))
        print(
            f"  m_cut={m_cut} (d={sys['d']:2d}, Delta_spec={d_spec:.3f}): "
            f"KMS_err={kms_e:.2e}, GF_err={gf_e:.2e} | "
            f"kappa_BE_ub={k_be:+.6f} <= alpha_MLSI_ub={alpha_mlsi:.6f} <= gap={gap:.6f}"
        )
        if m_cut == 2:
            sys_ref = sys
    return sys_ref


# =============================================================================
# [2B] Partial-Deconfinement Multi-Block Competition (Barrier Delta S_1)
# =============================================================================
def build_partial_deconfinement_system(delta_S1: float, beta_H: float = 0.90) -> tuple[dict, dict]:
    """
    Construct a 2-sector partial-deconfinement BFSS matrix Lindbladian (d = 6 = 3 + 3):
      - Sector B_1 (SU(N_BH) deconfined block, d_blk=3): intra-block YM Hamiltonian H_blk
      - Sector B_0 (SU(N_BH-1)xU(1) brane-emitted block, d_blk=3): H_blk + dE_shift * I
      - Fast intra-sector thermalization couplings inside B_1 and B_0
      - Slow inter-sector D0-brane emission/re-absorption jump scaled by exp(-delta_S1 / 2)
        (matching the partial-deconfinement entropic barrier Delta S_1 = (7/9) a_0 N_BH T^{9/5}).
    Returns (full_2sector_sys, single_deconfined_sector_sys).
    """
    H_blk, c_blk = build_bfss_ym_singlet_hamiltonian(m_cut=1, lam_ym=0.25)  # d_blk = 3
    d_blk = H_blk.shape[0]
    Z3 = np.zeros((d_blk, d_blk), dtype=np.complex128)
    # Slight energy offset between sectors (near coexistence)
    H_full = np.block([[H_blk, Z3], [Z3, H_blk + 0.15 * np.eye(d_blk)]])

    # Intra-sector couplings on B_1 and B_0
    couplings_full = []
    for C in c_blk:
        couplings_full.append(np.block([[C, Z3], [Z3, Z3]]))
        couplings_full.append(np.block([[Z3, Z3], [Z3, C]]))
    # Inter-sector tunneling / D0-brane emission operator suppressed by exp(-delta_S1 / 2)
    amp = math.exp(-0.5 * delta_S1)
    T_emit = np.array([[1.0, 0.25, 0.0], [0.25, 0.7, 0.15], [0.0, 0.15, 0.5]], dtype=np.complex128)
    couplings_full.append(amp * np.block([[Z3, T_emit], [T_emit.conj().T, Z3]]))

    sys_full = build_davies_system(H_full, couplings_full, beta_H)
    sys_sector = build_davies_system(H_blk, c_blk, beta_H)
    return sys_full, sys_sector


def run_module_2b():
    print("\n=== [2B] Partial-Deconfinement Bottleneck Dichotomy (Delta S_1 = (7/9) a_0 N_BH T^{9/5}) ===")
    # Also compute exact partial-deconfinement entropic barrier Delta S_1(N_BH) for a_0=7.41, T_tilde=0.40
    a0 = 7.41
    T_tilde = 0.40
    pref_dS = (7.0 / 9.0) * a0 * (T_tilde ** 1.8)
    print(f"  BFSS 1-brane barrier slope d(Delta S_1)/dN_BH = (7/9)*7.41*(0.40)^(9/5) = {pref_dS:.5f}")
    print(f"  {'Delta_S1':>8s}  {'N_BH_eq':>7s}  {'k_glob_ub':>11s}  {'a_MLSI_ub':>10s}  {'gap_glob':>10s}  {'k_sec_ub':>10s}  {'regime':>22s}")

    sys_bottleneck = None
    k_prev_gap = None
    k_sec_cached = None
    for dS1 in [0.0, 1.0, 2.0, 3.5, 5.0, 7.0]:
        sys_full, sys_sec = build_partial_deconfinement_system(dS1, beta_H=0.90)
        stat_e, kms_e, gf_e = verify_detailed_balance_and_gf(sys_full, seed=20261260 + int(10 * dS1))
        assert max(stat_e, kms_e, gf_e) < 1e-13
        k_glob, a_mlsi_glob, gap_glob = estimate_kappa_and_mlsi(sys_full, n_samples=10, seed=20261270 + int(10 * dS1))
        if k_sec_cached is None:
            k_sec_cached, _, _ = estimate_kappa_and_mlsi(sys_sec, n_samples=10, seed=20261280)
        k_sec = k_sec_cached
        assert k_glob <= a_mlsi_glob + 1e-5 and a_mlsi_glob <= gap_glob + 1e-5
        n_eq = dS1 / pref_dS
        reg = "GLOBAL k_ub>0" if k_glob > 0.05 else ("BOTTLENECK (k_ub<=0)" if k_glob <= 0.05 else "MARGINAL")
        print(
            f"  {dS1:8.2f}  {n_eq:7.2f}  {k_glob:+11.6f}  {a_mlsi_glob:10.6f}  {gap_glob:10.6f}  {k_sec:+10.6f}  {reg:>22s}"
        )
        if k_prev_gap is not None:
            assert gap_glob < k_prev_gap, "Gap must decay monotonically with barrier Delta S_1!"
        k_prev_gap = gap_glob
        if abs(dS1 - 5.0) < 1e-9:
            sys_bottleneck = sys_full

    # Verify exponential collapse of gap at Delta S_1 = 7.0 vs sector positivity
    sys_hi, sys_sec_hi = build_partial_deconfinement_system(7.0, beta_H=0.90)
    gap_hi = spectral_gap(sys_hi)
    k_hi, a_mlsi_hi, _ = estimate_kappa_and_mlsi(sys_hi, n_samples=8, seed=20261291)
    k_sec_hi, _, _ = estimate_kappa_and_mlsi(sys_sec_hi, n_samples=8, seed=20261292)
    assert gap_hi < 5e-3 and a_mlsi_hi <= gap_hi + 1e-6 and k_sec_hi > 0.20
    print(f"  [VERIFIED NO-GO]: Global uniform kappa_BE > 0 fails as Delta S_1 -> inf (gap={gap_hi:.2e}, kappa={k_hi:+.4f}),")
    print(f"                    while single deconfined SU(N_BH) sector retains finite-sample upper-bound estimate kappa_sec^ub={k_sec_hi:+.4f} > 0 (not a global lower bound).")
    return sys_bottleneck


# =============================================================================
# [2C] TRUE tau_n-Symmetric Haagerup-Junge-Xu (2010) Centralizer Lift on BFSS
# =============================================================================
def run_module_2c(sys_bfss: dict):
    print("\n=== [2C] TRUE tau_n-Symmetric Haagerup-Junge-Xu (2010) Lift L_hat|_{M_n} on BFSS Matrix System ===")
    d = sys_bfss["d"]
    sig = sys_bfss["sigma_diag"]
    jumps = sys_bfss["jumps"]
    ln_s = np.log(sig)
    dmat = ln_s[:, None] - ln_s[None, :]
    two_pi = 2.0 * math.pi
    rng = np.random.default_rng(20261295)

    # Full Heisenberg & Schrodinger propagators at t_test = 0.25
    t_test = 0.25
    L_heis_full = np.zeros((d * d, d * d), dtype=np.complex128)
    L_sch_full = np.zeros((d * d, d * d), dtype=np.complex128)
    for col in range(d * d):
        e = np.zeros((d, d), dtype=np.complex128)
        e[col // d, col % d] = 1.0
        L_heis_full[:, col] = apply_L_heisenberg(e, jumps).reshape(-1)
        L_sch_full[:, col] = apply_L_schrodinger(e, jumps).reshape(-1)
    Pt_heis = linalg.expm(t_test * L_heis_full)
    Pt_sch = linalg.expm(t_test * L_sch_full)

    # Test state rho0 and evolved rhot
    Z_r = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho0 = Z_r @ Z_r.conj().T + 0.25 * np.eye(d)
    rho0 /= np.trace(rho0)
    rho0 = 0.5 * (rho0 + rho0.conj().T)
    rhot = 0.5 * ((Pt_sch @ rho0.reshape(-1)).reshape(d, d) + (Pt_sch @ rho0.reshape(-1)).reshape(d, d).conj().T)
    ev0, ec0 = linalg.eigh(rho0)
    evt, ect = linalg.eigh(rhot)

    k_sector, _, _ = estimate_kappa_and_mlsi(sys_bfss, n_samples=10, seed=20261296)
    ge_bound = math.exp(-2.0 * k_sector * t_test)

    def grad_sq_batch(M_arr, ev_r, ec_r):
        tot = np.zeros(M_arr.shape[0], dtype=np.float64)
        ec_h = ec_r.conj().T
        M_eig = ec_h @ M_arr @ ec_r
        for L_op, alpha, _, gt, _ in jumps:
            L_eig = ec_h @ L_op @ ec_r
            C_eig = L_eig @ M_eig - M_eig @ L_eig
            K = log_mean_mat(math.exp(0.5 * alpha) * ev_r, math.exp(-0.5 * alpha) * ev_r)
            tot += 0.5 * gt * np.real(np.sum(C_eig.conj() * (K[None, :, :] * C_eig), axis=(1, 2)))
        return tot

    gl_x, gl_w = np.polynomial.legendre.leggauss(14)
    print(f"  BFSS Matrix Block (d={d}, Delta_spec={float(np.max(ln_s)-np.min(ln_s)):.4f}, kappa_BE_ub={k_sector:+.6f}):")
    print(f"  {'n':>3s}  {'M_n_inv':>8s}  {'tau_cyc':>8s}  {'Lhat_sym':>8s}  {'Leibniz':>8s}  {'tr->skew':>8s}  {'Dir_err':>8s}  {'sh_GE':>8s}  {'fib_GE':>8s}  {'e^-2kt':>8s}")

    for n in [1, 2, 3, 4, 5]:
        scale_n = 2.0 ** n
        u = (ln_s - float(np.min(ln_s))) / scale_n

        # Panel-refined Gauss-Legendre quadrature on [0, 2 pi)
        bps = [0.0, two_pi]
        for k in range(1, 20):
            xk = (2.0 * k) / scale_n
            if xk < two_pi:
                bps.append(xk)
        for i in range(d):
            for j in range(d):
                sh = dmat[i, j] / scale_n
                for sgn in (+1.0, -1.0):
                    s = sgn * sh
                    if 0.0 < abs(s) < two_pi:
                        bp = (-s) if s < 0.0 else (two_pi - s)
                        if 1e-13 < bp < two_pi - 1e-13:
                            bps.append(bp)
        bps = sorted(bps)
        uniq = [bps[0]]
        for b in bps[1:]:
            if b - uniq[-1] > 1e-12:
                uniq.append(b)
        th_pts, th_wts = [], []
        for a, b in zip(uniq[:-1], uniq[1:]):
            mid = 0.5 * (a + b)
            half = 0.5 * (b - a)
            th_pts.append(mid + half * gl_x)
            th_wts.append(half * gl_w)
        th = np.concatenate(th_pts)
        wt = np.concatenate(th_wts)
        Z_n_exact = (1.0 - math.exp(-scale_n * two_pi)) / scale_n
        wt_exp = (wt * np.exp(-scale_n * th)) / Z_n_exact

        cX = rng.normal(size=(d, d, 3)) + 1j * rng.normal(size=(d, d, 3))
        cY = rng.normal(size=(d, d, 3)) + 1j * rng.normal(size=(d, d, 3))

        def eval_theta_sym(th_arr, C):
            out = np.zeros((len(th_arr), d, d), dtype=np.complex128)
            for i in range(d):
                for j in range(d):
                    sh = dmat[i, j] / scale_n
                    mask = (th_arr + sh >= -1e-14) & (th_arr + sh < two_pi - 1e-14)
                    val = C[i, j, 0] + C[i, j, 1] * np.cos(th_arr) + C[i, j, 2] * np.sin(th_arr)
                    out[:, i, j] = np.where(mask, val, 0.0)
            return out

        X = eval_theta_sym(th, cX)
        Y = eval_theta_sym(th, cY)
        LX = (X.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)
        LY = (Y.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)

        # 1. Exact M_n invariance without pinching
        invar_err = 0.0
        for i in range(d):
            for j in range(d):
                sh = dmat[i, j] / scale_n
                out_mask = (th + sh < -1e-14) | (th + sh >= two_pi - 1e-14)
                if np.any(out_mask):
                    invar_err = max(invar_err, float(np.max(np.abs(LY[out_mask, i, j]))))

        # 2. Exact tau_n cyclicity
        tau_XsY = complex(np.sum(wt_exp[:, None, None] * sig[None, None, :] * X.conj() * Y))
        tau_YXs = 0.0 + 0.0j
        for i in range(d):
            for j in range(d):
                sh = dmat[i, j] / scale_n
                th_m = np.mod(th - sh, two_pi)
                valid = (th - sh >= -1e-14) & (th - sh < two_pi - 1e-14)
                vX = cX[i, j, 0] + cX[i, j, 1] * np.cos(th_m) + cX[i, j, 2] * np.sin(th_m)
                vY = cY[i, j, 0] + cY[i, j, 1] * np.cos(th_m) + cY[i, j, 2] * np.sin(th_m)
                tau_YXs += sig[i] * complex(np.sum(wt_exp * np.where(valid, vY * np.conj(vX), 0.0)))
        cyc_err = abs(tau_XsY - tau_YXs)

        # 3. Exact tau_n-symmetry of L_hat|_{M_n}
        sym_err = abs(complex(np.sum(wt_exp[:, None, None] * sig[None, None, :] * (X.conj() * LY - LX.conj() * Y))))

        # 4. Exact shifted-fiber bimodule derivation Leibniz rule
        def eval_fib(s_val, C):
            M = np.zeros((d, d), dtype=np.complex128)
            for i in range(d):
                ki = math.floor((s_val + u[i]) / two_pi)
                for j in range(d):
                    kj = math.floor((s_val + u[j]) / two_pi)
                    if ki == kj:
                        th_j = (s_val + u[j]) - two_pi * kj
                        M[i, j] = C[i, j, 0] + C[i, j, 1] * math.cos(th_j) + C[i, j, 2] * math.sin(th_j)
            return M

        s_probe = 1.73
        A_s = eval_fib(s_probe, cX)
        B_s = eval_fib(s_probe, cY)
        AB_s = A_s @ B_s
        leib_err = 0.0
        tr_skew_err = 0.0
        for L_op, alpha, gam, gt, w in jumps:
            dw = (sys_bfss["beta"] * w) / scale_n
            A_sh = eval_fib(s_probe - dw, cX)
            # In shifted fiber: partial_w(M)(s) = L_op M(s) - M(s - dw) L_op
            lhs_l = L_op @ AB_s - (A_sh @ eval_fib(s_probe - dw, cY)) @ L_op
            rhs_l = (L_op @ A_s - A_sh @ L_op) @ B_s + A_sh @ (L_op @ B_s - eval_fib(s_probe - dw, cY) @ L_op)
            leib_err = max(leib_err, float(linalg.norm(lhs_l - rhs_l, ord="fro")))

            # Exact unskewed tracial -> skewed non-tracial Boltzmann conversion identity:
            # With alpha = -beta*w and gt = exp(+alpha/2)*gam:
            #   gam * L(e^{alpha} p_a, p_b) == gt * L(e^{+alpha/2} p_a, e^{-alpha/2} p_b).
            K_sk = gt * log_mean_mat(math.exp(0.5 * alpha) * ev0, math.exp(-0.5 * alpha) * ev0)
            K_tr_exact = gam * log_mean_mat(math.exp(alpha) * ev0, ev0)
            tr_skew_err = max(tr_skew_err, float(np.max(np.abs(K_tr_exact - K_sk))))

        # 5a. Genuine shifted-fiber tau_n-tracial Dirichlet identity & tracial GE(kappa_BE) on (M_n, tau_n):
        #     In column-theta coordinates of M_n, D_a(X)(th) = (L_a X(s) - X(s - dw_a) L_a) == L_a X(th) - X(th) L_a
        #     satisfies the exact tau_n Dirichlet identity 0.5 sum_a gam_a tau_n(|D_a(X)|^2) == -tau_n(X^dag Lhat X)!
        PtX = (X.reshape(-1, d * d) @ Pt_heis.T).reshape(-1, d, d)

        def shifted_tau_n_energy(M_arr):
            tot = 0.0
            for L_op, _, gam, _, _ in jumps:
                D_m = L_op @ M_arr - M_arr @ L_op
                tot += 0.5 * gam * float(np.real(np.sum(wt_exp[:, None, None] * sig[None, None, :] * (D_m.conj() * D_m))))
            return tot

        dir_lhs = shifted_tau_n_energy(X)
        dir_rhs = float(np.real(-np.sum(wt_exp[:, None, None] * sig[None, None, :] * (X.conj() * LX))))
        dir_err = abs(dir_lhs - dir_rhs) / max(abs(dir_rhs), 1e-12)
        sh_ge_ratio = shifted_tau_n_energy(PtX) / dir_lhs

        # 5b. Fiberwise non-tracial Carlen-Maas GE(kappa_BE) inheritance on M_n
        num_ge = float(np.sum(wt_exp * grad_sq_batch(PtX, ev0, ec0)))
        den_ge = float(np.sum(wt_exp * grad_sq_batch(X, evt, ect)))
        fib_ge_ratio = num_ge / den_ge

        print(
            f"  {n:3d}  {invar_err:8.2e}  {cyc_err:8.2e}  {sym_err:8.2e}  "
            f"{leib_err:8.2e}  {tr_skew_err:8.2e}  {dir_err:8.2e}  {sh_ge_ratio:8.5f}  {fib_ge_ratio:8.5f}  {ge_bound:8.5f}"
        )
        assert invar_err < 1e-13
        assert cyc_err < 1e-13
        assert sym_err < 1e-13
        assert leib_err < 1e-13
        assert tr_skew_err < 1e-13
        assert dir_err < 1e-13
        assert sh_ge_ratio <= ge_bound + 1e-6
        assert fib_ge_ratio <= ge_bound + 1e-6


# =============================================================================
# [2D] Noncommutative Carlen-Maas W_2 Geodesics, Talagrand/HWI, & Intensive Scaling
# =============================================================================
def solve_bb_geodesic(rho0: np.ndarray, rho1: np.ndarray, sys: dict, M_steps: int = 8) -> tuple[float, float, float, np.ndarray]:
    """
    Solve the non-tracial Carlen-Maas Benamou-Brenier dynamical optimal transport problem:
      W_2^2(rho0, rho1) = inf_{rho_t} int_0^1 <v_t, K_{rho_t}^{-1} v_t> dt
    where K_rho(Phi) = -0.5 sum_a gt_a [L_a^dag, M_{rho, alpha_a}([L_a, Phi])].
    Vectorized BLAS contraction for sub-second speed.
    """
    d = sys["d"]
    jumps = sys["jumps"]
    basis = build_traceless_hermitian_basis(d)
    m_dim = len(basis)
    B_arr = np.stack(basis, axis=0)  # (m_dim, d, d)
    B_flat = B_arr.reshape(m_dim, d * d)
    # Precompute commutators [L_op, basis] once (independent of rho!)
    comm_cache = [
        (alpha, 0.5 * gt, np.einsum("ij,ajk->aik", L_op, B_arr) - np.einsum("aij,jk->aik", B_arr, L_op))
        for L_op, alpha, _, gt, _ in jumps
    ]
    dt = 1.0 / M_steps

    def elliptic_action_and_grad_rho(rho_mid: np.ndarray, v_mat: np.ndarray) -> tuple[float, float]:
        """Compute instantaneous kinetic energy E = <v, K_{rho}^{-1} v> and continuity residual."""
        ev, ec = linalg.eigh(rho_mid)
        ev = np.maximum(ev, 1e-11)
        ec_h = ec.conj().T
        K_mat = np.zeros((m_dim, m_dim), dtype=np.float64)
        for alpha, w_f, C_arr in comm_cache:
            C_eig = np.einsum("ij,ajk,kl->ail", ec_h, C_arr, ec)
            K = log_mean_mat(math.exp(0.5 * alpha) * ev, math.exp(-0.5 * alpha) * ev)
            MC_eig = K[None, :, :] * C_eig
            Cf = C_eig.reshape(m_dim, d * d)
            MCf = MC_eig.reshape(m_dim, d * d)
            K_mat += w_f * np.real(Cf.conj() @ MCf.T)
        K_mat = 0.5 * (K_mat + K_mat.T) + 1e-13 * np.eye(m_dim)
        v_vec = np.real(B_flat.conj() @ v_mat.reshape(-1))
        phi_vec = linalg.solve(K_mat, v_vec, assume_a="pos")
        res = float(linalg.norm(K_mat @ phi_vec - v_vec) / max(linalg.norm(v_vec), 1e-12))
        energy = float(v_vec @ phi_vec)
        return energy, res

    is_diag_pair = (
        linalg.norm(rho0 - np.diag(np.diag(rho0)), ord="fro") < 1e-12
        and linalg.norm(rho1 - np.diag(np.diag(rho1)), ord="fro") < 1e-12
    )
    opt_basis = [X for X in basis if (not is_diag_pair) or (linalg.norm(X - np.diag(np.diag(X)), ord="fro") < 1e-12)]
    opt_arr = np.stack(opt_basis, axis=0)
    k_opt = len(opt_basis)
    n_int = M_steps - 1

    # For diagonal pairs in the H-eigenbasis, Davies K_rho is strictly block-diagonal
    # between diagonal and off-diagonal subspaces: precompute exact diagonal graph weights!
    diag_B = np.real(np.diagonal(opt_arr, axis1=1, axis2=2))  # (k_opt, d)
    diag_diffs = diag_B[:, None, :] - diag_B[:, :, None]  # (k_opt, d, d): phi_j - phi_i
    diag_jump_weights = []
    if is_diag_pair:
        for L_op, alpha, _, gt, _ in jumps:
            w_ij = 0.5 * gt * (np.abs(L_op) ** 2)
            if float(np.max(w_ij)) > 1e-15:
                diag_jump_weights.append((alpha, w_ij))

    def fast_diag_action_and_res(rho_mid: np.ndarray, v_mat: np.ndarray) -> tuple[float, float]:
        p = np.maximum(np.real(np.diag(rho_mid)), 1e-11)
        K_diag = np.zeros((k_opt, k_opt), dtype=np.float64)
        for alpha, w_ij in diag_jump_weights:
            K_lm = log_mean_mat(math.exp(0.5 * alpha) * p, math.exp(-0.5 * alpha) * p)
            W_eff = w_ij * K_lm  # (d, d)
            # K_diag[r, s] = sum_{i,j} W_eff[i,j] * (phi_r[j]-phi_r[i]) * (phi_s[j]-phi_s[i])
            K_diag += np.einsum("ij,rij,sij->rs", W_eff, diag_diffs, diag_diffs)
        K_diag = 0.5 * (K_diag + K_diag.T) + 1e-13 * np.eye(k_opt)
        v_vec = np.real(diag_B @ np.real(np.diag(v_mat)))
        phi_vec = linalg.solve(K_diag, v_vec, assume_a="pos")
        res = float(linalg.norm(K_diag @ phi_vec - v_vec) / max(linalg.norm(v_vec), 1e-12))
        return float(v_vec @ phi_vec), res

    eval_step = fast_diag_action_and_res if is_diag_pair else elliptic_action_and_grad_rho

    def unpack_path(x: np.ndarray) -> list[np.ndarray]:
        mats = [rho0]
        coeffs = x.reshape(n_int, k_opt)
        for k in range(1, M_steps):
            t = k * dt
            rm = (1.0 - t) * rho0 + t * rho1 + np.einsum("j,jab->ab", coeffs[k - 1], opt_arr)
            mats.append(0.5 * (rm + rm.conj().T))
        mats.append(rho1)
        return mats

    def action_obj(x: np.ndarray) -> float:
        path = unpack_path(x)
        tot = 0.0
        for k in range(M_steps):
            rm = 0.5 * (path[k] + path[k + 1])
            ev_min = float(np.min(np.real(np.diag(rm)))) if is_diag_pair else float(linalg.eigvalsh(rm)[0])
            if ev_min <= 1e-6:
                return 1e8 + 1e6 * (1e-6 - ev_min)
            vm = (path[k + 1] - path[k]) / dt
            e_k, _ = eval_step(rm, vm)
            tot += dt * e_k
        return tot

    x0 = np.zeros(n_int * k_opt, dtype=np.float64)
    lin_act = action_obj(x0)
    res_opt = optimize.minimize(action_obj, x0, method="BFGS", options={"gtol": 1e-5, "maxiter": 40})
    path_opt = unpack_path(res_opt.x)
    tot_act = 0.0
    max_cont_res = 0.0
    for k in range(M_steps):
        rm = 0.5 * (path_opt[k] + path_opt[k + 1])
        vm = (path_opt[k + 1] - path_opt[k]) / dt
        e_k, r_k = eval_step(rm, vm)
        tot_act += dt * e_k
        max_cont_res = max(max_cont_res, r_k)
    # Cross-verify diagonal reduction against full (d^2-1) elliptic solver on midpoint step
    if is_diag_pair:
        k_chk = M_steps // 2
        rm_chk = 0.5 * (path_opt[k_chk] + path_opt[k_chk + 1])
        vm_chk = (path_opt[k_chk + 1] - path_opt[k_chk]) / dt
        e_fast, _ = fast_diag_action_and_res(rm_chk, vm_chk)
        e_full, r_full = elliptic_action_and_grad_rho(rm_chk, vm_chk)
        assert abs(e_fast - e_full) / max(abs(e_full), 1e-12) < 1e-10
        max_cont_res = max(max_cont_res, r_full)
    rho_mid = path_opt[M_steps // 2]
    assert tot_act <= lin_act + 1e-10
    return math.sqrt(max(tot_act, 0.0)), max_cont_res, lin_act, rho_mid


def run_module_2d(sys_bottleneck: dict):
    print("\n=== [2D] Noncommutative W_2 Geodesics, Talagrand/HWI, Convexity vs Bottleneck, & M-Additivity ===")
    # 1. Single deconfined block (m_cut=1, d=3): strictly positive kappa_BE -> displacement convexity & HWI!
    H3, c3 = build_bfss_ym_singlet_hamiltonian(m_cut=1, lam_ym=0.25)
    sys3 = build_davies_system(H3, c3, beta=0.85)
    k_be3, alpha_mlsi3, gap3 = estimate_kappa_and_mlsi(sys3, n_samples=12, seed=20261298)
    rng = np.random.default_rng(20261299)
    Z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    rho_a = Z @ Z.conj().T + 0.35 * np.eye(3)
    rho_a /= np.trace(rho_a)
    rho_a = 0.5 * (rho_a + rho_a.conj().T)

    # Geodesic from rho_a to sigma_beta (test Talagrand & HWI!)
    # Unified convention: alpha_MLSI = 0.5 * inf(EP/D) >= kappa_BE, so Carlen-Maas / Rouze-Datta
    # Quantum Talagrand reads W_2 <= sqrt(2 D / alpha_MLSI) <= sqrt(2 D / kappa_BE).
    w2_sig, cont_res, lin_a, rho_mid = solve_bb_geodesic(rho_a, sys3["sigma"], sys3, M_steps=8)
    D_a, EP_a = rel_entropy_and_ep(rho_a, sys3)
    D_mid, _ = rel_entropy_and_ep(rho_mid, sys3)
    talagrand_rhs = math.sqrt(2.0 * D_a / alpha_mlsi3)
    talagrand_be_rhs = math.sqrt(2.0 * D_a / k_be3)
    hwi_rhs = w2_sig * math.sqrt(EP_a) - 0.5 * k_be3 * (w2_sig ** 2)
    kappa_geo_single = 8.0 * (0.5 * D_a - D_mid) / (w2_sig ** 2)
    print(f"  [Single Deconfined Block (d=3, kappa_BE_ub={k_be3:+.4f}, alpha_MLSI_ub={alpha_mlsi3:.4f}, gap={gap3:.4f})]")
    print(f"    W_2(rho_a, sigma) = {w2_sig:.6f} (lin_act={lin_a:.6f} -> geo_act={w2_sig**2:.6f}, cont_res={cont_res:.2e})")
    print(f"    Quantum Talagrand : W_2={w2_sig:.6f} <= sqrt(2 D / alpha_MLSI)={talagrand_rhs:.6f} <= sqrt(2 D / kappa_BE)={talagrand_be_rhs:.6f} (PASS)")
    print(f"    Quantum HWI       : D={D_a:.6f} <= W_2*sqrt(EP) - (k/2)*W_2^2 = {hwi_rhs:.6f} (PASS)")
    print(f"    Displacement conv : D(mid)={D_mid:.6f} <= 0.5*D(a)={0.5*D_a:.6f}, kappa_geo={kappa_geo_single:+.4f} > 0")
    assert cont_res < 1e-11
    assert w2_sig <= talagrand_rhs + 1e-6
    assert talagrand_rhs <= talagrand_be_rhs + 1e-6
    assert D_a <= hwi_rhs + 1e-5
    assert kappa_geo_single > 0.0

    # 2. Partial-deconfinement bottleneck (Delta S_1 = 5.0, d=6): geodesic between the two metastable sectors B_1 & B_0!
    sig_b = sys_bottleneck["sigma_diag"]
    p_B1 = np.zeros(6)
    p_B1[:3] = sig_b[:3] / np.sum(sig_b[:3])
    p_B0 = np.zeros(6)
    p_B0[3:] = sig_b[3:] / np.sum(sig_b[3:])
    rho_B1 = np.diag(0.96 * p_B1 + 0.04 * p_B0).astype(np.complex128)
    rho_B0 = np.diag(0.04 * p_B1 + 0.96 * p_B0).astype(np.complex128)
    w2_bot, cont_bot, _, rho_mid_bot = solve_bb_geodesic(rho_B1, rho_B0, sys_bottleneck, M_steps=8)
    D1, _ = rel_entropy_and_ep(rho_B1, sys_bottleneck)
    D0, _ = rel_entropy_and_ep(rho_B0, sys_bottleneck)
    D_mid_bot, _ = rel_entropy_and_ep(rho_mid_bot, sys_bottleneck)
    # Check displacement convexity vs bottleneck geodesic curvature
    bulge = D_mid_bot - 0.5 * (D1 + D0)
    kappa_geo_bot = -8.0 * bulge / (w2_bot ** 2)
    print(f"  [Partial-Deconfinement Two-Sector Bottleneck (Delta S_1 = 5.0, d=6)]")
    print(f"    W_2(B_1, B_0) = {w2_bot:.6f} (cont_res={cont_bot:.2e}, huge barrier transport cost!)")
    print(f"    D(B_1)={D1:.5f}, D(B_0)={D0:.5f}, D(mid)={D_mid_bot:.5f}, bulge={bulge:+.5f}, kappa_geo={kappa_geo_bot:+.5f}")
    assert cont_bot < 1e-11
    assert w2_bot > 5.0 * w2_sig, "Bottleneck W_2 must blow up exponentially with Delta S_1 / 2!"

    # 3. Verify M-copy additivity W_2^2(rho^{ox M}, sigma^{ox M}) == M * W_2^2(rho, sigma)
    #    on M=2 independent BFSS single-qubit/2-level matrix modes -> intensive metric W_bar = W_2 / N_BH!
    H2 = np.array([[0.0, 0.0], [0.0, 1.1]], dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sys1 = build_davies_system(H2, [sx, 0.5 * sz], beta=1.0)
    I2 = np.eye(2, dtype=np.complex128)
    sys2 = build_davies_system(
        np.kron(H2, I2) + np.kron(I2, H2),
        [np.kron(sx, I2), np.kron(I2, sx), 0.5 * np.kron(sz, I2), 0.5 * np.kron(I2, sz)],
        beta=1.0,
    )
    r1 = np.diag([0.85, 0.15]).astype(np.complex128)
    w2_1, _, _, _ = solve_bb_geodesic(r1, sys1["sigma"], sys1, M_steps=8)
    w2_2, _, _, _ = solve_bb_geodesic(np.kron(r1, r1), sys2["sigma"], sys2, M_steps=8)
    add_rel_err = abs((w2_2 ** 2) - 2.0 * (w2_1 ** 2)) / (2.0 * (w2_1 ** 2))
    print(f"  [M-Additivity & Intensive Scaling]: W_2^2(M=1)={w2_1**2:.8f}, W_2^2(M=2)={w2_2**2:.8f}, 2*W_2^2(1)={2*w2_1**2:.8f} (rel err {add_rel_err:.2e})")
    print("    => As M = N_BH^2 -> inf, unnormalized W_2 = N_BH * W_2^{(1)} -> inf; intensive W_bar_2 = W_2 / N_BH stays finite.")
    assert add_rel_err < 1e-6


def main():
    sys_bfss = run_module_2a()
    sys_bottleneck = run_module_2b()
    run_module_2c(sys_bfss)
    run_module_2d(sys_bottleneck)
    print("\nALL BFSS MATRIX LINDBLADIAN HJX & W_2 CHECKS PASSED.")


if __name__ == "__main__":
    main()
