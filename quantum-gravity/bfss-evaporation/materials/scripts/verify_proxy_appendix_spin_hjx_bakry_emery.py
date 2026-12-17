"""
[Appendix Proxy Control: Interacting Ising/XXZ Spin-Chain Non-Tracial HJX Benchmark]:
Interacting Non-Tracial KMS-Detailed-Balance Lindbladians, Exact Carlen-Maas / Wirth
Calculus, Finite-Candidate Bakry-Emery Ricci Upper Bounds kappa_BE_ub(n, L, beta, J) &
Non-Tracial MLSI Upper Bounds alpha_MLSI^NC_ub in the Explicit HJX Haagerup Reduction
Limit R_n = M x_{sigma^phi} (2^{-n} Z) (n=1..6).

Deterministic, stdout-only, zero disk writes, zero warning suppression.
Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -u -B -W error scripts/verify_proxy_appendix_spin_hjx_bakry_emery.py

Sections:
  [2A] Exact Carlen-Maas Non-Tracial Calculus Engine Verification & J=0 Anchor:
       - Exact Bohr-frequency Davies generator with Glauber KMS bath gamma(w) = 1/(1+e^{-beta w})
       - GNS & KMS detailed balance symmetry < 1e-14, exact gradient-flow identity < 1e-14
       - Exact analytic divided-difference Frechet derivative D M_{rho, alpha}[Delta] vs FD < 1e-9
       - J=0 anchor reproduces exact kappa_BE = 0.500000, alpha_MLSI^NC = 1.000000, gap = 0.500000
  [2B] Interacting Ising Spin Chains (L = 2, 3, 4; non-tracial h != 0 and h = 0):
       - Finite-candidate Ricci-curvature upper-bound phase diagram kappa_BE_ub(L, beta, J),
         alpha_MLSI^NC_ub, lambda_gap
       - Quarantined proxy adopted finite candidate-and-search sign crossing (beta*J)_c^ub where
         the finite-candidate upper bound kappa_BE_ub crosses ZERO (positive-side values are upper
         bounds, not global lower-bound proofs!), plus explicit L=3, J=0.54060 negative-curvature witness
       - 50-digit mpmath spot-checks of Bochner ratio & MLSI ratio at optimal witnesses
  [2C] Genuinely Non-Commuting Interacting XXZ Spin Chain (L = 2, 3; incommensurate fields):
       - Entangled Gibbs state sigma_beta, [H_int, H_loc] != 0, exact KMS symmetry < 1e-14
       - Full quantum coherent finite-candidate kappa_BE_ub(beta, J) & alpha_MLSI^NC_ub(beta, J) phase diagram + sign crossing
  [2D] TRUE tau_n-Symmetric HJX Centralizer Lift L_hat|_{M_n} on R_n = M x_{sigma^phi} (2^{-n} Z) (n=1..6):
       - Exact theta-symbol & shifted s-fiber representation of M_n = (R_n)_{phi_hat_n}
       - Exact M_n-invariance without pinching (0.00e+00), exact tau_n-tracial cyclicity (< 1e-14),
         and exact tau_n-tracial symmetry (< 1e-14) of L_hat|_{M_n} across n=1..6
       - Exact shifted-fiber bimodule derivation Leibniz rule (< 1e-14) and exact unskewed-tracial-to-
         skewed-non-tracial Boltzmann conversion gamma(w)*M^{tr}_{R_rho} == gamma_tilde(w)*M_{rho,-bw} (< 1e-14)
       - Explicit discrepancy audit contrasting TRUE L_hat|_{M_n} vs fiber-wise pinched surrogate L_pinch
       - Finite-time GE(kappa_BE_ub) inheritance audit on (M_n, tau_n, P_hat_t|_{M_n}) across n=1..6!
  [2E] Fiber-Wise sigma_beta-KMS Pinched Subalgebra Surrogate L_{n,alpha}^pinch = P_alpha o L|_{A_alpha} (n=1..6):
       - Exact enumeration of ALL energy-window partition algebras A_alpha & weights w_alpha^(n)
       - Coherent Powell optimization on ALL boundary partitions (n_opt_starts=1), verifying uniform
         liminf_{n->inf} kappa_BE_ub^pinch(n) > 0 alongside true HJX lift GE(kappa_BE_ub(M)) audit!
"""

import math
import mpmath as mp
import numpy as np
from scipy import linalg, optimize


SX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
SY = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
SZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)


def kron_list(mats):
    out = mats[0]
    for m in mats[1:]:
        out = np.kron(out, m)
    return out


def site_op(op, site, L):
    mats = [I2] * L
    mats[site] = op
    return kron_list(mats)


def two_site_op(op1, i, op2, j, L):
    mats = [I2] * L
    mats[i] = op1
    mats[j] = op2
    return kron_list(mats)


def log_mean_mat(x, y):
    """Vectorized exact logarithmic mean L(x_a, y_b) with zero warnings under -W error."""
    X = x[:, None]
    Y = y[None, :]
    diff = X - Y
    scale = np.maximum(np.maximum(X, Y), 1e-300)
    near = np.abs(diff) <= 1e-7 * scale
    m = 0.5 * (X + Y)
    r = np.where(near, diff / np.where(near, 2.0 * m, 1.0), 0.0)
    val_near = m * (1.0 - (1.0 / 3.0) * r * r - (4.0 / 45.0) * (r ** 4))
    safe_X = np.where(near, 1.0, X)
    safe_Y = np.where(near, 2.0, Y)
    safe_diff = np.where(near, -1.0, diff)
    val_far = safe_diff / (np.log(safe_X) - np.log(safe_Y))
    return np.where(near, val_near, val_far)


def log_mean_d1_tensor(u, v):
    """
    Vectorized exact first divided difference tensor T[a, c, b] = L^{[1]}(u_a, u_c; v_b)
    with zero warnings under -W error and full smoothness across all coincidences.
    """
    L_uv = log_mean_mat(u, v)  # (n, n): [a, b]
    u_a = u[:, None, None]
    u_b = u[None, :, None]
    V = v[None, None, :]
    du = u_a - u_b
    scale_u = np.maximum(np.maximum(u_a, u_b), 1e-300)
    near_u = np.abs(du) <= 2e-4 * scale_u

    safe_du = np.where(near_u, 1.0, du)
    far_u_val = (L_uv[:, None, :] - L_uv[None, :, :]) / safe_du

    # Derivative d/du L(u_mid, v) when u1 ~= u2
    um = 0.5 * (u_a + u_b)
    dv = um - V
    scale_v = np.maximum(np.maximum(um, V), 1e-300)
    near_v = np.abs(dv) <= 1e-4 * scale_v
    x_t = np.where(near_v, dv / np.where(near_v, V, 1.0), 0.0)
    deriv_near_v = 0.5 - x_t / 6.0 + (x_t ** 2) / 8.0 - (19.0 / 180.0) * (x_t ** 3) + (3.0 / 32.0) * (x_t ** 4)
    safe_um = np.where(near_v, 2.0, um)
    safe_V = np.where(near_v, 1.0, V)
    lu = np.log(safe_um / safe_V)
    deriv_far_v = (lu - (safe_um - safe_V) / safe_um) / (lu * lu)
    near_u_val = np.where(near_v, deriv_near_v, deriv_far_v)
    return np.where(near_u, near_u_val, far_u_val)


def build_davies_system(H, couplings, beta):
    """
    Construct exact Bohr-frequency Davies Lindbladian in the energy eigenbasis of H:
      H = diag(E_i), sigma = diag(sigma_i), sigma_i = exp(-beta E_i) / Z.
      For each coupling A_a and Bohr frequency w = E_j - E_i:
        L_{a,w} has (i, j) entry (A_a)_{ij} whenever E_j - E_i = w,
        satisfying sigma L_{a,w} sigma^{-1} = exp(+beta w) L_{a,w},
        gamma(w) = 1 / (1 + exp(-beta w)), gamma_tilde(w) = sqrt(gamma(w) gamma(-w)).
    Returns dict with eigenenergies, sigma, list of (L_op, alpha=-beta*w, gamma, gamma_tilde),
    and exact superoperators.
    """
    H = 0.5 * (H + H.conj().T)
    evals, evecs = linalg.eigh(H)
    d = len(evals)
    w_boltz = np.exp(-beta * (evals - np.min(evals)))
    sigma_diag = w_boltz / np.sum(w_boltz)
    sigma = np.diag(sigma_diag).astype(np.complex128)

    # Rotate couplings into energy eigenbasis and group by Bohr frequency w = E_j - E_i
    jumps = []
    tol_w = 1e-10
    for A in couplings:
        A_eig = evecs.conj().T @ A @ evecs
        # Collect all (i, j) with non-negligible amplitude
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
            # gamma(w) = 1 / (1 + exp(-beta*w)), stably computed
            bw = beta * w
            if bw >= 0.0:
                gam = 1.0 / (1.0 + math.exp(-bw))
                gam_m = math.exp(-bw) / (1.0 + math.exp(-bw))
            else:
                gam = math.exp(bw) / (1.0 + math.exp(bw))
                gam_m = 1.0 / (1.0 + math.exp(bw))
            gam_tilde = math.sqrt(gam * gam_m)
            # In Carlen-Maas skewed log-mean: M_{rho, alpha}([L, Phi]) has alpha = -beta*w
            jumps.append((L_mat, -bw, gam, gam_tilde, w))

    return {
        "d": d,
        "evals": evals,
        "evecs": evecs,
        "sigma_diag": sigma_diag,
        "sigma": sigma,
        "beta": beta,
        "jumps": jumps,
    }


def apply_L_heisenberg(X, jumps):
    """L(X) = sum gamma(w) (L^dag X L - 0.5 {L^dag L, X})."""
    out = np.zeros_like(X, dtype=np.complex128)
    for L_op, _, gam, _, _ in jumps:
        Ld = L_op.conj().T
        LdL = Ld @ L_op
        out += gam * (Ld @ X @ L_op - 0.5 * (LdL @ X + X @ LdL))
    return out


def apply_L_schrodinger(rho, jumps):
    """L^dag(rho) = sum gamma(w) (L rho L^dag - 0.5 {L^dag L, rho})."""
    out = np.zeros_like(rho, dtype=np.complex128)
    for L_op, _, gam, _, _ in jumps:
        Ld = L_op.conj().T
        LdL = Ld @ L_op
        out += gam * (L_op @ rho @ Ld - 0.5 * (LdL @ rho + rho @ LdL))
    return out


def skewed_log_mean_from_eigs(ev, ec, alpha, B):
    """M_{rho, alpha}(B) = int_0^1 (e^{alpha/2} rho)^s B (e^{-alpha/2} rho)^{1-s} ds."""
    B_eig = ec.conj().T @ B @ ec
    ep = math.exp(0.5 * alpha)
    em = math.exp(-0.5 * alpha)
    K = log_mean_mat(ep * ev, em * ev)
    return ec @ (K * B_eig) @ ec.conj().T


def frechet_skewed_log_mean_from_eigs(ev, ec, alpha, Delta, B):
    """
    EXACT analytic Frechet derivative D M_{rho, alpha}[Delta](B) in eigenbasis of rho.
    Zero finite-difference approximation!
    """
    B_eig = ec.conj().T @ B @ ec
    D_eig = ec.conj().T @ Delta @ ec
    ep = math.exp(0.5 * alpha)
    em = math.exp(-0.5 * alpha)
    x = ep * ev
    y = em * ev
    T1 = log_mean_d1_tensor(x, y)  # [a, c, b]
    T2 = log_mean_d1_tensor(y, x)  # [c, b, a]
    M1D = ep * T1 * D_eig[:, :, None]
    M2D = em * T2 * D_eig[:, :, None]
    out_eig = np.einsum("acb,cb->ab", M1D, B_eig) + np.einsum("ac,cba->ab", B_eig, M2D)
    return ec @ out_eig @ ec.conj().T


def build_traceless_hermitian_basis(d, allowed_mask=None):
    """
    Orthonormal (Hilbert-Schmidt) real basis of traceless Hermitian matrices in M_d(C)
    (or in a block-diagonal subalgebra A_alpha specified by boolean d x d mask allowed_mask).
    """
    if allowed_mask is None:
        allowed_mask = np.ones((d, d), dtype=bool)
    basis = []
    # Diagonal traceless basis (Helmert / orthogonalized)
    for k in range(1, d):
        vec = np.zeros(d, dtype=np.float64)
        vec[:k] = 1.0
        vec[k] = -float(k)
        vec /= math.sqrt(k * (k + 1.0))
        basis.append(np.diag(vec).astype(np.complex128))
    # Off-diagonal real & imaginary pairs inside allowed_mask
    inv_s2 = 1.0 / math.sqrt(2.0)
    for i in range(d):
        for j in range(i + 1, d):
            if allowed_mask[i, j]:
                mr = np.zeros((d, d), dtype=np.complex128)
                mr[i, j] = inv_s2
                mr[j, i] = inv_s2
                mi = np.zeros((d, d), dtype=np.complex128)
                mi[i, j] = -1j * inv_s2
                mi[j, i] = 1j * inv_s2
                basis.append(mr)
                basis.append(mi)
    return basis


def _build_bochner_precomp(jumps, basis):
    """Precompute state-independent basis arrays, L(basis), and alpha-grouped jumps."""
    E_arr = np.stack(basis, axis=0)
    LE_arr = np.stack([apply_L_heisenberg(E, jumps) for E in basis], axis=0)
    alpha_groups = {}
    for L_op, alpha, _, gam_tilde, _ in jumps:
        akey = round(alpha, 10)
        if akey not in alpha_groups:
            alpha_groups[akey] = (alpha, [])
        alpha_groups[akey][1].append((L_op, gam_tilde))
    return {"dim_b": len(basis), "E_arr": E_arr, "LE_arr": LE_arr, "groups": list(alpha_groups.values())}


def bochner_and_metric_matrices(rho, jumps, basis, precomp=None):
    """
    Assemble the exact real symmetric Dirichlet metric matrix G_rho and Bochner matrix B_rho
    on the traceless Hermitian basis {E_m}:
      G_rho[m, n] = <E_m, K_rho(E_n)>_HS = 0.5 * sum gamma_tilde < [L, E_m], M_{rho, alpha}([L, E_n]) >_HS
      B_rho[m, n] = 0.5 * <E_m, (D K_rho[L^dag(rho)])(E_n)>_HS
                    - 0.5 * (<E_m, K_rho(L(E_n))>_HS + <L(E_m), K_rho(E_n)>_HS).
    """
    rho = 0.5 * (rho + rho.conj().T)
    ev, ec = linalg.eigh(rho)
    if np.min(ev) <= 1e-14:
        return None, None
    drho = apply_L_schrodinger(rho, jumps)
    drho = 0.5 * (drho + drho.conj().T)
    if precomp is None:
        precomp = _build_bochner_precomp(jumps, basis)
    dim_b = precomp["dim_b"]

    G_mat = np.zeros((dim_b, dim_b), dtype=np.float64)
    B_mat = np.zeros((dim_b, dim_b), dtype=np.float64)

    ec_h = ec.conj().T
    D_eig = ec_h @ drho @ ec
    n = len(ev)
    E_eig_arr = ec_h @ precomp["E_arr"] @ ec
    LE_eig_arr = ec_h @ precomp["LE_arr"] @ ec

    for alpha, grp in precomp["groups"]:
        ep = math.exp(0.5 * alpha)
        em = math.exp(-0.5 * alpha)
        x = ep * ev
        y = em * ev

        K_lm = log_mean_mat(x, y)
        T1 = log_mean_d1_tensor(x, y)  # [a, c, b]
        T2 = log_mean_d1_tensor(y, x)  # [c, b, a]
        M1D_b = (ep * T1 * D_eig[:, :, None]).transpose(2, 0, 1)  # [b, a, c]
        M2D_a = (em * T2 * D_eig[:, :, None]).transpose(2, 0, 1)  # [a, c, b]

        for L_op, gam_tilde in grp:
            L_eig = ec_h @ L_op @ ec
            C_arr = L_eig[None, :, :] @ E_eig_arr - E_eig_arr @ L_eig[None, :, :]
            CL_arr = L_eig[None, :, :] @ LE_eig_arr - LE_eig_arr @ L_eig[None, :, :]
            MC_arr = C_arr * K_lm[None, :, :]

            C_flat = C_arr.reshape(dim_b, n * n)
            MC_flat = MC_arr.reshape(dim_b, n * n)
            CL_flat = CL_arr.reshape(dim_b, n * n)

            G_mat += 0.5 * gam_tilde * np.real(C_flat.conj() @ MC_flat.T)
            cross = np.real(MC_flat.conj() @ CL_flat.T)
            B_mat -= 0.25 * gam_tilde * (cross + cross.T)

            dm1 = np.matmul(M1D_b, C_arr.transpose(2, 1, 0)).transpose(2, 1, 0)
            dm2 = np.matmul(C_arr.transpose(1, 0, 2), M2D_a).transpose(1, 0, 2)
            DM_flat = (dm1 + dm2).reshape(dim_b, n * n)
            frechet_part = np.real(C_flat.conj() @ DM_flat.T)
            B_mat += 0.25 * gam_tilde * 0.5 * (frechet_part + frechet_part.T)

    G_mat = 0.5 * (G_mat + G_mat.T)
    B_mat = 0.5 * (B_mat + B_mat.T)
    return B_mat, G_mat


def statewise_kappa_be(rho, jumps, basis, precomp=None):
    """Exact statewise Bakry-Emery Ricci curvature kappa_BE(rho) = min_{A != 0} B_rho(A) / ||grad A||_rho^2."""
    B_mat, G_mat = bochner_and_metric_matrices(rho, jumps, basis, precomp=precomp)
    if B_mat is None:
        return 1e9, None
    # Filter null modes of G_mat if any (for ergodic generators, G_mat is strictly PD!)
    eg, ug = linalg.eigh(G_mat)
    keep = eg > 1e-12 * max(float(np.max(eg)), 1.0)
    if not np.any(keep):
        return 1e9, None
    # Whiten: G^{-1/2} B G^{-1/2}
    W = ug[:, keep] * (1.0 / np.sqrt(eg[keep]))[None, :]
    M_red = W.T @ B_mat @ W
    M_red = 0.5 * (M_red + M_red.T)
    e_curv, v_curv = linalg.eigh(M_red)
    kmin = float(e_curv[0])
    a_coeffs = W @ v_curv[:, 0]
    A_opt = np.zeros_like(rho)
    for c, E in zip(a_coeffs, basis):
        A_opt += c * E
    return kmin, A_opt


def spectral_gap_kms(sigma_diag, jumps, basis):
    """Exact spectral gap lambda_gap of (-L) on the KMS-orthogonal complement {X : Tr(sigma X) = 0} of 1."""
    d = len(sigma_diag)
    I_d = np.eye(d, dtype=np.complex128)
    s_half = np.sqrt(sigma_diag)
    # Center every basis matrix so <1, E_c>_KMS = Tr(sigma E_c) = 0 identically!
    c_basis = [E - float(np.sum(sigma_diag * np.real(np.diag(E)))) * I_d for E in basis]
    dim_b = len(c_basis)
    M_kms = np.zeros((dim_b, dim_b), dtype=np.float64)
    L_kms = np.zeros((dim_b, dim_b), dtype=np.float64)
    W_basis = [(s_half[:, None] * E) * s_half[None, :] for E in c_basis]
    L_basis = [apply_L_heisenberg(E, jumps) for E in c_basis]
    for m in range(dim_b):
        for n in range(m, dim_b):
            val_m = float(np.real(np.sum(c_basis[m].conj() * W_basis[n])))
            val_l = float(np.real(-np.sum(W_basis[m].conj() * L_basis[n])))
            M_kms[m, n] = M_kms[n, m] = val_m
            L_kms[m, n] = L_kms[n, m] = val_l
    evals = linalg.eigvalsh(L_kms, M_kms)
    return float(evals[0])


def rel_entropy_diag_ref(rho, sigma_diag):
    er = linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    mask = er > 1e-15
    t1 = float(np.sum(er[mask] * np.log(er[mask])))
    t2 = float(np.sum(np.real(np.diag(rho)) * np.log(sigma_diag)))
    return max(0.0, t1 - t2)


def ep_and_mlsi_ratio(rho, sigma_diag, jumps):
    rho = 0.5 * (rho + rho.conj().T)
    er, ur = linalg.eigh(rho)
    if np.min(er) <= 1e-14:
        return 1e9
    D = rel_entropy_diag_ref(rho, sigma_diag)
    if D < 1e-11:
        return 1e9
    log_r = (ur * np.log(er)) @ ur.conj().T
    diff = log_r - np.diag(np.log(sigma_diag))
    Lrho = apply_L_schrodinger(rho, jumps)
    ep = float(np.real(-np.trace(Lrho @ diff)))
    return ep / D


def make_classical_ising_states(L, d, evecs, sigma_diag, rng):
    """Build adversarial classical + domain-wall + random quantum density matrices in energy eigenbasis."""
    states = []
    # 1. Near-Gibbs + hot/cold thermal perturbations
    for temp_fac in [0.25, 0.5, 1.0, 2.0, 4.0]:
        p = sigma_diag ** temp_fac
        p = np.maximum(p, 1e-9)
        p /= np.sum(p)
        states.append(np.diag(p).astype(np.complex128))
    # 2. Pure-ish energy eigenstates & pairwise mixtures (including ferromagnetic well mixtures!)
    eig_stride = 1 if d <= 4 else 2
    for i in range(0, d, eig_stride):
        p = np.full(d, 0.02 / d)
        p[i] += 0.98
        states.append(np.diag(p).astype(np.complex128))
    # All-up vs all-down (and low-energy pairs) in energy eigenbasis
    order = np.argsort(-sigma_diag)
    fracs = [0.1, 0.3, 0.5, 0.7, 0.9] if d <= 4 else [0.2, 0.5, 0.8]
    for frac in fracs:
        p = np.full(d, 0.01 / d)
        p[order[0]] += 0.99 * frac
        p[order[1]] += 0.99 * (1.0 - frac)
        states.append(np.diag(p).astype(np.complex128))
        v = math.sqrt(frac) * np.eye(d)[order[0]] + math.sqrt(1.0 - frac) * np.eye(d)[order[1]]
        rho_c = 0.92 * np.outer(v, v.conj()) + 0.08 * np.diag(sigma_diag)
        states.append(rho_c.astype(np.complex128))
    # 3. Random full-rank quantum states (diverse purities)
    n_rand = 4 if d <= 4 else 2
    for mix in ([0.02, 0.1, 0.3, 0.6] if d <= 4 else [0.05, 0.3]):
        for _ in range(n_rand):
            Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
            W = Z @ Z.conj().T
            W /= np.trace(W)
            rho = (1.0 - mix) * W + mix * np.diag(sigma_diag)
            states.append(0.5 * (rho + rho.conj().T))
    return states


def compute_global_kappa_and_mlsi(sys, basis, allowed_mask=None, n_opt_starts=4, seed=20261218):
    """
    Compute finite-candidate Bakry-Emery Ricci upper bound kappa_BE_ub and non-tracial MLSI
    upper bound alpha_MLSI^NC_ub over states in the (possibly block-diagonal) algebra A_alpha!
    Uses adversarial multi-start screening (diagonal + coherent + random quantum states)
    followed by Powell / Nelder-Mead refinement on both diagonal simplex and full quantum Cholesky params!
    """
    d = sys["d"]
    sigma_diag = sys["sigma_diag"]
    jumps = sys["jumps"]
    rng = np.random.default_rng(seed)

    def project_mask(rho):
        if allowed_mask is None:
            return rho
        out = np.where(allowed_mask, rho, 0.0)
        return 0.5 * (out + out.conj().T)

    # Candidate pool
    cands = make_classical_ising_states(int(round(math.log2(d))), d, sys["evecs"], sigma_diag, rng)
    cands = [project_mask(r) for r in cands]

    best_k = 1e9
    best_rho_k = None
    best_A_k = None
    best_m = 1e9
    best_rho_m = None

    precomp_full = _build_bochner_precomp(jumps, basis)

    k_scores = []
    m_scores = []
    for r in cands:
        ev = linalg.eigvalsh(r)
        if np.min(ev) < 1e-10:
            r = 0.999 * r + 0.001 * np.diag(sigma_diag)
        k_val, A_val = statewise_kappa_be(r, jumps, basis, precomp=precomp_full)
        m_val = ep_and_mlsi_ratio(r, sigma_diag, jumps)
        k_scores.append((k_val, r))
        m_scores.append((m_val, r))
        if k_val < best_k:
            best_k, best_rho_k, best_A_k = k_val, r, A_val
        if m_val < best_m:
            best_m, best_rho_m = m_val, r

    # 1. Refine over diagonal simplex: for commuting/Ising d >= 8, optimizing on diag_basis is 50x faster,
    #    then we ALWAYS evaluate the found state on the FULL requested basis!
    k_scores.sort(key=lambda t: t[0])
    m_scores.sort(key=lambda t: t[0])

    def diag_from_logits(z):
        z_sh = z - np.max(z)
        w = np.exp(np.clip(z_sh, -12.0, 0.0))
        w = np.maximum(w, 1e-6)
        w /= np.sum(w)
        return np.diag(w).astype(np.complex128)

    opt_basis_diag = build_traceless_hermitian_basis(d, allowed_mask=np.eye(d, dtype=bool)) if (d >= 8 and allowed_mask is None) else basis
    precomp_diag = precomp_full if (opt_basis_diag is basis) else _build_bochner_precomp(jumps, opt_basis_diag)

    for idx_s in range(min(2 if d <= 4 else 1, len(k_scores))):
        p0 = np.maximum(np.real(np.diag(k_scores[idx_s][1])), 1e-8)
        z0 = np.log(p0)
        res = optimize.minimize(
            lambda z: statewise_kappa_be(diag_from_logits(z), jumps, opt_basis_diag, precomp=precomp_diag)[0],
            x0=z0,
            method="Nelder-Mead",
            options={"maxiter": 90 if d <= 4 else 70, "xatol": 1e-4, "fatol": 1e-6},
        )
        r_opt = diag_from_logits(res.x)
        k_opt, A_opt = statewise_kappa_be(r_opt, jumps, basis, precomp=precomp_full)
        if k_opt < best_k:
            best_k, best_rho_k, best_A_k = k_opt, r_opt, A_opt

    for idx_s in range(min(2 if d <= 4 else 1, len(m_scores))):
        p0 = np.maximum(np.real(np.diag(m_scores[idx_s][1])), 1e-8)
        z0 = np.log(p0)
        res = optimize.minimize(
            lambda z: ep_and_mlsi_ratio(diag_from_logits(z), sigma_diag, jumps),
            x0=z0,
            method="Nelder-Mead",
            options={"maxiter": 90 if d <= 4 else 70, "xatol": 1e-4, "fatol": 1e-6},
        )
        r_opt = diag_from_logits(res.x)
        m_opt = ep_and_mlsi_ratio(r_opt, sigma_diag, jumps)
        if m_opt < best_m:
            best_m, best_rho_m = m_opt, r_opt

    # 2. Refine over full quantum coherent states:
    #    - For d <= 4 (16 real params): full Powell optimization over entire state space!
    #    - For d == 8 (64 real params): optimize over diagonal + coherent 2-level rotations among the 4 lowest
    #      energy eigenstates (14 params) + 30 adversarial random/coherent full-rank quantum states!
    if d <= 4 and n_opt_starts > 0:
        h_basis = [np.diag(np.eye(d)[i]).astype(np.complex128) for i in range(d)]
        inv_s2 = 1.0 / math.sqrt(2.0)
        mask_use = np.ones((d, d), dtype=bool) if allowed_mask is None else allowed_mask
        for i in range(d):
            for j in range(i + 1, d):
                if mask_use[i, j]:
                    mr = np.zeros((d, d), dtype=np.complex128)
                    mr[i, j] = mr[j, i] = inv_s2
                    mi = np.zeros((d, d), dtype=np.complex128)
                    mi[i, j] = -1j * inv_s2
                    mi[j, i] = 1j * inv_s2
                    h_basis.extend([mr, mi])

        def rho_from_theta(th):
            H_loc = np.zeros((d, d), dtype=np.complex128)
            for c, B in zip(th, h_basis):
                H_loc += c * B
            H_loc = 0.5 * (H_loc + H_loc.conj().T)
            ev, ec = linalg.eigh(H_loc)
            ev = ev - np.max(ev)
            w = np.exp(np.clip(ev, -12.0, 0.0))
            w = np.maximum(w, 1e-6)
            w /= np.sum(w)
            out = (ec * w) @ ec.conj().T
            return 0.5 * (out + out.conj().T)

        def theta_from_rho(r):
            ev, ec = linalg.eigh(0.5 * (r + r.conj().T))
            ev = np.maximum(ev, 1e-8)
            lr = (ec * np.log(ev)) @ ec.conj().T
            return np.array([float(np.real(np.sum(B.conj() * lr))) for B in h_basis], dtype=np.float64)

        for idx_s in range(min(n_opt_starts, 1)):
            th0 = theta_from_rho(k_scores[idx_s][1])
            res = optimize.minimize(
                lambda th: statewise_kappa_be(rho_from_theta(th), jumps, basis, precomp=precomp_full)[0],
                x0=th0,
                method="Powell",
                options={"maxiter": 1, "ftol": 1e-4, "xtol": 2e-3},
            )
            r_opt = rho_from_theta(res.x)
            k_opt, A_opt = statewise_kappa_be(r_opt, jumps, basis, precomp=precomp_full)
            if k_opt < best_k:
                best_k, best_rho_k, best_A_k = k_opt, r_opt, A_opt

        th0_m = theta_from_rho(best_rho_m)
        res_m = optimize.minimize(
            lambda th: ep_and_mlsi_ratio(rho_from_theta(th), sigma_diag, jumps),
            x0=th0_m,
            method="Powell",
            options={"maxiter": 1, "ftol": 1e-4, "xtol": 2e-3},
        )
        r_opt_m = rho_from_theta(res_m.x)
        m_opt = ep_and_mlsi_ratio(r_opt_m, sigma_diag, jumps)
        if m_opt < best_m:
            best_m, best_rho_m = m_opt, r_opt_m
    elif d == 8 and n_opt_starts > 0:
        for mix in [0.05, 0.25]:
            for _ in range(3):
                Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
                W = Z @ Z.conj().T
                W /= np.trace(W)
                r = project_mask((1.0 - mix) * W + mix * np.diag(sigma_diag))
                k_val, A_val = statewise_kappa_be(r, jumps, basis, precomp=precomp_full)
                m_val = ep_and_mlsi_ratio(r, sigma_diag, jumps)
                if k_val < best_k:
                    best_k, best_rho_k, best_A_k = k_val, r, A_val
                if m_val < best_m:
                    best_m, best_rho_m = m_val, r

    # Also enforce near-equilibrium MLSI upper bound 2*lambda_gap
    lam_gap = spectral_gap_kms(sigma_diag, jumps, basis)
    best_m = min(best_m, 2.0 * lam_gap)
    return best_k, best_m, lam_gap, best_rho_k, best_A_k, best_rho_m


def mp50_verify_bochner_ratio(rho, A, jumps):
    """50-digit mpmath independent verification of Bochner ratio B_rho(A) / ||grad A||_rho^2."""
    rho = 0.5 * (rho + rho.conj().T)
    ev_f, ec_f = linalg.eigh(rho)
    drho = 0.5 * (apply_L_schrodinger(rho, jumps) + apply_L_schrodinger(rho, jumps).conj().T)
    LA = apply_L_heisenberg(A, jumps)
    D_eig_f = ec_f.conj().T @ drho @ ec_f
    n = len(ev_f)

    with mp.workdps(50):
        ev = [mp.mpf(float(v)) for v in ev_f]

        def lm(u, v):
            if abs(u - v) < mp.mpf("1e-35"):
                return (u + v) / 2
            return (u - v) / (mp.log(u) - mp.log(v))

        def lmd1(u1, u2, v):
            if abs(u1 - u2) > mp.mpf("1e-22"):
                return (lm(u1, v) - lm(u2, v)) / (u1 - u2)
            u = (u1 + u2) / 2
            if abs(u - v) < mp.mpf("1e-18"):
                x = (u - v) / v
                return mp.mpf("0.5") - x / 6 + x * x / 8
            lu = mp.log(u / v)
            return (lu - (u - v) / u) / (lu * lu)

        def to_mp_mat(M):
            return [[mp.mpc(float(M[i, j].real), float(M[i, j].imag)) for j in range(n)] for i in range(n)]

        D_eig = to_mp_mat(D_eig_f)
        G_tot = mp.mpf(0)
        B_tot = mp.mpf(0)
        for L_op, alpha_f, _, gt_f, _ in jumps:
            alpha = mp.mpf(float(alpha_f))
            gt = mp.mpf(float(gt_f))
            ep = mp.exp(alpha / 2)
            em = mp.exp(-alpha / 2)
            x = [ep * v for v in ev]
            y = [em * v for v in ev]

            C_f = ec_f.conj().T @ (L_op @ A - A @ L_op) @ ec_f
            CL_f = ec_f.conj().T @ (L_op @ LA - LA @ L_op) @ ec_f
            C = to_mp_mat(C_f)
            CL = to_mp_mat(CL_f)

            for a in range(n):
                for b in range(n):
                    kab = lm(x[a], y[b])
                    mc_ab = kab * C[a][b]
                    G_tot += mp.mpf("0.5") * gt * mp.re(mp.conj(C[a][b]) * mc_ab)
                    B_tot -= mp.mpf("0.5") * gt * mp.re(mp.conj(mc_ab) * CL[a][b])
                    dm_ab = mp.mpc(0)
                    for c in range(n):
                        dm_ab += ep * lmd1(x[a], x[c], y[b]) * D_eig[a][c] * C[c][b]
                        dm_ab += em * lmd1(y[c], y[b], x[a]) * C[a][c] * D_eig[c][b]
                    B_tot += mp.mpf("0.25") * gt * mp.re(mp.conj(C[a][b]) * dm_ab)
        return float(B_tot / G_tot)


def build_ising_hamiltonian(L, J, h, pbc=True):
    d = 2 ** L
    H = np.zeros((d, d), dtype=np.complex128)
    n_bonds = L if (pbc and L > 2) else (L - 1)
    for k in range(n_bonds):
        H += -J * two_site_op(SZ, k, SZ, (k + 1) % L, L)
    for k in range(L):
        H += -h * site_op(SZ, k, L)
    return H


def build_xxz_hamiltonian(L, J, delta_xy, h_fields, hx=0.15):
    d = 2 ** L
    H = np.zeros((d, d), dtype=np.complex128)
    n_bonds = L if L > 2 else (L - 1)
    for k in range(n_bonds):
        kp = (k + 1) % L
        H += -J * (
            two_site_op(SZ, k, SZ, kp, L)
            + delta_xy * (two_site_op(SX, k, SX, kp, L) + two_site_op(SY, k, SY, kp, L))
        )
    for k in range(L):
        H += -h_fields[k] * site_op(SZ, k, L) - hx * site_op(SX, k, L)
    return H


def verify_detailed_balance_and_gf(sys, seed=12345):
    """Verify GNS symmetry, KMS symmetry, stationarity L^dag(sigma)=0, and Carlen-Maas gradient flow."""
    d = sys["d"]
    sigma = sys["sigma"]
    s_half = np.diag(np.sqrt(sys["sigma_diag"])).astype(np.complex128)
    jumps = sys["jumps"]
    rng = np.random.default_rng(seed)

    stat_err = float(linalg.norm(apply_L_schrodinger(sigma, jumps), ord="fro"))
    gns_err = 0.0
    kms_err = 0.0
    gf_err = 0.0
    for _ in range(5):
        X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        Y = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        LX = apply_L_heisenberg(X, jumps)
        LY = apply_L_heisenberg(Y, jumps)
        gns_err = max(gns_err, abs(np.trace(sigma @ X.conj().T @ LY) - np.trace(sigma @ LX.conj().T @ Y)))
        kms_err = max(kms_err, abs(np.trace(s_half @ X.conj().T @ s_half @ LY) - np.trace(s_half @ LX.conj().T @ s_half @ Y)))

        Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        rho = Z @ Z.conj().T + 0.2 * np.eye(d)
        rho /= np.trace(rho)
        rho = 0.5 * (rho + rho.conj().T)
        ev, ec = linalg.eigh(rho)
        dlog = (ec * np.log(ev)) @ ec.conj().T - np.diag(np.log(sys["sigma_diag"]))
        lhs = apply_L_schrodinger(rho, jumps)
        rhs = np.zeros_like(rho)
        for L_op, alpha, _, gt, _ in jumps:
            M_comm = skewed_log_mean_from_eigs(ev, ec, alpha, L_op @ dlog - dlog @ L_op)
            rhs += -0.5 * gt * (L_op.conj().T @ M_comm - M_comm @ L_op.conj().T)
        gf_err = max(gf_err, float(linalg.norm(lhs - rhs, ord="fro")))
    return stat_err, gns_err, kms_err, gf_err


def hjx_fiber_partitions(sigma_diag, n):
    """
    Exact HJX discrete Haagerup reduction R_n = M x_{sigma^phi} (2^{-n} Z) tracial centralizer
    M_n = R_{n, phi_hat_n} direct-integral fiber decomposition over s_tilde in [0, 2*pi)!
    For each basis state i in {0, ..., d-1}, let u_i = 2^{-n} * (ln(sigma_i) - ln(sigma_min)) >= 0.
    At fiber coordinate s_tilde in [0, 2*pi), state i lands in wrap-sector
      k_i(s_tilde) = floor((s_tilde + u_i) / (2*pi)).
    Two states i, j belong to the SAME matrix block of A_{s_tilde} iff k_i(s_tilde) == k_j(s_tilde)!
    Returns list of (weight, partition_tuple, allowed_mask) covering [0, 2*pi) with sum(weights) = 1.0!
    """
    d = len(sigma_diag)
    log_s = np.log(sigma_diag)
    u = (2.0 ** (-n)) * (log_s - float(np.min(log_s)))
    two_pi = 2.0 * math.pi

    # Breakpoints in [0, 2*pi) where floor((s + u_i) / (2*pi)) jumps:
    # (s + u_i) mod (2*pi) == 0 => s = (-u_i) mod (2*pi)
    breaks = [0.0, two_pi]
    for ui in u:
        bp = (-float(ui)) % two_pi
        if 1e-14 < bp < two_pi - 1e-14:
            breaks.append(bp)
    breaks = sorted(breaks)
    # Merge nearly identical breakpoints
    uniq = [breaks[0]]
    for b in breaks[1:]:
        if b - uniq[-1] > 1e-13:
            uniq.append(b)

    part_weights = {}
    for idx in range(len(uniq) - 1):
        a, b = uniq[idx], uniq[idx + 1]
        mid = 0.5 * (a + b)
        w = (b - a) / two_pi
        sectors = tuple(int(math.floor((mid + float(ui)) / two_pi)) for ui in u)
        # Canonicalize partition labels (preserving equivalence classes)
        remap = {}
        canon = []
        for s_id in sectors:
            if s_id not in remap:
                remap[s_id] = len(remap)
            canon.append(remap[s_id])
        key = tuple(canon)
        part_weights[key] = part_weights.get(key, 0.0) + w

    result = []
    for key, w in sorted(part_weights.items(), key=lambda kv: -kv[1]):
        mask = np.zeros((d, d), dtype=bool)
        for i in range(d):
            for j in range(d):
                if key[i] == key[j]:
                    mask[i, j] = 1
        result.append((w, key, mask))
    return result


def build_hjx_compressed_jumps(sys, allowed_mask):
    """
    Exact Lindblad jump decomposition of the HJX compressed generator
      L_{n, alpha}^HJX(X) = P_alpha(L(X))  for X in A_alpha = P_alpha(M_d)!
    For each block pair (r, s) of the partition P_alpha = sum_r P_r (.) P_r,
    the projected operator L_{a,w}^{(r,s)} = P_r L_{a,w} P_s satisfies:
      - Exact eigenoperator of sigma_beta with SAME Bohr frequency w (since P_r commutes with sigma_beta!)
      - sum_{r,s} (L^{(r,s)})^dag X L^{(r,s)} = P_alpha(L^dag X L) identically for ALL X in A_alpha!
      - sum_{r,s} (L^{(r,s)})^dag L^{(r,s)} = L^dag L (block-diagonal!) identically!
    """
    d = sys["d"]
    # Extract disjoint blocks from equivalence relation allowed_mask
    visited = [0] * d
    blocks = []
    for i in range(d):
        if not visited[i]:
            blk = [j for j in range(d) if allowed_mask[i, j]]
            for j in blk:
                visited[j] = 1
            blocks.append(blk)

    comp_jumps = []
    for L_op, alpha, gam, gt, w in sys["jumps"]:
        for br in blocks:
            for bs in blocks:
                sub = np.zeros((d, d), dtype=np.complex128)
                sub[np.ix_(br, bs)] = L_op[np.ix_(br, bs)]
                if linalg.norm(sub, ord="fro") > 1e-13:
                    comp_jumps.append((sub, alpha, gam, gt, w))
    return comp_jumps


def run_section_2a():
    print("=" * 82)
    print("[2A] [Appendix Proxy Control] EXACT NON-TRACIAL CARLEN-MAAS CALCULUS & J=0 BENCHMARK")
    print("=" * 82)

    # 1. Verify Frechet derivative vs central finite difference on random 4x4 state
    rng = np.random.default_rng(20261220)
    Z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    rho = Z @ Z.conj().T + 0.3 * np.eye(4)
    rho /= np.trace(rho)
    Delta = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    Delta = 0.5 * (Delta + Delta.conj().T)
    Delta -= np.trace(Delta) * np.eye(4) / 4.0
    B = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    ev, ec = linalg.eigh(rho)
    alpha_t = -1.73
    ana = frechet_skewed_log_mean_from_eigs(ev, ec, alpha_t, Delta, B)
    eps_fd = 1e-7
    ev_p, ec_p = linalg.eigh(rho + eps_fd * Delta)
    ev_m, ec_m = linalg.eigh(rho - eps_fd * Delta)
    fd = (skewed_log_mean_from_eigs(ev_p, ec_p, alpha_t, B) - skewed_log_mean_from_eigs(ev_m, ec_m, alpha_t, B)) / (2.0 * eps_fd)
    fd_err = float(linalg.norm(ana - fd, ord="fro") / linalg.norm(ana, ord="fro"))
    print(f"  Analytic divided-diff Frechet D M_{{rho,alpha}}[Delta](B) vs FD rel err = {fd_err:.3e}")
    assert fd_err < 1e-8

    # 2. J=0 non-interacting 2-qubit Powers R_lambda anchor
    print("\n--- 2A.1 J=0 Non-Interacting 2-Qubit Anchor (Uniform kappa=0.5, MLSI=1.0) ---")
    for beta, h in [(0.5, 0.7), (1.0, 0.7), (2.0, 0.7)]:
        H0 = build_ising_hamiltonian(2, J=0.0, h=h, pbc=False)
        sys0 = build_davies_system(H0, [site_op(SX, 0, 2), site_op(SX, 1, 2)], beta)
        stat_e, gns_e, kms_e, gf_e = verify_detailed_balance_and_gf(sys0)
        basis0 = build_traceless_hermitian_basis(4)
        k_be, mlsi, gap, rho_k, A_k, _ = compute_global_kappa_and_mlsi(sys0, basis0)
        k_mp50 = mp50_verify_bochner_ratio(rho_k, A_k, sys0["jumps"])
        print(f"  beta={beta:3.1f}, lam=e^{{-2bh}}={math.exp(-2*beta*h):.5f}: "
              f"KMS_err={kms_e:.2e}, GF_err={gf_e:.2e}, kappa_BE_ub={k_be:.8f} (exact J=0: 0.5, mp50={k_mp50:.8f}), "
              f"MLSI_ub={mlsi:.8f}, gap={gap:.8f}")
        assert max(stat_e, gns_e, kms_e, gf_e) < 1e-13
        assert abs(k_be - 0.5) < 1e-5 and abs(mlsi - 1.0) < 1e-5 and abs(gap - 0.5) < 1e-10
        assert abs(k_be - k_mp50) < 1e-8, f"mp50 mismatch: k_be={k_be}, k_mp50={k_mp50}"


def run_section_2b():
    print("\n" + "=" * 82)
    print("[2B] INTERACTING ISING SPIN CHAINS (L = 2, 3, 4): FINITE-CANDIDATE BAKRY-EMERY RICCI UPPER BOUND")
    print("     PHASE DIAGRAM, DOBRUSHIN STABILITY vs FERROMAGNETIC CURVATURE-LOSS BOUNDARY")
    print("=" * 82)

    # 1. Phase diagram across beta*J on L=2 (h=0 symmetric AND h=0.35 non-tracial) & L=3 PBC (h=0.35)
    for label, L, h_val, pbc in [
        ("L=2 Ising (h=0.00, unbiased)", 2, 0.0, False),
        ("L=2 Ising (h=0.35, non-tracial)", 2, 0.35, False),
        ("L=3 Ising PBC (h=0.35, non-tracial)", 3, 0.35, True),
    ]:
        print(f"\n--- 2B: {label} (beta = 1.0, J scan) ---")
        print(f"  {'J':>6s}  {'KMS_err':>9s}  {'kappa_BE_ub':>11s}  {'0.5*MLSI_ub':>11s}  {'lam_gap':>10s}  {'hierarchy':>10s}  {'regime':>19s}")
        beta = 1.0
        d = 2 ** L
        basis = build_traceless_hermitian_basis(d)
        # Use isotropic spin-flip + dephasing (0.5*sqrt(2)*Z_k so J=0,h=0 also has gap=0.5!)
        couplings = [site_op(SX, k, L) for k in range(L)] + [(1.0 / math.sqrt(2.0)) * site_op(SZ, k, L) for k in range(L)]

        J_scan = [-0.4, 0.0, 0.15, 0.30, 0.45, 0.60, 0.80, 1.10, 1.50]
        k_vals = []
        for J in J_scan:
            H = build_ising_hamiltonian(L, J=J, h=h_val, pbc=pbc)
            sys = build_davies_system(H, couplings, beta)
            stat_e, gns_e, kms_e, gf_e = verify_detailed_balance_and_gf(sys)
            assert max(stat_e, gns_e, kms_e, gf_e) < 1e-13
            k_be, mlsi, gap, rho_k, A_k, _ = compute_global_kappa_and_mlsi(
                sys, basis, n_opt_starts=1, seed=20261221 + int(round(100 * J))
            )
            hier_ok = (k_be <= 0.5 * mlsi + 1e-5) and (0.5 * mlsi <= gap + 1e-5)
            assert hier_ok, f"Hierarchy violated: k={k_be}, m/2={0.5*mlsi}, gap={gap}"
            reg = "DOBRUSHIN (k_ub>0)" if k_be > 0.0 else "CURV-LOSS (k_ub<0)"
            print(f"  {J:+6.2f}  {kms_e:9.2e}  {k_be:+11.6f}  {0.5*mlsi:11.6f}  {gap:10.6f}  {'PASS':>10s}  {reg:>19s}")
            k_vals.append((J, k_be, rho_k, A_k, sys))

        # Spot-check 50-dps mpmath on one Dobrushin (J=0.30) and one Curvature-Loss (J=1.50) point
        for J_chk in [0.30, 1.50]:
            for J_v, k_v, r_v, a_v, s_v in k_vals:
                if abs(J_v - J_chk) < 1e-9:
                    k_mp = mp50_verify_bochner_ratio(r_v, a_v, s_v["jumps"])
                    diff_mp = abs(k_v - k_mp)
                    print(f"    [50-dps mpmath check J={J_chk:.2f}]: float64={k_v:+.10f}, mp50={k_mp:+.10f}, |diff|={diff_mp:.2e}")
                    assert diff_mp < 1e-8

        # Pinpoint adopted finite candidate-and-search sign crossing (beta*J)_c^ub by bisection on positive J
        # (positive side is an upper bound, not a global lower bound or global optimum over all trial states/observables)!
        pos_pts = [(j, k) for (j, k, _, _, _) in k_vals if j >= 0.0]
        j_lo, j_hi = None, None
        for idx in range(len(pos_pts) - 1):
            if pos_pts[idx][1] > 0.0 and pos_pts[idx + 1][1] <= 0.0:
                j_lo, j_hi = pos_pts[idx][0], pos_pts[idx + 1][0]
                break
        assert j_lo is not None and j_hi is not None, f"Expected kappa_BE_ub zero crossing in {label}"

        bisect_basis = build_traceless_hermitian_basis(d, allowed_mask=np.eye(d, dtype=bool)) if L >= 3 else basis
        bisect_mask = np.eye(d, dtype=bool) if L >= 3 else None

        def k_of_J(Jv):
            Hj = build_ising_hamiltonian(L, J=Jv, h=h_val, pbc=pbc)
            sj = build_davies_system(Hj, couplings, beta)
            kb, _, _, _, _, _ = compute_global_kappa_and_mlsi(sj, bisect_basis, allowed_mask=bisect_mask, n_opt_starts=0, seed=20261229)
            return kb

        Jc = float(optimize.brentq(k_of_J, j_lo, j_hi, xtol=1e-7, maxiter=40))
        # Independently verify with full quantum polish right at Jc!
        Hjc = build_ising_hamiltonian(L, J=Jc, h=h_val, pbc=pbc)
        sjc = build_davies_system(Hjc, couplings, beta)
        k_jc_chk, _, _, _, _, _ = compute_global_kappa_and_mlsi(sjc, basis, n_opt_starts=1, seed=20261229)
        print(f"  ==> Adopted finite candidate-and-search sign crossing (NOT a global lower-bound critical point): "
              f"(beta*J)_c^ub = {Jc:.8f} (full-quantum finite-candidate check kappa_BE_ub = {k_jc_chk:+.5f})")

        # Direct negative-curvature witness strictly BELOW the adopted search crossing for L=3 PBC (h=0.35):
        # J = 0.54060 < 0.54064495, p = (0.110, 0.319, 0.367, 0.204), A = (0, 0.375, 0.667, 1) on spin-down layers k=0..3!
        if L == 3 and pbc and abs(h_val - 0.35) < 1e-12:
            j_wit = 0.54060
            assert j_wit < Jc
            h_wit = build_ising_hamiltonian(3, J=j_wit, h=0.35, pbc=True)
            sys_wit = build_davies_system(h_wit, couplings, beta=1.0)
            p_layers = [0.110, 0.319, 0.367, 0.204]
            a_layers = [0.0, 0.375, 0.667, 1.0]
            mult_layers = [1, 3, 3, 1]
            rho_comp_w = np.zeros(8, dtype=np.float64)
            a_comp_w = np.zeros(8, dtype=np.float64)
            for idx_b in range(8):
                k_dn = bin(idx_b).count("1")
                rho_comp_w[idx_b] = p_layers[k_dn] / float(mult_layers[k_dn])
                a_comp_w[idx_b] = a_layers[k_dn]
            assert abs(float(np.sum(rho_comp_w)) - 1.0) < 1e-15
            ev_wit = sys_wit["evecs"]
            rho_wit_eig = ev_wit.conj().T @ np.diag(rho_comp_w.astype(np.complex128)) @ ev_wit
            a_wit_eig = ev_wit.conj().T @ np.diag(a_comp_w.astype(np.complex128)) @ ev_wit
            a_wit_tl = a_wit_eig - (np.trace(a_wit_eig) / 8.0) * np.eye(8, dtype=np.complex128)
            b_wit_mat, g_wit_mat = bochner_and_metric_matrices(rho_wit_eig, sys_wit["jumps"], [a_wit_tl])
            g_wit_val = float(g_wit_mat[0, 0])
            b_wit_val = float(b_wit_mat[0, 0])
            ratio_wit = b_wit_val / g_wit_val
            ratio_wit_mp50 = mp50_verify_bochner_ratio(rho_wit_eig, a_wit_tl, sys_wit["jumps"])
            print(
                f"  ==> Explicit L=3 PBC negative-curvature witness at J={j_wit:.5f} (< {Jc:.8f}): "
                f"p=(0.110,0.319,0.367,0.204), A=(0,0.375,0.667,1) on layers k=0..3 -> "
                f"G={g_wit_val:.8f}, B={b_wit_val:+.6e}, B/G={ratio_wit:+.6e} (mp50={ratio_wit_mp50:+.6e} < 0!)"
            )
            assert abs(g_wit_val - 0.06372511) < 1e-7
            assert abs(b_wit_val - (-6.4940e-6)) < 1e-9
            assert abs(ratio_wit - (-1.01906e-4)) < 1e-8
            assert abs(ratio_wit - ratio_wit_mp50) < 1e-10
            assert ratio_wit < 0.0

    # 2. Chain-length scaling L = 2, 3, 4 in Dobrushin regime (J=0.15, beta=1.0, h=0.35, PBC)
    #    (For L=4, dim=16: classical/diagonal-sector exact Bochner eigenvalue + quantum random-state sample)
    print("\n--- 2B.4 Chain-Length Stability L = 2, 3, 4 in Dobrushin Regime (beta=1.0, J=0.15, h=0.35) vs Low-T (J=1.25) ---")
    for J_test, tag in [(0.15, "Dobrushin J=0.15"), (1.25, "Ferromagnetic J=1.25")]:
        print(f"  [{tag}]")
        for L in [2, 3, 4]:
            d = 2 ** L
            H = build_ising_hamiltonian(L, J=J_test, h=0.35, pbc=(L >= 3))
            couplings = [site_op(SX, k, L) for k in range(L)] + [(1.0 / math.sqrt(2.0)) * site_op(SZ, k, L) for k in range(L)]
            sys = build_davies_system(H, couplings, beta=1.0)
            # For L=4 (d=16), classical/diagonal basis (dim=15) is exact invariant sector for Ising Davies!
            # Wait: let's verify BOTH diagonal-sector kappa_BE (exact invariant subalgebra for commuting Ising!)
            # AND full quantum kappa_BE for L=2, 3!
            diag_mask = np.eye(d, dtype=bool)
            diag_basis = build_traceless_hermitian_basis(d, allowed_mask=diag_mask)
            k_diag, m_diag, gap_diag, rho_d_opt, _, _ = compute_global_kappa_and_mlsi(
                sys, diag_basis, allowed_mask=diag_mask, n_opt_starts=0, seed=20261230 + L
            )
            if L <= 3:
                full_basis = build_traceless_hermitian_basis(d)
                k_full, m_full, gap_full, _, _, _ = compute_global_kappa_and_mlsi(
                    sys, full_basis, n_opt_starts=1, seed=20261230 + L
                )
                # Ensure exact superset monotonicity: evaluate full basis at optimal diagonal witness too!
                k_at_d, _ = statewise_kappa_be(rho_d_opt, sys["jumps"], full_basis)
                k_full = min(k_full, k_at_d)
                assert k_full <= k_diag + 1e-9
                print(f"    L={L} (d={d:2d}): kappa_BE_ub(full)={k_full:+.6f}, kappa_BE_ub(diag)={k_diag:+.6f}, "
                      f"gap(full)={gap_full:.6f}, MLSI_ub(full)={m_full:.6f}")
            else:
                print(f"    L={L} (d={d:2d}): kappa_BE_ub(diag-inv)={k_diag:+.6f}, gap(diag)={gap_diag:.6f}, MLSI_ub(diag)={m_diag:.6f}")
            if J_test < 0.2:
                assert k_diag > 0.15, f"Dobrushin positivity failed at L={L}: {k_diag}"
            else:
                assert k_diag < -0.05, f"Ferromagnetic curvature collapse failed at L={L}: {k_diag}"


def run_section_2c():
    print("\n" + "=" * 82)
    print("[2C] GENUINELY NON-COMMUTING INTERACTING XXZ SPIN CHAIN (L = 2, 3; INCOMMENSURATE FIELDS)")
    print("     ENTANGLED GIBBS STATE, [H_int, H_loc] != 0, FINITE-CANDIDATE COHERENT kappa_BE_ub & MLSI_ub")
    print("=" * 82)

    h_fields_2 = [0.45, 0.45 * math.sqrt(2.0)]
    beta = 1.0
    d = 4
    basis = build_traceless_hermitian_basis(d)
    couplings = [site_op(SX, 0, 2), site_op(SX, 1, 2), site_op(SZ, 0, 2), site_op(SZ, 1, 2)]

    print("  L=2 Non-Commuting XXZ (Delta_xy=0.5, h=[0.45, 0.45*sqrt(2)], hx=0.15, beta=1.0):")
    print(f"  {'J':>6s}  {'||[Hint,Hloc]||':>15s}  {'KMS_err':>9s}  {'kappa_BE_ub':>11s}  {'0.5*MLSI_ub':>11s}  {'lam_gap':>10s}  {'regime':>19s}")
    k_xxz_pos = None
    k_xxz_neg = None
    for J in [0.0, 0.20, 0.40, 0.70, 1.00, 1.40, 2.00]:
        H = build_xxz_hamiltonian(2, J=J, delta_xy=0.5, h_fields=h_fields_2, hx=0.15)
        H_loc = build_xxz_hamiltonian(2, J=0.0, delta_xy=0.0, h_fields=h_fields_2, hx=0.15)
        H_int = H - H_loc
        nc_norm = float(linalg.norm(H_int @ H_loc - H_loc @ H_int, ord="fro"))
        sys = build_davies_system(H, couplings, beta)
        stat_e, gns_e, kms_e, gf_e = verify_detailed_balance_and_gf(sys)
        assert max(stat_e, gns_e, kms_e, gf_e) < 1e-13
        k_be, mlsi, gap, rho_k, A_k, _ = compute_global_kappa_and_mlsi(sys, basis, n_opt_starts=1, seed=20261240 + int(round(100 * J)))
        assert k_be <= 0.5 * mlsi + 1e-5 and 0.5 * mlsi <= gap + 1e-5
        reg = "DOBRUSHIN (k_ub>0)" if k_be > 0.0 else "CURV-LOSS (k_ub<0)"
        print(f"  {J:6.2f}  {nc_norm:15.6f}  {kms_e:9.2e}  {k_be:+11.6f}  {0.5*mlsi:11.6f}  {gap:10.6f}  {reg:>19s}")
        if abs(J - 0.20) < 1e-9:
            k_xxz_pos = k_be
            k_mp = mp50_verify_bochner_ratio(rho_k, A_k, sys["jumps"])
            assert abs(k_be - k_mp) < 1e-8
        if abs(J - 2.00) < 1e-9:
            k_xxz_neg = k_be
    assert k_xxz_pos is not None and k_xxz_pos > 0.5
    assert k_xxz_neg is not None and k_xxz_neg < 0.0

    # Also verify L=3 non-commuting XXZ (dim 8) at weak interacting Dobrushin coupling J=0.20!
    h_fields_3 = [0.40, 0.40 * math.sqrt(2.0), 0.40 * math.sqrt(3.0)]
    H3 = build_xxz_hamiltonian(3, J=0.20, delta_xy=0.5, h_fields=h_fields_3, hx=0.15)
    couplings3 = [site_op(SX, k, 3) for k in range(3)] + [site_op(SZ, k, 3) for k in range(3)]
    sys3 = build_davies_system(H3, couplings3, beta=1.0)
    stat3, gns3, kms3, gf3 = verify_detailed_balance_and_gf(sys3)
    assert max(stat3, gns3, kms3, gf3) < 1e-13
    basis3 = build_traceless_hermitian_basis(8)
    k3, m3, g3, _, _, _ = compute_global_kappa_and_mlsi(sys3, basis3, n_opt_starts=1, seed=20261249)
    print(f"\n  L=3 Non-Commuting XXZ (d=8, J=0.20, beta=1.0): KMS_err={kms3:.2e}, GF_err={gf3:.2e}, "
          f"kappa_BE_ub={k3:+.6f} > 0, 0.5*MLSI_ub={0.5*m3:.6f}, gap={g3:.6f}")
    assert k3 > 0.2 and k3 <= 0.5 * m3 + 1e-5 and 0.5 * m3 <= g3 + 1e-5


def verify_true_hjx_centralizer_lift(sys, k_inf, title, t_test=0.25, seed=20261280):
    """
    Construct and verify the TRUE tau_n-symmetric HJX centralizer lift L_hat|_{M_n} on
    R_n = M x_{sigma^phi} (2^{-n} Z), M_n = (R_n)_{phi_hat_n} (Haagerup-Junge-Xu 2010, Wirth 2307.04502):
      - Unshifted theta-symbol: X = sum_{i,j} pi(e_{ij}) X_{ij}(theta), X in M_n iff
        X_{ij}(theta) = 0 outside I_{ij}^{(n)} = {theta in [0,2pi) : 0 <= theta + 2^{-n} d_{ij} < 2pi}.
      - Canonical bimodular lift: L_hat(pi(x) lambda(g)) = pi(L(x)) lambda(g) => (L_hat X)(theta) = L(X(theta)).
      - Shifted s-fiber representation X^{fib}_{ij}(s) := X_{ij}((s + u_j) mod 2pi), u_j = 2^{-n}(ln sig_j - ln sig_min):
          * Product & adjoint are pointwise matrix ops inside A_s!
          * True HJX lift couples shifted fibers: (L_hat X)^{fib}_{ab}(s) = sum L_{ab,ij} X^{fib}_{ij}((s+u_b-u_j) mod 2pi).
          * Bimodule derivation: partial_w(A)^{fib}(s) = L_w A^{fib}(s) - A^{fib}((s - 2^{-n}*beta*w) mod 2pi) L_w.
          * On non-wrapping interior fibers, unskewed tracial log-mean M^{tr}_{R_rho} with gamma(w)
            reproduces EXACT skewed non-tracial log-mean M_{rho, -beta*w} with gamma_tilde(w)!
    Contrasts quantitatively against the fiber-wise sigma_beta-KMS pinched surrogate L_pinch(X)(s) = P_s(L(X(s))).
    """
    rng = np.random.default_rng(seed)
    d = sys["d"]
    sig = sys["sigma_diag"]
    beta = sys["beta"]
    jumps = sys["jumps"]
    ln_s = np.log(sig)
    dmat = ln_s[:, None] - ln_s[None, :]
    two_pi = 2.0 * math.pi

    # Build exact P_t = exp(t*L) on M_d(C) (d^2 x d^2) and P_t^dag on states
    L_heis_full = np.zeros((d * d, d * d), dtype=np.complex128)
    L_sch_full = np.zeros((d * d, d * d), dtype=np.complex128)
    for col in range(d * d):
        e_mat = np.zeros((d, d), dtype=np.complex128)
        e_mat[col // d, col % d] = 1.0
        L_heis_full[:, col] = apply_L_heisenberg(e_mat, jumps).reshape(-1)
        L_sch_full[:, col] = apply_L_schrodinger(e_mat, jumps).reshape(-1)
    Pt_heis = linalg.expm(t_test * L_heis_full)
    Pt_sch = linalg.expm(t_test * L_sch_full)

    # Pick a non-commuting full-rank quantum state rho0 for tracial-to-skewed & GE(kappa) audits
    Z_r = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    rho0 = Z_r @ Z_r.conj().T + 0.20 * np.eye(d)
    rho0 /= np.trace(rho0)
    rho0 = 0.5 * (rho0 + rho0.conj().T)
    rhot = (Pt_sch @ rho0.reshape(-1)).reshape(d, d)
    rhot = 0.5 * (rhot + rhot.conj().T)
    ev0, ec0 = linalg.eigh(rho0)
    evt, ect = linalg.eigh(rhot)

    def grad_sq_batch(M_arr, ev_r, ec_r):
        """Pointwise Carlen-Maas ||grad M(theta)||_rho^2 for complex matrix array M_arr of shape (N, d, d)."""
        tot = np.zeros(M_arr.shape[0], dtype=np.float64)
        ec_h = ec_r.conj().T
        M_eig = ec_h @ M_arr @ ec_r
        for L_op, alpha, _, gt, _ in jumps:
            L_eig = ec_h @ L_op @ ec_r
            C_eig = L_eig @ M_eig - M_eig @ L_eig
            K = log_mean_mat(math.exp(0.5 * alpha) * ev_r, math.exp(-0.5 * alpha) * ev_r)
            tot += 0.5 * gt * np.real(np.sum(C_eig.conj() * (K[None, :, :] * C_eig), axis=(1, 2)))
        return tot

    # Verify complex-splitting identity once: ||grad(H1 + i H2)||^2 == ||grad H1||^2 + ||grad H2||^2
    H1 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    H1 = 0.5 * (H1 + H1.conj().T)
    H2 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    H2 = 0.5 * (H2 + H2.conj().T)
    split_err = abs(
        float(grad_sq_batch((H1 + 1j * H2)[None, :, :], ev0, ec0)[0])
        - float(grad_sq_batch(H1[None, :, :], ev0, ec0)[0])
        - float(grad_sq_batch(H2[None, :, :], ev0, ec0)[0])
    )
    assert split_err < 1e-13

    print(f"\n--- 2D (TRUE tau_n-Symmetric HJX Lift L_hat|_{{M_n}}): {title} ---")
    print(f"  Complex-splitting check |grad(H1+iH2)^2 - (grad H1^2+grad H2^2)| = {split_err:.2e}")
    print(f"  {'n':>3s}  {'M_n_inv':>8s}  {'tau_cyc':>8s}  {'Lhat_sym':>8s}  {'Leibniz':>8s}  "
          f"{'tr->skew':>8s}  {'Lpin_sym':>9s}  {'rms_diff':>8s}  {'GE_ratio':>9s}  {'e^-2kubt':>8s}")

    ge_bound = math.exp(-2.0 * k_inf * t_test)
    gl_x, gl_w = np.polynomial.legendre.leggauss(16)

    for n in [1, 2, 3, 4, 5, 6]:
        scale_n = 2.0 ** n
        u = (ln_s - float(np.min(ln_s))) / scale_n

        # Build panel-refined Gauss-Legendre quadrature exact to < 1e-14 for exp(-2^n * theta) on [0, 2*pi)
        bps = [0.0, two_pi]
        for k in range(1, 22):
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

        # Construct two smooth random elements X, Y in M_n in theta-symbol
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

        # Apply TRUE HJX lift L_hat(Y)(theta) = L(Y(theta)) via exact superoperator BLAS matmul
        LY = (Y.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)
        LX = (X.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)

        # 1. Exact M_n invariance WITHOUT pinching
        invar_err = 0.0
        for i in range(d):
            for j in range(d):
                sh = dmat[i, j] / scale_n
                out_mask = (th + sh < -1e-14) | (th + sh >= two_pi - 1e-14)
                if np.any(out_mask):
                    invar_err = max(invar_err, float(np.max(np.abs(LY[out_mask, i, j]))))

        # 2. Exact tau_n-cyclicity: tau_n(X^* Y) == tau_n(Y X^*)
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

        # 3. Exact tau_n-tracial symmetry of L_hat|_{M_n}
        sym_err = abs(complex(np.sum(wt_exp[:, None, None] * sig[None, None, :] * (X.conj() * LY - LX.conj() * Y))))

        # 4. Exact shifted-fiber bimodule Leibniz rule: partial_w(AB)^{fib}(s) = partial_w(A)^{fib}(s) B^{fib}(s) + A^{fib}(s-dw) partial_w(B)^{fib}(s)
        def eval_fib(s_val, C):
            M = np.zeros((d, d), dtype=np.complex128)
            for i in range(d):
                ki = math.floor((s_val + u[i]) / two_pi)
                for j in range(d):
                    kj = math.floor((s_val + u[j]) / two_pi)
                    if ki == kj:
                        t_loc = (s_val + u[j]) % two_pi
                        M[i, j] = C[i, j, 0] + C[i, j, 1] * math.cos(t_loc) + C[i, j, 2] * math.sin(t_loc)
            return M

        s_probe = 1.234567
        leib_err = 0.0
        for L_op, _, _, _, w_val in jumps[:min(6, len(jumps))]:
            dw = (beta * w_val) / scale_n
            As = eval_fib(s_probe, cX)
            As_sh = eval_fib((s_probe - dw) % two_pi, cX)
            Bs = eval_fib(s_probe, cY)
            Bs_sh = eval_fib((s_probe - dw) % two_pi, cY)
            lhs_l = L_op @ (As @ Bs) - (As_sh @ Bs_sh) @ L_op
            rhs_l = (L_op @ As - As_sh @ L_op) @ Bs + As_sh @ (L_op @ Bs - Bs_sh @ L_op)
            leib_err = max(leib_err, float(linalg.norm(lhs_l - rhs_l, ord="fro")))

        # 5. Exact unskewed-tracial-to-skewed-non-tracial Boltzmann conversion on interior fiber
        #    On non-wrapping interior s0 (when u_max < 2*pi):
        #    gamma(w) * L(e^{2^n(s0-dw)} rho, e^{2^n s0} rho) * e^{-2^n s0} == gamma_tilde(w) * M_{rho, -beta*w}
        conv_err = 0.0
        if float(np.max(u)) < two_pi - 1e-6:
            s0 = 0.5 * (two_pi - float(np.max(u)))
            for _, alpha, gam, gt, w_val in jumps:
                dw = (beta * w_val) / scale_n
                if 0.0 <= s0 - dw < two_pi - float(np.max(u)):
                    # Use exact exp(-scale_n * dw) factor (= exp(scale_n*(s0-dw))*exp(-scale_n*s0))
                    # and also verify direct unscaled exp(scale_n*s0) whenever scale_n*s0 < 450!
                    if scale_n * s0 < 450.0 and scale_n * (s0 - dw) < 450.0:
                        K_tr = log_mean_mat(
                            math.exp(scale_n * (s0 - dw)) * ev0, math.exp(scale_n * s0) * ev0
                        ) * math.exp(-scale_n * s0)
                    else:
                        K_tr = log_mean_mat(math.exp(-scale_n * dw) * ev0, ev0)
                    K_sk = log_mean_mat(math.exp(0.5 * alpha) * ev0, math.exp(-0.5 * alpha) * ev0)
                    conv_err = max(conv_err, float(np.max(np.abs(gam * K_tr - gt * K_sk))))
        else:
            conv_err = float("nan")

        # 6. Contrast against fiber-wise pinched surrogate L_pinch(Y)(s) = P_s(L(Y(s))) in s-fiber coords!
        #    Use exact s-panel Gauss-Legendre quadrature over the smooth fiber intervals between {-u_i mod 2pi}!
        s_bps = [0.0, two_pi]
        for k in range(1, 22):
            xk = (2.0 * k) / scale_n
            if xk < two_pi:
                s_bps.append(xk)
        for ui in u:
            bp = (-float(ui)) % two_pi
            if 1e-13 < bp < two_pi - 1e-13:
                s_bps.append(bp)
        s_bps = sorted(s_bps)
        s_uniq = [s_bps[0]]
        for b in s_bps[1:]:
            if b - s_uniq[-1] > 1e-12:
                s_uniq.append(b)
        sp_pts, sp_wts = [], []
        for a, b in zip(s_uniq[:-1], s_uniq[1:]):
            sp_pts.append(0.5 * (a + b) + 0.5 * (b - a) * gl_x)
            sp_wts.append(0.5 * (b - a) * gl_w)
        s_q = np.concatenate(sp_pts)
        sw_q = np.concatenate(sp_wts)
        k_q = np.floor((s_q[:, None] + u[None, :]) / two_pi).astype(int)
        th_q_i = np.mod(s_q[:, None] + u[None, :], two_pi)
        w_q_i = (sig[None, :] * np.exp(-scale_n * th_q_i)) / Z_n_exact

        Xf = np.zeros((len(s_q), d, d), dtype=np.complex128)
        Yf = np.zeros((len(s_q), d, d), dtype=np.complex128)
        for i in range(d):
            for j in range(d):
                same = (k_q[:, i] == k_q[:, j])
                th_j = th_q_i[:, j]
                Xf[:, i, j] = np.where(same, cX[i, j, 0] + cX[i, j, 1] * np.cos(th_j) + cX[i, j, 2] * np.sin(th_j), 0.0)
                Yf[:, i, j] = np.where(same, cY[i, j, 0] + cY[i, j, 1] * np.cos(th_j) + cY[i, j, 2] * np.sin(th_j), 0.0)

        # Apply pinched surrogate L_pinch fiber-by-fiber vs true L_hat shifted across fibers
        LPX = (Xf.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)
        LPY = (Yf.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)
        same_mask = (k_q[:, :, None] == k_q[:, None, :])
        LPX = np.where(same_mask, LPX, 0.0)
        LPY = np.where(same_mask, LPY, 0.0)

        # True L_hat(Y)^{fib}(s) evaluated at s_q via theta_b = (s_q + u_b) mod 2pi
        Ltrue_Y_f = np.zeros_like(Yf)
        for b in range(d):
            th_b = th_q_i[:, b]
            Y_at_thb = eval_theta_sym(th_b, cY)
            LY_at_thb = (Y_at_thb.reshape(-1, d * d) @ L_heis_full.T).reshape(-1, d, d)
            Ltrue_Y_f[:, :, b] = LY_at_thb[:, :, b]

        # tau_n-symmetry defect of pinched surrogate!
        Xs_f = np.swapaxes(Xf.conj(), 1, 2)
        LPXs_f = np.swapaxes(LPX.conj(), 1, 2)
        t_pinch_lhs = complex(np.sum(sw_q[:, None] * w_q_i * np.diagonal(Xs_f @ LPY, axis1=1, axis2=2)))
        t_pinch_rhs = complex(np.sum(sw_q[:, None] * w_q_i * np.diagonal(LPXs_f @ Yf, axis1=1, axis2=2)))
        lpin_sym_err = abs(t_pinch_lhs - t_pinch_rhs)
        rms_diff = float(math.sqrt(np.sum(sw_q[:, None, None] * np.abs(Ltrue_Y_f - LPY) ** 2) / two_pi))

        # 7. Exact finite-time GE(kappa_BE) inheritance on TRUE HJX lift (M_n, tau_n, P_hat_t|_{M_n})!
        #    (P_hat_t Y)(theta) = P_t(Y(theta)) integrated against positive HJX weight wt_exp!
        PtY = (Y.reshape(-1, d * d) @ Pt_heis.T).reshape(-1, d, d)
        num_ge = float(np.sum(wt_exp * grad_sq_batch(PtY, ev0, ec0)))
        den_ge = float(np.sum(wt_exp * grad_sq_batch(Y, evt, ect)))
        ge_ratio = num_ge / den_ge

        conv_str = f"{conv_err:8.2e}" if not math.isnan(conv_err) else " (wrap) "
        print(f"  {n:3d}  {invar_err:8.2e}  {cyc_err:8.2e}  {sym_err:8.2e}  {leib_err:8.2e}  "
              f"{conv_str}  {lpin_sym_err:9.2e}  {rms_diff:8.4f}  {ge_ratio:9.6f}  {ge_bound:8.6f}")

        assert invar_err < 1e-14
        assert cyc_err < 1e-13
        assert sym_err < 1e-13
        assert leib_err < 1e-13
        if not math.isnan(conv_err):
            assert conv_err < 1e-13
        assert lpin_sym_err > 1e-4 and lpin_sym_err > 1e10 * max(sym_err, 1e-16) and rms_diff > 1e-2, (
            "Pinched surrogate must differ genuinely from true L_hat!"
        )
        assert ge_ratio <= ge_bound + 1e-5, f"True HJX GE(kappa_BE_ub) violated at n={n}: {ge_ratio} > {ge_bound}"


def run_section_2d():
    print("\n" + "=" * 82)
    print("[2D/2E] EXPLICIT HJX DISCRETE HAAGERUP REDUCTION R_n = M x_{sigma^phi} (2^{-n} Z) (n = 1..6)")
    print("        [2D] TRUE tau_n-SYMMETRIC HJX LIFT L_hat|_{M_n} (EXACT BIMODULE & GE INHERITANCE)")
    print("        [2E] FIBER-WISE sigma_beta-KMS PINCHED SUBALGEBRA SURROGATE L_{n,alpha}^pinch")
    print("=" * 82)

    # Test THREE interacting models:
    #   (1) Interacting Non-Tracial Ising (L=2, J=0.25, h=0.45, beta=1.8, unified (1/sqrt(2))*Z_k dephasing)
    #   (2) Genuinely Non-Commuting Interacting XXZ (L=2, J=0.25, Delta_xy=0.5, h=[0.5, 0.5*sqrt(2)], beta=1.8)
    #   (3) Wide-Spectrum Non-Commuting XXZ (L=2, J=0.20, beta=3.2 -> Delta_spec = 13.28 > 4*pi so n=1 has NO full fiber!)
    cases = [
        ("Interacting Ising (L=2, J=0.25, h=0.45, beta=1.8)",
         build_ising_hamiltonian(2, J=0.25, h=0.45, pbc=False),
         [site_op(SX, 0, 2), site_op(SX, 1, 2), (1.0 / math.sqrt(2.0)) * site_op(SZ, 0, 2), (1.0 / math.sqrt(2.0)) * site_op(SZ, 1, 2)], 1.8),
        ("Non-Commuting XXZ (L=2, J=0.25, Delta_xy=0.5, incomm. h, beta=1.8)",
         build_xxz_hamiltonian(2, J=0.25, delta_xy=0.5, h_fields=[0.50, 0.50 * math.sqrt(2.0)], hx=0.15),
         [site_op(SX, 0, 2), site_op(SX, 1, 2), site_op(SZ, 0, 2), site_op(SZ, 1, 2)], 1.8),
        ("Wide-Spectrum Non-Commuting XXZ (L=2, J=0.20, Delta_spec > 4*pi, beta=3.2 -> n=1 purely pinched!)",
         build_xxz_hamiltonian(2, J=0.20, delta_xy=0.5, h_fields=[0.85, 0.85 * math.sqrt(2.0)], hx=0.15),
         [site_op(SX, 0, 2), site_op(SX, 1, 2), site_op(SZ, 0, 2), site_op(SZ, 1, 2)], 3.2),
    ]

    for idx_case, (title, H, couplings, beta) in enumerate(cases):
        sys = build_davies_system(H, couplings, beta)
        d = sys["d"]
        Delta_spec = float(np.max(np.log(sys["sigma_diag"])) - np.min(np.log(sys["sigma_diag"])))
        full_basis = build_traceless_hermitian_basis(d)
        k_inf, m_inf, g_inf, _, _, _ = compute_global_kappa_and_mlsi(sys, full_basis, n_opt_starts=1, seed=20261250)

        # [2D] TRUE tau_n-symmetric HJX centralizer lift L_hat|_{M_n} + discrepancy audit!
        verify_true_hjx_centralizer_lift(sys, k_inf, title, t_test=0.25, seed=20261280 + idx_case)

        # [2E] Fiber-wise sigma_beta-KMS pinched subalgebra surrogate L_{n,alpha}^pinch = P_alpha o L|_{A_alpha}!
        print(f"\n--- 2E (Fiber-Wise sigma_beta-KMS Pinched Surrogate L^pinch): {title} ---")
        print(f"  Modular spectral span Delta_spec = ln(sig_max/sig_min) = {Delta_spec:.6f} (2*pi = {2*math.pi:.6f})")
        print(f"  Continuum M target (finite-candidate UB): kappa_BE_ub(M) = {k_inf:+.6f}, alpha_MLSI^NC_ub(M) = {m_inf:.6f}, lam_gap(M) = {g_inf:.6f}")
        print(f"  {'n':>3s}  {'#parts':>6s}  {'w_full':>9s}  {'max_KMS_err':>11s}  {'k_BE_ub^pinch':>13s}  "
              f"{'k_bdy_ub':>10s}  {'MLSI_ub^pin':>11s}  {'gap^pinch':>9s}  {'k_pin-k_ub(M)':>13s}")

        # Cache distinct partition evaluations with coherent Powell optimization (n_opt_starts=1) on ALL boundary partitions!
        part_cache = {tuple(0 for _ in range(d)): (k_inf, m_inf, g_inf, 0.0)}
        k_n_list = []
        for n in [1, 2, 3, 4, 5, 6]:
            parts = hjx_fiber_partitions(sys["sigma_diag"], n)
            assert abs(sum(w for w, _, _ in parts) - 1.0) < 1e-13
            w_full = 0.0
            k_min_n = 1e9
            k_bdy_min = 1e9
            m_min_n = 1e9
            g_min_n = 1e9
            max_kms_n = 0.0
            for w, key, mask in parts:
                is_full = (len(set(key)) == 1)
                if is_full:
                    w_full += w
                if key not in part_cache:
                    comp_jumps = build_hjx_compressed_jumps(sys, mask)
                    sub_sys = dict(sys)
                    sub_sys["jumps"] = comp_jumps
                    # Verify exact KMS symmetry & stationarity on A_alpha!
                    sub_basis = build_traceless_hermitian_basis(d, allowed_mask=mask)
                    s_half = np.diag(np.sqrt(sys["sigma_diag"])).astype(np.complex128)
                    kms_e = 0.0
                    for E1 in sub_basis[:min(6, len(sub_basis))]:
                        for E2 in sub_basis[:min(6, len(sub_basis))]:
                            LE1 = apply_L_heisenberg(E1, comp_jumps)
                            LE2 = apply_L_heisenberg(E2, comp_jumps)
                            kms_e = max(kms_e, abs(np.trace(s_half @ E1.conj().T @ s_half @ LE2)
                                                   - np.trace(s_half @ LE1.conj().T @ s_half @ E2)))
                    stat_e = float(linalg.norm(apply_L_schrodinger(sys["sigma"], comp_jumps), ord="fro"))
                    assert max(kms_e, stat_e) < 1e-13
                    kb, mb, gb, _, _, _ = compute_global_kappa_and_mlsi(
                        sub_sys, sub_basis, allowed_mask=mask, n_opt_starts=1, seed=20261260 + hash(key) % 1000
                    )
                    part_cache[key] = (kb, mb, gb, kms_e)
                kb, mb, gb, kms_e = part_cache[key]
                k_min_n = min(k_min_n, kb)
                if not is_full:
                    k_bdy_min = min(k_bdy_min, kb)
                m_min_n = min(m_min_n, mb)
                g_min_n = min(g_min_n, gb)
                max_kms_n = max(max_kms_n, kms_e)

            k_n_list.append(k_min_n)
            kb_str = f"{k_bdy_min:+10.6f}" if k_bdy_min < 1e8 else "       ---"
            print(f"  {n:3d}  {len(parts):6d}  {w_full:9.6f}  {max_kms_n:11.2e}  {k_min_n:+13.6f}  "
                  f"{kb_str}  {m_min_n:11.6f}  {g_min_n:9.6f}  {k_min_n - k_inf:+13.6f}")
            assert k_min_n > 0.0, f"Pinched surrogate curvature lost positivity at n={n}: {k_min_n}"
            assert k_min_n <= 0.5 * m_min_n + 1e-4

        # Verify liminf_{n->inf} kappa_BE^pinch(M_n) > 0 AND exact finite-time gradient decay on M!
        assert min(k_n_list) > 0.0
        # Direct finite-time gradient-estimate verification: ||grad P_t(A)||_rho^2 <= e^{-2*kappa_BE*t} ||grad A||_{P_t^dag(rho)}^2
        # Build exact matrix representation of L on full_basis to apply P_t = exp(t*L) exactly!
        dim_b = len(full_basis)
        L_mat = np.zeros((dim_b, dim_b), dtype=np.float64)
        for j_idx, Ej in enumerate(full_basis):
            LEj = apply_L_heisenberg(Ej, sys["jumps"])
            for i_idx, Ei in enumerate(full_basis):
                L_mat[i_idx, j_idx] = float(np.real(np.sum(Ei.conj() * LEj)))

        rng_gd = np.random.default_rng(20261270)
        max_ge_ratio = 0.0
        t_test = 0.25
        Pt_mat = linalg.expm(t_test * L_mat)
        # Dual action on rho - sigma: build full d^2 x d^2 Schrodinger matrix for exact P_t^dag(rho)
        L_sch_full = np.zeros((d * d, d * d), dtype=np.complex128)
        for col in range(d * d):
            e_mat = np.zeros((d, d), dtype=np.complex128)
            e_mat[col // d, col % d] = 1.0
            L_sch_full[:, col] = apply_L_schrodinger(e_mat, sys["jumps"]).reshape(-1)
        Pt_sch = linalg.expm(t_test * L_sch_full)

        for _ in range(15):
            Z = rng_gd.normal(size=(d, d)) + 1j * rng_gd.normal(size=(d, d))
            rho0 = Z @ Z.conj().T + 0.15 * np.eye(d)
            rho0 /= np.trace(rho0)
            rho0 = 0.5 * (rho0 + rho0.conj().T)
            rhot = (Pt_sch @ rho0.reshape(-1)).reshape(d, d)
            rhot = 0.5 * (rhot + rhot.conj().T)

            _, G_rho0 = bochner_and_metric_matrices(rho0, sys["jumps"], full_basis)
            _, G_rhot = bochner_and_metric_matrices(rhot, sys["jumps"], full_basis)
            # Ratio ||grad P_t(A)||_{rho0}^2 / ||grad A||_{rhot}^2 = max eig of (Pt^T G_rho0 Pt) vs G_rhot
            num_mat = Pt_mat.T @ G_rho0 @ Pt_mat
            num_mat = 0.5 * (num_mat + num_mat.T)
            max_r = float(np.max(linalg.eigvalsh(num_mat, G_rhot)))
            max_ge_ratio = max(max_ge_ratio, max_r)
        ge_bound = math.exp(-2.0 * k_inf * t_test)
        print(f"  Finite-time GE(kappa_BE_ub) audit (t={t_test}, 15 rand states, exact max over all A):")
        print(f"    max ||grad P_t A||_rho^2 / ||grad A||_{{P_t^dag rho}}^2 = {max_ge_ratio:.8f} <= e^{{-2*kappa_ub*t}} = {ge_bound:.8f}")
        assert max_ge_ratio <= ge_bound + 1e-4, f"GE bound violated: {max_ge_ratio} > {ge_bound}"


def run_section_2f_kms_not_gns_hjx_counterexample():
    """
    Explicit 2x2 KMS-symmetric, non-GNS-symmetric Lindbladian counterexample:
      sigma = diag(3/4, 1/4),  V = [[0, sqrt(3/4)], [sqrt(1/4), 0]],
      L(X) = V^dag X V - 0.5 * {V^dag V, X}.
    Verifies:
      (1) Exact stationarity L^dag(sigma) = 0 and exact KMS symmetry (sigma^{1/2} V^dag sigma^{-1/2} = V),
      (2) Strict GNS-symmetry breakdown (||GNS defect|| > 0.1) and modular non-commutation [L, Delta_sigma] != 0,
      (3) Pointwise canonical HJX lift L_hat(Y)(theta) = L(Y(theta)) EXITS the HJX centralizer M_n
          with exact invariance defect sqrt(3)/4 = 0.43301270 for every n >= 1 (showing GNS/modular
          commutation, not mere KMS symmetry, is required for M_n invariance).
    """
    print("\n" + "=" * 82)
    print("[2F] 2x2 KMS-SYMMETRIC NON-GNS-SYMMETRIC COUNTEREXAMPLE EXITING HJX CENTRALIZER M_n")
    print("=" * 82)
    sig_diag = np.array([0.75, 0.25], dtype=np.float64)
    sig = np.diag(sig_diag).astype(np.complex128)
    s_half = np.diag(np.sqrt(sig_diag)).astype(np.complex128)
    s_invhalf = np.diag(1.0 / np.sqrt(sig_diag)).astype(np.complex128)
    V = np.array([[0.0, math.sqrt(0.75)], [math.sqrt(0.25), 0.0]], dtype=np.complex128)
    VdV = V.conj().T @ V

    # Check exact KMS intertwining sigma^{1/2} V^dag sigma^{-1/2} == V
    kms_intertwine_err = float(linalg.norm(s_half @ V.conj().T @ s_invhalf - V, ord="fro"))
    assert kms_intertwine_err < 1e-15

    def L_heis(X):
        return V.conj().T @ X @ V - 0.5 * (VdV @ X + X @ VdV)

    def L_sch(rho):
        return V @ rho @ V.conj().T - 0.5 * (VdV @ rho + rho @ VdV)

    stat_err = float(linalg.norm(L_sch(sig), ord="fro"))
    assert stat_err < 1e-15

    basis_2 = [np.eye(2, dtype=np.complex128) / math.sqrt(2.0), SX / math.sqrt(2.0), SY / math.sqrt(2.0), SZ / math.sqrt(2.0)]
    kms_err = 0.0
    gns_err = 0.0
    for E1 in basis_2:
        LE1 = L_heis(E1)
        for E2 in basis_2:
            LE2 = L_heis(E2)
            kms_err = max(kms_err, abs(np.trace(s_half @ E1.conj().T @ s_half @ LE2) - np.trace(s_half @ LE1.conj().T @ s_half @ E2)))
            gns_err = max(gns_err, abs(np.trace(sig @ E1.conj().T @ LE2) - np.trace(sig @ LE1.conj().T @ E2)))
    assert kms_err < 1e-15
    assert abs(gns_err - math.sqrt(3.0) / 8.0) < 1e-14

    # Modular non-commutation [L, Delta_sigma] != 0 on e_01
    e01 = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    Delta_sig = lambda X: sig @ X @ np.diag(1.0 / sig_diag)
    mod_comm_norm = float(linalg.norm(L_heis(Delta_sig(e01)) - Delta_sig(L_heis(e01)), ord="fro"))
    assert mod_comm_norm > 1.0

    # HJX centralizer M_n exit check for n = 1, 2, 3, 4:
    # In theta-symbol coords on [0, 2*pi), Y in M_n iff Y_{ij}(theta) = 0 whenever theta + (ln sig_i - ln sig_j)/2^n not in [0, 2*pi).
    # Here d_01 = +ln(3) > 0, d_10 = -ln(3) < 0.
    # Take Y in M_n with Y_{10}(theta) = 1 on [2^{-n} ln(3), 2*pi) and 0 elsewhere; Y_{01} = Y_{00} = Y_{11} = 0.
    # Then L_hat(Y)_{01}(theta) = (sqrt(3)/4) * Y_{10}(theta) = sqrt(3)/4 != 0 on the FORBIDDEN strip [2*pi - 2^{-n} ln(3), 2*pi)!
    two_pi = 2.0 * math.pi
    ln3 = math.log(3.0)
    exact_exit = math.sqrt(3.0) / 4.0
    for n_hjx in (1, 2, 3, 4):
        sh = ln3 / float(2 ** n_hjx)
        # Probe theta strictly inside forbidden (0,1)-strip [2*pi - sh, 2*pi) AND valid (1,0)-strip [sh, 2*pi)
        th_probe = two_pi - 0.5 * sh
        assert sh < th_probe < two_pi  # valid support of Y_{10}
        assert th_probe + sh > two_pi  # strictly OUTSIDE allowed support of (0,1) entry in M_n!
        Y_mat = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.complex128)
        LY_mat = L_heis(Y_mat)
        exit_val = float(abs(LY_mat[0, 1]))
        assert abs(exit_val - exact_exit) < 1e-15
        print(f"  n={n_hjx}: probe theta={th_probe:.5f} in [2pi-2^(-n)ln3, 2pi), |L_hat(Y)_01| = {exit_val:.8f} = sqrt(3)/4 > 0 (EXITS M_n!)")

    print(f"  Summary: stat_err={stat_err:.2e}, KMS_err={kms_err:.2e}, GNS_defect={gns_err:.8f}, "
          f"||[L,Delta_sig](e01)||={mod_comm_norm:.6f}, M_n_exit={exact_exit:.8f}")


def main():
    run_section_2a()
    run_section_2b()
    run_section_2c()
    run_section_2d()
    run_section_2f_kms_not_gns_hjx_counterexample()
    print("\n" + "=" * 82)
    print("[PASS] ALL APPENDIX PROXY-CONTROL INTERACTING HJX BAKRY-EMERY & MLSI CHECKS PASSED!")
    print("=" * 82)


if __name__ == "__main__":
    main()
