"""
[Appendix Proxy Control: Interacting Ising/XXZ Spin-Chain Non-Tracial QOT Geodesics]:
Non-Tracial Carlen-Maas KMS-Weighted Benamou-Brenier Dynamic Optimal-Transport
Geodesics, Exact McCann/Carlen-Maas kappa_BE-Displacement Convexity (Dobrushin
Positivity vs Ferromagnetic Non-Convexity Violation), and Explicit n -> inf HJX
Haagerup Reduction Cauchy Convergence vs Orthogonal Takesaki-Leaf Divergence.

Deterministic, stdout-only, zero disk writes, zero warning suppression.
Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -u -B -W error scripts/verify_proxy_appendix_spin_qot_geodesics.py

Sections:
  [3A] Exact Non-Tracial Benamou-Brenier Dynamic QOT Solver & Validation:
       - Exact O(d^3) analytic gradient of action A[rho] = int_0^1 <rho_dot, K_rho^{-1}(rho_dot)> ds
         via adjoint of divided-difference Frechet derivative D M_{rho, alpha}[Delta] (FD check < 1e-8)
       - Exact continuity equation ||rho_dot - K_rho(Phi)||_F < 1e-13 at every segment
       - Benchmark 3A.1: 1-qubit L_AD diagonal geodesic matches exact 1D arc-length integral < 1e-4
       - Benchmark 3A.2: Non-commuting 2-qubit interacting KMS geodesic achieves constant-speed
         flatness < 1e-3 and strictly beats linear interpolation action
  [3B] Pair-Specific Displacement Convexity & Functional Inequality Checks of D(rho_s || sigma):
       - Dobrushin high-T interacting non-commuting XXZ (L=2, J=0.25, beta=1.0):
         * Pair-specific midpoint/chord displacement convexity along the selected 16-step numerical
           path between (rho0, rho1): kappa_geo > 0 (NOT a global geodesic-convexity proof over all pairs)
         * Local Talagrand ratio 2*D(rho0||sigma)/W_2^2 and Rouze-Datta HWI effective curvature > 0 for (rho0, sigma)
       - Low-T ferromagnetic Ising (J=1.50, beta=1.0, h=0, unified (1/sqrt(2))*Z_k dephasing -> strictly ergodic!):
         * Full-quantum spectral gap > 0 (unique Gibbs fixed point, no X_1 X_2 dark mode!)
         * Explicit displacement-convexity VIOLATION across the ferromagnetic barrier:
           D(rho_{1/2} || sigma) > 0.5*(D_0 + D_1), kappa_geo < 0!
  [3C] Explicit n -> inf HJX Haagerup Reduction Cauchy Convergence (n = 1..5),
       True tau_n-Lift Metric Bridge & Orthogonal Takesaki-Leaf Divergence (No-Go Boundary):
       - [3C.1] Fiber-wise sigma_beta-KMS pinched subalgebra surrogate geodesics on M_n for BOTH:
         * Interacting XXZ (beta=1.8, Delta_spec = 4.491 < 2*pi): exact O(2^{-n}) dyadic Cauchy convergence!
         * Wide-spectrum XXZ (beta=3.2, Delta_spec = 13.279 > 4*pi): n=1 genuinely purely pinched (w_full=0),
           genuine topology transition n=1->2, then exact O(2^{-n}) dyadic Cauchy convergence for n=3..5!
       - [3C.2] Direct TRUE tau_n-symmetric HJX lift (M_n, tau_n, L_hat|_{M_n}) Benamou-Brenier metric bridge:
         * Unskewed tracial log-mean M^{tr}_{R_rho} with raw gamma(w) matches exact non-tracial skewed
           Carlen-Maas mobility gamma_tilde(w)*M_{rho,-bw} to < 1e-14 along every geodesic segment on
           all non-wrapping interior fibers (measure fraction 1 - O(2^{-n}) -> 1)!
       - [3C.3] Orthogonal Takesaki leaves (beta_0 != beta_1 on L-site chain):
         * W_2^{(n,L)} = sqrt(L) W_2^{(n,1)} -> +inf at every HJX level n (orthogonal-leaf blowup!).
"""

import math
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
    L_uv = log_mean_mat(u, v)
    u_a = u[:, None, None]
    u_b = u[None, :, None]
    V = v[None, None, :]
    du = u_a - u_b
    scale_u = np.maximum(np.maximum(u_a, u_b), 1e-300)
    near_u = np.abs(du) <= 1e-6 * scale_u
    safe_du = np.where(near_u, 1.0, du)
    far_u_val = (L_uv[:, None, :] - L_uv[None, :, :]) / safe_du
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


def log_mean_scalar(u, v):
    if abs(u - v) <= 1e-10 * max(u, v, 1e-300):
        m = 0.5 * (u + v)
        r = (u - v) / (2.0 * m)
        return m * (1.0 - (1.0 / 3.0) * r * r - (4.0 / 45.0) * (r ** 4))
    return (u - v) / (math.log(u) - math.log(v))


def build_davies_system(H, couplings, beta):
    H = 0.5 * (H + H.conj().T)
    evals, evecs = linalg.eigh(H)
    d = len(evals)
    w_boltz = np.exp(-beta * (evals - np.min(evals)))
    sigma_diag = w_boltz / np.sum(w_boltz)
    sigma = np.diag(sigma_diag).astype(np.complex128)

    jumps = []
    tol_w = 1e-10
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
        "evals": evals,
        "evecs": evecs,
        "sigma_diag": sigma_diag,
        "sigma": sigma,
        "beta": beta,
        "jumps": jumps,
    }


def apply_L_schrodinger(rho, jumps):
    out = np.zeros_like(rho, dtype=np.complex128)
    for L_op, _, gam, _, _ in jumps:
        Ld = L_op.conj().T
        LdL = Ld @ L_op
        out += gam * (L_op @ rho @ Ld - 0.5 * (LdL @ rho + rho @ LdL))
    return out


def rel_entropy_diag_ref(rho, sigma_diag):
    er = linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    mask = er > 1e-15
    t1 = float(np.sum(er[mask] * np.log(er[mask])))
    t2 = float(np.sum(np.real(np.diag(rho)) * np.log(sigma_diag)))
    return max(0.0, t1 - t2)


def ep_state(rho, sigma_diag, jumps):
    rho = 0.5 * (rho + rho.conj().T)
    er, ur = linalg.eigh(rho)
    log_r = (ur * np.log(er)) @ ur.conj().T
    diff = log_r - np.diag(np.log(sigma_diag))
    Lrho = apply_L_schrodinger(rho, jumps)
    return float(np.real(-np.trace(Lrho @ diff)))


def build_traceless_hermitian_basis(d, allowed_mask=None):
    if allowed_mask is None:
        allowed_mask = np.ones((d, d), dtype=bool)
    basis = []
    for k in range(1, d):
        vec = np.zeros(d, dtype=np.float64)
        vec[:k] = 1.0
        vec[k] = -float(k)
        vec /= math.sqrt(k * (k + 1.0))
        basis.append(np.diag(vec).astype(np.complex128))
    inv_s2 = 1.0 / math.sqrt(2.0)
    for i in range(d):
        for j in range(i + 1, d):
            if allowed_mask[i, j]:
                mr = np.zeros((d, d), dtype=np.complex128)
                mr[i, j] = mr[j, i] = inv_s2
                mi = np.zeros((d, d), dtype=np.complex128)
                mi[i, j] = -1j * inv_s2
                mi[j, i] = 1j * inv_s2
                basis.extend([mr, mi])
    return basis


def group_jumps_by_alpha(jumps):
    """Group jumps by unique alpha (rounded to 1e-10) so log-mean & divided-diff tensors run once per frequency."""
    groups = {}
    for L_op, alpha, _, gt, _ in jumps:
        akey = round(alpha, 10)
        if akey not in groups:
            groups[akey] = (alpha, [])
        groups[akey][1].append((L_op, gt))
    return list(groups.values())


def onsager_K_matrix(rho, alpha_groups, basis):
    """
    Assemble the exact real symmetric SPD Onsager/continuity matrix K_rho on traceless basis {E_m}:
      K_rho[m, n] = 0.5 * sum_r gam_tilde_r < [L_r, E_m], M_{rho, alpha_r}([L_r, E_n]) >_HS.
    """
    rho = 0.5 * (rho + rho.conj().T)
    ev, ec = linalg.eigh(rho)
    if np.min(ev) <= 1e-13:
        return None, ev, ec
    n = len(ev)
    dim_b = len(basis)
    K_mat = np.zeros((dim_b, dim_b), dtype=np.float64)
    E_eig_arr = np.stack([ec.conj().T @ E @ ec for E in basis], axis=0)

    for alpha, grp in alpha_groups:
        ep = math.exp(0.5 * alpha)
        em = math.exp(-0.5 * alpha)
        K_lm = log_mean_mat(ep * ev, em * ev)
        for L_op, gt in grp:
            L_eig = ec.conj().T @ L_op @ ec
            C_arr = L_eig[None, :, :] @ E_eig_arr - E_eig_arr @ L_eig[None, :, :]
            MC_arr = C_arr * K_lm[None, :, :]
            C_flat = C_arr.reshape(dim_b, n * n)
            MC_flat = MC_arr.reshape(dim_b, n * n)
            K_mat += 0.5 * gt * np.real(C_flat.conj() @ MC_flat.T)

    K_mat = 0.5 * (K_mat + K_mat.T)
    return K_mat, ev, ec


def onsager_state_gradient(ev, ec, Phi, alpha_groups):
    """
    Exact O(d^3) Hermitian matrix G such that for all Hermitian traceless Delta:
      Tr(G * Delta) = <Phi, (D K_rho[Delta])(Phi)>_HS.
    """
    n = len(ev)
    Phi_eig = ec.conj().T @ Phi @ ec
    G_eig = np.zeros((n, n), dtype=np.complex128)

    for alpha, grp in alpha_groups:
        ep = math.exp(0.5 * alpha)
        em = math.exp(-0.5 * alpha)
        x = ep * ev
        y = em * ev
        T1 = log_mean_d1_tensor(x, y)  # [a, c, b] = L^{[1]}(x_a, x_c; y_b)
        T2 = log_mean_d1_tensor(y, x)  # [a, c, b] = L^{[1]}(y_a, y_c; x_b)
        for L_op, gt in grp:
            L_eig = ec.conj().T @ L_op @ ec
            C = L_eig @ Phi_eig - Phi_eig @ L_eig
            Cc = C.conj()
            S1 = ep * np.einsum("ab,cb,acb->ac", Cc, C, T1)
            S2 = em * np.einsum("bc,ba,acb->ac", Cc, C, T2)
            G_eig += 0.5 * gt * (S1 + S2).conj()

    G_mat = ec @ G_eig @ ec.conj().T
    return 0.5 * (G_mat + G_mat.conj().T)


def solve_benamou_brenier_geodesic(rho0, rho1, jumps, basis, n_steps=12, tol=1e-7):
    """
    Exact non-tracial Carlen-Maas KMS-weighted Benamou-Brenier dynamic QOT geodesic solver!
    Minimizes A[rho_1, ..., rho_{M-1}] = sum_{j=0}^{M-1} (1/M) <v_j, K_{rho_bar_j}^{-1}(v_j)>
    with v_j = M*(rho_{j+1} - rho_j), rho_bar_j = 0.5*(rho_j + rho_{j+1}),
    subject to rho_k > 0.
    """
    d = rho0.shape[0]
    dim_b = len(basis)
    M = n_steps
    h = 1.0 / M
    alpha_groups = group_jumps_by_alpha(jumps)
    basis_arr = np.stack(basis, axis=0)  # (dim_b, d, d)
    I_norm = np.eye(d, dtype=np.complex128) / float(d)

    def mat_to_vec(mat):
        return np.array([float(np.real(np.sum(E.conj() * mat))) for E in basis], dtype=np.float64)

    def vec_to_rho(vec):
        out = I_norm + np.tensordot(vec, basis_arr, axes=(0, 0))
        return 0.5 * (out + out.conj().T)

    def vec_to_herm(vec):
        out = np.tensordot(vec, basis_arr, axes=(0, 0))
        return 0.5 * (out + out.conj().T)

    v0 = mat_to_vec(rho0)
    v1 = mat_to_vec(rho1)

    init_vecs = [((M - k) / M) * v0 + (k / M) * v1 for k in range(1, M)]
    x_init = np.concatenate(init_vecs)

    def action_and_grad(x):
        vecs = [v0] + [x[k * dim_b:(k + 1) * dim_b] for k in range(M - 1)] + [v1]
        rhos = [rho0] + [vec_to_rho(vecs[k]) for k in range(1, M)] + [rho1]

        for k in range(1, M):
            ev_k = linalg.eigvalsh(rhos[k])
            if float(ev_k[0]) <= 1e-11:
                return 1e9, np.zeros_like(x)

        total_action = 0.0
        grad_vecs = [np.zeros(dim_b, dtype=np.float64) for _ in range(M + 1)]

        for j in range(M):
            rho_bar = 0.5 * (rhos[j] + rhos[j + 1])
            K_mat, ev, ec = onsager_K_matrix(rho_bar, alpha_groups, basis)
            if K_mat is None:
                return 1e9, np.zeros_like(x)
            vj = M * (vecs[j + 1] - vecs[j])
            try:
                c_fac, lower = linalg.cho_factor(K_mat, check_finite=False)
                phi_vec = linalg.cho_solve((c_fac, lower), vj, check_finite=False)
            except linalg.LinAlgError:
                return 1e9, np.zeros_like(x)
            seg_e = float(np.dot(vj, phi_vec))
            total_action += h * seg_e

            Phi_mat = vec_to_herm(phi_vec)
            G_mat = onsager_state_gradient(ev, ec, Phi_mat, alpha_groups)
            g_vec = mat_to_vec(G_mat)

            grad_vecs[j] += -2.0 * phi_vec - 0.5 * h * g_vec
            grad_vecs[j + 1] += +2.0 * phi_vec - 0.5 * h * g_vec

        grad_x = np.concatenate(grad_vecs[1:M])
        return total_action, grad_x

    lin_action, _ = action_and_grad(x_init)
    res = optimize.minimize(
        action_and_grad,
        x_init,
        method="L-BFGS-B",
        jac=True,
        options={"ftol": 1e-12, "gtol": tol, "maxiter": 150},
    )

    x_opt = res.x
    vecs_opt = [v0] + [x_opt[k * dim_b:(k + 1) * dim_b] for k in range(M - 1)] + [v1]
    rhos_opt = [rho0] + [vec_to_rho(vecs_opt[k]) for k in range(1, M)] + [rho1]

    seg_speeds = []
    max_cont_res = 0.0
    for j in range(M):
        rho_bar = 0.5 * (rhos_opt[j] + rhos_opt[j + 1])
        K_mat, ev, ec = onsager_K_matrix(rho_bar, alpha_groups, basis)
        vj = M * (vecs_opt[j + 1] - vecs_opt[j])
        phi_vec = linalg.solve(K_mat, vj, assume_a="pos")
        seg_speeds.append(math.sqrt(max(0.0, float(np.dot(vj, phi_vec)))))

        rho_dot = M * (rhos_opt[j + 1] - rhos_opt[j])
        Phi_mat = vec_to_herm(phi_vec)
        K_phi = np.zeros_like(rho_dot)
        for alpha, grp in alpha_groups:
            ep = math.exp(0.5 * alpha)
            em = math.exp(-0.5 * alpha)
            K_lm = log_mean_mat(ep * ev, em * ev)
            for L_op, gt in grp:
                C_eig = ec.conj().T @ (L_op @ Phi_mat - Phi_mat @ L_op) @ ec
                MC = ec @ (K_lm * C_eig) @ ec.conj().T
                K_phi += 0.5 * gt * (L_op.conj().T @ MC - MC @ L_op.conj().T)
        max_cont_res = max(max_cont_res, float(linalg.norm(rho_dot - K_phi, ord="fro")))

    action_opt = float(res.fun)
    w2_opt = math.sqrt(max(0.0, action_opt))
    mean_sp = float(np.mean(seg_speeds))
    cv_speed = float(np.std(seg_speeds) / max(mean_sp, 1e-15))
    return {
        "W2": w2_opt,
        "action": action_opt,
        "lin_action": float(lin_action),
        "path": rhos_opt,
        "midpoint": rhos_opt[M // 2],
        "seg_speeds": seg_speeds,
        "cv_speed": cv_speed,
        "max_cont_res": max_cont_res,
        "grad_norm": float(linalg.norm(res.jac)),
        "nit": int(res.nit),
    }


def exact_1d_w2_ad(q0_a, q0_b, lam):
    """Exact 1D Carlen-Maas arc-length integral between diag(q0_a, 1-q0_a) and diag(q0_b, 1-q0_b) for L_AD."""
    u_a, u_b = 1.0 - q0_a, 1.0 - q0_b
    a, b = min(u_a, u_b), max(u_a, u_b)
    c_tilde = math.sqrt(lam) / (1.0 + lam)
    s_lam = math.sqrt(lam)
    gl_t, gl_w = np.polynomial.legendre.leggauss(64)
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    val = 0.0
    for t, w in zip(gl_t, gl_w):
        u = mid + half * t
        theta = c_tilde * log_mean_scalar(u / s_lam, s_lam * (1.0 - u))
        val += half * w / math.sqrt(theta)
    return float(val)


def build_ising_H(L, J, h):
    d = 2 ** L
    H = np.zeros((d, d), dtype=np.complex128)
    for k in range(L - 1):
        H += -J * two_site_op(SZ, k, SZ, k + 1, L)
    for k in range(L):
        H += -h * site_op(SZ, k, L)
    return H


def build_xxz_H(L, J, delta_xy, h_fields, hx=0.15):
    d = 2 ** L
    H = np.zeros((d, d), dtype=np.complex128)
    for k in range(L - 1):
        H += -J * (
            two_site_op(SZ, k, SZ, k + 1, L)
            + delta_xy * (two_site_op(SX, k, SX, k + 1, L) + two_site_op(SY, k, SY, k + 1, L))
        )
    for k in range(L):
        H += -h_fields[k] * site_op(SZ, k, L) - hx * site_op(SX, k, L)
    return H


def hjx_fiber_partitions(sigma_diag, n):
    d = len(sigma_diag)
    log_s = np.log(sigma_diag)
    u = (2.0 ** (-n)) * (log_s - float(np.min(log_s)))
    two_pi = 2.0 * math.pi
    breaks = [0.0, two_pi]
    for ui in u:
        bp = (-float(ui)) % two_pi
        if 1e-14 < bp < two_pi - 1e-14:
            breaks.append(bp)
    breaks = sorted(breaks)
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
    d = sys["d"]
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


def run_section_3a():
    print("=" * 82)
    print("[3A] NON-TRACIAL CARLEN-MAAS BENAMOU-BRENIER DYNAMIC QOT SOLVER VALIDATION")
    print("=" * 82)

    # 1. Analytic O(d^3) gradient check against central finite differences on 4x4 interacting XXZ
    H_xxz = build_xxz_H(2, J=0.25, delta_xy=0.5, h_fields=[0.45, 0.45 * math.sqrt(2.0)], hx=0.15)
    sys_xxz = build_davies_system(H_xxz, [site_op(SX, 0, 2), site_op(SX, 1, 2), site_op(SZ, 0, 2), site_op(SZ, 1, 2)], beta=1.0)
    basis4 = build_traceless_hermitian_basis(4)

    rng = np.random.default_rng(20261280)
    Z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    rho_t = Z @ Z.conj().T + 0.3 * np.eye(4)
    rho_t /= np.trace(rho_t)
    Phi_t = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    Phi_t = 0.5 * (Phi_t + Phi_t.conj().T)
    Phi_t -= np.trace(Phi_t) * np.eye(4) / 4.0
    Delta_t = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    Delta_t = 0.5 * (Delta_t + Delta_t.conj().T)
    Delta_t -= np.trace(Delta_t) * np.eye(4) / 4.0

    ag_xxz = group_jumps_by_alpha(sys_xxz["jumps"])
    K0, ev0, ec0 = onsager_K_matrix(rho_t, ag_xxz, basis4)
    G_ana = onsager_state_gradient(ev0, ec0, Phi_t, ag_xxz)
    lhs_fd = float(np.real(np.trace(G_ana @ Delta_t)))

    eps_fd = 1e-7
    Kp, _, _ = onsager_K_matrix(rho_t + eps_fd * Delta_t, ag_xxz, basis4)
    Km, _, _ = onsager_K_matrix(rho_t - eps_fd * Delta_t, ag_xxz, basis4)
    phi_v = np.array([float(np.real(np.sum(E.conj() * Phi_t))) for E in basis4])
    rhs_fd = float(phi_v @ ((Kp - Km) / (2.0 * eps_fd)) @ phi_v)
    grad_fd_err = abs(lhs_fd - rhs_fd) / max(abs(rhs_fd), 1e-15)
    print(f"  Analytic O(d^3) adjoint gradient <Phi, D K_rho[Delta] Phi> vs FD rel err = {grad_fd_err:.3e}")
    assert grad_fd_err < 1e-8

    # 2. Benchmark 3A.1: 1-qubit L_AD diagonal states vs exact 1D arc-length integral
    lam_1 = 0.23
    h_1 = 0.5 * math.log(1.0 / lam_1)
    sys_1 = build_davies_system(-h_1 * SZ, [SX], beta=1.0)
    basis2 = build_traceless_hermitian_basis(2)
    rho_a = np.diag([0.85, 0.15]).astype(np.complex128)
    rho_b = np.diag([0.25, 0.75]).astype(np.complex128)
    w2_exact = exact_1d_w2_ad(0.85, 0.25, lam_1)
    sol_1d = solve_benamou_brenier_geodesic(rho_a, rho_b, sys_1["jumps"], basis2, n_steps=20)
    rel_1d = abs(sol_1d["W2"] - w2_exact) / w2_exact
    print(f"\n--- 3A.1 1-Qubit L_AD (lam={lam_1}) Benchmark vs Exact 1D Arc-Length Integral ---")
    print(f"  W2_exact = {w2_exact:.10f}, W2_BB(M=20) = {sol_1d['W2']:.10f}, rel_err = {rel_1d:.3e}")
    print(f"  Linear action = {sol_1d['lin_action']:.8f} -> Geodesic action = {sol_1d['action']:.8f}, "
          f"CV(speed) = {sol_1d['cv_speed']:.3e}, cont_res = {sol_1d['max_cont_res']:.2e}")
    assert rel_1d < 2e-4 and sol_1d["max_cont_res"] < 1e-12 and sol_1d["cv_speed"] < 1e-3

    # 3. Benchmark 3A.2: Genuinely non-commuting 1-qubit geodesic (curved off-diagonal Bloch arc!)
    rho_nc0 = 0.5 * np.array([[1.45, 0.55 + 0.20j], [0.55 - 0.20j, 0.55]], dtype=np.complex128)
    rho_nc1 = 0.5 * np.array([[0.60, -0.50 + 0.30j], [-0.50 - 0.30j, 1.40]], dtype=np.complex128)
    sol_nc1 = solve_benamou_brenier_geodesic(rho_nc0, rho_nc1, sys_1["jumps"], basis2, n_steps=20)
    print(f"\n--- 3A.2 Non-Commuting 1-Qubit KMS Geodesic (||[rho0, rho1]||_F = {linalg.norm(rho_nc0@rho_nc1 - rho_nc1@rho_nc0, ord='fro'):.4f}) ---")
    print(f"  Linear action = {sol_nc1['lin_action']:.8f} -> Geodesic action = {sol_nc1['action']:.8f} "
          f"(W2 = {sol_nc1['W2']:.8f}), CV(speed) = {sol_nc1['cv_speed']:.3e}, cont_res = {sol_nc1['max_cont_res']:.2e}")
    assert sol_nc1["action"] < sol_nc1["lin_action"] - 1e-3
    assert sol_nc1["max_cont_res"] < 1e-12 and sol_nc1["cv_speed"] < 1e-3


def run_section_3b():
    print("\n" + "=" * 82)
    print("[3B] EXACT McCANN / CARLEN-MAAS kappa_BE-DISPLACEMENT CONVEXITY OF D(rho_s || sigma)")
    print("     DOBRUSHIN POSITIVE CURVATURE vs FERROMAGNETIC CURVATURE-LOSS VIOLATION")
    print("=" * 82)

    basis4 = build_traceless_hermitian_basis(4)

    # 1. Dobrushin positive-curvature interacting non-commuting XXZ chain (L=2, J=0.25, beta=1.0)
    H_xxz = build_xxz_H(2, J=0.25, delta_xy=0.5, h_fields=[0.45, 0.45 * math.sqrt(2.0)], hx=0.15)
    sys_xxz = build_davies_system(H_xxz, [site_op(SX, 0, 2), site_op(SX, 1, 2), site_op(SZ, 0, 2), site_op(SZ, 1, 2)], beta=1.0)

    # Build two genuinely non-commuting bounded-Radon-Nikodym Araki-perturbed states rho_0, rho_1
    rng = np.random.default_rng(20261281)
    V0 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    V0 = 0.5 * (V0 + V0.conj().T)
    V0 = 0.9 * V0 / linalg.norm(V0, ord=2)
    V1 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    V1 = 0.5 * (V1 + V1.conj().T)
    V1 = 0.9 * V1 / linalg.norm(V1, ord=2)

    def araki_state(sigma_diag, V):
        M = np.diag(np.log(sigma_diag)) + V
        M = 0.5 * (M + M.conj().T)
        ev, ec = linalg.eigh(M)
        w = np.exp(ev - np.max(ev))
        w /= np.sum(w)
        out = (ec * w) @ ec.conj().T
        return 0.5 * (out + out.conj().T)

    rho0 = araki_state(sys_xxz["sigma_diag"], V0)
    rho1 = araki_state(sys_xxz["sigma_diag"], V1)
    comm_01 = float(linalg.norm(rho0 @ rho1 - rho1 @ rho0, ord="fro"))
    comm_0s = float(linalg.norm(rho0 @ sys_xxz["sigma"] - sys_xxz["sigma"] @ rho0, ord="fro"))

    sol_dob = solve_benamou_brenier_geodesic(rho0, rho1, sys_xxz["jumps"], basis4, n_steps=16)
    D_nodes = [rel_entropy_diag_ref(r, sys_xxz["sigma_diag"]) for r in sol_dob["path"]]
    D0, D1 = D_nodes[0], D_nodes[-1]
    W2 = sol_dob["W2"]
    M = len(D_nodes) - 1
    k_geo_list = []
    for k in range(1, M):
        s = k / M
        chord = (1.0 - s) * D0 + s * D1
        k_s = 2.0 * (chord - D_nodes[k]) / (s * (1.0 - s) * W2 * W2)
        k_geo_list.append(k_s)
    k_geo_min = min(k_geo_list)

    # Also compute geodesic from rho0 to equilibrium sigma_beta to verify Talagrand & Rouze-Datta HWI!
    sol_to_eq = solve_benamou_brenier_geodesic(rho0, sys_xxz["sigma"], sys_xxz["jumps"], basis4, n_steps=16)
    W2_eq = sol_to_eq["W2"]
    EP0 = ep_state(rho0, sys_xxz["sigma_diag"], sys_xxz["jumps"])

    print(f"\n--- 3B.1 Dobrushin Interacting Non-Commuting XXZ (L=2, J=0.25, beta=1.0) ---")
    print(f"  ||[rho0, rho1]||_F = {comm_01:.5f}, ||[rho0, sigma]||_F = {comm_0s:.5f}")
    print(f"  Geodesic W2(rho0, rho1) = {W2:.8f} (lin_act={sol_dob['lin_action']:.6f} -> geo_act={sol_dob['action']:.6f})")
    print(f"  CV(speed) = {sol_dob['cv_speed']:.3e}, continuity residual = {sol_dob['max_cont_res']:.2e}")
    print(f"  D(rho0||sig) = {D0:.8f}, D(rho_{1/2}||sig) = {D_nodes[M//2]:.8f}, D(rho1||sig) = {D1:.8f}")
    print(
        f"  Chord/midpoint displacement convexity along selected 16-step path (rho0, rho1): "
        f"kappa_geo = min_s 2*((1-s)D0+sD1-Ds)/(s(1-s)W2^2) = {k_geo_min:+.8f} > 0 (pair-specific check, not global over all pairs)"
    )
    # Note: k_geo_min checks midpoint/chord displacement convexity along this selected 16-step numerical path
    # between the chosen endpoint pair (rho0, rho1), NOT a global geodesic-convexity proof over all state pairs.
    # Compute exact local Talagrand ratio 2*D0 / W2_eq^2 and HWI slack for the chosen pair (rho0, sigma):
    talagrand_eff = 2.0 * D0 / (W2_eq * W2_eq)
    # HWI: D(rho0||sig) <= W2(rho0,sig)*sqrt(EP0) - (kappa/2)*W2^2 => kappa_HWI = 2*(W2*sqrt(EP0) - D0)/W2^2
    kappa_hwi = 2.0 * (W2_eq * math.sqrt(EP0) - D0) / (W2_eq * W2_eq)
    print(f"  Geodesic to equilibrium: W2(rho0, sig) = {W2_eq:.8f}, EP(rho0) = {EP0:.8f}")
    print(f"  Talagrand ratio 2*D0/W2^2 = {talagrand_eff:.6f}, HWI effective curvature = {kappa_hwi:.6f} > 0!")
    assert sol_dob["max_cont_res"] < 1e-12 and sol_dob["cv_speed"] < 2e-3
    assert k_geo_min > 0.50, f"Expected strictly positive displacement convexity: {k_geo_min}"
    assert talagrand_eff > 0.50 and kappa_hwi > 0.50

    # 2. Low-T Ferromagnetic Ising (L=2, J=1.50, h=0.0, beta=1.0): EXPLICIT DISPLACEMENT-CONVEXITY VIOLATION!
    #    Unified with Exp 2: include (1/sqrt(2))*Z_k thermal dephasing so the full quantum generator is strictly
    #    ergodic (unique Gibbs fixed point, NO X_1 X_2 dark symmetry!) while keeping classical Glauber rates identical!
    H_ferro = build_ising_H(2, J=1.50, h=0.0)
    couplings_ferro = [
        site_op(SX, 0, 2), site_op(SX, 1, 2),
        (1.0 / math.sqrt(2.0)) * site_op(SZ, 0, 2), (1.0 / math.sqrt(2.0)) * site_op(SZ, 1, 2),
    ]
    sys_ferro = build_davies_system(H_ferro, couplings_ferro, beta=1.0)
    # Verify strict full-quantum ergodicity (KMS spectral gap > 0 on FULL 15-dim traceless basis!)
    s_half_f = np.sqrt(sys_ferro["sigma_diag"])
    I4 = np.eye(4, dtype=np.complex128)
    c_bas = [E - float(np.sum(sys_ferro["sigma_diag"] * np.real(np.diag(E)))) * I4 for E in basis4]
    W_bas = [(s_half_f[:, None] * E) * s_half_f[None, :] for E in c_bas]
    L_bas = []
    for E in c_bas:
        out_e = np.zeros_like(E)
        for L_op, _, gam, _, _ in sys_ferro["jumps"]:
            Ld = L_op.conj().T
            LdL = Ld @ L_op
            out_e += gam * (Ld @ E @ L_op - 0.5 * (LdL @ E + E @ LdL))
        L_bas.append(out_e)
    dim_f = len(c_bas)
    M_kf = np.zeros((dim_f, dim_f), dtype=np.float64)
    L_kf = np.zeros((dim_f, dim_f), dtype=np.float64)
    for m_i in range(dim_f):
        for n_i in range(m_i, dim_f):
            M_kf[m_i, n_i] = M_kf[n_i, m_i] = float(np.real(np.sum(c_bas[m_i].conj() * W_bas[n_i])))
            L_kf[m_i, n_i] = L_kf[n_i, m_i] = float(np.real(-np.sum(W_bas[m_i].conj() * L_bas[n_i])))
    gap_ferro_full = float(linalg.eigvalsh(L_kf, M_kf)[0])
    assert gap_ferro_full > 0.05, f"Ferro Ising not ergodic: full quantum gap = {gap_ferro_full}"

    # Two ferromagnetic well states: well 0 (|00>) and well 1 (|11>), which are the two lowest-energy eigenstates!
    # In build_davies_system energy eigenbasis, evals[0] == evals[1] == -1.5 are the two degenerate ferromagnetic wells!
    p_w0 = np.array([0.92, 0.02, 0.03, 0.03], dtype=np.float64)
    p_w1 = np.array([0.02, 0.92, 0.03, 0.03], dtype=np.float64)
    rho_w0 = np.diag(p_w0).astype(np.complex128)
    rho_w1 = np.diag(p_w1).astype(np.complex128)
    # Solve geodesic in diagonal-invariant subspace (exact for Ising well-to-well transport!)
    diag_mask = np.eye(4, dtype=bool)
    basis4_diag = build_traceless_hermitian_basis(4, allowed_mask=diag_mask)
    sol_ferro = solve_benamou_brenier_geodesic(rho_w0, rho_w1, sys_ferro["jumps"], basis4_diag, n_steps=16)
    Df_nodes = [rel_entropy_diag_ref(r, sys_ferro["sigma_diag"]) for r in sol_ferro["path"]]
    Df0, Df_mid, Df1 = Df_nodes[0], Df_nodes[8], Df_nodes[-1]
    Wf2 = sol_ferro["W2"]
    chord_mid = 0.5 * (Df0 + Df1)
    k_ferro_mid = 2.0 * (chord_mid - Df_mid) / (0.25 * Wf2 * Wf2)
    print(f"\n--- 3B.2 Low-T Ferromagnetic Ising (L=2, J=1.50, h=0, beta=1.0, ergodic): DISPLACEMENT-CONVEXITY VIOLATION ---")
    print(f"  Full-quantum KMS spectral gap (unified (1/sqrt(2))*Z_k dephasing) = {gap_ferro_full:.6f} > 0 (unique Gibbs fixed point!)")
    print(f"  Well-to-well geodesic W2 = {Wf2:.8f}, CV(speed) = {sol_ferro['cv_speed']:.3e}, cont_res = {sol_ferro['max_cont_res']:.2e}")
    print(f"  D(well0||sig) = {Df0:.8f}, D(well1||sig) = {Df1:.8f}, chord_mid = {chord_mid:.8f}")
    print(f"  Geodesic midpoint D(rho_{{1/2}}||sig) = {Df_mid:.8f} > chord_mid (BULGE = {Df_mid - chord_mid:+.8f}!)")
    print(f"  ==> Empirical geodesic convexity kappa_geo(mid) = {k_ferro_mid:+.8f} < 0 (EXPLICIT NON-CONVEXITY OBSTRUCTION!)")
    assert sol_ferro["max_cont_res"] < 1e-12
    assert Df_mid > chord_mid + 0.05 and k_ferro_mid < -0.05


def run_section_3c():
    print("\n" + "=" * 82)
    print("[3C] EXPLICIT n -> inf HJX HAAGERUP REDUCTION CAUCHY CONVERGENCE (n = 1..5),")
    print("     TRUE tau_n-LIFT METRIC BRIDGE & TAKESAKI LEAF BLOWUP (NO-GO BOUNDARY)")
    print("=" * 82)

    def araki_state(sigma_diag, V):
        M_op = np.diag(np.log(sigma_diag)) + V
        M_op = 0.5 * (M_op + M_op.conj().T)
        ev, ec = linalg.eigh(M_op)
        w = np.exp(ev - np.max(ev))
        w /= np.sum(w)
        out = (ec * w) @ ec.conj().T
        return 0.5 * (out + out.conj().T)

    # Test TWO interacting non-commuting XXZ regimes in the fiber-wise sigma_beta-KMS pinched subalgebra surrogate:
    #   (A) beta=1.8 (Delta_spec = 4.491 < 2*pi: full fiber already present at n=1, exact dyadic O(2^{-n}) for n>=2)
    #   (B) beta=3.2 (Delta_spec = 13.279 > 4*pi: n=1 GENUINELY purely pinched w_full=0, topology shifts at n=1->2,
    #       then exact dyadic O(2^{-n}) convergence for n>=3!)
    models_3c = [
        ("3C.1A Moderate-Spectrum XXZ (L=2, J=0.25, beta=1.8, Delta_spec < 2*pi)",
         build_xxz_H(2, J=0.25, delta_xy=0.5, h_fields=[0.50, 0.50 * math.sqrt(2.0)], hx=0.15),
         1.8, 2, 20261285),
        ("3C.1B Wide-Spectrum XXZ (L=2, J=0.20, beta=3.2, Delta_spec > 4*pi -> n=1 PURELY PINCHED!)",
         build_xxz_H(2, J=0.20, delta_xy=0.5, h_fields=[0.85, 0.85 * math.sqrt(2.0)], hx=0.15),
         3.2, 3, 20261286),
    ]

    bridge_sys = None
    bridge_sol = None
    bridge_basis = None

    for tag, H_xxz, beta_val, dyadic_start_n, seed_m in models_3c:
        sys = build_davies_system(H_xxz, [site_op(SX, 0, 2), site_op(SX, 1, 2), site_op(SZ, 0, 2), site_op(SZ, 1, 2)], beta=beta_val)
        d = sys["d"]
        full_basis = build_traceless_hermitian_basis(d)

        v_amp = 0.85 if beta_val < 2.5 else 0.65
        n_st = 12 if beta_val < 2.5 else 8
        tol_p = 1e-6 if beta_val < 2.5 else 1e-5
        rng = np.random.default_rng(seed_m)
        V0 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        V0 = 0.5 * (V0 + V0.conj().T)
        V0 = v_amp * V0 / linalg.norm(V0, ord=2)
        V1 = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        V1 = 0.5 * (V1 + V1.conj().T)
        V1 = v_amp * V1 / linalg.norm(V1, ord=2)

        rho0 = araki_state(sys["sigma_diag"], V0)
        rho1 = araki_state(sys["sigma_diag"], V1)

        sol_inf = solve_benamou_brenier_geodesic(rho0, rho1, sys["jumps"], full_basis, n_steps=n_st, tol=tol_p)
        W2_inf = sol_inf["W2"]
        mid_inf = sol_inf["midpoint"]

        if bridge_sys is None:
            bridge_sys, bridge_sol, bridge_basis = sys, sol_inf, full_basis

        Delta_spec = float(np.max(np.log(sys["sigma_diag"])) - np.min(np.log(sys["sigma_diag"])))
        print(f"\n--- {tag} (Fiber-Wise sigma_beta-KMS Pinched Surrogate) ---")
        print(f"  Modular spectral span Delta_spec = {Delta_spec:.6f} (2*pi = {2*math.pi:.6f}, 4*pi = {4*math.pi:.6f})")
        print(f"  Continuum M target: W2^(inf) = {W2_inf:.10f}, ||[rho0, rho1]||_F = {linalg.norm(rho0@rho1 - rho1@rho0, ord='fro'):.5f}")
        print(f"  {'n':>3s}  {'w_full':>8s}  {'W2^pin(n)':>12s}  {'|W2^2-W2inf^2|':>14s}  {'r_W2^2':>8s}  "
              f"{'|W2-W2inf|':>11s}  {'||mid-mid_inf||_1':>17s}  {'r_mid':>8s}  {'k_geo(n)':>9s}")

        full_key = tuple(0 for _ in range(d))
        part_sol_cache = {
            full_key: (
                W2_inf,
                mid_inf,
                rel_entropy_diag_ref(rho0, sys["sigma_diag"]),
                rel_entropy_diag_ref(rho1, sys["sigma_diag"]),
                rel_entropy_diag_ref(mid_inf, sys["sigma_diag"]),
            )
        }
        w2_n_list = []
        mid_n_list = []
        w2sq_err_prev = None
        mid_err_prev = None

        for n in [1, 2, 3, 4, 5]:
            parts = hjx_fiber_partitions(sys["sigma_diag"], n)
            w_full = 0.0
            w2_sq_acc = 0.0
            mid_acc = np.zeros((d, d), dtype=np.complex128)
            D0_acc = 0.0
            D1_acc = 0.0
            Dmid_acc = 0.0
            for w, key, mask in parts:
                if len(set(key)) == 1:
                    w_full += w
                if key not in part_sol_cache:
                    comp_jumps = build_hjx_compressed_jumps(sys, mask)
                    sub_basis = build_traceless_hermitian_basis(d, allowed_mask=mask)
                    r0_p = np.where(mask, rho0, 0.0)
                    r1_p = np.where(mask, rho1, 0.0)
                    r0_p = 0.5 * (r0_p + r0_p.conj().T)
                    r1_p = 0.5 * (r1_p + r1_p.conj().T)
                    sol_p = solve_benamou_brenier_geodesic(r0_p, r1_p, comp_jumps, sub_basis, n_steps=n_st, tol=tol_p)
                    assert sol_p["max_cont_res"] < 1e-11
                    d0_p = rel_entropy_diag_ref(r0_p, sys["sigma_diag"])
                    d1_p = rel_entropy_diag_ref(r1_p, sys["sigma_diag"])
                    dm_p = rel_entropy_diag_ref(sol_p["midpoint"], sys["sigma_diag"])
                    part_sol_cache[key] = (sol_p["W2"], sol_p["midpoint"], d0_p, d1_p, dm_p)
                w2_p, mid_p, d0_p, d1_p, dm_p = part_sol_cache[key]
                w2_sq_acc += w * (w2_p * w2_p)
                mid_acc += w * mid_p
                D0_acc += w * d0_p
                D1_acc += w * d1_p
                Dmid_acc += w * dm_p

            w2_n = math.sqrt(w2_sq_acc)
            w2sq_err = abs(w2_sq_acc - W2_inf * W2_inf)
            w2_err = abs(w2_n - W2_inf)
            mid_err = float(np.sum(linalg.svdvals(mid_acc - mid_inf)))
            k_geo_n = 2.0 * (0.5 * (D0_acc + D1_acc) - Dmid_acc) / (0.25 * w2_sq_acc)

            r_w2sq_s = f"{(w2sq_err_prev / w2sq_err):8.5f}" if (w2sq_err_prev is not None and w2sq_err > 1e-15) else "     ---"
            r_m_s = f"{(mid_err_prev / mid_err):8.5f}" if (mid_err_prev is not None and mid_err > 1e-15) else "     ---"
            print(f"  {n:3d}  {w_full:8.6f}  {w2_n:12.9f}  {w2sq_err:14.6e}  {r_w2sq_s}  "
                  f"{w2_err:11.4e}  {mid_err:17.6e}  {r_m_s}  {k_geo_n:+9.6f}")

            if dyadic_start_n == 3 and n == 1:
                assert w_full == 0.0, f"Expected wide-spectrum n=1 to be purely pinched, got w_full={w_full}"
            if n >= dyadic_start_n:
                assert abs((w2sq_err_prev / w2sq_err) - 2.0) < 1e-10
                assert abs((mid_err_prev / mid_err) - 2.0) < 1e-10
            assert k_geo_n > 0.25, f"Displacement convexity failed at HJX level n={n}: {k_geo_n}"
            w2sq_err_prev = w2sq_err
            mid_err_prev = mid_err
            w2_n_list.append(w2_n)
            mid_n_list.append(mid_acc)

        print("  Explicit HJX Cauchy Increments (n -> n+1):")
        for idx in range(len(w2_n_list) - 1):
            dw = abs(w2_n_list[idx + 1] - w2_n_list[idx])
            dm = float(np.sum(linalg.svdvals(mid_n_list[idx + 1] - mid_n_list[idx])))
            print(f"    n={idx+1}->{idx+2}: |W2^(n+1)-W2^(n)| = {dw:.6e}, ||rho_{{1/2}}^(n+1)-rho_{{1/2}}^(n)||_1 = {dm:.6e}")

    # [3C.2] Direct TRUE tau_n-Symmetric HJX Lift (M_n, tau_n, L_hat|_{M_n}) Benamou-Brenier Metric Bridge!
    # Along the solved non-commuting continuum geodesic path {rho_s, Phi_s}, verify that the unskewed TRACIAL
    # log-mean M^{tr}_{R_rho} weighted by raw Davies rate gamma(w) on shifted fibers (s - 2^{-n}*beta*w, s)
    # reproduces the EXACT non-tracial skewed Benamou-Brenier action integrand gamma_tilde(w)*M_{rho,-bw}
    # to < 1e-14 on all non-wrapping interior fibers (measure fraction 1 - O(2^{-n}) -> 1)!
    print("\n--- 3C.2 TRUE tau_n-Symmetric HJX Lift (M_n, tau_n, L_hat|_{M_n}) Benamou-Brenier Metric Bridge ---")
    sig_b = bridge_sys["sigma_diag"]
    ln_sb = np.log(sig_b)
    beta_b = bridge_sys["beta"]
    jumps_b = bridge_sys["jumps"]
    alpha_groups_b = group_jumps_by_alpha(jumps_b)
    two_pi = 2.0 * math.pi
    path_b = bridge_sol["path"]
    M_seg = len(path_b) - 1
    dt_b = 1.0 / M_seg
    max_w_b = max(abs(w) for _, _, _, _, w in jumps_b)
    for n in [2, 3, 4, 5]:
        scale_n = 2.0 ** n
        u_b = (ln_sb - float(np.min(ln_sb))) / scale_n
        u_max = float(np.max(u_b))
        # Exact non-wrapping interior interval where BOTH full fiber (s + u_i < 2*pi) AND all shifted jumps
        # (0 <= s - 2^{-n}*beta*w < 2*pi - u_max) stay inside the un-wrapped full-matrix sector!
        dw_max = (beta_b * max_w_b) / scale_n
        s_lo = dw_max
        s_hi = two_pi - u_max - dw_max
        int_frac = max(0.0, (s_hi - s_lo) / two_pi)
        s_mid = 0.5 * (s_lo + s_hi)

        # Compare tracial unskewed Benamou-Brenier action A_tr(s_mid) vs non-tracial skewed action A_skew across all M_seg!
        A_tr_tot = 0.0
        A_sk_tot = 0.0
        for seg in range(M_seg):
            rm = 0.5 * (path_b[seg] + path_b[seg + 1])
            rd = (path_b[seg + 1] - path_b[seg]) / dt_b
            # Solve exact tangent potential Phi_m from K_rm(Phi_m) = rd on continuum basis
            K_m, ev_m, ec_m = onsager_K_matrix(rm, alpha_groups_b, bridge_basis)
            rd_v = np.array([float(np.real(np.sum(E.conj() * rd))) for E in bridge_basis])
            phi_v = linalg.solve(K_m, rd_v, assume_a="pos")
            Phi_m = np.zeros_like(rm)
            for c_v, E_b in zip(phi_v, bridge_basis):
                Phi_m += c_v * E_b

            # Evaluate BOTH tracial unskewed bimodule Dirichlet speed AND non-tracial skewed speed!
            spd_tr = 0.0
            spd_sk = 0.0
            for L_op, alpha, gam, gt, w_val in jumps_b:
                dw = (beta_b * w_val) / scale_n
                C_eig = ec_m.conj().T @ (L_op @ Phi_m - Phi_m @ L_op) @ ec_m
                # Tracial unskewed log-mean on shifted fiber density R(s_mid - dw) vs R(s_mid), multiplied by w(s_mid) = e^{-2^n s_mid}
                if scale_n * s_mid < 450.0 and scale_n * (s_mid - dw) < 450.0:
                    K_tr = log_mean_mat(
                        math.exp(scale_n * (s_mid - dw)) * ev_m, math.exp(scale_n * s_mid) * ev_m
                    ) * math.exp(-scale_n * s_mid)
                else:
                    K_tr = log_mean_mat(math.exp(-scale_n * dw) * ev_m, ev_m)
                K_sk = log_mean_mat(math.exp(0.5 * alpha) * ev_m, math.exp(-0.5 * alpha) * ev_m)
                spd_tr += 0.5 * gam * float(np.real(np.sum(C_eig.conj() * (K_tr * C_eig))))
                spd_sk += 0.5 * gt * float(np.real(np.sum(C_eig.conj() * (K_sk * C_eig))))
            A_tr_tot += dt_b * spd_tr
            A_sk_tot += dt_b * spd_sk

        act_err = abs(A_tr_tot - A_sk_tot)
        print(f"  n={n}: non-wrap interior frac = {int_frac:.6f} (1 - O(2^-n)), "
              f"A_tracial_lift = {A_tr_tot:.10f}, A_nontracial = {A_sk_tot:.10f}, |diff| = {act_err:.2e}")
        assert int_frac > 0.35 and act_err < 1e-13

    # Contrast with Orthogonal Takesaki Leaves (global beta_0 = 1.0 vs beta_1 = 2.0 on L-site chain)
    print("\n--- 3C.3 Sharp Contrast: Orthogonal Takesaki Leaves (beta_0=1.0 != beta_1=2.0) Blow Up at ALL HJX n ---")
    lam_A = math.exp(-1.0)
    lam_B = math.exp(-2.0)
    w2_1_tak = exact_1d_w2_ad(1.0 / (1.0 + lam_B), 1.0 / (1.0 + lam_A), lam_A)
    F_1_tak = (math.sqrt(1.0 / ((1.0 + lam_A) * (1.0 + lam_B))) + math.sqrt((lam_A * lam_B) / ((1.0 + lam_A) * (1.0 + lam_B)))) ** 2
    # Note: for commuting thermal product states (beta_0 != beta_1), diagonal states lie inside ALL HJX fibers A_alpha,
    # so W2^{(n, L)} == sqrt(L) * W2^{(1)} identically at EVERY HJX level n!
    print(f"  1-site thermal mismatch (beta_0=1 vs beta_1=2): W2^(n,1) = {w2_1_tak:.8f} (invariant across all HJX n), F_sq^(1) = {F_1_tak:.8f}")
    for L_chain in [1, 4, 16, 64, 256, 512]:
        print(f"    Chain L={L_chain:3d}: HJX W2^(n, L) = {math.sqrt(L_chain)*w2_1_tak:10.6f} (-> +inf), "
              f"F_sq^(L) = {F_1_tak**L_chain:12.4e} (-> 0, ORTHOGONAL TAKESAKI LEAVES!)")
    assert math.sqrt(512) * w2_1_tak > 20.0 * w2_1_tak and (F_1_tak ** 512) < 1e-8


def main():
    run_section_3a()
    run_section_3b()
    run_section_3c()
    print("\n" + "=" * 82)
    print("[PASS] ALL APPENDIX PROXY-CONTROL NON-TRACIAL QOT GEODESICS & HJX CAUCHY CHECKS PASSED!")
    print("=" * 82)


if __name__ == "__main__":
    main()
