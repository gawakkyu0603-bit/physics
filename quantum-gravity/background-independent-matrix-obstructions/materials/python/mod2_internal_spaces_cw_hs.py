#!/usr/bin/env python3
"""
Paper 9 Production Module 2 (`mod2_internal_spaces_cw_hs.py`):
  Theorem 3 (10D IKKT 6-Matrix Internal-Space Hierarchy K1..K5,
  1-Loop Coleman-Weinberg Radiative Moduli Lifting & Chiral STr(M^2)=0 Bifurcation,
  including K3(2,1) N=15 spot-check, and Higher-Spin hs Tower 2-Step SK3 Comb CP):
    1. All five 6-matrix internal spaces K1..K5 strictly inside R^6 (13 representations):
       stationarity, Myers 3-form flux, exact 6(N^2-1) x 6(N^2-1) Hessian with centered
       gradient finite-difference cross-check, SU(N) gauge-zero separation, Goldstone vs
       extra non-Goldstone flat moduli, Steinacker Eq. (6.30) UV-finite c_K^2 > 0,
       and 6D internal Dirac KK spectrum.
    2. 1-loop DR-bar Coleman-Weinberg radiative lifting along curved tree-level valleys:
       K2(n=1,2), K3(1,1) (N=8, 6 extra moduli), K5(N=3,4) (3 extra moduli), full
       (M^2/lam, mu_f) radiative phase diagram + exact STr(M^2)=0 chiral bifurcation
       sgn(mu_f * mu_bos) <> 0 + K3(2,1) (N=15, d_su=224, 12 extra moduli) spot-check!
    3. Higher-spin hs tower 2-step SK3 sequential Choi comb CP (unitary positive-metric
       tower vs Lorentzian indefinite-norm hs ghost + exact Fock Stinespring cross-check).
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
from scipy.linalg import eig, eigh, expm
from scipy.optimize import brentq


def herm(A):
    return 0.5 * (A + A.conj().T)


def comm(A, B):
    return A @ B - B @ A


def sun_basis(N):
    basis = []
    for i in range(N):
        for j in range(i + 1, N):
            E1 = np.zeros((N, N), dtype=complex)
            E1[i, j] = E1[j, i] = 1.0 / math.sqrt(2.0)
            E2 = np.zeros((N, N), dtype=complex)
            E2[i, j] = -1j / math.sqrt(2.0)
            E2[j, i] = 1j / math.sqrt(2.0)
            basis.extend([E1, E2])
    for k in range(1, N):
        D = np.zeros((N, N), dtype=complex)
        for i in range(k):
            D[i, i] = 1.0
        D[k, k] = -float(k)
        D /= math.sqrt(float(k * (k + 1)))
        basis.append(D)
    return basis


def su2_spin_j(n):
    j = 0.5 * (n - 1)
    m_vals = np.arange(j, -j - 0.5, -1.0)
    Jp = np.zeros((n, n), dtype=complex)
    for idx in range(n - 1):
        m = m_vals[idx + 1]
        Jp[idx, idx + 1] = math.sqrt(j * (j + 1.0) - m * (m + 1.0))
    Jx = 0.5 * (Jp + Jp.conj().T)
    Jy = -0.5j * (Jp - Jp.conj().T)
    Jz = np.diag(m_vals).astype(complex)
    return [Jx, Jy, Jz]


def build_K1_s2xs2(n1, n2, r1=1.0, r2=1.0):
    J1 = su2_spin_j(n1)
    J2 = su2_spin_j(n2)
    I1 = np.eye(n1, dtype=complex)
    I2 = np.eye(n2, dtype=complex)
    T = [r1 * np.kron(J1[a], I2) for a in range(3)] + [r2 * np.kron(I1, J2[a]) for a in range(3)]
    C = np.zeros((6, 6, 6), dtype=float)
    for offset in [0, 3]:
        for (a, b, c, s) in [(0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1),
                             (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)]:
            C[offset + a, offset + b, offset + c] = float(s)
    return T, C


def gell_mann_su3():
    lams = [
        np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, -1, 0], [0, 0, 0]], dtype=complex),
        np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]], dtype=complex),
        np.array([[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex),
        np.array([[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], dtype=complex),
        np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]], dtype=complex) / math.sqrt(3.0),
    ]
    T = [0.5 * L for L in lams]
    f_abc = np.zeros((8, 8, 8), dtype=float)
    for a in range(8):
        for b in range(8):
            c_mat = comm(T[a], T[b])
            for c in range(8):
                f_abc[a, b, c] = float(np.real(-2j * np.trace(c_mat @ T[c])))
    return T, f_abc


def su3_sym_irrep(n):
    T_fund, f_abc = gell_mann_su3()
    states = []
    for k1 in range(n + 1):
        for k2 in range(n + 1 - k1):
            states.append((k1, k2, n - k1 - k2))
    idx_map = {st: i for i, st in enumerate(states)}
    dim = len(states)
    gens = []
    for A in range(8):
        M = np.zeros((dim, dim), dtype=complex)
        tA = T_fund[A]
        for idx, (k1, k2, k3) in enumerate(states):
            ks = [k1, k2, k3]
            for r in range(3):
                for s in range(3):
                    val = tA[r, s]
                    if abs(val) < 1e-15 or ks[s] == 0:
                        continue
                    ks_new = list(ks)
                    amp = math.sqrt(float(ks_new[s]))
                    ks_new[s] -= 1
                    ks_new[r] += 1
                    amp *= math.sqrt(float(ks_new[r]))
                    M[idx_map[tuple(ks_new)], idx] += val * amp
        gens.append(herm(M))
    return gens, f_abc


def su3_root_projection(gens8, f_abc):
    root_idx = [0, 1, 3, 4, 5, 6]
    T6 = [gens8[i] for i in root_idx]
    C6 = np.zeros((6, 6, 6), dtype=float)
    for ia, a in enumerate(root_idx):
        for ib, b in enumerate(root_idx):
            for ic, c in enumerate(root_idx):
                C6[ia, ib, ic] = f_abc[a, b, c]
    return T6, C6


def build_K2_cp2(n):
    gens8, f_abc = su3_sym_irrep(n)
    return su3_root_projection(gens8, f_abc)


def build_K3_flag(n1, n2):
    _, f_abc = gell_mann_su3()
    if (n1, n2) == (1, 1):
        gens8 = [herm(-1j * f_abc[a].astype(complex)) for a in range(8)]
    elif (n1, n2) == (2, 1):
        g20, _ = su3_sym_irrep(2)
        g10, _ = su3_sym_irrep(1)
        g01 = [-m.conj() for m in g10]
        I6 = np.eye(6, dtype=complex)
        I3 = np.eye(3, dtype=complex)
        g_prod = [np.kron(g20[a], I3) + np.kron(I6, g01[a]) for a in range(8)]
        C2 = sum(m @ m for m in g_prod)
        evals, evecs = eigh(herm(C2))
        mask15 = np.abs(evals - 16.0 / 3.0) < 1e-8
        assert int(np.sum(mask15)) == 15
        V15 = evecs[:, mask15]
        gens8 = [herm(V15.conj().T @ m @ V15) for m in g_prod]
    else:
        raise ValueError(f"Unsupported (n1, n2) = {(n1, n2)}")
    return su3_root_projection(gens8, f_abc)


def build_K4_s4(n):
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    gam = [
        np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz),
        np.kron(sy, I2), np.kron(sz, I2),
    ]
    if n == 1:
        T = [0.5 * g for g in gam] + [np.zeros((4, 4), dtype=complex)]
    elif n == 2:
        vecs = []
        for i in range(4):
            for j in range(i, 4):
                v = np.zeros(16, dtype=complex)
                if i == j:
                    v[4 * i + i] = 1.0
                else:
                    v[4 * i + j] = 1.0 / math.sqrt(2.0)
                    v[4 * j + i] = 1.0 / math.sqrt(2.0)
                vecs.append(v)
        P_sym = np.column_stack(vecs)
        I4 = np.eye(4, dtype=complex)
        T = [herm(P_sym.conj().T @ (0.5 * (np.kron(g, I4) + np.kron(I4, g))) @ P_sym) for g in gam]
        T.append(np.zeros((10, 10), dtype=complex))
    else:
        raise ValueError(n)
    C_emp = np.zeros((6, 6, 6), dtype=float)
    for a in range(6):
        for b in range(6):
            cab = comm(T[a], T[b])
            for c in range(6):
                C_emp[a, b, c] = float(np.real(1j * np.trace(cab @ T[c])))
    assert float(np.max(np.abs(C_emp))) < 1e-13
    return T, np.zeros((6, 6, 6), dtype=float)


def build_K5_t2_in_t3(m):
    # Diagonally embedded 2D fuzzy torus T^2_N inside (S^1)^3 \subset R^6:
    # U1 U2 = exp(-2 pi i / m) U2 U1 and U3 = exp(-i pi / m) U1^\dagger U2^\dagger
    # enforces U1 U2 U3 = exp(-3 pi i / m) I (classical constraint theta_1+theta_2+theta_3 = 0 mod 2pi).
    q = np.exp(2j * math.pi / m)
    U1 = np.diag([q ** k for k in range(m)]).astype(complex)
    U2 = np.zeros((m, m), dtype=complex)
    for k in range(m):
        U2[k, (k + 1) % m] = 1.0
    U3 = np.exp(-1j * math.pi / m) * (U1.conj().T @ U2.conj().T)
    assert np.allclose(U1 @ U2, np.conj(q) * (U2 @ U1), atol=1e-12)
    assert np.allclose(U2 @ U3, np.conj(q) * (U3 @ U2), atol=1e-12)
    assert np.allclose(U3 @ U1, np.conj(q) * (U1 @ U3), atol=1e-12)
    assert np.allclose(U1 @ U2 @ U3, np.exp(-3j * math.pi / m) * np.eye(m, dtype=complex), atol=1e-12)
    T = []
    for Ua in [U1, U2, U3]:
        T.append(herm(0.5 * (Ua + Ua.conj().T)))
        T.append(herm(-0.5j * (Ua - Ua.conj().T)))
    C = np.zeros((6, 6, 6), dtype=float)
    for a in range(6):
        for b in range(6):
            cab = comm(T[a], T[b])
            for c in range(6):
                C[a, b, c] = float(np.real(1j * np.trace(cab @ T[c])))
    cmax = float(np.max(np.abs(C)))
    assert cmax > 1e-10
    C /= cmax
    return T, C


def eval_potential(T, M2_vec, mu, C):
    v_ym = 0.0
    for a in range(6):
        for b in range(a + 1, 6):
            cab = comm(T[a], T[b])
            v_ym += -0.5 * float(np.real(np.trace(cab @ cab)))
    v_mass = 0.5 * sum(M2_vec[a] * float(np.real(np.trace(T[a] @ T[a]))) for a in range(6))
    v_myers = 0.0
    if abs(mu) > 0.0:
        for a in range(6):
            for b in range(6):
                for c in range(6):
                    if abs(C[a, b, c]) > 1e-15:
                        v_myers += (1j * mu / 3.0) * C[a, b, c] * np.trace(T[a] @ T[b] @ T[c])
    return float(np.real(v_ym + v_mass + v_myers))


def eval_eom_grad(T, M2_vec, mu, C):
    grads = []
    for a in range(6):
        g = sum(comm(T[b], comm(T[b], T[a])) for b in range(6))
        g = g + M2_vec[a] * T[a]
        if abs(mu) > 0.0:
            my = np.zeros_like(T[a])
            for b in range(6):
                for c in range(6):
                    if abs(C[a, b, c]) > 1e-15:
                        my += 1j * mu * C[a, b, c] * (T[b] @ T[c])
            g = g + my
        grads.append(herm(g))
    return grads


def build_exact_hessian_and_kk(T, M2_vec, mu, C, verify_fd=True, return_evecs=False):
    N = T[0].shape[0]
    basis = sun_basis(N)
    d_su = len(basis)
    dim_tot = 6 * d_su

    T_comm = [[comm(T[a], T[b]) for b in range(6)] for a in range(6)]
    B_mat = np.array([EI.T.ravel() for EI in basis], dtype=complex)

    H = np.zeros((dim_tot, dim_tot), dtype=float)
    for b in range(6):
        for J, EJ in enumerate(basis):
            col = b * d_su + J
            box_EJ = sum(comm(T[c], comm(T[c], EJ)) for c in range(6))
            for a in range(6):
                dga = comm(EJ, T_comm[b][a]) + comm(T[b], comm(EJ, T[a]))
                if a == b:
                    dga = dga + box_EJ + M2_vec[a] * EJ
                if abs(mu) > 0.0:
                    my = np.zeros((N, N), dtype=complex)
                    for c in range(6):
                        if abs(C[a, b, c]) > 1e-15:
                            my += 1j * mu * C[a, b, c] * comm(EJ, T[c])
                    dga = dga + my
                H[a * d_su : (a + 1) * d_su, col] = np.real(B_mat @ dga.ravel())

    sym_err = float(np.max(np.abs(H - H.T)))
    H = 0.5 * (H + H.T)

    fd_rel_err = 0.0
    if verify_fd:
        rng = np.random.default_rng(20260910 + N)
        u = rng.standard_normal(dim_tot)
        u /= np.linalg.norm(u)
        eps = 1e-6
        phi = [sum(u[a * d_su + I] * basis[I] for I in range(d_su)) for a in range(6)]
        Tp = [T[a] + eps * phi[a] for a in range(6)]
        Tm = [T[a] - eps * phi[a] for a in range(6)]
        gp = eval_eom_grad(Tp, M2_vec, mu, C)
        gm = eval_eom_grad(Tm, M2_vec, mu, C)
        Hu_fd = np.zeros(dim_tot, dtype=float)
        for a in range(6):
            dg_a = (gp[a] - gm[a]) / (2.0 * eps)
            Hu_fd[a * d_su : (a + 1) * d_su] = np.real(B_mat @ dg_a.ravel())
        Hu_an = H @ u
        fd_rel_err = float(np.linalg.norm(Hu_fd - Hu_an) / max(np.linalg.norm(Hu_an), 1.0))

    G_mat = np.zeros((dim_tot, d_su), dtype=float)
    for J, EJ in enumerate(basis):
        for a in range(6):
            ga = 1j * comm(EJ, T[a])
            G_mat[a * d_su : (a + 1) * d_su, J] = np.real(B_mat @ ga.ravel())
    U_g, s_g, _ = np.linalg.svd(G_mat, full_matrices=True)
    n_gauge = int(np.sum(s_g > 1e-10))
    Q_gauge = U_g[:, :n_gauge]
    Q_phys = U_g[:, n_gauge:]

    gauge_zero_err = float(np.linalg.norm(H @ Q_gauge, ord="fro")) if n_gauge > 0 else 0.0
    H_phys = 0.5 * ((Q_phys.T @ H @ Q_phys) + (Q_phys.T @ H @ Q_phys).T)
    if return_evecs:
        eigs_phys, evecs_phys = eigh(H_phys)
    else:
        eigs_phys = eigh(H_phys, eigvals_only=True)
        evecs_phys = None

    Box_mat = np.zeros((d_su, d_su), dtype=float)
    for J, EJ in enumerate(basis):
        bEJ = sum(comm(T[a], comm(T[a], EJ)) for a in range(6))
        Box_mat[:, J] = np.real(B_mat @ bEJ.ravel())
    Box_mat = 0.5 * (Box_mat + Box_mat.T)
    eigs_box, evecs_box = eigh(Box_mat)

    res = {
        "N": N, "dim_su": d_su, "dim_tot": dim_tot,
        "n_gauge": n_gauge, "n_phys": int(Q_phys.shape[1]),
        "sym_err": sym_err, "fd_rel_err": fd_rel_err, "gauge_zero_err": gauge_zero_err,
        "eigs_phys": eigs_phys, "eigs_box": eigs_box, "evecs_box": evecs_box,
    }
    if return_evecs:
        res["Q_phys"] = Q_phys
        res["evecs_phys"] = evecs_phys
        res["B_mat"] = B_mat
    return res


def analyze_goldstone_moduli(T, C, hm_with_evecs):
    d_su = hm_with_evecs["dim_su"]
    dim_tot = hm_with_evecs["dim_tot"]
    Q_phys = hm_with_evecs["Q_phys"]
    B_mat = hm_with_evecs["B_mat"]
    ev = hm_with_evecs["eigs_phys"]
    evec = hm_with_evecs["evecs_phys"]
    zmask = np.abs(ev) < 1e-7
    n_mod = int(np.sum(zmask))
    Z_full = Q_phys @ evec[:, zmask]

    so6_basis = []
    for i in range(6):
        for j in range(i + 1, 6):
            A = np.zeros((6, 6), dtype=float)
            A[i, j] = 1.0
            A[j, i] = -1.0
            so6_basis.append(A)
    L_mat = np.column_stack([
        (np.einsum("ad,dbc->abc", A, C) + np.einsum("bd,adc->abc", A, C) + np.einsum("cd,abd->abc", A, C)).ravel()
        for A in so6_basis
    ])
    _, s_c, Vt_c = np.linalg.svd(L_mat, full_matrices=True)
    stab_vecs = Vt_c[s_c < 1e-10]
    stab_dim = int(stab_vecs.shape[0])

    gold_cols = []
    for sv in stab_vecs:
        A = sum(sv[k] * so6_basis[k] for k in range(15))
        vec = np.zeros(dim_tot, dtype=float)
        for a in range(6):
            dTa = sum(A[a, b] * T[b] for b in range(6))
            vec[a * d_su : (a + 1) * d_su] = np.real(B_mat @ dTa.ravel())
        gold_cols.append(Q_phys @ (Q_phys.T @ vec))
    G_gold = np.column_stack(gold_cols) if gold_cols else np.zeros((dim_tot, 0))
    Ug, sg, _ = np.linalg.svd(G_gold, full_matrices=False) if G_gold.shape[1] > 0 else (np.zeros((dim_tot, 0)), np.array([]), None)
    n_gold = int(np.sum(sg > 1e-9))
    Q_gold = Ug[:, :n_gold]

    ov_svs = [float(x) for x in np.linalg.svd(Q_gold.T @ Z_full, compute_uv=False)] if (n_gold > 0 and n_mod > 0) else []
    min_gold_overlap = float(min(ov_svs)) if len(ov_svs) == n_gold and n_gold > 0 else 0.0
    return {
        "C_stabilizer_dim_in_so6": stab_dim,
        "n_goldstone_modes": n_gold,
        "n_total_moduli": n_mod,
        "n_extra_non_goldstone_moduli": n_mod - n_gold,
        "goldstone_overlap_min_sv": min_gold_overlap,
    }


def _gam6_matrices():
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    return [
        np.kron(sx, np.kron(sx, sx)),
        np.kron(sx, np.kron(sx, sy)),
        np.kron(sx, np.kron(sx, sz)),
        np.kron(sx, np.kron(sy, I2)),
        np.kron(sx, np.kron(sz, I2)),
        np.kron(sy, np.kron(I2, I2)),
    ]


def compute_dirac_kk_spectrum(T, C=None, mu_f=0.0, return_chiral=False):
    N = T[0].shape[0]
    basis = sun_basis(N)
    d_su = len(basis)
    gam6 = _gam6_matrices()
    B_mat = np.array([EI.T.ravel() for EI in basis], dtype=complex)
    D_K = np.zeros((8 * d_su, 8 * d_su), dtype=complex)
    for a in range(6):
        ad_a = np.zeros((d_su, d_su), dtype=complex)
        for J, EJ in enumerate(basis):
            ad_a[:, J] = B_mat @ comm(T[a], EJ).ravel()
        D_K += np.kron(gam6[a], ad_a)
    if C is not None and abs(mu_f) > 0.0:
        M_f = np.zeros((8, 8), dtype=complex)
        for a in range(6):
            for b in range(6):
                for c in range(6):
                    if abs(C[a, b, c]) > 1e-15:
                        M_f += (1j * mu_f / 6.0) * C[a, b, c] * (gam6[a] @ gam6[b] @ gam6[c])
        D_K += np.kron(herm(M_f), np.eye(d_su, dtype=complex))
    D_K = herm(D_K)
    eigs_D = eigh(D_K, eigvals_only=True)
    if return_chiral:
        # 6D chirality Gamma_7 = i * gamma_0..gamma_5 = diag(+I_4, -I_4) x I_{d_su}
        assert abs(mu_f) == 0.0
        diag_blk_err = max(
            float(np.max(np.abs(D_K[: 4 * d_su, : 4 * d_su]))),
            float(np.max(np.abs(D_K[4 * d_su :, 4 * d_su :]))),
        )
        assert diag_blk_err < 1e-13
        D_plus = D_K[4 * d_su :, : 4 * d_su]
        D_minus = D_K[: 4 * d_su, 4 * d_su :]
        eigs_p2 = eigh(herm(D_plus.conj().T @ D_plus), eigvals_only=True)
        eigs_m2 = eigh(herm(D_minus.conj().T @ D_minus), eigvals_only=True)
        n_plus = int(np.sum(eigs_p2 <= 1e-9))
        n_minus = int(np.sum(eigs_m2 <= 1e-9))
        return eigs_D ** 2, n_plus, n_minus
    return eigs_D ** 2


def compute_myers_fermion_mass_trace_sq(C):
    gam6 = _gam6_matrices()
    M_f = np.zeros((8, 8), dtype=complex)
    for a in range(6):
        for b in range(6):
            for c in range(6):
                if abs(C[a, b, c]) > 1e-15:
                    M_f += (1j / 6.0) * C[a, b, c] * (gam6[a] @ gam6[b] @ gam6[c])
    M_f = herm(M_f)
    return float(np.real(np.trace(M_f @ M_f)))


def audit_internal_spaces_K1_to_K5():
    candidates = [
        ("K1_S2xS2_(2,2)", build_K1_s2xs2(2, 2)),
        ("K1_S2xS2_(3,2)", build_K1_s2xs2(3, 2)),
        ("K1_S2xS2_(3,3)", build_K1_s2xs2(3, 3)),
        ("K2_PiCP2_n1_(N=3)", build_K2_cp2(1)),
        ("K2_PiCP2_n2_(N=6)", build_K2_cp2(2)),
        ("K2_PiCP2_n3_(N=10)", build_K2_cp2(3)),
        ("K3_PiFlag_(1,1)_(N=8)", build_K3_flag(1, 1)),
        ("K3_PiFlag_(2,1)_(N=15)", build_K3_flag(2, 1)),
        ("K4_S4_n1_(N=4)", build_K4_s4(1)),
        ("K4_S4_n2_(N=10)", build_K4_s4(2)),
        ("K5_T2_in_T3_(N=3)", build_K5_t2_in_t3(3)),
        ("K5_T2_in_T3_(N=4)", build_K5_t2_in_t3(4)),
        ("K5_T2_in_T3_(N=5)", build_K5_t2_in_t3(5)),
    ]

    summary = {}
    for name, (T_raw, C) in candidates:
        lam_vals = []
        myers_vals = []
        for a in range(6):
            norm_a = float(np.linalg.norm(T_raw[a], "fro"))
            if norm_a < 1e-12:
                continue
            bTa = sum(comm(T_raw[b], comm(T_raw[b], T_raw[a])) for b in range(6))
            lam_a = float(np.real(np.trace(T_raw[a] @ bTa))) / (norm_a ** 2)
            resid_a = float(np.linalg.norm(bTa - lam_a * T_raw[a], "fro")) / norm_a
            assert resid_a < 1e-11
            lam_vals.append(lam_a)

            my_a = np.zeros_like(T_raw[a])
            for b in range(6):
                for c in range(6):
                    if abs(C[a, b, c]) > 1e-15:
                        my_a += 1j * C[a, b, c] * (T_raw[b] @ T_raw[c])
            c_m = float(np.real(np.trace(T_raw[a] @ my_a))) / (norm_a ** 2)
            resid_m = float(np.linalg.norm(my_a - c_m * T_raw[a], "fro")) / norm_a
            myers_vals.append((c_m, resid_m))

        lam_vec = float(np.mean(lam_vals))
        lam_spread = float(max(lam_vals) - min(lam_vals))
        c_myers = float(np.mean([v[0] for v in myers_vals]))
        myers_resid = float(max(v[1] for v in myers_vals))

        M2_cent = [-lam_vec] * 6
        eom_cent = max(float(np.linalg.norm(g, "fro")) for g in eval_eom_grad(T_raw, M2_cent, 0.0, C))
        hess_cent = build_exact_hessian_and_kk(T_raw, M2_cent, 0.0, C, verify_fd=True)
        ev_c = hess_cent["eigs_phys"]
        n_tach_cent = int(np.sum(ev_c < -1e-7))
        n_zero_cent = int(np.sum(np.abs(ev_c) <= 1e-7))
        min_ev_cent = float(ev_c[0])

        myers_scan = []
        goldstone_info = None
        m0_1loop_info = None
        if abs(c_myers) > 1e-10 and myers_resid < 1e-10:
            ratios_to_scan = [-1.0, -0.5, 0.0, 0.25, 0.5, 0.70, 0.72, 0.75, 0.8, 0.9, 1.0, 2.0]
            if hess_cent["N"] >= 15:
                ratios_to_scan = [-0.5, 0.0, 0.25, 0.5, 0.70, 0.72, 0.75, 1.0]
            for ratio_m2 in ratios_to_scan:
                m2_val = ratio_m2 * lam_vec
                mu_val = -(lam_vec + m2_val) / c_myers
                M2_v = [m2_val] * 6
                eom_m = max(float(np.linalg.norm(g, "fro")) for g in eval_eom_grad(T_raw, M2_v, mu_val, C))
                need_ev = (ratio_m2 == 0.5)
                hm = build_exact_hessian_and_kk(T_raw, M2_v, mu_val, C, verify_fd=(ratio_m2 == 0.5), return_evecs=need_ev)
                evm = hm["eigs_phys"]
                if need_ev:
                    goldstone_info = analyze_goldstone_moduli(T_raw, C, hm)
                if ratio_m2 == 0.0:
                    m0_1loop_info = {"eigs_phys_over_lam": evm / lam_vec}
                myers_scan.append({
                    "M2_over_lam": ratio_m2,
                    "mu": float(mu_val),
                    "eom_err": eom_m,
                    "n_tachyons": int(np.sum(evm < -1e-7)),
                    "n_moduli": int(np.sum(np.abs(evm) <= 1e-7)),
                    "min_eig_over_lam": float(evm[0] / lam_vec),
                    "max_eig_over_lam": float(evm[-1] / lam_vec),
                    "fd_rel_err": float(hm["fd_rel_err"]) if ratio_m2 == 0.5 else None,
                })

        aniso_info = None
        if name.startswith("K4_S4"):
            M2_aniso = [-lam_vec] * 5 + [2.0 * lam_vec]
            eom_an = max(float(np.linalg.norm(g, "fro")) for g in eval_eom_grad(T_raw, M2_aniso, 0.0, C))
            han = build_exact_hessian_and_kk(T_raw, M2_aniso, 0.0, C, verify_fd=True)
            eva = han["eigs_phys"]
            han_inf = build_exact_hessian_and_kk(T_raw, [-lam_vec] * 5 + [100.0 * lam_vec], 0.0, C, verify_fd=False)
            evi = han_inf["eigs_phys"]
            aniso_info = {
                "eom_err": eom_an,
                "M9_2lam_n_tachyons": int(np.sum(eva < -1e-7)),
                "M9_2lam_min_eig_over_lam": float(eva[0] / lam_vec),
                "M9_100lam_n_tachyons": int(np.sum(evi < -1e-7)),
                "M9_100lam_min_eig_over_lam": float(evi[0] / lam_vec),
                "M9_100lam_n_moduli": int(np.sum(np.abs(evi) <= 1e-7)),
            }

        eigs_box = hess_cent["eigs_box"]
        evecs_box = hess_cent["evecs_box"]
        nz_mask = eigs_box > 1e-9
        nz_box = eigs_box[nz_mask]
        n_box_zero = int(np.sum(~nz_mask))
        inv_box_trace_norm = float(np.sum(lam_vec / nz_box)) if len(nz_box) > 0 else 0.0
        cK2_eq630_uniform = float((math.pi ** 2 / 8.0) * inv_box_trace_norm)

        basis_k = sun_basis(hess_cent["N"])
        F_comms = [comm(T_raw[a], T_raw[b]) for a in range(6) for b in range(a + 1, 6)]
        cK2_eq630_F_weighted = 0.0
        for idx_l in np.where(nz_mask)[0]:
            mu_l2 = float(eigs_box[idx_l] / lam_vec)
            v_l = evecs_box[:, idx_l]
            Y_l = sum(v_l[I] * basis_k[I] for I in range(len(basis_k)))
            C_l_sq = sum(float(np.linalg.norm(comm(Fab, Y_l), "fro") ** 2) for Fab in F_comms) / (lam_vec ** 2)
            cK2_eq630_F_weighted += (math.pi ** 2 / 8.0) * (C_l_sq / mu_l2)

        steinacker_eq630_induced_GN = {
            "cK2_eq630_uniform_CL1": cK2_eq630_uniform,
            "cK2_eq630_F_curvature_weighted": float(cK2_eq630_F_weighted),
            "inv_box_trace_norm": inv_box_trace_norm,
            "strictly_positive": bool(cK2_eq630_uniform > 0.0 and cK2_eq630_F_weighted > 0.0),
        }

        eigs_D2, n_ferm_plus, n_ferm_minus = compute_dirac_kk_spectrum(T_raw, return_chiral=True)
        n_ferm_zero = int(np.sum(eigs_D2 <= 1e-9))
        str_m2_pure_ym = float(8.0 * np.sum(eigs_box) - np.sum(eigs_D2))
        curv_ferm_excess = float((np.sum(eigs_D2 ** 2) - 8.0 * np.sum(eigs_box ** 2)) / (lam_vec ** 2 * len(eigs_box)))

        cw_supertraces_m0 = None
        if m0_1loop_info is not None:
            ev_p0 = m0_1loop_info["eigs_phys_over_lam"]
            ev_b0 = eigs_box / lam_vec
            ev_f0 = eigs_D2 / lam_vec

            def _xlnx(arr):
                pos = arr[arr > 1e-10]
                return float(np.sum(pos * np.log(pos)))

            def _x2lnx(arr):
                pos = arr[arr > 1e-10]
                return float(np.sum((pos ** 2) * np.log(pos)))

            str_m2_ln = _xlnx(ev_p0) + 3.0 * _xlnx(ev_b0) - _xlnx(ev_f0)
            # Cross-check 10D bosonic d.o.f. equivalence at M^2=0: (6 BGF + 2 Box) == (5 phys + 3 Box)
            b_m0 = sun_basis(hess_cent["N"])
            B_m0 = np.array([E.conj().ravel() for E in b_m0], dtype=complex)
            mu_m0 = -lam_vec / c_myers
            ev_bgf0, ev_box0 = _eval_bgf_bosonic_spectra(T_raw, [0.0] * 6, mu_m0, C, b_m0, B_m0)
            bgf_vs_phys_str2_err = abs(
                (float(np.sum(ev_bgf0)) + 2.0 * float(np.sum(ev_box0)))
                - (float(np.sum(ev_p0 * lam_vec)) + 3.0 * float(np.sum(eigs_box)))
            )
            cw_supertraces_m0 = {
                "STr_M2_at_M2eq0_err": float(np.sum(ev_p0) + 3.0 * np.sum(ev_b0) - np.sum(ev_f0)),
                "bgf_6plus2_vs_phys_5plus3_M2eq0_err": float(bgf_vs_phys_str2_err),
                "STr_M2_ln_M2": str_m2_ln,
                "neg_STr_M2_ln_M2": -str_m2_ln,
                "CW_STr_M4_ln_M2": _x2lnx(ev_p0) + 3.0 * _x2lnx(ev_b0) - _x2lnx(ev_f0),
            }

        summary[name] = {
            "N": hess_cent["N"],
            "n_gauge": hess_cent["n_gauge"],
            "n_phys": hess_cent["n_phys"],
            "lam_vec": lam_vec,
            "lam_spread": lam_spread,
            "c_myers": c_myers,
            "myers_eom_resid": myers_resid,
            "centrifugal_eom_err": eom_cent,
            "centrifugal_fd_rel_err": hess_cent["fd_rel_err"],
            "centrifugal_gauge_zero_err": hess_cent["gauge_zero_err"],
            "centrifugal_n_tachyons": n_tach_cent,
            "centrifugal_n_moduli": n_zero_cent,
            "centrifugal_min_eig_over_lam": float(min_ev_cent / lam_vec),
            "myers_scan": myers_scan,
            "goldstone_moduli_at_M2_0p5": goldstone_info,
            "aniso_info": aniso_info,
            "kk_box_zeros": n_box_zero,
            "kk_box_min_nz_over_lam": float(np.min(nz_box) / lam_vec) if len(nz_box) > 0 else None,
            "kk_box_max_over_lam": float(np.max(nz_box) / lam_vec) if len(nz_box) > 0 else None,
            "kk_dirac_zeros": n_ferm_zero,
            "dirac_zero_n_plus": n_ferm_plus,
            "dirac_zero_n_minus": n_ferm_minus,
            "dirac_chiral_index": int(n_ferm_plus - n_ferm_minus),
            "steinacker_eq630_induced_GN": steinacker_eq630_induced_GN,
            "kk_STr_M2_pure_YM_err": str_m2_pure_ym,
            "kk_curv_ferm_excess_F2": curv_ferm_excess,
            "cw_1loop_supertraces_at_M2_0": cw_supertraces_m0,
        }
    return summary


def _mod_rank_int64(mat_int, p):
    # Exact rank over F_p using vectorized int64 Gaussian elimination (p <= 1000033, n <= 800 => no int64 overflow).
    A = np.array(mat_int, dtype=np.int64) % p
    m, n = A.shape
    row = 0
    for col in range(n):
        if row >= m:
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        piv = row + int(nz[0])
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv_p = pow(int(A[row, col]), p - 2, p)
        A[row, col:] = (A[row, col:] * inv_p) % p
        if row + 1 < m:
            factors = A[row + 1 :, col]
            mask = factors != 0
            if np.any(mask):
                sub_rows = np.nonzero(mask)[0] + (row + 1)
                A[sub_rows, col:] = (A[sub_rows, col:] - factors[mask, None] * A[row, col:]) % p
        row += 1
    return row


def _exact_jordan_nullities_over_fp(M_mat, C_constr, G_quot, scale_int=16, check_iOm=False, Om=1.0):
    # Exact nullities on the physical quotient ker(C_constr) / im(G_quot) cross-checked over two primes.
    d_full = M_mat.shape[0]
    M_int = np.rint(scale_int * M_mat).astype(np.int64)
    C_int = np.rint(scale_int * C_constr).astype(np.int64)
    G_int = np.rint(scale_int * G_quot).astype(np.int64)
    err_int = max(
        float(np.max(np.abs(scale_int * M_mat - M_int))),
        float(np.max(np.abs(scale_int * C_constr - C_int))),
        float(np.max(np.abs(scale_int * G_quot - G_int))) if G_int.size else 0.0,
    )
    assert err_int < 1e-11, f"Non-integer scaled operator: max_err={err_int}"
    Om_sq_int = int(round((scale_int ** 2) * (Om ** 2)))
    if check_iOm:
        assert abs((scale_int ** 2) * (Om ** 2) - Om_sq_int) < 1e-10

    prime_results = []
    for p in (1000003, 1000033):
        # Compute basis of ker(C_int) mod p via RREF
        A = C_int.copy() % p
        m_c, n_c = A.shape
        piv_cols = []
        row = 0
        for col in range(n_c):
            if row >= m_c:
                break
            nz = np.nonzero(A[row:, col])[0]
            if len(nz) == 0:
                continue
            piv = row + int(nz[0])
            if piv != row:
                A[[row, piv]] = A[[piv, row]]
            inv_p = pow(int(A[row, col]), p - 2, p)
            A[row, :] = (A[row, :] * inv_p) % p
            other = np.nonzero(A[:, col])[0]
            other = other[other != row]
            if len(other) > 0:
                A[other, :] = (A[other, :] - A[other, col : col + 1] * A[row, :]) % p
            piv_cols.append(col)
            row += 1
        piv_set = set(piv_cols)
        free_cols = [c for c in range(n_c) if c not in piv_set]
        d_ker = len(free_cols)
        K_bas = np.zeros((n_c, d_ker), dtype=np.int64)
        for idx_f, fc in enumerate(free_cols):
            K_bas[fc, idx_f] = 1
            for r_idx, pc in enumerate(piv_cols):
                K_bas[pc, idx_f] = (-A[r_idx, fc]) % p
        assert np.all((C_int % p @ K_bas) % p == 0)

        # Restrict M_int to K_bas: since M(K_bas) subset K_bas, solve K_bas @ M_ker = M_int @ K_bas using free_cols rows!
        # Because K_bas[free_cols, :] == I_{d_ker}, M_ker == (M_int @ K_bas)[free_cols, :] mod p!
        MK = (M_int % p @ K_bas) % p
        M_ker = MK[free_cols, :] % p
        assert np.all((K_bas @ M_ker - MK) % p == 0)

        # Express G_int columns inside K_bas via G_ker = G_int[free_cols, :] mod p
        if G_int.size > 0:
            G_ker = G_int[free_cols, :] % p
            assert np.all((K_bas @ G_ker - (G_int % p)) % p == 0)
            # Extract independent columns of G_ker and extend to a basis [B_g | B_phys] of F_p^{d_ker}
            # Simple column pivot selection via transpose RREF
            r_g = _mod_rank_int64(G_ker, p)
            # Build quotient basis: pick pivot rows of G_ker^T -> use standard linear complement
            Gt = G_ker.T.copy() % p
            g_piv_cols = []
            r_cur = 0
            for col in range(d_ker):
                if r_cur >= Gt.shape[0]:
                    break
                nz = np.nonzero(Gt[r_cur:, col])[0]
                if len(nz) == 0:
                    continue
                piv = r_cur + int(nz[0])
                if piv != r_cur:
                    Gt[[r_cur, piv]] = Gt[[piv, r_cur]]
                inv_p = pow(int(Gt[r_cur, col]), p - 2, p)
                Gt[r_cur, :] = (Gt[r_cur, :] * inv_p) % p
                other = np.nonzero(Gt[:, col])[0]
                other = other[other != r_cur]
                if len(other) > 0:
                    Gt[other, :] = (Gt[other, :] - Gt[other, col : col + 1] * Gt[r_cur, :]) % p
                g_piv_cols.append(col)
                r_cur += 1
            assert len(g_piv_cols) == r_g
            g_piv_set = set(g_piv_cols)
            q_cols = [c for c in range(d_ker) if c not in g_piv_set]
            # Quotient projection matrix P_q (d_phys x d_ker): rows kill im(G_ker) = rowspace(Gt[:r_g])
            # Specifically, for each q in q_cols, e_q^T - sum_{i} Gt[i, q] e_{g_piv_cols[i]}^T kills im(G_ker)!
            d_phys = len(q_cols)
            P_q = np.zeros((d_phys, d_ker), dtype=np.int64)
            for idx_q, qc in enumerate(q_cols):
                P_q[idx_q, qc] = 1
                for i_g, gp in enumerate(g_piv_cols):
                    P_q[idx_q, gp] = (-Gt[i_g, qc]) % p
            assert np.all((P_q @ G_ker) % p == 0)
            # Lift L_q (d_ker x d_phys): columns are standard basis vectors e_{qc}
            # Induced quotient operator A_q = P_q @ M_ker @ L_q (check M_ker(im G) subset im G first!)
            assert np.all((P_q @ (M_ker @ G_ker % p)) % p == 0)
            A_q = (P_q @ M_ker[:, q_cols]) % p
        else:
            d_phys = d_ker
            A_q = M_ker

        A2 = (A_q @ A_q) % p
        A3 = (A2 @ A_q) % p
        k1 = d_phys - _mod_rank_int64(A_q, p)
        k2 = d_phys - _mod_rank_int64(A2, p)
        k3 = d_phys - _mod_rank_int64(A3, p)
        rec = {"d_phys": d_phys, "ker_A": k1, "ker_A2": k2, "ker_A3": k3}
        if check_iOm:
            B1 = (A2 + (Om_sq_int % p) * np.eye(d_phys, dtype=np.int64)) % p
            B2 = (B1 @ B1) % p
            rec["ker_A2_plus_Om2"] = d_phys - _mod_rank_int64(B1, p)
            rec["ker_A2_plus_Om2_sq"] = d_phys - _mod_rank_int64(B2, p)
        prime_results.append(rec)

    assert prime_results[0] == prime_results[1], f"Prime mismatch: {prime_results}"
    out_r = dict(prime_results[0])
    out_r["exact_int_scaling_err"] = err_int
    out_r["primes_verified"] = [1000003, 1000033]
    return out_r


def audit_rotating_coriolis_stability():
    # Exact co-rotating linearized Hamiltonian stability pencil:
    # K_a(t) = (exp(t omega))_{ab} (T_b + eta_b(t)), omega^2 = -lam_vec I_6,
    # background Gauss law sum_{a,b} omega_{ab} [T_a, T_b] = 0,
    # linearized EOM: eta'' + 2 omega eta' + H_cent eta = 0,
    # conserved linearized Gauss constraint: C_gauss [eta; eta'] = 0.
    # Includes K1 (cross-block SO(6) pairing (0,3),(1,4),(2,5)), K2, K3(1,1), and K5 (N=3,4,5).
    # K3(2,1) (N=15, 2*6*224=2688 non-Hermitian dense eig) is excluded for dense-eig cost;
    # K4 (S^4) lies in R^5 (no 6D rotation / 3-form).
    def _w6_pairs(pairs_and_signs, Om_val):
        w6_m = np.zeros((6, 6), dtype=float)
        for a, b, sgn in pairs_and_signs:
            w6_m[a, b] = -sgn * Om_val
            w6_m[b, a] = +sgn * Om_val
        return w6_m

    std_pairs = [(0, 1, -1), (2, 3, 1), (4, 5, -1)]
    k5_pairs = [(0, 1, 1), (2, 3, 1), (4, 5, 1)]
    k1_cross_pairs = [(0, 3, 1), (1, 4, 1), (2, 5, 1)]

    targets = [
        ("K1_S2xS2_(2,2)", build_K1_s2xs2(2, 2)[0], k1_cross_pairs),
        ("K1_S2xS2_(3,2)", build_K1_s2xs2(3, 2)[0], k1_cross_pairs),
        ("K1_S2xS2_(3,3)", build_K1_s2xs2(3, 3)[0], k1_cross_pairs),
        ("K2_PiCP2_n1_(N=3)", build_K2_cp2(1)[0], std_pairs),
        ("K2_PiCP2_n2_(N=6)", build_K2_cp2(2)[0], std_pairs),
        ("K2_PiCP2_n3_(N=10)", build_K2_cp2(3)[0], std_pairs),
        ("K3_PiFlag_(1,1)_(N=8)", build_K3_flag(1, 1)[0], std_pairs),
        ("K5_T2_in_T3_(N=3)", build_K5_t2_in_t3(3)[0], k5_pairs),
        ("K5_T2_in_T3_(N=4)", build_K5_t2_in_t3(4)[0], k5_pairs),
        ("K5_T2_in_T3_(N=5)", build_K5_t2_in_t3(5)[0], k5_pairs),
    ]
    out = {}
    for name, T_raw, pairs in targets:
        N = T_raw[0].shape[0]
        basis = sun_basis(N)
        d_su = len(basis)
        dim_tot = 6 * d_su
        lam_vals = [
            float(np.real(np.trace(T_raw[a] @ sum(comm(T_raw[b], comm(T_raw[b], T_raw[a])) for b in range(6)))))
            / (np.linalg.norm(T_raw[a], "fro") ** 2)
            for a in range(6)
        ]
        lam_vec = float(np.mean(lam_vals))
        Om = math.sqrt(lam_vec)
        w6 = _w6_pairs(pairs, Om)
        gauss_bg_err = float(np.linalg.norm(sum(w6[a, b] * comm(T_raw[a], T_raw[b]) for a in range(6) for b in range(6)), "fro"))
        B_mat = np.array([E.conj().ravel() for E in basis], dtype=complex)
        T_comm = [[comm(T_raw[a], T_raw[b]) for b in range(6)] for a in range(6)]
        H_full = np.zeros((dim_tot, dim_tot), dtype=float)
        G_mat = np.zeros((dim_tot, d_su), dtype=float)
        for J, EJ in enumerate(basis):
            for a in range(6):
                G_mat[a * d_su : (a + 1) * d_su, J] = np.real(B_mat @ (1j * comm(EJ, T_raw[a])).ravel())
        for b in range(6):
            for J, EJ in enumerate(basis):
                col = b * d_su + J
                box_EJ = sum(comm(T_raw[c], comm(T_raw[c], EJ)) for c in range(6))
                for a in range(6):
                    dga = comm(EJ, T_comm[b][a]) + comm(T_raw[b], comm(EJ, T_raw[a]))
                    if a == b:
                        dga = dga + box_EJ - lam_vec * EJ
                    H_full[a * d_su : (a + 1) * d_su, col] = np.real(B_mat @ dga.ravel())
        H_full = 0.5 * (H_full + H_full.T)
        W_full = np.kron(w6, np.eye(d_su))
        M_rot = np.block([[np.zeros((dim_tot, dim_tot)), np.eye(dim_tot)], [-H_full, -2.0 * W_full]])
        evals, evecs = eig(M_rot)
        WT = [sum(w6[a, b] * T_raw[b] for b in range(6)) for a in range(6)]
        K_g = np.zeros((d_su, dim_tot), dtype=float)
        for b in range(6):
            for J, EJ in enumerate(basis):
                col = b * d_su + J
                val = sum(comm(T_raw[a], w6[a, b] * EJ) for a in range(6)) + comm(EJ, WT[b])
                K_g[:, col] = np.real(B_mat @ (1j * val).ravel())
        C_gauss = np.hstack([K_g, G_mat.T])
        gauss_cons_err = float(np.linalg.norm(C_gauss @ M_rot, "fro") / (np.linalg.norm(C_gauss, "fro") * np.linalg.norm(M_rot, "fro")))
        n_unstab_all = int(np.sum(evals.real > 1e-6))
        n_unstab_gauss = 0
        max_re_gauss = 0.0
        for idx in range(len(evals)):
            if evals[idx].real > 1e-6:
                v = evecs[:, idx]
                res = float(np.linalg.norm(C_gauss @ v) / np.linalg.norm(v))
                if res < 1e-5:
                    n_unstab_gauss += 1
                    max_re_gauss = max(max_re_gauss, float(evals[idx].real))
        U_g, s_g, _ = np.linalg.svd(G_mat, full_matrices=True)
        Q_p = U_g[:, int(np.sum(s_g > 1e-9)) :]
        n_stat_tach = int(np.sum(eigh(Q_p.T @ H_full @ Q_p, eigvals_only=True) < -1e-7))

        # For exponentially neutral targets (n_unstab_gauss == 0), perform exact Jordan-block, Krein-signature,
        # and Kelvin-Tait-Chetaev Rayleigh-damping diagnostics to distinguish true stabilization from secular instability!
        jordan_audit = None
        ktc_damping = None
        if n_unstab_gauss == 0:
            G_phase = np.vstack([G_mat, np.zeros_like(G_mat)])
            rg_g = int(np.sum(s_g > 1e-9))
            Q_g = U_g[:, :rg_g]
            P_g = Q_g @ Q_g.T
            extra_proj = 4.0 * (P_g @ W_full @ Q_p).T @ (P_g @ W_full @ Q_p)
            H_eff = Q_p.T @ H_full @ Q_p + extra_proj
            W_eff = Q_p.T @ W_full @ Q_p
            # Lab-frame pure commutator Hessian H_q = H_full + lam_vec * I and its kernel
            H_q = 0.5 * ((H_full + lam_vec * np.eye(dim_tot)) + (H_full + lam_vec * np.eye(dim_tot)).T)
            eq_hq, Vq_hq = eigh(H_q)
            ker_Hq = Vq_hq[:, np.abs(eq_hq) < 1e-9]
            J6_cur = w6 / Om
            J_full_cur = np.kron(J6_cur, np.eye(d_su))
            leak_hq = (np.eye(dim_tot) - ker_Hq @ ker_Hq.T) @ (J_full_cur @ ker_Hq)
            _, sl_hq, Vtl_hq = np.linalg.svd(leak_hq, full_matrices=True)
            V_jinv_hq = ker_Hq @ Vtl_hq[sl_hq < 1e-9].T
            # Exact modular-integer Jordan nullities on Gauss-physical quotient using the orthonormal
            # Pauli-tensor su(4) basis (where 16*M_rot, 16*C_gauss, 16*C_L15, 16*G_phase, 16*G_u3 are exact integers!)
            if name == "K5_T2_in_T3_(N=4)":
                paulis = [
                    np.eye(2, dtype=complex),
                    np.array([[0, 1], [1, 0]], dtype=complex),
                    np.array([[0, -1j], [1j, 0]], dtype=complex),
                    np.array([[1, 0], [0, -1]], dtype=complex),
                ]
                p_bas = [0.5 * np.kron(paulis[i], paulis[j]) for i in range(4) for j in range(4) if (i, j) != (0, 0)]
                U_p = np.array([[float(np.real(np.trace(PI @ EJ))) for EJ in basis] for PI in p_bas], dtype=float)
                assert float(np.linalg.norm(U_p @ U_p.T - np.eye(15), "fro")) < 1e-13
                # Exact U(3) phase rotation R_3(pi/4) on axes (4,5) commutes with J6 and maps U3 -> U1^dag U2^dag (rational entries!),
                # combined with orthonormal Pauli-tensor su(4) basis U_p makes 16*M_dimless, 16*C_gauss, 16*C_L15, 16*G_phase, 16*G_u3 exact integers!
                R_ph = np.eye(6, dtype=float)
                c45 = math.cos(math.pi / 4.0)
                R_ph[4, 4] = c45
                R_ph[4, 5] = -c45
                R_ph[5, 4] = c45
                R_ph[5, 5] = c45
                J6 = w6 / Om
                assert float(np.linalg.norm(R_ph @ J6 - J6 @ R_ph, "fro")) < 1e-14
                U6 = np.kron(R_ph, U_p)
                U12 = np.block([[U6, np.zeros((dim_tot, dim_tot))], [np.zeros((dim_tot, dim_tot)), U6]])
                J_full = np.kron(J6, np.eye(d_su))
                M_dimless = np.block([[np.zeros((dim_tot, dim_tot)), np.eye(dim_tot)], [-H_full / lam_vec, -2.0 * J_full]])
                C_gauss_dimless = np.hstack([K_g / Om, G_mat.T])
                M_rot_p = U12 @ M_dimless @ U12.T
                C_gauss_p = U_p @ C_gauss_dimless @ U12.T
                G_phase_p = U12 @ G_phase @ U_p.T
                j_150 = _exact_jordan_nullities_over_fp(M_rot_p, C_gauss_p, G_phase_p, scale_int=16, check_iOm=True, Om=1.0)
                # Build 15 so(6) angular-momentum constraints C_L15 (ker C_L15 is M-invariant since d/dt L_S = L_{[J,S]})
                # and 9 U(3) symmetry generators G_U3 commuting with J6!
                so6_gen = []
                for p_i in range(6):
                    for q_i in range(p_i + 1, 6):
                        A = np.zeros((6, 6), dtype=float)
                        A[p_i, q_i] = 1.0
                        A[q_i, p_i] = -1.0
                        so6_gen.append(A)
                C_L15_rows = []
                for A in so6_gen:
                    # Linearized L_A(K, K_dot_lab): q^T (J A q0 + A J q0) + (A^T q0)^T v
                    r_eta = np.zeros(dim_tot, dtype=float)
                    r_etad = np.zeros(dim_tot, dtype=float)
                    AT = [sum(A[a, b] * T_raw[b] for b in range(6)) for a in range(6)]
                    AJT = [sum(A[a, b] * (WT[b] / Om) for b in range(6)) for a in range(6)]
                    JAT = [sum(J6[a, b] * AT[b] for b in range(6)) for a in range(6)]
                    for a in range(6):
                        r_eta[a * d_su : (a + 1) * d_su] = np.real(B_mat @ (AJT[a] + JAT[a]).ravel())
                        r_etad[a * d_su : (a + 1) * d_su] = np.real(B_mat @ (-AT[a]).ravel())
                    C_L15_rows.append(np.concatenate([r_eta, r_etad]))
                C_L15 = np.vstack(C_L15_rows)
                P_L = np.linalg.lstsq(C_L15.T, (C_L15 @ M_dimless).T, rcond=None)[0]
                ang_mom_cons_err = float(np.max(np.abs((C_L15 @ M_dimless) - P_L.T @ C_L15)))
                assert ang_mom_cons_err < 1e-13
                # 9 U(3) generators commuting with J = w6 / Om
                u3_gens = []
                for i_b in range(3):
                    for j_b in range(3):
                        if i_b == j_b:
                            A = np.zeros((6, 6), dtype=float)
                            A[2 * i_b, 2 * i_b + 1] = -1.0
                            A[2 * i_b + 1, 2 * i_b] = 1.0
                            u3_gens.append(A)
                        elif i_b < j_b:
                            A1 = np.zeros((6, 6), dtype=float)
                            A1[2 * i_b, 2 * j_b] = 1.0
                            A1[2 * j_b, 2 * i_b] = -1.0
                            A1[2 * i_b + 1, 2 * j_b + 1] = 1.0
                            A1[2 * j_b + 1, 2 * i_b + 1] = -1.0
                            A2 = np.zeros((6, 6), dtype=float)
                            A2[2 * i_b, 2 * j_b + 1] = 1.0
                            A2[2 * j_b + 1, 2 * i_b] = -1.0
                            A2[2 * i_b + 1, 2 * j_b] = -1.0
                            A2[2 * j_b, 2 * i_b + 1] = 1.0
                            u3_gens.extend([A1, A2])
                assert len(u3_gens) == 9 and max(float(np.linalg.norm(A @ J6 - J6 @ A)) for A in u3_gens) < 1e-14
                G_u3_cols = []
                for A in u3_gens:
                    v_u = np.zeros(dim_tot, dtype=float)
                    for a in range(6):
                        v_u[a * d_su : (a + 1) * d_su] = np.real(B_mat @ sum(A[a, b] * T_raw[b] for b in range(6)).ravel())
                    G_u3_cols.append(np.concatenate([v_u, np.zeros(dim_tot, dtype=float)]))
                G_u3 = np.column_stack(G_u3_cols)
                # In the R_ph-rotated basis, T_rat = R_ph T_raw has exact rational entries, so compute C_L15_p & G_u3_p directly!
                T_rat = [sum(R_ph[a, b] * T_raw[b] for b in range(6)) for a in range(6)]
                JT_rat = [sum(J6[a, b] * T_rat[b] for b in range(6)) for a in range(6)]
                Bp_mat = np.array([PI.conj().ravel() for PI in p_bas], dtype=complex)
                C_L15_p = np.vstack([
                    np.concatenate([
                        np.concatenate([
                            np.real(Bp_mat @ (sum(A[a, b] * JT_rat[b] for b in range(6)) + sum(J6[a, b] * sum(A[b, c] * T_rat[c] for c in range(6)) for b in range(6))).ravel())
                            for a in range(6)
                        ]),
                        np.concatenate([
                            np.real(Bp_mat @ (-sum(A[a, b] * T_rat[b] for b in range(6))).ravel())
                            for a in range(6)
                        ]),
                    ])
                    for A in so6_gen
                ])
                G_u3_p = np.column_stack([
                    np.concatenate([
                        np.concatenate([
                            np.real(Bp_mat @ sum(A[a, b] * T_rat[b] for b in range(6)).ravel())
                            for a in range(6)
                        ]),
                        np.zeros(dim_tot, dtype=float),
                    ])
                    for A in u3_gens
                ])
                j_126 = _exact_jordan_nullities_over_fp(
                    M_rot_p, np.vstack([C_gauss_p, C_L15_p]), np.hstack([G_phase_p, G_u3_p]), scale_int=16, check_iOm=True, Om=1.0
                )
                # Amplitude-frequency relative-equilibrium family tangent:
                # K_s(t) = s * exp(s * Om * t * J) K_0 => d/ds|_{s=1} (exp(-Om t J) K_s(t)) = K_0 + t * Om * J K_0.
                # Note: this shifts angular momentum L_15 (so it is eliminated in the 126D fixed-L quotient!).
                v_K0 = np.concatenate([np.real(B_mat @ T_raw[a].ravel()) for a in range(6)])
                v_JK0 = np.concatenate([np.real(B_mat @ sum(J6[a, b] * T_raw[b] for b in range(6)).ravel()) for a in range(6)])
                eom_t0 = float(np.linalg.norm(2.0 * Om * (W_full @ v_JK0) + H_full @ v_K0))
                eom_t1 = float(np.linalg.norm(Om * (H_full @ v_JK0)))
                g_t0 = float(np.linalg.norm(C_gauss @ np.concatenate([v_K0, Om * v_JK0])))
                g_t1 = float(np.linalg.norm(C_gauss @ np.concatenate([Om * v_JK0, np.zeros(dim_tot)])))
                fam_ang_mom_norm = float(np.linalg.norm(C_L15 @ np.concatenate([v_K0, v_JK0])))
                # Classify the 12 zero-eigenvalue eigenvectors in the 126D fixed-L / U(3)-reduced quotient:
                C_126_f = np.vstack([C_gauss_dimless, C_L15])
                G_126_f = np.hstack([G_phase, G_u3])
                _, s_c126, Vt_c126 = np.linalg.svd(C_126_f, full_matrices=True)
                Q_ker126 = Vt_c126[int(np.sum(s_c126 > 1e-9)) :].T
                Ug126, sg126, _ = np.linalg.svd(Q_ker126.T @ G_126_f, full_matrices=True)
                Q_126 = Q_ker126 @ Ug126[:, int(np.sum(sg126 > 1e-9)) :]
                A_126_dl = Q_126.T @ M_dimless @ Q_126
                _, s_a126, Vt_a126 = np.linalg.svd(A_126_dl)
                ker_A126 = Q_126 @ Vt_a126[int(np.sum(s_a126 > 1e-8)) :].T
                ker_A126_max_v = float(np.max(np.linalg.norm(ker_A126[dim_tot:, :], axis=0)))
                ker_A126_max_Hq = float(np.max(np.linalg.norm(H_full @ ker_A126[:dim_tot, :], axis=0)))
                # 126D reduced positive-frequency semisimple state count (45 states, mults (6,11,3,9,10,6); 24+12+2*45=126)
                ev126 = eig(A_126_dl, left=False, right=False)
                pos_im126 = np.sort(ev126[(ev126.imag > 1e-4) & (np.abs(ev126.real) < 1e-4)].imag)
                cl126 = []
                for f_v in pos_im126:
                    if not cl126 or abs(f_v - cl126[-1][0]) > 1e-3:
                        cl126.append([float(f_v), 1])
                    else:
                        cl126[-1][1] += 1
                semi126 = [{"omega_over_Om": c[0], "multiplicity": int(c[1])} for c in cl126 if abs(c[0] - 1.0) > 1e-3]
                n_semi126 = int(sum(c["multiplicity"] for c in semi126))
                # Quartic obstruction for the 12 static zero directions of H_cent in 126D (Reviewer 2 explicit vector + all 12 basis dirs):
                def _unpack_k5(vec90):
                    return [sum(vec90[a * d_su + I] * basis[I] for I in range(d_su)) for a in range(6)]
                def _v4_pure_k5(qm):
                    return float(np.real(-0.25 * sum(np.trace(comm(qm[a], qm[b]) @ comm(qm[a], qm[b])) for a in range(6) for b in range(6))))
                def _d3_vq_k5(qm):
                    cm = []
                    for a in range(6):
                        ca = np.zeros((N, N), dtype=complex)
                        for b in range(6):
                            ca += 2.0 * (comm(qm[b], comm(qm[b], T_raw[a])) + comm(qm[b], comm(T_raw[b], qm[a])) + comm(T_raw[b], comm(qm[b], qm[a])))
                        cm.append(herm(ca))
                    return np.concatenate([np.real(B_mat @ cm[a].ravel()) for a in range(6)])
                H_cent_pinv = np.linalg.pinv(H_full, rcond=1e-10)
                P_k5 = np.diag([1.0, 1j, -1.0, -1j])
                S_k5 = np.zeros((4, 4), dtype=complex)
                for k_i in range(4):
                    S_k5[k_i, (k_i + 1) % 4] = 1.0
                q_r2_mats = [-T_raw[0], T_raw[1], -herm(P_k5 @ P_k5 @ (np.eye(4) + S_k5 @ S_k5)), np.zeros((4, 4), dtype=complex), np.zeros((4, 4), dtype=complex), np.zeros((4, 4), dtype=complex)]
                q_r2_vec = np.concatenate([np.real(B_mat @ q_r2_mats[a].ravel()) for a in range(6)])
                c_r2_vec = _d3_vq_k5(q_r2_mats)
                y_r2_vec = -H_cent_pinv @ c_r2_vec
                v4_r2 = _v4_pure_k5(q_r2_mats)
                cy_r2 = float(c_r2_vec @ y_r2_vec)
                quart_12_basis = []
                max_res_12 = 0.0
                for i_12 in range(ker_A126.shape[1]):
                    qi_m = _unpack_k5(ker_A126[:dim_tot, i_12])
                    ci_v = _d3_vq_k5(qi_m)
                    yi_v = -H_cent_pinv @ ci_v
                    max_res_12 = max(max_res_12, float(np.linalg.norm(H_full @ yi_v + ci_v)))
                    quart_12_basis.append(_v4_pure_k5(qi_m) + 0.125 * float(ci_v @ yi_v))
                # Lab-frame 17D ker(Hess V_q) & 6D J-invariant subspace V6 (= 3+3 pm iOm Jordan planes):
                V6_p = Q_p.T @ V_jinv_hq
                hq_V6_err = float(np.linalg.norm((Q_p.T @ H_q @ Q_p) @ V6_p, "fro"))
                pg_W_V6_err = float(np.linalg.norm(P_g @ W_full @ V_jinv_hq, "fro"))
                heff_V6_err = float(np.linalg.norm((H_eff + lam_vec * np.eye(Q_p.shape[1])) @ V6_p, "fro"))
                weff2_V6_err = float(np.linalg.norm((W_eff @ W_eff + lam_vec * np.eye(Q_p.shape[1])) @ V6_p, "fro"))
                qg_kerHq_err = float(np.linalg.norm(Q_g.T @ ker_Hq, "fro"))
                T0_kerHq_err = float(np.linalg.norm(v_K0 @ ker_Hq))
                # Heisenberg-Weyl support of V6 (exclusively the 9 operators of <P> U <S> U <PS>)
                hw_support_V6 = []
                for m_hw in range(4):
                    for n_hw in range(4):
                        if m_hw == 0 and n_hw == 0:
                            continue
                        Wmn = (np.linalg.matrix_power(P_k5, m_hw) @ np.linalg.matrix_power(S_k5, n_hw)) / 2.0
                        wt = sum(sum(abs(np.trace(Wmn.conj().T @ _unpack_k5(V_jinv_hq[:, i_v])[a])) ** 2 for a in range(6)) for i_v in range(V_jinv_hq.shape[1]))
                        if wt > 1e-6:
                            hw_support_V6.append([m_hw, n_hw])
                # Higher-order lifting of V6 vs 11D complement V11 (exact all-direction V4 polynomial + explicit cubic witnesses):
                U11_hq, s11_hq, _ = np.linalg.svd((np.eye(dim_tot) - V_jinv_hq @ V_jinv_hq.T) @ ker_Hq, full_matrices=False)
                V11_hq = U11_hq[:, s11_hq > 1e-9]
                V6_d3_tri_max = 0.0
                V6_d3_into_ker17_svd_cols_max = 0.0
                V6_v4_svd_cols = []
                for i_v in range(V_jinv_hq.shape[1]):
                    qm_i = _unpack_k5(V_jinv_hq[:, i_v])
                    V6_v4_svd_cols.append(_v4_pure_k5(qm_i))
                    ci_v = _d3_vq_k5(qm_i)
                    V6_d3_into_ker17_svd_cols_max = max(V6_d3_into_ker17_svd_cols_max, float(np.linalg.norm(ker_Hq.T @ ci_v)))
                    for j_v in range(i_v, V_jinv_hq.shape[1]):
                        qm_j = _unpack_k5(V_jinv_hq[:, j_v])
                        c_ij = []
                        for a in range(6):
                            ca = np.zeros((N, N), dtype=complex)
                            for b in range(6):
                                ca += (
                                    comm(qm_i[b], comm(qm_j[b], T_raw[a])) + comm(qm_j[b], comm(qm_i[b], T_raw[a]))
                                    + comm(qm_i[b], comm(T_raw[b], qm_j[a])) + comm(qm_j[b], comm(T_raw[b], qm_i[a]))
                                    + comm(T_raw[b], comm(qm_i[b], qm_j[a])) + comm(T_raw[b], comm(qm_j[b], qm_i[a]))
                                )
                            c_ij.append(herm(ca))
                        cij_v = np.concatenate([np.real(B_mat @ c_ij[a].ravel()) for a in range(6)])
                        V6_d3_tri_max = max(V6_d3_tri_max, float(np.linalg.norm(V_jinv_hq.T @ cij_v)))
                V11_d3_scalar_svd_cols_max = max(abs(float(_d3_vq_k5(_unpack_k5(V11_hq[:, i_v])) @ V11_hq[:, i_v])) for i_v in range(V11_hq.shape[1]))

                # Exact all-direction V_4(q) = 3/25 + (1/50)(t_1 t_2 + t_2 t_3 + t_3 t_1) on unit sphere of V_6
                # using orthogonal J-eigen-directions w_1, w_2, w_3 (norms^2 = 20, 40, 40; U_3 carries exp(-i pi/4)):
                zeta_k5 = np.exp(1j * math.pi / 4.0)
                P2_k5, P3_k5 = P_k5 @ P_k5, P_k5 @ P_k5 @ P_k5
                S2_k5, S3_k5 = S_k5 @ S_k5, S_k5 @ S_k5 @ S_k5
                def _from_3complex_k5(Z1, Z2, Z3_unrot):
                    Z3 = np.conj(zeta_k5) * Z3_unrot
                    ms = []
                    for Zc in (Z1, Z2, Z3):
                        ms.append(herm(0.5 * (Zc + Zc.conj().T)))
                        ms.append(herm(-0.5j * (Zc - Zc.conj().T)))
                    return np.concatenate([np.real(B_mat @ m_i.ravel()) for m_i in ms])
                W_v6_raw = [
                    _from_3complex_k5((1.0 + 1j) * S3_k5, (1.0 + 1j) * P3_k5, P2_k5 @ S2_k5),
                    _from_3complex_k5(1j * (1.0 + 1j) * S3_k5, 1j * (1.0 + 1j) * P3_k5, 1j * (P2_k5 @ S2_k5)),
                    _from_3complex_k5(-2j * (P_k5 @ S_k5), (1.0 + 1j) * S2_k5, -2.0 * P3_k5),
                    _from_3complex_k5(1j * (-2j * (P_k5 @ S_k5)), 1j * (1.0 + 1j) * S2_k5, -2j * P3_k5),
                    _from_3complex_k5((1.0 - 1j) * P2_k5, -2.0 * (P_k5 @ S_k5), 2j * S3_k5),
                    _from_3complex_k5(1j * (1.0 - 1j) * P2_k5, -2j * (P_k5 @ S_k5), 1j * (2j * S3_k5)),
                ]
                B_V6_can = np.column_stack([v_w / np.linalg.norm(v_w) for v_w in W_v6_raw])
                B_V6_orth_err = float(np.linalg.norm(B_V6_can.T @ B_V6_can - np.eye(6), "fro"))
                B_V6_subspace_err = float(np.linalg.norm((np.eye(dim_tot) - V_jinv_hq @ V_jinv_hq.T) @ B_V6_can, "fro"))
                # Full-rank 126-monomial degree-4 Vandermonde interpolation check on R^6:
                deg4_exps = [
                    (e0, e1, e2, e3, e4, 4 - (e0 + e1 + e2 + e3 + e4))
                    for e0 in range(5)
                    for e1 in range(5 - e0)
                    for e2 in range(5 - e0 - e1)
                    for e3 in range(5 - e0 - e1 - e2)
                    for e4 in range(5 - e0 - e1 - e2 - e3)
                ]
                rng_v6 = np.random.default_rng(20261208)
                pts_v6 = rng_v6.normal(size=(200, 6))
                pts_v6 /= np.linalg.norm(pts_v6, axis=1, keepdims=True)
                vand_v6 = np.array([[math.prod(pt[idx_e] ** ex[idx_e] for idx_e in range(6)) for ex in deg4_exps] for pt in pts_v6], dtype=float)
                vand_v6_min_sv = float(np.linalg.svd(vand_v6, compute_uv=False)[-1])
                v4_poly_max_err = 0.0
                for pt in pts_v6:
                    t1_p, t2_p, t3_p = pt[0] ** 2 + pt[1] ** 2, pt[2] ** 2 + pt[3] ** 2, pt[4] ** 2 + pt[5] ** 2
                    v4_n = _v4_pure_k5(_unpack_k5(B_V6_can @ pt))
                    v4_a = (3.0 / 25.0) + (1.0 / 50.0) * (t1_p * t2_p + t2_p * t3_p + t3_p * t1_p)
                    v4_poly_max_err = max(v4_poly_max_err, abs(v4_n - v4_a))
                v4_min_attained = _v4_pure_k5(_unpack_k5(B_V6_can[:, 0]))
                v4_max_attained = _v4_pure_k5(_unpack_k5(B_V6_can @ (np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0]) / math.sqrt(3.0))))
                # Explicit unit witnesses for mixed cubic ||P_11 D^3 V_q[q,q,.]|| (sqrt(128/75)) and pure V11 cubic |D^3 V_q[q,q,q]| (2*sqrt(3)):
                d3_w1_vec = _d3_vq_k5(_unpack_k5(B_V6_can[:, 0]))
                mix_cub_w1_P11_norm = float(np.linalg.norm(V11_hq.T @ d3_w1_vec))
                mix_cub_w1_PV6_norm = float(np.linalg.norm(V_jinv_hq.T @ d3_w1_vec))
                q11_wit = _from_3complex_k5(-P_k5 + P3_k5 @ S2_k5, -S_k5 + P2_k5 @ S3_k5, 2j * (P_k5 @ S_k5) + 2.0 * (P3_k5 @ S3_k5)) / math.sqrt(48.0)
                q11_wit_norm = float(np.linalg.norm(q11_wit))
                q11_wit_Hq_err = float(np.linalg.norm(H_q @ q11_wit))
                q11_wit_V6_orth_err = float(np.linalg.norm(V_jinv_hq.T @ q11_wit))
                pure_cub_V11_wit = abs(float(_d3_vq_k5(_unpack_k5(q11_wit)) @ q11_wit))
                # Dissipation delta-L non-conservation control (eta = T, v = -2 W T => C_gauss=0, delta L=0, d(delta L)/dt = 4 gamma L_0 != 0):
                z_d_ctrl = np.concatenate([v_K0, -2.0 * (W_full @ v_K0)])
                z_d_ctrl_dl = np.concatenate([v_K0, -2.0 * (J_full @ v_K0)])
                cg_zd_err = float(np.linalg.norm(C_gauss @ z_d_ctrl))
                cl15_zd_err = float(np.linalg.norm(C_L15 @ z_d_ctrl_dl))
                pg_wt_err = float(np.linalg.norm(P_g @ (W_full @ v_K0)))
                gam_ctrl = 1.0e-4
                F_d_ctrl = -2.0 * gam_ctrl * ((np.eye(dim_tot) - P_g) @ (-2.0 * (W_full @ v_K0)))
                dL_dt_ctrl = np.array([float(-(np.kron(A6, np.eye(d_su)) @ v_K0) @ F_d_ctrl) for A6 in so6_gen])
                L0_ctrl = np.array([float(v_K0 @ (np.kron(A6, np.eye(d_su)) @ (W_full @ v_K0))) for A6 in so6_gen])
                dL_dt_vs_4gamL0_err = float(np.linalg.norm(dL_dt_ctrl - 4.0 * gam_ctrl * L0_ctrl))
                L0_norm_ctrl = float(np.linalg.norm(L0_ctrl))
                # Krein signatures across all 6 distinct semisimple positive-frequency eigenspaces
                # (omega/Om = (3-sqrt5)/2, sqrt3, 2, sqrt5, sqrt6, (3+sqrt5)/2; multiplicities 6,11,6,9,10,6; sum = 48)
                # evaluated on each FULL degenerate eigenspace, plus the 3D isotropic zero-Krein eigenspace at +i Om:
                _, sc, Vtc = np.linalg.svd(C_gauss, full_matrices=True)
                Q_ker = Vtc[int(np.sum(sc > 1e-9)) :].T
                G_in_k = Q_ker.T @ G_phase
                Ug_k, sg_k, _ = np.linalg.svd(G_in_k, full_matrices=True)
                Q_phys_ph = Q_ker @ Ug_k[:, int(np.sum(sg_k > 1e-9)) :]
                A_150 = Q_phys_ph.T @ M_rot @ Q_phys_ph
                ev150 = eig(A_150, left=False, right=False)
                E_mat = np.block([[H_full, np.zeros((dim_tot, dim_tot))], [np.zeros((dim_tot, dim_tot)), np.eye(dim_tot)]])
                pos_im = np.sort(ev150[(ev150.imag > 1e-4) & (np.abs(ev150.real) < 1e-4)].imag)
                freq_clusters = []
                for f_val in pos_im:
                    if not freq_clusters or abs(f_val - freq_clusters[-1][0]) > 1e-3:
                        freq_clusters.append([float(f_val), 1])
                    else:
                        freq_clusters[-1][1] += 1
                semisimple_krein_blocks = []
                krein_pos = 0
                krein_neg = 0
                for f_val, mult in freq_clusters:
                    if abs(f_val - Om) < 1e-3:
                        continue
                    _, sf, Vhf = np.linalg.svd(A_150 - 1j * f_val * np.eye(A_150.shape[0]))
                    Qf = Q_phys_ph @ Vhf[int(np.sum(sf > 1e-7)) :].conj().T
                    Kf = 0.5 * (Qf.conj().T @ E_mat @ Qf + (Qf.conj().T @ E_mat @ Qf).conj().T)
                    evK = eigh(Kf, eigvals_only=True)
                    n_p_blk = int(np.sum(evK > 1e-7))
                    n_n_blk = int(np.sum(evK < -1e-7))
                    krein_pos += n_p_blk
                    krein_neg += n_n_blk
                    semisimple_krein_blocks.append({
                        "omega_over_Om": float(f_val / Om),
                        "multiplicity": int(mult),
                        "eigenspace_dim": int(Qf.shape[1]),
                        "krein_min_eig": float(evK[0]),
                        "krein_max_eig": float(evK[-1]),
                    })
                _, s_iOm, Vh_iOm = np.linalg.svd(A_150 - 1j * Om * np.eye(A_150.shape[0]))
                Q_iOm = Q_phys_ph @ Vh_iOm[int(np.sum(s_iOm > 1e-8)) :].conj().T
                dim_iOm_eig = int(Q_iOm.shape[1])
                krein_iOm_max_abs = float(np.max(np.abs(Q_iOm.conj().T @ E_mat @ Q_iOm)))
                jordan_audit = {
                    "gauss_physical_150D_exact_fp": j_150,
                    "mod_angmom_U3_126D_exact_fp": j_126,
                    "ang_mom_conservation_err": ang_mom_cons_err,
                    "amplitude_frequency_family_tangent_res": {
                        "eom_t0": eom_t0, "eom_t1": eom_t1, "gauss_t0": g_t0, "gauss_t1": g_t1,
                        "ang_mom_variation_norm": fam_ang_mom_norm,
                    },
                    "reduced_126D_zero_mode_moduli_classification": {
                        "n_zero_eigenvectors": int(ker_A126.shape[1]),
                        "max_velocity_norm": ker_A126_max_v,
                        "max_Hcent_q_norm": ker_A126_max_Hq,
                        "n_semisimple_positive_freq_states_126D": n_semi126,
                        "semisimple_126D_freq_clusters": semi126,
                        "static_zero_quartic_obstruction_exact": {
                            "explicit_q_Hcent_res": float(np.linalg.norm(H_full @ q_r2_vec)),
                            "explicit_q_gauss_res": float(np.linalg.norm(C_gauss @ np.concatenate([q_r2_vec, np.zeros(dim_tot)]))),
                            "explicit_q_CL15_res": float(np.linalg.norm(C_L15 @ np.concatenate([q_r2_vec, np.zeros(dim_tot)]))),
                            "explicit_q_Hy_plus_c_res": float(np.linalg.norm(H_full @ y_r2_vec + c_r2_vec)),
                            "explicit_q_c_dot_y": cy_r2,
                            "explicit_q_V4": v4_r2,
                            "explicit_q_quartic_obstruction_V4_plus_cy_over_8": v4_r2 + 0.125 * cy_r2,
                            "all_12_basis_Hy_plus_c_max_res": max_res_12,
                            "all_12_basis_max_quartic_coeff": float(max(quart_12_basis)),
                            "all_12_basis_min_quartic_coeff": float(min(quart_12_basis)),
                        },
                    },
                    "lab_frame_ker_Hess_Vq_17D_and_V6_audit": {
                        "dim_ker_Hess_Vq": int(ker_Hq.shape[1]),
                        "gauge_orthogonality_err": qg_kerHq_err,
                        "background_T0_orthogonality_err": T0_kerHq_err,
                        "max_J_invariant_subspace_dim": int(V_jinv_hq.shape[1]),
                        "V6_QpT_Hq_Qp_err": hq_V6_err,
                        "V6_Pg_W_err": pg_W_V6_err,
                        "V6_Heff_plus_Om2_err": heff_V6_err,
                        "V6_Weff2_plus_Om2_err": weff2_V6_err,
                        "V6_hw_support_modes": hw_support_V6,
                        "V6_n_hw_abelian_union_modes": len(hw_support_V6),
                        "V6_cubic_trilinear_on_V6_max": V6_d3_tri_max,
                        "V6_canonical_basis_orth_err": B_V6_orth_err,
                        "V6_canonical_basis_subspace_err": B_V6_subspace_err,
                        "V6_pure_V4_all_dir_exact_min_3_over_25": 3.0 / 25.0,
                        "V6_pure_V4_all_dir_exact_max_19_over_150": 19.0 / 150.0,
                        "V6_pure_V4_all_dir_attained_min": v4_min_attained,
                        "V6_pure_V4_all_dir_attained_max": v4_max_attained,
                        "V6_pure_V4_deg4_126monomial_vandermonde_min_sv": vand_v6_min_sv,
                        "V6_pure_V4_all_dir_poly_identity_max_err": float(v4_poly_max_err),
                        "V6_pure_V4_svd_basis_cols_min": float(min(V6_v4_svd_cols)),
                        "V6_pure_V4_svd_basis_cols_max": float(max(V6_v4_svd_cols)),
                        "V6_cubic_coupling_into_V11_witness_w1_norm": mix_cub_w1_P11_norm,
                        "V6_cubic_coupling_into_V11_witness_w1_err_vs_sqrt_128_75": abs(mix_cub_w1_P11_norm - math.sqrt(128.0 / 75.0)),
                        "V6_cubic_coupling_into_V6_witness_w1_err": mix_cub_w1_PV6_norm,
                        "V6_cubic_coupling_into_ker17_svd_basis_cols_max": V6_d3_into_ker17_svd_cols_max,
                        "V11_cubic_scalar_witness_norm": q11_wit_norm,
                        "V11_cubic_scalar_witness_Hq_err": q11_wit_Hq_err,
                        "V11_cubic_scalar_witness_V6_orth_err": q11_wit_V6_orth_err,
                        "V11_cubic_scalar_witness_val": pure_cub_V11_wit,
                        "V11_cubic_scalar_witness_err_vs_2sqrt3": abs(pure_cub_V11_wit - 2.0 * math.sqrt(3.0)),
                        "V11_cubic_scalar_svd_basis_cols_max": V11_d3_scalar_svd_cols_max,
                    },
                    "dissipation_delta_L_nonconservation_control": {
                        "control_Cg_err": cg_zd_err,
                        "control_CL15_err": cl15_zd_err,
                        "control_Pg_WT_err": pg_wt_err,
                        "dL_dt_minus_4gammaL0_err": dL_dt_vs_4gamL0_err,
                        "L0_norm": L0_norm_ctrl,
                    },
                    "krein_positive_freq_signatures": {
                        "n_semisimple_positive": krein_pos,
                        "n_semisimple_negative": krein_neg,
                        "n_distinct_semisimple_frequencies": len(semisimple_krein_blocks),
                        "semisimple_eigenspace_blocks": semisimple_krein_blocks,
                        "dim_iOm_eigenspace": dim_iOm_eig,
                        "iOm_krein_matrix_max_abs": krein_iOm_max_abs,
                    },
                }
            else:
                # K1_S2xS2: lam_vec = 2, Om = sqrt(2); evaluate exact SVD nullities on Gauss-physical quotient
                M_dimless = np.block([[np.zeros((dim_tot, dim_tot)), np.eye(dim_tot)], [-H_full / lam_vec, -2.0 * (W_full / Om)]])
                C_dimless = np.hstack([K_g / Om, G_mat.T])
                if float(np.max(np.abs(4.0 * M_dimless - np.rint(4.0 * M_dimless)))) < 1e-10:
                    j_k1 = _exact_jordan_nullities_over_fp(M_dimless, C_dimless, G_phase, scale_int=4, check_iOm=True, Om=1.0)
                else:
                    _, sc, Vtc = np.linalg.svd(C_dimless, full_matrices=True)
                    Q_ker = Vtc[int(np.sum(sc > 1e-9)) :].T
                    Ug_k, sg_k, _ = np.linalg.svd(Q_ker.T @ G_phase, full_matrices=True)
                    Q_ph = Q_ker @ Ug_k[:, int(np.sum(sg_k > 1e-9)) :]
                    A_q = Q_ph.T @ M_dimless @ Q_ph
                    d_ph = A_q.shape[0]
                    k1 = d_ph - int(np.sum(np.linalg.svd(A_q, compute_uv=False) > 1e-8))
                    k2 = d_ph - int(np.sum(np.linalg.svd(A_q @ A_q, compute_uv=False) > 1e-7))
                    k3 = d_ph - int(np.sum(np.linalg.svd(A_q @ A_q @ A_q, compute_uv=False) > 1e-6))
                    B_iOm = A_q @ A_q + np.eye(d_ph)
                    bi1 = d_ph - int(np.sum(np.linalg.svd(B_iOm, compute_uv=False) > 1e-7))
                    bi2 = d_ph - int(np.sum(np.linalg.svd(B_iOm @ B_iOm, compute_uv=False) > 1e-6))
                    j_k1 = {
                        "d_phys": d_ph, "ker_A": k1, "ker_A2": k2, "ker_A3": k3,
                        "n_length2_zero_chains": k2 - k1,
                        "ker_A2_plus_I": bi1, "ker_A2_plus_I_sq": bi2,
                        "method": "svd_quotient",
                    }
                # Classify K1 lambda=0 chains via fixed-L12 / U(3) reduction (Reviewer 3 R2 & Q3)
                T_vec_k1 = np.concatenate([np.real(B_mat @ T_raw[a].ravel()) for a in range(6)])
                so6_k1 = []
                for p_i in range(6):
                    for q_i in range(p_i + 1, 6):
                        A6 = np.zeros((6, 6), dtype=float)
                        A6[p_i, q_i] = 1.0
                        A6[q_i, p_i] = -1.0
                        so6_k1.append(A6)
                C_L15_k1 = np.zeros((15, 2 * dim_tot), dtype=float)
                for k_i, A6 in enumerate(so6_k1):
                    Ak = np.kron(A6, np.eye(d_su))
                    C_L15_k1[k_i, :dim_tot] = (Ak @ J_full_cur + J_full_cur @ Ak) @ T_vec_k1
                    C_L15_k1[k_i, dim_tot:] = -(Ak @ T_vec_k1)
                comm_J_k1 = np.column_stack([(A6 @ J6_cur - J6_cur @ A6).ravel() for A6 in so6_k1])
                _, s_u3_k1, Vt_u3_k1 = np.linalg.svd(comm_J_k1, full_matrices=True)
                u3_c_k1 = Vt_u3_k1[s_u3_k1 < 1e-10]
                u3_tan_p = np.column_stack([Q_p.T @ (np.kron(sum(r[k_i] * so6_k1[k_i] for k_i in range(15)), np.eye(d_su)) @ T_vec_k1) for r in u3_c_k1])
                rank_u3_k1 = int(np.sum(np.linalg.svd(u3_tan_p, compute_uv=False) > 1e-9))
                fam_dL_k1 = float(np.linalg.norm(C_L15_k1 @ np.concatenate([T_vec_k1, J_full_cur @ T_vec_k1])))
                C_all_k1 = np.vstack([C_dimless, C_L15_k1])
                rank_Cg_k1 = int(np.sum(np.linalg.svd(C_dimless, compute_uv=False) > 1e-9))
                rank_Call_k1 = int(np.sum(np.linalg.svd(C_all_k1, compute_uv=False) > 1e-9))
                n_indep_L_k1 = rank_Call_k1 - rank_Cg_k1
                S_k1_cols = [G_phase[:, j_i] for j_i in range(d_su)] + [
                    np.concatenate([np.kron(sum(r[k_i] * so6_k1[k_i] for k_i in range(15)), np.eye(d_su)) @ T_vec_k1, np.zeros(dim_tot)])
                    for r in u3_c_k1
                ]
                Us_k1, ss_k1, _ = np.linalg.svd(np.column_stack(S_k1_cols), full_matrices=False)
                Q_sym_k1 = Us_k1[:, ss_k1 > 1e-9]
                _, sc_k1a, Vtc_k1a = np.linalg.svd(C_all_k1, full_matrices=True)
                Q_ker_k1a = Vtc_k1a[rank_Call_k1:].T
                Ur_k1, sr_k1, _ = np.linalg.svd((np.eye(2 * dim_tot) - Q_sym_k1 @ Q_sym_k1.T) @ Q_ker_k1a, full_matrices=False)
                Q_red_k1 = Ur_k1[:, sr_k1 > 1e-9]
                A_red_k1 = Q_red_k1.T @ M_dimless @ Q_red_k1
                d_red_k1 = int(A_red_k1.shape[0])
                _, s1_rk1, Vt1_rk1 = np.linalg.svd(A_red_k1)
                kr1 = int(np.sum(s1_rk1 < 1e-7))
                kr2 = int(np.sum(np.linalg.svd(A_red_k1 @ A_red_k1, compute_uv=False) < 1e-6))
                kr3 = int(np.sum(np.linalg.svd(A_red_k1 @ A_red_k1 @ A_red_k1, compute_uv=False) < 1e-5))
                ker_rk1 = Q_red_k1 @ Vt1_rk1[s1_rk1 < 1e-7].T
                rk1_max_v = float(np.max(np.linalg.norm(ker_rk1[dim_tot:, :], axis=0)))
                rk1_max_Hq = float(np.max(np.linalg.norm(H_full @ ker_rk1[:dim_tot, :], axis=0)))
                # Decompose ker(A_red) on the linearized constraint-and-orbit quotient into length-2 subspace = ker(A_red) \cap im(A_red) (14,21,28)
                # and length-1 complement (14); distinguish the 6 first-order basepoint tangent directions of the Lagrangian family K(S) (S=S^T in Sym_3(R))
                # from its generic 3D physical quotient (Lambda(3) x Lambda(3))/U(3) modulo residual O(3) conjugation S -> R S R^T;
                # and on K1(2,2) verify the exact non-Lagrangian intersecting relative-equilibrium branch + quadratic SO(3)-isotropy momentum!
                _, s2_rk1, Vt2_rk1 = np.linalg.svd(A_red_k1 @ A_red_k1)
                B_ker_rk1 = Vt1_rk1[s1_rk1 < 1e-7].T
                B_ker2_rk1 = Vt2_rk1[s2_rk1 < 1e-6].T
                Ul2_k1, sl2_k1, _ = np.linalg.svd(A_red_k1 @ B_ker2_rk1, full_matrices=False)
                B_len2_k1 = Ul2_k1[:, sl2_k1 > 1e-7]
                Ul1_k1, sl1_k1, _ = np.linalg.svd((np.eye(d_red_k1) - B_len2_k1 @ B_len2_k1.T) @ B_ker_rk1, full_matrices=False)
                B_len1_k1 = Ul1_k1[:, sl1_k1 > 1e-7]
                S_lag_test = np.array([[0.20, 0.30, -0.10], [0.30, -0.40, 0.25], [-0.10, 0.25, 0.15]], dtype=float)
                def _build_KS_k1(S_mat):
                    EiS = expm(1j * S_mat)
                    CS, DS = np.real(EiS), np.imag(EiS)
                    return [T_raw[a] + sum(DS[a, b] * T_raw[b + 3] for b in range(3)) for a in range(3)] + [
                        sum(CS[a, b] * T_raw[b + 3] for b in range(3)) for a in range(3)
                    ]
                K_S_k1 = _build_KS_k1(S_lag_test)
                # Verify residual SO(3) isotropy equivalence K(S) ~ K(diag(s_1, s_2, s_3)) reducing 6 components of S to 3 principal angles:
                evals_S_k1, R_orth_k1 = eigh(S_lag_test)
                if np.linalg.det(R_orth_k1) < 0.0:
                    R_orth_k1[:, 0] *= -1.0
                best_sgn_k1 = max(
                    [(1.0, 1.0, 1.0), (1.0, -1.0, -1.0), (-1.0, 1.0, -1.0), (-1.0, -1.0, 1.0)],
                    key=lambda sg: float(np.trace(R_orth_k1 @ np.diag(sg))),
                )
                R_orth_k1 = R_orth_k1 @ np.diag(best_sgn_k1)
                th_k1 = math.acos(max(-1.0, min(1.0, 0.5 * (float(np.trace(R_orth_k1)) - 1.0))))
                if abs(th_k1) < 1e-12:
                    rvec_k1 = np.zeros(3, dtype=float)
                else:
                    rvec_k1 = (th_k1 / (2.0 * math.sin(th_k1))) * np.array([
                        R_orth_k1[2, 1] - R_orth_k1[1, 2],
                        R_orth_k1[0, 2] - R_orth_k1[2, 0],
                        R_orth_k1[1, 0] - R_orth_k1[0, 1],
                    ], dtype=float)
                n1_k1, n2_k1 = (2, 2) if N == 4 else ((3, 2) if N == 6 else (3, 3))
                J1_sp, J2_sp = su2_spin_j(n1_k1), su2_spin_j(n2_k1)
                U_col_k1 = np.kron(
                    expm(-1j * (rvec_k1[0] * J1_sp[0] + rvec_k1[1] * J1_sp[1] + rvec_k1[2] * J1_sp[2])),
                    expm(-1j * (rvec_k1[0] * J2_sp[0] + rvec_k1[1] * J2_sp[1] + rvec_k1[2] * J2_sp[2])),
                )
                K_S_diag_k1 = _build_KS_k1(np.diag(evals_S_k1))
                K_S_rot_k1 = [
                    sum(R_orth_k1.T[a_i, b_i] * (U_col_k1.conj().T @ K_S_k1[blk_i + b_i] @ U_col_k1) for b_i in range(3))
                    for blk_i in (0, 3)
                    for a_i in range(3)
                ]
                so3_principal_angle_equiv_err = max(float(np.linalg.norm(K_S_rot_k1[i_m] - K_S_diag_k1[i_m], "fro")) for i_m in range(6))
                lag_nl_eom = max(float(np.linalg.norm(sum(comm(K_S_k1[b], comm(K_S_k1[b], K_S_k1[a])) for b in range(6)) - lam_vec * K_S_k1[a], "fro")) for a in range(6))
                lag_nl_gauss = float(np.linalg.norm(sum(Om * J6_cur[a, b] * comm(K_S_k1[a], K_S_k1[b]) for a in range(6) for b in range(6)), "fro"))
                def _eval_L_k1(Ks):
                    WKs = [sum(Om * J6_cur[a, b] * Ks[b] for b in range(6)) for a in range(6)]
                    return np.array([[float(np.real(np.trace(Ks[a] @ WKs[b] - Ks[b] @ WKs[a]))) for b in range(6)] for a in range(6)])
                def _eval_Veff_k1(Ks):
                    v4 = float(np.real(-0.25 * sum(np.trace(comm(Ks[a], Ks[b]) @ comm(Ks[a], Ks[b])) for a in range(6) for b in range(6))))
                    return v4 - 0.5 * lam_vec * float(np.real(sum(np.trace(Ks[a] @ Ks[a]) for a in range(6))))
                lag_nl_dL = float(np.linalg.norm(_eval_L_k1(K_S_k1) - _eval_L_k1(T_raw), "fro"))
                lag_nl_dV = abs(_eval_Veff_k1(K_S_k1) - _eval_Veff_k1(T_raw))
                gram0_eigs_k1 = [float(x) for x in eigh(np.array([[float(np.real(np.trace(T_raw[a] @ T_raw[b]))) for b in range(6)] for a in range(6)]), eigvals_only=True)]
                gramS_eigs_k1 = [float(x) for x in eigh(np.array([[float(np.real(np.trace(K_S_k1[a] @ K_S_k1[b]))) for b in range(6)] for a in range(6)]), eigvals_only=True)]
                sym3_bas_k1 = []
                for i_s in range(3):
                    for j_s in range(i_s, 3):
                        M_s = np.zeros((3, 3), dtype=float)
                        if i_s == j_s:
                            M_s[i_s, i_s] = 1.0
                        else:
                            M_s[i_s, j_s] = M_s[j_s, i_s] = 1.0 / math.sqrt(2.0)
                        sym3_bas_k1.append(M_s)
                V_lag_full_k1 = np.column_stack([
                    np.concatenate([
                        np.concatenate([np.real(B_mat @ (sum(M_s[a, b] * T_raw[b + 3] for b in range(3)) if a < 3 else np.zeros((N, N), dtype=complex)).ravel()) for a in range(6)]),
                        np.zeros(dim_tot, dtype=float),
                    ])
                    for M_s in sym3_bas_k1
                ])
                lag_Call_err_k1 = float(np.linalg.norm(C_all_k1 @ V_lag_full_k1, "fro"))
                Ulag_k1, slag_k1, _ = np.linalg.svd(Q_red_k1.T @ V_lag_full_k1, full_matrices=False)
                B_lag_k1 = Ulag_k1[:, slag_k1 > 1e-9]
                lag_leak_len2_k1 = float(np.linalg.norm((np.eye(d_red_k1) - B_len2_k1 @ B_len2_k1.T) @ B_lag_k1, "fro"))
                Uc2_k1, sc2_k1, _ = np.linalg.svd((np.eye(d_red_k1) - B_lag_k1 @ B_lag_k1.T) @ B_len2_k1, full_matrices=False)
                B_comp2_k1 = Uc2_k1[:, sc2_k1 > 1e-7]
                H_pinv_k1 = np.linalg.pinv(H_full, rcond=1e-10)
                def _cubic_obs_vec_k1(q_v):
                    qm = [sum(q_v[a * d_su + I] * basis[I] for I in range(d_su)) for a in range(6)]
                    cm = []
                    for a in range(6):
                        ca = np.zeros((N, N), dtype=complex)
                        for b in range(6):
                            ca += 2.0 * (comm(qm[b], comm(qm[b], T_raw[a])) + comm(qm[b], comm(T_raw[b], qm[a])) + comm(T_raw[b], comm(qm[b], qm[a])))
                        cm.append(herm(ca))
                    cv = np.concatenate([np.real(B_mat @ cm[a].ravel()) for a in range(6)])
                    return float(np.linalg.norm(H_full @ (-H_pinv_k1 @ cv) + cv))
                def _cubic_obs_k1(v_red):
                    return _cubic_obs_vec_k1((Q_red_k1 @ v_red)[:dim_tot])
                lag_obs_k1 = [_cubic_obs_k1(B_lag_k1[:, i_c]) for i_c in range(B_lag_k1.shape[1])]
                comp2_obs_k1 = [_cubic_obs_k1(B_comp2_k1[:, i_c]) for i_c in range(B_comp2_k1.shape[1])]
                len1_obs_k1 = [_cubic_obs_k1(B_len1_k1[:, i_c]) for i_c in range(B_len1_k1.shape[1])]

                non_lag_k1_22_audit = None
                if name == "K1_S2xS2_(2,2)":
                    sig_22 = [
                        np.eye(2, dtype=complex),
                        np.array([[0, 1], [1, 0]], dtype=complex),
                        np.array([[0, -1j], [1j, 0]], dtype=complex),
                        np.array([[1, 0], [0, -1]], dtype=complex),
                    ]
                    E_22 = [[0.5 * np.kron(sig_22[i_p], sig_22[j_p]) for j_p in range(4)] for i_p in range(4)]
                    def _pack6_22(mats6):
                        return np.concatenate([np.real(B_mat @ mats6[a_p].ravel()) for a_p in range(6)])
                    nl_curve_eom_max = 0.0
                    nl_curve_gauss_max = 0.0
                    nl_curve_dL_max = 0.0
                    nl_curve_gram_I6_max = 0.0
                    lie_nonclosure_0p23 = 0.0
                    for s_nl in (0.23, 0.71):
                        Us_nl = [
                            expm(1j * s_nl * E_22[2][2]),
                            expm(1j * s_nl * E_22[1][1]),
                            expm(-1j * s_nl * (E_22[1][1] + E_22[2][2])),
                        ]
                        Xs_nl = [Us_nl[i_p] @ T_raw[i_p] @ Us_nl[i_p].conj().T for i_p in range(3)]
                        Ys_nl = [Us_nl[i_p] @ T_raw[i_p + 3] @ Us_nl[i_p].conj().T for i_p in range(3)]
                        Ks_nl = Xs_nl + Ys_nl
                        nl_curve_eom_max = max(
                            nl_curve_eom_max,
                            max(float(np.linalg.norm(sum(comm(Ks_nl[b_p], comm(Ks_nl[b_p], Ks_nl[a_p])) for b_p in range(6)) - lam_vec * Ks_nl[a_p], "fro")) for a_p in range(6)),
                        )
                        nl_curve_gauss_max = max(
                            nl_curve_gauss_max,
                            float(np.linalg.norm(sum(Om * J6_cur[a_p, b_p] * comm(Ks_nl[a_p], Ks_nl[b_p]) for a_p in range(6) for b_p in range(6)), "fro")),
                        )
                        nl_curve_dL_max = max(nl_curve_dL_max, float(np.linalg.norm(_eval_L_k1(Ks_nl) - _eval_L_k1(T_raw), "fro")))
                        gram_nl = np.array([[float(np.real(np.trace(Ks_nl[a_p] @ Ks_nl[b_p]))) for b_p in range(6)] for a_p in range(6)])
                        nl_curve_gram_I6_max = max(nl_curve_gram_I6_max, float(np.linalg.norm(gram_nl - np.eye(6), "fro")))
                        if abs(s_nl - 0.23) < 1e-12:
                            c12_nl = comm(Xs_nl[0], Xs_nl[1]) / 1j
                            c12_perp = c12_nl - sum(np.trace(Ks_nl[a_p] @ c12_nl) * Ks_nl[a_p] for a_p in range(6))
                            lie_nonclosure_0p23 = float(np.linalg.norm(c12_perp, "fro"))
                    q_nl_mats = [E_22[3][2], -E_22[3][1], E_22[1][2] - E_22[2][1], E_22[2][3], -E_22[1][3], -E_22[1][2] + E_22[2][1]]
                    q_nl_vec = _pack6_22(q_nl_mats)
                    q_nl_full = np.concatenate([q_nl_vec, np.zeros(dim_tot)])
                    a_m, b_m, c_m, d_m, e_m, f_m = E_22[2][3], E_22[3][2], E_22[1][3], E_22[3][1], E_22[1][2], E_22[2][1]
                    p_nl_mats = [4*a_m - b_m, -4*c_m + d_m, -5*e_m + 5*f_m, a_m - 4*b_m, -c_m + 4*d_m, -5*e_m + 5*f_m]
                    v_nl_mats = [2*a_m + 4*b_m, -2*c_m - 4*d_m, 2*e_m - 2*f_m, 4*a_m + 2*b_m, -4*c_m - 2*d_m, -2*e_m + 2*f_m]
                    pv_nl_full = np.concatenate([_pack6_22(p_nl_mats), _pack6_22(v_nl_mats)])
                    g_gen_nl = E_22[1][1] + E_22[2][2] - 2.0 * E_22[3][3]
                    g_nl_full = np.concatenate([_pack6_22([1j * comm(g_gen_nl, T_raw[a_p]) for a_p in range(6)]), np.zeros(dim_tot)])
                    # SO(3)-isotropy generator xi stabilizing T_0 (axis-1 spatial rotation + color A_1 + B_1):
                    def _xi_act_22(ms6):
                        cg_22 = T_raw[0] + T_raw[3]
                        out_x = []
                        for idx_m in range(6):
                            sp_m = np.zeros((4, 4), dtype=complex)
                            if idx_m == 1:
                                sp_m = -ms6[2]
                            elif idx_m == 2:
                                sp_m = +ms6[1]
                            elif idx_m == 4:
                                sp_m = -ms6[5]
                            elif idx_m == 5:
                                sp_m = +ms6[4]
                            out_x.append(sp_m - 1j * comm(cg_22, ms6[idx_m]))
                        return out_x
                    xi_T0_err = max(float(np.linalg.norm(m_i, "fro")) for m_i in _xi_act_22(T_raw))
                    xi_q_vec = _pack6_22(_xi_act_22(q_nl_mats))
                    quad_mom_val = float(((J_full_cur @ q_nl_vec) + xi_q_vec) @ xi_q_vec)
                    non_lag_k1_22_audit = {
                        "finite_s_max_eom_res": nl_curve_eom_max,
                        "finite_s_max_gauss_res": nl_curve_gauss_max,
                        "finite_s_max_ang_mom_diff": nl_curve_dL_max,
                        "finite_s_max_gram_I6_err": nl_curve_gram_I6_max,
                        "lie_bracket_nonclosure_norm_s0p23": lie_nonclosure_0p23,
                        "tangent_q_norm_sq": float(q_nl_vec @ q_nl_vec),
                        "tangent_q_Hcent_res": float(np.linalg.norm(H_full @ q_nl_vec)),
                        "tangent_q_Call_res": float(np.linalg.norm(C_all_k1 @ q_nl_full)),
                        "tangent_q_orth_to_lagrangian_6_err": float(np.linalg.norm(V_lag_full_k1.T @ q_nl_full)),
                        "tangent_q_orth_to_symmetries_err": float(np.linalg.norm(Q_sym_k1.T @ q_nl_full)),
                        "tangent_q_cubic_obstruction_res": _cubic_obs_vec_k1(q_nl_vec),
                        "preimage_pv_Call_res": float(np.linalg.norm(C_all_k1 @ pv_nl_full)),
                        "preimage_Apv_minus_3q_minus_gauge_res": float(np.linalg.norm((M_dimless @ pv_nl_full) - (3.0 * q_nl_full + g_nl_full))),
                        "isotropy_xi_T0_res": xi_T0_err,
                        "isotropy_q_xiq_Call_res": float(np.linalg.norm(C_all_k1 @ np.concatenate([q_nl_vec, xi_q_vec]))),
                        "isotropy_quadratic_momentum_Jq_plus_xiq_dot_xiq": quad_mom_val,
                    }

                jordan_audit = {
                    "gauss_physical_exact": j_k1,
                    "reduced_fixed_L12_U3_classification": {
                        "quotient_scope": "linearized_constraint_and_orbit_quotient_with_SO3_isotropy",
                        "rank_u3_phys": rank_u3_k1,
                        "n_indep_ang_mom": n_indep_L_k1,
                        "family_ang_mom_variation_norm": fam_dL_k1,
                        "d_reduced": d_red_k1,
                        "ker_A_red": kr1,
                        "ker_A2_red": kr2,
                        "ker_A3_red": kr3,
                        "n_length2_reduced_chains": kr2 - kr1,
                        "n_length1_reduced_modes": 2 * kr1 - kr2,
                        "max_velocity_norm": rk1_max_v,
                        "max_Hcent_q_norm": rk1_max_Hq,
                        "lagrangian_nonlinear_family": {
                            "basepoint_first_order_tangent_rank": int(B_lag_k1.shape[1]),
                            "generic_O3_quotient_principal_angle_dim": int(len(evals_S_k1)),
                            "residual_SO3_principal_angle_diag_equiv_err": so3_principal_angle_equiv_err,
                            "dim_complementary_length2_tangent_subspace": int(B_comp2_k1.shape[1]),
                            "nonlinear_eom_res": lag_nl_eom,
                            "nonlinear_gauss_res": lag_nl_gauss,
                            "nonlinear_ang_mom_diff": lag_nl_dL,
                            "nonlinear_Veff_diff": lag_nl_dV,
                            "gram_eigs_base": gram0_eigs_k1,
                            "gram_eigs_deformed": gramS_eigs_k1,
                            "tangent_Call_res": lag_Call_err_k1,
                            "tangent_min_sv_in_Qred": float(slag_k1[-1]),
                            "tangent_leak_out_of_len2": lag_leak_len2_k1,
                            "tangent_max_cubic_obstruction": float(max(lag_obs_k1)),
                        },
                        "complementary_svd_basis_column_cubic_checks": {
                            "comp2_svd_basis_cols_min_Hy_plus_c": float(min(comp2_obs_k1)),
                            "comp2_svd_basis_cols_max_Hy_plus_c": float(max(comp2_obs_k1)),
                            "len1_svd_basis_cols_min_Hy_plus_c": float(min(len1_obs_k1)),
                            "len1_svd_basis_cols_max_Hy_plus_c": float(max(len1_obs_k1)),
                        },
                        "non_lagrangian_intersecting_branch_and_isotropy_audit": non_lag_k1_22_audit,
                        "lab_frame_dim_ker_Hess_Vq": int(ker_Hq.shape[1]),
                        "lab_frame_max_J_inv_dim_in_ker_Hess_Vq": int(V_jinv_hq.shape[1]),
                    },
                }

            # Exact Gauss-preserving co-rotating internal dissipation:
            # F_diss = -2 gamma (I - P_g) v satisfies G^T F_diss == 0 identically, preserving C_gauss(eta, v) = 0!
            # Solving C_gauss = 0 via (eta, v) = (Q_p x, Q_p x_dot - 2 P_g W Q_p x) gives exact reduced equation:
            # x'' + 2 (W_eff + gamma I) x' + H_eff x = 0,  H_eff = Q_p^T H Q_p + 4 (P_g W Q_p)^T (P_g W Q_p),  W_eff = Q_p^T W Q_p.
            _, sc_chk, Vtc_chk = np.linalg.svd(C_gauss, full_matrices=True)
            Q_ker_chk = Vtc_chk[int(np.sum(sc_chk > 1e-9)) :].T
            M_gp_chk = np.block([[np.zeros((dim_tot, dim_tot)), np.eye(dim_tot)], [-H_full, -2.0 * W_full - 2.0e-4 * (np.eye(dim_tot) - P_g)]])
            M_nv_chk = np.block([[np.zeros((dim_tot, dim_tot)), np.eye(dim_tot)], [-H_full, -2.0 * W_full - 2.0e-4 * np.eye(dim_tot)]])
            gp_cdot_err = float(np.linalg.norm(C_gauss @ M_gp_chk @ Q_ker_chk, "fro"))
            nv_cdot_viol = float(np.linalg.norm(C_gauss @ M_nv_chk @ Q_ker_chk, "fro"))
            ktc_rows = []
            dp = H_eff.shape[0]
            for gam_val in [1.0e-4, 1.0e-3, 1.0e-2]:
                M_damp = np.block([[np.zeros((dp, dp)), np.eye(dp)], [-H_eff, -2.0 * (W_eff + gam_val * np.eye(dp))]])
                ev_d = eig(M_damp, left=False, right=False)
                grow_re = sorted([float(z.real) for z in ev_d if z.real > 1e-9], reverse=True)
                ktc_rows.append({
                    "gamma": gam_val,
                    "n_growing_modes": len(grow_re),
                    "max_Re_lambda": grow_re[0] if grow_re else 0.0,
                    "max_Re_over_sqrt_gamma": (grow_re[0] / math.sqrt(gam_val)) if grow_re else 0.0,
                })
            ktc_damping = {
                "dissipation_law": "gauss_preserving_corotating_internal_-2gamma_(I-Pg)v",
                "extra_projection_term_frob_norm": float(np.linalg.norm(extra_proj, "fro")),
                "gauss_conservation_Cdot_err_at_1e4": gp_cdot_err,
                "naive_rayleigh_Cdot_violation_at_1e4": nv_cdot_viol,
                "gamma_scan": ktc_rows,
            }

        has_jordan = bool(
            jordan_audit is not None
            and (
                (jordan_audit.get("gauss_physical_150D_exact_fp", {}).get("ker_A2", 0) > jordan_audit.get("gauss_physical_150D_exact_fp", {}).get("ker_A", 0))
                or (jordan_audit.get("gauss_physical_exact", {}).get("ker_A2", 0) > jordan_audit.get("gauss_physical_exact", {}).get("ker_A", 0))
            )
        )
        out[name] = {
            "N": N,
            "Omega_rot": Om,
            "bg_gauss_err": gauss_bg_err,
            "linearized_gauss_conservation_err": gauss_cons_err,
            "static_neg_mass_n_tachyons": n_stat_tach,
            "rotating_coriolis_n_unstable_all": n_unstab_all,
            "rotating_coriolis_n_unstable_gauss_phys": n_unstab_gauss,
            "rotating_max_growth_rate_over_Om": float(max_re_gauss / Om),
            "exponentially_neutral_no_Re_gt_0": bool(n_unstab_gauss == 0 and n_stat_tach > 0),
            "has_nonsemisimple_jordan_chains": has_jordan,
            "jordan_and_krein_audit": jordan_audit,
            "kelvin_tait_chetaev_damping": ktc_damping,
        }
    return out


def _build_adjoint_ops(T, basis, B_mat):
    d_su = len(basis)
    A_ops = [np.zeros((d_su, d_su), dtype=complex) for _ in range(6)]
    for a in range(6):
        for J, EJ in enumerate(basis):
            A_ops[a][:, J] = B_mat @ comm(T[a], EJ).ravel()
    return A_ops


def _bgf_matrix_from_adj(A_ops, M2_vec, mu, C):
    d_su = A_ops[0].shape[0]
    B_op = sum(Aa @ Aa for Aa in A_ops)
    H_bgf = np.zeros((6 * d_su, 6 * d_su), dtype=complex)
    for a in range(6):
        for b in range(6):
            blk = 2.0 * (A_ops[a] @ A_ops[b] - A_ops[b] @ A_ops[a])
            if a == b:
                blk = blk + B_op + M2_vec[a] * np.eye(d_su)
            if abs(mu) > 0.0:
                for c in range(6):
                    if abs(C[a, b, c]) > 1e-15:
                        blk = blk - 1j * mu * C[a, b, c] * A_ops[c]
            H_bgf[a * d_su : (a + 1) * d_su, b * d_su : (b + 1) * d_su] = blk
    H_r = np.real(H_bgf)
    B_r = np.real(B_op)
    return 0.5 * (H_r + H_r.T), 0.5 * (B_r + B_r.T)


def _bgf_deriv_from_adj(A_ops, dA_ops, mu, C):
    d_su = A_ops[0].shape[0]
    dB = sum(A_ops[c] @ dA_ops[c] + dA_ops[c] @ A_ops[c] for c in range(6))
    dH = np.zeros((6 * d_su, 6 * d_su), dtype=complex)
    for a in range(6):
        for b in range(6):
            blk = 2.0 * (
                (dA_ops[a] @ A_ops[b] - A_ops[b] @ dA_ops[a])
                + (A_ops[a] @ dA_ops[b] - dA_ops[b] @ A_ops[a])
            )
            if a == b:
                blk = blk + dB
            if abs(mu) > 0.0:
                for c in range(6):
                    if abs(C[a, b, c]) > 1e-15:
                        blk = blk - 1j * mu * C[a, b, c] * dA_ops[c]
            dH[a * d_su : (a + 1) * d_su, b * d_su : (b + 1) * d_su] = blk
    dH_r = np.real(dH)
    return 0.5 * (dH_r + dH_r.T)


def _eval_bgf_bosonic_spectra(T, M2_vec, mu, C, basis, B_mat):
    A_ops = _build_adjoint_ops(T, basis, B_mat)
    H_bgf, Box_mat = _bgf_matrix_from_adj(A_ops, M2_vec, mu, C)
    return eigh(H_bgf, eigvals_only=True), eigh(Box_mat, eigvals_only=True)


def _eval_bgf_1loop_cw_spectra(T, M2_vec, mu, C, basis, B_mat, mu_f=0.0):
    ev_bgf, ev_box = _eval_bgf_bosonic_spectra(T, M2_vec, mu, C, basis, B_mat)
    ev_f = compute_dirac_kk_spectrum(T, C=C, mu_f=mu_f)
    return ev_bgf, ev_box, ev_f


def _cw_supertraces_from_specs(ev_bgf, ev_box, ev_f, lam_vec):
    assert float(np.min(ev_bgf)) > -1e-6
    assert float(np.min(ev_box)) > -1e-9 and float(np.min(ev_f)) > -1e-9

    def _x2lnx(arr):
        p = arr[arr > 1e-14]
        return float(np.sum((p ** 2) * np.log(p / lam_vec)))

    str2 = float(np.sum(ev_bgf) + 2.0 * np.sum(ev_box) - np.sum(ev_f))
    str4 = float(np.sum(ev_bgf ** 2) + 2.0 * np.sum(ev_box ** 2) - np.sum(ev_f ** 2))
    str4ln = _x2lnx(ev_bgf) + 2.0 * _x2lnx(ev_box) - _x2lnx(ev_f)
    return str2, str4, str4ln


def audit_cw_radiative_moduli_lifting():
    targets = [
        ("K2_PiCP2_n1_(N=3)", build_K2_cp2(1)),
        ("K2_PiCP2_n2_(N=6)", build_K2_cp2(2)),
        ("K3_PiFlag_(1,1)_(N=8)", build_K3_flag(1, 1)),
        ("K5_T2_in_T3_(N=3)", build_K5_t2_in_t3(3)),
        ("K5_T2_in_T3_(N=4)", build_K5_t2_in_t3(4)),
    ]

    so6_basis = []
    for i in range(6):
        for j in range(i + 1, 6):
            A = np.zeros((6, 6), dtype=float)
            A[i, j] = 1.0
            A[j, i] = -1.0
            so6_basis.append(A)

    cw_pref = 1.0 / (64.0 * math.pi ** 2)
    results = {}

    for name, (T0, C) in targets:
        N = T0[0].shape[0]
        basis = sun_basis(N)
        d_su = len(basis)
        dim_tot = 6 * d_su

        lam_vec = float(
            np.real(np.trace(T0[0] @ sum(comm(T0[b], comm(T0[b], T0[0])) for b in range(6))))
            / (np.linalg.norm(T0[0], "fro") ** 2)
        )
        my0 = sum(1j * C[0, b, c] * (T0[b] @ T0[c]) for b in range(6) for c in range(6) if abs(C[0, b, c]) > 1e-15)
        c_my = float(np.real(np.trace(T0[0] @ my0)) / (np.linalg.norm(T0[0], "fro") ** 2))
        M2_vec = [0.5 * lam_vec] * 6
        mu = -(lam_vec + 0.5 * lam_vec) / c_my

        hm = build_exact_hessian_and_kk(T0, M2_vec, mu, C, verify_fd=False, return_evecs=True)
        Q_phys = hm["Q_phys"]
        B_mat = hm["B_mat"]
        ev = hm["eigs_phys"]
        evec = hm["evecs_phys"]
        zmask = np.abs(ev) < 1e-7
        Z_full = Q_phys @ evec[:, zmask]
        V_mass = Q_phys @ evec[:, ~zmask]
        inv_ev_m = 1.0 / ev[~zmask]

        L_mat = np.column_stack([
            (np.einsum("ad,dbc->abc", A, C) + np.einsum("bd,adc->abc", A, C) + np.einsum("cd,abd->abc", A, C)).ravel()
            for A in so6_basis
        ])
        _, s_c, Vt_c = np.linalg.svd(L_mat, full_matrices=True)
        stab_As = [sum(sv[k] * so6_basis[k] for k in range(15)) for sv in Vt_c[s_c < 1e-10]]
        gcols = []
        for A in stab_As:
            v = np.zeros(dim_tot, dtype=float)
            for a in range(6):
                v[a * d_su : (a + 1) * d_su] = np.real(B_mat @ sum(A[a, b] * T0[b] for b in range(6)).ravel())
            gcols.append(Q_phys @ (Q_phys.T @ v))
        Ug, sg, _ = np.linalg.svd(np.column_stack(gcols), full_matrices=False)
        Q_gold = Ug[:, sg > 1e-9]
        n_gold = int(Q_gold.shape[1])

        Z_orth = Z_full - Q_gold @ (Q_gold.T @ Z_full)
        Ue, se, _ = np.linalg.svd(Z_orth, full_matrices=False)
        Q_extra = Ue[:, se > 1e-6]
        n_extra = int(Q_extra.shape[1])

        def vec_to_T(vec):
            return [sum(vec[a * d_su + I] * basis[I] for I in range(d_su)) for a in range(6)]

        def grad_to_vec(grads):
            v = np.zeros(dim_tot, dtype=float)
            for a in range(6):
                v[a * d_su : (a + 1) * d_su] = np.real(B_mat @ grads[a].ravel())
            return v

        def d3_bilin(dT1, dT2):
            res_g = []
            for a in range(6):
                g = np.zeros((N, N), dtype=complex)
                for b in range(6):
                    g += (
                        comm(dT1[b], comm(dT2[b], T0[a])) + comm(dT2[b], comm(dT1[b], T0[a]))
                        + comm(dT1[b], comm(T0[b], dT2[a])) + comm(dT2[b], comm(T0[b], dT1[a]))
                        + comm(T0[b], comm(dT1[b], dT2[a])) + comm(T0[b], comm(dT2[b], dT1[a]))
                    )
                    for c in range(6):
                        if abs(C[a, b, c]) > 1e-15:
                            g += 1j * mu * C[a, b, c] * (dT1[b] @ dT2[c] + dT2[b] @ dT1[c])
                res_g.append(herm(g))
            return grad_to_vec(res_g)

        ev0_b, ev0_x, ev0_f = _eval_bgf_1loop_cw_spectra(T0, M2_vec, mu, C, basis, B_mat)
        s0_2, s0_4, s0_4l = _cw_supertraces_from_specs(ev0_b, ev0_x, ev0_f, lam_vec)
        v0_tree = eval_potential(T0, M2_vec, mu, C)

        A_gold = stab_As[0]
        v_ag = np.zeros(dim_tot, dtype=float)
        for a in range(6):
            v_ag[a * d_su : (a + 1) * d_su] = np.real(B_mat @ sum(A_gold[a, b] * T0[b] for b in range(6)).ravel())
        nrm_ag = float(np.linalg.norm(Q_phys.T @ v_ag))
        if nrm_ag < 1e-9:
            for A_cand in stab_As:
                vc = np.zeros(dim_tot, dtype=float)
                for a in range(6):
                    vc[a * d_su : (a + 1) * d_su] = np.real(B_mat @ sum(A_cand[a, b] * T0[b] for b in range(6)).ravel())
                nrm_c = float(np.linalg.norm(Q_phys.T @ vc))
                if nrm_c > 1e-9:
                    A_gold = A_cand
                    nrm_ag = nrm_c
                    break
        A_gold_unit = A_gold / nrm_ag
        eps_g = 0.05
        Rp = expm(eps_g * A_gold_unit)
        Rm = expm(-eps_g * A_gold_unit)
        Tgp = [sum(Rp[a, b] * T0[b] for b in range(6)) for a in range(6)]
        Tgm = [sum(Rm[a, b] * T0[b] for b in range(6)) for a in range(6)]
        egp_b, egp_x, egp_f = _eval_bgf_1loop_cw_spectra(Tgp, M2_vec, mu, C, basis, B_mat)
        egm_b, egm_x, egm_f = _eval_bgf_1loop_cw_spectra(Tgm, M2_vec, mu, C, basis, B_mat)
        _, _, sgp_4l = _cw_supertraces_from_specs(egp_b, egp_x, egp_f, lam_vec)
        _, _, sgm_4l = _cw_supertraces_from_specs(egm_b, egm_x, egm_f, lam_vec)
        gold_max_spec_diff = max(
            float(np.max(np.abs(egp_b - ev0_b))),
            float(np.max(np.abs(egp_x - ev0_x))),
            float(np.max(np.abs(egp_f - ev0_f))),
        )
        gold_d2_str4ln = (sgp_4l + sgm_4l - 2.0 * s0_4l) / (eps_g ** 2)
        gold_d2_Vcw = cw_pref * gold_d2_str4ln

        extra_modes_out = []
        full_cw_hess_eigs = []
        full_str4_hess_max_abs = 0.0
        phase_diagram_m2_scan = []
        phase_diagram_str_m2_zero_locus = []
        msbar_evanescent_d2_shift = None
        boundary_m2_0_min_ev_bgf = None
        cubic_tensor_max_across_m2 = 0.0

        if n_extra > 0:
            dTs = [vec_to_T(Q_extra[:, m]) for m in range(n_extra)]
            y2_mat = [[None] * n_extra for _ in range(n_extra)]
            cubic_obs = []
            for m in range(n_extra):
                for n in range(m, n_extra):
                    d3v = d3_bilin(dTs[m], dTs[n])
                    if m == n:
                        cubic_obs.append(float(np.linalg.norm(Z_full.T @ d3v)))
                    y2_T = vec_to_T(-V_mass @ (inv_ev_m * (V_mass.T @ d3v)))
                    y2_mat[m][n] = y2_mat[n][m] = y2_T

            # Verify full extra-moduli cubic tensor Z_full^T D^3 V[m, n] vanishes across M^2/lam in {0.25, 0.50, 0.65}
            for r_cub in [0.25, 0.50, 0.65]:
                mu_cub = -(1.0 + r_cub) * lam_vec / c_my
                for m in range(n_extra):
                    for n in range(m, n_extra):
                        res_cg = []
                        for a in range(6):
                            g_c = np.zeros((N, N), dtype=complex)
                            for b in range(6):
                                g_c += (
                                    comm(dTs[m][b], comm(dTs[n][b], T0[a])) + comm(dTs[n][b], comm(dTs[m][b], T0[a]))
                                    + comm(dTs[m][b], comm(T0[b], dTs[n][a])) + comm(dTs[n][b], comm(T0[b], dTs[m][a]))
                                    + comm(T0[b], comm(dTs[m][b], dTs[n][a])) + comm(T0[b], comm(dTs[n][b], dTs[m][a]))
                                )
                                for c in range(6):
                                    if abs(C[a, b, c]) > 1e-15:
                                        g_c += 1j * mu_cub * C[a, b, c] * (dTs[m][b] @ dTs[n][c] + dTs[n][b] @ dTs[m][c])
                            res_cg.append(herm(g_c))
                        cubic_tensor_max_across_m2 = max(
                            cubic_tensor_max_across_m2,
                            float(np.linalg.norm(Z_full.T @ grad_to_vec(res_cg))),
                        )

            eps1, eps2 = 1.0e-2, 5.0e-3
            H_cw_5e3 = np.zeros((n_extra, n_extra), dtype=float)
            H_str4_5e3 = np.zeros((n_extra, n_extra), dtype=float)
            for m in range(n_extra):
                vals_e = []
                for eps_v in [eps1, eps2]:
                    Tp = [T0[a] + eps_v * dTs[m][a] + 0.5 * (eps_v ** 2) * y2_mat[m][m][a] for a in range(6)]
                    Tm = [T0[a] - eps_v * dTs[m][a] + 0.5 * (eps_v ** 2) * y2_mat[m][m][a] for a in range(6)]
                    p2, p4, p4l = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tp, M2_vec, mu, C, basis, B_mat), lam_vec)
                    m2, m4, m4l = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tm, M2_vec, mu, C, basis, B_mat), lam_vec)
                    d2_2 = (p2 + m2 - 2.0 * s0_2) / (eps_v ** 2)
                    d2_4 = (p4 + m4 - 2.0 * s0_4) / (eps_v ** 2)
                    d2_4l = (p4l + m4l - 2.0 * s0_4l) / (eps_v ** 2)
                    v_q = (eval_potential(Tp, M2_vec, mu, C) + eval_potential(Tm, M2_vec, mu, C) - 2.0 * v0_tree) / (2.0 * eps_v ** 4)
                    vals_e.append((d2_2, d2_4, d2_4l, v_q))
                d2_str2_rich = (4.0 * vals_e[1][0] - vals_e[0][0]) / 3.0
                d2_str4_rich = (4.0 * vals_e[1][1] - vals_e[0][1]) / 3.0
                d2_str4ln_rich = (4.0 * vals_e[1][2] - vals_e[0][2]) / 3.0
                H_str4_5e3[m, m] = vals_e[1][1]
                H_cw_5e3[m, m] = vals_e[1][2]
                extra_modes_out.append({
                    "mode_idx": m,
                    "tree_cubic_moduli_err": cubic_obs[m],
                    "tree_quartic_valley_coeff_eps1e2": vals_e[0][3],
                    "d2_STr_M2_richardson": d2_str2_rich,
                    "d2_STr_M4_richardson": d2_str4_rich,
                    "d2_STr_M4_ln_M2_richardson": d2_str4ln_rich,
                    "d2_V_CW_dphi2_richardson": cw_pref * d2_str4ln_rich,
                    "positively_lifted": bool(d2_str4ln_rich > 1.0),
                })

            for m in range(n_extra):
                for n in range(m + 1, n_extra):
                    y_pp = [y2_mat[m][m][a] + 2.0 * y2_mat[m][n][a] + y2_mat[n][n][a] for a in range(6)]
                    y_pm = [y2_mat[m][m][a] - 2.0 * y2_mat[m][n][a] + y2_mat[n][n][a] for a in range(6)]
                    Tpp = [T0[a] + eps2 * (dTs[m][a] + dTs[n][a]) + 0.5 * (eps2 ** 2) * y_pp[a] for a in range(6)]
                    Tmm = [T0[a] - eps2 * (dTs[m][a] + dTs[n][a]) + 0.5 * (eps2 ** 2) * y_pp[a] for a in range(6)]
                    Tpm = [T0[a] + eps2 * (dTs[m][a] - dTs[n][a]) + 0.5 * (eps2 ** 2) * y_pm[a] for a in range(6)]
                    Tmp = [T0[a] - eps2 * (dTs[m][a] - dTs[n][a]) + 0.5 * (eps2 ** 2) * y_pm[a] for a in range(6)]
                    _, a4, a4l = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tpp, M2_vec, mu, C, basis, B_mat), lam_vec)
                    _, b4, b4l = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tmm, M2_vec, mu, C, basis, B_mat), lam_vec)
                    _, c4, c4l = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tpm, M2_vec, mu, C, basis, B_mat), lam_vec)
                    _, d4, d4l = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tmp, M2_vec, mu, C, basis, B_mat), lam_vec)
                    H_str4_5e3[m, n] = H_str4_5e3[n, m] = (a4 + b4 - c4 - d4) / (4.0 * eps2 ** 2)
                    H_cw_5e3[m, n] = H_cw_5e3[n, m] = (a4l + b4l - c4l - d4l) / (4.0 * eps2 ** 2)

            full_cw_hess_eigs = [float(x) for x in eigh(cw_pref * H_cw_5e3, eigvals_only=True)]
            full_str4_hess_max_abs = float(np.max(np.abs(H_str4_5e3)))

            tr_mf1_sq = compute_myers_fermion_mass_trace_sq(C)
            Tp1 = [T0[a] + eps1 * dTs[0][a] + 0.5 * (eps1 ** 2) * y2_mat[0][0][a] for a in range(6)]
            Tm1 = [T0[a] - eps1 * dTs[0][a] + 0.5 * (eps1 ** 2) * y2_mat[0][0][a] for a in range(6)]
            Tp2 = [T0[a] + eps2 * dTs[0][a] + 0.5 * (eps2 ** 2) * y2_mat[0][0][a] for a in range(6)]
            Tm2 = [T0[a] - eps2 * dTs[0][a] + 0.5 * (eps2 ** 2) * y2_mat[0][0][a] for a in range(6)]
            eb_b0, _ = _eval_bgf_bosonic_spectra(Tp1, [0.0] * 6, -lam_vec / c_my, C, basis, B_mat)
            boundary_m2_0_min_ev_bgf = float(np.min(eb_b0))
            assert boundary_m2_0_min_ev_bgf < -1e-3

            _, x1p = _eval_bgf_bosonic_spectra(Tp1, M2_vec, mu, C, basis, B_mat)
            _, x1m = _eval_bgf_bosonic_spectra(Tm1, M2_vec, mu, C, basis, B_mat)
            _, x2p = _eval_bgf_bosonic_spectra(Tp2, M2_vec, mu, C, basis, B_mat)
            _, x2m = _eval_bgf_bosonic_spectra(Tm2, M2_vec, mu, C, basis, B_mat)
            b4_0 = float(np.sum(ev0_x ** 2))
            d2_b4_1 = (float(np.sum(x1p ** 2)) + float(np.sum(x1m ** 2)) - 2.0 * b4_0) / (eps1 ** 2)
            d2_b4_2 = (float(np.sum(x2p ** 2)) + float(np.sum(x2m ** 2)) - 2.0 * b4_0) / (eps2 ** 2)
            msbar_evanescent_d2_shift = cw_pref * 2.0 * ((4.0 * d2_b4_2 - d2_b4_1) / 3.0)

            def _valley_y2_at(ratio_v):
                M2_r = [ratio_v * lam_vec] * 6
                mu_r = -(1.0 + ratio_v) * lam_vec / c_my
                hm_r = build_exact_hessian_and_kk(T0, M2_r, mu_r, C, verify_fd=False, return_evecs=True)
                Qp_r, ev_r, evec_r = hm_r["Q_phys"], hm_r["eigs_phys"], hm_r["evecs_phys"]
                Vm_r = Qp_r @ evec_r[:, np.abs(ev_r) >= 1e-7]
                inv_r = 1.0 / ev_r[np.abs(ev_r) >= 1e-7]
                dT0 = dTs[0]
                res_g = []
                for a in range(6):
                    g = np.zeros((N, N), dtype=complex)
                    for b in range(6):
                        g += 2.0 * (
                            comm(dT0[b], comm(dT0[b], T0[a]))
                            + comm(dT0[b], comm(T0[b], dT0[a]))
                            + comm(T0[b], comm(dT0[b], dT0[a]))
                        )
                        for c in range(6):
                            if abs(C[a, b, c]) > 1e-15:
                                g += 2.0j * mu_r * C[a, b, c] * (dT0[b] @ dT0[c])
                    res_g.append(herm(g))
                d3v = np.concatenate([np.real(B_mat @ res_g[a].ravel()) for a in range(6)])
                y2_v = -Vm_r @ (inv_r * (Vm_r.T @ d3v))
                return [sum(y2_v[a * d_su + I] * basis[I] for I in range(d_su)) for a in range(6)]

            def _eval_rich_at(ratio_v, mf_v, y2_loc=None):
                M2_v = [ratio_v * lam_vec] * 6
                mu_v = -(1.0 + ratio_v) * lam_vec / c_my
                y2_use = y2_loc if y2_loc is not None else _valley_y2_at(ratio_v)
                e_a, e_b = 2.0e-3, 1.0e-3
                Tp_a = [T0[a] + e_a * dTs[0][a] + 0.5 * (e_a ** 2) * y2_use[a] for a in range(6)]
                Tm_a = [T0[a] - e_a * dTs[0][a] + 0.5 * (e_a ** 2) * y2_use[a] for a in range(6)]
                Tp_b = [T0[a] + e_b * dTs[0][a] + 0.5 * (e_b ** 2) * y2_use[a] for a in range(6)]
                Tm_b = [T0[a] - e_b * dTs[0][a] + 0.5 * (e_b ** 2) * y2_use[a] for a in range(6)]
                e0 = _eval_bgf_1loop_cw_spectra(T0, M2_v, mu_v, C, basis, B_mat, mu_f=mf_v)
                ep1 = _eval_bgf_1loop_cw_spectra(Tp_a, M2_v, mu_v, C, basis, B_mat, mu_f=mf_v)
                em1 = _eval_bgf_1loop_cw_spectra(Tm_a, M2_v, mu_v, C, basis, B_mat, mu_f=mf_v)
                ep2 = _eval_bgf_1loop_cw_spectra(Tp_b, M2_v, mu_v, C, basis, B_mat, mu_f=mf_v)
                em2 = _eval_bgf_1loop_cw_spectra(Tm_b, M2_v, mu_v, C, basis, B_mat, mu_f=mf_v)
                s20, s40, s4l0 = _cw_supertraces_from_specs(*e0, lam_vec)
                _, p4_1, p4l_1 = _cw_supertraces_from_specs(*ep1, lam_vec)
                _, m4_1, m4l_1 = _cw_supertraces_from_specs(*em1, lam_vec)
                _, p4_2, p4l_2 = _cw_supertraces_from_specs(*ep2, lam_vec)
                _, m4_2, m4l_2 = _cw_supertraces_from_specs(*em2, lam_vec)
                d2_4_r = (4.0 * ((p4_2 + m4_2 - 2.0 * s40) / e_b ** 2) - ((p4_1 + m4_1 - 2.0 * s40) / e_a ** 2)) / 3.0
                d2_4l_r = (4.0 * ((p4l_2 + m4l_2 - 2.0 * s4l0) / e_b ** 2) - ((p4l_1 + m4l_1 - 2.0 * s4l0) / e_a ** 2)) / 3.0
                return {
                    "M2_over_lam": ratio_v,
                    "mu_bos": float(mu_v),
                    "mu_f": float(mf_v),
                    "STr_M2_0": s20,
                    "min_ev_bgf_at_Tp": float(np.min(ep1[0])),
                    "d2_STr_M4_richardson": d2_4_r,
                    "d2_STr_M4_ln_M2_richardson": d2_4l_r,
                    "d2_V_CW_DRbar_dphi2": cw_pref * d2_4l_r,
                    "muR_independence_d2_S4_over_64pi2": cw_pref * d2_4_r,
                    "radiative_phase": "stabilized" if d2_4l_r > 0.0 else "tachyonic",
                }

            y2_cache = {}
            for r_val in [0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.25, 0.50, 0.65]:
                y2_cache[r_val] = _valley_y2_at(r_val)
                phase_diagram_m2_scan.append(_eval_rich_at(r_val, 0.0, y2_loc=y2_cache[r_val]))
            # Full STr(M^2)=0 locus down to small r=0.005 (capturing small-r negative curvature even for mu_f*mu_bos < 0)
            for r_val in [0.005, 0.01, 0.02, 0.05, 0.10, 0.25, 0.50, 0.65]:
                mu_v = -(1.0 + r_val) * lam_vec / c_my
                mf_star = math.sqrt(6.0 * r_val * lam_vec / tr_mf1_sq)
                mf_susy_aligned = -math.copysign(mf_star, mu_v)
                mf_anti_aligned = +math.copysign(mf_star, mu_v)
                row_susy = _eval_rich_at(r_val, mf_susy_aligned, y2_loc=y2_cache[r_val])
                row_susy["alignment"] = "SUSY_aligned_muf_mu_lt_0"
                assert abs(row_susy["STr_M2_0"]) < 1e-10
                row_anti = _eval_rich_at(r_val, mf_anti_aligned, y2_loc=y2_cache[r_val])
                row_anti["alignment"] = "anti_aligned_muf_mu_gt_0"
                assert abs(row_anti["STr_M2_0"]) < 1e-10
                phase_diagram_str_m2_zero_locus.extend([row_susy, row_anti])

            # Exact analytical mu_R-independence verification:
            # 1) H_Q4 phi = lam_vec phi and H_Q3 phi = c_my phi on Q_extra (r-independence of zero modes)
            # 2) Exact d^2 Q_2 / dphi_m dphi_n == 0 and d^2 Q_3 / dphi_m dphi_n == 0 along curved valley!
            hm_q4 = build_exact_hessian_and_kk(T0, [0.0] * 6, 0.0, C, verify_fd=False, return_evecs=True)
            hm_q3p = build_exact_hessian_and_kk(T0, [0.0] * 6, 1.0, C, verify_fd=False, return_evecs=True)
            Q4, e4, V4 = hm_q4["Q_phys"], hm_q4["eigs_phys"], hm_q4["evecs_phys"]
            Q3, e3, V3 = hm_q3p["Q_phys"], hm_q3p["eigs_phys"], hm_q3p["evecs_phys"]
            H_q4_f = (Q4 @ V4) @ (e4[:, None] * (Q4 @ V4).T)
            H_q3_f = (Q3 @ V3) @ (e3[:, None] * (Q3 @ V3).T) - H_q4_f
            err_Hq4 = float(np.max(np.abs(Q_phys.T @ (H_q4_f @ Q_extra - lam_vec * Q_extra))))
            err_Hq3 = float(np.max(np.abs(Q_phys.T @ (H_q3_f @ Q_extra - c_my * Q_extra))))
            max_exact_d2_Q2 = 0.0
            max_exact_d2_Q3 = 0.0
            for m in range(n_extra):
                for n in range(m, n_extra):
                    y2_mn = y2_mat[m][n]
                    d2_q2 = 2.0 * float(sum(np.real(np.trace(dTs[m][a] @ dTs[n][a] + T0[a] @ y2_mn[a])) for a in range(6)))
                    d2_q3 = float(np.real(1j * sum(
                        C[a, b, c] * np.trace(3.0 * y2_mn[a] @ T0[b] @ T0[c] + 3.0 * T0[a] @ (dTs[m][b] @ dTs[n][c] + dTs[n][b] @ dTs[m][c]))
                        for a in range(6) for b in range(6) for c in range(6) if abs(C[a, b, c]) > 1e-15
                    )))
                    max_exact_d2_Q2 = max(max_exact_d2_Q2, abs(d2_q2))
                    max_exact_d2_Q3 = max(max_exact_d2_Q3, abs(d2_q3))
            # Tight Richardson-extrapolated critical r_c roots for both mu_f=0 and SUSY-aligned STr(M^2)=0 locus
            def _fast_d2V(rv, susy_mode):
                M2_r = [rv * lam_vec] * 6
                mu_r = -(1.0 + rv) * lam_vec / c_my
                mf_r = 0.0 if (not susy_mode) else -math.copysign(math.sqrt(6.0 * rv * lam_vec / tr_mf1_sq), mu_r)
                y2_r = _valley_y2_at(rv)
                _, _, s0_r = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(T0, M2_r, mu_r, C, basis, B_mat, mu_f=mf_r), lam_vec)
                vals_r = []
                for eps_r in (2.0e-3, 1.0e-3):
                    Tp_r = [T0[a] + eps_r * dTs[0][a] + 0.5 * (eps_r ** 2) * y2_r[a] for a in range(6)]
                    Tm_r = [T0[a] - eps_r * dTs[0][a] + 0.5 * (eps_r ** 2) * y2_r[a] for a in range(6)]
                    _, _, sp_r = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tp_r, M2_r, mu_r, C, basis, B_mat, mu_f=mf_r), lam_vec)
                    _, _, sm_r = _cw_supertraces_from_specs(*_eval_bgf_1loop_cw_spectra(Tm_r, M2_r, mu_r, C, basis, B_mat, mu_f=mf_r), lam_vec)
                    vals_r.append(cw_pref * (sp_r + sm_r - 2.0 * s0_r) / (eps_r ** 2))
                return (4.0 * vals_r[1] - vals_r[0]) / 3.0

            rc_muf0 = float(brentq(lambda rv: _fast_d2V(rv, False), 0.005, 0.25, xtol=1e-7))
            rc_susy = float(brentq(lambda rv: _fast_d2V(rv, True), 0.002, 0.20, xtol=1e-7))
            # Exact analytical linear massless-mode splitting audit P0 B'(0) P0 (IR log-singularity criterion):
            lin_split_rows = {}
            A0_ls = _build_adjoint_ops(T0, basis, B_mat)
            dA_ls_list = [_build_adjoint_ops(dTs[m_ls], basis, B_mat) for m_ls in range(n_extra)]
            r_ls_list = [0.005, 0.01, 0.25, 0.50] if N == 8 else [0.005, 0.05, 0.25, 0.50]
            for r_ls in r_ls_list:
                M2_ls = [r_ls * lam_vec] * 6
                mu_ls = -(1.0 + r_ls) * lam_vec / c_my
                B0_ls, _ = _bgf_matrix_from_adj(A0_ls, M2_ls, mu_ls, C)
                ev0_ls, evec0_ls = eigh(B0_ls)
                P0_ls = evec0_ls[:, np.abs(ev0_ls) < 1e-7]
                max_s2_ls = 0.0
                for m_ls in range(n_extra):
                    Bp_ls = _bgf_deriv_from_adj(A0_ls, dA_ls_list[m_ls], mu_ls, C)
                    proj_ls = 0.5 * (P0_ls.T @ Bp_ls @ P0_ls + (P0_ls.T @ Bp_ls @ P0_ls).T)
                    max_s2_ls = max(max_s2_ls, float(np.sum(eigh(proj_ls, eigvals_only=True) ** 2)))
                lin_split_rows[f"r={r_ls:.3f}"] = {"dim_ker_B0": int(P0_ls.shape[1]), "max_sum_s2_all_extra": max_s2_ls}
            exact_muR_proof_info = {
                "r_independent_H_Q4_eig_err": err_Hq4,
                "r_independent_H_Q3_eig_err": err_Hq3,
                "exact_curved_valley_max_abs_d2_Q2": max_exact_d2_Q2,
                "exact_curved_valley_max_abs_d2_Q3": max_exact_d2_Q3,
                "r_c_muf0_brentq": rc_muf0,
                "r_c_STrM2_zero_SUSY_aligned_brentq": rc_susy,
                "linear_splitting_P0_Bprime_P0_audit": lin_split_rows,
            }
        else:
            exact_muR_proof_info = None

        results[name] = {
            "N": N,
            "scheme": "DR_bar_Feynman_BGF_xi1",
            "M2_over_lam": 0.5,
            "n_goldstone_modes": n_gold,
            "n_extra_non_goldstone_moduli": n_extra,
            "goldstone_exact_orbit_max_spec_diff": gold_max_spec_diff,
            "goldstone_exact_orbit_d2_STr_M4_ln_M2": gold_d2_str4ln,
            "goldstone_exact_orbit_d2_V_CW": gold_d2_Vcw,
            "extra_moduli_diagonal_richardson": extra_modes_out,
            "extra_moduli_full_CW_hessian_eigs_M2": full_cw_hess_eigs,
            "extra_moduli_full_STr_M4_hessian_max_abs_eps5e3": full_str4_hess_max_abs,
            "exact_analytic_muR_invariance_proof": exact_muR_proof_info,
            "msbar_evanescent_d2_V_CW_shift": msbar_evanescent_d2_shift,
            "boundary_M2_eq_0_tree_level_min_ev_bgf_eps1e2": boundary_m2_0_min_ev_bgf,
            "all_extra_moduli_positively_stabilized_at_M2_0p5_muf0": bool(n_extra == 0 or min(full_cw_hess_eigs) > 0.0),
            "cubic_tensor_max_across_M2_025_050_065": cubic_tensor_max_across_m2,
            "phase_diagram_M2_scan_muf0": phase_diagram_m2_scan,
            "phase_diagram_STr_M2_eq_0_locus": phase_diagram_str_m2_zero_locus,
        }

    # Exact 10D N=1 supersymmetric trace-cancellation identity check on generic random su(N) matrices:
    # STr(M^4(K)) = (N^2-1)(6 M^4 - 32 kappa_C^2 mu_f^4)
    #             + 2N(12 M^2 + kappa_C mu_b^2 - 32 kappa_C mu_f^2) Q_2(K)
    #             + 16N(mu_b + 4 mu_f) Q_3(K)
    # independent of Tr(Box^2) and Tr([K_a, K_b]^2)!
    str4_universal_max_err = 0.0
    rng_s4 = np.random.default_rng(77)
    for C_test, kap_C in [(build_K3_flag(1, 1)[1], 1.0), (build_K5_t2_in_t3(4)[1], 4.0)]:
        for N_t in (3, 4):
            bas_t = sun_basis(N_t)
            d_t = len(bas_t)
            B_t = np.array([EI.T.ravel() for EI in bas_t], dtype=complex)
            Ks_t = [sum(rng_s4.normal() * E for E in bas_t) for _ in range(6)]
            Q2_t = float(sum(np.real(np.trace(Ks_t[a] @ Ks_t[a])) for a in range(6)))
            Q3_t = float(np.real(1j * sum(
                C_test[a, b, c] * np.trace(Ks_t[a] @ Ks_t[b] @ Ks_t[c])
                for a in range(6) for b in range(6) for c in range(6) if abs(C_test[a, b, c]) > 1e-12
            )))
            for (M2_t, mub_t, muf_t) in [(0.5, 1.0, 0.0), (0.5, 1.0, -0.5), (0.3, -1.2, 0.4)]:
                eb_t, ex_t, ef_t = _eval_bgf_1loop_cw_spectra(Ks_t, [M2_t] * 6, mub_t, C_test, bas_t, B_t, mu_f=muf_t)
                s4_num = float(np.sum(eb_t ** 2) + 2.0 * np.sum(ex_t ** 2) - np.sum(ef_t ** 2))
                s4_th = (
                    d_t * (6.0 * (M2_t ** 2) - 32.0 * (kap_C ** 2) * (muf_t ** 4))
                    + 2.0 * N_t * (12.0 * M2_t + kap_C * (mub_t ** 2) - 32.0 * kap_C * (muf_t ** 2)) * Q2_t
                    + 16.0 * N_t * (mub_t + 4.0 * muf_t) * Q3_t
                )
                str4_universal_max_err = max(str4_universal_max_err, abs(s4_num - s4_th))
    results["exact_10D_N1_STr_M4_universal_identity_max_err"] = str4_universal_max_err

    # Exact radial-degeneracy endpoint r = 1 (M^2 = lam_vec = 4) counterexample on K5(N=4):
    # At r = 1, T_0 lies in ker(H_tree), so (lam_vec - M^2)(<T_0, y_2> + ||phi||^2) = 0 fails to force <T_0, y_2> = -||phi||^2.
    # For the normalized common zero mode 2*sqrt(6)*dU = (i P S^2, -2 S^3, -zeta P^3 S) (P S = -i S P),
    # the pseudoinverse relaxation y_2 = -H^+ D^3 V[phi, phi] = (U_1, -2 U_2, U_3) / 24 satisfies <T_0, y_2> = 0,
    # giving Q_2'' = 2, Q_3'' = 3*sqrt(2), and STr(M^4)'' = 2816 - 1536 = 1280 != 0 (mu_R-dependent at r = 1)!
    T_ep, C_ep = build_K5_t2_in_t3(4)
    P_ep = np.diag([1.0, 1j, -1.0, -1j])
    S_ep = np.zeros((4, 4), dtype=complex)
    for k_i in range(4):
        S_ep[k_i, (k_i + 1) % 4] = 1.0
    zeta_ep = np.exp(1j * math.pi / 4.0)
    U1_ep, U2_ep, U3_ep = P_ep, S_ep, np.conj(zeta_ep) * (P_ep.conj().T @ S_ep.conj().T)
    def _from_U_ep(Us):
        Ks = []
        for U in Us:
            Ks.append(0.5 * (U + U.conj().T))
            Ks.append(0.5 * (U - U.conj().T) / 1j)
        return Ks
    phi_ep = _from_U_ep([
        1j * (P_ep @ S_ep @ S_ep) / (2.0 * math.sqrt(6.0)),
        -2.0 * (S_ep @ S_ep @ S_ep) / (2.0 * math.sqrt(6.0)),
        -zeta_ep * (P_ep @ P_ep @ P_ep @ S_ep) / (2.0 * math.sqrt(6.0)),
    ])
    y2_ep = _from_U_ep([U1_ep / 24.0, -2.0 * U2_ep / 24.0, U3_ep / 24.0])
    mub_ep = -4.0 * math.sqrt(2.0)
    def _H_ep(X, M2_v, mu_v):
        out_h = []
        for a in range(6):
            val = M2_v * X[a]
            for b in range(6):
                val = val + comm(X[b], comm(T_ep[b], T_ep[a])) + comm(T_ep[b], comm(X[b], T_ep[a])) + comm(T_ep[b], comm(T_ep[b], X[a]))
            val = val + 1j * mu_v * sum(C_ep[a, b, c] * (X[b] @ T_ep[c] + T_ep[b] @ X[c]) for b in range(6) for c in range(6))
            out_h.append(val)
        return out_h
    d3v_ep = []
    for a in range(6):
        val = np.zeros((4, 4), dtype=complex)
        for b in range(6):
            val = val + 2.0 * (comm(phi_ep[b], comm(phi_ep[b], T_ep[a])) + comm(phi_ep[b], comm(T_ep[b], phi_ep[a])) + comm(T_ep[b], comm(phi_ep[b], phi_ep[a])))
        val = val + 2.0 * 1j * mub_ep * sum(C_ep[a, b, c] * (phi_ep[b] @ phi_ep[c]) for b in range(6) for c in range(6))
        d3v_ep.append(val)
    hy2_ep = _H_ep(y2_ep, 4.0, mub_ep)
    ht0_ep = _H_ep(T_ep, 4.0, mub_ep)
    hphi_ep = _H_ep(phi_ep, 4.0, mub_ep)
    ip_T0_y2_ep = float(np.real(sum(np.trace(T_ep[a].conj().T @ y2_ep[a]) for a in range(6))))
    norm2_phi_ep = float(np.real(sum(np.trace(phi_ep[a].conj().T @ phi_ep[a]) for a in range(6))))
    Q2_pp_ep = 2.0 * norm2_phi_ep + 2.0 * ip_T0_y2_ep
    Q3_pp_ep = float(np.real(
        6.0 * 1j * sum(C_ep[a, b, c] * np.trace(T_ep[a] @ phi_ep[b] @ phi_ep[c]) for a in range(6) for b in range(6) for c in range(6))
        + 3.0 * 1j * sum(C_ep[a, b, c] * np.trace(y2_ep[a] @ T_ep[b] @ T_ep[c]) for a in range(6) for b in range(6) for c in range(6))
    ))
    STrM4_pp_ep = 2.0 * 4.0 * (12.0 * 4.0 + 4.0 * (mub_ep ** 2)) * Q2_pp_ep + 16.0 * 4.0 * mub_ep * Q3_pp_ep
    # Verify tuned accidental cancellation at r = 1: STr(M^4)''(mu_f) = 1280 + 768*sqrt(2)*mu_f - 2048*mu_f^2 = 0
    # at mu_f = (3*sqrt(2) +- sqrt(178)) / 16, where P_0 B'(0) P_0 = 0 also holds (proving r != 1 is a uniform sufficient condition):
    bas4_ep = sun_basis(4)
    B4_ep = np.array([EI.conj().ravel() for EI in bas4_ep], dtype=complex)
    A0_ep = _build_adjoint_ops(T_ep, bas4_ep, B4_ep)
    dA_ep = _build_adjoint_ops(phi_ep, bas4_ep, B4_ep)
    B0_ep_mat, _ = _bgf_matrix_from_adj(A0_ep, [4.0] * 6, mub_ep, C_ep)
    Bp_ep_mat = _bgf_deriv_from_adj(A0_ep, dA_ep, mub_ep, C_ep)
    ev0_ep, evec0_ep = eigh(B0_ep_mat)
    P0_ep = evec0_ep[:, np.abs(ev0_ep) < 1e-7]
    P0_Bp_P0_ep_frob = float(np.linalg.norm(P0_ep.T @ Bp_ep_mat @ P0_ep, "fro"))
    muf_ep_minus = (3.0 * math.sqrt(2.0) - math.sqrt(178.0)) / 16.0
    muf_ep_plus = (3.0 * math.sqrt(2.0) + math.sqrt(178.0)) / 16.0
    def _eval_r1_cw_rich(mf_v, muR2_v):
        def _vcw_u(u_v):
            Ku = [T_ep[a] + u_v * phi_ep[a] + 0.5 * (u_v ** 2) * y2_ep[a] for a in range(6)]
            eb_u, ex_u, ef_u = _eval_bgf_1loop_cw_spectra(Ku, [4.0] * 6, mub_ep, C_ep, bas4_ep, B4_ep, mu_f=mf_v)
            def _fcw(arr):
                res_a = np.zeros_like(arr)
                mk = np.abs(arr) > 1e-14
                res_a[mk] = (arr[mk] ** 2) * (np.log(np.abs(arr[mk]) / muR2_v) - 1.5)
                return float(np.sum(res_a))
            return (_fcw(eb_u) + 2.0 * _fcw(ex_u) - _fcw(ef_u)) / (64.0 * math.pi ** 2)
        h1_e, h2_e = 2.0e-3, 1.0e-3
        v0_e = _vcw_u(0.0)
        d1_e = (_vcw_u(h1_e) + _vcw_u(-h1_e) - 2.0 * v0_e) / (h1_e ** 2)
        d2_e = (_vcw_u(h2_e) + _vcw_u(-h2_e) - 2.0 * v0_e) / (h2_e ** 2)
        return (4.0 * d2_e - d1_e) / 3.0
    cw_r1_m_4 = _eval_r1_cw_rich(muf_ep_minus, 4.0)
    cw_r1_m_4e = _eval_r1_cw_rich(muf_ep_minus, 4.0 * math.e)
    cw_r1_p_4 = _eval_r1_cw_rich(muf_ep_plus, 4.0)
    cw_r1_p_4e = _eval_r1_cw_rich(muf_ep_plus, 4.0 * math.e)
    results["endpoint_r1_K5_N4_radial_degeneracy_counterexample"] = {
        "r": 1.0, "lam_vec": 4.0, "M2": 4.0, "mu_bos": mub_ep, "mu_f": 0.0,
        "phi_norm_sq": norm2_phi_ep,
        "inner_T0_y2": ip_T0_y2_ep,
        "H_tree_T0_res": float(max(np.linalg.norm(x) for x in ht0_ep)),
        "H_tree_phi_res": float(max(np.linalg.norm(x) for x in hphi_ep)),
        "H_tree_y2_plus_D3V_res": float(max(np.linalg.norm(hy2_ep[a] + d3v_ep[a]) for a in range(6))),
        "d2_Q2_exact": Q2_pp_ep,
        "d2_Q3_exact": Q3_pp_ep,
        "d2_STr_M4_exact": STrM4_pp_ep,
        "delta_ln_muR2_coeff": -STrM4_pp_ep / (64.0 * math.pi ** 2),
        "tuned_muf_accidental_cancellation_audit": {
            "dim_ker_B0": int(P0_ep.shape[1]),
            "P0_Bprime_P0_frob_norm": P0_Bp_P0_ep_frob,
            "muf_root_minus": muf_ep_minus,
            "muf_root_plus": muf_ep_plus,
            "d2_STr_M4_at_root_minus": 1280.0 + 768.0 * math.sqrt(2.0) * muf_ep_minus - 2048.0 * (muf_ep_minus ** 2),
            "d2_STr_M4_at_root_plus": 1280.0 + 768.0 * math.sqrt(2.0) * muf_ep_plus - 2048.0 * (muf_ep_plus ** 2),
            "d2_V_CW_root_minus_muR2_4": cw_r1_m_4,
            "d2_V_CW_root_minus_muR2_4e": cw_r1_m_4e,
            "d2_V_CW_root_minus_two_scale_diff": abs(cw_r1_m_4 - cw_r1_m_4e),
            "d2_V_CW_root_plus_muR2_4": cw_r1_p_4,
            "d2_V_CW_root_plus_muR2_4e": cw_r1_p_4e,
            "d2_V_CW_root_plus_two_scale_diff": abs(cw_r1_p_4 - cw_r1_p_4e),
        },
    }

    # --- Higher-N canonical Box_K multiplet audit: K3_PiFlag_(2,1) (N=15, d_su=224, 12 extra moduli) ---
    T15, C15 = build_K3_flag(2, 1)
    N15 = 15
    basis15 = sun_basis(N15)
    d15 = len(basis15)
    dim15 = 6 * d15
    lam15 = float(
        np.real(np.trace(T15[0] @ sum(comm(T15[b], comm(T15[b], T15[0])) for b in range(6))))
        / (np.linalg.norm(T15[0], "fro") ** 2)
    )
    my15 = sum(1j * C15[0, b, c] * (T15[b] @ T15[c]) for b in range(6) for c in range(6) if abs(C15[0, b, c]) > 1e-15)
    c_my15 = float(np.real(np.trace(T15[0] @ my15)) / (np.linalg.norm(T15[0], "fro") ** 2))
    M2_15 = [0.5 * lam15] * 6
    mu15 = -(1.5 * lam15) / c_my15
    hm15 = build_exact_hessian_and_kk(T15, M2_15, mu15, C15, verify_fd=False, return_evecs=True)
    Qp15 = hm15["Q_phys"]
    Bm15 = hm15["B_mat"]
    ev15 = hm15["eigs_phys"]
    evec15 = hm15["evecs_phys"]
    zm15 = np.abs(ev15) < 1e-7
    Zf15 = Qp15 @ evec15[:, zm15]
    Vm15 = Qp15 @ evec15[:, ~zm15]
    inv15 = 1.0 / ev15[~zm15]
    L15 = np.column_stack([
        (np.einsum("ad,dbc->abc", A, C15) + np.einsum("bd,adc->abc", A, C15) + np.einsum("cd,abd->abc", A, C15)).ravel()
        for A in so6_basis
    ])
    _, s_c15, Vt_c15 = np.linalg.svd(L15, full_matrices=True)
    stab15 = [sum(sv[k] * so6_basis[k] for k in range(15)) for sv in Vt_c15[s_c15 < 1e-10]]
    gcols15 = []
    for A in stab15:
        v = np.zeros(dim15, dtype=float)
        for a in range(6):
            v[a * d15 : (a + 1) * d15] = np.real(Bm15 @ sum(A[a, b] * T15[b] for b in range(6)).ravel())
        gcols15.append(Qp15 @ (Qp15.T @ v))
    Ug15, sg15, _ = np.linalg.svd(np.column_stack(gcols15), full_matrices=False)
    Qg15 = Ug15[:, sg15 > 1e-9]
    Ue15, se15, _ = np.linalg.svd(Zf15 - Qg15 @ (Qg15.T @ Zf15), full_matrices=False)
    Qe15 = Ue15[:, se15 > 1e-6]

    # Canonically split the 12 extra moduli by internal matrix Laplacian Box_K ([2]*6 + [5]*6)
    n_ex15 = int(Qe15.shape[1])
    dTs15 = [[sum(Qe15[a * d15 + I, m] * basis15[I] for I in range(d15)) for a in range(6)] for m in range(n_ex15)]
    box_dTs15 = [[sum(comm(T15[b], comm(T15[b], dTs15[m][a])) for b in range(6)) for a in range(6)] for m in range(n_ex15)]
    M_box15 = np.zeros((n_ex15, n_ex15), dtype=float)
    for m in range(n_ex15):
        for n in range(n_ex15):
            M_box15[m, n] = float(np.real(sum(np.trace(dTs15[m][a] @ box_dTs15[n][a]) for a in range(6))))
    ev_box15, evec_box15 = eigh(0.5 * (M_box15 + M_box15.T))
    Q_can15 = Qe15 @ evec_box15

    # Reuse base spectra across both canonical Box_K sectors and all three mu_f points
    eb0_15, ex0_15 = _eval_bgf_bosonic_spectra(T15, M2_15, mu15, C15, basis15, Bm15)
    tr_mf15 = compute_myers_fermion_mass_trace_sq(C15)
    mf15_star = math.sqrt(6.0 * 0.5 * lam15 / tr_mf15)
    mf15_susy = -math.copysign(mf15_star, mu15)
    mf15_anti = +math.copysign(mf15_star, mu15)
    base_f15 = {}
    for lab15, mf15_v in [
        ("muf0_baseline", 0.0),
        ("SUSY_aligned_muf_mu_lt_0", mf15_susy),
        ("anti_aligned_muf_mu_gt_0", mf15_anti),
    ]:
        ef0 = compute_dirac_kk_spectrum(T15, C=C15, mu_f=mf15_v)
        base_f15[lab15] = (mf15_v, _cw_supertraces_from_specs(eb0_15, ex0_15, ef0, lam15))

    eps15 = 2.0e-3
    v0_15_tree = eval_potential(T15, M2_15, mu15, C15)
    dT_can15 = [[sum(Q_can15[a * d15 + I, m] * basis15[I] for I in range(d15)) for a in range(6)] for m in range(n_ex15)]

    # Exact 12x12x12 tree-level cubic tensor T_cub[i,j,k] = D^3 V[v_i, v_j, v_k] and single-vector slice M_cub[j,k] = D^3 V[v_0, v_j, v_k] across M^2/lam in {0.25, 0.50, 0.65}
    cubic_m2_scan_15 = {}
    for r_c15 in [0.25, 0.50, 0.65]:
        mu_c15 = -(1.0 + r_c15) * lam15 / c_my15
        T3_cub15 = np.zeros((n_ex15, n_ex15, n_ex15), dtype=float)
        for i_c15 in range(n_ex15):
            for j in range(i_c15, n_ex15):
                res_cg15 = []
                for a in range(6):
                    g = np.zeros((N15, N15), dtype=complex)
                    for b in range(6):
                        g += (
                            comm(dT_can15[i_c15][b], comm(dT_can15[j][b], T15[a]))
                            + comm(dT_can15[j][b], comm(dT_can15[i_c15][b], T15[a]))
                            + comm(dT_can15[i_c15][b], comm(T15[b], dT_can15[j][a]))
                            + comm(dT_can15[j][b], comm(T15[b], dT_can15[i_c15][a]))
                            + comm(T15[b], comm(dT_can15[i_c15][b], dT_can15[j][a]))
                            + comm(T15[b], comm(dT_can15[j][b], dT_can15[i_c15][a]))
                        )
                        for c in range(6):
                            if abs(C15[a, b, c]) > 1e-15:
                                g += 1j * mu_c15 * C15[a, b, c] * (
                                    dT_can15[i_c15][b] @ dT_can15[j][c] + dT_can15[j][b] @ dT_can15[i_c15][c]
                                )
                    res_cg15.append(herm(g))
                vg15 = np.concatenate([np.real(Bm15 @ res_cg15[a].ravel()) for a in range(6)])
                col_v15 = Q_can15.T @ vg15
                T3_cub15[i_c15, j, :] = col_v15
                T3_cub15[j, i_c15, :] = col_v15
        full_12d_frob = float(np.linalg.norm(T3_cub15))
        row_c15 = {"full_12D_rank3_tensor_frob_norm": full_12d_frob}
        for sec_lbl, idx0 in [("Box_K_eq_2_6plet", 0), ("Box_K_eq_5_6plet", 6)]:
            M_cub15 = T3_cub15[idx0]
            ev_c15 = eigh(0.5 * (M_cub15 + M_cub15.T), eigvals_only=True)
            slice_frob = float(np.linalg.norm(M_cub15))
            row_c15[sec_lbl] = {
                "frob_norm": slice_frob,
                "single_vector_slice_frob_norm": slice_frob,
                "min_eig": float(ev_c15[0]),
                "max_eig": float(ev_c15[-1]),
                "has_tree_cubic_destabilization": bool(ev_c15[0] < -1e-2 and ev_c15[-1] > 1e-2),
            }
        cubic_m2_scan_15[f"M2_over_lam={r_c15:.2f}"] = row_c15

    def _build_valley_pair_15(vec_dir, eps_v):
        dT_v = [sum(vec_dir[a * d15 + I] * basis15[I] for I in range(d15)) for a in range(6)]
        res_g15 = []
        for a in range(6):
            g = np.zeros((N15, N15), dtype=complex)
            for b in range(6):
                g += 2.0 * (
                    comm(dT_v[b], comm(dT_v[b], T15[a]))
                    + comm(dT_v[b], comm(T15[b], dT_v[a]))
                    + comm(T15[b], comm(dT_v[b], dT_v[a]))
                )
                for c in range(6):
                    if abs(C15[a, b, c]) > 1e-15:
                        g += 2.0j * mu15 * C15[a, b, c] * (dT_v[b] @ dT_v[c])
            res_g15.append(herm(g))
        d3v15 = np.zeros(dim15, dtype=float)
        for a in range(6):
            d3v15[a * d15 : (a + 1) * d15] = np.real(Bm15 @ res_g15[a].ravel())
        y2_vec15 = -Vm15 @ (inv15 * (Vm15.T @ d3v15))
        y2_15 = [sum(y2_vec15[a * d15 + I] * basis15[I] for I in range(d15)) for a in range(6)]
        Tp = [T15[a] + eps_v * dT_v[a] + 0.5 * (eps_v ** 2) * y2_15[a] for a in range(6)]
        Tm = [T15[a] - eps_v * dT_v[a] + 0.5 * (eps_v ** 2) * y2_15[a] for a in range(6)]
        return Tp, Tm, d3v15, dT_v, y2_15

    sector_spotchecks_15 = {}
    for sec_name, col_idx in [("Box_K_eq_2_6plet", 0), ("Box_K_eq_5_6plet", 6)]:
        Tp15, Tm15, d3v15, dT15, y2_15 = _build_valley_pair_15(Q_can15[:, col_idx], eps15)
        eps_q15 = 1.0e-2
        Tp_q = [T15[a] + eps_q15 * dT15[a] + 0.5 * (eps_q15 ** 2) * y2_15[a] for a in range(6)]
        Tm_q = [T15[a] - eps_q15 * dT15[a] + 0.5 * (eps_q15 ** 2) * y2_15[a] for a in range(6)]
        v_quart15 = (eval_potential(Tp_q, M2_15, mu15, C15) + eval_potential(Tm_q, M2_15, mu15, C15) - 2.0 * v0_15_tree) / (2.0 * eps_q15 ** 4)
        ebp_15, exp_15 = _eval_bgf_bosonic_spectra(Tp15, M2_15, mu15, C15, basis15, Bm15)
        ebm_15, exm_15 = _eval_bgf_bosonic_spectra(Tm15, M2_15, mu15, C15, basis15, Bm15)
        sec_rows = {}
        for lab15, (mf15_v, s0) in base_f15.items():
            efp = compute_dirac_kk_spectrum(Tp15, C=C15, mu_f=mf15_v)
            efm = compute_dirac_kk_spectrum(Tm15, C=C15, mu_f=mf15_v)
            sp_v = _cw_supertraces_from_specs(ebp_15, exp_15, efp, lam15)
            sm_v = _cw_supertraces_from_specs(ebm_15, exm_15, efm, lam15)
            d2_4 = (sp_v[1] + sm_v[1] - 2.0 * s0[1]) / (eps15 ** 2)
            d2_4l = (sp_v[2] + sm_v[2] - 2.0 * s0[2]) / (eps15 ** 2)
            sec_rows[lab15] = {
                "mu_bos": float(mu15),
                "mu_f": float(mf15_v),
                "STr_M2_0": s0[0],
                "d2_STr_M4_eps2e3": d2_4,
                "d2_V_CW_DRbar_dphi2": cw_pref * d2_4l,
                "radiative_phase": "stabilized" if d2_4l > 0.0 else "tachyonic",
            }
        sector_spotchecks_15[sec_name] = {
            "Box_K_eigenvalue": float(ev_box15[col_idx]),
            "tree_cubic_moduli_err": float(np.linalg.norm(Zf15.T @ d3v15)),
            "tree_quartic_valley_coeff_eps1e2": float(v_quart15),
            "regimes": sec_rows,
        }

    # Verify intra-sector 6-plet isotropy & zero cross-sector off-diagonal CW coupling at M^2/lam=0.50, mu_f=0
    s0_muf0 = base_f15["muf0_baseline"][1]
    iso_checks_15 = {}
    for iso_lbl, vec_iso in [
        ("Box_K_eq_2_col3", Q_can15[:, 3]),
        ("Box_K_eq_5_col9", Q_can15[:, 9]),
        ("cross_mix_plus", (Q_can15[:, 0] + Q_can15[:, 6]) / math.sqrt(2.0)),
        ("cross_mix_minus", (Q_can15[:, 0] - Q_can15[:, 6]) / math.sqrt(2.0)),
    ]:
        Tp_i, Tm_i, _, _, _ = _build_valley_pair_15(vec_iso, eps15)
        ebp_i, exp_i = _eval_bgf_bosonic_spectra(Tp_i, M2_15, mu15, C15, basis15, Bm15)
        ebm_i, exm_i = _eval_bgf_bosonic_spectra(Tm_i, M2_15, mu15, C15, basis15, Bm15)
        efp_i = compute_dirac_kk_spectrum(Tp_i, C=C15, mu_f=0.0)
        efm_i = compute_dirac_kk_spectrum(Tm_i, C=C15, mu_f=0.0)
        sp_i = _cw_supertraces_from_specs(ebp_i, exp_i, efp_i, lam15)
        sm_i = _cw_supertraces_from_specs(ebm_i, exm_i, efm_i, lam15)
        iso_checks_15[iso_lbl] = float(cw_pref * (sp_i[2] + sm_i[2] - 2.0 * s0_muf0[2]) / (eps15 ** 2))
    c2_base = sector_spotchecks_15["Box_K_eq_2_6plet"]["regimes"]["muf0_baseline"]["d2_V_CW_DRbar_dphi2"]
    c5_base = sector_spotchecks_15["Box_K_eq_5_6plet"]["regimes"]["muf0_baseline"]["d2_V_CW_DRbar_dphi2"]
    iso_checks_15["Box2_isotropy_diff"] = abs(iso_checks_15["Box_K_eq_2_col3"] - c2_base)
    iso_checks_15["Box5_isotropy_diff"] = abs(iso_checks_15["Box_K_eq_5_col9"] - c5_base)
    iso_checks_15["cross_sector_offdiag_est"] = 0.5 * abs(iso_checks_15["cross_mix_plus"] - iso_checks_15["cross_mix_minus"])
    iso_checks_15["cross_sector_avg_err"] = abs(0.5 * (iso_checks_15["cross_mix_plus"] + iso_checks_15["cross_mix_minus"]) - 0.5 * (c2_base + c5_base))

    # Exact analytical linear massless-mode splitting P0 B'(0) P0 audit on PiF3(2,1) (N=15) across r in {0.25, 0.50, 0.65}:
    # Nonzero linear splitting at r=0.25, 0.65 causes IR s^2 u^2 ln|u| divergence of individual CW curvature,
    # whereas r=0.50 has exact zero linear splitting across all 12 extra moduli (smooth finite CW saddle)!
    lin_split_15 = {}
    A0_ls15 = _build_adjoint_ops(T15, basis15, Bm15)
    dA_ls15_list = [_build_adjoint_ops(dT_can15[m_ls15], basis15, Bm15) for m_ls15 in range(n_ex15)]
    for r_ls15 in [0.25, 0.50, 0.65]:
        M2_ls15 = [r_ls15 * lam15] * 6
        mu_ls15 = -(1.0 + r_ls15) * lam15 / c_my15
        B0_ls15, _ = _bgf_matrix_from_adj(A0_ls15, M2_ls15, mu_ls15, C15)
        ev0_ls15, evec0_ls15 = eigh(B0_ls15)
        P0_ls15 = evec0_ls15[:, np.abs(ev0_ls15) < 1e-7]
        max_s2_b2 = 0.0
        max_s2_b5 = 0.0
        for m_ls15 in range(n_ex15):
            Bp_ls15 = _bgf_deriv_from_adj(A0_ls15, dA_ls15_list[m_ls15], mu_ls15, C15)
            proj_ls15 = 0.5 * (P0_ls15.T @ Bp_ls15 @ P0_ls15 + (P0_ls15.T @ Bp_ls15 @ P0_ls15).T)
            s2_val = float(np.sum(eigh(proj_ls15, eigvals_only=True) ** 2))
            if m_ls15 < 6:
                max_s2_b2 = max(max_s2_b2, s2_val)
            else:
                max_s2_b5 = max(max_s2_b5, s2_val)
        lin_split_15[f"r={r_ls15:.2f}"] = {
            "dim_ker_B0": int(P0_ls15.shape[1]),
            "max_sum_s2_Box2_6plet": max_s2_b2,
            "max_sum_s2_Box5_6plet": max_s2_b5,
            "max_sum_s2_all_12_extra": max(max_s2_b2, max_s2_b5),
        }

    results["K3_PiFlag_(2,1)_(N=15)_STrM2_zero_spotcheck"] = {
        "N": N15,
        "dim_su": d15,
        "M2_over_lam": 0.5,
        "eps_fd": eps15,
        "n_goldstone_modes": int(Qg15.shape[1]),
        "n_extra_non_goldstone_moduli": n_ex15,
        "extra_moduli_Box_K_eigenvalues": [float(x) for x in ev_box15],
        "cubic_tensor_M2_scan": cubic_m2_scan_15,
        "linear_splitting_P0_Bprime_P0_audit": lin_split_15,
        "canonical_sectors": sector_spotchecks_15,
        "isotropy_and_block_diag_check_muf0": iso_checks_15,
        "uneliminable_radiative_saddle_across_sectors": bool(
            sector_spotchecks_15["Box_K_eq_2_6plet"]["regimes"]["SUSY_aligned_muf_mu_lt_0"]["d2_V_CW_DRbar_dphi2"] > 0.0
            and sector_spotchecks_15["Box_K_eq_5_6plet"]["regimes"]["SUSY_aligned_muf_mu_lt_0"]["d2_V_CW_DRbar_dphi2"] < 0.0
            and sector_spotchecks_15["Box_K_eq_2_6plet"]["regimes"]["anti_aligned_muf_mu_gt_0"]["d2_V_CW_DRbar_dphi2"] < 0.0
            and sector_spotchecks_15["Box_K_eq_5_6plet"]["regimes"]["anti_aligned_muf_mu_gt_0"]["d2_V_CW_DRbar_dphi2"] > 0.0
        ),
        "zero_stabilization_window_across_Myers_range": bool(
            cubic_m2_scan_15["M2_over_lam=0.25"]["Box_K_eq_5_6plet"]["has_tree_cubic_destabilization"]
            and cubic_m2_scan_15["M2_over_lam=0.65"]["Box_K_eq_5_6plet"]["has_tree_cubic_destabilization"]
            and cubic_m2_scan_15["M2_over_lam=0.50"]["Box_K_eq_5_6plet"]["frob_norm"] < 1e-12
            and cubic_m2_scan_15["M2_over_lam=0.25"]["Box_K_eq_2_6plet"]["frob_norm"] < 1e-12
            and cubic_m2_scan_15["M2_over_lam=0.65"]["Box_K_eq_2_6plet"]["frob_norm"] < 1e-12
            and iso_checks_15["Box2_isotropy_diff"] < 1e-5
            and iso_checks_15["Box5_isotropy_diff"] < 1e-5
            and iso_checks_15["cross_sector_offdiag_est"] < 1e-5
        ),
    }

    return results


def audit_hs_tower_sk3_comb():
    def build_W2_from_GR_GI(G_R, G_I):
        W2 = np.zeros((2, 2, 2, 2, 2, 2, 2, 2), dtype=complex)
        vals = [1.0, -1.0]
        for i1 in range(2):
            for i2 in range(2):
                for j1 in range(2):
                    for j2 in range(2):
                        dv = np.array([vals[i1] - vals[j1], vals[i2] - vals[j2]])
                        qv = np.array([vals[i1] + vals[j1], vals[i2] + vals[j2]])
                        W2[i1, i1, i2, i2, j1, j1, j2, j2] = np.exp(
                            -0.5 * float(dv @ G_R @ dv) - 1j * float(dv @ G_I @ qv)
                        )
        return herm(W2.reshape(16, 16))

    beta = 1.0
    dt = 0.6
    w = np.linspace(-30.0, 30.0, 4097)
    dw = float(w[1] - w[0])
    w_s = np.where(np.abs(w) < 1e-8, 1.0, w)
    F = np.where(np.abs(w) < 1e-8, dt * (1.0 - (w * dt) ** 2 / 24.0), 2.0 * np.sin(0.5 * w * dt) / w_s)
    F2 = F ** 2

    def mode_S(m_val, gam_val=0.35):
        J = 2.0 * gam_val * m_val * w / (((w ** 2 - m_val ** 2) ** 2) + (gam_val * w) ** 2)
        bw = beta * w
        S = np.empty_like(w)
        sm = np.abs(bw) < 1e-6
        S[sm] = (2.0 * gam_val / (m_val ** 3)) * (1.0 / beta) * (1.0 + 0.5 * bw[sm])
        S[~sm] = J[~sm] / (1.0 - np.exp(-np.clip(bw[~sm], -500.0, 500.0)))
        return S

    def eval_comb_from_S(S_tot, g_coup=0.8):
        S_sym = 0.5 * (S_tot + S_tot[::-1])
        S_asym = 0.5 * (S_tot - S_tot[::-1])
        pref = (g_coup ** 2) * dw / (2.0 * math.pi)
        g0 = pref * float(np.sum(S_sym * F2))
        g1 = pref * float(np.sum(S_sym * F2 * np.cos(w * dt)))
        p1 = pref * float(np.sum(S_asym * (-F2 * np.sin(w * dt))))
        G_R = np.array([[g0, g1], [g1, g0]], dtype=float)
        G_I = np.array([[0.0, 0.0], [p1, 0.0]], dtype=float)
        W2 = build_W2_from_GR_GI(G_R, G_I)
        return {
            "g0": g0, "g1": g1, "p1": p1,
            "min_eig_GR": float(np.min(eigh(G_R, eigvals_only=True))),
            "min_eig_W2": float(np.min(eigh(W2, eigvals_only=True))),
        }

    unitary_tower = {}
    for l_max in [1, 2, 4, 8]:
        S_tot = np.zeros_like(w)
        for l in range(1, l_max + 1):
            m_l = math.sqrt(float(l * (l + 1)))
            S_tot += ((2.0 * l + 1.0) / float(l * l)) * mode_S(m_l)
        unitary_tower[f"l_max={l_max}"] = eval_comb_from_S(S_tot, g_coup=0.35)

    ghost_sweep = {}
    S_pos = mode_S(2.0)
    S_gh = mode_S(1.2)
    for c_gh in [0.0, 0.2, 0.5, 1.0, 2.0]:
        S_mix = S_pos - c_gh * S_gh
        res = eval_comb_from_S(S_mix, g_coup=0.8)
        res["min_S_val"] = float(np.min(S_mix))
        ghost_sweep[f"c_ghost={c_gh}"] = res

    w0_chk = 1.5
    g_chk = 0.8
    N_fock = 24
    a_op = np.diag(np.sqrt(np.arange(1, N_fock, dtype=float)), 1).astype(complex)
    H_ho = w0_chk * (a_op.conj().T @ a_op + 0.5 * np.eye(N_fock))
    X_ho = (a_op + a_op.conj().T) / math.sqrt(2.0 * w0_chk)
    rho_ho = expm(-beta * H_ho)
    rho_ho /= np.trace(rho_ho)
    U_hm = {
        1.0: expm(-1j * dt * (H_ho + g_chk * X_ho)),
        -1.0: expm(-1j * dt * (H_ho - g_chk * X_ho)),
    }
    vals_ho = [1.0, -1.0]
    W2_ho_exact = np.zeros((2, 2, 2, 2, 2, 2, 2, 2), dtype=complex)
    for i1 in range(2):
        for i2 in range(2):
            for j1 in range(2):
                for j2 in range(2):
                    W2_ho_exact[i1, i1, i2, i2, j1, j1, j2, j2] = np.trace(
                        U_hm[vals_ho[i2]] @ U_hm[vals_ho[i1]] @ rho_ho @ U_hm[vals_ho[j1]].conj().T @ U_hm[vals_ho[j2]].conj().T
                    )
    W2_ho_exact = herm(W2_ho_exact.reshape(16, 16))
    coth_ho = 1.0 / math.tanh(0.5 * beta * w0_chk)
    Fw_ho = 2.0 * math.sin(0.5 * w0_chk * dt) / w0_chk
    g0_ho = (g_chk ** 2) * (1.0 / (2.0 * w0_chk)) * coth_ho * (Fw_ho ** 2)
    g1_ho = g0_ho * math.cos(w0_chk * dt)
    p1_ho = (g_chk ** 2) * (1.0 / (2.0 * w0_chk)) * (-(Fw_ho ** 2) * math.sin(w0_chk * dt))
    W2_ho_an = build_W2_from_GR_GI(np.array([[g0_ho, g1_ho], [g1_ho, g0_ho]]), np.array([[0.0, 0.0], [p1_ho, 0.0]]))
    stinespring_crosscheck_err = float(np.max(np.abs(W2_ho_exact - W2_ho_an)))

    return {
        "stinespring_ho_crosscheck_err": stinespring_crosscheck_err,
        "unitary_hs_tower": unitary_tower,
        "lorentzian_hs_ghost_sweep": ghost_sweep,
    }


def run():
    t0 = time.perf_counter()
    spaces = audit_internal_spaces_K1_to_K5()
    coriolis_rot = audit_rotating_coriolis_stability()
    cw_lifting = audit_cw_radiative_moduli_lifting()
    hs_comb = audit_hs_tower_sk3_comb()
    rt = round(time.perf_counter() - t0, 4)

    cw_k3 = cw_lifting["K3_PiFlag_(1,1)_(N=8)"]
    cw_k5 = cw_lifting["K5_T2_in_T3_(N=4)"]
    cw_k3_n15 = cw_lifting["K3_PiFlag_(2,1)_(N=15)_STrM2_zero_spotcheck"]
    cw_k3_n15_b2 = cw_k3_n15["canonical_sectors"]["Box_K_eq_2_6plet"]["regimes"]
    cw_k3_n15_b5 = cw_k3_n15["canonical_sectors"]["Box_K_eq_5_6plet"]["regimes"]
    k3_susy_005 = [x for x in cw_k3["phase_diagram_STr_M2_eq_0_locus"] if abs(x["M2_over_lam"] - 0.005) < 1e-9 and x["alignment"] == "SUSY_aligned_muf_mu_lt_0"][0]
    k5_susy_005 = [x for x in cw_k5["phase_diagram_STr_M2_eq_0_locus"] if abs(x["M2_over_lam"] - 0.005) < 1e-9 and x["alignment"] == "SUSY_aligned_muf_mu_lt_0"][0]
    k3_susy_050 = [x for x in cw_k3["phase_diagram_STr_M2_eq_0_locus"] if abs(x["M2_over_lam"] - 0.50) < 1e-9 and x["alignment"] == "SUSY_aligned_muf_mu_lt_0"][0]
    k5_susy_050 = [x for x in cw_k5["phase_diagram_STr_M2_eq_0_locus"] if abs(x["M2_over_lam"] - 0.50) < 1e-9 and x["alignment"] == "SUSY_aligned_muf_mu_lt_0"][0]

    verdict = {
        "all_13_sixmatrix_spaces_hessian_fd_and_gauge_exact": bool(
            max(v["centrifugal_fd_rel_err"] for v in spaces.values()) < 1e-8
            and max(v["centrifugal_gauge_zero_err"] for v in spaces.values()) < 1e-11
            and all(v["steinacker_eq630_induced_GN"]["strictly_positive"] for v in spaces.values())
            and max(
                v["cw_1loop_supertraces_at_M2_0"]["bgf_6plus2_vs_phys_5plus3_M2eq0_err"]
                for v in spaces.values()
                if v["cw_1loop_supertraces_at_M2_0"] is not None
            ) < 1e-10
        ),
        "static_neg_mass_tachyons_and_coriolis_rotating_audit_and_K4_no_cubic_myers": bool(
            all(v["centrifugal_n_tachyons"] > 0 for v in spaces.values())
            and len(coriolis_rot) == 10
            and max(v["bg_gauss_err"] for v in coriolis_rot.values()) < 1e-12
            and max(v["linearized_gauss_conservation_err"] for v in coriolis_rot.values()) < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["exponentially_neutral_no_Re_gt_0"]
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["has_nonsemisimple_jordan_chains"]
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["gauss_physical_150D_exact_fp"]["ker_A"] == 21
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["gauss_physical_150D_exact_fp"]["ker_A2"] == 42
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["gauss_physical_150D_exact_fp"]["ker_A3"] == 42
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["gauss_physical_150D_exact_fp"]["ker_A2_plus_Om2"] == 6
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["gauss_physical_150D_exact_fp"]["ker_A2_plus_Om2_sq"] == 12
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["mod_angmom_U3_126D_exact_fp"]["ker_A"] == 12
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["mod_angmom_U3_126D_exact_fp"]["ker_A2"] == 24
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["mod_angmom_U3_126D_exact_fp"]["ker_A3"] == 24
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["mod_angmom_U3_126D_exact_fp"]["ker_A2_plus_Om2"] == 6
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["mod_angmom_U3_126D_exact_fp"]["ker_A2_plus_Om2_sq"] == 12
            and max(
                coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["amplitude_frequency_family_tangent_res"][k_r]
                for k_r in ["eom_t0", "eom_t1", "gauss_t0", "gauss_t1"]
            ) < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["amplitude_frequency_family_tangent_res"]["ang_mom_variation_norm"] > 20.0
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["reduced_126D_zero_mode_moduli_classification"]["max_velocity_norm"] < 1e-12
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["reduced_126D_zero_mode_moduli_classification"]["max_Hcent_q_norm"] < 1e-11
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["reduced_126D_zero_mode_moduli_classification"]["n_semisimple_positive_freq_states_126D"] == 45
            and abs(coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["reduced_126D_zero_mode_moduli_classification"]["static_zero_quartic_obstruction_exact"]["explicit_q_quartic_obstruction_V4_plus_cy_over_8"] - (-32.0)) < 1e-9
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["reduced_126D_zero_mode_moduli_classification"]["static_zero_quartic_obstruction_exact"]["all_12_basis_max_quartic_coeff"] < -1e-3
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["dim_ker_Hess_Vq"] == 17
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["max_J_invariant_subspace_dim"] == 6
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_QpT_Hq_Qp_err"] < 1e-12
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_Pg_W_err"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_n_hw_abelian_union_modes"] == 9
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_cubic_trilinear_on_V6_max"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_canonical_basis_orth_err"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_canonical_basis_subspace_err"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_pure_V4_deg4_126monomial_vandermonde_min_sv"] > 1e-4
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_pure_V4_all_dir_poly_identity_max_err"] < 1e-14
            and abs(coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_pure_V4_all_dir_attained_min"] - (3.0 / 25.0)) < 1e-14
            and abs(coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_pure_V4_all_dir_attained_max"] - (19.0 / 150.0)) < 1e-14
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V6_cubic_coupling_into_V11_witness_w1_err_vs_sqrt_128_75"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V11_cubic_scalar_witness_Hq_err"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V11_cubic_scalar_witness_V6_orth_err"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["lab_frame_ker_Hess_Vq_17D_and_V6_audit"]["V11_cubic_scalar_witness_err_vs_2sqrt3"] < 1e-13
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["dissipation_delta_L_nonconservation_control"]["dL_dt_minus_4gammaL0_err"] < 1e-15
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["dissipation_delta_L_nonconservation_control"]["L0_norm"] > 10.0
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["krein_positive_freq_signatures"]["n_semisimple_positive"] == 48
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["krein_positive_freq_signatures"]["n_semisimple_negative"] == 0
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["krein_positive_freq_signatures"]["n_distinct_semisimple_frequencies"] == 6
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["krein_positive_freq_signatures"]["dim_iOm_eigenspace"] == 3
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["jordan_and_krein_audit"]["krein_positive_freq_signatures"]["iOm_krein_matrix_max_abs"] < 1e-12
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["kelvin_tait_chetaev_damping"]["gauss_conservation_Cdot_err_at_1e4"] < 1e-12
            and coriolis_rot["K5_T2_in_T3_(N=4)"]["kelvin_tait_chetaev_damping"]["naive_rayleigh_Cdot_violation_at_1e4"] > 1e-4
            and all(row["n_growing_modes"] == 17 for row in coriolis_rot["K5_T2_in_T3_(N=4)"]["kelvin_tait_chetaev_damping"]["gamma_scan"])
            and all(
                coriolis_rot[k1n]["exponentially_neutral_no_Re_gt_0"]
                and coriolis_rot[k1n]["has_nonsemisimple_jordan_chains"]
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["rank_u3_phys"] == 6
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["n_indep_ang_mom"] == 12
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["n_length2_reduced_chains"] == exp_ch
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["n_length1_reduced_modes"] == 14
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["max_Hcent_q_norm"] < 1e-12
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lab_frame_dim_ker_Hess_Vq"] == 10
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lab_frame_max_J_inv_dim_in_ker_Hess_Vq"] == 0
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["basepoint_first_order_tangent_rank"] == 6
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["generic_O3_quotient_principal_angle_dim"] == 3
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["residual_SO3_principal_angle_diag_equiv_err"] < 1e-13
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["dim_complementary_length2_tangent_subspace"] == exp_ch - 6
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["nonlinear_eom_res"] < 1e-13
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["nonlinear_gauss_res"] < 1e-13
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["nonlinear_ang_mom_diff"] < 1e-13
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["nonlinear_Veff_diff"] < 1e-13
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["tangent_leak_out_of_len2"] < 1e-12
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["lagrangian_nonlinear_family"]["tangent_max_cubic_obstruction"] < 1e-13
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["complementary_svd_basis_column_cubic_checks"]["comp2_svd_basis_cols_max_Hy_plus_c"] > 1.0
                and coriolis_rot[k1n]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["complementary_svd_basis_column_cubic_checks"]["len1_svd_basis_cols_min_Hy_plus_c"] > 0.5
                and coriolis_rot[k1n]["kelvin_tait_chetaev_damping"]["gauss_conservation_Cdot_err_at_1e4"] < 1e-12
                and all(row["n_growing_modes"] == 10 for row in coriolis_rot[k1n]["kelvin_tait_chetaev_damping"]["gamma_scan"])
                for k1n, exp_ch in [("K1_S2xS2_(2,2)", 14), ("K1_S2xS2_(3,2)", 21), ("K1_S2xS2_(3,3)", 28)]
            )
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["finite_s_max_eom_res"] < 1e-14
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["finite_s_max_gauss_res"] < 1e-14
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["finite_s_max_ang_mom_diff"] < 1e-14
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["finite_s_max_gram_I6_err"] < 1e-14
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["lie_bracket_nonclosure_norm_s0p23"] > 0.5
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["tangent_q_orth_to_lagrangian_6_err"] < 1e-14
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["preimage_pv_Call_res"] < 1e-13
            and coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["preimage_Apv_minus_3q_minus_gauge_res"] < 1e-13
            and abs(coriolis_rot["K1_S2xS2_(2,2)"]["jordan_and_krein_audit"]["reduced_fixed_L12_U3_classification"]["non_lagrangian_intersecting_branch_and_isotropy_audit"]["isotropy_quadratic_momentum_Jq_plus_xiq_dot_xiq"] - 24.0) < 1e-12
            and coriolis_rot["K2_PiCP2_n1_(N=3)"]["rotating_coriolis_n_unstable_gauss_phys"] == 6
            and coriolis_rot["K2_PiCP2_n2_(N=6)"]["rotating_coriolis_n_unstable_gauss_phys"] == 18
            and coriolis_rot["K2_PiCP2_n3_(N=10)"]["rotating_coriolis_n_unstable_gauss_phys"] == 30
            and coriolis_rot["K3_PiFlag_(1,1)_(N=8)"]["rotating_coriolis_n_unstable_gauss_phys"] == 36
            and coriolis_rot["K5_T2_in_T3_(N=3)"]["rotating_coriolis_n_unstable_gauss_phys"] == 6
            and coriolis_rot["K5_T2_in_T3_(N=5)"]["rotating_coriolis_n_unstable_gauss_phys"] == 12
            and abs(spaces["K4_S4_n1_(N=4)"]["c_myers"]) < 1e-13
            and abs(spaces["K4_S4_n2_(N=10)"]["c_myers"]) < 1e-13
            and spaces["K4_S4_n1_(N=4)"]["aniso_info"]["M9_100lam_n_tachyons"] > 0
            and spaces["K4_S4_n2_(N=10)"]["aniso_info"]["M9_100lam_n_tachyons"] > 0
        ),
        "myers_tachyon_free_window_and_chiral_dirac_hierarchy": bool(
            any(r["n_tachyons"] == 0 for r in spaces["K2_PiCP2_n2_(N=6)"]["myers_scan"])
            and any(r["n_tachyons"] == 0 for r in spaces["K3_PiFlag_(1,1)_(N=8)"]["myers_scan"])
            and any(r["n_tachyons"] == 0 for r in spaces["K5_T2_in_T3_(N=4)"]["myers_scan"])
            and spaces["K2_PiCP2_n2_(N=6)"]["goldstone_moduli_at_M2_0p5"]["n_extra_non_goldstone_moduli"] == 0
            and spaces["K3_PiFlag_(1,1)_(N=8)"]["goldstone_moduli_at_M2_0p5"]["n_extra_non_goldstone_moduli"] == 6
            and spaces["K3_PiFlag_(2,1)_(N=15)"]["goldstone_moduli_at_M2_0p5"]["n_extra_non_goldstone_moduli"] == 12
            and spaces["K5_T2_in_T3_(N=4)"]["goldstone_moduli_at_M2_0p5"]["n_extra_non_goldstone_moduli"] == 3
            and spaces["K1_S2xS2_(2,2)"]["kk_dirac_zeros"] == 0
            and spaces["K1_S2xS2_(3,3)"]["kk_dirac_zeros"] == 0
            and spaces["K5_T2_in_T3_(N=3)"]["kk_dirac_zeros"] == spaces["K5_T2_in_T3_(N=4)"]["kk_dirac_zeros"] == spaces["K5_T2_in_T3_(N=5)"]["kk_dirac_zeros"] == 6
            and spaces["K2_PiCP2_n1_(N=3)"]["kk_dirac_zeros"] < spaces["K2_PiCP2_n2_(N=6)"]["kk_dirac_zeros"] < spaces["K2_PiCP2_n3_(N=10)"]["kk_dirac_zeros"]
            and spaces["K3_PiFlag_(1,1)_(N=8)"]["kk_dirac_zeros"] < spaces["K3_PiFlag_(2,1)_(N=15)"]["kk_dirac_zeros"]
            and all(
                v["dirac_zero_n_plus"] + v["dirac_zero_n_minus"] == v["kk_dirac_zeros"]
                and v["dirac_chiral_index"] == 0
                for v in spaces.values()
            )
        ),
        "cw_goldstone_muR_invariance_small_r_boundary_and_asymmetric_saddle": bool(
            max(
                abs(cw_lifting[k]["goldstone_exact_orbit_d2_V_CW"])
                for k in ["K2_PiCP2_n1_(N=3)", "K2_PiCP2_n2_(N=6)", "K3_PiFlag_(1,1)_(N=8)", "K5_T2_in_T3_(N=3)", "K5_T2_in_T3_(N=4)"]
            ) < 1e-10
            and cw_k3["all_extra_moduli_positively_stabilized_at_M2_0p5_muf0"]
            and cw_k5["all_extra_moduli_positively_stabilized_at_M2_0p5_muf0"]
            and k3_susy_005["d2_V_CW_DRbar_dphi2"] < -1e-3
            and k5_susy_005["d2_V_CW_DRbar_dphi2"] < -1e-2
            and k3_susy_050["d2_V_CW_DRbar_dphi2"] > 0.1
            and k5_susy_050["d2_V_CW_DRbar_dphi2"] > 0.05
            and max(abs(x["muR_independence_d2_S4_over_64pi2"]) for x in cw_k3["phase_diagram_STr_M2_eq_0_locus"]) < 1e-5
            and max(abs(x["muR_independence_d2_S4_over_64pi2"]) for x in cw_k5["phase_diagram_STr_M2_eq_0_locus"]) < 1e-5
            and max(abs(r["d2_STr_M4_eps2e3"]) / (64.0 * math.pi ** 2) for sec in cw_k3_n15["canonical_sectors"].values() for r in sec["regimes"].values()) < 1e-5
            and cw_k3["cubic_tensor_max_across_M2_025_050_065"] < 1e-13
            and cw_k5["cubic_tensor_max_across_M2_025_050_065"] < 1e-13
            and cw_lifting["exact_10D_N1_STr_M4_universal_identity_max_err"] < 1e-9
            and abs(cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["d2_STr_M4_exact"] - 1280.0) < 1e-10
            and cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["H_tree_y2_plus_D3V_res"] < 1e-13
            and cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["tuned_muf_accidental_cancellation_audit"]["P0_Bprime_P0_frob_norm"] < 1e-12
            and abs(cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["tuned_muf_accidental_cancellation_audit"]["d2_STr_M4_at_root_minus"]) < 1e-11
            and abs(cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["tuned_muf_accidental_cancellation_audit"]["d2_STr_M4_at_root_plus"]) < 1e-11
            and cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["tuned_muf_accidental_cancellation_audit"]["d2_V_CW_root_minus_two_scale_diff"] < 1e-6
            and cw_lifting["endpoint_r1_K5_N4_radial_degeneracy_counterexample"]["tuned_muf_accidental_cancellation_audit"]["d2_V_CW_root_plus_two_scale_diff"] < 1e-6
            and abs(cw_k3_n15["cubic_tensor_M2_scan"]["M2_over_lam=0.25"]["full_12D_rank3_tensor_frob_norm"] - math.sqrt(8.0 / 9.0)) < 1e-12
            and cw_k3_n15["cubic_tensor_M2_scan"]["M2_over_lam=0.50"]["full_12D_rank3_tensor_frob_norm"] < 1e-12
            and abs(cw_k3_n15["cubic_tensor_M2_scan"]["M2_over_lam=0.65"]["full_12D_rank3_tensor_frob_norm"] - math.sqrt(8.0 / 25.0)) < 1e-12
            and cw_k3["exact_analytic_muR_invariance_proof"]["exact_curved_valley_max_abs_d2_Q2"] < 1e-13
            and cw_k3["exact_analytic_muR_invariance_proof"]["exact_curved_valley_max_abs_d2_Q3"] < 1e-13
            and cw_k5["exact_analytic_muR_invariance_proof"]["exact_curved_valley_max_abs_d2_Q2"] < 1e-13
            and cw_k5["exact_analytic_muR_invariance_proof"]["exact_curved_valley_max_abs_d2_Q3"] < 1e-13
            and 0.00708 < cw_k3["exact_analytic_muR_invariance_proof"]["r_c_STrM2_zero_SUSY_aligned_brentq"] < 0.00709
            and 0.07213 < cw_k5["exact_analytic_muR_invariance_proof"]["r_c_STrM2_zero_SUSY_aligned_brentq"] < 0.07215
            and all(v["max_sum_s2_all_extra"] < 1e-16 for v in cw_k3["exact_analytic_muR_invariance_proof"]["linear_splitting_P0_Bprime_P0_audit"].values())
            and all(v["max_sum_s2_all_extra"] < 1e-16 for v in cw_k5["exact_analytic_muR_invariance_proof"]["linear_splitting_P0_Bprime_P0_audit"].values())
            and cw_k3_n15["linear_splitting_P0_Bprime_P0_audit"]["r=0.25"]["max_sum_s2_all_12_extra"] > 0.1
            and cw_k3_n15["linear_splitting_P0_Bprime_P0_audit"]["r=0.50"]["max_sum_s2_all_12_extra"] < 1e-16
            and cw_k3_n15["linear_splitting_P0_Bprime_P0_audit"]["r=0.65"]["max_sum_s2_all_12_extra"] > 0.04
            and abs(cw_k3_n15_b2["SUSY_aligned_muf_mu_lt_0"]["STr_M2_0"]) < 1e-9
            and abs(cw_k3_n15_b2["anti_aligned_muf_mu_gt_0"]["STr_M2_0"]) < 1e-9
            and abs(cw_k3_n15_b5["SUSY_aligned_muf_mu_lt_0"]["STr_M2_0"]) < 1e-9
            and abs(cw_k3_n15_b5["anti_aligned_muf_mu_gt_0"]["STr_M2_0"]) < 1e-9
            and cw_k3_n15["uneliminable_radiative_saddle_across_sectors"]
            and cw_k3_n15["zero_stabilization_window_across_Myers_range"]
        ),
        "hs_tower_unitary_cp_vs_ghost_cp_violation": bool(
            hs_comb["stinespring_ho_crosscheck_err"] < 1e-13
            and all(v["min_eig_W2"] >= -1e-13 for v in hs_comb["unitary_hs_tower"].values())
            and hs_comb["lorentzian_hs_ghost_sweep"]["c_ghost=0.0"]["min_eig_W2"] >= -1e-13
            and hs_comb["lorentzian_hs_ghost_sweep"]["c_ghost=2.0"]["min_eig_W2"] < -1e-2
        ),
    }

    return {
        "meta": {"module": "mod2_internal_spaces_cw_hs", "runtime_sec": rt},
        "internal_spaces": spaces,
        "rotating_coriolis_stability": coriolis_rot,
        "cw_radiative_moduli_lifting": cw_lifting,
        "hs_tower_sk3_comb": hs_comb,
        "verdict": verdict,
    }


if __name__ == "__main__":
    import json
    res = run()
    print(json.dumps({"meta": res["meta"], "verdict": res["verdict"]}, indent=2))
