#!/usr/bin/env python3
"""
Paper 9 Production Module 3 (`mod3_diamond_intertwiner_connes.py`):
  Theorem 2 (Causal Diamond Multi-Overlap Intertwiner Trichotomy,
  Connes Radon-Nikodym Cocycle & Tight 4*sqrt(2) SK2 Comb Rate, 484D GNS
  Unprojected Type II_infty CLPW Crossed Product & 32D Product Clock, and Layer 2-B):
    1. 3-overlap Inv_G(adj^{otimes 3}) audit for SU(2), SU(3), SU(4).
    2. 4-overlap pairwise center completeness trichotomy across SU(2), SO(5)~=Sp(4),
       SU(3), SO(6)~=SU(4), and SO(8) (with ALL 28 SO(8) generators verified + hidden
       non-Abelian M_2(C) triality qubit in the C_2-only commutant).
    3. Connes Radon-Nikodym cocycle u_s = [D omega_A : D omega_B]_s, fixed-probe-V
       counterexample, exact tight 4*sqrt(2)*g*dt*||[omega_B, log omega_A]||_1 rate,
       and finite-shift lower bound.
    4. 484D GNS unprojected Type II_infty CLPW crossed-product (L_c = 121) traciality
       restoration vs cross-observer gravitational constraint violation, independent
       32D positive-energy product-clock benchmark SK2 audit, and Layer 2-B single-shot
       unraveling indistinguishability.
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
from scipy.linalg import eigh, expm, svd


def herm(A):
    return 0.5 * (A + A.conj().T)


def trace_norm(A):
    return float(np.sum(svd(A, compute_uv=False)))


def sun_structure_tensors(N):
    basis = []
    for i in range(N):
        for j in range(i + 1, N):
            E1 = np.zeros((N, N), dtype=complex)
            E1[i, j] = E1[j, i] = 0.5
            E2 = np.zeros((N, N), dtype=complex)
            E2[i, j] = -0.5j
            E2[j, i] = 0.5j
            basis.extend([E1, E2])
    for k in range(1, N):
        D = np.zeros((N, N), dtype=complex)
        for i in range(k):
            D[i, i] = 1.0
        D[k, k] = -float(k)
        D /= math.sqrt(float(2 * k * (k + 1)))
        basis.append(D)
    d = len(basis)
    G_chk = np.array([[float(np.real(np.trace(basis[a] @ basis[b]))) for b in range(d)] for a in range(d)])
    assert np.allclose(G_chk, 0.5 * np.eye(d), atol=1e-13)

    f = np.zeros((d, d, d), dtype=float)
    d_sym = np.zeros((d, d, d), dtype=float)
    for a in range(d):
        for b in range(d):
            cm = basis[a] @ basis[b] - basis[b] @ basis[a]
            ac = basis[a] @ basis[b] + basis[b] @ basis[a]
            for c in range(d):
                f[a, b, c] = float(np.real(-2j * np.trace(cm @ basis[c])))
                d_sym[a, b, c] = float(np.real(2.0 * np.trace(ac @ basis[c])))
    ad_gens = [herm(-1j * f[a].astype(complex)) for a in range(d)]
    return basis, f, d_sym, ad_gens


def audit_3overlap_intertwiner():
    results = {}
    for N in [2, 3, 4]:
        _, f, d_sym, ad_gens = sun_structure_tensors(N)
        d = N * N - 1

        JdotJ = np.zeros((d * d, d * d), dtype=complex)
        for a in range(d):
            JdotJ += np.kron(ad_gens[a], ad_gens[a])
        JdotJ = herm(JdotJ)
        c2_single = float(np.real(np.trace(sum(g @ g for g in ad_gens)) / d))
        C2_AB = 2.0 * c2_single * np.eye(d * d, dtype=complex) + 2.0 * JdotJ
        ev_AB, evec_AB = eigh(C2_AB)

        vf = f.reshape(d ** 3).astype(complex)
        nf = float(np.linalg.norm(vf))
        vf /= nf

        nd = float(np.linalg.norm(d_sym))
        has_d = bool(nd > 1e-10)
        vd = d_sym.reshape(d ** 3).astype(complex) / nd if has_d else None

        def check_inv_err(vec3):
            T3 = vec3.reshape(d, d, d)
            max_e = 0.0
            for a in range(d):
                Ja = ad_gens[a]
                act = (
                    np.einsum("ia,abc->ibc", Ja, T3)
                    + np.einsum("jb,abc->ajc", Ja, T3)
                    + np.einsum("kc,abc->abk", Ja, T3)
                )
                max_e = max(max_e, float(np.linalg.norm(act)))
            return max_e

        inv_err_f = check_inv_err(vf)
        inv_err_d = check_inv_err(vd) if has_d else 0.0
        orth_fd = float(abs(np.vdot(vf, vd))) if has_d else 0.0
        dim_inv3_from_AB = int(round(float(np.sum(np.abs(ev_AB - c2_single) < 1e-7)) / d))

        if not has_d:
            results[f"SU({N})"] = {
                "dim_adj": d,
                "dim_inv3": dim_inv3_from_AB,
                "inv_err_f": inv_err_f,
                "has_intertwiner_qubit": bool(dim_inv3_from_AB >= 2),
            }
            continue

        Q_inv = np.column_stack([vf, vd])
        max_single_marginal_err = 0.0
        for theta in [0.0, 0.37, 0.785, 1.21, math.pi / 2.0]:
            for phi in [0.0, 0.9, 1.57, 2.4]:
                psi = (math.cos(theta) * vf + np.exp(1j * phi) * math.sin(theta) * vd).reshape(d, d, d)
                rho_A = np.einsum("abc,dbc->ad", psi, psi.conj())
                rho_B = np.einsum("abc,adc->bd", psi, psi.conj())
                rho_C = np.einsum("abc,abd->cd", psi, psi.conj())
                I_mix = np.eye(d, dtype=complex) / float(d)
                max_single_marginal_err = max(
                    max_single_marginal_err,
                    trace_norm(rho_A - I_mix),
                    trace_norm(rho_B - I_mix),
                    trace_norm(rho_C - I_mix),
                )

        uniq_c2 = []
        for ev in ev_AB:
            if not uniq_c2 or abs(ev - uniq_c2[-1]) > 1e-6:
                uniq_c2.append(float(ev))
        max_center_nonscalar_err = 0.0
        center_restrictions = {}
        for lam_val in uniq_c2:
            mask = np.abs(ev_AB - lam_val) < 1e-6
            V_lam = evec_AB[:, mask]
            P_lam = V_lam @ V_lam.conj().T
            M_2x2 = np.zeros((2, 2), dtype=complex)
            for j in range(2):
                Tj = Q_inv[:, j].reshape(d * d, d)
                PTj = (P_lam @ Tj).reshape(d ** 3)
                for i in range(2):
                    M_2x2[i, j] = np.vdot(Q_inv[:, i], PTj)
            tr_half = 0.5 * np.trace(M_2x2)
            nonscalar = float(np.linalg.norm(M_2x2 - tr_half * np.eye(2), ord="fro"))
            max_center_nonscalar_err = max(max_center_nonscalar_err, nonscalar)
            center_restrictions[f"C2={lam_val:.2f}"] = {
                "dim_sector": int(np.sum(mask)),
                "scalar_val": float(np.real(tr_half)),
                "nonscalar_err": nonscalar,
            }

        mask_adj = np.abs(ev_AB - c2_single) < 1e-6
        P_adj = evec_AB[:, mask_adj] @ evec_AB[:, mask_adj].conj().T
        P_adj_t = P_adj.reshape(d, d, d, d)
        for einsum_str in ["bcef,aef->abc", "caef,fbe->abc"]:
            M2 = np.zeros((2, 2), dtype=complex)
            for j in range(2):
                Tj = Q_inv[:, j].reshape(d, d, d)
                PTj = np.einsum(einsum_str, P_adj_t, Tj, optimize=True).reshape(d ** 3)
                for i in range(2):
                    M2[i, j] = np.vdot(Q_inv[:, i], PTj)
            max_center_nonscalar_err = max(max_center_nonscalar_err, float(np.linalg.norm(M2 - np.eye(2), ord="fro")))

        swap_errs = {}
        for s_name, perm in [("S_AB", (1, 0, 2)), ("S_BC", (0, 2, 1)), ("S_CA", (2, 1, 0))]:
            M_sw = np.zeros((2, 2), dtype=complex)
            for j in range(2):
                Tj = np.transpose(Q_inv[:, j].reshape(d, d, d), perm).reshape(d ** 3)
                for i in range(2):
                    M_sw[i, j] = np.vdot(Q_inv[:, i], Tj)
            swap_errs[s_name] = float(np.linalg.norm(M_sw - np.diag([-1.0, 1.0]), ord="fro"))

        norm_f_col = math.sqrt(float(np.sum(f[:, :, 0] ** 2)))
        norm_d_col = math.sqrt(float(np.sum(d_sym[:, :, 0] ** 2)))
        F_norm = f.reshape(d * d, d) / norm_f_col
        D_norm = d_sym.reshape(d * d, d) / norm_d_col
        O_sigx_AB = (F_norm @ D_norm.T + D_norm @ F_norm.T).astype(complex)
        max_O_ginv_err = 0.0
        Id_d = np.eye(d, dtype=complex)
        for a in range(d):
            J_tot_a = np.kron(ad_gens[a], Id_d) + np.kron(Id_d, ad_gens[a])
            max_O_ginv_err = max(max_O_ginv_err, float(np.linalg.norm(J_tot_a @ O_sigx_AB - O_sigx_AB @ J_tot_a)))

        M_ox = np.zeros((2, 2), dtype=complex)
        for j in range(2):
            Tj = Q_inv[:, j].reshape(d * d, d)
            OTj = (O_sigx_AB @ Tj).reshape(d ** 3)
            for i in range(2):
                M_ox[i, j] = np.vdot(Q_inv[:, i], OTj)
        sigx_err = float(np.linalg.norm(M_ox - np.array([[0.0, 1.0], [1.0, 0.0]]), ord="fro"))

        O_sigy_AB = -1j * (F_norm @ D_norm.T - D_norm @ F_norm.T)
        M_oy = np.zeros((2, 2), dtype=complex)
        for j in range(2):
            Tj = Q_inv[:, j].reshape(d * d, d)
            OTj = (O_sigy_AB @ Tj).reshape(d ** 3)
            for i in range(2):
                M_oy[i, j] = np.vdot(Q_inv[:, i], OTj)
        sigy_err = float(np.linalg.norm(M_oy - np.array([[0.0, -1j], [1j, 0.0]]), ord="fro"))

        results[f"SU({N})"] = {
            "dim_adj": d,
            "dim_inv3": dim_inv3_from_AB,
            "inv_err_f": inv_err_f,
            "inv_err_d": inv_err_d,
            "orth_fd": orth_fd,
            "has_intertwiner_qubit": bool(dim_inv3_from_AB >= 2),
            "single_diamond_max_trace_dist_from_max_mix": max_single_marginal_err,
            "pairwise_centers_max_nonscalar_err": max_center_nonscalar_err,
            "pairwise_center_sectors": center_restrictions,
            "pairwise_swaps_vs_neg_sigz_errs": swap_errs,
            "full_pairwise_commutant_O_sigx_ginv_err": max_O_ginv_err,
            "full_pairwise_commutant_O_sigx_err": sigx_err,
            "full_pairwise_commutant_O_sigy_err": sigy_err,
        }
    return results


def audit_4overlap_pairwise_center_algebra():
    def algebra_dim(generators):
        D_m = generators[0].shape[0]
        basis_vecs = []
        min_kept = math.inf
        max_disc = 0.0

        def try_add(mat):
            nonlocal min_kept, max_disc
            v = mat.reshape(D_m * D_m).copy()
            for b in basis_vecs:
                v -= np.vdot(b, v) * b
            nrm = float(np.linalg.norm(v))
            if nrm > 1e-8:
                min_kept = min(min_kept, nrm)
                basis_vecs.append(v / nrm)
                return True
            max_disc = max(max_disc, nrm)
            return False

        for g in generators:
            try_add(g)
            try_add(g.conj().T)
        idx = 0
        while idx < len(basis_vecs):
            A_mat = basis_vecs[idx].reshape(D_m, D_m)
            for g in generators:
                try_add(A_mat @ g)
                try_add(g @ A_mat)
            idx += 1
            if len(basis_vecs) == D_m * D_m:
                break
        return len(basis_vecs), basis_vecs, float(min_kept), float(max_disc)

    def commutant_dim_and_nonabelian(generators, D_dim):
        Id_d = np.eye(D_dim, dtype=complex)
        C_st = np.vstack([np.kron(g, Id_d) - np.kron(Id_d, g.T) for g in generators])
        _, s_c, Vh_c = svd(C_st, full_matrices=True)
        kept_nz = s_c[s_c >= 1e-7]
        null_sv = s_c[s_c < 1e-7]
        null_v = Vh_c[s_c < 1e-7]
        c_dim = int(null_v.shape[0])
        mats = [v.reshape(D_dim, D_dim) for v in null_v]
        max_cm = 0.0
        for ii in range(c_dim):
            for jj in range(ii + 1, c_dim):
                max_cm = max(max_cm, float(np.linalg.norm(mats[ii] @ mats[jj] - mats[jj] @ mats[ii])))
        s_min_nz = float(np.min(kept_nz)) if len(kept_nz) > 0 else 0.0
        s_max_null = float(np.max(null_sv)) if len(null_sv) > 0 else 0.0
        return c_dim, max_cm, s_min_nz, s_max_null

    def _proj_channel_mats(P2_list, Q_mat, d_a):
        D_inv = Q_mat.shape[1]
        mats = [np.eye(D_inv, dtype=complex)]
        for P2 in P2_list:
            for perm, inv_perm in [((0, 1, 2, 3), (0, 1, 2, 3)), ((1, 2, 0, 3), (2, 0, 1, 3)), ((0, 2, 1, 3), (0, 2, 1, 3))]:
                M = np.zeros((D_inv, D_inv), dtype=complex)
                for j in range(D_inv):
                    Tj = np.transpose(Q_mat[:, j].reshape(d_a, d_a, d_a, d_a), perm).reshape(d_a * d_a, d_a * d_a)
                    PTj = np.transpose((P2 @ Tj).reshape(d_a, d_a, d_a, d_a), inv_perm).reshape(d_a ** 4)
                    M[:, j] = Q_mat.conj().T @ PTj
                mats.append(M)
        return mats

    out = {}
    # SU(2) and SU(3)
    for N in [2, 3]:
        basis_T, f, d_sym, ad_gens = sun_structure_tensors(N)
        d = N * N - 1
        c2_single = float(np.real(np.trace(sum(g @ g for g in ad_gens)) / d))
        JdotJ = sum(np.kron(ad_gens[a], ad_gens[a]) for a in range(d))
        C2_pair = herm(2.0 * c2_single * np.eye(d * d, dtype=complex) + 2.0 * JdotJ)
        ev_p, evec_p = eigh(C2_pair)

        I_d = np.eye(d, dtype=float)
        cands = [
            np.einsum("ab,cd->abcd", I_d, I_d),
            np.einsum("ac,bd->abcd", I_d, I_d),
            np.einsum("ad,bc->abcd", I_d, I_d),
        ]
        for T1 in [f, d_sym]:
            for T2 in [f, d_sym]:
                if np.linalg.norm(T1) < 1e-10 or np.linalg.norm(T2) < 1e-10:
                    continue
                cands.append(np.einsum("abe,cde->abcd", T1, T2))
                cands.append(np.einsum("ace,bde->abcd", T1, T2))
                cands.append(np.einsum("ade,bce->abcd", T1, T2))
        tr4 = np.zeros((d, d, d, d), dtype=complex)
        for a in range(d):
            for b in range(d):
                Tab = basis_T[a] @ basis_T[b]
                for c in range(d):
                    Tabc = Tab @ basis_T[c]
                    for dd in range(d):
                        tr4[a, b, c, dd] = np.trace(Tabc @ basis_T[dd])
        cands.extend([np.real(tr4), np.imag(tr4), np.real(np.transpose(tr4, (0, 2, 1, 3))), np.imag(np.transpose(tr4, (0, 2, 1, 3)))])

        M_cands = np.column_stack([c.reshape(d ** 4) for c in cands]).astype(complex)
        U_inv, s_inv, _ = svd(M_cands, full_matrices=False)
        dim_inv4 = int(np.sum(s_inv > 1e-8))
        Q4 = U_inv[:, :dim_inv4]

        max_ginv4 = 0.0
        for col in range(dim_inv4):
            T4 = Q4[:, col].reshape(d, d, d, d)
            for a in range(d):
                Ja = ad_gens[a]
                act = (
                    np.einsum("ia,abcd->ibcd", Ja, T4)
                    + np.einsum("jb,abcd->ajcd", Ja, T4)
                    + np.einsum("kc,abcd->abkd", Ja, T4)
                    + np.einsum("ld,abcd->abcl", Ja, T4)
                )
                max_ginv4 = max(max_ginv4, float(np.linalg.norm(act)))
        assert max_ginv4 < 1e-11

        uniq_c2 = []
        for ev in ev_p:
            if not uniq_c2 or abs(ev - uniq_c2[-1]) > 1e-6:
                uniq_c2.append(float(ev))
        center_projs_2 = []
        for lam_val in uniq_c2:
            mask = np.abs(ev_p - lam_val) < 1e-6
            V_lam = evec_p[:, mask]
            if N == 3 and abs(lam_val - 6.0) < 1e-4:
                Id8 = np.eye(8, dtype=complex)
                Jab_sub = [V_lam.conj().T @ (np.kron(ad_gens[a], Id8) + np.kron(Id8, ad_gens[a])) @ V_lam for a in range(8)]
                C3_sub = np.zeros((V_lam.shape[1], V_lam.shape[1]), dtype=complex)
                for a in range(8):
                    for b in range(8):
                        for c in range(8):
                            if abs(d_sym[a, b, c]) > 1e-12:
                                C3_sub += d_sym[a, b, c] * (Jab_sub[a] @ Jab_sub[b] @ Jab_sub[c])
                ev3, evec3 = eigh(herm(C3_sub))
                V_10 = V_lam @ evec3[:, ev3 > 0]
                V_10b = V_lam @ evec3[:, ev3 < 0]
                center_projs_2.extend([V_10 @ V_10.conj().T, V_10b @ V_10b.conj().T])
            else:
                center_projs_2.append(V_lam @ V_lam.conj().T)

        gens_alg = _proj_channel_mats(center_projs_2, Q4, d)
        alg_dim, _, _, _ = algebra_dim(gens_alg)
        D_m = dim_inv4
        commutant_dim, _, _, _ = commutant_dim_and_nonabelian(gens_alg, D_m)

        c2_projs = [evec_p[:, np.abs(ev_p - u) < 1e-6] @ evec_p[:, np.abs(ev_p - u) < 1e-6].conj().T for u in uniq_c2]
        c2_only_gens = _proj_channel_mats(c2_projs, Q4, d)
        c2_only_dim, _, gs_min_k, gs_max_d = algebra_dim(c2_only_gens)
        c2_only_comm_dim, c2_only_comm_max_nonab, sv_min_nz, sv_max_null = commutant_dim_and_nonabelian(c2_only_gens, D_m)

        out[f"SU({N})_4overlap"] = {
            "dim_inv4": dim_inv4,
            "full_matrix_alg_dim": D_m * D_m,
            "pairwise_center_alg_dim": alg_dim,
            "pairwise_center_commutant_dim": commutant_dim,
            "pairwise_centers_strictly_incomplete": bool(alg_dim < D_m * D_m),
            "c2_only_alg_dim": c2_only_dim,
            "c2_only_gs_min_kept": gs_min_k,
            "c2_only_gs_max_discarded": gs_max_d,
            "c2_only_commutant_dim": c2_only_comm_dim,
            "c2_only_comm_svd_min_nz": sv_min_nz,
            "c2_only_comm_svd_max_null": sv_max_null,
            "c2_only_commutant_max_commutator_norm": c2_only_comm_max_nonab,
            "c2_only_commutant_nonabelian": bool(c2_only_comm_max_nonab > 1e-6),
            "c2_only_strictly_incomplete": bool(c2_only_dim < D_m * D_m),
            "ginv_err": max_ginv4,
        }

    # SO(5) ~= Sp(4)
    so5_T = []
    for i in range(5):
        for j in range(i + 1, 5):
            M = np.zeros((5, 5), dtype=complex)
            M[i, j] = 1j / math.sqrt(2.0)
            M[j, i] = -1j / math.sqrt(2.0)
            so5_T.append(M)
    d5 = len(so5_T)
    f5 = np.zeros((d5, d5, d5), dtype=float)
    for a in range(d5):
        for b in range(d5):
            cm = so5_T[a] @ so5_T[b] - so5_T[b] @ so5_T[a]
            for c in range(d5):
                f5[a, b, c] = float(np.real(-1j * np.trace(cm @ so5_T[c])))
    ad5 = [herm(-1j * f5[a].astype(complex)) for a in range(d5)]
    c2_s5 = float(np.real(np.trace(sum(g @ g for g in ad5)) / d5))
    JdotJ5 = sum(np.kron(ad5[a], ad5[a]) for a in range(d5))
    C2_p5 = herm(2.0 * c2_s5 * np.eye(d5 * d5, dtype=complex) + 2.0 * JdotJ5)
    ev5, evec5 = eigh(C2_p5)
    uniq5 = []
    for ev in ev5:
        if not uniq5 or abs(ev - uniq5[-1]) > 1e-5:
            uniq5.append(float(ev))
    I10 = np.eye(d5, dtype=float)
    tr4_5 = np.zeros((d5, d5, d5, d5), dtype=float)
    for a in range(d5):
        for b in range(d5):
            Tab = so5_T[a] @ so5_T[b]
            for c in range(d5):
                Tabc = Tab @ so5_T[c]
                for dd in range(d5):
                    tr4_5[a, b, c, dd] = float(np.real(np.trace(Tabc @ so5_T[dd])))
    cands5 = [
        np.einsum("ab,cd->abcd", I10, I10), np.einsum("ac,bd->abcd", I10, I10), np.einsum("ad,bc->abcd", I10, I10),
        np.einsum("abe,cde->abcd", f5, f5), np.einsum("ace,bde->abcd", f5, f5), np.einsum("ade,bce->abcd", f5, f5),
        tr4_5, np.transpose(tr4_5, (0, 2, 1, 3)), np.transpose(tr4_5, (0, 3, 1, 2)),
    ]
    U5, s5, _ = svd(np.column_stack([c.reshape(d5 ** 4) for c in cands5]).astype(complex), full_matrices=False)
    dim4_5 = int(np.sum(s5 > 1e-8))
    Q4_5 = U5[:, :dim4_5]
    max_g5 = max(
        float(np.linalg.norm(
            np.einsum("ia,abcd->ibcd", ad5[a], Q4_5[:, col].reshape(d5, d5, d5, d5))
            + np.einsum("jb,abcd->ajcd", ad5[a], Q4_5[:, col].reshape(d5, d5, d5, d5))
            + np.einsum("kc,abcd->abkd", ad5[a], Q4_5[:, col].reshape(d5, d5, d5, d5))
            + np.einsum("ld,abcd->abcl", ad5[a], Q4_5[:, col].reshape(d5, d5, d5, d5))
        ))
        for col in range(dim4_5) for a in range(d5)
    )
    assert max_g5 < 1e-11
    c2_projs5 = [evec5[:, np.abs(ev5 - u) < 1e-5] @ evec5[:, np.abs(ev5 - u) < 1e-5].conj().T for u in uniq5]
    c2_gens5 = _proj_channel_mats(c2_projs5, Q4_5, d5)
    so5_alg_dim, _, gs5_min_k, gs5_max_d = algebra_dim(c2_gens5)
    so5_comm_dim, so5_comm_nonab, sv5_min_nz, sv5_max_null = commutant_dim_and_nonabelian(c2_gens5, dim4_5)
    out["SO(5)_Sp(4)_4overlap"] = {
        "dim_inv4": dim4_5,
        "full_matrix_alg_dim": dim4_5 * dim4_5,
        "pairwise_center_alg_dim": so5_alg_dim,
        "pairwise_center_commutant_dim": so5_comm_dim,
        "pairwise_centers_strictly_incomplete": bool(so5_alg_dim < dim4_5 * dim4_5),
        "c2_only_alg_dim": so5_alg_dim,
        "c2_only_gs_min_kept": gs5_min_k,
        "c2_only_gs_max_discarded": gs5_max_d,
        "c2_only_commutant_dim": so5_comm_dim,
        "c2_only_comm_svd_min_nz": sv5_min_nz,
        "c2_only_comm_svd_max_null": sv5_max_null,
        "c2_only_commutant_max_commutator_norm": so5_comm_nonab,
        "c2_only_commutant_nonabelian": bool(so5_comm_nonab > 1e-6),
        "c2_only_strictly_incomplete": bool(so5_alg_dim < dim4_5 * dim4_5),
        "ginv_err": max_g5,
    }

    # SO(6) ~= SU(4)
    basis4, f4, d4, ad4 = sun_structure_tensors(4)
    d4_adj = 15
    c2_s4 = float(np.real(np.trace(sum(g @ g for g in ad4)) / d4_adj))
    JdotJ4 = sum(np.kron(ad4[a], ad4[a]) for a in range(d4_adj))
    C2_p4 = herm(2.0 * c2_s4 * np.eye(d4_adj * d4_adj, dtype=complex) + 2.0 * JdotJ4)
    ev4, evec4 = eigh(C2_p4)
    uniq4 = []
    for ev in ev4:
        if not uniq4 or abs(ev - uniq4[-1]) > 1e-5:
            uniq4.append(float(ev))
    I15 = np.eye(d4_adj, dtype=float)
    cands4 = [
        np.einsum("ab,cd->abcd", I15, I15),
        np.einsum("ac,bd->abcd", I15, I15),
        np.einsum("ad,bc->abcd", I15, I15),
    ]
    for T1 in [f4, d4]:
        for T2 in [f4, d4]:
            cands4.append(np.einsum("abe,cde->abcd", T1, T2))
            cands4.append(np.einsum("ace,bde->abcd", T1, T2))
            cands4.append(np.einsum("ade,bce->abcd", T1, T2))
    T4_arr = np.array(basis4)
    AB4 = np.einsum("aik,bkj->abij", T4_arr, T4_arr)
    tr4_su4 = np.einsum("abij,cdji->abcd", AB4, AB4)
    cands4.extend([
        np.real(tr4_su4), np.imag(tr4_su4),
        np.real(np.transpose(tr4_su4, (0, 2, 1, 3))),
        np.imag(np.transpose(tr4_su4, (0, 2, 1, 3))),
    ])
    M_c4 = np.column_stack([c.reshape(d4_adj ** 4) for c in cands4])
    eg4, Ug4 = eigh(M_c4.T @ M_c4)
    keep4 = eg4 > 1e-8
    Q4_su4 = (M_c4 @ (Ug4[:, keep4] / np.sqrt(eg4[keep4])[None, :])).astype(complex)
    dim4_su4 = int(Q4_su4.shape[1])
    assert dim4_su4 == 9
    max_g4 = 0.0
    for col in range(dim4_su4):
        T_v = Q4_su4[:, col].reshape(d4_adj, d4_adj, d4_adj, d4_adj)
        for a in range(d4_adj):
            Ja = ad4[a]
            act = (
                np.einsum("ia,abcd->ibcd", Ja, T_v)
                + np.einsum("jb,abcd->ajcd", Ja, T_v)
                + np.einsum("kc,abcd->abkd", Ja, T_v)
                + np.einsum("ld,abcd->abcl", Ja, T_v)
            )
            max_g4 = max(max_g4, float(np.linalg.norm(act)))
    assert max_g4 < 1e-11

    c2_projs4 = [evec4[:, np.abs(ev4 - u) < 1e-5] @ evec4[:, np.abs(ev4 - u) < 1e-5].conj().T for u in uniq4]
    c2_gens4 = _proj_channel_mats(c2_projs4, Q4_su4, d4_adj)
    c2_dim4, _, gs4_min_k, gs4_max_d = algebra_dim(c2_gens4)
    c2_comm4, c2_comm4_max_nonab, sv4_min_nz, sv4_max_null = commutant_dim_and_nonabelian(c2_gens4, dim4_su4)

    V90 = evec4[:, np.abs(ev4 - 8.0) < 1e-5]
    Id15 = np.eye(d4_adj, dtype=complex)
    Jab4 = [V90.conj().T @ (np.kron(ad4[a], Id15) + np.kron(Id15, ad4[a])) @ V90 for a in range(d4_adj)]
    C3_4 = np.zeros((V90.shape[1], V90.shape[1]), dtype=complex)
    for a in range(d4_adj):
        for b in range(d4_adj):
            for c in range(d4_adj):
                if abs(d4[a, b, c]) > 1e-12:
                    C3_4 += d4[a, b, c] * (Jab4[a] @ Jab4[b] @ Jab4[c])
    ev3_4, evec3_4 = eigh(herm(C3_4))
    full_projs4 = []
    for u in uniq4:
        V_u = evec4[:, np.abs(ev4 - u) < 1e-5]
        if abs(u - 8.0) < 1e-4:
            V_45 = V_u @ evec3_4[:, ev3_4 > 0]
            V_45b = V_u @ evec3_4[:, ev3_4 < 0]
            full_projs4.extend([V_45 @ V_45.conj().T, V_45b @ V_45b.conj().T])
        else:
            full_projs4.append(V_u @ V_u.conj().T)
    full_gens4 = _proj_channel_mats(full_projs4, Q4_su4, d4_adj)
    full_dim4, _, _, _ = algebra_dim(full_gens4)
    full_comm4, _, _, _ = commutant_dim_and_nonabelian(full_gens4, dim4_su4)
    out["SO(6)_SU(4)_4overlap"] = {
        "dim_inv4": dim4_su4,
        "full_matrix_alg_dim": dim4_su4 * dim4_su4,
        "pairwise_center_alg_dim": full_dim4,
        "pairwise_center_commutant_dim": full_comm4,
        "pairwise_centers_strictly_incomplete": bool(full_dim4 < dim4_su4 * dim4_su4),
        "c2_only_alg_dim": c2_dim4,
        "c2_only_gs_min_kept": gs4_min_k,
        "c2_only_gs_max_discarded": gs4_max_d,
        "c2_only_commutant_dim": c2_comm4,
        "c2_only_comm_svd_min_nz": sv4_min_nz,
        "c2_only_comm_svd_max_null": sv4_max_null,
        "c2_only_commutant_max_commutator_norm": c2_comm4_max_nonab,
        "c2_only_commutant_nonabelian": bool(c2_comm4_max_nonab > 1e-6),
        "c2_only_strictly_incomplete": bool(c2_dim4 < dim4_su4 * dim4_su4),
        "ginv_err": max_g4,
    }

    # SO(8) Triality (ALL 28 generators!)
    so8_T, pairs8 = [], []
    for i in range(8):
        for j in range(i + 1, 8):
            M = np.zeros((8, 8), dtype=complex)
            M[i, j] = 1j / math.sqrt(2.0)
            M[j, i] = -1j / math.sqrt(2.0)
            so8_T.append(M)
            pairs8.append((i, j))
    d8 = 28
    T8_arr = np.array(so8_T)
    cm8 = np.einsum("aik,bkj->abij", T8_arr, T8_arr) - np.einsum("bik,akj->abij", T8_arr, T8_arr)
    f8 = np.real(-1j * np.einsum("abij,cji->abc", cm8, T8_arr))
    ad8 = [herm(-1j * f8[a].astype(complex)) for a in range(d8)]
    c2_s8 = float(np.real(np.trace(sum(g @ g for g in ad8)) / d8))
    JdotJ8 = sum(np.kron(ad8[a], ad8[a]) for a in range(d8))
    C2_p8 = herm(2.0 * c2_s8 * np.eye(d8 * d8, dtype=complex) + 2.0 * JdotJ8)
    ev8, evec8 = eigh(C2_p8)
    uniq8 = []
    for ev in ev8:
        if not uniq8 or abs(ev - uniq8[-1]) > 1e-5:
            uniq8.append(float(ev))
    I28 = np.eye(d8, dtype=float)
    AB8 = np.einsum("aik,bkj->abij", T8_arr, T8_arr)
    tr4_8 = np.real(np.einsum("abij,cdji->abcd", AB8, AB8))
    pf8 = np.zeros((d8, d8, d8, d8), dtype=float)

    def _perm_sign(seq):
        inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
        return -1.0 if (inv % 2) else 1.0

    for a in range(d8):
        i1, j1 = pairs8[a]
        s1 = {i1, j1}
        for b in range(d8):
            i2, j2 = pairs8[b]
            if i2 in s1 or j2 in s1:
                continue
            s2 = s1 | {i2, j2}
            for c in range(d8):
                i3, j3 = pairs8[c]
                if i3 in s2 or j3 in s2:
                    continue
                rem = sorted(set(range(8)) - (s2 | {i3, j3}))
                pf8[a, b, c, pairs8.index((rem[0], rem[1]))] = _perm_sign([i1, j1, i2, j2, i3, j3, rem[0], rem[1]])

    cands8 = [
        np.einsum("ab,cd->abcd", I28, I28), np.einsum("ac,bd->abcd", I28, I28), np.einsum("ad,bc->abcd", I28, I28),
        np.einsum("abe,cde->abcd", f8, f8), np.einsum("ace,bde->abcd", f8, f8), np.einsum("ade,bce->abcd", f8, f8),
        tr4_8, np.transpose(tr4_8, (0, 2, 1, 3)), np.transpose(tr4_8, (0, 3, 1, 2)), pf8,
    ]
    M_c8 = np.column_stack([c.reshape(d8 ** 4) for c in cands8])
    eg8, Ug8 = eigh(M_c8.T @ M_c8)
    keep8 = eg8 > 1e-8
    Q4_8 = (M_c8 @ (Ug8[:, keep8] / np.sqrt(eg8[keep8])[None, :])).astype(complex)
    dim4_8 = int(Q4_8.shape[1])
    assert dim4_8 == 7
    max_g8 = 0.0
    for col in range(dim4_8):
        T_v = Q4_8[:, col].reshape(d8, d8, d8, d8)
        for a in range(d8):
            Ja = ad8[a]
            act = (
                np.tensordot(Ja, T_v, axes=([1], [0]))
                + np.moveaxis(np.tensordot(Ja, T_v, axes=([1], [1])), 0, 1)
                + np.moveaxis(np.tensordot(Ja, T_v, axes=([1], [2])), 0, 2)
                + np.moveaxis(np.tensordot(Ja, T_v, axes=([1], [3])), 0, 3)
            )
            max_g8 = max(max_g8, float(np.linalg.norm(act)))
    assert max_g8 < 1e-11

    c2_projs8 = [evec8[:, np.abs(ev8 - u) < 1e-5] @ evec8[:, np.abs(ev8 - u) < 1e-5].conj().T for u in uniq8]
    c2_gens8 = _proj_channel_mats(c2_projs8, Q4_8, d8)
    c2_dim8, _, gs8_min_k, gs8_max_d = algebra_dim(c2_gens8)
    c2_comm8, c2_comm8_max_nonab, sv8_min_nz, sv8_max_null = commutant_dim_and_nonabelian(c2_gens8, dim4_8)

    V105 = evec8[:, np.abs(ev8 - 8.0) < 1e-5]
    S2_map = np.zeros((64, d8 * d8), dtype=complex)
    for a in range(d8):
        for b in range(d8):
            Mab = 0.5 * (so8_T[a] @ so8_T[b] + so8_T[b] @ so8_T[a])
            Mab = Mab - (np.trace(Mab) / 8.0) * np.eye(8)
            S2_map[:, a * d8 + b] = Mab.ravel()
    ev_v, evec_v = eigh(herm(V105.conj().T @ (S2_map.conj().T @ S2_map) @ V105))
    V_35v = V105 @ evec_v[:, ev_v > 1e-5]
    V_70 = V105 @ evec_v[:, np.abs(ev_v) <= 1e-5]
    ev_pf, evec_pf = eigh(herm(V_70.conj().T @ pf8.reshape(d8 * d8, d8 * d8) @ V_70))
    V_35s = V_70 @ evec_pf[:, ev_pf > 0]
    V_35c = V_70 @ evec_pf[:, ev_pf < 0]
    P_35v = V_35v @ V_35v.conj().T
    P_35s = V_35s @ V_35s.conj().T
    P_35c = V_35c @ V_35c.conj().T
    Id28 = np.eye(d8, dtype=complex)
    triality_proj_ginv_err = 0.0
    for a in range(d8):
        J2_a = np.kron(ad8[a], Id28) + np.kron(Id28, ad8[a])
        for P_t in (P_35v, P_35s, P_35c):
            triality_proj_ginv_err = max(triality_proj_ginv_err, float(np.linalg.norm(J2_a @ P_t - P_t @ J2_a)))
    assert triality_proj_ginv_err < 1e-11
    full_projs8 = []
    for u in uniq8:
        V_u = evec8[:, np.abs(ev8 - u) < 1e-5]
        if abs(u - 8.0) < 1e-4:
            full_projs8.extend([P_35v, P_35s, P_35c])
        else:
            full_projs8.append(V_u @ V_u.conj().T)
    full_gens8 = _proj_channel_mats(full_projs8, Q4_8, d8)
    full_dim8, _, _, _ = algebra_dim(full_gens8)
    full_comm8, _, _, _ = commutant_dim_and_nonabelian(full_gens8, dim4_8)
    # Direct verification of the analytic SO(8) cross-pairing singlet overlaps sqrt(dim(lambda))/28
    I28 = np.eye(d8, dtype=complex)
    s23_vec = np.einsum("ad,bc->abcd", I28, I28).reshape(d8 ** 4) / float(d8)
    s23_q = Q4_8.conj().T @ s23_vec
    expected_ch_dims = sorted([1, 28, 35, 35, 35, 300, 350])
    ch_overlaps = []
    for P_ch in full_projs8:
        M_ch = np.zeros((dim4_8, dim4_8), dtype=complex)
        for j in range(dim4_8):
            Tj = Q4_8[:, j].reshape(d8 * d8, d8 * d8)
            M_ch[:, j] = Q4_8.conj().T @ (P_ch @ Tj).reshape(d8 ** 4)
        ch_overlaps.append(float(np.sqrt(max(0.0, np.real(np.vdot(s23_q, M_ch @ s23_q))))))
    ch_overlaps_sorted = sorted(ch_overlaps)
    expected_overlaps_sorted = [math.sqrt(float(dm)) / 28.0 for dm in expected_ch_dims]
    analytic_singlet_overlap_err = float(max(abs(a - b) for a, b in zip(ch_overlaps_sorted, expected_overlaps_sorted)))
    out["SO(8)_triality_4overlap"] = {
        "dim_inv4": dim4_8,
        "full_matrix_alg_dim": dim4_8 * dim4_8,
        "pairwise_center_alg_dim": full_dim8,
        "pairwise_center_commutant_dim": full_comm8,
        "pairwise_centers_strictly_incomplete": bool(full_dim8 < dim4_8 * dim4_8),
        "c2_only_alg_dim": c2_dim8,
        "c2_only_gs_min_kept": gs8_min_k,
        "c2_only_gs_max_discarded": gs8_max_d,
        "c2_only_commutant_dim": c2_comm8,
        "c2_only_comm_svd_min_nz": sv8_min_nz,
        "c2_only_comm_svd_max_null": sv8_max_null,
        "c2_only_commutant_max_commutator_norm": c2_comm8_max_nonab,
        "c2_only_commutant_nonabelian": bool(c2_comm8_max_nonab > 1e-6),
        "c2_only_strictly_incomplete": bool(c2_dim8 < dim4_8 * dim4_8),
        "triality_split_dims": [int(V_35v.shape[1]), int(V_35s.shape[1]), int(V_35c.shape[1])],
        "triality_projectors_all28_ginv_err": triality_proj_ginv_err,
        "analytic_cross_singlet_overlap_err": analytic_singlet_overlap_err,
        "hidden_triality_qubit_in_C2_commutant": bool(c2_dim8 == 26 and c2_comm8 == 5 and c2_comm8_max_nonab > 1.0),
        "ginv_err_all28_gens": max_g8,
    }
    return out


def audit_connes_cocycle_and_sk_comb():
    d = 4
    I4 = np.eye(d, dtype=complex)
    pA = np.array([0.48, 0.27, 0.16, 0.09])
    omega_A = np.diag(pA).astype(complex)
    log_A = np.diag(np.log(pA)).astype(complex)

    G = np.array([
        [0.0, -1j, 0.0, 0.0],
        [1j,  0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0],
    ], dtype=complex)
    V_sym = np.diag([1.0, 1.0, -1.0, -1.0]).astype(complex)
    V_probes = [
        np.array([[1, 0.5, 0, 0], [0.5, -1, 0.3, 0], [0, 0.3, 0.4, 0.2], [0, 0, 0.2, -0.4]], dtype=complex),
        np.array([[0, -0.7j, 0.4, 0], [0.7j, 0, 0, 0.2], [0.4, 0, 0, -0.5j], [0, 0.2, 0.5j, 0]], dtype=complex),
        np.diag([1.0, -0.5, -0.5, 0.0]).astype(complex),
    ]

    def build_2step_modular_comb(omega_state, H_mod_flow, V_op, dt=0.45, g_coup=0.4, t0_shift=0.0):
        H_B = -H_mod_flow
        U_shift = expm(-1j * t0_shift * H_B)
        rho0 = U_shift @ omega_state @ U_shift.conj().T
        U_p = expm(-1j * dt * (H_B + g_coup * V_op))
        U_m = expm(-1j * dt * (H_B - g_coup * V_op))
        U_map = {+1.0: U_p, -1.0: U_m}
        vals = [1.0, -1.0]
        W2 = np.zeros((2, 2, 2, 2, 2, 2, 2, 2), dtype=complex)
        for i1 in range(2):
            for i2 in range(2):
                for j1 in range(2):
                    for j2 in range(2):
                        W2[i1, i1, i2, i2, j1, j1, j2, j2] = complex(np.trace(
                            U_map[vals[i2]] @ U_map[vals[i1]] @ rho0 @ U_map[vals[j1]].conj().T @ U_map[vals[j2]].conj().T
                        ))
        return herm(W2.reshape(16, 16))

    def modular_Delta_mat(om):
        return np.kron(om, np.linalg.inv(om).T)

    Delta_A = modular_Delta_mat(omega_A)
    cocycle_sweep = []
    test_cases = [("theta=0.00", 0.0, omega_A)]
    for th in [0.1, 0.3, 0.7, 1.2, math.pi / 2.0]:
        U = expm(-1j * th * G)
        test_cases.append((f"theta={th:.2f}", th, herm(U @ omega_A @ U.conj().T)))
    p_comm = np.array([0.60, 0.22, 0.12, 0.06])
    test_cases.append(("commuting_nonisospec", None, np.diag(p_comm).astype(complex)))

    for label, th_val, omega_B in test_cases:
        evB, evecB = eigh(omega_B)
        log_B = herm(evecB @ np.diag(np.log(evB)) @ evecB.conj().T)
        Delta_B = modular_Delta_mat(omega_B)

        def u_cocycle(s):
            A_is = np.diag(pA ** (1j * s))
            B_mis = evecB @ np.diag(evB ** (-1j * s)) @ evecB.conj().T
            return A_is @ B_mis

        def sigma_A(s, X):
            U = np.diag(pA ** (1j * s))
            return U @ X @ U.conj().T

        def sigma_B(s, X):
            U = evecB @ np.diag(evB ** (1j * s)) @ evecB.conj().T
            return U @ X @ U.conj().T

        s1, s2 = 0.7, 0.5
        u1 = u_cocycle(s1)
        u2 = u_cocycle(s2)
        u12 = u_cocycle(s1 + s2)
        unitary_err = float(np.linalg.norm(u1.conj().T @ u1 - I4, "fro"))
        cocycle_law_err = float(np.linalg.norm(u12 - u1 @ sigma_B(s1, u2), "fro"))
        intertwine_err = float(np.linalg.norm(sigma_A(s1, V_probes[0]) - u1 @ sigma_B(s1, V_probes[0]) @ u1.conj().T, "fro"))
        cocycle_nonstat = float(np.linalg.norm(sigma_B(s2, u1) - u1, "fro"))

        comm_Delta = float(np.linalg.norm(Delta_A @ Delta_B - Delta_B @ Delta_A, "fro"))
        comm_om_log = trace_norm(omega_B @ log_A - log_A @ omega_B)
        M_comm = 1j * (omega_B @ log_A - log_A @ omega_B)
        U_p, _, Vh_p = svd(M_comm)
        X_opt = (U_p @ Vh_p).conj().T
        eps_s = 1e-6
        deriv_fd = abs((np.trace(omega_B @ sigma_A(eps_s, X_opt)) - np.trace(omega_B @ sigma_A(-eps_s, X_opt))) / (2.0 * eps_s))
        sup_bound_err = abs(float(deriv_fd) - comm_om_log)

        W2_A_sym = build_2step_modular_comb(omega_A, log_A, V_sym)
        W2_B_sym = build_2step_modular_comb(omega_B, log_B, V_sym)
        fixed_V_sym_dist = 0.5 * trace_norm(W2_A_sym - W2_B_sym)

        max_obs_comb_dist = 0.0
        max_sk2_stat_viol = 0.0
        for Vp in V_probes:
            W2_A = build_2step_modular_comb(omega_A, log_A, Vp)
            W2_B = build_2step_modular_comb(omega_B, log_B, Vp)
            max_obs_comb_dist = max(max_obs_comb_dist, 0.5 * trace_norm(W2_A - W2_B))
            W2_BA_0 = build_2step_modular_comb(omega_B, log_A, Vp, t0_shift=0.0)
            W2_BA_t = build_2step_modular_comb(omega_B, log_A, Vp, t0_shift=0.6)
            max_sk2_stat_viol = max(max_sk2_stat_viol, 0.5 * trace_norm(W2_BA_t - W2_BA_0))

        M_herm = herm(1j * (log_A @ omega_B - omega_B @ log_A))
        evm_h, evecm_h = eigh(M_herm)
        V_rate = herm(evecm_h @ np.diag(np.sign(evm_h)) @ evecm_h.conj().T)
        g_sm, dt_sm, eps_t0 = 0.02, 0.02, 1e-5
        W2_rp = build_2step_modular_comb(omega_B, log_A, V_rate, dt=dt_sm, g_coup=g_sm, t0_shift=+eps_t0)
        W2_rm = build_2step_modular_comb(omega_B, log_A, V_rate, dt=dt_sm, g_coup=g_sm, t0_shift=-eps_t0)
        sk2_comb_init_rate = 0.5 * trace_norm((W2_rp - W2_rm) / (2.0 * eps_t0))
        sk2_exact_asymp_bound = 4.0 * math.sqrt(2.0) * g_sm * dt_sm * comm_om_log
        sk2_rate_vs_4sqrt2_rel_err = (
            abs(sk2_comb_init_rate - sk2_exact_asymp_bound) / sk2_exact_asymp_bound
            if sk2_exact_asymp_bound > 1e-12 else sk2_comb_init_rate
        )

        t0_fin = 0.5
        U_t0 = expm(-1j * t0_fin * (-log_A))
        diff_rho_t0 = herm(U_t0 @ omega_B @ U_t0.conj().T - omega_B)
        ev_dr, evec_dr = eigh(diff_rho_t0)
        V_opt_t0 = herm(evec_dr @ np.diag(np.sign(ev_dr)) @ evec_dr.conj().T)
        W2_opt_0 = build_2step_modular_comb(omega_B, log_A, V_opt_t0, dt=0.2, g_coup=0.1, t0_shift=0.0)
        W2_opt_t = build_2step_modular_comb(omega_B, log_A, V_opt_t0, dt=0.2, g_coup=0.1, t0_shift=t0_fin)
        opt_comb_t0_dist = 0.5 * trace_norm(W2_opt_t - W2_opt_0)
        opt_comb_t0_lower = 2.0 * 0.1 * 0.2 * trace_norm(diff_rho_t0)

        cocycle_sweep.append({
            "case": label,
            "theta": th_val,
            "unitary_err": unitary_err,
            "cocycle_law_err": cocycle_law_err,
            "intertwine_err": intertwine_err,
            "comm_Delta_fro": comm_Delta,
            "comm_omegaB_logA_tr1": comm_om_log,
            "sup_deriv_vs_tr1_err": sup_bound_err,
            "cocycle_nonstat_norm": cocycle_nonstat,
            "fixed_V_sym_comb_dist": fixed_V_sym_dist,
            "max_IC_obs_comb_dist": max_obs_comb_dist,
            "max_SK2_stationarity_viol": max_sk2_stat_viol,
            "sk2_comb_init_rate": sk2_comb_init_rate,
            "sk2_exact_4sqrt2_bound": sk2_exact_asymp_bound,
            "sk2_rate_vs_4sqrt2_rel_err": sk2_rate_vs_4sqrt2_rel_err,
            "opt_comb_t0_dist": opt_comb_t0_dist,
            "opt_comb_t0_2gdt_lower": opt_comb_t0_lower,
            "opt_comb_exceeds_lower": bool(opt_comb_t0_dist >= opt_comb_t0_lower - 1e-12),
        })

    # 484D GNS CLPW Unprojected Crossed-Product Type II_infty Semifinite Trace Audit (L_c = 121)
    p2A = np.array([0.72, 0.28])
    h2A = -np.diag(np.log(p2A)).astype(complex)
    I2 = np.eye(2, dtype=complex)
    H_mod_2A = herm(np.kron(h2A, I2) - np.kron(I2, h2A.T))
    psi_2A = np.diag(np.sqrt(p2A)).reshape(4).astype(complex)
    gns_vac_err = float(np.linalg.norm(H_mod_2A @ psi_2A))

    Delta_2A = math.log(p2A[0] / p2A[1])
    dq_c = Delta_2A / 4.0
    L_c = 121
    q_grid_c = (np.arange(L_c) - L_c // 2) * dq_c
    k_freq_c = 2.0 * math.pi * np.fft.fftfreq(L_c, d=dq_c)
    F_dft_c = np.fft.fft(np.eye(L_c)) / math.sqrt(L_c)
    p_op_c = herm(F_dft_c.conj().T @ np.diag(k_freq_c) @ F_dft_c)
    q_op_c = np.diag(q_grid_c).astype(complex)
    IL_c = np.eye(L_c, dtype=complex)

    W_clpw_A = expm(1j * np.kron(H_mod_2A, p_op_c))
    a2_op = np.array([[0.3, 0.7 - 0.2j], [0.7 + 0.2j, -0.3]], dtype=complex)
    b2_op = np.array([[0.5, -0.4j], [0.4j, -0.1]], dtype=complex)
    a2_dr = W_clpw_A @ np.kron(np.kron(a2_op, I2), IL_c) @ W_clpw_A.conj().T
    b2_dr = W_clpw_A @ np.kron(np.kron(b2_op, I2), IL_c) @ W_clpw_A.conj().T
    H_grav_2A = np.kron(H_mod_2A, IL_c) + np.kron(I4, q_op_c)
    g_clk_c = np.exp(-0.5 * (q_grid_c / 1.5) ** 2).astype(complex)
    g_clk_c /= np.linalg.norm(g_clk_c)
    comm_H_a_clpw = H_grav_2A @ a2_dr - a2_dr @ H_grav_2A
    clpw_grav_comm_err = float(np.linalg.norm(comm_H_a_clpw @ np.kron(psi_2A, g_clk_c)))
    clpw_global_op_norm_comm = float(np.linalg.norm(comm_H_a_clpw, 2))
    mask_int_c = np.abs(q_grid_c) <= 9.5
    P_int_c = np.kron(I4, np.diag(mask_int_c.astype(float)))
    clpw_interior_op_norm_comm = float(np.linalg.norm(comm_H_a_clpw @ P_int_c, 2))

    f_q_c = np.diag(np.exp(-0.5 * ((q_grid_c - 0.5) / 1.2) ** 2)).astype(complex)
    g_q_c = np.diag(np.exp(-0.5 * ((q_grid_c + 0.5) / 1.2) ** 2)).astype(complex)
    X_clpw = a2_dr @ np.kron(I4, f_q_c)
    Y_clpw = b2_dr @ np.kron(I4, g_q_c)

    def _tau_clpw(M):
        M4 = M.reshape(4, L_c, 4, L_c)
        diag_q = np.einsum("a,aqbq,b->q", psi_2A.conj(), M4, psi_2A)
        return complex(np.sum(np.exp(-q_grid_c[mask_int_c]) * diag_q[mask_int_c]))

    clpw_tau_identity = float(np.real(_tau_clpw(np.eye(4 * L_c, dtype=complex))))
    t_xy = _tau_clpw(X_clpw @ Y_clpw)
    t_yx = _tau_clpw(Y_clpw @ X_clpw)
    clpw_tracial_rel_err = float(abs(t_xy - t_yx) / abs(t_xy))
    pre_clpw_non_tracial = float(abs(np.trace(np.diag(p2A) @ (a2_op @ b2_op - b2_op @ a2_op))))

    # Cross-observer gravitational dressing mismatch sweep over rotation angle theta_rot
    clpw_cross_sweep = []
    for th_r in [0.0, 0.2, 0.4, 0.7, 1.0, math.pi / 2.0]:
        U2_r = expm(-1j * th_r * np.array([[0.0, -1j], [1j, 0.0]], dtype=complex))
        om2r = herm(U2_r @ np.diag(p2A) @ U2_r.conj().T)
        ev2r, evec2r = eigh(om2r)
        h2r = -herm(evec2r @ np.diag(np.log(ev2r)) @ evec2r.conj().T)
        H_mod_2r = herm(np.kron(h2r, I2) - np.kron(I2, h2r.T))
        W_clpw_r = expm(1j * np.kron(H_mod_2r, p_op_c))
        a2_dr_r = W_clpw_r @ np.kron(np.kron(a2_op, I2), IL_c) @ W_clpw_r.conj().T
        viol_r = float(np.linalg.norm((H_grav_2A @ a2_dr_r - a2_dr_r @ H_grav_2A) @ np.kron(psi_2A, g_clk_c)))
        clpw_cross_sweep.append({"theta": th_r, "grav_constraint_viol": viol_r})
    clpw_cross_grav_viol = [r["grav_constraint_viol"] for r in clpw_cross_sweep if abs(r["theta"] - 0.7) < 1e-9][0]

    # Independent 32D Positive-Energy Product-Clock Benchmark (Pi_+ = 1_{q >= 0}, no GNS doubling)
    h_A = -log_A
    U_07 = expm(-1j * 0.7 * G)
    omega_B07 = herm(U_07 @ omega_A @ U_07.conj().T)
    evB07, evecB07 = eigh(omega_B07)
    h_B07 = -herm(evecB07 @ np.diag(np.log(evB07)) @ evecB07.conj().T)

    L_clk = 16
    q_grid = np.linspace(-3.5, 3.5, L_clk)
    idx_pos = np.where(q_grid >= 0.0)[0]
    q_pos = np.diag(q_grid[idx_pos]).astype(complex)
    I_pos = np.eye(len(idx_pos), dtype=complex)
    H_II1_A = herm(np.kron(h_A, I_pos) + np.kron(I4, q_pos))
    H_II1_B = herm(np.kron(h_B07, I_pos) + np.kron(I4, q_pos))
    rho_II1_A = expm(-H_II1_A)
    rho_II1_A /= np.trace(rho_II1_A)
    rho_II1_B = expm(-H_II1_B)
    rho_II1_B /= np.trace(rho_II1_B)
    h_comm = -np.diag(np.log(p_comm)).astype(complex)
    H_II1_comm = herm(np.kron(h_comm, I_pos) + np.kron(I4, q_pos))
    comm_H_II1_noncomm = float(np.linalg.norm(H_II1_A @ H_II1_B - H_II1_B @ H_II1_A, "fro"))
    comm_H_II1_comm = float(np.linalg.norm(H_II1_A @ H_II1_comm - H_II1_comm @ H_II1_A, "fro"))

    V_cp = herm(np.kron(V_probes[0], I_pos) + 0.25 * np.kron(V_probes[1], expm(-0.5 * q_pos)))

    def build_2step_II1_comb(rho_st, H_gen, V_op, dt=0.4, g=0.35, t0=0.0):
        Us = expm(-1j * t0 * H_gen)
        r0 = Us @ rho_st @ Us.conj().T
        Up = expm(-1j * dt * (H_gen + g * V_op))
        Um = expm(-1j * dt * (H_gen - g * V_op))
        U_m = {+1.0: Up, -1.0: Um}
        vals = [1.0, -1.0]
        W2 = np.zeros((2, 2, 2, 2, 2, 2, 2, 2), dtype=complex)
        for i1 in range(2):
            for i2 in range(2):
                for j1 in range(2):
                    for j2 in range(2):
                        W2[i1, i1, i2, i2, j1, j1, j2, j2] = np.trace(
                            U_m[vals[i2]] @ U_m[vals[i1]] @ r0 @ U_m[vals[j1]].conj().T @ U_m[vals[j2]].conj().T
                        )
        return herm(W2.reshape(16, 16))

    W2_II1_A = build_2step_II1_comb(rho_II1_A, H_II1_A, V_cp)
    W2_II1_B = build_2step_II1_comb(rho_II1_B, H_II1_B, V_cp)
    W2_II1_BA0 = build_2step_II1_comb(rho_II1_B, H_II1_A, V_cp, t0=0.0)
    W2_II1_BAt = build_2step_II1_comb(rho_II1_B, H_II1_A, V_cp, t0=0.6)
    W2_II1_CA0 = build_2step_II1_comb(expm(-H_II1_comm) / np.trace(expm(-H_II1_comm)), H_II1_A, V_cp, t0=0.0)
    W2_II1_CAt = build_2step_II1_comb(expm(-H_II1_comm) / np.trace(expm(-H_II1_comm)), H_II1_A, V_cp, t0=0.6)

    clpw_and_product_clock_audit = {
        "gns_clpw_dim": int(4 * L_c),
        "gns_clpw_L_c": L_c,
        "gns_clpw_algebra_type": "finite_dim_Type_I_discretization_of_CLPW_dressing_kinematics",
        "continuum_clock_only_limit_type": "Type_I_M2_tensor_Linfty_R_with_nontrivial_center",
        "matter_qubit_state_2d": [0.72, 0.28],
        "gns_clpw_q_range": [float(q_grid_c[0]), float(q_grid_c[-1])],
        "gns_clpw_tau_identity_interior": clpw_tau_identity,
        "gns_vacuum_Hmod_err": gns_vac_err,
        "clpw_grav_constraint_comm_err": clpw_grav_comm_err,
        "clpw_grav_constraint_global_op_norm_wraparound": clpw_global_op_norm_comm,
        "clpw_grav_constraint_interior_q9p5_op_norm": clpw_interior_op_norm_comm,
        "pre_clpw_non_traciality": pre_clpw_non_tracial,
        "clpw_tracial_rel_err": clpw_tracial_rel_err,
        "clpw_cross_observer_grav_viol": clpw_cross_grav_viol,
        "clpw_cross_observer_sweep": clpw_cross_sweep,
        "product_clock_benchmark_model": "32D_positive_energy_product_clock_without_GNS_or_crossed_product",
        "corner_dim": int(H_II1_A.shape[0]),
        "comm_H_II1_noncomm": comm_H_II1_noncomm,
        "comm_H_II1_comm_ctrl": comm_H_II1_comm,
        "W2_II1_A_min_eig": float(np.min(eigh(W2_II1_A, eigvals_only=True))),
        "W2_II1_B_min_eig": float(np.min(eigh(W2_II1_B, eigvals_only=True))),
        "W2_II1_A_vs_B_trace_dist": 0.5 * trace_norm(W2_II1_A - W2_II1_B),
        "W2_II1_cross_SK2_stat_viol_noncomm": 0.5 * trace_norm(W2_II1_BAt - W2_II1_BA0),
        "W2_II1_cross_SK2_stat_viol_comm_ctrl": 0.5 * trace_norm(W2_II1_CAt - W2_II1_CA0),
    }

    # Layer 2-B single-shot unraveling boundary test
    W2_A_ref = build_2step_modular_comb(omega_A, log_A, V_probes[0])
    ev_w, evec_w = eigh(W2_A_ref)
    keep = ev_w > 1e-12
    K_unrav1 = evec_w[:, keep] * np.sqrt(ev_w[keep])[None, :]
    r_rank = K_unrav1.shape[1]
    rng = np.random.default_rng(20260930)
    U_haar, _ = np.linalg.qr(rng.standard_normal((r_rank, r_rank)) + 1j * rng.standard_normal((r_rank, r_rank)))
    K_unrav2 = K_unrav1 @ U_haar

    traj_diff = max(
        trace_norm(np.outer(K_unrav1[:, k], K_unrav1[:, k].conj()) - np.outer(K_unrav2[:, k], K_unrav2[:, k].conj()))
        for k in range(r_rank)
    )
    max_born_discrepancy = 0.0
    for _ in range(10):
        R_t = rng.standard_normal((16, 4)) + 1j * rng.standard_normal((16, 4))
        T_seq = R_t @ R_t.conj().T
        T_seq /= np.trace(T_seq)
        p1 = sum(float(np.real(np.vdot(K_unrav1[:, k], T_seq @ K_unrav1[:, k]))) for k in range(r_rank))
        p2 = sum(float(np.real(np.vdot(K_unrav2[:, k], T_seq @ K_unrav2[:, k]))) for k in range(r_rank))
        max_born_discrepancy = max(max_born_discrepancy, abs(p1 - p2))

    W2_B_ref = build_2step_modular_comb(omega_B07, -h_B07, V_probes[0])
    layer2A_observer_comb_dist = 0.5 * trace_norm(W2_A_ref - W2_B_ref)

    layer2B_audit = {
        "comb_kraus_rank": int(r_rank),
        "single_shot_trajectory_max_diff": float(traj_diff),
        "layer2B_max_multi_time_Born_discrepancy": float(max_born_discrepancy),
        "layer2A_genuine_observer_A_vs_B_comb_dist": float(layer2A_observer_comb_dist),
    }

    return {
        "connes_cocycle_sweep": cocycle_sweep,
        "clpw_crossed_product_and_product_clock_audit": clpw_and_product_clock_audit,
        "layer2B_boundary_audit": layer2B_audit,
    }


def run():
    t0 = time.perf_counter()
    ov3 = audit_3overlap_intertwiner()
    ov4 = audit_4overlap_pairwise_center_algebra()
    connes = audit_connes_cocycle_and_sk_comb()
    rt = round(time.perf_counter() - t0, 4)

    sw = connes["connes_cocycle_sweep"]
    clpw = connes["clpw_crossed_product_and_product_clock_audit"]
    l2b = connes["layer2B_boundary_audit"]

    verdict = {
        "three_overlap_intertwiner_qubit_center_blindness": bool(
            ov3["SU(2)"]["dim_inv3"] == 1
            and ov3["SU(3)"]["dim_inv3"] == 2
            and ov3["SU(4)"]["dim_inv3"] == 2
            and ov3["SU(3)"]["single_diamond_max_trace_dist_from_max_mix"] < 1e-14
            and ov3["SU(3)"]["pairwise_centers_max_nonscalar_err"] < 1e-13
            and ov3["SU(4)"]["pairwise_centers_max_nonscalar_err"] < 1e-13
            and ov3["SU(3)"]["full_pairwise_commutant_O_sigx_err"] < 1e-13
            and ov3["SU(3)"]["full_pairwise_commutant_O_sigy_err"] < 1e-13
        ),
        "four_overlap_gauge_group_completeness_trichotomy": bool(
            ov4["SU(2)_4overlap"]["c2_only_alg_dim"] == 9
            and ov4["SO(5)_Sp(4)_4overlap"]["c2_only_alg_dim"] == 36
            and ov4["SU(3)_4overlap"]["c2_only_alg_dim"] == 28
            and ov4["SU(3)_4overlap"]["c2_only_commutant_dim"] == 4
            and (not ov4["SU(3)_4overlap"]["c2_only_commutant_nonabelian"])
            and ov4["SU(3)_4overlap"]["pairwise_center_alg_dim"] == 64
            and ov4["SO(6)_SU(4)_4overlap"]["c2_only_alg_dim"] == 39
            and ov4["SO(6)_SU(4)_4overlap"]["c2_only_commutant_dim"] == 4
            and (not ov4["SO(6)_SU(4)_4overlap"]["c2_only_commutant_nonabelian"])
            and ov4["SO(6)_SU(4)_4overlap"]["pairwise_center_alg_dim"] == 81
            and ov4["SO(8)_triality_4overlap"]["hidden_triality_qubit_in_C2_commutant"]
            and ov4["SO(8)_triality_4overlap"]["pairwise_center_alg_dim"] == 49
            and ov4["SO(8)_triality_4overlap"]["analytic_cross_singlet_overlap_err"] < 1e-13
            and ov4["SO(8)_triality_4overlap"]["ginv_err_all28_gens"] < 1e-11
            and ov4["SO(8)_triality_4overlap"]["triality_projectors_all28_ginv_err"] < 1e-11
            and all(
                v["c2_only_gs_min_kept"] > 1e-3 and v["c2_only_gs_max_discarded"] < 1e-12
                and v["c2_only_comm_svd_min_nz"] > 1e-3 and v["c2_only_comm_svd_max_null"] < 1e-12
                for v in ov4.values()
            )
        ),
        "connes_cocycle_identities_and_4sqrt2_sk2_rate_exact": bool(
            max(r["unitary_err"] for r in sw) < 1e-14
            and max(r["cocycle_law_err"] for r in sw) < 1e-14
            and max(r["intertwine_err"] for r in sw) < 1e-14
            and max(r["sup_deriv_vs_tr1_err"] for r in sw) < 1e-10
            and max(r["fixed_V_sym_comb_dist"] for r in sw if r["theta"] is not None) < 1e-14
            and max(r["sk2_rate_vs_4sqrt2_rel_err"] for r in sw if r["comm_omegaB_logA_tr1"] > 1e-6) < 1e-3
            and all(r["opt_comb_exceeds_lower"] for r in sw)
            and [r["max_SK2_stationarity_viol"] for r in sw if r["case"] == "commuting_nonisospec"][0] < 1e-14
        ),
        "gns_clpw_484d_traciality_and_cross_observer_violation": bool(
            clpw["gns_clpw_dim"] == 484
            and clpw["gns_vacuum_Hmod_err"] < 1e-14
            and clpw["clpw_grav_constraint_comm_err"] < 1e-12
            and clpw["clpw_grav_constraint_interior_q9p5_op_norm"] < 1e-12
            and clpw["clpw_grav_constraint_global_op_norm_wraparound"] > 10.0
            and clpw["gns_clpw_tau_identity_interior"] > 1.0e4
            and clpw["pre_clpw_non_traciality"] > 0.2
            and clpw["clpw_tracial_rel_err"] < 1e-11
            and clpw["clpw_cross_observer_grav_viol"] > 0.1
            and clpw["W2_II1_cross_SK2_stat_viol_noncomm"] > 0.01
            and clpw["W2_II1_cross_SK2_stat_viol_comm_ctrl"] < 1e-14
        ),
        "layer2B_unraveling_indistinguishable_vs_layer2A_observer_gap": bool(
            l2b["single_shot_trajectory_max_diff"] > 0.5
            and l2b["layer2B_max_multi_time_Born_discrepancy"] < 1e-14
            and l2b["layer2A_genuine_observer_A_vs_B_comb_dist"] > 0.05
        ),
    }

    return {
        "meta": {"module": "mod3_diamond_intertwiner_connes", "runtime_sec": rt},
        "III_A_3overlap_intertwiner": ov3,
        "III_A_4overlap_pairwise_centers": ov4,
        "III_B_connes_and_layer2B": connes,
        "verdict": verdict,
    }


if __name__ == "__main__":
    import json
    res = run()
    print(json.dumps({"meta": res["meta"], "verdict": res["verdict"]}, indent=2))
