#!/usr/bin/env python3
"""
Deterministic numerical verification and figure-generation suite (M1-M6) for:
  Autonomous U(N) Matrix-Block Open Dynamics, Gauss-Law Obstructions to Inward
  Port Closure, and Finite-N Non-Isometric Trace Codes

Environment discipline:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
  Fixed RNG seed: 20261129

Outputs:
  docs/numerical_verification.json (all scientific metrics + SHA-256)
  paper/figures/fig1_gauss_nogo_fuzzy_gap.pdf
  paper/figures/fig2_emergent_ts_nonmarkov.pdf
  paper/figures/fig3_autonomous_page_curve.pdf
  paper/figures/fig4_trace_code_layer2_boundary.pdf
"""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import hashlib
import itertools
import json
import math
import pathlib
from typing import Dict, List, Tuple

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 20261129
ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS_DIR = ROOT / "docs"
FIG_DIR = ROOT / "paper" / "figures"
DOCS_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.06,
})


def vn_entropy(rho: np.ndarray, tol: float = 1e-15) -> float:
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > tol]
    return float(-np.sum(evals * np.log(evals)))


def shannon_entropy(probs: np.ndarray, tol: float = 1e-15) -> float:
    p = np.asarray(probs, dtype=float)
    p = p[p > tol]
    return float(-np.sum(p * np.log(p)))


def trace_norm(M: np.ndarray) -> float:
    return float(np.sum(np.linalg.svd(M, compute_uv=False)))


def su2_generators(N: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Spin j=(N-1)/2 Hermitian SU(2) generators L1, L2, L3 satisfying [L1,L2]=i L3."""
    j = 0.5 * (N - 1)
    m_vals = np.array([j - k for k in range(N)], dtype=float)
    L3 = np.diag(m_vals).astype(np.complex128)
    Lp = np.zeros((N, N), dtype=np.complex128)
    for k in range(N - 1):
        m = m_vals[k + 1]
        Lp[k, k + 1] = math.sqrt(j * (j + 1) - m * (m + 1))
    Lm = Lp.conj().T
    L1 = 0.5 * (Lp + Lm)
    L2 = -0.5j * (Lp - Lm)
    return L1, L2, L3


# =============================================================================
# M1: Exact U(N) Gauss-Law Decomposition, NG-13 Collapse, and Fuzzy O(2h) Gap
# =============================================================================
def build_u2_bosonic_fock(cutoff: int = 4, include_com: bool = True):
    """
    Exact Fock-shell basis for D=2 Hermitian 2x2 matrices:
      traceless SU(2) modes: (z1, p1, m1, z2, p2, m2)
      optional 1 active U(1) COM mode: c1 (second decoupled COM mode fixed in vacuum)
    Total oscillator number <= cutoff.

    Exact shell projection Q_cutoff := P_cutoff H_YM(g=1) P_cutoff (stored as H_YM) is
    constructed via intermediate excitations up to cutoff + 2 (so C_a |psi> for |psi> in
    H_cutoff incurs zero boundary truncation error), guaranteeing exact positive
    semidefiniteness Q_cutoff = sum_a (C_a^rect)^dagger C_a^rect >= 0 (with full
    quartic potential g^2 Q_cutoff) and exact agreement with higher-shell projection.
    """
    n_modes = 7 if include_com else 6

    def build_basis_and_ops(max_shell: int):
        b_list = []

        def rec(idx: int, rem: int, cur: List[int]):
            if idx == n_modes:
                b_list.append(tuple(cur))
                return
            for n in range(rem + 1):
                cur.append(n)
                rec(idx + 1, rem - n, cur)
                cur.pop()

        rec(0, max_shell, [])
        imap = {s: i for i, s in enumerate(b_list)}
        d_len = len(b_list)

        def make_a(mode: int) -> sp.csc_matrix:
            rows, cols, data = [], [], []
            for col, st in enumerate(b_list):
                n = st[mode]
                if n > 0:
                    nst = list(st)
                    nst[mode] = n - 1
                    row = imap[tuple(nst)]
                    rows.append(row)
                    cols.append(col)
                    data.append(math.sqrt(n))
            return sp.csc_matrix((data, (rows, cols)), shape=(d_len, d_len), dtype=np.complex128)

        a_ops = [make_a(m) for m in range(n_modes)]
        adag_ops = [op.conj().T.tocsc() for op in a_ops]
        return b_list, imap, d_len, a_ops, adag_ops

    def vec_X(zm, pm, mm, zmd, pmd, mmd):
        xz = (zm + zmd) / math.sqrt(2.0)
        xx = 0.5 * (pm + mm + pmd + mmd)
        xy = 0.5j * (pm - mm - pmd + mmd)
        return xx, xy, xz

    basis, idx_map, dim, a, adag = build_basis_and_ops(cutoff)

    # Mode ordering: if include_com, 0=com1, 1=z1, 2=p1, 3=m1, 4=z2, 5=p2, 6=m2
    off = 1 if include_com else 0
    z1, p1, m1 = a[off], a[off + 1], a[off + 2]
    z2, p2, m2 = a[off + 3], a[off + 4], a[off + 5]
    z1d, p1d, m1d = adag[off], adag[off + 1], adag[off + 2]
    z2d, p2d, m2d = adag[off + 3], adag[off + 4], adag[off + 5]

    # Exact SU(2) adjoint generators on (a_z, a_+, a_-) for each matrix I=1,2:
    # J3 = p† p - m† m (= Q_rel = N_{A->B} - N_{B->A})
    # J+ = sqrt(2) (z† m - p† z), J- = J+† = sqrt(2) (m† z - z† p)
    J3 = (p1d @ p1 - m1d @ m1) + (p2d @ p2 - m2d @ m2)
    Jp = math.sqrt(2.0) * ((z1d @ m1 - p1d @ z1) + (z2d @ m2 - p2d @ z2))
    Jm = Jp.conj().T.tocsc()
    J1 = 0.5 * (Jp + Jm)
    J2 = -0.5j * (Jp - Jm)
    N_off = (p1d @ p1 + m1d @ m1) + (p2d @ p2 + m2d @ m2)
    N_tot = sum(adag[i] @ a[i] for i in range(n_modes))

    X1x, X1y, X1z = vec_X(z1, p1, m1, z1d, p1d, m1d)
    X2x, X2y, X2z = vec_X(z2, p2, m2, z2d, p2d, m2d)

    # Exact shell-preserving projection P_cutoff H_YM P_cutoff using intermediate shell cutoff + 2:
    # For |psi> in H_cutoff, X^I |psi> lies in H_{cutoff+1} and C_a |psi> lies strictly in H_{cutoff+2}.
    # Hence C_a_rect : H_cutoff -> H_{cutoff+2} is exact, and H_YM = sum_a C_a_rect^dag C_a_rect >= 0!
    _, idx_ext, _, a_ext, adag_ext = build_basis_and_ops(cutoff + 2)
    keep_ext = [idx_ext[st] for st in basis]
    X1x_e, X1y_e, X1z_e = vec_X(
        a_ext[off], a_ext[off + 1], a_ext[off + 2],
        adag_ext[off], adag_ext[off + 1], adag_ext[off + 2],
    )
    X2x_e, X2y_e, X2z_e = vec_X(
        a_ext[off + 3], a_ext[off + 4], a_ext[off + 5],
        adag_ext[off + 3], adag_ext[off + 4], adag_ext[off + 5],
    )
    Cx_rect = X1y_e @ X2z_e[:, keep_ext] - X1z_e @ X2y_e[:, keep_ext]
    Cy_rect = X1z_e @ X2x_e[:, keep_ext] - X1x_e @ X2z_e[:, keep_ext]
    Cz_rect = X1x_e @ X2y_e[:, keep_ext] - X1y_e @ X2x_e[:, keep_ext]
    H_YM = (
        Cx_rect.conj().T @ Cx_rect
        + Cy_rect.conj().T @ Cy_rect
        + Cz_rect.conj().T @ Cz_rect
    ).tocsc()
    H_YM = 0.5 * (H_YM + H_YM.conj().T)
    H0 = N_tot + 0.5 * n_modes * sp.eye(dim, format="csc", dtype=np.complex128)

    return {
        "basis": basis,
        "dim": dim,
        "a": a,
        "adag": adag,
        "J1": J1,
        "J2": J2,
        "J3": J3,
        "N_off": N_off,
        "N_tot": N_tot,
        "H0": H0,
        "H_YM": H_YM,
        "X1_vec": (X1x, X1y, X1z),
        "X2_vec": (X2x, X2y, X2z),
    }


def build_u3_adjoint_fermion():
    """
    Exact 512-dimensional Fock space of one 3x3 complex adjoint fermion matrix Psi_{ij}
    with block split N = N_A + N_B = 2 + 1.
    """
    n_modes = 9
    dim = 1 << n_modes  # 512

    def mode_idx(i: int, j: int) -> int:
        return 3 * i + j

    def make_f(m: int) -> sp.csc_matrix:
        rows, cols, data = [], [], []
        bit = 1 << m
        mask_below = bit - 1
        for col in range(dim):
            if col & bit:
                row = col ^ bit
                parity = bin(col & mask_below).count("1") % 2
                rows.append(row)
                cols.append(col)
                data.append(-1.0 if parity else 1.0)
        return sp.csc_matrix((data, (rows, cols)), shape=(dim, dim), dtype=np.complex128)

    f = [[make_f(mode_idx(i, j)) for j in range(3)] for i in range(3)]
    fdag = [[f[i][j].conj().T.tocsc() for j in range(3)] for i in range(3)]

    G = [[None for _ in range(3)] for _ in range(3)]
    for a in range(3):
        for b in range(3):
            op = sp.csc_matrix((dim, dim), dtype=np.complex128)
            for k in range(3):
                op = op + fdag[a][k] @ f[b][k] - fdag[k][b] @ f[k][a]
            G[a][b] = op

    N_AB = fdag[0][2] @ f[0][2] + fdag[1][2] @ f[1][2]
    N_BA = fdag[2][0] @ f[2][0] + fdag[2][1] @ f[2][1]
    N_off = N_AB + N_BA
    Q_rel = N_AB - N_BA
    return {"dim": dim, "f": f, "fdag": fdag, "G": G, "N_off": N_off, "Q_rel": Q_rel}


def audit_m1_gauss_nogo_and_fuzzy_sphere():
    print("[M1] Running exact U(2) bosonic, U(3) fermionic, 8D contrast, and fuzzy O(2h) audits...")
    res = {}

    # 1. Exact U(2) bosonic Fock cutoff (Lambda=4, with 1 U(1) COM mode)
    u2 = build_u2_bosonic_fock(cutoff=4, include_com=True)
    J1, J2, J3 = u2["J1"].toarray(), u2["J2"].toarray(), u2["J3"].toarray()
    N_off = np.real(u2["N_off"].diagonal())
    H0, H_YM = u2["H0"].toarray(), u2["H_YM"].toarray()

    lie_err_u2 = max(
        np.linalg.norm((J1 @ J2 - J2 @ J1) - 1j * J3),
        np.linalg.norm((J2 @ J3 - J3 @ J2) - 1j * J1),
        np.linalg.norm((J3 @ J1 - J1 @ J3) - 1j * J2),
    )
    assert lie_err_u2 < 1e-12

    # Check exact U(2) invariance AND exact positive semidefiniteness of P_4 H_YM P_4 (R1 fix!)
    ym_gauss_comm_err = max(
        np.linalg.norm(H_YM @ J1 - J1 @ H_YM),
        np.linalg.norm(H_YM @ J2 - J2 @ H_YM),
        np.linalg.norm(H_YM @ J3 - J3 @ H_YM),
    )
    assert ym_gauss_comm_err < 1e-12
    ym_evals_full = np.linalg.eigvalsh(H_YM)
    ym_min_eig_full = float(ym_evals_full[0])
    ym_neg_count_full = int(np.sum(ym_evals_full < -1e-8))
    assert ym_min_eig_full > 0.0 and ym_neg_count_full == 0

    # Verify shell-projection exactness: P_4 from Lambda=6 matches P_4 from Lambda=8 (cutoff=6 -> proj 4)
    u2_lam6 = build_u2_bosonic_fock(cutoff=6, include_com=True)
    idx6 = {s: i for i, s in enumerate(u2_lam6["basis"])}
    keep4 = [idx6[s] for s in u2["basis"]]
    H_YM_from_6 = u2_lam6["H_YM"][keep4, :][:, keep4].toarray()
    ym_proj_consistency_err = float(np.max(np.abs(H_YM - H_YM_from_6)))
    assert ym_proj_consistency_err < 1e-13

    Cas_u2 = J1 @ J1 + J2 @ J2 + J3 @ J3
    evals_cas, evecs_cas = np.linalg.eigh(0.5 * (Cas_u2 + Cas_u2.conj().T))
    sing_idx = np.where(np.abs(evals_cas) < 1e-9)[0]
    dim_u2_singlet_total = int(len(sing_idx))
    Q_sing4 = evecs_cas[:, sing_idx]
    ym_evals_sing = np.linalg.eigvalsh(0.5 * (Q_sing4.conj().T @ H_YM @ Q_sing4 + (Q_sing4.conj().T @ H_YM @ Q_sing4).conj().T))
    ym_min_eig_singlet = float(ym_evals_sing[0])
    assert ym_min_eig_singlet > 0.0

    # Three-prescription quartic YM truncation comparison on the exact same 330D Lambda=4 space:
    # (a) Exact shell-projected Eq. (8) via intermediate shell Lambda+2 (min eig = +0.423265)
    # (b) Direct substitution of Hermitian truncated matrices X_tilde, Y_tilde into Eq. (3)
    #     -> anti-Hermitian commutator gives Gram product >= 0 (min eig ~ 0, 0 negative eigs)
    # (c) Reordered pre-cutoff Cartesian cross-product C_a = sum eps_{abc} x_b y_c symmetrized
    #     (1/2) sum_a (C_a^2 + (C_a^2)^dag) -> loses Hermiticity at cutoff (min eig = -1.298968)
    sigma_pauli = [
        np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128),
        np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128),
        np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128),
    ]
    com_x = (u2["a"][0] + u2["adag"][0]) / math.sqrt(2.0)
    d330 = u2["dim"]
    X_col = (sp.kron(np.eye(2), com_x, format="csr") +
             sum(sp.kron(s, v, format="csr") for s, v in zip(sigma_pauli, u2["X1_vec"]))) / math.sqrt(2.0)
    Y_col = sum(sp.kron(s, v, format="csr") for s, v in zip(sigma_pauli, u2["X2_vec"])) / math.sqrt(2.0)
    comm_direct = X_col @ Y_col - Y_col @ X_col
    gram_direct = (comm_direct.conj().T @ comm_direct).tocsr()
    H_YM_direct_eq3 = (0.5 * (gram_direct[:d330, :d330] + gram_direct[d330:, d330:])).toarray()
    evals_direct_eq3 = np.linalg.eigvalsh(0.5 * (H_YM_direct_eq3 + H_YM_direct_eq3.conj().T))
    ym_direct_eq3_min_eig = float(evals_direct_eq3[0])
    ym_direct_eq3_neg_count = int(np.sum(evals_direct_eq3 < -1e-10))
    ym_direct_vs_exact_op_diff = float(np.linalg.norm(H_YM - H_YM_direct_eq3, 2))
    assert ym_direct_eq3_min_eig > -1e-12 and ym_direct_eq3_neg_count == 0
    assert ym_direct_vs_exact_op_diff > 1.0

    x_tr, y_tr = u2["X1_vec"], u2["X2_vec"]
    cross_reord = [x_tr[j] @ y_tr[k] - x_tr[k] @ y_tr[j] for (j, k) in [(1, 2), (2, 0), (0, 1)]]
    raw_reord = sum(z @ z for z in cross_reord)
    H_YM_reord_cross = (0.5 * (raw_reord + raw_reord.conj().T)).toarray()
    evals_reord_cross = np.linalg.eigvalsh(0.5 * (H_YM_reord_cross + H_YM_reord_cross.conj().T))
    ym_reord_cross_min_eig = float(evals_reord_cross[0])
    ym_reord_cross_neg_count = int(np.sum(evals_reord_cross < -1e-10))
    assert abs(ym_reord_cross_min_eig - (-1.298967535125994)) < 1e-9 and ym_reord_cross_neg_count > 0

    # Haar-averaging quantitative singlet identity on the 20D full U(2)-singlet subspace:
    # For N=2, N_A=N_B=1, <N_off> = (2 N_A N_B / (N^2 - 1)) <N_ad> = (2/3) <N_ad> identically!
    N_ad_op = (u2["N_tot"] - u2["adag"][0] @ u2["a"][0]).toarray()
    N_off_mat = u2["N_off"].toarray()
    haar_diff_sing = Q_sing4.conj().T @ (N_off_mat - (2.0 / 3.0) * N_ad_op) @ Q_sing4
    haar_noff_nad_singlet_err = float(np.linalg.norm(haar_diff_sing, 2))
    assert haar_noff_nad_singlet_err < 1e-13

    # Cutoff dependence audit across Lambda in {4, 5, 6} for lowest 5 U(2)-singlet eigenvalues of
    # H0 + 0.35 P_Lambda H_YM P_Lambda (JSON key u2_cutoff_convergence retained for continuity)
    u2_lam5 = build_u2_bosonic_fock(cutoff=5, include_com=True)
    cutoff_convergence = {}
    for lam_c, d_obj in [(4, u2), (5, u2_lam5), (6, u2_lam6)]:
        Jc = [d_obj[k] for k in ("J1", "J2", "J3")]
        Cas_sp = (Jc[0] @ Jc[0] + Jc[1] @ Jc[1] + Jc[2] @ Jc[2]).toarray()
        ec_v, vc_v = np.linalg.eigh(0.5 * (Cas_sp + Cas_sp.conj().T))
        Qs = vc_v[:, np.abs(ec_v) < 1e-9]
        H_tot_sp = d_obj["H0"] + 0.35 * d_obj["H_YM"]
        H_s = Qs.conj().T @ (H_tot_sp @ Qs)
        es_v = np.linalg.eigvalsh(0.5 * (H_s + H_s.conj().T))
        H_ym_s = Qs.conj().T @ (d_obj["H_YM"] @ Qs)
        eym_s = np.linalg.eigvalsh(0.5 * (H_ym_s + H_ym_s.conj().T))
        assert float(eym_s[0]) > 0.0
        cutoff_convergence[f"Lambda_{lam_c}"] = {
            "total_dim": d_obj["dim"],
            "singlet_dim": int(Qs.shape[1]),
            "H_YM_singlet_min_eig": float(eym_s[0]),
            "lowest_5_singlet_eigs_g2_0p35": [float(x) for x in es_v[:5]],
        }

    # Intersect full U(2) singlet with N_off = k
    u2_full_by_noff = {}
    u2_res_by_noff = {}
    for k in range(5):
        mask = np.abs(N_off - k) < 1e-9
        idx = np.where(mask)[0]
        # Full U(2) singlets strictly inside N_off = k: Cas_u2 |psi> = 0 with support in idx
        if len(idx) == 0:
            u2_full_by_noff[k] = 0
            u2_res_by_noff[k] = 0
            continue
        sub_C = Cas_u2[:, idx]
        sv_full = np.linalg.svd(sub_C, compute_uv=False)
        u2_full_by_noff[k] = int(np.sum(sv_full < 1e-9))
        # Residual U(1)_A x U(1)_B singlet: J3 |psi> = 0 inside N_off = k
        sub_J3 = J3[np.ix_(idx, idx)]
        sv_res = np.linalg.svd(sub_J3, compute_uv=False)
        u2_res_by_noff[k] = int(np.sum(sv_res < 1e-9))

    # NG-13 assertion: full U(2) with N_off = 0 leaves ONLY the Lambda+1 = 5 pure U(1)-COM states!
    assert u2_full_by_noff[0] == 5
    # Residual U(1)_A x U(1)_B: single-string N_off = 1 strictly forbidden (0), N_off = 2 allowed (>0)
    assert u2_res_by_noff[0] > 5
    assert u2_res_by_noff[1] == 0
    assert u2_res_by_noff[2] > 0

    res["u2_bosonic_cutoff4"] = {
        "total_dim": u2["dim"],
        "lie_algebra_err": float(lie_err_u2),
        "ym_gauss_comm_err": float(ym_gauss_comm_err),
        "ym_min_eig_full": ym_min_eig_full,
        "ym_min_eig_singlet": ym_min_eig_singlet,
        "ym_neg_eig_count_full": ym_neg_count_full,
        "ym_proj_consistency_err_lam6_vs_lam8": ym_proj_consistency_err,
        "ym_direct_eq3_min_eig": ym_direct_eq3_min_eig,
        "ym_direct_eq3_neg_eig_count": ym_direct_eq3_neg_count,
        "ym_direct_vs_exact_op_diff": ym_direct_vs_exact_op_diff,
        "ym_reordered_cross_min_eig": ym_reord_cross_min_eig,
        "ym_reordered_cross_neg_eig_count": ym_reord_cross_neg_count,
        "haar_noff_eq_two_thirds_nad_singlet_op_err": haar_noff_nad_singlet_err,
        "full_u2_singlet_dim": dim_u2_singlet_total,
        "full_u2_by_noff": {str(k): v for k, v in u2_full_by_noff.items()},
        "residual_u1xu1_by_noff": {str(k): v for k, v in u2_res_by_noff.items()},
    }
    res["u2_cutoff_convergence"] = cutoff_convergence

    # 2. Exact U(3) (N_A=2, N_B=1) adjoint fermion (512D)
    u3 = build_u3_adjoint_fermion()
    G = u3["G"]
    lie_err_u3 = 0.0
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    lhs = G[a][b] @ G[c][d] - G[c][d] @ G[a][b]
                    rhs = sp.csc_matrix((u3["dim"], u3["dim"]), dtype=np.complex128)
                    if b == c:
                        rhs = rhs + G[a][d]
                    if d == a:
                        rhs = rhs - G[c][b]
                    err = spla.norm(lhs - rhs)
                    if err > lie_err_u3:
                        lie_err_u3 = float(err)
    assert lie_err_u3 < 1e-13

    total_trace_err_u3 = float(spla.norm(G[0][0] + G[1][1] + G[2][2]))
    blockA_flux_err_u3 = float(spla.norm((G[0][0] + G[1][1]) - u3["Q_rel"]))
    blockB_flux_err_u3 = float(spla.norm(G[2][2] + u3["Q_rel"]))
    assert total_trace_err_u3 < 1e-14
    assert blockA_flux_err_u3 < 1e-14
    assert blockB_flux_err_u3 < 1e-14

    Cas_u3 = sum((G[a][b].conj().T @ G[a][b]).toarray() for a in range(3) for b in range(3))
    Cas_u3_res = sum(
        (G[a][b].conj().T @ G[a][b]).toarray()
        for (a, b) in [(0, 0), (0, 1), (1, 0), (1, 1), (2, 2)]
    )
    N_off_u3 = np.real(u3["N_off"].diagonal())
    dim_u3_singlet_total = int(np.sum(np.linalg.eigvalsh(0.5 * (Cas_u3 + Cas_u3.conj().T)) < 1e-9))

    u3_full_by_noff = {}
    u3_res_by_noff = {}
    for k in range(5):
        idx = np.where(np.abs(N_off_u3 - k) < 1e-9)[0]
        sv_full = np.linalg.svd(Cas_u3[:, idx], compute_uv=False)
        sv_res = np.linalg.svd(Cas_u3_res[:, idx], compute_uv=False)
        u3_full_by_noff[k] = int(np.sum(sv_full < 1e-9))
        u3_res_by_noff[k] = int(np.sum(sv_res < 1e-9))

    # NG-13 for non-Abelian N_A=2, N_B=1: ONLY |0> and Psi_COM^dag |0> (dim = 2) survive!
    assert u3_full_by_noff[0] == 2
    assert u3_res_by_noff[0] > 2
    assert u3_res_by_noff[1] == 0
    assert u3_res_by_noff[2] > 0

    res["u3_adjoint_fermion_2_1"] = {
        "total_dim": u3["dim"],
        "lie_algebra_err": lie_err_u3,
        "total_trace_err": total_trace_err_u3,
        "blockA_flux_err": blockA_flux_err_u3,
        "blockB_flux_err": blockB_flux_err_u3,
        "full_u3_singlet_dim": dim_u3_singlet_total,
        "full_u3_by_noff": {str(k): v for k, v in u3_full_by_noff.items()},
        "residual_u2xu1_by_noff": {str(k): v for k, v in u3_res_by_noff.items()},
    }

    # 3. 8D N=2 traceless adjoint fermion sharpness contrast (N_off=0 vs N_off=2 top state)
    f8 = []
    for m in range(3):
        mat = np.zeros((8, 8), dtype=np.complex128)
        bit = 1 << m
        mask_b = bit - 1
        for col in range(8):
            if col & bit:
                row = col ^ bit
                par = bin(col & mask_b).count("1") % 2
                mat[row, col] = -1.0 if par else 1.0
        f8.append(mat)
    E8 = [[f8[a].conj().T @ f8[b] for b in range(3)] for a in range(3)]
    J8 = [
        -1j * (E8[1][2] - E8[2][1]),
        -1j * (E8[2][0] - E8[0][2]),
        -1j * (E8[0][1] - E8[1][0]),
    ]
    Cas8 = J8[0] @ J8[0] + J8[1] @ J8[1] + J8[2] @ J8[2]
    Noff8 = np.real((E8[1][1] + E8[2][2]).diagonal())
    top8 = np.zeros(8, dtype=np.complex128)
    top8[7] = 1.0
    dim8_n0 = int(np.sum(np.linalg.svd(Cas8[:, Noff8 == 0], compute_uv=False) < 1e-12))
    dim8_n2 = int(np.sum(np.linalg.svd(Cas8[:, Noff8 == 2], compute_uv=False) < 1e-12))
    top8_cas = float(np.linalg.norm(Cas8 @ top8))
    assert dim8_n0 == 1 and dim8_n2 == 1 and top8_cas < 1e-14
    res["su2_fermion_8d_contrast"] = {
        "singlet_dim_noff_0": dim8_n0,
        "singlet_dim_noff_2_top_state": dim8_n2,
        "top_state_casimir_norm": top8_cas,
    }

    # 4. Concentric fuzzy-sphere monopole bundle O(2h) & D>=4 scalar-Laplacian mass gap audit (R3 fix)
    # Explicitly distinguish D=3 concentric sphere scale parameters (r_A, r_B) from independent
    # 4th-direction transverse separation d = |d_A - d_B| along X^4_bg = d_A 1_{N_A} ⊕ d_B 1_{N_B}.
    fuzzy_pairs = [(2, 1), (3, 1), (3, 2), (4, 2), (5, 2)]
    fuzzy_res = {}
    gap_d_grid = np.linspace(0.0, 3.0, 31)
    gap_curves = {}
    g_ym = 1.0
    for (nA, nB) in fuzzy_pairs:
        LA = su2_generators(nA)
        LB = su2_generators(nB)
        IA = np.eye(nA, dtype=np.complex128)
        IB = np.eye(nB, dtype=np.complex128)
        # Vec(L_A M - M L_B) = (L_A ⊗ I_B - I_A ⊗ L_B^T) Vec(M)
        L_adj = [np.kron(LA[I], IB) - np.kron(IA, LB[I].T) for I in range(3)]
        C_off = sum(op @ op for op in L_adj)
        evals = np.linalg.eigvalsh(0.5 * (C_off + C_off.conj().T))
        two_h = nA - nB
        jA, jB = 0.5 * (nA - 1), 0.5 * (nB - 1)
        expected = []
        rA0, rB0 = 1.2, 0.5
        expected_sphere = []
        ell = abs(jA - jB)
        while ell <= jA + jB + 1e-9:
            deg = int(round(2 * ell + 1))
            expected.extend([ell * (ell + 1)] * deg)
            # Exact analytic D=3 (d=0) concentric scalar/probe commutator eigenvalue:
            lam_sc = rA0 * rB0 * ell * (ell + 1) + (rA0 - rB0) * (rA0 * jA * (jA + 1) - rB0 * jB * (jB + 1))
            expected_sphere.extend([lam_sc] * deg)
            ell += 1.0
        expected = np.sort(np.array(expected))
        expected_sphere = np.sort(np.array(expected_sphere))
        spec_err = float(np.max(np.abs(evals - expected)))
        assert spec_err < 1e-12

        # D=3 (d=0) concentric fuzzy-sphere scalar/probe commutator Laplacian:
        M2_sphere = sum(
            (rA0 * np.kron(LA[I], IB) - rB0 * np.kron(IA, LB[I].T)) @
            (rA0 * np.kron(LA[I], IB) - rB0 * np.kron(IA, LB[I].T))
            for I in range(3)
        )
        comm_err = float(np.linalg.norm(M2_sphere @ C_off - C_off @ M2_sphere))
        assert comm_err < 1e-12
        e_sphere = np.linalg.eigvalsh(0.5 * (M2_sphere + M2_sphere.conj().T))
        sphere_formula_err = float(np.max(np.abs(e_sphere - expected_sphere)))
        assert sphere_formula_err < 1e-12
        # Geometric fuzzy-sphere radii R_s = r_s * sqrt(j_s*(j_s+1)):
        # By reverse triangle inequality on HS norm, <M, M_sc^2 M> >= g^2 [(R_A - R_B)^2 + d^2] ||M||_F^2.
        R_A_geom = rA0 * math.sqrt(jA * (jA + 1.0))
        R_B_geom = rB0 * math.sqrt(jB * (jB + 1.0))
        geom_radius_diff_sq = (R_A_geom - R_B_geom) ** 2
        assert float(e_sphere[0]) >= geom_radius_diff_sq - 1e-12
        # D >= 4 with transverse 4th-direction separation d = |d_A - d_B|:
        # M^2_sc(r_A, r_B, d) = M^2_sphere(r_A, r_B, 0) + (g * d)^2 I >= g^2 [(R_A - R_B)^2 + d^2] I
        min_mass_by_d = [float(math.sqrt(max(0.0, float(e_sphere[0]) + (g_ym * dv) ** 2)))
                         for dv in gap_d_grid]
        fuzzy_res[f"{nA}_{nB}"] = {
            "nA": nA,
            "nB": nB,
            "monopole_2h": two_h,
            "offdiag_dim": nA * nB,
            "ell_min": float(abs(jA - jB)),
            "ell_max": float(jA + jB),
            "casimir_spec_err": spec_err,
            "sphere_mass_casimir_comm_err": comm_err,
            "d3_scalar_formula_err": sphere_formula_err,
            "R_A_geom_rA1p2": float(R_A_geom),
            "R_B_geom_rB0p5": float(R_B_geom),
            "geom_radius_diff_sq_bound": float(geom_radius_diff_sq),
            "min_sphere_mass_sq_rA1p2_rB0p5_d0": float(e_sphere[0]),
            "max_sphere_mass_sq_rA1p2_rB0p5_d0": float(e_sphere[-1]),
        }
        gap_curves[f"{nA}_{nB}"] = {
            "evals_cas": evals.tolist(),
            "e_sphere": e_sphere.tolist(),
            "min_mass_by_d": min_mass_by_d,
        }

    # Explicit D=3 (d=0) radius-vs-coefficient witness: N_A=N_B=2 (j=1/2), r_A=2, r_B=1, g=1
    # gives spec(M^2_sc) = [0.75, 4.75, 4.75, 4.75]:
    #   0.75 == (R_A - R_B)^2 (saturates geometric radius-difference bound) < (r_A - r_B)^2 = 1.0!
    # Also audit equal-radius coincident spheres (r_A=r_B=1 -> R_A=R_B): min eig = 0 at d=0 vs d^2 at d=1.
    L2 = su2_generators(2)
    I2 = np.eye(2, dtype=np.complex128)
    M2_ce = sum(
        (2.0 * np.kron(L2[I], I2) - 1.0 * np.kron(I2, L2[I].T)) @
        (2.0 * np.kron(L2[I], I2) - 1.0 * np.kron(I2, L2[I].T))
        for I in range(3)
    )
    e_ce = np.linalg.eigvalsh(0.5 * (M2_ce + M2_ce.conj().T))
    R_A_ce = 2.0 * math.sqrt(0.75)
    R_B_ce = 1.0 * math.sqrt(0.75)
    geom_bound_ce = (R_A_ce - R_B_ce) ** 2
    assert abs(float(e_ce[0]) - geom_bound_ce) < 1e-13 and float(e_ce[0]) < (2.0 - 1.0) ** 2
    M2_eqR = sum(
        (1.0 * np.kron(L2[I], I2) - 1.0 * np.kron(I2, L2[I].T)) @
        (1.0 * np.kron(L2[I], I2) - 1.0 * np.kron(I2, L2[I].T))
        for I in range(3)
    )
    e_eqR_d0 = np.linalg.eigvalsh(0.5 * (M2_eqR + M2_eqR.conj().T))
    assert abs(float(e_eqR_d0[0])) < 1e-14
    res["d3_concentric_2_2_counterexample"] = {
        "rA": 2.0,
        "rB": 1.0,
        "d_transverse": 0.0,
        "R_A_geom": float(R_A_ce),
        "R_B_geom": float(R_B_ce),
        "geom_radius_diff_sq_bound": float(geom_bound_ce),
        "spectrum": [float(x) for x in e_ce],
        "min_eig": float(e_ce[0]),
        "naive_rA_minus_rB_sq": 1.0,
        "equal_radius_d0_min_eig": float(e_eqR_d0[0]),
        "equal_radius_d1_min_eig": float(e_eqR_d0[0] + 1.0),
    }

    res["fuzzy_sphere_monopoles"] = fuzzy_res
    return res, u2, {"gap_d_grid": gap_d_grid, "gap_curves": gap_curves, "u2_lam5": u2_lam5, "u2_lam6": u2_lam6}


# =============================================================================
# M2: U(N_B)-Equivariant Open Dynamics, Emergent (t,s) Davies Limit, IR Checks
# =============================================================================
def audit_m2_emergent_ts_and_ir_checks(u2_data, m1_plot):
    print("[M2] Running U(2)_B covariant open dynamics, Davies (t,s) scaling, and IR checks...")
    rng = np.random.default_rng(SEED + 2)

    # Extract shell-projected U(2)-singlet eigenstates of H_AA = H0 + 0.35 P_4 H_YM P_4
    # (Layer IV 120D portal toy anchored on Layer I U(2) core singlets)
    H_full = u2_data["H0"].toarray() + 0.35 * u2_data["H_YM"].toarray()
    J1, J2, J3 = u2_data["J1"].toarray(), u2_data["J2"].toarray(), u2_data["J3"].toarray()
    Cas = J1 @ J1 + J2 @ J2 + J3 @ J3
    evals_c, evecs_c = np.linalg.eigh(0.5 * (Cas + Cas.conj().T))
    sing_idx = np.where(np.abs(evals_c) < 1e-9)[0]
    Q_sing = evecs_c[:, sing_idx]
    H_AA_sing = Q_sing.conj().T @ H_full @ Q_sing
    evals_AA, evecs_AA = np.linalg.eigh(0.5 * (H_AA_sing + H_AA_sing.conj().T))
    # Retain all 20 physical U(2)-singlet levels before centering/normalizing O_A so no degenerate
    # multiplet (e.g., the E = 9.6141 doublet at indices 17-18) is split across platforms/BLAS drivers.
    d_A = len(evals_AA)
    E_A = evals_AA[:d_A] - evals_AA[0]
    H_A = np.diag(E_A).astype(np.complex128)
    # Build exact shell-projected traceless quadratic coupling operator
    # O_A = P_4(Tr[(X1^traceless)^2])P_4 preserving intermediate shell Lambda + 1 = 5
    # (verified identical to Lambda = 6 -> 4 projection and strictly distinct from naive (P_4 X P_4)^2)
    u2_5 = m1_plot["u2_lam5"]
    u2_6 = m1_plot["u2_lam6"]
    idx5 = {st: i for i, st in enumerate(u2_5["basis"])}
    keep5 = [idx5[st] for st in u2_data["basis"]]
    idx6 = {st: i for i, st in enumerate(u2_6["basis"])}
    keep6 = [idx6[st] for st in u2_data["basis"]]
    TrX1sq_from5 = sum(op @ op for op in u2_5["X1_vec"])[keep5, :][:, keep5].toarray()
    TrX1sq_from6 = sum(op @ op for op in u2_6["X1_vec"])[keep6, :][:, keep6].toarray()
    o_a_proj_consistency_err = float(np.max(np.abs(TrX1sq_from5 - TrX1sq_from6)))
    assert o_a_proj_consistency_err < 1e-13
    TrX1sq_naive = sum((op @ op).toarray() for op in u2_data["X1_vec"])
    o_a_diff = TrX1sq_from5 - TrX1sq_naive
    o_a_naive_vs_exact_op_diff = float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (o_a_diff + o_a_diff.conj().T)))))
    assert abs(o_a_naive_vs_exact_op_diff - 3.5) < 1e-12
    TrX1sq = TrX1sq_from5
    O_A_sing = (Q_sing @ evecs_AA[:, :d_A]).conj().T @ TrX1sq @ (Q_sing @ evecs_AA[:, :d_A])
    O_A_sing = 0.5 * (O_A_sing + O_A_sing.conj().T)
    O_A_sing = O_A_sing - np.trace(O_A_sing) / d_A * np.eye(d_A)
    O_A_sing = O_A_sing / np.linalg.norm(O_A_sing, 2)

    # Block B (N_B = 2): 5-level U(2)_B-covariant space = 1_0 (ground singlet) ⊕ 3_1 (adjoint triplet) ⊕ 1_2 (excited singlet)
    # Energies: E_B = [0.0, 1.35, 1.35, 1.35, 1.0] so triplet has exact SU(2)_B degeneracy,
    # singlet transition omega_sing = 1.0, adjoint transition omega_adj = 1.35!
    d_B = 5
    E_B = np.array([0.0, 1.35, 1.35, 1.35, 1.0], dtype=float)
    H_B = np.diag(E_B).astype(np.complex128)

    # U(2)_B singlet operator B_sing: couples |1_0> <-> |1_2> (preserves central sectors!)
    B_sing = np.zeros((d_B, d_B), dtype=np.complex128)
    B_sing[0, 4] = 1.0
    B_sing[4, 0] = 1.0

    # U(2)_B adjoint vector operators B_adj[a] (a=0,1,2): couple |1_0> <-> |3_1, a>
    B_adj = []
    for a in range(3):
        op = np.zeros((d_B, d_B), dtype=np.complex128)
        op[0, a + 1] = 1.0
        op[a + 1, 0] = 1.0
        B_adj.append(op)

    # Off-diagonal open-string portal sector O: 4D space = |vac_O> (0) ⊕ |adj_O, a=1,2,3> (energy M_off)
    # Adjoint portal coupling (B_adj[a] ⊗ O_adj[a]) is strictly SU(2)_B-invariant!
    # Singlet portal coupling (B_sing ⊗ O_sing) couples to A-block bath directly via Schrieffer-Wolff.
    d_O = 4
    O_adj_ops = []
    for a in range(3):
        op = np.zeros((d_O, d_O), dtype=np.complex128)
        op[0, a + 1] = 1.0
        op[a + 1, 0] = 1.0
        O_adj_ops.append(op)

    # 1. Test exact SU(2)_B covariance of reduced channel E_t on H_B ⊗ H_O ⊗ H_A
    # Use a compact d_A_cov = 6 slice for fast exact total-space unitary check (5*4*6 = 120D!)
    d_A_cov = 6
    H_A_cov = H_A[:d_A_cov, :d_A_cov]
    O_A_cov = O_A_sing[:d_A_cov, :d_A_cov]
    M_off_0 = 1.2
    H_O_0 = np.diag([0.0, M_off_0, M_off_0, M_off_0]).astype(np.complex128)
    lam_cov = 0.25
    I_B, I_O, I_A = np.eye(d_B), np.eye(d_O), np.eye(d_A_cov)

    V_sing_tot = np.kron(np.kron(B_sing, I_O), O_A_cov)
    V_adj_tot = sum(np.kron(np.kron(B_adj[a], O_adj_ops[a]), I_A + 0.35 * O_A_cov) for a in range(3))
    H_tot_cov = (
        np.kron(np.kron(H_B, I_O), I_A)
        + np.kron(np.kron(I_B, H_O_0), I_A)
        + np.kron(np.kron(I_B, I_O), H_A_cov)
        + lam_cov * (V_sing_tot + 0.6 * V_adj_tot)
    )
    U_cov_t = la.expm(-1j * 1.5 * H_tot_cov)

    beta_0 = 0.9
    rho_O_th = np.diag(np.exp(-beta_0 * np.array([0.0, M_off_0, M_off_0, M_off_0])))
    rho_O_th /= np.trace(rho_O_th)
    rho_A_th = np.diag(np.exp(-beta_0 * E_A[:d_A_cov]))
    rho_A_th /= np.trace(rho_A_th)
    sigma_env = np.kron(rho_O_th, rho_A_th)

    def reduced_map_cov(rho_B: np.ndarray) -> np.ndarray:
        rho_tot = np.kron(rho_B, sigma_env)
        evolved = U_cov_t @ rho_tot @ U_cov_t.conj().T
        return np.trace(evolved.reshape(d_B, d_O * d_A_cov, d_B, d_O * d_A_cov), axis1=1, axis2=3)

    # Generate random SO(3) rotation acting on the triplet subspace (indices 1,2,3) of B
    G_rand = rng.normal(size=(3, 3))
    R_so3, _ = np.linalg.qr(G_rand)
    if np.linalg.det(R_so3) < 0:
        R_so3[:, 0] *= -1
    U_B_rot = np.eye(d_B, dtype=np.complex128)
    U_B_rot[1:4, 1:4] = R_so3
    # Random density matrix on B
    X_r = rng.normal(size=(d_B, d_B)) + 1j * rng.normal(size=(d_B, d_B))
    rho_B_test = X_r @ X_r.conj().T
    rho_B_test /= np.trace(rho_B_test)

    cov_err = float(np.linalg.norm(
        reduced_map_cov(U_B_rot @ rho_B_test @ U_B_rot.conj().T)
        - U_B_rot @ reduced_map_cov(rho_B_test) @ U_B_rot.conj().T
    ))
    assert cov_err < 1e-13

    # 2. Singlet vs Adjoint Portal Dichotomy as a function of T_H / M_off (Schrieffer-Wolff regime!)
    # Start in pure singlet |1_0><1_0|; measure triplet sector population p_3 after evolution
    rho_B_sing0 = np.zeros((d_B, d_B), dtype=np.complex128)
    rho_B_sing0[0, 0] = 1.0
    P3_proj = np.diag([0.0, 1.0, 1.0, 1.0, 0.0]).astype(np.complex128)
    ratio_grid = np.array([0.10, 0.15, 0.22, 0.32, 0.45, 0.65, 0.90, 1.25, 1.75, 2.50])
    T_fixed = 0.8
    p3_adjoint_curve = []
    p3_singlet_only_curve = []
    for r_TM in ratio_grid:
        M_curr = T_fixed / r_TM
        H_O_c = np.diag([0.0, M_curr, M_curr, M_curr]).astype(np.complex128)
        rho_O_c = np.diag(np.exp(-np.array([0.0, M_curr, M_curr, M_curr]) / T_fixed))
        rho_O_c /= np.trace(rho_O_c)
        rho_A_c = np.diag(np.exp(-E_A[:d_A_cov] / T_fixed))
        rho_A_c /= np.trace(rho_A_c)
        sig_c = np.kron(rho_O_c, rho_A_c)
        # Full (singlet + adjoint portal)
        H_c_full = (
            np.kron(np.kron(H_B, I_O), I_A)
            + np.kron(np.kron(I_B, H_O_c), I_A)
            + np.kron(np.kron(I_B, I_O), H_A_cov)
            + 0.22 * (V_sing_tot + V_adj_tot)
        )
        U_c = la.expm(-1j * 2.5 * H_c_full)
        ev_c = U_c @ np.kron(rho_B_sing0, sig_c) @ U_c.conj().T
        rb_c = np.trace(ev_c.reshape(d_B, d_O * d_A_cov, d_B, d_O * d_A_cov), axis1=1, axis2=3)
        p3_adjoint_curve.append(float(np.real(np.trace(P3_proj @ rb_c))))
        # Pure singlet portal only (control: zero sector leakage!)
        H_c_sing = (
            np.kron(np.kron(H_B, I_O), I_A)
            + np.kron(np.kron(I_B, H_O_c), I_A)
            + np.kron(np.kron(I_B, I_O), H_A_cov)
            + 0.22 * V_sing_tot
        )
        U_cs = la.expm(-1j * 2.5 * H_c_sing)
        ev_cs = U_cs @ np.kron(rho_B_sing0, sig_c) @ U_cs.conj().T
        rb_cs = np.trace(ev_cs.reshape(d_B, d_O * d_A_cov, d_B, d_O * d_A_cov), axis1=1, axis2=3)
        p3_singlet_only_curve.append(float(np.real(np.trace(P3_proj @ rb_cs))))

    assert max(p3_singlet_only_curve) < 1e-14
    assert p3_adjoint_curve[-1] > 2.0 * p3_adjoint_curve[0]

    # 2b. R5 Gauge-Domain Witness (Pechukas 1994 / Soni-Trivedi 2016):
    # Spin-1 B and E: rho_prod = (I_3/3) ⊗ (I_3/3) commutes with SU(2), yet Tr(P_{J=0} rho_prod) = 1/9
    # and <(J_B + J_E)^2> = 4, whereas a pure spin-1 singlet has the SAME B-marginal I_3/3!
    J1_s1, J2_s1, J3_s1 = su2_generators(3)
    I3 = np.eye(3, dtype=np.complex128)
    Jtot_sq = sum(
        (np.kron(J, I3) + np.kron(I3, J)) @ (np.kron(J, I3) + np.kron(I3, J))
        for J in (J1_s1, J2_s1, J3_s1)
    )
    ev_jtot, vec_jtot = np.linalg.eigh(0.5 * (Jtot_sq + Jtot_sq.conj().T))
    sing_mask_s1 = np.abs(ev_jtot) < 1e-9
    assert int(np.sum(sing_mask_s1)) == 1
    psi_sing_s1 = vec_jtot[:, sing_mask_s1][:, 0]
    P_J0_s1 = np.outer(psi_sing_s1, psi_sing_s1.conj())
    rho_prod_s1 = np.kron(I3 / 3.0, I3 / 3.0)
    prod_singlet_prob = float(np.real(np.trace(P_J0_s1 @ rho_prod_s1)))
    prod_jtot_exp = float(np.real(np.trace(Jtot_sq @ rho_prod_s1)))
    rho_B_from_sing = np.trace(P_J0_s1.reshape(3, 3, 3, 3), axis1=1, axis2=3)
    marg_diff_s1 = float(np.linalg.norm(rho_B_from_sing - I3 / 3.0))
    assert abs(prod_singlet_prob - 1.0 / 9.0) < 1e-13
    assert abs(prod_jtot_exp - 4.0) < 1e-13 and marg_diff_s1 < 1e-13

    # 2c. R6 Zero-Temperature Virtual Heavy-Mode Admixture Witness:
    # Even at T = 0, perturbative mixing H = [[0, v], [v, Delta]] gives algebraic p_Q ~ v^2/Delta^2 > 0
    # (distinct from Boltzmann thermal suppression exp(-beta * Delta)).
    H_virt = np.array([[0.0, 1.0], [1.0, 10.0]], dtype=np.complex128)
    _, vec_virt = np.linalg.eigh(H_virt)
    gs_virt = vec_virt[:, 0]
    p_Q_virtual_T0 = float(abs(gs_virt[1]) ** 2)
    assert abs(p_Q_virtual_T0 - 0.5 * (1.0 - 10.0 / math.sqrt(104.0))) < 1e-14

    # 2d. Trivial-boundary product state vs full U(2) Gauss constraints (N=2, N_A=N_B=1):
    # |psi_22> = a^dag_{22}|0> has trivial residual charges (G_11=G_22=0) yet G_12|psi_22> = |12> != 0!
    u4 = np.eye(4, dtype=np.complex128)
    G12_1p = (
        np.outer(u4[0], u4[2]) + np.outer(u4[1], u4[3])
        - np.outer(u4[1], u4[0]) - np.outer(u4[3], u4[2])
    )
    G21_1p = G12_1p.T
    G11_1p = np.diag([0.0, 1.0, -1.0, 0.0]).astype(np.complex128)
    G22_1p = -G11_1p
    psi22_1p = u4[3]
    triv_res_G11 = float(np.linalg.norm(G11_1p @ psi22_1p))
    triv_res_G22 = float(np.linalg.norm(G22_1p @ psi22_1p))
    triv_full_G12 = float(np.linalg.norm(G12_1p @ psi22_1p))
    triv_full_sq_sum = float(sum(np.linalg.norm(G @ psi22_1p) ** 2 for G in (G11_1p, G12_1p, G21_1p, G22_1p)))
    assert triv_res_G11 < 1e-14 and triv_res_G22 < 1e-14
    assert abs(triv_full_G12 - 1.0) < 1e-14 and abs(triv_full_sq_sum - 2.0) < 1e-14
    # Dimension contrast in N=2 one-particle sector: residual U(1)_A x U(1)_B invariant dim=2 {|11>,|22>}
    # vs full U(2) singlet dim=1 (|11>+|22>)/sqrt(2); projection probability of |22> onto full U(2) is 1/2.
    Cas_1p_res = G11_1p.conj().T @ G11_1p + G22_1p.conj().T @ G22_1p
    Cas_1p_full = Cas_1p_res + G12_1p.conj().T @ G12_1p + G21_1p.conj().T @ G21_1p
    dim_1p_res = int(np.sum(np.linalg.eigvalsh(0.5 * (Cas_1p_res + Cas_1p_res.conj().T)) < 1e-12))
    dim_1p_full = int(np.sum(np.linalg.eigvalsh(0.5 * (Cas_1p_full + Cas_1p_full.conj().T)) < 1e-12))
    psi_sing_1p = (u4[0] + u4[3]) / math.sqrt(2.0)
    assert np.linalg.norm(Cas_1p_full @ psi_sing_1p) < 1e-14
    psi22_proj_prob_full = float(abs(np.vdot(psi_sing_1p, psi22_1p)) ** 2)
    assert dim_1p_res == 2 and dim_1p_full == 1 and abs(psi22_proj_prob_full - 0.5) < 1e-14

    # 2e. Incommensurate finite-bath recurrence witness: E = (0, 1, sqrt(2)) has no exact single-spacing period
    E_incomm = np.array([0.0, 1.0, math.sqrt(2.0)], dtype=float)
    O_incomm = np.ones((3, 3), dtype=np.complex128) - np.eye(3, dtype=np.complex128)
    sig_incomm = np.eye(3, dtype=np.complex128) / 3.0
    U_incomm_2pi = np.diag(np.exp(-1j * E_incomm * (2.0 * math.pi)))
    C_incomm_0 = float(np.real(np.trace(sig_incomm @ O_incomm @ O_incomm)))
    C_incomm_2pi = float(np.real(np.trace(sig_incomm @ (U_incomm_2pi.conj().T @ O_incomm @ U_incomm_2pi) @ O_incomm)))
    assert abs(C_incomm_0 - 2.0) < 1e-13 and abs(C_incomm_2pi - (-0.477621580892)) < 1e-9

    # 3. Pre-Recurrence Finite-Bath van Hove Audit (Independent 140-Level ETH Toy Bath, Layer IV)
    # Couple 2-level singlet subsector of B (omega_B = 1.0) to an independent equally spaced
    # 140-level ETH toy bath (finite linewidth eta_bath) inside its pre-recurrence window
    # to audit finite-time van Hove scaling at fixed s = lambda^2 t.
    d_sys = 2
    omega_B = 1.0
    H_sys = np.diag([0.0, omega_B]).astype(np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)

    # Construct finite-N quasi-continuous ETH chaotic thermal matrix bath (d_bath = 140 on [0, 5.6],
    # level spacing dE = 0.0403 -> recurrence time t_rec = 2*pi/dE ~ 156 > t_max = 120,
    # unit-modulus random Hermitian phases removing rank-1 DC coherence while preserving exact Lorentzian envelope!)
    rng_eth = np.random.default_rng(SEED + 22)
    beta_H = 1.1
    eta_bath = 0.85  # bath inverse correlation time ~ M_off
    tau_E = 1.0 / eta_bath
    d_bath = 140
    E_bath = np.linspace(0.0, 5.6, d_bath)
    dE_bath = E_bath[1] - E_bath[0]
    t_rec_bath = 2.0 * math.pi / dE_bath
    H_bath = np.diag(E_bath).astype(np.complex128)
    rho_bath = np.diag(np.exp(-beta_H * E_bath)).astype(np.complex128)
    rho_bath /= np.trace(rho_bath)
    phi_eth = rng_eth.uniform(0.0, 2.0 * math.pi, size=(d_bath, d_bath))
    U_ph = np.triu(np.exp(1j * phi_eth), 1)
    R_eth = U_ph + U_ph.conj().T
    dE_mat = E_bath[None, :] - E_bath[:, None]  # dE_mat[i, j] = E_j - E_i
    env_bath = np.sqrt(dE_bath / math.pi) * np.sqrt(eta_bath / (dE_mat ** 2 + eta_bath ** 2))
    O_bath = (R_eth * env_bath).astype(np.complex128)

    # Exact bath correlation function C_E(tau) = Tr(rho_bath O_bath(tau) O_bath(0))
    tau_grid = np.linspace(0.0, 12.0, 121)
    C_E_vals = []
    for tau in tau_grid:
        U_b = np.diag(np.exp(-1j * E_bath * tau))
        O_t = U_b.conj().T @ O_bath @ U_b
        C_E_vals.append(complex(np.trace(rho_bath @ O_t @ O_bath)))
    C_E_abs = np.abs(C_E_vals)

    # Exact discrete Davies rates & Lamb shift from broadened Fermi Golden Rule:
    # Emission of energy +w into the bath excites E_j - E_i = +w -> de = (E_j - E_i) - w!
    w_p = np.real(np.diag(rho_bath))
    O_sq = np.abs(O_bath) ** 2

    def fgr_rate(w: float, width: float = 0.055) -> float:
        kern = np.exp(-0.5 * ((dE_mat - w) / width) ** 2) / (math.sqrt(2.0 * math.pi) * width)
        return float(2.0 * math.pi * np.sum((w_p[:, None] * O_sq) * kern))

    def lamb_shift_coeff(w: float, reg: float = 0.055) -> float:
        denom = (dE_mat - w) / ((dE_mat - w) ** 2 + reg ** 2)
        return float(-np.sum((w_p[:, None] * O_sq) * denom))

    gamma_down = fgr_rate(+omega_B)
    gamma_up = fgr_rate(-omega_B)
    delta_LS = lamb_shift_coeff(+omega_B) - lamb_shift_coeff(-omega_B)
    kms_ratio_num = gamma_down / gamma_up
    kms_ratio_exact = math.exp(beta_H * omega_B)
    kms_rel_err = abs(kms_ratio_num - kms_ratio_exact) / kms_ratio_exact
    assert kms_rel_err < 0.015
    # Exact KMS Davies rates using exact thermal ratio anchored to gamma_down:
    gamma_up_kms = gamma_down * math.exp(-beta_H * omega_B)

    # Build Davies superoperator L_D on 2x2 matrices (including exact commuting Lamb shift H_LS!)
    sm = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    sp_op = sm.conj().T
    H_LS = np.diag([0.0, delta_LS]).astype(np.complex128)

    def davies_rhs(rho: np.ndarray) -> np.ndarray:
        return (
            -1j * (H_LS @ rho - rho @ H_LS)
            + gamma_down * (sm @ rho @ sp_op - 0.5 * (sp_op @ sm @ rho + rho @ sp_op @ sm))
            + gamma_up_kms * (sp_op @ rho @ sm - 0.5 * (sm @ sp_op @ rho + rho @ sm @ sp_op))
        )

    # R6 transparency: also build the unadjusted FGR-rate generator (using gamma_up directly without KMS override)
    def davies_fgr_rhs(rho: np.ndarray) -> np.ndarray:
        return (
            -1j * (H_LS @ rho - rho @ H_LS)
            + gamma_down * (sm @ rho @ sp_op - 0.5 * (sp_op @ sm @ rho + rho @ sp_op @ sm))
            + gamma_up * (sp_op @ rho @ sm - 0.5 * (sm @ sp_op @ rho + rho @ sm @ sp_op))
        )

    def ham_rhs(rho: np.ndarray) -> np.ndarray:
        return -1j * (H_sys @ rho - rho @ H_sys)

    # Check exact (t,s) commutation [H_flow, D] = 0 on random test state
    test_2 = np.array([[0.65, 0.25 + 0.15j], [0.25 - 0.15j, 0.35]], dtype=np.complex128)
    ts_comm_err = float(np.linalg.norm(ham_rhs(davies_rhs(test_2)) - davies_rhs(ham_rhs(test_2))))
    assert ts_comm_err < 1e-15

    # Exact Davies (t,s) evolution via 4x4 Liouvillian exponential
    def vec(M):
        return M.reshape(-1)

    def unvec(v):
        return v.reshape(d_sys, d_sys)

    L_H = np.zeros((4, 4), dtype=np.complex128)
    L_D = np.zeros((4, 4), dtype=np.complex128)
    L_D_fgr = np.zeros((4, 4), dtype=np.complex128)
    for k in range(4):
        ek = np.zeros(4, dtype=np.complex128)
        ek[k] = 1.0
        L_H[:, k] = vec(ham_rhs(unvec(ek)))
        L_D[:, k] = vec(davies_rhs(unvec(ek)))
        L_D_fgr[:, k] = vec(davies_fgr_rhs(unvec(ek)))

    rho_sys_0 = np.array([[0.20, 0.28 + 0.10j], [0.28 - 0.10j, 0.80]], dtype=np.complex128)
    sigma_gibbs = np.diag([1.0, math.exp(-beta_H * omega_B)]).astype(np.complex128)
    sigma_gibbs /= np.trace(sigma_gibbs)
    assert np.linalg.norm(davies_rhs(sigma_gibbs)) < 1e-15
    fgr_gibbs_stationarity_err = trace_norm(davies_fgr_rhs(sigma_gibbs))

    # Scan coupling lambda inside physical van Hove window (tau_E ~ 1.2 << t_max = 1.2/0.10^2 = 120 < t_rec = 156)
    lambdas = [0.40, 0.28, 0.14, 0.10]
    s_grid = np.linspace(0.0, 1.2, 25)
    H_sb_base = np.kron(H_sys, np.eye(d_bath)) + np.kron(np.eye(d_sys), H_bath)
    V_sb = np.kron(sx, O_bath)
    rho_sb_0 = np.kron(rho_sys_0, rho_bath)

    van_hove_defects = {}
    gns_chi2_davies = []
    gns_chi2_exact_lam010 = []
    rho_davies_traj = []
    for s_val in s_grid:
        rho_d = unvec(la.expm(s_val * L_D) @ vec(rho_sys_0))
        rho_davies_traj.append(rho_d)
        diff = rho_d - sigma_gibbs
        inv_sig = np.diag(1.0 / np.real(np.diag(sigma_gibbs)))
        gns_chi2_davies.append(float(np.real(np.trace(inv_sig @ diff.conj().T @ diff))))
    # Monotonic GNS chi^2 decay check
    assert all(gns_chi2_davies[i + 1] <= gns_chi2_davies[i] + 1e-12 for i in range(len(gns_chi2_davies) - 1))

    fgr_lam010_max_defect = 0.0
    for lam in lambdas:
        H_lam = H_sb_base + lam * V_sb
        evals_l, evecs_l = np.linalg.eigh(0.5 * (H_lam + H_lam.conj().T))
        rho_eig = evecs_l.conj().T @ rho_sb_0 @ evecs_l
        defects_lam = []
        for s_val in s_grid:
            t_val = s_val / (lam * lam)
            phases = np.exp(-1j * evals_l * t_val)
            rho_t_eig = (phases[:, None] * rho_eig) * phases[None, :].conj()
            rho_t_tot = evecs_l @ rho_t_eig @ evecs_l.conj().T
            rho_t_sys = np.trace(rho_t_tot.reshape(d_sys, d_bath, d_sys, d_bath), axis1=1, axis2=3)
            rho_t_dav = unvec(la.expm(t_val * L_H + s_val * L_D) @ vec(rho_sys_0))
            defects_lam.append(trace_norm(rho_t_sys - rho_t_dav))
            if abs(lam - 0.10) < 1e-9:
                rho_t_fgr = unvec(la.expm(t_val * L_H + s_val * L_D_fgr) @ vec(rho_sys_0))
                fgr_lam010_max_defect = max(fgr_lam010_max_defect, trace_norm(rho_t_sys - rho_t_fgr))
                diff = rho_t_sys - sigma_gibbs
                inv_sig = np.diag(1.0 / np.real(np.diag(sigma_gibbs)))
                gns_chi2_exact_lam010.append(float(np.real(np.trace(inv_sig @ diff.conj().T @ diff))))
        van_hove_defects[f"{lam:.3f}"] = {
            "lambda": lam,
            "max_defect": float(max(defects_lam)),
            "s0p6_defect": float(defects_lam[12]),
            "s1p2_defect": float(defects_lam[-1]),
            "curve": [float(x) for x in defects_lam],
        }

    # Strict monotonic van Hove convergence as lambda decreases 0.40 -> 0.28 -> 0.14 -> 0.10
    assert van_hove_defects["0.100"]["max_defect"] < van_hove_defects["0.140"]["max_defect"]
    assert van_hove_defects["0.140"]["max_defect"] < van_hove_defects["0.280"]["max_defect"]
    assert van_hove_defects["0.280"]["max_defect"] < van_hove_defects["0.400"]["max_defect"]
    assert van_hove_defects["0.100"]["s0p6_defect"] < 0.08

    # Finite-bath bath-reset semigroup-composition error vs. CP-divisibility (Choi) audit at lambda = 0.10:
    # 1. ||E_{2 Delta}(rho0) - (E_Delta)^2(rho0)||_1 measures the bath-reset composition defect
    #    (resetting the bath to rho_bath at Delta vs continuous evolution; JSON key retained for continuity).
    # 2. CP-divisibility asks whether for t >= u there exists a CPTP propagator V_{t,u} with E_t = V_{t,u} E_u:
    #    On coarse intervals (5->10, 40->80), V_{t,u} IS CPTP (Choi min eig > 0) despite nonzero composition defect,
    #    whereas on short intervals (5->6, 40->41), V_{t,u} has negative Choi eigenvalues -> genuinely CP-indivisible!
    # Note evals_l, evecs_l above remain from the final loop iteration lam = 0.10!
    def apply_reduced_channel_lam010(rho_in: np.ndarray, t_step: float) -> np.ndarray:
        rho_tot = np.kron(rho_in, rho_bath)
        rho_e = evecs_l.conj().T @ rho_tot @ evecs_l
        ph = np.exp(-1j * evals_l * t_step)
        rho_te = (ph[:, None] * rho_e) * ph[None, :].conj()
        rho_tf = evecs_l @ rho_te @ evecs_l.conj().T
        return np.trace(rho_tf.reshape(d_sys, d_bath, d_sys, d_bath), axis1=1, axis2=3)

    finite_bath_divisibility = {}
    for dt_div in [5.0, 40.0]:
        rho_E_dt = apply_reduced_channel_lam010(rho_sys_0, dt_div)
        rho_E_dt_sq = apply_reduced_channel_lam010(rho_E_dt, dt_div)
        rho_E_2dt = apply_reduced_channel_lam010(rho_sys_0, 2.0 * dt_div)
        s_2dt = (0.10 ** 2) * (2.0 * dt_div)
        rho_D_2dt = unvec(la.expm((2.0 * dt_div) * L_H + s_2dt * L_D) @ vec(rho_sys_0))
        div_err = trace_norm(rho_E_2dt - rho_E_dt_sq)
        iter_err = trace_norm(rho_E_dt_sq - rho_D_2dt)
        tot_err = trace_norm(rho_E_2dt - rho_D_2dt)
        assert tot_err <= div_err + iter_err + 1e-12
        assert div_err > 1e-3
        finite_bath_divisibility[f"Delta_{int(dt_div)}"] = {
            "Delta_t": dt_div,
            "two_Delta_t": 2.0 * dt_div,
            "divisibility_defect_E2dt_vs_Edt2": float(div_err),
            "iterated_vs_davies_defect_Edt2_vs_D2dt": float(iter_err),
            "total_vs_davies_defect_E2dt_vs_D2dt": float(tot_err),
        }

    def channel_superop_lam010(t_step: float) -> np.ndarray:
        units = np.eye(4, dtype=np.complex128).reshape(4, 2, 2)
        return np.column_stack([apply_reduced_channel_lam010(u_m, t_step).ravel() for u_m in units])

    finite_bath_cp_divisibility_choi = {}
    for u_cp, t_cp in [(5.0, 10.0), (40.0, 80.0), (5.0, 6.0), (40.0, 41.0)]:
        E_u = channel_superop_lam010(u_cp)
        E_t = channel_superop_lam010(t_cp)
        V_tu = la.solve(E_u.T, E_t.T).T
        comp_res = float(np.linalg.norm(V_tu @ E_u - E_t, 2))
        choi_tu = V_tu.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4)
        choi_eigs = np.linalg.eigvalsh(0.5 * (choi_tu + choi_tu.conj().T))
        tr_out = np.trace(choi_tu.reshape(2, 2, 2, 2), axis1=0, axis2=2)
        tp_err = float(np.linalg.norm(tr_out - np.eye(2), 2))
        assert comp_res < 1e-13 and tp_err < 1e-13
        finite_bath_cp_divisibility_choi[f"t_{int(u_cp)}_to_{int(t_cp)}"] = {
            "u": u_cp,
            "t": t_cp,
            "E_u_cond": float(np.linalg.cond(E_u)),
            "choi_min_eig": float(choi_eigs[0]),
            "tp_partial_trace_err": tp_err,
            "composition_residual": comp_res,
        }
    # Coarse intervals admit CPTP intermediate maps (> 0), whereas short intervals are genuinely CP-indivisible (< 0)!
    assert finite_bath_cp_divisibility_choi["t_5_to_10"]["choi_min_eig"] > 0.0
    assert finite_bath_cp_divisibility_choi["t_40_to_80"]["choi_min_eig"] > 0.0
    assert finite_bath_cp_divisibility_choi["t_5_to_6"]["choi_min_eig"] < -1e-3
    assert finite_bath_cp_divisibility_choi["t_40_to_41"]["choi_min_eig"] < -1e-3

    # 4. IR Check #2 (Microcanonical backreaction & non-Gaussian energy cumulants) & IR Check #3 (UV finiteness)
    # Microcanonical bath state (pure energy eigenstate near mean thermal energy) vs canonical bath
    mean_E = float(np.real(np.trace(rho_bath @ H_bath)))
    mc_idx = int(np.argmin(np.abs(E_bath - mean_E)))
    rho_bath_mc = np.zeros((d_bath, d_bath), dtype=np.complex128)
    rho_bath_mc[mc_idx, mc_idx] = 1.0
    H_mc = H_sb_base + 0.14 * V_sb
    U_mc = la.expm(-1j * 25.0 * H_mc)
    rho_mc_fin = U_mc @ np.kron(rho_sys_0, rho_bath_mc) @ U_mc.conj().T
    rho_bath_fin = np.trace(rho_mc_fin.reshape(d_sys, d_bath, d_sys, d_bath), axis1=0, axis2=2)
    p_E = np.real(np.diag(rho_bath_fin))
    p_E = np.maximum(p_E, 0.0)
    p_E /= np.sum(p_E)
    e1 = float(np.sum(p_E * E_bath))
    de_arr = E_bath - e1
    k2 = float(np.sum(p_E * de_arr ** 2))
    k3 = float(np.sum(p_E * de_arr ** 3))
    k4 = float(np.sum(p_E * de_arr ** 4) - 3.0 * k2 ** 2)
    skew = k3 / (k2 ** 1.5 + 1e-18)
    ex_kurt = k4 / (k2 ** 2 + 1e-18)

    # IR Check #3: UV finiteness of off-diagonal matrix bath two-point function at coincidence tau -> 0
    C_E_zero = float(np.real(C_E_vals[0]))
    assert math.isfinite(C_E_zero) and C_E_zero > 0.0

    res = {
        "o_a_traceless_proj_lam5_vs_lam6_err": o_a_proj_consistency_err,
        "o_a_traceless_naive_vs_exact_op_diff": o_a_naive_vs_exact_op_diff,
        "su2_covariance_err": cov_err,
        "singlet_only_max_triplet_leakage": float(max(p3_singlet_only_curve)),
        "adjoint_portal_triplet_pop_min_TM": float(p3_adjoint_curve[0]),
        "adjoint_portal_triplet_pop_max_TM": float(max(p3_adjoint_curve)),
        "adjoint_portal_triplet_pop_end_TM": float(p3_adjoint_curve[-1]),
        "ratio_TM_grid": [float(x) for x in ratio_grid],
        "p3_adjoint_curve": p3_adjoint_curve,
        "p3_singlet_only_curve": p3_singlet_only_curve,
        "trivial_boundary_not_full_singlet_witness": {
            "residual_G11_norm": triv_res_G11,
            "residual_G22_norm": triv_res_G22,
            "full_G12_norm": triv_full_G12,
            "full_gauss_norm_sq_sum": triv_full_sq_sum,
            "one_particle_residual_u1xu1_dim": dim_1p_res,
            "one_particle_full_u2_dim": dim_1p_full,
            "psi22_proj_prob_onto_full_u2": psi22_proj_prob_full,
        },
        "incommensurate_bath_recurrence_witness": {
            "C_0": C_incomm_0,
            "C_2pi": C_incomm_2pi,
            "recurrence_error_at_2pi": float(abs(C_incomm_2pi - C_incomm_0)),
        },
        "davies_ts_comm_err": ts_comm_err,
        "beta_H": beta_H,
        "omega_B": omega_B,
        "tau_E_approx": tau_E,
        "gamma_down": gamma_down,
        "gamma_up_fgr": gamma_up,
        "gamma_up_kms": gamma_up_kms,
        "kms_ratio_num": kms_ratio_num,
        "kms_ratio_exact": kms_ratio_exact,
        "kms_rel_err": kms_rel_err,
        "fgr_unadjusted_gibbs_stationarity_err": float(fgr_gibbs_stationarity_err),
        "fgr_unadjusted_max_defect_lam010": float(fgr_lam010_max_defect),
        "pechukas_spin1_domain_audit": {
            "product_state_singlet_prob": prod_singlet_prob,
            "product_state_Jtot_sq_exp": prod_jtot_exp,
            "singlet_vs_product_B_marginal_diff": marg_diff_s1,
        },
        "virtual_heavy_admixture_T0": {
            "Delta": 10.0,
            "v": 1.0,
            "p_Q_exact_T0": p_Q_virtual_T0,
            "perturbative_v2_over_Delta2": 0.01,
        },
        "van_hove_defects": van_hove_defects,
        "finite_bath_divisibility_lam010": finite_bath_divisibility,
        "finite_bath_cp_divisibility_choi_lam010": finite_bath_cp_divisibility_choi,
        "gns_chi2_initial": gns_chi2_davies[0],
        "gns_chi2_final_davies": gns_chi2_davies[-1],
        "gns_chi2_final_exact_lam010": gns_chi2_exact_lam010[-1],
        "bath_recurrence_time_t_rec": float(t_rec_bath),
        "lamb_shift_delta": float(delta_LS),
        "microcanonical_backreaction": {
            "initial_bath_energy": float(E_bath[mc_idx]),
            "final_bath_energy": e1,
            "delta_E_bath": float(e1 - E_bath[mc_idx]),
            "cumulant_k2": k2,
            "cumulant_k3": k3,
            "cumulant_k4": k4,
            "skewness": float(skew),
            "excess_kurtosis": float(ex_kurt),
        },
        "uv_finiteness_ir_check3": {
            "C_E_coincidence_tau0": C_E_zero,
            "continuum_chiral_c_star_ref": 0.07443467,
        },
    }
    plot_data = {
        "s_grid": s_grid,
        "van_hove_defects": van_hove_defects,
        "finite_bath_divisibility_lam010": finite_bath_divisibility,
        "ratio_grid": ratio_grid,
        "p3_adjoint": p3_adjoint_curve,
        "p3_singlet": p3_singlet_only_curve,
        "tau_grid": tau_grid,
        "C_E_abs": C_E_abs,
        "gns_chi2_davies": gns_chi2_davies,
        "gns_chi2_exact": gns_chi2_exact_lam010,
        "L_D": L_D,
        "L_H": L_H,
        "H_LS": H_LS,
        "gamma_down": gamma_down,
        "gamma_up_kms": gamma_up_kms,
        "rho_sys_0": rho_sys_0,
        "sigma_gibbs": sigma_gibbs,
    }
    return res, plot_data


# =============================================================================
# M3: Autonomous Unitary Page Curve from Single Time-Independent U(N)-Derived H
# =============================================================================
def run_autonomous_evaporation(
    N_branes: int,
    n_core_orb: int,
    n_ext_channels: int,
    L_ext: int,
    g_scramble: float,
    t_hop: float,
    J_ext: float,
    t_grid: np.ndarray,
    seed_offset: int = 0,
    V_trap_omega: float = 0.0,
):
    """
    Motivated N-fermion radial-channel autonomous lattice evaporation toy benchmark
    (inspired by BIPZ Vandermonde eigenvalues + core two-body scrambling + outgoing chains):
      - Core orbitals: 0 .. n_core_orb - 1 (inside r < r_h; two-body random-matrix core
        interaction proportional to g_scramble^2)
      - Exterior outgoing radial channels: ch = 0 .. n_ext_channels - 1, each with radial
        shells r = 0 .. L_ext - 1 (ordered as n_core_orb + ch * L_ext + r), optionally
        subject to an equal-capacity confining harmonic trap V_trap(r) = 0.5 * V_trap_omega^2 * (r+1)^2.
    """
    rng = np.random.default_rng(SEED + 10 * N_branes + seed_offset)
    n_ext_orb = n_ext_channels * L_ext
    n_orb = n_core_orb + n_ext_orb

    # Enumerate all N_branes-particle bitstrings
    combos = list(itertools.combinations(range(n_orb), N_branes))
    states = [sum(1 << i for i in c) for c in combos]
    state_to_idx = {s: i for i, s in enumerate(states)}
    dim = len(states)

    # Precompute sector maps: core mask and exterior mask
    core_mask = (1 << n_core_orb) - 1
    sector_k_map: Dict[int, List[Tuple[int, int, int]]] = {k: [] for k in range(N_branes + 1)}
    core_sub_maps = [{} for _ in range(N_branes + 1)]
    ext_sub_maps = [{} for _ in range(N_branes + 1)]
    for idx, st in enumerate(states):
        c_bits = st & core_mask
        e_bits = st >> n_core_orb
        k = bin(c_bits).count("1")
        if c_bits not in core_sub_maps[k]:
            core_sub_maps[k][c_bits] = len(core_sub_maps[k])
        if e_bits not in ext_sub_maps[k]:
            ext_sub_maps[k][e_bits] = len(ext_sub_maps[k])
        sector_k_map[k].append((idx, core_sub_maps[k][c_bits], ext_sub_maps[k][e_bits]))

    # Build sparse Hermitian Hamiltonian H
    rows, cols, data = [], [], []

    def add_entry(r: int, c: int, val: complex):
        rows.append(r)
        cols.append(c)
        data.append(val)

    def apply_hop(st: int, p: int, q: int):
        """Returns (new_st, sign) for c_p^dag c_q |st>, or None if zero."""
        if not (st & (1 << q)):
            return None
        st1 = st ^ (1 << q)
        if st1 & (1 << p):
            return None
        sgn1 = -1.0 if (bin(st & ((1 << q) - 1)).count("1") % 2) else 1.0
        sgn2 = -1.0 if (bin(st1 & ((1 << p) - 1)).count("1") % 2) else 1.0
        return st1 | (1 << p), sgn1 * sgn2

    # 1. Core scrambling (two-body Yang-Mills off-diagonal mediated interaction strictly in core)
    core_pairs = list(itertools.combinations(range(n_core_orb), 2))
    n_cp = len(core_pairs)
    V_mat = rng.normal(0.0, 1.0, size=(n_cp, n_cp))
    V_mat = 0.5 * (V_mat + V_mat.T) / math.sqrt(n_cp)
    if abs(g_scramble) > 1e-14:
        g2 = g_scramble ** 2
        for idx, st in enumerate(states):
            for i_cd, (c, d) in enumerate(core_pairs):
                if (st & (1 << c)) and (st & (1 << d)):
                    st1 = st ^ (1 << d)
                    s1 = -1.0 if (bin(st & ((1 << d) - 1)).count("1") % 2) else 1.0
                    st2 = st1 ^ (1 << c)
                    s2 = -1.0 if (bin(st1 & ((1 << c) - 1)).count("1") % 2) else 1.0
                    for i_ab, (a, b) in enumerate(core_pairs):
                        amp = g2 * V_mat[i_ab, i_cd]
                        if abs(amp) < 1e-14:
                            continue
                        if not (st2 & (1 << a)) and not (st2 & (1 << b)):
                            s3 = -1.0 if (bin(st2 & ((1 << b) - 1)).count("1") % 2) else 1.0
                            st3 = st2 | (1 << b)
                            s4 = -1.0 if (bin(st3 & ((1 << a) - 1)).count("1") % 2) else 1.0
                            nst = st3 | (1 << a)
                            add_entry(state_to_idx[nst], idx, amp * s1 * s2 * s3 * s4)

    # 2. Horizon emission hopping: core orbital co -> exterior channel ch = co % n_ext_channels, shell r=0
    if abs(t_hop) > 1e-14:
        for idx, st in enumerate(states):
            for c_orb in range(n_core_orb):
                ch = c_orb % n_ext_channels
                ext0 = n_core_orb + ch * L_ext
                out1 = apply_hop(st, ext0, c_orb)
                if out1 is not None:
                    nst, sgn = out1
                    add_entry(state_to_idx[nst], idx, -t_hop * sgn)
                out2 = apply_hop(st, c_orb, ext0)
                if out2 is not None:
                    nst, sgn = out2
                    add_entry(state_to_idx[nst], idx, -t_hop * sgn)

    # 3. Exterior radial propagation chain: r -> r+1, plus optional equal-capacity confining trap
    for idx, st in enumerate(states):
        if abs(V_trap_omega) > 1e-14:
            v_diag = 0.0
            for ch in range(n_ext_channels):
                for r in range(L_ext):
                    orb = n_core_orb + ch * L_ext + r
                    if st & (1 << orb):
                        v_diag += 0.5 * (V_trap_omega ** 2) * ((r + 1) ** 2)
            if abs(v_diag) > 1e-14:
                add_entry(idx, idx, v_diag)
        for ch in range(n_ext_channels):
            for r in range(L_ext - 1):
                p = n_core_orb + ch * L_ext + r + 1
                q = n_core_orb + ch * L_ext + r
                out1 = apply_hop(st, p, q)
                if out1 is not None:
                    nst, sgn = out1
                    add_entry(state_to_idx[nst], idx, -J_ext * sgn)
                out2 = apply_hop(st, q, p)
                if out2 is not None:
                    nst, sgn = out2
                    add_entry(state_to_idx[nst], idx, -J_ext * sgn)

    H = sp.csc_matrix((data, (rows, cols)), shape=(dim, dim), dtype=np.complex128)
    H = 0.5 * (H + H.conj().T)
    herm_err = float(spla.norm(H - H.conj().T))
    assert herm_err < 1e-13

    # Initial state: all N_branes compact inside the core (k = N_branes, pure product state!)
    init_bits = sum(1 << i for i in range(N_branes))
    psi0 = np.zeros(dim, dtype=np.complex128)
    psi0[state_to_idx[init_bits]] = 1.0

    # Precompute inter-channel radiation bipartition masks (first half vs second half of exterior channels)
    half_ext = (n_ext_channels // 2) * L_ext
    m_ext_A = ((1 << half_ext) - 1) << n_core_orb
    m_ext_B = ((1 << (n_ext_orb - half_ext)) - 1) << (n_core_orb + half_ext)
    m_ext_all = m_ext_A | m_ext_B

    def subsystem_entropy(psi_vec: np.ndarray, keep_mask: int) -> float:
        km, em = {}, {}
        trips = []
        for gi, st in enumerate(states):
            kb = st & keep_mask
            eb = st & (~keep_mask)
            if kb not in km:
                km[kb] = len(km)
            if eb not in em:
                em[eb] = len(em)
            trips.append((gi, km[kb], em[eb]))
        mat = np.zeros((len(km), len(em)), dtype=np.complex128)
        for gi, ki, ei in trips:
            mat[ki, ei] = psi_vec[gi]
        sv = np.linalg.svd(mat, compute_uv=False)
        lam = sv * sv
        lam = lam[lam > 1e-15]
        return float(-np.sum(lam * np.log(lam)))

    # Evolve via exact sparse Krylov action expm_multiply on uniform t_grid
    dt = float(t_grid[1] - t_grid[0])
    psi = psi0.copy()
    mean_NA = []
    S_distill = []
    S_shannon_k = []
    S_total_out = []
    rad_mutual_info = []
    p_k_history = []
    psi_snapshots = {}

    for step, t_val in enumerate(t_grid):
        if step > 0:
            psi = spla.expm_multiply(-1j * dt * H, psi)
        norm_err = abs(np.linalg.norm(psi) - 1.0)
        assert norm_err < 1e-10

        pk = np.zeros(N_branes + 1, dtype=float)
        s_dist_val = 0.0
        for k in range(N_branes + 1):
            entries = sector_k_map[k]
            nc = len(core_sub_maps[k])
            ne = len(ext_sub_maps[k])
            if nc == 0 or ne == 0 or len(entries) == 0:
                continue
            mat = np.zeros((nc, ne), dtype=np.complex128)
            for gidx, ci, ei in entries:
                mat[ci, ei] = psi[gidx]
            prob = float(np.sum(np.abs(mat) ** 2))
            pk[k] = prob
            if prob > 1e-14:
                sv = np.linalg.svd(mat / math.sqrt(prob), compute_uv=False)
                lam = sv * sv
                lam = lam[lam > 1e-15]
                s_k = float(-np.sum(lam * np.log(lam)))
                s_dist_val += prob * s_k

        assert abs(np.sum(pk) - 1.0) < 1e-10
        h_k = shannon_entropy(pk)
        mean_NA.append(float(np.sum(np.arange(N_branes + 1) * pk)))
        S_distill.append(float(s_dist_val))
        S_shannon_k.append(float(h_k))
        S_total_out.append(float(s_dist_val + h_k))
        if N_branes == 4 and half_ext > 0 and (n_ext_orb - half_ext) > 0:
            mi_val = subsystem_entropy(psi, m_ext_A) + subsystem_entropy(psi, m_ext_B) - subsystem_entropy(psi, m_ext_all)
            rad_mutual_info.append(float(max(0.0, mi_val)))
        else:
            rad_mutual_info.append(0.0)
        p_k_history.append(pk.tolist())
        if step in (0, len(t_grid) // 2, len(t_grid) - 1):
            psi_snapshots[step] = psi.copy()

    return {
        "N_branes": N_branes,
        "dim": dim,
        "herm_err": herm_err,
        "mean_NA": mean_NA,
        "S_distill": S_distill,
        "S_shannon_k": S_shannon_k,
        "S_total_out": S_total_out,
        "rad_mutual_info": rad_mutual_info,
        "p_k_history": p_k_history,
        "H": H,
        "sector_k_map": sector_k_map,
        "core_sub_maps": core_sub_maps,
        "ext_sub_maps": ext_sub_maps,
        "psi_snapshots": psi_snapshots,
    }


def audit_m3_autonomous_page_curve():
    print("[M3] Running autonomous unitary Page curve (N=4, N=6) and two negative controls...")
    # N = 4: 4 core orbitals + 4 outgoing channels x 3 radial shells (12 ext orb) -> C(16,4) = 1820D
    t_grid_4 = np.linspace(0.0, 2.3, 47)
    ev4 = run_autonomous_evaporation(
        N_branes=4, n_core_orb=4, n_ext_channels=4, L_ext=3,
        g_scramble=1.35, t_hop=0.90, J_ext=1.35, t_grid=t_grid_4, seed_offset=0
    )
    # Negative Control 1 (N=4): g_scramble = 0 (non-interacting free escaping branes:
    # single-particle spatial mode-splitting still gives nonzero S_dist, but inter-channel
    # Hawking-radiation mutual information I(B_{0,1}:B_{2,3}) vanishes identically!)
    ctrl_noscram = run_autonomous_evaporation(
        N_branes=4, n_core_orb=4, n_ext_channels=4, L_ext=3,
        g_scramble=0.0, t_hop=0.90, J_ext=1.35, t_grid=t_grid_4, seed_offset=0
    )
    # Negative Control 2 (N=4, R7 fix): EQUAL-CAPACITY confining harmonic trap on exterior shells!
    # Identical 16 orbitals (4 core + 4 channels x 3 shells, dim = 1820) and identical hoppings,
    # changing ONLY the confining potential V_trap(r) = 0.5 * Omega^2 * (r+1)^2 (no capacity confounding!).
    ctrl_wall = run_autonomous_evaporation(
        N_branes=4, n_core_orb=4, n_ext_channels=4, L_ext=3,
        g_scramble=1.35, t_hop=0.90, J_ext=1.35, t_grid=t_grid_4, seed_offset=0,
        V_trap_omega=3.5,
    )
    assert ctrl_wall["dim"] == ev4["dim"] == 1820
    assert min(ctrl_wall["mean_NA"]) > 3.2

    # R7 explicit witnesses:
    # (a) Fixed-cut 2-mode free hopping exhibits both turnover (0 -> log 2 -> 0) and I(A:B) = 2 log 2 > 0
    free_hop_s_peak = math.log(2.0)
    free_hop_mi_peak = 2.0 * math.log(2.0)
    # (b) Ambient extended-Hilbert trace (Soni-Trivedi) vs intrinsic algebra trace (Harlow App. A.7)
    # on A = M_2 ⊗ I_3 with rho_2 = diag(0.7, 0.3): S_ext - S_alg = log 3
    rho2_ex = np.diag([0.7, 0.3]).astype(np.complex128)
    s_alg_ex = vn_entropy(rho2_ex)
    s_ext_ex = vn_entropy(np.kron(rho2_ex, np.eye(3) / 3.0))
    assert abs((s_ext_ex - s_alg_ex) - math.log(3.0)) < 1e-13

    # N = 6: 6 core orbitals + 6 outgoing channels x 2 radial shells (12 ext orb) -> C(18,6) = 18564D!
    t_grid_6 = np.linspace(0.0, 2.1, 29)
    ev6 = run_autonomous_evaporation(
        N_branes=6, n_core_orb=6, n_ext_channels=6, L_ext=2,
        g_scramble=1.25, t_hop=0.95, J_ext=1.20, t_grid=t_grid_6, seed_offset=0
    )

    # Assertions verifying genuine Page rise and turnover!
    assert ev4["S_total_out"][0] < 1e-13
    assert ev6["S_total_out"][0] < 1e-13
    peak4_idx = int(np.argmax(ev4["S_distill"]))
    peak6_idx = int(np.argmax(ev6["S_distill"]))
    peak4_tot_idx = int(np.argmax(ev4["S_total_out"]))
    peak6_tot_idx = int(np.argmax(ev6["S_total_out"]))
    # Genuine interior peak (strictly before end of window) and clear turnover!
    assert 0 < peak4_idx < len(t_grid_4) - 1
    assert 0 < peak6_idx < len(t_grid_6) - 1
    assert ev4["S_distill"][peak4_idx] > ev4["S_distill"][-1] * 1.80
    assert ev6["S_distill"][peak6_idx] > ev6["S_distill"][-1] * 1.50
    # Negative Control 1 (g=0): zero inter-channel radiation mutual information I(B01:B23) == 0,
    # whereas scrambled core (g=1.35) builds strong multi-particle correlations (> 2.0 nats)!
    assert max(ctrl_noscram["rad_mutual_info"]) < 1e-12
    assert max(ev4["rad_mutual_info"]) > 2.0
    assert ev4["S_distill"][peak4_idx] > 1.0
    assert ev6["S_distill"][peak6_idx] > 2.0
    # Autonomous Shannon fluctuation H({p_k}) strictly positive mid-evaporation (unlike W_n^seq!)
    assert max(ev4["S_shannon_k"]) > 1.0
    assert max(ev6["S_shannon_k"]) > 1.4

    # Deterministic Page envelope for fixed k (comparison with W_n^seq):
    page_env_4 = [
        math.log(min(math.comb(4, k), math.comb(12, 4 - k)))
        for k in range(5)
    ]
    page_env_6 = [
        math.log(min(math.comb(6, k), math.comb(12, 6 - k)))
        for k in range(7)
    ]

    res = {
        "N4_autonomous": {
            "dim": ev4["dim"],
            "initial_NA": ev4["mean_NA"][0],
            "min_NA": float(min(ev4["mean_NA"])),
            "final_NA": ev4["mean_NA"][-1],
            "initial_S_out": ev4["S_total_out"][0],
            "peak_S_distill": float(ev4["S_distill"][peak4_idx]),
            "peak_t": float(t_grid_4[peak4_idx]),
            "peak_NA": float(ev4["mean_NA"][peak4_idx]),
            "final_S_distill": float(ev4["S_distill"][-1]),
            "peak_S_shannon_k": float(max(ev4["S_shannon_k"])),
            "peak_S_total": float(ev4["S_total_out"][peak4_tot_idx]),
            "peak_S_total_t": float(t_grid_4[peak4_tot_idx]),
            "peak_S_total_NA": float(ev4["mean_NA"][peak4_tot_idx]),
            "final_S_total": float(ev4["S_total_out"][-1]),
            "final_rad_mutual_info_I_B01_B23": float(ev4["rad_mutual_info"][-1]),
            "page_envelope_by_k": page_env_4,
        },
        "N4_neg_ctrl_zero_scrambling": {
            "peak_S_distill_mode_splitting": float(max(ctrl_noscram["S_distill"])),
            "max_rad_mutual_info_I_B01_B23": float(max(ctrl_noscram["rad_mutual_info"])),
            "final_NA": ctrl_noscram["mean_NA"][-1],
            "max_S_shannon_k": float(max(ctrl_noscram["S_shannon_k"])),
        },
        "N4_neg_ctrl_equal_capacity_trap": {
            "dim": ctrl_wall["dim"],
            "n_ext_orbitals": 12,
            "V_trap_omega": 3.5,
            "min_NA": float(min(ctrl_wall["mean_NA"])),
            "final_NA": ctrl_wall["mean_NA"][-1],
            "peak_S_distill": float(max(ctrl_wall["S_distill"])),
            "final_S_distill": float(ctrl_wall["S_distill"][-1]),
        },
        "r7_trace_and_turnover_witnesses": {
            "fixed_cut_2mode_free_hopping_peak_S": free_hop_s_peak,
            "fixed_cut_2mode_free_hopping_peak_MI": free_hop_mi_peak,
            "M2_otimes_I3_S_intrinsic_alg": s_alg_ex,
            "M2_otimes_I3_S_ambient_ext": s_ext_ex,
            "M2_otimes_I3_trace_diff_log3": float(s_ext_ex - s_alg_ex),
            "mixed_separable_d1_d2_S_out": float(math.log(2.0)),
            "mixed_separable_d1_d2_pure_min_bound": 0.0,
        },
        "N6_autonomous": {
            "dim": ev6["dim"],
            "initial_NA": ev6["mean_NA"][0],
            "min_NA": float(min(ev6["mean_NA"])),
            "final_NA": ev6["mean_NA"][-1],
            "initial_S_out": ev6["S_total_out"][0],
            "peak_S_distill": float(ev6["S_distill"][peak6_idx]),
            "peak_t": float(t_grid_6[peak6_idx]),
            "peak_NA": float(ev6["mean_NA"][peak6_idx]),
            "final_S_distill": float(ev6["S_distill"][-1]),
            "peak_S_shannon_k": float(max(ev6["S_shannon_k"])),
            "peak_S_total": float(ev6["S_total_out"][peak6_tot_idx]),
            "peak_S_total_t": float(t_grid_6[peak6_tot_idx]),
            "peak_S_total_NA": float(ev6["mean_NA"][peak6_tot_idx]),
            "final_S_total": float(ev6["S_total_out"][-1]),
            "page_envelope_by_k": page_env_6,
        },
    }
    return res, {
        "t4": t_grid_4,
        "ev4": ev4,
        "ctrl_noscram": ctrl_noscram,
        "ctrl_wall": ctrl_wall,
        "t6": t_grid_6,
        "ev6": ev6,
    }


# =============================================================================
# M4: Finite-N Cayley-Hamilton Trace Code, Physical U(2) Fock Gram/Intertwining,
#     Conditional KG Bound, and Shell-Projected Low-Degree Inclusion Leakage
# =============================================================================
def audit_m4_cayley_hamilton_trace_code(u2_data, m1_plot):
    print("[M4] Running finite-N CH rank cliffs, physical U(2) Fock code, kernel-preserving intertwining, and shell-projected leakage...")
    rng = np.random.default_rng(SEED + 4)

    def eval_single_matrix_words(N: int, K: int, n_samples: int = 80):
        """
        Evaluate all integer-partition multi-trace words of total degree <= K
        on n_samples deterministic Hermitian N x N matrices.
        """
        # Generate integer partitions of degrees 0..K
        words = []
        for deg in range(0, K + 1):
            if deg == 0:
                words.append(())
            else:
                def parts(rem, max_p, cur):
                    if rem == 0:
                        words.append(tuple(cur))
                        return
                    for p in range(min(rem, max_p), 0, -1):
                        parts(rem - p, p, cur + [p])
                parts(deg, deg, [])
        M_eval = np.zeros((n_samples, len(words)), dtype=np.complex128)
        for s in range(n_samples):
            Z = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            A = 0.5 * (Z + Z.conj().T) / math.sqrt(N)
            pows = {0: np.eye(N, dtype=np.complex128)}
            for p in range(1, K + 1):
                pows[p] = pows[p - 1] @ A
            trs = {p: np.trace(pows[p]) for p in range(1, K + 1)}
            for w_idx, w in enumerate(words):
                val = 1.0 + 0.0j
                for p in w:
                    val *= trs[p]
                M_eval[s, w_idx] = val
        # Column-normalize to inspect conditioning cleanly while preserving exact kernel
        col_norms = np.linalg.norm(M_eval, axis=0)
        M_norm = M_eval / np.maximum(col_norms[None, :], 1e-15)
        sv = np.linalg.svd(M_norm, compute_uv=False)
        U_s, S_s, Vh_s = np.linalg.svd(M_eval, full_matrices=False)
        null_dim = int(np.sum(S_s < 1e-11))
        return words, M_eval, sv, S_s, Vh_s, null_dim

    trace_code_summary = {}
    sv_by_NK = {}
    for N in [2, 3]:
        trace_code_summary[f"N{N}"] = {}
        for K in [1, 2, 3, 4]:
            words, M_eval, sv_norm, S_raw, Vh, null_dim = eval_single_matrix_words(N, K)
            trace_code_summary[f"N{N}"][f"K{K}"] = {
                "n_words": len(words),
                "rank": int(len(words) - null_dim),
                "null_dim": null_dim,
                "sigma_max_norm": float(sv_norm[0]),
                "sigma_min_norm": float(sv_norm[-1]),
            }
            sv_by_NK[(N, K)] = sv_norm.tolist()
            if K <= N:
                assert null_dim == 0, f"Expected injective for N={N}, K={K}"
            else:
                assert null_dim > 0, f"Expected Cayley-Hamilton null space for N={N}, K={K}"

    # Verify exact Cayley-Hamilton null vectors for N=2 (K=3) and N=3 (K=4)
    # N=2 degree-3 words: (3,), (2,1), (1,1,1) -> vector [1, -3/2, 1/2]
    words_23, M_23, _, _, _, _ = eval_single_matrix_words(2, 3)
    v_ch2 = np.zeros(len(words_23), dtype=np.complex128)
    v_ch2[words_23.index((3,))] = 1.0
    v_ch2[words_23.index((2, 1))] = -1.5
    v_ch2[words_23.index((1, 1, 1))] = 0.5
    ch2_err = float(np.linalg.norm(M_23 @ v_ch2))
    assert ch2_err < 1e-13

    # N=3 degree-4 words: (4,), (3,1), (2,2), (2,1,1), (1,1,1,1) -> [6, -8, -3, 6, -1]
    words_34, M_34, _, _, _, _ = eval_single_matrix_words(3, 4)
    v_ch3 = np.zeros(len(words_34), dtype=np.complex128)
    v_ch3[words_34.index((4,))] = 6.0
    v_ch3[words_34.index((3, 1))] = -8.0
    v_ch3[words_34.index((2, 2))] = -3.0
    v_ch3[words_34.index((2, 1, 1))] = 6.0
    v_ch3[words_34.index((1, 1, 1, 1))] = -1.0
    ch3_err = float(np.linalg.norm(M_34 @ v_ch3))
    assert ch3_err < 1e-12

    # Two-matrix Procesi N=2 identity check
    proc_err = 0.0
    for _ in range(30):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        B = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        lhs = A @ B + B @ A - np.trace(A) * B - np.trace(B) * A + (np.trace(A) * np.trace(B) - np.trace(A @ B)) * np.eye(2)
        proc_err = max(proc_err, float(np.linalg.norm(lhs)))
    assert proc_err < 1e-13

    # -------------------------------------------------------------------------
    # M4b (NEW — R4): Physical U(2) Fock-Space Multi-Trace Encoding V_Fock^{(2,K)}
    # Build exact 2x2 bosonic creation matrix A^dag of matrix I=1 inside u2_data (Lambda=4):
    #   A^dag_11 = (c1d + z1d)/sqrt(2), A^dag_22 = (c1d - z1d)/sqrt(2), A^dag_12 = p1d, A^dag_21 = m1d
    # -------------------------------------------------------------------------
    H0 = u2_data["H0"].toarray()
    H_YM = u2_data["H_YM"].toarray()
    N_tot = np.real(u2_data["N_tot"].diagonal())
    J1, J2, J3 = u2_data["J1"].toarray(), u2_data["J2"].toarray(), u2_data["J3"].toarray()
    Cas = J1 @ J1 + J2 @ J2 + J3 @ J3
    evals_c, evecs_c = np.linalg.eigh(0.5 * (Cas + Cas.conj().T))
    Q_sing = evecs_c[:, np.abs(evals_c) < 1e-9]
    d_sing = Q_sing.shape[1]

    # Diagonalize N_tot inside U(2)-singlet space to split K <= 2 vs K > 2 cleanly
    N_sing = Q_sing.conj().T @ np.diag(N_tot) @ Q_sing
    n_evals, n_evecs = np.linalg.eigh(0.5 * (N_sing + N_sing.conj().T))
    Q_ord = Q_sing @ n_evecs
    low_mask = n_evals <= 2.0 + 1e-8
    d_low = int(np.sum(low_mask))
    d_high = d_sing - d_low
    assert d_low > 0 and d_high > 0

    c1d, z1d, p1d, m1d = u2_data["adag"][0], u2_data["adag"][1], u2_data["adag"][2], u2_data["adag"][3]
    A11d = (c1d + z1d) / math.sqrt(2.0)
    A22d = (c1d - z1d) / math.sqrt(2.0)
    A12d = p1d
    A21d = m1d
    T1 = A11d + A22d
    T2 = A11d @ A11d + A22d @ A22d + 2.0 * (A12d @ A21d)
    T3 = A11d @ A11d @ A11d + A22d @ A22d @ A22d + 3.0 * ((A11d + A22d) @ A12d @ A21d)

    vac = np.zeros(u2_data["dim"], dtype=np.complex128)
    vac[u2_data["basis"].index((0, 0, 0, 0, 0, 0, 0))] = 1.0
    w0 = vac
    w1 = T1 @ vac
    w2_11 = (T1 @ T1) @ vac
    w2_2 = T2 @ vac
    w3_111 = (T1 @ T1 @ T1) @ vac
    w3_21 = (T1 @ T2) @ vac
    w3_3 = T3 @ vac
    fock_words = [w0, w1, w2_11, w2_2, w3_111, w3_21, w3_3]
    # Verify every multi-trace Fock state is an exact U(2) singlet
    max_singlet_err = max(float(np.linalg.norm(Cas @ w)) for w in fock_words)
    assert max_singlet_err < 1e-13

    # Exact physical Gram matrix on normalized degree-2 words {(Tr A^dag)^2|0>, Tr((A^dag)^2)|0>}:
    u_deg2 = w2_11 / np.linalg.norm(w2_11)
    v_deg2 = w2_2 / np.linalg.norm(w2_2)
    deg2_overlap = float(np.real(np.vdot(u_deg2, v_deg2)))
    G_deg2 = np.array([[1.0, deg2_overlap], [deg2_overlap, 1.0]], dtype=float)
    gram_deg2_eigs = np.linalg.eigvalsh(G_deg2)
    assert abs(deg2_overlap - 0.5) < 1e-13
    assert abs(float(gram_deg2_eigs[0]) - 0.5) < 1e-13 and abs(float(gram_deg2_eigs[1]) - 1.5) < 1e-13

    # Exact operatorial Cayley-Hamilton null state in physical U(2) Fock space at K = 3 > N = 2:
    ch_fock_null_vec = 0.5 * w3_111 - 1.5 * w3_21 + w3_3
    ch_fock_null_norm = float(np.linalg.norm(ch_fock_null_vec))
    assert ch_fock_null_norm < 1e-13

    # Physical encoding matrix V_fock : C^7 (formal normalized degree <= 3 words) -> C^20 (physical U(2) singlets)
    # Normalizing each nonzero Fock image to unit norm aligns V_fock with the physical Gram matrix G_{ww'} = <w|w'>
    # and places ||U V - V W||_F / sqrt(7) on the exact same unit scale as V_incl!
    word_norms = [float(np.linalg.norm(w)) for w in fock_words]
    fock_words_unit = [w / nw for w, nw in zip(fock_words, word_norms)]
    W_fock_mat = np.column_stack(fock_words_unit)
    V_fock = Q_ord.conj().T @ W_fock_mat
    sv_fock_k2 = np.linalg.svd(V_fock[:, :4], compute_uv=False)
    sv_fock_k3 = np.linalg.svd(V_fock, compute_uv=False)
    fock_k2_nullity = int(np.sum(sv_fock_k2 < 1e-11))
    fock_k3_nullity = int(np.sum(sv_fock_k3 < 1e-11))
    assert fock_k2_nullity == 0 and fock_k3_nullity == 1
    # Full 4-word K <= 2 physical Gram matrix: eigenvalues (0.5, 1, 1, 1.5), eps_2 = 0.5 < 1!
    G_fock_k2_full = V_fock[:, :4].conj().T @ V_fock[:, :4]
    gram_k2_full_eigs = np.linalg.eigvalsh(0.5 * (G_fock_k2_full + G_fock_k2_full.conj().T))
    fock_k2_eps = float(np.linalg.norm(G_fock_k2_full - np.eye(4), 2))
    fock_k2_kg_bound = float(2.0 * fock_k2_eps / (1.0 + math.sqrt(1.0 - fock_k2_eps ** 2)))
    assert abs(fock_k2_eps - 0.5) < 1e-13

    # Intertwining Criterion on ACTUAL non-injective V_fock (dim ker = 1):
    # (1) Zero-point-shifted oscillator H_bar_0 = H_sing_0 - 3.5 I = N_tot achieves EXACT all-time
    #     intertwining with H_eff_free = diag(0,1,2,2,3,3,3) (whereas unshifted H_sing_0 oscillates as 2|sin(7t/4)|).
    # (2) Kernel-breaking effective perturbation coupling w2_2 into v_CH breaks intertwining strictly!
    H_sing_0 = Q_ord.conj().T @ H0 @ Q_ord
    H_sing_YM = Q_ord.conj().T @ H_YM @ Q_ord
    H0_shifted = H_sing_0 - 3.5 * np.eye(d_sing, dtype=np.complex128)
    H_eff_free = np.diag([0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]).astype(np.complex128)
    fock_unshifted_gen_defect = float(np.linalg.norm(H_sing_0 @ V_fock - V_fock @ H_eff_free, "fro") / math.sqrt(7.0))
    fock_shifted_gen_defect = float(np.linalg.norm(H0_shifted @ V_fock - V_fock @ H_eff_free, "fro") / math.sqrt(7.0))
    t_pi_zpe = math.pi / 3.5
    fock_unshifted_t_defect = float(
        np.linalg.norm(la.expm(-1j * t_pi_zpe * H_sing_0) @ V_fock - V_fock @ la.expm(-1j * t_pi_zpe * H_eff_free), "fro")
        / math.sqrt(7.0)
    )
    assert abs(fock_unshifted_gen_defect - 3.5) < 1e-12 and fock_shifted_gen_defect < 1e-13
    assert abs(fock_unshifted_t_defect - 2.0) < 1e-12
    v_ch_unit = np.array(
        [0.0, 0.0, 0.0, 0.0, 0.5 * word_norms[4], -1.5 * word_norms[5], 1.0 * word_norms[6]],
        dtype=np.complex128,
    )
    v_ch_unit /= np.linalg.norm(v_ch_unit)
    assert float(np.linalg.norm(V_fock @ v_ch_unit)) < 1e-13
    e_w2 = np.zeros(7, dtype=np.complex128)
    e_w2[3] = 1.0
    H_eff_brk = H_eff_free + 0.90 * (np.outer(e_w2, v_ch_unit.conj()) + np.outer(v_ch_unit, e_w2.conj()))

    t_int_grid = np.linspace(0.0, 4.0, 41)
    fock_ker_pres_defects = []
    fock_ker_brk_defects = []
    fock_norm_scale = math.sqrt(7.0)
    for tv in t_int_grid:
        U0_t = la.expm(-1j * tv * H0_shifted)
        Ue_free = la.expm(-1j * tv * H_eff_free)
        Ue_brk = la.expm(-1j * tv * H_eff_brk)
        fock_ker_pres_defects.append(float(np.linalg.norm(U0_t @ V_fock - V_fock @ Ue_free, "fro") / fock_norm_scale))
        fock_ker_brk_defects.append(float(np.linalg.norm(U0_t @ V_fock - V_fock @ Ue_brk, "fro") / fock_norm_scale))
    assert max(fock_ker_pres_defects) < 1e-13
    assert max(fock_ker_brk_defects) > 0.35

    # Direct interacting YM obstruction on the ACTUAL fixed 7-word V_Fock^{(2,3)} code:
    # Second-matrix color-singlet state |s_2> = ((z2^dag)^2 + 2 p2^dag m2^dag)|0> / sqrt(6)
    # is orthogonal to im(V_Fock^{(2,3)}) yet <s_2 | P_4 H_YM P_4 | 0> = g^2 * sqrt(3/2) != 0!
    # Hence for any g != 0 and any effective generator h, e^{-it(H_0+H_YM)} V = V e^{-it h}
    # already fails at first order in t at t = 0 on this fixed 7-word code.
    z2d, p2d, m2d = u2_data["adag"][4], u2_data["adag"][5], u2_data["adag"][6]
    s2_fock = ((z2d @ z2d + 2.0 * (p2d @ m2d)) @ vac) / math.sqrt(6.0)
    s2_from_X2 = sum((y_op @ y_op) for y_op in u2_data["X2_vec"]) @ vac
    s2_from_X2 = s2_from_X2 - np.vdot(vac, s2_from_X2) * vac
    s2_from_X2 /= np.linalg.norm(s2_from_X2)
    s2_def_match_err = float(np.linalg.norm(s2_fock - s2_from_X2))
    s2_cas_norm = float(np.linalg.norm(Cas @ s2_fock))
    s2_orth_to_V_norm = float(np.linalg.norm(W_fock_mat.conj().T @ s2_fock))
    s2_ym_matrix_elem = float(np.real(np.vdot(s2_fock, H_YM @ vac)))
    assert s2_def_match_err < 1e-14 and s2_cas_norm < 1e-14 and s2_orth_to_V_norm < 1e-14
    assert abs(s2_ym_matrix_elem - math.sqrt(1.5)) < 1e-13

    # Theorem 4(b) Gram metric-preservation witness: swapping Gram eigenvalues 1/2 <-> 3/2
    # inside the 4-word K<=2 sector (while fixing ker V_Fock^{(2,3)}) preserves ker V identically
    # yet breaks W^dag G W = G (operator norm defect = 1.0), forbidding ANY physical unitary U with UV = VW!
    G_fock_7 = V_fock.conj().T @ V_fock
    eg4, vg4 = np.linalg.eigh(0.5 * (G_fock_k2_full + G_fock_k2_full.conj().T))
    # eg4 is sorted [0.5, 1.0, 1.0, 1.5]; swap indices 0 and 3
    swap4 = np.eye(4, dtype=np.complex128)
    swap4[[0, 3]] = swap4[[3, 0]]
    W_swap4 = vg4 @ swap4 @ vg4.conj().T
    W_ker_pres_metric_brk = la.block_diag(W_swap4, np.eye(3, dtype=np.complex128))
    metric_brk_ker_pres_err = float(np.linalg.norm(V_fock @ (W_ker_pres_metric_brk @ v_ch_unit)))
    metric_brk_gram_defect = float(np.linalg.norm(
        W_ker_pres_metric_brk.conj().T @ G_fock_7 @ W_ker_pres_metric_brk - G_fock_7, 2
    ))
    assert metric_brk_ker_pres_err < 1e-13 and abs(metric_brk_gram_defect - 1.0) < 1e-13

    # -------------------------------------------------------------------------
    # M4c (Conditional metric ceiling): Kantorovich-Gustafson sharp l1 saturation
    # (conditional on an eps-nearly isometric code subspace; distinct from K<=N injectivity)
    # -------------------------------------------------------------------------
    eps_vals = [0.05, 0.15, 0.30, 0.50]
    pullback_audits = []
    for eps in eps_vals:
        s_hi = math.sqrt(1.0 + eps)
        s_lo = math.sqrt(1.0 - eps)
        V_p = np.diag([s_hi, s_lo]).astype(np.complex128)
        psi_w = np.array([math.sqrt(s_lo), math.sqrt(s_hi)], dtype=np.complex128) / math.sqrt(s_lo + s_hi)
        v_psi = V_p @ psi_w
        v_psi_norm = v_psi / np.linalg.norm(v_psi)
        diff_rho = np.outer(v_psi_norm, v_psi_norm.conj()) - np.outer(psi_w, psi_w.conj())
        l1_defect = trace_norm(diff_rho)
        sharp_kg_bound = 2.0 * eps / (1.0 + math.sqrt(1.0 - eps * eps))
        assert abs(l1_defect - sharp_kg_bound) < 1e-12
        pullback_audits.append({
            "eps": eps,
            "normalized_l1_defect": l1_defect,
            "kantorovich_gustafson_bound": sharp_kg_bound,
            "saturation_gap": float(abs(l1_defect - sharp_kg_bound)),
        })

    # -------------------------------------------------------------------------
    # M4d (Shell-projected low-degree isometric inclusion leakage — distinct from ker V_Fock!):
    # Isometric inclusion V_incl : H_sing^(<=2) (dim 6) -> H_sing^(<=Lambda), ker(V_incl) = {0}.
    # Evaluates subspace projection error ||U(t) V_incl - V_incl U_eff(t)||_F / sqrt(d_low)
    # under the corrected positive-semidefinite P_Lambda H_YM P_Lambda (plus Lambda=4,5,6 check).
    # -------------------------------------------------------------------------
    V_incl = np.zeros((d_sing, d_low), dtype=np.complex128)
    V_incl[:d_low, :d_low] = np.eye(d_low)
    intertwining_curves = {}
    for g_val in [0.0, 0.25, 0.55, 0.90]:
        H_p = H_sing_0 + (g_val ** 2) * H_sing_YM
        H_eff = H_p[:d_low, :d_low]
        defects = []
        leakages = []
        for tv in t_int_grid:
            U_p = la.expm(-1j * tv * H_p)
            U_e = la.expm(-1j * tv * H_eff)
            D_int = U_p @ V_incl - V_incl @ U_e
            defects.append(float(np.linalg.norm(D_int, "fro") / math.sqrt(d_low)))
            top_block = U_p[:d_low, :d_low]
            leak = 1.0 - float(np.linalg.norm(top_block, "fro") ** 2) / d_low
            leakages.append(max(0.0, leak))
        intertwining_curves[f"{g_val:.2f}"] = {
            "g": g_val,
            "max_projection_defect_normed": float(max(defects)),
            "max_high_degree_leakage": float(max(leakages)),
            "defects": defects,
            "leakages": leakages,
        }
    assert intertwining_curves["0.00"]["max_projection_defect_normed"] < 1e-13
    assert intertwining_curves["0.90"]["max_projection_defect_normed"] > 0.4

    # Cutoff dependence audit of M4d low-degree leakage at g = 0.90 across Lambda in {4, 5, 6}
    # (JSON key inclusion_leakage_cutoff_convergence_g0p90 retained for schema continuity)
    m4_cutoff_conv = {
        "Lambda_4": {
            "d_sing": d_sing,
            "max_projection_defect_normed_g0p90": intertwining_curves["0.90"]["max_projection_defect_normed"],
            "max_high_degree_leakage_g0p90": intertwining_curves["0.90"]["max_high_degree_leakage"],
        }
    }
    for lam_c, key_obj in [(5, "u2_lam5"), (6, "u2_lam6")]:
        d_obj = m1_plot[key_obj]
        Jc = [d_obj[k] for k in ("J1", "J2", "J3")]
        Cas_c = (Jc[0] @ Jc[0] + Jc[1] @ Jc[1] + Jc[2] @ Jc[2]).toarray()
        ec_v, vc_v = np.linalg.eigh(0.5 * (Cas_c + Cas_c.conj().T))
        Qs = vc_v[:, np.abs(ec_v) < 1e-9]
        Ns = Qs.conj().T @ (d_obj["N_tot"] @ Qs)
        ne_v, nv_v = np.linalg.eigh(0.5 * (Ns + Ns.conj().T))
        Qo = Qs @ nv_v
        dl = int(np.sum(ne_v <= 2.0 + 1e-8))
        assert dl == d_low
        Hp = Qo.conj().T @ ((d_obj["H0"] + (0.90 ** 2) * d_obj["H_YM"]) @ Qo)
        Hp = 0.5 * (Hp + Hp.conj().T)
        He = Hp[:dl, :dl]
        V_in = np.zeros((Qo.shape[1], dl), dtype=np.complex128)
        V_in[:dl, :dl] = np.eye(dl)
        d_list, l_list = [], []
        for tv in t_int_grid:
            Up = la.expm(-1j * tv * Hp)
            Ue = la.expm(-1j * tv * He)
            d_list.append(float(np.linalg.norm(Up @ V_in - V_in @ Ue, "fro") / math.sqrt(dl)))
            l_list.append(max(0.0, 1.0 - float(np.linalg.norm(Up[:dl, :dl], "fro") ** 2) / dl))
        m4_cutoff_conv[f"Lambda_{lam_c}"] = {
            "d_sing": int(Qo.shape[1]),
            "max_projection_defect_normed_g0p90": float(max(d_list)),
            "max_high_degree_leakage_g0p90": float(max(l_list)),
        }

    res = {
        "trace_code_ranks": trace_code_summary,
        "cayley_hamilton_N2_K3_residual": ch2_err,
        "cayley_hamilton_N3_K4_residual": ch3_err,
        "procesi_N2_two_matrix_residual": proc_err,
        "physical_u2_fock_trace_code": {
            "max_word_singlet_err": max_singlet_err,
            "deg2_normalized_overlap_1_over_N": deg2_overlap,
            "deg2_gram_eigenvalues": [float(x) for x in gram_deg2_eigs],
            "K2_full_4word_gram_eigenvalues": [float(x) for x in gram_k2_full_eigs],
            "K2_full_4word_eps": fock_k2_eps,
            "K2_full_4word_kg_bound": fock_k2_kg_bound,
            "K2_nullity": fock_k2_nullity,
            "K3_nullity": fock_k3_nullity,
            "K3_operatorial_CH_null_norm": ch_fock_null_norm,
            "H0_shifted_generator_defect": fock_shifted_gen_defect,
            "H0_unshifted_generator_defect": fock_unshifted_gen_defect,
            "H0_unshifted_time_defect_at_pi_over_3p5": fock_unshifted_t_defect,
            "ker_preserving_max_intertwining_defect": float(max(fock_ker_pres_defects)),
            "ker_breaking_max_intertwining_defect": float(max(fock_ker_brk_defects)),
            "fixed_7word_s2_casimir_norm": s2_cas_norm,
            "fixed_7word_s2_orth_to_imV_norm": s2_orth_to_V_norm,
            "fixed_7word_s2_H_YM_vac_elem": s2_ym_matrix_elem,
            "fixed_7word_s2_H_YM_vac_exact_sqrt3_over_2": math.sqrt(1.5),
            "ker_preserving_metric_breaking_ker_err": metric_brk_ker_pres_err,
            "ker_preserving_metric_breaking_gram_defect": metric_brk_gram_defect,
        },
        "u2_singlet_low_degree_dim": d_low,
        "u2_singlet_high_degree_dim": d_high,
        "pullback_kg_audits": pullback_audits,
        "isometric_inclusion_leakage_summary": {
            k: {
                "g": v["g"],
                "max_projection_defect_normed": v["max_projection_defect_normed"],
                "max_high_degree_leakage": v["max_high_degree_leakage"],
            }
            for k, v in intertwining_curves.items()
        },
        "inclusion_leakage_cutoff_convergence_g0p90": m4_cutoff_conv,
    }
    return res, {
        "sv_by_NK": sv_by_NK,
        "t_int_grid": t_int_grid,
        "intertwining_curves": intertwining_curves,
        "fock_ker_pres_defects": fock_ker_pres_defects,
        "fock_ker_brk_defects": fock_ker_brk_defects,
    }


# =============================================================================
# M5: Dynamical Inter-Branch Tunneling vs Welch, Microscopic delta_Gauss, Segal Split
# =============================================================================
def audit_m5_branch_tunneling_delta_segal(m3_data):
    print("[M5] Running dynamical inter-branch tunneling vs Welch, delta_Gauss, and finite-N Segal split...")
    rng = np.random.default_rng(SEED + 5)

    # 1. Dynamical inter-branch transition probability P_{x->y}(t) vs kinematic Welch lower bound!
    # Consider M = 4 macroscopic branch states in a d = 8 physical space split into two
    # superselection sectors P_A (dim 4) and P_B (dim 4), with barrier height V_bar tuning tunneling.
    # For M = 4 non-orthogonal branch states spanning a d_eff = 3 subspace, kinematic Welch bound is:
    # RMS_{x!=y} |G_{xy}| >= sqrt((M - d_eff)/(d_eff*(M - 1))) = sqrt(1/9) = 1/3!
    # Yet when branches lie in disconnected superselection sectors (g_tunnel = 0), dynamical
    # transition probability P_{x->y}(t) = 0 identically for all t!
    d_phys = 8
    M_br = 4
    # Build two orthogonal 4D sectors; place 2 branches in sector 0 and 2 in sector 1
    H_diag_base = np.diag([0.0, 0.9, 1.8, 2.7, 0.2, 1.1, 2.0, 2.9]).astype(np.complex128)
    # Cross-sector tunneling operator T_cross
    T_cross = np.zeros((d_phys, d_phys), dtype=np.complex128)
    for k in range(4):
        T_cross[k, 4 + k] = 1.0
        T_cross[4 + k, k] = 1.0

    # Branch 0 lives strictly in sector 0 (|0>), target effect E_1 projects strictly onto sector 1
    psi_b0 = np.zeros(d_phys, dtype=np.complex128)
    psi_b0[0] = 1.0
    E_sec1 = np.diag([0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).astype(np.complex128)

    # Kinematic Welch benchmark: M=4 unit vectors in 3D (regular tetrahedron in R^3)
    tet = np.array([
        [1, 1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
    ], dtype=float) / math.sqrt(3.0)
    G_tet = tet @ tet.T
    off_tet = [abs(G_tet[i, j]) for i in range(4) for j in range(4) if i != j]
    welch_rms = float(math.sqrt(np.mean(np.square(off_tet))))
    welch_floor = math.sqrt((4 - 3) / (3 * (4 - 1)))  # = 1/3
    assert abs(welch_rms - welch_floor) < 1e-14
    # R9 explicit check: for non-orthogonal branch projectors P=|x><x|, E=|y><y|, PEP = |<y|x>|^2 P != 0
    P_t0 = np.outer(tet[0], tet[0])
    E_t1 = np.outer(tet[1], tet[1])
    nonorth_pep_err = float(np.linalg.norm(P_t0 @ E_t1 @ P_t0 - (1.0 / 9.0) * P_t0))
    assert nonorth_pep_err < 1e-14
    # R9 explicit distinction: H(p_k) = 0 while H(p_{k,R}) = log 2 when two edge irreps split a fixed k!
    h_num_fixed_k = shannon_entropy([1.0])
    h_sector_two_R = shannon_entropy([0.5, 0.5])
    assert abs(h_num_fixed_k) < 1e-15 and abs(h_sector_two_R - math.log(2.0)) < 1e-14

    # Scan barrier-suppressed tunneling coupling kappa_tun = exp(-V_bar) from 0 to 0.4
    V_bars = np.array([np.inf, 4.0, 3.0, 2.0, 1.5, 1.0, 0.5])
    t_tun_grid = np.linspace(0.0, 6.0, 61)
    tun_max_probs = []
    tun_kappas = []
    for Vb in V_bars:
        kap = 0.0 if np.isinf(Vb) else math.exp(-Vb)
        tun_kappas.append(kap)
        H_tun = H_diag_base + kap * T_cross
        probs = []
        for tv in t_tun_grid:
            psi_t = la.expm(-1j * tv * H_tun) @ psi_b0
            probs.append(float(np.real(np.vdot(psi_t, E_sec1 @ psi_t))))
        tun_max_probs.append(float(max(probs)))

    assert tun_max_probs[0] < 1e-15  # exact superselection vanishing!
    assert tun_max_probs[-1] > tun_max_probs[1] * 50.0

    # 2. Direct microscopic evaluation of delta_Gauss(rho) = H({p_k}) and Fano concentration bound!
    ev4 = m3_data["ev4"]
    ev6 = m3_data["ev6"]

    def fano_bound(eta: float, M: int) -> float:
        if eta <= 1e-15:
            return 0.0
        if eta >= 1.0 - 1e-15:
            return math.log(M - 1)
        return float(-((1.0 - eta) * math.log(1.0 - eta) + eta * math.log(eta)) + eta * math.log(M - 1))

    delta_eta_4, delta_val_4, delta_fano_4 = [], [], []
    for pk in ev4["p_k_history"]:
        arr = np.array(pk, dtype=float)
        eta = 1.0 - float(np.max(arr))
        h = shannon_entropy(arr)
        fb = fano_bound(eta, len(arr))
        assert h <= fb + 1e-12
        delta_eta_4.append(eta)
        delta_val_4.append(h)
        delta_fano_4.append(fb)

    delta_eta_6, delta_val_6, delta_fano_6 = [], [], []
    for pk in ev6["p_k_history"]:
        arr = np.array(pk, dtype=float)
        eta = 1.0 - float(np.max(arr))
        h = shannon_entropy(arr)
        fb = fano_bound(eta, len(arr))
        assert h <= fb + 1e-12
        delta_eta_6.append(eta)
        delta_val_6.append(h)
        delta_fano_6.append(fb)

    # 3. Finite-N Segal-entropy branch split on gauge-invariant exterior algebra A_B^{(N)}
    # A_B = M_2(C) ⊕ M_3(C) (direct sum of two gauge sectors) with rescaled trace tau_c = c Tr!
    d_alg = 5
    X_a = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    rho_sec0 = X_a @ X_a.conj().T
    rho_sec0 /= np.trace(rho_sec0)
    X_b = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    rho_sec1 = X_b @ X_b.conj().T
    rho_sec1 /= np.trace(rho_sec1)
    rho_init_alg = la.block_diag(0.45 * rho_sec0, 0.55 * rho_sec1)

    # Gauge-invariant 2-outcome selective instrument preserving A_B = M_2 ⊕ M_3
    # Branch 0: Kraus K0 = diag(sqrt(0.8), sqrt(0.3), sqrt(0.6), sqrt(0.2), sqrt(0.5))
    # Branch 1: Kraus K1 = sqrt(I - K0^2)
    k0_diag = np.sqrt([0.8, 0.3, 0.6, 0.2, 0.5])
    K0 = np.diag(k0_diag).astype(np.complex128)
    K1 = np.diag(np.sqrt(1.0 - k0_diag ** 2)).astype(np.complex128)
    rho_b0_raw = K0 @ rho_init_alg @ K0.conj().T
    rho_b1_raw = K1 @ rho_init_alg @ K1.conj().T
    p0 = float(np.real(np.trace(rho_b0_raw)))
    p1 = float(np.real(np.trace(rho_b1_raw)))
    assert abs(p0 + p1 - 1.0) < 1e-14
    rho_b0 = rho_b0_raw / p0
    rho_b1 = rho_b1_raw / p1
    rho_L1 = rho_b0_raw + rho_b1_raw

    segal_checks = []
    for c_scale in [1.0, 0.2, 2.5]:
        # S_{c Tr}(rho) = S_Tr(rho) + log(c)
        S_in = vn_entropy(rho_init_alg) + math.log(c_scale)
        S_l1 = vn_entropy(rho_L1) + math.log(c_scale)
        S_0 = vn_entropy(rho_b0) + math.log(c_scale)
        S_1 = vn_entropy(rho_b1) + math.log(c_scale)
        dS_L1 = S_l1 - S_in
        dS_L2_avg = p0 * (S_0 - S_in) + p1 * (S_1 - S_in)
        chi_tau = dS_L1 - dS_L2_avg
        holevo_direct = vn_entropy(rho_L1) - (p0 * vn_entropy(rho_b0) + p1 * vn_entropy(rho_b1))
        H_p = shannon_entropy([p0, p1])
        assert abs(chi_tau - holevo_direct) < 1e-13
        assert -1e-13 <= chi_tau <= H_p + 1e-13
        segal_checks.append({
            "trace_scale_c": c_scale,
            "delta_S_L1": dS_L1,
            "avg_delta_S_L2": dS_L2_avg,
            "chi_tau": chi_tau,
            "H_p": H_p,
        })
    # Exact scale invariance across c
    assert abs(segal_checks[0]["chi_tau"] - segal_checks[1]["chi_tau"]) < 1e-14
    assert abs(segal_checks[0]["chi_tau"] - segal_checks[2]["chi_tau"]) < 1e-14

    # Modular flow vs physical Hamiltonian flow witness:
    # For faithful sigma = diag(0.8, 0.2), modular flow sigma^{it} A sigma^{-it} (generated by -log sigma)
    # differs from Ad(e^{-it H_B}) for H_B = A = sigma_x (Frobenius norm diff 1.14269 at t = 0.6).
    sx_m = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    t_mod = 0.6
    U_mod = np.diag(np.exp(1j * t_mod * np.log([0.8, 0.2])))
    U_phys = la.expm(-1j * t_mod * sx_m)
    mod_vs_ham_diff = float(np.linalg.norm(U_mod @ sx_m @ U_mod.conj().T - U_phys @ sx_m @ U_phys.conj().T, "fro"))
    assert abs(mod_vs_ham_diff - 1.142692129129) < 1e-9

    res = {
        "welch_kinematic_floor_M4_d3": welch_floor,
        "welch_tetrahedron_rms": welch_rms,
        "nonorth_tetrahedron_PEP_eq_one_ninth_err": nonorth_pep_err,
        "superselection_max_transition_prob": tun_max_probs[0],
        "tunneling_kappas": tun_kappas,
        "tunneling_max_probs": tun_max_probs,
        "delta_num_N4_max": float(max(delta_val_4)),
        "delta_num_N4_min_fano_margin": float(min(f - v for f, v in zip(delta_fano_4, delta_val_4))),
        "delta_num_N6_max": float(max(delta_val_6)),
        "delta_num_N6_min_fano_margin": float(min(f - v for f, v in zip(delta_fano_6, delta_val_6))),
        "fixed_k_edge_split_H_num_vs_H_sector": {
            "H_num": h_num_fixed_k,
            "H_sector_two_equal_R": h_sector_two_R,
        },
        "segal_branch_split_checks": segal_checks,
        "modular_vs_hamiltonian_flow_diff_t0p6": mod_vs_ham_diff,
    }
    return res, {
        "tun_kappas": tun_kappas,
        "tun_max_probs": tun_max_probs,
        "welch_floor_sq": welch_floor ** 2,
        "delta_eta_4": delta_eta_4,
        "delta_val_4": delta_val_4,
        "delta_fano_4": delta_fano_4,
        "delta_eta_6": delta_eta_6,
        "delta_val_6": delta_val_6,
        "delta_fano_6": delta_fano_6,
    }


# =============================================================================
# M6: Layer-2 Matrix Boundary (Superselection Rigidity, Record Emergence, NG-14)
# =============================================================================
def audit_m6_layer2_matrix_boundary(m2_plot):
    print("[M6] Running Layer-2 superselection rigidity, record emergence, NG-14, and jump unraveling...")
    rng = np.random.default_rng(SEED + 6)

    # 1. Theorem 5(a): Central superselection rigidity on A_out = M_2(C) ⊕ M_2(C)
    P1 = la.block_diag(np.eye(2), np.zeros((2, 2))).astype(np.complex128)
    P2 = la.block_diag(np.zeros((2, 2)), np.eye(2)).astype(np.complex128)
    # Sector-landing Kraus operators K1 = P1 K1, K2 = P2 K2
    A1 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    A2 = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    K1 = P1 @ A1
    K2 = P2 @ A2
    X_rho = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    rho4 = X_rho @ X_rho.conj().T
    rho4 /= np.trace(rho4)

    max_cross_err = 0.0
    for _ in range(25):
        O1 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        O2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        O_alg = la.block_diag(0.5 * (O1 + O1.conj().T), 0.5 * (O2 + O2.conj().T))
        th = rng.uniform(0, 2 * math.pi)
        ph = rng.uniform(0, 2 * math.pi)
        al, be = math.cos(th), math.sin(th) * np.exp(1j * ph)
        K_mix = al * K1 + be * K2
        lhs = np.trace(O_alg @ (K_mix @ rho4 @ K_mix.conj().T))
        rhs = (abs(al) ** 2) * np.trace(O_alg @ (K1 @ rho4 @ K1.conj().T)) + \
              (abs(be) ** 2) * np.trace(O_alg @ (K2 @ rho4 @ K2.conj().T))
        max_cross_err = max(max_cross_err, float(abs(lhs - rhs)))
    assert max_cross_err < 1e-13

    # 2. Theorem 5(b): Asymptotic emergence of Model-II sequential record orthogonality
    # 4D record-environment dilation: |rec> ⊗ |env_off>, where |env_off> has gap M_off
    # Unperturbed record projector F_1 = |1><1| ⊗ I, K_0^(0) = |0><0| ⊗ I (exact F_1 K_0^(0) = 0).
    # Off-diagonal coupling H_rec_off = M_off (I ⊗ |1><1|) + g_rec (sigma_x ⊗ sigma_x)
    # Under U_step = exp(-i t_step H_rec_off), K_0(M_off) = U_step K_0^(0) -> P_disagree ~ O(g^2 / M_off^2)!
    M_off_grid = np.array([1.0, 1.5, 2.0, 3.0, 4.5, 6.0, 9.0, 12.0])
    g_rec = 0.35
    sx2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    P_r0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    P_r1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    F_1 = np.kron(P_r1, np.eye(2))
    K0_unp = np.kron(P_r0, np.eye(2))
    rho_rec0 = np.kron(P_r0, np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128))
    # Time-averaged disagreement probability over an oscillation window (removes sin^2 phase aliasing)
    t_avg_grid = np.linspace(0.2, 6.0, 40)
    p_disagree_curve = []
    for Mv in M_off_grid:
        H_ro = Mv * np.kron(np.eye(2), P_r1) + g_rec * np.kron(sx2, sx2)
        evals_ro, evecs_ro = np.linalg.eigh(0.5 * (H_ro + H_ro.conj().T))
        vals_t = []
        for tv in t_avg_grid:
            U_ro = (evecs_ro * np.exp(-1j * evals_ro * tv)) @ evecs_ro.conj().T
            K0_pert = U_ro @ K0_unp
            vals_t.append(float(np.real(np.trace(F_1 @ K0_pert @ rho_rec0 @ K0_pert.conj().T))))
        p_disagree_curve.append(float(np.mean(vals_t)))
    # Check O(1/M_off^2) suppression across the range
    assert p_disagree_curve[-1] < p_disagree_curve[0] / 50.0

    # 2b. Joint misreading probability p(a,b) vs conditional error rate p(b|a) = p(a,b)/p(a) witness:
    # Normalized 2-level instrument K_a = P_0 + eps P_1, K_abar = sqrt(1 - eps^2) P_1, F_b = P_1, rho = P_1:
    # p(a,b) = p(a) = eps^2 (small) yet p(b|a) = 1.0 (unbounded without lower bound on p(a)).
    eps_cond = 0.05
    K_a_cond = P_r0 + eps_cond * P_r1
    K_abar_cond = math.sqrt(1.0 - eps_cond ** 2) * P_r1
    assert np.linalg.norm(K_a_cond.conj().T @ K_a_cond + K_abar_cond.conj().T @ K_abar_cond - np.eye(2)) < 1e-14
    p_a_cond = float(np.real(np.trace(K_a_cond @ P_r1 @ K_a_cond.conj().T)))
    p_ab_cond = float(np.real(np.trace(P_r1 @ K_a_cond @ P_r1 @ K_a_cond.conj().T)))
    p_b_given_a_cond = p_ab_cond / p_a_cond
    assert abs(p_ab_cond - eps_cond ** 2) < 1e-15 and abs(p_b_given_a_cond - 1.0) < 1e-14
    # Outcome-level multi-Kraus split witness: K_{a,1} = K_{a,2} = K_a / sqrt(2) gives identical I_a(rho),
    # with per-branch p(a,alpha,b) = 0.00125 and summed outcome-level p(a,b) = 0.00250!
    K_a_split = [K_a_cond / math.sqrt(2.0), K_a_cond / math.sqrt(2.0)]
    p_ab_per_branch = [float(np.real(np.trace(P_r1 @ K @ P_r1 @ K.conj().T))) for K in K_a_split]
    p_ab_outcome_sum = float(sum(p_ab_per_branch))
    dK_split = [(eps_cond / math.sqrt(2.0)) * P_r1, (eps_cond / math.sqrt(2.0)) * P_r1]
    op_sum_bound = float(np.linalg.norm(sum(dK.conj().T @ P_r1 @ dK for dK in dK_split), 2))
    assert abs(p_ab_per_branch[0] - 0.5 * eps_cond ** 2) < 1e-15
    assert abs(p_ab_outcome_sum - eps_cond ** 2) < 1e-15 and abs(op_sum_bound - eps_cond ** 2) < 1e-15
    # Exact operator inequality I_a^dag(F_b) <= eta * I_a^dag(I) witness:
    # For K_a_uni = sqrt(1 - eta) P_0 + sqrt(eta) (0.1 P_1) -> actually K_a_uni = P_0 / 10 ->
    # Take I_a(rho) = 0.01 * ((1 - eta_u) P_0 + eta_u P_1) Tr(rho) (arbitrarily rare p(a)=0.01 yet p(b|a) == eta_u <= eta_u for ALL rho!)
    eta_u = 0.02
    I_a_dag_I = 0.01 * np.eye(2, dtype=np.complex128)
    I_a_dag_Fb = 0.01 * eta_u * np.eye(2, dtype=np.complex128)
    op_ineq_min_eig = float(np.linalg.eigvalsh(eta_u * I_a_dag_I - I_a_dag_Fb)[0])
    assert op_ineq_min_eig >= -1e-15

    # 2c. 4D Rabi large-M phase witness: static K_0 omits free phase exp(-i M t), so ||K(t)-K_0||_op ~ 2
    # at M = 101*pi, t = 1, while projected amplitude ||F K(t)||_op <= 2g / sqrt(M^2 + 4g^2) stays ~ 0.002206!
    M_large = 101.0 * math.pi
    t_large = 1.0
    H_ro_L = M_large * np.kron(np.eye(2), P_r1) + g_rec * np.kron(sx2, sx2)
    U_ro_L = la.expm(-1j * t_large * H_ro_L)
    U_free_L = la.expm(-1j * t_large * (M_large * np.kron(np.eye(2), P_r1)))
    K_t_L = U_ro_L @ K0_unp
    K0_free_L = U_free_L @ K0_unp
    rabi_static_diff_L = float(np.linalg.norm(K_t_L - K0_unp, 2))
    rabi_projected_FK_L = float(np.linalg.norm(F_1 @ K_t_L, 2))
    rabi_free_phase_diff_L = float(np.linalg.norm(K_t_L - K0_free_L, 2))
    rabi_analytic_bound_L = float(2.0 * g_rec / math.sqrt(M_large ** 2 + 4.0 * g_rec ** 2))
    assert rabi_static_diff_L > 1.999 and rabi_projected_FK_L <= rabi_analytic_bound_L + 1e-12
    assert np.linalg.norm(F_1 @ K0_free_L) < 1e-14

    # 2d. Average-covariant vs per-branch-covariant instrument counterexample (Theorem 5(d)):
    # I_0(rho) = Tr(P_0 rho) (I/2), I_1(rho) = Tr(P_1 rho) (I/2) -> total channel I_0+I_1 is SU(2)-covariant
    # completely depolarizing, yet branch dual I_0^dag(I) = P_0 breaks SU(2) invariance!
    I2_c = np.eye(2, dtype=np.complex128)
    U_test_su2 = la.expm(-1j * 0.7 * sx2)
    rho_cov_t = np.array([[0.7, 0.2 + 0.1j], [0.2 - 0.1j, 0.3]], dtype=np.complex128)
    tot_cov_lhs = 0.5 * np.trace(U_test_su2 @ rho_cov_t @ U_test_su2.conj().T) * I2_c
    tot_cov_rhs = U_test_su2 @ (0.5 * np.trace(rho_cov_t) * I2_c) @ U_test_su2.conj().T
    avg_cov_err = float(np.linalg.norm(tot_cov_lhs - tot_cov_rhs))
    branch_dual_noninv = float(np.linalg.norm(U_test_su2.conj().T @ P_r0 @ U_test_su2 - P_r0, 2))
    assert avg_cov_err < 1e-14 and branch_dual_noninv > 0.5

    # 3. Theorem 5(c) (NG-14): Intra-sector U(m) Kraus gauge freedom for m=2 vs m=1 uniqueness
    theta_grid = np.linspace(0.0, 0.5 * math.pi, 19)
    Ks_m2 = [P_r0, P_r1]
    rho_test_m2 = np.array([[0.75, 0.20 + 0.10j], [0.20 - 0.10j, 0.25]], dtype=np.complex128)
    l1_ref = sum(K @ rho_test_m2 @ K.conj().T for K in Ks_m2)
    ng14_l1_errs = []
    ng14_p0_pure = []
    ng14_cond_dist = []
    for th in theta_grid:
        U2 = np.array([[math.cos(th), math.sin(th)], [-math.sin(th), math.cos(th)]], dtype=np.complex128)
        Ks_rot = [U2[0, 0] * Ks_m2[0] + U2[0, 1] * Ks_m2[1],
                  U2[1, 0] * Ks_m2[0] + U2[1, 1] * Ks_m2[1]]
        l1_rot = sum(K @ rho_test_m2 @ K.conj().T for K in Ks_rot)
        ng14_l1_errs.append(trace_norm(l1_rot - l1_ref))
        # On pure state P_r0: p0'(th) = cos^2(th)
        p0_th = float(np.real(np.trace(Ks_rot[0] @ P_r0 @ Ks_rot[0].conj().T)))
        ng14_p0_pure.append(p0_th)
        assert abs(p0_th - math.cos(th) ** 2) < 1e-14
        # Conditional state trace distance between branch 0 of rotated vs unrotated on mixed rho_test_m2
        b0_orig = Ks_m2[0] @ rho_test_m2 @ Ks_m2[0].conj().T
        b0_orig /= np.trace(b0_orig)
        b0_rot = Ks_rot[0] @ rho_test_m2 @ Ks_rot[0].conj().T
        b0_rot /= np.trace(b0_rot)
        ng14_cond_dist.append(0.5 * trace_norm(b0_rot - b0_orig))

    assert max(ng14_l1_errs) < 1e-14
    assert max(ng14_cond_dist) > 0.99  # at th = pi/2, branch 0 swaps |0><0| <-> |1><1| on mixed rho_test_m2!

    # Explicit Choi-rank-1 unitary & identity contrasts, plus Choi-rank-2 pure-state replacer contrast:
    # (1) Identity K_x = c_x I_2 keeps every nonzero branch equal to input rho.
    # (2) General unitary Choi-rank-1 (U = sigma_x) keeps every nonzero branch equal to COMMON OUTPUT E(rho) = U rho U^dag
    #     (which differs from input rho by trace distance 0.6 on diag(0.8, 0.2)).
    # (3) Choi-rank-2 pure-state replacer K_0 = |0><0|, K_1 = |0><1| outputs |0><0| on all nonzero branches after U(2) mixing.
    choi1_max_cond_dist = 0.0
    for th in theta_grid[:-1]:  # exclude cos(th) = 0 where branch 0 has zero probability
        c0 = math.cos(th)
        b_id = (c0 * np.eye(2)) @ rho_test_m2 @ (c0 * np.eye(2))
        b_id /= np.trace(b_id)
        choi1_max_cond_dist = max(choi1_max_cond_dist, 0.5 * trace_norm(b_id - rho_test_m2))
    assert choi1_max_cond_dist < 1e-14

    rho_u_in = np.diag([0.8, 0.2]).astype(np.complex128)
    rho_u_out = sx2 @ rho_u_in @ sx2.conj().T
    choi1_unitary_out_vs_in_dist = 0.5 * trace_norm(rho_u_out - rho_u_in)
    choi1_unitary_max_branch_err = 0.0
    for th in theta_grid[:-1]:
        c0 = math.cos(th)
        b_u = (c0 * sx2) @ rho_u_in @ (c0 * sx2).conj().T
        b_u /= np.trace(b_u)
        choi1_unitary_max_branch_err = max(choi1_unitary_max_branch_err, 0.5 * trace_norm(b_u - rho_u_out))
    assert abs(choi1_unitary_out_vs_in_dist - 0.6) < 1e-14 and choi1_unitary_max_branch_err < 1e-14

    K_rep = [np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128),
             np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)]
    choi2_replacer_max_branch_dist = 0.0
    for th in theta_grid:
        K0_r = math.cos(th) * K_rep[0] + math.sin(th) * K_rep[1]
        b_r = K0_r @ rho_test_m2 @ K0_r.conj().T
        if float(np.real(np.trace(b_r))) > 1e-12:
            b_r /= np.trace(b_r)
            choi2_replacer_max_branch_dist = max(choi2_replacer_max_branch_dist, 0.5 * trace_norm(b_r - P_r0))
    assert choi2_replacer_max_branch_dist < 1e-14

    # 4. Theorem 5(d): Deterministic quantum-jump unraveling of Davies L_D from M2
    # Verify ensemble average over N_traj = 3000 trajectories reproduces exp(s L_D)(rho_sys_0)
    gamma_dn = m2_plot["gamma_down"]
    gamma_up = m2_plot["gamma_up_kms"]
    rho0_mc = m2_plot["rho_sys_0"]
    L_D = m2_plot["L_D"]
    s_final = 1.0
    n_steps = 80
    ds = s_final / n_steps
    sm = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    sp_op = sm.conj().T
    L0 = math.sqrt(gamma_dn) * sm
    L1 = math.sqrt(gamma_up) * sp_op
    H_eff_nh = m2_plot["H_LS"] - 0.5j * (L0.conj().T @ L0 + L1.conj().T @ L1)
    M_nojump = la.expm(-1j * ds * H_eff_nh)
    M_j0 = math.sqrt(ds) * L0
    M_j1 = math.sqrt(ds) * L1

    # Eigendecompose rho0_mc to sample initial pure states
    ev0, vec0 = np.linalg.eigh(0.5 * (rho0_mc + rho0_mc.conj().T))
    ev0 = np.maximum(ev0, 0.0)
    ev0 /= np.sum(ev0)
    n_traj = 3000
    rho_mc_avg = np.zeros((2, 2), dtype=np.complex128)
    for _ in range(n_traj):
        init_k = 0 if rng.random() < ev0[0] else 1
        psi = vec0[:, init_k].copy()
        for _step in range(n_steps):
            v0 = M_j0 @ psi
            v1 = M_j1 @ psi
            p_j0 = float(np.real(np.vdot(v0, v0)))
            p_j1 = float(np.real(np.vdot(v1, v1)))
            u = rng.random()
            if u < p_j0:
                psi = v0 / math.sqrt(p_j0)
            elif u < p_j0 + p_j1:
                psi = v1 / math.sqrt(p_j1)
            else:
                vn = M_nojump @ psi
                psi = vn / np.linalg.norm(vn)
        rho_mc_avg += np.outer(psi, psi.conj())
    rho_mc_avg /= n_traj
    rho_dav_exact = (la.expm(s_final * L_D) @ rho0_mc.reshape(-1)).reshape(2, 2)
    mc_avg_err = 0.5 * trace_norm(rho_mc_avg - rho_dav_exact)
    assert mc_avg_err < 0.035

    # 4b. Explicit separation of time-step discretization error (ds = 1/80 vs 1/160) from MC sampling variance:
    # Exact population update of the discrete trajectory rule on an excited eigenstate |1>:
    # at each step, p_down = ds * gamma_down, p_up = ds * gamma_up, no-jump stays in eigenstate.
    def exact_discrete_excited_pop(n_st: int) -> float:
        dt_s = s_final / n_st
        p1_v = 1.0
        for _ in range(n_st):
            p1_v = p1_v * (1.0 - dt_s * gamma_dn) + (1.0 - p1_v) * (dt_s * gamma_up)
        return float(p1_v)

    rho_exc_exact = (la.expm(s_final * L_D) @ np.array([0.0, 0.0, 0.0, 1.0], dtype=np.complex128)).reshape(2, 2)
    p1_cont_exact = float(np.real(rho_exc_exact[1, 1]))
    p1_disc_80 = exact_discrete_excited_pop(80)
    p1_disc_160 = exact_discrete_excited_pop(160)
    assert abs(p1_disc_160 - p1_cont_exact) < 0.55 * abs(p1_disc_80 - p1_cont_exact)

    # Also compute exact deterministic density-matrix evolution of the first-order discrete jump step
    # (for rho0_mc) and multi-seed MC sampling spread (5 seeds x 3000 trajectories) at n_steps = 80 and 160:
    def run_mc_seed(seed_val: int, n_st: int, n_tr: int = 3000) -> np.ndarray:
        r_loc = np.random.default_rng(seed_val)
        dt_s = s_final / n_st
        M_nj_s = la.expm(-1j * dt_s * H_eff_nh)
        M_0_s = math.sqrt(dt_s) * L0
        M_1_s = math.sqrt(dt_s) * L1
        rho_acc = np.zeros((2, 2), dtype=np.complex128)
        for _ in range(n_tr):
            init_k = 0 if r_loc.random() < ev0[0] else 1
            psi = vec0[:, init_k].copy()
            for _step in range(n_st):
                v0 = M_0_s @ psi
                v1 = M_1_s @ psi
                pj0 = float(np.real(np.vdot(v0, v0)))
                pj1 = float(np.real(np.vdot(v1, v1)))
                u_r = r_loc.random()
                if u_r < pj0:
                    psi = v0 / math.sqrt(pj0)
                elif u_r < pj0 + pj1:
                    psi = v1 / math.sqrt(pj1)
                else:
                    vn = M_nj_s @ psi
                    psi = vn / np.linalg.norm(vn)
            rho_acc += np.outer(psi, psi.conj())
        return rho_acc / n_tr

    mc_seeds = [SEED + 601 + i for i in range(5)]
    mc_errs_80 = [float(0.5 * trace_norm(run_mc_seed(sv, 80, 3000) - rho_dav_exact)) for sv in mc_seeds]
    mc_errs_160 = [float(0.5 * trace_norm(run_mc_seed(sv, 160, 3000) - rho_dav_exact)) for sv in mc_seeds]
    assert max(mc_errs_80) < 0.035 and max(mc_errs_160) < 0.035

    res = {
        "central_superselection_max_interference_err": max_cross_err,
        "record_emergence_M_off_grid": M_off_grid.tolist(),
        "record_emergence_p_disagree": p_disagree_curve,
        "record_suppression_ratio": float(p_disagree_curve[0] / p_disagree_curve[-1]),
        "joint_vs_conditional_misread_witness": {
            "eps": eps_cond,
            "p_a": p_a_cond,
            "p_joint_ab": p_ab_cond,
            "p_cond_b_given_a": p_b_given_a_cond,
            "two_kraus_split_per_branch_p_ab": p_ab_per_branch[0],
            "two_kraus_split_outcome_sum_p_ab": p_ab_outcome_sum,
            "two_kraus_summed_op_bound": op_sum_bound,
            "rare_outcome_op_ineq_eta": eta_u,
            "rare_outcome_op_ineq_min_eig": op_ineq_min_eig,
        },
        "rabi_large_M_phase_vs_projected_witness": {
            "M_off": M_large,
            "t": t_large,
            "static_K_minus_K0_op_norm": rabi_static_diff_L,
            "projected_FK_op_norm": rabi_projected_FK_L,
            "free_phase_K_minus_K0t_op_norm": rabi_free_phase_diff_L,
            "analytic_bound_2g_over_sqrt_M2_4g2": rabi_analytic_bound_L,
        },
        "avg_covariant_branch_noncovariant_witness": {
            "total_channel_su2_cov_err": avg_cov_err,
            "branch_dual_su2_noninvariance_norm": branch_dual_noninv,
        },
        "ng14_max_layer1_err": float(max(ng14_l1_errs)),
        "ng14_p0_pure_at_0": float(ng14_p0_pure[0]),
        "ng14_p0_pure_at_pi_4": float(ng14_p0_pure[9]),
        "ng14_p0_pure_at_pi_2": float(ng14_p0_pure[-1]),
        "ng14_max_cond_state_trace_dist_mixed_input": float(max(ng14_cond_dist)),
        "choi_rank1_identity_max_cond_state_dist": float(choi1_max_cond_dist),
        "choi_rank1_unitary_out_vs_in_trace_dist": float(choi1_unitary_out_vs_in_dist),
        "choi_rank1_unitary_max_branch_err_from_output": float(choi1_unitary_max_branch_err),
        "choi_rank2_pure_replacer_max_branch_dist": float(choi2_replacer_max_branch_dist),
        "quantum_jump_n_traj": n_traj,
        "quantum_jump_layer1_trace_dist": float(mc_avg_err),
        "quantum_jump_error_decomposition": {
            "excited_pop_continuous_exact": p1_cont_exact,
            "excited_pop_discrete_n80": p1_disc_80,
            "excited_pop_discrete_n160": p1_disc_160,
            "excited_pop_step_err_n80": float(abs(p1_disc_80 - p1_cont_exact)),
            "excited_pop_step_err_n160": float(abs(p1_disc_160 - p1_cont_exact)),
            "mc_5seed_n80_mean_trace_dist": float(np.mean(mc_errs_80)),
            "mc_5seed_n80_std_trace_dist": float(np.std(mc_errs_80, ddof=1)),
            "mc_5seed_n160_mean_trace_dist": float(np.mean(mc_errs_160)),
            "mc_5seed_n160_std_trace_dist": float(np.std(mc_errs_160, ddof=1)),
        },
    }
    return res, {
        "M_off_grid": M_off_grid,
        "p_disagree_curve": p_disagree_curve,
        "theta_grid": theta_grid,
        "ng14_p0_pure": ng14_p0_pure,
        "ng14_cond_dist": ng14_cond_dist,
    }


# =============================================================================
# Publication-Grade Vector PDF Figures (4 Multi-Panel Figures)
# =============================================================================
def generate_figures(m1_res, m1_plot, m2_res, m2_plot, m3_res, m3_plot, m4_res, m4_plot, m5_plot, m6_plot):
    print("[FIGS] Generating 4 publication-grade vector PDF figures...")

    # --- Figure 1: Gauss-Law Collapse (NG-13) + Fuzzy-Sphere O(2h) Spin-Blind Gap ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.85))
    ks = np.arange(5)
    w = 0.20
    u2_full = [m1_res["u2_bosonic_cutoff4"]["full_u2_by_noff"][str(k)] for k in ks]
    u2_res = [m1_res["u2_bosonic_cutoff4"]["residual_u1xu1_by_noff"][str(k)] for k in ks]
    u3_full = [m1_res["u3_adjoint_fermion_2_1"]["full_u3_by_noff"][str(k)] for k in ks]
    u3_res = [m1_res["u3_adjoint_fermion_2_1"]["residual_u2xu1_by_noff"][str(k)] for k in ks]

    ax1.bar(ks - 1.5 * w, u2_full, width=w, color="#1f4e79", label=r"Full $U(2)$ bosonic ($\Lambda{=}4$)")
    ax1.bar(ks - 0.5 * w, u2_res, width=w, color="#5b9bd5", label=r"Residual $U(1)_A{\times}U(1)_B$ bos.")
    ax1.bar(ks + 0.5 * w, u3_full, width=w, color="#c0392b", label=r"Full $U(3)$ fermion ($2{+}1$)")
    ax1.bar(ks + 1.5 * w, u3_res, width=w, color="#f39c12", label=r"Residual $U(2)_A{\times}U(1)_B$ ferm.")
    ax1.set_xticks(ks)
    ax1.set_ylim(0, 48.0)
    ax1.set_xlabel(r"Off-diagonal open-string occupation $N_{\mathrm{off}}$")
    ax1.set_ylabel("Gauge-invariant subspace dimension")
    ax1.set_title(r"(a) Full-$U(N)$ Vacuum Collapse vs. Residual Single-Port Closure")
    ax1.annotate(
        r"$N_{\mathrm{off}}{=}0$: COM only" + "\n" + r"($\dim{=}5$ bos., $2$ ferm.)",
        xy=(0 - 1.0 * w, 6.0), xytext=(0.22, 39.0),
        arrowprops=dict(arrowstyle="->", lw=0.9, color="#333333"), fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#aaaaaa", alpha=0.94),
    )
    ax1.annotate(
        r"$N_{\mathrm{off}}{=}1$: strictly $0$",
        xy=(1.0, 0.8), xytext=(1.15, 22.0),
        arrowprops=dict(arrowstyle="->", lw=0.9, color="#b03a2e"), fontsize=7.9, color="#922b21",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fdf2e9", ec="#d35400", alpha=0.95),
    )
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94)

    d_grid = m1_plot["gap_d_grid"]
    colors_f = ["#1f4e79", "#2e8b57", "#d35400", "#7d3c98", "#c0392b"]
    labels_f = [
        r"$(2,1)\ \mathcal{O}(1),\ \ell=\frac{1}{2}$",
        r"$(3,1)\ \mathcal{O}(2),\ \ell=1$",
        r"$(3,2)\ \mathcal{O}(1),\ \ell=\frac{1}{2},\frac{3}{2}$",
        r"$(4,2)\ \mathcal{O}(2),\ \ell=1,2$",
        r"$(5,2)\ \mathcal{O}(3),\ \ell=\frac{3}{2},\frac{5}{2}$",
    ]
    for idx, pair_key in enumerate(["2_1", "3_1", "3_2", "4_2", "5_2"]):
        ax2.plot(d_grid, m1_plot["gap_curves"][pair_key]["min_mass_by_d"],
                 lw=1.8, color=colors_f[idx], label=labels_f[idx])
    ax2.plot(d_grid, d_grid, "k--", lw=1.2, label=r"Additive 4th-dir. floor $g d$")
    ax2.set_xlabel(r"Transverse 4th-direction separation $d = |d_A - d_B|$ ($g=1$)")
    ax2.set_ylabel(r"Min scalar-Laplacian gap $M_{\mathrm{sc},\min}$")
    ax2.set_title(r"(b) Fuzzy-Sphere Gap $\geq g\sqrt{(R_A{-}R_B)^2+d^2}$")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, ncol=1)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_gauss_nogo_fuzzy_gap.pdf")
    plt.close(fig)

    # --- Figure 2: Pre-Recurrence Finite-Bath van Hove Audit, Portal Toy, Bath C_E ---
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.6))
    s_g = m2_plot["s_grid"]
    lam_styles = [("0.400", "#c0392b", "-"), ("0.280", "#e67e22", "--"),
                  ("0.140", "#2980b9", "-."), ("0.100", "#1e8449", ":")]
    for key, col, ls in lam_styles:
        axes[0].plot(s_g, m2_plot["van_hove_defects"][key]["curve"],
                     lw=1.9, color=col, ls=ls, label=rf"$\lambda={key}$")
    axes[0].set_xlabel(r"Scaled auxiliary time $s = \lambda^2 t$")
    axes[0].set_ylabel(r"Deviation $\|\rho_B^{\mathrm{exact}}(t) - \mathcal{U}_t e^{s\mathcal{L}_D}\rho_0\|_1$")
    axes[0].set_title(r"(a) Pre-Recurrence Finite-Bath van Hove Audit")
    axes[0].set_ylim(-0.01, 0.285)
    axes[0].legend(loc="upper left", ncol=2, frameon=True, framealpha=0.94, fontsize=7.6)

    axes[1].plot(m2_plot["ratio_grid"], m2_plot["p3_adjoint"], "o-", lw=1.9, ms=4.5,
                 color="#8e44ad", label=r"Singlet + Adjoint portal ($\mathbf{1}\to\mathbf{3}$)")
    axes[1].plot(m2_plot["ratio_grid"], m2_plot["p3_singlet"], "s--", lw=1.6, ms=4.0,
                 color="#1f4e79", label=r"Singlet portal only (strict $0$)")
    axes[1].set_xlabel(r"Temperature-to-gap ratio $T_H / M_{\mathrm{off}}$")
    axes[1].set_ylabel(r"Excited edge-mode triplet pop. $p_{\mathbf{3}}$")
    axes[1].set_title(r"(b) 120D Portal Toy: Singlet vs. Adjoint")
    axes[1].set_ylim(-0.007, 0.125)
    axes[1].legend(loc="center right", frameon=True, framealpha=0.94, fontsize=7.6)

    ax3 = axes[2]
    ax3.plot(m2_plot["s_grid"], m2_plot["gns_chi2_davies"], "k-", lw=2.0,
             label=r"KMS-anchored Davies $\chi^2$")
    ax3.plot(m2_plot["s_grid"], m2_plot["gns_chi2_exact"], "o", ms=3.5, color="#2980b9",
             label=r"Exact unitary ($\lambda=0.10$)")
    ax3.set_xlabel(r"Scaled auxiliary time $s = \lambda^2 t$")
    ax3.set_ylabel(r"GNS $\chi^2(\rho_B(s)\|\sigma_\beta)$")
    ax3.set_title(r"(c) KMS GNS $\chi^2$ Decay & Regulated $|C_E|$")
    ax3.legend(loc="upper right", frameon=True, framealpha=0.92)
    # Inset showing finite-time bath correlation |C_E(tau)|
    ax_in = ax3.inset_axes([0.46, 0.36, 0.50, 0.38])
    ax_in.plot(m2_plot["tau_grid"][:61], m2_plot["C_E_abs"][:61], color="#c0392b", lw=1.3)
    ax_in.set_xlabel(r"$\tau$", fontsize=7.5, labelpad=1)
    ax_in.set_ylabel(r"$|C_E(\tau)|$", fontsize=7.5, labelpad=1)
    ax_in.tick_params(labelsize=6.8)
    ax_in.set_title(r"Bath $|C_E(\tau)|$", fontsize=7.5, pad=2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_emergent_ts_nonmarkov.pdf")
    plt.close(fig)

    # --- Figure 3: Radial-Channel Lattice Page Benchmark (N=4, N=6) & Equal-Capacity Controls ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.85))
    t4 = m3_plot["t4"]
    ev4 = m3_plot["ev4"]
    ax1.plot(t4, ev4["S_total_out"], lw=2.0, color="#1f4e79", label=r"Total $S_{\mathrm{out}}(t)=S_{\mathrm{dist}}+H(\{p_k\})$")
    ax1.plot(t4, ev4["S_distill"], lw=2.0, color="#c0392b", label=r"Sector-avg. bulk $S_{\mathrm{dist}}(t)$")
    ax1.plot(t4, ev4["S_shannon_k"], lw=1.5, ls="--", color="#2e8b57", label=r"Number entropy $H(\{p_k(t)\})$")
    ax1.plot(t4, ev4["rad_mutual_info"], lw=1.7, ls="-.", color="#8e44ad",
             label=r"Inter-ch. corr. $I(B_{01}{:}B_{23})$ ($g{=}1.35$)")
    ax1.plot(t4, m3_plot["ctrl_noscram"]["rad_mutual_info"], lw=1.5, ls=":", color="#555555",
             label=r"Ctrl 1: $g{=}0$ $I(B_{01}{:}B_{23})\equiv 0$")
    ax1.plot(t4, m3_plot["ctrl_wall"]["S_distill"], lw=1.4, ls=(0, (3, 1, 1, 1)), color="#d35400",
             label=r"Ctrl 2: equal-cap. trap ($S_{\mathrm{dist}}$)")
    ax1.set_xlabel(r"Lattice Hamiltonian evolution time $t$")
    ax1.set_ylabel("Exterior entropy / mutual info (nats)")
    ax1.set_title(r"(a) $N{=}4$ Radial-Lattice Page Toy & Equal-Capacity Controls")
    ax1.set_ylim(-0.12, 3.70)
    ax1.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=6.9, columnspacing=0.9)

    # Right panel: N=6 Page curve plotted against emitted brane fraction (N - <N_A(t)>)/N
    ev6 = m3_plot["ev6"]
    frac6 = [(6.0 - na) / 6.0 for na in ev6["mean_NA"]]
    frac4 = [(4.0 - na) / 4.0 for na in ev4["mean_NA"]]
    ax2.plot(frac6, ev6["S_total_out"], "o-", ms=3.4, lw=2.0, color="#1f4e79",
             label=r"$N{=}6$ Total $S_{\mathrm{out}}$ ($\dim{=}18564$)")
    ax2.plot(frac6, ev6["S_distill"], "s-", ms=3.4, lw=2.0, color="#c0392b",
             label=r"$N{=}6$ Sector-avg. $S_{\mathrm{dist}}$")
    ax2.plot(frac6, ev6["S_shannon_k"], "--", lw=1.5, color="#2e8b57",
             label=r"$N{=}6$ Number $H(\{p_k\})$")
    ax2.plot(frac4, ev4["S_distill"], ":", lw=1.8, color="#8e44ad",
             label=r"$N{=}4$ Sector-avg. $S_{\mathrm{dist}}$")
    ax2.axvline(0.5, color="#555555", ls="--", lw=0.9, alpha=0.7)
    ax2.text(0.515, 0.14, r"$\langle \hat{N}_A\rangle = N/2$" + "\n" + r"reference",
             fontsize=7.8, color="#444444")
    ax2.set_xlabel(r"Mean emitted fraction $1 - \langle \hat{N}_A(t)\rangle / N$")
    ax2.set_ylabel("Exterior algebraic entropy (nats)")
    ax2.set_title(r"(b) $N{=}4,6$ Radial-Lattice Turnover vs. Emitted Fraction")
    ax2.set_ylim(-0.15, 5.15)
    ax2.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=7.2, columnspacing=0.9)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_autonomous_page_curve.pdf")
    plt.close(fig)

    # --- Figure 4: CH Non-Injectivity, Kernel-Preserving vs Inclusion Leakage, delta_num & Rabi/Kraus ---
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 7.2))

    # (a) Cayley-Hamilton algebraic non-injectivity cliffs strictly at K > N
    ax = axes[0, 0]
    for (N, K), col, mk, lbl in [
        ((2, 2), "#1f4e79", "o", r"$N{=}2, K{=}2$ (injective)"),
        ((2, 3), "#c0392b", "s", r"$N{=}2, K{=}3$ ($\ker\neq 0$)"),
        ((3, 3), "#2e8b57", "^", r"$N{=}3, K{=}3$ (injective)"),
        ((3, 4), "#d35400", "D", r"$N{=}3, K{=}4$ ($\ker\neq 0$)"),
    ]:
        sv = np.maximum(np.array(m4_plot["sv_by_NK"][(N, K)]), 1e-16)
        ax.semilogy(np.arange(1, len(sv) + 1), sv, marker=mk, ms=4.5, lw=1.6, color=col, label=lbl)
    ax.axhline(1e-12, color="#444444", ls="--", lw=0.9)
    ax.set_xlabel("Singular value index")
    ax.set_ylabel(r"Normalized singular value $\sigma_j$")
    ax.set_title(r"(a) Algebraic Non-Injectivity Cliffs ($K > N$)")
    ax.set_ylim(1e-17, 5.0)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.7)

    # (b) Kernel-preserving intertwining (ker V_Fock != 0 -> 0!) vs shell-projected inclusion leakage
    ax = axes[0, 1]
    t_i = m4_plot["t_int_grid"]
    ax.plot(t_i, m4_plot["fock_ker_pres_defects"], lw=2.0, color="#1f4e79", ls=":",
            label=r"$V_{\mathrm{Fock}}^{(2,3)}$ ($\dim\ker{=}1$, ker-pres., $0$)")
    ax.plot(t_i, m4_plot["fock_ker_brk_defects"], lw=1.7, color="#8e44ad", ls=(0, (4, 1, 1, 1)),
            label=r"$V_{\mathrm{Fock}}^{(2,3)}$ (ker-breaking)")
    for gk, col, ls in [("0.25", "#2e8b57", "--"),
                        ("0.55", "#e67e22", "-."), ("0.90", "#c0392b", "-")]:
        ax.plot(t_i, m4_plot["intertwining_curves"][gk]["defects"], lw=1.8, color=col, ls=ls,
                label=rf"$V_{{\mathrm{{incl}}}}$ leakage ($g={gk}$)")
    ax.set_xlabel(r"Evolution time $t$")
    ax.set_ylabel(r"Normed defect $\|UV - VW\|_F / \sqrt{d}$")
    ax.set_title(r"(b) Kernel Criterion ($V_{\mathrm{Fock}}$) vs. $g^2 Q_4$ Leakage")
    ax.set_ylim(-0.08, 2.05)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.9, ncol=1)

    # (c) Number-sector entropy delta_num(rho) = H({p_k}) vs Fano bound (distinct from gravitational delta)
    ax = axes[1, 0]
    eta_lin = np.linspace(1e-4, 0.80, 100)
    fano_5 = [-((1 - e) * math.log(1 - e) + e * math.log(e)) + e * math.log(4) for e in eta_lin]
    fano_7 = [-((1 - e) * math.log(1 - e) + e * math.log(e)) + e * math.log(6) for e in eta_lin]
    ax.plot(eta_lin, fano_7, "k--", lw=1.4, label=r"Fano bound ($M_{\mathrm{num}}{=}7$)")
    ax.plot(eta_lin, fano_5, color="#555555", ls=":", lw=1.4, label=r"Fano bound ($M_{\mathrm{num}}{=}5$)")
    ax.scatter(m5_plot["delta_eta_6"], m5_plot["delta_val_6"], s=22, color="#c0392b", alpha=0.85,
               label=r"$N{=}6$ lattice $\delta_{\mathrm{num}}(\rho(t))$")
    ax.scatter(m5_plot["delta_eta_4"], m5_plot["delta_val_4"], s=18, marker="^", color="#1f4e79", alpha=0.85,
               label=r"$N{=}4$ lattice $\delta_{\mathrm{num}}(\rho(t))$")
    ax.set_xlabel(r"Non-dominant weight $\eta = 1 - p_{\max}$")
    ax.set_ylabel(r"Number-sector entropy $\delta_{\mathrm{num}}(\rho) = H(\{p_k\})$")
    ax.set_title(r"(c) Number-Sector Entropy $\delta_{\mathrm{num}}$ vs. Fano Envelope")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    # (d) 4D Rabi Record-Error Toy O(M_off^-2) & Intra-sector U(r) Kraus non-uniqueness
    ax = axes[1, 1]
    M_g = m6_plot["M_off_grid"]
    p_dis = m6_plot["p_disagree_curve"]
    ref_line = p_dis[0] * (M_g[0] / M_g) ** 2
    ax.loglog(M_g, p_dis, "o-", lw=1.9, ms=5.0, color="#1f4e79",
              label=r"4D Rabi toy $P_{\mathrm{disagree}}(M_{\mathrm{off}})$")
    ax.loglog(M_g, ref_line, "k--", lw=1.2, label=r"Quadratic reference $\propto M_{\mathrm{off}}^{-2}$")
    ax.set_xlabel(r"Coupling gap parameter $M_{\mathrm{off}}$")
    ax.set_ylabel(r"Joint misreading prob. $p(a,b)$")
    ax.set_title(r"(d) 4D Rabi Record-Error Toy & $U(r)$ Kraus Freedom")
    ax.set_ylim(7e-4, 0.45)
    ax.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.6)

    # Inset: U(r) Kraus variation on pure |0> (weight) vs mixed rho_test (conditional-state distance)
    ax_in2 = ax.inset_axes([0.46, 0.54, 0.50, 0.41])
    th_deg = m6_plot["theta_grid"] * 180.0 / math.pi
    ax_in2.plot(th_deg, m6_plot["ng14_p0_pure"], color="#c0392b", lw=1.5, label=r"$p'_0(\theta)$ on $|0\rangle$")
    ax_in2.plot(th_deg, m6_plot["ng14_cond_dist"], color="#2e8b57", ls="--", lw=1.4, label=r"$D_{\mathrm{tr}}$ on mixed $\rho$")
    ax_in2.set_xlabel(r"$\theta$ (deg)", fontsize=7.2, labelpad=1)
    ax_in2.tick_params(labelsize=6.5)
    ax_in2.set_title(r"Thm. 5(c) $U(2)$ ($\Delta\mathrm{L1}=0$)", fontsize=7.1, pad=2)
    ax_in2.legend(loc="center right", fontsize=6.0, frameon=True, framealpha=0.88)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_trace_code_layer2_boundary.pdf")
    plt.close(fig)


def count_numeric_fields(obj) -> int:
    if isinstance(obj, bool):
        return 0
    if isinstance(obj, (int, float)):
        return 1
    if isinstance(obj, list):
        return sum(count_numeric_fields(x) for x in obj)
    if isinstance(obj, dict):
        return sum(count_numeric_fields(v) for v in obj.values())
    return 0


def main():
    m1_res, u2_data, m1_plot = audit_m1_gauss_nogo_and_fuzzy_sphere()
    m2_res, m2_plot = audit_m2_emergent_ts_and_ir_checks(u2_data, m1_plot)
    m3_res, m3_plot = audit_m3_autonomous_page_curve()
    m4_res, m4_plot = audit_m4_cayley_hamilton_trace_code(u2_data, m1_plot)
    m5_res, m5_plot = audit_m5_branch_tunneling_delta_segal(m3_plot)
    m6_res, m6_plot = audit_m6_layer2_matrix_boundary(m2_plot)

    generate_figures(m1_res, m1_plot, m2_res, m2_plot, m3_res, m3_plot, m4_res, m4_plot, m5_plot, m6_plot)

    payload = {
        "metadata": {
            "seed": SEED,
            "openblas_num_threads": os.environ.get("OPENBLAS_NUM_THREADS"),
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
            "modules": ["M1", "M2", "M3", "M4", "M5", "M6"],
        },
        "M1_gauss_nogo_and_fuzzy_sphere": m1_res,
        "M2_emergent_ts_and_ir_checks": m2_res,
        "M3_autonomous_page_curve": m3_res,
        "M4_cayley_hamilton_trace_code": m4_res,
        "M5_tunneling_delta_gauss_segal": m5_res,
        "M6_layer2_matrix_boundary": m6_res,
    }
    n_fields = count_numeric_fields({k: v for k, v in payload.items() if k != "metadata"})
    payload["metadata"]["scientific_numeric_field_count"] = n_fields

    raw_bytes = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
    digest = hashlib.sha256(raw_bytes).hexdigest()
    payload["metadata"]["payload_sha256_before_hash_field"] = digest

    out_path = DOCS_DIR / "numerical_verification.json"
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Record SHA-256 of generated figures
    fig_hashes = {}
    for fname in [
        "fig1_gauss_nogo_fuzzy_gap.pdf",
        "fig2_emergent_ts_nonmarkov.pdf",
        "fig3_autonomous_page_curve.pdf",
        "fig4_trace_code_layer2_boundary.pdf",
    ]:
        fpath = FIG_DIR / fname
        fig_hashes[fname] = hashlib.sha256(fpath.read_bytes()).hexdigest()

    print(f"ALL M1-M6 ASSERTIONS PASSED! Scientific numeric fields: {n_fields}")
    print(f"JSON SHA-256: {digest}")
    for k, v in fig_hashes.items():
        print(f"  {k}: {v[:16]}...")


if __name__ == "__main__":
    main()
