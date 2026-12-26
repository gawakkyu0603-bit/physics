#!/usr/bin/env python3
"""
Deterministic verification suite 02 (Section 2.2):
Unified general finite K >= 3 (K = 3, 4, 5, 6) multi-overlap causal diamond gluing
on the single bare 16F BFSS platform:
  1. Fuzzy sphere S^2_N three-layer contrast (Halmos corner ringing & analyticity-trap
     collapse vs Halperin intersection convergence vs bounded rational resolvent window
     F_{D_i}^{rat} with exact general-K (K = 3, 4, 5, 6) permutation holonomy bound &
     O(1/N^2) squared-L^2 closure + 1D thermal spectral-density proxy verifying rational
     gamma_rat ~ 1/2 < 1 Krein-Szego compatibility vs Gaussian gamma_gau ~ 1 NC).
  2. 2-matrix SU(2) supersymmetric-inspired truncated singlet model (continuum 4-SUSY
     parent with harmonic IR mass, Fock cutoff n_max=5, and even fermion parity P_F=+1
     breaking exact SUSY; dim=34): Page-Wootters relational Dirac windows, positive-sign
     FFT K=3,4,5,6 WDW/QRF cocycles vs NC-WrongFFTSign, general-K telescoping finite-window
     projection-defect identity + K=3 zero-commutator nonzero-projection-defect regressions,
     and algebraic zero-sum clock-coupling O(kappa_G^2) BCH holonomy.
  3. General-K (K = 3, 4, 5, 6) multi-junction corner Sigma_{1..K}: exact Hodge first-
     Betti separation b_1(K_K) = C(K-1, 2) and b_1(C_K) = 1 (Gauss conservation vs
     circulating Wilson loops), minimal corner edge-mode repair vs unbreakable exterior
     Gauss & circulating-loop No-Go across d_edge in {1, 2, 4, 8}.
  4. Canonical H_A(2) (x) H_sing^{(+)}(34) infalling-qubit Petz recovery sweep
     and Quantum Singleton firewall (d_B/d_A = 17): exact compressed quadratic
     operators P X_i X_j P (with top-shell boundary correction norm 2.5) alongside
     compressed-product (P X_i P)(P X_j P) across d_code in {2, 8, 16, 20, 28} at t = 4.5
     and t = 2*pi, plus multi-time uncoupled control I_A (x) U_B (F_e = 1/4 at all t).
  5. Independent Bogoliubov-Duhamel 4-point spectral cumulant vs 60-digit Frechet
     f_N'''' identity, K=3 direct-integral thermal bundle, and interacting multi-time
     free-probability ETH 4-point OTOC vs NC-IntegrableHORevival.

Pure ASCII, pure LF, stdout-only JSON, zero inline asserts, zero AST literal bools.
"""

from __future__ import annotations

import os

for _v in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_v, "1")

import json
import math
import mpmath as mp
import numpy as np
from scipy import linalg as sla


def round_up(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.ceil(float(val) * scale) / scale)


def round_down(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.floor(float(val) * scale) / scale)


def _su2_irrep(n_dim: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    j = 0.5 * (n_dim - 1)
    m = np.arange(j, -j - 0.5, -1.0)
    j3 = np.diag(m).astype(np.complex128)
    off = np.sqrt(j * (j + 1.0) - m[:-1] * m[1:])
    jp = np.diag(off, 1).astype(np.complex128)
    jm = jp.conj().T
    return 0.5 * (jp + jm), -0.5j * (jp - jm), j3


def _thermal_spectral_1d_log_sym(
    omega: float, beta: float, a_param: float, kind: str
) -> float:
    q_center = max(0.5, (beta * omega * omega) ** 0.25)
    q_grid = np.geomspace(max(1e-4, q_center * 1e-3), q_center * 1e3, 1000)
    dq = np.diff(q_grid)
    q_mid = 0.5 * (q_grid[:-1] + q_grid[1:])
    if kind == "rational":
        log_ohat2 = 2.0 * math.log(math.pi / a_param) - 2.0 * a_param * q_mid
    else:
        log_ohat2 = math.log(math.pi / a_param) - (q_mid * q_mid) / (2.0 * a_param)
    half_bw = 0.5 * beta * omega
    log_cosh = half_bw + math.log1p(math.exp(-2.0 * half_bw)) - math.log(2.0)
    log_int = (
        log_cosh
        + log_ohat2
        - beta * (0.5 * (omega * omega) / (q_mid * q_mid) + 0.125 * q_mid * q_mid)
        + np.log(dq / (2.0 * math.pi * q_mid))
    )
    m_max = float(np.max(log_int))
    return m_max + math.log(float(np.sum(np.exp(log_int - m_max))))


def _build_su2_d2_4susy_singlet(
    n_max: int = 5, g_ym: float = 0.65, omega_ho: float = 1.0
) -> dict[str, object]:
    bos_states: list[tuple[int, ...]] = []

    def gen(idx: int, rem: int, cur: list[int]) -> None:
        if idx == 5:
            for k in range(rem + 1):
                bos_states.append(tuple(cur + [k]))
            return
        for k in range(rem + 1):
            gen(idx + 1, rem - k, cur + [k])

    gen(0, n_max, [])
    nb = len(bos_states)
    st_idx = {s: i for i, s in enumerate(bos_states)}
    a_ops = [np.zeros((nb, nb), dtype=np.complex128) for _ in range(6)]
    for i_s, st in enumerate(bos_states):
        for k in range(6):
            if st[k] > 0:
                nxt = list(st)
                nxt[k] -= 1
                a_ops[k][st_idx[tuple(nxt)], i_s] = math.sqrt(float(st[k]))

    sq2 = math.sqrt(2.0)
    x_bos = [(a_ops[k] + a_ops[k].conj().T) / (sq2 * math.sqrt(omega_ho)) for k in range(6)]

    nf = 8
    c_ops = [np.zeros((nf, nf), dtype=np.complex128) for _ in range(3)]
    for mask in range(nf):
        for a in range(3):
            if (mask >> a) & 1:
                parity = bin(mask & ((1 << a) - 1)).count("1")
                c_ops[a][mask ^ (1 << a), mask] = -1.0 if (parity % 2 == 1) else 1.0
    psi1 = [(c_ops[a] + c_ops[a].conj().T) / sq2 for a in range(3)]
    psi2 = [-1j * (c_ops[a] - c_ops[a].conj().T) / sq2 for a in range(3)]

    eps = (
        (0, 1, 2, 1.0),
        (1, 2, 0, 1.0),
        (2, 0, 1, 1.0),
        (0, 2, 1, -1.0),
        (2, 1, 0, -1.0),
        (1, 0, 2, -1.0),
    )
    g_bos = [np.zeros((nb, nb), dtype=np.complex128) for _ in range(3)]
    g_ferm = [np.zeros((nf, nf), dtype=np.complex128) for _ in range(3)]
    for a, b, c, sgn in eps:
        g_bos[a] += -1j * sgn * (a_ops[b].conj().T @ a_ops[c] + a_ops[3 + b].conj().T @ a_ops[3 + c])
        g_ferm[a] += -1j * sgn * (c_ops[b].conj().T @ c_ops[c])

    l12_bos = np.zeros((nb, nb), dtype=np.complex128)
    l12_ferm = np.zeros((nf, nf), dtype=np.complex128)
    for a in range(3):
        l12_bos += -1j * (a_ops[a].conj().T @ a_ops[3 + a] - a_ops[3 + a].conj().T @ a_ops[a])
        l12_ferm += 0.5j * (psi1[a] @ psi2[a])

    pf_diag = [1 if (bin(m).count("1") % 2 == 0) else -1 for m in range(nf)]
    f_even = [m for m in range(nf) if pf_diag[m] == 1]
    l12_fe = l12_ferm[np.ix_(f_even, f_even)]
    ev_lf, u_lf = sla.eigh(0.5 * (l12_fe + l12_fe.conj().T))
    lf_int = [int(round(4.0 * float(x))) for x in ev_lf]
    gf_rot = [u_lf.conj().T @ g_ferm[a][np.ix_(f_even, f_even)] @ u_lf for a in range(3)]

    sing_cols: list[np.ndarray] = []
    dim_tot = nb * nf
    for n_sh in range(n_max + 1):
        b_idx = [i for i, st in enumerate(bos_states) if sum(st) == n_sh]
        l12_b = l12_bos[np.ix_(b_idx, b_idx)]
        ev_lb, u_lb = sla.eigh(0.5 * (l12_b + l12_b.conj().T))
        lb_int = [int(round(4.0 * float(x))) for x in ev_lb]
        gb_rot = [u_lb.conj().T @ g_bos[a][np.ix_(b_idx, b_idx)] @ u_lb for a in range(3)]
        by_m: dict[int, list[tuple[int, int]]] = {}
        for ib_r, mb in enumerate(lb_int):
            for if_r, mf in enumerate(lf_int):
                by_m.setdefault(mb + mf, []).append((ib_r, if_r))
        for _, prs in sorted(by_m.items()):
            dm = len(prs)
            ib_arr = np.array([p[0] for p in prs], dtype=int)
            if_arr = np.array([p[1] for p in prs], dtype=int)
            cas_m = np.zeros((dm, dm), dtype=np.complex128)
            for a in range(3):
                ga_m = (
                    gb_rot[a][np.ix_(ib_arr, ib_arr)] * (if_arr[:, None] == if_arr[None, :])
                    + (ib_arr[:, None] == ib_arr[None, :]) * gf_rot[a][np.ix_(if_arr, if_arr)]
                )
                cas_m += ga_m @ ga_m
            ev_c, u_c = sla.eigh(0.5 * (cas_m + cas_m.conj().T))
            for k_c in range(dm):
                if float(ev_c[k_c]) < 1e-8:
                    vec = np.zeros((nb, nf), dtype=np.complex128)
                    for idx_p, (ib_r, if_r) in enumerate(prs):
                        amp = u_c[idx_p, k_c]
                        if abs(amp) > 1e-15:
                            vec[np.ix_(b_idx, f_even)] += amp * np.outer(u_lb[:, ib_r], u_lf[:, if_r])
                    sing_cols.append(vec.reshape(dim_tot))

    v_sing = np.column_stack(sing_cols)
    v_sing, _ = sla.qr(v_sing, mode="economic")
    d_s = v_sing.shape[1]

    def proj_kron(b_op: np.ndarray, f_op: np.ndarray) -> np.ndarray:
        # Project (b_op (x) f_op) onto V_sing without allocating (dim_tot x dim_tot)
        out = np.zeros((dim_tot, d_s), dtype=np.complex128)
        for j in range(d_s):
            mat = v_sing[:, j].reshape(nb, nf)
            out[:, j] = (b_op @ mat @ f_op.T).reshape(dim_tot)
        res = v_sing.conj().T @ out
        return 0.5 * (res + res.conj().T)

    i_b = np.eye(nb, dtype=np.complex128)
    i_f = np.eye(nf, dtype=np.complex128)
    h_ho_b = np.diag([omega_ho * (float(sum(st)) + 3.0) for st in bos_states]).astype(np.complex128)
    h_ho = proj_kron(h_ho_b, i_f)
    r2_b = sum(x @ x for x in x_bos)
    r2_s = proj_kron(r2_b, i_f)
    q_plus_b = sum(x_bos[a] @ x_bos[a] - x_bos[3 + a] @ x_bos[3 + a] for a in range(3))
    q_cross_b = sum(x_bos[a] @ x_bos[3 + a] + x_bos[3 + a] @ x_bos[a] for a in range(3))
    q_plus = proj_kron(q_plus_b, i_f)
    q_cross = proj_kron(q_cross_b, i_f)

    # Exact top-shell boundary correction P X_i (1 - P) X_j P = (1 / (2 omega_ho)) P_nmax (delta_ij + a_j^dag a_i) P_nmax
    # Cross-checked against direct extended-shell (n <= n_max + 1) matrix multiplication.
    p_top = np.diag([1.0 if sum(st) == n_max else 0.0 for st in bos_states]).astype(np.complex128)
    dq_plus_an_b = (0.5 / omega_ho) * (
        p_top
        @ sum(a_ops[a].conj().T @ a_ops[a] - a_ops[3 + a].conj().T @ a_ops[3 + a] for a in range(3))
        @ p_top
    )
    dq_cross_an_b = (0.5 / omega_ho) * (
        p_top
        @ sum(a_ops[3 + a].conj().T @ a_ops[a] + a_ops[a].conj().T @ a_ops[3 + a] for a in range(3))
        @ p_top
    )
    dq_plus_s = proj_kron(dq_plus_an_b, i_f)
    dq_cross_s = proj_kron(dq_cross_an_b, i_f)
    q_plus_exact = q_plus + dq_plus_s
    q_cross_exact = q_cross + dq_cross_s

    # Truncated singlet YM quartic: (g^2/2) sum_a F_a^2 with F_a = sum_{b,c} eps_{abc} X_1^b X_2^c
    # Computed via exact intermediate Fock shells up to n_max + 2 so [V_ym, L12_bos] == 0 identically.
    bos_ext: list[tuple[int, ...]] = list(bos_states)
    def gen_ext(idx: int, rem: int, cur: list[int]) -> None:
        if idx == 5:
            bos_ext.append(tuple(cur + [rem]))
            return
        for k in range(rem + 1):
            gen_ext(idx + 1, rem - k, cur + [k])
    for n_extra in (n_max + 1, n_max + 2):
        gen_ext(0, n_extra, [])
    nb_ext = len(bos_ext)
    idx_ext = {s: i for i, s in enumerate(bos_ext)}
    # Apply exact X_k to any vector supported on shells <= s_lim (returning array on bos_ext)
    inv_rt2w = 1.0 / (sq2 * math.sqrt(omega_ho))
    # Build exact sparse transitions for X_k on bos_ext -> bos_ext (only need n <= n_max -> n_max+1 -> n_max+2)
    f_ext = [np.zeros((nb_ext, nb), dtype=np.complex128) for _ in range(3)]
    for j_s, st in enumerate(bos_states):
        for a, b, c, sgn in eps:
            # First apply X_2^c (mode 3 + c) to |st>
            st_c_terms: list[tuple[tuple[int, ...], float]] = []
            if st[3 + c] > 0:
                t1 = list(st)
                t1[3 + c] -= 1
                st_c_terms.append((tuple(t1), math.sqrt(float(st[3 + c])) * inv_rt2w))
            t2 = list(st)
            t2[3 + c] += 1
            st_c_terms.append((tuple(t2), math.sqrt(float(st[3 + c] + 1)) * inv_rt2w))
            # Then apply X_1^b (mode b)
            for st_mid, amp1 in st_c_terms:
                if st_mid[b] > 0:
                    u1 = list(st_mid)
                    u1[b] -= 1
                    f_ext[a][idx_ext[tuple(u1)], j_s] += sgn * amp1 * math.sqrt(float(st_mid[b])) * inv_rt2w
                u2 = list(st_mid)
                u2[b] += 1
                f_ext[a][idx_ext[tuple(u2)], j_s] += sgn * amp1 * math.sqrt(float(st_mid[b] + 1)) * inv_rt2w
    v_ym_b = 0.5 * (g_ym * g_ym) * sum(fe.conj().T @ fe for fe in f_ext)
    v_ym = proj_kron(v_ym_b, i_f)

    # Independent extended-shell (n <= n_max + 1) verification of exact P X_i X_j P vs analytic top-shell formula
    x_ext_1 = [np.zeros((nb_ext, nb), dtype=np.complex128) for _ in range(6)]
    for j_s, st in enumerate(bos_states):
        for k_m in range(6):
            if st[k_m] > 0:
                u1 = list(st)
                u1[k_m] -= 1
                x_ext_1[k_m][idx_ext[tuple(u1)], j_s] += math.sqrt(float(st[k_m])) * inv_rt2w
            u2 = list(st)
            u2[k_m] += 1
            x_ext_1[k_m][idx_ext[tuple(u2)], j_s] += math.sqrt(float(st[k_m] + 1)) * inv_rt2w
    q_plus_ext_b = sum(x_ext_1[a].conj().T @ x_ext_1[a] - x_ext_1[3 + a].conj().T @ x_ext_1[3 + a] for a in range(3))
    q_cross_ext_b = sum(x_ext_1[a].conj().T @ x_ext_1[3 + a] + x_ext_1[3 + a].conj().T @ x_ext_1[a] for a in range(3))
    dq_formula_err = max(
        float(np.max(np.abs((q_plus_ext_b - q_plus_b) - dq_plus_an_b))),
        float(np.max(np.abs((q_cross_ext_b - q_cross_b) - dq_cross_an_b))),
    )

    # SO(2)-covariant real Clifford-Yukawa: gamma^1 = sigma_x, gamma^2 = sigma_z
    # V_yuk = (i g / 2) sum eps_{abc} [ X_1^a (psi1^b psi2^c + psi2^b psi1^c) + X_2^a (psi1^b psi1^c - psi2^b psi2^c) ]
    v_yuk = np.zeros((d_s, d_s), dtype=np.complex128)
    o_yuk1 = np.zeros((d_s, d_s), dtype=np.complex128)
    o_yuk2 = np.zeros((d_s, d_s), dtype=np.complex128)
    for a, b, c, sgn in eps:
        f_x1 = 0.5j * sgn * (psi1[b] @ psi2[c] + psi2[b] @ psi1[c])
        f_x2 = 0.5j * sgn * (psi1[b] @ psi1[c] - psi2[b] @ psi2[c])
        v_yuk += g_ym * (proj_kron(x_bos[a], f_x1) + proj_kron(x_bos[3 + a], f_x2))
        o_yuk1 += proj_kron(x_bos[a], 0.5j * sgn * (psi1[b] @ psi1[c]))
        o_yuk2 += proj_kron(x_bos[3 + a], 0.5j * sgn * (psi2[b] @ psi2[c]))

    h_sing = 0.5 * (h_ho + v_ym + v_yuk + (h_ho + v_ym + v_yuk).conj().T)
    l12_s = proj_kron(l12_bos, i_f) + proj_kron(i_b, l12_ferm)

    # Check gauge invariance [H, G_a] directly on full Hilbert space restricted to V_sing
    g_sing_err = 0.0
    for a in range(3):
        # Compute G_a |v> for each singlet column (residual ~0).
        g_v = np.zeros((dim_tot, d_s), dtype=np.complex128)
        for j in range(d_s):
            mat = v_sing[:, j].reshape(nb, nf)
            g_v[:, j] = (g_bos[a] @ mat + mat @ g_ferm[a].T).reshape(dim_tot)
        g_sing_err = max(g_sing_err, float(sla.norm(g_v, 2)))

    l12_comm = float(sla.norm(h_sing @ l12_s - l12_s @ h_sing, 2))
    return {
        "dim": d_s,
        "H": h_sing,
        "H_ho": h_ho,
        "R2": r2_s,
        "Q_plus": q_plus,
        "Q_cross": q_cross,
        "Q_plus_exact": q_plus_exact,
        "Q_cross_exact": q_cross_exact,
        "dQ_plus": dq_plus_s,
        "dQ_cross": dq_cross_s,
        "dq_formula_err": dq_formula_err,
        "O_yuk1": o_yuk1,
        "O_yuk2": o_yuk2,
        "L12": l12_s,
        "g_sing_err": g_sing_err,
        "l12_comm": l12_comm,
    }


def _petz_fidelity_and_ic(
    u_scram: np.ndarray,
    d_a: int,
    d_b: int,
    code_vecs: np.ndarray,
) -> tuple[float, float]:
    """
    Exact entanglement fidelity F_Petz (using Petz transpose map on erasure channel Tr_A)
    and coherent information I_c = S(rho_B) - S(rho_RB) for code isometry V : C^{d_code} -> H_A (x) H_B.
    """
    d_c = code_vecs.shape[1]
    v_enc = u_scram @ code_vecs  # (d_a * d_b, d_c)
    # Maximally entangled |Phi>_{R, AB} = (1/sqrt(d_c)) sum_k |k>_R |v_k>_{AB}
    # Channel N(rho_C) = Tr_A(V rho_C V^dag) -> Kraus operators K_a = <a|_A V (d_b x d_c)
    kraus = [v_enc[a * d_b : (a + 1) * d_b, :] for a in range(d_a)]
    # Channel output for maximally mixed code state sigma = I / d_c:
    # rho_B = (1/d_c) sum_a K_a K_a^dag
    rho_b = sum(k @ k.conj().T for k in kraus) / float(d_c)
    rho_b = 0.5 * (rho_b + rho_b.conj().T)
    ev_b, vec_b = sla.eigh(rho_b)
    ev_b_pos = np.maximum(ev_b, 0.0)
    s_b = float(-np.sum(ev_b_pos[ev_b_pos > 1e-15] * np.log(ev_b_pos[ev_b_pos > 1e-15])))
    # Complementary output rho_A = Tr_B(|Phi><Phi|): since (R, A, B) is pure, S(rho_RB) = S(rho_A).
    # Compute rho_A (d_a x d_a): (rho_A)_{a, a'} = (1/d_c) Tr(K_a^dag K_{a'})
    rho_a = np.zeros((d_a, d_a), dtype=np.complex128)
    for a in range(d_a):
        for ap in range(d_a):
            rho_a[a, ap] = np.trace(kraus[ap].conj().T @ kraus[a]) / float(d_c)
    rho_a = 0.5 * (rho_a + rho_a.conj().T)
    ev_a = np.maximum(sla.eigvalsh(rho_a), 0.0)
    s_a = float(-np.sum(ev_a[ev_a > 1e-15] * np.log(ev_a[ev_a > 1e-15])))
    ic_val = s_b - s_a
    # Petz recovery map R_sigma(Y) = sigma^{1/2} N^*(N(sigma)^{-1/2} Y N(sigma)^{-1/2}) sigma^{1/2}
    # For sigma = I / d_c: Kraus ops of R_sigma are R_a = (1/sqrt(d_c)) K_a^dag rho_B^{-1/2}
    inv_sqrt_b = vec_b @ np.diag(np.where(ev_b > 1e-14, 1.0 / np.sqrt(np.maximum(ev_b, 1e-30)), 0.0)) @ vec_b.conj().T
    # Entanglement fidelity F_e(R o N) = (1/d_c^2) sum_{a, ap} |Tr(R_ap K_a)|^2
    # Note R_ap K_a = (1/sqrt(d_c)) K_ap^dag rho_B^{-1/2} K_a
    f_sum = 0.0
    for a in range(d_a):
        m_a = inv_sqrt_b @ kraus[a]
        for ap in range(d_a):
            tr_val = complex(np.trace(kraus[ap].conj().T @ m_a))
            f_sum += (abs(tr_val) ** 2) / float(d_c)
    f_petz = f_sum / float(d_c * d_c)
    return float(f_petz), float(ic_val), float(s_a)


def main() -> int:
    ind: dict[str, int] = {}
    alg: dict[str, int] = {}
    metrics: dict[str, object] = {}

    # 1. General K = 3, 4, 5, 6 bounded rational resolvent windows vs sharp Halmos & Halperin + KS gamma
    ct, st = 0.55, math.sqrt(1.0 - 0.55 * 0.55)
    # (1a) Sharp medium cap (Halmos corner ringing + analyticity trap dim_int=0) vs large cap (Halperin)
    halmos_comm = []
    trap_dims = []
    halperin_err = 0.0
    halperin_dims = []
    centers3 = [np.array([st * math.cos(2.0 * math.pi * k / 3.0), st * math.sin(2.0 * math.pi * k / 3.0), ct]) for k in range(3)]
    for n_s in (8, 16, 32, 64):
        j1, j2, j3 = _su2_irrep(n_s)
        nrm = math.sqrt(0.25 * (n_s * n_s - 1.0))
        xs = [j1 / nrm, j2 / nrm, j3 / nrm]
        eye_n = np.eye(n_s, dtype=np.complex128)
        r2_caps = [sum((xs[d] - y[d] * eye_n) @ (xs[d] - y[d] * eye_n) for d in range(3)) for y in centers3]
        p_med = []
        p_lrg = []
        for r2c in r2_caps:
            ev, vc = sla.eigh(0.5 * (r2c + r2c.conj().T))
            p_med.append(vc[:, ev <= 1.35] @ vc[:, ev <= 1.35].conj().T)
            p_lrg.append(vc[:, ev <= 3.0] @ vc[:, ev <= 3.0].conj().T)
        halmos_comm.append(float(sla.norm(p_med[0] @ p_med[1] - p_med[1] @ p_med[0], 2)))
        # Algebraic triple intersection: kernel of (3I - P0 - P1 - P2)
        ev_m = sla.eigvalsh(3.0 * eye_n - p_med[0] - p_med[1] - p_med[2])
        trap_dims.append(int(np.sum(ev_m < 1e-8)))
        ev_l, vc_l = sla.eigh(3.0 * eye_n - p_lrg[0] - p_lrg[1] - p_lrg[2])
        d_int = int(np.sum(ev_l < 1e-8))
        halperin_dims.append(d_int)
        if n_s == 16:
            p_int = vc_l[:, ev_l < 1e-8] @ vc_l[:, ev_l < 1e-8].conj().T
            t_alt = p_lrg[0] @ p_lrg[1] @ p_lrg[2]
            halperin_err = float(sla.norm(t_alt @ p_int - p_int, 2))

    # (1b) General K = 3, 4, 5, 6 bounded rational resolvent windows F_{D_i}^{rat} = (1 + R_{y_i}^2)^{-1}
    #      Verify BOTH operator-norm bound AND corrected two-norm bound (||XY||_2 <= ||X||_op ||Y||_2)
    #      alongside explicit counterexample proving normalized HS norm ||A||_2 = N^{-1/2} ||A||_F
    #      fails submultiplicativity on E_{11} (||E_{11}^2||_2 = N^{-1/2} > ||E_{11}||_2^2 = N^{-1}).
    k_slopes_l2: dict[str, float] = {}
    k_l2_curves: dict[str, list[float]] = {}
    k_ub_ok = 1
    k_twonorm_ub_ok = 1
    hs_submult_ratios: dict[str, float] = {}
    for n_sub in (4, 16, 64):
        e11 = np.zeros((n_sub, n_sub), dtype=np.complex128)
        e11[0, 0] = 1.0
        nrm_e11 = float(sla.norm(e11, "fro")) / math.sqrt(float(n_sub))
        nrm_e11_sq = float(sla.norm(e11 @ e11, "fro")) / math.sqrt(float(n_sub))
        hs_submult_ratios[f"N{n_sub}"] = round(nrm_e11_sq / (nrm_e11 * nrm_e11), 8)
    for k_pat in (3, 4, 5, 6):
        ctrs = [
            np.array([st * math.cos(2.0 * math.pi * j / float(k_pat)), st * math.sin(2.0 * math.pi * j / float(k_pat)), ct])
            for j in range(k_pat)
        ]
        l2_list = []
        for n_s in (8, 16, 32, 64):
            j1, j2, j3 = _su2_irrep(n_s)
            nrm = math.sqrt(0.25 * (n_s * n_s - 1.0))
            xs = [j1 / nrm, j2 / nrm, j3 / nrm]
            eye_n = np.eye(n_s, dtype=np.complex128)
            f_ops = [
                sla.inv(eye_n + sum((xs[d] - y[d] * eye_n) @ (xs[d] - y[d] * eye_n) for d in range(3)))
                for y in ctrs
            ]
            m_b = max(float(sla.norm(a, 2)) for a in f_ops)
            eps_c = max(
                float(sla.norm(f_ops[i] @ f_ops[j] - f_ops[j] @ f_ops[i], 2))
                for i in range(k_pat)
                for j in range(i + 1, k_pat)
            )
            eps_hs2 = max(
                float(sla.norm(f_ops[i] @ f_ops[j] - f_ops[j] @ f_ops[i], "fro")) / math.sqrt(float(n_s))
                for i in range(k_pat)
                for j in range(i + 1, k_pat)
            )
            p_fwd = np.eye(n_s, dtype=np.complex128)
            for a in f_ops:
                p_fwd = p_fwd @ a
            p_cyc = np.eye(n_s, dtype=np.complex128)
            for a in f_ops[1:] + [f_ops[0]]:
                p_cyc = p_cyc @ a
            d_op = float(sla.norm(p_cyc - p_fwd, 2))
            d_l2 = float(np.real(np.trace((p_cyc - p_fwd).conj().T @ (p_cyc - p_fwd))) / float(n_s))
            d_hs2 = math.sqrt(max(0.0, d_l2))
            ub_op = float(k_pat - 1) * (m_b ** (k_pat - 2)) * eps_c
            ub_hs2 = float(k_pat - 1) * (m_b ** (k_pat - 2)) * eps_hs2
            if d_op > ub_op + 1e-13:
                k_ub_ok = 0
            if d_hs2 > ub_hs2 + 1e-13:
                k_twonorm_ub_ok = 0
            l2_list.append(d_l2)
        k_l2_curves[f"K{k_pat}"] = [round(v, 10) for v in l2_list]
        k_slopes_l2[f"K{k_pat}"] = math.log(l2_list[-1] / l2_list[0]) / math.log(64.0 / 8.0)

    # (1c) Krein-Szego thermal spectral exponent gamma_rat ~ 1/2 < 1 vs NC-Gaussian gamma_gau ~ 1
    w1, w2 = 40.0, 160.0
    lw_rat1 = _thermal_spectral_1d_log_sym(w1, 1.0, 1.0, "rational")
    lw_rat2 = _thermal_spectral_1d_log_sym(w2, 1.0, 1.0, "rational")
    lw_gau1 = _thermal_spectral_1d_log_sym(w1, 1.0, 1.0, "gaussian")
    lw_gau2 = _thermal_spectral_1d_log_sym(w2, 1.0, 1.0, "gaussian")
    gamma_rat = math.log(abs(lw_rat2) / abs(lw_rat1)) / math.log(w2 / w1)
    gamma_gau = math.log(abs(lw_gau2) / abs(lw_gau1)) / math.log(w2 / w1)
    ind["general_k_rational_window_3layer_contrast_and_ks"] = int(
        halmos_comm[-1] > 0.48
        and all(d == 0 for d in trap_dims)
        and all(d > 0 for d in halperin_dims)
        and halperin_err < 1e-13
        and k_ub_ok == 1
        and k_twonorm_ub_ok == 1
        and abs(hs_submult_ratios["N4"] - 2.0) < 1e-12
        and abs(hs_submult_ratios["N16"] - 4.0) < 1e-12
        and abs(hs_submult_ratios["N64"] - 8.0) < 1e-12
        and all(s < -1.95 for s in k_slopes_l2.values())
        and gamma_rat < 0.55
        and gamma_gau > 0.92
    )

    # 2. 2-matrix SU(2) supersymmetric-inspired truncated singlet model (dim=34): Page-Wootters
    #    + K=3,4,5,6 QRF cocycle, telescoping projection defect identity, K=3 zero-commutator
    #    nonzero-projection-defect regressions, & algebraic zero-sum clock-coupling O(kappa_G^2) BCH holonomy
    ker = _build_su2_d2_4susy_singlet(n_max=5, g_ym=0.65, omega_ho=1.0)
    d_s = int(ker["dim"])
    h_sing = ker["H"]
    h_ho = ker["H_ho"]
    r2_s = ker["R2"]
    q_plus = ker["Q_plus"]
    q_cross = ker["Q_cross"]
    q_plus_exact = ker["Q_plus_exact"]
    q_cross_exact = ker["Q_cross_exact"]
    dq_plus_norm = float(sla.norm(ker["dQ_plus"], 2))
    dq_cross_norm = float(sla.norm(ker["dQ_cross"], 2))
    dq_formula_err = float(ker["dq_formula_err"])
    o_yuk1 = ker["O_yuk1"]
    o_yuk2 = ker["O_yuk2"]

    # Positive-sign 1D FFT clock-switch unitaries S_{i->j} on 2-matrix SU(2) truncated singlet (dim=34)
    k_clk = 160
    lp = 40.0
    dp = lp / float(k_clk)
    p_grid = (np.arange(k_clk) - k_clk // 2) * dp
    dt_c = 2.0 * math.pi / lp
    t_grid = (np.arange(k_clk) - k_clk // 2) * dt_c
    f_mat = np.exp(-1j * np.outer(t_grid, p_grid)) / math.sqrt(float(k_clk))
    f_dag = f_mat.conj().T
    ev_h, vec_h = sla.eigh(h_sing)

    # Exact K=3 clock-switch unitaries S_{1->2}, S_{2->3}, S_{1->3} in energy eigenbasis of H_sing
    # For fixed energy eigenvalue E_a, Frame-i -> Frame-j clock shift acts on clock momentum via
    # exp(-i (E_a + p_other) t_grid) in positive FFT convention.
    def build_switch(e_vals: np.ndarray, delta_c: float, sign_fft: float) -> np.ndarray:
        mats = []
        for ea in e_vals:
            # Frame switch S_{a->b} shifts clock momentum by delta_c * E_a (telescoping around any K-loop).
            ph = np.exp(sign_fft * 1j * (delta_c * float(ea)) * t_grid)
            u_a = f_dag @ (ph[:, None] * f_mat)
            mats.append(u_a)
        return np.array(mats)

    e_sub = ev_h[:6]
    p_refs = [0.0, 0.35, -0.50, 0.22, -0.18, 0.41]
    max_coc_err = 0.0
    max_exact_err = 0.0
    for k_c in (3, 4, 5, 6):
        c_offs = p_refs[:k_c]
        s_pair = {}
        for a in range(k_c):
            for b in range(k_c):
                s_pair[(a, b)] = build_switch(e_sub, c_offs[b] - c_offs[a], -1.0)
        for m_i in range(len(e_sub)):
            hol = np.eye(k_clk, dtype=np.complex128)
            for a in range(k_c):
                hol = s_pair[(a, (a + 1) % k_c)][m_i] @ hol
            max_coc_err = max(max_coc_err, float(sla.norm(hol - np.eye(k_clk), 2)))
            psi0 = np.exp(-0.5 * ((p_grid - 0.5) / 2.0) ** 2).astype(np.complex128)
            psi0 /= sla.norm(psi0)
            out_fft = s_pair[(0, 1)][m_i] @ psi0
            shift_val = (c_offs[1] - c_offs[0]) * float(e_sub[m_i])
            psi_ex = np.exp(-0.5 * ((p_grid - shift_val - 0.5) / 2.0) ** 2).astype(np.complex128)
            psi_ex /= sla.norm(psi_ex)
            max_exact_err = max(max_exact_err, float(sla.norm(out_fft - psi_ex)))

    # NC-WrongFFTSign: flip sign +1.0 instead of -1.0 -> disagrees with exact shift by O(1).
    s_bad_fft = build_switch(e_sub[:1], p_refs[1] - p_refs[0], +1.0)[0]
    psi0 = np.exp(-0.5 * ((p_grid - 0.5) / 2.0) ** 2).astype(np.complex128)
    psi0 /= sla.norm(psi0)
    sh0 = (p_refs[1] - p_refs[0]) * float(e_sub[0])
    psi_ex0 = np.exp(-0.5 * ((p_grid - sh0 - 0.5) / 2.0) ** 2).astype(np.complex128)
    psi_ex0 /= sla.norm(psi_ex0)
    nc_wrong_fft = float(sla.norm(s_bad_fft @ psi0 - psi_ex0))

    # General-K (K = 3, 4, 5, 6) Telescoping Finite-Window Projection Defect Identity on dim=34
    rng = np.random.default_rng(20261402)
    max_tel_err = 0.0
    min_tel_defect = 1e9
    for k_c in (3, 4, 5, 6):
        us = [sla.expm(-1j * (0.3 * float(r + 1)) * h_sing) for r in range(k_c)]
        s_mat = [[us[j].conj().T @ us[i] for j in range(k_c)] for i in range(k_c)]
        # Non-commuting off-diagonal system projections built from H_sing, R2, Q_plus
        ps = []
        for r in range(k_c):
            gen_r = math.cos(0.7 * r) * r2_s + math.sin(0.7 * r) * q_plus + 0.3 * float(r) * q_cross
            _, vr = sla.eigh(0.5 * (gen_r + gen_r.conj().T))
            qr = vr[:, :17]
            ps.append(qr @ qr.conj().T)
        lhs_dir = ps[k_c - 1] @ s_mat[0][k_c - 1] @ ps[0]
        chain = ps[0].copy()
        for r in range(1, k_c):
            chain = ps[r] @ s_mat[r - 1][r] @ chain
        lhs = lhs_dir - chain
        rhs = np.zeros((d_s, d_s), dtype=np.complex128)
        pref = ps[0].copy()
        for r in range(1, k_c - 1):
            rhs += ps[k_c - 1] @ s_mat[r][k_c - 1] @ (np.eye(d_s) - ps[r]) @ s_mat[r - 1][r] @ pref
            pref = ps[r] @ s_mat[r - 1][r] @ pref
        max_tel_err = max(max_tel_err, float(sla.norm(lhs - rhs, 2)))
        min_tel_defect = min(min_tel_defect, float(sla.norm(lhs, 2)))

    # K = 3 zero-commutator nonzero-projection-defect regressions (commutator & leakage bounds strictly independent):
    # S_{ij} = I_4 across 3 cases: (a) P_1 = 0 -> op=1, hs2=1; (b) rank-half P_1 -> op=1, hs2=1/sqrt(2);
    # (c) A_1 = (1/2) I_4 -> op=1/2, hs2=1/2.
    eye4 = np.eye(4, dtype=np.complex128)
    z4 = np.zeros((4, 4), dtype=np.complex128)
    p_half4 = np.diag([1.0, 1.0, 0.0, 0.0]).astype(np.complex128)
    a_half4 = 0.5 * eye4
    zc_cases = [
        ("zero_proj", eye4, z4, eye4, 1.0, 1.0),
        ("rank_half_proj", eye4, p_half4, eye4, 1.0, 1.0 / math.sqrt(2.0)),
        ("rational_half_window", eye4, a_half4, eye4, 0.5, 0.5),
    ]
    zc_max_comm = 0.0
    zc_defects: dict[str, float] = {}
    zc_defects_hs2: dict[str, float] = {}
    zc_id_err = 0.0
    zc_all_match = 1
    for cname, w0, w1, w2, exp_def, exp_hs2 in zc_cases:
        ws_3 = (w0, w1, w2)
        for ii in range(3):
            for jj in range(ii + 1, 3):
                zc_max_comm = max(zc_max_comm, float(sla.norm(ws_3[ii] @ ws_3[jj] - ws_3[jj] @ ws_3[ii], 2)))
        d_lhs = w2 @ w0 - w2 @ w1 @ w0
        d_rhs = w2 @ (eye4 - w1) @ w0
        zc_id_err = max(zc_id_err, float(sla.norm(d_lhs - d_rhs, 2)))
        d_nrm = float(sla.norm(d_lhs, 2))
        d_hs2_nrm = float(sla.norm(d_lhs, "fro")) / 2.0
        zc_defects[cname] = round(d_nrm, 8)
        zc_defects_hs2[cname] = round(d_hs2_nrm, 8)
        if abs(d_nrm - exp_def) > 1e-14 or abs(d_hs2_nrm - exp_hs2) > 1e-14:
            zc_all_match = 0
    alg["k3_zero_commutator_nonzero_projection_defect_regressions"] = int(
        zc_max_comm < 1e-15 and zc_id_err < 1e-15 and zc_all_match == 1
    )

    # Algebraic zero-sum clock-coupling O(kappa_G^2) BCH holonomy (Castro-Ruiz et al. 2020)
    # Three non-commuting Hermitian zero-sum generators G_1 + G_2 + G_3 = 0:
    # W123(kap) = exp(i kap G_3) exp(i kap G_2) exp(i kap G_1) = I + (kap^2/2)([G_3,G_2]+[G_3,G_1]+[G_2,G_1]) + O(kap^3)
    a1_g = r2_s / float(sla.norm(r2_s, 2))
    a2_g = q_plus / float(sla.norm(q_plus, 2))
    a3_g = -(a1_g + a2_g)
    zero_sum_err = float(sla.norm(a1_g + a2_g + a3_g, 2))
    def grav_hol(kap: float) -> float:
        w123 = sla.expm(1j * kap * a3_g) @ sla.expm(1j * kap * a2_g) @ sla.expm(1j * kap * a1_g)
        return float(sla.norm(w123 - np.eye(d_s), 2))
    gh_01 = grav_hol(0.1)
    gh_02 = grav_hol(0.2)
    grav_curv_ratio = gh_02 / gh_01  # expected ~ 4.0 (quadratic O(kappa_G^2))
    ind["real_4susy_k_ge_3_qrf_cocycle_telescoping_and_grav_holonomy"] = int(
        d_s == 34
        and float(ker["g_sing_err"]) < 1e-12
        and float(ker["l12_comm"]) < 1e-13
        and max_coc_err < 5e-13
        and max_exact_err < 1e-12
        and nc_wrong_fft > 0.5
        and max_tel_err < 1e-13
        and min_tel_defect > 0.2
        and zero_sum_err < 1e-15
        and abs(grav_curv_ratio - 4.0) < 0.05
    )

    # 3. General-K (K=3,4,5,6) Multi-junction corner Hodge Betti b_1(K_K) = C(K-1,2),
    #    oriented-triangle divergence-free circulation 1-cochain (d_0^* omega = 0 vs naive all-+1 NC),
    #    simplicial 2-cell orthogonal projection repair vs exterior coboundary orthogonality,
    #    & minimal edge-mode repair vs unbreakable exterior Gauss & circulating-loop No-Go
    hodge_ok = 1
    max_cycle_repair_res = 0.0
    max_gauss_2cell_proj = 0.0
    max_tri_div_err = 0.0
    min_naive_all1_div = 1e9
    for k_c in (3, 4, 5, 6):
        edges = [(i, j) for i in range(k_c) for j in range(i + 1, k_c)]
        edge_idx = {e: idx_e for idx_e, e in enumerate(edges)}
        b_inc = np.zeros((k_c, len(edges)), dtype=float)
        for idx_e, (i, j) in enumerate(edges):
            b_inc[i, idx_e] = 1.0
            b_inc[j, idx_e] = -1.0
        rk = int(np.linalg.matrix_rank(b_inc))
        b1 = len(edges) - rk
        if rk != k_c - 1 or b1 != ((k_c - 1) * (k_c - 2)) // 2:
            hodge_ok = 0
        # Oriented-triangle divergence-free circulation 1-cochain on K_K:
        # +1 on (0,1), +1 on (1,2), +1 on (2,0) [i.e. -1 on canonical edge (0,2)], 0 elsewhere => d_0^* omega = 0.
        omega_tri = np.zeros(len(edges), dtype=float)
        omega_tri[edge_idx[(0, 1)]] = 1.0
        omega_tri[edge_idx[(1, 2)]] = 1.0
        omega_tri[edge_idx[(0, 2)]] = -1.0
        max_tri_div_err = max(max_tri_div_err, float(sla.norm(b_inc @ omega_tri, 2)))
        # Negative control: naive uniform +1 on all canonical edges (i<j) is NOT divergence-free (d_0^* 1 != 0).
        min_naive_all1_div = min(min_naive_all1_div, float(sla.norm(b_inc @ np.ones(len(edges), dtype=float), 2)))
        # Build all b_1(K_K) independent 2-cells (triangles (0, i, j), 1 <= i < j < k_c)
        tris = [(0, i, j) for i in range(1, k_c) for j in range(i + 1, k_c)]
        b2_tri = np.zeros((len(edges), len(tris)), dtype=float)
        for idx_t, (vt0, vt1, vt2) in enumerate(tris):
            b2_tri[edge_idx[(vt0, vt1)], idx_t] = 1.0
            b2_tri[edge_idx[(vt1, vt2)], idx_t] = 1.0
            b2_tri[edge_idx[(vt0, vt2)], idx_t] = -1.0
        if float(sla.norm(b_inc @ b2_tri, 2)) > 1e-14 or int(np.linalg.matrix_rank(b2_tri)) != b1:
            hodge_ok = 0
        # Orthonormal basis for 2-cell repair subspace im(d_1^T)
        q2_tri = sla.orth(b2_tri)
        # Test cycle c_cyc in ker(b_inc) (triangle (0, 1, k_c-1) + alternating cycle) -> 100% repaired by 2-cells
        c_cyc = np.zeros(len(edges), dtype=float)
        for i in range(k_c):
            a_v, b_v = min(i, (i + 1) % k_c), max(i, (i + 1) % k_c)
            sgn = 1.0 if i < (i + 1) % k_c else -1.0
            c_cyc[edge_idx[(a_v, b_v)]] += sgn
        if float(sla.norm(b_inc @ c_cyc)) > 1e-14:
            hodge_ok = 0
        cyc_res = float(sla.norm(c_cyc - q2_tri @ (q2_tri.T @ c_cyc))) / float(sla.norm(c_cyc))
        max_cycle_repair_res = max(max_cycle_repair_res, cyc_res)
        # Exterior Gauss coboundary g_ext = b_inc^T phi (nonzero gradient) -> 0% overlap with 2-cell repairs.
        phi_ext = np.arange(1, k_c + 1, dtype=float)
        g_ext = b_inc.T @ phi_ext
        gauss_proj = float(sla.norm(q2_tri.T @ g_ext)) / float(sla.norm(g_ext))
        max_gauss_2cell_proj = max(max_gauss_2cell_proj, gauss_proj)
        # Cycle graph C_K (missing 2-cells): uniform circulating loop (1,...,1) has B*1 = 0 yet sum = K
        bc = np.zeros((k_c, k_c), dtype=float)
        for i in range(k_c):
            bc[i, i] = 1.0
            bc[(i + 1) % k_c, i] = -1.0
        if float(sla.norm(bc @ np.ones(k_c))) > 1e-14 or int(np.linalg.matrix_rank(bc)) != k_c - 1:
            hodge_ok = 0

    # Minimal corner edge-mode repair (d_edge=2) vs unbreakable exterior Gauss & NeutralLoop No-Go
    # Represent 2-sector code space: sector 0 (q=0) & sector 1 (q=1)
    # Charge-preserving nontrivial edge-mode operator U_rep = I_2 (x) sigma_x commutes with exterior
    # Gauss obs O_G = sigma_z (x) I_2 -> repairable.
    # Charged X_x = [[0,1],[1,0]] has ||[X_x, O_G]|| / (2 ||O_G||) = 1.0 invariant across d_edge in {1,2,4,8}.
    # Orthogonal neutral-loop code: sector (q=0, loop=0) & (q=0, loop=1) has Gauss_LB = 0, Loop_LB = 1.0 invariant.
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=float)
    gauss_lbs = []
    loop_lbs = []
    for d_e in (1, 2, 4, 8):
        i_e = np.eye(d_e, dtype=float)
        x_ext = np.kron(sx, i_e)
        o_ext = np.kron(sz, i_e)
        lb_val = float(sla.norm(x_ext @ o_ext - o_ext @ x_ext, 2)) / (2.0 * float(sla.norm(o_ext, 2)))
        gauss_lbs.append(lb_val)
        # Neutral loop code: 4D space (q in {0,1}) (x) (loop in {0,1}) (x) I_{d_e}
        # Restrict to q=0 subspace: O_gauss = I (commutes), O_loop = sz (anticommutes with X_loop = sx).
        o_g_neut = np.kron(np.eye(2), i_e)
        o_l_neut = np.kron(sz, i_e)
        x_l_neut = np.kron(sx, i_e)
        lb_g_cross = float(sla.norm(x_l_neut @ o_g_neut - o_g_neut @ x_l_neut, 2)) / (2.0 * float(sla.norm(o_g_neut, 2)))
        lb_l = float(sla.norm(x_l_neut @ o_l_neut - o_l_neut @ x_l_neut, 2)) / (2.0 * float(sla.norm(o_l_neut, 2)))
        if lb_g_cross > 1e-14:
            hodge_ok = 0
        loop_lbs.append(lb_l)
    # Non-tautological charge-preserving edge-mode repair operator U_rep != O_ext (acts nontrivially on corner edge mode)
    u_edge_rep = np.kron(np.eye(2), sx)
    o_ext_2 = np.kron(sz, np.eye(2))
    repair_lb = float(sla.norm(u_edge_rep @ o_ext_2 - o_ext_2 @ u_edge_rep, 2))
    repair_nontriv = float(sla.norm(u_edge_rep - np.eye(4), 2))
    alg["general_k_hodge_betti_and_orthogonal_exterior_nogo"] = int(
        hodge_ok == 1
        and max_tri_div_err < 1e-14
        and min_naive_all1_div > 2.0
        and max_cycle_repair_res < 1e-14
        and max_gauss_2cell_proj < 1e-14
        and repair_lb < 1e-15
        and repair_nontriv > 1.0
        and all(abs(x - 1.0) < 1e-14 for x in gauss_lbs)
        and all(abs(x - 1.0) < 1e-14 for x in loop_lbs)
    )

    # 4. Canonical H_A(2) (x) H_sing^{(+)}(34) infalling-qubit Petz recovery & Singleton firewall:
    #    compare compressed-product (P X_i P)(P X_j P) AND exact compressed P X_i X_j P
    #    (with top-shell boundary correction norm 2.5) across d_code in {2, 8, 16, 20, 28}
    #    at t = 4.5 and t = 2*pi, plus multi-time uncoupled control I_A (x) U_B (F_e = 1/4 at all t).
    d_a, d_b = 2, d_s
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    h_tot = (
        np.kron(np.eye(2), h_sing)
        + 0.85 * np.kron(sx, q_plus)
        + 0.85 * np.kron(sy, q_cross)
        + 0.85 * np.kron(sz, o_yuk1 + o_yuk2)
    )
    h_tot = 0.5 * (h_tot + h_tot.conj().T)
    h_tot_exact = (
        np.kron(np.eye(2), h_sing)
        + 0.85 * np.kron(sx, q_plus_exact)
        + 0.85 * np.kron(sy, q_cross_exact)
        + 0.85 * np.kron(sz, o_yuk1 + o_yuk2)
    )
    h_tot_exact = 0.5 * (h_tot_exact + h_tot_exact.conj().T)
    # Basis for paired code V_code: {|a>_A (x) |psi_k>_B}
    q_rot, _ = sla.qr(rng.normal(size=(d_b, d_b)) + 1j * rng.normal(size=(d_b, d_b)))
    def paired_code(d_code: int) -> np.ndarray:
        cols = []
        for idx_c in range(d_code):
            a_bit = idx_c % 2
            k_b = idx_c // 2
            e_a = np.zeros(2, dtype=np.complex128)
            e_a[a_bit] = 1.0
            cols.append(np.kron(e_a, q_rot[:, k_b]))
        return np.column_stack(cols)

    # Uncoupled control I_A (x) U_B gives F_e = 0.25 identically at multiple distinct times (not specific to 2*pi).
    v_c2 = paired_code(2)
    f_unc, _, _ = _petz_fidelity_and_ic(np.eye(d_a * d_b, dtype=np.complex128), d_a, d_b, v_c2)
    uncoupled_times = (0.7, 2.3, 4.5, 2.0 * math.pi)
    uncoupled_ho_fids: list[float] = []
    uncoupled_int_fids: list[float] = []
    for tu in uncoupled_times:
        u_ho_t = sla.expm(-1j * tu * np.kron(np.eye(2), h_ho))
        u_int_t = sla.expm(-1j * tu * np.kron(np.eye(2), h_sing))
        f_ho_t, _, _ = _petz_fidelity_and_ic(u_ho_t, d_a, d_b, v_c2)
        f_in_t, _, _ = _petz_fidelity_and_ic(u_int_t, d_a, d_b, v_c2)
        uncoupled_ho_fids.append(f_ho_t)
        uncoupled_int_fids.append(f_in_t)
    f_free_2pi = uncoupled_ho_fids[-1]
    uncoupled_max_err = max(
        max(abs(fv - 0.25) for fv in uncoupled_ho_fids),
        max(abs(fv - 0.25) for fv in uncoupled_int_fids),
    )

    # Scrambling at t = 2*pi and t_scr = 4.5 for BOTH compressed-product and exact-compressed P X_i X_j P
    t_scr = 4.5
    u_scr_2pi = sla.expm(-1j * (2.0 * math.pi) * h_tot)
    u_scr_2pi_ex = sla.expm(-1j * (2.0 * math.pi) * h_tot_exact)
    u_scr = sla.expm(-1j * t_scr * h_tot)
    u_scr_ex = sla.expm(-1j * t_scr * h_tot_exact)
    f_4susy_2pi, _, _ = _petz_fidelity_and_ic(u_scr_2pi, d_a, d_b, v_c2)
    f_exact_2pi, _, _ = _petz_fidelity_and_ic(u_scr_2pi_ex, d_a, d_b, v_c2)
    f_sd_t, _, _ = _petz_fidelity_and_ic(u_scr, d_a, d_b, v_c2)
    f_sd_t_ex, _, _ = _petz_fidelity_and_ic(u_scr_ex, d_a, d_b, v_c2)
    delta_f_sd = f_sd_t - 0.25
    delta_f_sd_ex = f_sd_t_ex - 0.25

    # Quantum Singleton firewall sweep crossing d_B / d_A = 17: d_code in {2, 8, 16, 20, 28}
    d_codes = (2, 8, 16, 20, 28)
    fw_fids: list[float] = []
    fw_ics: list[float] = []
    fw_h_prod_t45: list[float] = []
    fw_fids_exact_t45: list[float] = []
    fw_h_exact_t45: list[float] = []
    fw_fids_prod_2pi: list[float] = []
    fw_fids_exact_2pi: list[float] = []
    fw_h_exact_2pi: list[float] = []
    for dc in d_codes:
        vc = paired_code(dc)
        fp, ic, sa = _petz_fidelity_and_ic(u_scr, d_a, d_b, vc)
        fw_fids.append(fp)
        fw_ics.append(ic / math.log(float(dc)))
        fw_h_prod_t45.append(sa + math.log(float(dc) / float(d_b)))
        fp_ex, _, sa_ex = _petz_fidelity_and_ic(u_scr_ex, d_a, d_b, vc)
        fw_fids_exact_t45.append(fp_ex)
        fw_h_exact_t45.append(sa_ex + math.log(float(dc) / float(d_b)))
        fp_p2, _, _ = _petz_fidelity_and_ic(u_scr_2pi, d_a, d_b, vc)
        fp_e2, _, sa_e2 = _petz_fidelity_and_ic(u_scr_2pi_ex, d_a, d_b, vc)
        fw_fids_prod_2pi.append(fp_p2)
        fw_fids_exact_2pi.append(fp_e2)
        fw_h_exact_2pi.append(sa_e2 + math.log(float(dc) / float(d_b)))

    singleton_ok = int(
        abs(f_unc - 0.25) < 1e-14
        and uncoupled_max_err < 1e-12
        and dq_formula_err < 1e-14
        and abs(dq_plus_norm - 2.5) < 1e-12
        and abs(dq_cross_norm - 2.5) < 1e-12
        and f_4susy_2pi > 0.95
        and f_exact_2pi > f_4susy_2pi
        and abs(f_4susy_2pi - 0.966537) < 2e-6
        and abs(f_exact_2pi - 0.975292) < 2e-6
        and delta_f_sd > 0.60
        and delta_f_sd_ex > 0.60
        and fw_fids[0] > 0.90
        and fw_fids[-1] < 0.65
        and fw_fids[0] > fw_fids[1] > fw_fids[2] > fw_fids[3] > fw_fids[4]
        and fw_fids_exact_t45[0] > fw_fids_exact_t45[1] > fw_fids_exact_t45[2] > fw_fids_exact_t45[3] > fw_fids_exact_t45[4]
        and fw_fids_exact_2pi[0] > fw_fids_exact_2pi[1] > fw_fids_exact_2pi[2] > fw_fids_exact_2pi[3] > fw_fids_exact_2pi[4]
        and all(hv < 0.0 for hv in fw_h_exact_t45[:3])
        and all(hv > 0.0 for hv in fw_h_exact_t45[3:])
        and all(hv < 0.0 for hv in fw_h_exact_2pi[:3])
        and all(hv > 0.0 for hv in fw_h_exact_2pi[3:])
        and fw_ics[-1] < 0.85
    )
    ind["real_4susy_infalling_qubit_petz_oaqec_and_singleton_firewall"] = singleton_ok

    # 4b. Unified minimal K = 3 measurement benchmark for Eq. (1) Delta_obs = Delta_spat + (1 - F_e)
    #     on ONE concrete fixed-window, fixed-circuit, fixed-normalization, fixed-input, fixed-Petz-recovery
    #     construction (H_A(2) (x) H_sing^{(+)}(34), d_code = 2, sigma = I_2/2, U_scr = exp(-i 2pi H_tot_exact)),
    #     PLUS the two explicit operational caveats:
    #       (i) global phase U vs e^{i phi} U: nonzero amplitude squared difference 4 sin^2(phi/2) vs 0 trace dist;
    #       (ii) thermal input non-uniformity sigma = diag(1 - eps, eps) at eps = N^{-2}: 1 - F_e = 3 eps (1 - eps)
    #            = O(N^{-2}) while input |1><1| retains trace distance 1 - eps.
    u_uni_circ = u_scr_2pi_ex
    v_uni_enc = u_uni_circ @ v_c2  # (68, 2)
    sigma_uni = 0.5 * np.eye(2, dtype=np.complex128)
    # Fixed K = 3 bounded rational resolvent windows W_0, W_1, W_2 on H_B (dim=34) with ||W_j||_op <= 1
    eye_b34 = np.eye(d_b, dtype=np.complex128)
    a_win_ops = [
        0.15 * (r2_s - float(np.real(np.trace(r2_s)) / float(d_b)) * eye_b34),
        0.15 * q_plus_exact,
        0.15 * q_cross_exact,
    ]
    w_uni = [sla.inv(eye_b34 + a_op @ a_op) for a_op in a_win_ops]
    t_uni = (0.0, 0.25, 0.50)
    u_clk_uni = [sla.expm(-1j * tv * h_sing) for tv in t_uni]
    s_uni = [[u_clk_uni[j].conj().T @ u_clk_uni[i] for j in range(3)] for i in range(3)]
    w_loop_wts = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)
    d_loop_ops = []
    delta_spat_uni = 0.0
    for ell_idx in range(3):
        i0 = ell_idx
        i1 = (ell_idx + 1) % 3
        i2 = (ell_idx + 2) % 3
        t_ell = w_uni[i2] @ s_uni[i0][i2] @ w_uni[i0] - w_uni[i2] @ s_uni[i1][i2] @ w_uni[i1] @ s_uni[i0][i1] @ w_uni[i0]
        d_ell = np.kron(np.eye(d_a, dtype=np.complex128), t_ell) @ v_uni_enc
        d_loop_ops.append(d_ell)
        delta_spat_uni += w_loop_wts[ell_idx] * float(np.real(np.trace(sigma_uni @ d_ell.conj().T @ d_ell)))
    # Check basis-change covariance of Delta_spat under random unitary on code space C^2
    q_cov_c, _ = sla.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    sigma_cov = q_cov_c.conj().T @ sigma_uni @ q_cov_c
    delta_spat_cov = sum(
        w_loop_wts[ell_idx]
        * float(np.real(np.trace(sigma_cov @ (d_loop_ops[ell_idx] @ q_cov_c).conj().T @ (d_loop_ops[ell_idx] @ q_cov_c))))
        for ell_idx in range(3)
    )
    delta_spat_cov_err = abs(delta_spat_cov - delta_spat_uni)

    # Exact Petz recovery map R_sigma o N on the SAME v_uni_enc and sigma = I_2/2:
    kraus_uni = [v_uni_enc[a * d_b : (a + 1) * d_b, :] for a in range(d_a)]
    rho_b_uni = sum(k @ k.conj().T for k in kraus_uni) / 2.0
    rho_b_uni = 0.5 * (rho_b_uni + rho_b_uni.conj().T)
    ev_bu, vc_bu = sla.eigh(rho_b_uni)
    inv_sqrt_bu = vc_bu @ np.diag(np.where(ev_bu > 1e-14, 1.0 / np.sqrt(np.maximum(ev_bu, 1e-30)), 0.0)) @ vc_bu.conj().T
    petz_uni = [(1.0 / math.sqrt(2.0)) * (k.conj().T @ inv_sqrt_bu) for k in kraus_uni]
    comp_kraus_uni = [rk @ km for rk in petz_uni for km in kraus_uni]
    phi_plus_2 = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    rho_rc_ideal = np.outer(phi_plus_2, phi_plus_2.conj())
    rho_rc_rec = np.zeros((4, 4), dtype=np.complex128)
    for m_k in comp_kraus_uni:
        km_rc = np.kron(np.eye(2, dtype=np.complex128), m_k)
        rho_rc_rec += km_rc @ rho_rc_ideal @ km_rc.conj().T
    rho_rc_rec = 0.5 * (rho_rc_rec + rho_rc_rec.conj().T)
    fe_uni = float(np.real(phi_plus_2.conj() @ rho_rc_rec @ phi_plus_2))
    one_minus_fe_uni = 1.0 - fe_uni
    delta_obs_uni = delta_spat_uni + one_minus_fe_uni
    tr_dist_uni = 0.5 * float(np.sum(np.abs(sla.eigvalsh(rho_rc_ideal - rho_rc_rec))))
    diam_emp_lb = tr_dist_uni
    for _ in range(120):
        z_psi = rng.normal(size=4) + 1j * rng.normal(size=4)
        z_psi /= float(sla.norm(z_psi))
        rho_in = np.outer(z_psi, z_psi.conj())
        rho_out = np.zeros((4, 4), dtype=np.complex128)
        for m_k in comp_kraus_uni:
            km_rc = np.kron(np.eye(2, dtype=np.complex128), m_k)
            rho_out += km_rc @ rho_in @ km_rc.conj().T
        rho_out = 0.5 * (rho_out + rho_out.conj().T)
        d_in = 0.5 * float(np.sum(np.abs(sla.eigvalsh(rho_in - rho_out))))
        if d_in > diam_emp_lb:
            diam_emp_lb = d_in
    diam_ub_tr = 2.0 * tr_dist_uni
    diam_ub_fe = 2.0 * math.sqrt(max(0.0, one_minus_fe_uni))
    diam_ub_obs = 2.0 * math.sqrt(max(0.0, delta_obs_uni))

    # Exact unrotated-Petz Hermitian Kraus representation & diamond-norm identity on I_d/d (d = 2):
    #   L_{ij} = (1/sqrt(2)) K_i^dag B^{-1/2} K_j obeys L_{ji} = L_{ij}^dag; forming Hermitian Kraus ops A_s
    #   (L_{ii}, (L_{ij}+L_{ji})/sqrt(2), (L_{ij}-L_{ji})/(i*sqrt(2))) gives T(rho) - rho = -(1/2) sum_s [A_s, [A_s, rho]]
    #   and 1 - F_e <= D_Choi <= (1/2)||T - id||_diam <= (d/2)(1 - F_e), collapsing to EXACT EQUALITY at d = 2!
    # Also check zero-holonomy intermediate-window loss contrast: U_i = I, W_i = I/2 => Delta_spat = 1/64 > 0 with F_e = 1.
    l_petz_mat = [[petz_uni[i] @ kraus_uni[j] for j in range(d_a)] for i in range(d_a)]
    herm_a_ops: list[np.ndarray] = []
    for i_h in range(d_a):
        herm_a_ops.append(l_petz_mat[i_h][i_h])
        for j_h in range(i_h + 1, d_a):
            herm_a_ops.append((l_petz_mat[i_h][j_h] + l_petz_mat[j_h][i_h]) / math.sqrt(2.0))
            herm_a_ops.append((l_petz_mat[i_h][j_h] - l_petz_mat[j_h][i_h]) / (1j * math.sqrt(2.0)))
    herm_a_err = max(float(sla.norm(a_h - a_h.conj().T, 2)) for a_h in herm_a_ops)
    herm_a_sum_sq_err = float(sla.norm(sum(a_h @ a_h for a_h in herm_a_ops) - np.eye(2, dtype=np.complex128), 2))
    rho_probe_p = np.array([[0.65, 0.25 + 0.15j], [0.25 - 0.15j, 0.35]], dtype=np.complex128)
    t_rho_dir = sum(m_k @ rho_probe_p @ m_k.conj().T for m_k in comp_kraus_uni)
    t_rho_comm = rho_probe_p - 0.5 * sum(
        a_h @ (a_h @ rho_probe_p - rho_probe_p @ a_h) - (a_h @ rho_probe_p - rho_probe_p @ a_h) @ a_h
        for a_h in herm_a_ops
    )
    petz_comm_rep_err = float(sla.norm(t_rho_dir - t_rho_comm, 2))
    petz_var_ub_d2 = 0.0
    petz_spec_diam_ub_d2 = 0.0
    for a_h in herm_a_ops:
        b_h = a_h - 0.5 * np.trace(a_h) * np.eye(2, dtype=np.complex128)
        petz_var_ub_d2 += 0.5 * float(np.real(np.trace(b_h @ b_h)))
        ev_ah = sla.eigvalsh(0.5 * (a_h + a_h.conj().T))
        petz_spec_diam_ub_d2 += 0.25 * float((ev_ah[-1] - ev_ah[0]) ** 2)
    petz_d2_exact_eq_err = max(
        abs(tr_dist_uni - one_minus_fe_uni),
        abs(petz_var_ub_d2 - one_minus_fe_uni),
        abs(petz_spec_diam_ub_d2 - one_minus_fe_uni),
    )
    # Zero-holonomy intermediate-window loss contrast: U_i = I, W_i = (1/2) I => D_ell = (1/8) I => Delta_spat = 1/64
    w_half_zh = 0.5 * np.eye(2, dtype=np.complex128)
    d_zh = (w_half_zh @ w_half_zh) - (w_half_zh @ w_half_zh @ w_half_zh)
    delta_spat_zero_hol = float(np.real(np.trace(sigma_uni @ d_zh.conj().T @ d_zh)))

    # Sharp optimality of the d/2 factor in (1/2)||T - id||_diam <= (d/2)(1 - F_e) for EVERY d >= 2:
    # Two-branch direct-sum diagonal channel N(rho) = A_1 rho A_1 (+) A_2 rho A_2 with
    # alpha_j = pi/4 + eps * h_j, h = (1, -1, 0, ..., 0), A_1 = diag(cos alpha_j), A_2 = diag(sin alpha_j).
    # For small eps, A_i > 0 so unrotated Petz on sigma = I_d/d sums blocks: T(rho) = A_1 rho A_1 + A_2 rho A_2.
    # Then 1 - F_e = 1 - ((d - 2 + 2 cos eps)/d)^2 and input (|1> + |2>)/sqrt(2) gives trace distance sin^2(eps),
    # yielding (1/2)||T - id||_diam / (1 - F_e) >= sin^2(eps) / (1 - F_e) -> d/2 as eps -> 0+.
    eps_opt = 1e-3
    petz_d_sharp_ok = 1
    petz_d8_ratio = 0.0
    petz_d_sharp_max_rel_gap = 0.0
    for d_opt in (2, 4, 8, 16):
        h_vec = np.zeros(d_opt, dtype=float)
        h_vec[0] = 1.0
        h_vec[1] = -1.0
        al_vec = 0.25 * math.pi + eps_opt * h_vec
        a1_d = np.diag(np.cos(al_vec)).astype(np.complex128)
        a2_d = np.diag(np.sin(al_vec)).astype(np.complex128)
        cptp_err_d = float(sla.norm(a1_d @ a1_d + a2_d @ a2_d - np.eye(d_opt), 2))
        # Exact unrotated Petz channel on I_d/d: R_1(Y) = A_1 (A_1^2)^{-1/2} Y (A_1^2)^{-1/2} A_1 = Y
        r1_d = a1_d @ np.diag(1.0 / np.cos(al_vec))
        r2_d = a2_d @ np.diag(1.0 / np.sin(al_vec))
        t_k1 = r1_d @ a1_d
        t_k2 = r2_d @ a2_d
        # Entanglement fidelity F_e = (1/d^2)(|Tr(t_k1)|^2 + |Tr(t_k2)|^2)
        fe_d_num = (abs(np.trace(t_k1)) ** 2 + abs(np.trace(t_k2)) ** 2) / float(d_opt * d_opt)
        fe_d_ex = ((float(d_opt - 2) + 2.0 * math.cos(eps_opt)) / float(d_opt)) ** 2
        one_minus_fe_d = 1.0 - fe_d_ex
        psi_12 = np.zeros(d_opt, dtype=np.complex128)
        psi_12[0] = 1.0 / math.sqrt(2.0)
        psi_12[1] = 1.0 / math.sqrt(2.0)
        rho_12 = np.outer(psi_12, psi_12.conj())
        rho_12_out = t_k1 @ rho_12 @ t_k1.conj().T + t_k2 @ rho_12 @ t_k2.conj().T
        tr_12_d = 0.5 * float(np.sum(np.abs(sla.eigvalsh(0.5 * ((rho_12 - rho_12_out) + (rho_12 - rho_12_out).conj().T)))))
        tr_12_ex = math.sin(eps_opt) ** 2
        ratio_d = tr_12_d / one_minus_fe_d
        rel_gap_d = abs(ratio_d - 0.5 * float(d_opt)) / (0.5 * float(d_opt))
        petz_d_sharp_max_rel_gap = max(petz_d_sharp_max_rel_gap, rel_gap_d)
        if d_opt == 8:
            petz_d8_ratio = ratio_d
        if not (
            cptp_err_d < 1e-14
            and abs(fe_d_num - fe_d_ex) < 1e-14
            and abs(tr_12_d - tr_12_ex) < 1e-14
            and ratio_d <= 0.5 * float(d_opt) + 1e-12
            and rel_gap_d < 1e-5
        ):
            petz_d_sharp_ok = 0

    # Operational caveat (i): Global phase U vs e^{i phi} U
    phi_cav = math.pi / 3.0
    u_cav_1 = q_cov_c
    u_cav_2 = complex(math.cos(phi_cav), math.sin(phi_cav)) * u_cav_1
    d_cav_ph = u_cav_1 - u_cav_2
    cav_ph_amp_sq = float(np.real(np.trace(sigma_uni @ d_cav_ph.conj().T @ d_cav_ph)))
    cav_ph_exact = 4.0 * (math.sin(0.5 * phi_cav) ** 2)
    rho_test_cav = np.array([[0.7, 0.2j], [-0.2j, 0.3]], dtype=np.complex128)
    cav_ph_tr_dist = 0.5 * float(
        np.sum(np.abs(sla.eigvalsh(u_cav_1 @ rho_test_cav @ u_cav_1.conj().T - u_cav_2 @ rho_test_cav @ u_cav_2.conj().T)))
    )

    # Operational caveat (ii): Thermal input non-uniformity sigma = diag(1 - eps, eps), eps = N^{-2}
    # Explicitly construct full-erasure channel Kraus operators K_0 = <0|, K_1 = <1| (N(rho) = Tr(rho))
    # and its exact Petz recovery map R_sigma(y) = sigma^{1/2} N*(N(sigma)^{-1/2} y N(sigma)^{-1/2}) sigma^{1/2},
    # then apply id_R (x) (R_sigma o N) to |psi_sigma><psi_sigma| and (R_sigma o N) to |1><1|.
    k_er_list = [
        np.array([[1.0, 0.0]], dtype=np.complex128),
        np.array([[0.0, 1.0]], dtype=np.complex128),
    ]
    cav_th_records: dict[str, dict[str, float]] = {}
    cav_th_ok = 1
    for n_th in (10, 50, 100):
        eps_th = 1.0 / float(n_th * n_th)
        sig_th = np.diag([1.0 - eps_th, eps_th]).astype(np.complex128)
        sig_th_half = np.diag([math.sqrt(1.0 - eps_th), math.sqrt(eps_th)]).astype(np.complex128)
        n_sig_th = sum(ke @ sig_th @ ke.conj().T for ke in k_er_list)
        n_sig_th_mhalf = np.array([[1.0 / math.sqrt(float(np.real(n_sig_th[0, 0])))]], dtype=np.complex128)
        r_er_list = [sig_th_half @ ke.conj().T @ n_sig_th_mhalf for ke in k_er_list]
        comp_er_list = [rk @ km for rk in r_er_list for km in k_er_list]
        psi_th = np.array([math.sqrt(1.0 - eps_th), 0.0, 0.0, math.sqrt(eps_th)], dtype=np.complex128)
        rho_th_in = np.outer(psi_th, psi_th.conj())
        rho_th_out = np.zeros((4, 4), dtype=np.complex128)
        for cm_e in comp_er_list:
            km_rc = np.kron(np.eye(2, dtype=np.complex128), cm_e)
            rho_th_out += km_rc @ rho_th_in @ km_rc.conj().T
        rho_th_out = 0.5 * (rho_th_out + rho_th_out.conj().T)
        fe_th_num = float(np.real(psi_th.conj() @ rho_th_out @ psi_th))
        infid_th_exact = 3.0 * eps_th * (1.0 - eps_th)
        rho_ket1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
        rho_ket1_out = sum(cm_e @ rho_ket1 @ cm_e.conj().T for cm_e in comp_er_list)
        rho_ket1_out = 0.5 * (rho_ket1_out + rho_ket1_out.conj().T)
        tr_ket1 = 0.5 * float(np.sum(np.abs(sla.eigvalsh(rho_ket1 - rho_ket1_out))))
        prod_err = float(sla.norm(rho_th_out - np.kron(sig_th, sig_th), "fro"))
        if abs((1.0 - fe_th_num) - infid_th_exact) > 1e-14 or abs(tr_ket1 - (1.0 - eps_th)) > 1e-14 or prod_err > 1e-14:
            cav_th_ok = 0
        cav_th_records[f"N{n_th}"] = {
            "eps": eps_th,
            "one_minus_Fe": round(1.0 - fe_th_num, 10),
            "ket1_trace_dist": round(tr_ket1, 10),
        }

    ind["unified_k3_eq1_benchmark_and_operational_caveats"] = int(
        delta_spat_uni > 0.0
        and delta_spat_cov_err < 1e-14
        and abs(fe_uni - f_exact_2pi) < 1e-13
        and abs(delta_obs_uni - (delta_spat_uni + one_minus_fe_uni)) < 1e-15
        and tr_dist_uni <= math.sqrt(one_minus_fe_uni) + 1e-14
        and herm_a_err < 1e-14
        and herm_a_sum_sq_err < 1e-14
        and petz_comm_rep_err < 1e-14
        and petz_d2_exact_eq_err < 1e-14
        and abs(diam_emp_lb - one_minus_fe_uni) < 1e-12
        and abs(delta_spat_zero_hol - (1.0 / 64.0)) < 1e-15
        and petz_d_sharp_ok == 1
        and abs(petz_d8_ratio - 3.99999925) < 1e-6
        and diam_emp_lb <= diam_ub_tr + 1e-12
        and diam_ub_tr <= diam_ub_fe + 1e-12
        and diam_ub_fe <= diam_ub_obs + 1e-12
        and abs(cav_ph_amp_sq - cav_ph_exact) < 1e-14
        and cav_ph_amp_sq > 0.99
        and cav_ph_tr_dist < 1e-15
        and cav_th_ok == 1
        and cav_th_records["N100"]["one_minus_Fe"] < 4e-4
        and cav_th_records["N100"]["ket1_trace_dist"] > 0.999
    )

    # 5. f_N'''' <-> kappa_4^KMS exact identity, interacting Free-ETH 4-point OTOC,
    #    & K=3 pairwise-disjoint direct-integral thermal bundle
    # (5a) Independent 4-point Bogoliubov-Duhamel spectral cumulant (Opitz divided-difference
    #      formula) cross-checked against 60-digit Frechet 4th derivative of f_N(u)
    mp.mp.dps = 60
    h5 = h_sing[:5, :5].real
    o5 = r2_s[:5, :5].real / 2.0  # O_N = R^2 / N with N=2
    beta_c = 0.8

    def f_of_u(u_mp: mp.mpf) -> mp.mpf:
        # f(u) = -(1/(beta * N^2)) ln Tr exp(-beta (H + u O_N)) -> here N=2, N^2=4
        mat = mp.matrix([[mp.mpf(float(h5[i, j])) + u_mp * mp.mpf(float(o5[i, j])) for j in range(5)] for i in range(5)])
        ev_m = mp.eigsy(mat, eigvals_only=bool(1))
        z_m = sum(mp.exp(-mp.mpf(beta_c) * e) for e in ev_m)
        return -mp.log(z_m) / (mp.mpf(beta_c) * mp.mpf(4))

    # 4th derivative via 5-point central stencil in 60-digit mpmath
    h_st = mp.mpf("1e-8")
    d4f = (f_of_u(2 * h_st) - 4 * f_of_u(h_st) + 6 * f_of_u(0) - 4 * f_of_u(-h_st) + f_of_u(-2 * h_st)) / (h_st ** 4)
    k4_from_f = float(-(mp.mpf(4) / (mp.mpf(beta_c) ** 3)) * d4f)

    # Independent exact Bogoliubov-Duhamel spectral representation via Opitz divided differences:
    # d^k/ds^k Tr exp(-beta H + s O_N)|_{s=0} = (k - 1)! * sum O_{i1,i2}...O_{ik,i1} * exp[-beta E_i1,...,-beta E_ik]
    ev5, v5 = sla.eigh(h5)
    o_eig = v5.T @ o5 @ v5
    x_eig = -beta_c * ev5
    z0_5 = float(np.sum(np.exp(x_eig)))

    def exp_divdiff(xs_tuple: tuple[float, ...]) -> float:
        m_dd = len(xs_tuple)
        t_mat = np.diag(np.array(xs_tuple, dtype=float))
        for idx_d in range(m_dd - 1):
            t_mat[idx_d, idx_d + 1] = 1.0
        return float(sla.expm(t_mat)[0, m_dd - 1])

    dd2 = np.zeros((5, 5), dtype=float)
    for i1 in range(5):
        for i2 in range(5):
            dd2[i1, i2] = exp_divdiff((float(x_eig[i1]), float(x_eig[i2])))
    dd4 = np.zeros((5, 5, 5, 5), dtype=float)
    for i1 in range(5):
        for i2 in range(5):
            for i3 in range(5):
                for i4 in range(5):
                    dd4[i1, i2, i3, i4] = exp_divdiff(
                        (float(x_eig[i1]), float(x_eig[i2]), float(x_eig[i3]), float(x_eig[i4]))
                    )

    m1_du = float(np.sum(np.diag(o_eig) * np.exp(x_eig))) / z0_5
    # Center observable oc_eig = o_eig - m1_du * I before Opitz divided differences to avoid
    # float64 catastrophic cancellation (cumulants k >= 2 are exactly shift-invariant):
    oc_eig = o_eig - m1_du * np.eye(5)
    m2_du = float(np.einsum("ij,ji,ij->", oc_eig, oc_eig, dd2)) / z0_5
    m4_du = 6.0 * float(np.einsum("ij,jk,kl,li,ijkl->", oc_eig, oc_eig, oc_eig, oc_eig, dd4)) / z0_5
    k4_kms = m4_du - 3.0 * (m2_du ** 2)
    k4_rel_err = abs(k4_kms - k4_from_f) / max(abs(k4_kms), 1e-12)
    # Compare non-commuting simultaneous static kappa_4^static (strictly larger than KMS quantum suppressed).
    w5 = np.exp(-beta_c * ev5)
    w5 /= np.sum(w5)
    rho5 = v5 @ np.diag(w5) @ v5.T
    mu1 = float(np.trace(rho5 @ o5))
    oc = o5 - mu1 * np.eye(5)
    k4_stat = float(np.trace(rho5 @ oc @ oc @ oc @ oc) - 3.0 * (np.trace(rho5 @ oc @ oc) ** 2))
    quantum_supp_ratio = 1.0 - k4_kms / k4_stat

    # Explicit analytical convention verification on H = 0, O = diag(1, -1) (N = 2, beta = 0.8):
    # Exact kappa_4^KMS = -2, while f(u) = -(1/(beta N^2)) ln(2 cosh(beta u)) => f^(4)(0) = 2 * beta^3 / N^2
    # confirming exact conversion kappa_4^KMS = -(N^2 / beta^3) f^(4)(0).
    def f_h0_of_u(u_mp: mp.mpf) -> mp.mpf:
        z_m = mp.exp(-mp.mpf(beta_c) * u_mp) + mp.exp(mp.mpf(beta_c) * u_mp)
        return -mp.log(z_m) / (mp.mpf(beta_c) * mp.mpf(4))

    d4f_h0 = (
        f_h0_of_u(2 * h_st) - 4 * f_h0_of_u(h_st) + 6 * f_h0_of_u(0) - 4 * f_h0_of_u(-h_st) + f_h0_of_u(-2 * h_st)
    ) / (h_st ** 4)
    d4f_h0_exact = 2.0 * (beta_c ** 3) / 4.0
    k4_h0_from_f = float(-(mp.mpf(4) / (mp.mpf(beta_c) ** 3)) * d4f_h0)
    k4_h0_conv_err = max(abs(float(d4f_h0) - d4f_h0_exact), abs(k4_h0_from_f - (-2.0)))

    # (5b) Interacting multi-time free-probability ETH 4-point OTOC on 2-matrix SU(2) truncated singlet (dim=34) vs Free HO revival
    # Test non-orthogonal pair (A, B) = (R2, R2 + 0.5 Q_plus + 0.5 Q_cross) at t = pi
    a_eth = r2_s - (np.trace(r2_s) / float(d_s)) * np.eye(d_s)
    b_raw = r2_s + 0.5 * q_plus + 0.5 * q_cross
    b_eth = b_raw - (np.trace(b_raw) / float(d_s)) * np.eye(d_s)
    a_eth = a_eth / math.sqrt(float(np.real(np.trace(a_eth @ a_eth)) / float(d_s)))
    b_eth = b_eth / math.sqrt(float(np.real(np.trace(b_eth @ b_eth)) / float(d_s)))
    def free_k4(h_op: np.ndarray, t_val: float) -> tuple[float, float, float]:
        ut = sla.expm(-1j * t_val * h_op)
        at = ut.conj().T @ a_eth @ ut
        otoc = float(np.real(np.trace(at @ b_eth @ at @ b_eth)) / float(d_s))
        c_ab = complex(np.trace(at @ b_eth) / float(d_s))
        # Speicher NC(4) free 4th cumulant: kappa_4^free(A(t),B,A(t),B) = <ABAB> - 2 <AB><BA> ...
        # For Hermitian A,B with <A>=<B>=0, <A^2>=<B^2>=1: non-crossing pairings of (A,B,A,B) are (1,2)(3,4) and (1,4)(2,3),
        # both giving <AB>^2 (by cyclicity of trace, <A(t)B>^* = <B A(t)> = <A(t)B> is real for Hermitian A, B).
        speicher_sub = 2.0 * float(np.real(c_ab * c_ab))
        return otoc, speicher_sub, otoc - speicher_sub

    _, sp_int, k4f_int = free_k4(h_sing, math.pi)
    _, _, k4f_ho = free_k4(h_ho, math.pi)
    # Auto-OTOC revival check at t = pi: H_ho has exact periodic revival (<A(pi)A(0)> = <A(0)^2> = 1).
    u_ho_pi = sla.expm(-1j * math.pi * h_ho)
    u_int_pi = sla.expm(-1j * math.pi * h_sing)
    rev_ho = float(sla.norm(u_ho_pi.conj().T @ a_eth @ u_ho_pi - a_eth, 2))
    rev_int = float(sla.norm(u_int_pi.conj().T @ a_eth @ u_int_pi - a_eth, 2))

    # (5c) K=3 pairwise-disjoint direct-integral thermal bundle (central beta_hat & fiberwise KMS)
    betas_3 = (0.6, 1.0, 1.5)
    h_fib = h_sing[:6, :6]
    o_fib = r2_s[:6, :6]
    # Direct sum of 3 thermal fibers: central beta operator commutes identically with block-diagonal observables
    beta_cent = sla.block_diag(*[b * np.eye(6) for b in betas_3])
    o_blk = sla.block_diag(o_fib, o_fib, o_fib)
    cent_comm = float(sla.norm(beta_cent @ o_blk - o_blk @ beta_cent, 2))
    # Verify fiberwise strip-midpoint KMS identity Tr(rho^{1/2} A rho^{1/2} B(t)) = Tr(rho B(t - i beta/2) A)
    # (for B(z) = e^{i z H} B e^{-i z H}, B(t - i beta/2) = e^{beta H / 2} B(t) e^{-beta H / 2})
    max_kms_err = 0.0
    t_strip = 0.7
    for bf in betas_3:
        evf, vf = sla.eigh(h_fib)
        wf = np.exp(-bf * evf)
        wf /= np.sum(wf)
        rhof = vf @ np.diag(wf) @ vf.conj().T
        rhof_h = vf @ np.diag(np.sqrt(wf)) @ vf.conj().T
        bt = sla.expm(1j * t_strip * h_fib) @ o_fib @ sla.expm(-1j * t_strip * h_fib)
        lhs_k = complex(np.trace(rhof_h @ o_fib @ rhof_h @ bt))
        bt_s = sla.expm(1j * (t_strip - 0.5j * bf) * h_fib) @ o_fib @ sla.expm(-1j * (t_strip - 0.5j * bf) * h_fib)
        rhs_k = complex(np.trace(rhof @ bt_s @ o_fib))
        max_kms_err = max(max_kms_err, abs(lhs_k - rhs_k))

    ind["kms_cumulant_free_eth_and_direct_integral_bundle"] = int(
        k4_rel_err < 1e-12
        and k4_h0_conv_err < 1e-12
        and abs(quantum_supp_ratio) > 0.05
        and rev_ho < 1e-12
        and rev_int > 0.5
        and abs(sp_int) > 0.01
        and cent_comm < 1e-15
        and max_kms_err < 1e-13
    )

    checks = {}
    checks.update(ind)
    checks.update(alg)
    metrics.update(
        {
            "halmos_n64_comm_lb": round_down(halmos_comm[-1], 6),
            "halmos_comm_curve": [round(x, 6) for x in halmos_comm],
            "halperin_n16_proj_err_ub": round_up(halperin_err, 15),
            "rational_window_l2_curves": k_l2_curves,
            "rational_window_l2_slopes": {k: round(v, 4) for k, v in k_slopes_l2.items()},
            "hs_norm_submult_fail_ratios_e11": hs_submult_ratios,
            "rational_window_twonorm_ub_ok": k_twonorm_ub_ok,
            "ks_gamma_rational_ub": round_up(gamma_rat, 4),
            "nc_ks_gamma_gaussian_lb": round_down(gamma_gau, 4),
            "real_4susy_singlet_dim": d_s,
            "real_4susy_gauss_err_ub": round_up(float(ker["g_sing_err"]), 14),
            "k_ge_3_qrf_cocycle_err_ub": round_up(max_coc_err, 15),
            "nc_wrong_fft_sign_err_lb": round_down(nc_wrong_fft, 4),
            "k_ge_3_telescoping_defect_id_err_ub": round_up(max_tel_err, 15),
            "k3_zero_commutator_defects": zc_defects,
            "k3_zero_commutator_defects_hs2": zc_defects_hs2,
            "k3_zero_commutator_max_comm_ub": round_up(zc_max_comm, 15),
            "hodge_oriented_tri_div_err_ub": round_up(max_tri_div_err, 15),
            "nc_hodge_naive_all1_min_div_lb": round_down(min_naive_all1_div, 6),
            "grav_backreaction_curv_ratio": round(grav_curv_ratio, 4),
            "exact_quad_boundary_norms_qplus_qcross": [round(dq_plus_norm, 6), round(dq_cross_norm, 6)],
            "exact_quad_boundary_formula_err_ub": round_up(dq_formula_err, 15),
            "petz_f_uncoupled": round(f_unc, 6),
            "petz_f_uncoupled_multitime_max_err_ub": round_up(uncoupled_max_err, 14),
            "petz_f_4susy_2pi_lb": round_down(f_4susy_2pi, 4),
            "petz_f_prod_vs_exact_d2_2pi": [round(f_4susy_2pi, 6), round(f_exact_2pi, 6)],
            "nc_petz_f_free_ho_2pi": round(f_free_2pi, 6),
            "petz_state_dep_gap_lb": round_down(delta_f_sd, 4),
            "petz_state_dep_gap_exact_lb": round_down(delta_f_sd_ex, 4),
            "petz_singleton_sweep_fids": [round(x, 6) for x in fw_fids],
            "petz_singleton_sweep_fids_exact_t45": [round(x, 6) for x in fw_fids_exact_t45],
            "petz_singleton_sweep_fids_prod_2pi": [round(x, 6) for x in fw_fids_prod_2pi],
            "petz_singleton_sweep_fids_exact_2pi": [round(x, 6) for x in fw_fids_exact_2pi],
            "petz_singleton_h_deficit_prod_t45": [round(x, 6) for x in fw_h_prod_t45],
            "petz_singleton_h_deficit_exact_t45": [round(x, 6) for x in fw_h_exact_t45],
            "petz_singleton_h_deficit_exact_2pi": [round(x, 6) for x in fw_h_exact_2pi],
            "unified_k3_delta_spat": round(delta_spat_uni, 8),
            "unified_k3_one_minus_Fe": round(one_minus_fe_uni, 8),
            "unified_k3_delta_obs": round(delta_obs_uni, 8),
            "unified_k3_trace_dist": round(tr_dist_uni, 8),
            "unified_k3_diamond_emp_lb": round_down(diam_emp_lb, 8),
            "unified_k3_petz_d2_exact_eq_err_ub": round_up(petz_d2_exact_eq_err, 15),
            "unified_k3_petz_comm_rep_err_ub": round_up(petz_comm_rep_err, 15),
            "unified_k3_zero_hol_window_loss_delta_spat": round(delta_spat_zero_hol, 8),
            "petz_all_d_sharpness_d8_eps1e3_ratio": round(petz_d8_ratio, 8),
            "petz_all_d_sharpness_max_rel_gap_ub": round_up(petz_d_sharp_max_rel_gap, 8),
            "unified_k3_diamond_ub_tr_fe_obs": [round_up(diam_ub_tr, 6), round_up(diam_ub_fe, 6), round_up(diam_ub_obs, 6)],
            "unified_k3_delta_spat_cov_err_ub": round_up(delta_spat_cov_err, 15),
            "caveat_global_phase_amp_sq_and_tr_dist": [round(cav_ph_amp_sq, 8), round_up(cav_ph_tr_dist, 16)],
            "caveat_thermal_nonuniformity_records": cav_th_records,
            "k4_kms_frechet_rel_err_ub": round_up(k4_rel_err, 14),
            "k4_h0_diag1m1_exact_and_f4_err_ub": [round(k4_h0_from_f, 8), round_up(k4_h0_conv_err, 14)],
            "k4_quantum_suppression_frac": round(quantum_supp_ratio, 4),
            "free_eth_k4_interacting": round(k4f_int, 6),
            "free_eth_k4_ho_control": round(k4f_ho, 6),
            "free_eth_ho_revival_err_ub": round_up(rev_ho, 14),
            "free_eth_interacting_revival_break_lb": round_down(rev_int, 4),
            "direct_integral_kms_err_ub": round_up(max_kms_err, 16),
        }
    )

    out = {
        "script": "verify_02_k_ge_3_diamond_gluing_oaqec.py",
        "independent_numerical_tests": ind,
        "algebraic_consistency_checks": alg,
        "checks": checks,
        "independent_tests_passed": int(sum(ind.values())),
        "independent_tests_total": int(len(ind)),
        "algebraic_checks_passed": int(sum(alg.values())),
        "algebraic_checks_total": int(len(alg)),
        "checks_passed": int(sum(checks.values())),
        "checks_total": int(len(checks)),
        "metrics": metrics,
    }
    print(json.dumps(out, sort_keys=1, indent=2, ensure_ascii=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
