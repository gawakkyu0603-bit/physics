"""
Deterministic Verification Suite and Figure Generator (Modules Q1-Q6)
for:
  "Universal Quantitative Rigidity of Cross-Perspective Layer-2 Instruments
   and Controlled Gauged Matrix-QRF Benchmarks"

Zero random-matrix baths: all physical matrix baths and Gauss-law vertices derive
from the single autonomous U(N) gauged mass-deformed Yang-Mills Hamiltonian (Eq. (10))
H = (1/2) sum_I Tr(P_I^2 + m_I^2 X_I^2) - (g^2/4) sum_{I,J} Tr([X_I, X_J]^2)
on the physical singlet Hilbert space ker(G) (including the exact 15-dimensional
SU(3) D=2 Lambda=4 singlet bath in Module Q6 with zero random matrices; model-selected
probe couplings, shifted harmonic traps, and 2-level BH quenches are explicitly
delineated in paper/main.tex and VERIFICATION.md).

Modules:
  Q1: Exact SU(2) (Lambda=6) & SU(3) (Lambda=4) full singlets, anisotropic YM
      Bohr-gap lifting (lowest 10 truncated singlets), exact SU(3) trace observables,
      and kinematic finite-N degree-4 single-matrix Gram contraction (N_BH = 4 -> 0).
  Q2: Relational Matrix-QRF kinetic-metric SVD vs. full Eq. (10) quadratic potential
      Hessian V (frozen-background quadratic reduction in D=2 g-independent squeezing,
      D>=3 commuting & non-commuting Hessian audit cross-checked against direct
      finite-difference Hessians, 1-mode shifted-trap soft-cloud benchmark, and
      operational reference-vacuum half-overlap radius r_{1/2}).
  Q3: Cutoff-converged static SW dictionary V_u^SW (with (8,5)/(12,5)/(16,5)/(12,7) audit),
      quantum radial infall r(t) (bosonic YM & zero-point-cancelled with exact unitary
      SU(1,1) Wilson-line transport), commuting-evolution unitary CPTP Pechukas control,
      and quenched 2-level BH-string Pechukas non-CP existence witness.
  Q4: Exact & universal quantitative epsilon-RS rigidity theorem, 4 sharp M=2 No-Go
      bounds, multistart Nelder-Mead lower-bound search (sharp sqrt(eps) exponent),
      imperfect channel bounds (delta_c^2/4 and (delta/2)(1-delta/2)), two-observer
      CPL sin^2(phi) alignment, and structural boundary witnesses (coarse-graining,
      M=3 rank-1 replacer, and rare-branch joint-vs-conditional separation).
  Q5: Branch-wise modular-covariant Kraus orbit factorization U(r_omega) across four
      spectra (non-degenerate, 2-fold degenerate, harmonic, finite-dim tracial analogue
      beta=0) and ensemble-dependent Gisin superluminal signaling witness.
  Q6: Controlled 15D SU(3) YM singlet-bath benchmark (zero random matrices)
      coupled to a model-selected 3-level relational probe: exact r=inf peripheral
      multiplicity (m_q=1 dim 3 vs m_q=2 dim 5) contrasted with finite-r near-peripheral
      mode decay (|lambda| > 0.95), pre-recurrence window audit, and direct epsilon-RS
      rigidity check.

Usage:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python scripts/verify_matrix_qrf_rs.py
"""

import hashlib
import itertools
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.linalg import eigh, expm, sqrtm, svdvals
from scipy.optimize import minimize
from scipy.sparse import csc_matrix, csr_matrix
from scipy.sparse.linalg import expm_multiply

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 20261129
np.random.seed(SEED)  # Deterministically seed legacy global RNG used internally by scipy.sparse.linalg._onenormest
RNG = np.random.default_rng(SEED)

ROOT = Path(__file__).resolve().parent.parent
DOCS_DIR = ROOT / "docs"
FIG_DIR = ROOT / "paper" / "figures"
DOCS_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


# ===========================================================================
# Shared Operator & Superoperator Helpers
# ===========================================================================

def su_generators(N):
    """Orthonormal Hermitian generators T^a of su(N) with Tr(T^a T^b) = delta_{ab}."""
    gens = []
    for i in range(N):
        for j in range(i + 1, N):
            ms = np.zeros((N, N), dtype=np.complex128)
            ms[i, j] = ms[j, i] = 1.0 / np.sqrt(2.0)
            gens.append(ms)
            ma = np.zeros((N, N), dtype=np.complex128)
            ma[i, j] = -1j / np.sqrt(2.0)
            ma[j, i] = 1j / np.sqrt(2.0)
            gens.append(ma)
    for k in range(1, N):
        diag = np.zeros((N, N), dtype=np.complex128)
        for i in range(k):
            diag[i, i] = 1.0
        diag[k, k] = -float(k)
        diag /= np.sqrt(float(k * (k + 1)))
        gens.append(diag)
    return gens


def structure_constants(gens):
    d = len(gens)
    f = np.zeros((d, d, d), dtype=np.float64)
    for a in range(d):
        for b in range(d):
            comm = gens[a] @ gens[b] - gens[b] @ gens[a]
            for c in range(d):
                val = -1j * np.trace(comm @ gens[c])
                assert abs(val.imag) < 1e-13
                f[a, b, c] = val.real
    return f


def enum_fock_shell(n_modes, total_quanta):
    res = []
    def rec(idx, rem, cur):
        if idx == n_modes - 1:
            res.append(tuple(cur + [rem]))
            return
        for k in range(rem + 1):
            cur.append(k)
            rec(idx + 1, rem - k, cur)
            cur.pop()
    rec(0, total_quanta, [])
    return res


def apply_single_trace_creation(word_letters, gens, state_dict):
    d_adj = len(gens)
    k = len(word_letters)
    op_terms = {}
    for idxs in itertools.product(range(d_adj), repeat=k):
        mat = gens[idxs[0]]
        for r in range(1, k):
            mat = mat @ gens[idxs[r]]
        tr = np.trace(mat)
        if abs(tr) < 1e-13:
            continue
        modes = tuple(sorted(word_letters[r] * d_adj + idxs[r] for r in range(k)))
        op_terms[modes] = op_terms.get(modes, 0j) + tr
    out = {}
    for st, amp in state_dict.items():
        for modes, coeff in op_terms.items():
            lst = list(st)
            fac = 1.0
            for m_idx in modes:
                lst[m_idx] += 1
                fac *= np.sqrt(lst[m_idx])
            t = tuple(lst)
            out[t] = out.get(t, 0j) + amp * coeff * fac
    return {k: v for k, v in out.items() if abs(v) > 1e-14}


def build_trace_words(gens, total_deg):
    d_adj = len(gens)
    vac = {(0,) * (2 * d_adj): 1.0 + 0j}
    st_words = {}
    for deg in range(2, total_deg + 1):
        seen = set()
        ws = []
        for w in itertools.product((0, 1), repeat=deg):
            cyc = min(w[i:] + w[:i] for i in range(deg))
            if cyc not in seen:
                seen.add(cyc)
                ws.append(cyc)
        st_words[deg] = ws
    parts = []
    def gen_parts(rem, min_p, cur):
        if rem == 0:
            parts.append(tuple(cur))
            return
        for p in range(min_p, rem + 1):
            gen_parts(rem - p, p, cur + [p])
    gen_parts(total_deg, 2, [])
    states = []
    for part in parts:
        grouped = [(p, len(list(grp))) for p, grp in itertools.groupby(part)]
        choice_lists = [list(itertools.combinations_with_replacement(st_words[p], cnt)) for (p, cnt) in grouped]
        for combo in itertools.product(*choice_lists):
            flat_words = [w for grp_w in combo for w in grp_w]
            st_d = vac
            for w in flat_words:
                st_d = apply_single_trace_creation(w, gens, st_d)
            if len(st_d) > 0:
                states.append(st_d)
    return states


def build_osc_ops(n_max, omega):
    n = n_max + 1
    a = np.zeros((n, n), dtype=np.complex128)
    for k in range(1, n):
        a[k - 1, k] = np.sqrt(k)
    ad = a.T
    x = (a + ad) / np.sqrt(2.0 * omega)
    p = -1j * np.sqrt(omega / 2.0) * (a - ad)
    return x, p


def build_radial_2d_ops(K_max, w):
    n = K_max + 1
    R2 = np.zeros((n, n), dtype=np.complex128)
    P2 = np.zeros((n, n), dtype=np.complex128)
    D = np.zeros((n, n), dtype=np.complex128)
    H_str = np.zeros((n, n), dtype=np.complex128)
    for k in range(n):
        R2[k, k] = (2 * k + 1) / w
        P2[k, k] = w * (2 * k + 1)
        H_str[k, k] = w * (2 * k + 1)
        if k + 1 < n:
            R2[k + 1, k] = R2[k, k + 1] = (k + 1) / w
            P2[k + 1, k] = P2[k, k + 1] = -w * (k + 1)
            D[k + 1, k] = 2j * (k + 1)
            D[k, k + 1] = -2j * (k + 1)
    return R2, P2, D, H_str


def radial_2d_overlap_matrix(K_max, w1, w2):
    n = K_max + 1
    A = np.zeros((n, n), dtype=np.float64)
    for k in range(n - 1):
        A[k + 1, k] = float(k + 1)
        A[k, k + 1] = -float(k + 1)
    zeta = 0.5 * np.log(w2 / w1)
    return expm(-zeta * A)


def radial_2d_exact_laguerre_overlap(K_max, w1, w2):
    """Exact projected 2D radial Laguerre overlap <k; w1 | n; w2> = [z^k w^n] c/(1 + s z - s w - z w)."""
    n = K_max + 1
    s = (w2 - w1) / (w2 + w1)
    c = 2.0 * np.sqrt(w1 * w2) / (w1 + w2)
    O = np.zeros((n, n), dtype=np.float64)
    O[0, 0] = c
    for k in range(n):
        for m_idx in range(n):
            if k == 0 and m_idx == 0:
                continue
            val = 0.0
            if k > 0:
                val -= s * O[k - 1, m_idx]
            if m_idx > 0:
                val += s * O[k, m_idx - 1]
            if k > 0 and m_idx > 0:
                val += O[k - 1, m_idx - 1]
            O[k, m_idx] = val
    return O


def fixed_string_radial_entropy(M, w_tilde_arr):
    """Exact von Neumann entropy S(rho_r) tracing out the fixed physical string Hilbert space.

    For |Psi> = sum_{j,a,b} C_{j,a,b} |r_j> |a; b_j> |b; b_j>, the reduced radial density
    matrix is (rho_r)_{jk} = sum_{a,b,c,d} C_{j,a,b} conj(C_{k,c,d}) <c; b_k | a; b_j> <d; b_k | b; b_j>,
    computed analytically via the exact 2D radial Laguerre generating-function recurrence.
    """
    N_r, d_str = M.shape
    n_s = int(round(np.sqrt(d_str)))
    assert n_s * n_s == d_str
    M4 = M.reshape(N_r, n_s, n_s)
    b = np.asarray(w_tilde_arr, dtype=np.float64)
    # Pairwise widths (k_idx -> bra width b_k, j_idx -> ket width b_j)
    S = (b[None, :] - b[:, None]) / (b[None, :] + b[:, None])
    C = 2.0 * np.sqrt(b[:, None] * b[None, :]) / (b[:, None] + b[None, :])
    O_all = np.zeros((n_s, n_s, N_r, N_r), dtype=np.float64)
    O_all[0, 0] = C
    for k_m in range(n_s):
        for n_m in range(n_s):
            if k_m == 0 and n_m == 0:
                continue
            acc = np.zeros((N_r, N_r), dtype=np.float64)
            if k_m > 0:
                acc -= S * O_all[k_m - 1, n_m]
            if n_m > 0:
                acc += S * O_all[k_m, n_m - 1]
            if k_m > 0 and n_m > 0:
                acc += O_all[k_m - 1, n_m - 1]
            O_all[k_m, n_m] = acc
    rho_r = np.einsum("jab,kcd,cakj,dbkj->jk", M4, M4.conj(), O_all, O_all, optimize=True)
    rho_r = 0.5 * (rho_r + rho_r.conj().T)
    tr_err = float(abs(np.real(np.trace(rho_r)) - 1.0))
    eigs = np.linalg.eigvalsh(rho_r)
    min_eig = float(eigs[0])
    pos = eigs[eigs > 1e-15]
    S_vn = float(-np.sum(pos * np.log(pos)))
    purity = float(np.sum(pos ** 2))
    return S_vn, purity, tr_err, min_eig


def superop_from_kraus(kraus_list, d):
    S = np.zeros((d * d, d * d), dtype=np.complex128)
    for K in kraus_list:
        S += np.kron(K.conj(), K)
    return S


def choi_from_superop(S, d):
    return np.transpose(S.reshape(d, d, d, d), (1, 3, 0, 2)).reshape(d * d, d * d)


def superop_from_choi(J, d):
    return np.transpose(J.reshape(d, d, d, d), (2, 0, 3, 1)).reshape(d * d, d * d)


def apply_superop(S, rho):
    d = rho.shape[0]
    return (S @ rho.reshape(d * d, order="F")).reshape((d, d), order="F")


def cp_dia_norm(S, d):
    E = apply_superop(S.conj().T, np.eye(d, dtype=np.complex128))
    E = 0.5 * (E + E.conj().T)
    return float(np.max(np.linalg.eigvalsh(E)))


def diamond_diff_lb_ub(S1, S2, d, n_probes=30):
    dJ = choi_from_superop(S1 - S2, d)
    choi_tr = float(np.sum(svdvals(dJ)))
    lb = choi_tr / d
    D = S1 - S2
    for k in range(d):
        v = np.zeros(d, dtype=np.complex128)
        v[k] = 1.0
        lb = max(lb, float(np.sum(svdvals(apply_superop(D, np.outer(v, v.conj()))))))
    v = np.ones(d, dtype=np.complex128) / np.sqrt(d)
    lb = max(lb, float(np.sum(svdvals(apply_superop(D, np.outer(v, v.conj()))))))
    for _ in range(n_probes):
        v = RNG.normal(size=d) + 1j * RNG.normal(size=d)
        v /= np.linalg.norm(v)
        lb = max(lb, float(np.sum(svdvals(apply_superop(D, np.outer(v, v.conj()))))))
    return lb, choi_tr


# ===========================================================================
# MODULE Q1: Exact SU(2)/SU(3) Full Singlets, Gaps, Trace Ops, & Finite-N Gram
# ===========================================================================

def build_full_singlet_system(N, Lambda, mY_aniso=1.37):
    gens = su_generators(N)
    d_adj = len(gens)
    f = structure_constants(gens)
    n_modes = 2 * d_adj
    singlet_states = []
    shell_counts = {}
    max_gauss_err = 0.0

    for n in range(Lambda + 1):
        basis = enum_fock_shell(n_modes, n)
        idx_map = {st: i for i, st in enumerate(basis)}
        dim = len(basis)
        if n == 0:
            singlet_states.append((0, {basis[0]: 1.0 + 0j}))
            shell_counts[str(n)] = 1
            continue
        G_mats = []
        for c in range(d_adj):
            rows, cols, data = [], [], []
            for a in range(d_adj):
                for b in range(d_adj):
                    fcab = f[c, a, b]
                    if abs(fcab) < 1e-12:
                        continue
                    coeff = 1j * fcab
                    for shift in (0, d_adj):
                        ia, ib = shift + a, shift + b
                        for j, st in enumerate(basis):
                            nb = st[ib]
                            if nb == 0:
                                continue
                            lst = list(st)
                            lst[ib] -= 1
                            lst[ia] += 1
                            rows.append(idx_map[tuple(lst)])
                            cols.append(j)
                            data.append(coeff * np.sqrt(nb * lst[ia]))
            G_mats.append(csr_matrix((data, (rows, cols)), shape=(dim, dim), dtype=np.complex128))
        C2 = sum((G.conj().T @ G for G in G_mats), csr_matrix((dim, dim), dtype=np.complex128))
        if dim <= 900:
            evals, evecs = eigh(C2.toarray())
            null_idx = np.where(evals < 1e-9)[0]
            shell_counts[str(n)] = int(len(null_idx))
            for k in null_idx:
                v = evecs[:, k]
                for G in G_mats:
                    max_gauss_err = max(max_gauss_err, float(np.linalg.norm(G @ v)))
                singlet_states.append((n, {basis[i]: complex(v[i]) for i in range(dim) if abs(v[i]) > 1e-13}))
        else:
            words = build_trace_words(gens, n)
            vecs = []
            for w_dict in words:
                v = np.zeros(dim, dtype=np.complex128)
                for st, amp in w_dict.items():
                    v[idx_map[st]] += amp
                for G in G_mats:
                    assert float(np.linalg.norm(G @ v)) / max(1.0, float(np.linalg.norm(v))) < 1e-12
                vecs.append(v)
            M = np.column_stack(vecs)
            U, s, _ = np.linalg.svd(M, full_matrices=False)
            U_keep = U[:, s > 1e-10]
            shell_counts[str(n)] = int(U_keep.shape[1])
            for k in range(U_keep.shape[1]):
                v = U_keep[:, k]
                for G in G_mats:
                    max_gauss_err = max(max_gauss_err, float(np.linalg.norm(G @ v)))
                singlet_states.append((n, {basis[i]: complex(v[i]) for i in range(dim) if abs(v[i]) > 1e-13}))

    n_sing = len(singlet_states)
    H0_iso = np.diag([float(sh) + d_adj for (sh, _) in singlet_states])
    H0_aniso = np.zeros((n_sing, n_sing), dtype=np.complex128)
    for i, (_, di) in enumerate(singlet_states):
        for j, (_, dj) in enumerate(singlet_states):
            val = 0j
            for st, amp in di.items():
                if st in dj:
                    nA = sum(st[:d_adj])
                    nB = sum(st[d_adj:])
                    val += amp.conjugate() * dj[st] * ((nA + 0.5 * d_adj) * 1.0 + (nB + 0.5 * d_adj) * mY_aniso)
            H0_aniso[i, j] = val
    H0_aniso = 0.5 * (H0_aniso + H0_aniso.conj().T)

    # Exact Q_Lambda = (1/2) sum_c C_c^dag C_c (with exact intermediate shells up to Lambda+2)
    Q_mat = np.zeros((n_sing, n_sing), dtype=np.complex128)
    for c in range(d_adj):
        ab_list = [(a, b, f[a, b, c]) for a in range(d_adj) for b in range(d_adj) if abs(f[a, b, c]) > 1e-12]
        out_dicts = []
        for (_, d_amp) in singlet_states:
            res = {}
            for st, amp in d_amp.items():
                for (a, b, fabc) in ab_list:
                    pref = 0.5 * fabc * amp
                    ia, ib = a, d_adj + b
                    na, nb = st[ia], st[ib]
                    lst = list(st); lst[ia] += 1; lst[ib] += 1
                    t = tuple(lst)
                    res[t] = res.get(t, 0j) + pref * np.sqrt((na + 1) * (nb + 1))
                    if nb > 0:
                        lst = list(st); lst[ia] += 1; lst[ib] -= 1
                        t = tuple(lst)
                        res[t] = res.get(t, 0j) + pref * np.sqrt((na + 1) * nb)
                    if na > 0:
                        lst = list(st); lst[ia] -= 1; lst[ib] += 1
                        t = tuple(lst)
                        res[t] = res.get(t, 0j) + pref * np.sqrt(na * (nb + 1))
                    if na > 0 and nb > 0:
                        lst = list(st); lst[ia] -= 1; lst[ib] -= 1
                        t = tuple(lst)
                        res[t] = res.get(t, 0j) + pref * np.sqrt(na * nb)
            out_dicts.append({k: v for k, v in res.items() if abs(v) > 1e-14})
        for i in range(n_sing):
            di = out_dicts[i]
            for j in range(i, n_sing):
                dj = out_dicts[j]
                val = sum(di[k].conjugate() * dj[k] for k in (di if len(di) <= len(dj) else dj) if (k in dj if len(di) <= len(dj) else k in di))
                Q_mat[i, j] += 0.5 * val
                if i != j:
                    Q_mat[j, i] += 0.5 * val.conjugate()
    Q_mat = 0.5 * (Q_mat + Q_mat.conj().T)

    # Exact SU(N)-invariant quadratic trace operators projected onto the singlet subspace:
    #   Tr(X^2) = sum_a x_a^2 = (1/2) sum_a (a_a + a_a^dag)^2,
    #   Tr(Y^2) = sum_a y_a^2 = (1/2) sum_a (b_a + b_a^dag)^2,
    #   Tr(XY)  = sum_a x_a y_a = (1/2) sum_a (a_a + a_a^dag)(b_a + b_a^dag)
    def build_quad_trace_op(kind):
        M = np.zeros((n_sing, n_sing), dtype=np.complex128)
        for j, (_, d_amp) in enumerate(singlet_states):
            res = {}
            for st, amp in d_amp.items():
                for a in range(d_adj):
                    if kind == "XX":
                        ia, ib = a, a
                        na = st[ia]
                        # (a + a^dag)^2 = a^2 + (a^dag)^2 + 2 n_a + 1
                        res[st] = res.get(st, 0j) + 0.5 * amp * (2 * na + 1)
                        lst = list(st); lst[ia] += 2
                        t = tuple(lst)
                        res[t] = res.get(t, 0j) + 0.5 * amp * np.sqrt((na + 1) * (na + 2))
                        if na >= 2:
                            lst = list(st); lst[ia] -= 2
                            t = tuple(lst)
                            res[t] = res.get(t, 0j) + 0.5 * amp * np.sqrt(na * (na - 1))
                    elif kind == "YY":
                        ia = d_adj + a
                        na = st[ia]
                        res[st] = res.get(st, 0j) + 0.5 * amp * (2 * na + 1)
                        lst = list(st); lst[ia] += 2
                        t = tuple(lst)
                        res[t] = res.get(t, 0j) + 0.5 * amp * np.sqrt((na + 1) * (na + 2))
                        if na >= 2:
                            lst = list(st); lst[ia] -= 2
                            t = tuple(lst)
                            res[t] = res.get(t, 0j) + 0.5 * amp * np.sqrt(na * (na - 1))
                    elif kind == "XY":
                        ia, ib = a, d_adj + a
                        na, nb = st[ia], st[ib]
                        lst = list(st); lst[ia] += 1; lst[ib] += 1
                        res[tuple(lst)] = res.get(tuple(lst), 0j) + 0.5 * amp * np.sqrt((na + 1) * (nb + 1))
                        if nb > 0:
                            lst = list(st); lst[ia] += 1; lst[ib] -= 1
                            res[tuple(lst)] = res.get(tuple(lst), 0j) + 0.5 * amp * np.sqrt((na + 1) * nb)
                        if na > 0:
                            lst = list(st); lst[ia] -= 1; lst[ib] += 1
                            res[tuple(lst)] = res.get(tuple(lst), 0j) + 0.5 * amp * np.sqrt(na * (nb + 1))
                        if na > 0 and nb > 0:
                            lst = list(st); lst[ia] -= 1; lst[ib] -= 1
                            res[tuple(lst)] = res.get(tuple(lst), 0j) + 0.5 * amp * np.sqrt(na * nb)
            for i, (_, di) in enumerate(singlet_states):
                val = sum(di[k].conjugate() * res[k] for k in di if k in res)
                M[i, j] = val
        return 0.5 * (M + M.conj().T)

    O_XX = build_quad_trace_op("XX")
    O_YY_iso = build_quad_trace_op("YY")
    O_XY_iso = build_quad_trace_op("XY")
    # In the (m_X=1, m_Y=mY_aniso) adapted Fock basis, y_b = (b_b + b_b^dag)/sqrt(2 m_Y),
    # so Q_4 = (1/2) sum_c (sum f_{abc} x_a y_b)^2 scales by 1/(m_X m_Y) = 1/mY_aniso,
    # Tr(Y^2) scales by 1/mY_aniso, and Tr(XY) scales by 1/sqrt(mY_aniso).
    Q_aniso = Q_mat / mY_aniso
    O_YY_aniso = O_YY_iso / mY_aniso
    O_XY_aniso = O_XY_iso / np.sqrt(mY_aniso)
    return H0_iso, H0_aniso, Q_mat, Q_aniso, O_XX, O_YY_aniso, O_XY_aniso, shell_counts, max_gauss_err


def run_Q1():
    print("[Q1] Running Exact SU(2)/SU(3) Full Singlets, Gap Lifting & Finite-N Gram Contraction...")
    out = {}
    su3_cache = {}
    for N, Lam in [(2, 6), (3, 4)]:
        H0_iso, H0_an, Q_iso, Q_an, O_XX, O_YY_an, O_XY_an, counts, g_err = build_full_singlet_system(N, Lam)
        assert g_err < 1e-13
        q_iso_eigs = np.linalg.eigvalsh(Q_iso)
        q_an_eigs = np.linalg.eigvalsh(Q_an)
        assert q_iso_eigs[0] > -1e-12 and q_an_eigs[0] > -1e-12
        key = f"SU{N}_L{Lam}"
        entry = {
            "dim_singlet": int(H0_iso.shape[0]),
            "shell_counts": counts,
            "max_gauss_err": float(g_err),
            "Q_iso_min_eig": float(q_iso_eigs[0]),
            "Q_iso_max_eig": float(q_iso_eigs[-1]),
            "Q_aniso_min_eig": float(q_an_eigs[0]),
            "Q_aniso_max_eig": float(q_an_eigs[-1]),
            "spectra": {},
        }
        m_chk = min(10, H0_iso.shape[0])
        for tag, H_mat in [("iso_g0", H0_iso), ("iso_g0p7", H0_iso + 0.49 * Q_iso), ("aniso_g0p7", H0_an + 0.49 * Q_an)]:
            E = np.linalg.eigvalsh(H_mat)
            Em = E[:m_chk]
            deg_lv = int(sum(1 for i in range(m_chk - 1) if abs(Em[i + 1] - Em[i]) < 1e-7))
            gaps = sorted([float(Em[i] - Em[j]) for i in range(m_chk) for j in range(i) if abs(Em[i] - Em[j]) > 1e-7])
            deg_gp = int(sum(1 for k in range(len(gaps) - 1) if abs(gaps[k + 1] - gaps[k]) < 1e-6))
            entry["spectra"][tag] = {
                "lowest_6": [float(v) for v in Em[:6]],
                "deg_level_pairs": deg_lv,
                "total_pos_gaps": int(len(gaps)),
                "deg_gap_pairs": deg_gp,
            }
        assert entry["spectra"]["aniso_g0p7"]["deg_level_pairs"] == 0
        assert entry["spectra"]["aniso_g0p7"]["deg_gap_pairs"] == 0
        out[key] = entry
        if N == 3:
            su3_cache = {
                "H_aniso": H0_an + 0.49 * Q_an,
                "H_iso": H0_iso + 0.49 * Q_iso,
                "O_XX": O_XX,
                "O_YY": O_YY_an,
                "O_XY": O_XY_an,
            }

    # Exact U(N) degree-4 partition Gram contraction via exact S_4 Wick contractions
    def perm_comp(p, q):
        return tuple(p[q[i]] for i in range(len(p)))

    def perm_inv(p):
        inv = [0] * len(p)
        for i, v in enumerate(p):
            inv[v] = i
        return tuple(inv)

    def n_cycles(p):
        seen = [False] * len(p)
        c = 0
        for i in range(len(p)):
            if not seen[i]:
                c += 1
                j = i
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
        return c

    def part_to_perm(part):
        p, off = [], 0
        for length in part:
            for i in range(length):
                p.append(off + (i + 1) % length)
            off += length
        return tuple(p)

    parts4 = [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    c_perms = [part_to_perm(pt) for pt in parts4]
    S4 = list(itertools.permutations(range(4)))
    gram_seq = {}
    expected_ranks = {4: 5, 3: 4, 2: 3, 1: 1, 0: 0}
    for N_bh in [4, 3, 2, 1, 0]:
        G4 = np.zeros((5, 5), dtype=np.float64)
        for i in range(5):
            for j in range(5):
                val = 0.0
                for pi in S4:
                    cyc = n_cycles(perm_comp(c_perms[j], perm_comp(pi, perm_comp(c_perms[i], perm_inv(pi)))))
                    val += float(N_bh) ** cyc
                G4[i, j] = val
        eigs = np.linalg.eigvalsh(G4)
        rk = int(np.sum(eigs > 1e-9))
        assert rk == expected_ranks[N_bh]
        gram_seq[f"N_{N_bh}"] = {
            "rank": rk,
            "nullity": 5 - rk,
            "min_pos_eig": float(np.min(eigs[eigs > 1e-9])) if rk > 0 else 0.0,
            "eigs": [float(v) for v in eigs],
        }
    out["finite_N_gram_deg4"] = gram_seq
    return out, su3_cache


# ===========================================================================
# MODULE Q2: Relational Matrix-QRF All-Orders Squeezing & Anderson Horizon
# ===========================================================================

def run_Q2():
    print("[Q2] Running All-Orders Gauss-Law Squeezing, Soft-Cloud Backreaction & Anderson Horizon...")
    out = {}
    m = 1.0

    # Verify exact Cartan-singlet 2D radial identities to < 1e-12
    K_chk = 3
    n_pad = 2 * K_chk + 2
    w_chk = 3.7
    xu, pu = build_osc_ops(n_pad, w_chk)
    Ip = np.eye(n_pad + 1)
    U, Pu = np.kron(xu, Ip), np.kron(pu, Ip)
    V, Pv = np.kron(Ip, xu), np.kron(Ip, pu)
    au = np.sqrt(w_chk / 2.0) * U + 1j / np.sqrt(2.0 * w_chk) * Pu
    av = np.sqrt(w_chk / 2.0) * V + 1j / np.sqrt(2.0 * w_chk) * Pv
    aLd = (au.conj().T + 1j * av.conj().T) / np.sqrt(2.0)
    aRd = (au.conj().T - 1j * av.conj().T) / np.sqrt(2.0)
    vac = np.zeros((n_pad + 1) ** 2, dtype=np.complex128); vac[0] = 1.0
    bk = [vac]
    for k in range(1, K_chk + 1):
        bk.append((aLd @ aRd @ bk[-1]) / float(k))
    B = np.column_stack(bk)
    R2_an, P2_an, D_an, _ = build_radial_2d_ops(K_chk, w_chk)
    rad_err = max(
        float(np.linalg.norm(B.conj().T @ (U @ U + V @ V) @ B - R2_an)),
        float(np.linalg.norm(B.conj().T @ (Pu @ Pu + Pv @ Pv) @ B - P2_an)),
        float(np.linalg.norm(B.conj().T @ (U @ Pu + Pu @ U + V @ Pv + Pv @ V) @ B - D_an)),
    )
    assert rad_err < 1e-11
    out["cartan_radial_identity_err"] = rad_err

    # Q2A: U(2) fixed-axis X^1-eigenframe (d=4.0, g=1,5,20,100) showing squeezing backreaction
    d_val = 4.0
    Nq_u2, Nuv_u2 = 6, 4
    xq, pq = build_osc_ops(Nq_u2, m)
    Iq, Iuv = np.eye(Nq_u2 + 1), np.eye(Nuv_u2 + 1)
    u2_rows = {}
    for g in [1.0, 5.0, 20.0, 100.0]:
        w = np.sqrt(m ** 2 + (g * d_val) ** 2)
        xu, pu = build_osc_ops(Nuv_u2, w)
        Q_op = np.kron(np.kron(xq, Iuv), Iuv)
        Pq_op = np.kron(np.kron(pq, Iuv), Iuv)
        U_op = np.kron(np.kron(Iq, xu), Iuv)
        Pu_op = np.kron(np.kron(Iq, pu), Iuv)
        V_op = np.kron(np.kron(Iq, Iuv), xu)
        Pv_op = np.kron(np.kron(Iq, Iuv), pu)
        l_qu = Q_op @ Pu_op - U_op @ Pq_op
        l_qv = Q_op @ Pv_op - V_op @ Pq_op
        H_tot = 0.5 * (Pq_op @ Pq_op + m ** 2 * Q_op @ Q_op) + \
                0.5 * (Pu_op @ Pu_op + Pv_op @ Pv_op + w ** 2 * (U_op @ U_op + V_op @ V_op)) + \
                (l_qu @ l_qu + l_qv @ l_qv) / (2.0 * d_val ** 2)
        _, ec = eigh(0.5 * (H_tot + H_tot.conj().T))
        gs = ec[:, 0]
        gs_m = gs.reshape(Nq_u2 + 1, (Nuv_u2 + 1) ** 2)
        p_off = 1.0 - float(np.sum(np.abs(gs_m[:, 0]) ** 2))
        q2_exp = float(np.real(gs.conj() @ (Q_op @ Q_op) @ gs))
        q4_exp = float(np.real(gs.conj() @ (Q_op @ Q_op @ Q_op @ Q_op) @ gs))
        th0 = float(np.real((gs_m[0, 2 * (Nuv_u2 + 1)] + gs_m[0, 2]) / (np.sqrt(2.0) * gs_m[0, 0])))
        u2_rows[f"g_{int(g)}"] = {
            "omega": float(w),
            "q2_exp": q2_exp,
            "theta_0": th0,
            "p_off": p_off,
            "self_cons_ratio": float(p_off / (q4_exp / (16.0 * d_val ** 4))),
        }
    out["U2_fixed_axis"] = u2_rows

    # Q2B: U(3) (N_BH=2, N_O=1, D=2) SO(2)-aligned stiff BH saddle (R_BH=1.0, r=5.0)
    K_str = 6
    I_s = np.eye(K_str + 1)
    r_val, R_bh = 5.0, 1.0
    Z_ex = 1.0 + (R_bh ** 2) / (r_val ** 2)
    th_all_orders = float(np.sqrt(2.0) * (np.sqrt(Z_ex) - 1.0) / (np.sqrt(Z_ex) + 1.0))
    poff_all_orders = float(1.0 - (2.0 * (Z_ex ** 0.25) / (1.0 + np.sqrt(Z_ex))) ** 4)
    stiff_rows = {}
    for g in [1.0, 5.0, 20.0, 100.0]:
        w = np.sqrt(m ** 2 + (g * r_val) ** 2)
        _, P2_s, _, H_s = build_radial_2d_ops(K_str, w)
        H_fix = np.kron(H_s, I_s) + np.kron(I_s, H_s) + \
                ((R_bh ** 2) / (2.0 * r_val ** 2)) * (np.kron(P2_s, I_s) + np.kron(I_s, P2_s))
        _, ec = eigh(0.5 * (H_fix + H_fix.conj().T))
        gs_f = ec[:, 0].reshape(K_str + 1, K_str + 1)
        po_f = 1.0 - float(abs(gs_f[0, 0]) ** 2)
        th_f = float(np.real((gs_f[1, 0] + gs_f[0, 1]) / (np.sqrt(2.0) * gs_f[0, 0])))
        assert abs(po_f - poff_all_orders) < 1e-11
        assert abs(th_f - th_all_orders) < 1e-11
        stiff_rows[f"g_{int(g)}"] = {
            "omega": float(w),
            "theta_exact": th_f,
            "p_off_exact": po_f,
            "abs_err_all_orders": float(abs(po_f - poff_all_orders)),
        }
    out["U3_stiff_saddle"] = {
        "r": r_val,
        "R_BH": R_bh,
        "Z_exact": Z_ex,
        "theta_all_orders": th_all_orders,
        "p_off_all_orders": poff_all_orders,
        "g_sweep": stiff_rows,
    }

    # Q2C: U(3) soft dynamical BH cloud (m_bh=2.0, converged N_bh_osc=24)
    N_bh_osc = 24
    q0 = np.sqrt(2.0) * R_bh
    m_bh = 2.0
    dq, pq = build_osc_ops(N_bh_osc, m_bh)
    q_bh = dq + q0 * np.eye(N_bh_osc + 1)
    q2_bh, p2_bh, Sq_bh = q_bh @ q_bh, pq @ pq, q_bh @ pq + pq @ q_bh
    H_bh = 0.5 * (p2_bh + (m_bh ** 2) * (dq @ dq))
    I_bh = np.eye(N_bh_osc + 1)
    K_soft = 5
    I_ss = np.eye(K_soft + 1)
    q_full = np.kron(np.kron(q_bh, I_ss), I_ss)
    q2_full = np.kron(np.kron(q2_bh, I_ss), I_ss)
    q4_full = np.kron(np.kron(q2_bh @ q2_bh, I_ss), I_ss)
    soft_rows = {}
    for g in [1.0, 5.0, 20.0, 100.0]:
        w = np.sqrt(m ** 2 + (g * r_val) ** 2)
        R2_s, P2_s, D_s, H_s = build_radial_2d_ops(K_soft, w)
        H_tot = np.kron(np.kron(H_bh, I_ss), I_ss) + np.kron(np.kron(I_bh, H_s), I_ss) + np.kron(np.kron(I_bh, I_ss), H_s)
        L2_p = np.kron(np.kron(q2_bh, P2_s), I_ss) + np.kron(np.kron(p2_bh, R2_s), I_ss) - \
               0.5 * np.kron(np.kron(Sq_bh, D_s), I_ss) - np.eye((N_bh_osc + 1) * (K_soft + 1) ** 2)
        L2_m = np.kron(np.kron(q2_bh, I_ss), P2_s) + np.kron(np.kron(p2_bh, I_ss), R2_s) - \
               0.5 * np.kron(np.kron(Sq_bh, I_ss), D_s) - np.eye((N_bh_osc + 1) * (K_soft + 1) ** 2)
        H_tot = H_tot + (L2_p + L2_m) / (4.0 * r_val ** 2)
        _, ec = eigh(0.5 * (H_tot + H_tot.conj().T))
        gs = ec[:, 0]
        q_mean = float(np.real(gs.conj() @ q_full @ gs))
        R2_g = float(np.real(gs.conj() @ q2_full @ gs)) / 2.0
        var_q_half = float(R2_g - 0.5 * (q_mean ** 2))
        R4_g = float(np.real(gs.conj() @ q4_full @ gs)) / 4.0
        psi = gs.reshape(N_bh_osc + 1, K_soft + 1, K_soft + 1)
        top_shell_prob = float(np.sum(np.abs(psi[-1, :, :]) ** 2))
        assert top_shell_prob < 1e-8, f"Q2C N_bh_osc unconverged at g={g}: {top_shell_prob}"
        p_off = 1.0 - float(np.sum(np.abs(psi[:, 0, 0]) ** 2))
        vac_v = psi[:, 0, 0]
        str2_v = (psi[:, 1, 0] + psi[:, 0, 1]) / np.sqrt(2.0)
        th_ex = float(np.real(np.vdot(vac_v, str2_v)) / max(1e-15, float(np.vdot(vac_v, vac_v).real)))
        pred_sc = R4_g / (8.0 * r_val ** 4)
        soft_rows[f"g_{int(g)}"] = {
            "q_mean": q_mean,
            "R2_g": R2_g,
            "var_q_half": var_q_half,
            "theta_exact": th_ex,
            "p_off_exact": p_off,
            "pred_self_cons": pred_sc,
            "self_cons_ratio": float(p_off / pred_sc),
            "top_bh_shell_prob": top_shell_prob,
        }
    g_keys = ["g_1", "g_5", "g_20", "g_100"]
    assert all(soft_rows[g_keys[i]]["R2_g"] > soft_rows[g_keys[i + 1]]["R2_g"] for i in range(3))
    assert all(soft_rows[g_keys[i]]["var_q_half"] > soft_rows[g_keys[i + 1]]["var_q_half"] for i in range(3))
    out["U3_soft_cloud"] = soft_rows

    # Q2D: Exact all-orders non-commuting kinetic-metric SVD audit & operational overlap decay
    # Single matrix Gauss constraint G_{iO}=0 gives kinetic metric I + (1/r^2) A^dag A for
    # A = (A_perp^2, ..., A_perp^D) in C^{N_BH x (D-1)N_BH}. Thus (D-1)N_BH - rank(A) complex modes lie
    # in ker(A) with Z=1 (unsqueezed in K), and rank(A) modes have Z_i = 1 + mu_i/r^2 where
    # {mu_i} = Spec(A A^dag) = Spec(sum_{a=2}^D (A_perp^a)^2) — exact for arbitrary NON-COMMUTING matrices!
    svd_audit = {}
    # (i) Non-commuting D=4 SU(2) fuzzy spheres (j=1 => N_BH=3; j=2 => N_BH=5)
    for N_fs in [3, 5]:
        j_s = 0.5 * (N_fs - 1)
        ms = np.arange(j_s, -j_s - 1, -1)
        Jz = np.diag(ms).astype(np.complex128)
        Jp = np.zeros((N_fs, N_fs), dtype=np.complex128)
        for idx_m in range(N_fs - 1):
            m_val = ms[idx_m + 1]
            Jp[idx_m, idx_m + 1] = np.sqrt(j_s * (j_s + 1) - m_val * (m_val + 1))
        Jx = 0.5 * (Jp + Jp.conj().T)
        Jy = -0.5j * (Jp - Jp.conj().T)
        scale_fs = R_bh / np.sqrt(j_s * (j_s + 1))
        As_fs = [scale_fs * Jx, scale_fs * Jy, scale_fs * Jz]
        comm_norm = float(np.linalg.norm(As_fs[0] @ As_fs[1] - As_fs[1] @ As_fs[0]))
        assert comm_norm > 0.1
        A_blk = np.hstack(As_fs)  # N_fs x 3 N_fs
        r_test = 2.0
        M_kin = np.eye(3 * N_fs, dtype=np.complex128) + (A_blk.conj().T @ A_blk) / (r_test ** 2)
        Z_full = np.sort(np.real(np.linalg.eigvalsh(M_kin)))
        unsqueezed_err = float(np.max(np.abs(Z_full[:2 * N_fs] - 1.0)))
        A2_sum = sum(A @ A for A in As_fs)
        Z_red = np.sort(1.0 + np.real(np.linalg.eigvalsh(A2_sum)) / (r_test ** 2))
        squeezed_err = float(np.max(np.abs(Z_full[2 * N_fs:] - Z_red)))
        p_vac_full = float(np.prod((2.0 * (Z_full ** 0.25) / (1.0 + np.sqrt(Z_full))) ** 2))
        p_vac_red = float(((2.0 * ((1.0 + (R_bh / r_test) ** 2) ** 0.25)) / (1.0 + np.sqrt(1.0 + (R_bh / r_test) ** 2))) ** (2 * N_fs))
        assert unsqueezed_err < 1e-13 and squeezed_err < 1e-13 and abs(p_vac_full - p_vac_red) < 1e-13
        svd_audit[f"fuzzy_sphere_D4_NBH{N_fs}"] = {
            "commutator_norm": comm_norm,
            "n_unsqueezed_complex": int(2 * N_fs),
            "n_squeezed_complex": int(N_fs),
            "unsqueezed_Z1_err": unsqueezed_err,
            "squeezed_spec_err": squeezed_err,
            "p_vac_full_vs_reduced_err": float(abs(p_vac_full - p_vac_red)),
        }
    # (ii) Generic random non-commuting Hermitian traceless matrices in D=4, N_BH=4 and D=10, N_BH=4
    for D_nc in [4, 10]:
        N_nc = 4
        As_nc = []
        for _ in range(D_nc - 1):
            M_tmp = RNG.normal(size=(N_nc, N_nc)) + 1j * RNG.normal(size=(N_nc, N_nc))
            H_tmp = 0.5 * (M_tmp + M_tmp.conj().T)
            H_tmp -= (np.trace(H_tmp) / N_nc) * np.eye(N_nc)
            As_nc.append(H_tmp)
        A2_nc = sum(A @ A for A in As_nc)
        norm_R = np.sqrt(float(np.real(np.trace(A2_nc))) / N_nc)
        As_nc = [A * (R_bh / norm_R) for A in As_nc]
        A2_nc = sum(A @ A for A in As_nc)
        A_blk_nc = np.hstack(As_nc)
        r_test = 2.0
        M_kin_nc = np.eye((D_nc - 1) * N_nc, dtype=np.complex128) + (A_blk_nc.conj().T @ A_blk_nc) / (r_test ** 2)
        Z_full_nc = np.sort(np.real(np.linalg.eigvalsh(M_kin_nc)))
        n_unsq = (D_nc - 2) * N_nc
        unsq_err = float(np.max(np.abs(Z_full_nc[:n_unsq] - 1.0)))
        Z_red_nc = np.sort(1.0 + np.real(np.linalg.eigvalsh(A2_nc)) / (r_test ** 2))
        sq_err = float(np.max(np.abs(Z_full_nc[n_unsq:] - Z_red_nc)))
        assert unsq_err < 1e-13 and sq_err < 1e-13
        svd_audit[f"generic_noncommuting_D{D_nc}_NBH{N_nc}"] = {
            "commutator_norm": float(np.linalg.norm(As_nc[0] @ As_nc[1] - As_nc[1] @ As_nc[0])),
            "n_unsqueezed_complex": int(n_unsq),
            "n_squeezed_complex": int(N_nc),
            "unsqueezed_Z1_err": unsq_err,
            "squeezed_spec_err": sq_err,
        }
    out["noncommuting_D_svd_audit"] = svd_audit

    # Q2E: Full Eq. (10) Quadratic Potential Hessian V + Kinetic Matrix K Audit (D >= 3, Commuting & Non-Commuting)
    # Explicitly includes transverse commutator potential g^2 (1 x A_perp^2 - A^H A) + g^2 C_{[A,A]} (Kabat-Lifschytz).
    def sqrt_pos_herm(M):
        w_e, u_e = eigh(0.5 * (M + M.conj().T))
        assert w_e[0] > 0.0
        return (u_e * np.sqrt(w_e)) @ u_e.conj().T

    def gauss_precision_mat(K_m, V_m):
        Ks = sqrt_pos_herm(K_m)
        Ksi = np.linalg.inv(Ks)
        return Ksi @ sqrt_pos_herm(Ks @ V_m @ Ks) @ Ksi

    def gauss_vac_fidelity(B0_m, B_m):
        q_dim = B_m.shape[0]
        _, ld0 = np.linalg.slogdet(B0_m)
        _, ld1 = np.linalg.slogdet(B_m)
        _, lds = np.linalg.slogdet(B0_m + B_m)
        return float(np.exp(q_dim * np.log(2.0) + 0.5 * (ld0 + ld1) - lds))

    def full_eq1_real_KV(As_list, r_sep, m_val, g_val):
        # Build exact real kinetic K and full Eq. (10) potential Hessian V on real coordinates
        # (u^2, ..., u^D; v^2, ..., v^D) where W^a = (u^a + i v^a)/sqrt(2), directly verified against Eq. (10).
        Dm1 = len(As_list)
        n_b = As_list[0].shape[0]
        A_blk = np.hstack(As_list)
        A2_sum = sum(A @ A for A in As_list)
        K_c = np.eye(Dm1 * n_b, dtype=np.complex128) + (A_blk.conj().T @ A_blk) / (r_sep ** 2)
        V_c = (m_val ** 2 + (g_val * r_sep) ** 2) * np.eye(Dm1 * n_b, dtype=np.complex128)
        V_c = V_c + (g_val ** 2) * (np.kron(np.eye(Dm1, dtype=np.complex128), A2_sum) - (A_blk.conj().T @ A_blk))
        # Add Kabat-Lifschytz non-Abelian background curvature block (C_{[A,A]})_{ab} = 2 [A^a, A^b]
        C_curv = np.zeros((Dm1 * n_b, Dm1 * n_b), dtype=np.complex128)
        for a_i in range(Dm1):
            for b_i in range(Dm1):
                comm_ab = As_list[a_i] @ As_list[b_i] - As_list[b_i] @ As_list[a_i]
                C_curv[a_i * n_b:(a_i + 1) * n_b, b_i * n_b:(b_i + 1) * n_b] = 2.0 * comm_ab
        V_c = V_c + (g_val ** 2) * C_curv
        # Convert Hermitian complex quadratic form W^H M W to real block matrix on (u, v)
        def c_to_real(Mc):
            Mr, Mi = np.real(Mc), np.imag(Mc)
            return np.block([[Mr, -Mi], [Mi, Mr]])
        K_r, V_r = c_to_real(K_c), c_to_real(V_c)
        return 0.5 * (K_r + K_r.T), 0.5 * (V_r + V_r.T)

    def fd_eq1_potential_hessian(As_list, r_sep, m_val, g_val):
        # Independent finite-difference Hessian directly from V_YM = (m^2/2) sum Tr(X_I^2) - (g^2/4) sum Tr([X_I,X_J]^2)
        Dm1 = len(As_list)
        n_b = As_list[0].shape[0]
        N_tot = n_b + 1
        X1 = np.zeros((N_tot, N_tot), dtype=np.complex128); X1[n_b, n_b] = r_sep
        q_dim = 2 * Dm1 * n_b
        def pot_eval(x_vec):
            Xs = [X1]
            u_part = x_vec[:Dm1 * n_b].reshape(Dm1, n_b)
            v_part = x_vec[Dm1 * n_b:].reshape(Dm1, n_b)
            for a_i in range(Dm1):
                Xa = np.zeros((N_tot, N_tot), dtype=np.complex128)
                Xa[:n_b, :n_b] = As_list[a_i]
                W = (u_part[a_i] + 1j * v_part[a_i]) / np.sqrt(2.0)
                Xa[:n_b, n_b] = W
                Xa[n_b, :n_b] = W.conj()
                Xs.append(Xa)
            val = 0.5 * (m_val ** 2) * sum(float(np.real(np.trace(X @ X))) for X in Xs)
            for i_x in range(len(Xs)):
                for j_x in range(i_x + 1, len(Xs)):
                    C = Xs[i_x] @ Xs[j_x] - Xs[j_x] @ Xs[i_x]
                    val += -0.5 * (g_val ** 2) * float(np.real(np.trace(C @ C)))
            return val
        h_fd = 1e-4
        H_fd = np.zeros((q_dim, q_dim), dtype=np.float64)
        v0 = pot_eval(np.zeros(q_dim))
        for i in range(q_dim):
            ei = np.zeros(q_dim); ei[i] = h_fd
            H_fd[i, i] = (pot_eval(ei) - 2.0 * v0 + pot_eval(-ei)) / (h_fd ** 2)
            for j in range(i + 1, q_dim):
                ej = np.zeros(q_dim); ej[j] = h_fd
                val_ij = (pot_eval(ei + ej) - pot_eval(ei - ej) - pot_eval(-ei + ej) + pot_eval(-ei - ej)) / (4.0 * h_fd ** 2)
                H_fd[i, j] = H_fd[j, i] = val_ij
        return H_fd

    # (i) Commuting D=3, N_BH=2 (A^2 = diag(1,-1), A^3 = 0, m=1, r=2): transverse potential stiffening vs kinetic-only
    As_comm_d3 = [np.diag([1.0, -1.0]).astype(np.complex128), np.zeros((2, 2), dtype=np.complex128)]
    K_c3, V_c3_g1 = full_eq1_real_KV(As_comm_d3, 2.0, 1.0, 1.0)
    fd_err_comm = float(np.max(np.abs(V_c3_g1 - fd_eq1_potential_hessian(As_comm_d3, 2.0, 1.0, 1.0))))
    assert fd_err_comm < 1e-7
    comm_d3_rows = []
    Z_c3 = 1.0 + 1.0 / 4.0
    F2_c3 = 2.0 * (Z_c3 ** 0.25) / (1.0 + np.sqrt(Z_c3))
    p_iso_only = float(1.0 - F2_c3 ** 4)
    for g_c in [0.1, 1.0, 5.0, 20.0, 100.0]:
        K_loc, V_loc = full_eq1_real_KV(As_comm_d3, 2.0, 1.0, g_c)
        B_loc = gauss_precision_mat(K_loc, V_loc)
        w_bare = np.sqrt(1.0 + (g_c * 2.0) ** 2)
        nu_loc = np.sqrt(1.0 + (g_c ** 2) * 5.0)
        F3_loc = 2.0 * np.sqrt(w_bare * nu_loc) / (w_bare + nu_loc)
        p_full_bare = 1.0 - gauss_vac_fidelity(w_bare * np.eye(8), B_loc)
        p_full_pot_ref = 1.0 - gauss_vac_fidelity(sqrt_pos_herm(V_loc), B_loc)
        assert abs(p_full_bare - (1.0 - (F2_c3 ** 4) * (F3_loc ** 4))) < 1e-13
        assert abs(p_full_pot_ref - p_iso_only) < 1e-13
        comm_d3_rows.append({
            "g": g_c,
            "p_off_isotropic_pot_formula": p_iso_only,
            "p_off_full_quad_bare_ref": p_full_bare,
            "p_off_full_quad_V_ref": p_full_pot_ref,
        })
    # (ii) Non-commuting D=3, N_BH=2 (A^2 = sigma_z, A^3 = 0.5*sigma_x, m=0, g=1, r=1.5): [K, V] != 0
    As_nc_d3 = [np.diag([1.0, -1.0]).astype(np.complex128), np.array([[0.0, 0.5], [0.5, 0.0]], dtype=np.complex128)]
    K_nc3, V_nc3 = full_eq1_real_KV(As_nc_d3, 1.5, 0.0, 1.0)
    fd_err_nc = float(np.max(np.abs(V_nc3 - fd_eq1_potential_hessian(As_nc_d3, 1.5, 0.0, 1.0))))
    assert fd_err_nc < 1e-7
    V_nc3_min_eig = float(np.linalg.eigvalsh(V_nc3)[0])
    KV_comm_norm = float(np.linalg.norm(K_nc3 @ V_nc3 - V_nc3 @ K_nc3, "fro"))
    assert V_nc3_min_eig > 1.32 and KV_comm_norm > 1.88
    B_nc3 = gauss_precision_mat(K_nc3, V_nc3)
    pvac_nc3_Vref = gauss_vac_fidelity(sqrt_pos_herm(V_nc3), B_nc3)
    Z_nc3 = 1.0 + 1.25 / (1.5 ** 2)
    pvac_nc3_kin_only = float((2.0 * (Z_nc3 ** 0.25) / (1.0 + np.sqrt(Z_nc3))) ** 4)
    assert abs(pvac_nc3_Vref - pvac_nc3_kin_only) > 5e-4
    # (iii) Commuting massless D=2,3,4 family (A^2 = diag(1,-1), A^{b>2}=0, m=0, g=1, r=2): exponent 2(D-1)N_BH vs 2N_BH
    comm_D_scaling = {}
    for D_sc in [2, 3, 4]:
        As_sc = [np.diag([1.0, -1.0]).astype(np.complex128)] + [np.zeros((2, 2), dtype=np.complex128) for _ in range(D_sc - 2)]
        K_sc, V_sc = full_eq1_real_KV(As_sc, 2.0, 0.0, 1.0)
        B_sc = gauss_precision_mat(K_sc, V_sc)
        pv_bare_sc = gauss_vac_fidelity(2.0 * np.eye(2 * (D_sc - 1) * 2), B_sc)
        pv_vref_sc = gauss_vac_fidelity(sqrt_pos_herm(V_sc), B_sc)
        assert abs(pv_bare_sc - F2_c3 ** (4 * (D_sc - 1))) < 1e-13
        assert abs(pv_vref_sc - F2_c3 ** 4) < 1e-13
        comm_D_scaling[f"D_{D_sc}"] = {
            "p_vac_bare_ref": pv_bare_sc,
            "p_vac_V_ref": pv_vref_sc,
            "bare_exponent_err": float(abs(pv_bare_sc - F2_c3 ** (4 * (D_sc - 1)))),
            "V_ref_exponent_err": float(abs(pv_vref_sc - F2_c3 ** 4)),
        }
    out["full_quadratic_hessian_D3_audit"] = {
        "fd_hessian_err_commuting": fd_err_comm,
        "fd_hessian_err_noncommuting": fd_err_nc,
        "commuting_D3_g_sweep": comm_d3_rows,
        "noncommuting_D3_sigma_z_half_sigma_x": {
            "V_min_eig": V_nc3_min_eig,
            "KV_commutator_fro": KV_comm_norm,
            "p_vac_kinetic_only_formula": pvac_nc3_kin_only,
            "p_vac_full_quad_V_ref": pvac_nc3_Vref,
            "abs_diff": float(abs(pvac_nc3_Vref - pvac_nc3_kin_only)),
        },
        "commuting_massless_D_scaling": comm_D_scaling,
    }

    # Operational reference-vacuum half-overlap radius (exact within the frozen-background quadratic reduction of Eq. (10) in D=2 and commuting D>=3 relative to B_0=sqrt(V)):
    # p_vac(r; N_BH) = [2 Z^{1/4} / (1 + Z^{1/2})]^{2 N_BH}, Z = 1 + (R_BH/r)^2
    anderson = {}
    for N_bh in [2, 8, 32, 128, 512]:
        exp_pow = 2 * N_bh
        lo, hi = 1e-8, 50.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            Z = 1.0 + mid
            pv = (2.0 * (Z ** 0.25) / (1.0 + np.sqrt(Z))) ** exp_pow
            if pv > 0.5:
                lo = mid
            else:
                hi = mid
        r_half = float(1.0 / np.sqrt(0.5 * (lo + hi)))
        r_asym = float((N_bh / (16.0 * np.log(2.0))) ** 0.25)
        Z_at_2R = 1.0 + 0.25
        pv_2R = float((2.0 * (Z_at_2R ** 0.25) / (1.0 + np.sqrt(Z_at_2R))) ** exp_pow)
        anderson[f"NBH_{N_bh}"] = {
            "r_half_over_RBH": r_half,
            "r_asym_formula": r_asym,
            "ratio_exact_to_asym": float(r_half / r_asym),
            "p_vac_at_2RBH": pv_2R,
            "r_half_over_Rdir_D4": float(r_half * np.sqrt(3.0)),
            "r_half_over_Rdir_D10": float(r_half * np.sqrt(9.0)),
        }
    out["anderson_stretched_horizon"] = anderson
    return out


# ===========================================================================
# MODULE Q3: SW Dictionary, Dynamical Quantum Infall r(t), & Pechukas Map
# ===========================================================================

def run_Q3():
    print("[Q3] Running SW Dictionary V_u^SW, Dynamical Infall r(t) & Full-Singlet Pechukas Map...")
    out = {}
    m, g_strong, R_bh = 1.0, 20.0, 1.0
    K_str = 5
    q0, m_bh = np.sqrt(2.0) * R_bh, 2.0
    I_s = np.eye(K_str + 1)

    # Q3A: Static horizon-approach scan (bare vs 1st-order SW-dressed dictionary V^SW)
    # Primary scan at converged N_bh_osc=16, K_str=5 + explicit cutoff-convergence audit (8,5), (12,5), (16,5), (12,7)
    def run_static_sw_scan(N_bh_loc, K_str_loc):
        dq_l, pq_l = build_osc_ops(N_bh_loc, m_bh)
        q_l = dq_l + q0 * np.eye(N_bh_loc + 1)
        q2_l, p2_l, Sq_l = q_l @ q_l, pq_l @ pq_l, q_l @ pq_l + pq_l @ q_l
        H_bh_l = 0.5 * (p2_l + (m_bh ** 2) * (dq_l @ dq_l))
        I_bh_l, I_s_l = np.eye(N_bh_loc + 1), np.eye(K_str_loc + 1)
        rows_l = []
        for r_cur in [10.0, 5.0, 3.0, 2.0, 1.5]:
            w = np.sqrt(m ** 2 + (g_strong * r_cur) ** 2)
            R2_s, P2_s, D_s, H_s = build_radial_2d_ops(K_str_loc, w)
            H_0_all = np.kron(np.kron(H_bh_l, I_s_l), I_s_l) + np.kron(np.kron(I_bh_l, H_s), I_s_l) + np.kron(np.kron(I_bh_l, I_s_l), H_s)
            L2_p = np.kron(np.kron(q2_l, P2_s), I_s_l) + np.kron(np.kron(p2_l, R2_s), I_s_l) - \
                   0.5 * np.kron(np.kron(Sq_l, D_s), I_s_l) - np.eye((N_bh_loc + 1) * (K_str_loc + 1) ** 2)
            L2_m = np.kron(np.kron(q2_l, I_s_l), P2_s) + np.kron(np.kron(p2_l, I_s_l), R2_s) - \
                   0.5 * np.kron(np.kron(Sq_l, I_s_l), D_s) - np.eye((N_bh_loc + 1) * (K_str_loc + 1) ** 2)
            V_int = (L2_p + L2_m) / (4.0 * r_cur ** 2)
            H_tot = H_0_all + V_int
            _, ec = eigh(0.5 * (H_tot + H_tot.conj().T))
            gs = ec[:, 0]
            psi = gs.reshape(N_bh_loc + 1, K_str_loc + 1, K_str_loc + 1)
            p_off_bare = 1.0 - float(np.sum(np.abs(psi[:, 0, 0]) ** 2))
            top_bh_prob = float(np.sum(np.abs(psi[-1, :, :]) ** 2))

            dim_all = H_tot.shape[0]
            P0_idx = [b * ((K_str_loc + 1) ** 2) for b in range(N_bh_loc + 1)]
            Q0_idx = [i for i in range(dim_all) if i not in P0_idx]
            E0_diag = np.real(np.diag(H_0_all))
            S_sw = np.zeros((dim_all, dim_all), dtype=np.complex128)
            for p in P0_idx:
                for q in Q0_idx:
                    if abs(V_int[q, p]) > 1e-14:
                        S_sw[q, p] = V_int[q, p] / (E0_diag[p] - E0_diag[q])
                        S_sw[p, q] = -S_sw[q, p].conjugate()
            U_sw = expm(S_sw)
            gs_sw = (U_sw.conj().T @ gs).reshape(N_bh_loc + 1, K_str_loc + 1, K_str_loc + 1)
            p_off_sw = 1.0 - float(np.sum(np.abs(gs_sw[:, 0, 0]) ** 2))

            svals = svdvals(gs.reshape(N_bh_loc + 1, (K_str_loc + 1) ** 2))
            pr = svals ** 2; pr = pr[pr > 1e-15]
            S_vn = float(-np.sum(pr * np.log(pr)))
            rows_l.append({
                "r": r_cur,
                "R_over_r": R_bh / r_cur,
                "p_off_bare": p_off_bare,
                "p_off_sw1": p_off_sw,
                "sw_suppression": float(p_off_bare / max(p_off_sw, 1e-16)),
                "top_bh_shell_prob": top_bh_prob,
                "S_vN_bh_str": S_vn,
            })
        return rows_l

    sw_scan_8_5 = run_static_sw_scan(8, 5)
    sw_scan_12_5 = run_static_sw_scan(12, 5)
    sw_scan_16_5 = run_static_sw_scan(16, 5)
    sw_scan_12_7 = run_static_sw_scan(12, 7)
    # Verify < 0.3% convergence between N_bh=12 and N_bh=16 even at r=1.5, and < 2e-6 across all r in K_str
    rel_12_16_r1p5 = abs(sw_scan_16_5[-1]["sw_suppression"] - sw_scan_12_5[-1]["sw_suppression"]) / sw_scan_16_5[-1]["sw_suppression"]
    rel_k5_k7_all_r = [
        float(abs(b["sw_suppression"] - a["sw_suppression"]) / b["sw_suppression"])
        for a, b in zip(sw_scan_12_5, sw_scan_12_7)
    ]
    rel_k5_k7_r1p5 = rel_k5_k7_all_r[-1]
    max_rel_k5_k7_all_r = float(max(rel_k5_k7_all_r))
    assert rel_12_16_r1p5 < 0.003 and rel_k5_k7_r1p5 < 1e-4 and max_rel_k5_k7_all_r < 2e-6
    out["sw_horizon_scan"] = sw_scan_16_5
    out["sw_cutoff_convergence"] = {
        "Nbh8_K5": [x["sw_suppression"] for x in sw_scan_8_5],
        "Nbh12_K5": [x["sw_suppression"] for x in sw_scan_12_5],
        "Nbh16_K5": [x["sw_suppression"] for x in sw_scan_16_5],
        "Nbh12_K7": [x["sw_suppression"] for x in sw_scan_12_7],
        "rel_diff_12_vs_16_at_r1p5": float(rel_12_16_r1p5),
        "rel_diff_K5_vs_K7_at_r1p5": float(rel_k5_k7_r1p5),
        "rel_diff_K5_vs_K7_all_r": rel_k5_k7_all_r,
        "max_rel_diff_K5_vs_K7_all_r": max_rel_k5_k7_all_r,
    }

    # Q3B: Full Quantum Dynamical Radial Infall r(t) (exact SU(1,1) Wilson-line parallel transport)
    # High-resolution sparse grid r in [0.25, 10.75] (Nr=651, dr=0.01615), Gaussian sig_r=0.55,
    # g=12.0, m_X=0, probe reduced mass mu=1, strict wall-contact assertion P(wall) < 5e-5,
    # dual radial-string entropies (dressed-label S(C C^dag) vs. fixed-string-coordinate S(rho_r)),
    # bare-basis increment Delta p_bare(t) and instantaneous local-squeezed-vacuum reference p_ref(t), truncated vs. exact Laguerre
    # overlap audit (K=3 -> K=4), spatial-refinement audit (Nr=651 vs Nr=901), and inner-boundary audit.
    O_chk = radial_2d_overlap_matrix(10, 5.0, 7.2)
    su11_err = float(abs(O_chk[0, 0] - 2.0 * np.sqrt(36.0) / 12.2))
    assert su11_err < 1e-13
    out["su11_overlap_err"] = su11_err
    O_trunc_K3 = radial_2d_overlap_matrix(3, 5.0, 7.2)
    O_exact_K3 = radial_2d_exact_laguerre_overlap(3, 5.0, 7.2)
    assert abs(O_trunc_K3[3, 3] - 0.855723) < 1e-5
    assert abs(O_exact_K3[3, 3] - 0.630312) < 1e-5

    def build_and_run_infall(N_r_loc, r_lo, r_hi, K_inf_loc, g_inf_loc, susy_cancel, p0_init, t_list,
                             r0_init=7.0, sig_r=0.70, use_exact_laguerre=False, compute_fixed_entropy=True):
        r_grid = np.linspace(r_lo, r_hi, N_r_loc)
        dr = r_grid[1] - r_grid[0]
        n_s = K_inf_loc + 1
        d_str = n_s * n_s
        dim_inf = N_r_loc * d_str
        omega_arr = np.sqrt(m ** 2 + (g_inf_loc * r_grid) ** 2)
        Z_arr = 1.0 + (R_bh ** 2) / (r_grid ** 2)
        w_tilde_arr = omega_arr / np.sqrt(Z_arr)
        W_sq_arr = np.sqrt(Z_arr) * omega_arr
        ov_fn = radial_2d_exact_laguerre_overlap if use_exact_laguerre else radial_2d_overlap_matrix

        rows, cols, vals = [], [], []
        for j in range(N_r_loc):
            base = j * d_str
            for kp in range(n_s):
                for km in range(n_s):
                    idx = base + kp * n_s + km
                    vdiag = (2.0 * (kp + km) if susy_cancel else (2 * kp + 2 * km + 2.0)) * W_sq_arr[j] + 1.0 / (dr ** 2)
                    rows.append(idx); cols.append(idx); vals.append(vdiag)
            if j + 1 < N_r_loc:
                O1 = ov_fn(K_inf_loc, w_tilde_arr[j], w_tilde_arr[j + 1])
                O2 = (-0.5 / (dr ** 2)) * np.kron(O1, O1)
                b2 = (j + 1) * d_str
                for a in range(d_str):
                    for b in range(d_str):
                        if abs(O2[a, b]) > 1e-15:
                            rows.append(base + a); cols.append(b2 + b); vals.append(O2[a, b])
                            rows.append(b2 + b); cols.append(base + a); vals.append(O2[a, b])
        H_sp = csc_matrix((vals, (rows, cols)), shape=(dim_inf, dim_inf))

        c_bare_list = []
        ov_finK_arr = np.zeros(N_r_loc, dtype=np.float64)
        for j in range(N_r_loc):
            O_bs = ov_fn(K_inf_loc, w_tilde_arr[j], omega_arr[j])
            v1 = O_bs[:, 0]
            c_vec = np.kron(v1, v1)
            c_bare_list.append(c_vec)
            ov_finK_arr[j] = float(abs(c_vec[0]) ** 2)
        ov_exact_arr = (2.0 * np.sqrt(omega_arr * w_tilde_arr) / (omega_arr + w_tilde_arr)) ** 4

        psi_r = np.exp(-0.5 * ((r_grid - r0_init) / sig_r) ** 2) * np.exp(1j * p0_init * (r_grid - r0_init))
        psi_r /= np.linalg.norm(psi_r)
        psi0 = np.zeros(dim_inf, dtype=np.complex128)
        psi0[0::d_str] = psi_r
        # Static t=0 bare-vacuum mismatch and instantaneous local-squeezed-vacuum reference baseline
        M0 = psi0.reshape(N_r_loc, d_str)
        prob_r0 = np.sum(np.abs(M0) ** 2, axis=1)
        p_bare_vac_0 = sum(float(abs(np.vdot(c_bare_list[j], M0[j, :])) ** 2) for j in range(N_r_loc))
        p_off_bare_0 = max(0.0, 1.0 - p_bare_vac_0)
        p_ref_exact_0 = float(np.sum(prob_r0 * (1.0 - ov_exact_arr)))
        p_ref_finiteK_0 = float(np.sum(prob_r0 * (1.0 - ov_finK_arr)))

        traj = []
        psi_cur = psi0.copy()
        t_prev = 0.0
        for t in t_list:
            dt = float(t) - t_prev
            if dt > 0.0:
                psi_cur = expm_multiply(-1j * dt * H_sp, psi_cur)
                t_prev = float(t)
            M = psi_cur.reshape(N_r_loc, d_str)
            prob_r = np.sum(np.abs(M) ** 2, axis=1)
            wall_prob = float(np.sum(prob_r[:5]) + np.sum(prob_r[-5:]))
            assert wall_prob < 5e-4, f"Dirichlet wall contact at t={t}: wall_prob={wall_prob}"
            r_mean = float(np.sum(r_grid * prob_r))
            p_off_sq = max(0.0, 1.0 - float(np.sum(np.abs(M[:, 0]) ** 2)))
            p_bare_vac = sum(float(abs(np.vdot(c_bare_list[j], M[j, :])) ** 2) for j in range(N_r_loc))
            p_off_bare = max(0.0, 1.0 - p_bare_vac)
            p_ref_exact = float(np.sum(prob_r * (1.0 - ov_exact_arr)))
            p_ref_finiteK = float(np.sum(prob_r * (1.0 - ov_finK_arr)))
            sv = svdvals(M); pr = sv ** 2; pr = pr[pr > 1e-15]
            S_vn_dressed = float(-np.sum(pr * np.log(pr)))
            if compute_fixed_entropy:
                S_vn_fixed, purity_fixed, tr_err_r, min_eig_r = fixed_string_radial_entropy(M, w_tilde_arr)
                assert tr_err_r < 1e-9, f"Fixed-string rho_r trace error too large: {tr_err_r}"
                assert min_eig_r > -1e-10, f"Fixed-string rho_r non-PSD: {min_eig_r}"
            else:
                S_vn_fixed, purity_fixed, tr_err_r = 0.0, 1.0, 0.0
            ratio_tot = float(p_off_bare / p_off_sq) if p_off_sq > 1e-14 else None
            ratio_inc = float((p_off_bare - p_off_bare_0) / p_off_sq) if p_off_sq > 1e-14 else None
            traj.append({
                "t": float(t),
                "r_mean": r_mean,
                "R_over_r": float(R_bh / r_mean),
                "p_off_bare": p_off_bare,
                "delta_p_off_bare": float(p_off_bare - p_off_bare_0),
                "p_ref_exact": p_ref_exact,
                "p_ref_finiteK": p_ref_finiteK,
                "delta_p_ref_exact": float(p_ref_exact - p_ref_exact_0),
                "delta_p_ref_finiteK": float(p_ref_finiteK - p_ref_finiteK_0),
                "p_off_sq": p_off_sq,
                "ratio_bare_to_sq": ratio_tot,
                "ratio_delta_bare_to_sq": ratio_inc,
                "S_vN_dressed_label": S_vn_dressed,
                "S_vN_fixed_string": S_vn_fixed,
                "purity_fixed_string": purity_fixed,
                "rho_r_trace_err": tr_err_r,
                "wall_prob": wall_prob,
            })
        return traj

    t_bos = [0.00, 0.12, 0.24, 0.34, 0.42, 0.48, 0.53]
    t_sus = [0.00, 0.12, 0.24, 0.36, 0.48, 0.60, 0.72]
    tr_bos = build_and_run_infall(651, 0.25, 10.75, 3, 12.0, False, 0.0, t_bos, r0_init=7.0, sig_r=0.55)
    tr_sus = build_and_run_infall(651, 0.25, 10.75, 3, 12.0, True, -3.5, t_sus, r0_init=6.8, sig_r=0.55)
    assert tr_bos[0]["ratio_bare_to_sq"] is None and tr_bos[0]["ratio_delta_bare_to_sq"] is None
    assert tr_sus[0]["ratio_bare_to_sq"] is None and tr_sus[0]["ratio_delta_bare_to_sq"] is None
    bos_ref_share_finK = float(tr_bos[-1]["delta_p_ref_finiteK"] / tr_bos[-1]["delta_p_off_bare"])
    sus_ref_share_finK = float(tr_sus[-1]["delta_p_ref_finiteK"] / tr_sus[-1]["delta_p_off_bare"])
    bos_ref_share_exact = float(tr_bos[-1]["delta_p_ref_exact"] / tr_bos[-1]["delta_p_off_bare"])
    sus_ref_share_exact = float(tr_sus[-1]["delta_p_ref_exact"] / tr_sus[-1]["delta_p_off_bare"])
    assert 0.496 < bos_ref_share_finK < 0.498 and 0.915 < sus_ref_share_finK < 0.917
    assert 0.496 < bos_ref_share_exact < 0.498 and 0.915 < sus_ref_share_exact < 0.917
    # Exact-Laguerre hopping truncation audit (K=3 vs K=4)
    tr_bos_exK3 = build_and_run_infall(651, 0.25, 10.75, 3, 12.0, False, 0.0, [t_bos[-1]], r0_init=7.0, sig_r=0.55, use_exact_laguerre=True)
    tr_bos_exK4 = build_and_run_infall(651, 0.25, 10.75, 4, 12.0, False, 0.0, [t_bos[-1]], r0_init=7.0, sig_r=0.55, use_exact_laguerre=True)
    tr_sus_exK3 = build_and_run_infall(651, 0.25, 10.75, 3, 12.0, True, -3.5, [t_sus[-1]], r0_init=6.8, sig_r=0.55, use_exact_laguerre=True)
    tr_sus_exK4 = build_and_run_infall(651, 0.25, 10.75, 4, 12.0, True, -3.5, [t_sus[-1]], r0_init=6.8, sig_r=0.55, use_exact_laguerre=True)
    assert abs(tr_bos_exK3[0]["S_vN_fixed_string"] - tr_bos_exK4[0]["S_vN_fixed_string"]) < 1e-4
    assert abs(tr_sus_exK3[0]["S_vN_fixed_string"] - tr_sus_exK4[0]["S_vN_fixed_string"]) < 1e-4
    assert abs(tr_sus_exK3[0]["p_off_sq"] - tr_sus_exK4[0]["p_off_sq"]) < 1e-5
    # Spatial grid-refinement check (Nr=651 vs Nr=901 on [0.25, 10.75], including S(rho_r))
    tr_bos_ref = build_and_run_infall(901, 0.25, 10.75, 3, 12.0, False, 0.0, [t_bos[-1]], r0_init=7.0, sig_r=0.55, compute_fixed_entropy=True)
    tr_sus_ref = build_and_run_infall(901, 0.25, 10.75, 3, 12.0, True, -3.5, [t_sus[-1]], r0_init=6.8, sig_r=0.55, compute_fixed_entropy=True)
    assert abs(tr_bos_ref[0]["S_vN_fixed_string"] - 0.125272) < 1e-4
    assert abs(tr_sus_ref[0]["S_vN_fixed_string"] - 0.152867) < 1e-4
    # Inner-boundary sensitivity check (r_lo=0.25 vs r_lo=0.40 at Nr=651)
    tr_bos_bnd = build_and_run_infall(651, 0.40, 10.40, 3, 12.0, False, 0.0, [t_bos[-1]], r0_init=7.0, sig_r=0.55, compute_fixed_entropy=False)
    tr_sus_bnd = build_and_run_infall(651, 0.40, 10.40, 3, 12.0, True, -3.5, [t_sus[-1]], r0_init=6.8, sig_r=0.55, compute_fixed_entropy=False)
    bos_rel_err = float(abs(tr_bos[-1]["p_off_sq"] - tr_bos_ref[0]["p_off_sq"]) / tr_bos_ref[0]["p_off_sq"])
    sus_rel_err = float(abs(tr_sus[-1]["p_off_sq"] - tr_sus_ref[0]["p_off_sq"]) / tr_sus_ref[0]["p_off_sq"])
    bos_bnd_err = float(abs(tr_bos[-1]["p_off_sq"] - tr_bos_bnd[0]["p_off_sq"]) / tr_bos[-1]["p_off_sq"])
    sus_bnd_err = float(abs(tr_sus[-1]["p_off_sq"] - tr_sus_bnd[0]["p_off_sq"]) / tr_sus[-1]["p_off_sq"])
    assert max(x["wall_prob"] for x in tr_bos) < 5e-5 and max(x["wall_prob"] for x in tr_sus) < 5e-5
    assert bos_rel_err < 0.025 and sus_rel_err < 0.025, f"Grid unconverged: {bos_rel_err}, {sus_rel_err}"
    assert bos_bnd_err < 0.01 and sus_bnd_err < 0.05, f"Boundary sensitivity too large: {bos_bnd_err}, {sus_bnd_err}"
    out["infall_bosonic_YM"] = tr_bos
    out["infall_susy_BFSS"] = tr_sus
    out["infall_grid_audit"] = {
        "N_r": 651, "r_min": 0.25, "r_max": 10.75, "g_inf": 12.0, "sig_r": 0.55, "r0_bos": 7.0, "r0_sus": 6.8, "m_X": 0.0, "mu_reduced": 1.0,
        "bos_max_wall_prob": float(max(x["wall_prob"] for x in tr_bos)),
        "sus_max_wall_prob": float(max(x["wall_prob"] for x in tr_sus)),
        "bos_grid_rel_err_651_vs_901": bos_rel_err,
        "sus_grid_rel_err_651_vs_901": sus_rel_err,
        "bos_S_fixed_Nr651": tr_bos[-1]["S_vN_fixed_string"],
        "bos_S_fixed_Nr901": tr_bos_ref[0]["S_vN_fixed_string"],
        "sus_S_fixed_Nr651": tr_sus[-1]["S_vN_fixed_string"],
        "sus_S_fixed_Nr901": tr_sus_ref[0]["S_vN_fixed_string"],
        "bos_boundary_rel_err_0p25_vs_0p40": bos_bnd_err,
        "sus_boundary_rel_err_0p25_vs_0p40": sus_bnd_err,
        "K3_u5_v7p2_entry33_trunc_expm": float(O_trunc_K3[3, 3]),
        "K3_u5_v7p2_entry33_exact_laguerre": float(O_exact_K3[3, 3]),
        "bos_t0_static_p_off_bare": tr_bos[0]["p_off_bare"],
        "sus_t0_static_p_off_bare": tr_sus[0]["p_off_bare"],
        "bos_end_p_ref_finiteK": tr_bos[-1]["p_ref_finiteK"],
        "sus_end_p_ref_finiteK": tr_sus[-1]["p_ref_finiteK"],
        "bos_end_p_ref_exact": tr_bos[-1]["p_ref_exact"],
        "sus_end_p_ref_exact": tr_sus[-1]["p_ref_exact"],
        "bos_delta_p_ref_over_delta_bare_finiteK": bos_ref_share_finK,
        "sus_delta_p_ref_over_delta_bare_finiteK": sus_ref_share_finK,
        "bos_delta_p_ref_over_delta_bare_exact": bos_ref_share_exact,
        "sus_delta_p_ref_over_delta_bare_exact": sus_ref_share_exact,
        "bos_t0_purity_fixed_string": tr_bos[0]["purity_fixed_string"],
        "sus_t0_purity_fixed_string": tr_sus[0]["purity_fixed_string"],
        "bos_exact_laguerre_S_fixed_K3": tr_bos_exK3[0]["S_vN_fixed_string"],
        "bos_exact_laguerre_S_fixed_K4": tr_bos_exK4[0]["S_vN_fixed_string"],
        "sus_exact_laguerre_S_fixed_K3": tr_sus_exK3[0]["S_vN_fixed_string"],
        "sus_exact_laguerre_S_fixed_K4": tr_sus_exK4[0]["S_vN_fixed_string"],
        "sus_exact_laguerre_p_off_sq_K3": tr_sus_exK3[0]["p_off_sq"],
        "sus_exact_laguerre_p_off_sq_K4": tr_sus_exK4[0]["p_off_sq"],
    }

    # Q3C: Exact Full-Singlet Pechukas Reduced Dynamics (Choi min_eig vs R_BH/r)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    H_bh2 = np.diag([0.0, 1.0]).astype(np.complex128)
    A_hat = np.eye(2, dtype=np.complex128) + 0.35 * sz + 0.25 * sx
    I_bh2 = np.eye(2, dtype=np.complex128)
    basis_2 = [
        np.array([[1, 0], [0, 0]], dtype=np.complex128),
        np.array([[0, 1], [0, 0]], dtype=np.complex128),
        np.array([[0, 0], [1, 0]], dtype=np.complex128),
        np.array([[0, 0], [0, 1]], dtype=np.complex128),
    ]
    dim_str_p = (K_str + 1) ** 2
    t_pech = 1.5
    pech_scan = []
    for r_cur in [10.0, 5.0, 3.0, 2.0, 1.5, 1.2]:
        w = np.sqrt(m ** 2 + (g_strong * r_cur) ** 2)
        _, P2_s, _, H_s = build_radial_2d_ops(K_str, w)
        q2_op = 2.0 * (R_bh ** 2) * (A_hat @ A_hat)
        H_tot2 = np.kron(np.kron(H_bh2, I_s), I_s) + np.kron(np.kron(I_bh2, H_s), I_s) + \
                 np.kron(np.kron(I_bh2, I_s), H_s) + \
                 (np.kron(np.kron(q2_op, P2_s), I_s) + np.kron(np.kron(q2_op, I_s), P2_s)) / (4.0 * r_cur ** 2)
        _, ec0 = eigh(0.5 * (H_tot2 + H_tot2.conj().T))
        V_ent = ec0[:, :2]
        H_ev2 = H_tot2 + 0.5 * np.kron(np.kron(sx, I_s), I_s)
        eve, ece = eigh(0.5 * (H_ev2 + H_ev2.conj().T))
        U_t = (ece * np.exp(-1j * t_pech * eve)) @ ece.conj().T
        L0 = np.zeros((4, 4), dtype=np.complex128)
        Lt = np.zeros((4, 4), dtype=np.complex128)
        for col, E_ab in enumerate(basis_2):
            rt0 = V_ent @ E_ab @ V_ent.conj().T
            rtt = U_t @ rt0 @ U_t.conj().T
            L0[:, col] = np.einsum("aibi->ab", rt0.reshape(2, dim_str_p, 2, dim_str_p)).reshape(4, order="F")
            Lt[:, col] = np.einsum("aibi->ab", rtt.reshape(2, dim_str_p, 2, dim_str_p)).reshape(4, order="F")
        Phi_p = Lt @ np.linalg.inv(L0)
        J_p = choi_from_superop(Phi_p, 2)
        J_p = 0.5 * (J_p + J_p.conj().T)
        eigs_J = np.linalg.eigvalsh(J_p)
        pech_scan.append({
            "r": r_cur,
            "R_over_r": R_bh / r_cur,
            "ent_defect_L0": float(1.0 - np.min(svdvals(L0))),
            "choi_min_eig": float(eigs_J[0]),
            "pechukas_negativity": float(np.sum(np.abs(eigs_J[eigs_J < 0]))),
        })
    out["pechukas_singlet_scan"] = pech_scan

    # Q3D: Commuting-Evolution Unitary CPTP Control (initial contraction != non-CP)
    # Different squeezed widths R0=0.5, R1=1.0 at m=g=1, r=2, t=1.5 with U_t V = V U_L(t) => Phi_t = Ad_{U_L(t)} CPTP
    r_ctrl = 2.0
    w_ctrl = np.sqrt(1.0 + r_ctrl ** 2)
    z0_c, z1_c = 1.0 + (0.5 ** 2) / (r_ctrl ** 2), 1.0 + (1.0 ** 2) / (r_ctrl ** 2)
    b0_c, b1_c = w_ctrl / np.sqrt(z0_c), w_ctrl / np.sqrt(z1_c)
    eta_ctrl = float((2.0 * np.sqrt(b0_c * b1_c) / (b0_c + b1_c)) ** 2)
    E_ctrl = np.array([2.0 * w_ctrl * np.sqrt(z0_c), 2.0 * w_ctrl * np.sqrt(z1_c) + 1.0])
    U_L_ctrl = np.diag(np.exp(-1j * t_pech * E_ctrl))
    L0_ctrl = np.diag([1.0, eta_ctrl, eta_ctrl, 1.0]).astype(np.complex128)
    U_L_sup = superop_from_kraus([U_L_ctrl], 2)
    Lt_ctrl = U_L_sup @ L0_ctrl
    Phi_ctrl = Lt_ctrl @ np.linalg.inv(L0_ctrl)
    J_ctrl = choi_from_superop(Phi_ctrl, 2)
    J_ctrl = 0.5 * (J_ctrl + J_ctrl.conj().T)
    eigs_ctrl = np.linalg.eigvalsh(J_ctrl)
    assert 0.0 < eta_ctrl < 1.0
    assert float(np.linalg.norm(Phi_ctrl - U_L_sup)) < 1e-13
    assert float(eigs_ctrl[0]) > -1e-13
    out["pechukas_commuting_unitary_control"] = {
        "eta_overlap": eta_ctrl,
        "initial_contraction_defect": float(1.0 - eta_ctrl),
        "phi_vs_unitary_err": float(np.linalg.norm(Phi_ctrl - U_L_sup)),
        "choi_min_eig": float(eigs_ctrl[0]),
    }
    return out


# ===========================================================================
# MODULE Q4: Exact & Universal Quantitative epsilon-RS Rigidity + No-Go
# ===========================================================================

def run_Q4():
    print("[Q4] Running Exact & Adversarial epsilon-RS Rigidity, Two-Observer CPL & 4 No-Go Bounds...")
    out = {}

    # Q4A: d=4 non-idempotent Choi-rank-2 absorbing blocks
    d4 = 4
    P1 = np.diag([1, 1, 0, 0]).astype(np.complex128)
    P2 = np.diag([0, 0, 1, 1]).astype(np.complex128)
    g1, th = 0.4, 0.35
    K1a = np.zeros((4, 4), dtype=np.complex128); K1a[0, 0] = 1.0; K1a[1, 1] = np.sqrt(1 - g1)
    K1b = np.zeros((4, 4), dtype=np.complex128); K1b[0, 1] = np.sqrt(g1)
    U2 = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]], dtype=np.complex128)
    K2a = np.zeros((4, 4), dtype=np.complex128); K2a[2:4, 2:4] = np.sqrt(0.7) * U2
    K2b = np.zeros((4, 4), dtype=np.complex128); K2b[2:4, 2:4] = np.sqrt(0.3) * np.array([[1, 0], [0, -1]])
    I1 = superop_from_kraus([K1a, K1b], d4)
    I2 = superop_from_kraus([K2a, K2b], d4)
    Phi4 = I1 + I2
    P1s, P2s = superop_from_kraus([P1], d4), superop_from_kraus([P2], d4)
    c, s = np.cos(0.4), np.sin(0.4)
    I1_in = superop_from_kraus([c * K1a + s * K1b, -s * K1a + c * K1b], d4)
    I1_mx = superop_from_kraus([c * K1a + s * K2a, K1b], d4)
    I2_mx = superop_from_kraus([-s * K1a + c * K2a, K2b], d4)
    out["exact_d4_nonidempotent"] = {
        "tp_err": float(np.linalg.norm(apply_superop(Phi4.conj().T, np.eye(d4)) - np.eye(d4))),
        "non_idempotence_I1": float(np.linalg.norm(I1 @ I1 - I1)),
        "non_idempotence_I2": float(np.linalg.norm(I2 @ I2 - I2)),
        "rs_cross_21": cp_dia_norm(I2 @ I1, d4),
        "rs_cross_12": cp_dia_norm(I1 @ I2, d4),
        "form_err_I1": float(np.linalg.norm(I1 - P1s @ Phi4)),
        "form_err_I2": float(np.linalg.norm(I2 - P2s @ Phi4)),
        "intra_U2_inert_err": float(np.linalg.norm(I1_in - I1)),
        "cross_U2_violation": cp_dia_norm(I2_mx @ I1_mx, d4),
    }
    assert out["exact_d4_nonidempotent"]["form_err_I1"] < 1e-14
    assert out["exact_d4_nonidempotent"]["form_err_I2"] < 1e-14
    assert out["exact_d4_nonidempotent"]["intra_U2_inert_err"] < 1e-14

    # Q4A2: Transient-input exact RS test (state |3> decays 60% into block 1 and 40% into block 2,
    # proving I_x = P_x Phi(.) P_x = P_x_sup @ Phi, whereas P_x_sup @ Phi @ P_x_sup fails!)
    P1_tr = np.diag([1, 1, 0, 0]).astype(np.complex128)
    P2_tr = np.diag([0, 0, 1, 0]).astype(np.complex128)
    Kt1_a = K1a.copy()
    Kt1_b = K1b.copy()
    Kt1_c = np.zeros((4, 4), dtype=np.complex128); Kt1_c[0, 3] = np.sqrt(0.6)
    Kt2_a = np.zeros((4, 4), dtype=np.complex128); Kt2_a[2, 2] = 1.0
    Kt2_b = np.zeros((4, 4), dtype=np.complex128); Kt2_b[2, 3] = np.sqrt(0.4)
    It1 = superop_from_kraus([Kt1_a, Kt1_b, Kt1_c], d4)
    It2 = superop_from_kraus([Kt2_a, Kt2_b], d4)
    Phi_tr = It1 + It2
    P1_trs, P2_trs = superop_from_kraus([P1_tr], d4), superop_from_kraus([P2_tr], d4)
    tr_err_correct = float(np.linalg.norm(It1 - P1_trs @ Phi_tr))
    tr_err_wrong_double = float(np.linalg.norm(It1 - P1_trs @ Phi_tr @ P1_trs))
    assert tr_err_correct < 1e-14 and tr_err_wrong_double > 0.5
    out["exact_d4_transient_input"] = {
        "tp_err": float(np.linalg.norm(apply_superop(Phi_tr.conj().T, np.eye(d4)) - np.eye(d4))),
        "rs_cross_21": cp_dia_norm(It2 @ It1, d4),
        "rs_cross_12": cp_dia_norm(It1 @ It2, d4),
        "form_err_PxPhiPx": tr_err_correct,
        "wrong_double_proj_err": tr_err_wrong_double,
    }

    # Q4B: 4 Sharp No-Go channels with STRICT feasibility w1, w2 >= w_min = 0.1 (SLSQP + feasibility filter)
    d2 = 2
    def min_rs_defect_strict(Phi_S, w_min=0.1, n_starts=10):
        J = choi_from_superop(Phi_S, d2)
        J = 0.5 * (J + J.conj().T)
        ev, ec = eigh(J)
        keep = ev > 1e-11
        V = ec[:, keep] * np.sqrt(ev[keep])
        r = V.shape[1]
        def unpack(x):
            H = np.zeros((r, r), dtype=np.complex128)
            idx = 0
            for i in range(r):
                H[i, i] = x[idx]; idx += 1
            for i in range(r):
                for j in range(i + 1, r):
                    H[i, j] = x[idx] + 1j * x[idx + 1]
                    H[j, i] = x[idx] - 1j * x[idx + 1]
                    idx += 2
            e, u = eigh(H)
            return (u * (1.0 / (1.0 + np.exp(-np.clip(e, -25, 25))))) @ u.conj().T
        def eval_x(x):
            J1 = V @ unpack(x) @ V.conj().T
            S1 = superop_from_choi(J1, d2)
            S2 = superop_from_choi(J - J1, d2)
            w1, w2 = cp_dia_norm(S1, d2), cp_dia_norm(S2, d2)
            eps_val = max(cp_dia_norm(S2 @ S1, d2), cp_dia_norm(S1 @ S2, d2))
            return eps_val, w1, w2
        # Always seed exact feasible scalar split w1=w_min, w2=1-w_min => eps = w_min*(1-w_min) = 0.09
        best_eps = float(w_min * (1.0 - w_min))
        best_w1, best_w2 = w_min, 1.0 - w_min
        cons = [
            {"type": "ineq", "fun": lambda x: eval_x(x)[1] - w_min},
            {"type": "ineq", "fun": lambda x: eval_x(x)[2] - w_min},
        ]
        for s_idx in range(n_starts):
            if s_idx == 0:
                x0 = np.zeros(r * r)
                x0[:r] = np.log(w_min / (1.0 - w_min))
            else:
                x0 = RNG.normal(scale=1.5, size=r * r)
            res = minimize(lambda x: eval_x(x)[0], x0, method="SLSQP", constraints=cons,
                           options={"maxiter": 200, "ftol": 1e-12})
            eps_val, w1, w2 = eval_x(res.x)
            if w1 >= w_min - 1e-9 and w2 >= w_min - 1e-9 and eps_val < best_eps:
                best_eps, best_w1, best_w2 = float(eps_val), float(w1), float(w2)
        return {"eps_min": best_eps, "w1": best_w1, "w2": best_w2}

    Phi_depol = superop_from_kraus([
        0.5 * np.eye(2), 0.5 * np.array([[0, 1], [1, 0]]),
        0.5 * np.array([[0, -1j], [1j, 0]]), 0.5 * np.array([[1, 0], [0, -1]]),
    ], d2)
    Phi_flip = superop_from_kraus([np.array([[0, 1], [1, 0]], dtype=np.complex128)], d2)
    Phi_egh = superop_from_kraus([
        np.array([[1, 0], [0, 0]], dtype=np.complex128),
        np.array([[0, 1], [0, 0]], dtype=np.complex128),
    ], d2)
    p0 = 1.0 / (1.0 + np.exp(-1.0)); p1 = 1.0 - p0
    Phi_kms = 0.5 * np.eye(4, dtype=np.complex128) + 0.5 * superop_from_kraus([
        np.sqrt(p0) * np.array([[1, 0], [0, 0]]), np.sqrt(p0) * np.array([[0, 1], [0, 0]]),
        np.sqrt(p1) * np.array([[0, 0], [1, 0]]), np.sqrt(p1) * np.array([[0, 0], [0, 1]]),
    ], d2)
    res_depol = min_rs_defect_strict(Phi_depol)
    res_flip = min_rs_defect_strict(Phi_flip)
    res_egh = min_rs_defect_strict(Phi_egh)
    res_kms = min_rs_defect_strict(Phi_kms)
    analytic_floor = float(0.1 * 0.9 / (0.1 + 0.9))
    for nm, rv in [("depol", res_depol), ("flip", res_flip), ("egh", res_egh), ("kms", res_kms)]:
        assert rv["eps_min"] >= analytic_floor - 1e-7, f"Infeasible NoGo breach in {nm}: {rv}"
    out["nogo_channels_eps_min"] = {
        "depolarizing": res_depol["eps_min"],
        "bit_flip": res_flip["eps_min"],
        "rank1_EGH_replacer": res_egh["eps_min"],
        "primitive_KMS_p0p5": res_kms["eps_min"],
        "rank1_analytic_lower_bound_w0p1": analytic_floor,
    }

    # Q4C: Multistart strictly-feasible adversarial epsilon-RS lower-bound search on d=2 dephasing (0 <= M <= I)
    # Evaluates true 1->1 norm on Bloch sphere against actual half-open spectral projector P_1 = 1_{(1/2, 1]}(E_1)
    P0 = np.array([[1, 0], [0, 0]], dtype=np.complex128)
    P1 = np.array([[0, 0], [0, 1]], dtype=np.complex128)
    I0_c, I1_c = superop_from_kraus([P0], d2), superop_from_kraus([P1], d2)
    Phi_deph = I0_c + I1_c
    J_deph = choi_from_superop(Phi_deph, d2)
    ev, ec = eigh(0.5 * (J_deph + J_deph.conj().T))
    V_d = ec[:, ev > 1e-11] * np.sqrt(ev[ev > 1e-11])

    # Precompute dense deterministic Bloch-sphere pure-state probes for exact qubit 1->1 norm
    bloch_states = []
    for th_b in np.linspace(0.0, np.pi, 13):
        for ph_b in np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False):
            v = np.array([np.cos(0.5 * th_b), np.exp(1j * ph_b) * np.sin(0.5 * th_b)], dtype=np.complex128)
            bloch_states.append(np.outer(v, v.conj()))

    def qubit_1to1_norm(diff_S):
        vals = [float(np.sum(svdvals(apply_superop(diff_S, rho)))) for rho in bloch_states]
        idx_max = int(np.argmax(vals))
        th0 = np.linspace(0.0, np.pi, 13)[idx_max // 16]
        ph0 = np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)[idx_max % 16]
        def neg_tr(ang):
            v = np.array([np.cos(0.5 * ang[0]), np.exp(1j * ang[1]) * np.sin(0.5 * ang[0])], dtype=np.complex128)
            return -float(np.sum(svdvals(apply_superop(diff_S, np.outer(v, v.conj())))))
        res_p = minimize(neg_tr, np.array([th0, ph0]), method="Nelder-Mead", options={"maxiter": 120, "xatol": 1e-7, "fatol": 1e-9})
        return max(vals[idx_max], float(-res_p.fun))

    adv_scan = []
    for eps in [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        # Exact analytic extremal Kraus rotation theta = (1/2) arcsin(2*sqrt(eps))
        th_ex = 0.5 * np.arcsin(min(1.0, 2.0 * np.sqrt(eps)))
        K1_th = np.cos(th_ex) * P0 + np.sin(th_ex) * P1
        K2_th = -np.sin(th_ex) * P0 + np.cos(th_ex) * P1
        S1_th = superop_from_kraus([K1_th], d2)
        S2_th = superop_from_kraus([K2_th], d2)
        rs_th = max(cp_dia_norm(S2_th @ S1_th, d2), cp_dia_norm(S1_th @ S2_th, d2))
        assert abs(rs_th - eps) < 1e-13
        best_dist = qubit_1to1_norm(S1_th - I0_c)
        best_diag = max(float(np.sum(svdvals(apply_superop(S1_th - I0_c, P0)))),
                        float(np.sum(svdvals(apply_superop(S1_th - I0_c, P1)))))
        best_rs_achieved = rs_th

        for _ in range(12):
            x0 = RNG.normal(scale=2.0, size=4)
            def neg_obj(p):
                a = 1.0 / (1.0 + np.exp(-np.clip(p[0], -20, 20)))
                b = 1.0 / (1.0 + np.exp(-np.clip(p[1], -20, 20)))
                cmax = np.sqrt(max(0.0, min(a * b, (1.0 - a) * (1.0 - b))))
                cc = cmax * (1.0 / (1.0 + np.exp(-np.clip(p[2], -20, 20))))
                M = np.array([[a, cc * np.exp(1j * p[3])], [cc * np.exp(-1j * p[3]), b]], dtype=np.complex128)
                J1 = V_d @ M @ V_d.conj().T
                S1 = superop_from_choi(J1, d2)
                S2 = superop_from_choi(J_deph - J1, d2)
                rs = max(cp_dia_norm(S2 @ S1, d2), cp_dia_norm(S1 @ S2, d2))
                w1, w2 = cp_dia_norm(S1, d2), cp_dia_norm(S2, d2)
                E1 = 0.5 * (apply_superop(S1.conj().T, np.eye(d2)) + apply_superop(S1.conj().T, np.eye(d2)).conj().T)
                ev1, ec1 = eigh(E1)
                Px_s = (ec1 * (ev1 > 0.5).astype(float)) @ ec1.conj().T
                Px_sup = superop_from_kraus([Px_s], d2)
                d_val = float(np.sum(svdvals(choi_from_superop(S1 - Px_sup @ Phi_deph, d2)))) / d2
                pen = (1e8 * max(0.0, rs - eps) ** 2 + 1e4 * max(0.0, rs - eps) +
                       1e4 * max(0.0, 0.2 - min(w1, w2)) ** 2)
                return -d_val + pen
            res = minimize(neg_obj, x0, method="Nelder-Mead", options={"maxiter": 700})
            p = res.x
            a = 1.0 / (1.0 + np.exp(-np.clip(p[0], -20, 20)))
            b = 1.0 / (1.0 + np.exp(-np.clip(p[1], -20, 20)))
            cmax = np.sqrt(max(0.0, min(a * b, (1.0 - a) * (1.0 - b))))
            cc = cmax * (1.0 / (1.0 + np.exp(-np.clip(p[2], -20, 20))))
            M = np.array([[a, cc * np.exp(1j * p[3])], [cc * np.exp(-1j * p[3]), b]], dtype=np.complex128)
            S1 = superop_from_choi(V_d @ M @ V_d.conj().T, d2)
            S2 = superop_from_choi(J_deph - V_d @ M @ V_d.conj().T, d2)
            rs = max(cp_dia_norm(S2 @ S1, d2), cp_dia_norm(S1 @ S2, d2))
            # STRICT machine-precision feasibility constraint (zero slack!)
            if rs <= eps + 1e-11 and min(cp_dia_norm(S1, d2), cp_dia_norm(S2, d2)) >= 0.2 - 1e-9:
                E1 = 0.5 * (apply_superop(S1.conj().T, np.eye(d2)) + apply_superop(S1.conj().T, np.eye(d2)).conj().T)
                ev1, ec1 = eigh(E1)
                Px_s = (ec1 * (ev1 > 0.5).astype(float)) @ ec1.conj().T
                Px_sup = superop_from_kraus([Px_s], d2)
                target_S = Px_sup @ Phi_deph
                d_val_cur = qubit_1to1_norm(S1 - target_S)
                if d_val_cur > best_dist:
                    best_dist = d_val_cur
                    best_diag = max(float(np.sum(svdvals(apply_superop(S1 - target_S, P0)))),
                                    float(np.sum(svdvals(apply_superop(S1 - target_S, P1)))))
                    best_rs_achieved = rs
        univ_ub = float(2.0 * np.sqrt(2.0 * eps) + 2.0 * eps)
        assert best_dist <= univ_ub + 1e-9
        adv_scan.append({
            "eps": eps,
            "analytic_rs": rs_th,
            "achieved_rs": best_rs_achieved,
            "max_dist_adv": best_dist,
            "ratio_to_sqrt_eps": float(best_dist / np.sqrt(eps)),
            "diag_err": best_diag,
            "ratio_diag_to_eps": float(best_diag / eps),
            "universal_bound": univ_ub,
        })
    out["adversarial_epsilon_rs"] = adv_scan

    # Q4D: Imperfect channels (partial dephasing delta_c^2/4 attainability + sector-separated lower bound)
    partial_deph = []
    for dc in [0.5, 0.2, 0.1, 0.05, 0.01]:
        th_c = 0.5 * np.arcsin(dc)
        K1c = np.cos(th_c) * P0 + np.sin(th_c) * P1
        K2c = np.sin(th_c) * P0 + np.cos(th_c) * P1
        S1c, S2c = superop_from_kraus([K1c], d2), superop_from_kraus([K2c], d2)
        Phi_c = dc * np.eye(4, dtype=np.complex128) + (1.0 - dc) * Phi_deph
        assert np.linalg.norm(S1c + S2c - Phi_c) < 1e-13
        eps_c = cp_dia_norm(S2c @ S1c, d2)
        assert abs(eps_c - (dc ** 2) / 4.0) < 1e-13
        # Adversarial check over sector-separated CP splits (<0|E1|0> >= 0.5 >= <1|E1|1>)
        J_c = choi_from_superop(Phi_c, d2)
        evc, ecc = eigh(0.5 * (J_c + J_c.conj().T))
        Vc = ecc[:, evc > 1e-11] * np.sqrt(evc[evc > 1e-11])
        rc = Vc.shape[1]
        min_adv_c = eps_c
        for _ in range(30):
            H_r = RNG.normal(size=(rc, rc)) + 1j * RNG.normal(size=(rc, rc))
            H_r = 0.5 * (H_r + H_r.conj().T)
            er, ur = eigh(H_r)
            Mr = (ur * (1.0 / (1.0 + np.exp(-er)))) @ ur.conj().T
            S1r = superop_from_choi(Vc @ Mr @ Vc.conj().T, d2)
            S2r = superop_from_choi(J_c - Vc @ Mr @ Vc.conj().T, d2)
            E1r = apply_superop(S1r.conj().T, np.eye(d2))
            if float(np.real(E1r[0, 0])) >= 0.5 and float(np.real(E1r[1, 1])) <= 0.5:
                er_val = max(cp_dia_norm(S2r @ S1r, d2), cp_dia_norm(S1r @ S2r, d2))
                assert er_val >= (dc ** 2) / 4.0 - 1e-9
                min_adv_c = min(min_adv_c, er_val)
        partial_deph.append({"delta_c": dc, "eps_min_exact": eps_c, "analytic_dc2_over_4": (dc ** 2) / 4.0, "min_sector_sep_sampled": min_adv_c})
    out["partial_dephasing_exact"] = partial_deph

    mixing_pert = []
    for dl in [0.2, 0.1, 0.05, 0.01, 0.002]:
        Phi_m = (1.0 - dl) * Phi_deph + dl * Phi_depol
        S1m = superop_from_kraus([P0], d2) @ Phi_m
        S2m = superop_from_kraus([P1], d2) @ Phi_m
        assert np.linalg.norm(S1m + S2m - Phi_m) < 1e-13
        eps_m = cp_dia_norm(S2m @ S1m, d2)
        ex_m = 0.5 * dl * (1.0 - 0.5 * dl)
        assert abs(eps_m - ex_m) < 1e-13
        mixing_pert.append({"delta": dl, "eps_min_exact": eps_m, "analytic": ex_m})
    out["mixing_perturbation_exact"] = mixing_pert

    # Q4E: Two-Observer CPL Alignment (exact sin^2(phi) for rank-1 PVMs + general first-instrument contrast)
    two_obs = []
    for phi in [0.0, 0.1, 0.2, 0.3, np.pi / 4]:
        U = np.array([[np.cos(phi), -np.sin(phi)], [np.sin(phi), np.cos(phi)]], dtype=np.complex128)
        Q0, Q1 = U @ P0 @ U.conj().T, U @ P1 @ U.conj().T
        IB2_0, IB2_1 = superop_from_kraus([Q0], d2), superop_from_kraus([Q1], d2)
        cpl = max(cp_dia_norm(IB2_1 @ I0_c, d2), cp_dia_norm(IB2_0 @ I1_c, d2),
                  cp_dia_norm(I1_c @ IB2_0, d2), cp_dia_norm(I0_c @ IB2_1, d2))
        assert abs(cpl - np.sin(phi) ** 2) < 1e-13
        two_obs.append({"phi": float(phi), "cpl_contradiction": cpl, "sin2_phi": float(np.sin(phi) ** 2)})
    out["two_observer_cpl"] = two_obs
    # General first instrument I_x^(1)(rho) = (1/2) Tr(rho) |x><x| followed by phi=pi/4 PVM:
    # conditional error = sin^2(pi/4) = 0.5, while worst-case ordered joint error = (1/2) sin^2(pi/4) = 0.25
    e0_v, e1_v = np.array([1.0, 0.0], dtype=np.complex128), np.array([0.0, 1.0], dtype=np.complex128)
    I_prep0 = superop_from_kraus([np.outer(e0_v, e0_v) / np.sqrt(2.0), np.outer(e0_v, e1_v) / np.sqrt(2.0)], d2)
    I_prep1 = superop_from_kraus([np.outer(e1_v, e0_v) / np.sqrt(2.0), np.outer(e1_v, e1_v) / np.sqrt(2.0)], d2)
    U_q = np.array([[np.cos(np.pi / 4), -np.sin(np.pi / 4)], [np.sin(np.pi / 4), np.cos(np.pi / 4)]], dtype=np.complex128)
    Q0_q, Q1_q = U_q @ P0 @ U_q.conj().T, U_q @ P1 @ U_q.conj().T
    IB2_0q, IB2_1q = superop_from_kraus([Q0_q], d2), superop_from_kraus([Q1_q], d2)
    joint_gen_first = max(cp_dia_norm(IB2_1q @ I_prep0, d2), cp_dia_norm(IB2_0q @ I_prep1, d2))
    cond_gen_first = float(np.real(np.trace(Q1_q @ P0)))
    assert abs(joint_gen_first - 0.25) < 1e-13 and abs(cond_gen_first - 0.5) < 1e-13
    out["two_observer_general_first_contrast"] = {
        "phi": float(np.pi / 4),
        "conditional_error": cond_gen_first,
        "joint_error_max": joint_gen_first,
        "pvm_joint_error": 0.5,
    }

    # Q4F: Structural Boundary Witnesses (coarse-graining, 3-branch replacer, rare-branch, 3-branch dephasing, C(Phi))
    # (i) Coarse-graining non-uniqueness on C^3 diagonal dephasing
    eye3 = np.eye(3, dtype=np.complex128)
    P3 = [np.outer(eye3[:, j], eye3[:, j]) for j in range(3)]
    IA0, IA1 = superop_from_kraus([P3[0]], 3), superop_from_kraus([P3[1], P3[2]], 3)
    IB0, IB1 = superop_from_kraus([P3[1]], 3), superop_from_kraus([P3[0], P3[2]], 3)
    Phi_d3 = superop_from_kraus(P3, 3)
    assert np.linalg.norm(IA0 + IA1 - Phi_d3) < 1e-14 and np.linalg.norm(IB0 + IB1 - Phi_d3) < 1e-14
    cpl_A = max(cp_dia_norm(IA1 @ IA0, 3), cp_dia_norm(IA0 @ IA1, 3))
    cpl_B = max(cp_dia_norm(IB1 @ IB0, 3), cp_dia_norm(IB0 @ IB1, 3))
    diff_AB_P0 = float(np.sum(svdvals(apply_superop(IA0 - IB0, P3[0]))))
    assert cpl_A < 1e-14 and cpl_B < 1e-14 and abs(diff_AB_P0 - 1.0) < 1e-14
    # (ii) 3-branch rank-1 replacer K_j = |0><j| (pair (1,2) has 0 cross norm < 0.5, global max = 1.0)
    K_rep3 = [np.outer(eye3[:, 0], eye3[:, j]) for j in range(3)]
    S_rep3 = [superop_from_kraus([K], 3) for K in K_rep3]
    pair_12 = max(cp_dia_norm(S_rep3[2] @ S_rep3[1], 3), cp_dia_norm(S_rep3[1] @ S_rep3[2], 3))
    global_rep3 = max(cp_dia_norm(S_rep3[y] @ S_rep3[x], 3) for x in range(3) for y in range(3) if x != y)
    assert pair_12 < 1e-14 and abs(global_rep3 - 1.0) < 1e-14
    # (iii) Rare-branch joint vs conditional contradiction (p = 0.001)
    p_rare = 0.001
    eps_rare = p_rare * (1.0 - p_rare)
    cond_rare = 1.0 - p_rare
    ub_rare = float(2.0 * np.sqrt(2.0 * eps_rare) + 2.0 * eps_rare)
    assert p_rare <= ub_rare and cond_rare > 0.99
    # (iv) Partial-dephasing M=3 counterexamples to pairwise delta_c^2/4 (confirming M=2 necessity & safe delta_c^2/(4(M-1)) floor)
    pd_3branch = {}
    for tag, dc_3 in [("delta_0p9", 0.9), ("delta_0p96_rational", 24.0 / 25.0)]:
        a_3 = 0.5 * (1.0 + np.sqrt(1.0 - dc_3 ** 2))
        b_3 = 1.0 - a_3
        Ks_3 = [
            np.diag([np.sqrt(a_3), np.sqrt(b_3)]).astype(np.complex128),
            (np.diag([np.sqrt(b_3), np.sqrt(a_3)]) / np.sqrt(2.0)).astype(np.complex128),
            (np.diag([np.sqrt(b_3), np.sqrt(a_3)]) / np.sqrt(2.0)).astype(np.complex128),
        ]
        Ss_3 = [superop_from_kraus([K], d2) for K in Ks_3]
        Phi_dc3 = dc_3 * np.eye(4, dtype=np.complex128) + (1.0 - dc_3) * Phi_deph
        ch_res_3 = float(np.max(np.abs(sum(Ss_3) - Phi_dc3)))
        eps_3 = max(cp_dia_norm(Ss_3[y] @ Ss_3[x], d2) for x in range(3) for y in range(3) if x != y)
        floor_m2 = float((dc_3 ** 2) / 4.0)
        floor_m3 = float((dc_3 ** 2) / (4.0 * (3 - 1)))
        assert a_3 > 0.5 > b_3 and ch_res_3 < 1e-14
        assert eps_3 < floor_m2 and eps_3 >= floor_m3 - 1e-14
        pd_3branch[tag] = {
            "delta_c": float(dc_3),
            "a": float(a_3),
            "b": float(b_3),
            "epsilon_3branch": float(eps_3),
            "two_branch_floor_dc2_over_4": floor_m2,
            "safe_general_M3_floor_dc2_over_8": floor_m3,
            "channel_residual": ch_res_3,
        }
    # (v) Constructive Abelian output-commutant algebra C(Phi) on R = supp(Phi(I))
    def compute_output_commutant_dim(kraus_ops, d_dim):
        Phi_loc = superop_from_kraus(kraus_ops, d_dim)
        out_I = apply_superop(Phi_loc, np.eye(d_dim, dtype=np.complex128))
        out_I = 0.5 * (out_I + out_I.conj().T)
        ev_r, ec_r = eigh(out_I)
        V_R = ec_r[:, ev_r > 1e-10]
        d_R = V_R.shape[1]
        I_R = np.eye(d_R, dtype=np.complex128)
        eq_blocks = []
        # [A, L_a] = 0 and [A, L_a^dag] = 0 on B(R) where L_a = V_R^dag K_a V_R
        for K in kraus_ops:
            L = V_R.conj().T @ K @ V_R
            for M in (L, L.conj().T):
                eq_blocks.append(np.kron(M.T, I_R) - np.kron(I_R, M))
        # [A, Phi(E_{ij})|_R] = 0 for all matrix units E_{ij} on the full space H
        for i_u in range(d_dim):
            for j_u in range(d_dim):
                E_ij = np.zeros((d_dim, d_dim), dtype=np.complex128); E_ij[i_u, j_u] = 1.0
                Y = V_R.conj().T @ apply_superop(Phi_loc, E_ij) @ V_R
                eq_blocks.append(np.kron(Y.T, I_R) - np.kron(I_R, Y))
        sys_mat = np.vstack(eq_blocks)
        _, sv_c, vh_c = np.linalg.svd(sys_mat, full_matrices=True)
        n_null = int(d_R * d_R - np.sum(sv_c > 1e-10))
        basis_mats = []
        for k in range(n_null):
            v_right = vh_c[-(k + 1)].conj()
            assert float(np.linalg.norm(sys_mat @ v_right)) < 1e-13
            basis_mats.append(v_right.reshape((d_R, d_R), order="F"))
        max_comm = 0.0
        for A_m in basis_mats:
            for B_m in basis_mats:
                max_comm = max(max_comm, float(np.linalg.norm(A_m @ B_m - B_m @ A_m)))
        return n_null, max_comm

    c_dim_deph, c_comm_deph = compute_output_commutant_dim(P3, 3)
    c_dim_pinch, c_comm_pinch = compute_output_commutant_dim([P3[0], P3[1] + P3[2]], 3)
    c_dim_id, c_comm_id = compute_output_commutant_dim([eye3], 3)
    # Complex-basis dephasing regression check (verifies .conj() on right singular vectors of V^H)
    v_cplx = np.array([1.0, np.exp(1j * np.pi / 4.0)], dtype=np.complex128) / np.sqrt(2.0)
    v_cplx_perp = np.array([1.0, -np.exp(1j * np.pi / 4.0)], dtype=np.complex128) / np.sqrt(2.0)
    c_dim_cplx, c_comm_cplx = compute_output_commutant_dim(
        [np.outer(v_cplx, v_cplx.conj()), np.outer(v_cplx_perp, v_cplx_perp.conj())], 2
    )
    assert c_dim_cplx == 2 and c_comm_cplx < 1e-13
    # Transient-input necessity test on C^3 (R = span{|0>,|1>}):
    # {P_0, P_1, |+_{01}><2|} maps |2> -> |+_{01}> (forces dim C = 1), whereas
    # {P_0, P_1, |0><2|/sqrt(2), |1><2|/sqrt(2)} maps |2> -> (P_0+P_1)/2 (allows dim C = 2).
    v_p01_3 = (eye3[:, 0] + eye3[:, 1]) / np.sqrt(2.0)
    c_dim_tr_coh, c_comm_tr_coh = compute_output_commutant_dim(
        [P3[0], P3[1], np.outer(v_p01_3, eye3[:, 2])], 3
    )
    c_dim_tr_incoh, c_comm_tr_incoh = compute_output_commutant_dim(
        [P3[0], P3[1], np.outer(eye3[:, 0], eye3[:, 2]) / np.sqrt(2.0), np.outer(eye3[:, 1], eye3[:, 2]) / np.sqrt(2.0)], 3
    )
    assert (c_dim_deph, c_dim_pinch, c_dim_id) == (3, 2, 1)
    assert (c_dim_tr_coh, c_dim_tr_incoh) == (1, 2)
    assert max(c_comm_deph, c_comm_pinch, c_comm_id, c_comm_tr_coh, c_comm_tr_incoh) < 1e-13

    out["structural_boundary_witnesses"] = {
        "coarse_graining_cpl_A": cpl_A,
        "coarse_graining_cpl_B": cpl_B,
        "coarse_graining_diff_P0": diff_AB_P0,
        "rank1_3branch_pair12": pair_12,
        "rank1_3branch_global_max": global_rep3,
        "rare_branch_p": p_rare,
        "rare_branch_joint_eps": eps_rare,
        "rare_branch_conditional_err": cond_rare,
        "rare_branch_univ_bound": ub_rare,
        "partial_dephasing_3branch_counterexamples": pd_3branch,
        "output_commutant_C_dims_C3": {
            "full_dephasing_dim": c_dim_deph,
            "two_block_pinching_dim": c_dim_pinch,
            "identity_dim": c_dim_id,
            "transient_coherent_dim": c_dim_tr_coh,
            "transient_incoherent_dim": c_dim_tr_incoh,
            "max_basis_commutator_norm": float(max(c_comm_deph, c_comm_pinch, c_comm_id, c_comm_tr_coh, c_comm_tr_incoh)),
        },
    }
    return out


# ===========================================================================
# MODULE Q5: Modular U(r_omega) Factorization & Gisin Wall Witness
# ===========================================================================

def run_Q5():
    print("[Q5] Running Modular-Covariant Kraus Orbit Factorization & Gisin Wall Witness...")
    out = {}
    d = 4
    spectra = {
        "chaotic_nondeg": np.array([0.0, 1.0, 2.37, 4.19]),
        "deg_2fold": np.array([0.0, 1.0, 1.0, 2.5]),
        "harmonic": np.array([0.0, 1.0, 2.0, 3.0]),
        "tracial_finite_dim_analogue": np.array([0.0, 0.0, 0.0, 0.0]),
    }
    mod_res = {}
    for label, E in spectra.items():
        bohr_map = {}
        for a in range(d):
            for i in range(d):
                w = round(float(E[a] - E[i]), 8)
                bohr_map.setdefault(w, []).append((a, i))
        A = RNG.normal(size=(d * d, d * d)) + 1j * RNG.normal(size=(d * d, d * d))
        J_raw = A @ A.conj().T
        J_cov = np.zeros_like(J_raw)
        for w, pairs in bohr_map.items():
            idxs = [a * d + i for (a, i) in pairs]
            J_cov[np.ix_(idxs, idxs)] = J_raw[np.ix_(idxs, idxs)]
        T = np.einsum("aiaj->ij", J_cov.reshape(d, d, d, d))
        T_inv_sqrt = np.linalg.inv(sqrtm(T))
        X = np.kron(np.eye(d), T_inv_sqrt)
        J_tp = X.conj().T @ J_cov @ X
        tp_err = float(np.linalg.norm(np.einsum("aiaj->ij", J_tp.reshape(d, d, d, d)) - np.eye(d)))
        S_tp = superop_from_choi(J_tp, d)
        Ad_U = superop_from_kraus([np.diag(np.exp(-1j * 1.234 * E))], d)
        cov_err = float(np.linalg.norm(S_tp @ Ad_U - Ad_U @ S_tp))
        assert tp_err < 1e-12 and cov_err < 1e-12

        r_zero, r_nz_max, dim_u0, dim_cp0, dim_u_nz, dim_unz, dim_cp_nz = 0, 0, 0, 0, 0, 0, 0
        e0_comm_dim = int(len(bohr_map[0.0]))
        for w, pairs in bohr_map.items():
            idxs = [a * d + i for (a, i) in pairs]
            sub = J_tp[np.ix_(idxs, idxs)]
            rk = int(np.sum(np.linalg.eigvalsh(0.5 * (sub + sub.conj().T)) > 1e-10))
            if abs(w) < 1e-9:
                r_zero = rk
                dim_u0 = rk * rk
                dim_cp0 = rk * rk - rk
            else:
                r_nz_max = max(r_nz_max, rk)
                dim_u_nz += (rk * rk) if rk >= 1 else 0
                dim_unz += (rk * rk - 1) if rk >= 1 else 0
                dim_cp_nz += (rk * rk - rk) if rk >= 1 else 0
        mod_res[label] = {
            "tp_err": tp_err,
            "cov_err": cov_err,
            "e0_commutant_dim": e0_comm_dim,
            "w0_rank": r_zero,
            "w0_dim_U": dim_u0,
            "w0_dim_cp_branches": dim_cp0,
            "wnz_max_rank": r_nz_max,
            "wnz_dim_U": dim_u_nz,
            "wnz_nontrivial_mix_dim": dim_unz,
            "wnz_cp_branch_dim": dim_cp_nz,
        }
    assert mod_res["chaotic_nondeg"]["e0_commutant_dim"] == 4
    assert mod_res["chaotic_nondeg"]["w0_dim_cp_branches"] == 12
    assert mod_res["chaotic_nondeg"]["wnz_dim_U"] == 12
    assert mod_res["chaotic_nondeg"]["wnz_nontrivial_mix_dim"] == 0
    assert mod_res["chaotic_nondeg"]["wnz_cp_branch_dim"] == 0
    assert mod_res["deg_2fold"]["e0_commutant_dim"] == 6
    assert mod_res["deg_2fold"]["w0_dim_cp_branches"] == 30
    assert mod_res["deg_2fold"]["wnz_dim_U"] == 18
    assert mod_res["deg_2fold"]["wnz_cp_branch_dim"] == 8
    assert mod_res["harmonic"]["w0_dim_cp_branches"] == 12
    assert mod_res["harmonic"]["wnz_dim_U"] == 28
    assert mod_res["harmonic"]["wnz_cp_branch_dim"] == 16
    assert mod_res["tracial_finite_dim_analogue"]["e0_commutant_dim"] == 16
    assert mod_res["tracial_finite_dim_analogue"]["w0_dim_U"] == 256
    assert mod_res["tracial_finite_dim_analogue"]["w0_dim_cp_branches"] == 240
    assert mod_res["tracial_finite_dim_analogue"]["wnz_dim_U"] == 0
    out["modular_kraus_orbits"] = mod_res

    # Non-minimal Bohr-adapted amplitude-damping probability-splitting witness (confirming minimality is required in Thm 2)
    gamma_ad = 0.4
    H_ad = np.diag([0.0, 1.0]).astype(np.complex128)
    K0_ad = np.diag([1.0, np.sqrt(1.0 - gamma_ad)]).astype(np.complex128)
    K1_ad = np.array([[0.0, np.sqrt(gamma_ad)], [0.0, 0.0]], dtype=np.complex128)
    Phi_ad_base = superop_from_kraus([K0_ad, K1_ad], 2)
    nm_rows = []
    for p_split in [0.2, 0.7]:
        refined_ad = [K0_ad, np.sqrt(p_split) * K1_ad, np.sqrt(1.0 - p_split) * K1_ad]
        cov_res_ad = max(
            float(np.max(np.abs(H_ad @ K - K @ H_ad - w_lbl * K)))
            for K, w_lbl in zip(refined_ad, [0.0, -1.0, -1.0])
        )
        ch_res_ad = float(np.max(np.abs(superop_from_kraus(refined_ad, 2) - Phi_ad_base)))
        v1_ad, v2_ad = [K.reshape(-1, order="F") for K in refined_ad[1:]]
        J_minus1 = np.outer(v1_ad, v1_ad.conj()) + np.outer(v2_ad, v2_ad.conj())
        rk_minus1 = int(np.linalg.matrix_rank(J_minus1, tol=1e-12))
        jump_prob = float(np.linalg.norm(refined_ad[1] @ np.array([0.0, 1.0])) ** 2)
        assert ch_res_ad < 1e-14 and cov_res_ad < 1e-14 and rk_minus1 == 1
        assert abs(jump_prob - gamma_ad * p_split) < 1e-14
        nm_rows.append({
            "p": float(p_split),
            "jump_probability": jump_prob,
            "channel_residual": ch_res_ad,
            "bohr_eigenoperator_residual": cov_res_ad,
            "rank_J_minus1": rk_minus1,
        })
    out["nonminimal_bohr_amplitude_damping"] = nm_rows

    # Gisin wall witness
    P0 = np.array([[1, 0], [0, 0]], dtype=np.complex128)
    P1 = np.array([[0, 0], [0, 1]], dtype=np.complex128)
    Pp = 0.5 * np.array([[1, 1], [1, 1]], dtype=np.complex128)
    Pm = 0.5 * np.array([[1, -1], [-1, 1]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)

    def nl_map(rho, alpha):
        ex = float(np.real(np.trace(rho @ sx)))
        _, vecs = eigh(sz + alpha * (ex ** 2) * sx)
        Q0 = np.outer(vecs[:, 0], vecs[:, 0].conj())
        Q1 = np.outer(vecs[:, 1], vecs[:, 1].conj())
        r_out = 0.8 * rho + 0.2 * P0
        return Q0 @ r_out @ Q0 + Q1 @ r_out @ Q1

    gisin_rows = []
    for alpha in [0.0, 0.2, 0.5, 1.0]:
        oz = 0.5 * nl_map(P0, alpha) + 0.5 * nl_map(P1, alpha)
        ox = 0.5 * nl_map(Pp, alpha) + 0.5 * nl_map(Pm, alpha)
        td = 0.5 * float(np.sum(svdvals(oz - ox)))
        if alpha == 0.0:
            assert td < 1e-14
        else:
            assert td > 0.01
        gisin_rows.append({"alpha": alpha, "trace_dist_Z_vs_X": td})
    out["gisin_signaling_witness"] = gisin_rows
    return out


# ===========================================================================
# MODULE Q6: Controlled 15D SU(3) YM Singlet Bath -> Matrix-QRF Phi_O(r)
# ===========================================================================

def run_Q6(su3_cache):
    print("[Q6] Running Controlled 15D SU(3) YM Singlet Bath Peripheral Collapse & epsilon-RS Audit...")
    out = {}
    d_O = 3
    H_E = su3_cache["H_aniso"]  # Exact 15x15 SU(3) D=2 (Lambda=4) anisotropic YM singlet Hamiltonian!
    d_E = H_E.shape[0]
    assert d_E == 15

    # Exact SU(3)-invariant traceless bath operators (ZERO random matrices!)
    evE, ecE = eigh(H_E)
    beta = 0.25
    w_E = np.exp(-beta * (evE - evE[0]))
    w_E /= np.sum(w_E)

    # Transform exact SU(3) trace operators Tr(X^2), Tr(Y^2), Tr(XY) into H_E eigenbasis and normalize by op-norm
    def prep_op(M):
        M_e = ecE.conj().T @ M @ ecE
        M_e = M_e - np.real(np.sum(w_E * np.diag(M_e))) * np.eye(d_E)
        M_e = 0.5 * (M_e + M_e.conj().T)
        nrm = float(np.max(np.abs(np.linalg.eigvalsh(M_e))))
        return M_e / nrm

    B_disp = prep_op(su3_cache["O_XX"])
    B_mix = prep_op(su3_cache["O_YY"] + 0.5 * su3_cache["O_XY"])
    H_E_diag = np.diag(evE - evE[0]).astype(np.complex128)

    O_mix = np.array([
        [0.0, 1.0, 0.5],
        [1.0, 0.0, 1.0],
        [0.5, 1.0, 0.0],
    ], dtype=np.complex128) / np.sqrt(2.0)

    P_basis = [np.diag([1 if i == k else 0 for i in range(d_O)]).astype(np.complex128) for k in range(d_O)]
    P_supers = [superop_from_kraus([Pk], d_O) for Pk in P_basis]

    def build_phi_su3(H_O, r_val, t_int=3.2, lam_disp=2.4, R_bh=1.0):
        lam_mix = 0.0 if np.isinf(r_val) else 1.5 * (R_bh ** 2) / (r_val ** 2)
        H_tot = np.kron(H_O, np.eye(d_E)) + np.kron(np.eye(d_O), H_E_diag) + \
                lam_disp * np.kron(H_O, B_disp) + lam_mix * np.kron(O_mix, B_mix)
        ev, ec = eigh(0.5 * (H_tot + H_tot.conj().T))
        U = (ec * np.exp(-1j * t_int * ev)) @ ec.conj().T
        U_blk = U.reshape(d_O, d_E, d_O, d_E)
        kraus = []
        for a in range(d_E):
            sw = np.sqrt(w_E[a])
            for b in range(d_E):
                kraus.append(sw * U_blk[:, b, :, a])
        return superop_from_kraus(kraus, d_O)

    H_O_aniso = np.diag([0.0, 1.0, 2.37]).astype(np.complex128)
    H_O_iso = np.diag([0.0, 1.0, 1.0]).astype(np.complex128)

    # First audit pre-recurrence dephasing time window at r=100 (honest finite-15D bath check!)
    t_window = []
    best_t, min_ev4 = 3.2, 1.0
    for t_cand in [1.0, 2.0, 2.5, 3.0, 3.2, 4.0, 5.0, 8.0]:
        Ph = build_phi_su3(H_O_aniso, 100.0, t_int=t_cand)
        ev4 = float(np.sort(np.abs(np.linalg.eigvals(Ph)))[::-1][3])
        t_window.append({"t": t_cand, "fourth_eig_abs": ev4})
        if ev4 < min_ev4:
            min_ev4 = ev4
            best_t = t_cand
    out["su3_15d_dephasing_window"] = {"chosen_t": best_t, "min_fourth_eig": min_ev4, "scan": t_window}

    # Horizon approach scan on exact 15D SU(3) singlet bath at t = best_t!
    horizon_rows = []
    for r_cur in [100.0, 10.0, 5.0, 3.0, 2.0, 1.5, 1.2, 1.0]:
        Phi = build_phi_su3(H_O_aniso, r_cur, t_int=best_t)
        eigs_Phi = np.sort(np.abs(np.linalg.eigvals(Phi)))[::-1]
        Phi_diag = sum(P_supers[x] @ Phi @ P_supers[x] for x in range(d_O))
        coh_leak = float(np.linalg.norm(Phi - Phi_diag, "fro")) / d_O

        # Canonical square-root CP unraveling J_x = J_Phi^{1/2} (P_x kron I) J_Phi^{1/2} (exact sum_x I_x = Phi!)
        J_Phi = choi_from_superop(Phi, d_O)
        J_Phi = 0.5 * (J_Phi + J_Phi.conj().T)
        evJ, ecJ = eigh(J_Phi)
        J_sqrt = (ecJ * np.sqrt(np.maximum(evJ, 0.0))) @ ecJ.conj().T
        I_br = [superop_from_choi(J_sqrt @ np.kron(P_basis[x], np.eye(d_O)) @ J_sqrt, d_O) for x in range(d_O)]
        assert np.linalg.norm(sum(I_br) - Phi) < 1e-12

        eps_rs = max(cp_dia_norm(I_br[y] @ I_br[x], d_O) for x in range(d_O) for y in range(d_O) if x != y)
        max_lhs = 0.0
        max_choi_ub = 0.0
        for x in range(d_O):
            Ex = apply_superop(I_br[x].conj().T, np.eye(d_O, dtype=np.complex128))
            Ex = 0.5 * (Ex + Ex.conj().T)
            evE_x, ecE_x = eigh(Ex)
            # Half-open spectral projector 1_{(1/2, 1]}(E_x) matching Theorem 1(b)
            Px_spec = (ecE_x * (evE_x > 0.5).astype(float)) @ ecE_x.conj().T
            Px_sup = superop_from_kraus([Px_spec], d_O)
            # Exact left-composed operator P_x Phi(.) P_x = Px_sup @ Phi (NOT Px_sup @ Phi @ Px_sup!)
            diff = I_br[x] - Px_sup @ Phi
            max_choi_ub = max(max_choi_ub, float(np.sum(svdvals(choi_from_superop(diff, d_O)))))
            candidates = []
            for k in range(d_O):
                v = np.zeros(d_O, dtype=np.complex128); v[k] = 1.0
                candidates.append((float(np.sum(svdvals(apply_superop(diff, np.outer(v, v.conj()))))), v))
            v = np.ones(d_O, dtype=np.complex128) / np.sqrt(d_O)
            candidates.append((float(np.sum(svdvals(apply_superop(diff, np.outer(v, v.conj()))))), v))
            for _ in range(250):
                v = RNG.normal(size=d_O) + 1j * RNG.normal(size=d_O)
                v /= np.linalg.norm(v)
                candidates.append((float(np.sum(svdvals(apply_superop(diff, np.outer(v, v.conj()))))), v))
            candidates.sort(key=lambda t: t[0], reverse=True)
            best_x = candidates[0][0]
            # Local Nelder-Mead refinement from top-5 pure states in C^3
            for _, v0 in candidates[:5]:
                p0_vec = np.concatenate([v0.real, v0.imag])
                def neg_tr3(pv):
                    vc = pv[:d_O] + 1j * pv[d_O:]
                    nrm_v = np.linalg.norm(vc)
                    if nrm_v < 1e-12:
                        return 0.0
                    vc /= nrm_v
                    return -float(np.sum(svdvals(apply_superop(diff, np.outer(vc, vc.conj())))))
                res_opt = minimize(neg_tr3, p0_vec, method="Nelder-Mead", options={"maxiter": 250})
                best_x = max(best_x, float(-res_opt.fun))
            max_lhs = max(max_lhs, best_x)
        univ_rhs = float(2.0 * np.sqrt(2.0 * (d_O - 1) * eps_rs) + 2.0 * (d_O - 1) * eps_rs)
        assert max_lhs <= univ_rhs + 1e-10
        horizon_rows.append({
            "r": r_cur,
            "R_over_r": 1.0 / r_cur,
            "top4_eigs": [float(v) for v in eigs_Phi[:4]],
            "eps_rs": eps_rs,
            "max_lhs_diff": max_lhs,
            "max_choi_ub": max_choi_ub,
            "univ_bound_rhs": univ_rhs,
            "coh_leak": coh_leak,
        })
    out["su3_bath_horizon_collapse"] = horizon_rows

    # Exact zero-mixing limit (r = inf) vs finite r = 100 near-peripheral (|lambda| > 0.95) & exact (| |lambda|-1 | < 1e-12) audit
    def eval_rs_defect_only(Phi_in):
        J_in = choi_from_superop(Phi_in, d_O)
        J_in = 0.5 * (J_in + J_in.conj().T)
        evJ, ecJ = eigh(J_in)
        J_sq = (ecJ * np.sqrt(np.maximum(evJ, 0.0))) @ ecJ.conj().T
        I_b = [superop_from_choi(J_sq @ np.kron(P_basis[x], np.eye(d_O)) @ J_sq, d_O) for x in range(d_O)]
        return float(max(cp_dia_norm(I_b[y] @ I_b[x], d_O) for x in range(d_O) for y in range(d_O) if x != y))

    Phi_an_inf = build_phi_su3(H_O_aniso, np.inf, t_int=best_t)
    Phi_is_inf = build_phi_su3(H_O_iso, np.inf, t_int=best_t)
    ev_an_inf = np.sort(np.abs(np.linalg.eigvals(Phi_an_inf)))[::-1]
    ev_is_inf = np.sort(np.abs(np.linalg.eigvals(Phi_is_inf)))[::-1]
    ex_an_inf = int(np.sum(np.abs(ev_an_inf - 1.0) < 1e-12))
    ex_is_inf = int(np.sum(np.abs(ev_is_inf - 1.0) < 1e-12))
    assert ex_an_inf == 3 and ex_is_inf == 5

    Phi_an = build_phi_su3(H_O_aniso, 100.0, t_int=best_t)
    Phi_is = build_phi_su3(H_O_iso, 100.0, t_int=best_t)
    ev_an = np.sort(np.abs(np.linalg.eigvals(Phi_an)))[::-1]
    ev_is = np.sort(np.abs(np.linalg.eigvals(Phi_is)))[::-1]
    n_an_95 = int(np.sum(ev_an > 0.95))
    n_is_95 = int(np.sum(ev_is > 0.95))
    ex_an_100 = int(np.sum(np.abs(ev_an - 1.0) < 1e-12))
    ex_is_100 = int(np.sum(np.abs(ev_is - 1.0) < 1e-12))
    assert n_an_95 == 3 and n_is_95 == 5 and ex_an_100 == 1 and ex_is_100 == 1
    out["multiplicity_contrast_r_inf_and_r100"] = {
        "r_inf_aniso_exact_1e12": ex_an_inf,
        "r_inf_iso_exact_1e12": ex_is_inf,
        "r_inf_aniso_eps_rs": eval_rs_defect_only(Phi_an_inf),
        "r_inf_iso_eps_rs": eval_rs_defect_only(Phi_is_inf),
        "r_inf_aniso_top6": [float(v) for v in ev_an_inf[:6]],
        "r_inf_iso_top6": [float(v) for v in ev_is_inf[:6]],
        "r100_aniso_near_95": n_an_95,
        "r100_iso_near_95": n_is_95,
        "r100_aniso_exact_1e12": ex_an_100,
        "r100_iso_exact_1e12": ex_is_100,
        "r100_aniso_top6": [float(v) for v in ev_an[:6]],
        "r100_iso_top6": [float(v) for v in ev_is[:6]],
    }

    # Two-time bath-memory audit: retained 15D bath (t=2*best_t=6.0) vs. freshly re-prepared thermal bath
    # (Phi_3 o Phi_3) on |+_{01}><+_{01}| at r=inf, plus uninformative Phi/3 baseline vs. chosen square-root unraveling.
    Phi_an_inf_2t = build_phi_su3(H_O_aniso, np.inf, t_int=2.0 * best_t)
    v_plus01 = np.array([1.0, 1.0, 0.0], dtype=np.complex128) / np.sqrt(2.0)
    rho_plus01 = np.outer(v_plus01, v_plus01.conj())
    rho_t6 = apply_superop(Phi_an_inf_2t, rho_plus01)
    rho_reset = apply_superop(Phi_an_inf @ Phi_an_inf, rho_plus01)
    retained_vs_reset_l1 = float(np.sum(svdvals(rho_t6 - rho_reset)))
    c01_3 = 2.0 * apply_superop(Phi_an_inf, rho_plus01)[0, 1]
    c01_6 = 2.0 * rho_t6[0, 1]
    assert abs(retained_vs_reset_l1 - abs(c01_6 - c01_3 ** 2)) < 1e-13
    assert abs(retained_vs_reset_l1 - 0.204730) < 1e-5

    def sqrt_unravel_basis_metrics(Phi_in):
        J_in = choi_from_superop(Phi_in, d_O)
        J_in = 0.5 * (J_in + J_in.conj().T)
        evJ, ecJ = eigh(J_in)
        J_sq = (ecJ * np.sqrt(np.maximum(evJ, 0.0))) @ ecJ.conj().T
        I_b = [superop_from_choi(J_sq @ np.kron(P_basis[x], np.eye(d_O)) @ J_sq, d_O) for x in range(d_O)]
        avg_label_acc = float(sum(np.real(np.trace(apply_superop(I_b[x], P_basis[x]))) for x in range(d_O)) / d_O)
        joint_label_state = float(sum(np.real(np.trace(P_basis[x] @ apply_superop(I_b[x], P_basis[x]))) for x in range(d_O)) / d_O)
        return avg_label_acc, joint_label_state

    Phi_r1 = build_phi_su3(H_O_aniso, 1.0, t_int=best_t)
    label_acc_r100, joint_ls_r100 = sqrt_unravel_basis_metrics(Phi_an)
    label_acc_r1, joint_ls_r1 = sqrt_unravel_basis_metrics(Phi_r1)
    # Uninformative uniform split I_x = Phi/3 has constant eps = 1/9 and average label accuracy 1/3 at all r
    I_unif_r100 = [Phi_an / 3.0 for _ in range(d_O)]
    I_unif_r1 = [Phi_r1 / 3.0 for _ in range(d_O)]
    eps_unif_r100 = max(cp_dia_norm(I_unif_r100[y] @ I_unif_r100[x], d_O) for x in range(d_O) for y in range(d_O) if x != y)
    eps_unif_r1 = max(cp_dia_norm(I_unif_r1[y] @ I_unif_r1[x], d_O) for x in range(d_O) for y in range(d_O) if x != y)
    assert abs(eps_unif_r100 - 1.0 / 9.0) < 1e-13 and abs(eps_unif_r1 - 1.0 / 9.0) < 1e-13
    assert label_acc_r100 > 0.98 and label_acc_r1 > 0.55
    assert abs(joint_ls_r1 - 0.679355) < 1e-5

    out["two_time_bath_memory_audit"] = {
        "t_single": float(best_t),
        "t_double": float(2.0 * best_t),
        "c01_t3_abs": float(abs(c01_3)),
        "c01_t6_abs": float(abs(c01_6)),
        "retained_vs_fresh_reset_l1": retained_vs_reset_l1,
        "sqrt_unravel_avg_label_accuracy_r100": label_acc_r100,
        "sqrt_unravel_avg_label_accuracy_r1": label_acc_r1,
        "sqrt_unravel_joint_label_state_r100": joint_ls_r100,
        "sqrt_unravel_joint_label_state_r1": joint_ls_r1,
        "uninformative_uniform_eps_r100": float(eps_unif_r100),
        "uninformative_uniform_eps_r1": float(eps_unif_r1),
        "uninformative_uniform_avg_label_accuracy": float(1.0 / 3.0),
        "classical_bit_fresh_reset_diff_prob": 0.25,
        "classical_bit_retained_same_bit_diff_prob": 0.0,
    }
    return out


# ===========================================================================
# Publication-Grade Vector Figures (4 multi-panel PDF figures)
# ===========================================================================

def generate_figures(data):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "lines.linewidth": 1.8,
        "figure.dpi": 150,
    })

    # --- Figure 2 (displayed as Fig. 2 in paper): Frozen-Background Quadratic D=2 g-Independent Squeezing & Reference-Vacuum Radius ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
    gs_vals = [1.0, 5.0, 20.0, 100.0]
    p_stiff = [data["Q2"]["U3_stiff_saddle"]["g_sweep"][f"g_{int(g)}"]["p_off_exact"] for g in gs_vals]
    p_soft = [data["Q2"]["U3_soft_cloud"][f"g_{int(g)}"]["p_off_exact"] for g in gs_vals]
    p_soft_sc = [data["Q2"]["U3_soft_cloud"][f"g_{int(g)}"]["pred_self_cons"] for g in gs_vals]
    p_exact_line = data["Q2"]["U3_stiff_saddle"]["p_off_all_orders"]

    ax1.loglog(gs_vals, p_stiff, "o-", color="#1b4f72", label=r"Stiff BH saddle ($R_{\mathrm{BH}}=1$)")
    ax1.axhline(p_exact_line, color="#1b4f72", linestyle="--", alpha=0.6,
                label=r"Exact all-orders $1-(2Z^{1/4}/(1+Z^{1/2}))^4$")
    ax1.loglog(gs_vals, p_soft, "s-", color="#b03a2e", label=r"Soft BH cloud ($m_{\mathrm{bh}}=2$, squeezed)")
    ax1.loglog(gs_vals, p_soft_sc, "^:", color="#d68910", label=r"Self-consistent $\langle R_{\mathrm{BH}}^4\rangle_g/(8r^4)$")
    ax1.set_xlabel(r"Yang-Mills coupling $g$")
    ax1.set_ylabel(r"Off-diagonal string excitation $p_{\mathrm{off}}$")
    ax1.set_title(r"(a) $D=2$ Quadratic $U(3)$ $g$-Independence vs. Soft Squeezing")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower left", frameon=True)

    r_arr = np.linspace(1.05, 6.0, 200)
    Z_curve = 1.0 + 1.0 / (r_arr ** 2)
    base_ov = 2.0 * (Z_curve ** 0.25) / (1.0 + np.sqrt(Z_curve))
    colors = ["#1b4f72", "#117a65", "#b9770e", "#922b21", "#6c3483"]
    for col, N_bh in zip(colors, [2, 8, 32, 128, 512]):
        pv = base_ov ** (2 * N_bh)  # Exact in D=2 quadratic Eq. (10) and commuting D>=3 relative to B_0=sqrt(V)
        ax2.plot(r_arr, pv, color=col, label=rf"$N_{{\mathrm{{BH}}}}={N_bh}$ ($D=2$ / $B_0=\sqrt{{V}}$)")
    ax2.axhline(0.5, color="gray", linestyle="--", linewidth=1.0, label=r"$p_{\mathrm{vac}} = 1/2$ reference-vacuum radius $r_{1/2}$")
    ax2.set_xlabel(r"Relational separation $r / R_{\mathrm{BH}}$")
    ax2.set_ylabel(r"Reference vacuum survival $p_{\mathrm{vac}}^{\mathrm{exact}}(r)$")
    ax2.set_title(r"(b) Rank-$N_{\mathrm{BH}}$ Reference-Vacuum Radius ($D=2$ / $B_0=\sqrt{V}$)")
    ax2.set_ylim(-0.03, 1.05)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="lower right", frameon=True, fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_horizon_squeezing.pdf", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 3 (displayed as Fig. 3 in paper): Dynamical Infall r(t), Quenched Pechukas Witness, & Kinematic Gram ---
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 3.7))
    tr_bos = data["Q3"]["infall_bosonic_YM"]
    tr_sus = data["Q3"]["infall_susy_BFSS"]
    ax1.semilogy([x["R_over_r"] for x in tr_bos], [max(x["p_off_bare"], 1e-8) for x in tr_bos],
                 "o-", color="#922b21", label=r"Bosonic bare $p_{\mathrm{bare}}$")
    ax1.semilogy([x["R_over_r"] for x in tr_bos], [x["p_ref_finiteK"] for x in tr_bos],
                 ":", color="#7b241c", linewidth=1.6, alpha=0.9, zorder=4, label=r"Bosonic local-vac. ref. $p_{\mathrm{ref}}$")
    ax1.semilogy([x["R_over_r"] for x in tr_bos[1:]], [x["p_off_sq"] for x in tr_bos[1:]],
                 "o--", color="#e67e22", label=r"Bosonic $V^{\mathrm{sq}}$ ($p_{\mathrm{sq}}$)")
    ax1.semilogy([x["R_over_r"] for x in tr_sus], [max(x["p_off_bare"], 1e-8) for x in tr_sus],
                 "s-", color="#1b4f72", label=r"Zero-pt.-cancel bare $p_{\mathrm{bare}}$")
    ax1.semilogy([x["R_over_r"] for x in tr_sus], [x["p_ref_finiteK"] for x in tr_sus],
                 "-.", color="#148f77", linewidth=1.5, alpha=0.95, zorder=4, label=r"Zero-pt.-cancel local-vac. ref. $p_{\mathrm{ref}}$")
    ax1.semilogy([x["R_over_r"] for x in tr_sus[1:]], [x["p_off_sq"] for x in tr_sus[1:]],
                 "s--", color="#2e86c1", label=r"Zero-pt.-cancel $V^{\mathrm{sq}}$ ($p_{\mathrm{sq}}$)")
    ax1.set_ylim(3.5e-6, 7.0e-2)
    ax1.set_xlabel(r"Instantaneous infall ratio $R_{\mathrm{BH}} / \langle r(t) \rangle$")
    ax1.set_ylabel(r"Off-diagonal leakage probability")
    ax1.set_title(r"(a) Quantum Infall $r(t)$: Bare, Ref., & $V^{\mathrm{sq}}$")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="upper left", fontsize=6.2, frameon=True)

    pech = data["Q3"]["pechukas_singlet_scan"]
    ax2.loglog([x["R_over_r"] for x in pech], [x["pechukas_negativity"] for x in pech],
               "D-", color="#7d3c98", label=r"Pechukas Choi negativity")
    ax2.loglog([x["R_over_r"] for x in pech], [x["ent_defect_L0"] for x in pech],
               "v--", color="#117a65", label=r"Initial defect $1-\sigma_{\min}(\Lambda_0)$")
    ax2.set_xlabel(r"Inverse separation $R_{\mathrm{BH}} / r$")
    ax2.set_ylabel(r"Quenched non-CP / initial defect")
    ax2.set_title(r"(b) Quenched 2-Level Pechukas Witness")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.8)

    Ns = [4, 3, 2, 1, 0]
    ranks = [data["Q1"]["finite_N_gram_deg4"][f"N_{n}"]["rank"] for n in Ns]
    nulls = [data["Q1"]["finite_N_gram_deg4"][f"N_{n}"]["nullity"] for n in Ns]
    x_pos = np.arange(len(Ns))
    ax3.bar(x_pos - 0.18, ranks, width=0.35, color="#1f618d", label=r"$\operatorname{rank}(G_4)$")
    ax3.bar(x_pos + 0.18, nulls, width=0.35, color="#cb4335", label=r"$\dim\ker(G_4)$")
    ax3.set_xticks(x_pos)
    ax3.set_xticklabels([str(n) for n in Ns])
    ax3.set_xlabel(r"Matrix block rank $N_{\mathrm{BH}}$")
    ax3.set_ylabel(r"Degree-4 trace-space dimension")
    ax3.set_title(r"(c) Kinematic Degree-4 Gram Contraction")
    ax3.set_ylim(0, 5.8)
    ax3.grid(True, axis="y", alpha=0.25)
    ax3.legend(loc="upper center", fontsize=7.8, ncol=2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_infall_pechukas_gram.pdf", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 1 (displayed as Fig. 1 in paper; file fig3_epsilon_rs_rigidity.pdf): Universal epsilon-RS Rigidity, Adversarial Sharpness & Gisin Wall ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
    adv = data["Q4"]["adversarial_epsilon_rs"]
    eps_v = [x["eps"] for x in adv]
    ax1.loglog(eps_v, [x["universal_bound"] for x in adv], "k--",
               label=r"Universal bound $2\sqrt{2\varepsilon}+2\varepsilon$")
    ax1.loglog(eps_v, [x["max_dist_adv"] for x in adv], "o-", color="#c0392b",
               label=r"Sampled lower bound $\|\mathcal{I}_1-\mathcal{I}_1^{\mathrm{can}}\|_{1\to 1}$ ($\sim\sqrt{\varepsilon}$)")
    ax1.loglog(eps_v, [x["diag_err"] for x in adv], "s-", color="#2471a3",
               label=r"Diagonal-state error ($\sim\varepsilon$)")
    ax1.set_xlabel(r"Cross-branch CPL tolerance $\varepsilon = \max_{x\neq y}\|\mathcal{I}_y\circ\mathcal{I}_x\|_\diamond$")
    ax1.set_ylabel(r"Instrument deviation from $P_x\Phi(\cdot)P_x$")
    ax1.set_title(r"(a) Universal $\varepsilon$-RS Rigidity & Sharp $\sqrt{\varepsilon}$ Extremal")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower right", fontsize=7.8)

    # Right panel: Two-observer CPL sin^2(phi) & Gisin nonlinear signaling witness
    phis = np.linspace(0.0, np.pi / 4, 80)
    two_o = data["Q4"]["two_observer_cpl"]
    ax2.plot(phis, np.sin(phis) ** 2, "-", color="#117a65", label=r"Two-observer CPL $\sin^2\phi$ (exact)")
    ax2.plot([x["phi"] for x in two_o], [x["cpl_contradiction"] for x in two_o], "o", color="#117a65")
    gis = data["Q5"]["gisin_signaling_witness"]
    ax2.plot([x["alpha"] * (np.pi / 4) for x in gis], [x["trace_dist_Z_vs_X"] for x in gis],
             "s--", color="#8e44ad", label=r"Gisin EPR signal vs. $\alpha$ (scaled $\alpha\pi/4$)")
    ax2.set_xlabel(r"Misalignment angle $\phi$ / nonlinear backreaction $\alpha\cdot\frac{\pi}{4}$")
    ax2.set_ylabel(r"Contradiction prob. / EPR signaling distance")
    ax2.set_title(r"(b) Two-Observer CPL Alignment & Gisin Signaling Wall")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", fontsize=8.0)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_epsilon_rs_rigidity.pdf", bbox_inches="tight")
    plt.close(fig)

    # --- Figure 4: Controlled 15D SU(3) Singlet Bath Peripheral Collapse & m_q=1 vs m_q=2 ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
    hr = data["Q6"]["su3_bath_horizon_collapse"]
    x_h = [x["R_over_r"] for x in hr]
    ax1.semilogx(x_h, [x["top4_eigs"][0] for x in hr], "k-", label=r"$|\lambda_1|$ (stationary)")
    ax1.semilogx(x_h, [x["top4_eigs"][1] for x in hr], "o-", color="#1f618d", label=r"$|\lambda_2|$ (near-peripheral mode 2)")
    ax1.semilogx(x_h, [x["top4_eigs"][2] for x in hr], "s-", color="#117a65", label=r"$|\lambda_3|$ (near-peripheral mode 3)")
    ax1.semilogx(x_h, [x["top4_eigs"][3] for x in hr], "^--", color="#cb4335", label=r"$|\lambda_4|$ (coherence decay)")
    ax1.set_xlabel(r"Mixing ratio $R_{\mathrm{BH}} / r$ (exact 15D $SU(3)$ singlet bath)")
    ax1.set_ylabel(r"Superoperator eigenvalue modulus $|\lambda_k(\Phi_O)|$")
    ax1.set_title(r"(a) Near-Peripheral Mode Decay ($m_q=1$ Benchmark)")
    ax1.set_ylim(-0.02, 1.08)
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="center left", fontsize=7.8, frameon=True)

    ax2.loglog(x_h, [x["univ_bound_rhs"] for x in hr], "k--", label=r"Universal bound $2\sqrt{4\varepsilon_{\mathrm{RS}}}+4\varepsilon_{\mathrm{RS}}$")
    ax2.loglog(x_h, [x["max_lhs_diff"] for x in hr], "o-", color="#b03a2e", label=r"Sampled lower bound $\|\mathcal{I}_x(\rho)-P_x\Phi_O(\rho)P_x\|_1$")
    ax2.loglog(x_h, [x["eps_rs"] for x in hr], "s-", color="#1f618d", label=r"Fresh-bath CPL defect $\varepsilon_{\mathrm{RS}}(r)$")
    ax2.axhline(1.0 / 9.0, color="gray", linestyle=":", linewidth=1.0, label=r"Uninformative $\Phi_O/3$ ($\varepsilon=1/9$)")
    ax2.set_xlabel(r"Mixing ratio $R_{\mathrm{BH}} / r$")
    ax2.set_ylabel(r"Error / Rigidity bound")
    ax2.set_title(r"(b) Two-Step Fresh-Bath $\varepsilon$-RS Audit (15D $SU(3)$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_peripheral_horizon_collapse.pdf", bbox_inches="tight")
    plt.close(fig)


def count_numeric_fields(obj):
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
    q1, su3_cache = run_Q1()
    q2 = run_Q2()
    q3 = run_Q3()
    q4 = run_Q4()
    q5 = run_Q5()
    q6 = run_Q6(su3_cache)

    payload = {
        "meta": {
            "seed": SEED,
            "suite": "paper5_matrix_qrf_rs_Q1_Q6",
            "random_matrix_baths": 0,
        },
        "Q1": q1,
        "Q2": q2,
        "Q3": q3,
        "Q4": q4,
        "Q5": q5,
        "Q6": q6,
    }
    n_fields = count_numeric_fields(payload) - 2  # exclude seed and random_matrix_baths count
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False)
    payload_sha = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    payload["meta"]["numeric_fields"] = n_fields
    payload["meta"]["canonical_payload_sha256"] = payload_sha

    out_path = DOCS_DIR / "numerical_verification.json"
    out_text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    out_path.write_text(out_text, encoding="utf-8")
    file_sha = hashlib.sha256(out_path.read_bytes()).hexdigest().upper()

    generate_figures(payload)

    print("\n" + "=" * 78)
    print(f"ALL Q1-Q6 ASSERTIONS PASSED! Numeric fields = {n_fields}")
    print(f"Canonical payload SHA-256: {payload_sha}")
    print(f"Output file SHA-256      : {file_sha}")
    print("=" * 78)
    print("\n--- KEY Q6 (EXACT 15D SU(3) SINGLET BATH, ZERO RANDOM MATRICES) SUMMARY ---")
    print("Dephasing window:", q6["su3_15d_dephasing_window"]["chosen_t"],
          "min_ev4=", f"{q6['su3_15d_dephasing_window']['min_fourth_eig']:.4f}")
    mc = q6["multiplicity_contrast_r_inf_and_r100"]
    print("Multiplicity r=inf (exact |lam-1|<1e-12): aniso =", mc["r_inf_aniso_exact_1e12"],
          "eps_RS =", f"{mc['r_inf_aniso_eps_rs']:.6f}", "| iso =", mc["r_inf_iso_exact_1e12"],
          "eps_RS =", f"{mc['r_inf_iso_eps_rs']:.6f}")
    print("Multiplicity r=100 (near >0.95 / exact): aniso =", mc["r100_aniso_near_95"], "/", mc["r100_aniso_exact_1e12"],
          "top6 =", [round(v, 5) for v in mc["r100_aniso_top6"]])
    print("                                         iso   =", mc["r100_iso_near_95"], "/", mc["r100_iso_exact_1e12"],
          "top6 =", [round(v, 5) for v in mc["r100_iso_top6"]])
    print("\n--- STRUCTURAL BOUNDARY & REGRESSION AUDIT SUMMARY ---")
    q2e = q2["full_quadratic_hessian_D3_audit"]
    c_rows = q2e["commuting_D3_g_sweep"]
    print("Full D=3 commuting (g=1,100) bare p_off:",
          round(c_rows[1]["p_off_full_quad_bare_ref"], 6),
          round(c_rows[-1]["p_off_full_quad_bare_ref"], 6),
          "| B0=sqrt(V):", round(c_rows[1]["p_off_full_quad_V_ref"], 6))
    nc3 = q2e["noncommuting_D3_sigma_z_half_sigma_x"]
    print("Non-commuting D=3 ||[K,V]||_F:", round(nc3["KV_commutator_fro"], 4),
          "| exact vs kin-only diff:", f"{nc3['abs_diff']:.3e}")
    pc = q3["pechukas_commuting_unitary_control"]
    print("Commuting unitary control: 1-eta =", round(pc["initial_contraction_defect"], 6),
          "| min_eig(J_Phi) =", f"{pc['choi_min_eig']:.3e}")
    sc = q3["sw_cutoff_convergence"]
    print("SW cutoff convergence (N_bh=12 vs 16 at r=1.5) rel_diff:",
          f"{sc['rel_diff_12_vs_16_at_r1p5']:.3e}",
          "| K_str=5 vs 7 at r=1.5:", f"{sc['rel_diff_K5_vs_K7_at_r1p5']:.3e}",
          "| max over all r:", f"{sc['max_rel_diff_K5_vs_K7_all_r']:.3e}")
    bw = q4["structural_boundary_witnesses"]
    pd3_09 = bw["partial_dephasing_3branch_counterexamples"]["delta_0p9"]
    pd3_96 = bw["partial_dephasing_3branch_counterexamples"]["delta_0p96_rational"]
    print("Boundary witnesses: coarse-grain diff =", bw["coarse_graining_diff_P0"],
          "| 3-br replacer pair/global =", bw["rank1_3branch_pair12"], "/",
          bw["rank1_3branch_global_max"],
          "| rare p=1e-3 cond_err =", bw["rare_branch_conditional_err"],
          "| ub =", f"{bw['rare_branch_univ_bound']:.6f}")
    print("3-branch partial-dephasing witnesses: dc=0.9 eps =", f"{pd3_09['epsilon_3branch']:.6f}",
          "< 0.2025 | dc=0.96 eps =", f"{pd3_96['epsilon_3branch']:.6f}", "< 0.2304")
    nm = q5["nonminimal_bohr_amplitude_damping"]
    print("Non-minimal Bohr amplitude-damping: p=0.2 ->", nm[0]["jump_probability"],
          "| p=0.7 ->", nm[1]["jump_probability"], "| rank_J_-1 =", nm[0]["rank_J_minus1"])
    ig = q3["infall_grid_audit"]
    tb, ts = q3["infall_bosonic_YM"], q3["infall_susy_BFSS"]
    print(f"Infall entropies Bosonic: S(C C^dag)={tb[0]['S_vN_dressed_label']:.6f}->{tb[-1]['S_vN_dressed_label']:.6f} | "
          f"S(rho_r)={tb[0]['S_vN_fixed_string']:.6f}->{tb[-1]['S_vN_fixed_string']:.6f} (t=0 purity={tb[0]['purity_fixed_string']:.8f})")
    print(f"Infall entropies ZeroPtC: S(C C^dag)={ts[0]['S_vN_dressed_label']:.6f}->{ts[-1]['S_vN_dressed_label']:.6f} | "
          f"S(rho_r)={ts[0]['S_vN_fixed_string']:.6f}->{ts[-1]['S_vN_fixed_string']:.6f} (t=0 purity={ts[0]['purity_fixed_string']:.8f})")
    print(f"Exact Laguerre K=3->4: Bos S(rho_r) {ig['bos_exact_laguerre_S_fixed_K3']:.6f}->{ig['bos_exact_laguerre_S_fixed_K4']:.6f} | "
          f"ZPC S(rho_r) {ig['sus_exact_laguerre_S_fixed_K3']:.6f}->{ig['sus_exact_laguerre_S_fixed_K4']:.6f} | "
          f"ZPC p_off_sq {ig['sus_exact_laguerre_p_off_sq_K3']:.8f}->{ig['sus_exact_laguerre_p_off_sq_K4']:.8f}")
    print(f"Grid Nr=651->901 (K=3): Bos S(rho_r) {tb[-1]['S_vN_fixed_string']:.6f}->{ig['bos_S_fixed_Nr901']:.6f} | "
          f"ZPC S(rho_r) {ts[-1]['S_vN_fixed_string']:.6f}->{ig['sus_S_fixed_Nr901']:.6f}")
    print(f"Local-vac reference p_ref (finK): Bos {tb[0]['p_ref_finiteK']:.4e}->{tb[-1]['p_ref_finiteK']:.4e} "
          f"({100.0*ig['bos_delta_p_ref_over_delta_bare_finiteK']:.1f}% of Delta p_bare) | "
          f"ZPC {ts[0]['p_ref_finiteK']:.4e}->{ts[-1]['p_ref_finiteK']:.4e} "
          f"({100.0*ig['sus_delta_p_ref_over_delta_bare_finiteK']:.1f}% of Delta p_bare)")
    print(f"Soft cloud Var(q)/2 (g=1,5,20,100): {[round(q2['U3_soft_cloud'][k]['var_q_half'], 5) for k in ['g_1','g_5','g_20','g_100']]}")
    oc = bw["output_commutant_C_dims_C3"]
    print(f"Constructive Abelian C(Phi) dims (C^3): ({oc['full_dephasing_dim']}, {oc['two_block_pinching_dim']}, {oc['identity_dim']}) | "
          f"transient (coh, incoh)=({oc['transient_coherent_dim']}, {oc['transient_incoherent_dim']}) | "
          f"max comm={oc['max_basis_commutator_norm']:.2e}")
    mr = q5["modular_kraus_orbits"]
    print("Modular w!=0 dims (U / PU / CP):",
          {k: (v["wnz_dim_U"], v["wnz_nontrivial_mix_dim"], v["wnz_cp_branch_dim"]) for k, v in mr.items()})
    bm = q6["two_time_bath_memory_audit"]
    print(f"Two-time bath memory ||Phi_6 - Phi_3^2||_1 = {bm['retained_vs_fresh_reset_l1']:.6f} | "
          f"avg label acc (r=100, r=1) = ({bm['sqrt_unravel_avg_label_accuracy_r100']:.6f}, {bm['sqrt_unravel_avg_label_accuracy_r1']:.6f}) | "
          f"joint label+state (r=100, r=1) = ({bm['sqrt_unravel_joint_label_state_r100']:.6f}, {bm['sqrt_unravel_joint_label_state_r1']:.6f})")
    for row in q6["su3_bath_horizon_collapse"]:
        e4 = [round(v, 3) for v in row["top4_eigs"]]
        print(f"  r={row['r']:5.1f} (R/r={row['R_over_r']:.3f}): top4={e4} | eps_RS={row['eps_rs']:.5f} | "
              f"lhs={row['max_lhs_diff']:.5f} <= rhs={row['univ_bound_rhs']:.5f}")


if __name__ == "__main__":
    main()
