#!/usr/bin/env python3
"""Standalone deterministic verification suite for the irreducible multi-copy
Schur-Weyl tower L_6^(k) and composite tensor tower L_1^(depol) (x) L_6^(k)
in linear Deutsch closed timelike curves (D-CTCs).

Run deterministically in WSL2 Ubuntu-24.04 (zero bytecode, warnings as errors):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 \
  LC_ALL=C.UTF-8 /usr/bin/python3 -u -B -W error scripts/verify_dctc_class_l6.py
"""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm, svd


# =============================================================================
# Core Linear-Algebra & Quantum-Channel Primitives
# =============================================================================

def perm_matrix(d: int, pi_img: tuple[int, ...]) -> np.ndarray:
    """Left-action permutation operator P_pi on (C^d)^{otimes n} matching Eq. (17):
    P_pi |i_0, ..., i_{n-1}> = |i_{pi^{-1}(0)}, ..., i_{pi^{-1}(n-1)}>,
    where pi_img[a] = pi(a) moves input slot a to output slot pi(a)."""
    n = len(pi_img)
    dim = d ** n
    P = np.zeros((dim, dim), dtype=np.complex128)
    strides = [d ** (n - 1 - r) for r in range(n)]
    for idx in range(dim):
        digs = [(idx // strides[r]) % d for r in range(n)]
        out_digs = [0] * n
        for a in range(n):
            out_digs[pi_img[a]] = digs[a]
        out_idx = sum(out_digs[r] * strides[r] for r in range(n))
        P[out_idx, idx] = 1.0
    return P


def verify_perm_convention() -> dict:
    """Automated basis-state and homomorphism verification of Eq. (17) permutation convention."""
    # 3-cycle (0 1 2): pi(0)=1, pi(1)=2, pi(2)=0 => P_(012)|a,b,c> = |c,a,b>
    P_012 = perm_matrix(2, (1, 2, 0))
    P_021 = perm_matrix(2, (2, 0, 1))
    P_01 = perm_matrix(2, (1, 0, 2))
    P_12 = perm_matrix(2, (0, 2, 1))
    e001 = np.zeros(8, dtype=np.complex128); e001[1] = 1.0  # |0,0,1>
    e100 = np.zeros(8, dtype=np.complex128); e100[4] = 1.0  # |1,0,0>
    assert np.linalg.norm(P_012 @ e001 - e100) < 1e-15, "P_(012)|001> must equal |100>"
    assert np.linalg.norm(P_012 @ P_021 - np.eye(8)) < 1e-15
    # Left action homomorphism: (0 1)(1 2) = (0 1 2) because 0->0->1, 1->2->2, 2->1->0
    assert np.linalg.norm(P_01 @ P_12 - P_012) < 1e-15, "Left homomorphism P_(01) P_(12) = P_(012)"
    # 4-cycle (0 1 2 3): P_(0123)|0,0,0,1> = |1,0,0,0>
    P_0123 = perm_matrix(2, (1, 2, 3, 0))
    e0001 = np.zeros(16, dtype=np.complex128); e0001[1] = 1.0
    e1000 = np.zeros(16, dtype=np.complex128); e1000[8] = 1.0
    assert np.linalg.norm(P_0123 @ e0001 - e1000) < 1e-15, "P_(0123)|0001> must equal |1000>"
    return {
        "eq17_P012_on_001_equals_100": True,
        "eq17_left_homomorphism_P01_P12_equals_P012": True,
        "eq17_P0123_on_0001_equals_1000": True,
    }


def tensor_power(M: np.ndarray, k: int) -> np.ndarray:
    """Exact k-fold Kronecker power M^{otimes k}."""
    res = np.array([[1.0 + 0.0j]], dtype=np.complex128)
    for _ in range(k):
        res = np.kron(res, M)
    return res


def swap_mat(d: int) -> np.ndarray:
    return perm_matrix(d, (1, 0))


def random_unitary(d: int, rng: np.random.Generator) -> np.ndarray:
    """Haar-distributed unitary via QR decomposition with positive diagonal normalization."""
    Z = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) / math.sqrt(2.0)
    Q, R = np.linalg.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    return Q @ np.diag(ph)


def random_density(d: int, rng: np.random.Generator, rank: int | None = None) -> np.ndarray:
    if rank is None:
        rank = d
    A = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
    rho = A @ A.conj().T
    return rho / float(np.real(np.trace(rho)))


def trace_dist(A: np.ndarray, B: np.ndarray) -> float:
    return 0.5 * float(np.sum(svd(A - B, compute_uv=False)))


def purity(rho: np.ndarray) -> float:
    return float(np.real(np.trace(rho @ rho)))


def ptrace(rho: np.ndarray, dims: list[int], keep: list[int]) -> np.ndarray:
    n = len(dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    reshaped = rho.reshape(dims + dims)
    perm = keep + [i + n for i in keep] + trace_out + [i + n for i in trace_out]
    reshaped = np.transpose(reshaped, perm)
    d_keep = int(math.prod(dims[i] for i in keep)) if keep else 1
    d_tr = int(math.prod(dims[i] for i in trace_out)) if trace_out else 1
    reshaped = reshaped.reshape(d_keep, d_keep, d_tr, d_tr)
    return np.einsum("abcc->ab", reshaped)


def partial_transpose_S(U: np.ndarray, dS: int, dA: int) -> np.ndarray:
    T = U.reshape(dS, dA, dS, dA)
    return np.transpose(T, (2, 1, 0, 3)).reshape(dS * dA, dS * dA)


def kraus_commutant_dim(U: np.ndarray, dS: int, dA: int, tol: float = 1e-9) -> tuple[int, list[float]]:
    """Compute dim C_A(U) = dim {X in M_{dA}(C) : [X, K_{ij}] = [X, K_{ij}^dag] = 0}."""
    U4 = U.reshape(dS, dA, dS, dA)
    IA = np.eye(dA, dtype=np.complex128)
    H_comm = np.zeros((dA * dA, dA * dA), dtype=np.complex128)
    for i in range(dS):
        for j in range(dS):
            K = U4[i, :, j, :]
            for Op in (K, K.conj().T):
                M = np.kron(Op, IA) - np.kron(IA, Op.T)
                H_comm += M.conj().T @ M
    H_comm = 0.5 * (H_comm + H_comm.conj().T)
    evals = eigh(H_comm, eigvals_only=True)
    return int(np.sum(evals < tol)), [round(float(x), 8) for x in evals[:4]]


def dctc_superop(U: np.ndarray, rho: np.ndarray, dS: int, dA: int) -> np.ndarray:
    """Superoperator matrix T_A acting on row-major vec(sigma) for E_rho(sigma) = Tr_S[U(rho x sigma)U^dag]."""
    U4 = U.reshape(dS, dA, dS, dA)
    M = np.einsum("iajb,jk->iakb", U4, rho)
    return np.einsum("iakb,ickd->acbd", M, U4.conj()).reshape(dA * dA, dA * dA)


def dctc_solve_unique(
    U: np.ndarray, rho: np.ndarray, dS: int, dA: int, tol: float = 1e-8
) -> tuple[np.ndarray, np.ndarray, int, float, float]:
    """Solve E_rho(sigma) = sigma when strictly unique (nullity == 1); returns
    (phi_S, sig_A, nullity, fp_residual, spectral_gap_sv)."""
    T = dctc_superop(U, rho, dS, dA)
    _, s, Vh = svd(T - np.eye(dA * dA, dtype=np.complex128))
    nullity = int(np.sum(s < tol))
    assert nullity == 1, f"Expected unique fixed point, got nullity={nullity}, smallest sv={s[-4:]}"
    gap_sv = float(s[-2])
    sig = Vh[-1].conj().reshape(dA, dA)
    sig = 0.5 * (sig + sig.conj().T)
    tr = float(np.real(np.trace(sig)))
    if tr < 0:
        sig = -sig
        tr = -tr
    sig /= tr
    ev, ec = eigh(sig)
    ev = np.maximum(ev, 0.0)
    sig = (ec * ev) @ ec.conj().T
    sig /= float(np.real(np.trace(sig)))
    full = U @ np.kron(rho, sig) @ U.conj().T
    full4 = full.reshape(dS, dA, dS, dA)
    phi_S = np.einsum("iaja->ij", full4)
    fp_A = np.einsum("iaib->ab", full4)
    return phi_S, sig, nullity, trace_dist(fp_A, sig), gap_sv


def dctc_nullity(U: np.ndarray, rho: np.ndarray, dS: int, dA: int, tol: float = 1e-8) -> tuple[int, list[float]]:
    T = dctc_superop(U, rho, dS, dA)
    s = svd(T - np.eye(dA * dA, dtype=np.complex128), compute_uv=False)
    return int(np.sum(s < tol)), [float(f"{x:.6e}") for x in s[-4:][::-1]]


def dctc_solve_general(
    U: np.ndarray, rho: np.ndarray, dS: int, dA: int
) -> tuple[np.ndarray, np.ndarray, int, float]:
    """Solve E_rho(sigma) = sigma; if unique uses exact SVD nullvector, else uses
    unital check or Cesaro iteration from I/dA (valid for unital/unique-branch
    benchmarks; NOT a general maximum-entropy optimizer for reducible direct sums)."""
    T = dctc_superop(U, rho, dS, dA)
    _, s, Vh = svd(T - np.eye(dA * dA, dtype=np.complex128))
    nullity = int(np.sum(s < 1e-8))
    if nullity == 1:
        sig = Vh[-1].conj().reshape(dA, dA)
        sig = 0.5 * (sig + sig.conj().T)
        tr = float(np.real(np.trace(sig)))
        if tr < 0:
            sig = -sig
            tr = -tr
        sig /= tr
        ev, ec = eigh(sig)
        ev = np.maximum(ev, 0.0)
        sig = (ec * ev) @ ec.conj().T
        sig /= float(np.real(np.trace(sig)))
    else:
        sig = np.eye(dA, dtype=np.complex128) / float(dA)
        if trace_dist((T @ sig.ravel()).reshape(dA, dA), sig) > 1e-13:
            for _ in range(500):
                sig_new = (T @ sig.ravel()).reshape(dA, dA)
                sig_new = 0.5 * (sig_new + sig_new.conj().T)
                if trace_dist(sig_new, sig) < 1e-14:
                    sig = sig_new
                    break
                sig = 0.5 * (sig + sig_new)
    full = U @ np.kron(rho, sig) @ U.conj().T
    full4 = full.reshape(dS, dA, dS, dA)
    phi_S = np.einsum("iaja->ij", full4)
    fp_A = np.einsum("iaib->ab", full4)
    return phi_S, sig, nullity, trace_dist(fp_A, sig)


# =============================================================================
# Schur-Weyl Irrep Extraction for S_3 (k = 2)
# =============================================================================

def schur_weyl_s3_blocks(U_sw: np.ndarray, d: int) -> dict:
    """Extract the exact scalar phase e^{i phi_0} on V_(3) and 2x2 unitary block U_(2,1)
    in the S_2-eigenbasis (|+>, |->) on the weight-(2,1) subspace of (C^d)^{otimes 3},
    and for d >= 3 also the scalar phase e^{i phi_alt} on V_(1,1,1)."""
    def basis_vec(a: int, b: int, c: int) -> np.ndarray:
        v = np.zeros(d ** 3, dtype=np.complex128)
        v[a * d * d + b * d + c] = 1.0
        return v

    # Weight-(2,1) subspace spanned by |001>, |010>, |100>
    e001, e010, e100 = basis_vec(0, 0, 1), basis_vec(0, 1, 0), basis_vec(1, 0, 0)
    v_sym = (e001 + e010 + e100) / math.sqrt(3.0)
    v_plus = (e001 + e010 - 2.0 * e100) / math.sqrt(6.0)   # P_(1,2) = +1
    v_minus = (e001 - e010) / math.sqrt(2.0)               # P_(1,2) = -1

    phase_sym = complex(v_sym.conj() @ U_sw @ v_sym)
    assert abs(abs(phase_sym) - 1.0) < 1e-13
    B21 = np.column_stack([v_plus, v_minus])
    U21 = B21.conj().T @ U_sw @ B21
    assert np.linalg.norm(U21.conj().T @ U21 - np.eye(2)) < 1e-13
    eigs21 = np.linalg.eigvals(U21)
    res_dist = float(min(abs(phase_sym - ev) for ev in eigs21))
    offdiag = float(abs(U21[0, 1]))

    out = {
        "phase_sym_V3_re_im": [round(phase_sym.real, 8), round(phase_sym.imag, 8)],
        "U21_offdiag_abs": round(offdiag, 8),
        "U21_eigs_re_im": [[round(ev.real, 8), round(ev.imag, 8)] for ev in sorted(eigs21, key=lambda z: math.atan2(z.imag, z.real))],
        "spectral_resonance_dist": round(res_dist, 8),
        "no_resonance_holds": bool(res_dist > 1e-6 and offdiag > 1e-6),
    }
    if d >= 3:
        v_alt = np.zeros(d ** 3, dtype=np.complex128)
        for perm in itertools.permutations((0, 1, 2)):
            # Parity of permutation
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
            sgn = -1.0 if (inv % 2 == 1) else 1.0
            v_alt += sgn * basis_vec(*perm)
        v_alt /= math.sqrt(6.0)
        phase_alt = complex(v_alt.conj() @ U_sw @ v_alt)
        assert abs(abs(phase_alt) - 1.0) < 1e-13
        alt_res_dist = float(min(abs(phase_alt - ev) for ev in eigs21))
        out["phase_alt_V111_re_im"] = [round(phase_alt.real, 8), round(phase_alt.imag, 8)]
        out["alt_resonance_dist"] = round(alt_res_dist, 8)
    return out


def build_s3_from_irrep_blocks(phase_sym: complex, U21: np.ndarray) -> np.ndarray:
    """Reconstruct exact U_SW in C[S_3] cap U(8) directly from (phase_sym, U21) on V_(3) (+) V_(2,1)."""
    # Express U_SW as a linear combination of the 6 permutations in S_3 using Peter-Weyl / Artin-Wedderburn
    # representation matrices in the S_2-eigenbasis (|+>, |->) of V_(2,1):
    #   (1,2) -> diag(1, -1)  [slots 1,2 are indices (1,2) in 0-based (0,1,2)]
    #   (0,1) -> [[-1/2, sqrt(3)/2], [sqrt(3)/2, 1/2]]  (check directly on v_plus, v_minus!)
    d = 2
    P_list = {
        (0, 1, 2): perm_matrix(d, (0, 1, 2)),
        (1, 0, 2): perm_matrix(d, (1, 0, 2)),
        (2, 1, 0): perm_matrix(d, (2, 1, 0)),
        (0, 2, 1): perm_matrix(d, (0, 2, 1)),
        (1, 2, 0): perm_matrix(d, (1, 2, 0)),
        (2, 0, 1): perm_matrix(d, (2, 0, 1)),
    }
    def bvec(a: int, b: int, c: int) -> np.ndarray:
        v = np.zeros(8, dtype=np.complex128)
        v[a * 4 + b * 2 + c] = 1.0
        return v

    v_plus = (bvec(0, 0, 1) + bvec(0, 1, 0) - 2.0 * bvec(1, 0, 0)) / math.sqrt(6.0)
    v_minus = (bvec(0, 0, 1) - bvec(0, 1, 0)) / math.sqrt(2.0)
    B21 = np.column_stack([v_plus, v_minus])

    # Project onto C[S_3] on (C^2)^{otimes 3}: dim = 1 + 4 = 5 (since V_(1,1,1) = 0 for d=2).
    # Fourier inversion on S_3 with V_(1,1,1) set to 1 (doesn't act on C^2):
    # c(g) = (1/6) * [1 * phase_sym * 1 + 2 * Tr(rho_{2,1}(g^{-1}) U21) + 1 * sgn(g) * 1]
    U_sw = np.zeros((8, 8), dtype=np.complex128)
    for perm, P in P_list.items():
        rho21_g = B21.conj().T @ P @ B21
        # rho21(g^{-1}) = rho21(g)^dag since representation is unitary
        coeff = (phase_sym + 2.0 * np.trace(rho21_g.conj().T @ U21)) / 6.0
        U_sw += coeff * P
    assert np.linalg.norm(U_sw.conj().T @ U_sw - np.eye(8)) < 1e-13
    return U_sw


# =============================================================================
# Part 1 & 2: Certify L_6^(2) on (2,4) in U(8) and (3,9) in U(27)
# =============================================================================

def certify_class_l6_k2(d: int, seed: int) -> dict:
    """8-way non-intersection certification of L_6^(2) on (d, d^2) in U(d^3), plus
    Schur-Weyl spectral audit, fixed-point nonlinearity Delta_FP, and negative controls."""
    rng = np.random.default_rng(seed)
    dS, dA = d, d * d
    P_01 = perm_matrix(d, (1, 0, 2))
    P_02 = perm_matrix(d, (2, 1, 0))
    P_12 = perm_matrix(d, (0, 2, 1))
    P_012 = perm_matrix(d, (1, 2, 0))
    P_021 = perm_matrix(d, (2, 0, 1))

    H_sw = 0.73 * P_01 + 1.19 * P_02 + 0.41 * P_12 + 0.37 * (P_012 + P_021) + 0.29j * (P_012 - P_021)
    U_sw = expm(1j * H_sw)
    assert np.linalg.norm(U_sw.conj().T @ U_sw - np.eye(dS * dA)) < 1e-13

    sw_info = schur_weyl_s3_blocks(U_sw, d)

    V_S = random_unitary(dS, rng)
    W_S = random_unitary(dS, rng)
    W_A = random_unitary(dA, rng)
    U = np.kron(V_S, W_A) @ U_sw @ np.kron(W_S, W_A.conj().T)
    unit_err = float(np.linalg.norm(U.conj().T @ U - np.eye(dS * dA)))
    assert unit_err < 1e-13

    # Non-L1 & Non-L4 partial-transpose singular values
    Uts = partial_transpose_S(U, dS, dA)
    s_uts = svd(Uts, compute_uv=False)
    smin_uts = float(np.min(s_uts))
    smax_uts = float(np.max(s_uts))
    assert 0.1 < smin_uts < 0.90

    # Non-L3 strict irreducibility
    comm_dim, comm_eigs = kraus_commutant_dim(U, dS, dA)
    assert comm_dim == 1

    # Standard test inputs (exact match with baseline ordering & seed)
    inputs = [random_density(dS, rng, rank=1) for _ in range(4)] + [random_density(dS, rng, rank=dS) for _ in range(4)]
    e0 = np.zeros((dS, dS), dtype=np.complex128)
    e0[0, 0] = 1.0
    inputs.append(e0)
    # For d=3 also test intermediate rank-2 states
    extra_rank2 = [random_density(dS, rng, rank=2) for _ in range(3)] if d == 3 else []

    VW_S = V_S @ W_S
    max_fp_res = 0.0
    max_sig_err = 0.0
    max_phi_err = 0.0
    max_fp_purity = 0.0
    max_out_purity = 0.0
    min_gap_sv = 1e9
    sigs = []
    phis = []
    for rho in inputs:
        phi_S, sig_A, nullity, fp_res, gap_sv = dctc_solve_unique(U, rho, dS, dA)
        assert nullity == 1
        r_rot = W_S @ rho @ W_S.conj().T
        sig_ex = W_A @ np.kron(r_rot, r_rot) @ W_A.conj().T
        phi_ex = VW_S @ rho @ VW_S.conj().T
        max_fp_res = max(max_fp_res, fp_res)
        max_sig_err = max(max_sig_err, trace_dist(sig_A, sig_ex))
        max_phi_err = max(max_phi_err, trace_dist(phi_S, phi_ex))
        max_fp_purity = max(max_fp_purity, purity(sig_A))
        max_out_purity = max(max_out_purity, purity(phi_S))
        min_gap_sv = min(min_gap_sv, gap_sv)
        sigs.append(sig_A)
        phis.append(phi_S)

    rank2_max_err = None
    if extra_rank2:
        r2_err = 0.0
        for rho in extra_rank2:
            phi_S, sig_A, nullity, fp_res, gap_sv = dctc_solve_unique(U, rho, dS, dA)
            assert nullity == 1
            r_rot = W_S @ rho @ W_S.conj().T
            sig_ex = W_A @ np.kron(r_rot, r_rot) @ W_A.conj().T
            phi_ex = VW_S @ rho @ VW_S.conj().T
            r2_err = max(r2_err, fp_res, trace_dist(sig_A, sig_ex), trace_dist(phi_S, phi_ex))
            min_gap_sv = min(min_gap_sv, gap_sv)
        assert r2_err < 1e-13
        rank2_max_err = float(f"{r2_err:.3e}")

    assert max_fp_res < 1e-13 and max_sig_err < 1e-13 and max_phi_err < 1e-13
    assert abs(max_fp_purity - 1.0) < 1e-12 and abs(max_out_purity - 1.0) < 1e-12

    # Output linearity Delta_NL AND Fixed-Point Nonlinearity Delta_FP!
    max_delta_nl = 0.0
    max_delta_fp = 0.0
    for i in range(4):
        rho_mix = 0.37 * inputs[i] + 0.63 * inputs[i + 4]
        phi_mix, sig_mix, _, _, _ = dctc_solve_unique(U, rho_mix, dS, dA)
        phi_lin = 0.37 * phis[i] + 0.63 * phis[i + 4]
        sig_lin = 0.37 * sigs[i] + 0.63 * sigs[i + 4]
        max_delta_nl = max(max_delta_nl, trace_dist(phi_mix, phi_lin))
        max_delta_fp = max(max_delta_fp, trace_dist(sig_mix, sig_lin))
    assert max_delta_nl < 1e-13

    # Exact orthogonal-pure midpoint fixed-point nonlinearity (analytic value: 1 - 2^{1-k} = 0.5)
    e1 = np.zeros((dS, dS), dtype=np.complex128)
    e1[1, 1] = 1.0
    _, s_e0, _, _, _ = dctc_solve_unique(U, e0, dS, dA)
    _, s_e1, _, _, _ = dctc_solve_unique(U, e1, dS, dA)
    _, s_em, _, _, _ = dctc_solve_unique(U, 0.5 * (e0 + e1), dS, dA)
    orth_delta_fp = trace_dist(s_em, 0.5 * (s_e0 + s_e1))
    assert abs(orth_delta_fp - 0.5) < 1e-13

    fp_variation = trace_dist(sigs[0], sigs[1])
    assert fp_variation > 0.3

    result = {
        "dim_S_A": [dS, dA],
        "total_dim": dS * dA,
        "k_copies": 2,
        "dS_is_prime": all(dS % m != 0 for m in range(2, dS)),
        "unitarity_err": float(f"{unit_err:.3e}"),
        "schur_weyl_blocks": sw_info,
        "not_L1_smin_smax_U_TS": [round(smin_uts, 6), round(smax_uts, 6)],
        "not_L2ext_dS_neq_dA": dS != dA,
        "not_L3_comm_dim": comm_dim,
        "not_L3_comm_smallest_eigs": comm_eigs,
        "not_L4_fp_variation_td": round(fp_variation, 6),
        "not_L4_L5_max_fp_purity": round(max_fp_purity, 12),
        "max_out_purity": round(max_out_purity, 12),
        "all_tested_inputs_unique": True,
        "tested_input_count": len(inputs) + len(extra_rank2),
        "svd_nullity_tol": 1e-8,
        "commutant_eig_tol": 1e-9,
        "min_uniqueness_sv_gap": round(min_gap_sv, 6),
        "max_fp_residual": float(f"{max_fp_res:.3e}"),
        "max_sigma_formula_err": float(f"{max_sig_err:.3e}"),
        "max_phi_formula_err": float(f"{max_phi_err:.3e}"),
        "sample_max_delta_NL": float(f"{max_delta_nl:.3e}"),
        "sample_max_delta_FP_mixed_pairs": round(max_delta_fp, 6),
        "exact_orth_pure_delta_FP": round(orth_delta_fp, 12),
        "rank2_max_err": rank2_max_err,
    }

    if d == 2:
        # Bloch-sphere 26-point pure-state uniqueness sweep
        bloch_states = []
        for th, ph in [(0.0, 0.0), (math.pi, 0.0), (0.5 * math.pi, 0.0), (0.5 * math.pi, math.pi),
                       (0.5 * math.pi, 0.5 * math.pi), (0.5 * math.pi, 1.5 * math.pi)]:
            ket = np.array([math.cos(0.5 * th), math.sin(0.5 * th) * np.exp(1j * ph)], dtype=np.complex128)
            bloch_states.append(np.outer(ket, ket.conj()))
        golden = (1.0 + math.sqrt(5.0)) / 2.0
        for m in range(20):
            z = 1.0 - 2.0 * (m + 0.5) / 20.0
            th = math.acos(max(-1.0, min(1.0, z)))
            ph = 2.0 * math.pi * m / golden
            ket = np.array([math.cos(0.5 * th), math.sin(0.5 * th) * np.exp(1j * ph)], dtype=np.complex128)
            bloch_states.append(np.outer(ket, ket.conj()))
        bloch_max_err = 0.0
        bloch_min_gap = 1e9
        for rho in bloch_states:
            phi_S, sig_A, nullity, fp_res, gap_sv = dctc_solve_unique(U, rho, 2, 4)
            assert nullity == 1
            r_rot = W_S @ rho @ W_S.conj().T
            bloch_max_err = max(
                bloch_max_err,
                fp_res,
                trace_dist(sig_A, W_A @ np.kron(r_rot, r_rot) @ W_A.conj().T),
                trace_dist(phi_S, VW_S @ rho @ VW_S.conj().T),
            )
            bloch_min_gap = min(bloch_min_gap, gap_sv)
        assert bloch_max_err < 1e-13
        result["bloch_26pt_pure_sweep"] = {
            "count": len(bloch_states),
            "all_unique": True,
            "max_err": float(f"{bloch_max_err:.3e}"),
            "min_sv_gap": round(bloch_min_gap, 6),
        }

        # Negative Control 1: S_3-breaking perturbations (1-body V1 = Z_0 [O(eps^2)] vs 2-body V2 = Z_0 Z_1 [O(|eps|)])
        Z2 = np.diag([1.0, -1.0]).astype(np.complex128)
        V1_Z0 = np.kron(Z2, np.eye(4, dtype=np.complex128))
        V2_Z0Z1 = np.kron(np.kron(Z2, Z2), np.eye(2, dtype=np.complex128))
        rA, rB = inputs[0], inputs[1]
        rM = 0.5 * (rA + rB)
        r0_p = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
        rp_p = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
        rm_p = 0.5 * (r0_p + rp_p)
        eps_grid = [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.45, 0.55]
        eps_sweep_V1 = []
        eps_sweep_V2 = []
        for eps in eps_grid:
            U_p1 = expm(1j * (H_sw + eps * V1_Z0))
            pA, sA, _, _, _ = dctc_solve_unique(U_p1, rA, 2, 4)
            pB, sB, _, _, _ = dctc_solve_unique(U_p1, rB, 2, 4)
            pM, sM, _, _, _ = dctc_solve_unique(U_p1, rM, 2, 4)
            dnl_1 = trace_dist(pM, 0.5 * (pA + pB))
            dfp_1 = trace_dist(sM, 0.5 * (sA + sB))
            p0_1, _, _, _, _ = dctc_solve_unique(U_p1, r0_p, 2, 4)
            pp_1, _, _, _, _ = dctc_solve_unique(U_p1, rp_p, 2, 4)
            pm_1, _, _, _, _ = dctc_solve_unique(U_p1, rm_p, 2, 4)
            dnl_1_0p = trace_dist(pm_1, 0.5 * (p0_1 + pp_1))
            eps_sweep_V1.append({
                "eps": eps,
                "pair_random_delta_NL": float(f"{dnl_1:.6e}"),
                "pair_random_delta_FP": float(f"{dfp_1:.6e}"),
                "pair_0_plus_delta_NL": float(f"{dnl_1_0p:.6e}"),
            })
            U_p2 = expm(1j * (H_sw + eps * V2_Z0Z1))
            p0_2, s0_2, _, _, _ = dctc_solve_unique(U_p2, r0_p, 2, 4)
            pp_2, sp_2, _, _, _ = dctc_solve_unique(U_p2, rp_p, 2, 4)
            pm_2, sm_2, _, _, _ = dctc_solve_unique(U_p2, rm_p, 2, 4)
            dnl_2_0p = trace_dist(pm_2, 0.5 * (p0_2 + pp_2))
            dfp_2_0p = trace_dist(sm_2, 0.5 * (s0_2 + sp_2))
            eps_sweep_V2.append({
                "eps": eps,
                "pair_0_plus_delta_NL": float(f"{dnl_2_0p:.6e}"),
                "pair_0_plus_delta_FP": float(f"{dfp_2_0p:.6e}"),
            })

        # Asymptotic scaling check at eps = 1e-2, 1e-3, 1e-4 on (|0><0|, |+><+|)
        asym_scaling = []
        for eps_s in [1e-2, 1e-3, 1e-4]:
            U1s = expm(1j * (H_sw + eps_s * V1_Z0))
            U2s = expm(1j * (H_sw + eps_s * V2_Z0Z1))
            d1 = trace_dist(
                dctc_solve_unique(U1s, rm_p, 2, 4)[0],
                0.5 * (dctc_solve_unique(U1s, r0_p, 2, 4)[0] + dctc_solve_unique(U1s, rp_p, 2, 4)[0]),
            )
            d2 = trace_dist(
                dctc_solve_unique(U2s, rm_p, 2, 4)[0],
                0.5 * (dctc_solve_unique(U2s, r0_p, 2, 4)[0] + dctc_solve_unique(U2s, rp_p, 2, 4)[0]),
            )
            asym_scaling.append({
                "eps": eps_s,
                "V1_Z0_D_over_eps2": round(d1 / (eps_s ** 2), 6),
                "V2_Z0Z1_D_over_eps": round(d2 / eps_s, 6),
            })
        assert abs(asym_scaling[-1]["V2_Z0Z1_D_over_eps"] - 0.5) < 1e-4

        nc1_row = [row for row in eps_sweep_V1 if abs(row["eps"] - 0.35) < 1e-12][0]
        nc1_v2_row = [row for row in eps_sweep_V2 if abs(row["eps"] - 0.35) < 1e-12][0]
        assert nc1_row["pair_random_delta_NL"] > 5e-3
        assert nc1_row["pair_0_plus_delta_NL"] > 0.03
        result["nc1_broken_S3_V1_random_pair_delta_NL"] = round(nc1_row["pair_random_delta_NL"], 6)
        result["nc1_broken_S3_V1_random_pair_delta_FP"] = round(nc1_row["pair_random_delta_FP"], 6)
        result["nc1_broken_S3_V1_0plus_pair_delta_NL"] = round(nc1_row["pair_0_plus_delta_NL"], 6)
        result["nc1_broken_S3_V2_0plus_pair_delta_NL"] = round(nc1_v2_row["pair_0_plus_delta_NL"], 6)
        result["nc1_broken_S3_V2_0plus_pair_delta_FP"] = round(nc1_v2_row["pair_0_plus_delta_FP"], 6)
        result["nc1_perturbation_sweep_V1_Z0"] = eps_sweep_V1
        result["nc1_perturbation_sweep_V2_Z0Z1"] = eps_sweep_V2
        result["nc1_asymptotic_scaling"] = asym_scaling

        # Negative Control 2: Symmetric A1 <-> A2 weights -> comm_dim == 2 (reducible L3)
        H_sym = 0.73 * (P_01 + P_02) + 0.41 * P_12 + 0.37 * (P_012 + P_021)
        U_sym = expm(1j * H_sym)
        nc2_comm, nc2_eigs = kraus_commutant_dim(U_sym, 2, 4)
        nc2_sw = schur_weyl_s3_blocks(U_sym, 2)
        assert nc2_comm == 2 and nc2_sw["U21_offdiag_abs"] < 1e-12
        result["nc2_symmetric_A1A2"] = {
            "comm_dim": nc2_comm,
            "comm_smallest_eigs": nc2_eigs,
            "U21_offdiag_abs": nc2_sw["U21_offdiag_abs"],
        }

        # Negative Control 3: Spectral resonance e^{i phi_0} in Spec(U_(2,1)) with (U_(2,1))_+- != 0!
        # Choose phase_sym = 1.0, and U21 = R(alpha) diag(1.0, e^{i*1.3}) R(alpha)^T with alpha = 0.65
        alpha = 0.65
        R_al = np.array([[math.cos(alpha), -math.sin(alpha)], [math.sin(alpha), math.cos(alpha)]], dtype=np.complex128)
        U21_res = R_al @ np.diag([1.0 + 0.0j, np.exp(1.3j)]) @ R_al.T
        U_res = build_s3_from_irrep_blocks(1.0 + 0.0j, U21_res)
        res_comm, res_comm_eigs = kraus_commutant_dim(U_res, 2, 4)
        res_sw = schur_weyl_s3_blocks(U_res, 2)
        null_mixed, sv_mixed = dctc_nullity(U_res, inputs[4], 2, 4)
        null_pure0, sv_pure0 = dctc_nullity(U_res, e0, 2, 4)
        null_purer, sv_purer = dctc_nullity(U_res, inputs[0], 2, 4)
        assert res_comm == 1, f"Expected irreducible comm_dim=1 at resonance, got {res_comm}"
        assert res_sw["U21_offdiag_abs"] > 0.3 and res_sw["spectral_resonance_dist"] < 1e-12
        assert null_mixed == 1, f"Expected unique FP on full-rank mixed input, got {null_mixed}"
        assert null_pure0 >= 2 and null_purer >= 2, f"Expected pure-state degeneracy >= 2, got {null_pure0}, {null_purer}"
        result["nc3_spectral_resonance"] = {
            "comm_dim": res_comm,
            "comm_smallest_eigs": res_comm_eigs,
            "U21_offdiag_abs": res_sw["U21_offdiag_abs"],
            "spectral_resonance_dist": res_sw["spectral_resonance_dist"],
            "full_rank_mixed_nullity": null_mixed,
            "pure_e0_nullity": null_pure0,
            "pure_random_nullity": null_purer,
            "pure_e0_smallest_svs": sv_pure0,
            "full_rank_smallest_svs": sv_mixed,
        }

    return result


# =============================================================================
# Part 3: Higher-Order Tower L_6^(3) on (2, 8) in U(16)
# =============================================================================

def certify_class_l6_k3(seed: int = 20261217) -> dict:
    """8-way non-intersection certification of k=3 tower L_6^(3) on (2, 8) in U(16)."""
    rng = np.random.default_rng(seed)
    d, k = 2, 3
    dS, dA = d, d ** k  # (2, 8), total dim 16 < 32!

    # Explicit asymmetric Hermitian generator in C[S_4] breaking all A1, A2, A3 exchange symmetries
    P_01 = perm_matrix(d, (1, 0, 2, 3))
    P_02 = perm_matrix(d, (2, 1, 0, 3))
    P_03 = perm_matrix(d, (3, 1, 2, 0))
    P_12 = perm_matrix(d, (0, 2, 1, 3))
    P_13 = perm_matrix(d, (0, 3, 2, 1))
    P_23 = perm_matrix(d, (0, 1, 3, 2))
    P_0123 = perm_matrix(d, (1, 2, 3, 0))
    P_0321 = perm_matrix(d, (3, 0, 1, 2))
    P_012 = perm_matrix(d, (1, 2, 0, 3))
    P_021 = perm_matrix(d, (2, 0, 1, 3))

    H_sw = (
        0.53 * P_01 + 0.97 * P_02 + 1.41 * P_03
        + 0.31 * P_12 + 0.67 * P_13 + 1.09 * P_23
        + 0.43 * (P_0123 + P_0321) + 0.29j * (P_0123 - P_0321)
        + 0.23 * (P_012 + P_021) + 0.19j * (P_012 - P_021)
    )
    assert np.linalg.norm(H_sw - H_sw.conj().T) < 1e-14
    U_sw = expm(1j * H_sw)
    assert np.linalg.norm(U_sw.conj().T @ U_sw - np.eye(dS * dA)) < 1e-13

    V_S = random_unitary(dS, rng)
    W_S = random_unitary(dS, rng)
    W_A = random_unitary(dA, rng)
    U = np.kron(V_S, W_A) @ U_sw @ np.kron(W_S, W_A.conj().T)
    unit_err = float(np.linalg.norm(U.conj().T @ U - np.eye(dS * dA)))
    assert unit_err < 1e-13

    Uts = partial_transpose_S(U, dS, dA)
    s_uts = svd(Uts, compute_uv=False)
    smin_uts, smax_uts = float(np.min(s_uts)), float(np.max(s_uts))
    assert 0.05 < smin_uts < 0.95

    comm_dim, comm_eigs = kraus_commutant_dim(U, dS, dA)
    assert comm_dim == 1

    inputs = [random_density(dS, rng, rank=1) for _ in range(4)] + [random_density(dS, rng, rank=dS) for _ in range(4)]
    e0 = np.diag([1.0, 0.0]).astype(np.complex128)
    e1 = np.diag([0.0, 1.0]).astype(np.complex128)
    inputs.append(e0)

    VW_S = V_S @ W_S
    max_fp_res = 0.0
    max_sig_err = 0.0
    max_phi_err = 0.0
    max_fp_purity = 0.0
    max_out_purity = 0.0
    min_gap_sv = 1e9
    sigs, phis = [], []
    for rho in inputs:
        phi_S, sig_A, nullity, fp_res, gap_sv = dctc_solve_unique(U, rho, dS, dA)
        assert nullity == 1
        r_rot = W_S @ rho @ W_S.conj().T
        sig_ex = W_A @ tensor_power(r_rot, 3) @ W_A.conj().T
        phi_ex = VW_S @ rho @ VW_S.conj().T
        max_fp_res = max(max_fp_res, fp_res)
        max_sig_err = max(max_sig_err, trace_dist(sig_A, sig_ex))
        max_phi_err = max(max_phi_err, trace_dist(phi_S, phi_ex))
        max_fp_purity = max(max_fp_purity, purity(sig_A))
        max_out_purity = max(max_out_purity, purity(phi_S))
        min_gap_sv = min(min_gap_sv, gap_sv)
        sigs.append(sig_A)
        phis.append(phi_S)

    assert max_fp_res < 1e-13 and max_sig_err < 1e-13 and max_phi_err < 1e-13

    max_delta_nl = 0.0
    max_delta_fp = 0.0
    for i in range(4):
        rho_mix = 0.37 * inputs[i] + 0.63 * inputs[i + 4]
        phi_mix, sig_mix, _, _, _ = dctc_solve_unique(U, rho_mix, dS, dA)
        max_delta_nl = max(max_delta_nl, trace_dist(phi_mix, 0.37 * phis[i] + 0.63 * phis[i + 4]))
        max_delta_fp = max(max_delta_fp, trace_dist(sig_mix, 0.37 * sigs[i] + 0.63 * sigs[i + 4]))
    assert max_delta_nl < 1e-13

    # Exact orthogonal-pure midpoint Delta_FP = 1 - 2^{1-3} = 3/4 = 0.75!
    _, s_e0, _, _, _ = dctc_solve_unique(U, e0, dS, dA)
    _, s_e1, _, _, _ = dctc_solve_unique(U, e1, dS, dA)
    _, s_em, _, _, _ = dctc_solve_unique(U, 0.5 * (e0 + e1), dS, dA)
    orth_delta_fp = trace_dist(s_em, 0.5 * (s_e0 + s_e1))
    assert abs(orth_delta_fp - 0.75) < 1e-13

    fp_variation = trace_dist(sigs[0], sigs[1])
    assert fp_variation > 0.3

    # Negative Control 1: S_4-breaking perturbation
    Z_break = np.kron(np.diag([1.0, -1.0]), np.eye(8, dtype=np.complex128))
    U_broken = expm(1j * (H_sw + 0.35 * Z_break))
    pA, _, _, _, _ = dctc_solve_unique(U_broken, inputs[0], 2, 8)
    pB, _, _, _, _ = dctc_solve_unique(U_broken, inputs[1], 2, 8)
    pM, _, _, _, _ = dctc_solve_unique(U_broken, 0.5 * (inputs[0] + inputs[1]), 2, 8)
    nc1_nl = trace_dist(pM, 0.5 * (pA + pB))
    assert nc1_nl > 1e-3

    # Negative Control 2: S_3-symmetric ancilla weights -> comm_dim > 1
    H_sym4 = 0.73 * (P_01 + P_02 + P_03) + 0.41 * (P_12 + P_13 + P_23)
    U_sym4 = expm(1j * H_sym4)
    nc2_comm, nc2_eigs = kraus_commutant_dim(U_sym4, 2, 8)
    assert nc2_comm > 1

    return {
        "dim_S_A": [dS, dA],
        "total_dim": dS * dA,
        "k_copies": 3,
        "dS_is_prime": True,
        "unitarity_err": float(f"{unit_err:.3e}"),
        "not_L1_smin_smax_U_TS": [round(smin_uts, 6), round(smax_uts, 6)],
        "not_L2ext_dS_neq_dA": True,
        "not_L3_comm_dim": comm_dim,
        "not_L3_comm_smallest_eigs": comm_eigs,
        "not_L4_fp_variation_td": round(fp_variation, 6),
        "not_L4_L5_max_fp_purity": round(max_fp_purity, 12),
        "max_out_purity": round(max_out_purity, 12),
        "all_tested_inputs_unique": True,
        "tested_input_count": len(inputs),
        "svd_nullity_tol": 1e-8,
        "commutant_eig_tol": 1e-9,
        "min_uniqueness_sv_gap": round(min_gap_sv, 6),
        "max_fp_residual": float(f"{max_fp_res:.3e}"),
        "max_sigma_formula_err": float(f"{max_sig_err:.3e}"),
        "max_phi_formula_err": float(f"{max_phi_err:.3e}"),
        "sample_max_delta_NL": float(f"{max_delta_nl:.3e}"),
        "sample_max_delta_FP_mixed_pairs": round(max_delta_fp, 6),
        "exact_orth_pure_delta_FP": round(orth_delta_fp, 12),
        "nc1_broken_S4_sample_pair_delta_NL": round(nc1_nl, 6),
        "nc2_symmetric_ancilla_comm_dim": nc2_comm,
        "nc2_symmetric_ancilla_eigs": nc2_eigs,
    }


# =============================================================================
# Part 4: Composite Tensor Tower L_1^(depol)(2,4) (x) L_6^(2)(2,4) on (4,16) in U(64)
# =============================================================================

def build_pauli_depol_24(rng: np.random.Generator) -> np.ndarray:
    """Primitive completely-depolarizing L1 unitary U_depol in U(2 x 4) = U(8)."""
    paulis = [
        np.eye(2, dtype=np.complex128),
        np.array([[0, 1], [1, 0]], dtype=np.complex128),
        np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        np.array([[1, 0], [0, -1]], dtype=np.complex128),
    ]
    F4 = np.array([[np.exp(2j * math.pi * a * b / 4.0) for b in range(4)] for a in range(4)], dtype=np.complex128) / 2.0
    U_pauli = np.zeros((8, 8), dtype=np.complex128)
    for m in range(4):
        Pm = np.zeros((4, 4), dtype=np.complex128)
        Pm[m, m] = 1.0
        U_pauli += np.kron(paulis[m], Pm)
    U_dep = (
        np.kron(random_unitary(2, rng), random_unitary(4, rng) @ F4)
        @ U_pauli
        @ np.kron(random_unitary(2, rng), random_unitary(4, rng))
    )
    Uts = partial_transpose_S(U_dep, 2, 4)
    assert np.linalg.norm(Uts.conj().T @ Uts - np.eye(8)) < 1e-13
    r_chk = random_density(2, rng, rank=1)
    out_chk = ptrace(U_dep @ np.kron(r_chk, np.eye(4) / 4.0) @ U_dep.conj().T, [2, 4], [0])
    assert trace_dist(out_chk, np.eye(2) / 2.0) < 1e-13
    return U_dep


def certify_composite_l1_x_l6(seed: int = 20261218) -> dict:
    """Certify composite tensor class L_1^(depol)(2,4) (x) L_6^(2)(2,4) on (4,16) in U(64),
    proving strict disjointness from ALL SIX classes L_1, L_2^ext, L_3, L_4, L_5, and L_6^(k)."""
    rng = np.random.default_rng(seed)
    dS1, dA1, dS2, dA2 = 2, 4, 2, 4
    dS, dA = dS1 * dS2, dA1 * dA2  # (4, 16), total dim 64

    U1 = build_pauli_depol_24(rng)
    P_01 = perm_matrix(2, (1, 0, 2))
    P_02 = perm_matrix(2, (2, 1, 0))
    P_12 = perm_matrix(2, (0, 2, 1))
    P_012 = perm_matrix(2, (1, 2, 0))
    P_021 = perm_matrix(2, (2, 0, 1))
    H_sw = 0.73 * P_01 + 1.19 * P_02 + 0.41 * P_12 + 0.37 * (P_012 + P_021) + 0.29j * (P_012 - P_021)
    U2 = expm(1j * H_sw)

    # Combine (S1, A1, S2, A2) -> (S1, S2, A1, A2)
    U_raw = np.kron(U1, U2).reshape(dS1, dA1, dS2, dA2, dS1, dA1, dS2, dA2)
    U_core = np.transpose(U_raw, (0, 2, 1, 3, 4, 6, 5, 7)).reshape(dS * dA, dS * dA)

    # Generic entangling local dressing on H_S = C^4 and H_A = C^16
    V_S = random_unitary(dS, rng)
    W_S = random_unitary(dS, rng)
    W_A = random_unitary(dA, rng)
    U = np.kron(V_S, W_A) @ U_core @ np.kron(W_S, W_A.conj().T)
    unit_err = float(np.linalg.norm(U.conj().T @ U - np.eye(dS * dA)))
    assert unit_err < 1e-13

    Uts = partial_transpose_S(U, dS, dA)
    s_uts = svd(Uts, compute_uv=False)
    smin_uts, smax_uts = float(np.min(s_uts)), float(np.max(s_uts))
    assert 0.1 < smin_uts < 0.9

    comm_dim, comm_eigs = kraus_commutant_dim(U, dS, dA)
    assert comm_dim == 1

    # Inputs: pure product (attains max FP purity 1/4 & max out purity 1/2), maximally entangled Bell state,
    # generic pure entangled states, and full-rank mixed states!
    bell = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    rho_bell = W_S.conj().T @ np.outer(bell, bell.conj()) @ W_S
    rho_prod0 = W_S.conj().T @ np.kron(np.diag([1.0, 0.0]), np.diag([1.0, 0.0])) @ W_S
    rho_prod1 = W_S.conj().T @ np.kron(np.diag([1.0, 0.0]), np.diag([0.0, 1.0])) @ W_S
    inputs = [
        rho_prod0,
        rho_prod1,
        rho_bell,
        random_density(dS, rng, rank=1),
        random_density(dS, rng, rank=2),
        random_density(dS, rng, rank=4),
    ]

    max_fp_res = 0.0
    max_sig_err = 0.0
    max_phi_err = 0.0
    max_fp_purity = 0.0
    max_out_purity = 0.0
    min_gap_sv = 1e9
    sigs, phis = [], []
    for rho in inputs:
        phi_S, sig_A, nullity, fp_res, gap_sv = dctc_solve_unique(U, rho, dS, dA)
        assert nullity == 1
        rt = W_S @ rho @ W_S.conj().T
        r2 = ptrace(rt, [2, 2], [1])
        sig_ex = W_A @ np.kron(np.eye(4, dtype=np.complex128) / 4.0, np.kron(r2, r2)) @ W_A.conj().T
        phi_ex = V_S @ np.kron(np.eye(2, dtype=np.complex128) / 2.0, r2) @ V_S.conj().T
        max_fp_res = max(max_fp_res, fp_res)
        max_sig_err = max(max_sig_err, trace_dist(sig_A, sig_ex))
        max_phi_err = max(max_phi_err, trace_dist(phi_S, phi_ex))
        max_fp_purity = max(max_fp_purity, purity(sig_A))
        max_out_purity = max(max_out_purity, purity(phi_S))
        min_gap_sv = min(min_gap_sv, gap_sv)
        sigs.append(sig_A)
        phis.append(phi_S)

    assert max_fp_res < 1e-13 and max_sig_err < 1e-13 and max_phi_err < 1e-13
    assert abs(max_fp_purity - 0.25) < 1e-12   # Strictly > 1/8 (rules out L5 on (4,16)!) and < 1 (rules out L6!)
    assert abs(max_out_purity - 0.50) < 1e-12  # Strictly < 1 (rules out unitary L6!)

    # Linearity on entangled + product pairs AND Fixed-Point Nonlinearity Delta_FP!
    max_delta_nl = 0.0
    for (i, j) in [(0, 1), (0, 2), (2, 5), (3, 4)]:
        rm = 0.41 * inputs[i] + 0.59 * inputs[j]
        pm, _, _, _, _ = dctc_solve_unique(U, rm, dS, dA)
        max_delta_nl = max(max_delta_nl, trace_dist(pm, 0.41 * phis[i] + 0.59 * phis[j]))
    assert max_delta_nl < 1e-13

    # Exact orthogonal-pure midpoint Delta_FP on (rho_prod0, rho_prod1): equals 0.5!
    _, s_mid, _, _, _ = dctc_solve_unique(U, 0.5 * (rho_prod0 + rho_prod1), dS, dA)
    orth_delta_fp = trace_dist(s_mid, 0.5 * (sigs[0] + sigs[1]))
    assert abs(orth_delta_fp - 0.5) < 1e-13

    return {
        "dim_S_A": [dS, dA],
        "total_dim": dS * dA,
        "unitarity_err": float(f"{unit_err:.3e}"),
        "not_L1_smin_smax_U_TS": [round(smin_uts, 6), round(smax_uts, 6)],
        "not_L2ext_dS_neq_dA": True,
        "not_L3_comm_dim": comm_dim,
        "not_L3_comm_smallest_eigs": comm_eigs,
        "not_L4_smin_U_TS_pos": round(smin_uts, 6),
        "not_L5_max_fp_purity_vs_L5_ceiling": [round(max_fp_purity, 12), 0.125],
        "not_L6_max_out_purity": round(max_out_purity, 12),
        "all_tested_inputs_unique": True,
        "tested_input_count": len(inputs),
        "svd_nullity_tol": 1e-8,
        "commutant_eig_tol": 1e-9,
        "min_uniqueness_sv_gap": round(min_gap_sv, 6),
        "max_fp_residual": float(f"{max_fp_res:.3e}"),
        "max_sigma_formula_err": float(f"{max_sig_err:.3e}"),
        "max_phi_formula_err": float(f"{max_phi_err:.3e}"),
        "sample_max_delta_NL": float(f"{max_delta_nl:.3e}"),
        "exact_orth_pure_delta_FP": round(orth_delta_fp, 12),
    }


# =============================================================================
# Part 5: Unified Taxonomy Benchmarks (L1..L5, Shadow Inequality, Haar Control)
# =============================================================================

def build_ame43() -> np.ndarray:
    U = np.zeros((9, 9), dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            U[((i + j) % 3) * 3 + ((i + 2 * j) % 3), i * 3 + j] = 1.0
    return U


def build_class_l5_unitary(
    U_depol: np.ndarray, dS1: int, dA1: int, d2: int, theta: float,
    V_S: np.ndarray, W_S: np.ndarray, W_A: np.ndarray,
) -> np.ndarray:
    P_th = math.cos(theta) * np.eye(d2 * d2, dtype=np.complex128) + 1j * math.sin(theta) * swap_mat(d2)
    U_raw = np.kron(U_depol, P_th).reshape(dS1, dA1, d2, d2, dS1, dA1, d2, d2)
    U_core = np.transpose(U_raw, (0, 2, 1, 3, 4, 6, 5, 7)).reshape(dS1 * d2 * dA1 * d2, dS1 * d2 * dA1 * d2)
    return np.kron(V_S, W_A) @ U_core @ np.kron(W_S, W_A.conj().T)


def run_taxonomy_benchmarks(seed: int = 20261219) -> dict:
    rng = np.random.default_rng(seed)

    # Shadow inequality exact values
    shadow_table = []
    for d1, d2 in [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4)]:
        s_val = (2.0 * (d1 - 1.0) / (d1 * d1 * d2)) * ((d1 - 1.0) * d2 - 2.0 * d1)
        shadow_table.append({
            "d1": d1, "d2": d2,
            "S_empty": round(s_val, 8),
            "allowed": bool(s_val >= -1e-12),
            "min_L5_dim_with_dSW2": [2 * d1, 2 * d2],
            "min_L5_total_dim": 4 * d1 * d2,
        })

    # Canonical class representatives for unified comparison table
    u1, u2 = random_unitary(3, rng), random_unitary(3, rng)
    v1, v2 = random_unitary(3, rng), random_unitary(3, rng)
    U_l1_33 = np.kron(u1, u2) @ build_ame43() @ np.kron(v1, v2)

    th2 = 0.73
    # Match W_A and W_A^dag for L2-ext
    WA2 = random_unitary(2, rng)
    U_l2_22 = (
        np.kron(random_unitary(2, rng), WA2)
        @ (math.cos(th2) * np.eye(4) + 1j * math.sin(th2) * swap_mat(2))
        @ np.kron(random_unitary(2, rng), WA2.conj().T)
    )

    # L4: Nested SWAP-Unital on (2, 4) in U(8)
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    CZ2 = np.diag([1.0, 1.0, 1.0, -1.0]).astype(np.complex128)
    W24 = np.kron(np.eye(2), H2) @ CZ2
    U_l4_24 = np.kron(random_unitary(2, rng), W24) @ np.kron(swap_mat(2), np.eye(2))

    # L5: Minimal rectangular (4, 8) in U(32) and minimal square (6, 6) in U(36)
    U_dep24 = build_pauli_depol_24(rng)
    WS_48 = random_unitary(4, rng)
    U_l5_48 = build_class_l5_unitary(
        U_dep24, 2, 4, 2, 0.85, random_unitary(4, rng), WS_48, random_unitary(8, rng)
    )
    WS_66 = random_unitary(6, rng)
    U_l5_66 = build_class_l5_unitary(
        U_l1_33, 3, 3, 2, 0.73, random_unitary(6, rng), WS_66, random_unitary(6, rng)
    )

    # Haar generic U(8) on (2, 4)
    U_haar_24 = random_unitary(8, rng)

    # Extremal pure probe states for each benchmark (so max/min pure-input purities are exact)
    e0_2 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    ep_2 = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
    prod0_48 = WS_48.conj().T @ np.kron(e0_2, e0_2) @ WS_48
    e0_3 = np.diag([1.0, 0.0, 0.0]).astype(np.complex128)
    prod0_66 = WS_66.conj().T @ np.kron(e0_3, e0_2) @ WS_66
    extra_probes = {
        "L4_nested_2x4": [e0_2, ep_2],
        "L5_rect_4x8": [prod0_48],
        "L5_sq_6x6": [prod0_66],
    }

    benchmarks = {}
    for name, U_m, dS_m, dA_m in [
        ("L1_AME43_3x3", U_l1_33, 3, 3),
        ("L2ext_2x2", U_l2_22, 2, 2),
        ("L4_nested_2x4", U_l4_24, 2, 4),
        ("L5_rect_4x8", U_l5_48, 4, 8),
        ("L5_sq_6x6", U_l5_66, 6, 6),
        ("Haar_generic_2x4", U_haar_24, 2, 4),
    ]:
        s_uts = svd(partial_transpose_S(U_m, dS_m, dA_m), compute_uv=False)
        cdim, _ = kraus_commutant_dim(U_m, dS_m, dA_m)
        rA = random_density(dS_m, rng, rank=1)
        rB = random_density(dS_m, rng, rank=1)
        rM = 0.5 * (rA + rB)
        pA, sA, _, _ = dctc_solve_general(U_m, rA, dS_m, dA_m)
        pB, sB, _, _ = dctc_solve_general(U_m, rB, dS_m, dA_m)
        pM, sM, _, _ = dctc_solve_general(U_m, rM, dS_m, dA_m)
        dnl = trace_dist(pM, 0.5 * (pA + pB))
        dfp = trace_dist(sM, 0.5 * (sA + sB))
        fp_var = trace_dist(sA, sB)
        fp_purs = [purity(sA), purity(sB)]
        out_purs = [purity(pA), purity(pB)]
        for r_ext in extra_probes.get(name, []):
            pE, sE, _, _ = dctc_solve_general(U_m, r_ext, dS_m, dA_m)
            fp_purs.append(purity(sE))
            out_purs.append(purity(pE))
        benchmarks[name] = {
            "dim_S_A": [dS_m, dA_m],
            "total_dim": dS_m * dA_m,
            "delta_NL": float(f"{dnl:.3e}"),
            "delta_FP": float(f"{dfp:.3e}"),
            "fp_variation": round(fp_var, 6),
            "smin_U_TS": float(f"{float(np.min(s_uts)):.6e}"),
            "smax_U_TS": round(float(np.max(s_uts)), 6),
            "comm_dim": cdim,
            "fp_purity_pure_in": round(max(fp_purs), 6),
            "out_purity_pure_in": round(max(out_purs), 6),
            "min_out_purity_pure_in": round(min(out_purs), 6),
        }

    # Check exact expectations
    assert benchmarks["L1_AME43_3x3"]["delta_NL"] < 1e-13 and benchmarks["L1_AME43_3x3"]["delta_FP"] < 1e-13
    assert benchmarks["L2ext_2x2"]["delta_NL"] < 1e-13 and benchmarks["L2ext_2x2"]["delta_FP"] < 1e-13
    assert benchmarks["L4_nested_2x4"]["delta_NL"] < 1e-13 and benchmarks["L4_nested_2x4"]["smin_U_TS"] < 1e-12
    assert benchmarks["L4_nested_2x4"]["delta_FP"] < 1e-13
    assert abs(benchmarks["L4_nested_2x4"]["fp_purity_pure_in"] - 0.5) < 1e-5
    assert abs(benchmarks["L4_nested_2x4"]["min_out_purity_pure_in"] - 0.5) < 1e-5
    assert benchmarks["L5_rect_4x8"]["delta_NL"] < 1e-13 and benchmarks["L5_rect_4x8"]["delta_FP"] < 1e-13
    assert abs(benchmarks["L5_rect_4x8"]["fp_purity_pure_in"] - 0.25) < 1e-5
    assert abs(benchmarks["L5_rect_4x8"]["out_purity_pure_in"] - 0.5) < 1e-5
    assert benchmarks["L5_sq_6x6"]["delta_NL"] < 1e-13 and benchmarks["L5_sq_6x6"]["delta_FP"] < 1e-13
    assert abs(benchmarks["L5_sq_6x6"]["fp_purity_pure_in"] - 1.0 / 3.0) < 1e-5
    assert abs(benchmarks["L5_sq_6x6"]["out_purity_pure_in"] - 1.0 / 3.0) < 1e-5
    assert benchmarks["Haar_generic_2x4"]["delta_NL"] > 1e-3

    # L4 continuous-theta rigidity break
    P_th = math.cos(0.8) * np.eye(4, dtype=np.complex128) + 1j * math.sin(0.8) * swap_mat(2)
    U_l4_th = np.kron(np.eye(2), W24) @ np.kron(P_th, np.eye(2))
    r0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    rp = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
    q0, _, _, _ = dctc_solve_general(U_l4_th, r0, 2, 4)
    qp, _, _, _ = dctc_solve_general(U_l4_th, rp, 2, 4)
    qm, _, _, _ = dctc_solve_general(U_l4_th, 0.5 * (r0 + rp), 2, 4)
    l4_rigidity_nl = trace_dist(qm, 0.5 * (q0 + qp))
    assert l4_rigidity_nl > 0.05

    return {
        "shadow_inequality_table": shadow_table,
        "class_benchmarks": benchmarks,
        "l4_rigidity_theta08_delta_NL": round(l4_rigidity_nl, 6),
    }


# =============================================================================
# Part 6: Exact Gaussian-Integer Minors, (2,3) Reflection, and Structural Counterexamples
# =============================================================================

def exact_observability_minor_mod_1009(d: int, k: int, ii: int, rows: list[int]) -> int:
    """Exact Gaussian-integer observability minor modulo 1009 (469^2 == -1 mod 1009)
    in the Eq. (14) left-action convention, certifying all-input uniqueness algebraically."""
    n = d ** k
    states = list(itertools.product(range(d), repeat=k + 1))
    num = {s: j for j, s in enumerate(states)}
    if k == 2:
        terms = [("01", 73), ("02", 119), ("12", 41), ("012", 37 + 29 * ii), ("021", 37 - 29 * ii)]
    else:
        terms = [
            ("01", 53), ("02", 97), ("03", 141), ("12", 31), ("13", 67), ("23", 109),
            ("0123", 43 + 29 * ii), ("0321", 43 - 29 * ii),
            ("012", 23 + 19 * ii), ("021", 23 - 19 * ii),
        ]
    G = [[0] * n for _ in states]  # first n columns (input slot 0 = |0>)
    for cyc, w in terms:
        for j, s in enumerate(states[:n]):
            t = list(s)
            for a, b in zip(cyc, cyc[1:] + cyc[:1]):
                t[int(b)] = s[int(a)]
            G[num[tuple(t)]][j] += w
    A, B = G[:n], G[n:]
    O = B.copy()
    for _ in range(2):
        B = [[sum(r[h] * A[h][c] for h in range(n)) for c in range(n)] for r in B]
        O.extend(B)
    assert all(r[0] == 0 for r in O)
    total = 0
    for p in itertools.permutations(range(1, n)):
        inv = sum(x > y for j, x in enumerate(p) for y in p[j + 1:])
        total += (-1 if (inv % 2 == 1) else 1) * math.prod(O[r][c] for r, c in zip(rows, p))
    return total % 1009


def run_structural_extensions_and_counterexamples() -> dict:
    """Verify: (i) exact mod-1009 observability minors for (2,4), (3,9), (2,8);
    (ii) 6D symmetric-subspace (2,3) rational-FP reflection U = 2 Pi_3 - I_6;
    (iii) reducible direct-sum ME nonlinearity counterexample SWAP (+) (X x I_2);
    (iv) composite (4,16) rank-deficient non-uniqueness counterexample with rho_2 > 0;
    (v) cyclic-shift external-reference Bell decorrelation."""
    # (i) Exact mod-1009 Gaussian-integer minors
    m_22 = exact_observability_minor_mod_1009(2, 2, 469, [0, 1, 4])
    m_32 = exact_observability_minor_mod_1009(3, 2, 469, [0, 1, 2, 6, 9, 11, 18, 27])
    m_23 = exact_observability_minor_mod_1009(2, 3, 469, [0, 1, 2, 3, 4, 8, 16])
    assert m_22 == 982 and m_32 == 387 and m_23 == 194

    # (ii) 6D symmetric-subspace reflection U = 2 Pi_3 - I_6 on C^2 (x) Sym^2(C^2) = (2, 3) in U(6)
    S3 = np.zeros((6, 4), dtype=np.complex128)
    S3[0, 0] = 1.0
    S3[1, 1] = math.sqrt(2.0 / 3.0); S3[3, 1] = math.sqrt(1.0 / 3.0)
    S3[2, 2] = math.sqrt(1.0 / 3.0); S3[4, 2] = math.sqrt(2.0 / 3.0)
    S3[5, 3] = 1.0
    U6 = 2.0 * (S3 @ S3.conj().T) - np.eye(6, dtype=np.complex128)
    assert np.linalg.norm(U6.conj().T @ U6 - np.eye(6)) < 1e-14
    sv6 = sorted(float(x) for x in svd(partial_transpose_S(U6, 2, 3), compute_uv=False))
    comm6, comm6_eigs = kraus_commutant_dim(U6, 2, 3)
    assert comm6 == 1
    assert abs(sv6[0] - 1.0 / 3.0) < 1e-12 and abs(sv6[-1] - 5.0 / 3.0) < 1e-12
    # Sym^2 projector basis map from C^4 -> C^3
    V_sym2 = np.array([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ], dtype=np.complex128)
    r0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    r1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    rp = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
    r_id = np.eye(2, dtype=np.complex128) / 2.0
    ket_c = np.array([2.0 + 1.0j, -5.0j], dtype=np.complex128)
    ket_c /= np.linalg.norm(ket_c)
    bx, by, bz = 0.11, 0.32, 0.79
    r_bloch = 0.5 * np.array([[1.0 + bz, bx - 1j * by], [bx + 1j * by, 1.0 - bz]], dtype=np.complex128)
    test_states_6 = [r0, r1, r_id, rp, 0.5 * (r0 + rp), np.outer(ket_c, ket_c.conj()), r_bloch]
    max_phi6_err = 0.0
    max_sig6_err = 0.0
    min_gap6 = 1e9
    for rho in test_states_6:
        phi_S, sig_A, nullity, fp_res, gap_sv = dctc_solve_unique(U6, rho, 2, 3)
        assert nullity == 1 and fp_res < 1e-14
        tau_ex = (V_sym2 @ np.kron(rho, rho) @ V_sym2.conj().T) / (0.5 * (1.0 + purity(rho)))
        max_phi6_err = max(max_phi6_err, float(np.linalg.norm(phi_S - rho)))
        max_sig6_err = max(max_sig6_err, float(np.linalg.norm(sig_A - tau_ex)))
        min_gap6 = min(min_gap6, gap_sv)
    assert max_phi6_err < 1e-14 and max_sig6_err < 1e-14
    s6_0 = dctc_solve_unique(U6, r0, 2, 3)[1]
    s6_1 = dctc_solve_unique(U6, r1, 2, 3)[1]
    s6_m = dctc_solve_unique(U6, 0.5 * (r0 + r1), 2, 3)[1]
    dfp_6 = trace_dist(s6_m, 0.5 * (s6_0 + s6_1))
    assert abs(dfp_6 - 1.0 / 3.0) < 1e-13
    # Sample-pair convexity trace-distance defect for (2,3) (same metric as all other witnesses)
    p6_r0 = dctc_solve_unique(U6, r0, 2, 3)[0]
    p6_r1 = dctc_solve_unique(U6, r1, 2, 3)[0]
    p6_rp = dctc_solve_unique(U6, rp, 2, 3)[0]
    p6_c = dctc_solve_unique(U6, test_states_6[5], 2, 3)[0]
    p6_b = dctc_solve_unique(U6, test_states_6[6], 2, 3)[0]
    dnl_6 = max(
        trace_dist(dctc_solve_unique(U6, 0.5 * (r0 + r1), 2, 3)[0], 0.5 * (p6_r0 + p6_r1)),
        trace_dist(dctc_solve_unique(U6, 0.5 * (r0 + rp), 2, 3)[0], 0.5 * (p6_r0 + p6_rp)),
        trace_dist(dctc_solve_unique(U6, 0.37 * test_states_6[5] + 0.63 * test_states_6[6], 2, 3)[0], 0.37 * p6_c + 0.63 * p6_b),
    )
    assert dnl_6 < 1e-14

    # (iii) Reducible direct-sum ME nonlinearity counterexample U = SWAP (+) (X x I_2) on (2, 4)
    def vn_ent(p: float) -> float:
        return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))
    w_me = lambda S: math.exp(S) / (math.exp(S) + 2.0)
    S_mid = vn_ent(0.75)
    reducible_me_defect = 0.5 * (w_me(S_mid) - 1.0 / 3.0)
    assert abs(reducible_me_defect - 0.06700510597) < 1e-9

    # (iv) Composite (4, 16) rank-deficient non-uniqueness counterexample with rho_2 > 0
    s_vec = np.ones((4, 1), dtype=np.complex128) / 2.0
    F_ref = np.eye(4, dtype=np.complex128) - 2.0 * (s_vec @ s_vec.conj().T)
    paulis = [
        np.eye(2, dtype=np.complex128),
        np.array([[0, 1], [1, 0]], dtype=np.complex128),
        np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
        np.array([[1, 0], [0, -1]], dtype=np.complex128),
    ]
    U1_ce = np.kron(np.eye(2), F_ref) @ sum(
        np.kron(paulis[a], np.diag([1.0 if i == a else 0.0 for i in range(4)])) for a in range(4)
    )
    C_shift = perm_matrix(2, (1, 2, 0))  # right cyclic shift |x0,x1,x2> -> |x2,x0,x1>
    U_ce = np.kron(U1_ce, C_shift).reshape(2, 4, 2, 4, 2, 4, 2, 4).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(64, 64)
    comm_ce, _ = kraus_commutant_dim(U_ce, 4, 16)
    null_id_ce, _ = dctc_nullity(U_ce, np.eye(4, dtype=np.complex128) / 4.0, 4, 16)
    rho_rd = np.kron(r0, r_id)  # rank-2 input with full-rank reduced state rho_2 = I_2/2 > 0!
    null_rd_ce, _ = dctc_nullity(U_ce, rho_rd, 4, 16)
    v_fix = np.array([1.0, 0.0, 0.0, -1.0], dtype=np.complex128) / math.sqrt(2.0)
    wa = np.eye(16, dtype=np.complex128) / 16.0
    wb = np.kron(np.outer(v_fix, v_fix.conj()), np.eye(4, dtype=np.complex128) / 4.0)
    tot_a = (U_ce @ np.kron(rho_rd, wa) @ U_ce.conj().T).reshape(4, 16, 4, 16)
    tot_b = (U_ce @ np.kron(rho_rd, wb) @ U_ce.conj().T).reshape(4, 16, 4, 16)
    res_a = trace_dist(np.einsum("iaib->ab", tot_a), wa)
    res_b = trace_dist(np.einsum("iaib->ab", tot_b), wb)
    phi_a = np.einsum("iaja->ij", tot_a)
    phi_b = np.einsum("iaja->ij", tot_b)
    phi_ab_dist = trace_dist(phi_a, phi_b)
    assert comm_ce == 1 and null_id_ce == 1 and null_rd_ce == 2
    assert res_a < 1e-14 and res_b < 1e-14 and abs(phi_ab_dist - 0.5) < 1e-13

    # (v) External reference system R decorrelation on Bell pair for cyclic shift C
    bell = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    rho_RS = np.outer(bell, bell.conj())
    rho_S_red = np.eye(2, dtype=np.complex128) / 2.0
    sig_C = np.kron(rho_S_red, rho_S_red)
    U_R_C = np.kron(np.eye(2, dtype=np.complex128), C_shift)
    full_RSA = (U_R_C @ np.kron(rho_RS, sig_C) @ U_R_C.conj().T).reshape(4, 4, 4, 4)
    out_RS = np.einsum("iaja->ij", full_RSA)
    ref_decorr_dist = trace_dist(out_RS, rho_RS)
    assert trace_dist(out_RS, np.eye(4, dtype=np.complex128) / 4.0) < 1e-14
    assert abs(ref_decorr_dist - 0.75) < 1e-14

    return {
        "exact_gaussian_integer_minors_mod_1009": {
            "modulus": 1009,
            "imag_unit_root": 469,
            "L6_k2_2x4_minor": m_22,
            "L6_k2_3x9_minor": m_32,
            "L6_k3_2x8_minor": m_23,
        },
        "dim6_symmetric_subspace_2x3": {
            "dim_S_A": [2, 3],
            "total_dim": 6,
            "comm_dim": comm6,
            "comm_smallest_eigs": comm6_eigs,
            "smin_smax_U_TS": [round(sv6[0], 6), round(sv6[-1], 6)],
            "tested_input_count": len(test_states_6),
            "all_tested_inputs_unique": True,
            "min_uniqueness_sv_gap": round(min_gap6, 6),
            "max_phi_frob_err": float(f"{max_phi6_err:.3e}"),
            "max_sigma_frob_err": float(f"{max_sig6_err:.3e}"),
            "sample_max_delta_NL": float(f"{dnl_6:.3e}"),
            "exact_orth_pure_delta_FP": round(dfp_6, 12),
            "max_fp_purity": 1.0,
            "max_out_purity": 1.0,
        },
        "reducible_direct_sum_ME_nonlinearity": {
            "dim_S_A": [2, 4],
            "midpoint_ME_defect_0_vs_maxmixed": round(reducible_me_defect, 11),
        },
        "composite_rank_deficient_nonuniqueness_4x16": {
            "comm_dim": comm_ce,
            "full_rank_maxmixed_nullity": null_id_ce,
            "rank2_rho2_posdef_nullity": null_rd_ce,
            "fp_a_residual": float(f"{res_a:.3e}"),
            "fp_b_residual": float(f"{res_b:.3e}"),
            "distinct_outputs_trace_dist": round(phi_ab_dist, 12),
        },
        "cyclic_shift_reference_decorrelation": {
            "bell_input_vs_output_trace_dist": round(ref_decorr_dist, 12),
            "output_is_product_I4_over_4": True,
        },
    }


# =============================================================================
# Part 7: Round-2 Boundary Stratification and Sharp Counterexamples
# =============================================================================

def run_boundary_and_counterexample_audit() -> dict:
    """Verify boundary classifications and structural counterexamples independently:
    (a) Full 7-stratum dimension table of C[S_3] cap U(8) (including P_(01) and general Q=0 family);
    (b) Independent 203-input direct 64x64 fixed-equation SVD audit of BOTH the (2,8) affine non-CP
        clock-memory unitary U_ncp (Prop. 3) and the (2,8) CPTP non-generable clock-memory unitary
        U_star (Prop. 4), including Choi reconstruction directly from solved outputs and PT spectra;
    (c) Independent U_d (d=2,3,4) commutant, nullity, and fixed-subspace ME projector audit,
        composite (4,16) boundary purity jump, and Cor. 1(c) interior full-rank pair;
    (d) Duhamel variational counterexample H = H_c + 2pi|000><000| for H notin C[S_3];
    (e) High-precision fp64 L_4 (theta=0.8) sample-pair midpoint defect (< 0.07548);
    (f) 4-block direct-sum S_0 + L S_0 + I_4 + L vs. restricted S_0 + L subspace counterexample."""
    # (a) 7-stratum dimension table on (2, 4) in U(8)
    def ket3(bits: str) -> np.ndarray:
        v = np.zeros(8, dtype=np.complex128)
        v[int(bits, 2)] = 1.0
        return v

    B_sw = np.zeros((8, 8), dtype=np.complex128)
    B_sw[:, 0] = ket3("000")
    B_sw[:, 1] = ket3("111")
    B_sw[:, 2] = (ket3("001") + ket3("010") + ket3("100")) / math.sqrt(3.0)
    B_sw[:, 3] = (ket3("110") + ket3("101") + ket3("011")) / math.sqrt(3.0)
    B_sw[:, 4] = (ket3("001") + ket3("010") - 2.0 * ket3("100")) / math.sqrt(6.0)
    B_sw[:, 5] = (ket3("001") - ket3("010")) / math.sqrt(2.0)
    B_sw[:, 6] = (ket3("110") + ket3("101") - 2.0 * ket3("011")) / math.sqrt(6.0)
    B_sw[:, 7] = (ket3("110") - ket3("101")) / math.sqrt(2.0)

    def build_sw3(z_ph: complex, M_std: np.ndarray) -> np.ndarray:
        D = np.zeros((8, 8), dtype=np.complex128)
        for idx in range(4):
            D[idx, idx] = z_ph
        D[4:6, 4:6] = M_std
        D[6:8, 6:8] = M_std
        return B_sw @ D @ B_sw.conj().T

    def rot2(th: float) -> np.ndarray:
        return np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]], dtype=np.complex128)

    r_mix2 = np.array([[0.63, 0.12 - 0.08j], [0.12 + 0.08j, 0.37]], dtype=np.complex128)
    r_pure2 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    w_ph = np.exp(1.3j)
    v_q0 = np.array([math.sqrt(3.0) / 2.0, -0.5], dtype=np.complex128)
    strata_specs = [
        ("b_ne0_R_ne0", 1.0, rot2(0.65) @ np.diag([np.exp(0.7j), w_ph]) @ rot2(0.65).T, [1, 1, 1]),
        ("b_ne0_R_eq0_Q_ne0_NC3", 1.0, rot2(0.65) @ np.diag([1.0, w_ph]) @ rot2(0.65).T, [1, 1, 4]),
        ("b_ne0_R_eq0_Q_eq0_P01", 1.0, np.array([[-0.5, math.sqrt(3.0) / 2.0], [math.sqrt(3.0) / 2.0, 0.5]], dtype=np.complex128), [4, 4, 4]),
        ("b_ne0_R_eq0_Q_eq0_general", 1.0, np.eye(2, dtype=np.complex128) + (w_ph - 1.0) * np.outer(v_q0, v_q0.conj()), [4, 4, 4]),
        ("b_eq0_a_ne_z_h_ne_z", 1.0, np.diag([np.exp(0.7j), w_ph]), [2, 2, 2]),
        ("b_eq0_a_ne_z_h_eq_z", 1.0, np.diag([np.exp(0.7j), 1.0]), [2, 2, 4]),
        ("b_eq0_a_eq_z_h_ne_z", 1.0, np.diag([1.0, w_ph]), [10, 10, 10]),
        ("b_eq0_a_eq_z_h_eq_z", 1.0, np.diag([1.0, 1.0]), [16, 16, 16]),
    ]
    strata_results = {}
    for name, z_ph, M_std, exp_dims in strata_specs:
        U_s = build_sw3(z_ph, M_std)
        cdim_s, _ = kraus_commutant_dim(U_s, 2, 4)
        nmix_s, _ = dctc_nullity(U_s, r_mix2, 2, 4)
        npure_s, _ = dctc_nullity(U_s, r_pure2, 2, 4)
        got = [cdim_s, nmix_s, npure_s]
        assert got == exp_dims, f"Stratum {name}: got {got}, expected {exp_dims}"
        strata_results[name] = got

    # (b) Direct 203-input fixed-equation SVD audit of U_ncp (Prop. 3) and U_star (Prop. 4) on (2,8) in U(16)
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    Y2 = 1j * X2 @ Z2
    e4 = np.eye(4, dtype=np.complex128)
    B_bell = np.stack([e4[0] + e4[3], e4[0] - e4[3], e4[1] + e4[2], e4[1] - e4[2]], axis=1) / math.sqrt(2.0)
    om3 = np.exp(2j * math.pi / 3.0)
    W_bell = B_bell @ np.diag([1.0, om3, om3 ** 2, 1.0]) @ B_bell.T
    SW2 = swap_mat(2)

    def build_clock4(gates: tuple[np.ndarray, ...]) -> np.ndarray:
        return sum(
            np.kron(op, np.outer(e4[(t + 1) % 4], e4[t]))
            for t, op in enumerate(gates)
        )

    U_noncp = build_clock4((SW2, W_bell, SW2, W_bell.conj().T))
    U_star = build_clock4((SW2, e4, SW2, np.kron(X2, Z2)))
    assert np.linalg.norm(U_noncp.conj().T @ U_noncp - np.eye(16)) < 1e-13
    assert np.linalg.norm(U_star.conj().T @ U_star - np.eye(16)) < 1e-13

    def g_map(V: np.ndarray, r: np.ndarray) -> np.ndarray:
        return (V @ np.kron(r, r) @ V.conj().T).reshape(2, 2, 2, 2).trace(axis1=0, axis2=2)

    units64 = np.eye(64, dtype=np.complex128).reshape(64, 8, 8)
    eye8_vec = np.eye(8, dtype=np.complex128).ravel()
    rhs_tr1 = np.concatenate([np.zeros(64, dtype=np.complex128), np.array([1.0 + 0.0j])])

    def direct_solve_2x8(U_mat: np.ndarray, r: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
        """Solve E_r(X) = X directly from matrix units without supplying any analytic fixed-point formula."""
        kron_r_u = np.einsum("ij,kab->kiajb", r, units64).reshape(64, 16, 16)
        conj_m = np.einsum("ab,kbc,dc->kad", U_mat, kron_r_u, U_mat.conj()).reshape(64, 2, 8, 2, 8)
        L_op = np.trace(conj_m, axis1=1, axis2=3).reshape(64, 64).T - np.eye(64, dtype=np.complex128)
        svals = np.linalg.svd(L_op, compute_uv=False)
        assert svals[-1] < 1e-10 < svals[-2], f"Expected nullity=1, got tail svals {svals[-2:]}"
        A_sys = np.vstack([L_op, eye8_vec[None, :]])
        v_sol = np.linalg.lstsq(A_sys, rhs_tr1, rcond=1e-12)[0]
        fp_resid = float(np.linalg.norm(L_op @ v_sol))
        assert fp_resid < 1e-11
        sigma_sol = v_sol.reshape(8, 8)
        sigma_sol = 0.5 * (sigma_sol + sigma_sol.conj().T)
        assert float(np.min(eigh(sigma_sol, eigvals_only=True))) > -1e-10
        out_blocks = np.trace(conj_m, axis1=2, axis2=4)
        out_sol = np.einsum("k,kij->ij", v_sol, out_blocks)
        return out_sol, sigma_sol, float(svals[-2]), fp_resid

    rng_clk = np.random.default_rng(337)
    probes_203 = [I2 / 2.0, np.diag([1.0, 0.0]).astype(np.complex128), np.diag([0.0, 1.0]).astype(np.complex128)]
    for rk in (1, 2):
        for _ in range(100):
            a_g = rng_clk.normal(size=(2, rk)) + 1j * rng_clk.normal(size=(2, rk))
            rho_g = a_g @ a_g.conj().T
            probes_203.append(rho_g / np.trace(rho_g))

    def audit_clock_unitary(
        U_mat: np.ndarray,
        target_out_fn,
        target_fp_fn,
        exp_choi: list[float],
    ) -> dict:
        cdim_c, _ = kraus_commutant_dim(U_mat, 2, 8)
        assert cdim_c == 1
        pt_mat = U_mat.reshape(2, 8, 2, 8).transpose(2, 1, 0, 3).reshape(16, 16)
        pt_svals = np.linalg.svd(pt_mat, compute_uv=False)
        pt_rank = int(np.sum(pt_svals > 1e-10))
        uniq_sv, uniq_cnt = np.unique(np.round(pt_svals, 7), return_counts=True)
        pt_spec = [[float(sv), int(ct)] for sv, ct in zip(uniq_sv, uniq_cnt)]

        max_out_err = 0.0
        max_fp_err = 0.0
        max_fp_resid = 0.0
        min_gap2 = float("inf")
        for r in probes_203:
            out_s, sig_s, gap2, resid = direct_solve_2x8(U_mat, r)
            max_out_err = max(max_out_err, float(np.linalg.norm(out_s - target_out_fn(r))))
            max_fp_err = max(max_fp_err, float(np.linalg.norm(sig_s - target_fp_fn(r))))
            max_fp_resid = max(max_fp_resid, resid)
            min_gap2 = min(min_gap2, gap2)
        assert max_out_err < 1e-11 and max_fp_err < 1e-11

        # Reconstruct normalized Choi matrix directly from solved fixed-equation outputs on Pauli states
        pauli_basis = (I2, X2, Y2, Z2)
        out_I = 2.0 * direct_solve_2x8(U_mat, I2 / 2.0)[0]
        pauli_imgs = [out_I] + [
            2.0 * direct_solve_2x8(U_mat, 0.5 * (I2 + op_p))[0] - out_I
            for op_p in (X2, Y2, Z2)
        ]
        J_num = sum(np.kron(op_p.T, img_p) for op_p, img_p in zip(pauli_basis, pauli_imgs)) / 4.0
        J_num = 0.5 * (J_num + J_num.conj().T)
        choi_eigs_num = [round(float(x), 8) for x in eigh(J_num, eigvals_only=True)]
        assert np.allclose(choi_eigs_num, exp_choi, atol=1e-7)

        return {
            "dim_S_A": [2, 8],
            "comm_dim": cdim_c,
            "pt_rank": pt_rank,
            "pt_singular_value_counts": pt_spec,
            "direct_solve_input_count": len(probes_203),
            "all_203_nullity_one": True,
            "min_second_singular_value": round(min_gap2, 8),
            "max_direct_output_frob_err": float(f"{max_out_err:.3e}"),
            "max_direct_fp_frob_err": float(f"{max_fp_err:.3e}"),
            "max_direct_fp_residual": float(f"{max_fp_resid:.3e}"),
            "reconstructed_normalized_choi_eigs": choi_eigs_num,
        }

    noncp_audit = audit_clock_unitary(
        U_noncp,
        lambda r: 0.75 * I2 - 0.5 * r,
        lambda r: sum(
            np.kron(blk, np.diag(e4[t]))
            for t, blk in enumerate((g_map(W_bell.conj().T, r), r, g_map(W_bell, r), r))
        ) / 4.0,
        [-0.125, 0.375, 0.375, 0.375],
    )
    cptp_star_audit = audit_clock_unitary(
        U_star,
        lambda r: 0.25 * (Z2 @ r @ Z2 + 2.0 * r + X2 @ r @ X2),
        lambda r: sum(
            np.kron(blk, np.diag(e4[t]))
            for t, blk in enumerate((Z2 @ r @ Z2, r, r, r))
        ) / 4.0,
        [0.0, 0.25, 0.25, 0.5],
    )
    assert noncp_audit["pt_rank"] == 10 and cptp_star_audit["pt_rank"] == 10

    # (c) Independent U_d (d=2,3,4) discontinuous ME audit & Cor. 1(c) interior full-rank pair
    ud_audits = {}
    tau_me_pure_d2_num = None
    Ud_2_saved = None
    for d_u in (2, 3, 4):
        dA_u = d_u * d_u
        Ud = (
            2.0 * perm_matrix(d_u, (1, 0, 2))
            - perm_matrix(d_u, (2, 1, 0))
            + 2.0 * perm_matrix(d_u, (0, 2, 1))
        ) / 3.0
        assert np.linalg.norm(Ud @ Ud - np.eye(d_u ** 3)) < 1e-13
        if d_u == 2:
            Ud_2_saved = Ud
        cdim_ud, _ = kraus_commutant_dim(Ud, d_u, dA_u)
        assert cdim_ud == 1

        e0_u = np.zeros(d_u, dtype=np.complex128); e0_u[0] = 1.0
        e1_u = np.zeros(d_u, dtype=np.complex128); e1_u[1] = 1.0
        r_pure_u = np.outer(e0_u, e0_u.conj())
        r_rk2_u = np.zeros((d_u, d_u), dtype=np.complex128)
        r_rk2_u[0, 0] = 0.6; r_rk2_u[1, 1] = 0.4
        r_max_u = np.eye(d_u, dtype=np.complex128) / float(d_u)

        n_pure_u, _ = dctc_nullity(Ud, r_pure_u, d_u, dA_u)
        n_rk2_u, _ = dctc_nullity(Ud, r_rk2_u, d_u, dA_u)
        n_max_u, _ = dctc_nullity(Ud, r_max_u, d_u, dA_u)
        assert n_pure_u == d_u * d_u and n_rk2_u == 1 and n_max_u == 1

        def numerical_me_from_fixed_space(rho_pure: np.ndarray) -> np.ndarray:
            """Extract the ME state P_W / d directly from the numerical nullspace of E_rho - id."""
            dim_sq = dA_u * dA_u
            L_u = np.zeros((dim_sq, dim_sq), dtype=np.complex128)
            for idx_k in range(dim_sq):
                E_k = np.zeros((dA_u, dA_u), dtype=np.complex128)
                E_k[idx_k // dA_u, idx_k % dA_u] = 1.0
                out_k = (Ud @ np.kron(rho_pure, E_k) @ Ud.conj().T).reshape(d_u, dA_u, d_u, dA_u).trace(axis1=0, axis2=2)
                L_u[:, idx_k] = (out_k - E_k).reshape(-1)
            _, s_u, vh_u = np.linalg.svd(L_u, full_matrices=True)
            nul = int(np.sum(s_u < 1e-8))
            assert nul == d_u * d_u
            # Sum B_j^H B_j over orthonormal nullspace basis of End(W_p) -> positive scalar * P_{W_p}
            supp_mat = np.zeros((dA_u, dA_u), dtype=np.complex128)
            for j_row in range(dim_sq - nul, dim_sq):
                B_op = vh_u[j_row].conj().reshape(dA_u, dA_u)
                supp_mat += B_op.conj().T @ B_op
            supp_mat = 0.5 * (supp_mat + supp_mat.conj().T)
            evals_s, evecs_s = eigh(supp_mat)
            top_idx = evals_s > 0.5 * float(np.max(evals_s))
            assert int(np.sum(top_idx)) == d_u
            P_w = evecs_s[:, top_idx] @ evecs_s[:, top_idx].conj().T
            tau_me = P_w / float(d_u)
            chk_fp = (Ud @ np.kron(rho_pure, tau_me) @ Ud.conj().T).reshape(d_u, dA_u, d_u, dA_u).trace(axis1=0, axis2=2)
            assert np.linalg.norm(chk_fp - tau_me) < 1e-12
            return tau_me

        v_th = math.cos(0.01) * e0_u + math.sin(0.01) * e1_u
        r_th_u = np.outer(v_th, v_th.conj())
        rmid_u = 0.5 * (r_pure_u + r_th_u)
        _, tau_mid_num, n_mid_u, _, _ = dctc_solve_unique(Ud, rmid_u, d_u, dA_u)
        assert n_mid_u == 1 and np.linalg.norm(tau_mid_num - np.kron(rmid_u, rmid_u)) < 1e-12
        tau_e0_num = numerical_me_from_fixed_space(r_pure_u)
        tau_th_num = numerical_me_from_fixed_space(r_th_u)
        if d_u == 2:
            tau_me_pure_d2_num = tau_e0_num
        ud_audits[f"d{d_u}"] = {
            "comm_dim": cdim_ud,
            "independent_nullities": {"pure": n_pure_u, "rank2_diag": n_rk2_u, "max_mixed": n_max_u},
            "analytic_ME_sup_formula": round(1.0 - 1.0 / d_u, 8),
            "independent_theta001_pure_pair_defect": round(
                trace_dist(tau_mid_num, 0.5 * (tau_e0_num + tau_th_num)), 8
            ),
        }

    # Composite (4,16) boundary purity jump computed directly from solved states (not hardcoded)
    t_b = 1e-4
    r_tb = np.diag([1.0 - t_b, t_b]).astype(np.complex128)
    _, tau_tb_num, n_tb, _, _ = dctc_solve_unique(Ud_2_saved, r_tb, 2, 4)
    assert n_tb == 1
    comp_me_purity_t1e4 = round(purity(np.kron(np.eye(4) / 4.0, tau_tb_num)), 12)
    comp_me_purity_t0 = round(purity(np.kron(np.eye(4) / 4.0, tau_me_pure_d2_num)), 12)
    assert abs(comp_me_purity_t0 - 0.125) < 1e-12

    # Cor. 1(c) interior full-rank pair r_pm = diag(3/4, 1/4), diag(1/4, 3/4)
    r_plus_fr = np.diag([0.75, 0.25]).astype(np.complex128)
    r_minus_fr = np.diag([0.25, 0.75]).astype(np.complex128)
    r_mid_fr = 0.5 * (r_plus_fr + r_minus_fr)
    _, sig_p_fr, np_fr, _, _ = dctc_solve_unique(Ud_2_saved, r_plus_fr, 2, 4)
    _, sig_m_fr, nm_fr, _, _ = dctc_solve_unique(Ud_2_saved, r_minus_fr, 2, 4)
    _, sig_mid_fr, nmid_fr, _, _ = dctc_solve_unique(Ud_2_saved, r_mid_fr, 2, 4)
    assert np_fr == 1 and nm_fr == 1 and nmid_fr == 1
    cor1c_fullrank_defect = trace_dist(sig_mid_fr, 0.5 * (sig_p_fr + sig_m_fr))
    assert abs(cor1c_fullrank_defect - 0.125) < 1e-12

    # (d) Duhamel variational counterexample H = H_c + 2pi|000><000|
    C3 = perm_matrix(2, (1, 2, 0))
    Hc = (2.0 * math.pi / (3.0 * math.sqrt(3.0) * 1j)) * (C3 - C3.conj().T)
    P000 = np.zeros((8, 8), dtype=np.complex128); P000[0, 0] = 1.0
    H_nonSW = Hc + 2.0 * math.pi * P000
    assert np.linalg.norm(expm(1j * H_nonSW) - C3) < 1e-13
    V_x0 = np.kron(X2, np.eye(4, dtype=np.complex128))
    cdiff_duhamel = {}
    for eps_d in (1e-4, 1e-5):
        phi_p, _, _, _, _ = dctc_solve_unique(expm(1j * (H_nonSW + eps_d * V_x0)), r_pure2, 2, 4)
        phi_m, _, _, _, _ = dctc_solve_unique(expm(1j * (H_nonSW - eps_d * V_x0)), r_pure2, 2, 4)
        cd = float(np.trace(Y2 @ (phi_p - phi_m)).real / (2.0 * eps_d))
        assert abs(cd) < 1e-7
        cdiff_duhamel[f"eps_{eps_d:.0e}"] = float(f"{cd:.3e}")

    # (e) High-precision fp64 L_4 (theta=0.8) defect check (< 0.07548)
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / math.sqrt(2.0)
    CZ2 = np.diag([1.0, 1.0, 1.0, -1.0]).astype(np.complex128)
    W24 = np.kron(I2, H2) @ CZ2
    P_th08 = math.cos(0.8) * np.eye(4, dtype=np.complex128) + 1j * math.sin(0.8) * SW2
    U_l4_08 = np.kron(I2, W24) @ np.kron(P_th08, I2)
    r_plus2 = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
    p_l4_0 = (U_l4_08 @ np.kron(r_pure2, np.kron(r_pure2, I2 / 2.0)) @ U_l4_08.conj().T).reshape(2, 4, 2, 4).trace(axis1=1, axis2=3)
    p_l4_p, _, n_l4_p, _, _ = dctc_solve_unique(U_l4_08, r_plus2, 2, 4)
    p_l4_m, _, n_l4_m, _, _ = dctc_solve_unique(U_l4_08, 0.5 * (r_pure2 + r_plus2), 2, 4)
    assert n_l4_p == 1 and n_l4_m == 1
    l4_fp64_defect = trace_dist(p_l4_m, 0.5 * (p_l4_0 + p_l4_p))
    assert l4_fp64_defect < 0.07548 and abs(l4_fp64_defect - 0.07547987959) < 1e-10

    # (f) 4-block direct sum S_0 + L S_0 + I_4 + L vs. restricted S_0 + L (Open Problem 1 check)
    L_blk = np.kron(X2, I2)
    blocks_4 = (SW2, L_blk @ SW2, e4, L_blk)

    def vn_entropy_nat(rho_q: np.ndarray) -> float:
        ev = np.clip(eigh(0.5 * (rho_q + rho_q.conj().T), eigvals_only=True), 0.0, 1.0)
        return float(-sum(x * math.log(x) for x in ev if x > 1e-15))

    def block_me_fp_and_out(U_blk: np.ndarray, rho_q: np.ndarray, blk_idx: int) -> tuple[np.ndarray, float]:
        # Blocks 0, 1 are in L_2^ext (unique FP = rho_q); blocks 2, 3 are in L_1 (ME FP = I_2/2)
        fp_b = rho_q if blk_idx in (0, 1) else (I2 / 2.0)
        full_b = (U_blk @ np.kron(rho_q, fp_b) @ U_blk.conj().T).reshape(2, 2, 2, 2)
        assert np.linalg.norm(full_b.trace(axis1=0, axis2=2) - fp_b) < 1e-13
        out_b = full_b.trace(axis1=1, axis2=3)
        return out_b, vn_entropy_nat(fp_b)

    def direct_sum_me_defect(subset_indices: tuple[int, ...]) -> float:
        r0_b = r_pure2
        r1_b = I2 / 2.0
        rm_b = 0.5 * (r0_b + r1_b)

        def eval_me(rho_q: np.ndarray) -> np.ndarray:
            outs_s = []
            ents_s = []
            for idx_b in subset_indices:
                ob, sb = block_me_fp_and_out(blocks_4[idx_b], rho_q, idx_b)
                outs_s.append(ob)
                ents_s.append(sb)
            weights = np.array([math.exp(s) for s in ents_s], dtype=np.float64)
            weights /= float(np.sum(weights))
            return sum(w * ob for w, ob in zip(weights, outs_s))

        return trace_dist(eval_me(rm_b), 0.5 * (eval_me(r0_b) + eval_me(r1_b)))

    four_block_audit = {
        "blocks_12_S0_plus_LS0_midpoint_defect": float(f"{direct_sum_me_defect((0, 1)):.3e}"),
        "blocks_34_I4_plus_L_midpoint_defect": float(f"{direct_sum_me_defect((2, 3)):.3e}"),
        "all_4_blocks_midpoint_defect": float(f"{direct_sum_me_defect((0, 1, 2, 3)):.3e}"),
        "restricted_blocks_14_S0_plus_L_midpoint_defect": round(direct_sum_me_defect((0, 3)), 11),
    }
    assert four_block_audit["blocks_12_S0_plus_LS0_midpoint_defect"] < 1e-14
    assert four_block_audit["blocks_34_I4_plus_L_midpoint_defect"] < 1e-14
    assert four_block_audit["all_4_blocks_midpoint_defect"] < 1e-14
    assert abs(four_block_audit["restricted_blocks_14_S0_plus_L_midpoint_defect"] - 0.06700510597) < 1e-9

    return {
        "qubit_S3_7stratum_dimensions": strata_results,
        "prop3_affine_noncp_2x8_U16_direct_solve": noncp_audit,
        "prop4_cptp_nongenerable_2x8_U16_direct_solve": cptp_star_audit,
        "discontinuous_ME_Ud_and_cor1c": {
            "Ud_independent_audits": ud_audits,
            "composite_ME_purity_t1e4": comp_me_purity_t1e4,
            "composite_ME_purity_t0_from_fixed_space": comp_me_purity_t0,
            "cor1c_interior_fullrank_defect": round(cor1c_fullrank_defect, 12),
        },
        "duhamel_nonSW_generator_counterexample": {
            "naive_eq38_prediction": 2.0,
            "exact_duhamel_prediction": 0.0,
            "central_diff_check": cdiff_duhamel,
        },
        "L4_theta08_sample_pair_defect_fp64": round(l4_fp64_defect, 11),
        "four_block_restriction_counterexample": four_block_audit,
    }


def main() -> None:
    report = {
        "suite": "verify_dctc_class_l6.py",
        "perm_convention_audit": verify_perm_convention(),
        "part1_L6_k2_2x4_U8": certify_class_l6_k2(d=2, seed=20261215),
        "part2_L6_k2_3x9_U27": certify_class_l6_k2(d=3, seed=20261216),
        "part3_L6_k3_2x8_U16": certify_class_l6_k3(seed=20261217),
        "part4_composite_L1_x_L6_4x16_U64": certify_composite_l1_x_l6(seed=20261218),
        "part5_taxonomy_and_shadow": run_taxonomy_benchmarks(seed=20261219),
        "part6_structural_extensions_and_counterexamples": run_structural_extensions_and_counterexamples(),
        "part7_boundary_and_counterexample_audit": run_boundary_and_counterexample_audit(),
    }
    out_dir = Path(__file__).resolve().parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "verification_report.json"
    out_text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    out_path.write_text(out_text, encoding="utf-8", newline="\n")
    print(out_text, end="")


if __name__ == "__main__":
    main()
